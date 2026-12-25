#!/usr/bin/env python3
"""Quantify bands on a denaturing PAGE / agarose gel image from a YAML config.

    python3 gel_quant.py config.yaml [--image other.tif] [--outdir DIR] [--compare second.tif]

Outputs (in outdir): band_fits.csv, metrics.csv, amounts.csv, summary.json, run.osi.json,
gel_annotated.png, metrics.png, amounts.png (plots only when configured).

Method (see ../references/method.md for the reasoning):
  1. Lane profile: median across a strip of width 2*halfwidth+1 px, per row.
  2. Background: rolling minimum then rolling mean (window `background_window`), subtracted.
  3. Per-lane shift: the lane's anchor (max or centroid inside a window) minus its reference y.
  4. One Gaussian per expected band, all fitted together; area = height * sigma * sqrt(2*pi).
  5. Molar = area / length (nt), assuming stain signal proportional to length.
  6. Metrics = sum(molar of numerator bands) / sum(molar of denominator bands).
  7. Clipping: pixels >= saturation within +-2 rows of a fitted centre flag that band.
     Bound direction: clipped band in numerator -> value is a lower bound ('>='),
     clipped band only in denominator -> upper bound ('<='), both -> unreliable ('~').
"""
import argparse, json, math, os, re, sys
import numpy as np
import yaml
from PIL import Image
from scipy.ndimage import uniform_filter1d, minimum_filter1d
from scipy.optimize import curve_fit
from scipy.signal import find_peaks


sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
import labstyle
import osi_run
from osi_run import SkillError, number

SCN_NUM_RE = rb'([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)'

ALLOWED_GEL_TOP_KEYS = frozenset({
    'image', 'outdir', 'um_per_px', 'px_per_um', 'saturation', 'bit_depth', 'channel',
    'controls', 'profile', 'anchor', 'fit', 'calibration', 'bands', 'lanes',
    'metrics', 'amounts', 'plots', 'study', 'design',
})
ALLOWED_GEL_CONTROLS_KEYS = frozenset({'present', 'missing'})
ALLOWED_GEL_PROFILE_KEYS = frozenset({'rows', 'halfwidth', 'background_window', 'min_lane_spacing'})
ALLOWED_GEL_ANCHOR_KEYS = frozenset({'mode', 'lo', 'hi', 'ref'})
ALLOWED_GEL_FIT_KEYS = frozenset({'range', 'centre_tolerance', 'sigma_init', 'sigma_min', 'sigma_max'})
ALLOWED_GEL_BAND_KEYS = frozenset({'id', 'y', 'length', 'strand', 'label'})
ALLOWED_GEL_LANE_KEYS = frozenset({
    'name', 'x', 'role', 'tags', 'bead_ul', 'label', 'anchor', 'standard_band', 'standard_pmol',
})
ALLOWED_GEL_LANE_ROLES = frozenset({'sample', 'standard', 'marker', 'blank', 'skip'})
ALLOWED_GEL_METRIC_KEYS = frozenset({'name', 'numerator', 'denominator', 'lanes_with_tag'})
ALLOWED_GEL_AMOUNTS_KEYS = frozenset({'bands', 'lanes_with_tag', 'reference'})
ALLOWED_GEL_REF_KEYS = frozenset({'lane', 'band'})
ALLOWED_GEL_PLOTS_KEYS = frozenset({'gel', 'metrics', 'amounts'})
ALLOWED_PLOT_GEL_KEYS = frozenset({'crop', 'size', 'vmax', 'gamma', 'groups', 'annotate', 'caption'})
ALLOWED_PLOT_METRICS_KEYS = frozenset({
    'lanes', 'metrics', 'group_sizes', 'kind', 'size', 'target',
    'group_labels', 'tick_labels', 'ylabel', 'caption',
})
ALLOWED_PLOT_AMOUNTS_KEYS = frozenset({
    'lanes', 'group_sizes', 'kind', 'size', 'stack',
    'group_labels', 'tick_labels', 'ylabel', 'caption',
})


def _validate_anchor_block(an, where):
    osi_run.require_mapping_keys(an, where, ALLOWED_GEL_ANCHOR_KEYS, required=('lo', 'hi', 'ref'))
    mode = an.get('mode', 'max')
    if mode not in ('max', 'centroid'):
        raise SkillError('INVALID_ARGUMENT', f"{where}.mode must be 'max' or 'centroid', got {mode!r}")


def _validate_gel_config(cfg, image_override=None):
    osi_run.require_mapping_keys(cfg, 'config', ALLOWED_GEL_TOP_KEYS, required=('bands', 'lanes'))
    if not image_override:
        img_val = cfg.get('image')
        if not isinstance(img_val, str) or not img_val.strip():
            raise SkillError('INVALID_ARGUMENT', 'config.image is required (non-empty string) unless --image is provided')
    elif 'image' in cfg and cfg['image'] is not None and (not isinstance(cfg['image'], str) or not cfg['image'].strip()):
        raise SkillError('INVALID_ARGUMENT', 'config.image must be a non-empty string')

    if cfg.get('controls') is not None:
        osi_run.require_mapping_keys(cfg['controls'], 'controls', ALLOWED_GEL_CONTROLS_KEYS)
        for ck in ('present', 'missing'):
            if cfg['controls'].get(ck) is not None:
                val = cfg['controls'][ck]
                if not isinstance(val, list) or not all(isinstance(x, str) and x.strip() for x in val):
                    raise SkillError('INVALID_ARGUMENT', f'controls.{ck} must be a list of non-empty strings')

    if cfg.get('profile') is not None:
        osi_run.require_mapping_keys(cfg['profile'], 'profile', ALLOWED_GEL_PROFILE_KEYS)
    if cfg.get('anchor') is not None:
        _validate_anchor_block(cfg['anchor'], 'anchor')
    if cfg.get('fit') is not None:
        osi_run.require_mapping_keys(cfg['fit'], 'fit', ALLOWED_GEL_FIT_KEYS)
        if cfg['fit'].get('range') is not None:
            fr = cfg['fit']['range']
            if not isinstance(fr, (list, tuple)) or len(fr) != 2:
                raise SkillError('INVALID_ARGUMENT', 'fit.range must be [y0, y1]')

    if cfg.get('calibration') is not None:
        cal = cfg['calibration']
        if not isinstance(cal, list) or len(cal) < 2 or not all(isinstance(pt, (list, tuple)) and len(pt) == 2 for pt in cal):
            raise SkillError('INVALID_ARGUMENT', 'calibration must be a list of at least two [length, y] pairs')

    bands = cfg['bands']
    if not isinstance(bands, list) or not bands:
        raise SkillError('INVALID_ARGUMENT', 'bands must be a non-empty list')
    band_ids = set()
    for idx, b in enumerate(bands):
        osi_run.require_mapping_keys(b, f'bands[{idx}]', ALLOWED_GEL_BAND_KEYS, required=('id',))
        if not isinstance(b['id'], str) or not b['id'].strip():
            raise SkillError('INVALID_ARGUMENT', f'bands[{idx}].id must be a non-empty string')
        if b['id'] in band_ids:
            raise SkillError('INVALID_ARGUMENT', f"duplicate band id {b['id']!r}")
        band_ids.add(b['id'])

    lanes = cfg['lanes']
    if not isinstance(lanes, list) or not lanes:
        raise SkillError('INVALID_ARGUMENT', 'lanes must be a non-empty list')
    lane_names = set()
    for idx, L in enumerate(lanes):
        osi_run.require_mapping_keys(L, f'lanes[{idx}]', ALLOWED_GEL_LANE_KEYS, required=('name',))
        if not isinstance(L['name'], str) or not L['name'].strip():
            raise SkillError('INVALID_ARGUMENT', f'lanes[{idx}].name must be a non-empty string')
        if L['name'] in lane_names:
            raise SkillError('INVALID_ARGUMENT', f"duplicate lane name {L['name']!r}")
        lane_names.add(L['name'])
        role = L.get('role', 'sample')
        if role not in ALLOWED_GEL_LANE_ROLES:
            raise SkillError('INVALID_ARGUMENT', f"lanes.{L['name']}.role invalid: {role!r}")
        if role == 'standard' and ('standard_band' not in L or 'standard_pmol' not in L):
            raise SkillError('INVALID_ARGUMENT', f"standard lane {L['name']!r} requires standard_band and standard_pmol")
        if L.get('standard_band') is not None:
            if not isinstance(L['standard_band'], str) or L['standard_band'] not in band_ids:
                raise SkillError('INVALID_ARGUMENT', f"lanes.{L['name']}.standard_band {L['standard_band']!r} not found in bands")
        if L.get('anchor') is not None:
            _validate_anchor_block(L['anchor'], f"lanes.{L['name']}.anchor")

    if cfg.get('metrics') is not None:
        mets = cfg['metrics']
        if not isinstance(mets, list):
            raise SkillError('INVALID_ARGUMENT', 'metrics must be a list')
        for idx, mt in enumerate(mets):
            osi_run.require_mapping_keys(mt, f'metrics[{idx}]', ALLOWED_GEL_METRIC_KEYS, required=('name', 'numerator', 'denominator'))
            if not isinstance(mt['name'], str) or not mt['name'].strip():
                raise SkillError('INVALID_ARGUMENT', f'metrics[{idx}].name must be a non-empty string')
            for nk in ('numerator', 'denominator'):
                if not isinstance(mt[nk], list) or not mt[nk]:
                    raise SkillError('INVALID_ARGUMENT', f'metrics[{idx}].{nk} must be a non-empty list')
                for bid in mt[nk]:
                    if not isinstance(bid, str) or bid not in band_ids:
                        raise SkillError('INVALID_ARGUMENT', f'metrics[{idx}].{nk} references unknown band {bid!r}')

    if cfg.get('amounts') is not None:
        am = cfg['amounts']
        osi_run.require_mapping_keys(am, 'amounts', ALLOWED_GEL_AMOUNTS_KEYS, required=('bands',))
        if not isinstance(am['bands'], list) or not am['bands']:
            raise SkillError('INVALID_ARGUMENT', 'amounts.bands must be a non-empty list')
        for bid in am['bands']:
            if not isinstance(bid, str) or bid not in band_ids:
                raise SkillError('INVALID_ARGUMENT', f'amounts.bands references unknown band {bid!r}')
        if am.get('reference') is not None:
            osi_run.require_mapping_keys(am['reference'], 'amounts.reference', ALLOWED_GEL_REF_KEYS, required=('lane', 'band'))
            if not isinstance(am['reference']['lane'], str) or am['reference']['lane'] not in lane_names:
                raise SkillError('INVALID_ARGUMENT', f"amounts.reference.lane {am['reference']['lane']!r} not found in lanes")
            if not isinstance(am['reference']['band'], str) or am['reference']['band'] not in band_ids:
                raise SkillError('INVALID_ARGUMENT', f"amounts.reference.band {am['reference']['band']!r} not found in bands")

    if cfg.get('plots') is not None:
        pl = cfg['plots']
        osi_run.require_mapping_keys(pl, 'plots', ALLOWED_GEL_PLOTS_KEYS)
        if pl.get('gel') is not None:
            osi_run.require_mapping_keys(pl['gel'], 'plots.gel', ALLOWED_PLOT_GEL_KEYS, required=('crop',))
            for idx, grp in enumerate(pl['gel'].get('groups') or []):
                osi_run.require_mapping_keys(grp, f'plots.gel.groups[{idx}]', frozenset({'label', 'lanes'}), required=('label', 'lanes'))
            for idx, ann in enumerate(pl['gel'].get('annotate') or []):
                osi_run.require_mapping_keys(ann, f'plots.gel.annotate[{idx}]', frozenset({'y', 'text'}), required=('y', 'text'))
        if pl.get('metrics') is not None:
            osi_run.require_mapping_keys(pl['metrics'], 'plots.metrics', ALLOWED_PLOT_METRICS_KEYS, required=('lanes', 'metrics'))
            for idx, pm in enumerate(pl['metrics'].get('metrics') or []):
                osi_run.require_mapping_keys(pm, f'plots.metrics.metrics[{idx}]', frozenset({'name', 'label', 'color'}), required=('name', 'label'))
            for idx, gl in enumerate(pl['metrics'].get('group_labels') or []):
                osi_run.require_mapping_keys(gl, f'plots.metrics.group_labels[{idx}]', frozenset({'text', 'lanes'}), required=('text', 'lanes'))
        if pl.get('amounts') is not None:
            osi_run.require_mapping_keys(pl['amounts'], 'plots.amounts', ALLOWED_PLOT_AMOUNTS_KEYS, required=('lanes', 'stack'))
            for idx, st in enumerate(pl['amounts'].get('stack') or []):
                osi_run.require_mapping_keys(st, f'plots.amounts.stack[{idx}]', frozenset({'band', 'label', 'color'}), required=('band', 'label'))
            for idx, gl in enumerate(pl['amounts'].get('group_labels') or []):
                osi_run.require_mapping_keys(gl, f'plots.amounts.group_labels[{idx}]', frozenset({'text', 'lanes'}), required=('text', 'lanes'))
    return cfg


# ---------------------------------------------------------------- image IO
def read_scn(path):
    """Bio-Rad Image Lab .scn: MIME-like container, ImageData block is little-endian uint16."""
    fh, _ = osi_run.open_regular_nofollow(path)
    with fh:
        raw = fh.read()
    i = raw.find(b'Content-Description: ImageData')
    if i < 0:
        raise SkillError('INVALID_ARGUMENT', f'malformed .scn file (missing ImageData block): {os.path.basename(path)}')
    j_crlf = raw.find(b'\r\n\r\n', i)
    j_lf = raw.find(b'\n\n', i)
    j = (j_crlf + 4) if j_crlf >= 0 else ((j_lf + 2) if j_lf >= 0 else -1)
    ct_start = max(0, raw.rfind(b'Content-Type', 0, i))
    m_len = re.search(rb'Content-Length:\s*(\d+)', raw[ct_start:i])
    m_px = re.search(rb'<size_pix\s+width="(\d+)"\s+height="(\d+)"', raw)
    m_mx = re.search(rb'<scanner\s+max_value="(\d+)"', raw)
    if j < 0 or not m_len or not m_px or not m_mx:
        raise SkillError('INVALID_ARGUMENT', f'malformed .scn header metadata: {os.path.basename(path)}')
    n = int(m_len.group(1))
    w, h = int(m_px.group(1)), int(m_px.group(2))
    mx = int(m_mx.group(1))
    if w <= 0 or h <= 0 or mx <= 0 or n != 2 * w * h or len(raw) < j + n:
        raise SkillError('INVALID_ARGUMENT', f'malformed .scn image dimensions or payload size: {os.path.basename(path)}')
    img = np.frombuffer(raw[j:j + n], dtype='<u2').reshape(h, w).astype(float)
    return img, float(mx), True


def load_image(path, cfg=None):
    """Returns (2D float array, default_saturation, saturation_known)."""
    cfg = cfg or {}
    if path.lower().endswith('.scn'):
        return read_scn(path)
    fh, _ = osi_run.open_regular_nofollow(path)
    with fh:
        with Image.open(fh) as im:
            tiff_max_sample = None
            tag_v2 = getattr(im, 'tag_v2', None)
            if tag_v2 is not None and 281 in tag_v2:
                val_281 = tag_v2[281]
                if isinstance(val_281, (tuple, list)):
                    val_281 = val_281[0] if val_281 else None
                if isinstance(val_281, (int, float)) and val_281 > 0:
                    tiff_max_sample = float(val_281)
            a = np.array(im)

    orig_dtype = a.dtype
    if a.ndim == 3:
        if a.shape[2] == 1:
            a = a[..., 0]
        elif a.shape[2] in (3, 4):
            rgb = a[..., :3]
            ch = cfg.get('channel')
            if ch is not None:
                ch_norm = str(ch).strip().lower()
                if ch_norm in ('red', 'r', '0'):
                    a = rgb[..., 0]
                elif ch_norm in ('green', 'g', '1'):
                    a = rgb[..., 1]
                elif ch_norm in ('blue', 'b', '2'):
                    a = rgb[..., 2]
                elif ch_norm == 'max':
                    a = np.max(rgb, axis=2)
                elif ch_norm in ('mean', 'gray', 'grey', 'luminance'):
                    a = (0.299 * rgb[..., 0] + 0.587 * rgb[..., 1] + 0.114 * rgb[..., 2])
                else:
                    raise SkillError('INVALID_ARGUMENT', f'unsupported gel channel {ch!r}; expected red, green, blue, max, or luminance')
            elif np.array_equal(rgb[..., 0], rgb[..., 1]) and np.array_equal(rgb[..., 0], rgb[..., 2]):
                a = rgb[..., 0]
            else:
                raise SkillError(
                    'INVALID_ARGUMENT',
                    'multi-channel RGB gel image has unequal R/G/B channels; specify channel (red, green, blue, max, or luminance) in config',
                )
        else:
            raise SkillError('INVALID_ARGUMENT', f'unsupported image shape {a.shape}')
    elif a.ndim != 2:
        raise SkillError('INVALID_ARGUMENT', f'expected 2D gel image, got shape {a.shape}')

    if cfg.get('bit_depth') is not None:
        bd = float(number(cfg['bit_depth'], 'bit_depth'))
        if int(bd) != bd or not (1 <= int(bd) <= 32):
            raise SkillError('INVALID_ARGUMENT', f'bit_depth: expected integer in 1..32, got {cfg["bit_depth"]!r}')
        bd_i = int(bd)
        sat = 254.0 if bd_i == 8 else float((1 << bd_i) - 1)
        sat_known = True
    elif orig_dtype == np.uint8:
        sat = 254.0  # Image Lab 8-bit exports clip at 254; 255 is used for annotation pixels
        sat_known = True
    elif orig_dtype == np.uint16:
        if tiff_max_sample is not None:
            sat = tiff_max_sample
        else:
            sat = float(a.max()) if a.max() >= 65535 else 65535.0
        sat_known = True
    else:
        # Never default floating-point images to nanmax(a), which falsely clips the brightest band!
        sat = float('inf')
        sat_known = False
    return a.astype(float), sat, sat_known


def image_scale(path, um_per_px=None, px_per_um=None):
    """Calibration of the source pixels. um_per_px / px_per_um from the config is user/adapter scale;
    a Bio-Rad .scn states its size in mm. TIFF print-DPI tags are ignored."""
    found = None
    if path.lower().endswith('.scn'):
        fh, _ = osi_run.open_regular_nofollow(path)
        with fh:
            raw = fh.read()
        px = re.search(rb'<size_pix\s+width="(\d+)"\s+height="(\d+)"', raw)
        mm = re.search(rb'<size_mm\s+width="' + SCN_NUM_RE + rb'"\s+height="' + SCN_NUM_RE + rb'"\s+known="true"', raw)
        if px and mm:
            pw, ph = int(px.group(1)), int(px.group(2))
            mw, mh = float(mm.group(1)), float(mm.group(2))
            if pw > 0 and ph > 0 and math.isfinite(mw) and math.isfinite(mh) and mw > 0 and mh > 0:
                w, h = 1000.0 * mw / pw, 1000.0 * mh / ph
                if w > 0 and abs(w - h) <= 0.01 * w:
                    found = w

    given_um = float(number(um_per_px, 'um_per_px')) if um_per_px is not None else None
    given_px = float(number(px_per_um, 'px_per_um')) if px_per_um is not None else None
    if given_um is not None and given_px is not None:
        conv = 1.0 / given_px
        if abs(given_um - conv) / max(given_um, conv) > 0.01:
            raise SkillError('CALIBRATION_CONFLICT', f'um_per_px {given_um:g} conflicts with px_per_um {given_px:g} (1/px_per_um={conv:.4g})')

    if given_um is not None:
        if found and abs(given_um - found) > 0.01 * found:
            raise SkillError('CALIBRATION_REFUSED', f'um_per_px {given_um:g} in the config disagrees with '
                             f'{found:.4g} in the .scn file; correct one of them')
        return dict(status='measured', umPerPx=given_um, source='user_confirmed', originalUnit='um_per_px')

    if given_px is not None:
        conv = 1.0 / given_px
        if found and abs(conv - found) > 0.01 * found:
            raise SkillError('CALIBRATION_REFUSED', f'px_per_um {given_px:g} ({conv:.4g} um/px) disagrees with '
                             f'{found:.4g} in the .scn file; correct one of them')
        return dict(status='measured', umPerPx=conv, source='adapter_converted', originalUnit='px_per_um')

    if found:
        return dict(status='measured', umPerPx=found, source='adapter_converted')
    return dict(status='refused', umPerPx=None, source='missing',
                missingReason='no confirmed physical scale; set um_per_px in the config if it is known')


# ---------------------------------------------------------------- helpers
def gsum(y, *p):
    o = np.zeros_like(y, float)
    for k in range(0, len(p), 3):
        o += p[k] * np.exp(-0.5 * ((y - p[k + 1]) / p[k + 2]) ** 2)
    return o


def size_to_y(nt, cal):
    """Log-linear size calibration y = a + b*log10(nt) from >=2 (nt, y) points."""
    if not isinstance(cal, list) or len(cal) < 2:
        raise SkillError('INVALID_ARGUMENT', 'calibration must list at least 2 [length, y] points')
    pts = np.array(
        [[float(number(pt[0], 'calibration.length')), float(number(pt[1], 'calibration.y', positive=False))] for pt in cal],
        dtype=float,
    )
    b, a = np.polyfit(np.log10(pts[:, 0]), pts[:, 1], 1)
    return a + b * np.log10(nt)


def detect_lanes(a, rows, n, min_dist):
    col = a[rows[0]:rows[1], :].mean(0)
    col = uniform_filter1d(col, 5)
    pk, pr = find_peaks(col, distance=min_dist, prominence=1)
    if len(pk) < n:
        raise SkillError('INVALID_ARGUMENT', f'lane detection found {len(pk)} lanes, config lists {n}; give x positions')
    top = pk[np.argsort(pr['prominences'])[::-1][:n]]
    return sorted(int(x) for x in top)


class Gel:
    def __init__(self, cfg, image=None):
        self.cfg = cfg
        self.path = image or cfg['image']
        self.a, sat, sat_known = load_image(self.path, cfg)
        if cfg.get('saturation') is not None:
            self.sat = float(number(cfg['saturation'], 'saturation'))
            self.sat_known = True
        else:
            self.sat = sat
            self.sat_known = sat_known

        p = cfg.get('profile') or {}
        raw_rows = p.get('rows', [0, self.a.shape[0]])
        if not isinstance(raw_rows, (list, tuple)) or len(raw_rows) != 2:
            raise SkillError('INVALID_ARGUMENT', 'profile.rows must be [y0, y1]')
        self.y0 = int(number(raw_rows[0], 'profile.rows[0]', positive=False))
        self.y1 = int(number(raw_rows[1], 'profile.rows[1]'))
        if self.y0 < 0 or self.y1 > self.a.shape[0] or self.y0 >= self.y1:
            raise SkillError('INVALID_ARGUMENT', f'profile.rows [{self.y0}, {self.y1}] out of image height {self.a.shape[0]}')
        self.hw = int(number(p.get('halfwidth', 4), 'profile.halfwidth', positive=False))
        if self.hw < 0:
            raise SkillError('INVALID_ARGUMENT', 'profile.halfwidth must be >= 0')
        self.bgw = int(number(p.get('background_window', 41), 'profile.background_window'))
        min_spacing = float(number(p.get('min_lane_spacing', 15), 'profile.min_lane_spacing'))

        self.lanes = [dict(L) for L in cfg['lanes']]
        if any('x' not in L for L in self.lanes):
            xs = detect_lanes(self.a, [self.y0, self.y1], len(self.lanes), min_spacing)
            for L, x in zip(self.lanes, xs):
                L.setdefault('x', x)
        for L in self.lanes:
            lx = float(number(L['x'], f"lanes.{L['name']}.x", positive=False))
            if lx < 0 or int(round(lx)) >= self.a.shape[1]:
                raise SkillError('INVALID_ARGUMENT', f"lanes.{L['name']}.x ({lx}) outside image width {self.a.shape[1]}")
            L['x'] = int(round(lx))
            if L.get('bead_ul') is not None:
                L['bead_ul'] = float(number(L['bead_ul'], f"lanes.{L['name']}.bead_ul"))
            if L.get('standard_pmol') is not None:
                L['standard_pmol'] = float(number(L['standard_pmol'], f"lanes.{L['name']}.standard_pmol"))

        # band table
        cal = cfg.get('calibration')
        self.bands = []
        for b in cfg['bands']:
            b = dict(b)
            if b.get('length') is not None:
                b['length'] = float(number(b['length'], f"bands.{b['id']}.length"))
            if 'y' in b and b['y'] is not None:
                b['y'] = float(number(b['y'], f"bands.{b['id']}.y", positive=False))
            else:
                if not cal or b.get('length') is None:
                    raise SkillError('INVALID_ARGUMENT', f"band {b['id']} has no y and no calibration")
                b['y'] = float(size_to_y(b['length'], cal))
            self.bands.append(b)
        self.blen = {b['id']: b.get('length') for b in self.bands}
        self.anchor_flagged = set()

    def _col_slice(self, x):
        x0 = max(0, x - self.hw)
        x1 = min(self.a.shape[1], x + self.hw + 1)
        if x1 <= x0:
            raise SkillError('INVALID_ARGUMENT', f'lane x={x} yields empty column window')
        return slice(x0, x1)

    def profile(self, x):
        p = np.median(self.a[self.y0:self.y1, self._col_slice(x)], axis=1)
        bg = uniform_filter1d(minimum_filter1d(p, self.bgw), self.bgw)
        return p - bg

    def lane_shift(self, L, d, yy):
        an = dict(self.cfg.get('anchor') or {})
        an.update(L.get('anchor') or {})
        if not an:
            return 0.0
        lo = float(number(an['lo'], 'anchor.lo', positive=False))
        hi = float(number(an['hi'], 'anchor.hi', positive=False))
        ref = float(number(an['ref'], 'anchor.ref', positive=False))
        w = (yy >= lo) & (yy <= hi)
        if not w.any():
            raise SkillError('INVALID_ARGUMENT', f"anchor window [{lo}, {hi}] falls outside profile rows [{self.y0}, {self.y1}]")
        if an.get('mode', 'max') == 'centroid':
            dd = d[w].clip(0)
            s_dd = float(dd.sum())
            if not math.isfinite(s_dd) or s_dd <= 0:
                self.anchor_flagged.add(L['name'])
                return 0.0
            return float((dd * yy[w]).sum() / s_dd - ref)
        return float(yy[w][np.argmax(d[w])] - ref)

    def fit(self):
        f = self.cfg.get('fit') or {}
        tol = float(number(f.get('centre_tolerance', 2), 'fit.centre_tolerance'))
        s0 = float(number(f.get('sigma_init', 2.5), 'fit.sigma_init'))
        smin = float(number(f.get('sigma_min', 1.5), 'fit.sigma_min'))
        smax = float(number(f.get('sigma_max', 4.5), 'fit.sigma_max'))
        if smin >= smax:
            raise SkillError('INVALID_ARGUMENT', f'fit.sigma_min ({smin}) must be < fit.sigma_max ({smax})')
        if not (smin <= s0 <= smax):
            raise SkillError('INVALID_ARGUMENT', f'fit.sigma_init ({s0}) must be within [sigma_min={smin}, sigma_max={smax}]')
        raw_range = f.get('range', [self.y0, self.y1])
        r0 = float(number(raw_range[0], 'fit.range[0]', positive=False))
        r1 = float(number(raw_range[1], 'fit.range[1]', positive=False))
        if r0 >= r1:
            raise SkillError('INVALID_ARGUMENT', f'fit.range [{r0}, {r1}] must have r0 < r1')
        yy = np.arange(self.y0, self.y1).astype(float)
        out = {}
        for L in self.lanes:
            if L.get('role', 'sample') in ('marker', 'blank', 'skip'):
                continue
            x = int(L['x'])
            d = self.profile(x)
            s = self.lane_shift(L, d, yy)
            p0, lo, hi = [], [], []
            for b in self.bands:
                c = b['y'] + s
                i = int(np.clip(round(c) - self.y0, 0, len(d) - 1))
                p0 += [max(d[i], 0.5), c, s0]; lo += [0, c - tol, smin]; hi += [np.inf, c + tol, smax]
            m = (yy >= r0 + s) & (yy <= r1 + s)
            if m.sum() < len(p0):
                raise SkillError('INVALID_ARGUMENT', f"lane {L['name']}: fit range [{r0}, {r1}] has too few rows")
            try:
                p, _ = curve_fit(gsum, yy[m], d[m], p0=p0, bounds=(lo, hi), maxfev=50000)
            except (RuntimeError, ValueError) as exc:
                raise SkillError('FIT_FAILED', f"lane {L['name']}: Gaussian band fit failed: {exc}") from exc
            raw = self.a[self.y0:self.y1, self._col_slice(x)]
            res = {}
            for j, b in enumerate(self.bands):
                c = p[3 * j + 1]
                k = int(round(c)) - self.y0
                win = raw[max(k - 2, 0):max(0, k + 3)]
                clipped_px = int((win >= self.sat).sum()) if (self.sat_known and win.size) else 0
                res[b['id']] = dict(area=float(p[3 * j] * p[3 * j + 2] * np.sqrt(2 * np.pi)), y=float(c),
                                    sigma=float(p[3 * j + 2]), clip=clipped_px)
            res['_shift'] = s
            res['_rms'] = float(np.sqrt(np.mean((d[m] - gsum(yy[m], *p)) ** 2)))
            out[L['name']] = res
        self.fits = out
        return out

    def molar(self, lane, bid):
        L = self.blen.get(bid)
        if not L:
            raise SkillError('INVALID_ARGUMENT', f'band {bid} has no length; cannot convert to molar')
        return self.fits[lane][bid]['area'] / L

    def metrics(self):
        rows = []
        for mt in self.cfg.get('metrics', []):
            tags = set(mt.get('lanes_with_tag', []))
            for L in self.lanes:
                n = L['name']
                if n not in self.fits or (tags and not tags & set(L.get('tags', []))):
                    continue
                num_val = sum(self.molar(n, b) for b in mt['numerator'])
                den_val = sum(self.molar(n, b) for b in mt['denominator'])
                cn = [b for b in mt['numerator'] if self.fits[n][b]['clip']]
                cd = [b for b in mt['denominator'] if self.fits[n][b]['clip'] and b not in mt['numerator']]
                bound = '~' if cn and cd else '>=' if cn else '<=' if cd else ''
                rows.append(dict(lane=n, metric=mt['name'], value=num_val / den_val if den_val > 0 else float('nan'),
                                 bound=bound, clipped=';'.join(cn + cd)))
        self.metric_rows = rows
        return rows

    def amounts(self):
        am = self.cfg.get('amounts')
        if not am:
            self.amount_rows = []
            return []
        rows = []
        for L in self.lanes:
            n = L['name']
            if n not in self.fits or 'bead_ul' not in L:
                continue
            if am.get('lanes_with_tag') and not set(am['lanes_with_tag']) & set(L.get('tags', [])):
                continue
            for b in am['bands']:
                rows.append(dict(lane=n, band=b, per_unit=self.molar(n, b) / L['bead_ul'], clip=self.fits[n][b]['clip']))
        ref = am.get('reference')
        if ref:
            matches = [x['per_unit'] for x in rows if x['lane'] == ref['lane'] and x['band'] == ref['band']]
            if not matches:
                raise SkillError('INVALID_ARGUMENT', f"amounts.reference {ref['lane']}/{ref['band']} not found in fitted amount lanes")
            r_val = matches[0]
            if not math.isfinite(r_val) or r_val <= 0:
                raise SkillError('INVALID_ARGUMENT', f"amounts.reference {ref['lane']}/{ref['band']} has non-positive signal")
            for x in rows:
                x['relative'] = x['per_unit'] / r_val
        self.amount_rows = rows
        return rows

    def standards(self):
        """Absolute pmol from standard lanes (role: standard, standard_pmol, standard_band)."""
        st = [L for L in self.lanes if L.get('role') == 'standard' and L['name'] in self.fits]
        if not st:
            return None
        ref_band = st[0]['standard_band']
        ref_len = self.blen.get(ref_band)
        distinct_std_bands = {L['standard_band'] for L in st}
        if len(distinct_std_bands) > 1 and (not ref_len or any(not self.blen.get(b) for b in distinct_std_bands)):
            raise SkillError('INVALID_ARGUMENT', 'multiple distinct standard_band species require positive band lengths')
        pts = []
        norm_pts = []
        for L in st:
            b = L['standard_band']
            if b not in self.fits[L['name']]:
                raise SkillError('INVALID_ARGUMENT', f"standard_band {b!r} not found in lane {L['name']!r}")
            pmol = float(number(L.get('standard_pmol'), f"lanes.{L['name']}.standard_pmol"))
            area = self.fits[L['name']][b]['area']
            clip = self.fits[L['name']][b]['clip']
            b_len = self.blen.get(b)
            norm_area = area * (float(ref_len) / float(b_len)) if (len(distinct_std_bands) > 1 and ref_len and b_len) else area
            pts.append(dict(lane=L['name'], band=b, pmol=pmol, area=area, clip=clip))
            norm_pts.append(dict(lane=L['name'], pmol=pmol, norm_area=norm_area, clip=clip))
        usable = [p for p in norm_pts if not p['clip']]
        out = dict(points=pts, usable=len(usable), standard_band=ref_band, standard_band_length=ref_len)
        if len(usable) >= 2 and len({p['pmol'] for p in usable}) >= 2:
            k, c = np.polyfit([p['pmol'] for p in usable], [p['norm_area'] for p in usable], 1)
            k_f, c_f = float(k), float(c)
            if not math.isfinite(k_f) or k_f <= 0:
                out.update(
                    slope_raw=k_f,
                    intercept_raw=c_f,
                    slope_valid=False,
                    note=f'non-positive standard-curve slope ({k_f:.4g} area/pmol); pmol calibration refused',
                )
            else:
                out.update(area_per_pmol=k_f, intercept=c_f, slope_valid=True)
        elif len(usable) >= 1:
            k_f = float(np.mean([p['norm_area'] / p['pmol'] for p in usable]))
            if not math.isfinite(k_f) or k_f <= 0:
                out.update(
                    slope_raw=k_f,
                    slope_valid=False,
                    note='usable standard has non-positive signal; pmol calibration refused',
                )
            else:
                note = (
                    'one unclipped standard: line through the origin; add more standards'
                    if len(usable) == 1
                    else 'duplicate-concentration standards only: line through the origin; add distinct concentrations'
                )
                out.update(area_per_pmol=k_f, intercept=0.0, slope_valid=True, note=note)
        elif norm_pts:
            # saturated standards only give an upper bound for unclipped sample bands
            k = max(p['norm_area'] / p['pmol'] for p in norm_pts)
            out['area_per_pmol_lower_bound'] = k
            out['note'] = ('standards clipped: true area/pmol >= this value, so sample pmol = area / this value '
                           'is an upper bound (valid for unclipped sample bands only)')
        return out


# ---------------------------------------------------------------- plots (rules: _shared/FIGURES.md)
def _xpos(lanes, sizes):
    xs, x = [], 0.0
    for n in sizes:
        for _ in range(n):
            xs.append(x); x += 1
        x += 0.5
    return np.array(xs[:len(lanes)])


def plot_gel(g, stem):
    pc = g.cfg.get('plots', {}).get('gel')
    if not pc:
        return
    x0, x1, y0, y1 = pc['crop']
    fig, ax = labstyle.figure('image', size=pc.get('size'))
    sub = g.a[y0:y1, x0:x1]
    vmax = pc.get('vmax', np.percentile(sub, 99.5)) or 1.0
    ax.imshow(np.clip(sub / vmax, 0, 1) ** pc.get('gamma', 0.7), cmap='gray', aspect='auto', extent=[x0, x1, y1, y0])
    for L in g.lanes:
        ax.text(L['x'], y0 - 3, L.get('label', L['name']), ha='center', va='bottom', fontsize=7)
    for grp in pc.get('groups', []):
        xs = [L['x'] for L in g.lanes if L['name'] in grp['lanes']]
        if xs:
            yy = y0 - 0.09 * (y1 - y0)
            ax.plot([min(xs) - 4, max(xs) + 4], [yy, yy], color=labstyle.INK, lw=0.6, clip_on=False)
            ax.text(np.mean([min(xs), max(xs)]), yy - 1, grp['label'], ha='center', va='bottom', fontsize=7)
    for an in pc.get('annotate', []):
        ax.annotate(an['text'], (x1, an['y']), (x1 + 0.03 * (x1 - x0), an['y']), fontsize=7, va='center',
                    annotation_clip=False, arrowprops=dict(arrowstyle='-', lw=0.5, color=labstyle.MUTED))
    ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
    labstyle.save(fig, stem, caption=pc.get('caption') or 'Annotated gel crop with lane labels and expected band sizes.')
    # source pixels per PNG pixel (300 dpi); x and y differ because the crop is stretched to the figure
    box, (w, h) = ax.get_position(), fig.get_size_inches()
    return (x1 - x0) / (box.width * w * 300), (y1 - y0) / (box.height * h * 300)


def plot_metrics(g, stem):
    pc = g.cfg.get('plots', {}).get('metrics')
    if not pc:
        return
    lanes, mets = pc['lanes'], pc['metrics']
    xs = _xpos(lanes, pc.get('group_sizes', [len(lanes)]))
    val = {(r['lane'], r['metric']): r for r in g.metric_rows}
    fig, ax = labstyle.figure(pc.get('kind', 'single' if len(lanes) <= 4 else 'double'), ncols=1, size=pc.get('size'))
    w = 0.8 / len(mets)
    ax.set_ylim(0, 100)
    for i, m in enumerate(mets):
        xx = xs + (i - (len(mets) - 1) / 2) * w
        rows = [val.get((n, m['name'])) for n in lanes]
        v = [r['value'] * 100 if r else np.nan for r in rows]
        col = m.get('color', labstyle.STAGES[min(i, 3)] if len(mets) > 1 else labstyle.BLUE)
        bars = ax.bar(xx, v, w * 0.9, color=col, label=m['label'])
        labstyle.bar_labels(ax, bars, prefix=[('≥' if r and r['bound'] == '>=' else '≤' if r and r['bound'] == '<=' else '') for r in rows])
    if pc.get('target'):
        labstyle.target_line(ax, pc['target'], f"{pc['target']}%")
    groups = [(lab['text'], [xs[lanes.index(n)] for n in lab['lanes']]) for lab in pc.get('group_labels', [])]
    labstyle.group_axis(ax, xs, [pc.get('tick_labels', {}).get(n, n) for n in lanes], groups)
    ax.set_ylabel(pc.get('ylabel', 'Efficiency (%)'))
    if len(mets) > 1:
        ax.legend(loc='upper left', bbox_to_anchor=(0, 1.12), ncol=len(mets))
    labstyle.save(fig, stem, caption=pc.get('caption') or 'Molar band-ratio metrics per lane from Gaussian band integration.')


def plot_amounts(g, stem):
    pc = g.cfg.get('plots', {}).get('amounts')
    if not pc or not g.amount_rows:
        return
    lanes = pc['lanes']
    xs = _xpos(lanes, pc.get('group_sizes', [len(lanes)]))
    key = 'relative' if 'relative' in g.amount_rows[0] else 'per_unit'
    val = {(r['lane'], r['band']): r for r in g.amount_rows}
    fig, ax = labstyle.figure(pc.get('kind', 'single' if len(lanes) <= 4 else 'double'), ncols=1, size=pc.get('size'))
    bottom = np.zeros(len(lanes))
    for i, s_ in enumerate(pc['stack']):
        v = np.array([val[(n, s_['band'])][key] for n in lanes])
        ax.bar(xs, v, 0.7, bottom=bottom, color=s_.get('color', labstyle.STAGES[min(i, 3)]), edgecolor='white',
               lw=0.6, label=s_['label'])
        bottom += v
    clip = [any(val[(n, s_['band'])]['clip'] for s_ in pc['stack']) for n in lanes]
    ymax = bottom.max() * 1.15 if bottom.max() > 0 else 1.0
    ax.set_ylim(0, ymax)
    for x, b, c in zip(xs, bottom, clip):
        ax.text(x, b + ymax * 0.01, ('≥' if c else '') + f'{b:.1f}', ha='center', va='bottom', fontsize=7)
    groups = [(lab['text'], [xs[lanes.index(n)] for n in lab['lanes']]) for lab in pc.get('group_labels', [])]
    labstyle.group_axis(ax, xs, [pc.get('tick_labels', {}).get(n, n) for n in lanes], groups)
    ax.set_ylabel(pc.get('ylabel', 'Relative amount'))
    ax.legend(loc='upper left')
    labstyle.save(fig, stem, caption=pc.get('caption') or 'Stacked molar amounts per lane normalized by loaded sample volume.')


# ---------------------------------------------------------------- main
def write_csv(path, rows):
    if not rows:
        return
    osi_run.write_safe_csv(path, rows, fieldnames=list(rows[0].keys()))


def record(run, g, st, bf):
    """Controls, QC checks and metrics for summary.json and run.osi.json."""
    roles = {L.get('role', 'sample') for L in g.lanes}
    named = g.cfg.get('controls') or {}
    run.control('size_marker', 'marker' in roles)
    run.control('amount_standard', 'standard' in roles)
    for kind in named.get('present') or []:
        run.control(kind, True)
    for kind in named.get('missing') or ([] if named.get('present') else ['no_enzyme_control']):
        run.control(kind, False)
    clipped = {r['lane'] for r in bf if r['clip']}
    for n in g.fits:
        if not g.sat_known:
            run.check('band_clipping', 'not_evaluated', sample=n, detail='floating-point image without explicit saturation ceiling')
        else:
            run.check('band_clipping', 'flagged' if n in clipped else 'pass', sample=n)
        if n in g.anchor_flagged:
            run.check('lane_anchor', 'flagged', sample=n, detail='centroid anchor window had zero signal above background')
    if st:
        std_ok = st['usable'] >= 2 and st.get('area_per_pmol') is not None and st['area_per_pmol'] > 0
        run.check('standards_unclipped', 'pass' if std_ok else 'flagged', detail=st.get('note'))
    else:
        run.check('standards_unclipped', 'missing_evidence', detail='no amount standard on the gel')
    for r in g.metric_rows:
        run.metric(r['metric'], r['value'] * 100, '%', sample=r['lane'], bound=r['bound'],
                   missing=['an unclipped exposure'] if r['bound'] == '~' else ())
    ref = g.cfg.get('amounts', {}).get('reference') if g.amount_rows else None
    ref_clip = bool(ref and g.fits[ref['lane']][ref['band']]['clip'])
    for r in g.amount_rows:
        if ref and (r['lane'], r['band']) == (ref['lane'], ref['band']):
            continue                                    # 1 by definition
        op = '~' if r['clip'] and ref_clip else '>=' if r['clip'] else '<=' if ref_clip else ''
        run.metric(f"relative_amount_{r['band']}" if ref else f"amount_per_ul_{r['band']}",
                   r['relative' if ref else 'per_unit'], '1' if ref else '{a.u.}/uL', sample=r['lane'], bound=op,
                   missing=['an unclipped exposure'] if op == '~' else ())
    run.table('band_fits.csv')
    if g.metric_rows:
        run.table('metrics.csv', 'grouped')
    if g.amount_rows:
        run.table('amounts.csv', 'grouped')


def run(cfg_path, image=None, outdir=None, compare=None, plots=True):
    cfg = _validate_gel_config(osi_run.load_strict_yaml(cfg_path), image_override=image)
    base = os.path.dirname(os.path.abspath(cfg_path))
    img = image or os.path.join(base, cfg['image'])
    outdir = outdir or os.path.join(base, cfg.get('outdir', 'gel_quant_out'))
    rec = osi_run.Run('gel_quant', outdir, cfg)
    rec.calibration = image_scale(img, cfg.get('um_per_px'), cfg.get('px_per_um'))
    os.makedirs(outdir, exist_ok=True)
    rec.input(cfg_path)
    rec.input(img)
    g = Gel(cfg, img)
    g.fit(); g.metrics(); g.amounts(); st = g.standards()
    bf = [dict(lane=n, band=b, **v) for n, r in g.fits.items() for b, v in r.items() if not b.startswith('_')]
    # Compute calibrated pmol BEFORE writing band_fits.csv so pmol is never discarded!
    if st and st.get('area_per_pmol') is not None and st['area_per_pmol'] > 0:
        std_band = st.get('standard_band')
        std_len = st.get('standard_band_length')
        for r in bf:
            b_len = g.blen.get(r['band'])
            if r['band'] == std_band:
                len_scale = 1.0
            elif std_len and b_len:
                len_scale = float(std_len) / float(b_len)
            else:
                r['pmol'] = None
                r['pmol_bound'] = ''
                r['pmol_status'] = 'refused'
                continue
            raw_pmol = ((r['area'] - st['intercept']) / st['area_per_pmol']) * len_scale
            if not math.isfinite(raw_pmol) or raw_pmol < 0:
                r['pmol'] = None
                r['pmol_bound'] = ''
                r['pmol_status'] = 'refused'
            elif r['clip']:
                r['pmol'] = raw_pmol
                r['pmol_bound'] = '>='
                r['pmol_status'] = 'bound'
            else:
                r['pmol'] = raw_pmol
                r['pmol_bound'] = ''
                r['pmol_status'] = 'measured'
    write_csv(os.path.join(outdir, 'band_fits.csv'), bf)
    write_csv(os.path.join(outdir, 'metrics.csv'), g.metric_rows)
    write_csv(os.path.join(outdir, 'amounts.csv'), g.amount_rows)
    summary = dict(image=os.path.basename(img), um_per_px=rec.calibration['umPerPx'],
                   uncalibrated=rec.calibration['umPerPx'] is None, saturation=g.sat,
                   saturation_known=g.sat_known,
                   lanes={L['name']: L['x'] for L in g.lanes},
                   fit_rms={n: r['_rms'] for n, r in g.fits.items()},
                   lane_shift={n: r['_shift'] for n, r in g.fits.items()}, standards=st)
    if compare:
        g2 = Gel(_validate_gel_config(osi_run.load_strict_yaml(cfg_path), image_override=compare), compare)
        g2.fit(); g2.metrics()
        v2 = {(r['lane'], r['metric']): r for r in g2.metric_rows}
        cmp_rows = [dict(lane=r['lane'], metric=r['metric'], value=r['value'], value_compare=v2[(r['lane'], r['metric'])]['value'],
                         clipped=r['clipped'], clipped_compare=v2[(r['lane'], r['metric'])]['clipped']) for r in g.metric_rows]
        write_csv(os.path.join(outdir, 'compare.csv'), cmp_rows)
        un = [abs(c['value'] - c['value_compare']) for c in cmp_rows if not c['clipped'] and not c['clipped_compare']]
        summary['compare_max_abs_diff_unclipped'] = max(un) if un else None
        rec.input(compare)
        rec.table('compare.csv')
    record(rec, g, st, bf)
    if plots:
        shown = plot_gel(g, os.path.join(outdir, 'gel_annotated'))
        um = rec.calibration['umPerPx']
        if shown:
            png_fh, _ = osi_run.open_regular_nofollow(os.path.join(outdir, 'gel_annotated.png'))
            with png_fh:
                with Image.open(png_fh) as png:
                    wide, high = png.size
            summary['gel_annotated_scale'] = dict(umPerExportedPx=um and dict(x=um * shown[0], y=um * shown[1]),
                                                  status=rec.calibration['status'], renderedWidthPx=wide, renderedHeightPx=high,
                                                  cropPx=cfg['plots']['gel']['crop'])
        plot_metrics(g, os.path.join(outdir, 'metrics'))
        plot_amounts(g, os.path.join(outdir, 'amounts'))
    rec.write(summary)
    return g, summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    ap.add_argument('config'); ap.add_argument('--image'); ap.add_argument('--outdir'); ap.add_argument('--compare')
    ap.add_argument('--no-plots', action='store_true')
    a = ap.parse_args()
    g, summ = run(a.config, a.image, a.outdir, a.compare, not a.no_plots)
    for r in g.metric_rows:
        print(f"{r['lane']:12s} {r['metric']:14s} {r['bound']:>2s}{r['value']*100:5.1f}%  {r['clipped']}")
    if summ.get('standards'):
        print('standards:', json.dumps(summ['standards']))


if __name__ == '__main__':
    main()
