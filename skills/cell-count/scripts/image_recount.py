#!/usr/bin/env python3
"""Raw-image fluorescence recount for Invitrogen Countess 3 / 3 FL exports.

    python3 image_recount.py PATH [PATH ...] [--channel CFP] [--bleed-channel GFP]
        [--bleed-mode auto|none|linear] [--bleed-regex REGEX]
        [--group-regex REGEX] [--k-sigma 3.0] [--outdir DIR] [--no-plots]

Uses Brightfield object ellipses from Cloud.json for cell locations only, measures
per-object net fluorescence from the raw channel TIFF(s) against a local cell-free
annulus background, and gates positive cells from the data:
  - Single-channel reads: leftmost prominent negative-population KDE mode + k * robust
    left-tail SD (works even when >80% of cells are positive or N is small).
  - Dual-channel bleed-through reads (e.g. eYFP bleed into CFP): 1D Radon peak-sharpness
    projection across candidate slopes beta in [0.05, 0.90] to align the tight lower
    negative bleed ridge (primary_neg = alpha + beta * bleed), then leftmost-mode gating
    on the residual.
  - Reports both hard-gated positives (k SD, default 3 SD, plus k+1 SD strict bound)
    and reflected-mode excess (1 - 2 * P(x <= mode)), which captures dim positive cells
    overlapping the right shoulder of the negative peak.

Outputs:
  recount_reads.csv, recount_groups.csv, recount_summary.json, run.osi.json,
  recount_comparison.{pdf,png,caption.txt}, recount_diagnostics.{pdf,png,caption.txt}
"""
import argparse
import csv
import glob
import io
import json
import math
import os
import re
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.signal import find_peaks

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
import labstyle
import osi_run
from osi_run import SkillError


FLAT_BACKGROUND = 20.0      # 8-bit baseline; scaled automatically for 12/14/16-bit TIFFs
CHANNEL_NAME_RE = re.compile(r'^[A-Za-z0-9_-]{1,32}$')
MAX_DIAG_PANELS = 16


def _validate_channel_token(value, where, allow_empty=False):
    if value is None or value == '':
        if allow_empty:
            return ''
        raise SkillError('INVALID_ARGUMENT', f'{where} must be a non-empty alphanumeric channel identifier')
    if not isinstance(value, str) or not CHANNEL_NAME_RE.fullmatch(value):
        raise SkillError('INVALID_ARGUMENT', f'invalid {where} {value!r}: expected 1..32 letters, digits, _ or -')
    return value


def wilson(k, n, z=1.96):
    if not (math.isfinite(k) and math.isfinite(n) and n > 0 and 0 <= k <= n):
        return float('nan'), float('nan')
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt(max(0.0, p * (1.0 - p) / n + z * z / (4.0 * n * n))) / d
    return max(0.0, 100.0 * (c - h)), min(100.0, 100.0 * (c + h))


def poisson_moi(frac):
    if not (math.isfinite(frac) and 0.0 <= frac < 1.0):
        return float('nan')
    return -math.log(1.0 - frac)


def find_exports(paths):
    """Find all Countess read prefixes (<dir>/<stem>) that have both CSV and Cloud.json."""
    csvs = []
    for raw_p in paths:
        p = osi_run.check_no_symlink_ancestors(raw_p)
        if os.path.isfile(p) and p.endswith('.csv'):
            cands = [p]
        else:
            cands = glob.glob(os.path.join(glob.escape(p), '**', '*.csv'), recursive=True)
        for c in cands:
            if os.path.islink(c):
                raise SkillError('INVALID_ARGUMENT', f'refusing to access symlink target: {os.path.basename(c)}')
            try:
                fh, _ = osi_run.open_regular_nofollow(c)
                with fh:
                    if osi_run.decode_text_bytes(fh.read(256)).startswith('Count ID'):
                        csvs.append(c)
            except (UnicodeDecodeError, OSError):
                pass
    out = []
    for c in sorted(set(csvs)):
        prefix = c[:-4]
        if os.path.lexists(prefix + '_Cloud.json'):
            out.append(prefix)
    return out


def ellipse_mask(shape, cx, cy, a, b, th_deg, scale, radius):
    h, w = shape
    x0 = max(0, int(cx) - radius)
    x1 = min(w, int(cx) + radius + 1)
    y0 = max(0, int(cy) - radius)
    y1 = min(h, int(cy) + radius + 1)
    if y1 <= y0 or x1 <= x0:
        return (slice(0, 0), slice(0, 0)), np.zeros((0, 0), dtype=bool)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    t = math.radians(th_deg)
    dx = xx - cx
    dy = yy - cy
    ct, st = math.cos(t), math.sin(t)
    u = dx * ct + dy * st
    v = -dx * st + dy * ct
    sa = max(a * scale, 1e-3)
    sb = max(b * scale, 1e-3)
    return (slice(y0, y1), slice(x0, x1)), (u / sa) ** 2 + (v / sb) ** 2 <= 1.0


def leftmost_neg_mode(x, bw=0.75, scale=1.0):
    """Find the leftmost prominent negative-population KDE mode, left-tail SD, and reflected excess.

    Normalizes by `scale` (1.0 for 8-bit, 16.06/64.25/257.0 for 12/14/16-bit) so KDE bandwidth
    and debris thresholds adapt dynamically across bit depths while keeping 8-bit math exact.
    """
    scale = float(scale) if (math.isfinite(scale) and scale > 0) else 1.0
    x = np.asarray(x, dtype=float) / scale
    n = len(x)
    if n < 10:
        med = float(np.median(x)) if n else 0.0
        return med * scale, 0.5 * scale, 0.0

    lo = float(np.percentile(x, 0.5)) - 1.0
    hi = min(float(np.percentile(x, 95)) + 1.0, max(lo + 16.0, float(np.percentile(x, 30)) + 10.0))
    if hi <= lo + 1.0:
        hi = lo + 5.0

    grid = np.linspace(lo, hi, 300)
    sub = x[(x >= lo - 3.0 * bw) & (x <= hi + 3.0 * bw)]
    if len(sub) < 8:
        sub = x
    dens = np.exp(-0.5 * ((grid[:, None] - sub[None, :]) / bw) ** 2).mean(axis=1) * (len(sub) / n)
    min_dist = max(1, int(1.5 / (grid[1] - grid[0])))
    peaks, _ = find_peaks(dens, prominence=max(1e-4, 0.12 * float(dens.max())), distance=min_dist)
    # Ignore sub-zero dark-debris bumps (e.g. dead cells absorbing background haze) when a real >= -0.5 peak exists
    valid_peaks = [p for p in peaks if dens[p] >= 0.25 * float(dens.max()) and grid[p] >= -0.5]
    if not valid_peaks:
        valid_peaks = [p for p in peaks if dens[p] >= 0.25 * float(dens.max())]
    k = int(valid_peaks[0]) if valid_peaks else int(np.argmax(dens))
    mode = float(grid[k])
    peak_val = float(dens[k])

    below = x[x <= mode]
    frac_below = float((x < mode).mean() + 0.5 * (x == mode).mean())
    refl = max(0.0, 1.0 - 2.0 * frac_below)

    left = np.where(dens[:k + 1] <= 0.5 * peak_val)[0]
    hwhm_sd = float(math.sqrt(max(0.35 ** 2, ((mode - grid[left[-1]]) / 1.1774) ** 2 - bw ** 2))) if len(left) else float('inf')
    if len(below) >= 8:
        mad_sd = float(1.4826 * np.median(mode - below))
        sd = min(mad_sd, hwhm_sd) if math.isfinite(hwhm_sd) else mad_sd
    else:
        sd = hwhm_sd if math.isfinite(hwhm_sd) else bw
    return mode * scale, max(sd, 0.35) * scale, refl


def fit_bleed_radon(bleed, primary, bw=0.8, scale_bleed=1.0, scale_primary=1.0):
    """Find optical bleed slope beta maximizing leftmost negative ridge sharpness."""
    sb = float(scale_bleed) if (math.isfinite(scale_bleed) and scale_bleed > 0) else 1.0
    sp = float(scale_primary) if (math.isfinite(scale_primary) and scale_primary > 0) else 1.0
    bleed_raw = np.asarray(bleed, dtype=float)
    primary_raw = np.asarray(primary, dtype=float)
    bleed_n = bleed_raw / sb
    primary_n = primary_raw / sp
    mask = bleed_n > np.percentile(bleed_n, 15)
    if mask.sum() < 20:
        mask = np.ones(len(bleed_n), dtype=bool)
    gm, cm = bleed_n[mask], primary_n[mask]

    best_score, best_beta_n = -1.0, 0.0
    for beta_n in np.linspace(0.0, 0.90, 91):
        r = cm - beta_n * gm
        lo = float(np.percentile(r, 0.5)) - 1.0
        hi = min(float(np.percentile(r, 55)) + 4.0, lo + 20.0)
        if hi <= lo + 1.0:
            hi = lo + 5.0
        grid = np.linspace(lo, hi, 150)
        sub = r[(r >= lo - 2.0) & (r <= hi + 2.0)]
        if len(sub) < 12:
            continue
        dens = np.exp(-0.5 * ((grid[:, None] - sub[None, :]) / bw) ** 2).mean(axis=1) * (len(sub) / len(r))
        peaks, _ = find_peaks(dens, prominence=max(1e-4, 0.05 * float(dens.max())))
        score = float(dens[peaks[0]]) if len(peaks) else float(dens.max())
        if score > best_score:
            best_score, best_beta_n = score, float(beta_n)

    best_beta = best_beta_n * (sp / sb)
    resid = primary_raw - best_beta * bleed_raw
    alpha, rsd, refl = leftmost_neg_mode(resid, bw=bw, scale=sp)
    return alpha, best_beta, rsd, refl, resid - alpha


def _infer_intensity_scale(raw_arr, float_2d, tiff_max_sample=None):
    """Return sensor full-scale factor relative to 8-bit [0..255] (1.0 for uint8, 257.0 for 16-bit uint16)."""
    if raw_arr.dtype == np.uint8:
        return 1.0
    if raw_arr.dtype == np.uint16:
        if tiff_max_sample is not None and 255.0 <= tiff_max_sample <= 65535.0:
            return float(tiff_max_sample) / 255.0
        return 65535.0 / 255.0
    mx = float(np.nanmax(float_2d)) if float_2d.size else 0.0
    return (mx / 255.0) if mx > 512.0 else 1.0


def load_tiff_with_scale(path):
    """Load 2D or RGB/RGBA fluorescence/BF TIFF into (2D float64 array, dynamic_scale) via O_NOFOLLOW."""
    fh, _ = osi_run.open_regular_nofollow(path)
    with fh:
        with Image.open(fh) as im:
            tiff_max_sample = None
            tag_v2 = getattr(im, 'tag_v2', None)
            if tag_v2 is not None and 281 in tag_v2:
                v281 = tag_v2[281]
                if isinstance(v281, (tuple, list)):
                    v281 = v281[0] if v281 else None
                if isinstance(v281, (int, float)) and v281 > 0:
                    tiff_max_sample = float(v281)
            raw = np.asarray(im)
    if raw.ndim == 2:
        arr2d = raw.astype(float)
    elif raw.ndim == 3 and raw.shape[2] in (1, 3, 4):
        if raw.shape[2] == 1:
            arr2d = raw[..., 0].astype(float)
        else:
            # Max across RGB preserves false-coloured single-channel exports (CFP/GFP/RFP) and grayscale R=G=B alike
            arr2d = np.max(raw[..., :3], axis=2).astype(float)
    else:
        raise SkillError('INVALID_ARGUMENT', f'unsupported TIFF dimensions {raw.shape} in {os.path.basename(path)}')
    return arr2d, _infer_intensity_scale(raw, arr2d, tiff_max_sample=tiff_max_sample)


def load_tiff(path):
    return load_tiff_with_scale(path)[0]


def segment_bf_cells(bf_img, min_r=4.5, max_r=30.0, scale=1.0):
    """Segment cell ellipses directly from a Countess Brightfield TIFF (fallback for FL-based exports)."""
    bf = bf_img.astype(np.float32)
    small = bf[::4, ::4]
    bg_small = ndi.gaussian_filter(small, sigma=10.0)
    bg = ndi.zoom(bg_small, (bf.shape[0] / small.shape[0], bf.shape[1] / small.shape[1]), order=1)
    resid = bf - bg
    mad = float(np.median(np.abs(resid - np.median(resid)))) * 1.4826
    thr = max(8.0 * float(scale), 3.5 * mad)
    mask = np.abs(resid) > thr
    mask = ndi.binary_closing(mask, structure=np.ones((3, 3)))
    mask = ndi.binary_fill_holes(mask)
    mask = ndi.binary_opening(mask, structure=np.ones((3, 3)))

    lbl, ncomp = ndi.label(mask)
    if ncomp == 0:
        return []
    dist = ndi.distance_transform_edt(mask)
    dist_s = ndi.gaussian_filter(dist, sigma=1.2)
    peaks = (dist_s == ndi.maximum_filter(dist_s, size=7)) & (dist_s >= 3.5) & mask

    cells = []
    objs = ndi.find_objects(lbl)
    clump_id = 0
    min_area = math.pi * (min_r ** 2)
    for comp_idx, sl in enumerate(objs, start=1):
        if sl is None:
            continue
        cmask = (lbl[sl] == comp_idx)
        area = int(cmask.sum())
        if area < min_area:
            continue
        p_sub = peaks[sl] & cmask
        py, px = np.nonzero(p_sub)
        y0, x0 = sl[0].start, sl[1].start
        if len(py) <= 1:
            ys, xs = np.nonzero(cmask)
            r_eq = math.sqrt(area / math.pi)
            if r_eq > max_r:
                continue
            dy, dx = ys - ys.mean(), xs - xs.mean()
            cov_xx = float(np.mean(dx * dx)) + 1e-6
            cov_yy = float(np.mean(dy * dy)) + 1e-6
            cov_xy = float(np.mean(dx * dy))
            tr = cov_xx + cov_yy
            det = max(0.0, (cov_xx - cov_yy) ** 2 + 4.0 * cov_xy ** 2)
            l1 = max(1.0, 0.5 * (tr + math.sqrt(det)))
            l2 = max(1.0, 0.5 * (tr - math.sqrt(det)))
            maj = min(max_r, 2.0 * math.sqrt(l1))
            mn = min(maj, max(min_r * 0.6, 2.0 * math.sqrt(l2)))
            ang = 0.5 * math.degrees(math.atan2(2.0 * cov_xy, cov_xx - cov_yy))
            cells.append({
                'PosX': float(xs.mean()) + x0, 'PosY': float(ys.mean()) + y0,
                'RadiusMajor': maj, 'RadiusMinor': mn, 'OrientationDegrees': ang,
                'IsValid': True, 'ClumpIndex': None,
            })
        else:
            ys, xs = np.nonzero(cmask)
            d2 = (ys[:, None] - py[None, :]) ** 2 + (xs[:, None] - px[None, :]) ** 2
            assign = np.argmin(d2, axis=1)
            cid = clump_id
            clump_id += 1
            for k in range(len(py)):
                sel = (assign == k)
                ka = int(sel.sum())
                if ka < math.pi * (min_r * 0.8) ** 2:
                    continue
                kys, kxs = ys[sel], xs[sel]
                r_eq = math.sqrt(ka / math.pi)
                if r_eq > max_r:
                    continue
                cells.append({
                    'PosX': float(kxs.mean()) + x0, 'PosY': float(kys.mean()) + y0,
                    'RadiusMajor': r_eq, 'RadiusMinor': r_eq, 'OrientationDegrees': 0.0,
                    'IsValid': True, 'ClumpIndex': cid,
                })
    return cells


def _finite_csv_num(raw, default=0.0):
    try:
        v = float(raw)
        return v if math.isfinite(v) else default
    except (TypeError, ValueError):
        return default


def measure_read(prefix, channel='CFP', bleed_channel='GFP', bleed_mode='auto',
                 bleed_regex=None, k_sigma=3.0, default_group=None):
    """Measure per-object net fluorescence and recount positives for a single Countess export."""
    channel = _validate_channel_token(channel, 'channel', allow_empty=False)
    bleed_channel = _validate_channel_token(bleed_channel, 'bleed_channel', allow_empty=True)
    csv_path = prefix + '.csv'
    json_path = prefix + '_Cloud.json'
    pri_path = f'{prefix}_{channel}.tiff'
    bld_path = f'{prefix}_{bleed_channel}.tiff' if bleed_channel else None

    if not os.path.lexists(pri_path):
        raise SkillError('NOT_FOUND', f'Missing channel TIFF: {os.path.basename(pri_path)}')
    if bleed_mode == 'linear':
        if not bleed_channel:
            raise SkillError('INVALID_ARGUMENT', 'bleed_mode=linear requires a non-empty --bleed-channel')
        if not bld_path or not os.path.lexists(bld_path):
            raise SkillError('NOT_FOUND', f'Missing bleed-channel TIFF required by bleed_mode=linear: {os.path.basename(bld_path or "")}')

    fh_csv, _ = osi_run.open_regular_nofollow(csv_path)
    with fh_csv:
        row = next(csv.DictReader(io.StringIO(osi_run.decode_text_bytes(fh_csv.read()), newline='')))
    fh_json, _ = osi_run.open_regular_nofollow(json_path)
    with fh_json:
        cloud = osi_run.strict_json_loads(fh_json.read())

    bf_list = [r for r in cloud.get('CellTypeResults', []) if r.get('CellType') == 'Brightfield']
    bf_fallback = False
    if bf_list:
        raw_cells = [c for c in bf_list[0].get('Cells', []) if c.get('IsValid', True)]
    else:
        bf_path = f'{prefix}_BF.tiff'
        if not os.path.lexists(bf_path):
            raise SkillError('INVALID_ARGUMENT', f'No Brightfield results in {os.path.basename(json_path)} and missing {os.path.basename(bf_path)}')
        bf_img, bf_scale = load_tiff_with_scale(bf_path)
        raw_cells = segment_bf_cells(bf_img, scale=bf_scale)
        bf_fallback = True

    cidx = None
    exc = None
    for r in cloud.get('CellTypeResults', []):
        cube = r.get('Cube') or {}
        if cube.get('Name') == channel:
            cidx = r.get('FluorescentIndex')
            exc = r.get('NormalizedLightIntensity')
            break

    pri_img, pri_scale = load_tiff_with_scale(pri_path)
    if bld_path and os.path.lexists(bld_path):
        bld_img, bld_scale = load_tiff_with_scale(bld_path)
        if bld_img.shape != pri_img.shape:
            raise SkillError('INVALID_ARGUMENT', f'Bleed channel shape {bld_img.shape} != primary {pri_img.shape}')
    else:
        bld_img, bld_scale = None, 1.0

    max_radius = float(max(pri_img.shape))
    validated_cells = []
    for c in raw_cells:
        try:
            px_v = float(c['PosX'])
            py_v = float(c['PosY'])
            rmaj = float(c['RadiusMajor'])
            rmin = float(c['RadiusMinor'])
            odeg = float(c.get('OrientationDegrees', 0.0))
        except (KeyError, TypeError, ValueError) as exc:
            raise SkillError('INVALID_ARGUMENT', f'malformed cell ellipse in {os.path.basename(json_path)}: {exc}') from None
        if not (
            math.isfinite(px_v) and math.isfinite(py_v)
            and math.isfinite(rmaj) and math.isfinite(rmin) and math.isfinite(odeg)
            and 0.0 < rmaj <= max_radius and 0.0 < rmin <= max_radius
        ):
            raise SkillError('INVALID_ARGUMENT', f'out-of-range or non-finite cell ellipse radius in {os.path.basename(json_path)}')
        validated_cells.append(c)

    occ = np.zeros(pri_img.shape, dtype=bool)
    for c in validated_cells:
        a, b = float(c['RadiusMajor']), float(c['RadiusMinor'])
        rad = int(math.ceil(max(a, b) * 1.15)) + 2
        sl, m = ellipse_mask(pri_img.shape, float(c['PosX']), float(c['PosY']), a, b, float(c.get('OrientationDegrees', 0.0)), 1.15, rad)
        occ[sl] |= m

    gbg_pri = float(np.median(pri_img[~occ])) if (~occ).any() else float(np.median(pri_img))
    gbg_bld = (float(np.median(bld_img[~occ])) if (~occ).any() else float(np.median(bld_img))) if bld_img is not None else float('nan')

    net_pri_list = []
    net_bld_list = []
    inst_pos_list = []
    clumped_list = []
    n_oob = 0

    for c in validated_cells:
        a, b, th = float(c['RadiusMajor']), float(c['RadiusMinor']), float(c.get('OrientationDegrees', 0.0))
        cx, cy = float(c['PosX']), float(c['PosY'])
        rad = int(math.ceil(max(a, b) * 2.0)) + 2
        sl, inner = ellipse_mask(pri_img.shape, cx, cy, a, b, th, 0.9, rad)
        if not inner.any():
            n_oob += 1
            continue
        _, m13 = ellipse_mask(pri_img.shape, cx, cy, a, b, th, 1.3, rad)
        _, m20 = ellipse_mask(pri_img.shape, cx, cy, a, b, th, 2.0, rad)
        ring = m20 & ~m13 & ~occ[sl]
        sub_p = pri_img[sl]
        bg_p = float(np.median(sub_p[ring])) if ring.sum() >= 30 else gbg_pri
        net_pri_list.append(float(sub_p[inner].mean()) - bg_p)
        if bld_img is not None:
            sub_b = bld_img[sl]
            bg_b = float(np.median(sub_b[ring])) if ring.sum() >= 30 else gbg_bld
            net_bld_list.append(float(sub_b[inner].mean()) - bg_b)
        else:
            net_bld_list.append(float('nan'))
        if cidx is not None and c.get('IsFluorescent') and cidx < len(c['IsFluorescent']):
            inst_pos_list.append(bool(c['IsFluorescent'][cidx]))
        else:
            inst_pos_list.append(False)
        clumped_list.append(c.get('ClumpIndex') is not None)

    net_pri = np.asarray(net_pri_list, dtype=float)
    net_bld = np.asarray(net_bld_list, dtype=float)
    inst_pos = np.asarray(inst_pos_list, dtype=bool)
    clumped = np.asarray(clumped_list, dtype=bool)

    sample = (row.get('Sample name') or '').strip() or os.path.basename(prefix)
    group = default_group(sample) if default_group else re.sub(r'([_-]rep|[_-])\d+$', '', sample, flags=re.I)

    use_bleed = False
    if bleed_mode == 'linear':
        use_bleed = True
    elif bleed_mode == 'auto' and bld_img is not None:
        if bleed_regex:
            use_bleed = bool(re.search(bleed_regex, sample, flags=re.I))
        else:
            use_bleed = len(net_bld) >= 30 and float(np.percentile(net_bld, 75)) > 6.0 * bld_scale

    warnings = []
    if n_oob:
        warnings.append(f'{sample} (ID {row.get("Count ID")}): excluded {n_oob} out-of-bounds object(s)')
    if use_bleed:
        alpha, beta, rsd, refl, resid = fit_bleed_radon(net_bld, net_pri, scale_bleed=bld_scale, scale_primary=pri_scale)
        pos_k = resid > k_sigma * rsd
        pos_strict = resid > (k_sigma + 1.0) * rsd
        method = f'linear_bleed({bleed_channel}->{channel})'
        gate_mode, gate_sd, gate_val = alpha, rsd, k_sigma * rsd
        bleed_slope = beta
    else:
        mode, sd, refl = leftmost_neg_mode(net_pri, scale=pri_scale)
        pos_k = net_pri > mode + k_sigma * sd
        pos_strict = net_pri > mode + (k_sigma + 1.0) * sd
        method = f'single_channel({channel})'
        gate_mode, gate_sd, gate_val = mode, sd, mode + k_sigma * sd
        bleed_slope = float('nan')

    n = len(net_pri)
    k_re = int(pos_k.sum())
    k_strict = int(pos_strict.sum())
    k_inst = int(inst_pos.sum())
    nc = ~clumped
    n_nc = int(nc.sum())
    k_re_nc = int((pos_k & nc).sum())
    ci_lo, ci_hi = wilson(k_re, n)
    agg_pct = 100.0 * float(clumped.mean()) if n else float('nan')
    flat_thresh = FLAT_BACKGROUND * pri_scale
    img_p995 = float(np.percentile(pri_img, 99.5)) if pri_img.size else 0.0
    cell_p99 = float(np.percentile(net_pri, 99)) if len(net_pri) else 0.0
    has_fg_contrast = ((img_p995 - gbg_pri) >= 10.0 * pri_scale) or (cell_p99 >= 10.0 * pri_scale)
    is_flat_dark = (gbg_pri < flat_thresh) and not has_fg_contrast

    if n < 100:
        warnings.append(f'{sample} (ID {row.get("Count ID")}): low cell count (n={n})')
    if math.isfinite(agg_pct) and agg_pct > 20.0:
        warnings.append(f'{sample} (ID {row.get("Count ID")}): high aggregation ({agg_pct:.1f}%)')
    if is_flat_dark:
        warnings.append(f'{sample} (ID {row.get("Count ID")}): flat/dark {channel} image (bg={gbg_pri:.1f})')
    csv_total = int(max(0.0, _finite_csv_num(row.get('Total cells counted'), 0.0)))
    inst_pct_val = round(100.0 * k_inst / n, 2) if n else float('nan')
    if bf_fallback:
        for cube_i in (1, 2):
            if (row.get(f'Cube {cube_i} name') or '').strip() == channel:
                pct_f = _finite_csv_num(row.get(f'Cube {cube_i} (%)'), float('nan'))
                if math.isfinite(pct_f):
                    inst_pct_val = round(pct_f, 2)
                k_inst = int(max(0.0, _finite_csv_num(row.get(f'Cube {cube_i} cells counted'), 0.0)))
                break
        csv_conc = max(0.0, _finite_csv_num(row.get('Total concentration'), 0.0))
        if csv_total > 0 and csv_conc > 0:
            est_conc = n * (csv_conc / csv_total)
            est_detail = f'est. {est_conc:.2e}/mL vs FL-only CSV {csv_conc:.2e}/mL, N_FL={csv_total}'
        else:
            est_detail = f'est. concentration refused (csv_total={csv_total}, FL-only CSV {csv_conc:.2e}/mL)'
        warnings.append(
            f'{sample} (ID {row.get("Count ID")}): FL-based count mode (no Brightfield objects in Cloud.json); '
            f'segmented n={n} total cells from BF TIFF ({est_detail})'
        )
    elif csv_total and csv_total != n:
        warnings.append(f'{sample} (ID {row.get("Count ID")}): CSV total ({csv_total}) != Cloud.json ({n})')

    rec = dict(
        count_id=row.get('Count ID'),
        sample=sample,
        group=group,
        time=row.get('Date & Time'),
        channel=channel,
        bleed_channel=bleed_channel if use_bleed else '',
        method=method,
        object_source='BF_image_fallback' if bf_fallback else 'Cloud.json_BF',
        n_objects=n,
        n_nonclumped=n_nc,
        n_out_of_bounds=n_oob,
        aggregation_pct=round(agg_pct, 2) if math.isfinite(agg_pct) else float('nan'),
        excitation=exc,
        bg_primary=round(gbg_pri, 2),
        bg_bleed=round(gbg_bld, 2) if not math.isnan(gbg_bld) else float('nan'),
        inst_pos=k_inst,
        inst_pct=inst_pct_val,
        recount_pos=k_re,
        recount_pct=round(100.0 * k_re / n, 2) if n else float('nan'),
        recount_ci_lo=round(ci_lo, 2) if math.isfinite(ci_lo) else float('nan'),
        recount_ci_hi=round(ci_hi, 2) if math.isfinite(ci_hi) else float('nan'),
        recount_strict_pos=k_strict,
        recount_strict_pct=round(100.0 * k_strict / n, 2) if n else float('nan'),
        recount_refl_pct=round(100.0 * refl, 2),
        recount_nonclumped_pos=k_re_nc,
        recount_nonclumped_pct=round(100.0 * k_re_nc / n_nc, 2) if n_nc else float('nan'),
        poisson_moi=round(poisson_moi(k_re / n), 3) if n else float('nan'),
        poisson_moi_refl=round(poisson_moi(refl), 3),
        gate_intercept_or_mode=round(gate_mode, 3),
        bleed_slope=round(bleed_slope, 4) if not math.isnan(bleed_slope) else float('nan'),
        gate_sd=round(gate_sd, 3),
        gate_threshold=round(gate_val, 3),
        k_sigma=k_sigma,
        source_prefix=os.path.basename(prefix),
        _flat_threshold=flat_thresh,
        _is_flat_dark=is_flat_dark,
        _csv_total=csv_total,
    )
    diag = dict(
        sample=sample, group=group, count_id=row.get('Count ID'),
        use_bleed=use_bleed, net_pri=net_pri, net_bld=net_bld,
        pos=pos_k, inst_pos=inst_pos, mode=gate_mode, slope=bleed_slope,
        sd=gate_sd, k_sigma=k_sigma, refl_pct=100.0 * refl,
    )
    return rec, diag, warnings


def summarize_groups(reads):
    groups = []
    order = []
    for r in reads:
        if r['group'] not in order:
            order.append(r['group'])
    for g in order:
        rs = [r for r in reads if r['group'] == g]
        n_tot = sum(r['n_objects'] for r in rs)
        k_inst = sum(r['inst_pos'] for r in rs)
        k_re = sum(r['recount_pos'] for r in rs)
        k_strict = sum(r['recount_strict_pos'] for r in rs)
        n_nc = sum(r['n_nonclumped'] for r in rs)
        k_re_nc = sum(r['recount_nonclumped_pos'] for r in rs)
        refl_pooled = sum(r['recount_refl_pct'] * r['n_objects'] for r in rs) / n_tot if n_tot else float('nan')
        lo, hi = wilson(k_re, n_tot)
        p_re = k_re / n_tot if n_tot else float('nan')
        if any(r.get('object_source') == 'BF_image_fallback' for r in rs):
            inst_pct_g = round(float(np.nanmean([r['inst_pct'] for r in rs])), 2) if rs else float('nan')
        else:
            inst_pct_g = round(100.0 * k_inst / n_tot, 2) if n_tot else float('nan')
        methods = sorted({r['method'] for r in rs})
        grp_method = methods[0] if len(methods) == 1 else f"mixed({'+'.join(methods)})"
        groups.append(dict(
            group=g,
            n_reads=len(rs),
            method=grp_method,
            n_objects=n_tot,
            inst_pooled_pct=inst_pct_g,
            recount_pooled_pct=round(100.0 * p_re, 2) if n_tot else float('nan'),
            recount_ci_lo=round(lo, 2) if math.isfinite(lo) else float('nan'),
            recount_ci_hi=round(hi, 2) if math.isfinite(hi) else float('nan'),
            recount_strict_pct=round(100.0 * k_strict / n_tot, 2) if n_tot else float('nan'),
            recount_refl_pct=round(refl_pooled, 2) if math.isfinite(refl_pooled) else float('nan'),
            recount_nonclumped_pct=round(100.0 * k_re_nc / n_nc, 2) if n_nc else float('nan'),
            poisson_moi=round(poisson_moi(p_re), 3) if n_tot else float('nan'),
            poisson_moi_refl=round(poisson_moi(refl_pooled / 100.0), 3) if (n_tot and math.isfinite(refl_pooled)) else float('nan'),
        ))
    return groups


def make_plots(reads, groups, diags, outdir, channel='CFP', bleed_channel='GFP', k_sigma=3.0):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    labstyle.setup()
    INK, SKY, BLUE, ORANGE = labstyle.INK, labstyle.SKY, labstyle.BLUE, labstyle.ORANGE
    GREY, GATE = labstyle.GREY, labstyle.VERMILION

    # 1. Comparison figure: Instrument vs Hard-gated Recount vs Reflected-mode (dim-inclusive)
    fig, ax = labstyle.figure(size=(min(7.0, max(4.4, 1.15 * len(groups) + 1.2)), 2.75))
    x = np.arange(len(groups))
    w = 0.25
    inst_vals = [g['inst_pooled_pct'] for g in groups]
    rec_vals = [g['recount_pooled_pct'] for g in groups]
    refl_vals = [g['recount_refl_pct'] for g in groups]
    err_lo = [max(0.0, g['recount_pooled_pct'] - g['recount_ci_lo']) for g in groups]
    err_hi = [max(0.0, g['recount_ci_hi'] - g['recount_pooled_pct']) for g in groups]

    ax.bar(x - w, inst_vals, width=w, color=SKY, label='Instrument call')
    ax.bar(x, rec_vals, width=w, color=BLUE, label=f'Recount ({k_sigma:g} SD)')
    ax.bar(x + w, refl_vals, width=w, color=ORANGE, label='Reflected-mode (incl. dim+)')
    ax.errorbar(x, rec_vals, yerr=[err_lo, err_hi], fmt='none', ecolor=INK, elinewidth=0.8, capsize=2, zorder=5)

    for i, g in enumerate(groups):
        rs = [r for r in reads if r['group'] == g['group']]
        ax.scatter([i - w] * len(rs), [r['inst_pct'] for r in rs], s=12, facecolors='white', edgecolors=INK, lw=0.6, zorder=6)
        ax.scatter([i] * len(rs), [r['recount_pct'] for r in rs], s=12, facecolors='white', edgecolors=INK, lw=0.6, zorder=6)
        ax.scatter([i + w] * len(rs), [r['recount_refl_pct'] for r in rs], s=12, facecolors='white', edgecolors=INK, lw=0.6, zorder=6)

    ax.set_xticks(x)
    ax.set_xticklabels([g['group'].replace('_', '-') for g in groups])
    ax.set_ylabel(f'{channel}+ (%)')
    finite_vals = [v for v in (inst_vals + rec_vals + refl_vals) if math.isfinite(v)]
    ymax = max(finite_vals + [20])
    ax.set_ylim(0, 120 if ymax > 80 else min(108, ymax * 1.25))
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.yaxis.grid(True, color=labstyle.RULE, lw=0.4)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc='upper center', ncol=3)
    ax.set_title(f'{channel}+ instrument vs raw-image recount', loc='left', fontsize=8)
    cap_comp = (
        f'Pooled {channel}+ percentage per group comparing Countess instrument calls (sky blue), '
        f'raw-image recounts at {k_sigma:g} robust SD (blue; error bars, Wilson 95% CI), and '
        f'reflected-mode excess including dim positives overlapping the negative tail (orange). '
        f'Open circles mark individual replicate reads.'
    )
    labstyle.save(fig, os.path.join(outdir, 'recount_comparison'), caption=cap_comp, strict=True)
    plt.close(fig)

    # 2. Per-read diagnostic grid (capped at MAX_DIAG_PANELS so figure stays within <= 7.0 x 8.6 in)
    shown_diags = diags[:MAX_DIAG_PANELS]
    n_reads = len(shown_diags)
    ncols = 2 if n_reads == 4 else min(4, max(1, n_reads))
    nrows = math.ceil(n_reads / ncols)
    row_h = min(2.15, 8.2 / max(1, nrows))
    fig, axes = plt.subplots(nrows, ncols, figsize=(min(7.0, max(2.8, 2.4 * ncols)), min(8.5, max(2.15, row_h * nrows))), squeeze=False)
    for idx, d in enumerate(shown_diags):
        ax = axes[idx // ncols][idx % ncols]
        if d['use_bleed'] and len(d['net_bld']):
            neg = ~d['pos']
            ax.scatter(d['net_bld'][neg], d['net_pri'][neg], s=2.5, alpha=0.35, color=GREY, rasterized=True)
            ax.scatter(d['net_bld'][d['pos']], d['net_pri'][d['pos']], s=3.0, alpha=0.45, color=BLUE, rasterized=True)
            gx = np.linspace(np.percentile(d['net_bld'], 1), np.percentile(d['net_bld'], 98), 50)
            ax.plot(gx, d['mode'] + d['slope'] * gx, color=INK, lw=0.7, ls='--')
            ax.plot(gx, d['mode'] + d['slope'] * gx + d['k_sigma'] * d['sd'], color=GATE, lw=0.9)
            ax.set_xlabel(f'Net {bleed_channel}')
            ax.set_ylabel(f'Net {channel}')
            ax.set_xlim(np.percentile(d['net_bld'], 0.5) - 1, np.percentile(d['net_bld'], 99) + 2)
            ax.set_ylim(np.percentile(d['net_pri'], 0.5) - 2, np.percentile(d['net_pri'], 99) + 4)
        elif len(d['net_pri']):
            vals = d['net_pri']
            lo, hi = np.percentile(vals, [0.5, 99.0])
            if hi <= lo:
                hi = lo + 1.0
            ax.hist(vals, bins=np.linspace(lo, hi, 45), color=SKY, edgecolor='white', lw=0.3)
            ax.axvline(d['mode'], color=INK, lw=0.7, ls='--')
            ax.axvline(d['mode'] + d['k_sigma'] * d['sd'], color=GATE, lw=0.9)
            ax.set_xlabel(f'Net {channel}')
            ax.set_ylabel('Cells')
        pos_pct = 100.0 * float(d['pos'].mean()) if len(d['pos']) else 0.0
        ax.set_title(
            f"ID {d['count_id']} {d['group']} ({pos_pct:.0f}/{d['refl_pct']:.0f}%)",
            fontsize=7, loc='left', pad=3,
        )
    for idx in range(n_reads, nrows * ncols):
        axes[idx // ncols][idx % ncols].axis('off')
    fig.tight_layout(pad=0.8)
    trunc_note = f' (showing first {n_reads} of {len(diags)} reads)' if len(diags) > n_reads else ''
    cap_diag = (
        f'Per-read raw-image gating diagnostics{trunc_note} (titles show {k_sigma:g} SD / reflected-mode %). '
        f'Single-channel reads show net {channel} histograms (dashed, negative mode; vermilion, {k_sigma:g} SD gate). '
        f'Bleed-corrected reads show net {channel} vs net {bleed_channel} scatter (dashed, Radon lower-ridge fit; '
        f'vermilion, {k_sigma:g} SD gate; blue, positive; grey, negative).'
    )
    labstyle.save(fig, os.path.join(outdir, 'recount_diagnostics'), caption=cap_diag, strict=True)
    plt.close(fig)


def record(rec, reads, groups, flat):
    """Controls, QC checks and metrics for recount_summary.json and run.osi.json."""
    rec.control('non_fluorescent_control', False)       # the export cannot show whether one was read
    for r in reads:
        name = f"read {r['count_id']} {r['sample']}"
        thresh = r.get('_flat_threshold', flat)
        is_flat = r.get('_is_flat_dark', r['bg_primary'] < thresh)
        rec.check('cells_counted', 'pass' if r['n_objects'] >= 100 else 'flagged', sample=name, detail='at least 100')
        rec.check('objects_from_instrument', 'pass' if r['object_source'] == 'Cloud.json_BF' else 'flagged', sample=name)
        rec.check('channel_image_signal', 'flagged' if is_flat else 'pass', sample=name)
        rec.check('aggregation', 'missing_evidence' if not math.isfinite(r['aggregation_pct'])
                  else 'pass' if r['aggregation_pct'] <= 20.0 else 'flagged', sample=name, detail='at most 20%')
        if r.get('_csv_total') and r['object_source'] == 'Cloud.json_BF':
            rec.check('csv_matches_cloud_json', 'pass' if r['_csv_total'] == r['n_objects'] else 'flagged', sample=name)
    for g in groups:
        redrawn = any(r['object_source'] != 'Cloud.json_BF' for r in reads if r['group'] == g['group'])
        mixed_m = g['method'].startswith('mixed(')
        if mixed_m:
            rec.check('consistent_gating_method', 'flagged', sample=f"group {g['group']}", detail=g['method'])
        rec.metric('positive_objects', g['recount_pooled_pct'], '%', sample=f"group {g['group']}", denominator=g['n_objects'],
                   claim='estimate' if (redrawn or mixed_m) else 'verified',
                   missing=['counted objects'] if g['n_objects'] <= 0 else ())
    rec.table('recount_reads.csv')
    rec.table('recount_groups.csv', 'grouped')


def run(paths, channel='CFP', bleed_channel='GFP', bleed_mode='auto', bleed_regex=None,
        group_regex=None, k_sigma=3.0, outdir='image_recount_out', make_plot=True):
    channel = _validate_channel_token(channel, 'channel', allow_empty=False)
    bleed_channel = _validate_channel_token(bleed_channel, 'bleed_channel', allow_empty=True)
    if bleed_mode not in ('auto', 'none', 'linear'):
        raise SkillError('INVALID_ARGUMENT', f"bleed_mode must be 'auto', 'none', or 'linear', got {bleed_mode!r}")
    if bleed_mode == 'linear' and not bleed_channel:
        raise SkillError('INVALID_ARGUMENT', 'bleed_mode=linear requires a non-empty --bleed-channel')
    k_sigma = float(osi_run.number(k_sigma, 'k_sigma', positive=True))
    if bleed_regex is not None:
        try:
            re.compile(bleed_regex)
        except re.error as exc:
            raise SkillError('INVALID_ARGUMENT', f'invalid bleed_regex {bleed_regex!r}: {exc}') from None
    if group_regex is not None:
        try:
            rx = re.compile(group_regex)
        except re.error as exc:
            raise SkillError('INVALID_ARGUMENT', f'invalid group_regex {group_regex!r}: {exc}') from None
        if rx.groups < 1:
            raise SkillError('INVALID_ARGUMENT', f'group_regex {group_regex!r} must contain at least one capture group')
        def gfn(name):
            m = rx.search(name)
            return m.group(1) if m else name
    else:
        gfn = None

    prefixes = find_exports(paths)
    if not prefixes:
        raise SkillError('NOT_FOUND', 'No Countess exports (CSV + Cloud.json) found in given paths.')

    reads, diags, warnings = [], [], []
    for pre in prefixes:
        rec, diag, w = measure_read(
            pre, channel=channel, bleed_channel=bleed_channel,
            bleed_mode=bleed_mode, bleed_regex=bleed_regex,
            k_sigma=k_sigma, default_group=gfn,
        )
        reads.append(rec)
        diags.append(diag)
        warnings.extend(w)

    reads.sort(key=lambda r: (int(r['count_id']) if str(r['count_id']).isdigit() else 10**9, r['sample']))
    diags.sort(key=lambda d: (int(d['count_id']) if str(d['count_id']).isdigit() else 10**9, d['sample']))
    groups = summarize_groups(reads)
    for g in groups:
        if g['method'].startswith('mixed('):
            warnings.append(f"group {g['group']}: mixed gating methods across replicate reads ({g['method']}); marked as estimate")

    rec = osi_run.Run('cell_image_recount', outdir)
    os.makedirs(outdir, exist_ok=True)
    for pre in prefixes:
        for f in (f'{pre}.csv', f'{pre}_Cloud.json', f'{pre}_{channel}.tiff'):
            rec.input(f)
        if bleed_channel and os.path.lexists(f'{pre}_{bleed_channel}.tiff'):
            rec.input(f'{pre}_{bleed_channel}.tiff')
        if os.path.lexists(f'{pre}_BF.tiff'):
            rec.input(f'{pre}_BF.tiff')
    record(rec, reads, groups, FLAT_BACKGROUND)

    public_reads = [{k: v for k, v in r.items() if not k.startswith('_')} for r in reads]
    osi_run.write_safe_csv(os.path.join(outdir, 'recount_reads.csv'), public_reads, fieldnames=list(public_reads[0].keys()))
    osi_run.write_safe_csv(os.path.join(outdir, 'recount_groups.csv'), groups, fieldnames=list(groups[0].keys()))
    summary = dict(
        channel=channel, bleed_channel=bleed_channel, bleed_mode=bleed_mode,
        k_sigma=k_sigma, n_reads=len(public_reads), warnings=warnings,
        groups=groups, reads=public_reads,
    )

    if make_plot:
        make_plots(public_reads, groups, diags, outdir, channel=channel, bleed_channel=bleed_channel, k_sigma=k_sigma)
    rec.write(summary, 'recount_summary.json')

    return public_reads, groups, warnings


def main():
    ap = argparse.ArgumentParser(description='Raw-image fluorescence recount for Countess 3 / 3 FL exports.', allow_abbrev=False)
    ap.add_argument('paths', nargs='+', help='Countess export folder(s) or parent directory')
    ap.add_argument('--channel', default='CFP', help='Primary fluorescence channel TIFF suffix (default: CFP)')
    ap.add_argument('--bleed-channel', default='GFP', help='Optional bleed-through channel TIFF suffix (default: GFP)')
    ap.add_argument('--bleed-mode', choices=('auto', 'none', 'linear'), default='auto',
                    help='Bleed-through correction mode (default: auto)')
    ap.add_argument('--bleed-regex', default=None,
                    help='Regex on sample name to force linear bleed correction when bleed-mode=auto')
    ap.add_argument('--group-regex', default=None, help='Regex with one capture group to pool replicates')
    ap.add_argument('--k-sigma', type=float, default=3.0, help='Robust SD multiplier for positive gate (default: 3.0)')
    ap.add_argument('--outdir', default='image_recount_out', help='Output directory')
    ap.add_argument('--no-plots', action='store_true', help='Skip generating diagnostic/comparison plots')
    args = ap.parse_args()

    reads, groups, warnings = run(
        args.paths, channel=args.channel, bleed_channel=args.bleed_channel,
        bleed_mode=args.bleed_mode, bleed_regex=args.bleed_regex,
        group_regex=args.group_regex, k_sigma=args.k_sigma,
        outdir=args.outdir, make_plot=not args.no_plots,
    )
    print(f'Recounted {len(reads)} reads across {len(groups)} groups -> {args.outdir}')
    for g in groups:
        print(f"  {g['group']:24s} | n={g['n_reads']} ({g['n_objects']:4d} cells) | "
              f"inst={g['inst_pooled_pct']:5.1f}% | {args.k_sigma:g}SD={g['recount_pooled_pct']:5.1f}% "
              f"[{g['recount_ci_lo']:.1f}-{g['recount_ci_hi']:.1f}%] | "
              f"refl={g['recount_refl_pct']:5.1f}% | MOI={g['poisson_moi']:.2f}-{g['poisson_moi_refl']:.2f} | {g['method']}")
    if warnings:
        print('Warnings:')
        for w in warnings:
            print('  -', w)


if __name__ == '__main__':
    main()
