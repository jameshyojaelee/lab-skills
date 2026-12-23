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
import argparse, csv, json, os, re, sys
import numpy as np
import yaml
from PIL import Image
from scipy.ndimage import uniform_filter1d, minimum_filter1d
from scipy.optimize import curve_fit
from scipy.signal import find_peaks


sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
import labstyle
import osi_run


# ---------------------------------------------------------------- image IO
def read_scn(path):
    """Bio-Rad Image Lab .scn: MIME-like container, ImageData block is little-endian uint16."""
    raw = open(path, 'rb').read()
    i = raw.find(b'Content-Description: ImageData')
    j = raw.find(b'\r\n\r\n', i) + 4
    if j < 4:
        j = raw.find(b'\n\n', i) + 2
    n = int(re.search(rb'Content-Length: (\d+)', raw[raw.rfind(b'Content-Type', 0, i):i]).group(1))
    w = int(re.search(rb'<size_pix width="(\d+)"', raw).group(1))
    h = int(re.search(rb'<size_pix width="\d+" height="(\d+)"', raw).group(1))
    mx = int(re.search(rb'<scanner max_value="(\d+)"', raw).group(1))
    img = np.frombuffer(raw[j:j + n], dtype='<u2').reshape(h, w).astype(float)
    return img, float(mx)


def load_image(path):
    """Returns (2D float array, saturation value)."""
    if path.lower().endswith('.scn'):
        return read_scn(path)
    im = Image.open(path)
    a = np.array(im)
    if a.ndim == 3:
        a = a[..., 0]
    if a.dtype == np.uint8:
        sat = 254.0  # Image Lab 8-bit exports clip at 254; 255 is used for annotation pixels
    elif a.dtype == np.uint16:
        sat = float(a.max()) if a.max() >= 65535 else 65535.0
    else:
        sat = float(np.nanmax(a))
    return a.astype(float), sat


def image_scale(path, um_per_px=None):
    """Calibration of the source pixels. um_per_px from the config is the user's word; a Bio-Rad .scn states
    its size in mm. TIFF resolution tags are print settings on most gel exports, so they are not used."""
    found = None
    if path.lower().endswith('.scn'):
        raw = open(path, 'rb').read()
        px = re.search(rb'<size_pix width="(\d+)" height="(\d+)"', raw)
        mm = re.search(rb'<size_mm width="([\d.]+)" height="([\d.]+)" known="true"', raw)
        if px and mm:
            w, h = (1000 * float(m) / int(p) for m, p in zip(mm.groups(), px.groups()))
            if w > 0 and abs(w - h) <= 0.01 * w:
                found = w
    if um_per_px is not None:
        given = osi_run.number(um_per_px, 'um_per_px')
        if found and abs(given - found) > 0.01 * found:
            raise osi_run.SkillError('CALIBRATION_REFUSED', f'um_per_px {given:g} in the config disagrees with '
                                     f'{found:.4g} in the .scn file; correct one of them')
        return dict(status='measured', umPerPx=given, source='user_confirmed', originalUnit='um_per_px')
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
    pts = np.array(cal, float)
    b, a = np.polyfit(np.log10(pts[:, 0]), pts[:, 1], 1)
    return a + b * np.log10(nt)


def detect_lanes(a, rows, n, min_dist):
    col = a[rows[0]:rows[1], :].mean(0)
    col = uniform_filter1d(col, 5)
    pk, pr = find_peaks(col, distance=min_dist, prominence=1)
    if len(pk) < n:
        sys.exit(f'lane detection found {len(pk)} lanes, config lists {n}; give x positions')
    top = pk[np.argsort(pr['prominences'])[::-1][:n]]
    return sorted(int(x) for x in top)


class Gel:
    def __init__(self, cfg, image=None):
        self.cfg = cfg
        self.path = image or cfg['image']
        self.a, sat = load_image(self.path)
        self.sat = float(cfg.get('saturation', sat))
        p = cfg.get('profile', {})
        self.y0, self.y1 = p.get('rows', [0, self.a.shape[0]])
        self.hw = p.get('halfwidth', 4)
        self.bgw = p.get('background_window', 41)
        self.lanes = cfg['lanes']
        if any('x' not in L for L in self.lanes):
            xs = detect_lanes(self.a, [self.y0, self.y1], len(self.lanes), p.get('min_lane_spacing', 15))
            for L, x in zip(self.lanes, xs):
                L.setdefault('x', x)
        # band table
        cal = cfg.get('calibration')
        self.bands = []
        for b in cfg['bands']:
            b = dict(b)
            if 'y' not in b:
                if not cal:
                    sys.exit(f"band {b['id']} has no y and no calibration")
                b['y'] = float(size_to_y(b['length'], cal))
            self.bands.append(b)
        self.blen = {b['id']: b.get('length') for b in self.bands}

    def profile(self, x):
        p = np.median(self.a[self.y0:self.y1, x - self.hw:x + self.hw + 1], axis=1)
        bg = uniform_filter1d(minimum_filter1d(p, self.bgw), self.bgw)
        return p - bg

    def lane_shift(self, L, d, yy):
        an = dict(self.cfg.get('anchor', {}))
        an.update(L.get('anchor', {}))
        if not an:
            return 0.0
        w = (yy >= an['lo']) & (yy <= an['hi'])
        if an.get('mode', 'max') == 'centroid':
            dd = d[w].clip(0)
            return float((dd * yy[w]).sum() / dd.sum() - an['ref'])
        return float(yy[w][np.argmax(d[w])] - an['ref'])

    def fit(self):
        f = self.cfg.get('fit', {})
        tol, s0, smin, smax = f.get('centre_tolerance', 2), f.get('sigma_init', 2.5), f.get('sigma_min', 1.5), f.get('sigma_max', 4.5)
        r0, r1 = f.get('range', [self.y0, self.y1])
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
            p, _ = curve_fit(gsum, yy[m], d[m], p0=p0, bounds=(lo, hi), maxfev=50000)
            raw = self.a[self.y0:self.y1, x - self.hw:x + self.hw + 1]
            res = {}
            for j, b in enumerate(self.bands):
                c = p[3 * j + 1]
                k = int(round(c)) - self.y0
                res[b['id']] = dict(area=float(p[3 * j] * p[3 * j + 2] * np.sqrt(2 * np.pi)), y=float(c),
                                    sigma=float(p[3 * j + 2]), clip=int((raw[max(k - 2, 0):k + 3] >= self.sat).sum()))
            res['_shift'] = s
            res['_rms'] = float(np.sqrt(np.mean((d[m] - gsum(yy[m], *p)) ** 2)))
            out[L['name']] = res
        self.fits = out
        return out

    def molar(self, lane, bid):
        L = self.blen[bid]
        if not L:
            sys.exit(f'band {bid} has no length; cannot convert to molar')
        return self.fits[lane][bid]['area'] / L

    def metrics(self):
        rows = []
        for mt in self.cfg.get('metrics', []):
            tags = set(mt.get('lanes_with_tag', []))
            for L in self.lanes:
                n = L['name']
                if n not in self.fits or (tags and not tags & set(L.get('tags', []))):
                    continue
                num = sum(self.molar(n, b) for b in mt['numerator'])
                den = sum(self.molar(n, b) for b in mt['denominator'])
                cn = [b for b in mt['numerator'] if self.fits[n][b]['clip']]
                cd = [b for b in mt['denominator'] if self.fits[n][b]['clip'] and b not in mt['numerator']]
                bound = '~' if cn and cd else '>=' if cn else '<=' if cd else ''
                rows.append(dict(lane=n, metric=mt['name'], value=num / den if den > 0 else float('nan'),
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
            r = [x['per_unit'] for x in rows if x['lane'] == ref['lane'] and x['band'] == ref['band']][0]
            for x in rows:
                x['relative'] = x['per_unit'] / r
        self.amount_rows = rows
        return rows

    def standards(self):
        """Absolute pmol from standard lanes (role: standard, standard_pmol, standard_band)."""
        st = [L for L in self.lanes if L.get('role') == 'standard' and L['name'] in self.fits]
        if not st:
            return None
        pts = []
        for L in st:
            b = L['standard_band']
            pts.append(dict(lane=L['name'], pmol=L['standard_pmol'], area=self.fits[L['name']][b]['area'],
                            clip=self.fits[L['name']][b]['clip']))
        usable = [p for p in pts if not p['clip']]
        out = dict(points=pts, usable=len(usable))
        if len(usable) >= 2:
            k, c = np.polyfit([p['pmol'] for p in usable], [p['area'] for p in usable], 1)
            out.update(area_per_pmol=float(k), intercept=float(c))
        elif len(usable) == 1:
            out.update(area_per_pmol=usable[0]['area'] / usable[0]['pmol'], intercept=0.0,
                       note='one unclipped standard: line through the origin; add more standards')
        elif pts:
            # saturated standards only give an upper bound for unclipped sample bands
            # each clipped standard underestimates area/pmol; the largest ratio is the tightest lower bound
            k = max(p['area'] / p['pmol'] for p in pts)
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
    vmax = pc.get('vmax', np.percentile(sub, 99.5))
    ax.imshow(np.clip(sub / vmax, 0, 1) ** pc.get('gamma', 0.7), cmap='gray', aspect='auto', extent=[x0, x1, y1, y0])
    for L in g.lanes:
        ax.text(L['x'], y0 - 3, L.get('label', L['name']), ha='center', va='bottom', fontsize=7)
    for grp in pc.get('groups', []):
        xs = [L['x'] for L in g.lanes if L['name'] in grp['lanes']]
        yy = y0 - 0.09 * (y1 - y0)
        ax.plot([min(xs) - 4, max(xs) + 4], [yy, yy], color=labstyle.INK, lw=0.6, clip_on=False)
        ax.text(np.mean([min(xs), max(xs)]), yy - 1, grp['label'], ha='center', va='bottom', fontsize=7)
    for an in pc.get('annotate', []):
        ax.annotate(an['text'], (x1, an['y']), (x1 + 0.03 * (x1 - x0), an['y']), fontsize=7, va='center',
                    annotation_clip=False, arrowprops=dict(arrowstyle='-', lw=0.5, color=labstyle.MUTED))
    ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
    labstyle.save(fig, stem, caption=pc.get('caption'))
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
    labstyle.save(fig, stem, caption=pc.get('caption'))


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
    ax.set_ylim(0, bottom.max() * 1.15)
    for x, b, c in zip(xs, bottom, clip):
        ax.text(x, b + bottom.max() * 0.01, ('≥' if c else '') + f'{b:.1f}', ha='center', va='bottom', fontsize=7)
    groups = [(lab['text'], [xs[lanes.index(n)] for n in lab['lanes']]) for lab in pc.get('group_labels', [])]
    labstyle.group_axis(ax, xs, [pc.get('tick_labels', {}).get(n, n) for n in lanes], groups)
    ax.set_ylabel(pc.get('ylabel', 'Relative amount'))
    ax.legend(loc='upper left')
    labstyle.save(fig, stem, caption=pc.get('caption'))


# ---------------------------------------------------------------- main
def write_csv(path, rows):
    if not rows:
        return
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)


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
        run.check('band_clipping', 'flagged' if n in clipped else 'pass', sample=n)
    if st:
        run.check('standards_unclipped', 'pass' if st['usable'] >= 2 else 'flagged', detail=st.get('note'))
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
    cfg = yaml.safe_load(open(cfg_path))
    base = os.path.dirname(os.path.abspath(cfg_path))
    img = image or os.path.join(base, cfg['image'])
    outdir = outdir or os.path.join(base, cfg.get('outdir', 'gel_quant_out'))
    rec = osi_run.Run('gel_quant', outdir, cfg)
    rec.calibration = image_scale(img, cfg.get('um_per_px'))
    os.makedirs(outdir, exist_ok=True)
    rec.input(img)
    g = Gel(cfg, img)
    g.fit(); g.metrics(); g.amounts(); st = g.standards()
    bf = [dict(lane=n, band=b, **v) for n, r in g.fits.items() for b, v in r.items() if not b.startswith('_')]
    write_csv(os.path.join(outdir, 'band_fits.csv'), bf)
    write_csv(os.path.join(outdir, 'metrics.csv'), g.metric_rows)
    write_csv(os.path.join(outdir, 'amounts.csv'), g.amount_rows)
    if st and 'area_per_pmol' in st:
        for r in bf:
            r['pmol'] = (r['area'] - st['intercept']) / st['area_per_pmol']
    summary = dict(image=os.path.basename(img), um_per_px=rec.calibration['umPerPx'],
                   uncalibrated=rec.calibration['umPerPx'] is None, saturation=g.sat, lanes={L['name']: L['x'] for L in g.lanes},
                   fit_rms={n: r['_rms'] for n, r in g.fits.items()},
                   lane_shift={n: r['_shift'] for n, r in g.fits.items()}, standards=st)
    if compare:
        g2 = Gel(yaml.safe_load(open(cfg_path)), compare); g2.fit(); g2.metrics()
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
            with Image.open(os.path.join(outdir, 'gel_annotated.png')) as png:
                wide, high = png.size
            summary['gel_annotated_scale'] = dict(umPerExportedPx=um and dict(x=um * shown[0], y=um * shown[1]),
                                                  status=rec.calibration['status'], renderedWidthPx=wide, renderedHeightPx=high,
                                                  cropPx=cfg['plots']['gel']['crop'])
        plot_metrics(g, os.path.join(outdir, 'metrics'))
        plot_amounts(g, os.path.join(outdir, 'amounts'))
    rec.write(summary)
    return g, summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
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
