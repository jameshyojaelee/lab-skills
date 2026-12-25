#!/usr/bin/env python3
"""Agilent TapeStation run -> per-sample QC table, warnings, electropherograms and a labelled gel.

    python3 tapestation_qc.py RUN_DIR [--sheet sample_sheet.csv] [--region 300 600]
                              [--below 200] [--outdir RUN_DIR/tapestation_qc] [--draft-sheet]

RUN_DIR holds the per-well CSV export from TapeStation Analysis software:
  *_compactPeakTable.csv     required
  *_compactRegionTable.csv   optional (region metrics)
  *_Electropherogram.csv     optional (plots, pseudo-gel)
  *_runProperties.csv        optional (assay, date)
Agilent writes these in cp1252 or UTF-8 (with or without BOM).

Sample sheet: Well,Sample_Name,Confirmed[,anything else]. The export carries no sample names, so the
sheet is the only record of which lane is which. --draft-sheet writes one to fill in. Results carry
sample names only when every lane has a name and Confirmed = yes; otherwise they stay per well
(attribution_status: exploratory_well_only).

Outputs: qc_table.csv, qc.json, run.osi.json, electropherograms.png, gel_labeled.png.
"""
import argparse, csv, io, math, os, re, sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
import labstyle
import osi_run
from osi_run import SkillError

LADDER_WORDS = ('ladder',)
CANDIDATE_TICKS = (15, 25, 50, 100, 200, 300, 500, 700, 1000, 1500, 2000, 3000, 4000, 5000, 10000, 20000, 60000)


# ------------------------------------------------------------------ reading
def find(run_dir, suffix, required=True):
    osi_run.check_no_symlink_ancestors(run_dir)
    if not os.path.isdir(run_dir):
        raise SkillError('NOT_FOUND', f'run directory not found: {os.path.basename(os.path.abspath(run_dir))}')
    hits = sorted(f for f in os.listdir(run_dir) if f.endswith(suffix))
    if not hits:
        if required:
            raise SkillError('NOT_FOUND', f'no *{suffix} in {os.path.basename(os.path.abspath(run_dir))}')
        return None
    if len(hits) > 1:
        raise SkillError('INVALID_ARGUMENT', f'more than one *{suffix} in {os.path.basename(os.path.abspath(run_dir))}: {hits}')
    return os.path.join(run_dir, hits[0])


def _read_decoded_text(path):
    """Auto-detect UTF-8 BOM, UTF-8, or Agilent cp1252 CSV encoding (refusing symlinks & FIFOs via O_NOFOLLOW)."""
    fh, _ = osi_run.open_regular_nofollow(path)
    with fh:
        raw = fh.read()
    if raw.startswith(b'\xef\xbb\xbf'):
        return raw.decode('utf-8-sig')
    try:
        return raw.decode('utf-8')
    except UnicodeDecodeError:
        return raw.decode('cp1252')


def rows(path):
    return list(csv.DictReader(io.StringIO(_read_decoded_text(path), newline='')))


def col_with_header(r, *names):
    """Match column header by prefix (ignoring BOM/whitespace) and return (header, value)."""
    for n in names:
        nl = n.lower()
        for k in r:
            if k:
                ks = k.lstrip('\ufeff').strip()
                if ks.lower().startswith(nl):
                    return ks, r[k]
    return None, None


def col(r, *names):
    return col_with_header(r, *names)[1]


def num(v):
    if v is None:
        return None
    s = str(v).strip().replace(',', '')
    if not s or s == '-':
        return None
    try:
        val = float(s)
    except ValueError:
        return None
    return val if math.isfinite(val) else None


def num_bound(v):
    """Parse plain finite floats or instrument bound strings like '>1500' / '<25'."""
    if v is None:
        return None, ''
    s = str(v).strip().replace(',', '')
    m = re.fullmatch(r'(>=|<=|>|<)\s*(.+)', s)
    if m:
        val = num(m.group(2))
        return (val, m.group(1)) if val is not None else (None, '')
    return num(v), ''


def _norm_unit_header(header):
    if not header:
        return ''
    return header.lower().replace('µ', 'u').replace('μ', 'u').replace(' ', '')


def _molarity_to_nM(header, raw_val):
    """Convert Agilent molarity column to canonical nmol/L (nM) based on the header unit bracket."""
    val = num(raw_val)
    h = _norm_unit_header(header)
    if 'nmol/l' in h or '[nm]' in h or '(nm)' in h:
        return val, True
    if 'pmol/l' in h or '[pm]' in h or '(pm)' in h:
        return (val / 1000.0 if val is not None else None), True
    if 'umol/l' in h or '[um]' in h or '(um)' in h:
        return (val * 1000.0 if val is not None else None), True
    if 'fmol/l' in h or '[fm]' in h or '(fm)' in h:
        return (val / 1e6 if val is not None else None), True
    return None, False


def _conc_to_pg_ul(header, raw_val):
    """Convert Agilent concentration column to canonical pg/µl based on the header unit bracket."""
    val = num(raw_val)
    h = _norm_unit_header(header)
    if 'pg/ul' in h:
        return val, True
    if 'ng/ul' in h:
        return (val * 1000.0 if val is not None else None), True
    if 'ug/ul' in h:
        return (val * 1e6 if val is not None else None), True
    return None, False


def well_key(w):
    m = re.match(r'([A-H])(\d+)', w.strip().upper())
    return (int(m.group(2)), m.group(1)) if m else (99, w)


def is_ladder(well, desc):
    return well.upper().startswith('EL') or any(x in (desc or '').lower() for x in LADDER_WORDS)


def read_peaks(run_dir):
    out = {}
    for r in rows(find(run_dir, '_compactPeakTable.csv')):
        w = (col(r, 'Well') or '').strip()
        if not w:
            continue
        out.setdefault(w, dict(desc=(col(r, 'Sample Description') or '').strip(), peaks=[]))
        sz, sz_bound = num_bound(col(r, 'Size'))
        conc_h, conc_raw = col_with_header(r, 'Calibrated Conc', 'Conc')
        conc_pg, _ = _conc_to_pg_ul(conc_h, conc_raw)
        mol_h, mol_raw = col_with_header(r, 'Peak Molarity', 'Molarity')
        mol_nm, mol_ok = _molarity_to_nM(mol_h, mol_raw)
        out[w]['peaks'].append(dict(
            size_bp=sz,
            size_bound=sz_bound,
            conc_pg_ul=conc_pg,
            molarity_nM=mol_nm,
            molarity_pM=(mol_nm * 1000.0 if (mol_nm is not None and mol_ok) else None),
            pct_area=num(col(r, '% Integrated Area')),
            comment=(col(r, 'Peak Comment') or '').strip(),
            observation=(col(r, 'Observations') or '').strip(),
        ))
    return out


def read_regions(run_dir):
    p = find(run_dir, '_compactRegionTable.csv', required=False)
    out = {}
    if not p:
        return out
    for r in rows(p):
        w = (col(r, 'WellId', 'Well') or '').strip()
        if not w:
            continue
        conc_h, conc_raw = col_with_header(r, 'Conc')
        conc_pg, conc_ok = _conc_to_pg_ul(conc_h, conc_raw)
        mol_h, mol_raw = col_with_header(r, 'Region Molarity', 'Molarity')
        mol_nm, mol_ok = _molarity_to_nM(mol_h, mol_raw)
        out.setdefault(w, []).append(dict(
            frm=num(col(r, 'From')),
            to=num(col(r, 'To')),
            avg_bp=num(col(r, 'Average Size')),
            conc_pg_ul=conc_pg,
            conc_unit_ok=conc_ok,
            molarity_nM=mol_nm,
            molarity_pM=(mol_nm * 1000.0 if (mol_nm is not None and mol_ok) else None),
            molarity_unit_ok=mol_ok,
            pct_total=num(col(r, '% of Total')),
            comment=(col(r, 'Region Comment') or '').strip(),
        ))
    return out


def read_props(run_dir):
    p = find(run_dir, '_runProperties.csv', required=False)
    if not p:
        return {}
    r = rows(p)
    return {k.lstrip('\ufeff').strip(): (v or '').strip() for k, v in r[0].items() if k} if r else {}


RESERVED_SHEET_COLS_LOWER = frozenset({
    'well', 'sample', 'main_peak_bp', 'main_peak_bound', 'main_peak_pct_area',
    'main_peak_conc_pg_ul', 'other_peaks', 'region', 'region_avg_bp',
    'region_conc_pg_ul', 'region_molarity_nm', 'region_pct_total',
    'pct_area_below', 'attribution_status', 'instrument_description',
})


def read_trace(run_dir):
    p = find(run_dir, '_Electropherogram.csv', required=False)
    if not p:
        return None
    rd = csv.reader(io.StringIO(_read_decoded_text(p), newline=''))
    hdr = next(rd, None)
    if not hdr:
        raise SkillError('INVALID_ARGUMENT', 'Electropherogram CSV is empty')
    parsed_rows = []
    for row_idx, r in enumerate(rd, start=2):
        if not r or not any(str(c).strip() for c in r):
            continue
        if len(r) != len(hdr):
            raise SkillError('INVALID_ARGUMENT', f'Electropherogram row {row_idx} has {len(r)} columns, expected {len(hdr)}')
        row_vals = []
        for cell in r:
            s_cell = str(cell or '').strip()
            if not s_cell:
                row_vals.append(0.0)
                continue
            try:
                v = float(s_cell)
            except ValueError:
                raise SkillError('INVALID_ARGUMENT', f'Electropherogram row {row_idx} contains non-numeric value {s_cell!r}') from None
            if not math.isfinite(v):
                raise SkillError('INVALID_ARGUMENT', f'Electropherogram row {row_idx} contains non-finite value {s_cell!r}')
            row_vals.append(v)
        parsed_rows.append(row_vals)
    if not parsed_rows:
        return None
    data = np.asarray(parsed_rows, dtype=float)
    wells = [h.lstrip('\ufeff').split(':')[0].strip() for h in hdr]
    return {w: data[:, i] for i, w in enumerate(wells)}


def norm_well(w):
    m = re.fullmatch(r'([A-H])0*(\d+)', str(w or '').strip().upper())
    return m.group(1) + m.group(2) if m else str(w or '').strip()


def read_sheet(path, required=False):
    if not os.path.lexists(path):
        if required:
            raise SkillError('NOT_FOUND', f'sample sheet {os.path.basename(path)} not found')
        return {}
    text = _read_decoded_text(path)
    rd = csv.DictReader(io.StringIO(text, newline=''))
    raw_fields = [f.lstrip('\ufeff').strip() if f else '' for f in (rd.fieldnames or [])]
    rd.fieldnames = raw_fields
    gone = {'Well', 'Sample_Name'} - set(raw_fields)
    if gone:
        raise SkillError('INVALID_ARGUMENT', f'sample sheet: missing column(s) {", ".join(sorted(gone))}')
    for fn in raw_fields:
        if not fn:
            continue
        if fn.startswith('_'):
            raise SkillError('INVALID_ARGUMENT', f'sample sheet: internal underscore-prefixed column {fn!r} is forbidden')
        if fn not in ('Well', 'Sample_Name', 'Confirmed') and fn.lower() in RESERVED_SHEET_COLS_LOWER:
            raise SkillError('INVALID_ARGUMENT', f'sample sheet: column {fn!r} collides with reserved instrument metric field')
    out = {}
    for r in rd:
        w = norm_well(r['Well'])
        if not w:
            continue
        if w in out:
            raise SkillError('INVALID_ARGUMENT', f'sample sheet: well {w} is listed twice')
        out[w] = r
    return out


def attribution(sheet, wells, run_wells):
    """Sample names are used only if a person has confirmed the sheet and it covers every lane."""
    text = lambda w, k: ((sheet.get(w) or {}).get(k) or '').strip()
    blank = [w for w in wells if not text(w, 'Sample_Name')]
    open_ = [w for w in wells if text(w, 'Confirmed').lower() not in ('yes', 'y', 'true', '1')]
    extra = [w for w in sheet if w not in run_wells]
    why = ('no sample sheet' if not sheet else f'no sample name for {", ".join(blank)}' if blank
           else f'Confirmed is not yes for {", ".join(open_)}' if open_
           else f'the sheet lists wells that are not in the run: {", ".join(extra)}' if extra else None)
    return ('exploratory_well_only', why) if why else ('sample_sheet_confirmed', None)


# ------------------------------------------------------------------ sizing
def _assay_bounds(peaks):
    """Derive (lo_marker_bp, hi_marker_bp, inner_lo_bp, inner_hi_bp) from the ladder lane."""
    lad = [w for w, info in peaks.items() if is_ladder(w, info.get('desc', ''))]
    if lad:
        sizes = sorted(p['size_bp'] for p in peaks[lad[0]]['peaks'] if p['size_bp'] is not None and p['size_bp'] > 0)
        if len(sizes) >= 2:
            lo_bp, hi_bp = float(sizes[0]), float(sizes[-1])
            if lo_bp == 25.0 and hi_bp == 1500.0:
                return 25.0, 1500.0, 35.0, 1100.0
            inner_lo = lo_bp * 1.4
            inner_hi = hi_bp * 0.8
            if inner_hi > inner_lo:
                return lo_bp, hi_bp, inner_lo, inner_hi
    return 25.0, 1500.0, 35.0, 1100.0


def peak_positions(y, n, min_dist=5):
    from scipy.signal import find_peaks
    pk, pr = find_peaks(y, distance=min_dist, prominence=max(y.max() * 0.02, 1e-9))
    if len(pk) < n:
        return None
    top = pk[np.argsort(pr['prominences'])[::-1][:n]]
    return np.sort(top)


def size_axis(trace, peaks):
    """Map data-point index -> bp for every lane.
    Ladder lane: its peaks are matched in order to the ladder sizes in the peak table.
    Sample lanes: lower and upper markers are aligned to the ladder's (linear in index),
    then the ladder's log-size interpolation is applied."""
    lad = [w for w in trace if is_ladder(w, peaks.get(w, {}).get('desc', ''))]
    if not lad or lad[0] not in peaks:
        return None
    L = lad[0]
    sizes = sorted(p['size_bp'] for p in peaks[L]['peaks'] if p['size_bp'])
    if len(sizes) < 2:
        return None
    pos = peak_positions(trace[L], len(sizes))
    if pos is None:
        return None
    logs = np.log10(sizes)
    lo_m, hi_m = pos[0], pos[-1]
    axes = {}
    for w, y in trace.items():
        if w == L:
            idx = np.arange(len(y), dtype=float)
        else:
            mk = [p for p in peaks.get(w, {}).get('peaks', []) if 'marker' in p['observation'].lower()]
            from scipy.signal import find_peaks
            pk, pr = find_peaks(y, prominence=max(y.max() * 0.005, 1e-9))
            idx = np.arange(len(y), dtype=float)
            if len(mk) >= 2 and len(pk) >= 2:
                # markers: most prominent peak within +-12% of the trace length of the ladder's markers
                win = 0.12 * len(y)
                def near(c):
                    m = np.abs(pk - c) <= win
                    return pk[m][np.argmax(pr['prominences'][m])] if m.any() else None
                a, b = near(lo_m), near(hi_m)
                if a is not None and b is not None and b > a:
                    idx = lo_m + (idx - a) * (hi_m - lo_m) / (b - a)
        axes[w] = 10 ** np.interp(idx, pos, logs, left=np.nan, right=np.nan)
    return axes


# ------------------------------------------------------------------ QC
def _is_outside_peak(p):
    return bool(p.get('size_bound')) or 'outside' in p['comment'].lower() or p['size_bp'] is None


def lane_qc(well, info, regs, region, below):
    pk = [p for p in info['peaks'] if 'marker' not in p['observation'].lower()]
    inside = [p for p in pk if not _is_outside_peak(p)]
    sized = [p for p in pk if p['size_bp'] is not None]
    main = max(inside or sized or pk, key=lambda p: p['pct_area'] or 0) if pk else None
    reg = None
    for r in regs or []:
        if r['frm'] == region[0] and r['to'] == region[1]:
            reg = r
    # Exclude unsized (None) and upper-bounded (> / >=) peaks from below-cutoff dimer area
    below_pct = sum(
        p['pct_area'] or 0
        for p in pk
        if p['size_bp'] is not None and p.get('size_bound') not in ('>', '>=') and p['size_bp'] < below
    )
    rec = dict(
        well=well,
        main_peak_bp=main['size_bp'] if main is not None else None,
        main_peak_bound=main.get('size_bound', '') if main is not None else '',
        main_peak_pct_area=main['pct_area'] if main is not None else None,
        main_peak_conc_pg_ul=main['conc_pg_ul'] if main is not None else None,
        other_peaks='; '.join(
            f"{p.get('size_bound', '')}{p['size_bp']:g} bp ({p['pct_area']:g}%)"
            for p in pk
            if p is not main and p['size_bp'] is not None and p['pct_area'] is not None
        ),
        region=f'{region[0]:g}-{region[1]:g}',
        region_avg_bp=reg['avg_bp'] if reg is not None else None,
        region_conc_pg_ul=reg['conc_pg_ul'] if reg is not None else None,
        region_molarity_nM=reg['molarity_nM'] if reg is not None else None,
        region_pct_total=reg['pct_total'] if reg is not None else None,
        pct_area_below=round(below_pct, 2),
        _molarity_unit_ok=reg['molarity_unit_ok'] if reg is not None else False,
    )
    warn = []
    if not reg:
        have = ', '.join(
            f"{r['frm']:g}-{r['to']:g}" for r in (regs or []) if r['frm'] is not None and r['to'] is not None
        ) or 'none'
        warn.append(f'{well}: no {region[0]:g}-{region[1]:g} bp region in the export (regions: {have})')
    else:
        if not reg['molarity_unit_ok']:
            warn.append(f'{well}: unrecognized molarity unit in region table header')
        if reg['pct_total'] is not None and reg['pct_total'] < 50:
            warn.append(f"{well}: region holds only {reg['pct_total']:.1f}% of the lane")
    if below_pct >= 5:
        warn.append(f'{well}: {below_pct:.1f}% of area below {below:g} bp (primer/adapter dimer?)')
    if any('outside' in p['comment'].lower() or p.get('size_bound') for p in pk):
        warn.append(f'{well}: peak(s) outside the sizing range')
    if any(p['size_bp'] is None for p in pk):
        warn.append(f'{well}: unsized peak(s) in peak table')
    if not pk:
        warn.append(f'{well}: no sample peaks')
    return rec, warn


# ------------------------------------------------------------------ figures (rules: _shared/FIGURES.md)
def _bounds_from_axes(axes):
    """Derive (lo_bp, hi_bp, inner_lo, inner_hi) from the sized bp axes."""
    if axes:
        chunks = [v[np.isfinite(v) & (v > 0)] for v in axes.values() if np.isfinite(v).any()]
        if chunks:
            vals = np.concatenate(chunks)
            if len(vals):
                lo_bp, hi_bp = float(np.round(vals.min(), 4)), float(np.round(vals.max(), 4))
                if abs(lo_bp - 25.0) < 0.5 and abs(hi_bp - 1500.0) < 5.0:
                    return 25.0, 1500.0, 35.0, 1100.0
                if hi_bp > lo_bp * 2.0:
                    return lo_bp, hi_bp, lo_bp * 1.4, hi_bp * 0.8
    return 25.0, 1500.0, 35.0, 1100.0


def plot_traces(trace, axes, wells, labels, stem):
    lo_bp, hi_bp, inner_lo, inner_hi = _bounds_from_axes(axes)
    n = len(wells)
    fig, ax = labstyle.figure('single', nrows=n, size=(3.5, min(0.62 * n + 0.6, 9)), sharex=True)
    ax = np.atleast_1d(ax)
    for a, w in zip(ax, wells):
        x = axes[w] if axes else np.arange(len(trace[w]))
        a.plot(x, trace[w], color=labstyle.BLUE, lw=0.8)
        if axes:
            inner = np.isfinite(x) & (x > inner_lo) & (x < inner_hi)
            if inner.any() and trace[w][inner].max() > 0:
                a.set_ylim(0, trace[w][inner].max() * 1.25)   # markers can run off the top
        a.set_title(labels.get(w, w), fontsize=7, pad=1)
        a.set_yticks([]); a.spines['left'].set_visible(False)
        if a is not ax[-1]:
            a.tick_params(axis='x', which='both', bottom=False, labelbottom=False)
    if axes:
        xlim_lo, xlim_hi = lo_bp * 0.8, hi_bp * 1.33
        ticks = [t for t in CANDIDATE_TICKS if lo_bp <= t <= hi_bp]
        if len(ticks) > 7:
            ticks = ticks[::max(1, int(round(len(ticks) / 6)))]
        ax[-1].set_xscale('log'); ax[-1].set_xlim(xlim_lo, xlim_hi)
        if ticks:
            ax[-1].set_xticks(ticks); ax[-1].set_xticklabels(ticks)
        ax[-1].set_xlabel('Size (bp)')
    else:
        ax[-1].set_xlabel('Data point (no ladder found)')
    labstyle.save(fig, stem, caption='Electropherogram per lane, sized by the electronic ladder after aligning each '
                  'lane to its lower and upper markers; y scaled per lane to the largest non-marker signal.')


def plot_gel(trace, axes, wells, labels, groups, stem):
    """Pseudo-gel rendered from the traces on a common log-bp axis, one intensity scale for all lanes."""
    if not axes:
        return
    lo_bp, hi_bp, inner_lo, inner_hi = _bounds_from_axes(axes)
    grid = np.logspace(np.log10(lo_bp), np.log10(hi_bp), 400)
    cols = {}
    for w in wells:
        x, y = axes[w], trace[w]
        ok = np.isfinite(x)
        if ok.sum() >= 3:
            cols[w] = np.interp(grid, x[ok], y[ok])
    if not cols:
        return
    inner = (grid > inner_lo) & (grid < inner_hi)
    vmax = max((c[inner].max() if inner.any() else c.max()) for c in cols.values()) or 1
    fig, ax = labstyle.figure('image', size=(min(0.32 * len(wells) + 1.0, 7.0), 3.0))
    for i, w in enumerate(wells):
        if w in cols:
            ax.imshow(np.clip(cols[w] / vmax, 0, 1)[:, None] ** 0.5, cmap='gray_r', vmin=0, vmax=1, aspect='auto',
                      interpolation='nearest', extent=[i - 0.38, i + 0.38, 0, 1], origin='lower')
    ticks = [t for t in CANDIDATE_TICKS if lo_bp <= t <= hi_bp]
    if len(ticks) > 9:
        ticks = ticks[::max(1, int(round(len(ticks) / 8)))]
    ax.set_xlim(-0.6, len(wells) - 0.4); ax.set_ylim(0, 1)
    ax.set_yticks([np.log10(t / lo_bp) / np.log10(hi_bp / lo_bp) for t in ticks]); ax.set_yticklabels(ticks)
    ax.set_ylabel('Size (bp)')
    ax.set_xticks(range(len(wells)))
    ax.set_xticklabels([labels.get(w, w) for w in wells], rotation=60, ha='right')
    ax.tick_params(axis='x', length=0)
    ax.spines['bottom'].set_visible(False)
    for g in groups:
        idx = [wells.index(w) for w in g['wells'] if w in wells]
        if idx:
            ax.plot([min(idx) - 0.4, max(idx) + 0.4], [1.03, 1.03], color=labstyle.INK, lw=0.6, clip_on=False,
                    transform=ax.get_xaxis_transform())
            ax.text(np.mean(idx), 1.05, g['label'], ha='center', va='bottom', fontsize=7, transform=ax.get_xaxis_transform())
    labstyle.save(fig, stem, caption='Pseudo-gel rendered from the TapeStation traces on the ladder size scale; one '
                  'intensity scale for all lanes (set by the brightest sample band, square-root contrast).')


# ------------------------------------------------------------------ run record
def record(rec, recs, peaks, sheet, confirmed, below):
    """Controls, QC checks and metrics for qc.json and run.osi.json."""
    rec.control('ladder', any(is_ladder(w, i['desc']) for w, i in peaks.items()))
    types = {(s.get('Sample_Type') or '').strip().lower() for s in sheet.values()} if confirmed else set()
    rec.control('no_template_control', bool(types & {'ntc', 'blank', 'negative', 'negative control'}))
    rec.check('sample_attribution', 'pass' if confirmed else 'missing_evidence')
    for r in recs:
        w = r['well']
        who = f"{w} {r['sample']}" if confirmed else w
        sample_pks = [p for p in peaks[w]['peaks'] if 'marker' not in p['observation'].lower()]
        peak_ok = any(
            p['size_bp'] == r['main_peak_bp'] and not _is_outside_peak(p)
            for p in sample_pks
        )
        bound_op = r.get('main_peak_bound') or ''
        rec.check('sample_peak', 'pass' if r['main_peak_bp'] is not None and peak_ok else 'flagged', sample=who)
        pct = r['region_pct_total']
        rec.check('region_share', 'missing_evidence' if pct is None else 'pass' if pct >= 50 else 'flagged', sample=who)
        empty = not any(p['size_bp'] is not None for p in sample_pks)
        rec.check('small_fragments', 'missing_evidence' if empty else 'pass' if r['pct_area_below'] < 5 else 'flagged', sample=who, detail=f'below {below:g} bp')
        rec.metric('main_peak_size', r['main_peak_bp'], '{bp}', sample=who,
                   bound=bound_op if (r['main_peak_bp'] is not None and bound_op) else '',
                   missing=() if (peak_ok or (r['main_peak_bp'] is not None and bound_op)) else ['a peak inside the sizing range'])
        gone = ['the region in the instrument export'] if r['region_avg_bp'] is None else ()
        mol_missing = (
            gone if gone
            else ['recognized molarity unit in region table header'] if not r.get('_molarity_unit_ok', True)
            else ()
        )
        rec.metric('region_mean_size', r['region_avg_bp'], '{bp}', sample=who, missing=gone)
        rec.metric('region_molarity', r['region_molarity_nM'], 'nmol/L', sample=who, missing=mol_missing)
        rec.metric('region_share', pct, '%', sample=who, missing=gone)
        rec.metric('area_below_cutoff', r['pct_area_below'], '%', sample=who, missing=['a sample peak'] if empty else ())
    rec.table('qc_table.csv', 'grouped')


# ------------------------------------------------------------------ main
def run(run_dir, sheet=None, region=(300, 600), below=200, outdir=None, plots=True):
    if not isinstance(region, (list, tuple)) or len(region) != 2:
        raise SkillError('INVALID_ARGUMENT', 'region must be two numbers [from_bp, to_bp]')
    r_lo = float(osi_run.number(region[0], 'region[0]', positive=False))
    r_hi = float(osi_run.number(region[1], 'region[1]', positive=True))
    if r_lo < 0 or r_lo >= r_hi:
        raise SkillError('INVALID_ARGUMENT', f'region bounds must satisfy 0 <= from_bp < to_bp, got [{r_lo:g}, {r_hi:g}]')
    region = (r_lo, r_hi)
    below = float(osi_run.number(below, 'below', positive=True))

    peaks = read_peaks(run_dir)
    regs = read_regions(run_dir)
    props = read_props(run_dir)
    outdir = outdir or os.path.join(run_dir, 'tapestation_qc')
    wells = sorted((w for w, i in peaks.items() if not is_ladder(w, i['desc'])), key=well_key)
    sheet_path = sheet or os.path.join(run_dir, 'sample_sheet.csv')
    sh = read_sheet(sheet_path, required=bool(sheet))
    spelling = {norm_well(w): w for w in peaks}         # the sheet may say A01 or a1 for the run's A1
    sh = {spelling.get(w, w): r for w, r in sh.items()}
    status, why = attribution(sh, wells, peaks)
    confirmed = status == 'sample_sheet_confirmed'
    if not confirmed:
        sh = {}             # nothing from an unconfirmed sheet reaches a table, a label or a gel bracket
    rec_ = osi_run.Run('tapestation_qc', outdir)
    os.makedirs(outdir, exist_ok=True)
    for suffix in ('_compactPeakTable.csv', '_compactRegionTable.csv', '_Electropherogram.csv', '_runProperties.csv'):
        found_p = find(run_dir, suffix, required=False)
        if found_p:
            rec_.input(found_p)
    if os.path.lexists(sheet_path):
        rec_.input(sheet_path)
    recs, warns = [], []
    extra_meta_by_well = {}
    for w in wells:
        rec, wn = lane_qc(w, peaks[w], regs.get(w), region, below)
        s = sh.get(w, {})
        rec = dict(sample=(s.get('Sample_Name') or '').strip(), **rec, attribution_status=status)
        if peaks[w]['desc'] and not confirmed:
            rec['instrument_description'] = peaks[w]['desc']        # as typed at the instrument, not a sample name
        extra_meta_by_well[w] = {
            k: v for k, v in s.items()
            if k not in ('Well', 'Sample_Name', 'Confirmed') and k and not k.startswith('_') and k not in rec
        }
        recs.append(rec); warns += wn
    # Record run.osi.json metrics & QC checks strictly from instrument records BEFORE attaching display metadata
    record(rec_, recs, peaks, sh, confirmed, below)
    public_recs = []
    for r in recs:
        pub = {k: v for k, v in r.items() if not k.startswith('_') and (k != 'main_peak_bound' or v)}
        for mk, mv in extra_meta_by_well.get(r['well'], {}).items():
            if mk not in pub:
                pub[mk] = mv
        public_recs.append(pub)
    keys = list(dict.fromkeys(k for r in public_recs for k in r))
    osi_run.write_safe_csv(os.path.join(outdir, 'qc_table.csv'), public_recs, fieldnames=keys)
    out = dict(run_dir=os.path.basename(os.path.abspath(run_dir)), assay=props.get('Assay'), run_end=props.get('Run End Date'),
               software=props.get('Analysis Software Version'), region=list(region), below_bp=below,
               samples=public_recs, warnings=warns, sample_sheet=confirmed,
               attribution_status=status, attribution_reason=why)
    if not confirmed:
        out['warnings'].insert(0, f'lanes are identified by well only ({why}); do not assign numbers to samples')
    bounds = _assay_bounds(peaks)
    trace = read_trace(run_dir)
    axes = size_axis(trace, peaks) if trace else None
    if trace and axes:
        # size check: main peak from the trace vs the instrument's peak table
        _, _, inner_lo, inner_hi = bounds
        chk = {}
        for r in public_recs:
            w, want = r['well'], r['main_peak_bp']
            if w in trace and want and not r.get('main_peak_bound') and (r['main_peak_pct_area'] or 0) >= 20:
                x, y = axes[w], trace[w]
                ok = np.isfinite(x) & (x > inner_lo) & (x < inner_hi)
                if ok.any():
                    chk[w] = dict(table_bp=want, trace_bp=float(x[ok][np.argmax(y[ok])]))
        out['size_check'] = chk
    if plots and trace:
        labels = {w: (sh.get(w, {}).get('Sample_Name') or w) for w in trace}
        lad = [w for w in trace if is_ladder(w, peaks.get(w, {}).get('desc', ''))]
        order = lad + wells
        plot_traces(trace, axes, wells, labels, os.path.join(outdir, 'electropherograms'))
        groups = []
        if sh and any('Group' in s for s in sh.values()):
            for g in dict.fromkeys(s.get('Group', '') for s in sh.values()):
                if g:
                    groups.append(dict(label=g, wells=[w for w, s in sh.items() if s.get('Group') == g]))
        plot_gel(trace, axes, order, {**labels, **{l: 'Ladder' for l in lad}}, groups, os.path.join(outdir, 'gel_labeled'))
    rec_.write(out, 'qc.json')
    return out


def draft_sheet(run_dir):
    p = os.path.join(run_dir, 'sample_sheet.csv')
    if os.path.lexists(p):
        raise SkillError('INVALID_ARGUMENT', 'sample_sheet.csv already exists; edit it or remove it first')
    peaks = read_peaks(run_dir)
    wells = sorted((w for w, i in peaks.items() if not is_ladder(w, i['desc'])), key=well_key)
    fields = ['Well', 'Sample_Name', 'Group', 'Sample_Type', 'Confirmed']
    sheet_rows = [
        dict(Well=x, Sample_Name=peaks[x]['desc'], Group='', Sample_Type='sample', Confirmed='')
        for x in wells
    ]
    osi_run.write_safe_csv(p, sheet_rows, fieldnames=fields)
    print(f'wrote {p} with {len(wells)} lanes; fill Sample_Name (and Group for gel brackets), '
          'then have the person who ran it set Confirmed to yes')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    ap.add_argument('run_dir'); ap.add_argument('--sheet'); ap.add_argument('--outdir')
    ap.add_argument('--region', nargs=2, type=float, default=[300, 600])
    ap.add_argument('--below', type=float, default=200)
    ap.add_argument('--draft-sheet', action='store_true'); ap.add_argument('--no-plots', action='store_true')
    a = ap.parse_args()
    if a.draft_sheet:
        return draft_sheet(a.run_dir)
    o = run(a.run_dir, a.sheet, tuple(a.region), a.below, a.outdir, not a.no_plots)
    hdr = f"{'well':5s} {'sample':24s} {'peak bp':>8s} {'region bp':>9s} {'nM':>8s} {'%total':>7s} {'<'+str(int(a.below))+'bp%':>8s}"
    print(f"{o['assay']}  {o['run_end']}\n{hdr}")
    for r in o['samples']:
        f = lambda v, fmt: (fmt % v) if v is not None else '-'
        print(f"{r['well']:5s} {str(r['sample'])[:24]:24s} {f(r['main_peak_bp'],'%8.0f')} {f(r['region_avg_bp'],'%9.0f')} "
              f"{f(r['region_molarity_nM'],'%8.3f')} {f(r['region_pct_total'],'%7.1f')} {r['pct_area_below']:8.1f}")
    for w in o['warnings']:
        print('WARNING', w)


if __name__ == '__main__':
    main()
