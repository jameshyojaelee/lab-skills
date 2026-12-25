#!/usr/bin/env python3
"""Absolute qPCR quantification from a QuantStudio export and a YAML plate layout.

    python3 qpcr_quant.py config.yaml [--export file.xls] [--outdir DIR]

Supports: standard curve (Ct vs log10 copies), Ct -> copies, melt-peak QC,
single-bead (digital-style) wells with automatic bead/no-bead threshold, background
subtraction and Poisson fit, and bulk release normalised per bead.

Outputs (outdir): wells.csv, standards.csv, single_bead_<group>.csv, poisson_<group>.csv,
bulk.csv, summary.json, run.osi.json, figures (qpcr_qc.png, qpcr_results.png).
See ../references/method.md for formulas and ../references/lessons.md for pitfalls.
"""
import argparse, io, math, os, re, sys
from math import exp, factorial
import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
import labstyle
import osi_run
from osi_run import SkillError, number

AVOGADRO = 6.02214076e23
ROWS = 'ABCDEFGHIJKLMNOP'

ALLOWED_QPCR_TOP_KEYS = frozenset({
    'export', 'outdir', 'ct_column', 'standards', 'melt',
    'single_bead', 'controls', 'bulk', 'study', 'design',
})
ALLOWED_QPCR_STD_KEYS = frozenset({'top_copies', 'stock_molar', 'stock_dilution', 'template_ul', 'fold', 'levels'})
ALLOWED_QPCR_STD_LEVEL_KEYS = frozenset({'wells', 'copies'})
ALLOWED_QPCR_MELT_KEYS = frozenset({'product_tm', 'tolerance'})
ALLOWED_QPCR_SB_KEYS = frozenset({'name', 'wells', 'threshold', 'min_gap', 'lambda_planned', 'unit_from_first'})
ALLOWED_QPCR_CTRL_KEYS = frozenset({'name', 'wells'})
ALLOWED_QPCR_BULK_KEYS = frozenset({'template_ul', 'eluate_ul', 'samples'})
ALLOWED_QPCR_BULK_SAMPLE_KEYS = frozenset({'name', 'label', 'beads', 'bead_count', 'dilutions'})
ALLOWED_QPCR_BEAD_COUNT_KEYS = frozenset({'per_ul', 'dilution', 'volume_ul'})
ALLOWED_QPCR_DILUTION_KEYS = frozenset({'fold', 'wells'})


# ------------------------------------------------------------------ input
def read_sheet(excel_src, name):
    """QuantStudio .xls/.xlsx: header row is the first row whose first cell is 'Well'."""
    if isinstance(excel_src, pd.ExcelFile):
        pass
    elif isinstance(excel_src, (bytes, bytearray)):
        excel_src = io.BytesIO(excel_src)
    elif isinstance(excel_src, (str, os.PathLike)):
        fh_xl, _ = osi_run.open_regular_nofollow(excel_src)
        with fh_xl:
            excel_src = io.BytesIO(fh_xl.read())
    raw = pd.read_excel(excel_src, sheet_name=name, header=None)
    hits = raw.index[raw[0].astype(str).str.strip() == 'Well'] if raw.shape[1] else []
    if not len(hits):
        raise ValueError(f'{name} sheet: no header row starting with "Well"')
    i = hits[0]
    df = raw.iloc[i + 1:].copy()
    df.columns = raw.iloc[i].astype(str).str.strip()
    return df.dropna(how='all').reset_index(drop=True)


def expand_wells(spec):
    """'A1-P6' (rectangle), 'A9,C9', ['A9','B9'], or 'col:7' / 'rows:ACE col:8'."""
    if isinstance(spec, list):
        out = []
        for s in spec:
            out += expand_wells(s)
        return out
    spec = str(spec).strip()
    m = re.fullmatch(r'([A-P])(\d+)-([A-P])(\d+)', spec)
    if m:
        r0, c0, r1, c1 = m.group(1), int(m.group(2)), m.group(3), int(m.group(4))
        if ROWS.index(r0) > ROWS.index(r1) or c0 > c1 or c0 < 1 or c1 > 24:
            raise SkillError('INVALID_ARGUMENT', f'invalid or reversed well range: {spec}')
        return [f'{r}{c}' for c in range(c0, c1 + 1) for r in ROWS[ROWS.index(r0):ROWS.index(r1) + 1]]
    m = re.fullmatch(r'rows:([A-P]+)\s+col:(\d+)', spec)
    if m:
        col_n = int(m.group(2))
        if col_n < 1 or col_n > 24:
            raise SkillError('INVALID_ARGUMENT', f'invalid column in well spec: {spec}')
        return [f'{r}{col_n}' for r in m.group(1)]
    if ',' in spec:
        return expand_wells([s.strip() for s in spec.split(',')])
    return [spec]


def require(df, sheet, *columns):
    gone = [c for c in columns if c not in df.columns]
    if gone:
        raise ValueError(f'{sheet} sheet: missing column(s) {", ".join(gone)}; found {", ".join(map(str, df.columns))}')


def load_wells(export, ct_col='CT'):
    """Returns (wells, melt_import). A run without a melt sheet is 'missing_evidence'; a melt sheet that is there
    but cannot be read is 'import_error'. Neither is a pass. Preserves ALL melt peaks per well."""
    if isinstance(export, (bytes, bytearray)):
        excel_bytes = bytes(export)
    else:
        fh_xl, _ = osi_run.open_regular_nofollow(export)
        with fh_xl:
            excel_bytes = fh_xl.read()
    try:
        xf = pd.ExcelFile(io.BytesIO(excel_bytes))
        sheets = xf.sheet_names
        if 'Results' not in sheets:
            raise ValueError(f'no Results sheet; found {", ".join(sheets)}')
        r = read_sheet(xf, 'Results')
        require(r, 'Results', 'Well Position', ct_col)
    except ValueError as e:
        raise SkillError('INVALID_ARGUMENT', f'{e} (set ct_column if the Ct column has another name)') from None
    r['well'] = r['Well Position'].astype(str).str.strip()
    ct_vals = pd.to_numeric(r[ct_col], errors='coerce')
    r['Ct'] = np.where(np.isfinite(ct_vals), ct_vals, np.nan)
    r['Tm'] = np.nan
    r['Tm_peaks'] = ''
    r['_tms'] = [[] for _ in range(len(r))]
    melt = dict(status='ok', reason=None)
    if 'Melt Curve Result' not in sheets:
        melt = dict(status='missing_evidence', reason='no Melt Curve Result sheet in the export')
    else:
        try:
            m = read_sheet(xf, 'Melt Curve Result')
            require(m, 'Melt Curve Result', 'Well Position', 'Tm')
            m['well'] = m['Well Position'].astype(str).str.strip()
            tm_vals = pd.to_numeric(m['Tm'], errors='coerce')
            m['Tm'] = np.where(np.isfinite(tm_vals), tm_vals, np.nan)
            peaks_by_well = (
                m.dropna(subset=['Tm'])
                .groupby('well', sort=False)['Tm']
                .apply(lambda s: [float(x) for x in s if np.isfinite(x)])
                .to_dict()
            )
            r['_tms'] = [peaks_by_well.get(w, []) for w in r['well']]
            r['Tm'] = [tms[0] if tms else np.nan for tms in r['_tms']]
            r['Tm_peaks'] = [';'.join(f'{x:g}' for x in tms) for tms in r['_tms']]
        except Exception as e:
            melt = dict(status='import_error', reason=str(e))
    return r[['well', 'Ct', 'Tm', 'Tm_peaks', '_tms']].copy(), melt


def melt_status(wells, melt, mc):
    """Per well: pass (all peaks within product_tm+-tol), fail (any off-target/dimer peak),
    not_evaluated without product_tm, else why there is no Tm. Also returns has_product_peak mask."""
    absent = 'import_error' if melt['status'] == 'import_error' else 'missing_evidence'
    ptm = mc.get('product_tm')
    tol = mc.get('tolerance', 1.5)
    statuses = []
    has_product = []
    for tms in wells['_tms']:
        if not tms:
            statuses.append(absent)
            has_product.append(False)
        elif ptm is None:
            statuses.append('not_evaluated')
            has_product.append(False)
        else:
            any_ok = any(abs(t - ptm) <= tol for t in tms)
            all_ok = all(abs(t - ptm) <= tol for t in tms)
            statuses.append('pass' if all_ok else 'fail')
            has_product.append(any_ok)
    return np.array(statuses, dtype=object), np.array(has_product, dtype=bool)


def read_config(path, export_override=None):
    """Load the layout strictly (closed YAML keys, no duplicate/non-string keys) and cast every numeric field."""
    cfg = osi_run.load_strict_yaml(path)
    osi_run.require_mapping_keys(cfg, 'config', ALLOWED_QPCR_TOP_KEYS, required=('standards',))
    if not export_override:
        exp_val = cfg.get('export')
        if not isinstance(exp_val, str) or not exp_val.strip():
            raise SkillError('INVALID_ARGUMENT', 'config.export is required (non-empty string) unless --export is provided')
    elif 'export' in cfg and cfg['export'] is not None and (not isinstance(cfg['export'], str) or not cfg['export'].strip()):
        raise SkillError('INVALID_ARGUMENT', 'config.export must be a non-empty string')
    if 'ct_column' in cfg and cfg['ct_column'] is not None and (not isinstance(cfg['ct_column'], str) or not cfg['ct_column'].strip()):
        raise SkillError('INVALID_ARGUMENT', 'config.ct_column must be a non-empty string')

    def cast(d, where, *keys, positive=True):
        for k in keys:
            if d.get(k) is not None:
                d[k] = number(d[k], f'{where}.{k}', positive)

    st = cfg['standards']
    osi_run.require_mapping_keys(st, 'standards', ALLOWED_QPCR_STD_KEYS, required=('levels',))
    if not isinstance(st['levels'], list) or not st['levels']:
        raise SkillError('INVALID_ARGUMENT', 'standards.levels must be a non-empty list')
    cast(st, 'standards', 'top_copies', 'stock_molar', 'stock_dilution', 'template_ul', 'fold')
    serial_mode = ('top_copies' in st and st['top_copies'] is not None) or ('stock_molar' in st and st['stock_molar'] is not None)
    if 'stock_molar' in st and st.get('top_copies') is None and st.get('template_ul') is None:
        raise SkillError('INVALID_ARGUMENT', 'standards: stock_molar requires template_ul')
    for idx, lv in enumerate(st['levels']):
        if serial_mode:
            if isinstance(lv, dict):
                raise SkillError('INVALID_ARGUMENT', f'standards.levels[{idx}]: expected well list/spec for serial dilution standards')
        else:
            osi_run.require_mapping_keys(lv, f'standards.levels[{idx}]', ALLOWED_QPCR_STD_LEVEL_KEYS, required=('wells', 'copies'))
            cast(lv, f'standards.levels[{idx}]', 'copies')

    if cfg.get('melt') is not None:
        osi_run.require_mapping_keys(cfg['melt'], 'melt', ALLOWED_QPCR_MELT_KEYS)
        cast(cfg['melt'], 'melt', 'product_tm', 'tolerance')

    if cfg.get('single_bead') is not None:
        if not isinstance(cfg['single_bead'], list):
            raise SkillError('INVALID_ARGUMENT', 'single_bead must be a list')
        for idx, g in enumerate(cfg['single_bead']):
            osi_run.require_mapping_keys(g, f'single_bead[{idx}]', ALLOWED_QPCR_SB_KEYS, required=('name', 'wells'))
            if not isinstance(g['name'], str) or not g['name'].strip():
                raise SkillError('INVALID_ARGUMENT', f'single_bead[{idx}].name must be a non-empty string')
            cast(g, f"single_bead.{g['name']}", 'lambda_planned', 'min_gap', *(['threshold'] if g.get('threshold') != 'auto' else []))

    if cfg.get('controls') is not None:
        if not isinstance(cfg['controls'], list):
            raise SkillError('INVALID_ARGUMENT', 'controls must be a list')
        for idx, cg in enumerate(cfg['controls']):
            osi_run.require_mapping_keys(cg, f'controls[{idx}]', ALLOWED_QPCR_CTRL_KEYS, required=('name', 'wells'))
            if not isinstance(cg['name'], str) or not cg['name'].strip():
                raise SkillError('INVALID_ARGUMENT', f'controls[{idx}].name must be a non-empty string')

    if cfg.get('bulk') is not None:
        bk = cfg['bulk']
        osi_run.require_mapping_keys(bk, 'bulk', ALLOWED_QPCR_BULK_KEYS, required=('template_ul', 'eluate_ul', 'samples'))
        cast(bk, 'bulk', 'template_ul', 'eluate_ul')
        if not isinstance(bk['samples'], list) or not bk['samples']:
            raise SkillError('INVALID_ARGUMENT', 'bulk.samples must be a non-empty list')
        for idx, smp in enumerate(bk['samples']):
            osi_run.require_mapping_keys(smp, f'bulk.samples[{idx}]', ALLOWED_QPCR_BULK_SAMPLE_KEYS, required=('name', 'dilutions'))
            if not isinstance(smp['name'], str) or not smp['name'].strip():
                raise SkillError('INVALID_ARGUMENT', f'bulk.samples[{idx}].name must be a non-empty string')
            where = f"bulk.{smp['name']}"
            if smp.get('beads') is None and smp.get('bead_count') is None:
                raise SkillError('INVALID_ARGUMENT', f'{where}: requires beads or bead_count')
            cast(smp, where, 'beads')
            if smp.get('bead_count') is not None:
                osi_run.require_mapping_keys(smp['bead_count'], where + '.bead_count', ALLOWED_QPCR_BEAD_COUNT_KEYS, required=('per_ul', 'volume_ul'))
                cast(smp['bead_count'], where + '.bead_count', 'per_ul', 'dilution', 'volume_ul')
            if not isinstance(smp['dilutions'], list) or not smp['dilutions']:
                raise SkillError('INVALID_ARGUMENT', f'{where}.dilutions must be a non-empty list')
            for didx, dil in enumerate(smp['dilutions']):
                osi_run.require_mapping_keys(dil, f'{where}.dilutions[{didx}]', ALLOWED_QPCR_DILUTION_KEYS, required=('fold', 'wells'))
                cast(dil, f'{where}.dilutions[{didx}]', 'fold')
    return cfg


def try_sheet(export, name):
    try:
        return read_sheet(export, name)
    except Exception:
        return None


# ------------------------------------------------------------------ core
def standard_copies(st):
    """Copies per well for each standard level.
    Either explicit {levels: [{wells, copies}]} or a stock + serial dilution:
    {stock_molar, stock_dilution, template_ul, fold, levels: [[wells], ...]} (first level = stock_dilution)."""
    out = {}
    if 'top_copies' in st or 'stock_molar' in st:
        top = st.get('top_copies')
        top = None if top is None else float(top)
        if top is None:
            top = float(st['stock_molar']) / float(st.get('stock_dilution', 1)) * float(st['template_ul']) * 1e-6 * AVOGADRO
        for i, ws in enumerate(st['levels']):
            for w in expand_wells(ws):
                out[w] = top / float(st.get('fold', 10)) ** i
    else:
        for lv in st['levels']:
            for w in expand_wells(lv['wells']):
                out[w] = float(lv['copies'])
    return out


def fit_standards(wells, st):
    cp = standard_copies(st)
    s = wells[wells.well.isin(cp)].copy()
    s['copies'] = s.well.map(cp)
    s['log10_copies'] = np.log10(s.copies)
    s = s[np.isfinite(s.Ct) & np.isfinite(s.log10_copies)].copy()
    if len(s) < 2 or s.log10_copies.nunique() < 2:
        raise SkillError('INVALID_ARGUMENT', 'standard curve requires at least 2 distinct standard concentrations with finite Ct')
    x = s.log10_copies.to_numpy(dtype=float)
    y = s.Ct.to_numpy(dtype=float)
    slope, icpt = np.polyfit(x, y, 1)
    pred = slope * x + icpt
    ss_tot = float(((y - y.mean()) ** 2).sum())
    ss_res = float(((y - pred) ** 2).sum())
    if not (np.isfinite(slope) and np.isfinite(icpt) and ss_tot > 0):
        raise SkillError('INVALID_ARGUMENT', 'standard curve regression failed: degenerate or non-finite Ct values')
    if slope >= 0:
        raise SkillError('INVALID_ARGUMENT', f'invalid standard curve: slope {slope:.3f} >= 0 (Ct must decrease with higher copy number)')
    r2 = float(1.0 - ss_res / ss_tot)
    eff = float(10.0 ** (-1.0 / slope) - 1.0)
    s['residual'] = y - pred
    return s, dict(slope=float(slope), intercept=float(icpt), r2=r2, efficiency=eff,
                   n=int(len(s)), range_copies=[float(s.copies.min()), float(s.copies.max())])


def auto_threshold(ct, min_gap=1.5):
    """Largest gap in sorted Ct values; returns midpoint, or None if no gap >= min_gap."""
    v = np.sort(ct[np.isfinite(ct)])
    if len(v) < 3:
        return None
    gaps = np.diff(v); i = int(np.argmax(gaps))
    return float((v[i] + v[i + 1]) / 2) if gaps[i] >= min_gap else None


def poisson_table(k, lam_planned):
    n = len(k)
    if n == 0:
        return pd.DataFrame(dict(beads=['0', '1', '2', '>=3'], observed=[0, 0, 0, 0],
                                 expected_planned=np.nan, expected_fitted=np.nan)), 0.0
    zero_frac = float((k == 0).mean())
    lam = 0.0 if zero_frac >= 1.0 else float(-np.log(max(zero_frac, 1e-9)))
    def exp_counts(l):
        p = [exp(-l) * l ** i / factorial(i) for i in range(3)]
        return np.array(p + [1 - sum(p)]) * n
    obs = np.array([(k == i).sum() for i in range(3)] + [(k >= 3).sum()])
    return pd.DataFrame(dict(beads=['0', '1', '2', '>=3'], observed=obs,
                             expected_planned=exp_counts(lam_planned) if lam_planned else np.nan,
                             expected_fitted=exp_counts(lam))), float(lam)


def single_bead(wells, g, q, unit=None):
    ws = expand_wells(g['wells'])
    d = wells[wells.well.isin(ws)].copy()
    thr = g.get('threshold', 'auto')
    if thr == 'auto':
        thr = auto_threshold(d.Ct.values, g.get('min_gap', 1.5))
        if thr is None:
            raise SkillError('INVALID_ARGUMENT', f"group {g['name']}: no Ct gap >= min_gap; set threshold by hand")
    d['copies'] = q(d.Ct)
    d['bead'] = np.isfinite(d.Ct) & (d.Ct < thr)
    # Empty (~d.bead) wells with Undetermined (NaN) Ct have 0.0 copies, never NaN
    if (~d.bead).any():
        empty_copies = d.loc[~d.bead, 'copies'].fillna(0.0)
        bg = float(empty_copies.median())
        if not np.isfinite(bg) or bg < 0:
            bg = 0.0
    else:
        bg = 0.0
    d['copies_minus_bg'] = np.maximum(0.0, d.copies - bg)
    # unit = copies of one bead; from this block's median unless given (use a low-lambda block)
    if unit is None or not np.isfinite(unit) or unit <= 0:
        pos_beads = d.loc[d.bead, 'copies_minus_bg']
        pos_beads = pos_beads[np.isfinite(pos_beads) & (pos_beads > 0)]
        unit = float(pos_beads.median()) if len(pos_beads) else None
    if unit is None or not np.isfinite(unit) or unit <= 0:
        d['beads_est'] = np.zeros(len(d), dtype=int)
        d['per_bead'] = np.nan
    else:
        valid_bead = d.bead & np.isfinite(d.copies_minus_bg)
        ratio = np.where(valid_bead, d.copies_minus_bg / unit, 0.0)
        ratio = np.where(np.isfinite(ratio), ratio, 0.0)
        d['beads_est'] = np.where(valid_bead, np.maximum(1.0, np.rint(ratio)), 0.0).astype(int)
        d['per_bead'] = np.where(valid_bead, d.copies_minus_bg / d.beads_est.clip(lower=1), np.nan)
    per = d.loc[d.bead, 'per_bead'].dropna()
    per = per[np.isfinite(per)]
    tab, lam = poisson_table(d.beads_est.values, g.get('lambda_planned'))
    res = dict(threshold=float(thr), wells=int(len(d)), bead_wells=int(d.bead.sum()),
               background_copies=bg, per_bead_median=float(per.median()) if len(per) else None,
               per_bead_mean=float(per.mean()) if len(per) else None,
               per_bead_cv=float(per.std() / per.mean()) if len(per) > 1 and per.mean() else None,
               lambda_fitted=lam, lambda_planned=g.get('lambda_planned'), unit_copies=unit)
    return d, tab, res


def bulk(wells, g, q):
    rows = []
    for smp in g['samples']:
        for dil in smp['dilutions']:
            for w in expand_wells(dil['wells']):
                ct = wells.loc[wells.well == w, 'Ct']
                ct = float(ct.iloc[0]) if len(ct) else np.nan
                beads = smp.get('beads')
                if beads is None:
                    b = smp['bead_count']
                    beads = b['per_ul'] * b.get('dilution', 1) * b['volume_ul']
                c = q(ct)
                total = c / g['template_ul'] * dil['fold'] * g['eluate_ul']
                rows.append(dict(sample=smp['name'], label=smp.get('label', smp['name']), dilution=dil['fold'], well=w,
                                 Ct=ct, copies=c, eluate_total=total, beads=beads, per_bead=total / beads))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ plots (rules: _shared/FIGURES.md)
def plots(cfg, wells, s, fit, sb, bk, outdir, amp=None, melt=None):
    rng = np.random.default_rng(1)
    std = set(s.well)
    # ---- QC: standard curve, amplification, melt, plate map
    fig, ax = labstyle.figure('full', nrows=2, ncols=2)
    A, B, C, D = ax.ravel()
    x = np.linspace(s.log10_copies.min() - 0.3, s.log10_copies.max() + 0.3, 10)
    A.plot(x, fit['slope'] * x + fit['intercept'], color=labstyle.GREY, lw=0.7)
    A.plot(s.log10_copies, s.Ct, 'o', color=labstyle.INK, ms=3)
    A.set_xlabel('log$_{10}$ copies per well'); A.set_ylabel('Ct'); A.set_title('Standard curve')
    A.text(0.97, 0.95, f"efficiency {fit['efficiency']*100:.0f}%, R² {fit['r2']:.4f}", transform=A.transAxes,
           ha='right', va='top', fontsize=7, color=labstyle.MUTED)
    if amp is not None:
        amp = amp.copy(); amp['Cycle'] = pd.to_numeric(amp['Cycle']); amp['dRn'] = pd.to_numeric(amp['Delta Rn'])
        for w, sx in amp.groupby('Well Position'):
            B.plot(sx.Cycle, sx.dRn.clip(lower=1e-3), lw=0.4, alpha=0.6, color=labstyle.INK if w in std else labstyle.BLUE)
        B.set_yscale('log'); B.set_xlabel('Cycle'); B.set_ylabel('ΔRn')
    else:
        labstyle.empty(B, 'amplification data not in export')
    B.set_title('Amplification')
    if melt is not None:
        melt = melt.copy(); melt['T'] = pd.to_numeric(melt['Temperature']); melt['d'] = pd.to_numeric(melt['Derivative'])
        for w, sx in melt.groupby('Well Position'):
            mx = sx.d.max()
            if mx and np.isfinite(mx):
                C.plot(sx['T'], sx.d / mx, lw=0.4, alpha=0.6, color=labstyle.INK if w in std else labstyle.BLUE)
        C.set_xlabel('Temperature (°C)'); C.set_ylabel('−dF/dT (norm.)')
    else:
        labstyle.empty(C, 'melt data not in export')
    if melt is not None and cfg.get('melt', {}).get('product_tm'):
        C.axvline(cfg['melt']['product_tm'], color=labstyle.TARGET, lw=0.6, ls=(0, (3, 2)))
    C.set_title('Melt curves')
    M = np.full((16, 24), np.nan)
    for _, w in wells.iterrows():
        m = re.fullmatch(r'([A-P])(\d+)', w.well)
        if m and np.isfinite(w.Ct) and 1 <= int(m.group(2)) <= 24:
            M[ROWS.index(m.group(1)), int(m.group(2)) - 1] = w.Ct
    cols = np.where(np.isfinite(M).any(0))[0]
    ncol = int(cols.max()) + 1 if len(cols) else 24
    vmin = float(np.nanmin(M)) if np.isfinite(M).any() else 0.0
    im = D.imshow(M[:, :ncol], cmap='Blues_r', vmin=vmin, vmax=40, aspect='auto')
    D.set_xticks(range(0, ncol, 2)); D.set_xticklabels(range(1, ncol + 1, 2))
    D.set_yticks(range(0, 16, 2)); D.set_yticklabels(list(ROWS)[::2]); D.tick_params(length=0)
    [sp.set_visible(False) for sp in D.spines.values()]
    fig.colorbar(im, ax=D, fraction=0.05, pad=0.02).set_label('Ct')
    D.set_title('Ct plate map')
    labstyle.save(fig, os.path.join(outdir, 'qpcr_qc'), caption=(
        'Standard curve: Ct vs log10 copies per well, all standard wells, least-squares fit. Amplification and '
        'melt: black = standards, blue = samples. Dashed line: expected product Tm. Plate map: Ct per well; '
        'blank = no Ct.'))
    if not sb and bk is None:
        return
    # ---- results: Ct per well, Poisson, copies per bead
    fig, ax = labstyle.figure('triple')
    E, F, G = ax
    for i, (name, (d, tab, res)) in enumerate(sb.items()):
        E.scatter(i + rng.uniform(-0.18, 0.18, len(d)), d.Ct, s=5, lw=0,
                  color=np.where(d.bead, labstyle.BLUE, labstyle.GREY))
        E.hlines(res['threshold'], i - 0.3, i + 0.3, color=labstyle.INK, lw=0.6, ls=(0, (3, 2)))
    for j, cg in enumerate(cfg.get('controls', []), start=len(sb)):
        d = wells[wells.well.isin(expand_wells(cg['wells']))]
        E.scatter(j + rng.uniform(-0.18, 0.18, len(d)), d.Ct.fillna(40), s=5, lw=0, color=labstyle.GREY)
    labels = list(sb) + [c['name'] for c in cfg.get('controls', [])]
    E.set_xticks(range(len(labels))); E.set_xticklabels([l.replace('_', ' ') for l in labels], rotation=30, ha='right')
    E.set_ylabel('Ct'); E.invert_yaxis(); E.set_title('Ct per well')
    if sb:
        name, (d, tab, res) = next(iter(sb.items()))
        k = np.arange(4)
        F.bar(k - 0.2, tab.observed, 0.38, color=labstyle.BLUE, label='Observed')
        if res['lambda_planned']:
            F.bar(k + 0.2, tab.expected_planned, 0.38, color=labstyle.STAGES[2], label='Poisson, planned λ')
        F.plot(k + 0.2, tab.expected_fitted, '_', ms=8, mew=1.2, color=labstyle.INK, label='Poisson, fitted λ')
        F.set_xticks(k); F.set_xticklabels(tab.beads); F.set_xlabel('Beads per well'); F.set_ylabel('Wells')
        F.legend(loc='upper right'); F.set_title('Beads per well')
    xi, ticks = 0, []
    for name, (d, tab, res) in sb.items():
        v = d.loc[d.bead, 'per_bead'].dropna()
        v = v[np.isfinite(v) & (v > 0)]
        if len(v):
            G.scatter(xi + rng.uniform(-0.15, 0.15, len(v)), v, s=6, lw=0, color=labstyle.BLUE)
            G.hlines(v.median(), xi - 0.25, xi + 0.25, color=labstyle.INK, lw=0.8)
        ticks.append(name.replace('_', ' ')); xi += 1
    if bk is not None and len(bk):
        for sn, dd in bk.groupby('sample', sort=False):
            pos_dd = dd.per_bead[np.isfinite(dd.per_bead) & (dd.per_bead > 0)]
            if len(pos_dd):
                G.scatter(np.full(len(pos_dd), xi) + rng.uniform(-0.12, 0.12, len(pos_dd)), pos_dd, s=10,
                          facecolor='white', edgecolor=labstyle.INK, lw=0.6)
                G.hlines(pos_dd.mean(), xi - 0.25, xi + 0.25, color=labstyle.INK, lw=0.8)
            ticks.append(str(dd.label.iloc[0])); xi += 1
    if G.collections:
        G.set_yscale('log')
    G.set_xticks(range(len(ticks))); G.set_xticklabels(ticks, rotation=30, ha='right')
    G.set_ylabel('Copies per bead'); G.set_title('Copies per bead')
    labstyle.save(fig, os.path.join(outdir, 'qpcr_results'), caption=(
        'Ct per well: blue = bead wells (Ct below the dashed threshold), grey = no bead and controls (no Ct '
        'plotted at 40). Beads per well: observed counts vs Poisson at the planned and fitted λ (first single-bead '
        'block). Copies per bead: filled = single-bead wells after background subtraction, line = median; open = '
        'bulk release per counted bead, line = mean.'))


# ------------------------------------------------------------------ run record
def in_range(ct, fit, slack=0.5):
    """'' inside the standard range (+-0.5 cycle), '>=' above the top standard, '<=' below the lowest or no Ct."""
    hi, lo = (fit['slope'] * np.log10(c) + fit['intercept'] for c in fit['range_copies'])
    return '<=' if not np.isfinite(ct) or ct > hi + slack else '>=' if ct < lo - slack else ''


def record(rec, cfg, wells, fit, sb, bk, melt):
    """Controls, QC checks and metrics for summary.json and run.osi.json. Returns the melt summary."""
    ctrl = {c['name']: expand_wells(c['wells']) for c in cfg.get('controls') or []}
    kind = lambda n: ('no_template_control' if re.search(r'ntc|no.?template', n, re.I)
                      else 'bare_beads' if re.search('bare', n, re.I) else 'other_control')
    rec.control('standard_curve', True)
    for k in dict.fromkeys(['no_template_control'] + (['bare_beads'] if sb else []) + [kind(n) for n in ctrl]):
        rec.control(k, k in {kind(n) for n in ctrl})
    rec.check('standard_efficiency', 'pass' if 0.9 <= fit['efficiency'] <= 1.1 else 'flagged', detail='90 to 110%')
    rec.check('standard_r2', 'pass' if fit['r2'] >= 0.99 else 'flagged', detail='at least 0.99')

    # melt: every standard and sample well that amplified must show pure product (no dimer/off-target peaks)
    used = set(standard_copies(cfg['standards'])) | {w for d, _, _ in sb.values() for w in d.well} | set(bk.well if bk is not None else [])
    d = wells[wells.well.isin(used) & wells.Ct.notna()]
    n = d.melt_status.value_counts().to_dict()
    worst = next((k for k in ('import_error', 'fail', 'missing_evidence', 'not_evaluated') if n.get(k)), 'pass' if n else 'missing_evidence')
    rec.check('melt', 'flagged' if worst == 'fail' else worst, detail=melt['reason'] or f"wells by status: {n}")

    absent_state = 'import_error' if melt['status'] == 'import_error' else 'missing_evidence'
    ptm = (cfg.get('melt') or {}).get('product_tm')
    lowest_std_ct = float(fit['slope'] * np.log10(fit['range_copies'][0]) + fit['intercept'])
    for name, ws in ctrl.items():
        c = wells[wells.well.isin(ws) & wells.Ct.notna()]
        early_ct = bool(len(c) and (c.Ct < lowest_std_ct + 3.0).any())
        if early_ct:
            c_state = 'flagged'
        elif melt['status'] != 'ok':
            c_state = absent_state
        elif ptm is None:
            c_state = 'not_evaluated'
        elif c['_has_product_tm'].any():
            c_state = 'flagged'
        elif len(c) == 0 or (c.melt_status == 'fail').all():
            c_state = 'pass'
        else:
            c_state = absent_state
        rec.check('control_without_product', c_state, sample=name)
    if 'no_template_control' in rec.controls['missing']:
        rec.check('control_without_product', 'missing_evidence', detail='no no-template control in the layout')

    rec.metric('standard_efficiency', fit['efficiency'] * 100, '%')
    rec.metric('standard_r2', fit['r2'], '1')
    for name, (d_sb, tab, r) in sb.items():
        outside = sum(bool(in_range(ct, fit)) for ct in d_sb.Ct[d_sb.bead])
        rec.check('standard_range', 'flagged' if outside else 'pass', sample=name)
        missing_beads = (
            ['bead wells below threshold'] if r['bead_wells'] == 0 or r['per_bead_median'] is None
            else ['bead wells inside the standard range'] if outside
            else ()
        )
        rec.metric('copies_per_bead_median', r['per_bead_median'], '{copies}', sample=name, denominator=r['bead_wells'],
                   missing=missing_beads)
        rec.metric('beads_per_well_lambda', r['lambda_fitted'], '1', sample=name, denominator=r['wells'],
                   missing=() if (d_sb.beads_est == 0).any() else ['at least one empty well'])
    if bk is not None:
        for name, dd in bk.groupby('sample', sort=False):
            ops = [in_range(ct, fit) for ct in dd.Ct]
            limit = {'>=': fit['range_copies'][1], '<=': fit['range_copies'][0]}
            per = [limit.get(o, c) * f / cfg['bulk']['template_ul'] * cfg['bulk']['eluate_ul'] / b
                   for o, c, f, b in zip(ops, dd.copies, dd.dilution, dd.beads)]
            v, op = osi_run.mean_bound(per, ops)
            rec.check('standard_range', 'flagged' if op else 'pass', sample=name)
            rec.metric('copies_per_bead_mean', v, '{copies}', sample=name, bound=op, claim='estimate', denominator=len(dd),
                       missing=['wells inside the standard range'] if op == '~' else ())
        rec.table('bulk.csv', 'grouped')
    rec.table('standards.csv', 'xy')
    rec.table('wells.csv')
    return dict(status=worst, reason=melt['reason'], wells=n)


def _public_df(df):
    drop_cols = [c for c in df.columns if str(c).startswith('_')]
    return df.drop(columns=drop_cols) if drop_cols else df


# ------------------------------------------------------------------ main
def run(cfg_path, export=None, outdir=None, make_plots=True):
    cfg = read_config(cfg_path, export_override=export)
    base = os.path.dirname(os.path.abspath(cfg_path))
    export = export or os.path.join(base, cfg['export'])
    rec = osi_run.Run('qpcr_quant', outdir or os.path.join(base, cfg.get('outdir', 'qpcr_quant_out')), cfg)
    outdir = rec.outdir
    fh_xl, _ = osi_run.open_regular_nofollow(export)
    with fh_xl:
        excel_bytes = fh_xl.read()
    import hashlib as _hashlib
    export_sha = _hashlib.sha256(excel_bytes).hexdigest()
    cfg_sha = osi_run.sha256(cfg_path)
    wells, melt = load_wells(excel_bytes, cfg.get('ct_column', 'CT'))
    os.makedirs(outdir, exist_ok=True)
    rec.inputs.append(dict(file=os.path.basename(cfg_path), sha256=cfg_sha))
    rec.inputs.append(dict(file=os.path.basename(export), sha256=export_sha))
    s, fit = fit_standards(wells, cfg['standards'])
    q = lambda ct: 10 ** ((np.asarray(ct, float) - fit['intercept']) / fit['slope'])
    wells['copies'] = q(wells.Ct)
    mc = cfg.get('melt') or {}
    m_stat, has_prod = melt_status(wells, melt, mc)
    wells['melt_status'] = m_stat
    wells['_has_product_tm'] = has_prod
    if mc.get('product_tm') is not None:        # blank, not False, where there is no Tm to judge
        wells['melt_ok'] = wells.melt_status.map({'pass': True, 'fail': False})
    osi_run.write_safe_df_csv(_public_df(s), os.path.join(outdir, 'standards.csv'))
    summary = dict(export=os.path.basename(export), standard_curve=fit, single_bead={}, controls={}, control_details={})
    sb = {}
    unit = None
    for g in cfg.get('single_bead') or []:
        d, tab, res = single_bead(wells, g, q, unit=unit if g.get('unit_from_first', True) else None)
        if unit is None and res['unit_copies'] is not None:
            unit = res['unit_copies']
        sb[g['name']] = (d, tab, res); summary['single_bead'][g['name']] = res
        osi_run.write_safe_df_csv(_public_df(d), os.path.join(outdir, f"single_bead_{g['name']}.csv"))
        osi_run.write_safe_df_csv(tab, os.path.join(outdir, f"poisson_{g['name']}.csv"))
    bk = None
    if cfg.get('bulk'):
        bk = bulk(wells, cfg['bulk'], q)
        osi_run.write_safe_df_csv(bk, os.path.join(outdir, 'bulk.csv'))
        agg = bk.groupby('sample').per_bead.agg(['mean', 'min', 'max', 'count'])
        summary['bulk'] = {k: {c: float(v) for c, v in r.items()} for k, r in agg.iterrows()}
        dd = bk.groupby(['sample', 'dilution']).Ct.mean().unstack()
        if dd.shape[1] >= 2:  # dilution check across all consecutive sorted dilution pairs
            sorted_folds = sorted(dd.columns)
            bulk_dil_chk = {}
            for k, r in dd.iterrows():
                pair_gaps = []
                first_dc, first_exp = float('nan'), float('nan')
                for p_idx, (fa, fb) in enumerate(zip(sorted_folds, sorted_folds[1:])):
                    dc = float(r[fb] - r[fa])
                    exp_d = float(np.log10(fb / fa) * -fit['slope'])
                    if p_idx == 0:
                        first_dc, first_exp = dc, exp_d
                    if math.isfinite(dc):
                        pair_gaps.append(abs(dc - exp_d))
                max_gap = max(pair_gaps) if pair_gaps else float('nan')
                entry = dict(delta_ct=first_dc, expected=first_exp)
                if len(sorted_folds) > 2:
                    entry['max_abs_gap'] = max_gap
                bulk_dil_chk[k] = entry
                rec.check(
                    'bulk_dilution',
                    'pass' if (math.isfinite(max_gap) and max_gap <= 0.5)
                    else 'flagged' if math.isfinite(max_gap)
                    else 'missing_evidence',
                    sample=k,
                )
            summary['bulk_dilution_check'] = bulk_dil_chk
    for cg in cfg.get('controls', []):
        d = wells[wells.well.isin(expand_wells(cg['wells']))]
        all_tms = [float(x) for tms in d['_tms'] for x in tms]
        ctrl_info = dict(
            n=int(len(d)),
            min_ct=float(d.Ct.min()) if d.Ct.notna().any() else None,
            tm=all_tms,
        )
        summary['controls'][cg['name']] = ctrl_info
        summary['control_details'][cg['name']] = ctrl_info
    osi_run.write_safe_df_csv(_public_df(wells), os.path.join(outdir, 'wells.csv'))
    summary['melt'] = record(rec, cfg, wells, fit, sb, bk, melt)
    if make_plots:
        plots(cfg, wells, _public_df(s), fit, sb, bk, outdir, try_sheet(excel_bytes, 'Amplification Data'), try_sheet(excel_bytes, 'Melt Curve Raw Data'))
    rec.write(summary)
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    ap.add_argument('config'); ap.add_argument('--export'); ap.add_argument('--outdir'); ap.add_argument('--no-plots', action='store_true')
    a = ap.parse_args()
    s = run(a.config, a.export, a.outdir, not a.no_plots)
    f = s['standard_curve']
    print(f"standard curve: slope {f['slope']:.3f}  intercept {f['intercept']:.2f}  R2 {f['r2']:.4f}  efficiency {f['efficiency']*100:.1f}%")
    print(f"melt: {s['melt']['status']}" + (f" ({s['melt']['reason']})" if s['melt']['reason'] else ''))
    for k, r in s['single_bead'].items():
        med_str = f"{r['per_bead_median']:.3g}" if r['per_bead_median'] is not None else 'refused'
        print(f"{k}: threshold Ct {r['threshold']:.2f}, bead wells {r['bead_wells']}/{r['wells']}, "
              f"background {r['background_copies']:.3g}, per bead median {med_str}, lambda {r['lambda_fitted']:.2f}")
    for k, r in s.get('bulk', {}).items():
        print(f"bulk {k}: per bead mean {r['mean']:.3g} (range {r['min']:.3g}-{r['max']:.3g})")


if __name__ == '__main__':
    main()
