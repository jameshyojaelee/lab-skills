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
import argparse, os, re, sys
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


# ------------------------------------------------------------------ input
def read_sheet(path, name):
    """QuantStudio .xls/.xlsx: header row is the first row whose first cell is 'Well'."""
    raw = pd.read_excel(path, sheet_name=name, header=None)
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
        return [f'{r}{c}' for c in range(c0, c1 + 1) for r in ROWS[ROWS.index(r0):ROWS.index(r1) + 1]]
    m = re.fullmatch(r'rows:([A-P]+)\s+col:(\d+)', spec)
    if m:
        return [f'{r}{m.group(2)}' for r in m.group(1)]
    if ',' in spec:
        return expand_wells([s.strip() for s in spec.split(',')])
    return [spec]


def require(df, sheet, *columns):
    gone = [c for c in columns if c not in df.columns]
    if gone:
        raise ValueError(f'{sheet} sheet: missing column(s) {", ".join(gone)}; found {", ".join(map(str, df.columns))}')


def load_wells(export, ct_col='CT'):
    """Returns (wells, melt_import). A run without a melt sheet is 'missing_evidence'; a melt sheet that is there
    but cannot be read is 'import_error'. Neither is a pass."""
    try:
        sheets = pd.ExcelFile(export).sheet_names
        if 'Results' not in sheets:
            raise ValueError(f'no Results sheet; found {", ".join(sheets)}')
        r = read_sheet(export, 'Results')
        require(r, 'Results', 'Well Position', ct_col)
    except ValueError as e:
        raise SkillError('INVALID_ARGUMENT', f'{e} (set ct_column if the Ct column has another name)') from None
    r['well'] = r['Well Position'].astype(str).str.strip()
    r['Ct'] = pd.to_numeric(r[ct_col], errors='coerce')
    r['Tm'] = np.nan
    melt = dict(status='ok', reason=None)
    if 'Melt Curve Result' not in sheets:
        melt = dict(status='missing_evidence', reason='no Melt Curve Result sheet in the export')
    else:
        try:
            m = read_sheet(export, 'Melt Curve Result')
            require(m, 'Melt Curve Result', 'Well Position', 'Tm')
            m['well'] = m['Well Position'].astype(str).str.strip()
            m['Tm'] = pd.to_numeric(m['Tm'], errors='coerce')
            r['Tm'] = r.well.map(m.drop_duplicates('well').set_index('well').Tm)
        except Exception as e:
            melt = dict(status='import_error', reason=str(e))
    return r[['well', 'Ct', 'Tm']], melt


def melt_status(wells, melt, mc):
    """Per well: pass / fail against product_tm, not_evaluated without one, else why there is no Tm."""
    absent = 'import_error' if melt['status'] == 'import_error' else 'missing_evidence'
    if mc.get('product_tm') is None:
        return np.where(wells.Tm.isna(), absent, 'not_evaluated')
    ok = (wells.Tm - mc['product_tm']).abs() <= mc.get('tolerance', 1.5)
    return np.where(wells.Tm.isna(), absent, np.where(ok, 'pass', 'fail'))


def read_config(path):
    """Load the layout and turn every numeric field into a number, or stop and name the field."""
    with open(path) as fh:
        cfg = yaml.safe_load(fh)

    def cast(d, where, *keys, positive=True):
        for k in keys:
            if d.get(k) is not None:
                d[k] = number(d[k], f'{where}.{k}', positive)
    st = cfg['standards']
    cast(st, 'standards', 'top_copies', 'stock_molar', 'stock_dilution', 'template_ul', 'fold')
    for lv in st['levels']:
        if isinstance(lv, dict):
            cast(lv, 'standards.levels', 'copies')
    cast(cfg.get('melt') or {}, 'melt', 'product_tm', 'tolerance')
    for g in cfg.get('single_bead') or []:
        cast(g, f"single_bead.{g['name']}", 'lambda_planned', 'min_gap', *(['threshold'] if g.get('threshold') != 'auto' else []))
    if cfg.get('bulk'):
        cast(cfg['bulk'], 'bulk', 'template_ul', 'eluate_ul')
        for smp in cfg['bulk']['samples']:
            where = f"bulk.{smp['name']}"
            cast(smp, where, 'beads')
            cast(smp.get('bead_count') or {}, where + '.bead_count', 'per_ul', 'dilution', 'volume_ul')
            for dil in smp['dilutions']:
                cast(dil, where + '.dilutions', 'fold')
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
    s['copies'] = s.well.map(cp); s['log10_copies'] = np.log10(s.copies)
    s = s.dropna(subset=['Ct'])
    slope, icpt = np.polyfit(s.log10_copies, s.Ct, 1)
    pred = slope * s.log10_copies + icpt
    r2 = 1 - ((s.Ct - pred) ** 2).sum() / ((s.Ct - s.Ct.mean()) ** 2).sum()
    eff = 10 ** (-1 / slope) - 1
    s['residual'] = s.Ct - pred
    return s, dict(slope=float(slope), intercept=float(icpt), r2=float(r2), efficiency=float(eff),
                   n=int(len(s)), range_copies=[float(s.copies.min()), float(s.copies.max())])


def auto_threshold(ct, min_gap=1.5):
    """Largest gap in sorted Ct values; returns midpoint, or None if no gap >= min_gap."""
    v = np.sort(ct[np.isfinite(ct)])
    if len(v) < 3:
        return None
    gaps = np.diff(v); i = int(np.argmax(gaps))
    return float((v[i] + v[i + 1]) / 2) if gaps[i] >= min_gap else None


def poisson_table(k, lam_planned):
    n = len(k); lam = -np.log(max((k == 0).mean(), 1e-9))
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
            sys.exit(f"group {g['name']}: no Ct gap >= min_gap; set threshold by hand")
    d['copies'] = q(d.Ct)
    d['bead'] = d.Ct < thr
    bg = float(d.loc[~d.bead, 'copies'].median()) if (~d.bead).any() else 0.0
    d['copies_minus_bg'] = d.copies - bg
    # unit = copies of one bead; from this block's median unless given (use a low-lambda block)
    unit = unit or float(d.loc[d.bead, 'copies_minus_bg'].median())
    d['beads_est'] = np.where(d.bead, np.maximum(1, np.rint(d.copies_minus_bg / unit)), 0).astype(int)
    d['per_bead'] = np.where(d.bead, d.copies_minus_bg / d.beads_est.clip(lower=1), np.nan)
    per = d.loc[d.bead, 'per_bead']
    tab, lam = poisson_table(d.beads_est.values, g.get('lambda_planned'))
    res = dict(threshold=float(thr), wells=int(len(d)), bead_wells=int(d.bead.sum()),
               background_copies=bg, per_bead_median=float(per.median()) if len(per) else None,
               per_bead_mean=float(per.mean()) if len(per) else None,
               per_bead_cv=float(per.std() / per.mean()) if len(per) > 1 else None,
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
    import matplotlib.pyplot as plt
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
            C.plot(sx['T'], sx.d / sx.d.max(), lw=0.4, alpha=0.6, color=labstyle.INK if w in std else labstyle.BLUE)
        C.set_xlabel('Temperature (°C)'); C.set_ylabel('−dF/dT (norm.)')
    else:
        labstyle.empty(C, 'melt data not in export')
    if melt is not None and cfg.get('melt', {}).get('product_tm'):
        C.axvline(cfg['melt']['product_tm'], color=labstyle.TARGET, lw=0.6, ls=(0, (3, 2)))
    C.set_title('Melt curves')
    M = np.full((16, 24), np.nan)
    for _, w in wells.iterrows():
        m = re.fullmatch(r'([A-P])(\d+)', w.well)
        if m and np.isfinite(w.Ct):
            M[ROWS.index(m.group(1)), int(m.group(2)) - 1] = w.Ct
    cols = np.where(np.isfinite(M).any(0))[0]
    ncol = int(cols.max()) + 1 if len(cols) else 24
    im = D.imshow(M[:, :ncol], cmap='Blues_r', vmin=np.nanmin(M), vmax=40, aspect='auto')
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
        v = d.loc[d.bead, 'per_bead']
        G.scatter(xi + rng.uniform(-0.15, 0.15, len(v)), v, s=6, lw=0, color=labstyle.BLUE)
        G.hlines(v.median(), xi - 0.25, xi + 0.25, color=labstyle.INK, lw=0.8)
        ticks.append(name.replace('_', ' ')); xi += 1
    if bk is not None and len(bk):
        for sn, dd in bk.groupby('sample', sort=False):
            G.scatter(np.full(len(dd), xi) + rng.uniform(-0.12, 0.12, len(dd)), dd.per_bead, s=10,
                      facecolor='white', edgecolor=labstyle.INK, lw=0.6)
            G.hlines(dd.per_bead.mean(), xi - 0.25, xi + 0.25, color=labstyle.INK, lw=0.8)
            ticks.append(str(dd.label.iloc[0])); xi += 1
    G.set_yscale('log'); G.set_xticks(range(len(ticks))); G.set_xticklabels(ticks, rotation=30, ha='right')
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

    # melt: every standard and sample well that amplified must show the product
    used = set(standard_copies(cfg['standards'])) | {w for d, _, _ in sb.values() for w in d.well} | set(bk.well if bk is not None else [])
    d = wells[wells.well.isin(used) & wells.Ct.notna()]
    n = d.melt_status.value_counts().to_dict()
    worst = next((k for k in ('import_error', 'fail', 'missing_evidence', 'not_evaluated') if n.get(k)), 'pass' if n else 'missing_evidence')
    rec.check('melt', 'flagged' if worst == 'fail' else worst, detail=melt['reason'] or f"wells by status: {n}")
    for name, ws in ctrl.items():
        c = wells[wells.well.isin(ws) & wells.Ct.notna()]
        rec.check('control_without_product', 'flagged' if (c.melt_status == 'pass').any()
                  else 'pass' if (c.melt_status == 'fail').all() else 'missing_evidence', sample=name)
    if 'no_template_control' in rec.controls['missing']:
        rec.check('control_without_product', 'missing_evidence', detail='no no-template control in the layout')

    rec.metric('standard_efficiency', fit['efficiency'] * 100, '%')
    rec.metric('standard_r2', fit['r2'], '1')
    for name, (d, tab, r) in sb.items():
        outside = sum(bool(in_range(ct, fit)) for ct in d.Ct[d.bead])
        rec.check('standard_range', 'flagged' if outside else 'pass', sample=name)
        rec.metric('copies_per_bead_median', r['per_bead_median'], '{copies}', sample=name, denominator=r['bead_wells'],
                   missing=['bead wells inside the standard range'] if outside else ())
        rec.metric('beads_per_well_lambda', r['lambda_fitted'], '1', sample=name, denominator=r['wells'],
                   missing=() if (d.beads_est == 0).any() else ['at least one empty well'])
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


# ------------------------------------------------------------------ main
def run(cfg_path, export=None, outdir=None, make_plots=True):
    cfg = read_config(cfg_path)
    base = os.path.dirname(os.path.abspath(cfg_path))
    export = export or os.path.join(base, cfg['export'])
    outdir = outdir or os.path.join(base, cfg.get('outdir', 'qpcr_quant_out'))
    rec = osi_run.Run('qpcr_quant', outdir, cfg)
    wells, melt = load_wells(export, cfg.get('ct_column', 'CT'))
    os.makedirs(outdir, exist_ok=True)
    rec.input(export)
    s, fit = fit_standards(wells, cfg['standards'])
    q = lambda ct: 10 ** ((np.asarray(ct, float) - fit['intercept']) / fit['slope'])
    wells['copies'] = q(wells.Ct)
    mc = cfg.get('melt') or {}
    wells['melt_status'] = melt_status(wells, melt, mc)
    if mc.get('product_tm') is not None:        # blank, not False, where there is no Tm to judge
        wells['melt_ok'] = wells.melt_status.map({'pass': True, 'fail': False})
    s.to_csv(os.path.join(outdir, 'standards.csv'), index=False)
    summary = dict(export=os.path.basename(export), standard_curve=fit, single_bead={}, controls={})
    sb = {}
    unit = None
    for g in cfg.get('single_bead') or []:
        d, tab, res = single_bead(wells, g, q, unit=unit if g.get('unit_from_first', True) else None)
        unit = unit or res['unit_copies']
        sb[g['name']] = (d, tab, res); summary['single_bead'][g['name']] = res
        d.to_csv(os.path.join(outdir, f"single_bead_{g['name']}.csv"), index=False)
        tab.to_csv(os.path.join(outdir, f"poisson_{g['name']}.csv"), index=False)
    bk = None
    if cfg.get('bulk'):
        bk = bulk(wells, cfg['bulk'], q)
        bk.to_csv(os.path.join(outdir, 'bulk.csv'), index=False)
        agg = bk.groupby('sample').per_bead.agg(['mean', 'min', 'max', 'count'])
        summary['bulk'] = {k: {c: float(v) for c, v in r.items()} for k, r in agg.iterrows()}
        dd = bk.groupby(['sample', 'dilution']).Ct.mean().unstack()
        if dd.shape[1] == 2:  # dilution check: expected delta Ct = log10(fold ratio) / -slope ... per 10x ~ 3.32
            f0, f1 = sorted(dd.columns)
            exp_d = np.log10(f1 / f0) * -fit['slope']
            summary['bulk_dilution_check'] = {k: dict(delta_ct=float(r[f1] - r[f0]), expected=float(exp_d)) for k, r in dd.iterrows()}
            for k, v in summary['bulk_dilution_check'].items():
                gap = abs(v['delta_ct'] - v['expected'])
                rec.check('bulk_dilution', 'pass' if gap <= 0.5 else 'flagged' if gap == gap else 'missing_evidence', sample=k)
    for cg in cfg.get('controls', []):
        d = wells[wells.well.isin(expand_wells(cg['wells']))]
        summary['controls'][cg['name']] = dict(n=int(len(d)), min_ct=float(d.Ct.min()) if d.Ct.notna().any() else None,
                                               tm=[float(x) for x in d.Tm.dropna()])
    wells.to_csv(os.path.join(outdir, 'wells.csv'), index=False)
    summary['melt'] = record(rec, cfg, wells, fit, sb, bk, melt)
    if make_plots:
        plots(cfg, wells, s, fit, sb, bk, outdir, try_sheet(export, 'Amplification Data'), try_sheet(export, 'Melt Curve Raw Data'))
    rec.write(summary)
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('config'); ap.add_argument('--export'); ap.add_argument('--outdir'); ap.add_argument('--no-plots', action='store_true')
    a = ap.parse_args()
    s = run(a.config, a.export, a.outdir, not a.no_plots)
    f = s['standard_curve']
    print(f"standard curve: slope {f['slope']:.3f}  intercept {f['intercept']:.2f}  R2 {f['r2']:.4f}  efficiency {f['efficiency']*100:.1f}%")
    print(f"melt: {s['melt']['status']}" + (f" ({s['melt']['reason']})" if s['melt']['reason'] else ''))
    for k, r in s['single_bead'].items():
        print(f"{k}: threshold Ct {r['threshold']:.2f}, bead wells {r['bead_wells']}/{r['wells']}, "
              f"background {r['background_copies']:.3g}, per bead median {r['per_bead_median']:.3g}, lambda {r['lambda_fitted']:.2f}")
    for k, r in s.get('bulk', {}).items():
        print(f"bulk {k}: per bead mean {r['mean']:.3g} (range {r['min']:.3g}-{r['max']:.3g})")


if __name__ == '__main__':
    main()
