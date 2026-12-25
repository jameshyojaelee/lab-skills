#!/usr/bin/env python3
"""qPCR library quantification against DNA standards of known concentration (e.g. KAPA Library
Quantification, Illumina P5/P7 primers), with size correction and a dilution-agreement check.

    python3 library_quant.py config.yaml [--export-dir DIR] [--outdir DIR]

Reads Bio-Rad CFX Maestro CSV exports ("Quantification Cq Results.csv", optional
"Quantification Amplification Results_SYBR.csv", "Melt Curve Peak Results.csv") or a QuantStudio
Results sheet (.xls/.xlsx). Outputs: libraries.csv, standards.csv, summary.json,
run.osi.json, library_quant.png.

Per library:
  pM in well        = 10^((Cq - intercept) / slope), from the standard curve (log10 pM vs Cq)
  undiluted pM      = pM in well x dilution fold        (per dilution, mean of replicates)
  size-corrected nM = mean undiluted pM x standard size / library size / 1000
  fluorometric nM   = ng/ul x 1e6 / (660 x library size)  (if given), and the qPCR / fluorometric ratio
"""
import argparse, csv, glob, io, math, os, re, sys
import numpy as np
import yaml

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
import labstyle
import osi_run
from osi_run import SkillError, number

ROWS = 'ABCDEFGHIJKLMNOP'
WELL_ID_RE = re.compile(r'^[A-P](?:[1-9]|1\d|2[0-4])$')

ALLOWED_LIB_TOP_KEYS = frozenset({
    'export_dir', 'outdir', 'cq_file', 'ct_column',
    'standards', 'ntc', 'libraries', 'melt', 'study', 'design',
})
ALLOWED_LIB_MELT_KEYS = frozenset({'product_tm', 'tolerance'})
ALLOWED_LIB_STD_KEYS = frozenset({'size_bp', 'levels', 'pM', 'wells'})
ALLOWED_LIB_STD_LEVEL_KEYS = frozenset({'pM', 'wells'})
ALLOWED_LIB_ENTRY_KEYS = frozenset({'name', 'size_bp', 'fluorometric_ng_ul', 'dilutions'})
ALLOWED_LIB_DILUTION_KEYS = frozenset({'fold', 'wells'})


def norm_well(w):
    m = re.fullmatch(r'\s*([A-Pa-p])0*(\d+)\s*', str(w))
    return f'{m.group(1).upper()}{int(m.group(2))}' if m else str(w).strip()


def expand(spec):
    if isinstance(spec, list):
        out = []
        for s in spec:
            out.extend(expand(s))
        return out
    s_str = str(spec).strip()
    if ',' in s_str:
        return expand([part.strip() for part in s_str.split(',') if part.strip()])
    m = re.fullmatch(r'\s*([A-Pa-p])0*(\d+)\s*-\s*([A-Pa-p])0*(\d+)\s*', s_str)
    if m:
        r0, c0, r1, c1 = m.group(1).upper(), int(m.group(2)), m.group(3).upper(), int(m.group(4))
        if ROWS.index(r0) > ROWS.index(r1) or c0 > c1 or c0 < 1 or c1 > 24:
            raise SkillError('INVALID_ARGUMENT', f'invalid or reversed well range: {spec}')
        return [f'{r}{c}' for c in range(c0, c1 + 1) for r in ROWS[ROWS.index(r0):ROWS.index(r1) + 1]]
    return [norm_well(s_str)]


def find(d, pattern):
    hits = sorted(glob.glob(os.path.join(glob.escape(d), pattern)))
    return hits[0] if hits else None


def read_cq(cfg, export_dir):
    osi_run.check_no_symlink_ancestors(export_dir)
    p = cfg.get('cq_file')
    p = os.path.join(export_dir, p) if p else find(export_dir, '*Quantification Cq Results.csv')
    if p and p.endswith('.csv'):
        fh, _ = osi_run.open_regular_nofollow(p)
        with fh:
            text = osi_run.decode_text_bytes(fh.read())
        out = {}
        for r in csv.DictReader(io.StringIO(text, newline='')):
            try:
                val = float(r['Cq'])
                out[norm_well(r['Well'])] = val if math.isfinite(val) else float('nan')
            except (ValueError, KeyError, TypeError):
                out[norm_well(r.get('Well', ''))] = float('nan')
        return out, p
    import pandas as pd   # QuantStudio .xls/.xlsx
    p = p or find(export_dir, '*.xls*')
    if not p or not os.path.lexists(p):
        raise SkillError('NOT_FOUND', 'no Cq CSV or QuantStudio Excel export found')
    fh_xl, _ = osi_run.open_regular_nofollow(p)
    with fh_xl:
        xl_bytes = fh_xl.read()
    raw = pd.read_excel(io.BytesIO(xl_bytes), sheet_name='Results', header=None)
    hits = raw.index[raw[0].astype(str).str.strip() == 'Well']
    if not len(hits):
        raise SkillError('INVALID_ARGUMENT', 'Results sheet has no header row starting with Well')
    i = hits[0]
    df = raw.iloc[i + 1:]; df.columns = raw.iloc[i].astype(str).str.strip()
    out = {}
    for w, c in zip(df['Well Position'], df[cfg.get('ct_column', 'CT')]):
        val = pd.to_numeric(c, errors='coerce')
        fval = float(val) if pd.notna(val) else float('nan')
        out[norm_well(w)] = fval if math.isfinite(fval) else float('nan')
    return out, p


def read_melt(export_dir):
    p = find(export_dir, '*Melt Curve Peak Results.csv')
    out = {}
    if p:
        fh, _ = osi_run.open_regular_nofollow(p)
        with fh:
            text = osi_run.decode_text_bytes(fh.read())
        for r in csv.DictReader(io.StringIO(text, newline='')):
            try:
                tm = float(r['Melt Temperature'])
                if math.isfinite(tm):
                    out.setdefault(norm_well(r['Well']), []).append(tm)
            except (ValueError, TypeError, KeyError):
                pass
    return out


def read_amp(export_dir):
    p = find(export_dir, '*Quantification Amplification Results*.csv')
    if not p:
        return None
    fh, _ = osi_run.open_regular_nofollow(p)
    with fh:
        text = osi_run.decode_text_bytes(fh.read())
    rd = csv.reader(io.StringIO(text, newline='')); hdr = next(rd)
    ci = hdr.index('Cycle'); wells = [norm_well(h) for h in hdr[ci + 1:]]
    rows = [r for r in rd if r and r[ci]]
    cyc = np.array([float(r[ci]) for r in rows])
    return cyc, {w: np.array([float(r[ci + 1 + j]) for r in rows]) for j, w in enumerate(wells)}


def limits(per, fit):
    """Undiluted pM as (value, bound). Dilutions inside the standard range give a plain mean. When none is
    inside, the end of the curve gives a limit: '>=' if the wells are above it, '<=' if below or without a Cq."""
    if not per:
        return float('nan'), '~'
    ok = [p['pM_undiluted'] for p in per if p['in_range']]
    if ok:
        return float(np.mean(ok)), ''
    lo_cq, hi_cq = fit['cq_range']
    pm = lambda c: 10 ** ((c - fit['intercept']) / fit['slope'])
    above = [pm(lo_cq) * p['fold'] for p in per if np.isfinite(p['cq_mean']) and p['cq_mean'] < lo_cq]
    below = [pm(hi_cq) * p['fold'] for p in per if not (np.isfinite(p['cq_mean']) and p['cq_mean'] < lo_cq)]
    return (float('nan'), '~') if above and below else (max(above), '>=') if above else (min(below), '<=')


def _require_valid_wells(spec, where, allow_empty=False):
    ws = [w for w in expand(spec) if w] if spec not in (None, '', []) else []
    if not ws:
        if allow_empty:
            return []
        raise SkillError('INVALID_ARGUMENT', f'{where}: must expand to at least one well')
    bad = [w for w in ws if not WELL_ID_RE.fullmatch(w)]
    if bad:
        raise SkillError('INVALID_ARGUMENT', f'{where}: invalid well coordinate(s): {", ".join(bad[:5])}')
    return ws


def _validate_config(cfg):
    osi_run.require_mapping_keys(cfg, 'config', ALLOWED_LIB_TOP_KEYS, required=('standards', 'libraries'))
    for sk in ('export_dir', 'outdir', 'cq_file', 'ct_column'):
        if sk in cfg and cfg[sk] is not None and (not isinstance(cfg[sk], str) or not cfg[sk].strip()):
            raise SkillError('INVALID_ARGUMENT', f'config.{sk} must be a non-empty string')
    if cfg.get('melt') is not None:
        osi_run.require_mapping_keys(cfg['melt'], 'melt', ALLOWED_LIB_MELT_KEYS)
        if cfg['melt'].get('product_tm') is not None:
            cfg['melt']['product_tm'] = float(number(cfg['melt']['product_tm'], 'melt.product_tm'))
        if cfg['melt'].get('tolerance') is not None:
            cfg['melt']['tolerance'] = float(number(cfg['melt']['tolerance'], 'melt.tolerance'))
    if 'ntc' in cfg and cfg['ntc'] is not None:
        _require_valid_wells(cfg['ntc'], 'ntc', allow_empty=True)
    st = cfg['standards']
    osi_run.require_mapping_keys(st, 'standards', ALLOWED_LIB_STD_KEYS)
    if st.get('size_bp') is not None:
        st['size_bp'] = float(number(st['size_bp'], 'standards.size_bp'))
    if 'levels' in st:
        if 'pM' in st or 'wells' in st:
            raise SkillError('INVALID_ARGUMENT', 'standards cannot mix levels with pM/wells')
        if not isinstance(st['levels'], list) or not st['levels']:
            raise SkillError('INVALID_ARGUMENT', 'standards.levels must be a non-empty list')
        for idx, lv in enumerate(st['levels']):
            osi_run.require_mapping_keys(lv, f'standards.levels[{idx}]', ALLOWED_LIB_STD_LEVEL_KEYS, required=('pM', 'wells'))
            lv['pM'] = float(number(lv['pM'], f'standards.levels[{idx}].pM'))
            _require_valid_wells(lv['wells'], f'standards.levels[{idx}].wells')
    elif 'pM' in st and 'wells' in st:
        if not isinstance(st['pM'], list) or not st['pM']:
            raise SkillError('INVALID_ARGUMENT', 'standards.pM must be a non-empty list')
        st['pM'] = [float(number(p, f'standards.pM[{i}]')) for i, p in enumerate(st['pM'])]
        _require_valid_wells(st['wells'], 'standards.wells')
    else:
        raise SkillError('INVALID_ARGUMENT', 'standards requires levels or pM + wells')

    libs = cfg.get('libraries')
    if not isinstance(libs, list) or not libs:
        raise SkillError('INVALID_ARGUMENT', 'libraries must be a non-empty list')
    for idx, s in enumerate(libs):
        osi_run.require_mapping_keys(s, f'libraries[{idx}]', ALLOWED_LIB_ENTRY_KEYS, required=('name', 'size_bp', 'dilutions'))
        if not isinstance(s['name'], str) or not s['name'].strip():
            raise SkillError('INVALID_ARGUMENT', f'libraries[{idx}].name must be a non-empty string')
        where = f"libraries.{s['name']}"
        s['size_bp'] = float(number(s.get('size_bp'), f'{where}.size_bp'))
        if s.get('fluorometric_ng_ul') is not None:
            s['fluorometric_ng_ul'] = float(number(s['fluorometric_ng_ul'], f'{where}.fluorometric_ng_ul'))
        dils = s.get('dilutions')
        if not isinstance(dils, list) or not dils:
            raise SkillError('INVALID_ARGUMENT', f'{where}.dilutions must be a non-empty list')
        for didx, d in enumerate(dils):
            osi_run.require_mapping_keys(d, f'{where}.dilutions[{didx}]', ALLOWED_LIB_DILUTION_KEYS, required=('fold', 'wells'))
            d['fold'] = float(number(d.get('fold'), f'{where}.dilutions[{didx}].fold'))
            _require_valid_wells(d['wells'], f'{where}.dilutions[{didx}].wells')
    return cfg


def record(rec, cfg, fit, libs, pers, melt, cq, std_tm=()):
    """Controls, QC checks and metrics for summary.json and run.osi.json."""
    rec.control('standard_curve', True)
    ntc = [w for w in expand(cfg['ntc']) if w] if cfg.get('ntc') else []
    rec.control('no_template_control', bool(ntc))
    rec.check('standard_efficiency', 'pass' if 0.9 <= fit['efficiency'] <= 1.1 else 'flagged', detail='90 to 110%')
    rec.check('standard_r2', 'pass' if fit['r2'] >= 0.99 else 'flagged', detail='at least 0.99')
    rec.check('ntc_after_lowest_standard', 'missing_evidence' if not ntc or any(w not in cq for w in ntc)
              else 'flagged' if any(np.isfinite(cq[w]) and cq[w] < fit['cq_range'][1] + 3 for w in ntc) else 'pass')
    rec.metric('standard_efficiency', fit['efficiency'] * 100, '%')
    rec.metric('standard_r2', fit['r2'], '1')
    mc = cfg.get('melt') or {}
    melt_tol = float(mc.get('tolerance', 1.5))
    ref_tm = mc.get('product_tm')
    if ref_tm is None and std_tm:
        ref_tm = float(np.median(std_tm))
    for r, per, s in zip(libs, pers, cfg['libraries']):
        name = r['name']
        op = r.get('bound') or ('~' if r.get('status') == 'refused' else '')
        nM = r['nM_size_corrected']
        sds = [p['cq_sd'] for p in per if np.isfinite(p['cq_sd'])]
        rec.check('standard_range', 'pass' if all(p['in_range'] for p in per) else 'flagged', sample=name)
        rec.check('replicate_sd', 'missing_evidence' if not sds else 'pass' if max(sds) <= 0.2 else 'flagged', sample=name,
                  detail='at most 0.2 cycles')
        rec.check('dilution_agreement', 'missing_evidence' if r.get('_max_dilution_gap') is None
                  else 'pass' if r['_max_dilution_gap'] <= 0.5 else 'flagged', sample=name)
        well_peaks = [melt.get(w, []) for d in s['dilutions'] for w in expand(d['wells'])]
        counts = [len(p) for p in well_peaks]
        single_tms = [p[0] for p in well_peaks if len(p) == 1]
        tm_bad = (
            (ref_tm is not None and any(abs(t - ref_tm) > melt_tol for t in single_tms))
            or (ref_tm is None and single_tms and (
                (len(single_tms) >= 2 and (max(single_tms) - min(single_tms)) > melt_tol)
                or min(single_tms) < 75.0
            ))
        )
        melt_state = (
            'flagged' if (any(n > 1 for n in counts) or tm_bad)
            else 'pass' if (counts and all(n == 1 for n in counts))
            else 'missing_evidence'
        )
        rec.check('single_melt_peak', melt_state, sample=name)
        gone = ['a dilution inside the standard range'] if op == '~' else ()
        rec.metric('library_concentration', nM, 'nmol/L', sample=name, bound='' if op == '~' else op, missing=gone)
        if r.get('fluorometric_nM'):
            ratio = (nM / r['fluorometric_nM']) if (nM is not None and np.isfinite(nM) and r['fluorometric_nM'] > 0) else float('nan')
            rec.metric('qpcr_over_fluorometric', ratio, '1', sample=name, bound='' if op == '~' else op, claim='estimate', missing=gone)
    rec.table('libraries.csv', 'grouped')
    rec.table('standards.csv', 'xy')


def run(cfg_path, export_dir=None, outdir=None, plots=True):
    cfg = _validate_config(osi_run.load_strict_yaml(cfg_path))
    base = os.path.dirname(os.path.abspath(cfg_path))
    export_dir = export_dir or os.path.join(base, cfg.get('export_dir', '.'))
    outdir = outdir or os.path.join(base, cfg.get('outdir', 'library_quant_out'))
    rec_ = osi_run.Run('library_quant', outdir, cfg)
    os.makedirs(outdir, exist_ok=True)
    rec_.input(cfg_path)
    cq, cq_path = read_cq(cfg, export_dir)
    rec_.input(cq_path)
    melt_csv_p = find(export_dir, '*Melt Curve Peak Results.csv')
    if melt_csv_p:
        rec_.input(melt_csv_p)
    amp_csv_p = find(export_dir, '*Quantification Amplification Results*.csv')
    if amp_csv_p:
        rec_.input(amp_csv_p)
    st = cfg['standards']
    sw = expand(st['wells']) if 'wells' in st else None
    if 'levels' not in st and len(st['pM']) != len(sw):
        raise SkillError('INVALID_ARGUMENT', 'standards.pM and standards.wells must have equal length')
    lv = st['levels'] if 'levels' in st else [dict(pM=float(p), wells=[w]) for p, w in zip(st['pM'], sw)]
    pts = [(float(l['pM']), cq.get(norm_well(w), np.nan)) for l in lv for w in expand(l['wells'])]
    pts = [(p, c) for p, c in pts if np.isfinite(c) and np.isfinite(p) and p > 0]
    if len(pts) < 2 or len({p for p, _ in pts}) < 2:
        raise SkillError('INVALID_ARGUMENT', 'standard curve requires at least 2 distinct standard concentrations with finite Cq')
    x = np.log10([p for p, _ in pts]); y = np.array([c for _, c in pts], dtype=float)
    slope, icpt = np.polyfit(x, y, 1)
    pred = slope * x + icpt
    ss_tot = float(((y - y.mean()) ** 2).sum())
    ss_res = float(((y - pred) ** 2).sum())
    if not (np.isfinite(slope) and np.isfinite(icpt) and ss_tot > 0):
        raise SkillError('INVALID_ARGUMENT', 'standard curve regression failed: degenerate or non-finite Cq values')
    if slope >= 0:
        raise SkillError('INVALID_ARGUMENT', f'invalid standard curve: slope {slope:.3f} >= 0 (Cq must decrease with higher pM)')
    r2 = float(1.0 - ss_res / ss_tot)
    eff = float(10.0 ** (-1.0 / slope) - 1.0)
    fit = dict(slope=float(slope), intercept=float(icpt), r2=r2, efficiency=eff, n=len(pts),
               cq_range=[float(y.min()), float(y.max())], standard_size_bp=float(st.get('size_bp', 452)))
    pm = lambda c: 10 ** ((c - icpt) / slope)
    melt = read_melt(export_dir)
    std_tm = [t for l in lv for w in expand(l['wells']) for t in melt.get(norm_well(w), [])[:1]]
    warn = []
    if not (0.9 <= eff <= 1.1):
        warn.append(f'standard curve efficiency {eff*100:.1f}% outside 90-110%')
    if r2 < 0.99:
        warn.append(f'standard curve R2 {r2:.4f} < 0.99')
    libs, pers = [], []
    for s in cfg['libraries']:
        size = float(s['size_bp'])
        per = []
        for d in s['dilutions']:
            c = np.array([cq.get(w, np.nan) for w in expand(d['wells'])], float)
            ok = c[np.isfinite(c)]
            mc = float(ok.mean()) if len(ok) else float('nan')
            pw = pm(mc) if np.isfinite(mc) else float('nan')
            per.append(dict(fold=float(d['fold']), cq_mean=mc, cq_sd=float(ok.std(ddof=1)) if len(ok) > 1 else float('nan'),
                            n=len(ok), pM_well=pw, pM_undiluted=pw * float(d['fold']) if np.isfinite(pw) else float('nan'),
                            in_range=bool(fit['cq_range'][0] - 0.5 <= mc <= fit['cq_range'][1] + 0.5) if len(ok) else False))
        und, bound_op = limits(per, fit)
        if bound_op == '~' or not np.isfinite(und):
            status, bound_field = 'refused', None
            und_out, nM = float('nan'), float('nan')
        else:
            status = 'bound' if bound_op else 'measured'
            bound_field = bound_op or None
            und_out = und
            nM = und * fit['standard_size_bp'] / size / 1000.0
        n_in_range = sum(1 for p in per if p['in_range'])
        rec = dict(
            name=s['name'],
            size_bp=size,
            nM_size_corrected=nM,
            pM_undiluted_uncorrected=und_out,
            status=status,
            bound=bound_field,
            dilutions_used=n_in_range,
        )
        for i, p in enumerate(per):
            rec.update({f'd{i+1}_fold': p['fold'], f'd{i+1}_cq': p['cq_mean'], f'd{i+1}_cq_sd': p['cq_sd'],
                        f'd{i+1}_pM_undiluted': p['pM_undiluted'], f'd{i+1}_in_range': p['in_range']})

        finite_per = [p for p in per if np.isfinite(p['cq_mean'])]
        gaps = []
        for idx_pair, (pa, pb) in enumerate(zip(finite_per, finite_per[1:])):
            dcq = pb['cq_mean'] - pa['cq_mean']
            exp_dcq = float(np.log10(pb['fold'] / pa['fold']) * -slope)
            gap = abs(dcq - exp_dcq)
            gaps.append(gap)
            if idx_pair == 0:
                rec['delta_cq'] = dcq
                rec['delta_cq_expected'] = exp_dcq
                rec['dilution_ratio'] = (
                    pa['pM_undiluted'] / pb['pM_undiluted']
                    if (np.isfinite(pb['pM_undiluted']) and pb['pM_undiluted'] > 0)
                    else float('nan')
                )
            if gap > 0.5:
                warn.append(f"{s['name']}: dilutions 1:{pa['fold']:g} vs 1:{pb['fold']:g} differ by {dcq:.2f} cycles, expected {exp_dcq:.2f} (inhibition or pipetting)")
        rec['_max_dilution_gap'] = max(gaps) if gaps else None

        for p in per:
            if p['n'] and np.isfinite(p['cq_sd']) and p['cq_sd'] > 0.2:
                warn.append(f"{s['name']} 1:{p['fold']:g}: replicate Cq SD {p['cq_sd']:.2f} > 0.2")
            if p['n'] and not p['in_range']:
                warn.append(f"{s['name']} 1:{p['fold']:g}: Cq {p['cq_mean']:.2f} outside the standard range, not used")
        if s.get('fluorometric_ng_ul') is not None:
            fl = float(s['fluorometric_ng_ul']) * 1e6 / (660 * size)
            rec['fluorometric_nM'] = fl
            rec['qpcr_over_fluorometric'] = (nM / fl) if (fl > 0 and np.isfinite(nM)) else float('nan')
        tms = [t for d in s['dilutions'] for w in expand(d['wells']) for t in melt.get(w, [])[:1]]
        if tms:
            rec['melt_tm_mean'] = float(np.mean(tms))
            if any(len(melt.get(w, [])) > 1 for d in s['dilutions'] for w in expand(d['wells'])):
                warn.append(f"{s['name']}: more than one melt peak in some wells")
        libs.append(rec); pers.append(per)
    for c in cfg.get('ntc', []) and [cfg['ntc']] or []:
        for w in expand(c):
            if np.isfinite(cq.get(w, np.nan)) and cq[w] < fit['cq_range'][1] + 3:
                warn.append(f'NTC {w} Cq {cq[w]:.1f} close to the lowest standard')
    record(rec_, cfg, fit, libs, pers, melt, cq, std_tm=std_tm)
    public_libs = [{k: v for k, v in r.items() if not k.startswith('_')} for r in libs]
    osi_run.write_safe_csv(
        os.path.join(outdir, 'libraries.csv'),
        public_libs,
        fieldnames=list(dict.fromkeys(k for r in public_libs for k in r)),
    )
    std_rows = [dict(pM=p, Cq=c, residual=float(r)) for (p, c), r in zip(pts, y - pred)]
    osi_run.write_safe_csv(os.path.join(outdir, 'standards.csv'), std_rows, fieldnames=['pM', 'Cq', 'residual'])
    if plots:
        plot(cfg, fit, pts, public_libs, read_amp(export_dir), lv, outdir)
    rec_.write(dict(cq_file=os.path.basename(cq_path), standard_curve=fit, standard_tm=std_tm, libraries=public_libs, warnings=warn))
    return fit, public_libs, warn


def plot(cfg, fit, pts, libs, amp, lv, outdir):
    """Rules: _shared/FIGURES.md. Two figures: QC (curve + amplification) and concentrations."""
    fig, ax = labstyle.figure('double', ncols=2)
    A, B = ax
    x = np.log10([p for p, _ in pts]); y = [c for _, c in pts]
    xs = np.linspace(x.min() - 0.5, x.max() + 0.5, 20)
    A.plot(xs, fit['slope'] * xs + fit['intercept'], color=labstyle.GREY, lw=0.7)
    A.plot(x, y, 'o', mfc='white', mec=labstyle.INK, ms=4, label='Standards')
    first = True
    for r in libs:
        j = 1
        while f'd{j}_cq' in r:
            if np.isfinite(r[f'd{j}_cq']):
                A.plot((r[f'd{j}_cq'] - fit['intercept']) / fit['slope'], r[f'd{j}_cq'], 'o', color=labstyle.BLUE,
                       ms=3, label='Libraries' if first else None)
                first = False
            j += 1
    A.set_xlabel('log$_{10}$ pM in well'); A.set_ylabel('Cq'); A.set_title('Standard curve')
    A.legend(loc='lower left')
    A.text(0.97, 0.95, f"efficiency {fit['efficiency']*100:.1f}%, R² {fit['r2']:.4f}", transform=A.transAxes,
           ha='right', va='top', fontsize=7, color=labstyle.MUTED)
    if amp:
        cyc, d = amp
        sw = {w for l in lv for w in expand(l['wells'])}
        lw = {w for s_ in cfg['libraries'] for dd in s_['dilutions'] for w in expand(dd['wells'])}
        for w, v in d.items():
            if w in sw or w in lw:
                B.plot(cyc, v, color=labstyle.INK if w in sw else labstyle.BLUE, lw=0.5, alpha=0.7)
        B.set_xlabel('Cycle'); B.set_ylabel('RFU')
    else:
        labstyle.empty(B, 'amplification data not in export')
    B.set_title('Amplification')
    labstyle.save(fig, os.path.join(outdir, 'library_quant_qc'), caption=(
        'Standard curve: Cq vs log10 pM of the DNA standards (open), least-squares fit; libraries (blue) placed on '
        'the curve at each dilution. Amplification: black = standards, blue = libraries.'))
    fig, ax = labstyle.figure('single' if len(libs) <= 6 else 'double', ncols=1)
    xi = np.arange(len(libs)); two = any('fluorometric_nM' in r for r in libs); w = 0.38 if two else 0.6
    vals = [
        r['nM_size_corrected']
        if (r['nM_size_corrected'] is not None and np.isfinite(r['nM_size_corrected']) and r['nM_size_corrected'] > 0)
        else np.nan
        for r in libs
    ]
    bars = ax.bar(xi - (w / 2 if two else 0), vals, w, color=labstyle.BLUE, label='qPCR, size-corrected')
    fl_vals = [r.get('fluorometric_nM', np.nan) for r in libs]
    if two:
        ax.bar(xi + w / 2, fl_vals, w, color=labstyle.STAGES[2], label='Fluorometric')
        ax.legend(loc='upper left')
    finite_pos = [v for v in vals + (fl_vals if two else []) if np.isfinite(v) and v > 0]
    if finite_pos:
        ax.set_yscale('log')
        lo_y = min(finite_pos) * 0.4
        hi_y = max(finite_pos) * (8.0 if two else 2.5)
        ax.set_ylim(lo_y, hi_y)
    ax.set_ylabel('Undiluted library (nM)')
    for r, b in zip(libs, bars):
        v = b.get_height()
        if not (np.isfinite(v) and v > 0):
            continue
        pref = '≥' if r.get('bound') == '>=' else '≤' if r.get('bound') == '<=' else ''
        label_txt = pref + (f'{v:.0f}' if v >= 10 else f'{v:.2g}')
        ax.annotate(label_txt, (b.get_x() + b.get_width() / 2, v), xytext=(0, 1),
                    textcoords='offset points', ha='center', va='bottom', fontsize=7)
    ax.set_xticks(xi); ax.set_xticklabels([r['name'] for r in libs], rotation=45 if len(libs) > 4 else 0,
                                          ha='right' if len(libs) > 4 else 'center')
    labstyle.save(fig, os.path.join(outdir, 'library_quant'), caption=(
        'Undiluted library concentration. qPCR: mean of in-range dilutions x fold, x standard size / library size '
        '(or bounded at the curve limit when outside range). Fluorometric: ng/µl x 1e6 / (660 x library size).'))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    ap.add_argument('config'); ap.add_argument('--export-dir'); ap.add_argument('--outdir'); ap.add_argument('--no-plots', action='store_true')
    a = ap.parse_args()
    fit, libs, warn = run(a.config, a.export_dir, a.outdir, not a.no_plots)
    print(f"standard curve: slope {fit['slope']:.3f}  efficiency {fit['efficiency']*100:.1f}%  R2 {fit['r2']:.5f}")
    for r in libs:
        extra = f"  fluorometric {r['fluorometric_nM']:.2f} nM (ratio {r['qpcr_over_fluorometric']:.2f})" if 'fluorometric_nM' in r else ''
        nm_val = r['nM_size_corrected']
        nm_str = f"{(r.get('bound') or '')}{nm_val:.3f}" if (nm_val is not None and np.isfinite(nm_val)) else 'refused'
        print(f"{r['name']:16s} {nm_str:>9s} nM  ({r['size_bp']:.0f} bp){extra}")
    for x in warn:
        print('WARNING', x)


if __name__ == '__main__':
    main()
