#!/usr/bin/env python3
"""Countess 3 / 3 FL exports -> per-read table, replicate summary, fluorescence with CIs, seeding math.

    python3 cell_count.py PATH [PATH ...] [--group-regex REGEX] [--seed-cells N] [--outdir DIR]

PATH: a Countess export folder (one per read: <name>.csv, <name>_Cloud.json, images, .fcs),
a parent folder (searched recursively), or a CSV file. Every CSV whose header starts with
'Count ID' is read; a sibling <name>_Cloud.json, when present, adds per-cell data.

--group-regex: groups reads into replicates by sample name; the first capture group is the group
  (default: the sample name with a trailing _rep<N>/_<N>/-<N> removed).
--seed-cells N: also report the µl of suspension that holds N live cells.

Outputs: reads.csv, groups.csv, summary.json, run.osi.json, counts.png, fluorescence.png (if any fluorescence),
brightness.png (if Cloud.json present).
"""
import argparse, csv, glob, io, json, math, os, re, sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
import labstyle
import osi_run
from osi_run import SkillError

IMAGES = ('.tif', '.tiff', '.png', '.jpg', '.jpeg', '.bmp', '.czi', '.nd2', '.lif', '.svs')


def wilson(k, n, z=1.96):
    if not (math.isfinite(k) and math.isfinite(n) and n > 0 and 0 <= k <= n):
        return float('nan'), float('nan')
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(max(0.0, p * (1 - p) / n + z * z / (4 * n * n))) / d
    return max(0.0, 100 * (c - h)), min(100.0, 100 * (c + h))


def fnum(v):
    if v is None or str(v).strip() == '':
        return float('nan')
    try:
        x = float(v)
    except (TypeError, ValueError):
        return float('nan')
    return x if math.isfinite(x) else float('nan')


def find_csvs(paths):
    """Every Countess CSV under the paths. A folder with images and no Countess CSV stops the run: skipping it would
    drop a sample without saying so. Earlier output folders of these scripts are skipped."""
    out = []
    for i, raw_p in enumerate(paths, start=1):
        p = osi_run.check_no_symlink_ancestors(raw_p)
        cands = [p] if os.path.isfile(p) else glob.glob(os.path.join(glob.escape(p), '**', '*.csv'), recursive=True)
        before = len(out)
        for c in cands:
            if os.path.islink(c):
                raise SkillError('INVALID_ARGUMENT', f'refusing to access symlink target: {os.path.basename(c)}')
            try:
                fh, _ = osi_run.open_regular_nofollow(c)
                with fh:
                    first_chunk = osi_run.decode_text_bytes(fh.read(256))
                if first_chunk.startswith('Count ID'):
                    out.append(c)
            except UnicodeDecodeError:
                pass
        if os.path.isdir(p) and len(out) == before:
            files = [f for _, _, names in os.walk(p) for f in names]
            n = sum(f.lower().endswith(IMAGES) for f in files)
            if n and not {'reads.csv', 'recount_reads.csv'} & set(files):
                raise not_images(f'input {i} of {len(paths)} ("{os.path.basename(os.path.abspath(p))}") holds {n} image(s) and no Countess CSV')
    return sorted(set(out))


def not_images(what):
    return SkillError('EXPECTED_COUNTESS_CSV_NOT_IMAGES', f'{what}. This script reads Countess CSV exports (header starting '
                      'with "Count ID") and does not count cells in pictures. Export the CSV from the Countess, or count '
                      'the images with CytoCount.')


def cloud(csv_path):
    j = csv_path[:-4] + '_Cloud.json'
    if not os.path.lexists(j):
        return None
    fh, _ = osi_run.open_regular_nofollow(j)
    with fh:
        d = osi_run.strict_json_loads(fh.read())
    res = {}
    cube_indices = {}
    ordered_cubes = []
    for ct in d.get('CellTypeResults', []):
        cells = [c for c in ct.get('Cells', []) if c.get('IsValid', True)]
        cube_name = (ct.get('Cube') or {}).get('Name')
        f_idx = ct.get('FluorescentIndex')
        res[ct['CellType']] = dict(cube=cube_name, cells=cells, light=ct.get('NormalizedLightIntensity'), f_idx=f_idx)
        if cube_name:
            idx_val = int(f_idx) if isinstance(f_idx, int) and not isinstance(f_idx, bool) and f_idx >= 0 else len(ordered_cubes)
            cube_indices[cube_name] = idx_val
            ordered_cubes.append((cube_name, idx_val))
    bf = res.get('Brightfield')
    if not bf:
        return None
    cells = bf['cells']
    out = dict(n_objects=len(cells),
               n_clumped=sum(c.get('ClumpIndex') is not None for c in cells),
               size_um=[c.get('Size') for c in cells],
               cubes={})
    free = np.array([c.get('ClumpIndex') is None for c in cells], dtype=bool)
    if cells:
        if not ordered_cubes and isinstance(cells[0].get('FluorescentBrightness'), list) and cells[0]['FluorescentBrightness']:
            ordered_cubes.append((None, 0))
        for cube_idx_pos, (c_name, f_i) in enumerate(ordered_cubes):
            if not all(
                isinstance(c.get('FluorescentBrightness'), list) and len(c['FluorescentBrightness']) > f_i
                and isinstance(c.get('IsFluorescent'), list) and len(c['IsFluorescent']) > f_i
                for c in cells
            ):
                continue
            b = np.array([c['FluorescentBrightness'][f_i] for c in cells], float)
            f = np.array([bool(c['IsFluorescent'][f_i]) for c in cells], bool)
            c_summary = dict(
                brightness=b.tolist(), positive=f.tolist(),
                k_pos=int(f.sum()), k_pos_nonclumped=int(f[free].sum()), n_nonclumped=int(free.sum()),
                effective_gate=float(b[f].min()) if f.any() else None,
                cube=c_name,
            )
            if c_name:
                out['cubes'][c_name] = c_summary
            if cube_idx_pos == 0:
                out.update(c_summary)
    return out


def _nonneg_fnum(v):
    x = fnum(v)
    return x if (math.isfinite(x) and x >= 0) else float('nan')


def read_one(path, default_group):
    fh, _ = osi_run.open_regular_nofollow(path)
    with fh:
        rows = list(csv.DictReader(io.StringIO(osi_run.decode_text_bytes(fh.read()), newline='')))
    c = cloud(path)
    recs = []
    for row_idx, r in enumerate(rows):
        name = (r.get('Sample name') or '').strip() or os.path.basename(path)[:-4]
        v_pct = _nonneg_fnum(r.get('Viability (%)'))
        if math.isfinite(v_pct) and v_pct > 100.0:
            v_pct = float('nan')
        rec = dict(file=path, _row_index=row_idx, count_id=r.get('Count ID'), sample=name, time=r.get('Date & Time'),
                   mode=r.get('Count mode'),
                   total_per_ml=_nonneg_fnum(r.get('Total concentration')), live_per_ml=_nonneg_fnum(r.get('Live concentration')),
                   dead_per_ml=_nonneg_fnum(r.get('Dead concentration')), total_counted=_nonneg_fnum(r.get('Total cells counted')),
                   live_counted=_nonneg_fnum(r.get('Live cells counted')), dead_counted=_nonneg_fnum(r.get('Dead cells counted')),
                   viability_pct=v_pct, live_size_um=_nonneg_fnum(r.get('Live average size (um)')),
                   aggregation_pct=_nonneg_fnum(r.get('Aggregation (%)')),
                   stain_corrected=r.get('1:1 Stain corrected'), predilution_corrected=r.get('Pre-Dilution corrected'))
        unmeasured_viability = (
            (not math.isfinite(rec['live_counted']) and not math.isfinite(rec['dead_counted']))
            or (
                rec['live_counted'] == 0
                and rec['dead_counted'] == 0
                and (not math.isfinite(rec['total_counted']) or rec['total_counted'] > 0)
            )
        )
        if unmeasured_viability:
            # no viability stain (e.g. brightfield-only count or blank live/dead columns): live/dead not measured
            rec['viability_pct'] = rec['live_per_ml'] = rec['dead_per_ml'] = float('nan')
            rec['live_size_um'] = float('nan')
            rec['viability_measured'] = False
        else:
            rec['viability_measured'] = True
        for cube in ('Cube 1', 'Cube 2'):
            nm = (r.get(f'{cube} name') or '').strip()
            if nm:
                k = _nonneg_fnum(r.get(f'{cube} cells counted')); n = rec['total_counted']
                lo, hi = wilson(k, n)
                prefix = cube.lower().replace(' ', '')
                rec.update({
                    f'{prefix}_name': nm,
                    f'{prefix}_pct': _nonneg_fnum(r.get(f'{cube} (%)')),
                    f'{prefix}_counted': k,
                    f'{prefix}_ci_lo': lo,
                    f'{prefix}_ci_hi': hi,
                })
        if c:
            rec['objects_in_json'] = c['n_objects']; rec['clumped_objects'] = c['n_clumped']
            c1_info = c.get('cubes', {}).get(rec.get('cube1_name')) or c
            if 'k_pos' in c1_info:
                rec['json_pos'] = c1_info['k_pos']
                rec['pos_pct_nonclumped'] = 100 * c1_info['k_pos_nonclumped'] / c1_info['n_nonclumped'] if c1_info['n_nonclumped'] else float('nan')
                rec['effective_gate'] = c1_info['effective_gate']
            if rec.get('cube2_name') and rec['cube2_name'] in c.get('cubes', {}):
                c2_info = c['cubes'][rec['cube2_name']]
                rec['json_pos_cube2'] = c2_info['k_pos']
            rec['_cloud'] = c
        rec['group'] = default_group(name)
        recs.append(rec)
    return recs


def limits(r, base):
    """A concentration as (value, bound). Clumps and very dense samples are undercounted, so the value is a lower
    limit; under 1e5 per ml the instrument cannot resolve it, so 1e5 is the upper limit. The range is about all
    cells in the chamber, so few live cells in a normal sample are still a measurement."""
    if not math.isfinite(r['total_per_ml']) or not math.isfinite(r[base]) or r['total_per_ml'] < 0 or r[base] < 0:
        return float('nan'), ''
    if r['total_per_ml'] < 1e5:
        if base == 'live_per_ml' and r['live_per_ml'] == 0 and r.get('live_counted') == 0:
            return 0.0, ''
        return 1e5, '<='
    high_agg = math.isfinite(r['aggregation_pct']) and r['aggregation_pct'] > 20
    return r[base], '>=' if r['total_per_ml'] > 1e7 or high_agg else ''


def record(rec, recs, groups, seed_cells):
    """Controls, QC checks and metrics for summary.json and run.osi.json."""
    for f in dict.fromkeys(r['file'] for r in recs):
        rec.input(f)
        if os.path.exists(f[:-4] + '_Cloud.json'):
            rec.input(f[:-4] + '_Cloud.json')
    fluor = any('cube1_pct' in r or 'cube2_pct' in r for r in recs)
    rec.control('viability_stain', all(r['viability_measured'] for r in recs))
    if fluor:
        rec.control('non_fluorescent_control', False)       # the export cannot show whether one was read
    by = {}
    for r in recs:
        name = f"read {r['count_id']} {r['sample']}"
        by.setdefault(r['group'], []).append(r)
        n = r['total_counted']
        rec.check('cells_counted', 'pass' if math.isfinite(n) and n >= 100 else 'flagged', sample=name, detail='at least 100')
        rec.check('aggregation', 'missing_evidence' if not math.isfinite(r['aggregation_pct'])
                  else 'pass' if r['aggregation_pct'] <= 20 else 'flagged', sample=name, detail='at most 20%')
        rec.check('concentration_range', 'pass' if math.isfinite(r['total_per_ml']) and 1e5 <= r['total_per_ml'] <= 1e7 else 'flagged',
                  sample=name, detail='1e5 to 1e7 per ml')
        if 'json_pos' in r and 'cube1_counted' in r:
            rec.check('csv_matches_cloud_json', 'pass' if math.isfinite(r['cube1_counted']) and r['json_pos'] == r['cube1_counted'] else 'flagged', sample=name)
        stain = () if r['viability_measured'] else ['a viability stain']
        for key, metric in (('total_per_ml', 'total_concentration'), ('live_per_ml', 'live_concentration')):
            v, op = limits(r, key)
            rec.metric(metric, v, '/mL', sample=name, bound=op, missing=stain if key == 'live_per_ml' else ())
        rec.metric('viability', r['viability_pct'], '%', sample=name, denominator=n, missing=stain)
        for cube in ('cube1', 'cube2'):
            if f'{cube}_pct' in r:
                rec.metric(f'fluorescent_objects_{cube}', r[f'{cube}_pct'], '%', sample=name, denominator=n)
    for g in groups:
        name, rr = f"group {g['group']}", by[g['group']]
        for cube in ('cube1', 'cube2'):
            if f'{cube}_pooled_pct' in g:
                rec.metric(f'fluorescent_objects_{cube}_pooled', g[f'{cube}_pooled_pct'], '%', sample=name,
                           denominator=g[f'_{cube}_pooled_n'])
        if seed_cells:
            rec.metric('seeding_volume', g['ul_for_seed'], 'uL', sample=name,
                       bound=g.get('ul_for_seed_bound') or '', claim='estimate',
                       missing=['reads inside the accurate range'] if g.get('ul_for_seed_status') == 'refused' else ())
    rec.table('reads.csv')
    rec.table('groups.csv', 'grouped')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    ap.add_argument('paths', nargs='+'); ap.add_argument('--group-regex'); ap.add_argument('--seed-cells', type=float)
    ap.add_argument('--outdir', default='cell_count_out'); ap.add_argument('--no-plots', action='store_true')
    a = ap.parse_args()
    run(a.paths, a.group_regex, a.seed_cells, a.outdir, not a.no_plots, verbose=True)


def run(paths, group_regex=None, seed_cells=None, outdir='cell_count_out', plots=True, verbose=False):
    if seed_cells is not None:
        seed_cells = float(osi_run.number(seed_cells, 'seed_cells', positive=True))
    if group_regex is not None:
        try:
            rx = re.compile(group_regex)
        except re.error as exc:
            raise SkillError('INVALID_ARGUMENT', f'invalid group_regex {group_regex!r}: {exc}') from None
        if rx.groups < 1:
            raise SkillError('INVALID_ARGUMENT', f'group_regex {group_regex!r} must contain at least one capture group')
        grp = lambda s: (rx.search(s).group(1) if rx.search(s) else s)
    else:
        grp = lambda s: re.sub(r'([_-](rep)?\d+)$', '', s, flags=re.I)
    recs = []
    for c in find_csvs(paths):
        recs += read_one(c, grp)
    if not recs:
        if any(p.lower().endswith(IMAGES) for p in paths):
            raise not_images('the inputs are image files')
        raise SkillError('NOT_FOUND', 'no Countess CSV (header starting with "Count ID") found. CSV files from other '
                         'programs, CytoCount included, have different columns and are not read here.')
    recs.sort(key=lambda r: (r['time'] or '', str(r['count_id'])))
    rec = osi_run.Run('cell_count', outdir)
    os.makedirs(outdir, exist_ok=True)
    warn = []
    for r in recs:
        if not r['viability_measured']:
            warn.append(f"{r['sample']}: no viability stain in this read; live/dead and viability not measured"
                        + ("; seeding uses total cells" if seed_cells else ''))
        if seed_cells:
            base_key = 'live_per_ml' if r['viability_measured'] else 'total_per_ml'
            v_lim, op_lim = limits(r, base_key)
            seed_op_r = osi_run.FLIP[op_lim]
            if seed_op_r == '~' or not (math.isfinite(v_lim) and v_lim > 0):
                r['ul_for_seed'] = None
                r['ul_for_seed_bound'] = None
                r['ul_for_seed_status'] = 'refused'
            else:
                r['ul_for_seed'] = seed_cells / v_lim * 1000.0
                r['ul_for_seed_bound'] = seed_op_r or None
                r['ul_for_seed_status'] = 'bound' if seed_op_r else 'measured'
        if math.isfinite(r['total_counted']) and r['total_counted'] < 100:
            warn.append(f"{r['sample']}: only {r['total_counted']:.0f} cells counted (counting error ~{100/math.sqrt(max(r['total_counted'],1)):.0f}%)")
        if math.isfinite(r['aggregation_pct']) and r['aggregation_pct'] > 20:
            warn.append(f"{r['sample']}: aggregation {r['aggregation_pct']:.0f}%; concentration is underestimated and fluorescence % mixes clumps")
        if 'json_pos' in r and 'cube1_counted' in r and math.isfinite(r['cube1_counted']) and r['json_pos'] != r['cube1_counted']:
            warn.append(f"{r['sample']}: Cloud.json positives {r['json_pos']} != CSV {r['cube1_counted']:.0f}")
        if math.isfinite(r['total_per_ml']) and not (1e5 <= r['total_per_ml'] <= 1e7):
            warn.append(f"{r['sample']}: {r['total_per_ml']:.3g} cells/ml is outside the ~1e5-1e7 accurate range; dilute or concentrate")

    keys = [k for k in dict.fromkeys(k for r in recs for k in r) if not k.startswith('_')]
    csv_recs = [{**r, 'file': os.path.basename(r['file'])} for r in recs]
    osi_run.write_safe_csv(os.path.join(outdir, 'reads.csv'), csv_recs, fieldnames=keys)

    any_cube2 = any('cube2_pct' in r or 'cube2_counted' in r for r in recs)
    groups = []
    for g in dict.fromkeys(r['group'] for r in recs):
        rr = [r for r in recs if r['group'] == g]
        def ms(k):
            v = np.array([r.get(k, np.nan) for r in rr], float)
            v = v[np.isfinite(v)]
            return (float(v.mean()) if len(v) else float('nan'), float(v.std(ddof=1) / v.mean() * 100) if len(v) > 1 and v.mean() else float('nan'))
        row = dict(group=g, n_reads=len(rr))
        stat_keys = ('total_per_ml', 'live_per_ml', 'viability_pct', 'live_size_um', 'cube1_pct') + (('cube2_pct',) if any_cube2 else ()) + ('aggregation_pct',)
        for k in stat_keys:
            m, cv = ms(k); row[k] = m; row[k + '_cv_pct'] = cv
        for cube in ('cube1', 'cube2'):
            measured = [
                r for r in rr
                if math.isfinite(r.get(f'{cube}_counted', float('nan')))
                and math.isfinite(r['total_counted'])
                and r['total_counted'] > 0
            ]
            if measured:
                kk = sum(r[f'{cube}_counted'] for r in measured)
                nn = sum(r['total_counted'] for r in measured)
                row[f'{cube}_pooled_pct'] = 100 * kk / nn if nn > 0 else float('nan')
                row[f'{cube}_pooled_ci_lo'], row[f'{cube}_pooled_ci_hi'] = wilson(kk, nn)
                row[f'_{cube}_pooled_n'] = nn
                if len(measured) < len(rr):
                    warn.append(f"group {g}: {cube} measured in {len(measured)}/{len(rr)} reads; pooled over measured fluorescence reads only")
        if seed_cells:
            base_key = 'live_per_ml' if math.isfinite(row['live_per_ml']) else 'total_per_ml'
            pairs = [limits(r, base_key) for r in rr if math.isfinite(r[base_key])]
            v_g, op_g = osi_run.mean_bound([p[0] for p in pairs], [p[1] for p in pairs])
            seed_op_g = osi_run.FLIP[op_g]
            if seed_op_g == '~' or not (math.isfinite(v_g) and v_g > 0):
                row['ul_for_seed'] = None
                row['ul_for_seed_bound'] = None
                row['ul_for_seed_status'] = 'refused'
            else:
                row['ul_for_seed'] = seed_cells / v_g * 1000.0
                row['ul_for_seed_bound'] = seed_op_g or None
                row['ul_for_seed_status'] = 'bound' if seed_op_g else 'measured'
        groups.append(row)

    record(rec, recs, groups, seed_cells)
    public_groups = [{k: v for k, v in g.items() if not k.startswith('_')} for g in groups]
    group_fields = list(dict.fromkeys(k for g in public_groups for k in g))
    osi_run.write_safe_csv(os.path.join(outdir, 'groups.csv'), public_groups, fieldnames=group_fields)

    if plots:
        plot(recs, outdir)
    rec.write(dict(n_reads=len(recs), groups=public_groups, warnings=warn, seed_cells=seed_cells))
    if verbose:
        for g in public_groups:
            fl = f"  {g.get('cube1_pooled_pct', float('nan')):.1f}% fluor (95% CI {g.get('cube1_pooled_ci_lo', float('nan')):.1f}-{g.get('cube1_pooled_ci_hi', float('nan')):.1f})" if 'cube1_pooled_pct' in g else ''
            if seed_cells:
                if g.get('ul_for_seed') is not None and math.isfinite(g['ul_for_seed']):
                    b_pref = g.get('ul_for_seed_bound') or ''
                    sd = f"  {b_pref}{g['ul_for_seed']:.1f} µl for {seed_cells:g} cells (live if stained)"
                else:
                    sd = f"  seeding refused for {seed_cells:g} cells (conflicting out-of-range reads)"
            else:
                sd = ''
            print(f"{g['group']:32s} n={g['n_reads']}  total {g['total_per_ml']:.3g}/ml  live {g['live_per_ml']:.3g}/ml  "
                  f"viab {g['viability_pct']:.1f}%{fl}{sd}")
        for x in warn:
            print('WARNING', x)
    return recs, public_groups, warn


def plot(recs, outdir):
    """Rules: _shared/FIGURES.md."""
    x = np.arange(len(recs)); lab = [r['sample'] for r in recs]
    kind = 'single' if len(recs) <= 5 else 'double'
    stained = [r for r in recs if r.get('viability_measured', True)]
    if stained:
        fig, ax = labstyle.figure('double', ncols=2)
        ax[0].bar(x - 0.2, [r['live_per_ml'] for r in recs], 0.4, color=labstyle.STAGES[0], label='Live')
        ax[0].bar(x + 0.2, [r['dead_per_ml'] for r in recs], 0.4, color=labstyle.STAGES[2], label='Dead')
        ax[0].set_ylabel('Cells per ml'); ax[0].legend(loc='upper right'); ax[0].set_title('Concentration')
        ax[1].bar(x, [r['viability_pct'] for r in recs], 0.6, color=labstyle.BLUE)
        ax[1].set_ylabel('Viability (%)'); ax[1].set_ylim(0, 100); ax[1].set_title('Viability')
        for a in ax:
            a.set_xticks(x); a.set_xticklabels(lab, rotation=45, ha='right')
        cap = 'Countess counts per read (cells per ml as exported). Reads without a viability stain show no bars.'
    else:
        fig, ax = labstyle.figure(kind, ncols=1)
        ax.bar(x, [r['total_per_ml'] for r in recs], 0.6, color=labstyle.BLUE)
        ax.set_ylabel('Total objects per ml'); ax.set_xticks(x); ax.set_xticklabels(lab, rotation=45, ha='right')
        cap = 'Countess total objects per ml per read. No viability stain: live/dead not measured.'
    labstyle.save(fig, os.path.join(outdir, 'counts'), caption=cap)
    if any('cube1_pct' in r for r in recs):
        fig, a = labstyle.figure(kind, ncols=1)
        v = np.array([r.get('cube1_pct', np.nan) for r in recs])
        lo = np.array([r.get('cube1_ci_lo', np.nan) for r in recs]); hi = np.array([r.get('cube1_ci_hi', np.nan) for r in recs])
        a.errorbar(x, v, yerr=[np.maximum(0, v - lo), np.maximum(0, hi - v)], fmt='o', color=labstyle.BLUE, ms=4, label='All objects')
        if any('pos_pct_nonclumped' in r for r in recs):
            a.plot(x + 0.15, [r.get('pos_pct_nonclumped', np.nan) for r in recs], 'o', mfc='white',
                   mec=labstyle.BLUE, ms=4, label='Non-clumped')
            a.legend(loc='best')
        a.set_ylim(0, 100)
        c_name = next((r.get('cube1_name') for r in recs if r.get('cube1_name')), 'Fluor')
        a.set_ylabel(f"{c_name}+ objects (%)")
        a.set_xticks(x); a.set_xticklabels(lab, rotation=45, ha='right')
        labstyle.save(fig, os.path.join(outdir, 'fluorescence'), caption=(
            'Fluorescent-positive objects / counted objects per read; error bars are Wilson 95% intervals on '
            'counted objects. Open: positive among non-clumped objects (from Cloud.json).'))
    cl = [r for r in recs if r.get('_cloud', {}).get('brightness')]
    if cl:
        fig, ax = labstyle.figure('single', nrows=len(cl), size=(3.5, min(0.5 * len(cl) + 0.7, 9)), sharex=True)
        ax = np.atleast_1d(ax)
        bins = np.linspace(0, 255, 64)
        for a, r in zip(ax, cl):
            b = np.array(r['_cloud']['brightness']); f = np.array(r['_cloud']['positive'])
            a.hist(b[~f], bins=bins, color=labstyle.STAGES[2]); a.hist(b[f], bins=bins, color=labstyle.STAGES[0])
            if r.get('effective_gate'):
                a.axvline(r['effective_gate'], color=labstyle.INK, lw=0.6, ls=(0, (3, 2)))
            a.set_title(r['sample'], fontsize=7, pad=1)
            a.set_yticks([]); a.spines['left'].set_visible(False)
            if a is not ax[-1]:
                a.tick_params(axis='x', which='both', bottom=False, labelbottom=False)
        ax[-1].set_xlabel('Fluorescent brightness per object')
        labstyle.save(fig, os.path.join(outdir, 'brightness'), caption=(
            'Per-object fluorescent brightness from Cloud.json. Dark: instrument-positive; light: negative; dashed '
            'line: lowest brightness called positive (effective gate).'))


if __name__ == '__main__':
    main()
