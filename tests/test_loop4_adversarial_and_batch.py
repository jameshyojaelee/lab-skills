"""Loop 4 adversarial security/metrology regressions (P0-1..P0-6, P1-1..P1-5, P2-1..P2-3)
and cross-run Batch QC Summary Aggregator (`batch_qc_summary`) tests."""
import csv
import glob
import json
import math
import os
import stat
import subprocess
import sys

import jsonschema
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
import yaml
from PIL import Image

os.environ['LABSTYLE_STRICT'] = '1'
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from lab_skills import (
    batch_qc_summary,
    cell_count,
    cell_count_timecourse,
    cq_qc,
    gel_quant,
    image_recount,
    labstyle,
    library_quant,
    osi_run,
    qpcr_quant,
    tapestation_qc,
)
import synthetic_cfx
import synthetic_countess
import synthetic_gel
import synthetic_qpcr
import synthetic_tapestation
from osi_check import SCHEMA, load

GEL_CFG = os.path.join(ROOT, 'skills', 'gel-quant', 'examples', 'synthetic', 'config.yaml')
QPCR_CFG = os.path.join(ROOT, 'skills', 'qpcr-quant', 'examples', 'single-bead-bulk', 'config.yaml')
LIB_CFG = os.path.join(ROOT, 'skills', 'library-quant', 'examples', 'synthetic', 'config.yaml')


def assert_skill_error(code, fn, *args, **kwargs):
    with pytest.raises(osi_run.SkillError) as exc_info:
        fn(*args, **kwargs)
    payload = json.loads(str(exc_info.value))
    assert payload['code'] == exc_info.value.error_code == code
    assert payload['executed'] is False
    return payload['message']


# ------------------------------------------------------------------ P0-1: qpcr_quant.py
def test_p0_1_qpcr_single_bead_undetermined_empty_wells_and_zero_bead_guard(tmp_path):
    xl = tmp_path / 'qpcr.xlsx'
    truth = synthetic_qpcr.make(str(xl))
    sheets = pd.read_excel(xl, sheet_name=None, header=None)
    res = sheets['Results']
    # Set EVERY empty single-bead well (Ct >= 18.5 in A1-P6) to Undetermined
    hdr_idx = res.index[res[0].astype(str).str.strip() == 'Well'][0]
    sb_wells = set(qpcr_quant.expand_wells('A1-P6'))
    for idx in range(hdr_idx + 1, len(res)):
        w = str(res.iloc[idx, 1]).strip()
        ct_v = pd.to_numeric(res.iloc[idx, 2], errors='coerce')
        if w in sb_wells and (pd.isna(ct_v) or ct_v >= 18.5):
            res.iloc[idx, 2] = 'Undetermined'
    mod_xl = tmp_path / 'all_empty_undet.xlsx'
    with pd.ExcelWriter(mod_xl) as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, header=False, index=False)

    summary = qpcr_quant.run(QPCR_CFG, export=str(mod_xl), outdir=str(tmp_path / 'out'), make_plots=False)
    sb = summary['single_bead']['0.2_per_well']
    assert sb['background_copies'] == 0.0
    assert sb['bead_wells'] == int((truth['k'] > 0).sum())
    assert sb['per_bead_median'] is not None and math.isfinite(sb['per_bead_median'])
    assert abs(math.log10(sb['per_bead_median'] / truth['unit'])) < 0.12
    assert sb['lambda_fitted'] > 0.05
    load(tmp_path / 'out')

    # Also verify 0 bead wells (all wells Undetermined) refuses copies_per_bead_median cleanly without NaN->int crash
    for idx in range(hdr_idx + 1, len(res)):
        if str(res.iloc[idx, 1]).strip() in sb_wells:
            res.iloc[idx, 2] = 'Undetermined'
    zero_xl = tmp_path / 'zero_beads.xlsx'
    with pd.ExcelWriter(zero_xl) as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, header=False, index=False)
    s_zero = qpcr_quant.run(QPCR_CFG, export=str(zero_xl), outdir=str(tmp_path / 'out_zero'), make_plots=False)
    assert s_zero['single_bead']['0.2_per_well']['bead_wells'] == 0
    assert s_zero['single_bead']['0.2_per_well']['per_bead_median'] is None
    assert s_zero['single_bead']['0.2_per_well']['lambda_fitted'] == 0.0
    local_s, _ = load(tmp_path / 'out_zero')
    m_med = [m for m in local_s['metrics'] if m['metric'] == 'copies_per_bead_median' and m['sample'] == '0.2_per_well'][0]
    assert m_med['status'] == 'refused'


def test_p0_1_qpcr_multi_peak_melt_preserves_dimers_and_ntc_contamination(tmp_path):
    xl = tmp_path / 'qpcr.xlsx'
    synthetic_qpcr.make(str(xl))
    sheets = pd.read_excel(xl, sheet_name=None, header=None)
    melt = sheets['Melt Curve Result']
    # Append a secondary 72.0 C primer-dimer row to sample/std well A9 AND an 85.5 C product contamination row to NTC M9
    extra = pd.DataFrame([
        [999, 'A9', 72.0],
        [1000, 'M9', 85.5],
    ])
    sheets['Melt Curve Result'] = pd.concat([melt, extra], ignore_index=True)
    multi_xl = tmp_path / 'multi_melt.xlsx'
    with pd.ExcelWriter(multi_xl) as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, header=False, index=False)

    qpcr_quant.run(QPCR_CFG, export=str(multi_xl), outdir=str(tmp_path / 'out'), make_plots=False)
    s, e = load(tmp_path / 'out')
    wells_df = pd.read_csv(tmp_path / 'out' / 'wells.csv').set_index('well')
    assert wells_df.loc['A9', 'melt_status'] == 'fail'
    assert s['melt']['status'] == 'fail'
    ntc_chk = [c for c in s['qcChecks'] if c['id'] == 'control_without_product' and c['sample'] == 'NTC'][0]
    assert ntc_chk['status'] == 'flagged'
    assert e['qc']['auto'] == 'flagged'


def test_p0_1_qpcr_inf_ct_positive_slope_and_reversed_wells(tmp_path):
    assert_skill_error('INVALID_ARGUMENT', qpcr_quant.expand_wells, 'P6-A1')
    assert_skill_error('INVALID_ARGUMENT', qpcr_quant.expand_wells, 'A10-A2')

    xl = tmp_path / 'qpcr.xlsx'
    synthetic_qpcr.make(str(xl))
    sheets = pd.read_excel(xl, sheet_name=None, header=None)
    res = sheets['Results']
    # Inject 'inf' into standard A9: must be sanitized to NaN (never slope=nan, r2=1.0!)
    res.loc[res[1] == 'A9', 2] = 'inf'
    inf_xl = tmp_path / 'inf_std.xlsx'
    with pd.ExcelWriter(inf_xl) as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, header=False, index=False)
    s_inf = qpcr_quant.run(QPCR_CFG, export=str(inf_xl), outdir=str(tmp_path / 'out_inf'), make_plots=False)
    assert math.isfinite(s_inf['standard_curve']['slope']) and s_inf['standard_curve']['slope'] < 0
    assert s_inf['standard_curve']['n'] == 11

    # Invert standard curve so Ct increases with copy number (positive slope) -> must raise SkillError
    std_levels = [['A9', 'B9'], ['C9', 'D9'], ['E9', 'F9'], ['G9', 'H9'], ['I9', 'J9'], ['K9', 'L9']]
    for lvl_idx, pair in enumerate(std_levels):
        res.loc[res[1].isin(pair), 2] = 30.0 - lvl_idx * 3.3  # highest copies A9 gets Ct=30, lowest K9 gets Ct=13.5!
    pos_xl = tmp_path / 'pos_slope.xlsx'
    with pd.ExcelWriter(pos_xl) as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, header=False, index=False)
    msg = assert_skill_error('INVALID_ARGUMENT', qpcr_quant.run, QPCR_CFG, export=str(pos_xl), outdir=str(tmp_path / 'out_pos'), make_plots=False)
    assert 'slope' in msg


# ------------------------------------------------------------------ P0-2 & P1-2: tapestation_qc.py
def test_p0_2_and_p1_2_tapestation_units_unsized_peaks_bom_and_bounds(tmp_path):
    assert tapestation_qc.num('nan') is None
    assert tapestation_qc.num('inf') is None
    assert tapestation_qc.num('-Infinity') is None
    assert tapestation_qc.num_bound('>1500') == (1500.0, '>')
    assert tapestation_qc.num_bound('<25') == (25.0, '<')

    run_dir = tmp_path / 'd1000_run'
    synthetic_tapestation.write(str(run_dir))

    # Rewrite region table as UTF-8 with BOM + D1000 units: Region Molarity [nmol/l] = 14.0, Conc. [ng/µl] = 3.5
    reg_file = glob.glob(str(run_dir / '*_compactRegionTable.csv'))[0]
    reg_rows = [
        ['WellId', 'From [bp]', 'To [bp]', 'Average Size [bp]', 'Conc. [ng/µl]', 'Region Molarity [nmol/l]', '% of Total', 'Region Comment'],
        ['A1', '300', '600', '420', '3.5', '14.0', '88.0', ''],
        ['B1', '300', '600', '410', '0.0', '0.0', '75.0', ''],
        ['C1', '300', '600', '450', '1.2', '4.5', '60.0', ''],
    ]
    with open(reg_file, 'wb') as fh:
        text = '\r\n'.join(','.join(r) for r in reg_rows) + '\r\n'
        fh.write(b'\xef\xbb\xbf' + text.encode('utf-8'))

    # Rewrite peak table as UTF-8 with BOM with 'Well' as column 0 (exact TAPE-1d repro!),
    # adding an unsized peak ('-') to A1 and '>1500' peak to C1
    pk_file = glob.glob(str(run_dir / '*_compactPeakTable.csv'))[0]
    orig_pk_rows = list(csv.DictReader(open(pk_file, encoding='cp1252')))
    reordered_fields = ['Well', 'Sample Description', 'Size [bp]', 'Calibrated Conc. [pg/µl]', 'Peak Molarity [pmol/l]', '% Integrated Area', 'Peak Comment', 'Observations']
    new_pk_rows = []
    for r in orig_pk_rows:
        w = (r.get('WellId') or r.get('Well') or '').strip()
        sz = r.get('Size [bp]', '')
        obs = r.get('Observations', '')
        if w == 'C1' and 'Marker' not in obs:
            sz = '>1500'
        new_pk_rows.append({
            'Well': w,
            'Sample Description': r.get('Sample Description', ''),
            'Size [bp]': sz,
            'Calibrated Conc. [pg/µl]': r.get('Calibrated Conc. [pg/µl]', ''),
            'Peak Molarity [pmol/l]': r.get('Peak Molarity [pmol/l]', ''),
            '% Integrated Area': r.get('% Integrated Area', ''),
            'Peak Comment': r.get('Peak Comment', ''),
            'Observations': obs,
        })
    # Add unsized peak ('-') with 30% area to A1
    new_pk_rows.append({
        'Well': 'A1', 'Sample Description': '', 'Size [bp]': '-',
        'Calibrated Conc. [pg/µl]': '100', 'Peak Molarity [pmol/l]': '500',
        '% Integrated Area': '30.0', 'Peak Comment': '', 'Observations': '',
    })
    import io as _io
    pk_buf = _io.StringIO()
    pw = csv.DictWriter(pk_buf, fieldnames=reordered_fields, lineterminator='\r\n')
    pw.writeheader()
    pw.writerows(new_pk_rows)
    with open(pk_file, 'wb') as fh:
        fh.write(b'\xef\xbb\xbf' + pk_buf.getvalue().encode('utf-8'))

    out = tapestation_qc.run(str(run_dir), outdir=str(tmp_path / 'out'), plots=False)
    s, _ = load(tmp_path / 'out', 'qc.json')
    by_well = {r['well']: r for r in out['samples']}
    assert set(by_well) == {'A1', 'B1', 'C1'}  # UTF-8 BOM did NOT collapse Well column into ''
    assert math.isclose(by_well['A1']['region_molarity_nM'], 14.0)  # NOT 0.014!
    assert math.isclose(by_well['A1']['region_conc_pg_ul'], 3500.0)
    assert by_well['A1']['pct_area_below'] == 0.0  # unsized peak '-' NOT counted as <200 bp dimer!
    assert by_well['B1']['region_molarity_nM'] == 0.0  # zero preserved, not falsy-dropped!

    c1_main = [m for m in s['metrics'] if m['metric'] == 'main_peak_size' and m['sample'].startswith('C1')][0]
    assert (c1_main['status'], c1_main['bound'], c1_main['value']) == ('bound', '>', 1500.0)


# ------------------------------------------------------------------ P0-3: library_quant.py & cq_qc.py
def test_p0_3_library_quant_bounded_consistency_validation_and_3_dilutions(tmp_path):
    assert_skill_error('INVALID_ARGUMENT', library_quant.expand, 'D1-A1')
    assert_skill_error('INVALID_ARGUMENT', library_quant.expand, 'A12-A1')

    exp_dir = tmp_path / 'exp'
    synthetic_cfx.write(str(exp_dir))
    cq_csv = glob.glob(str(exp_dir / '*Quantification Cq Results.csv'))[0]
    rows = list(csv.reader(open(cq_csv)))
    for r in rows[1:]:
        if r[1].endswith('01'):  # L1: both dilutions out-of-range high (Cq = 2.0)
            r[7] = '2.0'
        elif r[1] in ('A02', 'B02', 'C02'):  # L2 d1 above curve (Cq = 2.0)
            r[7] = '2.0'
        elif r[1] in ('D02', 'E02', 'F02'):  # L2 d2 below curve (Cq = 38.0) -> conflicting '~' -> refused!
            r[7] = '38.0'
    with open(cq_csv, 'w', newline='') as fh:
        csv.writer(fh).writerows(rows)

    fit, libs, _ = library_quant.run(LIB_CFG, export_dir=str(exp_dir), outdir=str(tmp_path / 'out'), plots=True)
    s, e = load(tmp_path / 'out')
    csv_libs = {r['name']: r for r in csv.DictReader(open(tmp_path / 'out' / 'libraries.csv'))}
    json_libs = {r['name']: r for r in s['libraries']}
    osi_l1 = [m for m in s['metrics'] if m['metric'] == 'library_concentration' and m['sample'] == 'L1'][0]
    osi_l2 = [m for m in s['metrics'] if m['metric'] == 'library_concentration' and m['sample'] == 'L2'][0]

    # L1 must match bounded value across CSV, summary.json, and run.osi.json (never unbounded 3.87e4!)
    expected_bound = 20.0 * 1e5 * 452.0 / 400.0 / 1000.0
    assert osi_l1['status'] == 'bound' and osi_l1['bound'] == '>='
    assert math.isclose(osi_l1['value'], expected_bound, rel_tol=0.02)
    assert math.isclose(json_libs['L1']['nM_size_corrected'], osi_l1['value'], rel_tol=1e-9)
    assert math.isclose(float(csv_libs['L1']['nM_size_corrected']), osi_l1['value'], rel_tol=1e-9)
    assert csv_libs['L1']['bound'] == '>=' and csv_libs['L1']['status'] == 'bound'

    # L2 conflicting bounds -> refused consistently across CSV, summary.json, and run.osi.json
    assert osi_l2['status'] == 'refused' and osi_l2['value'] is None
    assert json_libs['L2']['nM_size_corrected'] is None and json_libs['L2']['status'] == 'refused'
    assert csv_libs['L2']['status'] == 'refused'

    # Bad YAML numeric fields rejected via SkillError
    bad_cfg = yaml.safe_load(open(LIB_CFG))
    bad_cfg['libraries'][0]['size_bp'] = True
    (tmp_path / 'bad.yaml').write_text(yaml.safe_dump(bad_cfg))
    assert_skill_error('INVALID_ARGUMENT', library_quant.run, str(tmp_path / 'bad.yaml'), export_dir=str(exp_dir), outdir=str(tmp_path / 'bad_o'), plots=False)

    # 3rd dilution disagreement caught
    cfg3 = yaml.safe_load(open(LIB_CFG))
    cfg3['libraries'] = [dict(
        name='L3dil',
        size_bp=400,
        dilutions=[
            dict(fold=1000, wells=['A3']),
            dict(fold=10000, wells=['B3']),
            dict(fold=100000, wells=['C3']),
        ],
    )]
    rows3 = list(csv.reader(open(cq_csv)))
    for r in rows3[1:]:
        if r[1] == 'A03':
            r[7] = '12.0'
        elif r[1] == 'B03':
            r[7] = '15.32'  # agrees with d1 (+3.32)
        elif r[1] == 'C03':
            r[7] = '22.0'   # disagrees with d2 (+6.68 instead of +3.32!)
    with open(cq_csv, 'w', newline='') as fh:
        csv.writer(fh).writerows(rows3)
    (tmp_path / 'c3.yaml').write_text(yaml.safe_dump(cfg3))
    _, _, warn3 = library_quant.run(str(tmp_path / 'c3.yaml'), export_dir=str(exp_dir), outdir=str(tmp_path / 'o3'), plots=False)
    s3, _ = load(tmp_path / 'o3')
    dil_chk = [c for c in s3['qcChecks'] if c['id'] == 'dilution_agreement' and c['sample'] == 'L3dil'][0]
    assert dil_chk['status'] == 'flagged' and any('1:10000 vs 1:100000' in w for w in warn3)


# ------------------------------------------------------------------ P0-4 & P1-5: cell-count suite
def test_p0_4_and_p1_5_countess_blank_stain_mixed_fluor_cube2_wilson_and_redaction(tmp_path):
    assert all(math.isnan(v) for v in cell_count.wilson(110, 100))
    assert all(math.isnan(v) for v in cell_count.wilson(-5, 100))
    assert math.isnan(cell_count.fnum('inf')) and math.isnan(cell_count.fnum('-inf'))

    raw_dir = tmp_path / 'raw'
    synthetic_countess.write(str(raw_dir))
    csv_files = sorted(glob.glob(str(raw_dir / '*' / '*.csv')))

    # Read 0 (cellsA_rep1): blank Live/Dead cells, Cube 1 = 30.0% (120/400), Cube 2 = 10.0% (40/400)
    # Read 1 (cellsA_rep2): brightfield-only (no Cube 1/Cube 2), Total cells counted = inf
    # Read 2 (cellsB_rep1): low concentration 4e4 with 0 live cells
    for idx, f_path in enumerate(csv_files):
        rows = list(csv.DictReader(open(f_path)))
        r = rows[0]
        if idx == 0:
            r['Live cells counted'] = ''
            r['Dead cells counted'] = ''
            r['Viability (%)'] = ''
            r['Total cells counted'] = '400'
            r['Cube 1 name'] = 'GFP'
            r['Cube 1 cells counted'] = '120'
            r['Cube 1 (%)'] = '30.0'
            r['Cube 2 name'] = 'RFP'
            r['Cube 2 cells counted'] = '40'
            r['Cube 2 (%)'] = '10.0'
        elif idx == 1:
            r['Cube 1 name'] = ''
            r['Cube 1 cells counted'] = ''
            r['Cube 1 (%)'] = ''
            r['Total cells counted'] = 'inf'
            # Remove sibling Cloud.json so mixed BF-only CSV is tested cleanly
            cj = f_path[:-4] + '_Cloud.json'
            if os.path.exists(cj):
                os.unlink(cj)
        elif idx == 2:
            r['Total concentration'] = '40000'
            r['Live concentration'] = '0'
            r['Live cells counted'] = '0'
            r['Dead cells counted'] = '25'
            r['Total cells counted'] = '25'
        with open(f_path, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(r.keys()))
            w.writeheader()
            w.writerows(rows)

    _, groups, warn = cell_count.run([str(raw_dir)], outdir=str(tmp_path / 'out'), plots=False)
    s, _ = load(tmp_path / 'out')
    assert 'viability_stain' in s['controls']['missing']
    g_a = {g['group']: g for g in groups}['cellsA']
    # Mixed fluor/BF group MUST NOT dilute 30% by unmeasured BF replicate!
    assert math.isclose(g_a['cube1_pooled_pct'], 30.0)
    assert math.isclose(g_a['cube2_pooled_pct'], 10.0)

    # Read 1 with 'inf' cells counted must be flagged, never passing >= 100!
    r1_chk = [c for c in s['qcChecks'] if c['id'] == 'cells_counted' and 'cellsA_rep2' in (c['sample'] or '')][0]
    assert r1_chk['status'] == 'flagged'

    # Read 2 with 0 live cells at 4e4 total must report 0.0 live_concentration, not <= 1e5
    live_m = [m for m in s['metrics'] if m['metric'] == 'live_concentration' and 'cellsB' in (m['sample'] or '')][0]
    assert (live_m['value'], live_m['status']) == (0.0, 'measured')

    # reads.csv must NOT leak full host tmp_path
    reads_csv_text = (tmp_path / 'out' / 'reads.csv').read_text()
    assert str(tmp_path) not in reads_csv_text


def test_p0_4e_and_p1_5_image_recount_rgb_16bit_zero_csv_total_and_timecourse_zero_n(tmp_path):
    rng = np.random.default_rng(42)
    H, W = 240, 300
    d_rgb = tmp_path / 'rgb_16bit' / 'S_rep1'
    d_rgb.mkdir(parents=True)
    cfp = np.full((H, W), 45.0, dtype=float)
    cells = []
    pts = [(x, y) for y in np.linspace(30, H - 30, 10) for x in np.linspace(30, W - 30, 12)]
    is_pos = np.arange(len(pts)) < 30  # 25% positive (30 / 120)
    rng.shuffle(is_pos)
    yy, xx = np.ogrid[:H, :W]
    for (cx, cy), pos in zip(pts, is_pos):
        val = 45.0 + float(rng.normal(0.0, 0.7)) + (30.0 if pos else 0.0)
        cfp[(xx - cx) ** 2 + (yy - cy) ** 2 <= 5.0 ** 2] = np.clip(val, 0, 255)
        cells.append(dict(
            PosX=float(cx), PosY=float(cy), RadiusMajor=5.0, RadiusMinor=5.0,
            OrientationDegrees=0.0, Size=10.0, IsValid=True, ClumpIndex=None,
            IsFluorescent=[bool(pos)], FluorescentBrightness=[float(val)],
        ))

    # 1. Save false-colored 3-channel RGB TIFF (signal in Blue channel only!)
    rgb_arr = np.zeros((H, W, 3), dtype=np.uint8)
    rgb_arr[..., 2] = np.round(cfp).astype(np.uint8)
    Image.fromarray(rgb_arr).save(d_rgb / 'S_rep1_CFP.tiff')
    with open(d_rgb / 'S_rep1_Cloud.json', 'w') as fh:
        json.dump(dict(CellTypeResults=[
            dict(CellType='Brightfield', Cells=cells),
            dict(CellType='Epi1', Cube=dict(Name='CFP'), FluorescentIndex=0, NormalizedLightIntensity=50.0),
        ]), fh)
    with open(d_rgb / 'S_rep1.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['Count ID', 'Sample name', 'Date & Time', 'Total cells counted'])
        w.writeheader()
        w.writerow({'Count ID': '3001', 'Sample name': 'S_rep1', 'Date & Time': '2026-12-03 08:00:00', 'Total cells counted': len(pts)})

    reads_rgb, _, _ = image_recount.run([str(d_rgb)], outdir=str(tmp_path / 'out_rgb'), make_plot=False)
    assert abs(reads_rgb[0]['recount_pct'] - 25.0) < 3.0
    assert str(tmp_path) not in (tmp_path / 'out_rgb' / 'recount_reads.csv').read_text()

    # 2. Save 16-bit uint16 TIFF (scaled by 257) + BF fallback with csv_total=0 -> no 2615.887751 magic constant!
    d_16 = tmp_path / 'u16' / 'S16_rep1'
    d_16.mkdir(parents=True)
    Image.fromarray((np.round(cfp).astype(np.uint16) * 257)).save(d_16 / 'S16_rep1_CFP.tiff')
    with open(d_16 / 'S16_rep1_Cloud.json', 'w') as fh:
        json.dump(dict(CellTypeResults=[
            dict(CellType='Brightfield', Cells=cells),
            dict(CellType='Epi1', Cube=dict(Name='CFP'), FluorescentIndex=0, NormalizedLightIntensity=50.0),
        ]), fh)
    with open(d_16 / 'S16_rep1.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['Count ID', 'Sample name', 'Date & Time', 'Total cells counted'])
        w.writeheader()
        w.writerow({'Count ID': '3002', 'Sample name': 'S16_rep1', 'Date & Time': '2026-12-03 08:00:00', 'Total cells counted': len(pts)})
    reads_16, _, _ = image_recount.run([str(d_16)], outdir=str(tmp_path / 'out_16'), make_plot=False)
    assert abs(reads_16[0]['recount_pct'] - reads_rgb[0]['recount_pct']) < 1.0

    # BF fallback with csv_total == 0
    d_fb = tmp_path / 'fb' / 'FB_rep1'
    d_fb.mkdir(parents=True)
    bf_img = np.full((H, W), 128, dtype=np.uint8)
    for (cx, cy), _ in zip(pts[:20], is_pos[:20]):
        bf_img[(xx - cx) ** 2 + (yy - cy) ** 2 <= 6.0 ** 2] = 220
    Image.fromarray(bf_img).save(d_fb / 'FB_rep1_BF.tiff')
    Image.fromarray(np.round(cfp).astype(np.uint8)).save(d_fb / 'FB_rep1_CFP.tiff')
    with open(d_fb / 'FB_rep1_Cloud.json', 'w') as fh:
        json.dump(dict(CellTypeResults=[dict(CellType='Epi1', Cube=dict(Name='CFP'), FluorescentIndex=0)]), fh)
    with open(d_fb / 'FB_rep1.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['Count ID', 'Sample name', 'Date & Time', 'Total cells counted', 'Total concentration'])
        w.writeheader()
        w.writerow({'Count ID': '3003', 'Sample name': 'FB_rep1', 'Date & Time': '2026-12-03 08:00:00', 'Total cells counted': 0, 'Total concentration': 0})
    _, _, fb_warn = image_recount.run([str(d_fb)], outdir=str(tmp_path / 'out_fb'), make_plot=False)
    assert any('concentration refused' in w for w in fb_warn)
    assert not any('2615' in w for w in fb_warn)

    # 3. cell_count_timecourse with n == 0 objects and host-path redaction in timecourse.csv
    tc_raw = tmp_path / 'tc_raw' / 'r0'
    tc_raw.mkdir(parents=True)
    with open(tc_raw / 'cellsA_0.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=[
            'Count ID', 'Sample name', 'Date & Time', 'Total concentration', 'Live concentration',
            'Dead concentration', 'Total cells counted', 'Live cells counted', 'Dead cells counted',
            'Viability (%)', 'Cube 1 name', 'Cube 1 cells counted', 'Cube 1 (%)', 'Cube 1 light intensity',
        ])
        w.writeheader()
        w.writerow({
            'Count ID': '9001', 'Sample name': 'cellsA_rep1', 'Date & Time': '2026-01-02T12:00:00',
            'Total concentration': 0, 'Live concentration': 0, 'Dead concentration': 0,
            'Total cells counted': 0, 'Live cells counted': 0, 'Dead cells counted': 0,
            'Viability (%)': 0, 'Cube 1 name': 'GFP', 'Cube 1 cells counted': 0, 'Cube 1 (%)': 0,
            'Cube 1 light intensity': '50',
        })
    with open(tc_raw / 'cellsA_0_Cloud.json', 'w') as fh:
        json.dump(dict(CellTypeResults=[dict(CellType='Brightfield', Cells=[])]), fh)
    tc_cfg = tmp_path / 'tc.json'
    tc_cfg.write_text(json.dumps(dict(
        input_globs=['tc_raw/*'],
        arm_regex=r'(?P<arm>cellsA)',
        arm_labels={'cellsA': 'Arm A'},
        channel='GFP',
        start_time='2026-01-01T00:00:00',
        title='Zero objects timecourse',
        outdir='tc_out',
    )))
    tc_rows, _ = cell_count_timecourse.run(str(tc_cfg), plots=False)
    assert tc_rows[0]['positive_pct'] is None
    tc_s, tc_e = load(tmp_path / 'tc_out', 'provenance.json')
    assert tc_e['measurements'][0]['status'] == 'refused'
    assert tc_e['measurements'][0]['denominator'] == 0
    assert str(tmp_path) not in (tmp_path / 'tc_out' / 'timecourse.csv').read_text()


# ------------------------------------------------------------------ P0-5 & P1-4: gel_quant.py
def test_p0_5_and_p1_4_gel_float32_pmol_edge_lane_yaml_exp_rgb_and_scn(tmp_path):
    base_img = synthetic_gel.render()
    # 1. Unclipped float32 TIFF (no YAML saturation) must NOT clip brightest band!
    f32_path = tmp_path / 'float32_gel.tif'
    Image.fromarray(base_img.astype(np.float32)).save(f32_path)
    cfg = yaml.safe_load(open(GEL_CFG))
    cfg.pop('saturation', None)
    # Also test YAML scientific notation string ('1e0') and left-edge lane x=2 (< halfwidth=4)
    cfg['lanes'][0]['x'] = 2
    cfg['lanes'][2]['bead_ul'] = '1e0'
    assert isinstance(yaml.safe_load('x: 1e0')['x'], str)
    cfg_path = tmp_path / 'f32.yaml'
    cfg_path.write_text(yaml.safe_dump(cfg))

    g, summ = gel_quant.run(str(cfg_path), image=str(f32_path), outdir=str(tmp_path / 'out_f32'), plots=False)
    s, _ = load(tmp_path / 'out_f32')
    assert summ['saturation_known'] is False
    # None of the sample metrics may be falsely clipped to '>='
    assert all(r['bound'] == '' for r in g.metric_rows), g.metric_rows
    # band_fits.csv MUST include calibrated 'pmol' column!
    bf_rows = list(csv.DictReader(open(tmp_path / 'out_f32' / 'band_fits.csv')))
    a_final_fl = [r for r in bf_rows if r['lane'] == 'A-final' and r['band'] == 'FL'][0]
    std_low_fl = [r for r in bf_rows if r['lane'] == 'Std-low' and r['band'] == 'FL'][0]
    assert 'pmol' in a_final_fl and float(a_final_fl['pmol']) > 0.005
    assert math.isclose(float(std_low_fl['pmol']), 0.01, rel_tol=0.05)

    # 2. Unequal RGB gel image refused unless channel is configured; channel='green' works
    rgb_gel = np.zeros((*base_img.shape, 3), dtype=np.uint8)
    rgb_gel[..., 1] = np.clip(base_img / 16.0, 0, 250).astype(np.uint8)
    rgb_path = tmp_path / 'sybr_green.png'
    Image.fromarray(rgb_gel).save(rgb_path)
    assert_skill_error('INVALID_ARGUMENT', gel_quant.run, str(cfg_path), image=str(rgb_path), outdir=str(tmp_path / 'rgb_bad'), plots=False)
    cfg_green = dict(cfg, channel='green')
    (tmp_path / 'green.yaml').write_text(yaml.safe_dump(cfg_green))
    gel_quant.run(str(tmp_path / 'green.yaml'), image=str(rgb_path), outdir=str(tmp_path / 'rgb_ok'), plots=False)

    # 3. .scn scientific size_mm, width=0, px_per_um conversion & conflict, and malformed .scn
    raw_u16 = base_img.astype('<u2')
    scn_sci = tmp_path / 'sci.scn'
    w_mm = f'{base_img.shape[1] / 10.0:.1e}'.encode()
    h_mm = f'{base_img.shape[0] / 10.0:.1e}'.encode()
    scn_sci.write_bytes(
        b'Content-Type: image\nContent-Length: %d\nContent-Description: ImageData\r\n\r\n' % raw_u16.nbytes
        + raw_u16.tobytes()
        + b'<size_pix width="%d" height="%d"/><size_mm width="%s" height="%s" known="true"/><scanner max_value="4095"/>'
        % (base_img.shape[1], base_img.shape[0], w_mm, h_mm)
    )
    cal_sci = gel_quant.image_scale(str(scn_sci))
    assert cal_sci['status'] == 'measured' and math.isclose(cal_sci['umPerPx'], 100.0)

    scn_zero = tmp_path / 'zero.scn'
    scn_zero.write_bytes(b'<size_pix width="0" height="0"/><size_mm width="56" height="42" known="true"/>')
    assert gel_quant.image_scale(str(scn_zero))['status'] == 'refused'
    assert_skill_error('INVALID_ARGUMENT', gel_quant.read_scn, str(scn_zero))

    cal_px = gel_quant.image_scale(str(f32_path), px_per_um=0.01)
    assert cal_px == dict(status='measured', umPerPx=100.0, source='adapter_converted', originalUnit='px_per_um')
    assert_skill_error('CALIBRATION_CONFLICT', gel_quant.image_scale, str(f32_path), um_per_px=50.0, px_per_um=0.01)


# ------------------------------------------------------------------ P0-6, P1-1, P1-3: _shared contracts & figure gates
def test_p0_6_schema_parity_and_osi_run_closed_contracts(tmp_path):
    osi_repo_schema = os.path.abspath(os.path.join(ROOT, '..', 'OpenScienceInfra', 'schemas', 'envelope.v1.schema.json'))
    local_schema_path = os.path.join(ROOT, 'tests', 'schemas', 'envelope.v1.schema.json')
    local_schema = json.load(open(local_schema_path))
    assert local_schema['properties']['artifacts']['items']['properties']['mediaType']['pattern'] == (
        '^[a-z0-9][a-z0-9.+-]*/[a-z0-9][a-z0-9.+-]*$'
    )
    if os.path.isfile(osi_repo_schema):
        assert local_schema == json.load(open(osi_repo_schema))

    # Boolean metric & denominator rejection; denominator=0 preserved; missing control sets qc.auto='flagged'
    r = osi_run.Run('unit_test', tmp_path / 'run1')
    assert_skill_error('INVALID_ARGUMENT', r.metric, 'bool_val', True, '%')
    assert_skill_error('INVALID_ARGUMENT', r.metric, 'bool_den', 1.0, '%', denominator=False)
    r.control('no_template_control', False)
    r.metric('zero_denom_metric', None, '%', denominator=0, missing=['counted objects'])
    env = r.write({})
    assert env['measurements'][0]['denominator'] == 0
    assert env['qc']['auto'] == 'flagged' and 'control_missing:no_template_control' in env['qc']['findings']

    # Closed design.v1 checks
    base_s = [
        dict(sampleId='s1', unitId='u1', condition='ctrl', role='control_baseline'),
        dict(sampleId='s2', unitId='u2', condition='drug', role='test'),
    ]
    valid_d = dict(schemaVersion='design.v1', experimentalUnit='mouse', unitVsCondition='nested', source='user_confirmed', samples=base_s)
    assert osi_run.check_design(valid_d, require_inferential=True)['nUnits'] == 2

    # Wrong schemaVersion, extra top-level key, extra sample key, duplicate sampleId, bad technicalRepOf, all-excluded, <2 units
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'schemaVersion': 'design.v99'})
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'extraKey': 1})
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'samples': [{**base_s[0], 'bogus': 1}]})
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'samples': [base_s[0], base_s[0]]})
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'samples': 'not-a-list'})
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'samples': [{**base_s[0], 'condition': '   '}]})
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'samples': [base_s[0], {**base_s[1], 'technicalRepOf': 's1'}]})
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'samples': [{**base_s[0], 'technicalRepOf': 's1'}]})
    assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, {**valid_d, 'samples': [{**base_s[0], 'role': 'excluded'}]})
    assert_skill_error('DESIGN_INSUFFICIENT_UNITS', osi_run.check_design, {**valid_d, 'samples': [base_s[0]]}, require_inferential=True)


def test_p0_6_all_six_labstyle_strict_bypasses_closed(tmp_path):
    # Bypass A + B: strict=False / require_caption=False CANNOT override LABSTYLE_STRICT=1; missing caption & clipping caught
    fig, ax = labstyle.figure('single')
    ax.plot([0, 1], [0, 1])
    with pytest.raises(ValueError, match='missing caption sidecar'):
        labstyle.save(fig, tmp_path / 'no_cap', strict=False, require_caption=False)

    fig, ax = labstyle.figure('single')
    ax.plot([0, 1], [0, 1])
    ax.text(1.4, 0.5, 'Clipped Outside Figure', transform=ax.transAxes, clip_on=False)
    with pytest.raises(ValueError, match='clipped'):
        labstyle.save(fig, tmp_path / 'clip', caption='Caption present.', strict=False)

    # Bypass C + P2-1: fig.legend() >6 entries AND CVD conflict with Line2D(color='none', markerfacecolor=...)
    fig, ax = labstyle.figure('single')
    ax.plot([0], [1], linestyle='none', color='none', marker='o', markerfacecolor='#E69F00', label='Orange')
    ax.plot([1], [1], linestyle='none', color='none', marker='o', markerfacecolor='#F0E442', label='Yellow')
    fig.legend(loc='upper right')
    with pytest.raises(ValueError, match='colour-blind'):
        labstyle.save(fig, tmp_path / 'fig_leg_cvd', caption='Caption.')

    fig, ax = labstyle.figure('single')
    for i in range(8):
        ax.plot([0, 1], [i, i + 1], color=labstyle.BLUE, label=f'Item {i}')
    fig.legend()
    with pytest.raises(ValueError, match='8 legend entries'):
        labstyle.save(fig, tmp_path / 'fig_leg_8', caption='Caption.')

    # Bypass D: single-panel + colorbar + suptitle banned
    fig, ax = labstyle.figure('single')
    im = ax.imshow(np.arange(16).reshape(4, 4))
    fig.colorbar(im, ax=ax)
    fig.suptitle('Banned single-panel suptitle')
    with pytest.raises(ValueError, match='figure-wide title on a single panel'):
        labstyle.save(fig, tmp_path / 'cbar_sup', caption='Caption.')

    # Bypass E: Comic Sans MS font AND pdf.fonttype=3 banned
    fig, ax = labstyle.figure('single')
    ax.plot([0, 1], [0, 1])
    ax.set_title('Bad Font', fontfamily='Comic Sans MS')
    with pytest.raises(ValueError, match='font'):
        labstyle.save(fig, tmp_path / 'bad_font', caption='Caption.')

    fig, ax = labstyle.figure('single')
    ax.plot([0, 1], [0, 1])
    plt.rcParams['pdf.fonttype'] = 3
    try:
        with pytest.raises(ValueError, match='pdf.fonttype'):
            labstyle.save(fig, tmp_path / 'bad_pdf_type', caption='Caption.')
    finally:
        labstyle.setup()

    # Bypass F: direct-labeled Orange + Yellow bars without legend
    fig, ax = labstyle.figure('single')
    ax.bar([0, 1], [3, 4], color=['#E69F00', '#F0E442'])
    with pytest.raises(ValueError, match='colour-blind'):
        labstyle.save(fig, tmp_path / 'direct_cvd', caption='Caption.')

    # P2-1: -45 deg (135 deg) colliding rotated labels of unequal length
    fig, ax = labstyle.figure('single')
    ax.plot([0, 1], [0, 1])
    ax.text(0.5, 0.5, 'VeryLongRotatedLabelAlpha', transform=ax.transAxes, rotation=-45, ha='center', va='center')
    ax.text(0.51, 0.5, 'Short', transform=ax.transAxes, rotation=-45, ha='center', va='center')
    with pytest.raises(ValueError, match='text overlap'):
        labstyle.save(fig, tmp_path / 'rot_overlap', caption='Caption.')


def test_p1_1_and_p1_3_csv_formula_escaping_and_atomic_non_symlink_writes(tmp_path):
    for bad in ("=CMD|' /C calc'!A0", '+SUM(A1:A2)', '-1+1', '@IMPORTXML(A1,A2)', '\t=1+1', '\r=1+1', ' =1+1'):
        escaped = osi_run.safe_csv_cell(bad)
        assert escaped.startswith("'"), (bad, escaped)
    # Plain finite negative/scientific numbers stay unprefixed
    assert osi_run.safe_csv_cell('-1.23') == '-1.23'
    assert osi_run.safe_csv_cell('-3.32e-2') == '-3.32e-2'
    assert osi_run.safe_csv_cell(-42.5) == -42.5

    csv_path = tmp_path / 'safe.csv'
    osi_run.write_safe_csv(csv_path, [{'sample': "=CMD|' /C calc'!A0", 'delta': -1.5}])
    raw = csv_path.read_text()
    assert "'=CMD|' /C calc'!A0,-1.5" in raw
    assert stat.S_IMODE(csv_path.stat().st_mode) == 0o600

    # Symlinked output file & symlinked output dir refused
    victim = tmp_path / 'victim.json'
    victim.write_text('{"keep": true}\n')
    link_json = tmp_path / 'link.json'
    link_json.symlink_to(victim)
    assert_skill_error('INVALID_ARGUMENT', osi_run.dump, {'clobber': True}, link_json)
    assert json.loads(victim.read_text()) == {'keep': True}

    real_dir = tmp_path / 'real_out'
    real_dir.mkdir()
    link_dir = tmp_path / 'link_out'
    link_dir.symlink_to(real_dir)
    assert_skill_error('INVALID_ARGUMENT', osi_run.Run, 't', link_dir)


# ------------------------------------------------------------------ Feature Upgrade: batch_qc_summary
def test_batch_qc_summary_multi_skill_rollup_vault_artifacts_and_cli(tmp_path, monkeypatch):
    vault = tmp_path / 'vault'
    runs_root = vault / 'batch_study'
    runs_root.mkdir(parents=True)
    monkeypatch.setenv('OSI_VAULT_ROOT', str(vault))

    # Run 1: passing qpcr_quant run (full melt + NTC + bare_beads -> qc.auto == 'pass')
    xl_qpcr = tmp_path / 'src_qpcr.xlsx'
    synthetic_qpcr.make(str(xl_qpcr))
    qpcr_quant.run(QPCR_CFG, export=str(xl_qpcr), outdir=str(runs_root / 'qpcr_pass'), make_plots=False)

    # Run 2: flagged tapestation_qc run inside a formula-trigger folder name ('=tape_flagged')
    ts_src = tmp_path / 'src_ts'
    synthetic_tapestation.write(str(ts_src))
    (ts_src / 'sample_sheet.csv').unlink()  # unconfirmed -> missing_evidence + missing NTC -> flagged
    tapestation_qc.run(str(ts_src), outdir=str(runs_root / '=tape_flagged'), plots=False)

    # Verify clean 2-run batch (1 pass, 1 flagged -> batch_qc_status == 'flagged')
    clean_out = vault / 'rollup_clean'
    summary, batch_env = batch_qc_summary.run([str(runs_root)], outdir=str(clean_out))
    jsonschema.Draft202012Validator(SCHEMA).validate(batch_env)
    assert summary['n_runs'] == 2 and summary['n_schema_valid'] == 2 and summary['n_schema_invalid'] == 0
    assert summary['batch_qc_status'] == 'flagged'
    assert summary['qc_counts'] == {'pass': 1, 'flagged': 1, 'failed': 0}
    assert set(summary['by_tool']) == {'qpcr_quant', 'tapestation_qc'}
    assert summary['missing_controls_counts'] == {'no_template_control': 1}
    assert len(batch_env['artifacts']) == 2
    assert {a['vaultUri'] for a in batch_env['artifacts']} == {
        'vault://rollup_clean/batch_qc.csv',
        'vault://rollup_clean/batch_qc.json',
    }

    # Verify formula-injection protection & zero host-path leak in batch_qc.csv & batch_qc.json
    json_text = (clean_out / 'batch_qc.json').read_text()
    csv_text = (clean_out / 'batch_qc.csv').read_text()
    assert str(tmp_path) not in csv_text and str(tmp_path) not in json_text

    # Add Run 3 (tampered invalid run.osi.json) and Run 4 (symlinked run directory)
    bad_dir = runs_root / 'tampered_run'
    bad_dir.mkdir()
    (bad_dir / 'run.osi.json').write_text('{"schemaVersion": "envelope.v1", "unexpected": 1}\n')
    sym_dir = runs_root / 'symlink_run'
    sym_dir.symlink_to(runs_root / 'qpcr_pass')

    assert_skill_error(
        'INVALID_ARGUMENT',
        batch_qc_summary.run,
        [str(runs_root)],
        outdir=str(vault / 'rollup_strict'),
        fail_on_invalid=True,
    )

    mixed_out = vault / 'rollup_mixed'
    m_sum, m_env = batch_qc_summary.run([str(runs_root)], outdir=str(mixed_out), fail_on_invalid=False)
    jsonschema.Draft202012Validator(SCHEMA).validate(m_env)
    assert m_sum['n_runs'] == 4 and m_sum['n_schema_valid'] == 2 and m_sum['n_schema_invalid'] == 2
    assert m_sum['batch_qc_status'] == 'failed' and m_env['qc']['auto'] == 'failed'

    # CLI entrypoint test with leading '=' run_label ('=tape_flagged' -> "'=tape_flagged" in batch_qc.csv)
    cli_out = vault / 'rollup_cli'
    proc = subprocess.run(
        [
            sys.executable, '-m', 'lab_skills', 'batch_qc_summary',
            str(runs_root / 'qpcr_pass'), str(runs_root / '=tape_flagged'),
            '--outdir', str(cli_out),
        ],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env={**os.environ, 'PYTHONPATH': ROOT},
    )
    assert proc.returncode == 0, proc.stderr
    assert 'Batch QC (flagged): 2 run(s)' in proc.stdout
    cli_csv = (cli_out / 'batch_qc.csv').read_text()
    assert "\n'=tape_flagged," in cli_csv and str(tmp_path) not in cli_csv
    cli_osi = json.loads((cli_out / 'batch.osi.json').read_text())
    jsonschema.Draft202012Validator(SCHEMA).validate(cli_osi)
