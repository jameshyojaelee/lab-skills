"""Loop 10 unit & adversarial regression tests verifying full remediation of all
lab-skills findings from loop_10_rev-hub.md (P0-1..P0-5, P1-1..P1-7, P2-1, P2-2, P2-4)."""
import copy
import csv
import json
import math
import os
import shutil
import subprocess
import sys

import jsonschema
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
    repro_manifest,
    tapestation_qc,
)
import synthetic_cfx
import synthetic_countess
import synthetic_gel
import synthetic_qpcr
import synthetic_tapestation
from osi_check import SCHEMA as ENVELOPE_SCHEMA, load

REPRO_SCHEMA = json.loads(
    open(os.path.join(ROOT, 'tests', 'schemas', 'repro_manifest.v1.schema.json'), encoding='utf-8').read()
)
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


def _write_scn(path, img_arr=None, mm_w=56.0, mm_h=42.0, known=True):
    arr = (img_arr if img_arr is not None else synthetic_gel.render()).astype('<u2')
    h, w = arr.shape
    known_str = b'true' if known else b'false'
    payload = (
        b'Content-Type: image\nContent-Length: %d\nContent-Description: ImageData\r\n\r\n' % arr.nbytes
        + arr.tobytes()
        + (b'\n<size_pix width="%d" height="%d"/><scanner max_value="4095"/>' % (w, h))
        + (b'<size_mm width="%g" height="%g" known="%s"/>' % (mm_w, mm_h, known_str))
    )
    path.write_bytes(payload)
    return path


def _write_recount_fixture(
    root,
    reads_spec=None,
    dtype=np.uint8,
    cfp_bg=50.0,
    cfp_pos_signal=35.0,
    gfp_bg=20.0,
    bleed_slope=0.40,
):
    """Create synthetic Countess raw image recount folders (CFP/GFP TIFFs + Cloud.json + CSV)."""
    root_s = os.fspath(root)
    os.makedirs(root_s, exist_ok=True)
    rng = np.random.default_rng(11)
    H, W = 240, 320
    if reads_spec is None:
        reads_spec = [
            ('3001', 'GrpA_rep1', True, 0.30),
            ('3002', 'GrpA_rep2', True, 0.30),
        ]
    max_val = 65535 if dtype == np.uint16 else 255
    for cid, name, with_gfp, true_frac in reads_spec:
        d = os.path.join(root_s, f'{cid}_{name}')
        os.makedirs(d, exist_ok=True)
        cfp = np.full((H, W), float(cfp_bg), dtype=float)
        gfp = np.full((H, W), float(gfp_bg), dtype=float)
        xs = np.linspace(24, W - 24, 15)
        ys = np.linspace(24, H - 24, 8)
        pts = [(x, y) for y in ys for x in xs]
        n = len(pts)
        is_pos = np.arange(n) < int(round(n * true_frac))
        rng.shuffle(is_pos)
        cells = []
        yy, xx = np.ogrid[:H, :W]
        for (cx, cy), pos in zip(pts, is_pos):
            g_val = float(rng.uniform(10.0, 40.0)) if with_gfp else 0.0
            c_add = (bleed_slope * g_val if with_gfp else 0.0) + (float(cfp_pos_signal) if pos else 0.0)
            m = (xx - cx) ** 2 + (yy - cy) ** 2 <= 5.0 ** 2
            cfp[m] = np.clip(cfp_bg + c_add, 0, max_val)
            gfp[m] = np.clip(gfp_bg + g_val, 0, max_val)
            cells.append(dict(
                PosX=float(cx),
                PosY=float(cy),
                RadiusMajor=5.0,
                RadiusMinor=5.0,
                OrientationDegrees=0.0,
                Size=10.0,
                IsValid=True,
                ClumpIndex=None,
                IsFluorescent=[bool(pos)],
                FluorescentBrightness=[float(min(255.0, cfp_bg + c_add))],
            ))
        Image.fromarray(np.round(cfp).astype(dtype)).save(os.path.join(d, f'{name}_CFP.tiff'))
        if with_gfp:
            Image.fromarray(np.round(gfp).astype(dtype)).save(os.path.join(d, f'{name}_GFP.tiff'))
        ct_results = [
            dict(CellType='Brightfield', Cells=cells),
            dict(CellType='Epi1', Cube=dict(Name='CFP'), FluorescentIndex=0, NormalizedLightIntensity=80.0),
        ]
        if with_gfp:
            ct_results.append(
                dict(CellType='Epi2', Cube=dict(Name='GFP'), FluorescentIndex=0, NormalizedLightIntensity=80.0)
            )
        with open(os.path.join(d, f'{name}_Cloud.json'), 'w', encoding='utf-8') as fh:
            json.dump(dict(CellTypeResults=ct_results), fh)
        with open(os.path.join(d, f'{name}.csv'), 'w', encoding='utf-8', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=['Count ID', 'Sample name', 'Date & Time', 'Total cells counted', 'Aggregation (%)'])
            w.writeheader()
            w.writerow({
                'Count ID': cid,
                'Sample name': name,
                'Date & Time': '2026-12-03 08:00:00',
                'Total cells counted': n,
                'Aggregation (%)': '4.0',
            })


# ------------------------------------------------------------------ P0-1: tapestation_qc.py
def test_p0_1_tapestation_confirmed_sheet_blocks_reserved_and_internal_column_injection(tmp_path):
    run_dir = tmp_path / 'ts_run'
    synthetic_tapestation.write(str(run_dir))

    # Change region table header (cp1252-encoded) to unrecognized [amol/l] so region_molarity must be refused
    reg_csv = next(run_dir.glob('*_compactRegionTable.csv'))
    reg_csv.write_bytes(
        reg_csv.read_bytes().replace(b'Region Molarity [pmol/l]', b'Region Molarity [amol/l]')
    )

    # R1a, R1b, R1c: reserved instrument metric columns and underscore-prefixed private keys MUST fail closed
    for hostile_col in (
        '_molarity_unit_ok',
        ' _molarity_unit_ok ',
        'main_peak_bound',
        'MAIN_PEAK_BOUND',
        'region_pct_total',
        'region_conc_pg_ul',
        'attribution_status',
        'main_peak_bp',
    ):
        bad_sheet = tmp_path / f'bad_{hostile_col.strip()}.csv'
        bad_sheet.write_text(
            f'Well,Sample_Name,Confirmed,{hostile_col}\n'
            'A1,S1,yes,true\nB1,S2,yes,true\nC1,S3,yes,true\n',
            encoding='utf-8',
        )
        assert_skill_error(
            'INVALID_ARGUMENT',
            tapestation_qc.run,
            str(run_dir),
            sheet=str(bad_sheet),
            outdir=str(tmp_path / 'bad_out'),
            plots=False,
        )

    # Valid confirmed extra metadata columns (Group, Notes) succeed AND never alter refused fmol/l metric
    good_sheet = tmp_path / 'good_sheet.csv'
    good_sheet.write_text(
        'Well,Sample_Name,Confirmed,Group,Notes\n'
        'A1,Lib1,yes,Ctrl,ok\nB1,Lib2,yes,Ctrl,ok\nC1,Lib3,yes,Treat,ok\n',
        encoding='utf-8',
    )
    out = tmp_path / 'ts_good_out'
    res = tapestation_qc.run(str(run_dir), sheet=str(good_sheet), outdir=str(out), plots=False)
    assert res['attribution_status'] == 'sample_sheet_confirmed'
    s, env = load(out, summary='qc.json')
    mol_metrics = [m for m in s['metrics'] if m['metric'] == 'region_molarity']
    assert mol_metrics and all(m['status'] == 'refused' and m['value'] is None for m in mol_metrics)
    rows = list(csv.DictReader(open(out / 'qc_table.csv', encoding='utf-8')))
    assert rows[0]['Group'] == 'Ctrl' and '_molarity_unit_ok' not in rows[0]


# ------------------------------------------------------------------ P0-2 & P2-2: repro_manifest.py + schema
def test_p0_2_and_p2_2_repro_manifest_batch_verify_tamper_calibration_and_schema_parity(tmp_path):
    # 1. R2a & R2b: batch_qc_summary manifest verification succeeds on BOTH unique and duplicate run labels (#1/#2)
    dup_root = tmp_path / 'dup_batch_runs'
    for site, seed in (('site_A', 0), ('site_B', 1)):
        xl = tmp_path / f'{site}.xlsx'
        synthetic_qpcr.make(str(xl), seed=seed)
        qpcr_quant.run(QPCR_CFG, export=str(xl), outdir=str(dup_root / site / 'plate_out'), make_plots=False)

    batch_out = tmp_path / 'batch_out'
    b_sum, _ = batch_qc_summary.run(
        [str(dup_root / 'site_A' / 'plate_out'), str(dup_root / 'site_B' / 'plate_out')],
        outdir=str(batch_out),
    )
    assert {r['run_label'] for r in b_sum['runs']} == {'plate_out#1', 'plate_out#2'}
    manifest_p = batch_out / 'repro_manifest.json'
    assert manifest_p.exists()

    v_no_paths = repro_manifest.verify_manifest_file(str(manifest_p))
    v_full = repro_manifest.main([
        '--verify',
        str(manifest_p),
        str(dup_root / 'site_A' / 'plate_out'),
        str(dup_root / 'site_B' / 'plate_out'),
    ])
    assert v_no_paths['manifestDigest'] == v_full['manifestDigest']

    # Tampering with batch_qc.csv OR a child run artifact MUST raise MANIFEST_DRIFT
    orig_csv = (batch_out / 'batch_qc.csv').read_bytes()
    (batch_out / 'batch_qc.csv').write_bytes(orig_csv + b'\n')
    assert_skill_error('MANIFEST_DRIFT', repro_manifest.verify_manifest_file, str(manifest_p))
    (batch_out / 'batch_qc.csv').write_bytes(orig_csv)

    child_std = dup_root / 'site_A' / 'plate_out' / 'standards.csv'
    orig_std = child_std.read_bytes()
    child_std.write_bytes(orig_std + b'\n')
    assert_skill_error(
        'MANIFEST_DRIFT',
        repro_manifest.verify_manifest_file,
        str(manifest_p),
        paths=[str(dup_root / 'site_A' / 'plate_out'), str(dup_root / 'site_B' / 'plate_out')],
    )
    child_std.write_bytes(orig_std)

    # 2. R3a: tampered on-disk input file with same basename as recorded run input raises INPUT_TAMPERED
    tampered_xl = tmp_path / 'site_A.xlsx'
    orig_xl = tampered_xl.read_bytes()
    tampered_xl.write_bytes(orig_xl + b'tamper')
    assert_skill_error(
        'INPUT_TAMPERED',
        repro_manifest.build_manifest,
        [str(dup_root / 'site_A' / 'plate_out')],
        inputs=[str(tampered_xl)],
    )

    # 3. R3b: _probe_raw_image_calibration never leaks gel_A.tif YAML scale onto gel_B.tif, and catches conflicts
    raw_dir = tmp_path / 'raw_probe'
    raw_dir.mkdir()
    gel_b = raw_dir / 'gel_B.tif'
    Image.fromarray(synthetic_gel.render()).save(gel_b)
    yaml_for_a = raw_dir / 'cfg_a.yaml'
    yaml_for_a.write_text('image: gel_A.tif\num_per_px: 10.0\n', encoding='utf-8')

    m_unrelated = repro_manifest.build_manifest([], inputs=[str(gel_b), str(yaml_for_a)])
    assert len(m_unrelated['calibration']['records']) == 1
    rec_b = m_unrelated['calibration']['records'][0]
    assert rec_b['target'] == 'gel_B.tif'
    assert rec_b['status'] == 'refused' and rec_b['umPerPx'] is None and rec_b['isCalibrated'] is False

    yaml_conflict = raw_dir / 'cfg_conflict.yaml'
    yaml_conflict.write_text('image: gel_A.tif\num_per_px: 10.0\npx_per_um: 0.5\n', encoding='utf-8')
    assert_skill_error('CALIBRATION_CONFLICT', repro_manifest.build_manifest, [], inputs=[str(gel_b), str(yaml_conflict)])

    scn_100 = raw_dir / 'gel_A.scn'
    _write_scn(scn_100, mm_w=56.0, mm_h=42.0, known=True)
    yaml_scn_mismatch = raw_dir / 'cfg_scn.yaml'
    yaml_scn_mismatch.write_text('image: gel_A.scn\num_per_px: 25.0\n', encoding='utf-8')
    assert_skill_error('CALIBRATION_REFUSED', repro_manifest.build_manifest, [], inputs=[str(scn_100), str(yaml_scn_mismatch)])

    # 4. R3c & P2-2: contradictory runs[] calibration & bad package names fail BOTH Python validator and JSON Schema
    valid_doc = json.loads(manifest_p.read_text(encoding='utf-8'))
    jsonschema.Draft202012Validator(REPRO_SCHEMA).validate(valid_doc)

    bad_run_cal = copy.deepcopy(valid_doc)
    bad_run_cal['runs'][0]['calibrationStatus'] = 'refused'
    bad_run_cal['runs'][0]['calibrationClassification'] = 'measured'
    bad_run_cal['runs'][0]['umPerPx'] = 1.5
    bad_run_cal['manifestDigest'] = repro_manifest.compute_manifest_digest(bad_run_cal)
    with pytest.raises(ValueError, match='repro_manifest.v1 validation failed'):
        repro_manifest.validate_repro_manifest(bad_run_cal)
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.Draft202012Validator(REPRO_SCHEMA).validate(bad_run_cal)

    bad_pkg = copy.deepcopy(valid_doc)
    bad_pkg['environment']['packages']['bad pkg/name'] = '1.0.0'
    bad_pkg['manifestDigest'] = repro_manifest.compute_manifest_digest(bad_pkg)
    with pytest.raises(ValueError, match='repro_manifest.v1 validation failed'):
        repro_manifest.validate_repro_manifest(bad_pkg)
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.Draft202012Validator(REPRO_SCHEMA).validate(bad_pkg)


# ------------------------------------------------------------------ P0-3: osi_run.safe_csv_cell
def test_p0_3_csv_formula_injection_unicode_whitespace_newlines_and_pipes(tmp_path):
    hostile_cells = [
        '\n=1+1',
        '\v=1+1',
        '\f=1+1',
        '\u00a0=1+1',
        '\u2003+cmd',
        '|1+1',
        '  |calc',
        '\t@SUM(A1)',
        '\r=HYPERLINK("http://evil")',
        '\n-1.5',
    ]
    for cell in hostile_cells:
        escaped = osi_run.safe_csv_cell(cell)
        assert isinstance(escaped, str) and escaped.startswith("'"), f'failed to escape {cell!r} -> {escaped!r}'

    assert osi_run.safe_csv_cell('-1.23') == '-1.23'
    assert osi_run.safe_csv_cell('-4.5e-6') == '-4.5e-6'
    assert osi_run.safe_csv_cell('Sample_A') == 'Sample_A'

    csv_p = tmp_path / 'safe.csv'
    osi_run.write_safe_csv(str(csv_p), [{'sample': c, 'val': -2.5} for c in hostile_cells], fieldnames=['sample', 'val'])
    loaded = list(csv.DictReader(open(csv_p, encoding='utf-8', newline='')))
    assert all(r['sample'].startswith("'") and r['val'] == '-2.5' for r in loaded)


# ------------------------------------------------------------------ P0-4: cq_qc.py & library_quant.py
def test_p0_4_cq_qc_and_library_quant_empty_ntc_well_validation_and_melt_tm_dimers(tmp_path):
    exp_dir = tmp_path / 'cfx_export'
    synthetic_cfx.write(str(exp_dir))

    # 1. R5: Empty ntc: [] MUST NOT fabricate no_template_control in controls.present or ntc_without_cq: pass!
    cfg_empty_ntc = {
        'export_dir': 'cfx_export',
        'outdir': 'out_empty_ntc',
        'groups': ['1x'],
        'ntc': [],
        'samples': {'LibA': {'1x': ['A1', 'B1', 'C1']}},
    }
    cfg_p = tmp_path / 'empty_ntc.yaml'
    cfg_p.write_text(yaml.safe_dump(cfg_empty_ntc), encoding='utf-8')
    cq_qc.run(str(cfg_p), plots=False)
    s_ntc, env_ntc = load(tmp_path / 'out_empty_ntc')
    assert 'no_template_control' not in s_ntc['controls']['present']
    assert 'no_template_control' in s_ntc['controls']['missing']
    ntc_checks = [c['status'] for c in s_ntc['qcChecks'] if c['id'] == 'ntc_without_cq']
    assert ntc_checks == ['missing_evidence']
    assert env_ntc['qc']['auto'] != 'pass'

    # Empty sample well list [] and invalid well ID 'Z99' fail closed
    bad_empty_samp = tmp_path / 'empty_samp.yaml'
    bad_empty_samp.write_text(
        yaml.safe_dump({'export_dir': 'cfx_export', 'groups': ['1x'], 'samples': {'LibA': {'1x': []}}}),
        encoding='utf-8',
    )
    assert_skill_error('INVALID_ARGUMENT', cq_qc.run, str(bad_empty_samp), plots=False)

    bad_well_cfg = tmp_path / 'bad_well.yaml'
    bad_well_cfg.write_text(
        yaml.safe_dump({'export_dir': 'cfx_export', 'groups': ['1x'], 'samples': {'LibA': {'1x': ['Z99']}}}),
        encoding='utf-8',
    )
    assert_skill_error('INVALID_ARGUMENT', cq_qc.run, str(bad_well_cfg), plots=False)

    # 2. Single-peak primer dimer (72.0 C in A01) vs product (85.2 C) replicate spread MUST flag single_melt_peak in cq_qc
    melt_csv = exp_dir / 'run -  Melt Curve Peak Results.csv'
    cq_rows = list(csv.DictReader(open(exp_dir / 'run -  Quantification Cq Results.csv', encoding='utf-8')))
    with open(melt_csv, 'w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['Well', 'Melt Temperature'])
        w.writeheader()
        for r in cq_rows:
            well = r['Well'].strip()
            if well == 'G12':
                continue
            w.writerow({'Well': well, 'Melt Temperature': '72.0' if well == 'A01' else '85.2'})

    cfg_dimer = {
        'export_dir': 'cfx_export',
        'outdir': 'out_dimer_cq',
        'groups': ['1x'],
        'ntc': ['G12'],
        'samples': {'LibA': {'1x': ['A1', 'B1', 'C1']}},
    }
    cfg_dimer_p = tmp_path / 'dimer_cq.yaml'
    cfg_dimer_p.write_text(yaml.safe_dump(cfg_dimer), encoding='utf-8')
    cq_qc.run(str(cfg_dimer_p), plots=False)
    s_dim, _ = load(tmp_path / 'out_dimer_cq')
    melt_statuses = [c['status'] for c in s_dim['qcChecks'] if c['id'] == 'single_melt_peak']
    assert melt_statuses == ['flagged']

    # 3. library_quant ALSO flags single-peak primer dimer (72.0 C in well A1) against standard-curve median Tm (~85.2 C)
    out_lq = tmp_path / 'out_lq_dimer'
    library_quant.run(LIB_CFG, export_dir=str(exp_dir), outdir=str(out_lq), plots=False)
    s_lq, env_lq = load(out_lq)
    lq_melt = [c['status'] for c in s_lq['qcChecks'] if c['id'] == 'single_melt_peak']
    assert 'flagged' in lq_melt
    assert env_lq['qc']['auto'] == 'flagged'


# ------------------------------------------------------------------ P0-5 & P2-4: image_recount.py
def test_p0_5_and_p2_4_image_recount_16bit_contrast_bleed_traversal_radon_ellipses_and_pagination(tmp_path):
    # 1. Path traversal on channel / bleed_channel MUST fail closed
    base_dir = tmp_path / 'img_base'
    _write_recount_fixture(base_dir)
    assert_skill_error('INVALID_ARGUMENT', image_recount.run, [str(base_dir)], outdir=str(tmp_path / 'tr1'), channel='../evil', make_plot=False)
    assert_skill_error('INVALID_ARGUMENT', image_recount.run, [str(base_dir)], outdir=str(tmp_path / 'tr2'), bleed_channel='a/b', make_plot=False)

    # 2. --bleed-mode linear MUST fail closed with NOT_FOUND when bleed channel TIFF is absent
    no_gfp_dir = tmp_path / 'no_gfp'
    _write_recount_fixture(no_gfp_dir, reads_spec=[('3011', 'NoGfp_rep1', False, 0.25)])
    assert_skill_error(
        'NOT_FOUND',
        image_recount.run,
        [str(no_gfp_dir)],
        outdir=str(tmp_path / 'lin_missing'),
        bleed_mode='linear',
        make_plot=False,
    )

    # 3. R7g & R7h: 16-bit completely dark frame (25/65535) is flagged, while low-bg bright sCMOS frame (bg=50, cell=50000) passes!
    dark16_dir = tmp_path / 'dark16'
    _write_recount_fixture(
        dark16_dir,
        reads_spec=[('3021', 'Dark16_rep1', False, 0.0)],
        dtype=np.uint16,
        cfp_bg=25.0,
        cfp_pos_signal=0.0,
    )
    image_recount.run([str(dark16_dir)], outdir=str(tmp_path / 'out_dark16'), bleed_mode='none', make_plot=False)
    s_dark, _ = load(tmp_path / 'out_dark16', summary='recount_summary.json')
    dark_sig = [c['status'] for c in s_dark['qcChecks'] if c['id'] == 'channel_image_signal']
    assert dark_sig == ['flagged']

    bright16_dir = tmp_path / 'bright16'
    _write_recount_fixture(
        bright16_dir,
        reads_spec=[('3022', 'Bright16_rep1', False, 0.30)],
        dtype=np.uint16,
        cfp_bg=50.0,
        cfp_pos_signal=50000.0,
    )
    image_recount.run([str(bright16_dir)], outdir=str(tmp_path / 'out_bright16'), bleed_mode='none', make_plot=False)
    s_bright, _ = load(tmp_path / 'out_bright16', summary='recount_summary.json')
    bright_sig = [c['status'] for c in s_bright['qcChecks'] if c['id'] == 'channel_image_signal']
    assert bright_sig == ['pass']
    # P2-4: aggregation and csv_matches_cloud_json QC checks must also be recorded!
    qc_names = {c['id'] for c in s_bright['qcChecks']}
    assert {'aggregation', 'csv_matches_cloud_json', 'channel_image_signal'} <= qc_names

    # 4. Mixed gating methods within a replicate group -> method='mixed(...)', claimType='estimate', consistent_gating_method='flagged'
    mixed_dir = tmp_path / 'mixed_bleed'
    _write_recount_fixture(
        mixed_dir,
        reads_spec=[
            ('3031', 'MixGrp_rep1', True, 0.30),
            ('3032', 'MixGrp_rep2', False, 0.30),
        ],
    )
    _, groups_mixed, _ = image_recount.run([str(mixed_dir)], outdir=str(tmp_path / 'out_mixed'), bleed_mode='auto', make_plot=False)
    assert any(g['method'].startswith('mixed(') for g in groups_mixed)
    s_mix, _ = load(tmp_path / 'out_mixed', summary='recount_summary.json')
    assert any(c['id'] == 'consistent_gating_method' and c['status'] == 'flagged' for c in s_mix['qcChecks'])
    assert any(m['claimType'] == 'estimate' for m in s_mix['metrics'])

    # 5. P2-4: fit_bleed_radon includes 0.0 (unbiased on zero-bleed data)
    rng = np.random.default_rng(42)
    bld_zero = rng.uniform(10.0, 200.0, size=120)
    pri_zero = rng.normal(0.0, 1.2, size=120)
    beta_n = image_recount.fit_bleed_radon(bld_zero, pri_zero)[0]
    assert beta_n < 0.05

    # 6. P2-4: huge/invalid RadiusMajor rejected cleanly; OOB ellipse excluded from n_objects; >16 reads plotted cleanly
    oob_dir = tmp_path / 'oob_and_huge'
    _write_recount_fixture(oob_dir, reads_spec=[('3041', 'Oob_rep1', False, 0.25)])
    cloud_f = sorted(oob_dir.rglob('*_Cloud.json'))[0]
    cloud_doc = json.loads(cloud_f.read_text(encoding='utf-8'))
    bf_cells = cloud_doc['CellTypeResults'][0]['Cells']
    orig_n = len(bf_cells)
    oob_cell = copy.deepcopy(bf_cells[0])
    oob_cell['PosX'] = -50.0
    oob_cell['PosY'] = -50.0
    bf_cells.append(oob_cell)
    cloud_f.write_text(json.dumps(cloud_doc), encoding='utf-8')
    reads_oob, _, _ = image_recount.run([str(oob_dir)], outdir=str(tmp_path / 'out_oob'), bleed_mode='none', make_plot=False)
    assert reads_oob[0]['n_out_of_bounds'] == 1 and reads_oob[0]['n_objects'] == orig_n

    # Huge RadiusMajor fails closed with INVALID_ARGUMENT (no OOM)
    bf_cells[0]['RadiusMajor'] = 1.0e8
    cloud_f.write_text(json.dumps(cloud_doc), encoding='utf-8')
    assert_skill_error('INVALID_ARGUMENT', image_recount.run, [str(oob_dir)], outdir=str(tmp_path / 'out_huge'), make_plot=False)

    # >16 reads (18 reads) with make_plot=True under LABSTYLE_STRICT=1 succeeds without crashing
    many_dir = tmp_path / 'many_18_reads'
    _write_recount_fixture(
        many_dir,
        reads_spec=[(str(4000 + i), f'Many_rep{i + 1}', False, 0.25) for i in range(18)],
    )
    out_many = tmp_path / 'out_18_reads'
    reads_many, _, _ = image_recount.run([str(many_dir)], outdir=str(out_many), bleed_mode='none', make_plot=True)
    assert len(reads_many) == 18
    assert (out_many / 'run.osi.json').exists() and (out_many / 'recount_diagnostics.png').exists()


# ------------------------------------------------------------------ P1-1: qpcr_quant.py
def test_p1_1_qpcr_quant_control_details_nonneg_per_bead_early_ntc_and_3_dilutions(tmp_path):
    xl = tmp_path / 'qpcr.xlsx'
    synthetic_qpcr.make(str(xl))

    # 1. R6b: summary.json preserves per-control details in control_details while keeping OSI controls
    out1 = tmp_path / 'q_base'
    qpcr_quant.run(QPCR_CFG, export=str(xl), outdir=str(out1), make_plots=False)
    saved_summary = json.loads((out1 / 'summary.json').read_text(encoding='utf-8'))
    assert set(saved_summary['controls'].keys()) == {'present', 'missing'}
    assert 'NTC' in saved_summary['control_details']
    assert 'n' in saved_summary['control_details']['NTC'] and 'min_ct' in saved_summary['control_details']['NTC']
    sb_df = pd.read_csv(out1 / 'single_bead_0.2_per_well.csv')
    assert (sb_df['copies_minus_bg'] >= 0.0).all()
    assert (sb_df.dropna(subset=['per_bead'])['per_bead'] >= 0.0).all()

    # 2. Early-Ct non-product amplification in NTC (Ct = 15.0 < lowest_std_ct + 3.0, Tm = 72.0 C) flags control_without_product
    sheets = pd.read_excel(xl, sheet_name=None, header=None)
    res = sheets['Results']
    melt = sheets['Melt Curve Result']
    res.loc[res[1] == 'M9', 2] = 15.0
    melt_extra = pd.DataFrame([[999, 'M9', 72.0]])
    sheets['Melt Curve Result'] = pd.concat([melt, melt_extra], ignore_index=True)
    early_ntc_xl = tmp_path / 'early_ntc.xlsx'
    with pd.ExcelWriter(early_ntc_xl) as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, header=False, index=False)
    out_ntc = tmp_path / 'out_early_ntc'
    qpcr_quant.run(QPCR_CFG, export=str(early_ntc_xl), outdir=str(out_ntc), make_plots=False)
    s_ntc, _ = load(out_ntc)
    ntc_ctrl_chk = [c for c in s_ntc['qcChecks'] if c['id'] == 'control_without_product' and c['sample'] == 'NTC']
    assert ntc_ctrl_chk and ntc_ctrl_chk[0]['status'] == 'flagged'

    # 3. 3-dilution bulk sample (3 distinct folds -> 2 consecutive steps) checks ALL consecutive dilution steps
    cfg3 = yaml.safe_load(open(QPCR_CFG, encoding='utf-8'))
    first_bulk = cfg3['bulk']['samples'][0]
    ref_wells = first_bulk['dilutions'][-1]['wells']
    while len(first_bulk['dilutions']) < 3:
        next_fold = first_bulk['dilutions'][-1]['fold'] * 10
        first_bulk['dilutions'].append({
            'fold': next_fold,
            'wells': list(ref_wells) if isinstance(ref_wells, list) else str(ref_wells),
        })
    cfg3_p = tmp_path / 'q3dil.yaml'
    cfg3_p.write_text(yaml.safe_dump(cfg3), encoding='utf-8')
    out3 = tmp_path / 'out_3dil'
    s3 = qpcr_quant.run(str(cfg3_p), export=str(xl), outdir=str(out3), make_plots=False)
    assert first_bulk['name'] in s3['bulk_dilution_check']
    assert s3['bulk_dilution_check'][first_bulk['name']]['max_abs_gap'] > 0.5
    s3_osi, _ = load(out3)
    dil_chk = [c for c in s3_osi['qcChecks'] if c['id'] == 'bulk_dilution' and c['sample'] == first_bulk['name']]
    assert dil_chk and dil_chk[0]['status'] == 'flagged'


# ------------------------------------------------------------------ P1-2: cell_count_timecourse.py
def test_p1_2_cell_count_timecourse_multirow_excitation_cube2_tz_and_glob_confinement(tmp_path):
    tc_dir = tmp_path / 'tc_study'
    raw_sub = tc_dir / 'raw'
    raw_sub.mkdir(parents=True)

    # Multi-row Countess CSV where row 1 has Cube 2 light intensity=10 and row 2 has Cube 2 light intensity=99,
    # PLUS Cube 2 Cloud.json where IsFluorescent has 1 element and FluorescentIndex=0!
    header = list(synthetic_countess.HEADER) + [
        'Cube 2 name', 'Cube 2 concentration', 'Cube 2 (%)', 'Cube 2 cells counted',
        'Cube 2 light intensity', 'Focus value',
    ]
    csv_path = raw_sub / 'multi.csv'
    with open(csv_path, 'w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerow([
            'C001', 1, 'ArmA_t0', '2026-04-01T10:00:00', 'Trypan blue', 'FL', 'True', 'False',
            1000000.0, 200, 950000.0, 190, 50000.0, 10, 95.0, 14.5, 12.0,
            '', '', '', '', 4.0,
            'RFP', 500000.0, 50.0, 100, '10', '100',
        ])
        w.writerow([
            'C002', 1, 'ArmA_t4', '2026-04-01T14:00:00', 'Trypan blue', 'FL', 'True', 'False',
            1200000.0, 200, 1140000.0, 190, 60000.0, 10, 95.0, 14.5, 12.0,
            '', '', '', '', 5.0,
            'RFP', 600000.0, 50.0, 100, '99', '200',
        ])

    # Single-element IsFluorescent Cloud.json for Cube 2 (FluorescentIndex = 0)
    cells = [
        {
            'Size': 14.5,
            'IsFluorescent': [i < 100],
            'FluorescentBrightness': [150.0 if i < 100 else 20.0],
            'IsValid': True,
            'ClumpIndex': None,
        }
        for i in range(200)
    ]
    cloud_doc = {
        'CellTypeResults': [
            {'CellType': 'Brightfield', 'Cube': None, 'Cells': cells, 'NormalizedLightIntensity': 72.0},
            {'CellType': 'Epi2', 'Cube': {'Name': 'RFP'}, 'FluorescentIndex': 0, 'Cells': [], 'NormalizedLightIntensity': 90.0},
        ]
    }
    (raw_sub / 'multi_Cloud.json').write_text(json.dumps(cloud_doc), encoding='utf-8')

    tc_cfg = {
        'title': 'Cube2 TZ Multirow',
        'channel': 'RFP',
        'start_time': '2026-04-01T10:00:00Z',  # R7d: TZ-aware ISO string against naive Countess timestamps!
        'input_globs': ['raw'],
        'arm_regex': r'(?P<arm>ArmA)',
        'arm_labels': {'ArmA': 'Arm A'},
        'outdir': 'tc_out',
    }
    tc_cfg_p = tc_dir / 'tc.json'
    tc_cfg_p.write_text(json.dumps(tc_cfg), encoding='utf-8')
    rows_tc, warnings_tc = cell_count_timecourse.run(str(tc_cfg_p), plots=False)

    # R7e & R7f: Both excitations ('10' and '99') and focuses ('100' and '200') preserved -> same_excitation flagged!
    assert [r['excitation'] for r in rows_tc] == ['10', '99']
    assert [r['focus'] for r in rows_tc] == ['100', '200']
    assert math.isclose(rows_tc[0]['hours_post_start'], 0.0, abs_tol=1e-6)
    assert math.isclose(rows_tc[1]['hours_post_start'], 4.0, abs_tol=1e-6)
    s_tc, _ = load(tc_dir / 'tc_out', summary='provenance.json')
    exc_chk = [c['status'] for c in s_tc['qcChecks'] if c['id'] == 'same_excitation']
    assert exc_chk == ['flagged']

    # Traversal input_globs and outdir MUST fail closed
    for bad_patch in ({'input_globs': ['../escape/*.csv']}, {'input_globs': ['/etc/*.csv']}, {'outdir': '../escape'}):
        bad_cfg = {**tc_cfg, **bad_patch}
        bp = tc_dir / 'bad_glob.json'
        bp.write_text(json.dumps(bad_cfg), encoding='utf-8')
        assert_skill_error('INVALID_ARGUMENT', cell_count_timecourse.run, str(bp), plots=False)


# ------------------------------------------------------------------ P1-3: cell_count.py & bracket globs
def test_p1_3_cell_count_seeding_refusal_parity_bracket_globs_cube2_and_neg_conc(tmp_path):
    # 1. R7a & R7i: bracketed folder paths [2026] work across cell_count, image_recount, and library_quant
    cc_br = tmp_path / 'cc_[2026]'
    synthetic_countess.write(str(cc_br))
    recs_cc, _, _ = cell_count.run([str(cc_br)], outdir=str(tmp_path / 'cc_br_out'), plots=False)
    assert len(recs_cc) == 3

    im_br = tmp_path / 'im_[2026]'
    _write_recount_fixture(im_br)
    reads_im, _, _ = image_recount.run([str(im_br)], outdir=str(tmp_path / 'im_br_out'), make_plot=False)
    assert len(reads_im) == 2

    lq_br = tmp_path / 'lq_[run1]'
    synthetic_cfx.write(str(lq_br))
    _, libs_lq, _ = library_quant.run(LIB_CFG, export_dir=str(lq_br), outdir=str(tmp_path / 'lq_br_out'), plots=False)
    assert len(libs_lq) > 0

    # 2. R7b: Mixed <1e5 and >1e7 replicate reads refuse seeding_volume in BOTH groups.csv/summary.json AND run.osi.json!
    mix_dir = tmp_path / 'mixed_range'
    synthetic_countess.write(str(mix_dir))
    rep_csvs = sorted(mix_dir.rglob('cellsA_rep*.csv'))
    assert len(rep_csvs) == 2
    for csv_f, tot_c, live_c in ((rep_csvs[0], '50000', '45000'), (rep_csvs[1], '20000000', '18000000')):
        c_rows = list(csv.DictReader(open(csv_f, encoding='utf-8-sig')))
        c_rows[0]['Total concentration'] = tot_c
        c_rows[0]['Live concentration'] = live_c
        with open(csv_f, 'w', encoding='utf-8', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(c_rows[0].keys()))
            w.writeheader()
            w.writerows(c_rows)

    out_mix = tmp_path / 'out_mix_seed'
    _, groups_mix, _ = cell_count.run([str(mix_dir)], outdir=str(out_mix), seed_cells=1e6, plots=False)
    grp_a = [g for g in groups_mix if g['group'] == 'cellsA'][0]
    assert grp_a['ul_for_seed'] is None and grp_a['ul_for_seed_status'] == 'refused'
    grp_csv_row = [r for r in csv.DictReader(open(out_mix / 'groups.csv', encoding='utf-8')) if r['group'] == 'cellsA'][0]
    assert grp_csv_row['ul_for_seed'] == '' and grp_csv_row['ul_for_seed_status'] == 'refused'
    s_mix, _ = load(out_mix)
    seed_m = [m for m in s_mix['metrics'] if m['metric'] == 'seeding_volume' and m['sample'] == 'group cellsA']
    assert len(seed_m) == 1 and seed_m[0]['status'] == 'refused' and seed_m[0]['value'] is None

    # 3. Negative concentration in Countess CSV / limits() is REFUSED (never turned into (1e5, '<=')!)
    lim_v, lim_op = cell_count.limits({'total_per_ml': -5e5, 'live_per_ml': -4e5, 'aggregation_pct': 5.0}, 'total_per_ml')
    assert math.isnan(lim_v) and lim_op == ''
    neg_rows = list(csv.DictReader(open(rep_csvs[0], encoding='utf-8-sig')))
    neg_rows[0]['Total concentration'] = '-500000'
    neg_rows[0]['Live concentration'] = '-400000'
    neg_dir = tmp_path / 'neg_conc'
    neg_dir.mkdir()
    with open(neg_dir / 'neg.csv', 'w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(neg_rows[0].keys()))
        w.writeheader()
        w.writerows(neg_rows)
    out_neg = tmp_path / 'neg_out'
    cell_count.run([str(neg_dir)], outdir=str(out_neg), seed_cells=1e6, plots=False)
    s_neg, _ = load(out_neg)
    tot_neg_m = [m for m in s_neg['metrics'] if m['metric'] == 'total_concentration'][0]
    seed_neg_m = [m for m in s_neg['metrics'] if m['metric'] == 'seeding_volume'][0]
    assert tot_neg_m['status'] == 'refused' and tot_neg_m['value'] is None
    assert seed_neg_m['status'] == 'refused' and seed_neg_m['value'] is None


# ------------------------------------------------------------------ P1-4: gel_quant.py
def test_p1_4_gel_quant_inverted_standards_clipped_and_dim_pmol_and_config_fit_guards(tmp_path):
    base_img = synthetic_gel.render()
    img_p = tmp_path / 'gel.tif'
    Image.fromarray(base_img).save(img_p)

    # 1. R8e: Inverted standard curve (high pmol assigned to dim lane, low pmol to bright unclipped lane) -> flagged!
    inv_cfg = yaml.safe_load(open(GEL_CFG, encoding='utf-8'))
    inv_cfg['saturation'] = 65535
    for L in inv_cfg['lanes']:
        if L['name'] == 'Std-low':
            L['standard_pmol'] = 0.50
        elif L['name'] == 'Std-high':
            L['standard_pmol'] = 0.01
    inv_p = tmp_path / 'inv.yaml'
    inv_p.write_text(yaml.safe_dump(inv_cfg), encoding='utf-8')
    _, inv_sum = gel_quant.run(str(inv_p), image=str(img_p), outdir=str(tmp_path / 'inv_out'), plots=False)
    assert inv_sum['standards']['slope_valid'] is False
    assert inv_sum['standards'].get('area_per_pmol') is None
    s_inv, env_inv = load(tmp_path / 'inv_out')
    std_chk = [c['status'] for c in s_inv['qcChecks'] if c['id'] == 'standards_unclipped']
    assert std_chk == ['flagged'] and env_inv['qc']['auto'] == 'flagged'

    # 2. R8f: Positive 2-point standard curve with positive intercept ->
    #    - clipped sample band gets pmol_bound == '>=' & pmol_status == 'bound'
    #    - zero/dim band (area < intercept, e.g. FL in A-step1) gets pmol == '' (refused, NEVER negative!)
    pos_cfg = yaml.safe_load(open(GEL_CFG, encoding='utf-8'))
    pos_cfg['saturation'] = 1800  # clips B-final FL (~2200) while both modified standards stay < 1800
    mod_img = base_img.copy().astype(float)
    mod_img[:, 395:425] = 65.0 + (mod_img[:, 395:425] - 65.0) * 0.25  # unclip Std-high (~1100 peak)
    mod_img[:, 345:375] += 220.0 * np.exp(-0.5 * ((np.arange(base_img.shape[0])[:, None] - 125.0) / 2.8) ** 2)
    mod_p = tmp_path / 'mod_gel.tif'
    Image.fromarray(np.clip(mod_img, 0, 4095).astype(np.uint16)).save(mod_p)
    pos_p = tmp_path / 'pos.yaml'
    pos_p.write_text(yaml.safe_dump(pos_cfg), encoding='utf-8')
    _, pos_sum = gel_quant.run(str(pos_p), image=str(mod_p), outdir=str(tmp_path / 'pos_out'), plots=False)
    assert pos_sum['standards']['usable'] == 2 and pos_sum['standards']['area_per_pmol'] > 0

    bf_rows = list(csv.DictReader(open(tmp_path / 'pos_out' / 'band_fits.csv', encoding='utf-8')))
    for r in bf_rows:
        if r['pmol'] != '':
            assert float(r['pmol']) >= 0.0, r
        else:
            assert r['pmol_status'] == 'refused'
    clipped_pmol_rows = [r for r in bf_rows if int(r['clip']) > 0 and r['pmol'] != '']
    assert clipped_pmol_rows and all(r['pmol_bound'] == '>=' and r['pmol_status'] == 'bound' for r in clipped_pmol_rows)
    if pos_sum['standards']['intercept'] > 50:
        step1_fl = [r for r in bf_rows if r['lane'] == 'A-step1' and r['band'] == 'FL'][0]
        assert step1_fl['pmol'] == '' and step1_fl['pmol_status'] == 'refused'

    # 3. Config & fit validation guards
    bad_sigma = copy.deepcopy(pos_cfg)
    bad_sigma['fit'] = {'sigma_min': 4.5, 'sigma_max': 2.0, 'sigma_init': 2.5}
    bs_p = tmp_path / 'bad_sigma.yaml'
    bs_p.write_text(yaml.safe_dump(bad_sigma), encoding='utf-8')
    assert_skill_error('INVALID_ARGUMENT', gel_quant.run, str(bs_p), image=str(img_p), outdir=str(tmp_path / 'bso'), plots=False)

    bad_ref = copy.deepcopy(pos_cfg)
    bad_ref['metrics'][0]['numerator'] = ['NONEXISTENT_BAND']
    br_p = tmp_path / 'bad_ref.yaml'
    br_p.write_text(yaml.safe_dump(bad_ref), encoding='utf-8')
    assert_skill_error('INVALID_ARGUMENT', gel_quant.run, str(br_p), image=str(img_p), outdir=str(tmp_path / 'bro'), plots=False)


# ------------------------------------------------------------------ P1-5: batch_qc_summary.py
def test_p1_5_batch_qc_uniformly_degraded_curves_and_corrupt_optional_sibling_isolation(tmp_path):
    # 1. R8b: Two runs BOTH uniformly degraded (R2 < 0.90, efficiency ~ 55%, spread == 0) MUST flag drift_findings!
    deg_root = tmp_path / 'uniform_degraded'
    deg_root.mkdir()
    base_xl = tmp_path / 'deg_src.xlsx'
    synthetic_qpcr.make(str(base_xl), seed=0)
    sheets = pd.read_excel(base_xl, sheet_name=None, header=None)
    res = sheets['Results']
    # Stretch & jitter standard Cts (columns 7, 8, 9) identically so slope ~ -5.1, efficiency ~ 56%, R2 ~ 0.85 in BOTH runs
    hdr_idx = res.index[res[0].astype(str).str.strip() == 'Well'][0]
    for idx in range(hdr_idx + 1, len(res)):
        w = str(res.iloc[idx, 1]).strip()
        if w[1:] in ('7', '8', '9'):
            ct_v = pd.to_numeric(res.iloc[idx, 2], errors='coerce')
            if pd.notna(ct_v):
                jitter = 2.8 if w[0] in ('A', 'B', 'C') else (-2.2 if w[0] in ('D', 'E', 'F') else 0.0)
                res.iloc[idx, 2] = 10.0 + (float(ct_v) - 10.0) * 1.55 + jitter
    deg_xl = tmp_path / 'deg_mod.xlsx'
    with pd.ExcelWriter(deg_xl) as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, header=False, index=False)

    for idx in (1, 2):
        qpcr_quant.run(QPCR_CFG, export=str(deg_xl), outdir=str(deg_root / f'run_{idx}'), make_plots=False)

    b_deg, env_deg = batch_qc_summary.run([str(deg_root)], outdir=str(tmp_path / 'deg_out'))
    assert 'BATCH_STD_EFFICIENCY_OUT_OF_RANGE' in b_deg['drift_finding_codes']
    assert 'BATCH_STD_R2_BELOW_THRESHOLD' in b_deg['drift_finding_codes']
    assert b_deg['batch_qc_status'] == 'flagged'
    assert env_deg['qc']['auto'] == 'flagged'

    # 2. R8c: Corrupt optional sibling summary.json MUST NOT mark a valid run.osi.json as schema_valid=False!
    sib_root = tmp_path / 'corrupt_sibling'
    sib_root.mkdir()
    xl_ok = tmp_path / 'ok.xlsx'
    synthetic_qpcr.make(str(xl_ok), seed=0)
    r_ok = sib_root / 'run_valid_osi'
    qpcr_quant.run(QPCR_CFG, export=str(xl_ok), outdir=str(r_ok), make_plots=False)
    (r_ok / 'summary.json').write_text('{corrupt_json_without_closing_brace', encoding='utf-8')

    b_sib, _ = batch_qc_summary.run([str(sib_root)], outdir=str(tmp_path / 'sib_out'))
    assert b_sib['n_schema_valid'] == 1 and b_sib['n_schema_invalid'] == 0
    assert b_sib['runs'][0]['schema_valid'] is True
    assert 'BATCH_SIBLING_SUMMARY_CORRUPT' in b_sib['drift_finding_codes']
    assert b_sib['batch_qc_status'] == 'flagged'


# ------------------------------------------------------------------ P1-6: osi_run.py & labstyle.py
def test_p1_6_osi_run_fifo_nofollow_labstyle_grandparent_symlink_yaml_bomb_and_design_cycles(tmp_path):
    # 1. Pre-existing FIFO at outdir/run.osi.json fails closed immediately without blocking!
    fifo_out = tmp_path / 'fifo_out'
    fifo_out.mkdir()
    os.mkfifo(fifo_out / 'run.osi.json')
    assert_skill_error('INVALID_ARGUMENT', osi_run.Run, 'gel_quant', str(fifo_out))

    # 2. R8d: labstyle._atomic_write_file refuses writing through a symlinked grandparent directory
    real_gp = tmp_path / 'real_gp'
    (real_gp / 'child').mkdir(parents=True)
    sym_gp = tmp_path / 'sym_gp'
    sym_gp.symlink_to(real_gp)
    with pytest.raises(ValueError, match='refusing to write figure output through symlink'):
        labstyle._atomic_write_file(str(sym_gp / 'child' / 'escaped.txt'), lambda p: open(p, 'w').write('x'))
    assert not (real_gp / 'child' / 'escaped.txt').exists()

    # 3. YAML billion-laughs / anchored alias bombs (5-level 10^5, 9-level 10^9, recursive cycle, merge key, and >50k literal nodes) all fail closed!
    billion_5 = '\n'.join([
        "a: &a ['x', 'x', 'x', 'x', 'x', 'x', 'x', 'x', 'x', 'x']",
        'b: &b [*a, *a, *a, *a, *a, *a, *a, *a, *a, *a]',
        'c: &c [*b, *b, *b, *b, *b, *b, *b, *b, *b, *b]',
        'd: &d [*c, *c, *c, *c, *c, *c, *c, *c, *c, *c]',
        'e: &e [*d, *d, *d, *d, *d, *d, *d, *d, *d, *d]',
    ])
    assert_skill_error('INVALID_ARGUMENT', osi_run.parse_strict_yaml, billion_5, 'billion5.yaml')

    billion_9 = '\n'.join([
        billion_5,
        'f: &f [*e, *e, *e, *e, *e, *e, *e, *e, *e, *e]',
        'g: &g [*f, *f, *f, *f, *f, *f, *f, *f, *f, *f]',
        'h: &h [*g, *g, *g, *g, *g, *g, *g, *g, *g, *g]',
        'i: &i [*h, *h, *h, *h, *h, *h, *h, *h, *h, *h]',
    ])
    assert_skill_error('INVALID_ARGUMENT', osi_run.parse_strict_yaml, billion_9, 'billion9.yaml')

    # Recursive self-referential anchor & merge key also fail closed
    assert_skill_error('INVALID_ARGUMENT', osi_run.parse_strict_yaml, 'a: &a [*a]\n', 'cycle.yaml')
    assert_skill_error('INVALID_ARGUMENT', osi_run.parse_strict_yaml, 'base: &base {k: 1}\nchild: {<<: *base}\n', 'merge.yaml')

    # Literal unanchored >50,000-node YAML also fails closed on node budget
    huge_literal = 'items: [' + ','.join('1' for _ in range(osi_run.MAX_YAML_NODES + 5)) + ']\n'
    assert_skill_error('INVALID_ARGUMENT', osi_run.parse_strict_yaml, huge_literal, 'huge.yaml')

    # 4. R6a: check_design rejects 2-node technicalRepOf cycle, excluded technicalRepOf target, and uncrossed 'crossed'
    cycle_design = {
        'source': 'user_confirmed',
        'experimentalUnit': 'mouse',
        'unitVsCondition': 'nested',
        'samples': [
            {'sampleId': 'S1', 'unitId': 'M1', 'condition': 'Ctrl', 'role': 'test', 'technicalRepOf': 'S2'},
            {'sampleId': 'S2', 'unitId': 'M1', 'condition': 'Ctrl', 'role': 'test', 'technicalRepOf': 'S1'},
        ],
    }
    msg_cycle = assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, cycle_design)
    assert 'cycle' in msg_cycle

    excl_target_design = {
        'source': 'user_confirmed',
        'experimentalUnit': 'mouse',
        'unitVsCondition': 'nested',
        'samples': [
            {'sampleId': 'S1', 'unitId': 'M1', 'condition': 'Ctrl', 'role': 'excluded', 'excluded': True, 'exclusionReason': 'spilled'},
            {'sampleId': 'S2', 'unitId': 'M1', 'condition': 'Ctrl', 'role': 'test', 'technicalRepOf': 'S1'},
        ],
    }
    msg_excl = assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, excl_target_design)
    assert 'excluded' in msg_excl

    uncrossed_design = {
        'source': 'user_confirmed',
        'experimentalUnit': 'donor',
        'unitVsCondition': 'crossed',
        'samples': [
            {'sampleId': 'S1', 'unitId': 'D1', 'condition': 'Ctrl', 'role': 'control_baseline'},
            {'sampleId': 'S2', 'unitId': 'D2', 'condition': 'Treat', 'role': 'test'},
        ],
    }
    msg_uncrossed = assert_skill_error('INVALID_ARGUMENT', osi_run.check_design, uncrossed_design)
    assert 'crossed' in msg_uncrossed

    valid_crossed = {
        'source': 'user_confirmed',
        'experimentalUnit': 'donor',
        'unitVsCondition': 'crossed',
        'samples': [
            {'sampleId': 'S1', 'unitId': 'D1', 'condition': 'Ctrl', 'role': 'control_baseline'},
            {'sampleId': 'S2', 'unitId': 'D1', 'condition': 'Treat', 'role': 'test'},
        ],
    }
    checked = osi_run.check_design(valid_crossed)
    assert checked['unitVsCondition'] == 'crossed' and checked['nUnits'] == 1


# ------------------------------------------------------------------ P1-7 & P2-1: link_skills.sh & cp1252 / CSV guards
def test_p1_7_and_p2_1_link_skills_symlink_invocation_and_cp1252_malformed_trace_guards(tmp_path):
    # 1. R10: Invoking link_skills.sh via a symlinked launcher resolves REPO properly and creates ZERO '*' symlinks!
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    launcher = bin_dir / 'link_skills'
    launcher.symlink_to(os.path.join(ROOT, 'scripts', 'link_skills.sh'))
    target_dir = tmp_path / 'agent_skills'
    proc = subprocess.run([str(launcher), str(target_dir)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    entries = sorted(os.listdir(target_dir))
    assert '*' not in entries
    assert {'cell-count', 'gel-quant', 'library-quant', 'qpcr-quant', 'tapestation-qc'} <= set(entries)

    # Refuses symlinked target directory
    sym_target = tmp_path / 'sym_agent_skills'
    sym_target.symlink_to(target_dir)
    proc_sym = subprocess.run([str(launcher), str(sym_target)], capture_output=True, text=True)
    assert proc_sym.returncode != 0

    # Empty skills/ folder fails closed without planting a literal '*' symlink
    fake_repo = tmp_path / 'fake_repo'
    (fake_repo / 'scripts').mkdir(parents=True)
    (fake_repo / 'skills').mkdir()
    shutil.copy2(os.path.join(ROOT, 'scripts', 'link_skills.sh'), fake_repo / 'scripts' / 'link_skills.sh')
    empty_target = tmp_path / 'empty_target'
    proc_empty = subprocess.run(
        ['bash', str(fake_repo / 'scripts' / 'link_skills.sh'), str(empty_target)],
        capture_output=True,
        text=True,
    )
    assert proc_empty.returncode != 0
    assert not empty_target.exists() or '*' not in os.listdir(empty_target)

    # 2. P2-1: Windows-1252 (µ / °C) decoding in tapestation_qc.read_sheet and cq_qc.melt_peaks + malformed trace guards
    cp1252_sheet = tmp_path / 'cp1252_sheet.csv'
    cp1252_sheet.write_bytes('Well,Sample_Name,Confirmed,Notes\nA1,Sample_10µL,yes,37°C\n'.encode('cp1252'))
    parsed_sh = tapestation_qc.read_sheet(str(cp1252_sheet), required=True)
    assert parsed_sh['A1']['Sample_Name'] == 'Sample_10µL' and parsed_sh['A1']['Notes'] == '37°C'

    cp1252_dir = tmp_path / 'cp1252_cfx'
    cp1252_dir.mkdir()
    (cp1252_dir / 'run_Melt Curve Peak Results.csv').write_bytes(
        'Well,Melt Temperature,Note\nA01,85.2,°C peak\n'.encode('cp1252')
    )
    mp = cq_qc.melt_peaks(str(cp1252_dir))
    assert mp == {'A1': [85.2]}

    empty_melt_dir = tmp_path / 'empty_cfx'
    empty_melt_dir.mkdir()
    (empty_melt_dir / 'Melt Curve Plate View Results_SYBR.csv').write_text('', encoding='utf-8')
    assert cq_qc.melt_peaks(str(empty_melt_dir)) == {}
    (empty_melt_dir / 'Melt Curve Plate View Results_SYBR.csv').write_text(',,1,2\nA\nA,Peak 1,not_a_float,84.0\n', encoding='utf-8')
    assert cq_qc.melt_peaks(str(empty_melt_dir)) == {'A2': [84.0]}

    for bad_trace in ('A1: Sample,B1: Sample\n1.0,abc\n', 'A1: Sample,B1: Sample\n1.0,NaN\n', 'A1: Sample,B1: Sample\n1.0\n'):
        tr_dir = tmp_path / f'tr_{abs(hash(bad_trace))}'
        tr_dir.mkdir()
        (tr_dir / 'run_Electropherogram.csv').write_text(bad_trace, encoding='utf-8')
        assert_skill_error('INVALID_ARGUMENT', tapestation_qc.read_trace, str(tr_dir))
