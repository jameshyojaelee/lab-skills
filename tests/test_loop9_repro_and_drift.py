"""Loop 9 unit & adversarial tests:
1. Deterministic Reproducibility Provenance Manifest (`_shared/repro_manifest.py`, `repro_manifest.v1`,
   O_NOFOLLOW symlink/FIFO/device refusal, atomic 0600 permissions, Python/package/LABSTYLE_STRICT/calibration
   provenance, CLI `repro_manifest` & `--verify` tamper detection).
2. Cross-batch drift & outlier QC flags in `batch_qc_summary` (`DRIFT_STD_EFFICIENCY`, `DRIFT_STD_SLOPE`,
   `DRIFT_STD_R2`, `BATCH_NTC_CONTAMINATION`, `BATCH_NTC_MISSING`, `BATCH_CONTROL_FAILURE`,
   `DRIFT_CALIBRATION_MIXED`, `DRIFT_CALIBRATION_SCALE`, `DRIFT_REPLICATE_CV_SPIKE`).
3. Closed-schema CLI & YAML/JSON config hardening across all `lab-skills` entrypoints (unknown/abbreviated
   CLI flags, unknown/duplicate/non-string YAML keys, duplicate/NaN JSON keys, malformed numeric/regex flags).
"""
import copy
import csv
import glob
import hashlib
import json
import os
import stat
import subprocess
import sys
import time

import jsonschema
import numpy as np
import pandas as pd
import pytest
import yaml
from PIL import Image

os.environ['LABSTYLE_STRICT'] = '1'
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import lab_skills
from lab_skills import (
    batch_qc_summary,
    cell_count,
    cell_count_timecourse,
    cq_qc,
    gel_quant,
    image_recount,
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
from osi_check import SCHEMA as ENVELOPE_SCHEMA

REPRO_SCHEMA_PATH = os.path.join(ROOT, 'tests', 'schemas', 'repro_manifest.v1.schema.json')
REPRO_SCHEMA = json.load(open(REPRO_SCHEMA_PATH, encoding='utf-8'))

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


def _write_scn(path, px=(560, 420), mm_w=56.0, mm_h=42.0, known=True):
    img = synthetic_gel.render().astype('<u2')
    known_str = 'true' if known else 'false'
    payload = (
        b'Content-Type: image\nContent-Length: %d\nContent-Description: ImageData\r\n\r\n' % img.nbytes
        + img.tobytes()
        + f'<size_pix width="{px[0]}" height="{px[1]}"/><size_mm width="{mm_w}" height="{mm_h}" known="{known_str}"/><scanner max_value="4095"/>'.encode('ascii')
    )
    path.write_bytes(payload)
    return str(path)


def _clean_gel_config(base_cfg_dict):
    """Return a gel_quant config dict with all controls present so healthy runs pass QC cleanly."""
    cfg = copy.deepcopy(base_cfg_dict)
    cfg['controls'] = {'present': ['no_enzyme_control'], 'missing': []}
    # Keep both standards unclipped so standards_unclipped passes
    cfg['saturation'] = 65535
    return cfg


# ------------------------------------------------------------------ 1. Repro Manifest: Provenance, Determinism & Schema Closedness
def test_repro_manifest_raw_inputs_run_artifacts_determinism_and_0600_mode(tmp_path, monkeypatch):
    raw_dir = tmp_path / 'inputs'
    raw_dir.mkdir()
    csv_in = raw_dir / 'samples.csv'
    csv_in.write_text('well,value\nA1,42.5\n', encoding='utf-8')
    tif_in = raw_dir / 'gel_raw.tif'
    Image.fromarray(synthetic_gel.render()).save(tif_in)
    scn_in = raw_dir / 'gel_cal.scn'
    _write_scn(scn_in, mm_w=56.0, mm_h=42.0, known=True)  # 100.0 um/px
    cfg_dict = _clean_gel_config(yaml.safe_load(open(GEL_CFG, encoding='utf-8')))
    cfg_dict['image'] = 'gel_cal.scn'
    yaml_in = raw_dir / 'gel_config.yaml'
    yaml_in.write_text(yaml.safe_dump(cfg_dict), encoding='utf-8')

    # 1. Raw input-only manifest (CSV + TIFF + SCN + YAML)
    raw_manifest_dir = tmp_path / 'manifest_raw'
    monkeypatch.setenv('LABSTYLE_STRICT', '1')
    m_raw_1 = repro_manifest.run([str(raw_dir)], outdir=str(raw_manifest_dir))
    raw_bytes_1 = (raw_manifest_dir / 'repro_manifest.json').read_bytes()
    m_raw_2 = repro_manifest.run([str(raw_dir)], outdir=str(raw_manifest_dir))
    raw_bytes_2 = (raw_manifest_dir / 'repro_manifest.json').read_bytes()

    # Byte-for-byte deterministic across repeated invocations
    assert raw_bytes_1 == raw_bytes_2
    assert m_raw_1 == m_raw_2
    jsonschema.Draft202012Validator(REPRO_SCHEMA).validate(m_raw_1)
    repro_manifest.validate_repro_manifest(m_raw_1)
    assert stat.S_IMODE((raw_manifest_dir / 'repro_manifest.json').stat().st_mode) == 0o600

    # Verify SHA-256 digests of all 4 input formats (CSV, TIFF, SCN, YAML)
    by_name = {inp['name']: inp for inp in m_raw_1['inputs']}
    assert set(by_name) == {'samples.csv', 'gel_raw.tif', 'gel_cal.scn', 'gel_config.yaml'}
    for fname, expected_fmt, fpath in [
        ('samples.csv', 'csv', csv_in),
        ('gel_raw.tif', 'tiff', tif_in),
        ('gel_cal.scn', 'scn', scn_in),
        ('gel_config.yaml', 'yaml', yaml_in),
    ]:
        entry = by_name[fname]
        assert entry['format'] == expected_fmt
        assert entry['source'] == 'disk_verified'
        assert entry['sha256'] == hashlib.sha256(fpath.read_bytes()).hexdigest()
        assert entry['sizeBytes'] == fpath.stat().st_size

    # Raw image calibration provenance detects calibrated .scn (100 um/px) mixed with uncalibrated .tif
    assert m_raw_1['calibration']['summaryStatus'] == 'mixed'
    assert m_raw_1['calibration']['counts'] == {'measured': 1, 'bound': 0, 'uncalibrated': 1, 'refused': 1}
    assert m_raw_1['environment']['labstyleStrict'] == {'envValue': '1', 'enforced': True, 'status': 'enforced'}
    assert m_raw_1['environment']['packages']['numpy'] is not None
    assert m_raw_1['environment']['packages']['PyYAML'] is not None

    # Verify LABSTYLE_STRICT disabled status tracking
    monkeypatch.setenv('LABSTYLE_STRICT', '0')
    m_disabled = repro_manifest.run([str(csv_in)], outdir=str(tmp_path / 'manifest_nostrict'))
    assert m_disabled['environment']['labstyleStrict'] == {'envValue': '0', 'enforced': False, 'status': 'disabled'}
    monkeypatch.setenv('LABSTYLE_STRICT', '1')

    # 2. Completed skill run manifest + CLI repro_manifest + --verify tamper detection
    gel_out = tmp_path / 'gel_cal_run'
    gel_quant.run(str(yaml_in), image=str(scn_in), outdir=str(gel_out), plots=False)

    cli_manifest_dir = tmp_path / 'cli_manifest'
    proc = subprocess.run(
        [
            sys.executable, '-m', 'lab_skills', 'repro_manifest',
            str(gel_out), '--inputs', str(yaml_in), str(scn_in),
            '--outdir', str(cli_manifest_dir),
        ],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env={**os.environ, 'PYTHONPATH': ROOT, 'LABSTYLE_STRICT': '1'},
    )
    assert proc.returncode == 0, proc.stderr
    m_file = cli_manifest_dir / 'repro_manifest.json'
    assert stat.S_IMODE(m_file.stat().st_mode) == 0o600
    m_txt = m_file.read_text(encoding='utf-8')
    assert str(tmp_path) not in m_txt and ROOT not in m_txt

    m_run = json.loads(m_txt)
    jsonschema.Draft202012Validator(REPRO_SCHEMA).validate(m_run)
    assert m_run['calibration']['summaryStatus'] == 'measured'
    assert m_run['runs'][0]['calibrationStatus'] == 'measured'
    assert m_run['runs'][0]['calibrationClassification'] == 'measured'
    assert m_run['runs'][0]['umPerPx'] == 100.0
    out_names = {o['name'] for o in m_run['outputs']}
    assert {'run.osi.json', 'summary.json', 'band_fits.csv', 'metrics.csv', 'amounts.csv'} <= out_names

    # CLI --verify passes when files on disk are intact
    v_ok = subprocess.run(
        [
            sys.executable, '-m', 'lab_skills', 'repro-manifest',
            '--verify', str(m_file), str(gel_out), '--inputs', str(yaml_in), str(scn_in),
        ],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env={**os.environ, 'PYTHONPATH': ROOT},
    )
    assert v_ok.returncode == 0, v_ok.stderr
    assert 'Verified repro_manifest.v1' in v_ok.stdout

    # Tamper 1 byte in band_fits.csv -> --verify fails closed with MANIFEST_DRIFT and exit code 1
    (gel_out / 'band_fits.csv').write_text((gel_out / 'band_fits.csv').read_text() + '#tamper\n', encoding='utf-8')
    v_bad = subprocess.run(
        [
            sys.executable, '-m', 'lab_skills', 'repro_manifest',
            '--verify', str(m_file), str(gel_out), '--inputs', str(yaml_in), str(scn_in),
        ],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env={**os.environ, 'PYTHONPATH': ROOT},
    )
    assert v_bad.returncode == 1
    err_obj = json.loads(v_bad.stderr.strip())
    assert err_obj['code'] == 'MANIFEST_DRIFT' and err_obj['executed'] is False


def test_repro_manifest_closed_schema_and_tamper_rejections(tmp_path):
    csv_in = tmp_path / 'a.csv'
    csv_in.write_text('x,y\n1,2\n', encoding='utf-8')
    base_doc = repro_manifest.run([str(csv_in)], outdir=str(tmp_path / 'm_out'))
    repro_manifest.validate_repro_manifest(base_doc)

    # 1. Digest tamper (single hex nibble flip)
    bad_digest = copy.deepcopy(base_doc)
    bad_digest['manifestDigest'] = ('0' if base_doc['manifestDigest'][0] != '0' else '1') + base_doc['manifestDigest'][1:]
    with pytest.raises(ValueError, match='manifestDigest mismatch'):
        repro_manifest.validate_repro_manifest(bad_digest)

    def _resign(mutator):
        d = copy.deepcopy(base_doc)
        mutator(d)
        try:
            d['manifestDigest'] = repro_manifest.compute_manifest_digest(d)
        except (TypeError, ValueError):
            pass
        return d

    # 2. Closed-schema violations at root and every nested block
    mutations = [
        lambda d: d.update(extraRoot=1),
        lambda d: d.update(schemaVersion='repro_manifest.v99'),
        lambda d: d['environment'].update(extraEnv='x'),
        lambda d: d['environment']['labstyleStrict'].update(extraFlag=True),
        lambda d: d['environment']['labstyleStrict'].update(enforced=True, status='disabled'),
        lambda d: d['calibration'].update(extraCal=1),
        lambda d: d['calibration']['counts'].update(measured=-1),
        lambda d: d['calibration']['counts'].update(measured=True),
        lambda d: d['calibration']['counts'].update(measured=99),
        lambda d: d['inputs'][0].update(extraInput=1),
        lambda d: d['inputs'][0].update(sizeBytes=True),
        lambda d: d['inputs'][0].update(name='../escape.csv'),
        lambda d: d['calibration']['records'].append({
            'target': 'bad_cal', 'tool': 'gel_quant', 'status': 'measured',
            'isCalibrated': True, 'classification': 'measured',
            'umPerPx': None, 'source': 'user_confirmed', 'originalUnit': 'um_per_px', 'missingReason': None,
        }),
        lambda d: d['calibration']['records'].append({
            'target': 'bad_refused', 'tool': 'gel_quant', 'status': 'refused',
            'isCalibrated': False, 'classification': 'uncalibrated',
            'umPerPx': 50.0, 'source': 'missing', 'originalUnit': None, 'missingReason': 'none',
        }),
    ]
    for mut in mutations:
        tampered = _resign(mut)
        with pytest.raises(ValueError, match='repro_manifest.v1 validation failed'):
            repro_manifest.validate_repro_manifest(tampered)

    # 3. Duplicate JSON keys & NaN in manifest file rejected by verify_manifest_file
    dup_json = tmp_path / 'dup_manifest.json'
    dup_json.write_text('{"schemaVersion": "repro_manifest.v1", "app": "a", "app": "b"}\n', encoding='utf-8')
    assert_skill_error('INVALID_ARGUMENT', repro_manifest.verify_manifest_file, str(dup_json))

    nan_json = tmp_path / 'nan_manifest.json'
    nan_json.write_text('{"schemaVersion": "repro_manifest.v1", "bad": NaN}\n', encoding='utf-8')
    assert_skill_error('INVALID_ARGUMENT', repro_manifest.verify_manifest_file, str(nan_json))


def test_repro_manifest_and_osi_run_nofollow_refuse_symlinks_fifos_and_devices(tmp_path):
    real_csv = tmp_path / 'real.csv'
    real_csv.write_text('col\n1\n', encoding='utf-8')

    # 1. File symlink refused
    sym_csv = tmp_path / 'sym.csv'
    sym_csv.symlink_to(real_csv)
    assert_skill_error('INVALID_ARGUMENT', osi_run.sha256, str(sym_csv))
    assert_skill_error('INVALID_ARGUMENT', repro_manifest.run, [str(sym_csv)], outdir=str(tmp_path / 'o1'))

    # 2. Dangling symlink refused (must report INVALID_ARGUMENT symlink refusal, never NOT_FOUND)
    dangling = tmp_path / 'dangling.yaml'
    dangling.symlink_to(tmp_path / 'does_not_exist.yaml')
    msg_d = assert_skill_error('INVALID_ARGUMENT', repro_manifest.run, [str(dangling)], outdir=str(tmp_path / 'o2'))
    assert 'symlink' in msg_d.lower()

    # 3. Symlinked subdirectory inside scanned directory refused
    scan_dir = tmp_path / 'scan_tree'
    scan_dir.mkdir()
    (scan_dir / 'ok.csv').write_text('a\n1\n', encoding='utf-8')
    ext_dir = tmp_path / 'external_dir'
    ext_dir.mkdir()
    (ext_dir / 'secret.csv').write_text('s\n9\n', encoding='utf-8')
    (scan_dir / 'linked_sub').symlink_to(ext_dir)
    assert_skill_error('INVALID_ARGUMENT', repro_manifest.run, [str(scan_dir)], outdir=str(tmp_path / 'o3'))

    # 4. Ancestor directory symlink refused even when leaf file is regular
    assert_skill_error('INVALID_ARGUMENT', repro_manifest.run, [str(scan_dir / 'linked_sub' / 'secret.csv')], outdir=str(tmp_path / 'o4'))

    # 5. FIFO (named pipe) refused immediately via O_NOFOLLOW | O_NONBLOCK without blocking/hanging!
    fifo_path = tmp_path / 'trap.csv'
    os.mkfifo(fifo_path)
    t0 = time.monotonic()
    msg_fifo = assert_skill_error('INVALID_ARGUMENT', osi_run.sha256, str(fifo_path))
    elapsed = time.monotonic() - t0
    assert elapsed < 1.5, f'FIFO open blocked for {elapsed:.2f}s'
    assert 'FIFO' in msg_fifo or 'non-regular' in msg_fifo
    assert_skill_error('INVALID_ARGUMENT', repro_manifest.run, [str(fifo_path)], outdir=str(tmp_path / 'o5'))

    # FIFO at output target path also refused without clobbering or blocking
    fifo_out_dir = tmp_path / 'fifo_out'
    fifo_out_dir.mkdir()
    os.mkfifo(fifo_out_dir / 'repro_manifest.json')
    assert_skill_error('INVALID_ARGUMENT', repro_manifest.run, [str(real_csv)], outdir=str(fifo_out_dir))

    # 6. Special character device (/dev/null) refused immediately
    if os.path.exists('/dev/null'):
        assert_skill_error('INVALID_ARGUMENT', osi_run.sha256, '/dev/null')


# ------------------------------------------------------------------ 2. Cross-Batch Drift & Outlier QC Flags in batch_qc_summary
def test_batch_qc_clean_baseline_vs_standard_curve_slope_and_efficiency_drift(tmp_path):
    # Clean baseline: 2 healthy qpcr_quant runs with consistent standard curves & intact controls
    clean_root = tmp_path / 'clean_qpcr_batch'
    clean_root.mkdir()
    for idx, seed in enumerate((0, 1), start=1):
        xl = tmp_path / f'clean_{idx}.xlsx'
        synthetic_qpcr.make(str(xl), seed=seed)
        qpcr_quant.run(QPCR_CFG, export=str(xl), outdir=str(clean_root / f'run_{idx}'), make_plots=False)

    clean_out = tmp_path / 'clean_rollup'
    c_sum, c_env = batch_qc_summary.run([str(clean_root)], outdir=str(clean_out))
    jsonschema.Draft202012Validator(ENVELOPE_SCHEMA).validate(c_env)
    assert c_sum['batch_qc_status'] == 'pass'
    assert c_sum['drift_finding_codes'] == []
    assert c_env['qc'] == {'auto': 'pass', 'findings': []}

    # Verify batch_qc_summary also emitted valid 0600 repro_manifest.json
    batch_manifest_p = clean_out / 'repro_manifest.json'
    assert batch_manifest_p.exists()
    assert stat.S_IMODE(batch_manifest_p.stat().st_mode) == 0o600
    bm_doc = json.loads(batch_manifest_p.read_text(encoding='utf-8'))
    jsonschema.Draft202012Validator(REPRO_SCHEMA).validate(bm_doc)
    repro_manifest.validate_repro_manifest(bm_doc)
    assert len(bm_doc['runs']) == 2
    assert {'batch_qc.csv', 'batch_qc.json', 'batch.osi.json'} <= {o['name'] for o in bm_doc['outputs']}

    # Drifted batch: Run 3 has standard-curve slope shifted from -3.37 (~98% eff) to -3.62 (~88.9% eff)
    # and degraded R2 (~0.975), triggering DRIFT_STD_EFFICIENCY, DRIFT_STD_SLOPE, and DRIFT_STD_R2
    drift_root = tmp_path / 'drifted_qpcr_batch'
    drift_root.mkdir()
    xl_base = tmp_path / 'base.xlsx'
    synthetic_qpcr.make(str(xl_base), seed=0)
    qpcr_quant.run(QPCR_CFG, export=str(xl_base), outdir=str(drift_root / 'plate_1'), make_plots=False)

    sheets = pd.read_excel(xl_base, sheet_name=None, header=None)
    res = sheets['Results']
    std_pairs = [['A9', 'B9'], ['C9', 'D9'], ['E9', 'F9'], ['G9', 'H9'], ['I9', 'J9'], ['K9', 'L9']]
    jitter = [0.0, 0.35, -0.40, 0.30, -0.35, 0.10]
    for lvl_idx, (pair, jit) in enumerate(zip(std_pairs, jitter)):
        # Steeper negative slope (-3.65 cycles/decade -> ~87.9% efficiency) + R2 noise
        res.loc[res[1].isin(pair), 2] = 12.0 + lvl_idx * 3.65 + jit
    xl_drift = tmp_path / 'drifted.xlsx'
    with pd.ExcelWriter(xl_drift) as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, header=False, index=False)
    qpcr_quant.run(QPCR_CFG, export=str(xl_drift), outdir=str(drift_root / 'plate_2'), make_plots=False)

    drift_out = tmp_path / 'drift_rollup'
    d_sum, d_env = batch_qc_summary.run([str(drift_root)], outdir=str(drift_out))
    jsonschema.Draft202012Validator(ENVELOPE_SCHEMA).validate(d_env)
    assert d_sum['batch_qc_status'] == 'flagged'
    assert 'DRIFT_STD_EFFICIENCY' in d_sum['drift_finding_codes']
    assert 'DRIFT_STD_SLOPE' in d_sum['drift_finding_codes']
    assert 'DRIFT_STD_EFFICIENCY:flagged' in d_env['qc']['findings']
    assert 'DRIFT_STD_SLOPE:flagged' in d_env['qc']['findings']

    # Also test two runs that BOTH individually pass [90%, 110%] (91.5% vs 108.5%) -> still flagged for 17% cross-run drift!
    subtle_root = tmp_path / 'subtle_std_drift'
    for idx, eff_val in enumerate((91.5, 108.5), start=1):
        rdir = subtle_root / f'r{idx}'
        rec = osi_run.Run('library_quant', str(rdir))
        rec.metric('standard_efficiency', eff_val, '%')
        rec.metric('standard_r2', 0.999, '1')
        os.makedirs(rdir, exist_ok=True)
        rec.write({})
    sub_sum, sub_env = batch_qc_summary.run([str(subtle_root)], outdir=str(tmp_path / 'subtle_out'))
    assert sub_sum['qc_counts'] == {'pass': 2, 'flagged': 0, 'failed': 0}
    assert sub_sum['batch_qc_status'] == 'flagged'
    assert {'DRIFT_STD_EFFICIENCY', 'DRIFT_STD_SLOPE'} <= set(sub_sum['drift_finding_codes'])
    assert sub_env['qc']['auto'] == 'flagged'


def test_batch_qc_mixed_calibration_ntc_failures_and_replicate_cv_spikes(tmp_path):
    # A. Mixed calibrated (.scn) vs uncalibrated (.tif) gel_quant runs (both individually qc.auto == 'pass')
    gel_batch = tmp_path / 'gel_mixed_batch'
    gel_batch.mkdir()
    clean_cfg = _clean_gel_config(yaml.safe_load(open(GEL_CFG, encoding='utf-8')))
    cfg_p = tmp_path / 'clean_gel.yaml'
    cfg_p.write_text(yaml.safe_dump(clean_cfg), encoding='utf-8')

    scn_100 = tmp_path / 'cal_100.scn'
    _write_scn(scn_100, mm_w=56.0, mm_h=42.0, known=True)
    tif_uncal = tmp_path / 'uncal.tif'
    Image.fromarray(synthetic_gel.render()).save(tif_uncal)

    gel_quant.run(str(cfg_p), image=str(scn_100), outdir=str(gel_batch / 'gel_calibrated'), plots=False)
    gel_quant.run(str(cfg_p), image=str(tif_uncal), outdir=str(gel_batch / 'gel_uncalibrated'), plots=False)

    g_sum, g_env = batch_qc_summary.run([str(gel_batch)], outdir=str(tmp_path / 'gel_mixed_out'))
    jsonschema.Draft202012Validator(ENVELOPE_SCHEMA).validate(g_env)
    assert g_sum['qc_counts'] == {'pass': 2, 'flagged': 0, 'failed': 0}
    assert g_sum['batch_qc_status'] == 'flagged'
    assert 'DRIFT_CALIBRATION_MIXED' in g_sum['drift_finding_codes']
    assert 'DRIFT_CALIBRATION_MIXED:flagged' in g_env['qc']['findings']
    gm = json.loads((tmp_path / 'gel_mixed_out' / 'repro_manifest.json').read_text(encoding='utf-8'))
    assert gm['calibration']['summaryStatus'] == 'mixed'

    # Verify calibrated gel_quant + passing non-image qpcr_quant does NOT falsely flag DRIFT_CALIBRATION_MIXED
    cross_modality = tmp_path / 'cross_modality_clean'
    cross_modality.mkdir()
    gel_quant.run(str(cfg_p), image=str(scn_100), outdir=str(cross_modality / 'gel_cal'), plots=False)
    xl_q = tmp_path / 'q_ok.xlsx'
    synthetic_qpcr.make(str(xl_q))
    qpcr_quant.run(QPCR_CFG, export=str(xl_q), outdir=str(cross_modality / 'qpcr_ok'), make_plots=False)
    cm_sum, _ = batch_qc_summary.run([str(cross_modality)], outdir=str(tmp_path / 'cm_out'))
    assert 'DRIFT_CALIBRATION_MIXED' not in cm_sum['drift_finding_codes']
    assert cm_sum['batch_qc_status'] == 'pass'

    # Pixel-scale mismatch across two calibrated gel runs (100 um/px vs 200 um/px) -> DRIFT_CALIBRATION_SCALE
    scale_batch = tmp_path / 'gel_scale_batch'
    scale_batch.mkdir()
    scn_200 = tmp_path / 'cal_200.scn'
    _write_scn(scn_200, mm_w=112.0, mm_h=84.0, known=True)
    gel_quant.run(str(cfg_p), image=str(scn_100), outdir=str(scale_batch / 'g100'), plots=False)
    gel_quant.run(str(cfg_p), image=str(scn_200), outdir=str(scale_batch / 'g200'), plots=False)
    sc_sum, _ = batch_qc_summary.run([str(scale_batch)], outdir=str(tmp_path / 'sc_out'))
    assert 'DRIFT_CALIBRATION_SCALE' in sc_sum['drift_finding_codes']

    # B. NTC contamination + Replicate CV spike in library_quant & cell_count
    ntc_cv_batch = tmp_path / 'ntc_cv_batch'
    ntc_cv_batch.mkdir()

    # Run 1: clean library_quant
    cfx_clean = tmp_path / 'cfx_clean'
    synthetic_cfx.write(str(cfx_clean), seed=0)
    library_quant.run(LIB_CFG, export_dir=str(cfx_clean), outdir=str(ntc_cv_batch / 'lib_clean'), plots=False)

    # Run 2: contaminated NTC (G12 = 18.0 cycles) + replicate Cq SD spike on L1 (A01=13.0, B01=14.6, C01=13.8)
    cfx_bad = tmp_path / 'cfx_bad'
    synthetic_cfx.write(str(cfx_bad), seed=1)
    cq_file = glob.glob(str(cfx_bad / '*Quantification Cq Results.csv'))[0]
    rows = list(csv.reader(open(cq_file, encoding='utf-8')))
    for r in rows[1:]:
        if r[1] == 'G12':
            r[7] = '18.0'
        elif r[1] == 'A01':
            r[7] = '13.0'
        elif r[1] == 'B01':
            r[7] = '14.6'
    with open(cq_file, 'w', newline='', encoding='utf-8') as fh:
        csv.writer(fh).writerows(rows)
    library_quant.run(LIB_CFG, export_dir=str(cfx_bad), outdir=str(ntc_cv_batch / 'lib_contam_cv'), plots=False)

    nc_sum, nc_env = batch_qc_summary.run([str(ntc_cv_batch)], outdir=str(tmp_path / 'nc_out'))
    assert 'BATCH_NTC_CONTAMINATION' in nc_sum['drift_finding_codes']
    assert 'DRIFT_REPLICATE_CV_SPIKE' in nc_sum['drift_finding_codes']
    assert 'BATCH_NTC_CONTAMINATION:flagged' in nc_env['qc']['findings']
    assert 'DRIFT_REPLICATE_CV_SPIKE:flagged' in nc_env['qc']['findings']

    # C. Countess replicate CV spike across runs (3.6% CV vs 52% CV, plus missing viability_stain control)
    cc_batch = tmp_path / 'cc_batch'
    cc_batch.mkdir()
    cc_raw1 = tmp_path / 'cc_raw1'
    synthetic_countess.write(str(cc_raw1), seed=0)
    cell_count.run([str(cc_raw1)], outdir=str(cc_batch / 'cc_tight'), plots=False)

    cc_raw2 = tmp_path / 'cc_raw2'
    synthetic_countess.write(str(cc_raw2), seed=2)
    rep2_csv = sorted(glob.glob(str(cc_raw2 / '*' / '*.csv')))[1]
    r_rows = list(csv.DictReader(open(rep2_csv, encoding='utf-8')))
    r_rows[0]['Total concentration'] = '3200000'
    r_rows[0]['Live cells counted'] = ''
    r_rows[0]['Dead cells counted'] = ''
    with open(rep2_csv, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(r_rows[0].keys()))
        w.writeheader()
        w.writerows(r_rows)
    cell_count.run([str(cc_raw2)], outdir=str(cc_batch / 'cc_spiked'), plots=False)

    cc_sum, _ = batch_qc_summary.run([str(cc_batch)], outdir=str(tmp_path / 'cc_out'))
    assert 'DRIFT_REPLICATE_CV_SPIKE' in cc_sum['drift_finding_codes']
    assert 'BATCH_CONTROL_FAILURE' in cc_sum['drift_finding_codes']


# ------------------------------------------------------------------ 3. CLI Flag & YAML/JSON Closed-Schema Fail-Closed Audit
@pytest.mark.parametrize('script_name,unknown_args', [
    ('gel_quant', ['cfg.yaml', '--unknown-flag']),
    ('gel_quant', ['cfg.yaml', '--out', 'x']),          # abbreviated flag rejected (allow_abbrev=False)
    ('qpcr_quant', ['cfg.yaml', '--bogus']),
    ('qpcr_quant', ['cfg.yaml', '--no-plot']),          # abbreviated --no-plots typo rejected
    ('tapestation_qc', ['run_dir', '--bogus-opt']),
    ('tapestation_qc', ['run_dir', '--reg', '300', '600']),
    ('library_quant', ['cfg.yaml', '--export-folder', 'x']),
    ('cq_qc', ['cfg.yaml', '--no-plot']),
    ('cell_count', ['raw_dir', '--unknown']),
    ('cell_count_timecourse', ['cfg.json', '--no-plots']),
    ('image_recount', ['raw_dir', '--chan', 'CFP']),    # abbreviated --channel rejected
    ('batch_qc_summary', ['run_dir', '--strict']),
    ('repro_manifest', ['run_dir', '--ver', 'm.json']),
])
def test_all_cli_entrypoints_reject_unknown_and_abbreviated_flags(tmp_path, script_name, unknown_args):
    env = {**os.environ, 'PYTHONPATH': ROOT}
    # 1. Via `python -m lab_skills <script>`
    p1 = subprocess.run(
        [sys.executable, '-m', 'lab_skills', script_name, *unknown_args],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env=env,
    )
    assert p1.returncode != 0, (script_name, unknown_args, p1.stdout, p1.stderr)

    # 2. Directly via script file path
    sp = lab_skills.script_path(script_name)
    p2 = subprocess.run(
        [sys.executable, sp, *unknown_args],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env=env,
    )
    assert p2.returncode != 0, (sp, unknown_args, p2.stdout, p2.stderr)


def test_top_level_dispatcher_and_link_skills_fail_closed_on_unknown_flags(tmp_path):
    env = {**os.environ, 'PYTHONPATH': ROOT}
    for bad_argv in ([], ['--unknown-top-flag'], ['nonexistent_skill']):
        p = subprocess.run([sys.executable, '-m', 'lab_skills', *bad_argv], cwd=tmp_path, text=True, capture_output=True, env=env)
        assert p.returncode == 2
    p_help = subprocess.run([sys.executable, '-m', 'lab_skills', '--help'], cwd=tmp_path, text=True, capture_output=True, env=env)
    assert p_help.returncode == 0 and 'repro_manifest' in p_help.stdout

    p_sh = subprocess.run(
        ['/bin/bash', os.path.join(ROOT, 'scripts', 'link_skills.sh'), '--bogus-flag'],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env={'HOME': str(tmp_path), 'PATH': os.environ['PATH']},
    )
    assert p_sh.returncode == 2 and 'unknown flag' in p_sh.stderr


def test_malformed_duplicate_and_unknown_yaml_and_json_keys_fail_closed(tmp_path):
    # 1. Strict YAML parser rejects duplicate keys, non-string keys, untrimmed keys, non-mapping roots, syntax errors
    for bad_yaml in (
        'outdir: one\noutdir: two\n',
        'nested:\n  a: 1\n  a: 2\n',
        'true: 1\n',
        '123: abc\n',
        '" untrimmed": 1\n',
        '- list_root\n- not_mapping\n',
        'unclosed: [1, 2\n',
    ):
        p = tmp_path / 'bad.yaml'
        p.write_text(bad_yaml, encoding='utf-8')
        assert_skill_error('INVALID_ARGUMENT', osi_run.load_strict_yaml, str(p))

    # 2. gel_quant rejects unknown top-level & nested YAML keys (e.g. um_per_pixel typo, profile.extra, study.extra, design: {})
    gel_base = yaml.safe_load(open(GEL_CFG, encoding='utf-8'))
    gel_img = os.path.join(ROOT, 'skills', 'gel-quant', 'examples', 'synthetic', 'synthetic_gel.tif')
    for mut in (
        lambda c: c.update(um_per_pixel=100.0),
        lambda c: c.update(saturaton=4095),
        lambda c: c['profile'].update(extra_window=5),
        lambda c: c['bands'][0].update(unknown_band_key=1),
        lambda c: c['lanes'][0].update(unknown_lane_key=1),
        lambda c: c.update(study={'state': 'EXPLORATORY', 'planSha256': '0' * 64}),
        lambda c: c.update(design={}),
    ):
        cfg_bad = copy.deepcopy(gel_base)
        mut(cfg_bad)
        yp = tmp_path / 'gel_bad.yaml'
        yp.write_text(yaml.safe_dump(cfg_bad), encoding='utf-8')
        assert_skill_error('INVALID_ARGUMENT', gel_quant.run, str(yp), image=gel_img, outdir=str(tmp_path / 'go'), plots=False)

    # 3. qpcr_quant rejects unknown top-level & nested YAML keys
    qpcr_base = yaml.safe_load(open(QPCR_CFG, encoding='utf-8'))
    xl_q = tmp_path / 'q.xlsx'
    synthetic_qpcr.make(str(xl_q))
    for mut in (
        lambda c: c.update(ct_col='Cq'),
        lambda c: c['standards'].update(stock_diluton=1e6),
        lambda c: c['melt'].update(product_Tm=85.5),
        lambda c: c['single_bead'][0].update(extra_sb=1),
        lambda c: c['bulk'].update(eluate_uL=200),
    ):
        cfg_bad = copy.deepcopy(qpcr_base)
        mut(cfg_bad)
        yp = tmp_path / 'qpcr_bad.yaml'
        yp.write_text(yaml.safe_dump(cfg_bad), encoding='utf-8')
        assert_skill_error('INVALID_ARGUMENT', qpcr_quant.run, str(yp), export=str(xl_q), outdir=str(tmp_path / 'qo'), make_plots=False)

    # 4. library_quant & cq_qc reject unknown YAML keys (via CLI subprocess to verify non-zero exit code + JSON stderr)
    lib_base = yaml.safe_load(open(LIB_CFG, encoding='utf-8'))
    lib_bad = copy.deepcopy(lib_base)
    lib_bad['ntc_wells'] = ['G12']
    lib_yp = tmp_path / 'lib_bad.yaml'
    lib_yp.write_text(yaml.safe_dump(lib_bad), encoding='utf-8')
    proc_lib = subprocess.run(
        [sys.executable, '-m', 'lab_skills', 'library_quant', str(lib_yp), '--no-plots'],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env={**os.environ, 'PYTHONPATH': ROOT},
    )
    assert proc_lib.returncode == 1
    assert json.loads(proc_lib.stderr.strip())['code'] == 'INVALID_ARGUMENT'

    cq_bad_yp = tmp_path / 'cq_bad.yaml'
    cq_bad_yp.write_text(
        yaml.safe_dump({'groups': ['A'], 'samples': {'S1': {'A': 'A1', 'ExtraGroup': 'A2'}}, 'ntc': 'A3'}),
        encoding='utf-8',
    )
    assert_skill_error('INVALID_ARGUMENT', cq_qc.run, str(cq_bad_yp), plots=False)

    # 5. cell_count_timecourse rejects unknown JSON keys, duplicate JSON keys, and NaN tokens
    tc_unknown = tmp_path / 'tc_unknown.json'
    tc_unknown.write_text(json.dumps({
        'input_globs': ['raw/*'], 'arm_regex': '(?P<arm>A)', 'arm_labels': {'A': 'Arm A'},
        'channel': 'GFP', 'start_time': '2026-01-01T00:00:00', 'unknown_field': 123,
    }), encoding='utf-8')
    assert_skill_error('INVALID_ARGUMENT', cell_count_timecourse.run, str(tc_unknown), plots=False)

    tc_dup = tmp_path / 'tc_dup.json'
    tc_dup.write_text(
        '{"input_globs":["raw/*"],"arm_regex":"(?P<arm>A)","arm_labels":{"A":"A"},'
        '"channel":"GFP","channel":"CFP","start_time":"2026-01-01T00:00:00"}',
        encoding='utf-8',
    )
    assert_skill_error('INVALID_ARGUMENT', cell_count_timecourse.run, str(tc_dup), plots=False)

    # 6. Numeric & regex argument boundary validation across tapestation_qc, cell_count, image_recount
    ts_dir = tmp_path / 'ts_run'
    synthetic_tapestation.write(str(ts_dir))
    assert_skill_error('INVALID_ARGUMENT', tapestation_qc.run, str(ts_dir), region=(600, 300), plots=False)
    assert_skill_error('INVALID_ARGUMENT', tapestation_qc.run, str(ts_dir), region=(float('nan'), 600), plots=False)
    assert_skill_error('INVALID_ARGUMENT', tapestation_qc.run, str(ts_dir), below=-10, plots=False)

    cc_dir = tmp_path / 'cc_run'
    synthetic_countess.write(str(cc_dir))
    assert_skill_error('INVALID_ARGUMENT', cell_count.run, [str(cc_dir)], seed_cells=float('nan'), plots=False)
    assert_skill_error('INVALID_ARGUMENT', cell_count.run, [str(cc_dir)], seed_cells=-100, plots=False)
    assert_skill_error('INVALID_ARGUMENT', cell_count.run, [str(cc_dir)], group_regex='no_capture_group', plots=False)
    assert_skill_error('INVALID_ARGUMENT', cell_count.run, [str(cc_dir)], group_regex='[unclosed', plots=False)

    assert_skill_error('INVALID_ARGUMENT', image_recount.run, [str(cc_dir)], k_sigma=0.0, make_plot=False)
    assert_skill_error('INVALID_ARGUMENT', image_recount.run, [str(cc_dir)], k_sigma=float('inf'), make_plot=False)
    assert_skill_error('INVALID_ARGUMENT', image_recount.run, [str(cc_dir)], group_regex='no_capture_group', make_plot=False)


def test_committed_example_goldens_remain_clean():
    """Committed example CSV/TIFF/YAML goldens under skills/*/examples/ must remain 100% clean in git."""
    proc = subprocess.run(
        ['git', 'status', '--porcelain', '--', 'skills/'],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=True,
    )
    dirty_examples = [line for line in proc.stdout.splitlines() if '/examples/' in line]
    assert dirty_examples == [], f'Example goldens modified: {dirty_examples}'
