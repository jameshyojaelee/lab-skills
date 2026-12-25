"""Comprehensive & adversarial tests for _shared/osi_handoff.py and `export_handoff` CLI (Loop 11).

Covers:
  - Strict validation against OpenScienceInfra/schemas/handoff.v2.schema.json (Draft 2020-12)
  - End-to-end packaging of all 6 validated lab-skills runs (qpcr-quant, tapestation-qc,
    library-quant, cell-count, gel-quant, batch_qc_summary) into SigCurve (`osi.table/1`)
    and FigSmith (`osi.panel.png/1`) `osi-handoff-v2` bundles
  - RFC 8785 (JCS) canonical JSON exactness (UTF-16 key order, ES6 numbers, no trailing newline)
  - 0700 directory / 0600 atomic file permissions and immutability
  - O_NOFOLLOW | O_NONBLOCK symlink and FIFO refusal (export & verify)
  - PNG EXIF/tEXt/iTXt/zTXt/iCCP/tIME metadata stripping, CRC-32, APNG & polyglot refusal
  - CSV formula injection neutralization & verifier tamper checks
  - NaN / Inf / -Inf refusal (JSON, canonicalizer, schema validator, CSV)
  - summary_only & strict_offline host-path redaction and sample anonymization
  - design.v1 unit metadata propagation & osi.design/1 export
  - qc.auto == "failed" refusal and --allow-failed-qc provenance override
  - Tamper detection & CLI subprocess round-trip
"""
import csv
import hashlib
import io
import json
import os
import stat
import struct
import subprocess
import sys
import zlib

import jsonschema
import numpy as np
import pytest
import yaml
from PIL import Image

os.environ['LABSTYLE_STRICT'] = '1'

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from lab_skills import (
    batch_qc_summary,
    cell_count,
    gel_quant,
    library_quant,
    osi_handoff,
    osi_run,
    qpcr_quant,
    tapestation_qc,
)
import synthetic_cfx
import synthetic_countess
import synthetic_gel
import synthetic_qpcr
import synthetic_tapestation

LOCAL_HANDOFF_SCHEMA_PATH = os.path.join(ROOT, 'tests', 'schemas', 'handoff.v2.schema.json')
OSI_HANDOFF_SCHEMA_PATH = os.path.abspath(
    os.path.join(ROOT, '..', 'OpenScienceInfra', 'schemas', 'handoff.v2.schema.json')
)
OSI_DESIGN_SCHEMA_PATH = os.path.abspath(
    os.path.join(ROOT, '..', 'OpenScienceInfra', 'schemas', 'design.v1.schema.json')
)

HANDOFF_SCHEMA = json.load(open(LOCAL_HANDOFF_SCHEMA_PATH, encoding='utf-8'))
HANDOFF_VALIDATOR = jsonschema.Draft202012Validator(
    HANDOFF_SCHEMA, format_checker=jsonschema.Draft202012Validator.FORMAT_CHECKER
)


def _assert_schema_valid(envelope):
    HANDOFF_VALIDATOR.validate(envelope)
    if os.path.isfile(OSI_HANDOFF_SCHEMA_PATH):
        osi_schema = json.load(open(OSI_HANDOFF_SCHEMA_PATH, encoding='utf-8'))
        jsonschema.Draft202012Validator(
            osi_schema, format_checker=jsonschema.Draft202012Validator.FORMAT_CHECKER
        ).validate(envelope)


def _skill_error(code, fn, *args, **kwargs):
    with pytest.raises(osi_run.SkillError) as exc:
        fn(*args, **kwargs)
    body = json.loads(str(exc.value))
    assert body['code'] == exc.value.error_code == code
    assert body['executed'] is False
    return body['message']


def _make_png_chunk(kind: bytes, data: bytes) -> bytes:
    crc = zlib.crc32(kind + data) & 0xFFFFFFFF
    return struct.pack('>I', len(data)) + kind + data + struct.pack('>I', crc)


def _make_valid_png(width=4, height=3, extra_chunks=()):
    buf = io.BytesIO()
    Image.fromarray(np.full((height, width, 3), 0x42, dtype=np.uint8)).save(buf, format='PNG')
    raw = buf.getvalue()
    if not extra_chunks:
        return raw
    # Splice extra chunks right before the 12-byte IEND chunk
    split = len(raw) - 12
    parts = [raw[:split]]
    for kind, payload in extra_chunks:
        parts.append(_make_png_chunk(kind, payload))
    parts.append(raw[split:])
    return b''.join(parts)


def _make_minimal_run(run_dir, *, tool='qpcr_quant', qc_auto='pass', csv_name='bulk.csv',
                      csv_text='sample,value\nS1,12.5\n', png_name=None, png_bytes=None,
                      design_cfg=None, sample_handles=None):
    run_dir.mkdir(parents=True, exist_ok=True)
    cfg = dict(design=design_cfg) if design_cfg is not None else {}
    rec = osi_run.Run(tool, str(run_dir), cfg)
    rec.metric('yield_pct', 95.0, '%', sample='PatientAlpha_01')
    if csv_name is not None:
        (run_dir / csv_name).write_text(csv_text, encoding='utf-8')
        rec.table(csv_name, 'grouped')
    if png_name is not None:
        (run_dir / png_name).write_bytes(png_bytes if png_bytes is not None else _make_valid_png())
    env = rec.write({'tool_note': 'synthetic'})
    if qc_auto == 'failed':
        env['qc']['auto'] = 'failed'
        env['qc']['findings'] = ['ntc_contamination:failed']
        osi_run.validate_envelope(env)
        osi_run.dump(env, str(run_dir / 'run.osi.json'))
    if sample_handles is not None:
        sdoc = json.loads((run_dir / 'summary.json').read_text(encoding='utf-8'))
        sdoc['sampleHandles'] = sample_handles
        osi_run.dump(sdoc, str(run_dir / 'summary.json'))
    return env


# ------------------------------------------------------------------ 1. Schema parity & RFC 8785
def test_schema_copy_matches_openscienceinfra():
    if os.path.isfile(OSI_HANDOFF_SCHEMA_PATH):
        assert open(LOCAL_HANDOFF_SCHEMA_PATH, 'rb').read() == open(OSI_HANDOFF_SCHEMA_PATH, 'rb').read()


def test_rfc8785_canonical_json_numbers_and_utf16_key_order():
    # ES6 / RFC 8785 Section 3.2.2.3 edge numbers
    assert osi_handoff.canonical_json_rfc8785(0.0) == '0'
    assert osi_handoff.canonical_json_rfc8785(-0.0) == '0'
    assert osi_handoff.canonical_json_rfc8785(1.0) == '1'
    assert osi_handoff.canonical_json_rfc8785(7.0) == '7'
    assert osi_handoff.canonical_json_rfc8785(100.0) == '100'
    assert osi_handoff.canonical_json_rfc8785(0.5) == '0.5'
    assert osi_handoff.canonical_json_rfc8785(1e-6) == '0.000001'
    assert osi_handoff.canonical_json_rfc8785(1e-7) == '1e-7'
    assert osi_handoff.canonical_json_rfc8785(1e20) == '100000000000000000000'
    assert osi_handoff.canonical_json_rfc8785(1e21) == '1e+21'
    assert osi_handoff.canonical_json_rfc8785(-1.25) == '-1.25'
    assert osi_handoff.canonical_json_rfc8785(True) == 'true'
    assert osi_handoff.canonical_json_rfc8785(False) == 'false'

    # RFC 8785 Section 3.2.3 UTF-16 code unit ordering:
    # U+1F600 encodes as surrogate pair 0xD83D 0xDE00, which sorts BEFORE U+E000 (0xE000) in UTF-16
    # even though U+1F600 > U+E000 by Unicode code point!
    obj = {'\ue000': 1, '\U0001f600': 2, 'b': 3, 'a': 4}
    got = osi_handoff.canonical_json_rfc8785(obj)
    assert got == '{"a":4,"b":3,"\U0001f600":2,"\ue000":1}'


def test_rfc8785_refuses_nan_inf_and_lone_surrogates():
    for bad in (float('nan'), float('inf'), float('-inf'), np.float64('nan'), np.float64('inf')):
        with pytest.raises(ValueError, match='non-finite'):
            osi_handoff.canonical_json_rfc8785({'x': bad})
    with pytest.raises(ValueError, match='surrogate'):
        osi_handoff.canonical_json_rfc8785({'x': '\ud800'})
    with pytest.raises(ValueError, match='non-JSON'):
        osi_handoff.canonical_json_rfc8785({'x': object()})


# ------------------------------------------------------------------ 2. All 6 lab-skills runs E2E
def test_export_and_verify_all_six_lab_skills(tmp_path):
    # 1) qpcr-quant
    qpcr_dir = tmp_path / 'qpcr_run'
    xl = tmp_path / 'qpcr_in.xlsx'
    synthetic_qpcr.make(str(xl))
    qpcr_quant.run(
        os.path.join(ROOT, 'skills', 'qpcr-quant', 'examples', 'single-bead-bulk', 'config.yaml'),
        export=str(xl), outdir=str(qpcr_dir), make_plots=True,
    )

    # 2) tapestation-qc
    ts_in = tmp_path / 'ts_in'
    ts_dir = tmp_path / 'ts_run'
    synthetic_tapestation.write(str(ts_in))
    tapestation_qc.run(str(ts_in), outdir=str(ts_dir))

    # 3) library-quant
    lq_in = tmp_path / 'lq_in'
    lq_dir = tmp_path / 'lq_run'
    synthetic_cfx.write(str(lq_in))
    library_quant.run(
        os.path.join(ROOT, 'skills', 'library-quant', 'examples', 'synthetic', 'config.yaml'),
        export_dir=str(lq_in), outdir=str(lq_dir),
    )

    # 4) cell-count
    cc_in = tmp_path / 'cc_in'
    cc_dir = tmp_path / 'cc_run'
    synthetic_countess.write(str(cc_in))
    cell_count.run([str(cc_in)], seed_cells=2e5, outdir=str(cc_dir))

    # 5) gel-quant (with calibrated .scn image)
    gel_dir = tmp_path / 'gel_run'
    img = synthetic_gel.render().astype('<u2')
    scn_path = tmp_path / 'gel.scn'
    scn_path.write_bytes(
        b'Content-Type: image\nContent-Length: %d\nContent-Description: ImageData\r\n\r\n' % img.nbytes
        + img.tobytes()
        + b'<size_pix width="560" height="420"/><size_mm width="56" height="42" known="true"/><scanner max_value="4095"/>'
    )
    gel_quant.run(
        os.path.join(ROOT, 'skills', 'gel-quant', 'examples', 'synthetic', 'config.yaml'),
        image=str(scn_path), outdir=str(gel_dir), plots=True,
    )

    # 6) batch_qc_summary
    batch_dir = tmp_path / 'batch_run'
    batch_qc_summary.run([str(qpcr_dir), str(lq_dir), str(gel_dir)], outdir=str(batch_dir))

    cases = [
        ('qpcr-quant', qpcr_dir, True, True),
        ('tapestation-qc', ts_dir, True, True),
        ('library-quant', lq_dir, True, True),
        ('cell-count', cc_dir, True, False),
        ('gel-quant', gel_dir, True, True),
        ('batch_qc_summary', batch_dir, True, False),
    ]

    for name, rdir, expect_table, expect_png in cases:
        out_root = tmp_path / f'handoff_{name}'
        res = osi_handoff.export_run_handoffs(str(rdir), str(out_root))
        assert res['bundles'], f'{name} produced no handoff bundles'
        contracts = {b['payloadContract'] for b in res['bundles']}
        if expect_table:
            assert 'osi.table/1' in contracts, name
        if expect_png:
            assert 'osi.panel.png/1' in contracts, name

        for b in res['bundles']:
            bdir = b['bundleDir']
            # Verify 0700 dirs and 0600 files
            assert stat.S_IMODE(os.lstat(bdir).st_mode) == 0o700
            assert stat.S_IMODE(os.lstat(os.path.join(bdir, 'payload')).st_mode) == 0o700
            assert stat.S_IMODE(os.lstat(os.path.join(bdir, 'receipts')).st_mode) == 0o700
            assert stat.S_IMODE(os.lstat(b['envelopePath']).st_mode) == 0o600
            assert stat.S_IMODE(os.lstat(b['payloadPath']).st_mode) == 0o600

            # Exact RFC 8785 bytes, no trailing newline
            raw_env = open(b['envelopePath'], 'rb').read()
            assert not raw_env.endswith(b'\n')
            assert raw_env == osi_handoff.canonical_json_bytes(b['envelope'])

            # Validate against official OpenScienceInfra handoff.v2.schema.json
            _assert_schema_valid(b['envelope'])

            # Consumer routing: tables -> sigcurve, panels -> figsmith
            if b['payloadContract'] == 'osi.table/1':
                assert b['toApp'] == 'sigcurve'
            elif b['payloadContract'] == 'osi.panel.png/1':
                assert b['toApp'] == 'figsmith'

            # Verifier passes with expected consumer and fails for wrong consumer
            v = osi_handoff.verify_handoff_bundle(bdir, expected_consumer=b['toApp'])
            assert v['valid'] is True
            assert v['handoffId'] == b['handoffId']
            _skill_error('PRIVACY_DENIED', osi_handoff.verify_handoff_bundle, bdir, expected_consumer='pstash')

        # Check gel-quant calibrated PNG carries physical scale + exact IHDR dimensions
        if name == 'gel-quant':
            gel_pngs = [b for b in res['bundles'] if b['fileName'] == 'gel_annotated.png']
            assert len(gel_pngs) == 1
            cal = gel_pngs[0]['envelope']['calibration']
            with Image.open(gel_pngs[0]['payloadPath']) as im:
                pw, ph = im.size
            assert cal['status'] == 'measured'
            assert cal['umPerPx'] == 100.0
            assert cal['renderedWidthPx'] == pw and cal['renderedHeightPx'] == ph
            # gel_annotated.png is rendered with anisotropic aspect; scalar umPerExportedPx is not fabricated
            assert 'umPerExportedPx' not in cal


# ------------------------------------------------------------------ 3. PNG metadata stripping & firewall
def test_png_metadata_stripping_before_clean_sha256_and_firewall(tmp_path):
    phi_secret = b'Patient_JaneDoe_MRN8821_/Users/doctor/secret.png'
    dirty_png = _make_valid_png(
        8, 6,
        extra_chunks=[
            (b'tEXt', b'Comment\x00' + phi_secret),
            (b'iTXt', b'Author\x00\x00\x00\x00\x00' + phi_secret),
            (b'zTXt', b'Notes\x00\x00' + zlib.compress(phi_secret)),
            (b'eXIf', b'Exif\x00\x00MM\x00*' + phi_secret),
            (b'tIME', struct.pack('>HBBBBB', 2026, 12, 25, 17, 0, 0)),
        ],
    )
    assert phi_secret in dirty_png

    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir, csv_name=None, png_name='panel.png', png_bytes=dirty_png)

    bdir = tmp_path / 'bundle'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'panel.png', str(bdir))
    _assert_schema_valid(res['envelope'])

    # All 5 ancillary metadata chunks were stripped
    assert set(res['strippedPngChunks']) == {'tEXt', 'iTXt', 'zTXt', 'eXIf', 'tIME'}
    exported_bytes = open(res['payloadPath'], 'rb').read()
    assert b'MRN8821' not in exported_bytes
    assert b'JaneDoe' not in exported_bytes
    assert b'tEXt' not in exported_bytes
    assert b'eXIf' not in exported_bytes

    # cleanSha256 matches stripped PNG bytes; original dirty PNG digest preserved in provenance
    assert res['cleanSha256'] == hashlib.sha256(exported_bytes).hexdigest()
    assert res['rawSha256'] == res['cleanSha256']
    assert res['sourceSha256'] == hashlib.sha256(dirty_png).hexdigest()
    assert res['sourceSha256'] != res['cleanSha256']
    assert res['sourceSha256'] in res['envelope']['provenance']['rawInputSha256s']
    assert res['envelope']['calibration']['renderedWidthPx'] == 8
    assert res['envelope']['calibration']['renderedHeightPx'] == 6

    v = osi_handoff.verify_handoff_bundle(str(bdir), expected_consumer='figsmith')
    assert v['valid'] is True

    # Corrupt CRC-32 rejected
    bad_crc = bytearray(dirty_png)
    bad_crc[-1] ^= 0x01
    _skill_error('INVALID_ARGUMENT', osi_handoff.sanitize_png_bytes, bytes(bad_crc))

    # APNG acTL rejected
    apng = _make_valid_png(4, 4, extra_chunks=[(b'acTL', struct.pack('>II', 2, 0))])
    _skill_error('INVALID_ARGUMENT', osi_handoff.sanitize_png_bytes, apng)

    # Trailing polyglot bytes after IEND rejected
    polyglot = _make_valid_png(4, 4) + b'<script>alert(1)</script>'
    _skill_error('INVALID_ARGUMENT', osi_handoff.sanitize_png_bytes, polyglot)


def test_verifier_detects_png_ihdr_calibration_mismatch_and_unstripped_png_without_clean_sha(tmp_path):
    clean_png = _make_valid_png(4, 3)
    dirty_png = _make_valid_png(4, 3, extra_chunks=[(b'tEXt', b'Comment\x00PHI_LEAK')])
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir, csv_name=None, png_name='panel.png', png_bytes=clean_png)

    bdir = tmp_path / 'bundle'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'panel.png', str(bdir))

    # 1. Tamper renderedWidthPx in envelope (re-canonicalized) -> verifier must refuse
    env = dict(res['envelope'])
    env['calibration'] = dict(env['calibration'], renderedWidthPx=999)
    (bdir / 'envelope.json').write_bytes(osi_handoff.canonical_json_bytes(env))
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(bdir))

    # 2. Unstripped PNG payload with cleanSha256 omitted -> verifier must refuse (cannot smuggle PHI)
    env2 = dict(res['envelope'])
    env2.pop('cleanSha256', None)
    env2['sizeBytes'] = len(dirty_png)
    env2['rawSha256'] = hashlib.sha256(dirty_png).hexdigest()
    (bdir / 'payload' / 'panel.png').write_bytes(dirty_png)
    (bdir / 'envelope.json').write_bytes(osi_handoff.canonical_json_bytes(env2))
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(bdir))

    # 3. Unstripped PNG payload WITH accurate cleanSha256 (osi-core wire compat) -> accepted!
    env2['cleanSha256'] = hashlib.sha256(clean_png).hexdigest()
    (bdir / 'envelope.json').write_bytes(osi_handoff.canonical_json_bytes(env2))
    assert osi_handoff.verify_handoff_bundle(str(bdir))['cleanSha256'] == env2['cleanSha256']


# ------------------------------------------------------------------ 4. Formula injection & NaN/Inf refusal
def test_csv_formula_injection_neutralization_and_numeric_preservation(tmp_path):
    evil_csv = (
        '=HYPERLINK("http://evil"),sample,slope,note\n'
        '=CMD|\'/C calc\'!A0,S1,-3.32,+1+1\n'
        '@SUM(A1:A2),S2,+1.5e-3,-1+1\n'
        '|id,S3,0.999,"\t=EVIL()"\n'
        '"\u2003=UNICODE_WS",S4,42,"plain text"\n'
    )
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir, csv_name='metrics.csv', csv_text=evil_csv)

    bdir = tmp_path / 'bundle'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'metrics.csv', str(bdir))
    _assert_schema_valid(res['envelope'])
    assert osi_handoff.verify_handoff_bundle(str(bdir))['valid'] is True

    rows = list(csv.reader(io.StringIO(open(res['payloadPath'], encoding='utf-8').read())))
    assert rows[0][0].startswith("'")
    assert rows[1][0].startswith("'")
    assert rows[1][2] == '-3.32'       # plain negative finite number stays numeric
    assert rows[1][3].startswith("'")  # +1+1 formula neutralized
    assert rows[2][0].startswith("'")
    assert rows[2][2] == '+1.5e-3'     # plain signed sci-notation stays numeric
    assert rows[2][3].startswith("'")  # -1+1 formula neutralized
    assert rows[3][0].startswith("'")
    assert rows[3][3].startswith("'")
    assert rows[4][0].startswith("'")
    assert rows[4][3] == 'plain text'

    # Tampering payload with an unescaped formula (even with updated hashes) is refused by verifier
    bad_payload = b'sample,val\n=1+1,2\n'
    (bdir / 'payload' / 'metrics.csv').write_bytes(bad_payload)
    env = dict(res['envelope'])
    env['sizeBytes'] = len(bad_payload)
    env['rawSha256'] = env['cleanSha256'] = hashlib.sha256(bad_payload).hexdigest()
    (bdir / 'envelope.json').write_bytes(osi_handoff.canonical_json_bytes(env))
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(bdir))


@pytest.mark.parametrize('bad_token', ['NaN', 'nan', 'Inf', '-Inf', 'Infinity', '-Infinity'])
def test_csv_nan_inf_refusal(tmp_path, bad_token):
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir, csv_name='bad.csv', csv_text=f'sample,value\nS1,{bad_token}\n')
    _skill_error(
        'INVALID_ARGUMENT',
        osi_handoff.export_handoff_bundle,
        str(run_dir), 'bad.csv', str(tmp_path / 'bundle'),
    )


# ------------------------------------------------------------------ 5. summary_only & strict_offline path redaction
def test_summary_only_and_strict_offline_path_redaction(tmp_path):
    leaky_csv = (
        'sample,source_csv,uri,win_path,home_path,combo\n'
        'PatientAlpha_01,/Users/alice/patient_data/run1.csv,file:///Users/alice/x.csv,'
        'C:\\Users\\alice\\plate.xlsx,~/secret/exp1.csv,"=HYPERLINK(""/tmp/secret/a.csv"")"\n'
    )
    run_dir = tmp_path / 'run'
    _make_minimal_run(
        run_dir,
        csv_name='reads.csv',
        csv_text=leaky_csv,
        sample_handles={'a_123456789abc': 'PatientAlpha_01'},
    )

    # summary_only redacts all host paths in CSV and custom label
    b1 = tmp_path / 'bundle_summary'
    r1 = osi_handoff.export_handoff_bundle(
        str(run_dir), 'reads.csv', str(b1),
        label='Report from /Users/alice/patient_data and file:///etc/passwd',
        privacy_tier='summary_only',
    )
    _assert_schema_valid(r1['envelope'])
    assert osi_handoff.verify_handoff_bundle(str(b1))['valid'] is True

    env_text = open(r1['envelopePath'], encoding='utf-8').read()
    csv_text = open(r1['payloadPath'], encoding='utf-8').read()
    for secret in ('/Users/alice', 'patient_data', 'file://', 'C:\\Users', '~/secret', '/tmp/secret', '/etc/passwd'):
        assert secret not in env_text
        assert secret not in csv_text
    assert '[REDACTED_PATH]' in env_text
    assert '[REDACTED_PATH]' in csv_text
    # In summary_only (without anonymize_samples), sample column still has group/sample name
    assert 'PatientAlpha_01' in csv_text

    # strict_offline ALSO replaces known raw sample names from sampleHandles with opaque handles
    b2 = tmp_path / 'bundle_strict'
    r2 = osi_handoff.export_handoff_bundle(
        str(run_dir), 'reads.csv', str(b2),
        privacy_tier='strict_offline',
    )
    _assert_schema_valid(r2['envelope'])
    assert osi_handoff.verify_handoff_bundle(str(b2))['valid'] is True
    strict_csv = open(r2['payloadPath'], encoding='utf-8').read()
    assert 'PatientAlpha_01' not in strict_csv
    assert 'a_123456789abc' in strict_csv


def test_envelope_validator_rejects_path_leaks_and_non_nfc_label(tmp_path):
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir)
    bdir = tmp_path / 'bundle'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'bulk.csv', str(bdir))

    for bad_label in ('see /Users/me/x.csv', 'file:///x.csv', 'C:/x.csv', 'a\\b', '~/x', 'Cafe\u0301'):
        env = dict(res['envelope'], label=bad_label)
        with pytest.raises(ValueError):
            osi_handoff.validate_handoff_envelope(env)

    # Chained path prefixes are redacted cleanly; lone surrogates in labels fail closed
    for chained in ('///Users/alice/secret.csv', 'file:file:///Users/alice/secret.csv', '/~/secret'):
        sanitized = osi_handoff.sanitize_label(chained)
        assert sanitized == '[REDACTED_PATH]'
        assert not osi_handoff.has_absolute_path_in_str(sanitized)
    _skill_error('INVALID_ARGUMENT', osi_handoff.sanitize_label, 'bad\ud800label')


# ------------------------------------------------------------------ 6. design.v1 unit metadata
def test_design_v1_unit_metadata_and_osi_design_bundle(tmp_path):
    design_obj = {
        'schemaVersion': 'design.v1',
        'experimentalUnit': 'mouse',
        'unitVsCondition': 'nested',
        'source': 'user_confirmed',
        'samples': [
            {'sampleId': 's1', 'unitId': 'm1', 'condition': 'ctrl', 'role': 'control_baseline'},
            {'sampleId': 's2', 'unitId': 'm1', 'condition': 'ctrl', 'role': 'control_baseline', 'technicalRepOf': 's1'},
            {'sampleId': 's3', 'unitId': 'm2', 'condition': 'drug', 'role': 'test'},
        ],
    }
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir, design_cfg=design_obj)

    # Automatically propagates design summary from summary.json into provenance.designRef
    b_auto = tmp_path / 'b_auto'
    r_auto = osi_handoff.export_handoff_bundle(str(run_dir), 'bulk.csv', str(b_auto))
    _assert_schema_valid(r_auto['envelope'])
    assert r_auto['envelope']['provenance']['designRef'] == (
        'design.v1;unit=mouse;relation=nested;source=user_confirmed;nUnits=2;nSamples=3;scope=summary_only'
    )

    # Explicit --design YAML file + include_design_bundle emits osi.design/1 bundle + sha256 in designRef
    design_yaml = tmp_path / 'design.yaml'
    design_yaml.write_text(yaml.safe_dump({'design': design_obj}), encoding='utf-8')
    out_multi = tmp_path / 'multi'
    r_multi = osi_handoff.export_run_handoffs(
        str(run_dir), str(out_multi), design=str(design_yaml), include_design_bundle=True
    )
    contracts = {b['payloadContract']: b for b in r_multi['bundles']}
    assert {'osi.table/1', 'osi.design/1'} <= set(contracts)
    expected_d_sha = osi_handoff.canonical_sha256(design_obj)
    assert f'scope=validated_design_v1;sha256={expected_d_sha}' in contracts['osi.table/1']['envelope']['provenance']['designRef']
    assert osi_handoff.verify_handoff_bundle(contracts['osi.design/1']['bundleDir'])['valid'] is True

    if os.path.isfile(OSI_DESIGN_SCHEMA_PATH):
        d_schema = json.load(open(OSI_DESIGN_SCHEMA_PATH, encoding='utf-8'))
        d_payload = json.loads(open(contracts['osi.design/1']['payloadPath'], encoding='utf-8').read())
        jsonschema.Draft202012Validator(d_schema).validate(d_payload)

    # Crossed conflict in design is refused fail-closed
    bad_design = dict(design_obj, samples=[
        {'sampleId': 's1', 'unitId': 'm1', 'condition': 'ctrl', 'role': 'control_baseline'},
        {'sampleId': 's2', 'unitId': 'm1', 'condition': 'drug', 'role': 'test'},
    ])
    _skill_error(
        'DESIGN_CROSSED_CONFLICT',
        osi_handoff.export_handoff_bundle,
        str(run_dir), 'bulk.csv', str(tmp_path / 'b_bad_design'), design=bad_design,
    )


# ------------------------------------------------------------------ 7. qc.auto == "failed" refusal & override
def test_failed_qc_refusal_and_allow_failed_qc_provenance(tmp_path):
    run_dir = tmp_path / 'failed_run'
    env = _make_minimal_run(run_dir, qc_auto='failed')

    # Refused by default before creating output directory
    out_refused = tmp_path / 'should_not_exist'
    _skill_error('QC_FAILED_REFUSED', osi_handoff.export_run_handoffs, str(run_dir), str(out_refused))
    assert not out_refused.exists()

    # Allowed when allow_failed_qc=True, tamper-evidently recorded in provenance.runId and label
    out_override = tmp_path / 'override_out'
    res = osi_handoff.export_run_handoffs(str(run_dir), str(out_override), allow_failed_qc=True)
    assert res['allowFailedQc'] is True
    b = res['bundles'][0]
    assert b['qcOverrideRecorded'] is True
    assert b['envelope']['provenance']['runId'] == f"{env['runId']}#qc_override=allow_failed_qc"
    assert b['envelope']['label'].startswith('[QC-FAILED-OVERRIDE] ')
    _assert_schema_valid(b['envelope'])
    assert osi_handoff.verify_handoff_bundle(b['bundleDir'])['valid'] is True

    # Real batch_qc_summary run with qc.auto == "failed" (due to an invalid member envelope)
    bad_member = tmp_path / 'bad_member'
    bad_member.mkdir()
    (bad_member / 'run.osi.json').write_text('{"schemaVersion":"envelope.v1","broken":true}\n', encoding='utf-8')
    failed_batch = tmp_path / 'failed_batch'
    batch_qc_summary.run([str(bad_member)], outdir=str(failed_batch))
    _skill_error('QC_FAILED_REFUSED', osi_handoff.export_run_handoffs, str(failed_batch), str(tmp_path / 'fb_refused'))
    fb_ok = osi_handoff.export_run_handoffs(str(failed_batch), str(tmp_path / 'fb_allowed'), allow_failed_qc=True)
    assert fb_ok['allowFailedQc'] is True
    assert fb_ok['bundles'][0]['qcOverrideRecorded'] is True
    _assert_schema_valid(fb_ok['bundles'][0]['envelope'])
    assert osi_handoff.verify_handoff_bundle(fb_ok['bundles'][0]['bundleDir'])['valid'] is True


def test_isotropic_gel_scale_and_all_or_nothing_multi_export(tmp_path):
    # Isotropic gel_annotated_scale carries scalar umPerExportedPx
    run_dir = tmp_path / 'iso_gel'
    _make_minimal_run(run_dir, tool='gel_quant', csv_name=None, png_name='gel_annotated.png', png_bytes=_make_valid_png(10, 8))
    env = json.loads((run_dir / 'run.osi.json').read_text(encoding='utf-8'))
    env['calibration'] = {'status': 'measured', 'umPerPx': 50.0, 'source': 'user_confirmed'}
    osi_run.validate_envelope(env)
    osi_run.dump(env, str(run_dir / 'run.osi.json'))
    sdoc = json.loads((run_dir / 'summary.json').read_text(encoding='utf-8'))
    sdoc['gel_annotated_scale'] = {'umPerExportedPx': {'x': 25.0, 'y': 25.0}, 'renderedWidthPx': 10, 'renderedHeightPx': 8}
    osi_run.dump(sdoc, str(run_dir / 'summary.json'))

    b_iso = tmp_path / 'b_iso'
    r_iso = osi_handoff.export_handoff_bundle(str(run_dir), 'gel_annotated.png', str(b_iso))
    _assert_schema_valid(r_iso['envelope'])
    assert r_iso['envelope']['calibration']['umPerExportedPx'] == 25.0
    assert osi_handoff.verify_handoff_bundle(str(b_iso))['valid'] is True

    # All-or-nothing: 1 valid CSV + 1 corrupt PNG -> fails closed with zero partial bundles written
    mixed_dir = tmp_path / 'mixed_run'
    _make_minimal_run(mixed_dir, csv_name='ok.csv', png_name='corrupt.png', png_bytes=b'NOT_A_PNG')
    out_atomic = tmp_path / 'atomic_out'
    _skill_error('INVALID_ARGUMENT', osi_handoff.export_run_handoffs, str(mixed_dir), str(out_atomic))
    assert not out_atomic.exists()


# ------------------------------------------------------------------ 8. Symlink & FIFO refusal
def test_symlink_and_fifo_refusal_on_export_and_verify(tmp_path):
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir)

    # Symlinked run_dir
    sym_run = tmp_path / 'sym_run'
    sym_run.symlink_to(run_dir)
    _skill_error('INVALID_ARGUMENT', osi_handoff.export_run_handoffs, str(sym_run), str(tmp_path / 'o1'))

    # Symlinked outdir
    real_out = tmp_path / 'real_out'
    real_out.mkdir()
    sym_out = tmp_path / 'sym_out'
    sym_out.symlink_to(real_out)
    _skill_error('INVALID_ARGUMENT', osi_handoff.export_run_handoffs, str(run_dir), str(sym_out))

    # Symlinked CSV inside run_dir
    run_sym_csv = tmp_path / 'run_sym_csv'
    _make_minimal_run(run_sym_csv)
    secret = tmp_path / 'secret.csv'
    secret.write_text('a,b\n1,2\n', encoding='utf-8')
    (run_sym_csv / 'bulk.csv').unlink()
    (run_sym_csv / 'bulk.csv').symlink_to(secret)
    _skill_error('INVALID_ARGUMENT', osi_handoff.export_run_handoffs, str(run_sym_csv), str(tmp_path / 'o2'))

    # Symlinked run.osi.json
    run_sym_env = tmp_path / 'run_sym_env'
    _make_minimal_run(run_sym_env)
    real_env = tmp_path / 'real.osi.json'
    real_env.write_bytes((run_sym_env / 'run.osi.json').read_bytes())
    (run_sym_env / 'run.osi.json').unlink()
    (run_sym_env / 'run.osi.json').symlink_to(real_env)
    _skill_error('INVALID_ARGUMENT', osi_handoff.export_run_handoffs, str(run_sym_env), str(tmp_path / 'o3'))

    # POSIX FIFO at CSV payload and at run.osi.json -> refused immediately without blocking
    run_fifo = tmp_path / 'run_fifo'
    _make_minimal_run(run_fifo)
    (run_fifo / 'bulk.csv').unlink()
    os.mkfifo(run_fifo / 'bulk.csv')
    _skill_error('INVALID_ARGUMENT', osi_handoff.export_handoff_bundle, str(run_fifo), 'bulk.csv', str(tmp_path / 'o4'))

    # Build a valid bundle, then attack verify_handoff_bundle with symlinks and FIFOs
    bdir = tmp_path / 'valid_bundle'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'bulk.csv', str(bdir))

    # Symlinked bundle_dir
    sym_bdir = tmp_path / 'sym_bundle'
    sym_bdir.symlink_to(bdir)
    _skill_error('INVALID_ARGUMENT', osi_handoff.verify_handoff_bundle, str(sym_bdir))

    # Symlinked payload file inside bundle
    b_sym_p = tmp_path / 'b_sym_p'
    osi_handoff.export_handoff_bundle(str(run_dir), 'bulk.csv', str(b_sym_p))
    (b_sym_p / 'payload' / 'bulk.csv').unlink()
    (b_sym_p / 'payload' / 'bulk.csv').symlink_to(res['payloadPath'])
    _skill_error('INVALID_ARGUMENT', osi_handoff.verify_handoff_bundle, str(b_sym_p))

    # FIFO at envelope.json
    b_fifo = tmp_path / 'b_fifo'
    osi_handoff.export_handoff_bundle(str(run_dir), 'bulk.csv', str(b_fifo))
    (b_fifo / 'envelope.json').unlink()
    os.mkfifo(b_fifo / 'envelope.json')
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(b_fifo))

    # Symlinked receipts/ dir
    b_sym_r = tmp_path / 'b_sym_r'
    osi_handoff.export_handoff_bundle(str(run_dir), 'bulk.csv', str(b_sym_r))
    (b_sym_r / 'receipts').rmdir()
    (b_sym_r / 'receipts').symlink_to(real_out)
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(b_sym_r))


# ------------------------------------------------------------------ 9. Tamper detection & immutability
def test_tamper_detection_noncanonical_and_immutability(tmp_path):
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir)
    bdir = tmp_path / 'bundle'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'bulk.csv', str(bdir))

    # Immutability: publishing again to the same bundle_dir is refused
    _skill_error('INVALID_ARGUMENT', osi_handoff.export_handoff_bundle, str(run_dir), 'bulk.csv', str(bdir))

    orig_env_bytes = (bdir / 'envelope.json').read_bytes()
    orig_payload_bytes = (bdir / 'payload' / 'bulk.csv').read_bytes()

    # 1. Flip one byte in payload -> HANDOFF_TAMPERED
    (bdir / 'payload' / 'bulk.csv').write_bytes(orig_payload_bytes.replace(b'12.5', b'12.6'))
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(bdir))
    (bdir / 'payload' / 'bulk.csv').write_bytes(orig_payload_bytes)

    # 2. Extra smuggled file inside payload/ -> HANDOFF_TAMPERED
    (bdir / 'payload' / 'extra.csv').write_text('a,b\n1,2\n', encoding='utf-8')
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(bdir))
    (bdir / 'payload' / 'extra.csv').unlink()

    # 3. Pretty-printed envelope.json -> NONCANONICAL_MANIFEST
    (bdir / 'envelope.json').write_text(json.dumps(res['envelope'], indent=2), encoding='utf-8')
    _skill_error('NONCANONICAL_MANIFEST', osi_handoff.verify_handoff_bundle, str(bdir))

    # 4. Trailing newline on envelope.json -> NONCANONICAL_MANIFEST
    (bdir / 'envelope.json').write_bytes(orig_env_bytes + b'\n')
    _skill_error('NONCANONICAL_MANIFEST', osi_handoff.verify_handoff_bundle, str(bdir))

    # 5. Non-canonical float (7.0 instead of 7) -> NONCANONICAL_MANIFEST
    noncanon = orig_env_bytes.replace(b'"fontFloorPt":7', b'"fontFloorPt":7.0')
    assert noncanon != orig_env_bytes
    (bdir / 'envelope.json').write_bytes(noncanon)
    _skill_error('NONCANONICAL_MANIFEST', osi_handoff.verify_handoff_bundle, str(bdir))

    # 6. Unknown property in envelope.json -> HANDOFF_SCHEMA_INVALID
    bad_schema = dict(res['envelope'], unknownField=1)
    (bdir / 'envelope.json').write_bytes(osi_handoff.canonical_json_bytes(bad_schema))
    _skill_error('HANDOFF_SCHEMA_INVALID', osi_handoff.verify_handoff_bundle, str(bdir))

    # 7. Duplicate JSON keys or NaN in envelope.json -> INVALID_ARGUMENT
    (bdir / 'envelope.json').write_bytes(b'{"a":1,"a":2}')
    _skill_error('INVALID_ARGUMENT', osi_handoff.verify_handoff_bundle, str(bdir))
    (bdir / 'envelope.json').write_bytes(b'{"sizeBytes":NaN}')
    _skill_error('INVALID_ARGUMENT', osi_handoff.verify_handoff_bundle, str(bdir))

    # Restoring original bytes passes cleanly
    (bdir / 'envelope.json').write_bytes(orig_env_bytes)
    assert osi_handoff.verify_handoff_bundle(str(bdir))['valid'] is True


# ------------------------------------------------------------------ 10. CLI subcommand E2E
def test_cli_export_handoff_and_verify(tmp_path):
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir, png_name='panel.png', png_bytes=_make_valid_png(6, 5))
    out_dir = tmp_path / 'out'
    env = {**os.environ, 'PYTHONPATH': ROOT}

    # Export multi-bundle via `python3 -m lab_skills export_handoff`
    p = subprocess.run(
        [sys.executable, '-m', 'lab_skills', 'export_handoff', str(run_dir), '--outdir', str(out_dir), '--json'],
        capture_output=True, text=True, env=env,
    )
    assert p.returncode == 0, p.stderr
    data = json.loads(p.stdout)
    assert len(data['bundles']) == 2
    by_contract = {b['payloadContract']: b for b in data['bundles']}
    assert set(by_contract) == {'osi.table/1', 'osi.panel.png/1'}

    # Verify each bundle via CLI (`export-handoff` hyphenated subcommand alias)
    for b in data['bundles']:
        bpath = out_dir / b['handoffId']
        pv = subprocess.run(
            [sys.executable, '-m', 'lab_skills', 'export-handoff', '--verify', str(bpath), '--consumer', b['toApp'], '--json'],
            capture_output=True, text=True, env=env,
        )
        assert pv.returncode == 0, pv.stderr
        vdata = json.loads(pv.stdout)
        assert vdata['valid'] is True and vdata['handoffId'] == b['handoffId']

    # Failed QC CLI returns exit code 1 with single-line JSON error
    failed_dir = tmp_path / 'failed_run'
    _make_minimal_run(failed_dir, qc_auto='failed')
    pf = subprocess.run(
        [sys.executable, '-m', 'lab_skills', 'export_handoff', str(failed_dir), '--outdir', str(tmp_path / 'fail_out')],
        capture_output=True, text=True, env=env,
    )
    assert pf.returncode == 1
    assert len(pf.stderr.splitlines()) == 1
    assert json.loads(pf.stderr)['code'] == 'QC_FAILED_REFUSED'

    # With --allow-failed-qc and --flat on single payload -> succeeds
    flat_bundle = tmp_path / 'flat_failed_bundle'
    pf_ok = subprocess.run(
        [
            sys.executable, '-m', 'lab_skills', 'export_handoff', str(failed_dir),
            '--outdir', str(flat_bundle), '--payload', 'bulk.csv', '--flat', '--allow-failed-qc', '--json',
        ],
        capture_output=True, text=True, env=env,
    )
    assert pf_ok.returncode == 0, pf_ok.stderr
    assert json.loads(pf_ok.stdout)['bundles'][0]['qcOverrideRecorded'] is True
    assert osi_handoff.verify_handoff_bundle(str(flat_bundle))['valid'] is True


# ------------------------------------------------------------------ 11. Gate A Prosecutor P0/P1 regressions
def test_p0_svg_contract_fails_closed_on_verify_even_with_forged_clean_sha(tmp_path):
    """P0 regression: forged osi.panel.svg/1 or osi.panel.svg-raster/1 XSS bundles must NEVER verify as valid."""
    xss_svg = b'<svg xmlns="http://www.w3.org/2000/svg"><script>alert(1)</script></svg>'
    raw_sha = hashlib.sha256(xss_svg).hexdigest()
    for contract in ('osi.panel.svg/1', 'osi.panel.svg-raster/1'):
        bdir = tmp_path / f'svg_bundle_{contract.replace("/", "_").replace(".", "_")}'
        (bdir / 'payload').mkdir(parents=True)
        (bdir / 'receipts').mkdir(parents=True)
        (bdir / 'payload' / 'panel.svg').write_bytes(xss_svg)
        env = {
            'schemaVersion': 'osi-handoff-v2',
            'handoffId': '11111111-1111-4111-8111-111111111111',
            'fromApp': 'lab-skills',
            'toApp': 'figsmith',
            'payloadContract': contract,
            'mimeType': 'image/svg+xml',
            'label': 'forged svg',
            'artifactId': osi_run.uuid7(),
            'fileName': 'panel.svg',
            'sizeBytes': len(xss_svg),
            'rawSha256': raw_sha,
            'cleanSha256': '0' * 64,
            'provenance': {'sourceSha256': raw_sha, 'rawInputSha256s': [raw_sha]},
            'createdAtIso': '2026-12-25T17:00:00Z',
        }
        (bdir / 'envelope.json').write_bytes(osi_handoff.canonical_json_bytes(env))
        _skill_error('UNSUPPORTED_CONTRACT', osi_handoff.verify_handoff_bundle, str(bdir))


def test_p1_export_handoff_bundle_confines_absolute_payload_to_run_dir(tmp_path):
    """P1 regression: export_handoff_bundle must refuse absolute payload_file outside run_dir."""
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir)
    outside = tmp_path / 'outside_secret.csv'
    outside.write_text('secret,val\npatient,1\n', encoding='utf-8')
    sub_dir = run_dir / 'nested'
    sub_dir.mkdir()
    nested = sub_dir / 'sub.csv'
    nested.write_text('a,b\n1,2\n', encoding='utf-8')

    # Outside host file refused
    _skill_error(
        'INVALID_ARGUMENT',
        osi_handoff.export_handoff_bundle,
        str(run_dir), str(outside), str(tmp_path / 'b_out'),
    )
    # Nested subdirectory file refused
    _skill_error(
        'INVALID_ARGUMENT',
        osi_handoff.export_handoff_bundle,
        str(run_dir), str(nested), str(tmp_path / 'b_nested'),
    )
    # Absolute path pointing directly to a regular file inside run_dir is allowed
    ok = osi_handoff.export_handoff_bundle(str(run_dir), str(run_dir / 'bulk.csv'), str(tmp_path / 'b_ok'))
    assert osi_handoff.verify_handoff_bundle(ok['bundleDir'])['valid'] is True


def test_p1_c1_control_chars_unexpected_top_files_and_capped_size_read(tmp_path):
    """P1 regression: C1 control chars (U+0080..U+009F) stripped/rejected; unexpected top-level files
    and oversized payload-vs-sizeBytes mismatches rejected cleanly."""
    # C1 controls stripped by sanitize_label and rejected by validate_handoff_envelope
    assert osi_handoff.sanitize_label('Panel\u0085A\u009fB') == 'PanelAB'

    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir)
    bdir = tmp_path / 'bundle'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'bulk.csv', str(bdir))

    for bad_c1 in ('Panel\u0085A', 'Panel\u0080A', 'Panel\u009fA'):
        with pytest.raises(ValueError, match='control-char-free'):
            osi_handoff.validate_handoff_envelope(dict(res['envelope'], label=bad_c1))
        with pytest.raises(ValueError, match='invalid fileName'):
            osi_handoff.validate_handoff_envelope(dict(res['envelope'], fileName=f'{bad_c1}.csv'))

    # Unexpected top-level file in bundle_dir rejected
    (bdir / 'rogue.txt').write_text('smuggled', encoding='utf-8')
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(bdir))
    (bdir / 'rogue.txt').unlink()

    # Oversized payload file vs small sizeBytes fails immediately on stat_size check without reading 512 MiB
    orig_payload = (bdir / 'payload' / 'bulk.csv').read_bytes()
    (bdir / 'payload' / 'bulk.csv').write_bytes(orig_payload + b'X' * 1024)
    _skill_error('HANDOFF_TAMPERED', osi_handoff.verify_handoff_bundle, str(bdir))
    (bdir / 'payload' / 'bulk.csv').write_bytes(orig_payload)

    assert osi_handoff.verify_handoff_bundle(str(bdir))['valid'] is True


# ------------------------------------------------------------------ 12. Loop 12 (loop_14_rev-platform) P1 regressions
def test_loop12_p1_1_strict_offline_anonymizes_headers_and_substrings(tmp_path):
    wide_csv = (
        'sample,JaneDoe_MRN123,Patient_01_rep2,notes\n'
        'JaneDoe_MRN123,1.5,2.0,"Lane 1: JaneDoe_MRN123 vs Patient_01_rep2"\n'
        'S10,3.0,4.0,"Batch S10 and S1 note"\n'
    )
    run_dir = tmp_path / 'run'
    _make_minimal_run(
        run_dir,
        csv_name='wide.csv',
        csv_text=wide_csv,
        sample_handles={
            'a_111111111111': 'JaneDoe_MRN123',
            'a_222222222222': 'Patient_01',
            'a_333333333333': 'Patient_01_rep2',
            'a_444444444444': 'S1',
        },
    )
    bdir = tmp_path / 'bundle_strict_wide'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'wide.csv', str(bdir), privacy_tier='strict_offline')
    assert osi_handoff.verify_handoff_bundle(str(bdir))['valid'] is True
    out_csv = open(res['payloadPath'], encoding='utf-8').read()
    assert 'JaneDoe_MRN123' not in out_csv
    assert 'Patient_01_rep2' not in out_csv
    assert 'Patient_01' not in out_csv
    assert 'a_111111111111' in out_csv
    assert 'a_333333333333' in out_csv
    # Boundary-aware replacement does NOT corrupt S10 when anonymizing S1
    assert 'S10' in out_csv
    assert 'Batch S10 and a_444444444444 note' in out_csv


def test_loop12_p1_2_non_whitespace_path_redaction_and_unit_preservation(tmp_path):
    # Non-whitespace delimiters |=<{ caught in both has_absolute_path_in_str and redact_paths_in_text
    for leaky in (
        'src=/Users/victim/a.csv',
        'x|/Users/victim/secret.csv',
        '</Users/victim/secret.csv>',
        '{/home/alice/x.csv}',
    ):
        assert osi_handoff.has_absolute_path_in_str(leaky) is True
        redacted = osi_handoff.redact_paths_in_text(leaky)
        assert 'victim' not in redacted and 'alice' not in redacted
        assert '[REDACTED_PATH]' in redacted

    # Scientific units with /mL, /uL, /cm2, /well stay intact in CSVs
    csv_in = (
        'metric,unit,note\n'
        'cell_density,cells /mL,"x|/Users/victim/secret.csv"\n'
        'dna_conc,ng /uL,"src=/tmp/secret/run1.csv"\n'
        'seeding,cells /cm2,"</etc/passwd>"\n'
        'copies,copies /well,"{/var/data/plate.csv}"\n'
    )
    run_dir = tmp_path / 'run'
    _make_minimal_run(run_dir, csv_name='units.csv', csv_text=csv_in)
    bdir = tmp_path / 'bundle_units'
    res = osi_handoff.export_handoff_bundle(str(run_dir), 'units.csv', str(bdir))
    assert osi_handoff.verify_handoff_bundle(str(bdir))['valid'] is True

    out_csv = open(res['payloadPath'], encoding='utf-8').read()
    for unit in ('cells /mL', 'ng /uL', 'cells /cm2', 'copies /well'):
        assert unit in out_csv
    for leaked in ('/Users/victim', '/tmp/secret', '/etc/passwd', '/var/data'):
        assert leaked not in out_csv

    # Verifier rejects tampered CSV smuggling a pipe-delimited host path
    tampered = b'metric,note\nx,"a|/Users/victim/secret.csv"\n'
    (bdir / 'payload' / 'units.csv').write_bytes(tampered)
    env = dict(res['envelope'], sizeBytes=len(tampered),
               rawSha256=hashlib.sha256(tampered).hexdigest(),
               cleanSha256=hashlib.sha256(tampered).hexdigest())
    (bdir / 'envelope.json').write_bytes(osi_handoff.canonical_json_bytes(env))
    _skill_error('PRIVACY_VIOLATION', osi_handoff.verify_handoff_bundle, str(bdir))


def test_loop12_p1_3_rfc8785_int_bounds_csv_overflow_design_dedup_and_bound_cal(tmp_path):
    # 1. RFC 8785 integer safe-range enforcement (rejects 10**21 and 2**53, allows ±(2**53 - 1))
    assert osi_handoff.canonical_json_rfc8785((1 << 53) - 1) == '9007199254740991'
    assert osi_handoff.canonical_json_rfc8785(-((1 << 53) - 1)) == '-9007199254740991'
    for bad_int in (10 ** 21, -(10 ** 21), 1 << 53, -(1 << 53)):
        with pytest.raises(ValueError, match='safe range'):
            osi_handoff.canonical_json_rfc8785(bad_int)

    # 2. CSV float overflow tokens (1e999, -1e500, +1e309) refused on export AND verify
    for bad_num in ('1e999', '-1e500', '+1e309'):
        rdir = tmp_path / f'ovf_{bad_num.replace("+", "p").replace("-", "m")}'
        _make_minimal_run(rdir, csv_name='ovf.csv', csv_text=f'col\n{bad_num}\n')
        _skill_error(
            'INVALID_ARGUMENT',
            osi_handoff.export_handoff_bundle,
            str(rdir), 'ovf.csv', str(tmp_path / f'b_{bad_num}'),
        )

    # 3. No duplicate design.v1.json bundle when payloads=['design.v1.json'] & payload_contract='osi.design/1'
    design_obj = {
        'schemaVersion': 'design.v1',
        'experimentalUnit': 'mouse',
        'unitVsCondition': 'nested',
        'source': 'user_confirmed',
        'samples': [
            {'sampleId': 's1', 'unitId': 'm1', 'condition': 'ctrl', 'role': 'control_baseline'},
            {'sampleId': 's2', 'unitId': 'm2', 'condition': 'drug', 'role': 'test'},
        ],
    }
    r_des = tmp_path / 'run_design_dedup'
    _make_minimal_run(r_des)
    (r_des / 'design.v1.json').write_bytes(osi_handoff.canonical_json_bytes(design_obj))
    flat_des = tmp_path / 'flat_design_bundle'
    res_des = osi_handoff.export_run_handoffs(
        str(r_des), str(flat_des), payloads=['design.v1.json'], payload_contract='osi.design/1', flat=True
    )
    assert len(res_des['bundles']) == 1
    assert osi_handoff.verify_handoff_bundle(str(flat_des))['valid'] is True

    # 4. calibration.status='bound' requires positive umPerPx (rejects null)
    b_cal = tmp_path / 'b_cal'
    res_cal = osi_handoff.export_handoff_bundle(str(r_des), 'bulk.csv', str(b_cal))
    with pytest.raises(ValueError, match='calibration.status=bound requires positive umPerPx'):
        osi_handoff.validate_handoff_envelope(
            dict(res_cal['envelope'], calibration={'status': 'bound', 'umPerPx': None})
        )
    osi_handoff.validate_handoff_envelope(
        dict(res_cal['envelope'], calibration={'status': 'bound', 'umPerPx': 1.25})
    )


def test_loop12_p1_4_qc_override_surfaced_summary_design_validated_and_atomic_lock(tmp_path):
    # 1. verify_handoff_bundle surfaces qcOverrideRecorded=False on passing run and True on override run
    pass_run = tmp_path / 'pass_run'
    _make_minimal_run(pass_run, qc_auto='pass')
    b_pass = tmp_path / 'b_pass'
    osi_handoff.export_handoff_bundle(str(pass_run), 'bulk.csv', str(b_pass))
    assert osi_handoff.verify_handoff_bundle(str(b_pass))['qcOverrideRecorded'] is False

    fail_run = tmp_path / 'fail_run'
    _make_minimal_run(fail_run, qc_auto='failed')
    b_fail = tmp_path / 'b_fail'
    osi_handoff.export_handoff_bundle(str(fail_run), 'bulk.csv', str(b_fail), allow_failed_qc=True)
    v_fail = osi_handoff.verify_handoff_bundle(str(b_fail))
    assert v_fail['valid'] is True and v_fail['qcOverrideRecorded'] is True

    # 2. Malformed summary.json['design'] fails closed (nSamples < nUnits or unknown key)
    bad_sd_run = tmp_path / 'bad_sd_run'
    _make_minimal_run(bad_sd_run)
    sdoc = json.loads((bad_sd_run / 'summary.json').read_text(encoding='utf-8'))
    sdoc['design'] = {
        'experimentalUnit': 'mouse', 'unitVsCondition': 'nested',
        'source': 'user_confirmed', 'nUnits': 5, 'nSamples': 2,
    }
    osi_run.dump(sdoc, str(bad_sd_run / 'summary.json'))
    _skill_error(
        'INVALID_ARGUMENT',
        osi_handoff.export_handoff_bundle,
        str(bad_sd_run), 'bulk.csv', str(tmp_path / 'b_bad_sd'),
    )

    # 3. _publish_bundle_atomic refuses pre-existing empty destination dir AND symlinked publish lock
    empty_dest = tmp_path / 'empty_dest'
    empty_dest.mkdir()
    _skill_error(
        'INVALID_ARGUMENT',
        osi_handoff.export_handoff_bundle,
        str(pass_run), 'bulk.csv', str(empty_dest),
    )

    lock_parent = tmp_path / 'lock_attack'
    lock_parent.mkdir()
    target_file = tmp_path / 'victim.txt'
    target_file.write_text('keep', encoding='utf-8')
    (lock_parent / '.handoff-publish.lock').symlink_to(target_file)
    _skill_error(
        'INVALID_ARGUMENT',
        osi_handoff.export_handoff_bundle,
        str(pass_run), 'bulk.csv', str(lock_parent / 'bundle_locked'),
    )
    assert target_file.read_text(encoding='utf-8') == 'keep'


def test_loop12_ci_workflow_and_security_md():
    sec_path = os.path.join(ROOT, 'SECURITY.md')
    ci_path = os.path.join(ROOT, '.github', 'workflows', 'ci.yml')
    assert os.path.isfile(sec_path)
    assert os.path.isfile(ci_path)
    ci_doc = yaml.safe_load(open(ci_path, encoding='utf-8'))
    assert ci_doc['permissions'] == {'contents': 'read'}
    for job in ci_doc['jobs'].values():
        for step in job.get('steps', []):
            if 'run' in step:
                assert '${{' not in step['run']
