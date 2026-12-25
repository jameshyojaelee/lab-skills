#!/usr/bin/env python3
"""Deterministic Reproducibility Provenance Manifest (repro_manifest.v1) for lab-skills.

    python3 -m lab_skills repro_manifest PATH [PATH ...] [--inputs PATH ...] [--outdir DIR]
    python3 -m lab_skills repro_manifest --verify MANIFEST.json [PATH ...] [--inputs PATH ...]

Computes content-addressed SHA-256 digests of all input CSV/TIFF/SCN/YAML/Excel/JSON files
(refusing symlinks, dangling symlinks, FIFOs, sockets, and device nodes via O_NOFOLLOW),
records Python and runtime package versions, LABSTYLE_STRICT enforcement status,
calibration provenance (measured vs bound vs uncalibrated/refused), discovered run envelopes,
and output artifact digests into a schema-closed `repro_manifest.v1` JSON (`repro_manifest.json`,
written atomically with 0600 permissions).
"""
import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import re
import stat
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import osi_run
from osi_run import SkillError

SCHEMA_VERSION = 'repro_manifest.v1'
MANIFEST_FILENAME = 'repro_manifest.json'

TRACKED_PACKAGES = (
    'lab-skills',
    'matplotlib',
    'numpy',
    'openpyxl',
    'pandas',
    'Pillow',
    'PyYAML',
    'scipy',
    'xlrd',
)

INPUT_EXTENSIONS = {
    '.csv': 'csv',
    '.tsv': 'csv',
    '.tif': 'tiff',
    '.tiff': 'tiff',
    '.scn': 'scn',
    '.yaml': 'yaml',
    '.yml': 'yaml',
    '.xls': 'excel',
    '.xlsx': 'excel',
    '.json': 'json',
}

INPUT_FORMATS = ('csv', 'tiff', 'scn', 'yaml', 'excel', 'json', 'other')
INPUT_SOURCES = ('disk_verified', 'run_record')
OUTPUT_ROLES = ('envelope', 'summary', 'table', 'figure', 'caption', 'other')
CAL_SUMMARY_STATUSES = ('measured', 'bound', 'uncalibrated', 'mixed', 'refused')
CAL_CLASSIFICATIONS = ('measured', 'bound', 'uncalibrated', 'refused_non_image')
LABSTYLE_STATUSES = ('enforced', 'disabled')

NON_IMAGE_TABULAR_TOOLS = frozenset({
    'qpcr_quant',
    'library_quant',
    'library_cq_qc',
    'tapestation_qc',
    'cell_count',
    'cell_count_timecourse',
    'batch_qc_summary',
})

LOCAL_SUMMARY_FILENAMES = (
    'summary.json',
    'qc.json',
    'recount_summary.json',
    'provenance.json',
    'batch_qc.json',
)

ENVELOPE_FILENAMES = ('run.osi.json', 'batch.osi.json')
SCN_NUM_RE = rb'([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)'
PACKAGE_NAME_RE = re.compile(r'^[A-Za-z0-9_.-]+$')
MAX_SCN_PROBE_BYTES = 256 * 1024

ALLOWED_MANIFEST_KEYS = frozenset({
    'schemaVersion',
    'app',
    'manifestDigest',
    'environment',
    'calibration',
    'inputs',
    'runs',
    'outputs',
})
ALLOWED_ENV_KEYS = frozenset({
    'pythonVersion',
    'pythonImplementation',
    'platform',
    'labSkillsVersion',
    'packages',
    'labstyleStrict',
})
ALLOWED_LABSTYLE_KEYS = frozenset({'envValue', 'enforced', 'status'})
ALLOWED_CAL_TOP_KEYS = frozenset({'summaryStatus', 'counts', 'records'})
ALLOWED_CAL_COUNT_KEYS = frozenset({'measured', 'bound', 'uncalibrated', 'refused'})
ALLOWED_CAL_REC_KEYS = frozenset({
    'target', 'tool', 'status', 'isCalibrated', 'classification',
    'umPerPx', 'source', 'originalUnit', 'missingReason',
})
ALLOWED_INPUT_KEYS = frozenset({'name', 'format', 'mediaType', 'sha256', 'sizeBytes', 'source', 'runLabel'})
ALLOWED_RUN_KEYS = frozenset({
    'runLabel', 'runId', 'app', 'tool', 'studyState', 'attemptIndex',
    'qcAuto', 'calibrationStatus', 'calibrationClassification', 'umPerPx', 'envelopeSha256',
})
ALLOWED_OUTPUT_KEYS = frozenset({'name', 'mediaType', 'sha256', 'sizeBytes', 'role', 'runLabel'})


def classify_input_format(filename):
    ext = os.path.splitext(str(filename))[1].lower()
    return INPUT_EXTENSIONS.get(ext, 'other')


def classify_output_role(filename):
    base = os.path.basename(str(filename))
    low = base.lower()
    if base in ENVELOPE_FILENAMES or low.endswith('.osi.json'):
        return 'envelope'
    if base in LOCAL_SUMMARY_FILENAMES:
        return 'summary'
    if low.endswith('.caption.txt'):
        return 'caption'
    if low.endswith(('.pdf', '.png', '.svg')):
        return 'figure'
    if low.endswith(('.csv', '.tsv')):
        return 'table'
    return 'other'


def classify_calibration(cal_dict, tool=None, has_calibrated_same_tool=False):
    """Classify an envelope/image calibration record into ('measured'|'bound'|'uncalibrated'|'refused_non_image')."""
    status = cal_dict.get('status', 'refused')
    if status == 'measured':
        return 'measured'
    if status == 'bound':
        return 'bound'
    missing_reason = cal_dict.get('missingReason')
    is_non_image = (
        tool in NON_IMAGE_TABULAR_TOOLS
        and missing_reason == 'no image scale in this analysis'
        and not has_calibrated_same_tool
    )
    return 'refused_non_image' if is_non_image else 'uncalibrated'


def _safe_rel_label(rel_path):
    norm = str(rel_path).replace('\\', '/').strip('/')
    if not norm or norm == '.':
        raise SkillError('INVALID_ARGUMENT', 'empty relative artifact name')
    parts = norm.split('/')
    if any(p in ('', '.', '..') for p in parts):
        raise SkillError('INVALID_ARGUMENT', f'invalid relative artifact name: {norm!r}')
    return norm


def _collect_environment():
    packages = {}
    ls_ver = None
    for pkg in TRACKED_PACKAGES:
        try:
            ver = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            ver = None
        packages[pkg] = ver
        if pkg == 'lab-skills':
            ls_ver = ver
    if not ls_ver:
        try:
            import lab_skills as _ls
            ls_ver = getattr(_ls, '__version__', '0.1.0')
            packages['lab-skills'] = ls_ver
        except Exception:
            ls_ver = '0.1.0'
            packages['lab-skills'] = ls_ver

    raw_strict = os.environ.get('LABSTYLE_STRICT', '')
    enforced = raw_strict.strip() == '1'
    plat = f'{sys.platform}-{platform.machine() or "unknown"}'
    return dict(
        pythonVersion=platform.python_version(),
        pythonImplementation=platform.python_implementation(),
        platform=plat,
        labSkillsVersion=ls_ver,
        packages={k: packages[k] for k in sorted(packages)},
        labstyleStrict=dict(
            envValue=raw_strict[:64],
            enforced=enforced,
            status='enforced' if enforced else 'disabled',
        ),
    )


def compute_manifest_digest(doc):
    """Compute deterministic SHA-256 over canonical sorted-key JSON of the manifest body (excluding manifestDigest)."""
    body = {k: v for k, v in doc.items() if k != 'manifestDigest'}
    canonical = json.dumps(body, sort_keys=True, separators=(',', ':'), ensure_ascii=False, allow_nan=False)
    return hashlib.sha256(canonical.encode('utf-8')).hexdigest()


def _validate_safe_name(val, where):
    if not isinstance(val, str) or not val or val != val.strip() or os.path.isabs(val) or '\\' in val:
        raise ValueError(f'repro_manifest.v1 validation failed: {where} must be a relative trimmed non-empty string')
    parts = val.split('/')
    if any(p in ('', '.', '..') for p in parts):
        raise ValueError(f'repro_manifest.v1 validation failed: {where} contains disallowed path segment: {val!r}')


def validate_repro_manifest(doc):
    """Strictly validate a repro_manifest.v1 object (closed schema + cryptographic manifestDigest check)."""
    def fail(msg):
        raise ValueError(f'repro_manifest.v1 validation failed: {msg}')

    if not isinstance(doc, dict):
        fail('root must be an object')
    missing_top = ALLOWED_MANIFEST_KEYS - set(doc.keys())
    extra_top = set(doc.keys()) - ALLOWED_MANIFEST_KEYS
    if missing_top:
        fail(f'missing required field(s): {", ".join(sorted(missing_top))}')
    if extra_top:
        fail(f'unexpected field(s): {", ".join(sorted(extra_top))}')
    if doc['schemaVersion'] != SCHEMA_VERSION:
        fail(f'schemaVersion must be {SCHEMA_VERSION!r}')
    if not isinstance(doc['app'], str) or not doc['app']:
        fail('app must be a non-empty string')
    if not isinstance(doc['manifestDigest'], str) or not osi_run.SHA256_RE.fullmatch(doc['manifestDigest']):
        fail('manifestDigest must be a 64-character lowercase hex SHA-256')

    env = doc['environment']
    if not isinstance(env, dict) or set(env.keys()) != ALLOWED_ENV_KEYS:
        fail('environment keys invalid')
    for k in ('pythonVersion', 'pythonImplementation', 'platform', 'labSkillsVersion'):
        if not isinstance(env[k], str) or not env[k]:
            fail(f'environment.{k} must be a non-empty string')
    pkgs = env['packages']
    if not isinstance(pkgs, dict) or not pkgs or not all(
        isinstance(k, str) and PACKAGE_NAME_RE.fullmatch(k) and (v is None or (isinstance(v, str) and v))
        for k, v in pkgs.items()
    ):
        fail('environment.packages invalid')
    ls = env['labstyleStrict']
    if not isinstance(ls, dict) or set(ls.keys()) != ALLOWED_LABSTYLE_KEYS:
        fail('environment.labstyleStrict keys invalid')
    if not isinstance(ls['envValue'], str):
        fail('environment.labstyleStrict.envValue must be a string')
    if not isinstance(ls['enforced'], bool):
        fail('environment.labstyleStrict.enforced must be a boolean')
    if ls['status'] not in LABSTYLE_STATUSES:
        fail('environment.labstyleStrict.status invalid')
    if (ls['status'] == 'enforced') != ls['enforced']:
        fail('environment.labstyleStrict.status inconsistent with enforced boolean')

    cal = doc['calibration']
    if not isinstance(cal, dict) or set(cal.keys()) != ALLOWED_CAL_TOP_KEYS:
        fail('calibration keys invalid')
    if cal['summaryStatus'] not in CAL_SUMMARY_STATUSES:
        fail('calibration.summaryStatus invalid')
    counts = cal['counts']
    if not isinstance(counts, dict) or set(counts.keys()) != ALLOWED_CAL_COUNT_KEYS:
        fail('calibration.counts keys invalid')
    for ck, cv in counts.items():
        if not osi_run._is_int(cv) or cv < 0:
            fail(f'calibration.counts.{ck} must be an integer >= 0')
    if not isinstance(cal['records'], list):
        fail('calibration.records must be an array')
    for idx, cr in enumerate(cal['records']):
        if not isinstance(cr, dict) or set(cr.keys()) != ALLOWED_CAL_REC_KEYS:
            fail(f'calibration.records/{idx} keys invalid')
        _validate_safe_name(cr['target'], f'calibration.records/{idx}/target')
        if cr['tool'] is not None and (not isinstance(cr['tool'], str) or not cr['tool']):
            fail(f'calibration.records/{idx}/tool invalid')
        if cr['status'] not in osi_run.CALIBRATION_STATUSES:
            fail(f'calibration.records/{idx}/status invalid')
        if not isinstance(cr['isCalibrated'], bool):
            fail(f'calibration.records/{idx}/isCalibrated must be a boolean')
        if cr['classification'] not in CAL_CLASSIFICATIONS:
            fail(f'calibration.records/{idx}/classification invalid')
        um = cr['umPerPx']
        if um is not None and (not osi_run._is_real_number(um) or um <= 0):
            fail(f'calibration.records/{idx}/umPerPx must be > 0 or null')
        if cr['status'] in ('measured', 'bound'):
            if um is None or not cr['isCalibrated'] or cr['classification'] != cr['status']:
                fail(f'calibration.records/{idx} calibrated invariant violated')
        else:
            if um is not None or cr['isCalibrated'] or cr['classification'] not in ('uncalibrated', 'refused_non_image'):
                fail(f'calibration.records/{idx} refused/uncalibrated invariant violated')
        if cr['source'] not in osi_run.CALIBRATION_SOURCES:
            fail(f'calibration.records/{idx}/source invalid')
        if cr['originalUnit'] is not None and cr['originalUnit'] not in osi_run.CALIBRATION_UNITS:
            fail(f'calibration.records/{idx}/originalUnit invalid')
        if cr['missingReason'] is not None and not isinstance(cr['missingReason'], str):
            fail(f'calibration.records/{idx}/missingReason invalid')

    recomputed_cal = _summarize_calibration_records(cal['records'])
    if cal['counts'] != recomputed_cal['counts']:
        fail('calibration.counts inconsistent with calibration.records')
    if cal['summaryStatus'] != recomputed_cal['summaryStatus']:
        fail('calibration.summaryStatus inconsistent with calibration.records')

    if not isinstance(doc['inputs'], list):
        fail('inputs must be an array')
    for idx, inp in enumerate(doc['inputs']):
        if not isinstance(inp, dict) or set(inp.keys()) != ALLOWED_INPUT_KEYS:
            fail(f'inputs/{idx} keys invalid')
        _validate_safe_name(inp['name'], f'inputs/{idx}/name')
        if inp['format'] not in INPUT_FORMATS:
            fail(f'inputs/{idx}/format invalid')
        if not isinstance(inp['mediaType'], str) or not osi_run.MEDIA_TYPE_RE.fullmatch(inp['mediaType']):
            fail(f'inputs/{idx}/mediaType invalid')
        if not isinstance(inp['sha256'], str) or not osi_run.SHA256_RE.fullmatch(inp['sha256']):
            fail(f'inputs/{idx}/sha256 invalid')
        if inp['source'] not in INPUT_SOURCES:
            fail(f'inputs/{idx}/source invalid')
        sb = inp['sizeBytes']
        if inp['source'] == 'disk_verified':
            if not osi_run._is_int(sb) or sb < 0:
                fail(f'inputs/{idx}/sizeBytes required for disk_verified input')
        elif sb is not None and (not osi_run._is_int(sb) or sb < 0):
            fail(f'inputs/{idx}/sizeBytes must be int >= 0 or null')
        if inp['runLabel'] is not None:
            _validate_safe_name(inp['runLabel'], f'inputs/{idx}/runLabel')

    if not isinstance(doc['runs'], list):
        fail('runs must be an array')
    for idx, r in enumerate(doc['runs']):
        if not isinstance(r, dict) or set(r.keys()) != ALLOWED_RUN_KEYS:
            fail(f'runs/{idx} keys invalid')
        _validate_safe_name(r['runLabel'], f'runs/{idx}/runLabel')
        if not isinstance(r['runId'], str) or not osi_run.UUID7_RE.fullmatch(r['runId']):
            fail(f'runs/{idx}/runId invalid')
        for k in ('app', 'tool'):
            if not isinstance(r[k], str) or not r[k]:
                fail(f'runs/{idx}/{k} invalid')
        if r['studyState'] not in osi_run.STUDY_STATES:
            fail(f'runs/{idx}/studyState invalid')
        if not osi_run._is_int(r['attemptIndex']) or r['attemptIndex'] < 1:
            fail(f'runs/{idx}/attemptIndex invalid')
        if r['qcAuto'] not in osi_run.QC_AUTO_STATES:
            fail(f'runs/{idx}/qcAuto invalid')
        if r['calibrationStatus'] not in osi_run.CALIBRATION_STATUSES:
            fail(f'runs/{idx}/calibrationStatus invalid')
        if r['calibrationClassification'] not in CAL_CLASSIFICATIONS:
            fail(f'runs/{idx}/calibrationClassification invalid')
        um = r['umPerPx']
        if um is not None and (not osi_run._is_real_number(um) or um <= 0):
            fail(f'runs/{idx}/umPerPx invalid')
        if r['calibrationStatus'] in ('measured', 'bound'):
            if um is None or r['calibrationClassification'] != r['calibrationStatus']:
                fail(f'runs/{idx} calibrated invariant violated')
        else:
            if um is not None or r['calibrationClassification'] not in ('uncalibrated', 'refused_non_image'):
                fail(f'runs/{idx} refused/uncalibrated invariant violated')
        if not isinstance(r['envelopeSha256'], str) or not osi_run.SHA256_RE.fullmatch(r['envelopeSha256']):
            fail(f'runs/{idx}/envelopeSha256 invalid')

    if doc['runs']:
        cal_by_target = {(cr['target'], cr['tool']): cr for cr in cal['records']}
        if len(cal['records']) != len(doc['runs']):
            fail('calibration.records count must match runs count when runs are present')
        for idx, r in enumerate(doc['runs']):
            cr = cal_by_target.get((r['runLabel'], r['tool']))
            if cr is None:
                fail(f'runs/{idx} missing matching calibration.records entry')
            if (
                cr['status'] != r['calibrationStatus']
                or cr['classification'] != r['calibrationClassification']
                or cr['umPerPx'] != r['umPerPx']
            ):
                fail(f'runs/{idx} calibration fields contradict calibration.records')

    if not isinstance(doc['outputs'], list):
        fail('outputs must be an array')
    for idx, out in enumerate(doc['outputs']):
        if not isinstance(out, dict) or set(out.keys()) != ALLOWED_OUTPUT_KEYS:
            fail(f'outputs/{idx} keys invalid')
        _validate_safe_name(out['name'], f'outputs/{idx}/name')
        if not isinstance(out['mediaType'], str) or not osi_run.MEDIA_TYPE_RE.fullmatch(out['mediaType']):
            fail(f'outputs/{idx}/mediaType invalid')
        if not isinstance(out['sha256'], str) or not osi_run.SHA256_RE.fullmatch(out['sha256']):
            fail(f'outputs/{idx}/sha256 invalid')
        if not osi_run._is_int(out['sizeBytes']) or out['sizeBytes'] < 0:
            fail(f'outputs/{idx}/sizeBytes invalid')
        if out['role'] not in OUTPUT_ROLES:
            fail(f'outputs/{idx}/role invalid')
        if out['runLabel'] is not None:
            _validate_safe_name(out['runLabel'], f'outputs/{idx}/runLabel')

    expected_digest = compute_manifest_digest(doc)
    if doc['manifestDigest'] != expected_digest:
        fail(f'manifestDigest mismatch (expected {expected_digest}, got {doc["manifestDigest"]})')


def _read_bounded_scn_metadata(img_path):
    """Read header and XML trailer bytes of a .scn file via O_NOFOLLOW with bounded memory."""
    fh, size_b = osi_run.open_regular_nofollow(img_path)
    with fh:
        if size_b <= 2 * MAX_SCN_PROBE_BYTES:
            return fh.read(2 * MAX_SCN_PROBE_BYTES)
        head = fh.read(MAX_SCN_PROBE_BYTES)
        fh.seek(max(0, size_b - MAX_SCN_PROBE_BYTES))
        tail = fh.read(MAX_SCN_PROBE_BYTES)
        return head + b'\n' + tail


def _probe_raw_image_calibration(img_path, yaml_cfgs, total_raw_images=1):
    """Inspect raw .scn / .tif / .tiff input calibration provenance when scanning raw input files."""
    low = img_path.lower()
    found_um = None
    if low.endswith('.scn'):
        raw = _read_bounded_scn_metadata(img_path)
        px = re.search(rb'<size_pix\s+width="(\d+)"\s+height="(\d+)"', raw)
        mm = re.search(rb'<size_mm\s+width="' + SCN_NUM_RE + rb'"\s+height="' + SCN_NUM_RE + rb'"\s+known="true"', raw)
        if px and mm:
            pw, ph = int(px.group(1)), int(px.group(2))
            mw, mh = float(mm.group(1)), float(mm.group(2))
            if pw > 0 and ph > 0 and math.isfinite(mw) and math.isfinite(mh) and mw > 0 and mh > 0:
                w, h = 1000.0 * mw / pw, 1000.0 * mh / ph
                if w > 0 and abs(w - h) <= 0.01 * w:
                    found_um = w

    cfg_um = None
    cfg_unit = None
    cfg_source = None
    base_name = os.path.basename(img_path)
    for cfg in yaml_cfgs:
        raw_um = cfg.get('um_per_px')
        raw_px = cfg.get('px_per_um')
        given_um = float(osi_run.number(raw_um, 'um_per_px')) if raw_um is not None else None
        given_px = float(osi_run.number(raw_px, 'px_per_um')) if raw_px is not None else None
        if given_um is not None and given_px is not None:
            conv = 1.0 / given_px
            if abs(given_um - conv) / max(given_um, conv) > 0.01:
                raise SkillError(
                    'CALIBRATION_CONFLICT',
                    f'um_per_px {given_um:g} conflicts with px_per_um {given_px:g} (1/px_per_um={conv:.4g})',
                )

        cfg_img = cfg.get('image')
        if cfg_img is not None:
            if os.path.basename(str(cfg_img)) != base_name:
                continue
        elif len(yaml_cfgs) > 1 or total_raw_images > 1:
            continue

        if given_um is not None:
            if found_um is not None and abs(given_um - found_um) > 0.01 * found_um:
                raise SkillError(
                    'CALIBRATION_REFUSED',
                    f'um_per_px {given_um:g} in YAML disagrees with {found_um:.4g} in .scn metadata',
                )
            cfg_um, cfg_unit, cfg_source = given_um, 'um_per_px', 'user_confirmed'
            break
        if given_px is not None:
            conv = 1.0 / given_px
            if found_um is not None and abs(conv - found_um) > 0.01 * found_um:
                raise SkillError(
                    'CALIBRATION_REFUSED',
                    f'px_per_um {given_px:g} ({conv:.4g} um/px) in YAML disagrees with {found_um:.4g} in .scn metadata',
                )
            cfg_um, cfg_unit, cfg_source = conv, 'px_per_um', 'adapter_converted'
            break

    if cfg_um is not None:
        return dict(
            status='measured',
            isCalibrated=True,
            classification='measured',
            umPerPx=cfg_um,
            source=cfg_source,
            originalUnit=cfg_unit,
            missingReason=None,
        )
    if found_um is not None:
        return dict(
            status='measured',
            isCalibrated=True,
            classification='measured',
            umPerPx=found_um,
            source='adapter_converted',
            originalUnit=None,
            missingReason=None,
        )
    return dict(
        status='refused',
        isCalibrated=False,
        classification='uncalibrated',
        umPerPx=None,
        source='missing',
        originalUnit=None,
        missingReason='no confirmed physical scale in image or YAML config',
    )


def _summarize_calibration_records(cal_records):
    counts = dict(measured=0, bound=0, uncalibrated=0, refused=0)
    for r in cal_records:
        if r['status'] == 'measured':
            counts['measured'] += 1
        elif r['status'] == 'bound':
            counts['bound'] += 1
        else:
            counts['refused'] += 1
            if r['classification'] == 'uncalibrated':
                counts['uncalibrated'] += 1

    n_cal = counts['measured'] + counts['bound']
    if not cal_records:
        summary_status = 'refused'
    elif n_cal > 0 and counts['uncalibrated'] > 0:
        summary_status = 'mixed'
    elif counts['uncalibrated'] > 0 and n_cal == 0:
        summary_status = 'uncalibrated'
    elif counts['measured'] > 0 and counts['bound'] == 0 and counts['uncalibrated'] == 0:
        summary_status = 'measured'
    elif counts['bound'] > 0 and counts['uncalibrated'] == 0:
        summary_status = 'bound'
    else:
        summary_status = 'refused'

    sorted_recs = sorted(cal_records, key=lambda r: (r['target'], r['tool'] or ''))
    return dict(summaryStatus=summary_status, counts=counts, records=sorted_recs)


def _ensure_regular_dir(dir_path):
    p = osi_run.check_no_symlink_ancestors(dir_path)
    if not os.path.exists(p):
        raise SkillError('NOT_FOUND', f'input path not found: {os.path.basename(p)}')
    st = os.lstat(p)
    if stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
        raise SkillError('INVALID_ARGUMENT', f'expected a regular directory: {os.path.basename(p)}')
    return p


def _walk_strict_files(root_dir, exclude_abs=None):
    """Walk a directory without following symlinks; raise SkillError on any symlink or non-regular file inside."""
    root_abs = _ensure_regular_dir(root_dir)
    found = []
    for cur_root, dirs, files in os.walk(root_abs, followlinks=False):
        cur_abs = os.path.abspath(cur_root)
        if exclude_abs and (cur_abs == exclude_abs or cur_abs.startswith(exclude_abs + os.sep)):
            dirs[:] = []
            continue
        kept_dirs = []
        for d in sorted(dirs):
            full_d = os.path.join(cur_root, d)
            if exclude_abs and os.path.abspath(full_d) == exclude_abs:
                continue
            if os.path.islink(full_d):
                raise SkillError('INVALID_ARGUMENT', f'refusing symlinked directory: {d}')
            kept_dirs.append(d)
        dirs[:] = kept_dirs
        for f in sorted(files):
            if f == MANIFEST_FILENAME or (f.startswith('.') and '.tmp.' in f):
                continue
            full_f = os.path.join(cur_root, f)
            if exclude_abs and os.path.abspath(full_f) == exclude_abs:
                continue
            if os.path.islink(full_f):
                raise SkillError('INVALID_ARGUMENT', f'refusing symlinked file: {f}')
            st = os.lstat(full_f)
            if not stat.S_ISREG(st.st_mode):
                raise SkillError('INVALID_ARGUMENT', f'refusing non-regular file: {f}')
            found.append(full_f)
    return found


def _read_strict_json_file(path):
    fh, _ = osi_run.open_regular_nofollow(path)
    with fh:
        raw = fh.read()
    digest = hashlib.sha256(raw).hexdigest()
    doc = osi_run.strict_json_loads(raw)
    return doc, digest, len(raw)


def _inspect_run_dir(run_dir, run_label):
    """Inspect a directory containing run.osi.json or batch.osi.json, returning (run_meta, cal_dict, rec_inputs, outputs)."""
    env_name = 'run.osi.json' if os.path.lexists(os.path.join(run_dir, 'run.osi.json')) else 'batch.osi.json'
    env_path = os.path.join(run_dir, env_name)
    doc, env_sha, _ = _read_strict_json_file(env_path)
    try:
        osi_run.validate_envelope(doc)
    except ValueError as exc:
        raise SkillError('INVALID_ARGUMENT', f'{run_label}/{env_name}: {exc}') from None

    rec_inputs = []
    for sname in LOCAL_SUMMARY_FILENAMES:
        spath = os.path.join(run_dir, sname)
        if os.path.lexists(spath):
            sdoc, _, _ = _read_strict_json_file(spath)
            if isinstance(sdoc, dict) and isinstance(sdoc.get('inputs'), list):
                for item in sdoc['inputs']:
                    if isinstance(item, dict) and isinstance(item.get('file'), str) and isinstance(item.get('sha256'), str):
                        fname = os.path.basename(item['file'])
                        if fname and osi_run.SHA256_RE.fullmatch(item['sha256']):
                            rec_inputs.append(dict(
                                name=_safe_rel_label(fname),
                                format=classify_input_format(fname),
                                mediaType=osi_run.normalize_media_type(fname),
                                sha256=item['sha256'],
                                sizeBytes=None,
                                source='run_record',
                                runLabel=run_label,
                            ))

    outputs = []
    for full_f in _walk_strict_files(run_dir):
        if os.path.basename(full_f).startswith('.'):
            continue
        rel_f = _safe_rel_label(os.path.relpath(full_f, run_dir))
        sha, size_b = osi_run.sha256_and_size(full_f)
        outputs.append(dict(
            name=rel_f,
            mediaType=osi_run.normalize_media_type(rel_f),
            sha256=sha,
            sizeBytes=size_b,
            role=classify_output_role(rel_f),
            runLabel=run_label,
        ))

    run_info = dict(
        runLabel=run_label,
        runId=doc['runId'],
        app=doc['app'],
        tool=doc['tool'],
        studyState=doc['studyState'],
        attemptIndex=doc['attemptIndex'],
        qcAuto=doc['qc']['auto'],
        calibration=doc['calibration'],
        envelopeSha256=env_sha,
    )
    return run_info, rec_inputs, outputs


def _collect_disk_inputs(input_paths, exclude_abs=None):
    """Hash explicit input files/directories via O_NOFOLLOW; returns (input_entries, raw_image_paths, parsed_yamls)."""
    entries = []
    raw_images = []
    parsed_yamls = []
    multi = len(input_paths) > 1

    for raw_p in input_paths:
        p = osi_run.check_no_symlink_ancestors(raw_p)
        if not os.path.exists(p):
            raise SkillError('NOT_FOUND', f'input path not found: {os.path.basename(p)}')
        st = os.lstat(p)
        if stat.S_ISDIR(st.st_mode):
            prefix = os.path.basename(p) if multi else ''
            for full_f in _walk_strict_files(p, exclude_abs=exclude_abs):
                if os.path.basename(full_f).startswith('.'):
                    continue
                ext = os.path.splitext(full_f)[1].lower()
                if ext not in INPUT_EXTENSIONS:
                    continue
                rel = os.path.relpath(full_f, p).replace(os.sep, '/')
                name = _safe_rel_label(f'{prefix}/{rel}' if prefix else rel)
                sha, size_b = osi_run.sha256_and_size(full_f)
                fmt = classify_input_format(full_f)
                entries.append(dict(
                    name=name,
                    format=fmt,
                    mediaType=osi_run.normalize_media_type(full_f),
                    sha256=sha,
                    sizeBytes=size_b,
                    source='disk_verified',
                    runLabel=None,
                ))
                if fmt in ('tiff', 'scn'):
                    raw_images.append((name, full_f))
                elif fmt == 'yaml':
                    parsed_yamls.append(osi_run.load_strict_yaml(full_f))
        else:
            sha, size_b = osi_run.sha256_and_size(p)
            name = _safe_rel_label(os.path.basename(p))
            fmt = classify_input_format(p)
            entries.append(dict(
                name=name,
                format=fmt,
                mediaType=osi_run.normalize_media_type(p),
                sha256=sha,
                sizeBytes=size_b,
                source='disk_verified',
                runLabel=None,
            ))
            if fmt in ('tiff', 'scn'):
                raw_images.append((name, p))
            elif fmt == 'yaml':
                parsed_yamls.append(osi_run.load_strict_yaml(p))
    return entries, raw_images, parsed_yamls


def disambiguate_labels(items):
    """Given [(path, hint)], return [(path, unique_safe_label)] using #1/#2 suffixing matching batch_qc_summary."""
    counts = {}
    for _, hint in items:
        s = _safe_rel_label(hint)
        counts[s] = counts.get(s, 0) + 1
    used = {}
    out = []
    for p, hint in items:
        s = _safe_rel_label(hint)
        if counts[s] > 1:
            idx = used.get(s, 0) + 1
            used[s] = idx
            out.append((p, f'{s}#{idx}'))
        else:
            out.append((p, s))
    return out


_disambiguate_labels = disambiguate_labels


def _merge_and_check_inputs(disk_inputs, recorded_inputs):
    """Merge disk_verified inputs with run_record inputs; fail closed with INPUT_TAMPERED on SHA-256 conflicts."""
    disk_shas_by_base = {}
    for e in disk_inputs:
        disk_shas_by_base.setdefault(os.path.basename(e['name']), set()).add(e['sha256'])

    rec_shas_by_base = {}
    for rec_in in recorded_inputs:
        rec_shas_by_base.setdefault(os.path.basename(rec_in['name']), set()).add(rec_in['sha256'])

    # Any filename present in BOTH on-disk inputs and recorded run inputs must have consistent SHA-256 sets
    for bname in sorted(set(disk_shas_by_base) & set(rec_shas_by_base)):
        d_set = disk_shas_by_base[bname]
        r_set = rec_shas_by_base[bname]
        unmatched_rec = r_set - d_set
        unmatched_disk = d_set - r_set
        if unmatched_rec or unmatched_disk:
            raise SkillError(
                'INPUT_TAMPERED',
                f'on-disk input {bname!r} SHA-256 does not match run record digest',
            )

    disk_by_base_sha = {(os.path.basename(e['name']), e['sha256']): e for e in disk_inputs}
    merged_inputs = list(disk_inputs)
    for rec_in in recorded_inputs:
        key = (os.path.basename(rec_in['name']), rec_in['sha256'])
        if key in disk_by_base_sha:
            continue
        merged_inputs.append(rec_in)

    dedup_inputs = {}
    for inp in merged_inputs:
        ikey = (inp['runLabel'] or '', inp['name'], inp['sha256'], inp['source'])
        dedup_inputs[ikey] = inp
    return [dedup_inputs[k] for k in sorted(dedup_inputs)]


def build_manifest(paths, inputs=None, exclude_dir=None):
    """Build and validate a deterministic repro_manifest.v1 dict from run directories and/or input files."""
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    paths = list(paths or [])
    extra_inputs = list(inputs or [])
    if not paths and not extra_inputs:
        raise SkillError('INVALID_ARGUMENT', 'at least one path or --inputs file is required')

    exclude_abs = os.path.abspath(os.fspath(exclude_dir)) if exclude_dir else None

    run_dir_candidates = []
    direct_input_paths = list(extra_inputs)

    for raw_p in paths:
        p = osi_run.check_no_symlink_ancestors(raw_p)
        if not os.path.exists(p):
            raise SkillError('NOT_FOUND', f'path not found: {os.path.basename(p)}')
        st = os.lstat(p)
        if stat.S_ISDIR(st.st_mode):
            if any(os.path.lexists(os.path.join(p, ef)) for ef in ENVELOPE_FILENAMES):
                run_dir_candidates.append((p, os.path.basename(p) or 'run'))
            else:
                # Scan directory: check for nested run directories; if none, treat as raw input directory
                nested_runs = []
                for cur_root, dirs, files in os.walk(p, followlinks=False):
                    cur_abs = os.path.abspath(cur_root)
                    if exclude_abs and (cur_abs == exclude_abs or cur_abs.startswith(exclude_abs + os.sep)):
                        dirs[:] = []
                        continue
                    kept = []
                    for d in sorted(dirs):
                        full_d = os.path.join(cur_root, d)
                        if exclude_abs and os.path.abspath(full_d) == exclude_abs:
                            continue
                        if os.path.islink(full_d):
                            raise SkillError('INVALID_ARGUMENT', f'refusing symlinked directory: {d}')
                        kept.append(d)
                    dirs[:] = kept
                    for f in files:
                        full_f = os.path.join(cur_root, f)
                        if os.path.islink(full_f):
                            raise SkillError('INVALID_ARGUMENT', f'refusing symlinked file: {f}')
                    if any(ef in files for ef in ENVELOPE_FILENAMES):
                        rel = os.path.relpath(cur_root, p).replace(os.sep, '/')
                        label = (os.path.basename(p) or 'run') if rel == '.' else f'{os.path.basename(p)}/{rel}'
                        nested_runs.append((cur_abs, label))
                        dirs[:] = []
                if nested_runs:
                    run_dir_candidates.extend(nested_runs)
                else:
                    direct_input_paths.append(p)
        else:
            if os.path.basename(p) in ENVELOPE_FILENAMES:
                parent_d = os.path.dirname(p)
                run_dir_candidates.append((parent_d, os.path.basename(parent_d) or 'run'))
            else:
                direct_input_paths.append(p)

    # Deduplicate run dirs deterministically
    seen_run_dirs = set()
    unique_runs = []
    for r_dir, r_hint in sorted(run_dir_candidates, key=lambda x: (x[1], x[0])):
        if r_dir not in seen_run_dirs:
            seen_run_dirs.add(r_dir)
            unique_runs.append((r_dir, r_hint))
    labeled_run_dirs = _disambiguate_labels(unique_runs)

    raw_run_infos = []
    recorded_inputs = []
    all_outputs = []
    for r_dir, r_label in labeled_run_dirs:
        r_info, r_inp, r_out = _inspect_run_dir(r_dir, r_label)
        raw_run_infos.append(r_info)
        recorded_inputs.extend(r_inp)
        all_outputs.extend(r_out)

    disk_inputs, raw_images, parsed_yamls = _collect_disk_inputs(direct_input_paths, exclude_abs=exclude_abs)
    sorted_inputs = _merge_and_check_inputs(disk_inputs, recorded_inputs)

    # Calibration provenance across runs and/or raw image inputs
    calibrated_tools = {
        ri['tool'] for ri in raw_run_infos if ri['calibration']['status'] in ('measured', 'bound')
    }
    cal_records = []
    runs_out = []
    for ri in sorted(raw_run_infos, key=lambda r: (r['runLabel'], r['runId'])):
        cal = ri['calibration']
        cls = classify_calibration(cal, tool=ri['tool'], has_calibrated_same_tool=(ri['tool'] in calibrated_tools))
        is_cal = cal['status'] in ('measured', 'bound')
        cal_records.append(dict(
            target=ri['runLabel'],
            tool=ri['tool'],
            status=cal['status'],
            isCalibrated=is_cal,
            classification=cls,
            umPerPx=cal.get('umPerPx'),
            source=cal.get('source', 'missing' if cal['status'] == 'refused' else 'user_confirmed'),
            originalUnit=cal.get('originalUnit'),
            missingReason=cal.get('missingReason'),
        ))
        runs_out.append(dict(
            runLabel=ri['runLabel'],
            runId=ri['runId'],
            app=ri['app'],
            tool=ri['tool'],
            studyState=ri['studyState'],
            attemptIndex=ri['attemptIndex'],
            qcAuto=ri['qcAuto'],
            calibrationStatus=cal['status'],
            calibrationClassification=cls,
            umPerPx=cal.get('umPerPx'),
            envelopeSha256=ri['envelopeSha256'],
        ))

    if not raw_run_infos and raw_images:
        n_imgs = len(raw_images)
        for img_label, img_path in sorted(raw_images, key=lambda x: x[0]):
            probed = _probe_raw_image_calibration(img_path, parsed_yamls, total_raw_images=n_imgs)
            cal_records.append(dict(target=img_label, tool=None, **probed))

    dedup_outputs = {}
    for out in all_outputs:
        okey = (out['runLabel'] or '', out['name'], out['sha256'])
        dedup_outputs[okey] = out
    sorted_outputs = [dedup_outputs[k] for k in sorted(dedup_outputs)]

    doc = dict(
        schemaVersion=SCHEMA_VERSION,
        app=osi_run.APP,
        manifestDigest='',
        environment=_collect_environment(),
        calibration=_summarize_calibration_records(cal_records),
        inputs=sorted_inputs,
        runs=runs_out,
        outputs=sorted_outputs,
    )
    doc['manifestDigest'] = compute_manifest_digest(doc)
    validate_repro_manifest(doc)
    return doc


def build_for_batch(valid_run_dirs_and_labels, batch_outdir, extra_inputs=None, write_file=True):
    """Build (and optionally write) repro_manifest.json for batch_qc_summary covering valid runs + batch outputs."""
    batch_outdir_abs = _ensure_regular_dir(batch_outdir)
    raw_run_infos = []
    recorded_inputs = []
    all_outputs = []

    for r_dir, r_label in valid_run_dirs_and_labels:
        safe_label = _safe_rel_label(r_label)
        r_info, r_inp, r_out = _inspect_run_dir(r_dir, safe_label)
        raw_run_infos.append(r_info)
        recorded_inputs.extend(r_inp)
        all_outputs.extend(r_out)

    # Also include the batch rollup's own output artifacts (batch_qc.csv, batch_qc.json, batch.osi.json)
    for bname in ('batch_qc.csv', 'batch_qc.json', 'batch.osi.json'):
        bpath = os.path.join(batch_outdir_abs, bname)
        if os.path.lexists(bpath):
            sha, size_b = osi_run.sha256_and_size(bpath)
            all_outputs.append(dict(
                name=bname,
                mediaType=osi_run.normalize_media_type(bname),
                sha256=sha,
                sizeBytes=size_b,
                role=classify_output_role(bname),
                runLabel=None,
            ))

    disk_inputs = []
    if extra_inputs:
        disk_inputs, _, _ = _collect_disk_inputs(list(extra_inputs), exclude_abs=batch_outdir_abs)
    sorted_inputs = _merge_and_check_inputs(disk_inputs, recorded_inputs)

    calibrated_tools = {
        ri['tool'] for ri in raw_run_infos if ri['calibration']['status'] in ('measured', 'bound')
    }
    cal_records = []
    runs_out = []
    for ri in sorted(raw_run_infos, key=lambda r: (r['runLabel'], r['runId'])):
        cal = ri['calibration']
        cls = classify_calibration(cal, tool=ri['tool'], has_calibrated_same_tool=(ri['tool'] in calibrated_tools))
        cal_records.append(dict(
            target=ri['runLabel'],
            tool=ri['tool'],
            status=cal['status'],
            isCalibrated=cal['status'] in ('measured', 'bound'),
            classification=cls,
            umPerPx=cal.get('umPerPx'),
            source=cal.get('source', 'missing' if cal['status'] == 'refused' else 'user_confirmed'),
            originalUnit=cal.get('originalUnit'),
            missingReason=cal.get('missingReason'),
        ))
        runs_out.append(dict(
            runLabel=ri['runLabel'],
            runId=ri['runId'],
            app=ri['app'],
            tool=ri['tool'],
            studyState=ri['studyState'],
            attemptIndex=ri['attemptIndex'],
            qcAuto=ri['qcAuto'],
            calibrationStatus=cal['status'],
            calibrationClassification=cls,
            umPerPx=cal.get('umPerPx'),
            envelopeSha256=ri['envelopeSha256'],
        ))

    dedup_outputs = {}
    for out in all_outputs:
        okey = (out['runLabel'] or '', out['name'], out['sha256'])
        dedup_outputs[okey] = out

    doc = dict(
        schemaVersion=SCHEMA_VERSION,
        app=osi_run.APP,
        manifestDigest='',
        environment=_collect_environment(),
        calibration=_summarize_calibration_records(cal_records),
        inputs=sorted_inputs,
        runs=runs_out,
        outputs=[dedup_outputs[k] for k in sorted(dedup_outputs)],
    )
    doc['manifestDigest'] = compute_manifest_digest(doc)
    validate_repro_manifest(doc)
    if write_file:
        out_path = os.path.join(batch_outdir_abs, MANIFEST_FILENAME)
        osi_run.dump(doc, out_path)
    return doc


def run(paths, inputs=None, outdir=None):
    """Build, validate, and atomically write repro_manifest.json (0600) to outdir."""
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    paths = list(paths or [])
    if outdir is None:
        if len(paths) == 1:
            p0 = osi_run.check_no_symlink_ancestors(paths[0])
            if os.path.exists(p0) and stat.S_ISDIR(os.lstat(p0).st_mode):
                outdir = p0
            else:
                outdir = 'repro_manifest_out'
        else:
            outdir = 'repro_manifest_out'

    outdir_abs = osi_run.check_no_symlink_ancestors(outdir)
    # Only exclude outdir_abs from directory walks when outdir_abs is separate from the input directories
    scanned_abs = {os.path.abspath(os.fspath(p)) for p in paths} | {os.path.abspath(os.fspath(p)) for p in (inputs or [])}
    exclude_dir = None if outdir_abs in scanned_abs else outdir_abs

    doc = build_manifest(paths, inputs=inputs, exclude_dir=exclude_dir)
    os.makedirs(outdir_abs, exist_ok=True)
    out_path = os.path.join(outdir_abs, MANIFEST_FILENAME)
    osi_run.dump(doc, out_path)
    return doc


def _discover_valid_batch_runs_for_verify(paths, batch_outdir_abs):
    """Discover valid run directories for verifying a batch_qc_summary manifest using identical #1/#2 labels."""
    import batch_qc_summary as _bqs
    discovered = _bqs._discover_run_files(paths, batch_outdir_abs)
    valid = []
    for run_osi_p, label, pre_err in discovered:
        if pre_err is not None:
            continue
        row, parent_dir, _ = _bqs._inspect_one_run(run_osi_p, label, pre_err)
        if row['schema_valid'] and parent_dir is not None:
            valid.append((parent_dir, label))
    return valid


def verify_manifest_file(manifest_path, paths=None, inputs=None):
    """Verify repro_manifest.json schema closedness, manifestDigest, and (when paths given) on-disk SHA-256 parity."""
    try:
        doc, _, _ = _read_strict_json_file(manifest_path)
        validate_repro_manifest(doc)
    except SkillError:
        raise
    except Exception as exc:
        raise SkillError('INVALID_ARGUMENT', f'invalid repro_manifest.json: {str(exc).splitlines()[0][:220]}') from None

    manifest_dir = os.path.dirname(os.path.abspath(os.fspath(manifest_path)))
    is_batch_manifest = any(
        o['runLabel'] is None and o['name'] in ('batch.osi.json', 'batch_qc.json', 'batch_qc.csv')
        for o in doc['outputs']
    )

    if is_batch_manifest and not paths and not inputs:
        # Even without source run paths, verify batch rollup artifacts in manifest_dir match recorded SHA-256s
        recorded_batch_outs = {o['name']: (o['sha256'], o['sizeBytes']) for o in doc['outputs'] if o['runLabel'] is None}
        for bname, (want_sha, want_sz) in recorded_batch_outs.items():
            bpath = os.path.join(manifest_dir, bname)
            if not os.path.lexists(bpath):
                raise SkillError('MANIFEST_DRIFT', f'missing batch artifact {bname}')
            got_sha, got_sz = osi_run.sha256_and_size(bpath)
            if got_sha != want_sha or got_sz != want_sz:
                raise SkillError('MANIFEST_DRIFT', f'batch artifact {bname} drifted from recorded manifest')
        return doc

    if paths or inputs:
        if is_batch_manifest and paths:
            norm_paths = [os.path.abspath(os.fspath(p)) for p in paths]
            if norm_paths == [manifest_dir]:
                recorded_batch_outs = {o['name']: (o['sha256'], o['sizeBytes']) for o in doc['outputs'] if o['runLabel'] is None}
                for bname, (want_sha, want_sz) in recorded_batch_outs.items():
                    bpath = os.path.join(manifest_dir, bname)
                    if not os.path.lexists(bpath):
                        raise SkillError('MANIFEST_DRIFT', f'missing batch artifact {bname}')
                    got_sha, got_sz = osi_run.sha256_and_size(bpath)
                    if got_sha != want_sha or got_sz != want_sz:
                        raise SkillError('MANIFEST_DRIFT', f'batch artifact {bname} drifted from recorded manifest')
                return doc
            valid_runs = _discover_valid_batch_runs_for_verify(paths, manifest_dir)
            fresh = build_for_batch(valid_runs, manifest_dir, extra_inputs=inputs, write_file=False)
        else:
            scanned_abs = {os.path.abspath(os.fspath(p)) for p in (paths or [])} | {
                os.path.abspath(os.fspath(p)) for p in (inputs or [])
            }
            exclude_dir = None if manifest_dir in scanned_abs else manifest_dir
            fresh = build_manifest(paths or [], inputs=inputs, exclude_dir=exclude_dir)

        mismatches = []
        if fresh['inputs'] != doc['inputs']:
            mismatches.append('inputs digest set drifted from recorded manifest')
        if fresh['outputs'] != doc['outputs']:
            mismatches.append('outputs artifact digest set drifted from recorded manifest')
        if fresh['runs'] != doc['runs']:
            mismatches.append('run envelope metadata drifted from recorded manifest')
        if fresh['calibration'] != doc['calibration']:
            mismatches.append('calibration provenance drifted from recorded manifest')
        if mismatches:
            raise SkillError('MANIFEST_DRIFT', '; '.join(mismatches))
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        allow_abbrev=False,
    )
    ap.add_argument('paths', nargs='*', help='Run directories, parent directories, or input CSV/TIFF/SCN/YAML files')
    ap.add_argument('--inputs', nargs='+', default=None, help='Explicit input files or directories to hash via O_NOFOLLOW')
    ap.add_argument('--outdir', default=None, help='Output directory for repro_manifest.json')
    ap.add_argument('--verify', default=None, metavar='MANIFEST_JSON',
                    help='Verify an existing repro_manifest.json (and compare against on-disk paths if given)')
    args = ap.parse_args(argv)

    if args.verify:
        doc = verify_manifest_file(args.verify, paths=args.paths, inputs=args.inputs)
        print(
            f"Verified {doc['schemaVersion']} ({doc['manifestDigest'][:12]}): "
            f"inputs={len(doc['inputs'])}, runs={len(doc['runs'])}, outputs={len(doc['outputs'])}, "
            f"calibration={doc['calibration']['summaryStatus']}"
        )
        return doc

    if not args.paths and not args.inputs:
        raise SkillError('INVALID_ARGUMENT', 'repro_manifest requires at least one PATH or --inputs argument')

    doc = run(args.paths, inputs=args.inputs, outdir=args.outdir)
    print(
        f"Repro manifest ({doc['manifestDigest'][:12]}): "
        f"inputs={len(doc['inputs'])}, runs={len(doc['runs'])}, outputs={len(doc['outputs'])}, "
        f"calibration={doc['calibration']['summaryStatus']}, strict={doc['environment']['labstyleStrict']['status']}"
    )
    return doc


if __name__ == '__main__':
    main()
