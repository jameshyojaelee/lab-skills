"""Run records shared by every skill. Reporting rules: _shared/CONVENTIONS.md.

    run = osi_run.Run('gel_quant', outdir, cfg)         # start, before the figures are drawn
    run.control('size_marker', True)
    run.check('band_clipping', 'flagged', sample='Lane 3')
    run.metric('step1', 81.2, '%', sample='Lane 3', bound='>=')
    run.table('metrics.csv', 'grouped')
    run.write(summary)                                  # end, after the figures are saved

write() makes two files in outdir:
  summary.json   local record: the skill's own keys plus controls, qcChecks, metrics, figures, tables,
                 inputs and sampleHandles (handle -> name).
  run.osi.json   OSI envelope.v1. The schema is closed, so it holds only measurements and QC findings;
                 names are replaced by random handles and no local path appears.

Metric status: 'measured', 'bound' (value is a limit, see boundOp) or 'refused' (no value; `missing`
says what is needed). A non-finite value is always refused.
"""
import csv
import errno
import fcntl
import hashlib
import io
import json
import math
import mimetypes
import os
import re
import secrets
import stat
import time
import uuid

import numpy as np
import yaml

import labstyle

APP = 'lab-skills'
CHECK_STATES = ('pass', 'flagged', 'missing_evidence', 'import_error', 'not_evaluated')
CLAIMS = ('verified', 'inferred', 'estimate')
BOUND_OPS = ('>=', '<=', '>', '<')
STUDY_STATES = ('EXPLORATORY', 'LOCKED', 'UNBLINDED')
CALIBRATION_STATUSES = ('measured', 'bound', 'refused')
CALIBRATION_SOURCES = ('ome_metadata', 'tiff_tags', 'user_confirmed', 'adapter_converted', 'missing')
CALIBRATION_UNITS = ('um_per_px', 'px_per_um')
ARTIFACT_SCOPES = ('file-bytes', 'tree-manifest', 'decoded-content')
QC_AUTO_STATES = ('pass', 'flagged', 'failed')
ID_RE = re.compile(r'[A-Za-z][A-Za-z0-9_-]{0,63}')
UUID7_RE = re.compile(r'^[0-9a-f]{8}-[0-9a-f]{4}-7[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$')
SHA256_RE = re.compile(r'^[0-9a-f]{64}$')
MEDIA_TYPE_RE = re.compile(r'^[a-z0-9][a-z0-9.+-]*/[a-z0-9][a-z0-9.+-]*$')
PLAIN_FINITE_NUM_RE = re.compile(r'^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$')
FORMULA_TRIGGERS = ('=', '+', '-', '@', '|', '\t', '\r', '\n', '\v', '\f')
MAX_YAML_BYTES = 4 * 1024 * 1024
MAX_YAML_NODES = 50_000
ROLES = ('test', 'control_baseline', 'control_treatment', 'fmo', 'unstained', 'qc_anchor', 'excluded')

ALLOWED_STUDY_KEYS = frozenset({'state', 'plan_sha256'})
ALLOWED_DESIGN_KEYS = frozenset({'schemaVersion', 'experimentalUnit', 'unitVsCondition', 'source', 'samples'})
ALLOWED_DESIGN_SAMPLE_KEYS = frozenset({
    'sampleId', 'unitId', 'condition', 'role', 'batch', 'cage', 'timepoint', 'technicalRepOf', 'exclusionReason',
})
ALLOWED_ENVELOPE_KEYS = frozenset({
    'schemaVersion', 'runId', 'app', 'tool', 'studyState', 'attemptIndex', 'attemptCount',
    'calibration', 'styleContract', 'measurements', 'data', 'untrusted', 'artifacts', 'qc',
})


class SkillError(SystemExit):
    """Stop with one line of JSON on stderr ({code, executed, message}) and exit status 1."""

    def __init__(self, error_code, message, executed=False):
        self.error_code, self.message = error_code, message
        super().__init__(json.dumps(dict(code=error_code, executed=executed, message=message), ensure_ascii=False))


# ------------------------------------------------------------------ values & safe IO
def number(value, where, positive=True):
    """Strict number from a config. PyYAML reads 1e6 (no dot, no exponent sign) as the string '1e6'."""
    try:
        if isinstance(value, (bool, np.bool_)):
            raise ValueError
        out = float(value)
    except (TypeError, ValueError):
        raise SkillError('INVALID_ARGUMENT', f'{where}: expected a number, got {value!r}') from None
    if not math.isfinite(out) or (positive and out <= 0):
        raise SkillError('INVALID_ARGUMENT', f'{where}: expected a {"positive " if positive else ""}finite number, got {value!r}')
    return out if isinstance(value, str) else value


def clean(obj):
    """Plain JSON types; non-finite numbers become null."""
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return clean(obj.tolist())
    if isinstance(obj, np.generic):
        obj = obj.item()
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    return obj if obj is None or isinstance(obj, (bool, int, str)) else str(obj)


def _is_real_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


def safe_csv_cell(v):
    """Neutralize spreadsheet formula triggers (=, +, -, @, |, TAB, CR, LF, VT, FF, Unicode ws + trigger)
    while keeping plain single-line finite numbers numeric."""
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, float) and not math.isfinite(v):
        return ''
    if v is None or isinstance(v, (int, float, bool)):
        return v
    s = str(v)
    if not s:
        return s
    stripped = s.lstrip()
    has_ctrl_ws = any(ch in s for ch in ('\r', '\n', '\t', '\v', '\f'))
    if s[0] in FORMULA_TRIGGERS or ord(s[0]) < 0x20 or (stripped and stripped[0] in FORMULA_TRIGGERS):
        if not has_ctrl_ws and ord(s[0]) >= 0x20:
            candidate = s.strip()
            if PLAIN_FINITE_NUM_RE.fullmatch(candidate):
                try:
                    if math.isfinite(float(candidate)):
                        return s
                except ValueError:
                    pass
        return "'" + s
    return s


def decode_text_bytes(raw):
    """Decode instrument UTF-8 (with or without BOM) with Windows-1252 fallback."""
    if raw.startswith(b'\xef\xbb\xbf'):
        return raw.decode('utf-8-sig')
    try:
        return raw.decode('utf-8')
    except UnicodeDecodeError:
        return raw.decode('cp1252')


def safe_csv_row(row):
    return {k: safe_csv_cell(v) for k, v in row.items()}


def sanitize_df_for_csv(df):
    """Return a copy of a pandas DataFrame with string/object cells neutralized against CSV formula injection."""
    out = df.copy()
    for col_name in list(out.columns):
        kind = getattr(out[col_name].dtype, 'kind', '')
        if kind not in ('i', 'u', 'f', 'c', 'b'):
            out[col_name] = out[col_name].map(safe_csv_cell)
    new_cols = [safe_csv_cell(c) if isinstance(c, str) else c for c in out.columns]
    out.columns = new_cols
    return out


_MACOS_ROOT_SYMLINKS = frozenset({
    ('/var', 'private/var'),
    ('/tmp', 'private/tmp'),
    ('/etc', 'private/etc'),
})


def check_no_symlink_ancestors(path):
    """Reject symlinked target files or any symlinked directory component (except macOS /var, /tmp, /etc aliases)."""
    p = os.path.abspath(os.fspath(path))
    parts = [seg for seg in p.split(os.sep) if seg]
    cur = os.sep
    for idx, seg in enumerate(parts):
        cur = os.path.join(cur, seg)
        if os.path.islink(cur):
            if idx == 0:
                try:
                    if (cur, os.readlink(cur)) in _MACOS_ROOT_SYMLINKS:
                        continue
                except OSError:
                    pass
            is_target = (idx == len(parts) - 1)
            kind = 'target' if is_target else 'directory'
            raise SkillError('INVALID_ARGUMENT', f'refusing to access symlink {kind}: {os.path.basename(cur)}')
    return p


def reject_symlink_path(path):
    """Reject symlinked target files or symlinked ancestor directories."""
    return check_no_symlink_ancestors(path)


def open_regular_nofollow(path):
    """Atomically open a regular file with O_NOFOLLOW | O_NONBLOCK, refusing symlinks, FIFOs, sockets, and devices."""
    target = check_no_symlink_ancestors(path)
    flags = os.O_RDONLY | getattr(os, 'O_NOFOLLOW', 0) | getattr(os, 'O_NONBLOCK', 0)
    try:
        fd = os.open(target, flags)
    except OSError as exc:
        if exc.errno in (errno.ELOOP, getattr(errno, 'EMLINK', -1)):
            raise SkillError('INVALID_ARGUMENT', f'refusing to access symlink target: {os.path.basename(target)}') from None
        if exc.errno == errno.EISDIR:
            raise SkillError('INVALID_ARGUMENT', f'expected a regular file, got directory: {os.path.basename(target)}') from None
        if exc.errno == errno.ENOENT:
            if os.path.islink(target):
                raise SkillError('INVALID_ARGUMENT', f'refusing to access dangling symlink: {os.path.basename(target)}') from None
            raise SkillError('NOT_FOUND', f'file not found: {os.path.basename(target)}') from None
        raise SkillError('INVALID_ARGUMENT', f'cannot open {os.path.basename(target)}: {exc.strerror or exc}') from None

    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            kind = (
                'FIFO/pipe' if stat.S_ISFIFO(st.st_mode)
                else 'symlink' if stat.S_ISLNK(st.st_mode)
                else 'directory' if stat.S_ISDIR(st.st_mode)
                else 'socket' if stat.S_ISSOCK(st.st_mode)
                else 'device/special file'
            )
            raise SkillError('INVALID_ARGUMENT', f'refusing non-regular {kind}: {os.path.basename(target)}')
        try:
            cur_fl = fcntl.fcntl(fd, fcntl.F_GETFL)
            if cur_fl & os.O_NONBLOCK:
                fcntl.fcntl(fd, fcntl.F_SETFL, cur_fl & ~os.O_NONBLOCK)
        except OSError:
            pass
        return os.fdopen(fd, 'rb'), int(st.st_size)
    except BaseException:
        try:
            os.close(fd)
        except OSError:
            pass
        raise


def atomic_write_bytes(path, payload, mode=0o600):
    """Write bytes atomically via a 0o600 O_EXCL sibling temp file without following symlinks or overwriting FIFOs."""
    target = check_no_symlink_ancestors(path)
    parent = os.path.dirname(target)
    if parent:
        os.makedirs(parent, exist_ok=True)
        check_no_symlink_ancestors(parent)
    if os.path.lexists(target):
        st = os.lstat(target)
        if stat.S_ISLNK(st.st_mode):
            raise SkillError('INVALID_ARGUMENT', f'refusing to overwrite symlink target: {os.path.basename(target)}')
        if not stat.S_ISREG(st.st_mode):
            raise SkillError('INVALID_ARGUMENT', f'refusing to overwrite non-regular file: {os.path.basename(target)}')
    tmp_path = os.path.join(parent, f'.{os.path.basename(target)}.tmp.{os.getpid()}.{secrets.token_hex(6)}')
    open_flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, 'O_NOFOLLOW', 0)
    fd = os.open(tmp_path, open_flags, mode)
    try:
        try:
            os.fchmod(fd, mode)
        except OSError:
            pass
        with os.fdopen(fd, 'wb') as fh:
            fh.write(payload)
            fh.flush()
            os.fsync(fh.fileno())
        if os.path.lexists(target):
            st2 = os.lstat(target)
            if stat.S_ISLNK(st2.st_mode) or not stat.S_ISREG(st2.st_mode):
                raise SkillError('INVALID_ARGUMENT', f'refusing to overwrite non-regular target: {os.path.basename(target)}')
        os.replace(tmp_path, target)
    except BaseException:
        try:
            if os.path.lexists(tmp_path):
                os.unlink(tmp_path)
        except OSError:
            pass
        raise


def atomic_write_text(path, text, mode=0o600):
    atomic_write_bytes(path, text.encode('utf-8'), mode=mode)


def write_safe_csv(path, rows, fieldnames=None):
    """Atomically write formula-escaped rows to CSV without following symlinks."""
    if not rows and not fieldnames:
        return
    if fieldnames is None:
        fieldnames = list(dict.fromkeys(k for r in rows for k in r))
    buf = io.StringIO()
    safe_headers = [safe_csv_cell(h) if isinstance(h, str) else h for h in fieldnames]
    header_map = dict(zip(fieldnames, safe_headers))
    writer = csv.DictWriter(buf, fieldnames=safe_headers, extrasaction='ignore', lineterminator='\n')
    writer.writeheader()
    for r in rows:
        writer.writerow({header_map[k]: safe_csv_cell(r.get(k)) for k in fieldnames if k in r})
    atomic_write_text(path, buf.getvalue())


def write_safe_df_csv(df, path, index=False):
    """Atomically write a sanitized pandas DataFrame to CSV without following symlinks."""
    buf = io.StringIO()
    sanitize_df_for_csv(df).to_csv(buf, index=index, lineterminator='\n')
    atomic_write_text(path, buf.getvalue())


def dump(obj, path):
    text = json.dumps(clean(obj), indent=1, ensure_ascii=False, allow_nan=False) + '\n'
    atomic_write_text(path, text)


_EXTRA_MEDIA_TYPES = {
    '.yaml': 'application/yaml',
    '.yml': 'application/yaml',
    '.scn': 'application/octet-stream',
    '.tif': 'image/tiff',
    '.tiff': 'image/tiff',
    '.csv': 'text/csv',
    '.json': 'application/json',
    '.pdf': 'application/pdf',
    '.png': 'image/png',
    '.txt': 'text/plain',
    '.xls': 'application/vnd.ms-excel',
    '.xlsx': 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',
}


def normalize_media_type(filename_or_type):
    """Normalize a guessed or explicit media type to match envelope.v1.schema.json."""
    s = str(filename_or_type)
    ext = os.path.splitext(s)[1].lower()
    if ext in _EXTRA_MEDIA_TYPES and '/' not in s:
        return _EXTRA_MEDIA_TYPES[ext]
    guessed = mimetypes.guess_type(s)[0]
    raw = guessed or (_EXTRA_MEDIA_TYPES.get(ext)) or (s if '/' in s else 'application/octet-stream')
    norm = raw.split(';', 1)[0].strip().lower()
    return norm if MEDIA_TYPE_RE.fullmatch(norm) else 'application/octet-stream'


def sha256_and_size(path):
    """Compute (sha256_hex, size_bytes) of a regular file opened with O_NOFOLLOW (refusing symlinks & FIFOs)."""
    fh, size_bytes = open_regular_nofollow(path)
    h = hashlib.sha256()
    total = 0
    with fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
            total += len(block)
    return h.hexdigest(), total


def sha256(path):
    return sha256_and_size(path)[0]


def _reject_json_constant(token):
    raise ValueError(f'non-standard JSON token {token!r} is forbidden')


def _reject_duplicate_json_keys(pairs):
    out = {}
    for k, v in pairs:
        if not isinstance(k, str) or not k:
            raise ValueError(f'invalid empty or non-string JSON key {k!r}')
        if k in out:
            raise ValueError(f'duplicate JSON key {k!r}')
        out[k] = v
    return out


def strict_json_loads(raw):
    """Parse strict RFC 8259 JSON, rejecting NaN/Infinity constants and duplicate object keys."""
    if isinstance(raw, (bytes, bytearray)):
        raw = raw.decode('utf-8')
    return json.loads(raw, parse_constant=_reject_json_constant, object_pairs_hook=_reject_duplicate_json_keys)


class _StrictYamlLoader(yaml.SafeLoader):
    def __init__(self, stream):
        super().__init__(stream)
        self._composed_node_count = 0
        self._constructed_node_count = 0

    def compose_node(self, parent, index):
        if self.check_event(yaml.AliasEvent):
            raise SkillError('INVALID_ARGUMENT', 'YAML aliases (*anchor) are forbidden')
        event = self.peek_event()
        if getattr(event, 'anchor', None) is not None:
            raise SkillError('INVALID_ARGUMENT', f'YAML anchors (&{event.anchor}) are forbidden')
        self._composed_node_count += 1
        if self._composed_node_count > MAX_YAML_NODES:
            raise SkillError('INVALID_ARGUMENT', f'YAML node count exceeded limit ({MAX_YAML_NODES})')
        return super().compose_node(parent, index)

    def construct_object(self, node, deep=False):
        self._constructed_node_count += 1
        if self._constructed_node_count > MAX_YAML_NODES:
            raise SkillError('INVALID_ARGUMENT', f'YAML node/alias expansion exceeded limit ({MAX_YAML_NODES})')
        return super().construct_object(node, deep=deep)


def _verify_yaml_tree_budget(root, limit=MAX_YAML_NODES):
    """Defense-in-depth check ensuring parsed YAML has no reference cycles and <= limit total expanded nodes."""
    count = 0
    # Stack entries: (obj, entering_bool)
    active_ids = set()
    stack = [(root, True)]
    while stack:
        obj, entering = stack.pop()
        if not entering:
            active_ids.discard(id(obj))
            continue
        count += 1
        if count > limit:
            raise SkillError('INVALID_ARGUMENT', f'YAML expanded node count exceeded limit ({limit})')
        if isinstance(obj, dict):
            oid = id(obj)
            if oid in active_ids:
                raise SkillError('INVALID_ARGUMENT', 'YAML reference cycle detected')
            active_ids.add(oid)
            stack.append((obj, False))
            for k, v in obj.items():
                count += 1
                if count > limit:
                    raise SkillError('INVALID_ARGUMENT', f'YAML expanded node count exceeded limit ({limit})')
                stack.append((v, True))
        elif isinstance(obj, (list, tuple)):
            oid = id(obj)
            if oid in active_ids:
                raise SkillError('INVALID_ARGUMENT', 'YAML reference cycle detected')
            active_ids.add(oid)
            stack.append((obj, False))
            for item in obj:
                stack.append((item, True))


def _construct_strict_yaml_mapping(loader, node, deep=False):
    loader.flatten_mapping(node)
    mapping = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if not isinstance(key, str) or not key.strip() or key != key.strip():
            raise SkillError('INVALID_ARGUMENT', f'malformed YAML key {key!r}: keys must be trimmed non-empty strings')
        if key in mapping:
            raise SkillError('INVALID_ARGUMENT', f'duplicate YAML key {key!r}')
        mapping[key] = loader.construct_object(value_node, deep=deep)
    return mapping


_StrictYamlLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _construct_strict_yaml_mapping)


def parse_strict_yaml(text, source_name='config.yaml'):
    """Parse YAML config strictly: bounded size, no anchors/aliases, top-level mapping, no duplicate keys."""
    if isinstance(text, (bytes, bytearray)):
        if len(text) > MAX_YAML_BYTES:
            raise SkillError('INVALID_ARGUMENT', f'{source_name}: YAML size exceeds {MAX_YAML_BYTES} bytes')
    elif isinstance(text, str) and len(text.encode('utf-8')) > MAX_YAML_BYTES:
        raise SkillError('INVALID_ARGUMENT', f'{source_name}: YAML size exceeds {MAX_YAML_BYTES} bytes')
    try:
        doc = yaml.load(text, Loader=_StrictYamlLoader)
    except SkillError:
        raise
    except yaml.YAMLError as exc:
        first_line = str(exc).splitlines()[0][:200]
        raise SkillError('INVALID_ARGUMENT', f'{source_name}: malformed YAML syntax ({first_line})') from None
    if not isinstance(doc, dict):
        raise SkillError('INVALID_ARGUMENT', f'{source_name}: top-level YAML document must be a mapping')
    _verify_yaml_tree_budget(doc, MAX_YAML_NODES)
    return doc


def load_strict_yaml(path):
    """Read a regular non-symlink YAML file (<= 4 MiB) via O_NOFOLLOW and parse strictly."""
    fh, size_b = open_regular_nofollow(path)
    with fh:
        if size_b > MAX_YAML_BYTES:
            raise SkillError('INVALID_ARGUMENT', f'{os.path.basename(os.fspath(path))}: YAML size exceeds {MAX_YAML_BYTES} bytes')
        raw = fh.read(MAX_YAML_BYTES + 1)
    if len(raw) > MAX_YAML_BYTES:
        raise SkillError('INVALID_ARGUMENT', f'{os.path.basename(os.fspath(path))}: YAML size exceeds {MAX_YAML_BYTES} bytes')
    try:
        text = raw.decode('utf-8')
    except UnicodeDecodeError as exc:
        raise SkillError('INVALID_ARGUMENT', f'{os.path.basename(os.fspath(path))}: invalid UTF-8 in YAML ({exc})') from None
    return parse_strict_yaml(text, source_name=os.path.basename(os.fspath(path)))


def require_mapping_keys(obj, where, allowed, required=()):
    """Fail closed with SkillError if obj is not a dict, is missing required keys, or contains unknown keys."""
    if not isinstance(obj, dict):
        raise SkillError('INVALID_ARGUMENT', f'{where}: expected a mapping, got {type(obj).__name__}')
    for k in obj:
        if not isinstance(k, str) or not k.strip() or k != k.strip():
            raise SkillError('INVALID_ARGUMENT', f'{where}: malformed key {k!r}')
    extra = set(obj.keys()) - set(allowed)
    if extra:
        raise SkillError('INVALID_ARGUMENT', f'{where}: unknown key(s): {", ".join(sorted(map(str, extra)))}')
    missing = [k for k in required if k not in obj or obj[k] is None]
    if missing:
        raise SkillError('INVALID_ARGUMENT', f'{where}: missing required key(s): {", ".join(missing)}')
    return obj


def uuid7():
    n = (int(time.time() * 1000) & (2 ** 48 - 1)) << 80 | secrets.randbits(80)
    return str(uuid.UUID(int=(n & ~(0xF << 76) & ~(0x3 << 62)) | 0x7 << 76 | 0x2 << 62))


def mean_bound(values, ops):
    """Mean of values that may be limits. Returns (mean, op): '' if all are plain, the shared direction
    if the limits agree, '~' (no usable limit) if they point both ways."""
    ops = {o for o in ops if o}
    op = '' if not ops else ops.pop() if len(ops) == 1 else '~'
    return (float(np.mean(values)) if len(values) else float('nan')), op


FLIP = {'>=': '<=', '<=': '>=', '': '', '~': '~'}     # direction of 1/x


# ------------------------------------------------------------------ study design & envelope validation
def check_design(d, require_inferential=False):
    """Validate a design.v1 block against closed-schema rules; returns counts of independent units and samples."""
    bad = lambda msg, code='INVALID_ARGUMENT': SkillError(code, 'design: ' + msg)
    if not isinstance(d, dict):
        raise bad('design must be an object')
    if 'schemaVersion' in d and d.get('schemaVersion') != 'design.v1':
        raise bad('schemaVersion must be "design.v1"')
    extra_top = set(d.keys()) - ALLOWED_DESIGN_KEYS
    if extra_top:
        raise bad(f'unknown field(s): {", ".join(sorted(map(str, extra_top)))}')
    exp_unit = d.get('experimentalUnit')
    if not isinstance(exp_unit, str) or not ID_RE.fullmatch(exp_unit):
        raise bad('experimentalUnit is required (e.g. mouse, donor, plate)')
    if d.get('unitVsCondition') not in ('nested', 'crossed'):
        raise bad('unitVsCondition must be nested or crossed')
    if d.get('source') not in ('user_confirmed', 'inferred_from_filename'):
        raise bad('source must be user_confirmed or inferred_from_filename')
    samples = d.get('samples')
    if not isinstance(samples, list) or not samples:
        raise bad('samples must be a non-empty list')

    seen_samples = {}
    conditions = {}
    for s in samples:
        if not isinstance(s, dict):
            raise bad('every sample entry must be an object')
        extra_sample = set(s.keys()) - ALLOWED_DESIGN_SAMPLE_KEYS
        if extra_sample:
            raise bad(f'sample has unknown field(s): {", ".join(sorted(map(str, extra_sample)))}')
        for key in ('sampleId', 'unitId'):
            val = s.get(key)
            if not isinstance(val, str) or not ID_RE.fullmatch(val):
                raise bad(f'every sample needs a {key} that starts with a letter (letters, digits, _ and -)')
        sid = s['sampleId']
        if sid in seen_samples:
            raise bad(f'duplicate sampleId {sid!r}')
        cond = s.get('condition')
        if not isinstance(cond, str) or not cond.strip() or s.get('role') not in ROLES:
            raise bad(f'every sample needs a non-empty string condition and a role ({", ".join(ROLES)})')
        for opt_key in ('batch', 'cage', 'timepoint', 'exclusionReason'):
            if opt_key in s and not isinstance(s[opt_key], str):
                raise bad(f'sample {sid!r} {opt_key} must be a string')
        if 'technicalRepOf' in s and s['technicalRepOf'] is not None:
            rep = s['technicalRepOf']
            if not isinstance(rep, str) or not ID_RE.fullmatch(rep):
                raise bad(f'sample {sid!r} technicalRepOf must match sampleId format or be null')
        seen_samples[sid] = s
        if s['role'] != 'excluded':
            conditions.setdefault(s['unitId'], set()).add(cond)

    for sid, s in seen_samples.items():
        rep = s.get('technicalRepOf')
        if rep is not None:
            if rep == sid:
                raise bad(f'sample {sid!r} technicalRepOf cannot reference itself')
            if rep not in seen_samples:
                raise bad(f'sample {sid!r} technicalRepOf references unknown sampleId {rep!r}')
            if seen_samples[rep]['unitId'] != s['unitId']:
                raise bad(f'sample {sid!r} technicalRepOf {rep!r} belongs to a different unitId')
            if seen_samples[rep]['role'] == 'excluded':
                raise bad(f'sample {sid!r} technicalRepOf {rep!r} cannot target an excluded sample')
            visited = {sid}
            cur = rep
            while cur is not None:
                if cur in visited:
                    raise bad(f'sample {sid!r} participates in a technicalRepOf cycle')
                visited.add(cur)
                cur = seen_samples[cur].get('technicalRepOf')

    if d['unitVsCondition'] == 'nested' and any(len(c) > 1 for c in conditions.values()):
        raise bad('a unit appears under more than one condition; use crossed or fix unitId', 'DESIGN_CROSSED_CONFLICT')

    n_units = len(conditions)
    n_samples = sum(s['role'] != 'excluded' for s in samples)
    if n_samples == 0 or n_units == 0:
        raise bad('all samples are excluded; at least one active experimental unit is required')
    if d['unitVsCondition'] == 'crossed' and not any(len(c) > 1 for c in conditions.values()):
        raise bad('unitVsCondition is crossed, but no active unit appears under more than one condition; use nested or fix unitId')
    if require_inferential and n_units < 2:
        raise bad('inferential comparison requires at least 2 independent experimental units', 'DESIGN_INSUFFICIENT_UNITS')

    return dict(
        experimentalUnit=exp_unit,
        unitVsCondition=d['unitVsCondition'],
        source=d['source'],
        nUnits=n_units,
        nSamples=n_samples,
    )


def validate_envelope(doc):
    """Validate an envelope dict strictly against closed envelope.v1 rules (zero external runtime deps)."""
    def fail(msg):
        raise ValueError(f'envelope.v1 validation failed: {msg}')

    if not isinstance(doc, dict):
        fail('root must be an object')
    missing_top = ALLOWED_ENVELOPE_KEYS - set(doc.keys())
    extra_top = set(doc.keys()) - ALLOWED_ENVELOPE_KEYS
    if missing_top:
        fail(f'missing required field(s): {", ".join(sorted(missing_top))}')
    if extra_top:
        fail(f'unexpected field(s): {", ".join(sorted(extra_top))}')
    if doc['schemaVersion'] != 'envelope.v1':
        fail('schemaVersion must be "envelope.v1"')
    if not isinstance(doc['runId'], str) or not UUID7_RE.fullmatch(doc['runId']):
        fail('runId must be a lowercase UUIDv7')
    for k in ('app', 'tool'):
        if not isinstance(doc[k], str) or not doc[k]:
            fail(f'{k} must be a non-empty string')
    if doc['studyState'] not in STUDY_STATES:
        fail(f'studyState must be one of {STUDY_STATES}')
    for k in ('attemptIndex', 'attemptCount'):
        if not _is_int(doc[k]) or doc[k] < 1:
            fail(f'{k} must be an integer >= 1')
    if doc['attemptCount'] < doc['attemptIndex']:
        fail('attemptCount must be >= attemptIndex')

    cal = doc['calibration']
    if not isinstance(cal, dict):
        fail('calibration must be an object')
    allowed_cal = {'status', 'umPerPx', 'source', 'originalUnit', 'missingReason'}
    if not {'status', 'umPerPx'} <= set(cal.keys()) or (set(cal.keys()) - allowed_cal):
        fail('calibration keys invalid')
    if cal['status'] not in CALIBRATION_STATUSES:
        fail('calibration.status invalid')
    um = cal['umPerPx']
    if um is not None and (not _is_real_number(um) or um <= 0):
        fail('calibration.umPerPx must be > 0 or null')
    if cal['status'] in ('measured', 'bound') and um is None:
        fail(f'calibration.status={cal["status"]} requires numeric umPerPx > 0')
    if cal['status'] == 'refused' and um is not None:
        fail('calibration.status=refused requires umPerPx=null')
    if 'source' in cal:
        if cal['source'] not in CALIBRATION_SOURCES:
            fail('calibration.source invalid')
        if cal['source'] == 'missing' and (cal['status'] != 'refused' or um is not None):
            fail('calibration.source=missing requires status=refused and umPerPx=null')
    if 'originalUnit' in cal and cal['originalUnit'] not in CALIBRATION_UNITS:
        fail('calibration.originalUnit invalid')
    if 'missingReason' in cal and not isinstance(cal['missingReason'], str):
        fail('calibration.missingReason must be a string')

    sc = doc['styleContract']
    if not isinstance(sc, dict):
        fail('styleContract must be an object')
    allowed_sc = {'paletteId', 'fontFloorPt', 'paletteColors', 'journalPreset'}
    if not {'paletteId', 'fontFloorPt', 'paletteColors'} <= set(sc.keys()) or (set(sc.keys()) - allowed_sc):
        fail('styleContract keys invalid')
    if not isinstance(sc['paletteId'], str) or not sc['paletteId']:
        fail('styleContract.paletteId invalid')
    if not _is_real_number(sc['fontFloorPt']) or sc['fontFloorPt'] < 7:
        fail('styleContract.fontFloorPt must be >= 7')
    if not isinstance(sc['paletteColors'], list) or not all(isinstance(c, str) and c for c in sc['paletteColors']):
        fail('styleContract.paletteColors invalid')
    if 'journalPreset' in sc and (not isinstance(sc['journalPreset'], str) or not sc['journalPreset']):
        fail('styleContract.journalPreset invalid')

    if not isinstance(doc['measurements'], list):
        fail('measurements must be an array')
    allowed_m = {'metric', 'value', 'unit', 'status', 'boundOp', 'denominator', 'missing'}
    for idx, m in enumerate(doc['measurements']):
        if not isinstance(m, dict) or not {'metric', 'value', 'unit', 'status'} <= set(m.keys()) or (set(m.keys()) - allowed_m):
            fail(f'measurements/{idx} keys invalid')
        if not isinstance(m['metric'], str) or not m['metric']:
            fail(f'measurements/{idx}/metric invalid')
        if not isinstance(m['unit'], str) or not m['unit']:
            fail(f'measurements/{idx}/unit invalid')
        if m['status'] not in ('measured', 'bound', 'refused'):
            fail(f'measurements/{idx}/status invalid')
        v = m['value']
        if v is not None and not _is_real_number(v):
            fail(f'measurements/{idx}/value must be a finite number or null')
        if m['status'] == 'measured' and v is None:
            fail(f'measurements/{idx}/value required when status=measured')
        if m['status'] == 'bound':
            if v is None or m.get('boundOp') not in BOUND_OPS:
                fail(f'measurements/{idx} bound requires numeric value and boundOp')
        if m['status'] == 'refused' and v is not None:
            fail(f'measurements/{idx}/value must be null when status=refused')
        if 'boundOp' in m and m['boundOp'] not in BOUND_OPS:
            fail(f'measurements/{idx}/boundOp invalid')
        if 'denominator' in m and not _is_real_number(m['denominator']):
            fail(f'measurements/{idx}/denominator must be a finite number')
        if 'missing' in m and (not isinstance(m['missing'], list) or not all(isinstance(x, str) and x for x in m['missing'])):
            fail(f'measurements/{idx}/missing invalid')

    data = doc['data']
    if not isinstance(data, dict):
        fail('data must be an object')
    allowed_data = {'asset_id', 'assetId', 'channels', 'columns', 'rows', 'metrics', 'metadata'}
    if set(data.keys()) - allowed_data:
        fail('data has unexpected keys')
    for k in ('asset_id', 'assetId'):
        if k in data and (not isinstance(data[k], str) or not data[k]):
            fail(f'data.{k} invalid')
    for k in ('channels', 'columns'):
        if k in data and (not isinstance(data[k], list) or not all(isinstance(x, str) and x for x in data[k])):
            fail(f'data.{k} invalid')
    if 'rows' in data:
        if not isinstance(data['rows'], list) or not all(
            isinstance(r, list) and all(x is None or _is_real_number(x) for x in r) for r in data['rows']
        ):
            fail('data.rows invalid')
    if 'metrics' in data:
        if not isinstance(data['metrics'], dict) or not all(
            isinstance(k, str) and k and (v is None or _is_real_number(v)) for k, v in data['metrics'].items()
        ):
            fail('data.metrics invalid')
    if 'metadata' in data:
        if not isinstance(data['metadata'], dict) or not all(
            isinstance(k, str) and k and _is_real_number(v) for k, v in data['metadata'].items()
        ):
            fail('data.metadata invalid')

    if not isinstance(doc['untrusted'], list):
        fail('untrusted must be an array')
    req_u = {'ref', 'field', 'chars', 'flags', 'text'}
    for idx, u in enumerate(doc['untrusted']):
        if not isinstance(u, dict) or set(u.keys()) != req_u:
            fail(f'untrusted/{idx} keys invalid')
        if not isinstance(u['ref'], str) or not u['ref'] or not isinstance(u['field'], str) or not u['field']:
            fail(f'untrusted/{idx} ref/field invalid')
        if not _is_int(u['chars']) or u['chars'] < 0:
            fail(f'untrusted/{idx}/chars invalid')
        if not isinstance(u['flags'], list) or not all(isinstance(x, str) and x for x in u['flags']):
            fail(f'untrusted/{idx}/flags invalid')
        if u['text'] is not None and not isinstance(u['text'], str):
            fail(f'untrusted/{idx}/text invalid')

    if not isinstance(doc['artifacts'], list):
        fail('artifacts must be an array')
    req_a = {'artifactId', 'vaultUri', 'mediaType', 'sha256', 'scope'}
    for idx, a in enumerate(doc['artifacts']):
        if not isinstance(a, dict) or set(a.keys()) != req_a:
            fail(f'artifacts/{idx} keys invalid')
        if not isinstance(a['artifactId'], str) or not a['artifactId']:
            fail(f'artifacts/{idx}/artifactId invalid')
        if not isinstance(a['vaultUri'], str) or not a['vaultUri'].startswith('vault://') or len(a['vaultUri']) <= 8:
            fail(f'artifacts/{idx}/vaultUri invalid')
        if not isinstance(a['mediaType'], str) or not MEDIA_TYPE_RE.fullmatch(a['mediaType']):
            fail(f'artifacts/{idx}/mediaType invalid: {a.get("mediaType")!r}')
        if not isinstance(a['sha256'], str) or not SHA256_RE.fullmatch(a['sha256']):
            fail(f'artifacts/{idx}/sha256 invalid')
        if a['scope'] not in ARTIFACT_SCOPES:
            fail(f'artifacts/{idx}/scope invalid')

    qc = doc['qc']
    if not isinstance(qc, dict) or set(qc.keys()) != {'auto', 'findings'}:
        fail('qc keys invalid')
    if qc['auto'] not in QC_AUTO_STATES:
        fail('qc.auto invalid')
    if not isinstance(qc['findings'], list) or not all(isinstance(x, str) and x for x in qc['findings']):
        fail('qc.findings invalid')


def study_state(cfg):
    """EXPLORATORY unless the config names the plan that was fixed before the data were seen."""
    if not isinstance(cfg, dict):
        raise SkillError('INVALID_ARGUMENT', 'config must be a mapping')
    raw_st = cfg.get('study')
    if raw_st is None:
        return 'EXPLORATORY'
    require_mapping_keys(raw_st, 'study', ALLOWED_STUDY_KEYS)
    state = raw_st.get('state', 'EXPLORATORY')
    if state not in STUDY_STATES:
        raise SkillError('INVALID_ARGUMENT', f'study.state must be one of {", ".join(STUDY_STATES)}')
    if state != 'EXPLORATORY' and not re.fullmatch(r'[0-9a-f]{64}', str(raw_st.get('plan_sha256', ''))):
        raise SkillError('INVALID_ARGUMENT', f'study.state {state} needs study.plan_sha256, the SHA-256 of the written plan')
    if 'plan_sha256' in raw_st and raw_st['plan_sha256'] is not None:
        if not isinstance(raw_st['plan_sha256'], str) or not SHA256_RE.fullmatch(raw_st['plan_sha256']):
            raise SkillError('INVALID_ARGUMENT', 'study.plan_sha256 must be a 64-character lowercase hex SHA-256')
    return state


# ------------------------------------------------------------------ run record
class Run:
    def __init__(self, tool, outdir, cfg=None):
        if cfg is None:
            cfg = {}
        elif not isinstance(cfg, dict):
            raise SkillError('INVALID_ARGUMENT', 'config must be a mapping')
        raw_outdir = check_no_symlink_ancestors(outdir)
        self.tool, self.outdir = tool, raw_outdir
        self.state = study_state(cfg)
        self.design = check_design(cfg['design']) if cfg.get('design') is not None else None
        self.calibration = dict(status='refused', umPerPx=None, source='missing', missingReason='no image scale in this analysis')
        self.controls = dict(present=[], missing=[])
        self.checks, self.metrics, self.tables, self.inputs, self.handles = [], [], [], [], {}
        existing_osi = os.path.join(self.outdir, 'run.osi.json')
        self.attempt = 1
        if os.path.lexists(existing_osi):
            fh_old, _ = open_regular_nofollow(existing_osi)
            with fh_old:
                raw_old = fh_old.read()
            try:    # reruns into the same folder are counted; the vault ledger is the full record
                self.attempt = max(1, int(strict_json_loads(raw_old)['attemptIndex']) + 1)
            except (ValueError, KeyError, TypeError):
                self.attempt = 1
        labstyle.forget(self.outdir)

    def handle(self, name):
        if name is None:
            return None
        return self.handles.setdefault(str(name), 'a_' + secrets.token_hex(6))

    def input(self, path):
        self.inputs.append(dict(file=os.path.basename(path), sha256=sha256(path)))

    def control(self, kind, present):
        self.controls['present' if present else 'missing'].append(kind)

    def check(self, check, status, sample=None, detail=None):
        assert status in CHECK_STATES, status
        self.checks.append(dict(id=check, status=status, sample=sample, detail=detail))

    def metric(self, name, value, unit, sample=None, bound='', claim='verified', denominator=None, missing=()):
        assert claim in CLAIMS, claim
        if isinstance(value, (bool, np.bool_)):
            raise SkillError('INVALID_ARGUMENT', f'metric {name}: boolean value is not a valid measurement')
        if isinstance(denominator, (bool, np.bool_)):
            raise SkillError('INVALID_ARGUMENT', f'metric {name}: boolean denominator is not valid')
        value = clean(value)
        denom = clean(denominator)
        missing = list(missing)
        if value is None or missing or bound == '~':
            status, value = 'refused', None
            missing = missing or (['a limit in one direction'] if bound == '~' else ['a finite value'])
        else:
            status = 'bound' if bound else 'measured'
            assert not bound or bound in BOUND_OPS, bound
        self.metrics.append(dict(metric=name, sample=sample, value=value, unit=unit, status=status,
                                 bound=bound if status == 'bound' else None, claimType=claim,
                                 denominator=denom, missing=missing))

    def table(self, file, archetype=None):
        self.tables.append(dict(file=file, sigcurveArchetype=archetype))

    def qc(self):
        states = {c['status'] for c in self.checks}
        findings = [f"{c['id']}:{c['status']}" + (f"[{self.handle(c['sample'])}]" if c['sample'] else '')
                    for c in self.checks if c['status'] != 'pass']
        findings += [f'control_missing:{c}' for c in self.controls['missing']]
        return dict(auto='flagged' if (states - {'pass'}) or self.controls['missing'] else 'pass',
                    findings=list(dict.fromkeys(findings)))

    @staticmethod
    def _validate_rel_artifact_name(name):
        if not isinstance(name, str) or not name or os.path.isabs(name) or '\\' in name:
            raise SkillError('INVALID_ARGUMENT', f'invalid artifact filename: {name!r}')
        parts = name.split('/')
        if any(p in ('', '.', '..') for p in parts):
            raise SkillError('INVALID_ARGUMENT', f'invalid relative artifact path: {name!r}')
        return parts

    def _artifacts(self, files):
        """Only files inside the vault have a vault:// address; elsewhere the list stays empty."""
        root = os.environ.get('OSI_VAULT_ROOT')
        if not root or os.path.islink(root) or os.path.islink(self.outdir):
            return []
        real_root = os.path.realpath(root)
        real_out = os.path.realpath(self.outdir)
        rel = os.path.relpath(real_out, real_root)
        rel_parts = rel.split(os.sep)
        if rel_parts[0] in ('.', '..'):
            return []
        # Refuse any symlink component between real_root and outdir
        cur = real_root
        for seg in rel_parts:
            cur = os.path.join(cur, seg)
            if os.path.islink(cur):
                return []
        out = []
        for f in files:
            f_parts = self._validate_rel_artifact_name(f['file'])
            f_cur = real_out
            is_link = False
            for seg in f_parts:
                f_cur = os.path.join(f_cur, seg)
                if os.path.islink(f_cur):
                    is_link = True
                    break
            if is_link:
                raise SkillError('INVALID_ARGUMENT', f'refusing symlinked artifact inside vault: {f["file"]}')
            if os.path.exists(f_cur) and not os.path.realpath(f_cur).startswith(real_root + os.sep):
                continue
            out.append(dict(
                artifactId=uuid7(),
                vaultUri='vault://' + '/'.join(rel_parts + f_parts),
                mediaType=normalize_media_type(f.get('mediaType') or f['file']),
                sha256=f['sha256'],
                scope='file-bytes',
            ))
        return out

    def envelope(self, files=()):
        rows = []
        for m in self.metrics:
            row = dict(metric=m['metric'] + (f"[{self.handle(m['sample'])}]" if m['sample'] else ''),
                       value=m['value'], unit=m['unit'], status=m['status'])
            if m['bound']:
                row['boundOp'] = m['bound']
            if m['denominator'] is not None:
                row['denominator'] = m['denominator']
            if m['missing']:
                row['missing'] = m['missing']
            rows.append(row)
        qc = self.qc()
        meta = dict(nMeasurements=len(rows))
        if self.design:
            meta.update(nUnits=self.design['nUnits'], nDesignSamples=self.design['nSamples'])
        env = dict(schemaVersion='envelope.v1', runId=uuid7(), app=APP, tool=self.tool, studyState=self.state,
                   attemptIndex=self.attempt, attemptCount=self.attempt, calibration=self.calibration,
                   styleContract=dict(paletteId='okabe-ito', paletteColors=labstyle.OKABE_ITO, fontFloorPt=labstyle.MIN_FONT),
                   measurements=rows, data=dict(metadata=meta),
                   untrusted=[dict(ref=h, field='sampleName', chars=len(n), flags=[], text=None) for n, h in self.handles.items()],
                   artifacts=self._artifacts(files), qc=qc)
        validate_envelope(env)
        return env

    def write(self, summary, file='summary.json'):
        figures = labstyle.saved(self.outdir)
        names = [t['file'] for t in self.tables] + [f[k] for f in figures for k in ('pdf', 'png') if f[k]]
        files = []
        for n in names:
            self._validate_rel_artifact_name(n)
            full = os.path.join(self.outdir, n)
            if os.path.islink(full):
                raise SkillError('INVALID_ARGUMENT', f'refusing symlinked output artifact: {n}')
            if os.path.exists(full):
                files.append(dict(file=n, sha256=sha256(full), mediaType=normalize_media_type(n)))
        env = self.envelope(files)
        extra_ctrl_details = {}
        if 'controls' in summary and summary['controls'] is not self.controls and summary['controls'] != self.controls:
            extra_ctrl_details['control_details'] = summary['controls']
        dump({**summary, **extra_ctrl_details, 'studyState': self.state, 'design': self.design, 'calibration': self.calibration,
              'controls': self.controls, 'qc': env['qc'], 'qcChecks': self.checks, 'metrics': self.metrics,
              'figures': figures, 'tables': self.tables, 'artifacts': files, 'inputs': self.inputs,
              'sampleHandles': {h: n for n, h in self.handles.items()}}, os.path.join(self.outdir, file))
        dump(env, os.path.join(self.outdir, 'run.osi.json'))
        return env
