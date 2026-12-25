#!/usr/bin/env python3
"""Spec-locked OSI Handoff v2 (`osi-handoff-v2`) exporter and verifier for lab-skills.

    python3 -m lab_skills export_handoff RUN_DIR --outdir DIR [OPTIONS]
    python3 -m lab_skills export_handoff --verify BUNDLE_DIR [--consumer SLUG]

Packages any validated lab-skills run (`qpcr-quant`, `tapestation-qc`, `library-quant`,
`cell-count`, `gel-quant`, `batch_qc_summary`) into spec-compliant `osi-handoff-v2`
directory bundles ready for zero-friction import into SigCurve (`osi.table/1`) and
FigSmith (`osi.panel.png/1`):

    <bundle_dir>/            (0700)
      envelope.json          (0600, exact RFC 8785 canonical JSON, no trailing newline)
      payload/               (0700)
        <fileName>           (0600, sanitized CSV or metadata-stripped PNG)
      receipts/              (0700)

Security and integrity invariants:
  - O_NOFOLLOW | O_NONBLOCK regular-file reads (no symlinks, FIFOs, sockets, or devices)
  - 0700 directories and 0600 atomic O_EXCL writes via staged atomic directory publish
  - Exact RFC 8785 (JCS) canonical JSON serialization (UTF-16 key order, ES6 numbers,
    strict refusal of NaN/Infinity/-Infinity and lone surrogates)
  - CSV formula neutralization and non-finite numeric token refusal for `osi.table/1`
  - PNG firewall matching osi-core (`sanitize_png_bytes`: IEEE 802.3 CRC-32, APNG refusal,
    no trailing bytes, allowlisted chunks only, EXIF/tEXt/iTXt/zTXt/iCCP/tIME stripped)
  - `summary_only` (default) and `strict_offline` host-path redaction (zero path leaks)
  - Explicit refusal when `qc.auto == "failed"` unless `--allow-failed-qc` is passed
    (tamper-evidently recorded in `provenance.runId` and `label`)
"""
import argparse
import csv
import datetime
import fcntl
import hashlib
import io
import json
import math
import os
import re
import secrets
import shutil
import stat
import struct
import sys
import unicodedata
import uuid
import zlib

import numpy as np
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import osi_run
from osi_run import SkillError

SCHEMA_VERSION = 'osi-handoff-v2'
FROM_APP = 'lab-skills'
DEFAULT_TABLE_CONSUMER = 'sigcurve'
DEFAULT_PANEL_CONSUMER = 'figsmith'

MAX_HANDOFF_BYTES = 512 * 1024 * 1024
MAX_PNG_BYTES = 64 * 1024 * 1024
MAX_PNG_PIXELS = 67_108_864
MAX_ENVELOPE_BYTES = 8 * 1024 * 1024
MAX_SAFE_INT = (1 << 53) - 1

PRIVACY_TIERS = ('summary_only', 'strict_offline')

PAYLOAD_CONTRACTS = (
    'osi.panel.svg/1',
    'osi.panel.svg-raster/1',
    'osi.panel.png/1',
    'osi.table/1',
    'osi.plate/1',
    'osi.roi/1',
    'osi.design/1',
)

UUID_RE = re.compile(r'^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$')
UUID7_RE = re.compile(r'^[0-9a-f]{8}-[0-9a-f]{4}-7[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$')
APP_SLUG_RE = re.compile(r'^[a-z0-9][a-z0-9-]{0,63}$')
MIME_TYPE_RE = re.compile(
    r'^[A-Za-z0-9][A-Za-z0-9!#$&^_.+-]{0,126}/[A-Za-z0-9][A-Za-z0-9!#$&^_.+-]{0,126}'
    r'(; *[A-Za-z0-9_.-]+=[ -~]+)*$'
)
LABEL_RE = re.compile(r'^[^\x00-\x1f\x7f]*$')
FILENAME_RE = re.compile(r'^[^.\\/:\x00-\x1f\x7f][^\\/:\x00-\x1f\x7f]*$')
SHA256_RE = re.compile(r'^[0-9a-f]{64}$')
RFC3339_RE = re.compile(
    r'^\d{4}-\d{2}-\d{2}[Tt]\d{2}:\d{2}:\d{2}(?:\.\d{1,9})?(?:[Zz]|[+-]\d{2}:\d{2})$'
)

ALLOWED_ENVELOPE_KEYS = frozenset({
    'schemaVersion',
    'handoffId',
    'fromApp',
    'toApp',
    'payloadContract',
    'mimeType',
    'label',
    'artifactId',
    'fileName',
    'sizeBytes',
    'rawSha256',
    'provenance',
    'createdAtIso',
    'cleanSha256',
    'calibration',
    'styleContract',
    'consumedAtIso',
})

REQUIRED_ENVELOPE_KEYS = frozenset({
    'schemaVersion',
    'handoffId',
    'fromApp',
    'toApp',
    'payloadContract',
    'mimeType',
    'label',
    'artifactId',
    'fileName',
    'sizeBytes',
    'rawSha256',
    'provenance',
    'createdAtIso',
})

ALLOWED_PROVENANCE_KEYS = frozenset({
    'sourceSha256',
    'rawInputSha256s',
    'reproScriptSha256',
    'runId',
    'designRef',
})

ALLOWED_CALIBRATION_KEYS = frozenset({
    'status',
    'umPerPx',
    'renderedWidthPx',
    'renderedHeightPx',
    'umPerExportedPx',
})

ALLOWED_STYLE_KEYS = frozenset({
    'paletteId',
    'fontFloorPt',
    'journalPreset',
})

ENVELOPE_FILENAMES = ('run.osi.json', 'batch.osi.json')
LOCAL_SUMMARY_FILENAMES = (
    'summary.json',
    'qc.json',
    'recount_summary.json',
    'provenance.json',
    'batch_qc.json',
)

PNG_SIGNATURE = b'\x89PNG\r\n\x1a\n'
PNG_ALLOWED_CHUNKS = frozenset({
    b'IHDR', b'PLTE', b'tRNS', b'gAMA', b'cHRM',
    b'sRGB', b'sBIT', b'bKGD', b'pHYs', b'IDAT', b'IEND',
})
PNG_FORBIDDEN_APNG_CHUNKS = frozenset({b'acTL', b'fcTL', b'fdAT'})

NON_FINITE_TOKENS = frozenset({
    'nan', '+nan', '-nan',
    'inf', '+inf', '-inf',
    'infinity', '+infinity', '-infinity',
})

# Path patterns matching osi-core has_absolute + common OS path forms (including |, <, {, = delimiters)
_PATH_TOKEN_RE = re.compile(
    r'(?i)(?:file:[^\s,;"\'<>{}|)\]]+|\\\\[^\s,;"\'<>{}|)\]]+|[A-Za-z]:[\\/][^\s,;"\'<>{}|)\]]+|~/[^\s,;"\'<>{}|)\]]*)'
)
_POSIX_ABS_RE = re.compile(
    r'(?:(?<=^)|(?<=[\s=("\':,;\[|<{]))/+(?:'
    r'\[REDACTED_PATH\]'
    r'|(?:Users|home|var|private|tmp|etc|opt|mnt|Volumes|gpfs|scratch|Library|root|proc|sys|dev)'
    r'(?:/[^\s,;"\'<>{}|)\]]*)?(?=$|[\s,;"\'<>{}|)\]])'
    r'|[A-Za-z0-9_.~-]+/[^\s,;"\'<>{}|)\]]+'
    r')'
)

QC_OVERRIDE_TAG = '#qc_override=allow_failed_qc'
QC_OVERRIDE_LABEL_PREFIX = '[QC-FAILED-OVERRIDE] '


# ------------------------------------------------------------------ RFC 8785 (JCS) canonical JSON
def _format_jcs_float(value):
    """Format a finite IEEE-754 double per RFC 8785 Section 3.2.2.3 (ECMA-262 Number::toString)."""
    if not math.isfinite(value):
        raise ValueError(f'non-finite float {value!r} is forbidden in RFC 8785 canonical JSON')
    if value == 0.0:
        return '0'
    neg = value < 0.0
    av = -value if neg else value
    s = repr(av)
    if 'e' in s or 'E' in s:
        mant, exp_s = s.lower().split('e', 1)
        exp_val = int(exp_s)
    else:
        mant, exp_val = s, 0
    if '.' in mant:
        int_p, frac_p = mant.split('.', 1)
        digits = int_p + frac_p
        n = len(int_p) + exp_val
    else:
        digits = mant
        n = len(mant) + exp_val

    # Strip leading zeros and adjust n accordingly; strip trailing zeros
    lead = len(digits) - len(digits.lstrip('0'))
    digits = digits[lead:]
    n -= lead
    digits = digits.rstrip('0')
    if not digits:
        return '0'
    k = len(digits)

    if k <= n <= 21:
        out = digits + ('0' * (n - k))
    elif 0 < n <= 21:
        out = digits[:n] + '.' + digits[n:]
    elif -6 < n <= 0:
        out = '0.' + ('0' * (-n)) + digits
    else:
        sig = digits if k == 1 else f'{digits[0]}.{digits[1:]}'
        e = n - 1
        sign_e = '+' if e > 0 else '-'
        out = f'{sig}e{sign_e}{abs(e)}'

    return ('-' + out) if neg else out


def _encode_jcs_string(s):
    """Encode a Python str per RFC 8785 Section 3.2.2.2, rejecting lone UTF-16 surrogates."""
    out = ['"']
    for ch in s:
        code = ord(ch)
        if 0xD800 <= code <= 0xDFFF:
            raise ValueError('lone UTF-16 surrogate is forbidden in RFC 8785 canonical JSON')
        if ch == '"':
            out.append('\\"')
        elif ch == '\\':
            out.append('\\\\')
        elif code == 0x08:
            out.append('\\b')
        elif code == 0x09:
            out.append('\\t')
        elif code == 0x0A:
            out.append('\\n')
        elif code == 0x0C:
            out.append('\\f')
        elif code == 0x0D:
            out.append('\\r')
        elif code < 0x20:
            out.append(f'\\u{code:04x}')
        else:
            out.append(ch)
    out.append('"')
    return ''.join(out)


def _jcs_key_sort_key(key):
    """RFC 8785 Section 3.2.3: sort object property names by UTF-16 code units."""
    for ch in key:
        if 0xD800 <= ord(ch) <= 0xDFFF:
            raise ValueError('lone UTF-16 surrogate in JSON object key')
    return key.encode('utf-16-be')


def canonical_json_rfc8785(obj):
    """Serialize obj to exact RFC 8785 (JCS) canonical JSON string (no trailing newline).

    Refuses NaN, Infinity, -Infinity, lone surrogates, non-string dict keys, and non-JSON types.
    """
    if isinstance(obj, np.generic):
        obj = obj.item()
    if obj is None:
        return 'null'
    if isinstance(obj, bool):
        return 'true' if obj else 'false'
    if isinstance(obj, int):
        if abs(obj) > MAX_SAFE_INT:
            raise ValueError(
                f'integer {obj} outside IEEE-754 safe range ±(2^53 - 1) is forbidden in RFC 8785 canonical JSON'
            )
        return str(obj)
    if isinstance(obj, float):
        return _format_jcs_float(obj)
    if isinstance(obj, str):
        return _encode_jcs_string(obj)
    if isinstance(obj, (list, tuple)):
        return '[' + ','.join(canonical_json_rfc8785(item) for item in obj) + ']'
    if isinstance(obj, dict):
        items = []
        for k, v in obj.items():
            if not isinstance(k, str):
                raise ValueError(f'RFC 8785 object key must be str, got {type(k).__name__}')
            items.append((_jcs_key_sort_key(k), k, v))
        items.sort(key=lambda pair: pair[0])
        return '{' + ','.join(f'{_encode_jcs_string(k)}:{canonical_json_rfc8785(v)}' for _, k, v in items) + '}'
    raise ValueError(f'non-JSON value of type {type(obj).__name__} is forbidden in RFC 8785 canonical JSON')


def canonical_json_bytes(obj):
    return canonical_json_rfc8785(obj).encode('utf-8')


def canonical_sha256(obj):
    return hashlib.sha256(canonical_json_bytes(obj)).hexdigest()


# ------------------------------------------------------------------ Path & privacy helpers
def has_absolute_path_in_str(s):
    """Superset of osi-core/src/handoff.rs::has_absolute that also detects |, <, {, = delimited host paths."""
    if '\\' in s:
        return True
    for w in s.split():
        if (
            w.startswith('/')
            or w.startswith('~/')
            or w[1:3] == ':/'
            or w[:5].lower() == 'file:'
        ):
            return True
    return (_PATH_TOKEN_RE.search(s) is not None) or (_POSIX_ABS_RE.search(s) is not None)


def _csv_cell_has_path_leak(cell):
    """Detect host path leaks in CSV cells without falsely flagging scientific units like 'cells /mL'."""
    if '\\' in cell:
        return True
    for w in cell.split():
        if w.startswith('~/') or w[1:3] == ':/' or w[:5].lower() == 'file:':
            return True
    return (_PATH_TOKEN_RE.search(cell) is not None) or (_POSIX_ABS_RE.search(cell) is not None)


def has_absolute_path(value):
    """Recursively check whether any string in value contains an absolute/home/Windows/file: path."""
    if isinstance(value, dict):
        return any(has_absolute_path(v) for v in value.values())
    if isinstance(value, (list, tuple)):
        return any(has_absolute_path(item) for item in value)
    if isinstance(value, str):
        return has_absolute_path_in_str(value)
    return False


def redact_paths_in_text(text):
    """Replace absolute POSIX, home (~/) , Windows drive, UNC, and file: paths with [REDACTED_PATH]."""
    if not isinstance(text, str) or not text:
        return text
    out = _PATH_TOKEN_RE.sub('[REDACTED_PATH]', text)
    out = _POSIX_ABS_RE.sub('[REDACTED_PATH]', out)
    if '\\' in out:
        # Neutralize any remaining Windows-style backslash path fragments
        out = re.sub(r'[^\s,;"\']*\\[^\s,;"\']*', '[REDACTED_PATH]', out)
    return out


def sanitize_label(label):
    """Return a clean NFC-normalized, control-char-free (C0+C1), path-free label (<= 512 chars)."""
    if not isinstance(label, str):
        label = str(label)
    if any(0xD800 <= ord(ch) <= 0xDFFF for ch in label):
        raise SkillError('INVALID_ARGUMENT', 'label contains a forbidden lone UTF-16 surrogate')
    cleaned = redact_paths_in_text(label)
    cleaned = ''.join(ch for ch in cleaned if unicodedata.category(ch) != 'Cc')
    cleaned = unicodedata.normalize('NFC', cleaned).strip()
    if len(cleaned) > 512:
        cleaned = cleaned[:512]
    if has_absolute_path_in_str(cleaned):
        raise SkillError('PRIVACY_VIOLATION', 'label contains a disallowed host path after redaction')
    return cleaned


# ------------------------------------------------------------------ Safe 0700/0600 IO
def _ensure_dir_0700(path, *, chmod_existing=False):
    """Create directory chain without following symlinks and enforce 0700 mode on created directories."""
    target = osi_run.check_no_symlink_ancestors(path)
    if os.path.lexists(target):
        st = os.lstat(target)
        if stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
            raise SkillError('INVALID_ARGUMENT', f'expected a regular directory: {os.path.basename(target)}')
        if chmod_existing:
            os.chmod(target, 0o700)
        return target
    parent = os.path.dirname(target)
    if parent and not os.path.exists(parent):
        _ensure_dir_0700(parent, chmod_existing=False)
    os.mkdir(target, 0o700)
    os.chmod(target, 0o700)
    return target


def _fsync_dir(path):
    flags = os.O_RDONLY | getattr(os, 'O_DIRECTORY', 0) | getattr(os, 'O_NOFOLLOW', 0)
    try:
        fd = os.open(path, flags)
    except OSError:
        return
    try:
        os.fsync(fd)
    except OSError:
        pass
    finally:
        os.close(fd)


def _read_regular_bounded(path, max_bytes):
    """Open regular file via O_NOFOLLOW | O_NONBLOCK and read at most max_bytes."""
    fh, size_b = osi_run.open_regular_nofollow(path)
    with fh:
        if size_b > max_bytes:
            raise SkillError('INVALID_ARGUMENT', f'{os.path.basename(os.fspath(path))}: exceeds size limit ({max_bytes} bytes)')
        data = fh.read(max_bytes + 1)
    if len(data) > max_bytes:
        raise SkillError('INVALID_ARGUMENT', f'{os.path.basename(os.fspath(path))}: exceeds size limit ({max_bytes} bytes)')
    return data


def _read_strict_json(path, max_bytes=MAX_ENVELOPE_BYTES):
    raw = _read_regular_bounded(path, max_bytes)
    try:
        doc = osi_run.strict_json_loads(raw)
    except Exception as exc:
        raise SkillError('INVALID_ARGUMENT', f'{os.path.basename(os.fspath(path))}: invalid strict JSON ({exc})') from None
    return doc, raw, hashlib.sha256(raw).hexdigest()


# ------------------------------------------------------------------ PNG firewall (matches osi-core)
def sanitize_png_bytes(raw_bytes, max_bytes=MAX_PNG_BYTES):
    """Validate static PNG (magic, chunk framing, IEEE 802.3 CRC-32, unique IHDR, non-empty IDAT,
    exact IEND, zero APNG chunks, valid deflate scanlines) and strip all ancillary metadata chunks
    (tEXt, zTXt, iTXt, eXIf, iCCP, tIME, vendor chunks).

    Returns (clean_bytes, width, height, stripped_chunk_types).
    Byte-for-byte compatible with OpenScienceInfra/crates/osi-core/src/svg_firewall.rs::sanitize_png.
    """
    if not isinstance(raw_bytes, (bytes, bytearray)):
        raise SkillError('INVALID_ARGUMENT', 'PNG payload must be bytes')
    data = bytes(raw_bytes)
    if len(data) > max_bytes or len(data) < 33 or not data.startswith(PNG_SIGNATURE):
        raise SkillError('INVALID_ARGUMENT', 'Invalid or unsupported PNG')

    out = bytearray(PNG_SIGNATURE)
    stripped = []
    pos = 8
    first = True
    saw_nonempty_idat = False
    reached_iend = False
    width = 0
    height = 0

    while pos < len(data):
        if pos + 12 > len(data):
            raise SkillError('INVALID_ARGUMENT', 'Invalid or truncated PNG chunk header')
        chunk_len = struct.unpack('>I', data[pos:pos + 4])[0]
        crc_offset = pos + 8 + chunk_len
        end = crc_offset + 4
        if end > len(data):
            raise SkillError('INVALID_ARGUMENT', 'Invalid or truncated PNG chunk body')

        kind = data[pos + 4:pos + 8]
        if not all((65 <= b <= 90) or (97 <= b <= 122) for b in kind):
            raise SkillError('INVALID_ARGUMENT', 'Invalid PNG chunk type bytes')

        expected_crc = struct.unpack('>I', data[crc_offset:end])[0]
        actual_crc = zlib.crc32(data[pos + 4:crc_offset]) & 0xFFFFFFFF
        if actual_crc != expected_crc:
            raise SkillError('INVALID_ARGUMENT', 'PNG chunk CRC-32 mismatch')

        if first:
            if kind != b'IHDR' or chunk_len != 13:
                raise SkillError('INVALID_ARGUMENT', 'PNG must start with a 13-byte IHDR chunk')
            width, height = struct.unpack('>II', data[pos + 8:pos + 16])
            if width == 0 or height == 0 or width > 65_535 or height > 65_535:
                raise SkillError('INVALID_ARGUMENT', 'PNG dimensions out of allowed range (1..65535)')
            if width * height > MAX_PNG_PIXELS:
                raise SkillError('INVALID_ARGUMENT', 'PNG pixel count exceeds safety limit')
            first = False
        elif kind == b'IHDR':
            raise SkillError('INVALID_ARGUMENT', 'Duplicate PNG IHDR chunk is forbidden')

        if kind in PNG_FORBIDDEN_APNG_CHUNKS:
            raise SkillError('INVALID_ARGUMENT', 'Animated PNG (APNG) is not permitted in static panel contracts')
        if kind == b'IDAT' and chunk_len > 0:
            saw_nonempty_idat = True

        if kind in PNG_ALLOWED_CHUNKS:
            out.extend(data[pos:end])
        else:
            stripped.append(kind.decode('ascii'))

        pos = end
        if kind == b'IEND':
            if chunk_len != 0 or not saw_nonempty_idat or pos != len(data):
                raise SkillError('INVALID_ARGUMENT', 'Invalid PNG IEND termination or trailing polyglot bytes')
            reached_iend = True
            break

    if not reached_iend:
        raise SkillError('INVALID_ARGUMENT', 'PNG missing IEND chunk')

    clean_bytes = bytes(out)
    # Full deflate/scanline decode verification via Pillow
    try:
        with Image.open(io.BytesIO(clean_bytes)) as img:
            if img.format != 'PNG' or img.size != (width, height):
                raise SkillError('INVALID_ARGUMENT', 'Decoded PNG header mismatch')
            img.load()
    except SkillError:
        raise
    except Exception as exc:
        raise SkillError('INVALID_ARGUMENT', f'Invalid or corrupted PNG scanlines: {exc}') from None

    return clean_bytes, width, height, stripped


# ------------------------------------------------------------------ CSV sanitization (osi.table/1)
def _check_non_finite_csv_cell(cell, row_idx, col_idx):
    if cell is None:
        return
    s = str(cell).strip()
    if not s:
        return
    if s.lower() in NON_FINITE_TOKENS:
        raise SkillError(
            'INVALID_ARGUMENT',
            f'non-finite numeric token {cell!r} at CSV row {row_idx}, col {col_idx} is forbidden',
        )
    if osi_run.PLAIN_FINITE_NUM_RE.fullmatch(s):
        try:
            val = float(s)
        except (ValueError, OverflowError):
            val = float('inf')
        if not math.isfinite(val):
            raise SkillError(
                'INVALID_ARGUMENT',
                f'overflowing non-finite numeric token {cell!r} at CSV row {row_idx}, col {col_idx} is forbidden',
            )


def _compile_sample_anonymizer(name_map):
    """Compile a longest-first ASCII-alphanumeric-boundary regex for multi-char sample names."""
    multi_keys = sorted((k for k in name_map if isinstance(k, str) and len(k) >= 2), key=len, reverse=True)
    if not multi_keys:
        return None
    pattern = '|'.join(f'(?<![A-Za-z0-9]){re.escape(k)}(?![A-Za-z0-9])' for k in multi_keys)
    return re.compile(pattern)


def sanitize_csv_bytes(raw_bytes, *, privacy_tier='summary_only', sample_name_to_handle=None, anonymize_samples=False):
    """Sanitize a CSV table for `osi.table/1`:
      - Decode UTF-8 / Windows-1252 strictly
      - Refuse literal NaN/Inf/Infinity and IEEE-754 overflowing numeric tokens (e.g. 1e999)
      - Redact host/absolute/home/Windows/file: paths (`summary_only` / `strict_offline`)
      - Replace known raw sample names with anonymous handles across headers & substrings
        (`strict_offline` or `anonymize_samples`)
      - Neutralize spreadsheet formula triggers on all headers and cells via `osi_run.safe_csv_cell`
    Returns clean UTF-8 LF bytes.
    """
    if privacy_tier not in PRIVACY_TIERS:
        raise SkillError('INVALID_ARGUMENT', f'privacy_tier must be one of {PRIVACY_TIERS}')
    if len(raw_bytes) > MAX_HANDOFF_BYTES:
        raise SkillError('INVALID_ARGUMENT', 'CSV payload exceeds MAX_HANDOFF_BYTES')
    text = osi_run.decode_text_bytes(raw_bytes)
    if '\x00' in text:
        raise SkillError('INVALID_ARGUMENT', 'CSV payload contains NUL bytes')

    reader = csv.reader(io.StringIO(text, newline=''))
    rows = list(reader)
    if not rows:
        raise SkillError('INVALID_ARGUMENT', 'CSV payload is empty')

    should_anon = anonymize_samples or (privacy_tier == 'strict_offline')
    name_map = dict(sample_name_to_handle or {}) if should_anon else {}
    anon_re = _compile_sample_anonymizer(name_map) if name_map else None

    out_buf = io.StringIO()
    writer = csv.writer(out_buf, lineterminator='\n')
    for r_idx, row in enumerate(rows):
        clean_row = []
        for c_idx, cell in enumerate(row):
            _check_non_finite_csv_cell(cell, r_idx, c_idx)
            val = cell
            if name_map:
                if val in name_map and (r_idx > 0 or len(val) >= 2):
                    val = name_map[val]
                elif anon_re is not None:
                    val = anon_re.sub(lambda m: name_map[m.group(0)], val)
            val = redact_paths_in_text(val)
            val = osi_run.safe_csv_cell(val)
            clean_row.append(val)
        writer.writerow(clean_row)
    return out_buf.getvalue().encode('utf-8')


def _verify_csv_payload_safety(raw_bytes):
    """Verify an exported `osi.table/1` CSV has no NULs, no NaN/Inf/overflow tokens, no host paths,
    and no unescaped spreadsheet formula triggers."""
    try:
        text = raw_bytes.decode('utf-8')
    except UnicodeDecodeError:
        raise SkillError('HANDOFF_TAMPERED', 'osi.table/1 payload is not valid UTF-8') from None
    if '\x00' in text:
        raise SkillError('HANDOFF_TAMPERED', 'osi.table/1 payload contains NUL bytes')
    reader = csv.reader(io.StringIO(text, newline=''))
    for r_idx, row in enumerate(reader):
        for c_idx, cell in enumerate(row):
            _check_non_finite_csv_cell(cell, r_idx, c_idx)
            if _csv_cell_has_path_leak(cell):
                raise SkillError(
                    'PRIVACY_VIOLATION',
                    f'osi.table/1 payload leaks a host path at row {r_idx}, col {c_idx}',
                )
            if osi_run.safe_csv_cell(cell) != cell:
                raise SkillError(
                    'HANDOFF_TAMPERED',
                    f'osi.table/1 payload contains unescaped formula cell at row {r_idx}, col {c_idx}',
                )


# ------------------------------------------------------------------ Schema & envelope validation
def _check_component_name(name, where='fileName'):
    if (
        not isinstance(name, str)
        or not name
        or name.startswith('.')
        or name.endswith('.')
        or name.strip() != name
        or len(name) > 255
        or not FILENAME_RE.fullmatch(name)
        or any(unicodedata.category(ch) == 'Cc' for ch in name)
    ):
        raise ValueError(f'handoff.v2 validation failed: invalid {where} {name!r}')
    if name.lower() in ('envelope.json', 'handoff.json'):
        raise ValueError(f'handoff.v2 validation failed: reserved {where} {name!r}')


def _check_rfc3339_datetime(val, where):
    if not isinstance(val, str) or not RFC3339_RE.fullmatch(val):
        raise ValueError(f'handoff.v2 validation failed: {where} must be RFC 3339 date-time')
    # Normalize fractional seconds to <= 6 digits and Z -> +00:00 for Python 3.9+ fromisoformat
    normalized = val.replace('t', 'T').replace('z', 'Z')
    normalized = re.sub(r'(\.\d{6})\d+', r'\1', normalized)
    if normalized.endswith('Z'):
        normalized = normalized[:-1] + '+00:00'
    try:
        dt = datetime.datetime.fromisoformat(normalized)
    except ValueError:
        raise ValueError(f'handoff.v2 validation failed: {where} is not a valid RFC 3339 date-time') from None
    if dt.tzinfo is None:
        raise ValueError(f'handoff.v2 validation failed: {where} must include timezone offset or Z')


def validate_handoff_envelope(doc):
    """Strictly validate a dict against `osi-handoff-v2` (handoff.v2.schema.json + osi-core rules).

    Raises ValueError on any schema violation, unknown property, non-finite number, path leak,
    or contract/MIME mismatch.
    """
    def fail(msg):
        raise ValueError(f'handoff.v2 validation failed: {msg}')

    if not isinstance(doc, dict):
        fail('root must be an object')
    missing = REQUIRED_ENVELOPE_KEYS - set(doc.keys())
    extra = set(doc.keys()) - ALLOWED_ENVELOPE_KEYS
    if missing:
        fail(f'missing required field(s): {", ".join(sorted(missing))}')
    if extra:
        fail(f'unexpected field(s): {", ".join(sorted(extra))}')

    if doc['schemaVersion'] != SCHEMA_VERSION:
        fail(f'schemaVersion must be {SCHEMA_VERSION!r}')
    if not isinstance(doc['handoffId'], str) or not UUID_RE.fullmatch(doc['handoffId']):
        fail('handoffId must be a lowercase hyphenated UUID')
    if not isinstance(doc['fromApp'], str) or not APP_SLUG_RE.fullmatch(doc['fromApp']):
        fail('fromApp must match ^[a-z0-9][a-z0-9-]{0,63}$')
    if not isinstance(doc['toApp'], str) or not APP_SLUG_RE.fullmatch(doc['toApp']):
        fail('toApp must match ^[a-z0-9][a-z0-9-]{0,63}$')
    if doc['payloadContract'] not in PAYLOAD_CONTRACTS:
        fail(f'payloadContract must be one of {PAYLOAD_CONTRACTS}')
    if not isinstance(doc['mimeType'], str) or not MIME_TYPE_RE.fullmatch(doc['mimeType']):
        fail(f'mimeType invalid: {doc.get("mimeType")!r}')

    label = doc['label']
    if (
        not isinstance(label, str)
        or len(label) > 512
        or not LABEL_RE.fullmatch(label)
        or any(unicodedata.category(ch) == 'Cc' for ch in label)
    ):
        fail('label must be a control-char-free (C0+C1) string <= 512 chars')
    if not unicodedata.is_normalized('NFC', label):
        fail('label must be Unicode NFC normalized')

    if not isinstance(doc['artifactId'], str) or not UUID7_RE.fullmatch(doc['artifactId']):
        fail('artifactId must be a lowercase UUIDv7')
    _check_component_name(doc['fileName'], 'fileName')

    size_b = doc['sizeBytes']
    if not osi_run._is_int(size_b) or size_b < 0 or size_b > MAX_HANDOFF_BYTES:
        fail('sizeBytes must be an integer in [0, MAX_HANDOFF_BYTES]')
    if not isinstance(doc['rawSha256'], str) or not SHA256_RE.fullmatch(doc['rawSha256']):
        fail('rawSha256 must be a 64-character lowercase hex SHA-256')

    if 'cleanSha256' in doc:
        if not isinstance(doc['cleanSha256'], str) or not SHA256_RE.fullmatch(doc['cleanSha256']):
            fail('cleanSha256 must be a 64-character lowercase hex SHA-256')
    if doc['payloadContract'] in ('osi.panel.svg/1', 'osi.panel.svg-raster/1') and 'cleanSha256' not in doc:
        fail('cleanSha256 is required for SVG panel contracts')

    # Provenance (closed schema)
    prov = doc['provenance']
    if not isinstance(prov, dict):
        fail('provenance must be an object')
    extra_p = set(prov.keys()) - ALLOWED_PROVENANCE_KEYS
    if extra_p:
        fail(f'provenance has unexpected field(s): {", ".join(sorted(extra_p))}')
    if not {'sourceSha256', 'rawInputSha256s'} <= set(prov.keys()):
        fail('provenance requires sourceSha256 and rawInputSha256s')
    if not isinstance(prov['sourceSha256'], str) or not SHA256_RE.fullmatch(prov['sourceSha256']):
        fail('provenance.sourceSha256 must be a 64-char lowercase hex SHA-256')
    raw_in = prov['rawInputSha256s']
    if not isinstance(raw_in, list) or not all(isinstance(x, str) and SHA256_RE.fullmatch(x) for x in raw_in):
        fail('provenance.rawInputSha256s must be an array of 64-char lowercase hex SHA-256s')
    if 'reproScriptSha256' in prov:
        if not isinstance(prov['reproScriptSha256'], str) or not SHA256_RE.fullmatch(prov['reproScriptSha256']):
            fail('provenance.reproScriptSha256 must be a 64-char lowercase hex SHA-256')
    for k in ('runId', 'designRef'):
        if k in prov and (not isinstance(prov[k], str) or not prov[k]):
            fail(f'provenance.{k} must be a non-empty string')

    _check_rfc3339_datetime(doc['createdAtIso'], 'createdAtIso')
    if 'consumedAtIso' in doc:
        _check_rfc3339_datetime(doc['consumedAtIso'], 'consumedAtIso')

    # Calibration (closed schema)
    if 'calibration' in doc:
        cal = doc['calibration']
        if not isinstance(cal, dict):
            fail('calibration must be an object')
        extra_c = set(cal.keys()) - ALLOWED_CALIBRATION_KEYS
        if extra_c:
            fail(f'calibration has unexpected field(s): {", ".join(sorted(extra_c))}')
        if not {'status', 'umPerPx'} <= set(cal.keys()):
            fail('calibration requires status and umPerPx')
        if cal['status'] not in osi_run.CALIBRATION_STATUSES:
            fail('calibration.status must be measured, bound, or refused')
        um = cal['umPerPx']
        if um is not None and (not osi_run._is_real_number(um) or um <= 0):
            fail('calibration.umPerPx must be a positive finite number or null')
        if cal['status'] in ('measured', 'bound') and um is None:
            fail(f'calibration.status={cal["status"]} requires positive umPerPx')
        if cal['status'] == 'refused' and um is not None:
            fail('calibration.status=refused requires umPerPx=null')
        for dim_k in ('renderedWidthPx', 'renderedHeightPx'):
            if dim_k in cal and (not osi_run._is_int(cal[dim_k]) or cal[dim_k] < 1):
                fail(f'calibration.{dim_k} must be an integer >= 1')
        if 'umPerExportedPx' in cal:
            if not osi_run._is_real_number(cal['umPerExportedPx']) or cal['umPerExportedPx'] <= 0:
                fail('calibration.umPerExportedPx must be a positive finite number')

    # StyleContract (closed schema)
    if 'styleContract' in doc:
        sc = doc['styleContract']
        if not isinstance(sc, dict):
            fail('styleContract must be an object')
        extra_sc = set(sc.keys()) - ALLOWED_STYLE_KEYS
        if extra_sc:
            fail(f'styleContract has unexpected field(s): {", ".join(sorted(extra_sc))}')
        if not {'paletteId', 'fontFloorPt'} <= set(sc.keys()):
            fail('styleContract requires paletteId and fontFloorPt')
        if not isinstance(sc['paletteId'], str) or not sc['paletteId']:
            fail('styleContract.paletteId must be a non-empty string')
        if not osi_run._is_real_number(sc['fontFloorPt']) or sc['fontFloorPt'] < 7:
            fail('styleContract.fontFloorPt must be a finite number >= 7')
        if 'journalPreset' in sc and (not isinstance(sc['journalPreset'], str) or not sc['journalPreset']):
            fail('styleContract.journalPreset must be a non-empty string')

    # Recursive path leak check (exact mirror of osi-core::handoff::check_v2)
    if has_absolute_path(doc):
        fail('envelope contains a forbidden absolute, home, Windows, or file: path')

    # Contract / MIME / extension coupling (exact mirror of osi-core::handoff::check_v2)
    contract = doc['payloadContract']
    mime_base = doc['mimeType'].split(';', 1)[0].strip().lower()
    fname_lower = doc['fileName'].lower()
    is_svg = contract.startswith('osi.panel.svg')
    is_png = contract == 'osi.panel.png/1'
    if is_svg != (mime_base == 'image/svg+xml') or (not is_svg and fname_lower.endswith('.svg')):
        fail('SVG requires an SVG contract and image/svg+xml media type')
    if is_png != (mime_base == 'image/png') or (not is_png and fname_lower.endswith('.png')):
        fail('PNG requires osi.panel.png/1 contract and image/png media type')


# ------------------------------------------------------------------ Run & design loading
def _load_design_v1(design_arg):
    """Load and validate a design.v1 object from a dict or a regular YAML/JSON file path.

    Returns (canonical_design_dict, summary_info, canonical_sha256_hex).
    """
    if isinstance(design_arg, dict):
        raw_obj = design_arg
    else:
        p = osi_run.check_no_symlink_ancestors(design_arg)
        ext = os.path.splitext(p)[1].lower()
        if ext in ('.yaml', '.yml'):
            raw_obj = osi_run.load_strict_yaml(p)
        else:
            raw_obj, _, _ = _read_strict_json(p)
        if isinstance(raw_obj, dict) and 'design' in raw_obj and isinstance(raw_obj['design'], dict):
            raw_obj = raw_obj['design']

    if not isinstance(raw_obj, dict):
        raise SkillError('INVALID_ARGUMENT', 'design must be a design.v1 object')

    design_doc = dict(raw_obj)
    if 'schemaVersion' not in design_doc:
        design_doc['schemaVersion'] = 'design.v1'
    info = osi_run.check_design(design_doc)
    digest = canonical_sha256(design_doc)
    return design_doc, info, digest


def _format_design_ref(info, design_sha256=None, *, scope='validated_design_v1'):
    """Encode design.v1 unit metadata into a path-free `provenance.designRef` string."""
    parts = [
        'design.v1',
        f'unit={info["experimentalUnit"]}',
        f'relation={info["unitVsCondition"]}',
        f'source={info["source"]}',
        f'nUnits={info["nUnits"]}',
        f'nSamples={info["nSamples"]}',
        f'scope={scope}',
    ]
    if design_sha256:
        parts.append(f'sha256={design_sha256}')
    ref = ';'.join(parts)
    if has_absolute_path_in_str(ref):
        raise SkillError('PRIVACY_VIOLATION', 'designRef contains a disallowed path fragment')
    return ref


def _validate_summary_design_block(sd):
    """Strictly validate a summary.json['design'] block (closed schema, coherent counts)."""
    if not isinstance(sd, dict):
        raise SkillError('INVALID_ARGUMENT', 'summary.json design must be an object or null')
    if 'samples' in sd:
        return _load_design_v1(sd)
    req_d = {'experimentalUnit', 'unitVsCondition', 'source', 'nUnits', 'nSamples'}
    if set(sd.keys()) != req_d:
        raise SkillError(
            'INVALID_ARGUMENT',
            f'summary.json design keys invalid: expected {sorted(req_d)}, got {sorted(sd.keys())}',
        )
    if not isinstance(sd['experimentalUnit'], str) or not osi_run.ID_RE.fullmatch(sd['experimentalUnit']):
        raise SkillError('INVALID_ARGUMENT', 'summary.json design.experimentalUnit invalid')
    if sd['unitVsCondition'] not in ('nested', 'crossed'):
        raise SkillError('INVALID_ARGUMENT', 'summary.json design.unitVsCondition must be nested or crossed')
    if sd['source'] not in ('user_confirmed', 'inferred_from_filename'):
        raise SkillError('INVALID_ARGUMENT', 'summary.json design.source invalid')
    if not osi_run._is_int(sd['nUnits']) or sd['nUnits'] < 1:
        raise SkillError('INVALID_ARGUMENT', 'summary.json design.nUnits must be an integer >= 1')
    if not osi_run._is_int(sd['nSamples']) or sd['nSamples'] < sd['nUnits']:
        raise SkillError('INVALID_ARGUMENT', 'summary.json design.nSamples must be an integer >= nUnits')
    return None, sd, None


def _load_run_context(run_dir, *, design=None):
    """Validate and inspect a lab-skills run directory via O_NOFOLLOW | O_NONBLOCK."""
    run_abs = osi_run.check_no_symlink_ancestors(run_dir)
    if not os.path.exists(run_abs):
        raise SkillError('NOT_FOUND', f'run directory not found: {os.path.basename(run_abs)}')
    st = os.lstat(run_abs)
    if stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
        raise SkillError('INVALID_ARGUMENT', f'expected a regular run directory: {os.path.basename(run_abs)}')

    env_path = None
    for candidate in ENVELOPE_FILENAMES:
        p = os.path.join(run_abs, candidate)
        if os.path.lexists(p):
            env_path = p
            break
    if env_path is None:
        raise SkillError('NOT_FOUND', f'no run.osi.json or batch.osi.json found in {os.path.basename(run_abs)}')

    env_doc, _, env_sha = _read_strict_json(env_path)
    try:
        osi_run.validate_envelope(env_doc)
    except ValueError as exc:
        raise SkillError('INVALID_ARGUMENT', f'{os.path.basename(env_path)}: {exc}') from None

    # Optional local summary (fail closed if symlink/FIFO/corrupt)
    summary_doc = None
    for sname in LOCAL_SUMMARY_FILENAMES:
        spath = os.path.join(run_abs, sname)
        if os.path.lexists(spath):
            summary_doc, _, _ = _read_strict_json(spath)
            if not isinstance(summary_doc, dict):
                raise SkillError('INVALID_ARGUMENT', f'{sname}: expected a JSON object')
            break

    # Collect raw input SHA-256s from local summary and optional repro_manifest.json
    raw_input_shas = set()
    raw_input_shas.add(env_sha)
    if summary_doc and isinstance(summary_doc.get('inputs'), list):
        for item in summary_doc['inputs']:
            if isinstance(item, dict) and isinstance(item.get('sha256'), str) and SHA256_RE.fullmatch(item['sha256']):
                raw_input_shas.add(item['sha256'])

    repro_script_sha = None
    repro_path = os.path.join(run_abs, 'repro_manifest.json')
    if os.path.lexists(repro_path):
        repro_doc, _, repro_sha = _read_strict_json(repro_path)
        repro_script_sha = repro_sha
        if isinstance(repro_doc, dict) and isinstance(repro_doc.get('inputs'), list):
            for item in repro_doc['inputs']:
                if isinstance(item, dict) and isinstance(item.get('sha256'), str) and SHA256_RE.fullmatch(item['sha256']):
                    raw_input_shas.add(item['sha256'])
    else:
        # Hash the analysis script for tool if available in the package
        try:
            import lab_skills as _ls
            tool_name = env_doc['tool']
            tool_to_script = {
                'cell_image_recount': 'image_recount',
                'library_cq_qc': 'cq_qc',
            }
            script_key = tool_to_script.get(tool_name, tool_name)
            if script_key in _ls.SCRIPTS:
                sp = _ls.script_path(script_key)
                if os.path.lexists(sp):
                    repro_script_sha = osi_run.sha256(sp)
        except Exception:
            repro_script_sha = None

    # Sample handle reverse map (name -> handle) for strict_offline anonymization
    sample_name_to_handle = {}
    if summary_doc and isinstance(summary_doc.get('sampleHandles'), dict):
        for handle, name in summary_doc['sampleHandles'].items():
            if isinstance(handle, str) and isinstance(name, str) and handle and name:
                sample_name_to_handle[name] = handle

    # Design v1 metadata (explicit --design > design.v1.json/design.json in run_dir > summary.json['design'])
    design_doc = None
    design_ref = None
    if design is not None:
        design_doc, d_info, d_sha = _load_design_v1(design)
        design_ref = _format_design_ref(d_info, d_sha)
    else:
        for dname in ('design.v1.json', 'design.json'):
            dpath = os.path.join(run_abs, dname)
            if os.path.lexists(dpath):
                design_doc, d_info, d_sha = _load_design_v1(dpath)
                design_ref = _format_design_ref(d_info, d_sha)
                break
        if design_ref is None and summary_doc and summary_doc.get('design') is not None:
            sd_doc, sd_info, sd_sha = _validate_summary_design_block(summary_doc['design'])
            if sd_doc is not None:
                design_doc = sd_doc
                design_ref = _format_design_ref(sd_info, sd_sha, scope='validated_design_v1')
            else:
                design_ref = _format_design_ref(sd_info, scope='summary_only')

    # Discover regular top-level CSV and PNG artifacts (refusing any symlinks/FIFOs in run_dir)
    discovered_tables = []
    discovered_pngs = []
    seen_files = set()

    def _register_candidate(rel_name, kind):
        if not isinstance(rel_name, str) or not rel_name or rel_name in seen_files:
            return
        if os.path.basename(rel_name) != rel_name:
            raise SkillError('INVALID_ARGUMENT', f'nested or path-bearing artifact name refused: {rel_name!r}')
        full_p = os.path.join(run_abs, rel_name)
        if not os.path.lexists(full_p):
            return
        st_f = os.lstat(full_p)
        if stat.S_ISLNK(st_f.st_mode) or not stat.S_ISREG(st_f.st_mode):
            raise SkillError('INVALID_ARGUMENT', f'refusing non-regular or symlinked run artifact: {rel_name}')
        seen_files.add(rel_name)
        if kind == 'table':
            discovered_tables.append(rel_name)
        else:
            discovered_pngs.append(rel_name)

    if summary_doc:
        for t in summary_doc.get('tables') or []:
            if isinstance(t, dict) and isinstance(t.get('file'), str) and t['file'].lower().endswith('.csv'):
                _register_candidate(t['file'], 'table')
        for f in summary_doc.get('figures') or []:
            if isinstance(f, dict) and isinstance(f.get('png'), str) and f['png'].lower().endswith('.png'):
                _register_candidate(f['png'], 'png')

    for entry in sorted(os.listdir(run_abs)):
        if entry.startswith('.'):
            continue
        full_e = os.path.join(run_abs, entry)
        st_e = os.lstat(full_e)
        if stat.S_ISLNK(st_e.st_mode):
            raise SkillError('INVALID_ARGUMENT', f'refusing symlinked entry inside run directory: {entry}')
        if not stat.S_ISREG(st_e.st_mode):
            if stat.S_ISDIR(st_e.st_mode):
                continue
            raise SkillError('INVALID_ARGUMENT', f'refusing non-regular file inside run directory: {entry}')
        low = entry.lower()
        if low.endswith('.csv'):
            _register_candidate(entry, 'table')
        elif low.endswith('.png'):
            _register_candidate(entry, 'png')

    return dict(
        run_dir=run_abs,
        envelope=env_doc,
        envelope_sha256=env_sha,
        summary=summary_doc,
        raw_input_sha256s=sorted(raw_input_shas),
        repro_script_sha256=repro_script_sha,
        sample_name_to_handle=sample_name_to_handle,
        design_doc=design_doc,
        design_ref=design_ref,
        tables=discovered_tables,
        pngs=discovered_pngs,
    )


def _map_style_contract(env_doc):
    sc = env_doc.get('styleContract')
    if not isinstance(sc, dict):
        return None
    out = dict(
        paletteId=sc['paletteId'],
        fontFloorPt=sc['fontFloorPt'],
    )
    if 'journalPreset' in sc and sc['journalPreset']:
        out['journalPreset'] = sc['journalPreset']
    return out


def _map_calibration(env_doc, summary_doc, payload_contract, file_name, png_dims=None):
    cal = env_doc.get('calibration')
    if not isinstance(cal, dict):
        return None
    out = dict(
        status=cal['status'],
        umPerPx=cal['umPerPx'],
    )
    if payload_contract == 'osi.panel.png/1' and png_dims is not None:
        w, h = png_dims
        out['renderedWidthPx'] = int(w)
        out['renderedHeightPx'] = int(h)
        # Carry gel_annotated_scale umPerExportedPx when matched and isotropic
        if (
            isinstance(summary_doc, dict)
            and file_name == 'gel_annotated.png'
            and isinstance(summary_doc.get('gel_annotated_scale'), dict)
        ):
            gs = summary_doc['gel_annotated_scale']
            exp_um = gs.get('umPerExportedPx')
            if osi_run._is_real_number(exp_um) and exp_um > 0:
                out['umPerExportedPx'] = float(exp_um)
            elif isinstance(exp_um, dict):
                ux = exp_um.get('x')
                uy = exp_um.get('y')
                if (
                    osi_run._is_real_number(ux) and ux > 0
                    and osi_run._is_real_number(uy) and uy > 0
                    and abs(ux - uy) <= 0.01 * max(ux, uy)
                ):
                    out['umPerExportedPx'] = float((ux + uy) / 2.0)
    return out


def _now_rfc3339_utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def _open_publish_lock(parent_dir):
    """Open sibling `.handoff-publish.lock` via O_NOFOLLOW | O_NONBLOCK and verify S_ISREG."""
    lock_path = os.path.join(parent_dir, '.handoff-publish.lock')
    flags = os.O_RDWR | os.O_CREAT | getattr(os, 'O_NOFOLLOW', 0) | getattr(os, 'O_NONBLOCK', 0)
    try:
        fd = os.open(lock_path, flags, 0o600)
    except OSError as exc:
        raise SkillError('INVALID_ARGUMENT', f'cannot open handoff publish lock: {exc.strerror or exc}') from None
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise SkillError('INVALID_ARGUMENT', 'refusing non-regular handoff publish lock')
        try:
            os.fchmod(fd, 0o600)
        except OSError:
            pass
        return fd
    except BaseException:
        os.close(fd)
        raise


def _publish_bundle_atomic(bundle_dir, envelope_doc, file_name, payload_bytes):
    """Atomically publish an immutable 0700/0600 `osi-handoff-v2` bundle directory under flock."""
    dest = osi_run.check_no_symlink_ancestors(bundle_dir)
    if os.path.lexists(dest):
        raise SkillError('INVALID_ARGUMENT', f'immutable handoff destination already exists: {os.path.basename(dest)}')

    parent = os.path.dirname(dest) or '.'
    _ensure_dir_0700(parent)

    envelope_bytes = canonical_json_bytes(envelope_doc)
    stage = os.path.join(parent, f'.handoff-stage-{secrets.token_hex(8)}')
    os.mkdir(stage, 0o700)
    os.chmod(stage, 0o700)
    try:
        payload_dir = os.path.join(stage, 'payload')
        receipts_dir = os.path.join(stage, 'receipts')
        os.mkdir(payload_dir, 0o700)
        os.chmod(payload_dir, 0o700)
        os.mkdir(receipts_dir, 0o700)
        os.chmod(receipts_dir, 0o700)

        payload_path = os.path.join(payload_dir, file_name)
        envelope_path = os.path.join(stage, 'envelope.json')
        osi_run.atomic_write_bytes(payload_path, payload_bytes, mode=0o600)
        osi_run.atomic_write_bytes(envelope_path, envelope_bytes, mode=0o600)

        _fsync_dir(payload_dir)
        _fsync_dir(receipts_dir)
        _fsync_dir(stage)

        lock_fd = _open_publish_lock(parent)
        try:
            fcntl.flock(lock_fd, fcntl.LOCK_EX)
            if os.path.lexists(dest):
                raise SkillError('INVALID_ARGUMENT', f'immutable handoff destination already exists: {os.path.basename(dest)}')
            os.rename(stage, dest)
            _fsync_dir(parent)
        finally:
            try:
                fcntl.flock(lock_fd, fcntl.LOCK_UN)
            finally:
                os.close(lock_fd)
    except BaseException:
        if os.path.lexists(stage):
            shutil.rmtree(stage, ignore_errors=True)
        raise

    return dict(
        bundleDir=dest,
        envelopePath=os.path.join(dest, 'envelope.json'),
        payloadPath=os.path.join(dest, 'payload', file_name),
        envelopeSha256=hashlib.sha256(envelope_bytes).hexdigest(),
    )


def _infer_contract_and_consumer(file_name, payload_contract=None, to_app=None):
    low = file_name.lower()
    if payload_contract is None:
        if low.endswith('.csv'):
            payload_contract = 'osi.table/1'
        elif low.endswith('.png'):
            payload_contract = 'osi.panel.png/1'
        elif low.endswith('.json') and 'design' in low:
            payload_contract = 'osi.design/1'
        else:
            raise SkillError('INVALID_ARGUMENT', f'cannot infer payloadContract for {file_name!r}; specify --contract')

    if payload_contract == 'osi.table/1':
        mime_type = 'text/csv'
        default_to = DEFAULT_TABLE_CONSUMER
    elif payload_contract == 'osi.panel.png/1':
        mime_type = 'image/png'
        default_to = DEFAULT_PANEL_CONSUMER
    elif payload_contract == 'osi.design/1':
        mime_type = 'application/json'
        default_to = DEFAULT_TABLE_CONSUMER
    else:
        raise SkillError('INVALID_ARGUMENT', f'unsupported export payloadContract: {payload_contract!r}')

    consumer = to_app or default_to
    if not isinstance(consumer, str) or not APP_SLUG_RE.fullmatch(consumer):
        raise SkillError('INVALID_ARGUMENT', f'invalid toApp slug: {consumer!r}')
    return payload_contract, mime_type, consumer


def _prepare_single_bundle(
    ctx,
    *,
    file_name,
    raw_source_bytes,
    payload_contract,
    mime_type,
    to_app,
    label=None,
    privacy_tier='summary_only',
    anonymize_samples=False,
    allow_failed_qc=False,
    created_at_iso=None,
):
    env_doc = ctx['envelope']
    qc_auto = env_doc['qc']['auto']
    qc_override_active = False
    if qc_auto == 'failed':
        if not allow_failed_qc:
            raise SkillError(
                'QC_FAILED_REFUSED',
                f'refusing handoff export for run {env_doc["runId"]}: qc.auto is "failed" '
                '(pass --allow-failed-qc to override and record in provenance)',
            )
        qc_override_active = True

    try:
        _check_component_name(file_name, 'fileName')
    except ValueError as exc:
        raise SkillError('INVALID_ARGUMENT', str(exc)) from None

    source_sha = hashlib.sha256(raw_source_bytes).hexdigest()
    png_dims = None
    stripped_chunks = []

    if payload_contract == 'osi.table/1':
        payload_bytes = sanitize_csv_bytes(
            raw_source_bytes,
            privacy_tier=privacy_tier,
            sample_name_to_handle=ctx['sample_name_to_handle'],
            anonymize_samples=anonymize_samples,
        )
        raw_sha = hashlib.sha256(payload_bytes).hexdigest()
        clean_sha = raw_sha
    elif payload_contract == 'osi.panel.png/1':
        clean_png, png_w, png_h, stripped_chunks = sanitize_png_bytes(raw_source_bytes)
        payload_bytes = clean_png
        png_dims = (png_w, png_h)
        raw_sha = hashlib.sha256(payload_bytes).hexdigest()
        clean_sha = raw_sha
    elif payload_contract == 'osi.design/1':
        design_obj = osi_run.strict_json_loads(raw_source_bytes)
        osi_run.check_design(design_obj)
        payload_bytes = canonical_json_bytes(design_obj)
        raw_sha = hashlib.sha256(payload_bytes).hexdigest()
        clean_sha = raw_sha
    else:
        raise SkillError('INVALID_ARGUMENT', f'unsupported export payloadContract: {payload_contract!r}')

    if len(payload_bytes) > MAX_HANDOFF_BYTES:
        raise SkillError('INVALID_ARGUMENT', 'payload exceeds MAX_HANDOFF_BYTES')

    run_id_prov = env_doc['runId']
    if qc_override_active:
        run_id_prov = f'{run_id_prov}{QC_OVERRIDE_TAG}'

    raw_inputs = sorted(set(ctx['raw_input_sha256s']) | {source_sha})
    provenance = dict(
        sourceSha256=source_sha,
        rawInputSha256s=raw_inputs,
        runId=run_id_prov,
    )
    if ctx['repro_script_sha256']:
        provenance['reproScriptSha256'] = ctx['repro_script_sha256']
    if ctx['design_ref']:
        provenance['designRef'] = ctx['design_ref']

    base_label = label if label is not None else f'{env_doc["tool"]} {file_name}'
    if qc_override_active and not base_label.startswith(QC_OVERRIDE_LABEL_PREFIX):
        base_label = QC_OVERRIDE_LABEL_PREFIX + base_label
    clean_label = sanitize_label(base_label)

    handoff_id = str(uuid.uuid4())
    envelope = dict(
        schemaVersion=SCHEMA_VERSION,
        handoffId=handoff_id,
        fromApp=FROM_APP,
        toApp=to_app,
        payloadContract=payload_contract,
        mimeType=mime_type,
        label=clean_label,
        artifactId=osi_run.uuid7(),
        fileName=file_name,
        sizeBytes=len(payload_bytes),
        rawSha256=raw_sha,
        cleanSha256=clean_sha,
        provenance=provenance,
        createdAtIso=created_at_iso or _now_rfc3339_utc(),
    )

    cal = _map_calibration(env_doc, ctx['summary'], payload_contract, file_name, png_dims=png_dims)
    if cal is not None:
        envelope['calibration'] = cal
    sc = _map_style_contract(env_doc)
    if sc is not None:
        envelope['styleContract'] = sc

    try:
        validate_handoff_envelope(envelope)
    except ValueError as exc:
        raise SkillError('INVALID_ARGUMENT', str(exc)) from None

    return dict(
        handoffId=handoff_id,
        toApp=to_app,
        payloadContract=payload_contract,
        fileName=file_name,
        payloadBytes=payload_bytes,
        rawSha256=raw_sha,
        cleanSha256=clean_sha,
        sourceSha256=source_sha,
        strippedPngChunks=stripped_chunks,
        qcOverrideRecorded=qc_override_active,
        envelope=envelope,
    )


def _publish_prepared(prepared, bundle_dir):
    pub = _publish_bundle_atomic(bundle_dir, prepared['envelope'], prepared['fileName'], prepared['payloadBytes'])
    return dict(
        handoffId=prepared['handoffId'],
        toApp=prepared['toApp'],
        payloadContract=prepared['payloadContract'],
        fileName=prepared['fileName'],
        bundleDir=pub['bundleDir'],
        envelopePath=pub['envelopePath'],
        payloadPath=pub['payloadPath'],
        envelopeSha256=pub['envelopeSha256'],
        rawSha256=prepared['rawSha256'],
        cleanSha256=prepared['cleanSha256'],
        sourceSha256=prepared['sourceSha256'],
        strippedPngChunks=prepared['strippedPngChunks'],
        qcOverrideRecorded=prepared['qcOverrideRecorded'],
        envelope=prepared['envelope'],
    )


def _build_and_publish_single(
    ctx,
    *,
    file_name,
    raw_source_bytes,
    bundle_dir,
    payload_contract,
    mime_type,
    to_app,
    label=None,
    privacy_tier='summary_only',
    anonymize_samples=False,
    allow_failed_qc=False,
    created_at_iso=None,
):
    prepared = _prepare_single_bundle(
        ctx,
        file_name=file_name,
        raw_source_bytes=raw_source_bytes,
        payload_contract=payload_contract,
        mime_type=mime_type,
        to_app=to_app,
        label=label,
        privacy_tier=privacy_tier,
        anonymize_samples=anonymize_samples,
        allow_failed_qc=allow_failed_qc,
        created_at_iso=created_at_iso,
    )
    return _publish_prepared(prepared, bundle_dir)


def export_handoff_bundle(
    run_dir,
    payload_file,
    bundle_dir,
    *,
    to_app=None,
    payload_contract=None,
    label=None,
    design=None,
    privacy_tier='summary_only',
    anonymize_samples=False,
    allow_failed_qc=False,
    created_at_iso=None,
):
    """Export a single validated artifact from `run_dir` directly into `bundle_dir`."""
    if privacy_tier not in PRIVACY_TIERS:
        raise SkillError('INVALID_ARGUMENT', f'privacy_tier must be one of {PRIVACY_TIERS}')
    ctx = _load_run_context(run_dir, design=design)

    if os.path.isabs(str(payload_file)):
        src_path = osi_run.check_no_symlink_ancestors(payload_file)
        if os.path.dirname(src_path) != ctx['run_dir']:
            raise SkillError(
                'INVALID_ARGUMENT',
                'payload_file must be strictly confined directly inside run_dir',
            )
        file_name = os.path.basename(src_path)
    else:
        raw_name = str(payload_file)
        if os.path.basename(raw_name) != raw_name or raw_name in ('', '.', '..'):
            raise SkillError('INVALID_ARGUMENT', f'payload_file must be a plain filename inside run_dir: {payload_file!r}')
        file_name = raw_name
        src_path = osi_run.check_no_symlink_ancestors(os.path.join(ctx['run_dir'], file_name))
        if os.path.dirname(src_path) != ctx['run_dir']:
            raise SkillError('INVALID_ARGUMENT', 'payload_file must be strictly confined directly inside run_dir')

    contract, mime_type, consumer = _infer_contract_and_consumer(
        file_name, payload_contract=payload_contract, to_app=to_app
    )
    max_b = MAX_PNG_BYTES if contract == 'osi.panel.png/1' else MAX_HANDOFF_BYTES
    raw_source = _read_regular_bounded(src_path, max_b)

    return _build_and_publish_single(
        ctx,
        file_name=file_name,
        raw_source_bytes=raw_source,
        bundle_dir=bundle_dir,
        payload_contract=contract,
        mime_type=mime_type,
        to_app=consumer,
        label=label,
        privacy_tier=privacy_tier,
        anonymize_samples=anonymize_samples,
        allow_failed_qc=allow_failed_qc,
        created_at_iso=created_at_iso,
    )


def export_run_handoffs(
    run_dir,
    outdir,
    *,
    payloads=None,
    target='all',
    to_app=None,
    payload_contract=None,
    label=None,
    design=None,
    include_design_bundle=False,
    privacy_tier='summary_only',
    anonymize_samples=False,
    allow_failed_qc=False,
    flat=False,
    created_at_iso=None,
):
    """Export validated tables (`osi.table/1` -> SigCurve) and PNG figures (`osi.panel.png/1` -> FigSmith)
    from a lab-skills run directory into spec-compliant `osi-handoff-v2` bundles.

    By default, each exported bundle is published into `<outdir>/<handoffId>/` (matching
    `OSI-Vault/Handoff/<handoffId>/`). Pass `flat=True` when exporting a single bundle directly into `outdir`.
    """
    if privacy_tier not in PRIVACY_TIERS:
        raise SkillError('INVALID_ARGUMENT', f'privacy_tier must be one of {PRIVACY_TIERS}')
    if target not in ('all', 'sigcurve', 'figsmith'):
        raise SkillError('INVALID_ARGUMENT', f'target must be one of all, sigcurve, figsmith; got {target!r}')

    ctx = _load_run_context(run_dir, design=design)

    # Check QC gate up front before creating any output directories
    if ctx['envelope']['qc']['auto'] == 'failed' and not allow_failed_qc:
        raise SkillError(
            'QC_FAILED_REFUSED',
            f'refusing handoff export for run {ctx["envelope"]["runId"]}: qc.auto is "failed" '
            '(pass --allow-failed-qc to override and record in provenance)',
        )

    plan = []
    if payloads:
        for p_item in payloads:
            if os.path.basename(str(p_item)) != str(p_item):
                raise SkillError('INVALID_ARGUMENT', f'payload filename must not contain directory segments: {p_item!r}')
            fname = str(p_item)
            contract, mime_type, consumer = _infer_contract_and_consumer(
                fname, payload_contract=payload_contract, to_app=to_app
            )
            full_p = os.path.join(ctx['run_dir'], fname)
            max_b = MAX_PNG_BYTES if contract == 'osi.panel.png/1' else MAX_HANDOFF_BYTES
            raw_bytes = _read_regular_bounded(full_p, max_b)
            plan.append((fname, raw_bytes, contract, mime_type, consumer))
    else:
        want_tables = target in ('all', 'sigcurve') and payload_contract in (None, 'osi.table/1')
        want_pngs = target in ('all', 'figsmith') and payload_contract in (None, 'osi.panel.png/1')
        if want_tables:
            for tname in ctx['tables']:
                raw_bytes = _read_regular_bounded(os.path.join(ctx['run_dir'], tname), MAX_HANDOFF_BYTES)
                plan.append((tname, raw_bytes, 'osi.table/1', 'text/csv', to_app or DEFAULT_TABLE_CONSUMER))
        if want_pngs:
            for pname in ctx['pngs']:
                raw_bytes = _read_regular_bounded(os.path.join(ctx['run_dir'], pname), MAX_PNG_BYTES)
                plan.append((pname, raw_bytes, 'osi.panel.png/1', 'image/png', to_app or DEFAULT_PANEL_CONSUMER))

    if include_design_bundle or payload_contract == 'osi.design/1':
        if not any(c == 'osi.design/1' for _, _, c, _, _ in plan):
            if ctx['design_doc'] is None:
                raise SkillError('NOT_FOUND', 'no design.v1 block available (pass --design or include design.v1.json in run_dir)')
            plan.append((
                'design.v1.json',
                canonical_json_bytes(ctx['design_doc']),
                'osi.design/1',
                'application/json',
                to_app or DEFAULT_TABLE_CONSUMER,
            ))

    if not plan:
        raise SkillError('NOT_FOUND', 'no exportable CSV tables or PNG figures found in run directory')

    if flat and len(plan) != 1:
        raise SkillError(
            'INVALID_ARGUMENT',
            f'--flat requires exactly 1 payload to export, but {len(plan)} matched (use --payload to select one)',
        )

    out_abs = osi_run.check_no_symlink_ancestors(outdir)
    # Prepare and validate ALL bundles in memory BEFORE writing anything to disk (all-or-nothing)
    prepared_list = [
        _prepare_single_bundle(
            ctx,
            file_name=fname,
            raw_source_bytes=raw_bytes,
            payload_contract=contract,
            mime_type=mime_type,
            to_app=consumer,
            label=label,
            privacy_tier=privacy_tier,
            anonymize_samples=anonymize_samples,
            allow_failed_qc=allow_failed_qc,
            created_at_iso=created_at_iso,
        )
        for fname, raw_bytes, contract, mime_type, consumer in plan
    ]

    if not flat:
        _ensure_dir_0700(out_abs)

    bundles = []
    for prepared in prepared_list:
        dest_dir = out_abs if flat else os.path.join(out_abs, prepared['handoffId'])
        bundles.append(_publish_prepared(prepared, dest_dir))

    return dict(
        schemaVersion=SCHEMA_VERSION,
        runId=ctx['envelope']['runId'],
        tool=ctx['envelope']['tool'],
        qcAuto=ctx['envelope']['qc']['auto'],
        allowFailedQc=bool(allow_failed_qc and ctx['envelope']['qc']['auto'] == 'failed'),
        privacyTier=privacy_tier,
        designRef=ctx['design_ref'],
        bundles=bundles,
    )


# ------------------------------------------------------------------ Verifier
def verify_handoff_bundle(bundle_dir, *, expected_consumer=None, check_csv_safety=True):
    """Verify an `osi-handoff-v2` directory bundle fail-closed:
      - No symlinks/FIFOs/devices (`O_NOFOLLOW | O_NONBLOCK`)
      - Strict JSON parsing (refuses NaN/Infinity/duplicate keys)
      - Closed `handoff.v2.schema.json` validation + path-leak refusal
      - Exact byte-for-byte RFC 8785 canonical JSON check on `envelope.json`
      - Payload existence, exclusivity inside `payload/`, `sizeBytes`, `rawSha256`, `cleanSha256`
      - PNG firewall parity & IHDR vs `calibration.renderedWidthPx`/`renderedHeightPx` check
      - CSV formula / non-finite / path-leak safety check for `osi.table/1`
    """
    b_abs = osi_run.check_no_symlink_ancestors(bundle_dir)
    if not os.path.exists(b_abs):
        raise SkillError('NOT_FOUND', f'handoff bundle directory not found: {os.path.basename(b_abs)}')
    st_b = os.lstat(b_abs)
    if stat.S_ISLNK(st_b.st_mode) or not stat.S_ISDIR(st_b.st_mode):
        raise SkillError('INVALID_ARGUMENT', f'handoff bundle must be a regular directory: {os.path.basename(b_abs)}')

    # Refuse unexpected entries, symlinks, or non-regular/non-dir entries at top level of bundle_dir
    allowed_top = {'envelope.json', 'payload', 'receipts'}
    for top_entry in sorted(os.listdir(b_abs)):
        tp = os.path.join(b_abs, top_entry)
        st_t = os.lstat(tp)
        if stat.S_ISLNK(st_t.st_mode):
            raise SkillError('HANDOFF_TAMPERED', f'refusing symlinked entry in handoff bundle: {top_entry}')
        if top_entry not in allowed_top:
            raise SkillError('HANDOFF_TAMPERED', f'unexpected entry in handoff bundle: {top_entry}')
        if not (stat.S_ISREG(st_t.st_mode) or stat.S_ISDIR(st_t.st_mode)):
            raise SkillError('HANDOFF_TAMPERED', f'refusing non-regular entry in handoff bundle: {top_entry}')

    env_path = os.path.join(b_abs, 'envelope.json')
    if not os.path.lexists(env_path):
        raise SkillError('NOT_FOUND', 'missing envelope.json in handoff bundle')

    env_doc, env_raw, env_sha = _read_strict_json(env_path, MAX_ENVELOPE_BYTES)
    try:
        validate_handoff_envelope(env_doc)
    except ValueError as exc:
        raise SkillError('HANDOFF_SCHEMA_INVALID', str(exc)) from None

    # Exact byte-for-byte RFC 8785 canonical check (matches osi-core::handoff::accept_handoff)
    try:
        canonical_bytes = canonical_json_bytes(env_doc)
    except ValueError as exc:
        raise SkillError('NONCANONICAL_MANIFEST', str(exc)) from None
    if canonical_bytes != env_raw:
        raise SkillError('NONCANONICAL_MANIFEST', 'envelope.json is not exact RFC 8785 canonical JSON')

    if expected_consumer is not None and env_doc['toApp'] != expected_consumer:
        raise SkillError(
            'PRIVACY_DENIED',
            f'handoff addressed to {env_doc["toApp"]!r}, not {expected_consumer!r}',
        )

    payload_dir = os.path.join(b_abs, 'payload')
    if not os.path.lexists(payload_dir):
        raise SkillError('HANDOFF_TAMPERED', 'missing payload/ directory in handoff bundle')
    st_pd = os.lstat(payload_dir)
    if stat.S_ISLNK(st_pd.st_mode) or not stat.S_ISDIR(st_pd.st_mode):
        raise SkillError('HANDOFF_TAMPERED', 'payload/ must be a regular directory (not symlink)')

    file_name = env_doc['fileName']
    payload_entries = sorted(os.listdir(payload_dir))
    if payload_entries != [file_name]:
        raise SkillError(
            'HANDOFF_TAMPERED',
            f'payload/ contents {payload_entries!r} do not match expected single file {[file_name]!r}',
        )

    receipts_dir = os.path.join(b_abs, 'receipts')
    if os.path.lexists(receipts_dir):
        st_rd = os.lstat(receipts_dir)
        if stat.S_ISLNK(st_rd.st_mode) or not stat.S_ISDIR(st_rd.st_mode):
            raise SkillError('HANDOFF_TAMPERED', 'receipts/ must be a regular directory (not symlink)')
        for rname in os.listdir(receipts_dir):
            rp = os.path.join(receipts_dir, rname)
            st_r = os.lstat(rp)
            if stat.S_ISLNK(st_r.st_mode) or not stat.S_ISREG(st_r.st_mode):
                raise SkillError('HANDOFF_TAMPERED', f'non-regular or symlinked receipt refused: {rname}')

    contract = env_doc['payloadContract']
    if contract.startswith('osi.panel.svg'):
        raise SkillError(
            'UNSUPPORTED_CONTRACT',
            f'{contract} verification requires the osi-core SVG firewall and is refused fail-closed',
        )

    expected_size = env_doc['sizeBytes']
    if contract == 'osi.panel.png/1' and expected_size > MAX_PNG_BYTES:
        raise SkillError('HANDOFF_TAMPERED', f'PNG sizeBytes {expected_size} exceeds MAX_PNG_BYTES')

    payload_path = os.path.join(payload_dir, file_name)
    fh_p, stat_size = osi_run.open_regular_nofollow(payload_path)
    with fh_p:
        if stat_size != expected_size:
            raise SkillError(
                'HANDOFF_TAMPERED',
                f'payload sizeBytes mismatch: expected {expected_size}, got {stat_size}',
            )
        payload_bytes = fh_p.read(expected_size + 1)
    if len(payload_bytes) != expected_size:
        raise SkillError(
            'HANDOFF_TAMPERED',
            f'payload sizeBytes mismatch: expected {expected_size}, got {len(payload_bytes)}',
        )

    actual_raw_sha = hashlib.sha256(payload_bytes).hexdigest()
    if actual_raw_sha != env_doc['rawSha256']:
        raise SkillError(
            'HANDOFF_TAMPERED',
            f'payload rawSha256 mismatch: expected {env_doc["rawSha256"]}, got {actual_raw_sha}',
        )

    computed_clean_sha = None

    if contract == 'osi.panel.png/1':
        clean_png, png_w, png_h, _ = sanitize_png_bytes(payload_bytes)
        computed_clean_sha = hashlib.sha256(clean_png).hexdigest()
        expected_clean = env_doc.get('cleanSha256')
        if expected_clean is not None:
            if expected_clean != computed_clean_sha:
                raise SkillError(
                    'HANDOFF_TAMPERED',
                    f'PNG cleanSha256 mismatch: expected {expected_clean}, got {computed_clean_sha}',
                )
        elif computed_clean_sha != actual_raw_sha:
            raise SkillError(
                'HANDOFF_TAMPERED',
                'PNG payload carries unstripped ancillary metadata without cleanSha256',
            )
        cal = env_doc.get('calibration')
        if isinstance(cal, dict):
            if 'renderedWidthPx' in cal and cal['renderedWidthPx'] != png_w:
                raise SkillError('HANDOFF_TAMPERED', 'calibration.renderedWidthPx does not match PNG IHDR width')
            if 'renderedHeightPx' in cal and cal['renderedHeightPx'] != png_h:
                raise SkillError('HANDOFF_TAMPERED', 'calibration.renderedHeightPx does not match PNG IHDR height')
    else:
        expected_clean = env_doc.get('cleanSha256')
        if expected_clean is not None and expected_clean != actual_raw_sha:
            raise SkillError('HANDOFF_TAMPERED', 'cleanSha256 must match rawSha256 for non-SVG/PNG payload')
        computed_clean_sha = expected_clean or actual_raw_sha
        if contract == 'osi.table/1' and check_csv_safety:
            _verify_csv_payload_safety(payload_bytes)
        elif contract == 'osi.design/1':
            try:
                design_obj = osi_run.strict_json_loads(payload_bytes)
                osi_run.check_design(design_obj)
            except Exception as exc:
                raise SkillError('HANDOFF_TAMPERED', f'invalid osi.design/1 payload: {exc}') from None

    prov_run_id = env_doc['provenance'].get('runId', '')
    qc_override_recorded = bool(
        (isinstance(prov_run_id, str) and QC_OVERRIDE_TAG in prov_run_id)
        or env_doc['label'].startswith(QC_OVERRIDE_LABEL_PREFIX)
    )

    return dict(
        valid=True,
        handoffId=env_doc['handoffId'],
        payloadContract=contract,
        toApp=env_doc['toApp'],
        fileName=file_name,
        envelopeSha256=env_sha,
        rawSha256=actual_raw_sha,
        cleanSha256=computed_clean_sha,
        qcOverrideRecorded=qc_override_recorded,
        payloadPath=payload_path,
        envelope=env_doc,
    )


# ------------------------------------------------------------------ CLI
def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        allow_abbrev=False,
    )
    ap.add_argument('run_dir', nargs='?', default=None, help='Validated lab-skills run directory containing run.osi.json or batch.osi.json')
    ap.add_argument('--outdir', default=None, help='Output directory for osi-handoff-v2 bundle(s)')
    ap.add_argument('--payload', nargs='+', default=None, help='Specific artifact filename(s) inside run_dir to export')
    ap.add_argument('--target', choices=('all', 'sigcurve', 'figsmith'), default='all',
                    help='Filter artifacts by downstream target (default: all)')
    ap.add_argument('--to-app', default=None, help='Explicit consumer app slug (overrides default sigcurve/figsmith)')
    ap.add_argument('--contract', choices=('osi.table/1', 'osi.panel.png/1', 'osi.design/1'), default=None,
                    help='Explicit OSI payload contract')
    ap.add_argument('--design', default=None, help='Optional YAML/JSON file containing design.v1 unit metadata')
    ap.add_argument('--include-design', action='store_true', help='Also emit an osi.design/1 bundle alongside tables/panels')
    ap.add_argument('--privacy-tier', choices=PRIVACY_TIERS, default='summary_only',
                    help='Privacy/redaction tier (default: summary_only)')
    ap.add_argument('--anonymize-samples', action='store_true',
                    help='Replace known sample names from sampleHandles with opaque handles in CSV exports')
    ap.add_argument('--label', default=None, help='Optional custom handoff label (NFC, path-redacted)')
    ap.add_argument('--flat', action='store_true',
                    help='Write a single bundle directly into --outdir instead of <outdir>/<handoffId>/')
    ap.add_argument('--allow-failed-qc', action='store_true',
                    help='Allow export when qc.auto == "failed" and record the override in provenance')
    ap.add_argument('--verify', default=None, metavar='BUNDLE_DIR',
                    help='Verify an existing osi-handoff-v2 bundle directory fail-closed')
    ap.add_argument('--consumer', default=None, help='Expected toApp consumer slug when using --verify')
    ap.add_argument('--json', action='store_true', dest='as_json', help='Print machine-readable JSON output')
    args = ap.parse_args(argv)

    if args.verify:
        res = verify_handoff_bundle(args.verify, expected_consumer=args.consumer)
        if args.as_json:
            print(canonical_json_rfc8785({k: v for k, v in res.items() if k != 'payloadPath'}))
        else:
            qc_note = ', qc_override=allow_failed_qc' if res['qcOverrideRecorded'] else ''
            print(
                f"Verified osi-handoff-v2 ({res['handoffId']}): "
                f"contract={res['payloadContract']}, to={res['toApp']}, "
                f"file={res['fileName']}, sha256={res['rawSha256'][:12]}{qc_note}"
            )
        return res

    if not args.run_dir:
        raise SkillError('INVALID_ARGUMENT', 'export_handoff requires RUN_DIR (or --verify BUNDLE_DIR)')
    if not args.outdir:
        raise SkillError('INVALID_ARGUMENT', 'export_handoff requires --outdir DIR')

    res = export_run_handoffs(
        args.run_dir,
        args.outdir,
        payloads=args.payload,
        target=args.target,
        to_app=args.to_app,
        payload_contract=args.contract,
        label=args.label,
        design=args.design,
        include_design_bundle=args.include_design,
        privacy_tier=args.privacy_tier,
        anonymize_samples=args.anonymize_samples,
        allow_failed_qc=args.allow_failed_qc,
        flat=args.flat,
    )
    if args.as_json:
        summary = dict(
            schemaVersion=res['schemaVersion'],
            runId=res['runId'],
            tool=res['tool'],
            qcAuto=res['qcAuto'],
            allowFailedQc=res['allowFailedQc'],
            privacyTier=res['privacyTier'],
            designRef=res['designRef'],
            bundles=[
                dict(
                    handoffId=b['handoffId'],
                    toApp=b['toApp'],
                    payloadContract=b['payloadContract'],
                    fileName=b['fileName'],
                    envelopeSha256=b['envelopeSha256'],
                    rawSha256=b['rawSha256'],
                    cleanSha256=b['cleanSha256'],
                    qcOverrideRecorded=b['qcOverrideRecorded'],
                )
                for b in res['bundles']
            ],
        )
        print(canonical_json_rfc8785(summary))
    else:
        print(
            f"Exported {len(res['bundles'])} osi-handoff-v2 bundle(s) for {res['tool']} "
            f"[qc={res['qcAuto']}, privacy={res['privacyTier']}] -> {args.outdir}"
        )
    return res


if __name__ == '__main__':
    main()
