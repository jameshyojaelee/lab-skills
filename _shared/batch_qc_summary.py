#!/usr/bin/env python3
"""Cross-run Batch QC Summary Aggregator for lab-skills envelope.v1 runs.

    python3 -m lab_skills batch_qc_summary PATH [PATH ...] [--outdir DIR] [--fail-on-invalid]

Scans one or more lab-skills run folders (or parent directories), validates every
discovered `run.osi.json` against closed `envelope.v1` contract rules, refuses
symlinks, redacts host paths, and emits a deterministic batch QC rollup:
  - batch_qc.json   deterministic per-run & cross-run QC summary
  - batch_qc.csv    formula-safe per-run rollup table
  - batch.osi.json  schema-valid envelope.v1 record for the batch rollup itself
"""
import argparse
import hashlib
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import osi_run
from osi_run import SkillError

HANDLE_SUFFIX_RE = re.compile(r'\[a_[0-9a-f]{12}\]$')


def _reject_json_constant(token):
    raise ValueError(f'non-standard JSON token {token!r} is forbidden')


def _normalize_finding_key(finding):
    return HANDLE_SUFFIX_RE.sub('', str(finding))


def _discover_run_files(paths, outdir_abs):
    """Return sorted list of (run_osi_path, base_label_hint) without following symlinked run files."""
    candidates = []
    for raw_p in paths:
        p = os.path.abspath(os.fspath(raw_p))
        if os.path.islink(p):
            candidates.append((p, os.path.basename(p), 'symlinked input path refused'))
            continue
        if os.path.isfile(p):
            if os.path.basename(p) == 'run.osi.json':
                parent_name = os.path.basename(os.path.dirname(p)) or 'run'
                candidates.append((p, parent_name, None))
            else:
                raise SkillError('INVALID_ARGUMENT', f'expected a run folder or run.osi.json, got {os.path.basename(p)}')
            continue
        if not os.path.isdir(p):
            raise SkillError('NOT_FOUND', f'input path not found: {os.path.basename(p)}')

        direct = os.path.join(p, 'run.osi.json')
        if os.path.lexists(direct):
            candidates.append((direct, os.path.basename(p) or 'run', None))
            continue

        for root, dirs, files in os.walk(p, followlinks=False):
            root_abs = os.path.abspath(root)
            if root_abs == outdir_abs or root_abs.startswith(outdir_abs + os.sep):
                dirs[:] = []
                continue
            # Report symlinked subdirectories containing or masquerading as run folders
            kept_dirs = []
            for d in sorted(dirs):
                full_d = os.path.join(root, d)
                if os.path.abspath(full_d) == outdir_abs:
                    continue
                if os.path.islink(full_d):
                    rel_d = os.path.relpath(full_d, p).replace(os.sep, '/')
                    candidates.append((os.path.join(full_d, 'run.osi.json'), rel_d, 'symlinked run directory refused'))
                else:
                    kept_dirs.append(d)
            dirs[:] = kept_dirs
            if 'run.osi.json' in files:
                f_path = os.path.join(root, 'run.osi.json')
                rel = os.path.relpath(root, p).replace(os.sep, '/')
                label = os.path.basename(p) if rel == '.' else f'{os.path.basename(p)}/{rel}'
                candidates.append((f_path, label, None))

    if not candidates:
        raise SkillError('NOT_FOUND', 'no run.osi.json records found in the provided path(s)')

    # Deduplicate by non-resolved lexical path while disambiguating duplicate labels deterministically
    seen_paths = set()
    unique = []
    for f_path, label, pre_err in sorted(candidates, key=lambda item: (item[1], item[0])):
        if f_path in seen_paths:
            continue
        seen_paths.add(f_path)
        unique.append((f_path, label, pre_err))

    counts = {}
    for _, label, _ in unique:
        counts[label] = counts.get(label, 0) + 1
    used = {}
    disambiguated = []
    for f_path, label, pre_err in unique:
        if counts[label] > 1:
            idx = used.get(label, 0) + 1
            used[label] = idx
            final_label = f'{label}#{idx}'
        else:
            final_label = label
        disambiguated.append((f_path, final_label, pre_err))
    return disambiguated


def _inspect_one_run(run_osi_path, label, pre_error=None):
    base = dict(
        run_label=label,
        run_id='',
        app='',
        tool='',
        study_state='',
        attempt_index=None,
        schema_valid=False,
        qc_auto='failed',
        calibration_status='',
        n_measurements=0,
        n_measured=0,
        n_bound=0,
        n_refused=0,
        n_findings=0,
        missing_controls='',
        findings='',
        record_sha256=None,
        validation_error=None,
    )
    if pre_error:
        base['validation_error'] = pre_error
        return base
    parent = os.path.dirname(os.path.abspath(run_osi_path))
    if os.path.islink(run_osi_path) or (parent and os.path.islink(parent)):
        base['validation_error'] = 'symlinked run.osi.json refused'
        return base

    try:
        with open(run_osi_path, 'rb') as fh:
            raw_bytes = fh.read()
        base['record_sha256'] = hashlib.sha256(raw_bytes).hexdigest()
        doc = json.loads(raw_bytes.decode('utf-8'), parse_constant=_reject_json_constant)
        osi_run.validate_envelope(doc)
    except Exception as exc:
        base['validation_error'] = str(exc).splitlines()[0][:240]
        return base

    measurements = doc['measurements']
    n_measured = sum(1 for m in measurements if m['status'] == 'measured')
    n_bound = sum(1 for m in measurements if m['status'] == 'bound')
    n_refused = sum(1 for m in measurements if m['status'] == 'refused')
    findings_list = list(doc['qc']['findings'])
    missing_ctrls = [
        f.split(':', 1)[1] for f in findings_list if f.startswith('control_missing:') and ':' in f
    ]

    base.update(
        run_id=doc['runId'],
        app=doc['app'],
        tool=doc['tool'],
        study_state=doc['studyState'],
        attempt_index=doc['attemptIndex'],
        schema_valid=True,
        qc_auto=doc['qc']['auto'],
        calibration_status=doc['calibration']['status'],
        n_measurements=len(measurements),
        n_measured=n_measured,
        n_bound=n_bound,
        n_refused=n_refused,
        n_findings=len(findings_list),
        missing_controls=';'.join(missing_ctrls),
        findings=';'.join(findings_list),
        validation_error=None,
    )
    return base


def run(paths, outdir='batch_qc_out', fail_on_invalid=False):
    """Aggregate and validate multiple lab-skills run directories into a deterministic batch QC summary."""
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    if not paths:
        raise SkillError('INVALID_ARGUMENT', 'at least one run path is required')

    outdir_abs = os.path.abspath(os.fspath(outdir))
    if os.path.islink(outdir_abs):
        raise SkillError('INVALID_ARGUMENT', f'refusing symlinked output directory: {os.path.basename(outdir_abs)}')

    discovered = _discover_run_files(paths, outdir_abs)
    run_rows = [_inspect_one_run(p, label, pre_err) for p, label, pre_err in discovered]
    run_rows.sort(key=lambda r: (r['run_label'], r['run_id']))

    n_invalid = sum(1 for r in run_rows if not r['schema_valid'])
    if fail_on_invalid and n_invalid > 0:
        bad = [f"{r['run_label']}: {r['validation_error']}" for r in run_rows if not r['schema_valid']]
        raise SkillError('INVALID_ARGUMENT', 'invalid run.osi.json record(s): ' + '; '.join(bad))

    os.makedirs(outdir_abs, exist_ok=True)

    n_runs = len(run_rows)
    n_valid = n_runs - n_invalid
    qc_counts = dict(
        pass_=sum(1 for r in run_rows if r['qc_auto'] == 'pass'),
        flagged=sum(1 for r in run_rows if r['qc_auto'] == 'flagged'),
        failed=sum(1 for r in run_rows if r['qc_auto'] == 'failed'),
    )
    qc_counts_out = {'pass': qc_counts['pass_'], 'flagged': qc_counts['flagged'], 'failed': qc_counts['failed']}
    batch_status = (
        'failed' if (n_invalid > 0 or qc_counts_out['failed'] > 0)
        else 'flagged' if qc_counts_out['flagged'] > 0
        else 'pass'
    )

    by_tool = {}
    by_study_state = {}
    calibration_counts = {'measured': 0, 'bound': 0, 'refused': 0}
    missing_controls_counts = {}
    finding_counts = {}

    for r in run_rows:
        tool_key = r['tool'] or '<invalid>'
        bucket = by_tool.setdefault(tool_key, {'n_runs': 0, 'pass': 0, 'flagged': 0, 'failed': 0})
        bucket['n_runs'] += 1
        bucket[r['qc_auto']] += 1

        st_key = r['study_state'] or '<invalid>'
        by_study_state[st_key] = by_study_state.get(st_key, 0) + 1

        if r['calibration_status'] in calibration_counts:
            calibration_counts[r['calibration_status']] += 1

        if r['missing_controls']:
            for ctrl in r['missing_controls'].split(';'):
                if ctrl:
                    missing_controls_counts[ctrl] = missing_controls_counts.get(ctrl, 0) + 1
        if r['findings']:
            for f in r['findings'].split(';'):
                if f:
                    norm_f = _normalize_finding_key(f)
                    finding_counts[norm_f] = finding_counts.get(norm_f, 0) + 1

    m_total = sum(r['n_measurements'] for r in run_rows)
    m_measured = sum(r['n_measured'] for r in run_rows)
    m_bound = sum(r['n_bound'] for r in run_rows)
    m_refused = sum(r['n_refused'] for r in run_rows)

    summary = dict(
        schemaVersion='osi.batch_qc.v1',
        n_runs=n_runs,
        n_schema_valid=n_valid,
        n_schema_invalid=n_invalid,
        batch_qc_status=batch_status,
        qc_counts=qc_counts_out,
        by_tool={k: by_tool[k] for k in sorted(by_tool)},
        by_study_state={k: by_study_state[k] for k in sorted(by_study_state)},
        calibration_counts=calibration_counts,
        measurement_counts=dict(total=m_total, measured=m_measured, bound=m_bound, refused=m_refused),
        missing_controls_counts={k: missing_controls_counts[k] for k in sorted(missing_controls_counts)},
        finding_counts={k: finding_counts[k] for k in sorted(finding_counts)},
        runs=run_rows,
    )

    csv_fields = [
        'run_label', 'run_id', 'app', 'tool', 'study_state', 'attempt_index',
        'schema_valid', 'qc_auto', 'calibration_status',
        'n_measurements', 'n_measured', 'n_bound', 'n_refused',
        'n_findings', 'missing_controls', 'findings', 'record_sha256', 'validation_error',
    ]
    csv_path = os.path.join(outdir_abs, 'batch_qc.csv')
    json_path = os.path.join(outdir_abs, 'batch_qc.json')
    osi_path = os.path.join(outdir_abs, 'batch.osi.json')

    osi_run.write_safe_csv(csv_path, run_rows, fieldnames=csv_fields)
    osi_run.dump(summary, json_path)

    rec = osi_run.Run('batch_qc_summary', outdir_abs)
    # Track reruns on batch.osi.json specifically
    if os.path.islink(osi_path):
        raise SkillError('INVALID_ARGUMENT', 'refusing symlinked batch.osi.json in output directory')
    if os.path.exists(osi_path):
        try:
            with open(osi_path, encoding='utf-8') as fh:
                rec.attempt = int(json.load(fh)['attemptIndex']) + 1
        except (OSError, ValueError, KeyError, TypeError):
            rec.attempt = 1

    for r in run_rows:
        rec.check(
            'envelope_schema_valid',
            'pass' if r['schema_valid'] else 'import_error',
            sample=r['run_label'],
            detail=r['validation_error'],
        )
        rec.check(
            'run_qc_status',
            'pass' if r['qc_auto'] == 'pass' else ('import_error' if r['qc_auto'] == 'failed' else 'flagged'),
            sample=r['run_label'],
        )

    rec.metric('runs_evaluated', n_runs, '1')
    rec.metric('runs_schema_valid', n_valid, '1', denominator=n_runs)
    rec.metric('runs_qc_pass', qc_counts_out['pass'], '1', denominator=n_runs)
    rec.metric('runs_qc_flagged', qc_counts_out['flagged'], '1', denominator=n_runs)
    rec.metric('runs_qc_failed', qc_counts_out['failed'], '1', denominator=n_runs)
    rec.metric('qc_pass_rate', 100.0 * qc_counts_out['pass'] / n_runs, '%', denominator=n_runs)
    rec.metric('measurements_total', m_total, '1')
    rec.metric('measurements_measured', m_measured, '1', denominator=m_total)
    rec.metric('measurements_bound', m_bound, '1', denominator=m_total)
    rec.metric('measurements_refused', m_refused, '1', denominator=m_total)

    files = [
        dict(file='batch_qc.csv', sha256=osi_run.sha256(csv_path), mediaType=osi_run.normalize_media_type('batch_qc.csv')),
        dict(file='batch_qc.json', sha256=osi_run.sha256(json_path), mediaType=osi_run.normalize_media_type('batch_qc.json')),
    ]
    batch_env = rec.envelope(files)
    if batch_status == 'failed':
        batch_env['qc']['auto'] = 'failed'
        osi_run.validate_envelope(batch_env)
    osi_run.dump(batch_env, osi_path)
    return summary, batch_env


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('paths', nargs='+', help='Run directories, parent directories, or run.osi.json files')
    ap.add_argument('--outdir', default='batch_qc_out', help='Output directory for batch_qc.{json,csv} and batch.osi.json')
    ap.add_argument('--fail-on-invalid', action='store_true', help='Exit with SkillError if any run.osi.json fails envelope.v1 validation')
    args = ap.parse_args(argv)
    summary, _ = run(args.paths, outdir=args.outdir, fail_on_invalid=args.fail_on_invalid)
    print(
        f"Batch QC ({summary['batch_qc_status']}): {summary['n_runs']} run(s) "
        f"[pass={summary['qc_counts']['pass']}, flagged={summary['qc_counts']['flagged']}, failed={summary['qc_counts']['failed']}] -> {args.outdir}"
    )


if __name__ == '__main__':
    main()
