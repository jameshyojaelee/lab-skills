#!/usr/bin/env python3
"""Cross-run Batch QC Summary Aggregator & Drift Detector for lab-skills envelope.v1 runs.

    python3 -m lab_skills batch_qc_summary PATH [PATH ...] [--outdir DIR] [--fail-on-invalid]

Scans one or more lab-skills run folders (or parent directories), validates every
discovered `run.osi.json` against closed `envelope.v1` contract rules, refuses
symlinks & FIFOs via O_NOFOLLOW, detects cross-run metrological drift and outlier spikes,
redacts host paths, and emits a deterministic batch QC rollup + provenance manifest:
  - batch_qc.json       deterministic per-run & cross-run QC + drift summary
  - batch_qc.csv        formula-safe per-run rollup table
  - batch.osi.json      schema-valid envelope.v1 record for the batch rollup itself
  - repro_manifest.json schema-closed repro_manifest.v1 provenance manifest (0600)
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import stat
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import osi_run
import repro_manifest
from osi_run import SkillError

HANDLE_SUFFIX_RE = re.compile(r'\[a_[0-9a-f]{12}\]$')

# Machine-readable cross-run drift & outlier finding codes
CODE_STD_EFFICIENCY_DRIFT = 'DRIFT_STD_EFFICIENCY'
CODE_STD_SLOPE_DRIFT = 'DRIFT_STD_SLOPE'
CODE_STD_R2_DRIFT = 'DRIFT_STD_R2'
CODE_STD_EFFICIENCY_OUT_OF_RANGE = 'BATCH_STD_EFFICIENCY_OUT_OF_RANGE'
CODE_STD_R2_BELOW_THRESHOLD = 'BATCH_STD_R2_BELOW_THRESHOLD'
CODE_NTC_CONTAMINATION = 'BATCH_NTC_CONTAMINATION'
CODE_NTC_MISSING = 'BATCH_NTC_MISSING'
CODE_CONTROL_FAILURE = 'BATCH_CONTROL_FAILURE'
CODE_CALIBRATION_MIXED = 'DRIFT_CALIBRATION_MIXED'
CODE_CALIBRATION_SCALE = 'DRIFT_CALIBRATION_SCALE'
CODE_REPLICATE_CV_SPIKE = 'DRIFT_REPLICATE_CV_SPIKE'
CODE_SIBLING_SUMMARY_CORRUPT = 'BATCH_SIBLING_SUMMARY_CORRUPT'

DEFAULT_MAX_EFFICIENCY_DRIFT_PCT = 5.0
DEFAULT_MAX_SLOPE_DRIFT = 0.15
DEFAULT_MAX_R2_DRIFT = 0.015
DEFAULT_MAX_REPLICATE_CV_PCT = 25.0
DEFAULT_MAX_CQ_SD_CYCLES = 0.2


def _normalize_finding_key(finding):
    return HANDLE_SUFFIX_RE.sub('', str(finding))


def _discover_run_files(paths, outdir_abs):
    """Return sorted list of (run_osi_path, base_label_hint, pre_error) without following symlinks."""
    candidates = []
    for raw_p in paths:
        p = os.path.abspath(os.fspath(raw_p))
        if os.path.islink(p):
            candidates.append((p, os.path.basename(p) or 'run', 'symlinked input path refused'))
            continue
        if os.path.lexists(p):
            st = os.lstat(p)
            if not stat.S_ISREG(st.st_mode) and not stat.S_ISDIR(st.st_mode):
                raise SkillError('INVALID_ARGUMENT', f'refusing non-regular input path: {os.path.basename(p)}')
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


def _read_optional_sibling_json(run_dir, filename):
    p = os.path.join(run_dir, filename)
    if not os.path.lexists(p):
        return None
    fh, _ = osi_run.open_regular_nofollow(p)
    with fh:
        raw = fh.read()
    return osi_run.strict_json_loads(raw)


def _read_optional_bulk_cvs(run_dir):
    """Compute per-sample replicate CV (%) from bulk.csv if present in a qpcr_quant run folder."""
    p = os.path.join(run_dir, 'bulk.csv')
    if not os.path.lexists(p):
        return []
    fh, _ = osi_run.open_regular_nofollow(p)
    with fh:
        text = fh.read().decode('utf-8-sig')
    by_sample = {}
    for row in csv.DictReader(io.StringIO(text, newline='')):
        smp = (row.get('sample') or '').strip()
        try:
            val = float(row.get('per_bead', ''))
        except (TypeError, ValueError):
            continue
        if smp and math.isfinite(val) and val > 0:
            by_sample.setdefault(smp, []).append(val)
    cvs = []
    for smp, vals in sorted(by_sample.items()):
        if len(vals) >= 2:
            arr = np.asarray(vals, dtype=float)
            mean_v = float(arr.mean())
            if mean_v > 0:
                cvs.append(float(arr.std(ddof=1) / mean_v * 100.0))
    return cvs


def _extract_run_metrology(doc, run_dir):
    """Extract standard-curve, control, calibration, and replicate-CV metrology for cross-run drift analysis."""
    tool = doc['tool']
    measurements = doc['measurements']
    findings_list = list(doc['qc']['findings'])
    norm_findings = [_normalize_finding_key(f) for f in findings_list]

    local_summary = None
    sibling_error = None
    for sname in ('summary.json', 'qc.json', 'recount_summary.json', 'provenance.json'):
        if os.path.lexists(os.path.join(run_dir, sname)):
            try:
                local_summary = _read_optional_sibling_json(run_dir, sname)
            except Exception as exc:
                err_txt = exc.message if isinstance(exc, SkillError) else str(exc)
                sibling_error = f'{sname}: {str(err_txt).splitlines()[0][:160]}'
            break

    # 1. Standard curve metrics (efficiency %, slope, R2)
    eff_pct = None
    slope = None
    r2 = None
    for m in measurements:
        if m['status'] != 'measured' or not osi_run._is_real_number(m['value']):
            continue
        m_base = _normalize_finding_key(m['metric'])
        if m_base == 'standard_efficiency':
            v = float(m['value'])
            eff_pct = v * 100.0 if m['unit'] == '1' and v <= 3.0 else v
        elif m_base in ('standard_slope', 'slope'):
            slope = float(m['value'])
        elif m_base == 'standard_r2':
            r2 = float(m['value'])

    if isinstance(local_summary, dict) and isinstance(local_summary.get('standard_curve'), dict):
        sc = local_summary['standard_curve']
        if osi_run._is_real_number(sc.get('slope')):
            slope = float(sc['slope'])
        if eff_pct is None and osi_run._is_real_number(sc.get('efficiency')):
            eff_pct = float(sc['efficiency']) * 100.0
        if r2 is None and osi_run._is_real_number(sc.get('r2')):
            r2 = float(sc['r2'])

    if slope is None and eff_pct is not None and eff_pct > -99.0 and abs(eff_pct) > 1e-6:
        denom = math.log10(1.0 + eff_pct / 100.0)
        if abs(denom) > 1e-9:
            slope = -1.0 / denom

    # 2. Controls & NTC provenance
    present_controls = set()
    missing_controls = set(
        f.split(':', 1)[1] for f in findings_list if f.startswith('control_missing:') and ':' in f
    )
    if isinstance(local_summary, dict) and isinstance(local_summary.get('controls'), dict):
        c_block = local_summary['controls']
        if isinstance(c_block.get('present'), list):
            present_controls.update(str(x) for x in c_block['present'] if x)
        if isinstance(c_block.get('missing'), list):
            missing_controls.update(str(x) for x in c_block['missing'] if x)

    ntc_contaminated = (
        any(nf in ('ntc_after_lowest_standard:flagged', 'ntc_without_cq:flagged', 'control_without_product:flagged') for nf in norm_findings)
        or (
            isinstance(local_summary, dict)
            and isinstance(local_summary.get('ntc'), dict)
            and osi_run._is_int(local_summary['ntc'].get('n_called'))
            and local_summary['ntc']['n_called'] > 0
        )
    )
    ntc_missing = (
        'no_template_control' in missing_controls
        or any(
            nf in (
                'ntc_after_lowest_standard:missing_evidence',
                'control_without_product:missing_evidence',
                'control_without_product:import_error',
            )
            for nf in norm_findings
        )
    )

    non_ntc_missing = sorted(
        c for c in missing_controls
        if c != 'no_template_control' and not (tool == 'library_cq_qc' and c == 'standard_curve')
    )
    other_control_failed = any(
        nf in ('standards_unclipped:flagged', 'standards_unclipped:missing_evidence')
        for nf in norm_findings
    )

    # 3. Replicate CV & Cq SD signals
    rep_cvs_pct = []
    rep_cq_sds = []
    flagged_rep_finding = any(
        nf.startswith(('replicate_sd:flagged', 'replicate_cv:flagged'))
        for nf in norm_findings
    )

    for m in measurements:
        if m['status'] != 'measured' or not osi_run._is_real_number(m['value']):
            continue
        m_base = _normalize_finding_key(m['metric']).lower()
        if m_base.endswith(('_cv', '_cv_pct')) or 'replicate_cv' in m_base:
            v = float(m['value'])
            rep_cvs_pct.append(v * 100.0 if m['unit'] == '1' else v)

    single_bead_cvs_pct = []
    if isinstance(local_summary, dict):
        # cell_count groups
        if isinstance(local_summary.get('groups'), list):
            for grp in local_summary['groups']:
                if not isinstance(grp, dict):
                    continue
                for ck in ('total_per_ml_cv_pct', 'live_per_ml_cv_pct', 'viability_pct_cv_pct', 'cube1_pct_cv_pct', 'cube2_pct_cv_pct'):
                    v = grp.get(ck)
                    if osi_run._is_real_number(v):
                        rep_cvs_pct.append(float(v))
        # image_recount replicate reads per group
        if tool == 'cell_image_recount' and isinstance(local_summary.get('reads'), list):
            by_grp = {}
            for rd in local_summary['reads']:
                if isinstance(rd, dict) and osi_run._is_real_number(rd.get('recount_pct')):
                    by_grp.setdefault(str(rd.get('group', '')), []).append(float(rd['recount_pct']))
            for gvals in by_grp.values():
                if len(gvals) >= 2:
                    arr = np.asarray(gvals, dtype=float)
                    mean_v = float(arr.mean())
                    if mean_v >= 5.0:
                        rep_cvs_pct.append(float(arr.std(ddof=1) / mean_v * 100.0))
        # library_quant replicate Cq SDs
        if isinstance(local_summary.get('libraries'), list):
            for lib in local_summary['libraries']:
                if not isinstance(lib, dict):
                    continue
                for k, v in lib.items():
                    if k.endswith('_cq_sd') and osi_run._is_real_number(v):
                        rep_cq_sds.append(float(v))
        # cq_qc replicate SDs
        if tool == 'library_cq_qc' and isinstance(local_summary.get('samples'), dict):
            for blocks in local_summary['samples'].values():
                if isinstance(blocks, dict):
                    for blk in blocks.values():
                        if isinstance(blk, dict) and osi_run._is_real_number(blk.get('sd')):
                            rep_cq_sds.append(float(blk['sd']))
        # qpcr_quant single_bead CVs + bulk replicates
        if isinstance(local_summary.get('single_bead'), dict):
            for sb in local_summary['single_bead'].values():
                if isinstance(sb, dict) and osi_run._is_real_number(sb.get('per_bead_cv')):
                    single_bead_cvs_pct.append(float(sb['per_bead_cv']) * 100.0)
        if isinstance(local_summary.get('bulk'), dict):
            try:
                bulk_cvs = _read_optional_bulk_cvs(run_dir)
            except Exception as exc:
                err_txt = exc.message if isinstance(exc, SkillError) else str(exc)
                sibling_error = sibling_error or f'bulk.csv: {str(err_txt).splitlines()[0][:160]}'
                bulk_cvs = []
            if bulk_cvs:
                rep_cvs_pct.extend(bulk_cvs)
            else:
                for bk in local_summary['bulk'].values():
                    if (
                        isinstance(bk, dict)
                        and osi_run._is_real_number(bk.get('mean'))
                        and bk['mean'] > 0
                        and osi_run._is_real_number(bk.get('min'))
                        and osi_run._is_real_number(bk.get('max'))
                        and osi_run._is_real_number(bk.get('count'))
                        and bk['count'] >= 2
                    ):
                        # Lower-bound CV estimate from range on >=2 replicates: SD >= (max - min) / sqrt(2 * count)
                        est_sd = (float(bk['max']) - float(bk['min'])) / math.sqrt(2.0 * float(bk['count']))
                        rep_cvs_pct.append(100.0 * est_sd / float(bk['mean']))

    return dict(
        tool=tool,
        calibration=doc['calibration'],
        eff_pct=eff_pct,
        slope=slope,
        r2=r2,
        present_controls=present_controls,
        missing_controls=missing_controls,
        ntc_contaminated=ntc_contaminated,
        ntc_missing=ntc_missing,
        non_ntc_missing=non_ntc_missing,
        other_control_failed=other_control_failed,
        rep_cvs_pct=rep_cvs_pct,
        rep_cq_sds=rep_cq_sds,
        single_bead_cvs_pct=single_bead_cvs_pct,
        flagged_rep_finding=flagged_rep_finding,
        sibling_error=sibling_error,
    )


def _mad_outliers(pairs, min_floor, min_abs_delta):
    """Given [(label, float_val)] with len >= 3, return labels of robust MAD outliers."""
    if len(pairs) < 3:
        return []
    vals = np.asarray([v for _, v in pairs], dtype=float)
    med = float(np.median(vals))
    mad_sigma = max(float(1.4826 * np.median(np.abs(vals - med))), min_floor)
    return [
        lbl for lbl, v in pairs
        if abs(v - med) > 3.5 * mad_sigma and abs(v - med) >= min_abs_delta
    ]


def _detect_cross_run_drift(valid_entries):
    """Detect cross-run drift & outlier QC findings across validated run entries.

    Returns sorted list of structured finding dicts with clear machine-readable codes.
    """
    findings = []
    if not valid_entries:
        return findings

    # 1. Standard-curve slope / efficiency / R2 drift + batch-wide out-of-range degradation
    eff_pairs = [(e['run_label'], e['meta']['eff_pct']) for e in valid_entries if e['meta']['eff_pct'] is not None]
    out_of_range_eff = [(lbl, v) for lbl, v in eff_pairs if v < 90.0 or v > 110.0]
    if out_of_range_eff:
        findings.append(dict(
            code=CODE_STD_EFFICIENCY_OUT_OF_RANGE,
            severity='flagged',
            category='standard_curve_qc',
            affected_runs=sorted(lbl for lbl, _ in out_of_range_eff),
            metric='standard_efficiency',
            observed=dict(
                min=round(min(v for _, v in out_of_range_eff), 4),
                max=round(max(v for _, v in out_of_range_eff), 4),
                accepted_range=[90.0, 110.0],
            ),
            message=(
                f'Standard-curve efficiency outside [90%, 110%] in {len(out_of_range_eff)} run(s): '
                f'{", ".join(sorted(lbl for lbl, _ in out_of_range_eff))}.'
            ),
        ))
    if len(eff_pairs) >= 2:
        vals = [v for _, v in eff_pairs]
        lo_v, hi_v = min(vals), max(vals)
        spread = hi_v - lo_v
        outliers = _mad_outliers(eff_pairs, min_floor=0.75, min_abs_delta=3.0)
        if spread > DEFAULT_MAX_EFFICIENCY_DRIFT_PCT or outliers:
            affected = outliers if (outliers and spread <= DEFAULT_MAX_EFFICIENCY_DRIFT_PCT) else [lbl for lbl, _ in eff_pairs]
            findings.append(dict(
                code=CODE_STD_EFFICIENCY_DRIFT,
                severity='flagged',
                category='standard_curve_drift',
                affected_runs=sorted(affected),
                metric='standard_efficiency',
                observed=dict(
                    min=round(lo_v, 4),
                    max=round(hi_v, 4),
                    spread=round(spread, 4),
                    threshold=DEFAULT_MAX_EFFICIENCY_DRIFT_PCT,
                ),
                message=(
                    f'Standard-curve efficiency drifted across {len(eff_pairs)} runs '
                    f'({lo_v:.1f}% to {hi_v:.1f}%, spread {spread:.1f} pct pts > {DEFAULT_MAX_EFFICIENCY_DRIFT_PCT:.1f}).'
                ),
            ))

    slope_pairs = [(e['run_label'], e['meta']['slope']) for e in valid_entries if e['meta']['slope'] is not None]
    if len(slope_pairs) >= 2:
        vals = [v for _, v in slope_pairs]
        lo_s, hi_s = min(vals), max(vals)
        spread_s = hi_s - lo_s
        outliers_s = _mad_outliers(slope_pairs, min_floor=0.025, min_abs_delta=0.10)
        if spread_s > DEFAULT_MAX_SLOPE_DRIFT or outliers_s:
            affected = outliers_s if (outliers_s and spread_s <= DEFAULT_MAX_SLOPE_DRIFT) else [lbl for lbl, _ in slope_pairs]
            findings.append(dict(
                code=CODE_STD_SLOPE_DRIFT,
                severity='flagged',
                category='standard_curve_drift',
                affected_runs=sorted(affected),
                metric='standard_slope',
                observed=dict(
                    min=round(lo_s, 4),
                    max=round(hi_s, 4),
                    spread=round(spread_s, 4),
                    threshold=DEFAULT_MAX_SLOPE_DRIFT,
                ),
                message=(
                    f'Standard-curve slope drifted across {len(slope_pairs)} runs '
                    f'({lo_s:.3f} to {hi_s:.3f}, spread {spread_s:.3f} > {DEFAULT_MAX_SLOPE_DRIFT:.3f}).'
                ),
            ))

    r2_pairs = [(e['run_label'], e['meta']['r2']) for e in valid_entries if e['meta']['r2'] is not None]
    low_r2_runs = [(lbl, v) for lbl, v in r2_pairs if v < 0.99]
    if low_r2_runs:
        findings.append(dict(
            code=CODE_STD_R2_BELOW_THRESHOLD,
            severity='flagged',
            category='standard_curve_qc',
            affected_runs=sorted(lbl for lbl, _ in low_r2_runs),
            metric='standard_r2',
            observed=dict(
                min=round(min(v for _, v in low_r2_runs), 5),
                threshold=0.99,
            ),
            message=f'Standard-curve R2 < 0.99 in {len(low_r2_runs)} run(s): {", ".join(sorted(lbl for lbl, _ in low_r2_runs))}.',
        ))
    if len(r2_pairs) >= 2:
        vals = [v for _, v in r2_pairs]
        lo_r, hi_r = min(vals), max(vals)
        spread_r = hi_r - lo_r
        mixed_r2 = (lo_r < 0.99 <= hi_r)
        if spread_r > DEFAULT_MAX_R2_DRIFT or mixed_r2:
            bad_r2 = [lbl for lbl, v in r2_pairs if v < 0.99] or [lbl for lbl, _ in r2_pairs]
            findings.append(dict(
                code=CODE_STD_R2_DRIFT,
                severity='flagged',
                category='standard_curve_drift',
                affected_runs=sorted(bad_r2),
                metric='standard_r2',
                observed=dict(
                    min=round(lo_r, 5),
                    max=round(hi_r, 5),
                    spread=round(spread_r, 5),
                    threshold=DEFAULT_MAX_R2_DRIFT,
                ),
                message=f'Standard-curve R2 degraded across runs ({lo_r:.4f} to {hi_r:.4f}).',
            ))

    # 2. NTC / control failures across runs
    ntc_contam_runs = sorted(e['run_label'] for e in valid_entries if e['meta']['ntc_contaminated'])
    if ntc_contam_runs:
        findings.append(dict(
            code=CODE_NTC_CONTAMINATION,
            severity='flagged',
            category='ntc_control_failure',
            affected_runs=ntc_contam_runs,
            metric='ntc_contamination',
            observed=dict(n_affected=len(ntc_contam_runs), n_valid_runs=len(valid_entries)),
            message=f'NTC or negative-control amplification/product detected in {len(ntc_contam_runs)} run(s): {", ".join(ntc_contam_runs)}.',
        ))

    ntc_missing_runs = sorted(e['run_label'] for e in valid_entries if e['meta']['ntc_missing'])
    if ntc_missing_runs:
        findings.append(dict(
            code=CODE_NTC_MISSING,
            severity='flagged',
            category='ntc_control_failure',
            affected_runs=ntc_missing_runs,
            metric='no_template_control',
            observed=dict(n_affected=len(ntc_missing_runs), n_valid_runs=len(valid_entries)),
            message=f'Missing or unevaluated no-template control (NTC) in {len(ntc_missing_runs)} run(s): {", ".join(ntc_missing_runs)}.',
        ))

    ctrl_fail_runs = set()
    ctrl_reasons = set()
    for e in valid_entries:
        if e['meta']['non_ntc_missing']:
            ctrl_fail_runs.add(e['run_label'])
            for c in e['meta']['non_ntc_missing']:
                ctrl_reasons.add(f'missing:{c}')
        if e['meta']['other_control_failed']:
            ctrl_fail_runs.add(e['run_label'])
            ctrl_reasons.add('standards_clipped_or_missing')

    # Also detect inconsistent control presence across >=2 runs of the same tool
    by_tool_entries = {}
    for e in valid_entries:
        by_tool_entries.setdefault(e['meta']['tool'], []).append(e)
    for t_name, t_entries in sorted(by_tool_entries.items()):
        if len(t_entries) >= 2:
            union_present = set().union(*(te['meta']['present_controls'] for te in t_entries))
            for ctrl_kind in sorted(union_present):
                lacking = [
                    te['run_label'] for te in t_entries
                    if ctrl_kind not in te['meta']['present_controls']
                ]
                if lacking and ctrl_kind != 'no_template_control':
                    ctrl_fail_runs.update(lacking)
                    ctrl_reasons.add(f'inconsistent:{ctrl_kind}')

    if ctrl_fail_runs:
        findings.append(dict(
            code=CODE_CONTROL_FAILURE,
            severity='flagged',
            category='ntc_control_failure',
            affected_runs=sorted(ctrl_fail_runs),
            metric='experimental_controls',
            observed=dict(n_affected=len(ctrl_fail_runs), reasons=sorted(ctrl_reasons)),
            message=f'Experimental control failure or missing control across {len(ctrl_fail_runs)} run(s) ({", ".join(sorted(ctrl_reasons))}).',
        ))

    # 3. Uncalibrated gel/image runs mixed with calibrated runs (+ pixel-scale mismatch)
    calibrated_tools = {
        e['meta']['tool'] for e in valid_entries if e['meta']['calibration']['status'] in ('measured', 'bound')
    }
    calibrated_runs = []
    uncalibrated_image_runs = []
    for e in valid_entries:
        cal = e['meta']['calibration']
        cls = repro_manifest.classify_calibration(
            cal,
            tool=e['meta']['tool'],
            has_calibrated_same_tool=(e['meta']['tool'] in calibrated_tools),
        )
        if cls in ('measured', 'bound'):
            calibrated_runs.append(e)
        elif cls == 'uncalibrated':
            uncalibrated_image_runs.append(e)

    if calibrated_runs and uncalibrated_image_runs:
        affected_cal = sorted({e['run_label'] for e in (calibrated_runs + uncalibrated_image_runs)})
        findings.append(dict(
            code=CODE_CALIBRATION_MIXED,
            severity='flagged',
            category='calibration_consistency',
            affected_runs=affected_cal,
            metric='calibration_status',
            observed=dict(
                calibrated_runs=sorted(e['run_label'] for e in calibrated_runs),
                uncalibrated_runs=sorted(e['run_label'] for e in uncalibrated_image_runs),
            ),
            message=(
                f'Mixed calibration provenance: {len(calibrated_runs)} calibrated run(s) pooled with '
                f'{len(uncalibrated_image_runs)} uncalibrated gel/image run(s).'
            ),
        ))

    for t_name, t_entries in sorted(by_tool_entries.items()):
        scales = [
            (te['run_label'], float(te['meta']['calibration']['umPerPx']))
            for te in t_entries
            if te['meta']['calibration']['status'] in ('measured', 'bound')
            and osi_run._is_real_number(te['meta']['calibration'].get('umPerPx'))
        ]
        if len(scales) >= 2:
            s_vals = [v for _, v in scales]
            lo_um, hi_um = min(s_vals), max(s_vals)
            if lo_um > 0 and (hi_um / lo_um) > 1.05:
                findings.append(dict(
                    code=CODE_CALIBRATION_SCALE,
                    severity='flagged',
                    category='calibration_consistency',
                    affected_runs=sorted(lbl for lbl, _ in scales),
                    metric='umPerPx',
                    observed=dict(tool=t_name, min_um_per_px=round(lo_um, 4), max_um_per_px=round(hi_um, 4)),
                    message=f'Calibrated pixel scale drifted across {t_name} runs ({lo_um:g} vs {hi_um:g} um/px).',
                ))

    # 4. Replicate CV spikes (within-run threshold breach OR cross-run relative CV spike)
    cv_spike_runs = set()
    max_obs_cv = 0.0
    max_obs_cq_sd = 0.0

    for e in valid_entries:
        m = e['meta']
        run_max_cv = max(m['rep_cvs_pct']) if m['rep_cvs_pct'] else 0.0
        run_max_sd = max(m['rep_cq_sds']) if m['rep_cq_sds'] else 0.0
        max_obs_cv = max(max_obs_cv, run_max_cv)
        max_obs_cq_sd = max(max_obs_cq_sd, run_max_sd)
        if m['flagged_rep_finding'] or run_max_cv > DEFAULT_MAX_REPLICATE_CV_PCT or run_max_sd > DEFAULT_MAX_CQ_SD_CYCLES:
            cv_spike_runs.add(e['run_label'])

    # Cross-run relative CV jump within the same tool
    for t_name, t_entries in sorted(by_tool_entries.items()):
        run_cv_Maxima = [
            (te['run_label'], max(te['meta']['rep_cvs_pct']))
            for te in t_entries
            if te['meta']['rep_cvs_pct']
        ]
        if len(run_cv_Maxima) >= 2:
            min_cv = min(v for _, v in run_cv_Maxima)
            baseline = max(min_cv, 1.0)
            for lbl, v in run_cv_Maxima:
                if v >= 15.0 and (v - min_cv) >= 12.0 and (v / baseline) >= 2.5:
                    cv_spike_runs.add(lbl)
                    max_obs_cv = max(max_obs_cv, v)

        run_sb_Maxima = [
            (te['run_label'], max(te['meta']['single_bead_cvs_pct']))
            for te in t_entries
            if te['meta']['single_bead_cvs_pct']
        ]
        if len(run_sb_Maxima) >= 2:
            min_sb = min(v for _, v in run_sb_Maxima)
            for lbl, v in run_sb_Maxima:
                if v > 50.0 and (v >= 2.0 * max(min_sb, 1.0) or v > 60.0):
                    cv_spike_runs.add(lbl)
                    max_obs_cv = max(max_obs_cv, v)

    if cv_spike_runs:
        findings.append(dict(
            code=CODE_REPLICATE_CV_SPIKE,
            severity='flagged',
            category='replicate_cv_spike',
            affected_runs=sorted(cv_spike_runs),
            metric='replicate_cv',
            observed=dict(
                max_cv_pct=round(max_obs_cv, 3) if max_obs_cv > 0 else None,
                max_cq_sd_cycles=round(max_obs_cq_sd, 4) if max_obs_cq_sd > 0 else None,
                cv_threshold_pct=DEFAULT_MAX_REPLICATE_CV_PCT,
                cq_sd_threshold_cycles=DEFAULT_MAX_CQ_SD_CYCLES,
            ),
            message=f'Replicate CV / Cq SD spike detected in {len(cv_spike_runs)} run(s): {", ".join(sorted(cv_spike_runs))}.',
        ))

    sibling_corrupt_runs = sorted(e['run_label'] for e in valid_entries if e['meta'].get('sibling_error'))
    if sibling_corrupt_runs:
        findings.append(dict(
            code=CODE_SIBLING_SUMMARY_CORRUPT,
            severity='flagged',
            category='artifact_integrity',
            affected_runs=sibling_corrupt_runs,
            metric='sibling_summary',
            observed=dict(n_affected=len(sibling_corrupt_runs)),
            message=f'Corrupt or non-regular optional sibling summary/table in {len(sibling_corrupt_runs)} run(s): {", ".join(sibling_corrupt_runs)}.',
        ))

    findings.sort(key=lambda f: f['code'])
    return findings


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
        return base, None, None

    parent = os.path.dirname(os.path.abspath(run_osi_path))
    if os.path.islink(run_osi_path) or (parent and os.path.islink(parent)):
        base['validation_error'] = 'symlinked run.osi.json refused'
        return base, None, None

    try:
        fh, _ = osi_run.open_regular_nofollow(run_osi_path)
        with fh:
            raw_bytes = fh.read()
        base['record_sha256'] = hashlib.sha256(raw_bytes).hexdigest()
        doc = osi_run.strict_json_loads(raw_bytes)
        osi_run.validate_envelope(doc)
        meta = _extract_run_metrology(doc, parent)
    except Exception as exc:
        err_msg = exc.message if isinstance(exc, SkillError) else str(exc)
        base['validation_error'] = str(err_msg).splitlines()[0][:240]
        return base, None, None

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
    return base, parent, meta


def run(paths, outdir='batch_qc_out', fail_on_invalid=False):
    """Aggregate, validate, and drift-audit multiple lab-skills run directories into a deterministic batch QC summary."""
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    if not paths:
        raise SkillError('INVALID_ARGUMENT', 'at least one run path is required')

    outdir_abs = osi_run.check_no_symlink_ancestors(outdir)
    discovered = _discover_run_files(paths, outdir_abs)

    inspected = [_inspect_one_run(p, label, pre_err) for p, label, pre_err in discovered]
    inspected.sort(key=lambda item: (item[0]['run_label'], item[0]['run_id']))

    run_rows = [item[0] for item in inspected]
    valid_entries = [
        dict(run_label=row['run_label'], run_dir=r_dir, meta=meta)
        for row, r_dir, meta in inspected
        if row['schema_valid'] and r_dir is not None and meta is not None
    ]

    n_invalid = sum(1 for r in run_rows if not r['schema_valid'])
    if fail_on_invalid and n_invalid > 0:
        bad = [f"{r['run_label']}: {r['validation_error']}" for r in run_rows if not r['schema_valid']]
        raise SkillError('INVALID_ARGUMENT', 'invalid run.osi.json record(s): ' + '; '.join(bad))

    os.makedirs(outdir_abs, exist_ok=True)

    drift_findings = _detect_cross_run_drift(valid_entries)
    drift_codes = [f['code'] for f in drift_findings]

    n_runs = len(run_rows)
    n_valid = n_runs - n_invalid
    qc_counts_out = dict(
        pass_=sum(1 for r in run_rows if r['qc_auto'] == 'pass'),
        flagged=sum(1 for r in run_rows if r['qc_auto'] == 'flagged'),
        failed=sum(1 for r in run_rows if r['qc_auto'] == 'failed'),
    )
    qc_counts_out = {'pass': qc_counts_out['pass_'], 'flagged': qc_counts_out['flagged'], 'failed': qc_counts_out['failed']}
    batch_status = (
        'failed' if (n_invalid > 0 or qc_counts_out['failed'] > 0)
        else 'flagged' if (qc_counts_out['flagged'] > 0 or len(drift_findings) > 0)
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
        drift_finding_codes=drift_codes,
        drift_findings=drift_findings,
        repro_manifest_file=repro_manifest.MANIFEST_FILENAME,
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
    if os.path.islink(osi_path):
        raise SkillError('INVALID_ARGUMENT', 'refusing symlinked batch.osi.json in output directory')
    if os.path.exists(osi_path):
        try:
            fh_old, _ = osi_run.open_regular_nofollow(osi_path)
            with fh_old:
                rec.attempt = int(osi_run.strict_json_loads(fh_old.read())['attemptIndex']) + 1
        except (OSError, ValueError, KeyError, TypeError, SkillError):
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
    for df in drift_findings:
        rec.check(df['code'], 'flagged', detail=df['message'])

    rec.metric('runs_evaluated', n_runs, '1')
    rec.metric('runs_schema_valid', n_valid, '1', denominator=n_runs)
    rec.metric('runs_qc_pass', qc_counts_out['pass'], '1', denominator=n_runs)
    rec.metric('runs_qc_flagged', qc_counts_out['flagged'], '1', denominator=n_runs)
    rec.metric('runs_qc_failed', qc_counts_out['failed'], '1', denominator=n_runs)
    rec.metric('qc_pass_rate', 100.0 * qc_counts_out['pass'] / n_runs, '%', denominator=n_runs)
    rec.metric('drift_findings_count', len(drift_findings), '1')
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

    # Emit deterministic repro_manifest.json (0600) covering clean valid runs + batch rollup outputs
    manifest_runs = [
        (e['run_dir'], e['run_label'])
        for e in valid_entries
        if not e['meta'].get('sibling_error')
    ]
    repro_manifest.build_for_batch(
        manifest_runs,
        outdir_abs,
    )
    return summary, batch_env


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        allow_abbrev=False,
    )
    ap.add_argument('paths', nargs='+', help='Run directories, parent directories, or run.osi.json files')
    ap.add_argument('--outdir', default='batch_qc_out', help='Output directory for batch_qc.{json,csv}, batch.osi.json, and repro_manifest.json')
    ap.add_argument('--fail-on-invalid', action='store_true', help='Exit with SkillError if any run.osi.json fails envelope.v1 validation')
    args = ap.parse_args(argv)
    summary, _ = run(args.paths, outdir=args.outdir, fail_on_invalid=args.fail_on_invalid)
    drift_note = f", drift={','.join(summary['drift_finding_codes'])}" if summary['drift_finding_codes'] else ''
    print(
        f"Batch QC ({summary['batch_qc_status']}): {summary['n_runs']} run(s) "
        f"[pass={summary['qc_counts']['pass']}, flagged={summary['qc_counts']['flagged']}, failed={summary['qc_counts']['failed']}{drift_note}] -> {args.outdir}"
    )


if __name__ == '__main__':
    main()
