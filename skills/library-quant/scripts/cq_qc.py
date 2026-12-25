#!/usr/bin/env python3
"""Summarize CFX Cq and technical replicates without a standard curve."""

import argparse
import csv
import io
import json
import math
import os
import re
import statistics
import sys
from pathlib import Path

import numpy as np

from library_quant import expand, find, norm_well, read_amp, read_cq, read_melt

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / '_shared'))
import labstyle
import osi_run
from osi_run import SkillError

ALLOWED_CQ_QC_TOP_KEYS = frozenset({
    'export_dir', 'outdir', 'cq_file', 'ct_column',
    'groups', 'samples', 'ntc', 'melt', 'product_tm', 'melt_tolerance',
    'study', 'design',
})
ALLOWED_CQ_MELT_KEYS = frozenset({'product_tm', 'tolerance'})
WELL_ID_RE = re.compile(r'^[A-P](?:[1-9]|1\d|2[0-4])$')


def _validate_well_list(spec, where, allow_empty=False):
    if spec is None or spec == '' or spec == []:
        if allow_empty:
            return []
        raise SkillError('INVALID_ARGUMENT', f'{where}: must expand to at least one well')
    expanded = [w for w in expand(spec) if w]
    if not expanded:
        if allow_empty:
            return []
        raise SkillError('INVALID_ARGUMENT', f'{where}: must expand to at least one well')
    bad = [w for w in expanded if not WELL_ID_RE.fullmatch(w)]
    if bad:
        raise SkillError('INVALID_ARGUMENT', f'{where}: invalid 384-well coordinate(s): {", ".join(bad[:5])}')
    return expanded


def _extract_melt_criteria(cfg):
    ptm = cfg.get('product_tm')
    tol = cfg.get('melt_tolerance', 1.5)
    if cfg.get('melt') is not None:
        osi_run.require_mapping_keys(cfg['melt'], 'melt', ALLOWED_CQ_MELT_KEYS)
        if cfg['melt'].get('product_tm') is not None:
            ptm = cfg['melt']['product_tm']
        if cfg['melt'].get('tolerance') is not None:
            tol = cfg['melt']['tolerance']
    ptm = float(osi_run.number(ptm, 'melt.product_tm')) if ptm is not None else None
    tol = float(osi_run.number(tol, 'melt.tolerance')) if tol is not None else 1.5
    return ptm, tol


def _validate_config(cfg):
    osi_run.require_mapping_keys(cfg, 'config', ALLOWED_CQ_QC_TOP_KEYS, required=('groups', 'samples'))
    for sk in ('export_dir', 'outdir', 'cq_file', 'ct_column'):
        if sk in cfg and cfg[sk] is not None and (not isinstance(cfg[sk], str) or not cfg[sk].strip()):
            raise SkillError('INVALID_ARGUMENT', f'config.{sk} must be a non-empty string')
    _extract_melt_criteria(cfg)
    groups = cfg['groups']
    if not isinstance(groups, list) or not groups or not all(isinstance(g, str) and g.strip() for g in groups):
        raise SkillError('INVALID_ARGUMENT', 'config.groups must be a non-empty list of non-empty strings')
    if len(groups) != len(set(groups)):
        raise SkillError('INVALID_ARGUMENT', 'config.groups contains duplicate group names')
    samples = cfg['samples']
    if not isinstance(samples, dict) or not samples:
        raise SkillError('INVALID_ARGUMENT', 'config.samples must be a non-empty mapping')
    group_set = frozenset(groups)
    for sname, block in samples.items():
        if not isinstance(sname, str) or not sname.strip():
            raise SkillError('INVALID_ARGUMENT', 'config.samples keys must be non-empty strings')
        osi_run.require_mapping_keys(block, f'samples.{sname}', group_set, required=tuple(groups))
        for g in groups:
            _validate_well_list(block[g], f'samples.{sname}.{g}', allow_empty=False)
    if 'ntc' in cfg:
        _validate_well_list(cfg.get('ntc'), 'config.ntc', allow_empty=True)
    return cfg


def melt_peaks(export_dir):
    peaks = read_melt(export_dir)
    if peaks:
        return peaks
    plate_view = find(export_dir, '*Melt Curve Plate View Results*.csv')
    if not plate_view:
        return peaks
    fh, _ = osi_run.open_regular_nofollow(plate_view)
    with fh:
        text = osi_run.decode_text_bytes(fh.read())
    reader = csv.reader(io.StringIO(text, newline=''))
    header_row = next(reader, None)
    if not header_row or len(header_row) < 3:
        return peaks
    columns = header_row[2:]
    for rec in reader:
        if len(rec) < 2:
            continue
        row, label, *values = rec
        if not str(label).startswith('Peak '):
            continue
        for column, value in zip(columns, values):
            try:
                tm = float(value)
            except ValueError:
                continue
            if math.isfinite(tm):
                peaks.setdefault(norm_well(str(row) + str(column)), []).append(tm)
    return peaks


def summarize(cq, peaks, wells):
    calls = [cq[w] if math.isfinite(cq[w]) else None for w in wells]
    values = [value for value in calls if value is not None]
    return dict(wells=wells, cq=calls, n_called=len(values),
                mean=statistics.mean(values) if values else None,
                sd=statistics.stdev(values) if len(values) > 1 else None,
                melt_peaks=[peaks.get(w, []) for w in wells])


def plot_cq(samples, ntc, groups, outdir):
    fig, ax = labstyle.figure(size=(5.8, 3.25))
    for i, (sample, blocks) in enumerate(samples.items()):
        for j, group in enumerate(groups):
            calls = [v for v in blocks[group]['cq'] if v is not None]
            offset = (j - (len(groups) - 1) / 2) * 0.27
            jitter = np.linspace(-0.07, 0.07, len(calls)) if len(calls) > 1 else np.zeros(len(calls))
            ax.plot(i + offset + jitter, calls, linestyle='none',
                    marker=('o', 's', '^', 'D')[j % 4], color=labstyle.COLORS[j % len(labstyle.COLORS)],
                    label=group if i == 0 else None, alpha=0.9)
    calls = [v for v in ntc['cq'] if v is not None]
    if calls:
        ax.plot(len(samples) + np.linspace(-0.07, 0.07, len(calls)), calls,
                linestyle='none', marker='x', color=labstyle.GREY)
    ax.set_xticks(range(len(samples) + 1), [*samples, 'Water NTC'])
    ax.set_ylabel('Cq (cycles)')
    ax.set_axisbelow(True)
    ax.grid(axis='y', color=labstyle.RULE, linewidth=0.5)
    ax.legend(loc='upper left', ncols=len(groups))
    labstyle.save(fig, str(outdir / 'cq_replicates'),
                  caption='Each point is one CFX Maestro Cq call for a technical well. '
                          'Colors and marker shapes identify preparations. Water NTCs are shown as crosses '
                          'when the instrument reported a Cq. Uncalled wells are omitted.')


def _evaluate_melt_block(peaks_per_well, product_tm=None, tol=1.5, sample_ref_tm=None):
    """Evaluate single_melt_peak: flag multi-peak dimers, off-target product_tm, >1.5 C replicate spread, or <75 C dimer."""
    if not peaks_per_well:
        return 'missing_evidence'
    counts = [len(p) for p in peaks_per_well]
    if any(n > 1 for n in counts):
        return 'flagged'
    present_tms = [p[0] for p in peaks_per_well if len(p) == 1]
    if present_tms:
        if product_tm is not None and any(abs(t - product_tm) > tol for t in present_tms):
            return 'flagged'
        if product_tm is None:
            if len(present_tms) >= 2 and (max(present_tms) - min(present_tms)) > tol:
                return 'flagged'
            if min(present_tms) < 75.0:
                return 'flagged'
            if sample_ref_tm is not None and any(abs(t - sample_ref_tm) > max(tol, 2.0) for t in present_tms):
                return 'flagged'
    return 'pass' if all(n == 1 for n in counts) else 'missing_evidence'


def record(rec, samples, ntc, unexpected, has_ntc=True, product_tm=None, melt_tol=1.5):
    """Controls, QC checks and metrics for summary.json and run.osi.json."""
    rec.control('no_template_control', bool(has_ntc))
    rec.control('standard_curve', False)
    for sample, blocks in samples.items():
        sample_single_tms = [
            p[0]
            for b in blocks.values()
            for p in b['melt_peaks']
            if len(p) == 1 and p[0] >= 75.0
        ]
        sample_ref_tm = float(statistics.median(sample_single_tms)) if sample_single_tms else None
        for group, b in blocks.items():
            name = f'{sample} | {group}'
            silent = len(b['wells']) - b['n_called']
            rec.check('all_wells_called', 'flagged' if silent else 'pass', sample=name)
            rec.check('replicate_sd', 'missing_evidence' if b['sd'] is None else 'pass' if b['sd'] <= 0.2 else 'flagged',
                      sample=name, detail='at most 0.2 cycles')
            melt_state = _evaluate_melt_block(
                b['melt_peaks'],
                product_tm=product_tm,
                tol=melt_tol,
                sample_ref_tm=sample_ref_tm,
            )
            rec.check('single_melt_peak', melt_state, sample=name)
            # a well without a Cq is later than every called well, so the mean of the called wells is a lower limit
            rec.metric('mean_cq', b['mean'], '{cycles}', sample=name, bound='>=' if silent else '', denominator=len(b['wells']),
                       missing=() if b['n_called'] else ['a called Cq'])
    if not has_ntc:
        rec.check('ntc_without_cq', 'missing_evidence', detail='no NTC wells configured')
    else:
        rec.check('ntc_without_cq', 'flagged' if ntc['n_called'] else 'pass')
    rec.check('unassigned_wells_silent', 'flagged' if unexpected else 'pass')


def run(config, plots=True):
    cfg_abs = os.path.abspath(os.fspath(config))
    cfg = _validate_config(osi_run.load_strict_yaml(cfg_abs))
    product_tm, melt_tol = _extract_melt_criteria(cfg)
    base_dir = Path(os.path.dirname(cfg_abs))
    export_dir = base_dir / cfg.get('export_dir', '.')
    outdir = base_dir / cfg.get('outdir', 'cq_qc_out')
    cq, cq_path = read_cq(cfg, str(export_dir))
    peaks = melt_peaks(str(export_dir))
    groups = list(cfg['groups'])
    wells = [w for block in cfg['samples'].values() for group in groups for w in expand(block[group])]
    ntc_wells = _validate_well_list(cfg.get('ntc'), 'config.ntc', allow_empty=True)
    assigned = wells + ntc_wells
    if len(assigned) != len(set(assigned)):
        raise SkillError('INVALID_ARGUMENT', 'Duplicate wells in plate map')
    missing = set(assigned) - cq.keys()
    if missing:
        raise SkillError('INVALID_ARGUMENT', f'Assigned wells missing from Cq export: {sorted(missing)}')
    samples = {name: {group: summarize(cq, peaks, expand(block[group])) for group in groups}
               for name, block in cfg['samples'].items()}
    ntc = summarize(cq, peaks, ntc_wells)
    amplification = read_amp(str(export_dir))
    result = dict(cq_file=Path(cq_path).name, samples=samples, ntc=ntc,
                  unexpected_calls={w: v for w, v in cq.items() if w not in assigned and math.isfinite(v)},
                  wells_with_called_melt_peaks=sum(bool(peaks.get(w)) for w in assigned),
                  amplification_cycles=len(amplification[0]) if amplification is not None else None)
    rec = osi_run.Run('library_cq_qc', outdir, cfg)
    outdir.mkdir(parents=True, exist_ok=True)
    rec.input(cfg_abs)
    rec.input(cq_path)
    for pat in ('*Melt Curve Peak Results.csv', '*Melt Curve Plate View Results*.csv'):
        mp = find(str(export_dir), pat)
        if mp:
            rec.input(mp)
    record(rec, samples, ntc, result['unexpected_calls'], has_ntc=bool(ntc_wells), product_tm=product_tm, melt_tol=melt_tol)
    if plots:
        plot_cq(samples, ntc, groups, outdir)
    rec.write(result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('config')
    parser.add_argument('--no-plots', action='store_true')
    args = parser.parse_args()
    print(json.dumps(run(args.config, plots=not args.no_plots), indent=2))
