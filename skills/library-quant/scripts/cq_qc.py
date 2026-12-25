#!/usr/bin/env python3
"""Summarize CFX Cq and technical replicates without a standard curve."""

import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path

import numpy as np
import yaml

from library_quant import expand, find, norm_well, read_amp, read_cq, read_melt

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / '_shared'))
import labstyle
import osi_run
from osi_run import SkillError


def melt_peaks(export_dir):
    peaks = read_melt(export_dir)
    if peaks:
        return peaks
    plate_view = find(export_dir, '*Melt Curve Plate View Results*.csv')
    if not plate_view:
        return peaks
    with open(plate_view, newline='', encoding='utf-8-sig') as stream:
        reader = csv.reader(stream)
        columns = next(reader)[2:]
        for row, label, *values in reader:
            if not label.startswith('Peak '):
                continue
            for column, value in zip(columns, values):
                try:
                    tm = float(value)
                except ValueError:
                    continue
                if math.isfinite(tm):
                    peaks.setdefault(norm_well(row + column), []).append(tm)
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


def record(rec, samples, ntc, unexpected):
    """Controls, QC checks and metrics for summary.json and run.osi.json."""
    rec.control('no_template_control', True)
    rec.control('standard_curve', False)
    for sample, blocks in samples.items():
        for group, b in blocks.items():
            name = f'{sample} | {group}'
            silent = len(b['wells']) - b['n_called']
            rec.check('all_wells_called', 'flagged' if silent else 'pass', sample=name)
            rec.check('replicate_sd', 'missing_evidence' if b['sd'] is None else 'pass' if b['sd'] <= 0.2 else 'flagged',
                      sample=name, detail='at most 0.2 cycles')
            peaks = [len(p) for p in b['melt_peaks']]
            rec.check('single_melt_peak', 'flagged' if any(n > 1 for n in peaks) else 'pass' if all(peaks) else 'missing_evidence',
                      sample=name)
            # a well without a Cq is later than every called well, so the mean of the called wells is a lower limit
            rec.metric('mean_cq', b['mean'], '{cycles}', sample=name, bound='>=' if silent else '', denominator=len(b['wells']),
                       missing=() if b['n_called'] else ['a called Cq'])
    rec.check('ntc_without_cq', 'flagged' if ntc['n_called'] else 'pass')
    rec.check('unassigned_wells_silent', 'flagged' if unexpected else 'pass')


def run(config, plots=True):
    config = Path(config).resolve()
    cfg = yaml.safe_load(config.read_text())
    export_dir = config.parent / cfg.get('export_dir', '.')
    outdir = config.parent / cfg.get('outdir', 'cq_qc_out')
    cq, cq_path = read_cq(cfg, export_dir)
    peaks = melt_peaks(export_dir)
    groups = list(cfg['groups'])
    wells = [w for block in cfg['samples'].values() for group in groups for w in expand(block[group])]
    ntc_wells = expand(cfg['ntc'])
    assigned = wells + ntc_wells
    if len(assigned) != len(set(assigned)):
        raise SkillError('INVALID_ARGUMENT', 'Duplicate wells in plate map')
    missing = set(assigned) - cq.keys()
    if missing:
        raise SkillError('INVALID_ARGUMENT', f'Assigned wells missing from Cq export: {sorted(missing)}')
    samples = {name: {group: summarize(cq, peaks, expand(block[group])) for group in groups}
               for name, block in cfg['samples'].items()}
    ntc = summarize(cq, peaks, ntc_wells)
    amplification = read_amp(export_dir)
    result = dict(cq_file=Path(cq_path).name, samples=samples, ntc=ntc,
                  unexpected_calls={w: v for w, v in cq.items() if w not in assigned and math.isfinite(v)},
                  wells_with_called_melt_peaks=sum(bool(peaks.get(w)) for w in assigned),
                  amplification_cycles=len(amplification[0]) if amplification is not None else None)
    rec = osi_run.Run('library_cq_qc', outdir, cfg)
    outdir.mkdir(parents=True, exist_ok=True)
    rec.input(cq_path)
    record(rec, samples, ntc, result['unexpected_calls'])
    if plots:
        plot_cq(samples, ntc, groups, outdir)
    rec.write(result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('--no-plots', action='store_true')
    args = parser.parse_args()
    print(json.dumps(run(args.config, plots=not args.no_plots), indent=2))
