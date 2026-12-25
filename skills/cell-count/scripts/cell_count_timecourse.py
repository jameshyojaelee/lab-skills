#!/usr/bin/env python3
"""Rebuild a longitudinal Countess plot from a private JSON config.

Config: input_globs (relative to config), arm_regex (one named group 'arm'),
arm_labels (token -> label), channel, start_time (ISO timestamp), title,
repeat_count_ids (optional), outdir (relative to config).
Each export remains a separate observation; no pooling of repeat reads.
"""
import argparse
import csv
from datetime import datetime
import glob
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import sys

import numpy as np

import cell_count
sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
import labstyle
import osi_run
from osi_run import SkillError

ALLOWED_TC_KEYS = frozenset({
    'input_globs', 'arm_regex', 'arm_labels', 'channel', 'start_time',
    'start_label', 'title', 'repeat_count_ids', 'caption_notes', 'outdir',
    'study', 'design',
})


def _parse_iso_timestamp(ts_str, where):
    s = str(ts_str or '').strip()
    if not s:
        raise SkillError('INVALID_ARGUMENT', f'{where}: missing ISO timestamp')
    if s.endswith(('Z', 'z')):
        s = s[:-1] + '+00:00'
    s = re.sub(r'(\.\d{6})\d+', r'\1', s)
    try:
        return datetime.fromisoformat(s)
    except ValueError as exc:
        raise SkillError('INVALID_ARGUMENT', f'{where}: invalid ISO timestamp {ts_str!r} ({exc})') from None


def _load_and_validate_config(config_path):
    cfg_abs = os.path.abspath(os.fspath(config_path))
    fh, _ = osi_run.open_regular_nofollow(cfg_abs)
    with fh:
        raw = fh.read()
    try:
        cfg = osi_run.strict_json_loads(raw)
    except Exception as exc:
        raise SkillError('INVALID_ARGUMENT', f'malformed timecourse JSON config: {str(exc).splitlines()[0][:200]}') from None
    osi_run.require_mapping_keys(
        cfg,
        'config',
        ALLOWED_TC_KEYS,
        required=('input_globs', 'arm_regex', 'arm_labels', 'channel', 'start_time'),
    )
    if not isinstance(cfg['input_globs'], list) or not cfg['input_globs'] or not all(
        isinstance(g, str) and g.strip() for g in cfg['input_globs']
    ):
        raise SkillError('INVALID_ARGUMENT', 'config.input_globs must be a non-empty list of glob strings')
    for g in cfg['input_globs']:
        if os.path.isabs(g) or '\\' in g or '..' in g.split('/'):
            raise SkillError('INVALID_ARGUMENT', f'config.input_globs pattern must be relative without "..": {g!r}')
    if 'outdir' in cfg and cfg['outdir'] is not None:
        od = cfg['outdir']
        if not isinstance(od, str) or not od.strip() or os.path.isabs(od) or '\\' in od or '..' in od.split('/'):
            raise SkillError('INVALID_ARGUMENT', 'config.outdir must be a safe relative path without ".."')
    if not isinstance(cfg['arm_regex'], str) or not cfg['arm_regex'].strip():
        raise SkillError('INVALID_ARGUMENT', 'config.arm_regex must be a non-empty regex string')
    try:
        rx = re.compile(cfg['arm_regex'])
    except re.error as exc:
        raise SkillError('INVALID_ARGUMENT', f'invalid arm_regex: {exc}') from None
    if 'arm' not in rx.groupindex:
        raise SkillError('INVALID_ARGUMENT', "config.arm_regex must define named group (?P<arm>...)")
    if not isinstance(cfg['arm_labels'], dict) or not cfg['arm_labels'] or not all(
        isinstance(k, str) and k and isinstance(v, str) and v for k, v in cfg['arm_labels'].items()
    ):
        raise SkillError('INVALID_ARGUMENT', 'config.arm_labels must be a non-empty string->string mapping')
    if not isinstance(cfg['channel'], str) or not cfg['channel'].strip():
        raise SkillError('INVALID_ARGUMENT', 'config.channel must be a non-empty string')
    if not isinstance(cfg['start_time'], str) or not cfg['start_time'].strip():
        raise SkillError('INVALID_ARGUMENT', 'config.start_time must be an ISO timestamp string')
    start_dt = _parse_iso_timestamp(cfg['start_time'], 'config.start_time')
    return cfg_abs, cfg, rx, start_dt


def run(config_path, plots=True):
    cfg_abs, cfg, rx, start = _load_and_validate_config(config_path)
    base = Path(os.path.dirname(cfg_abs))
    real_base = os.path.realpath(str(base))
    out = base / cfg.get('outdir', 'output')
    # Validate output directory symlink ancestors BEFORE creating out or running nested cell_count
    rec = osi_run.Run('cell_count_timecourse', str(out), cfg)
    paths = sorted({
        p
        for pattern in cfg['input_globs']
        for p in glob.glob(os.path.join(glob.escape(str(base)), pattern))
    })
    if not paths:
        raise SkillError('NOT_FOUND', 'no Countess directories matched input_globs')
    for p in paths:
        osi_run.check_no_symlink_ancestors(p)
        rp = os.path.realpath(p)
        if rp != real_base and not rp.startswith(real_base + os.sep):
            raise SkillError('INVALID_ARGUMENT', 'matched input path escapes timecourse config root')
    recs, _, warnings = cell_count.run(paths, outdir=str(out / 'per_read'), plots=False)
    rows = []
    ids = set()
    csv_cache = {}
    for r in recs:
        if r['count_id'] in ids:
            raise ValueError('Duplicate Count ID: ' + str(r['count_id']))
        ids.add(r['count_id'])
        match = rx.search(r['sample'])
        if not match or match.group('arm') not in cfg['arm_labels']:
            raise SkillError('INVALID_ARGUMENT', f"Unmapped sample {r['sample']!r} for arm_regex/arm_labels")
        arm = cfg['arm_labels'][match.group('arm')]
        if r['file'] not in csv_cache:
            fh_r, _ = osi_run.open_regular_nofollow(r['file'])
            with fh_r:
                rb = fh_r.read()
            parsed_csv_rows = list(csv.DictReader(io.StringIO(osi_run.decode_text_bytes(rb), newline='')))
            csv_cache[r['file']] = (rb, parsed_csv_rows)
        raw_bytes, parsed_csv_rows = csv_cache[r['file']]
        r_idx = r.get('_row_index', 0)
        if 0 <= r_idx < len(parsed_csv_rows):
            raw = parsed_csv_rows[r_idx]
        else:
            raw = next((cr for cr in parsed_csv_rows if cr.get('Count ID') == r['count_id']), parsed_csv_rows[0])
        cube = next((i for i in (1, 2) if r.get(f'cube{i}_name') == cfg['channel']), None)
        if cube is None:
            raise SkillError('INVALID_ARGUMENT', 'Requested channel absent: ' + os.path.basename(r['file']))
        if not math.isfinite(r['total_counted']) or not math.isfinite(r[f'cube{cube}_counted']):
            raise SkillError('INVALID_ARGUMENT', 'Non-finite object counts in ' + os.path.basename(r['file']))
        n, k = int(r['total_counted']), int(r[f'cube{cube}_counted'])
        cloud_path = str(Path(r['file']).with_name(Path(r['file']).stem + '_Cloud.json'))
        fh_c, _ = osi_run.open_regular_nofollow(cloud_path)
        with fh_c:
            cloud = osi_run.strict_json_loads(fh_c.read())
        bf_entries = [c for c in cloud.get('CellTypeResults', []) if c.get('CellType') == 'Brightfield']
        if not bf_entries:
            raise SkillError('INVALID_ARGUMENT', 'Missing Brightfield CellTypeResults in ' + os.path.basename(cloud_path))
        cells = [c for c in bf_entries[0].get('Cells', []) if c.get('IsValid', True)]
        f_idx = None
        for ct_entry in cloud.get('CellTypeResults', []):
            if (ct_entry.get('Cube') or {}).get('Name') == cfg['channel']:
                raw_fi = ct_entry.get('FluorescentIndex')
                if isinstance(raw_fi, int) and not isinstance(raw_fi, bool) and raw_fi >= 0:
                    f_idx = raw_fi
                break
        if f_idx is None:
            f_idx = (cube - 1) if (cells and len(cells[0].get('IsFluorescent') or []) >= cube) else 0
        if cells and not all(
            isinstance(c.get('IsFluorescent'), list) and len(c['IsFluorescent']) > f_idx
            and isinstance(c.get('FluorescentBrightness'), list) and len(c['FluorescentBrightness']) > f_idx
            for c in cells
        ):
            raise SkillError('INVALID_ARGUMENT', f'FluorescentIndex {f_idx} out of range in ' + os.path.basename(cloud_path))
        flags = [bool(c['IsFluorescent'][f_idx]) for c in cells]
        if len(cells) != n or sum(flags) != k:
            raise SkillError('INVALID_ARGUMENT', 'CSV / JSON count mismatch: ' + os.path.basename(r['file']))
        free = [c for c in cells if c.get('ClumpIndex') is None]
        nf = len(free)
        kf = sum(bool(c['IsFluorescent'][f_idx]) for c in free)
        positive_brightness = [c['FluorescentBrightness'][f_idx] for c, f in zip(cells, flags) if f]
        lo, hi = (cell_count.wilson(k, n) if n > 0 else (None, None))
        flo, fhi = (cell_count.wilson(kf, nf) if nf > 0 else (None, None))
        timestamp = _parse_iso_timestamp(r['time'], f"CSV Date & Time ({os.path.basename(r['file'])})")
        if (start.tzinfo is None) != (timestamp.tzinfo is None):
            if timestamp.tzinfo is None and start.tzinfo is not None:
                timestamp = timestamp.replace(tzinfo=start.tzinfo)
            else:
                start_cmp = start.replace(tzinfo=timestamp.tzinfo)
                hours_delta = (timestamp - start_cmp).total_seconds() / 3600
        if (start.tzinfo is None) == (timestamp.tzinfo is None):
            hours_delta = (timestamp - start).total_seconds() / 3600
        row = dict(arm=arm, count_id=r['count_id'], timestamp=r['time'],
                   date=timestamp.date().isoformat(), hours_post_start=hours_delta,
                   read_role='repeat' if r['count_id'] in cfg.get('repeat_count_ids', []) else 'primary',
                   channel=cfg['channel'], positive=k, objects=n,
                   positive_pct=(100 * k / n) if n > 0 else None,
                   ci_low=lo, ci_high=hi, nonclumped_positive=kf, nonclumped_objects=nf,
                   nonclumped_pct=100 * kf / nf if nf else None, nonclumped_ci_low=flo, nonclumped_ci_high=fhi,
                   total_per_ml=r['total_per_ml'], viability_measured=r['viability_measured'],
                   aggregation_pct=r['aggregation_pct'],
                   excitation=raw.get(f'Cube {cube} light intensity'),
                   focus=raw.get('Focus value'),
                   lowest_positive_brightness=min(positive_brightness) if positive_brightness else None,
                   stain_corrected=r['stain_corrected'], predilution_corrected=r['predilution_corrected'],
                   source_csv=os.path.abspath(r['file']),
                   source_sha256=hashlib.sha256(raw_bytes).hexdigest())
        for i in (1, 2):
            row[f'cube{i}_name'] = r.get(f'cube{i}_name', '')
            row[f'cube{i}_counted'] = r.get(f'cube{i}_counted', '')
            row[f'cube{i}_excitation'] = raw.get(f'Cube {i} light intensity', '')
        rows.append(row)
    for arm in cfg['arm_labels'].values():
        settings = {str(r['excitation'] or '') for r in rows if r['arm'] == arm}
        if len(settings) > 1:
            warnings.append(f'{arm}: {cfg["channel"]} excitation differs across reads: {sorted(settings)}')
    out.mkdir(parents=True, exist_ok=True)
    if rows:
        csv_rows = [{**r, 'source_csv': os.path.basename(r['source_csv'])} for r in rows]
        osi_run.write_safe_csv(str(out / 'timecourse.csv'), csv_rows, fieldnames=list(rows[0]))
    rec.input(cfg_abs)
    rec.control('non_fluorescent_control', False)       # the export cannot show whether one was read
    for r in rows:
        name = f"{r['arm']} {r['count_id']}"
        rec.input(r['source_csv'])
        cloud_p = str(Path(r['source_csv']).with_name(Path(r['source_csv']).stem + '_Cloud.json'))
        if os.path.lexists(cloud_p):
            rec.input(cloud_p)
        rec.check('cells_counted', 'pass' if r['objects'] >= 100 else 'flagged', sample=name, detail='at least 100')
        rec.metric('positive_objects', r['positive_pct'], '%', sample=name, denominator=r['objects'],
                   missing=['counted objects'] if r['objects'] <= 0 else ())
    for arm in cfg['arm_labels'].values():
        same = len({r['excitation'] for r in rows if r['arm'] == arm}) <= 1
        rec.check('same_excitation', 'pass' if same else 'flagged', sample=arm)
    rec.table('timecourse.csv', 'xy')
    if plots and rows:
        plot(rows, cfg, out)
    rec.write(dict(config={k: v for k, v in cfg.items() if k not in ('input_globs', 'outdir')}, warnings=warnings,
        source_count=len(rows), method='Instrument calls recounted from Cloud.json; Wilson 95% intervals. '
        'Intervals describe counted-object sampling only; aggregation, gate uncertainty and biological '
        'variation are not included. Lowest positive brightness is descriptive, not a calibrated gate.'), 'provenance.json')
    return rows, warnings


def plot(rows, cfg, out):
    """One panel per arm: % positive over days, Wilson 95% CI. Rules: _shared/FIGURES.md."""
    arms = list(dict.fromkeys(r['arm'] for r in rows))
    kind = 'single' if len(arms) == 1 else 'double' if len(arms) == 2 else 'triple'
    fig, axes = labstyle.figure(kind, ncols=len(arms), sharey=True)
    axes = list(np.atleast_1d(axes))
    days = lambda r: r['hours_post_start'] / 24
    for k, (ax, arm) in enumerate(zip(axes, arms)):
        col = labstyle.COLORS[k % len(labstyle.COLORS)]
        rr = [r for r in rows if r['arm'] == arm]
        prim = sorted((r for r in rr if r['read_role'] == 'primary' and r['positive_pct'] is not None), key=days)
        rep = [r for r in rr if r['read_role'] == 'repeat' and r['positive_pct'] is not None]
        err = lambda g, f, lo, hi: [[max(0.0, r[f] - r[lo]) for r in g], [max(0.0, r[hi] - r[f]) for r in g]]
        if prim:
            ax.errorbar([days(r) for r in prim], [r['positive_pct'] for r in prim],
                        yerr=err(prim, 'positive_pct', 'ci_low', 'ci_high'), fmt='-o', color=col, ms=4,
                        label='All objects')
        nc = [r for r in prim if r['nonclumped_pct'] is not None]
        if nc:
            ax.errorbar([days(r) + 0.08 for r in nc], [r['nonclumped_pct'] for r in nc],
                        yerr=err(nc, 'nonclumped_pct', 'nonclumped_ci_low', 'nonclumped_ci_high'), fmt='o',
                        mfc='white', color=col, ms=4, label='Non-clumped')
        if rep:
            ax.errorbar([days(r) + 0.16 for r in rep], [r['positive_pct'] for r in rep],
                        yerr=err(rep, 'positive_pct', 'ci_low', 'ci_high'), fmt='D', mfc='white',
                        color=labstyle.GREY, ms=3.5, label='Repeat read')
        ax.set_title(arm)
        ax.set_ylim(0, 100)
        d = [days(r) for r in rr]
        lo, hi = int(np.floor(min(d))), int(np.ceil(max(d)))
        ax.set_xlim(lo - 0.5, hi + 0.5)
        ax.set_xticks(range(lo, hi + 1))
        if k == 0:
            ax.set_ylabel(f"{cfg['channel']}+ objects (%)")
    fig.supxlabel(f"Days after {cfg.get('start_label', 'transduction')}", fontsize=7)
    handles = {}
    for ax in axes:
        for h, l in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(l, h)
    if handles:
        axes[0].legend(handles.values(), handles.keys(), loc='upper left')
    caption = (f"{cfg['channel']}-positive objects / counted objects, per Countess read; error bars are Wilson 95% "
               "intervals on counted objects (sampling only; clumping and gate uncertainty excluded). Filled: all "
               "objects, joined across days; open circles: non-clumped objects; open diamonds: repeat reads, not "
               "pooled. Points offset slightly in x for visibility. " + cfg.get('caption_notes', '')).strip()
    labstyle.save(fig, str(out / 'timecourse'), caption=caption)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('config')
    args = parser.parse_args()
    data, warnings = run(args.config)
    for r in data:
        pct_str = f"{r['positive_pct']:.2f}%" if r['positive_pct'] is not None else 'refused'
        print(f'{r["arm"]} {r["date"]} #{r["count_id"]}: {r["positive"]}/{r["objects"]} = {pct_str}')
    for warning in warnings:
        print('QC:', warning)
