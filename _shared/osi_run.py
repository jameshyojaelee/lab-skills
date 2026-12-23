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
import hashlib
import json
import math
import mimetypes
import os
import re
import secrets
import time
import uuid

import numpy as np

import labstyle

APP = 'lab-skills'
CHECK_STATES = ('pass', 'flagged', 'missing_evidence', 'import_error', 'not_evaluated')
CLAIMS = ('verified', 'inferred', 'estimate')
BOUND_OPS = ('>=', '<=', '>', '<')
STUDY_STATES = ('EXPLORATORY', 'LOCKED', 'UNBLINDED')
ID_RE = re.compile(r'[A-Za-z][A-Za-z0-9_-]{0,63}')
ROLES = ('test', 'control_baseline', 'control_treatment', 'fmo', 'unstained', 'qc_anchor', 'excluded')


class SkillError(SystemExit):
    """Stop with one line of JSON on stderr ({code, executed, message}) and exit status 1."""

    def __init__(self, error_code, message, executed=False):
        self.error_code, self.message = error_code, message
        super().__init__(json.dumps(dict(code=error_code, executed=executed, message=message), ensure_ascii=False))


# ------------------------------------------------------------------ values
def number(value, where, positive=True):
    """Strict number from a config. PyYAML reads 1e6 (no dot, no exponent sign) as the string '1e6'."""
    try:
        if isinstance(value, bool):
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


def dump(obj, path):
    with open(path, 'w') as fh:
        fh.write(json.dumps(clean(obj), indent=1, ensure_ascii=False, allow_nan=False) + '\n')


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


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


# ------------------------------------------------------------------ study design
def check_design(d):
    """Validate a design.v1 block; returns counts of independent units and samples."""
    bad = lambda msg, code='INVALID_ARGUMENT': SkillError(code, 'design: ' + msg)
    if not isinstance(d, dict) or not ID_RE.fullmatch(str(d.get('experimentalUnit', ''))):
        raise bad('experimentalUnit is required (e.g. mouse, donor, plate)')
    if d.get('unitVsCondition') not in ('nested', 'crossed'):
        raise bad('unitVsCondition must be nested or crossed')
    if d.get('source') not in ('user_confirmed', 'inferred_from_filename'):
        raise bad('source must be user_confirmed or inferred_from_filename')
    if not d.get('samples'):
        raise bad('samples is empty')
    conditions = {}
    for s in d['samples']:
        for key in ('sampleId', 'unitId'):
            if not ID_RE.fullmatch(str(s.get(key, ''))):
                raise bad(f'every sample needs a {key} that starts with a letter (letters, digits, _ and -)')
        if not s.get('condition') or s.get('role') not in ROLES:
            raise bad(f'every sample needs a condition and a role ({", ".join(ROLES)})')
        if s['role'] != 'excluded':
            conditions.setdefault(s['unitId'], set()).add(str(s['condition']))
    if d['unitVsCondition'] == 'nested' and any(len(c) > 1 for c in conditions.values()):
        raise bad('a unit appears under more than one condition; use crossed or fix unitId', 'DESIGN_CROSSED_CONFLICT')
    return dict(experimentalUnit=d['experimentalUnit'], unitVsCondition=d['unitVsCondition'], source=d['source'],
                nUnits=len(conditions), nSamples=sum(s['role'] != 'excluded' for s in d['samples']))


def study_state(cfg):
    """EXPLORATORY unless the config names the plan that was fixed before the data were seen."""
    st = cfg.get('study') or {}
    state = st.get('state', 'EXPLORATORY')
    if state not in STUDY_STATES:
        raise SkillError('INVALID_ARGUMENT', f'study.state must be one of {", ".join(STUDY_STATES)}')
    if state != 'EXPLORATORY' and not re.fullmatch(r'[0-9a-f]{64}', str(st.get('plan_sha256', ''))):
        raise SkillError('INVALID_ARGUMENT', f'study.state {state} needs study.plan_sha256, the SHA-256 of the written plan')
    return state


# ------------------------------------------------------------------ run record
class Run:
    def __init__(self, tool, outdir, cfg=None):
        cfg = cfg or {}
        self.tool, self.outdir = tool, os.path.abspath(outdir)
        self.state = study_state(cfg)
        self.design = check_design(cfg['design']) if cfg.get('design') else None
        self.calibration = dict(status='refused', umPerPx=None, source='missing', missingReason='no image scale in this analysis')
        self.controls = dict(present=[], missing=[])
        self.checks, self.metrics, self.tables, self.inputs, self.handles = [], [], [], [], {}
        try:        # reruns into the same folder are counted; the vault ledger is the full record
            with open(os.path.join(self.outdir, 'run.osi.json')) as fh:
                self.attempt = int(json.load(fh)['attemptIndex']) + 1
        except (OSError, ValueError, KeyError, TypeError):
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
        value = clean(value)
        missing = list(missing)
        if value is None or missing or bound == '~':
            status, value = 'refused', None
            missing = missing or (['a limit in one direction'] if bound == '~' else ['a finite value'])
        else:
            status = 'bound' if bound else 'measured'
            assert not bound or bound in BOUND_OPS, bound
        self.metrics.append(dict(metric=name, sample=sample, value=value, unit=unit, status=status,
                                 bound=bound if status == 'bound' else None, claimType=claim,
                                 denominator=clean(denominator), missing=missing))

    def table(self, file, archetype=None):
        self.tables.append(dict(file=file, sigcurveArchetype=archetype))

    def qc(self):
        states = {c['status'] for c in self.checks}
        findings = [f"{c['id']}:{c['status']}" + (f"[{self.handle(c['sample'])}]" if c['sample'] else '')
                    for c in self.checks if c['status'] != 'pass']
        findings += [f'control_missing:{c}' for c in self.controls['missing']]
        return dict(auto='flagged' if states - {'pass'} else 'pass',
                    findings=list(dict.fromkeys(findings)))

    def _artifacts(self, files):
        """Only files inside the vault have a vault:// address; elsewhere the list stays empty."""
        root = os.environ.get('OSI_VAULT_ROOT')
        if not root:
            return []
        rel = os.path.relpath(os.path.realpath(self.outdir), os.path.realpath(root))
        if rel.split(os.sep)[0] in ('.', '..'):
            return []
        return [dict(artifactId=uuid7(), vaultUri='vault://' + '/'.join(rel.split(os.sep) + [f['file']]),
                     mediaType=f['mediaType'], sha256=f['sha256'], scope='file-bytes') for f in files]

    def envelope(self, files=()):
        rows = []
        for m in self.metrics:
            row = dict(metric=m['metric'] + (f"[{self.handle(m['sample'])}]" if m['sample'] else ''),
                       value=m['value'], unit=m['unit'], status=m['status'])
            row.update({k: v for k, v in (('boundOp', m['bound']), ('denominator', m['denominator']),
                                          ('missing', m['missing'])) if v})
            rows.append(row)
        qc = self.qc()
        meta = dict(nMeasurements=len(rows))
        if self.design:
            meta.update(nUnits=self.design['nUnits'], nDesignSamples=self.design['nSamples'])
        return dict(schemaVersion='envelope.v1', runId=uuid7(), app=APP, tool=self.tool, studyState=self.state,
                    attemptIndex=self.attempt, attemptCount=self.attempt, calibration=self.calibration,
                    styleContract=dict(paletteId='okabe-ito', paletteColors=labstyle.OKABE_ITO, fontFloorPt=labstyle.MIN_FONT),
                    measurements=rows, data=dict(metadata=meta),
                    untrusted=[dict(ref=h, field='sampleName', chars=len(n), flags=[], text=None) for n, h in self.handles.items()],
                    artifacts=self._artifacts(files), qc=qc)

    def write(self, summary, file='summary.json'):
        figures = labstyle.saved(self.outdir)
        names = [t['file'] for t in self.tables] + [f[k] for f in figures for k in ('pdf', 'png') if f[k]]
        files = [dict(file=n, sha256=sha256(os.path.join(self.outdir, n)),
                      mediaType=mimetypes.guess_type(n)[0] or 'application/octet-stream')
                 for n in names if os.path.exists(os.path.join(self.outdir, n))]
        env = self.envelope(files)
        dump({**summary, 'studyState': self.state, 'design': self.design, 'calibration': self.calibration,
              'controls': self.controls, 'qc': env['qc'], 'qcChecks': self.checks, 'metrics': self.metrics,
              'figures': figures, 'tables': self.tables, 'artifacts': files, 'inputs': self.inputs,
              'sampleHandles': {h: n for n, h in self.handles.items()}}, os.path.join(self.outdir, file))
        dump(env, os.path.join(self.outdir, 'run.osi.json'))
        return env
