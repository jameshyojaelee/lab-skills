"""Contract tests: run records (envelope.v1), palette, attribution, melt evidence, input errors."""
import csv, glob, json, os, shutil, sys

import numpy as np
import pandas as pd
import pytest
import yaml

os.environ['LABSTYLE_STRICT'] = '1'
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from lab_skills import (cell_count, cq_qc, gel_quant, labstyle, library_quant, osi_run, qpcr_quant,
                        tapestation_qc)
import synthetic_cfx, synthetic_countess, synthetic_gel, synthetic_qpcr, synthetic_tapestation
from osi_check import load

GEL = os.path.join(ROOT, 'skills', 'gel-quant', 'examples', 'synthetic')
QPCR = os.path.join(ROOT, 'skills', 'qpcr-quant', 'examples', 'single-bead-bulk', 'config.yaml')
LIBRARY = os.path.join(ROOT, 'skills', 'library-quant', 'examples', 'synthetic', 'config.yaml')


def metric(summary, name, sample=None):
    hits = [m for m in summary['metrics'] if m['metric'] == name and (sample is None or m['sample'] == sample)]
    assert len(hits) == 1, (name, sample, hits)
    return hits[0]


def checks(summary, name):
    return {c['sample']: c['status'] for c in summary['qcChecks'] if c['id'] == name}


def error(code, fn, *a, **k):
    with pytest.raises(osi_run.SkillError) as e:
        fn(*a, **k)
    body = json.loads(str(e.value))
    assert body['code'] == e.value.error_code == code and body['executed'] is False
    return body['message']


# ------------------------------------------------------------------ palette and type
def test_palette_passes_fig004():
    assert len(labstyle.COLORS) == 6 and set(labstyle.COLORS) < set(labstyle.OKABE_ITO)
    assert labstyle.cvd_conflicts(labstyle.COLORS + [labstyle.GREY]) == []
    assert labstyle.cvd_conflicts(labstyle.STAGES) == []
    # the check has teeth: the former palette fails, and so does orange next to yellow
    assert labstyle.cvd_conflicts(['#2a78d6', '#eb6834', '#1b9e77', '#7b5ea7', '#6b6b6b'])
    assert labstyle.cvd_conflicts(labstyle.OKABE_ITO) == [('#e69f00', '#f0e442', 11.6)]


def test_ciede2000_reference_pairs():       # Sharma, Wu and Dalal 2005, as in FigSmith's own test
    for a, b, want in [((50, 2.6772, -79.7751), (50, 0, -82.7485), 2.0425), ((50, 2.5, 0), (73, 25, -18), 27.1492),
                       ((60.2574, -34.0099, 36.2677), (60.4626, -34.1751, 39.4387), 1.2644)]:
        assert abs(labstyle.ciede2000(a, b) - want) < 1e-4 and abs(labstyle.ciede2000(b, a) - want) < 1e-4


def test_figure_gate_rejects_small_type_and_confusable_legend(tmp_path):
    fig, ax = labstyle.figure()
    ax.set_xlabel('too small', fontsize=6.5)
    with pytest.raises(ValueError, match='font 6.5 pt < 7.0 pt'):
        labstyle.save(fig, str(tmp_path / 'a'))
    fig, ax = labstyle.figure()
    ax.bar([0], [1], color='#2a78d6', label='A'); ax.bar([1], [1], color='#7b5ea7', label='B')
    ax.set_ylim(0, 3); ax.legend(loc='upper left')
    with pytest.raises(ValueError, match='look alike'):
        labstyle.save(fig, str(tmp_path / 'b'))
    assert not list(tmp_path.iterdir())


# ------------------------------------------------------------------ run record
def test_metric_status_rules(tmp_path):
    r = osi_run.Run('t', tmp_path)
    r.metric('plain', np.float64(2), '%')
    r.metric('limit', 3.0, '%', bound='>=')
    r.metric('nan', float('nan'), '%')
    r.metric('both_ways', 4.0, '%', bound='~')
    r.metric('needs', 5.0, '%', missing=['a stain'])
    os.makedirs(tmp_path, exist_ok=True)
    e = r.write({'raw': float('inf')})
    s, _ = load(tmp_path)
    assert [m['status'] for m in s['metrics']] == ['measured', 'bound', 'refused', 'refused', 'refused']
    assert e['measurements'][1]['boundOp'] == '>=' and s['raw'] is None
    assert e['calibration'] == dict(status='refused', umPerPx=None, source='missing', missingReason='no image scale in this analysis')
    assert e['styleContract'] == dict(paletteId='okabe-ito', paletteColors=labstyle.OKABE_ITO, fontFloorPt=7.0)
    assert e['studyState'] == 'EXPLORATORY' and e['attemptIndex'] == 1
    r2 = osi_run.Run('t', tmp_path)
    assert r2.write({})['attemptIndex'] == 2


def test_only_pass_counts_as_pass(tmp_path):
    for state in osi_run.CHECK_STATES:
        r = osi_run.Run('t', tmp_path)
        r.check('a', 'pass'); r.check('b', state)
        assert r.qc()['auto'] == ('pass' if state == 'pass' else 'flagged')


def test_mean_bound():
    assert osi_run.mean_bound([1, 3], ['', '']) == (2, '')
    assert osi_run.mean_bound([1, 3], ['', '>=']) == (2, '>=')
    assert osi_run.mean_bound([1, 3], ['<=', '>='])[1] == '~'


def test_artifacts_only_inside_the_vault(tmp_path, monkeypatch):
    out = tmp_path / 'vault' / 'project' / 'Stats' / 'run'
    out.mkdir(parents=True)
    (out / 'a.csv').write_text('x\n1\n')

    def artifacts():
        r = osi_run.Run('t', out); r.table('a.csv'); r.write({}); return load(out)[1]['artifacts']
    monkeypatch.delenv('OSI_VAULT_ROOT', raising=False)
    assert artifacts() == []
    monkeypatch.setenv('OSI_VAULT_ROOT', str(tmp_path / 'elsewhere'))
    assert artifacts() == []
    monkeypatch.setenv('OSI_VAULT_ROOT', str(tmp_path / 'vault'))
    assert [a['vaultUri'] for a in artifacts()] == ['vault://project/Stats/run/a.csv']


def test_locked_needs_a_plan_and_design_is_checked(tmp_path):
    error('INVALID_ARGUMENT', osi_run.Run, 't', tmp_path, dict(study=dict(state='LOCKED')))
    assert osi_run.Run('t', tmp_path, dict(study=dict(state='LOCKED', plan_sha256='0' * 64))).state == 'LOCKED'
    sample = lambda s, u, c: dict(sampleId=s, unitId=u, condition=c, role='test')
    d = dict(experimentalUnit='mouse', unitVsCondition='nested', source='user_confirmed',
             samples=[sample('s1', 'm1', 'ctrl'), sample('s2', 'm1', 'ctrl'), sample('s3', 'm2', 'drug')])
    got = osi_run.check_design(d)
    assert (got['nUnits'], got['nSamples']) == (2, 3)       # two wells of one mouse are one unit
    d['samples'][1]['condition'] = 'drug'
    error('DESIGN_CROSSED_CONFLICT', osi_run.check_design, d)
    assert osi_run.check_design({**d, 'unitVsCondition': 'crossed'})['nUnits'] == 2


# ------------------------------------------------------------------ gel
def scn(path, px=(560, 420), mm='width="56" height="42" known="true"'):
    img = synthetic_gel.render().astype('<u2')
    path.write_bytes(b'Content-Type: image\nContent-Length: %d\nContent-Description: ImageData\r\n\r\n' % img.nbytes + img.tobytes()
                     + b'<size_pix width="%d" height="%d"/><size_mm %s/><scanner max_value="4095"/>' % (*px, mm.encode()))
    return str(path)


def test_gel_record(tmp_path):
    g, _ = gel_quant.run(os.path.join(GEL, 'config.yaml'), outdir=str(tmp_path))
    s, e = load(tmp_path)
    assert s['image'] == 'synthetic_gel.tif' and s['uncalibrated'] is True and s['um_per_px'] is None
    assert e['calibration']['status'] == 'refused' and s['gel_annotated_scale']['umPerExportedPx'] is None
    assert metric(s, 'step1', 'A-final')['status'] == 'measured'        # a percentage needs no image scale
    assert {f['pdf'] for f in s['figures']} == {'gel_annotated.pdf', 'metrics.pdf', 'amounts.pdf'}
    assert all(f['styleAudit'] == dict(status='pass', issues=[]) and f['captionFile'] for f in s['figures'])
    assert s['controls'] == dict(present=['size_marker', 'amount_standard'], missing=['no_enzyme_control'])
    text = (tmp_path / 'run.osi.json').read_text()
    assert ROOT not in text and not any(L['name'] in text for L in g.lanes)
    assert ROOT not in (tmp_path / 'summary.json').read_text()


def test_gel_clipped_bands_are_bounds(tmp_path):
    cfg = yaml.safe_load(open(os.path.join(GEL, 'config.yaml')))
    cfg['saturation'] = 1500            # clips the strongest bands of the sample lanes
    (tmp_path / 'c.yaml').write_text(yaml.safe_dump(cfg))
    g, _ = gel_quant.run(str(tmp_path / 'c.yaml'), image=os.path.join(GEL, 'synthetic_gel.tif'), outdir=str(tmp_path), plots=False)
    s, _ = load(tmp_path)
    seen = set()
    for r in g.metric_rows:
        m = metric(s, r['metric'], r['lane']); seen.add(r['bound'])
        assert (m['status'], m['bound']) == {'': ('measured', None), '>=': ('bound', '>='), '<=': ('bound', '<='), '~': ('refused', None)}[r['bound']]
    assert '>=' in seen


def test_gel_scale(tmp_path):
    f = scn(tmp_path / 'g.scn')
    assert gel_quant.image_scale(f) == dict(status='measured', umPerPx=100.0, source='adapter_converted')
    assert gel_quant.image_scale(f, 100.2)['source'] == 'user_confirmed'
    error('CALIBRATION_REFUSED', gel_quant.image_scale, f, 50)
    for bad in (0, -1, 'wide', True, float('nan')):
        error('INVALID_ARGUMENT', gel_quant.image_scale, f, bad)
    for unknown in ('width="56" height="42" known="false"', 'width="56" height="80" known="true"'):
        assert gel_quant.image_scale(scn(tmp_path / 'u.scn', mm=unknown))['status'] == 'refused'
    # a print-resolution tag in a TIFF is not a physical scale
    from PIL import Image
    Image.fromarray(synthetic_gel.render()).save(tmp_path / 'dpi.tif', dpi=(300, 300))
    assert gel_quant.image_scale(str(tmp_path / 'dpi.tif'))['umPerPx'] is None
    _, s = gel_quant.run(os.path.join(GEL, 'config.yaml'), image=f, outdir=str(tmp_path / 'o'))
    scale = s['gel_annotated_scale']; shown = scale['umPerExportedPx']
    png = Image.open(tmp_path / 'o' / 'gel_annotated.png')
    assert (scale['renderedWidthPx'], scale['renderedHeightPx']) == png.size and scale['cropPx'] == [10, 440, 100, 250]
    # the 430 px wide crop fills part of the PNG, so its scale is finer than width / PNG width
    assert s['um_per_px'] == 100.0 and 0 < shown['x'] and 430 * 100 / shown['x'] < png.width


# ------------------------------------------------------------------ qPCR
@pytest.fixture(scope='module')
def export(tmp_path_factory):
    p = tmp_path_factory.mktemp('q') / 'Patient-X.xlsx'
    synthetic_qpcr.make(str(p))
    return str(p)


def edit(export, path, change):
    sheets = pd.read_excel(export, sheet_name=None, header=None)
    change(sheets)
    with pd.ExcelWriter(path) as xw:
        for n, d in sheets.items():
            d.to_excel(xw, sheet_name=n, header=False, index=False)
    return str(path)


def qpcr(tmp_path, export, cfg=None):
    path = QPCR
    if cfg:
        c = yaml.safe_load(open(QPCR)); cfg(c)
        path = str(tmp_path / 'c.yaml')
        with open(path, 'w') as fh:
            yaml.safe_dump(c, fh)
    qpcr_quant.run(path, export=export, outdir=str(tmp_path / 'o'), make_plots=False)
    s, e = load(tmp_path / 'o')
    return s, e, pd.read_csv(tmp_path / 'o' / 'wells.csv').set_index('well')


def test_qpcr_melt_pass(tmp_path, export):
    s, e, w = qpcr(tmp_path, export)
    assert s['melt']['status'] == 'pass' and checks(s, 'melt') == {None: 'pass'} and e['qc']['auto'] == 'pass'
    assert w.melt_status['A9'] == 'pass' and w.melt_status['M9'] == 'fail'      # the NTC gives a dimer, not product
    assert w.melt_status['N9'] == 'missing_evidence' and pd.isna(w.melt_ok['N9'])
    assert {t['file']: t['sigcurveArchetype'] for t in s['tables']}['standards.csv'] == 'xy'
    assert {t['file']: t['sigcurveArchetype'] for t in s['tables']}['bulk.csv'] == 'grouped'
    assert s['export'] == 'Patient-X.xlsx' and 'Patient-X' not in json.dumps(e) and '0.2_per_well' not in json.dumps(e)


@pytest.mark.parametrize('change,status', [
    (lambda d: d.pop('Melt Curve Result'), 'missing_evidence'),
    (lambda d: d.update({'Melt Curve Result': d['Melt Curve Result'].replace('Tm', 'Tm1')}), 'import_error'),
    (lambda d: d.update({'Melt Curve Result': d['Melt Curve Result'].iloc[:2]}), 'import_error')])
def test_qpcr_absent_melt_is_never_a_pass(tmp_path, export, change, status):
    s, e, w = qpcr(tmp_path, edit(export, tmp_path / 'e.xlsx', change))
    assert s['melt']['status'] == status and s['melt']['reason'] and set(w.melt_status) == {status}
    assert w.melt_ok.isna().all() and e['qc']['auto'] == 'flagged' and f'melt:{status}' in e['qc']['findings']


def test_qpcr_one_bad_melt_and_one_missing(tmp_path, export):
    def change(d):
        m = d['Melt Curve Result']
        m.loc[m[1] == 'A9', 2] = 79.0
        m.loc[m[1] == 'B9', 2] = None
    s, _, w = qpcr(tmp_path, edit(export, tmp_path / 'e.xlsx', change))
    assert (w.melt_status['A9'], w.melt_status['B9']) == ('fail', 'missing_evidence')
    assert s['melt']['status'] == 'fail' and checks(s, 'melt') == {None: 'flagged'}


def test_qpcr_without_expected_tm_is_not_a_pass(tmp_path, export):
    s, e, _ = qpcr(tmp_path, export, lambda c: c.pop('melt'))
    assert s['melt']['status'] == 'not_evaluated' and e['qc']['auto'] == 'flagged'


def test_qpcr_required_headers(tmp_path, export):
    for column in ('Well Position', 'CT', 'Well'):
        def change(d):
            d['Results'] = d['Results'].replace(column, 'Other')
        msg = error('INVALID_ARGUMENT', qpcr, tmp_path, edit(export, tmp_path / 'e.xlsx', change))
        assert column in msg
    assert 'Results' in error('INVALID_ARGUMENT', qpcr, tmp_path, edit(export, tmp_path / 'e.xlsx', lambda d: d.pop('Results')))
    assert not (tmp_path / 'o').exists()


def test_qpcr_exponent_strings_are_numbers(tmp_path, export):
    want = qpcr(tmp_path, export)[0]
    text = open(QPCR).read()
    for a, b in (('stock_dilution: 1000000', 'stock_dilution: 1e6'), ('fold: 1000,', 'fold: 1e3,'), ('volume_ul: 5', 'volume_ul: 5e0'),
                 ('eluate_ul: 200', 'eluate_ul: 2e2'), ('product_tm: 85.5', 'product_tm: 855e-1'), ('threshold: 18.5', 'threshold: 185e-1')):
        assert a in text; text = text.replace(a, b)
    assert isinstance(yaml.safe_load(text)['bulk']['samples'][0]['dilutions'][0]['fold'], str)      # the PyYAML trap
    (tmp_path / 'e.yaml').write_text(text)
    got = qpcr_quant.run(str(tmp_path / 'e.yaml'), export=export, outdir=str(tmp_path / 'e'), make_plots=False)
    assert got['bulk'] == want['bulk'] and got['single_bead'] == want['single_bead'] and got['melt'] == want['melt']


@pytest.mark.parametrize('value', ['ten', True, 0, -5, float('nan')])
def test_qpcr_bad_number_names_the_field(tmp_path, export, value):
    msg = error('INVALID_ARGUMENT', qpcr, tmp_path, export, lambda c: c['bulk'].update(eluate_ul=value))
    assert 'bulk.eluate_ul' in msg


def test_qpcr_outside_standard_range_is_a_bound(tmp_path, export):
    def high(d):            # both dilutions of S1 above the top standard
        r = d['Results']; r.loc[r[1].isin(['A10', 'B10']), 2] = 5.0
    s, _, _ = qpcr(tmp_path, edit(export, tmp_path / 'e.xlsx', high))
    m = metric(s, 'copies_per_bead_mean', 'S1')
    assert (m['status'], m['bound']) == ('bound', '>=')
    # by hand: two wells capped at the top standard (1:1000), two measured at 1.9e5 (1:10000)
    cap = 10e-6 / 1e6 * 2e-6 * 6.02214076e23 / 2 * 1000 * 200 / (955 * 100 * 5)
    assert abs(m['value'] / np.mean([cap, cap, 1.9e5, 1.9e5]) - 1) < 0.02
    assert metric(s, 'copies_per_bead_mean', 'S2')['status'] == 'measured'

    def mixed(d):           # one above, one with no Ct at all
        r = d['Results']; r.loc[r[1] == 'A10', 2] = 5.0; r.loc[r[1] == 'B10', 2] = 'Undetermined'
    s, _, _ = qpcr(tmp_path, edit(export, tmp_path / 'e.xlsx', mixed))
    assert metric(s, 'copies_per_bead_mean', 'S1')['status'] == 'refused'


def test_qpcr_control_with_product_is_flagged(tmp_path, export):
    def change(d):
        m = d['Melt Curve Result']; m.loc[m[1] == 'M9', 2] = 85.5
    s, _, _ = qpcr(tmp_path, edit(export, tmp_path / 'e.xlsx', change))
    assert checks(s, 'control_without_product')['NTC'] == 'flagged'


# ------------------------------------------------------------------ TapeStation
def tape(tmp_path, sheet=None, **kw):
    run = tmp_path / 'run'
    synthetic_tapestation.write(str(run))
    if sheet is not None:
        (run / 'sample_sheet.csv').write_text(sheet)
    o = tapestation_qc.run(str(run), outdir=str(tmp_path / 'o'), **kw)
    return o, *load(tmp_path / 'o', 'qc.json')


HEAD = 'Well,Sample_Name,Group,Confirmed\n'


def test_tapestation_confirmed_sheet(tmp_path):
    o, s, e = tape(tmp_path, HEAD + 'a01,Secret1,G,yes\nB1,Secret2,G,Yes\nC1,Secret3,G,yes\n,,,\n', plots=False)
    assert o['attribution_status'] == 'sample_sheet_confirmed' and [r['sample'] for r in o['samples']] == ['Secret1', 'Secret2', 'Secret3']
    assert checks(s, 'sample_attribution') == {None: 'pass'} and 'Secret' not in json.dumps(e)
    assert str(tmp_path) not in (tmp_path / 'o' / 'qc.json').read_text()


@pytest.mark.parametrize('sheet,why', [
    (HEAD + 'A1,Secret1,Secret,\nB1,Secret2,Secret,\nC1,Secret3,Secret,\n', 'Confirmed is not yes for A1, B1, C1'),
    (HEAD + 'A1,Secret1,Secret,yes\nB1,Secret2,Secret,yes\nC1,Secret3,Secret,no\n', 'Confirmed is not yes for C1'),
    ('Well,Sample_Name,Group\nA1,Secret1,Secret\nB1,Secret2,Secret\nC1,Secret3,Secret\n', 'Confirmed is not yes'),
    (HEAD + 'A1,Secret1,Secret,yes\nB1,,Secret,yes\nC1,Secret3,Secret,yes\n', 'no sample name for B1'),
    (HEAD + 'A1,Secret1,Secret,yes\nB1,Secret2,Secret,yes\n', 'no sample name for C1'),
    (HEAD + 'A1,Secret1,S,yes\nB1,Secret2,S,yes\nC1,Secret3,S,yes\nD1,Secret4,S,yes\n', 'not in the run: D1')])
def test_tapestation_unconfirmed_sheet_names_nothing(tmp_path, monkeypatch, sheet, why):
    labels = []
    monkeypatch.setattr(tapestation_qc, 'plot_gel', lambda trace, axes, wells, lab, groups, stem: labels.append((lab, groups)))
    monkeypatch.setattr(tapestation_qc, 'plot_traces', lambda trace, axes, wells, lab, stem: labels.append((lab, [])))
    o, s, e = tape(tmp_path, sheet)
    assert o['attribution_status'] == 'exploratory_well_only' and why in o['attribution_reason'] and o['sample_sheet'] is False
    assert [r['sample'] for r in o['samples']] == ['', '', ''] and o['samples'][0]['region_molarity_nM'] == 14.0
    assert all('Secret' not in (tmp_path / 'o' / f).read_text() for f in ('qc.json', 'run.osi.json', 'qc_table.csv'))
    assert len(labels) == 2 and 'Secret' not in repr(labels) and not labels[1][1]
    assert 'sample_attribution:missing_evidence' in e['qc']['findings'] and e['qc']['auto'] == 'flagged'


def test_tapestation_no_sheet_and_draft_sheet(tmp_path):
    run = tmp_path / 'run'
    synthetic_tapestation.write(str(run)); (run / 'sample_sheet.csv').unlink()
    peaks = glob.glob(str(run / '*compactPeakTable.csv'))[0]        # a description typed at the instrument
    raw = open(peaks, encoding='cp1252', newline='').read()
    with open(peaks, 'w', encoding='cp1252', newline='') as fh:
        fh.write(raw.replace(',A1,,', ',A1,typed name,'))
    go = lambda: tapestation_qc.run(str(run), outdir=str(tmp_path / 'o'), plots=False)
    o = go()
    assert o['attribution_reason'] == 'no sample sheet' and o['samples'][0]['sample'] == ''
    assert o['samples'][0]['instrument_description'] == 'typed name'
    tapestation_qc.draft_sheet(str(run))
    assert go()['attribution_status'] == 'exploratory_well_only'        # a fresh draft confirms nothing


def test_tapestation_sheet_errors(tmp_path):
    run = tmp_path / 'run'; synthetic_tapestation.write(str(run))
    msg = error('NOT_FOUND', tapestation_qc.run, str(run), sheet=str(tmp_path / 'typo.csv'))
    assert 'typo.csv' in msg and str(tmp_path) not in msg
    assert 'A1 is listed twice' in error('INVALID_ARGUMENT', tape, tmp_path, HEAD + 'A1,x,,yes\nA01,y,,yes\n')
    assert 'Sample_Name' in error('INVALID_ARGUMENT', tape, tmp_path, 'Well,Name\nA1,x\n')


def test_tapestation_empty_lane_passes_nothing(tmp_path):
    run = tmp_path / 'run'; synthetic_tapestation.write(str(run))
    peaks = glob.glob(str(run / '*compactPeakTable.csv'))[0]
    lines = open(peaks, encoding='cp1252', newline='').read().splitlines(True)
    with open(peaks, 'w', encoding='cp1252', newline='') as fh:
        fh.writelines(l for l in lines if ',A1,' not in l or 'Marker' in l)
    tapestation_qc.run(str(run), outdir=str(tmp_path / 'o'), plots=False)
    s, _ = load(tmp_path / 'o', 'qc.json')
    assert checks(s, 'small_fragments')['A1 Library 1'] == 'missing_evidence' and checks(s, 'sample_peak')['A1 Library 1'] == 'flagged'
    for name in ('area_below_cutoff', 'main_peak_size'):
        assert metric(s, name, 'A1 Library 1')['status'] == 'refused'
    assert metric(s, 'area_below_cutoff', 'B1 Library 2')['value'] == 25


def test_tapestation_missing_region_is_refused(tmp_path):
    _, s, _ = tape(tmp_path, plots=False, region=(200, 600))
    m = metric(s, 'region_molarity', 'A1 Library 1')
    assert m['status'] == 'refused' and m['missing'] == ['the region in the instrument export']


# ------------------------------------------------------------------ Countess
def countess(tmp_path, change=None):
    synthetic_countess.write(str(tmp_path / 'raw'))
    if change:
        for f in glob.glob(str(tmp_path / 'raw' / '*' / '*.csv')):
            rows = list(csv.DictReader(open(f))); change(rows[0])
            with open(f, 'w', newline='') as fh:
                w = csv.DictWriter(fh, rows[0]); w.writeheader(); w.writerows(rows)
    cell_count.run([str(tmp_path / 'raw')], seed_cells=2e5, outdir=str(tmp_path / 'o'), plots=False)
    return load(tmp_path / 'o')


def test_countess_record(tmp_path):
    s, e = countess(tmp_path)
    m = metric(s, 'fluorescent_objects_cube1_pooled', 'group cellsA')
    assert m['denominator'] == 780 and abs(m['value'] - 100 * 230 / 780) < 1e-9
    assert metric(s, 'viability', 'read 1000 cellsA_rep1')['status'] == 'measured'
    assert 'cellsA' not in json.dumps(e) and str(tmp_path) not in json.dumps(s)
    assert set(s['sampleHandles']) == {u['ref'] for u in e['untrusted']}


def test_countess_unstained_read_is_refused(tmp_path):
    zero = {'Live cells counted': 0, 'Dead cells counted': 0, 'Live concentration': 0, 'Dead concentration': 0, 'Viability (%)': 0}
    s, _ = countess(tmp_path, lambda r: r.update(zero))
    for name in ('viability', 'live_concentration'):
        m = metric(s, name, 'read 1000 cellsA_rep1')
        assert m['status'] == 'refused' and m['missing'] == ['a viability stain']
    assert metric(s, 'total_concentration', 'read 1000 cellsA_rep1')['status'] == 'measured'
    assert s['controls']['missing'][0] == 'viability_stain'


def test_countess_concentration_bounds(tmp_path):
    s, _ = countess(tmp_path, lambda r: r.update({'Aggregation (%)': 35}))
    assert metric(s, 'total_concentration', 'read 1000 cellsA_rep1')['bound'] == '>='
    assert metric(s, 'seeding_volume', 'group cellsB')['bound'] == '<='     # more cells per ml, so less volume
    s, _ = countess(tmp_path, lambda r: r.update({'Total concentration': 4e4, 'Live concentration': 3e4}))
    m = metric(s, 'total_concentration', 'read 1000 cellsA_rep1')
    assert (m['value'], m['bound']) == (1e5, '<=')


def test_countess_few_live_cells_in_a_normal_sample_are_measured(tmp_path):
    # the accuracy range is about all cells in the chamber; 5e4 live among 1e6 total is a real reading
    s, _ = countess(tmp_path, lambda r: r.update({'Live concentration': 5e4}))
    m = metric(s, 'live_concentration', 'read 1000 cellsA_rep1')
    assert (m['value'], m['status']) == (5e4, 'measured')


def test_countess_second_cube_is_recorded(tmp_path):
    s, e = countess(tmp_path, lambda r: r.update({'Cube 2 name': 'CFP', 'Cube 2 (%)': 12.5, 'Cube 2 cells counted': 50}))
    assert metric(s, 'fluorescent_objects_cube2', 'read 1000 cellsA_rep1')['value'] == 12.5
    assert e['data']['metadata'] == dict(nMeasurements=len(e['measurements']))


def test_countess_refuses_image_folders(tmp_path):
    photos = tmp_path / 'slides' / 'day1'
    photos.mkdir(parents=True); (photos / 'a.TIF').write_bytes(b''); (photos / 'b.png').write_bytes(b'')
    code = 'EXPECTED_COUNTESS_CSV_NOT_IMAGES'
    msg = error(code, cell_count.run, [str(tmp_path / 'slides')], outdir=str(tmp_path / 'o'))
    assert 'holds 2 image(s)' in msg and 'CytoCount' in msg and str(tmp_path) not in msg
    error(code, cell_count.run, [str(photos / 'b.png')], outdir=str(tmp_path / 'o'))
    # one good export does not hide a folder that would have been dropped
    synthetic_countess.write(str(tmp_path / 'raw'))
    assert 'input 2 of 2' in error(code, cell_count.run, [str(tmp_path / 'raw'), str(tmp_path / 'slides')], outdir=str(tmp_path / 'o'))
    assert not (tmp_path / 'o').exists()
    # a real export keeps its pictures next to the CSV
    shutil.copy(photos / 'a.TIF', glob.glob(str(tmp_path / 'raw' / '*'))[0])
    assert len(cell_count.run([str(tmp_path / 'raw')], outdir=str(tmp_path / 'o'), plots=False)[0]) == 3


def test_countess_image_folder_with_a_foreign_csv_is_not_dropped(tmp_path):
    synthetic_countess.write(str(tmp_path / 'raw'))
    slides = tmp_path / 'slides'; slides.mkdir()
    (slides / 'a.tif').write_bytes(b''); (slides / 'cytocount.csv').write_text('image,cells\na.tif,12\n')
    paths = [str(tmp_path / 'raw'), str(slides)]
    assert 'no Countess CSV' in error('EXPECTED_COUNTESS_CSV_NOT_IMAGES', cell_count.run, paths, outdir=str(tmp_path / 'o'))
    # an earlier output folder of this script also holds pictures and CSV files; it is not a sample
    cell_count.run(paths[:1], outdir=str(tmp_path / 'old'))
    assert len(cell_count.run([paths[0], str(tmp_path / 'old')], outdir=str(tmp_path / 'o'), plots=False)[0]) == 3


def test_countess_other_csv(tmp_path):
    (tmp_path / 'cytocount.csv').write_text('image,cells\na.tif,12\n')
    assert 'Count ID' in error('NOT_FOUND', cell_count.run, [str(tmp_path)], outdir=str(tmp_path / 'o'))


# ------------------------------------------------------------------ library quant
def library(tmp_path, shift=None):
    synthetic_cfx.write(str(tmp_path / 'x'))
    if shift:
        f = glob.glob(str(tmp_path / 'x' / '*.csv'))[0]
        rows = list(csv.reader(open(f)))
        for r in rows[1:]:
            if r[1].endswith('01'):
                r[7] = str(shift(float(r[7])))
        with open(f, 'w', newline='') as fh:
            csv.writer(fh).writerows(rows)
    library_quant.run(LIBRARY, export_dir=str(tmp_path / 'x'), outdir=str(tmp_path / 'o'), plots=False)
    return load(tmp_path / 'o')


def test_library_record(tmp_path):
    s, e = library(tmp_path)
    assert abs(metric(s, 'library_concentration', 'L1')['value'] / 10 - 1) < 0.05
    assert checks(s, 'single_melt_peak')['L1'] == 'missing_evidence'        # the example has no melt export
    assert os.sep not in s['cq_file'] and s['controls']['present'] == ['standard_curve', 'no_template_control']


@pytest.mark.parametrize('shift,op,pM,fold', [(lambda c: 2.0, '>=', 20, 1e5), (lambda c: 35.0, '<=', 0.0002, 1e4),
                                              (lambda c: float('nan'), '<=', 0.0002, 1e4)])
def test_library_outside_the_curve_is_a_bound(tmp_path, shift, op, pM, fold):
    s, _ = library(tmp_path, shift)
    m = metric(s, 'library_concentration', 'L1')
    assert (m['status'], m['bound']) == ('bound', op) and abs(m['value'] / (pM * fold * 452 / 400 / 1000) - 1) < 0.02
    assert metric(s, 'library_concentration', 'L2')['status'] == 'measured'


def test_cq_summary_with_uncalled_well_is_a_lower_limit(tmp_path):
    (tmp_path / 'Quantification Cq Results.csv').write_text('Well,Cq\nA1,10\nB1,11\nC1,NaN\nA2,20\nB2,20.1\nC2,20.2\nA3,NaN\n')
    (tmp_path / 'c.yaml').write_text(yaml.safe_dump(dict(groups=['P', 'Q'], samples={'T': {'P': 'A1-C1', 'Q': 'A2-C2'}}, ntc='A3')))
    cq_qc.run(tmp_path / 'c.yaml', plots=False)
    s, _ = load(tmp_path / 'cq_qc_out')
    assert metric(s, 'mean_cq', 'T | P')['bound'] == '>=' and metric(s, 'mean_cq', 'T | Q')['status'] == 'measured'
