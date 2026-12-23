"""Tests on synthetic data with known answers. Run from the repo root:
    python3 tests/test_skills.py        (or: python3 -m pytest -q tests)"""
import os, sys, tempfile
import numpy as np

os.environ["LABSTYLE_STRICT"] = "1"   # any figure-rule violation fails the test

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)              # so the tests also run without installing the package
from lab_skills import gel_quant, qpcr_quant, tapestation_qc, cell_count, library_quant
import synthetic_gel, synthetic_qpcr, synthetic_tapestation, synthetic_countess, synthetic_cfx
import osi_check


def test_gel_synthetic():
    cfg = os.path.join(ROOT, 'skills', 'gel-quant', 'examples', 'synthetic', 'config.yaml')
    with tempfile.TemporaryDirectory() as td:
        img = os.path.join(td, 'gel.tif')
        synthetic_gel.render(img)
        g, summ = gel_quant.run(cfg, image=img, outdir=td, plots=True)
        assert os.path.exists(os.path.join(td, 'metrics.png'))
    for r in g.metric_rows:
        want = synthetic_gel.truth(r['lane'])[r['metric']]
        assert abs(r['value'] - want) < 0.02, (r, want)
    st = summ['standards']
    assert st['usable'] == 1 and any(p['clip'] for p in st['points'])   # high standard saturates


def test_gel_committed_example_matches_generator():
    """The committed example image must be what the generator makes (deterministic)."""
    from PIL import Image
    path = os.path.join(ROOT, 'skills', 'gel-quant', 'examples', 'synthetic', 'synthetic_gel.tif')
    assert np.array_equal(np.array(Image.open(path)), synthetic_gel.render())


def test_qpcr_synthetic():
    cfg = os.path.join(ROOT, 'skills', 'qpcr-quant', 'examples', 'single-bead-bulk', 'config.yaml')
    with tempfile.TemporaryDirectory() as td:
        xl = os.path.join(td, 'synthetic.xlsx')
        truth = synthetic_qpcr.make(xl)
        s = qpcr_quant.run(cfg, export=xl, outdir=td, make_plots=True)
        assert os.path.exists(os.path.join(td, 'qpcr_qc.png'))
    f = s['standard_curve']
    assert abs(f['slope'] - truth['slope']) < 0.05 and f['r2'] > 0.999
    sb = s['single_bead']['0.2_per_well']
    assert abs(np.log10(sb['per_bead_median'] / truth['unit'])) < 0.1
    assert abs(np.log10(sb['background_copies'] / truth['bg'])) < 0.1
    assert sb['bead_wells'] == int((truth['k'] > 0).sum())
    for k, v in truth['bulk'].items():
        assert abs(np.log10(s['bulk'][k]['mean'] / v)) < 0.02, (k, s['bulk'][k], v)


def test_auto_threshold():
    ct = np.array([20.1, 20.0, 19.9, 20.2, 16.4, 16.6, 16.5])
    assert 16.6 < qpcr_quant.auto_threshold(ct) < 19.9


def test_tapestation_synthetic():
    with tempfile.TemporaryDirectory() as td:
        truth = synthetic_tapestation.write(os.path.join(td, 'run'))
        o = tapestation_qc.run(os.path.join(td, 'run'), outdir=os.path.join(td, 'out'))
        assert os.path.exists(os.path.join(td, 'out', 'gel_labeled.png'))
    by = {r['well']: r for r in o['samples']}
    for w, (bp, pa, dbp, dpa, rt, mol) in truth.items():
        assert by[w]['main_peak_bp'] == bp and abs(by[w]['region_molarity_nM'] - mol / 1000) < 1e-9
        assert abs(by[w]['pct_area_below'] - (dpa if dbp else 0)) < 1e-9
        assert abs(o['size_check'][w]['trace_bp'] - bp) / bp < 0.03      # ladder sizing from the trace
    assert any('B1' in x and 'below 200' in x for x in o['warnings'])
    assert any('C1' in x and 'only 41' in x for x in o['warnings'])


def test_countess_synthetic():
    with tempfile.TemporaryDirectory() as td:
        truth = synthetic_countess.write(os.path.join(td, 'cc'))
        recs, groups, warn = cell_count.run([os.path.join(td, 'cc')], seed_cells=2e5, outdir=os.path.join(td, 'out'))
    assert len(recs) == len(truth)
    for (name, n, live, k), r in zip(truth, recs):
        assert r['sample'] == name and r['json_pos'] == k and r['cube1_counted'] == k
        assert abs(r['viability_pct'] - 100 * round(n * live) / n) < 0.01
        assert r['cube1_ci_lo'] < 100 * k / n < r['cube1_ci_hi']
    g = {x['group']: x for x in groups}
    assert g['cellsA']['n_reads'] == 2 and abs(g['cellsA']['cube1_pooled_pct'] - 100 * 230 / 780) < 1e-6
    assert abs(g['cellsB']['ul_for_seed'] - 2e5 / (400 * 2500) * 1000) < 1e-6


def test_library_quant_synthetic():
    cfg = os.path.join(ROOT, 'skills', 'library-quant', 'examples', 'synthetic', 'config.yaml')
    with tempfile.TemporaryDirectory() as td:
        truth = synthetic_cfx.write(os.path.join(td, 'export'))
        fit, libs, warn = library_quant.run(cfg, export_dir=os.path.join(td, 'export'), outdir=td)
        assert os.path.exists(os.path.join(td, 'library_quant.png'))
    assert abs(fit['slope'] - synthetic_cfx.SLOPE) < 0.01 and fit['r2'] > 0.999
    for r in libs:
        nM, bp = truth[r['name']]
        assert abs(r['nM_size_corrected'] / nM - 1) < 0.05, (r['name'], r['nM_size_corrected'], nM)
        assert abs(r['delta_cq'] - r['delta_cq_expected']) < 0.2
    l1 = [r for r in libs if r['name'] == 'L1'][0]
    assert abs(l1['qpcr_over_fluorometric'] - 1) < 0.05


def test_countess_timecourse_config():
    import json
    import cell_count_timecourse
    with tempfile.TemporaryDirectory() as td:
        truth = synthetic_countess.write(os.path.join(td, 'raw'))
        import glob
        for source in glob.glob(os.path.join(td, 'raw', '*', '*.csv')):
            with open(source) as fh:
                content = fh.read()
            with open(source, 'w') as fh:
                fh.write(content.replace(':00,', ':00.1234567,', 1))
        cfg = dict(input_globs=['raw/*'], arm_regex=r'(?P<arm>cells[A-B])',
                   arm_labels={'cellsA': 'Arm A', 'cellsB': 'Arm B'}, channel='GFP',
                   start_time='2026-01-01T00:00:00', title='Synthetic time course',
                   repeat_count_ids=['1001'], outdir='results')
        config = os.path.join(td, 'config.json')
        with open(config, 'w') as fh:
            json.dump(cfg, fh)
        rows, warnings = cell_count_timecourse.run(config)
        assert len(rows) == len(truth)
        for row, (_, n, _, k) in zip(rows, truth):
            assert row['objects'] == n and row['positive'] == k
            assert abs(row['positive_pct'] - 100*k/n) < 1e-10
            assert row['nonclumped_objects'] == n
            assert row['ci_low'] < row['positive_pct'] < row['ci_high']
        assert rows[1]['read_role'] == 'repeat'
        assert abs(rows[0]['hours_post_start'] - (10 + 0.123456 / 3600)) < 1e-10
        assert os.path.exists(os.path.join(td, 'results', 'timecourse.png'))
        record, _ = osi_check.load(os.path.join(td, 'results'), 'provenance.json')
        assert [m['value'] for m in record['metrics']] == [r['positive_pct'] for r in rows]
        # Corrupt a second export's ID: duplicate exports must never inflate the series.
        source = rows[1]['source_csv']
        with open(source) as fh:
            content = fh.read()
        with open(source, 'w') as fh:
            fh.write(content.replace('1001,', '1000,', 1))
        try:
            cell_count_timecourse.run(config, plots=False)
        except ValueError as exc:
            assert 'Duplicate Count ID' in str(exc)
        else:
            raise AssertionError('Duplicate ID was accepted')


def test_cq_qc_without_standards():
    from pathlib import Path
    import yaml
    import cq_qc

    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        (root / 'Quantification Cq Results.csv').write_text(
            'Well,Cq\nA01,7\nB01,8\nC01,9\nA02,10\nB02,11\nC02,NaN\nA03,21\nB03,NaN\nD04,15\n')
        (root / 'Melt Curve Plate View Results_SYBR.csv').write_text(
            ',,1,2,3\nA,Peak 1,81.5,,73.0\n')
        config = root / 'config.yaml'
        config.write_text(yaml.safe_dump(dict(groups=['First', 'Second'],
                               samples={'Target': {'First': 'A1-C1', 'Second': 'A2-C2'}},
                               ntc='A3-B3')))
        result = cq_qc.run(config)
        target = result['samples']['Target']
        assert target['First']['mean'] == 8 and target['First']['sd'] == 1
        assert target['Second']['cq'] == [10, 11, None]
        assert result['ntc']['cq'] == [21, None]
        assert result['ntc']['melt_peaks'] == [[73.0], []]
        assert result['wells_with_called_melt_peaks'] == 2
        assert result['unexpected_calls'] == {'D4': 15}
        assert (root / 'cq_qc_out' / 'cq_replicates.png').exists()
        osi_check.load(root / 'cq_qc_out')


def test_countess_image_recount():
    import csv, json
    import numpy as np
    from PIL import Image
    import image_recount

    rng = np.random.default_rng(7)
    H, W = 400, 500
    with tempfile.TemporaryDirectory() as td:
        for cid, name, has_bleed, true_frac, grid_shape in [
            ('2001', 'WT_rep1', False, 0.20, (20, 10)),
            ('2002', 'Slc_rep1', True, 0.25, (20, 10)),
            ('2003', 'Slc_high_rep1', True, 0.80, (20, 10)),
            ('2004', 'WT_smallN_rep1', False, 0.70, (10, 6)),
            ('2005', 'Slc_zero_rep1', True, 0.00, (20, 10)),
        ]:
            d = os.path.join(td, name)
            os.makedirs(d)
            cfp = np.full((H, W), 50.0, dtype=float)
            gfp = np.full((H, W), 20.0, dtype=float)
            cells = []
            xs = np.linspace(25, W - 25, grid_shape[0])
            ys = np.linspace(25, H - 25, grid_shape[1])
            pts = [(x, y) for y in ys for x in xs]
            n = len(pts)
            is_pos = np.arange(n) < int(round(n * true_frac))
            rng.shuffle(is_pos)
            for idx, ((cx, cy), pos) in enumerate(zip(pts, is_pos)):
                g_val = float(rng.uniform(10.0, 45.0)) if has_bleed else float(rng.normal(1.0, 0.4))
                c_bg = 3.0 + (0.45 * g_val if has_bleed else 0.0) + float(rng.normal(0.0, 0.6))
                c_val = c_bg + (float(rng.uniform(18.0, 45.0)) if pos else 0.0)
                yy, xx = np.ogrid[:H, :W]
                m = (xx - cx) ** 2 + (yy - cy) ** 2 <= 6.0 ** 2
                cfp[m] = np.clip(50.0 + c_val, 0, 255)
                gfp[m] = np.clip(20.0 + g_val, 0, 255)
                cells.append(dict(
                    PosX=float(cx), PosY=float(cy), RadiusMajor=6.0, RadiusMinor=6.0,
                    OrientationDegrees=0.0, Size=12.0, IsValid=True, ClumpIndex=None,
                    IsFluorescent=[bool(pos or (has_bleed and g_val > 25.0))],
                    FluorescentBrightness=[float(50.0 + c_val)],
                ))
            Image.fromarray(np.round(cfp).astype(np.uint8)).save(os.path.join(d, f'{name}_CFP.tiff'))
            Image.fromarray(np.round(gfp).astype(np.uint8)).save(os.path.join(d, f'{name}_GFP.tiff'))
            with open(os.path.join(d, f'{name}_Cloud.json'), 'w') as fh:
                json.dump(dict(CellTypeResults=[
                    dict(CellType='Brightfield', Cells=cells),
                    dict(CellType='Epi1', Cube=dict(Name='CFP'), FluorescentIndex=0, NormalizedLightIntensity=80.0),
                    dict(CellType='Epi2', Cube=dict(Name='GFP'), FluorescentIndex=1, NormalizedLightIntensity=80.0),
                ]), fh)
            with open(os.path.join(d, f'{name}.csv'), 'w', newline='') as fh:
                w = csv.DictWriter(fh, fieldnames=['Count ID', 'Sample name', 'Date & Time', 'Total cells counted'])
                w.writeheader()
                w.writerow({'Count ID': cid, 'Sample name': name, 'Date & Time': '2026-12-03 08:00:00', 'Total cells counted': n})
        reads, groups, warnings = image_recount.run([td], outdir=os.path.join(td, 'out'), make_plot=True)
        by_id = {r['count_id']: r for r in reads}
        assert by_id['2001']['method'] == 'single_channel(CFP)'
        assert abs(by_id['2001']['recount_pct'] - 20.0) < 2.5, by_id['2001']
        assert by_id['2002']['method'] == 'linear_bleed(GFP->CFP)'
        assert abs(by_id['2002']['recount_pct'] - 25.0) < 2.5, by_id['2002']
        assert abs(by_id['2002']['bleed_slope'] - 0.45) < 0.06, by_id['2002']
        assert by_id['2003']['method'] == 'linear_bleed(GFP->CFP)'
        assert abs(by_id['2003']['recount_pct'] - 80.0) < 3.0, by_id['2003']
        assert abs(by_id['2003']['bleed_slope'] - 0.45) < 0.08, by_id['2003']
        assert abs(by_id['2004']['recount_pct'] - 70.0) < 4.0, by_id['2004']
        assert by_id['2005']['method'] == 'linear_bleed(GFP->CFP)'
        assert by_id['2005']['recount_pct'] < 2.5, by_id['2005']
        assert abs(by_id['2005']['bleed_slope'] - 0.45) < 0.06, by_id['2005']
        assert os.path.exists(os.path.join(td, 'out', 'recount_comparison.png'))
        assert os.path.exists(os.path.join(td, 'out', 'recount_diagnostics.png'))
        record, _ = osi_check.load(os.path.join(td, 'out'), 'recount_summary.json')
        assert td not in json.dumps(record) and len(record['figures']) == 2
        # the record carries only the gated recount, which matches the truth; the reflected-mode estimate does not
        assert {m['metric'] for m in record['metrics']} == {'positive_objects'}


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn(); print('ok', name)
