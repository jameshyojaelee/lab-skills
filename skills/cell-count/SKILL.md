---
name: cell-count
description: Analyze Invitrogen Countess 3 / 3 FL exports (CSV per read, optional Cloud.json per-cell data) - concentration, viability, size, fluorescence % with confidence intervals, replicate summary, aggregation and gate checks, and seeding volumes. Use for any cell count, viability, Countess or fluorescent-fraction request.
---

# Cell counts (Countess 3 / 3 FL)

Script: `scripts/cell_count.py`. Example (synthetic, instrument file format): `examples/synthetic/`.

## Inputs

1. **The Countess export folder(s).** Each read is a folder with `<name>.csv` (one row, header starts
   with `Count ID`), `<name>_Cloud.json` (per-object data), images and `.fcs`. Point the script at the
   folders or a parent folder. A folder with pictures and no Countess CSV stops the run
   (`EXPECTED_COUNTESS_CSV_NOT_IMAGES`): export the CSV from the Countess, or count the pictures with CytoCount.
2. **How reads group into replicates:** by default a trailing `_rep1`/`_1`/`-1` is stripped from the
   sample name; otherwise pass `--group-regex` with one capture group.
3. **Target cells to seed**, if a seeding volume is wanted (`--seed-cells`).

## Run

```
python3 scripts/cell_count.py COUNTESS_DIR [--group-regex '(.*)_r\d+'] [--seed-cells 2e5] [--outdir out]
```

Outputs: `reads.csv`, `groups.csv`, `summary.json`, `run.osi.json`, `counts.png`, `fluorescence.png`, `brightness.png`.

### Raw-image fluorescence recount (recommended for all Countess 3 FL fluorescence data)

Instrument gates drift between reads and do not subtract bleed-through (such as eYFP into CFP).
Run `scripts/image_recount.py` on the raw export folders to measure per-cell net fluorescence directly
from `<name>_<CHANNEL>.tiff` (and optional `<name>_<BLEED>.tiff`) using Brightfield object positions
from `Cloud.json` and local cell-free annulus backgrounds:

```
python3 scripts/image_recount.py COUNTESS_DIR [COUNTESS_DIR ...] \
  [--channel CFP] [--bleed-channel GFP] [--bleed-mode auto|none|linear] \
  [--bleed-regex 'Slc17a7|YFP'] [--group-regex '(.*)_r\d+'] [--k-sigma 3.0] [--outdir out]
```

- **Single-channel reads**: finds the leftmost prominent negative-population KDE mode (robust even
  above 80% positivity or low N) and gates positives at `mode + k` robust left-tail SD (default `k=3`,
  also reporting `k+1` strict bound, Wilson 95% CIs, and reflected-mode excess `1 - 2*P(x <= mode)`
  to capture dim positives overlapping the negative right shoulder).
- **Bleed-through reads** (auto-detected when bleed-channel 75th percentile > 6, or forced via
  `--bleed-mode linear` / `--bleed-regex`): fits the optical bleed slope via 1D Radon peak-sharpness
  projection along the lower negative ridge (`primary_neg = alpha + beta * bleed`), then applies
  leftmost-mode gating to the residual.
- Outputs: `recount_reads.csv`, `recount_groups.csv`, `recount_summary.json`, `run.osi.json`,
  `recount_comparison.{pdf,png,caption.txt}`, `recount_diagnostics.{pdf,png,caption.txt}`.

For a reusable longitudinal plot, run `python3 scripts/cell_count_timecourse.py CONFIG.json`.
The private JSON config supplies `input_globs` (relative to the config), `arm_regex` with a named
`arm` group, `arm_labels`, `channel`, `start_time` (ISO timestamp), `outdir`, and optional `start_label` (default
"transduction"), `repeat_count_ids` (strings) and `caption_notes` (experiment-specific caveats appended to
the generated caption; the figure itself carries no caption text). Outputs include `timecourse.csv`, PNG/PDF plots and
source hashes. Each read remains separate. All-object and non-clumped fractions are recounted
from Cloud.json; CSV/JSON disagreements and duplicate Count IDs stop the run. Excitation changes
are reported. Intervals cover counted-object sampling, not clumping or gate uncertainty.

## What is reported

- Per read: total / live / dead per ml, counted cells, viability, live size, aggregation, and per cube:
  fluorescent % with a Wilson 95% CI on the counted cells.
- From Cloud.json: positives recounted per object (must equal the CSV count), % positive among
  non-clumped objects, and the effective gate (lowest brightness the instrument called positive).
- Per group: mean and CV across reads, pooled fluorescent % with CI, seeding volume
  (µl = cells wanted / cells per ml x 1000; live cells if a viability stain was used, else total).

## QC, required every time

- **Viability needs a stain.** Brightfield-only counts report live = dead = 0; the script treats those as
  not measured. Never report 0% viability from such a read.
- **Counted cells < 100:** counting error is about 1/sqrt(n); report the CI, not just the %.
- **Aggregation > 20%:** concentration is underestimated and fluorescence % mixes clumps; compare with
  the non-clumped value. `summary.json` -> `metrics` gives the concentration as a lower bound.
- **Range:** accurate roughly between 1e5 and 1e7 cells/ml; dilute or concentrate outside it.
- **Gates:** compare the effective gate across reads; a moved gate changes % positive by itself.
- **Replicates:** two reads of the same tube should agree within counting error; a larger gap means
  poor mixing.
- Check `1:1 Stain corrected` and `Pre-Dilution corrected` flags before using concentrations.

## Report

Figures: drawn by the script with `_shared/labstyle.py`; any extra figure follows `_shared/FIGURES.md`.
Captions are written to `<figure>.caption.txt`; paste them under the image, not into it.

Table per group (n reads, live/ml with CV, viability, fluorescent % with CI, seeding µl) and the
figures. Follow `../../_shared/CONVENTIONS.md`. See `references/lessons.md`.
