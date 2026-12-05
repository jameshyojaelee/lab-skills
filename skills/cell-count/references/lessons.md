# Countess lessons

- The CSV `Cube N cells counted` equals the number of objects with `IsFluorescent` true in Cloud.json;
  a mismatch means the JSON belongs to a different read.
- Gates are set per read on the instrument. The lowest brightness among positive objects is the
  effective gate; compare it across reads before comparing % positive over time.
- Clumps (`ClumpIndex` not null) inflate aggregation and can carry fluorescence from a neighbour;
  report % positive among non-clumped objects next to the instrument value.
- Brightfield-based counts without trypan blue give no live/dead split.
- Reads of the same sample on the same day are replicates; order them by Count ID.
- For low fluorescent fractions, pool counted cells across replicate reads and give a Wilson interval.
- Never trust raw Countess auto-gates when comparing across lines or when an overlapping fluorophore
  (e.g. eYFP in Slc17a7 lines) bleeds into the reporter channel (CFP). Use `scripts/image_recount.py`
  for annulus background subtraction and linear Theil-Sen bleed correction.
- Optical bleed-through is additive + linear (`CFP_neg = alpha + beta * GFP`), not a fixed ratio;
  dimmer GFP lines with higher cell autofluorescence (e.g. Neuro2A) break fixed CFP/GFP ratio cutoffs
  but are separated cleanly by the linear bleed residual.
