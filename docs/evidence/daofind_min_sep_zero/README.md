# daofind `min_separation` 0: opt-in, default off

`--manual-seed-min-sep-fwhm` (the m7 i2d residual seed) and
`--manual-resid-min-sep-fwhm` (the per-frame residual passes m2..m7) set the
DAOStarFinder peak separation in units of the filter FWHM.  The default is 2.5,
which is what every catalog made since the python313 environment moved to
photutils 3.0 (2026-05-04) used.  With 2.5 a local maximum is reported only if
no pixel of the convolved image within 2.5 FWHM is higher: a faint star 4 px
from a brighter star or from its PSF-mismatch residual (F212N FWHM 2.34 px, so
1.7 FWHM) is never detected.  `0` restores the photutils < 3.0 search, which
looks only inside the kernel footprint.

**0 is an opt-in.  It is not a default** because the rows it adds are of lower
purity (below).  A field opts in through the cataloging launcher's
`EXTRA_ARGS`:

```
# seed only
EXTRA_ARGS="--manual-seed-min-sep-fwhm=0"
# seed and per-frame residual passes
EXTRA_ARGS="--manual-seed-min-sep-fwhm=0 --manual-resid-min-sep-fwhm=0"
```

Before 0 can become a default it needs a purity gate on the detections that
only the 0 search makes (for example a prominence or local-S/N floor applied
to peaks that lie within 2.5 FWHM of a brighter one, flagged in the seed table
so their fate can be followed through the fit and vetting, as
`seed_round_loose` is for the loose roundness window).

## Full-chain injection A/B on o063 cutouts

Three 5″ cutouts of Treasury 10678 o063 (the November o063 photometry study
fields), each run through the whole manual chain (m12 -> m7,
`--cutout-region` + `--inject-stars`) once clean (seed 0) and five times with
24 injected stars (seeds 1-5; F212N AB 19-22.5, F480M at the field's median
real-star F480M/F212N ratio).  Production environment and `EXTRA_ARGS`, plus
`--max-group-size=10`.  Arms:

- `main`: 47419b35 (default 2.5);
- `seedms0`: `--manual-seed-min-sep-fwhm=0`;
- `allms0`: `--manual-seed-min-sep-fwhm=0 --manual-resid-min-sep-fwhm=0`.

The two opt-in arms ran 5d33253b, an earlier commit of this option whose
default deferred to photutils (2.5 under photutils 3.0), so its default
behaviour equals `main`'s.  The injected PSF is the fitting PSF, so this
measures detection and vetting, not PSF mismatch.  Scored with
`reference_fields.evaluate` (completeness per injected-S/N bin, clean-run
residual excess and oversubtraction, star-by-star exact McNemar test against
`main`).

Recovered injected stars, pooled over seeds 1-5:

| field | main | seedms0 | allms0 |
|---|---|---|---|
| x0500 (dense, inside the GO 1939 footprint) | 39/120 | 42/120 | 45/120 |
| x6500 | 104/118 | 108/118 | 108/118 |
| x10000 | 107/116 | 108/116 | 108/116 |
| **total** | **250/354 (70.6%)** | **258/354 (72.9%)** | **261/354 (73.7%)** |
| star by star vs main | - | +8 / -0 (p = 0.008) | +11 / -1 (p = 0.006) |

- The gains are at true S/N 20-160: x0500 80-160 goes from 15/22 to 18/22
  (seedms0) and 20/22 (allms0); x6500 20-40 goes from 13/21 to 15/21.
- x0500 S/N 10-20 stays 0/27 in every arm.  At that S/N the limit is
  confusion, not the peak search.
- Flux bias of recovered injected stars on x0500: +0.079 (main), +0.064
  (seedms0), +0.086 (allms0) mag; within 0.005 mag of main on the other two
  fields.

Cost on the clean runs (seed 0), vetted F212N rows:

| arm | x0500 | x6500 | x10000 |
|---|---|---|---|
| main | 118 | 151 | 170 |
| seedms0 | 135 (+14%) | 163 (+8%) | 175 (+3%) |
| allms0 | 150 (+27%) | 161 (+7%) | 178 (+5%) |

Purity of the added rows, measured against the independent GO 1939 catalog on
x0500 (seedms0, clean run): 39% of the new F212N rows have a GO 1939
counterpart, against 82% of the rows both arms share and a 4% chance-match
rate.  So about 1 in 3 added rows is confirmed, and the 0 search adds real
companions at about two unconfirmed rows per confirmed one.

Residual excess and oversubtraction (matched-filter S/N > 7 extrema per
arcsec², clean runs) are unchanged except seedms0 x10000 (excess 0.48 -> 0.55,
oversubtraction 0.21 -> 0.28) and allms0 x0500 (oversubtraction 0.48 -> 0.55).

## Seed level, production products

On the production m6 residuals of the o063 study cutouts, the i2d seed goes
from 698 to 1395 detections with 2.5 -> 0.  Injected stars of the November
study that the 2.5 seed misses at AB >= 20.5 and the 0 seed finds: x0500 1 ->
7 of 64, x6500 0 -> 1 of 9, x10000 1 -> 2 of 7.  On the GO 1939 overlap of the
full o063 tile, the ~19.8k extra seeds (3.6 per arcsec²) match GO 1939 at
2.5% against 4.1% by chance, so at seed level they carry no net excess of real
stars; the m7 fit and vetting are what select the real ones (above).

## Not yet measured

- The opt-in on a full tile (m7-only arms from the production m6 inputs, and
  full-chain injection of the shared `faint` set): queued in the #1470
  benchmark.
- A purity gate, as above.

Benchmark notes and scripts: `tools/jicama/` of the #1470 catalog benchmark
(`PR_CANDIDATES.md` B, `recipe/cutab/`).
