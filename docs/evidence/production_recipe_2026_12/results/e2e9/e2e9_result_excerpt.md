<!-- Copy of the e2e9 working notes (`<scratch>/e2e9/RESULT.md`, 2026-12-04), unedited apart
from this header. Two notes added for this folder:
- "All 40 completed" in "Jobs" counts the fan-out shards. `e9_sacct_final.txt` lists all 50 jobs
  (40 fan-out shards, 5 finalize, 5 post); every one is COMPLETED with exit 0:0.
- The files named under `<scratch>/e2e9a/results/` and `<scratch>/e2e9/results/` are copied into
  this folder under the same names (rows and sites files without the astropy FITSFixedWarning
  lines). The KNOT per-feature JSON files and `runtimes_partial.txt` are not copied;
  `e9_sacct_final.txt` holds the final elapsed times. -->

# e2e9: the whole recipe in one tree (opt arm, five tiles), 2026-12-04

Task (user answer j): run e9, which is e8 plus three additions, all in one tree:

- the #1413 fraction floor `F212N=0.7,F480M=0.7`;
- the #1413 satstar exclusion at 3 px;
- the #1414 guard A.

Push the tree as the reference branch, then score e9 against e8 (and against e8g where that was replayed).

The tree, environment and command line are in `RECIPE.md`.

## Summary

- **No regression of 100 or more anywhere.** The box scan (13 px box, threshold 100, both directions) ran on every tile, both bands and both renders (masked finalize and unmasked re-render). It found 0 leftover regressions and 0 crater regressions against e8. The scans of o045, o105 and o138 F212N against e8g also found 0.
- **F212N, four tiles (o105 + o118 + o130 + o138).**
  - Masked leftovers ≥50/≥100/≥200 went from 842/79/11 to 821/64/7. Leftovers ≥500 stayed at 1 and ≥1000 at 0.
  - Unmasked leftovers ≥100 went from 199 to 184.
  - Craters are identical in both renders: masked 28/0/0, unmasked 235/91/26.
- **F212N, o045.**
  - Masked leftovers ≥50/≥100/≥200 went from 662/77/9 to 652/69/7.
  - Unmasked leftovers ≥100 went from 157 to 147; e8g had 156.
  - Craters are unchanged.
- **F480M.**
  - The four-tile masked leftovers went from 194/17/1 to 193/16/0, and o045 masked from 56/6/2 to 55/5/1.
  - Craters are unchanged.
- **Every scan improvement ≥100 traces to two of the switches.**
  - The fraction floor accounts for 19 masked F212N improvements and 1 masked F480M improvement. At each one it added a bright seed 0.2–0.75 px from the feature, and a vetted row 0.1–0.85 px from it.
  - The guard cleared 1 more unmasked F212N leftover on o045, at (2612, 2415), from 146 to 3.5. The mask covers that site in the finalize render.
  - The satstar exclusion removed no e8 seed on any tile. Its drops act only on detections that the floor would otherwise have added.
- **Pair sites.**
  - Sites 4, 5, 11 and 12 fall to 13–22 (3×3 maximum).
  - Site 10 falls from 427.5 to 268.9. It no longer counts as a leftover: the residual-to-data ratio fell below 0.7 and the 7134 neighbour 3.1 px away is unchanged.
  - Site 12 had never run under the floor. Its 3×3 maximum went from 291.0 to 13.4.
- **Rows.** F212N gained 44 vetted rows (34 floor, 10 guard) and lost 1, and F480M gained 4 (floor) and lost 1. Both lost rows are faint (flux 199 and 125), and neither is at a scan regression (details below).
- **KNOT.** The KNOT counts are identical to e8 in every tile and render.
- **Runtime.**
  - Finalize took within 5 % of e8 on four tiles. o130 took 3:06:34 against 1:28:41, which I attribute to the node (reasoning under Runtime).
  - Fan-out was the same or shorter on every tile.
  - The CRDS cache was unchanged on all five tiles.

## Reference branch

`recipe-2026-12-reference` on origin points at **77160018f3f980287c6bb7bc53c3d5d4f3b39cc0**. It was a plain push of a new branch: no force, no PR. Its parent chain is:

- 2c76082c (#1413 on the e8 tree af8c0d24);
- the guard A code (a5398456, b4bc77a0);
- the #1414 docs commit (77160018).

## Jobs

| tile | fan-out (array 0-7) | finalize | post |
|---|---|---|---|
| o045 | 54144443 | 54144444 | 54144445 |
| o105 | 54144446 | 54144447 | 54144448 |
| o118 | 54144449 | 54144450 | 54144451 |
| o130 | 54144452 | 54144453 | 54144454 |
| o138 | 54144455 | 54144456 | 54144457 |

All jobs were submitted at 2026-12-04 07:30 EST, to hpg-dev / astronomy-dept-b. All 40 completed with exit 0:0. The logs have no tracebacks.

Analysis jobs (all COMPLETED), with scripts in `<scratch>/e2e9a/`:

- compares and scans: 54165381, 54174000, 54179434, 54230907;
- row diffs: 54165691, 54174001, 54174513, 54179435, 54230908;
- KNOT: 54230909.

## Switch log lines

### Fan-out (m7 seed build)

**Fraction floor.** Every tile and band prints "at unsubtracted fraction >= 0.7". The pipe-root of every shard resolves to wt_e2e9.

**Satstar exclusion.** These are the lines "N detection(s), M dropped within 3 px of the K replaced_saturated row(s) of <band>_<module>_<tile>_..._m6_dao_basic_vetted.fits", from the finished logs:

| tile | band | nrca det / dropped | nrcb det / dropped | merged det / dropped | replaced rows (merged reference) |
|---|---|---|---|---|---|
| o045 | F212N | 28 / 4 | 37 / 2 | 66 / 6 | 11370 |
| o045 | F480M | 5 / 0 | 5 / 0 | 10 / 0 | 1745 |
| o105 | F212N | 23 / 1 | 36 / 4 | 60 / 5 | 10227 |
| o105 | F480M | 4 / 0 | 2 / 0 | 6 / 0 | 1687 |
| o118 | F212N | 11 / 0 | 5 / 0 | 16 / 0 | 3371 |
| o118 | F480M | 4 / 0 | 9 / 1 | 13 / 1 | 666 |
| o130 | F212N | 6 / 1 | 5 / 0 | 10 / 0 | 2812 |
| o130 | F480M | 2 / 0 | 3 / 0 | 5 / 0 | 528 |
| o138 | F212N | 16 / 0 | 19 / 0 | 36 / 0 | 4912 |
| o138 | F480M | (no line) | 3 / 0 | 3 / 0 | 594 |

The detections counted here are those that passed the floor and the S/N cut. On the merged catalogs the exclusion dropped 12 of them in all.

No e8 bright seed is missing from e9 on any tile: the "excl" site count is 0 in every rows file. Every bright seed e9 lost to the exclusion was therefore a detection the floor would have added.

### Finalize: guard A

The guard prints 12 lines per tile: 3 per-band merge calls × 2 bands, then 3 cross-band calls × 2 bands. F480M kept 0 on every tile. The table gives the F212N counts as kept / second-pass rows.

| tile | per-band (3 calls) | cross-band (3 calls) | e8g (same calls) |
|---|---|---|---|
| o045 | 3/145, 0/140, 3/279 | 1/1, 0/0, 1/1 | 3/145, 0/139, 3/278; 1/1, 0/0, 1/1 |
| o105 | 4/138, 1/121, 5/257 | 3/3, 0/0, 3/3 | equal |
| o118 | 0/44, 0/31, 0/75 | 0/0, 0/0, 0/0 | not replayed |
| o130 | 1/26, 0/28, 1/53 | 0/0, 0/0, 0/0 | not replayed |
| o138 | 0/48, 2/52, 2/99 | 0/0, 1/1, 1/1 | equal |

- On o045, e9 has one more second-pass candidate than e8g in two of the calls (140 against 139, 279 against 278). The kept counts are the same.
- The pair census predicted no guard rows on o118, and the log confirms 0.
- The census predicted none on o130, but the log shows 1 kept row there:
  - The row has flux 161.7, qfit 1.07 and nmatch 3.
  - It is 0.61" from a 1.06e6 replaced satstar.
  - It is in the raw m7 table and vetted out of the vetted one, so the o130 vetted table and both o130 renders equal e8.

### Finalize: the other switches

The following lines are present on all five tiles:

- `MERGEDCAT_FOOTPRINT_MASK_KFAC F212N=4,F480M=3`;
- the snowball veto at 0.05 (o045 F212N: 143 of 1913 single-exposure satstars vetoed);
- the positive-spike mask;
- `MERGE_PARTIAL_BOX_FRAC_MIN=0.5 MERGE_PARTIAL_BOX_ZMAX=3`;
- Fix A.

The CRDS cache was unchanged on every tile (`results/opt_<tile>_crds_diff.txt`).

## Scores

Definitions:

- A leftover is a peak with residual/data > 0.7 at or above the given value.
- A crater has depth > 50 and depth/model > 0.3.
- fin is the masked finalize render.
- nm is the unmasked re-render.
- The e8g rows exist only for the guard-only replays (o045, o105, o138).
- masked % is the NaN fraction that the post log reports for the finalize render.

### F212N

| tile | render | leftovers ≥50 | ≥100 | ≥200 | ≥500 | ≥1000 | craters ≥50 | ≥200 | ≥500 | masked % |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| o105 | e8nm | 597 | 113 | 34 | 12 | 7 | 86 | 39 | 14 |  |
| o105 | e8gnm | 596 | 113 | 34 | 12 | 7 | 86 | 39 | 14 |  |
| o105 | e9nm | 585 | 103 | 32 | 12 | 7 | 86 | 39 | 14 |  |
| o105 | e8fin | 472 | 49 | 6 | 0 | 0 | 10 | 0 | 0 | 13.735 |
| o105 | e8gfin | 472 | 49 | 6 | 0 | 0 | 10 | 0 | 0 |  |
| o105 | e9fin | 461 | 39 | 4 | 0 | 0 | 10 | 0 | 0 | 13.735 |
| o118 | e8nm | 94 | 18 | 7 | 3 | 1 | 51 | 23 | 2 |  |
| o118 | e9nm | 89 | 17 | 6 | 3 | 1 | 51 | 23 | 2 |  |
| o118 | e8fin | 79 | 16 | 4 | 1 | 0 | 5 | 0 | 0 | 5.434 |
| o118 | e9fin | 74 | 15 | 3 | 1 | 0 | 5 | 0 | 0 | 5.434 |
| o130 | e8nm | 69 | 12 | 11 | 4 | 2 | 23 | 6 | 2 |  |
| o130 | e9nm | 69 | 12 | 11 | 4 | 2 | 23 | 6 | 2 |  |
| o130 | e8fin | 50 | 1 | 0 | 0 | 0 | 5 | 0 | 0 | 4.506 |
| o130 | e9fin | 50 | 1 | 0 | 0 | 0 | 5 | 0 | 0 | 4.506 |
| o138 | e8nm | 326 | 56 | 28 | 20 | 13 | 75 | 23 | 8 |  |
| o138 | e8gnm | 325 | 56 | 28 | 20 | 13 | 75 | 23 | 8 |  |
| o138 | e9nm | 320 | 52 | 27 | 20 | 13 | 75 | 23 | 8 |  |
| o138 | e8fin | 241 | 13 | 1 | 0 | 0 | 8 | 0 | 0 | 7.755 |
| o138 | e8gfin | 241 | 13 | 1 | 0 | 0 | 8 | 0 | 0 |  |
| o138 | e9fin | 236 | 9 | 0 | 0 | 0 | 8 | 0 | 0 | 7.755 |
| **four tiles** | **e8nm** | 1086 | 199 | 80 | 39 | 23 | 235 | 91 | 26 | |
| **four tiles** | **e9nm** | 1063 | 184 | 76 | 39 | 23 | 235 | 91 | 26 | |
| **four tiles** | **e8fin** | 842 | 79 | 11 | 1 | 0 | 28 | 0 | 0 | |
| **four tiles** | **e9fin** | 821 | 64 | 7 | 1 | 0 | 28 | 0 | 0 | |
| o045 | e8nm | 816 | 157 | 42 | 21 | 14 | 115 | 51 | 12 |  |
| o045 | e8gnm | 814 | 156 | 42 | 21 | 14 | 115 | 51 | 12 |  |
| o045 | e9nm | 803 | 147 | 40 | 21 | 14 | 115 | 51 | 12 |  |
| o045 | e8fin | 662 | 77 | 9 | 0 | 0 | 9 | 0 | 0 | 15.599 |
| o045 | e8gfin | 662 | 77 | 9 | 0 | 0 | 9 | 0 | 0 |  |
| o045 | e9fin | 652 | 69 | 7 | 0 | 0 | 9 | 0 | 0 | 15.599 |

### F480M

| tile | render | leftovers ≥50 | ≥100 | ≥200 | ≥500 | ≥1000 | craters ≥50 | ≥200 | ≥500 | masked % |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| o105 | e8nm = e9nm | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |  |
| o105 | e8fin = e9fin | 53 | 2 | 0 | 0 | 0 | 1 | 0 | 0 | 15.564 |
| o118 | e8nm | 111 | 63 | 51 | 45 | 36 | 5 | 4 | 3 |  |
| o118 | e9nm | 110 | 62 | 50 | 45 | 36 | 5 | 4 | 3 |  |
| o118 | e8fin | 45 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | 7.805 |
| o118 | e9fin | 44 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 7.805 |
| o130 | e8nm = e9nm | 82 | 26 | 18 | 14 | 11 | 1 | 0 | 0 |  |
| o130 | e8fin = e9fin | 53 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 5.879 |
| o138 | e8nm = e9nm | 89 | 43 | 36 | 35 | 32 | 0 | 0 | 0 |  |
| o138 | e8fin = e9fin | 43 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 6.980 |
| **four tiles** | **e8nm** | 481 | 265 | 231 | 193 | 156 | 26 | 16 | 11 | |
| **four tiles** | **e9nm** | 480 | 264 | 230 | 193 | 156 | 26 | 16 | 11 | |
| **four tiles** | **e8fin** | 194 | 17 | 1 | 0 | 0 | 1 | 0 | 0 | |
| **four tiles** | **e9fin** | 193 | 16 | 0 | 0 | 0 | 1 | 0 | 0 | |
| o045 | e8nm | 218 | 162 | 152 | 118 | 99 | 31 | 26 | 7 |  |
| o045 | e9nm | 216 | 160 | 150 | 118 | 99 | 31 | 26 | 7 |  |
| o045 | e8fin | 56 | 6 | 2 | 0 | 0 | 0 | 0 | 0 | 16.055 |
| o045 | e9fin | 55 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | 16.055 |

In each tile and band the masked fraction is the same for e8 and e9, to the third decimal.

### KNOT

Leftovers in the F212N renders with the KNOT flag, at ≥50 / ≥100 / ≥200, as plain / KNOT / without KNOT:

| tile | render | ≥50 | ≥100 | ≥200 | e8 (same render) |
|---|---|---|---|---|---|
| o105 | fin | 461 / 16 / 445 | 39 / 7 / 32 | 4 / 2 / 2 | 472 / 16 / 456; 49 / 7 / 42; 6 / 2 / 4 |
| o105 | nm | 585 / 16 / 569 | 103 / 7 / 96 | 32 / 3 / 29 | 597 / 16 / 581; 113 / 7 / 106; 34 / 3 / 31 |
| o118 | fin | 74 / 4 / 70 | 15 / 0 / 15 | 3 / 0 / 3 | 79 / 4 / 75; 16 / 0 / 16; 4 / 0 / 4 |
| o118 | nm | 89 / 6 / 83 | 17 / 0 / 17 | 6 / 0 / 6 | 94 / 6 / 88; 18 / 0 / 18; 7 / 0 / 7 |
| o130 | fin | 50 / 0 / 50 | 1 / 0 / 1 | 0 / 0 / 0 | equal |
| o130 | nm | 69 / 1 / 68 | 12 / 0 / 12 | 11 / 0 / 11 | equal |
| o138 | fin | 236 / 2 / 234 | 9 / 0 / 9 | 0 / 0 / 0 | 241 / 2 / 239; 13 / 0 / 13; 1 / 0 / 1 |
| o138 | nm | 320 / 3 / 317 | 52 / 1 / 51 | 27 / 1 / 26 | 326 / 3 / 323; 56 / 1 / 55; 28 / 1 / 27 |
| o045 | fin | 652 / 6 / 646 | 69 / 1 / 68 | 7 / 0 / 7 | 662 / 6 / 656; 77 / 1 / 76; 9 / 0 / 9 |
| o045 | nm | 803 / 7 / 796 | 147 / 4 / 143 | 40 / 3 / 37 | 816 / 7 / 809; 157 / 4 / 153; 42 / 3 / 39 |
| four tiles | fin | 821 / 22 / 799 | 64 / 7 / 57 | 7 / 2 / 5 | 842 / 22 / 820; 79 / 7 / 72; 11 / 2 / 9 |
| four tiles | nm | 1063 / 26 / 1037 | 184 / 8 / 176 | 76 / 4 / 72 | 1086 / 26 / 1060; 199 / 8 / 191; 80 / 4 / 76 |

Every KNOT count equals e8, so every leftover that e9 cleared was a non-KNOT feature. Tables: `<scratch>/e2e9a/results/knot_table_e9.md` and `<scratch>/e2e8a/results/knot_table_e8.md`.

## Regressions and improvements by box scan

The scan uses a 13 px box with thresholds of 100 and 100. A regression is a feature ≥100 in e9 whose e8 box maximum is below 100 and more than 1.5× lower. An improvement is the same test with e8 and e9 swapped.

| tile | band | regressions fin / nm (vs e8) | regressions vs e8g | improvements fin / nm (vs e8) | switch at the improvements |
|---|---|---|---|---|---|
| o045 | F212N | 0 / 0 (craters 0) | 0 / 0 | 7 / 9 | 7 floor in fin; nm adds (7634, 2231) floor and (2612, 2415) guard |
| o045 | F480M | 0 / 0 (craters 0) | — | 0 / 0 | see note |
| o105 | F212N | 0 / 0 (craters 0) | 0 / 0 | 8 / 8 | all floor |
| o105 | F480M | 0 / 0 (craters 0) | — | 0 / 0 | — |
| o118 | F212N | 0 / 0 (craters 0) | — | 0 / 0 | site 10 (see sites) |
| o118 | F480M | 0 / 0 (craters 0) | — | 1 / 1 | site 11, floor |
| o130 | F212N | 0 / 0 (craters 0) | — | 0 / 0 | — |
| o130 | F480M | 0 / 0 (craters 0) | — | 0 / 0 | — |
| o138 | F212N | 0 / 0 (craters 0) | 0 / 0 | 4 / 4 | all floor |
| o138 | F480M | 0 / 0 (craters 0) | — | 0 / 0 | — |

- There is no regression of 100 or more, so nothing needed tracing to a switch.
- Each improvement is labelled with the rows that lie within the box:
  - floor: an e9 bright seed 0.2–0.75 px from the feature, plus a new vetted row 0.1–0.85 px from it;
  - guard: the e9 row equals an e8g-only row (o045 (2612, 2415): 0.02" from the e8g-only row, 0.09" from the e9 replaced row).
- **o045 F480M note.** The compare marks (1253, 1130) as cleared, from 422 to 0, in both renders.
  - Here the floor added a 6128 row 0.2 px from the feature, and the 3×3 maximum went from 433.2 to 36.6.
  - The scan does not count it. The 13 px box keeps a peak of 312 at (1248, 1129), 5 px west, which e8 already had at 318.
  - In the unmasked render the compare also clears (4020, 1943), 289 to 0, where the floor added a 2075 row. Its 3×3 maximum went from 298.9 to 207.3. The site is masked in the finalize render.

Largest improvements (masked finalize render, e8 → e9 box maximum):

- o105 (434, 3684): 358 → 22 (site 4);
- o045 (2511, 4439): 296 → 35;
- o138 (7366, 4240): 287 → 74 (site 12);
- o045 (2178, 3340): 234 → 51;
- o105 (3245, 3878): 209 → 21 (site 5).

The per-feature lists are in `<scratch>/e2e9a/results/<tile>_scan_<src>_<ref>_<band>.txt` and the `scan` lines of `rows_<tile>_<band>.txt`.

## Pair sites

3×3 maxima at the site pixel, with the nearest vetted rows:

| site | tile band (x, y) | e8 fin / e9 fin | e8 nm / e9 nm | e8 nearest vetted row (px, flux) | e9 nearest vetted rows | e9 bright seed |
|---|---|---|---|---|---|---|
| 4 | o105 F212N (434, 3684) | 365.8 / 22.3 | 365.8 / 22.3 | 2.5 px, 7359 | 0.68 px, 4620; 2.94 px, 5882 | 0.43 px |
| 5 | o105 F212N (3245, 3878) | 216.7 / 18.5 | 216.7 / 18.5 | 2.95 px, 4746 | 0.82 px, 2853; 3.35 px, 3884 | 0.27 px |
| 10 | o118 F212N (220, 4407) | 427.5 / 268.9 | 427.5 / 268.9 | 3.1 px, 7134 | 0.42 px, 3403; 3.1 px, 7134 | 0.42 px |
| 11 | o118 F480M (368, 334) | 258.9 / 13.9 | 258.9 / 13.9 | 3.06 px, 6818 | 0.84 px, 4309; 3.56 px, 5418 | 0.40 px |
| 12 | o138 F212N (7366, 4240) | 291.0 / 13.4 | 291.0 / 13.4 | 2.65 px, 6334 | 0.59 px, 3630; 2.88 px, 5458 | 0.61 px |

- At each site the floor added a bright seed within 0.27–0.61 px, and a vetted row followed at 0.42–0.84 px.
- In e8 the nearest bright seed was 521–2444 px away, so these sites had no seed at all before.
- Site 12 had never been run under the floor. It goes from 291.0 to 13.4.
- Site 10 is the only partial case.
  - Its 3×3 maximum drops from 427.5 to 268.9, and the 13×13 maximum is 349.4.
  - The compare classes it as cleared because the residual-to-data ratio fell below 0.7.
  - The 7134 neighbour 3.1 px away keeps its e8 fit, and the 3403 row was added beside it.
  - A residual of about 270 remains.
- Output: `<scratch>/e2e9a/results/sites.md`.

## Rows added and lost (vetted m7 tables, matched at 0.05")

| tile | band | e8 rows | e9 rows | added (floor / guard) | lost | bright seeds e8 → e9 | replaced rows e8 = e9 |
|---|---|---|---|---|---|---|---|
| o045 | F212N | 584464 | 584478 | 14 (11 / 3) | 0 | 45 → 60 | 11431 |
| o045 | F480M | 145442 | 145443 | 2 (2 / 0) | 1 | 4 → 10 | 1724 |
| o105 | F212N | 523579 | 523595 | 17 (12 / 5) | 1 | 40 → 55 | 10279 |
| o105 | F480M | 146356 | 146356 | 0 | 0 | 6 → 6 | 1669 |
| o118 | F212N | 298586 | 298591 | 5 (5 / 0) | 0 | 11 → 16 | 3376 |
| o118 | F480M | 140281 | 140282 | 1 (1 / 0) | 0 | 10 → 12 | 656 |
| o130 | F212N | 252609 | 252609 | 0 | 0 | 9 → 10 | 2822 |
| o130 | F480M | 140064 | 140065 | 1 (1 / 0) | 0 | 3 → 4 | 515 |
| o138 | F212N | 475046 | 475054 | 8 (6 / 2) | 0 | 30 → 36 | 4923 |
| o138 | F480M | 160082 | 160082 | 0 | 0 | 2 → 2 | 581 |
| **all** | F212N | | | **44 (34 / 10)** | **1** | 135 → 177 | |
| **all** | F480M | | | **4 (4 / 0)** | **1** | 25 → 34 | |

**Flux ranges.**
- The added floor rows have F212N fluxes from 643 to 4620 and F480M fluxes from 620 to 6128.
- The guard rows have fluxes from 421 to 1764. Each one equals (1 mas) an e8g-only row: 3 on o045, 5 on o105, 2 on o138, the same counts e8g had.

**Lost rows.** The two lost rows are both still in the raw m7 table; vetting drops them.

| | o105 F212N | o045 F480M |
|---|---|---|
| position | (266.6700515, −28.6412859) | (266.2146866, −29.0843674) |
| flux | 199.4 | 124.5 |
| qfit | 0.371 | 0.494 |
| where else it is lost | e8g also lacks it in the vetted table | — |
| neighbourhood | nearest floor site 829 px away; 40" from the nearest guard row | 0.71" (11 px) from the new 6128 floor row; refit at a shifted position |
| attribution | guard (mechanism not traced) | floor |
| residual at the row | 0 scan regressions in o105 F212N | 3×3 maximum 15.2 in e8, 20.8 in e9 |

**Other row notes.**
- Bright seeds lost to the exclusion: e8 has no bright seed that e9 lacks, on any tile (the "excl" sites are 0 everywhere).
- The replaced_saturated row counts are identical in e8 and e9 on every tile and band.
- Rows that moved by 1 mas–0.05": these are refits of neighbours. Each tile has a few (o045 F212N has 30 e9 rows not in e8 at 1 mas, against 14 added at 0.05").

## Runtime (sacct elapsed)

| tile | fan-out sum / max shard, e8 | fan-out sum / max shard, e9 | finalize e8 / e9 | post e8 / e9 |
|---|---|---|---|---|
| o045 | 35:01:12 / 4:59:19 | 26:41:46 / 3:49:44 | 2:15:41 / 2:16:05 | 15:02 / 14:41 |
| o105 | 26:46:52 / 4:23:11 | 16:56:17 / 2:17:15 | 2:07:00 / 2:07:21 | 23:58 / 13:01 |
| o118 | 9:49:01 / 1:27:40 | 9:51:22 / 1:26:23 | 1:35:00 / 1:30:57 | 12:54 / 12:42 |
| o130 | 8:53:23 / 1:16:44 | 8:57:11 / 1:18:12 | 1:28:41 / 3:06:34 | 10:23 / 11:46 |
| o138 | 13:26:48 / 1:52:25 | 13:05:11 / 1:50:15 | 1:52:51 / 1:57:00 | 13:00 / 13:00 |

**o118, o130, o138 fan-out.** The fan-out times agree within 3 %.

**o045 and o105 fan-out.** Both were 24–37 % faster in e9 (shard-hour sums).
- e9 fits a superset of e8's seeds, so the switches add work rather than remove it.
- I read the difference as node and file-system load. I did not trace it.

**o130 finalize: 3:06:34 against 1:28:41.** I read this as node or I/O load, for these reasons:
- It ran on c0710a; e8 ran on c0711a.
- The vetted table and both renders are identical to e8.
- One render step took 4224 s in e9 against 644 s in e8.

**Finalize on the other four tiles.** It is within 5 % of e8.

## Files

- `<scratch>/e2e9/RECIPE.md`: tree, environment, command line.
- `<scratch>/e2e9/jobs.txt`, `<scratch>/e2e9/logs/`, `<scratch>/e2e9/results/opt_<tile>_{crds_diff,sacct}.txt`.
- `<scratch>/e2e9a/results/`:
  - `<tile>_compare_<band>.{txt,json}`;
  - `<tile>_scan_*_<band>.txt`;
  - `rows_<tile>_<band>.{txt,json}`;
  - `sites.md`;
  - `knot_table_e9.md`, `knot_counts_e9.json`;
  - `runtimes_partial.txt` (e9 o045 post added above by hand).
