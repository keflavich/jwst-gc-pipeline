<!-- Excerpt of the diag12 working notes (<scratch>/diag12/RESULT.md, 2026-12-04), lines 373-726: the fraction-floor tests on o105 (pair7) and o118 (pair8). Scratch script names were replaced by descriptions. Paths starting with pair7/ or pair8/ are under <scratch>; their results are copied in ../pair7_o105/ and ../pair8_o118/. -->

## Item 1: pair floor test on o105 (unsubtracted-fraction floor 0.9 -> 0.7, `<scratch>/pair7/`)

**Switch.** The floor already exists as the CLI option `--manual-seed-round-bright-frac-min` (default 0.9; it acts in
`cataloging._build_i2d_augmented_seed`), so no code was added and no unit test was written. `<scratch>/wt_pair7` = wt_vetoneg_e7 ba0e5f41, detached,
unchanged (the render jobs check HEAD and a clean tree). The option takes one value for every band; it has no band-pair syntax.

**Arms** (`submit_pair7.sh`, environment `env_pair7.sh` = e2e7 opt recipe + vetoneg stack; snowball veto 0.05 in the finalize and the render only, as the veto arm "on"):
- **P**: o105 staged from the e2e7 opt plan (the scratch staging script, every entry verified), m7 fan-out (array 0-7) + finalize, `--manual-seed-round-bright-frac-min=0.7`.
- **X**: copy of the e2e7 opt o105 tree (fan-out products) + finalize only, floor at 0.9.
- Renders: masked (`vn`) and unmasked (`vnn`) re-renders of both bands with the vetoneg render environment (`render_pair7.sbatch`, `NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA=5` on F212N), scored with the veto kit (`score_pair7.sh`; whole-star leftovers resid/data > 0.7 & peak >= 50; craters depth > 50 & depth/model > 0.3).
- Analysis the scratch pair7 analysis script (subcommands seed, sites, deltas, newrows, support, changed, runtime); stamp sheet the scratch stamp-sheet script. Outputs in `<scratch>/pair7/results/`.

**Faithfulness.**
- X renders equal the vetoneg renders row by row: the leftover and crater lists of Xvn/onvn, Xvnn/onvnn (F212N) and Xvn/onvf, Xvnn/onvfn (F480M) hash-equal (4 of 4). So X is the faithful control, and the vetoneg render stands for floor 0.9.
- i2d seed tables: X equals e7 opt in all six (2 bands x merged, nrca, nrcb). P keeps every X row and adds only `seed_round_bright` rows: F212N merged +20 (40 -> 60), nrca +8, nrcb +12; F480M +0.
- Log lines (bright window, F212N merged / nrca / nrcb): at fraction >= 0.9 43 / 17 / 25 detections, 40 / 15 / 24 kept at ERR S/N >= 30; at >= 0.7 65 / 27 / 37, 60 / 23 / 36 kept. F480M: 7 / 4 / 3 at both floors (6 / 4 / 2 kept at S/N >= 100), so the 0.7 floor adds no F480M seed on o105.

**The 5 pair sites (diag12 group 1).**

| site | tile band (x, y) | X row(s) within 0.15" | P row(s) within 0.15" | residual 3x3-box max (half 3 px), X -> P, masked = unmasked |
|---|---|---|---|---|
| 4 | o105 F212N (434, 3684) | 7359 at 2.48 px | 5882 at 2.92 px; **4620 at 0.69 px** | 366 -> 22 |
| 5 | o105 F212N (3245, 3878) | 4746 at 2.92 px | 3884 at 3.32 px; **2853 at 0.78 px** | 217 -> 21 |
| 10 | o118 F212N (220, 4407) | not run (one-tile test); diag12 fraction 0.90 | | |
| 11 | o118 F480M (368, 334) | not run; diag12 fraction 0.71 | | |
| 12 | o138 F212N (7366, 4240) | not run; diag12 fraction 0.80 | | |

Both o105 sites clear. Sites 10-12 have diag12 fractions 0.71-0.90, so the 0.7 floor would pass them at this gate; whether they also pass the other gates under 0.7 on their own tiles is untested.

**Score deltas, o105** (counts at peak or depth >= 50 / 100 / 200 / 500):

| band, render | leftovers X (= vetoneg) | leftovers P | craters X | craters P |
|---|---|---|---|---|
| F212N masked | 472 / 49 / 6 / 0 | **461 / 39 / 4 / 0** | 10 / 0 / 0 / 0 | 10 / 0 / 0 / 0 |
| F212N unmasked | 597 / 113 / 34 / 12 | **586 / 103 / 30 / 10** | 86 / 79 / 39 / 14 | 86 / 79 / 39 / 14 |
| F480M masked | 49 / 2 / 0 / 0 | 49 / 2 / 0 / 0 | 0 | 0 |
| F480M unmasked | 199 / 133 / 126 / 99 | 199 / 133 / 126 / 99 | 20 / 18 / 12 / 8 | 20 / 18 / 12 / 8 |

- Gone in P (no P feature within 3 px): 11 masked F212N leftovers (358, 209, 165, 153, 148, 124, 115, 114, 113, 69, 66), each within 0.1-1.2 px of a gained row; the unmasked render also loses 2690 at (9239, 3286) and 959 at (9470, 2181), the two rows next to saturated hosts (masked in the masked render).
- Changed by > 10 % at a matched position: one leftover, (6029, 1389) 113 -> 75, 2.4 px from the 14th gained row (1523, at (6031, 1389)).
- New in P: no masked leftover; 2 unmasked leftovers, 127 at (9245, 3285) and 110 at (9244, 3282), 6.1 and 6.4 px from the gone 2690 leftover at (9239, 3286), next to the saturated host; X has 2698 in the same 6 px box, so they are what remains of that feature.
- New craters: 0 in all four renders; no crater changed by > 10 %.

**Rows added and lost** (vetted, match within 1 F212N px = 0.031"):
- F212N: P 523592, X 523579 (+13). 14 rows added, each within 0.8 px of a P bright-window seed; 1 row lost (flux 199, nmatch_good 4, at 266.670051 -28.641286, 829 px from any added row; cause not traced).
- F480M: P = X = 146356; no row added or lost.
- m8 merged table: N 523468 -> 523479, oksep 177859 -> 177871, cmd_default 118113 -> 118115.

| added row (x, y) | flux | flux/flux_err | host flux X -> P | host sep (px) | nmatch_good | F480M rows within 0.2" (flux, d_new / d_host ") |
|---|---|---|---|---|---|---|
| (9240, 3287) | 33715 | 271 | 51489 -> 51489, **replaced saturated** | 2.44 | 3 | 10867 (0.046 / 0.031) |
| (9470, 2181) | 11423 | 196 | 21939 -> 21939, **replaced saturated** | 2.51 | 4 | 5289 (0.063 / 0.015) |
| (434, 3685) site 4 | 4620 | 121 | 7359 -> 5882 | 2.01 | 2 | **300 (0.041 / 0.104)**, 1707 (0.062 / 0.005) |
| (3245, 3877) site 5 | 2853 | 99 | 4746 -> 3884 | 2.14 | 5 | 1776 (0.031 / 0.036) |
| (6433, 1020) | 2032 | 88 | 2836 -> 2308 | 2.25 | 4 | 870 (0.041 / 0.031) |
| (10819, 1743) | 1982 | 70 | 3614 -> 3054 | 2.24 | 2 | 792 (0.042 / 0.028) |
| (11387, 1148) | 1607 | 67 | 2687 -> 2321 | 2.35 | 2 | none |
| (10751, 1829) | 1552 | 79 | 1890 -> 1747 | 2.44 | 2 | 437 (0.033 / 0.043) |
| (6031, 1389) | 1523 | 79 | 1943 -> 1622 | 2.16 | 2 | 577 (0.061 / 0.008), 268 (0.095 / 0.163) |
| (10386, 4147) | 1485 | 67 | 2551 -> 2185 | 2.49 | 3 | 908 (0.035 / 0.046) |
| (8931, 1923) | 1367 | 69 | 4889 -> 4632 | 2.98 | 6 | 1265 (0.072 / 0.021) |
| (4405, 3514) | 1315 | 70 | 3534 -> 3184 | 2.42 | 1 | 967 (0.063 / 0.012) |
| (3960, 1972) | 985 | 58 | 2733 -> 2573 | 2.98 | 5 | 749 (0.069 / 0.025) |
| (7994, 573) | 751 | 38 | 3360 -> 3267 | 3.44 | 6 | 473 (0.074 / 0.034) |

(x, y): F212N mosaic pixel of the added row (world_to_pixel, rounded); host = brightest X row within 6 px.
- F480M support: the pairs are 0.063-0.107" apart, about 1-1.7 F480M px, below the F480M resolution, so a single F480M row per pair is the expected outcome for a real pair and for an artifact alike. One added row (site 4) has its own F480M row (300, 0.041" from it, 0.104" from the host); one more (6031, 1389) has an F480M row 0.095" away (0.163" from the host), too far to count. The other 12 have only the host's F480M row (or none).
- The two largest added rows sit 2.4-2.5 px from replaced-saturated hosts, at 65 % and 52 % of the host flux, with the host flux fixed by the satstar fit. A companion of a saturated star and a misfit of the satstar core leave the same residual, and this test cannot tell them apart. Both sites are masked in the masked render, so they change only the unmasked counts.
- On the other 12 the host flux drops 3-20 % and host + added row is 1.20-1.75x the X host flux.
- Stamp sheet `<scratch>/pair7/results/newrows_sheet.png` (data, X and P unmasked residuals, 31 px): every X residual has a positive peak at the added row and the P residual removes it; in the data stamps a second peak or elongation is visible by eye at most rows, and at (11387, 1148), (4405, 3514) and (3960, 1972) the companion is not distinct at the plotted stretch.

### Purity of the added seeds against an independent Brick visit

No Brick m7 run exists with the 0.7 floor, so the test is at seed level. the scratch Brick seed script runs the real
`cataloging._build_i2d_augmented_seed` of wt_pair7 (ba0e5f41) on each Brick band's m6 merged-catalog residual i2d minus its smoothed
background (the m7 detection image). The previous catalog is the band's own m6 vetted catalog; production m7 also holds cross-band positions,
so this emulation can add seeds that production would not. The bright window is the e2e7 opt recipe: |roundness| <= 1.5, ERR S/N >= 30 (SW) or
>= 100 (LW), prominence >= 50, width >= 0.6 PSF sigma. It runs at floor 0.9 and at 0.7, and records the unsubtracted fraction of every
detection that reaches the gate. Two directions, because 2221/o001 alone gave too few added seeds (36 in F182M, 2 in F410M, 0 in the other
four bands):

* 2221/o001 seeds (F182M F187N F212N; F405N F410M F466N) confirmed by 1182/o004 (A = F200W or F444W; B = any o004 catalog, plus the o004 F200W
  min_separation-0 daofind detections at ERR S/N >= 5);
* 1182/o004 seeds (F200W, F444W) confirmed by 2221/o001 (A = F182M + F212N or F410M; B = the six o001 catalogs).

Groups: **added** = bright-window seeds at fraction 0.7-0.9 (what the 0.7 floor adds); **default** = bright-window seeds at >= 0.9 (what the
window adds today); **pair ctl** = vetted rows of the seed visit that already sit 1.5-4 px from a vetted row of >= 2x their flux, inside the
10-90 % flux range of the band's added seeds (real faint pair members the catalogue has; their purity is the ceiling this test can show near a
bright host). Host = the brightest vetted row within 6 px. Confirmation = a row of the other visit within 60 mas. Chance = the same offset from
the host rotated by 60, 120, 240 and 300 deg, matched the same way, averaged per row. purity = (f - ch) / (1 - ch), se = sqrt(f (1 - f) / n) / (1 - ch),
f = matched fraction. Only rows within 1" of a row of the other visit's A catalogue count. Script the scratch purity script,
results `<scratch>/pair7/results/brick_purity.{md,json}` (the .md also lists every added seed).

Pooled over the four classes:

| group | n | A purity | B purity |
|---|---|---|---|
| pair ctl | 91594 | 0.55 ± 0.00 | 0.64 ± 0.00 |
| default (>= 0.9) | 74 | 0.52 ± 0.06 | 0.74 ± 0.06 |
| **added (0.7-0.9)** | 161 | **0.61 ± 0.04** | **0.79 ± 0.04** |
| added, fraction 0.7-0.8 | 96 | 0.64 ± 0.05 | 0.81 ± 0.05 |
| added, fraction 0.8-0.9 | 65 | 0.57 ± 0.07 | 0.76 ± 0.06 |
| added, d_host 0-2 px | 4 | chance A 0.88, B 1.00: no constraint | |
| added, d_host 2-3 px | 98 | 0.64 ± 0.05 | 0.83 ± 0.04 |
| added, d_host 3-4 px | 40 | 0.56 ± 0.08 | 0.74 ± 0.08 |
| added, d_host 4-6 px | 16 | 0.47 ± 0.13 | 0.59 ± 0.13 |
| added, d_host > 6 px | 3 | 1.00 (3/3, chance 0) | 1.00 |
| pair ctl, d_host < 3 px | 39994 | 0.59 ± 0.00 | 0.70 ± 0.00 |
| pair ctl, d_host >= 3 px | 51600 | 0.53 ± 0.00 | 0.60 ± 0.00 |

By class and ERR S/N of the seed (3x3 max of the detection image over ERR):

| class | group | n | A purity | B purity |
|---|---|---|---|---|
| SW (o001 F182M; F187N, F212N add none) | pair ctl | 14758 | 0.78 ± 0.00 | 0.92 ± 0.00 |
| | default | 25 | 0.18 ± 0.10 | 0.48 ± 0.15 |
| | added | 36 | 0.52 ± 0.09 | 0.93 ± 0.05 |
| | added, S/N 30-50 | 18 | 0.49 ± 0.13 | 1.00 ± 0.00 |
| | added, S/N 50-100 | 14 | 0.63 ± 0.13 | 0.91 ± 0.08 |
| | added, S/N >= 100 | 4 | 0.25 ± 0.22 | 0.71 ± 0.25 |
| SW4 (o004 F200W) | pair ctl | 55677 | 0.50 ± 0.00 | 0.51 ± 0.00 |
| | default | 45 | 0.73 ± 0.07 | 0.85 ± 0.06 |
| | added | 120 | 0.65 ± 0.05 | 0.75 ± 0.04 |
| | added, S/N 50-100 | 23 | 0.59 ± 0.11 | 0.80 ± 0.09 |
| | added, S/N >= 100 | 96 | 0.66 ± 0.05 | 0.73 ± 0.05 |
| LW (o001 F410M) | added | 2 | 0/2 A, 2/2 B | |
| LW4 (o004 F444W) | added | 3 | 2/3 A, 2/3 B | |

Reading. Pooled, the added seeds confirm at least as often as the seeds the window adds today (A 0.61 ± 0.04 vs 0.52 ± 0.06) and as often as
the faint pair members the catalogue already holds (0.55). Seeds at fraction 0.7-0.8 confirm as often as those at 0.8-0.9 (0.64 ± 0.05 vs
0.57 ± 0.07). Purity falls with distance from the host, from 0.64 ± 0.05 at 2-3 px to 0.47 ± 0.13 at 4-6 px; the pair controls fall less
(0.59 to 0.53). Within SW the added seeds confirm less often in A than the pair controls (0.52 ± 0.09 vs 0.78) and equally in B (0.93 vs 0.92);
within SW4 they confirm more often than the controls (0.65 vs 0.50). The S/N bins hold 4-96 seeds and show no monotonic trend. Limits: this
is seed level (m7 fits each seed, and the fit and the vetting gates can move or drop it); 120 of the 161 added seeds are F200W seeds of
1182/o004; the LW sample is 5 seeds; 2-sigma differences between groups are the smallest this sample resolves.
Runtime: the scratch Brick seed script 23.5 min for F182M, 0.5-2.1 min for each other band (jobs 53998661, 54000995); purity script 1.5 min (job 54001884).

Applied to the o105 rows: all 14 sit 2.0-3.4 px from their host, the range where the Brick seeds confirm at A 0.64 ± 0.05 (2-3 px, n = 98) and 0.56 ± 0.08 (3-4 px, n = 40). The Brick S/N is the seed's detection S/N (3x3 max over ERR) and the o105 column above is the fitted flux/flux_err, so the S/N bins do not map one to one. The Brick test does not split by host saturation; the two saturated-host rows of o105 have no Brick counterpart measurement.

**Runtime.**

| step | jobs | elapsed |
|---|---|---|
| P stage | 53997643 | 35 s |
| P m7 fan-out | 53997644_0-7 | 1.51-2.27 h per element, 16.5 node-h in all (e2e7 opt o105 fan-out 21.3 node-h; seed-pass S/O arms 17.9 / 16.7 node-h) |
| P finalize | 53997645 | 2.07 h (X 2.11 h, e2e7 opt 2.08 h) |
| X copy | 53997646 | 1.9 min |
| renders + scores | 54009990-93 (X), 54028844-47 (P) | F212N 9.0-9.6 min, F480M 3.2-3.5 min each |
| Brick seed emulation + purity | 53998661, 54000995, 54001884 | 23.5 min F182M, 0.5-2.1 min other bands, 1.5 min purity |

The fan-out sum of P lies within the spread of the three earlier o105 fan-outs (16.7-21.3 node-h), so no runtime cost of the 14 extra seeds is detectable. TotalCPU is not recorded by sacct on hpg-dev (reads 0).

**Summary.**
- On o105 the 0.7 floor adds 20 F212N merged seeds and no F480M seed. It yields 14 vetted F212N rows and loses 1 unrelated row.
- It clears both o105 pair sites (366 -> 22, 217 -> 21).
- Masked F212N leftovers drop 472 / 49 / 6 -> 461 / 39 / 4 (>= 50 / 100 / 200); unmasked 597 / 113 / 34 / 12 -> 586 / 103 / 30 / 10.
- No new crater, no new masked leftover, F480M unchanged.
- Brick seed-level purity of the added seeds (A 0.61 ± 0.04, B 0.79 ± 0.04, n = 161) is no lower than that of the seeds the window adds today (0.52 ± 0.06, 0.74 ± 0.06, n = 74).
- Two of the 14 rows sit next to saturated hosts and could be satstar misfits.

**Decisions for the user.**
1. PR or not, and its scope. The existing option covers both bands with one value. If the 0.7 floor goes into the recipe, there are two ways to do it:
   - set the existing CLI option (no code), which on o105 changes only F212N;
   - add band-pair syntax (`F212N=0.7,F480M=0.9`), matching the other seed switches.
2. Saturated hosts. Optionally exclude seeds within ~3 px of a replaced-saturated row. That would drop the 2 rows whose nature this test cannot settle; both are inside the masked area today.
3. Sites 10-12 (o118, o138) are untested. A one-tile run on o118 (sites 10 and 11, both bands) would test the F480M case (site 11, fraction 0.71). It costs about 16-21 node-h of fan-out plus 2 h of finalize, the same as this test.

**Files** (`<scratch>/pair7/`):
- `results/`: brick_purity.{md,json}, sites.json, deltas.json, newrows.json, support.json, newrows_sheet.png, brick_section.md.
- logs: `logs/pair7-an-*.log`.
- `jobs.txt`: all job ids.

## Item 1b: per-band fraction floor + satstar exclusion (PR #1413) and the o118 test (`<scratch>/pair8/`)

### Code: draft PR #1413

- https://github.com/keflavich/jwst-gc-pipeline/pull/1413, head `bright-seed-frac-perband` @ 32256c5c.
- Base `relaxed-bright-seeds` (#1376). origin/main (72337839) lacks the bright window, so #1376 is the lowest base that holds the option.
- (a) `--manual-seed-round-bright-frac-min` takes a plain number or `BAND=VALUE` pairs (`F212N=0.7,F480M=0.9`).
  - It uses the `band_option` parser and the `band_mopt` resolution, like `--manual-seed-round-bright-snr-min`.
  - The default stays 0.9. A plain number stores the same float as before.
  - The value is resolved before the try block, so a malformed value stops the run.
  - The seed table records `RBFRACMN`.
  - The route is the CLI, via the EXTRA_ARGS of `submit_cataloging_perframe_phase.sbatch`. None of the window options has an env route.
- (b) `--manual-seed-round-bright-satstar-excl-px N`: default 0 (off), recipe value 3.
  - It drops bright-window detections within N px of a `replaced_saturated` row of the band's own m6 vetted catalog (`_own[0]` at m7). The distance is the separation on the sky divided by the pixel scale of the detection co-add.
  - The band seed table has no `replaced_saturated` column, which is why the m6 vetted catalog is the reference.
  - The tight and loose windows are not affected.
  - With N > 0, a missing reference, or one without the column, drops the bright class.
  - The seed table records `RBSATEXC`.
  - Documented in `PHOTOMETRY_PIPELINE.md` (the section of the window options) and in the evidence README (new section "Fraction floor per band and the satstar exclusion").
- Tests:
  - unit (the seed-window unit tests of #1376/#1413 + `test_phase_seed_switches.py` + the band-option unit tests): 114 passed (job 54095123);
  - lints (`test_doc_code_references.py` + `test_manual_defaults_consistency.py`): 18 passed (job 54095122). That is 14 + 4; this base has 14 doc-reference tests, and the 19 counted elsewhere was on a later base;
  - on wt_pair8 (0819e954), the same unit files plus `test_manual_defaults_consistency.py`: 118 passed (job 54095168).
- CI: pytest passed at 32256c5c (52 m 53 s, run 47258571793).

### Exclusion alone on o105 (offline, N = 3; scratch exclusion script, job 54094778, `pair8/results/excl_o105.json`)

The bright-window seeds of the pair7 arms were measured against the `replaced_saturated` rows of the m6 vetted catalogs of the same run.

| arm, band, module | window seeds | within 3 px | distances (px) | vetted P rows those seeds made |
|---|---|---|---|---|
| P F212N merged | 60 | 5 | 2.78, 2.84, 2.89, 2.89, 2.89 | 33,715 and 11,423 |
| P F212N nrca | 23 | 1 | 2.89 | none |
| P F212N nrcb | 36 | 4 | 2.78–2.89 | 33,715 and 11,423 |
| P F480M merged / nrca / nrcb | 6 / 4 / 2 | 0 | | |
| X F212N merged / nrca / nrcb | 40 / 15 / 24 | 0 | | |
| X F480M merged / nrca / nrcb | 6 / 4 / 2 | 0 | | |

- At row level the exclusion removes the 2 rows (33,715 and 11,423) and nothing else.
- The other 12 added rows keep their seeds.
- 3 dropped merged seeds made no vetted row.
- The 5 dropped seeds lie 0.11–0.22 px inside the radius. The nearest kept seeds lie at 3.22–3.54 px and made no row. So the result depends on the 3 px choice.

### Brick purity of the window seeds with the exclusion (offline, N = 3; scratch exclusion-purity script, job 54095388, `pair8/results/brick_purity_excl.{md,json}`)

Method:
- The seeds and the match flags come from `pair7/results/brick_purity.json`.
- The exclusion reference is the seed visit's m6 vetted catalog of the band, rows with `replaced_saturated` True. Those rows are 1.1–1.5 % of the vetted rows; for example F182M o001 has 4,759 of 434,317.
- Pixel scale: that of the band's m6 merged-catalog residual i2d.
- purity = (f − c)/(1 − c), se = √(f(1 − f)/n)/(1 − c), as in Item 1.

| class | group | n all | purity A all | purity B all | excluded (matched A / B) | n kept | purity A kept | purity B kept |
|---|---|---|---|---|---|---|---|---|
| all | frac ≥ 0.9 | 74 | 0.52 ± 0.06 | 0.74 ± 0.06 | 8 (2 / 6) | 66 | 0.57 ± 0.07 | 0.75 ± 0.06 |
| all | frac 0.7–0.9 | 161 | 0.61 ± 0.04 | 0.79 ± 0.04 | 2 (1 / 1) | 159 | 0.61 ± 0.04 | 0.79 ± 0.04 |
| SW (o001 F182M F187N F212N) | frac ≥ 0.9 | 25 | 0.18 ± 0.10 | 0.48 ± 0.15 | 5 (1 / 3) | 20 | 0.22 ± 0.11 | 0.52 ± 0.16 |
| SW | frac 0.7–0.9 | 36 | 0.52 ± 0.09 | 0.93 ± 0.05 | 0 | 36 | 0.52 ± 0.09 | 0.93 ± 0.05 |
| SW4 (o004 F200W) | frac ≥ 0.9 | 45 | 0.73 ± 0.07 | 0.85 ± 0.06 | 1 (1 / 1) | 44 | 0.73 ± 0.07 | 0.85 ± 0.06 |
| SW4 | frac 0.7–0.9 | 120 | 0.65 ± 0.05 | 0.75 ± 0.04 | 1 (1 / 1) | 119 | 0.65 ± 0.05 | 0.75 ± 0.05 |
| LW + LW4 (o001 F405N F410M F466N; o004 F444W) | frac ≥ 0.9 | 4 | 0.20 ± 0.23 | 0.71 ± 0.25 | 2 (0 / 2) | 2 | 0.43 ± 0.40 | 0.43 ± 0.40 |
| LW + LW4 | frac 0.7–0.9 | 5 | 0.40 ± 0.22 | 0.75 ± 0.22 | 1 (0 / 0) | 4 | 0.50 ± 0.25 | 1.00 ± 0.00 |

- On the Brick the exclusion mostly removes seeds of the default window: 8 of 74 at frac ≥ 0.9 and 2 of 161 at 0.7–0.9.
  - 5 of the 8 are F182M o001 seeds at frac 0.997–1.000 with fluxes 2,037–35,605. Each lies 1.1–3.0 px from a replaced-saturated host, and in every case that host is the brightest vetted row within 6 px.
  - These are the seeds that look like satstar-core misfits.
  - The 10 excluded seeds match A in 3 of 10 and B in 7 of 10.
  - Kept default purity A rises 0.52 → 0.57 and B 0.74 → 0.75. Both changes are within one standard error, so the gain is not measured.
- The 0.7–0.9 group is almost unchanged: 2 of 161 excluded, and purity stays 0.61 / 0.79.
- LW: 9 seeds in all (F410M o001: 4; F444W o004: 5), 3 of them excluded. With n = 2–5 per cell the purities are not informative.
  - The 1.00 ± 0.00 is f = 1 with n = 4, where the binomial formula gives se = 0. It is not a measured precision.
  - Two LW seeds have a negative value in the `flux` column of the seed table (−1,814 and −7,616). Not traced.
- Distances: excluded at 1.12–2.96 px; the nearest kept at 3.06–3.13 px. As on o105, several seeds sit within 0.1–0.2 px of the 3 px radius.

### o118 test (P8 / X8): done

Setup:
- Tree wt_pair8 = ba0e5f41 + cherry-pick of 32256c5c = 0819e954 (clean pick).
- Recipe: as Item 1 (BASEARGS of pair7, env_pair8.sh = e2e7 common + opt, snowball veto 0.05 in finalize and render, fan-out without it).
- P8: the e2e7 opt plan of o118 (`plan_opt_o118.json`: 346 entries, 0 sources modified after the plan; 198 links, 148 copies, 0 wrong, 0 unplanned); m7 fan-out 0–7 + finalize; EXTRA_ARGS + `--manual-seed-round-bright-frac-min=F212N=0.7,F480M=0.7 --manual-seed-round-bright-satstar-excl-px=3`.
- X8: copy of `e2e7/opt/o118/gc-treasury` + finalize at the floor 0.9.
- Jobs: P stage 54095365, fan-out 54095366_[0-7], finalize 54095367; X copy 54095368, finalize 54095369.
- Renders (vn masked, vnn unmasked, both bands, snowball veto 0.05): P 54095480–83, X 54095484–87, submitted after the finalize jobs so the shared hpg-dev cap of 100 jobs was not reached.
- Analysis: the scratch pair8 analysis script (job 54114987; `pair8/results/{sites,deltas,newrows,support}.json`, log `pair8/logs/pair8-an-all_54114987.log`). Cutouts: the scratch site-10 cutout script (job 54115079).
- All 22 jobs COMPLETED.

#### X8 reproduces the reference

- The X seed tables equal the e7 opt seed tables of o118.
- The four X renders are pixel-equal to the vetoneg renders onvn / onvnn (F212N) and onvf / onvfn (F480M), and give the same counts. X8 is therefore the same reference the vetoneg work used.

#### Exclusion and seed counts (P fan-out logs)

| band, co-add | detections at frac ≥ 0.7 | pass the width test | pass the ERR S/N gate | dropped by the 3 px exclusion | `replaced_saturated` reference rows | P window seeds (X) |
|---|---|---|---|---|---|---|
| F212N merged | 20 | 18 | 16 (S/N ≥ 30) | 0 | 3,371 | 16 (11) |
| F480M merged | 18 | 14 | 13 (S/N ≥ 100) | 1 | 666 | 12 (10) |

- Per module (P − X window seeds): F212N nrca +3, nrcb +2; F480M nrca +1, nrcb +1. The exclusion dropped 1 F480M nrcb seed and no F212N or F480M nrca seed.
- Every X seed is also a P seed, so both dropped F480M seeds were 0.7–0.9 seeds. Their effect on the catalog was not measured, because no arm ran the floor without the exclusion on o118.

#### Sites 10 and 11

Residual values are 3×3 maxima of the residual i2d; the masked (vn) and unmasked (vnn) renders give the same values at both sites.

| site | X rows within 0.15″ | P rows within 0.15″ | residual X | residual P | status in P |
|---|---|---|---|---|---|
| 10: o118 F212N (220,4407) | 7,134 at 3.10 px (nmatch_good 1) | 7,134 at 3.10 px; new 3,403 at 0.40 px (nmatch_good 1) | 427 | 349 (box max, at (218,4406)) | partly cleared |
| 11: o118 F480M (368,334) | none | new 4,309 at 0.84 px (nmatch_good 2) | 259 | 15 | cleared |

Site 10 in detail (cutouts from job 54115079):
- At the site pixel the residual falls from 427 to 121.
- A residual of 349 remains at (218,4406), 2.2 px WSW. The same pixel was 377 in X, where it lay inside the site's leftover peak.
- The new row's core is slightly over-subtracted: −85 and −90 at (220,4406) and (221,4406), −67 at (220,4405).
- So one new row was fit where the residual shows two components. Whether a second seed would fit the WSW one was not tested.
- The leftover scan no longer lists the site, because the remaining peak fails the whole-star rule. Its residual/data ratio is (349 − 4.7)/(588 − 4.7) ≈ 0.59 < 0.7, with 588 the data 3×3 maximum there and 4.7 the block background of the X record. That background is assumed equal in P (same 64 px block; P adds one row in it).
- In the leftover counts below the site therefore moves out of the ≥ 200 bin. Its residual is still 349.

Site 11: in X the nearest row is 6,818, 0.143″ from the new P row 4,309 and outside the 0.15″ site radius as measured from the site pixel. In P that row is replaced by two rows (5,418 and 4,309; see the F480M rows below), and the residual box falls to 15.

#### Scores (leftovers ≥ 50 / 100 / 200 / 500; craters ≥ 50 / 100 / 200 / 500)

| band, render | X leftovers | P leftovers | X craters | P craters |
|---|---|---|---|---|
| F212N masked (vn) | 79 / 16 / 4 / 1 | 74 / 15 / 3 / 1 | 5 / 2 / 0 / 0 | 5 / 2 / 0 / 0 |
| F212N unmasked (vnn) | 94 / 18 / 7 / 3 | 89 / 17 / 6 / 3 | 51 / 39 / 23 / 2 | 51 / 39 / 23 / 2 |
| F480M masked (vn) | 44 / 6 / 1 / 0 | 43 / 5 / 0 / 0 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
| F480M unmasked (vnn) | 111 / 63 / 51 / 45 | 110 / 62 / 50 / 45 | 5 / 4 / 4 / 3 | 5 / 4 / 4 / 3 |

- No new leftover and no new crater in P, in either band or render.
- No matched leftover or crater changed by more than 10 %.
- Leftovers gone in P (same in both renders):

| band | position | X residual | P residual | P row that did it |
|---|---|---|---|---|
| F212N | (220,4407) | 423 | 349 at 2.2 px (see site 10) | 3,403 |
| F212N | (7825,1833) | 81 | 13 | 994 |
| F212N | (3534,3444) | 60 | 12 | 759 |
| F212N | (1937,2214) | 59 | 9 | 690 |
| F212N | (8431,673) | 50 | 28 | 643 |
| F480M | (368,334) | 253 | 19 | 4,309 |

(The leftover list reports the scan peak; 423 vs the 3×3 box max of 427 in the site table is the background subtraction of the scan.)

#### Vetted rows

F212N: 298,586 → 298,591, 5 added and 0 lost.
- The 5 added rows have fluxes 3,403 / 994 / 759 / 690 / 643 and S/N 36–92. Each lies within 0.41 px of a P window seed.
- Their nearest older rows ("hosts") lie 2.37–4.39 px away, with fluxes 844–7,134.
- No new row and no host is `is_saturated` or `replaced_saturated`.
- Host fluxes drop 0–17.5 %: 2,599 → 2,408 (7.3 %), 844 → 696 (17.5 %), 3,013 → 3,000 (0.4 %); 7,134 and 2,096 are unchanged at the printed precision.
- So the new rows add flux more than they take it from the hosts: (new + host in P) / host in X = 1.21–1.64 (1.48 at site 10).
- F480M counterparts: each of the 5 new rows has an F480M row within 0.13″.
  - For 4 of them (3,403, 994, 759, 643) the only such F480M row (1,035 / 762 / 588 / 2,030) lies 0.077–0.126″ from the new row and 0.009–0.034″ from the host. It is the host's counterpart.
  - For the fifth (690) an F480M row of 170 lies 0.005″ from the new row and 0.069″ from the host, a separate counterpart; a second F480M row (121) sits 0.018″ from the host.
  - So 1 of the 5 new F212N rows has its own F480M counterpart.

F480M: 140,281 → 140,282, 2 added and 1 lost.
- Lost: the X row of flux 6,818 (nmatch_good 2).
- Added: 5,418 (S/N 584) 0.032″ from the old position, and 4,309 (S/N 560) 0.143″ from it. Their sum is 9,727, 1.43 × the old flux.
- Both new rows match F212N rows within 0.004″ (F212N rows 32,283 and 18,109).
- 4,309 lies 0.030″ from a P window seed; 5,418 lies 0.204″ from the nearest one.
- This reads as a blend that the X fit held as one row and P split into two, with an F212N counterpart for each. It was not checked further.

#### Runtime

- P fan-out: 8 shards of 2 CPUs, 0:48:06–1:29:29 each, 36,591 s = 10.16 shard-h in total (20.3 CPU-h). P finalize 1:38:25.
- X finalize (on the copied fan-out) 1:34:07.
- Renders: P F212N 8:19 / 7:56, F480M 2:37 / 2:32; X F212N 10:28 / 9:27, F480M 2:35 / 2:29.
- For scale: the e7 opt fan-out of o118 (jobs 53122926) took 13.32 shard-h on an older tree and other nodes. The difference is not a cost or a gain of the switch.

#### Brick purity of the seeds that pass the exclusion

See the table in the previous subsection. Split by band: SW kept at frac 0.7–0.9 has 36 seeds, purity A 0.52 ± 0.09, B 0.93 ± 0.05; LW kept at 0.7–0.9 has 4 seeds, which is too few to measure purity.

#### Summary of o118

- Floor 0.7 in both bands + 3 px exclusion: F212N gained 5 rows, lost 0; F480M gained 2, lost 1 (one blend split).
- Site 11 is cleared (259 → 15).
- Site 10 is partly cleared: 427 → 121 at the site pixel, 349 left 2.2 px away. It leaves the leftover list only because the residual/data ratio drops below 0.7.
- Masked leftovers: F212N ≥ 50 79 → 74, ≥ 200 4 → 3; F480M ≥ 50 44 → 43, ≥ 200 1 → 0.
- Craters unchanged; no new leftover or crater.
- The exclusion dropped 2 F480M seeds (merged 1, nrcb 1) and no F212N seed on o118. On o105 it drops exactly rows 33,715 and 11,423.
