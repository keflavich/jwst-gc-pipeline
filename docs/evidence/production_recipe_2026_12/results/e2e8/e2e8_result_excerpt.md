<!-- Excerpt of the e2e8 working notes (<scratch>/e2e8/RESULT.md, 2026-12-03), lines 1-110 and 306-347, copied for the production recipe evidence. -->
# e2e8: full-recipe run, opt arm, five gc-treasury 10678 tiles (2026-12-03)

Task: run the e7 recipe plus every switch adopted on 2026-12-02/03 (per-band footprint-mask
KFAC, snowball veto with restored-row test, flag_near_saturated skip and per-frame model
exclusion, mask exclusion of vetoed rows, Fix A) on o045/o105/o118/o130/o138, F212N and
F480M, opt arm only. Score against e7 opt (four tiles) and against the o045 runs of the
earlier e2e o045 stack (opt2 and the control ctl6).

## Tree and environment

- Tree `<scratch>/wt_e2e8`, local branch `e2e8-integration-local`, HEAD `af8c0d24`
  (not pushed). Base `ac6393dc` (wt_e2e7), then: `669cfc19` veto, `4ba11f32` restored-row
  test + flag_near_saturated skip, `0b9ebcb2` mask exclusion of vetoed rows, `cb24f8a1`
  per-frame model exclusion, `ba0e5f41` Fix A, `af8c0d24` per-band KFAC (cherry-pick of
  #1406 ba523d97). Every log line `pipe-root` shows `af8c0d24`.
- Unit tests: pytest_one job 53993877, 11 files, passed.
- Env: `<scratch>/e2e8/env_common8.sh` + `env_opt8.sh` = e7 env files plus
  `MERGEDCAT_FOOTPRINT_MASK_KFAC=F212N=4,F480M=3`, `NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA=5`,
  `NEGATIVE_PIXEL_MASK_SATURATED_FILTERS=F212N`, `SATSTAR_SNOWBALL_VETO_FRAC=0.05`. The
  production hand-off settings (`DAOPHOT_HANDOFF_PEAK_MIN_AREA=50`,
  `DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM=1.5`) and every e7 recipe switch are kept.
  One-page diff: `<scratch>/e2e8/RECIPE.md` (raw diff `envdiff_e7_e8.txt`).

## Jobs (all COMPLETED, exit 0:0)

| tile | fan-out array (8 tasks) | elapsed range | finalize | elapsed | post | elapsed |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| o045 | 53994244 | 2:50-4:59 | 53994252 | 2:15:41 | 53994266 | 0:15:02 |
| o105 | 53994267 | 1:49-4:23 | 53994268 | 2:07:00 | 53994269 | 0:23:58 |
| o118 | 53994270 | 0:46-1:28 | 53994271 | 1:35:00 | 53994272 | 0:12:54 |
| o130 | 53994273 | 0:43-1:17 | 53994274 | 1:28:41 | 53994275 | 0:10:23 |
| o138 | 53994289 | 1:15-1:52 | 53994290 | 1:52:51 | 53994291 | 0:13:00 |

Also: stage 53993878; knot flags e7 53999612, e8 54046707; analysis 54024590 (o118/o130/o138),
54046706 (o105/o045); o045 probe 54047236. All IDs in `<scratch>/e2e8/jobs.txt`.

## Switch log checks against the replays

| check | o105 | o118 | o130 | o138 | o045 (no replay) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| F212N satstar rows vetoed (replay) | 96 (96) | 41 (41) | 58 (58) | 94 (94) | 143 |
| F480M satstar rows vetoed (replay) | 6 (6) | 2 (2) | 3 (3) | 1 (1) | 4 |
| F212N restored DAO rows, max per line (replay) | 34 (34) | 9 (9) | 14 (14) | 24 (24) | 54 |
| F480M restored DAO rows, max (replay) | 4 (4) | 0 (0) | 2 (2) | 1 (1), 1 dropped | 2 |
| Fix A merged frame: px below -5 ERR, frames | 209, 25/48 | 317, 24/48 | 351, 35/48 (= replay) | 194, 21/48 | 250, 27/48 |
| KFAC line (F212N 4, F480M 3) | yes | yes | yes | yes | yes |
| footprint mask leaves vetoed rows out | yes | yes | yes | yes | yes |

Fix A logs in the finalize render only; the fan-out logs have no Fix A line, as expected.
Only o130 had a Fix A merged-frame replay count to compare against.

## Effects against the replays and the template study

- **Fix A crater clears** (unmasked F212N, e7nm -> e8nm crater depth): all five cleared.
  o105 (5103,3567) 571 -> -5; o118 (3861,3868) 156 -> -2; o118 (10023,2004) 205 -> 0;
  o130 (5820,3138) 170 -> 1; o138 (2993,2214) 448 -> 20.
- **F212N veto + Fix A, unmasked:** four-tile e8nm equals the stacked Fix A + veto replay
  row for row. Big craters >=50/200/500: 322/112/34 -> 235/91/26.
- **F480M K=3:** masked area (e7 K=4 -> e8 K=3; template-study prediction in brackets)
  o105 23.327 -> 15.564 % (15.578), o118 11.425 -> 7.805 % (7.808), o130 8.360 -> 5.879 %
  (5.889), o138 10.188 -> 6.980 % (6.985). Saved 7.76/3.62/2.48/3.21 pp. Four-tile masked
  F480M leftovers >=50 186 -> 194 and big craters >=50 0 -> 1 (o105 (667,775), depth 52):
  both equal the K=3 render test.
- **F212N masked area** drops slightly because vetoed rows are left out of the mask:
  o105 13.783 -> 13.735 %, o118 5.458 -> 5.434 %, o130 4.543 -> 4.506 %, o138 7.805 -> 7.755 %.
  o045 e8: F212N 15.599 %, F480M 16.055 %.

## Regressions >=100 at a site, and their causes

Box scans: every e8fin:e7fin and e8nm:e7nm scan, both bands, four tiles: **0 regressions
>=100**. o045 masked scans (e8fin against opt2fin and ctl6fin): **0**. o045 unmasked F212N
(e8nm against opt2nm and ctl6fin): **2**, both inside the K=4 footprint mask (all 81 pixels
of the 9x9 box are NaN in e8fin). o045 F480M e8nm against opt2nm: the match-based compare
lists 2 new craters >=200, the box scan finds 0 regressions.

The o045 references come from an older tree (e2e2 run 2, 2026-11-25) and env, so o045
differences mix the e5/e7 recipe changes with the e8 switches. There is no o045 e7 run.

1. **Leftover (2612,2415), F212N unmasked: resid max 146 in e8nm, 7 in opt2nm, 7 in ctl6fin.**
   A real star (flux ~1800 in exposures 2-4) has no row in e8. Chain:
   - The fan-out per-frame catalogs agree in exposures 2-4 (the real star at 0.022" with
     flux 1775-1831, and a faint core row at 0.084" with flux 10-67). In exposure 1 (nrca1),
     where a single-exposure satstar (flux 1.14e4, not vetoed: 3 other covering exposures,
     none saturated there) sits 0.066" from the real star, e8 has an extra DAO row for the
     real star (flux 797); opt2 has none. The seed lists near the site are identical
     (both trees seed 0.022" and 0.084"), so the extra row comes from the exposure-1 fit or
     its near-saturation filtering.
   - Merge: with the exposure-1 row, the real-star group has nmatch 4 (flux 1765), and the
     core group (nmatch 3, flux ~16) is absent from the e8 merged catalog.
   - replace_saturated: in e8 the satstar replaces the real star's row
     (`satstar_match_sep` 0.066", `satstar_dao_flux` 1765). In opt2 it replaces the core row
     (`satstar_match_sep` 0.004", `satstar_dao_flux` 16) and the real star keeps its row
     (flux 1792). The real star's light is then unmodelled in e8.
   - Cause: #1394 (`NEARSAT_CONTINUOUS_DIST=1`) adds the exposure-1 row; the merge and
     the replacement then lose the real star. The one-frame replays below establish this.
     None of the e8 switches is involved.
2. **Crater (788,2389), F212N unmasked: depth 163 in e8nm, 87 in opt2nm and ctl6fin.**
   **Accepted by the user (2026-12-03 g) as a known #1395 effect, unmasked only** (all 81
   pixels of the box are NaN in the masked render).
   - Per-frame rows are identical in both trees: exposure 5 flux 3111 at 0.013" (23 of 25
     box pixels fitted), exposure 6 flux 1448 at 0.094" (10 of 25 = 0.40). A 3.6e5 satstar
     sits 0.285" away.
   - Merge: opt2 averages both (flux 2051 at 0.053"); e8 leaves the exposure-6 row out of
     the average because it fitted less than 0.5 of its box (flux 3156 at 0.013", `std_ra`
     masked, `nmatch_good` 2). Finalize log: `MERGE_PARTIAL_BOX_FRAC_MIN=0.5
     MERGE_PARTIAL_BOX_ZMAX=3: left N row(s) ... out of the averages`.
   - Cause: the e7 recipe's merge partial-box rule (#1395). The larger flux deepens an
     over-subtraction that already existed (87). This is not an e8 switch; the e7 four-tile
     runs carry the same rule.


[... lines 111-305 of the source left out ...]
  rises by 3 for 5 restored rows (not traced).

**o045 (2612,2415):** unmasked leftover 139 MJy/sr in e8 (class SATSTAR_NEAR) -> cleared in
e8g (box max 8 in the regression scan; peak pixel (2612,2416) 145.9 -> -3.6; 13 px box
146/-45 -> 11/-9). Masked render: inside the K=4 mask in both runs.

**Scores, F212N, e8 -> e8g** (leftovers ≥50/≥100/≥200/≥500/≥1000; craters ≥50/≥200/≥500):

| tile | render | e8 | e8g |
| :--- | :--- | :--- | :--- |
| o045 | fin | 662/77/9/0/0; 9/0/0 | 662/77/9/0/0; 9/0/0 |
| o045 | nm | 816/157/42/21/14; 115/51/12 | 814/156/42/21/14; 115/51/12 |
| o105 | fin | 472/49/6/0/0; 10/0/0 | same |
| o105 | nm | 597/113/34/12/7; 86/39/14 | 596/113/34/12/7; same |
| o138 | fin | 241/13/1/0/0; 8/0/0 | same |
| o138 | nm | 326/56/28/20/13; 75/23/8 | 325/56/28/20/13; same |
| four tiles (o105, o118, o130, o138) | fin | 842/79/11/1/0; 28/0/0 | 842/79/11/1/0; 28/0/0 |
| four tiles | nm | 1086/199/80/39/23; 235/91/26 | 1084/199/80/39/23; 235/91/26 |

o118 and o130 were not replayed; their e8 values enter the four-tile sums. The census lists no
pair there, but the census misses pairs whose row the dedup deletes (rows 9-10), so a replay
of those two tiles could still add a guarded pair.

- **New features ≥100:** none. Regression scans (13 px box, 100/100) both directions, fin and
  nm, three tiles: 0 regressions; 1 improvement (o045 (2612,2415) 139 -> 8). Craters ≥50
  unchanged in count and listing.
- **Other change:** o105 (3555,3109), a daophot row of flux 199 (`nmatch` 6, identical in both
  raw tables, about 40" from the nearest guarded pair) is in the e8 vetted table and not in the
  e8g one. The vetting calibrates on whole-table statistics, which the 5 restored rows shift
  (qfit-bound refusals 12197 -> 12199, phantom-veto C_ref 0.4223 -> 0.4221, extended-emission
  filter output 263397 -> 263401); which test drops this row was not pinned. Residual at the
  peak pixel 6.7 -> 24.2 MJy/sr (fin and nm), below the 50 leftover floor; no score changes.
- **Grids:** masked max |e8g - e8| 0.30 (o045), 17.5 (o105, the row above), 0.26 (o138) MJy/sr;
  unmasked 150 / 96 / 64, at the D positions (and the o105 row above). NaN masks identical. F480M tables and grids
  identical (max |A-B| 0).
- **Runtime:** finalize 2:35:32 / 2:11:05 / 2:01:08 (e8: 2:15:41 / 2:07:00 / 1:52:51), post
  0:10:05 / 0:09:44 / 0:18:45 (e8: 0:15:02 / 0:23:58 / 0:13:00), copies 1:33 / 2:04 / 1:28.
  The e8g jobs ran on c0710a / c0711a / c0712a, the e8 finalizes all on c0712a; the guard is
  one vector operation per call and was not timed separately; the differences of -14 to
  +20 min are attributed to node and load without a measurement.
- **CRDS:** cache files unchanged during the e8g jobs (`results/opt_<tile>_crds_diff.txt`).

