# Production recipe, 2026-12: m7 residual cleanup for F212N and F480M

This folder records the m7 cataloging recipe adopted on 2026-12-04 for the gc-treasury
10678 tiles in F212N and F480M. It is the e2e7 recipe, plus the switches of the e2e8 run
(per-band footprint-mask K, snowball veto, SATURATED negative-pixel mask "Fix A"), plus the
per-band fraction floor of the bright seed window with a 3 px satstar exclusion (#1413), plus the
single-exposure guard of the `replace_saturated` second pass (guard A, #1414). On 2026-12-11
the F212N companion keep floor was lowered from 50 to 40 (section 3.11). On 2026-12-12 the
same-frame split of the frame merge (#1456) was added, with a least number of 2 matched frames
(section 3.12).

Every switch is opt-in and lives in an open draft PR. This PR changes no code. It records:
- the values;
- the PRs that hold them, and an order to merge them;
- the runs that measured them;
- the sites that remain and were accepted.

The merges, and the conflict resolutions they need, stay with the maintainer.

Summary:
- **Recipe.** 10 command-line options and 37 environment switches (section 1); 4 of the options and 7 of the
  switches are already on main.
- **PRs.** The recipe needs 26 open draft PRs.
  - A trial merge of their heads onto origin/main 72337839, in the order of section 2, merges 20 cleanly and conflicts on 6: #1367, #1408, #1371, #1394, #1410, #1414.
  - The code of all 26, with the conflicts resolved, is on the branch `recipe-2026-12-reference` @ 77160018 (no PR).
- **Four tiles, masked render** (o105, o118, o130, o138; sums; e2e8 against the production render):
  - F212N: whole-star leftovers ≥100 MJy/sr 702 → 79; big craters ≥50 MJy/sr 1382 → 28.
  - F480M: leftovers ≥100 MJy/sr 518 → 17; craters ≥50 MJy/sr 163 → 1.
- **Fraction floor 0.7** (one tile each):
  - o105, floor without the exclusion: masked F212N leftovers ≥100 MJy/sr 49 → 39.
  - o118, floor with the exclusion: masked F212N 16 → 15 and masked F480M 6 → 5.
  - Neither run adds a leftover or a crater.
- **Guard A replay** (finalize only, o045, o105, o138): it clears the unmasked F212N leftover at o045 (2612,2415), with a box max of 139 → 8 MJy/sr. It adds no feature ≥100 MJy/sr (section 3.9).
- **Whole recipe, e9** (section 3.10). The recipe was run end-to-end once, on `recipe-2026-12-reference` @ 77160018, over five tiles (o045, o105, o118, o130, o138). Against e2e8, with leftovers counted at ≥50 / 100 / 200 / 500 / 1000 MJy/sr:
  - four-tile masked F212N leftovers 842 / 79 / 11 / 1 / 0 → 821 / 64 / 7 / 1 / 0; o045 masked F212N 662 / 77 / 9 / 0 / 0 → 652 / 69 / 7 / 0 / 0;
  - masked F480M leftovers, four tiles 194 / 17 / 1 / 0 / 0 → 193 / 16 / 0 / 0 / 0, o045 56 / 6 / 2 / 0 / 0 → 55 / 5 / 1 / 0 / 0;
  - crater counts unchanged in both bands, both renders and all five tiles;
  - the box scans find 0 regressions ≥100 MJy/sr against e2e8 (5 tiles × 2 bands × 2 renders) and against the guard A replay (3 tiles, F212N, 2 renders);
  - two faint vetted rows are lost, listed under "Known side effects" in section 3.10.
- **Tile outside the tuning set, o079** (section 3.13; recipe at e5db3f2e against the production render):
  - masked F212N leftovers ≥100 MJy/sr 250 → 19, big craters ≥50 MJy/sr 433 → 3; masked F480M 220 → 7 and 79 → 0;
  - unmasked F212N 250 → 60 and 433 → 53; unmasked F480M 220 → 147 and 79 → 40;
  - 0 box-scan regressions; the unmasked renders have deeper dips than production inside the regions the mask covers.
- **Decided 2026-12-04** (section 5): guard A stays opt-in, off in code (#1414 unchanged) and set to `1` by the recipe. This PR is ready for review; the 26 code PRs stay draft.

Paths under `<scratch>` are the working directories of the runs; they are outside the repository.
Every number below comes from a file under `results/` in this folder; the file is named
next to each table.

## 1. The recipe

### 1.1 Command-line options

The m7 fan-out and finalize jobs take these through `EXTRA_ARGS` of
`scripts/reduction/submit_cataloging_perframe_phase.sbatch`. None of them has an
environment route.

| option | value | PR that introduces it | on main (72337839) |
|---|---|---|---|
| `--manual-ext-star-prom-robust-min` | `-1` | | yes |
| `--residual-bg-median-size` | `0` | | yes |
| `--residual-bg-satstar-mask-fwhm` | `3.75` | | yes |
| `--manual-seed-round-loose-max` | `-1` | | yes |
| `--manual-m7-seed-own-band-companion-keep-snr` | `F212N=40,F480M=0` | #1377 | no |
| `--manual-m7-seed-own-band-companion-keep-fwhm` | `1.5` | #1377 | no |
| `--manual-seed-round-bright-max` | `1.5` | #1376 | no |
| `--manual-seed-round-bright-snr-min` | `F212N=30,F480M=100` | #1376 | no |
| `--manual-seed-round-bright-frac-min` | `F212N=0.7,F480M=0.7` | #1376 (one value for all bands), #1413 (band pairs) | no |
| `--manual-seed-round-bright-satstar-excl-px` | `3` | #1413 | no |

Notes:
- The F212N companion keep floor is 40 since 2026-12-11 (section 3.11). The runs of sections 3.2 to 3.10 used 50.
- The keep radius `1.5` is also the default at the head of #1377 (commit 39cfac28). The integration branch `residual-recipe-integration` carries that commit since 2026-12-11.
  - The trees that ran e2e7 and e2e8 carry the older default, 1.75.
  - The recipe passes 1.5 explicitly, so both give the same value.
- The code defaults of the two #1413 options stay at 0.9 and 0 (off).

Sources: `results/env/e8_opt_o105.txt` (first eight options),
`results/env/pair8_P_fanout_o118.txt` (all ten) and `results/env/e9_opt_<tile>.txt` (all ten, e9). "PR that introduces it" and "on main" come from
`results/merge/scan_prs.txt`; section 6 says how that file is made.

### 1.2 Environment switches

| variable | value | PR that introduces it | acts in |
|---|---|---|---|
| `SATSTAR_OPTIN_FILTERS` | `F480M` | on main | satstar fit |
| `SATSTAR_ZF_KEEP_FINITE` | `1` | on main | satstar fit |
| `SATSTAR_OBS_PK_FROM_CRF` | `1` | on main | satstar fit |
| `SATSTAR_QFIT_LOCAL_GATE` | `1` | on main | satstar fit |
| `SATSTAR_FITTER_MAXITERS` | `1000` | #1371 | satstar fit |
| `SATSTAR_EDGE_POS_BOUND` | `12` | #1371 | satstar fit |
| `SATSTAR_SIDELOBE_MASK_FRAC_MIN` | `0.5` | #1369 (base #1368) | satstar fit |
| `SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN` | `0.2` | #1360 | satstar second pass |
| `SATSTAR_DAO_RESTORE_FRAC_MIN` | `0.8` | #1362 | satstar replacement |
| `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD` | `1` | #1414 (guard A, base main) | satstar replacement, second pass of `replace_saturated` |
| `SATSTAR_SNOWBALL_VETO_FRAC` | `0.05` | #1410; #1411 adds the footprint-mask exclusion and the per-frame model exclusion | finalize merge, render, footprint mask |
| `DAOPHOT_HANDOFF_FILTERS` | `F480M` | on main | daophot hand-off |
| `DAOPHOT_HANDOFF_PEAK_MIN_AREA` | `50` | on main | daophot hand-off |
| `DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM` | `1.5` | on main | daophot hand-off |
| `DAOPHOT_DEDUP_NONPOSITIVE` | `1` | #1366 | post-fit dedup |
| `NEARSAT_CONTINUOUS_DIST` | `1` | #1394 | near-saturation filter |
| `SINGLE_EXPOSURE_EVENT_MASK` | `1` | #1360 | per-frame pixel mask |
| `SINGLE_EXPOSURE_EVENT_RAMP` | `1` | #1367 | per-frame pixel mask |
| `NEGATIVE_PIXEL_MASK_NSIGMA` | `50` | #1360 | per-frame pixel mask |
| `NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA` | `5` | #1408 (Fix A) | per-frame residual DQ of the render |
| `NEGATIVE_PIXEL_MASK_SATURATED_FILTERS` | `F212N` | #1408 (Fix A) | as above |
| `POSITIVE_SPIKE_MASK_MIN_EXCESS` | `300` | #1374 | per-frame pixel mask |
| `POSITIVE_SPIKE_MASK_MAX_UNUSABLE` | `1` | #1392 | per-frame pixel mask |
| `MERGE_ROW_RESID_SUPPORT_MIN` | `0.3` | #1360 | catalog merge |
| `MERGE_PAIR_RESCUE_RATIO` | `3` | #1365 | catalog merge |
| `MERGE_PAIR_RESCUE_FLUX_MIN` | `500` | #1365 | catalog merge |
| `MERGE_PARTIAL_BOX_FRAC_MIN` | `0.5` | #1395 | catalog merge |
| `MERGE_PARTIAL_BOX_ZMAX` | `3` | #1395 | catalog merge |
| `MERGE_SAME_FRAME_SPLIT` | `1` | #1456 (since 2026-12-12) | catalog merge |
| `MERGE_SAME_FRAME_SPLIT_NMATCH_MIN` | `2` | #1456 (since 2026-12-12) | catalog merge |
| `MERGEDCAT_FOOTPRINT_MASK_KFAC` | `F212N=4,F480M=3` | #1361 (one value), #1406 (band pairs) | footprint mask of the residual render |
| `MERGEDCAT_FOOTPRINT_MASK_MARGIN_PX` | `2` | #1361 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_RING_FLUX_MIN` | `1e6` | #1364 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_RING_RADIUS_PX` | `25` | #1364 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_REJECTED` | `1` | #1370 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_DQSAT_PX` | `4` | #1372 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_EDGE_PX` | `8` | #1373 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_RING2_FLUX_MIN` | `3e4` | #1375 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_RING2_RADIUS_PX` | `8` | #1375 | footprint mask |

The two `MERGE_SAME_FRAME_SPLIT` rows came after e9; the runs of sections 3.2 to 3.11 leave the
rule off. The recipe file `jwst_gc_pipeline/recipes/gc_treasury_nircam_residual.yaml` also sets
four switches that this table does not list: `MERGEDCAT_FOOTPRINT_MASK_UNFIT_REJECTED` and its
`_FLUX_MIN` and `_RADIUS_ARCSEC` values (#1418), and `STATIC_HOT_PIXEL_MASK` (#1419).
`SATURATED_PIXEL_HANDLING.md` describes them.

Run environment of the same jobs (paths and run settings):
- `CRDS_PATH=/orange/adamginsburg/jwst/crds` and `CRDS_READONLY_CACHE=1` (on main).
- `PSF_EPSF_CORE_DIR=/blue/adamginsburg/adamginsburg/repos/epsfs` (on main).
- `GC_ALLOW_DEV=1`.
- `PROPOSAL=10678`, `TARGET=gc-treasury`, `MODULES=nrca,nrcb,merged`, `FILTERS="F212N F480M"`, `PHASE=m7`, `NSHARDS=8`.
- `PIPE_ROOT`, `FIELD`, `EACH_SUFFIX` and `GC_BASEPATH_OVERRIDE`, which differ per tile and run.

Two variables are deliberately left unset:
- `SATSTAR_SIDELOBE_FRAC_MIN` (#1368). Its code is still needed, because #1369 is built on it.
- The `--manual-seed-round-bright-*` window has no environment route, so nothing is set for it there.

#1393 is not part of the recipe.

Sources: `results/env/e8_opt_o045.txt` … `e8_opt_o138.txt` hold the 52-line environment
snapshots of the five e2e8 tiles. They differ only in `EACH_SUFFIX`, `FIELD` and
`GC_BASEPATH_OVERRIDE`. The PR column comes from `results/merge/scan_prs.txt`; when a PR stack
touches a variable more than once, the lowest PR is listed.

The e2e8 snapshots do not set `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD`. The guard A replay
snapshots `results/env/e8g_opt_<tile>.txt` (o045, o105, o138) set it to `1`. Apart from that
line, they differ from the e2e8 ones only in the submit time, `GC_BASEPATH_OVERRIDE`,
`PIPE_ROOT` and one `MODULESHOME` line.

The e9 snapshots `results/env/e9_opt_<tile>.txt` (five tiles) set the guard to `1` and pass all ten
options of section 1.1. Against `e8_opt_o105.txt`, `e9_opt_o105.txt` differs in `EXTRA_ARGS` (the two
#1413 options), the guard line, the submit time, `GC_BASEPATH_OVERRIDE`, `PIPE_ROOT` and one
`MODULESHOME` line.

### 1.3 What the e2e8 switches act on

From `results/e2e8/e2e8_result_excerpt.md` ("Tree and environment", "Switch log checks"):
- **Per-band K** acts on the masked finalize render.
- **Fix A** acts on the per-frame residual DQ of the m7 merged-catalog render. It logs in the finalize render only.
- **Snowball veto** acts in three places:
  - the finalize merge, where it covers the `replace_saturated` veto, the DAO restore with its row test, and the `flag_near_saturated` skip;
  - the per-frame satstar model of the render;
  - the footprint mask, where vetoed rows leave no disc.
- **The unmasked render** (`e8nm`) unsets every `MERGEDCAT_FOOTPRINT_MASK_*` variable and keeps the veto.

### 1.4 Which run carried which part

| part | e2e8 (`e8`, five tiles) | e8g (guard A replay: o045, o105, o138) | pair7 P (o105) | pair8 P8 (o118) | e9 (whole recipe, five tiles) |
|---|---|---|---|---|---|
| code tree | af8c0d24 (local) | af8c0d24 + 8dcb3ff1 + 1a901540 (local) | ba0e5f41 (local) | 0819e954 (local) | `recipe-2026-12-reference` @ 77160018 |
| stages | fan-out, finalize, renders | finalize and renders, on copies of the e8 fan-out products | fan-out, finalize, renders | fan-out, finalize, renders | fan-out, finalize, renders |
| e7 options and environment | yes | yes | yes | yes | yes |
| `MERGEDCAT_FOOTPRINT_MASK_KFAC` | `F212N=4,F480M=3` | `F212N=4,F480M=3` | `4` | `4` | `F212N=4,F480M=3` |
| snowball veto 0.05 | fan-out, finalize, renders | as e8 | finalize, renders | finalize, renders | as e8 |
| Fix A (`NEGATIVE_PIXEL_MASK_SATURATED_*`) | fan-out, finalize, renders | as e8 | renders | renders | as e8 |
| fraction floor | 0.9 (default) | 0.9 (fan-out of e8) | 0.7, one value for both bands | `F212N=0.7,F480M=0.7` | `F212N=0.7,F480M=0.7` |
| satstar exclusion | off | off | off | 3 px | 3 px |
| guard A | off | `1` | off | off | `1` |

Contents of the three trees:
- **af8c0d24** is the e2e7 tree ac6393dc plus:
  - the #1410 commits 669cfc19 and 4ba11f32;
  - 0b9ebcb2 (#1411, mask exclusion) and cb24f8a1 (#1410, per-frame model exclusion);
  - ba0e5f41 (#1408, Fix A, rebased);
  - af8c0d24 itself (#1406, cherry-picked).
- **ba0e5f41** is af8c0d24 without the #1406 commit. It has no band-pair K.
- **0819e954** is ba0e5f41 plus the #1413 commit.
- **The e8g tree** (`<scratch>/wt_e2e8g`) is af8c0d24 plus two commits:
  - 8dcb3ff1, which is #1414's 21e19659 on this tree;
  - 1a901540, a local integration of #1414's 851c3990, which places the guard after the vetoes.
- **`recipe-2026-12-reference` @ 77160018** is on origin, with no PR. It is 2c76082c plus three commits:
  - 2c76082c is af8c0d24 plus a clean cherry-pick of the #1413 commit;
  - a5398456 and b4bc77a0 are the e8g integrations of the two guard A commits;
  - 77160018 is the #1414 docs commit bd78321f.
- Its `merge_catalogs.py` and `test_merge_catalogs_regressions.py` are byte-identical to the e8g tree: `git diff 1a901540 77160018` on those two files is empty.
- e9 ran on the reference branch, so the recipe was run end-to-end once on `recipe-2026-12-reference` @ 77160018 (section 3.10).

Sources:
- `results/env/` (the e8, e8g, pair7, pair8 and e9 snapshots);
- the e2e8 excerpt and `results/e2e8g/guardA_replay_excerpt.md`;
- `results/pair8_o118/pr1413_o118_comment.md`;
- `results/e2e9/e2e9_recipe_excerpt.md` (e9 tree, environment and command line).

The pair renders set Fix A on F212N only and keep every e7 mask variable. Their K is 4 in both bands.

## 2. Merge order

### 2.1 Bases

`results/merge/pr_bases.tsv` is taken with `gh pr view --json baseRefName,headRefName,state`
on 2026-12-04. Every PR is open and draft. The heads and bases were checked unchanged before this PR was written.
A base that is another PR's head branch is shown as that PR's number.

| PR | base | head branch @ sha |
|---|---|---|
| #1360 | main | `mergedcat-residual-guards` @ 675ed9a6 |
| #1361 | #1360 | `mergedcat-residual-footprint-mask` @ 1424a31e |
| #1362 | #1361 | `satstar-dao-restore` @ 2ebe41c1 |
| #1364 | #1362 | `footprint-mask-ring-zone` @ f095649f |
| #1365 | main | `merge-pair-rescue` @ 622fe467 |
| #1366 | main | `dedup-nonpositive-winner` @ 459ad0aa |
| #1367 | #1360 | `single-exposure-ramp-events` @ 9733dfc0 |
| #1368 | main | `satstar-sidelobe-frac` @ 3daf043f |
| #1369 | #1368 | `satstar-sidelobe-maskable` @ 383a1403 |
| #1370 | #1364 | `footprint-mask-rejected-satstars` @ aaeceeac |
| #1371 | main | `satstar-fitter-maxiters` @ 60e6f3a0 |
| #1372 | #1370 | `footprint-mask-dqsat` @ cae05e94 |
| #1373 | #1372 | `footprint-mask-edge-band` @ 9434ba67 |
| #1374 | #1373 | `positive-spike-pixel-mask` @ 56173877 |
| #1375 | #1373 | `footprint-mask-ring-tier2` @ 43d61ec7 |
| #1376 | main | `relaxed-bright-seeds` @ 770a1a5c |
| #1377 | main | `companion-keep-far` @ e2a7b60a |
| #1392 | #1374 | `spike-finder-tolerate-unusable` @ bc04a89a |
| #1394 | main | `near-saturation-continuous` @ 616a72a7 |
| #1395 | main | `merge-partial-box-weight` @ a230c994 |
| #1406 | #1375 | `footprint-mask-kfac-per-band` @ ba523d97 |
| #1408 | #1360 | `negpix-saturated-f212n` @ b6e6a59b |
| #1410 | main | `satstar-snowball-veto` @ 7b0f98e8 |
| #1411 | #1406 | `footprint-mask-snowball-veto` @ dd6e3783 |
| #1413 | #1376 | `bright-seed-frac-perband` @ 32256c5c |
| #1414 | main | `satstar-replace-single-exposure-guard` @ bd78321f |

Stacks (child ← parent):
- #1360 ← #1361 ← #1362 ← #1364 ← #1370 ← #1372 ← #1373. From #1373 the stack branches into two:
  - #1374 ← #1392;
  - #1375 ← #1406 ← #1411.
- #1360 ← #1367 and #1360 ← #1408 (two more children of #1360).
- #1368 ← #1369.
- #1376 ← #1413.
- Based on main alone: #1365, #1366, #1371, #1377, #1394, #1395, #1410, #1414.

Dependencies that the bases do not show:
- #1370 reads the `sidelobe_maskable` column that #1369 adds, so #1368 and #1369 merge before #1370.
- #1411 carries its own copies of the #1410 commits, with other commit ids.
  - In the trial with #1411 ahead of #1410 (order C), #1410 conflicts in `SATURATED_PIXEL_HANDLING.md`, `crowdsource_catalogs_long.py` and `merge_catalogs.py`.
  - In the trial with #1410 first (order A), #1411 merges cleanly.
- #1414 is based on main. On a tree that has #1410, commit 851c3990 runs the guard after the snowball veto. The order therefore puts #1414 after #1410 and #1411.
  - The builder of the reference branch reports that direct picks of its commits onto the recipe tree conflict.
  - The branch therefore takes the e8g integrations of those commits (section 1.4), so the resolved form of #1414 is on `recipe-2026-12-reference`.

### 2.2 Proposed order and trial merge

Proposed order (order A), with the merged PRs as base at each step:

1. #1360 → #1361 → #1362 → #1364
2. #1368 → #1369
3. #1370 → #1372 → #1373 → #1374 → #1392 → #1375 → #1406
4. #1367 → #1408
5. #1365 → #1366 → #1371 → #1394 → #1395
6. #1410 → #1411 → #1414
7. #1376 → #1413 → #1377

`scripts/trial_merge.sh` merges the PR heads in this order with `--no-ff` into a detached local
worktree. It records a conflicting merge, aborts it, and goes on. A PR after an aborted one
therefore merges onto a tree that lacks it, and its result can change once that conflict is resolved.

The trial onto origin/main 72337839 (`results/merge/trial_merge_with_1414_on_72337839.txt`):

| PR | result | conflicting files |
|---|---|---|
| #1367 | conflict | `crowdsource_catalogs_long.py`, single_exposure_events.py |
| #1408 | conflict | `crowdsource_catalogs_long.py`, single_exposure_events.py |
| #1371 | conflict | `SATURATED_PIXEL_HANDLING.md`, `saturated_star_finding.py` |
| #1394 | conflict | `cataloging.py` |
| #1410 | conflict | `merge_catalogs.py` |
| #1414 | conflict | `SATURATED_PIXEL_HANDLING.md`, `merge_catalogs.py`, `test_merge_catalogs_regressions.py` |
| the other 20 | clean | |

Three other trials agree:
- #1414 alone onto 72337839 merges cleanly (`trial_merge_1414_alone_on_72337839.txt`).
- With #1414 last, after #1377 (`trial_merge_with_1414_last_on_72337839.txt`), the list is the same.
- The trial of the other 25 without #1414 (`trial_merge_on_72337839.txt`) gives the same five conflicts.

The PRs earlier in this order whose own diff touches the same file
(`results/merge/conflict_file_overlap.txt`):

| PR | file | edited before it by |
|---|---|---|
| #1367 | single_exposure_events.py | #1360, #1374, #1392 |
| #1408 | single_exposure_events.py | #1360, #1374, #1392, #1367 |
| #1367 | `crowdsource_catalogs_long.py` | #1360, #1361, #1364, #1370, #1372, #1373, #1374, #1392, #1375, #1406 |
| #1408 | `crowdsource_catalogs_long.py` | the same ten, and #1367 |
| #1371 | `saturated_star_finding.py` | #1368, #1369 |
| #1371 | `SATURATED_PIXEL_HANDLING.md` | 16 PRs, among them #1368 and #1369 |
| #1394 | `cataloging.py` | #1362, #1366 |
| #1410 | `merge_catalogs.py` | #1360, #1362, #1370, #1365, #1395 |
| #1414 | `merge_catalogs.py` | #1360, #1362, #1370, #1365, #1395, #1410, #1411 |
| #1414 | `test_merge_catalogs_regressions.py` | #1360 |
| #1414 | `SATURATED_PIXEL_HANDLING.md` | 19 PRs, among them #1410 and #1411 |

The #1414 rows are from `results/merge/conflict_file_overlap_1414.txt`.

The same order onto the older main 803d0794 gives the same five conflicts
(`results/merge/trial_merge_on_803d0794.txt`). Two other orders on 803d0794 do no better:
- Order B puts #1367 and #1408 right after #1360. It gives 6 conflicts: #1408, #1374, #1392, #1410, #1394, #1371 (`…_orderB.txt`).
- Order C puts #1411 ahead of #1410. It gives 5 conflicts, including #1366 (`…_orderC.txt`).

Notes for the merges:
- The trial used merge commits. With squash merges, a stacked PR still carries its parent's
  commits after the parent lands, so its conflict list can differ from the table.
- A stacked PR has to be retargeted to main once its base has merged. GitHub does this
  automatically when the merged base branch is deleted.
- The conflict resolutions that the runs used are on `recipe-2026-12-reference` @ 77160018
  (section 1.4), which can serve as the reference when resolving the six conflicts.

### 2.3 Tested code against the PR heads

`scripts/pr_lines_in_tree.sh` takes each PR's own diff (base…head, non-test `.py` under
`jwst_gc_pipeline/`). It counts the added lines, trimmed of whitespace, that do not occur as a
whole line in the same file of the local whole-recipe tree 2c76082c
(`results/merge/pr_lines_in_recipe_tree.txt`).

**Count 0** for #1362, #1365, #1369, #1371, #1372, #1373, #1395, #1406, #1410, #1411 and #1413.

Counts that are explained:

| PR | lines absent / added | reason |
|---|---|---|
| #1408 | 63 / 126 | The tested Fix A commit is ba0e5f41, an earlier version. Its environment helper is `_env_threshold`, where the PR head has `_nsigma_from_env`, and its docstrings differ. |
| #1377 | 6 / 233 | Commit 39cfac28 of the PR head changes the default keep radius from 1.75 to 1.5 and its help text. The recipe passes 1.5. The integration branch carries 39cfac28 since 2026-12-11. |
| #1376 | 8 / 438 | All 8 are lines that #1413's own diff removes or rewrites (band-pair parsing of the fraction floor). |
| #1366, #1394 | 1 / 371, 1 / 104 | One function signature, where the tree joins both new parameters on one line. |
| #1368 | 8 / 42 | The environment parsing that #1369's `_fraction` helper replaces. |

The intermediate stack PRs #1360, #1361, #1364, #1367, #1370, #1374, #1375 and #1392 count
30, 26, 27, 10, 33, 23, 1 and 2 lines. Each absent line was matched against the removed lines
(own diff, same file, trimmed) of the PRs that come after it in order A (section 2.2), with
`scripts/verify_counts.sh` on 2c76082c (`results/merge/pr_lines_removed_later.txt`):

| PR | absent | removed by a later order-A PR | rest |
|---|---|---|---|
| #1360 | 30 | 30: #1367 11, #1374 17, #1408 2 | 0 |
| #1361 | 26 | 26: #1364 14, #1370 3, #1406 9 | 0 |
| #1364 | 27 | 27: #1370 23, #1375 4 | 0 |
| #1370 | 33 | 33: #1375 28, #1411 5 | 0 |
| #1375 | 1 | 1: #1411 1 | 0 |
| #1374 | 23 | 12: #1392 12 | 11 |
| #1367 | 10 | 0 | 10 |
| #1392 | 2 | 0 | 2 |

The 23 remaining lines (#1374 11, #1367 10, #1392 2) are all in the per-frame mask helper of
`crowdsource_catalogs_long.py`: its docstring, its comment and its `if not (events_on or …)`
guard. Each PR writes its own version of the guard, for example `if not (events_on or ramp_on or nsigma):`
in #1367 and `if not (events_on or nsigma or spike_min):` in #1374. The recipe tree and the reference
branch hold one combined form, `if not (events_on or ramp_on or nsigma or spike_min or sat_nsigma):`,
with a merged docstring. That form is the resolution of the #1367/#1408 versus #1374/#1392 conflict.
The same check gives 8 of 8 for #1376 (all removed by #1413).

The same script against the reference branch 77160018 (`results/merge/pr_lines_in_reference_branch.txt`) gives:
- the same count for every PR above;
- for #1414, 0 of its 76 added code lines absent.

The same script against the integration branch at 676e6e0a, the commit that adds 39cfac28 (`results/merge/pr_lines_in_integration_branch.txt`), gives the counts of the reference branch with three changes:
- #1377: 0 of 233 absent.
- #1376: 10 of 438. The 2 more are the two lines of the `seed_round_bright` concatenation, which the #1420 cross-band seed rewrites.
- #1370: 32 of 199, one fewer.

## 3. Results

### 3.1 How the counts are made

The scoring is the same as in the e2e7 four-tile run (#1396).
- **Whole-star leftover:** residual / data > 0.7 and a residual peak of at least N MJy/sr, in the residual i2d mosaic of the merged module.
- **Big crater:** depth of at least N MJy/sr and depth / model > 0.3.

Renders:
- `prod5`: the production residual i2d of the tile, read only, scored with the same scripts.
- `e7nm`, `e7fin`: e2e7 opt, unmasked and masked.
- `e8nm`, `e8fin`: e2e8, unmasked and masked.
- `ctl6fin`: o045 control of the e2e o045 stack, every switch off.
- `opt2nm`, `opt2fin`: o045 opt run 2 of the same stack, an older recipe.
- `e8gnm`, `e8gfin`: the guard A replay (section 3.9).
- `e9nm`, `e9fin`: e9, the whole recipe, unmasked and masked (section 3.10).
- `e10nm`, `e10fin`: the five-tile run of the integration branch at c5f14dbb, F212N keep floor 50 (section 3.11).
- `f40nm`, `f40fin`: the same run with the floor at 40 (section 3.11).
- `xsnm`, `xsfin` and `xfnm`, `xffin`: the o105 floor pair, 50 and 40 (section 3.11).
- `e11cnm`, `e11cfin`, `e11prod`: o079, the recipe at e5db3f2e unmasked and masked, and the production render (section 3.13).

"masked %" is the share of the finite data pixels that are NaN in the masked render. A
feature inside a masked region has no counterpart in the masked render.

### 3.2 e2e8, four tiles (sums over o105, o118, o130, o138)

Source: `results/e2e8/score_tables.md`, which also has the per-tile rows.

F212N:

| render | leftovers ≥50 / ≥100 / ≥200 / ≥500 / ≥1000 | craters ≥50 / ≥200 / ≥500 |
|---|---|---|
| prod5 | 1697 / 702 / 467 / 384 / 342 | 1382 / 443 / 184 |
| e7nm | 1095 / 201 / 81 / 39 / 23 | 322 / 112 / 34 |
| e8nm | 1086 / 199 / 80 / 39 / 23 | 235 / 91 / 26 |
| e7fin | 841 / 79 / 11 / 1 / 0 | 28 / 0 / 0 |
| e8fin | 842 / 79 / 11 / 1 / 0 | 28 / 0 / 0 |

F480M:

| render | leftovers ≥50 / ≥100 / ≥200 / ≥500 / ≥1000 | craters ≥50 / ≥200 / ≥500 |
|---|---|---|
| prod5 | 898 / 518 / 358 / 221 / 173 | 163 / 52 / 24 |
| e7nm | 481 / 265 / 231 / 193 / 156 | 26 / 16 / 11 |
| e8nm | 481 / 265 / 231 / 193 / 156 | 26 / 16 / 11 |
| e7fin | 186 / 17 / 1 / 0 / 0 | 0 / 0 / 0 |
| e8fin | 194 / 17 / 1 / 0 / 0 | 1 / 0 / 0 |

Masked area, e8fin (e7fin):

| tile | F212N % | F480M % |
|---|---|---|
| o105 | 13.735 (13.783) | 15.564 (23.327) |
| o118 | 5.434 (5.458) | 7.805 (11.425) |
| o130 | 4.506 (4.543) | 5.879 (8.360) |
| o138 | 7.755 (7.805) | 6.980 (10.188) |

The F480M changes from e7fin to e8fin come from K = 3 (e7: 4).
- Masked area falls by 2.48–7.76 percentage points.
- Leftovers ≥50 MJy/sr rise 186 → 194, and one crater ≥50 MJy/sr appears: o105 (667,775), depth 52.

Both equal the K = 3 render test of the template study. The F212N area falls slightly because
vetoed rows leave no mask disc. The unmasked F212N crater drop of 322/112/34 → 235/91/26 equals
the stacked Fix A + veto replay row for row. The box scans of every e8 render against e7, in both
bands and on four tiles, find 0 regressions ≥100 MJy/sr. Source: the e2e8 excerpt, "Effects" and "Regressions".

### 3.3 e2e8, o045

Source: `results/e2e8/score_tables.md`.

| band | render | leftovers ≥50 / ≥100 / ≥200 / ≥500 / ≥1000 | craters ≥50 / ≥200 / ≥500 | masked % |
|---|---|---|---|---|
| F212N | ctl6fin | 1076 / 369 / 191 / 141 / 123 | 522 / 190 / 72 | |
| F212N | opt2nm | 857 / 195 / 77 / 46 / 34 | 129 / 57 / 15 | |
| F212N | e8nm | 816 / 157 / 42 / 21 / 14 | 115 / 51 / 12 | |
| F212N | opt2fin | 661 / 78 / 9 / 0 / 0 | 10 / 0 / 0 | |
| F212N | e8fin | 662 / 77 / 9 / 0 / 0 | 9 / 0 / 0 | 15.599 |
| F480M | ctl6fin | 315 / 223 / 179 / 122 / 98 | 94 / 39 / 9 | |
| F480M | opt2nm | 268 / 212 / 197 / 146 / 123 | 29 / 24 / 7 | |
| F480M | e8nm | 218 / 162 / 152 / 118 / 99 | 31 / 26 / 7 | |
| F480M | opt2fin | 54 / 6 / 2 / 0 / 0 | 0 / 0 / 0 | |
| F480M | e8fin | 56 / 6 / 2 / 0 / 0 | 0 / 0 / 0 | 16.055 |

The o045 references come from an older tree and environment, so the o045 differences mix the
e5/e7 recipe changes with the e8 switches. There is no o045 e7 run. The box scans against
`opt2nm` and `ctl6fin` find two unmasked F212N regressions ≥100 MJy/sr, and both are in section 4.

### 3.4 KNOT flag (F212N leftovers)

The rule, from `results/diag12/diag12_result_excerpt.md` ("Item 2"), flags an F212N leftover KNOT when both of these hold:
- no F480M vetted row lies within 0.1″;
- its F480M/F212N peak ratio is below the 10th percentile of the same ratio for the local reference stars. These are F212N vetted rows of flux 300–10000 with an F480M row within 0.1″, within 15″ of the leftover. Below 30 stars the radius doubles, up to 60″; no leftover needed more than 15″.

A star drawn from the reference distribution is flagged with probability 0.10 by construction.
The flag is a scorer label. It changes no pipeline product.

Source: `results/e2e8/knot_table_e8.md`. Each cell gives all / KNOT / without KNOT:

| render | ≥50 | ≥100 | ≥200 | ≥500 | ≥1000 |
|---|---|---|---|---|---|
| four tiles e8fin | 842 / 22 / 820 | 79 / 7 / 72 | 11 / 2 / 9 | 1 / 0 / 1 | 0 / 0 / 0 |
| four tiles e8nm | 1086 / 26 / 1060 | 199 / 8 / 191 | 80 / 4 / 76 | 39 / 2 / 37 | 23 / 2 / 21 |
| o045 e8fin | 662 / 6 / 656 | 77 / 1 / 76 | 9 / 0 / 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| o045 e8nm | 816 / 7 / 809 | 157 / 4 / 153 | 42 / 3 / 39 | 21 / 2 / 19 | 14 / 2 / 12 |

Content of the 22 four-tile KNOT rows at ≥50 MJy/sr (read from stamps; diag12 excerpt):
- 10 are the o105 knot chain of sites 2 and 3;
- 4 are single-pixel artifacts;
- 8 are compact F212N sources with no F480M counterpart, whose nature is not determined.

### 3.5 Fraction floor 0.7 on o105 (pair7: P = floor 0.7, X = floor 0.9; no exclusion)

Arms: P ran fan-out and finalize; X is the e2e7 opt fan-out with finalize only. Both use the
vetoneg renders described in section 1.4.

Sources:
- `results/pair7_o105/deltas.json` (counts at ≥50 / 100 / 200 / 500 MJy/sr);
- `sites.json` (3×3 residual maximum);
- `newrows.json` (rows matched within 0.031″);
- the method and the reading are in `results/diag12/diag12_pair_tests_excerpt.md` ("Item 1").

| band, render | leftovers X → P | craters X → P |
|---|---|---|
| F212N masked | 472 / 49 / 6 / 0 → 461 / 39 / 4 / 0 | 10 / 0 / 0 / 0, unchanged |
| F212N unmasked | 597 / 113 / 34 / 12 → 586 / 103 / 30 / 10 | 86 / 79 / 39 / 14, unchanged |
| F480M masked | 49 / 2 / 0 / 0, unchanged | 0, unchanged |
| F480M unmasked | 199 / 133 / 126 / 99, unchanged | 20 / 18 / 12 / 8, unchanged |

- **Sites.** Site 4, (434,3684): 366 → 22 MJy/sr, with a new row of flux 4620 at 0.69 px. Site 5, (3245,3878): 217 → 21, with a new row of 2853 at 0.78 px.
- **Rows.** F212N 523,579 → 523,592: 14 added, 1 lost (flux 199, cause not traced). F480M 146,356 in both arms.
- **New features.** 0 in the masked renders. In the unmasked F212N render, 2 leftovers (127 and 110) lie 6.1–6.4 px from a cleared 2690 leftover at (9239,3286) next to a saturated host, inside the box where X has 2698.
- **The exclusion would change this run.** Two rows came from seeds that the 3 px satstar exclusion drops (offline check, `results/pair8_o118/excl_o105.json`): flux 33,715, which cleared the unmasked 2690 leftover at (9239,3286), and 11,423, which cleared the unmasked 959 leftover at (9470,2181).
  - Both sites lie inside the footprint mask, so the masked counts above do not include them.
  - The unmasked ≥500 count falls 12 → 10 through these two sites.
  - o105 was not run with the exclusion, so its effect on these counts is unmeasured.

### 3.6 Fraction floor 0.7 and the exclusion on o118 (pair8: P8 = recipe values, X8 = floor 0.9)

Source: `results/pair8_o118/` (`deltas.json`, `sites.json`, `newrows.json`), also posted on #1413
(`pr1413_o118_comment.md`). The working notes are in `results/diag12/diag12_pair_tests_excerpt.md` ("Item 1b").

| band, render | leftovers X8 → P8 (≥50 / 100 / 200 / 500) | craters |
|---|---|---|
| F212N masked | 79 / 16 / 4 / 1 → 74 / 15 / 3 / 1 | 5 / 2 / 0 / 0, unchanged |
| F212N unmasked | 94 / 18 / 7 / 3 → 89 / 17 / 6 / 3 | 51 / 39 / 23 / 2, unchanged |
| F480M masked | 44 / 6 / 1 / 0 → 43 / 5 / 0 / 0 | 0, unchanged |
| F480M unmasked | 111 / 63 / 51 / 45 → 110 / 62 / 50 / 45 | 5 / 4 / 4 / 3, unchanged |

- **Sites** (3×3 residual maximum):
  - F480M site 11, (368,334): 259 → 15, with a new row of flux 4309 at 0.84 px.
  - F212N site 10, (220,4407): 427 → 349, with a new row of 3403 at 0.40 px; see section 4.
    The 349 is the residual 2.2 px from the site, at (218,4406) (`pr1413_o118_comment.md`), which lies
    outside a 3×3 box. e9 measures the 3×3 maximum at the site as 268.9 (section 3.10).
- **Rows.** F212N 298,586 → 298,591 (5 added, 0 lost). F480M 140,281 → 140,282: one X8 row of flux 6818 was replaced by rows of 5418 and 4309.
- **Changes.** No new leftover or crater; no matched feature changed by more than 10 %.

Exclusion counts from the P8 fan-out logs (merged co-add, 3 px):

| band | detections at frac ≥0.7 | after the width test | after the ERR S/N gate | dropped by the exclusion | `replaced_saturated` reference rows | window seeds P8 (X8) |
|---|---|---|---|---|---|---|
| F212N | 20 | 18 | 16 (S/N ≥30) | 0 | 3371 | 16 (11) |
| F480M | 18 | 14 | 13 (S/N ≥100) | 1 | 666 | 12 (10) |

### 3.7 Seed purity on the Brick (independent visits)

Why the exclusion is there. The bright-window seeds of 2221/o001 are checked against 1182/o004, and those of 1182/o004 against 2221/o001.
- **A:** a row of the other visit's primary catalogue lies within 60 mas.
- **B:** a row of any catalogue of the other visit lies within 60 mas.
- purity = (f − c)/(1 − c) and se = √(f(1 − f)/n)/(1 − c). Here f is the matched fraction, n the number of seeds, and c the chance rate, measured from the host offsets rotated by 60/120/240/300°.

Source: `results/pair8_o118/brick_purity_excl.md`. The values without the exclusion also appear in `results/pair7_o105/brick_purity.md`.

| seeds | n (excluded) | purity A | purity B |
|---|---|---|---|
| frac ≥0.9, without the exclusion | 74 | 0.52 ± 0.06 | 0.74 ± 0.06 |
| frac ≥0.9, with the exclusion | 66 (8) | 0.57 ± 0.07 | 0.75 ± 0.06 |
| frac 0.7–0.9, without the exclusion | 161 | 0.61 ± 0.04 | 0.79 ± 0.04 |
| frac 0.7–0.9, with the exclusion | 159 (2) | 0.61 ± 0.04 | 0.79 ± 0.04 |

- The seeds the floor adds (frac 0.7–0.9) measure A 0.61 ± 0.04 and B 0.79 ± 0.04. The default window (frac ≥0.9) measures 0.52 ± 0.06 and 0.74 ± 0.06.
  - The differences are 0.09 ± 0.07 (A) and 0.05 ± 0.07 (B), with the two standard errors combined in quadrature: √(0.04² + 0.06²) = 0.07.
  - Both differences are within 1.3 standard errors, so the added seeds measure no less pure than the default ones at this precision.
- The exclusion changes the purities by less than one standard error, so its gain on the Brick is unmeasured.
- 5 of the 8 excluded default seeds are F182M o001 seeds 1.1–3.0 px from a replaced-saturated host.
- Excluded seeds lie 1.12–2.96 px from a replaced-saturated row, and the nearest kept seeds lie at 3.06–3.13 px. The result therefore depends on the 3 px choice.

### 3.8 Runtime

Source: `results/runtime_sacct.txt`, which holds `sacct` output. Fan-out = 8 shards × 2 CPU each; shard-h is the sum of the shard elapsed times.

| run | fan-out shard range | shard-h | finalize | post |
|---|---|---|---|---|
| e8 o045 | 2:49:37–4:59:19 | 35.02 | 2:15:41 | 0:15:02 |
| e8 o105 | 1:49:29–4:23:11 | 26.78 | 2:07:00 | 0:23:58 |
| e8 o118 | 0:45:39–1:27:40 | 9.82 | 1:35:00 | 0:12:54 |
| e8 o130 | 0:43:16–1:16:44 | 8.89 | 1:28:41 | 0:10:23 |
| e8 o138 | 1:15:00–1:52:25 | 13.45 | 1:52:51 | 0:13:00 |
| pair7 P, o105 | 1:30:21–2:16:00 | 16.51 | 2:04:28 (X 2:06:44) | |
| pair8 P8, o118 | 0:48:06–1:29:29 | 10.16 | 1:38:25 (X8 1:34:07) | |

Re-renders took:
- pair7: F212N 8:59–9:35, F480M 3:12–3:29;
- pair8: F212N 7:56–10:28, F480M 2:29–2:37.

The runs used different nodes and trees, so no runtime difference here is attributed to a switch.

### 3.9 Guard A replay (e8g: o045, o105, o138; finalize and renders only)

Source: `results/e2e8g/` (`guardA_replay_excerpt.md` and the files it names). The replay copies
the e8 fan-out products and reruns the finalize and both renders, with the e8 environment plus
`SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD=1`. Guard A acts in `replace_saturated`, which runs in
the finalize merge.

**The rule.** A pair made by the mutual-nearest second pass of `replace_saturated` is not
overwritten when two conditions hold:
- the satstar has `n_frames_fit` 1;
- the daophot row has `nmatch` ≥ 3.

The row keeps its photometry, and the satstar is appended as its own row.

**Guard log, F212N** (kept N of M second-pass pairs; `o<tile>_guard_log.txt`):

| tile | per-band nrca | nrcb | merged | cross-band nrca | nrcb | merged |
|---|---|---|---|---|---|---|
| o045 | 3 / 145 | 0 / 139 | 3 / 278 | 1 / 1 | 0 / 0 | 1 / 1 |
| o105 | 4 / 138 | 1 / 121 | 5 / 257 | 3 / 3 | 0 / 0 | 3 / 3 |
| o138 | 0 / 48 | 2 / 52 | 2 / 99 | 0 / 0 | 1 / 1 | 1 / 1 |

F480M: the guard keeps 0 pairs in every call.

**The 10 guarded pairs** of the per-band merged calls (`guard_rows.txt`, `extra_rows.txt`, `xband_rows.txt`):
- All 10 daophot rows are in the per-band raw and vetted tables at their own fluxes (81–1765), with `replaced_saturated` 0.
- Without the guard (e8), 5 of them had a vetted row carrying the satstar's flux and position, and 5 had no vetted row.
- All 10 are in the e8g cross-band catalogue. The e8 cross-band catalogue has no row within 0.03″ of any of them.

**Scores, F212N, e8 → e8g** (leftovers ≥50/100/200/500/1000; craters ≥50/200/500; `o<tile>_compare_F212N.txt`):

| tile | render | e8 | e8g |
|---|---|---|---|
| o045 | masked | 662/77/9/0/0; 9/0/0 | same |
| o045 | unmasked | 816/157/42/21/14; 115/51/12 | 814/156/42/21/14; same craters |
| o105 | masked | 472/49/6/0/0; 10/0/0 | same |
| o105 | unmasked | 597/113/34/12/7; 86/39/14 | 596/113/34/12/7; same craters |
| o138 | masked | 241/13/1/0/0; 8/0/0 | same |
| o138 | unmasked | 326/56/28/20/13; 75/23/8 | 325/56/28/20/13; same craters |

- **Regression scans** (13 px box, 100 MJy/sr, both directions, both renders; `o<tile>_scan_*.txt`): 0 regressions and 1 improvement, o045 (2612,2415), 139 → 8 MJy/sr.
- **Residual difference map** (|e8g − e8| > 1 MJy/sr; `diff_sites.txt`): changes appear only at the guarded rows and at one vetting change, o105 (3555,3109).
  - That o105 row is a daophot row of flux 199, in the e8 vetted table and not in the e8g one.
  - Its residual peak goes 6.7 → 24.2 MJy/sr, below the 50 MJy/sr leftover threshold.
  - Which vetting test drops it was not traced.
- **F480M:** tables and grids are identical.
- **Runtime** (`opt_<tile>_sacct.txt`, `post_sacct_final.txt`):
  - finalize: 2:35:32, 2:11:05 and 2:01:08 for o045, o105 and o138 (e8: 2:15:41, 2:07:00 and 1:52:51);
  - post: 0:10:05, 0:09:44 and 0:18:45.
  - The jobs ran on other nodes than e8, so no difference is attributed to the guard.

### 3.10 e9: the whole recipe in one tree (five tiles)

Source: `results/e2e9/`. The working notes are `e2e9_result_excerpt.md`; the tree, environment and
command line are in `e2e9_recipe_excerpt.md`. Each table below names the file it comes from.

**The run.**
- Tree: `recipe-2026-12-reference` @ 77160018 (section 1.4). The recipe excerpt reports 192 tests passed on that commit.
- Environment: section 1.2, with `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD=1`. Options: all ten of section 1.1. Snapshots: `results/env/e9_opt_<tile>.txt`.
- Inputs: staged per tile from the same plans as e2e8; the recipe excerpt reports each plan byte-identical to the e8 plan of the tile.
- Jobs: 50 (per tile 8 fan-out shards, finalize and post), submitted 2026-12-04 07:30 EST, all COMPLETED with exit 0:0 (`e9_sacct_final.txt`).
- References: e8 on all five tiles; e8g on o045, o105 and o138 in F212N (the bands and tiles of the replay).

**Switch log lines.**
- Fraction floor and exclusion: `fanout_switch_lines.txt` holds the unique bright-window lines of the fan-out logs. Every tile and band prints "at unsubtracted fraction >= 0.7".
- The exclusion dropped 12 detections on the merged co-adds: 6 on o045 F212N, 5 on o105 F212N, 1 on o118 F480M, 0 elsewhere.
- Guard A: `<tile>_guard_log.txt` holds the `replace_saturated` lines of each finalize log (table below).
- The other finalize switches (per-band K, the snowball veto, the spike mask, the partial-box merge, Fix A) are reported present on all five tiles in the "Switch log lines" section of the e9 notes.

**Scores, F212N** (`<tile>_compare_F212N.txt`; leftovers ≥50/100/200/500/1000; craters ≥50/200/500 MJy/sr):

| tile | render | e8 | e9 |
|---|---|---|---|
| o105 | masked | 472/49/6/0/0; 10/0/0 | 461/39/4/0/0; same craters |
| o105 | unmasked | 597/113/34/12/7; 86/39/14 | 585/103/32/12/7; same craters |
| o118 | masked | 79/16/4/1/0; 5/0/0 | 74/15/3/1/0; same craters |
| o118 | unmasked | 94/18/7/3/1; 51/23/2 | 89/17/6/3/1; same craters |
| o130 | masked | 50/1/0/0/0; 5/0/0 | same |
| o130 | unmasked | 69/12/11/4/2; 23/6/2 | same |
| o138 | masked | 241/13/1/0/0; 8/0/0 | 236/9/0/0/0; same craters |
| o138 | unmasked | 326/56/28/20/13; 75/23/8 | 320/52/27/20/13; same craters |
| four tiles | masked | 842/79/11/1/0; 28/0/0 | 821/64/7/1/0; same craters |
| four tiles | unmasked | 1086/199/80/39/23; 235/91/26 | 1063/184/76/39/23; same craters |
| o045 | masked | 662/77/9/0/0; 9/0/0 | 652/69/7/0/0; same craters |
| o045 | unmasked | 816/157/42/21/14; 115/51/12 | 803/147/40/21/14; same craters |

The guard A replay (e8g) scored o045, o105 and o138 like e8 in the masked render. In the unmasked render
it scored 814/156, 596/113 and 325/56 at ≥50/≥100 (section 3.9).

**Scores, F480M** (`<tile>_compare_F480M.txt`; same columns):

| tile | render | e8 | e9 |
|---|---|---|---|
| o105 | masked | 53/2/0/0/0; 1/0/0 | same |
| o105 | unmasked | 199/133/126/99/77; 20/12/8 | same |
| o118 | masked | 45/6/1/0/0; 0/0/0 | 44/5/0/0/0; same craters |
| o118 | unmasked | 111/63/51/45/36; 5/4/3 | 110/62/50/45/36; same craters |
| o130 | masked | 53/5/0/0/0; 0/0/0 | same |
| o130 | unmasked | 82/26/18/14/11; 1/0/0 | same |
| o138 | masked | 43/4/0/0/0; 0/0/0 | same |
| o138 | unmasked | 89/43/36/35/32; 0/0/0 | same |
| four tiles | masked | 194/17/1/0/0; 1/0/0 | 193/16/0/0/0; same craters |
| four tiles | unmasked | 481/265/231/193/156; 26/16/11 | 480/264/230/193/156; same craters |
| o045 | masked | 56/6/2/0/0; 0/0/0 | 55/5/1/0/0; same craters |
| o045 | unmasked | 218/162/152/118/99; 31/26/7 | 216/160/150/118/99; same craters |

The masked share equals e8 to the third decimal in every tile and band (`masked_fraction_lines.txt`;
the e8 values are in sections 3.2 and 3.3; o045 is 15.599 % in F212N and 16.055 % in F480M).

**Regressions** (13 px box, threshold 100 MJy/sr, both directions; `<tile>_scan_<e9 render>_<reference>_<band>.txt`):
- Against e8: 0 leftover regressions and 0 crater regressions in each of the 20 scans (5 tiles × 2 bands × 2 renders).
- Against e8g: 0 in each of the 6 scans (o045, o105, o138; F212N; 2 renders).

**Improvements and the switch at each.** The same scans count these improvements ≥100 MJy/sr. The
`scan` lines of `rows_<tile>_<band>.txt` give the e9 bright seed and the added vetted row nearest to
each one.

| tile, band | masked | unmasked | switch at the improvements |
|---|---|---|---|
| o045 F212N | 7 | 9 | floor at all 7 masked; the unmasked render adds (7634,2231), floor, and (2612,2415), guard A |
| o105 F212N | 8 | 8 | floor |
| o138 F212N | 4 | 4 | floor |
| o118 F480M | 1 | 1 | floor (site 11) |
| the other six tile-bands | 0 | 0 | |

- Floor: at each of the 41 floor improvements (both renders counted) there is an e9 bright seed 0.20–0.73 px from the feature and an added vetted row 0.09–0.84 px from it. In masked F212N the floor accounts for all 19 improvements.
- Guard A: at o045 (2612,2415) the e9 row lies 0.02″ from a row that only e8g has, and the unmasked box maximum falls 139 → 8 MJy/sr, as in the replay. The masked render covers this site.
- The exclusion removed no e8 bright seed on any tile: the `excl` site count is 0 in every rows file. Each of the 12 detections it dropped was therefore one that e8 did not seed, admitted by the lower floor.
- Largest masked improvements (box maximum, e8 → e9): o105 F212N (434,3684) 358 → 22 (site 4); o045 F212N (2511,4439) 296 → 35; o138 F212N (7366,4240) 287 → 74 (site 12); o118 F480M (368,334) 253 → 19 (site 11); o045 F212N (2178,3340) 234 → 51; o105 F212N (3245,3878) 209 → 21 (site 5).
- o045 F480M: the compare script lists (1253,1130) as cleared, 422 → 0, in both renders, and (4020,1943), 289 → 0, in the unmasked render. The floor added rows of flux 6128 and 2075 there. The scan counts neither. The e9 notes give the 3×3 maximum at (1253,1130) as 433.2 → 36.6, with a peak of 312 (e8: 318) 5 px west, inside the 13 px box. They give the 3×3 maximum at (4020,1943) as 298.9 → 207.3; the masked render covers that site.

**Pair sites** (3×3 maximum at the site pixel, equal in the masked and unmasked renders; `sites.md`):

| site | tile, band (x,y) | e8 | e9 | e9 vetted rows nearest the site (flux at px) | e9 bright seed |
|---|---|---|---|---|---|
| 4 | o105 F212N (434,3684) | 365.8 | 22.3 | 4620 at 0.68; 5882 at 2.94 | 0.43 px |
| 5 | o105 F212N (3245,3878) | 216.7 | 18.5 | 2853 at 0.82; 3884 at 3.35 | 0.27 px |
| 10 | o118 F212N (220,4407) | 427.5 | 268.9 | 3403 at 0.42; 7134 at 3.1 | 0.42 px |
| 11 | o118 F480M (368,334) | 258.9 | 13.9 | 4309 at 0.84; 5418 at 3.56 | 0.40 px |
| 12 | o138 F212N (7366,4240) | 291.0 | 13.4 | 3630 at 0.59; 5458 at 2.88 | 0.61 px |

- In e8 the nearest bright seed was 521–2444 px from each site.
- Site 12 had not been run under the floor before e9. It is cleared.
- Site 10 is partly cleared. The compare script lists it as cleared, 423 → 0 (`o118_compare_F212N.txt`).
  - That "0" is the leftover value the script assigns once the peak no longer passes residual/data > 0.7. The residual there is still positive.
  - The 3×3 maximum at the site is 268.9. The e9 notes give the 13×13 maximum as 349.4, so the scan still finds a feature ≥100 MJy/sr there and counts no improvement.
  - The 7134 row 3.1 px away keeps its e8 fit.

**Guard A, F212N** (kept / second-pass pairs; `<tile>_guard_log.txt`):

| tile | per-band nrca | nrcb | merged | cross-band nrca | nrcb | merged |
|---|---|---|---|---|---|---|
| o045 | 3 / 145 | 0 / 140 | 3 / 279 | 1 / 1 | 0 / 0 | 1 / 1 |
| o105 | 4 / 138 | 1 / 121 | 5 / 257 | 3 / 3 | 0 / 0 | 3 / 3 |
| o118 | 0 / 44 | 0 / 31 | 0 / 75 | 0 / 0 | 0 / 0 | 0 / 0 |
| o130 | 1 / 26 | 0 / 28 | 1 / 53 | 0 / 0 | 0 / 0 | 0 / 0 |
| o138 | 0 / 48 | 2 / 52 | 2 / 99 | 0 / 0 | 1 / 1 | 1 / 1 |

- F480M: 0 kept in every call.
- o105 and o138 equal the replay. o045 keeps the same counts, with one more second-pass pair in two calls (140 against 139, 279 against 278).
- The pair census of the replay listed no pair on o118 or o130, and noted that it misses pairs whose row the dedup deletes (`guardA_replay_excerpt.md`). o118 keeps 0.
- o130 keeps 1 row, which the census missed:
  - the e9 notes give it flux 161.7, qfit 1.07 and nmatch 3, 0.61″ from a replaced satstar of flux 1.06e6;
  - it is the one row the o130 F212N raw m7 table gains (`rows_o130_F212N.txt`), and vetting removes it, so the o130 vetted table and both o130 renders equal e8.

**Rows** (vetted m7 tables, matched at 0.05″; `rows_<tile>_<band>.{txt,json}`):

| tile | band | e8 rows | e9 rows | added (floor / guard) | lost | bright seeds e8 → e9 |
|---|---|---|---|---|---|---|
| o045 | F212N | 584,464 | 584,478 | 14 (11 / 3) | 0 | 45 → 60 |
| o045 | F480M | 145,442 | 145,443 | 2 (2 / 0) | 1 | 4 → 10 |
| o105 | F212N | 523,579 | 523,595 | 17 (12 / 5) | 1 | 40 → 55 |
| o105 | F480M | 146,356 | 146,356 | 0 | 0 | 6 → 6 |
| o118 | F212N | 298,586 | 298,591 | 5 (5 / 0) | 0 | 11 → 16 |
| o118 | F480M | 140,281 | 140,282 | 1 (1 / 0) | 0 | 10 → 12 |
| o130 | F212N | 252,609 | 252,609 | 0 | 0 | 9 → 10 |
| o130 | F480M | 140,064 | 140,065 | 1 (1 / 0) | 0 | 3 → 4 |
| o138 | F212N | 475,046 | 475,054 | 8 (6 / 2) | 0 | 30 → 36 |
| o138 | F480M | 160,082 | 160,082 | 0 | 0 | 2 → 2 |
| all | F212N | | | 44 (34 / 10) | 1 | 135 → 177 |
| all | F480M | | | 4 (4 / 0) | 1 | 25 → 34 |

- Added floor rows: F212N fluxes 643–4620, F480M 620–6128.
- Added guard rows: fluxes 81–1765. Each lies at the position of a row that only e8g has (3 on o045, 5 on o105, 2 on o138), the same rows as in the replay.
- The `replaced_saturated` row counts are equal in e8 and e9 on every tile and band.
- The `.txt` files print at most 15 added rows; the `.json` files list them all.

**Known side effects.** Two vetted rows are lost. Both are still in the raw m7 table of e9, and vetting removes them.
- **o105 F212N, flux 199.4**, at (266.6700515, −28.6412859), pixel (3555,3109).
  - This is the row that the guard A replay also loses (section 3.9). There its residual peak goes from 6.7 to 24.2 MJy/sr, below the 50 MJy/sr leftover threshold.
  - The nearest floor seed is 829 px away and the nearest guard row 40″ away. We attribute the loss to guard A because the replay, which adds only the guard, loses the same row.
  - Which vetting test removes it was not traced. The o105 F212N scans find no regression.
- **o045 F480M, flux 124.5**, at (266.2146866, −29.0843674).
  - It lies 0.71″ (about 11 px) from the new floor row of flux 6128 at (266.2149109, −29.0843491), which cleared the (1253,1130) leftover.
  - We attribute it to the floor: guard A keeps no F480M pair, and the exclusion removed no e8 seed.
  - The e9 notes give the 3×3 maximum at the row as 15.2 in e8 and 20.8 in e9, below the 50 MJy/sr leftover threshold.

**KNOT** (`knot_table_e9.md`, against `results/e2e8/knot_table_e8.md`): the KNOT counts equal e8 in every tile, render and threshold, so the e9 reductions all fall in the without-KNOT column. Four tiles, masked, all / KNOT / without KNOT: 821 / 22 / 799 at ≥50, 64 / 7 / 57 at ≥100, 7 / 2 / 5 at ≥200.

**Runtime** (`e9_sacct_final.txt`; e8 from `results/runtime_sacct.txt`):

| tile | fan-out shard-h e8 → e9 | longest shard e8 → e9 | finalize e8 → e9 | post e8 → e9 |
|---|---|---|---|---|
| o045 | 35.02 → 26.70 | 4:59:19 → 3:49:44 | 2:15:41 → 2:16:05 | 0:15:02 → 0:14:41 |
| o105 | 26.78 → 16.94 | 4:23:11 → 2:17:15 | 2:07:00 → 2:07:21 | 0:23:58 → 0:13:01 |
| o118 | 9.82 → 9.86 | 1:27:40 → 1:26:23 | 1:35:00 → 1:30:57 | 0:12:54 → 0:12:42 |
| o130 | 8.89 → 8.95 | 1:16:44 → 1:18:12 | 1:28:41 → 3:06:34 | 0:10:23 → 0:11:46 |
| o138 | 13.45 → 13.09 | 1:52:25 → 1:50:15 | 1:52:51 → 1:57:00 | 0:13:00 → 0:13:00 |

- Finalize on o045, o105, o118 and o138 is within 5 % of e8 (−4.3 % to +3.7 %).
- Fan-out shard-hours on o118, o130 and o138 are within 3 % of e8. On o045 and o105 they are 24 % and 37 % lower. e9 keeps every e8 bright seed and adds more, so fewer fits do not explain the drop. Node and file-system load is one candidate; the cause was not traced.
- o130 finalize took 3:06:34 against 1:28:41 (+110 %).
  - It ran on c0710a-s30; e8 ran on c0711a-s30.
  - The largest gap between consecutive timestamped lines of the finalize log is 4224 s in e9 and 643 s in e8. These are gaps, and they do not time a single step.
    - In e9 the gap runs from 09:41:16.93 ("mergedcat: skipped basic model i2d") to 10:51:40.96 ("68183 unsaturated + 515 saturated rows"). In e8 the same pair of lines is 11:05:55.89 to 11:16:39.04.
    - The interval holds about 150 lines without timestamps: the F212N nrca smoothed background and the F480M catalog filters, ending just before the F480M render. The row counts at both ends match.
    - The log cannot place the slow step inside the interval.
  - The o130 vetted table and both renders equal e8, and the guard kept one raw row there.
  - The o045 finalize ran later on the same node (11:20–13:37) and took its e8 time. Node or file-system load is one possible cause; this is an inference, and the cause was not traced.
- The CRDS cache was unchanged on all five tiles (`opt_<tile>_crds_diff.txt`).

### 3.11 F212N companion keep floor 40 (five tiles)

Source: `results/f40/`. Decided 2026-12-11 (section 5).

**The setting.** `--manual-m7-seed-own-band-companion-keep-snr` (#1377) adds back to the m7 own-band seed a source that the companion cut removes, when its m6 flux / flux_err reaches the floor and every source more than 10× brighter within the cut radius is unsaturated and at least the keep radius away. The recipe value goes from `F212N=50,F480M=0` to `F212N=40,F480M=0`. The keep radius stays 1.5 FWHM, and F480M stays off.

**The runs.** The two runs of each pair differ in this one value. For o045, o118, o130 and o138, the environment snapshots in `results/env/` differ in the `EXTRA_ARGS` line, where only the floor changes, and in paths and submit times.
- o045, o118, o130 and o138: e10 is the five-tile run of the integration branch at c5f14dbb, with the floor at 50 (`e10_opt_<tile>.txt`). f40 repeats it with the floor at 40 (`f40_opt_<tile>.txt`): fan-out, finalize and renders, with `CRDS_CONTEXT=jwst_1628.pmap`. All 40 f40 jobs ended COMPLETED 0:0 (`f40_sacct.txt`).
- o105: xseed (floor 50) and xseedG (floor 40) ran on `recipe-2026-12-reference` @ 77160018 plus the #1420 commit ff99b078. Snapshots: `xseed_opt_o105.txt` for the xseed fan-out, `xseed_opt_o105_finalize.txt` for its finalize, and `xseedG_opt_o105.txt`. The xseed fan-out snapshot has no `CRDS_CONTEXT` line; the xseed finalize and the xseedG run set `jwst_1628.pmap`.

**Seeds and rows** (`seed_meta_rows.txt`: the `NCOMPKEP` header keyword of the F212N cross-band seed table, and the row counts of the vetted tables):

| tile | seeds kept by the exemption, 50 → 40 | F212N vetted rows | F480M vetted rows |
|---|---|---|---|
| o045 | 59 → 203 | 584510 → 584647 (+137) | 145443, unchanged |
| o105 | 51 → 159 | 523608 → 523704 (+96) | 146356, unchanged |
| o118 | 5 → 20 | 298594 → 298605 (+11) | 140282, unchanged |
| o130 | 4 → 21 | 252611 → 252626 (+15) | 140065, unchanged |
| o138 | 20 → 49 | 475060 → 475086 (+26) | 160082, unchanged |

The largest gain in F212N vetted rows is 0.023 % of the tile's rows (o045).

**Scores, F212N** (`<tile>_compare_F212N.txt`; whole-star leftovers ≥100 MJy/sr, big craters ≥50 MJy/sr; floor 50 → 40):

| tile | masked leftovers | unmasked leftovers | big craters, masked / unmasked |
|---|---|---|---|
| o045 | 41 → 29 | 122 → 108 | 9 / 115, unchanged |
| o105 | 30 → 21 | 94 → 83 | 10 / 86, unchanged |
| o118 | 8 → 7 | 15 → 14 | 5 / 51, unchanged |
| o130 | 1 → 0 | 12 → 11 | 5 / 23, unchanged |
| o138 | 4 → 2 | 47 → 45 | 8 / 75, unchanged |
| sum | 84 → 59 | 290 → 261 | 37 / 350, unchanged |

- The compare files list 25 cleared leftovers in the masked render and 29 in the unmasked one. On every tile they list 0 reduced, 0 worse and 0 new leftovers, and 0 new big craters.
- Leftovers ≥200 MJy/sr are unchanged on every tile: 6 masked and 114 unmasked over the five tiles.
- By class, the cleared leftovers are 13 `NOT_IN_M7_CATALOG` and 12 `SATSTAR_NEAR` in the masked render, and 13 and 16 in the unmasked one.
- The improved features that the box scans list peak at 101 to 135 MJy/sr with the floor at 50 and at 14 to 66 MJy/sr with the floor at 40.

**F480M.** The floor does not act in F480M (`F480M=0`). On all five tiles, the leftover and crater counts of the two runs are equal in both renders, and the vetted tables have the same number of rows.

**Box scans and dips.**
- The box scans (13 px; leftovers and craters ≥100 MJy/sr) find 0 regressions in all 20 tile, band and render combinations (`<tile>_scan_<floor-40 render>_<floor-50 render>_<band>.txt`).
- The dip check (`dip_<tile>_<floor-40 render>_<band>.txt`) takes every listed dip of depth ≥50 MJy/sr in either render and compares the minimum of the 13 px box around it. A box counts as deeper when its minimum falls by more than 25 MJy/sr and reaches −50 MJy/sr or below.
  - With the floor at 40, no box is deeper on any tile, band or render.
  - Two F212N boxes are shallower in both renders: o045 (6392, 1854), minimum −73.1 → −29.5 MJy/sr, and o105 (1577, 1416), minimum −105.2 → −55.9.

### 3.12 Same-frame split in the frame merge (five tiles)

Source: `results/split/`. Decided 2026-12-12 (section 5).

**The rule.** `combine_singleframe` builds the merged catalog frame by frame. A frame's row starts a new merged row only when it lies more than `min_offset` (0.1″) from every merged row so far. Each merged row then takes one row per frame, the mutual nearest one. When two rows of one frame lie within 0.1″ of the same merged row, the nearer row takes it and the other row is left out: the frame holds two stars there, and the merged catalog one.
- With `MERGE_SAME_FRAME_SPLIT=1` (#1456), the other row starts its own merged row when it lies beyond the split-row radius from that merged row and its flux is positive.
- With `MERGE_SAME_FRAME_SPLIT_NMATCH_MIN=2`, each merged row that the rule started is dropped again after the frame matching when fewer than 2 frames match it.
- The split-row radius is the smaller of `min_offset` and a fraction of the band's FWHM. At F480M it equals `min_offset`, so the rule does not act there.

**The runs.** Finalize-only replays on copies of the e10 products of the five tiles (e10 is described in section 3.11). The code is the #1456 head 800a8482, which is the integration branch at a3b66792 plus the two #1456 commits. `CRDS_CONTEXT` is `jwst_1628.pmap`, and the F212N companion keep floor is 50, as in e10. Three arms:
- split, with no least number of matched frames (renders `sfsfin` masked, `sfsnm` unmasked; snapshots `results/env/split_opt_<tile>.txt`);
- split with a least number of 2 (`sfnfin`, `sfnnm`; `split_n2_<tile>.txt`). Its snapshots differ from the first arm's in the `MERGE_SAME_FRAME_SPLIT_NMATCH_MIN=2` line, paths and submit times;
- control, o045 only, rule off (`sfcfin`, `sfcnm`; `split_ctl_o045.txt`, which lacks the `MERGE_SAME_FRAME_SPLIT=1` line). It reproduces e10: equal leftover and crater counts in both bands and both renders (`o045_sfcfin_compare_<band>.txt`), and 0 regressions in the box scans.

All 33 jobs ended COMPLETED 0:0 (`split_sacct_final.txt`).

**Rows the rule starts** (`split_log_lines.txt`: the finalize log lines of the rule, summed over the merge passes). The rule starts 5332, 4268, 2174, 1779 and 2980 merged rows on o045, o105, o118, o130 and o138. With the least number of 2 it drops 2932, 2529, 1492, 1256 and 1751 of them again (55 % to 71 %).

**Scores, F212N** (`<tile>_sfsfin_compare_F212N.txt`, `<tile>_sfnfin_compare_F212N.txt`; whole-star leftovers ≥100 MJy/sr, big craters ≥50 MJy/sr; e10 / split / split with 2 frames):

| tile | masked leftovers | unmasked leftovers | big craters, masked | big craters, unmasked |
|---|---|---|---|---|
| o045 | 41 / 39 / 39 | 122 / 115 / 117 | 9 / 10 / 9 | 115 / 116 / 115 |
| o105 | 30 / 28 / 28 | 94 / 90 / 91 | 10 / 10 / 10 | 86 / 85 / 85 |
| o118 | 8 / 7 / 7 | 15 / 14 / 14 | 5 / 5 / 5 | 51 / 51 / 51 |
| o130 | 1 / 1 / 1 | 12 / 12 / 12 | 5 / 5 / 5 | 23 / 23 / 23 |
| o138 | 4 / 3 / 3 | 47 / 45 / 46 | 8 / 8 / 8 | 75 / 75 / 75 |
| sum | 84 / 78 / 78 | 290 / 276 / 280 | 37 / 38 / 37 | 350 / 350 / 349 |

With the least number of 2:
- The compare files list 6 cleared leftovers in the masked render and 10 in the unmasked one. On every tile and render they list 0 reduced, 0 worse and 0 new leftovers, and 0 new big craters.
- The 6 masked ones are o045 (9734, 2342) and (9343, 2972), o105 (9362, 1291) and (3593, 4008), o118 (3585, 4310) and o138 (6396, 3923). By class they are 4 `NOT_IN_M7_CATALOG`, 1 `SATSTAR_NEAR` and 1 `VETTED_BUT_UNSUBTRACTED`.
- o045 (9734, 2342) is the star that the merge lost in one run and kept in another, depending on the flux ratio of `MERGE_PAIR_RESCUE_RATIO` (the `merge_same_frame_split` module docstring describes it). Its box maximum falls 249 → 13 MJy/sr in both renders (`o045_scan_sfn*_e10*_F212N.txt`).
- o105 (9362, 1291) is site 1 of section 4, accepted as a merge-lost row; it is cleared (201 → below 100 MJy/sr).
- The box scans (13 px; leftovers and craters ≥100 MJy/sr) find 0 regressions in all 20 tile, band and render combinations against e10 (`<tile>_scan_sfn*_e10*_<band>.txt`). The arm without the least number also has 0 in its 20 (`<tile>_scan_sfs*_e10*_<band>.txt`).

**Dips** (`dip_<tile>_<render>_<band>.txt`; same rule as in section 3.11).
- Without the least number, 3 boxes are deeper in the masked render: o045 (6367, 3020), minimum −8.3 → −84.9 MJy/sr, o045 (7476, 2169), −35.0 → −64.3, and o105 (7805, 2674), −28.7 → −54.1. The unmasked render has these three and o045 (10634, 522), −8.4 → −151.2, o045 (8405, 2445) and o138 (8701, 652), −202.2 → −273.4.
- With the least number of 2, one box is deeper: o045 (8405, 2445), in the unmasked render only. Its maximum falls 3435 → 765 MJy/sr and its minimum goes −692 → −1222 MJy/sr.
  - It is a saturated star. e10 has one row there, of flux 49053, matched in 6 frames. The split arm keeps that row, matched in 3 frames, and adds a row of flux 48744, matched in 5 frames and 0.069″ away. The new row lies 0.006″ from the e10 leftover peak at (8404, 2445) (`rows_o045_n2.txt`, `pairs_n2.txt`).
  - Whether the two rows are one star counted twice or two stars was not established.
- o105 (9391, 3359) is shallower in the unmasked render in both arms: minimum −1995 → −143 MJy/sr, maximum 2652 → 82. e10 has rows of flux 48900 and 35165 there, and the split adds a third row of flux 45078, 0.012″ from (9394, 3359) (`rows_o105_n2.txt`).

**Catalog rows** (`pairs_n2.txt`, `pairs_opt.txt`: counts in the vetted F212N tables).
- With the least number of 2, the tables gain 666, 485, 146, 126 and 348 rows on o045, o105, o118, o130 and o138, at most 0.11 % of a tile's rows. Without it they gain 1437, 1104, 428, 351 and 770.
- Pairs of rows closer than 0.1″ whose fainter member has a flux of 1e4 or more go 48 → 51 on o045 and 54 → 55 on o105; the other three tiles are unchanged.
- Two of the four new bright pairs have a flux ratio of 0.8 or more: the o045 (8405, 2445) and o105 (9391, 3359) sites above. The other two are on o045, where existing rows of flux 41350 and 44989 get new neighbours of 12622 and 11221. Neither the box scans nor the dip checks list a change at those two.

**Against the arm without the least number** (`<tile>_sfnfin_vs_sfsfin_compare_<band>.txt`, `<tile>_scan_sfn*_sfs*_<band>.txt`). The masked leftover counts are equal on every tile. In the unmasked render, 4 leftovers that the first arm cleared come back at their e10 values: o045 (4032, 4589) and (11170, 2576), both 124 MJy/sr, o105 (8706, 4695), 102, and o138 (4583, 25), 285. The o045 masked crater that the first arm added is gone.

**F480M.** On all five tiles, the leftover and crater counts of both arms equal e10 in both renders (`<tile>_sfnfin_compare_F480M.txt`).

**Not run together with the floor 40.** These replays keep the F212N companion keep floor at 50, and the floor-40 runs of section 3.11 leave the rule off. The floor acts on the m7 seed list of the fan-out, and the rule acts in the finalize merge. No run has both. The o079 run of section 3.13 is the first with both.

### 3.13 A tile outside the tuning set: o079 against production

Source: `results/o079/`.

**Why.** Every value of the recipe was chosen on o045, o105, o118, o130 and o138. Tile o079 took no part in those choices, so this run tests whether the gains carry over to another tile.

**The run.**
- Recipe m7 on a copy of the production o079 inputs, the m2 to m6 products, read only. The code is the head of this branch, e5db3f2e, so the floor 40 and the same-frame split act together here for the first time.
- The launching environment holds no recipe switch and no recipe option; the recipe applies itself at m7 for this field. The finalize and all 8 fan-out tasks log "recipe gc_treasury_nircam_residual applied at m7: 43 environment settings, 11 options" (`recipe_log_lines.txt`).
- `CRDS_CONTEXT` is `jwst_1596.pmap`, the context of the production 10678 frames (snapshot `results/env/e11_cur_o079.txt`).
- The fan-out, the finalize and the post job ended COMPLETED 0:0 (`o079_sacct.txt`).
- The shared CRDS cache files `server_config` and `bad_files.txt` were rewritten while the run was going (`o079_crds_diff.txt`). The run's jobs set `CRDS_READONLY_CACHE=1`; the writer was not identified.

**Renders** (`renders_masked_fraction.txt`):
- `e11cfin`: the finalize render, with the footprint mask. It is NaN on 11.92 % of the finite F212N data pixels and 14.65 % of the F480M ones.
- `e11cnm`: the same render with every `MERGEDCAT_FOOTPRINT_MASK_*` switch unset.
- `e11prod`: the production residual i2d of o079, modified 2026-11-08, scored with the same scripts. It has no footprint mask, so `e11cnm` is its like-for-like comparison.

**Scores** (`o079_compare_<band>.txt`; production → recipe):

| band | render | leftovers ≥100 | leftovers ≥200 | leftovers ≥1000 | big craters ≥50 | big craters ≥200 |
|---|---|---|---|---|---|---|
| F212N | masked | 250 → 19 | 152 → 3 | 102 → 0 | 433 → 3 | 130 → 0 |
| F212N | unmasked | 250 → 60 | 152 → 24 | 102 → 10 | 433 → 53 | 130 → 24 |
| F480M | masked | 220 → 7 | 169 → 1 | 81 → 0 | 79 → 0 | 41 → 0 |
| F480M | unmasked | 220 → 147 | 169 → 130 | 81 → 87 | 79 → 40 | 41 → 37 |

- F212N unmasked: the compare file lists 195 of the 250 production leftovers ≥100 MJy/sr as cleared and 4 new ones, all `SATSTAR_NEAR`; the brightest is 494 MJy/sr at (6122, 1568). It lists 9 new big craters, 2 of them with a depth of 200 MJy/sr or more.
- F480M unmasked: 97 of the 220 production leftovers are cleared and 23 are new, 22 of them `SATSTAR_NEAR`; the brightest is 9563 MJy/sr at (739, 733). There are 18 new big craters, 16 of them ≥200 MJy/sr. Of the 130 unmasked leftovers ≥200 MJy/sr, 119 are `SATSTAR_NEAR`.
- The box scans (13 px; leftovers and craters ≥100 MJy/sr) find 0 regressions against production in all four band and render combinations (`o079_scan_<render>_e11prod_<band>.txt`). Every feature of the recipe renders has a production feature in its box that is ≥100 MJy/sr or within a factor 1.5. In F480M unmasked, 3 leftovers and 1 crater are more than 1.5 times the production feature of their box, which is itself ≥100 MJy/sr.

**Dips** (`dip_o079_<render>_<band>.txt`; the rule of section 3.11: a box is deeper when its minimum falls by more than 25 MJy/sr and reaches −50 MJy/sr or below).
- Masked: F212N 48 deeper and 273 shallower boxes; F480M 0 deeper and 168 shallower.
- Unmasked: F212N 2226 deeper and 1370 shallower; F480M 222 deeper and 1272 shallower.
- Of the unmasked deeper boxes, 2188 of 2226 in F212N and all 222 in F480M touch the footprint mask: the masked render has a NaN pixel in the box (`dip_mask_share.txt`). Of the 38 F212N boxes away from the mask, 2 are deeper by more than 100 MJy/sr.
- Outside the mask, the pixel difference of the unmasked render minus production has a median of 0.00 MJy/sr in F212N and 0.01 MJy/sr in F480M. The deeper dips are local to the regions the mask covers; the background level is unchanged.
- The same holds on o105 for e10 against production (`dip_o105_e10nm_F212N.txt`, `dip_o105_e10fin_F212N.txt`, `dip_mask_share.txt`): F212N unmasked 2585 deeper boxes, 2549 of them touching the mask; masked 44 deeper. Sections 3.11 and 3.12 measured dips against e10 only, so this effect was first measured here.

**What this shows.**
- On a tile outside the tuning set, the masked F212N leftovers ≥100 MJy/sr fall 250 → 19. On the four tuning tiles of section 3.2 they fell 702 → 79.
- The unmasked renders show what the fits do without the mask. In F212N, leftovers fall 250 → 60 and big craters 433 → 53. In F480M, 119 of the 130 leftovers ≥200 MJy/sr sit at saturated stars, and the count ≥1000 MJy/sr rises 81 → 87.
- Around saturated stars, the unmasked residuals have deeper negative regions than production; the masked render covers them.
- One tile, one run. The production render is the code of 2026-11-08, so the comparison measures the whole recipe together with every other change to the code since then.

## 4. Known accepted sites

| site | band, render | value (MJy/sr) | cause | status | source |
|---|---|---|---|---|---|
| o045 (788,2389) | F212N unmasked, crater | depth 163 in e8nm; 87 in opt2nm and ctl6fin | #1395: the merge leaves out an exposure-6 row that fitted 0.40 of its box, and the larger flux deepens an existing over-subtraction | accepted 2026-12-03; all 81 pixels of its box are NaN in the masked render | e2e8 excerpt |
| o045 (2612,2415) | F212N unmasked, leftover | residual max 146 in e8nm; 7 in opt2nm and ctl6fin | #1394 adds an exposure-1 row next to a single-exposure satstar; the merge and `replace_saturated` then lose the real star | cleared by guard A (#1414): box max 139 → 8 in the e8g replay (section 3.9) and again in e9 under the whole recipe (section 3.10) | e2e8 excerpt, `results/e2e8g/`, `results/e2e9/` |
| o118 (220,4407), site 10 | F212N, leftover | 3×3 max 427.5 (e8) → 268.9 (e9); 13×13 max 349.4 in e9 | two-component site with one fitted row. The new row's core is over-subtracted (−85, −90). A residual of 349 remains 2.2 px away at (218,4406), where residual/data ≈ 0.59. The leftover rule does not count it. | accepted 2026-12-04 as a known two-component site | `pr1413_o118_comment.md`, `results/e2e9/sites.md` |
| o105 (9362,1291), site 1 | F212N masked, leftover | 201 | merge-lost row; it needs a merge split of two components 0.7 FWHM apart | accepted 2026-12-03; cleared by the same-frame split in both split replays (section 3.12) | diag12 excerpt (table, item 3), `results/split/` |
| o105 (5368,4587), site 6 | F212N masked, leftover | 345 | real unseeded star in one exposure, with one DO_NOT_USE pixel at the core; no F480M frame covers it | accepted 2026-12-03 | diag12 excerpt |
| o118 (330,111), site 7 | F212N masked, leftover | 939 | real unseeded star in one exposure; the F480M row lies at 0.012″ | accepted 2026-12-03 | diag12 excerpt |
| o105 (7030,3275) and (6529,3558), sites 2 and 3 | F212N masked, leftovers | 254, 245 | F212N-only elongated knots, likely line emission | counted apart by the KNOT flag (section 3.4) | diag12 excerpt (item 2) |
| o118 (637,3732) and (641,3740), sites 8 and 9 | F212N masked, leftovers | 308, 203 | they appear in the masked renders only, at the mask edge of a star 8.1 px away whose satstar fits were rejected; the "collapsed fit" mask rule as tested is not adopted (diag12 excerpt, item 4) | accepted 2026-12-04 as mask-edge sites | diag12 excerpt |

Checked in e9 (section 3.10):
- **o138 (7366,4240), site 12** (unsubtracted fraction 0.80, so it passes the 0.7 floor) is cleared.
  - Its 3×3 maximum falls 291.0 → 13.4 MJy/sr, and its masked box maximum 287 → 74.
  - The floor added a bright seed 0.61 px from it and a vetted row of flux 3630 at 0.59 px.
- **o045 (788,2389)**: the o045 crater counts are unchanged in e9, and the scans find no crater regression.
- **o045 (2612,2415)**: cleared, as listed in the table.

The two vetted rows that e9 loses are listed under "Known side effects" in section 3.10.

## 5. Decisions

Nothing is pending from the runs: e9 has run, and guard A has been part of the recipe since
2026-12-04.

Decided 2026-12-12:
- **Same-frame split on, with a least number of 2 matched frames.** The recipe sets `MERGE_SAME_FRAME_SPLIT=1` and `MERGE_SAME_FRAME_SPLIT_NMATCH_MIN=2`. #1456 is merged into the integration branch; its code defaults stay off.
  - The evidence weighed (section 3.12): on five tiles it clears 6 masked and 10 unmasked F212N leftovers ≥100 MJy/sr, among them o045 (9734, 2342) and site 1 of section 4. It adds no leftover or big crater and leaves F480M unchanged. One unmasked box is deeper, at the saturated star o045 (8405, 2445).
  - The combination with the floor 40 has not been run; the user chose to release the five test tiles without a combined run.

Decided 2026-12-11:
- **F212N companion keep floor 40.** The recipe sets `--manual-m7-seed-own-band-companion-keep-snr=F212N=40,F480M=0`.
  - The evidence weighed (section 3.11): on five tiles the lower floor clears 25 masked and 29 unmasked F212N leftovers ≥100 MJy/sr. It adds no leftover, big crater or deeper dip, and leaves F480M unchanged.

Decided 2026-12-04:
- **Code default of guard A: opt-in.** `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD` stays off by default
  in #1414, which is not changed, and the recipe sets it to `1`.
  - The evidence weighed: in e8g and e9 the guard clears o045 (2612,2415) and adds no feature
    ≥100 MJy/sr; it loses the o105 F212N row of flux 199 (section 3.10, "Known side effects").
- **This PR is ready for review.** The 26 code PRs of section 2 stay draft.

The merges and the six conflict resolutions stay with the maintainer.

## 6. Files

- `results/env/`: environment snapshots, with scratch paths written as `<scratch>`.
  - `e8_opt_<tile>.txt`: e2e8, the five tiles.
  - `e8g_opt_<tile>.txt`: the guard A replay, o045, o105 and o138.
  - `pair7_P_fanout_o105.txt`, `pair7_P_finalize_o105.txt`.
  - `pair8_P_fanout_o118.txt`, `pair8_P_finalize_o118.txt`, `pair8_X_finalize_o118.txt`.
  - `e9_opt_<tile>.txt`: e9, the five tiles.
- `results/e2e8/`:
  - `score_tables.md` (all tiles and renders);
  - `knot_table_e8.md`, `knot_table_e7.md`, `knot_counts_e8.json`;
  - `e2e8_result_excerpt.md` (lines 1–110 and 306–347 of the e2e8 working notes).
- `results/e2e8g/` (guard A replay):
  - `guardA_replay_excerpt.md`: the "Guard A" section of the e2e8 working notes;
  - `guard_rows.txt`, `extra_rows.txt`, `xband_rows.txt`, `diff_sites.txt`;
  - per tile: `<tile>_guard_log.txt`, `<tile>_compare_F212N.{txt,json}`, `<tile>_scan_*_F212N.txt`;
  - `opt_<tile>_sacct.txt`, `post_sacct_final.txt`, `opt_<tile>_crds_diff.txt`.
- `results/e2e9/` (the whole recipe, five tiles; section 3.10):
  - `e2e9_result_excerpt.md` (the e9 working notes) and `e2e9_recipe_excerpt.md` (tree, environment, command line);
  - per tile and band: `<tile>_compare_<band>.{txt,json}` (scores) and `rows_<tile>_<band>.{txt,json}` (vetted and raw rows added and lost, bright seeds, the switch nearest each scan feature);
  - box scans: `<tile>_scan_<e9 render>_<reference render>_<band>.txt`, against e8 on all tiles and against e8g on o045, o105 and o138 in F212N;
  - `sites.md`, `sites.json` (pair sites 4, 5, 10, 11, 12);
  - `knot_table_e9.md`, `knot_counts_e9.json`;
  - per tile: `<tile>_guard_log.txt` (the `replace_saturated` lines of the finalize log), `opt_<tile>_crds_diff.txt`;
  - `fanout_switch_lines.txt` (the floor and exclusion lines of the fan-out logs), `masked_fraction_lines.txt`;
  - `e9_sacct_final.txt` (all 50 jobs).
- `results/f40/` (the F212N keep floor 40; section 3.11):
  - per tile and band: `<tile>_compare_<band>.{txt,json}` (scores of the floor-50 and floor-40 renders);
  - box scans: `<tile>_scan_<floor-40 render>_<floor-50 render>_<band>.txt`;
  - dip checks: `dip_<tile>_<floor-40 render>_<band>.txt`;
  - `seed_meta_rows.txt` (seeds kept by the exemption and vetted row counts), `f40_sacct.txt` (the 40 f40 jobs).
- `results/env/` also holds `e10_opt_<tile>.txt`, `f40_opt_<tile>.txt`, `xseed_opt_o105.txt`, `xseed_opt_o105_finalize.txt` and `xseedG_opt_o105.txt` (section 3.11).
- `results/split/` (the same-frame split; section 3.12):
  - per tile and band: `<tile>_sfsfin_compare_<band>.{txt,json}` (split against e10), `<tile>_sfnfin_compare_<band>.{txt,json}` (split with 2 frames against e10), `<tile>_sfnfin_vs_sfsfin_compare_<band>.{txt,json}` (the two arms), and `o045_sfcfin_compare_<band>.{txt,json}` (control against e10);
  - box scans: `<tile>_scan_<render>_<reference render>_<band>.txt`;
  - dip checks: `dip_<tile>_<render>_<band>.txt`;
  - `split_log_lines.txt` (the rule's finalize log lines), `split_sacct_final.txt` (the 33 jobs);
  - `pairs_n2.txt`, `pairs_opt.txt` (row counts and close pairs of the vetted F212N tables), `rows_o045_n2.txt`, `rows_o105_n2.txt` (the rows near the sites of section 3.12).
- `results/env/` also holds `split_opt_<tile>.txt`, `split_n2_<tile>.txt` and `split_ctl_o045.txt` (section 3.12).
- `results/o079/` (the tile outside the tuning set; section 3.13):
  - `o079_compare_<band>.{txt,json}` (production against both recipe renders);
  - box scans: `o079_scan_<render>_e11prod_<band>.txt`;
  - dip checks: `dip_o079_<render>_<band>.txt`, and for o105 `dip_o105_e10nm_F212N.txt`, `dip_o105_e10fin_F212N.txt`; `dip_mask_share.txt` (deeper boxes touching the mask, and the pixel difference outside it);
  - `renders_masked_fraction.txt`, `recipe_log_lines.txt`, `o079_sacct.txt`, `o079_crds_diff.txt`.
- `results/env/` also holds `e11_cur_o079.txt` (section 3.13).
- `results/pair7_o105/`: `deltas.json`, `sites.json`, `newrows.json`, `brick_purity.md`.
- `results/pair8_o118/`:
  - `deltas.json`, `sites.json`, `newrows.json`, `support.json`;
  - `excl_o105.json` (the exclusion applied offline to the pair7 seeds);
  - `brick_purity_excl.md`;
  - `pr1413_o118_comment.md` (the comment posted on #1413).
- `results/diag12/`:
  - `diag12_result_excerpt.md`: the twelve masked leftovers ≥200 MJy/sr of the stacked render, their groups and the follow-ups, including the KNOT rule;
  - `diag12_pair_tests_excerpt.md`: the o105 and o118 fraction-floor tests, the #1413 code notes, the offline exclusion checks.
- `results/merge/`:
  - `pr_bases.tsv`, `scan_prs.txt`, `conflict_file_overlap.txt`, `conflict_file_overlap_1414.txt`;
  - `trial_merge_with_1414_on_72337839.txt` (order A), `trial_merge_with_1414_last_on_72337839.txt`, `trial_merge_1414_alone_on_72337839.txt`;
  - `trial_merge_on_72337839.txt`, `trial_merge_on_803d0794.txt`, `…_orderB.txt`, `…_orderC.txt` (without #1414);
  - `pr_lines_in_recipe_tree.txt` (against 2c76082c), `pr_lines_in_reference_branch.txt` (against 77160018), `pr_lines_in_integration_branch.txt` (against 676e6e0a).
  - `pr_lines_removed_later.txt`: for each nonzero count, which later order-A PR removes each absent line.
- `results/runtime_sacct.txt`.
- `scripts/`:
  - `scan_prs.sh`: for each recipe variable or option, whether origin/main has it and which open PR's own commits add it, by `git log -S` over base..head.
  - `trial_merge.sh`.
  - `pr_lines_in_tree.sh`.
  - `verify_counts.sh`.
  - The scripts need `SCR` set to a scratch directory, and are local helpers that push nothing. `REPO` defaults to the clone they were run from.
