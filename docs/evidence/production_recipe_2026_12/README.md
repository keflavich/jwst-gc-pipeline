# Production recipe, 2026-12: m7 residual cleanup for F212N and F480M

This folder records the m7 cataloging recipe adopted on 2026-12-04 for the gc-treasury
10678 tiles in F212N and F480M. It is the e2e7 recipe, plus the switches of the e2e8 run
(per-band footprint-mask K, snowball veto, SATURATED negative-pixel mask "Fix A"), plus the
per-band fraction floor of the bright seed window with a 3 px satstar exclusion (#1413), plus the
single-exposure guard of the `replace_saturated` second pass (guard A, #1414).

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
- **No finished run has used the whole recipe in one code tree.** Section 1.4 says which run carried which part.
- **Pending:** e9, the whole-recipe run on the reference branch (section 5).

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
| `--manual-m7-seed-own-band-companion-keep-snr` | `F212N=50,F480M=0` | #1377 | no |
| `--manual-m7-seed-own-band-companion-keep-fwhm` | `1.5` | #1377 | no |
| `--manual-seed-round-bright-max` | `1.5` | #1376 | no |
| `--manual-seed-round-bright-snr-min` | `F212N=30,F480M=100` | #1376 | no |
| `--manual-seed-round-bright-frac-min` | `F212N=0.7,F480M=0.7` | #1376 (one value for all bands), #1413 (band pairs) | no |
| `--manual-seed-round-bright-satstar-excl-px` | `3` | #1413 | no |

Notes:
- The keep radius `1.5` is also the default at the head of #1377 (commit 39cfac28).
  - The trees that ran e2e7 and e2e8 carry the older default, 1.75.
  - The recipe passes 1.5 explicitly, so both give the same value.
- The code defaults of the two #1413 options stay at 0.9 and 0 (off).

Sources: `results/env/e8_opt_o105.txt` (first eight options) and
`results/env/pair8_P_fanout_o118.txt` (all ten). "PR that introduces it" and "on main" come from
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
| `MERGEDCAT_FOOTPRINT_MASK_KFAC` | `F212N=4,F480M=3` | #1361 (one value), #1406 (band pairs) | footprint mask of the residual render |
| `MERGEDCAT_FOOTPRINT_MASK_MARGIN_PX` | `2` | #1361 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_RING_FLUX_MIN` | `1e6` | #1364 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_RING_RADIUS_PX` | `25` | #1364 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_REJECTED` | `1` | #1370 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_DQSAT_PX` | `4` | #1372 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_EDGE_PX` | `8` | #1373 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_RING2_FLUX_MIN` | `3e4` | #1375 | footprint mask |
| `MERGEDCAT_FOOTPRINT_MASK_RING2_RADIUS_PX` | `8` | #1375 | footprint mask |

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

| part | e2e8 (`e8`, five tiles) | e8g (guard A replay: o045, o105, o138) | pair7 P (o105) | pair8 P8 (o118) | e9 (pending; five tiles) |
|---|---|---|---|---|---|
| code tree | af8c0d24 (local) | af8c0d24 + 8dcb3ff1 + 1a901540 (local) | ba0e5f41 (local) | 0819e954 (local) | `recipe-2026-12-reference` @ 77160018 |
| stages | fan-out, finalize, renders | finalize and renders, on copies of the e8 fan-out products | fan-out, finalize, renders | fan-out, finalize, renders | opt arm |
| e7 options and environment | yes | yes | yes | yes | yes |
| `MERGEDCAT_FOOTPRINT_MASK_KFAC` | `F212N=4,F480M=3` | `F212N=4,F480M=3` | `4` | `4` | `F212N=4,F480M=3` |
| snowball veto 0.05 | fan-out, finalize, renders | as e8 | finalize, renders | finalize, renders | yes |
| Fix A (`NEGATIVE_PIXEL_MASK_SATURATED_*`) | fan-out, finalize, renders | as e8 | renders | renders | yes |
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
- No finished run has used the reference branch.

Sources:
- `results/env/` (the e8, e8g, pair7 and pair8 snapshots);
- the e2e8 excerpt and `results/e2e8g/guardA_replay_excerpt.md`;
- `results/pair8_o118/pr1413_o118_comment.md`;
- for e9, the plan of 2026-12-04 in section 5.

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
| #1377 | 6 / 233 | Commit 39cfac28 of the PR head changes the default keep radius from 1.75 to 1.5 and its help text. The recipe passes 1.5. |
| #1376 | 8 / 438 | The six lines listed are lines that #1413's own diff removes or rewrites (band-pair parsing of the fraction floor). |
| #1366, #1394 | 1 / 371, 1 / 104 | One function signature, where the tree joins both new parameters on one line. |
| #1368 | 8 / 42 | The environment parsing that #1369's `_fraction` helper replaces. |

Counts that are not explained: the intermediate stack PRs #1360, #1361, #1364, #1367, #1370,
#1374, #1375 and #1392, at 30, 26, 27, 10, 33, 23, 1 and 2 lines. Each of them has
later PRs stacked on it or merged after it that edit the same files. Only #1368 was checked line by line.

The same script against the reference branch 77160018 (`results/merge/pr_lines_in_reference_branch.txt`) gives:
- the same count for every PR above;
- for #1414, 0 of its 76 added code lines absent.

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

## 4. Known accepted sites

| site | band, render | value (MJy/sr) | cause | status | source |
|---|---|---|---|---|---|
| o045 (788,2389) | F212N unmasked, crater | depth 163 in e8nm; 87 in opt2nm and ctl6fin | #1395: the merge leaves out an exposure-6 row that fitted 0.40 of its box, and the larger flux deepens an existing over-subtraction | accepted 2026-12-03; all 81 pixels of its box are NaN in the masked render | e2e8 excerpt |
| o045 (2612,2415) | F212N unmasked, leftover | residual max 146 in e8nm; 7 in opt2nm and ctl6fin | #1394 adds an exposure-1 row next to a single-exposure satstar; the merge and `replace_saturated` then lose the real star | guard A (#1414), now in the recipe, clears it in the e8g replay (box max 139 → 8, section 3.9); e9 checks it under the whole recipe | e2e8 excerpt, `results/e2e8g/` |
| o118 (220,4407), site 10 | F212N, leftover | 3×3 max 427 → 349 under the recipe floor | two-component site with one fitted row. The new row's core is over-subtracted (−85, −90). A residual of 349 remains 2.2 px away at (218,4406), where residual/data ≈ 0.59. The leftover rule does not count it. | accepted 2026-12-04 as a known two-component site | `pr1413_o118_comment.md`, `sites.json` |
| o105 (9362,1291), site 1 | F212N masked, leftover | 201 | merge-lost row; it needs a merge split of two components 0.7 FWHM apart | accepted 2026-12-03 | diag12 excerpt (table, item 3) |
| o105 (5368,4587), site 6 | F212N masked, leftover | 345 | real unseeded star in one exposure, with one DO_NOT_USE pixel at the core; no F480M frame covers it | accepted 2026-12-03 | diag12 excerpt |
| o118 (330,111), site 7 | F212N masked, leftover | 939 | real unseeded star in one exposure; the F480M row lies at 0.012″ | accepted 2026-12-03 | diag12 excerpt |
| o105 (7030,3275) and (6529,3558), sites 2 and 3 | F212N masked, leftovers | 254, 245 | F212N-only elongated knots, likely line emission | counted apart by the KNOT flag (section 3.4) | diag12 excerpt (item 2) |
| o118 (637,3732) and (641,3740), sites 8 and 9 | F212N masked, leftovers | 308, 203 | they appear in the masked renders only, at the mask edge of a star 8.1 px away whose satstar fits were rejected; the "collapsed fit" mask rule as tested is not adopted (diag12 excerpt, item 4) | accepted 2026-12-04 as mask-edge sites | diag12 excerpt |

To be checked in e9 (section 5):
- **o138 (7366,4240), site 12** (287 MJy/sr, unsubtracted fraction 0.80):
  - It passes the 0.7 floor at that gate.
  - No finished run has tested it under the floor.

## 5. Pending

- **e9, the whole-recipe run** (planned 2026-12-04, 8–12 h; its results will be added to this PR):
  - tree: `recipe-2026-12-reference` @ 77160018;
  - tiles: o045, o105, o118, o130, o138, opt arm;
  - environment: section 1.2, with `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD=1`;
  - options: section 1.1, with `--manual-seed-round-bright-frac-min=F212N=0.7,F480M=0.7` and `--manual-seed-round-bright-satstar-excl-px=3`;
  - checks: the tables of section 3, o045 (2612,2415) and (788,2389), and o138 site 12.

Guard A is no longer pending. It was added to the recipe on 2026-12-04, after the e8g replay
(section 3.9) showed no new feature ≥100 MJy/sr.

## 6. Files

- `results/env/`: environment snapshots, with scratch paths written as `<scratch>`.
  - `e8_opt_<tile>.txt`: e2e8, the five tiles.
  - `e8g_opt_<tile>.txt`: the guard A replay, o045, o105 and o138.
  - `pair7_P_fanout_o105.txt`, `pair7_P_finalize_o105.txt`.
  - `pair8_P_fanout_o118.txt`, `pair8_P_finalize_o118.txt`, `pair8_X_finalize_o118.txt`.
- `results/e2e8/`:
  - `score_tables.md` (all tiles and renders);
  - `knot_table_e8.md`, `knot_table_e7.md`, `knot_counts_e8.json`;
  - `e2e8_result_excerpt.md` (lines 1–110 and 306–347 of the e2e8 working notes).
- `results/e2e8g/` (guard A replay):
  - `guardA_replay_excerpt.md`: the "Guard A" section of the e2e8 working notes;
  - `guard_rows.txt`, `extra_rows.txt`, `xband_rows.txt`, `diff_sites.txt`;
  - per tile: `<tile>_guard_log.txt`, `<tile>_compare_F212N.{txt,json}`, `<tile>_scan_*_F212N.txt`;
  - `opt_<tile>_sacct.txt`, `post_sacct_final.txt`, `opt_<tile>_crds_diff.txt`.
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
  - `pr_lines_in_recipe_tree.txt` (against 2c76082c), `pr_lines_in_reference_branch.txt` (against 77160018).
- `results/runtime_sacct.txt`.
- `scripts/`:
  - `scan_prs.sh`: for each recipe variable or option, whether origin/main has it and which open PR's own commits add it, by `git log -S` over base..head.
  - `trial_merge.sh`.
  - `pr_lines_in_tree.sh`.
  - The scripts need `SCR` set to a scratch directory, and are local helpers that push nothing.
