<!-- Excerpt of the e2e8 working notes (<scratch>/e2e8/RESULT.md, section "Guard A", read 2026-12-04), copied unchanged except one quality-cut file name, which is written as its suffix and proposal because the repository forbids the literal token. The result files it names as results/... are copied in this folder (results/e2e8g/); the environment snapshots are results/env/e8g_opt_<tile>.txt. -->

## Guard A (user answer 2026-12-03 h): single-exposure guard for the second pass

**Code.** PR #1414 (draft, base `main`), branch `satstar-replace-single-exposure-guard`,
head bd78321f (commits 21e19659 guard, 851c3990 placement after the vetoes, bd78321f docs:
the replay result below). Env switch `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD`,
off by default (`1/true/yes/on` on; blank/`0/false/no/off` off; anything else raises
`ValueError`).

- Rule: a pair made by the mutual-nearest second pass of `replace_saturated`
  (0.05-0.108" in F212N) is not written when the satstar has `n_frames_fit` 1 and the
  daophot row has `nmatch` >= 3. The row keeps its photometry and the satstar is appended
  as its own row. The tight pass is unchanged.
- Threshold 3: the merged row does not record which exposures it averaged, so `nmatch` >= 3
  is the condition under which at least 2 exposures differ from the satstar's landing
  exposure.
- Placement: after the faint-replacement guard (and, on trees that carry #1410, after the
  snowball veto), on the second-pass pairs that would still overwrite their row. Log line
  per `replace_saturated` call and band: "single-exposure guard (...) kept N of M
  second-pass daophot row(s) in <band>".
- **Revision.** 21e19659 put the guard inside the second pass, ahead of the vetoes. The first
  replay (jobs 54099419/21/23, cancelled at 23:03) logged "kept 25 of 181" for o045 F212N
  where the census predicted 3. The snowball veto restored 48 daophot rows in e8 and 26 in
  that replay, so 22 of the 25 guarded pairs were snowball pairs the veto removes anyway;
  that placement would also have appended satstars that the faint-replacement guard holds
  back. 851c3990 moves the guard after the vetoes; the replays were restarted on it.
- Tests (`TestSingleExposureReplaceGuard`, o045 geometry: F212N, FWHM 0.072", sep 0.066",
  satstar 11366, ratio 0.155, one-exposure satstar against a 3-exposure row): default off
  overwrites; on keeps the row and appends the satstar; stable under a second call;
  (n_frames_fit, nmatch) = (2,3), (1,2), (1,1) still replace; tight pass at 0.03" untouched;
  a faint-guarded pair is neither counted nor appended; missing count columns; env parsing;
  veto mask. On 851c3990 (Slurm, `pytest_one.sbatch`): lints 19 passed (54100222),
  `test_merge_catalogs_regressions.py` 89 passed (54100223), satstar ensemble/sibling/
  obs-scoping/phase-selection 142 passed (54100224). Integration tree: merge regressions +
  snowball veto tests 157 passed (54100251).
  On bd78321f (docs only): lints 19 passed (54116185). CI: pytest passed on 851c3990
  (51m39s); bd78321f pytest passed (53m58s, 2026-12-04T07:57:22Z). Validation comment posted on #1414 (issuecomment-7404221527).
- Docs: `SATURATED_PIXEL_HANDLING.md` section 6 bullet after "Merged catalog" (o045 numbers,
  8-row census, replay result), env-table row.

### Replay (finalize only, o045 / o105 / o138)

- Tree `<scratch>/wt_e2e8g` = wt_e2e8 af8c0d24 + 8dcb3ff1 (21e19659 on this tree) + 1a901540
  (local integration of 851c3990: guard after the vetoes, tests, docs). Tests on 1a901540:
  merge regressions + snowball-veto tests 157 passed (54100251).
- Env `<scratch>/e2e8g/env_g.sh` = `e2e8/env_common8.sh` + `e2e8/env_opt8.sh` (unchanged) +
  `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD=1`, `PIPE_ROOT` = wt_e2e8g.
- Products: the e8 fan-out products copied to `<scratch>/e2e8g/opt/<tile>` (copies
  54100228/29/30); finalize 54100565 / 54100567 / 54100569; post (renders masked = `e8gfin`,
  unmasked = `e8gnm`) 54100566 / 54100568 / 54100571; analysis 54115818, 54115820, 54116105,
  54116263. All COMPLETED 0:0. Nothing under `e2e8/` was modified (reads only).

**Guard log, F212N** (kept N of M second-pass pairs; `replace_saturated` runs per module in
the per-band merge and again in the cross-band merge):

| tile | per-band nrca | nrcb | merged | cross-band nrca | nrcb | merged |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| o045 | 3 / 145 | 0 / 139 | 3 / 278 | 1 / 1 | 0 / 0 | 1 / 1 |
| o105 | 4 / 138 | 1 / 121 | 5 / 257 | 3 / 3 | 0 / 0 | 3 / 3 |
| o138 | 0 / 48 | 2 / 52 | 2 / 99 | 0 / 0 | 1 / 1 | 1 / 1 |

F480M: 0 in every call (largest M: 13). The per-band merged calls guard **10** pairs; the
census of the final per-band tables found 8. The two extra pairs (below, rows 9-10) have their
satstar 0.93" (o105) and 0.86" (o138) from a brighter `replaced_saturated` row (fluxes 54176
and 1.19e6). Without the guard, the post-merge satstar dedup (`_clean_offfov_dups_and_offfield`)
deleted the overwritten row, so the row is absent from the e8 table and the census missed it.
With the guard the dedup deletes the appended satstar row and the daophot row stays.

**The 10 pairs.** D = daophot row, S = satstar. "e8" = without the guard. Box = 13 px
max/min of the F212N residual at D (MJy/sr), unmasked render (`nm`); in the masked render all
10 boxes are covered by the K=4 footprint mask in both runs.

| # | tile | D render x,y | D flux | satstar flux | sep (") | nmatch | snf | e8: D row | e8g: D row | e8g: satstar row | box nm at D, e8 -> e8g |
| --- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- | :--- | :--- |
| 1 | o045 | 3344,2071 | 790 | 7862 | 0.071 | 3 | 1 | overwritten; phantom veto drops it from vetted | kept, vetted | appended at S; phantom veto (core_rel 0.011) drops it from vetted | 69/1 -> 10/-3 |
| 2 | o045 | 2612,2416 | 1765 | 11366 | 0.066 | 4 | 1 | overwritten (vetted at satstar flux) | kept, vetted | appended, vetted | 146/-45 -> 11/-9 |
| 3 | o045 | 1409,2401 | 695 | 6746 | 0.062 | 3 | 1 | overwritten (vetted) | kept, vetted | appended, vetted | 64/-10 -> 13/1 |
| 4 | o105 | 9184,2346 | 970 | 10054 | 0.068 | 5 | 1 | overwritten (vetted) | kept, vetted | appended, vetted | 65/-153 -> 18/-145 |
| 5 | o105 | 2011,2054 | 638 | 5936 | 0.107 | 5 | 1 | overwritten; phantom veto drops it | kept, vetted | appended; phantom veto drops it | 52/-10 -> 22/-11 |
| 6 | o105 | 2827,2062 | 1294 | 25997 | 0.054 | 3 | 1 | overwritten (vetted) | kept, vetted | appended, vetted | 107/-28 -> 28/-12 |
| 7 | o105 | 1833,2072 | 1136 | 20993 | 0.060 | 3 | 1 | overwritten; phantom veto drops it | kept, vetted | appended; phantom veto drops it | 105/-5 -> 33/-9 |
| 8 | o138 | 8408,2688 | 822 | 4125 | 0.089 | 5 | 1 | overwritten (vetted) | kept, vetted | appended, vetted | 64/-3 -> 12/-1 |
| 9 | o105 | 1966,2406 | 81 | 12221 | 0.071 | 5 | 1 | overwritten, then deleted by the dedup | kept, vetted | deleted by the dedup | 25/-4 -> 25/-4 (peak pixel 19.0 -> 12.0) |
| 10 | o138 | 9347,2538 | 421 | 6199 | 0.087 | 4 | 1 | overwritten, then deleted by the dedup | kept, vetted | deleted by the dedup | 59/4 -> 59/4 (peak pixel 43.2 -> 7.9) |

(snf = satstar `n_frames_fit`; the -153/-145 minimum at row 4 and the 25 and 59 maxima at rows
9-10 come from other features in the same box.) Sources: `results/guard_rows.txt`,
`results/extra_rows.txt`, `results/diff_sites.txt`; the phantom-veto lines are in the finalize
logs ("phantom row ... satstar_nframes=1 core_rel=...").

- **Real star kept:** yes, all 10 daophot rows are in the per-band raw and vetted tables at
  their own fluxes (81-1765), `replaced_saturated` 0, positions within 2 mas of the daophot
  position. In e8, rows 1, 5, 7, 9, 10 had no vetted row at D or S, and rows 2,
  3, 4, 6, 8 had a row carrying the satstar's flux (4125-25997) and position (0.054-0.089" off).
- **Where the satstar's light goes:** the satstar is appended as its own `replaced_saturated`
  row at S, with the position and flux the second pass wrote without the guard (rows 1-8). In
  the render its light stays in the per-frame satstar model, as in e8 (post log: "satstar cover
  test = accepted", accepted-fit rule in 48 of 48 o045 F212N frames). The residual difference map
  (|e8g - e8| > 1 MJy/sr, `results/diff_sites.txt`) has regions only at the 10 D positions and at
  one vetting change (below), and every D region gets lower; so the subtraction of the satstar's
  light is unchanged and the guard adds the real star's model. The phantom-satstar veto drops the
  appended satstar row from vetted for rows 1, 5, 7 (as it dropped the overwritten row in e8);
  the dedup deletes it for rows 9-10.
- **Cross-band catalog** (merged module, `basic_merged_indivexp_photometry_tables_merged_resbgsub_hybpsf_m7_<tile>.fits`;
  `results/xband_rows.txt`): all 10 daophot rows are in the e8g table at their F212N fluxes,
  `replaced_saturated_f212n` 0, within 2 mas of D; e8 has no row within 0.03" of any D. In the
  quality-cut table (`_qualcuts_oksep` suffix, proposal 10678) 7 of the 10 are present (rows 5, 9, 10 are cut). Row counts
  e8 -> e8g: full +3 / +3 / +2 (o045 / o105 / o138), qualcuts +3 / +1 / +1; the o105 full count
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

