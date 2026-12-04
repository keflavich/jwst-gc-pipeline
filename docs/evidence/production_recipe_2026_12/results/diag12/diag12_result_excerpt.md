<!-- Excerpt of the diag12 working notes (<scratch>/diag12/RESULT.md, 2026-12-03/04), copied for the production recipe evidence. Scratch script names were replaced by descriptions; lines left out are marked [...]. -->
# diag12: the 12 masked leftovers >= 200 MJy/sr of the stacked render (2026-12-03)

**Task.** Offline diagnosis of the masked leftovers >= 200 MJy/sr in the current best four-tile render. That is the stacked Fix A + veto render on tree `wt_vetoneg_e7` (ba0e5f41), score tags `onvn` (F212N, 11 sites) and `onvf` (F480M, 1 site). Analysis only: no code change, no push, no rerun.


[... method lines left out ...]

## Table

Peaks are in MJy/sr. "group" is the group number of the four-tile README section "Cause of each remaining leftover". The peaks are identical to the e7fin values, so the Fix A + veto stack changes none of the 12. Ten of the 12 are also in production; sites 8 and 9 exist only in masked renders.

| # | tile band | (x, y) | RA, Dec (deg) | resid / data / model | r/d | score class | nearest rows (sep ", flux, nmatch/good) | frames: SAT/JUMP/DNU at site | other band: peak ratio F480M/F212N (stars 10-90 %) | earlier census | group | class | switch that clears it |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | o105 F212N | (9362, 1291) | 266.651765, −28.591012 | 201 / 251 / 105 | 0.80 | VETTED_BUT_UNSUBTRACTED | m7 0.044, 1221, 5/3 (qfit 0.155); seed 0.021, 2108; i2dseed 0.060, 301 | 6 frames: 4 full (0/0/0, one frame JUMP 2), 2 at the detector edge (13 and 21 DNU/NaN px) | 0.207 (0.134-0.283); F480M row 0.02", 784 | e2e5 trace "mergepair" | 5 | merge-lost row | none tested; #1365 on, unchanged |
| 2 | o105 F212N | (7030, 3275) | 266.671493, −28.611140 | 254 / 259 / 8 | 0.98 | SATSTAR_NEAR (artifact, sat 0.81") | m7 none < 0.349"; satstar 0.808", 77205 | 4 of 4 frames 0/0/0 | **0.051 (0.108-0.274); no F480M row** | e2e5 "shape" | 4 | other: F212N-only elongated knot (likely emission) | none |
| 3 | o105 F212N | (6529, 3558) | 266.674317, −28.615472 | 245 / 246 / 1 | 1.00 | NOT_IN_M7_CATALOG | m7 none < 0.206" | 4 frames 0/0/0 (one frame DNU 2) | **0.017 (0.108-0.257); no F480M row** | e2e5 "shape" | 4 | other: F212N-only elongated knot (likely emission) | none |
| 4 | o105 F212N | (434, 3684) | 266.675907, −28.668326 | 358 / 495 / 439 | 0.72 | SATSTAR_NEAR (artifact, sat 0.80") | m7 A 0.077, 7359, 2/2 (flags 1) | 2 frames, 0/0/1 | 0.281 (0.173-0.366); F480M rows 0.033", 300.5 and 0.078", 1707 | e2e5 "pair" | 1 | real unseeded star (fainter pair member) | none |
| 5 | o105 F212N | (3245, 3878) | 266.677665, −28.643937 | 209 / 285 / 135 | 0.73 | SATSTAR_NEAR (artifact, sat 0.78") | m7 A 0.091, 4746, 6/6 | 6 frames, 0/0/0 (one frame DNU 5) | 0.460 (0.136-0.317); F480M row 0.056", 1776 | e2e5 "pair" | 1 | real unseeded star (fainter pair member) | none |
| 6 | o105 F212N | (5368, 4587) | 266.684550, −28.625489 | 345 / 345 / 0 | 1.00 | NOT_IN_M7_CATALOG | m7 none < 0.444"; i2dseed 0.257", 233 | **1 frame** (exp1 nrca4), 0/0/1 at the core | no F480M coverage (0 frames) | e2e5 "nancore" | 2 | real unseeded star (one exposure, unconfirmed in F480M) | none |
| 7 | o118 F212N | (330, 111) | 266.680989, −28.541441 | 939 / 939 / 2 | 1.00 | SATSTAR_NEAR (artifact, sat 0.66") | m7 none < 0.245" | **1 frame** (exp4 nrca1), 0/3/1 at the core | 0.230 (0.115-0.456); **F480M row 0.012", 2415** | e2e5 "nancore" | 2 | real unseeded star (F480M confirms) | none |
| 8 | o118 F212N | (637, 3732) | 266.716721, −28.538603 | 308 / 309 / 1 | 1.00 | NOT_IN_M7_CATALOG | star 8.1 px away: seed 362000, no m7 or satstar row; rejected satstar fits 20972 and 22289 | 2 frames 0/0/0 at site; star core 12 and 9 SAT px | star: F480M satstar row 80735 at 0.009" | e2e5 "maskedge" | 6 | mask edge (root cause: satstar mis-fit) | none |
| 9 | o118 F212N | (641, 3740) | 266.716800, −28.538568 | 203 / 206 / 6 | 0.99 | NOT_IN_M7_CATALOG | same star, 8.1 px away | 2 frames, 0/1/0 | same star | e2e5 "maskedge" | 6 | mask edge (root cause: satstar mis-fit) | none |
| 10 | o118 F212N | (220, 4407) | 266.723409, −28.542186 | 423 / 471 / 142 | 0.90 | SATSTAR_NEAR (artifact, sat 0.86") | m7 A 0.097, 7134, 1/1 | **1 frame**, 0/0/0 | 0.147 (0.126-0.364); F480M row 0.071", 1035 | e2e5 "pair" | 1 | real unseeded star (fainter pair member) | none |
| 11 | o118 F480M | (368, 334) | 266.686837, −28.537368 | 253 / 357 / 164 | 0.71 | NOT_IN_M7_CATALOG | m7 A 0.192, 6818, 2/2 | 2 frames, 0/0/0 and 0/3/1 | 0.252 (0.126-0.255); **F212N row 0.052", 18110** | e2e5 "pair" | 1 | real unseeded star (fainter pair member in F480M) | none |
| 12 | o138 F212N | (7366, 4240) | 265.839129, −28.656431 | 287 / 357 / 243 | 0.80 | NOT_IN_M7_CATALOG | m7 A 0.082, 6334, 6/6 | 6 frames, 0/0/0 (one frame JUMP 3) | 0.201 (0.085-0.137); F480M rows 0.065", 284.5 and 0.074", 963 | e2e5 "pair" | 1 | real unseeded star (fainter pair member) | none |

**Earlier censuses.**
- None of the 12 is in `<scratch>/vet/RESULT.md`: no match within 6 px in `psf16_o105/o138`, `shape16`, `seed16` or `vet9`.
- None is in the missed-cores census `<scratch>/mdl2/events_cause.csv`, the 149 events.
- None is in the #1412 window: the o105 window candidates `wincands_o105.fits` list sites 2-5 with host = −1, meaning no satstar host within 4 r_sat.
- All 12 are in the e2e5 trace `run5_remaining_trace.txt`, under the cause tag in the "earlier census" column. They are also in the four-tile README groups.
- Four of the 16 e2e5 leftovers are gone by e7: the two "compcut" sites, the o130 (5065,68) merge-weight site and the o130 F480M spike.

## Class counts

| class | sites | count |
|---|---|---|
| real unseeded star | 4, 5, 10, 11, 12 (fainter member of a 2.5-3.1 px pair); 6, 7 (one covering frame with a DO_NOT_USE core) | 7 |
| merge-lost row | 1 | 1 |
| mask edge (root cause: satstar mis-fit of the star 8 px away) | 8, 9 | 2 |
| other: F212N-only elongated knot, likely line emission | 2, 3 | 2 |
| satstar mis-fit as the leftover itself | 0 | 0 |
| single-exposure spike | 0 | 0 |

**No existing opt-in switch clears any of the 12.** Where a replay covered the site, its peak is unchanged to within 1 MJy/sr:
- o105, sites 1-6: C, B, CB, S and O, in both the masked (fin) and unmasked (nm) renders.
- o118 F212N, sites 7-10: Fix A N=5 and N=10, and b0.
- Every site: the stacked render against e7.

The switches that were on in the stacked render (listed above) also leave all 12 in place. Not tested at these sites: #1371 (`SATSTAR_FITTER_MAXITERS`, relevant to sites 8-9), and seeding from the other band's row (sites 4, 7, 11).

## Per-group evidence

**Group 1: fainter member of a close pair (sites 4, 5, 10, 11, 12).**
- **Row A.** Each site has a vetted row 0.077-0.097" away (0.192" in F480M) with flux 4746-7359. There is no row at B.
- **Per-frame finder, default `min_separation`.** It finds nothing within 1.5 px of B in 0 of 15 F212N frames and 0 of 2 F480M frames.
- **Per-frame finder, `min_separation=0`.** It finds a peak within 1.5 px of B in 9 of 15 F212N frames: site 4 1/2, site 5 1/6, site 10 1/1, site 12 6/6. It finds none in 0 of 2 F480M frames.
  - These detections sit 1.0-1.5 px from B, except one at 0.35 px.
  - Their roundness1 is 0.90-1.38 in absolute value.
  - They may be blended peaks rather than B itself.
- **Detection image.** DAOStarFinder finds B at both `min_separation` settings, 0.24-0.59 px away, with |roundness1| 0.85-1.08 and sharpness 0.52-0.64. So `min_separation` does not block the i2d route.
- **What does block it.** The e2e5 trace gives the unsubtracted fraction as 0.72, 0.74, 0.90, 0.71 and 0.80, against the floor of 0.9 (`--manual-seed-round-bright-frac-min`).
- **Other band.** B is in the other band's catalog at two sites:
  - Site 4: F480M row 300.5 at 0.033".
  - Site 11: F212N row 18110 at 0.052".
- **Cross-band seed table.** The raw cross-band seed table (`crossband_seed_manual_<tile>.fits`) has no row within 0.25" of any group 1 site. Why the other-band row does not become a seed is not traced.
- **Per-frame model.** In the per-frame merged-catalog model the 2 px maximum is 145-536, which is A's wing.

**Group 2: one covering frame with a DO_NOT_USE core (sites 6, 7).**
- **Coverage.** One F212N frame covers each site, with one DO_NOT_USE pixel at the core. Site 7 also has 3 JUMP_DET pixels.
- **Per-frame finder.** With the DO_NOT_USE pixel masked rather than filled, DAOStarFinder finds the star 0.31-0.40 px away. Sharpness is 0.61 at site 6 and 1.14 at site 7.
  - The e2e5 trace gives a per-frame sharpness of 0.07 with the pipeline fill.
- **Detection image.** Sharpness is 0.33 and 0.39, against the i2d floor of 0.4.
- **Site 7 is a star.** F480M has a vetted row 2415 at 0.012". Its peak ratio of 0.230 falls inside the 10-90 % range of the reference stars, 0.115-0.456.
  - The F212N seed tables have no row within 0.24".
- **Site 6 is unconfirmed.** No F480M frame covers it. The frame stamp shows a PSF-like profile around the NaN core, so it is likely a star, but with one exposure in one band this is not confirmed.

**Group 4: F212N-only elongated knots (sites 2, 3).**
- **Persistent and elongated.** Each is detected in 4 of 4 frames, with no SATURATED or JUMP_DET pixels, roundness1 −0.90 to −1.30 and sharpness 0.51-0.59. The residual per frame is 266-311 and the model 1.4-14.
- **Faint in F480M.**
  - The F480M/F212N peak ratio is 0.051 at site 2 and 0.017 at site 3. The 10th percentile of the reference stars is 0.108 at both sites.
  - Neither site has an F480M row.
- **Setting.** In `diag12_bands.png` both sit on diagonal F212N structures, which also remain in the unmasked residual and are absent in F480M.
- **Reading.** This points to compact knots of F212N line emission. A foreground star with little extinction would also have a low ratio, so this reading is likely but not proven.
- **Gates.** The e2e5 trace says the i2d route fails on prominence (30 and 40, against a floor of 50), and the per-frame roundness window is ±1.0.
- **Consequence.** A PSF row would not model an extended knot. Loosening the gates would add a point-source row to a non-stellar feature.

**Group 5: merge-lost row (site 1).**
- **Rows.**
  - The seed has two rows: flux 2108 at 0.021" and 301 at 0.060".
  - The m7 merge keeps one row: flux 1221, nmatch 5/3.
  - The e2e5 trace says the per-frame fits resolve a strong component (1556-2145) and a weak one (1142-1704), 1.6 px apart, and the merge matches both to one row.
- **Per frame.** In the four full frames the merged-catalog model peaks at 112-120 against a residual of 208-230. Two further frames have the star at the detector edge (x = 2.4 and −0.8).
- **Real star.** F480M confirms it: a vetted row 784 at 0.02", ratio 0.207 inside 0.134-0.283.
- **Switch tests.** #1365 was on and does not start a row at 0.7 FWHM. #1395 was on. The site is unchanged at 201.

**Group 6: mask edge around a mis-fit saturated star (sites 8, 9).**
- **The star.** It sits at mosaic (645, 3733), RA/Dec 266.716731, −28.538534, 8.06 px from both leftovers.
  - Data peak 30165; unmasked residual 30161.
  - 12 and 9 SATURATED pixels within 6 px in the two frames, maximum SATURATED radius 2.1 px.
  - The F212N seed table has a row of flux 362000 at 0.013".
  - Neither the m7 catalog nor the consolidated satstar catalog has a row at the star. The nearest m7 row is 0.321" away (flux 1269). The nearest satstar row is 1.088" away (flux 339130), on another star at (676, 3748).
  - In F480M it has an accepted satstar row (80735 at 0.009").
- **The rejected F212N satstar fits.**

  | frame | flux_fit (flux_init) | qfit | reduced chi2 | implied / observed peak | sidelobe_resid_frac | reject_reason | sidelobe_maskable |
  |---|---|---|---|---|---|---|---|
  | exp4 | 20972 (364777) | 17.9 | 95 | 2241 / 35410 | 10.9 | fit_quality_gate | False |
  | exp5 | 22289 (651278) | 29.7 | 194 | 2383 / 37966 | 14.6 | fit_quality_gate | False |

  - Each fit ends with 1/17 and 1/29 of its start flux.
  - Its implied peak is 1/16 of the observed peak.
- **Why the mask does not cover the wings.**
  - `sidelobe_maskable` marks only fits that fail the sidelobe cut alone, and a fit that fails another gate is not marked (the `saturated_star_finding.py` docstring). So `MERGEDCAT_FOOTPRINT_MASK_REJECTED=1` does not mask these rows.
  - The NaN disc in the masked render comes from the DQ_SAT dilation. Its first finite pixel is at r = 5-7 px in 8 directions.
  - The two wing leftovers lie just outside it, at 8 px.
- **What a footprint disc would give.** The K=4 footprint formula with this star's sat_area of 58-64 gives a disc of about 19-20 px, assuming the mosaic scale equals the native scale; that ratio was not checked.
- **Unchanged in replays.** The leftovers are the same in s5, s10 and b0 (308 / 203). They are absent from every unmasked render, where the star itself is the leftover (30161).
- **F480M side.** The F480M unmasked residual at the same star shows a large negative area (`diag12_bands.png`, rows 8-9). It was not measured here.

## Decisions for the user

1. **Group 1 (5 sites, the largest class).** Each site passes every other gate and fails only the unsubtracted-fraction floor (0.9; the sites have 0.71-0.90). Options:
   - (a) A seed-builder tile test of the floor at 0.7, with independent-visit purity as in `<scratch>/bc/RESULT.md` §7.2.
   - (b) Trace why the other-band row (sites 4 and 11) gives no cross-band seed.
   - (c) Accept the 5.

   Recommendation: (a), with purity measured before any adoption. #1407 C showed that a loosened seed gate near bright stars can come out at purity 0.24.
2. **Group 4 (2 sites).** These are likely F212N line-emission knots. Options: accept them as non-stellar, or add an F480M-ratio flag to the leftover scorer so they are counted apart from stars. The flag is a scorer change only, with no pipeline change. Recommendation: accept them and add the flag.
3. **Group 2 (2 sites).** Options:
   - Let the per-frame finder mask the DO_NOT_USE core instead of filling it (sharpness 0.61 and 1.14 with masking, 0.07 with the fill).
   - Lower the i2d sharpness floor from 0.4 to 0.3.
   - Accept the 2.

   Either change needs a purity test, because a masked core also lets snowball and cosmic-ray cores through. Recommendation: accept them for now. They are 2 sites, and site 6 is unconfirmed.
4. **Group 6 (2 masked-only sites).** Options:
   - (a) Mark fit-collapsed rejected rows as maskable (for example implied/observed peak < 0.1 or flux_fit/flux_init < 0.1). This needs a count of how many rejected rows that rule adds on the four tiles.
   - (b) A one-frame satstar replay of this star with #1371 `SATSTAR_FITTER_MAXITERS`, to see whether the fit itself recovers. That needs the coordinator's OK under this task's rules.
   - (c) Accept the 2.

   Recommendation: start with (a) as an offline count, because (b) only fixes the cause if the fit converges.
5. **Group 5 (1 site at 201, just above the threshold).** It needs new merge code: a split for two per-frame components 0.7 FWHM apart. Recommendation: accept it.

## Files

- `<scratch>/diag12/diag12_sheet.png` has one row per site with these panels:
  - data, model (data − unmasked residual), unmasked residual and masked residual, as 41×41 mosaic px;
  - background-subtracted SCI of up to 6 covering frames, as 31×31 detector px;
  - pink marks NaN, and S/J/D give the SATURATED, JUMP_DET and DO_NOT_USE counts.
- `<scratch>/diag12/diag12_bands.png` shows F212N and F480M data and unmasked residual over the same 2.5" area.

[...]

# 2026-12-03 (e) follow-ups

The user's answers of 2026-12-03 (e): item 1 = pair-site floor test on o105, item 2 = knot flag for the scorer, item 3 = accepted with no work, item 4 = offline count of a "collapsed fit" mask rule. Items 2 and 4 are analysis only; item 1 is in its own section at the end.

## Item 2: knot flag (scratch knot-flag script, not in this repository)

**Rule.** An F212N leftover is flagged KNOT when both hold:
- (a) no F480M vetted row lies within 0.1" of it;
- (b) its F480M/F212N peak ratio is below the 10th percentile of the same ratio for the local reference stars.

A leftover without a finite F480M measurement is NO_F480M, and one with F212N peak <= 0 is NO_RATIO; neither is flagged. The other outcomes are F480M_ROW (a fails) and STAR_LIKE (b fails). Leftovers of other bands get NOT_F212N.

**Measurements.**
- peak = 3x3 maximum minus the median of the 5-9 px annulus, in the data i2d of each band at the same sky position (each band on its own pixel grid).
- ratio = peak(F480M) / peak(F212N).
- ratio_err = sqrt(s480² + (ratio · s212)²) / peak(F212N), where s is 1.4826 × MAD of that band's annulus pixels. This is the one-pixel noise of the annulus; it does not include the upward bias of a 3x3 maximum of noise.
- sig_below = (q10 − ratio) / ratio_err is reported and not used by the rule.

**Threshold derivation.**
- The reference stars are F212N vetted rows of flux 300-10000 that have an F480M vetted row within 0.1", F212N peak > 20 and both peaks finite, within 15" of the leftover. Below 30 stars the radius doubles, up to 60".
- Their ratio distribution is what a star looks like locally in these two mosaics. It carries the local extinction, the PSF peak fractions and the two pixel scales without modelling them.
- Over the 842 leftovers below, the reference count per leftover has median 1768, 5th percentile 693 and minimum 293. No leftover needed more than 15".
- A star drawn from the reference distribution is flagged with probability 0.10 by construction.
- On the 12 diag12 sites:
  - the two knots (sites 2 and 3) measure 0.050 ± 0.019 and 0.017 ± 0.027 against local q10 0.106 (sig_below 2.9 and 3.3);
  - the F212N star sites with an F480M measurement and no F480M row (sites 8 and 9) measure 1.96 and 5.8;
  - the sites with an F480M row (1, 4, 5, 7, 10, 12) measure 0.147-0.460, each above its own q10. The closest is site 10, 0.147 against 0.125.
- The local 5th percentiles at the knots are 0.090 and 0.089, so a 5th-percentile threshold would also flag both knots, at half the by-construction rate. The 10th percentile is the user's choice.

Tile-wide reference ratios, for scale (N = reference stars over the whole tile):

| tile | N | q05 | q10 | median | q90 |
|---|---|---|---|---|---|
| o105 | 123429 | 0.105 | 0.124 | 0.204 | 0.393 |
| o118 | 63457 | 0.099 | 0.128 | 0.201 | 0.510 |
| o130 | 55948 | 0.087 | 0.113 | 0.188 | 0.504 |
| o138 | 134283 | 0.079 | 0.087 | 0.113 | 0.184 |

**Test on the 12 sites** (`knot_flag_12.json`). Sites 2 and 3 are KNOT and no star site is:

| outcome | sites |
|---|---|
| KNOT | 2, 3 |
| F480M_ROW | 1, 4, 5, 7, 10, 12 |
| STAR_LIKE | 8, 9 |
| NO_F480M | 6 (F480M peak not finite; nearest F480M row at 0.82") |
| NOT_F212N | 11 (the F480M site) |

The ratios agree with the diag12c measurement to within 0.001 at the eight sites below 0.5. At sites 8 and 9 they measure 1.959 against 1.949 and 5.835 against 5.912.

**Test on all masked F212N leftovers >= 50 of the vetoneg render** (onvn, four tiles; `knot_flag_onvn.json`):

| tile | N | KNOT | STAR_LIKE | F480M_ROW | NO_F480M | KNOT at sig_below >= 2 |
|---|---|---|---|---|---|---|
| o105 | 472 | 16 | 248 | 196 | 12 | 5 |
| o118 | 79 | 4 | 46 | 23 | 6 | 2 |
| o130 | 50 | 0 | 28 | 21 | 1 | 0 |
| o138 | 241 | 2 | 98 | 135 | 6 | 0 |
| all | 842 | 22 | 420 | 375 | 25 | 7 |

- By peak, the KNOT share of the tested leftovers (KNOT + STAR_LIKE) is:
  - 15/413 = 0.04 at 50-100;
  - 5/25 = 0.20 at 100-200;
  - 2/4 = 0.50 at >= 200 (sites 2 and 3).
- Overall 22/442 = 0.05 of the tested leftovers are flagged, below the 0.10 by-construction rate; the cause was not tested.
- By scorer class: NOT_IN_M7_CATALOG 12/529, SATSTAR_NEAR 6/285, VETTED_BUT_UNSUBTRACTED 2/18, VETTED_OUT 2/10.

**What the 22 KNOT rows are.** Read from `knot_flag_sheet_zoom.png`, with the masked-residual peak-pixel fraction (3x3 maximum / sum of the positive 3x3 pixels; the 420 STAR_LIKE leftovers give median 0.17, 99th percentile 0.25):
- **10 are the o105 knot chain of sites 2 and 3**, at x 6467-7079, y 3254-3600. They are elongated along one diagonal in F212N, show nothing in F480M, have peak-pixel fraction 0.14-0.16, and 4 of them have sig_below >= 2. Neighbouring sources in the same stamps are elongated in the same direction, so elongation alone does not separate knots from stars in this area.
- **4 are single-pixel features:** o118 (7716, 990), (1634, 819), (731, 1137) and o138 (5434, 127), with peak-pixel fraction 0.36-0.51. These are artifacts. They are not line emission, but the flag still removes them from the star count. Two are VETTED_OUT, one VETTED_BUT_UNSUBTRACTED and one NOT_IN_M7.
- **8 are compact F212N sources with no F480M counterpart:**
  - o105 (1524, 1780), (2402, 2488), (2383, 2499), (1130, 1841), (710, 808), (9459, 2322);
  - o118 (3386, 1253);
  - o138 (253, 2050).

  Their nature is not determined here: they could be knots or stars bluer than the local 10th percentile. Six have sig_below < 2. The other two are o105 (2383, 2499) at 2.7 and o118 (3386, 1253) at 3.2.
- So KNOT reads "no F480M star here, and bluer than 90 % of the local stars". In the onvn render that covers line-emission knots and a few single-pixel artifacts.

**Sheets.**
- `knot_flag_sheet.png`: all 22 KNOT rows at 1.5" (F212N data, masked residual, F480M data).
- `knot_flag_sheet_zoom.png`: the same rows at 0.65".
- `knot_flag_sheet_star.png`: the 12 STAR_LIKE leftovers nearest the threshold.

- The run over four tiles took 64 s (job 53999038, 2 CPU, 48 GB requested).

## Item 3: unusable-core and merge-lost sites (groups 2 and 5, 3 sites)

Accepted by the user. No work was done.

## Item 4: "collapsed fit" mask rule, offline count (scratch count script, not in this repository; job 53998257, 8.7 min)
[...]
**Reading.**
- The collapsed rule as tested buys 14 F212N leftovers >= 100 (6 of them >= 200, at two stars) for 0.13-0.25 % more masked F212N area and 27-233 masked well-subtracted stars per tile.
- In F480M it buys nothing, for 0.8-1.2 % more area at K=4.
- An F212N-only rule restricted to "no accepted row, flux_fit >= 2000, sat_area >= 18" keeps every covering star at about half the area or less. Its good-row cost still needs a count.
- Recommendation: do not adopt the rule as tested. If the two big stars matter, count the narrower F212N variant's good-row cost first.

