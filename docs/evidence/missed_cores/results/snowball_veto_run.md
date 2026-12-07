# Snowball veto run on the four tiles

Draft PR #1410 adds the switch SATSTAR_SNOWBALL_VETO_FRAC: unset, blank or 0 is off, and a value outside 0 to 1 raises a ValueError. With the switch on, replace_saturated of the merge applies rule (a) of `snowball_veto_counts.md` at that fraction after the one-to-one pairing and before the faint-replacement guard, and restores the DAO row that a vetoed satstar row had replaced. Expected peak 0.1 × flux_fit; core within 1.5 px; annulus 5 to 9 px; a frame covers the row with 3 or more unflagged core px or a SATURATED core. The PR also makes flag_near_saturated skip vetoed rows and tests each restored row with the same cross-exposure rule. Draft PR #1411, stacked on PR #1406, makes the footprint mask leave out the vetoed rows and records their count in the header keyword FPSNOWN.

The run used FRAC 0.05 on o105, o118, o130 and o138, as finalize on copies of the opt trees of the e7 run, with the code of the e7 run and the changes merged in by hand. Tags: on is the run, onfin its masked render, onnm its unmasked render, and onvm the masked render with the mask of PR #1411. With the switch off on o105, the m7 raw and vetted tables have identical data, and the masked residual, masked model and unmasked residual are pixel-identical to e7.

## Summary

| quantity | value |
|---|---|
| rows vetoed in the run, both bands | 301 |
| vetoed rows that free 1 px or more of the mask | 294 |
| vetoed rows with an unmasked crater ≥ 50 within 5 px | 32 |
| of these, meeting the crater rule | 28 |
| of the 32, with a negative landing-frame residual of −144 to −6248 MJy/sr | 31 |
| unmasked leftovers ≥ 50 that the run adds | 0 |
| unmasked craters ≥ 50 that the run adds | 0 |
| box-scan regressions over the 16 renders | 0 |

## Counts

Merged-module tables. The second and third columns refer to the rows that rule (a) at 5 % removes in `snowball_veto_counts.md`. Every one of them is vetoed in the run, 234 of 234 in F212N and 11 of 11 in F480M; the other 55 F212N and 1 F480M vetoed rows are not among the m7 replaced rows of e7. The 20 restored F212N DAO rows beyond the 61 overwrites sit at vetoed rows that the m7 table of e7 had already removed through the in-field dedup or the phantom-satstar veto, so e7 had lost the satstar and the DAO row there together. The phantom-satstar veto of the vetted tables drops 221 F212N rows in e7 and 6 in the run, and 5 and 1 F480M rows; most vetoed rows had already left the vetted tables of e7 that way, together with the overwritten DAO star. Of the 82 F212N and 7 F480M new DAO rows, 17 and 2 have nmatch 1, and 11 and 2 of those pass vetting. One o138 F212N row that is not vetoed, flux 46969, a class U row at 10 % only, is lost: with its vetoed neighbours gone, the in-field dedup groups it with a star 0.9 arcsec away and drops it.

| tile | band | rows of (a) at 5 % in the counts, in m7 vetted | DAO overwrites among them | rows vetoed in the run | replaced rows gone from m7 | DAO rows restored | restored at an overwrite of the counts | new DAO rows in m7 raw, in m7 vetted |
|---|---|---|---|---|---|---|---|---|
| o105 | F212N | 69 (5) | 24 | 96 | 69 | 34 | 24 | 34 (25) |
| o118 | F212N | 36 (5) | 9 | 41 | 36 | 9 | 9 | 9 (7) |
| o130 | F212N | 49 (6) | 12 | 58 | 49 | 14 | 12 | 14 (11) |
| o138 | F212N | 80 (3) | 16 | 94 | 81 | 24 | 16 | 25 (20) |
| o105 | F480M | 5 (3) | 4 | 6 | 5 | 4 | 4 | 4 (4) |
| o118 | F480M | 2 (1) | 0 | 2 | 2 | 0 | 0 | 0 (0) |
| o130 | F480M | 3 (2) | 2 | 3 | 3 | 2 | 2 | 2 (2) |
| o138 | F480M | 1 (1) | 1 | 1 | 1 | 1 | 1 | 1 (1) |
| all | F212N | 234 (19) | 61 | 289 | 235 | 81 | 61 | 82 (63) |
| all | F480M | 11 (7) | 7 | 12 | 11 | 7 | 7 | 7 (7) |

## Class U rows

The rows under which a real fainter star lies. The 3 rows without a DAO row had a satstar row appended with no DAO flux; their positions are empty in the run.

| quantity | value |
|---|---|
| class U rows that rule (a) at 5 % removes | 30 |
| of these, absent from e7 m7 vetted | 28 |
| of these, back as DAO rows with the flux of the DAO row before the overwrite | 27 |
| of the 27, in m7 vetted of the run | 26 |
| of the 30, without a DAO row to restore | 3 |
| class U rows at 10 % only that keep their satstar row | 5 |

## The 9 vetted rows

All 9 satstar rows of `snowball_row_vetting.md` are gone from m7 raw and m7 vetted of the run, and their neighbour rows are unchanged. At o130, at rows 5 and 6, DAO rows of flux 104.4 and 1188.4 come back, both with nmatch 1; the second is the DAO row of flux 1188 that row 6 had replaced. A neighbour row of flux 178.8 and nmatch 6 now passes vetting.

## Scores

The masked render onfin has the same leftovers and craters as e7fin on all 8 tile-bands, because its footprint mask still reads the vetoed rows. In the unmasked render every leftover that the run clears is a SATSTAR_NEAR leftover, and F480M does not change. The box scans, at 200 MJy/sr or more and a ratio of 1.5, find no regression; they improve o105 F212N (8509, 3543) from 234 to 42 and the o130 F212N crater at (1971, 2061) from 252 to 6. Within 5 mosaic px of the vetoed rows, 10 rows change by more than 50 MJy/sr in the unmasked render: maxima of 61 to 242 fall to 6 to 42, the o130 minimum rises from −248 to −6, and at o138 (1003, 2063) and (1009, 2064) the minima fall from −8 and −11 to −46, beside a restored DAO row of flux 1115, nmatch 2, 0.105 arcsec away, which stays under the crater rule.

| tile | F212N leftovers ≥ 50, e7nm | F212N leftovers ≥ 50, onnm |
|---|---|---|
| o105 | 604 | 597 |
| o118 | 92 | 91 |
| o130 | 70 | 68 |
| o138 | 329 | 326 |

## Mask without the vetoed rows

FPSNOWN equals the number of vetoed rows on every tile-band, F212N 96, 41, 58 and 94 and F480M 6, 2, 3 and 1, and the number of mask discs falls by the same number. No pixel becomes NaN. Every freed pixel lies within 31.3 px of a vetoed row.

| tile | F212N px freed | F212N arcsec2 | F212N % of finite px | F480M px freed | F480M arcsec2 | F480M % of finite px |
|---|---|---|---|---|---|---|
| o105 | 25227 | 24.59 | 0.056 | 2985 | 11.81 | 0.031 |
| o118 | 12758 | 12.44 | 0.026 | 898 | 3.55 | 0.008 |
| o130 | 19312 | 18.83 | 0.039 | 1968 | 7.79 | 0.017 |
| o138 | 26157 | 25.50 | 0.055 | 765 | 3.03 | 0.007 |

## Masked scores without the vetoed rows

Four-tile sums of the masked renders. o105 F212N goes from 471 to 472 leftovers of 50 MJy/sr or more.

| band | render | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | leftovers ≥ 1000 | craters ≥ 50 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|---|
| F212N | e7fin and onfin | 841 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |
| F212N | onvm | 842 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |
| F480M | e7fin, onfin and onvm | 186 | 17 | 1 | 0 | 0 | 0 | 0 | 0 |

## Features at the vetoed rows

- **o105 F212N (9812, 2701).** A leftover of peak 51, with data 66 and model 30, 4.2 px from a vetoed row of flux_fit 27720. The same leftover is in e7nm and onnm. The per-frame residual is 51 to 72 in five exposures and 5 to 8 at the vetoed position. It is a faint unmodelled source 0.091 arcsec from an m7 star of flux 978, nmatch 5 and qfit 0.327, and neither a restored DAO row nor a snowball remnant.
- **o130 F212N (1008, 2405).** A crater candidate of depth 90 and depth over model 0.08, under the crater rule, on the rim of the unmasked crater of depth 639 at (1005, 2407).
- **Craters at vetoed rows.** Of the 301 vetoed rows, 32 have an onnm crater of 50 MJy/sr or more within 5 px: o105 F212N 10, o118 4, o130 10, o138 8 and F480M none. Of them, 28 meet the crater rule. All their crater pixels stay NaN in onvm through the DQ_SAT dilation. At 31 of the 32 the landing exposure has a residual of −144 to −6248 MJy/sr: in this run the per-frame satstar model of the landing exposure still subtracts the vetoed fit. The section "Vetoed fits left out of the per-frame model" below leaves it out.

## flag_near_saturated

Rows that lose the cross-band near-saturated flag when flag_near_saturated skips the vetoed rows; no row gains it. The rows that lose the flag lie at a median of 0.38 to 0.39 arcsec from the nearest vetoed row in F212N and 0.30 to 0.47 arcsec in F480M, at most 0.55 arcsec; their median F212N flux is 189 to 293, and 47 F212N rows lie within 0.1 arcsec of a vetoed row.

| tile | F212N rows that lose the flag | F212N flagged rows | F212N vetoed rows | F480M rows that lose the flag | F480M flagged rows | F480M vetoed rows |
|---|---|---|---|---|---|---|
| o105 | 552 | 75328 | 96 | 18 | 2919 | 6 |
| o118 | 167 | 16133 | 41 | 4 | 986 | 2 |
| o130 | 212 | 12110 | 58 | 5 | 760 | 3 |
| o138 | 620 | 32376 | 94 | 4 | 865 | 1 |
| all | 1551 | 135947 | - | 31 | 5530 | - |

## Restored-row test

The cross-exposure rule at FRAC 0.05 applied to the 89 new DAO rows of m7 raw, 82 F212N and 7 F480M; the log of the run counts 81 F212N restores. It drops one row, o138 F480M of flux 8.3 and nmatch 1, with a largest excess of −0.92 against a threshold of 0.04. None of the 28 restored class U rows drops. The test has little power: the threshold lies below the annulus sigma for 82 of the 89 rows, the largest excess over 0.1 × flux has a median of 1.15 and a 10th percentile of 0.94, and 20 rows have an excess under 3 sigma. FRAC 0.05 to 0.3 drops 1 row and 0.5 drops 2.

| quantity | all | F212N | F480M |
|---|---|---|---|
| new DAO rows of m7 raw that the test reads | 89 | 82 | 7 |
| dropped at FRAC 0.05 | 1 | 0 | 1 |
| restored rows with nmatch 1 | 19 | 17 | 2 |
| dropped rows with nmatch 1 | 1 | 0 | 1 |

## Vetoed fits left out of the per-frame model

PR #1410 at 62a5829c, and PR #1411 at 64371e9e, which picks it, also leave the vetoed fits out of the per-frame satstar model. When the residual mosaic is built, the share of each vetoed fit, matched on the sky within 0.1 arcsec, is added back to the render base, split by a flux-weighted Moffat profile of alpha 2 px and beta 1.5 within 100 px, and the vetoed row is removed from the satstar model and its positions. CI passed on both PRs. The run rendered the four tiles again with this code at FRAC 0.05: onvf is the masked render with the mask of PR #1411, onvfn the unmasked render.

- The unmasked F212N leftovers are those of onnm on every tile; the unmasked F212N craters of 50, 200 and 500 MJy/sr or more of the four tiles fall from 321, 111 and 34 in onnm to 296, 99 and 26 in onvfn.
- onvf equals onvm on all 8 tile-bands, so the masked renders differ from e7fin by the accepted o105 F212N (9812, 2701) alone.
- F480M does not change in either render.
- Six of the 32 keep a shallower dip of 50 or more within 3 px, and 4 of them meet the crater rule. At five of the six, all but o138 (742, 2051), the landing per-frame model is now 3 to 112 MJy/sr, and the landing frame has negative SATURATED core pixels, the snowball cores of S1.
- One new crater feature lies within 5 px of a vetoed row: o138 F212N (746, 2049), depth 71 and depth over model 0.07, under the crater rule, 4.2 px from the vetoed row of flux_fit 134010 and beside the m7 row of flux 258382. Its landing residual is −237 to +2390 MJy/sr with a model of 4931, and the other exposure has −556 to +301. No new leftover appears, and every site is NaN in onvf.

## Model exclusion summary

| quantity | value |
|---|---|
| vetoed rows with an onnm crater of 50 or more within 5 px | 32 |
| of these, without a dip of 50 or more within 3 px in onvfn | 26 |
| of these, with a shallower dip of 50 or more within 3 px in onvfn | 6 |
| of the 6, meeting the crater rule | 4 |
| of the 6, on a negative SATURATED core of the landing frame | 5 |
| new leftovers within 5 px of a vetoed row in onvfn | 0 |
| new craters of depth 50 or more within 5 px of a vetoed row in onvfn | 1 |

## Model exclusion, unmasked renders

| tile | band | render | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | leftovers ≥ 1000 | craters ≥ 50 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|---|---|
| o105 | F212N | e7nm | 604 | 114 | 35 | 12 | 7 | 102 | 44 | 18 |
| o105 | F212N | onnm | 597 | 113 | 34 | 12 | 7 | 102 | 44 | 18 |
| o105 | F212N | onvfn | 597 | 113 | 34 | 12 | 7 | 95 | 40 | 14 |
| o105 | F480M | e7nm | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |
| o105 | F480M | onnm | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |
| o105 | F480M | onvfn | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |
| o118 | F212N | e7nm | 92 | 18 | 7 | 3 | 1 | 73 | 26 | 2 |
| o118 | F212N | onnm | 91 | 18 | 7 | 3 | 1 | 73 | 26 | 2 |
| o118 | F212N | onvfn | 91 | 18 | 7 | 3 | 1 | 71 | 25 | 2 |
| o118 | F480M | e7nm | 111 | 63 | 51 | 45 | 36 | 5 | 4 | 3 |
| o118 | F480M | onnm | 111 | 63 | 51 | 45 | 36 | 5 | 4 | 3 |
| o118 | F480M | onvfn | 111 | 63 | 51 | 45 | 36 | 5 | 4 | 3 |
| o130 | F212N | e7nm | 70 | 13 | 11 | 4 | 2 | 56 | 14 | 3 |
| o130 | F212N | onnm | 68 | 12 | 11 | 4 | 2 | 55 | 13 | 3 |
| o130 | F212N | onvfn | 68 | 12 | 11 | 4 | 2 | 46 | 9 | 2 |
| o130 | F480M | e7nm | 82 | 26 | 18 | 14 | 11 | 1 | 0 | 0 |
| o130 | F480M | onnm | 82 | 26 | 18 | 14 | 11 | 1 | 0 | 0 |
| o130 | F480M | onvfn | 82 | 26 | 18 | 14 | 11 | 1 | 0 | 0 |
| o138 | F212N | e7nm | 329 | 56 | 28 | 20 | 13 | 91 | 28 | 11 |
| o138 | F212N | onnm | 326 | 56 | 28 | 20 | 13 | 91 | 28 | 11 |
| o138 | F212N | onvfn | 326 | 56 | 28 | 20 | 13 | 84 | 25 | 8 |
| o138 | F480M | e7nm | 89 | 43 | 36 | 35 | 32 | 0 | 0 | 0 |
| o138 | F480M | onnm | 89 | 43 | 36 | 35 | 32 | 0 | 0 | 0 |
| o138 | F480M | onvfn | 89 | 43 | 36 | 35 | 32 | 0 | 0 | 0 |
| all | F212N | e7nm | 1095 | 201 | 81 | 39 | 23 | 322 | 112 | 34 |
| all | F212N | onnm | 1082 | 199 | 80 | 39 | 23 | 321 | 111 | 34 |
| all | F212N | onvfn | 1082 | 199 | 80 | 39 | 23 | 296 | 99 | 26 |
| all | F480M | e7nm | 481 | 265 | 231 | 193 | 156 | 26 | 16 | 11 |
| all | F480M | onnm | 481 | 265 | 231 | 193 | 156 | 26 | 16 | 11 |
| all | F480M | onvfn | 481 | 265 | 231 | 193 | 156 | 26 | 16 | 11 |

## Model exclusion, masked renders

Four-tile sums.

| tile | band | render | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | leftovers ≥ 1000 | craters ≥ 50 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|---|---|
| all | F212N | e7fin | 841 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |
| all | F212N | onfin | 841 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |
| all | F212N | onvm | 842 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |
| all | F212N | onvf | 842 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |
| all | F480M | e7fin | 186 | 17 | 1 | 0 | 0 | 0 | 0 | 0 |
| all | F480M | onfin | 186 | 17 | 1 | 0 | 0 | 0 | 0 | 0 |
| all | F480M | onvm | 186 | 17 | 1 | 0 | 0 | 0 | 0 | 0 |
| all | F480M | onvf | 186 | 17 | 1 | 0 | 0 | 0 | 0 | 0 |

## Remaining craters

The six vetoed rows, all F212N, that keep a dip of depth 50 or more within 3 px in onvfn, shallower than in onnm. The crater rule asks for a depth over model above 0.3.

| tile | vetoed row px | flux_fit | onnm crater depth | onnm depth over model | onvfn crater depth | onvfn depth over model | landing frame |
|---|---|---|---|---|---|---|---|
| o105 | (5103, 3567) | 12603 | 571 | 1.06 | 53 | 0.10 | negative SATURATED core in the landing frame, SCI minimum −138 MJy/sr |
| o118 | (3861, 3869) | 7758 | 156 | 1.43 | 80 | 0.79 | negative SATURATED core in the landing frame, SCI minimum −678 MJy/sr |
| o118 | (10023, 2005) | 14800 | 205 | 0.63 | 88 | 0.58 | negative SATURATED core in the landing frame, SCI minimum −172 MJy/sr |
| o130 | (5821, 3137) | 8063 | 173 | 0.53 | 116 | 0.32 | negative SATURATED core in the landing frame, SCI minimum −640 MJy/sr |
| o138 | (2993, 2215) | 20966 | 448 | 1.21 | 255 | 3.20 | negative SATURATED core in the landing frame, SCI minimum −1273 MJy/sr |
| o138 | (742, 2051) | 134010 | 1878 | 0.33 | 176 | 0.02 | positive core of 68 to 947 MJy/sr in the landing frame; detector-edge SATURATED stripe, 0.198 arcsec from the m7 row of flux 258382, see o138_vetoed_row_check.md |

## The 32 craters at vetoed rows

Vetoed rows with an onnm crater of 50 MJy/sr or more within 5 px; minimum and maximum within 3 px.

| tile | band | vetoed row px | flux_fit | onnm crater depth | onnm depth over model | onnm min | onvfn min | onvfn max | onvfn dip within 3 px, depth and depth over model | NaN in onvf |
|---|---|---|---|---|---|---|---|---|---|---|
| o105 | F212N | (9177, 2692) | 10170 | 196 | 1.23 | −186 | 7 | 28 | none | yes |
| o105 | F212N | (4219, 3785) | 46559 | 1019 | 1.01 | −1011 | 2 | 12 | none | yes |
| o105 | F212N | (5103, 3567) | 12603 | 571 | 1.06 | −564 | −45 | 13 | 53, 0.10 | yes |
| o105 | F212N | (9857, 1213) | 8337 | 179 | 0.99 | −172 | 5 | 11 | none | yes |
| o105 | F212N | (531, 2051) | 25429 | 608 | 0.49 | −604 | −1 | 150 | none | yes |
| o105 | F212N | (569, 3168) | 28286 | 1350 | 1.00 | −1343 | −3 | 14 | none | yes |
| o105 | F212N | (7797, 2172) | 72585 | 191 | 0.19 | −183 | −0 | 225 | none | yes |
| o105 | F212N | (222, 2401) | 33693 | 58 | 0.49 | −53 | −4 | 9 | none | yes |
| o105 | F212N | (992, 2398) | 47667 | 96 | 0.08 | −89 | −39 | 39 | none | yes |
| o105 | F212N | (1325, 2410) | 87949 | 51 | 0.15 | −51 | −10 | 64 | none | yes |
| o118 | F212N | (1950, 2062) | 19362 | 127 | 0.38 | −123 | −18 | 8 | none | yes |
| o118 | F212N | (2826, 2210) | 66372 | 63 | 0.60 | −58 | 4 | 13 | none | yes |
| o118 | F212N | (3861, 3869) | 7758 | 156 | 1.43 | −152 | −76 | 6 | 80, 0.79 | yes |
| o118 | F212N | (10023, 2005) | 14800 | 205 | 0.63 | −201 | −84 | 9 | 88, 0.58 | yes |
| o130 | F212N | (1958, 2416) | 5343 | 102 | 0.89 | −98 | −2 | 31 | none | yes |
| o130 | F212N | (5313, 1181) | 5511 | 240 | 0.93 | −236 | −3 | 8 | none | yes |
| o130 | F212N | (2633, 1512) | 9064 | 136 | 0.99 | −131 | 3 | 7 | none | yes |
| o130 | F212N | (10101, 1378) | 3935 | 97 | 0.98 | −93 | 2 | 6 | none | yes |
| o130 | F212N | (530, 2052) | 23914 | 62 | 0.96 | −57 | 1 | 7 | none | yes |
| o130 | F212N | (1464, 2593) | 17215 | 384 | 0.98 | −380 | 1 | 10 | none | yes |
| o130 | F212N | (2957, 234) | 5831 | 260 | 0.99 | −255 | 4 | 9 | none | yes |
| o130 | F212N | (55, 2397) | 6141 | 83 | 0.35 | −79 | 2 | 20 | none | yes |
| o130 | F212N | (5821, 3137) | 8063 | 173 | 0.53 | −170 | −112 | 80 | 116, 0.32 | yes |
| o130 | F212N | (1004, 2408) | 35066 | 639 | 0.63 | −635 | −34 | 26 | none | yes |
| o138 | F212N | (2993, 2215) | 20966 | 448 | 1.21 | −445 | −251 | 16 | 255, 3.20 | yes |
| o138 | F212N | (1644, 2417) | 8694 | 140 | 0.63 | −136 | 1 | 9 | none | yes |
| o138 | F212N | (1644, 2071) | 7862 | 52 | 0.34 | −49 | 1 | 8 | none | yes |
| o138 | F212N | (934, 2061) | 23492 | 149 | 0.20 | −146 | −25 | 11 | none | yes |
| o138 | F212N | (742, 2051) | 134010 | 1878 | 0.33 | −1875 | −172 | 2137 | 176, 0.02 | yes |
| o138 | F212N | (214, 3502) | 28887 | 1524 | 1.03 | −1521 | −0 | 10 | none | yes |
| o138 | F212N | (478, 3681) | 11936 | 613 | 0.99 | −609 | 0 | 8 | none | yes |
| o138 | F212N | (1572, 2407) | 4271 | 59 | 0.57 | −55 | 3 | 9 | none | yes |
