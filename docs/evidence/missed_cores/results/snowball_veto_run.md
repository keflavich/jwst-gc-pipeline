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
- **Craters at vetoed rows.** Of the 301 vetoed rows, 32 have an onnm crater of 50 MJy/sr or more within 5 px: o105 F212N 10, o118 4, o130 10, o138 8 and F480M none. Of them, 28 meet the crater rule. All their crater pixels stay NaN in onvm through the DQ_SAT dilation. At 31 of the 32 the landing exposure has a residual of −144 to −6248 MJy/sr: the per-frame satstar model of the landing exposure still subtracts the vetoed fit.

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
