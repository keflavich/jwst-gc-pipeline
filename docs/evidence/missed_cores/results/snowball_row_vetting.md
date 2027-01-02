# Vetting of the accepted satstar rows beside snowball-like components

The 9 accepted F212N satstar rows of the k = 20 table of `negative_pixel_sweep.md` whose component is snowball-like, vetted on the opt arm of the e7 run after the study. Rows 0 to 8 follow the order of that table. For each row the vetting reads the landing frame and its SATURATED component, every other F212N frame that covers the sky position, the e7nm render, the e7fin render and the F212N and F480M catalogues within 0.3 arcsec.

A covering frame is an F212N frame whose detector holds the sky position. Expected peak: 0.1 × flux_fit, the peak that a star of that flux puts in another frame. Excess: the highest SCI pixel within 1.5 px of the row, with SATURATED and DO_NOT_USE pixels left out, minus the median of the annulus from 5 to 9 px. S/N: the excess over the median ERR within 1.5 px. The largest other-frame excess and S/N are the largest values over the covering frames other than the landing frame. JUMP_DET ring fraction: the share of JUMP_DET pixels in the ring of 2 px around the SATURATED component.

## Summary

| quantity | value |
|---|---|
| rows | 9 |
| rows of class SNOWBALL | 9 |
| rows of class STAR | 0 |
| rows of class UNCLEAR | 0 |
| rows with n_frames_fit 1 and seed_kind dqsat | 9 |
| SATURATED area px, smallest | 45 |
| SATURATED area px, largest | 93 |
| rows with a JUMP_DET ring fraction of 1.00 | 9 |
| largest other-frame excess over the expected peak %, smallest row | 0.4 |
| largest other-frame excess over the expected peak %, largest row | 2.2 |
| rows whose other frames reach an S/N above 5 | 3 |
| rows in the m7 vetted catalogue | 5 |
| rows with all 29 e7fin pixels within 3 px NaN | 9 |

## Rows

| row | tile | landing frame | detector pixel | flux_fit | qfit | SATURATED area px | lowest SCI | highest SCI | JUMP_DET ring fraction | other covering frames | largest other-frame excess | expected peak | excess over expected peak % | largest other-frame S/N | in m7 vetted |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | o105 | nrca4 exposure 2 | (1376, 1349) | 13269 | 3.41 | 45 | −138 | 65 | 1.00 | 1 | 6 | 1360 | 0.4 | 2.6 | no |
| 1 | o118 | nrcb1 exposure 4 | (1137, 1781) | 10314 | 4.54 | 45 | −602 | 480 | 1.00 | 5 | 22 | 1020 | 2.2 | 7.4 | yes |
| 2 | o118 | nrca4 exposure 5 | (1707, 1320) | 7804 | 2.33 | 45 | −678 | 111 | 1.00 | 5 | 3 | 782 | 0.4 | 1.3 | no |
| 3 | o118 | nrcb2 exposure 6 | (1468, 1486) | 14616 | 3.86 | 45 | −639 | 39 | 1.00 | 3 | 9 | 1619 | 0.6 | 3.5 | no |
| 4 | o130 | nrca1 exposure 2 | (394, 2034) | 23082 | 1.32 | 45 | −525 | 75 | 1.00 | 4 | 54 | 2478 | 2.2 | 19.1 | yes |
| 5 | o130 | nrcb3 exposure 5 | (210, 482) | 8167 | 2.32 | 45 | −921 | 388 | 1.00 | 1 | 8 | 826 | 0.9 | 3.0 | yes |
| 6 | o130 | nrcb3 exposure 5 | (217, 488) | 8130 | 2.90 | 45 | −640 | 391 | 1.00 | 1 | 8 | 845 | 1.0 | 3.2 | yes |
| 7 | o130 | nrcb1 exposure 6 | (1092, 997) | 4813 | 3.99 | 45 | −107 | 286 | 1.00 | 5 | 7 | 505 | 1.4 | 2.6 | yes |
| 8 | o138 | nrca1 exposure 1 | (1434, 1838) | 24180 | 2.73 | 93 | −1652 | 170 | 1.00 | 5 | 25 | 2583 | 1.0 | 10.4 | no |

## Other-frame light above S/N 5

Per-frame values within 3 px of the row, over the other covering frames. In each of the three rows a catalogued neighbour lies 0.11 to 0.14 arcsec from the row. In rows 1 and 4 the rendered model of the neighbour accounts for the excess; in row 8 the excess is mostly unmodelled light, and whether it is the wing of the neighbour or a fainter object was not traced. Row 4 exposure 3 is left out of the ranges: it renders the model of row 4, peak 2354, at the frame edge, where 21 of 29 core pixels are NaN and the residual is −1858. It is the only case of the 9 in which the model of a single-frame row appears in a second frame.

| row | F212N m7 vetted neighbour flux | separation arcsec | F480M m7 vetted flux | other-frame excess | per-frame model max | per-frame residual |
|---|---|---|---|---|---|---|
| 1 | 4020 | 0.135 | 490 | 13 to 22 | 18 to 26 | −5 to +10 |
| 4 | 4802 | 0.110 | 2504 | 18 to 54 | 31 to 61 | −6 to +8 |
| 8 | 1235 | 0.143 | 200 | 10 to 25 | 4.5 to 7.0 | −1 to +28 |

## The star that row 6 replaced

All rows lie 0.106 to 0.114 arcsec from row 6.

| catalogue | flux | nmatch | note |
|---|---|---|---|
| F212N m6 vetted | 2096 | 1 | is_saturated false |
| F480M m6 vetted | 4951 | 2 | - |
| F480M m7 vetted | 5022 | 2 | - |
| F212N seed list | 2096 | - | crossband |

## Row 6 rows

| quantity | value |
|---|---|
| mosaic pixel of the star | (5817, 3135) |
| satstar_dao_flux of the m7 raw row 6 | 1188 |
| satstar_match_sep of the m7 raw row 6, arcsec | 0.106 |
| flux of row 6 in the m7 table of the opt arm | 8063 |
| flux of the same row in the production m7 table | 9346.4 |
| F212N m7 vetted rows near the star, opt arm and production | 0 |
| nearest unsaturated production F212N row, arcsec | 0.393 |
| row 5 to row 6, arcsec | 0.28 |

## The star of row 6 in three renders

prod5 is the production render, c7fin the masked render of the control arm of the e7 run. A leftover needs a residual above 0.7 times the data peak.

| render | residual over data peak | residual peak | model at the star |
|---|---|---|---|
| prod5 | 0.682 | 109.7 | 52 |
| c7fin | 0.729 | 117.1 | 46 |
| e7nm | 0.915 | 147.0 | 24 |
