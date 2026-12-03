# Snowball-veto counts over all accepted satstar rows

Counts of the accepted satstar rows that candidate veto rules would remove, over the four tiles of the opt arm of the e7 run, in F212N and F480M, measured after the study. An accepted satstar row is an m7 row with is_saturated and replaced_saturated both set; it matches a row of the consolidated satstar catalogue within 0.01 arcsec, which gives n_frames_fit, seed_kind, the landing exposure and flux_fit. Counts are given for all rows and for the rows also in the m7 vetted catalogue, which the renders read. Each row is projected into the 48 F212N or 12 F480M frames of its tile. A frame covers a row when it has 3 or more finite unflagged pixels within 1.5 px of it, or a SATURATED pixel there, which counts as a SATURATED core. Excess and expected peak are defined as in `snowball_row_vetting.md`.

## Rules

| rule | definition |
|---|---|
| (a) at T | n_frames_fit 1; ≥ 1 covering frame besides the landing frame; no SATURATED core in any of them; their largest excess < T × 0.1 × flux_fit. T = 2, 5 and 10 %. |
| (b) | The landing-frame SATURATED component has ≥ 1 pixel with SCI < −20 ERR, and a JUMP_DET ring fraction ≥ 0.9. |
| (b1) | (b) with n_frames_fit 1. |
| (c) | n_frames_fit 1 and ≥ 2 covering frames, the landing frame included. |

## Population

| band | satstar rows | in m7 vetted | n_frames_fit 1 | n_frames_fit 1 in m7 vetted |
|---|---|---|---|---|
| F212N | 21632 | 21411 | 3007 | 2787 |
| F480M | 3432 | 3427 | 507 | 503 |

## Rows each rule removes

| rule | F212N rows | F212N in m7 vetted | F480M rows | F480M in m7 vetted |
|---|---|---|---|---|
| (a) at 2 % | 210 | 12 | 6 | 4 |
| (a) at 5 % | 234 | 19 | 11 | 7 |
| (a) at 10 % | 242 | 23 | 13 | 9 |
| (b) | 10 | 6 | 28 | 28 |
| (b1) | 9 | 5 | 2 | 2 |
| (c) | 1931 | 1724 | 397 | 393 |

## The vetted rows under the rules

How many of the 9 vetted rows of `snowball_row_vetting.md` each rule removes. Rule (a) at 2 % keeps row 1, whose excess is 2.2 %. The rows that both (a) at 5 % and (b) remove are exactly the 9 vetted rows, 5 of them in m7 vetted, in both bands together.

| rule | vetted rows removed, of 9 |
|---|---|
| (a) at 2 % | 8 |
| (a) at 5 % | 9 |
| (a) at 10 % | 9 |
| (b) | 9 |
| (b1) | 9 |

## Rows that only rule (c) removes

Rows that (c) removes and neither (a) at 10 % nor (b) removes. Other-frame excess: the largest excess over the other covering frames over 0.1 × flux_fit, percentiles 10, 50 and 90 per tile. The last column counts the rows with an m7 vetted row of the other band within 0.06 arcsec and nmatch 2 or more.

| tile | band | rows | in m7 vetted | SATURATED core in another frame | other-frame excess %, p10, p50, p90 | excess 20 % or more | other-band m7 vetted row |
|---|---|---|---|---|---|---|---|
| o105 | F212N | 929 | 929 | 15 | 94.4, 102.8, 107.3 | 913 | 868 |
| o118 | F212N | 243 | 243 | 2 | 94.4, 102.7, 107.5 | 240 | 226 |
| o130 | F212N | 201 | 201 | 7 | 97.0, 103.7, 107.7 | 194 | 196 |
| o138 | F212N | 330 | 329 | 8 | 95.0, 103.0, 107.0 | 320 | 305 |
| o105 | F480M | 214 | 214 | 207 | 38.5, 64.3, 77.3 | 6 | 196 |
| o118 | F480M | 65 | 65 | 60 | 40.6, 80.0, 83.4 | 4 | 53 |
| o130 | F480M | 56 | 56 | 51 | 69.0, 80.8, 86.5 | 5 | 53 |
| o138 | F480M | 48 | 48 | 46 | 21.5, 42.8, 64.1 | 1 | 44 |

## Rows that only rule (c) removes, sums

| band | rows | in m7 vetted | SATURATED core in another frame | other-band m7 vetted row |
|---|---|---|---|---|
| F212N | 1703 | 1702 | 32 | 1595 |
| F480M | 383 | 383 | 364 | 346 |

## Classes of the removed rows

Rows that (a) at 10 % or (b) removes. "Removed rows" includes the 9 vetted rows of `snowball_row_vetting.md`, which "of the 9" counts; the class columns count the other removed rows, all rows. The first matching class applies. N: snowball-like, negative core. P: snowball-like, positive core. E: NaN core at the detector edge. I: NaN core inside the detector. O: other single-frame event. X: unclear, other-frame excess of 5 to 10 %. U: a real fainter star under the row. S: a real saturated star. N and P read as snowball-like, U and S as real stars, and E, I, O and X as unclear.

| band | removed rows | removed rows in m7 vetted | of the 9 | N | P | E | I | O | X | U | S |
|---|---|---|---|---|---|---|---|---|---|---|---|
| F212N | 243 | 24 | 9 | 0 | 13 | 133 | 47 | 4 | 2 | 34 | 1 |
| F480M | 41 | 37 | 0 | 0 | 3 | 1 | 2 | 3 | 2 | 2 | 28 |

## Rows that look like real stars

Summary of the class-S and class-U rows of the last table. "Replaced a DAO row" counts the rows with a finite satstar_dao_flux.

| class | rows | removed by (a) at 5 % | removed by (a) at 10 % only | removed by (a) at any threshold | removed by (b) | in m7 vetted | replaced a DAO row |
|---|---|---|---|---|---|---|---|
| S | 29 | 0 | 0 | 0 | 29 | 29 | 1 |
| U | 36 | 30 | 6 | 36 | 0 | 4 | 33 |

## Flux of the U rows

For every U row the other covering frames show less than 10 % of the peak that flux_fit predicts. The ratios use the unrounded fluxes.

| quantity | value |
|---|---|
| U rows that replaced a DAO row | 33 |
| flux_fit over the replaced DAO flux, smallest | 10 |
| flux_fit over the replaced DAO flux, median | 52 |
| flux_fit over the replaced DAO flux, largest | 992 |
| U rows whose other-frame peak is 0.51 to 1.81 × 0.1 × the replaced DAO flux | 24 |

## DAO overwrites among the removed rows

Rows that (a) at 5 % or (b) removes and that overwrote a DAO row, with the number of those DAO rows that have an m7 vetted row of the other band within 0.15 arcsec.

| tile | band | removed rows | removed rows in m7 vetted | overwrote a DAO row | overwrote a DAO row, in m7 vetted | with other-band support | with other-band support, in m7 vetted |
|---|---|---|---|---|---|---|---|
| o105 | F212N | 69 | 5 | 24 | 3 | 5 | 2 |
| o118 | F212N | 36 | 5 | 9 | 4 | 7 | 2 |
| o130 | F212N | 49 | 6 | 12 | 4 | 5 | 3 |
| o138 | F212N | 81 | 4 | 16 | 1 | 6 | 0 |
| o105 | F480M | 12 | 10 | 5 | 4 | 5 | 4 |
| o118 | F480M | 8 | 7 | 0 | 0 | 0 | 0 |
| o130 | F480M | 8 | 7 | 2 | 2 | 1 | 1 |
| o138 | F480M | 11 | 11 | 1 | 1 | 1 | 1 |
| all | F212N | 235 | 20 | 61 | 12 | 23 | 7 |
| all | F480M | 39 | 35 | 8 | 7 | 7 | 6 |

## Class-S and class-U rows

(x, y) is the pixel of the e7nm mosaic of the band, 0-based. Rules: a2, a5 and a10 are rule (a) at 2, 5 and 10 %; b and c are rules (b) and (c). e7nm resid is the largest e7nm residual within 0.1 arcsec of the row, a dash where the mosaic core is NaN. DAO is satstar_dao_flux at satstar_match_sep.

| class | tile | band | (x, y) | flux_fit | n_frames_fit | rules | in m7 vetted | e7nm resid | DAO | evidence |
|---|---|---|---|---|---|---|---|---|---|---|
| S | o138 | F212N | (7147.4, 1614.9) | 1067267 | 4 | b | yes | 7285 | - | SATURATED core in another covering frame; n_frames_fit 4; F480M m7 vetted 0.006 arcsec flux 124025 nmatch 4 |
| S | o105 | F480M | (1037.2, 1955.0) | 679192 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.008 arcsec flux 2349414 nmatch 4 |
| S | o105 | F480M | (4227.6, 1606.5) | 353696 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.002 arcsec flux 1549952 nmatch 4 |
| S | o105 | F480M | (4192.4, 423.2) | 284440 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.004 arcsec flux 1022178 nmatch 4 |
| S | o105 | F480M | (2688.8, 131.0) | 249400 | 1 | b | yes | - | - | F212N m7 vetted 0.013 arcsec flux 1338777 nmatch 1 |
| S | o105 | F480M | (3485.5, 1880.4) | 235606 | 4 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 4; F212N m7 vetted 0.003 arcsec flux 2638384 nmatch 4 |
| S | o105 | F480M | (4330.9, 1690.7) | 201158 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.005 arcsec flux 1354582 nmatch 6 |
| S | o105 | F480M | (3498.3, 2149.3) | 17997 | 1 | bc | yes | 31 | 17856 @ 0.003 arcsec | SATURATED core in another covering frame; F212N m7 vetted 0.004 arcsec flux 130136 nmatch 2 |
| S | o118 | F480M | (4856.7, 933.1) | 592333 | 4 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 4; F212N m7 vetted 0.003 arcsec flux 3009866 nmatch 4 |
| S | o118 | F480M | (4878.4, 1122.3) | 577468 | 4 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 4; F212N m7 vetted 0.005 arcsec flux 407881 nmatch 4 |
| S | o118 | F480M | (3952.4, 689.8) | 530870 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.004 arcsec flux 2638220 nmatch 6 |
| S | o118 | F480M | (1027.4, 2028.0) | 375921 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.008 arcsec flux 2129556 nmatch 4 |
| S | o118 | F480M | (991.3, 2094.2) | 260093 | 3 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 3; F212N m7 vetted 0.010 arcsec flux 671986 nmatch 3 |
| S | o118 | F480M | (4554.2, 474.4) | 251433 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.001 arcsec flux 1445367 nmatch 4 |
| S | o130 | F480M | (4909.4, 1516.9) | 450864 | 4 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 4; F212N m7 vetted 0.005 arcsec flux 2282597 nmatch 4 |
| S | o130 | F480M | (3518.7, 1633.8) | 436577 | 4 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 4; F212N m7 vetted 0.004 arcsec flux 7719441 nmatch 4 |
| S | o130 | F480M | (1110.9, 2125.0) | 306099 | 3 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 3; F212N m7 vetted 0.006 arcsec flux 302887 nmatch 3 |
| S | o130 | F480M | (3539.4, 691.3) | 287042 | 4 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 4; F212N m7 vetted 0.004 arcsec flux 1808021 nmatch 6 |
| S | o130 | F480M | (3575.4, 1260.5) | 167225 | 5 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 5; F212N m7 vetted 0.006 arcsec flux 2774285 nmatch 3 |
| S | o138 | F480M | (4745.5, 793.5) | 1968051 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.004 arcsec flux 13320183 nmatch 6 |
| S | o138 | F480M | (4239.2, 1189.5) | 904749 | 5 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 5; F212N m7 vetted 0.022 arcsec flux 5957176 nmatch 6 |
| S | o138 | F480M | (5397.6, 1063.6) | 721258 | 2 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 2; F212N m7 vetted 0.003 arcsec flux 6391999 nmatch 1 |
| S | o138 | F480M | (5031.6, 424.1) | 341113 | 4 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 4; F212N m7 vetted 0.005 arcsec flux 3001647 nmatch 4 |
| S | o138 | F480M | (3993.5, 460.9) | 272157 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.002 arcsec flux 1899349 nmatch 6 |
| S | o138 | F480M | (4345.0, 2147.3) | 251852 | 3 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 3; F212N m7 vetted 0.005 arcsec flux 2412342 nmatch 3 |
| S | o138 | F480M | (4318.3, 831.1) | 239505 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.002 arcsec flux 2272042 nmatch 6 |
| S | o138 | F480M | (4006.5, 2109.9) | 226359 | 3 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 3; F212N m7 vetted 0.023 arcsec flux 2041324 nmatch 5 |
| S | o138 | F480M | (888.7, 1217.8) | 219780 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.005 arcsec flux 2237640 nmatch 3 |
| S | o138 | F480M | (4487.9, 753.4) | 173285 | 6 | b | yes | - | - | SATURATED core in another covering frame; n_frames_fit 6; F212N m7 vetted 0.002 arcsec flux 1390295 nmatch 6 |
| U | o105 | F212N | (2109.5, 848.9) | 122523 | 1 | a2a5a10c | no | 16 | 123 @ 0.094 arcsec | own m6 vetted unsat at replaced DAO pos flux 123 nmatch 3 |
| U | o105 | F212N | (2752.7, 2415.3) | 57110 | 1 | a2a5a10c | no | 90 | 910 @ 0.029 arcsec | other-frame peak 111 = 1.23 × 0.1 × replaced DAO flux 910 |
| U | o105 | F212N | (1325.2, 485.9) | 46915 | 1 | a2a5a10c | no | 32 | 258 @ 0.064 arcsec | other-frame peak 25 = 0.99 × 0.1 × replaced DAO flux 258 |
| U | o105 | F212N | (10062.9, 3566.2) | 45627 | 1 | a2a5a10c | no | 96 | - | other-frame peak 46 and e7nm residual 96 at the row |
| U | o105 | F212N | (1758.5, 2420.9) | 40722 | 1 | a2a5a10c | no | 61 | 618 @ 0.062 arcsec | other-frame peak 50 = 0.81 × 0.1 × replaced DAO flux 618 |
| U | o105 | F212N | (1726.8, 2420.6) | 29821 | 1 | a2a5a10c | no | 106 | 1070 @ 0.078 arcsec | other-frame peak 54 = 0.51 × 0.1 × replaced DAO flux 1070 |
| U | o105 | F212N | (9351.7, 2181.2) | 27261 | 1 | a5a10c | no | 102 | 1175 @ 0.068 arcsec | other-frame peak 87 = 0.74 × 0.1 × replaced DAO flux 1175 |
| U | o105 | F212N | (930.2, 2063.2) | 26145 | 1 | a2a5a10c | no | 39 | 403 @ 0.048 arcsec | other-frame peak 43 = 1.07 × 0.1 × replaced DAO flux 403 |
| U | o105 | F212N | (2826.9, 2060.4) | 25997 | 1 | a10c | yes | 107 | 1294 @ 0.054 arcsec | other-frame peak 157 = 1.21 × 0.1 × replaced DAO flux 1294 |
| U | o105 | F212N | (1105.6, 2409.3) | 21590 | 1 | a5a10c | yes | 206 | 491 @ 0.046 arcsec | F480M m7 vetted 0.025 arcsec flux 461 nmatch 4; other-frame peak 53 = 1.08 × 0.1 × replaced DAO flux 491 |
| U | o105 | F212N | (8572.1, 2118.7) | 21497 | 1 | a2a5a10c | no | 30 | 222 @ 0.035 arcsec | other-frame peak 25 = 1.14 × 0.1 × replaced DAO flux 222 |
| U | o105 | F212N | (1831.5, 2073.1) | 20993 | 1 | a10c | no | 105 | 1136 @ 0.060 arcsec | other-frame peak 112 = 0.99 × 0.1 × replaced DAO flux 1136 |
| U | o105 | F212N | (1745.3, 2062.3) | 15115 | 1 | a5a10c | no | 48 | 481 @ 0.057 arcsec | other-frame peak 34 = 0.71 × 0.1 × replaced DAO flux 481 |
| U | o105 | F212N | (8576.1, 2185.6) | 10881 | 1 | a5a10c | no | 33 | 272 @ 0.063 arcsec | other-frame peak 29 = 1.08 × 0.1 × replaced DAO flux 272 |
| U | o105 | F212N | (9183.4, 2343.7) | 10054 | 1 | a10c | yes | 65 | 970 @ 0.068 arcsec | other-frame peak 91 = 0.94 × 0.1 × replaced DAO flux 970 |
| U | o118 | F212N | (1561.7, 1226.3) | 241841 | 1 | a5a10c | no | 336 | - | other-frame peak 634 and e7nm residual 336 at the row |
| U | o118 | F212N | (2116.6, 506.5) | 89103 | 1 | a2a5a10c | no | 22 | 197 @ 0.097 arcsec | own m6 vetted unsat at replaced DAO pos flux 194 nmatch 3 |
| U | o118 | F212N | (2880.1, 871.0) | 70449 | 1 | a2a5a10c | no | 61 | 666 @ 0.106 arcsec | own m6 vetted unsat at replaced DAO pos flux 660 nmatch 3 |
| U | o118 | F212N | (2895.5, 514.6) | 39349 | 1 | a2a5a10c | no | 6 | - | F480M m7 vetted 0.044 arcsec flux 14 nmatch 5 |
| U | o118 | F212N | (322.2, 2400.4) | 18975 | 1 | a2a5a10 | no | 38 | 367 @ 0.051 arcsec | F480M m7 vetted 0.039 arcsec flux 352 nmatch 2; other-frame peak 32 = 0.87 × 0.1 × replaced DAO flux 367 |
| U | o118 | F212N | (1175.8, 2065.5) | 11247 | 1 | a2a5a10c | no | 34 | 329 @ 0.084 arcsec | own m6 vetted unsat at replaced DAO pos flux 325 nmatch 2 |
| U | o130 | F212N | (1335.6, 838.9) | 89720 | 1 | a2a5a10c | no | 25 | 227 @ 0.010 arcsec | other-frame peak 24 = 1.06 × 0.1 × replaced DAO flux 227 |
| U | o130 | F212N | (2101.0, 847.8) | 73357 | 1 | a10c | no | 380 | 4602 @ 0.007 arcsec | F480M m7 vetted 0.009 arcsec flux 2598 nmatch 6; other-frame peak 444 = 0.96 × 0.1 × replaced DAO flux 4602 |
| U | o130 | F212N | (1610.7, 2418.8) | 39466 | 1 | a5a10c | no | 67 | 668 @ 0.028 arcsec | other-frame peak 121 = 1.81 × 0.1 × replaced DAO flux 668 |
| U | o130 | F212N | (390.0, 2399.2) | 14316 | 1 | a5a10c | no | 31 | 303 @ 0.035 arcsec | F480M m7 vetted 0.047 arcsec flux 60 nmatch 2; other-frame peak 29 = 0.95 × 0.1 × replaced DAO flux 303 |
| U | o138 | F212N | (3609.5, 2219.5) | 142429 | 1 | a2a5a10c | no | 156 | 1704 @ 0.043 arcsec | own m6 vetted unsat 0.045 arcsec flux 1713 nmatch 2; other-frame peak 267 = 1.57 × 0.1 × replaced DAO flux 1704 |
| U | o138 | F212N | (1030.2, 2409.4) | 53724 | 1 | a2a5a10c | no | 39 | 453 @ 0.074 arcsec | other-frame peak 24 = 0.54 × 0.1 × replaced DAO flux 453 |
| U | o138 | F212N | (2665.6, 2074.7) | 46969 | 1 | a10c | no | 106 | 1156 @ 0.045 arcsec | other-frame peak 267 and e7nm residual 106 at the row |
| U | o138 | F212N | (1732.6, 2073.9) | 25082 | 1 | a2a5a10c | no | 30 | 270 @ 0.054 arcsec | other-frame peak 27 = 1.02 × 0.1 × replaced DAO flux 270 |
| U | o138 | F212N | (3598.2, 2072.3) | 23346 | 1 | a5a10c | no | 84 | 686 @ 0.040 arcsec | other-frame peak 80 = 1.17 × 0.1 × replaced DAO flux 686 |
| U | o138 | F212N | (2584.3, 2071.4) | 17315 | 1 | a5a10c | no | 83 | 953 @ 0.101 arcsec | other-frame peak 45 and e7nm residual 83 at the row |
| U | o138 | F212N | (1643.6, 2070.8) | 7862 | 1 | a5a10c | no | 26 | 263 @ 0.055 arcsec | other-frame peak 24 = 0.92 × 0.1 × replaced DAO flux 263 |
| U | o138 | F212N | (7606.9, 2665.1) | 5710 | 1 | a2a5a10c | no | 10 | 74 @ 0.090 arcsec | own m6 vetted unsat at replaced DAO pos flux 68 nmatch 2 |
| U | o138 | F212N | (28.0, 2054.7) | 3231 | 1 | a10 | no | 30 | 296 @ 0.048 arcsec | other-frame peak 22 = 0.73 × 0.1 × replaced DAO flux 296 |
| U | o105 | F480M | (3197.5, 1925.9) | 34815 | 1 | a2a5a10c | no | 18 | 173 @ 0.204 arcsec | own m6 vetted unsat at replaced DAO pos flux 174 nmatch 3 |
| U | o105 | F480M | (4026.1, 1282.7) | 2823 | 1 | a5a10c | yes | 15 | 45 @ 0.114 arcsec | own m6 vetted unsat at replaced DAO pos flux 27 nmatch 5 |
