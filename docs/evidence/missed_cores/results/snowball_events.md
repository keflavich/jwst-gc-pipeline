# S1: the 57 hidden F212N craters with k_needed above 4

Covering frames are the frames whose detector holds the event pixel. Contributing frames, the column n_cover of the hidden-event list of PR #1397, are the frames that contribute to the mosaic pixel; for some events they are fewer. A landing component is a connected SATURATED component of 4 px or more in a covering frame, one of whose pixels maps onto the mosaic pixel of the event; its frame is the landing frame. ERR is the ERR array of the same frame at the pixel. The satstar rows of a landing component are the rows of the per-frame satstar tables within 12 detector px of its centroid; for the S1 events they lie 0.00 to 3.00 px from it.

## Landing components

| quantity | unit | min | median | max |
|---|---|---|---|---|
| SATURATED component area | px | 9 | 45 | 171 |
| pixels with JUMP_DET | px | 4 | 37 | 171 |
| pixels with DO_NOT_USE | px | 0 | 0 | 6 |
| lowest SCI | MJy/sr | −1448 | −716 | −176 |
| lowest SCI below zero | ERR | 28.2 | 75.2 | 118.8 |
| highest SCI | MJy/sr | 5.9 | 153.1 | 493.2 |
| contributing frames | frames | 1 | 4 | 6 |
| crater depth in e7nm | MJy/sr | 51.2 | 103.1 | 488.6 |
| k_needed |  | 4.7 | 14.6 | 53.0 |
| host separation over r_sat |  | 5.3 | 15.2 | 53.8 |

## Counts

| quantity | events |
|---|---|
| events | 57 |
| events with exactly one landing frame | 57 |
| events whose peak pixel only the DQ_SAT dilation covers | 57 |
| events with JUMP_DET pixels in the landing component | 57 |
| events with DO_NOT_USE pixels in the landing component | 19 |
| events with an accepted satstar row on the landing component | 0 |
| events with a rejected satstar row on the landing component | 19 |
| events with a severity-dropped row on the landing component | 38 |
| events with both a rejected and a severity-dropped row | 0 |
| events with a per-frame DAO row on the landing component | 0 |

## Rejected satstar rows on the landing components

| reject reason | rows |
|---|---|
| fit_quality_gate | 14 |
| implied_peak_gate | 5 |
| all | 19 |

## Severity-dropped rows on the landing components

core_peak in MJy/sr; floor is the F212N severity floor of the finder.

| rows | count | min core_peak | median core_peak | max core_peak | floor |
|---|---|---|---|---|---|
| severity-dropped rows | 38 | 12 | 133 | 306 | 4000 |

## Catalogue rows near the event

Events with a row within the given separation of the event.

| catalogue | within 0.1 arcsec | within 0.3 arcsec |
|---|---|---|
| m6 vetted | 6 | 45 |
| seed | 6 | 46 |
| m7 raw | 9 | 48 |
| m7 vetted | 6 | 46 |

## Contributing frames

| contributing frames | events |
|---|---|
| 1 | 2 |
| 2 | 12 |
| 3 | 2 |
| 4 | 15 |
| 6 | 26 |

## Tiles

| tile | events |
|---|---|
| o105 | 9 |
| o118 | 18 |
| o130 | 22 |
| o138 | 8 |

## Proxy of a SATURATED-aware negative-pixel mask

For each event, the unmasked crater depth D is scaled to the box of 3 × 3 px of the landing frame, and the box minimum is computed again after the SATURATED pixels with SCI below −k ERR are dropped. The proxy uses one frame, leaves out the weights of the other contributing frames and is no render. Depth and positive excess in MJy/sr. The unmasked depth D of the 57 events is 51 to 489 MJy/sr, median 103.

| k | depth 50 or less | depth 25 or less | median depth | max depth | max positive excess |
|---|---|---|---|---|---|
| 5 | 57 | 57 | 1 | 20 | 36 |
| 10 | 57 | 54 | 4 | 46 | 36 |
| 20 | 54 | 44 | 15 | 153 | 36 |
| 50 | 34 | 9 | 48 | 172 | 36 |

## Per-event table

Value is the e7nm crater depth in MJy/sr; lowest SCI in MJy/sr; below zero in ERR.

| tile | mosaic pixel | value | contributing frames | k_needed | landing frame | area px | JUMP_DET px | DO_NOT_USE px | lowest SCI | below zero ERR | highest SCI | satstar rows on the component |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| o105 | (10476, 186) | 274.8 | 2 | 22.4 | nrcb2 exposure 3 | 45 | 45 | 0 | −1253 | 106.9 | 59.2 | severity-dropped, core_peak 59 |
| o105 | (8904, 1487) | 60.0 | 6 | 17.9 | nrcb4 exposure 2 | 9 | 4 | 0 | −741 | 61.7 | 105.7 | severity-dropped, core_peak 106 |
| o105 | (7888, 1812) | 112.4 | 6 | 18.8 | nrcb2 exposure 5 | 63 | 63 | 2 | −904 | 86.4 | 290.7 | rejected, fit_quality_gate, flux 6863 |
| o105 | (3726, 3038) | 139.9 | 4 | 8.3 | nrca4 exposure 5 | 45 | 45 | 0 | −997 | 98.0 | 187.2 | severity-dropped, core_peak 187 |
| o105 | (4422, 3113) | 67.1 | 4 | 4.7 | nrca4 exposure 2 | 45 | 45 | 0 | −865 | 103.3 | 267.0 | severity-dropped, core_peak 267 |
| o105 | (2666, 3691) | 84.1 | 6 | 14.9 | nrca2 exposure 3 | 45 | 45 | 0 | −584 | 51.5 | 153.1 | severity-dropped, core_peak 153 |
| o105 | (6949, 3739) | 110.4 | 4 | 4.8 | nrcb3 exposure 6 | 45 | 9 | 4 | −666 | 66.8 | 493.2 | rejected, fit_quality_gate, flux 2.14e4 |
| o105 | (4587, 4152) | 194.5 | 4 | 10.2 | nrca4 exposure 3 | 73 | 25 | 2 | −1168 | 118.8 | 193.7 | rejected, fit_quality_gate, flux 1.38e4 |
| o105 | (2582, 4164) | 65.1 | 6 | 9.7 | nrca2 exposure 2 | 45 | 45 | 1 | −442 | 40.8 | 310.6 | rejected, fit_quality_gate, flux 1.86e4 |
| o118 | (8856, 1142) | 58.8 | 6 | 18.6 | nrcb2 exposure 6 | 89 | 33 | 1 | −647 | 75.2 | 169.0 | rejected, implied_peak_gate, flux 1.83e4 |
| o118 | (5989, 1347) | 488.6 | 2 | 22.6 | nrcb4 exposure 4 | 45 | 45 | 1 | −1158 | 109.5 | 26.8 | rejected, fit_quality_gate, flux 5185 |
| o118 | (7398, 1939) | 60.6 | 6 | 9.2 | nrcb4 exposure 4 | 45 | 9 | 0 | −588 | 74.5 | 133.3 | severity-dropped, core_peak 133 |
| o118 | (3618, 2633) | 160.5 | 4 | 21.4 | nrca4 exposure 5 | 45 | 45 | 0 | −860 | 87.3 | 126.8 | severity-dropped, core_peak 127 |
| o118 | (5181, 2711) | 112.3 | 2 | 33.0 | nrca4 exposure 2 | 45 | 9 | 0 | −339 | 73.7 | 25.6 | severity-dropped, core_peak 26 |
| o118 | (1466, 3653) | 195.5 | 4 | 13.6 | nrca2 exposure 6 | 45 | 45 | 0 | −1207 | 93.1 | 133.7 | severity-dropped, core_peak 134 |
| o118 | (11213, 3724) | 148.5 | 2 | 11.6 | nrcb1 exposure 1 | 45 | 9 | 6 | −535 | 51.7 | 174.3 | rejected, fit_quality_gate, flux 5323 |
| o118 | (359, 3776) | 51.5 | 2 | 21.3 | nrca2 exposure 5 | 45 | 10 | 0 | −176 | 28.2 | 172.4 | severity-dropped, core_peak 172 |
| o118 | (4905, 3817) | 62.7 | 4 | 36.2 | nrca4 exposure 6 | 45 | 45 | 2 | −541 | 68.6 | 294.0 | rejected, implied_peak_gate, flux 4832 |
| o118 | (9278, 3878) | 101.7 | 4 | 14.1 | nrcb1 exposure 6 | 45 | 45 | 0 | −889 | 76.6 | 211.0 | severity-dropped, core_peak 211 |
| o118 | (822, 3993) | 137.5 | 4 | 10.1 | nrca2 exposure 4 | 73 | 73 | 0 | −916 | 84.9 | 250.4 | severity-dropped, core_peak 250 |
| o118 | (2395, 4001) | 140.3 | 6 | 12.3 | nrca4 exposure 4 | 171 | 171 | 4 | −1198 | 104.0 | 366.7 | rejected, fit_quality_gate, flux 4074 |
| o118 | (2406, 4001) | 84.6 | 6 | 11.9 | nrca4 exposure 5 | 45 | 45 | 0 | −608 | 73.4 | 240.6 | severity-dropped, core_peak 241 |
| o118 | (2397, 4005) | 137.3 | 6 | 12.9 | nrca4 exposure 4 | 171 | 171 | 4 | −1198 | 104.0 | 366.7 | rejected, fit_quality_gate, flux 4074 |
| o118 | (2401, 4012) | 90.4 | 6 | 13.8 | nrca4 exposure 4 | 171 | 171 | 4 | −1198 | 104.0 | 366.7 | rejected, fit_quality_gate, flux 4074 |
| o118 | (10307, 4182) | 70.2 | 4 | 12.8 | nrcb1 exposure 3 | 45 | 9 | 0 | −544 | 57.8 | 172.0 | severity-dropped, core_peak 172 |
| o118 | (5385, 4473) | 84.8 | 1 | 19.7 | nrca4 exposure 1 | 37 | 32 | 0 | −435 | 53.9 | 243.8 | severity-dropped, core_peak 244 |
| o118 | (5520, 4543) | 413.1 | 1 | 10.0 | nrca4 exposure 1 | 61 | 19 | 0 | −452 | 50.8 | 258.6 | severity-dropped, core_peak 259 |
| o130 | (8099, 566) | 153.0 | 6 | 34.4 | nrcb4 exposure 2 | 45 | 9 | 0 | −1087 | 104.6 | 305.7 | severity-dropped, core_peak 306 |
| o130 | (7151, 606) | 301.5 | 4 | 12.2 | nrcb4 exposure 5 | 45 | 45 | 1 | −1448 | 118.6 | 253.5 | rejected, fit_quality_gate, flux 1386 |
| o130 | (6515, 1068) | 95.2 | 4 | 16.4 | nrcb4 exposure 6 | 45 | 45 | 0 | −660 | 85.8 | 103.6 | severity-dropped, core_peak 104 |
| o130 | (8187, 1622) | 122.2 | 6 | 9.4 | nrcb4 exposure 3 | 69 | 69 | 1 | −1408 | 117.5 | 255.5 | rejected, fit_quality_gate, flux 1.93e4 |
| o130 | (10300, 1790) | 194.9 | 4 | 16.7 | nrcb2 exposure 3 | 59 | 15 | 0 | −881 | 91.9 | 213.4 | severity-dropped, core_peak 213 |
| o130 | (9100, 1795) | 54.9 | 6 | 17.7 | nrcb4 exposure 1 | 45 | 45 | 0 | −423 | 56.1 | 58.6 | severity-dropped, core_peak 59 |
| o130 | (7978, 2198) | 107.2 | 3 | 12.5 | nrcb4 exposure 1 | 45 | 9 | 0 | −387 | 55.0 | 127.3 | severity-dropped, core_peak 127 |
| o130 | (691, 2670) | 307.8 | 2 | 14.6 | nrca2 exposure 5 | 45 | 45 | 0 | −975 | 77.6 | 89.6 | severity-dropped, core_peak 90 |
| o130 | (9476, 2748) | 60.9 | 6 | 40.9 | nrcb1 exposure 4 | 45 | 45 | 3 | −508 | 34.6 | 196.4 | rejected, implied_peak_gate, flux 5600 |
| o130 | (3932, 2902) | 109.4 | 6 | 15.9 | nrca4 exposure 3 | 45 | 9 | 1 | −1273 | 99.7 | 5.9 | rejected, fit_quality_gate, flux −2034 |
| o130 | (5371, 2926) | 274.5 | 2 | 40.5 | nrca4 exposure 2 | 45 | 45 | 2 | −654 | 64.8 | 31.3 | rejected, implied_peak_gate, flux 8727 |
| o130 | (3443, 3048) | 51.2 | 6 | 53.0 | nrca4 exposure 5 | 45 | 9 | 0 | −703 | 88.2 | 225.2 | severity-dropped, core_peak 225 |
| o130 | (7767, 3151) | 104.4 | 4 | 11.8 | nrcb3 exposure 2 | 45 | 45 | 0 | −716 | 68.4 | 211.4 | severity-dropped, core_peak 211 |
| o130 | (4074, 3152) | 144.6 | 6 | 17.6 | nrca4 exposure 1 | 69 | 69 | 0 | −1233 | 99.6 | 146.4 | severity-dropped, core_peak 146 |
| o130 | (7514, 3639) | 99.4 | 6 | 7.3 | nrcb3 exposure 4 | 63 | 19 | 1 | −1061 | 86.6 | 34.1 | rejected, implied_peak_gate, flux 1.36e4 |
| o130 | (2436, 3892) | 150.2 | 6 | 11.4 | nrca2 exposure 6 | 45 | 45 | 1 | −1210 | 94.3 | 152.6 | rejected, fit_quality_gate, flux 999 |
| o130 | (6315, 3965) | 92.8 | 2 | 25.1 | nrcb3 exposure 5 | 63 | 20 | 0 | −458 | 75.4 | 49.7 | severity-dropped, core_peak 50 |
| o130 | (1858, 4044) | 57.1 | 6 | 11.5 | nrca2 exposure 1 | 73 | 23 | 0 | −625 | 57.3 | 76.2 | severity-dropped, core_peak 76 |
| o130 | (1859, 4047) | 53.9 | 6 | 10.8 | nrca2 exposure 1 | 73 | 23 | 0 | −625 | 57.3 | 76.2 | severity-dropped, core_peak 76 |
| o130 | (1662, 4085) | 122.0 | 6 | 15.9 | nrca2 exposure 4 | 45 | 9 | 0 | −1224 | 102.1 | 11.9 | severity-dropped, core_peak 12 |
| o130 | (10508, 4100) | 91.6 | 4 | 23.4 | nrcb1 exposure 1 | 45 | 9 | 0 | −720 | 66.7 | 190.6 | severity-dropped, core_peak 191 |
| o130 | (7168, 4532) | 151.3 | 2 | 8.8 | nrcb3 exposure 6 | 45 | 9 | 0 | −519 | 45.4 | 63.3 | severity-dropped, core_peak 63 |
| o138 | (4197, 881) | 55.8 | 6 | 14.8 | nrca3 exposure 1 | 45 | 45 | 0 | −522 | 67.7 | 178.9 | severity-dropped, core_peak 179 |
| o138 | (2510, 1473) | 61.3 | 6 | 8.8 | nrca1 exposure 3 | 45 | 9 | 1 | −596 | 73.4 | 79.7 | rejected, fit_quality_gate, flux 2.08e4 |
| o138 | (11184, 2054) | 76.1 | 2 | 8.4 | nrcb2 exposure 2 | 61 | 19 | 0 | −248 | 52.6 | 135.7 | severity-dropped, core_peak 136 |
| o138 | (6378, 2097) | 87.6 | 2 | 17.6 | nrcb4 exposure 4 | 37 | 37 | 0 | −261 | 36.1 | 131.8 | severity-dropped, core_peak 132 |
| o138 | (4147, 3342) | 95.2 | 6 | 15.4 | nrca4 exposure 3 | 89 | 35 | 0 | −852 | 88.8 | 117.3 | severity-dropped, core_peak 117 |
| o138 | (6187, 3373) | 399.5 | 2 | 9.5 | nrcb3 exposure 4 | 45 | 9 | 0 | −1363 | 99.9 | 128.1 | severity-dropped, core_peak 128 |
| o138 | (7913, 4263) | 80.5 | 6 | 16.4 | nrcb3 exposure 3 | 37 | 37 | 0 | −726 | 73.7 | 121.0 | severity-dropped, core_peak 121 |
| o138 | (3473, 4520) | 103.1 | 3 | 21.9 | nrca4 exposure 5 | 45 | 45 | 0 | −505 | 66.7 | 129.6 | severity-dropped, core_peak 130 |
