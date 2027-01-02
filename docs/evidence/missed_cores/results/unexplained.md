# The 22 unexplained events

A class is unexplained when it states what the catalogue chain shows without naming a cause. Value, data peak and model peak in MJy/sr, from the event list of e7nm. NaN at peak: e7fin has no value at the peak pixel. Host flux and host sep over r_sat: flux_fit of the host satstar row and the separation of the event from it in units of the r_sat of that row.

## Classes

| class | events |
|---|---|
| NO_ROW_NEAR_HOST | 16 |
| HOST_CORE_RESIDUAL | 4 |
| ROW_LOST_AFTER_PERFRAME_DAO | 2 |
| all | 22 |

## NO_ROW_NEAR_HOST

| quantity | value |
|---|---|
| events | 16 |
| with an m7 raw row flagged saturated or replaced within 0.2 arcsec | 8 |
| with an m7 raw row of flux_fit 1e4 or more within 0.2 arcsec | 8 |
| host sep over r_sat, min | 1.50 |
| host sep over r_sat, median | 2.29 |
| host sep over r_sat, max | 3.93 |

## Events

| set | tile | band | mosaic pixel | class | value | data peak | model peak | NaN at peak | host flux | host sep over r_sat | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| S4 | o105 | F212N | (8897, 184) | NO_ROW_NEAR_HOST | 239.6 | 277.0 | 110.9 | yes | 5.03e4 | 1.51 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9470, 2181) | HOST_CORE_RESIDUAL | 959.3 | 1305.2 | 1296.1 | yes | 2.19e4 | 0.98 | accepted satstar host row near the event |
| S4 | o105 | F212N | (6277, 2286) | NO_ROW_NEAR_HOST | 134.5 | 138.3 | 25.8 | yes | 2.24e4 | 2.11 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (10074, 2350) | NO_ROW_NEAR_HOST | 102.4 | 123.6 | 51.6 | yes | 2.59e4 | 2.07 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9239, 3286) | HOST_CORE_RESIDUAL | 2689.6 | 3166.8 | 814.9 | yes | 5.15e4 | 0.81 | accepted satstar host row near the event |
| S4 | o105 | F212N | (9240, 3295) | NO_ROW_NEAR_HOST | 248.4 | 255.1 | 51.5 | yes | 5.15e4 | 1.50 | no m6 vetted, seed or m7 raw row at the event |
| S2 | o105 | F212N | (6796, 3296) | NO_ROW_NEAR_HOST | 125.7 | 135.2 | 22.4 | yes | 9.61e7 | 3.93 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9235, 3298) | NO_ROW_NEAR_HOST | 122.5 | 137.1 | 14.6 | yes | 5.15e4 | 2.61 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9462, 3528) | NO_ROW_NEAR_HOST | 143.4 | 163.7 | 47.2 | yes | 8.34e4 | 2.47 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (8509, 3543) | ROW_LOST_AFTER_PERFRAME_DAO | 233.5 | 235.4 | 83.1 | yes | 2.39e4 | 1.56 | seed and per-frame DAO rows at the event, no m7 raw row |
| S4 | o105 | F212N | (6767, 3763) | NO_ROW_NEAR_HOST | 137.8 | 147.7 | 65.7 | yes | 3.32e4 | 1.93 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9439, 3883) | NO_ROW_NEAR_HOST | 102.2 | 103.2 | 1.7 | yes | 3.39e4 | 3.64 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (5440, 3989) | NO_ROW_NEAR_HOST | 119.2 | 126.8 | 67.5 | yes | 2.79e4 | 1.91 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (3232, 4128) | NO_ROW_NEAR_HOST | 132.0 | 161.0 | 97.5 | yes | 5.88e4 | 1.67 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (2204, 4146) | NO_ROW_NEAR_HOST | 124.6 | 171.5 | 85.3 | yes | 2.02e4 | 1.81 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (8146, 4218) | NO_ROW_NEAR_HOST | 172.3 | 175.8 | 17.4 | yes | 2.83e4 | 2.99 | no m6 vetted, seed or m7 raw row at the event |
| S3 | o105 | F480M | (1527, 2158) | HOST_CORE_RESIDUAL | 1922.0 | 1980.6 | 57.5 | yes | 5.37e5 | 1.63 | accepted satstar host row near the event |
| S4 | o130 | F212N | (2101, 848) | HOST_CORE_RESIDUAL | 374.4 | 374.5 | 1539.3 | yes | 7.34e4 | 0.09 | accepted satstar host row near the event |
| S4 | o130 | F212N | (5817, 3135) | ROW_LOST_AFTER_PERFRAME_DAO | 147.0 | 160.7 | 24.2 | yes | 8063 | 1.10 | seed and per-frame DAO rows at the event, no m7 raw row |
| S2 | o138 | F212N | (4353, 1838) | NO_ROW_NEAR_HOST | 179.7 | 247.3 | 70.3 | yes | 1.8e7 | 3.24 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o138 | F212N | (4354, 3624) | NO_ROW_NEAR_HOST | 226.1 | 233.2 | 20.7 | yes | 2.64e4 | 2.53 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o138 | F212N | (10854, 3908) | NO_ROW_NEAR_HOST | 100.1 | 117.5 | 43.3 | yes | 5.75e4 | 3.14 | no m6 vetted, seed or m7 raw row at the event |

## SATURATED components on the unexplained events

Landing components, as defined in `snowball_events.md`, in the covering frames of the unexplained events. The last column tells whether the component is a row of the k = 20 table of `negative_pixel_sweep.md`, the F212N components with a pixel below −20 ERR beside an accepted satstar row.

| event | class | frame | event detector pixel | component centroid | area px | in the k = 20 table |
|---|---|---|---|---|---|---|
| o105 F480M (1527, 2158) | HOST_CORE_RESIDUAL | nrcalong exposure 1 | (739.5, 1971.9) | (751, 1974) | 395 | no |
| o105 F480M (1527, 2158) | HOST_CORE_RESIDUAL | nrcalong exposure 5 | (1520.9, 1972.3) | (1533, 1974) | 356 | no |
| o105 F480M (1527, 2158) | HOST_CORE_RESIDUAL | nrcalong exposure 6 | (1130.6, 1973.0) | (1142, 1975) | 340 | no |
| o130 F212N (2101, 848) | HOST_CORE_RESIDUAL | nrca1 exposure 6 | (1315.5, 484.5) | (1316, 484) | 23 | no |
| o130 F212N (5817, 3135) | ROW_LOST_AFTER_PERFRAME_DAO | nrcb3 exposure 5 | (213.6, 485.9) | (217, 488) | 45 | yes, snowball-like, accepted flux 8130 |
