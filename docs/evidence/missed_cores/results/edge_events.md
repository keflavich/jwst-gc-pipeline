# Events at the footprint edge

dE is the distance of the event from the edge of the mosaic footprint in mosaic px. This file lists the events with dE of 12 mosaic px or less, the edge threshold of the classifier. Value is the e7nm residual peak in MJy/sr. Covering frames are the frames whose detector holds the event pixel. Contributing frames, the column n_cover of the hidden-event list of PR #1397, are the frames that contribute to the mosaic pixel; for some events they are fewer. The detector-edge distance is the smallest distance of the event position from the detector edge over the covering frames, in detector px. A row is at the event within 0.05 arcsec in F212N and 0.10 arcsec in F480M; a per-frame DAO row is at the event within 1.5 detector px.

## Distances

| quantity | unit | min | median | max |
|---|---|---|---|---|
| footprint distance dE | mosaic px | 1 | 2 | 9 |
| detector-edge distance | detector px | −0.33 | 3.38 | 11.57 |

## Edge events by class and set

| class | S1 F212N | S2 F212N | S3 F480M | S4 F212N | all |
|---|---|---|---|---|---|
| EDGE_M7_ROW_PRESENT |  |  |  | 1 | 1 |
| EDGE_NO_M7_ROW |  | 11 | 8 | 13 | 32 |
| EDGE_ROW_LOST_AT_VETTING |  |  |  | 2 | 2 |
| SATSTAR_SEVERITY_DROPPED |  |  | 2 |  | 2 |
| all | 0 | 11 | 10 | 16 | 37 |

## Catalogue presence of the EDGE-class events

| quantity | events |
|---|---|
| events of the three EDGE classes | 35 |
| with one contributing frame | 31 |
| with an m6 vetted row at the event | 2 |
| with a seed row at the event | 6 |
| with a per-frame DAO row at the event in at least one frame | 6 |
| with an m7 raw row at the event | 3 |
| with a seed row and a per-frame DAO row and no m7 raw row | 3 |
| with dE of 3 mosaic px or less | 23 |

## Edge band of e7fin

The edge band of e7fin masks 8 mosaic px from the footprint edge.

| quantity | events |
|---|---|
| edge events | 37 |
| with dE of 8 mosaic px or less | 36 |
| with dE above 8 mosaic px | 1 |

## Per-event table

| event | set | class | value | dE | detector-edge distance | contributing frames | m6 vetted row | seed row | m7 raw row | m7 vetted row | per-frame DAO frames |
|---|---|---|---|---|---|---|---|---|---|---|---|
| o105 F212N (452, 9) | S2 | EDGE_NO_M7_ROW | 695.8 | 2 | 4.91 | 1 | False | False | False | False | 0 |
| o105 F212N (461, 9) | S2 | EDGE_NO_M7_ROW | 777.2 | 2 | 4.93 | 1 | False | False | False | False | 0 |
| o105 F212N (441, 11) | S2 | EDGE_NO_M7_ROW | 133.8 | 4 | 6.85 | 1 | False | False | False | False | 0 |
| o105 F212N (14, 14) | S2 | EDGE_NO_M7_ROW | 383.6 | 2 | 4.77 | 1 | False | False | False | False | 0 |
| o105 F212N (23, 17) | S4 | EDGE_ROW_LOST_AT_VETTING | 220.7 | 9 | 11.57 | 1 | False | True | True | False | 1 |
| o105 F212N (11369, 2871) | S4 | EDGE_NO_M7_ROW | 350.9 | 2 | 2.84 | 1 | False | False | False | False | 0 |
| o105 F212N (11366, 2874) | S4 | EDGE_NO_M7_ROW | 213.5 | 5 | 5.80 | 2 | False | False | False | False | 0 |
| o105 F212N (11364, 2880) | S4 | EDGE_NO_M7_ROW | 179.5 | 6 | 7.68 | 2 | False | False | False | False | 0 |
| o105 F212N (11355, 3306) | S2 | EDGE_NO_M7_ROW | 102.1 | 6 | 6.84 | 2 | False | False | False | False | 0 |
| o105 F212N (11349, 3805) | S4 | EDGE_NO_M7_ROW | 341.9 | 2 | 1.94 | 1 | False | True | False | False | 1 |
| o105 F212N (4121, 4590) | S4 | EDGE_NO_M7_ROW | 119.6 | 2 | 0.85 | 1 | False | False | False | False | 0 |
| o105 F212N (5365, 4599) | S2 | EDGE_NO_M7_ROW | 188.0 | 6 | 8.88 | 1 | False | False | False | False | 0 |
| o105 F212N (5354, 4602) | S4 | EDGE_NO_M7_ROW | 152.5 | 3 | 5.66 | 1 | False | False | False | False | 0 |
| o105 F212N (8706, 4695) | S2 | EDGE_NO_M7_ROW | 101.7 | 4 | 1.59 | 1 | False | True | False | False | 1 |
| o105 F480M (1140, 6) | S3 | EDGE_NO_M7_ROW | 221.7 | 1 | 0.30 | 1 | False | False | False | False | 0 |
| o105 F480M (1147, 6) | S3 | EDGE_NO_M7_ROW | 215.6 | 1 | 0.35 | 1 | False | False | False | False | 0 |
| o105 F480M (4041, 2271) | S3 | EDGE_NO_M7_ROW | 232.7 | 1 | −0.33 | 1 | False | False | False | False | 0 |
| o118 F212N (1992, 4571) | S2 | EDGE_NO_M7_ROW | 181.7 | 1 | 3.38 | 1 | False | False | False | False | 0 |
| o118 F212N (9263, 4702) | S4 | EDGE_M7_ROW_PRESENT | 213.5 | 1 | 0.84 | 1 | True | True | True | True | 2 |
| o118 F212N (10645, 4718) | S2 | EDGE_NO_M7_ROW | 113.4 | 2 | 4.29 | 1 | False | False | False | False | 0 |
| o118 F480M (1983, 4) | S3 | EDGE_NO_M7_ROW | 103.1 | 1 | 2.06 | 1 | False | False | False | False | 0 |
| o118 F480M (4384, 44) | S3 | EDGE_NO_M7_ROW | 256.7 | 1 | 1.00 | 1 | False | False | False | False | 0 |
| o118 F480M (4391, 44) | S3 | EDGE_NO_M7_ROW | 227.7 | 1 | 0.93 | 1 | False | False | False | False | 0 |
| o118 F480M (54, 2228) | S3 | SATSTAR_SEVERITY_DROPPED | 1162.5 | 3 | 6.01 | 1 | False | False | False | False | 0 |
| o118 F480M (61, 2228) | S3 | SATSTAR_SEVERITY_DROPPED | 1188.1 | 3 | 5.93 | 1 | False | False | False | False | 0 |
| o130 F212N (5952, 114) | S4 | EDGE_NO_M7_ROW | 368.3 | 5 | 7.31 | 1 | False | False | False | False | 0 |
| o130 F212N (5943, 115) | S4 | EDGE_NO_M7_ROW | 364.9 | 6 | 8.36 | 1 | False | False | False | False | 0 |
| o130 F212N (5949, 115) | S4 | EDGE_NO_M7_ROW | 463.4 | 6 | 8.31 | 1 | False | False | False | False | 0 |
| o130 F480M (159, 17) | S3 | EDGE_NO_M7_ROW | 120.3 | 5 | 7.87 | 1 | False | False | False | False | 0 |
| o138 F212N (3357, 12) | S4 | EDGE_NO_M7_ROW | 115.0 | 2 | 0.36 | 1 | False | False | False | False | 0 |
| o138 F212N (4583, 25) | S2 | EDGE_NO_M7_ROW | 284.5 | 2 | 1.15 | 1 | False | True | False | False | 1 |
| o138 F212N (4595, 25) | S2 | EDGE_NO_M7_ROW | 334.9 | 2 | 1.07 | 1 | False | False | False | False | 0 |
| o138 F212N (8572, 142) | S4 | EDGE_NO_M7_ROW | 126.3 | 2 | 2.51 | 1 | False | False | False | False | 0 |
| o138 F212N (8581, 142) | S4 | EDGE_NO_M7_ROW | 236.7 | 2 | 2.30 | 1 | False | False | False | False | 0 |
| o138 F212N (8586, 142) | S4 | EDGE_NO_M7_ROW | 195.8 | 2 | 2.19 | 1 | False | False | False | False | 0 |
| o138 F212N (4027, 4584) | S4 | EDGE_ROW_LOST_AT_VETTING | 191.0 | 6 | 5.26 | 3 | True | True | True | False | 2 |
| o138 F480M (1734, 4) | S3 | EDGE_NO_M7_ROW | 138.8 | 1 | 1.37 | 1 | False | False | False | False | 0 |
