# Sweep of the SATURATED components with pixels far below zero

All frames of the four tiles. A component is a connected group of SATURATED pixels of 4 px or more in one frame. It is flagged at k when it holds at least one finite pixel with SCI below −k ERR. A component is beside a satstar row when the row lies within 3 detector px of one of its pixels. The DQ_SAT-dilated area is the area of the same components dilated by 4 px, the DQ_SAT dilation of the e7 recipe. The 57 landing components of S1 are among the flagged F212N components at k = 5.

## Frames and components per tile

| band | tile | frames | SATURATED components | components with a pixel below −5 ERR |
|---|---|---|---|---|
| F212N | o105 | 48 | 4460 | 34 |
| F212N | o118 | 48 | 2738 | 41 |
| F212N | o130 | 48 | 2556 | 53 |
| F212N | o138 | 48 | 3558 | 30 |
| F480M | o105 | 12 | 10019 | 251 |
| F480M | o118 | 12 | 4927 | 216 |
| F480M | o130 | 12 | 4109 | 165 |
| F480M | o138 | 12 | 4382 | 237 |

## Flagged components by threshold

| band | k | flagged components | beside an accepted row | beside a rejected row | beside a severity-dropped row | beside any row | median area px | median JUMP_DET fraction | pixels below −k ERR | DQ_SAT-dilated px |
|---|---|---|---|---|---|---|---|---|---|---|
| F212N | 5 | 158 | 21 | 41 | 99 | 158 | 45 | 0.31 | 1071 | 30101 |
| F212N | 10 | 153 | 18 | 36 | 99 | 153 | 45 | 0.31 | 936 | 28900 |
| F212N | 20 | 146 | 13 | 36 | 97 | 146 | 45 | 0.31 | 713 | 27064 |
| F212N | 50 | 107 | 7 | 29 | 71 | 107 | 45 | 0.36 | 277 | 20211 |
| F480M | 5 | 869 | 747 | 85 | 1 | 832 | 195 | 0.58 | 2601 | 373861 |
| F480M | 10 | 776 | 665 | 77 | 1 | 742 | 196 | 0.58 | 2224 | 333220 |
| F480M | 20 | 634 | 532 | 68 | 1 | 600 | 195 | 0.58 | 1605 | 269636 |
| F480M | 50 | 359 | 287 | 52 | 0 | 338 | 197 | 0.58 | 663 | 152241 |

## F212N components beside an accepted satstar row at k = 20

Star-like: highest SCI of 1e4 MJy/sr or more (4 components). Snowball-like: highest SCI below 1e4 MJy/sr (9 components). Accepted flux is the flux_fit of the nearest accepted satstar row, at the given distance in detector px.

| tile | frame | detector pixel | area px | JUMP_DET px | lowest SCI | highest SCI | most negative pixel ERR | accepted flux | distance px | look |
|---|---|---|---|---|---|---|---|---|---|---|
| o105 | jw10678105001_02101_00001_nrcb4 | (1524, 530) | 9 | 0 | −575 | 13687 | 31.8 | 1.27e5 | 0.11 | star-like |
| o105 | jw10678105001_02101_00002_nrca4 | (1376, 1348) | 45 | 9 | −138 | 65 | 31.7 | 1.33e4 | 0.30 | snowball-like |
| o105 | jw10678105001_02101_00003_nrca3 | (1639, 978) | 45 | 9 | −339 | 65497 | 39.4 | 6.99e5 | 0.52 | star-like |
| o118 | jw10678118001_02101_00004_nrcb1 | (1140, 1779) | 45 | 45 | −602 | 480 | 64.2 | 1.03e4 | 0.36 | snowball-like |
| o118 | jw10678118001_02101_00005_nrca4 | (1706, 1319) | 45 | 9 | −678 | 111 | 84.2 | 7804 | 0.49 | snowball-like |
| o118 | jw10678118001_02101_00006_nrcb2 | (1466, 1486) | 45 | 45 | −639 | 39 | 75.6 | 1.46e4 | 0.40 | snowball-like |
| o130 | jw10678130001_02101_00002_nrca1 | (392, 2034) | 45 | 45 | −525 | 75 | 59.4 | 2.31e4 | 0.23 | snowball-like |
| o130 | jw10678130001_02101_00005_nrcb3 | (209, 481) | 45 | 9 | −921 | 388 | 77.9 | 8167 | 0.45 | snowball-like |
| o130 | jw10678130001_02101_00005_nrcb3 | (217, 488) | 45 | 9 | −640 | 391 | 61.5 | 8130 | 0.31 | snowball-like |
| o130 | jw10678130001_02101_00006_nrcb1 | (1092, 996) | 45 | 9 | −107 | 286 | 21.8 | 4813 | 0.09 | snowball-like |
| o138 | jw10678138001_02101_00001_nrca1 | (1435, 1836) | 93 | 37 | −1652 | 170 | 119.6 | 2.42e4 | 0.27 | snowball-like |
| o138 | jw10678138001_02101_00004_nrcb4 | (492, 1315) | 45 | 9 | −206 | 136497 | 25.9 | 1.38e6 | 0.11 | star-like |
| o138 | jw10678138001_02101_00006_nrcb4 | (762, 1136) | 46 | 10 | −226 | 92452 | 29.4 | 1.08e6 | 0.60 | star-like |
