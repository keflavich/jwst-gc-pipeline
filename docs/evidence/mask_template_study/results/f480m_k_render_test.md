# F480M render test of the mask radius K

The F480M mergedcat residual mosaics of the four tiles were rendered again from the catalogs of the e7 opt run with the K discs of the footprint mask at K = 4, 3 and 2 of the satstar radius. Nothing else of the recipe changes (ring tier 1: flux >= 1e6, 25 px; ring tier 2: flux >= 3e4, 8 px; rejected-satstar footprints; DQ_SAT dilation 4 px; edge band 8 px). The mask acts at render time only, so no fit is repeated. The K = 4 render equals the masked render of the e7 opt run at every finite pixel (0 pixels differ) and has the same NaN pattern; the K = 3 and K = 2 renders equal it at every pixel that is finite in both (0 pixels differ, largest difference 0 MJy/sr). Leftovers and craters are counted with the definitions of the README of this folder and a matching radius of 0.094 arcsec (3 px of 0.031223 arcsec).

## Masked share of the finite pixels of the unmasked render (%)

| render | o105 | o118 | o130 | o138 |
|:---|---:|---:|---:|---:|
| K = 4 (e7 recipe) | 23.327 | 11.425 | 8.360 | 10.188 |
| K = 3 | 15.578 | 7.808 | 5.889 | 6.985 |
| K = 2 | 9.298 | 5.023 | 4.038 | 4.564 |

Area saved against K = 4 (percentage points of the tile): K = 3: 7.75 / 3.62 / 2.47 / 3.20; K = 2: 14.03 / 6.40 / 4.32 / 5.62 (o105 / o118 / o130 / o138).

## Counts

Leftovers: peak of the residual of at least the value in the column, residual over data above 0.7. Craters: depth of at least the value in the column and depth over model above 0.3.

| render | tile | leftovers >= 50 | >= 100 | >= 200 | >= 500 | >= 1000 | craters >= 50 | >= 200 | >= 500 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| unmasked render | o105 | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |
| K = 4 (e7 recipe) | o105 | 49 | 2 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | o105 | 53 | 2 | 0 | 0 | 0 | 1 | 0 | 0 |
| K = 2 | o105 | 59 | 3 | 0 | 0 | 0 | 2 | 0 | 0 |
| unmasked render | o118 | 111 | 63 | 51 | 45 | 36 | 5 | 4 | 3 |
| K = 4 (e7 recipe) | o118 | 44 | 6 | 1 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | o118 | 45 | 6 | 1 | 0 | 0 | 0 | 0 | 0 |
| K = 2 | o118 | 48 | 6 | 1 | 0 | 0 | 1 | 0 | 0 |
| unmasked render | o130 | 82 | 26 | 18 | 14 | 11 | 1 | 0 | 0 |
| K = 4 (e7 recipe) | o130 | 53 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | o130 | 53 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 2 | o130 | 54 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| unmasked render | o138 | 89 | 43 | 36 | 35 | 32 | 0 | 0 | 0 |
| K = 4 (e7 recipe) | o138 | 40 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | o138 | 43 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 2 | o138 | 46 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |
| unmasked render | four tiles | 481 | 265 | 231 | 193 | 156 | 26 | 16 | 11 |
| K = 4 (e7 recipe) | four tiles | 186 | 17 | 1 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | four tiles | 194 | 17 | 1 | 0 | 0 | 1 | 0 | 0 |
| K = 2 | four tiles | 207 | 18 | 1 | 0 | 0 | 3 | 0 | 0 |

## Events that appear when K is lowered

Leftovers of at least 50 MJy/sr and craters of at least 50 MJy/sr listed in the K = 3 or K = 2 render with no counterpart within 0.094 arcsec in the K = 4 render. In the other direction, every leftover of at least 50 MJy/sr of the K = 4 render has a counterpart within 0.094 arcsec in the K = 3 render and in the K = 2 render, with a peak between 0.5 and 1.5 times its K = 4 peak. The K = 4 render lists no crater of at least 50 MJy/sr. The mosaic pixel is the pixel of the F480M mosaic of the tile. The last column is "yes" when the unmasked render lists an event within 0.094 arcsec, which is then an event that the K = 4 mask hides and a smaller K lets through; it is "no" when the unmasked render has no such event, so that the listing comes from the render itself (its NaN pattern and block statistics).

| K | tile | kind | mosaic pixel (x, y) | class of the leftover, or distance of the nearest vetted row of the crater | peak (leftover) or depth (crater), MJy/sr | listed in the unmasked render |
|---:|:---|:---|:---|:---|---:|:---|
| 3 | o105 | leftover | (3308, 47) | SATSTAR_NEAR | 63 | yes |
| 3 | o105 | leftover | (1213, 30) | VETTED_BUT_UNSUBTRACTED | 56 | yes |
| 3 | o105 | leftover | (5254, 1736) | SATSTAR_NEAR | 53 | yes |
| 3 | o105 | leftover | (3385, 1489) | NOT_IN_M7_CATALOG | 50 | yes |
| 3 | o105 | crater | (667, 775) | 0.024 arcsec | 52 | no |
| 3 | o118 | leftover | (2128, 1103) | NOT_IN_M7_CATALOG | 59 | yes |
| 3 | o138 | leftover | (328, 2010) | VETTED_BUT_UNSUBTRACTED | 84 | yes |
| 3 | o138 | leftover | (331, 1838) | NOT_IN_M7_CATALOG | 71 | yes |
| 3 | o138 | leftover | (3102, 962) | VETTED_BUT_UNSUBTRACTED | 58 | yes |
| 2 | o105 | leftover | (5455, 1501) | VETTED_OUT | 118 | no |
| 2 | o105 | leftover | (891, 2191) | SATSTAR_NEAR | 83 | yes |
| 2 | o105 | leftover | (4198, 1560) | NOT_IN_M7_CATALOG | 72 | yes |
| 2 | o105 | leftover | (3407, 1966) | SATSTAR_NEAR | 66 | no |
| 2 | o105 | leftover | (3927, 1713) | SATSTAR_NEAR | 66 | yes |
| 2 | o105 | leftover | (3308, 47) | SATSTAR_NEAR | 63 | yes |
| 2 | o105 | leftover | (5254, 1735) | SATSTAR_NEAR | 61 | yes |
| 2 | o105 | leftover | (4200, 1556) | NOT_IN_M7_CATALOG | 58 | yes |
| 2 | o105 | leftover | (1213, 30) | VETTED_BUT_UNSUBTRACTED | 56 | yes |
| 2 | o105 | leftover | (3385, 1489) | NOT_IN_M7_CATALOG | 50 | yes |
| 2 | o105 | crater | (5473, 1537) | 0.968 arcsec | 117 | no |
| 2 | o105 | crater | (509, 354) | 1.112 arcsec | 105 | yes |
| 2 | o118 | leftover | (703, 89) | NOT_IN_M7_CATALOG | 77 | no |
| 2 | o118 | leftover | (2548, 41) | VETTED_BUT_UNSUBTRACTED | 77 | yes |
| 2 | o118 | leftover | (329, 1838) | SATSTAR_NEAR | 60 | yes |
| 2 | o118 | leftover | (2128, 1103) | NOT_IN_M7_CATALOG | 59 | yes |
| 2 | o118 | crater | (4532, 474) | 0.832 arcsec | 79 | no |
| 2 | o130 | leftover | (5518, 1605) | NOT_IN_M7_CATALOG | 77 | yes |
| 2 | o138 | leftover | (2505, 90) | NOT_IN_M7_CATALOG | 90 | yes |
| 2 | o138 | leftover | (328, 2010) | VETTED_BUT_UNSUBTRACTED | 84 | yes |
| 2 | o138 | leftover | (331, 1838) | NOT_IN_M7_CATALOG | 71 | yes |
| 2 | o138 | leftover | (3570, 2130) | VETTED_OUT | 70 | yes |
| 2 | o138 | leftover | (3102, 962) | VETTED_BUT_UNSUBTRACTED | 58 | yes |
| 2 | o138 | leftover | (5422, 1040) | NOT_IN_M7_CATALOG | 57 | yes |

Totals over the four tiles: K = 3 adds 8 leftovers and 1 crater; K = 2 adds 21 leftovers and 3 craters. Of these, the unmasked render does not list 0 leftovers and 1 crater (K = 3) and 3 leftovers and 2 craters (K = 2). Every leftover of the K = 3 list is in the K = 2 list (one of them 1 px away); the crater at (667, 775) of the K = 3 list has a depth below 50 MJy/sr at K = 2.
