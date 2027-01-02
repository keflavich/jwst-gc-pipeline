# Variance removed of the mosaic closure samples, split by azimuth

The samples of the mosaic closure test (file mosaic_closure.md) are taken at 12 azimuths per ring. This table splits the samples of the rows "all >= 3e5" by the parity of the azimuth index (even: 0, 2, ..., 10; odd: 1, 3, ..., 11) and evaluates the variance removed of each half with the formula of the closure test, which is 1 minus the sum of the squares of nm - C divided by the sum of the squares of nm. The column "all" repeats the rows of mosaic_closure.md. The last column is the share of the sum of nm^2 over all samples of the ring that the 10 samples with the largest nm^2 carry.

## F212N

| ring r (px) | n samples | variance removed all (%) | n even | variance removed even (%) | n odd | variance removed odd (%) | difference even - odd (points) | share of sum nm^2 in the 10 largest samples (%) |
|---|---|---|---|---|---|---|---|---|
| 3.5 | 10379 | 55 | 5194 | 55 | 5185 | 55 | 0 | 14 |
| 5.5 | 10513 | 20 | 5260 | 31 | 5253 | 9 | 22 | 56 |
| 7.0 | 10529 | 73 | 5264 | 74 | 5265 | 72 | 2 | 42 |
| 9.0 | 10527 | 26 | 5263 | 11 | 5264 | 35 | 24 | 58 |
| 11.5 | 10526 | 39 | 5262 | 50 | 5264 | 30 | 20 | 64 |
| 14.0 | 10526 | 3 | 5263 | 8 | 5263 | 3 | 6 | 98 |
| 17.0 | 10524 | 43 | 5262 | 86 | 5262 | 13 | 73 | 70 |
| 20.0 | 10526 | 64 | 5263 | 63 | 5263 | 65 | 2 | 39 |
| 25.0 | 10514 | 67 | 5258 | 67 | 5256 | 66 | 1 | 39 |

Largest difference: 73 points at r = 17.0 px.

## F480M

| ring r (px) | n samples | variance removed all (%) | n even | variance removed even (%) | n odd | variance removed odd (%) | difference even - odd (points) | share of sum nm^2 in the 10 largest samples (%) |
|---|---|---|---|---|---|---|---|---|
| 3.5 | 1098 | 2 | 547 | 0 | 551 | 4 | 3 | 19 |
| 5.5 | 2252 | -14 | 1127 | -9 | 1125 | -21 | 12 | 20 |
| 7.0 | 2392 | 22 | 1198 | 23 | 1194 | 21 | 2 | 29 |
| 9.0 | 2440 | 16 | 1221 | 8 | 1219 | 23 | 15 | 58 |
| 11.5 | 2478 | 12 | 1239 | 5 | 1239 | 17 | 12 | 69 |
| 14.0 | 2500 | 17 | 1250 | 19 | 1250 | 15 | 4 | 58 |
| 17.0 | 2514 | 12 | 1256 | 14 | 1258 | 11 | 3 | 57 |
| 20.0 | 2515 | 6 | 1257 | 5 | 1258 | 9 | 4 | 72 |
| 25.0 | 2516 | 13 | 1256 | 16 | 1260 | 11 | 6 | 55 |

Largest difference: 15 points at r = 9.0 px.
