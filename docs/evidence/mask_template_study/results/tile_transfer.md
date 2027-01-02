# Transfer between tiles

Template from the half 0 isolated stars of one tile (cells of detector x flux bin, >= 8 stars), tested on (a) the half 1 isolated stars of the same tile (same-tile hold-out) and (b) all isolated stars of each other tile; and a template from the three other tiles (all halves) tested on the tile.  Variance removed (%) in 5-10 / 10-20 / 20-40 px and the fraction of pixels >= 200 and >= 500 MJy/sr (excess) in the ring zone 6-16 px cleared.  All flux bins together.

## F212N

| template from | tested on | tested stars | train stars | var removed 0-5 | 5-10 | 10-20 | 20-40 | excess>=200 cleared (6-16) | excess>=500 cleared (6-16) | pits<=-5000 cleared (0-5) |
|---|---|---|---|---|---|---|---|---|---|---|
| o105 half0 | same-tile half1 | 1524 | 1589 | 1 | 0 | 3 | -0 | 40 | 45 | 72 |
| o105 half0 | o118 all | 1635 | 1589 | 0 | 1 | 8 | -0 | 32 | 28 | 80 |
| o105 half0 | o130 all | 1535 | 1589 | 14 | 22 | 7 | -3 | 45 | 58 | 82 |
| o105 half0 | o138 all | 2560 | 1589 | 15 | 2 | 12 | -1 | 32 | 32 | 77 |
| other three | o105 all | 3113 | 5730 | 2 | 0 | 5 | 0 | 61 | 60 | 75 |
| o118 half0 | same-tile half1 | 783 | 833 | 0 | 1 | 5 | -0 | 2 | 0 | 4 |
| o118 half0 | o105 all | 2947 | 833 | 1 | 0 | 4 | -0 | 3 | 2 | 12 |
| o118 half0 | o130 all | 1492 | 833 | 6 | 20 | 7 | -1 | 4 | 5 | 21 |
| o118 half0 | o138 all | 2424 | 833 | 6 | 1 | 12 | -0 | 2 | 1 | 14 |
| other three | o118 all | 1635 | 7208 | 0 | 1 | 11 | 0 | 61 | 61 | 85 |
| o130 half0 | same-tile half1 | 705 | 775 | 4 | 18 | 4 | -1 | 1 | 0 | 3 |
| o130 half0 | o105 all | 2816 | 775 | 1 | 0 | 3 | -0 | 4 | 5 | 8 |
| o130 half0 | o118 all | 1490 | 775 | 0 | 1 | 7 | -0 | 3 | 2 | 5 |
| o130 half0 | o138 all | 2314 | 775 | 5 | 1 | 11 | -0 | 2 | 1 | 4 |
| other three | o130 all | 1535 | 7308 | 15 | 28 | 10 | 1 | 75 | 82 | 87 |
| o138 half0 | same-tile half1 | 1300 | 1234 | 9 | 1 | 11 | -3 | 13 | 14 | 56 |
| o138 half0 | o105 all | 3010 | 1234 | 2 | 0 | 3 | -0 | 16 | 10 | 53 |
| o138 half0 | o118 all | 1593 | 1234 | 0 | 1 | 8 | -0 | 22 | 24 | 68 |
| o138 half0 | o130 all | 1509 | 1234 | 12 | 22 | 7 | -1 | 34 | 24 | 65 |
| other three | o138 all | 2560 | 6283 | 16 | 2 | 17 | 0 | 68 | 69 | 82 |

## F480M

| template from | tested on | tested stars | train stars | var removed 0-5 | 5-10 | 10-20 | 20-40 | excess>=200 cleared (6-16) | excess>=500 cleared (6-16) | pits<=-5000 cleared (0-5) |
|---|---|---|---|---|---|---|---|---|---|---|
| o105 half0 | same-tile half1 | 517 | 509 | 19 | 17 | 2 | -1 | 14 | 10 | n/a |
| o105 half0 | o118 all | 623 | 509 | 9 | 2 | 2 | -0 | 14 | 18 | 18 |
| o105 half0 | o130 all | 427 | 509 | 19 | 23 | 24 | -2 | 5 | 2 | n/a |
| o105 half0 | o138 all | 654 | 509 | 20 | 9 | 27 | -1 | 10 | 5 | n/a |
| other three | o105 all | 1026 | 1704 | 18 | 3 | 2 | 0 | 6 | 6 | n/a |
| o118 half0 | same-tile half1 | 321 | 283 | 1 | 1 | 2 | -0 | 1 | 1 | 0 |
| o118 half0 | o105 all | 913 | 283 | 11 | 2 | 2 | 0 | 0 | 0 | n/a |
| o118 half0 | o130 all | 403 | 283 | 18 | 27 | 28 | 0 | 1 | 0 | n/a |
| o118 half0 | o138 all | 604 | 283 | 20 | 10 | 30 | -0 | 3 | 1 | n/a |
| other three | o118 all | 623 | 2107 | 7 | 4 | 3 | 0 | 22 | 34 | 9 |
| o130 half0 | same-tile half1 | 203 | 219 | 20 | 29 | 26 | 0 | 7 | 0 | n/a |
| o130 half0 | o105 all | 899 | 219 | 16 | 2 | 2 | 0 | 1 | 0 | n/a |
| o130 half0 | o118 all | 581 | 219 | 6 | 3 | 3 | 0 | 1 | 1 | 9 |
| o130 half0 | o138 all | 602 | 219 | 25 | 10 | 31 | 0 | 1 | 1 | n/a |
| other three | o130 all | 427 | 2303 | 26 | 27 | 32 | 1 | 11 | 7 | n/a |
| o138 half0 | same-tile half1 | 320 | 334 | 25 | 6 | 27 | 0 | 0 | 0 | n/a |
| o138 half0 | o105 all | 982 | 334 | 13 | 2 | 2 | 0 | 1 | 0 | n/a |
| o138 half0 | o118 all | 611 | 334 | 5 | 3 | 3 | 0 | 1 | 0 | 9 |
| o138 half0 | o130 all | 417 | 334 | 23 | 25 | 29 | 1 | 1 | 0 | n/a |
| other three | o138 all | 654 | 2076 | 25 | 13 | 18 | 0 | 26 | 21 | n/a |

