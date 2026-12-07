# Fix A render on o130 and o118 F212N

Fix A masks SATURATED pixels with SCI below −N ERR in the F212N frames, through the opt-in switch NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA = N of draft PR #1408, which is stacked on PR #1360. It was tested after the study on the F212N products of o130 and o118. The renders use the code of the e7 run with the change of PR #1408 merged in by hand, and the environment of the opt arm. The residual arms re-render the m7 merged-catalogue residual; the data arms rebuild the F212N data i2d with the production mosaic function. The scores follow the definitions of the README and divide by the production data i2d, which still holds the snowball dips. The K = 4 footprint mask of the e7 recipe already blanks the box of 7 × 7 px of all 40 S1 events of the two tiles. m7 photometry and the satstar finder do not read this mask, so the catalogues do not change. o105 and o138, which hold the other 17 S1 events, and F480M were not rendered.

## Arms

| tag | NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA | footprint mask | product |
|---|---|---|---|
| e7fin | absent | on (K = 4 recipe) | e7 opt finalize residual |
| e7nm | absent | off | e7 unmasked re-render |
| b0fin | 0, off | on | re-render |
| s10fin / s10nm | 10 | on / off | re-render |
| s5fin / s5nm | 5 | on / off | re-render |
| d0 / d10 / d5 | 0 / 10 / 5 | n/a | rebuilt data i2d |

## Counts

Leftovers by residual peak and craters by depth, MJy/sr.

| tile | tag | leftovers >=50 | >=100 | >=200 | >=500 | >=1000 | craters >=50 | >=200 | >=500 |
|---|---|---|---|---|---|---|---|---|---|
| o130 | e7nm | 70 | 13 | 11 | 4 | 2 | 56 | 14 | 3 |
| o130 | s10nm | 71 | 13 | 11 | 4 | 2 | 33 | 11 | 3 |
| o130 | s5nm | 71 | 13 | 11 | 4 | 2 | 33 | 11 | 3 |
| o130 | e7fin = b0fin = s10fin = s5fin | 50 | 1 | 0 | 0 | 0 | 5 | 0 | 0 |
| o118 | e7nm | 92 | 18 | 7 | 3 | 1 | 73 | 26 | 2 |
| o118 | s10nm | 94 | 18 | 7 | 3 | 1 | 56 | 24 | 2 |
| o118 | s5nm | 95 | 18 | 7 | 3 | 1 | 55 | 24 | 2 |
| o118 | e7fin = b0fin = s10fin = s5fin | 79 | 16 | 4 | 1 | 0 | 5 | 0 | 0 |
| both | e7nm | 162 | 31 | 18 | 7 | 3 | 129 | 40 | 5 |
| both | s10nm | 165 | 31 | 18 | 7 | 3 | 89 | 35 | 5 |
| both | s5nm | 166 | 31 | 18 | 7 | 3 | 88 | 35 | 5 |
| both | masked arms | 129 | 17 | 4 | 1 | 0 | 10 | 0 | 0 |

## Pixel comparison of the residual mosaics

| tile | pair | NaN only in the first | NaN only in the second | finite px changed by more than 1e-3 MJy/sr | largest change MJy/sr |
|---|---|---|---|---|---|
| o130 | e7nm to s10nm | 0 | 0 | 461 | 301 |
| o130 | e7nm to s5nm | 0 | 0 | 501 | 307 |
| o130 | e7fin to b0fin / s10fin / s5fin | 0 | 0 | 0 | 0 |
| o118 | e7nm to s10nm | 0 | 0 | 431 | 475 |
| o118 | e7nm to s5nm | 0 | 0 | 464 | 490 |
| o118 | e7fin to b0fin / s10fin / s5fin | 0 | 0 | 0 | 0 |

## Detector pixels masked

| tile | N | detector px set to DO_NOT_USE | frames with a masked px |
|---|---|---|---|
| o130 | 10 | 309 | 34 of 48 |
| o130 | 5 | 351 | 35 of 48 |
| o118 | 10 | 276 | 23 of 48 |
| o118 | 5 | 317 | 24 of 48 |

## S1 events

The 40 S1 events of the two tiles, 18 on o118 and 22 on o130. Box minimum: the lowest residual in the box of 7 × 7 px; in the masked arms the whole box is NaN.

| arm | S1 events with a listed crater within 3 px | S1 events with a box minimum below −50 MJy/sr |
|---|---|---|
| e7nm | 40 | 38 |
| s10nm | 1 | 1 |
| s5nm | 0 | 0 |
| e7fin, s10fin, s5fin | 0 | 0 |

The one S1 crater left at N = 10 is o118 (5520, 4543), 413 MJy/sr in e7nm and 81 MJy/sr at N = 10; the rim of its disc holds pixels between −10 and −5 ERR. N = 5 clears it.

## Dips at the S1 events

Dip of the data i2d at the 40 S1 events: the median of the box of 21 × 21 px minus the minimum of the box of 7 × 7 px, MJy/sr. d0 has the switch off, d10 and d5 have N = 10 and N = 5; production is the production data i2d.

| statistic | production | d0 | d10 | d5 |
|---|---|---|---|---|
| median dip | 111 | 109 | 5 | 3 |
| max dip | 489 | 489 | 81 | 16 |
| dips > 50 (of 40) | 39 | 39 | 1 | 0 |
| dips > 20 (of 40) | 40 | 40 | 4 | 0 |

Dips above 20 MJy/sr left at N = 10: o118 (5520, 4543) 81, o118 (5989, 1347) 46, o130 (691, 2670) 30 and o130 (5371, 2926) 23. At N = 5 the largest dip is 16 MJy/sr, at o118 (5520, 4543).

## Data i2d pixels

production to d0 also differs by the single-exposure masks of the e7 recipe, which the production data i2d predates.

| tile | pair | NaN only in the first | NaN only in the second | finite px changed by more than 1e-3 MJy/sr | largest change MJy/sr |
|---|---|---|---|---|---|
| o130 | production to d0 | 29 | 0 | 12 649 | 8 510 |
| o130 | d0 to d10 | 0 | 0 | 699 | 301 |
| o130 | d0 to d5 | 0 | 0 | 739 | 307 |
| o118 | production to d0 | 26 | 0 | 10 139 | 17 400 |
| o118 | d0 to d10 | 0 | 0 | 431 | 1 470 |
| o118 | d0 to d5 | 0 | 0 | 464 | 1 470 |

## New leftovers in the unmasked renders

All lie next to masked pixels. Distances in mosaic px. Three of the peaks were in e7nm at the same height and became listed when the negative disc beside them left the box; at (5386, 4474) the peak rose from 39 to 59 MJy/sr. The scores divide by the production data i2d, so the residual over data values above 2 are inflated by the dips.

| tile | arm | (x, y) | residual peak | residual over data | nearest changed px | nearest S1 event | 3 × 3 peak e7nm to arm |
|---|---|---|---|---|---|---|---|
| o130 | s10nm, s5nm | (11111, 2045) | 51 | 0.98 | 1.0 | 850 | 55 to 55 |
| o118 | s10nm, s5nm | (11211, 3724) | 56 | 0.97 | 1.0 | 2.0 | 60 to 60 |
| o118 | s10nm, s5nm | (5386, 4474) | 55 | 2.59 | 0.0 | 1.4 | 39 to 59 |
| o118 | s5nm | (5517, 4544) | 53 | 2.36 | 0.0 | 3.2 | 53 to 57 |

## Components beside accepted satstar rows

Components flagged at N = 10 within 3 detector px of an accepted satstar row; box of 11 × 11 mosaic px. Events: L leftover and C crater with the value in MJy/sr.

| tile | frame | component centre | area | lowest SCI in ERR | distance px and flux_fit of the accepted row | mosaic (x, y) | e7nm max / min | s10nm max / min | e7nm events | s10nm events |
|---|---|---|---|---|---|---|---|---|---|---|
| o130 | exposure 2 nrca1 | (392, 2034) | 45 | −59 | 0.2, flux_fit 2.31e4 | (1970, 2063) | 7 / −248 | 7 / −248 | C252 | C252 |
| o130 | exposure 5 nrcb3 | (209, 481) | 45 | −78 | 0.4, flux_fit 8.17e3 | (5812, 3130) | 151 / −1 | 151 / −1 | L147 | L147 |
| o130 | exposure 5 nrcb3 | (217, 488) | 45 | −62 | 0.3, flux_fit 8.13e3 | (5820, 3137) | 151 / −167 | 151 / −24 | L147 C170 | L147 |
| o130 | exposure 6 nrcb1 | (1092, 996) | 45 | −22 | 0.1, flux_fit 4.81e3 | (9637, 3674) | 6 / −4 | 6 / −4 | - | - |
| o118 | exposure 4 nrcb1 | (1140, 1779) | 45 | −64 | 0.4, flux_fit 1.03e4 | (8899, 4090) | 10 / 1 | 10 / 1 | - | - |
| o118 | exposure 4 nrcb4 | (508, 1554) | 45 | −14 | 0.5, flux_fit 1.54e6 | (6121, 1678) | 285 / −12165 | 285 / −12165 | - | - |
| o118 | exposure 5 nrca4 | (1706, 1319) | 45 | −84 | 0.5, flux_fit 7.8e3 | (3861, 3868) | 6 / −152 | 6 / −90 | C156 | C94 |
| o118 | exposure 6 nrcb2 | (1466, 1486) | 45 | −76 | 0.4, flux_fit 1.46e4 | (10022, 2005) | 5 / −201 | 7 / −201 | C205 | C205 |

## Side effect at a bright core

In the data i2d at N = 10, one frame of the accepted row below has a SATURATED core pixel below −10 ERR; the mask drops it, so it no longer pulls the drizzled core down. N = 5 adds a rise of 7 to 78 MJy/sr in 4 px at o118 (7592, 964), the core of a row of flux_fit 2.46e6, where the data i2d holds 1189 MJy/sr.

| quantity | value |
|---|---|
| accepted row flux_fit | 1.54e6 |
| mosaic pixel | (6122, 1676) |
| largest rise of the data i2d core, MJy/sr | 1468 |
| core of the data i2d with the switch off, MJy/sr | 18 501 |
| SCI of the dropped core pixel, ERR | −14 |
| inside the footprint mask of the masked residual | yes |

## Area

| tile | finite px of the residual mosaic | NaN added by the footprint mask | mosaic px changed, N = 10 / 5 | DQ_SAT dilation px of the components flagged at N = 10 without an accepted row |
|---|---|---|---|---|
| o130 | 51 826 691 | 2 354 553 (4.54 %) | 461 / 501 | 8 782 in 48 components (0.017 %) |
| o118 | 51 826 855 | 2 828 751 (5.46 %) | 431 / 464 | 6 890 in 36 components (0.013 %) |
