# Event replay tables

## F212N

Event-level effect of the template correction (13 x 13 px box extremum of the unmasked render e7nm, host-fold-excluded templates pooled over the four tiles). resolved = corrected value below the scan threshold (leftover < 100, crater depth < 50 MJy/sr); halved = corrected value < 50 % of the original; worse = > 125 %. predicted = a template-corrected row (flux >= 1e5, flags 0/1/17, < 40 det px) reaches at least one pixel of the box.

| kind | set | N | predicted | resolved | halved | worse | median value | median corrected |
|---|---|---|---|---|---|---|---|---|
| leftover | hidden by e7fin | 130 | 61 | 2 | 0 | 2 | 236 | 234 |
| leftover | persist in e7fin | 71 | 9 | 0 | 0 | 0 | 121 | 122 |
| leftover | hidden, host flux >= 1e5, sep < 40 px | 50 | 50 | 1 | 0 | 2 | 650 | 635 |
| crater | hidden by e7fin | 307 | 197 | 46 | 85 | 6 | 151 | 115 |
| crater | persist in e7fin | 15 | 3 | 0 | 0 | 0 | 75 | 75 |
| crater | hidden, host flux >= 1e5, sep < 40 px | 179 | 179 | 46 | 85 | 6 | 161 | 91 |

F212N hidden leftovers by smallest K that hides them (rows) and host flux_fit (columns): resolved / N  (resolved = corrected below the scan threshold)

| k_needed | <1e5 | 1e5-3e5 | 3e5-1e6 | >=1e6 | all |
|---|---|---|---|---|---|
| <=1 | 0 / 19 | 0 / 1 | 0 / 8 | 0 / 4 | 0 / 32 |
| 1-2 | 1 / 23 | 1 / 12 | 0 / 6 | 0 / 6 | 2 / 47 |
| 2-3 | 0 / 6 | 0 / 2 | 0 / 4 | 0 / 3 | 0 / 15 |
| 3-4 | 0 / 1 | 0 / 2 | 0 / 2 | 0 / 3 | 0 / 8 |
| >4 | 0 / 20 | 0 / 3 | 0 / 3 | 0 / 2 | 0 / 28 |

F212N hidden craters by smallest K that hides them (rows) and host flux_fit (columns): resolved / N  (resolved = corrected below the scan threshold)

| k_needed | <1e5 | 1e5-3e5 | 3e5-1e6 | >=1e6 | all |
|---|---|---|---|---|---|
| <=1 | 0 / 41 | 0 / 6 | 0 / 3 | 2 / 13 | 2 / 63 |
| 1-2 | 0 / 2 | 0 / 1 | 0 / 4 | 26 / 118 | 26 / 125 |
| 2-3 | 0 / 2 | 0 / 0 | 1 / 2 | 15 / 36 | 16 / 40 |
| 3-4 | 0 / 0 | 0 / 0 | 0 / 2 | 2 / 20 | 2 / 22 |
| >4 | 0 / 34 | 0 / 7 | 0 / 7 | 0 / 9 | 0 / 57 |

F212N: lowering K from 4 to K' (the other mask components unchanged).  Events hidden by e7fin that no other component (ring tiers, DQ_SAT dilation, edge band) hides and whose smallest hiding K exceeds K': they would reappear (events hidden only by the rejected-satstar footprints, which no K' changes, are not counted).  "template resolves" = corrected value below the scan threshold.  Area = range (minimum to maximum) over the four tiles of the union-mask area saved, in % of the finite pixels of the tile.

| K' | area saved (% of tile, min-max) | reappearing leftovers | resolved by template | net leftovers | reappearing craters | resolved by template | net craters |
|---|---|---|---|---|---|---|---|
| 3 | 1.4-4.7 | 7 | 0 | 7 | 21 | 1 | 20 |
| 2 | 2.3-8.1 | 18 | 0 | 18 | 35 | 3 | 32 |
| 1 | 2.7-9.4 | 33 | 1 | 32 | 51 | 7 | 44 |
| 0 | 2.8-10.0 | 39 | 1 | 38 | 51 | 7 | 44 |

## F480M

Event-level effect of the template correction (13 x 13 px box extremum of the unmasked render e7nm, host-fold-excluded templates pooled over the four tiles). resolved = corrected value below the scan threshold (leftover < 100, crater depth < 50 MJy/sr); halved = corrected value < 50 % of the original; worse = > 125 %. predicted = a template-corrected row (flux >= 1e5, flags 0/1/17, < 40 det px) reaches at least one pixel of the box.

| kind | set | N | predicted | resolved | halved | worse | median value | median corrected |
|---|---|---|---|---|---|---|---|---|
| leftover | hidden by e7fin | 248 | 192 | 1 | 0 | 0 | 1289 | 1259 |
| leftover | persist in e7fin | 17 | 0 | 0 | 0 | 0 | 113 | 113 |
| leftover | hidden, host flux >= 1e5, sep < 40 px | 183 | 183 | 1 | 0 | 0 | 1569 | 1522 |
| crater | hidden by e7fin | 26 | 17 | 0 | 0 | 3 | 370 | 575 |
| crater | hidden, host flux >= 1e5, sep < 40 px | 15 | 15 | 0 | 0 | 3 | 356 | 540 |

F480M hidden leftovers by smallest K that hides them (rows) and host flux_fit (columns): resolved / N  (resolved = corrected below the scan threshold)

| k_needed | <1e5 | 1e5-3e5 | 3e5-1e6 | >=1e6 | all |
|---|---|---|---|---|---|
| <=1 | 0 / 37 | 0 / 34 | 1 / 41 | 0 / 103 | 1 / 215 |
| 1-2 | 0 / 7 | 0 / 0 | 0 / 1 | 0 / 1 | 0 / 9 |
| 2-3 | 0 / 0 | 0 / 2 | 0 / 0 | 0 / 1 | 0 / 3 |
| 3-4 | 0 / 1 | 0 / 0 | 0 / 1 | 0 / 0 | 0 / 2 |
| >4 | 0 / 10 | 0 / 3 | 0 / 5 | 0 / 1 | 0 / 19 |

F480M hidden craters by smallest K that hides them (rows) and host flux_fit (columns): resolved / N  (resolved = corrected below the scan threshold)

| k_needed | <1e5 | 1e5-3e5 | 3e5-1e6 | >=1e6 | all |
|---|---|---|---|---|---|
| <=1 | 0 / 8 | 0 / 7 | 0 / 7 | 0 / 1 | 0 / 23 |
| 1-2 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 2-3 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 1 | 0 / 1 |
| 3-4 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| >4 | 0 / 1 | 0 / 0 | 0 / 0 | 0 / 1 | 0 / 2 |

F480M: lowering K from 4 to K' (the other mask components unchanged).  Events hidden by e7fin that no other component (ring tiers, DQ_SAT dilation, edge band) hides and whose smallest hiding K exceeds K': they would reappear (events hidden only by the rejected-satstar footprints, which no K' changes, are not counted).  "template resolves" = corrected value below the scan threshold.  Area = range (minimum to maximum) over the four tiles of the union-mask area saved, in % of the finite pixels of the tile.

| K' | area saved (% of tile, min-max) | reappearing leftovers | resolved by template | net leftovers | reappearing craters | resolved by template | net craters |
|---|---|---|---|---|---|---|---|
| 3 | 2.5-7.7 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | 4.3-14.0 | 0 | 0 | 0 | 1 | 0 | 1 |
| 1 | 5.1-16.6 | 3 | 0 | 3 | 1 | 0 | 1 |
| 0 | 5.1-16.6 | 3 | 0 | 3 | 1 | 0 | 1 |

## Template effect by separation from the host satstar row (hidden events with host flux_fit >= 1e5)

Separation in mosaic px (~ native detector px).  value = original leftover resid_peak / crater depth (MJy/sr); corrected = after subtracting the template prediction; C@ext = the correction at the extremum pixel (positive = reduces a leftover; for craters a negative C fills the crater).


F212N hidden leftovers

| host flux | sep (px) | N | resolved | halved | worse | median value | median corrected | median C@ext |
|---|---|---|---|---|---|---|---|---|
| 1e5-1e6 | 0-5 | 3 | 0 | 0 | 0 | 29682 | 29682 | +0 |
| 1e5-1e6 | 5-10 | 22 | 1 | 0 | 2 | 605 | 608 | +3 |
| 1e5-1e6 | 10-15 | 4 | 0 | 0 | 0 | 358 | 352 | +6 |
| 1e5-1e6 | 15-20 | 7 | 0 | 0 | 0 | 589 | 582 | +4 |
| 1e5-1e6 | 20-30 | 1 | 0 | 0 | 0 | 552 | 552 | -0 |
| 1e5-1e6 | 30-40 | 1 | 0 | 0 | 0 | 30151 | 30153 | -1 |
| >=1e6 | 5-10 | 1 | 0 | 0 | 0 | 36850 | 36539 | +311 |
| >=1e6 | 10-15 | 5 | 0 | 0 | 0 | 765 | 687 | +81 |
| >=1e6 | 15-20 | 2 | 0 | 0 | 0 | 949 | 955 | +65 |
| >=1e6 | 20-30 | 3 | 0 | 0 | 0 | 193 | 226 | -17 |
| >=1e6 | 30-40 | 1 | 0 | 0 | 0 | 175 | 152 | +23 |

F212N hidden craters

| host flux | sep (px) | N | resolved | halved | worse | median value | median corrected | median C@ext |
|---|---|---|---|---|---|---|---|---|
| 1e5-1e6 | 0-5 | 8 | 0 | 0 | 0 | 3314 | 3286 | -231 |
| 1e5-1e6 | 5-10 | 4 | 0 | 1 | 0 | 137 | 149 | +2 |
| 1e5-1e6 | 10-15 | 3 | 0 | 0 | 0 | 77 | 78 | +2 |
| 1e5-1e6 | 15-20 | 4 | 1 | 1 | 0 | 89 | 89 | -1 |
| 1e5-1e6 | 20-30 | 1 | 0 | 0 | 1 | 68 | 99 | +17 |
| 1e5-1e6 | 30-40 | 3 | 0 | 0 | 0 | 122 | 122 | -1 |
| >=1e6 | 10-15 | 6 | 0 | 0 | 1 | 215 | 243 | -67 |
| >=1e6 | 15-20 | 136 | 38 | 71 | 4 | 161 | 84 | -173 |
| >=1e6 | 20-30 | 4 | 1 | 4 | 0 | 277 | 111 | -230 |
| >=1e6 | 30-40 | 10 | 6 | 8 | 0 | 145 | 45 | -157 |

F480M hidden leftovers

| host flux | sep (px) | N | resolved | halved | worse | median value | median corrected | median C@ext |
|---|---|---|---|---|---|---|---|---|
| 1e5-1e6 | 0-5 | 30 | 0 | 0 | 0 | 1387 | 1386 | +0 |
| 1e5-1e6 | 5-10 | 44 | 0 | 0 | 0 | 1322 | 1337 | +0 |
| 1e5-1e6 | 10-15 | 3 | 1 | 0 | 0 | 1096 | 1096 | +15 |
| 1e5-1e6 | 15-20 | 1 | 0 | 0 | 0 | 1922 | 1922 | +0 |
| 1e5-1e6 | 30-40 | 1 | 0 | 0 | 0 | 233 | 233 | +0 |
| >=1e6 | 5-10 | 89 | 0 | 0 | 0 | 1718 | 1666 | +0 |
| >=1e6 | 10-15 | 14 | 0 | 0 | 0 | 1848 | 1848 | +0 |
| >=1e6 | 15-20 | 1 | 0 | 0 | 0 | 1411 | 1411 | +0 |

F480M hidden craters

| host flux | sep (px) | N | resolved | halved | worse | median value | median corrected | median C@ext |
|---|---|---|---|---|---|---|---|---|
| 1e5-1e6 | 0-5 | 13 | 0 | 0 | 3 | 385 | 610 | -39 |
| 1e5-1e6 | 5-10 | 1 | 0 | 0 | 0 | 147 | 147 | +0 |
| >=1e6 | 10-15 | 1 | 0 | 0 | 0 | 156 | 115 | -45 |

## Ring tiers: events that only the ring tier hides, by distance to the nearest tier row

R1-only = hidden events covered by ring tier 1 (flux >= 1e6, 25 px) and by none of the K=4 discs, ring tier 2, DQ_SAT dilation or edge band; likewise R2-only (flux >= 3e4, 8 px).  A smaller ring radius R' lets the events at distance > R' reappear.

| band | tier | R' (px) | reappearing leftovers | resolved by template | reappearing craters | resolved by template |
|---|---|---|---|---|---|---|
| F212N | R1 | 20 | 0 | 0 | 0 | 0 |
| F212N | R1 | 15 | 0 | 0 | 0 | 0 |
| F212N | R1 | 10 | 0 | 0 | 0 | 0 |
| F212N | R2 | 6 | 0 | 0 | 0 | 0 |
| F212N | R2 | 4 | 0 | 0 | 0 | 0 |
| F480M | R1 | 20 | 0 | 0 | 0 | 0 |
| F480M | R1 | 15 | 0 | 0 | 0 | 0 |
| F480M | R1 | 10 | 0 | 0 | 0 | 0 |
| F480M | R2 | 6 | 0 | 0 | 0 | 0 |
| F480M | R2 | 4 | 0 | 0 | 0 | 0 |
