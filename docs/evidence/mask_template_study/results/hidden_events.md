
## F212N

Mask area hidden (emulated union K=4, % of the finite pixels of the unmasked render), true masked area, and the emulation residual:

| tile | finite px | masked (true) % | unexplained px (true not emulated) | K discs only % | ring tier 1 % | ring tier 2 % | DQ_SAT dil. % | edge band % |
|---|---|---|---|---|---|---|---|---|
| o105 | 51825276 | 13.78 | 0 | 13.07 | 0.89 | 2.25 | 0.61 | 0.49 |
| o118 | 51826855 | 5.46 | 0 | 4.69 | 0.36 | 0.78 | 0.43 | 0.49 |
| o130 | 51826691 | 4.54 | 1470 | 3.76 | 0.26 | 0.66 | 0.42 | 0.49 |
| o138 | 51827559 | 7.81 | 0 | 7.06 | 0.70 | 1.40 | 0.52 | 0.49 |

Marginal area of each component at K=4 (% of the finite pixels masked by that component and by no other component; a pixel that two or more components mask appears in no column, so the columns do not add up to the union):

| tile | K=4 discs | ring tier 1 | ring tier 2 | edge band | DQ_SAT dilation | union |
|---|---|---|---|---|---|---|
| o105 | 9.96 | 0.021 | 0.000 | 0.45 | 0.24 | 13.78 |
| o118 | 3.57 | 0.009 | 0.000 | 0.48 | 0.28 | 5.46 |
| o130 | 2.83 | 0.007 | 0.000 | 0.48 | 0.29 | 4.54 |
| o138 | 4.99 | 0.023 | 0.000 | 0.47 | 0.25 | 7.81 |

Sweep of KFAC with every other component kept (area of the union, % of the finite pixels, per tile; K=0 = no K discs) and the number of hidden events (of the ones hidden at K=4) that stay hidden:

| K | area o105 / o118 / o130 / o138 | leftovers >=100 still hidden (of 130) | craters >=50 still hidden (of 307) |
|---|---|---|---|
| 0 | 3.82 / 1.89 / 1.71 / 2.81 | 88 | 256 |
| 1 | 4.41 / 2.07 / 1.86 / 2.99 | 94 | 256 |
| 2 | 5.69 / 2.51 / 2.19 / 3.49 | 109 | 272 |
| 3 | 9.12 / 3.74 / 3.17 / 5.25 | 120 | 286 |
| 4 | 13.78 / 5.46 / 4.54 / 7.81 | 127 | 307 |

### F212N leftovers of the unmasked render e7nm (>= 100 MJy/sr): 201 total, 130 hidden by the e7fin mask, 71 still listed (visible)

Hidden events by smallest KFAC that covers the event peak, and by flux_fit of the host. Here k_needed is the separation minus a margin of 2 px, divided by r_sat in mosaic px, and minimised over all consolidated satstar rows, and the host is the row that gives the minimum:

| host flux_fit \ k_needed | <=1 | 1-2 | 2-3 | 3-4 | >4 / none | all |
|---|---|---|---|---|---|---|
| <3e4 | 8 | 10 | 3 | 0 | 17 | 38 |
| 3e4-1e5 | 11 | 13 | 3 | 1 | 3 | 31 |
| 1e5-3e5 | 1 | 12 | 2 | 2 | 3 | 20 |
| 3e5-1e6 | 8 | 6 | 4 | 2 | 3 | 23 |
| 1e6-3e6 | 0 | 1 | 0 | 0 | 0 | 1 |
| >=3e6 | 4 | 5 | 3 | 3 | 2 | 17 |
| all | 32 | 47 | 15 | 8 | 28 | 130 |

Components that cover the event peak pixel (K = KFAC 4 disc of any consolidated row, R1 = ring tier 1 flux>=1e6 / 25 px, R2 = tier 2 flux>=3e4 / 8 px, D = DQ_SAT dilation 4 px, E = edge band 8 px):

| covering components | hidden events |
|---|---|
| K | 39 |
| K+R2 | 28 |
| E | 23 |
| K+R2+E | 11 |
| K+E | 6 |
| K+R1 | 5 |
| K+R1+D | 4 |
| K+R2+D | 4 |
| none (rejected footprint / unexplained) | 3 |
| K+D | 2 |
| D | 2 |
| K+R2+D+E | 2 |
| K+R1+E | 1 |

Events covered by a single component only (the ones that component alone hides), with the distance that decides it:

| component | events | distribution of the deciding quantity |
|---|---|---|
| K (k_needed) | 39 | k<=1: 6; 1-2: 15; 2-3: 11; 3-4: 7 |
| R1 (dist to nearest flux>=1e6 row, mosaic px) | 0 | <=8: 0; 8-12: 0; 12-16: 0; 16-20: 0; 20-25: 0 |
| R2 (dist to nearest flux>=3e4 row) | 0 | <=2: 0; 2-4: 0; 4-6: 0; 6-8: 0 |
| D (dist to nearest DQ_SAT px) | 2 | 0: 2; 0-1: 0; 1-2: 0; 2-3: 0; 3-4: 0 |
| E (dist to the footprint edge) | 23 | <=2: 17; 2-4: 3; 4-6: 3; 6-8: 0 |

Hidden events with a K<=4 host: 102 of 130; median host flux_fit 1.45e+05; median r_sat 3.6 native px; median separation 7.0 mosaic px = 1.92 r_sat; median covering frames 2; median n_frames_fit of host 2.

Class of the hidden leftovers (classes as defined in the README of this folder): SATSTAR_NEAR: 106, NOT_IN_M7_CATALOG: 16, VETTED_BUT_UNSUBTRACTED: 5, VETTED_OUT: 3

### F212N craters of the unmasked render e7nm (>= 50 MJy/sr): 322 total, 307 hidden by the e7fin mask, 15 still listed (visible)

Hidden events by smallest KFAC that covers the event peak, and by flux_fit of the host. Here k_needed is the separation minus a margin of 2 px, divided by r_sat in mosaic px, and minimised over all consolidated satstar rows, and the host is the row that gives the minimum:

| host flux_fit \ k_needed | <=1 | 1-2 | 2-3 | 3-4 | >4 / none | all |
|---|---|---|---|---|---|---|
| <3e4 | 27 | 1 | 0 | 0 | 13 | 41 |
| 3e4-1e5 | 14 | 1 | 2 | 0 | 21 | 38 |
| 1e5-3e5 | 6 | 1 | 0 | 0 | 7 | 14 |
| 3e5-1e6 | 3 | 4 | 2 | 2 | 7 | 18 |
| 1e6-3e6 | 0 | 19 | 24 | 1 | 7 | 51 |
| >=3e6 | 13 | 99 | 12 | 19 | 2 | 145 |
| all | 63 | 125 | 40 | 22 | 57 | 307 |

Components that cover the event peak pixel (K = KFAC 4 disc of any consolidated row, R1 = ring tier 1 flux>=1e6 / 25 px, R2 = tier 2 flux>=3e4 / 8 px, D = DQ_SAT dilation 4 px, E = edge band 8 px):

| covering components | hidden events |
|---|---|
| K+R1 | 143 |
| D | 57 |
| K | 52 |
| K+D | 27 |
| K+R2 | 10 |
| K+R2+D | 8 |
| K+R2+E | 4 |
| K+R2+D+E | 3 |
| K+R1+D | 2 |
| K+R1+E | 1 |

Events covered by a single component only (the ones that component alone hides), with the distance that decides it:

| component | events | distribution of the deciding quantity |
|---|---|---|
| K (k_needed) | 52 | k<=1: 1; 1-2: 16; 2-3: 14; 3-4: 21 |
| R1 (dist to nearest flux>=1e6 row, mosaic px) | 0 | <=8: 0; 8-12: 0; 12-16: 0; 16-20: 0; 20-25: 0 |
| R2 (dist to nearest flux>=3e4 row) | 0 | <=2: 0; 2-4: 0; 4-6: 0; 6-8: 0 |
| D (dist to nearest DQ_SAT px) | 57 | 0: 57; 0-1: 0; 1-2: 0; 2-3: 0; 3-4: 0 |
| E (dist to the footprint edge) | 0 | <=2: 0; 2-4: 0; 4-6: 0; 6-8: 0 |

Hidden events with a K<=4 host: 250 of 307; median host flux_fit 3.56e+06; median r_sat 9.7 native px; median separation 15.9 mosaic px = 1.61 r_sat; median covering frames 4; median n_frames_fit of host 4.

## F480M

Mask area hidden (emulated union K=4, % of the finite pixels of the unmasked render), true masked area, and the emulation residual:

| tile | finite px | masked (true) % | unexplained px (true not emulated) | K discs only % | ring tier 1 % | ring tier 2 % | DQ_SAT dil. % | edge band % |
|---|---|---|---|---|---|---|---|---|
| o105 | 12464790 | 23.33 | 1208 | 21.17 | 0.79 | 1.84 | 5.30 | 1.01 |
| o118 | 12470717 | 11.43 | 5 | 9.37 | 0.16 | 0.83 | 2.75 | 1.01 |
| o130 | 12472741 | 8.36 | 365 | 6.36 | 0.11 | 0.64 | 2.23 | 1.01 |
| o138 | 12472006 | 10.19 | 2454 | 8.18 | 0.15 | 0.74 | 2.46 | 1.01 |

Marginal area of each component at K=4 (% of the finite pixels masked by that component and by no other component; a pixel that two or more components mask appears in no column, so the columns do not add up to the union):

| tile | K=4 discs | ring tier 1 | ring tier 2 | edge band | DQ_SAT dilation | union |
|---|---|---|---|---|---|---|
| o105 | 16.62 | 0.000 | 0.000 | 0.88 | 1.26 | 23.32 |
| o118 | 7.61 | 0.000 | 0.000 | 0.93 | 1.11 | 11.43 |
| o130 | 5.07 | 0.000 | 0.000 | 0.95 | 1.04 | 8.36 |
| o138 | 6.62 | 0.000 | 0.000 | 0.97 | 1.01 | 10.17 |

Sweep of KFAC with every other component kept (area of the union, % of the finite pixels, per tile; K=0 = no K discs) and the number of hidden events (of the ones hidden at K=4) that stay hidden:

| K | area o105 / o118 / o130 / o138 | leftovers >=100 still hidden (of 248) | craters >=50 still hidden (of 26) |
|---|---|---|---|
| 0 | 6.70 / 3.81 / 3.29 / 3.55 | 245 | 25 |
| 1 | 6.70 / 3.81 / 3.29 / 3.55 | 245 | 25 |
| 2 | 9.30 / 5.02 / 4.04 / 4.56 | 248 | 25 |
| 3 | 15.57 / 7.81 / 5.89 / 6.97 | 248 | 26 |
| 4 | 23.32 / 11.43 / 8.36 / 10.17 | 248 | 26 |

### F480M leftovers of the unmasked render e7nm (>= 100 MJy/sr): 265 total, 248 hidden by the e7fin mask, 17 still listed (visible)

Hidden events by smallest KFAC that covers the event peak, and by flux_fit of the host. Here k_needed is the separation minus a margin of 2 px, divided by r_sat in mosaic px, and minimised over all consolidated satstar rows, and the host is the row that gives the minimum:

| host flux_fit \ k_needed | <=1 | 1-2 | 2-3 | 3-4 | >4 / none | all |
|---|---|---|---|---|---|---|
| <3e4 | 15 | 1 | 0 | 1 | 4 | 21 |
| 3e4-1e5 | 22 | 6 | 0 | 0 | 6 | 34 |
| 1e5-3e5 | 34 | 0 | 2 | 0 | 3 | 39 |
| 3e5-1e6 | 41 | 1 | 0 | 1 | 5 | 48 |
| 1e6-3e6 | 62 | 1 | 1 | 0 | 1 | 65 |
| >=3e6 | 41 | 0 | 0 | 0 | 0 | 41 |
| all | 215 | 9 | 3 | 2 | 19 | 248 |

Components that cover the event peak pixel (K = KFAC 4 disc of any consolidated row, R1 = ring tier 1 flux>=1e6 / 25 px, R2 = tier 2 flux>=3e4 / 8 px, D = DQ_SAT dilation 4 px, E = edge band 8 px):

| covering components | hidden events |
|---|---|
| K+R2+D | 84 |
| K+R1+R2+D | 68 |
| K+R1+D | 36 |
| K+D | 30 |
| E | 11 |
| K+R2+D+E | 6 |
| D | 5 |
| K | 3 |
| D+E | 3 |
| K+E | 1 |
| K+R2+E | 1 |

Events covered by a single component only (the ones that component alone hides), with the distance that decides it:

| component | events | distribution of the deciding quantity |
|---|---|---|
| K (k_needed) | 3 | k<=1: 0; 1-2: 3; 2-3: 0; 3-4: 0 |
| R1 (dist to nearest flux>=1e6 row, mosaic px) | 0 | <=8: 0; 8-12: 0; 12-16: 0; 16-20: 0; 20-25: 0 |
| R2 (dist to nearest flux>=3e4 row) | 0 | <=2: 0; 2-4: 0; 4-6: 0; 6-8: 0 |
| D (dist to nearest DQ_SAT px) | 5 | 0: 0; 0-1: 1; 1-2: 0; 2-3: 1; 3-4: 3 |
| E (dist to the footprint edge) | 11 | <=2: 9; 2-4: 1; 4-6: 1; 6-8: 0 |

Hidden events with a K<=4 host: 229 of 248; median host flux_fit 9.32e+05; median r_sat 11.8 native px; median separation 6.3 mosaic px = 0.52 r_sat; median covering frames 2; median n_frames_fit of host 2.

Class of the hidden leftovers (classes as defined in the README of this folder): SATSTAR_NEAR: 225, NOT_IN_M7_CATALOG: 16, VETTED_BUT_UNSUBTRACTED: 6, VETTED_OUT: 1

### F480M craters of the unmasked render e7nm (>= 50 MJy/sr): 26 total, 26 hidden by the e7fin mask, 0 still listed (visible)

Hidden events by smallest KFAC that covers the event peak, and by flux_fit of the host. Here k_needed is the separation minus a margin of 2 px, divided by r_sat in mosaic px, and minimised over all consolidated satstar rows, and the host is the row that gives the minimum:

| host flux_fit \ k_needed | <=1 | 1-2 | 2-3 | 3-4 | >4 / none | all |
|---|---|---|---|---|---|---|
| <3e4 | 2 | 0 | 0 | 0 | 0 | 2 |
| 3e4-1e5 | 6 | 0 | 0 | 0 | 1 | 7 |
| 1e5-3e5 | 7 | 0 | 0 | 0 | 0 | 7 |
| 3e5-1e6 | 7 | 0 | 0 | 0 | 0 | 7 |
| 1e6-3e6 | 1 | 0 | 0 | 0 | 1 | 2 |
| >=3e6 | 0 | 0 | 1 | 0 | 0 | 1 |
| all | 23 | 0 | 1 | 0 | 2 | 26 |

Components that cover the event peak pixel (K = KFAC 4 disc of any consolidated row, R1 = ring tier 1 flux>=1e6 / 25 px, R2 = tier 2 flux>=3e4 / 8 px, D = DQ_SAT dilation 4 px, E = edge band 8 px):

| covering components | hidden events |
|---|---|
| K+R2+D | 17 |
| K+D | 2 |
| K+R1+R2+D | 2 |
| K | 1 |
| K+R1+D | 1 |
| E | 1 |
| K+R2+D+E | 1 |
| D+E | 1 |

Events covered by a single component only (the ones that component alone hides), with the distance that decides it:

| component | events | distribution of the deciding quantity |
|---|---|---|
| K (k_needed) | 1 | k<=1: 0; 1-2: 0; 2-3: 1; 3-4: 0 |
| R1 (dist to nearest flux>=1e6 row, mosaic px) | 0 | <=8: 0; 8-12: 0; 12-16: 0; 16-20: 0; 20-25: 0 |
| R2 (dist to nearest flux>=3e4 row) | 0 | <=2: 0; 2-4: 0; 4-6: 0; 6-8: 0 |
| D (dist to nearest DQ_SAT px) | 0 | 0: 0; 0-1: 0; 1-2: 0; 2-3: 0; 3-4: 0 |
| E (dist to the footprint edge) | 1 | <=2: 0; 2-4: 1; 4-6: 0; 6-8: 0 |

Hidden events with a K<=4 host: 24 of 26; median host flux_fit 1.93e+05; median r_sat 6.8 native px; median separation 4.2 mosaic px = 0.57 r_sat; median covering frames 2; median n_frames_fit of host 2.
