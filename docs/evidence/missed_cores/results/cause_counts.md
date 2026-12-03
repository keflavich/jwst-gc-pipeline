# Event sets and cause classes

A hidden event is listed by the unmasked render e7nm and absent from the masked render e7fin within 0.094 arcsec. The list of hidden events is `results/hidden_events.csv` of the mask-template study, PR #1397.

## Hidden events of the e7 run

| band | leftovers | craters | events |
|---|---|---|---|
| F212N | 130 | 307 | 437 |
| F480M | 248 | 26 | 274 |
| all | 378 | 333 | 711 |

## Event sets

| set | band | definition | events | o105 | o118 | o130 | o138 |
|---|---|---|---|---|---|---|---|
| S1 | F212N | hidden F212N craters with k_needed above 4 | 57 | 9 | 18 | 22 | 8 |
| S2 | F212N | hidden F212N leftovers of the class NOT_IN_M7_CATALOG | 16 | 8 | 3 | 2 | 3 |
| S3 | F480M | hidden F480M leftovers of the class NOT_IN_M7_CATALOG | 16 | 5 | 7 | 3 | 1 |
| S4 | F212N | hidden F212N leftovers with host flux_fit below 1e5 and a class other than NOT_IN_M7_CATALOG | 60 | 38 | 4 | 7 | 11 |
| all |  |  | 149 | 60 | 32 | 34 | 23 |

## Cause class by set

| cause class | S1 F212N | S2 F212N | S3 F480M | S4 F212N | all |
|---|---|---|---|---|---|
| COMPANION_OVERWRITTEN |  |  |  | 10 | 10 |
| EDGE_M7_ROW_PRESENT |  |  |  | 1 | 1 |
| EDGE_NO_M7_ROW |  | 11 | 8 | 13 | 32 |
| EDGE_ROW_LOST_AT_VETTING |  |  |  | 2 | 2 |
| HOST_CORE_RESIDUAL |  |  | 1 | 3 | 4 |
| NEIGHBOUR_OF_REJECTED_SATSTAR |  | 1 |  | 1 | 2 |
| NO_ROW_NEAR_HOST |  | 2 |  | 14 | 16 |
| ROW_LOST_AFTER_PERFRAME_DAO |  |  |  | 2 | 2 |
| ROW_LOST_AT_VETTING |  |  |  | 1 | 1 |
| SATSTAR_REJECTED_fit_quality |  | 2 |  |  | 2 |
| SATSTAR_REJECTED_implied_peak |  |  | 2 |  | 2 |
| SATSTAR_SEVERITY_DROPPED |  |  | 2 |  | 2 |
| SEED_COMPANION_CUT |  |  | 3 | 13 | 16 |
| SNOWBALL_NEG_SAT | 57 |  |  |  | 57 |
| total | 57 | 16 | 16 | 60 | 149 |
| of which unexplained | 0 | 2 | 1 | 19 | 22 |

## F212N leftovers with host flux_fit below 1e5

These are the 60 events of S4 and 9 events of S2.

| cause class | events |
|---|---|
| EDGE_NO_M7_ROW | 20 |
| NO_ROW_NEAR_HOST | 14 |
| SEED_COMPANION_CUT | 13 |
| COMPANION_OVERWRITTEN | 10 |
| HOST_CORE_RESIDUAL | 3 |
| EDGE_ROW_LOST_AT_VETTING | 2 |
| NEIGHBOUR_OF_REJECTED_SATSTAR | 2 |
| ROW_LOST_AFTER_PERFRAME_DAO | 2 |
| EDGE_M7_ROW_PRESENT | 1 |
| ROW_LOST_AT_VETTING | 1 |
| SATSTAR_REJECTED_fit_quality | 1 |
| total | 69 |

## Event value by set

Value in MJy/sr: residual peak of a leftover, depth of a crater, in e7nm.

| set | band | events | min | median | max |
|---|---|---|---|---|---|
| S1 | F212N | 57 | 51.2 | 103 | 489 |
| S2 | F212N | 16 | 102 | 236 | 4.31e4 |
| S3 | F480M | 16 | 103 | 219 | 1922 |
| S4 | F212N | 60 | 100 | 187 | 2690 |

## Events close to each other

Events close to each other may share one source.

| quantity | count |
|---|---|
| pairs of events within 13 mosaic px in the same tile and band | 30 |
| of which both events are in S1 | 7 |
| events in at least one such pair | 38 |
