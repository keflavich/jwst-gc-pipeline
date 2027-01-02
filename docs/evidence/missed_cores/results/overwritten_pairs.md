# Rows overwritten in the second pass of `replace_saturated`, F212N

A pair is a satstar row of the opt-arm m7 raw catalogue with replaced_saturated set whose recorded prior per-frame DAO position lies more than 0.04 arcsec from the row. Ratio is the prior DAO flux over the satstar flux. Residual is the largest e7nm residual within 1 mosaic px of the prior position, in MJy/sr. The hidden-event columns count the hidden F212N events, 437 in all, within 3 mosaic px of the prior position of a pair of the bin.

## Pairs by ratio

| ratio | pairs | residual 100 or more | residual 50 to 100 | residual below 50 | hidden leftovers within 3 px | hidden craters within 3 px |
|---|---|---|---|---|---|---|
| 0 to 0.05 | 336 | 69 | 112 | 155 | 1 | 0 |
| 0.05 to 0.2 | 192 | 147 | 17 | 28 | 11 | 3 |
| 0.2 to 0.8 | 8 | 5 | 1 | 2 | 0 | 0 |
| 0.8 to 1.2 | 17 | 17 | 0 | 0 | 1 | 3 |
| all | 553 | 238 | 130 | 185 | 12 | 6 |

## COMPANION_OVERWRITTEN events

| quantity | value |
|---|---|
| events | 10 |
| ratio | 0.073 to 0.820 |
| events with a ratio below 0.2 | 9 |
| ratio of those events | 0.073 to 0.185 |
| events with a ratio of 0.8 or more | 1 |
| match separation, arcsec | 0.0889 to 0.1062 |
| host satstar flux | 1.97e4 to 6.44e4 |
| events with a seed row at the event | 9 |
| events with a per-frame DAO row in every covering frame | 10 |
| events with a ratio below 0.2 on o105 | 5 |
| events with a ratio below 0.2 on o118 | 2 |
| events with a ratio below 0.2 on o130 | 1 |
| events with a ratio below 0.2 on o138 | 1 |

## Events with a pair

Match separation in arcsec; prior flux is the flux_fit of the overwritten per-frame DAO row.

| event | set | class | ratio | match separation | prior flux | host flux | seed row at the event | per-frame DAO frames | value |
|---|---|---|---|---|---|---|---|---|---|
| o105 F212N (3036, 1374) | S4 | COMPANION_OVERWRITTEN | 0.159 | 0.1062 | 9460 | 5.96e4 | True | 6 of 6 | 775.2 |
| o105 F212N (9916, 1649) | S4 | COMPANION_OVERWRITTEN | 0.073 | 0.1061 | 4423 | 6.07e4 | True | 4 of 4 | 402.7 |
| o105 F212N (3457, 2275) | S4 | COMPANION_OVERWRITTEN | 0.158 | 0.1050 | 3907 | 2.48e4 | False | 6 of 6 | 301.5 |
| o105 F212N (5008, 2692) | S4 | COMPANION_OVERWRITTEN | 0.150 | 0.1062 | 5557 | 3.71e4 | True | 2 of 2 | 473.2 |
| o105 F212N (7712, 3098) | S4 | COMPANION_OVERWRITTEN | 0.111 | 0.0947 | 4204 | 3.79e4 | True | 4 of 4 | 353.4 |
| o118 F212N (6180, 2545) | S4 | COMPANION_OVERWRITTEN | 0.185 | 0.0996 | 3635 | 1.97e4 | True | 1 of 1 | 285.5 |
| o118 F212N (1397, 3986) | S4 | COMPANION_OVERWRITTEN | 0.144 | 0.0943 | 5217 | 3.61e4 | True | 4 of 4 | 430.4 |
| o130 F212N (4839, 1661) | S4 | COMPANION_OVERWRITTEN | 0.111 | 0.0951 | 7173 | 6.44e4 | True | 4 of 4 | 585.2 |
| o130 F212N (5817, 3135) | S4 | ROW_LOST_AFTER_PERFRAME_DAO | 0.013 | 0.0638 | 104 | 8099 | True | 1 of 2 | 147.0 |
| o138 F212N (5403, 2435) | S4 | COMPANION_OVERWRITTEN | 0.185 | 0.1024 | 4817 | 2.61e4 | True | 2 of 2 | 434.5 |
| o138 F212N (8633, 2587) | S4 | COMPANION_OVERWRITTEN | 0.820 | 0.0889 | 2.66e4 | 3.25e4 | True | 3 of 3 | 2209.1 |
