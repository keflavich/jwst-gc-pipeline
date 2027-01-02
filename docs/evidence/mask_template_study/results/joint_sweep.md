# Joint (K', R1') sweep of the hidden events (event replay)

Reappearing = hidden in e7fin, smallest hiding K above K', uncovered by R2, by the DQ_SAT dilation and by the edge band, and farther than R1' from every flux >= 1e6 row.  Resolved = template-corrected value below the scan threshold (leftover < 100, crater < 50 MJy/sr).  K' = 4, R1' = 25 is the e7 recipe (0 reappear by construction).  Lowering R1 can only add reappearing events, so each K' row at R1' = 25 is a lower bound for the same K' with a smaller ring.


## F212N

Hidden events: 437 (130 leftovers, 307 craters); covered by at least one emulated mask component (events hidden only by the rejected-satstar footprints stay hidden at every K' and are left out): 434.

Area of ring tier 1 (flux >= 1e6, 25 px): 0.26-0.89 % of the finite pixels per tile; its marginal area beyond all other components at K = 4: 0.007-0.023 %.

| K' | R1' (px) | area saved by K' alone (% of tile) | reappearing leftovers | resolved | reappearing craters | resolved |
|---|---|---|---|---|---|---|
| 3 | 25 | 1.4-4.7 | 7 | 0 | 21 | 1 |
| 3 | 20 | n/a | 7 | 0 | 21 | 1 |
| 3 | 15 | n/a | 7 | 0 | 22 | 2 |
| 3 | 10 | n/a | 7 | 0 | 22 | 2 |
| 3 | 0 | n/a | 7 | 0 | 22 | 2 |
| 2 | 25 | 2.3-8.1 | 18 | 0 | 35 | 3 |
| 2 | 20 | n/a | 18 | 0 | 36 | 3 |
| 2 | 15 | n/a | 18 | 0 | 61 | 18 |
| 2 | 10 | n/a | 18 | 0 | 61 | 18 |
| 2 | 0 | n/a | 18 | 0 | 61 | 18 |
| 1 | 25 | 2.7-9.4 | 33 | 1 | 51 | 7 |
| 1 | 20 | n/a | 34 | 1 | 54 | 8 |
| 1 | 15 | n/a | 35 | 1 | 176 | 42 |
| 1 | 10 | n/a | 37 | 1 | 181 | 42 |
| 1 | 0 | n/a | 37 | 1 | 181 | 42 |

F212N: events reappearing at K' = 3 (R1' = 25), by host flux and separation / host saturation radius (N, resolved)

| kind | host flux | sep/r_sat <= 2 | 2-3 | 3-4 | 4-6 | > 6 | no sep |
|---|---|---|---|---|---|---|---|
| leftover | <1e5 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| leftover | 1e5-1e6 | 0 (0) | 0 (0) | 4 (0) | 0 (0) | 0 (0) | 0 (0) |
| leftover | >=1e6 | 0 (0) | 0 (0) | 3 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | <1e5 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | 1e5-1e6 | 0 (0) | 0 (0) | 2 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | >=1e6 | 0 (0) | 0 (0) | 19 (1) | 0 (0) | 0 (0) | 0 (0) |

F212N: events reappearing at K' = 2 (R1' = 25), by host flux and separation / host saturation radius (N, resolved)

| kind | host flux | sep/r_sat <= 2 | 2-3 | 3-4 | 4-6 | > 6 | no sep |
|---|---|---|---|---|---|---|---|
| leftover | <1e5 | 0 (0) | 3 (0) | 2 (0) | 0 (0) | 0 (0) | 0 (0) |
| leftover | 1e5-1e6 | 0 (0) | 2 (0) | 5 (0) | 0 (0) | 0 (0) | 0 (0) |
| leftover | >=1e6 | 0 (0) | 2 (0) | 4 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | <1e5 | 0 (0) | 0 (0) | 1 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | 1e5-1e6 | 0 (0) | 2 (1) | 2 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | >=1e6 | 0 (0) | 10 (1) | 20 (1) | 0 (0) | 0 (0) | 0 (0) |

## F480M

Hidden events: 274 (248 leftovers, 26 craters); covered by at least one emulated mask component (events hidden only by the rejected-satstar footprints stay hidden at every K' and are left out): 274.

Area of ring tier 1 (flux >= 1e6, 25 px): 0.11-0.79 % of the finite pixels per tile; its marginal area beyond all other components at K = 4: 0.000 % on every tile (rounded to three decimals).

| K' | R1' (px) | area saved by K' alone (% of tile) | reappearing leftovers | resolved | reappearing craters | resolved |
|---|---|---|---|---|---|---|
| 3 | 25 | 2.5-7.7 | 0 | 0 | 0 | 0 |
| 3 | 20 | n/a | 0 | 0 | 0 | 0 |
| 3 | 15 | n/a | 0 | 0 | 0 | 0 |
| 3 | 10 | n/a | 0 | 0 | 0 | 0 |
| 3 | 0 | n/a | 0 | 0 | 0 | 0 |
| 2 | 25 | 4.3-14.0 | 0 | 0 | 1 | 0 |
| 2 | 20 | n/a | 0 | 0 | 1 | 0 |
| 2 | 15 | n/a | 0 | 0 | 1 | 0 |
| 2 | 10 | n/a | 0 | 0 | 1 | 0 |
| 2 | 0 | n/a | 0 | 0 | 1 | 0 |
| 1 | 25 | 5.1-16.6 | 3 | 0 | 1 | 0 |
| 1 | 20 | n/a | 3 | 0 | 1 | 0 |
| 1 | 15 | n/a | 3 | 0 | 1 | 0 |
| 1 | 10 | n/a | 3 | 0 | 1 | 0 |
| 1 | 0 | n/a | 3 | 0 | 1 | 0 |

F480M: events reappearing at K' = 3 (R1' = 25), by host flux and separation / host saturation radius (N, resolved)

| kind | host flux | sep/r_sat <= 2 | 2-3 | 3-4 | 4-6 | > 6 | no sep |
|---|---|---|---|---|---|---|---|
| leftover | <1e5 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| leftover | 1e5-1e6 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| leftover | >=1e6 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | <1e5 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | 1e5-1e6 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | >=1e6 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |

F480M: events reappearing at K' = 2 (R1' = 25), by host flux and separation / host saturation radius (N, resolved)

| kind | host flux | sep/r_sat <= 2 | 2-3 | 3-4 | 4-6 | > 6 | no sep |
|---|---|---|---|---|---|---|---|
| leftover | <1e5 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| leftover | 1e5-1e6 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| leftover | >=1e6 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | <1e5 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | 1e5-1e6 | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| crater | >=1e6 | 0 (0) | 1 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
