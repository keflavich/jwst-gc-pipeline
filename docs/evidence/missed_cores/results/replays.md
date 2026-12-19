# One-frame replays of the satstar fit, F212N

Each replay runs the per-frame m7 fit of one frame with the code, environment, options and seed of the e7 opt arm. Replay A keeps the satstar option scope of the e7 opt arm, SATSTAR_OPTIN_FILTERS=F480M. Replay B sets SATSTAR_OPTIN_FILTERS=F212N,F480M. Rows near the star lie within 6 detector px of its centroid. The comparison matches accepted rows of the e7 run to rows of the replay within 1 detector px; a flux differs when it changes by more than 2 %.

## Table sizes

| star | frame | variant | accepted rows | rejected rows | severity-dropped rows |
|---|---|---|---|---|---|
| o118 F212N (645, 3733) | nrca2 exposure 4 | e7 run | 353 | 42 | 6 |
| o118 F212N (645, 3733) | nrca2 exposure 4 | replay A | 353 | 42 | 6 |
| o118 F212N (645, 3733) | nrca2 exposure 4 | replay B | 354 | 41 | 6 |
| o130 F212N (501, 2193) | nrca1 exposure 5 | e7 run | 275 | 85 | 10 |
| o130 F212N (501, 2193) | nrca1 exposure 5 | replay A | 275 | 85 | 10 |
| o130 F212N (501, 2193) | nrca1 exposure 5 | replay B | 281 | 79 | 10 |

## Rows near the star

| star | variant | table | reject reason | flux | qfit | sidelobe-maskable |
|---|---|---|---|---|---|---|
| o118 F212N (645, 3733) | e7 run | rejected | fit_quality_gate | 2.1e4 | 17.9 | no |
| o118 F212N (645, 3733) | replay A | rejected | fit_quality_gate | 2.1e4 | 17.9 | no |
| o118 F212N (645, 3733) | replay B | rejected | fit_quality_gate | 2.1e4 | 18.2 | no |
| o130 F212N (501, 2193) | e7 run | rejected | fit_quality_gate | 8.15e5 | 0.659 | yes |
| o130 F212N (501, 2193) | replay A | rejected | fit_quality_gate | 8.15e5 | 0.659 | yes |
| o130 F212N (501, 2193) | replay B | accepted | - | 4.81e5 | 0.0896 | - |

## Accepted rows against the e7 run

| star | variant | same flux | flux differs | flux change % | rows absent from the replay | rows new in the replay |
|---|---|---|---|---|---|---|
| o118 F212N (645, 3733) | replay A | 353 | 0 | - | 0 | 0 |
| o118 F212N (645, 3733) | replay B | 343 | 9 | 2.2 to 4.0 | 1 | 2 |
| o130 F212N (501, 2193) | replay A | 275 | 0 | - | 0 | 0 |
| o130 F212N (501, 2193) | replay B | 267 | 8 | 2.0 to 7.7 | 0 | 6 |
