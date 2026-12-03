# Seed-companion cut: the 16 events with an own-band m6 vetted row at the event and no seed row

The rule of the m7 seed build drops an own-band m6 vetted row that lies within 2.5 FWHM of a seed source more than 10 times brighter, the dominating source, unless the keep exemption applies. The exemption of the e7 opt arm needs an S/N at or above the keep S/N of the band, a separation of 1.5 FWHM or more from every dominating source, and an unsaturated dominating source. The table re-evaluates the rule on the m6 vetted rows; no seed was rebuilt. S/N is flux over flux error of the own row.

## Ranges

| quantity | value |
|---|---|
| own-row flux, F212N | 1167 to 2482 |
| own-row S/N, F212N | 45.5 to 70.4 |
| own-row flux, F480M | 1618 to 1667 |
| own-row S/N, F480M | 292.5 to 349.4 |
| separation from the dominating source, FWHM | 1.63 to 2.47 |
| own over dominating flux | 0.027 to 0.097 |
| events with a per-frame DAO row at the event | 1 |

## Reason for the cut

| band | reason | events |
|---|---|---|
| F212N | S/N below 50 | 2 |
| F212N | saturated dominating source | 11 |
| F480M | F480M keep S/N off | 3 |
| all |  | 16 |

## Tiles

| band | o105 | o118 | o130 | o138 | all |
|---|---|---|---|---|---|
| F212N | 10 | 1 | 0 | 2 | 13 |
| F480M | 0 | 2 | 1 | 0 | 3 |

## Per-event table

| event | set | value | own-row flux | own-row S/N | dominating flux | separation FWHM | own over dominating | dominating saturated | per-frame DAO frames | reason |
|---|---|---|---|---|---|---|---|---|---|---|
| o105 F212N (8644, 356) | S4 | 104.0 | 1167 | 48.3 | 4.26e4 | 2.26 | 0.027 | no | 0 | S/N below 50 |
| o105 F212N (9051, 596) | S4 | 145.2 | 1590 | 60.5 | 5.05e4 | 2.12 | 0.032 | yes | 0 | saturated dominating source |
| o105 F212N (10394, 1768) | S4 | 234.7 | 2482 | 70.4 | 6.7e4 | 2.41 | 0.037 | yes | 0 | saturated dominating source |
| o105 F212N (7050, 1891) | S4 | 137.2 | 1569 | 64.1 | 3.86e4 | 2.47 | 0.041 | yes | 0 | saturated dominating source |
| o105 F212N (6520, 2806) | S4 | 130.0 | 1444 | 54.5 | 2.64e4 | 1.86 | 0.055 | yes | 0 | saturated dominating source |
| o105 F212N (8298, 3299) | S4 | 108.8 | 1206 | 45.5 | 1.49e4 | 1.63 | 0.081 | no | 0 | S/N below 50 |
| o105 F212N (5914, 3588) | S4 | 149.8 | 1642 | 57.2 | 2.56e4 | 2.30 | 0.064 | yes | 0 | saturated dominating source |
| o105 F212N (5918, 3597) | S4 | 115.0 | 1446 | 54.1 | 2.56e4 | 2.27 | 0.057 | yes | 0 | saturated dominating source |
| o105 F212N (3311, 4136) | S4 | 117.8 | 1292 | 52.4 | 2.06e4 | 1.81 | 0.063 | yes | 4 | saturated dominating source |
| o105 F212N (2178, 4408) | S4 | 138.7 | 1596 | 58.6 | 1.65e4 | 2.38 | 0.097 | yes | 0 | saturated dominating source |
| o118 F212N (7476, 1917) | S4 | 113.9 | 1291 | 52.9 | 1.76e4 | 2.12 | 0.074 | yes | 0 | saturated dominating source |
| o118 F480M (3549, 1675) | S3 | 124.5 | 1667 | 349.4 | 2.41e4 | 2.43 | 0.069 | no | 0 | F480M keep S/N off |
| o118 F480M (2112, 1716) | S3 | 130.6 | 1618 | 293.1 | 2.64e4 | 2.43 | 0.061 | no | 0 | F480M keep S/N off |
| o130 F480M (833, 2121) | S3 | 113.0 | 1622 | 292.5 | 1.83e4 | 2.12 | 0.089 | no | 0 | F480M keep S/N off |
| o138 F212N (6236, 2831) | S4 | 182.4 | 2004 | 65.3 | 5.12e4 | 2.37 | 0.039 | yes | 0 | saturated dominating source |
| o138 F212N (5374, 4478) | S4 | 150.7 | 1509 | 53.1 | 3.83e4 | 2.26 | 0.039 | yes | 0 | saturated dominating source |
