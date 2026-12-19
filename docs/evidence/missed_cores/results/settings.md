# Settings of the e7 opt arm that this study refers to

Environment values are identical on the four tiles. "unset" means that the code default applies; the default of SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MAX is 0.8 in the guard code of PR #1360. The two options are command-line values of the opt arm. The severity floors are the sat_severity_floor values of the severity-dropped rows of the covering frames.

## Values

| setting | value |
|---|---|
| NEGATIVE_PIXEL_MASK_NSIGMA | 50 |
| SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN | 0.2 |
| SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MAX | unset |
| SATSTAR_OPTIN_FILTERS | F480M |
| MERGEDCAT_FOOTPRINT_MASK_KFAC | 4 |
| MERGEDCAT_FOOTPRINT_MASK_DQSAT_PX | 4 |
| MERGEDCAT_FOOTPRINT_MASK_EDGE_PX | 8 |
| --manual-m7-seed-own-band-companion-keep-snr | F212N=50,F480M=0 |
| --manual-m7-seed-own-band-companion-keep-fwhm | 1.5 |
| satstar severity floor, F212N | 4000 |
| satstar severity floor, F480M | 5000 |
