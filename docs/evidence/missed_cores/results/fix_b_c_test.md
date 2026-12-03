# Fix B and fix C test on o105

Fix C is the opt-in switch M7_SEED_KEEP_SATURATED_HOST of draft PR #1407, which is stacked on PR #1377 and is off by default. With the switch on, the far-companion keep of the m7 seed build drops its unsaturated-host condition and keeps the S/N floor and the keep radius. Fix B sets SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN to 0.05, against 0.2 in the e7 run; it is not band-scoped. Both were tested on o105 after the study, with the code of the e7 run and the change of PR #1407 merged in by hand, and the environment of the opt arm. A finalize-only re-run with the switch off, Bctl, reproduces e7 on o105: all 32 rewritten catalogues are identical, and the residual and model images are identical up to the DATE keyword of HDU 8. Tags ending in fin are the masked renders, tags ending in nm the renders with the footprint mask variables unset. Leftovers, craters and the matching radius of 3 px follow the definitions of the README; values are in MJy/sr.

## Arms

| arm | what differs from the opt arm of the e7 run | stages run |
|---|---|---|
| e7 | nothing; the e7 products, read only | - |
| Bctl | nothing | finalize on a copy of the e7 tree |
| B | SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN = 0.05, MAX unset = 0.8 | finalize on a copy of the e7 tree |
| C | M7_SEED_KEEP_SATURATED_HOST = 1, companion keep S/N F212N 45 and F480M 0 | per-frame fan-out of all 8 elements and finalize |
| CB | the C settings and MIN 0.05 | finalize on a copy of the C tree |

## Summary

| quantity | value |
|---|---|
| C targets cleared in Cnm, of 10 | 10 |
| B targets cleared in Bnm, of 5 | 5 |
| other events of the 60 that B clears | 1 |
| other events of the 60 that C clears | 0 |
| events of the 60 that CB clears | 16 |
| C target leftover peak in e7nm, smallest, MJy/sr | 104 |
| C target leftover peak in e7nm, largest, MJy/sr | 235 |
| new craters of B in the unmasked renders | 3 |

## Counts, F212N

| tag | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | leftovers ≥ 1000 | craters ≥ 50 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|
| e7fin | 471 | 49 | 6 | 0 | 0 | 10 | 0 | 0 |
| Bctlfin | 471 | 49 | 6 | 0 | 0 | 10 | 0 | 0 |
| Bfin | 471 | 49 | 6 | 0 | 0 | 10 | 0 | 0 |
| Cfin | 456 | 44 | 6 | 0 | 0 | 10 | 0 | 0 |
| CBfin | 456 | 44 | 6 | 0 | 0 | 10 | 0 | 0 |
| e7nm | 604 | 114 | 35 | 12 | 7 | 102 | 44 | 18 |
| Bctlnm | 604 | 114 | 35 | 12 | 7 | 102 | 44 | 18 |
| Bnm | 597 | 108 | 29 | 11 | 7 | 104 | 45 | 18 |
| Cnm | 578 | 99 | 34 | 12 | 7 | 101 | 44 | 18 |
| CBnm | 571 | 93 | 28 | 11 | 7 | 103 | 45 | 18 |

## Counts, F480M

F480M is unchanged in C, because the companion keep is off in that band.

| tag | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | leftovers ≥ 1000 | craters ≥ 50 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|
| e7fin | 49 | 2 | 0 | 0 | 0 | 0 | 0 | 0 |
| Bctlfin / Bfin / Cfin / CBfin | 49 | 2 | 0 | 0 | 0 | 0 | 0 | 0 |
| e7nm | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |
| Bctlnm | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |
| Bnm | 196 | 130 | 123 | 99 | 77 | 21 | 12 | 8 |
| Cnm | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |
| CBnm | 196 | 130 | 123 | 99 | 77 | 21 | 12 | 8 |

## Catalogue changes

| arm | band | rows without an e7 row within 1 px | e7 rows lost | rows with flux changed by more than 20 % |
|---|---|---|---|---|
| B | F212N | 104 | 1 | 0 |
| B | F480M | 8 | 0 | 0 |
| C | F212N | 80 | 9 | 10 |
| C | F480M | 0 | 0 | 0 |
| CB | F212N | 184 | 10 | 10 |
| CB | F480M | 8 | 0 | 0 |

## Seed headers of C, F212N

NCOMPKEP counts the far companions that the seed build keeps, NCOMPAN the companions it cuts. Of the 390 merged-seed rows that C adds, 307 already had an m7 row within 1 px in e7; the other 83 positions account for the net gain of 80 catalogue rows. The F480M seeds of C equal those of e7.

| module | NCOMPKEP e7 | NCOMPKEP C | NCOMPAN e7 | NCOMPAN C | rows added |
|---|---|---|---|---|---|
| merged | 51 | 441 | 23292 | 22902 | 390 |
| nrca | 18 | 184 | 11246 | 11080 | 166 |
| nrcb | 35 | 266 | 12352 | 12121 | 231 |

## Guard of B

In the finalize of the merged module, the guard at 0.05 keeps 78 of 186, 80 of 152 and 155 of 335 DAO rows for F212N nrca, nrcb and merged; at 0.2, e7 kept 25, 26 and 50.

## Target events

The 15 events of the 60 o105 events of `events_cause.csv` that fix B or fix C targets. Leftover peak with the maximum of the box of 13 × 13 px in parentheses; a row is the vetted catalogue row of the arm within 2 px, as flux at separation. Of the other 45 o105 events, C clears none and B clears one: o105 F212N (8509, 3543), a leftover of 234 of class ROW_LOST_AFTER_PERFRAME_DAO. B places that loss at the second pass of replace_saturated; Bnm has a catalogue row there and a box maximum of 42. CB clears 16 of the 60 events: the 10 C targets, the 5 B targets and (8509, 3543). No masked render lists any of the 60 events.

| fix | mosaic (x, y) | event | ratio or S/N | e7nm | Bnm | Cnm | row in e7 | row in B | row in C |
|---|---|---|---|---|---|---|---|---|---|
| B | (3036, 1374) | 775 | ratio 0.159 | 775 (783) | 0 (12) | 775 (783) | - | 9460 at 0.8 px | - |
| B | (9916, 1649) | 403 | ratio 0.073 | 403 (410) | 0 (31) | 403 (410) | - | 4423 at 0.3 px | - |
| B | (3457, 2275) | 302 | ratio 0.158 | 301 (309) | 0 (59) | 301 (309) | - | 3907 at 0.8 px | - |
| B | (5008, 2692) | 473 | ratio 0.150 | 473 (481) | 0 (39) | 473 (481) | - | 5557 at 0.4 px | - |
| B | (7712, 3098) | 353 | ratio 0.111 | 353 (361) | 0 (39) | 353 (361) | - | 4204 at 0.4 px | - |
| C | (8644, 356) | 104 | S/N 48.3, host unsaturated | 104 (112) | 104 (112) | 0 (89) | - | - | 1191 at 0.3 px |
| C | (9051, 596) | 145 | S/N 60.5, host saturated | 145 (153) | 145 (153) | 0 (42) | - | - | 1651 at 0.2 px |
| C | (10394, 1768) | 235 | S/N 70.4, host saturated | 235 (242) | 235 (242) | 0 (40) | - | - | 2528 at 0.2 px |
| C | (7050, 1891) | 137 | S/N 64.1, host saturated | 137 (145) | 137 (145) | 0 (24) | - | - | 1606 at 0.2 px |
| C | (6520, 2806) | 130 | S/N 54.5, host saturated | 130 (139) | 130 (139) | 0 (22) | - | - | 1341 at 0.2 px |
| C | (8298, 3299) | 109 | S/N 45.5, host unsaturated | 109 (118) | 109 (118) | 0 (53) | - | - | 1205 at 0.2 px |
| C | (5914, 3588) | 150 | S/N 57.2, host saturated | 150 (158) | 150 (158) | 0 (20) | - | - | 1677 at 0.4 px |
| C | (5918, 3597) | 115 | S/N 54.1, host saturated | 115 (123) | 115 (123) | 0 (71) | - | - | 1479 at 0.5 px |
| C | (3311, 4136) | 118 | S/N 52.4, host saturated | 118 (125) | 118 (125) | 0 (11) | - | - | 1321 at 0.3 px |
| C | (2178, 4408) | 139 | S/N 58.6, host saturated | 139 (145) | 139 (145) | 0 (13) | - | - | 1572 at 0.2 px |

## New features

A new feature has no counterpart of the same kind in the e7 render within 3 px, at 50 MJy/sr or more. Rule (b) counts a feature of 200 or more as a regression when the extremum of the e7 box of 13 × 13 px lies below the threshold and below 1/1.5 of the feature. The features of CB are the union of those of B and C.

| arm | render | new leftovers | new craters | (a) regressions | (b) regressions | note |
|---|---|---|---|---|---|---|
| B | F212N fin | 0 | 0 | 0 | 0 | - |
| B | F212N nm | 0 | 2 | 0 | 0 | (7015, 2973) depth 285; (8078, 1904) depth 98 |
| B | F480M fin | 0 | 0 | 0 | 0 | - |
| B | F480M nm | 0 | 1 | 0 | 0 | (5223, 1707) depth 120 against a box of 67 in e7nm (1.8×) |
| C | F212N fin | 0 | 0 | 0 | 0 | - |
| C | F212N nm | 1 | 0 | 0 | 0 | leftover (5922, 3598) at 63, a remnant next to the cleared target (5918, 3597); e7nm box 123 |
| C | F480M fin and nm | 0 | 0 | 0 | 0 | - |

## Over-subtraction at the kept rows

The B craters are local over-subtractions that the box rule misses, because the core feature of the satstar lies in the same box. Each sits on a row that B keeps, flux 4613, 1924 and 3207, 0.12 to 0.25 arcsec from a satstar of flux 36137, 38475 and 40404. The table gives the mean residual of the 3 × 3 px at the crater, with the minimum within 2 px in parentheses.

| crater | e7nm | Bnm |
|---|---|---|
| F212N (7015, 2973) | +70 (−16) | −120 (−276) |
| F212N (8078, 1904) | +44 (+4) | −43 (−90) |
| F480M (5223, 1707) | +23 (−64) | −51 (−109) |

## Over-subtraction rates

Rows whose mean residual of the 3 × 3 px at the row falls below −50 MJy/sr, in e7nm and in the render of the arm.

| arm | rows | n | mean of 3 × 3 px below −50 in e7nm | mean of 3 × 3 px below −50 in the arm | below −100 in the arm | rows whose residual magnitude goes down |
|---|---|---|---|---|---|---|
| B | F212N rows that B keeps | 102 | 3 | 10 | 7 | 92 |
| C | F212N rows that C gains | 80 | 0 | 1 | - | 76 |

## Residual rotation test

The mean of the 3 × 3 px at the row against the same position rotated by 60, 120, 180, 240 and 300 deg about the host. A row passes when its value exceeds 4 of the 5 rotations by more than 3 sigma; the chance level tests each rotation against the others; purity = (pass − chance) / (1 − chance). In e7nm the test passes rows with a saturated host and rows with an unsaturated host at about the same rate, 0.81 to 0.94 for the C seed rows and the cut rows without an e7 row, in the second table. The independent visit of the next section confirms unsaturated-host rows at 0.76 to 0.84 and saturated-host rows at 0.07 to 0.29, against local chance. The test therefore does not tell a companion from a host-PSF error without six-fold symmetry, and it is not used as the purity of B or C. It does show that the B and C rows absorb a localized flux excess: the pass rate falls to the chance level once the rows are fitted. The azimuths of the C seed rows about their hosts cluster at m = 12, with Rayleigh z = 7.4, p = 6e-4 for one test and about 0.02 after 36 tests; the amplitude of 0.30 puts up to about 30 % of them at angles tied to the hexagonal PSF. The B rows show no clustering, z ≤ 2.0 at m = 1, 2, 6 and 12.

| group | n | image | pass | chance | purity |
|---|---|---|---|---|---|
| C seed rows without an e7 row | 83 | e7nm residual | 0.846 | 0.063 | 0.84 ± 0.04 |
| C gained catalogue rows | 80 | e7nm residual | 0.825 | 0.068 | 0.81 ± 0.05 |
| C gained catalogue rows | 80 | Cnm residual | 0.050 | 0.065 | −0.02 ± 0.03 |
| C seed rows without an e7 row | 83 | data | 0.376 | 0.080 | 0.32 ± 0.06 |
| e7 kept rows, unsaturated host, S/N ≥ 50 | 50 | data | 0.672 | 0.072 | 0.65 ± 0.07 |
| cut rows of S/N 20 to 45 without an e7 row, both hosts | 282 | e7nm residual | 0.921 | 0.059 | 0.92 ± 0.02 |
| B gained rows, F212N | 102 | e7nm residual | 0.859 | 0.033 | 0.85 ± 0.04 |
| B gained rows, F212N | 102 | Bnm residual | 0.041 | 0.029 | 0.01 ± 0.02 |
| B gained rows, F480M | 8 | e7nm residual | 0.650 | 0.075 | 0.62 ± 0.18 |

## Residual rotation test by host

The C seed rows, a random subset of 400 cut rows of S/N 20 to 45 and the rows that the exemption kept in e7, split by whether e7 has an m7 row within 1 px and whether the host is saturated in m6. Where e7 has a row, the e7nm residual already holds its fit, so the pass rate falls to the chance level there.

| group | m7 row in e7 within 1 px | host saturated in m6 | image | n | pass | chance | purity |
|---|---|---|---|---|---|---|---|
| C seed rows | no | yes | data | 60 | 0.277 | 0.080 | 0.21 ± 0.06 |
| C seed rows | no | yes | e7nm | 60 | 0.810 | 0.057 | 0.80 ± 0.05 |
| C seed rows | no | no | data | 23 | 0.635 | 0.078 | 0.60 ± 0.11 |
| C seed rows | no | no | e7nm | 23 | 0.939 | 0.078 | 0.93 ± 0.05 |
| C seed rows | yes | yes | data | 299 | 0.577 | 0.063 | 0.55 ± 0.03 |
| C seed rows | yes | yes | e7nm | 299 | 0.027 | 0.053 | −0.03 ± 0.01 |
| C seed rows | yes | no | data | 8 | 0.600 | 0.075 | 0.57 ± 0.19 |
| C seed rows | yes | no | e7nm | 8 | 0.025 | 0.050 | −0.03 ± 0.06 |
| cut rows of S/N 20 to 45 | no | yes | data | 53 | 0.113 | 0.053 | 0.06 ± 0.05 |
| cut rows of S/N 20 to 45 | no | yes | e7nm | 53 | 0.917 | 0.064 | 0.91 ± 0.04 |
| cut rows of S/N 20 to 45 | no | no | data | 229 | 0.535 | 0.074 | 0.50 ± 0.04 |
| cut rows of S/N 20 to 45 | no | no | e7nm | 229 | 0.921 | 0.058 | 0.92 ± 0.02 |
| cut rows of S/N 20 to 45 | yes | yes | data | 102 | 0.365 | 0.033 | 0.34 ± 0.05 |
| cut rows of S/N 20 to 45 | yes | yes | e7nm | 102 | 0.018 | 0.045 | −0.03 ± 0.01 |
| cut rows of S/N 20 to 45 | yes | no | data | 14 | 0.400 | 0.071 | 0.35 ± 0.14 |
| cut rows of S/N 20 to 45 | yes | no | e7nm | 14 | 0.214 | 0.043 | 0.18 ± 0.11 |
| kept by the exemption in e7 | yes | no | data | 49 | 0.673 | 0.073 | 0.65 ± 0.07 |
| kept by the exemption in e7 | yes | no | e7nm | 49 | 0.033 | 0.065 | −0.03 ± 0.03 |

## Independent-visit test

The rule is applied inside the Brick 2221/o001 F182M m6 vetted catalogue with a keep radius of 1.5 FWHM, and each group is matched to the 1182/o004 F200W m6 vetted catalogue within 60 mas. Field chance is the match rate at positions shifted by a few arcsec; local chance is the match rate at the separation of the row from its brightest dominating row, rotated by 60, 120, 240 and 300 deg. Purity = (matched − chance) / (1 − chance). The population that the switch adds: rows 1.5 FWHM or more from every row more than 10 times brighter, with at least one such row saturated, at S/N 45 or more. PA m2 and m6 are the amplitudes of the position angles about the host at m = 2 and 6, with the isotropic level in parentheses.

- o004 matches the host itself in 99.6 % of cases, and the local chance near saturated hosts, 0.018, is close to that near unsaturated hosts, 0.023 to 0.039.
- The completeness of o004 for a faint source next to a heavily saturated star has not been measured. If it is low, the purity of the saturated-host groups is a lower bound.
- Rows 1.5 to 2.5 FWHM from a saturated row that no row 10 times brighter dominates are confirmed at 0.79, so o004 does confirm real neighbours of saturated stars that are no more than 10 times fainter.
- The test is in another filter and another field than o105 F212N, so its transfer to o105 is approximate.
- The PA_APER values of the two visits are 88.6 and 90.5 deg, so PSF features at the same position relative to a star can coincide in both visits and count as confirmed. That would raise the confirmed rate of PSF-feature fits, so it does not explain a low rate.
- No independent-visit test exists for the B rows: they are DAO rows 0.05 to 0.11 arcsec from a satstar that production overwrites, so the Brick catalogues do not contain them.

| group | n | matched | field chance | purity, field chance | local chance | purity, local chance | PA m2 / m6 (isotropic) |
|---|---|---|---|---|---|---|---|
| unsaturated host, kept in e7, S/N ≥ 40 | 133 | 0.850 | 0.137 | 0.83 | 0.039 | 0.84 ± 0.03 | 0.07 / 0.05 (0.08) |
| unsaturated host, kept in e7, S/N ≥ 50 | 43 | 0.767 | 0.099 | 0.74 | 0.023 | 0.76 ± 0.07 | 0.09 / 0.11 (0.14) |
| saturated host, far, S/N ≥ 40 | 278 | 0.223 | 0.135 | 0.10 | 0.020 | 0.21 ± 0.03 | 0.24 / 0.16 (0.05) |
| saturated host, far, S/N ≥ 45, what the switch adds | 236 | 0.250 | 0.135 | 0.13 | 0.018 | 0.24 ± 0.03 | 0.23 / 0.17 (0.06) |
| saturated host, far, S/N 45 to 50 | 49 | 0.082 | 0.133 | −0.06 | 0.010 | 0.07 ± 0.04 | 0.48 / 0.34 (0.13) |
| saturated host, far, S/N ≥ 50 | 187 | 0.294 | 0.135 | 0.18 | 0.020 | 0.28 ± 0.03 | 0.17 / 0.15 (0.07) |
| saturated host, far, S/N ≥ 60 | 132 | 0.303 | 0.140 | 0.19 | 0.023 | 0.29 ± 0.04 | 0.11 / 0.13 (0.08) |
| saturated host, far, S/N ≥ 80 | 64 | 0.359 | 0.145 | 0.25 | - | - | 0.15 / 0.29 (0.11) |
| switch on at S/N 45, all hosts | 317 | 0.401 | 0.129 | 0.31 | - | - | 0.19 / 0.13 (0.05) |
| cut: closer than 1.5 FWHM or saturated host | 7553 | 0.493 | 0.139 | 0.41 | 0.193 | 0.37 ± 0.01 | 0.05 / 0.04 (0.01) |
| undominated, 1.5 to 2.5 FWHM from a saturated row | 55 | 0.818 | 0.132 | 0.79 | - | - | - |
| control: rows that no brighter row dominates | 372882 | 0.955 | 0.139 | 0.95 | - | - | - |
