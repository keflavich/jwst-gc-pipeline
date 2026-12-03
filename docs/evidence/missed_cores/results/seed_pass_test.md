# Seed pass at residual peaks near satstar hosts

Draft PR #1412 adds the opt-in switch M7_SEED_SATCOMP_FILTERS, off by default, which seeds residual peaks near accepted satstar hosts in the m7 i2d seed builder. Its targets are the 10 STAR events of `no_row_near_host_test.md` and the 2 UNCLEAR events that lean toward STAR: 9 on o105 F212N, 8 STAR and (9235, 3298), and 3 on o138. Each is 1.5 to 4 r_sat from an accepted satstar host, with no F212N seed and no m7 row. The pass was tested after the study on o105 F212N with the code of the e7 run and the change merged in by hand. Arms S, switch on for F212N, and O, switch off, were both staged fresh from the opt plan of the e7 run with a copy of its F212N consolidated satstar catalogue; each ran the m7 per-frame stage in 8 shards for both bands, finalize and the renders. o138 was not replayed; an offline run of the pass gives seeds at its 3 events. With the switch off, O equals e7 in every catalogue, the seed tables among them, and in the pixel data of its four renders; of its 951 files, the 291 that differ differ in metadata alone. Tags ending in fin are the masked renders, tags ending in nm the unmasked renders; leftovers and craters follow the definitions of the README, and values are in MJy/sr.

## Summary

| quantity | value |
|---|---|
| o105 targets | 9 |
| o105 targets of class STAR | 8 |
| o105 targets with a vetted row in S within 0.75 px | 9 |
| flux of the target rows in S, smallest | 1159 |
| flux of the target rows in S, largest | 1824 |
| target residual peak in e7nm, smallest, MJy/sr | 109 |
| target residual peak in e7nm, largest, MJy/sr | 182 |
| target residual peak in Snm, smallest, MJy/sr | 10 |
| target residual peak in Snm, largest, MJy/sr | 62 |
| events tested for the cause | 12 |
| events without a detection within 1.5 px under the default min_separation | 10 |
| events detected with min_separation 0 | 12 |
| o105 targets that fix B or fix C recovers | 0 |
| targets of the 10 STAR events that the best symmetry gate keeps | 8 |
| m2 of the added vetted rows over the isotropic value | 2.8 |

## Cause

Measured on the m7 detection image, the m6 residual mosaic minus the m6 smoothed background, on which the i2d-augmented seed runs daofind. The photutils of the pipeline is 3.0.1.dev27, a checkout that contains upstream commit 35dcbc5c of 2026-03-06. There, DAOStarFinder with min_separation=None uses 2.5 FWHM, 5.85 px at F212N; earlier releases used 0. No pipeline call sets min_separation. The checkout was rebased on 2026-06-08, so the Brick catalogues of August to November 2026 and the o105 products were made with the default of 2.5 FWHM.

- Under the default, 10 of the 12 events give no detection within 1.5 px, because a brighter peak lies within 5.85 px.
- With min_separation 0 all 12 are detected; 3 of them have an absolute roundness of 0.88 to 1.17, outside the seed window.
- On the o105 detection image, the merged F212N main daofind gives 186828 raw detections. A pass with min_separation 0 gives 1647801, with a roundness limit of 1.25 against 0.5, so that number mixes the two changes.
- Fixes B and C act on existing rows. None of the 12 events has an m6 raw, m6 vetted or seed row within 0.13 arcsec, and in the B and C arms of `fix_b_c_test.md` each o105 target keeps its e7 leftover peak and has no catalogue row within 2 px.

## The pass

Gate settings RSAT 1.5,4, ROUND_MAX 1.25, PROM_MIN 10 and ROT_MIN 2. The m7 per-frame fit, the merge and the vetting then judge the seeds like any other i2d seed. With the switch off, the seed tables are unchanged.

| step | rule |
|---|---|
| 1 | a second daofind with min_separation 0 and an absolute roundness of 1.25 or less |
| 2 | detections 1.5 to 4 r_sat from an accepted host and within 1.5 r_sat of no host |
| 3 | more than max(1, FWHM/2) px from every main detection |
| 4 | ERR S/N 5 or more, prominence 10 or more and six-fold rotation ratio 2 or more |

## Targets

The S vetted row nearest to each o105 target, as flux, separation from the event in px and nmatch over good frames. No target has an e7 row. Residual peak and the minimum within 3 px are given for e7nm and Snm. Flux over data peak is 8.0 to 11.5 for all nine. Two targets keep a residual peak near 50 to 60, (9462, 3528) and (9439, 3883): their rows absorb most of the flux and leave part of the peak. The masked render e7fin had no leftover at any of the nine.

| mosaic (x, y) | class | d/r_sat | seed sep px | S row flux | S row sep px | nmatch / good | data peak | residual peak e7nm | residual peak Snm | min within 3 px e7nm | min within 3 px Snm |
|---|---|---|---|---|---|---|---|---|---|---|---|
| (6277, 2286) | STAR | 2.11 | 0.51 | 1449 | 0.49 | 1/1 | 145 | 141 | 10 | 8 | −2 |
| (9462, 3528) | STAR | 2.47 | 0.29 | 1822 | 0.29 | 6/3 | 172 | 152 | 62 | 16 | −14 |
| (6767, 3763) | STAR | 1.93 | 0.38 | 1565 | 0.11 | 4/4 | 159 | 149 | 35 | 17 | 2 |
| (9439, 3883) | STAR | 3.64 | 0.48 | 1260 | 0.48 | 6/5 | 110 | 109 | 49 | 14 | −1 |
| (5440, 3989) | STAR | 1.91 | 0.64 | 1424 | 0.57 | 2/2 | 135 | 127 | 23 | 8 | 0 |
| (8146, 4218) | STAR | 2.99 | 0.39 | 1824 | 0.75 | 6/3 | 186 | 182 | 19 | 17 | 5 |
| (10074, 2350) | STAR | 2.07 | 0.59 | 1159 | 0.45 | 2/2 | 131 | 110 | 15 | 0 | 1 |
| (3232, 4128) | STAR | 1.67 | 0.44 | 1346 | 0.44 | 6/2 | 169 | 140 | 34 | 8 | 5 |
| (9235, 3298) | UNCLEAR | 2.61 | 0.45 | 1413 | 0.44 | 4/4 | 146 | 131 | 15 | 11 | −4 |

## Counts, F212N

F480M: all counts of both renders of O and S equal e7.

| tag | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | craters ≥ 50 | craters ≥ 100 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|
| e7fin | 471 | 49 | 6 | 0 | 10 | 0 | 0 | 0 |
| Ofin | 471 | 49 | 6 | 0 | 10 | 0 | 0 | 0 |
| Sfin | 470 | 49 | 6 | 0 | 10 | 0 | 0 | 0 |
| e7nm | 604 | 114 | 35 | 12 | 102 | 90 | 44 | 18 |
| Onm | 604 | 114 | 35 | 12 | 102 | 90 | 44 | 18 |
| Snm | 545 | 97 | 34 | 12 | 102 | 90 | 45 | 18 |

## Features that change

S against O, in the unmasked F212N render unless noted.

- **Gone.** 62 leftovers and 1 crater, each with a gained row within 1.3 px. The leftovers range from 248, at (9240, 3295) next to the UNCLEAR target, down to 50; the crater is (7225, 3565), depth 161. One masked leftover is also gone, (8854, 1581) at 52.
- **New.** One crater at (8887, 182), depth 205, at d/r_sat 1.53, with a gained row of flux 552 at 1.0 px, an over-fitted false companion. Three leftovers: (10270, 3255) at 62, where an O row of flux 677 is lost; (10374, 2206) at 53; (2474, 2707) at 50.

## Row changes

| quantity | value |
|---|---|
| vetted F212N rows in S | 524723 |
| vetted F212N rows in O | 523557 |
| S rows without an O row within 1 px | 1200 |
| of these, within 1.5 px of a seed of the pass | 1085 |
| of these, other rows | 115 |
| O rows without an S row | 44 |
| O rows without an S row, median flux | 349 |
| O rows without an S row, largest flux | 3648 |
| O rows without an S row, flux above 1000 | 4 |
| seed rows of the pass, merged, nrca and nrcb with duplicates | 4288 |
| of these, with an S vetted row within 1.5 px | 2614 |
| of these, with an S raw row only | 450 |
| of these, with neither | 1224 |
| added rows, median flux | 389 |
| added rows, 10th percentile of flux | 189 |
| added rows, 90th percentile of flux | 930 |
| added rows above flux 1000 | 96 |
| added rows above flux 2900 | 11 |
| added rows, largest flux | 13198 |

## Position angles of the added rows

m2 and m6 are the amplitudes of the position angles about the host at m = 2 and 6; iso is the isotropic value, the square root of pi/4n. The vetting reduces the two-fold anisotropy from 7.8 times the isotropic value for the seeds to 2.8 times for the added vetted rows. The best symmetry gate is defined in the next section.

| group | n | m2 | m6 | iso |
|---|---|---|---|---|
| all seed rows of the pass | 4288 | 0.109 | 0.074 | 0.014 |
| added vetted rows | 1085 | 0.076 | 0.061 | 0.027 |
| added rows that pass the best symmetry gate | 396 | 0.14 | 0.093 | 0.045 |
| added rows that fail it | 689 | 0.04 | 0.047 | 0.034 |

## Brick purity at seed level

The window candidates come from Brick 2221/o001 F182M, with the same detection-image recipe and the o001 consolidated satstar catalogue as hosts, and are matched to 1182/o004 F200W within 60 mas. Match set A is the o004 m6 vetted catalogue; B adds o004 daofind detections at S/N 5 or more with min_separation 0. Purity = (matched − local chance) / (1 − local chance), with local chance the match rate at the position rotated about the host by 60, 120, 240 and 300 deg. The symmetry ratios are r180, the peak over the sample mirrored through the host; r90, the peak over the brighter of the samples at ±90 deg; and rmax5, the peak over the brightest of the five 60 deg rotations.

- Default gates: 0.05 for A and 0.13 for B, against 0.57 and 0.68 for vetted rows in the same zone. Normalized by the control, about 9 % for A to 20 % for B of the seeds are real.
- Bright window rows are the least pure, 0.02 at ERR S/N 40 or more; the targets have ERR S/N 26 to 71.
- Two-fold anisotropy grows under the stricter gates, up to m2 0.36 to 0.44, as the two-fold strut spikes of NIRCam would give; the six-fold rotation test does not see them.
- Rows with a negative mirrored sample are the positive lobe of a host residual dipole: purity 0.00 and m2 0.48.
- The best gate tested, rmax5 ≥ 3, r90 ≥ 3 and r180 ≥ 3 with the mirrored sample above 0, gives 0.17 for A and 0.41 for B, about 30 % to 60 % of the control. It stays below fix C for A and below the control, and its m2 is 2.6 times the isotropic value. It keeps 8 of the 10 STAR targets and loses both UNCLEAR events. On o105 it keeps 719 of 2549 default-gate candidates, on o138 389 of 1700.
- The test is F182M on the Brick, while the targets are F212N on o105, and the Brick m6 residual comes from another PSF model. o004 confirms 0.57 to 0.68 of the control near saturated hosts. With PA_APER 88.6 and 90.5 deg, a PSF feature in the same place in both visits counts in B, so B is high for PSF-feature rows.

| group | n | purity A | purity B | PA m2 / m6 (iso) |
|---|---|---|---|---|
| control: o001 vetted rows in the window, unsaturated | 6217 | 0.57 ± 0.01 | 0.68 ± 0.01 | 0.01 / 0.07 (0.01) |
| control, S/N ≥ 50 | 1656 | 0.76 ± 0.01 | 0.77 ± 0.01 | 0.05 / 0.02 (0.02) |
| window rows, default gates | 1216 | 0.05 ± 0.01 | 0.13 ± 0.02 | 0.13 / 0.04 (0.03) |
| default, ERR S/N 5 to 10 | 57 | 0.31 ± 0.07 | 0.43 ± 0.10 | 0.12 / 0.19 (0.12) |
| default, ERR S/N 20 to 40 | 351 | 0.04 ± 0.01 | 0.18 ± 0.04 | 0.09 / 0.06 (0.05) |
| default, ERR S/N ≥ 40 | 627 | 0.02 ± 0.01 | 0.05 ± 0.03 | 0.21 / 0.01 (0.04) |
| default, d/r_sat 1.5 to 2 | 349 | −0.00 ± 0.01 | 0.02 ± 0.03 | 0.29 / 0.16 (0.05) |
| default, d/r_sat 2 to 3 | 405 | 0.05 ± 0.01 | 0.23 ± 0.04 | 0.18 / 0.15 (0.04) |
| default, d/r_sat 3 to 4 | 462 | 0.08 ± 0.02 | 0.14 ± 0.04 | 0.06 / 0.10 (0.04) |
| stricter: S/N ≥ 20, prom ≥ 15, rot ≥ 2.5 | 408 | 0.04 ± 0.01 | 0.11 ± 0.03 | 0.36 / 0.17 (0.04) |
| default + r180 ≥ 2 | 1064 | 0.05 ± 0.01 | 0.14 ± 0.02 | 0.13 / 0.02 (0.03) |
| default + r180 ≥ 2, r90 ≥ 2 | 747 | 0.07 ± 0.01 | 0.16 ± 0.03 | 0.19 / 0.01 (0.03) |
| default + rmax5 ≥ 2, r90 ≥ 2 | 401 | 0.11 ± 0.02 | 0.22 ± 0.03 | 0.27 / 0.06 (0.04) |
| default + rmax5 ≥ 3, r90 ≥ 3 | 211 | 0.12 ± 0.03 | 0.31 ± 0.04 | 0.31 / 0.13 (0.06) |
| default, mirrored sample ≤ 0 (host dipole lobe) | 193 | −0.00 ± 0.01 | 0.12 ± 0.05 | 0.48 / 0.33 (0.06) |
| default + rmax5 ≥ 3, r90 ≥ 3, r180 ≥ 3, mirrored > 0 | 150 | 0.17 ± 0.04 | 0.41 ± 0.05 | 0.18 / 0.02 (0.07) |
| reference: #1407 Fix C rows, S/N ≥ 45, from fix_b_c_test.md | 236 | 0.24 ± 0.03 | - | 0.23 / 0.17 (0.06) |

## Symmetry ratios of the targets

On the o105 and o138 m6 detection images. The best gate loses o105 (10074, 2350), where a rotated sample lands on another star, and o105 (3232, 4128).

| event | r180 | r90 | rmax5 | best gate |
|---|---|---|---|---|
| o105 (6277, 2286) | 59.6 | 57.8 | 7.61 | pass |
| o105 (9462, 3528) | 33.6 | 32.0 | 8.28 | pass |
| o105 (6767, 3763) | 12.5 | 20.1 | 4.04 | pass |
| o105 (9439, 3883) | 11.2 | 8.40 | 6.04 | pass |
| o105 (5440, 3989) | 18.8 | 10.4 | 8.02 | pass |
| o105 (8146, 4218) | 55.8 | 24.3 | 20.7 | pass |
| o105 (10074, 2350) | 36.1 | 29.0 | 0.97 | fail |
| o105 (3232, 4128) | 2.66 | 3.32 | 2.16 | fail |
| o105 (9235, 3298), UNCLEAR | 2.02 | 9.98 | 2.02 | fail |
| o138 (4353, 1838) | 13.6 | inf | 10.3 | pass |
| o138 (4354, 3624) | 1688 | 16.1 | 6.51 | pass |
| o138 (10854, 3908), UNCLEAR | 1.60 | 1.72 | 1.60 | fail |

## F480M check

An added o105 row is matched when an S F480M vetted row lies within 0.1 arcsec; chance and purity as above. The control is the O F212N vetted rows in the same window.

- Below flux 1000, F480M confirms at most 12 % of the existing rows, so the test cannot separate real from false rows there; most added rows are in that range.
- Above flux 1000, the added rows reach about half, at 1000 to 1500, to 0.8, at 1500 to 3000, of the control rate. This is weaker evidence against the added rows than the Brick test. The Brick test is at seed level, and the vetting removes part of the PSF-feature population. F480M diffraction spikes lie at the same position angles as the F212N spikes, so a spike fit can be matched by an F480M spike detection, and the 60 deg rotation chance does not cover the two-fold strut spikes.

| flux bin | added rows | added purity | control rows | control purity |
|---|---|---|---|---|
| 100 to 300 | 338 | 0.03 ± 0.01 | 6910 | −0.01 ± 0.00 |
| 300 to 500 | 348 | 0.05 ± 0.01 | 5552 | 0.01 ± 0.00 |
| 500 to 750 | 206 | 0.08 ± 0.02 | 3961 | 0.05 ± 0.00 |
| 750 to 1000 | 69 | 0.12 ± 0.04 | 2191 | 0.12 ± 0.01 |
| 1000 to 1500 | 53 | 0.10 ± 0.04 | 2230 | 0.21 ± 0.01 |
| 1500 to 3000 | 35 | 0.32 ± 0.08 | 2080 | 0.40 ± 0.01 |
| all, 100 to 3000 | 1049 | 0.07 ± 0.01 | 22924 | 0.08 ± 0.00 |

## False companions

No truth exists for o105, so no direct count exists.

- One row is confirmed harmful: flux 552 at 1.0 px from the new crater at (8887, 182).
- Of the 1085 added rows, 974 have no F480M row within 0.1 arcsec; this is an upper bound and uninformative below flux 1000.
- The Brick test at seed level puts the seeds that are not real at roughly 80 to 90 %.
- Above flux 1000 on o105, roughly 20 to 50 % of the added rows are not real.

## Runtime

The fan-out sum is in h:mm, finalize and post in h:mm:ss. The window daofind is not timed in the logs; it runs once per module and band in each shard, on 0.84M to 1.65M raw detections. One shard took 52 min longer, more than the other seven differences, so node variance may contribute. Finalize takes 14 min, 11 %, longer with the 1166 extra rows.

| step | S, switch on | O, switch off |
|---|---|---|
| m7 fan-out, 8 shards, sum | 17:50 | 16:41 |
| m7 fan-out, paired shard difference | median +2 min, range −2 to +52 min | - |
| finalize | 2:17:14 | 2:03:13 |
| post | 0:23:33 | 0:18:29 |
