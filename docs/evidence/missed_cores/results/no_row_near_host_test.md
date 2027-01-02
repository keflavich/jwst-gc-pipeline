# PSF-structure test of the NO_ROW_NEAR_HOST events

The 16 NO_ROW_NEAR_HOST events of `unexplained.md`, all in F212N, tested after the study on the e7nm renders and the catalogues of the opt arm. The position angle of the telescope is 90.15 deg in every covering frame, so the offset from the host to the event is the same on the detector in every exposure, and presence in every exposure cannot tell a star from PSF structure of the host. Five discriminators are used instead.

- D1: the residual peak at the event over the largest residual at the same offset rotated about the host by 60, 120, 180, 240 and 300 deg, the median over the frames. JWST PSF structure repeats at multiples of 60 deg; D1 below 1 means that the host shows the same or a stronger residual elsewhere at the radius of the event.
- D3: the F480M residual at the event minus the largest F480M residual at the same rotations, over the F480M noise.
- Shape: the second moments of the positive e7nm residual within 3.5 px, against 150 isolated DAO stars of the same frames.
- Comparison hosts: the residual over flux at the same detector offset around accepted satstar rows of half to twice the flux of the host.
- Catalogue support: F480M m6 vetted rows within 0.06 arcsec, seeds and per-frame DAO rows.

The first matching rule gives the class. PSF_STRUCTURE: median D1 below 1. STAR: median D1 of 2 or more, and D3 of 3 or more or an F480M m6 vetted row within 0.06 arcsec; or median D1 of 2 or more, no distinct F480M excess, and an axis ratio at or above the 10th percentile of the reference stars, which is marked F212N only. UNCLEAR: all others.

## Classes

| class | events |
|---|---|
| STAR with F480M support | 8 |
| STAR, F212N only | 2 |
| STAR, all | 10 |
| PSF_STRUCTURE | 1 |
| UNCLEAR, leaning STAR | 2 |
| UNCLEAR, other | 3 |
| UNCLEAR, all | 5 |
| all | 16 |

## Checks

| quantity | value |
|---|---|
| events | 16 |
| events whose peak pixel the K component of e7fin covers | 16 |
| events with a per-frame m7 DAO row within 1.5 px in any frame | 0 |
| nearest per-frame m7 DAO row, px, smallest | 3.0 |
| nearest per-frame m7 DAO row, px, largest | 10.4 |
| STAR events with an F480M m6 vetted row within 0.051 arcsec that F480M m7 lacks | 3 |
| events on o105 | 13 |
| events on o138 | 3 |

## Events

D1 is the median over the frames. The last column is the treatment that the test names for the event.

| event | class | D1 | D3 | basis | what would remove it |
|---|---|---|---|---|---|
| o105 F212N (6277, 2286) | STAR | 7.05 | 9.0 | D1 7.05, D3 9.0; 1 frame only; q 0.71 (5 %), possibly blended | seed (residual-peak pass) + joint host/companion fit |
| o105 F212N (9462, 3528) | STAR | 4.98 | 7.0 | D1 4.98, D3 7.0, 6/6 frames; tangential elongation (81 deg), q 0.71 | seed + joint fit |
| o105 F212N (6767, 3763) | STAR | 2.88 | 2.3 | D1 2.88; F480M m6 vetted 250 at 0.051 arcsec, lost in F480M m7 | seed from F480M m6vet (crossband) + joint fit |
| o105 F212N (9439, 3883) | STAR | 4.98 | 7.6 | D1 4.98, D3 7.6; F480M m6 vetted 369 at 0.003 arcsec, lost in F480M m7; q 0.62 tangential (possible pair) | seed from F480M m6vet + joint fit |
| o105 F212N (5440, 3989) | STAR | 4.04 | 6.3 | D1 4.04, D3 6.3, round (q 43 %) | seed + joint fit |
| o105 F212N (8146, 4218) | STAR | 8.93 | 16.7 | D1 8.93, D3 16.7; F480M m6 vetted 369 at 0.002 arcsec, lost in F480M m7 | seed from F480M m6vet + joint fit |
| o138 F212N (4353, 1838) | STAR | 10.12 | 3.1 | on a spike at r = 58 of a 1.8e7 host; D1 10.12, D3 3.1; F480M i2dseed at 0.032 arcsec vetted out | seed (keep the vetted-out F480M seed) + fit |
| o138 F212N (4354, 3624) | STAR | 10.23 | 35.7 | D1 10.23, D3 35.7, round (q 0.89) | seed + joint fit |
| o105 F212N (10074, 2350) | STAR (F212N only) | 4.88 | 0.7 | D1 4.88, round (q 33 %); F480M 27.1 at the event with 25.6 at the 300 deg rotation (D3 0.7) | seed + joint fit |
| o105 F212N (3232, 4128) | STAR (F212N only) | 5.61 | −43.7 | D1 >= 4 in the 4 frames that use the main host row; exp2/exp6 fit a different host row (about 2.2e4) and leave a large symmetric residual (D1 0.59); F480M dominated by the host residual at the rotations (97.2) | seed + joint fit; host-row consistency across frames |
| o105 F212N (2204, 4146) | PSF_STRUCTURE | 0.74 | 4.1 | D1 0.74: residual 113-204 at 180/240/300 deg vs 146 at the event, all 6 frames; host misfit ring at r = 4.4 px (1.8 r_sat). F480M D3 4.1, so a companion inside the ring is not excluded | host fit / PSF model at r < 2 r_sat; the K=4 mask removes it now |
| o105 F212N (9240, 3295) | UNCLEAR | 1.57 | −1.4 | D1 1.57: host residual 140-160 at 120/180/240 deg vs 261; F480M D3 −1.4 | test seed + joint fit, keep the companion only if it survives; otherwise host fit or mask |
| o105 F212N (9235, 3298) | UNCLEAR, leaning STAR | 1.83 | −7.8 | same host as o105 F212N (9240, 3295); D1 1.83, round (q 42 %); F480M dominated by host structure at 120 deg (136.7) | as o105 F212N (9240, 3295) |
| o138 F212N (10854, 3908) | UNCLEAR, leaning STAR | 1.37 | 4.6 | D1 1.37 (180 deg residual 79 vs 109); round (q 69 %); F480M D3 4.6; 2 frames | as o105 F212N (9240, 3295) |
| o105 F212N (8897, 184) | UNCLEAR | 2.52 | no F480M coverage | D1 2.52 (min 1.50); elongated radially (10 deg, q 9 %); host model at the event 100 vs residual 277; host n_frames_fit 1; no F480M coverage | as o105 F212N (9240, 3295) |
| o105 F212N (6796, 3296) | UNCLEAR | 4.21 | −1.3 | 130 px from a 9.6e7 host; 3 px (0.093 arcsec) from a catalogued 1659 F212N neighbour; F480M row 292 at 0.070 arcsec (seed, m6 vetted and m7 vetted); radial elongation (q 5 %); D3 −1.3 | pair refit of the neighbour (seed at the residual peak) |
