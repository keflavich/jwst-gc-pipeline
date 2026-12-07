# Snowball veto render change stacked with fix A

The renders of `snowball_veto_run.md` that leave the vetoed fits out of the per-frame model, rendered again with fix A, PR #1408, picked onto the same code without conflict: NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA = 5 for F212N, which also masks SATURATED pixels below −5 ERR. The tests of the negative-pixel mask and of the snowball veto pass on that code, 89 of them. F212N on the four tiles; onvn is the masked render, onvnn the unmasked one, against onvf and onvfn of the veto run and e7fin and e7nm of the e7 run. The o130 log reports 58 vetoed rows and 351 px below −5 ERR in 35 of 48 frames, equal to the offline count of fix A.

## Summary

| quantity | value |
|---|---|
| negative-core dips of the veto run | 5 |
| of these, without a crater of 50 or more within 3 px in onvnn | 5 |
| new unmasked leftovers of 50 or more at fix A pixels | 4 |
| of these, also added by the fix A render at N = 5 | 4 |
| new masked leftovers or craters | 0 |
| unmasked craters of 50 or more near a fix A pixel that onvnn clears | 62 |
| fix A pixels in the F212N frames of the four tiles | 1071 |

## Unmasked renders, F212N

| tile | render | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | leftovers ≥ 1000 | craters ≥ 50 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|---|
| o105 | e7nm | 604 | 114 | 35 | 12 | 7 | 102 | 44 | 18 |
| o105 | onvfn | 597 | 113 | 34 | 12 | 7 | 95 | 40 | 14 |
| o105 | onvnn | 597 | 113 | 34 | 12 | 7 | 86 | 39 | 14 |
| o118 | e7nm | 92 | 18 | 7 | 3 | 1 | 73 | 26 | 2 |
| o118 | onvfn | 91 | 18 | 7 | 3 | 1 | 71 | 25 | 2 |
| o118 | onvnn | 94 | 18 | 7 | 3 | 1 | 51 | 23 | 2 |
| o130 | e7nm | 70 | 13 | 11 | 4 | 2 | 56 | 14 | 3 |
| o130 | onvfn | 68 | 12 | 11 | 4 | 2 | 46 | 9 | 2 |
| o130 | onvnn | 69 | 12 | 11 | 4 | 2 | 23 | 6 | 2 |
| o138 | e7nm | 329 | 56 | 28 | 20 | 13 | 91 | 28 | 11 |
| o138 | onvfn | 326 | 56 | 28 | 20 | 13 | 84 | 25 | 8 |
| o138 | onvnn | 326 | 56 | 28 | 20 | 13 | 75 | 23 | 8 |
| all | e7nm | 1095 | 201 | 81 | 39 | 23 | 322 | 112 | 34 |
| all | onvfn | 1082 | 199 | 80 | 39 | 23 | 296 | 99 | 26 |
| all | onvnn | 1086 | 199 | 80 | 39 | 23 | 235 | 91 | 26 |

## Masked renders, F212N

onvn equals onvf on every tile.

| tile | render | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | leftovers ≥ 1000 | craters ≥ 50 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|---|
| o105 | e7fin | 471 | 49 | 6 | 0 | 0 | 10 | 0 | 0 |
| o105 | onvf | 472 | 49 | 6 | 0 | 0 | 10 | 0 | 0 |
| o105 | onvn | 472 | 49 | 6 | 0 | 0 | 10 | 0 | 0 |
| o118 | e7fin | 79 | 16 | 4 | 1 | 0 | 5 | 0 | 0 |
| o118 | onvf | 79 | 16 | 4 | 1 | 0 | 5 | 0 | 0 |
| o118 | onvn | 79 | 16 | 4 | 1 | 0 | 5 | 0 | 0 |
| o130 | e7fin | 50 | 1 | 0 | 0 | 0 | 5 | 0 | 0 |
| o130 | onvf | 50 | 1 | 0 | 0 | 0 | 5 | 0 | 0 |
| o130 | onvn | 50 | 1 | 0 | 0 | 0 | 5 | 0 | 0 |
| o138 | e7fin | 241 | 13 | 1 | 0 | 0 | 8 | 0 | 0 |
| o138 | onvf | 241 | 13 | 1 | 0 | 0 | 8 | 0 | 0 |
| o138 | onvn | 241 | 13 | 1 | 0 | 0 | 8 | 0 | 0 |
| all | e7fin | 841 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |
| all | onvf | 842 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |
| all | onvn | 842 | 79 | 11 | 1 | 0 | 28 | 0 | 0 |

## The five negative-core dips

The dips of `snowball_veto_run.md`, section "Remaining craters", that sit on negative SATURATED core pixels of the landing frame. Minimum and maximum within 3 px of the dip in onvnn, and the fix A pixels of the mosaic within 3 px.

| tile | dip px | onvfn depth | onvfn depth over model | onvnn crater within 3 px | onvnn min | onvnn max | fix A px within 3 px | NaN in onvn |
|---|---|---|---|---|---|---|---|---|
| o105 | (5103, 3567) | 53 | 0.10 | none | 6 | 30 | 8 | yes |
| o118 | (3861, 3868) | 80 | 0.79 | none | 2 | 16 | 7 | yes |
| o118 | (10023, 2004) | 88 | 0.58 | none | 0 | 10 | 5 | yes |
| o130 | (5819, 3138) | 116 | 0.32 | none | 1 | 80 | 3 | yes |
| o138 | (2993, 2214) | 255 | 3.20 | none | 1 | 35 | 23 | yes |

## Fix A pixels

On-arm F212N frames: SATURATED, without DO_NOT_USE, SCI below −5 ERR.

| tile | px | groups | frames |
|---|---|---|---|
| o105 | 209 | 49 | 25 |
| o118 | 317 | 49 | 24 |
| o130 | 351 | 62 | 35 |
| o138 | 194 | 37 | 21 |

## New features

Features of 50 MJy/sr or more in onvn or onvnn with no feature of the same kind of 50 or more within 3 px in onvf or onvfn, within 5 px of a vetoed row or a fix A pixel. All four are unmasked leftovers on fix A discs, where onvfn had a negative pit next to positive pixels of 39 to 60 MJy/sr; the model peak of 0 to 11 MJy/sr puts no catalogue star there. They are the positive pixels at the edge of a masked negative disc, which the leftover score now counts. They are the four leftovers that the fix A render at N = 5 adds, `fix_a_render.md`, section "New leftovers in the unmasked renders". None lies near a vetoed row, the nearest at 728 px, and none appears in the masked render. Values in MJy/sr. The unmasked leftover count rises by 4 at 50 MJy/sr and does not change at 100.

| tile | leftover px | residual peak | data / model peak | distance to the nearest fix A pixel, px | distance to the nearest vetoed row, px | onvfn min within 3 px | onvfn max within 3 px |
|---|---|---|---|---|---|---|---|
| o118 | (11211, 3724) | 56 | 57 / 11 | 1.3 | 1409.9 | −144 | 60 |
| o118 | (5386, 4474) | 55 | 21 / 0 | 0.7 | 1640.4 | −81 | 39 |
| o118 | (5517, 4544) | 53 | 22 / 2 | 0.1 | 1788.1 | −409 | 53 |
| o130 | (11111, 2045) | 51 | 52 / 2 | 1.1 | 728.4 | −90 | 55 |

## Craters cleared near fix A pixels

Unmasked craters of 50 MJy/sr or more in onvfn within 5 px of a fix A pixel with no crater of 50 or more within 3 px in onvnn.

| tile | craters |
|---|---|
| o105 | 10 |
| o118 | 20 |
| o130 | 23 |
| o138 | 9 |
| all | 62 |
