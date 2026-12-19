# Check of the o138 F212N vetoed row of flux_fit 134010

The snowball veto removes a satstar row of flux_fit 134010 on o138 F212N, mosaic (742, 2051), whose landing exposure is jw10678138001_02101_00004_nrca1; once the vetoed fits are left out of the per-frame model it keeps a shallower dip (`snowball_veto_run.md`, section "Remaining craters"). The check reads both exposures that cover the row: SCI, DQ and the per-frame merged-catalogue model with the vetoed fit, from the render onnm, and without it, from onvfn. Excess is defined in `snowball_row_vetting.md`; the veto threshold is 0.05 × 0.1 × flux_fit = 670, and a real star of flux_fit 134010 would give about 13401. The vetoed row, at mosaic (742, 2051), lies 0.198 arcsec from the m7 row of flux 258382; 0.147 arcsec, quoted in an earlier version of this folder, is the separation from that m7 row of the feature at (746, 2049), a dip of depth 71 MJy/sr in onvfn.

## Summary

| quantity | value |
|---|---|
| separation of the vetoed row from the m7 row of flux 258382, arcsec | 0.198 |
| offset of that m7 row from the vetoed row, px | 6.4 |
| veto threshold of the row | 670 |
| excess that a real star of flux_fit 134010 would give | 13401 |
| excess in the landing exposure 4, SCI | −130 |
| excess in the landing exposure 4, SCI minus vfn model | −695 |
| excess in exposure 5, SCI | 96 |
| excess in exposure 5, SCI minus vfn model | 15 |
| SATURATED px within 3 px of the row, exposure 4 | 17 |
| SATURATED px within 3 px of the row, exposure 5 | 0 |
| vetoed rows of the run, both bands | 301 |
| vetoed rows with a brighter row within 0.2 arcsec | 6 |
| of these, with a residual excess at or above the threshold in another exposure | 0 |

## Verdict

- In exposure 4 the row lands at detector (725.2, 2041.4) on the top edge of the detector. Rows 2041 to 2043 are NaN in SCI and flagged SATURATED and DO_NOT_USE over columns 715 to 735, next to the reference rows 2044 to 2047. The box of 31 × 21 px holds 72 SATURATED px: the stripe and the core of the neighbour at rows 2034 to 2036.
- In exposure 5 the same sky position lies 350 px from the edge, carries no SATURATED pixel within 3 px, and gives an excess of 96 on SCI and 15 after the model, which holds the neighbour, is subtracted.
- The neighbour of flux 258382 is SATURATED in both exposures, with 9 px each within 3 px, and stays in the catalogue with nmatch 2.
- The vetoed fit is neither a cosmic-ray snowball nor a real companion. It is a spurious satstar fit on the SATURATED stripe at the detector edge, 6.4 px above a real saturated star, and the veto removes it correctly.

The stamp sheet of the two exposures is `figures/o138_vetoed_row_stamps.png`, shown with its caption in the README section "Snowball veto run".

## Catalogue rows within 0.6 arcsec

m7 on: the m7 vetted catalogue of the run; satstar: the consolidated satstar catalogue. The row at 0.000 is the vetoed row.

| catalogue | separation, arcsec | flux | flags |
|---|---|---|---|
| m7 on | 0.198 | 258382 | nmatch=2, replaced_saturated=True, is_saturated=True |
| m7 on | 0.262 | 910 | nmatch=1, replaced_saturated=False, is_saturated=False |
| m7 on | 0.342 | 566 | nmatch=1, replaced_saturated=False, is_saturated=False |
| m7 on | 0.390 | 310 | nmatch=1, replaced_saturated=False, is_saturated=False |
| m7 on | 0.428 | 1319 | nmatch=1, replaced_saturated=False, is_saturated=False |
| m7 on | 0.481 | 334 | nmatch=1, replaced_saturated=False, is_saturated=False |
| m7 on | 0.498 | 526 | nmatch=2, replaced_saturated=False, is_saturated=False |
| m7 on | 0.501 | 265 | nmatch=1, replaced_saturated=False, is_saturated=False |
| m7 on | 0.545 | 355 | nmatch=2, replaced_saturated=False, is_saturated=False |
| m7 on | 0.552 | 417 | nmatch=1, replaced_saturated=False, is_saturated=False |
| m7 on | 0.553 | 396 | nmatch=1, replaced_saturated=False, is_saturated=False |
| m7 on | 0.574 | 239 | nmatch=1, replaced_saturated=False, is_saturated=False |
| satstar | 0.000 | 134010 | - |
| satstar | 0.198 | 258382 | - |

## Covering exposures

Excess columns: on SCI, on SCI minus the per-frame model of onvfn, and on SCI minus the model of onnm, which still holds the vetoed fit. The model maximum is the vfn model within 1.5 px.

| exposure | landing | SATURATED px r ≤ 3 / r ≤ 6 at row | JUMP_DET px r ≤ 3 / r ≤ 6 at row | SATURATED px r ≤ 3 at neighbour | SCI max r ≤ 1.5 at row / at neighbour | excess SCI | excess SCI minus vfn model | excess SCI minus nm model | vfn model max r ≤ 1.5 | threshold | expected excess of a real row (0.1 × flux) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| jw10678138001_02101_00004_nrca1 | yes | 17 / 37 | 0 / 0 | 9 | 102 / 29555 | −130 | −695 | −6275 | 730 | 670 | 13401 |
| jw10678138001_02101_00005_nrca1 | no | 0 / 4 | 0 / 1 | 9 | 152 / 30295 | 96 | 15 | 15 | 136 | 670 | 13401 |

## Positions in the covering exposures

Detector px. The offset of the neighbour and the centroid of the SATURATED pixels within 8 px are given from the vetoed row; the vfn residual range is within 3 px of the row.

| exposure | landing | vetoed row | neighbour offset | SATURATED centroid offset | vfn residual within 3 px, MJy/sr |
|---|---|---|---|---|---|
| jw10678138001_02101_00004_nrca1 | yes | (725.2, 2041.4) | (1.72, −6.15) | (0.53, −0.54) | −627 to 264 |
| jw10678138001_02101_00005_nrca1 | no | (734.5, 1693.9) | (1.73, −6.13) | (1.53, −5.86) | −6 to 38 |

## Vetoed rows with a brighter row within 0.2 arcsec

Over the 301 vetoed rows of the run, the rows with a brighter row of the m7 vetted or the consolidated satstar catalogue within 0.2 arcsec. For all six, the SCI excess in the other exposures and the excess on the vfn residual of the other exposures, with the neighbour model subtracted, lie below the threshold. An exclusion of rows with a bright neighbour would have kept the o138 stripe fit, and the evidence does not call for such a guard; there is no code change.

| tile band | vetoed rows | with a brighter row within 0.2 arcsec | rows: flux_fit, separation, neighbour flux and catalogue, veto excess over threshold, largest residual excess over the other exposures |
|---|---|---|---|
| o105 F212N | 96 | 2 | 36733, 0.183", 42349 satstar, 2/184, 3; 27583, 0.170", 33693 satstar, 3/138, 4 |
| o105 F480M | 6 | 0 | - |
| o118 F212N | 41 | 1 | 24058, 0.192", 44878 m7, 33/120, 10 |
| o118 F480M | 2 | 0 | - |
| o130 F212N | 58 | 1 | 6347, 0.181", 12143 m7, 24/32, 6 |
| o130 F480M | 3 | 0 | - |
| o138 F212N | 94 | 2 | 18183, 0.192", 24144 satstar, 15/91, 2; 134010, 0.198", 258382 satstar, 96/670, 15 |
| o138 F480M | 1 | 0 | - |
| all | 301 | 6 | none has a residual core excess at or above its threshold in another exposure |
