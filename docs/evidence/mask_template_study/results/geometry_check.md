# Geometry check of the detector-position mapping and of the frame average

Both checks use the o105 F480M tile and its unmasked render. The replay maps a sky offset from a satstar row to a detector offset in each input frame with the Jacobian of a quadratic fit of the satstar rows of that frame (the fitted detector position against the tangent-plane offset in arcsec), and it averages the frames with equal weights.

## Position prediction

One exposure (jw10678105001_02101_00001_nrcalong) with 438 satstar rows. For every row the detector offset to every other row between 3 and 80 det px away is predicted from the sky offset with the Jacobian at the first row, and compared with the fitted detector offset.

| pairs | rms error in x (det px) | rms error in y (det px) |
|---|---|---|
| 978 | 0.073 | 0.075 |

## Frame average without a template

The oracle replaces the template correction C of the closure test by the mean over the input frames of the per-frame residual at the mapped detector pixel, each minus the median of its own 30 to 40 px annulus around the host row. The oracle loads 12 input frames, and a star uses the frames in which its host row is found within 0.15 arcsec. The samples are 68 isolated consolidated rows with flux_fit of at least 3e5 (no other row within 45 mosaic px) at 8 azimuths and the radii of the table. The residual of the unmasked render e7nm (minus the median of its 30 to 40 px annulus) is regressed on the frame mean; a slope of 1 means that the frame average reproduces the mosaic residual.

| ring r (px) | n samples | corr | slope | rms e7nm | rms frame mean |
|---|---|---|---|---|---|
| 5.5 | 457 | +0.95 | +0.87 | 271 | 298 |
| 7.0 | 496 | +0.91 | +0.97 | 172 | 161 |
| 9.0 | 511 | +0.97 | +0.93 | 86 | 89 |
| 11.5 | 529 | +0.99 | +0.96 | 246 | 253 |
| 15.0 | 534 | +0.98 | +0.87 | 118 | 131 |
| 20.0 | 543 | +0.96 | +0.90 | 41 | 43 |

## Quadratic fit over the satstar rows of a frame

The quadratic fit of a frame is a polynomial of degree 2 in the two tangent-plane offsets (arcsec) of all the satstar rows of that frame with a finite fitted position, fitted to the fitted detector position (x and y separately) with three rounds of clipping at 3 times 1.4826 times the median distance from the fit (at least 0.3 det px). The table lists, per tile and band, the median over the input frames of the rms distance from the fit of the rows that remain after the clipping. The replay uses the Jacobian of this fit at the host row, and the first table above measures how well that Jacobian predicts the offset between two rows.

| tile | F212N rms (det px) | F480M rms (det px) |
|---|---|---|
| o105 | 0.11 | 0.55 |
| o118 | 0.11 | 0.48 |
| o130 | 0.11 | 0.52 |
| o138 | 0.11 | 0.53 |
