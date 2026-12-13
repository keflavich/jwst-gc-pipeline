# Residual cleanup for the 10678 NIRCam catalogs: summary of changes

This page summarizes the changes made between 2026-11-21 and 2026-12-13 to clean up the
merged-catalog residual images of the GC Treasury program (10678) in F212N and F480M. It says
what each change fixes, how it is switched on, and where its evidence is. The measurements
themselves are in `docs/evidence/production_recipe_2026_12/README.md`. Section numbers below
refer to that file. The switches are described in full in `SATURATED_PIXEL_HANDLING.md` and in
the pull request of each change.

## Goal

The residual image is the data mosaic minus every star the m7 catalog models
(`*_mergedcat_residual_i2d`). In a clean residual, the stars are gone and only noise, diffuse
emission and faint unmodelled sources remain. Two kinds of defect were counted:

- **Leftover star:** a star that is still in the residual, because the catalog has no row for it
  or a row far too faint. The count uses residual peaks above a threshold, in MJy/sr, where the
  residual keeps more than 0.7 of the data.
- **Crater:** a hole, where the model subtracts more light than the data hold. The count uses
  depths above a threshold where the depth is more than 0.3 of the model.

Section 3.1 gives the scoring rules.

## Where things stand on 2026-12-13

- All changes are on the branch `residual-recipe-integration`, PR #1451, which is a draft.
  They are on neither main nor a release. The maintainer plans to include this branch in the
  next release. Merging is the maintainer's decision.
- Every change is off by default. For 10678 in F212N and F480M, the cataloging recipe turns
  them on (see "How the changes are applied" below). Other fields are meant to run as main does;
  a switches-off run against main on tile o105 checked this.
- No production run has used the recipe yet. A rerun of the 10678 tiles is planned after the
  merge.

## Results in brief

On o079, a tile that took no part in choosing any value, the recipe was compared with the
production residual of 2026-11-08 (section 3.13):

| band | residual | leftovers ≥100 MJy/sr, production → recipe | craters ≥50 MJy/sr, production → recipe |
|---|---|---|---|
| F212N | masked | 250 → 19 | 433 → 3 |
| F212N | unmasked | 250 → 60 | 433 → 53 |
| F480M | masked | 220 → 7 | 79 → 0 |
| F480M | unmasked | 220 → 147 | 79 → 40 |

- The box-by-box scan at 100 MJy/sr found no leftover or crater in the recipe residual where
  production had none nearby (section 3.13).
- The masked residual blanks the areas around saturated stars (see "Residual footprint mask"
  below). On o079 it blanks 11.92 % of the F212N data pixels and 14.65 % of the F480M ones.
- The unmasked residual shows what the fits achieve on their own. In F212N they remove most
  leftovers and craters. In F480M, most remaining leftovers sit at saturated stars, where the
  saturated-star models leave light.
- Four of the tuning tiles (o105, o118, o130, o138) give the same picture: masked F212N leftovers
  ≥100 MJy/sr fall 702 → 79, and masked F480M ones 518 → 17, against production (section 3.2).

## The changes

The changes fall into five groups. The first four change the catalog, the rendered models or
the pixels that enter the mosaic, so they improve the products themselves. The fifth only
blanks parts of the residual image. The section after them says how the settings are applied.

### 1. Saturated-star fits

Saturated stars are fitted on their unsaturated wings (the "satstar" fit). The merge then
writes those fits into the catalog, replacing the ordinary fit of the same star.

| problem | change | switch and recipe value | PR |
|---|---|---|---|
| Bright stars clipped by the detector edge stopped fitting too early or hit a position bound | Raise the iteration cap; widen the position bound near the edge | `SATSTAR_FITTER_MAXITERS=1000`, `SATSTAR_EDGE_POS_BOUND=12` | #1371 |
| The sidelobe test rejects bright stars whose model misses by a few percent, leaving the whole star | Mark such rejected fits so that the residual mask can cover them | `SATSTAR_SIDELOBE_MASK_FRAC_MIN=0.5` | #1369, on #1368 |
| A cosmic-ray "snowball" in one exposure is fitted as a bright saturated star, and the other exposures then subtract light that is not there | Veto a satstar row seen in one exposure when the other exposures covering it do not see it | `SATSTAR_SNOWBALL_VETO_FRAC=0.05` | #1410, #1411 |
| A satstar fitted in one exposure overwrote a star measured in many exposures | Keep the well-measured star and add the satstar as its own row | `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD=1` | #1414 |
| The second matching pass of the merge overwrote a real neighbour with the saturated star | Skip that pairing when the neighbour carries a large fraction of the saturated star's flux | `SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN=0.2` | #1360 |
| When a duplicate satstar row was dropped, the star it had overwritten was lost too | Restore the overwritten row | `SATSTAR_DAO_RESTORE_FRAC_MIN=0.8` | #1362 |

### 2. Stars missing from the m7 catalog

m7 fits only the positions in its seed list. A star that never enters the list is never fitted
and stays whole in the residual.

| problem | change | switch and recipe value | PR |
|---|---|---|---|
| Bright stars with an irregular shape in the detection image fell outside the roundness limits | A wider roundness window for bright detections, with tests that reject noise and structure and a floor set per band; seeds of this window within 3 px of a saturated star are dropped | `--manual-seed-round-bright-max=1.5`, `--manual-seed-round-bright-snr-min=F212N=30,F480M=100`, `--manual-seed-round-bright-frac-min=F212N=0.7,F480M=0.7`, `--manual-seed-round-bright-satstar-excl-px=3` | #1376, #1413 |
| A star within 2.5 FWHM of a much brighter star was dropped from the seed list | Keep it when its own signal-to-noise reaches the floor and every brighter star near it is unsaturated and at least 1.5 FWHM away | `--manual-m7-seed-own-band-companion-keep-snr=F212N=40,F480M=0`, `--manual-m7-seed-own-band-companion-keep-fwhm=1.5` | #1377 |
| A star found in another band was missing from F212N | Seed F212N from the other band's catalog where the F212N image shows a peak | `--manual-m7-seed-crossband-forced-det-min=F212N=100` | #1420 |
| The duplicate check after the fit kept a negative-flux fit and dropped the real star | Keep the positive-flux row | `DAOPHOT_DEDUP_NONPOSITIVE=1` | #1366 |
| The near-saturation filter kept or dropped a star depending on how its position rounded to a pixel | Measure the distance from the exact fitted position | `NEARSAT_CONTINUOUS_DIST=1` | #1394 |

The F212N keep floor was lowered from 50 to 40 on 2026-12-11 (section 3.11).

### 3. Merging the exposures into one catalog

Each exposure is fitted separately, and the merge combines the rows of one star from all
exposures into one row.

| problem | change | switch and recipe value | PR |
|---|---|---|---|
| A bright star next to a fainter one was absorbed into the fainter star's merged row | Let the brighter star start its own row when it is at least 3 times brighter | `MERGE_PAIR_RESCUE_RATIO=3`, `MERGE_PAIR_RESCUE_FLUX_MIN=500` | #1365 |
| Two stars that one exposure resolves became one merged row | Give the second star its own row when at least 2 exposures see it | `MERGE_SAME_FRAME_SPLIT=1`, `MERGE_SAME_FRAME_SPLIT_NMATCH_MIN=2` | #1456 |
| A fit that used under half of its fitting box pulled the star's average flux off | Leave such fits out of the average when they disagree with the other exposures | `MERGE_PARTIAL_BOX_FRAC_MIN=0.5`, `MERGE_PARTIAL_BOX_ZMAX=3` | #1395 |

The same-frame split was added on 2026-12-12 (section 3.12).

### 4. Bad pixels and over-subtraction in the residual render

These act when the per-exposure residuals are combined into the residual mosaic. The masks set
bad pixels to "do not use" in each exposure, so the other exposures fill those pixels.

| problem | change | switch and recipe value | PR |
|---|---|---|---|
| A saturated cosmic-ray core in one exposure stayed in the mosaic | Mask a saturated core that the other exposures covering it do not show | `SINGLE_EXPOSURE_EVENT_MASK=1` | #1360 |
| The same kind of event, unsaturated or where only one exposure covers the sky | Find it from the two integrations of the exposure, which disagree for a cosmic ray | `SINGLE_EXPOSURE_EVENT_RAMP=1` | #1367 |
| Strongly negative pixels made craters | Mask pixels far below zero | `NEGATIVE_PIXEL_MASK_NSIGMA=50` | #1360 |
| Cosmic-ray snowballs that are saturated and negative were skipped by that mask and made F212N craters | Include saturated pixels far below zero, in F212N | `NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA=5`, `NEGATIVE_PIXEL_MASK_SATURATED_FILTERS=F212N` | #1408 |
| Isolated one-pixel spikes made small leftovers | Mask them, also when one neighbouring pixel is unusable | `POSITIVE_SPIKE_MASK_MIN_EXCESS=300`, `POSITIVE_SPIKE_MASK_MAX_UNUSABLE=1` | #1374, #1392 |
| Hot pixels of the long-wave detectors | A fixed, versioned list of detector pixels, used in F480M | `STATIC_HOT_PIXEL_MASK=v1` | #1419 |
| A star rendered at a flux that one exposure's data do not support left a crater in that exposure | Lower the rendered flux in that exposure to what the data hold | `MERGE_ROW_RESID_SUPPORT_MIN=0.3` | #1360 |

### 5. Residual footprint mask

The models of the brightest saturated stars are least accurate in the core and out to about
20 pixels. Close to these stars the residual keeps pits, rings and partial leftovers that the
changes above do not remove. The footprint mask sets those areas to NaN in the residual image.
It changes no catalog and no data mosaic: it hides the areas. That is why the results are
given for both the masked and the unmasked residual.

| what is blanked | switch and recipe value | PR |
|---|---|---|
| A disc around each saturated star, with a radius of 4 (F212N) or 3 (F480M) times the radius of its saturated area, plus 2 px | `MERGEDCAT_FOOTPRINT_MASK_KFAC=F212N=4,F480M=3`, `MERGEDCAT_FOOTPRINT_MASK_MARGIN_PX=2` | #1361, #1406 |
| A wider disc around the brightest saturated stars, in two tiers | `MERGEDCAT_FOOTPRINT_MASK_RING_FLUX_MIN=1e6`, `MERGEDCAT_FOOTPRINT_MASK_RING_RADIUS_PX=25`, `MERGEDCAT_FOOTPRINT_MASK_RING2_FLUX_MIN=3e4`, `MERGEDCAT_FOOTPRINT_MASK_RING2_RADIUS_PX=8` | #1364, #1375 |
| Saturated stars whose fit was rejected and that nothing models | `MERGEDCAT_FOOTPRINT_MASK_REJECTED=1`; in F212N also `MERGEDCAT_FOOTPRINT_MASK_UNFIT_REJECTED=F212N=1,F480M=0` with `MERGEDCAT_FOOTPRINT_MASK_UNFIT_REJECTED_FLUX_MIN=5000` and `MERGEDCAT_FOOTPRINT_MASK_UNFIT_REJECTED_RADIUS_ARCSEC=0.47` | #1370, #1418 |
| A band of 4 px around every saturated pixel of the exposures | `MERGEDCAT_FOOTPRINT_MASK_DQSAT_PX=4` | #1372 |
| A band of 8 px along the edge of the data | `MERGEDCAT_FOOTPRINT_MASK_EDGE_PX=8` | #1373 |

Rows removed by the snowball veto leave no disc (#1411). On the four tuning tiles the mask
blanks 4.5 to 15.6 % of the data pixels per tile and band (section 3.2).

## How the changes are applied

- **Recipe.** `jwst_gc_pipeline/recipes/gc_treasury_nircam_residual.yaml` holds 43 environment
  settings and 11 command-line options: every value above, plus seven settings and four options
  that were already on main before this work. Those are `SATSTAR_OPTIN_FILTERS=F480M`,
  `SATSTAR_ZF_KEEP_FINITE=1`, `SATSTAR_OBS_PK_FROM_CRF=1`, `SATSTAR_QFIT_LOCAL_GATE=1`,
  `DAOPHOT_HANDOFF_FILTERS=F480M`, `DAOPHOT_HANDOFF_PEAK_MIN_AREA=50`,
  `DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM=1.5`, `--manual-ext-star-prom-robust-min=-1`,
  `--residual-bg-median-size=0`, `--residual-bg-satstar-mask-fwhm=3.75` and
  `--manual-seed-round-loose-max=-1` (evidence README, sections 1.1 and 1.2).
  `jwst_gc_pipeline/fields.yaml`
  names it for 10678 NIRCam. Cataloging applies it by itself at m7 and m8 for F212N and F480M,
  and logs one line when it does. A value set by hand keeps its value, and
  `GC_CATALOG_RECIPE=off` turns the recipe off. `docs/CATALOG_RECIPES.md` describes the
  mechanism.
- **Provenance.** The catalog provenance sidecar records the switches that were set and the
  command line (#1450). Before this, two catalogs built by the same release with different
  switches had identical provenance.
- **Parallel runs.** In a fan-out, two tasks could fit the same exposure, and which result was
  kept depended on timing. #1458 gives each exposure to one task. It is a separate PR and is not
  part of #1451.

## Tried, then left out

- **Waiving the sidelobe test** (#1368, `SATSTAR_SIDELOBE_FRAC_MIN`): a waived fit leaves an
  over-subtracted ring. It stays unset; its code stays because #1369 builds on it.
- **Implied-peak gate scale for the hybrid PSF** (#1393): kept as a draft, outside the recipe.
- **Far-companion exemption next to saturated stars** (#1407): not adopted.
- **A seed window around saturated stars** (#1412): it found its target stars, but most of the
  rows it added were not confirmed in an independent visit. It stays off.
- **Residual templates in detector coordinates** (#1397): subtracting a scaled average residual
  of saturated stars resolved few of the leftovers and a small share of the craters. Negative
  result.
- **A mask rule for collapsed satstar fits**: tested and left out (section 4).

## Known limits and side effects

- The masked counts include the blanked area. The unmasked counts measure the fits alone.
- In the unmasked F480M residual, most remaining leftovers sit at saturated stars.
- Around saturated stars, the unmasked residual has deeper negative areas than the November
  production residual, on o079 and on o105. Nearly all of them lie inside the masked area, and
  the residual level elsewhere is unchanged (section 3.13).
- The pair rescue uses a fixed brightness ratio of 3, so a star near that ratio can come out
  differently in two runs (section 3.12). The same-frame split keeps the one known case.
- The whole recipe loses two faint catalog rows on the tuning tiles: an F212N row attributed to
  guard A (#1414) and an F480M row attributed to the bright-seed fraction floor (#1413). Both
  leave residual peaks below the leftover threshold (section 3.10, "Known side effects").
- Section 4 lists the remaining sites that were examined and accepted.
- The recipe was tested on six tiles. Only o079 was compared with production as a tile outside
  the tuning set.

## Evidence

- `docs/evidence/production_recipe_2026_12/README.md`: the recipe, the merge order, every run
  and its counts, the accepted sites and the decisions.
- Earlier evidence PRs: #1380 (mask size study), #1383 (end-to-end test on o045), #1387 and
  #1396 (end-to-end tests on four tiles), #1397 (template study), #1409 (stars hidden by the
  mask that no catalog row explains).
- The pull request of each change gives its own tests and measurements.
