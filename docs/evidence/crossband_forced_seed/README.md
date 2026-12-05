# m7 seed: cross-band forced seed (F480M m6 rows seed F212N)

After the 2026-12 recipe, a set of stars stays whole in the masked F212N m7
residual although nothing near them is saturated or crowded: no row of the F212N
m7 seed lies within one FWHM, so the m7 fit never models them.  In five GC
Treasury (10678) tiles (o045, o105, o118, o130, o138) there are 53 such F212N
sites with a masked-residual peak of at least 100 MJy/sr (and one at F480M).  The
site list with its classes is `results/classes2.json` (class `J_`; 154 sites of
all classes).  Most of these stars are in the F480M catalog.

This branch adds an **opt-in** cross-band forced seed to the m7 own-band seed
(`--manual-m7-seed-crossband-forced-det-min`, default 0 = off; tested value
`F212N=100`).  The rule and its gates are described in
[PHOTOMETRY_PIPELINE.md](../../../PHOTOMETRY_PIPELINE.md) next to the other seed
options; the code is `_crossband_forced_seeds` in
`jwst_gc_pipeline/photometry/cataloging.py`.

## Source catalog: m6, because m7 of the other band does not exist yet

Both bands build their m7 seeds at the start of the m7 phase, before either band
fits, so the F480M m7 catalog cannot feed the F212N m7 seed.  The forced seed reads
the other bands' **m6** vetted catalogs (the inputs `crossband_seed_inputs` already
lists).  Offline, at a detection floor of 100 MJy/sr and with no other gate, the
m6 rows reach 40 of the class-J sites and the m7 rows 41
(`results/xseed_tab.txt`, rows `m6 det>=100 none` and `m7 det>=100 none`).

## Candidates and gates (offline, e9 products)

A candidate is an F480M m6 vetted row with no row of the final F212N i2d seed
within one F212N FWHM (2.341 px) and a 3×3 maximum of the F212N detection image
(the m6 residual i2d minus its smoothed background) of at least the floor.
`rmask` (the masked e9 F212N render is NaN at the candidate) is the truth for
"inside the masks"; a candidate inside the masks is a seed that adds a fit the
score never sees.  `scripts/xseed_offline.py` writes the candidates and
`scripts/xseed_tab.py` the gate table.

| floor | candidates | inside the render masks | outside | sites hit |
|---|---|---|---|---|
| 100 | 129 | 78 | 51 | 43: 40 J, 1 B1, 1 G, 1 I |
| 50 | 742 | 294 | 448 | 48: 43 J, 1 B1, 2 G, 2 I |

At a floor of 50 the 397 extra candidates outside the masks reach 3 more J sites,
so the tested floor is 100.

## Predicting the masks at seed time

The footprint discs of the render come from the consolidated satstar catalog of
the run (KFAC 4 × √(sat_area/π) native pixels + 2 mosaic pixels, at least 8 px
from `flux_fit` 3×10⁴ and 25 px from 10⁶), which does not exist when the m7 seed
is built.  The forced seed predicts each disc from the flux of the saturated rows
(`replaced_saturated` or `is_saturated`) of the band's own m6 vetted catalog.  A
log-log least-squares fit of KFAC 4 × √(sat_area/π) (in 0.0315″ mosaic pixels)
against `flux_fit` over the 33361 rows of the five F212N consolidated satstar
catalogs with positive `sat_area` and `flux_fit` gives radius = 1.583 ×
flux^0.186 px, with a log10 scatter of 0.057 dex (`results/xseed_proxy_combo.json`,
`scripts/xseed_proxy_combo.py`).  The 2-px margin and the two tiers are added as
in the render; the 8-px tier never binds (the power law gives 12.8 px at 3×10⁴),
the 25-px tier does (22.7 px at 10⁶).

| floor | predicted disc: candidates kept | kept but inside the render masks | outside the masks but cut | J sites cut |
|---|---|---|---|---|
| 100 | 61 | 10 | 0 | 0 |
| 50 | 477 | 32 | 3 | 0 |

The hole gate (4 px from a hole of ≥ 20 masked pixels, the bright window's rule)
removes no candidate at either floor on these data.  Scaling the predicted radius
up by 1.26 cuts 3 J sites at a floor of 100, so the fit is used unscaled.  An
unsubtracted-fraction gate (`frac` ≥ 0.7, the bright window's test) on top of the
disc removes 4 of the 10 rows inside the masks and 2 of the rows outside them; it is
not part of the rule.

## Per tile (floor 100, predicted disc and hole gate)

`results/xseed_pertile.txt`, `scripts/xseed_pertile.py`; unique sites:
`results/xseed_unique.json`, `scripts/xseed_unique.py`.

| tile | rows kept | inside the render masks | class-J sites reached / F212N class-J sites | other sites reached |
|---|---|---|---|---|
| o045 | 37 | 6 | 23 / 32 | 1 B1, 1 G |
| o105 | 13 | 1 | 9 / 13 | — |
| o118 | 3 | 0 | 2 / 2 | 1 I |
| o130 | 2 | 2 | 0 / 0 | — |
| o138 | 6 | 1 | 6 / 6 | — |
| total | 61 | 10 | 40 / 53 | 3 |

Each kept row that reaches a site reaches a different one (40 unique class-J
sites; the one-FWHM dedup of the code leaves all 61 rows).  Of the 51 rows outside
the render masks, 42 reach a site; one site is reached by a row inside the masks.
The 9 rows outside the masks that reach no site have a masked-residual 3×3 maximum
of 7 to 314 MJy/sr (`scripts/xseed_nonhit.py`); 4 of them are at or above
100 MJy/sr with no site within one FWHM.  These were not traced further.

## What is not measured here

The numbers above count candidate seeds against a site list; they do not show
that the m7 fit of a forced seed clears the residual, how the new rows change the
fits of their neighbours, or how the rows score.  A one-tile A/B (o105, e9 recipe
plus `F212N=100`) is the next step.  The rule has not been applied to F480M: the
disc prediction is fitted for F212N only, and a positive value for another band
stops the run.

## Reproducing

The scripts read the e9 A/B products (the opt arm of each tile under the
`gc-treasury` tree of that run) and the classified site list; the paths are set at
the top of each script.  Run them with the pipeline environment's Python in this
order: `xseed_offline.py`, `xseed_tab.py`, `xseed_proxy_combo.py`,
`xseed_pertile.py`, `xseed_unique.py`.
