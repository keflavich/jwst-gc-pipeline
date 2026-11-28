# Mask-template study: a flux-scaled residual template against the footprint masks

The footprint mask of the e7 recipe hides the residual of bright saturated stars at render time. This folder holds a read-only study of the four-tile products of the e7 run (PR #1396; tiles o105, o118, o130 and o138 of the gc-treasury program 10678, F212N and F480M). The study asks whether a model of that residual could take over part of the job, so that the mask could be smaller. The first part builds a template of the residual around satstar rows from isolated stars, tests it on held-out stars, and replays it at the events that the mask hides. The second part renders the F480M mosaics again with a smaller mask radius. No pipeline code changes. The tables are copies of lines of the files in `results/`, the figures are in `figures/`, and the scripts that made them are not committed.

## Result

- **The template does not take over a mask component.** At the 130 F212N leftovers and the 307 F212N craters that the e7 mask hides, the template brings 2 leftovers and 46 craters below the scan threshold, and 45 of those craters belong to a host star of flux_fit 1e6 or more at 15 to 40 px. At the 248 F480M leftovers and the 26 F480M craters it resolves 1 of the leftovers and 0 of the craters, and it deepens 3 craters to more than 125 % of their depth. The section "Replay at the hidden events" defines the terms.
- **The held-out variance removal reaches 70 % in one of 31 cells.** The cell is the F212N flux bin 1e6 to 3e6 at 0 to 5 px (72 %). The same flux bin removes 72 / 46 / 34 / 2 % in the annulus groups 0-5, 5-10, 10-20 and 20-40 px, and the flux bin above 3e6 removes 39 / 21 / 4 / 37 %. Below 1e6 the largest F212N value is 31 % and the other cells of that range are 12 % or less. In F480M the largest value is 24 %. The section "Hold-out variance removal" has the tables.
- **No radius range passes both criteria.** Of the 16 combinations of band, template (2-D or radial) and flux bin, none has an annulus group with a variance removal of 70 % or more in which every populated pixel fraction (excess pixels at +500 MJy/sr or more, dip pixels at −500 MJy/sr or less) is cleared by 70 % or more. The F212N cell with the largest variance removal for the 2-D template, flux 1e6 to 3e6 at 0 to 2 px, shows 75 / -563 (645) / 52 (9520) (variance removed % / excess pixels cleared % with the count before / dip pixels cleared % with the count before): the correction removes 75 % of the variance and multiplies the number of excess pixels by 6.63.
- **Lowering K in F212N lets events through that the template does not resolve.** K = 3 saves 1.4 to 4.7 % of a tile and lets 7 leftovers and 21 craters reappear, of which the template resolves 0 and 1. K = 2 saves 2.3 to 8.1 % and lets 18 leftovers and 35 craters reappear (template: 0 and 3). In F480M the same accounting gives 0 leftovers and 0 craters at K = 3, and 0 leftovers and 1 crater at K = 2, because the DQ_SAT dilation also covers 232 of the 248 hidden leftovers and 24 of the 26 hidden craters.
- **The F480M render test lists 17 / 17 / 18 leftovers of at least 100 MJy/sr and 0 / 1 / 3 craters deeper than 50 MJy/sr at K = 4 / 3 / 2.** The four F480M mosaics were rendered again with K = 3 and K = 2 from the same catalogs. K = 3 saves 7.75 / 3.62 / 2.47 / 3.20 percentage points of the tile and K = 2 saves 14.03 / 6.40 / 4.32 / 5.62 (o105 / o118 / o130 / o138). The accounting above predicted 0 leftovers and 0 craters at K = 3 and 0 leftovers and 1 crater at K = 2, so the render differs from it by 0 leftovers and 1 crater at K = 3 and by 1 leftover and 2 craters at K = 2. Counting leftovers of at least 50 MJy/sr, the render adds 8 leftovers (peaks of 50 to 84 MJy/sr) at K = 3 and 21 (peaks of 50 to 118 MJy/sr) at K = 2.
- **57 hidden F212N craters have no satstar row within K = 4.** The DQ_SAT dilation is the only emulated component that covers them (median depth 103 MJy/sr). A further 16 hidden F212N leftovers and 16 hidden F480M leftovers are of the class NOT_IN_M7_CATALOG. This study does not examine why these events have no row (section "Hidden events without a satstar row within K = 4").

## How the counts are made

The residual mosaic of a tile is its data mosaic minus the model mosaic of the merged-catalog rows. This folder uses two renders of it, both made from the catalogs of the opt arm of the e7 run: `e7nm`, the render without the footprint mask, and `e7fin`, the render with the mask of the e7 recipe. The opt arm has every opt-in switch of the four-tile run (#1387) on, plus the spike finder that tolerates one unusable neighbour (#1392), the near-saturation filter that measures the distance from the unrounded fitted position (#1394), the exclusion of partial-fit-box rows from the per-frame averages (#1395) and a keep radius of 1.5 FWHM in the far-companion exemption of the m7 seed (#1377). The mask acts at render time only. A mosaic pixel is 0.0312 arcsec in F212N and 0.0629 arcsec in F480M, which equals the native pixel of the detectors (0.031 and 0.063 arcsec), so a distance in mosaic pixels and a distance in native detector pixels (det px) agree to first order.

- **Local background and noise.** The median and 1.4826 times the median absolute deviation of blocks of 64 px (F212N) and 32 px (F480M) of the residual mosaic.
- **Peaks.** The local maxima of the background-subtracted residual after a Gaussian smoothing with sigma = max(FWHM / 2.355, 0.7 px). A peak is the maximum of a box of side 2 FWHM (rounded, at least 5 px and odd) and exceeds max(25 sigma, 20) MJy/sr. The peak value is the 3 × 3 maximum. The FWHM is 0.072 arcsec in F212N and 0.164 arcsec in F480M.
- **Whole-star leftover.** A peak whose residual is above 0.7 times the data peak (the 3 × 3 maximum of the data minus the block background) and above 50 MJy/sr. The tables count leftovers at 50, 100, 200, 500 and 1000 MJy/sr.
- **m7 rows.** m7 is the stage of the merged module that fits the sources of each exposure (the per-frame fits) and then merges the fits of a tile into one catalog (the finalize job). A raw m7 row is a row of that merged catalog before the vetting step of the finalize job, and a vetted m7 row is a row after it.
- **Class of a leftover** (first match). SATSTAR_NEAR: a consolidated satstar fit within 1.0 arcsec. VETTED_BUT_UNSUBTRACTED: a vetted m7 row within max(1 FWHM, 0.06 arcsec). VETTED_OUT: a raw m7 row within that radius. NOT_IN_M7_CATALOG: none of these.
- **Big crater.** A local minimum below −max(25 sigma, 20) MJy/sr whose depth, the 3 × 3 maximum of the negative background-subtracted residual, is above 50 MJy/sr and above 0.3 times the model peak (the 3 × 3 maximum of the model mosaic). The tables count craters at 50, 200 and 500 MJy/sr.
- **Matching radius.** 0.094 arcsec for both bands, which is 3 px of 0.031223 arcsec and 1.5 F480M mosaic pixels.
- **Hidden event.** A leftover with a peak of at least 100 MJy/sr, or a crater deeper than 50 MJy/sr, that `e7nm` lists and `e7fin` does not list within the matching radius. An event that `e7fin` lists as well persists. A listing close to a threshold can flip with a small change of the block statistics or of the NaN pattern of a render, so a hidden event is not always hidden by the footprint of the mask alone.
- **Satstar row.** A row of the satstar catalog, which holds the PSF fits of saturated stars. flux_fit is the fitted flux, and r_sat = sqrt(sat_area / π) is the radius of a circle with the saturated area of the row. A consolidated satstar row is the row that the merge of the per-frame catalogs gives for one star of a tile.

### The mask recipe

The recipe of the e7 run is the same for both bands:

- **K discs.** A disc of radius K × r_sat + 2 px around every consolidated satstar row with a saturated area, with K = KFAC = 4 (the 2 px are the margin).
- **Ring tier 1.** A disc of 25 px around rows with flux_fit of at least 1e6. **Ring tier 2.** A disc of 8 px around rows with flux_fit of at least 3e4. The two tiers are the components R1 and R2 of the tables.
- **Rejected-satstar footprints.** The saturated footprints of satstar fits that the fitter rejected.
- **DQ_SAT dilation.** The DQ_SAT pixels of the input frames, dilated by 4 px (components of at least 4 px). The component is D in the tables.
- **Edge band.** A band of 8 px along the edge of the footprint of the mosaic. The component is E in the tables.

The study rebuilds the mask from the catalogs and the saturated-pixel masks (an emulation). The emulation does not model the rejected-satstar footprints, so the true mask hides some pixels that the emulation does not explain; the area tables list their number.

## Mask area and hidden events

### Area of the mask components

For each band the first table lists, per tile, the share of the finite pixels of `e7nm` that the true mask hides, the pixels of the true mask that the emulation does not explain, and the share that each component hides when it acts alone. The second table lists the share that a component hides beyond all the others. The third table lists the area of the whole mask when K changes, and how many of the hidden events stay hidden.

The true mask hides 13.78 / 5.46 / 4.54 / 7.81 % of the finite pixels of o105 / o118 / o130 / o138 in F212N and 23.33 / 11.43 / 8.36 / 10.19 % in F480M. The second table lists, per tile, the share of the finite pixels that only one component hides. At K = 4 the K discs hide 2.83 to 9.96 % of the finite pixels of an F212N tile and 5.07 to 16.62 % of an F480M tile that no other component hides (the range over the four tiles). The same shares are 0.007 to 0.023 % (F212N) and 0.000 % (F480M) for ring tier 1, 0.000 % and 0.000 % for ring tier 2, 0.45 to 0.48 % and 0.88 to 0.97 % for the edge band, and 0.24 to 0.29 % and 1.01 to 1.26 % for the DQ_SAT dilation.

#### F212N

| tile | finite px | masked (true) % | unexplained px (true not emulated) | K discs only % | ring tier 1 % | ring tier 2 % | DQ_SAT dil. % | edge band % |
|---|---|---|---|---|---|---|---|---|
| o105 | 51825276 | 13.78 | 0 | 13.07 | 0.89 | 2.25 | 0.61 | 0.49 |
| o118 | 51826855 | 5.46 | 0 | 4.69 | 0.36 | 0.78 | 0.43 | 0.49 |
| o130 | 51826691 | 4.54 | 1470 | 3.76 | 0.26 | 0.66 | 0.42 | 0.49 |
| o138 | 51827559 | 7.81 | 0 | 7.06 | 0.70 | 1.40 | 0.52 | 0.49 |

| tile | K=4 discs | ring tier 1 | ring tier 2 | edge band | DQ_SAT dilation | union |
|---|---|---|---|---|---|---|
| o105 | 9.96 | 0.021 | 0.000 | 0.45 | 0.24 | 13.78 |
| o118 | 3.57 | 0.009 | 0.000 | 0.48 | 0.28 | 5.46 |
| o130 | 2.83 | 0.007 | 0.000 | 0.48 | 0.29 | 4.54 |
| o138 | 4.99 | 0.023 | 0.000 | 0.47 | 0.25 | 7.81 |

| K | area o105 / o118 / o130 / o138 | leftovers >=100 still hidden (of 130) | craters >=50 still hidden (of 307) |
|---|---|---|---|
| 0 | 3.82 / 1.89 / 1.71 / 2.81 | 88 | 256 |
| 1 | 4.41 / 2.07 / 1.86 / 2.99 | 94 | 256 |
| 2 | 5.69 / 2.51 / 2.19 / 3.49 | 109 | 272 |
| 3 | 9.12 / 3.74 / 3.17 / 5.25 | 120 | 286 |
| 4 | 13.78 / 5.46 / 4.54 / 7.81 | 127 | 307 |

#### F480M

| tile | finite px | masked (true) % | unexplained px (true not emulated) | K discs only % | ring tier 1 % | ring tier 2 % | DQ_SAT dil. % | edge band % |
|---|---|---|---|---|---|---|---|---|
| o105 | 12464790 | 23.33 | 1208 | 21.17 | 0.79 | 1.84 | 5.30 | 1.01 |
| o118 | 12470717 | 11.43 | 5 | 9.37 | 0.16 | 0.83 | 2.75 | 1.01 |
| o130 | 12472741 | 8.36 | 365 | 6.36 | 0.11 | 0.64 | 2.23 | 1.01 |
| o138 | 12472006 | 10.19 | 2454 | 8.18 | 0.15 | 0.74 | 2.46 | 1.01 |

| tile | K=4 discs | ring tier 1 | ring tier 2 | edge band | DQ_SAT dilation | union |
|---|---|---|---|---|---|---|
| o105 | 16.62 | 0.000 | 0.000 | 0.88 | 1.26 | 23.32 |
| o118 | 7.61 | 0.000 | 0.000 | 0.93 | 1.11 | 11.43 |
| o130 | 5.07 | 0.000 | 0.000 | 0.95 | 1.04 | 8.36 |
| o138 | 6.62 | 0.000 | 0.000 | 0.97 | 1.01 | 10.17 |

| K | area o105 / o118 / o130 / o138 | leftovers >=100 still hidden (of 248) | craters >=50 still hidden (of 26) |
|---|---|---|---|
| 0 | 6.70 / 3.81 / 3.29 / 3.55 | 245 | 25 |
| 1 | 6.70 / 3.81 / 3.29 / 3.55 | 245 | 25 |
| 2 | 9.30 / 5.02 / 4.04 / 4.56 | 248 | 25 |
| 3 | 15.57 / 7.81 / 5.89 / 6.97 | 248 | 26 |
| 4 | 23.32 / 11.43 / 8.36 / 10.17 | 248 | 26 |

### Hidden events

The e7 mask hides 130 of the 201 F212N leftovers of at least 100 MJy/sr and 307 of the 322 F212N craters of `e7nm`. In F480M the numbers are 248 of 265 leftovers and 26 of 26 craters. The tables below list each hidden event by k_needed and by the flux_fit of its host. k_needed is the smallest K whose disc covers the peak pixel of the event: (separation − 2 px) / r_sat, with the separation to a consolidated satstar row and r_sat in mosaic pixels, minimised over the rows with a saturated area. The host is the row that gives the minimum. An event with k_needed of 4 or less lies inside the K = 4 disc of its host. An event with k_needed above 4, or without a host, is covered by another component of the mask. The column "all" is the number of events in the row.

![Hidden events by smallest K and host flux_fit](figures/A_hidden_hist.png)

*Hidden events by the smallest K that covers them (the axis label KFAC is the K of this README), stacked by the flux_fit of the host (four tiles). The panels are the F212N leftovers (top left), the F480M leftovers (top right), the F212N craters (bottom left) and the F480M craters (bottom right). The legend lists the host flux_fit bins below 3e4, 3e4 to 1e5, 1e5 to 3e5, 3e5 to 1e6, 1e6 to 3e6 and 3e6 or more. The bins are 0.5 wide up to K = 6, then 6 to 8, 8 to 12, 12 to 20 and 20 to 50, drawn with equal widths; events without a host or with k_needed above 50 are not drawn. The dashed line marks K = 4, the e7 recipe.*

#### F212N leftovers

| host flux_fit \ k_needed | <=1 | 1-2 | 2-3 | 3-4 | >4 / none | all |
|---|---|---|---|---|---|---|
| <3e4 | 8 | 10 | 3 | 0 | 17 | 38 |
| 3e4-1e5 | 11 | 13 | 3 | 1 | 3 | 31 |
| 1e5-3e5 | 1 | 12 | 2 | 2 | 3 | 20 |
| 3e5-1e6 | 8 | 6 | 4 | 2 | 3 | 23 |
| 1e6-3e6 | 0 | 1 | 0 | 0 | 0 | 1 |
| >=3e6 | 4 | 5 | 3 | 3 | 2 | 17 |
| all | 32 | 47 | 15 | 8 | 28 | 130 |

Hidden events with a K<=4 host: 102 of 130; median host flux_fit 1.45e+05; median r_sat 3.6 native px; median separation 7.0 mosaic px = 1.92 r_sat; median covering frames 2; median n_frames_fit of host 2.

Class of the hidden leftovers (classes as defined in the README of this folder): SATSTAR_NEAR: 106, NOT_IN_M7_CATALOG: 16, VETTED_BUT_UNSUBTRACTED: 5, VETTED_OUT: 3

#### F212N craters

| host flux_fit \ k_needed | <=1 | 1-2 | 2-3 | 3-4 | >4 / none | all |
|---|---|---|---|---|---|---|
| <3e4 | 27 | 1 | 0 | 0 | 13 | 41 |
| 3e4-1e5 | 14 | 1 | 2 | 0 | 21 | 38 |
| 1e5-3e5 | 6 | 1 | 0 | 0 | 7 | 14 |
| 3e5-1e6 | 3 | 4 | 2 | 2 | 7 | 18 |
| 1e6-3e6 | 0 | 19 | 24 | 1 | 7 | 51 |
| >=3e6 | 13 | 99 | 12 | 19 | 2 | 145 |
| all | 63 | 125 | 40 | 22 | 57 | 307 |

Hidden events with a K<=4 host: 250 of 307; median host flux_fit 3.56e+06; median r_sat 9.7 native px; median separation 15.9 mosaic px = 1.61 r_sat; median covering frames 4; median n_frames_fit of host 4.

#### F480M leftovers

| host flux_fit \ k_needed | <=1 | 1-2 | 2-3 | 3-4 | >4 / none | all |
|---|---|---|---|---|---|---|
| <3e4 | 15 | 1 | 0 | 1 | 4 | 21 |
| 3e4-1e5 | 22 | 6 | 0 | 0 | 6 | 34 |
| 1e5-3e5 | 34 | 0 | 2 | 0 | 3 | 39 |
| 3e5-1e6 | 41 | 1 | 0 | 1 | 5 | 48 |
| 1e6-3e6 | 62 | 1 | 1 | 0 | 1 | 65 |
| >=3e6 | 41 | 0 | 0 | 0 | 0 | 41 |
| all | 215 | 9 | 3 | 2 | 19 | 248 |

Hidden events with a K<=4 host: 229 of 248; median host flux_fit 9.32e+05; median r_sat 11.8 native px; median separation 6.3 mosaic px = 0.52 r_sat; median covering frames 2; median n_frames_fit of host 2.

Class of the hidden leftovers (classes as defined in the README of this folder): SATSTAR_NEAR: 225, NOT_IN_M7_CATALOG: 16, VETTED_BUT_UNSUBTRACTED: 6, VETTED_OUT: 1

#### F480M craters

| host flux_fit \ k_needed | <=1 | 1-2 | 2-3 | 3-4 | >4 / none | all |
|---|---|---|---|---|---|---|
| <3e4 | 2 | 0 | 0 | 0 | 0 | 2 |
| 3e4-1e5 | 6 | 0 | 0 | 0 | 1 | 7 |
| 1e5-3e5 | 7 | 0 | 0 | 0 | 0 | 7 |
| 3e5-1e6 | 7 | 0 | 0 | 0 | 0 | 7 |
| 1e6-3e6 | 1 | 0 | 0 | 0 | 1 | 2 |
| >=3e6 | 0 | 0 | 1 | 0 | 0 | 1 |
| all | 23 | 0 | 1 | 0 | 2 | 26 |

Hidden events with a K<=4 host: 24 of 26; median host flux_fit 1.93e+05; median r_sat 6.8 native px; median separation 4.2 mosaic px = 0.57 r_sat; median covering frames 2; median n_frames_fit of host 2.

The lines under the tables give the number of events that have a host within K = 4, the median flux_fit and r_sat of that host, the median separation, and the median number of frames that cover the event and that fit the host.

**Where the hosts are.** In F212N the hidden leftovers that have a K = 4 host have a median host flux_fit of 1.45e5 and a median separation of 1.92 r_sat from it, and the hidden craters have a median host flux_fit of 3.56e6 and a median separation of 1.61 r_sat. In F480M the median separations are 0.52 r_sat (leftovers) and 0.57 r_sat (craters), so that at least half of the F480M events with a K = 4 host lie within one saturation radius of it.

**Which components hide them.** The tables of the covering components list, for each hidden event, which components of the mask cover its peak pixel (K, R1, R2, D, E as defined above; a plus sign joins components that all cover the pixel).

| covering components | hidden events |
|---|---|
| K | 39 |
| K+R2 | 28 |
| E | 23 |
| K+R2+E | 11 |
| K+E | 6 |
| K+R1 | 5 |
| K+R1+D | 4 |
| K+R2+D | 4 |
| none (rejected footprint / unexplained) | 3 |
| K+D | 2 |
| D | 2 |
| K+R2+D+E | 2 |
| K+R1+E | 1 |

| covering components | hidden events |
|---|---|
| K+R1 | 143 |
| D | 57 |
| K | 52 |
| K+D | 27 |
| K+R2 | 10 |
| K+R2+D | 8 |
| K+R2+E | 4 |
| K+R2+D+E | 3 |
| K+R1+D | 2 |
| K+R1+E | 1 |

| covering components | hidden events |
|---|---|
| K+R2+D | 84 |
| K+R1+R2+D | 68 |
| K+R1+D | 36 |
| K+D | 30 |
| E | 11 |
| K+R2+D+E | 6 |
| D | 5 |
| K | 3 |
| D+E | 3 |
| K+E | 1 |
| K+R2+E | 1 |

| covering components | hidden events |
|---|---|
| K+R2+D | 17 |
| K+D | 2 |
| K+R1+R2+D | 2 |
| K | 1 |
| K+R1+D | 1 |
| E | 1 |
| K+R2+D+E | 1 |
| D+E | 1 |

The covering tables are in the order of the tables above: F212N leftovers, F212N craters, F480M leftovers and F480M craters. In F212N, 39 leftovers and 52 craters are covered by the K discs alone, 23 leftovers by the edge band alone, and 57 craters by the DQ_SAT dilation alone. In F480M, 3 of the 248 hidden leftovers and 1 of the 26 hidden craters are covered by the K discs alone. The DQ_SAT dilation covers 232 of the leftovers and 24 of the craters. Of these, 158 leftovers and 20 craters are also covered by the K discs and by ring tier 2. The edge band alone covers 11 of the leftovers and 1 of the craters. The file `results/hidden_events.md` has the tables of the events that one component alone hides, with the distance that decides each.

## The template and its hold-out test

### Stamps, isolated stars and templates

The satstar catalog of every input frame lists a PSF fit for each saturated star. The study cuts an 81 × 81 detector-pixel stamp of the residual image of the frame (data minus the merged-catalog model, in detector coordinates) around every accepted satstar row with flux_fit of at least 1e5 and with no other satstar row within 40 px that has flux_fit of at least 1e4 and at least 0.1 times the flux_fit of the host. The neighbouring rows that the rule checks are the accepted rows and the rows of the rejected-satstar table of the same frame. The stamp value is y = (residual − background) / flux_fit, where the background is the median of the valid pixels at 32 ≤ r < 40 px from the fitted centre. A valid pixel is finite and has none of the DQ bits 0, 10, 11, 12, 14, 15 and 31. A stamp is usable when its fit flag is 0, 1 or 17, at least 80 % of its pixels at 5 to 40 px are valid, and at least 100 valid pixels lie in the 32 to 40 px annulus.

F212N has 10532 stamps, of which 8843 are usable. F480M has 3085 stamps, of which 2730 are usable. The usable stamps per flux_fit bin (1e5 to 3e5, 3e5 to 1e6, 1e6 to 3e6, above 3e6) number 4844, 2173, 1179 and 647 in F212N and 1670, 800, 192 and 68 in F480M. The tables list the usable stamps per detector (total / half 0 / half 1 / distinct physical stars), where a physical star is one consolidated satstar row of a tile, and per tile.

#### F212N

| detector | 1e5-3e5 | 3e5-1e6 | 1e6-3e6 | >3e6 |
|---|---|---|---|---|
| nrca1 | 554 / 272 / 282 / 215 | 251 / 123 / 128 / 104 | 149 / 95 / 54 / 55 | 99 / 46 / 53 / 31 |
| nrca2 | 650 / 329 / 321 / 257 | 257 / 128 / 129 / 108 | 153 / 90 / 63 / 53 | 99 / 41 / 58 / 33 |
| nrca3 | 578 / 278 / 300 / 211 | 295 / 150 / 145 / 112 | 154 / 92 / 62 / 52 | 70 / 48 / 22 / 27 |
| nrca4 | 624 / 315 / 309 / 246 | 214 / 103 / 111 / 93 | 110 / 53 / 57 / 42 | 70 / 24 / 46 / 26 |
| nrcb1 | 630 / 286 / 344 / 249 | 286 / 153 / 133 / 119 | 182 / 105 / 77 / 66 | 87 / 45 / 42 / 30 |
| nrcb2 | 655 / 327 / 328 / 248 | 296 / 151 / 145 / 110 | 133 / 76 / 57 / 46 | 77 / 46 / 31 / 29 |
| nrcb3 | 593 / 279 / 314 / 218 | 315 / 129 / 186 / 115 | 161 / 68 / 93 / 58 | 75 / 36 / 39 / 31 |
| nrcb4 | 560 / 307 / 253 / 225 | 259 / 132 / 127 / 112 | 137 / 66 / 71 / 52 | 70 / 38 / 32 / 23 |
| all | 4844 | 2173 | 1179 | 647 |

| tile | 1e5-3e5 | 3e5-1e6 | 1e6-3e6 | >3e6 |
|---|---|---|---|---|
| o105 | 1705 | 685 | 471 | 252 |
| o118 | 834 | 490 | 197 | 114 |
| o130 | 915 | 412 | 145 | 63 |
| o138 | 1390 | 586 | 366 | 218 |

#### F480M

| detector | 1e5-3e5 | 3e5-1e6 | 1e6-3e6 | >3e6 |
|---|---|---|---|---|
| nrcalong | 748 / 383 / 365 / 199 | 426 / 179 / 247 / 116 | 118 / 58 / 60 / 34 | 25 / 19 / 6 / 7 |
| nrcblong | 922 / 457 / 465 / 246 | 374 / 182 / 192 / 113 | 74 / 33 / 41 / 26 | 43 / 34 / 9 / 12 |
| all | 1670 | 800 | 192 | 68 |

| tile | 1e5-3e5 | 3e5-1e6 | 1e6-3e6 | >3e6 |
|---|---|---|---|---|
| o105 | 605 | 279 | 98 | 44 |
| o118 | 380 | 201 | 30 | 12 |
| o130 | 274 | 129 | 14 | 10 |
| o138 | 411 | 191 | 50 | 2 |

The template of a band is built per detector and per flux_fit bin. T(dx, dy) is the median of y in bins of 0.25 px of the offset (dx, dy) of the pixel from the fitted centre. A bin with fewer than 3 samples takes a Gaussian-weighted fill with sigma = 0.5 px. A cell of detector and flux bin needs at least 8 training stars. The correction at a pixel is flux_fit × T(dx, dy), interpolated bilinearly. F212N uses the eight short-wavelength detectors (nrca1 to nrca4 and nrcb1 to nrcb4) and F480M the two long-wavelength detectors (nrcalong and nrcblong).

![2-D templates of F212N, flux_fit 1e6 to 3e6](figures/B_templates_F212N.png)

*2-D templates T(dx, dy) of the F212N flux bin 1e6 to 3e6, one panel per detector, ±12 px around the fitted centre (symmetric-log colour scale, limits ±6.1e-3 of residual / flux_fit). The number of stars of each panel is in its title. Every detector shows the negative core inside about 5 px. A weaker positive ring around the core is clearest in nrcb2 and nrcb4.*

![2-D templates of F480M, flux_fit 1e6 to 3e6](figures/B_templates_F480M.png)

*The same layout for the F480M flux bin 1e6 to 3e6 and the two long-wavelength detectors (the limits of the colour scale are in the title of the figure). The white disc at the centre has no template value; the hold-out table of this flux bin lists 0 pixels at 0 to 2 px and 1790 pixels at 2 to 5 px for its 192 stars. The ring around the disc is negative in nrcalong and positive in nrcblong.*

### Hold-out variance removal

The hold-out test splits the physical stars of every tile into two halves by the parity of the rank of the consolidated row within its tile. A star is corrected only by a template built from the other half. The variance removed in an annulus group is 1 − Σ y_after² / Σ y_before² over the pixels of the group. The primary template is t2d: a 2-D template per detector and flux bin with the fixed amplitude flux_fit. The other variants are:

- rad: a radial-only template, which depends on the radius from the centre only.
- free: the 2-D template with a free amplitude fitted to the pixels at 5 to 30 px of each star.
- nofill: t2d without the fill of sparse bins.
- poolflux: one template per detector trained on all flux bins with flux_fit of at least 1e5.
- pooldet: one template per flux bin trained on all detectors.

Each cell of the tables lists the variance removed (%) in the annulus groups 0-5 / 5-10 / 10-20 / 20-40 px.

#### F212N

| flux bin | tested stars (t2d / poolflux) | t2d | rad | free | nofill | poolflux | pooldet |
|---|---|---|---|---|---|---|---|
| 1e5-3e5 | 4844 / 4844 | 0 / 0 / 5 / 0 | 0 / 0 / 3 / 0 | -2 / 6 / -19 / -1 | 0 / 0 / 5 / 0 | 0 / 0 / 6 / 0 | 0 / 0 / 5 / 0 |
| 3e5-1e6 | 2173 / 2173 | 12 / 2 / 31 / 0 | 13 / 2 / 14 / 0 | 4 / 7 / -1 / 0 | 12 / 2 / 31 / 0 | 11 / 2 / 32 / 0 | 12 / 2 / 30 / 0 |
| 1e6-3e6 | 1179 / 1179 | 72 / 46 / 34 / 2 | 73 / 40 / 14 / 0 | 71 / 48 / 34 / 2 | 51 / 40 / 29 / 2 | 31 / 43 / 35 / 2 | 68 / 44 / 33 / 2 |
| >3e6 | 647 / 647 | 39 / 21 / 4 / 37 | 31 / 16 / 3 / 4 | 38 / 25 / 8 / 34 | 18 / 11 / 2 / 20 | 11 / 16 / 6 / 35 | 31 / 20 / 6 / 35 |

#### F480M

| flux bin | tested stars (t2d / poolflux) | t2d | rad | free | nofill | poolflux | pooldet |
|---|---|---|---|---|---|---|---|
| 1e5-3e5 | 1670 / 1670 | 12 / 3 / 3 / 0 | 13 / 3 / 3 / 0 | 2 / 6 / -4 / 0 | 12 / 3 / 3 / 0 | 12 / 3 / 3 / 0 | 9 / 3 / 3 / 0 |
| 3e5-1e6 | 800 / 800 | 8 / 11 / 3 / 3 | 4 / 9 / 2 / 1 | 10 / 26 / 1 / 1 | 8 / 11 / 3 / 3 | -11 / 9 / 3 / 4 | 4 / 11 / 3 / 3 |
| 1e6-3e6 | 192 / 192 | 24 / 24 / 5 / 13 | 25 / 20 / 2 / 3 | 30 / 44 / -4 / -15 | 4 / 6 / 3 / 9 | 29 / -8 / 4 / 13 | 26 / -1 / 4 / 9 |
| >3e6 | 49 / 68 | n/a / 5 / 9 / 6 | n/a / 19 / 15 / 2 | n/a / 6 / 11 / 0 | n/a / 5 / 3 / 3 | n/a / 17 / 24 / 22 | n/a / 5 / 8 / 6 |

The primary template reaches 70 % in one of its 31 numeric cells: the F212N flux bin 1e6 to 3e6 at 0 to 5 px (72 %). The other groups of that flux bin give 46 / 34 / 2 % at 5-10, 10-20 and 20-40 px. The flux bin above 3e6 gives 39 / 21 / 4 / 37 % in the four groups. Below 1e6 the largest F212N value is 31 % (flux bin 3e5 to 1e6 at 10 to 20 px), and the other cells of that range are 12 % or less. The highest F212N value of any variant is 73 % (the radial template in the same cell). In F480M the largest value of the primary template is 24 % (flux bin 1e6 to 3e6 at 0-5 and 5-10 px). Of the other variants, the free amplitude reaches 44 % (flux bin 1e6 to 3e6 at 5 to 10 px, 192 stars), and every other F480M cell stays at 30 % or below. The F480M flux bin above 3e6 has 49 of its 68 stars in the t2d test. The other 19 are the half-0 stars of nrcalong, whose training half has 6 stars in this cell (8 are needed). Its 0-5 px group has no valid pixel, so the table shows n/a.

The other files of `results/` hold the variance removed by every flux bin and annulus group with the medians and robust sigmas of y (`holdout_variance.md`), and the star-level and pixel-level counts of the same hold-out test (`holdout_stars.md` and `holdout_pixels.md`).

#### Training set

Training one pooled template per detector on all stars above a flux threshold F0 lowers the F212N value of the flux bin 1e6 to 3e6 at 0 to 5 px from 72 % (the bin template) to 31 % (F0 = 1e5) and 54 % (F0 = 3e5). F0 = 1e6, which pools the stars of this flux bin and of the flux bin above 3e6, gives 72 %, the value of the bin template. For the flux bin above 3e6 the settings F0 = 1e5, 3e5, 1e6 and the bin template give 11, 20, 25 and 39 % at 0 to 5 px. In both flux bins the value at 0 to 5 px rises with F0, and no pooled template exceeds the bin template.

| flux bin | group (px) | pooled F0=1e5 | pooled F0=3e5 | pooled F0=1e6 | per-bin t2d |
|---|---|---|---|---|---|
| 1e5-3e5 | 0-5 | 0 (4844) | n/a | n/a | 0 (4844) |
| 1e5-3e5 | 5-10 | 0 (4844) | n/a | n/a | 0 (4844) |
| 1e5-3e5 | 10-20 | 6 (4844) | n/a | n/a | 5 (4844) |
| 1e5-3e5 | 20-40 | 0 (4844) | n/a | n/a | 0 (4844) |
| 3e5-1e6 | 0-5 | 11 (2173) | 11 (2173) | n/a | 12 (2173) |
| 3e5-1e6 | 5-10 | 2 (2173) | 2 (2173) | n/a | 2 (2173) |
| 3e5-1e6 | 10-20 | 32 (2173) | 31 (2173) | n/a | 31 (2173) |
| 3e5-1e6 | 20-40 | 0 (2173) | 0 (2173) | n/a | 0 (2173) |
| 1e6-3e6 | 0-5 | 31 (1179) | 54 (1179) | 72 (1179) | 72 (1179) |
| 1e6-3e6 | 5-10 | 43 (1179) | 46 (1179) | 45 (1179) | 46 (1179) |
| 1e6-3e6 | 10-20 | 35 (1179) | 35 (1179) | 34 (1179) | 34 (1179) |
| 1e6-3e6 | 20-40 | 2 (1179) | 2 (1179) | 2 (1179) | 2 (1179) |
| >3e6 | 0-5 | 11 (647) | 20 (647) | 25 (647) | 39 (647) |
| >3e6 | 5-10 | 16 (647) | 18 (647) | 20 (647) | 21 (647) |
| >3e6 | 10-20 | 6 (647) | 6 (647) | 6 (647) | 4 (647) |
| >3e6 | 20-40 | 35 (647) | 37 (647) | 38 (647) | 37 (647) |

The F480M table of the same test is in `results/training_threshold.md`.

#### Learning curve

The learning curve trains the template on a random subset of the other half (5 repeats per fold below the full set). Each cell lists the mean variance removed and, in parentheses, the standard deviation over repeats and folds. The learning curve averages the two folds, whereas the tables above pool all held-out stars, so the two differ where the folds differ. Over the 31 cells of flux bin and annulus group of both bands that have a value in both tables, the learning curve at the full training half differs from the pooled table by 14 points at most (F480M, flux bin 3e5 to 1e6, 10 to 20 px: 17 % against 3 %), and 8 cells differ by 3 points or more. One example is 39 % against 34 % at 10 to 20 px in the F212N flux bin 1e6 to 3e6.

| flux bin | fraction | ntrain | 0-5 px | 5-10 px | 10-20 px | 20-40 px |
|---|---|---|---|---|---|---|
| 1e5-3e5 | 0.125 | 553 | -3 (10) | 5 (5) | 5 (3) | -7 (18) |
| 1e5-3e5 | 0.25 | 1108 | 2 (2) | 7 (6) | 5 (3) | -0 (0) |
| 1e5-3e5 | 0.5 | 2204 | 2 (2) | 7 (7) | 6 (3) | -0 (0) |
| 1e5-3e5 | 1.0 | 4422 | 3 (2) | 8 (8) | 7 (4) | 0 (0) |
| 3e5-1e6 | 0.125 | 553 | 5 (2) | 3 (3) | 16 (4) | 0 (1) |
| 3e5-1e6 | 0.25 | 1108 | 8 (4) | 1 (1) | 28 (2) | -1 (5) |
| 3e5-1e6 | 0.5 | 2204 | 12 (2) | 2 (1) | 29 (0) | -1 (2) |
| 3e5-1e6 | 1.0 | 4422 | 13 (3) | 2 (1) | 31 (0) | 0 (0) |
| 1e6-3e6 | 0.125 | 553 | 7 (9) | 10 (9) | 8 (8) | 0 (2) |
| 1e6-3e6 | 0.25 | 1108 | 29 (16) | 30 (9) | 25 (10) | 1 (3) |
| 1e6-3e6 | 0.5 | 2204 | 61 (4) | 44 (2) | 38 (13) | 3 (2) |
| 1e6-3e6 | 1.0 | 4422 | 72 (2) | 46 (1) | 39 (13) | 3 (2) |
| >3e6 | 0.125 | 553 | 3 (5) | 3 (5) | 1 (1) | 6 (13) |
| >3e6 | 0.25 | 1108 | 7 (6) | -2 (22) | -25 (83) | 9 (7) |
| >3e6 | 0.5 | 2204 | 19 (7) | 14 (6) | 7 (5) | 32 (10) |
| >3e6 | 1.0 | 4422 | 39 (0) | 22 (4) | 5 (1) | 42 (13) |

| flux bin | fraction | ntrain | 0-5 px | 5-10 px | 10-20 px | 20-40 px |
|---|---|---|---|---|---|---|
| 1e5-3e5 | 0.125 | 167 | 7 (18) | 3 (1) | 3 (1) | -1 (1) |
| 1e5-3e5 | 0.25 | 337 | -3 (31) | 3 (1) | 2 (1) | -0 (1) |
| 1e5-3e5 | 0.5 | 689 | 4 (14) | 4 (1) | 3 (0) | 0 (0) |
| 1e5-3e5 | 1.0 | 1365 | 14 (4) | 4 (1) | 3 (0) | 0 (0) |
| 3e5-1e6 | 0.125 | 167 | 4 (3) | 9 (4) | -18 (92) | -1 (3) |
| 3e5-1e6 | 0.25 | 337 | 5 (4) | 10 (1) | 13 (13) | 1 (1) |
| 3e5-1e6 | 0.5 | 689 | 8 (2) | 10 (2) | 16 (14) | 2 (1) |
| 3e5-1e6 | 1.0 | 1365 | 8 (1) | 11 (1) | 17 (15) | 4 (1) |
| 1e6-3e6 | 0.125 | 167 | -1 (2) | -0 (0) | 1 (1) | 0 (0) |
| 1e6-3e6 | 0.25 | 337 | 3 (6) | 1 (7) | -111 (288) | -2 (13) |
| 1e6-3e6 | 0.5 | 689 | 12 (10) | 7 (7) | -13 (37) | 10 (5) |
| 1e6-3e6 | 1.0 | 1365 | 23 (1) | 24 (1) | 13 (9) | 14 (4) |
| >3e6 | 0.125 | 167 | n/a | n/a | n/a | n/a |
| >3e6 | 0.25 | 337 | n/a | 0 (0) | 0 (0) | 0 (0) |
| >3e6 | 0.5 | 689 | n/a | 2 (5) | 16 (14) | 6 (6) |
| >3e6 | 1.0 | 1365 | n/a | 8 (8) | 17 (17) | 6 (6) |

At 0 to 5 px the F212N flux bin 1e6 to 3e6 gives 7 / 29 / 61 / 72 % for 1/8, 1/4, 1/2 and all of the training half. The flux bin above 3e6 gives 3 / 7 / 19 / 39 % and has not levelled off at the full training half. The F480M flux bin 1e6 to 3e6 gives -1 / 3 / 12 / 23 % and has also not levelled off. A larger training set could therefore raise these numbers, and the study does not know by how much.

#### Tile transfer

A template trained on one half of one tile and tested on the other tiles, and a template trained on the other three tiles and tested on a tile, give the variance removed in four annulus groups (0-5, 5-10, 10-20 and 20-40 px) and the share of the ring excess pixels (6 to 16 px) that the correction clears. The "other three" rows are the training sets of 5730 / 7208 / 7308 / 6283 stars in F212N. They clear 60 / 61 / 82 / 69 % of the excess pixels of at least +500 MJy/sr in the ring of o105 / o118 / o130 / o138, whereas the templates of one half of one tile clear 0 to 58 % of them in the tests on other tiles and the same tile. The variance removed by the other-three templates reaches 28 % in the groups of the table. For F480M the "other three" templates clear 6 / 34 / 7 / 21 % of the excess pixels in the ring of o105 / o118 / o130 / o138, and the variance removed reaches 32 % in the groups of the F480M table.

#### F212N

| template from | tested on | tested stars | train stars | var removed 0-5 | 5-10 | 10-20 | 20-40 | excess>=200 cleared (6-16) | excess>=500 cleared (6-16) | pits<=-5000 cleared (0-5) |
|---|---|---|---|---|---|---|---|---|---|---|
| o105 half0 | same-tile half1 | 1524 | 1589 | 1 | 0 | 3 | -0 | 40 | 45 | 72 |
| o105 half0 | o118 all | 1635 | 1589 | 0 | 1 | 8 | -0 | 32 | 28 | 80 |
| o105 half0 | o130 all | 1535 | 1589 | 14 | 22 | 7 | -3 | 45 | 58 | 82 |
| o105 half0 | o138 all | 2560 | 1589 | 15 | 2 | 12 | -1 | 32 | 32 | 77 |
| other three | o105 all | 3113 | 5730 | 2 | 0 | 5 | 0 | 61 | 60 | 75 |
| o118 half0 | same-tile half1 | 783 | 833 | 0 | 1 | 5 | -0 | 2 | 0 | 4 |
| o118 half0 | o105 all | 2947 | 833 | 1 | 0 | 4 | -0 | 3 | 2 | 12 |
| o118 half0 | o130 all | 1492 | 833 | 6 | 20 | 7 | -1 | 4 | 5 | 21 |
| o118 half0 | o138 all | 2424 | 833 | 6 | 1 | 12 | -0 | 2 | 1 | 14 |
| other three | o118 all | 1635 | 7208 | 0 | 1 | 11 | 0 | 61 | 61 | 85 |
| o130 half0 | same-tile half1 | 705 | 775 | 4 | 18 | 4 | -1 | 1 | 0 | 3 |
| o130 half0 | o105 all | 2816 | 775 | 1 | 0 | 3 | -0 | 4 | 5 | 8 |
| o130 half0 | o118 all | 1490 | 775 | 0 | 1 | 7 | -0 | 3 | 2 | 5 |
| o130 half0 | o138 all | 2314 | 775 | 5 | 1 | 11 | -0 | 2 | 1 | 4 |
| other three | o130 all | 1535 | 7308 | 15 | 28 | 10 | 1 | 75 | 82 | 87 |
| o138 half0 | same-tile half1 | 1300 | 1234 | 9 | 1 | 11 | -3 | 13 | 14 | 56 |
| o138 half0 | o105 all | 3010 | 1234 | 2 | 0 | 3 | -0 | 16 | 10 | 53 |
| o138 half0 | o118 all | 1593 | 1234 | 0 | 1 | 8 | -0 | 22 | 24 | 68 |
| o138 half0 | o130 all | 1509 | 1234 | 12 | 22 | 7 | -1 | 34 | 24 | 65 |
| other three | o138 all | 2560 | 6283 | 16 | 2 | 17 | 0 | 68 | 69 | 82 |

#### F480M

| template from | tested on | tested stars | train stars | var removed 0-5 | 5-10 | 10-20 | 20-40 | excess>=200 cleared (6-16) | excess>=500 cleared (6-16) | pits<=-5000 cleared (0-5) |
|---|---|---|---|---|---|---|---|---|---|---|
| o105 half0 | same-tile half1 | 517 | 509 | 19 | 17 | 2 | -1 | 14 | 10 | n/a |
| o105 half0 | o118 all | 623 | 509 | 9 | 2 | 2 | -0 | 14 | 18 | 18 |
| o105 half0 | o130 all | 427 | 509 | 19 | 23 | 24 | -2 | 5 | 2 | n/a |
| o105 half0 | o138 all | 654 | 509 | 20 | 9 | 27 | -1 | 10 | 5 | n/a |
| other three | o105 all | 1026 | 1704 | 18 | 3 | 2 | 0 | 6 | 6 | n/a |
| o118 half0 | same-tile half1 | 321 | 283 | 1 | 1 | 2 | -0 | 1 | 1 | 0 |
| o118 half0 | o105 all | 913 | 283 | 11 | 2 | 2 | 0 | 0 | 0 | n/a |
| o118 half0 | o130 all | 403 | 283 | 18 | 27 | 28 | 0 | 1 | 0 | n/a |
| o118 half0 | o138 all | 604 | 283 | 20 | 10 | 30 | -0 | 3 | 1 | n/a |
| other three | o118 all | 623 | 2107 | 7 | 4 | 3 | 0 | 22 | 34 | 9 |
| o130 half0 | same-tile half1 | 203 | 219 | 20 | 29 | 26 | 0 | 7 | 0 | n/a |
| o130 half0 | o105 all | 899 | 219 | 16 | 2 | 2 | 0 | 1 | 0 | n/a |
| o130 half0 | o118 all | 581 | 219 | 6 | 3 | 3 | 0 | 1 | 1 | 9 |
| o130 half0 | o138 all | 602 | 219 | 25 | 10 | 31 | 0 | 1 | 1 | n/a |
| other three | o130 all | 427 | 2303 | 26 | 27 | 32 | 1 | 11 | 7 | n/a |
| o138 half0 | same-tile half1 | 320 | 334 | 25 | 6 | 27 | 0 | 0 | 0 | n/a |
| o138 half0 | o105 all | 982 | 334 | 13 | 2 | 2 | 0 | 1 | 0 | n/a |
| o138 half0 | o118 all | 611 | 334 | 5 | 3 | 3 | 0 | 1 | 0 | 9 |
| o138 half0 | o130 all | 417 | 334 | 23 | 25 | 29 | 1 | 1 | 0 | n/a |
| other three | o138 all | 654 | 2076 | 25 | 13 | 18 | 0 | 26 | 21 | n/a |

#### Flux bins against r_sat bins

A template per detector and per bin of r_sat (quantile edges of the isolated stars) reaches 70 % in no cell. The largest variance removed in the grouped tables is 63 % in F212N (flux bin 1e6 to 3e6 at 0 to 5 px, 72 % for the flux-binned template) and 30 % in F480M. The correlation coefficient between log10 flux_fit and r_sat of the isolated stars is 0.89 in F212N and 0.88 in F480M. The files `results/rsat_bins_F212N.md` and `results/rsat_bins_F480M.md` have the tables.

### Radius ranges and pixel counts

![Hold-out radial profiles](figures/C_radial.png)

*Hold-out radial profiles. The columns are the flux_fit bins 1e5 to 3e5, 3e5 to 1e6, 1e6 to 3e6 and above 3e6. The two upper rows are F212N and the two lower rows F480M. In the upper panel of each pair the curves are the rms of residual / flux_fit before the correction (black), after the 2-D template (red) and after the radial template (blue dashed). The lower panel of each pair shows the variance removed per radial bin for the red and blue curves, with the 70 % line dotted. The vertical dash-dotted line marks the median r_sat of the stars of the bin.*

![Three held-out F212N stars](figures/C_stamps.png)

*Three held-out F212N stars (flux_fit 3.8e5, 1.3e6 and 4.5e6; r_sat 4.4, 5.8 and 11.3 px): the residual minus the background (left), the template correction flux_fit × T (middle) and the residual after the correction (right). The panel titles name the detector and the exposure of each star. The axes are offsets from the fitted centre in detector pixels. The white block at the centre of the third star holds pixels without a value. The colour scale is symmetric-logarithmic with limits at the 99.7th percentile of the absolute residual of each row.*

The criterion used here for replacing a mask component is that the template removes at least 70 % of the variance and at least 70 % of the pixels beyond ±500 MJy/sr in some radius range of the star. The cells of the tables list the variance removed (%) / the share of the excess pixels (at +500 MJy/sr or more) cleared, with the number of such pixels before the correction in parentheses / the share of the dip pixels (at −500 MJy/sr or less) cleared, with their number in parentheses. The share cleared is 100 × (1 − after / before), where before and after are the numbers of pixels of the annulus group beyond the threshold before and after the correction, so a negative share means that the correction raises the number of pixels beyond the threshold. A dash replaces a pixel fraction with fewer than 20 pixels before the correction. A cell passes when the variance removed is at least 70 and every shown pixel fraction is at least 70.

#### F212N, 2-D template

| flux bin | r_sat (px) | 0-2 px | 2-5 px | 5-8 px | 8-12 px | 12-16 px | 16-20 px | 20-30 px | 30-40 px |
|---|---|---|---|---|---|---|---|---|---|
| 1e5-3e5 | 3.3 | 3 / -61 (494) / 52 (3225) | 0 / -0 (633) / 1 (77) | 0 / 0 (197) / - | 10 / 0 (76) / - | 3 / - / 0 (29) | 2 / - / - | 1 / 0 (21) / - | -0 / 0 (348) / 0 (220) |
| 3e5-1e6 | 5.0 | 18 / -228 (1471) / 39 (11886) | 0 / -9 (621) / 4 (4864) | 1 / 1 (202) / - | 27 / 3 (67) / - | 27 / - / - | 22 / - / - | 7 / - / 0 (25) | -0 / 1 (184) / 0 (221) |
| 1e6-3e6 | 6.0 | 75 / -563 (645) / 52 (9520) | 42 / -516 (1215) / 55 (28365) | 50 / 67 (119) / -38 (411) | 42 / - / - | 25 / 9 (23) / 2 (43) | 28 / - / 0 (25) | 2 / - / 1 (111) | 1 / 0 (136) / 0 (310) |
| >3e6 | 10.9 | -3 / - / - | 39 / -122 (4067) / 46 (18618) | 32 / 54 (13837) / -60 (3312) | 9 / 57 (12108) / -66 (2475) | 1 / 45 (4318) / 59 (1820) | 22 / 38 (2123) / 75 (1170) | 36 / 65 (2487) / 68 (875) | 49 / 65 (361) / 88 (204) |

#### F480M, 2-D template

| flux bin | r_sat (px) | 0-2 px | 2-5 px | 5-8 px | 8-12 px | 12-16 px | 16-20 px | 20-30 px | 30-40 px |
|---|---|---|---|---|---|---|---|---|---|
| 1e5-3e5 | 6.0 | -0 / 7 (148) / 8 (312) | 20 / 25 (2814) / -219 (43) | 6 / -4 (253) / - | 1 / 3 (90) / - | 6 / - / - | 2 / - / - | 1 / - / - | -0 / 0 (349) / 0 (28) |
| 3e5-1e6 | 8.4 | - | 8 / -2 (2220) / -8 (235) | 14 / -25 (929) / 98 (42) | 3 / -1 (180) / - | 6 / 1 (143) / - | 2 / -1 (142) / - | 8 / - / - | 0 / - / - |
| 1e6-3e6 | 10.5 | - | 24 / -28 (67) / 53 (223) | 24 / 17 (2394) / -436 (88) | 12 / 13 (430) / - | 6 / 2 (111) / - | 4 / 0 (111) / - | 26 / - / - | 1 / - / - |
| >3e6 | 16.7 | - | - | -0 / 2 (59) / - | 5 / 5 (1053) / -11 (70) | 12 / 15 (1721) / 22 (77) | 10 / 15 (699) / 39 (69) | 6 / 19 (75) / -2 (100) | 6 / 4 (160) / - |

None of the 16 combinations of band, template (2-D or radial) and flux bin has a passing cell. The closest F212N cells have the values 50 / 67 (119) / -38 (411) for the flux bin 1e6 to 3e6 at 5 to 8 px, 36 / 65 (2487) / 68 (875) for the flux bin above 3e6 at 20 to 30 px and 49 / 65 (361) / 88 (204) for the same flux bin at 30 to 40 px. The three numbers of a cell are the variance removed in %, the share of excess pixels cleared in % with the number before, and the share of dip pixels cleared in % with the number before. The 0 to 2 px cell of the flux bin 1e6 to 3e6 removes 75 % of the variance and clears 52 % of the dip pixels, and it multiplies the number of its excess pixels (645 before the correction) by 6.63. The radial-only template tables are in `results/radius_ranges.md`.

Counting pixels over all flux bins of the F212N hold-out test with the 2-D template (thresholds of 500 MJy/sr; before and after the correction; the "cleared" column counts pixels beyond the threshold before and inside it after):

| zone | sign | T (MJy/sr) | before | after | cleared | cleared / before (%) | net change (%) |
|---|---|---|---|---|---|---|---|
| core r<5 | pit/dip (<= -T) | 500 | 76569 | 41054 | 36299 | 47 | -46 |
| core r<5 | excess (>= +T) | 500 | 9147 | 27707 | 452 | 5 | 203 |
| ring 6-16 | pit/dip (<= -T) | 500 | 5130 | 7728 | 1884 | 37 | 51 |
| ring 6-16 | excess (>= +T) | 500 | 26608 | 10932 | 16369 | 62 | -59 |
| ring 12-20 | pit/dip (<= -T) | 500 | 3106 | 1163 | 2366 | 76 | -63 |
| ring 12-20 | excess (>= +T) | 500 | 6499 | 3732 | 3430 | 53 | -43 |

For F480M:

| zone | sign | T (MJy/sr) | before | after | cleared | cleared / before (%) | net change (%) |
|---|---|---|---|---|---|---|---|
| core r<5 | pit/dip (<= -T) | 500 | 813 | 783 | 405 | 50 | -4 |
| core r<5 | excess (>= +T) | 500 | 5249 | 4588 | 1188 | 23 | -13 |
| ring 6-16 | pit/dip (<= -T) | 500 | 151 | 433 | 27 | 18 | 187 |
| ring 6-16 | excess (>= +T) | 500 | 5735 | 4989 | 845 | 15 | -13 |
| ring 12-20 | pit/dip (<= -T) | 500 | 146 | 102 | 51 | 35 | -30 |
| ring 12-20 | excess (>= +T) | 500 | 2930 | 2568 | 379 | 13 | -12 |

In F212N the number of core pixels (r < 5 px) at −500 MJy/sr or less falls from 76569 to 41054 (−46 %), and the number at +500 MJy/sr or more rises from 9147 to 27707 (+203 %). In the ring of 6 to 16 px the excess pixels fall from 26608 to 10932 (−59 %) and the dip pixels rise from 5130 to 7728 (+51 %). In the ring of 12 to 20 px the dip pixels fall from 3106 to 1163 (−63 %) and the excess pixels from 6499 to 3732 (−43 %). In F480M the counts of five of the six zones change by 30 % or less, and the dip pixels of the 6 to 16 px ring rise from 151 to 433 (+187 %).

### Mosaic-level closure

The closure test samples the unmasked render around isolated consolidated rows (no other satstar row within 45 mosaic px, flux_fit of at least 3e5, and also a training star of the stamps) at 12 azimuths and 9 radii. It compares the residual of the render (minus the median of the 30 to 40 px annulus) with the correction C = (1 / n_cover) Σ flux_fit × T of the fold-excluded template summed over the input frames. The variance removed of a ring depends strongly on a few samples. The 10 samples with the largest squared residual carry 14 to 98 % of the sum of the squared residuals of a ring in F212N (median over the rings 56 %) and 19 to 72 % in F480M (median 57 %). Splitting the 12 azimuths of a ring into the even and the odd ones changes the variance removed of a ring by up to 73 points in F212N (86 % against 13 % at 17 px; 4 rings change by 20 points or more, at 5.5, 9, 11.5 and 17 px) and by up to 15 points in F480M (at 9 px). The file `results/closure_azimuth_halves.md` has the table. The tables below are therefore read for their pattern over the radii. The "all ≥ 3e5" rows are:

| host flux | ring r (px) | n samples | stars | corr | slope | rms nm | rms C | variance removed |
|---|---|---|---|---|---|---|---|---|
| all >= 3e5 | 3.5 | 10379 | 876 | +0.70 | +0.85 | 716 | 588 | 55 % |
| all >= 3e5 | 5.5 | 10513 | 878 | +0.46 | +1.35 | 535 | 180 | 20 % |
| all >= 3e5 | 7.0 | 10529 | 878 | +0.87 | +1.35 | 347 | 224 | 73 % |
| all >= 3e5 | 9.0 | 10527 | 878 | +0.50 | +0.85 | 193 | 115 | 26 % |
| all >= 3e5 | 11.5 | 10526 | 878 | +0.61 | +1.25 | 166 | 81 | 39 % |
| all >= 3e5 | 14.0 | 10526 | 878 | +0.17 | +0.83 | 363 | 74 | 3 % |
| all >= 3e5 | 17.0 | 10524 | 878 | +0.66 | +0.94 | 72 | 50 | 43 % |
| all >= 3e5 | 20.0 | 10526 | 878 | +0.79 | +0.95 | 34 | 29 | 64 % |
| all >= 3e5 | 25.0 | 10514 | 878 | +0.81 | +0.99 | 12 | 10 | 67 % |

| host flux | ring r (px) | n samples | stars | corr | slope | rms nm | rms C | variance removed |
|---|---|---|---|---|---|---|---|---|
| all >= 3e5 | 3.5 | 1098 | 152 | +0.15 | +0.33 | 267 | 123 | 2 % |
| all >= 3e5 | 5.5 | 2252 | 195 | +0.16 | +0.43 | 220 | 80 | -14 % |
| all >= 3e5 | 7.0 | 2392 | 203 | +0.48 | +0.80 | 168 | 100 | 22 % |
| all >= 3e5 | 9.0 | 2440 | 205 | +0.37 | +0.99 | 91 | 33 | 16 % |
| all >= 3e5 | 11.5 | 2478 | 208 | +0.36 | +1.85 | 98 | 19 | 12 % |
| all >= 3e5 | 14.0 | 2500 | 209 | +0.42 | +1.64 | 93 | 24 | 17 % |
| all >= 3e5 | 17.0 | 2514 | 210 | +0.34 | +1.26 | 59 | 16 | 12 % |
| all >= 3e5 | 20.0 | 2515 | 210 | +0.23 | +1.11 | 36 | 7 | 6 % |
| all >= 3e5 | 25.0 | 2516 | 210 | +0.32 | +0.95 | 14 | 5 | 13 % |

F212N reaches 70 % at one radius out of nine (7 px, 73 %). The other radii give 3 to 67 %. F480M gives −14 to 22 % at the nine radii.

## Replay at the hidden events

The replay asks what the template would do at the events that the mask hides. For each hidden event it takes the extremum of the unmasked render e7nm in a 13 × 13 px box around the event (the maximum for a leftover, the minimum for a crater). It then computes the correction C of the render in the box: C = (1 / n_cover) Σ flux_fit × T(dx, dy), summed over the input frames that cover the box and over the satstar rows of each frame that have flux_fit of at least 1e5, a fit flag of 0, 1 or 17 and a distance of less than 40 detector px from the pixel. T is the template of the fold that excludes the host star, and n_cover is the number of frames that cover the pixel (from the CON planes of the mosaic). The detector position of a mosaic pixel in each frame comes from the Jacobian, at the host row, of a quadratic fit of the satstar rows of that frame (the fitted detector position against the tangent-plane offset). The fit has an rms of 0.11 det px in F212N and 0.48 to 0.55 det px in F480M over the rows of a frame, and on one o105 F480M exposure the Jacobian predicts the detector offset between two rows with an rms error of 0.073 px in x and 0.075 px in y. With nm the unmasked render, the extrema of the box change by Δmax = max(nm − C) − max(nm) and Δmin = min(nm − C) − min(nm). The corrected leftover is its value + Δmax, and the corrected crater depth is its depth − Δmin. The frames enter with equal weights and the mapping goes to the nearest detector pixel. The section "Caveats of the template study" describes the two checks of this geometry.

The terms of the tables are:

- **predicted.** The box holds at least one pixel with a template-corrected row (flux_fit of at least 1e5, fit flag 0, 1 or 17, closer than 40 detector px).
- **resolved.** The corrected value is below the scan threshold: a corrected leftover peak below 100 MJy/sr, or a corrected crater depth below 50 MJy/sr.
- **halved.** The corrected value is below 50 % of the original.
- **worse.** The corrected value is above 125 % of the original.

A resolved event can also be halved. The values in the median columns are in MJy/sr.

### Effect on the hidden and persisting events

#### F212N

| kind | set | N | predicted | resolved | halved | worse | median value | median corrected |
|---|---|---|---|---|---|---|---|---|
| leftover | hidden by e7fin | 130 | 61 | 2 | 0 | 2 | 236 | 234 |
| leftover | persist in e7fin | 71 | 9 | 0 | 0 | 0 | 121 | 122 |
| leftover | hidden, host flux >= 1e5, sep < 40 px | 50 | 50 | 1 | 0 | 2 | 650 | 635 |
| crater | hidden by e7fin | 307 | 197 | 46 | 85 | 6 | 151 | 115 |
| crater | persist in e7fin | 15 | 3 | 0 | 0 | 0 | 75 | 75 |
| crater | hidden, host flux >= 1e5, sep < 40 px | 179 | 179 | 46 | 85 | 6 | 161 | 91 |

#### F480M

| kind | set | N | predicted | resolved | halved | worse | median value | median corrected |
|---|---|---|---|---|---|---|---|---|
| leftover | hidden by e7fin | 248 | 192 | 1 | 0 | 0 | 1289 | 1259 |
| leftover | persist in e7fin | 17 | 0 | 0 | 0 | 0 | 113 | 113 |
| leftover | hidden, host flux >= 1e5, sep < 40 px | 183 | 183 | 1 | 0 | 0 | 1569 | 1522 |
| crater | hidden by e7fin | 26 | 17 | 0 | 0 | 3 | 370 | 575 |
| crater | hidden, host flux >= 1e5, sep < 40 px | 15 | 15 | 0 | 0 | 3 | 356 | 540 |

The rows "persist in e7fin" list the events that the mask does not hide, for comparison. The rows "hidden, host flux >= 1e5, sep < 40 px" restrict the hidden events to those with a host that the correction can use.

The template resolves 2 of the 130 hidden F212N leftovers, of which it predicts 61, and 46 of the 307 hidden F212N craters, of which it predicts 197. The median depth of the predicted craters drops from 151 to 115 MJy/sr. In F480M it resolves 1 of the 248 leftovers, with a median peak of 1289 MJy/sr that changes to 1259, and none of the 26 craters. It deepens 3 F480M craters to more than 125 % of their depth.

### By the smallest K that hides the event and by host flux

The cells list resolved / N. The rows are the smallest K that covers the event (k_needed), the columns the flux_fit of the host.

#### F212N leftovers

| k_needed | <1e5 | 1e5-3e5 | 3e5-1e6 | >=1e6 | all |
|---|---|---|---|---|---|
| <=1 | 0 / 19 | 0 / 1 | 0 / 8 | 0 / 4 | 0 / 32 |
| 1-2 | 1 / 23 | 1 / 12 | 0 / 6 | 0 / 6 | 2 / 47 |
| 2-3 | 0 / 6 | 0 / 2 | 0 / 4 | 0 / 3 | 0 / 15 |
| 3-4 | 0 / 1 | 0 / 2 | 0 / 2 | 0 / 3 | 0 / 8 |
| >4 | 0 / 20 | 0 / 3 | 0 / 3 | 0 / 2 | 0 / 28 |

#### F212N craters

| k_needed | <1e5 | 1e5-3e5 | 3e5-1e6 | >=1e6 | all |
|---|---|---|---|---|---|
| <=1 | 0 / 41 | 0 / 6 | 0 / 3 | 2 / 13 | 2 / 63 |
| 1-2 | 0 / 2 | 0 / 1 | 0 / 4 | 26 / 118 | 26 / 125 |
| 2-3 | 0 / 2 | 0 / 0 | 1 / 2 | 15 / 36 | 16 / 40 |
| 3-4 | 0 / 0 | 0 / 0 | 0 / 2 | 2 / 20 | 2 / 22 |
| >4 | 0 / 34 | 0 / 7 | 0 / 7 | 0 / 9 | 0 / 57 |

#### F480M leftovers

| k_needed | <1e5 | 1e5-3e5 | 3e5-1e6 | >=1e6 | all |
|---|---|---|---|---|---|
| <=1 | 0 / 37 | 0 / 34 | 1 / 41 | 0 / 103 | 1 / 215 |
| 1-2 | 0 / 7 | 0 / 0 | 0 / 1 | 0 / 1 | 0 / 9 |
| 2-3 | 0 / 0 | 0 / 2 | 0 / 0 | 0 / 1 | 0 / 3 |
| 3-4 | 0 / 1 | 0 / 0 | 0 / 1 | 0 / 0 | 0 / 2 |
| >4 | 0 / 10 | 0 / 3 | 0 / 5 | 0 / 1 | 0 / 19 |

#### F480M craters

| k_needed | <1e5 | 1e5-3e5 | 3e5-1e6 | >=1e6 | all |
|---|---|---|---|---|---|
| <=1 | 0 / 8 | 0 / 7 | 0 / 7 | 0 / 1 | 0 / 23 |
| 1-2 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 2-3 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 1 | 0 / 1 |
| 3-4 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| >4 | 0 / 1 | 0 / 0 | 0 / 0 | 0 / 1 | 0 / 2 |

### By separation from the host

The tables restrict the hidden events to those with a host of flux_fit of at least 1e5. The separation is in mosaic pixels, which equal native detector pixels to first order. C@ext is the correction at the pixel of the extremum (a positive value reduces a leftover, a negative value fills a crater).

#### F212N leftovers

| host flux | sep (px) | N | resolved | halved | worse | median value | median corrected | median C@ext |
|---|---|---|---|---|---|---|---|---|
| 1e5-1e6 | 0-5 | 3 | 0 | 0 | 0 | 29682 | 29682 | +0 |
| 1e5-1e6 | 5-10 | 22 | 1 | 0 | 2 | 605 | 608 | +3 |
| 1e5-1e6 | 10-15 | 4 | 0 | 0 | 0 | 358 | 352 | +6 |
| 1e5-1e6 | 15-20 | 7 | 0 | 0 | 0 | 589 | 582 | +4 |
| 1e5-1e6 | 20-30 | 1 | 0 | 0 | 0 | 552 | 552 | -0 |
| 1e5-1e6 | 30-40 | 1 | 0 | 0 | 0 | 30151 | 30153 | -1 |
| >=1e6 | 5-10 | 1 | 0 | 0 | 0 | 36850 | 36539 | +311 |
| >=1e6 | 10-15 | 5 | 0 | 0 | 0 | 765 | 687 | +81 |
| >=1e6 | 15-20 | 2 | 0 | 0 | 0 | 949 | 955 | +65 |
| >=1e6 | 20-30 | 3 | 0 | 0 | 0 | 193 | 226 | -17 |
| >=1e6 | 30-40 | 1 | 0 | 0 | 0 | 175 | 152 | +23 |

#### F212N craters

| host flux | sep (px) | N | resolved | halved | worse | median value | median corrected | median C@ext |
|---|---|---|---|---|---|---|---|---|
| 1e5-1e6 | 0-5 | 8 | 0 | 0 | 0 | 3314 | 3286 | -231 |
| 1e5-1e6 | 5-10 | 4 | 0 | 1 | 0 | 137 | 149 | +2 |
| 1e5-1e6 | 10-15 | 3 | 0 | 0 | 0 | 77 | 78 | +2 |
| 1e5-1e6 | 15-20 | 4 | 1 | 1 | 0 | 89 | 89 | -1 |
| 1e5-1e6 | 20-30 | 1 | 0 | 0 | 1 | 68 | 99 | +17 |
| 1e5-1e6 | 30-40 | 3 | 0 | 0 | 0 | 122 | 122 | -1 |
| >=1e6 | 10-15 | 6 | 0 | 0 | 1 | 215 | 243 | -67 |
| >=1e6 | 15-20 | 136 | 38 | 71 | 4 | 161 | 84 | -173 |
| >=1e6 | 20-30 | 4 | 1 | 4 | 0 | 277 | 111 | -230 |
| >=1e6 | 30-40 | 10 | 6 | 8 | 0 | 145 | 45 | -157 |

#### F480M leftovers

| host flux | sep (px) | N | resolved | halved | worse | median value | median corrected | median C@ext |
|---|---|---|---|---|---|---|---|---|
| 1e5-1e6 | 0-5 | 30 | 0 | 0 | 0 | 1387 | 1386 | +0 |
| 1e5-1e6 | 5-10 | 44 | 0 | 0 | 0 | 1322 | 1337 | +0 |
| 1e5-1e6 | 10-15 | 3 | 1 | 0 | 0 | 1096 | 1096 | +15 |
| 1e5-1e6 | 15-20 | 1 | 0 | 0 | 0 | 1922 | 1922 | +0 |
| 1e5-1e6 | 30-40 | 1 | 0 | 0 | 0 | 233 | 233 | +0 |
| >=1e6 | 5-10 | 89 | 0 | 0 | 0 | 1718 | 1666 | +0 |
| >=1e6 | 10-15 | 14 | 0 | 0 | 0 | 1848 | 1848 | +0 |
| >=1e6 | 15-20 | 1 | 0 | 0 | 0 | 1411 | 1411 | +0 |

#### F480M craters

| host flux | sep (px) | N | resolved | halved | worse | median value | median corrected | median C@ext |
|---|---|---|---|---|---|---|---|---|
| 1e5-1e6 | 0-5 | 13 | 0 | 0 | 3 | 385 | 610 | -39 |
| 1e5-1e6 | 5-10 | 1 | 0 | 0 | 0 | 147 | 147 | +0 |
| >=1e6 | 10-15 | 1 | 0 | 0 | 0 | 156 | 115 | -45 |

Of the 46 F212N craters that the template resolves, 45 have a host of flux_fit of at least 1e6 at 15 to 40 px (38, 1 and 6 at 15 to 20, 20 to 30 and 30 to 40 px), and the remaining one has a host of flux_fit 1e5 to 1e6 at 15 to 20 px. Of the 85 halved craters, 83 belong to hosts of at least 1e6 at 15 to 40 px as well. The 136 craters with a host of at least 1e6 at 15 to 20 px lie within the K = 4 disc of the host (k_needed 0.69 to 3.08, median 1.41), and all of them also lie within ring tier 1.

![Replay and pixel-level clearing](figures/E_decision.png)

*Left and middle columns: the share of dip pixels (≤ −500 MJy/sr, left) and excess pixels (≥ +500 MJy/sr, middle) that the 2-D template clears, against the radius of the annulus group, for each flux bin (groups with at least 20 pixels before the correction; the dotted line marks 70 %). Right column: the leftover peak or crater depth of the hidden events in e7nm against its value after the template correction (solid line: no change; dashed line: half; dotted lines: the scan thresholds of 100 MJy/sr for leftovers and 50 MJy/sr for craters). F212N top row, F480M bottom row. The plot clips the corrected value at 1 MJy/sr. The right panels show the 61 / 197 F212N and 192 / 17 F480M hidden leftovers and craters with a corrected row in the box.*

### Ring tiers

The ring tiers hide no event on their own. The table counts the events that only ring tier 1 (25 px around rows of flux_fit of at least 1e6) or only ring tier 2 (8 px around rows of at least 3e4) hides, and that would reappear if the radius were R'.

| band | tier | R' (px) | reappearing leftovers | resolved by template | reappearing craters | resolved by template |
|---|---|---|---|---|---|---|
| F212N | R1 | 20 | 0 | 0 | 0 | 0 |
| F212N | R1 | 15 | 0 | 0 | 0 | 0 |
| F212N | R1 | 10 | 0 | 0 | 0 | 0 |
| F212N | R2 | 6 | 0 | 0 | 0 | 0 |
| F212N | R2 | 4 | 0 | 0 | 0 | 0 |
| F480M | R1 | 20 | 0 | 0 | 0 | 0 |
| F480M | R1 | 15 | 0 | 0 | 0 | 0 |
| F480M | R1 | 10 | 0 | 0 | 0 | 0 |
| F480M | R2 | 6 | 0 | 0 | 0 | 0 |
| F480M | R2 | 4 | 0 | 0 | 0 | 0 |

Ring tier 1 hides 0.26 to 0.89 % of the finite pixels of an F212N tile (0.11 to 0.79 % in F480M), and its marginal area beyond all other components at K = 4 is 0.007 to 0.023 % in F212N (0.000 % in F480M). No event reappears when ring tier 1 is cut to 20, 15 or 10 px with K = 4 kept, and none reappears when ring tier 2 is cut to 6 or 4 px, in either band.

## Lowering K

### Accounting from the replay

Lowering K from 4 to K' uncovers the hidden events whose smallest covering K lies above K' and that no other component of the mask hides. The tables count these events (an event that only the rejected-satstar footprints hide stays hidden at every K' and is not counted) and give the number that the template resolves. The area saved is the range over the four tiles in percent of the tile.

#### F212N

| K' | area saved (% of tile, min-max) | reappearing leftovers | resolved by template | net leftovers | reappearing craters | resolved by template | net craters |
|---|---|---|---|---|---|---|---|
| 3 | 1.4-4.7 | 7 | 0 | 7 | 21 | 1 | 20 |
| 2 | 2.3-8.1 | 18 | 0 | 18 | 35 | 3 | 32 |
| 1 | 2.7-9.4 | 33 | 1 | 32 | 51 | 7 | 44 |
| 0 | 2.8-10.0 | 39 | 1 | 38 | 51 | 7 | 44 |

#### F480M

| K' | area saved (% of tile, min-max) | reappearing leftovers | resolved by template | net leftovers | reappearing craters | resolved by template | net craters |
|---|---|---|---|---|---|---|---|
| 3 | 2.5-7.7 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | 4.3-14.0 | 0 | 0 | 0 | 1 | 0 | 1 |
| 1 | 5.1-16.6 | 3 | 0 | 3 | 1 | 0 | 1 |
| 0 | 5.1-16.6 | 3 | 0 | 3 | 1 | 0 | 1 |

In F212N, K' = 3 saves 1.4 to 4.7 % of a tile and uncovers 7 leftovers and 21 craters, of which the template resolves 0 and 1. K' = 2 saves 2.3 to 8.1 % and uncovers 18 leftovers and 35 craters (template: 0 and 3). K' = 1 saves 2.7 to 9.4 % and uncovers 33 leftovers and 51 craters (template: 1 and 7). In F480M, K' = 3 uncovers 0 leftovers and 0 craters for 2.5 to 7.7 % of the tile, and K' = 2 uncovers 0 leftovers and 1 crater for 4.3 to 14.0 %. In F480M the DQ_SAT dilation covers 232 of the 248 hidden leftovers and 24 of the 26 hidden craters, so that only 3 of the leftovers and 1 of the craters depend on the K discs alone.

### Joint sweep of K' and the radius of ring tier 1

The joint sweep lowers K and the radius R1' of ring tier 1 together (R1' = 25 px is the recipe). A hidden event reappears when its smallest covering K exceeds K', ring tier 2, the DQ_SAT dilation and the edge band do not hide it, and it lies farther than R1' from every row of flux_fit of at least 1e6. A smaller R1' can only add reappearing events, so the row at R1' = 25 px of each K' is the lowest count of that K'.

#### F212N

Hidden events: 437 (130 leftovers, 307 craters); covered by at least one emulated mask component (events hidden only by the rejected-satstar footprints stay hidden at every K' and are left out): 434.

Area of ring tier 1 (flux >= 1e6, 25 px): 0.26-0.89 % of the finite pixels per tile; its marginal area beyond all other components at K = 4: 0.007-0.023 %.

| K' | R1' (px) | area saved by K' alone (% of tile) | reappearing leftovers | resolved | reappearing craters | resolved |
|---|---|---|---|---|---|---|
| 3 | 25 | 1.4-4.7 | 7 | 0 | 21 | 1 |
| 3 | 20 | n/a | 7 | 0 | 21 | 1 |
| 3 | 15 | n/a | 7 | 0 | 22 | 2 |
| 3 | 10 | n/a | 7 | 0 | 22 | 2 |
| 3 | 0 | n/a | 7 | 0 | 22 | 2 |
| 2 | 25 | 2.3-8.1 | 18 | 0 | 35 | 3 |
| 2 | 20 | n/a | 18 | 0 | 36 | 3 |
| 2 | 15 | n/a | 18 | 0 | 61 | 18 |
| 2 | 10 | n/a | 18 | 0 | 61 | 18 |
| 2 | 0 | n/a | 18 | 0 | 61 | 18 |
| 1 | 25 | 2.7-9.4 | 33 | 1 | 51 | 7 |
| 1 | 20 | n/a | 34 | 1 | 54 | 8 |
| 1 | 15 | n/a | 35 | 1 | 176 | 42 |
| 1 | 10 | n/a | 37 | 1 | 181 | 42 |
| 1 | 0 | n/a | 37 | 1 | 181 | 42 |

#### F480M

Hidden events: 274 (248 leftovers, 26 craters); covered by at least one emulated mask component (events hidden only by the rejected-satstar footprints stay hidden at every K' and are left out): 274.

Area of ring tier 1 (flux >= 1e6, 25 px): 0.11-0.79 % of the finite pixels per tile; its marginal area beyond all other components at K = 4: 0.000 % on every tile (rounded to three decimals).

| K' | R1' (px) | area saved by K' alone (% of tile) | reappearing leftovers | resolved | reappearing craters | resolved |
|---|---|---|---|---|---|---|
| 3 | 25 | 2.5-7.7 | 0 | 0 | 0 | 0 |
| 3 | 20 | n/a | 0 | 0 | 0 | 0 |
| 3 | 15 | n/a | 0 | 0 | 0 | 0 |
| 3 | 10 | n/a | 0 | 0 | 0 | 0 |
| 3 | 0 | n/a | 0 | 0 | 0 | 0 |
| 2 | 25 | 4.3-14.0 | 0 | 0 | 1 | 0 |
| 2 | 20 | n/a | 0 | 0 | 1 | 0 |
| 2 | 15 | n/a | 0 | 0 | 1 | 0 |
| 2 | 10 | n/a | 0 | 0 | 1 | 0 |
| 2 | 0 | n/a | 0 | 0 | 1 | 0 |
| 1 | 25 | 5.1-16.6 | 3 | 0 | 1 | 0 |
| 1 | 20 | n/a | 3 | 0 | 1 | 0 |
| 1 | 15 | n/a | 3 | 0 | 1 | 0 |
| 1 | 10 | n/a | 3 | 0 | 1 | 0 |
| 1 | 0 | n/a | 3 | 0 | 1 | 0 |

In F212N, shrinking ring tier 1 uncovers craters only when K is lowered as well. With K' = 2, R1' = 15 px uncovers 18 leftovers and 61 craters (the template resolves 0 and 18), against 18 leftovers and 35 craters at R1' = 25 px. With K' = 1, R1' = 15 px uncovers 35 leftovers and 176 craters (template: 1 and 42), against 33 and 51 at R1' = 25 px. The craters at 15 to 20 px from hosts of flux_fit of at least 1e6 lie inside both the K discs and ring tier 1, so lowering only one of the two components leaves them hidden and lowering both uncovers them. The tables of `results/joint_sweep.md` list the reappearing events by host flux and by separation over r_sat.

### F480M render test of K

The accounting counts events of the unmasked render. The render test measures the change directly. It renders the F480M residual mosaics of the four tiles again from the catalogs of the opt arm of the e7 run with K = 3 and K = 2, every other mask setting as in the recipe (the K test changes only the KFAC setting), and counts leftovers and craters as in the section "How the counts are made". The K = 4 render of the test reproduces the render e7fin with no differing pixel. Nothing is refit: the masks act at render time only.

#### Masked share of the tile (%)

| render | o105 | o118 | o130 | o138 |
|:---|---:|---:|---:|---:|
| K = 4 (e7 recipe) | 23.327 | 11.425 | 8.360 | 10.188 |
| K = 3 | 15.578 | 7.808 | 5.889 | 6.985 |
| K = 2 | 9.298 | 5.023 | 4.038 | 4.564 |

Area saved against K = 4 (percentage points of the tile): K = 3: 7.75 / 3.62 / 2.47 / 3.20; K = 2: 14.03 / 6.40 / 4.32 / 5.62 (o105 / o118 / o130 / o138).

#### Counts

Leftovers: peak of the residual of at least the value in the column, residual over data above 0.7. Craters: depth of at least the value in the column and depth over model above 0.3.

| render | tile | leftovers >= 50 | >= 100 | >= 200 | >= 500 | >= 1000 | craters >= 50 | >= 200 | >= 500 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| unmasked render | o105 | 199 | 133 | 126 | 99 | 77 | 20 | 12 | 8 |
| K = 4 (e7 recipe) | o105 | 49 | 2 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | o105 | 53 | 2 | 0 | 0 | 0 | 1 | 0 | 0 |
| K = 2 | o105 | 59 | 3 | 0 | 0 | 0 | 2 | 0 | 0 |
| unmasked render | o118 | 111 | 63 | 51 | 45 | 36 | 5 | 4 | 3 |
| K = 4 (e7 recipe) | o118 | 44 | 6 | 1 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | o118 | 45 | 6 | 1 | 0 | 0 | 0 | 0 | 0 |
| K = 2 | o118 | 48 | 6 | 1 | 0 | 0 | 1 | 0 | 0 |
| unmasked render | o130 | 82 | 26 | 18 | 14 | 11 | 1 | 0 | 0 |
| K = 4 (e7 recipe) | o130 | 53 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | o130 | 53 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 2 | o130 | 54 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| unmasked render | o138 | 89 | 43 | 36 | 35 | 32 | 0 | 0 | 0 |
| K = 4 (e7 recipe) | o138 | 40 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | o138 | 43 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |
| K = 2 | o138 | 46 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |
| unmasked render | four tiles | 481 | 265 | 231 | 193 | 156 | 26 | 16 | 11 |
| K = 4 (e7 recipe) | four tiles | 186 | 17 | 1 | 0 | 0 | 0 | 0 | 0 |
| K = 3 | four tiles | 194 | 17 | 1 | 0 | 0 | 1 | 0 | 0 |
| K = 2 | four tiles | 207 | 18 | 1 | 0 | 0 | 3 | 0 | 0 |

#### Events that appear when K is lowered

Leftovers of at least 50 MJy/sr and craters of at least 50 MJy/sr listed in the K = 3 or K = 2 render with no counterpart within 0.094 arcsec in the K = 4 render. In the other direction, every leftover of at least 50 MJy/sr of the K = 4 render has a counterpart within 0.094 arcsec in the K = 3 render and in the K = 2 render, with a peak between 0.5 and 1.5 times its K = 4 peak. The K = 4 render lists no crater of at least 50 MJy/sr. The mosaic pixel is the pixel of the F480M mosaic of the tile. The last column is "yes" when the unmasked render lists an event within 0.094 arcsec, which is then an event that the K = 4 mask hides and a smaller K lets through; it is "no" when the unmasked render has no such event, so that the listing comes from the render itself (its NaN pattern and block statistics).

| K | tile | kind | mosaic pixel (x, y) | class of the leftover, or distance of the nearest vetted row of the crater | peak (leftover) or depth (crater), MJy/sr | listed in the unmasked render |
|---:|:---|:---|:---|:---|---:|:---|
| 3 | o105 | leftover | (3308, 47) | SATSTAR_NEAR | 63 | yes |
| 3 | o105 | leftover | (1213, 30) | VETTED_BUT_UNSUBTRACTED | 56 | yes |
| 3 | o105 | leftover | (5254, 1736) | SATSTAR_NEAR | 53 | yes |
| 3 | o105 | leftover | (3385, 1489) | NOT_IN_M7_CATALOG | 50 | yes |
| 3 | o105 | crater | (667, 775) | 0.024 arcsec | 52 | no |
| 3 | o118 | leftover | (2128, 1103) | NOT_IN_M7_CATALOG | 59 | yes |
| 3 | o138 | leftover | (328, 2010) | VETTED_BUT_UNSUBTRACTED | 84 | yes |
| 3 | o138 | leftover | (331, 1838) | NOT_IN_M7_CATALOG | 71 | yes |
| 3 | o138 | leftover | (3102, 962) | VETTED_BUT_UNSUBTRACTED | 58 | yes |
| 2 | o105 | leftover | (5455, 1501) | VETTED_OUT | 118 | no |
| 2 | o105 | leftover | (891, 2191) | SATSTAR_NEAR | 83 | yes |
| 2 | o105 | leftover | (4198, 1560) | NOT_IN_M7_CATALOG | 72 | yes |
| 2 | o105 | leftover | (3407, 1966) | SATSTAR_NEAR | 66 | no |
| 2 | o105 | leftover | (3927, 1713) | SATSTAR_NEAR | 66 | yes |
| 2 | o105 | leftover | (3308, 47) | SATSTAR_NEAR | 63 | yes |
| 2 | o105 | leftover | (5254, 1735) | SATSTAR_NEAR | 61 | yes |
| 2 | o105 | leftover | (4200, 1556) | NOT_IN_M7_CATALOG | 58 | yes |
| 2 | o105 | leftover | (1213, 30) | VETTED_BUT_UNSUBTRACTED | 56 | yes |
| 2 | o105 | leftover | (3385, 1489) | NOT_IN_M7_CATALOG | 50 | yes |
| 2 | o105 | crater | (5473, 1537) | 0.968 arcsec | 117 | no |
| 2 | o105 | crater | (509, 354) | 1.112 arcsec | 105 | yes |
| 2 | o118 | leftover | (703, 89) | NOT_IN_M7_CATALOG | 77 | no |
| 2 | o118 | leftover | (2548, 41) | VETTED_BUT_UNSUBTRACTED | 77 | yes |
| 2 | o118 | leftover | (329, 1838) | SATSTAR_NEAR | 60 | yes |
| 2 | o118 | leftover | (2128, 1103) | NOT_IN_M7_CATALOG | 59 | yes |
| 2 | o118 | crater | (4532, 474) | 0.832 arcsec | 79 | no |
| 2 | o130 | leftover | (5518, 1605) | NOT_IN_M7_CATALOG | 77 | yes |
| 2 | o138 | leftover | (2505, 90) | NOT_IN_M7_CATALOG | 90 | yes |
| 2 | o138 | leftover | (328, 2010) | VETTED_BUT_UNSUBTRACTED | 84 | yes |
| 2 | o138 | leftover | (331, 1838) | NOT_IN_M7_CATALOG | 71 | yes |
| 2 | o138 | leftover | (3570, 2130) | VETTED_OUT | 70 | yes |
| 2 | o138 | leftover | (3102, 962) | VETTED_BUT_UNSUBTRACTED | 58 | yes |
| 2 | o138 | leftover | (5422, 1040) | NOT_IN_M7_CATALOG | 57 | yes |

Totals over the four tiles: K = 3 adds 8 leftovers and 1 crater; K = 2 adds 21 leftovers and 3 craters. Of these, the unmasked render does not list 0 leftovers and 1 crater (K = 3) and 3 leftovers and 2 craters (K = 2). Every leftover of the K = 3 list is in the K = 2 list (one of them 1 px away); the crater at (667, 775) of the K = 3 list has a depth below 50 MJy/sr at K = 2.

The four-tile counts give, for K = 4 / K = 3 / K = 2, 186 / 194 / 207 leftovers of at least 50 MJy/sr, 17 / 17 / 18 leftovers of at least 100 MJy/sr, 1 / 1 / 1 of at least 200 MJy/sr, none of at least 500 MJy/sr in any of the three renders, and 0 / 1 / 3 craters deeper than 50 MJy/sr, none deeper than 200 MJy/sr. For comparison the unmasked render lists 265 leftovers of at least 100 MJy/sr and 26 craters.

K = 3 saves 7.75 / 3.62 / 2.47 / 3.20 percentage points of the tile (o105 / o118 / o130 / o138). It adds 8 leftovers with peaks of 50 to 84 MJy/sr, none of them of 100 or more, and 1 crater of depth 52 MJy/sr. K = 2 saves 14.03 / 6.40 / 4.32 / 5.62 percentage points. It adds 21 leftovers with peaks of 50 to 118 MJy/sr, 1 of them of 100 or more, and 3 craters of depths 117, 105 and 79 MJy/sr. The unmasked render does not list 0 leftovers and 1 crater of the K = 3 additions, nor 3 leftovers and 2 craters of the K = 2 additions.

The accounting counts leftovers of at least 100 MJy/sr and craters deeper than 50 MJy/sr, and predicts 0 leftovers and 0 craters at K' = 3 and 0 leftovers and 1 crater at K' = 2. The render lists 0 additional leftovers of at least 100 MJy/sr and 1 additional crater at K = 3, and 1 additional leftover of at least 100 MJy/sr and 3 additional craters at K = 2. The differences from the accounting are therefore 0 leftovers and 1 crater at K = 3, and 1 leftover and 2 craters at K = 2. The crater of the accounting at K' = 2 lies at o105 (509, 354) (depth 105 MJy/sr in the unmasked render), and the render test lists it at K = 2 as the crater of depth 105 MJy/sr that the unmasked render also lists. The leftover of at least 100 MJy/sr that the render adds at K = 2 is not listed in the unmasked render, and the other added leftovers have peaks of 50 to 90 MJy/sr, below the cut of the accounting. A listing close to a threshold can flip between two renders.

## Hidden events without a satstar row within K = 4

An event has no K = 4 host when its k_needed exceeds 4 or when no consolidated satstar row with a saturated area lies near it. The table counts these events, per band and kind, by the components of the mask that cover the peak pixel (derived from `results/hidden_events.csv`).

| band | kind | components that cover the peak pixel | events |
|---|---|---|---|
| F212N | leftovers | E | 23 |
| F212N | leftovers | none (rejected footprint or unexplained) | 3 |
| F212N | leftovers | D | 2 |
| F212N | leftovers | all | 28 |
| F212N | craters | D | 57 |
| F212N | craters | all | 57 |
| F480M | leftovers | E | 11 |
| F480M | leftovers | D | 5 |
| F480M | leftovers | D+E | 3 |
| F480M | leftovers | all | 19 |
| F480M | craters | D+E | 1 |
| F480M | craters | E | 1 |
| F480M | craters | all | 2 |

All 57 F212N craters without a K = 4 host are covered by the DQ_SAT dilation and by no other emulated component. Their depths in the unmasked render e7nm have a median of 103 MJy/sr and a range of 51 to 489 MJy/sr. The rejected-satstar footprints are not emulated, so the table does not show whether they cover these craters as well. Beyond the other emulated components, the DQ_SAT dilation hides 0.24 to 0.29 % of the finite pixels of an F212N tile.

Of the hidden leftovers, 16 in F212N and 16 in F480M are of the class NOT_IN_M7_CATALOG, which means that no consolidated satstar fit lies within 1.0 arcsec and no vetted or raw m7 row lies within max(1 FWHM, 0.06 arcsec). The next table lists the components that cover them.

| band | components that cover the peak pixel | leftovers |
|---|---|---|
| F212N | E | 11 |
| F212N | D | 2 |
| F212N | K | 2 |
| F212N | none (rejected footprint or unexplained) | 1 |
| F212N | all | 16 |
| F480M | E | 7 |
| F480M | D | 4 |
| F480M | D+E | 2 |
| F480M | K+D | 2 |
| F480M | K+E | 1 |
| F480M | all | 16 |

The edge band alone covers 11 of the 16 F212N leftovers and 7 of the 16 F480M leftovers of this class. This study does not examine why the satstar fitter or the m7 catalog has no row near the events of either table.

## Decision metrics

Four measurements decide whether the template can take over a mask component.

1. **Radius range.** A radius range passes when the template removes at least 70 % of the variance and clears at least 70 % of the excess pixels and of the dip pixels beyond ±500 MJy/sr. None of the 16 combinations of band, template and flux bin has such a range (section "Radius ranges and pixel counts").
2. **Dips and excess pixels.** In the F212N hold-out test the 2-D template lowers the number of excess pixels of the ring of 6 to 16 px by 59 % and the number of dip pixels of the ring of 12 to 20 px by 63 %. It raises the number of core excess pixels by 203 % and the number of dip pixels of the 6 to 16 px ring by 51 %. Four of the six zone counts fall and two rise (section "Radius ranges and pixel counts").
3. **Hidden events where the template works.** Of the 46 F212N craters that the template resolves and the 85 that it halves, 45 and 83 belong to a host with flux_fit of at least 1e6 at 15 to 40 px. That zone holds 150 craters and 6 leftovers of the 437 hidden F212N events, and the template neither resolves nor halves any of the 6 leftovers. The 136 craters at 15 to 20 px lie inside the K = 4 discs and inside ring tier 1. Ring tier 1 hides no event on its own, so the craters reappear only when K and ring tier 1 are reduced together (section "Lowering K").
4. **Cost of the components.** Lowering K from 4 to 3 in F212N saves 1.4 to 4.7 % of a tile and uncovers 7 leftovers and 21 craters, of which the template resolves 0 and 1. Ring tier 1 hides 0.26 to 0.89 % of the finite pixels of an F212N tile, and 0.007 to 0.023 % that no other component hides.

**Recommendation.** At the events that the e7 mask hides, the template resolves 2 of 130 F212N leftovers and 1 of 248 F480M leftovers, and no radius range passes the criterion of item 1. The recipe of the e7 run therefore keeps K = 4 and the ring tiers. A model that replaces the masks could be a per-star shape model in the satstar fitter; this study did not test one.

## Caveats and open items

### Caveats of the template study

- **Isolated training stars.** The training stars have no neighbour of flux_fit 1e4 or more and 0.1 times the host or more within 40 px, and the hidden events are not selected by that rule. The hold-out test therefore does not bound the effect of the template at the events. The replay measures that effect directly (section "Replay at the hidden events").
- **Approximations of the replay.** The replay weights the input frames equally and maps the mosaic pixel to the nearest detector pixel. Two checks of this geometry were made on o105 F480M only (`results/geometry_check.md`), and the fit rms of the other tiles and of F212N is in the same file. On one exposure with 438 satstar rows, the detector offset that the Jacobian predicts between two rows 3 to 80 det px apart has an rms error of 0.073 px in x and 0.075 px in y (978 pairs). The mosaic residual of 68 isolated stars, regressed on the mean over 12 input frames of the per-frame residual at the mapped pixel (no template), has a slope of 0.87 to 0.97 and a correlation of 0.91 to 0.99 at the rings of 5.5 to 20.0 px, where a slope of 1 would be exact. Only rows with flux_fit of at least 1e5, fit flag 0, 1 or 17 and a distance below 40 detector px are corrected, so 69 of the 130 hidden F212N leftovers have no corrected row in their box. A template for rows of 3e4 to 1e5 was not built. The flux bin 1e5 to 3e5, which holds the faintest corrected rows, removes 0 to 5 % of the variance of the held-out F212N stars in the four annulus groups.
- **Neighbours of the host.** Craters at fainter catalogued neighbours of a saturated star may come from an inflated flux fit of that neighbour. The template is an additive term for the host and does not change the model of the neighbour. This hypothesis was not tested.
- **F480M sample size.** The F480M flux bins 1e6 to 3e6 and above 3e6 hold 192 and 68 usable stars, and the learning curve of the 1e6 to 3e6 bin is still rising. The free-amplitude F480M values (44 % at 5 to 10 px) rest on 192 stars with one amplitude fitted per star, and were not replayed at the events.
- **Pixel counts.** The pixel counts at ±500 MJy/sr use the residual of the detector frame, which includes a local background offset of 3 to 6 MJy/sr. The variance tables subtract the median of the 32 to 40 px annulus first.
- **Scans of K.** The K' scans change only the K disc component and count an event by the peak pixel of the unmasked render. The rejected-satstar footprints are not emulated. Of the hidden F212N leftovers, 3 lie outside every emulated component, so only those footprints (or a threshold flip between the two renders) can hide them.
- **Not tried.** Templates conditioned on the exposure (group count, depth of the ramp saturation) or on the background level, and a joint model of the host and its neighbours.

### Open items

- **F480M K.** The e7 recipe uses K = 4 in both bands. The render test above gives the counts at K = 3 and K = 2 for F480M. No recipe change has been made.
- **F212N K.** Lowering K to 3 uncovers 7 leftovers and 21 craters, of which the template resolves 0 and 1 (section "Lowering K").
- **Events without a K = 4 host.** The 57 F212N craters that only the DQ_SAT dilation covers and the NOT_IN_M7_CATALOG leftovers are not explained by this study.

## Files

The `results/` folder holds the tables of this study as Markdown files. The table lines of this README are copies of lines of these files.

| file | content |
|---|---|
| `results/hidden_events.md` | mask area per component, K sweep, hidden events by smallest K, host flux, class and covering components |
| `results/hidden_events.csv` | one row per hidden event, listed below |
| `results/stamps_and_templates.md` | stamps, isolated stars per detector, flux bin and tile |
| `results/holdout_variance.md` | variance removed per flux bin and annulus group, with the medians and robust sigmas of y |
| `results/holdout_stars.md` | star-level counts of the hold-out test |
| `results/holdout_pixels.md` | pixel counts beyond ±T before and after the correction, per zone |
| `results/template_variants_coarse.md` | variance removed by the template variants |
| `results/training_threshold.md` | pooled templates against the bin template |
| `results/learning_curve.md` | variance removed against the fraction of the training half |
| `results/tile_transfer.md` | templates trained on one tile and tested on another |
| `results/rsat_bins_F212N.md`, `results/rsat_bins_F480M.md` | templates per bin of r_sat |
| `results/radius_ranges.md` | variance removed and pixel shares cleared per radius range |
| `results/event_replay.md` | replay of the template at the hidden events, by K, flux and separation, and the K' accounting |
| `results/joint_sweep.md` | joint sweep of K' and the radius of ring tier 1 |
| `results/mosaic_closure.md` | closure test of the template in the unmasked render |
| `results/closure_azimuth_halves.md` | closure test split by the parity of the azimuth index |
| `results/geometry_check.md` | accuracy of the detector-position mapping and of the frame average of the replay |
| `results/f480m_k_render_test.md` | F480M renders with K = 3 and K = 2 |

Columns of `results/hidden_events.csv`: band; kind (leftover or crater); tile; x and y (mosaic pixel of the peak pixel in e7nm); value (peak of a leftover or depth of a crater, MJy/sr); cls (class of a leftover); host_flux, host_rsat_native_px and host_sep_mosaic_px (flux_fit, r_sat and separation of the host row); host_sep_over_rsat; k_needed; host_nfit (frames in which the host is fitted); n_cover (frames that cover the event); covers (components K, R1, R2, D and E that cover the peak pixel, as a concatenated string; a dash means none); dR1, dR2, dD and dE (distance of the peak pixel to the edge of each component, in mosaic pixels); nan_at_peak (the e7fin render has no value at the peak pixel); model_peak and data_peak (MJy/sr).

The figures in `figures/` are `A_hidden_hist.png`, `B_templates_F212N.png`, `B_templates_F480M.png`, `C_radial.png`, `C_stamps.png` and `E_decision.png`. The scripts that made the tables and figures are not committed.
