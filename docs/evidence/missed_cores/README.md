# Missed cores: the catalogue stage at which hidden events lose their row

The footprint mask of the e7 recipe (PR #1396) hides residual events of the four-tile products at render time. The mask-template study (PR #1397) lists 711 hidden events and leaves open why 57 hidden F212N craters lie outside the K = 4 discs of the satstar rows and why 32 hidden leftovers have no m7 row at the event (class NOT_IN_M7_CATALOG). This folder holds a read-only study of 149 hidden events: those 57 craters, those 32 leftovers, and 60 F212N leftovers whose host is fainter than flux_fit 1e5. For each event it reads the rows of the catalogue chain, the per-frame tables and the frames, and names the first stage at which the event has no usable row. It also measures how many events four candidate fixes could clear at most. No pipeline code changes. The tables are copies of lines of the files in `results/`, the figures are in `figures/`, and the scripts that made them are not committed.

## Result

- **S1, the 57 F212N craters, are consistent with single-exposure cosmic-ray snowballs.** Each event has exactly one landing frame. The landing component is a SATURATED disc of 9 to 171 px with JUMP_DET pixels in all 57 events, and its lowest pixel lies 28.2 to 118.8 ERR below zero. The satstar finder accepts no row on them: 38 events have a severity-dropped row on the landing component, 19 a row rejected after the fit and 0 an accepted row. The negative-pixel mask of PR #1360 leaves SATURATED pixels in place, so these pixels reach the mosaic. In e7fin the DQ_SAT dilation is the only mask component that covers their peak pixel.
- **S2 and S3, the 32 NOT_IN_M7_CATALOG leftovers, lose their row at several stages.** Of them, 19 are EDGE_NO_M7_ROW events at the footprint edge without an m7 raw row. Of the others, 2 sit on satstar rows that the finder drops at the severity gate and 4 on satstar rows rejected after the fit; 3 are removed by the seed-companion cut, 1 lies in the wing of a rejected satstar fit and 3 are unexplained.
- **S4, the 60 F212N leftovers with a host fainter than flux_fit 1e5, lose their row mostly at the footprint edge, in the seed build and in the merge.** Of them, 16 lie at the footprint edge, 13 are removed by the seed-companion cut, 10 have a per-frame DAO row that the merge overwrites with a satstar row, 1 loses its m7 raw row at vetting, 1 lies in the wing of a rejected satstar fit and 19 are unexplained.
- **Upper bounds of the candidate fixes.** Fixes A to C could clear at most 79 of the 149 events (53.0 %), and A to D at most 82 (55.0 %). These are bounds from event lists, a one-frame proxy and one-frame replays; no fix was rendered. The 37 edge events stay with the edge band of the mask. The 22 unexplained events are 3.1 % of the 711 hidden events of the e7 run.

## Terms

**Products.** The e7 run is the four-tile run of PR #1396 on the tiles o105, o118, o130 and o138 of the gc-treasury program 10678, in F212N and F480M. This study reads its opt arm, the arm with the optional switches on; the section "Settings" lists the values it refers to. e7nm is the render of the opt-arm catalogues without the footprint mask, and e7fin is the same render with the mask of the e7 recipe.

**Events.** A leftover is a residual peak above 0.7 times the data peak and above 50 MJy/sr. A crater is a residual dip deeper than 50 MJy/sr and deeper than 0.3 times the model peak. A hidden event is a leftover of 100 MJy/sr or more, or a crater deeper than 50 MJy/sr, that e7nm lists and e7fin does not list within 0.094 arcsec. The value of an event is the residual peak of a leftover or the depth of a crater in e7nm, in MJy/sr. The list of hidden events and their columns come from the mask-template study, PR #1397.

**Leftover classes of PR #1397.** The first matching rule gives the class. SATSTAR_NEAR: a consolidated satstar row lies within 1.0 arcsec. VETTED_BUT_UNSUBTRACTED: an m7 vetted row lies within max(1 FWHM, 0.06 arcsec). VETTED_OUT: an m7 raw row lies within that radius. NOT_IN_M7_CATALOG: none of these.

**Host and mask components.** The host of an event is the consolidated satstar row with a saturated area that gives the smallest k_needed. r_sat is the saturation radius of a row, sqrt(saturated area / π). k_needed is (separation − 2 px) / r_sat, so the K disc of the host reaches the event when K is k_needed or more. The mask of the e7 recipe is the union of these components: K, discs of radius K r_sat + 2 px around the satstar rows, K = 4; R1, 25 px around rows of flux_fit 1e6 or more; R2, 8 px around rows of flux_fit 3e4 or more; the footprints of rejected satstar rows; D, the DQ_SAT dilation by 4 px of the SATURATED components of 4 px or more; and E, the band of 8 px along the footprint edge. The column covers of `events_cause.csv` concatenates the letters of the components that cover the peak pixel of the event; a dash means none.

**Catalogue chain.** An m6 vetted row is a row of the m6 vetted catalogue of the band. The seed is the input list of the m7 per-frame fits, built by `_build_m7_band_seed` in `jwst_gc_pipeline/photometry/cataloging.py`. The per-frame tables are the per-frame DAO table and the three satstar tables of each frame: accepted rows, rejected rows with their reject reason, and severity-dropped rows, which the satstar finder drops before the fit because the observed core peak lies below the severity floor of the band. The m7 raw catalogue is the merged catalogue of the per-frame rows; the merge function `replace_saturated` in `jwst_gc_pipeline/photometry/merge_catalogs.py` replaces DAO rows by satstar rows. The m7 vetted catalogue is the m7 raw catalogue after vetting. The consolidated satstar catalogue holds the satstar rows of the tile. fit_quality_gate and implied_peak_gate are the two reject reasons of the satstar fit that occur here.

**At the event.** A catalogue row is at the event within 0.05 arcsec in F212N and 0.10 arcsec in F480M. A per-frame DAO row is at the event within 1.5 detector px. Covering frames are the frames whose detector holds the event pixel. Contributing frames, the column n_cover of PR #1397, are the frames that contribute to the mosaic pixel; for some events they are fewer than the covering frames. dE is the distance of the event from the footprint edge in mosaic px.

**SATURATED components.** A SATURATED core of an event is a connected group of SATURATED pixels of 4 px or more within 3 detector px of the event in a covering frame. A landing component is a connected group of SATURATED pixels of 4 px or more in a covering frame, one of whose pixels maps onto the mosaic pixel of the event. Its frame is the landing frame. The satstar rows of a landing component are the rows of the per-frame satstar tables within 12 detector px of its centroid.

**Event sets.**

| set | band | definition | events | o105 | o118 | o130 | o138 |
|---|---|---|---|---|---|---|---|
| S1 | F212N | hidden F212N craters with k_needed above 4 | 57 | 9 | 18 | 22 | 8 |
| S2 | F212N | hidden F212N leftovers of the class NOT_IN_M7_CATALOG | 16 | 8 | 3 | 2 | 3 |
| S3 | F480M | hidden F480M leftovers of the class NOT_IN_M7_CATALOG | 16 | 5 | 7 | 3 | 1 |
| S4 | F212N | hidden F212N leftovers with host flux_fit below 1e5 and a class other than NOT_IN_M7_CATALOG | 60 | 38 | 4 | 7 | 11 |
| all |  |  | 149 | 60 | 32 | 34 | 23 |

**Cause classes.** A class names the stage of the chain m6 vetted, seed, per-frame fit, m7 raw, merge, vetting and render at which the event loses its usable row. The classes were assigned by rules on the rows at the event and checked by reading the stamps of the events. Where two definitions match, SEED_COMPANION_CUT comes before the satstar classes, and the satstar classes come before the edge classes.

| class | definition |
|---|---|
| SNOWBALL_NEG_SAT | S1 only. A landing component with a pixel at least 5 ERR below zero lands on the event. |
| EDGE_NO_M7_ROW | dE of 12 mosaic px or less, and no m7 raw row at the event. |
| EDGE_ROW_LOST_AT_VETTING | dE of 12 mosaic px or less, and an m7 raw row at the event that the m7 vetted catalogue lacks. |
| EDGE_M7_ROW_PRESENT | dE of 12 mosaic px or less, and an m7 vetted row at the event; the residual remains. |
| SATSTAR_SEVERITY_DROPPED | The SATURATED cores of the event have severity-dropped rows only, and no per-frame DAO row lies at the event. |
| SATSTAR_REJECTED_fit_quality | The SATURATED cores of the event have rows rejected at the fit_quality_gate and no accepted row. |
| SATSTAR_REJECTED_implied_peak | The SATURATED cores of the event have rows rejected at the implied_peak_gate and no accepted row. |
| NEIGHBOUR_OF_REJECTED_SATSTAR | The event lies in the wing of a star whose satstar fit is rejected at the fit_quality_gate. |
| SEED_COMPANION_CUT | An own-band m6 vetted row at the event, and no seed row; the companion rule of the seed build drops it. |
| COMPANION_OVERWRITTEN | F212N only. The second pass of `replace_saturated` records an overwritten per-frame DAO row whose position lies within 3 mosaic px of the event. |
| ROW_LOST_AT_VETTING | An m7 raw row at the event that the m7 vetted catalogue lacks. |
| ROW_LOST_AFTER_PERFRAME_DAO | A seed row and a per-frame DAO row at the event, no m7 raw row at the event, and a SATURATED core with an accepted satstar row; the stage between the per-frame fit and the m7 raw catalogue is not pinned. Unexplained. |
| HOST_CORE_RESIDUAL | The event lies at or beside the core of an accepted satstar host row, at 0.09 to 1.63 r_sat; the cause of the residual was not diagnosed. Unexplained. |
| NO_ROW_NEAR_HOST | No m6 vetted, seed or m7 raw row at the event, and a host row at 1.50 to 3.93 r_sat. Whether the residual is a faint star or PSF structure was not tested. Unexplained. |

The section "Unexplained events" defines the three unexplained classes in more detail.

## Counts

The hidden events of the e7 run, from PR #1397:

| band | leftovers | craters | events |
|---|---|---|---|
| F212N | 130 | 307 | 437 |
| F480M | 248 | 26 | 274 |
| all | 378 | 333 | 711 |

Cause classes by set:

| cause class | S1 F212N | S2 F212N | S3 F480M | S4 F212N | all |
|---|---|---|---|---|---|
| COMPANION_OVERWRITTEN |  |  |  | 10 | 10 |
| EDGE_M7_ROW_PRESENT |  |  |  | 1 | 1 |
| EDGE_NO_M7_ROW |  | 11 | 8 | 13 | 32 |
| EDGE_ROW_LOST_AT_VETTING |  |  |  | 2 | 2 |
| HOST_CORE_RESIDUAL |  |  | 1 | 3 | 4 |
| NEIGHBOUR_OF_REJECTED_SATSTAR |  | 1 |  | 1 | 2 |
| NO_ROW_NEAR_HOST |  | 2 |  | 14 | 16 |
| ROW_LOST_AFTER_PERFRAME_DAO |  |  |  | 2 | 2 |
| ROW_LOST_AT_VETTING |  |  |  | 1 | 1 |
| SATSTAR_REJECTED_fit_quality |  | 2 |  |  | 2 |
| SATSTAR_REJECTED_implied_peak |  |  | 2 |  | 2 |
| SATSTAR_SEVERITY_DROPPED |  |  | 2 |  | 2 |
| SEED_COMPANION_CUT |  |  | 3 | 13 | 16 |
| SNOWBALL_NEG_SAT | 57 |  |  |  | 57 |
| total | 57 | 16 | 16 | 60 | 149 |
| of which unexplained | 0 | 2 | 1 | 19 | 22 |

![Cause class of the hidden events by set](figures/cause_classes.png)

*Figure: cause class of the 149 events, one bar per set, with the number of events on each segment of 3 or more. The counts are those of the table above.*

The value of the events by set, in MJy/sr:

| set | band | events | min | median | max |
|---|---|---|---|---|---|
| S1 | F212N | 57 | 51.2 | 103 | 489 |
| S2 | F212N | 16 | 102 | 236 | 4.31e4 |
| S3 | F480M | 16 | 103 | 219 | 1922 |
| S4 | F212N | 60 | 100 | 187 | 2690 |

The sets overlap in space. There are 30 pairs of events within 13 mosaic px of each other in the same tile and band, 7 of them inside S1, and 38 events belong to at least one pair. Two events of a pair may come from one source, so the counts above can count one source twice.

S2 and S4 together hold the 69 F212N leftovers with a host fainter than flux_fit 1e5 (`results/cause_counts.md`, section "F212N leftovers with host flux_fit below 1e5").

## Classes

Each stamp figure below has six panels. The first five show the mosaic within ±24 mosaic px of the event, which a green cross marks: the data, the merged-catalogue model on the same arcsinh scale, the residual of e7nm and the residual of e7fin (red positive, blue negative, masked pixels grey), and the number of covering frames with a SATURATED component of 4 px or more on each pixel; the legend of that panel counts the catalogue rows within 0.5 arcsec. The sixth panel shows the SCI image of one covering frame within ±12 detector px, with the DQ contours SATURATED red, JUMP_DET cyan and DO_NOT_USE yellow, and markers for accepted satstar rows (green P), rejected satstar rows (magenta X), severity-dropped rows (blue squares) and per-frame DAO rows (white circles). The frame is the covering frame with the largest landing component; for an event without one it is the covering frame whose nearest SATURATED component lies closest to the event.

### SNOWBALL_NEG_SAT: the S1 craters

Each of the 57 events has exactly one landing frame. The landing components:

| quantity | unit | min | median | max |
|---|---|---|---|---|
| SATURATED component area | px | 9 | 45 | 171 |
| pixels with JUMP_DET | px | 4 | 37 | 171 |
| pixels with DO_NOT_USE | px | 0 | 0 | 6 |
| lowest SCI | MJy/sr | −1448 | −716 | −176 |
| lowest SCI below zero | ERR | 28.2 | 75.2 | 118.8 |
| highest SCI | MJy/sr | 5.9 | 153.1 | 493.2 |
| contributing frames | frames | 1 | 4 | 6 |
| crater depth in e7nm | MJy/sr | 51.2 | 103.1 | 488.6 |
| k_needed |  | 4.7 | 14.6 | 53.0 |
| host separation over r_sat |  | 5.3 | 15.2 | 53.8 |

The landing components carry JUMP_DET pixels in all 57 events and DO_NOT_USE pixels in 19. The satstar finder has a row on the landing component of every event and accepts none. In 38 events the row is severity-dropped, with core_peak 12 to 306 MJy/sr against the F212N floor of 4000. In the other 19 events it is rejected after the fit, 14 rows at the fit_quality_gate and 5 at the implied_peak_gate. No landing component has a per-frame DAO row. Catalogue rows lie within 0.1 arcsec of 6 events in m6 vetted and 9 in m7 raw, and within 0.3 arcsec of 45 and 48 events. In e7fin the DQ_SAT dilation alone covers the peak pixel of all 57 events.

**Reading.** A hole in one exposure, with JUMP_DET set and a SATURATED disc whose pixels lie far below zero, is consistent with a cosmic-ray snowball whose ramp the calibration flagged as saturated. The highest SCI of the landing components, 5.9 to 493.2 MJy/sr, lies far below the highest SCI of the 4 components classed star-like of the sweep below, 13687 to 136497 MJy/sr. Other origins of negative SATURATED pixels were not tested.

**Mechanism.** The negative-pixel mask of PR #1360 drops pixels below −NEGATIVE_PIXEL_MASK_NSIGMA ERR from the frames before the resampling, and it skips pixels that carry SATURATED or DO_NOT_USE. The opt arm runs it at NEGATIVE_PIXEL_MASK_NSIGMA = 50. The negative SATURATED pixels of a landing component therefore enter the mosaic. This is a reading of the code; no frame was resampled without these pixels.

**Proxy of a SATURATED-aware mask.** For each event the unmasked depth D is scaled to the box of 3 × 3 px of the landing frame, and the box minimum is computed again after the SATURATED pixels with SCI below −k ERR are dropped. The proxy uses one frame, leaves out the weights of the other contributing frames and is no render.

| k | depth 50 or less | depth 25 or less | median depth | max depth | max positive excess |
|---|---|---|---|---|---|
| 5 | 57 | 57 | 1 | 20 | 36 |
| 10 | 57 | 54 | 4 | 46 | 36 |
| 20 | 54 | 44 | 15 | 153 | 36 |
| 50 | 34 | 9 | 48 | 172 | 36 |

At k = 50, the NSIGMA of the opt arm, 23 events stay deeper than 50 MJy/sr in the proxy.

**Sweep of all frames.** A SATURATED-aware mask would act on every SATURATED component with a pixel below −k ERR, in every frame of the four tiles:

| band | k | flagged components | beside an accepted row | beside a rejected row | beside a severity-dropped row | beside any row | median area px | median JUMP_DET fraction | pixels below −k ERR | DQ_SAT-dilated px |
|---|---|---|---|---|---|---|---|---|---|---|
| F212N | 5 | 158 | 21 | 41 | 99 | 158 | 45 | 0.31 | 1071 | 30101 |
| F212N | 10 | 153 | 18 | 36 | 99 | 153 | 45 | 0.31 | 936 | 28900 |
| F212N | 20 | 146 | 13 | 36 | 97 | 146 | 45 | 0.31 | 713 | 27064 |
| F212N | 50 | 107 | 7 | 29 | 71 | 107 | 45 | 0.36 | 277 | 20211 |
| F480M | 5 | 869 | 747 | 85 | 1 | 832 | 195 | 0.58 | 2601 | 373861 |
| F480M | 10 | 776 | 665 | 77 | 1 | 742 | 196 | 0.58 | 2224 | 333220 |
| F480M | 20 | 634 | 532 | 68 | 1 | 600 | 195 | 0.58 | 1605 | 269636 |
| F480M | 50 | 359 | 287 | 52 | 0 | 338 | 197 | 0.58 | 663 | 152241 |

At k = 5 the 57 landing components are among the 158 flagged F212N components, and the other 101 lie elsewhere in the F212N frames. In F212N, 13 flagged components lie beside an accepted satstar row at k = 20: 4 components classed star-like with a highest SCI of 13687 to 136497 MJy/sr and 9 components classed snowball-like with 39 to 480 MJy/sr (`results/negative_pixel_sweep.md` lists them). The accepted rows beside the snowball-like components were not vetted. In F480M, 747 of the 869 flagged components at k = 5 lie beside an accepted satstar row, so fix A of the section "Candidate fixes" is scoped to F212N.

![S1 crater o130 F212N (6515, 1068)](figures/stamp_o130_F212N_6515_1068.png)

*Figure: S1 crater o130 F212N mosaic (6515, 1068), depth 95.2 MJy/sr, 4 contributing frames, k_needed 16.4. The data show a hole at the event, white on the inverted grey scale on which stars are dark, and the model has no source there. e7nm is negative at the event, and e7fin masks a disc around it. The SATURATED-count panel shows one frame with a component on the event. The frame panel is the landing frame, nrcb4 exposure 6: very negative pixels lie inside the SATURATED contour, which lies inside a larger JUMP_DET region. The landing component has 45 px, its lowest pixel is −660 MJy/sr, 85.8 ERR below zero, and its satstar row is severity-dropped, core_peak 104 MJy/sr.*

### Edge classes

The edge events are the events with dE of 12 mosaic px or less: the 35 events of the three EDGE classes and 2 SATSTAR_SEVERITY_DROPPED events.

| class | S1 F212N | S2 F212N | S3 F480M | S4 F212N | all |
|---|---|---|---|---|---|
| EDGE_M7_ROW_PRESENT |  |  |  | 1 | 1 |
| EDGE_NO_M7_ROW |  | 11 | 8 | 13 | 32 |
| EDGE_ROW_LOST_AT_VETTING |  |  |  | 2 | 2 |
| SATSTAR_SEVERITY_DROPPED |  |  | 2 |  | 2 |
| all | 0 | 11 | 10 | 16 | 37 |

| quantity | unit | min | median | max |
|---|---|---|---|---|
| footprint distance dE | mosaic px | 1 | 2 | 9 |
| detector-edge distance | detector px | −0.33 | 3.38 | 11.57 |

| quantity | events |
|---|---|
| events of the three EDGE classes | 35 |
| with one contributing frame | 31 |
| with an m6 vetted row at the event | 2 |
| with a seed row at the event | 6 |
| with a per-frame DAO row at the event in at least one frame | 6 |
| with an m7 raw row at the event | 3 |
| with a seed row and a per-frame DAO row and no m7 raw row | 3 |
| with dE of 3 mosaic px or less | 23 |

Most edge events have no row at the first stage of the chain: 2 of the 35 EDGE-class events have an m6 vetted row at the event. Of the 35, 31 have one contributing frame. The 3 events with a seed row and a per-frame DAO row and no m7 raw row lose the row between the per-frame fit and the m7 raw catalogue, at a step that was not traced. EDGE_M7_ROW_PRESENT is o118 F212N (9263, 4702): its m7 vetted row has flux 66.8, against 247 in m6 vetted and 67.9 to 2466 in the per-frame DAO rows. The two SATSTAR_SEVERITY_DROPPED edge events, o118 F480M (54, 2228) and (61, 2228), have no catalogue row within 0.5 arcsec.

The edge band E of e7fin covers 36 of the 37 edge events. The other one, o105 F212N (23, 17) at dE 9, has the covers value "-" in `events_cause.csv`: no mask component of the column covers holds its peak pixel, and the part of the e7fin mask that hides it was not identified.

![Edge leftover o105 F212N (452, 9)](figures/stamp_o105_F212N_452_9.png)

*Figure: EDGE_NO_M7_ROW leftover o105 F212N mosaic (452, 9), value 695.8 MJy/sr, dE 2, 1 contributing frame, detector-edge distance 4.91 detector px. The data end about 2 mosaic px below the event. The model has a source about 6 px to the right, the m6 vetted row at 0.1847 arcsec, and nothing at the event. e7nm is positive along the edge at the event, and e7fin masks the band along the edge. The event has no SATURATED component, and the frame panel shows bright pixels against the detector edge.*

### Satstar classes

These classes hold 6 events of S2 and S3 and the 2 NEIGHBOUR_OF_REJECTED_SATSTAR events. The rows at the events are in `results/event_details.md`.

- **SATSTAR_SEVERITY_DROPPED**, o118 F480M (54, 2228) and (61, 2228): edge events with a SATURATED component of 9 px that has only a severity-dropped row.
- **SATSTAR_REJECTED_fit_quality**, o118 F212N (645, 3733) and o130 F212N (501, 2193): bright stars with an m6 vetted row at the event, of flux 3.62e5 and 4.77e5, whose satstar rows within 8 detector px are all rejected at the fit_quality_gate; no covering frame has an accepted row.
- **SATSTAR_REJECTED_implied_peak**, o105 F480M (3047, 945) and o130 F480M (3378, 1059): the satstar rows within 8 detector px are all rejected at the implied_peak_gate. The nearest m7 raw rows lie 0.2693 and 0.3312 arcsec from the events, with flux 2.45e4 and 1.96e4.
- **NEIGHBOUR_OF_REJECTED_SATSTAR**, o130 F212N (497, 2185) and (492, 2192): both lie in the wing of the o130 F212N (501, 2193) star.

**One-frame replays.** Each replay runs the per-frame m7 fit of one frame with the code, environment, options and seed of the opt arm. Replay A keeps SATSTAR_OPTIN_FILTERS=F480M, the value of the opt arm; replay B sets SATSTAR_OPTIN_FILTERS=F212N,F480M. Replay A reproduces the e7 tables of both frames.

| star | variant | table | reject reason | flux | qfit | sidelobe-maskable |
|---|---|---|---|---|---|---|
| o118 F212N (645, 3733) | e7 run | rejected | fit_quality_gate | 2.1e4 | 17.9 | no |
| o118 F212N (645, 3733) | replay A | rejected | fit_quality_gate | 2.1e4 | 17.9 | no |
| o118 F212N (645, 3733) | replay B | rejected | fit_quality_gate | 2.1e4 | 18.2 | no |
| o130 F212N (501, 2193) | e7 run | rejected | fit_quality_gate | 8.15e5 | 0.659 | yes |
| o130 F212N (501, 2193) | replay A | rejected | fit_quality_gate | 8.15e5 | 0.659 | yes |
| o130 F212N (501, 2193) | replay B | accepted | - | 4.81e5 | 0.0896 | - |

| star | variant | same flux | flux differs | flux change % | rows absent from the replay | rows new in the replay |
|---|---|---|---|---|---|---|
| o118 F212N (645, 3733) | replay A | 353 | 0 | - | 0 | 0 |
| o118 F212N (645, 3733) | replay B | 343 | 9 | 2.2 to 4.0 | 1 | 2 |
| o130 F212N (501, 2193) | replay A | 275 | 0 | - | 0 | 0 |
| o130 F212N (501, 2193) | replay B | 267 | 8 | 2.0 to 7.7 | 0 | 6 |

Replay B accepts the o130 star with flux_fit 4.81e5 and qfit 0.0896, and rejects the o118 star again at the fit_quality_gate with qfit 18.2. In the replayed o130 frame it also changes the flux of 8 accepted rows by 2.0 to 7.7 % and adds 6 rows. The replays cover one frame each, so the effect on the merged catalogue and the render was not measured.

![Rejected satstar o118 F212N (645, 3733)](figures/stamp_o118_F212N_645_3733.png)

*Figure: SATSTAR_REJECTED_fit_quality leftover o118 F212N mosaic (645, 3733), value 30151.5 MJy/sr, host flux_fit 3.39e5. The data show a bright saturated star; the model has no source there, e7nm is strongly positive, and e7fin masks a disc. The SATURATED-count panel shows SATURATED components of two frames. The frame panel shows the SATURATED contour of the core and a rejected-row marker beside the centre. The rejected rows are listed in `results/event_details.md`.*

### SEED_COMPANION_CUT

The seed build drops an own-band m6 vetted row that lies within 2.5 FWHM of a seed source more than 10 times brighter, the dominating source, unless the keep exemption applies. The exemption of the opt arm needs an S/N of the own row at or above the keep S/N of the band, a separation of 1.5 FWHM or more from every dominating source, and an unsaturated dominating source, one whose m6 vetted row carries neither is_saturated nor replaced_saturated. The keep S/N of the opt arm is F212N=50,F480M=0, so the F480M exemption is off. The tables below re-evaluate the rule on the m6 vetted rows; no seed was rebuilt.

| quantity | value |
|---|---|
| own-row flux, F212N | 1167 to 2482 |
| own-row S/N, F212N | 45.5 to 70.4 |
| own-row flux, F480M | 1618 to 1667 |
| own-row S/N, F480M | 292.5 to 349.4 |
| separation from the dominating source, FWHM | 1.63 to 2.47 |
| own over dominating flux | 0.027 to 0.097 |
| events with a per-frame DAO row at the event | 1 |

| band | reason | events |
|---|---|---|
| F212N | S/N below 50 | 2 |
| F212N | saturated dominating source | 11 |
| F480M | F480M keep S/N off | 3 |
| all |  | 16 |

| band | o105 | o118 | o130 | o138 | all |
|---|---|---|---|---|---|
| F212N | 10 | 1 | 0 | 2 | 13 |
| F480M | 0 | 2 | 1 | 0 | 3 |

In 11 F212N events the dominating source is saturated, which the exemption excludes. The 2 other F212N events have an S/N of 45.5 and 48.3, below the keep S/N of 50. Two of the three F480M events, o118 F480M (3549, 1675) and (2112, 1716), also have satstar rows within 8 detector px rejected at the implied_peak_gate (column rej_reasons of `results/events_cause.csv`); the order of the classes puts them in SEED_COMPANION_CUT.

![Seed-companion cut o105 F212N (10394, 1768)](figures/stamp_o105_F212N_10394_1768.png)

*Figure: SEED_COMPANION_CUT leftover o105 F212N mosaic (10394, 1768), value 234.7 MJy/sr. The m6 vetted row at the event has flux 2482 and S/N 70.4; the saturated dominating source has flux 6.7e4 at 2.41 FWHM. The event lies about 6 mosaic px to the left of the brighter star, the host, and a second star lies below and to the left of the event; the model has both stars and nothing at the event. e7nm has a positive spot at the event and is negative at the host; e7fin masks large areas. The event has no landing component. The frame panel shows an accepted-row marker at the host and a rejected-row marker at the second star.*

![Seed-companion cut o118 F480M (3549, 1675)](figures/stamp_o118_F480M_3549_1675.png)

*Figure: SEED_COMPANION_CUT leftover o118 F480M mosaic (3549, 1675), value 124.5 MJy/sr. The m6 vetted row at the event has flux 1667, and the dominating source has flux 2.41e4 at 2.43 FWHM. A bright star lies below and to the right of the event in the data and in the model. e7nm is positive at the event, and the e7fin disc around the star reaches the event. The SATURATED-count panel shows the SATURATED component at the star. The frame panel shows a SATURATED contour and a rejected-row marker at the star centre; the rows of that star are rejected at the implied_peak_gate (`results/event_details.md`). The seed rule counts the dominating source as unsaturated (column "dominating saturated" of `results/seed_cut.md`), although the frame has SATURATED pixels at the star.*

### COMPANION_OVERWRITTEN

In the merge, the second pass of `replace_saturated` pairs a DAO row with a satstar row when each is the nearest of the other within 1.5 FWHM, and the satstar row overwrites the DAO row. The guard window of PR #1360 keeps such a pair as two stars when the DAO row carries between MIN and MAX of the satstar flux, set by SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN and SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MAX. The opt arm runs MIN = 0.2 and MAX at its default of 0.8. The ratio of a pair is the flux of the overwritten DAO row over the satstar flux.

| quantity | value |
|---|---|
| events | 10 |
| ratio | 0.073 to 0.820 |
| events with a ratio below 0.2 | 9 |
| ratio of those events | 0.073 to 0.185 |
| events with a ratio of 0.8 or more | 1 |
| match separation, arcsec | 0.0889 to 0.1062 |
| host satstar flux | 1.97e4 to 6.44e4 |
| events with a seed row at the event | 9 |
| events with a per-frame DAO row in every covering frame | 10 |
| events with a ratio below 0.2 on o105 | 5 |
| events with a ratio below 0.2 on o118 | 2 |
| events with a ratio below 0.2 on o130 | 1 |
| events with a ratio below 0.2 on o138 | 1 |

Over all overwritten pairs of the four F212N tiles, the residual of e7nm at the prior position of the DAO row:

| ratio | pairs | residual 100 or more | residual 50 to 100 | residual below 50 | hidden leftovers within 3 px | hidden craters within 3 px |
|---|---|---|---|---|---|---|
| 0 to 0.05 | 336 | 69 | 112 | 155 | 1 | 0 |
| 0.05 to 0.2 | 192 | 147 | 17 | 28 | 11 | 3 |
| 0.2 to 0.8 | 8 | 5 | 1 | 2 | 0 | 0 |
| 0.8 to 1.2 | 17 | 17 | 0 | 0 | 1 | 3 |
| all | 553 | 238 | 130 | 185 | 12 | 6 |

The 9 events with a ratio below 0.2 lie in the bin 0.05 to 0.2, where 147 of the 192 pairs leave a residual of 100 MJy/sr or more. The pair of o138 F212N (8633, 2587) has a ratio of 0.820, above MAX; its two rows may measure one star twice.

![Overwritten companion o105 F212N (3036, 1374)](figures/stamp_o105_F212N_3036_1374.png)

*Figure: COMPANION_OVERWRITTEN leftover o105 F212N mosaic (3036, 1374), value 775.2 MJy/sr. The overwritten DAO row has flux_fit 9460, the satstar row 5.96e4, ratio 0.159, at a match separation of 0.1062 arcsec; per-frame DAO rows lie at the event in 6 of 6 covering frames. A star lies a few px above the event. e7nm is negative at the star core and positive at the event. The frame panel shows an accepted-row marker at the star and a per-frame DAO marker at the event.*

### ROW_LOST_AT_VETTING

o105 F212N (8300, 3022) has an m7 raw row at 0.0325 arcsec with flux 1178, and the m7 vetted catalogue has no row at the event. The vetting step that removes it was not traced.

## Unexplained events

A class is unexplained when it states what the catalogue chain shows at the event without naming a cause. The three unexplained classes hold 22 events.

| class | events |
|---|---|
| NO_ROW_NEAR_HOST | 16 |
| HOST_CORE_RESIDUAL | 4 |
| ROW_LOST_AFTER_PERFRAME_DAO | 2 |
| all | 22 |

**NO_ROW_NEAR_HOST.** No m6 vetted, seed or m7 raw row lies at the event, and the event lies 1.50 to 3.93 r_sat from its host row, with a median of 2.29. A residual of this kind can be a faint star that no stage of the chain found, or PSF structure of the host that the model leaves behind; the two were not told apart.

| quantity | value |
|---|---|
| events | 16 |
| with an m7 raw row flagged saturated or replaced within 0.2 arcsec | 8 |
| with an m7 raw row of flux_fit 1e4 or more within 0.2 arcsec | 8 |
| host sep over r_sat, min | 1.50 |
| host sep over r_sat, median | 2.29 |
| host sep over r_sat, max | 3.93 |

**HOST_CORE_RESIDUAL.** The event lies 0.09 to 1.63 r_sat from an accepted satstar host row, at or beside its core. The host row is in the catalogue, and the residual remains; the cause was not diagnosed.

**ROW_LOST_AFTER_PERFRAME_DAO.** The event has a seed row and a per-frame DAO row and no m7 raw row, and a SATURATED core of the event has an accepted satstar row; the host row lies 1.10 to 1.56 r_sat from the event. The step between the per-frame fit and the m7 raw catalogue that drops the row was not traced.

| set | tile | band | mosaic pixel | class | value | data peak | model peak | NaN at peak | host flux | host sep over r_sat | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| S4 | o105 | F212N | (8897, 184) | NO_ROW_NEAR_HOST | 239.6 | 277.0 | 110.9 | yes | 5.03e4 | 1.51 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9470, 2181) | HOST_CORE_RESIDUAL | 959.3 | 1305.2 | 1296.1 | yes | 2.19e4 | 0.98 | accepted satstar host row near the event |
| S4 | o105 | F212N | (6277, 2286) | NO_ROW_NEAR_HOST | 134.5 | 138.3 | 25.8 | yes | 2.24e4 | 2.11 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (10074, 2350) | NO_ROW_NEAR_HOST | 102.4 | 123.6 | 51.6 | yes | 2.59e4 | 2.07 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9239, 3286) | HOST_CORE_RESIDUAL | 2689.6 | 3166.8 | 814.9 | yes | 5.15e4 | 0.81 | accepted satstar host row near the event |
| S4 | o105 | F212N | (9240, 3295) | NO_ROW_NEAR_HOST | 248.4 | 255.1 | 51.5 | yes | 5.15e4 | 1.50 | no m6 vetted, seed or m7 raw row at the event |
| S2 | o105 | F212N | (6796, 3296) | NO_ROW_NEAR_HOST | 125.7 | 135.2 | 22.4 | yes | 9.61e7 | 3.93 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9235, 3298) | NO_ROW_NEAR_HOST | 122.5 | 137.1 | 14.6 | yes | 5.15e4 | 2.61 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9462, 3528) | NO_ROW_NEAR_HOST | 143.4 | 163.7 | 47.2 | yes | 8.34e4 | 2.47 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (8509, 3543) | ROW_LOST_AFTER_PERFRAME_DAO | 233.5 | 235.4 | 83.1 | yes | 2.39e4 | 1.56 | seed and per-frame DAO rows at the event, no m7 raw row |
| S4 | o105 | F212N | (6767, 3763) | NO_ROW_NEAR_HOST | 137.8 | 147.7 | 65.7 | yes | 3.32e4 | 1.93 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (9439, 3883) | NO_ROW_NEAR_HOST | 102.2 | 103.2 | 1.7 | yes | 3.39e4 | 3.64 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (5440, 3989) | NO_ROW_NEAR_HOST | 119.2 | 126.8 | 67.5 | yes | 2.79e4 | 1.91 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (3232, 4128) | NO_ROW_NEAR_HOST | 132.0 | 161.0 | 97.5 | yes | 5.88e4 | 1.67 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (2204, 4146) | NO_ROW_NEAR_HOST | 124.6 | 171.5 | 85.3 | yes | 2.02e4 | 1.81 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o105 | F212N | (8146, 4218) | NO_ROW_NEAR_HOST | 172.3 | 175.8 | 17.4 | yes | 2.83e4 | 2.99 | no m6 vetted, seed or m7 raw row at the event |
| S3 | o105 | F480M | (1527, 2158) | HOST_CORE_RESIDUAL | 1922.0 | 1980.6 | 57.5 | yes | 5.37e5 | 1.63 | accepted satstar host row near the event |
| S4 | o130 | F212N | (2101, 848) | HOST_CORE_RESIDUAL | 374.4 | 374.5 | 1539.3 | yes | 7.34e4 | 0.09 | accepted satstar host row near the event |
| S4 | o130 | F212N | (5817, 3135) | ROW_LOST_AFTER_PERFRAME_DAO | 147.0 | 160.7 | 24.2 | yes | 8063 | 1.10 | seed and per-frame DAO rows at the event, no m7 raw row |
| S2 | o138 | F212N | (4353, 1838) | NO_ROW_NEAR_HOST | 179.7 | 247.3 | 70.3 | yes | 1.8e7 | 3.24 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o138 | F212N | (4354, 3624) | NO_ROW_NEAR_HOST | 226.1 | 233.2 | 20.7 | yes | 2.64e4 | 2.53 | no m6 vetted, seed or m7 raw row at the event |
| S4 | o138 | F212N | (10854, 3908) | NO_ROW_NEAR_HOST | 100.1 | 117.5 | 43.3 | yes | 5.75e4 | 3.14 | no m6 vetted, seed or m7 raw row at the event |

The landing components on the unexplained events, as `results/unexplained.md` lists them:

| event | class | frame | event detector pixel | component centroid | area px | in the k = 20 table |
|---|---|---|---|---|---|---|
| o105 F480M (1527, 2158) | HOST_CORE_RESIDUAL | nrcalong exposure 1 | (739.5, 1971.9) | (751, 1974) | 395 | no |
| o105 F480M (1527, 2158) | HOST_CORE_RESIDUAL | nrcalong exposure 5 | (1520.9, 1972.3) | (1533, 1974) | 356 | no |
| o105 F480M (1527, 2158) | HOST_CORE_RESIDUAL | nrcalong exposure 6 | (1130.6, 1973.0) | (1142, 1975) | 340 | no |
| o130 F212N (2101, 848) | HOST_CORE_RESIDUAL | nrca1 exposure 6 | (1315.5, 484.5) | (1316, 484) | 23 | no |
| o130 F212N (5817, 3135) | ROW_LOST_AFTER_PERFRAME_DAO | nrcb3 exposure 5 | (213.6, 485.9) | (217, 488) | 45 | yes, snowball-like, accepted flux 8130 |

One of them bears on the vetting item of the section "Open items". The covering frame nrcb3 exposure 5 of o130 F212N (5817, 3135) holds a landing component of 45 px that the k = 20 table lists as snowball-like, with an accepted satstar row of flux_fit 8130 beside it. The host row of the event has flux_fit 8063. Whether this accepted row is a fit to a snowball was not checked.

![HOST_CORE_RESIDUAL o105 F212N (9239, 3286)](figures/stamp_o105_F212N_9239_3286.png)

*Figure: HOST_CORE_RESIDUAL leftover o105 F212N mosaic (9239, 3286), value 2689.6 MJy/sr, host flux_fit 5.15e4 at 0.81 r_sat. The m7 vetted row of the host lies 0.1024 arcsec from the event; a per-frame DAO row lies at the event in 1 of 4 covering frames, with flux_fit 3.91e4. The event lies on the lower side of a bright star. e7nm has a positive and a negative lobe across the core, and e7fin masks a large disc. The event has no landing component, and the frame panel shows no satstar marker.*

![NO_ROW_NEAR_HOST o105 F212N (9235, 3298)](figures/stamp_o105_F212N_9235_3298.png)

*Figure: NO_ROW_NEAR_HOST leftover o105 F212N mosaic (9235, 3298), value 122.5 MJy/sr, at 2.61 r_sat from a host row with the same flux_fit as in the previous figure. The data show an elongated pair of sources about 10 mosaic px below and to the right of the event, where the model has one source. e7nm is strongly positive at the pair and positive at the event, and the e7fin disc covers the event. The frame panel shows no distinct source at the event.*

## Candidate fixes

An upper bound counts an event as cleared when the fix repairs the stage at which the event loses its row. The bounds come from the event lists, the proxy and the one-frame replays; no render was made with any fix, so the counts that a render would clear are not known. Bound D counts the rejected o130 star and its two neighbours.

| fix | change | scope | upper bound | basis | side effects measured | side effects not measured |
|---|---|---|---|---|---|---|
| A | SATURATED-aware negative-pixel mask, F212N only, opt-in | S1, 57 events | 57 | Proxy depth of 50 MJy/sr or less for 57, 57, 54 and 34 of 57 events at k = 5, 10, 20 and 50. | F212N components flagged at k = 5, 10, 20, 50: 158, 153, 146, 107; beside an accepted row: 21, 18, 13, 7. F480M flagged: 869, 776, 634, 359; beside an accepted row: 747, 665, 532, 287. | A render with the mask; the effect on the components beside accepted rows. |
| B | Guard window of PR #1360 with MIN 0.05 and MAX at its default 0.8, environment only | COMPANION_OVERWRITTEN, 10 events | 9 | 9 events with a ratio of 0.073 to 0.185 lie in the changed window. | 192 F212N pairs change; residual 100 or more at 147, 50 to 100 at 17, below 50 at 28. | A finalize render with the window; the cost of rows kept at pairs with a small residual. |
| C | Seed-companion keep exemption for a saturated dominating source, F212N keep S/N 45 | SEED_COMPANION_CUT, 16 events | 13 | 11 F212N events need the code change, 2 need the keep S/N at 45; the 3 F480M events stay cut because the F480M exemption is off. | Re-evaluation of the rule on the m6 vetted rows: all 16 are cut now. | A seed rebuild, per-frame DAO fits and a render; the purity of the rows kept. |
| D | SATSTAR_OPTIN_FILTERS=F212N,F480M, environment only | two rejected stars and their two neighbours, 4 events | 3 | One-frame replay B accepts the o130 star with flux 4.81e5 and qfit 0.0896 and rejects the o118 star again (fit_quality_gate, qfit 18.2). | In the replayed o130 frame the accepted rows go from 275 to 281 and 8 accepted fluxes change by 2.0 to 7.7 %. | Other frames, the merged catalogue and the render. |
| E | Rows at the footprint edge | 37 events | 0 | No change proposed. | 36 of 37 lie inside the 8 px edge band. | Why detector-edge stars get no fit. |
| F | Unexplained classes and single-cause classes | NO_ROW_NEAR_HOST, HOST_CORE_RESIDUAL, ROW_LOST_AFTER_PERFRAME_DAO, ROW_LOST_AT_VETTING | 0 | No change proposed. | None. | Faint star against PSF structure; refit of the core residuals; merge and vetting traces. |

| quantity | events | share of the 149 events % |
|---|---|---|
| bounds A to D | 82 | 55.0 |
| bounds A to C | 79 | 53.0 |
| edge events | 37 | 24.8 |
| unexplained events | 22 | 14.8 |

Fix A rests on the proxy of the section "Classes": at k = 50, the NSIGMA of the opt arm, the proxy leaves 23 of the 57 craters deeper than 50 MJy/sr, and at k = 5 none. Fix B changes an environment variable of the code of PR #1360 and touches 192 F212N pairs; 11 hidden leftovers and 3 hidden craters lie within 3 mosaic px of the prior positions of these pairs. Fix C needs a code change for the 11 events with a saturated dominating source. Fix D applies the opt-in satstar options to every F212N frame, and the replays measured one frame for each star.

## Settings

The values of the opt arm of the e7 run that this study refers to, from `results/settings.md`. Environment values are identical on the four tiles; "unset" means that the code default applies. The two options are command-line values of the opt arm. The severity floors are the sat_severity_floor values of the severity-dropped rows of the covering frames.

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

## Limits

- The classes come from the opt arm of the e7 run; this folder holds no classification of the control arm.
- The proxy of fix A uses the landing frame alone, leaves out the weights of the other contributing frames and is no render. The sweep counts components and does not test how a SATURATED-aware mask changes the rows beside them.
- The seed cut was re-evaluated on the m6 vetted rows; no seed was rebuilt and no per-frame fit was run with a changed rule.
- The replays cover one frame of each star. Other frames, the merged catalogue and the render were not replayed.
- The snowball reading of S1 rests on the DQ flags and SCI values of the landing frames. The ramps were not read, and other origins of negative SATURATED pixels were not tested.
- The 9 accepted satstar rows beside snowball-like components of the k = 20 table were not vetted.
- The edge classes use dE of 12 mosaic px or less, wider than the edge band of 8 px. The component of e7fin that hides o105 F212N (23, 17) was not identified.
- The 3 edge events with a seed row and a per-frame DAO row and no m7 raw row, the ROW_LOST_AT_VETTING event and the 2 ROW_LOST_AFTER_PERFRAME_DAO events were not traced through the merge and vetting code.
- The pair of o138 F212N (8633, 2587) has a ratio of 0.820; whether its two rows are one star measured twice was not checked.
- The cause classes count events, and events can lie close to each other: 30 pairs of events lie within 13 mosaic px in the same tile and band, so some events may belong to one source.
- The seed rule counts the dominating source of o118 F480M (3549, 1675) as unsaturated although its frame has SATURATED pixels at the star. The saturated flag of the dominating sources of the other seed-cut events was not checked against their frames.

## Open items

The follow-up of the study, as decided on 2026-12-02. None of these items has a result yet.

- **Fix A.** Write the opt-in F212N SATURATED-aware negative-pixel mask and test it with a render on o130 and o118, which hold 40 of the 57 S1 events.
- **Fix B.** Test the guard window with MIN 0.05 on o105, which holds 5 of the 9 events of its bound.
- **Fix C.** Test the seed-companion keep exemption for a saturated dominating source on o105, which holds 10 of the 13 F212N events of its bound.
- **Vetting.** Vet the 9 accepted satstar rows beside snowball-like components of the k = 20 table, among them the row on the landing component of o130 F212N (5817, 3135).
- **PSF structure.** Test whether the 16 NO_ROW_NEAR_HOST events are faint stars or PSF structure of their hosts.
- **Fix D** is not pursued.
- **Edge events.** The 8 px edge band of the mask stays the treatment of the 37 edge events.
- **Unexplained events.** The 22 unexplained events are accepted as the floor for now.

## Files

| file | content |
|---|---|
| `results/cause_counts.md` | Hidden events of the e7 run, the event sets, the cause classes by set, the event values and the close pairs of events. |
| `results/events_cause.md` | One row per event: set, tile, band, mosaic pixel, kind, value, cause class. |
| `results/events_cause.csv` | One row per event with all columns of the classification; the columns are defined below. |
| `results/event_details.md` | Catalogue and per-frame rows at the events of S2, S3 and S4. |
| `results/snowball_events.md` | S1: landing components, satstar rows on them, catalogue rows near the events, contributing frames, the proxy and the per-event table. |
| `results/negative_pixel_sweep.md` | SATURATED components with pixels far below zero in all frames of the four tiles, by band and threshold, and the F212N components beside an accepted satstar row at k = 20. |
| `results/edge_events.md` | Edge events: distances, classes, catalogue presence, the edge band of e7fin and the per-event table. |
| `results/seed_cut.md` | SEED_COMPANION_CUT events: ranges, the reason for the cut, tiles and the per-event table. |
| `results/overwritten_pairs.md` | Rows overwritten in the second pass of `replace_saturated`: pairs by ratio, the COMPANION_OVERWRITTEN events and the events with a pair. |
| `results/replays.md` | One-frame replays of the satstar fit of the two rejected F212N stars. |
| `results/unexplained.md` | The unexplained events and their landing components. |
| `results/fix_bounds.md` | Candidate fixes and their upper bounds. |
| `results/settings.md` | Settings of the opt arm of the e7 run. |
| `figures/cause_classes.png` | Cause classes by set. |
| `figures/stamp_<tile>_<band>_<x>_<y>.png` | Stamp figures of the events, laid out as the section "Classes" describes. |

**Columns of `events_cause.csv`.**

| column | definition |
|---|---|
| tile, band, set | Tile, band and event set. |
| x, y | Mosaic pixel of the event. |
| kind | leftover or crater. |
| value | Residual peak of a leftover or depth of a crater in e7nm, MJy/sr. |
| cls_orig | Leftover class of PR #1397; empty for craters. |
| host_flux, host_sep_over_rsat | flux_fit of the host row, and the separation of the event from it in units of its r_sat. |
| dE | Distance from the footprint edge, mosaic px. |
| n_cover | Contributing frames, from PR #1397. |
| k_needed | (separation − 2 px) / r_sat of the host. |
| covers | Letters of the mask components that cover the peak pixel: K, R2, D and E as defined in the section "Terms"; a dash means none. |
| min_edge_px | Smallest distance of the event from the detector edge over the covering frames, detector px. |
| m6vet_at, seed_at, opt_m7raw_at, opt_m7vet_at | Whether an m6 vetted, seed, m7 raw or m7 vetted row of the opt arm lies at the event; empty for S1. |
| seed_origin_at | seed_origin of the seed row at the event: i2d, own_m6 or crossband; empty when no seed row lies at the event. |
| n_dao_at, n_cov_frames | Covering frames with a per-frame DAO row at the event, and all covering frames. |
| rej_reasons | Reject reasons of the rejected satstar rows within 8 detector px of the event in the covering frames. |
| pair_ratio, pair_match_sep, pair_prior_flux, pair_host_flux | For an F212N pair of `results/overwritten_pairs.md` whose prior DAO position lies within 3 mosaic px of the event: the ratio, the match separation in arcsec, the flux_fit of the overwritten DAO row and of the satstar row; nan otherwise. |
| m6_flux, m6_snr | flux and flux over flux_err of the nearest m6 vetted row within 0.2 arcsec; nan when none lies within 0.2 arcsec. |
| dom_flux, dom_sep_fwhm, dom_ratio, dom_saturated | The dominating source of the seed rule: flux, separation from the m6 vetted row in FWHM, flux of the m6 vetted row over its flux, and 1 when its own-band m6 vetted row carries is_saturated or replaced_saturated or when it has no own-band m6 vetted row, as in the seed rule. |
| cut_pred | Re-evaluated seed rule: cut, not_dominated, or no_m6_row when no m6 vetted row lies within 0.2 arcsec. |
| evidence | Summary of the rows at the event: catalogue presence (m6vet, seed, m7raw, m7vet), per-frame DAO frames and reject reasons; for S1, the landing component and the satstar rows on it. |
| final_class | Cause class. |
| unexplained | 1 for the three unexplained classes. |
| stage | The stage at which the event loses its usable row, in words. |
| candidate_fix | Letter of the candidate fix whose scope holds the event; a dash means none. |
| n_landing_frames | S1: number of landing components. |
| sat_acc_rows, sat_rej_rows, sat_sev_rows, perframe_dao_rows | S1: accepted, rejected and severity-dropped satstar rows and per-frame DAO rows on the landing components. |
| comp_area, sci_min, nsig_min, sci_max, n_dnu, n_jump | S1: area in px, lowest SCI in MJy/sr, lowest SCI below zero in ERR, highest SCI in MJy/sr, and the DO_NOT_USE and JUMP_DET pixel counts of the landing component. |

The scripts that read the e7 products and wrote these files are not committed. The folder adds no code to the pipeline.
