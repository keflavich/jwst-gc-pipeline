# Missed cores: the catalogue stage at which hidden events lose their row

The footprint mask of the e7 recipe (PR #1396) hides residual events of the four-tile products at render time. The mask-template study (PR #1397) lists 711 hidden events and leaves open why 57 hidden F212N craters lie outside the K = 4 discs of the satstar rows and why 32 hidden leftovers have no m7 row at the event (class NOT_IN_M7_CATALOG). This folder holds a read-only study of 149 hidden events: those 57 craters, those 32 leftovers, and 60 F212N leftovers whose host is fainter than flux_fit 1e5. For each event it reads the rows of the catalogue chain, the per-frame tables and the frames, and names the first stage at which the event has no usable row. It also measures how many events four candidate fixes could clear at most. No pipeline code changes. The tables are copies of lines of the files in `results/`, the figures are in `figures/`, and the scripts that made them are not committed.

## Result

- **S1, the 57 F212N craters, are consistent with single-exposure cosmic-ray snowballs.** Each event has exactly one landing frame. The landing component is a SATURATED disc of 9 to 171 px with JUMP_DET pixels in all 57 events, and its lowest pixel lies 28.2 to 118.8 ERR below zero. The satstar finder accepts no row on them: 38 events have a severity-dropped row on the landing component, 19 a row rejected after the fit and 0 an accepted row. The negative-pixel mask of PR #1360 leaves SATURATED pixels in place, so these pixels reach the mosaic. In e7fin the DQ_SAT dilation is the only mask component that covers their peak pixel.
- **S2 and S3, the 32 NOT_IN_M7_CATALOG leftovers, lose their row at several stages.** Of them, 19 are EDGE_NO_M7_ROW events at the footprint edge without an m7 raw row. Of the others, 2 sit on satstar rows that the finder drops at the severity gate and 4 on satstar rows rejected after the fit; 3 are removed by the seed-companion cut, 1 lies in the wing of a rejected satstar fit and 3 are unexplained.
- **S4, the 60 F212N leftovers with a host fainter than flux_fit 1e5, lose their row mostly at the footprint edge, in the seed build and in the merge.** Of them, 16 lie at the footprint edge, 13 are removed by the seed-companion cut, 10 have a per-frame DAO row that the merge overwrites with a satstar row, 1 loses its m7 raw row at vetting, 1 lies in the wing of a rejected satstar fit and 19 are unexplained.
- **Upper bounds of the candidate fixes.** Fixes A to C could clear at most 79 of the 149 events (53.0 %), and A to D at most 82 (55.0 %). These are bounds from event lists, a one-frame proxy and one-frame replays; the study rendered no fix. The 37 edge events stay with the edge band of the mask. The 22 unexplained events are 3.1 % of the 711 hidden events of the e7 run.
- **Tests made after the study, on 2026-12-02 and 2026-12-03.**
  - Fix A, rendered on o130 and o118 F212N, leaves the K = 4 masked residual unchanged and removes the snowball dips of the data i2d: at N = 5 the median dip at the 40 S1 events of the two tiles falls from 109 to 3 MJy/sr. N = 5 goes into the F212N recipe (section "Fix A render").
  - The 9 accepted satstar rows beside snowball-like components are all fits to snowballs. One of them, row 6, replaced the DAO row of a real star, which production lacks as well. The veto of rule (a) at 5 % with a restore of the replaced DAO row ran on the four tiles: it removes 289 F212N and 12 F480M rows, among them the 9, restores 81 F212N and 7 F480M DAO rows, the star of row 6 among them, and adds no leftover or crater to the unmasked renders. Leaving the vetoed fits out of the per-frame model as well lowers the unmasked F212N craters of 50 MJy/sr or more of the four tiles from 321 to 296 and changes no leftover and no masked render. With fix A stacked on it the count falls to 235, the five dips left on negative SATURATED cores among the craters that go, and the masked render does not change. The recipe sets it at 0.05, with the code default off (sections "Vetting of the snowball-like satstar rows" and "Snowball veto run").
  - Of the 16 NO_ROW_NEAR_HOST events, 10 are classed STAR, 1 PSF_STRUCTURE and 5 UNCLEAR. All of them lie inside the K = 4 mask, so the STAR events are missed stars that the mask hides (section "Completeness inside the K = 4 mask").
  - A seed pass at residual peaks near satstar hosts, draft PR #1412, gives all 9 o105 targets a vetted row in a replay of o105 F212N. The seed build missed them because photutils DAOStarFinder suppresses peaks within 2.5 FWHM of a brighter one by default. The pass lowers the unmasked F212N leftovers of 50 MJy/sr or more from 604 to 545, adds one crater at an over-fitted false companion and leaves the masked render almost unchanged. It also adds 1085 rows at its seeds, and a second visit of the Brick gives such seeds a purity of 0.05 ± 0.01 with one match set and 0.13 ± 0.02 with a wider one, against 0.57 ± 0.01 and 0.68 ± 0.01 for vetted rows in the same zone. It stays an opt-in switch, off by default (section "Seed pass at residual peaks").
  - On o105, fix C clears its 10 targets and fix B its 5 targets and 1 unexplained event in the unmasked render. An independent visit confirms the rows that fix C adds near saturated hosts at 0.24 ± 0.03, against 0.84 ± 0.03 for the rows that the exemption already keeps. Fix B adds 104 F212N and 8 F480M rows of unmeasured purity and 3 new craters. Both stay opt-in switches, off by default (section "Fix B and fix C on o105").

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
| NO_ROW_NEAR_HOST | No m6 vetted, seed or m7 raw row at the event, and a host row at 1.50 to 3.93 r_sat. The section "Completeness inside the K = 4 mask" tests whether the residual is a faint star or PSF structure. Unexplained. |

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

At k = 5 the 57 landing components are among the 158 flagged F212N components, and the other 101 lie elsewhere in the F212N frames. In F212N, 13 flagged components lie beside an accepted satstar row at k = 20: 4 components classed star-like with a highest SCI of 13687 to 136497 MJy/sr and 9 components classed snowball-like with 39 to 480 MJy/sr (`results/negative_pixel_sweep.md` lists them). The section "Vetting of the snowball-like satstar rows" vets the accepted rows beside the snowball-like components. In F480M, 747 of the 869 flagged components at k = 5 lie beside an accepted satstar row, so fix A of the section "Candidate fixes" is scoped to F212N.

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

**NO_ROW_NEAR_HOST.** No m6 vetted, seed or m7 raw row lies at the event, and the event lies 1.50 to 3.93 r_sat from its host row, with a median of 2.29. A residual of this kind can be a faint star that no stage of the chain found, or PSF structure of the host that the model leaves behind; the study did not tell the two apart. The test of the section "Completeness inside the K = 4 mask", made after the study, classes 10 of them as stars, 1 as PSF structure and 5 as unclear.

| quantity | value |
|---|---|
| events | 16 |
| with an m7 raw row flagged saturated or replaced within 0.2 arcsec | 8 |
| with an m7 raw row of flux_fit 1e4 or more within 0.2 arcsec | 8 |
| host sep over r_sat, min | 1.50 |
| host sep over r_sat, median | 2.29 |
| host sep over r_sat, max | 3.93 |

**HOST_CORE_RESIDUAL.** The event lies 0.09 to 1.63 r_sat from an accepted satstar host row, at or beside its core. The host row is in the catalogue, and the residual remains; the cause was not diagnosed.

**ROW_LOST_AFTER_PERFRAME_DAO.** The event has a seed row and a per-frame DAO row and no m7 raw row, and a SATURATED core of the event has an accepted satstar row; the host row lies 1.10 to 1.56 r_sat from the event. The study did not trace the step between the per-frame fit and the m7 raw catalogue that drops the row. After the study, fix B and the snowball veto each clear o105 F212N (8509, 3543), and the fix B run places its loss at the second pass of replace_saturated in the merge; the vetting places the loss of o130 F212N (5817, 3135) in the merge as well.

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

One of them bears on the vetting of the section "Vetting of the snowball-like satstar rows". The covering frame nrcb3 exposure 5 of o130 F212N (5817, 3135) holds a landing component of 45 px that the k = 20 table lists as snowball-like, with an accepted satstar row of flux_fit 8130 beside it. The host row of the event has flux_fit 8063. The vetting made after the study shows that this accepted row, row 6 there, is a fit to a snowball that replaced the DAO row of the star at the event, and that the host row of the event is that row.

![HOST_CORE_RESIDUAL o105 F212N (9239, 3286)](figures/stamp_o105_F212N_9239_3286.png)

*Figure: HOST_CORE_RESIDUAL leftover o105 F212N mosaic (9239, 3286), value 2689.6 MJy/sr, host flux_fit 5.15e4 at 0.81 r_sat. The m7 vetted row of the host lies 0.1024 arcsec from the event; a per-frame DAO row lies at the event in 1 of 4 covering frames, with flux_fit 3.91e4. The event lies on the lower side of a bright star. e7nm has a positive and a negative lobe across the core, and e7fin masks a large disc. The event has no landing component, and the frame panel shows no satstar marker.*

![NO_ROW_NEAR_HOST o105 F212N (9235, 3298)](figures/stamp_o105_F212N_9235_3298.png)

*Figure: NO_ROW_NEAR_HOST leftover o105 F212N mosaic (9235, 3298), value 122.5 MJy/sr, at 2.61 r_sat from a host row with the same flux_fit as in the previous figure. The data show an elongated pair of sources about 10 mosaic px below and to the right of the event, where the model has one source. e7nm is strongly positive at the pair and positive at the event, and the e7fin disc covers the event. The frame panel shows no distinct source at the event.*

## Candidate fixes

An upper bound counts an event as cleared when the fix repairs the stage at which the event loses its row. The bounds come from the event lists, the proxy and the one-frame replays; the study made no render with any fix. The sections "Fix A render" and "Fix B and fix C on o105" report the renders of fixes A to C made after the study; fix D has no render result. Bound D counts the rejected o130 star and its two neighbours.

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

## Fix A render

Fix A was written after the study as the opt-in switch NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA = N of draft PR #1408, which is stacked on PR #1360. With N set, the F212N single-exposure event masks also drop the SATURATED pixels whose SCI lies below −N ERR. It was rendered on o130 and o118 F212N, which hold 40 of the 57 S1 events, at N = 10 and N = 5, with the code of the e7 run and the change merged in by hand. m7 photometry and the satstar finder do not read this mask, so the catalogues do not change. `results/fix_a_render.md` holds the arms and all tables.

- **Masked residual.** The K = 4 masked residual does not change: e7fin and the masked arms differ in 0 px on o130 and 0 px on o118. The K = 4 mask already blanks the box of 7 × 7 px around each of the 40 S1 events of the two tiles.
- **Data i2d.** The rebuilt F212N data i2d loses the snowball dips. At the 40 S1 events the median dip is 109 MJy/sr with the switch off, 5 MJy/sr at N = 10 and 3 MJy/sr at N = 5; the dips above 50 MJy/sr number 39, 1 and 0. The footprint mask does not act on the data i2d, so this change reaches the data product of a full run.
- **Unmasked residual.** The S1 events with a listed crater within 3 px number 40 in e7nm, 1 at N = 10 and 0 at N = 5. Over both tiles the craters deeper than 50 MJy/sr fall from 129 to 89 and 88. The leftovers of 100 MJy/sr or more stay at 31, and those of 50 MJy/sr or more rise from 162 to 165 and 166. Each new leftover lies within 1 mosaic px of a changed pixel, with a residual peak of 51 to 56 MJy/sr.
- **Side effect.** In the data i2d the core of the accepted row of flux_fit 1.54e6 at o118 (6122, 1676) rises by up to 1468 MJy/sr on a core of 18 501 MJy/sr, because the mask drops a SATURATED core pixel of one frame at −14 ERR. That core lies inside the footprint mask of the masked residual. N = 5 adds a rise of 7 to 78 MJy/sr in 4 px at o118 (7592, 964), the core of a row of flux_fit 2.46e6.
- **Area.** The switch sets 309 and 276 detector px to DO_NOT_USE on o130 and o118 at N = 10, and 351 and 317 at N = 5.

| tile | tag | leftovers >=50 | >=100 | >=200 | >=500 | >=1000 | craters >=50 | >=200 | >=500 |
|---|---|---|---|---|---|---|---|---|---|
| o130 | e7nm | 70 | 13 | 11 | 4 | 2 | 56 | 14 | 3 |
| o130 | s10nm | 71 | 13 | 11 | 4 | 2 | 33 | 11 | 3 |
| o130 | s5nm | 71 | 13 | 11 | 4 | 2 | 33 | 11 | 3 |
| o130 | e7fin = b0fin = s10fin = s5fin | 50 | 1 | 0 | 0 | 0 | 5 | 0 | 0 |
| o118 | e7nm | 92 | 18 | 7 | 3 | 1 | 73 | 26 | 2 |
| o118 | s10nm | 94 | 18 | 7 | 3 | 1 | 56 | 24 | 2 |
| o118 | s5nm | 95 | 18 | 7 | 3 | 1 | 55 | 24 | 2 |
| o118 | e7fin = b0fin = s10fin = s5fin | 79 | 16 | 4 | 1 | 0 | 5 | 0 | 0 |
| both | e7nm | 162 | 31 | 18 | 7 | 3 | 129 | 40 | 5 |
| both | s10nm | 165 | 31 | 18 | 7 | 3 | 89 | 35 | 5 |
| both | s5nm | 166 | 31 | 18 | 7 | 3 | 88 | 35 | 5 |
| both | masked arms | 129 | 17 | 4 | 1 | 0 | 10 | 0 | 0 |

| statistic | production | d0 | d10 | d5 |
|---|---|---|---|---|
| median dip | 111 | 109 | 5 | 3 |
| max dip | 489 | 489 | 81 | 16 |
| dips > 50 (of 40) | 39 | 39 | 1 | 0 |
| dips > 20 (of 40) | 40 | 40 | 4 | 0 |

**Decision of 2026-12-03.** N = 5 goes into the F212N recipe; the code default stays off. Fix A leaves the K = 4 masked residual of the e7 recipe as it is and changes the data i2d and the unmasked residual.

## Fix B and fix C on o105

Fixes B and C were tested on o105 after the study; `results/fix_b_c_test.md` holds the arms and all tables. Fix C is the opt-in switch M7_SEED_KEEP_SATURATED_HOST of draft PR #1407, run with a companion keep S/N of 45 in F212N and the keep off in F480M. Fix B sets SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN to 0.05 and was run as finalize only. The arm CB runs both. All 60 o105 events of this study are features of e7nm that e7fin hides, so the clearing is judged on the unmasked renders.

- **Fix C** clears 10 of its 10 targets, leftovers of 104 to 235 MJy/sr, and 0 other events. The unmasked F212N leftovers of 50 MJy/sr or more fall from 604 to 578, and the masked ones from 471 to 456; leftovers of 500 MJy/sr or more and craters of 200 MJy/sr or more do not change. The merged seed keeps 441 far companions against 51 in e7, and the F212N catalogue gains 80 rows without an e7 row within 1 px.
- **Purity of the C rows.** An independent visit of the Brick confirms the population that the switch adds, rows near a saturated host at S/N 45 or more, at 0.24 ± 0.03 against local chance, n = 236. The rows that the exemption already keeps reach 0.84 ± 0.03 at S/N 40 or more and 0.76 ± 0.07 at S/N 50 or more. By this test about three in four of the rows that the switch adds are unconfirmed, although they absorb residual flux. The test is in another filter and field, and the completeness of the other visit next to a heavily saturated star was not measured, so the purity may be a lower bound.
- **Fix B** clears the 5 B targets and 1 other event, the ROW_LOST_AFTER_PERFRAME_DAO leftover o105 F212N (8509, 3543). The unmasked F212N leftovers of 200 MJy/sr or more fall from 35 to 29, and the masked counts do not change. The guard is not band-scoped, and B adds 104 F212N and 8 F480M rows and 3 new craters, which the box rule misses. Of the 102 F212N rows that B keeps, 10 over-subtract in Bnm, with a mean residual of the 3 × 3 px below −50 MJy/sr, against 3 in e7nm. No other visit holds the B rows, so their purity is not measured.
- **CB** adds the two results. It clears 16 of the 60 o105 events and leaves 571, 93 and 28 unmasked F212N leftovers of 50, 100 and 200 MJy/sr or more, against 604, 114 and 35 in e7nm.
- **Residual rotation test.** In e7nm it passes 0.939 of the C seed rows without an e7 row that have an unsaturated host and 0.810 of those with a saturated host, and 0.921 and 0.917 of the cut rows of S/N 20 to 45 without an e7 row. The independent visit confirms unsaturated-host rows at 0.76 to 0.84 and saturated-host rows at 0.07 to 0.29. The rotation test therefore does not tell a companion from a host-PSF error without six-fold symmetry, and the purity above does not rest on it.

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

**Decisions of 2026-12-03.** Fix C stays an opt-in switch, off by default and outside the recipe, with no test of a higher S/N floor. The evidence README of PR #1377 now notes that a pass of the residual rotation test near bright stars is not evidence that a row is real. Fix B stays opt-in and is not adopted, with no further test.

## Vetting of the snowball-like satstar rows

After the study, the 9 accepted satstar rows beside the snowball-like components of the k = 20 table were vetted on the opt arm; `results/snowball_row_vetting.md` holds the method and the tables. All of them are fits to snowballs: 9 rows are of class SNOWBALL, 0 of class STAR and 0 of class UNCLEAR. They share one signature:

- n_frames_fit 1 and seed_kind dqsat, in 9 of the 9 rows;
- in the landing frame, a SATURATED component of 45 to 93 px with a negative lowest SCI, inside a ring of JUMP_DET pixels: the JUMP_DET ring fraction is 1.00 in 9 rows;
- in the other covering frames, a largest excess of 0.4 to 2.2 % of the peak that a star of the fitted flux would give.

In 3 rows another frame reaches an S/N above 5, and in each of them a catalogued neighbour lies 0.11 to 0.14 arcsec from the row. Of the 9 rows, 5 are in the m7 vetted catalogue. e7fin masks all of them: the 29 pixels within 3 mosaic px of each row are NaN.

| row | tile | landing frame | detector pixel | flux_fit | qfit | SATURATED area px | lowest SCI | highest SCI | JUMP_DET ring fraction | other covering frames | largest other-frame excess | expected peak | excess over expected peak % | largest other-frame S/N | in m7 vetted |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | o105 | nrca4 exposure 2 | (1376, 1349) | 13269 | 3.41 | 45 | −138 | 65 | 1.00 | 1 | 6 | 1360 | 0.4 | 2.6 | no |
| 1 | o118 | nrcb1 exposure 4 | (1137, 1781) | 10314 | 4.54 | 45 | −602 | 480 | 1.00 | 5 | 22 | 1020 | 2.2 | 7.4 | yes |
| 2 | o118 | nrca4 exposure 5 | (1707, 1320) | 7804 | 2.33 | 45 | −678 | 111 | 1.00 | 5 | 3 | 782 | 0.4 | 1.3 | no |
| 3 | o118 | nrcb2 exposure 6 | (1468, 1486) | 14616 | 3.86 | 45 | −639 | 39 | 1.00 | 3 | 9 | 1619 | 0.6 | 3.5 | no |
| 4 | o130 | nrca1 exposure 2 | (394, 2034) | 23082 | 1.32 | 45 | −525 | 75 | 1.00 | 4 | 54 | 2478 | 2.2 | 19.1 | yes |
| 5 | o130 | nrcb3 exposure 5 | (210, 482) | 8167 | 2.32 | 45 | −921 | 388 | 1.00 | 1 | 8 | 826 | 0.9 | 3.0 | yes |
| 6 | o130 | nrcb3 exposure 5 | (217, 488) | 8130 | 2.90 | 45 | −640 | 391 | 1.00 | 1 | 8 | 845 | 1.0 | 3.2 | yes |
| 7 | o130 | nrcb1 exposure 6 | (1092, 997) | 4813 | 3.99 | 45 | −107 | 286 | 1.00 | 5 | 7 | 505 | 1.4 | 2.6 | yes |
| 8 | o138 | nrca1 exposure 1 | (1434, 1838) | 24180 | 2.73 | 93 | −1652 | 170 | 1.00 | 5 | 25 | 2583 | 1.0 | 10.4 | no |

![The 9 vetted satstar rows](figures/vet9_sheet.png)

*Figure: the 9 vetted rows, one per line in the order of the table above. The first three columns are the e7nm data, model and residual of the F212N mosaic, 41 × 41 mosaic px; the residual title gives its minimum within 3 mosaic px. The last two columns are the SCI of the landing frame and of the other covering frame with the largest S/N, 21 × 21 detector px, with SATURATED contours in red and JUMP_DET contours in cyan, which look grey where the two coincide. The green cross marks the row. The grey-scale panels use an arcsinh stretch on which bright pixels are white. In the data, black pixels lie at or next to the cross. In each landing frame the SATURATED contour holds a mix of black and white pixels, with black at the cross, and S/N None marks a frame whose pixels within 1.5 px are all SATURATED or DO_NOT_USE. No other frame shows a source at the cross; in rows 1, 4, 5, 6 and 8 a neighbouring source lies a few px from it. Rows 5 and 6 lie in the same frame, and their e7nm residual is strongly positive between them, at the star that row 6 replaced.*

**Row 6 replaced a real star.** The m7 raw row 6, on o130 nrcb3 exposure 5, carries replaced_saturated: the merge swapped the DAO row of a star at mosaic (5817, 3135), with satstar_dao_flux 1188 at 0.106 arcsec, for the snowball fit. The star has an F212N m6 vetted row of flux 2096, an F480M m6 vetted row of flux 4951 and an F480M m7 vetted row of flux 5022. F212N m7 vetted has 0 rows near the star, in the opt arm and in production. Production carries the same single-frame row with flux 9346.4, against 8063 in the opt arm, and its nearest unsaturated F212N row lies 0.393 arcsec from the star, so production loses the star as well. The production render prod5 lists no leftover there because its residual over data peak, 0.682, is under the cut of 0.7: the brighter production model puts 52 MJy/sr of model light on the star, against 24 MJy/sr in e7nm.

| render | residual over data peak | residual peak | model at the star |
|---|---|---|---|
| prod5 | 0.682 | 109.7 | 52 |
| c7fin | 0.729 | 117.1 | 46 |
| e7nm | 0.915 | 147.0 | 24 |

This star is the event o130 F212N (5817, 3135) of the section "Unexplained events", whose host row of flux_fit 8063 is row 6. The vetting thus names the stage at which this event loses its row: the merge, where row 6 replaced its DAO row. The cause classes of this folder are kept as the study made them.

**Veto counts.** `results/snowball_veto_counts.md` counts the accepted satstar rows of the four tiles, in both bands, that candidate veto rules would remove. Rule (a) removes a single-frame row when other frames cover it and their largest excess stays under a fraction T of the expected peak; rule (b) reads the snowball signature of the landing frame; rule (c) removes every single-frame row with two or more covering frames. The file defines the rules exactly.

| rule | F212N rows | F212N in m7 vetted | F480M rows | F480M in m7 vetted |
|---|---|---|---|---|
| (a) at 2 % | 210 | 12 | 6 | 4 |
| (a) at 5 % | 234 | 19 | 11 | 7 |
| (a) at 10 % | 242 | 23 | 13 | 9 |
| (b) | 10 | 6 | 28 | 28 |
| (b1) | 9 | 5 | 2 | 2 |
| (c) | 1931 | 1724 | 397 | 393 |

- Rule (a) at 5 % removes all 9 vetted rows; at 2 % it keeps row 1, whose excess is 2.2 %. It removes 0 rows of class S, a real saturated star, at any threshold.
- Rule (b) removes the 9 vetted rows and 29 rows of class S, 29 of them in m7 vetted.
- Rule (c) removes 1724 F212N and 393 F480M rows of m7 vetted. Of the 1703 F212N rows that only rule (c) removes, 1595 have an F480M m7 vetted row with nmatch 2 or more within 0.06 arcsec, and their other covering frames show a median excess of 102.7 to 103.7 % of 0.1 × flux_fit per tile; these rows look like stars that saturated in one exposure.
- Rule (a) also removes the 36 rows of class U, under which a real fainter star lies: 30 at 5 % and 6 more at 10 %. In 33 of them the satstar row replaced the DAO row of that star, with flux_fit 10 to 992 times the DAO flux. Removing such a row corrects the flux, and it loses the star unless the DAO row comes back.

**Decision of 2026-12-03.** The veto is rule (a) at 5 % in both bands, together with a restore of the replaced DAO row when a row is vetoed. The section "Snowball veto run" reports its run.

## Snowball veto run

The veto chosen on 2026-12-03 ran after the study on all four tiles at FRAC 0.05; `results/snowball_veto_run.md` holds the method and the tables. Draft PR #1410 holds the veto, the restore of the replaced DAO row, the restored-row test, the change to flag_near_saturated and the exclusion of the vetoed fits from the per-frame model, at 62a5829c; draft PR #1411 holds the footprint mask that leaves the vetoed rows out and picks the exclusion, at 64371e9e. CI passed on both heads.

- **Rows.** The run vetoes 289 F212N and 12 F480M rows, among them every row that rule (a) at 5 % removes in the veto counts and all 9 vetted rows. It restores 81 F212N and 7 F480M DAO rows. Of the 30 class U rows at 5 %, 27 come back as DAO rows with their flux before the overwrite, and 26 of those are in m7 vetted; 28 of the 30 were absent from the m7 vetted table of e7. At o130 the DAO row of flux 1188.4 that row 6 had replaced comes back, with nmatch 1. One o138 F212N row that is not vetoed is lost to a regrouping of the in-field dedup.
- **Unmasked renders.** The F212N leftovers of 50 MJy/sr or more fall on every tile, on o105 from 604 to 597, and F480M does not change. The run adds 0 leftovers and 0 craters, and the box scans find 0 regressions. It clears the ROW_LOST_AFTER_PERFRAME_DAO leftover o105 F212N (8509, 3543), whose box maximum falls from 234 to 42 MJy/sr, and the crater of depth 252 at o130 F212N (1971, 2061) beside vetted row 4, which falls to 6.
- **Masked renders.** onfin equals e7fin, because its mask still reads the vetoed rows. With the mask of PR #1411 the F212N leftovers of 50 MJy/sr or more of the four tiles go from 841 to 842, and the freed area is 0.026 to 0.056 % of the finite F212N pixels. The added leftover, o105 F212N (9812, 2701) with a peak of 51 MJy/sr, is a faint unmodelled source 0.091 arcsec from an m7 star, also present in e7nm.
- **Landing-frame model.** Of the 301 vetoed rows, 32 have an unmasked crater of 50 MJy/sr or more within 5 px. At 31 of them the landing exposure has a residual of −144 to −6248 MJy/sr, because in that run the per-frame satstar model of the landing exposure still subtracted the vetoed fit. The DQ_SAT dilation keeps these pixels NaN in the masked renders.
- **Vetoed fits left out of the per-frame model.** The render adds the share of each vetoed fit back to its base and leaves the vetoed row out of the satstar model. Of the 32 rows above, 26 lose their dip, and the unmasked F212N craters of 50, 200 and 500 MJy/sr or more of the four tiles fall from 321, 111 and 34 to 296, 99 and 26. The leftovers, F480M and the masked renders do not change, apart from the accepted leftover at o105 F212N (9812, 2701) that the mask of PR #1411 already gave. Of the 6 rows that keep a shallower dip, 5 sit on negative SATURATED core pixels of the landing frame, the snowball cores of S1, where the landing model is now 3 to 112 MJy/sr. The sixth, o138 F212N (742, 2051), is a vetoed row of flux_fit 134010 at 0.198 arcsec from an m7 row of flux 258382. One new dip lies near a vetoed row, o138 F212N (746, 2049) with a depth of 71 MJy/sr, under the crater rule; no leftover appears.
- **Check of the o138 row.** The row of flux_fit 134010 lands in exposure 4 on a SATURATED and DO_NOT_USE stripe at the top edge of the detector, rows 2041 to 2043 over columns 715 to 735, 6.4 px above the saturated core of the m7 row of flux 258382; `results/o138_vetoed_row_check.md` holds the tables. Its excess in exposure 4 is −130 on SCI and −695 after the per-frame model of onvfn, which holds the neighbour, is subtracted. In exposure 5, where the position lies inside the detector, it is 96 and 15, against a threshold of 670 and about 13401 for a real star of that flux. The fit is neither a snowball nor a companion, and the veto removes it correctly. Of the 301 vetoed rows, 6 have a brighter row within 0.2 arcsec, and all of them stay below the threshold in their other exposures, so no bright-neighbour guard is added.
- **Stacked with fix A.** The renders without the vetoed fits were made again with fix A at N = 5, PR #1408, on the four tiles in F212N; `results/veto_fix_a_stacked_render.md` holds the tables. None of the 5 dips on negative SATURATED cores keeps a crater of 50 MJy/sr or more within 3 px, and the unmasked F212N craters of 50, 200 and 500 MJy/sr or more of the four tiles fall from 296, 99 and 26 to 235, 91 and 26, against 322, 112 and 34 in e7nm. The unmasked leftovers of 50 MJy/sr or more go from 1082 to 1086, and those of 100 MJy/sr or more stay at 199. The 4 new leftovers sit at the rim of masked negative discs, with residual peaks of 51 to 56 MJy/sr and no catalogue star; they are the leftovers that the fix A render at N = 5 adds as well. The masked render does not change: onvn equals onvf, with 842 leftovers and 28 craters of 50 MJy/sr or more.
- **flag_near_saturated.** Skipping the vetoed rows removes the flag from 1551 of 135947 flagged F212N rows and 31 of 5530 flagged F480M rows, and gives it to none.
- **Restored-row test.** At FRAC 0.05 it drops 1 of the 89 new DAO rows that it reads, an o138 F480M row of flux 8.3. Its power is low: the threshold lies below the annulus sigma for 82 of the 89 rows.

| tile | band | rows of (a) at 5 % in the counts, in m7 vetted | DAO overwrites among them | rows vetoed in the run | replaced rows gone from m7 | DAO rows restored | restored at an overwrite of the counts | new DAO rows in m7 raw, in m7 vetted |
|---|---|---|---|---|---|---|---|---|
| o105 | F212N | 69 (5) | 24 | 96 | 69 | 34 | 24 | 34 (25) |
| o118 | F212N | 36 (5) | 9 | 41 | 36 | 9 | 9 | 9 (7) |
| o130 | F212N | 49 (6) | 12 | 58 | 49 | 14 | 12 | 14 (11) |
| o138 | F212N | 80 (3) | 16 | 94 | 81 | 24 | 16 | 25 (20) |
| o105 | F480M | 5 (3) | 4 | 6 | 5 | 4 | 4 | 4 (4) |
| o118 | F480M | 2 (1) | 0 | 2 | 2 | 0 | 0 | 0 (0) |
| o130 | F480M | 3 (2) | 2 | 3 | 3 | 2 | 2 | 2 (2) |
| o138 | F480M | 1 (1) | 1 | 1 | 1 | 1 | 1 | 1 (1) |
| all | F212N | 234 (19) | 61 | 289 | 235 | 81 | 61 | 82 (63) |
| all | F480M | 11 (7) | 7 | 12 | 11 | 7 | 7 | 7 (7) |

The F212N vetoed rows that keep a shallower dip of 50 MJy/sr or more within 3 px once the vetoed fits are left out of the per-frame model:

| tile | vetoed row px | flux_fit | onnm crater depth | onnm depth over model | onvfn crater depth | onvfn depth over model | landing frame |
|---|---|---|---|---|---|---|---|
| o105 | (5103, 3567) | 12603 | 571 | 1.06 | 53 | 0.10 | negative SATURATED core in the landing frame, SCI minimum −138 MJy/sr |
| o118 | (3861, 3869) | 7758 | 156 | 1.43 | 80 | 0.79 | negative SATURATED core in the landing frame, SCI minimum −678 MJy/sr |
| o118 | (10023, 2005) | 14800 | 205 | 0.63 | 88 | 0.58 | negative SATURATED core in the landing frame, SCI minimum −172 MJy/sr |
| o130 | (5821, 3137) | 8063 | 173 | 0.53 | 116 | 0.32 | negative SATURATED core in the landing frame, SCI minimum −640 MJy/sr |
| o138 | (2993, 2215) | 20966 | 448 | 1.21 | 255 | 3.20 | negative SATURATED core in the landing frame, SCI minimum −1273 MJy/sr |
| o138 | (742, 2051) | 134010 | 1878 | 0.33 | 176 | 0.02 | positive core of 68 to 947 MJy/sr in the landing frame; detector-edge SATURATED stripe, 0.198 arcsec from the m7 row of flux 258382, see o138_vetoed_row_check.md |

| tile | dip px | onvfn depth | onvfn depth over model | onvnn crater within 3 px | onvnn min | onvnn max | fix A px within 3 px | NaN in onvn |
|---|---|---|---|---|---|---|---|---|
| o105 | (5103, 3567) | 53 | 0.10 | none | 6 | 30 | 8 | yes |
| o118 | (3861, 3868) | 80 | 0.79 | none | 2 | 16 | 7 | yes |
| o118 | (10023, 2004) | 88 | 0.58 | none | 0 | 10 | 5 | yes |
| o130 | (5819, 3138) | 116 | 0.32 | none | 1 | 80 | 3 | yes |
| o138 | (2993, 2214) | 255 | 3.20 | none | 1 | 35 | 23 | yes |

![Stamps of the o138 F212N vetoed row of flux_fit 134010](figures/o138_vetoed_row_stamps.png)

*Figure: the o138 F212N vetoed satstar row of flux_fit 134010, orange cross, and the m7 row of flux 258382 at 0.198 arcsec, cyan plus, in the two exposures that cover them, 31 × 31 detector px each: exposure 4, the landing exposure, in the top line and exposure 5 in the bottom line. Columns: SCI; DQ, with SATURATED red, JUMP_DET blue and both purple; the per-frame model with the vetoed fit, from onnm; the model without it, from onvfn; and the onvfn residual. The intensity panels use a symmetric log scale in MJy/sr, with NaN in white. In exposure 4 the orange cross sits on the red SATURATED stripe of the top detector edge, below the NaN rows, and above the SATURATED core of the neighbour; the model with the vetoed fit shows a second source there. In exposure 5 the same sky position lies inside the detector, its DQ shows no SATURATED pixel there, and SCI shows no source at the cross beyond the wing of the neighbour.*

**Decisions of 2026-12-03.** The recipe sets SATSTAR_SNOWBALL_VETO_FRAC = 0.05, and the code default stays off. The restored-row test stays at 5 %. The leftover at o105 F212N (9812, 2701) is accepted. The vetoed fits are left out of the per-frame model. The check of the o138 F212N row of flux_fit 134010 confirms its veto, and no bright-neighbour guard is added. The render of PR #1410 stacked with fix A, PR #1408, clears the five dips on negative SATURATED cores and leaves the masked render as it is.

## Completeness inside the K = 4 mask

The K = 4 mask removes residual events from the render and adds no catalogue row. A star that the chain misses inside a K disc is therefore absent from the catalogue and hidden in e7fin. After the study, the 16 NO_ROW_NEAR_HOST events were tested for this case; `results/no_row_near_host_test.md` holds the method and the tables. The position angle is the same in every covering frame, so presence in every exposure cannot tell a star from PSF structure of the host. The test uses the residual at the offset rotated about the host by multiples of 60 deg, the F480M residual, the shape of the residual and the catalogue rows near the event.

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

- The K disc of e7fin covers the peak pixel of all 16 events. The 10 STAR events are therefore missed stars inside the mask. No per-frame m7 DAO row lies within 1.5 px of any of the events; the nearest lies 3.0 to 10.4 px away. Of the STAR events, 3 have an F480M m6 vetted row within 0.051 arcsec that F480M m7 lacks as well.
- The PSF_STRUCTURE event, o105 F212N (2204, 4146), has a D1 of 0.74: the host leaves residuals as large as the event or larger at other rotations, with a misfit ring at 4.4 px from the host. Its F480M D3 of 4.1 leaves room for a companion inside the ring.
- The 5 UNCLEAR events include 2 that lean toward STAR.

The count covers the events of this study alone: F212N leftovers on o105 and o138 near hosts fainter than flux_fit 1e5. Missed stars under the leftover cut, near brighter hosts or in F480M were not counted.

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

![Residual stamps of the 16 NO_ROW_NEAR_HOST events](figures/shape16_stamps.png)

*Figure: per-frame e7nm residual of the 16 NO_ROW_NEAR_HOST events, one line per event, o105 first and then o138, each in order of mosaic y; one panel per covering frame, 17 × 17 detector px centred on the residual peak at the event. The colour scale is symmetric at 1.2 times the event peak, red positive and blue negative, with NaN in grey; the arrow points toward the host. Panel titles give the FWHM along the major and minor axes in px, the axis ratio q and rel, the angle of the major axis from the direction to the host in deg. Blank slots are covering frames without a stamp. The event is the red spot at the centre of every panel. At o105 (2204, 4146), the PSF_STRUCTURE event, red and blue lobes as strong as the event or stronger lie toward the host. At o105 (3232, 4128), exposures 2 and 6 show a large positive host residual where the other frames show a negative one; these two frames fit a different host row.*

**Decisions of 2026-12-03.** The K = 4 mask stays the remover of the host misfit at o105 F212N (2204, 4146). A seed pass at residual peaks near satstar hosts is to be tested on o105 first, which holds 13 of the 16 events. It is draft PR #1412, and the section "Seed pass at residual peaks" holds its results.

## Seed pass at residual peaks

After the PSF-structure test, an opt-in seed pass for the missed stars inside the K = 4 mask was tested on o105 F212N; `results/seed_pass_test.md` holds the method and the tables. Its targets are the 10 STAR events and the 2 UNCLEAR events that lean toward STAR, 9 of them on o105. Arm S has the switch on for F212N and arm O has it off; both ran the m7 per-frame stage, finalize and the renders from the opt plan of the e7 run, with the code of the e7 run and the change merged by hand. O equals e7 in every catalogue and in the pixel data of its renders.

- **Cause.** The seed build runs DAOStarFinder of photutils on the m7 detection image. In the photutils of the pipeline, min_separation=None means 2.5 FWHM, 5.85 px at F212N, and no pipeline call sets the parameter. Under that default, 10 of the 12 events give no detection within 1.5 px, because a brighter peak lies within 5.85 px; with min_separation 0, all 12 are detected. Fixes B and C act on existing rows, and no row of m6 or of the seed lies within 0.13 arcsec of any of the events; they recover 0 of the o105 targets.
- **The pass.** The switch M7_SEED_SATCOMP_FILTERS runs a second daofind with min_separation 0 in the m7 seed build and keeps detections 1.5 to 4 r_sat from an accepted satstar host that pass gates on S/N, prominence and six-fold rotation. The per-frame fit, the merge and the vetting then judge the seeds as they judge any other seed.
- **Targets.** Each of the 9 o105 targets gets a vetted row of flux 1159 to 1824 within 0.75 px. In the unmasked render the residual peak at the targets falls from a range of 109 to 182 MJy/sr to a range of 10 to 62 MJy/sr, and no target gets a crater. The K = 4 mask of e7fin already hid all of them.
- **Counts.** In the unmasked F212N render the leftovers of 50 MJy/sr or more fall from 604 to 545 and those of 100 or more from 114 to 97. The craters of 200 MJy/sr or more go from 44 to 45: the new one, at (8887, 182) with a depth of 205 MJy/sr, lies at an added row of flux 552, an over-fitted false companion. The masked render goes from 471 to 470 leftovers of 50 MJy/sr or more, and F480M does not change.
- **Rows.** The pass adds 1085 vetted F212N rows at its seeds and 115 other rows, and 44 rows of O have no row in S. The added rows have a median flux of 389.
- **Purity.** At seed level on the Brick, matched to a second visit, the window rows of the default gates have a purity of 0.05 ± 0.01 with match set A and 0.13 ± 0.02 with B, against 0.57 ± 0.01 and 0.68 ± 0.01 for vetted rows in the same zone. The best symmetry gate tested reaches 0.17 ± 0.04 with A and keeps 8 of the 10 STAR targets. The position angles of the added rows about their hosts show a two-fold anisotropy of 2.8 times the isotropic value, which fits the two-fold strut spikes of NIRCam. The o105 F480M check cannot separate real from false rows below flux 1000; above it, the added rows reach about half to 0.8 of the confirmation rate of existing rows of the same flux.
- **Runtime.** Finalize takes 14 min, 11 %, longer: 2:17:14 against 2:03:13 in h:mm:ss.

| tag | leftovers ≥ 50 | leftovers ≥ 100 | leftovers ≥ 200 | leftovers ≥ 500 | craters ≥ 50 | craters ≥ 100 | craters ≥ 200 | craters ≥ 500 |
|---|---|---|---|---|---|---|---|---|
| e7fin | 471 | 49 | 6 | 0 | 10 | 0 | 0 | 0 |
| Ofin | 471 | 49 | 6 | 0 | 10 | 0 | 0 | 0 |
| Sfin | 470 | 49 | 6 | 0 | 10 | 0 | 0 | 0 |
| e7nm | 604 | 114 | 35 | 12 | 102 | 90 | 44 | 18 |
| Onm | 604 | 114 | 35 | 12 | 102 | 90 | 44 | 18 |
| Snm | 545 | 97 | 34 | 12 | 102 | 90 | 45 | 18 |

**The min_separation default.** Since the photutils checkout of the pipeline was rebased on 2026-06-08, every daofind call of the pipeline has used min_separation = 2.5 FWHM, 5.85 px at F212N; before, it used 0. The Brick catalogues of August to November 2026 and the o105 products were made with the default. Near saturated hosts the default suppresses a faint peak within 5.85 px of a brighter one, as it does at 10 of the 12 events above. Its effect on the catalogues away from bright stars has not been measured. A daofind with min_separation 0 on the o105 detection image gives 1647801 raw detections against 186828 for the main F212N daofind, but that pass also uses a looser roundness limit, so the ratio does not isolate the effect of min_separation.

**Decisions of 2026-12-03.** PR #1412 stays an opt-in switch, off by default and outside the recipe, with no symmetry gate and no test on other tiles. The min_separation default gets this note alone, with no test.

## Limits

- The classes come from the opt arm of the e7 run; this folder holds no classification of the control arm.
- The proxy of fix A uses the landing frame alone, leaves out the weights of the other contributing frames and is no render. The sweep counts components and does not test how a SATURATED-aware mask changes the rows beside them.
- The seed cut was re-evaluated on the m6 vetted rows; no seed was rebuilt and no per-frame fit was run with a changed rule.
- The replays cover one frame of each star. Other frames, the merged catalogue and the render were not replayed.
- The snowball reading of S1 rests on the DQ flags and SCI values of the landing frames. The ramps were not read, and other origins of negative SATURATED pixels were not tested.
- The vetting covers the 9 rows of the k = 20 table. Row 6 is the only replaced star that was traced into production.
- The veto ran at FRAC 0.05 alone, as finalize on copies of the e7 trees with the change merged by hand. Its restored-row test has little power at that fraction. The exclusion of the vetoed fits from the per-frame model acts in the render alone and was tested by new renders of the products of that run; the render stacked with fix A covers F212N alone and uses the code of the veto run with fix A picked onto it.
- Fixes B and C were tested on o105 alone. The purity of the C rows comes from another field and filter, the Brick in F182M against F200W, and the completeness of the second visit next to a heavily saturated star was not measured. The purity of the B rows was not measured.
- The seed pass was replayed on o105 F212N alone; o138 got seeds in an offline run of the pass. Its purity at seed level comes from the Brick in F182M against F200W, with another PSF model, and the second visit confirms only 0.57 to 0.68 of the control rows near saturated hosts. The o105 F480M check has no power below flux 1000, and the second daofind of the pass was not timed.
- The PSF-structure test cannot use presence in each exposure, because the position angle is the same in every covering frame; its classes rest on the rotated residuals, the F480M residual, the shape and the catalogue rows. Only the F212N events on o105 and o138 were tested. D3 subtracts the F480M residual at the rotations, so a strong F480M host misfit lowers it: at o105 (3232, 4128) D3 is −43.7. D1 compares the residual with the same offset rotated about the host, as the residual rotation test of the section "Fix B and fix C on o105" does. That test passes 0.917 of the cut rows with a saturated host and 0.921 of those with an unsaturated host, while the independent visit confirms saturated-host rows at 0.07 to 0.29 and unsaturated-host rows at 0.76 to 0.84, so a rotation criterion by itself may not tell a star from a host-PSF error without six-fold symmetry; D1 asks for a ratio of 2 or more to the largest rotation, which is stricter than that test. Of the 10 STAR events, 8 also have F480M support, and 2 rest on D1 and the shape.
- Fix A was rendered on two tiles in F212N, with the change merged by hand onto the code of the e7 run. The residual arms are scored against the production data i2d, which holds the snowball dips, so the residual over data values above 2 are inflated by the dips. o105, o138 and F480M were not rendered.
- The edge classes use dE of 12 mosaic px or less, wider than the edge band of 8 px. The component of e7fin that hides o105 F212N (23, 17) was not identified.
- The 3 edge events with a seed row and a per-frame DAO row and no m7 raw row, the ROW_LOST_AT_VETTING event and the 2 ROW_LOST_AFTER_PERFRAME_DAO events were not traced through the merge and vetting code.
- The pair of o138 F212N (8633, 2587) has a ratio of 0.820; whether its two rows are one star measured twice was not checked.
- The cause classes count events, and events can lie close to each other: 30 pairs of events lie within 13 mosaic px in the same tile and band, so some events may belong to one source.
- The seed rule counts the dominating source of o118 F480M (3549, 1675) as unsaturated although its frame has SATURATED pixels at the star. The saturated flag of the dominating sources of the other seed-cut events was not checked against their frames.

## Open items

The follow-up of the study, as decided on 2026-12-02 and 2026-12-03, with its status.

- **Fix A.** Rendered on o130 and o118, which hold 40 of the 57 S1 events (section "Fix A render"). Decision: N = 5 in the F212N recipe.
- **Fix B.** Tested on o105, which holds 5 of the 9 events of its bound (section "Fix B and fix C on o105"). Decision: B stays opt-in and is not adopted, with no further test.
- **Fix C.** Tested on o105, which holds 10 of the 13 F212N events of its bound (section "Fix B and fix C on o105"). Decision: C stays an opt-in switch, off by default and outside the recipe, with no test of a higher S/N floor; the note on the residual rotation test is in the evidence README of PR #1377.
- **Snowball veto.** Run on the four tiles (section "Snowball veto run"). Decisions: SATSTAR_SNOWBALL_VETO_FRAC = 0.05 in the recipe with the code default off, the restored-row test kept at 5 %, and the o105 F212N (9812, 2701) leftover accepted. Done: the vetoed fits are left out of the per-frame model in PRs #1410 and #1411. Done: the check of the o138 F212N row of flux_fit 134010 at (742, 2051), a spurious fit on a SATURATED stripe at the detector edge, confirms its veto, and no bright-neighbour guard is added. Done: the render of PR #1410 stacked with fix A, PR #1408, on the four tiles in F212N clears the five remaining dips on negative SATURATED cores, lowers the unmasked craters of 50 MJy/sr or more from 296 to 235, adds 4 unmasked rim leftovers of 51 to 56 MJy/sr and leaves the masked render as it is.
- **Missed stars inside the K = 4 mask.** The PSF-structure test is done (section "Completeness inside the K = 4 mask"), and the K = 4 mask stays the remover of the host misfit at o105 F212N (2204, 4146). The seed pass at residual peaks near satstar hosts, draft PR #1412, was tested on o105 (section "Seed pass at residual peaks"). Decision: it stays an opt-in switch, off by default, with no symmetry gate and no test on other tiles.
- **The min_separation default of photutils.** Every daofind call of the pipeline has used 2.5 FWHM since the rebase of 2026-06-08 (section "Seed pass at residual peaks"). Its effect away from bright stars has not been measured. Open, with no test planned.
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
| `results/fix_a_render.md` | Fix A render on o130 and o118 F212N: arms, counts, pixel comparisons, S1 events, data i2d dips, new leftovers, side effects and area. |
| `results/snowball_row_vetting.md` | Vetting of the accepted satstar rows beside snowball-like components: signature, rows, other-frame light, row 6 and the star it replaced. |
| `results/snowball_veto_counts.md` | Rows that candidate snowball-veto rules remove over all accepted satstar rows of the four tiles, their classes and the class-S and class-U rows. |
| `results/fix_b_c_test.md` | Fix B and fix C test on o105: arms, counts, catalogue and seed changes, target events, new features, over-subtraction, residual rotation test and independent-visit test. |
| `results/snowball_veto_run.md` | Snowball veto run on the four tiles: counts, class U rows, the vetted rows, scores, the mask without the vetoed rows, flag_near_saturated, the restored-row test and the vetoed fits left out of the per-frame model. |
| `results/o138_vetoed_row_check.md` | Check of the o138 F212N vetoed row of flux_fit 134010: catalogue rows nearby, excess in the two covering exposures, positions, and the vetoed rows with a brighter row within 0.2 arcsec. |
| `results/veto_fix_a_stacked_render.md` | Render of the snowball veto stacked with fix A, F212N, four tiles: scores, the five negative-core dips, fix A pixels, new leftovers and the craters cleared near fix A pixels. |
| `results/no_row_near_host_test.md` | PSF-structure test of the NO_ROW_NEAR_HOST events: method, classes, checks and the per-event table. |
| `results/seed_pass_test.md` | Seed pass at residual peaks near satstar hosts on o105 F212N: cause, gates, targets, counts, row changes, position angles, Brick purity, symmetry ratios, F480M check and runtime. |
| `figures/cause_classes.png` | Cause classes by set. |
| `figures/stamp_<tile>_<band>_<x>_<y>.png` | Stamp figures of the events, laid out as the section "Classes" describes. |
| `figures/vet9_sheet.png` | Stamps of the vetted satstar rows, laid out as the section "Vetting of the snowball-like satstar rows" describes. |
| `figures/shape16_stamps.png` | Per-frame residual stamps of the NO_ROW_NEAR_HOST events, laid out as the section "Completeness inside the K = 4 mask" describes. |
| `figures/o138_vetoed_row_stamps.png` | Stamps of the o138 F212N vetoed row of flux_fit 134010 in its two covering exposures, laid out as the section "Snowball veto run" describes. |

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

The scripts that read the e7 products, ran the follow-up tests and wrote these files are not committed. The folder adds no code to the pipeline.
