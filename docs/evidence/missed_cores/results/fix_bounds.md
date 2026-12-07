# Candidate fixes and upper bounds on the events they clear

A bound counts an event as cleared when the missing stage is repaired. The bounds come from the event lists, the proxy and the one-frame replays; no render was made. Bound D counts the rejected o130 star and its two neighbours.

## Fixes

| fix | change | scope | upper bound | basis | side effects measured | side effects not measured |
|---|---|---|---|---|---|---|
| A | SATURATED-aware negative-pixel mask, F212N only, opt-in | S1, 57 events | 57 | Proxy depth of 50 MJy/sr or less for 57, 57, 54 and 34 of 57 events at k = 5, 10, 20 and 50. | F212N components flagged at k = 5, 10, 20, 50: 158, 153, 146, 107; beside an accepted row: 21, 18, 13, 7. F480M flagged: 869, 776, 634, 359; beside an accepted row: 747, 665, 532, 287. | A render with the mask; the effect on the components beside accepted rows. |
| B | Guard window of PR #1360 with MIN 0.05 and MAX at its default 0.8, environment only | COMPANION_OVERWRITTEN, 10 events | 9 | 9 events with a ratio of 0.073 to 0.185 lie in the changed window. | 192 F212N pairs change; residual 100 or more at 147, 50 to 100 at 17, below 50 at 28. | A finalize render with the window; the cost of rows kept at pairs with a small residual. |
| C | Seed-companion keep exemption for a saturated dominating source, F212N keep S/N 45 | SEED_COMPANION_CUT, 16 events | 13 | 11 F212N events need the code change, 2 need the keep S/N at 45; the 3 F480M events stay cut because the F480M exemption is off. | Re-evaluation of the rule on the m6 vetted rows: all 16 are cut now. | A seed rebuild, per-frame DAO fits and a render; the purity of the rows kept. |
| D | SATSTAR_OPTIN_FILTERS=F212N,F480M, environment only | two rejected stars and their two neighbours, 4 events | 3 | One-frame replay B accepts the o130 star with flux 4.81e5 and qfit 0.0896 and rejects the o118 star again (fit_quality_gate, qfit 18.2). | In the replayed o130 frame the accepted rows go from 275 to 281 and 8 accepted fluxes change by 2.0 to 7.7 %. | Other frames, the merged catalogue and the render. |
| E | Rows at the footprint edge | 37 events | 0 | No change proposed. | 36 of 37 lie inside the 8 px edge band. | Why detector-edge stars get no fit. |
| F | Unexplained classes and single-cause classes | NO_ROW_NEAR_HOST, HOST_CORE_RESIDUAL, ROW_LOST_AFTER_PERFRAME_DAO, ROW_LOST_AT_VETTING | 0 | No change proposed. | None. | Faint star against PSF structure; refit of the core residuals; merge and vetting traces. |

## Sums

| quantity | events | share of the 149 events % |
|---|---|---|
| bounds A to D | 82 | 55.0 |
| bounds A to C | 79 | 53.0 |
| edge events | 37 | 24.8 |
| unexplained events | 22 | 14.8 |
