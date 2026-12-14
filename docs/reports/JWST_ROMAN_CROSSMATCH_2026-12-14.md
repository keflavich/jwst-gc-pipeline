# JWST-GC (10678) × Roman 1054 v4 cross-match, and a check of the Roman catalogs

Built 2026-12-14 by `scripts/analysis/build_jwst_roman_matched_catalog.py` (module
`jwst_gc_pipeline/photometry/jwst_roman_match.py`).  Output:
`/orange/adamginsburg/jwst/gc-treasury/catalogs_joint_roman/2026-12-14_roman1054v4/`
(`gctreasury10678_x_roman1054v4.parquet`, 0.47 GB, 4,736,641 rows × 68 columns, plus
`.prov.json` and `frame_check.json`).

## Inputs

| Catalog | Path | Rows |
|---|---|---|
| Roman 1054 v4 (band-merged, Gaia-tied block adjustment, epoch 2026.78) | `/orange/adamginsburg/roman/gc_astrometry/v4/roman1054_gc_jwstgc_bandmerged_v4.parquet` | 4,736,641 |
| Roman v4 neighbours | `.../roman1054_gc_neighbours_v4.parquet` | — |
| JWST joint NIRCam (2026-12-01 m8_dedup, roll-corrected, dedup radius 0.2″) | `/orange/adamginsburg/jwst/gc-treasury/catalogs_joint/2026-12-01_nbrsub1284_m8dedup_satnbr_roll/gctreasury10678_joint_nircam.parquet` | 20,515,944 |

Neither catalog is shifted.  The match does not measure or apply an astrometric offset.

## Method

* **Row catalog is Roman.**  One output row per Roman object.  Roman has 0.11″ pixels
  and a ~0.12–0.2″ PSF; JWST F212N has a 0.07″ PSF.  One Roman object is therefore often
  a blend of several JWST stars, and the table says so per row instead of hiding it.
* **Fixed-radius association**, `scipy.spatial.cKDTree` on unit vectors.  No
  nearest-neighbour median, so CLAUDE.md Astrometry Rule #1 is not engaged.
  * `j_n_within_radius` — JWST sources within 0.15″ (about one Roman pixel plus
    centroid error).
  * `j_n_within_crowd` — JWST sources within 0.30″.
  * `j_isolated` — exactly one JWST source within 0.30″.
  * `j_f212n_sum_mag`, `j_f480m_sum_mag` — AB magnitude of the flux **summed** over
    all JWST sources within 0.15″.  This is the quantity comparable to a Roman blend.
    `j_{f212n,f480m}_mag` is the single nearest source.
  * Counts are exact.  The flux sum uses the 8 nearest sources; `j_sum_truncated`
    flags rows where that mattered (none in this build).
* **Frame check** (detection only): offset-histogram stacking via
  `astrometry_offsets.measure_offset(..., confirm_windows=True)` on reference stars
  (Roman: `~confused & pos_from_astro_bands & n_astro >= 3`, F213 15–19,
  `min_nn_dist > 0.4″`; JWST: `sky_clean_f212n`, unsaturated, `n_merged == 1`,
  F212N 14–19.5).  The build raises if any accepted block has |offset| > 40 mas.
  Against a dense reference the histogram peak can carry a few-mas bias
  (CLAUDE.md "histogram vs same-star"), so this detects a gross tie problem; it is not a
  measurement of the tie.

## Frame check result

JWST − Roman offset that moves JWST onto Roman, per Galactic-longitude block:

| l range (deg) | Roman ref | JWST ref | ΔRA (mas) | ΔDec (mas) | \|off\| (mas) | contrast |
|---|---:|---:|---:|---:|---:|---:|
| −0.650 … −0.471 | 144,435 | 0 | — | — | — | — |
| −0.471 … −0.292 | 149,672 | 0 | — | — | — | — |
| −0.292 … −0.114 | 143,379 | 36,384 | −3.7 | +1.3 | 3.9 | 743 |
| −0.114 … +0.065 | 222,688 | 47,726 | −1.5 | +3.6 | 3.9 | 1327 |
| +0.065 … +0.244 | 192,542 | 63,480 | −0.7 | +2.2 | 2.3 | 675 |
| +0.244 … +0.422 | 165,706 | 26,344 | −0.7 | +2.4 | 2.5 | 984 |
| +0.422 … +0.601 | 150,452 | 44,139 | −0.5 | +2.1 | 2.1 | 1688 |
| +0.601 … +0.780 | 121,479 | 34,427 | +0.5 | +2.0 | 2.1 | 1757 |
| pooled | 1,290,353 | 252,500 | | | 2.7 | 247 |

All six measured blocks agree to 2–4 mas, peaks at the first (1.0″) window, window-edge
fraction ≤ 0.004, contrast ≥ 675.  The two frames agree far inside the 0.15″ radius.
A coherent ~2 mas Dec term and a ~4 mas RA term at the western end are consistent in
size with the known histogram-vs-dense-reference bias and with the 2.3 mas Gaia↔VIRAC2
agreement; they were not interpreted further.

**Roman 1054 positions are apparent positions at epoch 2026.78 with no proper-motion
correction.**  JWST epochs are 2022–2023.  A GC star with 4–6 mas/yr proper motion moves
~15–25 mas over that baseline, inside the 0.15″ radius but a contributor to `j_sep_arcsec`.

## Match statistics

* 1,434,553 / 4,736,641 Roman objects (30.3 %) have ≥ 1 JWST source within 0.15″;
  11.3 % are isolated by the 0.30″ criterion.
* **The JWST joint catalog covers only part of the Roman footprint.**  Matched rows lie
  at l = −0.247 … +0.757.  Roman rows at l < −0.35 have no JWST counterpart because the
  JWST joint catalog does not cover that area (no JWST reference stars in the first two
  frame blocks).  Inside the JWST footprint (0.01° cells holding ≥ 20 matches;
  1,963,708 Roman rows, 41.5 % of the catalog) 73.0 % of Roman objects are matched,
  27.3 % are isolated and 52.1 % are blends (matched with ≥ 2 JWST sources within 0.30″).

  | Roman F213 (AB) | Roman rows in footprint | matched | isolated |
  |---|---:|---:|---:|
  | 12–15 | 36,787 | 0.78 | 0.63 |
  | 15–16 | 66,242 | 0.69 | 0.51 |
  | 16–17 | 212,798 | 0.71 | 0.34 |
  | 17–18 | 371,082 | 0.73 | 0.27 |
  | 18–19 | 263,212 | 0.80 | 0.25 |
  | 19–20 | 146,433 | 0.85 | 0.25 |
  | 20–22 | 43,169 | 0.88 | 0.33 |

  The unmatched fraction at the bright end (15–17) is not explained here.  Candidates are
  JWST saturation (satstar rows carry `sky_clean`/`saturated` flags) and Roman objects
  that are JWST blends outside the joint catalog's `cmd_default` selection.  Not checked.
* Matched separation: median 7 mas, 90th percentile 53 mas.  The small median is
  expected for fixed-radius association; it is not an astrometric measurement.

## Check of the Roman catalog

* **Bands.**  Finite fraction and AB magnitude (1st / 50th / 99th percentile):

  | band | finite | mag p1 | p50 | p99 |
  |---|---:|---:|---:|---:|
  | F062 | 0.089 | 17.3 | 22.7 | 24.5 |
  | F087 | 0.019 | 16.1 | 22.9 | 25.0 |
  | F106 | 0.292 | 16.9 | 22.6 | 24.3 |
  | F129 | 0.501 | 16.6 | 21.5 | 24.0 |
  | F146 | 0.093 | 15.9 | 19.3 | 22.7 |
  | F158 | 0.545 | 15.1 | 19.5 | 22.8 |
  | F184 | 0.601 | 14.4 | 18.3 | 21.4 |
  | F213 | 0.594 | 14.0 | 17.6 | 20.5 |

  F062, F087, F106 and F146 are sparse (2–29 % finite); portal CMDs use F129 and redder.
* **Flags.**  `confused` 5.8 %, `pos_from_astro_bands` 88.8 % (the rest take a position
  from non-astrometric bands and must not be used as astrometric references),
  `r_ref_ok` (the README's reference selection) 48.7 %, `nb_saturated` 3.2 %.
* **Epoch.**  `mjd_mean` median 61325.0 (2026-10), range up to 61333; some rows carry
  `mjd_mean = 0` (no valid detection time).  Not counted here.
* **Not done:** comparison with the Roman L3 `_cat.parquet` products, and the v4 vs v4raw
  block-adjustment comparison (the v4 README documents both).

## Photometric cross-check (open item)

Roman F213 (AB) minus JWST F212N (AB, flux-summed over the 0.15″ match), strictly
isolated rows only (one JWST source within 0.15″ **and** within 0.30″, not `confused`,
n = 397,758):

| Roman F213 | n | p16 | median | p84 |
|---|---:|---:|---:|---:|
| 14–15 | 12,515 | 0.161 | 0.228 | 0.308 |
| 15–16 | 23,576 | 0.163 | 0.259 | 0.464 |
| 16–17 | 53,117 | 0.104 | 0.177 | 0.231 |
| 17–18 | 73,221 | 0.054 | 0.166 | 0.220 |
| 18–19 | 55,629 | 0.024 | 0.165 | 0.245 |
| 19–20 | 34,504 | 0.019 | 0.180 | 0.293 |
| 20–21 | 12,578 | 0.029 | 0.235 | 0.411 |

Versus Roman F158 − F213 (F213 16–19): median 0.192, 0.177, 0.172, 0.170, 0.170 for colour
bins 0.5–1.0 … 2.5–3.5.  So there is a **~0.17 mag offset (Roman F213 fainter than JWST
F212N, in AB) that does not depend on colour over 3 mag of colour and is flat for
F213 = 16–20**.  It is a zero-point-like term, not a bandpass effect; a narrow-vs-wide
bandpass difference would track colour.  The cause (JWST aperture correction, Roman
F213 zero point, or the AB conversion of either catalog) is **unresolved**, and this
work does not attribute it to either side.  The portal shows the comparison on its
`calib` axes (`r_f213 − j_f212n_sum_mag` vs `r_f213`) and does not correct for it.
The rise at the bright end (15–16: median 0.26, wide p84) is probably JWST partial
saturation or Roman nonlinearity; not investigated.

The Roman F158 − F213 colour correlates with the JWST F212N − F480M colour at r = 0.92
(isolated, F213 16–19, n = 157,622), so the two colour axes are interchangeable for
reddening-vector work as expected.

## Reproduce

```
sbatch --account=astronomy-dept --qos=astronomy-dept-b \
  --job-name=gc10678-roman1054-jwstroman-match --output=<log> \
  scripts/analysis/submit_jwst_roman_match.sbatch <OUT_DIR>
```

Submit from the repo root.  The frame check hangs on a login node (> 5 min) and takes
~40 s on a compute node; do not run the build on the login node.
