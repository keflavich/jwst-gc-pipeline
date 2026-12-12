# Photometry pipeline

(most of this is written by AI but Adam is editing in some comments to explain what... frankly is nonsensical)
<!--
  DOC SYNC — last reviewed 2026-07-07 (expanded: per-iteration step-by-step,
  explicit saturated-star finding + daofind parameters, simplified all-defaults
  table, and a full per-parameter table showing NIRCam / MIRI / extended-emission
  deployment).  Prior review 2026-06-28 (m8 forced cross-band fill; per-frame
  fan-out equivalence).  This is the IMPLEMENTATION-facing doc (flags, tokens,
  file names, behaviours).  Its science-narrative companion is PIPELINE_METHODS.md
  (publication-style, no code). KEEP THE TWO IN SYNC: when the algorithm changes,
  update BOTH and bump the stamp in BOTH. PIPELINE_METHODS.md = "what & why"; this
  file = "how & where".  All numbers below are the actual deployed defaults; each
  is cited to cataloging.py / crowdsource_catalogs_long.py / saturated_star_finding.py.
-->

## How to run

Single filter (cutout):

```
python -m jwst_gc_pipeline.photometry.crowdsource_catalogs_long \
    --filternames=F480M --modules=nrcb \
    --proposal_id=3958 --field=007 --target=sickle \
    --each-suffix=destreak_o007_crf --each-exposure --daophot --skip-crowdsource \
    --group --max-group-size=10 --manual-group-min-sep-fwhm=3.0 \
    --cutout-region=/path/to/region.reg --cutout-label=my_cutout
```

Multi-filter (adds the cross-band m7 + m8 steps); one module name serves a SW and a
LW filter (e.g. `nrcb` → `nrcblong` for F480M and `nrcb1..4` for F210M), but usually you should use `modules=merge` because reducing individual frames independently makes no sense:

```
    --filternames=F480M,F210M --modules=nrcb ...
```

`--cutout-region` accepts a DS9 `.reg` file or an `'ra,dec,size_arcsec'` string; it is intended for faster runs for development testing.
`--cutout-label` names the output tree under `<basepath>/cutouts/<label>/`.
Full-frame is the same command without `--cutout-region`/`--cutout-label` ('frame' here means a single H2RG detector module, like NRCA1 or NRCAlong). 

**Monolithic in-process run (simpler, but may wait in queue longer).** Each phase detects on the
*previous* phase's merged residual mosaic, so the phases are sequential.
The simplest way to run is one process that executes every phase in order —
full-frame or cutout, as a single (non-array) job. Full-frame outputs land under
`<basepath>/<FILTER>/pipeline/` and `<basepath>/catalogs/`; cutout runs are
 under `<basepath>/cutouts/<label>/`.

**Distributed per-frame fan-out (recommended at scale).** (edited by Adam to *slightly* de-slopify.  Mop up after the AI?) The same pipeline can
run individual images on separate nodes/processes for a single filter: for each phase, many per-frame worker
jobs run in parallel, then one finalize-barrier job merges/vets/builds the
residual + background (and, for the final phase, the cross-band catalogs).
These are chained together with slurm using `afterok`. 
The AI tool likes the word 'shard' for this, so each subprocess is a 'shard'.
Controlled by `--manual-frame-shard=I/N`,
`--manual-skip-finalize` (worker), `--manual-finalize-only` (barrier),
`--manual-start-phase`, `--manual-stop-after-phase`; all default off such that monolithic is the default.
Fan-out and finalize run the **same** per-frame fit
and per-phase barrier code as the monolith, so they produce the **same** science
output. See [`scripts/reduction/README.md`](scripts/reduction/README.md) for the
submitters and `scripts/reduction/validate_perframe_equivalence.sh`, which diffs
a monolithic vs per-frame run on the same cutout to prove equivalence.

---

## What each iteration actually does

The pipeline is a sequence of phases. Detection uses a progressively cleaner
co-add so sources hidden in one stage surface in the next; **the fit always runs
on the raw or background-subtracted frames.** The phase list is
`['m12', 'm3', 'm4', 'm5', 'm6']`, plus `'m7'` for multi-filter runs
(`run_manual_pipeline`); `m8` runs after the m7 cross-band merge.

Every phase, for every frame, runs the same skeleton
(`do_photometry_step_manual` → `_prepare_frame_for_photometry` →
`_manual_phot_pass`):

1. **Load the frame** (cal/crf), build its WCS, DQ plane, source mask, and
   per-filter FWHM (from `reduction/fwhm_table.ecsv`).
2. **Find and subtract saturated stars** → the satstar model (see below). This
   model is subtracted from the fit frame so the point-source fits see clean
   wings, and (for display) added back into the model mosaic.
3. **Build the detection seed** = `daofind` on this phase's detection co-add image.
   The DAOfind catalog is filtered by local S/N, round/sharp, and is unioned with the previous phase's vetted
   catalog (see "daofind parameters" below).
4. **Fit** every seed with single-pass BASIC `PSFPhotometry` on the fit frame using STPSF PSFs.
5. **Post-fit QC**: model/data-peak overshoot check (→ forced refit),
   non-positive-flux ban, near-saturation/satstar-wing rejection, dedup.
6. **Render** the per-frame model + residual.

Then a per-phase **barrier** merges the per-frame catalogs across frames, tags
`iter_found`, vets extended emission, and builds the residual i2d + the
source-masked smoothed background that seeds the next phase.

### Saturated-star finding (`saturated_star_finding.py`)

Done once per frame, cached as `<frame>_..._satstar_catalog.fits`; recomputed
only when the off-FOV cross-frame reconciliation supplies flux overrides/drops,
or `overwrite=True` (`_prepare_frame_for_photometry`). Steps:

1. **Identify saturated pixels** from the DQ plane: the `SATURATED` bit
   (`find_saturated_stars`) with `JUMP_DET` cosmic-ray handling (saturated
   clusters ≥3 px are protected). Connected components → one candidate saturated
   star per blob. Seeding uses the full saturated mask; restricting it to
   `DO_NOT_USE` cores is opt-in via `SATSTAR_SEED_REQUIRE_DO_NOT_USE`
   (default OFF; see `SATURATED_PIXEL_HANDLING.md` §2b). The seed set is further
   shaped by the per-filter severity gate plus peak-, sub-floor- and
   partner-band seeding.
2. **Fit each blob** with a gridded WebbPSF/STPSF model (`npsf=16`,
   `oversample=2`; `get_psf`). In-FOV field of view: **fovp 512** for SW
   (NRC?1-4) and MIRI, **fovp 1024** for LW (NRC?LONG) (`get_saturated_stars`).
   Grids live in `<basepath>/psfs`, named
   `{inst}_{detector}_{filter}_fovp{N}_samp{S}_npsf{N}.fits` (the `psf_fn`
   template in `get_psf`). The LW detector token is `nrcb5`/`nrca5` (WebbPSF
   naming); the per-frame cache lookup maps `nrcXlong → nrcX5`.
3. **Keep-gate** each fit (`accept_satstar_fit`): NIRCam requires
   `qfit ≤ 5`, `snr ≥ 3`, `sidelobe ≥ -10 σ`, and `ssr_ratio ≤ 1` — but the ssr
   gate is applied **only to low-confidence fits** (`snr ≤ 10`); high-S/N,
   good-qfit satstars bypass it, so real bright stars are kept. MIRI uses
   looser bounds (`qfit ≤ 15`, `snr ≥ 2`, `sidelobe ≥ -40`, `ssr ≤ 2`).
4. **MIRI-only seed gates** reject false blobs in extended emission:
   `seed_prominence_min=8.0`, `seed_core_min=1000.0`, `seed_conc_min=1.3`
   (`get_saturated_stars` keyword defaults; F770W/Sickle-calibrated,
   env-overridable), plus a spike-merge that
   folds diffraction-spike satellites into their core.
5. **Off-FOV bright stars** (spikes bleeding in from outside the frame) use a
   **large** forced grid — fovp **2048** (SW) / **1024** (LW/MIRI)
   (`get_saturated_stars`) — a
   position prior, an integer grid search (`radius=5 px`), a `model ≤ data` clamp
   at the 10th percentile (`oversub_clamp_percentile=10.0`), and a cross-frame
   flux reconciliation that pins runaway far-detector fits to the nearest-detector
   flux.
6. **ZEROFRAME / frame-0 recovery (both OFF by default):**
   - `--deblend-satstars`: in crowded fields (gc2211) touching saturated cores
     label as one blob; the sibling `_ramp.fits` ZEROFRAME splits the merged
     component into one seed per star. Falls back to the ramp first read
     `SCI[0,0]` as a pseudo-zeroframe when no `ZEROFRAME` extension exists, and
     no-ops entirely where no `_ramp.fits` exists.
   - `--satstar-zeroframe-recover`: replaces the charge-migration-inflated
     saturated *rim* with `R × group0` (de-inflated truth) so the subtracted
     residual leaves no positive ring; `--satstar-zeroframe-dilate=3` px buffers
     the DQ mask for charge migration.

During the point-source fit, daophot detections that land on a satstar are
rejected: `--satstar-artifact-ratio=1.0` drops fits dimmer than the local satstar
model (gated where `satstar_model > 3 σ`, `--satstar-artifact-sigK`), and
detections within `~1.5 × FWHM` of a hard-saturated pixel are dropped.

### daofind parameters

Detection is `photutils.DAOStarFinder` (`_build_manual_seed` /
`_daofind_emission_floor`). The `threshold`
passed to DAOStarFinder is the **global minimum** of the local-noise map — i.e.
deliberately permissive "detect everything" — and the **real** selection is the
subsequent per-source **local-S/N filter** plus the round/sharp bounds:

| pass | round lo/hi | sharp lo/hi | local-S/N cut | S/N filter | seeded from |
|------|-------------|-------------|---------------|------------|-------------|
| m1 (iter1) | −1.0 / +1.0 | 0.30 / 1.40 | 5.0 | **off** (unseeded discovery) | nothing |
| m2 (iter2) | −1.0 / +1.0 | 0.50 / 1.00 | 3.0 | on | m1 catalog + m1 residual |
| m3..m7 (per-frame) | −1.0 / +1.0 | 0.50 / 1.00 | 3.0 | on | prev vetted catalog |

(m1 hard-codes its bounds; m2+ read `manual_resid_roundlo/-roundhi/-sharplo/-sharphi`
from `MANUAL_DEFAULTS`, threaded into `_build_manual_seed`.)

**The SHARPNESS window tightens after m1**; the roundness window stays ±1.0 at
every phase. `manual_resid_roundlo/hi` were loosened from ∓0.3 to ∓1.0 on
2026-07-07 because a ±0.3 roundness cut rejected blended companions, and every
submitter takes that default — so every production run used ±1.0. The sharpness
tightening is the intended effect: the first unseeded pass casts a wide net, and
the residual-seeded passes prefer star-like sharpness because they reseed where
extended emission dominates the false positives.

For the merged-i2d-seeded phases (m3+), a second `daofind` runs on the **detection
co-add** itself (`_build_i2d_augmented_seed`) with its own bounds —
`--manual-seed-round-max=0.5`, `--manual-seed-sharp-lo/hi=0.4/1.2` (opt-in:
`--manual-seed-round-loose-max=0.8` also admits detections with roundness up to
±0.8 whose annulus prominence on the detection image is ≥
`--manual-seed-round-loose-prom-min=5`; emission knots and diffraction-spike
knots pass that test too, so it is off by default, and `-1` (AUTO) gives 0.8
on star-dominated NIRCam fields and 0 on extended-emission targets and MIRI)
— and that
result is unioned with the previous phase's vetted merged catalog and deduped at
`0.5 × FWHM`. FWHM is per-filter from `reduction/fwhm_table.ecsv` (F210M 2.30,
F212N 2.34, F480M 2.57 px).

The **bright roundness window** (opt-in, m7 seed only:
`--manual-seed-round-bright-max=1.5`) goes beyond the loose window for detections
that no catalog row subtracted.  A detection with roundness up to ±1.5 becomes a
seed when it passes five tests on the detection image (the m6 residual minus its
smoothed background): annulus prominence ≥ `--manual-seed-round-bright-prom-min`
(50); unsubtracted fraction ≥ `--manual-seed-round-bright-frac-min` (0.9) with no
hole of the data within reach; width across the short axis ≥
`--manual-seed-round-bright-width-min` (0.60) times the PSF standard deviation
(FWHM / 2.355); and ERR S/N ≥ `--manual-seed-round-bright-snr-min` (100).  The
unsubtracted fraction is the 3×3 peak of the detection image over the 3×3 peak of
the data co-add after the same background subtraction: the part of the source's
peak that the previous catalog left in the residual.  The S/N and prominence
tests alone also pass the residual lobes of subtracted stars and the lumps around
saturated cores; those have a fraction well below 0.9.  The rim of a saturated
core is unsubtracted too, so a detection within 4 pixels of a hole of 20 or more
masked pixels (8-connected, which includes the edge of the data) is dropped as
well; a single masked pixel beside a star does not count.  Thin streaks and
single-pixel spikes pass the other tests; the width tells them from stars.  It is
the square root of the smaller eigenvalue of the covariance of the pixel
positions (weighted by the pixel values) of the pixels at a quarter of the peak
or above that connect to the peak in a 15 × 15 window, 0 when those are two
pixels or fewer.  A Gaussian star of the PSF width measures 0.65–0.9 of its
standard deviation (400 sub-pixel positions at peak S/N 30 and 100, per band); a
single pixel or a line one pixel wide measures 0, and a compact source narrower
than the PSF measures less than a star.  Among the Brick candidates that reach
the width test (five tiles, every ERR S/N), 6 of 37 (F480M) and 11 of 160
(F212N) measure 0–0.57 and 0–0.58 of the PSF standard deviation and the others
0.70–1.25 and 0.63–1.87.  In the cutouts most of those 17 are single pixels, or
lines and bars one or two pixels wide; the few compact blobs among them look
like the candidates just above the cut, so the cut cannot separate a compact
source from a faint star.  The ERR S/N floor acts as a flux floor and the ERR
differs between the bands: of the Brick candidates that pass the other tests,
27 of 31 (F480M) and 3 of 149 (F212N) pass 100, and 31 and 132 pass 30, so the
option takes a value per band: `--manual-seed-round-bright-snr-min F212N=30,F480M=100`
(a plain number applies to every band, and a band that no pair names keeps 100).  A
run without an ERR plane, or without the data co-add at the same grid, gets no such
seed.  The fraction floor takes a value per band in the same way
(`--manual-seed-round-bright-frac-min F212N=0.7,F480M=0.9`; a plain number applies to
every band, and a band that no pair names keeps 0.9).  At 0.7 the window also admits
the fainter member of a pair 2–3 px apart whose brighter member the previous catalog
fitted alone: on the o105 F212N tile that added 20 merged seeds and 14 vetted rows,
and 0 F480M seeds.  Two of those 14 rows sit 2.4–2.5 px from replaced-saturated
hosts, where a misfit of the satstar core leaves the same residual peak as a
companion.  `--manual-seed-round-bright-satstar-excl-px N` (opt-in, default 0 = off;
recipe 3) drops a bright-window seed within N pixels of the detection co-add of a
`replaced_saturated` row of the band's own m6 vetted catalog; the tight and loose
windows are not affected.  With it on, a run whose reference catalog is missing or
has no `replaced_saturated` column gets no bright-window seed.  The seed catalog
gains a `seed_round_bright` column and the keywords `RBSNRMIN` and `RBFRACMN` (the
floors that the table's band used) when the window is on, plus `RBSATEXC` when the
exclusion is on; with the window off the catalog is unchanged.  Measurements:
`docs/evidence/bright_seed_roundness/README.md`.

The **cross-band forced seed** (opt-in, m7 own-band seed only:
`--manual-m7-seed-crossband-forced-det-min F212N=100`) adds, after the i2d
detections, the rows of the other bands' m6 vetted catalogs that the band's seed
misses but its detection image shows.  A row becomes a seed when no seed row lies
within one FWHM of it, the 3×3 peak of the detection image (the m6 residual minus
its smoothed background) there is at least the floor (MJy/sr), it lies at least
4 pixels from a hole of 20 or more masked pixels (the bright window's rule), and it
lies outside the predicted footprint-mask disc of every saturated row
(`replaced_saturated` or `is_saturated`) of the band's own m6 vetted catalog.  The
m7 seed is built before the run's satstar catalog is consolidated, so the disc is
predicted from the row's flux: radius = 1.583 × flux^0.186 mosaic pixels of
0.0315″ + 2 pixels, and at least 8 pixels from a flux of 3×10⁴ and 25 pixels from
10⁶.  The power law is a log-log fit of KFAC 4 × √(sat_area/π) against `flux_fit`
over the 33361 rows of the F212N consolidated satstar catalogs of five GC Treasury (10678) tiles
(scatter 0.057 dex), so only F212N can take a positive value; another band with one
stops the run.  Rows of several other bands within one FWHM of each other give one
seed.  The seed flux is the peak times 2π (FWHM/2.355)², and the rows carry
`seed_origin` = `xband`; `annotate_independent_detection` does not count them as
detections of the band.  The other bands' m6 catalogs are the source because no
other band's m7 catalog exists when the band's m7 seed is built.  The seed catalog
gains an `XBDETMIN` keyword with the option on.  Measurements:
`docs/evidence/crossband_forced_seed/README.md`.

### The fit (identical every phase)

Single-pass **BASIC** `photutils.PSFPhotometry` (`_manual_phot_pass`):
`fitter=LevMarLSQFitter()`, `fit_shape=(5, 5)`, `aperture_radius = 2.0 × FWHM`,
a `LocalBackground` annulus (`inner = max(6, round(aperture + 0.5·FWHM))`, width `= max(4, round(FWHM))` — both
floors bind for every NIRCam filter in `fwhm_table.ecsv`, so the width is in
practice 4 px), and
— only with `--group` — a `SourceGrouper(min_separation = manual_group_min_sep_fwhm × FWHM)`
for joint fitting of blends. Each phase runs one fit pass; reseeding happens
between phases.

The PSF model is STPSF by default.  The opt-in hybrid PSF (empirical core,
STPSF wings; `jwst_gc_pipeline.photometry.epsf_hybrid`) is enabled with
`git clone https://github.com/JWST-GC/epsfs && export PSF_EPSF_CORE_DIR=<checkout>`;
its catalogs carry the `_hybpsf` filename token and `PSFMODEL`/`EPSFCORE`/`EPSFSHA`.
A per-frame catalog records only the core applied to its own detector: a detector with no
core file in `PSF_EPSF_CORE_DIR` is fitted with plain STPSF and reads `PSFMODEL=STPSF` with
no `EPSFCORE`, even when the same process applied cores to other detectors.
The satstar fits use the same hybrid for NIRCam: `saturated_star_finding.get_psf`
applies the core to the frame's grid (the large grid that `get_saturated_stars`
loads for forced and MIRI sources stays STPSF), so a small saturated core
(N_sat of about 40-100) is fit with the PSF the unsaturated stars see.  Every
satstar catalog now carries `PSFMODEL` (`STPSF` by default); a hybrid run adds
`EPSFSHA` (the sha256 of the core file), `EPSFCORE`, `EPSFR0`/`EPSFR1` and
`EPSFDIR`, restricted to the frame's own detector.  The cache check
(`load_or_make_satstar_catalog`) compares `EPSFSHA` with the core the run would
use before the other checks, so **switching `PSF_EPSF_CORE_DIR` on, or editing a
core file in place, refits the cached satstar catalogs of that filter once**
(catalogs written before this carry no `EPSFSHA` and read as STPSF).  Filters
and programs with no core keep their caches.  The cross-phase content key
(`satstar_cache.satstar_content_key`) adds `psf_core=<sha>` only when a core
applies, so every STPSF key is unchanged.  This is a consistency change; no
photometric improvement has been measured for it (the o081 A/B is open, #1208).

Post-fit, in order: **overshoot QC** (rendered model peak vs local data peak; if
`model_peak > 1.2 × data_peak` the free-position fit walked off the star →
`--manual-overshoot-action=refit` re-solves flux-only at the pinned seed position
via the closed-form `f = Σ(d·p·w)/Σ(p²·w)`, clamped ≥0); **non-positive-flux ban**
(`flux_fit ≤ 0` dropped in `_manual_phot_pass`; the PSF is strictly positive, so a
real source has positive flux); **dedup**; **near-saturation / satstar-wing
rejection**.

### Phase-by-phase detection & fit surfaces

| phase | detection co-add | frames fit | background |
|-------|------------------|------------|------------|
| m12 (iter1+2) | m1: raw frame · m2: raw − m1 model | raw (satstar-subtracted) | — |
| m3 | raw merged data i2d | raw | — |
| m4 | m3 source-subtracted residual i2d | raw | **builds 1st bg** (after merge) |
| m5 | m4 residual i2d − m4 bg | bg-subtracted | recompute |
| m6 | m5 residual i2d − m5 bg | bg-subtracted | recompute |
| m7 | cross-filter seed (multi-filter only; opt-in: ∪ own m6 vetted + m6 residual − m6 bg) | bg-subtracted (m6 bg) | — |
| m8 | m7 merged positions (no detection) | bg-subtracted | — |

- **m12** is per-frame only (no merged mosaic yet): iter1 discovers unseeded on
  the raw frame; iter2 reseeds on that frame's own residual plus the m1 catalog.
  Both fit the raw, satstar-subtracted frame. The satstar model is built here.
- **m3** is the first merged-seeded pass: detect on the raw data i2d coadd, fit
  raw frames.
- **m4** detects on m3's residual mosaic, fits raw frames, and after its merge
  builds the **first** source-masked smoothed background.
- **m5, m6** detect on the previous residual mosaic **minus** the current
  background, and fit **background-subtracted** frames, recomputing the
  background each time. m6 is the final per-filter pass.
- **m7** (multi-filter only): the seed is the cross-band merge of every filter's
  m6 vetted catalog, deduped so a star seen in N bands seeds once.
  `--manual-m7-seed-own-band` (AUTO by default: on for star-dominated NIRCam
  fields, off on an extended-emission target and for MIRI filters;
  `--manual-m7-seed-own-band` / `--no-manual-m7-seed-own-band` force it) adds this filter's own m6 vetted catalog, except sources within `--manual-m7-seed-own-band-companion-fwhm`
  (2.5) PSF FWHM of a seed source more than 10× brighter
  (`--manual-m7-seed-own-band-companion-max-ratio`, 0.1; the opt-in
  `--manual-m7-seed-own-band-companion-keep-snr`, default 0 = off, keeps such a
  source when its own-band flux / flux_err reaches that value and every source that
  dominates it is unsaturated and at least `--manual-m7-seed-own-band-companion-keep-fwhm`
  (1.5) FWHM away; the value is one number for every band or `BAND=VALUE` pairs such
  as `F212N=50,F480M=0`, and a band that no pair names stays off), and, when
  `--manual-m7-seed-dedup-fwhm` is set (default 0 = off; 0.5 is the intended value),
  except sources within that many FWHM of a cross-band position or of
  a brighter own-band source (one star, two seeds; the cross-band to own-band flux
  match radius widens to that distance when it exceeds 30 mas; a cross-band position
  takes the flux of its nearest own-band source even when another cross-band
  position is nearer to that source, so a faint neighbour can inherit a bright one's
  flux), plus daofind
  detections on the m6 residual mosaic minus the m6 background. Fit on m6 background-subtracted
  frames.
- **m8** is a **forced cross-band fill** run after the m7 merge.
  For every m7 merged source that is a *non-saturated non-detection*
  in some band, it force-fits flux at the merged position in that band (position
  pinned, flux-only), recovering phantom non-detections or producing a per-source
  noise limit. On by default (`--no-forced-fill-m8` disables); full-frame only;
  writes a sibling `..._resbgsub_m8` catalog and leaves m7 as it is. The result is then
  de-duplicated to `..._resbgsub_m8_dedup.fits` (`--no-m8-dedup` to skip).
  The dedup table records which pre-dedup row supplied each band
  (`dedup_src_<band>`, `dedup_band_swapped_<band>`, `dedup_primary`,
  `dedup_pos_spread_mas`; indices refer to the sibling `..._m8` file of the same
  run, named in the `DEDUPSRC` header key). The header also carries `DEDUPN0`
  (row count of that m8 file, so a reader can tell whether a later rewrite of
  the m8 moved the indices), `DEDUPRAT` (`--m8-dedup-winner-emag-ratio`, when
  set) and `DEDUPRES` (the bands and mas of `--m8-dedup-band-resolve-mas` that
  were applied, when the guard is active). `n_filt_independent` is recomputed
  from `independently_detected_<band>` on the rows that took a band from
  another row. Both options are checked when the command line is read (a
  malformed or non-positive value stops the run at start); a band named in
  `--m8-dedup-band-resolve-mas` that the table does not have, or that has no
  `skycoord_<band>` column, is dropped with a warning, and the guard is
  reported OFF when none is left. `m8_merge_partials.py` takes the same two
  options as `--dedup-winner-emag-ratio` and `--dedup-band-resolve-mas`; pass
  the values the cataloging run used.

### Merge + vet (per-phase barrier)

After each phase the per-frame catalogs are merged, `iter_found` is tagged, and
the merged catalog is vetted by `_filter_extended_emission`. NIRCam keeps a
source if it is **star-like**

```
star_like = (qfit ≤ 0.2) OR (flags in keep_flags)
            OR (peakSB > 20 × local_bkg AND prominence ≥ 4)
            OR (prominence ≥ 7 AND qfit ≤ sqrt(0.2² + (5/snr)²))
            OR bright_isolated
bright_isolated = (snr ≥ 20) AND (qfit < 0.4) AND (group_size ≤ 1)
```

(`prominence` is the data-i2d rise above the local annulus in annulus-MAD units;
where it is not measured, with no data i2d or within 10 px of the i2d edge, the
peak-SB test applies alone.)  The `5/snr` term (`--manual-ext-qfit-snr-k`) is
the pixel-noise part of qfit: a perfect PSF fit has qfit = Σ|resid|/flux ≈
3.4/snr (median for Brick F182M dark-sky stars), so `sqrt(0.2² + (5/snr)²)` is
the qfit a point source reaches with noise.  In full-field m6 replays the
prominent sources above it (fits to a bright star's wing or ring, blends,
emission knots) match a reference catalog at 0.20 (Brick), 0.42 (Sgr B2) and
0.18 (W51) of the chance-corrected rate of kept stars of the same flux
(`docs/evidence/faint_qfit_snr/README.md`).

**and** it clears the local-S/N floor (`local_snr_min = 5`) — **or** it is
qfit-confident (`qfit ≤ manual_ext_qfit_max`, 0.2), which is kept regardless of S/N
because a group-fit star can carry a formal S/N near zero from an inflated
`flux_err` while its flux and qfit are excellent. Unmeasurable (non-finite) S/N is
also kept. The rule is `(star_like AND snr_ok) OR qfit_confident`
(`_emission_keep_nircam`). From m3 on, the NIRCam vetting also keeps a source
within 0.5 FWHM of a row of the previous phase's vetted catalog (m3 ← m2, …,
m7 ← m6) while its qfit < `manual_ext_hysteresis_qfit_max` (0.6) and S/N ≥
`manual_ext_hysteresis_snr_min` (10), so a star the previous phase subtracted
stays through a small qfit or S/N change between phases (the vetting flicker,
`docs/evidence/vetting_hysteresis/README.md`); 0 turns it off. A source within
`manual_ext_hysteresis_satstar_guard_fwhm` (4.5) FWHM of a saturated star (its
`is_saturated` row, or any satstar row of the merged catalog before the in-field
duplicate collapse) gets no such keep (0 = no guard). Anything flagged `model_overshoot` is then dropped, and
a fit whose model peak still exceeds `manual_overshoot_drop_ratio` (5.0) × the
local data peak after the refit is dropped outright. MIRI instead vets purely on data-i2d **prominence**
`(core_peak − annulus_median)/annulus_MAD ≥ min_prominence`. The pipeline then
builds the residual i2d and the source-masked smoothed background for the next
phase.

---

## Table A — simplified, all defaults (NIRCam, non-extended field)

The complete pipeline with every value at its shipped default. This is what runs
for a plain single-filter NIRCam field with no tuning flags.

| step | parameter | default |
|------|-----------|---------|
| **satstar** | in-FOV PSF fovp (SW / LW) | 512 / 1024 |
| | off-FOV forced PSF fovp (SW / LW) | 2048 / 1024 |
| | PSF grid `npsf` / `oversample` | 16 / 2 |
| | keep-gate `qfit / snr / sidelobe / ssr` | ≤5 / ≥3 / ≥−10σ / ≤1 (ssr only if snr≤10) |
| | mask dilation buffer | 2 px |
| | wing-rejection ratio / sigK | 1.0 / 3.0 |
| | off-FOV model≤data clamp percentile | 10 |
| | ZEROFRAME deblend / rim-recover | off / off |
| **daofind m1** | round / sharp / local-S/N | ±1.0 / 0.30–1.40 / 5.0, no S/N filter |
| **daofind m2+** | round / sharp / local-S/N | ±1.0 / 0.50–1.00 / 3.0 |
| **i2d seed** | round-max / sharp lo-hi / dedup | 0.5 / 0.4–1.2 / 0.5·FWHM |
| | struct-noise prune (x, y) | 0.0, 0.0 (off) |
| | coarse-bg box | 0 (off) |
| **fit** | engine | BASIC PSFPhotometry, single pass |
| | fitter / fit_shape / aperture | LevMar / (5,5) / 2·FWHM |
| | grouping | off (`--group` to enable) |
| | group min-sep | 2.0·FWHM |
| | max group size | unlimited |
| **post-fit** | overshoot ratio / action | 1.2 / refit |
| | negative-flux | banned |
| **vetting** | qfit_max | 0.2 |
| | peak-over-bkg | 20 (and prominence ≥ 4.0 where measured) |
| | star-prominence keep | 7.0, with qfit ≤ sqrt(0.2² + (5/S/N)²) (neighbour-robust prominence branch off) |
| | local-S/N min | 5.0 (on flux / flux_err_prop, the merged-flux S/N) |
| | bright-isolated keep (snr / qfit) | ≥20 / <0.4 |
| | prominence gate | 0 (off; MIRI only) |
| **cross-band** | seed dedup / min-filters / snr / qfit | 30 mas / 2 / 5.0 / 0.2 |
| **m8** | forced fill / dedup | on / on |

---

## Table B — the parameters that shape the shipped catalogs

`crowdsource_catalogs_long.py` defines ~116 options; this table covers the ones
that change what is in the released catalogs.
`python -m jwst_gc_pipeline.photometry.crowdsource_catalogs_long --help`
is the complete list, and `manual_defaults.MANUAL_DEFAULTS` is the authoritative
source for every default recorded here.

⚠ **MIRI drops the m7 fit phase** (`run_manual_pipeline` removes `'m7'` from
`phases` when `miri_tuning` is on), so the m7-only cross-band **seed** knobs below
take effect only on runs that keep m7. The cross-band **merge** and the m8 fill
still run after m6.

"What's actually used" differs by regime. **NIRCam-std** = plain NIRCam field.
**Extended** = a NIRCam field auto-detected as extended emission (`w51`, `sickle`,
`wd2`, `ngc6334`; `--extended-emission` forces it on/off). **MIRI** = the
`miri_tuning` per-phase schedule. Blank = same as NIRCam-std.

| flag | dest / default | NIRCam-std | Extended | MIRI |
|------|----------------|-----------|----------|------|
| *(path)* `--manual-iterations` / `--legacy-iterations` | `True` | this pipeline | | |
| `--daophot`, `--skip-crowdsource`, `--each-exposure` | off | required for this path | | |
| `--manual-overshoot-ratio` | 1.2 | 1.2 | 1.2 | 1.2 |
| `--manual-overshoot-action` | `refit` | refit | refit | refit |
| `--manual-iter2-local-snr` | 3.0 | 3.0 (m2+) | 3.0 | 3.0 |
| `--manual-seed-round-max` | 0.5 | 0.5 | 0.5 | 0.5 |
| `--manual-seed-round-loose-max` | 0.0 (off; -1 = AUTO, opt-in) | 0 | 0 | 0 |
| `--manual-seed-round-loose-prom-min` | 5.0 | 5.0 | 5.0 | 5.0 |
| `--manual-seed-round-bright-max` | 0.0 (off, m7 seed only; no AUTO) | 0 | 0 | 0 |
| `--manual-seed-round-bright-snr-min` (one number for every band or `BAND=VALUE` pairs such as `F212N=30,F480M=100`; a band that no pair names keeps 100) | 100 | 100 | 100 | 100 |
| `--manual-seed-round-bright-prom-min` | 50 | 50 | 50 | 50 |
| `--manual-seed-round-bright-frac-min` (one number for every band or `BAND=VALUE` pairs such as `F212N=0.7,F480M=0.9`; a band that no pair names keeps 0.9) | 0.9 | 0.9 | 0.9 | 0.9 |
| `--manual-seed-round-bright-width-min` | 0.60 | 0.60 | 0.60 | 0.60 |
| `--manual-seed-round-bright-satstar-excl-px` (0 = off; recipe 3) | 0 | 0 | 0 | 0 |
| `--manual-m7-seed-crossband-forced-det-min` (one number for every band or `BAND=VALUE` pairs such as `F212N=100`; a band that no pair names stays off; F212N only) | 0 | 0 | 0 | 0 |
| `--manual-seed-sharp-lo` / `-hi` | 0.4 / 1.2 | 0.4 / 1.2 | | |
| `--manual-struct-noise-x` (`struct_x`) | 0.0 | 0.0 (off) | **1.0** (auto) | **5.0** m12–m4, **3.0** m5–m6 |
| `--manual-struct-noise-y` (`struct_y`) | 0.0 | 0.0 (off) | **2.0** (auto) | **8.0** all phases |
| `--manual-coarse-bg-box` (`coarse_bg_box`) | 0 | 0 (off) | 0 | **51** m12–m4, 0 m5–m6 |
| `--manual-ext-qfit-max` | 0.2 | 0.2 | 0.2 | **0.4** |
| `--manual-ext-peak-over-bkg` | 20.0 | 20 | 20 | 20 |
| `--manual-ext-star-prom-min` | 7.0 | 7.0 | 7.0 | 7.0 |
| `--manual-ext-qfit-snr-k` | 5.0 | 5.0 | 5.0 | (unused: MIRI vets on prominence) |
| `--manual-ext-star-prom-peak-min` | 4.0 | 4.0 | 4.0 | 4.0 |
| `--manual-ext-star-prom-robust-min` | 0.0 (off; −1 = AUTO) | 0 | 0 | 0 |
| `--manual-ext-star-prom-robust-conc` | 0.6 | (robust branch off) | (robust branch off) | (robust branch off) |
| `--manual-ext-local-snr-min` | 5.0 | 5.0 | 5.0 | **8.0** m12–m4, **3.0** m5–m6 |
| `--manual-ext-snr-floor-per-frame` (opt-out: sets `manual_ext_snr_floor_propagated=False`) | not set (floor on flux_err_prop) | not set | not set | not set |
| `--manual-ext-prop-floor-prom-min` | 0 (guard off) | same | same | same |
| `--manual-ext-prop-floor-drop-flags` | off | same | same | same |
| `--manual-ext-prop-floor-qfit-snr-min` | 0 (guard off) | same | same | same |
| `--manual-ext-snr-high-keep` | 20.0 | 20 | 20 | 20 |
| `--manual-ext-qfit-high-keep-max` | 0.4 | 0.4 | 0.4 | 0.4 |
| `--manual-ext-group-qfit` (#1245; `--manual-ext-group-qfit-min-ratio` 0.1) | off | off | off | (unused) |
| `--manual-ext-hysteresis-qfit-max` (0 = off) | 0.6 | 0.6 (m3–m7) | 0.6 (m3–m7) | (off: MIRI vets on prominence) |
| `--manual-ext-hysteresis-snr-min` | 10.0 | 10 | 10 | |
| `--manual-ext-hysteresis-satstar-guard-fwhm` (0 = no guard) | 4.5 | 4.5 | 4.5 | |
| `--manual-ext-qfit-recover-max` | 0.2 | 0.2 (= qfit_max ⇒ **no-op**) | set 0.5 to enable | |
| `--manual-overshoot-drop-ratio` | 5.0 | 5.0 | 5.0 | 5.0 | final overshoot DROP (model peak > this × local data peak after the refit) |
| `--manual-resid-roundlo` / `-roundhi` | −1.0 / 1.0 | −1.0 / 1.0 | −1.0 / 1.0 | −1.0 / 1.0 | daofind roundness window, m2+ |
| `--manual-resid-sharplo` / `-sharphi` | 0.50 / 1.00 | 0.50 / 1.00 | 0.50 / 1.00 | 0.50 / 1.00 | daofind sharpness window, m2+ |
| `--manual-ext-prom-min` | −1.0 = **AUTO** | 0 (measured emission-free) | **3.0** on extended-emission NIRCam | 0 | prominence rejection in vetting; AUTO engages 3.0 on w51/sickle/wd2/ngc6334 |
| `--manual-ext-prom-exempt-qfit` | 0.2 | (floor off) | 0.2 | (floor off) | exemption from the extended-emission prominence floor: qfit ≤ this **and** merged S/N ≥ `-snr` **and** a local data_i2d peak at the fitted position (brightest pixel of the 7×7 box within 1 px) pass at prominence ≥ `-prom-min`; 0 disables |
| `--manual-ext-prom-exempt-snr` | 40.0 | (floor off) | 40 | (floor off) | merged S/N (flux/flux_err_prop) the exemption requires |
| `--manual-ext-prom-exempt-prom-min` | 2.0 | (floor off) | 2.0 | (floor off) | prominence floor for exempt sources |
| `--manual-detect-threshold-scale` | 1.0 | 1.0 | 1.0 | 1.0 | scales the permissive daofind threshold |
| `--local-snr-threshold` | 5.0 | 5.0 | 5.0 | 5.0 | m1 per-source local S/N |
| `--manual-keep-intermediate-model-i2d` | off | off | off | off | write a model i2d for every phase; off writes the last phase only |
| `--manual-model-i2d-all-modules` | off | off | off | off | write the last phase's model i2d for nrca/nrcb too; off writes the merged module's only (every module's when the run has no merged module) |
| `--manual-xexp-audit` / `--no-manual-xexp-audit` | on | on | on | on | cross-exposure audit at the m12 merge: adds `ncover`, `nfound`, `single_exposure` (see Key behaviours); full-frame only |
| `--manual-xexp-single-snr` | 50.0 | 50 | 50 | 50 | S/N of the merged flux a row needs to count as bright for `single_exposure` (saturated rows always do) |
| `--manual-xexp-single-top-pct` | 5.0 | 5 | 5 | 5 | and its merged flux must be in the brightest this-many percent of the rows two or more frames cover (100 = no rank cut) |
| prominence gate (`miri_prominence_snr`) | 5.0 in `MANUAL_DEFAULTS`/`mopt`; no CLI flag (the `do_photometry_step_manual` signature default of 0.0 applies only to direct callers) | 0 (off — NIRCam leaves it 0) | 0 (off) | **8→3 progressive** (m12:8, m4:5.5, m6:3), scheduled by `miri_tuning` |
| `--nircam-prom-m1` / `-m2` / `-m3plus` | 0.0 | 0 (off) | 0 (off; opt-in) | n/a |
| `--group` | off | off (pass `--group`) | | |
| `--manual-group-min-sep-fwhm` | 2.0 | 2.0 (use ~3.0 for blends) | | |
| `--max-group-size` | `unlimited` | unlimited (cap for dense) | | |
| `--fit-satstar-outside-fov` | `None`(auto) | on full-frame, off cutout | | |
| `--satstar-artifact-ratio` | 1.0 | 1.0 | 1.0 | 1.0 |
| `--satstar-artifact-sigK` | 3.0 | 3.0 | 3.0 | 3.0 |
| `--satstar-oversub-clamp-percentile` | 10.0 | 10 | 10 | 10 |
| `--deblend-satstars` | off | off (on for gc2211) | | off |
| `SATSTAR_DEBLEND_PSF_MARGIN` (env, with `--deblend-satstars`) | 0 (off) | 0 | | 0 |
| `--satstar-zeroframe-recover` | off | off | | off |
| `--satstar-zeroframe-dilate` | 3 | 3 | | |
| `--manual-crossband-seed-dedup-mas` | 30.0 | 30 | 30 | 30 |
| `--manual-crossband-seed-min-filters` | 2 | 2 | 2 | 2 |
| `--manual-crossband-seed-snr-min` (on flux / flux_err, the per-frame S/N) | 5.0 | 5.0 | | |
| `--manual-crossband-seed-qfit-max` | 0.2 | 0.2 | | |
| `--manual-crossband-seed-min-frac` (seed health, #981: warn when the smallest per-band fraction of good m6 detections kept in the seed is below this) | 0.3 | 0.3 | | |
| `--manual-crossband-seed-collapse-action` (`warn` or `raise`; `raise` throws `CrossbandSeedCollapsedError` after the seed and its `.health.json` are written) | `warn` | `warn` | | |
| `--manual-m7-seed-own-band` / `--no-manual-m7-seed-own-band` (`manual_m7_seed_own_band`) | `None` (AUTO) | on | off | off (all-MIRI runs drop m7) |
| `--manual-m7-seed-own-band-companion-fwhm` | 2.5 | 2.5 | | |
| `--manual-m7-seed-own-band-companion-max-ratio` (in [0, 1]; 1.0 = cut every fainter source in the radius, 0 = no cut) | 0.1 | 0.1 | | |
| `--manual-m7-seed-own-band-companion-keep-snr` (far-companion exemption: own-band flux / flux_err at or above which a source the companion cut would remove is kept; 0 = off; the S/N scale depends on the band, so the value is one number for every band or `BAND=VALUE` pairs such as `F212N=50,F480M=0`, and a band that no pair names keeps 0) | 0 | 0 | | |
| `--manual-m7-seed-own-band-companion-keep-fwhm` (the exemption needs every dominating source at least this many PSF FWHM away, and unsaturated) | 1.5 | 1.5 | | |
| `--manual-m7-seed-dedup-fwhm` (0 = legacy `--manual-crossband-seed-max-sep-mas` matching alone; 0.5 = intended value, opt-in until the production seeds are rerun) | 0 | 0 | | |
| `--manual-crossband-ecsv-all-modules` | off | off | off | off | write the cross-band table's `.ecsv` twin for nrca/nrcb too; off writes it for the merged module only, or for every module when the run has no merged module (a disjoint field, MIRI). The FITS table is written for every module either way |
| `--no-forced-fill-m8` (`forced_fill_m8`) | `True` | on | on | on |
| `--no-m8-dedup` (`m8_dedup`) | `True` | on | on | on |
| `--m8-dedup-winner-emag-ratio` (`m8_dedup_winner_emag_ratio`, e.g. 0.8) | `None` | off | off | off | the primary row keeps its own band measurement unless the other member's emag is below ratio times the primary's |
| `--m8-dedup-band-resolve-mas` (`m8_dedup_band_resolve_mas`, a number or `f212n=60,...`) | `None` | off | off | off | rows resolved in a band (independent detections further apart than this) are not merged |
| `--no-m8-spike-flag` (`m8_spike_flag`; env `M8_SPIKE_FLAG=0`) | `True` | on | on | on |
| env `M8_CMD_DEFAULT=0` (skips the `oksep_pass` / `cmd_default` columns on m7 (with its `_qualcuts*` subsets), m8 and m8_dedup, and in `m8_merge_partials.py`; only the exact value `0` skips; #1283) | unset | columns written | | |
| `--manual-frame-shard`, `--manual-skip-finalize`, `--manual-finalize-only` | off | monolith | | |
| `--manual-start-phase` / `--manual-stop-after-phase` | `''` | full run | | |
| `--parallel-workers` / `--parallel-chunk-size` | 1 / 100 | every submitter sets workers to the task's CPU allocation | | |
| `--mergedcat-render-procs` / `--forced-fill-procs` (forked processes over the frames of the merged-catalog render / of the m8 fill; output identical to the serial loop, #1230) | 1 / 1 | serial (set per job through the submitters' `EXTRA_ARGS`) | | |
| `--forced-fill-bkg-scatter` (`forced_fill_bkg_scatter`; adds each m8 source's annulus scatter in excess of the crf ERR (1.4826 MAD at 2.5-4.5 FWHM, inner radius floored at 4 px, `median(ERR^2)` subtracted) to the crf ERR in quadrature; writes `forced_bkg_sigma_<filter>` (per pixel) and `forced_bkg_nframes_<filter>`; changes `forced_snr`, `flux_ulim`, `emag_ab` of promoted rows; #1120) | off | crf ERR only | | |
| `--forced-fill-nbrsub` (`forced_fill_nbrsub`; fits each m8 frame with its m7 star-only model removed and the m7 sources within 40 mas of a target added back; needs the m7 per-frame `_model.fits` and catalogue, a frame without both is fitted unsubtracted and dropped from the combine of every target that has a subtracted frame, a target with none keeps its fit and upper limit but is not promoted; writes `forced_nbrsub_<filter>`, `forced_near_m7_sep_<filter>`; #1284) | off | raw frame, neighbours left in | | |
| `--forced-fill-nrand` (`forced_fill_nrand`; N random blank positions per band, 1-2 FWHM from random rows; every target's error is scaled by the half-width of their 16-84 percentile flux/error range, at least 1, one factor per band and catalogue; scales `forced_snr`, `flux_ulim`, the detection cut, `emag_ab` and `mag_*_ulim`; writes `forced_err_scale_<filter>`, `forced_snr_raw_<filter>`; needs `--forced-fill-nbrsub` (warns without it); #1284) | 0 | formal error | | |
| `--each-suffix` | `destreak_o001_crf` | per-reduction | | |
| `--cutout-region` / `--cutout-label` / `--cutout-size-arcsec` | `''`/`''`/5.0 | full-frame | | |
| `--inject-stars` / `--inject-seed` | `''`/0 | off (cutout-only; reference-field truth, `injection.py`) | | |

Notes on the tri-state and env-driven values:
- **`--extended-emission`** is tri-state: default `None` → auto by target
  membership (`w51`, `sickle`, `wd2`, `ngc6334`); `--extended-emission` /
  `--no-extended-emission` force it. Turning it on auto-sets the structure-noise
  prune to `(1.0, 2.0)` unless you override `--manual-struct-noise-x/-y`.
- **MIRI** per-phase values come from the `miri_tuning` schedule
  (the MIRI prominence block in `cataloging.py`); the prominence schedule is env-tunable
  (`MIRI_PROM_SNR_PROGRESSIVE`, `MIRI_PROM_SNR_HI/LO`), defaulting to 8→3 across
  m12→m6.
- **Satstar seed gates** (`seed_prominence_min=8`, `seed_core_min=1000`,
  `seed_conc_min=1.3`) are MIRI-only and env-overridable
  (`MIRI_SATSTAR_SEED_*`).

---

## Key behaviours (rationale)

- **Negative-peak ban.** Any fit with `flux_fit ≤ 0` is a negative-peak model
  (impossible for a positive PSF). Dropped at the fitter and excluded from seeds,
  so an over-subtracted spot stops there.
- **Overshoot QC + forced refit.** A model peak exceeding `1.2 ×` the local data
  peak signals the free-position fit walked off the star (the instability that
  retired `IterativePSFPhotometry`). The refit pins the position at the trusted
  seed and solves flux-only in closed form (~80× faster than a fixed-position LM
  fit), clamped ≥0.
- **Source-masked background.** The smoothed background masks fitted source disks
  before smoothing, so it represents diffuse emission only, keeping source-core
  holes out of the next fit.
- **`iter_found` column.** Every merged catalog records the first iteration
  (2..7) each source appears in, matched across phases by sky position.
- **Cross-exposure audit (m12 merge).** Every m12 frame runs alone, so nothing
  compares what the exposures of one patch of sky contain. After the per-frame
  merge and the astrometry checkpoint, each row of the m2 merged catalog gets
  `ncover` (frames that cover the position: inside the array, at least 6 px from
  the edge, not inside a masked region of more than 2000 px; a saturated or NaN
  core is a hole in a frame that holds the star, so it still counts),
  `nfound` (frames with a daophot row within 0.10″ whose flux is within ×3, or a
  satstar row within 0.30″, read at its `xcentroid`/`ycentroid` because a satstar
  catalog written before #949 has stamp coordinates in `x_fit`/`y_fit` (current ones,
  marked `XYFRAME = 'detector'`, hold the detector pixels there and keep the stamp values in
  `x_fit_cutout`/`y_fit_cutout`); a saturated merged row also
  takes a daophot row out to 0.30″ with a lower flux bound only) and `single_exposure` (bright: saturated, or S/N ≥
  `--manual-xexp-single-snr` (50) and merged flux in the brightest
  `--manual-xexp-single-top-pct` (5) percent of the rows two or more frames cover;
  covered by two or more frames; carried by exactly one). The rank cut is there
  because the catalogs' flux errors do not carry the pixel noise equally in every
  band: in o078 F480M, S/N ≥ 50 passes 70% of the multi-covered rows. Diagnostic only: no row is added, removed or refitted.
  A star in the merged catalog is subtracted from every frame that covers it by
  `build_mergedcat_residuals` (it rebuilds `raw residual + raw model` and renders
  the vetted merged catalog), whether or not that frame fitted it. On o078 F212N
  (nrcb1) the peak S/N left at the position of a bright row that one covering
  exposure lacks has a median of 297 in the raw m2 residual and 13.7 after that
  render, against 12.4 at positions every exposure carries. The columns are for
  vetting and QA; `--no-manual-xexp-audit` skips the pass, and
  `scripts/analysis/xexp_audit.py` reports it across fields without writing any
  production file; it recomputes from the per-frame catalogs now on disk, and its
  `frames newer` column counts frames rewritten after the merged catalog (above
  zero, the counts compare two runs and `none` reads high). Matching is not
  one-to-one: a frame's daophot row is the counterpart of every merged row within
  the radius, so in a close pair `nfound` can exceed the number of distinct
  detections, and a row the frame did not detect can be found through its
  neighbour's row. The columns enter the m2 catalog's provenance hash, so a chain
  that was finalized before this pass existed shows its m3 and later products as
  stale once its m12 finalize is repeated.
- **Cross-band (m7).** Multi-filter runs union the per-filter vetted m6 catalogs,
  dedup co-located positions (`--manual-crossband-seed-dedup-mas=30`), and can
  require independent ≥`--manual-crossband-seed-min-filters` confirmation.
  With `manual_m7_seed_own_band` (AUTO: on for star-dominated NIRCam fields) each band adds back its own m6 vetted
  sources, so the confirmation requirement limits what one band propagates to
  the others and leaves each band's own vetted catalog in its m7 fit.
- **Forced cross-band fill (m8).** Force-fits every band at the merged position of
  cross-band non-detections; full-frame only.

## Outputs

Under `<basepath>/cutouts/<label>/` (or in place for full-frame):

- `catalogs/<filt>_<module>_indivexp_merged[...]_m{N}_dao_basic.fits` — merged
  per-phase catalogs (`m2`,`m3`,`m4`,`_resbgsub_m5`,`_resbgsub_m6`,`_resbgsub_m7`),
  plus `_vetted` and `_allcols` variants (carry `skycoord`, `flux`, `qfit`,
  `iter_found`, …).
- `catalogs/basic_<module>_indivexp_photometry_tables_merged_resbgsub_m7<obs>.fits`
  — the multi-filter **cross-band** table (per-band fluxes/mags, anchored on the
  reference filter). Full-frame only. Its `.ecsv` twin is written for the merged
  module only (for every module when the run has no merged module) unless
  `--manual-crossband-ecsv-all-modules` is passed; a skipped module's `.ecsv`
  from an earlier run is removed (`crossband_ecsv_modules`, `_write_ecsv_twin`).
  The ECSV is written from the annotated FITS after
  `annotate_independent_detection` and `propagate_independent_detection`
  (`write_crossband_ecsv`), so it carries `independently_detected_<filt>` and
  `n_filt_independent` like the FITS (#1228).
- `..._resbgsub_m8<obs>.fits` + `..._resbgsub_m8_dedup.fits` — the **forced-fill**
  sibling of the m7 table; every band's flux is force-fit at the merged position.
  Full-frame only; m7 stays as written.
  The dedup file also carries diffraction-spike flag columns `spike_wedge`,
  `single_band_crowd`, `spike_artifact` (bool) and `n_real_bands` (int), added by
  `photometry/spike_flag.py` (flags only, no rows removed; disable with
  `--no-m8-spike-flag` or `M8_SPIKE_FLAG=0`; `m8_merge_partials.py` adds the
  same columns, `--no-spike-flag` there).  `spike_wedge` is close to random
  placement in the brick broad-band catalog and in arches (see the
  `flag_spike_artifacts` docstring), so use it as a soft flag in those fields.
  m7 (with its `_qualcuts*` subsets), m8 and m8_dedup also carry the boolean
  columns `oksep_pass` (more than one non-wide band with `sep_<band>` below
  0.1") and `cmd_default` (`oksep_pass` AND `n_filt_independent >= 2`), with the
  test named in the `CMDDEF` header card (`photometry/cmd_default.py`; #1283).
  Tables already on disk get them from `scripts/reduction/add_cmd_default_flag.py`.
  With `--no-m8-dedup`, or when the dedup fails, the raw m8 table is left
  without the columns (the flag step runs inside the dedup step); run the
  backfill script on it.
- `<filt>/pipeline/...-<module>_data_i2d.fits` — input data mosaic.
- `..._m{N}_..._mergedcat_residual_i2d.fits` — residual mosaic per phase
  (point-source models subtracted; saturated stars already removed).
- `..._m{N}_..._mergedcat_model_i2d.fits` — model mosaic. Written for the FINAL
  phase only unless `--manual-keep-intermediate-model-i2d` is passed, and only for
  the merged module (the one a release stages) unless
  `--manual-model-i2d-all-modules` is passed; a run with no merged module writes
  it for every module. **For display
  it adds the saturated-star model back** on top of the fitted point-source model;
  the residual above is unaffected.
- `..._m{N}_..._mergedcat_residual_smoothed_bg_i2d.fits` — background map.
- `<frame>_..._satstar_catalog.fits` (+ `_extended_` variant) — cached per-frame
  saturated-star fits.

### The `<obs>` token in merged filenames

`<obs>` above is `crowdsource_catalogs_long.obs_token()`, a filename
disambiguator. It is empty for most fields and non-empty for the four proposals
below. It covers the collisions below — brick 1182+2221
sharing a basepath is worked around by a file copy in `cataloging.py`, m4/1979 obs
002+003 is a known deferred collision noted in `merge_catalogs.py`, and cloudef uses
a separate visit token:

| proposal | token | why |
|---|---|---|
| 2211 (gc2211) | `_o<field>`, e.g. `_o023` | 5 GC pointings (023/028/046/049/050) REUSE the same `(visit, vgroup, exp)` tuples, so the obs-less per-frame catalog name is identical across observations sharing a filter (F200W: o023/o046/o049/o050; F277W: all five) |
| 7213 and 6778 (ngc6334) | `_j7213` / `_j6778`, keyed on **proposal**, not observation | TWO proposals share one target directory **and** the filters F200W + F470N, cataloged with the same obs number (001) and the same tuples — 6778 silently overwrote 7213's F200W/F470N catalogs on 2026-07-09 (real data loss). Non-shared filters get the token too, for uniformity. |
| 10678 (gc-treasury) | `_o<field>`, e.g. `_o042` | The GC Treasury program is 2211's shape at 139 tiles: every observation is one mosaic tile of the single `gc-treasury` tree, all of them image F212N+F480M, and the numbering restarts per observation, so tile 2 would overwrite tile 1 (issue #416). |
| everything else | `''` | single-obs-per-basepath; filenames unchanged |

10678 additionally scopes the **merged** catalogs per observation
(`naming.PER_OBS_MERGED_PROPOSALS`), which the other multi-obs proposals do not:
gc2211 pools its five pointings into one untokened merged catalog by design, and
at 139 tiles that pooling is itself the corruption mode. The token lands at the
**module slot** there (`f212n_nrcblong_o042_indivexp_merged_..._dao_basic.fits`,
and its `_vetted` sibling), the same slot ngc6334's `_j{proposal}` uses, so a
10678 vetted catalog carries NO end-slot token. A field-less 10678 merge raises
rather than glob unscoped (finds nothing) or `_o*` (pools tiles).

Note `obs_token('2211', None) == ''`: an all-observations gc2211 run (`field=None`)
writes the **token-less** name, so on disk gc2211 carries both
`..._resbgsub_m7.fits` (the pooled run) and per-obs `..._resbgsub_m7_o023.fits`,
`..._o028.fits`, …

**If you glob these products, glob the token too**, and do not assume it is a
suffix: it lands mid-name in several families (`f200w_nrca_j6778_…`,
`…_m6_dao_basic_o028_vetted.fits`, `…_m8_o023_dedup.fits`). A reader that
hard-codes `..._resbgsub_m7.fits` silently gets the pooled catalog for gc2211
instead of the per-observation one it probably wanted, and for NGC 6334 matches
**nothing**. The per-frame residual/model products under
`{filter}/pipeline/` are separated a different way again — gc2211's carry
`_o{field}` with an **underscore**
(`jw02211023001_..._destreak_o023_crf_m3_satstar_model.fits`), and ngc6334's are
separated only by the exposure stem's proposal id (`jw06778001001_..._align_o001_crf_...`);
the hyphenated `jw06778-o001_` form is the asn/mosaic name. Regression test:
`photometry/tests/test_obs_token_proposal_collision.py`.

The iteration tokens (`_m1.._m7`, `_dao_basic`) are disjoint from the legacy
`iter2/iter3/iter4`, `_daoiterative` products, so the two paths coexist in one
tree.

### Group-aware qfit (`--manual-ext-group-qfit`, #1245, default off)

In a grouped fit the brighter member takes most of the blended flux, so the
fainter member's qfit (sum|resid in its 5x5 box| / its own flux) rises to about
twice its ungrouped value and fails the vetting. With the switch on, the
per-frame pass writes `qfit_group = qfit * flux / (flux + S)`, where `S` is the
fitted PSF light of the group partners (clipped at zero, partners within 12 px)
inside the member's own fit box, and the merge averages it to `qfit_group_avg`
(released as `qfit_group_{filter}`). `_filter_extended_emission` then uses
`min(qfit_group, qfit)` for the keep tiers, the `qfit_confident` bypass and the
previous-phase keep; `low_fit_quality` and the prominence exempt stay on the
member's own qfit. A singleton, a member below `--manual-ext-group-qfit-min-ratio`
(0.1) times the brightest member of its group, a row with flag bit 8 or a
non-finite `flux_err`, and an overshoot-refit row keep `qfit`.

Limits:

- **Per-frame catalogs must be regenerated** with the switch on. A catalog with
  no `qfit_group` column is vetted on `qfit` (logged: "requested but the catalog
  has no qfit_group column"). The merge keys on the first frame: if it lacks the
  column the merged catalog has none, and a partial column is averaged over the
  frames that carry it; both are logged as warnings.
- **`min_ratio` 0.1 is unvalidated and admits spurious faint members.** For a
  partner within about 1 FWHM the faint member's qfit is multiplied by 0.13 /
  0.18 / 0.31 / 0.45 / 0.60 at flux ratio 0.10 / 0.15 / 0.30 / 0.55 / 1.0
  (Gaussian PSF, FWHM 2.5 px). Against the flat `qfit_max` 0.2 a member with
  an own qfit up to about 1.5 passes at ratio 0.10, and up to about 0.65 at
  ratio 0.30, so a PSF-ring fit beside a bright star can be kept. Try 0.3
  first.
- **The `qfit_confident` bypass skips the local S/N floor.** It keeps any row
  with `qf <= qfit_max` regardless of S/N, and with the switch on `qf` is the
  group-aware value, so a grouped faint member admitted this way is never
  tested against `--manual-ext-local-snr-min`.
- **MIRI**: the hard overshoot cap rescales `flux_fit` without rescaling
  `qfit`, so for a capped row `qfit * flux` is no longer the residual sum and
  the row is treated as an ordinary member. The option is aimed at NIRCam.
- Validation (o105 30" cutout m2-m7 replay, flux-ratio bins) has not been run.

## Flags (defaults)

The `--manual-*` flag names are retained for back-compatibility; the path they
control is the default.

| flag | default | meaning |
|------|---------|---------|
| `--manual-iterations` | on | use this pipeline (default) |
| `--legacy-iterations` | — | opt out, use the legacy `IterativePSFPhotometry` cutout path |
| `--manual-overshoot-ratio` | 1.2 | model-peak / local-data-peak flag threshold |
| `--manual-overshoot-action` | refit | `flag` \| `drop` \| `refit` (forced photometry at seed) |
| `--manual-iter2-local-snr` | 3.0 | local-S/N cut for residual-seeded passes |
| `--manual-ext-qfit-max` | 0.2 | extended-emission vetting: keep if qfit ≤ this |
| `--manual-ext-peak-over-bkg` | 20 | …or peak surface brightness > this × local bkg (with prominence ≥ `--manual-ext-star-prom-peak-min` where measured) |
| `--manual-ext-star-prom-min` | 7.0 | …or data-i2d prominence ≥ this, whatever the peak-SB test says; 0 = off |
| `--manual-ext-qfit-snr-k` | 5.0 | …that prominence keep (and the robust-prominence keep, when on) also needs qfit ≤ sqrt(qfit_max² + (k/S/N)²), the qfit a point source reaches with pixel noise; 0 = no bound |
| `--manual-ext-star-prom-peak-min` | 4.0 | the peak-SB keep also needs data-i2d prominence ≥ this where prominence is measured; 0 = off |
| `--manual-ext-star-prom-robust-min` | 0 (off) | …or neighbour-robust prominence (25th-percentile annulus floor, lower-half MAD) ≥ this; −1 = AUTO (8 on star-dominated fields, off on extended-emission targets) |
| `--manual-ext-star-prom-robust-conc` | 0.6 | …where the robust branch refuses a source whose data-i2d core flux / fitted flux is < this × the field median for prominence ≥ 10 sources (core deficit > 5σ): a fit to a bump in a bright star's PSF wing; 0 = off |
| `--manual-ext-local-snr-min` | 5.0 | …and local S/N ≥ this; also the i2d-detection S/N cut |
| `--manual-ext-hysteresis-qfit-max` | 0.6 | m3–m7, NIRCam: also keep a source within 0.5 FWHM of a row of the previous phase's vetted catalog with qfit < this and S/N ≥ `--manual-ext-hysteresis-snr-min` (10), except within `--manual-ext-hysteresis-satstar-guard-fwhm` (4.5) FWHM of a saturated star; the overshoot drop and structure prune still apply; 0 = off |
| `--manual-ext-snr-floor-per-frame` | (propagated) | put the local S/N floor (`--manual-ext-local-snr-min`) on flux / flux_err (mean per-frame error) instead of flux / flux_err_prop (error of the merged flux, ~flux_err/√nmatch); the sky-clean floor is per-frame either way |
| `--manual-ext-prop-floor-prom-min` | 0 (off) | guard on rows only the propagated floor admits (issue #1025): drop one with a measured data-i2d prominence below this (4 is the peak-SB value); NaN prominence is kept |
| `--manual-ext-prop-floor-drop-flags` | off | …drop one whose only star-like route is the `flags` keep |
| `--manual-ext-prop-floor-qfit-snr-min` | 0 (off) | …drop one with qfit × (flux / flux_err) below this; rows kept by `qfit <= qfit_max` and rows the per-frame floor admits are never dropped (see the note below the table) |
| `--manual-no-sky-clean-keep` | (tier on) | disable the sky-clean keep tier: on emission-free sky (deep-i2d local floor ≈ dark-sky ref) keep on prominence ≥ `--manual-sky-clean-prom-min` (5) + per-frame S/N ≥ `--manual-sky-clean-snr-min` (3), qfit ignored; inert where emission is measured |
| `--manual-sky-clean-local-arcsec` | 3.0 | sky-clean tier, LOCAL reference: a source is also clean when its annulus floor is ≤ `--manual-sky-clean-local-max-err` i2d ERR above the 5th percentile of its 3″ tile (smooth bright plateau = clean; filament, PSF-scale emission structure or crowding = not); OR-ed with the global dark-sky test; 0 = global only; needs the i2d ERR plane (skipped with a log line without it) |
| `--manual-sky-clean-local-max-err` | 2.0 | sky-clean tier, LOCAL reference threshold in i2d ERR (≈ 2.4σ of pixel scatter in the Brick dark cloud, where ERR ≈ 1.2× the scatter); the global test's `--manual-sky-clean-max-sky-snr` is in dark-sky σ |
| `--manual-ext-group-qfit` / `--manual-ext-group-qfit-min-ratio` | off / 0.1 | group-aware qfit for the members of a jointly fitted group (#1245), see "Group-aware qfit" above; unvalidated, 0.3 is the first ratio to try |
| `--manual-group-min-sep-fwhm` | 2.0 | grouping radius in FWHM (use ~3.0 for blends) |
| `--group` / `--max-group-size` | off / — | enable joint fitting; cap group size |

Note on the three `--manual-ext-prop-floor-*` guard switches (issue #1025):

- The guard runs before the multi-frame, sky-clean and hysteresis tiers and the
  satstar force-keep, which can re-admit a dropped row on their own criteria.
  Sky-clean is on by default and restores a dropped row with prominence >= 5
  and per-frame S/N >= 3 on emission-free sky (so the prominence rule loses
  only rows at 5 or above, i.e. only when its value is above 5);
  `--manual-ext-nmatch-confirm` can restore any.  The per-frame-floor
  catalogue is reproduced only with all three rules at very large values and no
  re-admitting tier.  The replay log reports the rows dropped by the guard and,
  after the tiers, how many of them are back in the final catalogue.
- NIRCam only: on the MIRI prominence path (which vets on prominence alone and
  bypasses S/N) the three switches are ignored; the log says so.
- The rules are motivated by the #1025 replays (Brick F182M, Sgr B2 F187N, W51
  F187N), where a union of three subsets of the rows the propagated floor adds
  (`flags == 1` with qfit > 0.2, prominence < 4 or unmeasured, qfit 0.2-0.6) has
  realness 0.02 / 0.31 / 0.37 against 1.30 / 1.10 / 0.76 for the rest, and
  qfit × S/N < 3 is a separate set (0.45 / 0.38 / 0.66).  Those are not the sets
  the rules remove: the flags rule drops only rows whose sole route is `flags`,
  the prominence rule keeps NaN prominence, and the largest part of the union
  (qfit 0.2-0.6) has no rule.  The replay that measures the rules themselves
  has not been run.

## Known limitations

- The monolith runs as a single long in-process job; for large runs use the
  per-frame distributed fan-out. The phases remain strictly ordered (each detects
  on the previous phase's residual mosaic), so the finalize barriers are
  serialized phase-to-phase.
- Cross-band seed requires a ≥2-filter coincidence **by default**
  (`--manual-crossband-seed-min-filters=2`, `--manual-crossband-seed-max-sep-mas=30`),
  so a source detectable in only one band is not propagated to the OTHER bands.
  `--manual-m7-seed-own-band` (AUTO: on for star-dominated NIRCam fields,
  off on an extended-emission target and for MIRI filters) makes each band's m7 seed that
  cross-band seed UNION the band's own m6 vetted catalog, plus daofind on its
  m6 residual − bg mosaic (`_build_m7_band_seed`), so a source this band's own
  vetting accepted stays in this band's m7 fit.  Own-band sources within
  `--manual-m7-seed-own-band-companion-fwhm` (2.5) PSF FWHM of a seed source
  are not added when their flux is below
  `--manual-m7-seed-own-band-companion-max-ratio` (0.1) times that source's.
  In Brick F182M, against an independent visit's m6 vetted catalog
  (1182/o004), such faint companions within 2 FWHM match at the chance rate
  and sit at preferred position angles around the brighter star (fits in its
  PSF-mismatch ring), while companions at ≥ 0.1× its flux match 0.3–0.9× as
  often as the own-band sources m7 keeps (`docs/evidence/m7_companion_ratio`).
  m6 has already subtracted a star the cut leaves out, so m7 does not find it
  again and it stays whole in the final residual.  Of 93 injected stars m6
  found next to a brighter source on the reference fields, m7 keeps 24 at
  ratio 1.0 (every fainter source within the radius, the cut before #1107)
  and 86 at 0.1.  The restored sources with no brighter seed source within
  the radius match the independent visit 0.4–0.8× as often as the m6 vetted
  sources m7 already has (`docs/evidence/faint_m7_seed_union`).
  The opt-in far-companion exemption
  (`--manual-m7-seed-own-band-companion-keep-snr`, default 0 = off) adds back a
  source the cut removes when its m6 flux / flux_err reaches that value and every
  source more than 10× brighter within the radius is unsaturated and at least
  `--manual-m7-seed-own-band-companion-keep-fwhm` (1.5) FWHM away; the cut stays in
  force next to a saturated star and inside 1.5 FWHM.  Gc-treasury 10678 F212N,
  tiles o045 and o105 (both modules): the cut leaves out 24,669 and 23,651 own-band
  sources, and the exemption at S/N 50 with a separation of 1.75 FWHM returns 53 and
  42 of them, which sit on 6 of the 32 and 6 of the 35 whole-star leftovers of at
  least 200 MJy/sr in the control m7 residual (`docs/evidence/m7_companion_keep`).
  The default separation was 1.75 FWHM when these rows were counted, and 1.5 FWHM
  returns more rows (same directory).  A source's S/N depends on the band,
  so the option takes a value per band.  The documented recipe was
  `F212N=50,F480M=0` and is `F212N=40,F480M=0` since 2026-12-11
  (`docs/evidence/production_recipe_2026_12`, section 3.11).  With the plain 50 for every band, at 1.75 FWHM, the F480M band seeds of the
  five tiles of 10678 gain 2406 (o045), 2200 (o105), 871 (o118), 528 (o130) and 568
  (o138) rows where the F212N seeds of o045 gain 53, and 3 of those 6573 rows lie
  within 0.072″ of a whole-star leftover of at least 100 MJy/sr of the production
  render (none within 0.072″ of one of at least 200 MJy/sr), so the exemption stays
  off at F480M (same directory).
  `docs/evidence/faint_defaults_on` has the faint-star reference-field
  results with and without it.  It is off on extended-emission targets
  because every m7 seed position is masked out of the smoothed background:
  on the W51 field the extra seeds that vetting then dropped left holes in
  the background map and raised the residual excess, for one injected star
  gained.  A merged source that only this band's m7 residual
  daofind found is flagged `independently_detected_<filt>` in that band (its
  `seed_origin` is `i2d` in the band's
  `crossband_seed_manual*_<module>_<filt>_i2dseed.fits`).
  `--manual-crossband-seed-min-filters=1` restores the legacy deduped-union
  behaviour, which seeds every band at every position.
- Faint sources blended on the wings of much brighter or saturated stars may be
  detected but dropped by the fit/dedup; the m8 forced cross-band fill recovers
  such sources where they were already detected in another band. Sources lost in
  every band stay lost.
- `--satstar-zeroframe-recover` / `--deblend-satstars` need the sibling
  `_ramp.fits` (Detector1 `save_calibrated_ramp`); they no-op on frames that lack
  it. A literal `ZEROFRAME` extension is preferred; the ramp first read `SCI[0,0]`
  is used as a pseudo-zeroframe fallback.


## History Notes

This is **the** PSF-photometry pipeline (`jwst_gc_pipeline.photometry.cataloging`),
the default path as of 2026-06-09. It implements the recipe in
`PSFPhotometryPlan2026-06-09.md`. The previous `IterativePSFPhotometry` path is
retained only as an explicit opt-out (`--legacy-iterations`). For the
science-method narrative (publication style, no code), see
[`PIPELINE_METHODS.md`](PIPELINE_METHODS.md).

**2026-10, bright-star vetting branch (#1018).**  The `peakSB > 20 ×
local_bkg` keep of the extended-emission vetting now also needs data-i2d
prominence ≥ 4 (`--manual-ext-star-prom-peak-min`), and prominence ≥ 7 keeps
a source on its own (`--manual-ext-star-prom-min`).  On the full-field m6
replays the kept count changes by −3.0% in the Brick F182M (377,837 →
366,605: +5,577, −16,809), −3.2% in Sgr B2 F187N (408,591 → 395,473) and
+3.4% in W51 F187N (20,041 → 20,720).  Against the independent F200W visit
the Brick sources dropped match at 0.28 of the rate of kept stars of the
same flux (about 4,700 real-star equivalents) and the sources added at 0.81
(about 4,500); 10,114 of the 16,809 dropped Brick sources lie within 1″ of
a saturated star.
Catalogs re-made with this code lose those faint wing fits; see
`docs/evidence/faint_prominence_keep/`.  `--manual-ext-star-prom-peak-min=0
--manual-ext-star-prom-min=0` restores the previous keep.

**2026-10, qfit noise bound on the prominence keep (#1017).**  The
prominence ≥ 7 keep (and the robust-prominence keep, when on) now also
needs `qfit ≤ sqrt(qfit_max² + (k/snr)²)` with k = 5
(`--manual-ext-qfit-snr-k`), the qfit a point source reaches with pixel
noise.  On the full-field m6 replays it removes 986 sources from the Brick
F182M catalog (389,555 → 388,569), 3,735 from Sgr B2 F187N (413,946 →
410,211) and 256 from W51 F187N (21,631 → 21,375), and adds none.  The
removed sources match a reference catalog at 0.20 (Brick, independent
visit), 0.42 (Sgr B2) and 0.18 (W51; both same visit) of the rate of kept
stars of the same flux: about 190 / 1,590 / 45 real-star equivalents.
Catalogs re-made with this code lose those fits; see
`docs/evidence/faint_qfit_snr/`.  `--manual-ext-qfit-snr-k=0` restores the
previous keep.

## Why this replaced `IterativePSFPhotometry`

photutils `IterativePSFPhotometry` (free position + LevMar + internal
re-detection) is numerically unstable for isolated bright stars: the centroid
walks and settles on an inflated-flux minimum whose **model peak exceeds the
data peak** (impossible for a single positive PSF, and `qfit` scores it as a good fit).
This pipeline makes every `daofind → fit → residual → reseed` step explicit,
uses single-pass BASIC `PSFPhotometry`, and adds a physical model/data-peak
overshoot check and a strict ban on negative-peak sources.

