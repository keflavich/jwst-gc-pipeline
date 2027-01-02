# Release / deployment checklist (JWST-GC)

Gate for publishing any mosaic + catalog. Every item is **blocking** unless marked
optional. Run before `stage_release.py --stage`; do not stage around a red gate.

---

## ⛔ 0. Inter-frame overlap astrometry (BLOCKING — the #1 recurring failure)

**Verify that, everywhere two different observations / visits / pointings / dithers
overlap on sky, their stars match to `< 30 mas`.**

This is the persistent, insidious error that has bitten us repeatedly: two overlapping
frames carry a relative astrometric offset **greater than one pixel (usually greater
than one arcsecond)**, so in the overlap region the *same* star is drizzled to two
positions. The result is that the overlap strip **loses all its stars** (they smear /
cancel / fail to co-detect), and — because a whole-mosaic bulk offset can read ~0 while
half the field is untied — the field-average checks pass while the data are corrupt.
Concrete case: Brick 1182 **visit-001 sat ~21″ off visit-002** for weeks; the overlap
was junk while the bulk offset looked fine.

**How to check (reference-free, JWST-internal — this is the sensitive probe):**
- For **every pair of overlapping frames** (visit×visit, obs×obs, pointing×pointing,
  module×module), match detections *in the overlap footprint* and measure the offset
  with the **window-swept offset-histogram** (`astrometry_offsets.measure_offset`,
  sweep to ≥60″). **Never** a nearest-neighbour median — a >search-radius offset
  collapses NN-median to ~0 and hides the error (this is HOW the bug stays invisible).
- Cross-check against **VIRAC2 *and* Gaia** per visit/tile; a real tie agrees across
  both references, a spurious peak does not.
- **BLOCK if** any overlap-pair offset `> 30 mas`, **or** if the offset only appears
  after the sweep widens past the initial window (`swept=True` on a tie you expected
  small ⇒ the frame is grossly shifted), **or** if the overlap region shows an
  anomalous **deficit of matched stars** vs its surroundings (the "lost stars"
  symptom — check per-tile match counts, not just the offset).
- Map it **per tile / per visit**, never a single global number. A good half hides a
  broken half.

**Tooling:** `scripts/reduction/run_astrometry_checkpoint.py` (visit-consensus
per-exposure + reference multi-check, sweep-aware) and
`scripts/reduction/astrometry_audit.py` (inter-module).
**⚠ Gate gap:** `registration_failsafes.py --scan` searches ±2.5″ per cell, and a
passing `registration_failsafes` is **not sufficient** on its own — the swept
per-visit/overlap check above must also pass, because this one matches a mosaic against
its own catalog (self-referential) rather than frame-vs-frame.
Since #588 a cell whose peak lands beyond half that window (`WINDOW_EDGE_FRAC = 0.5`,
i.e. > 1250 mas) is not graded on that number alone — at that radius a real large
offset and the arg-max of the disk's own wrong-pair background are the same number.
It is resolved first, by contrast and by **sweeping** the cell to 5″ and 10″
(`SWEEP_FACTORS`): a swept peak that stands clear of its own window's rim *and* is
improbable under that window's own wrong-pair background is graded at the swept value,
so the check now measures the 2.5–10″ regime it used to alias to ~1.8″. The bar there
is `SWEEP_MAX_EXPECTED_BINS` — the expected number of bins of the cell's own background
reaching the observed peak — because the windows are NESTED on a shared bin grid, so
"the offsets agree across windows" is arithmetic rather than evidence, and a contrast
floor calibrated at 2.5″ is a weaker bar at 5″ and 10″ where 4× and 16× the bins were
searched. A cell
neither test can resolve measured nothing; it is reported as `n_window_edge` /
`window_edge_cells` (with each cell's `swept_windows`), and a 4-connected patch of
`MIN_SEAM_CELLS` such cells makes the verdict **could-not-verify** — exit 2, which
`stage_release.py` refuses on. It is never a pass, and the `MIN_SEAM_CELLS` quorum is counted on the
**union** of the failed and withdrawn cells, so a region that straddles the two does not
fall under the quorum on both at once. Above 10″, and for anything
frame-vs-frame, the gate is `check_interframe_overlap.py --scan`.
A displacement large enough to carry a region entirely **off** the truth footprint still
leaves that region with no pairs at all — cells that never verify, and so are reported
rather than failed. That hole is unchanged by #588 and is the standing reason a passing
`registration_failsafes` is not sufficient on its own.

### What `registration_failsafes --scan` gates, per module geometry

The script decides what to check from the field's **module geometry**, measured
from the mosaics themselves (shared pixels carrying real data in both modules,
not touching bounding boxes):

| geometry | example | what is gated |
|---|---|---|
| modules **overlap** | brick, cloudc, sgrc, sgrb2, w51, ngc6334 | the **merged** mosaic — the only product where the two modules are combined, so the inter-module seam appears there and nowhere else |
| modules **disjoint** (adjacent, non-overlapping sky) | arches, quintuplet | **per module**: each module's own mosaic is a complete object, there is no seam, and **every module must pass on its own** |
| **one module** only | sickle (nrcb) | per module, same as above |

**Exit codes are tri-state and only 0 is a pass:**

| exit | `PASS` | meaning |
|---|---|---|
| 0 | `true` | verified |
| 1 | `false` | a band is locally misregistered — BLOCK |
| 2 | `null` | **could not verify** — BLOCK |

`PASS: null` means the gate could not reach a verdict: no mosaics on disk, fewer
than two bands in a channel to cross-match, or — the common one — **a band with
no merged mosaic in a field whose modules overlap**, whose seam therefore went
unchecked. Ambiguity is not a pass. As of 2026-08-03 that last case covers
cloudc F182M, sgrc F115W/F162M, cloudef F162M/F210M and sgrb2 F150W; those bands
used to be omitted from the scan entirely and the field reported green.

- ⚠ **A pair the arbiter cannot settle stays "could not verify", and the field
  does not stage.** When an overlap is too thin to measure frame-against-frame
  *and* its own footprint holds too few reference stars to arbitrate, the check
  used to fall back to the FIELD-WIDE same-star map. That map is one verdict for
  a whole filter, so a seam confined to the sliver is a minority of every cell it
  measures and leaves the verdict clean — issue #174's conclusion, reproduced
  against the real gate on a 500 mas seam. That fallback is now **off by
  default**.

  `OVERLAP_ALLOW_FIELDWIDE_CLEAR=1` re-enables it. Setting it records a decision
  reached some other way rather than justifying one, and the log then reads:

  ```
  WARNING: pair <a> | <b> could NOT be arbitrated in its own overlap footprint
  (...); cleared ONLY by the FIELD-WIDE same-star map, which cannot resolve
  this pair's sliver -- because OVERLAP_ALLOW_FIELDWIDE_CLEAR=1 was set.
  ```

  Grep a staging log for `cleared ONLY by the FIELD-WIDE` before trusting a
  "0 FAIL" verdict. What removes the need for the override is a **denser arbiter
  star list** for the field.

---

## 0b. Stage astrometry checkpoints all green (BLOCKING)

Every cataloging run now writes checkpoint records under
`{basepath}/astrometry_checkpoints/` (see
`jwst_gc_pipeline/photometry/ASTROMETRY_CHECKPOINTS.md`): m2 visit-consensus
(per-exposure ≤ 2 mas + multi-check reference tie), m3–m6 frozen-solution, m7
cross-filter (≤ 5 mas per filter, no significant 2″ cell > 15 mas). Before
staging, confirm the `_latest` record of every band has `passed: true` **and**
`all_verified: true` — a could-not-verify is not a pass — and that no
checkpoint was run with `ASTROM_CHECKPOINT=0`, `ASTROM_CHECKPOINT_WARN_ONLY=1`,
or the `ALLOW_*` overrides without a written justification.

---

## ⛔ 0e. Mosaic sky registration vs the reference catalog, per region (BLOCKING)

**Every shipped mosaic and per-filter catalog must sit on the sky the field's
reference catalog defines, in EVERY region, not on average.**  Released mosaics
shipped 2-8" off the sky past every other gate (cloudc v1.1 F182M: 9 of 16
regions 4.0" off VIRAC2 and Gaia, 7 of 16 7.9" off -- the two visits' pointing
corrections were never applied; m4 v1.1 o003 2.05" off; wd1 v1.0/v1.1 visit 003,
the eastern third of the mosaic, 2.9" off).  The gates in 0 and 0b compare a
product to its own derivatives or to the exposures it was built from, so a
shipped file that is wrong the same way as its inputs passes them.  This one
compares the product to the REFERENCE.

```
python scripts/release/check_mosaic_sky_registration.py --field <f> --scan
```

- `jwst_gc_pipeline/photometry/mosaic_sky_registration.py` holds the method.
  Stars are detected in each of 4x4 pixel regions of the mosaic and tied to the
  field's reference catalog with the swept offset-histogram estimator (never a
  nearest-neighbour median).  The reference is the one the m2 checkpoint uses:
  the VIRAC2+Gaia refcat for GC fields, the Gaia refcat for fields outside
  VIRAC2 (m4, wd1).  Three arms: `img_vs_ref` (BLOCKING), `cat_vs_ref` (a
  catalog against the reference; BLOCKING; the whole check for a catalog-only
  release) and `img_vs_cat` (the image against the catalog it ships with;
  **REPORT ONLY** -- recorded and printed, never refuses a product, until the
  wd1 F187N / F212N interior readings (`img_vs_cat` ~340-380 mas in regions
  where `img_vs_ref` passes) are explained; whether it blocks is the
  maintainer's decision, `REPORT_ONLY_ARMS` in the module).  The shipped catalog
  is still refused as its own product by `cat_vs_ref`.  `img_vs_gaia` is a
  diagnostic only -- Gaia is the frame, never the blocking reference, in the GC.
- **An input that cannot be read is not a measured failure.**  An image with no
  celestial WCS, an image extension passed where a catalog belongs, a catalog
  with string RA/Dec, a truncated file or an unreadable reference is UNVERIFIED
  with `unreadable: <ExceptionType>: <message>`; the run goes on to the next
  product, and `--json-out` is written whatever happens (a crash of the script
  itself records `summary.aborted`).  Exit 1 means a measured FAIL; a Python
  traceback also exits 1, so `stage_release.py` takes exit 1 as a FAIL only when
  the JSON summary is readable and says `FAIL`, and otherwise records and prints
  UNVERIFIED ("gate crashed or wrote no summary", with the exit code).  It still
  refuses (NIRCam) or withholds (MIRI).
- **Tolerance 100 mas per region, fixed** (`DEFAULT_TOL_MAS`; equals
  `REFERENCE_CROSSCHECK_GROSS_MAS`).  A correct mosaic reads 10-20 mas; the
  failures above read 2000-8000 mas.  It is a gross gate, not a fine one: the
  30 mas inter-frame limit (item 0) and the 5 mas cross-filter limit (item 0b)
  remain the fine checks.  Do not widen it to make a field pass.
- **Unmeasured regions never read as a pass.**  Regions with too few stars, no
  tie, or too little valid area are listed by name.  A product with fewer than
  75% of its valid area measured, or with nothing measured, is UNVERIFIED (exit
  2) and refuses the field exactly as a measured FAIL does.  A catalog with no
  usable positions, or a product with no reference catalog at all, is also
  UNVERIFIED.  Residual images carry no stars; they are reported NOT CHECKABLE,
  not passed.  Model images are checked.  An UNVERIFIED verdict NAMES what was
  not looked at, each region with its reason (`no_tie`: stars on both sides but
  no coherent peak out to 30"; `thin`: fewer than 30 stars on one side; `empty`:
  under 30% of the region has data; `unconfirmed`: a peak above the tolerance that
  is not trustworthy enough to fail the region, see the next two items) -- in the
  product's reasons, in the printed
  `COULD NOT VERIFY` block, in the refusal `stage_release.py` prints beside the
  override name, and in the JSON (`unmeasured_regions` per product,
  `unverified_detail` / `unverified_text` in the summary).  Read them before
  setting the override: a `no_tie` region next to a clean one can be a shift
  larger than the 30" search window.
- **A FAIL needs a peak that reproduces.**  A region fails only when its peak
  above the tolerance is re-measured at independent wider windows
  (`confirm_peak_windows`, always run for a peak above the tolerance) and EVERY
  probe reads the same peak, above the tolerance, as a coherent tie (contrast at
  the estimator's floor).  A peak riding the search-window edge
  (`window_edge_fraction` ~1, issue #158) counts only if it reproduces.  A peak
  that does not is `unconfirmed`: named in the record with the reason (and the
  probes) in its `note`, never a FAIL.  An `unconfirmed` region is not measured, so
  a product with many of them is UNVERIFIED (75% rule), not passed.  There is no
  separate, higher contrast floor for a FAIL: contrast falls with the star count,
  and a thin region's genuine 2" offset reads ~9.
- **Catalogs are measured on their brightest stars, by an explicit column.**
  Per region the `MAX_STARS` (1500) brightest rows are tied to the reference.  The
  column is `flux` / `flux_fit` / `flux_jy` / `FLUX` (largest first), a plain `mag`
  (smallest first), or, in a multi-band table with none of those, the
  `flux_jy_<b>` / `flux_<b>` / `mag_<b>` of the position band (modal `pos_band`),
  else the band with the most finite values.  It is recorded per product
  (`rank_column`, `rank_order`, `rank_band` in the record and `--json-out`).
  A catalog with no brightness column is UNVERIFIED ("no brightness column to rank
  by"), never ranked by row order: the first 1500 rows of an unsorted table are
  not its brightest, and tying them reads faint-star noise as an offset (peppar
  v3 bands tables, 2026-12-31).
- **Coverage report, next to the sky check.**  A mosaic laid out from a stale
  `S_REGION` (#1512) is cropped: corrected frames stick out past its pixel grid,
  an edge strip is missing, and every star that IS there is at the right
  position, so the sky check passes it.  For each science mosaic the script
  projects the outer pixel centres of every input frame (through the frame
  GWCS, never the SIP header; `reduction/s_region.frame_overhang_px`, the same
  measurement `assert_mosaic_covers_frames` makes in the reduction, which
  raises where this reports) onto the mosaic's own i2d grid and reports the
  maximum overhang in pixels and arcsec and the number of frames sticking out
  by more than 5 px (`photometry/mosaic_coverage.py`).  Frames are the exposures
  the release ships beside the mosaic, else the mosaic's `HDRTAB`/association
  (`exposure_bundle.exposures_for_mosaic`); a mosaic whose frames cannot be
  found is reported as such, not as zero overhang.  **Report only by default.**
  `--coverage-limit-px N` (or `MOSAIC_COVERAGE_LIMIT_PX=N` in the environment
  of `stage_release.py`) makes an overhang above N px FAIL the product and
  unfindable or unreadable frames UNVERIFIED.  Whether it should block by
  default is the maintainer's decision.
- **Run it ahead of staging, as a SLURM job** (about 2-3 minutes per large mosaic
  on 4 CPUs; `--account=astronomy-dept --qos=astronomy-dept-b`,
  `--job-name=releasegate-mosaicsky-<field>`).  The records go to
  `<data-dir>/mosaic_sky_records/`, keyed on the products' sha256, the
  reference, the grid, the tolerance and the policy constants (`MIN_STARS`,
  `MAX_STARS`, `MIN_VALID_FRACTION`, `MIN_MEASURED_AREA_FRACTION`) and the
  method version; `stage_release.py` reuses a fresh record and recomputes any
  product that changed or any threshold that moved.
- `stage_release.py` runs it BLOCKING after the cheap gates.  A NIRCam FAIL or
  UNVERIFIED refuses the field; a MIRI one withholds the MIRI products
  (`withheld_instruments` in the manifest).  The outcome is recorded in
  `MANIFEST.json` under `mosaic_sky_gate`.
- **Override** (this gate only): `ALLOW_MOSAIC_SKY_FAIL=1` together with
  `ALLOW_MOSAIC_SKY_FAIL_REASON="<written justification>"`.  The gate still
  runs; the failure is printed beside the reason (or beside "NO REASON GIVEN")
  and both are stored in the manifest.  The two-factor
  `--allow-registration-fail` + `ALLOW_REGISTRATION_FAIL=1` skip also skips it;
  the manifest then records `skipped(override)` with `override.used: true` and
  the reason from `ALLOW_REGISTRATION_FAIL_REASON` (or "NO REASON GIVEN"), the
  gate's own override state kept beside it as `own_override`.
- **Not covered:** the coverage check for model and residual images (same grid
  as their science mosaic, checked there); residual images; a field with no reference catalog (reported
  UNVERIFIED, not passed); the `--joint-catalog` path (gc-treasury ships its
  catalog separately; check it by hand with `--catalog`); a shift below the
  tolerance or one confined to a region too small to hold stars.

---

## 1. Absolute frame
- Each mosaic ties to VIRAC2 (PM-propagated to obs epoch) bulk, per-tile, high
  contrast; per-visit (not just whole-mosaic). VIRAC2 & Gaia agree.
- **Enforced tolerance: `FRAME_TOL_MAS = 15.0`** in `stage_release.py`
  (`check_catalog_on_frame`, catalog vs the Gaia-tied refcat) — a 25 mas tie is
  hard-refused by the gate.
- ⚠ **This gate only runs where a refcat is mapped.** `FRAME_REFCAT` in
  `stage_release.py` currently contains **`brick` only**; for every other field
  `check_catalog_on_frame` returns `None` ("can't enforce → caller warns"), so item
  1 is a warning, not a block. Add the field's Gaia-tied refcat there before
  treating this as enforced.
- ⚠ **`FRAME_REFCAT` needs a DENSE catalogue; do not add a sparse one to it.**
  This gate measures whether a shipped catalogue sits on the right sky, and a
  sparse list gives a noisy bulk tie that would refuse good data. A field whose
  only star list is sparse (w51: ~9,500 rows, medNN 5.2″, against brick's
  ~115,000 at 1.1″) belongs in **`OVERLAP_ARBITER_REFCAT`** instead — a separate
  registry, read by `overlap_arbiter_refcat()`, whose list is used only to
  tie-break an inter-frame overlap too thin to measure frame-against-frame.
  `overlap_arbiter_refcat` falls back to `FRAME_REFCAT`, so a field with a dense
  catalogue needs one entry, not two.
- **Which star list may FAIL a field on the absolute tie** is decided by
  `check_interframe_overlap._may_gate_absolute_frame`, on two properties read
  off the file (issue #263): it must hold at least `MIN_GATING_MATCHES` = 1000
  stars inside the filter's footprint, and it must not be JWST-INTERNAL. A
  sparse list still arbitrates pairs and cannot refuse a field; an internal list
  (a field's own merged photometry, recognised by its `skycoord_ref` position
  columns) is barred whatever its density, because a field measured against a
  catalogue built from that same field agrees by construction. Read the check's
  log line for the catalogue it names rather than assuming VIRAC2.
- **A pair no registered list can settle falls back to the field's own merged
  photometry** — `internal_arbiter_refcat`, passed as `--fallback-refcat`
  (`basic_merged_indivexp_photometry_tables_merged_resbgsub_m8.fits`, then
  `…_m7.fits`). It is a **second, weaker slot**, not a `--refcat` default:
  - reached only by a pair `--refcat` left unsettled, so a field whose
    registered list runs short (w51) gets it too, and a field with no
    overlapping pairs at all (sgra) never opens it and pays nothing;
  - scoped to that pair's own overlap footprint, never to the absolute-frame
    arm. That is what makes it legitimate: the arbiter differences the two
    groups' residuals star by star, so the reference cancels exactly and only
    its density inside the footprint matters, while a field measured against a
    catalogue built from that same field would agree by construction.
  w51's F187N inter-module pair reaches 15 matches against its Gaia list (floor
  20), and 624 at worst 4 mas / inter-frame 1 mas against its own m8.

## 1b. Astrometric frame + epoch declaration (BLOCKING)

The release notes / README **must state the astrometric reference frame and the
position epoch** of every catalog (e.g. "Gaia DR3 frame via Gaia+VIRAC2 refcat,
positions at observation epoch 2022.655, not PM-propagated"), and whether
per-star proper-motion propagation was applied. Catalog `meta` should carry the
same (`REFFRAME`, `REF_EPOCH`). Downstream target lists (MSA plans, slit masks,
TA reference sets) MUST copy that declaration forward.

Why blocking: NIRSpec program 6927's MSA plan v11 was built from a source list
on the deprecated crowdsource-F405N frame (~90 mas off Gaia) with no frame
declaration; its Gaia-based TA candidates therefore sat (+47, +73) mas off the
science targets — a systematic half-shutter slit miss that no acquisition step
can remove. A one-line frame/epoch statement makes this class of error visible
at plan time.

## 2. Image ↔ catalog agreement
- Released mosaic and its released catalog agree — **enforced tolerance
  `SAME_RUN_TOL_MAS = 30.0`, whole-image** (item 2b is the per-tile check, which
  blocks above 30 mas) — and both agree with the reference: a shared offset passes
  item 2 but fails item 1.

## ⛔ 2b. Same-run image↔catalog provenance (BLOCKING)

**A release that ships BOTH images and per-filter catalogs MUST have them from the
same pipeline / cataloging run.** A catalog built before (or after) an image re-drizzle
sits on a *different* astrometric solution, so image and catalog disagree by
construction — it looks like an astrometry bug but is a provenance mismatch.
Concrete case: Brick 2221 F182M — the `..._m7_..._vetted` catalog (2026-07-08) vs the
`...-f182m-merged_i2d` mosaic (2026-07-11) sat ~10–15 mas apart purely because the
catalog predated the image re-drizzle. (Note `-merged_i2d` and `-merged_data_i2d` are
the *same* mosaic under two names — comparing those is fine.)

Enforced in `stage_release.py`: each shipped science image is matched to its shipped
per-filter catalog of the same `(filter, observation)` with the swept offset-histogram;
**BLOCK if any pair disagrees `> 30 mas`.** This is a direct astrometric proxy for
"same run"; a run-id / build-stamp in the catalog `meta` would make it exact (follow-up).
The absolute arbiter is always VIRAC2 — image↔catalog agreement is only meaningful
*within one run*.

## 3. Inter-module (PM-grade)
- NRCA↔NRCB residual mapped (reference-free overlap); flag `> 15 mas` (spurious PM).

## ⛔ 3b. The staged set is complete and from one generation (BLOCKING)

Both checks run in `stage_release.py` before anything is copied, and both show up in
a plain dry run (no `--stage` needed).

- **Every explicitly-listed src exists.** `nircam`/`miri` entries in `FIELDS` are
  curated by hand, so an absent one means the config is stale — usually because the
  m2 astrometry checkpoint renamed the product to `..._im0_badastrom.fits` (with a
  `.why.json` beside it) after correcting an offsets table. `discover_nircam` /
  `discover_miri` used to `continue` past a missing src, which staged a release
  short that band with nothing printed; they now collect it and `main` REFUSES
  (rc 2), naming the filter, the path, and the quarantined sibling. No override —
  the fix is to repoint the entry or re-drizzle.
- **One reduction generation per field.** `check_generation_span` reads `DATE` and
  `CRDS_CTX` from every staged science mosaic and reports, per instrument, a `DATE`
  span `> GENERATION_SPAN_DAYS` (7 d) or more than one `CRDS_CTX`. Report-only by
  default; `--refuse-mixed-generations` makes it rc 2. NIRCam and MIRI are compared
  separately (they are reduced in separate batches). v1.1's sickle set trips both
  legs: F210M 2026-04-19 / `jwst_1535.pmap` against four bands 2026-06-27 /
  `jwst_1537.pmap`.
- **One destreak generation per mosaic (BLOCKING).** `check_destreak_generation` reads
  each staged NIRCam science mosaic's `HDRTAB` `FILENAME` column, resolves those
  members beside the mosaic, and classifies each by its primary-header `DESTRKMD`
  (`submap` / `insitu` / absent = `legacy`, pre-#465). More than one generation in one
  mosaic REFUSES (rc 2) and is **not** gated behind `--refuse-mixed-generations`; no
  override. Members missing on disk are reported as unverified (count), not refused;
  MIRI/NIRISS mosaics and mosaics with no `HDRTAB` are skipped with a note. Brick 1182
  o004 (2026-09-01): NRCA `insitu`, NRCB `legacy`, left/right half median F200W 5.97 vs
  2.13 MJy/sr, F444W 15.25 vs 4.15.

## 4. Catalog provenance
- Release uses the current complete vetted products
  (`*_resbgsub_m7_dao_basic_vetted`), **not** the stale `*_LOCKED_*` per-filter catalogs
  (`best_dao_basic()` — the catalog-selection helper in **brick-jwst-2221**, absent from this repo — can
  return a stale LOCKED file that is ~1.9″/21″ off).

### The `oksep` quality-cut table carries the field's own proposal number

`oksep` is a hand-written label from program **2221**: a source's detections in
different exposures sit close enough together to call it one real star.  The
filtered table it names is written per field, and its suffix carries that
field's own registered proposal(s) --
`merge_catalogs._qualcuts_oksep_suffix()` builds `_qualcuts_oksep1905` for wd1 <!-- noqa: qualcuts-token -->
and `_qualcuts_oksep6151` for w51.  Fields that include program 2221 (brick, <!-- noqa: qualcuts-token -->
cloudc) keep the bare `2221` token so their existing catalogs are not renamed.

Two consequences for a release:

- Never match one program's token literally.  `stage_release.py` matches
  `QUALCUTS_RE`, and its catalog loops `continue` on a non-match, so a literal
  drops another field's quality-filtered table from the release **silently**.
  A grep-guard test (`jwst_gc_pipeline/tests/test_no_hardcoded_qualcuts_token.py`)
  fails CI on a new literal.
- 11 fields with no connection to program 2221 (arches, cloudef, gc2211,
  quintuplet, sgra, sgrb2, sgrc, sickle, w51, ...) still hold
  `_qualcuts_oksep2221` catalogs written before the suffix was per-field.  They <!-- noqa: qualcuts-token -->
  are mislabelled, not corrupt.  Check which token a field's staged table
  carries before quoting the program in release notes.

### gc-treasury ships its catalog separately, via `--joint-catalog`

10678 has a cross-band merge per tile but none field-wide, so its catalogs are the
single all-tile table built by `jwst_gc_pipeline.cmz.treasury_joint_catalog` plus
the per-tile m8 table of every tile that build read (taken from the same
directory, hardlinked when on the same filesystem). With `--tile-kind m7_oksep`
(the default) the joint build reads each tile's quality-cut m7 table and the m8
tables are unfiltered; with `--tile-kind m8_dedup` it reads, and the release
ships, the same de-duplicated m8 tables. Both are staged together with
`stage_release.py --field gc-treasury --joint-catalog` (on its own, before or after
`--exposures-only`; gc-treasury ships no mosaic). `stage_joint_catalog` picks the
newest build under `joint_catalog_root` unless `--joint-catalog-dir` names one, and
refuses (exit 2) — writing nothing — when the build's own provenance
(`*.prov.json`) shows an unresolved overlap-gate failure, a build that is not (or
only partly) roll-corrected, or an empty table, and when any tile lacks an m8
table or its m8 table's roll correction or `GCTAG` differs from the tile the build
read. A recorded `gate_override` reason in the provenance is the only way an
overlap failure may still ship; check for it, and for `MANIFEST.json`'s
`joint_catalog.gate_override`, before trusting a "staged cleanly" run.
It also runs the frozen-stage astrometry checkpoint gate (issue #1236),
`check_astrometry_checkpoints.py --field gc-treasury --scan --observations <the
field's release observations> --shipped-stages m7,m8`, and refuses on any non-zero
exit, exactly as the full path does. The override is the same two-factor
`--allow-registration-fail` AND `ALLOW_REGISTRATION_FAIL=1`; an overridden run is
recorded as `joint_catalog.checkpoint_gate.result = "overridden"` in `MANIFEST.json`
and stated in the README.

The joint build also writes the `halo_ring_<band>` flag (F212N, F480M; first
diffraction ring of a replaced saturated star, a flag and not a cut), computed
from each tile's full table. Its rule, FWHM table sha1, counts and validation
numbers are in the build's `.prov.json` (`halo_ring`). Staging copies that block
into `MANIFEST.json` (`joint_catalog.halo_ring`) and the README. A build made
before the flag existed has no such block, and its README says nothing about
the flag. Before you trust a release that is meant to carry the flag, check that
`joint_catalog.halo_ring` is not `null`. The per-tile m8 tables do not carry the
flag.

The flag's FWHM table comes from `build_joint_catalog(fwhm_basepath=...)`, whose
default `TREASURY_BASEPATH` is the production field tree
`/orange/adamginsburg/jwst/gc-treasury`, not the tree of `--input-dir`. The
build reads `/orange/adamginsburg/jwst/gc-treasury/reduction/fwhm_table.ecsv` if
that file exists and the packaged `jwst_gc_pipeline/reduction/fwhm_table.ecsv`
otherwise. There is no `--fwhm-basepath` command-line option, so a build run on
a bench or scratch tree from the command line ignores that tree's
`reduction/fwhm_table.ecsv`; to use it, call `build_joint_catalog` from Python
with `fwhm_basepath` set. Check `halo_ring.fwhm_table.path` and `.sha1` in the
build's `.prov.json` before staging.

The `one_frame_ghost_<band>` flag (F212N, F480M; a source fitted in one exposure
only, by a fit that drifted or sits at the detector edge) and the four columns
behind it are written only when the build is run with `--one-frame-ghosts`. The
build then reads the per-exposure catalogs that each tile table lists in its
header, so keep them until the joint build is done: it stops if one is missing or
was rewritten after the merge. The rule, the counts and the test numbers are in
the build's `.prov.json` (`one_frame_ghost`); staging copies that block into
`MANIFEST.json` (`joint_catalog.one_frame_ghost`) and the README. It is `null`
for a build without the option, and the README then says nothing about the flag.
Before you trust a release that is meant to carry the flag, check that it is not
`null`.

The shares of flagged rows that other tools list, quoted in the README, are the
constant `ONE_FRAME_GHOST_VALIDATION` in
`jwst_gc_pipeline/cmz/treasury_joint_catalog.py`; no build measures them. They
belong to the tables named in its `tables` entry (now: the 2026 December
`m8_dedup` tables). Before the joint build of a release made from other tables,
measure them again on the release's tile tables, with the peppar, CrowdPhot and
jwst1pass joint catalogs of the release, and update the constant (`tables`,
`tiles`, `by_mag`, `not_listed`, `listed`):

```
python -m jwst_gc_pipeline.cmz.one_frame_ghost_shares \
    --input-dir <directory of the m8_dedup tile tables> \
    --obsids 065,066,071,072,073,086,112 \
    --peppar <peppar joint>.parquet --crowdphot <crowdphot joint>.parquet \
    --jwst1pass <jwst1pass joint>.fits
```

It only reads, and took 9 GB and 4 to 12 minutes for these seven tiles (run it
as a batch job). Without `--input-dir` it reads the production catalogs; the
printed `inputs` list the files it used. It stops when a catalog is more than
50 mas from a tile, that is on another frame. It also prints, per tile and band, the share of tested rows that
have a fit in the per-exposure catalogs (`matched_share`). The script and the
build stop where it is below `one_frame_ghosts.MIN_MATCHED_FRACTION`. The limit
catches per-exposure catalogs of a different reduction, but not those of a rerun
with nearly the same fits. Against a rerun, the script and the build refuse a
listed catalog that is newer than the table merged from it.

Each tile records how it carries the field roll (`roll_source` in the provenance):

- `catalog` — positions rotated after fitting (`ROLLCCAT`/`ROLLCTAB`). The gate
  compares the table version's angle with the current `roll_corrections.csv`.
- `frame` — the catalogs were fit on frames whose image WCS already carried the
  roll. The build verifies this from files (tile header's per-exposure inputs →
  each per-exposure catalog's `ROLLCORR`/`ROLLARC` → its frame;
  `cmz/frame_roll_lineage.py`), and the gate compares the recorded angle with the
  current table. Such a tile must not also carry `ROLLCTAB`.

## 5. Versioning & provenance
- MANIFEST per-file version bumped; webpage version column updated.
- `exposures/` (the detector frames behind each mosaic; on by default,
  `--no-exposures` to omit) must be **FROZEN COPIES** in a release: stage with
  `--copy-exposures` (implied by `--copy`; also accepted by `--exposures-only`).
  Each frame is copied, verified against its source's SHA-256 as it is copied,
  and listed in `CHECKSUMS.sha256`; free space is checked first, with 2% of the
  filesystem kept in reserve (gc-treasury's frame set is ~470 GB). Without the
  flag the frames are HARDLINKS, which are not frozen: the pipeline rewrites
  some frames in place (`shutil.copy` onto the existing crf, `fits.open(mode=
  'update')`), and a hardlink shares that inode — gc-treasury v1.9 had 3680 of
  4040 linked frames rewritten after staging, v1.8 1872 of 2178 (issue #1399).
  Linked frames are left out of `CHECKSUMS.sha256` for that reason.
  `MANIFEST.json` records the placement as `exposure_mode` (`copy`,
  `hardlink`, `symlink` or `mixed`) and per frame as `link_mode`. To check:
  - `exposure_mode` is `copy` for anything published. v1.8 and v1.9
    gc-treasury frames were linked and are already rewritten; this flag does
    not repair them.
  - A dangling link under `exposures/` (linked staging only) means the
    pipeline moved a frame; a dangling link under `images/` is a real defect,
    because that tree must be `--copy`. Audit both with
    `find <field> -type l ! -exec test -e {} \; -print`.
  - `EXPOSURE PROVENANCE:` lines at staging name mosaics whose input list
    could not be established, so their frames are not offered. The list is read
    from the mosaic's own `HDRTAB.FILENAME` — `resample` writes one row per
    input, which is the drizzle's own record of what it consumed; the
    `ASNTABLE` association is a fallback for a mosaic with no `HDRTAB`.
    (Inferring the inputs from the association plus a `_crf` twin was wrong for
    25 of 170 staged mosaics, because the pipeline REPLACES the `_cal` suffix
    where that construction appended to it.) The mosaic still ships — the line
    exists so a field quietly offering frames for 9 of its 10 bands is visible
    at staging time rather than from the page.
  - `link mode symlink` in `MANIFEST.json` or at staging means the field's data
    are on a different filesystem from the release root, where a hardlink is
    impossible (brick: `/blue` vs `/orange`). Those frames are
    Globus-transfer-only — the HTTPS data plane will not serve a symlink
    pointing out of the release tree — and the page and README say so. Audit a
    staged field with `stage_release.py --check-exposures --field <field>`,
    which also reports linked frames whose source has been rewritten since
    staging and frozen copies that are missing or the wrong size;
    `sha256sum -c CHECKSUMS.sha256` checks the copies' bytes.

## ⛔ 5b. HiPS layers current AND astrometrically correct (BLOCKING for 10678)

**Program 10678's release includes its HiPS layers.** They are part of the
deliverable, not a by-product of it:

    https://data.rc.ufl.edu/pub/adamginsburg/avm_images/jwst_gc_treasury_hips/
    https://starformation.astro.ufl.edu/avm_images/jwst_gc_treasury_hips/

Those are the SERVED copies, on the two hosts the viewers read
(`/orange/adamginsburg/web/public/avm_images/` behind data.rc, and
starformation's `htdocs/avm_images/`). Check them, and nothing else: the build
tree under `.../gc-treasury/pngs/` is not the deliverable and returns **401**
to anyone who follows it, so a gate written against it fails on a correct
deployment and passes on none. What a reader needs to confirm is what the
public can fetch, which is only ever the pair above.

### Current

`python scripts/monitoring/publish_hips_layers.py --dry-run` compares
`hips_release_date` in each `properties` against both destinations and says
what it would republish. "up to date" on both lines is the pass.

Builds happen and publishing does not: as of 2026-09-14 nothing in either
treasury cron path calls the publisher, so the served layers lag the builds by
hours as a steady state. Do not assume a fresh build is a fresh layer, and do
not read the build directory as evidence about what is served.

### Accurate — a separate question, and the one that bites

**Release date and tile count are LIVENESS checks. They say nothing about
position.** Both were green on 2026-09-14 while every treasury tile sat 1.26″
off the sky.

Two independent astrometric caveats apply to these layers. Fixing either does
nothing for the other, so check both:

1. **Source frame.** The treasury mosaics sit on the raw `assign_wcs` solution
   with no measured tie to VIRAC2/Gaia (item 1 above). Both viewers say so.
   This is a property of the input.
2. **Publishing chain.** `save_rgb` reverses both pixel axes (`flip=-1` then
   `ROTATE_180`) and `reproject` undoes only one, so a WCS-aware reader
   reconstructs a 180° rotation of the input — while the callers embedded the
   *unrotated* FITS WCS. pyavm's Scale+Rotation round-trip returns the negated
   CD on its own, so orientation and scale come out right and CRPIX is the only
   thing wrong: a pure translation of `|N + 1 - 2*CRPIX|` pixels per axis. The
   FITS were fine (~50 mas); the HiPS were not.

   Measured 2026-09-14 (avm-hips), current → corrected AVM: o112 NIRCam
   1.258″→0.000″, o127 NIRCam 1.255″→0.001″, o138 NIRCam 1.275″→0.031″,
   o127 MIRI 0.417″→0.002″, o138 MIRI 0.414″→0.002″. Sampling the *published*
   tiles gave 1.061″ (o127) and 1.055″ (o138), so it reached the served
   product. Fixed in `keflavich/jwst_scripts#11` (`avm_for_saved_png`);
   rebuild in progress as of 2026-09-14.

**The cheap check, and the limit on it.** Read `Spatial.ReferencePixel` from
the PNG's AVM and compare with the source FITS `CRPIX`:

* equal to `CRPIX` → raw form;
* equal to `NAXIS + 1 - CRPIX` → reflected form.

⚠ **This is only decisive for layers built through ONE known code path.** It
tells you which AVM *form* is embedded, not whether that form matches the PNG's
pixel orientation, and those are independent: a PNG whose pixels are rotated
180° *needs* the reflected reference pixel, one whose pixels are not rotated
needs the raw one, and both are correct.

It is valid for the **GC Treasury** layers, which all come from
`jwst_scripts/scripts/gc_treasury_rgb_images.py` with `flip=-1` and `ROTATE_180`, so the pixel
orientation is fixed and the reference pixel alone settles it. It is **not**
valid for the older CMZ layers, hand-built by many scripts over years. Using it
there produced a confident 105″ error report for SgrA MIRI that measurement
then disproved — both SgrA layers are correctly placed, written by different
paths, each internally consistent.

Run it over every PNG feeding a layer, not a sample: on 2026-09-14 the treasury
build directory was *mixed* (2 of 20 corrected), and on 2026-09-15 it still was
(NIRCam 14 corrected / 18 not; MIRI 14 / 20) because the 51-task fix array had
been queued ~19 h on `Priority` and never started. A mixed input set produces a
mosaic wrong in patches — and unlike a uniform offset, it cannot be corrected
by a single shift afterwards. `publish_hips_layers.py`'s verification
(properties parses, Norder3 present, tile count matches) catches none of this.

**The general test is a content comparison**: reproject the PNG through its
embedded AVM onto the source grid and cross-correlate. Two conditions on it,
both of which produced false clean results in practice:

* **Require a correlation floor.** A cutout on blank sky returns a tidy-looking
  `offset 0.033″` at `r = 0.00`. Below about `r = 0.35` there is no
  measurement, only a number. Report `r` beside every offset.
* **Place the cutout on the data, not the frame centre.** These mosaics are
  mostly empty — the SgrA grid is 12.4% valid — so a centre cutout is usually
  blank, which is how the floor above gets exercised.

For a release, prefer a measured offset with its correlation over any proxy.

### Complete — a third question, separate from both

A layer can be current, astrometrically correct, and still **missing tiles**: a
pointing whose L3 landed but whose RGB was never rendered simply is not in the
mosaic, and nothing in `properties` says so. Compare the layer's contents
against the registered observations rather than against its own last build.

Known gaps as of 2026-09-14 (avm-hips):

| layer | observed but never rendered |
|---|---|
| `jwst_gc_treasury_hips` (NIRCam) | o105, o106, o107 |
| `jwst_gc_treasury_miri_hips` | o106, o107, o108 |
| `jwst_gc_treasury_miri_bgmatch_hips` | o106–o109, o111–o113, o116–o118, o126 |

The NIRCam and plain-MIRI gaps are queued. The **bgmatch layer covers fewer
fields than the plain MIRI layer by construction** and will keep doing so:
background matching needs per-field offsets from `MIRI_MATCH_JSON`, and
extending it needs a `--miri-match` re-run that has not been authorised.

    offsets present: o127 o128 o129 o130 o131 o132 o133 o134 o135 o137 o138 o139
    offsets missing: o106 o107 o108 o109 o111 o112 o113 o116 o117 o118 o126

Treat bgmatch as a comparison layer, not as MIRI coverage.

**Until 2026-09-14 that gap did not present as a gap.** `miri_needs_build`
checked only that `MIRI_MATCH_JSON` existed, not that it carried an offset for
the field being built, while `build_miri_obs` raises for any field missing from
it. So all 11 uncovered fields reported "no MIRI png yet", were built, and
landed as FAILED entries on every hourly tick — a recurring build error rather
than missing input, which is the sort of thing that gets tuned out. They now
report `NOMATCH` and are excluded from both the build loop and the pending
report (`jwst_scripts#13`). A coverage gap that reports itself as a build
failure will not be found by looking at build failures.

### Five silent-failure mechanisms to know about

Each cost real time or coverage this week, and none of them raises anything.

1. **A held lock starves the inventory.** The builder takes `.auto.lock` so the
   cron cannot re-coadd mid-rebuild. `cmd_auto` hits the held lock, prints one
   line and returns **before the inventory loop runs** — so nothing is built and
   nothing is listed. The defect was never in `needs_build`, which would have
   answered correctly; it was that nothing called it. o105/o106/o107 sat
   unrendered for hours this way while a 4-hour rebuild held the lock.
   `cmd_auto` now names the lock holder and lists what an unblocked tick would
   build:

       another run holds the lock (263 min old); exiting
         .auto.lock says: 549716 avm-astrometry-rebuild 2026-09-14T13:35:57
         WAITING ON THE LOCK: 3 item(s)
           o105 NIRCam -- no RGB yet

   When `publish_hips_layers.py` meets a held lock it judges the holder in this
   order (#953). A lock line may end in `job=<SLURM job id>`; a listed job
   (`squeue`) keeps the lock up to 10 h, and a job that has left the queue
   releases it after a 10 min grace. A job listed only as queued or requeued
   (`PENDING`/`REQUEUED`), or our own job id with a holder pid that is not
   running on this host, no longer counts as the holder (#1534: scrontab reuses
   one job id across runs). A line with no job id, or an `squeue` that
   cannot answer, is judged by file age: `HIPS_LOCK_STALE_S`, default 10 h
   (the builder job's wall is 8 h). While it holds the lock the publisher
   touches the file every 5 min. It removes a lock it judged stale only while
   the file still holds the text it judged (a builder that claims the lock
   during the `squeue` call keeps its claim), and releases only a lock that
   still holds its own claim.

2. **A missing input reported as a build failure** — the `MIRI_MATCH_JSON` case
   above.

3. **A coadd inherits its first input's release date.** `coadd_hips` writes
   `reference_properties = all_properties[0]` verbatim, and new observations
   sort last, so a full rebuild advertises the date of its OLDEST member and
   reports "unchanged". On 2026-09-15 the corrected MIRI coadd — every field
   rebuilt, measured at 0.000″ — carried the date already published, and
   `publish_hips_layers.py` said "up to date" about a tree it had never
   copied. Fixed upstream by stamping the coadd (`jwst_scripts#14`);
   `publish_hips_layers.py --force` exists for the general case of a date that
   is wrong for any reason.

   Note the symmetry with the cron recoadd above: one puts a fresh date on
   stale content, the other a stale date on fresh content. **A date gate is
   blind in both directions**, which is why the accuracy check is a measured
   offset and not a timestamp.

   Stamping a layer changes no tiles, but the SERVED copy keeps advertising
   the old date until it is republished — so stamp, then publish, or the fix
   stops one hop short of the reader.

   ⚠ **Do not generalise this to "rebuilt HiPS keep stale dates".** It is
   specific to `coadd_hips`. A layer built directly through
   `reproject_to_hips` — the catalogue-derived overlays, for instance — writes
   fresh properties and advances its date correctly (verified 2026-09-15:
   overlays rebuilt to `11:09Z` unprompted while the coadd needed stamping).
   The wrong generalisation sends the next person looking in the wrong place.

   **A shrinking selection over a growing sample is not necessarily a bug.**
   The same rebuild took matched sources 805,136 → 813,659 while the
   ultra-red count went 333 → 330. Better-vetted inputs drop marginal
   detections, and an extreme-colour cut is exactly where mismatches
   concentrate, so the tail should shrink slightly as the catalogue improves.
   Say so in the release note; "sample grew, selection shrank" reads as a
   defect otherwise.

4. **An optimisation that is "obviously harmless" to a measurement feeding a
   correction.** Block-averaging frames 8× before measuring pairwise
   background offsets looked free — a background offset is large-scale and
   should survive binning — and produced plausible numbers. Validated against
   unbinned values from the same code, it shifted every pair by about **−0.6,
   the same size as the offsets being solved for**, and would have corrupted
   every tile's correction while reading as a 64× speedup.

   The cause is **unconfirmed** and deliberately recorded as such: footprint
   edges via `np.nanmean` over partly-blank blocks was disproved by strict NaN
   propagation, and a noise/sigma-clipping explanation is plausible and
   untested. A recorded guess is how the next person gets misled. What IS
   established: the harness reproduces unbinned values at factor 1 to −0.0000,
   so the bias is a property of the binning and not of the validation.

   `BG_MATCH_BIN = 1`, with the measured pairs in the comment and an
   instruction not to re-enable without re-running that comparison.

   **Shipped in `keflavich/jwst_scripts` main (via #17), NOT in the checkout
   the cron runs.** Verified 2026-09-15: `origin/main` carries
   `BG_MATCH_BIN = 1` at line 548, four occurrences; the deployed
   `/orange/adamginsburg/jwst/jwst_scripts/` sits at an older merge and its
   copy of the script contains the name zero times, while
   `30 * * * * .../jwst_scripts/scripts/gc_treasury_cron.sh` runs from that
   checkout every hour. The guard exists and the running deployment does not
   have it; pulling that checkout is what closes the gap. Check the deployed
   file rather than the repo before relying on this. The
   transferable rule: **any shortcut in a measurement that feeds a correction
   needs comparison against unshortcut values before it ships**, and the
   comparison has to be checked against itself at the identity setting.

5. **A rebuild that is not queued but stalled, with nothing saying so.** A job
   behind a few hundred of the same user's own jobs in a burst QOS does not
   start, and `Reason=Priority` reads identically at minute one and at hour
   nineteen. The 51-task treasury AVM fix sat 19 h that way while
   `hpg-default` had 111 idle nodes.

   The cause is backfill scope, not load: `SchedulerParameters` carries
   `bf_max_job_user=100`, backfill only tests a user's first 100 jobs, and
   these ranked 111–115 behind 348 of the same account's pending jobs. **The
   distinguishing check is rank versus `bf_max_job_user`** (`sprio` plus
   `scontrol show config | grep bf_max_job_user`), not elapsed pending time.

   Resubmitting makes it worse — priority here is largely age, so a new
   submission restarts at zero. The ways out are to clear or hold enough of the
   user's own pending jobs to bring the rebuild inside the window, to run the
   work outside SLURM where it is small enough (the MIRI layers are 10 s each;
   the NIRCam ones ~63 min single-core, which is not), or a QOS decision, which
   belongs to the account owner.

   For a release this matters because "the fix is queued" and "the fix is not
   going to run" look the same from the outside, and only the second one means
   the shipped layer stays wrong.

### When the default rendering flavour changes

A layer can be current, correct and complete and still look wrong to someone
who knew the previous one. `jwst_gc_treasury_vminmax_hips` renders every image
with **one fixed pair of cuts, `vmin = -0.5`, `vmax = 100 MJy/sr`**, rather than
per-image percentiles, so brightness is comparable between tiles — which is the
point of it, and why it becomes the default.

`vmax` sits **below the 99th percentile in both filters**: about **3.4% of
F480M and 1.5% of F212N pixels saturate**. That is intended and was approved on
the numbers, not an oversight. It does mean the default layer clips bright
regions harder than the percentile layer it replaces, so **say so in the
release note** — otherwise the first person to compare them reports it as a
regression, and the second one "fixes" it.

Keep the percentile layer published alongside rather than replacing it: it is
the comparison that makes the clipping legible.

Switching the default is **three** changes, not one, and doing only the first
adds a layer nobody selects:

1. `field_overview.SURVEYS` — the release index's survey list;
2. `skyview.SURVEYS` — the monitor's background list;
3. the monitor's default-background constant, which pins a layer **by name**.

### Ownership

The treasury HiPS builds belong to the **avm-hips** session; it publishes them
after verifying served tiles against the source mosaics. Do not publish these
layers from the release side, and do not re-coadd them while a rebuild array is
running — a re-coadd mid-array mixes corrected and uncorrected inputs.

Auto-publishing on an mtime gate is **not** wired in, deliberately: it would
have shipped the 1.26″-off tree automatically the day the bug was found. The
duplicated treasury cron (`0 * * * *` building directly, `30 * * * *` running
the wrapper, two interpreters) wants reconciling before anything else is hung
off it.

---

## 6. Publishing the site (do not hand-write the rsync)
- Deploy with `scripts/release/deploy_site.sh` (`--dry-run` first). The docroot
  `htdocs/jwst-gc/` is shared: the release pages are ours, `monitor/` belongs to
  `scripts/monitoring/deploy_monitor.sh` and is **not** in `releases/site/`, so a
  bare `rsync --delete releases/site/ …/htdocs/jwst-gc/` deletes the 194 MB
  monitor tree. It did, on 2026-08-06 — the monitor URL 404'd for five hours.
  The script protects that tree and fails (exit 4) if it is gone afterwards.
- After deploying, `https://starformation.astro.ufl.edu/jwst-gc/monitor/` still
  returns 200.

---
*Add this same inter-frame overlap item to the per-observation QA issue template
(`JWST-GC/data-qa`).*

## 0c. Position-vs-brightness systematics (BLOCKING for pointing-reference catalogs)

A catalog used as a pointing (NIRSpec MSA/TA) reference must show **no
systematic variation of position with source brightness** — saturation-core
centroid bias, satstar wing-fit substitution, and nonlinearity all imprint
exactly such a trend, and the bulk reference tie (dominated by faint stars)
cannot see it.  Run
`scripts/reduction/run_astrometry_checkpoint.py --brightness <catalog> --refcat <refcat>`:
no magnitude bin's mean residual above tolerance (default 5 mas, significance-
gated), no significant mas/mag slope.

## 0d. Photometric continuity (BLOCKING, certified on the SCIENCE subset)

`stage_release.check_photometric_continuity` gates the shipped combined merged
catalog on (a) saturation-boundary continuity (`CONTINUITY_PAIRS`) and (b)
degenerate-pair color flatness (`DEGENERATE_PAIRS`: F405N-F410M, F182M-F187N),
floor `CONTINUITY_TOL_MAG = 0.10` mag.

**Flatness is certified on the SCIENCE subset** (`degenerate_pair_flatness(...,
science_only=True)`): the rows a user analyses after cutting every saturation
flag (`is_saturated`, `replaced_saturated`, `forced_filled`, either band), and
only over bins BRIGHTER than the 40th percentile of the reference-band magnitude
(where a suppression strip lives). The recovered / deep-core satstar rows stay in
the released table under their flags but are NOT required to be color-flat — some
carry a recovered-satstar color bias the flags exist to signal. The gate logs the
flag-inclusive drift too, so a regressing satstar flux scale stays visible.

**No per-pair exemption. Both flatness pairs hard-block, at `min_n=200`.** The
worst per-bin deviation is measured only over bins holding ≥200 stars
(`DEGENERATE_FLATNESS_MIN_N`), so a sparse saturation-onset bin cannot decide the
release. On Brick 2026-08 m8:
- **F405N-F410M** — raw science metric is 0.386, but that is an **n=33** bin at
  F410M=12.75 (and an n=184 bin at 13.0, dev 0.246). At `min_n=200` the worst
  qualifying bin is F410M=14.25 (**n=1418, dev 0.083**) → **passes** (<0.10,
  margin ~17%). Every bin with n≥800 has |dev| ≤ **0.083**.
- **F182M-F187N** — science metric **0.049** ("~0.05"); flag-inclusive **0.227**,
  logged not gated (the recovered-satstar color offset that `science_only` cuts).

The flag-inclusive figures the gate logs (**F405N-F410M 0.333, F182M-F187N 0.227**)
are computed at the DEFAULT `min_n`, not `min_n=200`: they are a satstar
flux-scale diagnostic, and such an offset lives in exactly the sparse bins
`min_n=200` suppresses, so measuring them at 200 would hide what they exist to
show (W51 m8: F405N-F410M flag-inclusive is 2.01 at the default min_n, 0.01 at
200). These match the numbers `scripts/analysis/regenerate_satstar_cmds.py`
annotates the published CMDs with.

The 2026-07-11 suppression-strip guard (`test_suppression_strip_refused`) still
fails at 0.352 because its strip bins hold ~800 stars, so `min_n=200` suppresses
the sparse onset bin without whitelisting a real, well-populated strip in either
pair. The gate never prints "ok" for a population it declined to measure: if the
science subset is too small to measure at `min_n=200` (nan), the pair fails
`NOT-CERTIFIED` unless the flag-inclusive metric is itself measurable AND clean —
so a small catalog carrying a real strip (both metrics nan) still **blocks**
rather than slipping through the raised floor.

**Saturation-BOUNDARY continuity is a SEPARATE gate.** `CONTINUITY_PAIRS` runs
`saturation_continuity(cat, band_sat='f410m', band_ref='f405n')` (band_sat = the
`replaced_saturated` band, band_ref = the reference binned in `mag_ref`) =
**0.170 mag (C1-boundary-jump)** on Brick m8: the recovered-F410M-satstar rows sit
~0.17 mag off the unflagged locus in the two bright transition bins **F405N
12.0–13.0** (n_sat≈38, jumps −0.170 / −0.154). This is the same recovered-satstar
color bias seen in F182M-F187N flatness, but the boundary metric measures the
satstar↔normal transition and therefore CANNOT exclude the satstar rows;
`science_only` does not apply to it. (The 0.04 mag figure is the reverse argument
order `saturation_continuity(band_sat='f405n', band_ref='f410m')`, which the gate
does not evaluate — do not quote it as a pass.)

**Known limit (`CONTINUITY_BOUNDARY_KNOWN_LIMITS` — WARN, four-way scoped, not
whole-pair).** The 0.170 is an observation-design floor: a NIRCam-LONG field read
out at **NGROUPS≤2 (BRIGHT2)** cannot recover the deepest saturated cores (railed
at group 0), so the recovered F410M–F405N color carries an irreducible residual
in the saturation-onset bins. The gate WARNs instead of blocking **only** when all
four hold, else it FAILS:
1. the pair is F410M–F405N (the only entry);
2. the metric kind is `C1-boundary-jump` (the railed-core mechanism); a
   `C2-locus-offset` — a different defect — blocks;
3. the field's F410M readout is NGROUPS≤2, taken as the **deepest** readout across
   the shipped science mosaics, **read at gate time** (fail-closed if the
   mosaic/NGROUPS is unreadable or absent);
4. the jump is below **0.25 mag** — a hard-coded ceiling (deliberately NOT
   env-overridable: a single env knob would be a one-factor waiver of a blocking
   gate), set just above the measured 0.170 floor so a regression that worsens the
   jump (~0.30) still blocks.

The waiver (pair, metric, kind, NGROUPS, ceiling, reason) is recorded on the
catalog item and therefore in **MANIFEST.json** (per-catalog `continuity_waivers`
plus a top-level `continuity_gate: "waived"`), and `write_readme` emits a
plain-text "Known photometric limitations" section — so a shipped catalog carries
a durable record that the boundary gate was waived, not only a log line.

Measured (2026-08), and what actually stops each field:

| field | metric | kind | NGROUPS | verdict |
|---|---|---|---|---|
| brick | 0.170 | C1 | 2 | **WARN** (gate green) |
| w51 | 0.577 | C1 | 5 | FAIL — condition 3 (not the railed regime) |
| cloudc | 2.841 | C1 | **None** | FAIL — condition 3 (F410M mosaic quarantined `_i2d_im0_badastrom`, no shippable readout → fail-closed) |

Note this is **not** a demonstration that "every condition is needed" on real data:
today only the NGROUPS check separates the three fields, and cloudc is stopped by
the **missing-mosaic fail-closed** path, not the ceiling. The `C1`-kind guard and
the 0.25 ceiling (condition 4) cover failure modes the current fields do not
contain — they are exercised by the synthetic tests (a `C2-locus-offset`, a gross
0.8-mag break, a 0.30-mag regression). Stated plainly: this is a hypothesis-driven
guard set, not a set each validated against a real counter-example.

This is **PROVISIONAL**. The NGROUPS→railed-core direction is a *hypothesis the
current data cannot test* — n=3 confounded fields, and the one NGROUPS>2 field that
measures the pair (w51, 0.577) is 3.4× worse than brick's 0.170, while brick's own
F182M–F187N sits at 0.043 under the same BRIGHT2 readout. The exit path is a
per-row `railed_at_group0` flag from the reduction, which would let the boundary be
certified on the recoverable population and retire this entry. Remove the entry
once the recovered deep-core flux scale is fixed. The biased rows stay in the
catalog under `replaced_saturated` for anyone who cuts them.
