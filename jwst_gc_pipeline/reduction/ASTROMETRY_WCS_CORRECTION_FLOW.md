# Astrometric WCS correction flow — which files get corrected, and how

**Audience:** anyone (human or agent) modifying the NIRCam reduction/alignment.
**Why this exists:** to keep an unambiguous, reproducible path from the archive
L2 products (`*_cal.fits`) to the final mosaics and catalogs, and to prevent
**double-correction** of the astrometric WCS.

Implemented in:
- `PipelineRerunNIRCAM-LONG.py` — `fix_alignment()` (per-exposure), Image3 call.
- `alignment_config.py` — the per-field registry: which reference frame and which
  shift source each `(proposal, observation)` uses (NIRCam, and MIRI since
  #832; NIRISS not yet — see SCOPE below).
- `unified_alignment.py` — `resolve_shift()` resolves that declaration for one
  exposure; the single code path all NIRCam fields take.
- `photometry/merge_catalogs.py` — `shift_individual_catalog()` (catalog side).

> **Retired 2026-07-11:** the post-resample mosaic realign (`realign_to_catalog` /
> `realign_to_vvv` → `*_realigned-to-refcat.fits` / `*_realigned-to-vvv.fits` +
> `sync_gwcs_to_fits_wcs`) is **gone**. On the dense-refcat GC fields it was a
> guarded no-op (OLCRVAL = none, i.e. a byte-identical ~5 GB copy of `_i2d`), and
> `scripts/release/stage_release.py` publishes `_i2d.fits` as the release
> deliverable. The astrometric solution now has **exactly one** authoring point —
> per-exposure `fix_alignment` — and the `_i2d` mosaic is correct *by construction*.
> The `realign_to_catalog` / `realign_to_vvv` functions remain as `NotImplementedError`
> stubs so any stale caller fails loudly.

---

## ⛔ FORBIDDEN: dense-nearest-neighbour-median astrometry

**Never compute or apply an astrometric offset as the MEDIAN (or mean) of
nearest-neighbour matches (`match_to_catalog_sky` / `search_around_sky`) against a
DENSE reference catalog (VIRAC2 / VVV / GNS, median NN spacing ≲ 3").** When the
true shift exceeds the reference's nearest-neighbour spacing, NN pairs the WRONG
star and the median **collapses toward ~0** (or a spurious value). It fabricates
false agreement and has repeatedly fooled *validation* of the GC fields (a
NN-median check "confirms 0.00 fine" on a frame that is really off). The
brick-1182 v001 ~20" error came from an offsets-table CURATION collapse (see the
brick-1182 note) — the same class of silent false-agreement failure.

This is now enforced in code:
`jwst_gc_pipeline.photometry.measure_offsets.assert_sparse_reference_for_nn_median`
**raises `DenseNNMedianAstrometryError`** on a dense reference. It guards
`measure_offsets`, `bootstrap_reference_catalog`,
`combine_singleframe(realign=True)`, and the `generate_offsets_table` validation.
(The former `realign_to_catalog` guard-site was retired with the realign step.)

**Use instead:**
- **2D offset-histogram stacking** — histogram *all* pairwise offsets within ~3",
  take the peak (robust no matter how large the shift). Public helper:
  `jwst_gc_pipeline.photometry.astrometry_offsets.measure_offset` (and
  `measure_offset_grid` for the mandatory per-tile map). See also
  `scripts/reduction/astrometry_audit.py::xcorr` and
  `scripts/miri_reduction/apply_measured_miri_wcs_offsets.py::refine_offset`.
- **a SPARSE reference** — the Gaia-only subset (`source == b'GaiaDR3'`, medNN
  ~5.7"), never the full dense catalog.

**Sign-off requires a PER-TILE map.** A half-mosaic can be grossly SHIFTED while
the field-average reads ~0 (brick-1182 visit-001: a clean ~20" rigid step across the
y=0.5 seam). Always map the offset PER TILE
(`measure_offset_grid`, `registration_failsafes.py`) and require per-tile peak
contrast ≳ 5 everywhere.

A grep-guard test (`jwst_gc_pipeline/photometry/tests/test_no_adhoc_nn_median_astrometry.py`)
fails CI if a new file pairs a NN match with a median/mean — do not write ad-hoc
`match_to_catalog_sky(...).median()`; call `measure_offset` instead.

---

## TL;DR — where astrometric corrections live

| Product (role) | Gets a WCS correction? | Mechanism | Idempotent? |
|---|---|---|---|
| `*_cal.fits` (archive L2b, per-exposure) | **No** — never modified in place | — | (immutable input) |
| `*_destreak*.fits` / `*_align.fits` (per-exposure working copy) | **Yes — GWCS** | `fix_alignment()` → `jwst.tweakreg.utils.adjust_wcs` | **Yes** (`RAOFFSET` header guard) |
| `*_crf.fits` (CR-flagged per-exposure, from Image3) | inherits the corrected GWCS | (produced by Image3 from the corrected input) | n/a |
| `*_i2d.fits` (resampled mosaic — **final image deliverable**) | inherits | resample of the corrected exposures | (pristine) |
| per-frame catalogs (`*_daophot_basic.fits`; m3..m7 `*_daophot_basic_lbl<label>.fits`) | use the corrected crf GWCS | (read crf GWCS) | n/a |
| merged catalog | **Yes — table-space** | `shift_individual_catalog()`: `final = centroid − RAOFFSET_meta + dra_table` | re-derivable from any offsets table |
| merged catalog, m3+ merges (opt-in, `ASTROM_MERGE_M2_REGISTRATION=1`) | **Yes — catalog-only relative registration** | `m2_registration.py::apply_m2_registration`: each per-frame catalog + its m2-recorded vs-consensus offset (sub-floor, certified, baked offset unchanged since m2) | re-derivable from the m2 record; frame unchanged (median ~0) |

**The astrometric solution now has exactly ONE authoring point:**
1. **Per-exposure** (`fix_alignment` → `adjust_wcs`): the science-bearing tie.
   Catalogs (on crf) and the `_i2d` mosaic both inherit it. The post-resample
   mosaic realign was retired 2026-07-11 (see the note at the top).

---

## The reproducible path (per-exposure → final)

```
archive  jw…_cal.fits                          (MAST L2b; assign_wcs GWCS; NEVER edited in place)
   │  destreak()  →  jw…_destreak_oNNN.fits     (working copy)
   │  fix_alignment(...)                        (per-exposure GWCS shift via adjust_wcs;
   │                                             shift resolved by unified_alignment.resolve_shift
   │                                             from the alignment_config.py declaration
   │                                             (locked / consensus table, or recorded bulk);
   │                                             writes RAOFFSET/DEOFFSET + OLCRVAL → IDEMPOTENT)
   ▼
Image3Pipeline.call(..., tweakreg skip=True)    (TweakRegStep is SKIPPED — see note)
   ├─►  jw…-<filt>-merged_crf.fits  (per-exposure, CR-flagged, corrected GWCS)  ──► CATALOGS (crf-space)
   └─►  jw…-<filt>-merged_i2d.fits  (resampled mosaic, corrected GWCS; pristine)  ← FINAL IMAGE DELIVERABLE
```

**TweakRegStep is intentionally skipped** (`tweakreg_parameters['skip'] = True`).
All absolute alignment comes from our `fix_alignment` (per-exposure). Do not
re-enable TweakReg, or you will double-correct.

---

## One correction stage, and why no double-correction

- `fix_alignment` ties **each exposure** to the reference using the per-frame
  offsets table (relative frame-to-frame + bulk). It is **idempotent**: the first
  thing it does is check for a `RAOFFSET` keyword and bail if present
  (`align_to_catalogs.py` / `PipelineRerun … fix_alignment`, the `if 'RAOFFSET' in header` guard).
  Re-running the pipeline therefore applies the shift exactly once.
- Because the tie is baked into every exposure's GWCS **before** Image3, both the
  `_crf` (→ catalogs) and the resampled `_i2d` mosaic inherit it. The mosaic is
  correct *by construction*: the single per-exposure shift is the only one it
  ever receives (the old `realign_to_catalog` step was retired 2026-07-11).
- Catalogs read the crf GWCS and re-express the tie in table space:
  `shift_individual_catalog` does `centroid − RAOFFSET_meta + dra_table`,
  i.e. it *removes* the GWCS-baked `RAOFFSET` and re-applies the current offsets
  table value. This makes the catalog frame re-derivable from any offsets table
  by a table edit alone, and keeps catalog ↔ mosaic ties consistent
  (both ultimately trace to the same offsets table + refcat).

**Single rule to avoid double-correction:** the astrometry is corrected at *exactly
one* place — per-exposure `fix_alignment`. Never add a post-resample mosaic
corrector, and never edit `_cal.fits` or `_i2d.fits` in place.

**The one catalog-side exception (2026-10-08, opt-in via
`ASTROM_MERGE_M2_REGISTRATION=1`):** the m3+ per-filter merges can register each per-frame catalog onto its visit consensus with the offset the m2
checkpoint recorded for it.  These are the sub-floor per-exposure offsets that
m2 measures and leaves in the frames.  The absolute tie and every correction m2
acts on still go through `fix_alignment` alone.  This is a relative
registration in the consensus frame, and it applies only while the frame's baked
`RAOFFSET` matches what m2 measured.  The merged catalog then differs from the
`_i2d` mosaic by those sub-floor offsets (sgrb2 F212N: median 1.8, max 4.1 mas).
See "Merge-time registration" in `../photometry/ASTROMETRY_CHECKPOINTS.md`.
`scripts/reduction/m2_offsets_writeback.py` closes most of that gap through the
authoring point above: it writes the module-common part of those offsets into
the locked offsets table, and the next regeneration from `_cal` bakes it into
the frames and mosaics.  The per-detector remainder (#697) stays catalog-side.

**Verification ladder (2026-07-12):** cataloging re-verifies this tie at every
merge stage — visit-consensus per-exposure checks (2 mas), frozen-solution
checks at m3–m6, and a cross-filter gate at the m7 merge.  A verified
misalignment is corrected HERE (offsets table + regenerate from `_cal`; the im0
mosaics are stale-tagged `*_im0_badastrom.fits`), never anywhere else.  See
`../photometry/ASTROMETRY_CHECKPOINTS.md`.  `fix_alignment` stamps `APROV*`
provenance cards (stage, method, applied shift, references, table) next to
`RAOFFSET/DEOFFSET` at apply time.

---

## Tooling: use STScI tools

- **Per-exposure GWCS shifts MUST use `jwst.tweakreg.utils.adjust_wcs`.** It applies
  the shift on the `v2v3`/tangent frame of a *calibrated* (`_cal`/`_tweakreg`/`_skymatch`)
  GWCS — the supported, correct path. `fix_alignment` already does this. Do **not**
  hand-edit `crval`/`pc` of a per-exposure GWCS.

- **The whole astrometric tie is applied at the `_cal`/per-exposure level** (via
  `adjust_wcs` in `fix_alignment`), so the resampled i2d is correct *by
  construction* and the i2d and catalogs share a single tie mechanism. This is
  also the only supported option: `adjust_wcs`'s own docstring states it is
  *"not designed to handle … GWCS of resampled images"*, and STScI ships no
  sanctioned resampled-WCS shifter. Any residual rigid mosaic zero-point must be
  absorbed into the per-exposure offsets table, never re-introduced as a
  mosaic-level GWCS edit.

---

## ⛔ The GWCS is authoritative; the FITS/SIP header is a fitted approximation

Every detector-frame product carries **two** WCS representations:

| representation | where | status |
|---|---|---|
| **GWCS** (ASDF extension, `model.meta.wcs`) | `_cal`, `_destreak`, `_align`, `_crf` | **authoritative** — the full SIAF distortion + velocity aberration + projection chain |
| FITS `RA---TAN-SIP` (SCI header) | same files | a *fitted low-order polynomial approximation* of the GWCS, for plain-`astropy.wcs` consumers (DS9/CARTA, `reproject`) |

SIP is a polynomial fit to the JWST distortion and cannot reproduce it exactly.
**Read the GWCS for anything
astrometric.** The SIP header exists for display and for external tools, and its
fidelity depends on how it was fitted.

### The 0.25 px default trap (found 2026-07-29)

`gwcs.WCS.to_fits()` / `to_fits_sip()` default to `max_pix_error=0.25` **pixels**.
STScI's `jwst.assign_wcs.util.update_fits_wcsinfo` uses `0.01`. Every place the
pipeline re-stamped a corrected GWCS with a bare `header.update(ww.to_fits()[0])`
therefore *replaced the delivered fit with one an order of magnitude worse*:

| product | `A_ORDER` | median | max FITS-vs-GWCS |
|---|---|---|---|
| brick F182M nrca1 `_cal` (MAST, 0.01 px) | 4 | 0.17 mas | 0.49 mas |
| brick F182M nrca1 `_destreak`/`_crf` | 3 | 0.83 mas | **5.5 mas** |
| brick F410M nrcalong `_crf` | 3 | 0.63 mas | **6.6 mas** |
| sickle F770W `_align`/`_crf` (MIRI) | 3 | 1.22 mas | **8.4 mas** |
| same GWCS refit at `max_pix_error=0.01` | 4–5 | 0.000 mas | 0.000 mas |

That 5–8 mas is *position-dependent* and differs per **detector** (in the
2026-07-30 measurement for the astrometry paper: max 4.38 mas between two
detectors at fixed filter, max 0.70 mas between two filters on the same
detector), so a bulk tie leaves it in place: it injects spurious structure
exactly where the astrometric gates look (2 mas m2 per-exposure consensus, 5 mas
m7 cross-filter, 30 mas inter-frame overlap).

Two further defects of the bare update, both now fixed:

1. `Header.update` **merges**. A degree-3 fit written over a delivered degree-4
   header leaves orphan `A_0_4`/`A_1_3`/`A_2_2`/`A_3_1`/`A_4_0` cards that
   contradict the written `A_ORDER=3`. Present on **nearly** every
   `_destreak.fits` in the archive (55 of 60 sampled from the 7,012 on disk).
   **These orphans are inert in astropy** — astropy sizes the SIP matrix from
   `A_ORDER` and reads only terms up to it (deleting all ten changes positions
   by 0.000000 mas). The entire 5–8 mas is attributable to `max_pix_error`
   alone. The orphans are stripped anyway, because a self-contradicting header
   is a trap for any reader that infers the order from the cards present, and
   for non-astropy consumers.
2. The written FITS WCS went unverified against the GWCS.
   `check_wcs` compared only the array **centre**, which agrees by construction
   — the distortion residual lives at the corners (brick F182M nrca1: centre
   0.0000 mas, (0,0) 5.117 mas, (2047,2047) 5.289 mas). A 25× loosening of the
   *requested* bound (0.25 px vs STScI's 0.01; the measured change is
   5.487 → 0.000 mas) survived because the check sat exactly where the error
   vanishes: a gate blind to the failure it is named for.

### The rule

- Any FITS WCS header written for a frame goes through
  **`jwst_gc_pipeline.reduction.fits_wcs_sync.sync_header_to_gwcs`**: it strips
  stale SIP coefficients, fits at `max_pix_error=0.01`, then **measures** the
  result against the GWCS over the whole array and raises
  `FitsGwcsMismatchError` above `FITS_GWCS_TOL_MAS` (0.5 mas). The achieved
  value is stamped as `SIPGWMAX`.
- Never call `ww.to_fits()` / `to_fits_sip()` with default arguments to write a
  header. (Reading `to_fits()[0]['CRVAL1']` for a log line is fine.)
- `astropy.wcs.WCS(header)` on a detector-frame product must always pass
  `relax=True` — a header whose CTYPE lost the `-SIP` suffix still carries the
  `A_*`/`B_*` terms, and without `relax` the distortion is silently dropped.
- Audit existing products with
  `python scripts/release/audit_fits_gwcs_agreement.py --field <field>`.
  Frames written before this fix read 5–8 mas and need regeneration *if*
  anything downstream reads their FITS header rather than their GWCS.

`i2d` mosaics are exempt: `resample` produces a rectified plain `RA---TAN` grid
with no SIP, so their FITS WCS is exact.

---

## Which shift a frame gets: the alignment registry (NIRCam)

**One path for every NIRCam field.** `fix_alignment` delegates the whole
decision: it calls `unified_alignment.resolve_shift(fn, proposal_id, field,
filtername, module, basepath, refname=…, use_average=…)`, which looks the field
up in **`alignment_config.py`** — the single source of truth for how each
`(proposal, observation)` is tied to an absolute frame. This replaced a
per-proposal `if/elif` chain whose `else` arm returned `(0, 0)`, so any field
missing a branch was silently left at the raw `assign_wcs` frame while the m2
checkpoint wrote corrections into a table nothing read (arches/2045,
quintuplet/2045, sgrb2/5365, cloudef/2092 obs 005 all sat in that state; a re-tie
loop on such a field re-measures the identical residual forever).

A field with **no entry** is now loud: `resolve_shift` prints
`NO CONFIGURED ALIGNMENT for proposal=… field=…` and returns
`AlignmentShift(configured=False)`; the frame stays at `(0, 0)` and says so.

⚠ **SCOPE: NIRCam and MIRI, not NIRISS.** Since #832 (2026-09-10)
`PipelineMIRI.fix_alignment` resolves its shift through
`unified_alignment.resolve_shift` (module `mirimage`), so a MIRI frame reads
`alignment_config.py` like a NIRCam one; it still keeps an inline w51 rule and
the (now empty) `_PER_VISIT_SHIFT` map, summed on top.
`PipelineRerunNIRISS.fix_alignment` still hardcodes
`rashift = decshift = 0 arcsec` and skips the component keywords and the
staleness guard; folding it in is follow-up work, so do not read
`alignment_config.py` as covering NIRISS (`TABLE_DRIVEN_INSTRUMENTS`).

Since 2026-12-03 the `_PER_VISIT_SHIFT` map is empty: its one brick entry
(2221 o002 visit 001, `(-1.01, 4.12)"`) corrected only the inter-visit term and
left both visits 3.85" off VIRAC2. The full per-visit tie is now an
**instrument-scoped** `alignment_config` entry (`FieldAlignment.instruments =
('miri',)`, `RECORDED_BULK` + `consensus_jitter`). A scoped entry is returned
only by `resolve(proposal, field, instrument=...)` naming that instrument, so
the cloudc NIRCam prime of the same observation number keeps its module-locked
table, and a caller that names no instrument gets the historical answer.

*The next paragraphs predate #832 and still describe MIRI as having no
channel; since #832 only NIRISS does (`offsets_channel(..., instrument='miri')`
answers from the entry — see the 3958 row in the field table).*

That scope is now answerable in code, because m2 has to act on it:
`offsets_channel(proposal, field, instrument='miri')` (and `'niriss'`) returns
`none` whatever the field declares, since neither reducer opens an offsets
table — the two files name no offsets table, no `alignment_config` and no
`resolve_shift` anywhere. Without the instrument the answer is unchanged, so
every NIRCam caller reads the same table it always did. The m2 checkpoint asks
with the instrument of the merge it is running — the module token first
(`mirimage` → MIRI, `nis` → NIRISS), then `_instrument_from_filter`, which
reads `--instrument` / `GC_INSTRUMENT_OVERRIDE` before the MIRI filter set.
Both signals, in that order, because a MIRI or NIRISS run can carry a
NIRCam-shaped `--modules` (the sbatch default is `nrcb`) or the `merged`
pseudo-module, and the token alone would then answer `nircam`.

So a measured MIRI correction stops the run naming the reducer, instead of
being seeded into `Offsets_JWST_Brick<pid>_consensus.csv` where nothing would
read it and the next re-tie would measure the same residual. Two things about
that stop:

- **`ASTROM_CHECKPOINT_WARN_ONLY=1` demotes it**, like every other blocking
  error in `_run_astrometry_stage_checkpoint`. NIRISS/sgrc first light is a
  written, justified WARN_ONLY procedure
  (`NOTES_niriss_sgrc_firstlight.md`), and a refusal it cannot demote stops
  that run rather than warning it.
- **Under `ASTROM_CHECKPOINT_APPLY=1` the im0 mosaics are still stale-tagged**
  `*_i2d_im0_badastrom.fits` (scoped to this observation) before the refusal.
  Nothing is written to any offsets table — that is what has nowhere to go —
  but the measurement stands, and the tag is what keeps a misaligned mosaic out
  of `stage_release` (the sickle F210M precedent).

Until a reducer grows a table reader, a MIRI band's registration goes through
the manual pre-step below.

Each entry declares two orthogonal things:

- **`reference_frame`** — WHICH absolute frame (`VIRAC2` / `Gaia` / `GNS`). GC
  fields use VIRAC2 (Gaia is the *frame* but far too sparse to be the reference
  *catalog* — see `CLAUDE.md`); halo/disk clusters outside the VVV footprint use
  Gaia directly. Each field declares its own frame.
- **`source`** — WHERE the numbers come from:

| `source` | reads | row kinds |
|---|---|---|
| `TABLE_LOCKED` | `offsets/Offsets_JWST_Brick<prop>_VIRAC2locked.csv` (curated, per-visit **or** per-exposure) | one total per matched row |
| `TABLE_CONSENSUS` | `offsets/Offsets_JWST_Brick<prop>_consensus.csv`, seeded/upserted by the m2 checkpoint | per-visit BULK sentinel + sparse per-exposure JITTER rows |
| `RECORDED_BULK` | constants in `alignment_config.py` itself | pure bulk; with `consensus_jitter=True` the consensus sentinel + jitter are summed on top |

Every applied shift decomposes as `total = bulk + jitter` — bulk is the
field/visit tie to the absolute frame (arcseconds when a guide-star acquisition
went wrong, known once, stable); jitter is the tens-of-mas per-exposure residual
around the visit consensus, re-measured every re-tie iteration.

### The configured fields

| proposal | obs | frame | source | reference filter | notes |
|---|---|---|---|---|---|
| 1182 | 004 | VIRAC2 | `TABLE_LOCKED` | — | brick, top-half visit-001 fix |
| 2221 | 001, 002 | VIRAC2 | `TABLE_LOCKED` | — | brick / cloudc |
| 2221 | 002 | VIRAC2 | `RECORDED_BULK` + jitter | F2550W | brick MIRI F2550W, the parallel of the cloudc NIRCam prime. `instruments=('miri',)`: only a caller naming MIRI resolves it (#1415). Per-visit totals from `_cal`; m2 refines them in `Offsets_JWST_Brick2221_consensus.csv` |
| 4147 | all | VIRAC2 | `TABLE_LOCKED` | F212N | sgrc |
| 6151 | all | **Gaia** | `TABLE_CONSENSUS` | F210M | w51 (outside the VVV footprint); was F200W, which 6151 does not observe |
| 1905 | all | **Gaia** | `TABLE_CONSENSUS` | F212N | wd1 (Westerlund 1), outside the VVV footprint, so the reference is the field's own `gaia_refcat.fits`; unregistered until 2026-08-25, so every frame stayed on the raw `assign_wcs` frame ~40 mas off Gaia across all 11 filters; the bulk entry leaves a ~±10 mas residual because a ~20 mas east-west gradient sits under it, tracked separately. `all` covers both nircam obsids, but `resolve` prefers the field-specific 1905/001 row below, so in practice this row applies to obs 003 |
| 1905 | 001 | **Gaia** | `RECORDED_BULK` + jitter | F212N | wd1 obs 001. Visit 003 (eastern third, guide star S8UV267665, 2023-04-05) sits (+2.379", +1.628") on sky from Gaia DR3 and (+2.363", +1.614") from visit 002 on 4307 matched F212N stars; all 27 m2 per-tile cells agree to 2.870-2.903". The checkpoint will not apply a correction that large on a Gaia-only field, so it is recorded as a bulk; consensus jitter adds the per-exposure residuals. Same pattern as cloudef 2092 obs 002 |
| 2045 | 001 | VIRAC2 | `TABLE_CONSENSUS` | F212N | arches |
| 8322 | all | **Gaia** | `TABLE_CONSENSUS` | F200W | omega Cen (NGC 5139), far outside the VVV footprint, so the reference is the field's own `gaia_refcat.fits` (115,009 sources, median NN 1.80" -- denser than the 3" the dense-NN-median rule cares about, so the tie must come from the sanctioned estimators). Unregistered until 2026-09-13: every frame stayed on the raw `assign_wcs` frame (the reduce logged `RA, DE offset:  0.0 0.0`) and `offsets_channel` returned `none`, so m2 could not write what it measured -- the #589 failure. F200W is the band NIRCam and NIRISS share and the only one with full 32-frame NIRCam coverage. 12587, the field's other proposal, is still all planning placeholders and gets no entry |
| 2045 | 003 | VIRAC2 | `TABLE_LOCKED` | F212N | quintuplet |
| 10678 | all | VIRAC2 | `TABLE_CONSENSUS` | F212N | gc-treasury; registered before any 10678 data is delivered, all 139 obsids claimed by the `fields.yaml` wildcard, `Offsets_JWST_Brick10678_consensus.csv` created by the m2 checkpoint on the first reduce |
| 5365 | all | VIRAC2 | `TABLE_LOCKED` | F212N | sgrb2 |
| 1939 | 001 | VIRAC2 | `TABLE_LOCKED` | F212N | sgra; unregistered until 2026-08-06, so every mosaic sits ~14.8″ off |
| 2211 | all | VIRAC2 | `TABLE_LOCKED` | F200W | gc2211 |
| 2092 | 004, 006, 008 | VIRAC2 | `TABLE_CONSENSUS` | F770W | cloudef MIRI (F770W + F2100W, 152 crf per band). Reduced for the first time 2026-09-11 -- the MIRI half of 2092 had never been downloaded, which is why no entry existed and m2 refused six real corrections with the field-shaped "declares NO table-driven correction channel". Consensus rather than locked because the shared 2092 VIRAC2locked table carries NIRCam rows only. F770W anchors because it is the shorter of the two bands and so closer to VIRAC2's Ks; at 21 um the field is dust-emission dominated |
| 2092 | 005 | VIRAC2 | `TABLE_LOCKED` | F210M | cloudef obs 005 |
| 2092 | 002 | VIRAC2 | `RECORDED_BULK` + jitter | F210M | cloudef obs 002 |
| 3958 | 007 | VIRAC2 | `TABLE_LOCKED` | F210M | sickle; re-tied to VIRAC2 2026-08-04, GNS numbers deliberately NOT carried over |
| 3958 | 001, 001-002, 002 | VIRAC2 | `TABLE_CONSENSUS` | F770W | sickle MIRI (obs 001+002, jointly registered as 001-002). Supplies the FRAME, the F770W anchor and — since PR #832 (2026-09-10) — the write channel: `offsets_channel(..., instrument='miri')` now answers from the entry, because `PipelineMIRI.fix_alignment` resolves through `unified_alignment.resolve_shift`. The NIRCam entry above covers only obs 007. Consensus rather than locked because the authored VIRAC2locked table is NIRCam-only. obs 003 belongs to brick |
| 1979 | all | **Gaia** | `RECORDED_BULK` + jitter | — | M4 (o002 + o003), halo cluster outside VVV. `consensus_jitter` routes only the per-exposure term to the consensus table; the hand-measured bulk stays fixed. Without it `offsets_channel` was `none`, and the m2 checkpoint refused to write its measured corrections, which blocked the m12 finalize outright |
| 6778 | 001 | VIRAC2 | `TABLE_CONSENSUS` | F187N | ngc6334 (Cat's Paw); unregistered until 2026-09-01, so every exposure of both its proposals stayed on the raw `assign_wcs` frame -- the 2026-07-10 audit measured 61-67 mas per-filter offsets. No offsets table existed, so the bulk bootstraps from the m2 re-tie |
| 7213 | 001 | VIRAC2 | `TABLE_CONSENSUS` | F182M | ngc6334, the SECOND proposal over the same sky as 6778; separate row because `reference_frame` is per-proposal (it names the offsets table) |
| 1334 | all | **Gaia** | `RECORDED_BULK` + jitter | — | M92 (o001), pure per-visit shift; same `consensus_jitter` reason as 1979 |
| 9438 | 005, 006 | VIRAC2 | `TABLE_CONSENSUS` | F210M | Schlafly, the two pointings INSIDE the VVV bulge -- o005 = G007.470+00.050 (l=+7.46) and o006 = crowded_l3 (l=+3.00). Their refcats are VIRAC2-dominated (49502/2720 and 44392/3541), so they tie to VIRAC2 like the GC fields. Consensus rather than locked because 9438 is new: no region entry, no locked table, so the m2 checkpoint seeds one |
| 9438 | 001, 002, 003, 004, 007 | **Gaia** | `TABLE_CONSENSUS` | F210M | Schlafly, the five pointings OUTSIDE the VVV footprint (l = 20, 28, 33, 41, 54), so Gaia is both frame and catalog -- the w51/wd1/wd2 regime. Expect its caveats: against a Gaia-only refcat the per-tile map is noise and measure_reference_tie falls back to same-star (#411, #263) |
| 1266 | 004, 008, 009, 010 | VIRAC2 | `TABLE_CONSENSUS` | F560W | gc1266, MIRI imaging carried alongside an IFU program (Garcia Marin); four pointings spanning 2.87' about (266.43624, -29.01889). Supplies the FRAME, the anchor and -- since PR #832 (2026-09-10) -- the write channel: `PipelineMIRI.fix_alignment` resolves through `unified_alignment.resolve_shift`. gc1266 is what forced that open; obs 004 and 009 measured 4.28" and 5.70" off VIRAC2 (both confirmed against sparse Gaia to 18 and 10 mas) while 008 and 010 tie at 8-13 mas. Consensus rather than locked because nothing was measured for 1266 before that. `table_only_tie=True` (#835): `PipelineMIRI` skips Image3 TweakRegStep and the absolute refcat step, so the table row and the m2 per-exposure rows are the only per-frame corrections. The flag covers all four observations but the evidence covers two: o008 and o010 F770W read the same 8.37 / 13.31 mas tie at m2 after their rows were applied (tweakreg re-solved the sub-10 mas rows away), while o004 and o009 (beyond the tweakreg search radius) responded without it. Products regenerated before m2 writes per-exposure rows sit on the visit bulk alone, so the order is regenerate, m2, regenerate again; the post-regeneration m2 records are still to be posted on #835 |
| 3571 | 001, 003, 004, 005, 016 | VIRAC2 | `TABLE_CONSENSUS` | F560W | gc3571, MIRI imaging of the CMZ (Yusef-Zadeh); five adjoining tiles (1/2/3/4/6, Tile-5 never delivered) spanning 3.22' about (266.41973, -29.00509). Same reasoning as 1266 above: frame, anchor and write channel. F560W anchors both because MIRI has one pixel scale, so the choice is which band gives the best-measured consensus, and F560W is closest to VIRAC2's Ks and detects the most stars -- the longer MIRI bands are dust-emission dominated in the CMZ. `table_only_tie=True` (#1260): Image3 TweakRegStep and the absolute refcat step are skipped, so the table row and the m2 per-exposure rows are the only per-frame corrections |
| 9257 | 001 | VIRAC2 | `TABLE_CONSENSUS` | F212N | gc9257, the nuclear star cluster (Do); one observation carrying NIRCam F212N+F480M and a NIRISS F140M pointing ~6' NW, epoch 2025.691. Registered 2026-09-17 with the field itself, BEFORE the first reduce, for the reason the 10678 row gives. F212N anchors: the shorter NIRCam band, what `consensus_catalog.reference_filter` ranks first for this list, and the closer of the two to VIRAC2's Ks. Consensus rather than locked because nothing has been measured for 9257 yet. The NIRISS half is NOT table-correctable -- PR #832 opened MIRI's write channel, NIRISS still has none -- so F140M reduces at its dispatched frame |

Keep this table in step with `ALIGNMENT_CONFIG`; the module's own docstrings carry
the per-field provenance (`notes=`).

### How a locked-table row is selected

`_shift_from_locked` narrows on `(Visit, Filter)`, then by `Exposure` **only if
more than one row still matches** (so per-visit and per-exposure tables both
work), then by `Module` on the same condition (default OFF — filters lock
NRCA==NRCB together; F410M is the documented exception), and then by `Vgroup`
**unconditionally when the column exists** — a visit can dither across several
visit groups and the exposure number restarts in each, so a lone surviving row for
the *other* group is exactly the dangerous case. An **empty** `Vgroup` cell matches
any group (`vgroup_row_matches`), so pre-`Vgroup` rows keep applying. Narrowing
must leave exactly one row; any other count raises `ValueError`. The applied
numbers come from the `dra (arcsec)` / `ddec (arcsec)` columns.

⚠ **As of 2026-07-31 four tables on disk carry a `Vgroup` column**: cloudc's
2221, quintuplet's 2045, sgrc's 4147, and w51's `_consensus.csv`. Brick's 1182
and 2221 tables, and cloudef's and gc2211's, still use the pre-`Vgroup` layout,
so the narrowing stays inert exactly where it matters most: gc2211's own config
note records 6 visit groups reusing exposure numbers. Rebuild those tables with
the column before relying on the guard.

If no locked table exists, `_shift_from_locked` falls back to
`Offsets_JWST_Brick<prop>_<refname>_average.csv` (`use_average=True`, the
default) or `Offsets_JWST_Brick<prop>_<refname>.csv`, and requires a `refname`.
This fallback is **locked-source only**: a `TABLE_CONSENSUS` field whose table is
missing gets `(0, 0)` with `table_present=False`.

## Offsets-table provenance (how each `offsets/Offsets_*.csv` is built)

The `TABLE_LOCKED` tables are **inputs**: external builders write them and the
pipeline consumes them, so the builders are tracked for provenance. Losing a
builder makes a correction impossible to reproduce or audit from first
principles even though catalogs/mosaics already carry it. (`_consensus.csv` is
the exception: the m2 checkpoint writes it.)

| reference frame | offsets table | builder |
|---|---|---|
| Gaia/VIRAC2 (brick/cloudc) | `Offsets_JWST_Brick<pid>_VIRAC2[locked].csv` | `build_gaia_virac2_refcat_byquery.py` (seed refcat) + `build_virac2_offsets.py` |
| VIRAC2/Gaia, checkpoint-authored | `Offsets_JWST_Brick<pid>_consensus.csv` | `astrometry_checkpoint.seed_offsets_table_from_consensus` / `update_offsets_table` |
| VIRAC2 (sickle, prop 3958) | `Offsets_JWST_Brick3958_VIRAC2locked.csv` | `build_virac2_offsets.py` (REGION `'sickle'`) |
| ~~GNS (sickle, prop 3958)~~ | ~~`Offsets_JWST_Brick3958_GNS.csv`~~ | superseded 2026-08-04 — see below |

**Sickle → VIRAC2 (2026-08-04):** sickle was the last GC field whose recorded
bulk sat in the GNS frame while `refnames` already called it VIRAC2. GC policy is
that GC fields tie to VIRAC2, so it now has a `build_virac2_offsets` REGION entry
and a per-exposure `Offsets_JWST_Brick3958_VIRAC2locked.csv` (120 rows, 5 filters
× 24 exposures), declared `TABLE_LOCKED` — the same class as sgrc / quintuplet /
sgrb2.

The route was to BUILD the table rather than blank the recorded bulk and let step
0 re-measure: step 0 refuses to record a fresh tie for a field that is already
tied ("the field is tied; this (visit, band) is not", RC=4).

The measured GNS→VIRAC2 frame shift is **(+71.74, −70.09) mas** (std 1.5 / 1.45,
range < 4.8 mas across all five filters) — a coherent frame offset. The old GNS
numbers are deliberately NOT carried over: re-using them against VIRAC2 would
bake the frame difference in as if it were an astrometry correction.

*Historical:* a 2026-06-20 audit found sickle catalogs at the **raw `assign_wcs`
frame** (`RAOFFSET=0`, no offsets table for 3958), ~91 mas off the GNS reference
the mosaics were tied to, and the GNS frame was chosen at the time.
`brick2221/reduction/build_sickle_gns_offsets.py` (in the **brick-jwst-2221**
repo) built `Offsets_JWST_Brick3958_GNS.csv`, which is retained on disk but no
longer read.

**MIRI registration** is a separate, manual pre-step with its own path. The
sickle MIRI frames are registered to the NIRCam
F480M frame by region-specific scripts in **brick-jwst-2221**
(`brick2221/reduction/register_sickle_miri_o001_o002.py`,
`brick2221/reduction/register_o002_f770w_per_frame_to_f480m.py`,
`brick2221/reduction/register_o002_f770w_gwcs_to_f480m.py`,
`brick2221/reduction/merge_sickle_miri_o001_o002.py`). They
edit the per-frame FITS WCS / embedded gwcs in place (idempotent via
`MIRIDRA`/`MIRIDDE`/`MIRIWCSN`) and **must be run before cataloging** a sickle
MIRI obs, or its mosaics sit ~3.3″ off truth while the catalog underneath is
correct. The brick F2550W reduction-tool scripts in `scripts/miri_reduction/`
are region-general examples; the operational MIRI scripts live in brick-jwst-2221.

## Module-lock policy (NRCA == NRCB) and the F410M inter-module offset

`fix_alignment` applies **one shift per (visit, filter) to BOTH modules** (NRCA and
NRCB) — the locked table (`Offsets_JWST_Brick<pid>_VIRAC2locked.csv`) is keyed on
(Visit, Filter). This is deliberate: NIRCam's SIAF/`assign_wcs` solution
co-registers the two long-wave detectors (NRCA5, NRCB5) to <~1 mas *when assign_wcs is
run against a correct CRDS cache*, so an independent per-module tweak would
inject VIRAC2 noise and break the lock.

**ROOT CAUSE (2026-07-11): the F410M inter-module offset came from a STALE LOCAL
CRDS CACHE serving a module-swapped LW `filteroffset` mapping** — rather than
from the jwst version or the SIAF/distortion references, which were correct
throughout. Full incident
report, fingerprint table, and auditor checklist:
**[docs/reports/CRDS_STALE_FILTEROFFSET_RMAP_INCIDENT.md](../../docs/reports/CRDS_STALE_FILTEROFFSET_RMAP_INCIDENT.md)**.
Short version: `jwst_nircam_filteroffset_0004.rmap` was corrected in place by CRDS
early in Cycle 1; local caches seeded 2022-09 (brick, arches, arches_quintuplet,
cloudef, sgra, sgrb2, sickle, crds — all repaired 2026-07-11, stale copies kept as
`*.stale_20220901_swappedAB`) mapped `('LONG','A')→filteroffset_0008` (the module-B
file) and vice versa. Result: anti-symmetric per-module sky errors equal to the
(own−other) filter-offset difference — F410M ±26.3 mas/module (52.5 mas A−B
differential), F405N (F444W+F405N) ±11.0 (22.0), F466N ±1.9 — **independent of the
installed jwst version**. Once the cache is correct, every band re-assigns to 0.0 mas
across jwst 1.14→1.21; SW mappings were identical in both rmap generations, so SW
stayed correct throughout. Lesson for the auditor: a cross-check that varies the
CRDS *context* while reusing the same *cache* can only ever see context effects.
Checks:
`sha1sum $CRDS_PATH/mappings/jwst/jwst_nircam_filteroffset_0004.rmap`
(`aade9b095a34…` correct, `98d39dc5403e…` stale/swapped) and the `_cal` header
`R_FILOFF` (NRCALONG must use 0007, NRCBLONG 0008).

**Fix (surgical): re-run Image2 (assign_wcs) with a verified-fresh CRDS cache.**
Pinning the context keeps flat/photom references identical → photometry is preserved
through the release while astrometry is fixed. The offsets table stays untouched.
(Applied to brick+cloudc LW 2026-07-04.)

**Interim workaround currently in place (must be reverted if Image2 is re-run):** F410M was
given per-module rows (a `Module` column = `nrcalong`/`nrcblong`) in the locked table with a
~48 mas extra shift on NRCALONG, and the locked-table reader
(`unified_alignment._shift_from_locked`) narrows the match by module when >1 row
matches and a `Module` column is present. That
band-aid empirically reproduces what correct assign_wcs does (verified: F410M mosaic
module step 68 → ~0 mas). **DANGER:** it is applied on top of the OLD (buggy) `_cal` WCS.
If the `_cal` is regenerated with current jwst, remove the F410M split (revert to a single
both-module row) or it will double-correct by ~48 mas.

**Rule for the offsets-table builder:** a per-module split is a LAST-RESORT workaround for a
frame that cannot be reprocessed. Before splitting, first verify the CRDS cache
(sha1sum check above) and re-run assign_wcs against a fresh cache — a stale local CRDS
cache (module-swapped LW filteroffset mapping) was the cause for
F410M. (The brick 2221 locked table was
rebuilt with a single both-module F410M row after the 2026-07-04 re-assign; the
band-aid split is gone.)

## Reference epochs (so propagation is reproducible)

- Gaia DR3 reference epoch = **2016.0**.
- VIRAC2 (VizieR II/387) reference epoch = **2014.0** (Smith+2025: *"fixed at the
  reference epoch, 2014.0"*).
- The seed refcat (`build_gaia_virac2_refcat_byquery.py`) propagates each to the F115W
  observation epoch **2022.70** with per-source PM. `GAIA_EPOCH`/`VIRAC2_EPOCH`
  constants live at the top of that script.

---

## Inter-detector DVA correction (`dva_correction.py`, opt-in)

**What DVA is.** Velocity aberration: the spacecraft's ~30 km/s velocity
displaces apparent star positions toward the velocity apex (up to ~20.5"). The
bulk displacement is absorbed by the attitude (FGS guides on apparent
positions); only the *differential* part across the FOV matters for the WCS —
to first order a plate-scale factor `VA_SCALE` (|1−VA_SCALE| ≈ 1e-4, header
keyword). `assign_wcs` corrects it per detector by scaling V2V3 about *each
detector's own* reference point, which fixes the aberration WITHIN each
detector but leaves the aberration of the detector *separations* in the
delivered WCS. Residual = a per-detector rigid shift
`−(1−VA_SCALE)×(ref_d − C)` for any exposure-common point C: ±9–13 mas at
NIRCam module lever arms (the dominant part of the apparent "module A/B
offset"), and **epoch-dependent** (VA swings ±1e-4 over the year → module
separations move up to ~25 mas between epochs; a direct proper-motion hazard).
Measured on the Brick by network self-calibration: fitted inter-detector scale
= 9.7–9.9e-5 (2221, predicted 9.18e-5) and 1.05–1.06e-4 (1182, predicted
1.00e-4); after removal, static SIAF detector placements are 1–2.5 mas
(astrometry-paper `siaf_accuracy.tex`,
`scripts/analysis/siaf_selfcal/network_selfcal.py`).

**The correction.** `dva_correction.apply_dva_correction(fn)` applies the
per-detector rigid shift computed from the file's own header (`VA_SCALE`,
`RA_REF/DEC_REF`, with C = the V1 boresight `RA_V1/DEC_V1` — common to the
exposure by construction; the C-dependence is a common rigid shift absorbed by
the reference tie). Both the GWCS and the FITS SIP header are updated (same
mechanism as `fix_alignment`); idempotency via the `DVACORR` marker keyword
(`DVASHRA`/`DVASHDE` record the applied shift).

**Policy.**
- Opt-in: `APPLY_DVA_CORRECTION=1` enables the hook in `fix_alignment`
  (applied BEFORE the tie so offsets tables are measured on DVA-consistent
  frames). Default off = byte-identical behavior.
- Apply to `_cal`-derived working copies only; regenerating from
  `_cal` resets it (marker disappears with the overwrite) exactly like
  `RAOFFSET`.
- Do NOT "fix" the module offset with per-module offsets-table rows:
  the module separation error is deterministic and epoch-dependent — a fitted
  per-module shift goes stale as VA changes and injects reference noise (see
  the module-lock section above).

---

## Per-(detector, filter) frame correction (`filter_frame_correction.py`, on for F162M/F164N)

**What it corrects.** The true filter-dependent placement of a NIRCam detector
varies detector to detector inside a module, and nothing in the chain is keyed
finely enough to express it: `jwst_nircam_filteroffset` is keyed on
`(CHANNEL, MODULE)` — four reference files for ten detectors, rows of
`{filter, pupil, column_offset, row_offset}` with no detector key — and the
offsets table is keyed on `(visit, exposure, MODULE)`. Jay Anderson's
per-(detector, filter) STDGDC solutions size what CRDS drops at **1.18–2.11 mas**
(F115W/F150W/F182M/F200W/F210M vs F212N, per-module mean removed); our own
catalogs give **1.51–1.89 mas** for F182M across three fields.

**Why it shows up as a field.** In a mosaic, different sky positions are covered
by different mixes of the four detectors of a module, so a per-detector
*constant* becomes a position-dependent sky-frame error — issue #296's
field-wide 2–4 mas floor. Per-star precision is untouched.

**Static in the instrument frame.** De-rotating each observation by its own
`ROLL_REF` collapses brick jw02221-o001 (89.13°), sgrc jw04147-o012 (91.50°)
and wd2 jw03523-o005 (141.01°) onto one vector set: a table built from
brick+sgrc alone predicts wd2 — held out, 52° away in roll — with a 0.41 mas
residual and 95% of the variance explained. Coefficients therefore ship as a
static ECSV (`reduction/data/filter_frame_offsets.ecsv`), not a per-field solve.

**Sign.** The stored values are the **correction** — the negative of the
measured `(filter − anchor)` residual. Applying the residual doubles the error.

**The correction.** A rigid per-detector shift through `adjust_wcs`, same
mechanism as `fix_alignment` and `dva_correction`; idempotent via `FFRAMCOR`,
with `FFRAMPND` as the crash flag and `FFRAMANC`/`FFRAMSRC`/`FFRAMFRM` recording
the anchor, coefficient source and frame. Re-applying onto a *different* anchor
is refused rather than skipped.

**Policy.**
- `fix_alignment` calls `apply_configured_filter_frame_correction` on every
  frame, before the reference tie. `FILTER_FRAME_CORRECTION` unset (the
  default) corrects **F162M and F164N only**, from the shipped table, onto
  F212N. Their term is ~10 mas per detector (#1133) and fails the m7
  cross-filter gate (cloudef jw02092-o002, #1255). `=1` adds every other
  filter the table covers (F182M, F187N); `=0` corrects nothing.
- Frames reduced before this default carry the term. Regenerate F162M/F164N
  from `_cal` (or rerun `fix_alignment`; the shift commutes with the tie and
  `FFRAMCOR` keeps it idempotent), then re-catalog.
- Staleness scan: `scripts/analysis/scan_filter_frame_provenance.py <field dir>` lists
  the frames that lack `FFRAMCOR` and flags bands that mix corrected and
  uncorrected frames (read-only; groups are keyed on the field directory too).
  `--check` exits 1 on any stale, pending or wrong-anchor frame, 2 when no
  frame is found, 3 when nothing is selected (`FILTER_FRAME_CORRECTION=0` /
  `--mode off`, which is not "all corrected"), 4 on an invalid
  `FILTER_FRAME_CORRECTION`; `--lineage destreak_crf` restricts the gate to the
  regenerated lineage when old `align` copies remain beside it.
- Per-detector rows in a field's offsets table may already absorb part of the
  term: the m2 visit consensus sees it wherever dithers mix detectors (cloudef
  F162M: about 2.5 mas in Dec). After the correction those rows read as a
  per-detector residual of the same size, which m2 corrects only above the
  field's correction floor.
- The gauge is per-module-mean-zero, so the correction is orthogonal to
  everything the offsets table expresses: it moves no visit bulk, no module tie
  and no reference tie. **It does not invalidate an offsets table and does not
  require a re-tie** — unlike `static_placement_correction`. That is what lets
  it be the last term applied.
- **It cannot correct LW.** A LW module has one detector, so the module-mean
  gauge returns exactly zero. Structural, not a scheduling gap; the SW/LW split
  belongs to the module-level machinery.
- Do NOT feed `gdc_filter_offsets` output in as `frame='instrument'`: it is in
  the detector array frame, which differs from the instrument frame by a parity
  as well as a rotation. `sky_shift_deg` refuses `frame='detector'` outright.

Solver: `scripts/analysis/solve_filter_frame_offsets.py --write`. Background:
issue #296; measurement of the term it removes: PR #297.

Shareable technical report on this issue (for STScI / upstream):
`docs/reports/DVA_INTERDETECTOR_REPORT.md`.

## Static per-(program, detector, filter) affine (`detector_affine_correction.py`, on for its rows)

**What it corrects.** In gc-treasury (10678), five m7 cross-filter records
compare F480M against its F212N anchor and fail. Their bulk offsets are
5.06–6.25 mas against the 5 mas tolerance, and no tile is misaligned.
(Three further m7 records fail on the anchor F212N's own per-region tie to
VIRAC2; this correction does not touch them.)

All 68 tiles carry one F212N−F480M term. It is measured on same-star pairs,
~15.6k per tile and module, and expressed in the F480M detector's V2/V3 frame
about its full-frame centre. The error of the 68-tile mean is 0.11 mas for
the shift and 1.0–1.8 ppm for the matrix.

| LW detector | shift (V2, V3) | matrix [[V2←V2, V2←V3], [V3←V2, V3←V3]] |
|---|---|---|
| NRCALONG | (+2.97, −0.13) mas | [[+18.4, +61.2], [−37.1, +12.1]] ppm |
| NRCBLONG | (−2.80, −0.18) mas | [[+19.1, −12.7], [+13.1, +35.7]] ppm |

**Which band carries which part.** A cross-band measurement cannot say which
band is wrong. Two kinds of check can: the band against itself, and external
references.

1. **Module shift: F212N's own, and only in 10678.**
   - The decisive check is within F212N, with no other band or catalog
     (`scripts/analysis/solve_within_band_selfcal_10678.py`). Overlapping
     F212N frames of different exposures are tied (verified swept tie, then
     same-star pairs), and `r = (E[exp2] + D[det2]) − (E[exp1] + D[det1])` is
     solved over all frame pairs, with one shift `E` per exposure and one `D`
     per detector.
   - In the DVA-corrected V2/V3 frame the module term mean(D_B) − mean(D_A)
     is (−3.92 ± 0.02, −2.48 ± 0.03) mas over 68 tiles. The tile-to-tile
     scatter is 0.08 / 0.20 mas over the 67 tiles that solve alone; o113,
     the guide-star re-acquisition tile, does not. An own windowed-centroid extraction on the stock
     `_cal` frames of o060–o069 gives −4.9 / −2.6.
   - The same solve gives −0.6 / +0.3 for 10678 F480M.
   - Program 9257 F212N (the same F212N + F480M pair, 2025-09, with the same
     CRDS context and distortion and filteroffset references) gives
     +0.6 / +0.3. That number is NOT from the same solve: it comes from the
     own windowed-centroid extraction on one pointing (o001, 3 visits, 453
     cross-module pairs; statistical errors only). Compare it with the
     −4.9 / −2.6 that the same extraction gives for 10678, not with the
     PSF-catalog −3.92 / −2.48; the extractor alone moves the 10678 value by
     about 1 mas in V2.
   - Cross-band and external checks agree. Against the LW detector of the
     same exposure, every 10678 tile gives about −5 mas along V2. Every other
     NIRCam data set checked, 2022-09 to 2026-04, gives −3 to +3 mas.
   - Ruled out: the distortion and filteroffset references, DVA, the roll
     correction, the offsets table and the catalog stage.
   - The cause is not known. The only observing-configuration difference
     found is NINTS=2 / NGROUPS=4 in 10678, against 1 / 5 in 9257 and
     NGC 6334.
2. **A rigid similarity of the whole F212N focal plane, seen against Roman
   and in production tile overlaps. Its effect on the module separation is
   corrected with a module term from the overlaps; its scale and rotation
   inside each module are not.**
   - The within-band solve cannot see one scale and one rotation of all
     eight detectors together, because each exposure's shift absorbs them.
   - Roman 1054 v4 fixes them. It uses F213 positions, is tied to Gaia, and
     was observed 2026-09-29..10-12, 8 to 31 days after the 10678 F212N
     frames (2026-09-11..09-21).
   - After the within-band shift, the Roman module-centre translations of
     NRCA and NRCB still differ. Per tile, that difference over the 173.6″
     module separation is a scale and a rotation `S`. Over 67 tiles, `S` is
     −9.8 ± 1.3 ppm and +9.7 ± 1.7 µrad (tile scatter 11 ppm, 14 µrad). An
     independent per-tile closure on the same catalogs gave −8.9 ± 1.6 and
     +10.4 ± 1.8.
   - The rotation is close to F212N's own module rotation against Roman
     (+12 / +10 µrad) and to a per-frame Roman fit (+11.5 ± 1.2).
   - The scale belongs to F212N only, since F480M's module separation agrees
     with Roman. A per-frame comparison with 9257 suggests that −6.5 ± 2.5 ppm
     of it is specific to 10678.
   - Data-qa#393 has the decomposition.
   - Production tile overlaps (JWST-GC/data-qa#394 item 4) give B − A =
     (−5.64 ± 0.18, −1.01 ± 0.24) mas in production frames. Each tile is held
     at its Gaia + VIRAC2 alignment shift, which imposes no scale. This is near
     Roman's (−6.4, −0.9) and the ~−5.8 mas along V2 that F212N-vs-F480M
     implies, and not the within-band (−3.9, −2.5): the within-band solve
     misses the part of the module separation that a focal-plane scale moves.
   - With the within-band module term alone, a probe of the m7 gate on the
     existing catalogs passes four of the five failing records. It leaves o112
     nrca at 5.12 mas against the 5 mas tolerance (o079 nrca 4.81). The table
     therefore takes the module term from the overlaps (data-qa#394 item 5,
     2026-12-14). With it the probe passes all five failing records at
     2.1–3.9 mas (o112 nrca 3.88, o079 nrca 3.48), against 2.4–4.0 with
     Roman's `S`.
   - `solve_f212n_module_translation_10678.py --anchor selfcal+roman` writes
     the rows with Roman's `S`, for when Roman becomes the reference.
3. **F480M module rotation: F480M's.** Values are reference − JWST, in µrad:

   | band | vs Roman | vs VIRAC2 | vs Gaia |
   |---|---|---|---|
   | F480M (NRCA / NRCB) | −34 / +22 | −25 / +18 | −31 / +26 |

   The LW−SW rotation is about the same in 9257, so this term is probably
   static. It is applied to 10678 only, where it was measured.
4. **Within-module scale: F212N's and static. It is mostly the placement of
   the four detectors, and is corrected here for 10678 only.**
   - In every SW filter and every epoch checked, the four detectors of a
     module sit −15 to −55 ppm too far apart against Roman. F480M is about 0.
   - Production tile overlaps need 19 / 22 ± 2 ppm (A / B). They can see a
     module scale because each tile is tied by a shift only.
   - The within-band solve sees the same error as fixed per-detector shifts
     pointing out from the module centre: 23 / 41 ppm of the detector layout,
     static to 0.02–0.18 mas from tile to tile. A uniform scale is absorbed by
     each exposure's shift; a misplaced detector is not.
   - With those shifts removed, the overlaps leave 5 / 2 ± 2 ppm.
   - Roman places the detector centres 27 / 31 ppm too far out. Its
     per-detector shifts agree with self-calibration to 0.5–0.7 mas rms
     (JWST-GC/data-qa#394 item 4).
   - It is probably common to all SW programs. Other programs are untouched
     until they are measured.

**What the table holds.**
- **F212N** (`NRCA1-4`, `NRCB1-4`), with anchor `SELFCAL+OVERLAP`
  (within-band self-calibration for the placement within each module,
  production tile overlaps for the module term; no Roman input):
  - Each detector gets `t = −(D − mean(D of its module)) ∓ δ/2` (A / B) and
    `M = 0`. `D` is its within-band shift (`dva` frame), so the first part is
    the within-module placement (item 4), up to 1.9 mas per detector.
  - `δ` = (−6.06 ± 0.19, −0.86 ± 0.25) mas is the overlap B − A (item 2)
    minus the share the offsets table's per-detector rows carry in production
    frames (self-calibration `full` − `dva` = (+0.42, −0.15)). It therefore
    refers to the frame the table acts in.
  - Not corrected: any uniform scale or rotation of the focal plane inside
    each module, and the module rotations (data-qa#394 item 6).
  - The common part of the eight detectors is the field tie, which the
    offsets table owns.
  - The offsets table's per-detector m2 rows absorb part of the placement
    today: the `full` − `dva` D, ≤0.6 mas. A regenerated frame carries those
    old rows on top of the new ones until the m2 checkpoint re-measures them.
- **F480M** (`NRCALONG`, `NRCBLONG`), with anchor F212N: the rotation part
  only, i.e. the antisymmetric part of the F212N−F480M matrix, measured onto
  the **corrected** F212N.
  - The solver measures onto uncorrected F212N. It adds the rotation the
    F212N rows give each module, from a least-squares affine over each
    detector's pixels. That gives −49.2 + 3.0 = −46.1 µrad on NRCA and
    +12.9 + 6.1 = +19.0 µrad on NRCB, ±1.0 each.
  - A direct per-frame Roman fit of F480M gives −35.7 ± 2.7 and
    +24.2 ± 2.5. F480M follows F212N, and self-calibration cannot see
    F212N's module rotation (Roman: +12 / +10 µrad).
  - There is no shift and no scale.

With both applied, the m7 gate probe of item 2 passes all five failing
records at 2.1–3.9 mas (tolerance 5 mas). Each m7
record carries its own F212N−F480M tie, which spreads records by about ±1 mas
around the tile mean.

**Why a new correction.** None of the existing tools can remove a per-module
term:
- The offsets table holds one shift per (visit, filter) for both modules.
- `distortion_rotation`/`distortion_scale` act about a detector centre they
  cannot move.
- `filter_frame_correction` removes the module mean. For a LW module that is
  everything there is. For SW it is the module mean of the rows here, not the
  per-detector pattern within a module.

The new correction works at module level:
- For LW the detector IS the module, so an affine about the detector centre
  plus a shift of that centre is exactly a module-level affine.
- For SW, each detector gets its own translation. The module mean of the
  four is the module translation; the remainder moves the detectors within
  the module.

**Not a per-module tie.** The module-lock policy above still holds: the
offsets table keeps one row per (visit, filter). This is a static
instrument-frame term, measured once on all tiles, keyed on the distortion
reference, and applied before the tie. It is the same class as
`filter_frame_correction`. The eight F212N shifts sum to zero, and the two
module means are equal and opposite. The visit bulk the table holds therefore
moves only by the star-weighted mean of the shifts: median 0.14 mas over the
68 tiles, above 0.5 mas on six (o040 0.72, o137 0.57, o108, o111, o112 and
o122 0.52–0.53). The m2 checkpoint re-measures it.

**The correction.** `v' = p + (I + M·1e-6)(v − p) + t·1e-3` arcsec, applied to
the `detector → v2v3` stage only, where `p` is the V2/V3 of pixel
(1023.5, 1023.5).
- It is verified on a pixel grid before writing, then followed by
  `sync_header_to_gwcs`.
- `DAFFCORR` is the marker and `DAFFPEND` the crash flag.
- `DAFFT2/3`, `DAFFM22..33`, `DAFFREF`, `DAFFANC` and `DAFFPV2/3` record what
  was applied.
- Catalogs copy `DAFFCORR`/`DAFFANC` from the frame.

**Policy.**
- `fix_alignment` calls `apply_configured_detector_affine_correction` on every
  NIRCam frame. The call comes after the distortion rotation/scale hooks and
  before the filter-frame shift, roll and tie.
  - It acts only on frames whose `(program, detector, filter, pupil,
    R_DISTOR)` has a row in `reduction/data/detector_affine_corrections.ecsv`.
  - A frame of a listed (program, detector, filter, pupil) with another
    `R_DISTOR` is refused.
  - `DETECTOR_AFFINE_CORRECTION=0` disables it.
- It is on by default (the rows are the scope). A regeneration replayed
  without an env switch would otherwise leave tiles uncorrected with nothing
  to show it.
- A frame that already carries `RAOFFSET` but not `DAFFCORR` is left alone,
  with a warning, because its tie and its `ABASE*`/`ATGT*` fiducial were made
  without the correction. Regenerate it from `_cal`. For 10678 this now means
  **both** bands.

Solvers (each replaces only its own rows via `merge_table_rows`), in order:
1. `scripts/analysis/solve_within_band_selfcal_10678.py pairs`, then `solve
   --json`: the within-band per-detector shifts.
2. The module term from production tile overlaps (read-only, production m7
   F212N catalogs; same-star pairs after a verified `measure_offset` tie):
   `scripts/analysis/overlap_dettest_10678.py OUTDIR`, then
   `scripts/analysis/fit_overlaps_10678.py OUTDIR`, which writes
   `OUTDIR/fit_results.json` (the solver's `--overlap-fit` default is the
   2026-12-18 run, sha1 2916ed3b3448).
3. F212N: `scripts/analysis/solve_f212n_module_translation_10678.py
   --within-band <json>`.
4. F480M: `scripts/analysis/solve_detector_affine_10678.py`. It reads the
   F212N rows' rotation from the table (`--anchor-table`), so it runs after
   step 3.

Step 3 takes `--within-band` and, in the default `--anchor
selfcal+overlap`, the overlap fit (`--overlap-fit`, `--overlap-label`); the
Roman mode `--anchor selfcal+roman` also takes `--jsonl`. Step 4 runs with
`--jsonl`, then `--from-jsonl … --write`.

---

## MIRI in-frame orientation (`miri_orientation_correction.py`, default ON)

**What it corrects.** Every MIRI imager frame measured so far is rotated
against VIRAC2/Gaia by +50 to +68" (+N->E, the `roll_corrections.csv` sense),
independent of position angle, all with `jwst_miri_distortion_0142` (#1435):
10678 F770W +50.0 +- 0.6" on frames that already carry the NIRCam field roll
(+68.5" unrolled), gc1266 +52.0 +- 2.7", gc3571 +60.9 +- 1.3". The offsets
table carries shifts only, so it cannot absorb this: a 50" rotation moves
stars by about 16 mas at the frame corners and 15-25 mas at the edges of a
dithered 10678 tile (it contributes to the o042 m3 failure).

**The correction.** `PipelineMIRI.fix_alignment` rotates each frame's GWCS
by the row in `reduction/miri_orientation_corrections.csv`, after the field
roll and before the reference shift, about ONE pivot per visit and filter:
the mean `RA_REF`/`DEC_REF` of the visit's `_cal` frames on disk. A rigid
rotation of the whole visit keeps the exposures registered to each other and
the visit center in place, so **neither the m2 per-exposure rows nor the bulk
tie are invalidated**. (Rotating each frame about its own center would move
the 10678 dithers by about 6 mas relative to each other.) Idempotent via
`ORNTCORR`/`ORNTARC`, `ORNTPEND` as the crash flag, pivot in
`ORNTPVRA`/`ORNTPVDE`.

**Filter scale (`scale_ppm`, card `ORNTSCL`).** One CRDS distortion file serves
every MIRI filter, and F1000W and longer come out about 0.05% too large against
F560W: -558 +- 7 ppm in F1000W (3571), -489 +- 11 in F1130W (1266),
-554 +- 8 in F1280W and about -480 +- 10 in F1500W (both 3571), up to about
30 mas at the detector edges. F770W is +20 ppm and gets nothing. The scale is
applied in the same write, to `detector -> v2v3` about the center of the full
array, where F1000W and F560W agree to about 3 mas. Table rows measured on that
filter before have absorbed part of the error, so **run m2 again for a filter
that gains a scale**. F1280W and F1500W also sit about 11 and 20 mas from F560W
at the array center; the offsets table takes that up.

**Policy.**
- Rows are per program (no all-MIRI wildcard row yet). A program without a
  row is unchanged.
- A row is scoped to its `distortion_ref` and `carries_roll` state; a frame
  that differs in either is refused rather than corrected with the wrong value.
- `MIRI_ORIENTATION_CORRECTION=0` turns it off; `MIRI_ORIENTATION_ARCSEC`
  overrides the table without scope checks.
- Frames reduced before this lack `ORNTCORR`. Regenerate from `_cal`, run m2
  to confirm the per-exposure rows still hold, then re-catalog from m3.

---

_Last updated 2026-07-11: retired the post-resample mosaic realign (`realign_to_catalog` /
`realign_to_vvv` / `sync_gwcs_to_fits_wcs` / `*_realigned-to-refcat.fits` gone — the tie is applied
once, per-exposure, and `_i2d` is the final image deliverable); added the opt-in inter-detector DVA
correction (section above); corrected the F410M module-lock root cause to a stale local CRDS
`filteroffset` cache (module-lock section). See also the offsets-table builders
(`_bench/build_sickle_gns_offsets.py`, `scripts/miri_reduction/` registration scripts) and
`f115w-astrometry-*` writeups in brick-jwst-2221._
