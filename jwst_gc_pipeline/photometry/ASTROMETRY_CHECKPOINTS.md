# Stage astrometry checkpoints — visit-consensus failsafe ladder

**Audience:** anyone touching cataloging, alignment, or the release gate.
**Modules:** `visit_consensus.py`, `astrometry_checkpoint.py`,
`astrometry_offsets.py` (`local_residual_map`), hooks in `cataloging.py`
(`_run_astrometry_stage_checkpoint`, `_run_crossfilter_astrom_checkpoint`),
CLI `scripts/reduction/run_astrometry_checkpoint.py`.

## Why

Astrometry errors at the 17″, 4″, 2″, 150 mas, 100 mas, and 50 mas level have
repeatedly propagated through the full pipeline because the alignment was
measured ONCE (coarsely, against a merged first-pass image — "im0") and carried
forward unchecked. Cataloging itself produces far better information.
The target accuracy is ~1 mas (limited by the VIRAC2 reference density).  Every
stage must therefore re-verify, and any disagreement must either be corrected at
its single authoring point (the offsets table + `fix_alignment`) or stop the
pipeline.

## The ladder

| stage (merge token) | what runs | shift found ⇒ |
|---|---|---|
| **m2** (after the m12 merge — first per-frame catalogs) | per-(visit, filter) consensus; every exposure re-measured vs the consensus (tol **2 mas**); consensus tied to VIRAC2/Gaia with the multi-check ladder | **CORRECT, only with `ASTROM_CHECKPOINT_APPLY=1`**: offsets table updated (provenance columns, validated, backed up), im0 `_i2d` mosaics stale-tagged `*_im0_badastrom.fits`, run STOPS (`AstrometryCorrectionRequiredError`) — the crf frames must be regenerated before any further cataloging. **By default (`ASTROM_CHECKPOINT_APPLY` unset) nothing is written**: the run raises `AstrometryCorrectionRequiredError` with the corrections recorded and the message “NOT auto-applied”, and the table and mosaics are left as they are (issue #400) |
| **m3, m4, m5, m6** | same measurement | **RED FLAG**: the solution is frozen after m2; positions come from the same crf GWCS, so a shift here is a real defect (centroiding systematics, seed drag, stale frame). `AstrometryRegressionError`, blocking |
| **m7 cross-band merge** | cross-filter agreement: anchor = filter nearest VIRAC2 Ks (2.149 µm); every filter vs anchor < **5 mas** bulk **and significant** (an offset over 5 mas fails only when it also exceeds 3× its own combined error bar, or the error bar is not finite; an over-tolerance offset the error bar covers is recorded in `unverified`, not in `failures`); matched-pair local residual map, no significant **2″** cell > **15 mas** (error bars mandatory). Plus a recorded, non-gating **residual-field** measurement (below) | `CrossFilterAstrometryError`, blocking, before the merge pools positions |

### What the frozen (m3–m6) per-exposure gate compares against

The gate is a **movement** check, not an absolute-magnitude one: an exposure fails
only when its vs-consensus offset moved since the m2 freeze by more than
`STAGE_STABILITY_TOL_MAS`.  An exposure with no m2 baseline is judged by *why* it
has none:

| m2 state | frozen-stage verdict |
|---|---|
| recorded in m2's `exposures` **and m2 stood behind the number** | delta vs that baseline; > tol ⇒ `AstrometryRegressionError` |
| recorded in m2's `exposures` but **m2 refused its own measurement** — `ok: false`, `unverified: true`, `alias_rejected: true` | **UNVERIFIED**, not a failure and not blocking. m2 corrected nothing from that number, so there is no frozen value to have moved away from; comparing against it manufactures a movement the size of the refused measurement (`_m2_exposure_untrustworthy`) |
| recorded in m2's `exposures` but **m2 measured a number and refused to APPLY it** — `alias_suspect: true` (a #158/#624 antisymmetric alias, certified by construction), or past `MAX_CORRECTION_ARCSEC` with `ok` not false | **UNVERIFIED and BLOCKING**: it goes to `unverified_blocking`, so `passed` is false and the release gate refuses the field. Still not a "movement", but a number exists saying the exposure may be misaligned — the #312 rule |
| recorded in m2's `consensus.skipped` (too few reliable stars — m2 found and reported the defect) | **UNVERIFIED**, not a failure. It never had a frozen solution, so this is its first measurement and cannot be a movement. `all_verified` goes false — see the caveat below |

> ⚠ **`all_verified` is not an enforced gate.** It is written into the checkpoint
> JSON and has **no non-test reader**; `stage_release.py` never opens
> `astrometry_checkpoints/`. Item 0b of `RELEASE_DEPLOYMENT_CHECKLIST.md` asks a
> human to check it. So routing something to `unverified` rather than `failures`
> converts an automatic `AstrometryRegressionError` into a manual checklist item,
> which is a real reduction in enforcement — worth knowing when reading the tables
> above. `unverified_blocking` is the exception and is enforced: it sets
> `passed: false`, which `check_astrometry_checkpoints.py` does read, so row
> three of the table above refuses the field automatically. Automating the walk
> is its own change: the naive rule (`passed is not
> True or all_verified is not True` over every `*_latest.json`) refuses 12 of 14
> fields today, so the triage of those records is the actual deliverable, and the
> gate additionally needs a run token (records carry only `date`, and brick holds
> 89 `checkpoint_m2_*` files), a scope rule for stale `_latest` records from
> abandoned runs, and an assertion that each record's tolerances match the module
> defaults — w51's 60 records were written at `stage_stability_tol_mas: 20.0`
> against a module value of 2.0.
| absent for no recorded reason (new or renamed frame after the freeze) | `AstrometryRegressionError` — fail closed |

Rows two and three exist because of cloudc F182M o002 (issue #626).  All four
dithers of `('2', n, 'nrcb2', 'F182M', '06201')` landed in one parity half of
`build_visit_consensus`, so nothing in the opposite half imaged that sky;
`measure_offset` swept and returned the footprint pair-density ridge at the
search-window edge (9.86″ at a 10″ window, 29.50″ at 30″, 58.23″ at 60″ —
0.97–0.99 of the window every time, contrast 9.0).  m2 wrote `ok=false`,
`alias_rejected=true`, `component=-1` and "recorded, NOT applied", and the
frozen reader admitted the number on `np.isfinite` alone: m3–m7 each reported
"MOVED 9858 mas since the m2 freeze" against frames that read 1–2.5 mas, five
FAILED records nothing downstream can rewrite.  The halves were then assigned by
rank of `n_reliable`; `parity_halves` now alternates by exposure number within
each (visit, filter, vgroup, detector), so those four dithers split 2 + 2.  The
two reader rows stay, because a one-exposure detector still has no partner.

The split between rows two and three is the same one `_checkpoint_passed` draws:
a number m2 could not certify measures nothing and stays advisory, while a
number m2 certified and declined to act on is the loudest evidence of
misalignment there is and must not read as a pass — w51's July F444W record
holds 16 `ok=true` entries at ~29″, and cloudc F410M 16 at ~734 mas with
contrast 4010–4152, the visit whose exposures drizzle 4.06″ out of place.

The middle row exists because of arches F212N (2026-08-02): a snowball storm in
exposure 4 (JUMP_DET 1.2 % → 7.6 %, 261 blobs > 100 px vs 9) cut its source count
~31 % on all eight detectors, m2 skipped all eight and said so in
`consensus.skipped`, and m3 then read them 12–18 mas off the consensus and killed
the m4–m8 chain over a defect m2 had already handled.  The exposure's own data
quality is the thing to investigate; a frozen-solution regression is not what
happened.

## WHERE a frozen-stage failure stops the pipeline

`ASTROM_CHECKPOINT_ENFORCE` — `release` (default) or `stage`.

At `release`, a failure at m3–m6 or at the m7 cross-filter check is **measured,
recorded with `passed: false`, and printed**, and the chain continues. The field
is then refused by

```bash
python scripts/release/check_astrometry_checkpoints.py --field <f>
```

which `stage_release.py` runs before staging. At `stage`, the failure raises
inside the stage that measured it, which is what it did before.

**Why the default moved.** m3 and later cannot change the astrometry — the
solution is frozen, which is what makes a shift there a defect — so the check is
a *measurement* wired up as a *control*. Raising inside the stage bought one
thing, not spending compute on a run that would be refused, and cost three:

* the chain is `afterok`, so one filter's raise discarded every other filter's
  finished stages. cloudef 002 spent ten re-tie iterations reaching m2 and lost
  all of it at m3 (2026-08-18);
* the products an investigator needs were never made, so every diagnosis began
  by re-running the chain to get them back;
* every frozen-stage failure diagnosed so far has been a *comparison artefact*
  rather than movement — the one-sided star restriction (#285), the
  full-set-vs-shared baseline (#430: sickle F335M read 2.23 mas of "movement"
  and 0.637 on the stars both stages carry), the refused-m2-tie inversion (w51
  F140M), the absolute-vs-delta per-exposure gate (brick F115W).

**Nothing is waived.** The stop moved; it did not disappear. The gate fails
closed on a record it cannot read (rc 2) and on a field with no records at all
(rc 3) — a field that never ran the checkpoint is unverified, not verified.
`ALLOW_LATE_STAGE_ASTROM_SHIFT` and `ALLOW_CROSSFILTER_ASTROM_FAIL` still work
as before and are still the only way to make a *failure* non-blocking.  Using
either is now RECORDED: the checkpoint record carries a `gate_override` block
naming the variable, whether it was set, and the justification read from
`<VAR>_REASON`.  `ASTROM_CHECKPOINT_WARN_ONLY=1` is recorded in the same block
and on the same terms, with one difference that follows from what it does: it
demotes every blocking check at every stage, a CORRECTING stage's stop
included, so it is recorded regardless of stage and regardless of `passed`.
The record that needs it most is a passing m2 one -- arches, 2026-08-28, two
F323N corrections demoted, `passed=True correcting=True gate_override=None`,
and the release gate reporting `0 FAILED` (issue #581).  The gate now prints an
`OVERRIDDEN` line for any record carrying a used override, at any verdict; it
does not change the exit code, which stays a separate decision.  Before that, a record walked past and a record that stopped
the chain were byte-identical (`passed: false` on both), so the only trace of a
waiver was one WARNING line in a SLURM log -- which is why brick's m5 F200W
failure could not be attributed two weeks later (issue #258).  The release gate
prints the block beside the failure, and says `not recorded` for records that
predate the field rather than calling them un-overridden.

**m2 is untouched.** It is the one stage where the astrometry can still change:
its response to a measured offset is to correct the offsets table, stale-tag the
mosaics, and have its caller stop the run for regeneration. That is a control
action no later gate can perform, so the deferral does not apply to it.

**The release gate checks that m2's stop was obeyed** (issue #746). It grades no
m2 verdict -- an m2 record on disk reading `passed: false` is an iteration that
was stopped and re-run -- but it does read what m2 MEASURED. A newest-m2 record
still holding corrections at or above the field's floor, with frozen-stage
records for the same filter written AFTER it, is a chain that went on without
the regeneration m2 asked for: rc 1, naming the count and the record. The frozen
stages passing there says nothing, because all they ask is whether the solution
still matches the m2 freeze, and the freeze is the misaligned thing. In the
sanctioned flow the frames are regenerated and m2 re-runs, so the newest record
is the post-regeneration one and carries no corrections; a field that stopped
and is waiting for regeneration still reads rc 3 (its frozen records predate the
new m2). The floor is read from the record's own
`tolerances.correction_floor_mas`, because m2 writes the record BEFORE
`_floor_actionable_corrections` filters the list -- a field at a standing floor
(cloudc, sgrc: 8.0 mas) passes with a non-empty `corrections`. The
consensus->reference tie is exempt from the floor here for the same reason it is
exempt there. On the module-locked channel m2 pools the per-detector corrections
to the offsets table's rows before it floors them, and records the groups in the
record's `pooling` block; the gate floors that same list (the pooled vectors, plus
every raw correction no group covers) and not the per-detector `corrections`, so a
field whose detectors straddle the floor but whose pooled vectors do not is not
refused (issue #1527). A record with no `pooling` block is floored raw.

A typo in the variable enforces at the **stage** — anything that is not exactly
`release` is read as `stage`, so a misspelling costs a stopped chain rather than
a shipped misalignment.

The **consensus→reference** tie is gated the same way, with the same distinction:

| m2 state | frozen-stage verdict |
|---|---|
| tie applied (`apply_ok: true`) | delta vs the reported bulk; > tol ⇒ **re-measured on the stars the two consensi share** (below), and only a delta that survives that raises `AstrometryRegressionError` |
| tie measured but **refused** (`apply_ok: false` — no coherent dense peak, gross sparse-Gaia split, failed per-tile / same-star gate), and the later stage lands **within** tol of it | **STABLE**. A refused tie is still a *measurement*: two readings of the same quantity agreeing is evidence the solution did not move. `apply_ok: false` says the *absolute* tie is uncertified, not that the consensus was free to move — so the pass is kept and the message notes the tie remains uncertified. (sgra F212N: m2 refused 48.49 mas, m3 reads 48.09 — a 0.41 mas delta) |
| tie measured but **refused**, and the later stage lands **beyond** tol | **UNVERIFIED**. It moved, but away from something that was never applied, so this is not a frozen-solution regression. The delta and m2's value are both named in the message; the field's *absolute* tie is the thing to investigate |
| no m2 record at all, and the current tie is **over** `REFERENCE_APPLY_MIN_MAS` | `AstrometryRegressionError` — fail closed |
| no m2 record at all, and the current tie is **under** `REFERENCE_APPLY_MIN_MAS` | nothing recorded — there is no baseline to compare against and no magnitude to report |

The comparison runs on **any finite tie** at a frozen stage, whatever the
current value reads.  `REFERENCE_APPLY_MIN_MAS` (2 mas) gates whether a
correction is worth APPLYING and whether a refused tie is worth reporting;
until issue #398 it also gated the stability comparison, so a tie frozen at
50 mas that a later stage re-measured at 1 mas was never compared and the stage
passed on a 49 mas move.  Two questions, asked separately now: *is this
measurement large* (magnitude, `REFERENCE_APPLY_MIN_MAS`) and *has it moved
since m2* (stability, `STAGE_STABILITY_TOL_MAS`).  The `apply_ok: false` arm
stays magnitude-gated: a sub-2 mas tie that could not be certified is a
sub-floor number and stays out of the blocking list.

w51 F140M (2026-08-02) is the case: m2 measured a **7827 mas** consensus→reference
offset, judged it untrustworthy (`per_tile clean: false`, `swept: true`, a
window-limited histogram peak), refused to apply it, and recorded it in
`unverified`.  m3 then measured a clean **32 mas** same-star tie
(`apply_ok: true`, `swept: false`) and raised
`consensus->reference MOVED 7794.98 mas since the m2 freeze` — the field was
blocked because the measurement got *better*.  Note the failure only fires in
that direction: w51 F162M and F182M, whose m3 ties were *also* refused, passed,
because a refused m3 tie never reaches the baseline comparison at all.

### The comparison is made on the stars both stages have

A delta over tolerance is **not** reported as movement until both ties have been
re-measured over the stars the two consensi share.  Issue #285 restricted the
later stage's consensus to m2's star *list*, but the number it is differenced
against was measured over m2's *full* set — so the stars a later stage cannot
re-detect drag the baseline and nothing else.  From the live sickle records
(2026-08-16), F335M m2 vs m5:

```
m2 over its full 2964 stars    (-0.013, +0.014) mas
m5 over its      2644 stars    (+0.457, +2.194) mas    raw delta 2.230
both over the shared 2642      (-0.013, +1.764) mas -> delta 0.637  PASS
```

Those are the numbers the on-disk records carry, measured before the *stage*
side was restricted as well. With both sides restricted the same two cases read
0.651 and 2.536 — same verdicts, slightly larger numbers, because the stage side
now drops the one or two stars m2 does not carry.

`STAGE_STABILITY_TOL_MAS` is unchanged at 2.0; what changes is which two
numbers it is applied to.  The re-measure runs **only** when the raw comparison
is over tolerance, so a passing stage never pays for it.

It is not a way to get a pass.  It **refuses**, leaving the raw comparison to
raise, when

* m2's pooled consensus catalog is missing or unreadable;
* either consensus holds fewer than `SURVIVOR_MIN_STARS` (50);
* the m2 consensus catalog pools more than one visit — its positions are
  visit-averaged while the stage measures one visit, and on brick F115W that
  substitution alone is 1.7–1.9 mas against a 2.0 mas budget;
* the shared set is below `max(50, SURVIVOR_MIN_FRACTION × max(n_m2, n_stage))`
  — two 90,000-star catalogs sharing 0.07% of their stars clear any absolute
  floor while saying nothing about each other;
* either re-measure returns a non-finite tie, sets `apply_ok: false`, or had to
  **sweep** its window — a measurement the estimator declined to sign cannot
  overturn a blocking failure;
* the two re-measures used different estimators (`bulk_source` `same-star` vs
  `histogram`), whose difference against a dense reference is several mas of
  method rather than a shift.

Matching is mutual (`_mutual_match_mask`) at `SURVIVOR_MATCH_TOL_MAS` = 150 mas,
mirroring `build_visit_consensus(restrict_radius=0.15")`, which is what produced
the stage consensus in the first place.

The record grows `visits[].symmetric_baseline`: both ties on the shared stars,
`delta_mas`, `raw_delta_mas`, the three counts, the floor, `bulk_source`, the
refusal `reason`, and `mag_split` — the median magnitude of the kept and dropped
stars. The intersection is a **biased sample** and the direction is not fixed:
sickle's F335M drop-outs are ~1.1 mag fainter than its survivors, its F187N
drop-outs ~1.9 mag brighter (1.86 as `mag_split` records it). It characterises
the **m2 side only**, so the stars the later stage carries and m2 does not are
not described. Displacement confined to the stars a later stage
drops is not visible to this comparison; that is a real reduction in coverage,
and `mag_split` is what makes the skew visible to whoever reads the pass.

## A VIRAC2-framed field stops when its reference catalog is missing

The checkpoints load `{basepath}/catalogs/gaia_virac2_refcat*.fits` (or
`ASTROM_REFCAT`).  Without it they still run, and what they check collapses to
internal consistency: the exposures agree WITH EACH OTHER, and nothing says
where that agreed frame sits on the sky.  A field can reduce, pass every check,
and ship arcseconds off — proposal 1939's sgra mosaics sat ~14.8″ from VIRAC2
with its offsets table unread.

So a field whose `ALIGNMENT_CONFIG` declares **VIRAC2** now raises
`MissingReferenceCatalogError` rather than printing and continuing.  The scope
is deliberate, and measured (2026-08-20): every VIRAC2-framed field carries a
refcat today except a newly-registered one, and no Gaia-framed field carries
one at all, so the gate stops the field that needs stopping and leaves m4, m92,
ngc6397 and w51 running as before.

Build the missing catalog with

```bash
python -m jwst_gc_pipeline.reduction.build_gaia_virac2_refcat_byquery \
    --base <basepath> --epoch <YYYY.Y> --ra <deg> --dec <deg> --radius <deg> \
    [--obs-token <NNN>]
```

`--obs-token` stamps `_o<NNN>` into the filename, which is what `pick_refcat`
matches on to give each observation its OWN catalog in a shared field
directory.  A field whose observations share one directory (the treasury tiles,
gc2211) needs it: an untokened catalog is handed to every observation alike,
and for pointings arcminutes apart that is the wrong sky — the way gc2211 o023
took a −9.28″ correction.

A directory shared by two proposals (ngc6334: 7213 and 6778, which also share
observation `001`) needs `--proposal-token <PPPP>` instead, which stamps
`_j<PPPP>` before any observation token (`..._epoch2024.68_j6778.fits`).
`pick_refcat(cands, field, proposal=...)` prefers `_j<proposal>_o<NNN>`, then
`_j<proposal>`, then `_o<NNN>`, then an untokened file, and never falls back to
another proposal's `_j` file.  `_j<proposal>` outranks `_o<NNN>` even for the
matching observation, because the proposal fixes the epoch and footprint and an
observation number alone does not (7213 and 6778 are both `001`).  It refuses
(naming the files and the fix, rename or `ASTROM_REFCAT`) several `_j<proposal>`
files with no observation token for one proposal, and, for a proposal in
`naming.SHARED_TREE_PROPOSALS`, several untokened candidates or several
`_o<NNN>` candidates for the run's observation; before this, the newest-sorting
name won and 6778 was tied to 7213's epoch-2026.30 file (#818).  Proposal ids
are 4 or 5 digits (`_j6778`, `_j10678`); `--proposal-token` rejects any other
spelling.  On a shared tree build with `--proposal-token`, not `--obs-token`:
the `_o<NNN>` name is the same for both proposals.  Among several `_j<P>_o<NNN>`
(or several `_o<NNN>` off the shared tree) the last in sorted order wins, as
before.  The ngc6334 `fields.yaml` entries name the `_j6778` / `_j7213` files.

`ALLOW_CONSENSUS_ONLY_ASTROMETRY=1` runs without one, for a deliberate first
look at a field whose catalog has not been built.  It never lets a run borrow
another observation's catalog: `pick_refcat` refuses that separately, override
or not.

Absent `symmetric_baseline` means the re-measure never ran — the raw comparison
passed, or the stage is a correcting one, or there is no reference catalog, or
the tie is non-finite, or m2 refused its own tie.  A tie under
`REFERENCE_APPLY_MIN_MAS` used to be on that list and no longer is (issue
#398): the comparison runs at any magnitude, so a small current value reaches
the re-measure like any other.

The check removes a *baseline artefact*; it does not soften the gate. sickle
F187N m3 fails either way — 2.342 mas raw, 2.536 mas on the shared stars at
this head —
because there the drop-outs are brighter than the survivors and carry no
artefact to remove.

Stage-name mapping: the user-facing plan's "m1 pass" = the repo's m12 phase
(iter1+iter2); its merge is labeled **m2** — that is the correcting
checkpoint.  "m2..m5" of the plan = merge tokens m3..m6 here.  "m6
cross-filter" = the m7 cross-band merge.

## The m7 cross-band seed health check (issue #981)

`_build_crossband_seed` confirms a position only when `min_filters` bands detect
it within `manual_crossband_seed_max_sep_mas` (30 mas). On a two-band target
such as gc-treasury (F212N, F480M), bands registered worse than that radius
confirm almost nothing: o111, o113, o063 and o138 sat 66-272 mas apart and the
seed held only a small fraction of the good detections (about 0.003-0.05 on the
collapsed tiles checked, 0.69-0.82 on the healthy ones; 7 tiles, measured with
the earlier pooled `n_seed / min(n_good)` form; not re-measured on all 68).
On the 68 two-band gc-treasury tiles the pooled form gives 0.63-0.82 while a
per-band count over each band's *own* `n_good` gives 0.28-0.63 (six tiles, o042,
o043, o045, o069, o070 and o076, at 0.282-0.298, under the 0.3 floor), because
the band with more good detections (F212N on 65 of the 68 tiles, F480M on 3)
has detections the other band can never confirm. The
two forms therefore agree only for bands of equal depth, and the per-band count
uses the smallest band's `n_good` for every band (below).

For each band the build counts the detections (summed over modules) that sit in
a cluster the seed kept and divides by the smallest band's good-detection count,
capping at 1. The smallest
band fraction is the seed's health, so with three or more bands a single
mis-registered band is flagged even when the others agree with each other (a
pooled seed-size over smallest-band-count would not see it). Below
`manual_crossband_seed_min_frac` (0.3) the build prints one
`WARNING [m7] crossband seed collapsed` line per process, naming the counts, the
per-band fractions and the worst band. A coarse offset between the worst band
and the highest-S/N other band (offset-histogram stacking in a 0.3 arcsec
window; skipped under 200 pairs) is printed and stored only when the
measurement reports a coherent peak; a pair registered further apart than the
window gives the highest noise bin, which is reported as "no coherent peak",
with `offset_ok` False and the contrast in the JSON. The numbers are stored in
the seed table meta (`SEEDFRAC`, `SEEDCOLL`, `SEEDNGD`, `SEEDOFFX`, `SEEDOFFY`)
and in `crossband_seed_manual<obs>.health.json` beside the seed.
`manual_crossband_seed_collapse_action` is `warn` (default) or `raise`
(`CrossbandSeedCollapsedError`, after the files are written).

There is no wider-radius fallback: the repair is the reference tie (#921,
#1198). The offset is a diagnostic confined to its window. The m7 cross-filter
checkpoint above and `registration_failsafes.py --scan` remain the authority on
registration; the seed check stops earlier, before the m7 compute is spent.

## The cross-filter residual field (m7, measurement only)

**Release-gate staleness of the m7 record (issue #1237).** The record has no
filter, so the gate dates it against the newest m2 of its OWN observation from
any filter (for a joint `_o002-998` token, the newest m2 of either
observation). Another observation's m2 never supersedes it. Only a record with
no observation token falls back to the field's newest m2.

Alongside its two gates the m7 checkpoint MEASURES the coherent,
position-dependent part of each filter-to-anchor residual
(`measure_residual_field`), stored as `filters[i]["field"]` in
`checkpoint_m7_crossfilter_*.json` and printed as one `ASTROM CROSSFILTER
FIELD:` line per filter. **Nothing gates on it**; the two tolerances above are
unchanged.

**Brightest-K anchor tie (issue #1212, off by default).** The anchor's tie to
VIRAC2 uses every reliable star of the anchor's vetted catalogue. Most of the
faint ones have no Ks-selected counterpart, so on gc2211 o046 F200W the offset
histogram is mostly chance pairs, the contrast falls under the floor and the
tie is refused although the brightest 10-40k stars tie at 13-15 mas. (Counts
measured by the PR author, not independently replayed: 124,866 reliable stars
against 16,661 reference rows in the footprint; contrast 13.0 on the brightest
10k and 5.8 on the brightest 40k. The on-disk o046 m7 record holds the failing
contrast, 2.235, but not these counts.) Setting
`CROSSFILTER_ANCHOR_BRIGHT_C=<c>` (or `--anchor-bright-c` on
`run_astrometry_checkpoint.py --crossfilter`) ties the anchor on its brightest
`K = clamp(c * n_ref_in_footprint, 5000, n_reliable)` stars instead, where
`n_ref_in_footprint` counts the reference rows inside the anchor catalogue's
bounding box. Brightness is the first of `flux`, `flux_fit`, `mag` that has a
finite value among the reliable stars (masked entries count as NaN; NaN ranks
faintest). The tie must also hold on the brightest `K/2`, with both
`vs_full` checks coherent and the two bulks within 5 mas; a tie that appears at
one `K` only fails. The record then carries `anchor_sample` (`n_reliable`,
`n_used`, `K`, `K_half`, `c`, `n_ref_in_footprint`, `column`,
`k_vs_half_sep_mas`, `agree_tol_mas`, rule) and `anchor_reference_tie_half`.
The per-filter-vs-anchor checks keep the full reliable sample. With the
variable unset the record and verdict are unchanged. The release gate and the
monitor do not read `anchor_sample`, so a restricted-tie PASS is visible only in
the record itself; `CROSSFILTER_ANCHOR_BRIGHT_C` is listed in the monitor's
`SAFETY_OVERRIDES` for that reason (it applies to every module and field of the
job that sets it).

What a restricted-K PASS certifies. It certifies that the brightest K stars,
taken as a group, are registered to VIRAC2, and that the answer does not depend
on K. It does not certify spatial uniformity: K/2 is a nested subset of K, so an
offset that applies to part of the footprint passes both. On the synthetic
anchor of the PR's tests (600 bright, 4,800 faint) a shift of the western half
of 30, 60 and 150 mas relative to the reference all pass (K/2 separation 1.4,
1.3, 0.12 mas, measured by the reviewer; a 400 mas shift does fail via the K/2
disagreement); `test_anchor_tie_pass_does_not_certify_spatial_uniformity` pins
this. The per-tile grid had the same blindness to a seam before this switch, so
the switch adds no spatial coverage, and it does not gate the tie's magnitude
either. A sample-size- or magnitude-dependent offset of roughly 8-10 mas or more
between the brightest K/2 and K is caught (reviewer probe: 8, 14 and 30 mas
fail; 0 passes). Whether this becomes the gate's definition of
a coherent anchor tie (Q23) is a maintainer decision; validate it on the other
fields' vetted catalogues (the step-5 sweep, not yet run) first.

**Record names (issue #1254).** The m7 check runs once per merge module, so
each module writes its own record: `checkpoint_m7_crossfilter_<module>_oNNN`
(`nrca`, `nrcb`, `merged`, ...). Before this, all modules shared
`checkpoint_m7_crossfilter_oNNN` and the last one replaced the earlier
`_latest`, hiding an nrcb FAIL behind a merged PASS. The release gate grades
every module's latest record. A legacy module-less record is still graded. Its
module is inferred from its `context` (`"<target> <module> [m7]"`, the
lower-case word before the bracket) and it is treated as superseded only when a
record for that same module and observation token exists that is at least as
new. A run restricted to one module therefore cannot hide a legacy failure of
another module. If the module cannot be inferred the record is always graded.
The gate prints a graded legacy record as e.g. `m7_crossfilter/nrcb(legacy)/o002`.

It exists because both gates are structurally blind to that term:

* `CROSSFILTER_TOL_MAS = 5.0` is on the **bulk**, which is ~0 for a field whose
  mean is zero by construction;
* `LOCAL_CELL_TOL_MAS = 15.0` at `LOCAL_CELL_SIZE_ARCSEC = 2.0` does not merely
  fail to reach significance — on a dense field the reliability cut leaves ~1.2
  stars per 2″ cell against `LOCAL_CELL_MIN_STARS = 10` (measured on brick
  F212N/F182M), so the map returns `n_cells = 0`. An injection sweep on Brick
  geometry never trips it at any amplitude up to 30 mas/arcmin.

  That silence used to score as a **pass**. It is now reported as
  **unverified**: `run_crossfilter_checkpoint` records `unverified` and
  `all_verified` (matching `run_visit_checkpoint`) and prints
  `ASTROM CHECKPOINT [m7-crossfilter] COULD NOT VERIFY:` per entry. Three
  situations produce one — an empty map, a map with fewer than
  `LOCAL_CELL_MIN_CELLS` (4) populated cells, and a bulk tie that skipped the
  local map entirely (swept, or ≥ 100 mas). None is a *failure*: measuring
  nothing is a coverage fact about the field, not evidence of a misalignment,
  and failing it would block every dense field on a cell size that cannot work
  there.

  **`all_verified` still has no non-test reader** — `stage_release.py` never
  opens `astrometry_checkpoints/` and `monitoring/scan.py` globs `checkpoint_m2_*`
  only — so today this buys a printed line and a JSON field a human may read.

New `tolerances` keys: `field_cell_arcsec` (45″) and `field_min_stars` (40) —
cells large enough to hold hundreds of stars, so the per-cell SEM falls far
below the signal.

Every amplitude in the `field` block is **per-component** (per axis), recorded
as `rms_convention`; the only 2-D vector magnitude is `max_cell_off_mas`. Keys:
`rms_mas`, `median_sem_mas`, `coherent_mas` (= `sqrt(rms² − <sem²>)`, the
number to quote), `rms_after_affine_mas`, `affine_absorbed_fraction` with its
`affine_absorbed_chance` (`6/(2n)`) and `affine_absorbed_adjusted`,
`gradient_mas_per_arcmin` (Frobenius norm of the fitted 2×2 Jacobian),
`n_pairs` / `matched_fraction` / `match_radius_mas`, and
`n_cells` / `n_cells_in_bbox` / `n_cells_dropped`.

Brick m7, 45″ cells, per-component rms: F212N/F187N 0.54, F405N/F466N 0.51,
F182M/F187N 0.98, F212N/F182M 1.40, F212N/F405N 2.50, F182M/F466N 2.53,
F212N/F200W 3.42, F182M/F115W 4.47 mas — 7–45× the per-cell SEM. This is the
field-wide astrometric floor; see issue #296 for what causes it and #299 for
the correction.


## The per-filter JWST consensus catalog

The consensus is MEASURED per `(visit, filter)` -- detecting that one exposure
is misaligned means comparing it against its own visit's other exposures -- and
then POOLED across visits into one catalog per filter, written at m2 as
`catalogs/<filter>_consensus.fits`.  That catalog is what the rest of the
pipeline ties to; see [`../../docs/JWST_CONSENSUS_CATALOG.md`](../../docs/JWST_CONSENSUS_CATALOG.md).

## Trailed exposures (`exposure_trail.py`, record only)

An exposure with a tracking error smears its stars along one sky direction.
The offset estimators read that as a displacement, so a trailed exposure can
only appear as a correction (gc2211 o023, #484/#733).  At a correcting stage
the checkpoint therefore also reads the pixels of each frame: the median
adaptive Gaussian-weighted second moments (sigma, axis ratio, sky position
angle) of the brightest isolated reliable stars, compared with the same
detector's other exposures of the visit, visit group and filter.  An exposure
is flagged when at least half of its graded detectors (and at least two) exceed
the thresholds and their sky position angles agree.

The result is the per-visit `trail` block of the record.  It is **advisory**:
it prints one line per flagged exposure and gates nothing, because the
thresholds in `exposure_trail.py` are provisional until they have been read
over the fields on disk.  A frozen stage does not re-measure; the m2 record
holds the reading, and a record without the block was not measured.
`TRAIL_REVIEWED` holds exposures a person has inspected and kept.  Excluding an
exposure remains a manual edit of `reduction/exposure_exclusions.py`.

Limits of the reading:

- **`ok` means "not distinguishable from its siblings", not "round".**  Each
  exposure is compared with the median of its siblings, so once more than about
  half of a group's exposures trail, the median is itself trailed.  Replaying
  the grader on 8 detectors at a common sky angle, trailed exposures are
  flagged up to k = 2 of 3 or 4, 3 of 5 or 6, 4 of 8 and 6 of 12; beyond that
  every exposure reads `ok` ("0 of N graded detectors over threshold").  gc2211
  groups have four exposures, so 3 of 4 trailed reads `ok`.  The per-detector
  rows keep `sigma` and `axis_ratio` for a later absolute reading.
- **An unmeasurable frame is not a clean one.**  A frame is measured from at
  least 30 isolated reliable stars (isolated against every catalogued source)
  whose 29x29 px stamp is finite and whose moments converge; the cut to the 400
  brightest is made after those checks.  On a dense field few stars qualify.
  The checkpoint prints one line per visit when fewer frames were measured than
  exist, and the block carries `n_measured` and `n_frames`.
- The frame named in the catalog's `FILENAME` is resolved through the
  /blue <-> /orange spelling helper (`astrometry_utils._resolve_existing_path`).
  A frame whose ASDF block cannot be read (including a YAML syntax error) is a
  `cannot_measure` reason, not an exception.
- The moments are tested at PSF sigma 1.0 px and 1.6 px.  Not tested, and not
  expected to work, below about 0.8 px (undersampled short-wavelength filters).
- The pixels are re-read at every correcting-stage run (m1, m2 and m12).

## The consensus measurement (`visit_consensus.py`)

1. Reliable-star cut per exposure catalog (qfit ≤ 0.1, S/N ≥ 10, excluding
   replaced-saturated fits).
2. Anchor = exposure with the most reliable stars; every exposure's offset to
   the anchor measured with `measure_offset` (histogram + **sweep**, so a 20″
   shifted exposure is found).
3. Exposures shifted into the anchor frame, stars associated
   (`search_around_sky` nearest pair — unambiguous only BECAUSE the relative
   offsets were removed first), consensus = per-star median over
   ≥ 2 exposures.
4. Consensus frame re-centred by the **median** of the per-exposure offsets
   (the median limits the pull of any one bad exposure).
5. Every exposure re-measured against the consensus; misaligned = off > 2 mas
   AND significant vs the peak error bars.

### Wide windows: capped bin, significance gate, and what it refuses (#1232)

`measure_offset` histograms each window at `_window_bin_arcsec`, which is
`window/150` capped at `MAX_WINDOW_BIN_ARCSEC` (0.1″): the 3″ and 10″ windows
keep their bins (0.02″, 0.067″), the 30″ and 60″ windows read 0.1″ instead of
0.2″ and 0.4″, so a true 20–30″ tie in a dense field is no longer diluted below
the contrast floor.  A finer bin lets a noise maximum read contrast 5–9, so at
windows above `SIGNIFICANCE_GATE_MIN_WINDOW_ARCSEC` (15″) `ok` also needs
`peak_significance >= min_peak_significance` (a trial-corrected Poisson
significance against the local background).  Window choice stays on contrast;
when the winner is refused by the floor, the highest-contrast NARROWER window
that passes its own gate and reads the same peak (within 100 mas or 3000 × the
bin) is reported instead.

Consequences for existing records and readers:

* Contrasts recorded at 30″ and 60″ before this change were read at the coarser
  bins and are not comparable (the cloudc F182M "contrast 9.0" above is such a
  value).  A noise peak above 15″ can now read contrast 5–9, so a contrast
  check alone no longer separates it; per-exposure records carry
  `peak_significance`, `min_peak_significance` and `bin_arcsec` next to
  `contrast` for that reason.
* `measure_offset_grid` (per-tile `clean`, `per_tile_ok`, `apply_ok`), the
  Gaia-sparse cross-check of `measure_reference_tie` (`sparse_untrustworthy`
  now also follows a significance refusal), `visit_consensus`'s sparse arbiter,
  `bulk_astrometry_update` and `multiepoch_pm.affine_tie` all read the default
  sweep, so a noise peak above 15″ that used to read `ok` is `ok=False` there.
  Existing checkpoint records may flip on re-measurement.
* Measured limits (simulated uniform fields, default sweep; not real data):
  50 pairs of independent 50″ fields read `ok` 1 time (base 50); at 0.3″
  scatter a 20–30″ true tie reads `ok` in 11 of 24 fields (7 within 150 mas of
  the truth) against 24 of 24 at the base (11 within 150 mas).  Scatter of
  0.04–0.1″ is unaffected.  The 3″/10″ fallback windows have no significance
  test of their own, which is where the one noise `ok` came from.
* The alias-probe fixtures of `test_reference_tie_unswept_sparse_alias.py`
  reach the probe only on a selected seed; the usual route of the same regime
  is the wide-window significance floor (`wide_window_case`).

## The reference tie (`measure_reference_tie`) — five checks

A and B are independent measurements; C compares them, and D and E test the
same peak for stability.  Agreement among all five is therefore weaker evidence
than five independent checks would be.

* A: `measure_offset` vs the full (dense **VIRAC2**) refcat, sweep on — **this is
  the reference tie**;
* B: vs the sparse Gaia-only subset — a **diagnostic** cross-check;
* C: `agree_across_references` (A vs B).  In the GC **Gaia is the frame, never the
  reference catalog, and is too sparse to BLOCK** (memory: `gc-gaia-frame-not-catalog`;
  Gaia↔VIRAC2 agree ~2.3 mas over the Brick, so a fine ~5–10 mas split is a JWST-side
  population effect).  Two tolerances:
  * **fine** (`REFERENCE_AGREE_TOL_MAS`, 5 mas) — recorded as `cross_reference.agree`,
    **diagnostic only**;
  * **gross** (`REFERENCE_CROSSCHECK_GROSS_MAS`, ~100 mas) — `cross_reference_gross_ok`;
    the only cross-check that gates `apply_ok`, catching a spurious/window-limited
    VIRAC peak (brick-1182 v001 ~700 mas tell);
* D: the SPATIAL map must be clean.  Two estimators, and `per_tile_source` in the
  record says which one gated:
  * `same-star-region` — `same_star_region_map`, used whenever A′ verified the tie
    is small enough for unambiguous pairing.  Per ~45″ region it tests the median
    pair residual (bulk removed) against a tolerance at 3σ, **and** the region's
    match COVERAGE, so both seam classes are covered: one inside the match radius
    (brick-1182 F200W's ~90 mas strip) and one beyond it (brick-1182 v001's ~20″
    half-mosaic, which keeps its sources and loses its pairs).

    **Residual tolerance is ADAPTIVE, not a fixed 15 mas (issue #965 item 3).**
    VIRAC2's own per-star scatter (~40 mas) plus 12.7 yr of proper-motion
    propagation gives every 45″ cell a median residual of 9-16 mas and a 90th
    percentile of 16-38 mas even on a perfectly registered frame — five
    gc-treasury tiles (o075/o077/o080/o084/o087) stopped at m2 on exactly this
    noise while their exposures agreed to ≤6.4 mas. `same_star_region_map`
    (`tol_mas=None`, the default) now sets the tolerance from THIS TILE'S OWN
    cell-to-cell spread: `max(REGION_TOL_FLOOR_MAS, REGION_TOL_K * mad)`, where
    `mad` is the 1.4826-scaled median absolute deviation of the tile's own
    bulk-removed `resid_off_mas` — robust to the 1-2 outlier cells a seam or a
    noisy tile contributes (MAD's breakdown point is 50% of the cells), so a
    seam does not inflate the threshold meant to catch it. `REGION_TOL_K = 3.0`,
    `REGION_TOL_FLOOR_MAS = 30.0` mas were calibrated by replaying every
    measurable `per_tile_same_star` record in the live `checkpoint_m2_*.json`
    history (127 tile/filter/visit records, 2026-09-25): of 115 that fail the
    old fixed-15-mas rule, this tolerance alone clears 102, the item-2 exemption
    below accounts for 11 more, and the 2 that remain are a borderline
    same-star sigma (2.13 mas, just over the item-2 bar) and a genuine
    uncovered-cell coverage failure (untouched by this tolerance). Raising the
    tolerance can only clear flags, never add them, so no record that passed
    the old fixed rule newly fails. The applied value, its source
    (`"adaptive"`/`"fixed"`), and the measured `cell_resid_mad_mas`/
    `cell_resid_median_mas` are recorded on every `per_tile_same_star` map.

    **A small, well-measured bulk with few flagged cells is RECORDED, not
    BLOCKED (issue #965 item 2).** A separate, ratio-based exemption
    (`REGION_BULK_DOMINANCE_RATIO`, issue #921) already lets a dirty region map
    through when the bulk DOMINATES the worst cell, but only engages once the
    bulk is ≥ 20 mas, so a genuinely small bulk (o075/o080/
    o084/o087: 4.1-8.1 mas, 2026-09-25) had no exemption at all even when the
    same-star refinement measured it to ±1.6-1.9 mas, with 1-2 of 26-28 cells
    (3.6-7.1%) over the adaptive tolerance. When the same-star bulk sigma is
    ≤ `REGION_SMALL_BULK_SIGMA_TOL_MAS` (2.0 mas) and at most
    `REGION_SMALL_BULK_MAX_FLAGGED_FRACTION` (10%) of the region's cells are
    flagged, and no cell is UNCOVERED (a coverage failure never gets this
    exemption, regardless of the bulk's precision — see below), the tie's
    `apply_ok` is TRUE and the bulk correction is applied; the region map's own
    verdict is written to `reference_tie.region_map.status =
    "recorded_nonblocking"` rather than `"blocking"`, alongside the thresholds
    used and the measured sigma/flagged-fraction, so the map stays visible as a
    diagnostic. `_spatial_gate_detail` prints it at every call site (CORRECT,
    the sign-off rejection, and `unverified_blocking`), and the release gate
    (`check_astrometry_checkpoints.py`) RE-DERIVES the demotion from the
    record's own `n_flagged`/`n_measured`/`same_star_sigma_mas`/`n_uncovered`
    rather than trusting the stored `status` string: a `"recorded_nonblocking"`
    that checks out prints as a non-blocking `REGION MAP DEMOTED (verified)`
    line, and one that does not (a stale record, a hand-edit, or a number that
    slipped past the exemption) prints `REGION MAP DEMOTION UNVERIFIED` and
    REFUSES the release. The coverage arm is deliberately EXCLUDED from this
    exemption: an uncovered
    cell means a region was displaced past the match radius (brick-1182 v001's
    class), which has nothing to do with reference noise and must keep
    blocking no matter how precisely the bulk elsewhere is measured.

    Coverage is counted three ways, because the plain "pairs inside the 0.3″
    match radius per source" count misses a displaced region twice over (both
    measured in the #667 review, on cloudef F210M vs VIRAC2 with a 20″
    displacement injected):
    * over **tight** pairs (within `REGION_TIGHT_PAIR_MAS`, 50 mas).  Against a
      GC-density reference (~7 stars/arcsec², ~2 candidates inside the match
      radius) a displaced source does not lose its pair, it finds a DIFFERENT
      star, and the region keeps 0.55 of its expected pairs — over the 0.3 bar.
      Those replacements are chance matches spread over the whole radius, so the
      tight count reads ~0.07 of expected where the all-pair count reads ~0.86;
    * over **all** pairs inside the match radius — the count that fires against a
      SPARSE reference, where a displaced region finds nothing to pair with;
    * over contiguous **groups** of cells too small to judge alone.  A 20″
      displacement never fills a 45″ cell: each straddling cell keeps its
      undisplaced half's pairs and clears the bar, and the fully-displaced cells
      predict fewer than `min_stars` pairs and get no verdict.  A connected group
      of such starved cells is tested against the same two bars once their summed
      expectation reaches `min_stars` — no new tunable.

    **The prediction is bounded by the reference count too (issue #1191).**
    A pair needs a reference partner, and `local_residual_map` keeps a pair
    only when that partner is unique, so a cell's pairs are bounded by its
    reference stars, not by its JWST sources.  The per-source rate over-predicts
    where JWST resolves far more stars per reference star than the field at
    large (the Sgr A* nuclear cluster: on the sgra F212N consensus, cells (4,1)
    and (5,1) held 13 and 20 tight pairs against 72 and 67 predicted per source,
    while their tight pairs per reference star, 0.034 and 0.042, sat within the
    0.034-0.056 of the neighbouring columns).  Each
    cell's expectation is therefore `min(n_sources * rate_per_source,
    n_ref * rate_per_reference)`, on both the tight and the all-pairs arm, with
    `n_ref` the reference stars inside the footprint grid
    (`n_ref_in_footprint`, `coverage_rate_ref_all`, `coverage_rate_ref_tight`).
    The minimum only lowers a prediction, so no cell that is covered without it
    becomes uncovered.  A single-cell entry of `uncovered_cells` records `n_ref`,
    `expected_pairs_src`, `expected_pairs_ref` and `ref_bound_applied` (covered
    cells have no entry, and group entries carry none of the four).  A cell that was uncovered on
    the source count and that the reference count leaves too thin to judge
    (fewer than `min_stars` expected pairs) is no longer called displaced; it is
    listed in `ref_bound_untestable_cells` and counted in
    `n_ref_bound_untestable` (as a share of the source cells,
    `ref_bound_untestable_fraction`; the limit used is `ref_untestable_limit`;
    an entry of `ref_bound_untestable_cells` holds only `ix`, `iy`,
    `n_sources` and `n_ref`).  When those cells exceed
    `REGION_REFERENCE_UNTESTABLE_FRACTION` (15%) of the source cells the map is
    `clean=False` with `ref_too_sparse` set and the reason "reference too
    sparse to test coverage"; like an uncovered cell, that verdict is excluded
    from the bulk-dominance and small-bulk exemptions.
    `same_star_region_map(..., ref_bound_coverage=False)` reproduces the
    source-only prediction.

    Stated limit: a displaced region whose cells cannot between them predict
    `min_stars` (40) pairs is not separable from noise by a matched-pair
    statistic and is NOT caught (a 2% corner of a footprint predicts ~24 pairs
    and reads clean).  `n_skipped` / `skipped_expected_pairs` record how much of
    the field got no coverage verdict, so a `clean=True` over silently unchecked
    cells is distinguishable from one over a field that was checked.  A cell
    whose prediction clears `min_stars` and that is not lost by the coverage
    bar, but that holds fewer than `min_stars` matched pairs and so was never
    measured (typically because the opt-in `REF_SIGMA_CUT_ENABLE` sigma cut
    removed some of them), is counted in `n_skipped` as well as in
    `n_dropped_by_cut` and named in `dropped_by_cut_cells`
    (`reason="dropped_by_cut"`).  Before this it appeared in no list and the
    map read clean as if it had been checked.  It is an unverified cell, not a
    flagged one: like any skipped cell it does not by itself change `clean`.  The
    reference bound adds to this limit: where a cell's reference count predicts
    fewer than `min_stars` pairs (the thin-reference nuclear-cluster core), a
    displaced region is NOT caught either.  At nuclear-cluster density (sgra F212N
    cell (4,1): 8640 sources, roughly 4 per arcsec²) the all-pairs arm cannot
    stand in, because a displaced JWST-dense region finds chance partners for
    most of its few reference stars; at lower crowding it does fire (a 100″
    block at 2 extra JWST stars per field star, reference thinned to 0.25, is
    reported uncovered on the all-pairs arm in synthetic maps).
    **Accepted recall cost of the bound (decision of 2026-11-14).**  The bound is
    a minimum of two noisy predictions, so it is biased low even in an
    uncrowded field: a cell that keeps 30-35% of its pairs moves from uncovered
    to covered, so the effective retention bar sits a few points below the 30%
    `REGION_COVERAGE_FRACTION`.  Measured on synthetic uniform fields (a
    displaced box of 15, 30, 45 or 70″, 3″ past the match radius; 0.04-0.25
    stars/arcsec², reference completeness 0.25-1; 15 seeds; not real data),
    the maps flagged not-clean fell from 692 to 648 of 1620 injected maps
    (44 lost, 0 gained, about 6% of the detections).  By box: 15″ and 30″ are
    never detected beyond the control level by either prediction; 45″ falls
    from 232 to 190 of 405; 70″ from 392 to 390 of 405.  The false-positive
    rate is unchanged (34 of 405 undisplaced controls are dirty with and
    without the bound).  A cell-sized or larger displaced region stays caught
    (287 of 288 displaced crowded-block maps).  "No covered cell becomes
    uncovered" therefore does not mean detection is unchanged: a few cells that
    were tested and covered also become unchecked (counted in `n_skipped`, and
    outside the guard above, which counts only previously uncovered cells).
    `n_uncovered` counts entries, not regions: when the tight arm, starved by
    the bound, adds a group entry over cells the all-pairs arm already lists
    singly, it can read one higher than without the bound (29 of 1440
    synthetic crowded-block maps); the set of uncovered cells never grows;
  * `histogram-grid` — `measure_offset_grid`, used on a swept or otherwise
    unverified tie, where matched-pair statistics have no standing and the
    histogram is the only estimator that works, **and** whenever the region map
    is not `measurable` (fewer than 4 regions reach 40 matched pairs — a
    reference too sparse to fill a 45″ cell, which is what a real Gaia-only
    reference wrongly flagged `dense=True` looks like).  `measurable: False`
    never reads as a pass.
  The histogram grid is always measured and recorded in `per_tile`; on a small tie
  it is a diagnostic, because over a tile holding ~100 reference-matched stars the
  bin holding the true tie holds only a handful of counts — measured on cloudef
  F210M at nx=ny=6, 3″ window: 0–5 pairs out of the 13k–300k in the window, beaten
  by another bin in 22 of the 36 cells (margin −4 to +4 counts), and in four of
  those the winner sits 0.93″–5.95″ away (issue #610);
* E (bands overlapping VIRAC2, 1.0–2.5 µm): flux-cut source-by-source residual
  (both catalogs bright-cut until the estimated spacing ≥ 3× the match radius,
  then `local_residual_map` — which itself REFUSES to run without a verified
  small global tie).

**The region-map grid is FOOTPRINT-ALIGNED, not a fixed RA/Dec-axis grid
(issue #989).** `local_residual_map`'s plain grid anchors at `min(ra),
min(dec)` of the matched stars and steps by a fixed `cell_arcsec` (45″ for
`same_star_region_map`) — so unless a footprint's extent happens to be an
exact multiple of the cell size, the last row/column is whatever remainder is
left over, not a full cell. A NIRCam mosaic is a rotated rectangle (roll angle
essentially never a multiple of 90°) whose RA/Dec-axis extent essentially
never divides evenly: gc-treasury o084 F212N measures 145.3″ × 356.1″ against
45″ cells (3.23 × 7.91 cells), so the last column is a ~10″ sliver. That sliver
still collects whatever stars the rotated footprint's corner puts inside it —
46 matched pairs against a tile median of 236 — and 46 heavy-tailed pairs read
as a false 57 mas "seam" that blocked the tile's m2 reference tie. Every other
low-count flagged cell across the fleet fell in the SAME edge column (`ix` at
its max), which is the tell that this was a binning artifact, not a spatial
one, before it was fixed here.

`footprint_aligned_grid` (`astrometry_offsets.py`) fits the minimum-bounding-
rectangle angle of the footprint (rotating calipers over its convex hull,
`_min_area_rotation_deg`) directly from the star positions passed to it — no
WCS of any kind, so this cannot run afoul of Rule #2 above — and sizes each
axis so `round(extent / cell_arcsec)` cells divide that extent EVENLY, with
`actual_cell_size = extent / n`. There is no remainder left to collect a
sliver, at any rotation, including a footprint that turns out to already be
axis-aligned (the fitted angle then comes out near a multiple of 90°, and the
grid is the plain one up to the even-division rounding). It falls back to the
plain grid — `footprint_grid.ok = False`, with a `reason` — when fewer than
`REGION_FOOTPRINT_ALIGN_MIN_POINTS` (20) positions were given to fit a
rotation from; this is recorded, never silent.

`align_to_footprint` defaults differently per caller, decided once here so it
does not need re-deciding at each call site:
* `same_star_region_map` (the m2/m7 gate this fix targets): **`True`** by
  default. Its 45″ cells are large enough that a remainder sliver is a
  sizeable fraction of one cell's population, which is exactly the o084
  failure mode.
* `local_residual_map`'s other callers — `interframe_overlap.py`,
  `stage_release.py`'s registration scan, `multiepoch_pm.py`,
  `solve_filter_frame_offsets.py` — keep the plain grid
  (`align_to_footprint=False`, unchanged). Their cells are 2″, so a remainder
  sliver is a small fraction of one cell and has not been observed to
  misbehave the way the 45″ region map did; switching them was decided to be
  out of scope for issue #989 and is left for a caller that measures a
  problem, rather than done pre-emptively.

**Low coverage is RECORDED, never used to relax a gate ("checks with variable
size cells are harmful").** Every cell in `per_tile_same_star["cells"]` carries
`coverage_frac` (its matched-pair count over the tile's own MEDIAN cell count)
and `low_coverage` (`coverage_frac < REGION_LOW_COVERAGE_FRACTION`, 0.3); the
map's own `n_low_coverage`/`low_coverage_cells` summarize them, and
`region_map.grid_aligned`/`region_map.n_low_coverage` are pulled up into the
checkpoint's smaller `region_map` block for the release gate to read without
walking the nested per-cell list. A low-coverage cell that still reads large
keeps blocking exactly like any other cell — this label changes nothing about
the RESIDUAL or COVERAGE tests above, it only names a cell that a human
reviewing a still-blocking or still-passing tile should look at first. This
should be rare once the grid is footprint-aligned (there is no sliver column
left to be thin); when it still fires — a genuinely partial corner of an
irregular footprint, or a fallback that never got a rotation fit — the record
names it rather than passing it off as an ordinary cell.
`check_astrometry_checkpoints.py`'s `_region_map_findings` surfaces it: a
`clean` tile with `n_low_coverage > 0` or `grid_aligned = False` is still
printed (as an informational, `verified=None` finding) rather than silently
matching the "nothing to report" case, and a `recorded_nonblocking` /
`blocking` finding's detail line names the count too.

A correction is applied **only** when A is coherent AND the gross cross-check
passes AND D is clean (`apply_ok`).  Anything else is recorded as
*could-not-verify* — loud and audited.

### Opt-in: check A's reference can be a filter's own JWST consensus, not VIRAC2

`alignment_config.FieldAlignment.tie_through_reference_filter` (default
`False`, set only on the 10678 entry) redirects check A's dense reference for
every filter of a field OTHER than its `reference_filter`: instead of VIRAC2,
A ties against the reference filter's own JWST consensus catalog.
`astrometry_checkpoint.resolve_tie_reference` makes this substitution once,
in `cataloging.py`, before `run_visit_checkpoint` is called; the frozen
m3–m6 re-measure (`_survivor_baseline_tie`) reuses the same substituted
reference automatically, because both stages thread the same `refcat`
parameter. Nothing changes at m7: `run_crossfilter_checkpoint` already ties
every non-anchor filter directly against the anchor's own merged catalog, not
through `refcat`.

Motivating failure (GC Treasury 10678, tile o063): F212N's own VIRAC2 tie was
refused while F480M's independent VIRAC2 tie was applied, leaving the two
bands 226 mas apart on the same sky. Tying F480M through F212N's consensus
means the two bands agree with each other regardless of whether F212N's own
VIRAC2 tie was itself applied.

The substitution never falls back to VIRAC2 silently when the reference
filter is not settled. `reference_filter_tie_settled` requires a latest m2
record for the reference filter that names an on-disk consensus catalog,
that passed (or carries a used `gate_override`), that applied no
consensus-vs-reference correction of its own this pass, and whose consensus
file is not older than the record by more than
`REFERENCE_FILTER_STALENESS_SLACK_SEC` (300 s); anything short of that raises
`ReferenceFilterNotSettledError` rather than tying to VIRAC2 unannounced.

Provenance: the substituted reference carries `reference_kind=
'jwst_consensus'` (`'virac2'` otherwise), `reference_filter`,
`reference_path`, `reference_record_date`, `reference_record_passed`, all
copied onto the visit's `reference_tie` record; a bulk correction tied this
way appends `" (via <reference_filter> consensus)"` to its `source` string.
Check E stays disabled for this path exactly as it already is for F480M/F770W
against VIRAC2 (gated on the tied filter's own wavelength, not the
reference's), and the substituted reference's `mag` is explicitly cleared so
a future Ks-overlapping filter is never flux-matched against a JWST
consensus catalog's own magnitudes.

**Submission-order note.** `submit_cataloging_perframe.sh`'s split-finalize
path submits one finalize job per filter, all held on the same fan-out and
then released TOGETHER (`scontrol release`) — there is no dependency between
one filter's finalize job and another's. On a field's FIRST pass (no prior
`checkpoint_m2_F212N_latest.json` on disk yet), F480M's finalize job can run
before, or concurrently with, F212N's, and will then raise
`ReferenceFilterNotSettledError` rather than silently tying to VIRAC2. This
is the intended fail-loud behavior, not a bug, but it means a 10678 field's
first pass may need F212N's m2 checkpoint to complete and a resubmit of the
filters that raised before every band settles. No submit-side ordering change
is included in this change; the checkpoint's guard is what makes the race
safe to leave alone rather than something the scheduler must be taught to
avoid.

Turning this flag on for an already-tied field is additive, not corrective:
`--apply` only ever adds a new offsets-table row, so the first post-opt-in
run writes an additional correction on top of any VIRAC2-tied bulk already in
the table.

**Frozen stages (m3-m6) re-resolve the substitution every time, with no
pinning to the snapshot m2 used.** `resolve_tie_reference` is called fresh at
every stage (`cataloging._run_astrometry_stage_checkpoint` runs it before
every `run_visit_checkpoint` call, m2 through m6), never once and cached, so
F480M's m3 call reads whatever F212N's *latest* `checkpoint_m2_F212N_*`
record and consensus file are AT THAT TIME, not the ones its own m2 tied to.
Two cases follow from that:

* **F212N's m2 reruns and has not re-settled** (no new record yet, the new
  record did not pass with no used override, or it just applied its own
  consensus-vs-reference correction this pass) while F480M is at a frozen
  stage: `reference_filter_tie_settled` says so, and F480M's frozen-stage
  call **raises `ReferenceFilterNotSettledError`**, the same fail-loud
  refusal as at m2. It does not fall back to comparing against a stale or
  partial F212N state.
* **F212N's m2 reruns and DOES re-settle, but rewrites its consensus
  catalog** (a different exposure list, a few more mas of noise, a corrected
  bulk that has now been baked in) in between F480M's m2 and F480M's m3-m6:
  F480M's frozen-stage call gets the NEW consensus file, silently. There is
  no check that this is the SAME consensus F480M's own m2 used. A
  stage-stability "shift" measured on an opted-in field's non-reference
  filter can therefore be the reference filter's consensus moving, not the
  tied filter's own frame -- indistinguishable from a real regression by the
  frozen-stage gate alone. Diagnosing one on a `tie_through_reference_filter`
  field should start by comparing `reference_path` / `reference_record_date`
  across the filter's own m2 record and the failing frozen stage's
  `reference_tie` record before concluding the tied filter itself moved.

### Opt-in: a hand-recorded bulk prior unlocks the same-star tie (issue #819)

Same-star pairing is sanctioned only after check A has verified a small tie
(CLAUDE.md rule #1), so a dense-reference histogram that is too noisy to verify
one also locks out the estimator that would replace it.  crowded_l3
(9438/o006) F150W, F182M and F210M show it: a zero-prior same-star test read
51-59 mas on 1600-1700 pairs each, in one direction, while the histograms peaked
at contrast 3.7-8 and were refused.

`alignment_config.FieldAlignment.bulk_prior_mas` (`{filter: (dra_mas,
ddec_mas)}`, empty by default and empty for every shipped field) names a
hand-recorded value per filter.  `astrometry_checkpoint.attach_bulk_prior`
puts it on the filter's reference dict, and `run_visit_checkpoint` hands it to
`measure_reference_tie(..., bulk_prior=...)` at a correcting stage only.  The
prior is consulted only when check A verifies no tie (no coherent peak, or a
rejected window-edge alias); a tie that A verifies ignores it, so a prior never
overrules a measured histogram.  A malformed prior is a configuration error and
raises one `ValueError` naming the field, whether or not the prior ends up
used: a missing or `None` value, a non-numeric or non-finite one, or an offset
beyond 100 mas (match radius / 3; exactly 100 mas is accepted).

When it is used, the prior stands in for `vs_full` in the single-cell
`local_residual_map` and every later step, so `apply_ok` can become True.  Check
A's own result stays in `vs_full`.  The pairing is made on the unshifted
catalogue, so the measured same-star tie does not depend on the prior's value;
the value acts as a constraint on it (check 1).  Because a seed is not a
measurement, all of these must hold and a check that cannot run counts as
failed:

1. prior agreement: the same-star tie is within 10 mas of the prior itself.  A
   prior that is wrong by 30-80 mas is refused here even if the sibling values
   agree with the data;
2. the same-star tie is within 100 mas, so the pairing was unambiguous;
3. pair excess: sources with a reference star within 0.1" at the same-star tie,
   against the mean of the same count with the reference displaced by 1.5" in
   four directions, at least 3x and 5 sigma;
4. magnitude stability: `residual_vs_magnitude` about the same-star tie is
   clean over at least three bins;
5. cross-filter coherence: the tie agrees to 10 mas with every other filter's
   recorded value in the same `bulk_prior_mas`, and at least one is given;
6. the same-star region map and the sparse cross-check gate `apply_ok` as for
   any dense tie.  The sparse leg is compared with the adopted same-star tie,
   because the failed histogram's separation from it is not informative; a
   sparse leg that cannot be measured does not block, as on the ordinary path
   (a Gaia-sparse tie never blocks).  With `dense=False` there is no region map
   (`per_tile_ok` is just "a same-star tie exists"), so checks 1-5 are then the
   whole gate.

The record carries `bulk_source: "same-star-prior"` and a `bulk_prior` block
(the prior, `prior_agreement`, `pair_excess`, `magnitude`, `coherence`,
reasons, and `vs_prior`).  `vs_prior["prior"] is True` marks the seed, and its
`ok` mirrors the verification verdict rather than a measurement.  A call with
no prior has the same record keys as before.  The offsets-table row of an
accepted prior tie carries the ordinary `consensus->reference` source text;
`bulk_source` and the `bulk_prior` block live in the checkpoint record only, so
read the record to tell a data-verified bulk row from one that depended on the
config entry.  Sibling values are config numbers: the coherence check is only
as independent as the measurements behind them, so record the date and
estimator per filter in `notes`.

Known limits, not yet calibrated:

* The nearest-neighbour same-star estimate drifts toward zero in a crowded
  reference, and the coherence check cannot see a bias the siblings share.  A
  synthetic probe from the #1336 review (100" field, 80% of sources matched
  with 40 mas scatter; not re-run here) read an error of +0.7 mas at 53 mas
  truth and -0.2 mas at 90 mas for 0.3 reference stars/arcsec^2, and -5.0 mas
  at 53, -10.9 at 90 and -29.5 at 160 mas for 3.0 stars/arcsec^2.  The estimate
  is therefore biased low in a crowded reference, and a sibling value made with
  the same estimator shares that bias.
* The 1.5" displaced-reference control is not a null where the stellar density
  varies on scales near or below 1.5": in the same review's probe two
  unrelated Gaussian-core catalogues (sigma 0.1-0.25") passed the pair-excess
  gate, and with a sibling within 10 mas of zero reached `apply_ok` in 8 of 8
  `dense=False` runs (not re-run here).  Check 1 now also requires the tie to
  sit within 10 mas of the prior, which a noise tie near zero meets only for a
  prior near zero.
* The thresholds (3x, 5 sigma, 3 bins, 10 mas) are provisional and exercised
  on synthetic fields only.  Calibration against crowded_l3 F335M (a verified
  tie), including the bias of the estimate, and a deliberately wrong prior on
  F140M is pending.

No field carries a prior until the policy question in issue #819 is answered,
and the rule in CLAUDE.md is unchanged until then.

## Corrections & provenance

* The offsets table is the ONLY authoring channel (see
  `../reduction/ASTROMETRY_WCS_CORRECTION_FLOW.md`; which table a field reads is
  declared in `../reduction/alignment_config.py` and resolved by
  `unified_alignment.resolve_shift`).
  `update_offsets_table` converts on-sky mas → the table's Δα-coordinate
  convention, refuses corrections that match no row, refuses a per-exposure
  correction against a per-visit (module-locked) table, validates the result
  with the collapsed-visit guard (which raises on the brick-1182 signature),
  keeps a timestamped backup, and stamps provenance
  columns (`prov_stage`, `prov_date`, `prov_dra_onsky_mas`,
  `prov_ddec_onsky_mas`, `prov_dec_deg`, `prov_source`).

  The `_onsky_` in those names is load-bearing. Right ascension has two
  quantities that are both angles and differ by cos(declination) — about 14% at
  Galactic Centre declinations: an **on-sky separation** (how far the source
  actually moved) and a **coordinate offset** (how much the right-ascension
  number changed). The table's own `dra` columns hold the coordinate one; these
  provenance columns hold the on-sky one, and now say so. `prov_dec_deg` records
  the declination each conversion used, so the coordinate offset a provenance
  entry implies can be re-derived exactly rather than bounded.

  Tables written before that convention use `prov_dra_added_mas` /
  `prov_ddec_added_mas`; they are renamed on their next correction, values
  untouched.
* **`Vgroup` is part of a per-exposure row's identity.** A visit can dither
  across several visit groups (physically disjoint sky tiles) and the exposure
  number RESTARTS in each, so `(visit, filter, exposure, module)` names two
  different pointings — cloudc has 2 groups in every filter, gc2211 has 6,
  sgrb2 F187N has 2. Tables built by `build_virac2_offsets` and seeded by
  `seed_offsets_table_from_consensus` carry the column; `update_offsets_table`,
  `lookup_consensus_offset` and `fix_alignment` narrow on it
  (`same_vgroup` — a CSV round-trip makes astropy read `"06201"` back as
  `6201`).
  Two rules keep an OLDER table safe:
  * an EMPTY `Vgroup` cell means "group unknown", so such a
    row (written before the column existed, or preserved by the builder's
    field-safe merge) keeps applying exactly as it did — see
    `vgroup_row_matches`. Dropping it would silently discard an accumulated
    correction;
  * the consensus upsert MIGRATES a pre-`Vgroup` row: it adopts the row and
    backfills the group. If two groups claim
    the same legacy row, that row blended two pointings and the upsert REFUSES.
* **Magnitude ceilings on what may be written** (`_assert_correction_magnitudes`).
  A correction is bounded by its KIND:

  | correction kind | constant | default | override |
  |---|---|---|---|
  | per-exposure jitter (has an `exposure` or a `module`) | `MAX_CORRECTION_ARCSEC` | **0.5″** | `ASTROM_MAX_CORRECTION_ARCSEC` |
  | per-visit BULK tie (`exposure is None` **and** `module is None`) | `MAX_BULK_CORRECTION_ARCSEC` | **60″** | `ASTROM_MAX_BULK_CORRECTION_ARCSEC` |

  **Declared large shifts.** An exposure that really is arcseconds from the
  rest of its visit (gc-treasury o113 F770W exposures 4-6) is listed in
  `reduction/declared_exposure_shifts.csv`, one row per exposure, with a reason.
  The consensus-table writer (`seed_offsets_table_from_consensus`) then accepts a
  value past the ceiling for exactly that (visit, filter, exposure, module,
  vgroup) when each axis is within 50 mas of the declared shift and its
  declination within 0.1 deg of the declared one, both for the incoming
  correction and for the resulting row. The 50 mas does not follow
  `ASTROM_MAX_CORRECTION_ARCSEC`. A doubled, sign-flipped or undeclared shift is
  refused as before, and `update_offsets_table` ignores the list.
  Without a declaration, one such row makes every later write to the table fail,
  because the resulting-row check covers all rows. Write declared rows with
  `scripts/reduction/apply_declared_shifts.py`.

  Jitter is mas-scale by construction, so 0.5″ is already generous — that is the
  gate cloudef needed (its +102″ runaway was written to a per-EXPOSURE row). The
  bulk tie is deliberately loose because a wrong-guide-star visit really is
  arcseconds off (brick-1182 visit-001 ~17–20″) and correcting it is the job; 60″
  is `measure_offset`'s sweep ceiling, so any larger value lies outside what a
  swept peak can produce. A non-positive or unparseable override raises.
* **Cumulative drift bound.** The per-correction ceiling bounds one call at a
  time, so creep accumulates across successive calls (five legal 0.4″ corrections
  = 2″ of silent drift; cloudef reached 105″ that way). Because
  `prov_dra/ddec_onsky_mas` accumulate, the write
  path also rejects any ROW whose total accumulated correction exceeds the **bulk**
  limit. ⚠ That bounds accumulation at 60″, so a table can still reach tens of
  arcseconds of `prov_*_onsky_mas` inside the bound. **The diagnostic for a
  poisoned table is `prov_*_onsky_mas`, not the total `|offset|`** — an m2 visit-consensus correction is
  mas-scale by construction, so arcsecond-scale `prov_*_onsky_mas` is a category
  error, while a large *total* `|offset|` can be perfectly correct (brick-1182's
  released table is median 12.1″ with 68/7.6 mas of `prov_*` additions).
  ⚠ **Blind spot:** `update_offsets_table` zero-fills the `prov_*` columns when
  they are absent, so a rebuilt or legacy table restarts the accumulator at 0 —
  and cloudef's live table, the field whose +102″ runaway motivates this whole
  paragraph, has **no `prov_*` columns at all**. On such a table both the drift
  bound and the `prov_*` diagnostic are blind.
* **Module-granularity refusal** (`_assert_module_granularity`). Corrections are
  keyed `(visit, exposure, module)`, but the apply loop skips module narrowing on a
  table with no `Module` column — so every detector's correction for one exposure
  lands on the SAME row, additively (8 × 0.4″ → +3.2″, each part legal). Such a
  correction set is refused. It protects the tables with **no `Module` column**:
  brick's two (1182, 2221), gc2211's, sgra's and **sgrb2's**.
* **One-correction-per-row refusal** (`_assert_one_correction_per_row`). Having a
  `Module` column is NOT the same as having it at the corrections' granularity,
  and the guard above returns early whenever the column merely exists. cloudc's,
  sgrc's, cloudef's and quintuplet's tables hold module **families**
  (`nrca`/`nrcb`/`nrcalong`/`nrcblong`) while the consensus emits one correction
  per **detector** (`nrca1`…), so four corrections landed on one row and were
  summed — sgrc's table ran 185.7 → 525.7 → 1678.5 mas over three re-tie
  iterations this way (2026-07-30/08-01). This guard checks the rows the apply
  loop would actually touch, so it sees a column present at the wrong
  granularity. Whole-visit bulk ties (`exposure=None, module=None`) are exempt:
  they are broad by design and compose with each exposure's jitter, exactly as
  `lookup_consensus_offset` sums a BULK row and a jitter row.
* **Pooling** (`pool_corrections_to_table_granularity`) is the remedy the refusal
  names — the m2 checkpoint applies it automatically on the `locked` channel
  before the actionability floor, and `update_offsets_table(..., pool=True)` /
  `--pool` on `apply_m2_checkpoint_corrections.py` and
  `run_astrometry_checkpoint.py` expose it to the recovery tooling. It takes the
  **mean** of the corrections sharing a row, because a family row can only
  express the module-common shift; the per-detector spread is a
  distortion/DVA-class systematic the row has no freedom to remove. **That
  discard is permanent, and was decided rather than defaulted**: widening a
  module-family table to per-detector rows instead was put to the maintainer on
  2026-09-06 and answered no (#697), on the calibration report
  `reports/per_detector_offsets.md` finding the per-detector term not static in
  either the on-sky or the de-rotated instrument frame. On a module-family table
  how the members are combined (#386, a row of #800) is therefore the only
  remaining lever on that spread. Pooling runs on the module-LOCKED channel
  only (`cataloging.py`, under `_channel == 'locked'`): a `consensus` table
  keys every detector separately, so `seed_offsets_table_from_consensus` writes
  the per-detector corrections unpooled -- 819 such rows across 10 live
  consensus tables on 2026-09-06, and 10678's first m2 seeds its table the same
  way. What #697 refuses is a per-detector CALIBRATION TERM derived across
  observations, not a row holding one frame's own measured tie. Pooling
  before the floor is what makes the loop converge — residuals that largely
  cancel pool to a sub-floor shift and the checkpoint PASSES instead of writing
  their sum. It is deliberately narrow and **refuses** rather than guessing:
  across module families (so a `Module`-less table still gets the actionable
  "rebuild `--per-module`" refusal instead of a silent A/B average), a module
  contributing twice to one row (two vgroups against a `Vgroup`-less table), a
  group whose members disagree by more than `ASTROM_MAX_POOL_SPREAD_MAS`
  (50 mas) measured as the largest separation between any two of them **as
  vectors**, and any member over the magnitude ceiling — which is checked on the
  **members**, since a mean cannot exceed the largest of them and pooling would
  otherwise average a blown-up detector out of existence. What was collapsed is written to the
  checkpoint record under `pooling`. The correction's `source` string survives in
  the offsets table -- its provenance column is widened to fit the value being
  written rather than left at whatever width the table happened to have, so the
  detector list is not silently cut (there is still an outer bound,
  `PROV_TEXT_MAX_CHARS` = 256 characters, but reaching it is announced, and
  everything the checkpoint writes is far short of it — a stage token, one of two
  fixed bases, and a pooled suffix naming at most one module's four detectors;
  `PROV_TEXT_MAX_CHARS` says why no exact figure is quoted, since the spread
  field's width depends on `ASTROM_MAX_POOL_SPREAD_MAS`) — but a one-line summary
  is not the per-detector measurements, which is why the record carries them
  separately.
* Stale im0 mosaics are RENAMED `*_i2d_im0_badastrom.fits` and kept intact (+ a
  `.why.json` sidecar and a ledger in `astrometry_checkpoints/`).
* The stale-tag is scoped to the CORRECTING observation.  `find_i2d_for_filter`
  globs `<FILTER>/pipeline` on the filter alone, and every observation of a
  proposal writes its mosaics there, so unscoped it renamed the neighbours'
  good mosaics too — and the release gate then refuses those fields for a
  quarantine they did not earn.  Enumerating every `<FILTER>/pipeline`
  directory under `/orange/adamginsburg/jwst` on 2026-09-03 with that
  function: 186 directories, 6666 mosaics, and NINE directories holding more
  than one `(proposal, observation)` pair — cloudef F162M/F360M (002 + the
  005 control field), m4 F150W2/F322W2 (002 + 003), sgrb2 F2550W and sickle
  F1130W/F1500W (a joint `o002-998` / `o001-002` association beside its solo
  parts), and ngc6334 F200W/F470N, which hold two PROPOSALS (6778 and 7213)
  both calling their observation 001.  10678 puts all 139 GC Treasury
  observations in one tree.  The scope comes from `_resolved_obsid`, the same
  vetted obsid the per-frame catalog filter uses; a run that cannot establish
  its own obsid falls back to the unscoped lookup, and a joint association
  (`jw05365-o002-998_…`) counts as each observation it names.
* The scope has a FLOOR, because zero-tagging fails more quietly than
  over-tagging: an over-tag is visible (the gate refuses a quarantined field),
  a zero-tag is not (the gate passes a field whose mosaics are stale behind a
  corrected offsets table).  `observation_scope` reads every spelling the
  callers use — `2` / `002` / `o002` / `_o002`, the joint `001-002`, and
  `_j{proposal}`, which is what `naming.perframe_obs_token` stamps for the
  shared-tree proposals (7213/6778 → ngc6334) and therefore a required value
  of `apply_m2_checkpoint_corrections --obs-token` there — normalising the
  obsid through `naming.observation_field_token` rather than re-deriving the
  padding rule.  A token that names neither an observation nor a proposal
  raises `ObservationScopeError`; a scope that matches no observation-tagged
  product in the `<FILTER>/pipeline` directory raises
  `ObservationScopeMatchedNothingError`.  An observation that is present there
  but has no un-tagged mosaic (a second pass over an already-quarantined
  observation; a proposal that does not image this filter) returns nothing,
  quietly.
* `fix_alignment` stamps `APROVST/APROVMT/APROVDR/APROVDD/APROVRF/APROVTB/
  APROVDT` header cards when it (re-)applies a table, so every aligned frame
  carries the provenance of its astrometric fix next to `RAOFFSET/DEOFFSET`.
  Changing a baked `RAOFFSET` is done ONLY by regenerating the working copy
  from `_cal` — never by header-poking (no-double-correction rule).

## Records

Every checkpoint writes JSON under `{basepath}/astrometry_checkpoints/`
(timestamped + `_latest`), including all per-exposure offsets, error bars,
contrasts, windows, `swept` flags, per-check reference results, corrections,
failures, and could-not-verify items.  The release gate can (and should)
audit the full ladder from these records.

### Naming: records are keyed on the OBSERVATION

`checkpoint_{stage}_{filter}{obs_token}_latest.json`, where `obs_token` comes
from `consensus_obs_token(proposal_id, obsid)` — `_o002`, `_j7213`, or
`_o002-998` for a registered joint obsid.  A mixed-filter run
(`filtername=None`) writes `checkpoint_{stage}_all{obs_token}`.  The m7
cross-filter record carries it too.

The token is not decorative.  cloudef's 2092 observations 002 and 005 share one
`astrometry_checkpoints/` directory, so the untokened
`checkpoint_m2_F360M_latest.json` written by one run replaced the other's, and
every frozen-stage reader then compared one observation's exposures against the
other's baseline — which is not a movement measurement of anything (issue
#281).  An untokened record *body* carries no observation identity either: its
`visit` field is `"1"` for both `jw02092002001` and `jw02092005001`.

**Legacy untokened records, and what happens to them.**  Every record written
before this existed is untokened.  Counted precisely, because two earlier
numbers in this section disagreed with each other: **80**
`checkpoint_m2_*_latest.json` across **13** directories, **0** of them tokened
(638 files including the timestamped history, and symlinked field directories
resolved — brick and cloudc live under `/blue`, the rest under `/orange`).
A reader
that wants `_oNNN` accepts the untokened spelling **only where it cannot be
another observation's**: where the registry says exactly one observation of this
field images this filter.  brick's two observations use disjoint filter sets, so
its legacy records are read normally, with a line saying so.  Where more than
one observation images the filter — and for a `None` filtername, which cannot be
tested at all — the untokened record is **refused**.

That refusal is a **stop, not a downgrade to "unverified"**.  With no m2
baseline the exposure has no frozen-stage comparison, so
`_run_astrometry_stage_checkpoint` appends a "no m2 per-exposure baseline"
failure and raises `AstrometryRegressionError`.  On cloudef, gc2211, ngc6334 and
sickle that halts m3–m8 until m2 is re-run.  **There is no migration**, and
there should not be: renaming an existing record would assert an observation
identity its contents do not carry.  Re-run m2.

To apply corrections from a directory holding more than one observation, pass
`scripts/reduction/apply_m2_checkpoint_corrections.py --obs-token _oNNN`.  It
refuses to run without one rather than union two observations' corrections into
the same table rows.

## Environment switches

| var | effect |
|---|---|
| `ASTROM_CHECKPOINT=0` | disable all checkpoints (emergencies only) |
| `ASTROM_CHECKPOINT_WARN_ONLY=1` | demote blocking failures to loud warnings, at every stage; recorded in the record's `gate_override` block whatever the verdict, and reported as `OVERRIDDEN` by the release gate |
| `ASTROM_CHECKPOINT_WARN_ONLY_REASON=<text>` | the written justification CLAUDE.md requires; stored in the record |
| `ASTROM_CHECKPOINT_APPLY=1` | at m2, auto-apply corrections to the offsets table + stale-tag im0 |
| `ASTROM_REFCAT=<path>` | reference catalog override (default: `{basepath}/catalogs/gaia_virac2_refcat*.fits`) |
| `ALLOW_CONSENSUS_ONLY_ASTROMETRY=1` | run a **VIRAC2-framed** field with no reference catalog on disk; the checkpoints then verify only that the exposures agree with each other, so the absolute frame is UNVERIFIED and the result is not releasable |
| `ALLOW_LATE_STAGE_ASTROM_SHIFT=1` | override the m3+ frozen-solution gate |
| `ALLOW_LATE_STAGE_ASTROM_SHIFT_REASON=<text>` | the written justification CLAUDE.md requires; stored in the record |
| `ALLOW_CROSSFILTER_ASTROM_FAIL=1` | override the cross-filter gate |
| `ALLOW_CROSSFILTER_ASTROM_FAIL_REASON=<text>` | as above, for the cross-filter gate |
| `CROSSFILTER_ANCHOR_BRIGHT_C=<c>` | opt-in (issue #1212): tie the m7 cross-filter anchor to VIRAC2 on its brightest `K = clamp(c * n_ref_in_footprint, 5000, n_reliable)` stars, with the K/2 tie required to agree to 5 mas. Applies to every module and field of the job that sets it, so it can turn a passing full-sample tie into a failure and a refused one into a pass; the only trace is `anchor_sample` in the record. Unset = whole reliable sample. A non-positive or non-numeric value raises. `--anchor-bright-c` on `run_astrometry_checkpoint.py --crossfilter` overrides it |
| `ASTROM_MAX_CORRECTION_ARCSEC=<f>` | raise/lower the per-exposure ceiling (default 0.5″) |
| `OFFSETS_TABLE_DIVERGENCE_RAISE=1` | promote a diverged on-sky/coordinate column pair in the offsets table from a warning to `DivergedColumnPairError` (`validate_offsets_table.assert_offsets_table_sane`). Off by default because a divergence costs the audit trail rather than the applied shift |
| `ASTROM_MAX_BULK_CORRECTION_ARCSEC=<f>` | raise/lower the per-visit bulk ceiling **and** the cumulative-drift bound (default 60″) |
| `ASTROM_ALLOW_MISSING_PERFRAME=1` | demote the missing-per-frame-catalog stop (`cataloging.py`) |
| `CATALOG_ALLOW_UNVETTED_FALLBACK=1` | allow the unvetted-catalog fallback |
| `OFFSETS_TABLE_COLLAPSE_RAISE=1` | make the collapsed-visit and broadcast-provenance guards raise instead of warn (`reduction/validate_offsets_table.py`). **No-op on both production paths**: `astrometry_checkpoint.update_offsets_table` (write) and `unified_alignment._validate_once` (apply, PR #770) already pass `raise_on_issue=True`, so they raise whether or not it is set. It still applies to a caller that passes `raise_on_issue=False` |
| `FORCE_REALIGN_ON_DISAGREE=1` | hard-stop when a frame's baked `RAOFFSET` disagrees with the current table (`reduction/unified_alignment.py`) |
| `ASTROM_M2_CORRECTION_FLOOR_MAS=<f>` | at m2, MEASURE and RECORD every residual as usual but only ACT on those at or above this magnitude (default 0 = act on all). See below. |
| `ASTROM_MERGE_M2_REGISTRATION=1` | turn ON the m3+ merge-time registration of per-frame catalogs onto the m2 consensus (opt-in; off when unset or 0; see "Merge-time registration") |
| `ASTROM_M2_REGISTRATION_MAX_MAS=<f>` | optional ceiling (on-sky mas) on a registered per-exposure offset; unset = none |
| `ALLOW_UNVERIFIED_ASTROM_CHECKPOINT=1` | let a checkpoint that measured a shift and then refused to apply it count as a pass |

### The m2 correction floor, and what it may not suppress

`ASTROM_M2_CORRECTION_FLOOR_MAS` exists for ONE class of residual: a
per-detector distortion term (instrument aperture model, velocity aberration)
that the module-locked offsets table has no way to express. Applying its
detector mean is what the previous cycle already did, so the re-tie loop never
converges. That argument is about the SHAPE of the residual, not its size.

Two consequences follow, and both are enforced in code:

- **The consensus-to-reference tie is never floored.** It is one rigid shift of
  a whole visit onto the reference catalog, which the table expresses exactly,
  so the floor's rationale does not reach it. Flooring it would let an absolute
  frame error up to the floor through with nothing downstream to catch it: a
  common-mode shift moves every band equally, so the m7 cross-band gate sees
  agreement, and the ~100 mas gross gate is two orders of magnitude away.
  (`cataloging._is_whole_consensus_shift`.)
- **The value in force is written into the record**, as
  `tolerances.correction_floor_mas`. Without it, a pass that passed only
  because the floor had been raised is indistinguishable from a clean one, and
  the only trace is a line in a SLURM log. `run_field_retie_loop.sh` can now
  raise the floor by itself (`RETIE_ACCEPT_RESIDUAL_MAS`), which makes that
  distinction matter more, not less.

Set an override to record a decision you have already justified by other
means. A red gate stays red: the override is the record, not the justification (same policy as
`ALLOW_REGISTRATION_FAIL`).

### Inherited bulk terms at the release gate

A band that inherits its bulk (`alignment_config.InheritedBulk`; 10678 MIRI
F770W from F212N) is still measured against the reference catalog at m2. The
checkpoint writes that bulk term into the record and then drops it
(`cataloging._drop_inherited_bulk_corrections`), so no later run clears it.
`check_astrometry_checkpoints.py` lists such a MIRI `consensus->reference`
term and does not refuse while it is under `INHERITED_BULK_CAP_MAS` = 20 mas. At
20 mas or more, or with an unreadable size, it refuses like any other unapplied
correction; the remedy is to check the inheritance, not to write a table row
(`apply_m2_checkpoint_corrections.py` does not drop these terms). Per-exposure
corrections are not affected.

## Merge-time registration onto the m2 consensus (m3+ merges)

m2 measures every exposure x detector catalog against its (visit, filter)
consensus and records the offset (`dra`/`ddec`, consensus minus exposure, on-sky
mas) whether or not it acts.  It acts only on the tail: an exposure must be
`misaligned` (over the 2 mas tolerance and significant), and its pooled offsets
table row must reach the field's floor.  Everything below that stays in the
frames, and before this step it also stayed in the merged catalog, because the
per-filter merge (`merge_catalogs.py::merge_individual_frames`, via
`observation_merge.py::merge_frames_for_observation`) averages the per-frame
positions as written.

That residual sets the merged catalog's across-exposure scatter (`std_ra`,
`std_dec`, and data-qa's jicama `rms(jwst)`).  Per-star floor, as merged ->
registered with m2's own offsets (2026-10-08):

| field | F212N | F480M |
|---|---|---|
| sgrb2 o001 (floor 4 mas) | 1.35 -> 0.62 mas | 0.79 -> 0.66 mas |
| sgrc o012 (floor 8 mas) | 0.96 -> 0.56 mas | 0.77 -> 0.64 mas |

As merged, F212N reads worse than F480M in sgrb2 although its PSF is half the
size.  The SW per-exposure residuals are larger than the LW ones and nothing
removed them.

`m2_registration.py::apply_m2_registration`, when enabled (opt-in, below), adds each per-frame catalog's
recorded offset to its sky positions before `combine_singleframe` averages them.
`cataloging.py` loads the registration (`m2_registration.py::load_m2_registration`,
which finds the record with the frozen-stage reader `_m2_record_path`) for every
merge label outside `CORRECTION_STAGES`, so m3..m7 merges are registered and the
m1/m2/m12 merges are not.  It skips cutout runs.  Every per-frame table is
stamped `M2REGST`/`M2REGRA`/`M2REGDE`/`M2REGREC`, and the merged catalog carries
`M2REGREC`/`M2REGN`/`M2REGNOT`.

A catalog is left as written, with the reason logged, when:

* **stale**: its baked `RAOFFSET`/`DEOFFSET` differs from the value m2 recorded
  for it.  The frame was regenerated after m2, so the record describes a
  different WCS.
* **refused**: m2 did not certify the number (`_m2_exposure_untrustworthy`:
  `ok` False, `unverified`, `alias_suspect`, `alias_rejected`, or past the
  per-exposure magnitude bound), or the exposure had no internal tie.
* **m2_actionable**: m2's own floor rule sends it to the offsets table.  The
  rule pools misaligned exposures by (visit, exposure, module family, filter,
  vgroup) with the mean, as `pool_corrections_to_table_granularity` does, and
  tests the pooled magnitude against the record's `correction_floor_mas`.  The
  per-detector value is not tested: pooling discards the per-detector spread
  before the floor (#697), so a detector can sit over the floor in a row m2
  passed.  sgrb2 F212N exposures 18-20 nrcb3 measure 4.08-4.13 mas in an nrcb
  row that pools to 2.97 mas, and they are registered.  On the `consensus`
  channel m2 does not pool, so this rule is looser there than m2's own.  The
  stale guard covers that case: anything m2 acts on is regenerated with a new
  baked offset.
* **over_cap**: over the optional operator ceiling `ASTROM_M2_REGISTRATION_MAX_MAS`.
* **absent** / **ambiguous**: no m2 entry for the exposure key, or two entries
  for it that disagree.

What it leaves unchanged:

* **The checkpoints.**  m2..m6 measure the per-frame catalogs on disk.  The
  registration acts on the in-memory tables inside the merge only, so the
  frozen-stage movement checks see what they saw before.  The release gate
  reads m2's `corrections`, which this does not touch.
* **The absolute frame.**  `build_visit_consensus` median-re-centres the
  consensus, so the median per-exposure offset is ~0 and the registered catalog
  sits in the frame the consensus->reference tie measured.
* **The frames, mosaics and offsets table.**  The `_i2d` mosaics keep the
  sub-floor per-exposure offsets.  A merged catalog therefore differs from its
  mosaic by up to the recorded offset of each exposure: on sgrb2 F212N the
  median is 1.8 mas and the maximum 4.1 mas (0.06 and 0.13 SW pixels).
  `scripts/reduction/m2_offsets_writeback.py` writes the module-common part
  of these offsets into a locked table so a regeneration puts it in the mosaics
  too (next section).
* **An offsets table passed to the merge.**  `merge_individual_frames` refuses
  `m2_registration` together with `offsets_table`.  m2 measured the frames'
  baked positions, and `shift_individual_catalog` re-shifts them first.

The registration uses m2's offset-histogram measurement
(`astrometry_offsets.py::measure_offset`), which is the sanctioned estimator.
It does not touch the forbidden `combine_singleframe(realign=True)` NN-median
path.

**Opt-in.**  `ASTROM_MERGE_M2_REGISTRATION=1` turns it on.  Unset (or 0) leaves
every merge as before.  It is off by default because of the catalog-vs-mosaic
difference above.  The offsets table is where this pipeline puts the solution
so that catalogs and images share it.  The write-back below puts the
module-common part there.  Pooling (#697) limits a module-locked table to that
part, so the per-detector remainder still needs this step.

## Writing the module-common part back into the offsets table

`scripts/reduction/m2_offsets_writeback.py` (rules in
`m2_writeback.py`) writes, for each row of a module-locked table, the mean over
the row's detectors of m2's recorded vs-consensus offset.  It runs by hand, as a
dry run unless given `--write`, and only on the `locked` channel.

    python scripts/reduction/m2_offsets_writeback.py \
        --basepath /orange/adamginsburg/jwst/sgrb2 --proposal 5365 --field 001 \
        --filter F212N --filter F480M            # add --write to apply

What it writes differs from the m2 APPLY path in membership.  m2 pools only a
row's misaligned detectors and acts only at the floor.  The write-back averages
all of the row's detectors and writes any row whose mean is at least 0.5 mas.
On the live records the two means differ by a median of 0.54 mas on sgrb2 F212N
and 0.95 mas on sgrc F212N.

| field / filter (live m2 record) | per-axis rms of recorded offsets | after removing each row's mean |
|---|---|---|
| sgrb2 F212N | 1.51 mas | 0.50 mas |
| sgrc F212N | 1.11 | 0.57 |
| brick F212N | 0.62 | 0.41 |
| sgrb2 F480M (one detector per row) | 0.89 | 0 |

The written part repeats and follows the table.  sgrb2 F212N: two m2 runs whose
baked offsets differ by a 47.8 mas global re-bake agree per exposure to 0.07
mas (median).  sgrc F480M: across re-reductions whose rows changed by up to 11
mas, the recorded offsets followed the table change to within 0.05-0.24 mas
(median).  One write and one regeneration should therefore leave the written
rows near 0 and a second pass with nothing to write.

Rows it leaves, each reported with its reason: **m2_actionable** (m2's own
floor rule applies it), **incomplete** (a detector of the row is refused or
absent), **stale** (the baked offsets m2 recorded differ from the row
`fix_alignment` reads; this also makes a second pass from the same record a
no-op), **row_mismatch** (reader and writer resolve different rows),
**below_min** (row mean under `--min-mas`, default 0.5 mas, ~2.5 sigma for a
mean of four).  A record that did not pass is refused whole.

The 0.5 mas threshold sits below m2's 4 or 8 mas floor because the floor is set
for the per-detector distortion term, which a locked row cannot express (see
"The m2 correction floor" above).  The all-member row mean is the module-common
part: the row expresses it exactly and it repeats across runs, so its
threshold follows its measurement noise.

The rows reach the frames only on regeneration.  `fix_alignment` treats a frame
within `RAOFFSET_DISAGREE_TOL_ARCSEC` (default 0.05") of its row as current, so
regenerate from `_cal`, or rerun `fix_alignment` with that tolerance at or below
the value the script prints.  The script prints the `submit_reduction.sbatch`
command for the filters it wrote, with that tolerance exported.  The im0 mosaics are not stale-tagged: they stay
as good as the m2 verdict they passed.  The rows carry
`prov_stage='m2-writeback'` and the m2 record's date; the writer keeps a
`.pre_m2-writeback_<timestamp>` backup.

## Relationship to the other astrometry shields

* `measure_offset` / `measure_offset_grid` — the sanctioned measurement
  (CLAUDE.md rule #1); everything here builds on it.  `measure_offset` also
  returns `dra_err/ddec_err/n_peak` (MAD-based peak standard errors) and
  subsamples internally above `MAX_PAIRS_PER_WINDOW` so dense-catalog sweeps
  are memory-safe.
* `local_residual_map` — fine-scale (2″) matched-pair residual mapping,
  precondition-gated on a verified small global tie (it raises
  `GlobalTieNotVerifiedError` otherwise, which is what keeps it from becoming
  an ad-hoc dense-NN shortcut).
* `registration_failsafes.py` / the inter-frame overlap gate (PR #85) —
  release-time product checks.  The checkpoints complement them: they run
  DURING cataloging, at mas-level tolerances, and stop the error at its
  source.
