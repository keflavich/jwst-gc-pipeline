"""Stage astrometry checkpoints — measure, verify, and (early only) correct.

Implements the failsafe ladder around the cataloging iterations:

* **m2 checkpoint** (after the m12 merge — the first per-frame catalogs):
  build the per-(visit, filter) consensus (``visit_consensus``), re-measure
  every exposure's bulk offset against it, and tie the consensus to the
  absolute reference (VIRAC2/Gaia) with multiple independent checks.  A
  per-exposure disagreement > ``EXPOSURE_CONSENSUS_TOL_MAS`` (2 mas) or a
  verified reference correction means the first-pass ("im0") alignment is
  WRONG: the offsets table is corrected (with provenance), the stale merged
  ``_i2d`` mosaics are tagged ``*_im0_badastrom.fits``, and the affected
  frames must be regenerated from ``_cal`` (fix_alignment re-applies the
  corrected table — the ONLY sanctioned way to change a baked ``RAOFFSET``;
  see ``ASTROMETRY_WCS_CORRECTION_FLOW.md``).

* **m3..m6 checkpoints**: the SAME measurement, but the astrometric solution
  must not move any more — positions come from the same crf GWCS, so a shift
  at these stages means a real defect (centroiding systematics, a seed that
  dragged fits, a stale frame).  Any exposure- or reference-level shift above
  tolerance raises ``AstrometryRegressionError`` (blocking; override only via
  ``ALLOW_LATE_STAGE_ASTROM_SHIFT=1``).

* **cross-filter checkpoint** (at the m7 cross-band merge): the filter closest
  in wavelength to VIRAC2 Ks anchors the absolute frame; every other filter
  must agree with the anchor to < ``CROSSFILTER_TOL_MAS`` (5 mas) bulk, and no
  ``LOCAL_CELL_SIZE_ARCSEC`` (2") cell may carry a significant local offset >
  ``LOCAL_CELL_TOL_MAS`` (15 mas) — significance REQUIRED (error bars; one
  star is not a measurement).  Alongside those two GATES it also MEASURES the
  coherent, position-dependent part of each filter-to-anchor residual
  (``measure_residual_field``), which neither gate can see and which is the
  scale of the field's astrometric floor: on the Brick, per-component rms of
  0.51 mas (F405N/F466N), 1.40 (F212N/F182M), 2.50 (F212N/F405N), 3.42
  (F212N/F200W) and 4.47 (F182M/F115W), at a per-cell SEM of 0.02–0.13 mas.
  The amplitude does NOT simply track the SW/LW split -- two same-channel,
  same-detector pairs exceed it -- so bandpass separation is the better
  predictor.  Recorded, printed, never gates.

  The 2" cell gate is BLIND on a dense field, not merely insensitive: the
  reliability cut leaves ~1.2 stars per 2" cell against
  ``LOCAL_CELL_MIN_STARS = 10`` (measured on brick F212N/F182M), so the map
  returns ``n_cells = 0``, and an injection sweep on Brick geometry never trips
  it at any amplitude up to 30 mas/arcmin (issue #296).  That silence used to
  score as a pass; an empty or near-empty map is now reported as UNVERIFIED --
  never as a failure, since measuring nothing is a coverage fact rather than
  evidence of a misalignment -- via the record's ``unverified`` /
  ``all_verified``.

Every checkpoint writes a machine-readable record under
``{basepath}/astrometry_checkpoints/`` so the release gate can audit the full
ladder.  Nothing here ever edits ``_cal.fits`` or pokes a mosaic GWCS.
"""
import glob
import json
import os
from collections import namedtuple
from jwst_gc_pipeline.photometry.m2_correction_floors import (
    m2_correction_floor)
import re
from datetime import datetime, timezone

import numpy as np
from astropy import units as u
from astropy.table import Table

from .reference_blends import blended_reference_mask
from .exposure_trail import assess_visit_trails
from .satstar_consensus import consensus_with_satstars
from .visit_consensus import (
    EXPOSURE_CONSENSUS_TOL_MAS, DETECTOR_ANTISYMMETRY_MIN_MAS,
    MODULE_ANTISYMMETRY_MIN_MAS,
    ConsensusBuildError, DuplicateExposureError,
    build_visit_consensus,
    catalog_coords, detect_detector_antisymmetry,
    detect_module_antisymmetry, load_reference_catalog,
    measure_reference_tie, pick_reference_anchor_filter, select_reliable_stars,
    validate_bulk_prior,
    # The same-star SELECTION the #285 restriction uses: mutual nearest
    # partners within a radius, returning a boolean MASK and no offset.
    # Imported rather than re-written here so the nearest-neighbour pairing
    # lives in exactly one reviewed place (see
    # tests/test_no_adhoc_nn_median_astrometry.py) and so the survivor set is
    # found the same way the restriction that created it was.
    _mutual_match_mask,
)
from .astrometry_offsets import (measure_offset, local_residual_map,
                                 DEFAULT_SIGMA_CAP_MAS)
from .consensus_catalog import (pool_visit_consensi,
                                 write_filter_consensus)
from ..atomic_io import atomic_write, keep_a_copy, locked
from ..mast_names import jw_prefix
from . import naming
from .naming import ObservationFieldError, observation_field_token

# Stages at which a measured shift is EXPECTED to be possible and is CORRECTED
# (the first checkpoint after the first per-frame photometry).  At every later
# stage the solution must be stable and a shift is a defect.
CORRECTION_STAGES = ("m1", "m2", "m12")

# A reference correction is only APPLIED when it exceeds this (below it the
# im0 solution already agrees with the reference at the measurement floor).
#
# This gates the APPLY decision and the "measured but refused" report, both of
# which are about the magnitude of the CURRENT measurement.  It must NOT gate
# the frozen-stage STABILITY comparison, which asks a different question --
# has this number moved since m2 froze it -- and whose answer does not depend
# on the current value being large.  A tie frozen at 50 mas that now reads
# 1 mas has moved 49 mas (issue #398).
REFERENCE_APPLY_MIN_MAS = 2.0

#: ``source`` written on the correction that ties a whole visit consensus onto
#: the reference catalog.  The per-exposure corrections written alongside it say
#: ``<stage> visit-consensus``.  Read by ``cataloging._is_whole_consensus_shift``
#: to keep the reference tie out of the ASTROM_M2_CORRECTION_FLOOR_MAS filter --
#: the floor is for per-detector terms the offsets table cannot express, and a
#: rigid whole-visit shift is not one of those.
REFERENCE_TIE_SOURCE_SUFFIX = 'consensus->reference'

#: ``reference_tie['reference_kind']`` values.  ``VIRAC2`` is every field's
#: default (the absolute reference catalog itself); ``JWST_CONSENSUS`` marks
#: a filter tied through another filter's own JWST consensus catalog instead
#: (``alignment_config.tie_through_reference_filter`` — see
#: ``resolve_tie_reference``).
REFERENCE_KIND_VIRAC2 = 'virac2'
REFERENCE_KIND_JWST_CONSENSUS = 'jwst_consensus'
#: A Gaia-only seed refcat (``gaia_refcat.fits``), which the m2 checkpoint of a
#: Gaia-framed field with no ``gaia_virac2_refcat`` ties to (#1167).
REFERENCE_KIND_GAIA = 'gaia'
#: The dense list the image-level Roman frame tie (``reduction.roman_tie_wcs``,
#: issue #1468) fitted every frame to, named by the tie table's own meta
#: (``load_roman_tie_reference``).  Opt-in with ``ASTROM_REFERENCE=roman_tie``.
REFERENCE_KIND_ROMAN_TIE = 'roman_tie'
#: Selects the reference the visit and cross-filter checkpoints tie to.  Unset
#: (or empty) = the field's default (VIRAC2, or a reference filter's consensus);
#: ``roman_tie`` = the list the field's ROMTIE frames were tied to.
ASTROM_REFERENCE_ENV = 'ASTROM_REFERENCE'

#: Log label per ``reference_kind`` (the JWST-consensus label names its filter
#: at the call site).
_REFERENCE_KIND_LABEL = {REFERENCE_KIND_VIRAC2: 'VIRAC2',
                         REFERENCE_KIND_GAIA: 'Gaia',
                         REFERENCE_KIND_ROMAN_TIE: 'the Roman-tie reference'}

#: Slack (seconds) allowed between a reference filter's own m2 record's
#: ``date`` and the mtime of the consensus catalog it names, before
#: ``reference_filter_tie_settled`` calls the catalog stale.  The write order
#: within one m2 pass is consensus-catalog-then-record (see
#: ``run_visit_checkpoint``), so the catalog is always a little OLDER than its
#: own record; this only catches a record whose ``consensus_catalog`` field
#: resolved to a stale leftover file from an earlier, unrelated pass.
REFERENCE_FILTER_STALENESS_SLACK_SEC = 300.0


def _target_from_basepath(basepath):
    """Field name from a basepath, for callers that do not pass ``target``.

    Every field's products live under ``<root>/jwst/<field>/``, so the leaf
    directory IS the target (``brick``, ``gc2211_o023``,
    ``cloudef_controlfield``).  Returns None for an unusable basepath, which
    lands on the strict 0 mas default -- the safe direction.
    """
    if not basepath:
        return None
    return os.path.basename(os.path.normpath(str(basepath))) or None

# Late-stage (m3+) stability tolerance: the astrometric solution must not move.
STAGE_STABILITY_TOL_MAS = 2.0

# How close a star in the LATER stage's consensus must sit to an m2 consensus
# star for the two to be the same star when the frozen-stage baseline is
# re-measured on the survivors (_survivor_baseline_tie).
#
# This MIRRORS `build_visit_consensus(restrict_radius=0.15")`, which is what
# produced the stage consensus in the first place: pairing at a wider radius
# here would re-admit stars the restriction itself refused.  It is keyed to that
# radius rather than to the reference catalog's spacing -- the match is JWST
# consensus against JWST consensus, and those are far denser than VIRAC2.
# Measured
# nearest-neighbour separations in the catalogs this code actually pairs:
#
#     sickle f335m_o007   n=  2964   median 707 mas   5th pct 234
#     sickle f210m_o007   n=  9823   median 408 mas   5th pct  98
#     cloudc f182m_o002   n=123362   median 370 mas   5th pct  91
#     brick  f115w_o004   n= 75229   median 507 mas   5th pct  95
#
# so a sizeable minority of stars have a neighbour inside this radius and the
# pairing is safe because it is MUTUAL (see _mutual_match_mask), not because
# the radius is small compared with the spacing.
SURVIVOR_MATCH_TOL_MAS = 150.0

# The survivor re-measure needs enough stars for the tie to mean anything.
# Below EITHER floor it reports "could not re-measure" and the raw comparison
# stands.  The FRACTION matters independently of the count: two 90,000-star
# catalogs sharing 0.07% of their stars clear any absolute floor, and a tie
# measured on that intersection is not a statement about the two catalogs.
SURVIVOR_MIN_STARS = 50
SURVIVOR_MIN_FRACTION = 0.5

# Cross-filter agreement tolerances (m7 checkpoint).
CROSSFILTER_TOL_MAS = 5.0
LOCAL_CELL_TOL_MAS = 15.0
LOCAL_CELL_SIZE_ARCSEC = 2.0
LOCAL_CELL_MIN_STARS = 10
#: Below this many populated cells the local map has checked too little of
#: the field for a pass to mean anything -- reported as unverified, never as
#: a failure.  One cell out of thousands is not coverage.
LOCAL_CELL_MIN_CELLS = 4

# Cross-filter residual FIELD (measurement only, never gates).  The 2"/15 mas
# local map above is a blend/gross-patch detector and at GC densities it does
# not merely fail to reach significance -- it returns NO CELLS AT ALL (~1 star
# per 2" cell against LOCAL_CELL_MIN_STARS = 10), and the caller reads only
# n_flagged, so an empty map is indistinguishable from a clean one.  The field
# measurement uses cells large enough to hold hundreds of stars, so a smooth
# position-dependent filter-to-filter difference becomes visible.  On the Brick
# it is 0.51-4.47 mas rms per component at a median cell SEM of 0.02-0.13 mas
# -- 7-45 sigma, and invisible to both the 5 mas bulk gate and the cell gate.
CROSSFILTER_FIELD_CELL_ARCSEC = 45.0
CROSSFILTER_FIELD_MIN_STARS = 40

STALE_TAG = "_im0_badastrom.fits"


class AstrometryCorrectionRequiredError(RuntimeError):
    """The m2 checkpoint measured a real misalignment: the im0 (first-pass)
    alignment is wrong and the affected frames must be regenerated from
    ``_cal`` with the corrected offsets table BEFORE cataloging continues —
    every catalog position derives from the (stale) crf GWCS, so continuing
    would propagate the error."""


class AstrometryCheckpointFailedError(RuntimeError):
    """The checkpoint could not run its gate at all.

    Distinct from AstrometryCorrectionRequiredError (the gate RAN and demands a
    correction) and AstrometryRegressionError (a frozen solution MOVED).  This
    is "nothing was measured, because the inputs were malformed" -- currently
    only `duplicate_exposure`.  It has to be its own outcome: a checkpoint that
    measured nothing has not passed, and reporting it as a pass is how gc2211's
    gate was skipped for every observation (#350).
    """


class AstrometryRegressionError(RuntimeError):
    """A late-stage (m3+) checkpoint measured an astrometric shift.  The
    solution is supposed to be frozen after the m2 checkpoint; a shift here is
    a real defect and MUST be investigated, not re-corrected over."""


class CrossFilterAstrometryError(RuntimeError):
    """The cross-filter (m7) checkpoint failed: a filter disagrees with the
    anchor filter beyond tolerance, or a local cell carries a significant
    offset.  Blocking."""


class ReferenceFilterNotSettledError(RuntimeError):
    """A field ties non-reference filters through ``reference_filter``'s own
    JWST consensus catalog (``alignment_config.tie_through_reference_filter``),
    but that reference filter's own tie to VIRAC2 has not settled yet — no m2
    record, a record that did not pass (and was not overridden), a pass that
    just applied a bulk correction (its frame moved this run), or a consensus
    catalog older than its own record.  Blocking: the caller must NOT fall
    back to VIRAC2 silently, which would tie this filter to a different frame
    than the reference filter without saying so."""


class OffsetsTableUpdateError(RuntimeError):
    """The offsets-table correction could not be applied safely."""


def _utcnow_iso():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _env_flag(name):
    return os.environ.get(name, "").strip() == "1"


#: Env override restoring the pre-#312 meaning of ``passed`` (failures only).
#: Named like ALLOW_LATE_STAGE_ASTROM_SHIFT: an explicit, greppable decision to
#: proceed on a field the checkpoint could not verify, not a default.
ALLOW_UNVERIFIED_ENV = "ALLOW_UNVERIFIED_ASTROM_CHECKPOINT"

#: The BROADEST override: it demotes every blocking checkpoint in the run, at
#: every stage, including a CORRECTING stage's stop.  Read here only to RECORD
#: that it was set -- the demotions themselves live at the call sites in
#: ``cataloging.py``, which spell the same name and the same ``== "1"`` test.
WARN_ONLY_ENV = "ASTROM_CHECKPOINT_WARN_ONLY"

#: WHERE a FROZEN-stage failure stops the pipeline.  ``"stage"`` raises inside
#: the stage that measured it; ``"release"`` records it, says so loudly, and
#: lets the chain finish -- the release gate then refuses to stage the field.
#:
#: Default ``"release"``, and the reasoning is specific to the FROZEN stages.
#: m3 and later cannot change the astrometry -- the solution is frozen, which is
#: what makes a shift there a defect -- so the check is a MEASUREMENT wired up
#: as a CONTROL.  Raising in the stage buys one thing, not spending compute on a
#: run that will be refused, and costs three:
#:
#:   * the chain is `afterok`, so one filter's raise discards every other
#:     filter's finished stages.  cloudef 002 spent ten re-tie iterations
#:     reaching m2 and lost all of it at m3 (2026-08-18);
#:   * the products that would let someone DIAGNOSE the shift are never made,
#:     so every investigation starts by re-running the chain to get them;
#:   * every frozen-stage failure diagnosed so far has been a comparison
#:     artefact rather than movement -- the one-sided star restriction (#285),
#:     the full-set-vs-shared baseline (#430: sickle F335M read 2.23 mas of
#:     "movement" and 0.637 on the stars both stages carry), the refused-m2-tie
#:     inversion (w51 F140M), the absolute-vs-delta per-exposure gate (brick
#:     F115W).  Each cost a release-blocking stop and a PR.
#:
#: Nothing is waived: the failure is still measured, still written to the
#: checkpoint record with ``passed: false``, still printed, and
#: ``scripts/release/check_astrometry_checkpoints.py`` refuses to stage a field
#: carrying one.  What moves is WHERE the stop happens, from the middle of a
#: chain to the gate in front of the release.
#:
#: The m2 (CORRECTING) checkpoint is untouched by this and still raises in
#: place.  m2 is the only stage where the astrometry can still change, so its
#: stop is a control rather than a report -- it exists to send the field back
#: for regeneration, and there is nothing later that can do that for it.
CHECKPOINT_ENFORCE_ENV = "ASTROM_CHECKPOINT_ENFORCE"
ENFORCE_AT_STAGE = "stage"
ENFORCE_AT_RELEASE = "release"
DEFAULT_ENFORCEMENT = ENFORCE_AT_RELEASE


def checkpoint_enforcement():
    """``"stage"`` or ``"release"`` -- where a frozen-stage failure stops.

    An unrecognised value is a typo, and a typo must not silently choose the
    permissive branch: anything that is not exactly ``"release"`` enforces at
    the stage, which is the stricter of the two.
    """
    raw = os.environ.get(CHECKPOINT_ENFORCE_ENV, "").strip().lower()
    if not raw:
        return DEFAULT_ENFORCEMENT
    return ENFORCE_AT_RELEASE if raw == ENFORCE_AT_RELEASE else ENFORCE_AT_STAGE


def frozen_failure_is_deferred(merge_label):
    """True when a failure at ``merge_label`` is RECORDED for the release gate
    rather than raised where it was measured.

    One place states the policy, because there are TWO enforcement points and
    they disagreed: `run_visit_checkpoint` deferred while
    `cataloging._run_astrometry_stage_checkpoint` re-raised on the same
    ``failures`` list, so the deferral had no effect on whether a chain
    survived.  sickle m3 and cloudef m3 both printed "the release gate refuses
    this field" and then died (2026-08-19).

    A CORRECTING stage is never deferred: m2's stop is what sends the field back
    for regeneration, and nothing downstream can do that for it.
    """
    return (str(merge_label) not in CORRECTION_STAGES
            and checkpoint_enforcement() == ENFORCE_AT_RELEASE)


def override_reason_env(env_override):
    """The companion variable that carries the written justification."""
    return f"{env_override}_REASON"


def gate_override_state(env_override):
    """What an operator did to this gate, as a dict for the record.

    CLAUDE.md: "Do not disable (``ASTROM_CHECKPOINT=0``) or override
    (``ALLOW_LATE_STAGE_ASTROM_SHIFT``, ``ALLOW_CROSSFILTER_ASTROM_FAIL``)
    without written justification."  Nothing recorded whether an override had
    been used, so the justification had nowhere to live: the only trace was one
    WARNING line in a SLURM log, and the record on disk was identical whether
    the run had stopped at the gate or walked past it.

    Issue #258 is what that costs.  brick's m5 F200W record has been red since
    2026-07-23 and the run continued, so the override was set -- but two weeks
    later nothing on disk says by whom, or why, or against which of the four
    failures.  This is the same reasoning that already puts
    ``correction_floor_mas`` in the record.

    The reason is stored ONLY alongside a used override.  A ``<VAR>_REASON``
    left in the environment without the flag records nothing -- a justification
    for an override that did not happen would read as a waiver that did.  The
    reverse pair, the flag without a reason, IS recorded (``used`` true,
    ``reason`` empty) and is said loudly at the gate, because that is the state
    CLAUDE.md forbids.  An operator who sets the reason and forgets the flag
    therefore gets no trace of either, and the run stops at the gate as it
    would have anyway.
    """
    used = _env_flag(env_override)
    reason = os.environ.get(override_reason_env(env_override), '').strip()
    return dict(env=env_override, used=bool(used),
                reason=reason if used else '',
                reason_env=override_reason_env(env_override),
                enforcement=checkpoint_enforcement())


def record_gate_override(narrow_env, narrow_applies):
    """The ``gate_override`` block a checkpoint record should carry.

    ``ASTROM_CHECKPOINT_WARN_ONLY`` first, and with no condition attached to
    it.  It is the broadest of the three overrides -- it demotes EVERY
    blocking check in the run, at every stage, including a CORRECTING stage's
    stop -- so neither of the conditions that guard a narrow override applies
    to it, and the record that most needs to name it is precisely the one
    those conditions exclude: a PASSING record at a correcting stage.

    That is the arches m2 repair pass of 2026-08-28 (issue #581).  The run was
    given a written ``_REASON``, the demotion happened, and the record it named
    reads ``passed=True, correcting=True, gate_override=None`` -- so the
    release gate reported ``0 FAILED`` and exit 0, and the justification
    survived only in a SLURM log that rotates.  CLAUDE.md already promises this
    variable's justification is "stored in the checkpoint record's
    ``gate_override`` block"; for the two narrow overrides that was true.

    ``narrow_env`` is the override consulted at THIS record's own gate, and it
    stays conditional on ``narrow_applies``: reporting ``used: false`` for a
    gate the record never reached would read as a gate that was offered and
    declined.  With both set the broad one is what the record carries, because
    it is the one that demotes this stage's raise whether or not the narrow one
    is present.
    """
    if _env_flag(WARN_ONLY_ENV):
        return gate_override_state(WARN_ONLY_ENV)
    return gate_override_state(narrow_env) if narrow_applies else None


def _defer_to_release(msg, what, env_override):
    """Print the deferral and return True, or return False to raise here."""
    if _env_flag(env_override):
        reason = os.environ.get(override_reason_env(env_override), '').strip()
        print(f"WARNING (override {env_override}=1): {msg}", flush=True)
        if reason:
            print(f"  override justification: {reason}", flush=True)
        else:
            # Loud, and recorded: an override with no stated reason is the
            # state CLAUDE.md forbids, and the release gate reports it.
            print(f"  NO JUSTIFICATION RECORDED.  CLAUDE.md requires written "
                  f"justification for this override; set "
                  f"{override_reason_env(env_override)} to a sentence saying "
                  f"why, and it is stored in the checkpoint record beside the "
                  f"failure it waives.", flush=True)
        return True
    if checkpoint_enforcement() != ENFORCE_AT_RELEASE:
        return False
    print(f"\n{msg}\n\nASTROM CHECKPOINT: {what} FAILED and is recorded with "
          f"passed=false.  {CHECKPOINT_ENFORCE_ENV}="
          f"{ENFORCE_AT_RELEASE} (the default), so the chain CONTINUES and the "
          f"release gate refuses this field: run\n"
          f"    python scripts/release/check_astrometry_checkpoints.py --field <f>\n"
          f"Nothing here is waived -- the failure is measured, recorded and "
          f"blocking at the gate.  Set {CHECKPOINT_ENFORCE_ENV}="
          f"{ENFORCE_AT_STAGE} to stop inside the stage instead.", flush=True)
    return True


def _checkpoint_passed(failures, unverified_blocking):
    """``passed`` for a checkpoint record.

    ``unverified`` is TWO different things in one list, and only one of them is
    evidence of a problem:

      * COULD NOT MEASURE -- an unbuildable consensus (two exposures, almost no
        stars), an isolated footprint with no tie, a local cell map with one or
        two populated cells.  Nothing was measured, so nothing is being ignored.
        This is deliberately not fatal and is pinned by seven tests
        (``test_unbuildable_consensus_is_unverified_not_fatal`` among them).
        Failing here would stop a field for having too little data to check it.

      * MEASURED AND REFUSED -- m2 measured a gross consensus->reference offset,
        or read equal-and-opposite offsets across an exposure's modules, and
        declined to apply anything.  A number exists and says the field is
        misaligned; the checkpoint simply cannot act on it.

        The antisymmetry half of that is REFUSED, not explained away.  Since
        2026-09-04 it fires on a 15 mas A-B differential rather than 500 mas a
        side (issue #473), which is well inside the appliable range -- so the
        reading is no longer self-evidently unappliable, and detection does not
        establish that it is an alias either: a real rigid module offset comes
        back from the consensus in the identical antisymmetric shape (see
        ``visit_consensus._antisymmetric_pair``).  Both responses are therefore
        required and neither substitutes for the other: DISCARD the corrections,
        and record the visit here so a frozen stage cannot ship on it.

    Only the second blocks (#312).  cloudc F410M/nrcblong/visit002 is the case
    that named this: m2 MEASURED 731.47 mas, over
    REFERENCE_CROSSCHECK_GROSS_MAS, set ``apply_ok=False``, filed 8 exposures
    unverified and reported ``passed=True``.  Every iteration since 2026-08-04
    recorded the identical value with ``ncorr=0`` and the retie loop declared
    convergence -- because corrections had STOPPED, not because the visit was
    aligned.  Those 8 exposures drizzle 4.06" out of place.

    A gross offset is precisely the case m2 refuses to correct, so making the
    refusal invisible to the gate left the loudest evidence of misalignment as
    the one thing that could not stop the pipeline.
    """
    if failures:
        return False
    if unverified_blocking and not _env_flag(ALLOW_UNVERIFIED_ENV):
        return False
    return True


# A per-exposure/per-visit tie correction is mas-scale by construction: it
# removes guide-star jitter and the consensus->reference residual, not a gross
# pointing error.  Anything larger is an upstream measurement failure (a
# window-limited or spurious offset-histogram peak) and must never be baked
# into the table: cloudef accumulated a +102" ddec correction this way on
# 2026-07-28, compounding across re-tie iterations (13.5" -> 19.2" -> 27.1" in
# dra) until the table was unusable, with no guard firing.
#
# seed_offsets_table_from_consensus gates the RESULTING consensus row at this
# limit -- for its PER-EXPOSURE rows, which hold nothing but jitter, so their
# absolute value is bounded.  It is NOT true that a consensus table holds
# nothing else: the per-visit BULK tie lands in the same table under the
# (BULK_EXPOSURE, BULK_MODULE) sentinel row, and on the `consensus`-channel
# fields (w51, arches, gc-treasury) that row is how the field is tied to its
# reference.  Those rows are bounded by MAX_BULK_CORRECTION_ARCSEC there, the
# same way this module bounds the CORRECTION below (issue #395).  The curated
# VIRAC2locked tables carry legitimate arcsec-scale BULK offsets in their rows,
# so they cannot be gated on absolute value -- they are gated here, on the
# CORRECTION.
MAX_CORRECTION_ARCSEC = 0.5

# The per-VISIT BULK tie (consensus -> reference; exposure=None AND module=None)
# is a DIFFERENT quantity from per-exposure jitter and is legitimately large.
# Early-Cycle JWST visits that acquired the wrong guide star are really offset by
# arcseconds -- brick-1182 visit-001 by ~17-20", and ~4" / ~13" cases exist across
# the programme.  Correcting those IS the job, so the bulk tie is bounded only
# well above any real guide-star failure, at the sweep ceiling of measure_offset
# (60"): past that the "measurement" cannot even have come from a swept peak.
MAX_BULK_CORRECTION_ARCSEC = 60.0


def _positive_env_float(name, default, unit="arcsec"):
    """Read a positive float from the environment, else ``default``.

    A blank/whitespace value means "unset" (mirrors ``_env_flag`` above, which
    strips).  A non-positive or unparseable value is a configuration error, not
    a licence to refuse every correction: ``ASTROM_MAX_CORRECTION_ARCSEC=0``
    would otherwise make a 1 mas correction raise.

    ``unit`` is only the word the error messages use ("arcsec" for the
    correction limits; "mas" for ``REF_SIGMA_CAP_MAS``), so a bad value is not
    reported in the wrong unit.
    """
    raw = os.environ.get(name, "").strip()
    if not raw:
        return float(default)
    try:
        val = float(raw)
    except ValueError:
        raise OffsetsTableUpdateError(
            f"{name}={raw!r} is not a number (expected {unit}, e.g. 30)")
    if not (val > 0) or not np.isfinite(val):
        raise OffsetsTableUpdateError(
            f"{name}={raw!r} must be a positive, finite number of {unit}")
    return val


#: Opt-in gate (issue #965 follow-up review): the predicted-reference-sigma
#: cut/weight (``ref_sigma_pred_mas`` / ``ref_sigma_cap_mas`` on
#: ``measure_reference_tie``) is OFF by default for every checkpoint tie, even
#: when the refcat carries a ``sigma_pred_mas`` column.  Measured on o075,
#: o077 and o087 (2026-09, see the PR body's per-tile table), turning it on
#: moves the worst-cell reading -- sometimes down, sometimes up, and on o084 by
#: emptying the flagged cell below ``min_stars`` rather than fixing it, which
#: is a regression the checkpoint gate must not adopt silently.  Turning this
#: on is the maintainer's decision, made explicitly per-run, not a new
#: default: set ``REF_SIGMA_CUT_ENABLE=1``.  Named and tested like
#: ``ALLOW_UNVERIFIED_ENV``/``WARN_ONLY_ENV`` above.
REF_SIGMA_CUT_ENV = "REF_SIGMA_CUT_ENABLE"
#: Optional override of the sigma cap (mas) applied when the cut is enabled;
#: unset keeps ``astrometry_offsets.DEFAULT_SIGMA_CAP_MAS``.
REF_SIGMA_CAP_ENV = "REF_SIGMA_CAP_MAS"


def ref_sigma_cut_enabled():
    """Whether the predicted-reference-sigma cut/weight is turned on for this run."""
    return _env_flag(REF_SIGMA_CUT_ENV)


def _sigma_cut_kwargs(refcat):
    """``measure_reference_tie`` kwargs for the predicted-reference-sigma cut.

    OFF by default (``ref_sigma_cut_enabled()`` false): returns
    ``ref_sigma_pred_mas=None, ref_sigma_cap_mas=None`` unconditionally, so a
    refcat's ``sigma_pred_mas`` column changes nothing about the tie unless an
    operator opts in -- byte-for-byte the pre-#965 call at every one of this
    module's ``measure_reference_tie`` call sites.
    """
    if not ref_sigma_cut_enabled() or refcat is None:
        return dict(ref_sigma_pred_mas=None, ref_sigma_cap_mas=None)
    cap_raw = os.environ.get(REF_SIGMA_CAP_ENV, "").strip()
    # `_positive_env_float` validates (positive, finite, a real number) the
    # same way every other operator-facing knob in this module does; the
    # `DEFAULT_SIGMA_CAP_MAS` passed as its `default` is never returned here,
    # since this branch only runs when `cap_raw` is non-empty.
    cap = (_positive_env_float(REF_SIGMA_CAP_ENV, DEFAULT_SIGMA_CAP_MAS, unit="mas")
           if cap_raw else None)
    return dict(ref_sigma_pred_mas=refcat.get("sigma_pred_mas"),
               ref_sigma_cap_mas=cap)


def _is_bulk_correction(corr):
    """A per-visit bulk consensus->reference tie carries no exposure AND no
    module (see BULK_EXPOSURE / BULK_MODULE); anything else is per-exposure."""
    return corr.get("exposure") is None and corr.get("module") is None


def _declared_large_shift(visit, filtername, exposure, module, vgroup,
                          dra_onsky_arcsec, ddec_onsky_arcsec, dec_deg):
    """The reviewed shift (``reduction/declared_shifts.py``) that this
    per-exposure value agrees with, else ``None``."""
    from ..reduction.declared_shifts import within_declared_shift
    if exposure is None or module is None:
        return None
    return within_declared_shift(visit, filtername, exposure, module, vgroup,
                                 dra_onsky_arcsec, ddec_onsky_arcsec, dec_deg)


def _assert_correction_magnitudes(corrections, offsets_path,
                                  allow_declared=False):
    """Bound each correction by its KIND.

    Per-exposure jitter is mas-scale by construction, so it is held to
    ``MAX_CORRECTION_ARCSEC``.  That is the gate cloudef needed: its +102"
    runaway was written to a per-EXPOSURE row (F162M exposure 8).

    A per-visit BULK tie is held to the much looser
    ``MAX_BULK_CORRECTION_ARCSEC``, because a wrong-guide-star visit really is
    arcseconds off and auto-correcting it is legitimate.

    Both limits can be overridden with ``ASTROM_MAX_CORRECTION_ARCSEC`` /
    ``ASTROM_MAX_BULK_CORRECTION_ARCSEC`` when a deliberate re-authoring needs
    to go further.

    ``allow_declared`` additionally accepts a per-exposure correction that
    agrees with a reviewed shift in ``reduction/declared_exposure_shifts.csv``.
    Only a caller that also bounds the ACCUMULATED row may set it, or applying
    the declared shift twice would pass.
    """
    limit = _positive_env_float("ASTROM_MAX_CORRECTION_ARCSEC",
                                MAX_CORRECTION_ARCSEC)
    bulk_limit = _positive_env_float("ASTROM_MAX_BULK_CORRECTION_ARCSEC",
                                     MAX_BULK_CORRECTION_ARCSEC)
    big, nonfinite = [], []
    for corr in corrections:
        dra_as = float(corr["dra_onsky_mas"]) / 1000.0
        ddec_as = float(corr["ddec_onsky_mas"]) / 1000.0
        is_bulk = _is_bulk_correction(corr)
        ident = (corr.get("visit"), corr.get("filtername"),
                 "BULK" if is_bulk else corr.get("exposure"), corr.get("module"))
        # NaN must be caught EXPLICITLY: abs(nan) > limit is False, so a
        # non-finite correction would sail through the ceiling and poison the
        # row -- and assert_offsets_table_sane cannot catch it either, since its
        # collapse comparisons against NaN are all False.  That is the very
        # failure class this gate exists to stop.  (inf is caught by the
        # magnitude test, but check it here too rather than rely on that.)
        if not (np.isfinite(dra_as) and np.isfinite(ddec_as)):
            nonfinite.append(ident + (dra_as, ddec_as))
            continue
        lim = bulk_limit if is_bulk else limit
        if abs(dra_as) > lim or abs(ddec_as) > lim:
            shift = (_declared_large_shift(
                corr.get("visit"), corr.get("filtername"),
                corr.get("exposure"), corr.get("module"), corr.get("vgroup"),
                dra_as, ddec_as, corr.get("dec_deg"))
                if allow_declared and not is_bulk else None)
            if shift is not None:
                print(f"[declared-shift] {shift.identity}: ({dra_as:+.4f}, "
                      f"{ddec_as:+.4f})\" on-sky accepted past the {lim}\" "
                      f"per-exposure ceiling -- {shift.reason}", flush=True)
                continue
            big.append(ident + (round(dra_as, 4), round(ddec_as, 4),
                                f"limit={lim}\""))
    if nonfinite:
        raise OffsetsTableUpdateError(
            f"{len(nonfinite)} non-finite correction(s) will NOT be applied to "
            f"{os.path.basename(offsets_path)} -- a NaN/inf offset is a failed "
            f"upstream measurement, and writing it silently destroys the row "
            f"(no downstream guard compares true against NaN).  "
            f"(visit, filter, exposure, module, dra\", ddec\"): {nonfinite}")
    if big:
        raise OffsetsTableUpdateError(
            f"{len(big)} correction(s) exceed their magnitude limit and will "
            f"NOT be applied to {os.path.basename(offsets_path)}.  A "
            f"per-exposure tie correction is mas-scale (limit {limit}\"); a "
            f"per-visit BULK tie may be arcseconds (limit {bulk_limit}\") but "
            f"not this large.  A correction over its limit means the upstream "
            f"measurement is wrong -- a window-limited or spurious peak -- not "
            f"that the frame is really that far off.  (visit, filter, exposure, "
            f"module, dra\", ddec\", limit): {big}.  For a deliberate gross "
            f"re-authoring, raise ASTROM_MAX_CORRECTION_ARCSEC / "
            f"ASTROM_MAX_BULK_CORRECTION_ARCSEC with written justification.")


# ---------------------------------------------------------------------------
# im0 invalidation: stale-tagging merged mosaics
# ---------------------------------------------------------------------------

def mark_i2d_stale(i2d_paths, reason, record_dir=None):
    """Tag stale first-pass merged mosaics: ``*_i2d.fits`` ->
    ``*_i2d_im0_badastrom.fits`` (rename, never delete/overwrite), and drop a
    sidecar JSON documenting why.  Returns the list of (old, new) renames."""
    renames = []
    for path in i2d_paths:
        if not os.path.exists(path):
            continue
        if path.endswith(STALE_TAG):
            continue
        if not path.endswith(".fits"):
            raise OffsetsTableUpdateError(f"refusing to stale-tag non-FITS {path}")
        new = path[:-len(".fits")] + STALE_TAG
        n = 1
        while os.path.exists(new):
            new = path[:-len(".fits")] + STALE_TAG.replace(".fits", f".{n}.fits")
            n += 1
        os.rename(path, new)
        sidecar = new + ".why.json"
        with open(sidecar, "w") as fh:
            json.dump(dict(original=path, renamed_to=new, reason=reason,
                           date=_utcnow_iso()), fh, indent=2)
        renames.append((path, new))
    if record_dir and renames:
        os.makedirs(record_dir, exist_ok=True)
        with open(os.path.join(record_dir, "stale_i2d_renames.json"), "a") as fh:
            for old, new in renames:
                fh.write(json.dumps(dict(old=old, new=new, reason=reason,
                                         date=_utcnow_iso())) + "\n")
    return renames


#: The observation token every stage-3 product carries:
#: ``jw{proposal:05d}-o{obs:03d}[-{obs:03d}...]_t{target}_...``.  The PROPOSAL
#: half matters as much as the observation half -- ngc6334 is imaged by 6778
#: and 7213 into ONE tree, and both call their observation 001, so an obsid
#: alone cannot separate them (``naming.SHARED_TREE_PROPOSALS``).
_OBS_TOKEN_RE = re.compile(r'^jw(?P<proposal>\d+)-o(?P<obs>\d+(?:-\d+)*)_')


class ObservationScopeError(ValueError):
    """``observation=`` names neither an observation nor a proposal."""


class ObservationScopeMatchedNothingError(RuntimeError):
    """An observation scope matched no product in a ``<FILTER>/pipeline`` dir.

    Raised rather than returning ``[]``, because an empty return reads as
    "nothing to quarantine" and the run continues with a corrected offsets
    table and un-quarantined stale mosaics.  Silent zero-tagging is a worse
    failure than the over-tagging the scope exists to stop: the over-tag is
    loud (the release gate refuses a field that was quarantined), the
    zero-tag is not (the gate passes a field whose mosaics are stale).
    """


class ObservationScope(namedtuple('ObservationScope', 'obsids proposals')):
    """Which mosaics a scope claims.  ``None`` in a slot = no constraint."""

    __slots__ = ()

    @property
    def unscoped(self):
        return self.obsids is None and self.proposals is None


def observation_scope(observation):
    """Parse an observation/proposal token into an :class:`ObservationScope`.

    Callers spell this several ways and they all have to land on the same
    mosaics:

    * ``'2'`` / ``'02'`` / ``'002'`` -- ``--field``, ``options.field`` and
      ``run_astrometry_checkpoint --obsid``, none of which is padded for us.
      Normalised through ``naming.observation_field_token``, the SINGLE source
      for that rule (issue #316: a consumer that re-derives the spelling does
      not raise, it matches nothing).  ``--obsid 3`` used to give ``{'3'}``
      while every m4 mosaic carries ``o003``, so the scope matched nothing.
    * ``'o002'`` / ``'_o002'`` -- ``apply_m2_checkpoint_corrections
      --obs-token``, whose value is the record-FILENAME token.
    * ``'_j6778'`` -- the same ``--obs-token`` on a SHARED-TREE proposal.
      ``naming.perframe_obs_token`` stamps ``_j{proposal}`` (not ``_o{obs}``)
      for ``naming.SHARED_TREE_PROPOSALS`` (7213, 6778 -> ngc6334), and
      ngc6334's checkpoint records are named that way on disk today, so this
      is a REQUIRED value of the flag rather than an exotic one.  It names a
      PROPOSAL, and 438 ngc6334 mosaics carry ``jw06778``/``jw07213`` and no
      such obsid -- read as an obsid it matched zero files.
    * ``'001-002'`` / ``'002-998'`` -- a JOINT association, which
      ``fields.Obs.joint_obsids`` carries and ``_resolved_obsid`` returns
      verbatim (sickle MIRI, sgrb2 MIRI).  It names BOTH observations, so it
      becomes a two-element set; matched as one opaque string it finds no
      mosaic at all.
    * ``'_j7213_o001'`` -- both halves, which ``naming
      .merged_catalog_module_token`` concatenates.  Parsed part by part.

    ``None``, ``''`` and the ``'*'`` wildcard obsid (also ``'o*'``, ``'_o*'``)
    give an unscoped result: they mean "this run cannot say which observation
    it is", and the caller's contract for that is the pre-existing unscoped
    behaviour.

    A token that is neither raises ``ObservationScopeError`` -- it would
    otherwise become a scope that quietly matches nothing.
    """
    if observation is None:
        return ObservationScope(None, None)
    text = str(observation).strip()
    if not text:
        return ObservationScope(None, None)
    obsids, proposals = set(), set()
    for chunk in text.lstrip('_').split('_'):
        if not chunk:
            continue
        if chunk[:1] in ('j', 'J') and chunk[1:].isdigit():
            proposals.add(f'{int(chunk[1:]):05d}')
            continue
        body = chunk[1:] if chunk[:1] in ('o', 'O') else chunk
        if not body or '*' in body:
            continue                    # wildcard obsid: no constraint
        try:
            obsids.update(observation_field_token(body).split('-'))
        except ObservationFieldError as exc:
            raise ObservationScopeError(
                f'observation={observation!r} names neither an observation '
                f'(NNN, oNNN, _oNNN, or a joint NNN-NNN) nor a proposal '
                f'(_j{{proposal}}, the shared-tree token for '
                f'{naming.SHARED_TREE_PROPOSALS}).  Refusing to build a scope '
                f'from it: it would match no mosaic on disk and stale-tag '
                f'nothing.') from exc
    return ObservationScope(frozenset(obsids) or None,
                            frozenset(proposals) or None)


def observation_ids(observation):
    """The OBSERVATION half of :func:`observation_scope` (or None).

    Kept as the narrow question "which obsids does this token name"; a
    ``_j{proposal}`` token names none, and its scope lives in the proposal
    half, so do not use this alone to decide whether a token is scoped -- ask
    ``observation_scope(...).unscoped``.
    """
    return observation_scope(observation).obsids


def _basename_scope(basename):
    """The (obsids, proposal) a stage-3 mosaic basename declares.

    ``jw02221-o001_t001_nircam_clear-f410m-merged_i2d.fits`` -> ``({'001'},
    '02221')``; the joint ``jw05365-o002-998_t001_miri_..._i2d.fits`` belongs
    to BOTH 002 and 998.  ``(frozenset(), None)`` when the basename carries no
    such token, which the caller reads as "cannot attribute".
    """
    m = _OBS_TOKEN_RE.search(basename)
    if m is None:
        return frozenset(), None
    obs = frozenset(f'{int(part):03d}'
                    for part in m.group('obs').split('-') if part)
    return obs, f"{int(m.group('proposal')):05d}"


def _in_scope(path, scope):
    """Does ``path`` belong to ``scope``?  An unattributable file always does."""
    got_obs, got_proposal = _basename_scope(os.path.basename(path))
    if (scope.proposals is not None and got_proposal is not None
            and got_proposal not in scope.proposals):
        return False
    if scope.obsids is not None and got_obs and not (got_obs & scope.obsids):
        return False
    return True


def find_i2d_for_filter(basepath, filtername, extra_globs=(), observation=None):
    """Locate the first-pass (im0) ``_i2d.fits`` mosaics for a filter.

    ``observation`` scopes the result to ONE observation's (or one proposal's)
    mosaics.  Every stage-3 product in a ``<FILTER>/pipeline`` directory is
    named ``jw{proposal}-o{obs}_t{target}_...``, but the globs below match on
    the FILTER alone -- so in a directory holding more than one observation
    they return every observation's mosaics, and the caller
    (``mark_i2d_stale``) renames all of them to ``*_im0_badastrom.fits``.  One
    tile's m2 correction then quarantines its neighbours' good mosaics, and
    the release gate refuses the neighbours.

    That is already live.  Enumerating every ``<FILTER>/pipeline`` directory
    under ``/orange/adamginsburg/jwst`` on 2026-09-03 with this function, 186
    of them hold 6666 mosaics and NINE hold more than one (proposal,
    observation) pair: cloudef F162M/F360M (002 + the 005 control field), m4
    F150W2/F322W2 (002 + 003), sgrb2 F2550W and sickle F1130W/F1500W (a joint
    ``o001-002``/``o002-998`` association beside its solo parts), and ngc6334
    F200W/F470N -- which hold TWO PROPOSALS, 6778 and 7213, both calling their
    observation 001.  10678 (the GC Treasury) puts all 139 of its observations
    in ONE tree, so a correction on tile 088 would stale-tag 138 innocent
    tiles.

    ``observation`` accepts every spelling ``observation_scope`` documents:
    ``'2'``, ``'002'``, ``'o002'``, ``'_o002'``, the joint ``'001-002'`` and
    the shared-tree ``'_j6778'``.  ``None`` -- the default, and what the
    ``'*'`` wildcard obsid resolves to -- keeps the unscoped behaviour, which
    is what a single-observation tree needs and what every caller had before.

    Two fail-open cases are handled explicitly, because a scope that matches
    nothing tags nothing:

    * a matched file whose basename carries NO observation token is KEPT: it
      cannot be attributed, and dropping it would leave a genuinely stale
      mosaic untagged.  Of the 6666 files measured above, 0 lacked a token, so
      this is a guard rather than a routine path;
    * a scope that matches NO observation-tagged product in the
      ``<FILTER>/pipeline`` directory at all raises
      ``ObservationScopeMatchedNothingError``
      (``_refuse_empty_scope``).  That is the signature of a MIS-SPELLED
      scope, and every spelling this function cannot read degrades the same
      silent way: before this floor, ``--obs-token _j6778`` took ngc6334 from
      438 mosaics to 0, ``--obsid 3`` took m4 F322W2 from 52 to 0 (while
      ``--obsid 003`` gave 16), and a mistyped ``--field 012`` took brick
      F200W from 60 to 0.  ``mark_i2d_stale([])`` renames nothing, writes no
      ledger line and returns ``[]``, so the run carried on with a corrected
      offsets table, stale mosaics still in place, and a release gate with
      nothing to refuse.  An observation that IS present in the directory but
      has no un-tagged mosaic returns ``[]`` quietly -- a second correction
      pass over an already-quarantined observation, or a proposal that does
      not image this filter (ngc6334 F162M is 7213-only), has nothing to do.

    ``extra_globs`` are NOT scoped -- they are the caller's own literal
    patterns, and narrowing them here would silently discard matches the
    caller asked for by name.  They are also outside the floor, for the same
    reason.
    """
    pats = [
        f"{basepath}/{filtername.upper()}/pipeline/*-{filtername.lower()}-*_i2d.fits",
        f"{basepath}/{filtername.upper()}/pipeline/*_{filtername.lower()}_*_i2d.fits",
    ]
    out = []
    for pat in pats:
        out.extend(p for p in glob.glob(pat) if not p.endswith(STALE_TAG))
    scope = observation_scope(observation)
    if not scope.unscoped:
        kept = [p for p in out if _in_scope(p, scope)]
        if out and not kept:
            _refuse_empty_scope(basepath, filtername, observation, scope, out)
        out = kept
    for pat in extra_globs:
        out.extend(p for p in glob.glob(pat) if not p.endswith(STALE_TAG))
    return sorted(set(out))


def _refuse_empty_scope(basepath, filtername, observation, scope, found):
    """Raise unless the scope is a real, present observation with no mosaic.

    Two ways the scoped set can come back empty:

    * the scope names an observation/proposal that IS in this
      ``<FILTER>/pipeline`` directory -- it has ``_crf``/``_cal`` products, or
      its mosaics were already renamed ``*_im0_badastrom.fits`` by an earlier
      correction pass -- and simply has no un-tagged mosaic left to tag.  That
      is legitimate (a re-run over an already-quarantined observation; a
      proposal that does not image this filter), so return quietly;
    * the scope matches NO file in the directory at all.  That is a spelling
      the products do not use, and returning ``[]`` would report "no stale
      mosaics" for a filter whose offsets table was just corrected.
    """
    pipeline = os.path.join(basepath, filtername.upper(), 'pipeline')
    tokened = [(path, _basename_scope(os.path.basename(path)))
               for path in glob.glob(os.path.join(pipeline, '*'))]
    tokened = [(path, sc) for path, sc in tokened if sc[1] is not None]
    if any(_in_scope(path, scope) for path, _ in tokened):
        return
    present_obs = sorted({o for _, (obs, _) in tokened for o in obs})
    present_proposals = sorted({prop for _, (_, prop) in tokened})
    raise ObservationScopeMatchedNothingError(
        f"observation={observation!r} matches none of the {len(tokened)} "
        f"observation-tagged product(s) in {pipeline} "
        f"({len(found)} of them are un-tagged mosaics the filter globs "
        f"returned).  Present there: observations "
        f"{present_obs or 'none'}, proposals {present_proposals or 'none'}.  "
        f"Parsed scope: obsids="
        f"{sorted(scope.obsids) if scope.obsids else None}, proposals="
        f"{sorted(scope.proposals) if scope.proposals else None}.  Refusing "
        f"to report zero stale mosaics: the caller RENAMES what this returns, "
        f"so an empty answer quarantines nothing and leaves the stale im0 "
        f"mosaics in place behind an offsets table that was just corrected -- "
        f"and the release gate then passes a field it should refuse.  Pass "
        f"the observation the way the products spell it (NNN / oNNN / _oNNN, "
        f"a joint NNN-NNN, or _j{{proposal}} for a shared tree such as "
        f"ngc6334), or pass observation=None for the unscoped lookup.")


# ---------------------------------------------------------------------------
# offsets-table correction (the ONLY authoring channel for the tie)
# ---------------------------------------------------------------------------

def _assert_module_granularity(corrections, tbl, offsets_path):
    """Refuse per-module corrections a Module-less table cannot express.

    Corrections are keyed ``(visit, exposure, module)``, but the apply loop
    skips the module narrowing when the table has no ``Module`` column.  Every
    detector's correction for one exposure then lands on the SAME row,
    additively: 8 detectors x +0.4" each -> +3.2" on the row, with every
    individual correction legal under the magnitude ceiling.

    That is the mechanism behind the cloudef runaway -- jw02092002001 exp 8
    F162M went 7302 -> 51166 -> 73111 mas of accumulated prov across successive
    writes on a Module-less table.  The magnitude ceiling alone cannot see it,
    because the over-correction is a SUM of legal parts.

    Mirrors the existing "per-exposure correction on a per-visit table"
    refusal: the fix is to rebuild the table with ``--per-module`` so the
    corrections match its rows 1:1.

    NOTE this is the COARSE half of the check.  Having a ``Module`` column is
    not the same as having it at the corrections' granularity -- a table whose
    rows are module FAMILIES (``nrca``/``nrcb``/``nrcalong``/``nrcblong``) still
    collapses four DETECTOR corrections (``nrca1``..``nrca4``) onto one row.
    That case is caught row-wise by ``_assert_one_correction_per_row`` below.
    """
    if "Module" in tbl.colnames:
        return
    per_key = {}
    for corr in corrections:
        if corr.get("module") is None:
            continue        # bulk tie: module-independent by construction
        key = (str(corr.get("visit")), str(corr.get("filtername")),
               corr.get("exposure"))
        per_key.setdefault(key, set()).add(str(corr["module"]))
    clashes = {k: sorted(v) for k, v in per_key.items() if len(v) > 1}
    if clashes:
        raise OffsetsTableUpdateError(
            f"{os.path.basename(offsets_path)} has no Module column, but "
            f"{len(clashes)} (visit, filter, exposure) key(s) carry corrections "
            f"for MORE THAN ONE module -- they would all match the same row and "
            f"be summed into an N-fold over-correction (this is how cloudef ran "
            f"away).  Rebuild the table per-module "
            f"(build_virac2_offsets --per-module) so corrections map 1:1, or "
            f"pool the modules into a single correction first.  "
            f"Offending keys: {sorted(clashes.items())[:4]}")


def _assert_one_correction_per_row(corrections, tbl, offsets_path):
    """Refuse a correction set that is FINER than the table's rows.

    The general form of the module/vgroup granularity refusals above, checked
    against the rows the apply loop would actually touch rather than against a
    key the table may or may not carry.  Two corrections landing on one row are
    SUMMED, and every part can be legal under the per-correction magnitude
    ceiling -- so the sum is invisible to every other guard.

    This is the sgrc/cloudc/cloudef divergence of 2026-07-30..08-01.  Their
    tables DO carry a ``Module`` column, so ``_assert_module_granularity``
    returned early -- but the column holds module FAMILIES while the m2
    visit-consensus emits one correction per DETECTOR.  Measured on the live
    checkpoint records: sgrc F115W put 45 detector corrections onto 12 rows (4
    per row), cloudc F182M put 64 onto 32 (up to 11 per row).  Each re-tie
    iteration therefore added roughly the SUM of four detectors' SIAF-class
    residuals to one row instead of their common part, and the tables ran away
    (sgrc accumulated 185.7 -> 525.7 -> 1678.5 mas over three iterations).

    The fix at the CALLER is ``pool_corrections_to_table_granularity`` -- a
    module-family row can only express the module-COMMON shift, so the
    per-detector residuals must be pooled before they are applied, not summed.
    """
    hits = {}
    for corr in corrections:
        if _is_bulk_correction(corr):
            continue        # see _is_bulk_correction: broad BY DESIGN
        idx = _match_rows(corr, tbl)
        for i in idx:
            hits.setdefault(int(i), []).append(corr)
    over = {i: v for i, v in hits.items() if len(v) > 1}
    if not over:
        return
    worst = sorted(over.items(), key=lambda kv: -len(kv[1]))[:3]
    detail = []
    for i, cs in worst:
        row = tbl[i]
        who = sorted({str(c.get("module")) for c in cs})
        detail.append(
            f"row {i} (visit={row['Visit']} filt={row['Filter']} "
            f"exp={row['Exposure'] if 'Exposure' in tbl.colnames else '-'} "
            f"mod={row['Module'] if 'Module' in tbl.colnames else '-'}) <- "
            f"{len(cs)} corrections from modules {who}")
    raise OffsetsTableUpdateError(
        f"{len(over)} row(s) of {os.path.basename(offsets_path)} would receive "
        f"MORE THAN ONE correction in a single write, and they are SUMMED -- an "
        f"N-fold over-correction whose parts are each legal under the magnitude "
        f"ceiling.  The correction set is finer-grained than the table's rows "
        f"(typically per-DETECTOR corrections against module-FAMILY rows).  "
        f"Pool them to the table's granularity first -- pass pool=True to "
        f"update_offsets_table, or --pool to "
        f"scripts/reduction/apply_m2_checkpoint_corrections.py / "
        f"run_astrometry_checkpoint.py -- or rebuild the table at the "
        f"corrections' granularity.  {'; '.join(detail)}")


def pool_corrections_to_table_granularity(corrections, offsets_path,
                                          tbl=None, stat="mean"):
    """Collapse corrections that share a table row into one.

    A module-FAMILY offsets row cannot express a per-DETECTOR shift: the four
    detectors of a NIRCam module sit at fixed SIAF positions within it, so their
    individual residuals are a distortion/DVA-class systematic the row has no
    freedom to remove.  What the row CAN express is the part they share, so
    every correction landing on one row is combined into one.

    **The per-detector part is discarded on purpose, and that was DECIDED.**  The
    obvious alternative -- stop pooling, give a module-family table a row per
    detector and write each detector's own correction -- was put to the
    maintainer on 2026-09-06 and answered no (issue #697).  The discard is
    therefore not a stopgap until the table gets finer rows, and code that finds
    the pooling lossy should not "fix" it by widening a module-family table.

    **Scope: the module-LOCKED channel, the only one whose rows are coarser than
    the corrections.**  ``cataloging.py`` calls this function under
    ``_channel == 'locked'``.  On the ``consensus`` channel nothing is pooled
    and the per-detector part is NOT discarded:
    ``seed_offsets_table_from_consensus`` keys rows by (visit, filter, exposure,
    module) at whatever granularity the corrections arrive in, so each detector
    gets its own row.  10 live consensus tables carry 819 detector-keyed rows
    today, every one ``prov_stage='m2'``, ``prov_source='m2 visit-consensus'``,
    none pooled (measured 2026-09-06: w51 6151 289 rows, crowded_l3 9438 151,
    m4 1979 89 / 1979_o002 88 / 1979_o003 1, ngc6397 1979 70, ngc6334 7213 51,
    arches 2045 41, cloudef 2092 30, m92 1334 9).  10678 (GC treasury) is a
    consensus field with no table yet, so its first m2 under
    ``ASTROM_CHECKPOINT_APPLY=1`` SEEDS one at detector granularity.  That is
    intended and #697 does not change it -- see the CALIBRATION TERM paragraph
    below.

    The decision rests on the calibration report the request was made conditional
    on, ``reports/per_detector_offsets.md``: the per-detector term is not static.
    On sky (the 2026-08-07 run, 34,672 measurements over 11 fields) every
    detector's between-field scatter exceeds its mean, every one changes sign
    from field to field, and pooling the fields together every one is consistent
    with zero at <=0.9 sigma.  In the de-rotated re-run (2026-08-25, 73,673
    measurements, 17,108 module-groups, 139 field-band angles) rotating each
    measurement by its band's PA_V3 drops the summed between-field sd 2.912 ->
    1.679, but a shuffled-angle control reproduces 1.928 of that, so the
    shrinkage is axis mixing rather than a real static term.  Writing a term
    that reverses between observations means the next observation reads it back
    with the wrong sign.  And a per-detector placement term is an
    INSTRUMENT-frame quantity: even were it static, an on-sky per-(visit,
    exposure, module) row could not carry it -- its home is the distortion/SIAF
    layer (#689's per-filter table, #299's unwired solver).

    What #697 refuses is a per-detector CALIBRATION TERM -- a value derived from
    MANY observations and written as a static per-detector row -- not the
    detector token itself.  Rows keyed by detector are representable, read
    correctly and in live use: ``_apply_module_rows`` matches an exact row value
    first, ``fix_alignment`` matches a ``Module`` cell against the detector name
    or its digit-stripped root, and the consensus tables above hold each frame's
    OWN measured tie per detector, with real within-module spread (per-exposure
    median 4.83 mas on w51 6151, 3.93 on ngc6397 1979, 3.12 on m4 1979_o002,
    1.13 on cloudef 2092; largest single group 17.60 mas, on arches 2045).  No
    schema check separates a measured tie from a derived term -- same column,
    same bytes -- so what guards against the latter is this pooling and
    ``_assert_one_correction_per_row``, not a row-shape test.

    **The MEAN, not the median** (and never the sum).  A robust statistic earns
    its cost when the population it protects against exists, and at these group
    sizes it mostly does not.  The protection comes INSTEAD from the spread
    refusal below, which rejects a group whose members disagree by more than
    ``MAX_POOL_SPREAD_MAS`` rather than quietly averaging it.  A median INSIDE
    that limit silently down-weights a member the refusal has already judged
    acceptable.

    Two things to be clear about, because earlier versions of this docstring
    were not:

    * **For half the groups this changes nothing.**  Group size, counted
      straight from ``pooled_from`` in the records (2026-08-15, 1052 records,
      285 unique groups): **N=2 51.6%**, N=3 27.7%, N=4 20.7%.  At N=2 the
      median IS the mean.  So the change reaches the ~48% at N>=3, where the
      median keeps one of three, or averages the middle two of four and
      discards the outer pair.
    * **A member is not always the consensus of thousands of stars.**  Over the
      per-detector measurements in the live records the median is ~4700 matched
      stars, but 20% are under 1000 and the 1st percentile is ~100.  The group
      this function now refuses (gc2211 F200W exposure 4) has members built from
      54-69 stars.  So "no blunders to protect against" is not true by
      construction; it is true because the spread refusal catches the case a
      median would otherwise dilute.

    Over the groups this function actually pools -- after ``_assert_poolable``
    and the spread refusal have removed the ones it refuses, the only population
    where the choice of statistic has any effect -- the two statistics differ by
    more than 0.5 mas in **19%** of groups, and the largest single difference is
    **2.7 mas**.  At N=3 the typical difference is 0.63 mas against a typical
    pooled correction of 2.42 mas, i.e. ~26% of the correction, and against a
    2.0 mas exposure-consensus tolerance.

    **Where the mean is bounded rather than protected.**  Inside the refusal's
    limit the mean does move where a median would not: with the other members at
    zero and one at the limit ``L``, the pooled value shifts by ``L/3`` at N=3
    and ``L/4`` at N=4 -- so at the current ``MAX_POOL_SPREAD_MAS = 50`` that is
    16.6 and 12.5 mas, several times the 2.0 mas exposure-consensus tolerance.
    Those are the true maxima, not examples.  The bound is
    ``(N-1)/N * MAX_POOL_SPREAD_MAS`` in the worst case, and tightening the
    limit tightens it proportionally: the largest separation among groups
    actually pooled today is 16.4 mas (99th percentile 11.4), so a limit of
    20 mas would refuse nothing currently pooled and cap the shift at 6.7 mas.
    That is a gate change and is left as a decision rather than taken here;
    weighting each member by its own measured precision removes the question
    entirely and is issue #386.

    Regenerate every figure above with ``reports/measure_pooling_population.py``,
    which reports the size distribution directly from the records and the
    difference figures from a reconstruction it validates against each record's
    own pooled value (discarding the ~35% it cannot verify, rather than counting
    them).
    An earlier version of this docstring said 14.6 mas; that group is gc2211
    F200W exposure 4, whose members sit 76 mas apart, and the spread refusal
    below now rejects it -- so that figure cannot occur under this code.

    A better answer than either exists and is deliberately NOT taken here: each
    member already reports its own measured precision (``dra_err``/``ddec_err``,
    spanning 0.011-6.02 mas in the records), and weighting by it needs neither
    statistic's assumption.  It is a wider change -- those errors are dropped at
    three hops before they reach this function -- and is issue #386, now carried
    as a row of tracker #800.  The 2026-09-06 answer on #697 raises its standing
    rather than settling it: on a module-family table, how the members are
    combined onto the one row is now the only lever on the per-detector spread,
    permanently rather than until the table is widened.

    Returns a NEW list; corrections that own their row are passed through
    unchanged.  Pooled entries carry the member modules and count in ``source``
    so the provenance names what was collapsed.

    Applying this BEFORE the actionability floor is what makes the re-tie loop
    converge: four detector residuals of a few mas that largely cancel pool to a
    sub-floor module shift, and the checkpoint passes instead of writing their
    sum.  Summing them is what made sgrc diverge.

    Pooling is deliberately NARROW.  It only ever collapses detectors of ONE
    module family, and only when each contributes at most one correction:

    * ACROSS families is refused.  "the four detectors sit at fixed SIAF
      positions within it" is the whole justification, and it does not extend
      to medianing module A against module B -- the A/B seam is a systematic
      this project tracks separately.  Refusing also keeps
      ``_assert_module_granularity``'s Module-less refusal intact: on a table
      with no Module column every module lands on the same row, so the group
      spans families and pooling stops rather than quietly applying an
      A/B-averaged shift.  (sgrb2's VIRAC2locked table is exactly this shape
      and is a live ``locked`` field.)
    * REPEATED modules within a group are refused.  Two corrections for the
      same module on one row are not detectors of that module, they are two
      physically distinct things the table cannot tell apart -- e.g. sgrb2's
      records carry corrections with no vgroup at all against a Vgroup-less
      table, so two pointings collide.  Pooling must not absorb what the
      vgroup guard exists to stop.
    """
    if tbl is None:
        tbl = Table.read(offsets_path)
        if "Visit" not in tbl.colnames:
            # every granularity guard below narrows on Visit; without it they die
            # on KeyError, which is the wrong class to escape a guarded writer.
            raise OffsetsTableUpdateError(
                f"{offsets_path} has no Visit column ({tbl.colnames}) -- a "
                f"correction cannot be matched to a row without one")
    corrections = list(corrections)
    # Magnitude ceiling BEFORE the members are combined.  Pooling cannot inflate a correction
    # past the ceiling (a mean cannot exceed its largest member), so the risk
    # runs the other way: a
    # detector whose measurement blew up is averaged out of existence and the
    # operator never learns the measurement failed.  Check the MEMBERS.
    _assert_correction_magnitudes(corrections, offsets_path)
    groups = {}
    order = []
    bulk = []
    for corr in corrections:
        if _is_bulk_correction(corr):
            bulk.append(corr)
            continue
        key = tuple(sorted(int(i) for i in _match_rows(corr, tbl)))
        if key not in groups:
            order.append(key)
        groups.setdefault(key, []).append(corr)

    # Overlapping-but-unequal row sets cannot be pooled: one correction would
    # have to be split across groups.  Refuse rather than guess -- this is the
    # 'nrcalong' variant leaking onto an 'nrca' row, which a granularity fix in
    # the matcher (not a pooling rule) has to resolve.
    seen = {}
    for key in order:
        for i in key:
            if i in seen and seen[i] != key:
                raise OffsetsTableUpdateError(
                    f"cannot pool corrections for "
                    f"{os.path.basename(offsets_path)}: row {i} is matched by "
                    f"two DIFFERENT row-sets {seen[i]} and {key} -- the "
                    f"correction modules overlap partially (e.g. an LW "
                    f"'nrcalong' correction matching an SW 'nrca' row).  Fix "
                    f"the module granularity of the corrections or the table; "
                    f"pooling cannot resolve a partial overlap.")
            seen[i] = key

    if stat not in _POOL_STATS:
        # `agg = np.median if stat == "median" else np.mean` silently degraded
        # a typo to whichever statistic the `else` named, and the statistic is
        # the whole point: members 1,1,1,100 give 1.0 under one and 25.75 under
        # the other.  A typo must not choose between them.
        raise ValueError(f"pool stat must be one of {sorted(_POOL_STATS)}, "
                         f"got {stat!r}")
    agg = _POOL_STATS[stat]

    out = list(bulk)
    for key in order:
        members = groups[key]
        if len(members) == 1:
            out.append(members[0])
            continue
        mods = sorted(str(c.get("module")) for c in members)
        _assert_poolable(members, mods, key, tbl, offsets_path)
        dra = float(agg([float(c["dra_onsky_mas"]) for c in members]))
        ddec = float(agg([float(c["ddec_onsky_mas"]) for c in members]))
        # Dispersion, so a bimodal group is visible rather than pooling to a
        # meaningless middle with no trace.  Carried in `source` AND returned on
        # the dict for the checkpoint record (`source` is bounded at
        # PROV_TEXT_MAX_CHARS on write, and the column is sized to fit whatever
        # is written).
        #
        # The LARGEST SEPARATION BETWEEN ANY TWO MEMBERS, as vectors.  It was
        # the peak-to-peak of their MAGNITUDES, which cannot see direction:
        # members (+30,0) (+30,0) (+30,0) (-30,0) all have magnitude 30, so a
        # 60 mas disagreement reported `ptp 0.00mas` and the provenance
        # positively asserted perfect agreement.
        #
        # Measured on the live checkpoint records, TEN real groups across TWO
        # fields exceed the 50 mas refusal limit by vector separation, and the
        # magnitude form caught none of them:
        #
        #   gc2211 F200W o049   2 groups   76-77 mas   read as 8.5 / 13.8
        #   cloudef F360M       8 groups   52-58 mas   read as 0.7 - 4.8
        #
        # both in `correcting: True` records.  The cloudef case is the more
        # striking: each group pairs an `nrcb` correction at dra ~ +27 with an
        # `nrcblong` one at dra ~ -26.5 -- equal size, opposite sign, so their
        # magnitudes are nearly identical and the old metric read ~0.  The
        # "synthetic worst case" this fix was written against is not synthetic;
        # it is live in cloudef, eight times over.
        #
        # BLAST RADIUS, measured through the guard that runs FIRST.  Of the 285
        # pooled groups in the live checkpoint records, `_assert_poolable`
        # ALREADY refuses 11 -- 8 cloudef F360M and 3 F480M, all on the bare-vs-
        # `long` spelling of one module (issue #298) -- and one more is refused
        # under either metric.  What this change NEWLY refuses is TWO groups,
        # both gc2211 F200W exposure 4 vgroup 04201:
        #
        #     nrca1,nrca2,nrca3        59.0 mas apart   (old metric read 14.9)
        #     nrca1,nrca2,nrca3,nrca4  76.2 mas apart   (old metric read  8.5)
        #
        # One field, one filter, one exposure.  An earlier version of this
        # comment said cloudef F360M stops here too.  It does not: it stops one
        # guard earlier, already, on main.  Counting groups whose vector spread
        # exceeds the limit WITHOUT applying `_assert_poolable` first overstates
        # this change's effect by 5x.
        spread = _max_pairwise_separation(members)
        _assert_pool_spread(spread, members, mods, offsets_path)
        pooled = dict(members[0])
        pooled["dra_onsky_mas"] = dra
        pooled["ddec_onsky_mas"] = ddec
        pooled["dec_deg"] = float(np.mean([float(c["dec_deg"]) for c in members]))
        pooled["module"] = _pooled_module_label(mods, tbl, key)
        pooled["pooled_from"] = mods
        pooled["pooled_n"] = len(members)
        pooled["pooled_max_pair_sep_mas"] = spread
        # Written under the old key too, for one release, so a reader of a
        # mixed set of checkpoint records is not silently comparing two
        # different quantities: before this change `spread_mas` held a
        # peak-to-peak of magnitudes, and it now holds a maximum pairwise
        # vector separation.  The new key is the one to read.
        pooled["pooled_spread_mas"] = spread
        pooled["pooled_stat"] = stat
        pooled["source"] = (f"{members[0].get('source', 'astrometry_checkpoint')}"
                            f" [{stat} of {len(members)}, max_pair_sep {spread:.2f}mas: "
                            f"{','.join(mods)}]")
        out.append(pooled)
    return out


# dra and ddec are aggregated INDEPENDENTLY.  For the mean that is exact -- the
# mean of a set of vectors is the vector of component means -- so unlike the
# component-wise median it is not an approximation to anything.  Either way the
# result cannot exceed the component-wise maximum, so pooling can never sum.
_POOL_STATS = {"median": np.median, "mean": np.mean}

# Refuse a group whose members disagree by more than this -- measured as the
# largest separation between any two of them AS VECTORS.  Beyond it they are not
# one shift seen four times, and their middle means nothing.  Generous by
# default: real per-detector SIAF/DVA spread is a few mas, and the sgrb2 groups
# measured on 2026-08-01 ran 1.7-3.4 mas.
MAX_POOL_SPREAD_MAS = 50.0


def _max_pairwise_separation(members):
    """The largest separation between any two corrections in a group, in mas.

    A dispersion measure for a set of 2-D shifts has to be computed on the
    VECTORS.  Reducing each to its magnitude first discards direction, and
    direction is exactly what distinguishes "four detectors measuring one
    shift" from "one detector disagreeing with three".
    """
    vec = np.array([[float(c["dra_onsky_mas"]), float(c["ddec_onsky_mas"])]
                    for c in members], dtype=float)
    if len(vec) < 2:
        return 0.0
    diff = vec[:, None, :] - vec[None, :, :]
    return float(np.hypot(diff[..., 0], diff[..., 1]).max())


def _assert_poolable(members, mods, row_key, tbl, offsets_path):
    """Refuse a group pooling cannot legitimately collapse.  See the pooler."""
    families = {_module_family(m) for m in mods if m and m != "None"}
    if len(families) > 1:
        raise OffsetsTableUpdateError(
            f"cannot pool corrections for {os.path.basename(offsets_path)}: "
            f"{len(members)} corrections spanning module families "
            f"{sorted(families)} land on the same row(s) {row_key} "
            f"(modules {mods}).  Pooling collapses the DETECTORS of one module, "
            f"whose fixed SIAF positions within it make their spread a "
            f"distortion-class systematic -- that argument does not extend to "
            f"medianing module A against module B, and the A/B seam is tracked "
            f"separately.  A table with no Module column always lands here, "
            f"which is correct: rebuild it per-module "
            f"(build_virac2_offsets --per-module) so corrections map 1:1.")
    bare = {m for m in mods if m and _module_family(m) == m}
    if bare and len(set(mods)) > 1:
        # A BARE module token beside a more specific one is the same physical
        # hardware twice, not several detectors of one module (issue #298).
        # Pooling would MEDIAN a frame against itself: sgrb2's F360M table has
        # no Module column, so `nrcb` and `nrcblong` -- same family, distinct
        # tokens -- passed the family check above and were silently blended
        # (10 and -4 mas pooled to 3.0).  That is worse than the aliasing this
        # refuses at write time, because nothing downstream can see it happened.
        raise OffsetsTableUpdateError(
            f"cannot pool corrections for {os.path.basename(offsets_path)}: "
            f"module(s) {sorted(bare)} appear beside more specific spellings "
            f"of the same hardware {sorted(set(mods) - bare)} on row(s) "
            f"{row_key}.  A bare module token is not a detector -- pooling "
            f"these medians one physical frame against itself.  The upstream "
            f"cause is a stale bare-module per-frame catalog ingested next to "
            f"its numbered/`long` counterpart (issue #298).")
    if len(set(mods)) != len(mods):
        dupes = sorted({m for m in mods if mods.count(m) > 1})
        raise OffsetsTableUpdateError(
            f"cannot pool corrections for {os.path.basename(offsets_path)}: "
            f"module(s) {dupes} contribute MORE THAN ONE correction to the same "
            f"row(s) {row_key}.  Two corrections for one module are not its "
            f"detectors -- they are two physically distinct things the table "
            f"cannot tell apart (typically two visit groups against a "
            f"Vgroup-less table).  Pooling must not absorb what the vgroup "
            f"guard exists to stop; extend the table to carry Vgroup.")


def _assert_pool_spread(spread, members, mods, offsets_path):
    limit = _positive_env_float("ASTROM_MAX_POOL_SPREAD_MAS", MAX_POOL_SPREAD_MAS)
    if spread <= limit:
        return
    raise OffsetsTableUpdateError(
        f"cannot pool corrections for {os.path.basename(offsets_path)}: "
        f"{len(members)} corrections for modules {mods} disagree -- they are "
        f"{spread:.1f} mas apart at their furthest (limit {limit} mas, "
        f"ASTROM_MAX_POOL_SPREAD_MAS).  That is not one shift measured several "
        f"times, so their middle is not a measurement of anything -- one "
        f"detector's tie has probably failed.  Inspect the checkpoint record.")


def _pooled_module_label(mods, tbl, row_key):
    """The module token the pooled correction should carry.

    Prefer the table's own value for the row(s) it lands on -- that is by
    construction the granularity the table expresses.  Fall back to the shared
    family of the pooled detector names, which ``_assert_poolable`` has already
    established is unique (so this can no longer mislabel a cross-family pool
    with one arbitrary member's name).
    """
    if "Module" in tbl.colnames and row_key:
        vals = sorted({str(tbl["Module"][i]) for i in row_key})
        if len(vals) == 1:
            return vals[0]
    families = sorted({_module_family(m) for m in mods if m and m != "None"})
    return families[0] if families else None


def _module_family(module):
    """``nrca1``/``nrca``/``nrcalong`` -> ``nrca``; the channel-free family."""
    m = str(module).strip("1234")
    return m[:-4] if m.endswith("long") else m


def _apply_module_rows(corr_module, present):
    """Which of a filter's ``Module`` row values a correction may be added to.

    WRITE-direction module matching, deliberately NOT ``_module_variants``.
    That helper implements READ semantics -- "which row do I look up for this
    frame" -- where matching a family row in addition to your own is correct
    and harmless.  In the write direction the same permissiveness fans ONE
    correction across several rows and, worse, across CHANNELS: it maps
    ``nrcalong -> {'nrcalong', 'nrca'}``, so an LW correction is also added to
    the SW ``nrca`` row.

    Resolve against the values the table actually carries FOR THIS FILTER
    instead of against a hardcoded LW filter list: a filter's rows are all one
    channel (SW filters carry ``nrca``/``nrcb``, LW filters ``nrcalong``/
    ``nrcblong``), so the table itself says which token this correction's
    family means here.  An exact row value always wins, so a table rebuilt at
    detector granularity keeps 1:1 matching with no change here.

    The single-channel-per-filter assumption is ENFORCED here rather than
    merely documented: no table on disk currently mixes them, but
    ``_module_family('nrcalong') == 'nrca'``, so if one ever did, a bare
    ``'nrca'`` correction would fan onto the ``nrcalong`` row -- the mirror
    image of the LW->SW leak this function exists to close.
    """
    long_rows = {p for p in present if str(p).endswith("long")}
    if long_rows and long_rows != set(present):
        raise OffsetsTableUpdateError(
            f"offsets rows for one filter mix LW and SW module tokens "
            f"({sorted(present)}).  Write-direction matching resolves a "
            f"correction's family against the row values present for its "
            f"filter, which is only unambiguous while a filter's rows are all "
            f"one channel; here a bare 'nrca' correction could not be told "
            f"from an 'nrcalong' one.  Split the filter's rows by channel.")
    m = str(corr_module)
    if m in present:
        return {m}
    fam = _module_family(m)
    return {p for p in present if _module_family(p) == fam}


#: ``jw`` + proposal(5) + observation(3) + visit(3).
_VISIT_ID_RE = re.compile(r'jw(\d{5})(\d{3})(\d{3})\s*$', re.IGNORECASE)


class AmbiguousVisitMatchError(ValueError):
    """A correction's visit cannot be told from another observation's."""


def visit_obs_key(value):
    """``(observation, visit)`` from a JWST visit id; ``(None, visit)`` if bare.

    Every narrowing site used to key on ``int(str(visit)[-3:])`` -- the visit
    number alone.  That is unique for a field whose observations each contain
    one visit, which is every field here except gc2211: its FIVE observations
    are all visit 001, so the last three digits are ``001`` for all of them.

        jw02211023001  jw02211028001  jw02211046001  jw02211049001  jw02211050001
                 ^^^ observation                              ^^^ visit == 001

    A correction measured on one of those observations therefore matched the
    rows of all five and was added to every one -- which is how gc2211's table
    came to carry a single ``prov_*`` pair across five pointings 0.3-17.6
    arcmin apart, in five measurably different astrometric states (#284).
    Keying on (observation, visit) separates them and is a no-op for every
    single-observation field.
    """
    s = str(value).strip()
    m = _VISIT_ID_RE.match(s)
    if m:
        return m.group(2), int(m.group(3))
    return None, int(s[-3:])


#: ``jw`` + proposal(5) + observation(3) + visit(3), anywhere in a path.
_VISIT_ID_IN_NAME_RE = re.compile(r'jw(\d{5})(\d{3})(\d{3})_', re.IGNORECASE)


def resolve_full_visit_id(tables, bare_visit):
    """Upgrade a bare visit number to ``jwPPPPPOOOVVV`` from the frames' names.

    A per-frame catalog's ``VISIT`` metadatum is the visit NUMBER (``1``); the
    observation lives only in the source frame's name, which the catalog carries
    as ``FILENAME``::

        VISIT    = 1
        FILENAME = '.../jw02211050001_02201_00001_nrcb1_destreak_o050_crf.fits'
                          ^^^^^ proposal
                               ^^^ observation
                                  ^^^ visit

    A correction built from the bare number cannot say WHICH observation it was
    measured on, so `_match_rows` refuses it against a multi-observation table
    (`AmbiguousVisitMatchError`) -- which is every gc2211 finalize: all five of
    its observations are visit 001, so ``'1'`` names all of them at once and the
    correction would broadcast (#284).  Recovering the observation from the
    frame name is what makes the correction addressable.

    ``FILENAME`` is read first-table-wins: a group where the FIRST table lacks
    provenance keeps the bare visit even if the rest agree.  That is the
    conservative direction and is deliberately NOT the same rule as the
    mixed-group check below, which is all-or-nothing.

    Only upgrades when EVERY table in the group agrees on one (proposal,
    observation, visit); a group whose frames disagree is contaminated with
    another observation's exposures (the class #352 fixed), and silently
    picking one of them would attach the correction to the wrong pointing.
    Such a group keeps the bare visit, so `_match_rows` still refuses it -- an
    error that names the real problem rather than a plausible wrong answer.
    """
    ids = set()
    for tbl in tables:
        fn = None
        for key in ("FILENAME", "filename"):
            if key in getattr(tbl, "meta", {}):
                fn = str(tbl.meta[key])
                break
        if not fn:
            return bare_visit
        m = _VISIT_ID_IN_NAME_RE.search(os.path.basename(fn))
        if not m:
            return bare_visit
        ids.add(m.group(0).rstrip('_').lower())
    if len(ids) != 1:
        return bare_visit
    full = ids.pop()
    # The name must agree with the metadatum it is replacing; a mismatch means
    # one of the two is describing a different frame, and neither can be
    # trusted to address a table row.
    if int(full[-3:]) != int(str(bare_visit)[-3:]):
        return bare_visit
    return full


def _table_visit_obs(tbl):
    """Per-row ``(observation, visit)`` keys for an offsets table."""
    obs, vis = [], []
    for v in tbl["Visit"]:
        o, n = visit_obs_key(v)
        obs.append(o)
        vis.append(n)
    return np.array(obs, dtype=object), np.array(vis)


def _match_rows(corr, tbl):
    """Row indices of ``tbl`` a single correction would be ADDED to.

    Factored out of ``update_offsets_table`` so the granularity guard and the
    pooling helper narrow EXACTLY the way the apply loop does -- a guard that
    re-implements the narrowing is a guard that drifts away from what it guards.
    Unlike the apply loop this never raises; callers decide what an empty or
    over-full match means.

    Raises ``AmbiguousVisitMatchError`` -- the ONE thing it does raise -- when
    the correction names a bare visit number and the table spans more than one
    observation, because there is then no way to tell which observation's rows
    it belongs to and matching them all is the #284 broadcast.
    """
    corr_obs, visit = visit_obs_key(corr["visit"])
    row_obs, row_visit = _table_visit_obs(tbl)
    known = set(o for o in row_obs if o is not None)
    if corr_obs is None and len(known) > 1:
        raise AmbiguousVisitMatchError(
            f"correction names visit {corr['visit']!r} with no observation, but "
            f"the table spans observations {sorted(known)}. Matching on the "
            f"visit number alone would add this correction to every one of "
            f"them -- the gc2211 #284 broadcast.\n"
            f"Give the correction its full jwPPPPPOOOVVV visit id (e.g. "
            f"'jw02211{sorted(known)[0]}001'). scripts/reduction/"
            f"step0_bulk_offset.py builds `str(--visit).zfill(3)`, which is a "
            f"bare visit; pass the full id to --visit instead -- zfill leaves "
            f"an already-full id unchanged, so nothing else needs to know.")
    match = (row_visit == visit) & (tbl["Filter"] == corr["filtername"])
    if corr_obs is not None:
        # Rows whose Visit is a bare number carry no observation to compare, so
        # they stay eligible; a table that mixes the two forms is matched as
        # loosely as its least-specific rows allow, not silently narrowed to none.
        match &= np.array([o is None or o == corr_obs for o in row_obs])
    if corr.get("exposure") is not None and "Exposure" in tbl.colnames:
        match &= tbl["Exposure"] == int(corr["exposure"])
    if corr.get("module") is not None and "Module" in tbl.colnames:
        present = {str(m) for m in tbl["Module"][match]}
        allowed = _apply_module_rows(corr["module"], present)
        match &= np.array([str(m) in allowed for m in tbl["Module"]])
    wanted_vgroup = vgroup_key(corr.get("vgroup"))
    if "Vgroup" in tbl.colnames and wanted_vgroup:
        match &= np.array([vgroup_row_matches(g, wanted_vgroup)
                           for g in tbl["Vgroup"]])
    return np.where(match)[0]


def _assert_vgroup_granularity(corrections, tbl, offsets_path):
    """Refuse per-vgroup corrections a Vgroup-less table cannot express.

    A visit can dither across several visit groups, and the exposure number
    restarts in each, so ``(visit, exposure)`` is ambiguous.  The consensus key
    is vgroup-aware (see ``visit_consensus.exposure_key``) and therefore emits a
    SEPARATE correction per vgroup -- but the offsets tables carry no ``Vgroup``
    column and ``update_offsets_table`` matches on
    ``(visit, filter, exposure[, module])``, so both corrections would land on
    the same row and be summed.

    That is the same accumulation hazard as the Module-less case, and making the
    key vgroup-aware makes it MORE reachable, not less: previously the two
    vgroups were (wrongly) blended into one consensus entry and produced one
    correction.  cloudc has 2 visit groups, gc2211 has 6.

    Refuse, mirroring the existing per-exposure-on-a-per-visit-table refusal.
    The durable fix is to extend the builder and tables to carry vgroup.
    """
    if "Vgroup" in tbl.colnames:
        return
    per_key = {}
    for corr in corrections:
        vg = vgroup_key(corr.get("vgroup"))
        if not vg:
            continue
        key = (str(corr.get("visit")), str(corr.get("filtername")),
               corr.get("exposure"), str(corr.get("module")))
        per_key.setdefault(key, set()).add(str(vg))
    clashes = {k: sorted(v) for k, v in per_key.items() if len(v) > 1}
    if clashes:
        raise OffsetsTableUpdateError(
            f"{os.path.basename(offsets_path)} has no Vgroup column, but "
            f"{len(clashes)} (visit, filter, exposure, module) key(s) carry "
            f"corrections from MORE THAN ONE visit group -- they would all "
            f"match the same row and be summed.  The exposure number restarts "
            f"per vgroup, so the table cannot tell these exposures apart; "
            f"extend the builder and table to carry Vgroup, or pool the "
            f"vgroups into a single correction first.  "
            f"Offending keys: {sorted(clashes.items())[:4]}")


def vgroup_key(value):
    """Canonical dict-key form of a visit-group id; ``""`` for "no vgroup".

    A CSV round-trip mangles this column twice over: a digit column is inferred
    as int64 (so "06201" returns as 6201), and the BULK rows' empty cell returns
    as a MASKED value whose ``str()`` is ``'--'``.  Keying on the raw value
    therefore fails to match an existing bulk row on the second upsert and
    inserts a duplicate sentinel instead of accumulating onto it.
    """
    if value is None or isinstance(value, np.ma.core.MaskedConstant):
        return ""
    s = str(value).strip()
    if s in ("", "--", "nan", "None", "N/A"):
        return ""
    return str(int(s)) if s.isdigit() else s


def same_vgroup(a, b):
    """Compare two visit-group ids tolerantly.

    Vgroups are zero-padded digit strings ("06201"), but a CSV round-trip makes
    astropy infer an int64 column and the leading zero is lost -- so a table read
    back from disk holds 6201 while the correction still says "06201".  Compare
    numerically when both sides are digits, textually otherwise.
    """
    sa, sb = str(a).strip(), str(b).strip()
    if sa.isdigit() and sb.isdigit():
        return int(sa) == int(sb)
    return sa == sb


#: A JWST visit token is ``jw`` + proposal(5) + observation(3) + visit(3).
#: ``fix_alignment`` / ``_apply_consensus_offsets_table`` derive a frame's key as
#: ``os.path.basename(fn).split('_')[0]``, which always has this shape, so a table
#: row whose ``Visit`` does not can never be matched by anything.
VISIT_TOKEN_RE = re.compile(r"^jw\d{11}$")


def assert_visit_token(token, context):
    """Refuse a ``Visit`` value no frame filename can ever equal.

    The reachable failure is a JOINT multi-observation run: cataloging is invoked
    with ``--field 002-998`` (sgrb2 MIRI obs 002 + the obs 998 "redo" combined),
    and ``seed_offsets_table_from_consensus`` interpolates that straight into
    ``jw{proposal:05d}{field}{visit:03d}`` -> ``jw05365002-998001``.  Every frame of
    that run keys as ``jw05365002001`` or ``jw05365998001``, so NOTHING matches:
    ``lookup_consensus_offset`` returns ``(0.0, 0.0)`` for every exposure and the
    re-tie loop re-measures the identical residual forever while reporting that it
    wrote corrections.  A silent zero is exactly the failure mode this checkpoint
    exists to eliminate, so the malformed token is refused at BOTH ends: when it
    would be written, and if an already-written table is read back.
    """
    tok = str(token)
    if VISIT_TOKEN_RE.match(tok):
        return tok
    raise OffsetsTableUpdateError(
        f"{context}: visit token {tok!r} is not a JWST visit id "
        f"(jw<5-digit proposal><3-digit obs><3-digit visit>), so no frame "
        f"filename can ever match it and every lookup would silently return "
        f"(0, 0).  A JOINT multi-observation run (field like '002-998') produces "
        f"exactly this; a consensus table is per-observation, so seed/apply one "
        f"observation at a time (--field 002, then --field 998) or give the "
        f"corrections their real per-frame observation.")


def _finite_float(value, default=0.0):
    """``float(value)`` for a table cell that may be missing or masked."""
    if value is None or isinstance(value, np.ma.core.MaskedConstant):
        return default
    return float(value)


def vgroup_row_matches(row_value, wanted):
    """Does an offsets-table row whose ``Vgroup`` cell is ``row_value`` apply to
    visit group ``wanted``?

    An EMPTY cell means "visit group UNKNOWN", not "visit group nothing": it is
    what a row written before this column existed (or a row preserved from
    another filter by the builder's field-safe merge, which fills missing columns
    with '') reads back as.  Such a row must keep applying exactly as it did
    before the column was added -- narrowing it away would SILENTLY drop a
    correction a previous iteration had already accumulated onto it, which is the
    same class of failure as the curation collapse the checkpoints exist to
    prevent.  So an empty cell is a WILDCARD.

    The ambiguity that creates (an unknown-vgroup row AND a real-vgroup row for
    the same exposure both match) is caught loudly downstream: both
    ``lookup_consensus_offset`` and ``fix_alignment`` raise on a >1 match.
    """
    if vgroup_key(row_value) == "":
        return True
    return same_vgroup(row_value, wanted)


def _module_variants(module):
    """Match semantics of shift_individual_catalog: a detector-level module
    matches its own row or the module-family row."""
    m = str(module)
    if m.endswith("a") or m.endswith("b"):
        m = m + "long"
    return {m, m.strip("1234"), m.replace("long", "")}


#: The two column conventions an offsets table can carry, most-authoritative
#: first.  ``dra``/``ddec`` is generate_offsets_table's; ``dra (arcsec)``/
#: ``ddec (arcsec)`` is what the VIRAC2locked tables carry and what
#: ``unified_alignment`` actually reads.  ``build_virac2_offsets`` writes both,
#: the second as a COPY of the first, so a builder-shaped table starts with them
#: equal and they are two names for one quantity thereafter.
_DRA_COLUMN_PAIRS = (("dra (arcsec)", "ddec (arcsec)"), ("dra", "ddec"))

#: A disagreement this large between the two pairs is a real divergence rather
#: than float round-trip through CSV.  0.1 mas; the tightest gate in the tree is
#: 2 mas.
COLUMN_PAIR_TOL_ARCSEC = 1e-4


def _column_pairs(tbl):
    """Every ``(dra, ddec)`` column pair this table actually carries."""
    return [(d, c) for d, c in _DRA_COLUMN_PAIRS
            if d in tbl.colnames and c in tbl.colnames]


#: Baseline width for an offsets table's free-text provenance columns.  A column
#: is widened to whichever is larger, this or the longest value being written, so
#: this is a floor and not a cap -- see ``_widen_prov_text_columns``.
PROV_TEXT_MIN_CHARS = 64

#: Bound on a single provenance value, so that a pathological input cannot make
#: an offsets table's columns arbitrarily wide.  Reaching it is ANNOUNCED (see
#: ``_prov_text``) rather than applied silently, because a silent cut here is
#: the whole of issue #348.  Set well above anything the pipeline produces.
#:
#: This comment has now named FOUR different "longest string the pipeline can
#: write" -- 102, 138, 114, then 70/71 -- and every one of them was wrong.  So it
#: no longer states a figure.  What the longest string is MADE OF, which is
#: checkable and does not go stale:
#:
#:     <stage> <base> [mean of <k>, max_pair_sep <spread>mas: <detectors>]
#:
#:   stage      one of ``CORRECTION_STAGES`` -- currently m1, m2, m12, so up to
#:              three characters.  (Assuming "m2" is what produced the 70/71.)
#:   base       ``visit-consensus`` or ``consensus->reference``: those two
#:              f-strings are the only sources any code at this head writes.
#:   k          at most FOUR.  `_assert_poolable` refuses a group spanning
#:              module families, so nrca* and nrcb* never pool together, and
#:              `_match_rows` narrows on Filter so an SW+LW group cannot form.
#:   spread     ``{spread:.2f}`` bounded by ``MAX_POOL_SPREAD_MAS`` (50 mas) --
#:              but that limit is an operator knob, `ASTROM_MAX_POOL_SPREAD_MAS`,
#:              so the field's width is NOT fixed by anything in this file.  This
#:              alone means no exact maximum can be quoted here.
#:
#: `test_the_longest_form_the_pipeline_produces_survives` builds the longest form
#: from those parts rather than from a literal, so it follows the code.
#:
#: The retracted figures, kept because each was retracted for a different reason
#: and the pattern is the point:
#:
#:   102  claimed "mean of 4" while listing two detectors.
#:   138  listed eight detectors across both modules -- refused by
#:        `_assert_poolable`.
#:   114  put a pooled value on top of w51's 62-character
#:        `m2 consensus->reference (cross-band tied-F210M, contrast>2900)`.
#:        That base is real, and sits in three rows of w51's live table, but no
#:        code at this head writes the parenthetical, and it belongs to the
#:        per-visit BULK tie, which `pool_corrections_to_table_granularity`
#:        passes through WITHOUT pooling -- so it can never take a pooled suffix.
#:   70/71  measured with the stage token fixed at "m2", missing m12.
#:
#: 256 is a bound, not a fitted maximum, and that is the point of it.
PROV_TEXT_MAX_CHARS = 256

#: The free-text provenance columns, in the order they are created.
PROV_TEXT_COLUMNS = ("prov_stage", "prov_date", "prov_source")


def _prov_text(value):
    """One provenance value, bounded at ``PROV_TEXT_MAX_CHARS`` and never quietly.

    The column is sized to fit whatever this returns, so in normal operation
    nothing is lost.  The bound exists only so a caller passing something absurd
    cannot widen every row of a shared table; when it bites it says so, because
    a provenance string cut without a word is exactly the defect this module is
    fixing.
    """
    text = str(value)
    if len(text) > PROV_TEXT_MAX_CHARS:
        print(f"[offsets] WARNING: provenance value truncated at "
              f"{PROV_TEXT_MAX_CHARS} characters (was {len(text)}): "
              f"{text[:80]}...", flush=True)
        return text[:PROV_TEXT_MAX_CHARS]
    return text


def _string_column_chars(col):
    """Characters a numpy string column can hold, or None if it is not one.

    An astropy column round-tripped from CSV is typed ``<U<n>`` where *n* is the
    longest string that file happened to contain, so the capacity is a property
    of the data already written rather than of the schema.

    None means "not a fixed-width string column", which covers two cases that
    both need widening rather than skipping: an object-dtype column (holds
    Python strings, cannot truncate, but is worth normalising) and a NUMERIC
    column -- a provenance column that is empty in every row of a CSV reads back
    as ``int64``, and assigning text into that raises rather than truncating.
    """
    dtype = getattr(col, "dtype", None)
    if dtype is None or dtype.kind not in ("U", "S"):
        return None
    return dtype.itemsize // 4 if dtype.kind == "U" else dtype.itemsize


def _widen_prov_text_columns(tbl, chars=PROV_TEXT_MIN_CHARS):
    """Widen the offsets table's free-text provenance columns in place.

    Assigning a string longer than a numpy string column's width truncates it:
    numpy keeps the leading characters and drops the rest.  astropy does emit a
    ``StringTruncateWarning``, but it is one line in a log that carries
    thousands, and nothing downstream can tell a truncated value from a short
    one.  ``prov_source`` is the column this bites -- the source string the m2
    checkpoint writes when it pools four detectors' corrections into one is 71
    characters --

        'm2 visit-consensus [mean of 4, max_pair_sep 3.42mas: nrcb1,nrcb2,nrcb3,nrcb4]'

    -- while six of the thirteen live offsets tables carry ``prov_source`` as
    ``<U23``, because no row written into them so far has been longer than that.
    What gets cut is the tail: the detector list, i.e. the part that says which
    measurements the number came from.  The column whose only job is to record
    what happened is then the one column that does not (issue #348).

    ``chars`` is a FLOOR, and callers pass the length of what they are about to
    write.  A fixed cap does not work here.  The 64 characters this originally
    used is under the four-detector pooled form the pooler is built for -- a
    string cloudc's live table already carries cut at 58 -- so it would have gone
    on cutting the detector list in exactly the case that matters.  And no larger
    fixed number works either: the spread field's width depends on
    ``ASTROM_MAX_POOL_SPREAD_MAS``, an operator setting, so there is no maximum
    this file can state.  See ``PROV_TEXT_MAX_CHARS``.

    Uses ``Column.astype`` rather than ``np.asarray``.  ``np.asarray`` on a
    ``MaskedColumn`` returns the underlying data and DISCARDS THE MASK, which
    would rewrite every empty provenance cell to whatever astropy's CSV reader
    left beneath it -- the literal string ``'0'``.  Six live tables carry these
    columns masked, 754 rows between them, none of which this function has any
    business touching.  ``astype`` preserves the mask, the column description
    and its metadata.

    Only ever grows a column, and is idempotent.

    An object-dtype column is the one case where "widen" could SHRINK: it holds
    Python strings of any length, so converting it to ``U<chars>`` would cut any
    value already longer than ``chars`` -- silently, which is the defect this
    function exists to prevent.  So the target width for an object column is
    raised to the longest value it already holds, still bounded by
    ``PROV_TEXT_MAX_CHARS`` and ANNOUNCED when that bites, so this branch cannot
    be the one path by which a pathological value widens a table without limit.
    ``None`` is skipped when measuring and would render as the literal ``'None'``
    on conversion, so it is reported rather than fabricated into a provenance
    value.  (A CSV round-trip never yields object dtype; this covers a table
    built in memory.)
    """
    for col in PROV_TEXT_COLUMNS:
        if col not in tbl.colnames:
            continue
        have = _string_column_chars(tbl[col])
        if have is not None and have >= chars:
            continue
        width = chars
        if getattr(tbl[col], "dtype", None) is not None and tbl[col].dtype.kind == "O":
            values = list(tbl[col])
            longest = max((len(str(v)) for v in values if v is not None),
                          default=0)
            if longest > PROV_TEXT_MAX_CHARS:
                print(f"WARNING: {col} holds a {longest}-character value; "
                      f"widening to the {PROV_TEXT_MAX_CHARS}-character bound "
                      f"(PROV_TEXT_MAX_CHARS), so it WILL be truncated.",
                      flush=True)
            if any(v is None for v in values):
                print(f"WARNING: {col} holds None in an unmasked object column; "
                      f"it will be written as the literal string 'None'.",
                      flush=True)
            width = max(width, min(longest, PROV_TEXT_MAX_CHARS))
        tbl[col] = tbl[col].astype(f"U{width}")


def _prov_text_width(corrections, stage, now):
    """How wide the provenance columns must be for this write, at minimum."""
    # Measures, never announces: `_prov_text` prints when it has to cut, and
    # this runs over the same values the apply loop is about to write, so
    # announcing here would print every over-bound value twice.
    lengths = [PROV_TEXT_MIN_CHARS, len(str(stage)), len(str(now))]
    for corr in corrections:
        lengths.append(len(str(corr.get("source", ""))))
    return min(max(lengths), PROV_TEXT_MAX_CHARS)


#: How closely ``(arcsec) - plain`` must match the accumulated ``prov_*`` for the
#: divergence to count as EXPLAINED.  What this absorbs is float round-trip
#: through CSV, nothing physical: measured across all ten live locked tables the
#: two agree to 0.000000 mas, so 0.5 mas is six orders of margin over the only
#: error source there is.
PROV_EXPLAINS_TOL_MAS = 0.5

#: Lower bound on cos(dec) over the fields this runs on -- all Galactic Centre or
#: nearer the equator, so |dec| < 30 deg.  Used to BOUND the RA-axis check: the
#: apply loop divides on-sky mas by cos(dec).  This is the FALLBACK bound: a row
#: that records ``prov_dec_deg`` gives the exact factor, and any row whose cell
#: is blank falls back here.  That is not only rows predating the column --
#: migration NaN-fills every row it does not touch, so a table that HAS the
#: column still reads blank on most of its rows.  Without a declination the
#: factor is confined to [COS_DEC_MIN, 1].
COS_DEC_MIN = np.cos(np.radians(30.0))

# ---------------------------------------------------------------------------
# Provenance column names, and the naming rule they follow
# ---------------------------------------------------------------------------
# Right ascension has TWO quantities that are both measured in angle and differ
# by cos(declination) -- about 14% at Galactic Centre declinations:
#
#   * an ON-SKY separation: how far the source actually moved on the sky;
#   * a COORDINATE offset: how much the right-ascension NUMBER changed.
#
# Declination has only one, which is why the confusion has only ever shown up
# on the RA axis.  The rule is that a name must say which of the two it holds.
# The offsets table's `dra`/`dra (arcsec)` columns are COORDINATE offsets (see
# generate_offsets_table.py); the provenance record of what was added is an
# ON-SKY separation, and now says so in its name.
#
# `prov_dra_added_mas` said neither, and that cost three mis-diagnoses of one
# issue (#319) before the difference was identified as the explanation.
PROV_ONSKY_RA_KEY = "prov_dra_onsky_mas"
PROV_ONSKY_DEC_KEY = "prov_ddec_onsky_mas"

#: The declination the cos(dec) conversion used, per row.  Without it the
#: coordinate offset a provenance entry implies is only bounded, not known, so
#: the right-ascension axis cannot be validated as strictly as declination --
#: which is what let a 14% right-ascension provenance corruption pass.
PROV_DEC_DEG_KEY = "prov_dec_deg"

#: What these columns were called before the convention was in the name.  Read
#: for compatibility and renamed on the next write; every live table predates
#: the rename.
_LEGACY_PROV_NAMES = {"prov_dra_added_mas": PROV_ONSKY_RA_KEY,
                      "prov_ddec_added_mas": PROV_ONSKY_DEC_KEY}


def _accumulated_prov(row, current_key, legacy_key):
    """The accumulated on-sky provenance on a row, under either spelling.

    ``row.get(current, row.get(legacy, 0.0))`` is NOT enough and was a real
    defect: once a table carries both column names -- which happens the moment
    one row dict is written with the new spelling and another still has the old
    -- ``astropy`` fills the missing side as a MASKED cell rather than leaving
    the key absent.  ``.get`` then returns the mask, the fallback never fires,
    and the accumulated history is silently replaced by zero.

    So this checks the VALUE, not merely the key.
    """
    names = getattr(row, "colnames", None)
    names = set(names) if names is not None else set(row)
    for key in (current_key, legacy_key):
        if key not in names:
            continue
        value = row[key]
        if value is None or value is np.ma.masked:
            continue
        try:
            value = float(value)
        except (TypeError, ValueError):
            continue
        if np.isfinite(value):
            return value
    return 0.0


def migrate_prov_column_names(tbl):
    """Bring the provenance columns onto the current spelling, in place.

    Returns ``{old name: what happened}`` for whatever it changed, empty when
    the table was already current.

    The values are unchanged -- they were always on-sky milliarcseconds, the
    name simply did not say so.

    A table carrying BOTH spellings is MERGED when the two are disjoint, which
    is the only way that state arises here: it comes from rebuilding a table
    out of a mixture of old- and new-spelled row dictionaries, so each row's
    value sits in exactly one column and the other is masked.  Leaving such a
    table alone -- which this function used to do, on the reasoning that
    merging two records is a curation decision -- stranded every legacy value
    where a reader resolving to the new name would miss it, which is the silent
    loss the rename exists to prevent.

    A row where BOTH columns hold a finite value AND they differ is a genuine
    disagreement, no rule picks correctly, and it raises.  Equal values in both
    are not a disagreement; that is one record written twice.
    """
    renamed = {}
    for legacy, current in _LEGACY_PROV_NAMES.items():
        if legacy not in tbl.colnames:
            continue
        if current not in tbl.colnames:
            tbl.rename_column(legacy, current)
            renamed[legacy] = current
            continue
        # BOTH spellings present.  This used to be left alone and reported,
        # on the reasoning that merging two columns each claiming to be the
        # record is a curation decision.  That was wrong in the case that
        # actually arises: the two are DISJOINT -- each row's value lives in
        # exactly one of them and the other is masked -- because the state is
        # produced by rebuilding a table from a mixture of old- and new-spelled
        # row dictionaries, never by two writers recording different totals.
        # Leaving it alone stranded the legacy values where every reader
        # resolving to the new name would miss them, which is the silent data
        # loss this whole rename exists to prevent.
        old_vals = np.ma.filled(np.ma.asarray(tbl[legacy], dtype=float), np.nan)
        new_vals = np.ma.filled(np.ma.asarray(tbl[current], dtype=float), np.nan)
        conflict = np.isfinite(old_vals) & np.isfinite(new_vals) & (
            old_vals != new_vals)
        if conflict.any():
            # A genuine disagreement IS a curation decision, and there is no
            # rule that picks correctly.  Refuse rather than choose.
            raise OffsetsTableUpdateError(
                f"{legacy} and {current} both hold a value on "
                f"{int(conflict.sum())} row(s) and they disagree (e.g. "
                f"{old_vals[conflict][0]:+.3f} vs {new_vals[conflict][0]:+.3f} "
                f"mas).  These are two columns each claiming to be the record "
                f"of what was added, and nothing here can say which is right.  "
                f"Resolve by hand before correcting this table again.")
        merged = np.where(np.isfinite(new_vals), new_vals, old_vals)
        tbl[current] = np.where(np.isfinite(merged), merged, 0.0)
        tbl.remove_column(legacy)
        renamed[legacy] = f"{current} (merged; the two were disjoint)"
    return renamed


def prov_onsky_columns(tbl):
    """``(ra_key, dec_key)`` for whichever spelling this table carries."""
    ra = (PROV_ONSKY_RA_KEY if PROV_ONSKY_RA_KEY in tbl.colnames
          else "prov_dra_added_mas")
    dec = (PROV_ONSKY_DEC_KEY if PROV_ONSKY_DEC_KEY in tbl.colnames
           else "prov_ddec_added_mas")
    return ra, dec


def _row_label(tbl, i):
    for col in ("Visit", "Filter"):
        if col not in tbl.colnames:
            return f"row {i}"
    return f"row {i} ({tbl['Visit'][i]} {tbl['Filter'][i]})"


def _heal_column_pairs(tbl, offsets_path, rows=None):
    """Re-sync a table's duplicate columns, or refuse if the gap is unexplained.

    Only the ``(arcsec)`` pair was ever written, so on every table on disk
    ``dra``/``ddec`` is the AS-BUILT value and ``dra (arcsec)``/``ddec (arcsec)``
    is as-built + everything applied.  That is not a guess: across all ten live
    ``*_VIRAC2locked.csv`` tables,

        max | ((arcsec) - plain)*1000 - prov_*_onsky_mas |  =  0.000000 mas

    so the gap is exactly the recorded provenance.  When that identity holds the
    plain pair carries no information the ``(arcsec)`` pair lacks, and the two can
    be re-synced by proof rather than by assumption -- loudly, and with the
    caller's usual ``.pre_<stage>`` backup taken before anything is written.

    Refusing instead would stop the m2 checkpoint on EVERY locked-channel field:
    all ten live tables diverge (brick x2, cloudc, cloudef, gc2211, quintuplet,
    sgra, sgrb2, sgrc, sickle), no caller catches OffsetsTableUpdateError, and it
    would take the campaign down rather than protect it.

    A gap the provenance does NOT explain is a different thing -- something
    edited one pair by hand, or applied a correction outside this function -- and
    that still refuses, because healing it would assert the ``(arcsec)`` pair is
    right when nothing on record says so.

    Both axes are checked before anything is written, because both are written.
    Dec is exact (prov and ddec are both on-sky).  RA is exact too when the row
    records ``prov_dec_deg``, which gives back the cos(dec) the apply loop
    divided by; where that cell is BLANK it is bounded by [COS_DEC_MIN, 1]
    instead.  Blank is not only rows predating the column: migration NaN-fills
    every row it does not touch, so a table that HAS the column still reads
    blank on most of its rows and this branch is live on migrated tables.

    ``rows``: restrict to these row indices (the ones a correction will touch).
    A field with one stale filter and ten clean ones must be able to recover
    filter by filter; a table-wide refusal blocks the eleven together and breaks
    the natural recovery path, since ``build_virac2_offsets`` merges field-safely
    and rebuilding one filter re-equalises only its own rows.
    """
    pairs = _column_pairs(tbl)
    if len(pairs) < 2:
        return 0
    (da, ca), (db, cb) = pairs[0], pairs[1]
    d_gap = np.asarray(tbl[da], dtype=float) - np.asarray(tbl[db], dtype=float)
    c_gap = np.asarray(tbl[ca], dtype=float) - np.asarray(tbl[cb], dtype=float)
    diverged = ((np.abs(d_gap) > COLUMN_PAIR_TOL_ARCSEC)
                | (np.abs(c_gap) > COLUMN_PAIR_TOL_ARCSEC))
    if rows is not None:
        scope = np.zeros(len(tbl), dtype=bool)
        scope[np.asarray(list(rows), dtype=int)] = True
        diverged &= scope
    bad = np.where(diverged)[0]
    if not len(bad):
        return 0

    _ra_key, _dec_key = prov_onsky_columns(tbl)
    prov_d = (np.asarray(tbl[_ra_key], dtype=float)
              if _ra_key in tbl.colnames else np.zeros(len(tbl)))
    prov_c = (np.asarray(tbl[_dec_key], dtype=float)
              if _dec_key in tbl.colnames else np.zeros(len(tbl)))
    # DEC is exact: prov is on-sky mas and ddec is an on-sky arcsec offset, no
    # cos(dec) between them.
    dec_bad = np.abs(c_gap * 1000.0 - prov_c) > PROV_EXPLAINS_TOL_MAS

    # RA needs a BOUND rather than an equality WHEN THE ROW DOES NOT RECORD ITS
    # DECLINATION.  The apply loop divides the on-sky mas by cos(dec) to get the
    # coordinate offset; a row carrying ``prov_dec_deg`` gives that factor back
    # exactly, and the branch below uses it.  Where the cell is BLANK -- which
    # includes every row migration NaN-filled, not only rows predating the
    # column -- the factor is confined to [cos(dec_max), 1], which
    # for these fields is a ~14% window.  That is far
    # tighter than needed to reject a hand-edited RA gap against a recorded zero,
    # and the heal WRITES this column, so it has to be checked: without it a row
    # whose Dec gap is explained and whose RA gap is not gets its dra silently
    # overwritten.
    slack = PROV_EXPLAINS_TOL_MAS / 1000.0
    # With the declination recorded, the coordinate offset a provenance entry
    # implies is EXACT and right ascension is checked as strictly as
    # declination.  Without it the factor is only bounded to
    # [COS_DEC_MIN, 1] -- a ~14% window, which is wide enough for a 14%
    # corruption of the right-ascension provenance to pass unnoticed.  That is
    # the gap prov_dec_deg exists to close, and every row whose cell is blank --
    # migration-filled rows included, not just rows predating the column --
    # keeps the loose check for as long as it is not re-corrected.
    if PROV_DEC_DEG_KEY in tbl.colnames:
        # filled(nan) FIRST: a masked or empty cell read straight through
        # `np.asarray(..., float)` becomes 0.0, which would be taken as a
        # declination of zero -- the celestial equator, cos = 1 -- and the row
        # checked EXACTLY against a factor that never applied.  That inverts
        # this check in both directions: it refuses a correct correction and
        # accepts the cos(dec) corruption it exists to catch.  An absent
        # declination must read as ABSENT.
        _dec = np.asarray(np.ma.filled(np.ma.masked_invalid(
            np.ma.filled(np.ma.asarray(tbl[PROV_DEC_DEG_KEY], dtype=float),
                         np.nan)), np.nan), dtype=float)
        _cosd = np.cos(np.radians(_dec))
        _known = np.isfinite(_dec) & (np.abs(_cosd) > 1e-6)
    else:
        _known = np.zeros(len(tbl), dtype=bool)
        _cosd = np.ones(len(tbl))
    exact = np.where(_known, prov_d / 1000.0 / np.where(_known, _cosd, 1.0),
                     np.nan)
    lo = np.where(_known, exact,
                  np.minimum(prov_d / 1000.0, prov_d / 1000.0 / COS_DEC_MIN))
    hi = np.where(_known, exact,
                  np.maximum(prov_d / 1000.0, prov_d / 1000.0 / COS_DEC_MIN))
    ra_bad = (d_gap < lo - slack) | (d_gap > hi + slack)

    rogue = np.where(diverged & (dec_bad | ra_bad))[0]
    if len(rogue):
        i = int(rogue[0])
        if dec_bad[i]:
            axis, gap_i, prov_i, col_a, col_b, expect = (
                "Dec", c_gap[i], prov_c[i], ca, cb,
                f"{_dec_key} {prov_c[i]:.2f} mas")
        else:
            axis, gap_i, prov_i, col_a, col_b, expect = (
                "RA", d_gap[i], prov_d[i], da, db,
                f"{_ra_key} {prov_d[i]:.2f} mas, i.e. a coordinate gap "
                f"in [{lo[i] * 1000:.2f}, {hi[i] * 1000:.2f}] mas after the "
                f"cos(dec) the apply loop divided by")
        raise OffsetsTableUpdateError(
            f"{os.path.basename(offsets_path)}: {len(rogue)} row(s) have "
            f"'{col_a}' disagreeing with '{col_b}' by more than the recorded "
            f"provenance explains on the {axis} axis -- {_row_label(tbl, i)}: "
            f"gap {gap_i * 1000:.2f} mas vs {expect}. Something changed one pair "
            f"outside update_offsets_table, so which one is right is not on "
            f"record. NOT writing.")

    worst = int(bad[np.argmax(np.abs(c_gap[bad]))])
    print(f"  {os.path.basename(offsets_path)}: re-syncing '{db}'/'{cb}' from "
          f"'{da}'/'{ca}' on {len(bad)} row(s) -- only the '(arcsec)' pair was "
          f"ever written, and the gap matches the recorded on-sky provenance exactly, so the "
          f"plain pair is the as-built value and carries nothing the other lacks. "
          f"Worst {_row_label(tbl, worst)}: {c_gap[worst] * 1000:.1f} mas.",
          flush=True)
    tbl[db][bad] = np.asarray(tbl[da], dtype=float)[bad]
    tbl[cb][bad] = np.asarray(tbl[ca], dtype=float)[bad]
    return int(len(bad))


def update_offsets_table(offsets_path, corrections, stage, out_path=None,
                         backup=True, pool=False):
    """Apply measured on-sky corrections to an offsets table, with provenance.

    ``corrections``: list of dicts with keys
      ``visit`` (int or 'jw...NNN'), ``exposure`` (int or None = whole visit),
      ``module`` (detector or family, or None = all), ``filtername``,
      ``dra_onsky_mas``/``ddec_onsky_mas`` (correction to ADD, on-sky),
      ``dec_deg`` (for the cos(dec) Δα conversion), ``source`` (free text).

    Table convention (generate_offsets_table.py):
      ``dra`` is the Δα COORDINATE in arcsec ->
      ``dra_new = dra + (dra_onsky_mas/1000)/cos(dec)``;
      ``ddec_new = ddec + ddec_onsky_mas/1000``.

    The corrected table is validated with ``assert_offsets_table_sane``
    (collapsed-visit guard) before it is written.  The original is kept as a
    ``.pre_<stage>_<timestamp>`` backup.  Every corrected row gets provenance
    columns (``prov_stage``, ``prov_date``, ``prov_dra_onsky_mas``,
    ``prov_ddec_onsky_mas``, ``prov_dec_deg``, ``prov_source``).  The
    ``_onsky_`` in those names is load-bearing: the table's own ``dra`` columns
    hold a COORDINATE offset, and the two differ by cos(dec) -- ~14% at these
    declinations.  ``prov_dec_deg`` records the declination the conversion
    used, so the coordinate offset a provenance entry implies is exact rather
    than bounded.  Tables written under the older ``prov_*_added_mas`` names
    are renamed on the next write, values untouched.

    Returns the corrected Table.  Raises ``OffsetsTableUpdateError`` when a
    correction matches no row or the corrected table fails validation.
    Read-modify-write, under a lock on ``offsets_path``: the table is shared by
    every filter of a proposal, so two filters' checkpoints correcting it at
    once would each read the original, and the second write would drop the
    first's correction.  The lock is taken in place rather than by a wrapper
    delegating to a private function -- moving that boundary lets another
    branch's new parameter and the block that reads it end up in different
    functions, with no merge conflict to say so.
    """
    with locked(offsets_path):
        from ..reduction.validate_offsets_table import (
            CollapsedOffsetsTableError, DivergedColumnPairError,
            assert_offsets_table_sane)

        # materialise first: the checks below iterate `corrections` before the apply
        # loop does, and a generator would be consumed by them -- leaving the update
        # a silent no-op that still writes a table and a backup.
        corrections = list(corrections)

        # magnitude ceiling FIRST: fail before touching the table at all, so a
        # spurious measurement cannot be half-applied or leave a backup behind.
        _assert_correction_magnitudes(corrections, offsets_path)

        tbl = Table.read(offsets_path)
        if "Visit" not in tbl.colnames:
            # every granularity guard below narrows on Visit; without it they die
            # on KeyError, which is the wrong class to escape a guarded writer.
            # Three real tables carry both column pairs and no Visit column
            # (brick's _average / _F405ref_average / _VVV_average).
            raise OffsetsTableUpdateError(
                f"{offsets_path} has no Visit column ({tbl.colnames}) -- a "
                f"correction cannot be matched to a row without one")
        # `pool=True` performs the collapse the guard below names.  Off by default,
        # so this function stays strict for every existing caller; the m2 checkpoint
        # pools explicitly before the actionability floor (it needs the pooled
        # magnitudes to decide whether to stop at all), and the recovery scripts
        # opt in with --pool.  Without this the guard's remedy named a function no
        # script called.
        if pool:
            corrections = pool_corrections_to_table_granularity(
                corrections, offsets_path, tbl=tbl)
        # all three granularity checks: a correction set must map 1:1 onto the
        # table's rows in EVERY dimension it is keyed by, or legal-sized corrections
        # sum.  The first two name the missing COLUMN (the actionable diagnosis);
        # the third is the general row-wise backstop that also catches a column
        # present at the WRONG granularity (family rows vs detector corrections).
        # Every one of these narrows through _match_rows, which is the only
        # place AmbiguousVisitMatchError comes from.  Caught HERE, at the first
        # site that can reach it, for the reason #331 gave when it wrapped the
        # validation errors three commits ago: callers and
        # run_field_retie_loop.sh are written around OffsetsTableUpdateError, so
        # anything else silently changes this function's error contract.
        #
        # The narrowing happens ONCE, here, for every correction -- BULK
        # INCLUDED -- and the result is reused below.  Both
        # `_assert_one_correction_per_row` and
        # `pool_corrections_to_table_granularity` `continue` on
        # `_is_bulk_correction`, so a bulk correction is never narrowed by the
        # guards; narrowing only inside them left bulk reaching `_match_rows`
        # for the first time ten lines lower, outside this try, and escaping as
        # a bare AmbiguousVisitMatchError.  Bulk is exactly what
        # `scripts/reduction/step0_bulk_offset.py` emits, with the bare
        # `zfill(3)` visit this error is about -- so the one shape the message
        # names was the one shape the wrap missed.
        try:
            _assert_module_granularity(corrections, tbl, offsets_path)
            _assert_vgroup_granularity(corrections, tbl, offsets_path)
            _assert_one_correction_per_row(corrections, tbl, offsets_path)
            _rows_for = [(corr, _match_rows(corr, tbl)) for corr in corrections]
        except AmbiguousVisitMatchError as ex:
            raise OffsetsTableUpdateError(
                f"cannot match a correction to a row; NOT writing:\n{ex}") from ex
        # both column conventions exist: 'dra'/'ddec' (generate_offsets_table) and
        # 'dra (arcsec)'/'ddec (arcsec)' (the VIRAC2locked tables fix_alignment
        # reads).  A builder-shaped table carries BOTH, and every pair present is
        # written -- see the apply loop.
        pairs = _column_pairs(tbl)
        if not pairs:
            raise OffsetsTableUpdateError(
                f"{offsets_path} has no dra/ddec columns ({tbl.colnames})")
        now = _utcnow_iso()
        for col, fill in (("prov_stage", ""), ("prov_date", ""), ("prov_source", "")):
            if col not in tbl.colnames:
                tbl[col] = np.full(len(tbl), fill,
                                   dtype=f"U{PROV_TEXT_MIN_CHARS}")
        # Sized to what THIS write puts in them, floored at the baseline.
        _widen_prov_text_columns(tbl, _prov_text_width(corrections, stage, now))
        _renamed = migrate_prov_column_names(tbl)
        if _renamed:
            print(f"  {os.path.basename(offsets_path)}: renaming provenance "
                  f"column(s) "
                  + ", ".join(f"{a} -> {b}" for a, b in sorted(_renamed.items()))
                  + " -- the values are unchanged (they were always on-sky "
                    "milliarcseconds); the name now says so, because right "
                    "ascension also has a COORDINATE offset differing by "
                    "cos(dec) (~14% here)", flush=True)
        for col in (PROV_ONSKY_RA_KEY, PROV_ONSKY_DEC_KEY):
            if col not in tbl.colnames:
                tbl[col] = np.zeros(len(tbl))
        # NaN, not 0.0: a declination of exactly zero is a real (if
        # impossible-here) value, so filling with it would claim every legacy
        # row was corrected on the celestial equator.  The validator reads
        # non-finite as "not recorded" and falls back to the loose bound.
        if PROV_DEC_DEG_KEY not in tbl.colnames:
            tbl[PROV_DEC_DEG_KEY] = np.full(len(tbl), np.nan)
        elif tbl[PROV_DEC_DEG_KEY].dtype.kind != "f":
            # An all-blank column round-trips from CSV as int64, and writing a
            # declination of -28.7 into it silently stores -28 -- 0.7 degrees
            # out, which is enough to make the exact check reject a correct row
            # later.  The dra/ddec pairs are coerced a few lines below for the
            # same reason; this column needs it too.
            tbl[PROV_DEC_DEG_KEY] = np.ma.filled(
                np.ma.asarray(tbl[PROV_DEC_DEG_KEY], dtype=float), np.nan)
        # An INT offset column truncates every fractional correction to zero and,
        # once one pair is float and the other is not, locks the table into a
        # permanent disagreement no write can clear.  Coerce before anything is
        # compared or applied.  (The truncation itself predates this: both pairs
        # truncated identically, so nothing noticed.)
        for _dc, _cc in pairs:
            for _col in (_dc, _cc):
                if tbl[_col].dtype.kind != "f":
                    tbl[_col] = np.asarray(tbl[_col], dtype=float)

        # Re-sync the duplicate columns on the rows these corrections will touch,
        # BEFORE applying anything -- adding the same increment to both pairs
        # preserves an existing gap rather than closing it.  Scoped to touched
        # rows so a field with one stale filter and ten clean ones recovers filter
        # by filter instead of being blocked as a whole.
        # Reuses the single narrowing pass above rather than repeating it, so
        # there is no second site that can raise and no way for the two to
        # disagree about which rows a correction touches.
        _touched = set()
        for _corr, _idx in _rows_for:
            _touched.update(int(i) for i in _idx)
        _heal_column_pairs(tbl, offsets_path, rows=_touched)

        for corr in corrections:
            if corr.get("exposure") is not None and "Exposure" not in tbl.colnames:
                # a per-VISIT (module-locked) table cannot express a single-exposure
                # correction -- applying it to the visit row would shift EVERY
                # exposure of the visit.  Refuse; the table must first be extended
                # to per-exposure rows (build_virac2_locked_perexp-style).
                raise OffsetsTableUpdateError(
                    f"correction for exposure {corr['exposure']} of visit "
                    f"{corr['visit']} cannot be applied to the per-visit table "
                    f"{offsets_path} (no Exposure column) -- extend the table to "
                    f"per-exposure rows first")
            # VGROUP narrowing (and everything else) lives in _match_rows, so the
            # guards above narrow EXACTLY the way this loop does.  ``vgroup_key`` --
            # NOT ``is not None`` -- because exposure_key stringifies a missing
            # VGROUP meta to the literal "None", which would otherwise narrow
            # against a token no row can ever carry ("matches NO row").
            idx = _match_rows(corr, tbl)
            match = np.zeros(len(tbl), dtype=bool)
            match[idx] = True
            wanted_vgroup = vgroup_key(corr.get("vgroup"))
            if (not wanted_vgroup and "Vgroup" in tbl.colnames
                    and corr.get("exposure") is not None and match.sum() > 1):
                # a per-EXPOSURE correction that does not know its vgroup, on a table
                # that does: the shift would be ADDED to every group's row.  That is
                # the accumulation _assert_vgroup_granularity refuses in the mirror
                # case (table cannot express it); refuse it here too.
                spans = {vgroup_key(g) for g in tbl["Vgroup"][match]}
                if len(spans - {""}) > 1:
                    raise OffsetsTableUpdateError(
                        f"correction {corr} carries NO visit group but matches rows "
                        f"from {sorted(spans)} in {offsets_path} -- applying it would "
                        f"add the same shift to every group's row.  The exposure "
                        f"number restarts per visit group, so the correction must "
                        f"name its group (visit_consensus.exposure_key carries it as "
                        f"key[4]).")
            if match.sum() == 0:
                raise OffsetsTableUpdateError(
                    f"correction {corr} matches NO row in {offsets_path} -- refusing "
                    f"a partial application (this is how silent curation errors start)")
            cosd = max(np.cos(np.radians(float(corr["dec_deg"]))), 1e-6)
            dra_add = (float(corr["dra_onsky_mas"]) / 1000.0) / cosd
            ddec_add = float(corr["ddec_onsky_mas"]) / 1000.0
            # Write EVERY column pair the table carries, not just the one the
            # reducer reads.  A builder-shaped table holds both conventions --
            # build_virac2_offsets ends with `t['dra (arcsec)'] = t['dra']`, a
            # COPY -- and correcting only `dra (arcsec)` leaves `dra` frozen at
            # the pre-correction value.  They then disagree silently and without
            # limit: cloudc and cloudef reached ~7.9 and ~7.3 ARCSEC of
            # divergence across their bulk repairs, on 95 and 96 of their rows.
            # fix_alignment reads the `(arcsec)` pair so the reductions were
            # right, but the plain pair is the validator's fallback and the first
            # thing a person reads, and two columns holding one quantity with
            # only one maintained is how curation errors start.
            for _dc, _cc in _column_pairs(tbl):
                tbl[_dc][idx] = np.asarray(tbl[_dc][idx], dtype=float) + dra_add
                tbl[_cc][idx] = np.asarray(tbl[_cc][idx], dtype=float) + ddec_add
            tbl["prov_stage"][idx] = _prov_text(stage)
            tbl["prov_date"][idx] = _prov_text(now)
            # `np.ma.filled(..., 0.0)`: on a table that reached here carrying
            # BOTH spellings, the new column is MASKED on rows whose value lives
            # under the legacy name, and a bare asarray turns that mask into
            # whatever numpy feels like rather than the accumulated total.  The
            # rename above should make that unreachable; this makes the failure
            # a zero rather than a silent corruption if it is not.
            tbl[PROV_ONSKY_RA_KEY][idx] = (
                np.ma.filled(np.ma.asarray(tbl[PROV_ONSKY_RA_KEY][idx],
                                           dtype=float), 0.0)
                + float(corr["dra_onsky_mas"]))
            tbl[PROV_ONSKY_DEC_KEY][idx] = (
                np.ma.filled(np.ma.asarray(tbl[PROV_ONSKY_DEC_KEY][idx],
                                           dtype=float), 0.0)
                + float(corr["ddec_onsky_mas"]))
            # The declination this correction's cos(dec) used.  Recorded per
            # row so the coordinate offset it implies can be re-derived exactly
            # rather than bounded -- the whole point of the column.  A row
            # corrected twice from different declinations keeps the LATEST,
            # while the accumulated total reflects both, so the two agree only
            # while the declination barely moves.  `dec_deg` is whatever the
            # caller passes: the visit checkpoints pass the MEDIAN declination
            # of the consensus star set, recomputed per re-tie iteration, and
            # the pooled path passes the mean of its members' values -- so it
            # moves with the sampled stars rather than with the pointing, and is
            # not bounded here.  The tolerance it needs is
            # prov[mas] x delta-dec[deg] <~ 46 (45.9 at dec = -28.7); see #387.
            tbl[PROV_DEC_DEG_KEY][idx] = float(corr["dec_deg"])
            tbl["prov_source"][idx] = _prov_text(
                corr.get("source", "astrometry_checkpoint"))

        # CUMULATIVE drift bound.  The per-correction ceiling cannot see creep that
        # accumulates across successive calls -- five legal 0.4" corrections over
        # five re-tie iterations is 2" of silent drift, and cloudef reached 105" this
        # way.  The prov_* columns already accumulate, so the check is nearly free.
        # Bounded at the BULK limit: a row may legitimately carry a whole-visit
        # guide-star fix of arcseconds, but never more than a swept peak could mean.
        drift_limit = _positive_env_float("ASTROM_MAX_BULK_CORRECTION_ARCSEC",
                                          MAX_BULK_CORRECTION_ARCSEC)
        drift = np.hypot(np.asarray(tbl[PROV_ONSKY_RA_KEY], dtype=float),
                         np.asarray(tbl[PROV_ONSKY_DEC_KEY], dtype=float)) / 1000.0
        over = np.where(drift > drift_limit)[0]
        if len(over):
            worst = [(str(tbl["Visit"][i]), str(tbl["Filter"][i]),
                      round(float(drift[i]), 3)) for i in over[:6]]
            raise OffsetsTableUpdateError(
                f"{len(over)} row(s) of {os.path.basename(offsets_path)} have "
                f"accumulated more than {drift_limit}\" of correction across all "
                f"writes (prov_dra/ddec_onsky_mas) -- runaway feedback, not a "
                f"measurement.  NOT writing.  (visit, filter, |accumulated|\"): "
                f"{worst}")

        # collapsed-visit / sanity validation BEFORE anything is written.  A table
        # WE just corrected must not carry the collapse signature -- raise, don't warn
        # (that signature is exactly the curation failure this checkpoint exists to
        # prevent from ever being applied again).
        try:
            assert_offsets_table_sane(tbl, context=os.path.basename(offsets_path),
                                      raise_on_issue=True)
        # DivergedColumnPairError is caught alongside the collapse for the same
        # reason the collapse is: every caller and the retie loop are written
        # around OffsetsTableUpdateError, so anything else leaves this function
        # as a bare ValueError and silently changes its error contract.  It can
        # only be reached via OFFSETS_TABLE_DIVERGENCE_RAISE=1 (raise_on_issue
        # deliberately does NOT escalate a divergence), but an opt-in switch
        # that changes the exception TYPE a caller sees is still a trap.
        except (CollapsedOffsetsTableError, DivergedColumnPairError) as ex:
            raise OffsetsTableUpdateError(
                f"corrected offsets table failed validation; NOT writing:\n{ex}") from ex

        out_path = out_path or offsets_path
        if backup and os.path.exists(out_path):
            stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            # A COPY.  Moving the table aside and then rebuilding it leaves a
            # window with no table at all, and a reader in that window resolves
            # its shift from the no-table branch -- which means (0, 0).
            keep_a_copy(out_path, f"{out_path}.pre_{stage}_{stamp}")
        with atomic_write(out_path) as tmp_path:
            tbl.write(tmp_path, overwrite=True)
        return tbl


BULK_EXPOSURE = -1     # sentinel Exposure for the per-visit consensus->reference row
BULK_MODULE = "all"    # sentinel Module for the per-visit bulk row


def lookup_consensus_offset(tbl, visit, exposure, module, filtername, vgroup=None):
    """Return ``(dra_arcsec, ddec_arcsec)`` to apply to ONE exposure: the SUM of
    its per-exposure jitter row and the per-visit BULK (consensus->reference) row.

    The consensus table carries two kinds of row for a (visit, filter):

    * per-exposure JITTER rows (``Exposure``>=1, real ``Module``) -- SPARSE, only
      exposures that exceeded the 2 mas consensus tolerance get one.  Narrowing by
      Exposure+Module is UNCONDITIONAL: a lone jitter row belongs to some OTHER
      exposure, and applying it here would spuriously shift an already-aligned
      frame.  (Differs from the brick VIRAC2locked block, where a single row IS a
      per-visit bulk for every exposure and the ``sum()>1`` guard is correct.)
    * the per-visit BULK row (``Exposure``==BULK_EXPOSURE, ``Module``==BULK_MODULE)
      -- the ``consensus->reference`` tie (whole visit onto VIRAC2).  It applies
      to EVERY exposure of the visit/filter identically (one shift, no per-exposure
      reference noise -- the same policy as brick's per-visit bulk).

    Each frame therefore gets jitter (tie to the internal consensus) + bulk (tie
    that consensus to the absolute reference) = a direct tie to the reference.
    Exposures with neither row return ``(0.0, 0.0)``.  Raises ValueError if a
    jitter or bulk match is ambiguous (>1 row)."""
    # A row nothing can ever match is indistinguishable, at this call, from an
    # exposure that legitimately needed no correction -- both are (0, 0).  Refuse
    # the table instead of returning the zero (see assert_visit_token).
    bad = sorted({str(v) for v in tbl["Visit"] if not VISIT_TOKEN_RE.match(str(v))})
    if bad:
        raise OffsetsTableUpdateError(
            f"consensus table carries {len(bad)} Visit token(s) {bad[:4]} that are "
            f"not JWST visit ids (jw<5-digit proposal><3-digit obs><3-digit "
            f"visit>), so no frame filename can ever match them and every lookup "
            f"against them silently returns (0, 0).  A JOINT multi-observation "
            f"cataloging run (field like '002-998') writes exactly this; re-seed "
            f"one observation at a time.")

    vf = (tbl["Visit"] == visit) & (tbl["Filter"] == filtername)
    dra = ddec = 0.0

    # per-visit bulk (consensus->reference), applied to every exposure
    bulk = vf & (tbl["Exposure"] == BULK_EXPOSURE) & (tbl["Module"] == BULK_MODULE)
    nb = int(bulk.sum())
    if nb > 1:
        raise ValueError(f"consensus BULK match={nb} for visit={visit} "
                         f"filt={filtername}; expected <=1 row")
    if nb == 1:
        r = tbl[bulk]
        dra += float(r["dra (arcsec)"][0]); ddec += float(r["ddec (arcsec)"][0])

    # per-exposure jitter (exclude the bulk sentinel from the module variants).
    # _module_variants gives the SAME semantics as shift_individual_catalog
    # (including the 'long' family variant for LW modules) -- a previous inline
    # set here omitted the 'long' variants and could miss e.g. an 'nrcalong'
    # row when looking up module 'nrca'.
    # EXACT row first, family variants only as a fallback.  The variants exist so
    # a table storing only the family spelling can still serve a detector-level
    # or long-wave frame -- but when a table carries BOTH spellings for one
    # exposure, matching on the variant SET returns two rows and the lookup
    # below raises.  cloudef's consensus table has, for F360M exposure 1 of
    # visit jw02092002001, both
    #
    #     Module=nrcb      (the short-wave detectors, pooled)
    #     Module=nrcblong  (the long-wave detector)
    #
    # and `_module_variants('nrcblong')` is {'nrcb', 'nrcblong'}, so the LW frame
    # matched its own row AND the short-wave one:
    #
    #     ValueError: consensus jitter match=2 for visit=jw02092002001 exp=1
    #     mod=nrcblong filt=F360M vgroup=02101; expected <=1 row
    #
    # which failed the reduce and stopped the field.  A row that names the
    # module exactly is never the wrong row, so it wins; the fallback keeps
    # every table that carries only one spelling working as before.
    _exposure_rows = vf & (tbl["Exposure"] == int(exposure))
    # exposure numbers restart per visit group, so a Vgroup-carrying table must be
    # narrowed by it -- otherwise two disjoint pointings collide on one exposure
    # number and the lookup below raises "match=2".  A row whose Vgroup cell is
    # EMPTY predates the column and still applies (vgroup_row_matches); a row that
    # names a DIFFERENT group does not.
    #
    # BEFORE the exact/variant choice, not after.  Deciding exactness over all
    # groups and filtering afterwards means a table carrying the LW spelling in
    # one group and only the family spelling in another would pick the exact row
    # from the WRONG group, lose it to this filter, and raise match=0 where the
    # fallback would have found the right row.  Narrowing first makes the choice
    # local to the group being asked about, so the two spellings need not
    # co-exist within it.
    if vgroup_key(vgroup) and "Vgroup" in tbl.colnames:
        _exposure_rows = _exposure_rows & np.array(
            [vgroup_row_matches(g, vgroup) for g in tbl["Vgroup"]])
    _exact = _exposure_rows & np.array([str(m) == str(module)
                                        for m in tbl["Module"]])
    if _exact.sum() >= 1:
        jit = _exact
    else:
        variants = _module_variants(module)
        jit = _exposure_rows & np.array([str(m) in variants
                                         for m in tbl["Module"]])
    nj = int(jit.sum())
    if nj > 1:
        raise ValueError(
            f"consensus jitter match={nj} for visit={visit} exp={exposure} "
            f"mod={module} filt={filtername} vgroup={vgroup}; expected <=1 row"
            + ("" if "Vgroup" in tbl.colnames else
               "  (table has no Vgroup column; if this visit dithers across "
               "several visit groups, rebuild it with build_virac2_offsets)"))
    if nj == 1:
        r = tbl[jit]
        dra += float(r["dra (arcsec)"][0]); ddec += float(r["ddec (arcsec)"][0])

    return dra, ddec


def _bulk_vgroups(exposures):
    """One representative Vgroup per OBSERVATION in a visit consensus.

    A consensus->reference correction is the per-VISIT bulk tie and carries no
    exposure and no module, so before this it carried no Vgroup either.  That
    is fine for a single-observation run, where
    ``_observation_for_correction`` reads the observation off the field.  A
    JOINT run ('001-002') cannot: the field names several observations, and a
    bulk row with no Vgroup makes that helper fall back to the field, so
    ``assert_visit_token`` refuses ``jw03958001-002001``.

    Returning one Vgroup per observation makes the caller emit one bulk row per
    observation, each resolving to its own visit token.  A consensus covering a
    single observation yields exactly one Vgroup, so single-observation fields
    emit the one row they always did.  ``None`` is returned when no exposure
    carries a parseable Vgroup, which reproduces the previous behaviour (and
    the previous refusal) rather than inventing an observation.
    """
    seen = {}
    for e in exposures:
        key = e.get("key") or ()
        vg = str(key[4]) if len(key) > 4 and key[4] else ""
        if len(vg) >= 8 and vg[:3].isdigit():
            seen.setdefault(vg[:3], vg)
    return [vg for _, vg in sorted(seen.items())] or [None]


def _observation_for_correction(field, corr):
    """The 3-digit observation this correction's frames belong to.

    For a single-observation run that is just ``field``.  For a JOINT run
    (``'001-002'``) the field names several observations at once and cannot be
    interpolated into a visit token, so take the observation from the
    correction's own ``Vgroup``, which is ``{obs:03d}{vgroup:05d}``.

    Falls back to the field when the Vgroup is missing or not in that form --
    ``assert_visit_token`` then refuses the malformed token as before rather
    than this guessing.
    """
    fld = str(field)
    if '-' not in fld:
        return fld
    vg = str(corr.get('vgroup') or '')
    if len(vg) >= 8 and vg[:3].isdigit():
        return vg[:3]
    return fld


def seed_offsets_table_from_consensus(basepath, proposal_id, field, corrections,
                                      stage="m2", out_path=None,
                                      base_stamp_for=None):
    """Create OR merge a per-exposure consensus offsets table (UPSERT).

    ``update_offsets_table`` can only *edit* existing rows -- a correction that
    matches no row hard-fails there.  For a field whose m2 checkpoint measured
    per-exposure misalignment but that has no brick/cloudc VIRAC2locked table
    (sgrc, cloudef, ...) that means: (1) the FIRST iteration has nowhere to
    record the fix, and (2) LATER iterations flag a slightly different set of
    exposures (as the applied tie removes the bulk jitter, exposures churn across
    the 2 mas line), so a newly-flagged exposure hard-fails update_offsets_table.
    Both break the re-tie loop.  This function UPSERTS instead:

      * no table yet  -> create it from the corrections (the seed);
      * table exists  -> for each correction ADD its on-sky shift to the matching
        (visit, filter, exposure, module) row (cumulative -- the correction is
        the RESIDUAL after the previous tie), or INSERT a new row when that
        exposure was not previously flagged.

    Each row's ``dra (arcsec)``/``ddec (arcsec)`` shift its exposure ONTO the
    dense internal consensus (removing the raw guide-star per-exposure jitter);
    exposures never flagged simply have no row (fix_alignment applies 0).

    Written in the ``dra (arcsec)`` Δα-coordinate convention ``fix_alignment``
    reads, keyed (Visit, Filter, Exposure, Module), at
    ``{basepath}/offsets/Offsets_JWST_Brick{proposal_id}_consensus.csv``.
    ``corrections`` uses the SAME dict schema as ``update_offsets_table``.
    Optional ``base_stamp_for`` maps (visit_tok, filter, exposure, module) ->
    ``{'calver':..,'crds_ctx':..,'dvacorr':..}`` for the genlock guard.  Returns
    the written path; raises OffsetsTableUpdateError on empty input or a table
    that fails the sparse-consensus sanity checks."""
    if not corrections:
        raise OffsetsTableUpdateError(
            "seed_offsets_table_from_consensus: no corrections to seed from")
    # The resulting-row check below bounds the ACCUMULATED value; this bounds
    # each individual correction, so a large shift cannot slip through by
    # partially cancelling an existing row.
    _assert_correction_magnitudes(corrections, out_path or "consensus table",
                                  allow_declared=True)
    out_path = out_path or os.path.join(
        basepath, "offsets",
        f"Offsets_JWST_Brick{proposal_id}_consensus.csv")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    now = _utcnow_iso()
    # Same shared-table read-modify-write as update_offsets_table, and the
    # lock is taken in place for the same reason.
    with locked(out_path):

        # index any existing rows by key so corrections ADD-or-INSERT (upsert)
        existed = os.path.exists(out_path)
        bykey = {}
        if existed:
            # Rename the provenance columns on the WHOLE table before any row is
            # read out of it.  Popping the legacy key per touched row is not
            # enough and was the round-1 fix's mistake: untouched rows keep the
            # old key, so `Table(rows)` below re-creates BOTH columns with each
            # masked on the other's rows -- the state this is supposed to
            # prevent, and one that then makes migrate_prov_column_names a
            # permanent silent no-op because both spellings are present forever.
            _existing = Table.read(out_path)
            _renamed = migrate_prov_column_names(_existing)
            if _renamed:
                print(f"  {os.path.basename(out_path)}: renaming provenance "
                      f"column(s) "
                      + ", ".join(f"{a} -> {b}"
                                  for a, b in sorted(_renamed.items()))
                      + " -- values unchanged; the name now states that these "
                        "are ON-SKY milliarcseconds, which right ascension's "
                        "COORDINATE offset is not", flush=True)
            for r in _existing:
                row = {c: r[c] for c in r.colnames}
                # normalise the round-tripped cell ONCE (masked/'--'/int64 -> canonical
                # string) so the key, the migration below and the written column all
                # agree on one representation.
                row["Vgroup"] = vgroup_key(row.get("Vgroup"))
                key = (str(r["Visit"]), str(r["Filter"]), int(r["Exposure"]),
                       str(r["Module"]), row["Vgroup"])
                bykey[key] = row

        # Resolve every correction's identity ONCE: its upsert key, and the key the
        # SAME physical exposure carried before the Vgroup column existed.
        prepared = []
        for corr in corrections:
            visit = int(str(corr["visit"])[-3:])
            # A JOINT run ('001-002') cannot interpolate its field into the token
            # -- `jw03958001-002001` matches no frame, so every lookup would
            # silently return (0, 0), which `assert_visit_token` refuses.  But the
            # observation is not lost: each correction's Vgroup is
            # `{obs:03d}{vgroup:05d}`, so the frames' real observation is right
            # there per correction.  sickle MIRI: corrections carry 00102101 and
            # 00203101, and the frames are jw03958001001_02101 and
            # jw03958002001_03101 -- obs 001 and 002.  Take it from the
            # correction, exactly as that guard's message prescribes ("give the
            # corrections their real per-frame observation"), so one joint run
            # seeds correctly-keyed rows for both observations.
            obs = _observation_for_correction(field, corr)
            visit_tok = assert_visit_token(
                f"{jw_prefix(proposal_id)}{obs}{visit:03d}",
                f"seed_offsets_table_from_consensus({os.path.basename(out_path)})")
            # A consensus->reference correction is the per-VISIT bulk tie (whole
            # visit onto VIRAC2) -- it carries exposure=None AND module=None.  Store
            # it under the sentinel (BULK_EXPOSURE, BULK_MODULE) row so fix_alignment
            # applies it to EVERY exposure of the visit/filter (lookup_consensus_
            # offset sums bulk + per-exposure jitter).  Writing it to a real
            # exposure/module would either miss most frames or double-shift one.
            is_bulk = corr.get("exposure") is None and corr.get("module") is None
            exposure = BULK_EXPOSURE if is_bulk else int(corr["exposure"])
            module = BULK_MODULE if is_bulk else str(corr["module"])
            # VGROUP is part of the identity (exposure numbers restart per group);
            # BULK rows are visit-wide and carry the sentinel "" instead.  Canonicalise
            # here so a missing meta ("None" from exposure_key) cannot be written into
            # the column as a literal token nothing will ever match.
            vgroup = "" if is_bulk else vgroup_key(corr.get("vgroup"))
            key = (visit_tok, corr["filtername"], exposure, module, vgroup)
            prepared.append((corr, visit_tok, exposure, module, vgroup, key))

        # MIGRATION of pre-Vgroup rows.  A row written before this column existed
        # keys as "" (no vgroup), while the correction for the same physical exposure
        # now carries a real one -- so the exact key MISSES and the upsert would
        # INSERT a second row, silently orphaning whatever the old row had already
        # accumulated (the arches consensus table, the only one on disk, is exactly
        # this case: 85 per-exposure rows with no Vgroup).  Adopt the old row and
        # backfill its Vgroup instead.  If TWO groups would claim the same legacy row
        # it is a genuine blend of two pointings that cannot be split -- refuse
        # rather than guess which one inherits the accumulated shift.
        claims = {}
        for _c, visit_tok, exposure, module, vgroup, key in prepared:
            if not vgroup or key in bykey:
                continue
            legacy = (visit_tok, key[1], exposure, module, "")
            if legacy in bykey:
                claims.setdefault(legacy, set()).add(vgroup)
        for legacy, vgs in sorted(claims.items()):
            if len(vgs) > 1:
                raise OffsetsTableUpdateError(
                    f"{os.path.basename(out_path)} row {legacy[:4]} was written "
                    f"before the Vgroup column existed and now has corrections from "
                    f"{sorted(vgs)} -- it BLENDED those visit groups into one row, so "
                    f"there is no way to say which group its accumulated shift "
                    f"belongs to.  Rebuild the table (or move it aside and re-seed) "
                    f"before applying per-vgroup corrections.")
            vgroup = vgs.pop()
            row = bykey.pop(legacy)
            row["Vgroup"] = vgroup
            bykey[legacy[:4] + (vgroup,)] = row
            kept = (_accumulated_prov(row, PROV_ONSKY_RA_KEY,
                                      "prov_dra_added_mas"),
                    _accumulated_prov(row, PROV_ONSKY_DEC_KEY,
                                      "prov_ddec_added_mas"))
            print(f"[consensus] migrated pre-Vgroup row {legacy[:4]} -> "
                  f"Vgroup={vgroup} (keeps its accumulated "
                  f"{kept[0]:+.2f},{kept[1]:+.2f} mas)", flush=True)

        for corr, visit_tok, exposure, module, vgroup, key in prepared:
            cosd = max(np.cos(np.radians(float(corr["dec_deg"]))), 1e-6)
            dra_add = (float(corr["dra_onsky_mas"]) / 1000.0) / cosd
            ddec_add = float(corr["ddec_onsky_mas"]) / 1000.0
            if key in bykey:
                row = bykey[key]
                row["dra (arcsec)"] = float(row["dra (arcsec)"]) + dra_add
                row["ddec (arcsec)"] = float(row["ddec (arcsec)"]) + ddec_add
                row[PROV_ONSKY_RA_KEY] = (
                    _accumulated_prov(row, PROV_ONSKY_RA_KEY,
                                      "prov_dra_added_mas")
                    + float(corr["dra_onsky_mas"]))
                row[PROV_ONSKY_DEC_KEY] = (
                    _accumulated_prov(row, PROV_ONSKY_DEC_KEY,
                                      "prov_ddec_added_mas")
                    + float(corr["ddec_onsky_mas"]))
                # Belt and braces after the table-wide rename above: if a row
                # dict reached here from somewhere that had not been migrated,
                # this stops it re-introducing the legacy key.
                row.pop("prov_dra_added_mas", None)
                row.pop("prov_ddec_added_mas", None)
                row[PROV_DEC_DEG_KEY] = float(corr["dec_deg"])
                row["prov_stage"] = _prov_text(stage)
                row["prov_date"] = _prov_text(now)
                row["prov_source"] = _prov_text(
                    corr.get("source", "m2 visit-consensus"))
                # REFRESH the genlock base stamp on upsert: the cumulative row's shift
                # is applied to THIS iteration's crf generation, so the base must track
                # it.  Keeping the first iteration's stamp would make the genlock guard
                # compare a later shift against a stale base if a jwst/CRDS bump landed
                # mid-loop (safe only while the generation is constant across the loop).
                if base_stamp_for is not None:
                    stamp = base_stamp_for.get(
                        (visit_tok, corr["filtername"], exposure, module)) or {}
                    for k in ("calver", "crds_ctx", "dvacorr"):
                        row[f"base_{k}"] = str(stamp.get(k, ""))
            else:
                row = {
                    "Filter": corr["filtername"], "Module": module, "Visit": visit_tok,
                    "Exposure": exposure, "Vgroup": vgroup,
                    "dra (arcsec)": dra_add, "ddec (arcsec)": ddec_add,
                    "prov_stage": _prov_text(stage),
                    "prov_date": _prov_text(now),
                    PROV_ONSKY_RA_KEY: float(corr["dra_onsky_mas"]),
                    PROV_ONSKY_DEC_KEY: float(corr["ddec_onsky_mas"]),
                    PROV_DEC_DEG_KEY: float(corr["dec_deg"]),
                    "prov_source": _prov_text(
                        corr.get("source", "m2 visit-consensus seed")),
                }
                if base_stamp_for is not None:
                    stamp = base_stamp_for.get(
                        (visit_tok, corr["filtername"], exposure, module)) or {}
                    for k in ("calver", "crds_ctx", "dvacorr"):
                        row[f"base_{k}"] = str(stamp.get(k, ""))
                bykey[key] = row

        rows = list(bykey.values())
        # NB: the visit-collapse guard (assert_offsets_table_sane / flag_collapsed_
        # visits) does NOT apply here.  It compares per-visit MEDIAN offsets against a
        # 20 mas tol to catch the brick-1182 curation signature (a visit's real ~arcsec
        # BULK offset overwritten by another's).  Consensus shifts are mas-scale, so
        # any two visits agree within 20 mas by construction -- flagging that would be
        # a category error.  `flag_collapsed_visits` now carries that reasoning itself
        # (it skips a pair whose shared value is inside the same tolerance, PR #770),
        # so this exemption is belt-and-braces rather than the only thing standing
        # between a converged consensus table and a refusal.
        # A sparse per-exposure consensus table has two failure
        # modes worth guarding instead:
        keys = [(str(r["Visit"]), str(r["Filter"]), int(r["Exposure"]), str(r["Module"]),
                 vgroup_key(r.get("Vgroup", ""))) for r in rows]
        dups = sorted({k for k in keys if keys.count(k) > 1})
        if dups:
            # duplicate (visit,filter,exposure,module) -> lookup_consensus_offset
            # would raise; refuse to write an ambiguous table.
            raise OffsetsTableUpdateError(
                f"consensus table {os.path.basename(out_path)} has duplicate "
                f"(visit,filter,exposure,module) rows: {dups}")
        # A family COLLISION is as fatal as an exact duplicate and the exact-key
        # check above cannot see it: ('...','F360M',1,'nrcb','2101') and
        # ('...','F360M',1,'nrcblong','2101') are distinct keys, but
        # unified_alignment._read_consensus resolves a frame through
        # _module_variants -- which for a DETECTOR spelling adds its family and
        # for a BARE spelling adds `long` -- so both match one frame and it
        # refuses to reduce the field (issue #298).
        #
        # Only a BARE family token aliases.  A frame `nrcb3` matches rows
        # `nrcb3` and `nrcb`; `nrcblong` matches `nrcblong` and `nrcb`; but
        # `nrcb3` and `nrcb4` match nothing of each other's.  Grouping on the
        # family alone would refuse every legitimate per-detector table.
        #
        # An EMPTY row Vgroup is a wildcard at read time (vgroup_row_matches),
        # so it aliases across vgroups too -- arches once carried 85 such legacy
        # rows.  Grouping on the vgroup exactly would put them in a different
        # bucket and miss the collision entirely.
        #
        # SCOPE: refuse only for keys THIS write touches, and merely report a
        # pre-existing collision elsewhere in the table.  A table-wide refusal
        # would mean one filter's legacy rows hard-block every other filter's
        # seed with no escape hatch -- ASTROM_CHECKPOINT_WARN_ONLY is consulted
        # after this call, not before -- so cloudef's F360M rows would brick
        # F162M, F210M and F480M as well.  Use
        # scripts/reduction/unwind_alias_module_rows.py on the pre-existing ones.
        def _alias_bucket(k):
            return (k[0], k[1], k[2], _module_family(k[3]))

        # `prepared` is exactly what this write created or updated.
        touched = {_alias_bucket(k) for *_rest, k in prepared}
        fam = {}
        for k in keys:
            fam.setdefault(_alias_bucket(k), []).append(k)
        alias = []
        for bucket, members in sorted(fam.items()):
            mods = {m[3] for m in members}
            if len(mods) < 2 or bucket[3] not in mods:
                continue
            # vgroups must be able to collide: equal, or either one empty
            vgs = {m[4] for m in members}
            if len(vgs) > 1 and all(v for v in vgs):
                continue
            alias.append((bucket, tuple(sorted(mods)), tuple(sorted(vgs))))
        new_alias = [a for a in alias if a[0] in touched]
        if new_alias:
            raise OffsetsTableUpdateError(
                f"consensus table {os.path.basename(out_path)} would carry the "
                f"SAME frame under aliasing module spellings, which "
                f"unified_alignment resolves to both rows and refuses to read: "
                f"{new_alias[:5]}{'...' if len(new_alias) > 5 else ''} "
                f"({len(new_alias)} collision(s)).  This means the checkpoint "
                f"ingested one physical exposure twice under two module "
                f"tokens -- check for stale bare-module per-frame catalogs "
                f"next to their `long` counterparts (issue #298).")
        for a in alias:
            print(f"WARNING: consensus table {os.path.basename(out_path)} "
                  f"already carries {a[0]} under aliasing spellings {a[1]} "
                  f"(vgroups {a[2]}).  This write does not touch it, but any "
                  f"frame it describes CANNOT be read -- repair with "
                  f"scripts/reduction/unwind_alias_module_rows.py (issue #298).",
                  flush=True)
        # NON-FINITE FIRST, because the magnitude guard below CANNOT see it:
        # `abs(nan) > 0.5` is False, so a NaN shift is not "big" and gets
        # written out unexamined.  That is the comparison-against-NaN blindness
        # this module documents at :277-282 ("NaN must be caught EXPLICITLY"),
        # and a blank cell is the ordinary way one arises: `Table(rows)` over row
        # dicts with differing keys MASKS the missing side, the blank survives
        # the CSV round trip, and `float(masked)` is nan with only a
        # UserWarning.  UNTOUCHED rows reach here too (`rows` is every value in
        # `bykey`, not just the corrected ones), so one blank cell written by
        # any earlier path keeps riding through every later upsert -- and
        # `fix_alignment` would then shift that frame by NaN (issue #399).
        offs = [(_finite_float(r["dra (arcsec)"], float("nan")),
                 _finite_float(r["ddec (arcsec)"], float("nan"))) for r in rows]
        nonfinite = [(k, a, d) for k, (a, d) in zip(keys, offs)
                     if not (np.isfinite(a) and np.isfinite(d))]
        if nonfinite:
            raise OffsetsTableUpdateError(
                f"consensus table {os.path.basename(out_path)} has row(s) whose "
                f"offset is NOT A NUMBER (a blank or masked "
                f"`dra (arcsec)`/`ddec (arcsec)` cell): {nonfinite}.  A NaN "
                f"clears the |offset| > 0.5\" guard below (every comparison "
                f"against NaN is False), and fix_alignment would apply NaN to "
                f"those frames.  Repair the row(s) by hand before correcting "
                f"this table again.")
        # A per-exposure consensus (internal-jitter) fix is mas-scale, and an
        # accumulated row over the ceiling means the upstream measurement is
        # wrong -- do NOT bake it in.  Three things this test used to get wrong
        # (issue #395):
        #
        # 1. THE BULK ROW IS NOT A PER-EXPOSURE JITTER FIX.  The per-visit
        #    consensus->reference tie is stored here under the sentinel
        #    (BULK_EXPOSURE, BULK_MODULE) row, and it is the row that repairs a
        #    wrong-guide-star visit -- brick-1182's ~20", cloudc F410M's 4.06",
        #    sgra/1939's ~14.8".  `MAX_BULK_CORRECTION_ARCSEC` (60") exists to
        #    let exactly that be written, and `_assert_correction_magnitudes`
        #    already applies it to the incoming corrections.  Holding the
        #    RESULTING bulk row to the per-exposure ceiling closed the repair
        #    path on every `consensus`-channel field -- w51, whose registry
        #    note says the bulk sentinel is how the whole field is tied to
        #    gaia_refcat, arches, and gc-treasury's 139 undelivered tiles,
        #    which were registered ahead of data precisely so a gross offset
        #    could be corrected.  The refusal also blamed the measurement
        #    ("the upstream per-exposure measurement is wrong") for what was
        #    the ceiling.
        #
        # 2. IT COMPARED A COORDINATE OFFSET AGAINST AN ON-SKY CEILING.
        #    `dra (arcsec)` is a right-ascension COORDINATE difference (the
        #    convention fix_alignment applies, AOFFCONV='coordinate'), while
        #    MAX_CORRECTION_ARCSEC is on-sky.  The two differ by cos(dec) --
        #    14.2% at arches' -28.85 deg, measured on its own table's F323N
        #    bulk row (-0.060663" coordinate vs -53.135 mas on-sky) -- so the
        #    effective ceiling was 0.438" there and field-dependent.  Convert
        #    with the row's own recorded declination where it has one.  A row
        #    with no `prov_dec_deg` keeps cos(dec) = 1, which is the CONSERVATIVE
        #    end of [COS_DEC_MIN, 1]: the on-sky value can only be smaller, so
        #    an unlabelled row is held to exactly the ceiling it is held to
        #    today and this change can only ever refuse LESS, never more.
        #
        # 3. THE CEILING WAS A LITERAL, so `ASTROM_MAX_CORRECTION_ARCSEC` --
        #    which the docs say raises it -- did not reach it.  Read the
        #    constants and their overrides.
        limit = _positive_env_float("ASTROM_MAX_CORRECTION_ARCSEC",
                                    MAX_CORRECTION_ARCSEC)
        bulk_limit = _positive_env_float("ASTROM_MAX_BULK_CORRECTION_ARCSEC",
                                         MAX_BULK_CORRECTION_ARCSEC)
        big = []
        for k, r, (a, d) in zip(keys, rows, offs):
            is_bulk = (int(r["Exposure"]) == BULK_EXPOSURE
                       and str(r["Module"]) == BULK_MODULE)
            cap = bulk_limit if is_bulk else limit
            raw_dec = r.get(PROV_DEC_DEG_KEY)
            if isinstance(raw_dec, str):
                # a CSV round trip can leave the cell as '' or '--'
                raw_dec = raw_dec.strip()
                raw_dec = raw_dec if raw_dec not in ("", "--") else None
            dec = _finite_float(raw_dec, float("nan"))
            cosd = float(np.cos(np.radians(dec))) if np.isfinite(dec) else 1.0
            onsky_ra = abs(a) * cosd
            if onsky_ra > cap or abs(d) > cap:
                if (not is_bulk and _declared_large_shift(
                        k[0], k[1], k[2], k[3], k[4], a * cosd, d, dec)
                        is not None):
                    continue
                big.append((k, "bulk" if is_bulk else "per-exposure",
                            round(onsky_ra, 6), round(abs(d), 6), cap))
        if big:
            raise OffsetsTableUpdateError(
                f"consensus table {os.path.basename(out_path)} has row(s) whose "
                f"ON-SKY |offset| > their ceiling "
                f"(per-exposure {limit}\", bulk sentinel {bulk_limit}\"): "
                f"(key, kind, |dra on-sky|\", |ddec|\", ceiling\") = {big}.  "
                f"Raise ASTROM_MAX_CORRECTION_ARCSEC / "
                f"ASTROM_MAX_BULK_CORRECTION_ARCSEC with written justification "
                f"if the shift is deliberate.")
        tbl = Table(rows)
        if existed:
            # A COPY, as in update_offsets_table: the table must never be
            # absent, or a concurrent reader aligns at (0, 0).
            stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            keep_a_copy(out_path, f"{out_path}.pre_{stage}_{stamp}")
        with atomic_write(out_path) as tmp_path:
            tbl.write(tmp_path, overwrite=True)
        return out_path


# ---------------------------------------------------------------------------
# provenance header stamping (used by fix_alignment at re-apply time)
# ---------------------------------------------------------------------------

#: Words that mean "someone meant to fill this in".  A tripwire value belongs in
#: source, where it can stop a run; stamped into a product it becomes the
#: provenance, and it outlives the run that wrote it.
PLACEHOLDER_WORDS = frozenset(
    ('BUG', 'TODO', 'FIXME', 'XXX', 'PLACEHOLDER', 'UNKNOWN'))

#: Sentinels are written ``THIS_IS_A_BUG_IF_YOU_USE_THIS``, so the words have to
#: be found between underscores.  Splitting on non-alphanumerics does that, and
#: keeps ``DEBUG`` (one token, not the word ``BUG``) legitimate.
_WORD_SEPARATOR = re.compile(r'[^A-Za-z0-9]+')


def looks_like_placeholder(value):
    """Whether a value reads as "fill this in later" rather than as data."""
    return bool(PLACEHOLDER_WORDS.intersection(
        token.upper() for token in _WORD_SEPARATOR.split(str(value)) if token))


def assert_not_placeholder(value, what):
    """Raise unless ``value`` is something a product can record.

    Called before anything is written, so a tripwire that reaches a product
    stops the run at the start rather than between two writes.
    """
    if looks_like_placeholder(value):
        raise ValueError(
            f"refusing to record {value!r} as {what}: it reads as a "
            f"placeholder.  Give the frame the exposure was tied to, from the "
            f"resolved shift (AlignmentShift.reference_frame, declared in "
            f"reduction/alignment_config.py), or 'n/a'.")


def provenance_header_cards(stage, dra_onsky_mas, ddec_onsky_mas, method,
                            references, table_name):
    """FITS header cards recording WHY the current RAOFFSET/DEOFFSET are what
    they are.  ``fix_alignment`` stamps these when it (re-)applies a corrected
    offsets table — the header of every aligned frame then carries the full
    provenance of its astrometric fix."""
    assert_not_placeholder(references, 'the astrometric reference frame '
                                       '(APROVRF)')
    return [
        ("APROVST", str(stage), "astrometry-fix stage (checkpoint)"),
        ("APROVMT", str(method)[:48], "offset measurement method"),
        ("APROVDR", float(dra_onsky_mas), "[mas] applied on-sky dRA correction"),
        ("APROVDD", float(ddec_onsky_mas), "[mas] applied on-sky dDec correction"),
        ("APROVRF", str(references)[:48], "reference catalogs used"),
        ("APROVTB", os.path.basename(str(table_name))[:48], "offsets table"),
        ("APROVDT", _utcnow_iso(), "astrometry-fix date (UTC)"),
    ]


# ---------------------------------------------------------------------------
# the per-stage checkpoint
# ---------------------------------------------------------------------------

def _group_by_visit_filter(tables):
    groups = {}
    for tbl in tables:
        meta_visit = None
        meta_filter = None
        for key in ("VISIT", "Visit", "visit"):
            if key in tbl.meta:
                meta_visit = str(tbl.meta[key])
                break
        for key in ("FILTER", "filter"):
            if key in tbl.meta:
                meta_filter = str(tbl.meta[key])
                break
        groups.setdefault((meta_visit, meta_filter), []).append(tbl)
    return groups


def _record_name(stage, filtername, obs_token=""):
    """Single source of truth for a checkpoint record's base name.

    ``obs_token`` disambiguates observations that SHARE a record directory
    (issue #281).  cloudef's 2092 obs 002 and 005 both write to
    ``cloudef/astrometry_checkpoints/``, so without it the second run's
    ``checkpoint_m2_F360M_latest.json`` silently REPLACES the first's -- and
    every frozen-stage reader then compares o002's exposures against o005's
    baseline, which is not a movement measurement of anything.  The per-filter
    consensus catalog already carries the token for exactly this reason
    (``consensus_catalog.consensus_path``); the checkpoint records did not.

    The WRITER keys on ``run_visit_checkpoint``'s ``filtername`` argument, which
    is ``None`` for a mixed-filter run -> the record is stored under ``_all``.
    The READERS are handed the per-group ``filt`` parsed from table metadata (a
    real filter name, never None), so ``_record_name`` alone is not enough to
    close the gap -- see ``_m2_record_path`` for the fallback the readers use.
    """
    token = str(obs_token or '')
    return f"checkpoint_{stage}_{filtername or 'all'}{token}"


#: A stage as ``_record_name`` spells it: ``m2``, ``m7_crossfilter``.
_RECORD_STAGE_RE = re.compile(r'^checkpoint_(?P<stage>m\d+(?:_crossfilter)?)')
#: The observation token ``naming.perframe_obs_token`` emits, INCLUDING the
#: joint-registration form ``_o002-998`` that ``naming.OBS_TOKEN_PATTERN``
#: cannot express.
_RECORD_OBS_RE = re.compile(r'_o(?P<obs>\d+(?:-\d+)*)$')
#: The merge-module slot of an m7 cross-filter record (``_nrcb``, ``_merged``,
#: ``_mirimage``).  Lower case only: a filter name is never lower case.
_RECORD_MODULE_RE = re.compile(r'^_(?P<module>[a-z]+)$')
#: The shared-tree proposal token (ngc6334's ``_j7213``/``_j6778``).
_RECORD_PROPOSAL_RE = re.compile(r'_j(?P<proposal>\d+)$')


def parse_record_name(basename):
    """Inverse of :func:`_record_name`: a record filename -> its identity.

    Returns ``{'stage', 'filt', 'obs', 'proposal', 'module'}`` (``filt``
    verbatim, so a mixed-filter record reads back as the literal ``'all'`` it
    was written as), or ``None`` when the name is not a checkpoint record.
    ``module`` is set only for an m7 cross-filter record written per merge
    module (``checkpoint_m7_crossfilter_nrcb_o002``, issue #1254); that slot
    holds a module, not a filter, so ``filt`` stays ``None`` for it.

    This lives beside the writer because a checkpoint record's name is the only
    thing that says WHICH observation a verdict belongs to, and the release gate
    (``scripts/release/check_astrometry_checkpoints.py``) refuses a field on the
    strength of that reading.  That gate used to own a private regex, and it
    disagreed with the writer on both of the shapes the writer actually emits:

    * ``checkpoint_m7_crossfilter_o050_latest.json`` -- the m7 call site builds
      its name without a filter slot, so an inverse that expects one parses the
      OBSERVATION as the filter.  Seven such records are on disk today.  The
      observation then reads as ``None``, ``--observations`` cannot scope it,
      and gc2211 is refused on its quarantined o050 record; quintuplet keeps an
      untokened August-2 record alive beside its o003 successor because the two
      land under different parsed filters.
    * ``checkpoint_m2_F090W_j7213_latest.json`` -- ngc6334's shared-tree token
      matched nothing at all, and an unparseable name is skipped, leaving the
      gate to judge the field on whatever untokened legacy record remains.

    Tokens are stripped from the END, which is where ``_record_name`` appends
    them, so a filter is never mistaken for a token and vice versa: no filter
    name has the shape ``o<digits>`` or ``j<digits>``.
    """
    name = str(basename)
    if name.endswith('.json'):
        name = name[:-len('.json')]
    if name.endswith('_latest'):
        name = name[:-len('_latest')]
    else:
        # A timestamped sibling (``..._20260816T143240Z``); drop the stamp so
        # both spellings of the same record parse identically.
        name = re.sub(r'_\d{8}T\d{6}Z$', '', name)
    m = _RECORD_STAGE_RE.match(name)
    if not m:
        return None
    rest = name[m.end():]
    obs = proposal = None
    tok = _RECORD_OBS_RE.search(rest)
    if tok:
        obs = tok.group('obs')
        rest = rest[:tok.start()]
    else:
        tok = _RECORD_PROPOSAL_RE.search(rest)
        if tok:
            proposal = tok.group('proposal')
            rest = rest[:tok.start()]
    module = None
    mod = _RECORD_MODULE_RE.match(rest)
    if m.group('stage') == 'm7_crossfilter' and mod:
        module = mod.group('module')
        filt = None
    elif rest.startswith('_'):
        filt = rest[1:]
    elif rest:
        # Trailing text that is neither a filter slot nor a known token.
        return None
    else:
        filt = None
    if filt is not None and not filt:
        return None
    return {'stage': m.group('stage'), 'filt': filt,
            'obs': obs, 'proposal': proposal, 'module': module}


def record_is_tokenised(info):
    """True when a parsed record name carries an observation or proposal token.

    ngc6334's shared-tree token (``_j7213``) counts alongside an obs token: both
    name the run that wrote the record.
    """
    return bool(info['obs'] or info['proposal'])


def record_supersession_key(info):
    """The identity under which a tokened record supersedes an untokened one.

    An untokened record cannot say which observation it belonged to, so the only
    safe reading is that a tokened record for the same stage, filter and merge
    module replaces it.
    """
    return (info['stage'], info['filt'], info.get('module'))


def prefer_tokenised(found, info_of=None):
    """Drop an UNTOKENED record when a tokened sibling exists (issue #827).

    Obs tokens were added partway through, so a field carries both
    ``checkpoint_m3_F187N_latest.json`` (written before, and never overwritten
    again once the tokened name took over) and
    ``checkpoint_m3_F187N_o007_latest.json``.  Both end in ``_latest.json``, so
    a glob reads both, and a superseded record from an earlier campaign then
    answers for the field no matter what the current run measured.

    ``found`` is any list; ``info_of`` maps an item to its
    :func:`parse_record_name` dict (default: the item's second element, the
    ``(path, info, record)`` shape the release gate uses).  Tokened wins over
    untokened regardless of mtime: a freshly rerun untokened record from an old
    checkout must not beat a tokened one.
    """
    info_of = info_of or (lambda item: item[1])
    tokenised = {record_supersession_key(info_of(x)) for x in found
                 if record_is_tokenised(info_of(x))}
    return [x for x in found
            if record_is_tokenised(info_of(x))
            or record_supersession_key(info_of(x)) not in tokenised]


def record_mtime(path):
    """mtime of a record, following a symlink but surviving a dangling one.

    ``os.path.getmtime`` raises ``FileNotFoundError`` on a symlink whose target
    is gone; release trees carry symlinks, so a broken one in a checkpoint
    directory must not take a listing down.  A dangling link reports its own
    mtime.
    """
    try:
        return os.path.getmtime(path)
    except FileNotFoundError:
        return os.lstat(path).st_mtime


def current_records(record_dir, include_history=False):
    """``{(stage, filt, module, obs, proposal): path}`` of the CURRENT records.

    Lists ``checkpoint_*_latest.json`` under ``record_dir`` (the timestamped
    history siblings as well when ``include_history``), parses each name with
    :func:`parse_record_name`, skips names that are not checkpoint records and
    drops every untokened record that a tokened one supersedes
    (:func:`prefer_tokenised`).  Where several files share one key, which only
    happens with ``include_history``, the newest mtime wins (the later name on
    a tie).

    This is the one reader the secondary tools should use instead of a bare
    ``glob('checkpoint_*_latest.json')``, which also matches the pre-migration
    untokened names.
    """
    pattern = 'checkpoint_*.json' if include_history else 'checkpoint_*_latest.json'
    found = []
    for path in sorted(glob.glob(os.path.join(str(record_dir), pattern))):
        info = parse_record_name(os.path.basename(path))
        if info is not None:
            found.append((path, info))
    out = {}
    for path, info in prefer_tokenised(found):
        key = (info['stage'], info['filt'], info['module'],
               info['obs'], info['proposal'])
        # Equal mtimes (a copy that dropped them) fall to the later name, which
        # for timestamped siblings is the newer record.
        if key not in out or ((record_mtime(path), path)
                              > (record_mtime(out[key]), out[key])):
            out[key] = path
    return out


def _filter_is_obs_ambiguous(record_dir, filtername):
    """True when more than one observation of this field images ``filtername``.

    Only then is an untokened record genuinely ambiguous.  Brick's two
    observations use disjoint filter sets, so its untokened records are safe to
    read; cloudef's o002/o005, gc2211's five and ngc6334's two proposals share
    their filter lists, and those are the unsafe set.

    Fail-CLOSED: if the field cannot be determined, treat the filter as
    ambiguous.  Reading the wrong observation's baseline is a silent wrong
    answer; refusing is a loud unverified.
    """
    try:
        from ..monitoring.scan import shared_filters
        from .. import fields as _fields
    except ImportError:
        return True
    # The record dir is `<basepath>/astrometry_checkpoints`, so the field is
    # the path component NEAREST it.  First-in-dict-order resolved
    # `.../jwst/brick/scratch/cloudef/astrometry_checkpoints` to 'brick' and,
    # brick having no shared filters, read as unambiguous -- a silent wrong
    # read, the one outcome this function exists to prevent.  Longest-match
    # does not fix it either ('arches' and 'sickle' tie on length).
    #
    # Path-sniffing is the wrong instrument regardless; the caller knows the
    # field.  Until it is threaded through, walk from the record dir outward
    # and take the first component that names a field, which is deterministic
    # and right for every real layout.
    known = set(getattr(_fields, "BY_NAME", {}))
    target = None
    for part in reversed([p for p in str(record_dir).split(os.sep) if p]):
        if part in known:
            target = part
            break
    if target is None:
        return True
    try:
        # BOTH instruments: sgrb2 registers nircam ['001'] but miri
        # ['001','002','998'], so the nircam default returned False for all 14
        # of its genuinely shared filters.
        shared = set()
        for instrument in ("nircam", "miri"):
            shared |= {str(f).upper() for f in shared_filters(target, instrument)}
        return str(filtername).upper() in shared
    except (KeyError, TypeError, ValueError):
        return True


def _m2_refusal_reason(record_dir, filtername, obs_token=""):
    """Why there is no m2 baseline, when the reason is a REFUSAL.

    A refused untokened record and a genuinely absent one both reach the
    caller as ``None``, and the caller then emits the frozen-stage movement
    failure -- which asserts that the solution moved.  That is a false
    statement about the data: nothing was measured to have moved, there was
    simply nothing to compare against.  Naming the refusal lets the message
    say what happened.
    """
    if not (record_dir and obs_token):
        return None
    tokened = os.path.join(
        record_dir, f"{_record_name('m2', filtername, obs_token)}_latest.json")
    if os.path.exists(tokened):
        return None
    for legacy in (os.path.join(record_dir,
                                f"{_record_name('m2', filtername)}_latest.json"),
                   os.path.join(record_dir,
                                f"{_record_name('m2', None)}_latest.json")):
        if os.path.exists(legacy) and _filter_is_obs_ambiguous(record_dir,
                                                               filtername):
            return (f"the untokened m2 record {os.path.basename(legacy)} was "
                    f"REFUSED for {filtername}{obs_token}: more than one "
                    f"observation of this field images this filter and an "
                    f"untokened record body carries no observation identity "
                    f"(issue #281).  Re-run m2 to write a tokened record")
    return None


def _m2_record_path(record_dir, filtername, obs_token=""):
    """Resolve the latest m2 record path for a per-group filter, tolerating the
    writer/reader spelling gap.

    The three m2 baseline readers receive the per-group ``filt`` (e.g. 'F212N'),
    while the writer may have keyed the record on a ``None`` ``filtername``
    argument and stored it under ``checkpoint_m2_all``.  A bare
    ``checkpoint_m2_{filt}`` lookup then MISSES -- and a missed m2 baseline reads
    as "no m2 record", which at a frozen stage fails closed and stops a healthy
    field.  Try the exact-filter spelling first; fall back to the ``_all``
    spelling with a LOUD line so the fallback is never silent.  Returns ``None``
    when neither exists (a genuine no-baseline).
    """
    if not record_dir:
        return None
    # Tokened spelling first.  The untokened LEGACY spelling is accepted only
    # where it CANNOT be another observation's: an untokened record body
    # carries no observation identity at all (`visit` is "1" for both
    # jw02092002001 and jw02092005001), so on a filter that more than one
    # observation images, falling back is not a degraded read -- it is the
    # exact hazard this function exists to stop, with a warning attached.
    # Verified: cloudef's untokened checkpoint_m2_{F162M,F210M,F360M,F480M}
    # records are on disk now, nothing deletes them, and o002's m3 read o005's
    # baseline through this path.
    #
    # Where the filter is unambiguous (brick's two observations use disjoint
    # filter sets) the legacy record is this run's own and is read.
    for _tok in ([obs_token, ""] if obs_token else [""]):
        _p = os.path.join(record_dir,
                          f"{_record_name('m2', filtername, _tok)}_latest.json")
        if not os.path.exists(_p):
            continue
        if obs_token and not _tok:
            # A `None` filtername means this IS the mixed-filter `_all`
            # lookup.  Ambiguity is a property of a FILTER, so with no filter
            # to ask about there is no answer and it fails closed.
            if filtername is None or _filter_is_obs_ambiguous(record_dir,
                                                              filtername):
                print(f"astrom checkpoint: REFUSING the untokened m2 record "
                      f"{os.path.basename(_p)} for {filtername}{obs_token}: "
                      f"more than one observation of this field images this "
                      f"filter, and an untokened record body carries no "
                      f"observation identity, so it may be the other one's "
                      f"(issue #281).  Re-run m2 to write a tokened record.",
                      flush=True)
                # BREAK, not `return None`.  Refusing the per-filter legacy
                # record says nothing about this run's OWN `_all` record, and
                # returning here let a legacy untokened file on disk hide a
                # perfectly good tokened mixed-filter one -- failing closed
                # against the wrong file.
                break
            print(f"astrom checkpoint: no tokened m2 record for "
                  f"{filtername}{obs_token}; falling back to the untokened "
                  f"{os.path.basename(_p)}.  Only one observation of this "
                  f"field images this filter, so it is unambiguous.",
                  flush=True)
        return _p
    # `exact` is named only for the message below.  It is NOT re-checked: the
    # loop above already tried it as its first iteration and would have
    # returned it, so an `if os.path.exists(exact): return exact` here is
    # unreachable -- verified by replacing it with `raise AssertionError`.
    exact = os.path.join(record_dir,
                         f"{_record_name('m2', filtername, obs_token)}_latest.json")
    # The writer keys the mixed-filter record with the token too, so the
    # reader must look for it there or a tokened run can never find it.
    allpath = os.path.join(
        record_dir, f"{_record_name('m2', None, obs_token)}_latest.json")
    if not os.path.exists(allpath):
        allpath = os.path.join(
            record_dir, f"{_record_name('m2', None)}_latest.json")
        # The SAME refusal as the per-filter branch above, which was missing
        # here.  `run_astrometry_checkpoint.py`'s `--filter` defaults to None,
        # so ONE filterless invocation creates an untokened `_all` record that
        # every observation of the field would then read as its own -- the
        # per-filter gate closed while the `_all` door stood open.  A `None`
        # filtername cannot be tested for ambiguity at all, so it fails closed.
        if obs_token and os.path.exists(allpath) and (
                filtername is None
                or _filter_is_obs_ambiguous(record_dir, filtername)):
            print(f"astrom checkpoint: REFUSING the untokened mixed-filter m2 "
                  f"record {os.path.basename(allpath)} for "
                  f"{filtername}{obs_token}: it carries no observation "
                  f"identity, and more than one observation of this field "
                  f"images this filter (issue #281).  Re-run m2 to write a "
                  f"tokened record.", flush=True)
            return None
    if filtername and os.path.exists(allpath):
        print(f"astrom checkpoint: no m2 baseline for filter {filtername!r} at "
              f"{os.path.basename(exact)}; falling back to "
              f"{os.path.basename(allpath)} (the m2 record was written for a None "
              f"filtername argument -- a mixed-filter run)", flush=True)
        return allpath
    return None


def _visit_entry_matches(v, visit, filtername):
    """Does a record's per-(visit, filter) entry match this reader's request?

    Match on visit AND on ``filtername`` when the entry carries one.  An ``_all``
    (mixed-filter) m2 record holds a SEPARATE entry per filter for the same visit
    (``run_visit_checkpoint`` groups by ``(visit, filter)`` and stamps each entry
    with ``filtername``), so a bare visit match would hand filter X's reader
    filter Y's numbers -- the alphabetically-first entry for that visit.  Legacy
    entries with no ``filtername`` field fall back to visit-only matching, which
    is the pre-existing behaviour for a per-filter record (all its entries are the
    requested filter anyway).
    """
    if str(v.get("visit")) != str(visit):
        return False
    vf = v.get("filtername")
    return vf is None or str(vf) == str(filtername)


def _m2_reference_tie_baseline(record_dir, filtername, visit, obs_token=""):
    """(dra_mas, ddec_mas) of the m2-frozen consensus->reference tie for this
    (filter, visit), from the latest m2 record; None when unavailable.

    Reads the REPORTED bulk (``reference_tie['dra_mas']/['ddec_mas']``) -- the
    SAME quantity the frozen-stage (m3+) delta gate compares against
    (``ref_tie['dra_mas']``).  That reported bulk is the same-star refined offset
    when available; comparing the current same-star tie against ``vs_full`` (the
    histogram check A) instead would compute a spurious ~several-mas "movement"
    equal to the histogram-vs-same-star method difference -- a FALSE regression at
    every frozen stage (observed: brick F182M m3 "MOVED 5.86 mas", m2 vs_full
    (+6.70,-7.54) [histogram] vs m3 same-star (+1.11,-5.77), 2026-07-19).  Falls
    back to ``vs_full`` only for legacy records that predate the reported-bulk
    field.

    Returns ``(None, reason)``-style information via the second element of the
    tuple: ``(baseline, m2_rejected)``.  ``m2_rejected`` is True when m2 measured
    a tie but REFUSED it (``apply_ok`` False -- no coherent dense peak, a gross
    sparse-Gaia split, or a failed per-tile/same-star gate).  A refused tie is a
    rejected measurement, not a freeze point: nothing was applied, so there is no
    frozen value for a later stage to have moved away from.  Reading it as a
    baseline turns an IMPROVEMENT into a regression -- w51 F140M (2026-08-02): m2
    rejected a 7827 mas swept-histogram peak (``apply_ok=False``,
    ``per_tile clean=False``, ``swept=True``) and said so in ``unverified``; m3
    then measured a clean 32 mas SAME-STAR tie (``apply_ok=True``,
    ``swept=False``) and raised "consensus->reference MOVED 7794.98 mas since the
    m2 freeze", blocking the field because the measurement got better.
    """
    path = _m2_record_path(record_dir, filtername, obs_token)
    if path is None:
        return None, False
    with open(path) as fh:
        rec = json.load(fh)
    for v in rec.get("visits", []):
        if not _visit_entry_matches(v, visit, filtername):
            continue
        rt = v.get("reference_tie") or {}
        rejected = rt.get("apply_ok") is False
        dra, ddec = rt.get("dra_mas"), rt.get("ddec_mas")
        if rejected:
            # A REFUSED tie is still a MEASUREMENT.  Hand the numbers back with
            # the rejected flag so the caller can compare against them and demote
            # only on failure -- discarding them throws away a stability result
            # that exists and passes.  sgra F212N: m2 refused a 48.49 mas tie
            # (independent checks disagreed) and m3 lands 0.41 mas away, which is
            # the strongest evidence the solution did not move; an earlier
            # revision of this function returned None here and turned that
            # verified PASS into UNVERIFIED.
            if dra is not None and ddec is not None \
                    and np.isfinite(dra) and np.isfinite(ddec):
                return (float(dra), float(ddec)), True
            return None, True
        if dra is not None and ddec is not None \
                and np.isfinite(dra) and np.isfinite(ddec):
            return (float(dra), float(ddec)), False
        vf = rt.get("vs_full") or {}   # legacy record without the reported bulk
        if "dra" in vf and "ddec" in vf:
            return (float(vf["dra"]), float(vf["ddec"])), False
    return None, False


# An m2 per-exposure entry that is not a freeze point, and WHY -- plus whether
# that refusal is itself evidence of a problem.  The two are different questions
# and _checkpoint_passed already draws exactly this line (#312):
#
#   COULD NOT MEASURE -- m2 got no tie it could certify, so the number in the
#     record measures nothing.  Nothing is being ignored; non-blocking.
#   MEASURED AND REFUSED -- m2 got a certified number and declined to ACT on it
#     (a #158 footprint alias, or a magnitude past the per-exposure write
#     bound).  A number exists and says this exposure may be misaligned; the
#     checkpoint cannot act on it, so it must not read as a pass.
M2Refusal = namedtuple("M2Refusal", "reason blocking")


def _m2_exposure_untrustworthy(entry, limit=None):
    """``M2Refusal`` for an m2 exposure entry that is NOT a freeze point, else
    ``None``.

    An m2 per-exposure record carries the measurement m2 made WHETHER OR NOT m2
    believed it.  The write path already knows the difference and says so in the
    record: ``ok`` False (``measure_offset`` did not certify the peak),
    ``unverified`` True (no measurable tie to the visit consensus -- the number
    is the wide-sweep DIAGNOSTIC, and the record's own message ends "recorded,
    NOT applied"), ``alias_suspect`` True (the #158/#624 module- or
    detector-antisymmetric footprint geometry), ``alias_rejected`` True (the
    #158 window-edge alias ``measure_offset`` itself threw out).  m2 emits no
    correction from any of those.

    The frozen-stage reader used to admit them anyway, on ``np.isfinite`` alone,
    and a refused diagnostic then became the value every later stage was
    compared against.  cloudc F182M o002 (2026-08-24): the four
    ('2', n, 'nrcb2', 'F182M', '06201') exposures landed alone in one
    parity half of ``build_visit_consensus``, had no true pairs with the
    opposite half, and swept out to the footprint pair-density ridge at the
    search-window edge -- 9.86" at a 10" window, 29.50" at 30", 58.23" at 60",
    i.e. 0.97-0.99 of the window every time.  m2 recorded ``ok=False``,
    ``alias_rejected=True``, ``window_consistent=False``, ``component=-1`` and
    corrected nothing; the frames themselves read 1-2.5 mas.  m3-m7 each then
    computed hypot(now - 9.8") and reported "MOVED 9858 mas since the m2
    freeze", five FAILED records that no later stage could ever clear
    (issue #626).

    Fields differ ONLY in the flag that fired, so test them all.  Legacy records
    predate these fields; ``is False``/``is True`` (not truthiness) keeps a
    missing flag meaning "not stated" -> admit, so an old clean baseline is not
    thrown away.  The magnitude bound catches the legacy records that carry no
    flags at all: a per-exposure vs-consensus offset is mas-scale by
    construction, and ``_assert_correction_magnitudes`` already refuses to WRITE
    one past ``MAX_CORRECTION_ARCSEC``, so a baseline past it is a value m2
    could not have acted on either.

    ``blocking`` separates the two kinds of refusal (see ``M2Refusal`` and
    ``_checkpoint_passed``).  Dropping a MEASURED-AND-REFUSED entry into the
    non-blocking bucket would rebuild #312 one level down: w51's July F444W
    record holds 16 certified ``ok=True`` entries at ~29", and cloudc F410M
    holds 16 at ~734 mas with contrast 4010-4152 -- the visit whose 8 exposures
    really do drizzle 4.06" out of place.  Those must reach
    ``unverified_blocking``, not be waved through as "could not measure".
    ``alias_suspect`` implies ``ok`` True by construction
    (``detect_module_antisymmetry`` skips any exposure whose tie is not ``ok``),
    so it is a certified number m2 declined to apply.
    """
    if limit is None:
        # Read once per record at the call site in the ordinary path; the
        # default keeps the function callable on a single entry.
        limit = _positive_env_float("ASTROM_MAX_CORRECTION_ARCSEC",
                                    MAX_CORRECTION_ARCSEC)
    reasons, blocking = [], False
    if entry.get("unverified") is True:
        reasons.append("m2 found no measurable tie to the visit consensus for "
                       "this exposure and recorded a wide-sweep diagnostic it "
                       "did not apply")
    if entry.get("alias_rejected") is True:
        reasons.append("measure_offset threw this exposure's peak out as a "
                       "window-edge footprint alias, not a tie (issue #158)")
    if entry.get("ok") is False:
        reasons.append("m2 did not certify this exposure's tie (ok=False)")
    if entry.get("alias_suspect") is True:
        # MEASURED AND REFUSED: the peak WAS certified; m2 declined to apply it
        # because the per-module/per-detector pattern is footprint geometry.
        # m2 files this in `unverified_blocking` at the visit level, so the
        # frozen-stage mirror of it blocks too.
        reasons.append("m2 measured this exposure's tie and refused to apply "
                       "it as module-/detector-ANTISYMMETRIC footprint "
                       "geometry (issues #158, #624) -- a measured refusal, "
                       "not an absent measurement")
        blocking = True
    dra, ddec = entry.get("dra"), entry.get("ddec")
    if dra is not None and ddec is not None \
            and np.isfinite(dra) and np.isfinite(ddec) \
            and max(abs(float(dra)), abs(float(ddec))) / 1000.0 > limit:
        # max(|dra|,|ddec|), matching _assert_correction_magnitudes' per-axis
        # test, so this reads the baseline by the same rule that would have
        # refused to write it (the issue-#626 triage quoted the hypot).
        reasons.append(
            f"the m2 baseline for this exposure is "
            f"({float(dra):+.0f},{float(ddec):+.0f}) mas, outside the "
            f"{limit * 1000.0:.0f} mas per-exposure bound m2 itself applies "
            f"when WRITING a correction, so it is not a freeze point")
        if entry.get("ok") is not False:
            # A GROSS number m2 certified and could not write is the loudest
            # evidence of misalignment there is; it blocks (#312).  A gross
            # number m2 did not certify measures nothing and does not.
            blocking = True
    # Report EVERY mechanism that fired, not the first: cloudc's exposures trip
    # three at once, and reading only "ok=False" says nothing about why.
    if not reasons:
        return None
    return M2Refusal("; ".join(reasons), blocking)


def _m2_exposure_baseline(record_dir, filtername, visit, obs_token=""):
    """``(baselines, untrustworthy)`` for this (filter, visit) from the latest
    m2 record.

    ``baselines`` maps exposure-key tuple -> (dra_mas, ddec_mas) of the m2
    per-exposure vs-consensus offset, for the entries m2 CERTIFIED.
    ``untrustworthy`` maps the remaining keys -> the ``M2Refusal``
    ``_m2_exposure_untrustworthy`` gave, so the frozen stage can say which
    mechanism applied rather than reporting the exposure as simply absent, and
    can tell a refusal that measured nothing from one that measured a number m2
    would not act on.  Both are empty when no m2 record is available.

    The frozen-stage per-exposure gate is a MOVEMENT check (mirror of
    ``_m2_reference_tie_baseline`` for the consensus->reference tie): an exposure
    fails only when its vs-consensus offset MOVED since the m2 freeze, not when
    its absolute vs-consensus offset merely exceeds ``EXPOSURE_CONSENSUS_TOL_MAS``.
    That absolute magnitude is intrinsic per-exposure centroid scatter -- already
    present and tolerated at the m2 (correcting) stage -- so re-checking it
    absolutely at every frozen stage re-trips on noise that never moved (observed:
    brick F115W m3, 14 exposures 2.0-3.0 mas off consensus reading the SAME
    2.0-3.3 mas at m2; the bluest/sparsest filter's intrinsic scatter sits in the
    dead-zone between the m2 correction floor (4 mas) and this 2 mas tol, so it
    could NEVER pass a frozen stage, 2026-07-20).

    A movement check needs a value m2 STOOD BEHIND, which is what
    ``_m2_exposure_untrustworthy`` decides.  ``_m2_reference_tie_baseline``
    already carries that CONCEPT for the consensus->reference tie
    (``apply_ok`` False -> ``m2_rejected``), and this is its per-exposure
    counterpart -- but not a line-for-line mirror, deliberately.  The sibling
    KEEPS the refused number, compares against it anyway and prints STABLE when
    the delta is small ("two measurements of the same quantity agreeing is
    evidence either way").  It can: the tie is ONE number per visit, so an
    agreement is informative.  Here the refused numbers are the wide-sweep
    window-edge ridge, which reproduces exactly because it is set by the
    FOOTPRINT, not the sky -- cloudc's four exposures agree with each other to
    <2 mas at 9.858" and are all equally wrong.  Agreement with that is not
    evidence, so the value is dropped rather than compared.
    """
    out, refused = {}, {}
    path = _m2_record_path(record_dir, filtername, obs_token)
    if path is None:
        return out, refused
    limit = _positive_env_float("ASTROM_MAX_CORRECTION_ARCSEC",
                                MAX_CORRECTION_ARCSEC)
    with open(path) as fh:
        rec = json.load(fh)
    for v in rec.get("visits", []):
        if not _visit_entry_matches(v, visit, filtername):
            continue
        for e in v.get("exposures", []) or []:
            key = tuple(e.get("key", []) or [])
            dra, ddec = e.get("dra"), e.get("ddec")
            if not (key and dra is not None and ddec is not None
                    and np.isfinite(dra) and np.isfinite(ddec)):
                continue
            refusal = _m2_exposure_untrustworthy(e, limit=limit)
            if refusal is None:
                out[key] = (float(dra), float(ddec))
            else:
                refused[key] = refusal
    # A key can reach both maps if two matching visit entries carry it (a
    # duplicate-exposure record).  A certified entry wins: the consumer looks in
    # `out` first, and a key in both would otherwise be reported as refused in
    # the record's text while being gated as a real baseline.  State it here
    # rather than leave it to lookup order.
    for key in out:
        refused.pop(key, None)
    return out, refused


def _m2_skipped_exposures(record_dir, filtername, visit, obs_token=""):
    """Set of exposure-key tuples m2 DELIBERATELY left out of its consensus.

    ``build_visit_consensus`` drops an exposure with too few reliable stars and
    records it in ``consensus['skipped']``.  Such an exposure never received a
    frozen solution, so at a frozen stage it has no ``_m2_exposure_baseline``
    entry -- indistinguishable, from the baseline map alone, from a frame that
    appeared out of nowhere after the freeze.  The two need opposite verdicts:
    an unexplained new frame is a REGRESSION (the solution was supposed to be
    frozen), while an m2-skipped one is a known, recorded exclusion whose first
    measurement happens at m3 and therefore cannot have "moved" since m2.

    Observed on arches F212N (2026-08-02): a snowball storm in exposure 4 (JUMP_DET
    1.2% -> 7.6%, 261 blobs >100 px vs 9) cut its source count ~31% on all eight
    detectors, so m2 skipped all eight; m3 then measured them 12-18 mas off the
    consensus and raised ``AstrometryRegressionError``, killing the m4-m8 chain
    over a data-quality defect m2 had already found, reported, and worked around.
    """
    path = _m2_record_path(record_dir, filtername, obs_token)
    if path is None:
        return set()
    with open(path) as fh:
        rec = json.load(fh)
    out = set()
    for v in rec.get("visits", []):
        if not _visit_entry_matches(v, visit, filtername):
            continue
        cons = v.get("consensus") or {}
        for key in cons.get("skipped", []) or []:
            out.add(tuple(key))
    return out


def reference_filter_tie_settled(record_dir, ref_filter, obs_token=""):
    """Whether ``ref_filter``'s own m2 tie to VIRAC2 is SETTLED enough for
    another filter to tie through its JWST consensus catalog instead of
    VIRAC2 directly (``alignment_config.tie_through_reference_filter``, see
    ``resolve_tie_reference``).

    SETTLED means all of:

    * a latest m2 record exists for (``ref_filter``, ``obs_token``);
    * that record names a ``consensus_catalog`` file that exists on disk;
    * the record ``passed``, or it did not and carries a USED
      ``gate_override`` (a deliberate, justified override is a settled verdict
      too — see ``record_gate_override``);
    * that pass applied NO consensus->reference bulk correction (a pass that
      just corrected ``ref_filter``'s own frame means the frame moved THIS
      run; ``fix_alignment`` regenerates from ``_cal`` before the corrected
      table takes effect, so the consensus catalog on disk may still be the
      PRE-correction one — see ASTROMETRY_WCS_CORRECTION_FLOW.md);
    * the consensus catalog is not older than the record by more than
      ``REFERENCE_FILTER_STALENESS_SLACK_SEC`` (catches a record whose own
      ``consensus_catalog`` write failed this pass and fell back to reading a
      leftover file from an earlier, unrelated pass).

    Returns ``(settled, reason, record)``.  ``reason`` is human-readable and
    always set when ``settled`` is False.  ``record`` is the parsed m2 JSON
    when one was found (even an unsettled one), else None, so a caller that
    raises can quote what it read.
    """
    path = _m2_record_path(record_dir, ref_filter, obs_token) if record_dir else None
    if not path or not os.path.exists(path):
        return False, (f"no m2 record for reference filter {ref_filter!r} "
                       f"(obs_token={obs_token!r}) under {record_dir!r} -- its "
                       f"own tie to VIRAC2 must run and settle before another "
                       f"filter can tie through its consensus catalog"), None
    with open(path) as fh:
        record = json.load(fh)
    consensus_fits = record.get("consensus_catalog")
    if not consensus_fits or not os.path.exists(consensus_fits):
        return False, (f"{ref_filter}'s latest m2 record ({path}) names no "
                       f"usable consensus catalog ({consensus_fits!r})"), record
    if not record.get("passed", False):
        override = record.get("gate_override")
        if not (isinstance(override, dict) and override.get("used")):
            return False, (f"{ref_filter}'s latest m2 record ({path}) did not "
                           f"pass and carries no used gate override -- its "
                           f"frame is not settled"), record
    applied_ref_correction = any(
        REFERENCE_TIE_SOURCE_SUFFIX in str(c.get("source", ""))
        for c in record.get("corrections", []) or [])
    if applied_ref_correction:
        return False, (f"{ref_filter}'s latest m2 record ({path}) APPLIED a "
                       f"consensus->reference bulk correction in this pass -- "
                       f"its frame just moved.  Regenerate {ref_filter} from "
                       f"_cal with the corrected offsets table and re-run its "
                       f"m2 checkpoint before another filter ties through its "
                       f"consensus"), record
    try:
        record_ts = datetime.fromisoformat(
            str(record.get("date", "")).replace("Z", "+00:00")).timestamp()
    except ValueError:
        record_ts = None
    if record_ts is not None:
        try:
            consensus_mtime = os.path.getmtime(consensus_fits)
        except OSError:
            consensus_mtime = None
        if (consensus_mtime is not None
                and consensus_mtime < record_ts - REFERENCE_FILTER_STALENESS_SLACK_SEC):
            return False, (f"{ref_filter}'s consensus catalog {consensus_fits} "
                           f"is more than {REFERENCE_FILTER_STALENESS_SLACK_SEC:.0f} s "
                           f"OLDER than its own m2 record {path} -- it was not "
                           f"written by this pass and may not reflect the "
                           f"recorded verdict"), record
    return True, "", record


def _is_miri_filtername(filtername):
    """True for a MIRI imaging filter name (F560W..F2550W).  NIRCam's
    longest is F480M, so a pivot of >= 5 um in the name is MIRI."""
    m = re.match(r"^F(\d{3,4})", str(filtername).upper())
    return bool(m) and int(m.group(1)) >= 500


def resolve_tie_reference(refcat, basepath, proposal_id, field, filtername,
                          obs_token="", record_dir=None):
    """The reference dict ``run_visit_checkpoint`` should tie ``filtername``
    to, for (``proposal_id``, ``field``).

    Byte-for-byte ``refcat`` (the field's VIRAC2/Gaia reference, or None)
    UNLESS ``alignment_config.resolve(proposal_id, field)`` sets
    ``tie_through_reference_filter`` AND ``filtername`` is not that field's
    ``reference_filter`` — in which case the DENSE reference becomes the
    reference filter's own JWST consensus catalog for this same
    ``obs_token`` (dense, already VIRAC2-framed).  The reference filter
    itself is never redirected: it always ties straight to VIRAC2, and its
    consensus catalog is what every OTHER filter of an opted-in field ties to
    (see CLAUDE.md's GC rule: Gaia is the FRAME, VIRAC2 is the reference
    CATALOG, never a blocker).

    Motivating failure (alignment_config.py, 10678 notes): each band used to
    tie to VIRAC2 independently, so a tile where one band's tie was refused
    left the bands apart on the same sky (o063: F212N refused, F480M applied
    its own VIRAC2 bulk, 226 mas apart).  Tying F480M through F212N's
    consensus instead means the two bands agree whether or not F212N's own
    VIRAC2 tie was itself applied.

    Never falls back to ``refcat`` silently when a field is opted in but the
    reference filter's tie has not settled: raises
    ``ReferenceFilterNotSettledError`` (see ``reference_filter_tie_settled``).

    Returns ``refcat`` UNCHANGED (same object) when there is nothing to
    substitute (field not opted in, ``refcat`` is None, or ``filtername`` IS
    the reference filter).  Otherwise returns a NEW dict carrying the
    reference filter's consensus in ``all``/``dense``, the original
    ``refcat``'s Gaia-sparse subset in ``sparse``, and provenance in
    ``reference_kind='jwst_consensus'``, ``reference_filter``,
    ``reference_path``, ``reference_record_date`` and
    ``reference_record_passed`` — read back by ``run_visit_checkpoint`` to
    stamp this filter's ``reference_tie`` record and its offsets-table
    ``prov_source``.
    """
    from jwst_gc_pipeline.reduction import alignment_config as _alignment_config
    if refcat is None:
        return None
    cfg = _alignment_config.resolve(
        proposal_id, field,
        instrument='miri' if _is_miri_filtername(filtername) else None)
    if cfg is None or not cfg.tie_through_reference_filter or not cfg.reference_filter:
        return refcat
    if _is_miri_filtername(filtername):
        # MIRI keeps its own path (FieldAlignment.inherit_bulk for 10678's
        # F770W parallels, #956): its frames are not in the NIRCam reference
        # filter's visit consensus, and the opt-in covers the NIRCam bands
        # only (o063: F212N vs F480M).
        return refcat
    ref_filter = cfg.reference_filter
    if str(filtername).upper() == str(ref_filter).upper():
        return refcat
    record_dir = record_dir or (os.path.join(basepath, "astrometry_checkpoints")
                                if basepath else None)
    settled, reason, ref_record = reference_filter_tie_settled(
        record_dir, ref_filter, obs_token)
    if not settled:
        raise ReferenceFilterNotSettledError(
            f"{field or proposal_id} (obs_token={obs_token!r}) ties "
            f"{filtername} through {ref_filter}'s JWST consensus catalog "
            f"(alignment_config.tie_through_reference_filter=True), but "
            f"{reason}.")
    (cons_coords, _cons_mag, cons_path,
     _n_visits) = _m2_consensus_catalog(record_dir, basepath, ref_filter, obs_token)
    if cons_coords is None or not len(cons_coords):
        raise ReferenceFilterNotSettledError(
            f"{field or proposal_id}: {ref_filter}'s m2 record names consensus "
            f"catalog {cons_path!r}, but it could not be read back as a "
            f"non-empty star list, so {filtername} cannot tie through it.")
    return dict(
        all=cons_coords,
        # Gross cross-check ONLY (CLAUDE.md GC rule: Gaia is the frame, never
        # the catalog, and never blocks a coherent tie).  Keep the ORIGINAL
        # VIRAC2 refcat's Gaia-sparse subset so check C still runs its
        # ~100 mas gross gate; substituting the consensus catalog here too
        # would compare the tie against itself.
        sparse=refcat.get("sparse"),
        # No flux-matched residual (check E) against a heterogeneous JWST
        # instrumental-mag scale: `mag=None` disables it outright.
        # Belt-and-suspenders — check E is already gated on the FILTER's own
        # wavelength overlapping VIRAC2's Ks band, which F480M/F770W never
        # do regardless of which reference is used.
        mag=None,
        # Dense: the reference filter's consensus is thousands of stars, so
        # the same-star region-map refinement (check A') engages exactly as
        # it would against VIRAC2.
        dense=True,
        sigma_pred_mas=None,
        table=None,
        reference_kind=REFERENCE_KIND_JWST_CONSENSUS,
        reference_filter=ref_filter,
        reference_path=cons_path,
        reference_record_date=(ref_record or {}).get("date"),
        reference_record_passed=(ref_record or {}).get("passed"),
    )


def attach_bulk_prior(refcat, proposal_id, field, filtername):
    """``refcat`` carrying this filter's hand-recorded bulk prior, if any.

    Byte-for-byte ``refcat`` (the same object) unless
    ``alignment_config.resolve(proposal_id, field).bulk_prior_mas`` has an entry
    for ``filtername``, so a field without one is untouched.  Otherwise a copy
    with ``bulk_prior`` = ``dict(dra_mas, ddec_mas, source, coherence=[...])``,
    where ``coherence`` lists the OTHER filters' entries of the same field:
    ``measure_reference_tie`` requires the prior-seeded tie to agree with them
    and with the prior itself (issue #819).  A malformed entry (``None``, a
    non-numeric or non-finite value, beyond 100 mas of zero) raises one
    ``ValueError`` here.  ``run_visit_checkpoint`` hands the prior to the tie
    only at a correcting stage; a frozen stage measures a corrected frame, where
    the histogram verifies the tie and a prior would be unused anyway.
    """
    from jwst_gc_pipeline.reduction import alignment_config as _alignment_config
    if refcat is None:
        return None
    cfg = _alignment_config.resolve(
        proposal_id, field,
        instrument='miri' if _is_miri_filtername(filtername) else None)
    priors = {str(k).upper(): v for k, v in (cfg.bulk_prior_mas.items()
                                             if cfg is not None else ())}
    if str(filtername).upper() not in priors:
        return refcat
    mine = priors[str(filtername).upper()]

    def _entry(label, value):
        # One clear ValueError for a malformed config entry (None, a short
        # tuple, a string), naming the filter.
        try:
            dra, ddec = value
        except (TypeError, ValueError):
            raise ValueError(
                f"alignment_config.bulk_prior_mas[{label}] must be a "
                f"(dra_mas, ddec_mas) pair, got {value!r}") from None
        return dict(label=label, dra_mas=dra, ddec_mas=ddec)

    me = str(filtername).upper()
    out = dict(refcat)
    mine = _entry(me, mine)
    out["bulk_prior"] = dict(
        dra_mas=mine["dra_mas"], ddec_mas=mine["ddec_mas"],
        source=f"alignment_config.bulk_prior_mas[{me}]",
        coherence=[_entry(k, v) for k, v in sorted(priors.items()) if k != me])
    validate_bulk_prior(out["bulk_prior"])
    return out


def roman_tie_reference_requested():
    """True when ``ASTROM_REFERENCE=roman_tie``; False when unset or empty.

    Any other value raises: a misspelt opt-in must not fall back to VIRAC2
    silently, since a VIRAC2 tie of a ROMTIE frame asks for an offsets-table
    correction that cannot move it.
    """
    val = os.environ.get(ASTROM_REFERENCE_ENV, '').strip()
    if not val:
        return False
    if val == REFERENCE_KIND_ROMAN_TIE:
        return True
    raise ValueError(f"{ASTROM_REFERENCE_ENV}={val!r}: the only accepted value is "
                     f"{REFERENCE_KIND_ROMAN_TIE!r} (unset = the field's default reference)")


def load_roman_tie_reference(basepath, filtername, sparse_refcat=None):
    """The reference catalog the field's Roman frame tie was measured against.

    ROMTIE frames (``reduction.roman_tie_wcs``) carry a per-frame 6-parameter
    map fitted to a dense list (Roman F213, or a Gaia-tied substitute where
    Roman has no stars).  Their WCS is final: an offsets-table row cannot move
    them, so the checkpoint has to measure them against THAT list.  The list
    is named by the tie table the frames were tied from (the same
    ``resolve_table_path`` ``fix_alignment`` reads): ``reference`` (path),
    ``reference_sha1`` and ``ref_mag_range`` in its meta.  The file must still
    hash to the recorded sha1, so a list edited in place after the tie is
    refused instead of checked against.  Both parities are used, whatever
    ``ref_parity`` the tie used.

    Returns a ``load_reference_catalog``-shaped dict: ``all`` = the list
    (DENSE: check A's histogram and the same-star region map run against it),
    ``sparse`` = the Gaia rows of ``sparse_refcat`` (the field's VIRAC2
    refcat) when given -- the independent sparse cross-check -- else the list
    itself, ``mag`` None (the list's magnitudes are not on the JWST system, so
    the flux-matched check E is skipped), plus ``reference_kind`` =
    ``REFERENCE_KIND_ROMAN_TIE`` and the provenance keys.
    """
    from astropy.coordinates import SkyCoord
    from jwst_gc_pipeline.astrometry.roman_frame_tie import file_sha1, read_reference
    from jwst_gc_pipeline.reduction.roman_tie_wcs import resolve_table_path

    table_path = resolve_table_path(basepath, filtername)
    if not os.path.exists(table_path):
        raise FileNotFoundError(
            f"{ASTROM_REFERENCE_ENV}={REFERENCE_KIND_ROMAN_TIE} but there is no Roman "
            f"tie table for {filtername}: {table_path}")
    meta = Table.read(table_path, format='ascii.ecsv').meta
    ref_path, want = meta.get('reference'), meta.get('reference_sha1')
    mag_range = meta.get('ref_mag_range')
    if not ref_path or not want or mag_range is None:
        raise ValueError(
            f"{table_path}: the table meta does not name its reference "
            f"(reference={ref_path!r}, reference_sha1={want!r}, ref_mag_range={mag_range!r}); "
            f"tables written before the sha1 was recorded cannot be checked against -- "
            f"re-measure with roman_frame_tie --wcs-table")
    got = file_sha1(ref_path)
    if got != want:
        raise ValueError(f"{ref_path}: sha1 {got} != {want} recorded in {table_path} -- the "
                         f"reference changed after the frames were tied")
    lo, hi = (float(v) for v in mag_range)
    ref = read_reference(ref_path, lo, hi, parity=None)
    coords = SkyCoord(ref['ra'], ref['dec'], unit='deg')
    if sparse_refcat is not None and sparse_refcat.get('sparse') is not None:
        sparse, sparse_source = sparse_refcat['sparse'], 'gaia rows of the field refcat'
    else:
        sparse, sparse_source = coords, 'the Roman-tie reference itself'
    return dict(all=coords, sparse=sparse, mag=None, table=None, dense=True,
                sigma_pred_mas=None, reference_kind=REFERENCE_KIND_ROMAN_TIE,
                reference_path=os.path.abspath(ref_path), reference_sha1=got,
                reference_table=os.path.abspath(table_path), ref_mag_range=[lo, hi],
                sparse_source=sparse_source)


def _onsky_mas(c, key):
    """``c[key]`` as a float, NaN when absent or None (for messages and the floor test)."""
    v = c.get(key)
    return float("nan") if v is None else float(v)


def roman_tie_correction_actionable(c, floor_mas):
    """Is this m2 correction on ROMTIE frames a failure (True) or a sub-floor residual (False)?

    The visit-consensus tie to the reference (``REFERENCE_TIE_SOURCE_SUFFIX`` in its
    ``source``) is always actionable, as in cataloging's ``_floor_actionable_corrections``.
    A per-exposure residual is actionable at ``hypot(dra, ddec) >= floor_mas``, and also
    when that magnitude is not finite or not readable: an unreadable value must not pass
    by being floored.
    """
    if REFERENCE_TIE_SOURCE_SUFFIX in str(c.get("source", "")):
        return True
    mag = np.hypot(_onsky_mas(c, "dra_onsky_mas"), _onsky_mas(c, "ddec_onsky_mas"))
    return not (mag < floor_mas)


def roman_tie_frame_problems(catalog_paths, roman_ref):
    """Frames of these per-frame catalogues that do not carry the tie being checked.

    ``roman_ref``: a ``load_roman_tie_reference`` dict.  The checkpoint
    measures ROMTIE frames against the list named by the tie table it resolves
    NOW; that is only a check of the frames if they were tied from that same
    table and list.  Each frame (the catalogue's ``FILENAME``) must either
    carry ``ROMTIEID`` = its row's id in that table and ``ROMTIREF`` = the
    list's sha1, or have no row because the measurement refused it (table meta
    ``refused``; it keeps the offsets-table frame).  Returns a list of problem
    strings, empty when every frame is consistent.
    """
    from astropy.io import fits
    from jwst_gc_pipeline.reduction.roman_tie_wcs import (
        MARKER, _refused_keys, frame_key, read_table, row_id)

    t = read_table(roman_ref['reference_table'])
    rows = {str(r['frame']): row_id(r) for r in t}
    refused = _refused_keys(t)
    want_sha = str(roman_ref['reference_sha1'])[:40]
    problems, seen = [], set()
    for p in sorted(catalog_paths):
        crf = fits.getheader(p, 1).get('FILENAME')
        if not crf:
            problems.append(f"{os.path.basename(p)}: no FILENAME header, frame tie not verifiable")
            continue
        if crf in seen:
            continue
        seen.add(crf)
        if not os.path.exists(crf):
            problems.append(f"{os.path.basename(p)}: frame {crf} not found, frame tie not verifiable")
            continue
        key = frame_key(crf)
        h = fits.getheader(crf, ('SCI', 1))
        if key not in rows:
            if h.get(MARKER):
                problems.append(f"{key}: carries Roman tie {h.get('ROMTIEID')} but "
                                f"{roman_ref['reference_table']} has no row for it")
            elif key not in refused:
                problems.append(f"{key}: no Roman tie and no row in {roman_ref['reference_table']} "
                                f"(and not refused there)")
            continue
        if not h.get(MARKER):
            problems.append(f"{key}: has a row in {roman_ref['reference_table']} but the frame "
                            f"carries no Roman tie (was ROMAN_FRAME_TIE=1 set at reduction?)")
        elif h.get('ROMTIEID') != rows[key]:
            problems.append(f"{key}: carries Roman tie {h.get('ROMTIEID')}, the table row is {rows[key]}")
        elif h.get('ROMTIREF') != want_sha:
            problems.append(f"{key}: tied against reference sha1 {h.get('ROMTIREF')}, "
                            f"checkpoint reference is {want_sha}")
    return problems


def _m2_reference_identity(record_dir, filtername, visit, obs_token=""):
    """(reference_kind, reference_sha1) of this visit's m2 reference tie, or None
    without an m2 record / tie.  A record that predates ``reference_kind`` is
    VIRAC2, the only reference it could have used."""
    path = _m2_record_path(record_dir, filtername, obs_token)
    if path is None:
        return None
    with open(path) as fh:
        rec = json.load(fh)
    for v in rec.get("visits", []):
        if _visit_entry_matches(v, visit, filtername):
            rt = v.get("reference_tie")
            if not rt:
                return None
            return (rt.get("reference_kind", REFERENCE_KIND_VIRAC2),
                    rt.get("reference_sha1"))
    return None


def roman_tie_reference_mismatch(m2_identity, ref_tie):
    """Why a frozen stage may NOT compare its tie with m2's, or None.

    Only when either side is the Roman-tie reference: a VIRAC2 tie and a Roman
    tie of the same frames differ by the frame offset between the two lists
    (1-3 mas over the Treasury), which the stability gate would read as
    movement; and two Roman ties against lists with different sha1s compare
    two different references.  Neither is a regression of the solution, and
    neither is a pass.
    """
    if m2_identity is None:
        return None
    kind = ref_tie.get("reference_kind", REFERENCE_KIND_VIRAC2)
    m2_kind, m2_sha1 = m2_identity
    if REFERENCE_KIND_ROMAN_TIE not in (kind, m2_kind):
        return None
    if kind != m2_kind:
        return (f"m2 tied this visit to {_REFERENCE_KIND_LABEL.get(m2_kind, m2_kind)} and this "
                f"stage to {_REFERENCE_KIND_LABEL.get(kind, kind)}: the two ties are not "
                f"comparable (set {ASTROM_REFERENCE_ENV} the same way for every stage)")
    if m2_sha1 != ref_tie.get("reference_sha1"):
        return (f"m2 and this stage tied to different Roman-tie reference files "
                f"(sha1 {m2_sha1} vs {ref_tie.get('reference_sha1')}): re-tie and re-run from m2")
    return None


def _m2_consensus_catalog(record_dir, basepath, filtername, obs_token=""):
    """(SkyCoord, magnitude array or None, path) of the m2 consensus catalog.

    The path comes from the m2 RECORD's own ``consensus_catalog`` field where it
    has one, not from recomputing the token.  Recomputing keyed the star list
    and the baseline differently: the consensus catalog is obs-tokenised while
    the checkpoint record was not, so on cloudef -- where ``obs_token`` returns
    '' for proposal 2092 and the o002/o005 m2 runs interleave into one record
    file -- an o002 run could restrict against o005's star list, 104 mas away,
    while comparing against a baseline written by either.  Reading the path the
    m2 run itself recorded ties the two to the same run for nothing.

    Returns ``(None, None, path)`` when the catalog is absent -- a field whose
    m2 predates the per-filter consensus catalog, or a filter m2 could not pool.
    The caller says so loudly and falls back: a missing baseline is not evidence
    the solution moved.

    The magnitudes come from the pooled catalog's ``refmag`` column.  They are
    passed to ``measure_reference_tie`` as ``consensus_mag``, which enables its
    flux-windowed residual (check E) and the magnitude split recorded alongside
    the comparison.  Check E is REPORTED and gates nothing -- it enters neither
    ``apply_ok`` nor ``dra_mas``/``ddec_mas`` -- so passing the magnitudes does
    not change the numbers being compared; it changes what an operator can see
    about them.  ``None`` when the column is absent (an older catalog).
    """
    from .consensus_catalog import consensus_path
    path = None
    # NB _m2_record_path grows an obs_token parameter in PR #306; this call
    # deliberately does not pass one so the two branches stay independent.
    rec_path = _m2_record_path(record_dir, filtername) if record_dir else None
    if rec_path:
        try:
            with open(rec_path) as fh:
                path = json.load(fh).get("consensus_catalog")
        except (OSError, ValueError) as ex:
            print(f"astrom checkpoint: could not read consensus_catalog from "
                  f"{rec_path} ({type(ex).__name__}: {ex})", flush=True)
    if not path and basepath:
        path = consensus_path(basepath, filtername, obs_token=obs_token)
    if not (filtername and path and os.path.exists(path)):
        return None, None, path, None
    try:
        tbl = Table.read(path)
    except (OSError, ValueError) as ex:
        print(f"astrom checkpoint: m2 consensus catalog {path} unreadable "
              f"({type(ex).__name__}: {ex}); same-star gate disabled", flush=True)
        return None, None, path, None
    if not len(tbl):
        return None, None, path, None
    coords = catalog_coords(tbl)
    finite = np.isfinite(coords.ra.deg) & np.isfinite(coords.dec.deg)
    if not finite.any():
        return None, None, path, None
    mag = None
    for col in ("refmag", "mag"):
        if col in tbl.colnames:
            mag = np.asarray(tbl[col], dtype=float)[finite]
            break
    # How many visits were POOLED into these positions.  The pooled catalog
    # averages each star's direction over its visits, so on a multi-visit field
    # its coordinates are not any one visit's -- see _survivor_baseline_tie.
    n_visits = tbl.meta.get("NVISITS")
    try:
        n_visits = int(n_visits) if n_visits is not None else None
    except (TypeError, ValueError):
        n_visits = None
    return coords[finite], mag, path, n_visits


def _spatial_gate_detail(tie):
    """Name the spatial check that ACTUALLY gated ``tie``, for a human.

    Since #610 a dense reference has TWO spatial estimators and
    ``measure_reference_tie`` chooses between them per tie, recording which in
    ``per_tile_source``.  A message that prints ``per_tile['clean']`` regardless
    can therefore report a gate as clean beside ``apply_ok=False`` -- the
    histogram grid passed, the region map blocked, and the investigator is
    pointed at the map that did not decide.  Every reporting site reads this
    helper so they cannot drift apart again.
    """
    tie = tie or {}
    if not tie.get("reference_dense", True):
        return (f"same-star refined={tie.get('same_star') is not None} "
                "[Gaia-only ref: per-tile map is noise, not gating]")
    if tie.get("per_tile_source") == "same-star-region":
        reg = tie.get("per_tile_same_star") or {}
        rm = tie.get("region_map") or {}
        tol = reg.get("tol_mas")
        tol_str = (f", tol={tol:.1f} mas [{reg.get('tol_source')}]"
                  if tol is not None and np.isfinite(tol) else "")
        # Cells whose coverage test the reference count made untestable
        # (issue #1191); named only when there are some, so records that
        # never needed the bound read as before.
        n_refb = reg.get("n_ref_bound_untestable") or 0
        refb_str = (f", {n_refb} too thin in the reference to test"
                    if n_refb else "")
        return (f"same-star region map clean={reg.get('clean')} "
                f"status={rm.get('status')} "
                f"({reg.get('n_cells')} cells, {reg.get('n_flagged')} flagged, "
                f"{reg.get('n_uncovered')} uncovered, "
                f"{reg.get('n_skipped')} unchecked{refb_str}{tol_str})")
    return f"per-tile histogram grid clean={(tie.get('per_tile') or {}).get('clean')}"


def _tie_signed_off(tie, label, info):
    """``True`` when ``measure_reference_tie`` stands behind ``tie``.

    A tie on this path can be REFUSED by its own estimator: the shared set is
    smaller than either input, which is the regime that loses the dense peak or
    falls back to a swept window.  Overturning a blocking failure with a
    measurement the measurer declined to sign is the mistake
    ``reduction/bulk_offset_step0.py`` names -- "measure_reference_tie did not
    sign off (apply_ok=False) on its measurement ... treating a close separation
    as a pass would defeat the check."
    """
    if not (np.isfinite(tie.get("dra_mas", np.nan))
            and np.isfinite(tie.get("ddec_mas", np.nan))):
        info["reason"] = f"the {label} re-measure returned a non-finite tie"
        return False
    if not tie.get("apply_ok"):
        info["reason"] = (
            f"the {label} re-measure did not sign off on itself "
            f"(apply_ok=False, cross-ref gross_ok="
            f"{tie.get('cross_reference_gross_ok')}, "
            f"{_spatial_gate_detail(tie)})")
        return False
    if tie.get("swept"):
        info["reason"] = (f"the {label} re-measure had to SWEEP the window "
                          f"(window {tie.get('window_arcsec')}\"), so its peak "
                          f"is not a small-tie measurement")
        return False
    return True


def _survivor_mag_split(mag, keep):
    """Median magnitude of the kept and the dropped stars, and the gap."""
    if mag is None:
        return None
    mag = np.asarray(mag, dtype=float)
    kept = mag[keep][np.isfinite(mag[keep])]
    dropped = mag[~keep][np.isfinite(mag[~keep])]
    if not len(kept) or not len(dropped):
        return None
    return dict(kept_median=float(np.median(kept)),
                dropped_median=float(np.median(dropped)),
                dropped_minus_kept=float(np.median(dropped) - np.median(kept)),
                n_dropped=int(len(dropped)))


def _survivor_baseline_tie(m2_coords, m2_mag, stage_coords, stage_mag, refcat,
                           filtername=None, context="", m2_n_visits=None):
    """Re-measure BOTH stages' consensus->reference ties over only the stars the
    two consensi have in common.

    The frozen-stage gate compares this stage's tie against the number m2
    recorded, and those two are measured over different star sets.  Issue #285
    restricts the later stage to m2's star LIST, but the recorded m2 baseline
    was measured over m2's FULL set, so the restriction is one-sided: the stars
    the later stage cannot re-detect drag the baseline and nothing else, and the
    difference is reported as astrometric MOVEMENT.  From the live sickle F335M
    records, m2 vs m5 (2026-08-16):

        m2 over its full 2964 stars    (-0.013, +0.014) mas
        m5 over its      2644 stars    (+0.457, +2.194) mas    raw delta 2.230
        both over the shared 2642      (-0.013, +1.764) mas -> delta 0.637

    so 1.75 mas of that 2.23 is the m2 baseline being dragged by 322 drop-outs
    rather than the solution moving.  Those are the numbers the ON-DISK records
    carry, and they were measured before the stage side was restricted too;
    with both sides restricted the same case reads 0.651.

    Restricting BOTH sides -- not only re-measuring m2 -- is what makes the
    comparison symmetric.  The stage's own tie is measured over its whole
    consensus, and that consensus equals m2's star list only while
    ``_restrict_to_same_stars`` succeeds on every exposure; it legitimately
    refuses (cloudef is the documented case), after which the stage set holds
    stars m2 never had and the one-sided asymmetry is back.

    Returns ``(result, info)``.  ``result`` is ``(m2_tie, stage_tie)`` over the
    shared stars, or ``None`` when the comparison could not be made; ``info``
    always carries the counts and the reason.
    """
    n_m2 = int(len(m2_coords)) if m2_coords is not None else 0
    n_stage = int(len(stage_coords)) if stage_coords is not None else 0
    info = dict(n_m2=n_m2, n_stage=n_stage, n_survivors=0,
                match_tol_mas=SURVIVOR_MATCH_TOL_MAS,
                min_stars=SURVIVOR_MIN_STARS,
                min_fraction=SURVIVOR_MIN_FRACTION,
                m2_n_visits=m2_n_visits, reason=None)
    if m2_n_visits is not None and m2_n_visits > 1:
        # The m2 side is the POOLED per-filter catalog, whose positions are each
        # star's direction AVERAGED over its visits; the stage side is ONE
        # visit's consensus.  Restricting to shared stars does not remove that,
        # because one side stays averaged -- and on a two-visit field the
        # substitution alone is most of the 2 mas budget with no real movement:
        # brick f115w_o004 pools to 1.678 mas from visit 1 and 1.911 from
        # visit 2; cloudc f187n_o002 to 1.444 and 1.793.  A 1.9 mas artefact
        # plus anything real crosses the line, and a -1.9 mas real shift is
        # cancelled.  Refuse rather than compare two different quantities; the
        # raw comparison then stands.  Fixing this needs m2 to record its
        # PER-VISIT consensus, which is a bigger change than this one.
        info["reason"] = (
            f"the m2 consensus catalog pools {m2_n_visits} visits, so its "
            f"positions are visit-averaged while this stage measures one "
            f"visit; differencing the two would report the pooling as "
            f"movement (brick F115W: 1.7-1.9 mas of it against a "
            f"{STAGE_STABILITY_TOL_MAS} mas budget)")
        return None, info
    if m2_coords is None or stage_coords is None:
        info["reason"] = "no m2 consensus catalog or no stage consensus"
        return None, info
    if n_m2 < SURVIVOR_MIN_STARS or n_stage < SURVIVOR_MIN_STARS:
        info["reason"] = (f"too few stars to re-measure (m2 {n_m2}, stage "
                          f"{n_stage}, need {SURVIVOR_MIN_STARS})")
        return None, info
    # This SELECTS the stars the two consensi have in common.  The pairing
    # yields a boolean mask; the ties below are the sanctioned estimator
    # (CLAUDE.md astrometry rule #1).  MUTUAL partners, via the same helper the
    # #285 restriction uses: in a crowded field a one-way match lets several
    # stage stars claim one m2 star, which would seat that m2 star in the shared
    # set for the wrong reason.
    radius = SURVIVOR_MATCH_TOL_MAS * u.mas
    m2_keep = _mutual_match_mask(m2_coords, stage_coords, radius)
    stage_keep = _mutual_match_mask(stage_coords, m2_coords, radius)
    n_shared = int(min(m2_keep.sum(), stage_keep.sum()))
    info["n_survivors"] = n_shared
    # max, not min.  With min, n_m2=90000 / n_stage=60 / n_shared=55 is
    # ACCEPTED -- a 55-star tie standing in for 0.06% of the m2 catalog, which
    # is the very case this floor's own comment cites.
    floor = max(SURVIVOR_MIN_STARS,
                int(SURVIVOR_MIN_FRACTION * max(n_m2, n_stage)))
    info["survivor_floor"] = floor
    if n_shared < floor:
        info["reason"] = (
            f"only {n_shared} of {n_m2} m2 / {n_stage} stage stars are shared "
            f"within {SURVIVOR_MATCH_TOL_MAS:.0f} mas -- below the floor of "
            f"{floor} ({SURVIVOR_MIN_STARS} absolute, "
            f"{SURVIVOR_MIN_FRACTION:.0%} of the smaller catalog).  A tie on "
            f"that intersection is not a statement about these two catalogs")
        return None, info
    # The magnitude distribution of what is kept against what is dropped.  The
    # intersection is a BIASED sample and the direction is not fixed: on sickle
    # the F335M drop-outs are ~1.1 mag fainter than the survivors and the F187N
    # drop-outs ~1.9 mag BRIGHTER (1.86 as this records it; an earlier note said
    # 2.2, measured a different way).  Recorded, never gated -- an operator
    # reading a pass needs to see which population produced it.  It characterises
    # the m2 SIDE only, so the stars the STAGE carries and m2 does not are not
    # described here.
    info["mag_split"] = _survivor_mag_split(m2_mag, m2_keep)
    ties = {}
    for label, coords, mag, keep in (
            ("m2", m2_coords, m2_mag, m2_keep),
            ("stage", stage_coords, stage_mag, stage_keep)):
        tie = measure_reference_tie(
            coords[keep], refcat["all"], refcat["sparse"],
            filtername=filtername,
            consensus_mag=(np.asarray(mag)[keep] if mag is not None else None),
            ref_mag=refcat.get("mag"), dense=refcat.get("dense", True),
            **_sigma_cut_kwargs(refcat),
            context=f"{context} [{label} re-measured on shared stars]")
        if not _tie_signed_off(tie, label, info):
            return None, info
        ties[label] = tie
    # The two must be the same KIND of measurement.  measure_reference_tie
    # reports a same-star refined bulk when the tie is verified small and the
    # histogram peak otherwise, and against a dense reference those differ by
    # several mas (CLAUDE.md).  Differencing one of each reintroduces exactly
    # the method difference this comparison exists to remove.
    if ties["m2"].get("bulk_source") != ties["stage"].get("bulk_source"):
        info["reason"] = (
            f"the two re-measures used different estimators (m2 bulk_source="
            f"{ties['m2'].get('bulk_source')}, stage bulk_source="
            f"{ties['stage'].get('bulk_source')}), so their difference would "
            f"carry the method difference rather than a shift")
        return None, info
    info["bulk_source"] = ties["m2"].get("bulk_source")
    return (ties["m2"], ties["stage"]), info


def _m2_tie_population(record_dir, filtername, visit, obs_token=""):
    """``(used_satstars, used_blend_cut)`` for this (filter, visit)'s m2 tie.

    A frozen stage must measure its reference tie on the same star population
    m2 froze, or the population change reads as movement (#957: adding
    satstars moves o040 F212N's tie 3.57 -> 2.54 mas, half the stage budget).
    Records written before #957 carry neither summary and read (False, False).
    """
    path = _m2_record_path(record_dir, filtername, obs_token)
    if path is None:
        return False, False
    with open(path) as fh:
        rec = json.load(fh)
    for v in rec.get("visits", []):
        if not _visit_entry_matches(v, visit, filtername):
            continue
        cons = v.get("consensus") or {}
        sat = cons.get("satstars") or {}
        blends = cons.get("reference_blends") or {}
        return (int(sat.get("n_added", 0) or 0) > 0,
                bool(blends.get("run")) and int(blends.get("n_excluded", 0) or 0) > 0)
    return False, False


#: Largest pre-tie (mas) at which the blend test runs.  The test centres its
#: primary search (0.3") on the tie-corrected reference, so it needs the tie
#: known to well under that radius.
BLEND_TEST_MAX_TIE_MAS = 100.0


def _exclude_blended_references(consensus_coords, refcat, exposure_tables, context):
    """``(refcat_for_tie, summary)`` with JWST-resolved blends removed from
    the DENSE reference (``all``/``mag``).  The sparse Gaia set is left alone:
    it is a separate cross-check and its stars are isolated by construction.
    Returns the refcat unchanged, with a summary saying why, when there is no
    verified small pre-tie to centre the test on."""
    pre = measure_offset(consensus_coords, refcat["all"], sweep=True,
                         confirm_windows=True, context=f"{context} blend pre-tie")
    if (pre is None or not pre.get("ok") or pre.get("swept")
            or not np.isfinite(pre["off"]) or pre["off"] > BLEND_TEST_MAX_TIE_MAS):
        return refcat, dict(run=False, reason="no verified pre-tie under "
                                              f"{BLEND_TEST_MAX_TIE_MAS:.0f} mas")
    cats = []
    for tbl in exposure_tables:
        fluxcol = next((c for c in ("flux_fit", "flux") if c in tbl.colnames), None)
        if fluxcol is None:
            continue
        cats.append((catalog_coords(tbl), np.asarray(tbl[fluxcol], float)))
    mask, info = blended_reference_mask(refcat["all"], cats,
                                        dra_mas=pre["dra"], ddec_mas=pre["ddec"])
    info.update(run=True, pre_tie_dra_mas=float(pre["dra"]),
                pre_tie_ddec_mas=float(pre["ddec"]))
    print(f"astrom checkpoint {context}: excluding {info['n_excluded']} of "
          f"{info['n_seen']} reference(s) the exposures resolve into a binary "
          f"or group", flush=True)
    if not mask.any():
        return refcat, info
    out = dict(refcat)
    out["all"] = refcat["all"][~mask]
    if refcat.get("mag") is not None:
        out["mag"] = np.asarray(refcat["mag"])[~mask]
    # sigma_pred_mas is row-aligned with "all" (issue #965 item 1) -- it must
    # be excluded by the same mask or a later same-star region-map call reads
    # the WRONG star's predicted sigma for every row after the first exclusion.
    if refcat.get("sigma_pred_mas") is not None:
        out["sigma_pred_mas"] = np.asarray(refcat["sigma_pred_mas"])[~mask]
    return out, info


def run_visit_checkpoint(exposure_tables, stage, refcat=None, filtername=None,
                         basepath=None, record_dir=None, context="",
                         consensus_kwargs=None, obs_token="", target=None,
                         satstars_by_exposure=None, exclude_reference_blends=False):
    """Run the per-(visit, filter) consensus checkpoint over per-frame catalogs.

    Parameters
    ----------
    exposure_tables : list of Table
        Per-frame catalogs (one per exposure/detector) of ONE filter, any
        number of visits — grouped internally by (visit, filter).
    stage : str
        Merge stage token ('m2' for the m12 merge, 'm3'..'m6').
    refcat : dict or None
        ``load_reference_catalog`` output (keys ``all``, ``sparse``, ``mag``).
        When None the reference tie is skipped (consensus-only checkpoint).
    record_dir : str or None
        Where to write the checkpoint record
        (default ``{basepath}/astrometry_checkpoints``).
    obs_token : str
        Per-observation filename disambiguator (``crowdsource_catalogs_long.obs_token``)
        for the per-filter consensus catalog this writes at m2.  Fields that
        share a target directory across proposals or obsids (ngc6334 6778/7213,
        cloudef 2092 obs 002/005) MUST pass it or the second run overwrites the
        first field's reference catalog.
    satstars_by_exposure : dict or None
        ``{exposure_key: SkyCoord}`` of per-exposure satstar fits
        (``satstar_consensus.load_exposure_satstars``).  The repeatable ones
        (>= 2 exposures within 0.1", rms <= 5 mas) are added to the consensus
        used for the REFERENCE TIE only (issue #957): a saturated star has no
        daophot row, and without it its VIRAC2 counterpart pairs with a
        neighbour.  The per-exposure-vs-consensus check does not see them.
    exclude_reference_blends : bool
        Drop the dense references that the exposures resolve into a binary or
        a group (``reference_blends.blended_reference_mask``) before the
        reference tie (issue #957).  Needs a verified, un-swept pre-tie; skipped
        otherwise.  Off by default: on o040 F212N it drops 41% of the VIRAC2
        references and leaves the region-map verdict where it was.

    At a correcting stage (``CORRECTION_STAGES``) these arguments decide.  A
    frozen stage uses satstars / the blend cut exactly when its m2 record did
    (``consensus.satstars.n_added`` / ``consensus.reference_blends``), so its
    tie is compared on the same star population.

    Returns
    -------
    dict — the full checkpoint record, with:
      ``visits``: per-(visit, filter) results (consensus, per-exposure offsets,
      reference tie);
      ``corrections``: the offsets-table corrections implied (empty at a late
      stage unless it ALSO raised);
      ``passed``: True when nothing moved beyond tolerance.

    Raises
    ------
    AstrometryRegressionError
        At a late stage (m3+) when any exposure or the reference tie moved
        beyond ``STAGE_STABILITY_TOL_MAS`` (unless
        ``ALLOW_LATE_STAGE_ASTROM_SHIFT=1``).
    """
    stage = str(stage)
    correcting = stage in CORRECTION_STAGES
    record_dir = record_dir or (os.path.join(basepath, "astrometry_checkpoints")
                                if basepath else None)
    consensus_kwargs = dict(consensus_kwargs or {})

    visits = []
    # The consensus catalogs THEMSELVES, keyed by visit.  `visits` below carries
    # a JSON-able SUMMARY of each (star count, median scatter, ...) for the
    # record file; the summary has no positions in it, so pooling must read
    # these instead.
    consensus_by_visit = {}
    corrections = []
    failures = []      # MEASURED shifts -- blocking at a late stage
    unverified = []    # could-not-verify -- loud warnings, audited by the gate
    # The subset that is MEASURED-AND-REFUSED rather than could-not-measure.
    # Only this blocks the gate; see _checkpoint_passed.
    unverified_blocking = []
    # SAME-STAR restriction at a frozen stage (issue #285).  A later stage fits
    # on a background-subtracted image and detects a DIFFERENT star set, so its
    # rebuilt consensus sits a few mas from m2's even when no frame moved --
    # and the gate, which compares (exposure - consensus) against m2's, then
    # attributes that consensus movement to every exposure in the visit.
    # Freezing the star LIST to m2's (positions still come from this stage)
    # removes the population change from the comparison and leaves the
    # movement.  At a CORRECTING stage there is nothing to freeze against and
    # the full star set is the right one.
    # All FOUR, because the unpack below is inside `if not correcting and
    # basepath:` and the frozen-stage branch reads m2_n_visits unconditionally.
    # Leaving it out of the initializer raised UnboundLocalError on every
    # correcting-stage run -- m1/m2/m12, i.e. the live path.
    m2_stars, m2_star_mags, m2_stars_source, m2_n_visits = (None,) * 4
    if not correcting and basepath:
        # ONE read.  cloudc F182M's pooled consensus is 123,362 rows and an
        # earlier revision opened it twice per filter, once for the star list
        # and once for the magnitudes.
        (m2_stars, m2_star_mags, m2_stars_source,
         m2_n_visits) = _m2_consensus_catalog(
            record_dir, basepath, filtername, obs_token)
        if m2_stars is None:
            print(f"astrom checkpoint [{stage}] {filtername}: no m2 consensus "
                  f"catalog at {m2_stars_source} -- the stage-stability check "
                  f"falls back to the FULL star set, so a population change "
                  f"between stages can still read as movement (issue #285)",
                  flush=True)
        else:
            print(f"astrom checkpoint [{stage}] {filtername}: same-star gate "
                  f"against {len(m2_stars)} m2 consensus stars "
                  f"({os.path.basename(m2_stars_source)})", flush=True)

    for (visit, filt), tables in sorted(_group_by_visit_filter(exposure_tables).items()):
        vctx = f"{context} {filt} visit {visit} [{stage}]"
        # The visit NUMBER groups and reports; the corrections this emits must
        # carry the full jwPPPPPOOOVVV id, or a multi-observation offsets table
        # cannot tell which of its pointings they belong to (see
        # resolve_full_visit_id).  Grouping stays on the bare number so record
        # keys and frozen-stage baselines are unchanged.
        corr_visit = resolve_full_visit_id(tables, visit)
        try:
            cons = build_visit_consensus(tables, context=vctx,
                                         restrict_to=m2_stars,
                                         **consensus_kwargs)
        except DuplicateExposureError as ex:
            # malformed INPUTS, not a sparse field.  Recording this as merely
            # "unverified" would let a duplicated exposure silently delete the
            # gate for this visit/filter -- the same shape as the defect that
            # motivated the check.  Fail.
            visits.append(dict(visit=visit, filtername=filt, consensus=None,
                               error=str(ex), error_kind="duplicate_exposure"))
            failures.append(f"{vctx}: duplicate exposure identity: {ex}")
            continue
        except ConsensusBuildError as ex:
            visits.append(dict(visit=visit, filtername=filt, consensus=None,
                               error=str(ex), error_kind="consensus_build"))
            unverified.append(f"{vctx}: consensus build failed: {ex}")
            continue

        # Trailed-exposure reading (#733).  RECORD ONLY: it names the exposures
        # whose stars are smeared against their siblings in the visit's
        # `trail` block and in one line below, and gates nothing -- the
        # thresholds are provisional until they have been read over the fields
        # on disk.  A frozen stage does not reopen the pixels; the m2 record
        # holds the reading.
        trail = assess_visit_trails(tables) if correcting else None
        if trail is not None:
            if trail["n_measured"] < trail["n_frames"]:
                # An unmeasurable visit must not look like a clean one.
                print(f"ASTROM CHECKPOINT [{stage}] trail reading (advisory): "
                      f"{vctx}: {trail['n_measured']} of {trail['n_frames']} "
                      f"frames measured, so the sibling comparison is "
                      f"{'absent' if not trail['n_measured'] else 'partial'}",
                      flush=True)
            for t_exp in trail["exposures"]:
                if t_exp["verdict"] in ("flagged", "reviewed"):
                    print(f"ASTROM CHECKPOINT [{stage}] TRAILED EXPOSURE "
                          f"(advisory, nothing is gated on it): {vctx} exposure "
                          f"{t_exp['exposure']} {t_exp['stems']}: "
                          f"{t_exp['verdict']} -- {t_exp['reason']}", flush=True)

        # ---- per-exposure vs consensus ------------------------------------
        # At a frozen stage the per-exposure gate is a MOVEMENT check vs the m2
        # baseline (see _m2_exposure_baseline), NOT an absolute vs-consensus
        # magnitude check -- the latter re-trips on intrinsic per-exposure
        # scatter that m2 already tolerated.
        exp_baseline, m2_untrusted = (
            ({}, {}) if correcting
            else _m2_exposure_baseline(record_dir, filt, visit, obs_token))
        # An exposure m2 deliberately skipped has no baseline BY CONSTRUCTION;
        # that absence is not evidence the frozen solution moved.
        m2_skipped = (set() if correcting
                      else _m2_skipped_exposures(record_dir, filt, visit,
                                                 obs_token))
        # issue #158 backstop: an antisymmetric reading across the modules of one
        # exposure is a number this checkpoint cannot act on.  Two things follow,
        # and they are separate decisions (issue #473):
        #
        #   DISCARD the corrections.  The module relation measured reference-free
        #     in the strip where the two modules see the same stars is 0.2-13 mas
        #     in every field on disk, so a 15 mas+ antisymmetric reading is not a
        #     measurement of it and applying it writes a split INTO products that
        #     do not have one.
        #
        #   RECORD AND REFUSE the visit (`unverified_blocking` -> passed=False).
        #     Detection does NOT establish that the reading is an artefact: for a
        #     component with two module families the antisymmetric shape is forced
        #     by build_visit_consensus's median re-centring, and a REAL rigid
        #     module offset of 20/40/200 mas comes back as +/-D/2 at cos -0.9999
        #     with equal magnitudes (measured on synthetic visits, 2026-09-04).
        #     So the reading is unresolved between an alias and a real
        #     misregistration -- including the brick-1182 F200W ~90 mas seam class
        #     -- and routing it anywhere but the blocking list would let exactly
        #     that pass with passed=True and nothing on disk saying so.
        #
        # A blocking-unverified item at a CORRECTING stage does not stop the run
        # (cataloging prints it and continues; _checkpoint_passed only marks the
        # record), so refusing here costs no m2 throughput -- it costs a release
        # gate refusal at a frozen stage, which is the point.
        antisym = detect_module_antisymmetry(cons["exposures"])
        if antisym["detected"]:
            ex = antisym["examples"][0]
            unverified_blocking.append(
                f"{vctx}: MODULE-ANTISYMMETRIC offsets on "
                f"{antisym['n_antisymmetric']}/{antisym['n_pairs_tested']} "
                f"exposure(s) -- module {ex['module_a']} reads "
                f"({ex['dra_a_mas']:+.0f},{ex['ddec_a_mas']:+.0f}) mas and module "
                f"{ex['module_b']} reads ({ex['dra_b_mas']:+.0f},"
                f"{ex['ddec_b_mas']:+.0f}) mas, i.e. equal and OPPOSITE at "
                f"{ex['separation_mas'] / 1000.0:.1f}\" apart, a differential of "
                f"{ex['separation_mas']:.0f} mas against a floor of "
                f"{MODULE_ANTISYMMETRY_MIN_MAS:.0f}.  The reference-free module "
                f"relation measured in the shared strip is 0.2-13 mas in every "
                f"field on disk, so this is not a measurement of it -- it is "
                f"either a wide-sweep/footprint-geometry ALIAS (issue #158) or a "
                f"real inter-module misregistration, and the median re-centring "
                f"makes those two read identically.  The corrections are "
                f"DISCARDED and the visit is MEASURED AND REFUSED: the affected "
                f"exposures are UNVERIFIED and the visit consensus for this "
                f"filter should be rebuilt/investigated (issue #473)")
            unverified.append(unverified_blocking[-1])
        # issue #624: the guard above buckets by module_family and tests only a
        # group that splits into exactly TWO families, so an alias between two
        # detectors of ONE module is invisible to it -- nrca1/nrca2 land in the
        # same bucket and their opposed offsets average toward ~0 (ngc6334
        # reads +/-22.9" that way and cleared it).  Re-run the same test over
        # every detector PAIR.  Report only what the module guard missed.
        #
        # This one keeps the pre-2026-09-04 floor (DETECTOR_ANTISYMMETRY_MIN_MAS,
        # 500 mas a side restated as a 1000 mas differential): the strip
        # measurement that brought the module floor down is module-A against
        # module-B and says nothing about two detectors of one module.
        det_antisym = detect_detector_antisymmetry(cons["exposures"])
        det_extra = det_antisym["keys"] - antisym["keys"]
        if det_antisym["detected"] and det_extra:
            dex = next((e for e in det_antisym["examples"] if e["same_module"]),
                       det_antisym["examples"][0])
            unverified_blocking.append(
                f"{vctx}: DETECTOR-ANTISYMMETRIC offsets on "
                f"{det_antisym['n_antisymmetric']}/"
                f"{det_antisym['n_pairs_tested']} detector pair(s) -- detector "
                f"{dex['detector_a']} reads "
                f"({dex['dra_a_mas']:+.0f},{dex['ddec_a_mas']:+.0f}) mas and "
                f"detector {dex['detector_b']} reads "
                f"({dex['dra_b_mas']:+.0f},{dex['ddec_b_mas']:+.0f}) mas, i.e. "
                f"equal and OPPOSITE at "
                f"{dex['separation_mas'] / 1000.0:.1f}\" apart"
                + (" WITHIN ONE MODULE" if dex["same_module"] else "") +
                f", a differential of {dex['separation_mas']:.0f} mas against "
                f"this guard's own floor of "
                f"{DETECTOR_ANTISYMMETRY_MIN_MAS:.0f} mas"
                f".  Real per-exposure jitter is common-mode across an "
                f"exposure's detectors, so this is a wide-sweep/"
                f"footprint-geometry ALIAS, not a misalignment (issues #158, "
                f"#624).  NOT correcting; the affected exposures are UNVERIFIED "
                f"and the visit consensus for this filter should be "
                f"rebuilt/investigated")
            unverified.append(unverified_blocking[-1])
        antisym_keys = antisym["keys"] | det_antisym["keys"]
        exp_records = []
        for exp in cons["exposures"]:
            res = exp["vs_consensus"]
            rec = dict(key=list(exp["key"]), n_reliable=exp["n_reliable"],
                       raoffset_meta=exp["raoffset_meta"],
                       deoffset_meta=exp["deoffset_meta"],
                       component=exp.get("component", 0),
                       parity_half=exp.get("parity_half"),
                       internal_tie=exp.get("internal_tie", True),
                       unverified=exp.get("unverified", False),
                       alias_suspect=bool(tuple(exp["key"]) in antisym_keys),
                       gross_diagnostic=_jsonable(exp.get("gross_diagnostic")),
                       misaligned=exp["misaligned"])
            if res is not None:
                rec.update({k: res.get(k) for k in
                            ("dra", "ddec", "off", "npairs", "contrast", "ok",
                             "swept", "window_arcsec", "dra_err", "ddec_err",
                             "n_peak", "window_edge_fraction",
                             "peak_significance", "min_peak_significance",
                             "bin_arcsec",
                             "window_consistent", "alias_rejected")})
            exp_records.append(rec)
            if exp.get("unverified"):
                gd = exp.get("gross_diagnostic")
                extra = ""
                if gd is not None:
                    extra = (f"  Wide-sweep diagnostic: peak {gd['off'] / 1000.0:.1f}\" "
                             f"at the {gd['window_arcsec']:.0f}\" window "
                             f"(contrast {gd['contrast']:.1f}, off/window="
                             f"{gd.get('window_edge_fraction', float('nan')):.2f}, "
                             f"reproduced at an independent window: "
                             f"{gd.get('window_consistent')}) -- recorded, NOT "
                             f"applied; a per-exposure tie is mas-scale, so a gross "
                             f"frame belongs to the per-visit bulk path.")
                unverified.append(
                    f"{vctx}: exposure {exp['key']} has no measurable tie to the "
                    f"visit consensus (isolated footprint / too few overlap "
                    f"stars) -- internally UNVERIFIED; the reference tie is its "
                    f"only check.{extra}")
            if (exp["misaligned"] and correcting
                    and tuple(exp["key"]) in antisym_keys):
                # antisymmetric reading at a CORRECTING stage: recorded above at
                # the visit level (blocking), and no correction is emitted from
                # it.  Suppression stops there.
                #
                # It used to cover the FROZEN branch too, which deleted the
                # MOVED-since-m2 failure for every flagged exposure.  That
                # comparison is a DELTA against m2's own value, and a static
                # footprint-geometry alias cancels in a delta -- so a nonzero
                # delta is a movement whatever the absolute reading is, and
                # dropping it was the one way an antisymmetric visit could reach
                # a frozen stage, move, and still report passed=True.
                print(f"ASTROM CHECKPOINT [{stage}] ALIAS (not correcting): "
                      f"{vctx} exposure {exp['key']} "
                      f"({res['dra']:+.0f},{res['ddec']:+.0f}) mas is "
                      f"module-antisymmetric -- see the MODULE-ANTISYMMETRIC "
                      f"note above (issue #158)", flush=True)
            elif exp["misaligned"]:
                msg = (f"{vctx}: exposure {exp['key']} is "
                       f"{res['off']:.2f} mas off the visit consensus "
                       f"(dra={res['dra']:.2f}±{res.get('dra_err', float('nan')):.2f}, "
                       f"ddec={res['ddec']:.2f}±{res.get('ddec_err', float('nan')):.2f}, "
                       f"swept={res.get('swept')})")
                if correcting:
                    dec_mid = float(np.median(cons["coords"].dec.deg))
                    corrections.append(dict(
                        visit=corr_visit, exposure=exp["key"][1],
                        module=exp["key"][2], filtername=filt,
                        # vgroup (key[4]) is carried so the WRITE path can tell
                        # two same-numbered exposures in different visit groups
                        # apart.  The offsets tables have no Vgroup column, so
                        # they cannot express the distinction -- update_offsets_
                        # table refuses rather than summing both onto one row.
                        vgroup=(exp["key"][4] if len(exp["key"]) > 4 else None),
                        dra_onsky_mas=res["dra"], ddec_onsky_mas=res["ddec"],
                        dec_deg=dec_mid,
                        source=f"{stage} visit-consensus"))
                    print(f"ASTROM CHECKPOINT [{stage}] CORRECT: {msg}", flush=True)
                else:
                    # FROZEN stage: flag only a MOVEMENT since the m2 freeze, not
                    # a nonzero absolute offset (intrinsic per-exposure scatter
                    # that m2 already tolerated -- else the bluest filters can
                    # never pass; brick F115W m3, 2026-07-20).
                    base = exp_baseline.get(tuple(exp["key"]))
                    if base is not None:
                        delta = float(np.hypot(res["dra"] - base[0],
                                               res["ddec"] - base[1]))
                        if delta > STAGE_STABILITY_TOL_MAS:
                            failures.append(
                                f"{vctx}: exposure {exp['key']} MOVED "
                                f"{delta:.2f} mas since the m2 freeze "
                                f"(m2=({base[0]:+.2f},{base[1]:+.2f}), now="
                                f"({res['dra']:+.2f},{res['ddec']:+.2f}) mas)")
                        else:
                            print(f"ASTROM CHECKPOINT [{stage}] STABLE: {vctx} "
                                  f"exposure {exp['key']} unchanged since m2 "
                                  f"(delta {delta:.2f} mas <= "
                                  f"{STAGE_STABILITY_TOL_MAS}; absolute "
                                  f"{res['off']:.2f} mas is intrinsic scatter)",
                                  flush=True)
                    elif tuple(exp["key"]) in m2_untrusted:
                        # m2 refused this exposure's number, so there is no
                        # frozen value here for a later stage to have moved away
                        # from -- comparing against it manufactures a movement
                        # the size of the refused measurement (cloudc F182M
                        # o002: ~9.8" at every frozen stage, issue #626).  It is
                        # never a measured MOVEMENT, so never a `failure`.
                        #
                        # Which unverified bucket it lands in is the #312
                        # question, and the two refusal kinds answer it
                        # differently (see M2Refusal): "m2 could not measure a
                        # tie" is nothing to act on and stays advisory, while "m2
                        # measured a tie and refused to APPLY it" is a number
                        # saying the exposure may be misaligned and must not read
                        # as a pass.
                        refusal = m2_untrusted[tuple(exp["key"])]
                        text = (msg + f" [{refusal.reason}; no frozen baseline"
                                " exists, so this is its first certified"
                                " measurement, not a movement]")
                        if refusal.blocking:
                            unverified_blocking.append(text)
                            unverified.append(unverified_blocking[-1])
                            print(f"ASTROM CHECKPOINT [{stage}] NOT VERIFIED "
                                  f"(m2 MEASURED and REFUSED this exposure's "
                                  f"baseline -- blocking): {msg}", flush=True)
                        else:
                            unverified.append(text)
                            print(f"ASTROM CHECKPOINT [{stage}] UNVERIFIED "
                                  f"(m2 baseline refused): {msg}", flush=True)
                    elif tuple(exp["key"]) in m2_skipped:
                        # m2 EXCLUDED this exposure from its consensus (too few
                        # reliable stars -- a data-quality defect m2 found and
                        # recorded).  It never got a frozen solution, so its
                        # first vs-consensus measurement lands here and cannot
                        # be a movement.  Report it as UNVERIFIED so the release
                        # record's all_verified goes false and item 0b of
                        # RELEASE_DEPLOYMENT_CHECKLIST.md asks a human to check
                        # it -- NOTE that is a manual step, not a mechanism:
                        # all_verified has no non-test reader and
                        # stage_release.py never opens astrometry_checkpoints/.
                        # Automating it is its own PR (it refuses 12 of 14
                        # fields as things stand, so the triage is the work).
                        # Report it, and let the
                        # frozen chain run: raising here re-punishes a defect
                        # that is already handled (arches F212N exposure 4).
                        unverified.append(
                            msg + " [m2 SKIPPED this exposure from its consensus"
                            " (too few reliable stars); no frozen baseline"
                            " exists, so this is its first measurement, not a"
                            " movement -- the exposure's own data quality is"
                            " the thing to investigate]")
                        print(f"ASTROM CHECKPOINT [{stage}] UNVERIFIED "
                              f"(m2-skipped): {msg}", flush=True)
                    else:
                        # No m2 baseline for this exposure (new/renamed frame at
                        # a frozen stage): the solution was supposed to be frozen
                        # -- fall back to the absolute-offset failure.
                        _refused = _m2_refusal_reason(record_dir, filt,
                                                      obs_token)
                        if _refused:
                            # NOT a movement.  The frozen-stage text asserts
                            # the solution moved; nothing here was measured to
                            # have moved, there was simply nothing to compare
                            # against.  Still blocking -- an unverifiable
                            # frozen stage is not a pass, and `all_verified`
                            # has no non-test reader -- but the message must
                            # not claim a measurement that was never made.
                            failures.append(
                                f"{vctx}: exposure {exp['key']} CANNOT BE "
                                f"CHECKED against the m2 freeze -- {_refused}. "
                                f"This is a MISSING BASELINE, not a measured "
                                f"movement: its current vs-consensus offset is "
                                f"{res['off']:.2f} mas and no frozen value "
                                f"exists to compare it to.")
                        else:
                            failures.append(
                                msg + " [no m2 per-exposure baseline: "
                                "frozen-stage exposure absent from the m2 "
                                "record]")

        # ---- consensus vs absolute reference ------------------------------
        ref_tie = None
        # Populated only when the raw frozen-stage comparison exceeded
        # tolerance and the m2 baseline was re-measured on the shared stars.
        symmetric_baseline = None
        # A frozen stage measures the tie on the population its m2 record
        # used: records written before #957 were measured on daophot stars
        # alone, later ones may carry satstars and the blend cut.  Mixing the
        # two reports the population change as movement (o040 F212N:
        # 3.57 -> 2.54 mas).
        if correcting:
            use_satstars, use_blends = True, exclude_reference_blends
        else:
            use_satstars, use_blends = _m2_tie_population(
                record_dir, filt, visit, obs_token)
            if use_satstars and not satstars_by_exposure:
                print(f"astrom checkpoint [{stage}] {vctx}: WARNING the m2 tie "
                      f"used satstars but none were passed to this stage; the "
                      f"frozen comparison mixes populations", flush=True)
        tie_coords, tie_mag, satstar_summary = cons["coords"], cons.get("mag"), None
        if satstars_by_exposure and use_satstars:
            tie_coords, tie_mag, satstar_summary = consensus_with_satstars(
                cons, tables, satstars_by_exposure)
            print(f"astrom checkpoint [{stage}] {vctx}: +{satstar_summary['n_added']} "
                  f"repeatable satstar(s) in the reference-tie consensus "
                  f"({satstar_summary['n_repeatable']} repeatable of "
                  f"{satstar_summary['n_groups_multi_exposure']} multi-exposure, "
                  f"{satstar_summary['n_rejected_rms']} over "
                  f"{satstar_summary['max_rms_mas']} mas rms)", flush=True)
        tie_refcat, blend_summary = refcat, None
        if (refcat is not None and use_blends
                and refcat.get("all") is not None):
            tie_refcat, blend_summary = _exclude_blended_references(
                tie_coords, refcat, tables, vctx)
        if refcat is not None:
            ref_tie = measure_reference_tie(
                tie_coords, tie_refcat["all"], tie_refcat["sparse"],
                filtername=filt, consensus_mag=tie_mag,
                ref_mag=tie_refcat.get("mag"), dense=tie_refcat.get("dense", True),
                **_sigma_cut_kwargs(tie_refcat),
                bulk_prior=(tie_refcat.get("bulk_prior") if correcting else None),
                context=vctx)
            # Provenance: which CATALOG this tie measured against.  Every
            # field's default is VIRAC2 itself (`tie_refcat` carries no
            # `reference_kind` key, so this reads the default); a field opted
            # into `alignment_config.tie_through_reference_filter`
            # (`resolve_tie_reference`) instead hands `run_visit_checkpoint`
            # a `refcat` whose "all"/"sparse"/"dense" are already the
            # reference filter's consensus / substituted, carrying these
            # extra keys alongside them -- so it survives `tie_refcat`
            # unchanged even through `_exclude_blended_references` (which
            # copies the dict).
            ref_tie = dict(ref_tie)
            ref_tie["reference_kind"] = tie_refcat.get(
                "reference_kind", REFERENCE_KIND_VIRAC2)
            if ref_tie["reference_kind"] == REFERENCE_KIND_JWST_CONSENSUS:
                ref_tie["reference_filter"] = tie_refcat.get("reference_filter")
                ref_tie["reference_path"] = tie_refcat.get("reference_path")
                ref_tie["reference_record_date"] = tie_refcat.get(
                    "reference_record_date")
                ref_tie["reference_record_passed"] = tie_refcat.get(
                    "reference_record_passed")
            elif ref_tie["reference_kind"] == REFERENCE_KIND_ROMAN_TIE:
                for _k in ("reference_path", "reference_sha1", "reference_table",
                           "ref_mag_range", "sparse_source"):
                    ref_tie[_k] = tie_refcat.get(_k)
            # A frozen stage compares its tie with m2's only when both were
            # measured against the SAME reference (roman_tie_reference_mismatch).
            ref_mismatch = None
            if not correcting:
                ref_mismatch = roman_tie_reference_mismatch(
                    _m2_reference_identity(record_dir, filt, visit, obs_token),
                    ref_tie)
                if ref_mismatch:
                    ref_tie["m2_reference_mismatch"] = ref_mismatch
                    failures.append(f"{vctx}: consensus->reference tie NOT compared "
                                    f"with m2: {ref_mismatch}")
                    print(f"ASTROM CHECKPOINT [{stage}] FAIL: {vctx} {ref_mismatch}",
                          flush=True)
            off = ref_tie["off_mas"]
            # ACTIONABLE = the current measurement is large enough to be worth
            # applying, or to report as measured-and-refused.  Both of those
            # are questions about the magnitude of THIS number.
            #
            # The frozen-stage stability comparison is not (issue #398).  It
            # asks whether the tie has MOVED since m2 froze it, and a tie
            # frozen at 50 mas that now reads 1 mas has moved 49 mas.  Gating
            # it on REFERENCE_APPLY_MIN_MAS -- an APPLY threshold -- meant a
            # later stage measuring <= 2 mas skipped the comparison entirely,
            # while ASTROMETRY_CHECKPOINTS.md:25 promises "any measured shift
            # raises" at m3-m6.  So the comparison runs on any finite tie at a
            # frozen stage.
            #
            # The `apply_ok is False` arm below stays ACTIONABLE-gated.  It
            # appends to `unverified_blocking`, and a 0.2 mas tie that could
            # not be certified is not an astrometric defect -- opening that arm
            # too would have turned sickle F480M o007 m4 (off 0.22 mas,
            # apply_ok False) into a blocking item.
            actionable = np.isfinite(off) and off > REFERENCE_APPLY_MIN_MAS
            if np.isfinite(off) and (actionable or not correcting) and not ref_mismatch:
                if ref_tie["apply_ok"]:
                    if correcting:
                        dec_mid = float(np.median(cons["coords"].dec.deg))
                        # The bulk tie applies to EVERY exposure of this
                        # visit/filter.  In a JOINT run those exposures span
                        # more than one OBSERVATION, and the offsets table is
                        # keyed by a visit token that embeds the observation --
                        # so one row cannot address both.  Carry a
                        # representative Vgroup per observation, exactly as the
                        # per-exposure corrections above do, so
                        # `_observation_for_correction` can resolve each row's
                        # real observation.  Without it the row has no Vgroup,
                        # that helper falls back to the field, and
                        # `assert_visit_token` refuses `jw03958001-002001` --
                        # the error the sickle joint runs kept dying on (#640
                        # gave the per-exposure rows their Vgroup and left this
                        # path untouched).  The written Vgroup is still the ""
                        # sentinel: `is_bulk` forces it below, because a bulk
                        # row is visit-wide by construction.
                        # `_via_suffix` stays a plain local (never a module
                        # global), so `test_prov_text_column_width`'s AST walk
                        # of `source=` f-strings resolves only the
                        # `REFERENCE_TIE_SOURCE_SUFFIX` piece below and ignores
                        # this runtime addition -- exactly like `stage` always
                        # has.  Keeping `source=` itself an inline f-string
                        # (rather than a precomputed variable) is what that
                        # walk requires: it only recognises `ast.JoinedStr`
                        # values at the call site.
                        _via_suffix = (
                            f" (via {ref_tie['reference_filter']} consensus)"
                            if ref_tie.get("reference_kind") == REFERENCE_KIND_JWST_CONSENSUS
                            else "")
                        for _vg in _bulk_vgroups(cons["exposures"]):
                            corrections.append(dict(
                                visit=corr_visit, exposure=None, module=None,
                                filtername=filt, vgroup=_vg,
                                dra_onsky_mas=ref_tie["dra_mas"],
                                ddec_onsky_mas=ref_tie["ddec_mas"],
                                dec_deg=dec_mid,
                                # `in`, not `endswith`, is what
                                # `cataloging._is_whole_consensus_shift` tests,
                                # so the parenthetical keeps this row exempt
                                # from the per-exposure correction floor
                                # exactly like the unqualified form.
                                source=f"{stage} {REFERENCE_TIE_SOURCE_SUFFIX}{_via_suffix}"))
                        _ref_label = (
                            f"{ref_tie['reference_filter']} consensus"
                            if ref_tie.get("reference_kind") == REFERENCE_KIND_JWST_CONSENSUS
                            else _REFERENCE_KIND_LABEL.get(
                                ref_tie.get("reference_kind"), "VIRAC2"))
                        print(f"ASTROM CHECKPOINT [{stage}] CORRECT: {vctx} "
                              f"consensus is {off:.2f} mas off {_ref_label} "
                              f"(coherent dense tie, {_spatial_gate_detail(ref_tie)}, "
                              f"no gross sparse-Gaia split)", flush=True)
                    else:
                        # FROZEN stage: regression = the tie MOVED since the
                        # m2 freeze (> STAGE_STABILITY_TOL_MAS), not a nonzero
                        # absolute residual -- m2 legitimately PASSes with an
                        # unactionable (could-not-verify / sub-floor) residual,
                        # which every later stage necessarily re-measures
                        # (brick V12 F182M: m2 10.09 mas PASS, m3 10.31 mas ->
                        # false REGRESSION, 2026-07-16).
                        base, m2_rejected = _m2_reference_tie_baseline(
                            record_dir, filt, visit, obs_token)
                        if base is not None:
                            delta = float(np.hypot(ref_tie["dra_mas"] - base[0],
                                                   ref_tie["ddec_mas"] - base[1]))
                            if delta <= STAGE_STABILITY_TOL_MAS:
                                # Stable against the m2 measurement, whether or
                                # not m2 chose to APPLY it.  What m2 froze is the
                                # crf GWCS, physically; `apply_ok: false` says the
                                # ABSOLUTE tie is uncertified, not that the
                                # consensus was free to move.  Two measurements of
                                # the same quantity agreeing is evidence either
                                # way, so this keeps sgra F212N's verified pass.
                                note = ("; m2 apply_ok=False, absolute tie still "
                                        "uncertified" if m2_rejected else "")
                                print(f"ASTROM CHECKPOINT [{stage}] STABLE: {vctx} "
                                      f"tie unchanged since m2 (delta "
                                      f"{delta:.2f} mas <= "
                                      f"{STAGE_STABILITY_TOL_MAS}{note})",
                                      flush=True)
                            elif m2_rejected:
                                unverified.append(
                                    f"{vctx}: consensus->reference moved {delta:.2f} mas "
                                    f"from a tie m2 MEASURED but REFUSED "
                                    f"(m2=({base[0]:+.2f},{base[1]:+.2f}) apply_ok=False, "
                                    f"now=({ref_tie['dra_mas']:+.2f},"
                                    f"{ref_tie['ddec_mas']:+.2f}) mas). A refused tie is "
                                    f"not a frozen solution, so this is not a regression "
                                    f"-- the field's ABSOLUTE tie is what needs "
                                    f"investigating (bulk_source="
                                    f"{ref_tie.get('bulk_source')}, "
                                    f"swept={ref_tie.get('swept')})")
                                print(f"ASTROM CHECKPOINT [{stage}] UNVERIFIED "
                                      f"(moved {delta:.2f} mas from an m2-REFUSED "
                                      f"tie): {vctx}", flush=True)
                            else:
                                # The recorded m2 baseline was measured over
                                # m2's FULL star set, and this stage's tie over
                                # its own.  Before calling that difference
                                # movement, re-measure BOTH on the stars the two
                                # consensi share (see _survivor_baseline_tie).
                                sym, sym_info = _survivor_baseline_tie(
                                    m2_stars, m2_star_mags,
                                    cons["coords"], cons.get("mag"),
                                    refcat, filtername=filt, context=vctx,
                                    m2_n_visits=m2_n_visits)
                                sym_delta = None
                                if sym is not None:
                                    sym_m2, sym_stage = sym
                                    sym_delta = float(np.hypot(
                                        sym_stage["dra_mas"] - sym_m2["dra_mas"],
                                        sym_stage["ddec_mas"] - sym_m2["ddec_mas"]))
                                    sym_info["m2_dra_mas"] = float(sym_m2["dra_mas"])
                                    sym_info["m2_ddec_mas"] = float(sym_m2["ddec_mas"])
                                    sym_info["stage_dra_mas"] = float(sym_stage["dra_mas"])
                                    sym_info["stage_ddec_mas"] = float(sym_stage["ddec_mas"])
                                    sym_info["delta_mas"] = sym_delta
                                    sym_info["raw_delta_mas"] = float(delta)
                                symmetric_baseline = sym_info
                                if (sym_delta is not None
                                        and sym_delta <= STAGE_STABILITY_TOL_MAS):
                                    print(f"ASTROM CHECKPOINT [{stage}] STABLE: "
                                          f"{vctx} tie unchanged since m2 on the "
                                          f"{sym_info['n_survivors']} stars the two "
                                          f"consensi share -- m2 reads "
                                          f"({sym_m2['dra_mas']:+.2f},"
                                          f"{sym_m2['ddec_mas']:+.2f}) and this stage "
                                          f"({sym_stage['dra_mas']:+.2f},"
                                          f"{sym_stage['ddec_mas']:+.2f}) mas, delta "
                                          f"{sym_delta:.2f} <= "
                                          f"{STAGE_STABILITY_TOL_MAS}.  The raw "
                                          f"comparison read {delta:.2f} mas because "
                                          f"m2's recorded baseline "
                                          f"({base[0]:+.2f},{base[1]:+.2f}) was "
                                          f"measured over all {sym_info['n_m2']} of "
                                          f"its stars while this stage re-detects "
                                          f"{sym_info['n_stage']}; the drop-outs move "
                                          f"the BASELINE only "
                                          f"(bulk_source={sym_info.get('bulk_source')})",
                                          flush=True)
                                elif sym_delta is not None:
                                    failures.append(
                                        f"{vctx}: consensus->reference MOVED "
                                        f"{sym_delta:.2f} mas since the m2 freeze on "
                                        f"the {sym_info['n_survivors']} stars the two "
                                        f"consensi share (m2 re-measured on those "
                                        f"stars=({sym_m2['dra_mas']:+.2f},"
                                        f"{sym_m2['ddec_mas']:+.2f}), this stage on "
                                        f"the same stars=({sym_stage['dra_mas']:+.2f},"
                                        f"{sym_stage['ddec_mas']:+.2f}) mas).  The raw "
                                        f"comparison against m2's recorded full-set "
                                        f"baseline ({base[0]:+.2f},{base[1]:+.2f}) "
                                        f"read {delta:.2f} mas")
                                else:
                                    failures.append(
                                        f"{vctx}: consensus->reference MOVED "
                                        f"{delta:.2f} mas since the m2 freeze "
                                        f"(m2=({base[0]:+.2f},{base[1]:+.2f}), now="
                                        f"({ref_tie['dra_mas']:+.2f},"
                                        f"{ref_tie['ddec_mas']:+.2f}) mas).  The "
                                        f"same-star re-measure of the m2 baseline, "
                                        f"which would say whether this is movement "
                                        f"or a population change, was unavailable: "
                                        f"{sym_info['reason']}")
                        elif not actionable:
                            # No baseline to compare against, and the current
                            # value is under the apply floor: there is nothing
                            # this stage can say (issue #398).  Reporting a
                            # 0.5 mas tie as "offset at a LATE stage" would be
                            # a fabricated failure, so the two arms below stay
                            # gated on the magnitude they are about.
                            pass
                        elif m2_rejected:
                            # m2 measured a tie and REFUSED it as untrustworthy.
                            # Nothing was frozen, so nothing can have moved; this
                            # is the first trustworthy measurement of the tie.
                            # UNVERIFIED, not a regression -- see w51 F140M
                            # above.  all_verified goes false, which today is a
                            # MANUAL checklist item (0b), not an enforced gate.
                            unverified.append(
                                f"{vctx}: consensus->reference offset {off:.2f} mas -- m2 "
                                f"MEASURED but REFUSED its own tie (untrustworthy), so no "
                                f"frozen baseline exists and this is the first trustworthy "
                                f"measurement, not a movement. The field's ABSOLUTE tie is "
                                f"what needs investigating, not a late-stage shift "
                                f"(bulk_source={ref_tie.get('bulk_source')}, "
                                f"swept={ref_tie.get('swept')})")
                            print(f"ASTROM CHECKPOINT [{stage}] UNVERIFIED "
                                  f"(m2 refused its own tie): {vctx} "
                                  f"consensus->reference {off:.2f} mas", flush=True)
                        else:
                            failures.append(
                                f"{vctx}: consensus->reference offset {off:.2f} mas at a "
                                f"LATE stage (solution was supposed to be frozen; "
                                f"no m2 baseline record found)")
                elif actionable:
                    # ACTIONABLE-gated on purpose (issue #398): this arm is
                    # reached at a frozen stage now that the stability
                    # comparison no longer needs the magnitude test, and a tie
                    # UNDER the apply floor that could not be certified is not
                    # a defect to block on -- it is a sub-floor number nobody
                    # would have applied either way.
                    #
                    # apply_ok is False only for a genuinely bad tie now: no
                    # coherent dense peak, a GROSS sparse split (spurious peak),
                    # or -- per reference regime -- the gating check failed. Point
                    # the investigator at the check that actually gated: the
                    # SPATIAL map for a DENSE reference (region map or histogram
                    # grid, whichever the tie's size made valid -- #610), the
                    # same-star refinement for a Gaia-only one (where per-tile is
                    # noise, not a signal).
                    gate = _spatial_gate_detail(ref_tie)
                    # BLOCKING: m2 MEASURED the offset and declined to apply it.
                    # This is the cloudc F410M/nrcblong case in #312 -- 731 mas,
                    # over REFERENCE_CROSSCHECK_GROSS_MAS, reported as a pass.
                    unverified_blocking.append(
                        f"{vctx}: consensus->reference offset {off:.2f} mas but the "
                        f"tie is not trustworthy "
                        f"(cross-ref sep={ref_tie['cross_reference'].get('sep_mas'):.1f} mas, "
                        f"gross_ok={ref_tie.get('cross_reference_gross_ok')}, "
                        f"{gate}, "
                        f"swept={ref_tie.get('swept')}) -- NOT applying; investigate")
                    unverified.append(unverified_blocking[-1])

        consensus_by_visit[visit] = cons
        visits.append(dict(
            visit=visit, filtername=filt,
            consensus=dict(
                n_stars=int(len(cons["coords"])),
                anchor=list(cons["anchor_key"]),
                median_scatter_mas=float(np.median(cons["scatter_mas"]))
                if len(cons["scatter_mas"]) else float("nan"),
                # Shadow copies of the consensus's own stars, from the one-way
                # non-exclusive association at `match_radius` (issue #484).
                # Read `aligned_frac`, not `frac_within_match_radius`: these
                # fields are crowded enough that a CLEAN catalog already has a
                # fifth of its rows inside 0.2", so the raw count tracks
                # DENSITY.  Shadow copies come from ONE rigid exposure
                # displacement and so share an AXIS, which crowding does not;
                # a population there says the consensus is bimodal and a
                # per-exposure `H.argmax()` measured against it may have locked
                # onto the wrong mode.  Diagnostic only -- it gates nothing.
                duplication=cons.get("duplication"),
                # Satstars added to the REFERENCE-TIE star set only (#957);
                # n_stars above counts the daophot consensus alone.
                satstars=satstar_summary,
                # References JWST resolves into a binary/group, dropped from
                # the reference tie (#957); None = test not run.
                reference_blends=blend_summary,
                consensus_ok=cons["consensus_ok"],
                skipped=[list(k) for k in cons["skipped"]],
                # The POPULATION change, recorded whether or not the same-star
                # gate is on.  A stage detecting FEWER stars than m2 is a
                # regression worth seeing (issue #285 asked why a catalog went
                # 3212 -> 1707); the same-star restriction stops that change
                # from being read as astrometric MOVEMENT, it does not make it
                # uninteresting.  `restricted` is the count entering the tie,
                # `unrestricted` what this stage detected before the m2 star
                # list was applied.
                # RECORD FORMAT: `same_star_gate` is a STRING
                # ("applied" / "refused" / "unavailable"), not a bool -- so
                # `if rec["same_star_gate"]:` is truthy for all three.  No
                # reader in the repo does that today; a new one must compare
                # the value.  Note also that `cons["exposures"]` holds only the
                # USABLE exposures, so a refusal on an exposure that landed in
                # `cons["skipped"]` is not counted here.
                #
                # What ACTUALLY happened, not whether a star list was found.
                # `m2_stars is not None` was true whenever a catalog existed,
                # so on cloudef the record asserted the same-star gate ran
                # against 40,124 stars while it was refused for all 16
                # exposures -- the record stated the opposite of the run.
                # ALL, not `any`.  `any(not refused)` reported "applied" when
                # one exposure of sixteen restricted, which was true of the
                # label and false of the run.  The restriction is now
                # all-or-nothing per visit (see build_visit_consensus), so
                # `all` is also the accurate spelling: "applied" means every
                # exposure in this consensus was restricted to the m2 stars.
                same_star_gate=(
                    "applied" if (m2_stars is not None and cons["exposures"]
                                  and all(not e.get("restrict_refused")
                                          for e in cons["exposures"]))
                    else ("refused" if m2_stars is not None else "unavailable")),
                same_star_refused=[
                    dict(key=list(e["key"]), reason=e["restrict_refused"])
                    for e in cons["exposures"] if e.get("restrict_refused")],
                n_same_star_refused=int(sum(
                    1 for e in cons["exposures"] if e.get("restrict_refused"))),
                # RECORDED, never gated (see build_visit_consensus): the
                # smallest fraction of the m2 star list falling inside any one
                # exposure's footprint.  A visit-wide list legitimately covers
                # more sky than one exposure, so there is no threshold -- but a
                # list that is half a DIFFERENT POINTING passes survival and
                # tie alike, because the foreign half simply never matches.
                # Computed in the consensus and previously never carried into
                # the record, which is the same defect as `restrict_refused`.
                restrict_list_coverage=(
                    min([c for c in (e.get("restrict_list_coverage")
                                     for e in cons["exposures"])
                         if c is not None], default=None)),
                n_reliable_restricted=int(sum(
                    e["n_reliable"] for e in cons["exposures"])),
                n_reliable_unrestricted=int(sum(
                    e.get("n_reliable_unrestricted", e["n_reliable"])
                    for e in cons["exposures"])),
                m2_consensus_stars=(int(len(m2_stars))
                                    if m2_stars is not None else None)),
            module_antisymmetry=dict(
                detected=antisym["detected"],
                n_pairs_tested=antisym["n_pairs_tested"],
                n_antisymmetric=antisym["n_antisymmetric"],
                min_mas=antisym["min_mas"],
                keys=[list(k) for k in sorted(antisym["keys"])],
                examples=[_jsonable(x) for x in antisym["examples"]]),
            # The DETECTOR guard's own result.  It ran from the beginning but
            # only ever reached disk as a line of prose in
            # `unverified_blocking`, and then only when it found something the
            # module guard had missed -- so a detector-level discard left
            # nothing auditable.  It carries its own floor because it has its
            # own floor (DETECTOR_ANTISYMMETRY_MIN_MAS).
            detector_antisymmetry=dict(
                detected=det_antisym["detected"],
                n_pairs_tested=det_antisym["n_pairs_tested"],
                n_exposures_tested=det_antisym["n_exposures_tested"],
                n_antisymmetric=det_antisym["n_antisymmetric"],
                min_mas=det_antisym["min_mas"],
                reported=bool(det_antisym["detected"] and det_extra),
                keys=[list(k) for k in sorted(det_antisym["keys"])],
                examples=[_jsonable(x) for x in det_antisym["examples"]]),
            trail=trail,
            exposures=exp_records,
            reference_tie=_jsonable(ref_tie),
            # Present only when the raw frozen-stage delta exceeded tolerance:
            # both ties re-measured over the stars the two consensi share, with
            # the counts that decide whether the raw delta was a population
            # change.  Absent means the re-measure never ran -- the raw
            # comparison passed, OR this is a correcting stage, OR there is no
            # reference catalog, OR the offset is under REFERENCE_APPLY_MIN_MAS,
            # OR m2 refused its own tie.
            symmetric_baseline=_jsonable(symmetric_baseline)))

    # Persist the filter's consensus.  build_visit_consensus measures one
    # (visit, filter) at a time because detecting a misaligned exposure means
    # comparing it against its OWN visit's exposures; pooling those into one
    # per-filter catalog is what the rest of the pipeline ties to, and until
    # now it was discarded when this function returned.
    consensus_catalog_path = None
    if basepath and stage == 'm2' and consensus_by_visit:
        filt_for_file = filtername or next(
            (v.get('filtername') for v in visits if v.get('filtername')), None)
        try:
            pooled = pool_visit_consensi(consensus_by_visit, context=context)
            consensus_catalog_path = write_filter_consensus(
                basepath, filt_for_file, pooled, obs_token=obs_token)
            _iv_worst = pooled.meta['IVMAXMAS']
            _iv_text = (f"worst inter-visit {_iv_worst:.1f} mas"
                        if np.isfinite(_iv_worst) else
                        "no overlapping pair with a confirmed tie")
            print(f"ASTROM CHECKPOINT [{stage}]: wrote per-filter consensus "
                  f"{consensus_catalog_path} ({len(pooled)} stars, "
                  f"{pooled.meta['NVISITS']} visits, {_iv_text}; "
                  f"{pooled.meta['IVNOOVL']} visits share no sky with another, "
                  f"{pooled.meta['IVTHIN']} overlap too thinly to test, "
                  f"{pooled.meta['IVNOMEAS']} overlap without a confirmed tie)",
                  flush=True)
        except (ValueError, TypeError, OSError) as ex:
            # Not fatal: the catalog is a product of the checkpoint, not an
            # input to it, and the alignment decisions above are already
            # made.  Loud, because a missing one breaks the reference-filter
            # tie later, and recorded in `consensus_catalog_error` so the
            # release gate can see it without scraping stdout.
            consensus_catalog_path = None
            consensus_catalog_error = f"{type(ex).__name__}: {ex}"
            print(f"ASTROM CHECKPOINT [{stage}]: could NOT write the "
                  f"per-filter consensus: {consensus_catalog_error}",
                  flush=True)
        else:
            consensus_catalog_error = None
    else:
        consensus_catalog_error = None

    # ROMTIE frames carry a final per-frame WCS: `roman_tie_wcs` refuses a
    # frame whose pre-tie WCS has moved off the tie's fingerprint, so an
    # offsets-table row cannot correct them -- applied, it would only make the
    # next regeneration refuse the frame.  An offset this checkpoint would
    # have corrected is therefore a FAILURE of the tie (re-measure it), and the
    # record carries no corrections.
    #
    # The field's m2 correction floor (m2_correction_floors; gc-treasury
    # 4.0 mas) applies here as it would in cataloging: a per-exposure residual
    # under the floor is the table-inexpressible per-detector class, recorded
    # but not a failure.  Without this, the conversion below would fail at m2 a
    # tile whose production run passes with the same residuals as sub-floor.
    # The visit-consensus tie to the reference is always actionable (as in
    # `_floor_actionable_corrections`), and a non-finite magnitude counts as
    # actionable, so neither can pass by being floored.
    if (refcat is not None and refcat.get("reference_kind") == REFERENCE_KIND_ROMAN_TIE
            and refcat.get("romtie_frame_problems")):
        _fp = refcat["romtie_frame_problems"]
        for msg in _fp:
            failures.append(f"Roman-tie frame provenance: {msg}")
        print(f"ASTROM CHECKPOINT [{stage}] FAIL: {len(_fp)} frame(s) do not carry the Roman "
              f"tie of {refcat.get('reference_table')}; first: {_fp[0]}", flush=True)
    roman_tie_subfloor = None
    if (correcting and corrections and refcat is not None
            and refcat.get("reference_kind") == REFERENCE_KIND_ROMAN_TIE):
        _rt_floor, _rt_floor_source = m2_correction_floor(
            target if target is not None else _target_from_basepath(basepath))

        def _rt_actionable(c):
            return roman_tie_correction_actionable(c, _rt_floor)

        roman_tie_subfloor = [c for c in corrections if not _rt_actionable(c)]
        if roman_tie_subfloor:
            print(f"ASTROM CHECKPOINT [{stage}]: {len(roman_tie_subfloor)} "
                  f"per-exposure residual(s) on ROMTIE frames under the "
                  f"{_rt_floor} mas correction floor ({_rt_floor_source}): "
                  f"recorded, not failures", flush=True)
        corrections = [c for c in corrections if _rt_actionable(c)]
    if (correcting and corrections and refcat is not None
            and refcat.get("reference_kind") == REFERENCE_KIND_ROMAN_TIE):
        for c in corrections:
            what = (f"exposure {c['exposure']} {c['module']}"
                    if c.get("exposure") is not None else "the visit bulk")
            failures.append(
                f"{c['visit']} {c['filtername']}: {what} is "
                f"({_onsky_mas(c, 'dra_onsky_mas'):+.2f},{_onsky_mas(c, 'ddec_onsky_mas'):+.2f}) mas off "
                f"({c['source']}) on ROMTIE frames, which an offsets-table "
                f"correction cannot move -- re-measure the Roman frame tie "
                f"({refcat.get('reference_table')}) instead")
        print(f"ASTROM CHECKPOINT [{stage}] FAIL: {len(corrections)} correction(s) "
              f"refused on ROMTIE frames (reference {refcat.get('reference_path')})",
              flush=True)
        corrections = []
    passed = _checkpoint_passed(failures, unverified_blocking)
    # What an operator did to the gate this record is about.  The narrow
    # override is only meaningful where it is actually consulted -- a
    # correcting stage never defers, and a stage with no failures never
    # reaches it -- so it is None elsewhere rather than a misleading
    # `used: false`.  ASTROM_CHECKPOINT_WARN_ONLY carries neither condition:
    # see `record_gate_override`.
    gate_override = record_gate_override("ALLOW_LATE_STAGE_ASTROM_SHIFT",
                                         bool(failures) and not correcting)
    # Floor is a per-FIELD property (m2_correction_floors); record both the
    # value and WHERE it came from, so a pass at the field's standing floor
    # is distinguishable from one where an operator raised it by hand.
    _floor_mas, _floor_source = m2_correction_floor(
        target if target is not None else _target_from_basepath(basepath))
    record = dict(stage=stage, filtername=filtername, context=context,
                  consensus_catalog=consensus_catalog_path,
                  consensus_catalog_error=consensus_catalog_error,
                  date=_utcnow_iso(), correcting=correcting, visits=visits,
                  corrections=corrections, failures=failures,
                  unverified=unverified, unverified_blocking=unverified_blocking,
                  passed=passed, all_verified=not unverified,
                  gate_override=gate_override,
                  tolerances=dict(
                      exposure_consensus_tol_mas=EXPOSURE_CONSENSUS_TOL_MAS,
                      reference_apply_min_mas=REFERENCE_APPLY_MIN_MAS,
                      stage_stability_tol_mas=STAGE_STABILITY_TOL_MAS,
                      # The only tolerance here that something OUTSIDE this
                      # module can move.  Without it in the record, a pass that
                      # passed only because the correction floor had been
                      # raised is indistinguishable from a clean one, and the
                      # sole trace is one line in a SLURM log.  The re-tie loop
                      # now raises it automatically, which makes that worse.
                      correction_floor_mas=_floor_mas,
                      correction_floor_source=_floor_source))
    if roman_tie_subfloor is not None:
        record["roman_tie_subfloor_residuals"] = roman_tie_subfloor
    if record_dir:
        _write_record(record_dir, _record_name(stage, filtername, obs_token),
                      record)

    for w in unverified:
        print(f"ASTROM CHECKPOINT [{stage}] COULD NOT VERIFY: {w}", flush=True)
    if unverified_blocking and not failures:
        # Say which way it went and how to proceed deliberately.  Before #312
        # this printed the same COULD NOT VERIFY lines and then reported a
        # pass, so the lines read as advisory.
        if _env_flag(ALLOW_UNVERIFIED_ENV):
            print(f"ASTROM CHECKPOINT [{stage}]: PASSING with "
                  f"{len(unverified_blocking)} blocking unverified item(s) because "
                  f"{ALLOW_UNVERIFIED_ENV}=1 -- the checkpoint could not "
                  f"confirm these are aligned.", flush=True)
        else:
            print(f"ASTROM CHECKPOINT [{stage}]: NOT A PASS -- "
                  f"{len(unverified_blocking)} item(s) were MEASURED and refused (see "
                  f"above).  A gross offset is exactly what m2 refuses to "
                  f"correct, so a refusal that still passed let the retie "
                  f"loop call a 4\" misalignment converged (#312).  Set "
                  f"{ALLOW_UNVERIFIED_ENV}=1 to proceed anyway.", flush=True)
    if failures and not correcting:
        msg = (f"ASTROMETRY REGRESSION at stage {stage}: the solution moved after "
               f"it was frozen --\n  " + "\n  ".join(failures))
        if not _defer_to_release(msg, f"the frozen-stage check at {stage}",
                                 "ALLOW_LATE_STAGE_ASTROM_SHIFT"):
            raise AstrometryRegressionError(msg)
    return record


# ---------------------------------------------------------------------------
# the cross-filter (m7) checkpoint
# ---------------------------------------------------------------------------

#: Opt-in switch (issue #1212) for tying the cross-filter ANCHOR to the reference
#: on its brightest stars only.  Unset (the default) leaves the anchor tie on
#: the whole reliable sample, record and verdict unchanged.  The value is the
#: factor ``c`` in ``K = clamp(c * n_ref_in_footprint, ANCHOR_TIE_MIN_K, n)``.
#: Whether the restricted tie should become the gate's definition of a
#: coherent anchor tie for every field is a maintainer decision (Q23 in the
#: proposal notes), so the switch is explicit rather than a new default.
ANCHOR_BRIGHT_C_ENV = "CROSSFILTER_ANCHOR_BRIGHT_C"
#: Floor on K, so a sparse reference footprint cannot reduce the anchor sample
#: to a handful of stars.
ANCHOR_TIE_MIN_K = 5000
#: The ties at K and K/2 must agree to this (mas, on-sky quadrature) for the
#: restricted anchor tie to stand: a tie that appears at one K only fails.
ANCHOR_TIE_AGREE_TOL_MAS = 5.0


def anchor_bright_factor(value=None):
    """Resolve the brightest-K factor ``c``: ``value``, else the environment.

    ``None`` means the switch is off.  A non-positive or unparseable setting
    raises ``ValueError`` rather than silently disabling a gate the operator
    meant to change.
    """
    raw = value if value is not None else os.environ.get(ANCHOR_BRIGHT_C_ENV, "").strip()
    if raw is None or raw == "":
        return None
    try:
        c = float(raw)
    except (TypeError, ValueError):
        raise ValueError(f"{ANCHOR_BRIGHT_C_ENV}={raw!r} is not a number")
    if not (c > 0) or not np.isfinite(c):
        raise ValueError(f"{ANCHOR_BRIGHT_C_ENV}={raw!r} must be positive and finite")
    return c


def _n_ref_in_footprint(ref_coords, coords):
    """Reference rows inside the RA/Dec bounding box of ``coords``."""
    ra = np.asarray(coords.ra.deg, dtype=float)
    dec = np.asarray(coords.dec.deg, dtype=float)
    good = np.isfinite(ra) & np.isfinite(dec)
    if not good.any():
        return 0
    ra0 = float(np.median(ra[good]))
    wrap = lambda r: (np.asarray(r, dtype=float) - ra0 + 180.0) % 360.0 - 180.0
    dra = wrap(ra[good])
    rra = wrap(ref_coords.ra.deg)
    rdec = np.asarray(ref_coords.dec.deg, dtype=float)
    inside = ((rra >= dra.min()) & (rra <= dra.max())
              & (rdec >= dec[good].min()) & (rdec <= dec[good].max()))
    return int(inside.sum())


def _anchor_tie_sample(tbl, keep, coords, ref_coords, c):
    """Brightness-ordered anchor sample for the reference tie (issue #1212).

    ``keep`` is the reliable-star mask of ``tbl`` and ``coords`` the matching
    coordinates (``catalog_coords(tbl)[keep]``).  Returns ``(order, info)``:
    ``order`` indexes ``coords``, brightest first, and ``info`` is the
    auditable ``anchor_sample`` record.  The full catalogue ties to VIRAC2
    badly when most of its faint stars have no Ks-selected counterpart: the
    pairs are then mostly chance pairs and the histogram contrast falls under
    the floor although the frame is registered.  K follows the number of
    reference rows the footprint holds, which is the number of true pairs the
    anchor can have at most.
    """
    n = int(len(coords))
    info = dict(n_reliable=n, n_used=n, K=n, c=float(c), n_ref_in_footprint=None,
                rule="unrestricted")
    # The first of flux, flux_fit, mag that has a finite value among the
    # reliable stars: a column that exists but is all NaN (a fit that failed
    # everywhere) must not hide a usable one behind it.  Masked entries read as
    # NaN, not as the data underneath the mask.
    brightness = None
    for name, sign in (("flux", 1.0), ("flux_fit", 1.0), ("mag", -1.0)):
        if name not in tbl.colnames:
            continue
        col = np.ma.filled(np.ma.asarray(tbl[name]).astype(float), np.nan)[keep]
        if np.isfinite(col).any():
            brightness = sign * col
            info["column"] = name
            break
    if brightness is None:
        info["rule"] = "unrestricted: no finite flux, flux_fit or mag among the reliable stars"
        return np.arange(n), info
    brightness = np.where(np.isfinite(brightness), brightness, -np.inf)
    order = np.argsort(-brightness, kind="stable")
    n_ref = _n_ref_in_footprint(ref_coords, catalog_coords(tbl))
    k = int(min(max(round(c * n_ref), ANCHOR_TIE_MIN_K), n))
    info.update(n_ref_in_footprint=n_ref, K=k, n_used=k,
                rule=(f"brightest K = clamp(c * n_ref_in_footprint, "
                      f"{ANCHOR_TIE_MIN_K}, n_reliable)"
                      if k < n else "unrestricted: K >= n_reliable"))
    return order, info


def run_crossfilter_checkpoint(catalogs_by_filter, refcat=None, basepath=None,
                               record_dir=None, context="",
                               tol_mas=CROSSFILTER_TOL_MAS,
                               cell_arcsec=LOCAL_CELL_SIZE_ARCSEC,
                               cell_tol_mas=LOCAL_CELL_TOL_MAS,
                               cell_min_stars=LOCAL_CELL_MIN_STARS,
                               field_cell_arcsec=CROSSFILTER_FIELD_CELL_ARCSEC,
                               field_min_stars=CROSSFILTER_FIELD_MIN_STARS,
                               obs_token="", module="", anchor_bright_c=None):
    """Cross-filter astrometry agreement at the cross-band merge.

    The filter closest in wavelength to VIRAC2 Ks anchors the absolute frame
    (checked against the reference with the full multi-check tie when
    ``refcat`` is given).  Every other filter must agree with the anchor to
    < ``tol_mas`` bulk (histogram + sweep), and the matched-pair local residual
    map must show no significant ``cell_arcsec`` cell above ``cell_tol_mas``.

    The bulk term carries a SIGNIFICANCE requirement as well as the tolerance,
    the same one the local cell gate documents: an offset over ``tol_mas``
    fails only when it also exceeds 3x its own combined error bar
    (``hypot(dra_err, ddec_err)``), or when that error bar is not finite.  An
    over-tolerance offset the error bar covers is recorded in ``unverified``
    with both numbers rather than passing silently -- so ``passed`` is
    unchanged by it, ``all_verified`` is not.

    ``catalogs_by_filter``: dict filtername -> Table (vetted merged catalog).

    ``module`` (``nrca``/``nrcb``/``merged``) goes into the record name, because
    the production m7 loop calls this once per module and a module-less name
    made each call replace the previous module's ``_latest`` record (issue
    #1254: a cloudef nrcb FAIL was overwritten by the merged PASS).

    ``anchor_bright_c`` (default off; the ``CROSSFILTER_ANCHOR_BRIGHT_C``
    environment variable sets it when the argument is ``None``) ties the anchor
    to the reference on its brightest K reliable stars instead of all of them,
    K = clamp(c * n_ref_in_footprint, 5000, n_reliable), and requires the tie at
    K/2 to be coherent and to agree with the tie at K to within 5 mas (issue
    #1212).  The per-filter-vs-anchor checks keep the full reliable sample.  The
    record then carries ``anchor_sample`` and ``anchor_reference_tie_half``;
    with the switch off the record carries neither.

    Raises ``CrossFilterAstrometryError`` on any failure (override only via
    ``ALLOW_CROSSFILTER_ASTROM_FAIL=1``).
    """
    if len(catalogs_by_filter) < 2:
        # Carry the new keys: an audit rule keyed on `all_verified is not True`
        # would otherwise refuse a legitimately single-filter field, or KeyError.
        return dict(passed=True, skipped="single filter", filters=[],
                    unverified=[], all_verified=True)
    record_dir = record_dir or (os.path.join(basepath, "astrometry_checkpoints")
                                if basepath else None)
    anchor_filter = pick_reference_anchor_filter(list(catalogs_by_filter))
    anchor_tbl = catalogs_by_filter[anchor_filter]
    anchor_keep = select_reliable_stars(anchor_tbl)
    anchor_coords = catalog_coords(anchor_tbl)[anchor_keep]

    bright_c = anchor_bright_factor(anchor_bright_c)
    anchor_tie = None
    anchor_tie_half = None
    anchor_sample = None
    if refcat is not None:
        tie_coords = anchor_coords
        if bright_c is not None:
            order, anchor_sample = _anchor_tie_sample(
                anchor_tbl, anchor_keep, anchor_coords, refcat["all"], bright_c)
            tie_coords = anchor_coords[order[:anchor_sample["K"]]]

        def _anchor_tie(coords, label):
            return measure_reference_tie(
                coords, refcat["all"], refcat["sparse"],
                filtername=anchor_filter, ref_mag=refcat.get("mag"),
                dense=refcat.get("dense", True),
                **_sigma_cut_kwargs(refcat),
                context=f"{context} anchor {anchor_filter}{label}")

        anchor_tie = _anchor_tie(tie_coords, "")

    filters = []
    failures = []
    unverified = []   # measured nothing -- reported, never a pass on its own
    unverified_blocking = []
    if anchor_tie is not None:
        if not anchor_tie["vs_full"] or not anchor_tie["vs_full"].get("ok"):
            failures.append(f"anchor {anchor_filter}: no coherent tie to the reference")
        elif not anchor_tie.get("cross_reference_gross_ok", False):  # fail-closed default
            # Only a GROSS dense-vs-sparse split (spurious/window-limited VIRAC
            # peak) blocks. A fine ~5-10 mas Gaia-sparse split does NOT: in the GC
            # Gaia is the frame, not the reference catalog, and is too sparse to
            # tie a dense field (memory: gc-gaia-frame-not-catalog).
            failures.append(
                f"anchor {anchor_filter}: dense vs sparse reference GROSSLY DISAGREE "
                f"({anchor_tie['cross_reference'].get('sep_mas'):.1f} mas > "
                f"{anchor_tie.get('cross_reference_gross_tol_mas')} mas) -- "
                f"VIRAC tie likely a spurious/window-limited peak")
        elif not anchor_tie.get("per_tile_ok"):
            # DENSE reference: the spatial map D -- same-star REGION map when the
            # tie is small enough to pair unambiguously, the per-tile histogram
            # grid otherwise; Gaia-ONLY reference: same-star refinement A'.
            # measure_reference_tie picks per regime and says which in
            # `per_tile_source`, so the failure names the map that failed rather
            # than a map that may not have been the one consulted (issue #610).
            _src = anchor_tie.get("per_tile_source")
            if not anchor_tie.get("reference_dense", True):
                detail = "same-star tie could not be refined (Gaia-only reference)"
            elif _src == "same-star-region":
                _reg = anchor_tie.get("per_tile_same_star") or {}
                detail = ("same-star per-region reference map not clean: "
                          + (_reg.get("reason") or "no reason recorded"))
            else:
                detail = "per-tile reference map not clean"
            failures.append(f"anchor {anchor_filter}: {detail}")
        elif anchor_sample is not None and anchor_sample["K"] < anchor_sample["n_reliable"]:
            # The tie at K passed every check above.  It must not be a feature
            # of one sample size: repeat it on the brightest K/2 and require
            # the two to agree (issue #1212).
            half = max(anchor_sample["K"] // 2, 1)
            anchor_tie_half = _anchor_tie(
                anchor_coords[order[:half]], " (K/2)")
            anchor_sample["K_half"] = half
            vs_half = anchor_tie_half.get("vs_full")
            if not vs_half or not vs_half.get("ok"):
                failures.append(
                    f"anchor {anchor_filter}: tie on the brightest K={anchor_sample['K']} "
                    f"stars is coherent but the tie on the brightest {half} is not")
            else:
                sep = float(np.hypot(
                    anchor_tie["dra_mas"] - anchor_tie_half["dra_mas"],
                    anchor_tie["ddec_mas"] - anchor_tie_half["ddec_mas"]))
                anchor_sample["k_vs_half_sep_mas"] = sep
                anchor_sample["agree_tol_mas"] = ANCHOR_TIE_AGREE_TOL_MAS
                if not (sep <= ANCHOR_TIE_AGREE_TOL_MAS):
                    failures.append(
                        f"anchor {anchor_filter}: ties on the brightest {half} and "
                        f"{anchor_sample['K']} stars disagree by {sep:.2f} mas "
                        f"(> {ANCHOR_TIE_AGREE_TOL_MAS} mas)")

    for filt, tbl in sorted(catalogs_by_filter.items()):
        if filt == anchor_filter:
            continue
        keep = select_reliable_stars(tbl)
        coords = catalog_coords(tbl)[keep]
        fctx = f"{context} {filt} vs anchor {anchor_filter}"
        bulk = measure_offset(coords, anchor_coords, sweep=True, context=fctx)
        frec = dict(filtername=filt, n_reliable=int(keep.sum()),
                    bulk=_jsonable(bulk), local=None, field=None)
        if bulk is None or not bulk.get("ok"):
            failures.append(f"{fctx}: NO coherent cross-filter tie ({bulk})")
        else:
            err = float(np.hypot(bulk.get("dra_err", 0.0) or 0.0,
                                 bulk.get("ddec_err", 0.0) or 0.0))
            if bulk["off"] > tol_mas and (not np.isfinite(err) or bulk["off"] > 3 * err):
                failures.append(
                    f"{fctx}: bulk offset {bulk['off']:.2f} mas > {tol_mas} mas "
                    f"(dra={bulk['dra']:.2f}±{bulk.get('dra_err', float('nan')):.2f}, "
                    f"ddec={bulk['ddec']:.2f}±{bulk.get('ddec_err', float('nan')):.2f})")
            elif bulk["off"] > tol_mas:
                # OVER TOLERANCE, and the 3-sigma clause above declined to call
                # it a failure.  Say so at the VERDICT level.  Without this the
                # only trace is `filters[i].bulk`, which a reader has to
                # recompute the condition from -- `failures` and `unverified`
                # are both empty and `passed` is true, so the record reads as a
                # clean pass on a filter measured four times the documented
                # tolerance from the anchor (issue #396).  The branch below
                # claims to catch this case and cannot: it is guarded on
                # `swept or off >= 100`, and a suppressed failure is by
                # construction unswept with `tol < off < 100`.
                #
                # This is `unverified`, not `failures`: a number that is not
                # significant is not evidence of a misalignment, and the
                # error bar is the measurement's own statement about itself.
                # It has never fired on the records to date -- the largest
                # combined error bar in 141 m7 filter entries is 0.196 mas
                # against the 1.67 mas this needs -- so it is a record-keeping
                # guard against a regime that has not been entered, not a
                # change to what passes.
                unverified.append(
                    f"{fctx}: bulk offset {bulk['off']:.2f} mas > {tol_mas} mas "
                    f"but NOT significant "
                    f"(dra={bulk['dra']:.2f}±{bulk.get('dra_err', float('nan')):.2f}, "
                    f"ddec={bulk['ddec']:.2f}±{bulk.get('ddec_err', float('nan')):.2f}; "
                    f"combined err {err:.2f} mas, 3-sigma = {3 * err:.2f} mas) "
                    f"-- not treated as a failure, and nothing here says the "
                    f"filter agrees with the anchor")
            if bulk.get("swept"):
                failures.append(f"{fctx}: tie only found by window SWEEP "
                                f"({bulk['off']:.0f} mas) -- grossly shifted")
            if bulk.get("swept") or bulk["off"] >= 100.0:
                # The local map is skipped on these paths, so NOTHING local was
                # checked.
                unverified.append(
                    f"{fctx}: bulk tie {bulk['off']:.1f} mas "
                    f"(swept={bulk.get('swept')}) skipped the local cell map "
                    f"entirely -- no local check ran")
            if not bulk.get("swept") and bulk["off"] < 100.0:
                local = local_residual_map(
                    coords, anchor_coords, bulk, cell_arcsec=cell_arcsec,
                    min_stars=cell_min_stars, tol_mas=cell_tol_mas,
                    context=fctx)
                frec["local"] = _jsonable_local(local)
                # Coherent position-dependent term (measurement only, never
                # gates -- see measure_residual_field).  The bulk gate above
                # and the 2" cell gate below are both blind to it.
                field = measure_residual_field(coords, anchor_coords, bulk,
                                               cell_arcsec=field_cell_arcsec,
                                               min_stars=field_min_stars,
                                               context=fctx)
                frec["field"] = _jsonable(field)
                if field is not None:
                    print(f"ASTROM CROSSFILTER FIELD: {fctx}: coherent "
                          f"{field['coherent_mas']:.2f} mas rms per component "
                          f"over {field['n_cells']}/{field['n_cells_in_bbox']} "
                          f"x {field_cell_arcsec:.0f}\" cells from "
                          f"{field['n_pairs']} pairs "
                          f"({100*field['matched_fraction']:.0f}% matched; "
                          f"cell SEM {field['median_sem_mas']:.2f} mas); a "
                          f"linear tie would leave "
                          f"{field['rms_after_affine_mas']:.2f} mas "
                          f"({100*field['affine_absorbed_adjusted']:.0f}% "
                          f"absorbed vs {100*field['affine_absorbed_chance']:.0f}% "
                          f"by chance, |J| {field['gradient_mas_per_arcmin']:.2f} "
                          f"mas/arcmin) -- MEASUREMENT ONLY, not a gate",
                          flush=True)
                npairs = local.get("n_pairs")
                if not local["n_cells"]:
                    # Name the cause the code CHECKED.  n_cells == 0 has three,
                    # and they are not interchangeable: no pair inside the match
                    # radius; pairs found but ALL ambiguous (the crowded-field
                    # case that crashed the brick F187N --refcat run,
                    # 2026-08-03); or pairs binned but every cell below
                    # min_stars.  Only the third is sparsity, and on a dense
                    # field the second is a MATCHING failure after a tie this
                    # run just certified.
                    if npairs == 0:
                        why = ("no matched pair survived the map's radius and "
                               "uniqueness filter -- on a dense field that is a "
                               "matching failure, not sparsity")
                    elif npairs is None:
                        why = "cause not recorded (local_residual_map predates n_pairs)"
                    else:
                        why = (f"{npairs} matched pairs binned, but no cell "
                               f"reached {cell_min_stars} of them")
                    # An EMPTY map is not a clean one.  At GC densities a
                    # `cell_arcsec` cell holds ~1 star against `cell_min_stars`,
                    # so local_residual_map skips every cell and returns
                    # n_cells = 0 -- and reading only `n_flagged` below then
                    # scores that as a pass.  An injection sweep on Brick
                    # geometry never trips this gate at ANY amplitude up to
                    # 30 mas/arcmin for exactly that reason (issue #296).
                    # Report it as UNVERIFIED, not as a failure: the map
                    # measured nothing, which is a coverage fact about the
                    # field, not evidence of a misalignment.
                    unverified.append(
                        f"{fctx}: local {cell_arcsec}\" cell map is EMPTY "
                        f"({why}) -- this filter pair got NO local check at "
                        f"all, and a pass here is silence rather than a "
                        f"verified result")
                elif local["n_flagged"]:
                    # A FLAGGED cell is checked FIRST, whatever the coverage.
                    # Ordering the thin-map test ahead of it turned a detection
                    # into a pass: a map with one or two populated cells, one of
                    # them significantly offset, reported "too little of the
                    # field is checked" and left `passed` True.  Reachable at
                    # the production defaults (2", min 10 stars) on any field
                    # with a couple of compact over-densities -- and it silenced
                    # exactly the detection this gate exists for.  Thin coverage
                    # is a reason to distrust a PASS, never a reason to discard
                    # a FAILURE.
                    worst = max((c for c in local["cells"] if c["flagged"]),
                                key=lambda c: c["off_mas"])
                    failures.append(
                        f"{fctx}: {local['n_flagged']} local {cell_arcsec}\" cell(s) "
                        f"with significant offset > {cell_tol_mas} mas (worst "
                        f"{worst['off_mas']:.1f}±{np.hypot(worst['dra_sem'], worst['ddec_sem']):.1f} "
                        f"mas from {worst['n']} stars at "
                        f"{worst['ra0']:.5f},{worst['dec0']:.5f})")
                    if local["n_cells"] < LOCAL_CELL_MIN_CELLS:
                        # Both are true and both are worth saying: the failure
                        # stands, and the coverage behind it is thin.
                        unverified.append(
                            f"{fctx}: the failure above rests on only "
                            f"{local['n_cells']} populated cell(s) (< "
                            f"{LOCAL_CELL_MIN_CELLS})")
                elif local["n_cells"] < LOCAL_CELL_MIN_CELLS:
                    # Nothing flagged, and too little of the field checked for
                    # the pass to mean anything.
                    unverified.append(
                        f"{fctx}: local {cell_arcsec}\" cell map has only "
                        f"{local['n_cells']} populated cell(s) (< "
                        f"{LOCAL_CELL_MIN_CELLS}) from {npairs} pairs -- too "
                        f"little of the field is checked for a pass to mean "
                        f"anything")
        filters.append(frec)

    passed = _checkpoint_passed(failures, unverified_blocking)
    record = dict(stage="m7-crossfilter", context=context, date=_utcnow_iso(),
                  anchor_filter=anchor_filter,
                  anchor_reference_tie=_jsonable(anchor_tie),
                  filters=filters, failures=failures, passed=passed,
                  unverified=unverified, unverified_blocking=unverified_blocking,
                  all_verified=not unverified,
                  gate_override=record_gate_override(
                      "ALLOW_CROSSFILTER_ASTROM_FAIL", bool(failures)),
                  tolerances=dict(crossfilter_tol_mas=tol_mas,
                                  local_cell_tol_mas=cell_tol_mas,
                                  local_cell_size_arcsec=cell_arcsec,
                                  local_cell_min_stars=cell_min_stars,
                                  field_cell_arcsec=field_cell_arcsec,
                                  field_min_stars=field_min_stars))
    if refcat is not None:
        record["anchor_reference_kind"] = refcat.get("reference_kind",
                                                     REFERENCE_KIND_VIRAC2)
        if record["anchor_reference_kind"] == REFERENCE_KIND_ROMAN_TIE:
            record["anchor_reference_path"] = refcat.get("reference_path")
            record["anchor_reference_sha1"] = refcat.get("reference_sha1")
    if anchor_sample is not None:
        record["anchor_sample"] = _jsonable(anchor_sample)
        record["anchor_reference_tie_half"] = _jsonable(anchor_tie_half)
    if record_dir:
        # Tokened for the same reason the m2 records are (issue #281): brick's
        # 1182 and 2221 m7 runs write into one `astrometry_checkpoints/`, and
        # the untokened name meant 2221's verdict replaced 1182's.  Module-
        # keyed for the same reason (issue #1254): nrca, nrcb and merged each
        # run this check, and one shared name let the last module's `_latest`
        # hide an earlier module's failure.  The release gate
        # (`scripts/release/check_astrometry_checkpoints.py`) grades every
        # module's latest record.
        _mod = f"_{module}" if module else ""
        _write_record(record_dir,
                      f"checkpoint_m7_crossfilter{_mod}{obs_token}", record)
    for w in unverified:
        print(f"ASTROM CHECKPOINT [m7-crossfilter] COULD NOT VERIFY: {w}",
              flush=True)
    if failures:
        msg = ("CROSS-FILTER ASTROMETRY FAILURE --\n  " + "\n  ".join(failures))
        if not _defer_to_release(msg, "the m7 cross-filter check",
                                 "ALLOW_CROSSFILTER_ASTROM_FAIL"):
            raise CrossFilterAstrometryError(msg)
    return record


# ---------------------------------------------------------------------------
# record serialization
# ---------------------------------------------------------------------------

#: What a value may be and still belong in a record, whether it sits on a key
#: or inside a list.  ``np.generic`` is every numpy SCALAR and no array -- a
#: 0-d ndarray is still an ndarray -- so ``SkyCoord`` and ``ndarray``
#: measurement inputs stay stripped while measured numbers stay in.
#:
#: ONE tuple for both positions.  #773 fixed the list filter and left the keyed
#: filter alone, which inverted the asymmetry it set out to remove: an
#: ``np.bytes_`` on a key still vanished while the same value inside a list was
#: kept and reached disk as the literal ``"b'GaiaDR3'"`` through
#: ``_json_default``'s ``str(o)`` fallback.
_RECORDABLE = (dict, list, tuple, str, bytes, int, float, bool, type(None),
               np.generic)


def _jsonable_element(x):
    """One recordable value -- keyed or inside a list -- made JSON-safe.

    A numpy scalar becomes its Python counterpart (issue #706: it used to fail
    the list filter and leave no trace it had been there; ``np.float64`` alone
    survived because it subclasses ``float``, so a mixed list kept the floats,
    dropped the counts, and reached disk shifted).

    A nested list is recursed, because #773 closed the trap one level short:
    ``_jsonable({'keys': [['F212N', 'o001', '001', 'nrca1', 1]]})`` returned
    ``{'keys': []}`` -- #706's symptom verbatim on the shape the module- and
    detector-antisymmetry ``keys`` and the consensus ``skipped`` list are built
    in (220 of them on disk), which survive today only by bypassing
    ``_jsonable``.

    A ``bytes`` (usually an ``np.bytes_``, e.g. VIRAC2's ``source`` column) is
    decoded rather than dropped on a key and mangled in a list.
    """
    if isinstance(x, dict):
        return _jsonable(x)
    if isinstance(x, (list, tuple)):
        return [_jsonable_element(e) for e in x if isinstance(e, _RECORDABLE)]
    if isinstance(x, np.generic):
        x = x.item()
    if isinstance(x, bytes):
        return x.decode("utf-8", "replace")
    return x


def _jsonable(obj):
    """Strip non-serializable members (SkyCoord, arrays) from a result dict."""
    if obj is None:
        return None
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k in ("cells",):
                out[k] = [_jsonable(c) for c in v]
            elif isinstance(v, _RECORDABLE):
                out[k] = _jsonable_element(v)
            # SkyCoord / ndarray members are measurement inputs, not record data
        return out
    return obj


def _jsonable_local(local):
    if local is None:
        return None
    out = _jsonable({k: v for k, v in local.items() if k != "cells"})
    out["cells"] = [_jsonable(c) for c in local["cells"]]
    return out


#: A 6-parameter affine fitted to n cells has 2n observations, so a pure-noise
#: field still "absorbs" 6/(2n) of the variance.  Below this many cells that
#: chance level exceeds 25% and the absorbed fraction stops meaning anything.
CROSSFILTER_FIELD_MIN_CELLS = 12

#: Free parameters in the affine fit (2 translations + 4 linear terms).
_AFFINE_NPAR = 6

#: ``local_residual_map`` reports each cell's error as ``MAD*1.4826/sqrt(n)``,
#: which is the standard error of a MEAN.  The cells hold MEDIANS, whose
#: standard error is ~sqrt(pi/2) larger.  Without this the noise deconvolution
#: under-removes and every significance quoted from it is ~25% optimistic.
_MEDIAN_SEM_FACTOR = 1.2533


def measure_residual_field(coords, anchor_coords, bulk,
                           cell_arcsec=CROSSFILTER_FIELD_CELL_ARCSEC,
                           min_stars=CROSSFILTER_FIELD_MIN_STARS,
                           match_radius_arcsec=0.3,
                           min_cells=CROSSFILTER_FIELD_MIN_CELLS,
                           context=""):
    """The COHERENT, position-dependent part of a catalog-to-catalog residual.

    ``measure_offset`` reduces a whole field to two numbers, and the tie applied
    to the frames is that same rigid translation — so anything that varies
    across the FOV survives the tie by construction.  This measures what
    survives: same-star matched-pair residuals binned into ``cell_arcsec``
    cells (``local_residual_map``), bulk removed.

    **Every amplitude here is PER-COMPONENT** (per axis), including
    ``rms_mas``, ``median_sem_mas``, ``coherent_mas`` and
    ``rms_after_affine_mas``, and ``rms_convention`` records that in the record
    itself.  The only 2-D vector magnitude is ``max_cell_off_mas``, whose name
    says so.  Mixing the two conventions puts a silent factor √2 between
    quantities a reader will divide by each other.

    Keys:

    * ``rms_mas``            — cell-to-cell rms of the field, per component;
    * ``median_sem_mas``     — median per-cell standard error, per component,
      i.e. how much of ``rms_mas`` could be counting noise;
    * ``coherent_mas``       — ``sqrt(rms^2 - <sem^2>)``, the noise-deconvolved
      field amplitude.  This is the number to quote.  The per-cell SEM comes
      from ``local_residual_map``'s ``MAD·1.4826/√n``, which is the SEM of a
      *mean*, scaled here by ``_MEDIAN_SEM_FACTOR`` because the cells hold
      medians.  Without that scaling the deconvolution under-removes and every
      significance quoted from it is ~25% optimistic;
    * ``affine_*``           — a 6-parameter (translation+linear) fit over the
      FOV: the part a linear tie would remove.  ``affine_absorbed_fraction`` is
      raw, ``affine_absorbed_chance`` is what pure noise gives at this
      ``n_cells`` (``6/(2n)``), and ``affine_absorbed_adjusted`` corrects for
      it.  Quote the adjusted one, or the raw one beside the chance level;
    * ``gradient_mas_per_arcmin`` — the Frobenius norm of the fitted 2×2
      Jacobian, per arcmin.  For a field that is a pure ramp along one axis
      this equals that ramp; for a general field it is the quadrature sum of
      all four linear terms, NOT the peak directional gradient;
    * ``n_pairs`` / ``matched_fraction`` / ``match_radius_mas`` — how many
      stars the number rests on.  A low matched fraction means most of one
      list never entered the statistic, and anything displaced beyond the
      match radius is invisible to it by construction;
    * ``n_cells`` / ``n_cells_in_bbox`` / ``n_cells_dropped`` — coverage.  Cells
      below ``min_stars`` are silently skipped by ``local_residual_map``; the
      bounding-box count is the denominator that makes that visible.

    Diagnostic only: nothing here raises, and the caller must not gate on it.
    The point is that a coherent field of a few mas is presently invisible —
    it passes the 5 mas bulk gate (the bulk is ~0), and the 15 mas/2" cell gate
    cannot see it either -- at 2" a dense field leaves ~1.2 stars per cell
    against ``LOCAL_CELL_MIN_STARS = 10``, so that map comes back EMPTY.  The
    emptiness is now reported as UNVERIFIED rather than scored as a pass, but
    the cell gate still measures nothing there, which is why this exists.

    ``bulk`` is the ``measure_offset`` result used to pre-align the two
    catalogs; ``local_residual_map`` refuses to run without a verified small
    global tie, which is the guard that keeps this on the sanctioned side of
    ASTROMETRY RULE #1 (a real global tie already exists, so nearest-partner
    pairing is the right star).

    Returns ``None`` below ``min_cells`` populated cells.
    """
    local = local_residual_map(coords, anchor_coords, bulk,
                               cell_arcsec=cell_arcsec, min_stars=min_stars,
                               match_radius=float(match_radius_arcsec) * u.arcsec,
                               tol_mas=np.inf, context=context)
    cells = [c for c in local["cells"] if c["n"] >= min_stars]
    if len(cells) < min_cells:
        return None

    d = np.array([[c["dra_mas"], c["ddec_mas"]] for c in cells], dtype=float)
    # per-component SEM, to match every other amplitude reported here
    sem = np.array([float(np.hypot(c["dra_sem"], c["ddec_sem"])
                          * _MEDIAN_SEM_FACTOR / np.sqrt(2.0))
                    for c in cells])
    ra0 = np.array([float(c["ra0"]) for c in cells])
    dec0 = np.array([float(c["dec0"]) for c in cells])
    # The FIELD is what is left once the bulk is gone; the bulk is the tie's job.
    d = d - np.median(d, axis=0)
    off = np.hypot(d[:, 0], d[:, 1])

    cosd = float(np.cos(np.radians(dec0.mean())))
    x = (ra0 - ra0.mean()) * cosd * 3600.0
    y = (dec0 - dec0.mean()) * 3600.0
    n = len(cells)
    design = np.zeros((2 * n, _AFFINE_NPAR))
    design[:n, 0] = 1.0; design[:n, 1] = x; design[:n, 2] = y
    design[n:, 3] = 1.0; design[n:, 4] = x; design[n:, 5] = y
    obs = np.concatenate([d[:, 0], d[:, 1]])
    par, *_ = np.linalg.lstsq(design, obs, rcond=None)
    resid = obs - design @ par

    rms = float(np.sqrt((obs ** 2).mean()))          # per component
    rms_after = float(np.sqrt((resid ** 2).mean()))  # per component
    ms = float((sem ** 2).mean())
    raw = (float(1.0 - (resid ** 2).mean() / (obs ** 2).mean())
           if (obs ** 2).mean() else 0.0)
    chance = _AFFINE_NPAR / (2.0 * n)
    dof = (2.0 * n) / (2.0 * n - _AFFINE_NPAR)
    grad = 60.0 * float(np.hypot(np.hypot(par[1], par[2]),
                                 np.hypot(par[4], par[5])))

    ixs = [c["ix"] for c in cells]
    iys = [c["iy"] for c in cells]
    bbox = (max(ixs) - min(ixs) + 1) * (max(iys) - min(iys) + 1)
    npairs = int(sum(c["n"] for c in cells))

    return dict(
        n_cells=n, n_cells_in_bbox=int(bbox), n_cells_dropped=int(bbox - n),
        cell_arcsec=float(cell_arcsec), min_stars=int(min_stars),
        min_cells=int(min_cells),
        median_n_per_cell=float(np.median([c["n"] for c in cells])),
        n_pairs=npairs,
        matched_fraction=(float(npairs) / len(coords)) if len(coords) else float("nan"),
        match_radius_mas=float(match_radius_arcsec) * 1000.0,
        rms_convention="per-component",
        rms_mas=rms, median_sem_mas=float(np.median(sem)),
        coherent_mas=float(np.sqrt(max(rms ** 2 - ms, 0.0))),
        max_cell_off_mas=float(off.max()),
        rms_after_affine_mas=rms_after,
        affine_absorbed_fraction=raw,
        affine_absorbed_chance=float(chance),
        affine_absorbed_adjusted=float(1.0 - (1.0 - raw) * dof),
        gradient_mas_per_arcmin=grad,
    )


def _write_record(record_dir, name, record):
    os.makedirs(record_dir, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    path = os.path.join(record_dir, f"{name}_{stamp}.json")
    with open(path, "w") as fh:
        json.dump(_jsonable_record(record), fh, indent=2, default=_json_default)
    latest = os.path.join(record_dir, f"{name}_latest.json")
    tmp = latest + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(_jsonable_record(record), fh, indent=2, default=_json_default)
    os.replace(tmp, latest)
    record["record_path"] = path
    return path


def _jsonable_record(record):
    return json.loads(json.dumps(record, default=_json_default))


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)
