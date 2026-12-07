"""Per-field astrometric alignment configuration for the NIRCam reduction --
the single source of truth for HOW each (proposal, observation) is tied to an
absolute reference frame.

SCOPE: NIRCam only.  ``PipelineMIRI.fix_alignment`` and
``PipelineRerunNIRISS.fix_alignment`` still carry their own dispatch and their
own inline policy constants (MIRI keeps a ``_PER_VISIT_SHIFT`` map and a w51
rule; neither writes the component keywords nor runs the staleness guard).
Folding those in is follow-up work -- until then, do not read this file as
repo-wide.  That scope is now answerable in code: ``offsets_channel(prop, field,
instrument='niriss')`` returns ``'none'``, because no correction written into
these tables can reach a NIRISS frame (``TABLE_DRIVEN_INSTRUMENTS``).  MIRI was
in that set until 2026-09-10, when ``PipelineMIRI.fix_alignment`` began
resolving its shift through ``unified_alignment.resolve_shift``.

An entry may be scoped to one instrument (``FieldAlignment.instruments``) when
a proposal's observation number covers data aligned differently per
instrument -- 2221 o002 is both the cloudc NIRCam prime and the brick MIRI
parallel.  ``resolve(..., instrument=...)`` returns such an entry only to a
caller that names that instrument; callers that name none see the unscoped
entries exactly as before.  (MIRI's ``_PER_VISIT_SHIFT`` map, mentioned
above, has been empty since its brick entry moved into that scoped entry.)

This replaces the per-proposal ``if/elif`` chain that used to live inside
``PipelineRerunNIRCAM-LONG.fix_alignment``.  That chain had grown one branch per
field, each with its own table convention, its own reference frame, and in
several cases hardcoded constants -- and, critically, an ``else`` arm that
returned ``(0, 0)``.  Any proposal without an explicit branch was therefore
silently left at the raw ``assign_wcs`` frame with NO alignment at all, while
the m2 astrometry checkpoint happily measured residuals and wrote corrections
into an offsets table that nothing read (arches/2045, quintuplet/2045,
sgrb2/5365, cloudef/2092 obs 005 all sat in this state; a re-tie loop on such a
field re-measures the identical residual forever and never converges).

The configuration here makes that failure impossible to reach silently: a field
either has an entry, or ``resolve()`` returns ``None`` and the caller is
required to say so out loud.

Two orthogonal pieces of information per field
----------------------------------------------

**Reference frame** -- WHICH absolute frame this field is tied to.  Galactic
Centre fields use VIRAC2 (Gaia is the *frame* but far too sparse to be the
reference *catalog* in the GC -- see CLAUDE.md); halo/disk clusters outside the
VVV footprint use Gaia directly.  The frame is therefore configured per field.

**Shift source** -- WHERE the numbers come from:

``TABLE_LOCKED``
    A curated per-visit (or per-exposure) ``Offsets_JWST_Brick<prop>_VIRAC2locked.csv``.
``TABLE_CONSENSUS``
    ``Offsets_JWST_Brick<prop>_consensus.csv``, seeded and upserted by the m2
    astrometry checkpoint.  Carries BOTH row kinds: a per-visit BULK sentinel
    row and sparse per-exposure JITTER rows.
``RECORDED_BULK``
    A bulk offset already measured and recorded here as a constant.  These are
    pure bulk -- no per-exposure jitter term -- and are the entries that pipeline
    step 0 verifies, leaving the recorded constant in place
    (``jwst_gc_pipeline.reduction.bulk_offset_step0``).

Bulk vs jitter
--------------

Every applied shift decomposes into

    total = bulk + jitter

* **bulk** -- the field/visit-level tie to the absolute reference frame.  Large
  (arcseconds when a guide-star acquisition went wrong), known once, and stable.
* **jitter** -- the small per-exposure residual around the visit consensus,
  tens of mas, re-measured every re-tie iteration.

``RECORDED_BULK`` fields are all bulk.  Consensus tables carry the split
explicitly.  Locked tables carry only the total, so the split is *derived* (see
``unified_alignment``) -- in every case the total is preserved exactly.
"""

import os
import re
from dataclasses import dataclass, field as _dc_field
from typing import Dict, Optional, Tuple

import numpy as np

__all__ = [
    'ANY', 'VIRAC2', 'GAIA', 'GNS',
    'TABLE_LOCKED', 'TABLE_CONSENSUS', 'RECORDED_BULK',
    'BulkEntry', 'FieldAlignment', 'resolve', 'lookup_recorded_bulk',
    'ALIGNMENT_CONFIG', 'offsets_channel', 'offsets_table_path',
    'CHANNEL_LOCKED', 'CHANNEL_CONSENSUS', 'CHANNEL_NONE',
    'TABLE_DRIVEN_INSTRUMENTS', 'instrument_has_table_channel',
    'InheritedBulk', 'inherited_bulk', 'roll_blocked_by_locked_table',
    'KNOWN_INSTRUMENTS', 'canonical_instrument', 'instrument_from_frame_name',
    'instrument_for_filter',
]

#: Wildcard for a ``recorded_bulk`` key component (matches any visit / filter).
ANY = '*'

#: Instrument names a :attr:`FieldAlignment.instruments` scope may use.
KNOWN_INSTRUMENTS = frozenset({'nircam', 'miri', 'niriss'})

# ---------------------------------------------------------------------------
# Reference frames
# ---------------------------------------------------------------------------
VIRAC2 = 'VIRAC2'
GAIA = 'Gaia'
GNS = 'GNS'

# ---------------------------------------------------------------------------
# Shift sources
# ---------------------------------------------------------------------------
TABLE_LOCKED = 'locked'
TABLE_CONSENSUS = 'consensus'
RECORDED_BULK = 'recorded_bulk'


@dataclass(frozen=True)
class BulkEntry:
    """One recorded bulk offset.

    ``onsky_mas=False`` (default): ``dra``/``ddec`` are arcsec in the
    Δα-COORDINATE convention that ``adjust_wcs(delta_ra=...)`` consumes, i.e.
    exactly what gets applied.

    ``onsky_mas=True``: ``dra``/``ddec`` are ON-SKY milliarcsec, as measured.
    The RA term is divided by ``cos(dec_ref_deg)`` to convert to the coordinate
    convention; the Dec term is 1:1.  Offsets are stored this way when the
    recorded value came straight off a sky measurement, so the number in this
    file is the number in the audit note.
    """

    dra: float
    ddec: float
    onsky_mas: bool = False


@dataclass(frozen=True)
class InheritedBulk:
    """A per-visit BULK tie borrowed from another band of the same visit.

    Used where one instrument cannot be tied to the reference catalog on its
    own but observes in parallel with one that can: every 10678 visit takes
    NIRCam F212N/F480M and MIRI F770W together, on one guide star, so the
    visit's pointing error is shared.  The MIRI frame receives the donor
    band's consensus BULK row plus a fixed instrument ``differential``.

    Only the donor's BULK sentinel is inherited -- never its per-exposure
    jitter rows.  Those are sparse per-DETECTOR rows (one NIRCam detector's
    exposure 3, say), and averaging them onto a different instrument
    over-weights one detector.

    ``donor_filters`` is an ordered preference: the first band with ANY row
    for the visit is the donor.  The inheriting band follows the donor's
    served frame: a donor with rows but no BULK row (its tie inside tolerance,
    or refused) contributes a zero bulk and only the differential applies.  A
    visit with no donor rows at all (donor not yet checkpointed) inherits
    nothing, and the reducer keeps its own absolute tie for it.

    ``differential`` is (dRA, dDec) ON-SKY milliarcsec, keyed by donor filter:
    what remains between this instrument's raw frame and the donor's corrected
    one.  The RA term is converted to the coordinate convention with
    ``cos(dec_ref_deg)``.

    STALENESS: a donor bulk row that changes after this instrument was reduced
    leaves the reduced frames on the old tie.  ``warn_or_raise_if_stale``
    catches it on a re-run; nothing triggers the re-run.
    """

    donor_filters: Tuple[str, ...]
    differential: Dict[str, Tuple[float, float]]
    dec_ref_deg: float
    #: Skip TweakRegStep for this instrument when every frame inherited.  The
    #: inherited tie IS the absolute tie; an absolute fit on top can only
    #: replace it with this instrument's own, less reliable one.  The relative
    #: frame-to-frame fit is skipped too: it runs after the offsets-table
    #: shift and would cancel the checkpoint's per-exposure rows.  (The name
    #: predates skipping the relative fit.)
    disable_abs_tweakreg: bool = True
    notes: str = ''


@dataclass(frozen=True)
class FieldAlignment:
    """How one (proposal, observation) is aligned."""

    proposal: str
    #: Observation numbers this applies to; ``None`` = every observation of the
    #: proposal.
    fields: Optional[Tuple[str, ...]]
    #: Absolute reference frame (``VIRAC2`` / ``GAIA`` / ``GNS``).
    reference_frame: str
    #: One of ``TABLE_LOCKED`` / ``TABLE_CONSENSUS`` / ``RECORDED_BULK``.
    source: str
    #: ``RECORDED_BULK`` only: ``{(visit, filter): BulkEntry}``, either key
    #: component may be :data:`ANY`.
    recorded_bulk: Dict[Tuple[str, str], BulkEntry] = _dc_field(default_factory=dict)
    #: ``RECORDED_BULK`` only: how to derive the visit key from the filename.
    #: ``'full'`` -> ``jw01979002001``; ``'suffix3'`` -> ``002``.
    visit_key: str = 'full'
    #: ``RECORDED_BULK`` only: reference declination for the on-sky -> coordinate
    #: RA conversion of ``onsky_mas`` entries.
    dec_ref_deg: Optional[float] = None
    #: ``RECORDED_BULK`` only: print a warning when an exposure has no entry
    #: (it is then left at the raw frame).
    warn_on_missing: bool = False
    #: Read per-exposure JITTER rows from the consensus table even when the BULK
    #: comes from somewhere else (a recorded constant).  This is what lets a
    #: field with a hand-measured bulk still run the m2 re-tie loop: bulk stays
    #: fixed and only the small per-exposure term is re-solved each iteration.
    #: Implied for ``TABLE_CONSENSUS`` (its table carries both row kinds).
    consensus_jitter: bool = False
    #: Band whose visit consensus defines this field's internal frame.  The
    #: consensus catalog is dense and already tied to the reference, so it is a
    #: valid frame for every band of the field; the choice is about which band
    #: gives the best-measured consensus.  Usually F212N / F210M / F200W -- bright,
    #: uncrowded enough to centroid well, and present in most GC programs.
    reference_filter: Optional[str] = None
    #: ``{module: InheritedBulk}`` -- modules (``'mirimage'``) whose per-visit
    #: bulk is borrowed from another band's consensus row instead of measured
    #: on their own frames.  Their own table rows still SUM on top, as
    #: residuals.  ``TABLE_CONSENSUS`` only.
    inherit_bulk: Dict[str, InheritedBulk] = _dc_field(default_factory=dict)
    #: When True, the m2 checkpoint ties every filter OTHER than
    #: ``reference_filter`` to ``reference_filter``'s own JWST consensus
    #: catalog (dense, already VIRAC2-framed) instead of to VIRAC2 directly.
    #: ``reference_filter`` itself is unaffected -- it still ties straight to
    #: VIRAC2, and its consensus catalog is what the other filters tie to.
    #: This keeps every band on the SAME frame even when a band's own VIRAC2
    #: tie is refused (a coherent VIRAC2 tie for one band and a refused one
    #: for another leaves the two ~100-200 mas apart on a shared field, e.g.
    #: gc-treasury o063: F212N refused, F480M applied its own VIRAC2 bulk,
    #: bands 226 mas apart).  ``TABLE_CONSENSUS`` only.  See
    #: ``astrometry_checkpoint.resolve_tie_reference`` for the resolution
    #: logic and its staleness/ordering guard.  Off by default: every field
    #: except gc-treasury (10678) keeps its pre-existing, independent
    #: per-filter VIRAC2 tie unchanged.
    tie_through_reference_filter: bool = False
    #: ``TABLE_LOCKED`` only: whether ``fix_alignment`` may apply the per-visit
    #: roll correction (``roll_correction.py``, JWST-GC/data-qa#346) to this
    #: field's frames.  A locked table holds one VIRAC2 shift per module,
    #: solved on frames that still carried the roll, so each shift already
    #: moved its module centre by the roll's displacement there (theta x the
    #: ~90" module-centre lever, ~4 mas per module at a 10" roll).  Rotating
    #: the frames on top of those shifts moves the two module centres a second
    #: time, in opposite directions.  m2 cannot see that inter-module term
    #: (#799) and refuses to correct it above 15 mas (#674).  Set True to start
    #: rolling the field; the locked table must then be rebuilt from the
    #: rolled frames before the field is released.  Consensus-channel and
    #: recorded-bulk fields need no flag: their tables tie each frame to a
    #: visit consensus that carries the same roll, plus one bulk shift per
    #: visit, so no row absorbed a module-centre displacement.
    roll_ready: bool = False
    #: ``TABLE_CONSENSUS``, or ``RECORDED_BULK`` with ``consensus_jitter``
    #: (where the recorded constant plus the table is the correction): the
    #: consensus offsets table is this field's
    #: ONLY per-frame correction, so the MIRI reducer skips TweakRegStep
    #: (relative and absolute) for every association -- what it already does
    #: when every frame inherits its bulk (``InheritedBulk``).  Needed where
    #: Image3's absolute fit ties each frame to the same reference catalog
    #: the m2 checkpoint checks against.  That fit starts from the
    #: fix_alignment-shifted WCS and solves back to its own answer, so the
    #: table's bulk row cancels and m2 reads the same residual after every
    #: regeneration.  gc3571 o001 F560W, 2026-09-10 -> 09-13: applying the
    #: table's (-16.7, -43.0) mas bulk changed the absolute tweakreg shift from
    #: (20.4, -175.6) to (37.1, -132.6) mas, i.e. by exactly the bulk with
    #: the sign flipped, and m2 read the visit consensus ~47 mas off VIRAC2
    #: both times.  With the flag on, a frame whose visit has no row yet sits
    #: at its raw pointing until m2 writes one.
    table_only_tie: bool = False
    #: ``'<field>:<FILTER>'`` entries (e.g. ``'003:F770W'``) naming the
    #: (observation, filter) pairs whose every per-frame catalog is EMPTY
    #: because the detector finds nothing there (MIRI long-wave bands over
    #: faint, mostly extended emission).  For these the per-filter merge writes
    #: a zero-row product instead of stopping, and the m2 checkpoint does not
    #: run on it: there are no sources to register, so the filter is logged as
    #: UNVERIFIED rather than passed, and a record named
    #: ``unverified_empty_<stage>_<FILTER>_o<field>.json`` is written under
    #: ``astrometry_checkpoints/``.  Every pair NOT listed here keeps the
    #: strict behaviour -- an empty filter stops the merge with
    #: ``AllFramesEmptyError`` -- because an all-empty filter elsewhere is
    #: more likely a failed detection run than a faint field.  Add a pair only
    #: after confirming the frames really contain no detections.
    empty_filters: Tuple[str, ...] = ()
    #: ``{filter: (dra_mas, ddec_mas)}`` -- hand-recorded on-sky bulk offsets
    #: (the correction to ADD, the sign ``measure_reference_tie`` reports) that
    #: seed the m2 same-star pairing for a filter whose dense-reference histogram
    #: verifies no tie (issue #819).  A prior is consulted only when that
    #: histogram fails, the result must then pass the pair-excess,
    #: magnitude-stability and cross-filter-coherence checks in
    #: ``visit_consensus._verify_bulk_prior``, and each entry's coherence is
    #: checked against the OTHER entries of the same field, so give every band of
    #: a shared offset its own measured value.  Each value must be within 100 mas
    #: of zero.  Empty by default: no field carries a prior until the policy
    #: question in issue #819 (Q23) is answered.  Provenance of every value
    #: belongs in ``notes``.
    bulk_prior_mas: Dict[str, Tuple[float, float]] = _dc_field(default_factory=dict)
    #: Instruments this entry applies to (``'nircam'`` / ``'miri'`` /
    #: ``'niriss'``), or ``None`` for every instrument.  A scoped entry is
    #: returned only to a caller that NAMES one of these instruments
    #: (:func:`resolve` ``instrument=``), and then wins over an unscoped entry
    #: for the same (proposal, observation).  A caller that does not name an
    #: instrument never sees a scoped entry, so adding one cannot change any
    #: existing answer.  Needed where one proposal's observation number covers
    #: data that must be aligned differently per instrument: 2221 o002 is the
    #: cloudc NIRCam prime (module-locked VIRAC2 table) AND the brick MIRI
    #: parallel, whose frames have no row in that table.
    instruments: Optional[Tuple[str, ...]] = None
    #: Free-text provenance -- why these numbers, measured when/how.
    notes: str = ''

    def __post_init__(self):
        if self.instruments is not None:
            bad = [i for i in self.instruments if i not in KNOWN_INSTRUMENTS]
            if bad or not self.instruments:
                raise ValueError(
                    f"FieldAlignment(proposal={self.proposal!r}, "
                    f"fields={self.fields!r}): instruments={self.instruments!r} "
                    f"must be a non-empty tuple drawn from "
                    f"{sorted(KNOWN_INSTRUMENTS)} (lower case)")

    def matches(self, proposal_id, field, instrument=None) -> bool:
        """Whether this entry covers (proposal, observation[, instrument]).

        ``instrument`` must already be canonical (:func:`canonical_instrument`).
        An instrument-scoped entry never matches a caller that names no
        instrument.
        """
        if str(proposal_id) != self.proposal:
            return False
        if self.instruments is not None and instrument not in self.instruments:
            return False
        return self.fields is None or str(field) in self.fields


# ---------------------------------------------------------------------------
# The configuration
# ---------------------------------------------------------------------------
# RESOLVED 2026-08-04 -- GC FIELDS AND GNS: sickle (3958) was the last field whose
# recorded bulk sat in the GNS frame while ``refnames`` already called it VIRAC2.
# Policy is that GC fields tie to VIRAC2; that tie is now BUILT (a per-exposure
# ``Offsets_JWST_Brick3958_VIRAC2locked.csv``) rather than re-measured by step 0,
# because step 0 refuses to record a fresh tie for a field that already has one.
# The 3958 entry below is now TABLE_LOCKED on VIRAC2 and no longer aspirational.

ALIGNMENT_CONFIG = (

    # -- Galactic Centre: curated VIRAC2-locked per-visit/per-exposure tables --
    FieldAlignment(
        proposal='1182', fields=('004',),
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        notes='brick. Module-locked per-visit tie; see build_virac2_locked_perexp.py.',
    ),
    FieldAlignment(
        proposal='2221', fields=('001', '002'),
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        notes=('brick (001) + cloudc (002). 002 routed here 2026-06-22, replacing '
               'the deprecated F405N-crowdsource frame (~90 mas off Gaia).'),
    ),
    FieldAlignment(
        proposal='2221', fields=('002',), instruments=('miri',),
        reference_frame=VIRAC2, source=RECORDED_BULK,
        visit_key='full', consensus_jitter=True, table_only_tie=True,
        warn_on_missing=True, reference_filter='F2550W',
        recorded_bulk={
            ('jw02221002001', ANY): BulkEntry(0.4307, 7.7395),
            ('jw02221002002', ANY): BulkEntry(1.4407, 3.6195),
        },
        notes=('brick MIRI F2550W: the MIRI parallel of the cloudc NIRCam prime '
               '(2221 o002), reduced under the brick basepath.  It shares the '
               'observation number with the NIRCam entry above but has no row '
               'in that module-locked table, so before this entry '
               '_shift_from_locked raised "module-locked offset match=0" for '
               'every MIRI frame (since #832; issue #1415).\n\n'
               'Unlike the old constant (keyed on regionname == "brick"), this '
               'entry applies to 2221 o002 MIRI frames under ANY basepath. '
               'That is the intended scope: a 2026-12-03 sweep of every tree '
               'found 2221 o002 MIRI only under brick (/blue and /orange); '
               'cloudc\'s MIRI is 2221 o001.\n\n'
               'Roll: roll_corrections.csv has NIRCam-measured 2221 o002 rows '
               '(v001 -0.30", v002 +2.82", data-qa#346).  The NIRCam locked '
               'entry used to defer them for these frames too; this entry is '
               'not locked, so they are now ELIGIBLE (roll_blocked_by_locked_'
               'table is False).  PipelineMIRI.fix_alignment does not apply '
               'them: it rolls a frame only for an inherited bulk, and this '
               'entry is a recorded one.  A regeneration therefore applies the '
               'totals below to unrolled frames -- the configuration they were '
               'measured and verified in.  Only a manual image_roll_wcs / '
               'ensure_roll_correction run would roll these frames, about the '
               'NIRCam pivot 467" away; since a recorded bulk does not subtract '
               'the roll translation, that would move them ~0.7 mas (v001) and '
               '~6.4 mas (v002) from the verified tie -- below its 39 mas '
               'residual, and the per-exposure term m2\'s consensus_jitter '
               'measures and writes back.\n\n'
               'Values are the full fix_alignment shift from _cal, in the '
               'coordinate convention (adjust_wcs delta_ra; on-sky RA term is '
               'x cos(dec) = 0.8769).  Measured 2026-12-03 on the pairwise-'
               'skymatch rerun of the 48 frames that carried the old inline '
               'PipelineMIRI constant (visit 001 (-1.01, +4.12)", visit 002 '
               '(0, 0)): those frames sat 3.85" off VIRAC2, both visits alike. '
               'Offset histogram of 85 detected F2550W sources vs VIRAC2 '
               '(measure_offset, swept): on-sky correction (+1.29, +3.64)"; '
               'phase correlation vs the 2026-09-04 mosaic (29 mas VIRAC2 '
               'tie): 3.84"; adopted on-sky (+1.2633, +3.6195)" = coordinate '
               '(+1.4407, +3.6195)", added to the old constant per visit.\n\n'
               'Cross-check: the NIRCam prime of the same visits (cloudc '
               'Offsets_JWST_Brick2221_VIRAC2locked.csv, 6 bands x 16 rows) '
               'reads visit 001 (+0.487, +7.878)" and visit 002 (+1.495, '
               '+3.765)", i.e. MIRI - NIRCam = (-0.056, -0.138)" and (-0.054, '
               '-0.145)": one shared raw pointing error plus a constant '
               '~150 mas instrument term.  tweakreg (abs_searchrad 0.4") '
               'cannot recover a 3.8" error, which is why the frames kept it.\n\n'
               'Verified 2026-12-04: adjust_wcs(+1.4407", +3.6195") on the 48 '
               'rerun crf, resampled with tweakreg skipped, ties to VIRAC2 '
               'at (+33.6, +19.2) mas = 38.7 mas, contrast 7, 90 sources '
               '(unshifted: 3860 mas).  The Gaia-only cross-check is '
               'inconclusive at 25 um (contrast 2; too few Gaia stars '
               'detected), as it was for the served 2026-09-04 mosaic.\n\n'
               'consensus_jitter lets m2 refine this per exposure; '
               'table_only_tie keeps Image3\'s tweakreg from cancelling those '
               'rows (the gc3571 failure) and matches the tweakreg-skipped '
               'configuration the values were verified in.'),
    ),

    # -- Galactic Centre: m2-checkpoint consensus tables --
    FieldAlignment(
        proposal='4147', fields=None,
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        reference_filter='F212N',
        notes=('sgrc. Per-exposure re-tie; tweakreg is skipped, so without this '
               'the exposures scatter ~2-8 mas around the visit consensus. '
               'DECLARED LOCKED, not consensus: sgrc has a build_virac2_offsets '
               'REGION entry, so its authored table is '
               'Offsets_JWST_Brick4147_VIRAC2locked.csv (96 rows, 8 filters, '
               'builder-shaped) -- and that is the only table on disk. The old '
               'TABLE_CONSENSUS declaration pointed the reducer at a '
               '_consensus.csv the checkpoint never wrote, which is why sgrc '
               'frames came out of a full reduce at RAOFFSET=0.0.'),
    ),
    FieldAlignment(
        proposal='6151', fields=None,
        reference_frame=GAIA, source=TABLE_CONSENSUS,
        reference_filter='F210M',
        notes=('w51. Same class as sgrc; outside the VVV/VIRAC2 footprint, so the '
               'bulk sentinel ties the consensus to gaia_refcat.fits. '
               'reference_filter was F200W, which 6151 does not observe at all '
               '(f140m f162m f182m f187n f210m f335m f360m f405n f410m f480m + '
               'MIRI) -- a band whose consensus cannot define the frame because '
               'it does not exist.  F210M is both present and what '
               'consensus_catalog.reference_filter ranks first for this list; '
               'test_reference_filter_agrees_with_alignment_config now keeps the '
               'two from drifting apart again.'),
    ),
    FieldAlignment(
        proposal='8322', fields=None,
        reference_frame=GAIA, source=TABLE_CONSENSUS,
        reference_filter='F200W',
        notes=('omega Cen (NGC 5139), proposal 8322.  ABSENT until now, which is '
               'the same gap #479 measured on wd1: with no entry every frame '
               'stays at the raw assign_wcs frame -- the 2026-09-12 reduce logged '
               '"RA, DE offset:  0.0 0.0" for every exposure -- and `offsets_channel` '
               "returns 'none', so the m2 checkpoint REFUSES to write the "
               'corrections it measures and the field cannot finish m12 at all. '
               'That is the m92/m4/ngc6397 failure (#589), and omegacen would have '
               'hit it the moment cataloging started.\n\n'
               'GAIA rather than VIRAC2: at (201.70, -47.48) this is nowhere near '
               'the VVV/VIRAC2 bulge footprint, and the field already carries a '
               'pure gaia_refcat.fits -- 115,009 sources, median NN 1.80".  That is '
               'DENSER than the 3" the dense-NN-median rule cares about, so the tie '
               'must come from the sanctioned estimators, not a nearest-neighbour '
               'median; the checkpoint path already enforces that.\n\n'
               'TABLE_CONSENSUS rather than TABLE_LOCKED or RECORDED_BULK: 8322 has '
               'no offsets table at all, so there is nothing to lock to, and a '
               'hand-measured constant is what left m92/m4/ngc6397 unable to write '
               'their per-exposure terms.  Consensus self-bootstraps -- m2 creates '
               'the table with provenance as it measures.\n\n'
               'reference_filter F200W: 8322 observes F115W/F200W/F444W + F405N '
               '(NIRCam) and NIRISS F115W/F200W.  F200W is the band both '
               'instruments share and the one with full 32-frame NIRCam coverage '
               '(F405N and F444W have 8 each), so its consensus is the best-sampled '
               'definition of the frame.\n\n'
               'The second proposal on this field, 12587, is still all '
               'calib_level -1 planning placeholders and gets no entry until it '
               'has data.'),
    ),
    FieldAlignment(
        proposal='1905', fields=('001',),
        reference_frame=GAIA, source=RECORDED_BULK,
        visit_key='suffix3', consensus_jitter=True, reference_filter='F212N',
        dec_ref_deg=-45.856,
        recorded_bulk={
            ('003', ANY): BulkEntry(-2379.0, -1628.4, onsky_mas=True),
        },
        notes=('wd1 obs 001, visit 003 (the eastern third of the mosaic, guide '
               'star S8UV267665, observed 2023-04-05; visits 001/002 are '
               '2023-03-31 on other guide stars) sits (+2.379", +1.628") on '
               'sky from Gaia DR3 and (+2.363", +1.614") from visit 002 on '
               '4307 matched F212N stars (peak contrast 1152).  All 27 cells of '
               'the m2 per-tile grid agree to 2.870-2.903".  Measured '
               '2026-10-09 by the m2 checkpoint against gaia_refcat.fits '
               '(F212N, histogram; F444W reads +2.422", +1.620").\n\n'
               'The checkpoint cannot apply this itself: against a Gaia-only '
               'reference per_tile_ok requires the same-star refinement, which '
               'runs only once the tie is verified small, so a multi-arcsec '
               'visit bulk is refused ("COULD NOT VERIFY ... NOT applying") '
               'on every iteration.  Every wd1 NIRCam mosaic therefore '
               'carried visit 003 2.9" off visits 001/002, doubling the stars '
               'in the overlap.\n\n'
               'This records only the coarse visit-003 pre-shift (correction '
               'sign: reference minus frame).  Visits 001/002 get no recorded '
               'constant.  consensus_jitter=True keeps the TABLE_CONSENSUS '
               'behaviour on top: the m2 checkpoint measures each '
               '(visit, filter) residual against Gaia, which is now tens of mas '
               'for every visit, verifies it with the same-star refinement, and '
               'writes the BULK sentinel + per-exposure jitter rows into '
               'Offsets_JWST_Brick1905_consensus.csv; resolve_shift sums them '
               'with this constant.  Same pattern as cloudef 2092 obs 002.\n\n'
               'Obs 003 keeps the proposal-wide TABLE_CONSENSUS entry below.'),
    ),
    FieldAlignment(
        proposal='1905', fields=None,
        reference_frame=GAIA, source=TABLE_CONSENSUS,
        reference_filter='F212N',
        notes=('wd1 (Westerlund 1). Same class as w51 above: well outside the '
               'VVV/VIRAC2 footprint, so the reference is a pure '
               'gaia_refcat.fits (13074 sources over the footprint, median NN '
               '3.41") and the bulk sentinel ties the consensus to it.\n\n'
               'ABSENT until now, which is what #479 measured: with no entry '
               'every frame stayed at the raw assign_wcs frame and any offsets '
               'table written for the field was read by nothing.  Measured '
               '2026-08-24 on the per-filter m7 catalogs (NOT the merged '
               "catalog -- its skycoord_* columns carry other stars' positions "
               'while PR #300 is open, which manufactured a spurious 2.883" '
               'peak that survived the issue-158 window sweep):\n\n'
               '    all 11 filters, A-B against gaia_refcat.fits\n'
               '      east half   27.6 - 33.2 mas   contrast up to 383\n'
               '      west half   49.3 - 62.0 mas   contrast up to 285\n\n'
               'So the ~40 mas bulk this issue reports is real and consistent '
               'across every band.  A single bulk entry does NOT make the field '
               'clean -- there is a ~20 mas east-west gradient underneath it, '
               'so expect a residual of roughly +/-10 mas after this lands.  It '
               'is registered anyway because ~10 mas beats ~40 mas and because '
               'an unregistered field silently discards every correction the '
               'checkpoint measures; the gradient is tracked separately.\n\n'
               'reference_filter F212N: present in 1905 (f115w f150w f164n '
               'f187n f200w f212n f277w f323n f405n f444w f466n) and what '
               'consensus_catalog.reference_filter ranks first for that list, '
               'so test_reference_filter_agrees_with_alignment_config holds.\n\n'
               'fields=None covers both nircam obsids (001 and 003).  '
               'fields.yaml names a reference_catalog for 001 only; 003 falls '
               'back to the same gaia_refcat.fits in the field tree.'),
    ),
    FieldAlignment(
        proposal='2045', fields=('001',),
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F212N',
        notes=('arches. Had NO alignment source at all: 2045 was absent from the '
               'old dispatch, so every frame fell to the else and got (0,0) while '
               'the m2 checkpoint wrote an 86-row consensus table nothing read. '
               'The re-tie loop returned 86 corrections on three consecutive '
               'iterations because the corrections never reached the frames.'),
    ),
    FieldAlignment(
        proposal='2045', fields=('003',),
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        reference_filter='F212N',
        notes=('quintuplet. Same 2045 dispatch gap as arches, but a DIFFERENT '
               'table: quintuplet has a build_virac2_offsets REGION entry and a '
               '24-row builder-shaped VIRAC2locked table on disk (visit '
               'jw02045003001, F212N+F323N), whereas arches has neither and only '
               'a checkpoint-written consensus table. Same proposal, two sources '
               '-- which is why these are separate per-observation entries.'),
    ),
    FieldAlignment(
        proposal='10678', fields=None,
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F212N',
        # OFF until most tiles' F212N m2 has settled (2026-10-02: 43 of 68
        # had not, and each of those would stop at F480M m2 with
        # ReferenceFilterNotSettledError).  Turning it on is a one-line PR.
        tie_through_reference_filter=False,
        notes=('gc-treasury (GC Treasury, 139 planned observations over '
               '~1668 exposure-level MAST rows, none executed yet; #413).  '
               'Registered BEFORE any delivery: a field absent here reduces '
               '"successfully" at the raw assign_wcs frame while the m2 '
               'checkpoint -- the second merge iteration, where every '
               'exposure is re-measured against its visit consensus -- writes '
               'corrections into offsets/Offsets_JWST_Brick10678_consensus.csv, '
               'which nothing would read (the 1939/sgra failure class, '
               '~14.8" off).  Proposal-wide (fields=None) because all '
               '139 observations are one field; fields.yaml claims them with '
               'a wildcard for the same reason.  Gaia defines the absolute '
               'frame and VIRAC2 is the reference catalog, per the GC rule.  '
               'Every visit observes F212N+F480M (+MIRI F770W in parallel); '
               'F212N is what consensus_catalog.reference_filter ranks first '
               'for that list.  The table of per-exposure consensus '
               'coordinates, offsets/Offsets_JWST_Brick10678_consensus.csv, '
               'does not exist yet: the m2 checkpoint creates it and updates '
               'it in place on the first reduce.  '
               'tie_through_reference_filter (mechanism added 2026-09-27, '
               'shipped OFF 2026-10-02 pending F212N settlement): F212N '
               'and F480M each used to tie straight to VIRAC2 independently, '
               'so a tile where one band\'s tie was refused (o063: F212N '
               'refused, F480M applied its own VIRAC2 bulk of (-171,-147) '
               'mas) left the two bands 226 mas apart on the same sky.  '
               'F480M now ties to F212N\'s own JWST consensus catalog '
               'instead of to VIRAC2, so the two bands stay on the same '
               'frame whether or not F212N\'s VIRAC2 tie was itself applied.'),
        inherit_bulk={
            'mirimage': InheritedBulk(
                donor_filters=('F212N',),
                differential={'F212N': (81.7, 43.6)},
                dec_ref_deg=-28.79,
                notes=('MIRI F770W is the parallel of every NIRCam visit (one '
                       'guide star), and its own tie to VIRAC2 is unreliable: '
                       'tweakreg (0.4" abs_searchrad) cannot reach the 5-20" '
                       'visit errors (o040 20.1", o100 10.5", o041 5.5"; '
                       '#956) and left 16 tiles unmoved.  Measured '
                       '2026-09-24 over the 66 F770W tiles: MIRI raw '
                       'pointing error = (crf - cal GWCS shift at the '
                       'detector centre, median of 6 frames) + (tile i2d -> '
                       'Gaia+VIRAC2 swept offset histogram).  Minus the donor '
                       'BULK row (on-sky, at the row\'s prov_dec_deg) that '
                       'leaves a common term: F212N (+81.7, +43.6) mas, N=52, '
                       'per-axis sigma (9.1, 5.6), error of the median ~(1.6, '
                       '1.0); F480M (+83.2, +41.2), N=43, sigma (7.8, 4.7).  '
                       'After removing it the per-visit residual is median '
                       '8.0 mas, p90 14.7, max 27.4 (F212N).  It includes a '
                       '(+49.4, -0.3) mas term that the NIRCam crf WCS '
                       'carries relative to its cal and that is not in the '
                       'table; against the raw NIRCam frame the MIRI-NIRCam '
                       'differential is ~(+33, +43) mas.  The o040/o041/o100 '
                       'visits fall on the same common term to <20 mas.  '
                       'F212N ONLY (maintainer: MIRI inherits from F212N '
                       'until a MIRI-only reference exists): MIRI then '
                       'registers to the served F212N frame even where that '
                       'frame\'s VIRAC2 tie was refused (o063 o077 o105 o109 '
                       'o111 o113 o116, #957); an F480M fallback would put '
                       'MIRI on VIRAC2 there but up to ~225 mas off F212N '
                       '(o063).  Since #986 the whole TweakRegStep is '
                       'skipped on these frames.  F770W per-exposure rows '
                       'written by m2 before #986 were measured on '
                       'tweakreg-shifted crf and are invalid on post-#986 '
                       'frames: remove every F770W row (o071 exp1-6, o078 '
                       'exp6, o114 exp4-6 as of 2026-09-27) before the first '
                       'post-#986 regen.  The 2026-09-24 differential was '
                       'measured on frames without the field roll (#1102).  '
                       'The roll moves MIRI by 26-53 mas per visit, so '
                       'resolve_shift subtracts the translation each frame '
                       'carries (#1402).')),
        },
    ),
    FieldAlignment(
        proposal='5365', fields=None,
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        reference_filter='F212N',
        roll_ready=True,
        notes=('sgrb2. Absent from the old dispatch -> unaligned, while its '
               'builder-written VIRAC2locked table holds 264 real rows across 11 '
               'filters (median |offset| ~126 mas) that nothing read. 14 filter '
               'directories, so the reference band matters most here. '
               'roll_ready=True (2026-10-29, #790): frames regenerated from now on '
               'carry the 9.57" data-qa#346 roll; the locked table is then rebuilt '
               'from the rolled frames (build_virac2_offsets --region sgrb2 '
               '--per-module) and the frames regenerated again before release.'),
    ),
    FieldAlignment(
        proposal='1939', fields=('001',),
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        reference_filter='F212N',
        notes=('sgra. Same dispatch gap as arches/sgrb2/gc2211, and the largest '
               'consequence of it measured so far: 1939 was absent from the '
               'registry, so every exposure stayed at the raw assign_wcs frame '
               'while Offsets_JWST_Brick1939_VIRAC2locked.csv (36 rows, 3 '
               'filters, m2-written 2026-07-28) went unread.  The table asks for '
               'dra ~10.25" / ddec ~11.85" -- on-sky (8.96", 11.85"), |off| '
               '~14.8" -- and every mosaic on disk is off by exactly that: '
               'F115W/F212N/F405N, nrca/nrcb/merged all read 14.83" +/- 0.01" in '
               'the same direction, agreeing between dense VIRAC2 and sparse '
               'Gaia to a few mas (measured 2026-08-06, offset-histogram with '
               'window sweep; peak at w=30" so window_edge_fraction ~0.49, not a '
               'footprint ridge).  sgra observes F115W+F212N+F405N; F212N is '
               'what consensus_catalog.reference_filter ranks first for that '
               'list.  Frames must be regenerated from _cal -- fix_alignment is '
               'idempotent on a baked RAOFFSET, so re-applying on top of the '
               'stale shift would not correct them.'),
    ),
    FieldAlignment(
        proposal='2211', fields=None,
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        reference_filter='F200W',
        notes=('gc2211. OBSERVATION 023 IS JUNK: all four of its exposures have '
               'tracking errors and are listed in exposure_exclusions.py (#484), '
               'so no 023 row here ever reaches a frame. 028/046/049/050 are '
               'unaffected. '
               'Absent from the old dispatch -> unaligned, so its '
               'Offsets_JWST_Brick2211_VIRAC2locked.csv (per-exposure, m2-written, '
               'arcsecond-scale ties) was read by nothing. Five observations '
               '(023/028/046/049/050) that all reduce to visit001 and reuse vgroup '
               'ids, so the table separates them by Visit -- one proposal-wide entry '
               'covers all five. Rebuild is pending --per-module + Vgroup -- '
               'PER-MODULE, because per-DETECTOR rows for this table are a '
               'separate open question: #744 posed that fork (one 23 mas nrca3 '
               'correction pooled onto the four detectors of the module) and is '
               'carried unresolved as item 6 of #792. #697 (2026-09-06) refused '
               'a per-detector CALIBRATION TERM derived across observations, '
               'which is not what item 6 asks for -- so it neither settles nor '
               'blocks it. o049 exposure 4 is deliberately NOT excluded '
               '(exposure_exclusions.py), so the 23 mas is uncorrected today.'),
    ),
    # cloudef MIRI (obs 004/006/008).  Registered 2026-09-11, the day the MIRI
    # data was first reduced -- it had never been downloaded, so there was
    # nothing to register before.  Until this entry existed the m2 checkpoint
    # measured real corrections and refused them with "alignment_config declares
    # NO table-driven correction channel for this field", which is the
    # field-shaped refusal (an operator CAN fix it here), not the
    # instrument-shaped one that #832 removed for MIRI.
    #
    # Frame is VIRAC2, matching the cloudef NIRCam entries above: the two
    # instruments observe the same sky, and a MIRI tie to a different frame
    # would split the field's own astrometry.
    #
    # TABLE_CONSENSUS rather than TABLE_LOCKED: the shared 2092 VIRAC2locked
    # table carries jw02092005001 and jw02092002001 NIRCam rows only, with
    # nothing for the MIRI observations, so there is nothing to lock to.  The m2
    # visit-consensus re-tie bootstraps its own rows with provenance.
    #
    # Anchor is F770W.  Only F770W and F2100W were observed; F770W is the
    # shorter of the two and so the closer to VIRAC2's Ks, and at 21 um the
    # field is dust-emission dominated with far fewer point sources.
    FieldAlignment(
        proposal='2092', fields=('004', '006', '008'),
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F770W',
        notes=('cloudef MIRI (F770W + F2100W, observations 004/006/008; 152 crf '
               'per band). Reduced for the first time 2026-09-11 -- the MIRI '
               'half of 2092 had never been downloaded, which is why no entry '
               'existed. Supplies the FRAME, the F770W anchor and the write '
               'channel. Consensus rather than locked because the shared 2092 '
               'VIRAC2locked table has NIRCam rows only. The NIRCam half of '
               'this field is obs002 (RECORDED_BULK) and obs005 (TABLE_LOCKED), '
               'both entries above.'),
    ),
    FieldAlignment(
        proposal='2092', fields=('005',),
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        reference_filter='F210M',
        notes=('cloudef obs005. Only obs002 had a branch in the old dispatch, so '
               'obs005 fell through to the else -- even though the shared 2092 '
               'VIRAC2locked table already carries 32 jw02092005001 rows across '
               'all four filters. No F212N in this program, so the reference band '
               'is F210M.'),
    ),

    # -- Recorded bulk offsets (pure bulk, no jitter term) --
    FieldAlignment(
        proposal='2092', fields=('002',),
        reference_frame=VIRAC2, source=RECORDED_BULK,
        visit_key='suffix3', consensus_jitter=True, reference_filter='F210M',
        recorded_bulk={
            ('002', ANY): BulkEntry(0.098, -0.171),
        },
        notes=('Cloud E/F obs002, a 2-visit mosaic. visit002 - visit001 = '
               '(dRA -98, dDec +171) mas measured on 277 matched stars in the '
               'F480M nrcblong overlap (2026-06-10); a PURE translation '
               '(gradients <=0.3 mas/arcsec). Brings visit 002 onto visit 001; '
               'the absolute zero point comes from the subsequent tie.'),
    ),
    # sickle MIRI (3958 observations 001 and 002, jointly registered as the
    # single field '001-002' -- the two pointings sit 58" apart and overlap, so
    # they are cataloged together).  The NIRCam entry below deliberately covers
    # only obs 007 and says so; that left MIRI with no entry at all, and the m2
    # checkpoint refused to write a correction it could not route:
    #
    #   astrom checkpoint [m2] F770W/mirimage: measured 6 real correction(s) for
    #   proposal 3958 observation 001-002, but alignment_config declares NO
    #   table-driven correction channel for this field
    #
    # WHAT THIS ENTRY DOES.  It supplies the FRAME (VIRAC2) and the F770W
    # anchor, which is what the rest of the checkpoint reads -- and, since
    # 2026-09-10, the write channel too: ``offsets_channel(...,
    # instrument='miri')`` now answers CHANNEL_CONSENSUS here, because
    # ``PipelineMIRI.fix_alignment`` resolves its shift through
    # ``unified_alignment.resolve_shift`` (TABLE_DRIVEN_INSTRUMENTS).  Before
    # that an above-floor MIRI correction refused outright, naming the reducer
    # rather than a missing entry.
    #
    # TABLE_CONSENSUS, not TABLE_LOCKED: the authored table
    # Offsets_JWST_Brick3958_VIRAC2locked.csv is 120 rows over the five NIRCam
    # bands (F187N/F210M/F335M/F470N/F480M, 24 exposures each) and carries no
    # MIRI rows at all, so there is nothing for MIRI to lock to.  The m2
    # visit-consensus re-tie bootstraps its own table with provenance.
    #
    # Frame is VIRAC2, matching the NIRCam entry -- the two instruments observe
    # the same sky and a MIRI tie to a different frame would put the field's own
    # bands in disagreement.
    #
    # Anchor is F770W, and it CANNOT be the NIRCam entry's F210M.
    # `promote_reference_filter` resolves the anchor's consensus under the
    # OBSERVATION's token, and obs 001/002 are MIRI-only:
    #
    #     _o007       f210m_o007_consensus.fits        exists
    #     _o001-002   f770w_o001-002_consensus.fits    exists
    #                 f210m_o001-002_consensus.fits    cannot exist -- F210M is
    #                                                  not observed in 001/002
    #
    # An F210M anchor here would raise FileNotFoundError on a checkpoint that can
    # never run.  The anchor is per OBSERVATION, not per field: the two tokens
    # have disjoint band sets.
    #
    # obs 003 is NOT here on purpose.  Those frames live in the sickle tree but
    # 3958/003 is registered to BRICK in fields.yaml (obsids miri: ['003']), and
    # its pointing is 394" from 001/002 -- different sky, a different field's
    # deliverable.
    FieldAlignment(
        proposal='3958', fields=('001-002', '001', '002'),
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F770W',
        notes=('sickle MIRI (F770W/F1130W/F1500W, obs 001+002 jointly '
               'registered as 001-002; 10 crf per band). Registered 2026-09-01 '
               'after the m2 checkpoint refused to route 6 measured corrections '
               'for want of a channel. Supplies the FRAME and the F770W anchor; '
               'and, since 2026-09-10, the write channel: PipelineMIRI.'
               'fix_alignment resolves through unified_alignment.resolve_shift '
               '(TABLE_DRIVEN_INSTRUMENTS). Consensus rather than locked '
               'because the VIRAC2locked table is NIRCam-only (120 rows, 5 '
               'bands, no MIRI). The single-observation spellings are included '
               'so a per-obs run resolves the same way as the joint one. obs '
               '003 belongs to brick, not sickle.'),
    ),
    FieldAlignment(
        proposal='3958', fields=('007',),
        reference_frame=VIRAC2, source=TABLE_LOCKED,
        reference_filter='F210M',
        notes=('sickle NIRCam (observation 007; the 3958 MIRI data are obs 001 '
               'and are NOT covered by this entry). Carried out the VIRAC2 '
               're-measurement this module\'s docstring slated it for: GC policy '
               'is that GC fields tie to VIRAC2, and this field was the last one '
               'still recorded in the GNS frame while ``refnames`` already called '
               'it VIRAC2.\n'
               '\n'
               'Same class as sgrc/quintuplet/sgrb2: sickle now has a '
               'build_virac2_offsets REGION entry, so its authored table is '
               'Offsets_JWST_Brick3958_VIRAC2locked.csv (120 rows, 5 filters, '
               '24 exposures each, builder-shaped, per-exposure). LOCKED rather '
               'than RECORDED_BULK because a per-exposure table exists: the '
               'route to VIRAC2 for an already-tied field is to BUILD the VIRAC2 '
               'table, not to blank the recorded bulk and re-measure -- step 0 '
               'refuses the latter ("the field is tied; this (visit, band) is '
               'not"), which is what an empty ``recorded_bulk`` attempt hit.\n'
               '\n'
               'The former GNS bulk was per-filter and near-constant -- F187N '
               '(-89.7,-34.2), F210M (-88.5,-34.5), F335M (-89.5,-33.2), F470N '
               '(-91.4,-33.9), F480M (-90.6,-33.1), default (-90.0,-34.0) mas, '
               'agreeing across filters to <3 mas. Those numbers are deliberately '
               'NOT carried over: they are GNS-frame values and re-using them '
               'against VIRAC2 would bake in the frame difference as if it were '
               'an astrometry correction. The measured GNS->VIRAC2 frame shift is '
               '(+71.74,-70.09) mas (std 1.5/1.45, range <4.8 mas across all five '
               'filters) -- a coherent frame offset, not a per-filter defect.\n'
               '\n'
               'Unlike the previous GNS entry, this DOES change pixels -- sickle '
               'needs re-reduction and re-cataloging.'),
    ),
    FieldAlignment(
        proposal='1979', fields=None,
        reference_frame=GAIA, source=RECORDED_BULK,
        # The recorded bulk is a hand-measured CONSTANT, so it has no
        # exposure axis and `offsets_channel` returned 'none' -- with which
        # the m2 checkpoint REFUSES to write the per-exposure corrections it
        # measures, because they would land in a table fix_alignment never
        # reads.  That refusal blocked this field's m12 finalize outright.
        # `consensus_jitter` routes ONLY the small per-exposure term to the
        # consensus table and leaves the recorded bulk untouched, which is
        # exactly what a hand-measured-bulk field needs.  cloudef 2092/002 is
        # the precedent already in this file.
        consensus_jitter=True,
        visit_key='full', dec_ref_deg=-26.427, warn_on_missing=True,
        # ONE bulk per visit: F150W2 and F322W2 are simultaneous SW/LW frames
        # of the same pointing, so they need the same shift.  Each value is the
        # 2026-07-11 per-filter constant + the consensus table's bulk row +
        # the m2 tie measured on top of both (5-parameter Gaia refcat, frames
        # re-reduced 2026-12-06), averaged over the two bands; the two bands'
        # totals agree to <=1.7 mas in each visit (JWST-GC/data-qa#390, #857):
        #   o002  F150W2 (-66.92, +12.28)   F322W2 (-65.86, +13.95)
        #   o003  F150W2 (-2042.68, +425.91) F322W2 (-2041.02, +426.59)
        # The 07-11 per-filter constants differed by (-547.6, +92.4) mas (o002)
        # and pulled the bands apart by that much at the m7 cross-filter gate.
        recorded_bulk={
            ('jw01979002001', 'F150W2'): BulkEntry(-66.4, 13.1, onsky_mas=True),
            ('jw01979002001', 'F322W2'): BulkEntry(-66.4, 13.1, onsky_mas=True),
            ('jw01979003001', 'F150W2'): BulkEntry(-2041.9, 426.3, onsky_mas=True),
            ('jw01979003001', 'F322W2'): BulkEntry(-2041.9, 426.3, onsky_mas=True),
        },
        notes=('M4 (o002 + o003="M-4-shift"): halo cluster outside VIRAC2/VVV. '
               'Audit 2026-07-11: fell through to the else and sat ~2" off Gaia. '
               'Re-measured 2026-12-07 (data-qa#390): one Gaia bulk per visit, '
               'the same for SW (F150W2) and LW (F322W2); o002 is 67 mas and '
               'o003 2.09" from the raw frame.  ngc6397 (field 001) shares this '
               'proposal and has no recorded entry: its bulk is the consensus '
               'table row alone.'),
    ),
    # ngc6334 -- the Cat's Paw, imaged by TWO proposals over the SAME sky: 6778
    # (3 visits; F090W/F187N/F200W/F277W/F335M/F470N, 450 crf) and 7213 (2 visits;
    # F115W/F162M/F182M/F200W/F356W/F405N/F444W/F470N, 800 crf).  Both were absent
    # from this registry, so every exposure of both stayed at the raw assign_wcs
    # frame -- the same dispatch gap that left sgra/1939 ~14.8" out of place.  The
    # 2026-07-10 audit measured the consequence here as per-filter offsets off the
    # channel anchors: F115W 63, F162M 61, F182M 66 mas (F405N 67 mas).
    #
    # Neither proposal has an offsets table, so there is nothing to LOCK to and
    # the bulk cannot be a recorded constant: TABLE_CONSENSUS is the
    # self-bootstrapping mode, and the m2 checkpoint writes the table (with
    # provenance) as it measures.  reference_frame is VIRAC2 -- the field's
    # refcat is VIRAC2-dominated (22236 VIRAC2 + 1403 GaiaDR3 of 23639 rows at
    # epoch 2026.30), so VVV disk coverage reaches this longitude and Gaia is far
    # too sparse to be the catalog here, exactly as in the GC fields.
    #
    # reference_filter comes from `consensus_catalog.reference_filter`, which
    # ranks a field's bands by closeness to VIRAC2 in wavelength and in which
    # stars they leave unsaturated -- NOT from picking the band the two proposals
    # happen to share.  It answers F187N for 6778 and F182M for 7213, and
    # `test_the_formula_reproduces_the_hand_set_reference_filters` requires the
    # config to agree with it, so that the m2 consensus catalog and the reducer
    # anchor to the same band.
    FieldAlignment(
        proposal='6778', fields=('001',),
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F187N',
        notes=('ngc6334 (Cat\'s Paw), 3 visits, 450 crf over 6 bands. Registered '
               '2026-09-01 after the field was found absent from ALIGNMENT_CONFIG '
               'entirely -- unregistered means the raw assign_wcs frame, and the '
               '2026-07-10 audit had already flagged 61-67 mas per-filter offsets '
               'off the channel anchors. No offsets table exists for 6778, so the '
               'bulk is bootstrapped by the m2 visit-consensus re-tie rather than '
               'locked to a table. Shares sky and the F200W/F470N bands with '
               '7213.'),
    ),
    FieldAlignment(
        proposal='7213', fields=('001',),
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F182M',
        notes=('ngc6334, the SECOND proposal on the same sky as 6778: 2 visits, '
               '800 crf over 8 bands. Registered 2026-09-01 for the same reason '
               'and in the same mode. Kept as its own entry because '
               'reference_frame is per-PROPOSAL (it names the offsets table), so '
               'the two programs cannot share one row even though they image one '
               'field -- the same split brick carries for 1182 and 2221.'),
    ),
    FieldAlignment(
        proposal='9438', fields=('005', '006'),
        # VIRAC2, not Gaia: these two pointings sit inside the VVV bulge and
        # their own refcats are VIRAC2-dominated -- crowded_l3 49502 VIRAC2 vs
        # 2720 GaiaDR3, g007 44392 vs 3541 -- so Gaia is far too sparse to be
        # the catalog here, exactly as in the GC fields.  The other five 9438
        # pointings are outside the footprint and stay Gaia.
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F210M',
        notes=('9438 (Schlafly) o005 = G007.470+00.050 (l=+7.46, b=+0.06) and '
               'o006 = crowded_l3 (l=+3.00, b=+0.00): the two pointings of this '
               'seven-field program that fall inside the VVV bulge footprint, so '
               'they tie to VIRAC2 like the GC fields.  TABLE_CONSENSUS rather '
               'than TABLE_LOCKED because 9438 is NEW -- there is no '
               'build_virac2_offsets region entry and no locked table on disk, '
               'and seed_offsets_table_from_consensus builds its own from the m2 '
               'consensus.  Consensus also keys by (visit, filter, exposure, '
               'module, vgroup), so a per-exposure residual is expressible; '
               'RECORDED_BULK has no exposure axis and is what leaves m92/m4/'
               'ngc6397 unable to correct at all (#589).'),
    ),
    FieldAlignment(
        proposal='9438', fields=('001', '002', '003', '004', '007'),
        reference_frame=GAIA, source=TABLE_CONSENSUS,
        reference_filter='F210M',
        notes=('9438 o001/002/003/004/007 = G028.320, G033.007, G040.954, '
               'G054.093 and crowded_l20, at l = 28, 33, 41, 54 and 20 deg.  All '
               'lie OUTSIDE the VVV footprint (checked per pointing from its own '
               'galactic coordinates), so Gaia is both frame and catalog here, '
               'the same regime as w51/wd1/wd2.  Expect the w51 caveats to '
               'apply: against a Gaia-ONLY refcat the per-tile map is noise and '
               'measure_reference_tie falls back to the same-star refinement '
               '(#411, #263), and the m7 cross-filter local map may not populate '
               'at all on a mosaic-scale field (#565).'),
    ),
    FieldAlignment(
        proposal='1334', fields=None,
        reference_frame=GAIA, source=RECORDED_BULK,
        # The recorded bulk is a hand-measured CONSTANT, so it has no
        # exposure axis and `offsets_channel` returned 'none' -- with which
        # the m2 checkpoint REFUSES to write the per-exposure corrections it
        # measures, because they would land in a table fix_alignment never
        # reads.  That refusal blocked this field's m12 finalize outright.
        # `consensus_jitter` routes ONLY the small per-exposure term to the
        # consensus table and leaves the recorded bulk untouched, which is
        # exactly what a hand-measured-bulk field needs.  cloudef 2092/002 is
        # the precedent already in this file.
        consensus_jitter=True,
        visit_key='full', dec_ref_deg=43.139, warn_on_missing=True,
        recorded_bulk={
            ('jw01334001001', 'F090W'): BulkEntry(-1832.1, -708.2, onsky_mas=True),
            ('jw01334001001', 'F150W'): BulkEntry(-1853.5, -710.6, onsky_mas=True),
            ('jw01334001001', 'F277W'): BulkEntry(-1852.1, -711.7, onsky_mas=True),
            ('jw01334001001', 'F444W'): BulkEntry(-1852.7, -710.7, onsky_mas=True),
        },
        notes=('M92 (o001): halo cluster outside VIRAC2/VVV. A PURE per-visit '
               'shift -- all 4 filters agree to <20 mas -- but kept keyed per '
               'filter for symmetry with M4.'),
    ),
    # gc1266 -- MIRI imaging from program 1266 (Garcia Marin), four pointings
    # around Sgr A* registered together as the gc1266 field.  Same shape and
    # same purpose as the sickle MIRI entry above: it supplies the FRAME
    # (VIRAC2, the GC policy frame, matching sgra/sgrb2/sgrc/gc2211 which look
    # at the same sky) and the F560W anchor -- and, since 2026-09-10, the WRITE
    # channel: ``offsets_channel(..., instrument='miri')`` answers
    # CHANNEL_CONSENSUS here because ``PipelineMIRI.fix_alignment`` resolves its
    # shift through ``unified_alignment.resolve_shift``
    # (TABLE_DRIVEN_INSTRUMENTS).  Registered up front, which turned out to
    # matter: this is the field that forced the channel open.
    #
    # MEASURED 2026-09-10, first m2 run.  Two of the four observations are
    # grossly off VIRAC2 and two are fine:
    #
    #     obs   band    tie vs dense VIRAC2      vs sparse Gaia    bulk_source
    #     004   F560W   4280.1 mas (-684,+4225)  4261.9 mas        histogram
    #     009   F560W   5699.0 mas (-2285,+5221) 5688.7 mas        histogram
    #     008   F560W     10.0 mas                                 same-star
    #     010   F560W     12.8 mas                                 same-star
    #     008   F770W      8.4 mas                                 same-star
    #     010   F770W     13.3 mas                                 same-star
    #
    # The two large ties are REAL despite reading `bulk_source='histogram'`.
    # That flag warns of the histogram-vs-dense bias, which is a property of a
    # DENSE reference's correlated wrong-pair background and is a 5-100 mas
    # effect; it cannot reproduce on a SPARSE reference, and here sparse Gaia
    # independently agrees to 18 and 10 mas.  The window sweep says the same:
    # the 3" window reads contrast 4 (noise -- it cannot contain a 4" offset)
    # and the 10" window contrast 107, the "offset >> window" signature, with
    # window_edge_fraction 0.43/0.57 rather than the ~1 of a window-edge
    # artifact.  same-star refused on exactly these two because a 4-5" tie
    # exceeds its pairing tolerance -- the fallback is circular, so read the
    # sparse cross-check, not the flag, when the two disagree this far.
    #
    # TABLE_CONSENSUS, not TABLE_LOCKED: nothing has been measured for this
    # program yet, so there is no authored table to lock to; the m2
    # visit-consensus re-tie bootstraps its own with provenance.
    #
    # Anchor is F560W.  MIRI has one pixel scale, so the anchor choice is about
    # which band gives the best-measured consensus, and F560W is both the
    # closest of the three to VIRAC2's Ks (2.15 um) and the one that detects
    # the most stars -- the longer MIRI bands are dust-emission dominated in
    # the CMZ.  All four observations are listed; the anchor resolves under the
    # OBSERVATION's token and every observation carries all three bands.
    FieldAlignment(
        proposal='1266', fields=('004', '008', '009', '010'),
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F560W',
        # Image3 tweakreg re-solved the table's sub-arcsecond rows away
        # (#835): o008 and o010 F770W read the same 8.37 / 13.31 mas tie at m2
        # after the row was applied and the frames regenerated, while o004 and
        # o009 (4.3 and 5.7 arcsec, beyond the search radius) did respond.
        table_only_tie=True,
        notes=('gc1266 MIRI imaging (F560W/F770W/F1130W, obs 004/008/009/010 '
               '-- four separate pointings spanning 2.87 arcmin about '
               '(266.43624, -29.01889), footprints measured from the MAST '
               's_region polygons 2026-09-07). Registered 2026-09-07 with the '
               'field itself. Supplies the FRAME, the F560W anchor and -- since '
               '2026-09-10 -- the write channel, PipelineMIRI.fix_alignment '
               'having learned to resolve through unified_alignment.'
               'resolve_shift (TABLE_DRIVEN_INSTRUMENTS). Consensus rather '
               'than locked '
               'because nothing has been measured for 1266 yet. The program is '
               'an IFU program; only its MIRI/IMAGE products are this '
               "pipeline's business."),
    ),
    # gc3571 -- MIRI imaging of the CMZ from program 3571 (Yusef-Zadeh), five
    # tiles around Sgr A*.  Identical reasoning to the gc1266 entry above,
    # plus table_only_tie: Image3's absolute tweakreg cancelled o001's m2 bulk
    # row on regeneration (see FieldAlignment.table_only_tie).
    FieldAlignment(
        proposal='3571', fields=('001', '003', '004', '005', '016'),
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F560W',
        table_only_tie=True,
        # Every per-frame catalog of these pairs has 0 rows (daofind finds no
        # detections in any of the 8 frames; o003 cycle 3 m12 finalize 49062228
        # died on them, 2026-11-03; o016 cycle 4 m12 finalize 50628029 on
        # 2026-11-10, where 81-83% of pixels carry the SATURATED DQ bit while
        # F560W/F1000W keep ~700-1100 rows per frame).  Confirmed pair by pair
        # from the m2 per-frame catalogs, not inferred from the filter.
        empty_filters=('003:F770W', '003:F1280W', '003:F1500W', '004:F770W',
                       '016:F770W', '016:F1280W', '016:F1500W'),
        notes=('gc3571 MIRI imaging (F560W/F770W/F1000W/F1280W/F1500W, obs '
               '001/003/004/005/016 = Tiles 1/2/3/4/6, five adjoining '
               'pointings spanning 3.22 arcmin about (266.41973, -29.00509), '
               'footprints measured from the MAST s_region polygons '
               '2026-09-07; Tile-5 was never delivered, which is why the '
               'observation numbers are listed and not wildcarded). Registered '
               '2026-09-07 with the field itself. Supplies the FRAME (VIRAC2) '
               'the F560W anchor and (since PR #832) the write channel, exactly as gc1266 '
               'above.'),
    ),
    # gc9257 -- NIRCam + NIRISS imaging of the nuclear star cluster (program
    # 9257, PI Do, target NSC_CENTRAL), one observation delivered 2025-09-10.
    # Registered 2026-09-17 with the field itself, BEFORE the first reduce, for
    # the reason the 10678 entry above spells out: a field absent from this
    # table reduces "successfully" at the raw assign_wcs frame while the m2
    # checkpoint writes corrections into an offsets table nothing reads, which
    # is how 1939/sgra shipped ~14.8" off with every internal gate green.
    FieldAlignment(
        proposal='9257', fields=('001',),
        reference_frame=VIRAC2, source=TABLE_CONSENSUS,
        reference_filter='F212N',
        notes=('gc9257. Galactic Centre, so Gaia defines the absolute frame and '
               'VIRAC2 is the reference catalog, per the GC rule. Consensus '
               'rather than locked because nothing has been measured for 9257 '
               'yet -- the m2 checkpoint creates '
               'offsets/Offsets_JWST_Brick9257_consensus.csv on the first '
               'reduce. F212N is the anchor: it is the shorter of the two '
               'NIRCam bands and the one consensus_catalog.reference_filter '
               'ranks first for this list, and at 2.12 um it is the closest to '
               "VIRAC2's Ks. The NIRISS F140M half reduces at its dispatched "
               'frame either way -- NIRISS has no offsets-table write channel '
               '(PR #832 opened MIRI\'s; NIRISS still has none), so only the '
               'two NIRCam bands are table-correctable here.'),
    ),
)


def canonical_instrument(name) -> Optional[str]:
    """Map an instrument OR module token to ``'nircam'`` / ``'miri'`` /
    ``'niriss'``; ``None`` when it does not say which.

    Accepts what the callers actually hold: an instrument name in any case
    (``'MIRI'``), a MIRI/NIRISS module token (``'mirimage'``, ``'nis'``), or a
    NIRCam detector/module token (``'nrca'``, ``'nrcb3'``, ``'nrcalong'``).
    ``'merged'`` and anything else unrecognised return ``None`` -- the caller
    then gets the unscoped answer, which is the historical one.
    """
    if name is None:
        return None
    tok = str(name).strip().lower()
    if tok in KNOWN_INSTRUMENTS:
        return tok
    if tok == 'mirimage':
        return 'miri'
    if tok == 'nis':
        return 'niriss'
    if tok.startswith('nrc'):
        return 'nircam'
    return None


def instrument_from_frame_name(fn) -> Optional[str]:
    """The instrument named by a JWST frame filename's module token
    (``jw02221002001_02101_00001_mirimage_crf.fits`` -> ``'miri'``), or
    ``None`` when no token names one."""
    for tok in os.path.basename(str(fn)).split('_')[1:]:
        inst = canonical_instrument(tok)
        if inst is not None:
            return inst
    return None


def instrument_for_filter(filtername) -> Optional[str]:
    """``'miri'`` for a MIRI imaging filter name, else ``None``.

    MIRI bands start at F560W and NIRCam's longest is F480M, so a pivot of
    >= 5 um in the name is MIRI.  Every other name returns ``None`` rather
    than ``'nircam'``: NIRISS shares NIRCam's filter names, so a filter alone
    cannot say which of the two it is, and ``None`` keeps the unscoped answer.
    """
    m = re.match(r'^F(\d{3,4})', str(filtername or '').strip().upper())
    return 'miri' if m and int(m.group(1)) >= 500 else None


def _most_specific(candidates) -> Optional[FieldAlignment]:
    exact = [c for c in candidates if c.fields is not None]
    if exact:
        return exact[0]
    wide = [c for c in candidates if c.fields is None]
    return wide[0] if wide else None


def resolve(proposal_id, field, instrument=None) -> Optional[FieldAlignment]:
    """Return the :class:`FieldAlignment` for this (proposal, observation).

    Returns ``None`` when the field has no configured alignment.  Callers MUST
    treat ``None`` as "this field is not tied to anything" and say so loudly --
    that state is the bug this module exists to make visible, not a default.

    Field-specific entries win over proposal-wide ones, so a proposal can have a
    general rule plus an exception.

    ``instrument`` (an instrument name or module token, see
    :func:`canonical_instrument`) selects an instrument-scoped entry
    (:attr:`FieldAlignment.instruments`) when one matches; scoped entries are
    tried first, then the unscoped ones exactly as before.  Omitting it --
    every caller written before scoped entries existed -- returns the
    unscoped answer and never a scoped entry.
    """
    inst = canonical_instrument(instrument)
    if inst is not None:
        scoped = _most_specific(
            [c for c in ALIGNMENT_CONFIG
             if c.instruments is not None and c.matches(proposal_id, field, inst)])
        if scoped is not None:
            return scoped
    return _most_specific(
        [c for c in ALIGNMENT_CONFIG
         if c.instruments is None and c.matches(proposal_id, field)])


def visit_key_for(cfg: FieldAlignment, fn) -> str:
    """Derive this frame's visit key from its filename, per ``cfg.visit_key``."""
    stem = os.path.basename(fn).split('_')[0]
    if cfg.visit_key == 'suffix3':
        return stem[-3:]
    if cfg.visit_key == 'full':
        return stem
    raise ValueError(f"unknown visit_key {cfg.visit_key!r} for proposal "
                     f"{cfg.proposal}; expected 'full' or 'suffix3'")


def lookup_recorded_bulk(cfg: FieldAlignment, visit, filtername):
    """Return ``(dra_arcsec, ddec_arcsec, found)`` in the Δα-COORDINATE
    convention for a ``RECORDED_BULK`` field.

    Keys are tried most-specific first: exact (visit, filter), then filter-only,
    then visit-only, then the catch-all.  ``found`` is False when nothing
    matched, in which case the shift is ``(0, 0)`` and the frame stays at the
    raw frame.
    """
    if cfg.source != RECORDED_BULK:
        raise ValueError(f"lookup_recorded_bulk called for source={cfg.source!r}")
    filt = str(filtername).upper()
    for key in ((visit, filt), (ANY, filt), (visit, ANY), (ANY, ANY)):
        entry = cfg.recorded_bulk.get(key)
        if entry is None:
            continue
        if entry.onsky_mas:
            if cfg.dec_ref_deg is None:
                raise ValueError(
                    f"proposal {cfg.proposal} has an on-sky-mas bulk entry but no "
                    f"dec_ref_deg; cannot convert the RA term to the coordinate "
                    f"convention")
            cosd = np.cos(np.radians(cfg.dec_ref_deg))
            return entry.dra / 1000.0 / cosd, entry.ddec / 1000.0, True
        return entry.dra, entry.ddec, True
    return 0.0, 0.0, False


#: Offsets-table channel names.  ``'none'`` means the field takes no
#: table-driven correction at all, so writing one would produce a table nothing
#: reads.
CHANNEL_LOCKED = 'locked'
CHANNEL_CONSENSUS = 'consensus'
CHANNEL_NONE = 'none'

#: Instruments whose reducer READS an offsets table.
#:
#: ``PipelineRerunNIRCAM-LONG.fix_alignment`` resolves its shift through
#: ``unified_alignment.resolve_shift``, which reads exactly the table
#: :func:`offsets_table_path` names.  ``PipelineMIRI.fix_alignment`` and
#: ``PipelineRerunNIRISS.fix_alignment`` do not: neither file mentions an
#: offsets table, ``alignment_config`` or ``resolve_shift`` anywhere (which is
#: what the scope note at the top of this module means by "NIRCam only").  MIRI
#: applies inline constants -- ``rashift``/``decshift`` start at (0, 0), a w51
#: rule sets RA to 0.2", and a ``_PER_VISIT_SHIFT`` map holds one brick entry --
#: and then writes ``RAOFFSET``/``DEOFFSET``.
#:
#: So a correction written into a table on MIRI's or NIRISS's behalf reaches no
#: frame, and the next re-tie re-measures the identical residual: the
#: arches/sgrb2 failure, with the instrument rather than the field as the
#: reason.  Callers that know their instrument should say so, and get
#: ``CHANNEL_NONE`` back rather than a table nothing will read.
#: 2026-09-10: MIRI joined once ``PipelineMIRI.fix_alignment`` began resolving
#: its shift through ``unified_alignment.resolve_shift``.  Before that a MIRI
#: field that was never aligned could not BE aligned -- the checkpoint measured
#: the residual and refused, correctly, to write it somewhere nothing read.
#: NIRISS is still out: ``PipelineRerunNIRISS.fix_alignment`` opens no table.
#: 2026-12-03: the ``_PER_VISIT_SHIFT`` brick entry moved here, as the
#: MIRI-scoped 2221 o002 entry (:attr:`FieldAlignment.instruments`); the map
#: is now empty.
TABLE_DRIVEN_INSTRUMENTS = frozenset({'nircam', 'miri'})


def instrument_has_table_channel(instrument) -> bool:
    """Can a table-driven correction actually reach ``instrument``'s frames?

    ``instrument=None`` means the caller did not say, and keeps the historical
    answer (True) so every existing call site is unchanged.
    """
    if instrument is None:
        return True
    return str(instrument).strip().lower() in TABLE_DRIVEN_INSTRUMENTS


def offsets_channel(proposal_id, field, instrument=None):
    """Which offsets table m2 REWRITES for this field: ``'locked'`` /
    ``'consensus'`` / ``'none'``.

    This is the single answer to "which file changes when the checkpoint
    corrects this field", and every consumer must ask it rather than guessing
    from what happens to exist on disk.  Guessing has now failed twice: first a
    hardcoded ``_consensus.csv`` (missed every locked field), then a
    locked-before-consensus preference order (missed cloudef obs002, whose bulk
    is a recorded constant but whose per-exposure jitter is written to
    ``_consensus.csv`` -- while a stale ``_VIRAC2locked.csv`` sat beside it and
    won the preference).  Both produced the same silent symptom: the re-tie loop
    watched a file nobody wrote, saw no change, and stopped.

    ``instrument`` is the third way the writer and the reader can point at
    different things, and the one this module's own scope note describes: a
    caller whose reducer opens no offsets table would otherwise inherit a
    field's channel and be told to write a table nothing reads
    (``TABLE_DRIVEN_INSTRUMENTS``).  Naming the instrument returns ``'none'``
    instead, which is what makes the caller say so out loud.  Omitting it keeps
    the historical answer.  NIRISS is the remaining case; MIRI left it on
    2026-09-10 when its reducer learned ``resolve_shift``.
    """
    if not instrument_has_table_channel(instrument):
        return CHANNEL_NONE
    cfg = resolve(proposal_id, field, instrument=instrument)
    if cfg is None:
        return CHANNEL_NONE
    if cfg.source == TABLE_CONSENSUS:
        return CHANNEL_CONSENSUS
    if cfg.source == TABLE_LOCKED:
        return CHANNEL_LOCKED
    if cfg.source == RECORDED_BULK:
        # bulk is a constant; only the per-exposure term is table-driven
        return CHANNEL_CONSENSUS if cfg.consensus_jitter else CHANNEL_NONE
    return CHANNEL_NONE


def roll_blocked_by_locked_table(proposal_id, field, instrument=None) -> bool:
    """True when this field's roll correction waits on a locked-table rebuild.

    See :attr:`FieldAlignment.roll_ready`.  A field with no entry, a
    consensus-channel field and a recorded-bulk field are never blocked.
    ``instrument`` scopes the lookup (:func:`resolve`): a MIRI parallel is
    judged by its own entry, not by the NIRCam prime's locked table.  For
    brick MIRI (2221 o002) that makes the NIRCam-measured roll eligible
    (PipelineMIRI.fix_alignment still applies it only for an inherited bulk);
    the entry's notes give its size (a few mas) if it is applied by hand.
    """
    cfg = resolve(str(proposal_id), str(field) if field is not None else None,
                  instrument=instrument)
    return cfg is not None and cfg.source == TABLE_LOCKED and not cfg.roll_ready


def inherited_bulk(proposal_id, field, module):
    """The :class:`InheritedBulk` for ``module`` in this field, or ``None``.

    ``module`` also scopes the lookup (``'mirimage'`` asks as MIRI), so an
    instrument-scoped entry is the one consulted for its own instrument."""
    cfg = resolve(str(proposal_id), str(field) if field is not None else None,
                  instrument=module)
    if cfg is None or cfg.source != TABLE_CONSENSUS:
        return None
    return cfg.inherit_bulk.get(module)


def table_only_tie(proposal_id, field, instrument=None):
    """Whether this field's consensus offsets table (plus, for a
    ``RECORDED_BULK`` field with ``consensus_jitter``, its recorded constant)
    is its only per-frame correction (:attr:`FieldAlignment.table_only_tie`)."""
    cfg = resolve(str(proposal_id), str(field) if field is not None else None,
                  instrument=instrument)
    if cfg is None or not cfg.table_only_tie:
        return False
    return (cfg.source == TABLE_CONSENSUS
            or (cfg.source == RECORDED_BULK and cfg.consensus_jitter))


def empty_filter_allowed(proposal_id, field, filt):
    """Whether an all-empty ``filt`` catalog is expected for this observation
    (:attr:`FieldAlignment.empty_filters`).

    Matching is exact on the ``'<field>:<FILTER>'`` pair, case-insensitive on
    the filter: no wildcard, and no inheritance from another observation or
    filter of the same program.  The instrument is read from ``filt``
    (:func:`instrument_for_filter`), so a MIRI band is judged by a
    MIRI-scoped entry where one exists.
    """
    if field is None or filt is None:
        return False
    cfg = resolve(str(proposal_id), str(field),
                  instrument=instrument_for_filter(filt))
    if cfg is None:
        return False
    return f'{field}:{str(filt).upper()}' in cfg.empty_filters


def reference_catalog_required(proposal_id, field):
    """Whether a missing reference catalog must STOP this (proposal, obsid).

    True for the fields whose alignment frame here is VIRAC2: the tie those
    fields declare is MADE against that catalog -- ``build_virac2_offsets``
    measures the per-visit consensus against it and the m2 checkpoint re-ties
    against it -- so running without it downgrades every check to
    internal-consistency only, which is how a field ships arcseconds off with
    every internal gate green (sgra/1939, ~14.8").

    False for a field with no entry here, and for one framed on Gaia: those
    reduce with no reference catalog today (m4, m92, ngc6397, w51, and wd1
    obs003 / wd2 obs003, whose registry has no ``reference_catalog`` key --
    measured 2026-09-03).

    This is the ONE rule, asked by both halves that must agree about it: the
    m2 checkpoint (``photometry.cataloging._refcat_is_required``) and the
    reduce driver's ``get_existing_reference_astrometric_catalog_path``.  They
    used to answer differently -- m2 raised while the reduce printed a notice
    and carried on -- so a treasury tile with no catalog reduced in full and
    only stopped hours later at the checkpoint.
    """
    if proposal_id is None:
        return False
    cfg = resolve(str(proposal_id), str(field) if field is not None else None)
    return bool(cfg) and cfg.reference_frame == VIRAC2


def offsets_table_path(basepath, proposal_id, field, instrument=None):
    """Absolute path of the offsets table m2 rewrites, or ``''`` for ``'none'``.

    Existence is deliberately NOT checked: on the first re-tie iteration the
    table does not exist yet, and "absent now, written by the checkpoint" is
    exactly the transition callers need to observe.
    """
    ch = offsets_channel(proposal_id, field, instrument=instrument)
    if ch == CHANNEL_LOCKED:
        return f'{basepath}/offsets/Offsets_JWST_Brick{proposal_id}_VIRAC2locked.csv'
    if ch == CHANNEL_CONSENSUS:
        return f'{basepath}/offsets/Offsets_JWST_Brick{proposal_id}_consensus.csv'
    return ''
