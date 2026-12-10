"""One code path for resolving an exposure's astrometric shift, with the applied
shift split into its BULK and JITTER components.

The NIRCam ``fix_alignment`` used to decide where an exposure's shift came from
with a per-proposal ``if/elif`` chain whose ``else`` arm returned ``(0, 0)``.
This module replaces that chain: the *policy* (which frame, which source) lives
in :mod:`jwst_gc_pipeline.reduction.alignment_config`, and the *mechanism* (read
the table, narrow to this exposure, check the WCS generation) lives here, once,
for every NIRCam field.  MIRI and NIRISS keep their own dispatch -- see the
scope note in ``alignment_config``.

On the generation check: its strong layer compares per-row ``base_*`` stamps
against the frame's.  NOTHING WRITES THOSE COLUMNS YET, so in practice every
field currently falls through to the mtime fallback, which this module itself
calls WEAK.  The strong layer is wired and tested but dormant until a tie builder
stamps the rows.

Bulk / jitter
-------------

Every shift is reported as two components whose sum is exactly the total that
the old code applied::

    total = bulk + jitter

* **bulk** -- the visit-level tie to the absolute reference frame.  Arcsecond
  scale when a guide-star acquisition went wrong; measured once and stable.
* **jitter** -- the per-exposure residual around the visit consensus, tens of
  mas, re-measured on every re-tie iteration.

How the split is obtained depends on the source:

``RECORDED_BULK``
    All bulk by construction; jitter is exactly zero.
``TABLE_CONSENSUS``
    The table already separates them -- a per-visit BULK sentinel row plus
    sparse per-exposure JITTER rows.  The sentinel is read directly and the
    jitter is taken as ``total - bulk``, so the total stays bit-identical to
    what :func:`~jwst_gc_pipeline.photometry.astrometry_checkpoint.lookup_consensus_offset`
    returns.
``TABLE_LOCKED``
    The curated table stores only the total, so the split is DERIVED: bulk is
    the median over all rows sharing this ``(Visit, Filter)``, and jitter is the
    remainder.  For a per-visit table (one row per visit/filter) that puts
    everything in bulk and leaves jitter at zero, which is correct.  The split
    is a reporting convenience here -- ``total`` is what gets applied, and it is
    unchanged.

Keeping the components separate in the FITS header is what lets the staleness
guard stay sharp once bulk and jitter are re-solved on different cadences: a
guard that compares a stored *total* against a freshly computed *component*
degrades into noise, and that guard is what caught the brick-1182 v001 frames
carrying ``+1.9"`` while the table said ``-17.5"``.
"""

import os
import warnings
from dataclasses import dataclass
from typing import Optional

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.reduction import alignment_config as _cfgmod
from jwst_gc_pipeline.reduction.alignment_config import (
    RECORDED_BULK, TABLE_CONSENSUS, TABLE_LOCKED,
)
from jwst_gc_pipeline.reduction.roll_correction import roll_translation_arcsec

__all__ = [
    'AlignmentShift', 'resolve_shift',
    'write_alignment_header', 'check_alignment_stale',
    'realign_delta', 'RealignDelta', 'realign_delta_enabled',
    'alignment_apply_plan', 'APPLY_FULL', 'APPLY_DELTA',
    'SKIP_CURRENT', 'SKIP_STALE',
    'PREV_RA_KEY', 'PREV_DEC_KEY', 'NREALIGN_KEY',
    'BULK_RA_KEY', 'BULK_DEC_KEY', 'JITTER_RA_KEY', 'JITTER_DEC_KEY',
    'TOTAL_RA_KEY', 'TOTAL_DEC_KEY',
]

# FITS keywords.  The TOTAL keys keep their historical names so every existing
# reader (and the idempotency check) keeps working on frames written either way.
TOTAL_RA_KEY = 'RAOFFSET'
TOTAL_DEC_KEY = 'DEOFFSET'
BULK_RA_KEY = 'RAOFFBLK'
BULK_DEC_KEY = 'DEOFFBLK'
JITTER_RA_KEY = 'RAOFFJIT'
JITTER_DEC_KEY = 'DEOFFJIT'
SOURCE_KEY = 'ALIGNSRC'
FRAME_KEY = 'ALIGNREF'
#: Totals the frame carried BEFORE a delta re-correction, so the step is as
#: reversible as the first apply was.
PREV_RA_KEY = 'APREVRA'
PREV_DEC_KEY = 'APREVDE'
#: How many delta re-corrections this frame has received.
NREALIGN_KEY = 'ANREALGN'

# Offsets tables that PASSED the collapse check in this process.  Only a pass
# is recorded: the memo suppresses the repeat WARNING (a property of the
# table, not of each of its thousands of frames) and must never let a frame
# skip the refusal -- see _validate_once.
_VALIDATED_OFFSETS_TABLES = set()

#: Tables already reported as having no generation stamps -- the notice is a
#: property of the TABLE, not of each of its thousands of frames.
_GENLOCK_UNCHECKED_REPORTED = set()


def _strict_env(name):
    """Is the refusal gate ``name`` enabled?

    ``os.environ.get(name)`` is truthy for the string ``"0"``, so a bare
    truthiness test enabled strict mode for ``GENLOCK_STRICT=0``.

    An UNRECOGNISED value raises rather than falling back to off.  This gate
    exists to refuse; reading ``GENLOCK_STRICT=2`` or ``=strict`` as "disabled"
    turns a typo into a silently skipped check, which is the failure mode the
    gate is for.  (The bare-truthiness form it replaces would at least have
    enabled it.)
    """
    raw = os.environ.get(name)
    if raw is None:
        return False
    val = str(raw).strip().lower()
    if val in ('1', 'true', 'yes', 'on'):
        return True
    if val in ('', '0', 'false', 'no', 'off'):
        return False
    raise RuntimeError(
        f"{name}={raw!r} is not a recognised on/off value.  Refusing to guess: "
        f"this is a gate, and reading an unparseable value as 'off' would skip "
        f"a check silently.  Use 1/true/yes/on or 0/false/no/off.")


@dataclass(frozen=True)
class AlignmentShift:
    """The shift to apply to one exposure, split into components (arcsec, in the
    Δα-COORDINATE convention that ``adjust_wcs(delta_ra=...)`` consumes)."""

    bulk_ra: float = 0.0
    bulk_dec: float = 0.0
    jitter_ra: float = 0.0
    jitter_dec: float = 0.0
    #: False when the field has no configured alignment at all.
    configured: bool = True
    #: False when the configured table does not exist yet.  Distinct from a
    #: table that exists and reports zero -- conflating "undeterminable" with
    #: "measured zero" is the failure mode this module exists to remove, and it
    #: recurs one level down without this flag.
    table_present: bool = True
    #: ``alignment_config`` source constant, or ``''`` when unconfigured.
    source: str = ''
    #: Absolute reference frame this tie is against.
    reference_frame: str = ''
    #: Offsets table actually consumed, for header provenance.
    prov_table: Optional[str] = None
    #: Checkpoint stage that last corrected the row, when the table records it.
    prov_stage: str = ''
    #: This frame's WCS-generation stamp, when it was read.
    frame_generation: Optional[dict] = None
    #: Donor band whose per-visit BULK this frame inherited
    #: (``alignment_config.InheritedBulk``), or ``''`` when the bulk was this
    #: band's own.  The MIRI reducer keys its absolute-tweakreg decision on it.
    inherited_from: str = ''
    #: The donor's BULK sentinel row as read from the table (coordinate-RA
    #: arcsec, arcsec), before the differential; ``None`` when the donor has
    #: rows for the visit but no BULK row, or nothing was inherited.  Written
    #: to the frame header so stale inheriting frames can be found by diffing
    #: headers against the table.
    donor_bulk: Optional[tuple] = None
    #: Field-roll translation of this frame (coordinate-RA arcsec, arcsec) that
    #: was subtracted from an inherited bulk; ``None`` when nothing was
    #: inherited.
    roll_removed: Optional[tuple] = None

    @property
    def total_ra(self) -> float:
        return self.bulk_ra + self.jitter_ra

    @property
    def total_dec(self) -> float:
        return self.bulk_dec + self.jitter_dec

    @property
    def ra_quantity(self):
        return self.total_ra * u.arcsec

    @property
    def dec_quantity(self):
        return self.total_dec * u.arcsec

    def __str__(self):
        return (f"total=({self.total_ra:+.4f},{self.total_dec:+.4f})\" "
                f"[bulk=({self.bulk_ra:+.4f},{self.bulk_dec:+.4f})\" "
                f"jitter=({self.jitter_ra:+.4f},{self.jitter_dec:+.4f})\"] "
                f"src={self.source or 'NONE'} ref={self.reference_frame or 'NONE'}")


# ---------------------------------------------------------------------------
# Resolution
# ---------------------------------------------------------------------------

def resolve_shift(fn, proposal_id, field, filtername, module, basepath,
                  refname=None, use_average=True):
    """Return the :class:`AlignmentShift` for one exposure.

    ``refname`` is the legacy per-proposal reference name (``refnames[...]`` in
    the reduction script), needed only for the non-locked fallback table paths.
    It is passed in rather than imported so this module does not depend on the
    reduction script.

    ``module`` also names the instrument (``'mirimage'`` -> MIRI, ``nrc*`` ->
    NIRCam), so an instrument-scoped ``alignment_config`` entry is the one
    resolved for its own instrument's frames.
    """
    cfg = _cfgmod.resolve(proposal_id, field, instrument=module)
    if cfg is None:
        print(f"NO CONFIGURED ALIGNMENT for proposal={proposal_id} field={field} "
              f"({os.path.basename(fn)}): leaving this frame at the raw assign_wcs "
              f"frame (0,0). Any astrometry checkpoint correction written for this "
              f"field will NOT be applied -- add an entry to "
              f"jwst_gc_pipeline/reduction/alignment_config.py.", flush=True)
        return AlignmentShift(configured=False, table_present=False)

    if cfg.source == RECORDED_BULK:
        return _shift_from_recorded_bulk(fn, cfg, basepath, proposal_id,
                                         filtername, module)
    if cfg.source == TABLE_CONSENSUS:
        if module in cfg.inherit_bulk:
            return _shift_from_inherited(fn, cfg, cfg.inherit_bulk[module],
                                         basepath, proposal_id, filtername,
                                         module)
        return _shift_from_consensus(fn, cfg, basepath, proposal_id, filtername,
                                     module)
    if cfg.source == TABLE_LOCKED:
        return _shift_from_locked(fn, cfg, basepath, proposal_id, filtername,
                                  refname=refname, use_average=use_average)
    raise ValueError(f"unknown alignment source {cfg.source!r} for proposal "
                     f"{proposal_id} field {field}")


def _shift_from_recorded_bulk(fn, cfg, basepath, proposal_id, filtername, module):
    visit = _cfgmod.visit_key_for(cfg, fn)
    dra, ddec, found = _cfgmod.lookup_recorded_bulk(cfg, visit, filtername)
    if not found and cfg.warn_on_missing:
        print(f"WARNING: no recorded bulk tie for ({visit}, "
              f"{str(filtername).upper()}); leaving {os.path.basename(fn)} at raw "
              f"frame (0,0)")

    # A recorded (hand-measured) bulk does not stop this field from running the
    # m2 re-tie loop.  The recorded constant is the STARTING bulk; the
    # checkpoint's sentinel is the residual consensus->reference tie measured on
    # top of it, so the two SUM into the field's bulk, and the per-exposure rows
    # remain the jitter.  Inert until the checkpoint has written a table.
    jit_ra = jit_dec = 0.0
    prov_table = 'alignment_config.py'
    if cfg.consensus_jitter:
        sent_ra, sent_dec, jit_ra, jit_dec, tbl_name = _consensus_correction(
            fn, basepath, proposal_id, filtername, module)
        dra += sent_ra
        ddec += sent_dec
        if tbl_name:
            prov_table = f'alignment_config.py + {tbl_name}'

    return AlignmentShift(bulk_ra=dra, bulk_dec=ddec,
                          jitter_ra=jit_ra, jitter_dec=jit_dec,
                          source=RECORDED_BULK,
                          reference_frame=cfg.reference_frame,
                          prov_table=prov_table)


def _consensus_correction(fn, basepath, proposal_id, filtername, module):
    """The checkpoint's correction for this exposure: BULK sentinel + JITTER row.

    Returns ``(sentinel_ra, sentinel_dec, jitter_ra, jitter_dec, table_basename)``;
    zeros and ``''`` when no table exists yet.

    The sentinel is INCLUDED.  The checkpoint records corrections as
    RESIDUALS measured on frames that already carry whatever tie was applied last
    (``seed_offsets_table_from_consensus``: "the correction is the RESIDUAL after
    the previous tie").  So on a field whose bulk is a recorded constant, the
    sentinel is the *remaining* consensus->reference offset measured on top of
    that constant -- not a second copy of it.  Dropping it would leave the field
    with ``reference_frame=VIRAC2`` in the config and no path to VIRAC2 in the
    applied shift, and would make the checkpoint re-measure and re-add the same
    residual on every iteration: the exact non-convergence this whole change
    exists to remove, one level up.  It would also make this reader and
    ``lookup_consensus_offset`` disagree about the same frame in the same table.
    """
    tblfn = (f'{basepath}/offsets/'
             f'Offsets_JWST_Brick{proposal_id}_consensus.csv')
    if not os.path.exists(tblfn):
        return 0.0, 0.0, 0.0, 0.0, ''
    sent_ra, sent_dec, total_ra, total_dec, _ = _read_consensus(
        tblfn, fn, filtername)
    return (sent_ra, sent_dec, total_ra - sent_ra, total_dec - sent_dec,
            os.path.basename(tblfn))


def _read_consensus(tblfn, fn, filtername):
    """Split a consensus table row set into its BULK and TOTAL parts.

    Returns ``(bulk_ra, bulk_dec, total_ra, total_dec, prov_stage)``.  TOTAL
    comes from the shared ``lookup_consensus_offset`` so this stays bit-identical
    to what the checkpoint itself computes; BULK is the per-visit sentinel row,
    read directly.  Callers derive jitter as ``total - bulk``.
    """
    from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
        BULK_EXPOSURE, BULK_MODULE, lookup_consensus_offset,
    )

    tbl = Table.read(tblfn)
    base = os.path.basename(fn)
    visit = base.split('_')[0]
    exposure = int(base.split('_')[-3])
    thismodule = base.split('_')[-2]
    # exposure numbers restart per visit group, so the group is part of the
    # identity -- narrowing the jitter lookup by it (#183)
    vgroup = base.split('_')[1]

    try:
        total_ra, total_dec = lookup_consensus_offset(
            tbl, visit, exposure, thismodule, filtername, vgroup=vgroup)
    except ValueError as ex:
        raise ValueError(f"{ex} [table={tblfn}, frame={base}]") from ex

    bulk_ra = bulk_dec = 0.0
    sel = ((tbl['Visit'] == visit) & (tbl['Filter'] == filtername)
           & (tbl['Exposure'] == BULK_EXPOSURE) & (tbl['Module'] == BULK_MODULE))
    nb = int(sel.sum())
    if nb > 1:
        raise ValueError(f"consensus BULK match={nb} for visit={visit} "
                         f"filt={filtername} in {tblfn}; expected <=1 row")
    if nb == 1:
        row = tbl[sel]
        bulk_ra = float(row['dra (arcsec)'][0])
        bulk_dec = float(row['ddec (arcsec)'][0])

    prov_stage = ''
    if 'prov_stage' in tbl.colnames and nb == 1:
        prov_stage = str(tbl[sel]['prov_stage'][0])
    return bulk_ra, bulk_dec, total_ra, total_dec, prov_stage


def _donor_bulk(tbl, visit, inh):
    """The donor band's BULK tie for ``visit``.

    Returns ``(filter, dra_coord_arcsec, ddec_arcsec, dec_deg, has_bulk)``,
    or ``None``
    when no donor band has ANY row for the visit (its checkpoint has not run).

    A donor band that has rows for the visit but no BULK sentinel row
    contributes a zero bulk: its consensus->reference tie was not written
    (inside tolerance, or refused), so its served frame carries no bulk, and
    the inheriting band follows that frame.  The first band in
    ``donor_filters`` with any row wins.

    ``dec_deg`` is the bulk row's ``prov_dec_deg`` when recorded, else the
    entry's ``dec_ref_deg``: it converts the on-sky differential to the
    coordinate convention at the visit's own declination.
    """
    from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
        BULK_EXPOSURE, BULK_MODULE,
    )
    for donor in inh.donor_filters:
        vf = (tbl['Visit'] == visit) & (tbl['Filter'] == donor)
        if not vf.any():
            continue
        sel = vf & (tbl['Exposure'] == BULK_EXPOSURE) & (tbl['Module'] == BULK_MODULE)
        nb = int(sel.sum())
        if nb > 1:
            raise ValueError(f"donor {donor} BULK match={nb} for visit={visit}; "
                             f"expected <=1 row")
        if nb == 0:
            return donor, 0.0, 0.0, inh.dec_ref_deg, False
        row = tbl[sel]
        dec = inh.dec_ref_deg
        if 'prov_dec_deg' in tbl.colnames:
            val = float(row['prov_dec_deg'][0])
            if np.isfinite(val):
                dec = val
        return (donor, float(row['dra (arcsec)'][0]),
                float(row['ddec (arcsec)'][0]), dec, True)
    return None


def _shift_from_inherited(fn, cfg, inh, basepath, proposal_id, filtername,
                          module):
    """BULK borrowed from a donor band of the same visit, plus this band's own
    consensus rows summed on top as residuals.

    The inheriting band lands on the donor's SERVED frame, whatever tie that
    frame carries -- including none, when the donor's tie was refused (10678
    o077/o105/o109/o116: F212N sits 50-75 mas off VIRAC2 there, #957).  That
    keeps multi-band composites registered, and the inheriting band follows
    the donor's tie on its next regeneration once the donor is fixed.

    A visit with no donor rows at all inherits nothing (``inherited_from ==
    ''``): the frame gets this band's own consensus rows only, and the reducer
    keeps its own absolute tie for it.

    ``InheritedBulk.differential`` is defined on frames WITHOUT the field roll.
    A roll taken about the NIRCam pivot also translates MIRI, by an amount that
    differs per visit and that neither the donor bulk nor a fixed differential
    contains.  The translation the frame carries
    (:func:`~.roll_correction.roll_translation_arcsec`, read from ``fn``'s SCI
    header) is therefore subtracted from the inherited bulk; the rotation stays.
    """
    tblfn = (f'{basepath}/offsets/'
             f'Offsets_JWST_Brick{proposal_id}_consensus.csv')
    if not os.path.exists(tblfn):
        print(f"[inherit] no table {tblfn} yet; leaving "
              f"{os.path.basename(fn)} at frame (0,0)")
        return AlignmentShift(source=TABLE_CONSENSUS,
                              reference_frame=cfg.reference_frame,
                              prov_table=os.path.basename(tblfn),
                              table_present=False, prov_stage='NO_TABLE')

    # this band's own rows: residuals measured on frames that already carry
    # the inherited bulk, so they SUM (RECORDED_BULK + consensus_jitter
    # semantics)
    own_bulk_ra, own_bulk_dec, own_ra, own_dec, prov_stage = _read_consensus(
        tblfn, fn, filtername)

    tbl = Table.read(tblfn)
    visit = os.path.basename(fn).split('_')[0]
    donor = _donor_bulk(tbl, visit, inh)
    if donor is None:
        print(f"[inherit] WARNING {os.path.basename(fn)}: no "
              f"{'/'.join(inh.donor_filters)} rows at all for {visit} (donor "
              f"not checkpointed); inheriting nothing, own {filtername} rows "
              f"only ({own_ra:+.4f}, {own_dec:+.4f})\"", flush=True)
        return AlignmentShift(bulk_ra=own_bulk_ra, bulk_dec=own_bulk_dec,
                              jitter_ra=own_ra - own_bulk_ra,
                              jitter_dec=own_dec - own_bulk_dec,
                              source=TABLE_CONSENSUS,
                              reference_frame=cfg.reference_frame,
                              prov_table=os.path.basename(tblfn),
                              prov_stage=prov_stage)

    dfilt, dra, ddec, dec, has_bulk = donor
    diff_ra_mas, diff_dec_mas = inh.differential[dfilt]
    roll_ra, roll_dec = roll_translation_arcsec(
        fits.getheader(fn, ext=('SCI', 1)), fn)
    bulk_ra = dra + diff_ra_mas / 1e3 / np.cos(np.deg2rad(dec)) - roll_ra
    bulk_dec = ddec + diff_dec_mas / 1e3 - roll_dec
    print(f"[inherit] {os.path.basename(fn)}: {dfilt} bulk ({dra:+.4f}, "
          f"{ddec:+.4f})\" + differential ({diff_ra_mas:+.1f}, "
          f"{diff_dec_mas:+.1f}) mas on-sky at dec {dec:.3f}; minus frame roll "
          f"translation ({roll_ra:+.4f}, {roll_dec:+.4f})\" coord; own "
          f"{filtername} rows ({own_ra:+.4f}, {own_dec:+.4f})\"", flush=True)
    return AlignmentShift(bulk_ra=bulk_ra, bulk_dec=bulk_dec,
                          jitter_ra=own_ra, jitter_dec=own_dec,
                          source=TABLE_CONSENSUS,
                          reference_frame=cfg.reference_frame,
                          prov_table=os.path.basename(tblfn),
                          prov_stage=prov_stage or f'inherited:{dfilt}',
                          inherited_from=dfilt,
                          donor_bulk=(dra, ddec) if has_bulk else None,
                          roll_removed=(roll_ra, roll_dec))


def inherited_abs_tie_complete(inh, shifts):
    """True when the reducer should turn absolute tweakreg OFF: the module
    inherits its bulk (``inh`` from ``alignment_config.inherited_bulk``), its
    entry asks for that, and EVERY association member's shift was inherited.

    One frame without a donor (its visit's donor band not checkpointed yet)
    keeps the absolute fit for the whole association: the frames are fit
    together, and that frame has no other tie.
    """
    if inh is None or not inh.disable_abs_tweakreg or not shifts:
        return False
    return all(sh is not None and bool(sh.inherited_from) for sh in shifts)


def inherited_header_cards(shift):
    """FITS cards recording what bulk ``shift`` inherited, so a later donor
    re-tie shows up as a header-vs-table difference.  FITS headers cannot hold
    NaN, hence the ALIGNBLK flag for "no donor BULK row"."""
    db = shift.donor_bulk
    rr = shift.roll_removed
    return {
        'ALIGNINH': (shift.inherited_from or 'none',
                     'band whose visit bulk tie this frame inherited'),
        'ALIGNBLK': (db is not None,
                     'donor BULK row inherited (F: none/zero bulk)'),
        'ALIGNDRA': (db[0] if db is not None else 0.0,
                     '[arcsec, coord RA] donor BULK dra inherited'),
        'ALIGNDDE': (db[1] if db is not None else 0.0,
                     '[arcsec] donor BULK ddec inherited'),
        'ALIGNRRA': (rr[0] if rr is not None else 0.0,
                     '[arcsec, coord RA] roll shift removed'),
        'ALIGNRDE': (rr[1] if rr is not None else 0.0,
                     '[arcsec] roll Dec shift removed'),
    }


def _shift_from_consensus(fn, cfg, basepath, proposal_id, filtername, module):
    """Consensus table: BULK sentinel row + sparse per-exposure JITTER rows."""
    tblfn = (f'{basepath}/offsets/'
             f'Offsets_JWST_Brick{proposal_id}_consensus.csv')
    if not os.path.exists(tblfn):
        print(f"[consensus] no table {tblfn} yet; leaving "
              f"{os.path.basename(fn)} at frame (0,0)")
        return AlignmentShift(source=TABLE_CONSENSUS,
                              reference_frame=cfg.reference_frame,
                              prov_table=os.path.basename(tblfn),
                              table_present=False, prov_stage='NO_TABLE')

    bulk_ra, bulk_dec, total_ra, total_dec, prov_stage = _read_consensus(
        tblfn, fn, filtername)

    return AlignmentShift(
        bulk_ra=bulk_ra, bulk_dec=bulk_dec,
        jitter_ra=total_ra - bulk_ra, jitter_dec=total_dec - bulk_dec,
        source=TABLE_CONSENSUS, reference_frame=cfg.reference_frame,
        prov_table=os.path.basename(tblfn), prov_stage=prov_stage)


def locked_row_match(offsets_tbl, visit, exposure, filtername, module, vgroup):
    """Boolean mask of the locked-table row(s) that describe one frame.

    Extracted from `_shift_from_locked` so that anything reasoning about which
    row a frame will receive -- a table migration, a validator -- can ask the
    reader instead of reimplementing its narrowing.  A private second copy of
    these rules is precisely what would stay green while the real reader picked
    a different row.
    """
    match = ((offsets_tbl['Visit'] == visit)
             & (offsets_tbl['Filter'] == filtername))
    # Support BOTH conventions: per-VISIT tables (1 row/visit, no usable
    # Exposure) and per-EXPOSURE tables (N rows/visit).  Narrow by Exposure
    # only when >1 row matches.
    if match.sum() > 1 and 'Exposure' in offsets_tbl.colnames:
        match = match & (offsets_tbl['Exposure'] == exposure)
    # Per-MODULE narrowing (default OFF: filters lock NRCA==NRCB together).
    # Documented exception: F410M, whose filter-specific distortion leaves
    # NRCALONG ~40 mas inconsistent with NRCBLONG.
    if match.sum() > 1 and 'Module' in offsets_tbl.colnames:
        match = match & ((offsets_tbl['Module'] == module)
                         | (offsets_tbl['Module'] == module.strip('1234')))
    # Per-VGROUP narrowing (#183).  A visit can dither across several visit
    # groups (physically disjoint sky tiles) and the exposure number RESTARTS
    # in each, so (visit, exposure) alone is ambiguous -- cloudc has 2 groups
    # in every filter, gc2211 has 6.
    #
    # UNCONDITIONAL, unlike the Exposure/Module narrowing above: a lone
    # surviving row is exactly the dangerous case.  If the table carries a row
    # for the OTHER group's exposure N and none for this one, `match.sum() == 1`
    # and a `> 1` guard would silently apply a DIFFERENT pointing's shift.
    # Narrow always and let the != 1 check raise.  An EMPTY Vgroup cell
    # predates the column (or was preserved by the builder's field-safe merge)
    # and still applies -- see vgroup_row_matches.
    if 'Vgroup' in offsets_tbl.colnames:
        from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
            vgroup_row_matches)
        match = match & np.array([vgroup_row_matches(g, vgroup)
                                  for g in offsets_tbl['Vgroup']])
    return match


def _shift_from_locked(fn, cfg, basepath, proposal_id, filtername,
                       refname=None, use_average=True):
    """Curated VIRAC2-locked table (per-visit or per-exposure)."""
    base = os.path.basename(fn)
    exposure = int(base.split('_')[-3])
    thismodule = base.split('_')[-2]
    visit = base.split('_')[0]
    # jw<prop><obs><visit>_<VGROUP>_<exposure>_<detector>_...: the exposure
    # number restarts per visit group, so the group is part of the identity.
    vgroup = base.split('_')[1]

    locked_tbl = (f'{basepath}/offsets/'
                  f'Offsets_JWST_Brick{proposal_id}_VIRAC2locked.csv')

    if os.path.exists(locked_tbl):
        offsets_tbl = Table.read(locked_tbl)
        frame_gen = _check_generation(fn, offsets_tbl, locked_tbl)
        _validate_once(offsets_tbl, locked_tbl)

        match = locked_row_match(offsets_tbl, visit=visit, exposure=exposure,
                                 filtername=filtername, module=thismodule,
                                 vgroup=vgroup)
        if match.sum() != 1:
            raise ValueError(f"module-locked offset match={match.sum()} for {fn} "
                             f"(visit={visit}, exposure={exposure}, "
                             f"vgroup={vgroup}, filter={filtername}); expected "
                             f"exactly 1 row in {locked_tbl}")
        row = offsets_tbl[match]
        _assert_generation_row(fn, row, frame_gen, offsets_tbl)

        total_ra = float(row['dra (arcsec)'][0])
        total_dec = float(row['ddec (arcsec)'][0])
        bulk_ra, bulk_dec = _derive_locked_bulk(offsets_tbl, visit, filtername)
        prov_stage = (str(row['prov_stage'][0])
                      if 'prov_stage' in offsets_tbl.colnames else '')
        print(f"MODULE-LOCKED per-visit offset for {fn}: "
              f"({total_ra} arcsec, {total_dec} arcsec)")
        return AlignmentShift(
            bulk_ra=bulk_ra, bulk_dec=bulk_dec,
            jitter_ra=total_ra - bulk_ra, jitter_dec=total_dec - bulk_dec,
            source=TABLE_LOCKED, reference_frame=cfg.reference_frame,
            prov_table=locked_tbl, prov_stage=prov_stage,
            frame_generation=frame_gen)

    # -- fallbacks: the pre-locked average / per-exposure tables --
    if refname is None:
        raise ValueError(
            f"no locked table {locked_tbl} and no refname supplied for "
            f"proposal {proposal_id}; cannot resolve a fallback offsets table")
    if 'bug' in refname.lower():
        raise ValueError("This is a disallowed reference file")

    if use_average:
        tblfn = (f'{basepath}/offsets/'
                 f'Offsets_JWST_Brick{proposal_id}_{refname}_average.csv')
        print(f"Using average offset table {tblfn}")
        offsets_tbl = Table.read(tblfn)
        match = (((offsets_tbl['Module'] == thismodule)
                  | (offsets_tbl['Module'] == thismodule.strip('1234')))
                 & (offsets_tbl['Filter'] == filtername))
        if 'Visit' in offsets_tbl.colnames:
            match &= (offsets_tbl['Visit'] == visit)
    else:
        tblfn = (f'{basepath}/offsets/'
                 f'Offsets_JWST_Brick{proposal_id}_{refname}.csv')
        print(f"Using offset table {tblfn}")
        offsets_tbl = Table.read(tblfn)
        match = ((offsets_tbl['Visit'] == visit)
                 & (offsets_tbl['Exposure'] == exposure)
                 & ((offsets_tbl['Module'] == thismodule)
                    | (offsets_tbl['Module'] == thismodule.strip('1234')))
                 & (offsets_tbl['Filter'] == filtername))

    # The fallback tables are the same kind of object as the locked one -- a
    # per-(visit, filter) shift this function is about to bake into the pixels
    # -- so they get the same refusal.  Dormant while every TABLE_LOCKED field
    # has its locked CSV, which is why it was missed; a field that loses one
    # lands here, and "the guard covered the branch we happened to be using"
    # is not a property worth relying on.
    _validate_once(offsets_tbl, tblfn)

    if match.sum() != 1:
        raise ValueError(f"too many or too few matches for {fn} "
                         f"(match.sum() = {match.sum()}).  exposure={exposure}, "
                         f"thismodule={thismodule}, filtername={filtername}")
    row = offsets_tbl[match]
    total_ra = float(row['dra (arcsec)'][0])
    total_dec = float(row['ddec (arcsec)'][0])
    bulk_ra, bulk_dec = _derive_locked_bulk(offsets_tbl, visit, filtername)
    prov_stage = (str(row['prov_stage'][0])
                  if 'prov_stage' in offsets_tbl.colnames else '')
    return AlignmentShift(
        bulk_ra=bulk_ra, bulk_dec=bulk_dec,
        jitter_ra=total_ra - bulk_ra, jitter_dec=total_dec - bulk_dec,
        source=TABLE_LOCKED, reference_frame=cfg.reference_frame,
        prov_table=tblfn, prov_stage=prov_stage)


def _derive_locked_bulk(offsets_tbl, visit, filtername):
    """Bulk component of a locked table: the median over every row sharing this
    ``(Visit, Filter)``.

    A per-visit table has exactly one such row, so bulk == total and jitter is
    zero.  A per-exposure table spreads its rows around the visit-level tie, and
    the median is that tie.  Keyed on (Visit, Filter) rather than Visit alone
    because filters legitimately differ here -- F410M carries its own per-module
    rows for a filter-specific distortion term that is not a pointing error.
    """
    if 'Visit' not in offsets_tbl.colnames:
        return 0.0, 0.0
    sel = (offsets_tbl['Visit'] == visit) & (offsets_tbl['Filter'] == filtername)
    if not sel.any():
        return 0.0, 0.0
    return (float(np.median(np.asarray(offsets_tbl['dra (arcsec)'][sel], dtype=float))),
            float(np.median(np.asarray(offsets_tbl['ddec (arcsec)'][sel], dtype=float))))


def _validate_once(offsets_tbl, locked_tbl):
    """Collapse check on the table this frame's shift is about to come from.

    The ad-hoc VIRAC2locked curation once overwrote brick-1182 visit-001's
    offset with visit-002's (both ~+1.9" for a visit truly ~20" off), and the
    collapsed table is the one that got applied, so half the mosaic stayed ~20"
    off.  This is the APPLY path for that table, and it REFUSES on the
    signature rather than warning: every other consumer of a locked table
    already stops (``astrometry_checkpoint.update_offsets_table`` raises
    ``OffsetsTableUpdateError``), and a warning on the one path that bakes the
    shift into the pixels is where the failure it describes actually happens.

    ``raise_on_diverged`` stays at its default False.  The two findings differ
    in severity and ``assert_offsets_table_sane`` separates them deliberately:
    a collapse (or a broadcast correction) means the shift being applied is the
    wrong one, while a divergence means only that the audit trail no longer
    says how the still-self-consistent applied pair got there.

    The memo is for the WARNING -- a property of the table, reported once
    instead of once per frame -- and must not swallow the REFUSAL.  Recording
    the table before the check made the stop fire at most once per table per
    process, so anything that caught it and carried on reduced the remaining
    frames of that table with no check at all.  ``_check_generation`` had the
    same ordering bug and the same fix; keep the two consistent.
    """
    if locked_tbl in _VALIDATED_OFFSETS_TABLES:
        return
    from jwst_gc_pipeline.reduction.validate_offsets_table import (
        assert_offsets_table_sane,
    )
    assert_offsets_table_sane(offsets_tbl, context=os.path.basename(locked_tbl),
                              raise_on_issue=True)
    _VALIDATED_OFFSETS_TABLES.add(locked_tbl)


def _check_generation(fn, offsets_tbl, locked_tbl):
    """Read this frame's WCS-generation stamp; report when nothing checks it.

    A correction is only valid on the WCS GENERATION it was solved against.
    The strong check (per-row ``base_*`` stamps) runs in
    :func:`_assert_generation_row` once the row is known -- and **nothing in
    this repository writes those columns**, so it is dormant on every field.

    This does the frame-side read and, once per table, says so.  There used to
    be an mtime fallback here; it compared the table's mtime against the
    frame's and fired on every re-reduce by construction, because re-reducing
    rewrites the frame (issue #269).
    """
    frame_gen = None
    try:
        from jwst_gc_pipeline.astrometry_utils import generation_stamp
        from astropy.io import fits
        with fits.open(fn) as gfh:
            hdr0 = dict(gfh[0].header)
            hdr0.update({k: v for k, v in gfh[1].header.items()
                         if k in ('DVACORR',)})
            frame_gen = generation_stamp(hdr0)
    except (OSError, KeyError, IndexError) as gex:
        print(f"[genlock] could not read generation keys from {fn}: {gex}")

    has_stamps = all(f'base_{col}' in offsets_tbl.colnames
                     for col, _ in _GENERATION_COLUMNS)
    if not has_stamps and locked_tbl not in _GENLOCK_UNCHECKED_REPORTED:
        # The mtime comparison that used to live here fired on EVERY re-reduce
        # by construction (issue #269): re-reducing rewrites the crf, so the crf
        # is always newer than a table that was not rebuilt in the same pass --
        # which is the normal, correct state, not staleness.  A warning that
        # cannot distinguish "the table is stale" from "this ran again" is not a
        # check; it is noise that trains readers to skip genlock output.
        #
        # Say the true thing instead, ONCE per table rather than once per frame:
        # without base_* stamps there is NO generation check at all.  Nothing in
        # the repo writes those columns today, so this is the state of every
        # field -- see the note on _GENERATION_COLUMNS.
        # The FULL path, not the basename: brick and cloudc emit an identical
        # line for two different tables otherwise, which is the legibility
        # problem this whole change is about.
        gmsg = (f"[genlock] offsets table {locked_tbl} carries "
                f"no base_* generation stamps, so the tie is applied WITHOUT a "
                f"generation check: nothing verifies that the correction was "
                f"solved on the same WCS generation as the frames it is being "
                f"applied to.  NOTHING in this repository writes those "
                f"columns today, so there is no builder to rebuild with and "
                f"GENLOCK_STRICT=1 refuses every field rather than enabling a "
                f"check -- see the note on _GENERATION_COLUMNS.")
        # STRICT must refuse EVERY time.  Memoising before the raise made it
        # refuse at most once per table per process, so anything that caught
        # and retried proceeded silently -- the memo is for the WARNING, which
        # is a property of the table, not for the gate.
        if _strict_env('GENLOCK_STRICT'):
            raise RuntimeError(gmsg)
        _GENLOCK_UNCHECKED_REPORTED.add(locked_tbl)
        print("WARNING: " + gmsg, flush=True)
    return frame_gen


#: Generation stamp columns, as ``(table column suffix, generation_stamp key)``.
#: **No offsets table in this repository is written WITH these columns.**  The
#: writer exists -- ``astrometry_checkpoint.seed_offsets_table_from_consensus``
#: stamps ``row[f"base_{k}"]`` -- but only when its ``base_stamp_for`` argument
#: is not None, and no caller anywhere passes it.  So the layer is dormant
#: because it is never ARMED, not because nothing can write it.
#:
#: An earlier wording here said a grep for ``base_calver`` finds only this
#: comment.  That was false in a way three successive text-matching guards
#: could not see, because the writer is an f-string and never spells the
#: literal; ``test_generation_columns_note_matches_reality`` parses the tree
#: now, and ``test_the_one_known_base_stamp_writer_is_still_unarmed`` pins the
#: arming rather than the writing.  :func:`_assert_generation_row` --
#: the strong generation check -- is DORMANT on every field, and
#: :func:`_check_generation` says so once per table.  The earlier wording here
#: claimed "the tie builders write ``base_calver``"; they do not, and that
#: sentence is why the layer read as implemented (issue #269).
#:
#: The names would DIVERGE if they were written: the intended column spelling is
#: ``base_calver`` while ``generation_stamp`` lowercases ``CAL_VER`` to
#: ``cal_ver``.  The check used to index the stamp with the COLUMN spelling, so
#: the moment a table carried stamps the layer would have died on
#: ``KeyError: 'calver'`` instead of comparing anything.  That is fixed here in
#: the mapping below -- by an EARLIER change, not by this one; the mapping is
#: byte-identical to what it was and appears here only as context.  It has
#: never run on a real field: the only things that exercise it are
#: ``test_generation_mismatch_actually_raises`` and
#: ``test_generation_match_passes``, which build a stamped table by hand.
_GENERATION_COLUMNS = (('calver', 'cal_ver'),
                       ('crds_ctx', 'crds_ctx'),
                       ('dvacorr', 'dvacorr'))


def _assert_generation_row(fn, row, frame_gen, offsets_tbl):
    """Hard-fail when the matched row was solved on a different WCS generation."""
    has_stamps = all(f'base_{col}' in offsets_tbl.colnames
                     for col, _ in _GENERATION_COLUMNS)
    if not (has_stamps and frame_gen is not None):
        return
    mismatch = {col: (str(row[f'base_{col}'][0]), frame_gen[key])
                for col, key in _GENERATION_COLUMNS
                if str(row[f'base_{col}'][0]) not in ('', 'nan')
                and str(row[f'base_{col}'][0]) != frame_gen[key]}
    if not mismatch:
        return
    gmsg = (f"[genlock] GENERATION MISMATCH for {fn}: the tie row was solved on "
            f"{mismatch} (base vs frame). Applying it would stack a stale "
            f"correction on a moved frame. Rebuild the VIRAC2locked table on THIS "
            f"generation (GENLOCK_ALLOW_MISMATCH=1 to override).")
    if _strict_env('GENLOCK_ALLOW_MISMATCH'):
        print("WARNING (override): " + gmsg, flush=True)
    else:
        raise RuntimeError(gmsg)


# ---------------------------------------------------------------------------
# Header write / staleness guard
# ---------------------------------------------------------------------------

def write_alignment_header(header, shift: AlignmentShift):
    """Record the applied shift and its components in ``header``.

    The TOTAL keywords keep their historical names and meaning, so nothing that
    reads ``RAOFFSET`` needs to change; the component keywords are additive.
    """
    header[TOTAL_RA_KEY] = (shift.total_ra, 'arcsec, total applied dRA (bulk+jitter)')
    header[TOTAL_DEC_KEY] = (shift.total_dec, 'arcsec, total applied dDec (bulk+jitter)')
    header[BULK_RA_KEY] = (shift.bulk_ra, 'arcsec, bulk (visit->reference) dRA')
    header[BULK_DEC_KEY] = (shift.bulk_dec, 'arcsec, bulk (visit->reference) dDec')
    header[JITTER_RA_KEY] = (shift.jitter_ra, 'arcsec, per-exposure jitter dRA')
    header[JITTER_DEC_KEY] = (shift.jitter_dec, 'arcsec, per-exposure jitter dDec')
    # Always written, including 'NONE'.  Recording "this frame is tied to
    # nothing" as the ABSENCE of a card is the same record-an-absence pattern
    # this module retires elsewhere; a greppable positive is free.
    header[SOURCE_KEY] = (shift.source or 'NONE', 'alignment shift source')
    header[FRAME_KEY] = (shift.reference_frame or 'NONE', 'absolute reference frame')
    if not shift.table_present:
        header['ALIGNTBL'] = ('ABSENT', 'configured offsets table did not exist')
    return header


def check_alignment_stale(header, shift: AlignmentShift, fn, tol_arcsec=None):
    """Compare a frame's baked-in offsets against what would be applied now.

    Returns a description of the disagreement, or ``None`` when the frame is
    current.  When the frame carries the component keywords the comparison is
    made PER COMPONENT -- a bulk that has been re-measured and a jitter that has
    been re-solved are then distinguishable, and a bulk change can no longer be
    masked by an opposite jitter change summing back to the same total.  Frames
    written before the split fall back to comparing totals.
    """
    if tol_arcsec is None:
        tol_arcsec = float(os.environ.get('RAOFFSET_DISAGREE_TOL_ARCSEC', 0.05))

    if TOTAL_RA_KEY not in header:
        return None

    has_components = BULK_RA_KEY in header and JITTER_RA_KEY in header
    if has_components:
        # .get(..., nan) for the SAME reason the total branch uses it: a frame
        # with only some component cards must be reported STALE (non-finite ->
        # not within tolerance), not abort fix_alignment with a KeyError that
        # says nothing about astrometry.
        pairs = (
            ('bulk RA', float(header.get(BULK_RA_KEY, np.nan)), shift.bulk_ra),
            ('bulk Dec', float(header.get(BULK_DEC_KEY, np.nan)), shift.bulk_dec),
            ('jitter RA', float(header.get(JITTER_RA_KEY, np.nan)), shift.jitter_ra),
            ('jitter Dec', float(header.get(JITTER_DEC_KEY, np.nan)), shift.jitter_dec),
        )
    else:
        pairs = (
            ('total RA', float(header[TOTAL_RA_KEY]), shift.total_ra),
            ('total Dec', float(header.get(TOTAL_DEC_KEY, np.nan)), shift.total_dec),
        )

    bad = [(name, baked, now) for name, baked, now in pairs
           if not np.isfinite(baked) or abs(baked - now) > tol_arcsec]
    if not bad:
        return None

    detail = '; '.join(f"{name}: baked {baked:+.4f}\" vs now {now:+.4f}\" "
                       f"(diff {abs(baked - now):.4f}\")"
                       for name, baked, now in bad)
    scope = 'per-component' if has_components else 'total-only (pre-split frame)'
    return (f"STALE ASTROMETRY: {fn} disagrees with the current alignment "
            f"[{scope}, tol {tol_arcsec}\"] -- {detail}. This frame was built from "
            f"an OLD table and the skip-if-present guard is hiding it. Regenerate "
            f"the working copy from _cal (destreak overwrite) so the offsets reset "
            f"and the current table is applied, OR set FORCE_REALIGN_ON_DISAGREE=1 "
            f"to re-apply now.")


@dataclass
class RealignDelta:
    """The shift still owed to bring an already-corrected frame up to date.

    ``refusal`` is ``None`` when ``dra``/``ddec`` may be applied, and otherwise
    says why the delta must not be taken.
    """

    dra: float = 0.0
    ddec: float = 0.0
    refusal: Optional[str] = None
    #: The totals the frame currently carries, for the header record.
    baked_ra: float = 0.0
    baked_dec: float = 0.0

    @property
    def ok(self) -> bool:
        return self.refusal is None


def _as_float(value):
    """``value`` as a float, or NaN when it is absent or not a number.

    A header card can hold a string ('UNKNOWN') or nothing at all; either way
    the frame cannot say what correction it carries, and NaN routes that to the
    refusal below instead of to a ``ValueError`` in the middle of a reduction.
    """
    if value is None:
        return np.nan
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def realign_delta(header, shift: AlignmentShift, fn='') -> RealignDelta:
    """``shift`` minus what ``header`` already carries -- the correction owed.

    The frame records the correction that was applied to it, so a frame whose
    table row has since changed does not need regenerating from ``_cal``: apply
    the DIFFERENCE and rewrite the totals.  That is what makes the
    frame-vs-table disagreement a thing to FIX rather than a thing to report,
    and it is why this returns a shift rather than a message (issue #274).

    Refuses in the three cases where subtracting would destroy information
    rather than restore it:

    * **the field has no configured alignment** -- ``resolve_shift`` returns
      ``(0, 0)`` for an unconfigured (proposal, observation), so treating that
      as the target would UNDO a real correction some other configuration
      applied.  ``configured=False`` exists precisely to keep "undeterminable"
      distinguishable from "measured zero"; honouring it here is the whole
      point of the flag.
    * **the configured table does not exist yet** -- same argument, one level
      down (``table_present=False``).
    * **the baked totals are unreadable** -- a delta needs a minuend.  A frame
      with a non-finite or missing ``RAOFFSET``/``DEOFFSET`` cannot say what it
      already carries, so nothing can be subtracted from the new value.
    """
    if not shift.configured:
        return RealignDelta(refusal=(
            f"{fn or 'this frame'} has no configured alignment "
            f"(alignment_config has no entry), so the resolved shift is the "
            f"placeholder (0,0) rather than a measurement.  Re-correcting to it "
            f"would UNDO whatever correction the frame carries."))
    if not shift.table_present:
        return RealignDelta(refusal=(
            f"the offsets table configured for {fn or 'this frame'} does not "
            f"exist, so the resolved shift is undeterminable rather than zero.  "
            f"Nothing may be subtracted from an undeterminable target."))
    if TOTAL_RA_KEY not in header:
        return RealignDelta(refusal=(
            f"{fn or 'this frame'} carries no {TOTAL_RA_KEY}, so there is no "
            f"baked correction to subtract (this is the first-apply path)."))
    baked_ra = _as_float(header.get(TOTAL_RA_KEY))
    baked_dec = _as_float(header.get(TOTAL_DEC_KEY))
    if not np.isfinite([baked_ra, baked_dec]).all():
        return RealignDelta(refusal=(
            f"{fn or 'this frame'} carries an unreadable baked offset "
            f"({TOTAL_RA_KEY}={header.get(TOTAL_RA_KEY)!r}, "
            f"{TOTAL_DEC_KEY}={header.get(TOTAL_DEC_KEY)!r}); the correction it "
            f"already holds is unknown, so no delta can be computed.  "
            f"Regenerate it from _cal."))
    return RealignDelta(dra=shift.total_ra - baked_ra,
                        ddec=shift.total_dec - baked_dec,
                        baked_ra=baked_ra, baked_dec=baked_dec)


#: ``alignment_apply_plan`` verdicts.
APPLY_FULL = 'apply-full'       # virgin frame: apply the whole resolved shift
APPLY_DELTA = 'apply-delta'     # corrected frame, table moved: apply the difference
SKIP_CURRENT = 'skip-current'   # frame already agrees with its table
SKIP_STALE = 'skip-stale'       # disagrees and cannot/must not be delta-corrected


def alignment_apply_plan(header, shift: AlignmentShift, fn='', tol_arcsec=None):
    """What ``fix_alignment`` should do with one frame.

    Returns ``(verdict, delta, reason)``:

    ``APPLY_FULL``
        the frame carries no correction; apply ``shift`` in full.
    ``APPLY_DELTA``
        the frame carries a correction that disagrees with the current table.
        ``delta`` is the difference still owed -- apply THAT and rewrite the
        totals, rather than reporting the disagreement and keeping a frame the
        table contradicts (issue #274).
    ``SKIP_CURRENT``
        the baked correction matches the table; nothing to do.
    ``SKIP_STALE``
        it disagrees, and either ``realign_delta`` refused (``reason`` says why)
        or ``REALIGN_DELTA_ON_DISAGREE=0``.  The caller applies the historical
        warn / hard-stop policy.

    Kept separate from the driver so the policy has a verdict without a FITS
    file, a GWCS or a reduction environment.
    """
    if TOTAL_RA_KEY not in header:
        return APPLY_FULL, None, ''
    stale = check_alignment_stale(header, shift, fn, tol_arcsec=tol_arcsec)
    if stale is None:
        return SKIP_CURRENT, None, ''
    delta = realign_delta(header, shift, fn)
    if not delta.ok:
        return SKIP_STALE, None, delta.refusal
    if not realign_delta_enabled():
        return SKIP_STALE, delta, (
            'REALIGN_DELTA_ON_DISAGREE=0: reporting the disagreement instead of '
            'correcting it')
    return APPLY_DELTA, delta, stale


def realign_delta_enabled():
    """Whether a stale frame is re-corrected by its delta (default) or reported.

    ``REALIGN_DELTA_ON_DISAGREE=0`` restores the historical behaviour: skip the
    frame and warn (or hard-stop under ``FORCE_REALIGN_ON_DISAGREE=1``).  It is
    an escape hatch for a run that would rather stop than have its frames move,
    not a mode anything should rely on -- keeping a frame that disagrees with
    its table is how half of brick-1182 stayed ~20" out for weeks.
    """
    return os.environ.get('REALIGN_DELTA_ON_DISAGREE', '1') != '0'


def warn_or_raise_if_stale(header, shift: AlignmentShift, fn):
    """Apply the staleness policy: warn, or hard-stop under
    ``FORCE_REALIGN_ON_DISAGREE=1``."""
    msg = check_alignment_stale(header, shift, fn)
    if msg is None:
        return
    if os.environ.get('FORCE_REALIGN_ON_DISAGREE') == '1':
        raise RuntimeError(
            msg + " [FORCE_REALIGN_ON_DISAGREE=1: refusing to silently keep a "
            "stale frame; regenerate it from _cal.]")
    warnings.warn(msg)
