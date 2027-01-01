#!/usr/bin/env python
"""Release gate: no field ships carrying a FAILED astrometry checkpoint.

The frozen stages (m3 and later) and the m7 cross-filter check default to
recording a failure rather than raising inside the stage
(``ASTROM_CHECKPOINT_ENFORCE=release``, see
``photometry/astrometry_checkpoint.py``).  That default is only defensible
because this gate exists: the stop moves from the middle of an ``afterok``
chain to the front of the release, and nothing is waived on the way.

It also refuses a field whose m2 MEASURED per-exposure corrections that nothing
applied.  m2 is the one stage that can still change the astrometry, and its
verdict is a demand: rewrite the offsets table, regenerate the frames, re-run.
A run that walks past that demand -- ``ASTROM_CHECKPOINT_WARN_ONLY=1``, or a
restart that resumes at m3 -- leaves every later stage measuring the solution
against the m2 freeze and finding it unmoved, which is true and beside the
point, because the freeze is the misaligned thing.  Reading only the frozen
records, this gate called that field clean.

One kind of m2 correction is not a demand: the bulk consensus->reference term of
a MIRI band whose bulk is inherited from another band
(``alignment_config.InheritedBulk``).  The checkpoint drops it by design, so it
stays in the record forever.  It is listed, and does not refuse while it is
smaller than ``INHERITED_BULK_CAP_MAS``.  At or above that size it refuses like
any other correction, as do that band's per-exposure corrections.

Why the stop moved.  m3 and later cannot CHANGE the astrometry -- the solution
is frozen, which is what makes a shift there a defect -- so the check is a
measurement wired up as a control.  Raising inside the stage discarded every
other filter's finished work (the chain is ``afterok``), and it destroyed the
products an investigator needs, so every diagnosis began by re-running the
chain to get them back.  m2 is different: it is the one stage that can still
correct, its stop sends the field back for regeneration, and nothing downstream
can do that for it -- which is why this gate checks that the stop was obeyed
rather than grading m2's own verdict.  What is read from an m2 record here is
what it MEASURED, never its ``passed`` flag: an m2 that reached disk saying
false is an iteration that was stopped and re-run, and refusing on it would
block a field for a pass that has since been superseded.

Exit codes, matching the sibling gates in this directory:

    0  every checkpoint record in scope passed, on the current products
    1  at least one record has ``passed: false``, or a correcting-stage record
       holds corrections nothing applied, or a same-star region-map demotion
       (issue #965 item 2, ``reference_tie.region_map.status ==
       "recorded_nonblocking"``) does not check out against this gate's own
       sigma/flagged-fraction/worst-significant-cell thresholds -- REFUSE
    2  records exist but could not be read -- REFUSE (fail closed)
    3  the frozen stages have no verdict on the CURRENT products -- REFUSE
       (fail closed).  Either there are no records at all, or every frozen
       record predates the field's newest m2 and therefore describes products
       that have since been re-reduced.  Neither is a pass: a field whose
       frozen stages have not run is unverified, not verified.

Usage::

    python scripts/release/check_astrometry_checkpoints.py --field brick
    python scripts/release/check_astrometry_checkpoints.py --field brick \\
        --observations 001,004
"""
import argparse
import glob
import json
import math
import os
import re
import sys

from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
    REFERENCE_TIE_SOURCE_SUFFIX, _is_bulk_correction, parse_record_name,
    prefer_tokenised)
from jwst_gc_pipeline.photometry.naming import MIRI_FILTERS
from jwst_gc_pipeline.photometry.visit_consensus import (
    REGION_SMALL_BULK_MAX_FLAGGED_FRACTION, REGION_SMALL_BULK_SIGMA_TOL_MAS,
    REGION_SMALL_BULK_WORST_SIG_CAP_MAS)
from jwst_gc_pipeline.reduction.alignment_config import inherited_bulk

BASE = os.environ.get("GC_BASEPATH_OVERRIDE",
                      os.environ.get("JWST_BASE", "/orange/adamginsburg/jwst"))

#: m2 raises in place, so an m2 record that reached disk with ``passed: false``
#: is a run that was stopped and re-run.  Grading its VERDICT here would refuse
#: a field on the strength of an iteration that has since been superseded, so
#: these stages stay out of the pass/fail loop below; what is read from them is
#: their date (``_newest_correcting``, which supersedes older frozen records)
#: and their ``corrections`` (``_unapplied_correcting``, which refuses a field
#: whose chain went on without applying them).
CORRECTING_STAGES = ("m1", "m2", "m12")

#: On-sky size (mas) below which an inherited-bulk term that the run dropped by
#: design is reported without refusing the field (issue #1402).
INHERITED_BULK_CAP_MAS = 20.0

#: ``jw<5-digit program><3-digit observation><3-digit visit>``
_VISIT_ID_RE = re.compile(r"^jw(?P<proposal>\d{5})(?P<obs>\d{3})\d{3}$")


def _stage_index(stage):
    """``m5`` -> 5, ``m7_crossfilter`` -> 7.  ``None`` for an unparseable name."""
    m = re.match(r"^m(\d+)", str(stage or ""))
    return int(m.group(1)) if m else None


def _superseded_by_later_stage(info, rec, found, shipped_stages):
    """The later frozen record that answers this failure, or ``None``.

    The frozen ladder asks ONE question at every stage: is the solution still
    the one m2 froze?  A LATER stage on the SAME chain answering "no movement"
    is a measurement of that same property, on the same exposures, against the
    same m2 baseline -- and it is a measurement made after the failing one.  So
    an excursion that a later stage does not see did not reach the products the
    later stage describes.

    brick F200W is the live case (issue #258).  One chain, 22-24 July:

        m2  2/7 = (+1.90, -0.31)   the freeze
        m5  2/7 = (+4.06, -1.10)   MOVED 2.30 mas   <- FAILED, tol 2.0
        m6  2/7 = (+2.56, -0.42)   moved 0.68 mas   -- passed
        m7  2/7 = (+2.41, -0.34)   moved 0.51 mas   -- passed

    and brick ships the m7 products.  Refusing the field on m5 refuses it for a
    transient in an intermediate nobody receives, while the two later
    measurements of the same property, on the shipped stage, both say the
    solution held.

    ``shipped_stages`` is the guard, and it is what keeps this from being a
    blanket "a later pass forgives an earlier failure": if the RELEASE actually
    ships the failing stage's products, the failure is about something a user
    will download and is never superseded.  Empty/None means the caller did not
    say, and nothing is superseded -- fail closed.
    """
    idx = _stage_index(info["stage"])
    if idx is None or not shipped_stages:
        return None
    if info["stage"] in shipped_stages or f"m{idx}" in shipped_stages:
        return None
    date = str(rec.get("date") or "")
    best = None
    for _p, i2, r2 in found:
        if i2["stage"] in CORRECTING_STAGES or not r2.get("passed"):
            continue
        if (i2["filt"], i2["obs"]) != (info["filt"], info["obs"]):
            continue
        j = _stage_index(i2["stage"])
        if j is None or j <= idx:
            continue
        if str(r2.get("date") or "") <= date:
            continue          # not later in the same chain
        if best is None or j > _stage_index(best[1]["stage"]):
            best = (_p, i2, r2)
    return best


def _newest_correcting_records(found):
    """Newest correcting-stage RECORD, by ``(filter, obs)`` and overall.

    Same keys as ``_newest_correcting``, which is written in terms of this one;
    the difference is that the record comes back rather than just its date, so a
    caller can also read what m2 MEASURED and not only when it ran.
    """
    def _date(entry):
        return str(entry[2].get("date") or "")

    by_key, overall = {}, None
    for entry in found:
        if entry[1]["stage"] not in CORRECTING_STAGES:
            continue
        if overall is None or _date(entry) > _date(overall):
            overall = entry
        # ``(None, obs)``: the newest m2 of an observation from ANY filter, which
        # is the baseline an m7 cross-filter record (no filter of its own) is
        # dated against.  A joint ``_o002-998`` m2 describes each part.
        keys = [(entry[1]["filt"], entry[1]["obs"]), (entry[1]["filt"], None)]
        if entry[1]["obs"]:
            keys += [(None, part) for part in entry[1]["obs"].split("-")]
        for key in keys:
            if key not in by_key or _date(entry) > _date(by_key[key]):
                by_key[key] = entry
    return by_key, overall


def _newest_correcting(found):
    """Newest correcting-stage record date, by ``(filter, obs)`` and overall.

    m2 rewrites the offsets table and the field is re-reduced from it, so every
    frozen-stage verdict older than the newest m2 was measured on products that
    no longer exist.
    """
    by_key, overall = _newest_correcting_records(found)
    return ({k: str(v[2].get("date") or "") for k, v in by_key.items()},
            str(overall[2].get("date") or "") if overall is not None else "")


def _crossfilter_filters(rec):
    """The filters an m7 cross-filter record compared, upper-cased.

    Its anchor plus every ``filters[].filtername``.  Empty when the record does
    not say (an older schema, or a hand-written test record), and the caller
    then falls back to the observation's m2 from any filter.
    """
    if not isinstance(rec, dict):
        return set()
    names = set()
    anchor = rec.get("anchor_filter")
    if isinstance(anchor, str) and anchor:
        names.add(anchor.upper())
    filters = rec.get("filters")
    for entry in (filters if isinstance(filters, (list, tuple)) else ()):
        if isinstance(entry, dict) and isinstance(entry.get("filtername"), str):
            names.add(entry["filtername"].upper())
    return names


def _crossfilter_baseline_keys(info, rec, by_key):
    """The ``by_key`` keys whose m2 can supersede or govern an m7 cross-filter
    record of observation ``info["obs"]`` (``_o002-998`` names both parts).

    Only an m2 of one of the filters the record compared re-reduces the
    products it measured.  On gc-treasury the MIRI F770W m2 (2026-12-07) is the
    newest m2 of most observations; read as "any filter", it marked seven
    NIRCam F212N/F480M cross-filter failures SUPERSEDED although no NIRCam
    frame was re-reduced, and the gate refused the field on one record instead
    of eight.  A mixed-filter m2 (``filt == 'all'``) describes every filter and
    still counts, and so does a joint-token m2 (``_o001-002``) that shares an
    observation with the record.  A record that names no filters keeps the
    any-filter baseline (issue #1237).
    """
    parts = set(info["obs"].split("-"))
    own = _crossfilter_filters(rec)
    if not own:
        return [(None, part) for part in sorted(parts)]
    return [k for k in by_key
            if k[0] is not None and k[1] is not None
            and set(str(k[1]).split("-")) & parts
            and (str(k[0]).upper() in own or k[0] == "all")]


def _governing_correcting(info, by_key, overall, rec=None):
    """The correcting-stage record whose date makes THIS frozen record current.

    The same baseline ladder as ``_stale_against``, and deliberately so: a
    frozen record is graded current precisely because it is newer than this m2,
    so this m2 is the one whose verdict it is standing on.  For an m7
    cross-filter record that names its filters, that is the newest m2 of those
    filters in its own observation, or none.
    """
    if (info["filt"] is None and info["obs"]
            and _crossfilter_filters(rec)):
        own = [by_key[k] for k in _crossfilter_baseline_keys(info, rec, by_key)]
        if not own:
            return None
        return max(own, key=lambda e: str(e[2].get("date") or ""))
    for key in ((info["filt"], info["obs"]), (info["filt"], None)):
        if key in by_key:
            return by_key[key]
    return overall


def _as_float(value):
    """``value`` as a finite float, or ``None`` for anything that is not one."""
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if math.isfinite(out) else None


def _magnitude(corr):
    """On-sky size of a correction in mas, or ``None`` if it cannot be read."""
    dra, ddec = (_as_float(corr.get("dra_onsky_mas")),
                 _as_float(corr.get("ddec_onsky_mas")))
    return None if dra is None or ddec is None else math.hypot(dra, ddec)


def _is_inherited_bulk(corr):
    """True for a bulk consensus->reference term of a MIRI band that inherits
    its bulk, which ``cataloging._drop_inherited_bulk_corrections`` never
    applies.  Anything that cannot be identified answers False."""
    visit = _VISIT_ID_RE.match(str(corr.get("visit") or ""))
    if (visit is None or not _is_bulk_correction(corr)
            or REFERENCE_TIE_SOURCE_SUFFIX not in str(corr.get("source", ""))
            or str(corr.get("filtername") or "").lower() not in MIRI_FILTERS):
        return False
    return inherited_bulk(visit["proposal"].lstrip("0"), visit["obs"],
                          "mirimage") is not None


def _tolerated_inherited_bulk(rec):
    """The inherited-bulk terms of ``rec`` that are under the cap."""
    out = []
    for corr in rec.get("corrections") or []:
        mag = _magnitude(corr)
        if (mag is not None and mag < INHERITED_BULK_CAP_MAS
                and _is_inherited_bulk(corr)):
            out.append(corr)
    return out


def _pool_member_key(item, detector):
    """``(visit, exposure, vgroup, filtername, detector)`` as strings.

    Strings, so that ``2`` and ``"2"`` are one exposure; ``None`` stays ``None``
    so a missing key never equals a present one.  The offsets-table row a
    correction lands on is keyed by the same things (the table's ``Filter`` and
    ``Module`` columns included), which is what
    ``pool_corrections_to_table_granularity`` groups by.
    """
    def _s(value):
        return None if value is None else str(value).strip()
    return (_s(item.get("visit")), _s(item.get("exposure")),
            _s(item.get("vgroup")), _s(item.get("filtername")), _s(detector))


def _tested_corrections(rec):
    """``(items, pooling)`` -- the list m2 floored, rebuilt from its record.

    m2 writes ``corrections`` (one per DETECTOR) and then, on the module-locked
    channel, pools them to the granularity of the offsets table before it applies
    the floor (``cataloging._record_pooling``, ``astrometry_checkpoint.
    pool_corrections_to_table_granularity``).  A module-family row can only
    express the part the detectors share, so the per-detector remainder is
    discarded ON PURPOSE (issue #697) and is not something the run was ever
    obliged to apply.  The record keeps both the raw list and a ``pooling``
    block naming each pooled group, so the list the floor was applied to is
    recoverable:

    * every ``pooling.groups`` entry -- the pooled vector, which is what the
      caller floored -- and
    * every raw correction that no group covers: a detector that owned its row
      alone is passed through unpooled (it is not written to ``groups``, which
      lists only merged entries), and so is a bulk tie.

    A raw correction is covered by a group when its (visit, exposure, vgroup,
    filtername, detector) is one of the group's ``pooled_from`` detectors.
    Anything that does not match is left in the uncovered set, which is the
    direction that can only ADD to what is tested.

    A group is used only if at least one of its members matched a raw
    correction.  Records written before 2026-08-19 name their groups without a
    ``visit`` (11 of them on disk, e.g. cloudc F182M untokened: 49 raw
    corrections, 19 groups), so no member can be matched; adding those groups on
    top of the whole raw list would test vectors that are averages of
    corrections already in the list, and the report would say pooling left all
    49 alone.  A group with no matched member is dropped, and a record in which
    none matched is read raw, as if it carried no pooling block.

    ``pooling`` is ``None`` when there is no usable group (no block, no group
    entries, or none that matched), and ``items`` is then the raw list exactly
    as before.  Otherwise ``pooling`` is ``(n_raw, n_groups, n_uncovered)``
    counting the groups that matched.
    """
    raw = list(rec.get("corrections") or [])
    block = rec.get("pooling")
    listed = block.get("groups") if isinstance(block, dict) else None
    groups = ([g for g in listed if isinstance(g, dict)]
              if isinstance(listed, list) else [])
    if not groups:
        return raw, None
    raw_keys = [None if c.get("module") is None
                else _pool_member_key(c, c.get("module")) for c in raw]
    present = {k for k in raw_keys if k is not None}
    matched = []
    for group in groups:
        members = group.get("pooled_from")
        keys = ({_pool_member_key(group, m) for m in members}
                if isinstance(members, (list, tuple)) else set())
        if keys & present:
            matched.append((group, keys))
    if not matched:
        return raw, None
    covered = set().union(*(keys for _group, keys in matched))
    uncovered = [c for c, k in zip(raw, raw_keys)
                 if k is None or k not in covered]
    return ([group for group, _keys in matched] + uncovered,
            (len(raw), len(matched), len(uncovered)))


def _actionable_corrections(rec):
    """The corrections in an m2 record that the run was obliged to APPLY.

    m2 writes its record BEFORE the correction floor is applied
    (``cataloging._run_astrometry_stage_checkpoint``), so a non-empty
    ``corrections`` list is not by itself a demand: a field with a standing
    floor (cloudc and sgrc are at 8.0 mas, `m2_correction_floors`) passes and
    goes on when every residual is below it, and reading the raw list would
    refuse those fields for the state they are supposed to be in.  So apply the
    same filter the caller applied -- ``hypot`` of the on-sky terms against the
    floor the record itself carries, with the whole-consensus tie to the
    reference catalog exempt from the floor exactly as
    ``cataloging._is_whole_consensus_shift`` has it.

    The caller floors the POOLED list, not the raw per-detector one, so when the
    record carries a ``pooling`` block this reads ``_tested_corrections``: the
    pooled group vectors plus the raw corrections no group covers (issue #1527:
    sgrb2 F150W has 8 raw corrections >= 4.0 mas against a 4.0 floor and 0
    pooled ones, and m2 passed).  A record with no ``pooling`` block, or whose
    groups match none of its raw corrections (the pre-2026-08-19 schema has no
    group ``visit``), is read as before.  The items returned are otherwise the
    group dicts (which carry ``pooled_from``) and the uncovered raw corrections.

    Unreadable is COUNTED, where the caller raises: a correction with no finite
    on-sky magnitude cannot be shown to be sub-floor, and a gate that drops what
    it cannot read reports a clean field on the strength of a broken record.
    A record with no ``tolerances`` block predates the floor being written down,
    and 0.0 -- every correction actionable -- is the reading that does not
    invent a floor the run may never have had.

    The exception is ``_tolerated_inherited_bulk``: the run never applies an
    inherited-bulk term, so one under the cap is not a demand.
    """
    floor = _as_float((rec.get("tolerances") or {}).get("correction_floor_mas"))
    floor = 0.0 if floor is None else floor
    tolerated = _tolerated_inherited_bulk(rec)
    out = []
    for corr in _tested_corrections(rec)[0]:
        if corr in tolerated:
            continue
        mag = _magnitude(corr)
        if (REFERENCE_TIE_SOURCE_SUFFIX in str(corr.get("source", ""))
                or mag is None or mag >= floor):
            out.append(corr)
    return out


def _describe_correction(corr):
    """One line naming a correction the gate tested, for the report.

    A pooled group is named as one, with the detectors it was pooled from: it
    has no ``source`` (``_record_pooling`` does not write one), and printing it
    as if it were a per-detector measurement would misstate what was tested.
    """
    where = (f"visit {corr.get('visit')} exp {corr.get('exposure')} "
             f"{corr.get('module')}")
    size = (f"({corr.get('dra_onsky_mas')}, {corr.get('ddec_onsky_mas')}) mas")
    members = corr.get("pooled_from")
    if isinstance(members, (list, tuple)):
        return (f"{where} {size} [pooled mean of {','.join(map(str, members))}"
                f", max pair sep {corr.get('max_pair_sep_mas')} mas]")
    return f"{where} {size} [{corr.get('source')}]"


def _unapplied_correcting(current, by_key, overall):
    """``[(path, info, rec, corrections, witnesses)]`` -- m2 asked, nobody applied.

    m2 measuring a correction means the frames it just cataloged are misaligned
    by that much: the offsets table is rewritten, the im0 mosaics are
    stale-tagged, and the run is supposed to STOP so the frames can be
    regenerated from the corrected table.  When it stops, the frozen stages do
    not run again until after the regenerated frames have been through m2 once
    more -- and that second m2 record, the one this gate reads, carries no
    corrections.

    So a newest-m2 record that still holds actionable corrections, with frozen
    records for the same key recorded AFTER it, is the state where the chain
    went on without the regeneration.  Those frozen stages then measure the
    solution against the m2 freeze and find it unmoved, which is true and beside
    the point: the freeze itself is the misaligned one.  ``witnesses`` are the
    frozen records that ran anyway, which is what makes this different from the
    ordinary stopped-and-waiting field (rc 3).
    """
    witnesses, governing = {}, {}
    for entry in current:
        gov = _governing_correcting(entry[1], by_key, overall, entry[2])
        if gov is None or not _actionable_corrections(gov[2]):
            continue
        governing[gov[0]] = gov
        witnesses.setdefault(gov[0], []).append(entry)
    return [(gov[0], gov[1], gov[2], _actionable_corrections(gov[2]),
             witnesses[path])
            for path, gov in sorted(governing.items())]


def _region_map_findings(rec):
    """``[(visit, status, verified, detail)]`` from an m2/m12 record's per-visit
    ``reference_tie.region_map`` (issue #965 item 2).

    ``recorded_nonblocking`` is a claim the record makes about ITS OWN numbers
    -- flagged fraction, same-star sigma, worst significant cell, no uncovered
    cell -- and this gate RE-DERIVES the claim from those numbers rather than
    trusting the stored string, exactly as the module docstring for
    ``region_map`` promises.  A stale record, a hand-edit, or a future change
    to the thresholds that is not reflected in a re-run all show up here as a
    demotion that does not check out, and ``verified`` is ``False`` for it --
    the caller refuses.  The thresholds themselves are read from THIS gate's
    own imported ``visit_consensus`` constants, not from the record's stored
    ``sigma_tol_mas`` / ``max_flagged_fraction`` / ``worst_sig_off_cap_mas``:
    a record whose stored threshold has drifted from the constant that
    produced it (a hand-edit, or code that shipped a tighter bar after the
    record was written) is exactly the case re-deriving is for, and trusting
    the record's own copy of the threshold would silently wave it through.
    The record's stored thresholds are still read and reported in ``detail``
    for provenance, and a mismatch against the live constant is called out.

    ``not_applicable`` is not a finding -- there is no region map at all -- and
    is left out.  ``blocking`` is reported for visibility but is not itself a
    new refusal: an m2/m12 record that reached disk still carrying a blocking
    region map is already covered by the existing corrections/override
    machinery (m2 raises in place by default; a continued run shows up as
    CORRECTIONS NEVER APPLIED or OVERRIDDEN above).

    ``clean`` normally has nothing further to verify and is left out too, but
    is still reported, ``verified=None``, when the tile's grid carries a
    LOW-COVERAGE cell (issue #989: ``n_low_coverage`` > 0, or the grid could
    not be footprint-aligned at all, ``grid_aligned=False``) -- purely
    informational, since a low-coverage cell never relaxes or fails the gate
    on its own, but a tile that still has one after the fix is worth a human
    look (a genuinely partial corner of an irregular footprint, or a
    fallback that never got a rotation fit).
    """
    out = []
    for v in rec.get("visits", []):
        rm = ((v.get("reference_tie") or {}).get("region_map") or {})
        status = rm.get("status")
        if not status or status == "not_applicable":
            continue
        visit = v.get("visit")
        n_low_cov = rm.get("n_low_coverage") or 0
        grid_aligned = rm.get("grid_aligned")
        low_cov_note = ""
        if n_low_cov or grid_aligned is False:
            low_cov_note = (f", low_coverage_cells={n_low_cov}, "
                            f"grid_aligned={grid_aligned}")
        if status == "clean":
            if low_cov_note:
                out.append((visit, status, None,
                           f"grid geometry note{low_cov_note}"))
            continue
        if status == "recorded_nonblocking":
            n_measured = _as_float(rm.get("n_measured"))
            n_flagged = _as_float(rm.get("n_flagged"))
            frac = (n_flagged / n_measured
                    if n_measured and n_measured > 0 and n_flagged is not None
                    else None)
            sigma = _as_float(rm.get("same_star_sigma_mas"))
            worst_sig = _as_float(rm.get("worst_sig_off_mas"))
            n_uncovered = rm.get("n_uncovered")
            # Live constants, not the record's own stored copies -- see the
            # docstring above.
            sigma_tol = REGION_SMALL_BULK_SIGMA_TOL_MAS
            max_frac = REGION_SMALL_BULK_MAX_FLAGGED_FRACTION
            worst_sig_cap = REGION_SMALL_BULK_WORST_SIG_CAP_MAS
            verified = bool(
                n_uncovered == 0 and frac is not None and frac <= max_frac
                and sigma is not None and sigma <= sigma_tol
                and worst_sig is not None and worst_sig <= worst_sig_cap)
            stale_note = ""
            recorded_sigma_tol = _as_float(rm.get("sigma_tol_mas"))
            recorded_max_frac = _as_float(rm.get("max_flagged_fraction"))
            recorded_worst_cap = _as_float(rm.get("worst_sig_off_cap_mas"))
            if (recorded_sigma_tol is not None and recorded_sigma_tol != sigma_tol
                    or recorded_max_frac is not None and recorded_max_frac != max_frac
                    or recorded_worst_cap is not None and recorded_worst_cap != worst_sig_cap):
                stale_note = (
                    f", STALE THRESHOLDS recorded (sigma_tol={recorded_sigma_tol}, "
                    f"max_frac={recorded_max_frac}, worst_sig_cap={recorded_worst_cap} "
                    f"vs live {sigma_tol}/{max_frac}/{worst_sig_cap})")
            detail = (f"n_flagged={rm.get('n_flagged')}/{rm.get('n_measured')} "
                      f"({'n/a' if frac is None else f'{frac:.1%}'} <= "
                      f"{max_frac}), sigma={sigma} mas (<= {sigma_tol}), "
                      f"worst_sig_off={worst_sig} mas (<= {worst_sig_cap}), "
                      f"n_uncovered={n_uncovered}{stale_note}{low_cov_note}")
            out.append((visit, status, verified, detail))
        elif status == "blocking":
            detail = (f"n_flagged={rm.get('n_flagged')}/{rm.get('n_measured')}, "
                      f"n_uncovered={rm.get('n_uncovered')}{low_cov_note}")
            out.append((visit, status, None, detail))
        else:
            out.append((visit, status, False,
                        f"unrecognized region_map status {status!r}"))
    return out


def _stale_against(info, rec, by_key, overall):
    """The m2 date this frozen record is older than, or ``""`` if it is current.

    Most specific baseline first: the same filter and observation, then the same
    filter in any observation.

    An m7 cross-filter record has no filter of its own.  It is dated against
    the newest m2 of ITS OWN observation (issue #1237) and of the filters it
    compared (its anchor and ``filters[].filtername``); for a joint
    ``_o002-998`` token, of either observation.  Another observation's m2, or
    another instrument's, re-reduces other exposures and says nothing about
    this record's products, so it never supersedes it.  A record that names no
    filters is dated against its observation's m2 from any filter.  Only a
    record with no observation falls back to the field's newest m2.  A record
    whose observation has no m2 of its own at all has nothing to be older than
    and is graded.
    """
    date = str(rec.get("date") or "")
    if info["filt"] is None and info["obs"]:
        own = [by_key[k] for k in _crossfilter_baseline_keys(info, rec, by_key)
               if k in by_key]
        if not own:
            return ""
        newest = max(own)
        return newest if date < newest else ""
    for key in ((info["filt"], info["obs"]), (info["filt"], None)):
        if key in by_key:
            return by_key[key] if date < by_key[key] else ""
    return overall if (overall and date < overall) else ""


def _who(info):
    """``m5/F200W/o001`` -- the record's identity, as the report spells it."""
    return "/".join(x for x in (info["stage"], info["filt"],
                                info.get("module") or (
                                    f"{info['legacy_module']}(legacy)"
                                    if info.get("legacy_module") else None),
                                (f"o{info['obs']}" if info["obs"] else None))
                    if x)


def _print_justification(ov):
    """The operator's written reason, or the fact that there is none."""
    reason = (ov.get("reason") or "").strip()
    if reason:
        print(f"    [override] justification: {reason}")
    else:
        print(f"    [override] NO JUSTIFICATION RECORDED -- CLAUDE.md "
              f"requires one; set {ov.get('reason_env')} on the run")


def _used_override(rec):
    """The record's ``gate_override`` block if a gate was demoted, else None."""
    ov = rec.get("gate_override")
    return ov if isinstance(ov, dict) and ov.get("used") else None


def _obs_in_scope(obs, observations):
    """Is a record's observation token inside the release's scope?

    A joint registration writes both observations into one token
    (``_o002-998``); it describes each of them, so it is in scope when the
    release ships EITHER.  Requiring the whole token to appear in
    ``--observations`` would silently drop the only record covering an
    observation that IS being shipped.
    """
    return any(part in observations for part in str(obs).split("-"))


def records(field, observations=None):
    """``[(path, parsed-name, record)]`` for the field's ``*_latest`` records."""
    d = os.path.join(BASE, field, "astrometry_checkpoints")
    out, unreadable = [], []
    for path in sorted(glob.glob(os.path.join(d, "checkpoint_*_latest.json"))):
        info = parse_record_name(os.path.basename(path))
        if info is None:
            continue
        if observations and info["obs"] and not _obs_in_scope(info["obs"],
                                                              observations):
            continue
        try:
            with open(path) as fh:
                out.append((path, info, json.load(fh)))
        except (OSError, ValueError) as ex:
            unreadable.append((path, f"{type(ex).__name__}: {ex}"))
    return _prefer_module_records(_prefer_tokenised(out)), unreadable


def _prefer_tokenised(found):
    """Drop an UNTOKENISED record when a tokenised sibling exists.

    The rule lives in ``astrometry_checkpoint.prefer_tokenised`` (issue #827) so
    that the gate and the secondary readers cannot disagree about which record
    is current.  Sickle's untokened m3/F187N (2026-08-05) is superseded by its
    tokenised one (2026-08-17) under it; ngc6334's ``_j7213`` token counts as
    tokenised.
    """
    return prefer_tokenised(found)


_LEGACY_CONTEXT_MODULE_RE = re.compile(r"(?:^|\s)(?P<module>[a-z]+) \[[^\]]*\]\s*$")


def _legacy_module(rec):
    """The merge module a module-less m7 cross-filter record was run for.

    Read from ``context``, which ``cataloging._run_crossfilter_astrom_checkpoint``
    callers write as ``f"{target} {module} [{phase}]"``.  Accepted only when the
    token before the bracket is a plain lower-case word; anything else gives
    ``None`` and the record keeps being graded.
    """
    m = _LEGACY_CONTEXT_MODULE_RE.search(str(rec.get("context") or ""))
    return m.group("module") if m else None


def _prefer_module_records(found):
    """Drop a MODULE-LESS m7 cross-filter record that a module record replaces.

    The production m7 loop runs the cross-filter check once per merge module
    (nrca, nrcb, merged).  Until issue #1254 all of them wrote
    ``checkpoint_m7_crossfilter_oNNN``, so the last module's verdict replaced
    the earlier ones' and an nrcb FAIL followed by a merged PASS was invisible.
    Records are now ``checkpoint_m7_crossfilter_<module>_oNNN`` and each is
    graded.

    A module-less record is a legacy file.  Its module is inferred from its
    ``context`` (``_legacy_module``).  It is superseded -- not graded -- only
    when a module record for THAT SAME module and the same (obs, proposal)
    exists that is at least as new.  A run restricted to one module (cutouts,
    ``MODULES=nrcb``) therefore cannot hide a legacy failure of another module.
    A legacy record whose module cannot be inferred, or that is newer than the
    matching module record, or has none, is still graded.  Kept legacy records
    carry ``legacy_module`` so reports name them ``nrcb(legacy)``.
    """
    def _is_xf(i):
        return i["stage"] == "m7_crossfilter"

    newest_module = {}
    for _p, i, r in found:
        if _is_xf(i) and i.get("module"):
            key = (i["obs"], i["proposal"], i["module"])
            d = str(r.get("date") or "")
            if key not in newest_module or d > newest_module[key]:
                newest_module[key] = d
    out = []
    for p, i, r in found:
        if _is_xf(i) and not i.get("module"):
            mod = _legacy_module(r)
            if mod:
                newest = newest_module.get((i["obs"], i["proposal"], mod))
                if newest is not None and str(r.get("date") or "") <= newest:
                    continue
                i = dict(i, legacy_module=mod)
        out.append((p, i, r))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--field", required=True)
    ap.add_argument("--observations", default="",
                    help="comma-separated obsids to scope to (e.g. 001,004)")
    ap.add_argument("--shipped-stages", default="",
                    help="comma-separated stages whose products this release "
                         "actually ships (e.g. m7,m8). A failure at a stage "
                         "that is NOT shipped, and that a LATER stage of the "
                         "same chain measured as passing, describes an "
                         "intermediate nobody receives and is reported as "
                         "superseded rather than refused. Omit to supersede "
                         "nothing (fail closed).")
    ap.add_argument("--scan", action="store_true",
                    help="accepted for symmetry with the sibling gates; this "
                         "check always scans every record in scope")
    args = ap.parse_args(argv)
    # Accept BOTH spellings.  This gate keys on the bare obsid a record name
    # carries (`checkpoint_m3_F212N_o007_latest.json` -> "007"), while
    # `stage_release._release_observations` -- shared with the overlap gate --
    # yields PROPOSAL-obs keys ("02221-002").  Parsing those as bare obsids
    # matched nothing, so every TOKENISED record was silently dropped; with the
    # newest m2 among them, a superseded failure came back as live and refused
    # the field.  Measured on 2026-08-20: cloudc read "1 FAILED" (m3/F182M,
    # 2026-08-06) under the proposal-obs spelling and "0 FAILED, superseded by
    # the 2026-08-12 m2" under the bare one; arches the same with m3/F212N.
    # A false FAILED sends someone hunting an astrometry defect that is not there.
    obs = set()
    for token in args.observations.split(","):
        token = token.strip()
        if not token:
            continue
        obs.add(token.rsplit("-", 1)[-1].lstrip("o"))

    found, unreadable = records(args.field, obs or None)
    if unreadable:
        for path, why in unreadable:
            print(f"UNREADABLE {os.path.basename(path)}: {why}", file=sys.stderr)
        print(f"\nREFUSING: {len(unreadable)} astrometry checkpoint record(s) for "
              f"'{args.field}' could not be read, so the field's frozen-stage "
              f"astrometry is unconfirmed.", file=sys.stderr)
        return 2
    if not found:
        print(f"REFUSING: no astrometry checkpoint records for '{args.field}' "
              f"under {os.path.join(BASE, args.field, 'astrometry_checkpoints')}"
              f"{' (observations ' + ','.join(sorted(obs)) + ')' if obs else ''}."
              f"\nA field that never ran the checkpoint is UNVERIFIED, not "
              f"verified.  Run the cataloging chain, or scope --observations to "
              f"the ones this release ships.", file=sys.stderr)
        return 3

    shipped_stages = {t.strip() for t in args.shipped_stages.split(",")
                      if t.strip()}
    by_key, overall = _newest_correcting(found)
    correcting_by_key, correcting_overall = _newest_correcting_records(found)
    failed, stale, current, answered = [], [], [], []
    for path, info, rec in found:
        if info["stage"] in CORRECTING_STAGES:
            continue
        older_than = _stale_against(info, rec, by_key, overall)
        if older_than:
            stale.append((path, info, rec, older_than))
            continue
        current.append((path, info, rec))
        if rec.get("passed"):
            continue
        later = _superseded_by_later_stage(info, rec, found, shipped_stages)
        if later is not None:
            answered.append((path, info, rec, later))
            continue
        failed.append((path, info, rec))

    unapplied = _unapplied_correcting(current, correcting_by_key,
                                      correcting_overall)

    # Item 2 of issue #965: report and re-verify every same-bulk region-map
    # demotion recorded on the NEWEST correcting-stage record per (filter,
    # obs) -- the same set `_unapplied_correcting` grades corrections
    # against, deduplicated by path since one record can be `overall` and
    # also the newest for its own (filter, obs).
    _region_records, _seen = [], set()
    for entry in list(correcting_by_key.values()) + (
            [correcting_overall] if correcting_overall is not None else []):
        if entry is None or entry[0] in _seen:
            continue
        _seen.add(entry[0])
        _region_records.append(entry)
    region_unverified = []
    region_demoted_verified = []
    region_blocking = []
    region_clean_notes = []
    for path, info, rec in _region_records:
        for visit, status, verified, detail in _region_map_findings(rec):
            if status == "recorded_nonblocking" and verified:
                region_demoted_verified.append((path, info, rec, visit, detail))
            elif status == "blocking":
                region_blocking.append((path, info, rec, visit, detail))
            elif status == "clean":
                # A grid-geometry NOTE only (PR #989 review, BLOCKING): a
                # low-coverage cell or a grid that could not be
                # footprint-aligned, on an otherwise `clean` tile, never fails
                # or relaxes this gate on its own -- see the `clean` branch of
                # `_region_map_findings`'s docstring.  Before this split it
                # fell into the `else` below and reached `region_unverified`,
                # so a clean field with a thin chamfered corner, or any tile
                # whose grid fell back, was refused with a message naming a
                # "demotion" that never happened.
                region_clean_notes.append((path, info, rec, visit, detail))
            else:
                region_unverified.append((path, info, rec, visit, status, detail))
    inherited_notes = [(path, info, rec, corr)
                       for path, info, rec in _region_records
                       for corr in _tolerated_inherited_bulk(rec)]

    n_frozen = len(current) + len(stale)
    # Summary FIRST.  It goes to stdout and the verdict goes to stderr, so on a
    # terminal the two interleave by order of printing -- and a verdict that
    # cites counts printed after it reads backwards.
    print(f"{args.field}: {len(found)} checkpoint record(s), {n_frozen} at a "
          f"frozen stage ({len(stale)} superseded), {len(failed)} FAILED"
          + (f", {len(answered)} answered by a later stage" if answered else "")
          + (f", {len(unapplied)} m2 record(s) with corrections nothing applied"
             if unapplied else "")
          + (f", {len(inherited_notes)} inherited-bulk term(s) under "
             f"{INHERITED_BULK_CAP_MAS:g} mas not applied by design"
             if inherited_notes else "")
          + (f", {len(region_demoted_verified)} region-map demotion(s) "
             f"verified" if region_demoted_verified else "")
          + (f", {len(region_clean_notes)} region-map geometry note(s)"
             if region_clean_notes else "")
          + (f", {len(region_unverified)} region-map demotion(s) UNVERIFIED"
             if region_unverified else ""))
    sys.stdout.flush()
    for path, info, rec, corr in inherited_notes:
        print(f"INHERITED BULK NOT APPLIED {_who(info)} visit "
              f"{corr.get('visit')}  ({os.path.basename(path)}, "
              f"{rec.get('date')}): "
              f"({_as_float(corr.get('dra_onsky_mas')):+.1f}, "
              f"{_as_float(corr.get('ddec_onsky_mas')):+.1f}) mas, "
              f"{_magnitude(corr):.1f} mas on-sky against the reference "
              f"catalog.  This band inherits its bulk, so the run does not "
              f"apply the term; under the {INHERITED_BULK_CAP_MAS:g} mas cap "
              f"it does not block.")
    for path, info, rec, visit, detail in region_demoted_verified:
        print(f"REGION MAP DEMOTED (verified) {_who(info)} visit {visit}  "
              f"({os.path.basename(path)}, {rec.get('date')}): {detail} -- "
              f"the same-star spatial gate was dirty but the bulk correction "
              f"was recorded and APPLIED per issue #965 item 2.  Non-blocking.")
    for path, info, rec, visit, detail in region_clean_notes:
        print(f"REGION MAP GEOMETRY NOTE {_who(info)} visit {visit}  "
              f"({os.path.basename(path)}, {rec.get('date')}): {detail} -- "
              f"informational only (issue #989); a low-coverage cell or a grid "
              f"that could not be footprint-aligned never fails or relaxes "
              f"this gate on its own.  Worth a human look if the footprint is "
              f"irregular or the grid fell back, but it does not block.")
    for path, info, rec, visit, status, detail in region_unverified:
        print(f"\nREGION MAP DEMOTION UNVERIFIED {_who(info)} visit {visit}  "
              f"({os.path.basename(path)}, {rec.get('date')}, status={status}): "
              f"{detail}")
        print(f"    the record claims a non-blocking demotion that its own "
              f"numbers do not support (or reports a status this gate does "
              f"not recognize) -- re-run m2 for this visit rather than "
              f"shipping on an unverifiable claim.")
    for path, info, rec, visit, detail in region_blocking:
        print(f"REGION MAP BLOCKING {_who(info)} visit {visit}  "
              f"({os.path.basename(path)}, {rec.get('date')}): {detail} -- "
              f"already covered by the corrections/override checks above.")
    for path, info, rec, (_lp, li, lr) in answered:
        who = _who(info)
        print(f"ANSWERED BY A LATER STAGE {who}: recorded FAILED "
              f"{rec.get('date')}, but {li['stage']} measured the same property "
              f"on the same exposures at {lr.get('date')} and passed. This "
              f"release does not ship {info['stage']} products "
              f"(shipped: {','.join(sorted(shipped_stages)) or 'none declared'}), "
              f"so the excursion did not reach anything a user receives.")
        for line in (rec.get("failures") or [])[:4]:
            print(f"    was: {line}")
    for path, info, rec, older_than in stale:
        who = _who(info)
        print(f"SUPERSEDED {who}: recorded {rec.get('date')}, but m2 last ran "
              f"{older_than} -- this verdict is about products that have since "
              f"been re-reduced"
              f"{'' if rec.get('passed') else ' (it says FAILED, and that is not a statement about what is on disk now)'}")
    for path, info, rec in failed:
        who = _who(info)
        print(f"\nFAILED {who}  ({os.path.basename(path)}, {rec.get('date')})")
        for line in (rec.get("failures") or []):
            print(f"    {line}")
        for line in (rec.get("unverified_blocking") or []):
            print(f"    [measured and refused] {line}")
        # Whether the run STOPPED here or walked past it.  Both leave the same
        # `passed: false`, and until the record carried this the difference
        # existed only in a SLURM log: issue #258 is a red m5 record whose run
        # continued, with nothing on disk saying why.  `None` means the record
        # predates the field, which is not the same as "not overridden".
        ov = rec.get("gate_override")
        if ov is None:
            print("    [override] not recorded -- this record predates the "
                  "field, so whether the run stopped here is not knowable "
                  "from it")
        elif ov.get("used"):
            print(f"    [override] {ov.get('env')}=1 was set: the run "
                  f"CONTINUED past this failure")
            _print_justification(ov)
    # An overridden PASS.  The block above is inside the `failed` loop, and
    # the broadest override never produces a record that reaches it:
    # ASTROM_CHECKPOINT_WARN_ONLY demotes the stage's raise, so the record is
    # written `passed: true`, and a correcting stage is skipped before it
    # enters any list at all.  arches ran its m2 repair pass that way and this
    # gate printed "0 FAILED", exit 0, with the operator's justification alive
    # only in a SLURM log (#581).  Report a demoted gate wherever it sits and
    # whatever its verdict; a superseded record is left to the SUPERSEDED line
    # above, which already says it describes products that no longer exist.
    #
    # Reporting only.  Whether an overridden pass should also REFUSE the field
    # is a policy question this gate does not answer, and the exit codes are
    # unchanged by this block.
    _already_said = {p for p, _i, _r in failed}
    _superseded = {p for p, _i, _r, _o in stale}
    for path, info, rec in found:
        if path in _already_said or path in _superseded:
            continue
        ov = _used_override(rec)
        if ov is None:
            continue
        print(f"\nOVERRIDDEN {_who(info)}  ({os.path.basename(path)}, "
              f"{rec.get('date')}): {ov.get('env')}=1 was set and the record "
              f"reads passed={bool(rec.get('passed'))} -- a blocking check was "
              f"DEMOTED on this run, so the verdict is not an unassisted one.")
        _print_justification(ov)
    for path, info, rec, corrections, witnesses in unapplied:
        ran_on = ", ".join(sorted({_who(i) for _p, i, _r in witnesses}))
        print(f"\nCORRECTIONS NEVER APPLIED {_who(info)}  "
              f"({os.path.basename(path)}, {rec.get('date')})")
        print(f"    {len(corrections)} correction(s) at or above the "
              f"{(rec.get('tolerances') or {}).get('correction_floor_mas')} mas "
              f"floor, and this is the NEWEST {info['stage']} for this key -- "
              f"so no post-regeneration {info['stage']} has run since.")
        print(f"    {len(witnesses)} frozen record(s) were written AFTER it "
              f"({ran_on}), so the chain went on rather than stopping for the "
              f"regeneration {info['stage']} asked for.")
        pooling = _tested_corrections(rec)[1]
        if pooling is not None:
            n_raw, n_groups, n_uncovered = pooling
            print(f"    m2 pooled its {n_raw} per-detector correction(s) to "
                  f"offsets-table rows before flooring them, so this counts "
                  f"the {n_groups} pooled vector(s) and {n_uncovered} "
                  f"correction(s) pooling left alone, as m2 tested them -- "
                  f"not the per-detector list.")
        for corr in sorted(corrections,
                           key=lambda c: -(_magnitude(c) or math.inf))[:4]:
            print(f"    largest: {_describe_correction(corr)}")
        large = [c for c in corrections if _is_inherited_bulk(c)]
        if large:
            print(f"    {len(large)} of these are inherited-bulk term(s) at or "
                  f"above the {INHERITED_BULK_CAP_MAS:g} mas cap (or "
                  f"unreadable).  The run never applies them, so a table row "
                  f"is not the remedy: check the donor band's row, the fixed "
                  f"differential, and the field roll on these frames.")
    if not failed and not current:
        # rc 3 covers two states and the remedy is the same for both, but they
        # are different situations for whoever picks the field up, so they get
        # different sentences.  Saying "all 0 frozen record(s) predate the
        # field's newest m2" to a field that has never run a frozen stage --
        # sgrb2, 33 m2 records and no m3 -- states two things that are not true
        # of it.
        if stale:
            print(f"\nREFUSING TO STAGE '{args.field}': the frozen stages have "
                  f"no verdict on the CURRENT products -- all {len(stale)} "
                  f"frozen record(s) predate the field's newest m2, so they "
                  f"describe products that have since been re-reduced.  That is "
                  f"not a pass and it is not a failure either: re-run m3..m7 so "
                  f"the checkpoint judges what is actually on disk.",
                  file=sys.stderr)
        else:
            print(f"\nREFUSING TO STAGE '{args.field}': the frozen stages have "
                  f"NEVER RUN for this field/observation set -- "
                  f"{len(found)} checkpoint record(s) on disk and not one of "
                  f"them is m3 or later.  A field whose frozen stages have not "
                  f"run is unverified, not verified: run the cataloging chain "
                  f"past m2.", file=sys.stderr)
        return 3
    if failed:
        print(f"\nREFUSING TO STAGE '{args.field}': {len(failed)} frozen-stage "
              f"astrometry checkpoint(s) FAILED.  These were recorded rather "
              f"than raised inside the chain (ASTROM_CHECKPOINT_ENFORCE="
              f"release, the default), which is why the products exist -- use "
              f"them to diagnose.  The field does not ship until the "
              f"checkpoint passes.", file=sys.stderr)
    if unapplied:
        n = sum(len(c) for _p, _i, _r, c, _w in unapplied)
        n_inherited = sum(1 for _p, _i, _r, c, _w in unapplied
                          for corr in c if _is_inherited_bulk(corr))
        remedy = []
        if n > n_inherited:
            remedy.append(
                "Apply the corrections "
                "(scripts/reduction/apply_m2_checkpoint_corrections.py), "
                "REGENERATE the affected frames from _cal, and re-run "
                "cataloging from m2 so a post-regeneration record exists.")
        if n_inherited:
            remedy.append(
                f"{n_inherited} of them are inherited-bulk term(s): do NOT "
                f"write those to an offsets table (that script does not drop "
                f"them, and the row would add to the donor bulk).  Fix what "
                f"the band inherits (donor row, fixed differential, field "
                f"roll), regenerate from _cal and re-run cataloging from m2.")
        print(f"\nREFUSING TO STAGE '{args.field}': {n} astrometry "
              f"correction(s) across {len(unapplied)} correcting-stage record(s) "
              f"were MEASURED and never applied -- the frozen stages ran on top "
              f"of them.  A frozen stage asks only whether the solution still "
              f"matches the m2 freeze, so it passes while the freeze itself is "
              f"the misaligned one.  {'  '.join(remedy)}", file=sys.stderr)
    if region_unverified:
        print(f"\nREFUSING TO STAGE '{args.field}': {len(region_unverified)} "
              f"same-star region-map demotion(s) (issue #965 item 2) do not "
              f"check out against their own recorded numbers, or report a "
              f"status this gate does not recognize.  A field ships on a "
              f"'recorded_nonblocking' region map only when this gate can "
              f"independently confirm the sigma and flagged-fraction "
              f"thresholds from the record -- re-run m2 for the visit(s) "
              f"named above.", file=sys.stderr)
    # A field whose CORRECTING stage never ran at all.  The frozen stages ask
    # only "has the solution moved since the m2 freeze"; with no m1/m2/m12
    # record there is no freeze, so a clean frozen sweep certifies that nothing
    # moved away from a solution nothing ever verified.  wd2 is the live case:
    # 73 records, every one m7, and this gate printed "18 at a frozen stage,
    # 0 FAILED" and exited 0 (issue #728).
    #
    # Deliberately narrower than the two refusals above.  It fires only when
    # frozen records are CURRENT -- a field with no records at all, or only
    # superseded ones, is already refused by the rc=3 block, which says
    # something more accurate about it.  Measured across every field on disk
    # (2026-09-07): wd2 is the only one this newly refuses; the other 23 all
    # carry correcting-stage records.
    if current and not correcting_overall:
        print(f"\nREFUSING TO STAGE '{args.field}': not one CORRECTING-stage "
              f"record (m1/m2/m12) exists for this field, so there is no frozen "
              f"solution for the {len(current)} current frozen-stage record(s) "
              f"to have held to.  A frozen stage asks whether the astrometry "
              f"MOVED since m2; with no m2 it can only answer 'not since a "
              f"measurement that was never made'.  Run the cataloging chain "
              f"from m2 so the field's solution is verified before the frozen "
              f"stages certify it.", file=sys.stderr)
        return 1
    if failed or unapplied or region_unverified:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
