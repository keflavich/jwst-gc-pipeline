#!/usr/bin/env python
"""Run an astrometry checkpoint from the command line.

Two modes:

* **visit** (default): per-(visit, filter) consensus checkpoint over per-frame
  catalogs — build the visit consensus, re-measure every exposure against it,
  tie the consensus to the reference with the multi-check ladder, and (at the
  m2 stage, with ``--apply``) correct the offsets table + stale-tag the im0
  ``_i2d`` mosaics.

* **crossfilter**: the m7 cross-band agreement check over vetted merged
  catalogs (anchor filter nearest VIRAC2 Ks; <5 mas bulk per filter; no
  significant 2" cell above 15 mas).

Examples
--------
Visit checkpoint (measure only)::

    python run_astrometry_checkpoint.py --stage m2 \
        --catalog-glob '/orange/adamginsburg/jwst/brick/F212N/f212n_*_visit*_exp*_m2_daophot_basic.fits' \
        --filter F212N \
        --refcat /orange/adamginsburg/jwst/brick/catalogs/gaia_virac2_refcat_epoch2022.70.fits \
        --basepath /orange/adamginsburg/jwst/brick

Apply corrections (m2 only)::

    ... --apply --offsets-table /orange/adamginsburg/jwst/brick/offsets/Offsets_JWST_Brick2221_VIRAC2locked.csv --mark-stale

Cross-filter checkpoint::

    python run_astrometry_checkpoint.py --crossfilter \
        --catalog F212N=/path/f212n_..._vetted.fits --catalog F405N=/path/f405n_..._vetted.fits \
        --refcat ... --basepath ...
"""
import argparse
import glob
import json
import re
import sys

from astropy.table import Table

from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
    CORRECTION_STAGES, attach_bulk_prior, find_i2d_for_filter, mark_i2d_stale,
    resolve_tie_reference, run_crossfilter_checkpoint, run_visit_checkpoint,
    seed_offsets_table_from_consensus, update_offsets_table,
    _target_from_basepath,
)
# The floor filter is IMPORTED, not re-implemented.  The m12 path
# (cataloging._run_astrometry_stage_checkpoint) applies exactly this function to
# exactly these corrections, and two copies of a five-line magnitude test are
# how the two paths drift apart -- which is the defect this fixes.
from jwst_gc_pipeline.photometry.cataloging import _floor_actionable_corrections
from jwst_gc_pipeline.photometry.m2_correction_floors import m2_correction_floor
from jwst_gc_pipeline.photometry.naming import (
    MODULE_BLIND_LABEL_ORDER, choose_perframe_variants, is_perframe_catalog_name,
    perframe_variant_summary)
from jwst_gc_pipeline.photometry.consensus_catalog import consensus_obs_token
from jwst_gc_pipeline.photometry.satstar_consensus import load_exposure_satstars
from jwst_gc_pipeline.photometry.visit_consensus import load_reference_catalog


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stage", default="m2",
                   help="merge stage token (m2 = the m12 merge; m3..m6 = "
                        "stability checks; corrections only at "
                        f"{CORRECTION_STAGES})")
    p.add_argument("--filter", dest="filtername", default=None)
    p.add_argument("--catalog-glob", action="append", default=[],
                   help="glob(s) for per-frame catalogs (visit mode).  A glob "
                        "ending in _daophot_<kind>.fits also takes the m3..m7 "
                        "merge-label-tokened names (..._lbl<label>.fits); one "
                        "spelling per frame is kept (merged > nrca > nrcb > "
                        "... > legacy)")
    p.add_argument("--catalog", action="append", default=[],
                   help="FILTER=path vetted merged catalog (crossfilter mode)")
    p.add_argument("--crossfilter", action="store_true")
    p.add_argument("--module", default="", type=str.lower,
                   choices=("", "merged", "nrca", "nrcb"),
                   help="crossfilter mode: merge module the record is keyed on "
                        "(merged/nrca/nrcb).  The m7 gate grades each module's "
                        "latest record, so a manual re-run supersedes the "
                        "production record only when it carries the same "
                        "module; without it the record is a module-less "
                        "legacy one (issue #1212)")
    p.add_argument("--anchor-bright-c", type=float, default=None, metavar="C",
                   help="crossfilter mode: tie the anchor to the reference on "
                        "its brightest K = clamp(C * n_ref_in_footprint, 5000, "
                        "n_reliable) stars, with the K/2 tie required to "
                        "agree (issue #1212).  Default: off, whole reliable "
                        "sample.  CROSSFILTER_ANCHOR_BRIGHT_C sets it too")
    p.add_argument("--refcat", default=None,
                   help="gaia+virac2 seed refcat FITS (build_gaia_virac2_refcat_byquery)")
    p.add_argument("--basepath", default=None)
    p.add_argument("--record-dir", default=None)
    p.add_argument("--proposal-id", default=None,
                   help="proposal id, for the per-observation filename token of "
                        "the m2 per-filter consensus catalog (see obs_token)")
    p.add_argument("--obsid", default=None,
                   help="observation id, ditto -- and with --mark-stale it "
                        "SCOPES the stale-tag to this observation's mosaics "
                        "(one <FILTER>/pipeline directory holds every "
                        "observation's; unscoped, one observation's correction "
                        "quarantines the others' good mosaics).  Padding does "
                        "not matter (3 == 003), but an obsid with no product "
                        "in the directory RAISES rather than tagging zero")
    p.add_argument("--field", default=None,
                   help="field token for alignment_config.resolve (visit mode "
                        "only) -- needed to pick up a field-specific "
                        "FieldAlignment entry (e.g. tie_through_reference_filter). "
                        "Falls back to --obsid when omitted, which is "
                        "equivalent for a proposal-wide entry (fields=None, "
                        "e.g. gc-treasury/10678) but wrong for a "
                        "per-observation one, so pass --field explicitly for "
                        "those")
    p.add_argument("--offsets-table", default=None)
    p.add_argument("--apply", action="store_true",
                   help="apply implied corrections to --offsets-table "
                        "(correction stages only).  UPDATES existing rows: a "
                        "correction matching no row hard-fails, by design.  "
                        "For a filter the table has never carried, use --seed")
    p.add_argument("--seed", action="store_true",
                   help="with --apply: UPSERT instead of update -- create the "
                        "table if absent, add to a matching row, INSERT a row "
                        "for an exposure not previously flagged.  This is the "
                        "bootstrap path (seed_offsets_table_from_consensus), "
                        "the one the in-pipeline m2 checkpoint uses.  Needs "
                        "--proposal-id and --obsid")
    p.add_argument("--pool", action="store_true",
                   help="Pool per-detector corrections to the granularity of the offsets table before applying them (module-family rows cannot express a per-detector shift, and un-pooled corrections are SUMMED onto the shared row).  This is what the one-correction-per-row refusal asks for.  Not compatible with --seed: the seeder writes rows at the granularity of the corrections it is handed, so there is nothing to pool onto yet.")
    p.add_argument("--mark-stale", action="store_true",
                   help="with --apply: stale-tag the filter's im0 _i2d mosaics "
                        "(renamed *_im0_badastrom.fits)")
    p.add_argument("--brightness", default=None, metavar="CATALOG",
                   help="position-vs-brightness systematics check: measure the "
                        "matched-pair residual vs the reference as a function "
                        "of source magnitude (needs --refcat). A pointing "
                        "reference must show NO trend (saturation-core bias / "
                        "wing-fit substitution class). Exit 1 on a flagged bin "
                        "or a significant slope.")
    p.add_argument("--brightness-tol-mas", type=float, default=5.0)
    p.add_argument("--no-satstars", action="store_true",
                   help="do not add the exposures' repeatable satstar fits "
                        "(>= 2 exposures within 0.1\", rms <= 5 mas) to the "
                        "reference-tie consensus (issue #957).  The pipeline "
                        "adds them unless ASTROM_SATSTAR_CONSENSUS=0.")
    p.add_argument("--exclude-reference-blends", action="store_true",
                   help="drop the dense references the exposures resolve into "
                        "a binary or group from the reference tie (issue #957).")
    args = p.parse_args(argv)
    if not args.crossfilter:
        # these only reach run_crossfilter_checkpoint; elsewhere they would be
        # silently ignored and the run graded as if they had not been given
        for flag, given in (("--module", bool(args.module)),
                            ("--anchor-bright-c", args.anchor_bright_c is not None)):
            if given:
                p.error(f"{flag} only applies with --crossfilter")

    if args.seed and args.pool:
        # --pool exists because "module-family rows cannot express a
        # per-detector shift, and un-pooled corrections are SUMMED onto the
        # shared row".  `seed_offsets_table_from_consensus` takes no `pool`
        # argument, so --seed --pool would drop the pooling with no warning and
        # write per-detector corrections into rows keyed on
        # (Visit, Filter, Exposure, Module, Vgroup) -- several landing on one
        # row and summing, the exact failure --pool exists to prevent.  The
        # pair is incoherent whatever the run later discovers, so it is
        # rejected here rather than after a catalog load.
        p.error("--seed cannot be combined with --pool: the seeder writes rows "
                "at the granularity of the corrections it is handed, so there "
                "is nothing yet to pool onto.  Seed first, then re-run with "
                "--pool to correct the rows it created.")

    refcat = load_reference_catalog(args.refcat) if args.refcat else None

    if args.brightness:
        if refcat is None:
            p.error("--brightness needs --refcat")
        from astropy.coordinates import SkyCoord
        import numpy as np
        from jwst_gc_pipeline.photometry.astrometry_offsets import (
            measure_offset, residual_vs_magnitude)
        tbl = Table.read(args.brightness)
        colname = "skycoord" if "skycoord" in tbl.colnames else "skycoord_centroid"
        coords = SkyCoord(tbl[colname]).icrs
        fluxcol = next((c for c in ("flux", "flux_fit") if c in tbl.colnames), None)
        if fluxcol is None:
            p.error(f"no flux/flux_fit column in {args.brightness}")
        with np.errstate(divide="ignore", invalid="ignore"):
            mag = -2.5 * np.log10(np.where(
                np.asarray(tbl[fluxcol], float) > 0,
                np.asarray(tbl[fluxcol], float), np.nan))
        g = measure_offset(coords, refcat["all"], context="brightness/global")
        if g is None or not g.get("ok"):
            print(json.dumps(dict(passed=False,
                                  error="no verified global tie to the "
                                        "reference; fix the bulk registration "
                                        "first", global_tie=g)))
            return 1
        r = residual_vs_magnitude(coords, refcat["all"], mag, g,
                                  tol_mas=args.brightness_tol_mas,
                                  context="brightness")
        print(json.dumps(dict(
            passed=r["clean"], n_bins=r["n_bins"], n_flagged=r["n_flagged"],
            slope_dra_mas_per_mag=r["slope_dra_mas_per_mag"],
            slope_ddec_mas_per_mag=r["slope_ddec_mas_per_mag"],
            slope_significant=r["slope_significant"],
            worst_off_mas=r["worst_off_mas"],
            bins=[dict(mag=b["mag_mid"], n=b["n"], dra=round(b["dra_mas"], 2),
                       ddec=round(b["ddec_mas"], 2), off=round(b["off_mas"], 2),
                       flagged=b["flagged"]) for b in r["bins"]]), indent=2))
        return 0 if r["clean"] else 1

    if args.crossfilter:
        catalogs = {}
        for spec in args.catalog:
            filt, _, path = spec.partition("=")
            if not path:
                p.error(f"--catalog needs FILTER=path, got {spec!r}")
            catalogs[filt] = Table.read(path)
        record = run_crossfilter_checkpoint(
            catalogs, refcat=refcat, basepath=args.basepath,
            record_dir=args.record_dir, context="cli",
            obs_token=consensus_obs_token(args.proposal_id, args.obsid),
            module=args.module, anchor_bright_c=args.anchor_bright_c)
        print(json.dumps(dict(passed=record["passed"],
                              anchor=record.get("anchor_filter"),
                              failures=record.get("failures", [])), indent=2))
        return 0 if record["passed"] else 1

    paths = []
    for pat in args.catalog_glob:
        paths.extend(glob.glob(pat))
        # m3..m7 per-frame catalogs carry the merge-label token after
        # ``_daophot_<kind>`` (``..._daophot_basic_lblnrcb.fits``); a pattern
        # in the legacy shape also takes those, then ONE spelling per frame is
        # kept below (module-blind order, as the in-pipeline checkpoint).
        if re.search(r'_daophot_[a-z]+\.fits$', pat):
            paths.extend(
                fn for fn in glob.glob(pat[:-len('.fits')] + '_lbl*.fits')
                if is_perframe_catalog_name(fn))
    paths, _variants = choose_perframe_variants(
        sorted(set(paths)), MODULE_BLIND_LABEL_ORDER, other_labels=True)
    if _variants['labelled']:
        print(perframe_variant_summary(_variants, "run_astrometry_checkpoint",
                                       "module-blind"), flush=True)
    if not paths:
        p.error("no per-frame catalogs matched --catalog-glob")
    tables = [Table.read(fn) for fn in paths]
    print(f"loaded {len(tables)} per-frame catalogs", flush=True)
    satstars = None
    if not args.no_satstars:
        satstars = load_exposure_satstars(tables, args.stage)
        print(f"satstar catalogs for {len(satstars)} of {len(tables)} "
              f"exposure(s)", flush=True)

    obs_token = consensus_obs_token(args.proposal_id, args.obsid)
    # gc-treasury (10678) and any other field with
    # alignment_config.FieldAlignment.tie_through_reference_filter ties every
    # filter OTHER than its reference_filter to that filter's own JWST
    # consensus catalog instead of straight to VIRAC2 (see
    # cataloging._run_astrometry_stage_checkpoint, which is the OTHER
    # production caller of run_visit_checkpoint, and
    # astrometry_checkpoint.resolve_tie_reference).  This CLI is a second
    # production entry point into the same m2 tie measurement: run unrouted,
    # it would tie an opted-in field's non-reference filter straight to
    # VIRAC2 and, with --apply, write that bulk to the offsets table with no
    # error (PR #988 review).  Route it through the same resolver cataloging
    # uses, so the two call sites cannot disagree about which reference an
    # opted-in filter ties to.  Never falls back to `refcat` silently when
    # the field is opted in but its reference filter has not settled yet --
    # raises ReferenceFilterNotSettledError here too, uncaught, exactly as in
    # cataloging.py; this CLI run REFUSES rather than tying to VIRAC2
    # unannounced.
    tie_refcat = resolve_tie_reference(
        refcat, args.basepath, args.proposal_id,
        args.field if args.field is not None else args.obsid,
        args.filtername, obs_token=obs_token, record_dir=args.record_dir)
    # The same hand-recorded bulk prior cataloging attaches (issue #819), so a
    # filter that carries one is measured identically from either entry point.
    tie_refcat = attach_bulk_prior(
        tie_refcat, args.proposal_id,
        args.field if args.field is not None else args.obsid,
        args.filtername)

    record = run_visit_checkpoint(
        tables, args.stage, refcat=tie_refcat, filtername=args.filtername,
        basepath=args.basepath, record_dir=args.record_dir, context="cli",
        satstars_by_exposure=satstars,
        exclude_reference_blends=args.exclude_reference_blends,
        obs_token=obs_token)

    corrections = record["corrections"]
    print(json.dumps(dict(passed=record["passed"],
                          n_corrections=len(corrections),
                          failures=record.get("failures", [])), indent=2))
    if corrections and args.apply:
        # Apply the field's m2 correction FLOOR, exactly as the m12 path does.
        #
        # Without this the CLI wrote every measured residual, including the
        # field's own per-exposure scatter, while the m12 path wrote only what
        # cleared the floor -- so the same field got two different tables
        # depending on which entry point ran.  Measured on ngc6334 (2026-09-08):
        # filters seeded through m12 carried ZERO sub-floor rows (min 8.01 mas),
        # filters seeded through this CLI in the same campaign were 358 of 427
        # rows below the 8.0 mas floor (min 2.06).  Those rows are the scatter
        # the floor exists to keep out of the table, and they would have been
        # baked into the frames at the next regeneration.
        #
        # Those counts are HISTORICAL and no longer reproducible from the tree:
        # both tables were cleaned back to 69 and 46 rows (min 8.01 / 8.06, no
        # sub-floor rows left) right after the measurement, with the originals
        # kept beside them as `*.pre_floor_cleanup_*`.  69 and 46 are the
        # post-cleanup counts, not current ones: Brick7213 has since grown to
        # 75 rows (edited 2026-11-12), still none below the floor.  So the
        # regression this guards against is not visible on disk any more, and
        # the test
        # `test_checkpoint_cli_drops_subfloor_and_keeps_the_bulk_tie`
        # (tests/test_reduction_scripts.py) is the only thing holding the
        # guarantee.
        #
        # It matters most on THIS path: `--seed` is the documented way to
        # bootstrap a field's first table, so the floor was absent exactly where
        # a table is created from nothing.
        #
        # The whole-consensus reference tie stays exempt -- that is inside
        # `_floor_actionable_corrections`, and it is why the bulk terms survive
        # a floor larger than they are.
        _floor_mas, _floor_src = m2_correction_floor(
            _target_from_basepath(args.basepath))
        if _floor_mas > 0:
            _before = len(corrections)
            corrections = _floor_actionable_corrections(
                corrections, _floor_mas, f"cli {args.stage}/{args.filtername}")
            print(f"correction floor {_floor_mas} mas ({_floor_src}): "
                  f"{len(corrections)} of {_before} correction(s) actionable")
            if not corrections:
                print(f"nothing at or above the floor -- table unchanged "
                      f"({_before} sub-floor residual(s) recorded in the "
                      f"checkpoint record only)")
                return 0
        if args.stage not in CORRECTION_STAGES:
            print(f"REFUSING --apply at stage {args.stage}: corrections are only "
                  f"sanctioned at {CORRECTION_STAGES}", file=sys.stderr)
            return 1
        if not args.offsets_table:
            p.error("--apply needs --offsets-table")
        if args.seed:
            # UPSERT.  `update_offsets_table` can only EDIT existing rows, so a
            # field whose table has never carried this filter cannot be
            # bootstrapped with it -- the first iteration has nowhere to record
            # the fix and every correction hard-fails "matches NO row".  That
            # left the CLI unable to seed at all: the only seeding path was a
            # full cataloging m12 pass with ASTROM_CHECKPOINT_APPLY=1, which
            # seeds ONE filter and then raises to force regeneration, so a
            # 14-filter field needed 14 cataloging cycles (crowded_l3).
            if not (args.proposal_id and args.obsid):
                p.error("--seed needs --proposal-id and --obsid")
            if not args.basepath:
                p.error("--seed needs --basepath")
            out = seed_offsets_table_from_consensus(
                args.basepath, args.proposal_id, args.obsid, corrections,
                stage=args.stage, out_path=args.offsets_table)
            print(f"offsets table SEEDED (upsert): {out} "
                  f"({len(corrections)} corrections; backup kept)")
        else:
            update_offsets_table(args.offsets_table, corrections, args.stage,
                                 pool=args.pool)
            print(f"offsets table corrected: {args.offsets_table} "
                  f"({len(corrections)} corrections; backup kept)")
        if args.mark_stale and args.basepath and args.filtername:
            # --obsid scopes the stale-tag: one directory holds every
            # observation's mosaics, and unscoped this renames the other
            # observations' good ones too.  Without --obsid the lookup is
            # unscoped, as before.
            i2ds = find_i2d_for_filter(args.basepath, args.filtername,
                                       observation=args.obsid)
            renames = mark_i2d_stale(
                i2ds, reason=f"{args.stage} checkpoint corrected the offsets "
                             f"table; im0 mosaics are stale",
                record_dir=args.record_dir)
            for old, new in renames:
                print(f"stale-tagged: {old} -> {new}")
            print("REGENERATE the affected frames from _cal (destreak -> "
                  "fix_alignment with the corrected table -> Image3); never "
                  "re-apply on top of the stale shift.")
    elif corrections:
        print("corrections implied but NOT applied (pass --apply)")
    return 0 if record["passed"] or corrections else 1


if __name__ == "__main__":
    sys.exit(main())
