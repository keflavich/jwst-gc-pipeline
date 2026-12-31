#!/usr/bin/env python
"""BLOCKING gate: does each released product sit on the SKY, region by region?

Every other release gate compares a product with something derived from the
same reduction, so a mosaic whose pointing corrections were never applied
agrees with all of them.  cloudc v1.1 F182M shipped 4.0" and 7.9" off the sky
(two visits, 9 and 7 of 16 regions), m4 v1.1 o003 2.05" off, wd1 v1.0/v1.1
visit 003 (the eastern third of the mosaic) 2.9" off -- each with every gate
green.  This gate measures the PRODUCT'S OWN SKY POSITIONS against the field's
reference catalog (VIRAC2 + Gaia for the GC fields, the Gaia seed catalog
outside VIRAC2), per region, with the sanctioned offset-histogram estimator,
and (report only) against the catalog shipped beside the image.

Method, tolerance (100 mas), what counts as "not measured" and what is NOT
covered are documented in ``jwst_gc_pipeline/photometry/mosaic_sky_registration.py``.

Exit codes (as the other release gates):
    0  every checkable product PASSED
    1  a measured FAIL: some region is coherently tied more than the tolerance
       off the reference
    2  COULD NOT VERIFY: nothing measurable, too little of the product measured,
       no reference catalog, or an input that cannot be read as what it is
       claimed to be (``unreadable: <ExceptionType>: <message>``) -- refused,
       not passed
    Exit 1 means a MEASURED fail and nothing else.  A product that cannot be
    read is recorded UNVERIFIED and the run goes on to the next one; if the
    script itself dies (a bug) the traceback also exits 1, which is why
    ``--json-out`` is written on the way out with whatever completed
    (``summary.aborted`` names the error and the products not reached) and
    ``stage_release`` takes exit 1 as a FAIL only when that summary says FAIL.

Usage::

    # what stage_release would ship for the field (run ahead of staging, as a
    # SLURM job; stage_release reuses the stored records)
    python check_mosaic_sky_registration.py --field cloudc --scan
    # explicit products
    python check_mosaic_sky_registration.py --field cloudc \\
        --image /path/jw02221-o002_t001_nircam_clear-f182m-merged_i2d.fits \\
        --catalog /path/f182m_..._vetted.fits
    # a release that ships catalogs without images: regions from the catalog's
    # own sky footprint
    python check_mosaic_sky_registration.py --field gc-treasury --catalog a.fits --refcat r.fits

Alongside the sky check, every science mosaic gets a COVERAGE report: do the
input frames, as they are on disk now and through their own GWCS, fit inside
the mosaic's pixel grid?  A mosaic laid out from a stale S_REGION (#1512) is
missing an edge strip while its stars are all at the right positions, which the
sky check cannot see.  Report only unless a limit is set
(``--coverage-limit-px`` or ``MOSAIC_COVERAGE_LIMIT_PX``); see
``jwst_gc_pipeline/photometry/mosaic_coverage.py``.

A job is ~2-3 min per large mosaic on 4 CPUs, dominated by star detection.
"""
import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from jwst_gc_pipeline.photometry import mosaic_coverage as mc   # noqa: E402
from jwst_gc_pipeline.photometry import mosaic_sky_registration as msr   # noqa: E402

BASE = os.environ.get("JWST_BASE", "/orange/adamginsburg/jwst")

_FILTER_RE = re.compile(r"(?:^|[-_/])(f\d{3,4}[wmn])(?:[-_.]|$)", re.IGNORECASE)


def _instrument_of_path(path, filt=None):
    """``"miri"`` / ``"nircam"``, from the single source of truth for the band
    names (``photometry.naming.MIRI_FILTERS``)."""
    from jwst_gc_pipeline.photometry.naming import MIRI_FILTERS
    if not filt:
        m = _FILTER_RE.search(os.path.basename(str(path)))
        filt = m.group(1) if m else ""
    return "miri" if str(filt).lower() in MIRI_FILTERS else "nircam"


def _field_dir(field, explicit=None):
    if explicit:
        return explicit
    try:
        import stage_release
        cfg = stage_release.FIELDS.get(field)
    except ImportError:
        cfg = None
    if cfg and cfg.get("data_dir"):
        return str(cfg["data_dir"])
    return f"{BASE}/{field}"


def products_from_scan(field, images_only=False):
    """The products ``stage_release`` would ship for ``field`` right now:
    science / model / residual mosaics and the per-filter vetted catalogs, with
    each image paired to the catalog it must agree with (``same_run_pairs``).
    Built by the same function ``stage_release`` uses, so a pre-run and the
    staging gate look at the same products."""
    import stage_release
    if field not in stage_release.FIELDS:
        raise SystemExit(f"unknown field {field!r}")
    items = stage_release.build_manifest(field, "scan", images_only=images_only,
                                         exposures=False)
    return stage_release.sky_gate_products(items)


def frames_for_product(prod, field_dir):
    """``(frame paths, source description, problem)`` for one science mosaic.

    A release that ships exposures beside the mosaic passes them (``frames``);
    otherwise the frames are found the way the release finds them
    (``exposure_bundle.exposures_for_mosaic``: the mosaic's ``HDRTAB``, else its
    association).  Never guessed from a directory listing: another
    observation's frames share the directory."""
    if prod.get("frames"):
        return [str(f) for f in prod["frames"]], "release exposures", None
    import exposure_bundle
    frames, problem = exposure_bundle.exposures_for_mosaic(
        prod.get("asn_source") or prod["path"], search_root=field_dir)
    return [str(f) for f in frames], "HDRTAB/association (exposures_for_mosaic)", problem


def products_from_args(args):
    out = []
    for path in args.image or []:
        out.append(dict(path=path, kind="image", image_kind=msr.infer_image_kind(path),
                        filter=None, partner_catalog=None, observation=None))
    for path in args.catalog or []:
        out.append(dict(path=path, kind="catalog", image_kind=None, filter=None,
                        partner_catalog=None, observation=None))
    if args.partner_catalog:
        # pairs the (single) --image with a catalog shipped beside it
        images = [p for p in out if p["kind"] == "image" and p["image_kind"] == "science"]
        if len(images) != 1:
            raise SystemExit("--partner-catalog needs exactly one science --image")
        images[0]["partner_catalog"] = args.partner_catalog
    return out


#: What one product's processing may raise that is a fact about the INPUT (a
#: file that is not what it is claimed to be, an unreadable reference), as
#: opposed to a bug in this script.  Caught per product; the run goes on.
_CRASH_GUARD = (msr.SkyRegistrationError,) + msr.INPUT_ERRORS


def _check_one(prod, args, field_dir, record_dir, cov_limit, ref_cache, loaded):
    """The record for one product: reference, sky check, coverage.  Raises only
    what ``_CRASH_GUARD`` names (the caller records those as UNVERIFIED)."""
    path = prod["path"]
    kind = prod["kind"]
    name_for_obs = prod.get("name_hint") or path
    proposal, obs = msr.proposal_obs_from_name(name_for_obs)
    if obs is None and re.fullmatch(r"o\d{3}", str(prod.get("observation") or "")):
        obs = prod["observation"][1:]
    key = (proposal, obs)
    if key not in ref_cache:
        try:
            ref_cache[key] = msr.resolve_reference(field_dir, proposal, obs,
                                                   explicit=args.refcat)
        except _CRASH_GUARD as err:
            ref_cache[key] = dict(path=None, kind=None, reason=(
                "the reference catalog could not be resolved -- "
                + msr.describe_unreadable(err)))
    rinfo = ref_cache[key]
    reference = None
    if rinfo["path"]:
        if rinfo["path"] not in loaded:
            try:
                loaded[rinfo["path"]] = msr.load_reference(rinfo["path"])
            except _CRASH_GUARD as err:
                # `check_product` tries again for each product and records the
                # reason on each (UNVERIFIED), so a bad reference never ends the run
                loaded[rinfo["path"]] = None
                print(f"  reference {rinfo['path']} cannot be read: {err}", flush=True)
        reference = loaded[rinfo["path"]]
    print(f"- {os.path.basename(path)}  [{kind}"
          f"{'/' + prod['image_kind'] if prod.get('image_kind') else ''}]  "
          f"reference: {rinfo['path'] or 'NONE (' + str(rinfo['reason']) + ')'}",
          flush=True)
    rec = msr.check_product(
        path, kind, reference_info=rinfo, reference=reference,
        partner_path=prod.get("partner_catalog"), image_kind=prod.get("image_kind"),
        grid_n=args.grid, tol_mas=args.tol_mas, record_dir=record_dir,
        reuse=not args.no_reuse)
    rec["filter"] = prod.get("filter")
    if (not args.no_coverage and kind == "image"
            and rec["product"].get("image_kind") == "science"
            and rec["product"].get("sha256")):
        try:
            frames, source, problem = frames_for_product(prod, field_dir)
            rec["coverage"] = mc.coverage_record(
                path, frames, source, problem=problem,
                mosaic_sha=rec["product"]["sha256"], record_dir=record_dir,
                reuse=not args.no_reuse)
        except _CRASH_GUARD + (mc.GwcsReadError,) as err:
            # the coverage report could not be made: say so (no frames measured),
            # keep the sky verdict, and let the blocking limit, if set, refuse it
            rec["coverage"] = mc.coverage_record(
                path, [], "coverage not computed",
                problem=f"coverage could not be computed: {msr.describe_unreadable(err)}")
        mc.apply_coverage_gate(rec, cov_limit)
    return rec


def _build_summary(args, records, cov_limit, t0, aborted=None):
    """The aggregate record over ``records`` (see ``--json-out``).  ``aborted``
    (``dict(error, not_run)``) marks a run that ended early: the verdict is then
    FAIL if a product measured FAIL, otherwise UNVERIFIED -- a run that did not
    reach every product cannot pass."""
    verdict, rc = msr.aggregate_verdict(records)
    if aborted and verdict != msr.FAIL:
        verdict, rc = msr.UNVERIFIED, 2
    checked = [r for r in records if r["verdict"] != msr.NOT_CHECKABLE]
    not_checkable = [r["label"] for r in records if r["verdict"] == msr.NOT_CHECKABLE]
    covered = [r for r in records if r.get("coverage")]
    worst_cov = max((r["coverage"]["max_overhang_px"] for r in covered
                     if r["coverage"].get("max_overhang_px") is not None), default=None)
    coverage_summary = dict(
        limit_px=cov_limit, blocking=cov_limit is not None,
        tol_px=mc.OVERHANG_COUNT_TOL_PX, n_images=len(covered),
        n_images_with_overhang=sum(r["coverage"]["n_overhanging"] > 0 for r in covered),
        n_frames=sum(r["coverage"]["n_frames"] for r in covered),
        n_frames_overhanging=sum(r["coverage"]["n_overhanging"] for r in covered),
        n_images_without_frames=sum(r["coverage"]["n_measured"] == 0 for r in covered),
        max_overhang_px=worst_cov,
        max_overhang_arcsec=max((r["coverage"]["max_overhang_arcsec"] for r in covered
                                 if r["coverage"].get("max_overhang_arcsec") is not None),
                                default=None),
        per_image=[dict(image=r["label"], n_frames=r["coverage"]["n_frames"],
                        n_overhanging=r["coverage"]["n_overhanging"],
                        max_overhang_px=r["coverage"].get("max_overhang_px"),
                        max_overhang_arcsec=r["coverage"].get("max_overhang_arcsec"),
                        verdict=r["coverage"]["verdict"]) for r in covered])
    summary = dict(
        coverage=coverage_summary,
        field=args.field, verdict=verdict, exit_code=rc, tol_mas=args.tol_mas,
        grid_n=args.grid, method_version=msr.METHOD_VERSION,
        n_products=len(records), n_checked=len(checked),
        n_pass=sum(r["verdict"] == msr.PASS for r in records),
        n_fail=sum(r["verdict"] == msr.FAIL for r in records),
        n_unverified=sum(r["verdict"] == msr.UNVERIFIED for r in records),
        n_not_checkable=len(not_checkable),
        n_reused=sum(bool(r.get("reused")) for r in records),
        failed=[r["label"] for r in records if r["verdict"] == msr.FAIL],
        unverified=[r["label"] for r in records if r["verdict"] == msr.UNVERIFIED],
        # WHICH regions (with their reason) or what else made each product
        # UNVERIFIED, so a waiver is never set blind
        unverified_detail=[dict(label=r["label"], reasons=r.get("reasons", []),
                                unmeasured_regions=r.get("unmeasured_regions", []))
                           for r in records if r["verdict"] == msr.UNVERIFIED],
        unverified_text=msr.describe_unverified(records),
        # report-only arms (img_vs_cat, img_vs_gaia) that read FAIL: named, never gated
        report_only_fail=[dict(label=r["label"], arms=sorted(
            n for n, a in r.get("arms", {}).items()
            if not a["blocking"] and a["verdict"] == msr.FAIL))
            for r in records if any(not a["blocking"] and a["verdict"] == msr.FAIL
                                    for a in r.get("arms", {}).values())],
        elapsed_s=round(time.time() - t0, 1),
        generated=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
    if aborted:
        summary["aborted"] = aborted
        summary["unverified_text"] = (
            (summary["unverified_text"] + "\n" if summary["unverified_text"] else "")
            + f"run ended early ({aborted['error']}); not reached: "
            + (", ".join(os.path.basename(str(p)) for p in aborted["not_run"][:6])
               + (", ..." if len(aborted["not_run"]) > 6 else "")
               if aborted["not_run"] else "(none)"))
    return summary


def _early_summary(args, message):
    """The summary of a run that stopped before checking anything."""
    return dict(field=args.field, verdict=msr.UNVERIFIED, exit_code=2,
                tol_mas=args.tol_mas, grid_n=args.grid, method_version=msr.METHOD_VERSION,
                n_products=0, n_checked=0, n_pass=0, n_fail=0, n_unverified=0,
                n_not_checkable=0, n_reused=0, failed=[], unverified=[],
                unverified_detail=[], unverified_text=message, coverage=None,
                generated=time.strftime("%Y-%m-%dT%H:%M:%S%z"))


def _write_json_out(path, summary, records):
    """``--json-out``: ``{summary, products}``.  Written on EVERY exit path so
    ``stage_release`` can tell a measured result from a crashed run."""
    if not path:
        return
    with open(path, "w") as fh:
        json.dump(msr._jsonable(dict(summary=summary, products=records)), fh, indent=1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--field", required=True)
    ap.add_argument("--scan", action="store_true",
                    help="every product stage_release would ship for the field")
    ap.add_argument("--images-only", action="store_true",
                    help="with --scan: the images-only release (no catalogs)")
    ap.add_argument("--image", action="append", help="a mosaic to check (repeatable)")
    ap.add_argument("--catalog", action="append",
                    help="a shipped catalog to check against the reference (repeatable); "
                         "this is the whole check for a release that ships no images")
    ap.add_argument("--partner-catalog", default=None,
                    help="the catalog shipped beside the single science --image")
    ap.add_argument("--products-json", default=None,
                    help="JSON list of product dicts (what stage_release passes)")
    ap.add_argument("--instrument", choices=["nircam", "miri"], default=None,
                    help="restrict to one instrument's products")
    ap.add_argument("--refcat", default=None,
                    help="reference catalog; default: the field's own, resolved the way "
                         "the m2 astrometry checkpoint resolves it")
    ap.add_argument("--data-dir", default=None, help="the field's data directory")
    ap.add_argument("--record-dir", default=None,
                    help="where per-product records are stored and reused from "
                         "(default <data-dir>/mosaic_sky_records)")
    ap.add_argument("--no-reuse", action="store_true",
                    help="recompute even when a fresh record exists")
    ap.add_argument("--json-out", default=None, help="write the aggregate record here")
    ap.add_argument("--coverage-limit-px", type=float, default=None,
                    help="make the coverage check BLOCKING: a science mosaic whose input "
                         "frames stick out of its grid by more than this many mosaic "
                         "pixels FAILS, and one whose frames cannot be found or read is "
                         "UNVERIFIED.  Default: report only (env "
                         f"{mc.LIMIT_ENV}); whether to block by default is the "
                         "maintainer's decision")
    ap.add_argument("--no-coverage", action="store_true",
                    help="skip the coverage report (it reads every input frame's GWCS)")
    ap.add_argument("--tol-mas", type=float, default=msr.DEFAULT_TOL_MAS)
    ap.add_argument("--grid", type=int, default=msr.DEFAULT_GRID_N)
    args = ap.parse_args(argv)
    try:
        cov_limit = (args.coverage_limit_px if args.coverage_limit_px is not None
                     else mc.limit_from_env())
    except ValueError as err:
        msg = f"MOSAIC SKY GATE: COULD NOT VERIFY {args.field} -- {err}"
        print(msg, flush=True)
        _write_json_out(args.json_out, _early_summary(args, msg), [])
        return 2

    t0 = time.time()
    field_dir = _field_dir(args.field, args.data_dir)
    record_dir = args.record_dir or os.path.join(field_dir, "mosaic_sky_records")

    if args.products_json:
        with open(args.products_json) as fh:
            products = json.load(fh)
    elif args.scan:
        products = products_from_scan(args.field, images_only=args.images_only)
    else:
        products = products_from_args(args)
    if args.instrument:
        products = [p for p in products
                    if (p.get("instrument") or _instrument_of_path(
                        p["path"], p.get("filter"))) == args.instrument]
    if not products:
        msg = ("MOSAIC SKY GATE: COULD NOT VERIFY %s -- no products given or found "
               "(use --scan, --image, --catalog or --products-json). A gate that "
               "checks nothing is not a passing gate." % args.field)
        print(msg, flush=True)
        _write_json_out(args.json_out, _early_summary(args, msg), [])
        return 2

    print(f"MOSAIC SKY GATE: {args.field}: {len(products)} product(s), tolerance "
          f"{args.tol_mas:.0f} mas, {args.grid}x{args.grid} regions, records in "
          f"{record_dir}", flush=True)

    ref_cache = {}
    loaded = {}
    records = []
    # The JSON is written on the way out whatever happens below, so an error in
    # the LAST product cannot take the earlier products' results with it.
    done = False
    try:
        for prod in products:
            try:
                rec = _check_one(prod, args, field_dir, record_dir, cov_limit,
                                 ref_cache, loaded)
            except _CRASH_GUARD as err:
                # A product that cannot be processed at all (a malformed entry,
                # an unreadable reference, ...): UNVERIFIED with the exception
                # named, and the run goes on.  Never a traceback that exits 1.
                path = prod.get("path", "?") if isinstance(prod, dict) else "?"
                kind = prod.get("kind", "?") if isinstance(prod, dict) else "?"
                rec = msr.unverified_record(
                    path, kind, msr.describe_unreadable(err),
                    image_kind=prod.get("image_kind") if isinstance(prod, dict) else None,
                    grid_n=args.grid, tol_mas=args.tol_mas)
                rec["filter"] = prod.get("filter") if isinstance(prod, dict) else None
            records.append(rec)
            for line in msr.format_record(rec):
                print(line, flush=True)
            for line in mc.format_coverage(rec.get("coverage")):
                print(line, flush=True)
        done = True
    finally:
        if not done:
            # an unexpected error (a bug, not an input problem) is about to
            # propagate; keep what completed, and say what was not reached
            err = sys.exc_info()[1]
            _write_json_out(
                args.json_out,
                _build_summary(args, records, cov_limit, t0, aborted=dict(
                    error=f"{type(err).__name__}: {err}" if err else "unknown",
                    not_run=[p.get("path") if isinstance(p, dict) else str(p)
                             for p in products[len(records):]])),
                records)

    summary = _build_summary(args, records, cov_limit, t0)
    verdict, rc = summary["verdict"], summary["exit_code"]
    not_checkable = [r["label"] for r in records if r["verdict"] == msr.NOT_CHECKABLE]
    if not_checkable:
        print(f"\nNOT CHECKABLE ({len(not_checkable)}): residual images carry no stars; "
              f"they are neither passed nor failed here: " + ", ".join(not_checkable),
              flush=True)
    covered = [r for r in records if r.get("coverage")]
    coverage_summary = summary["coverage"]
    _write_json_out(args.json_out, summary, records)
    if covered:
        cs = coverage_summary
        print(f"\nMOSAIC COVERAGE ({'BLOCKING at %g px' % cov_limit if cs['blocking'] else 'report only'}): "
              f"{cs['n_frames_overhanging']} of {cs['n_frames']} input frame(s) in "
              f"{cs['n_images_with_overhang']} of {cs['n_images']} science mosaic(s) stick out by "
              f"more than {cs['tol_px']:g} px"
              + (f"; maximum overhang {cs['max_overhang_px']:.0f} px "
                 f"({cs['max_overhang_arcsec']:.2f} arcsec)" if cs["max_overhang_px"] is not None
                 else "")
              + (f"; {cs['n_images_without_frames']} mosaic(s) had no measurable frames"
                 if cs["n_images_without_frames"] else "") + ".", flush=True)
    if summary["report_only_fail"]:
        ro = summary["report_only_fail"]
        print(f"\nREPORT ONLY (not blocking): {len(ro)} product(s) read FAIL in a "
              f"report-only arm -- " + "; ".join(
                  f"{d['label']} ({', '.join(d['arms'])})" for d in ro[:6])
              + (f"; ... and {len(ro) - 6} more" if len(ro) > 6 else "")
              + ". `img_vs_cat` is the image against the catalog it ships with; it "
              "does not decide the verdict (see mosaic_sky_registration.REPORT_ONLY_ARMS).",
              flush=True)
    sky_failed = [r for r in records if r["verdict"] == msr.FAIL and any(
        a["blocking"] and a["verdict"] == msr.FAIL for a in r.get("arms", {}).values())]
    cov_failed = [r for r in records if r.get("coverage", {}).get("verdict") == mc.FAIL]
    if rc == 1:
        if sky_failed:
            print(f"\nMOSAIC SKY GATE: FAIL for {args.field} -- {len(sky_failed)} product(s) "
                  f"coherently tied more than {args.tol_mas:.0f} mas off the sky in at least "
                  f"one region (named above). Do NOT stage: the pointing corrections for "
                  f"those regions were probably never applied.", flush=True)
        if cov_failed:
            print(f"\nMOSAIC SKY GATE: FAIL for {args.field} -- {len(cov_failed)} mosaic(s) "
                  f"do not cover their input frames by the blocking limit of {cov_limit:g} px "
                  f"(named above). Do NOT stage: the grid was laid out from a stale S_REGION "
                  f"(#1512) or before the frames were corrected, so an edge strip is missing.",
                  flush=True)
    elif rc == 2:
        # name WHAT could not be verified: the regions (with their reason) or the
        # product-level cause, so a waiver is never set without seeing them
        named = summary["unverified_text"]
        print(f"\nMOSAIC SKY GATE: COULD NOT VERIFY {args.field} -- "
              f"{summary['n_unverified']} product(s) could not be tied to the sky "
              f"(nothing measurable, too little of the product measured, or no "
              f"reference catalog; see above), and {summary['n_pass']} passed. A gate "
              f"that measured nothing is not a passing gate."
              + (("\n  Not verified -- product, then its unmeasured regions [reason]:\n"
                  + "\n".join(f"    {line}" for line in named.splitlines()))
                 if named else ""), flush=True)
    else:
        print(f"\nMOSAIC SKY GATE: PASS for {args.field} -- {summary['n_pass']} "
              f"product(s) within {args.tol_mas:.0f} mas of the reference in every "
              f"measured region ({summary['n_not_checkable']} not checkable).", flush=True)
    return rc


if __name__ == "__main__":
    sys.exit(main())
