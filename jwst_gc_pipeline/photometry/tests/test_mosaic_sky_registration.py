"""Synthetic tests for the per-region mosaic sky-registration gate.

No /orange paths: a fake sky (stars with known RA/Dec), a reference catalog
made from it, and images rendered on a TAN WCS.  The images are 1600 px at
0.1"/px (160" across), so each of the 4x4 regions is 40" with ~100 stars.

What each test pins is a release failure the gate exists for:

* correct WCS -> PASS;
* a whole-image WCS error of 2" -> FAIL in every region (the m4 o003 case);
* an error confined to one block of regions (two visits, one uncorrected) ->
  FAIL, naming exactly those regions (cloudc v1.1, wd1 visit 003);
* image vs shipped catalog is its own arm and blocks without a reference;
* a catalog-only product passes and fails correctly;
* nothing measurable, or too little measured, is UNVERIFIED -- never a PASS.
"""
import importlib.util
import json
import re
from pathlib import Path

import numpy as np
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from jwst_gc_pipeline.photometry import mosaic_sky_registration as msr

REPO_ROOT = Path(__file__).resolve().parents[3]

NPIX = 1600
PIXSCALE = 0.1                       # arcsec / pixel
CRVAL = (266.50, -28.90)
N_STARS = 1600                       # ~100 per 40" region
REF_NOISE_MAS = 20.0                 # reference per-star scatter (VIRAC2 is ~40)


def _wcs(crval=CRVAL):
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = list(crval)
    w.wcs.crpix = [NPIX / 2 + 0.5, NPIX / 2 + 0.5]
    w.wcs.cdelt = [-PIXSCALE / 3600.0, PIXSCALE / 3600.0]
    return w


@pytest.fixture(scope="module")
def sky():
    """True star pixel positions + fluxes, and the true sky they sit at."""
    rng = np.random.default_rng(12345)
    # keep stars off the edges and apart (peaks need an empty 9x9 box)
    xs, ys = [], []
    while len(xs) < N_STARS:
        x, y = rng.uniform(20, NPIX - 20, 2)
        if all((x - a) ** 2 + (y - b) ** 2 > 100 for a, b in zip(xs[-400:], ys[-400:])):
            xs.append(x)
            ys.append(y)
    x, y = np.array(xs), np.array(ys)
    flux = rng.uniform(300.0, 3000.0, N_STARS)
    ra, dec = _wcs().pixel_to_world_values(x, y)
    return dict(x=x, y=y, flux=flux, ra=ra, dec=dec)


def _render(x, y, flux, seed=0):
    img = np.random.default_rng(seed).normal(0.0, 1.0, (NPIX, NPIX)).astype(np.float32)
    yy, xx = np.mgrid[-8:9, -8:9]
    for xc, yc, f in zip(x, y, flux):
        ix, iy = int(round(xc)), int(round(yc))
        if ix < 9 or iy < 9 or ix >= NPIX - 9 or iy >= NPIX - 9:
            continue
        stamp = f / 20.0 * np.exp(-(((xx - (xc - ix)) ** 2 + (yy - (yc - iy)) ** 2)
                                    / (2 * 1.5 ** 2)))
        img[iy - 8:iy + 9, ix - 8:ix + 9] += stamp.astype(np.float32)
    return img


def _write_image(path, img, crval=CRVAL):
    hdr = _wcs(crval).to_header()
    fits.PrimaryHDU(img, header=hdr).writeto(path, overwrite=True)
    return str(path)


def _write_reference(path, sky, shift_ra_arcsec=0.0, seed=1):
    """Reference = the true stars (+noise) plus faint extras; ~10% Gaia rows."""
    rng = np.random.default_rng(seed)
    n = len(sky["ra"])
    noise = REF_NOISE_MAS / 1000.0 / 3600.0
    ra = sky["ra"] + rng.normal(0, noise, n) / np.cos(np.radians(CRVAL[1]))
    dec = sky["dec"] + rng.normal(0, noise, n)
    # faint reference stars that no image detects: pure background pairs
    extra_x = rng.uniform(0, NPIX, 800)
    extra_y = rng.uniform(0, NPIX, 800)
    era, edec = _wcs().pixel_to_world_values(extra_x, extra_y)
    ra = np.concatenate([ra, era]) + shift_ra_arcsec / 3600.0 / np.cos(np.radians(CRVAL[1]))
    dec = np.concatenate([dec, edec])
    mag = np.concatenate([16.0 - 2.5 * np.log10(sky["flux"] / 300.0),
                          rng.uniform(19.0, 21.0, 800)])
    source = np.array(["GaiaDR3" if i % 10 == 0 else "VIRAC2" for i in range(len(ra))])
    Table(dict(RA=ra, DEC=dec, refmag=mag, source=source)).write(path, overwrite=True)
    return str(path)


def _write_catalog(path, sky, shift_arcsec=0.0, drop_columns=False, seed=2):
    rng = np.random.default_rng(seed)
    n = len(sky["ra"])
    noise = 10.0 / 1000.0 / 3600.0
    ra = sky["ra"] + rng.normal(0, noise, n) / np.cos(np.radians(CRVAL[1]))
    dec = sky["dec"] + rng.normal(0, noise, n)
    ra = ra + shift_arcsec / 3600.0 / np.cos(np.radians(CRVAL[1]))
    cols = {"skycoord.ra": ra, "skycoord.dec": dec, "flux": sky["flux"],
            "is_saturated": np.zeros(n, bool), "replaced_saturated": np.zeros(n, bool)}
    Table(cols).write(path, overwrite=True)
    return str(path)


def _info(path):
    return dict(path=path, kind="virac2+gaia", reason=None)


NO_REF = dict(path=None, kind=None, reason="no reference catalog in this test")


def _check(tmp_path, img_path, ref_path=None, partner=None, kind="image", **kw):
    info = _info(ref_path) if ref_path else NO_REF
    return msr.check_product(img_path, kind, reference_info=info,
                             partner_path=partner, record_dir=tmp_path / "rec",
                             verbose=False, **kw)


# --- the image arms -------------------------------------------------------------
def test_correct_image_passes(tmp_path, sky):
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref)
    arm = rec["arms"]["img_vs_ref"]
    assert rec["verdict"] == msr.PASS, rec["reasons"]
    assert arm["n_measured"] == 16 and arm["n_fail"] == 0
    assert arm["worst_off_mas"] < 50.0
    assert arm["measured_area_fraction"] == 1.0
    # the Gaia-only subset is a diagnostic arm: present, never blocking
    assert rec["arms"]["img_vs_gaia"]["blocking"] is False


def test_global_two_arcsec_wcs_shift_blocks(tmp_path, sky):
    shifted = (CRVAL[0] + 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), CRVAL[1])
    img = _write_image(tmp_path / "shift_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]), crval=shifted)
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref)
    arm = rec["arms"]["img_vs_ref"]
    assert rec["verdict"] == msr.FAIL
    assert arm["n_fail"] == 16
    assert 1900.0 < arm["median_off_mas"] < 2100.0


def test_error_confined_to_a_block_of_regions_blocks_and_names_them(tmp_path, sky):
    """Two visits, one of them never corrected: every star in the left half is
    drawn 2" (20 px) from where the WCS says it is."""
    x = np.where(sky["x"] < NPIX / 2, sky["x"] + 20.0, sky["x"])
    img = _write_image(tmp_path / "twovisit_i2d.fits", _render(x, sky["y"], sky["flux"]))
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref)
    arm = rec["arms"]["img_vs_ref"]
    assert rec["verdict"] == msr.FAIL
    failed = set(arm["failed_regions"])
    left = {f"r{i}-{j}" for i in (0, 1) for j in range(4)}
    right = {f"r{i}-{j}" for i in (2, 3) for j in range(4)}
    assert left <= failed
    assert not (failed & right)
    # the failure is what the reader is told, by name
    assert any("r0-0" in r for r in rec["reasons"])


def test_image_vs_catalog_mismatch_blocks_with_a_correct_catalog(tmp_path, sky):
    """The catalog is right (it is the reference stars); the image is not."""
    shifted = (CRVAL[0] + 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), CRVAL[1])
    img = _write_image(tmp_path / "shift_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]), crval=shifted)
    cat = _write_catalog(tmp_path / "cat.fits", sky)
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref, partner=cat)
    assert rec["arms"]["img_vs_cat"]["verdict"] == msr.FAIL
    assert rec["arms"]["img_vs_ref"]["verdict"] == msr.FAIL
    assert rec["verdict"] == msr.FAIL
    # and with NO reference at all the catalog arm still blocks by itself
    rec2 = _check(tmp_path, img, None, partner=cat)
    assert "img_vs_ref" not in rec2["arms"]
    assert rec2["verdict"] == msr.FAIL
    assert any("img_vs_cat" in r for r in rec2["reasons"])


def test_image_agreeing_with_its_catalog_cannot_pass_without_a_reference(tmp_path, sky):
    """Image and catalog come from the same frames, so agreeing proves nothing
    about the sky: with no reference the product is UNVERIFIED, not PASS."""
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    cat = _write_catalog(tmp_path / "cat.fits", sky)
    rec = _check(tmp_path, img, None, partner=cat)
    assert rec["arms"]["img_vs_cat"]["verdict"] == msr.PASS
    assert rec["verdict"] == msr.UNVERIFIED


def test_correct_image_with_a_shifted_catalog_blocks(tmp_path, sky):
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    cat = _write_catalog(tmp_path / "cat.fits", sky, shift_arcsec=2.0)
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref, partner=cat)
    assert rec["arms"]["img_vs_ref"]["verdict"] == msr.PASS
    assert rec["arms"]["img_vs_cat"]["verdict"] == msr.FAIL
    assert rec["verdict"] == msr.FAIL


def test_model_image_is_checked_and_residual_is_not(tmp_path, sky):
    shifted = (CRVAL[0] + 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), CRVAL[1])
    ref = _write_reference(tmp_path / "ref.fits", sky)
    model = _write_image(tmp_path / "x-f182m-merged_m7_daophot_basic_mergedcat_model_i2d.fits",
                         _render(sky["x"], sky["y"], sky["flux"]), crval=shifted)
    resid = _write_image(tmp_path / "x-f182m-merged_m7_daophot_basic_mergedcat_residual_i2d.fits",
                         _render(sky["x"], sky["y"], sky["flux"]), crval=shifted)
    assert msr.infer_image_kind(model) == "model"
    assert msr.infer_image_kind(resid) == "residual"
    assert _check(tmp_path, model, ref)["verdict"] == msr.FAIL
    rrec = _check(tmp_path, resid, ref)
    assert rrec["verdict"] == msr.NOT_CHECKABLE
    assert rrec["arms"] == {}


def test_residual_alone_is_not_a_pass(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    resid = _write_image(tmp_path / "y_residual_i2d.fits",
                         _render(sky["x"], sky["y"], sky["flux"]))
    only_resid = [_check(tmp_path, resid, ref)]
    assert msr.aggregate_verdict(only_resid) == (msr.UNVERIFIED, 2)
    both = only_resid + [_check(tmp_path, img, ref)]
    assert msr.aggregate_verdict(both) == (msr.PASS, 0)
    assert msr.aggregate_verdict([]) == (msr.UNVERIFIED, 2)


# --- catalog-only -------------------------------------------------------------------
def test_catalog_only_product_passes_and_fails(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    good = _write_catalog(tmp_path / "good.fits", sky)
    bad = _write_catalog(tmp_path / "bad.fits", sky, shift_arcsec=2.0)
    rg = _check(tmp_path, good, ref, kind="catalog")
    rb = _check(tmp_path, bad, ref, kind="catalog")
    assert rg["verdict"] == msr.PASS, rg["reasons"]
    assert rg["arms"]["cat_vs_ref"]["n_measured"] == 16
    assert rb["verdict"] == msr.FAIL
    assert rb["arms"]["cat_vs_ref"]["n_fail"] == 16
    assert 1900.0 < rb["arms"]["cat_vs_ref"]["median_off_mas"] < 2100.0


def test_catalog_only_block_shift_names_the_cells(tmp_path, sky):
    n = len(sky["ra"])
    left = sky["x"] < NPIX / 2
    shifted = dict(sky)
    shifted["ra"] = sky["ra"] + np.where(left, 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), 0.0)
    cat = _write_catalog(tmp_path / "half.fits", shifted)
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, cat, ref, kind="catalog")
    arm = rec["arms"]["cat_vs_ref"]
    assert rec["verdict"] == msr.FAIL
    assert 4 <= arm["n_fail"] <= 12
    assert 0 < arm["n_measured"] <= 16
    assert n == len(sky["x"])


def test_catalog_without_positions_is_unverified_not_pass(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    Table(dict(a=np.arange(10.0))).write(tmp_path / "junk.fits", overwrite=True)
    rec = _check(tmp_path, str(tmp_path / "junk.fits"), ref, kind="catalog")
    assert rec["verdict"] == msr.UNVERIFIED
    assert "RA/Dec" in rec["reasons"][0]


# --- nothing measured / too little measured ---------------------------------------------
def test_image_with_no_stars_is_unverified(tmp_path, sky):
    blank = np.random.default_rng(3).normal(0, 1, (NPIX, NPIX)).astype(np.float32)
    img = _write_image(tmp_path / "blank_i2d.fits", blank)
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref)
    arm = rec["arms"]["img_vs_ref"]
    assert rec["verdict"] == msr.UNVERIFIED
    assert arm["n_measured"] == 0
    assert len(arm["unmeasured"]) == 16          # every region is NAMED
    assert "nothing was checked" in " ".join(rec["reasons"])


def test_all_nan_image_is_unverified(tmp_path, sky):
    img = _write_image(tmp_path / "nan_i2d.fits", np.full((NPIX, NPIX), np.nan, np.float32))
    ref = _write_reference(tmp_path / "ref.fits", sky)
    assert _check(tmp_path, img, ref)["verdict"] == msr.UNVERIFIED


def test_mostly_unmeasured_image_is_unverified_and_names_regions(tmp_path, sky):
    """Stars only in the left half: the right half cannot be measured and is
    half the valid area -- under the 75% floor, so a clean left half is not
    a pass for the product."""
    keep = sky["x"] < NPIX / 2
    img = _write_image(tmp_path / "half_i2d.fits",
                       _render(sky["x"][keep], sky["y"][keep], sky["flux"][keep]))
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref)
    arm = rec["arms"]["img_vs_ref"]
    assert arm["n_fail"] == 0
    assert 0.4 < arm["measured_area_fraction"] < 0.6
    assert rec["verdict"] == msr.UNVERIFIED
    named = {r["name"] for r in arm["unmeasured"]}
    assert {f"r{i}-{j}" for i in (2, 3) for j in range(4)} <= named


def test_no_reference_is_unverified(tmp_path, sky):
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    rec = _check(tmp_path, img, None)
    assert rec["verdict"] == msr.UNVERIFIED
    assert "no reference catalog" in " ".join(rec["reasons"])


def test_unreadable_product_is_unverified(tmp_path, sky):
    bad = tmp_path / "bad_i2d.fits"
    bad.write_bytes(b"not a fits file")
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, str(bad), ref)
    assert rec["verdict"] == msr.UNVERIFIED
    assert "cannot open" in rec["reasons"][0]
    # and the failure to read is not stored for reuse: it may be transient
    assert not list((tmp_path / "rec").glob("*.json"))


# --- verdict rules (no images) ----------------------------------------------------------
def _reg(name, status, off=None, weight=1.0):
    tie = None if off is None else dict(dra=off, ddec=0.0, off=off, contrast=20.0,
                                        npairs=100, window_arcsec=3.0, ok=True, swept=False)
    return dict(name=name, ix=0, iy=0, ra=None, dec=None, weight=weight, status=status,
                n_product=100, n_reference=400, tie=tie, note=None)


def test_one_failing_region_among_clean_ones_blocks():
    regs = [_reg(f"r{i}", msr.OK, 15.0) for i in range(15)] + [_reg("r15", msr.BAD, 4000.0)]
    arm = msr.summarize_arm(regs, tol_mas=100.0)
    assert arm["verdict"] == msr.FAIL
    assert arm["failed_regions"] == ["r15"]


def test_tolerance_is_applied_to_magnitude():
    assert msr.classify_region(100, 400, dict(ok=True, off=99.0), 100.0) == msr.OK
    assert msr.classify_region(100, 400, dict(ok=True, off=101.0), 100.0) == msr.BAD
    # no coherent tie is not a failure and not a pass
    assert msr.classify_region(100, 400, dict(ok=False, off=5000.0), 100.0) == msr.NO_TIE
    assert msr.classify_region(10, 400, dict(ok=True, off=5.0), 100.0) == msr.THIN


def test_default_tolerance_is_fixed_and_documented():
    assert msr.DEFAULT_TOL_MAS == 100.0
    assert "100 mas" in msr.__doc__
    assert msr.MIN_MEASURED_AREA_FRACTION == 0.75


def test_unmeasured_area_rule_is_weighted_by_valid_area():
    regs = ([_reg(f"r{i}", msr.OK, 15.0) for i in range(12)]
            + [_reg(f"u{i}", msr.NO_TIE) for i in range(4)])
    assert msr.summarize_arm(regs)["verdict"] == msr.PASS            # 75% measured
    regs2 = ([_reg(f"r{i}", msr.OK, 15.0) for i in range(11)]
             + [_reg(f"u{i}", msr.THIN) for i in range(5)])
    arm2 = msr.summarize_arm(regs2)
    assert arm2["verdict"] == msr.UNVERIFIED                          # 69% measured
    assert {r["name"] for r in arm2["unmeasured"]} == {f"u{i}" for i in range(5)}
    # a sliver region (10% valid area) going unmeasured does not refuse a mosaic
    regs3 = [_reg(f"r{i}", msr.OK, 15.0) for i in range(8)] + [
        _reg("sliver", msr.EMPTY, weight=0.1)]
    assert msr.summarize_arm(regs3)["verdict"] == msr.PASS


def test_diagnostic_arm_never_blocks():
    bad = msr.summarize_arm([_reg("g", msr.BAD, 9000.0)], blocking=False)
    good = msr.summarize_arm([_reg(f"r{i}", msr.OK, 10.0) for i in range(16)])
    verdict, reasons = msr.product_verdict(dict(img_vs_ref=good, img_vs_gaia=bad), "image",
                                           "science")
    assert (verdict, reasons) == (msr.PASS, [])


# --- stored records are keyed on content ---------------------------------------------
def test_fresh_record_is_reused_and_a_changed_image_is_not(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    first = _check(tmp_path, img, ref)
    again = _check(tmp_path, img, ref)
    assert not first["reused"] and again["reused"]
    assert again["verdict"] == first["verdict"] == msr.PASS
    # same path, different bytes (a regenerated mosaic): recomputed, not reused
    shifted = (CRVAL[0] + 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), CRVAL[1])
    _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]),
                 crval=shifted)
    third = _check(tmp_path, img, ref)
    assert not third["reused"] and third["verdict"] == msr.FAIL
    # a different reference is a different key as well
    ref2 = _write_reference(tmp_path / "ref2.fits", sky, shift_ra_arcsec=2.0, seed=9)
    assert not _check(tmp_path, img, ref2)["reused"]
    # and so is a different tolerance
    assert not _check(tmp_path, img, ref2, tol_mas=50.0)["reused"]


# --- reference-catalog resolution -------------------------------------------------------
def _touch_refcat(path):
    Table(dict(RA=[1.0], DEC=[1.0], source=["GaiaDR3"])).write(path, overwrite=True)


def test_resolver_picks_virac2_for_a_virac2_framed_observation(tmp_path):
    cat = tmp_path / "catalogs"
    cat.mkdir()
    _touch_refcat(cat / "gaia_virac2_refcat_epoch2023.30.fits")
    _touch_refcat(cat / "gaia_refcat.fits")
    got = msr.resolve_reference(tmp_path, "2221", "002")
    assert got["kind"] == "virac2+gaia"
    assert got["path"].endswith("gaia_virac2_refcat_epoch2023.30.fits")


def test_resolver_refuses_the_gaia_catalog_for_a_virac2_framed_observation(tmp_path):
    cat = tmp_path / "catalogs"
    cat.mkdir()
    _touch_refcat(cat / "gaia_refcat.fits")
    got = msr.resolve_reference(tmp_path, "2221", "002")
    assert got["path"] is None
    assert "VIRAC2" in got["reason"]


def test_resolver_uses_the_gaia_catalog_outside_virac2(tmp_path):
    cat = tmp_path / "catalogs"
    cat.mkdir()
    _touch_refcat(cat / "gaia_refcat.fits")
    got = msr.resolve_reference(tmp_path, "1979", "003")          # m4: not VIRAC2-framed
    assert got["kind"] == "gaia" and got["path"].endswith("gaia_refcat.fits")
    assert msr.resolve_reference(tmp_path / "empty", "1979", "003")["path"] is None


def test_resolver_honours_an_explicit_refcat_and_reports_a_missing_one(tmp_path):
    p = tmp_path / "mine.fits"
    _touch_refcat(p)
    assert msr.resolve_reference(tmp_path, "2221", "002", explicit=str(p))["path"] == str(p)
    assert msr.resolve_reference(tmp_path, "2221", "002",
                                 explicit=str(tmp_path / "nope.fits"))["path"] is None


def test_gaia_refcat_pattern_matches_the_checkpoints():
    """The Gaia-only name rule is the m2 checkpoint's, so the two cannot drift."""
    src = (REPO_ROOT / "jwst_gc_pipeline" / "photometry" / "cataloging.py").read_text()
    m = re.search(r"^_GAIA_REFCAT_RE = re\.compile\((r'[^']+')\)", src, re.M)
    assert m is not None, "cataloging._GAIA_REFCAT_RE moved; update the gate's copy"
    assert eval(m.group(1)) == msr._GAIA_REFCAT_RE.pattern


def test_observation_from_a_product_name():
    f = msr.proposal_obs_from_name
    assert f("jw02221-o002_t001_nircam_clear-f182m-merged_i2d.fits") == ("2221", "002")
    assert f("/x/jw01182-o004-005_t001_nircam.fits") == ("1182", "004")
    assert f("f182m_merged_vetted.fits") == (None, None)


# --- the CLI ----------------------------------------------------------------------------
def _cli():
    path = REPO_ROOT / "scripts" / "release" / "check_mosaic_sky_registration.py"
    spec = importlib.util.spec_from_file_location("check_mosaic_sky_registration", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_cli_exit_codes_and_aggregate_record(tmp_path, sky, capsys):
    cli = _cli()
    ref = _write_reference(tmp_path / "ref.fits", sky)
    good = _write_image(tmp_path / "jw02221-o002_ok_i2d.fits",
                        _render(sky["x"], sky["y"], sky["flux"]))
    shifted = (CRVAL[0] + 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), CRVAL[1])
    bad = _write_image(tmp_path / "jw02221-o002_bad_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]), crval=shifted)
    common = ["--field", "synthetic", "--refcat", ref, "--data-dir", str(tmp_path),
              "--record-dir", str(tmp_path / "rec")]
    out = tmp_path / "agg.json"
    assert cli.main(common + ["--image", good, "--json-out", str(out)]) == 0
    assert json.loads(out.read_text())["summary"]["verdict"] == "PASS"
    assert cli.main(common + ["--image", good, "--image", bad, "--json-out", str(out)]) == 1
    agg = json.loads(out.read_text())
    assert agg["summary"]["failed"] == ["jw02221-o002_bad_i2d.fits"]
    assert agg["summary"]["n_reused"] == 1            # the good one, from the first run
    text = capsys.readouterr().out
    assert "FAIL r0-0" in text and "MOSAIC SKY GATE: FAIL" in text
    # nothing to check is refused, not passed
    assert cli.main(["--field", "synthetic", "--data-dir", str(tmp_path)]) == 2
    assert "COULD NOT VERIFY" in capsys.readouterr().out


# --- UNVERIFIED names the regions it did not look at, with the reason ----------------------
def test_unverified_arm_message_names_every_unmeasured_region_with_its_reason():
    regs = ([_reg(f"r{i}", msr.OK, 15.0) for i in range(10)]
            + [_reg("r_a", msr.NO_TIE), _reg("r_b", msr.THIN), _reg("r_c", msr.THIN),
               _reg("r_d", msr.EMPTY), _reg("r_e", msr.NO_TIE), _reg("r_f", msr.EMPTY)])
    arm = msr.summarize_arm(regs)
    assert arm["verdict"] == msr.UNVERIFIED
    text = " ".join(arm["reasons"])
    for name, reason in [("r_a", "no_tie"), ("r_b", "thin"), ("r_c", "thin"),
                         ("r_d", "empty"), ("r_e", "no_tie"), ("r_f", "empty")]:
        assert f"{name} [{reason}]" in text
    # and the JSON carries the same, one entry per region, each with its reason
    assert {(u["name"], u["reason"]) for u in arm["unmeasured"]} == {
        ("r_a", "no_tie"), ("r_b", "thin"), ("r_c", "thin"), ("r_d", "empty"),
        ("r_e", "no_tie"), ("r_f", "empty")}
    # the legend says what each reason means
    assert "no_tie = " in text and "thin = " in text and "empty = " in text


def test_nothing_measured_names_the_regions_too_including_ones_with_no_data():
    regs = [_reg(f"r{i}", msr.NO_TIE) for i in range(3)] + [
        _reg("r_nodata", msr.EMPTY, weight=0.0)]
    arm = msr.summarize_arm(regs)
    assert arm["verdict"] == msr.UNVERIFIED and arm["n_measured"] == 0
    text = " ".join(arm["reasons"])
    assert "nothing was checked" in text
    for name in ("r0 [no_tie]", "r1 [no_tie]", "r2 [no_tie]", "r_nodata [empty]"):
        assert name in text
    assert {u["name"] for u in arm["unmeasured"]} == {"r0", "r1", "r2", "r_nodata"}


def test_mostly_unmeasured_image_message_and_record_name_the_regions(tmp_path, sky):
    """Stars only in the left half: the product's own UNVERIFIED reasons, its
    flat ``unmeasured_regions`` and the printed lines all name the empty half."""
    keep = sky["x"] < NPIX / 2
    img = _write_image(tmp_path / "half_i2d.fits",
                       _render(sky["x"][keep], sky["y"][keep], sky["flux"][keep]))
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref)
    assert rec["verdict"] == msr.UNVERIFIED
    reason_text = " ".join(rec["reasons"])
    flat = rec["unmeasured_regions"]
    assert flat and all(u["arm"] == "img_vs_ref" and u["reason"] in
                        ("no_tie", "thin", "empty") for u in flat)
    for u in flat:
        assert f"{u['name']} [{u['reason']}]" in reason_text
    assert {u["name"] for u in flat} >= {f"r{i}-{j}" for i in (2, 3) for j in range(4)}
    printed = "\n".join(msr.format_record(rec))
    for u in flat:
        assert f"not measured {u['name']} [{u['reason']}]" in printed


def test_describe_unverified_names_products_and_regions_and_caps_the_list():
    recs = []
    for k in range(8):
        recs.append(dict(label=f"p{k}_i2d.fits", verdict=msr.UNVERIFIED,
                         reasons=["img_vs_ref: ..."],
                         unmeasured_regions=[dict(arm="img_vs_ref", name="r1-2",
                                                  reason="no_tie", note=None),
                                             dict(arm="img_vs_ref", name="r3-3",
                                                  reason="thin", note=None)]))
    recs.append(dict(label="noref.fits", verdict=msr.UNVERIFIED,
                     reasons=["no reference catalog: nothing ties this product to the sky"],
                     unmeasured_regions=[]))
    recs.append(dict(label="fine.fits", verdict=msr.PASS, reasons=[], unmeasured_regions=[]))
    text = msr.describe_unverified(recs, max_products=6)
    assert "p0_i2d.fits -- img_vs_ref: r1-2 [no_tie], r3-3 [thin]" in text
    assert "p5_i2d.fits" in text and "p6_i2d.fits" not in text
    assert "and 3 more UNVERIFIED product(s)" in text      # 8 + noref = 9, 6 shown
    assert "fine.fits" not in text
    only_noref = msr.describe_unverified([recs[-2]])
    assert "no reference catalog" in only_noref


def test_cli_could_not_verify_line_and_json_name_the_unmeasured_regions(tmp_path, sky, capsys):
    cli = _cli()
    keep = sky["x"] < NPIX / 2
    half = _write_image(tmp_path / "jw02221-o002_half_i2d.fits",
                        _render(sky["x"][keep], sky["y"][keep], sky["flux"][keep]))
    ref = _write_reference(tmp_path / "ref.fits", sky)
    out = tmp_path / "agg.json"
    rc = cli.main(["--field", "synthetic", "--refcat", ref, "--data-dir", str(tmp_path),
                   "--record-dir", str(tmp_path / "rec"), "--image", half,
                   "--json-out", str(out), "--no-coverage"])
    text = capsys.readouterr().out
    assert rc == 2
    verdict_block = text[text.index("MOSAIC SKY GATE: COULD NOT VERIFY"):]
    agg = json.loads(out.read_text())
    flat = agg["products"][0]["unmeasured_regions"]
    assert len(flat) >= 8
    for u in flat:
        # in the printed verdict block ...
        assert f"{u['name']} [{u['reason']}]" in verdict_block
    assert "jw02221-o002_half_i2d.fits" in verdict_block
    # ... and in the JSON summary, per product and as text
    detail = agg["summary"]["unverified_detail"]
    assert detail[0]["label"] == "jw02221-o002_half_i2d.fits"
    assert {(u["name"], u["reason"]) for u in detail[0]["unmeasured_regions"]} == {
        (u["name"], u["reason"]) for u in flat}
    assert all(f"{u['name']} [{u['reason']}]" in agg["summary"]["unverified_text"]
               for u in flat)
