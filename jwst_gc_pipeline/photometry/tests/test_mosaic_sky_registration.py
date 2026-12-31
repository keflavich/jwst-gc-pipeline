"""Synthetic tests for the per-region mosaic sky-registration gate.

No /orange paths: a fake sky (stars with known RA/Dec), a reference catalog
made from it, and images rendered on a TAN WCS.  The images are 1600 px at
0.1"/px (160" across), so each of the 4x4 regions is 40" with ~100 stars.

What each test pins is a release failure the gate exists for:

* correct WCS -> PASS;
* a whole-image WCS error of 2" -> FAIL in every region (the m4 o003 case);
* an error confined to one block of regions (two visits, one uncorrected) ->
  FAIL, naming exactly those regions (cloudc v1.1, wd1 visit 003);
* image vs shipped catalog is its own arm and is REPORT ONLY (the reference arm
  and the catalog's own check decide); an input that cannot be read is
  UNVERIFIED with the exception named and never ends a run;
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
from astropy.coordinates import SkyCoord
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


def test_image_vs_catalog_mismatch_is_recorded_and_the_reference_arm_blocks(tmp_path, sky):
    """The catalog is right (it is the reference stars); the image is not.  The
    image fails on `img_vs_ref`; `img_vs_cat` agrees and is report-only."""
    shifted = (CRVAL[0] + 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), CRVAL[1])
    img = _write_image(tmp_path / "shift_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]), crval=shifted)
    cat = _write_catalog(tmp_path / "cat.fits", sky)
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref, partner=cat)
    assert rec["arms"]["img_vs_cat"]["verdict"] == msr.FAIL
    assert rec["arms"]["img_vs_cat"]["blocking"] is False
    assert rec["arms"]["img_vs_ref"]["verdict"] == msr.FAIL
    assert rec["verdict"] == msr.FAIL
    assert not any(r.startswith("img_vs_cat") for r in rec["reasons"])
    # with NO reference the report-only catalog arm cannot decide anything: the
    # image is UNVERIFIED (nothing ties it to the sky), the arm is still recorded
    rec2 = _check(tmp_path, img, None, partner=cat)
    assert "img_vs_ref" not in rec2["arms"]
    assert rec2["arms"]["img_vs_cat"]["verdict"] == msr.FAIL
    assert rec2["verdict"] == msr.UNVERIFIED


def test_image_agreeing_with_its_catalog_cannot_pass_without_a_reference(tmp_path, sky):
    """Image and catalog come from the same frames, so agreeing proves nothing
    about the sky: with no reference the product is UNVERIFIED, not PASS."""
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    cat = _write_catalog(tmp_path / "cat.fits", sky)
    rec = _check(tmp_path, img, None, partner=cat)
    assert rec["arms"]["img_vs_cat"]["verdict"] == msr.PASS
    assert rec["verdict"] == msr.UNVERIFIED


def test_correct_image_with_a_shifted_catalog_is_report_only_for_the_image(tmp_path, sky):
    """`img_vs_cat` does not refuse the image (maintainer-reversible: remove it
    from `REPORT_ONLY_ARMS`); the shifted catalog is refused as its own product."""
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    cat = _write_catalog(tmp_path / "cat.fits", sky, shift_arcsec=2.0)
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, img, ref, partner=cat)
    assert rec["arms"]["img_vs_ref"]["verdict"] == msr.PASS
    assert rec["arms"]["img_vs_cat"]["verdict"] == msr.FAIL
    assert rec["arms"]["img_vs_cat"]["blocking"] is False
    assert rec["verdict"] == msr.PASS and rec["reasons"] == []
    # the same catalog, checked as the product it is, blocks
    assert _check(tmp_path, cat, ref, kind="catalog")["verdict"] == msr.FAIL
    # and the report-only arm is printed as such
    assert any("img_vs_cat (report only, not blocking): FAIL" in line
               for line in msr.format_record(rec))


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


# --- an input that is not what it claims to be: UNVERIFIED, named, never a crash ----------
def _no_celestial_wcs_image(path):
    fits.PrimaryHDU(np.random.default_rng(0).normal(size=(200, 200)).astype("f4")
                    ).writeto(path, overwrite=True)
    return str(path)


def _image_extension_as_catalog(path):
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.zeros((50, 50), "f4"), name="SCI")]
                 ).writeto(path, overwrite=True)
    return str(path)


def _string_radec_catalog(path):
    Table(dict(RA=np.array(["17h45m12s"] * 40), DEC=np.array(["-28d56m10s"] * 40),
               flux=np.ones(40))).write(path, overwrite=True)
    return str(path)


def _assert_unreadable(rec, exc_type, tmp_path):
    assert rec["verdict"] == msr.UNVERIFIED
    assert rec["arms"] == {}
    assert len(rec["reasons"]) == 1
    assert rec["reasons"][0].startswith(f"unreadable: {exc_type}: "), rec["reasons"]
    assert rec["unmeasured_regions"] == []
    # the cause may be transient: an unreadable product is not stored for reuse
    assert not list((tmp_path / "rec").glob("*.json"))


def test_image_with_no_celestial_wcs_is_unverified_not_a_crash(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, _no_celestial_wcs_image(tmp_path / "nowcs_i2d.fits"), ref)
    _assert_unreadable(rec, "ValueError", tmp_path)
    assert "no celestial WCS" in rec["reasons"][0]


def test_image_extension_passed_as_a_catalog_is_unverified_not_a_crash(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    cat = _image_extension_as_catalog(tmp_path / "notacat.fits")
    # as the product of kind "catalog" ...
    rec = _check(tmp_path, cat, ref, kind="catalog")
    _assert_unreadable(rec, "TypeError", tmp_path)
    assert "not a table" in rec["reasons"][0]
    # ... and as the partner catalog of an image
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    rec2 = _check(tmp_path, img, ref, partner=cat)
    _assert_unreadable(rec2, "TypeError", tmp_path)


def test_catalog_with_string_ra_dec_is_unverified_not_a_crash(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    rec = _check(tmp_path, _string_radec_catalog(tmp_path / "strcat.fits"), ref,
                 kind="catalog")
    _assert_unreadable(rec, "ValueError", tmp_path)


def test_unreadable_reference_is_unverified_for_the_product_not_a_crash(tmp_path, sky):
    bad_ref = tmp_path / "ref.fits"
    bad_ref.write_bytes(b"not a fits file")
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    rec = _check(tmp_path, img, str(bad_ref))
    assert rec["verdict"] == msr.UNVERIFIED
    assert "cannot read reference catalog" in rec["reasons"][0]


def test_describe_unreadable_is_one_bounded_line():
    text = msr.describe_unreadable(ValueError("a\nb " + "x" * 1000))
    assert text.startswith("unreadable: ValueError: a b x") and "\n" not in text
    assert len(text) < 360


def test_record_key_depends_on_every_threshold_that_decides_a_verdict(monkeypatch):
    args = ("a" * 64, "b" * 64, None, 4, 100.0, msr.SWEEP_WINDOWS_ARCSEC)
    base = msr.record_key(*args)
    assert msr.record_key(*args) == base
    for name, value in (("MIN_STARS", msr.MIN_STARS + 1),
                        ("MAX_STARS", msr.MAX_STARS + 1),
                        ("MIN_VALID_FRACTION", msr.MIN_VALID_FRACTION + 0.05),
                        ("MIN_MEASURED_AREA_FRACTION", msr.MIN_MEASURED_AREA_FRACTION - 0.05)):
        with monkeypatch.context() as mp:
            mp.setattr(msr, name, value)
            assert msr.record_key(*args) != base, name


def test_a_changed_threshold_is_not_answered_with_a_stored_verdict(tmp_path, sky, monkeypatch):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    assert not _check(tmp_path, img, ref)["reused"]
    assert _check(tmp_path, img, ref)["reused"]
    monkeypatch.setattr(msr, "MIN_MEASURED_AREA_FRACTION", 0.5)
    assert not _check(tmp_path, img, ref)["reused"]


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


def _confirmed(off, **kw):
    """A tie above the tolerance with every piece of evidence a FAIL needs."""
    tie = dict(ok=True, off=off, contrast=40.0, window_arcsec=10.0,
               window_edge_fraction=0.05, swept=False, alias_rejected=False,
               reproduced=True, probes=[dict(window_arcsec=12.5, off=off, agrees=True)])
    tie.update(kw)
    return tie


def test_tolerance_is_applied_to_magnitude():
    assert msr.classify_region(100, 400, dict(ok=True, off=99.0), 100.0) == msr.OK
    assert msr.classify_region(100, 400, _confirmed(101.0), 100.0) == msr.BAD
    # no coherent tie is not a failure and not a pass
    assert msr.classify_region(100, 400, dict(ok=False, off=5000.0), 100.0) == msr.NO_TIE
    assert msr.classify_region(10, 400, dict(ok=True, off=5.0), 100.0) == msr.THIN


def test_a_fail_needs_a_peak_that_reproduces_at_every_independent_window():
    tol = 100.0
    assert msr.classify_region(100, 400, _confirmed(2000.0), tol) == msr.BAD
    for why, tie in (
            ("not reproduced at an independent window", _confirmed(2000.0, reproduced=False)),
            ("no probe could run", _confirmed(2000.0, reproduced=None)),
            ("estimator rejected it as a window-edge alias",
             _confirmed(2000.0, ok=False, alias_rejected=True)),
            ("no confirmation fields at all", dict(ok=True, off=2000.0, contrast=40.0))):
        assert msr.classify_region(100, 400, tie, tol) == msr.UNCONFIRMED, why
    # a small offset needs none of that: it is not a failure to begin with
    assert msr.classify_region(100, 400, dict(ok=True, off=15.0, contrast=5.0), tol) == msr.OK


def test_the_reason_an_unconfirmed_peak_was_not_trusted_is_named_in_the_region():
    probes = [dict(window_arcsec=12.5, off=5911.6, contrast=4.0, agrees=True),
              dict(window_arcsec=20.0, off=6262.8, contrast=4.2, agrees=False)]
    region = msr._classified_region(0, 1, 266.5, -28.9, 1.0, 100, 400,
                                    _confirmed(9800.0, window_edge_fraction=0.98,
                                               contrast=12.0, reproduced=False,
                                               probes=probes), 100.0)
    assert region["status"] == msr.UNCONFIRMED
    assert "did not reproduce at every independent window" in region["note"]
    assert "rides the window edge" in region["note"]
    assert "20.0\": 6263 mas, contrast 4.2, disagrees" in region["note"]
    assert msr.UNMEASURED_MEANING[msr.UNCONFIRMED]
    # it is named like any other unmeasured region
    arm = msr.summarize_arm([region] + [_reg(f"r{i}", msr.OK, 15.0) for i in range(15)])
    assert arm["unmeasured"][0]["reason"] == "unconfirmed"
    assert arm["verdict"] == msr.PASS and arm["n_fail"] == 0


def _probe(window, off, agrees, contrast=30.0):
    return dict(dra=off, ddec=0.0, off=off, contrast=contrast, window_arcsec=window,
                agrees=agrees)


def test_a_reproduction_must_hold_at_every_probe_and_above_the_tolerance():
    """The probes' agreement tolerance is hundreds of mas, so a 110 mas noise
    peak is 'agreed with' by a probe that reads the real 10 mas tie.  And the
    estimator's own guard accepts ONE agreeing probe; measured on noise peaks of
    contrast 5-6.5, the agreeing probe read contrast 3.5-4.7 while the other
    probe read something else.  A FAIL needs every probe to read the peak, above
    the gate tolerance, as a coherent tie."""
    rep = lambda probes: msr._reproduction(  # noqa: E731
        dict(consistent=any(p["agrees"] for p in probes), probes=probes), 100.0)
    # the peak reproduces everywhere it was looked for
    assert rep([_probe(12.5, 2000.0, True), _probe(20.0, 2003.0, True)])["reproduced"] is True
    # one probe agrees, the other reads something else
    assert rep([_probe(12.5, 5900.0, True), _probe(20.0, 6200.0, False)])["reproduced"] is False
    # the probe reads the real 10 mas tie: 'agrees' within its tolerance, but not above 100 mas
    assert rep([_probe(20.0, 10.0, True)])["reproduced"] is False
    # an agreeing probe that is not itself a coherent tie
    assert rep([_probe(12.5, 5900.0, True, contrast=4.0),
                _probe(20.0, 5910.0, True, contrast=4.2)])["reproduced"] is False
    # a probe that could not be measured is not a disagreement; none measured is undetermined
    unmeasured = dict(window_arcsec=20.0, dra=None, ddec=None)
    assert rep([_probe(12.5, 2000.0, True), unmeasured])["reproduced"] is True
    assert msr._reproduction(dict(consistent=None, probes=[unmeasured]), 100.0
                             )["reproduced"] is None
    assert msr._reproduction(dict(consistent=None, probes=[]), 100.0)["reproduced"] is None


def _edge_peak(**kw):
    """What ``measure_offset`` returns for a peak riding its window's edge."""
    r = dict(dra=9800.0, ddec=100.0, off=9800.5, contrast=12.0, npairs=5000, ok=True,
             window_arcsec=10.0, swept=True, window_edge_fraction=0.98, alias_rejected=False,
             window_consistent=None, peak_margin=1.0, bin_arcsec=0.07)
    r.update(kw)
    return r


def _two_lists():
    """Two position lists (``measure_offset`` is stubbed in the tests that use it)."""
    ra = 266.5 + np.linspace(0, 0.01, 60)
    coords = SkyCoord(ra * u.deg, np.full(60, -28.9) * u.deg)
    return coords, coords


def test_an_edge_riding_peak_that_does_not_reproduce_is_not_a_fail(monkeypatch):
    """The 67 peppar-bands 'failures': a weak peak at 111-9845 mas, mostly at the
    10 arcsec window, that moves when the window does (issue #158)."""
    a, b = _two_lists()
    monkeypatch.setattr(msr, "measure_offset", lambda *args, **kw: _edge_peak())
    monkeypatch.setattr(msr, "confirm_peak_windows", lambda *args, **kw: dict(
        consistent=False, n_probes=2, probes=[
            dict(window_arcsec=13.7, dra=-3000.0, ddec=50.0, off=3000.0, contrast=4.0,
                 agrees=False),
            dict(window_arcsec=21.6, dra=7.0, ddec=1.0, off=7.0, contrast=6.0, agrees=False)]))
    tie = msr.region_tie(a, b, tol_mas=100.0)
    assert tie["reproduced"] is False and tie["window_edge_fraction"] == 0.98
    assert msr.classify_region(100, 400, tie, 100.0) == msr.UNCONFIRMED


def test_a_peak_that_reproduces_at_every_window_is_a_fail(monkeypatch):
    a, b = _two_lists()
    monkeypatch.setattr(msr, "measure_offset",
                        lambda *args, **kw: _edge_peak(off=4000.0, dra=4000.0, ddec=0.0,
                                                       window_edge_fraction=0.4))
    monkeypatch.setattr(msr, "confirm_peak_windows", lambda *args, **kw: dict(
        consistent=True, n_probes=2, probes=[
            dict(window_arcsec=5.6, dra=4003.0, ddec=1.0, off=4003.0, contrast=20.0,
                 agrees=True),
            dict(window_arcsec=8.8, dra=3998.0, ddec=-2.0, off=3998.0, contrast=19.0,
                 agrees=True)]))
    tie = msr.region_tie(a, b, tol_mas=100.0)
    assert tie["reproduced"] is True
    assert msr.classify_region(100, 400, tie, 100.0) == msr.BAD


def test_the_estimators_own_confirmation_is_reused_not_repeated(monkeypatch):
    """A swept or edge-riding peak was already re-measured inside
    ``measure_offset``; its probes are read, not measured again."""
    a, b = _two_lists()
    conf = dict(consistent=True, n_probes=1, probes=[
        dict(window_arcsec=14.0, dra=9801.0, ddec=100.0, off=9801.0, contrast=14.0,
             agrees=True)])
    monkeypatch.setattr(msr, "measure_offset",
                        lambda *args, **kw: _edge_peak(window_confirmation=conf,
                                                       window_consistent=True))

    def never(*args, **kw):
        raise AssertionError("the confirmation was measured a second time")
    monkeypatch.setattr(msr, "confirm_peak_windows", never)
    assert msr.region_tie(a, b, tol_mas=100.0)["reproduced"] is True


def test_a_small_peak_is_not_remeasured(monkeypatch):
    """Only a peak above the tolerance can fail a region, so only it costs the
    extra measurements."""
    a, b = _two_lists()
    monkeypatch.setattr(msr, "measure_offset", lambda *args, **kw: _edge_peak(
        off=12.0, dra=12.0, ddec=0.0, window_edge_fraction=0.004, swept=False))

    def never(*args, **kw):
        raise AssertionError("a small tie was re-measured")
    monkeypatch.setattr(msr, "confirm_peak_windows", never)
    tie = msr.region_tie(a, b, tol_mas=100.0)
    assert "reproduced" not in tie
    assert msr.classify_region(100, 400, tie, 100.0) == msr.OK


def test_pure_noise_against_a_dense_reference_never_fails(tmp_path, sky, monkeypatch):
    """A catalog of random positions has no tie to the reference.  Whatever the
    histogram's noise maxima say, no region may FAIL."""
    monkeypatch.setattr(msr, "MAX_STARS", 80)
    ref = msr.load_reference(_write_reference(tmp_path / "ref.fits", sky))
    cols = _bands_table(sky, decoys=True)
    n_dec = N_DECOYS_PER_CELL * 16
    noise = {k: v[:n_dec] for k, v in cols.items()}
    cat = msr.load_catalog(_write_bands(tmp_path / "noise.fits", noise))
    arm = msr.measure_catalog(cat, ref)["cat_vs_ref"]
    assert arm["n_fail"] == 0 and arm["verdict"] != msr.FAIL, arm["reasons"]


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


def test_img_vs_cat_and_img_vs_gaia_are_the_report_only_arms():
    assert set(msr.REPORT_ONLY_ARMS) == {"img_vs_cat", "img_vs_gaia"}
    assert "img_vs_ref" not in msr.REPORT_ONLY_ARMS
    assert "cat_vs_ref" not in msr.REPORT_ONLY_ARMS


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
    # 5-digit and short proposals: the same strings the zero-stripping regex gave
    assert f("jw10678-o040_t001_nircam_clear-f212n-merged_i2d.fits") == ("10678", "040")
    assert f("jw00618-o001_t001_nircam_clear-f187n-merged_i2d.fits") == ("618", "001")
    assert f("jw0221-o002_x.fits") == (None, None)
    assert f("jw02221_o002_x.fits") == (None, None)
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


# --- a bad product never ends the run, and the JSON is always written --------------------
def _cli_args(tmp_path, ref, products, out, *extra):
    pj = tmp_path / "products.json"
    pj.write_text(json.dumps(products))
    return ["--field", "synthetic", "--refcat", ref, "--data-dir", str(tmp_path),
            "--record-dir", str(tmp_path / "rec"), "--products-json", str(pj),
            "--json-out", str(out), "--no-coverage", *extra]


def _prod(path, kind="image", image_kind="science"):
    return dict(path=path, kind=kind, image_kind=image_kind, filter="F182M",
                partner_catalog=None, observation=None)


def test_cli_products_json_continues_after_unreadable_products_and_keeps_every_record(
        tmp_path, sky, capsys):
    """One unreadable product (no celestial WCS, an image where a catalog
    belongs, string RA/Dec, a malformed entry) is UNVERIFIED with the exception
    named; the products before AND after it are measured and in the JSON; the
    exit code is 2 (could not verify), never 1 (a measured fail)."""
    cli = _cli()
    ref = _write_reference(tmp_path / "ref.fits", sky)
    good1 = _write_image(tmp_path / "jw02221-o002_a_i2d.fits",
                         _render(sky["x"], sky["y"], sky["flux"]))
    good2 = _write_image(tmp_path / "jw02221-o002_z_i2d.fits",
                         _render(sky["x"], sky["y"], sky["flux"], seed=3))
    products = [
        _prod(good1),
        _prod(_no_celestial_wcs_image(tmp_path / "jw02221-o002_nowcs_i2d.fits")),
        _prod(_image_extension_as_catalog(tmp_path / "notacat.fits"), "catalog", None),
        _prod(_string_radec_catalog(tmp_path / "strcat.fits"), "catalog", None),
        {"path": str(tmp_path / "malformed_i2d.fits")},      # no "kind"
        _prod(good2),
    ]
    out = tmp_path / "agg.json"
    rc = cli.main(_cli_args(tmp_path, ref, products, out))
    assert rc == 2
    agg = json.loads(out.read_text())
    by_label = {r["label"]: r for r in agg["products"]}
    assert len(agg["products"]) == 6
    assert by_label["jw02221-o002_a_i2d.fits"]["verdict"] == "PASS"
    assert by_label["jw02221-o002_z_i2d.fits"]["verdict"] == "PASS"
    for label, exc in (("jw02221-o002_nowcs_i2d.fits", "ValueError"),
                       ("notacat.fits", "TypeError"), ("strcat.fits", "ValueError")):
        rec = by_label[label]
        assert rec["verdict"] == "UNVERIFIED"
        assert rec["reasons"][0].startswith(f"unreadable: {exc}: "), rec["reasons"]
    malformed = by_label["malformed_i2d.fits"]
    assert malformed["verdict"] == "UNVERIFIED"
    assert malformed["reasons"][0].startswith("unreadable: KeyError: ")
    s = agg["summary"]
    assert (s["verdict"], s["exit_code"], s["n_pass"], s["n_fail"], s["n_unverified"]) == (
        "UNVERIFIED", 2, 2, 0, 4)
    assert s["failed"] == [] and "aborted" not in s
    for label in ("jw02221-o002_nowcs_i2d.fits", "notacat.fits", "strcat.fits"):
        assert f"{label} -- unreadable:" in s["unverified_text"]
    text = capsys.readouterr().out
    assert "MOSAIC SKY GATE: COULD NOT VERIFY" in text and "MOSAIC SKY GATE: FAIL" not in text


def test_cli_a_measured_fail_still_exits_1_beside_an_unreadable_product(tmp_path, sky):
    cli = _cli()
    ref = _write_reference(tmp_path / "ref.fits", sky)
    shifted = (CRVAL[0] + 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), CRVAL[1])
    bad = _write_image(tmp_path / "jw02221-o002_bad_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]), crval=shifted)
    products = [_prod(_no_celestial_wcs_image(tmp_path / "jw02221-o002_nowcs_i2d.fits")),
                _prod(bad)]
    out = tmp_path / "agg.json"
    assert cli.main(_cli_args(tmp_path, ref, products, out)) == 1
    s = json.loads(out.read_text())["summary"]
    assert s["verdict"] == "FAIL" and s["failed"] == ["jw02221-o002_bad_i2d.fits"]
    assert s["unverified"] == ["jw02221-o002_nowcs_i2d.fits"]


def test_cli_an_unreadable_reference_makes_each_product_unverified_not_a_crash(
        tmp_path, sky):
    cli = _cli()
    ref = tmp_path / "ref.fits"
    ref.write_bytes(b"not a fits file")
    img = _write_image(tmp_path / "jw02221-o002_a_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]))
    out = tmp_path / "agg.json"
    assert cli.main(_cli_args(tmp_path, str(ref), [_prod(img)], out)) == 2
    rec = json.loads(out.read_text())["products"][0]
    assert rec["verdict"] == "UNVERIFIED"
    assert "cannot read reference catalog" in rec["reasons"][0]


def test_cli_a_coverage_that_cannot_be_computed_does_not_end_the_run(
        tmp_path, sky, monkeypatch):
    cli = _cli()
    ref = _write_reference(tmp_path / "ref.fits", sky)
    img = _write_image(tmp_path / "jw02221-o002_a_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]))

    def boom(prod, field_dir):
        raise ValueError("HDRTAB is not a table")
    monkeypatch.setattr(cli, "frames_for_product", boom)
    out = tmp_path / "agg.json"
    argv = _cli_args(tmp_path, ref, [_prod(img)], out)
    argv.remove("--no-coverage")
    assert cli.main(argv) == 0                      # coverage is report-only by default
    rec = json.loads(out.read_text())["products"][0]
    assert rec["verdict"] == "PASS"
    assert "coverage could not be computed: unreadable: ValueError" in rec["coverage"]["problem"]
    assert rec["coverage"]["n_frames"] == 0


def test_cli_writes_the_json_of_what_completed_when_the_script_itself_dies(
        tmp_path, sky, monkeypatch):
    """A bug (not an input problem) still propagates -- but `--json-out` has the
    products that finished, a summary that says the run was aborted and what it
    did not reach, and a verdict that is not PASS."""
    cli = _cli()
    ref = _write_reference(tmp_path / "ref.fits", sky)
    names = ["a", "b", "c"]
    paths = [_write_image(tmp_path / f"jw02221-o002_{n}_i2d.fits",
                          _render(sky["x"], sky["y"], sky["flux"])) for n in names]
    real = cli._check_one
    calls = []

    def dies_on_the_second(prod, *a, **kw):
        calls.append(prod["path"])
        if len(calls) == 2:
            raise RuntimeError("a bug in this script")
        return real(prod, *a, **kw)
    monkeypatch.setattr(cli, "_check_one", dies_on_the_second)
    out = tmp_path / "agg.json"
    with pytest.raises(RuntimeError, match="a bug in this script"):
        cli.main(_cli_args(tmp_path, ref, [_prod(p) for p in paths], out))
    agg = json.loads(out.read_text())
    assert [r["label"] for r in agg["products"]] == ["jw02221-o002_a_i2d.fits"]
    s = agg["summary"]
    assert s["verdict"] == "UNVERIFIED" and s["exit_code"] == 2
    assert s["aborted"]["error"] == "RuntimeError: a bug in this script"
    assert s["aborted"]["not_run"] == paths[1:]
    assert "run ended early" in s["unverified_text"]


def test_cli_an_aborted_run_with_a_measured_fail_keeps_the_fail(tmp_path, sky, monkeypatch):
    cli = _cli()
    ref = _write_reference(tmp_path / "ref.fits", sky)
    shifted = (CRVAL[0] + 2.0 / 3600.0 / np.cos(np.radians(CRVAL[1])), CRVAL[1])
    bad = _write_image(tmp_path / "jw02221-o002_bad_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]), crval=shifted)
    other = _write_image(tmp_path / "jw02221-o002_o_i2d.fits",
                         _render(sky["x"], sky["y"], sky["flux"]))
    real = cli._check_one
    calls = []

    def dies_on_the_second(prod, *a, **kw):
        calls.append(1)
        if len(calls) == 2:
            raise RuntimeError("boom")
        return real(prod, *a, **kw)
    monkeypatch.setattr(cli, "_check_one", dies_on_the_second)
    out = tmp_path / "agg.json"
    with pytest.raises(RuntimeError):
        cli.main(_cli_args(tmp_path, ref, [_prod(bad), _prod(other)], out))
    s = json.loads(out.read_text())["summary"]
    assert s["verdict"] == "FAIL" and s["exit_code"] == 1 and "aborted" in s


def test_cli_stopping_before_any_product_still_writes_the_json(tmp_path):
    cli = _cli()
    out = tmp_path / "agg.json"
    assert cli.main(["--field", "synthetic", "--data-dir", str(tmp_path),
                     "--json-out", str(out)]) == 2
    agg = json.loads(out.read_text())
    assert agg["summary"]["verdict"] == "UNVERIFIED" and agg["summary"]["exit_code"] == 2
    assert "no products given or found" in agg["summary"]["unverified_text"]
    assert agg["products"] == []


def test_cli_names_a_report_only_disagreement_without_failing_the_product(
        tmp_path, sky, capsys):
    cli = _cli()
    ref = _write_reference(tmp_path / "ref.fits", sky)
    img = _write_image(tmp_path / "jw02221-o002_ok_i2d.fits",
                       _render(sky["x"], sky["y"], sky["flux"]))
    cat = _write_catalog(tmp_path / "cat.fits", sky, shift_arcsec=2.0)
    prod = _prod(img)
    prod["partner_catalog"] = cat
    out = tmp_path / "agg.json"
    assert cli.main(_cli_args(tmp_path, ref, [prod], out)) == 0
    s = json.loads(out.read_text())["summary"]
    assert s["verdict"] == "PASS"
    assert s["report_only_fail"] == [dict(label="jw02221-o002_ok_i2d.fits",
                                          arms=["img_vs_cat"])]
    text = capsys.readouterr().out
    assert "REPORT ONLY (not blocking): 1 product(s)" in text
    assert "MOSAIC SKY GATE: PASS" in text


# --- which stars a catalog is measured on: an explicit brightness column, never row order ---
N_DECOYS_PER_CELL = 400


def _bands_table(sky, *, decoys=True, columns=("flux_jy_f212n", "mag_f212n"),
                 pos_band="F212N", extra_aux=True, seed=5):
    """A multi-band ("bands") table like the peppar_v3 ones: only
    ``<kind>_<band>`` brightness columns, rows NOT sorted by brightness.

    The real stars tie to the reference.  The decoys are faint rows at random
    sky positions that the reference does not have (the faint tail of a deep
    table), and they come FIRST in row order, so a gate that keeps "the first
    MAX_STARS rows" measures noise and one that keeps the brightest measures
    the sky.  Returns the columns as a dict."""
    rng = np.random.default_rng(seed)
    n = len(sky["ra"])
    noise = 10.0 / 1000.0 / 3600.0
    ra = sky["ra"] + rng.normal(0, noise, n) / np.cos(np.radians(CRVAL[1]))
    dec = sky["dec"] + rng.normal(0, noise, n)
    flux_jy = sky["flux"] * 1e-6                         # 3e-4 .. 3e-3 Jy
    n_dec = N_DECOYS_PER_CELL * 16 if decoys else 0
    dx, dy = rng.uniform(0, NPIX, n_dec), rng.uniform(0, NPIX, n_dec)
    dra, ddec = _wcs().pixel_to_world_values(dx, dy)
    dflux_jy = rng.uniform(1e-8, 1e-6, n_dec)            # far fainter than any real star
    ra_all = np.concatenate([dra, ra])
    dec_all = np.concatenate([ddec, dec])
    fj = np.concatenate([dflux_jy, flux_jy])
    perm = np.concatenate([np.arange(n_dec), n_dec + rng.permutation(n)])   # decoys first
    cols = {"ra": ra_all[perm], "dec": dec_all[perm]}
    band_flux = {"f212n": fj[perm], "f480m": fj[perm] * 2.0}
    for name in columns:
        kind, _, band = name.rpartition("_")
        values = band_flux[band]
        cols[name] = values if kind.startswith("flux") else -2.5 * np.log10(values / 3631.0)
    n_rows = len(cols["ra"])
    if pos_band is not None:
        cols["pos_band"] = np.array([pos_band] * n_rows)
    if extra_aux:
        # a band-suffixed column that is not a brightness, and error columns
        cols["flux_chi2_f212n"] = rng.uniform(0.5, 2.0, n_rows)
        cols["eflux_jy_f212n"] = rng.uniform(1e-9, 1e-8, n_rows)
        cols["emag_f212n"] = rng.uniform(0.01, 0.2, n_rows)
    return cols


def _write_bands(path, cols):
    Table(cols).write(path, overwrite=True)
    return str(path)


def _top_are_real_stars(catalog, n_real):
    """The ``n_real`` brightest rows of a loaded catalog are the real stars
    (the decoys all rank below them)."""
    order = np.argsort(-catalog["rank"])[:n_real]
    return bool(np.all(order >= len(catalog["rank"]) - n_real))


def test_bands_table_without_a_plain_flux_column_is_ranked_by_band_flux_descending(
        tmp_path, sky):
    path = _write_bands(tmp_path / "bands.fits", _bands_table(sky))
    cat = msr.load_catalog(path)
    assert cat["rank_column"] == "flux_jy_f212n"
    assert cat["rank_order"] == msr.DESCENDING == "descending"
    assert cat["rank_band"] == "f212n"
    # brightest-first: every real star outranks every decoy even though the
    # decoys are the first rows of the table
    assert _top_are_real_stars(cat, len(sky["ra"]))


def test_bands_table_with_only_magnitudes_is_ranked_ascending(tmp_path, sky):
    path = _write_bands(tmp_path / "bands_mag.fits",
                        _bands_table(sky, columns=("mag_f212n",)))
    cat = msr.load_catalog(path)
    assert cat["rank_column"] == "mag_f212n"
    assert cat["rank_order"] == msr.ASCENDING == "ascending"
    assert cat["rank_band"] == "f212n"
    assert _top_are_real_stars(cat, len(sky["ra"]))   # smallest magnitude ranks first


def test_flux_and_magnitude_rank_the_same_stars_from_the_same_unsorted_table(
        tmp_path, sky):
    flux = msr.load_catalog(_write_bands(
        tmp_path / "f.fits", _bands_table(sky, columns=("flux_jy_f212n",))))
    mag = msr.load_catalog(_write_bands(
        tmp_path / "m.fits", _bands_table(sky, columns=("mag_f212n",))))
    assert set(np.argsort(-flux["rank"])[:500]) == set(np.argsort(-mag["rank"])[:500])


def test_a_bands_table_is_measured_on_its_brightest_stars_not_its_first_rows(
        tmp_path, sky, monkeypatch):
    """The failure this pins: ~400 faint decoys per cell sit first in row order.
    Keeping the first MAX_STARS rows measures only decoys (no tie, UNVERIFIED);
    keeping the brightest measures the real stars and passes."""
    monkeypatch.setattr(msr, "MAX_STARS", 80)
    ref = _write_reference(tmp_path / "ref.fits", sky)
    path = _write_bands(tmp_path / "bands.fits", _bands_table(sky))
    rec = _check(tmp_path, path, ref, kind="catalog")
    assert rec["verdict"] == msr.PASS, rec["reasons"]
    assert rec["arms"]["cat_vs_ref"]["n_measured"] == 16
    # what the stars were ranked by is in the record, and survives the json
    assert rec["rank_column"] == "flux_jy_f212n"
    assert rec["rank_order"] == "descending"
    assert rec["rank_band"] == "f212n"
    back = json.loads(json.dumps(msr._jsonable(rec)))
    assert (back["rank_column"], back["rank_order"], back["rank_band"]) == (
        "flux_jy_f212n", "descending", "f212n")
    assert any("ranked by flux_jy_f212n (descending" in line
               for line in msr.format_record(rec))


def test_row_order_would_have_measured_noise_on_the_same_table(tmp_path, sky, monkeypatch):
    """Control for the test above: the same table ranked by row order (what the
    gate used to do when no plain flux column existed) does not tie."""
    monkeypatch.setattr(msr, "MAX_STARS", 80)
    ref = msr.load_reference(_write_reference(tmp_path / "ref.fits", sky))
    cat = msr.load_catalog(_write_bands(tmp_path / "bands.fits", _bands_table(sky)))
    by_row = dict(cat, rank=-np.arange(len(cat["rank"]), dtype=float))
    assert msr.measure_catalog(cat, ref)["cat_vs_ref"]["verdict"] == msr.PASS
    assert msr.measure_catalog(by_row, ref)["cat_vs_ref"]["verdict"] != msr.PASS


def test_the_position_band_picks_the_band_that_ranks(tmp_path, sky):
    cols = _bands_table(sky, columns=("flux_jy_f212n", "flux_jy_f480m", "mag_f480m"),
                        pos_band="F480M")
    cat = msr.load_catalog(_write_bands(tmp_path / "b.fits", cols))
    assert (cat["rank_column"], cat["rank_band"]) == ("flux_jy_f480m", "f480m")
    assert "pos_band" in cat["rank_basis"]


def test_without_a_position_band_the_band_with_most_finite_values_ranks(tmp_path, sky):
    cols = _bands_table(sky, columns=("flux_jy_f212n", "flux_jy_f480m"), pos_band=None)
    cols["flux_jy_f480m"][::2] = np.nan            # F480M measured for half the rows
    cat = msr.load_catalog(_write_bands(tmp_path / "b.fits", cols))
    assert cat["rank_column"] == "flux_jy_f212n"
    # equal counts: the reddest band
    cols = _bands_table(sky, columns=("flux_jy_f212n", "flux_jy_f480m"), pos_band=None)
    cat = msr.load_catalog(_write_bands(tmp_path / "b2.fits", cols))
    assert cat["rank_column"] == "flux_jy_f480m"


def test_error_and_quality_columns_are_not_brightness_columns(tmp_path, sky):
    """``eflux_jy_f212n``, ``emag_f212n``, ``flux_chi2_f212n`` carry a band
    suffix and say nothing about brightness: a table with only those is
    unrankable, not ranked by one of them."""
    cols = _bands_table(sky, columns=())
    assert "flux_chi2_f212n" in cols
    with pytest.raises(msr.UnrankableCatalogError, match="no brightness column to rank by"):
        msr.load_catalog(_write_bands(tmp_path / "aux.fits", cols))


def test_a_catalog_with_no_brightness_column_is_unverified_never_row_ordered(
        tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    cols = _bands_table(sky, decoys=False, columns=(), extra_aux=False, pos_band=None)
    path = _write_bands(tmp_path / "nobright.fits", cols)
    rec = _check(tmp_path, path, ref, kind="catalog")
    assert rec["verdict"] == msr.UNVERIFIED
    assert rec["reasons"][0].startswith("no brightness column to rank by")
    assert rec["arms"] == {}
    assert rec["rank_column"] is None and rec["rank_order"] is None
    assert not (tmp_path / "rec").exists() or not list((tmp_path / "rec").glob("*.json"))


def test_an_unrankable_catalog_is_unverified_through_the_cli_with_exit_2(tmp_path, sky):
    cli = _cli()
    ref = _write_reference(tmp_path / "ref.fits", sky)
    cols = _bands_table(sky, decoys=False, columns=(), extra_aux=False, pos_band=None)
    path = _write_bands(tmp_path / "nobright.fits", cols)
    out = tmp_path / "agg.json"
    assert cli.main(_cli_args(tmp_path, ref, [_prod(path, kind="catalog")], out)) == 2
    agg = json.loads(out.read_text())
    assert agg["summary"]["verdict"] == "UNVERIFIED"
    assert agg["products"][0]["reasons"][0].startswith("no brightness column to rank by")
    assert agg["products"][0]["rank_column"] is None


def test_a_plain_flux_catalog_is_ranked_as_before_and_says_so(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    good = _write_catalog(tmp_path / "good.fits", sky)
    rec = _check(tmp_path, good, ref, kind="catalog")
    assert rec["verdict"] == msr.PASS
    assert (rec["rank_column"], rec["rank_order"], rec["rank_band"]) == (
        "flux", "descending", None)
    # a plain magnitude column ranks smallest-first
    cols = dict(Table.read(good).columns)
    flux = np.asarray(cols.pop("flux"), dtype=float)
    cols["mag"] = -2.5 * np.log10(flux)
    Table(cols).write(tmp_path / "mag.fits", overwrite=True)
    cat = msr.load_catalog(str(tmp_path / "mag.fits"))
    assert (cat["rank_column"], cat["rank_order"]) == ("mag", "ascending")
    assert np.argmax(cat["rank"]) == np.argmin(np.asarray(cols["mag"], dtype=float))


def test_an_unrankable_partner_catalog_costs_img_vs_cat_not_the_image(tmp_path, sky):
    ref = _write_reference(tmp_path / "ref.fits", sky)
    img = _write_image(tmp_path / "ok_i2d.fits", _render(sky["x"], sky["y"], sky["flux"]))
    cols = _bands_table(sky, decoys=False, columns=(), extra_aux=False, pos_band=None)
    partner = _write_bands(tmp_path / "nobright.fits", cols)
    rec = _check(tmp_path, img, ref, partner=partner)
    assert rec["verdict"] == msr.PASS, rec["reasons"]
    assert "img_vs_cat" not in rec["arms"]
    assert "no brightness column to rank by" in rec["partner_catalog"]["note"]
    assert any("partner catalog: img_vs_cat not measured" in line
               for line in msr.format_record(rec))


def test_the_ranking_rule_and_method_version_are_in_the_record_key(monkeypatch):
    assert msr.METHOD_VERSION >= 4
    args = ("a" * 64, "b" * 64, None, 4, 100.0, msr.SWEEP_WINDOWS_ARCSEC)
    base = msr.record_key(*args)
    with monkeypatch.context() as mp:
        mp.setattr(msr, "RANK_RULE", msr.RANK_RULE + " (changed)")
        assert msr.record_key(*args) != base
