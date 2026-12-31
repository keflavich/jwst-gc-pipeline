"""Does a mosaic cover its frames: the coverage report next to the sky check.

A mosaic laid out from a stale ``S_REGION`` (#1512) is missing an edge strip
while every star in it sits at the right position, so the sky check passes it.
These tests build a frame with a real GWCS, move it as the alignment step
does, and check that the frame's overhang past a mosaic grid made from the
unmoved frame is measured, reported, and blocks only when a limit is set.
"""
import importlib.util
import json
import os
from pathlib import Path

import numpy as np
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS

pytest.importorskip("jwst")

from jwst_gc_pipeline.frame_wcs import frame_wcs                        # noqa: E402
from jwst_gc_pipeline.photometry import mosaic_coverage as mc           # noqa: E402
from jwst_gc_pipeline.reduction.tests.test_roll_correction import _synthetic_frame   # noqa: E402

PIX = 0.031            # arcsec, the mosaic pixel scale of the SW bands
FRAME_SIDE = 64        # px of the synthetic frame (2" at 0.031"/px)


def _frame(path, shift_dec_arcsec=0.0, **kw):
    """A synthetic detector frame with a real GWCS, moved by ``shift_dec_arcsec``
    the way ``fix_alignment`` moves a frame (its GWCS, through ``adjust_wcs``)."""
    from jwst.datamodels import ImageModel
    from jwst.tweakreg.utils import adjust_wcs
    path = _synthetic_frame(path, **kw)
    if shift_dec_arcsec:
        with ImageModel(path) as m:
            m.meta.wcs = adjust_wcs(m.meta.wcs, delta_dec=shift_dec_arcsec * u.arcsec)
            m.save(path)
    return path


def _corners(path):
    ww = frame_wcs(path, require_gwcs=True)
    lo, hi = -0.5, FRAME_SIDE - 0.5
    ra, dec = ww.all_pix2world(np.array([lo, lo, hi, hi]), np.array([lo, hi, hi, lo]), 0)
    return np.column_stack([ra, dec])


def _mosaic(path, frames, spare=2, trim=0, name="a_i2d.fits"):
    """A plain-TAN i2d that covers ``frames`` with ``spare`` px to spare, less
    ``trim`` px cut from its lower-left edges."""
    corners = np.vstack([_corners(f) for f in frames])
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = corners.mean(axis=0)
    w.wcs.cdelt = [-PIX / 3600.0, PIX / 3600.0]
    w.wcs.crpix = [1, 1]
    xy = w.all_world2pix(corners, 0)
    lo, hi = np.floor(xy.min(axis=0)) - spare, np.ceil(xy.max(axis=0)) + spare
    w.wcs.crpix = 1 - lo - trim
    nx, ny = (hi - lo + 1).astype(int) - trim
    hdu = fits.ImageHDU(np.zeros((ny, nx), "f4"), header=w.to_header(), name="SCI")
    out = Path(path) / name
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(out, overwrite=True)
    return str(out)


@pytest.fixture
def frames(tmp_path):
    """Three frames of one visit: two untouched, one corrected by 1" (32 px)."""
    ok = [_frame(tmp_path / f"jw_{i}_crf.fits", v2_ref=-82.0 + 0.0 * i) for i in range(2)]
    moved = _frame(tmp_path / "jw_moved_crf.fits", shift_dec_arcsec=1.0)
    return ok, moved


# ---- the per-frame measurement -------------------------------------------------

def test_a_frame_inside_its_mosaic_does_not_overhang(tmp_path, frames):
    ok, _ = frames
    mosaic = _mosaic(tmp_path, ok)
    wcs, shape, _scale = mc._mosaic_grid(mosaic)
    assert mc.frame_overhang_px(ok[0], wcs, shape) == 0.0


def test_a_mosaic_cropped_at_one_edge_is_missing_that_many_pixels(tmp_path, frames):
    ok, _ = frames
    mosaic = _mosaic(tmp_path, ok, spare=2, trim=20)
    wcs, shape, _ = mc._mosaic_grid(mosaic)
    # 20 px cut, 2 px of spare: the frame sticks out ~18 px at the cut edge
    assert mc.frame_overhang_px(ok[0], wcs, shape) == pytest.approx(18.0, abs=2.5)


def test_a_corrected_frame_sticks_out_of_a_mosaic_built_before_the_correction(
        tmp_path, frames):
    """The #1512 failure: the mosaic's grid was laid out around the frame where
    it WAS; the frame has since moved 1" (32 px) and no longer fits."""
    ok, moved = frames
    stale = _frame(tmp_path / "jw_moved_before.fits")     # the same frame before the move
    mosaic = _mosaic(tmp_path, [stale])
    wcs, shape, scale = mc._mosaic_grid(mosaic)
    over = mc.frame_overhang_px(moved, wcs, shape)
    assert over == pytest.approx(1.0 / PIX - 2, abs=2.5)
    assert scale == pytest.approx(PIX, rel=1e-3)


# ---- the record -----------------------------------------------------------------

def test_the_record_counts_names_and_converts_to_arcsec(tmp_path, frames):
    ok, moved = frames
    stale = _frame(tmp_path / "jw_stale.fits")
    mosaic = _mosaic(tmp_path, [stale] + ok)
    cov = mc.measure_coverage(mosaic, ok + [moved])
    assert cov["n_frames"] == 3 and cov["n_measured"] == 3
    assert cov["n_overhanging"] == 1
    assert cov["worst"][0]["frame"] == "jw_moved_crf.fits"
    assert cov["max_overhang_px"] > mc.OVERHANG_COUNT_TOL_PX
    assert cov["max_overhang_arcsec"] == pytest.approx(cov["max_overhang_px"] * PIX, rel=1e-3)
    assert cov["unmeasured"] == []


def test_a_frame_that_cannot_be_read_is_named_not_counted_as_inside(tmp_path, frames):
    ok, _ = frames
    mosaic = _mosaic(tmp_path, ok)
    junk = tmp_path / "junk_crf.fits"
    junk.write_text("not a FITS file")
    plain = tmp_path / "nogwcs_crf.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.zeros((8, 8), "f4"), name="SCI")]
                 ).writeto(plain)
    cov = mc.measure_coverage(mosaic, ok + [str(junk), str(plain)])
    assert cov["n_frames"] == 4 and cov["n_measured"] == 2
    assert {u_["frame"] for u_ in cov["unmeasured"]} == {"junk_crf.fits", "nogwcs_crf.fits"}
    assert cov["n_overhanging"] == 0


def test_an_unreadable_mosaic_measures_nothing_and_says_so(tmp_path, frames):
    ok, _ = frames
    cov = mc.measure_coverage(str(tmp_path / "missing_i2d.fits"), ok)
    assert cov["n_measured"] == 0 and len(cov["unmeasured"]) == 2
    assert "mosaic grid unreadable" in cov["unmeasured"][0]["reason"]


def test_no_frames_is_recorded_as_no_frames_not_as_zero_overhang(tmp_path, frames):
    ok, _ = frames
    mosaic = _mosaic(tmp_path, ok)
    rec = mc.coverage_record(mosaic, [], "HDRTAB/association",
                             problem="a_i2d.fits: no HDRTAB and no ASNTABLE header")
    assert rec["n_frames"] == 0 and rec["max_overhang_px"] is None
    text = "\n".join(mc.format_coverage(rec))
    assert "NO INPUT FRAMES FOUND" in text and "no HDRTAB" in text


def test_the_stored_record_is_reused_until_a_frame_is_rewritten(tmp_path, frames):
    ok, _ = frames
    mosaic = _mosaic(tmp_path, ok)
    kw = dict(mosaic_sha="ab" * 32, record_dir=str(tmp_path / "rec"))
    first = mc.coverage_record(mosaic, ok, "caller", **kw)
    assert first["reused"] is False
    assert mc.coverage_record(mosaic, ok, "caller", **kw)["reused"] is True
    st = os.stat(ok[0])
    os.utime(ok[0], ns=(st.st_atime_ns, st.st_mtime_ns + 10 ** 9))   # corrected in place
    assert mc.coverage_record(mosaic, ok, "caller", **kw)["reused"] is False
    # another mosaic's bytes are another record
    assert mc.coverage_record(mosaic, ok, "caller", mosaic_sha="cd" * 32,
                              record_dir=kw["record_dir"])["reused"] is False


# ---- report by default, block on request -----------------------------------------

def _product(verdict="PASS", **cov):
    base = dict(n_frames=10, n_measured=10, unmeasured=[], tol_px=5.0, n_overhanging=3,
                max_overhang_px=123.0, max_overhang_arcsec=3.8, problem=None,
                frames_source="HDRTAB", verdict="REPORT", blocking=False,
                worst=[dict(frame="f_crf.fits", overhang_px=123.0, overhang_arcsec=3.8)])
    base.update(cov)
    return dict(verdict=verdict, reasons=[], coverage=base)


def test_by_default_coverage_only_reports_and_never_changes_the_verdict():
    rec = _product("PASS")
    assert mc.apply_coverage_gate(rec, None) == mc.REPORT
    assert rec["verdict"] == "PASS" and rec["reasons"] == []
    assert rec["coverage"]["blocking"] is False
    assert "report only" in mc.format_coverage(rec["coverage"])[0]


def test_a_limit_makes_an_overhang_above_it_a_failure():
    rec = _product("PASS")
    assert mc.apply_coverage_gate(rec, 20.0) == mc.FAIL
    assert rec["verdict"] == "FAIL"
    assert "123 px" in rec["reasons"][0] and "f_crf.fits" in rec["reasons"][0]
    assert rec["coverage"]["blocking"] is True
    assert "BLOCKING at 20 px" in mc.format_coverage(rec["coverage"])[0]


def test_an_overhang_within_the_limit_passes():
    rec = _product("PASS")
    assert mc.apply_coverage_gate(rec, 200.0) == mc.PASS
    assert rec["verdict"] == "PASS"


def test_with_a_limit_frames_that_could_not_be_read_make_the_product_unverified():
    rec = _product("PASS", n_overhanging=0, max_overhang_px=0.0, max_overhang_arcsec=0.0,
                   n_measured=9, unmeasured=[dict(frame="x_crf.fits", reason="GwcsReadError")],
                   worst=[])
    assert mc.apply_coverage_gate(rec, 20.0) == mc.UNVERIFIED
    assert rec["verdict"] == "UNVERIFIED" and "x_crf.fits" in rec["reasons"][0]


def test_with_a_limit_no_frames_at_all_is_unverified_not_a_pass():
    rec = _product("PASS", n_frames=0, n_measured=0, n_overhanging=0, max_overhang_px=None,
                   max_overhang_arcsec=None, worst=[], problem="no HDRTAB and no ASNTABLE")
    assert mc.apply_coverage_gate(rec, 20.0) == mc.UNVERIFIED
    assert rec["verdict"] == "UNVERIFIED" and "no HDRTAB" in rec["reasons"][0]


def test_a_sky_failure_is_not_softened_by_the_coverage_gate():
    rec = _product("FAIL", n_overhanging=0, max_overhang_px=0.0, max_overhang_arcsec=0.0,
                   worst=[])
    rec["reasons"] = ["img_vs_ref: ..."]
    mc.apply_coverage_gate(rec, 20.0)
    assert rec["verdict"] == "FAIL" and rec["reasons"] == ["img_vs_ref: ..."]


def test_the_limit_comes_from_the_environment_and_a_bad_value_is_an_error():
    assert mc.limit_from_env({}) is None
    assert mc.limit_from_env({mc.LIMIT_ENV: "25"}) == 25.0
    for bad in ("lots", "-3", "nan"):
        with pytest.raises(ValueError):
            mc.limit_from_env({mc.LIMIT_ENV: bad})


# ---- through the command line -------------------------------------------------------

def _cli():
    path = Path(__file__).resolve().parents[3] / "scripts" / "release" / "check_mosaic_sky_registration.py"
    spec = importlib.util.spec_from_file_location("check_mosaic_sky_registration", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _run_cli(tmp_path, mosaic, frame_list, extra=(), env=None, monkeypatch=None):
    products = tmp_path / "products.json"
    products.write_text(json.dumps([dict(
        path=mosaic, kind="image", image_kind="science", instrument="nircam",
        frames=frame_list, partner_catalog=None, filter="F182M")]))
    out = tmp_path / "out.json"
    rc = _cli().main(["--field", "synthetic", "--data-dir", str(tmp_path),
                      "--products-json", str(products), "--json-out", str(out),
                      "--record-dir", str(tmp_path / "rec"), *extra])
    return rc, json.loads(out.read_text())


def test_cli_reports_coverage_beside_the_sky_verdict_and_does_not_block(
        tmp_path, frames, capsys, monkeypatch):
    monkeypatch.delenv(mc.LIMIT_ENV, raising=False)
    ok, moved = frames
    stale = _frame(tmp_path / "jw_stale.fits")
    mosaic = _mosaic(tmp_path, [stale] + ok)
    rc, agg = _run_cli(tmp_path, mosaic, ok + [moved])
    text = capsys.readouterr().out
    # no reference catalog in this field dir: the sky check is UNVERIFIED (2); the
    # coverage figures are there regardless, and are not what set the exit code
    assert rc == 2
    assert "coverage (report only): 1 of 3 frame(s) stick out" in text
    assert "MOSAIC COVERAGE (report only)" in text
    cov = agg["products"][0]["coverage"]
    assert cov["n_overhanging"] == 1 and cov["blocking"] is False
    assert agg["summary"]["coverage"]["n_frames_overhanging"] == 1
    assert agg["summary"]["coverage"]["max_overhang_px"] == pytest.approx(cov["max_overhang_px"])
    assert agg["products"][0]["verdict"] == "UNVERIFIED"


def test_cli_limit_makes_the_overhang_a_failure(tmp_path, frames, capsys, monkeypatch):
    monkeypatch.delenv(mc.LIMIT_ENV, raising=False)
    ok, moved = frames
    stale = _frame(tmp_path / "jw_stale.fits")
    mosaic = _mosaic(tmp_path, [stale] + ok)
    rc, agg = _run_cli(tmp_path, mosaic, ok + [moved], extra=["--coverage-limit-px", "10"])
    assert rc == 1
    assert agg["products"][0]["verdict"] == "FAIL"
    text = capsys.readouterr().out
    assert "BLOCKING at 10 px" in text
    # the failure is named for what it is: not a sky offset
    assert "do not cover their input frames" in text
    assert "off the sky in at least" not in text
    # the same limit through the environment, which is how stage_release passes it
    monkeypatch.setenv(mc.LIMIT_ENV, "10")
    rc, agg = _run_cli(tmp_path, mosaic, ok + [moved])
    assert rc == 1 and agg["summary"]["coverage"]["limit_px"] == 10.0


def test_cli_a_covered_mosaic_reports_zero_overhang(tmp_path, frames, monkeypatch):
    monkeypatch.delenv(mc.LIMIT_ENV, raising=False)
    ok, _ = frames
    mosaic = _mosaic(tmp_path, ok)
    _, agg = _run_cli(tmp_path, mosaic, ok)
    cov = agg["products"][0]["coverage"]
    assert cov["n_overhanging"] == 0 and cov["max_overhang_px"] == 0.0


def test_cli_finds_the_frames_the_way_the_release_does(tmp_path, frames, capsys, monkeypatch):
    """No frames passed: they come from the mosaic's HDRTAB (``exposures_for_mosaic``),
    resolved beside the mosaic, as in every shipped mosaic."""
    monkeypatch.delenv(mc.LIMIT_ENV, raising=False)
    ok, moved = frames
    stale = _frame(tmp_path / "jw_stale.fits")
    mosaic = _mosaic(tmp_path, [stale] + ok)
    names = [os.path.basename(f) for f in ok + [moved]]
    with fits.open(mosaic, mode="update") as hdul:
        hdul.append(fits.BinTableHDU.from_columns(
            [fits.Column(name="FILENAME", format="64A", array=np.array(names))],
            name="HDRTAB"))
    rc, agg = _run_cli(tmp_path, mosaic, None)
    cov = agg["products"][0]["coverage"]
    assert cov["n_frames"] == 3 and cov["n_overhanging"] == 1
    assert "HDRTAB" in cov["frames_source"]


def test_cli_a_mosaic_with_no_findable_frames_says_so_and_does_not_pass_with_a_limit(
        tmp_path, frames, capsys, monkeypatch):
    monkeypatch.delenv(mc.LIMIT_ENV, raising=False)
    ok, _ = frames
    mosaic = _mosaic(tmp_path, ok)              # no HDRTAB, no ASNTABLE
    rc, agg = _run_cli(tmp_path, mosaic, None, extra=["--coverage-limit-px", "10"])
    assert "NO INPUT FRAMES FOUND" in capsys.readouterr().out
    assert agg["products"][0]["coverage"]["verdict"] == "UNVERIFIED"
    assert rc == 2


# ---- the reduction's own measurement (#1513) is the one used --------------------------

def test_the_per_frame_measurement_is_the_reductions_own_function(tmp_path, frames):
    from jwst_gc_pipeline.reduction import s_region
    assert mc.frame_overhang_px is s_region.frame_overhang_px
    assert mc.OVERHANG_COUNT_TOL_PX == s_region.MOSAIC_OVERHANG_TOL_PX == 5.0
    ok, moved = frames
    stale = _frame(tmp_path / "jw_moved_before.fits")
    mosaic = _mosaic(tmp_path, [stale])
    wcs, shape, scale = mc._mosaic_grid(mosaic)
    direct = s_region.frame_overhang_px(moved, wcs, shape)
    rec = mc.measure_coverage(mosaic, [moved])
    assert rec["max_overhang_px"] == direct                       # px, unconverted
    assert rec["max_overhang_arcsec"] == pytest.approx(direct * scale)
    assert rec["n_overhanging"] == 1 and rec["worst"][0]["overhang_px"] == direct


def test_the_report_does_not_raise_where_the_reductions_assertion_does(tmp_path, frames):
    """Report by default: the same overhang that ``assert_mosaic_covers_frames``
    raises on comes back here as numbers, and the record stays REPORT."""
    from jwst_gc_pipeline.reduction import s_region
    _, moved = frames
    stale = _frame(tmp_path / "jw_moved_before.fits")
    mosaic = _mosaic(tmp_path, [stale])
    with pytest.raises(s_region.MosaicCoverageError):
        s_region.assert_mosaic_covers_frames(mosaic, [moved])
    rec = mc.coverage_record(mosaic, [moved], "caller", mosaic_sha="ab" * 32,
                             record_dir=tmp_path / "rec")
    assert rec["verdict"] == "REPORT" and rec["blocking"] is False
    assert rec["n_overhanging"] == 1
