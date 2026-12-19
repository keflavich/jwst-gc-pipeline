"""daofind peak separation of the manual seed detection (--manual-seed-min-sep-fwhm,
--manual-resid-min-sep-fwhm).

photutils 3.0 changed the DAOStarFinder default ``min_separation`` from 0 to
2.5 FWHM: a local maximum is reported only if no pixel of the convolved image
within 2.5 FWHM is higher.  A faint star 4 px from a brighter one (F212N FWHM
2.34 px, so 1.7 FWHM) is then never detected.  The pipeline now sets 2.5 FWHM
explicitly, so its detections no longer depend on the installed photutils;
0 restores the kernel-footprint peak search and < 0 defers to photutils.
"""
import numpy as np
import photutils
import pytest
from packaging.version import Version

from jwst_gc_pipeline.photometry import cataloging as C
from jwst_gc_pipeline.photometry.manual_defaults import MANUAL_DEFAULTS

FWHM = 2.341


def _gauss(shape, x0, y0, amp, fwhm=FWHM):
    yy, xx = np.mgrid[:shape[0], :shape[1]]
    s = fwhm / 2.3548
    return amp * np.exp(-0.5 * ((xx - x0) ** 2 + (yy - y0) ** 2) / s ** 2)


def _pair_image(sep_pix, ratio=0.05, seed=3):
    rng = np.random.default_rng(seed)
    shape = (61, 61)
    img = _gauss(shape, 30.0, 30.0, 1000.0) + _gauss(shape, 30.0 + sep_pix, 30.0, 1000.0 * ratio)
    img += rng.normal(0, 1.0, shape)
    return img


def _found(det, x, y, tol=1.0):
    if det is None or len(det) == 0:
        return False
    xd, yd = C._L._best_available_xy(det)
    return bool(np.any(np.hypot(np.asarray(xd) - x, np.asarray(yd) - y) < tol))


def _run(img, min_separation):
    noise = np.ones_like(img)
    mask = np.zeros(img.shape, dtype=bool)
    # shape cuts wide open: the test is about the peak search, and the shape of a
    # companion measured on its neighbour's wing is distorted
    return C._daofind_emission_floor(img, noise, mask, FWHM, roundlo=-10.0, roundhi=10.0,
                                     sharplo=-10.0, sharphi=10.0, threshold_scale=1.0,
                                     min_separation=min_separation)


def test_defaults_are_explicit():
    assert MANUAL_DEFAULTS['manual_seed_min_sep_fwhm'] == 2.5
    assert MANUAL_DEFAULTS['manual_resid_min_sep_fwhm'] == 2.5
    assert C._daofind_min_separation(2.5, FWHM) == pytest.approx(2.5 * FWHM)
    assert C._daofind_min_separation(-1.0, FWHM) is None
    assert C._daofind_min_separation(None, FWHM) is None
    assert C._daofind_min_separation(0.0, FWHM) == 0.0
    assert C._daofind_min_separation(1.0, FWHM) == pytest.approx(FWHM)


def test_companion_suppressed_by_default_and_found_with_zero():
    img = _pair_image(4.0)
    default = C._daofind_min_separation(MANUAL_DEFAULTS['manual_seed_min_sep_fwhm'], FWHM)
    # the pipeline default (2.5 FWHM, any photutils): the companion at 1.7 FWHM is not a peak
    det = _run(img, default)
    assert _found(det, 30.0, 30.0)
    # (the DAO centroid of the companion is pulled ~1.7 px outward by the
    # bright neighbour, hence the 2 px tolerance)
    assert not _found(det, 34.0, 30.0, tol=2.0)
    # 0: the kernel footprint only -> the companion is a peak
    det0 = _run(img, 0.0)
    assert _found(det0, 30.0, 30.0)
    assert _found(det0, 34.0, 30.0, tol=2.0)


@pytest.mark.skipif(Version(photutils.__version__) < Version('3.0.0.dev0'),
                    reason='photutils < 3.0 defaults to min_separation 0')
def test_explicit_default_matches_photutils3_default():
    """On photutils >= 3.0 the explicit 2.5 FWHM gives the same detections as
    leaving min_separation unset, so production catalogs do not change."""
    for sep in (3.0, 4.0, 5.0, 6.0):
        img = _pair_image(sep)
        a = _run(img, None)
        b = _run(img, 2.5 * FWHM)
        xa, ya = C._L._best_available_xy(a)
        xb, yb = C._L._best_available_xy(b)
        assert np.allclose(np.sort(np.asarray(xa)), np.sort(np.asarray(xb)))
        assert np.allclose(np.sort(np.asarray(ya)), np.sort(np.asarray(yb)))


def test_wide_pair_unaffected():
    img = _pair_image(8.0)
    assert _found(_run(img, None), 38.0, 30.0)
    assert _found(_run(img, 0.0), 38.0, 30.0)
