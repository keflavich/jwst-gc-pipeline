"""daofind peak separation of the manual seed detection (--manual-seed-min-sep-fwhm,
--manual-resid-min-sep-fwhm).

photutils 3.0 changed the DAOStarFinder default ``min_separation`` from 0 to
2.5 FWHM: a local maximum is reported only if no pixel of the convolved image
within 2.5 FWHM is higher.  A faint star 4 px from a brighter one (F212N FWHM
2.34 px, so 1.7 FWHM) is then never detected.  The pipeline now sets 2.5 FWHM
explicitly, so its detections no longer depend on the installed photutils;
0 restores the kernel-footprint peak search and < 0 defers to photutils.
"""
import ast
import types

import numpy as np
import photutils
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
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


# ---------------------------------------------------------------------------
# Wiring.  On photutils 3.x a value dropped on the way to DAOStarFinder is
# invisible in the detections (photutils applies 2.5 FWHM itself), so these
# tests follow the value instead: each seed builder, the m2 and m3..m7 call
# sites, the run_manual_pipeline i2d-seed call, and the emission-floor branch.

def _wcs(n=61):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [266.4, -28.9]
    w.wcs.crpix = [n / 2, n / 2]
    w.wcs.cdelt = [-0.031 / 3600.0, 0.031 / 3600.0]
    return w


def _spy_floor(monkeypatch):
    seen, real = [], C._daofind_emission_floor

    def spy(*a, **kw):
        seen.append(kw.get('min_separation'))
        return real(*a, **kw)
    monkeypatch.setattr(C, '_daofind_emission_floor', spy)
    return seen


SEP_CASES = [(2.5, 2.5 * FWHM), (0.0, 0.0), (None, None), (-1.0, None)]


@pytest.mark.parametrize('sep_fwhm, expected', SEP_CASES)
def test_build_manual_seed_hands_the_separation_to_daofind(monkeypatch, sep_fwhm,
                                                            expected):
    seen = _spy_floor(monkeypatch)
    img = _pair_image(4.0)
    C._build_manual_seed(
        detection_image=img, nan_replaced_data=img, mask=np.zeros(img.shape, bool),
        ww=_wcs(), fwhm_pix=FWHM, satstar_table=None, prev_catalog=None,
        local_snr_threshold=3.0, roundlo=-1.0, roundhi=1.0, sharplo=0.2,
        sharphi=1.5, label='m3', min_sep_fwhm=sep_fwhm)
    assert len(seen) == 1
    if expected is None:
        assert seen[0] is None
    else:
        assert seen[0] == pytest.approx(expected)


@pytest.mark.parametrize('sep_fwhm, expected', SEP_CASES)
def test_build_i2d_augmented_seed_hands_the_separation_to_daofind(
        monkeypatch, tmp_path, sep_fwhm, expected):
    seen = _spy_floor(monkeypatch)
    img = _pair_image(4.0)
    hdr = _wcs().to_header()
    det = str(tmp_path / 'det_i2d.fits')
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(img, header=hdr, name='SCI'),
                  fits.ImageHDU(np.ones_like(img), header=hdr, name='ERR'),
                  fits.ImageHDU(np.ones_like(img), header=hdr, name='WHT')]).writeto(det)
    prev = str(tmp_path / 'prev_m5_vetted.fits')
    Table({'skycoord': _wcs().pixel_to_world([5.0], [5.0]), 'flux': [100.0]}).write(prev)
    C._build_i2d_augmented_seed(det, prev, 'F212N', min_sep_fwhm=sep_fwhm)
    # the i2d builder converts with the band FWHM from the filter table
    ftab = Table.read(C._L.fwhm_table_path())
    band_fwhm = float(ftab[ftab['Filter'] == 'F212N']['PSF FWHM (pixel)'][0])
    assert len(seen) == 1
    if expected is None:
        assert seen[0] is None
    else:
        assert seen[0] == pytest.approx(sep_fwhm * band_fwhm)


def _phase_kwargs(monkeypatch, tmp_path, phase, options):
    """The keyword arguments do_photometry_step_manual gives _build_manual_seed
    for each pass label of ``phase``."""
    from jwst_gc_pipeline.photometry.tests.test_m2_detection_nanfill import _ctx, SHAPE
    ctx = _ctx(np.random.default_rng(3).normal(0.0, 1.0, SHAPE))
    seeds = {}

    def _record(**kw):
        seeds[kw['label']] = kw
        return Table()
    monkeypatch.setattr(C, '_prepare_frame_for_photometry', lambda *a, **k: ctx)
    monkeypatch.setattr(C, '_build_manual_seed', _record)
    monkeypatch.setattr(C, '_manual_phot_pass',
                        lambda **kw: (Table(), np.zeros(SHAPE), None))
    monkeypatch.setattr(C, '_save_manual_pass', lambda **k: None)
    C.do_photometry_step_manual(options, 'F212N', 'nrcb1', 'nrcb1', '078',
                                str(tmp_path), 'f.fits', '10678', manual_phase=phase)
    return seeds


def _opts(**kw):
    return types.SimpleNamespace(target='gc-treasury', **kw)


@pytest.mark.parametrize('resid', [0.0, 1.5])
def test_m2_and_m3_seeds_use_the_residual_separation(monkeypatch, tmp_path, resid):
    # seed and residual options differ, so reading the wrong one is caught
    opts = _opts(manual_seed_min_sep_fwhm=4.0, manual_resid_min_sep_fwhm=resid)
    m12 = _phase_kwargs(monkeypatch, tmp_path, 'm12', opts)
    assert m12['m2']['min_sep_fwhm'] == resid
    # m1 on the raw frame keeps the photutils default on purpose
    assert m12['m1'].get('min_sep_fwhm') is None
    m3 = _phase_kwargs(monkeypatch, tmp_path, 'm3', opts)
    assert m3['m3']['min_sep_fwhm'] == resid


def test_run_manual_pipeline_i2d_seed_reads_the_seed_separation():
    # run_manual_pipeline is not driven by any test: read its one i2d-seed call
    from jwst_gc_pipeline.photometry.tests.test_phase_seed_switches import _calls, _tree
    (call,) = _calls(_tree(C.run_manual_pipeline), '_build_i2d_augmented_seed')
    kw = {k.arg: ast.unparse(k.value) for k in call.keywords}
    assert kw['min_sep_fwhm'] == "float(mopt(opts_phase, 'manual_seed_min_sep_fwhm'))"


def test_emission_floor_branch_applies_the_separation():
    # noise_floor_box > 0 detects on the S/N image; the separation applies there too
    img = _pair_image(4.0)
    noise = np.ones_like(img)
    mask = np.zeros(img.shape, bool)
    kw = dict(roundlo=-10.0, roundhi=10.0, sharplo=-10.0, sharphi=10.0,
              noise_floor_box=9, noise_floor_k=5.0)
    det = C._daofind_emission_floor(img, noise, mask, FWHM, min_separation=2.5 * FWHM, **kw)
    det0 = C._daofind_emission_floor(img, noise, mask, FWHM, min_separation=0.0, **kw)
    assert _found(det, 30.0, 30.0) and not _found(det, 34.0, 30.0, tol=2.0)
    assert _found(det0, 30.0, 30.0) and _found(det0, 34.0, 30.0, tol=2.0)
