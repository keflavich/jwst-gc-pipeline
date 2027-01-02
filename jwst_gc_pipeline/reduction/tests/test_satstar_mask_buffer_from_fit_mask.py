"""SATSTAR_MASK_BUFFER_FROM_FIT_MASK: size the NIRCam adaptive mask buffer
from the ZEROFRAME deep core the fit actually masks.

With a ZEROFRAME fit anchor the satstar fit masks only the group-0 deep core
of a saturated star; the rim is rewritten and, under SATSTAR_ZF_KEEP_FINITE,
the other SATURATED pixels keep their ramp-fit rate.  The buffer that dilates
the masked core is sized from the whole saturated component, so a large
component with a small deep core is still dilated by up to 6 px.  With the
switch on, the buffer is sized from the source's deep-core pixels.  Default
off; frames without the anchor are unchanged either way.
"""
import os
import sys

import numpy as np
import pytest
from astropy.io import fits
from photutils.psf import CircularGaussianPRF
from jwst.datamodels import dqflags

import jwst_gc_pipeline.reduction.saturated_star_finding as SSF
from jwst_gc_pipeline.reduction.saturated_star_finding import (
    satstar_buffer_area, satstar_fit_switch_signature, satstar_fit_switches)

SAT = dqflags.pixel['SATURATED']
DNU = dqflags.pixel['DO_NOT_USE']
ENV = 'SATSTAR_MASK_BUFFER_FROM_FIT_MASK'
FRAME = 'jw02221001001_07101_00001_nrca2_destreak_o001_crf.fits'
RAMP = 'jw02221001001_07101_00001_nrca2_ramp.fits'
#: the module function, bound at import: a spy set by an earlier _fit call
#: in the same test must not be wrapped again
_REAL_BUFFER = SSF.compute_adaptive_mask_buffer
_REAL_BKG = SSF.compute_adaptive_bkg_annulus


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    for name in [n for n in os.environ if 'SATSTAR' in n]:
        monkeypatch.delenv(name, raising=False)


# --------------------------------------------------------------------------
# the switch and the cache key
# --------------------------------------------------------------------------

@pytest.mark.parametrize('value, on', [(None, False), ('0', False),
                                       ('1', True)])
def test_switch_default_off(monkeypatch, value, on):
    if value is not None:
        monkeypatch.setenv(ENV, value)
    assert satstar_fit_switches()['mask_buffer_from_fit_mask'] is on


def _frame(tmp_path, with_ramp):
    fn = tmp_path / FRAME
    fits.HDUList([fits.PrimaryHDU(header=fits.Header(
                      {'INSTRUME': 'NIRCAM', 'DETECTOR': 'NRCA2',
                       'FILTER': 'F182M'})),
                  fits.ImageHDU(data=np.zeros((8, 8), 'float32'), name='SCI'),
                  fits.ImageHDU(data=np.zeros((8, 8), 'int32'), name='DQ')]
                 ).writeto(fn, overwrite=True)
    if with_ramp:
        fits.PrimaryHDU().writeto(tmp_path / RAMP, overwrite=True)
    return str(fn)


def test_signature_keys_the_switch_only_where_the_anchor_runs(tmp_path,
                                                              monkeypatch):
    """Off leaves every key as it was.  On adds 'm' to the ZEROFRAME part of
    a frame with a ramp; a frame without one keeps its key (no deep core,
    nothing changes), so its cached fit stays valid."""
    monkeypatch.setenv('SATSTAR_SEED_CORE_DQ', '0')
    (tmp_path / 'noramp').mkdir()
    (tmp_path / 'ramp').mkdir()
    no_ramp = _frame(tmp_path / 'noramp', with_ramp=False)
    ramp = _frame(tmp_path / 'ramp', with_ramp=True)
    assert satstar_fit_switch_signature(no_ramp) == ''
    assert satstar_fit_switch_signature(ramp) == 'zfg1.3bc'
    monkeypatch.setenv(ENV, '1')
    assert satstar_fit_switch_signature(no_ramp) == ''
    assert satstar_fit_switch_signature(ramp) == 'zfg1.3bcm'


def test_switch_follows_satstar_optin_filters(monkeypatch):
    """An opt-in switch: with SATSTAR_OPTIN_FILTERS=F480M (the 10678 fleet
    setting) it acts on F480M frames only; there is no F212N evidence."""
    assert ENV in SSF.SATSTAR_OPTIN_ENV
    monkeypatch.setenv(ENV, '1')
    monkeypatch.setenv('SATSTAR_OPTIN_FILTERS', 'F480M')
    with SSF.satstar_optin_scope('F480M'):
        assert satstar_fit_switches()['mask_buffer_from_fit_mask'] is True
    with SSF.satstar_optin_scope('F212N'):
        assert ENV not in os.environ
        assert satstar_fit_switches()['mask_buffer_from_fit_mask'] is False
    assert os.environ[ENV] == '1'


# --------------------------------------------------------------------------
# the buffer area
# --------------------------------------------------------------------------

def _component():
    sources = np.zeros((20, 20), dtype=int)
    sources[2:12, 2:12] = 1            # component 1: 100 px
    sources[14:18, 14:18] = 2          # component 2: 16 px
    core = np.zeros((20, 20), bool)
    core[6:8, 6:8] = True              # 4 px of component 1 stay masked
    core[15:17, 15:17] = True          # 4 px of component 2
    return sources, core


def test_buffer_area_is_the_component_without_the_switch_or_a_core():
    sources, core = _component()
    sl = (slice(2, 12), slice(2, 12))
    assert satstar_buffer_area(100, sources, 1, sl, core, False) == 100
    assert satstar_buffer_area(100, sources, 1, sl, None, True) == 100


def test_buffer_area_counts_this_sources_core_pixels():
    """Only the source's own deep-core pixels, inside its slice."""
    sources, core = _component()
    sl = (slice(2, 12), slice(2, 12))
    assert satstar_buffer_area(100, sources, 1, sl, core, True) == 4
    wide = (slice(0, 20), slice(0, 20))
    assert satstar_buffer_area(100, sources, 1, wide, core, True) == 4
    assert satstar_buffer_area(16, sources, 2, wide, core, True) == 4
    assert satstar_buffer_area(100, sources, 1, (None, None), core,
                               True) == 100
    assert satstar_buffer_area(100, sources, 1, None, core, True) == 100
    assert satstar_buffer_area(None, sources, 1, sl, core, True) is None


def test_buffer_from_the_core_is_smaller_for_a_large_component():
    """The 10678 case: a 250 px component with a 12 px deep core gets the
    4 px buffer today and the 2 px floor from its core."""
    assert SSF.compute_adaptive_mask_buffer(250, mask_buffer_min=2) == 4
    assert SSF.compute_adaptive_mask_buffer(12, mask_buffer_min=2) == 2


# --------------------------------------------------------------------------
# the fit
# --------------------------------------------------------------------------

class _EvalPRF(CircularGaussianPRF):
    """Gaussian PRF with the ``evaluate(x, y, flux, x0, y0)`` signature of a
    gridded PSF model, which the satstar model rendering calls."""

    def evaluate(self, x, y, flux, x0, y0, fwhm=None):
        return super().evaluate(x, y, flux, x0, y0,
                                self.fwhm.value if fwhm is None else fwhm)


FWHM = 4.0
FLUX = 2.0e6


def _star_frame(n=200, instrume='NIRCAM', ring_outer=9.0, filt='F150W',
                detector='NRCB1'):
    """One Gaussian star at (100, 100) on a flat sky of 1.  r < 2 px has no
    good group (NaN, SATURATED | DO_NOT_USE): the deep core.  2 <= r <
    ring_outer px is SATURATED with a finite rate (kept by the anchor)."""
    yy, xx = np.mgrid[0:n, 0:n]
    rr = np.hypot(xx - 100.0, yy - 100.0)
    model = _EvalPRF(fwhm=FWHM)
    sci = 1.0 + model.evaluate(xx, yy, FLUX, 100.0, 100.0)
    dq = np.zeros((n, n), dtype=np.uint32)
    lost = rr < 2.0
    ring = (rr >= 2.0) & (rr < ring_outer)
    dq[lost] = SAT | DNU
    dq[ring] = SAT
    sci[lost] = np.nan
    err = np.where(lost, np.nan, np.sqrt(0.01 + 1e-4 * np.abs(sci)))
    var = np.where(lost, np.nan, err ** 2)
    wcs_hdr = fits.Header({'CTYPE1': 'RA---TAN', 'CTYPE2': 'DEC--TAN',
                           'CRPIX1': 100, 'CRPIX2': 100, 'CRVAL1': 150.0,
                           'CRVAL2': 2.0, 'CDELT1': -1.7e-5, 'CDELT2': 1.7e-5,
                           'BUNIT': 'MJy/sr'})
    fh = fits.HDUList([
        fits.PrimaryHDU(header=fits.Header({
            'TELESCOP': 'JWST', 'INSTRUME': instrume, 'FILTER': filt,
            'PUPIL': 'CLEAR', 'DETECTOR': detector, 'MODULE': 'B',
            'CHANNEL': 'SHORT'})),
        fits.ImageHDU(sci, header=wcs_hdr, name='SCI'),
        fits.ImageHDU(err, name='ERR'),
        fits.ImageHDU(dq, name='DQ'),
        fits.ImageHDU(var, name='VAR_POISSON')])
    return fh, lost, ring


def _fit(monkeypatch, on, anchor=True, instrume='NIRCAM', filt='F150W',
         detector='NRCB1'):
    """Fit the star; with ``anchor`` the ZEROFRAME anchor is replaced by one
    that keeps the data and returns the r < 2 px core as the deep core."""
    if on:
        monkeypatch.setenv(ENV, '1')
    else:
        monkeypatch.delenv(ENV, raising=False)
    fh, lost, ring = _star_frame(instrume=instrume, filt=filt,
                                 detector=detector)
    n = lost.shape[0]

    def _anchor(data, dq, zeroframe, **kw):
        return data, lost.copy(), ring.copy(), None

    areas = []

    def _buffer(area, **kw):
        areas.append(area)
        return _REAL_BUFFER(area, **kw)

    monkeypatch.setattr(SSF, 'zeroframe_fit_anchor', _anchor)
    monkeypatch.setattr(SSF, 'compute_adaptive_mask_buffer', _buffer)
    monkeypatch.setattr(SSF, 'get_psf',
                        lambda header, **kw: _EvalPRF(fwhm=FWHM))
    monkeypatch.setattr(SSF.stpsf, 'NIRCam', lambda *a, **kw: object())
    monkeypatch.setattr(SSF.stpsf, 'MIRI', lambda *a, **kw: object())
    tab = SSF.get_saturated_stars(
        fh, zeroframe=np.ones((n, n)) if anchor else None, plot=False)
    return tab, areas, int((lost | ring).sum()), int(lost.sum())


def _raw(tab):
    return (float(tab['flux_fit_raw'][0]) if 'flux_fit_raw' in tab.colnames
            else float(tab['flux_fit'][0]))


def test_switch_shrinks_the_masked_radius_on_an_anchor_frame(monkeypatch):
    """Off: the 9 px deep core is dilated by the buffer of the 249 px
    component (4 px).  On: by the 2 px floor, so the masked radius shrinks
    and more pixels enter the fit.  The PSF is exact, so both read the
    injected flux.  The buffer is sized once, for the one source."""
    off, areas_off, n_comp, n_core = _fit(monkeypatch, on=False)
    on, areas_on, _, _ = _fit(monkeypatch, on=True)
    assert areas_off == [n_comp] and areas_on == [n_core]
    assert len(off) == len(on) == 1
    assert float(on['wingcal_rmask'][0]) < float(off['wingcal_rmask'][0])
    assert int(on['n_pixels_fit'][0]) > int(off['n_pixels_fit'][0])
    for tab in (off, on):
        assert _raw(tab) == pytest.approx(FLUX, rel=0.02)


def test_switch_changes_nothing_without_the_anchor(monkeypatch):
    """No ZEROFRAME: the fit masks the whole component, whose area sizes the
    buffer either way.  (Here the whole r < 9 px blob is masked, so the fit
    rejects the star; the buffer input is what the switch could change.)"""
    off, areas_off, n_comp, _ = _fit(monkeypatch, on=False, anchor=False)
    on, areas_on, _, _ = _fit(monkeypatch, on=True, anchor=False)
    assert areas_off == areas_on == [n_comp]
    assert (off is None) == (on is None)


def test_switch_leaves_miri_alone(monkeypatch):
    """MIRI has its own wider buffer, sized from the component, also where
    the anchor runs."""
    kw = dict(instrume='MIRI', filt='F770W', detector='MIRIMAGE')
    off, areas_off, n_comp, _ = _fit(monkeypatch, on=False, **kw)
    on, areas_on, _, _ = _fit(monkeypatch, on=True, **kw)
    assert areas_off == areas_on == [n_comp]
    assert (off is None) == (on is None)


def test_background_annulus_stays_sized_from_the_component(monkeypatch):
    """The switch moves the mask buffer only: the background annulus keeps
    the component area, so the sky estimate stays clear of the PSF wings of
    the whole saturated blob."""
    bkg_areas = []

    def _bkg(area, **kw):
        bkg_areas.append(area)
        return _REAL_BKG(area, **kw)

    monkeypatch.setattr(SSF, 'compute_adaptive_bkg_annulus', _bkg)
    on, areas_on, n_comp, n_core = _fit(monkeypatch, on=True)
    assert len(on) == 1
    assert areas_on == [n_core]
    assert bkg_areas == [n_comp]


def _two_star_frame(n=260):
    """Two stars with different deep cores: A at (70, 70), core r < 3.2 px
    and SATURATED ring to 12 px; B at (190, 190), core r < 1.5 px and ring to
    7 px.  Returns the frame, the deep core, the ring and both core sizes."""
    yy, xx = np.mgrid[0:n, 0:n]
    model = _EvalPRF(fwhm=FWHM)
    stars = [(70.0, 70.0, 3.2, 12.0, 2.0e6), (190.0, 190.0, 1.5, 7.0, 1.0e6)]
    sci = np.ones((n, n))
    dq = np.zeros((n, n), dtype=np.uint32)
    lost = np.zeros((n, n), bool)
    ring = np.zeros((n, n), bool)
    cores = []
    for (x0, y0, r_core, r_ring, flux) in stars:
        rr = np.hypot(xx - x0, yy - y0)
        sci += model.evaluate(xx, yy, flux, x0, y0)
        lost |= rr < r_core
        ring |= (rr >= r_core) & (rr < r_ring)
        cores.append(int((rr < r_core).sum()))
    dq[lost] = SAT | DNU
    dq[ring] = SAT
    sci[lost] = np.nan
    err = np.where(lost, np.nan, np.sqrt(0.01 + 1e-4 * np.abs(sci)))
    var = np.where(lost, np.nan, err ** 2)
    wcs_hdr = fits.Header({'CTYPE1': 'RA---TAN', 'CTYPE2': 'DEC--TAN',
                           'CRPIX1': 130, 'CRPIX2': 130, 'CRVAL1': 150.0,
                           'CRVAL2': 2.0, 'CDELT1': -1.7e-5, 'CDELT2': 1.7e-5,
                           'BUNIT': 'MJy/sr'})
    fh = fits.HDUList([
        fits.PrimaryHDU(header=fits.Header({
            'TELESCOP': 'JWST', 'INSTRUME': 'NIRCAM', 'FILTER': 'F150W',
            'PUPIL': 'CLEAR', 'DETECTOR': 'NRCB1', 'MODULE': 'B',
            'CHANNEL': 'SHORT'})),
        fits.ImageHDU(sci, header=wcs_hdr, name='SCI'),
        fits.ImageHDU(err, name='ERR'),
        fits.ImageHDU(dq, name='DQ'),
        fits.ImageHDU(var, name='VAR_POISSON')])
    return fh, lost, ring, cores


def test_each_source_gets_the_area_of_its_own_core(monkeypatch):
    """Two saturated components in one frame: each source's buffer is sized
    from its own deep-core pixels (its label in its slice), not from the
    other source's."""
    monkeypatch.setenv(ENV, '1')
    fh, lost, ring, cores = _two_star_frame()
    assert cores[0] != cores[1]
    n = lost.shape[0]
    areas = []

    def _buffer(area, **kw):
        areas.append(area)
        return _REAL_BUFFER(area, **kw)

    monkeypatch.setattr(SSF, 'zeroframe_fit_anchor',
                        lambda data, dq, zeroframe, **kw:
                        (data, lost.copy(), ring.copy(), None))
    monkeypatch.setattr(SSF, 'compute_adaptive_mask_buffer', _buffer)
    monkeypatch.setattr(SSF, 'get_psf',
                        lambda header, **kw: _EvalPRF(fwhm=FWHM))
    monkeypatch.setattr(SSF.stpsf, 'NIRCam', lambda *a, **kw: object())
    monkeypatch.setattr(SSF.stpsf, 'MIRI', lambda *a, **kw: object())
    SSF.get_saturated_stars(fh, zeroframe=np.ones((n, n)), plot=False)
    assert sorted(areas) == sorted(cores)
