"""The opt-in satstar footprint mask of the merged-catalog residual i2d (env
``MERGEDCAT_FOOTPRINT_MASK_KFAC``, off by default, applied to the m7 pass unless
``MERGEDCAT_FOOTPRINT_MASK_PASSES`` says otherwise): the switch, the pass scope,
the disk geometry, the ring-zone extension of the disks of the brightest rows
(``MERGEDCAT_FOOTPRINT_MASK_RING_FLUX_MIN`` and ``..._RING_RADIUS_PX``) and its second
tier for the fainter rows (``..._RING2_FLUX_MIN`` and ``..._RING2_RADIUS_PX``), the catalog
reader, the gate-rejected fits that ``MERGEDCAT_FOOTPRINT_MASK_REJECTED`` adds to the
disks, the dilated DQ_SATURATED footprint of the resampled frames
(``MERGEDCAT_FOOTPRINT_MASK_DQSAT_PX`` and ``..._DQSAT_MIN_PX``), the guard band along the
edge of the data footprint (``MERGEDCAT_FOOTPRINT_MASK_EDGE_PX``), the discs around the
gate-rejected stars that nothing models (``MERGEDCAT_FOOTPRINT_MASK_UNFIT_REJECTED``), and
the hand-over from ``build_mergedcat_residuals``."""
import math
import os

import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from scipy import ndimage

import jwst_gc_pipeline.photometry.crowdsource_catalogs_long as L
from jwst_gc_pipeline.frame_wcs import GwcsReadError
from jwst_gc_pipeline.photometry import merge_catalogs
from jwst_gc_pipeline.photometry import residual_footprint_mask as fm
from jwst_gc_pipeline.photometry import satstar_snowball_veto as snowball
from jwst_gc_pipeline.photometry.satstar_phase_selection import (
    normalise_frame_variants, satstar_frame_variant)
from jwst_gc_pipeline.photometry.tests.test_mergedcat_render_procs import _setup
from jwst_gc_pipeline.photometry.tests.test_mergedcat_satstar_cover import (
    E2E_FIELD, E2E_FWHM_PIX, E2E_ITER, E2E_PID, _e2e_grid, _e2e_options,
)
import jwst_gc_pipeline.reduction.filtering as filtering

pytestmark = [
    pytest.mark.filterwarnings(
        'ignore::jwst_gc_pipeline.frame_wcs.MissingGwcsWarning'),
    pytest.mark.filterwarnings(
        'ignore:This process .* is multi-threaded:DeprecationWarning'),
]

SCALE = 0.063                       # arcsec per pixel of the test i2d: the F480M native scale
SHAPE = (60, 80)
FRAME_SHAPE = (40, 50)              # rows, columns of a test detector frame


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    monkeypatch.delenv(fm.ENV_KFAC, raising=False)
    monkeypatch.delenv(fm.ENV_MARGIN, raising=False)
    monkeypatch.delenv(fm.ENV_PASSES, raising=False)
    monkeypatch.delenv(fm.ENV_RING_FLUX_MIN, raising=False)
    monkeypatch.delenv(fm.ENV_RING_RADIUS_PX, raising=False)
    monkeypatch.delenv(fm.ENV_RING2_FLUX_MIN, raising=False)
    monkeypatch.delenv(fm.ENV_RING2_RADIUS_PX, raising=False)
    monkeypatch.delenv(fm.ENV_REJECTED, raising=False)
    monkeypatch.delenv(fm.ENV_DQSAT_PX, raising=False)
    monkeypatch.delenv(fm.ENV_DQSAT_MIN_PX, raising=False)
    monkeypatch.delenv(fm.ENV_EDGE_PX, raising=False)
    monkeypatch.delenv(fm.ENV_UNFIT, raising=False)
    monkeypatch.delenv(fm.ENV_UNFIT_RADIUS, raising=False)
    monkeypatch.delenv(fm.ENV_UNFIT_FLUX_MIN, raising=False)
    monkeypatch.delenv(snowball.ENV_FRAC, raising=False)


def _i2d_wcs(scale=SCALE):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [266.5, -28.9]
    w.wcs.crpix = [40.5, 30.5]
    w.wcs.cdelt = [-scale / 3600.0, scale / 3600.0]
    return w


def _write_i2d(path, data=None, wcs=None):
    wcs = wcs or _i2d_wcs()
    data = np.ones(SHAPE, 'float32') if data is None else data
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(np.asarray(data, 'float32'), header=wcs.to_header(),
                                name='SCI')]).writeto(path)


def _satstars(wcs, xy, area, flux=None):
    sky = wcs.pixel_to_world(np.array([p[0] for p in xy], float),
                             np.array([p[1] for p in xy], float))
    tbl = Table({'skycoord_fit': sky, 'sat_area': np.asarray(area, float)})
    if flux is not None:
        tbl['flux_fit'] = np.asarray(flux, float)
    return tbl


def _disk(x, y, radius):
    yy, xx = np.mgrid[0:SHAPE[0], 0:SHAPE[1]]
    return np.hypot(xx - x, yy - y) <= radius


def _frame_wcs(dx=0.0, dy=0.0):
    """WCS of a test frame: its pixel (x, y) is the pixel (x + dx, y + dy) of the test i2d."""
    w = _i2d_wcs()
    w.wcs.crpix = [40.5 - dx, 30.5 - dy]
    return w


def _frame_dq(blocks):
    """DQ image of a test frame with a ``bits`` block at each ``(x0, y0, width, height, bits)``."""
    dq = np.zeros(FRAME_SHAPE, 'uint32')
    for x0, y0, width, height, bits in blocks:
        dq[y0:y0 + height, x0:x0 + width] |= bits
    return dq


def _write_frame(path, dq, shift=(0.0, 0.0)):
    """A per-frame product: SCI with the WCS of ``_frame_wcs(*shift)`` and, unless ``dq`` is
    None, a DQ extension."""
    hdus = [fits.PrimaryHDU(),
            fits.ImageHDU(np.zeros(FRAME_SHAPE, 'float32'),
                          header=_frame_wcs(*shift).to_header(), name='SCI')]
    if dq is not None:
        hdus.append(fits.ImageHDU(dq, name='DQ'))
    fits.HDUList(hdus).writeto(path)


def _mosaic_flags(blocks):
    """Boolean mosaic image with a True block at each ``(x0, y0, width, height)``."""
    flagged = np.zeros(SHAPE, bool)
    for x0, y0, width, height in blocks:
        flagged[y0:y0 + height, x0:x0 + width] = True
    return flagged


# --- the switch ---------------------------------------------------------------------

def test_off_by_default_and_the_margin_is_not_read(monkeypatch):
    assert fm.mask_params() == (0.0, fm.DEFAULT_MARGIN_PX) == (0.0, 2.0)
    monkeypatch.setenv(fm.ENV_KFAC, '  ')
    assert fm.mask_params()[0] == 0.0
    monkeypatch.setenv(fm.ENV_KFAC, '0')
    monkeypatch.setenv(fm.ENV_MARGIN, 'not a number')
    assert fm.mask_params() == (0.0, 2.0)


@pytest.mark.parametrize('kfac, margin, expected', [
    ('1', None, (1.0, 2.0)),
    ('1.5', '3', (1.5, 3.0)),
    ('0.5', '0', (0.5, 0.0)),
])
def test_switch_values(monkeypatch, kfac, margin, expected):
    monkeypatch.setenv(fm.ENV_KFAC, kfac)
    if margin is not None:
        monkeypatch.setenv(fm.ENV_MARGIN, margin)
    assert fm.mask_params() == expected


@pytest.mark.parametrize('name, value', [
    (fm.ENV_KFAC, 'abc'), (fm.ENV_KFAC, '-1'), (fm.ENV_KFAC, 'nan'),
    (fm.ENV_KFAC, 'inf'), (fm.ENV_MARGIN, 'abc'), (fm.ENV_MARGIN, '-0.5'),
])
def test_switch_typo_raises_naming_the_variable(monkeypatch, name, value):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(name, value)
    with pytest.raises(ValueError, match=name):
        fm.mask_params()


def test_a_plain_kfac_applies_to_every_band(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, '4')
    assert fm.kfac_values() == 4.0
    assert fm.mask_params('F212N') == fm.mask_params('F480M') == fm.mask_params() == (4.0, 2.0)


def test_per_band_kfac_pairs_set_the_bands_they_name(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, ' F212N=4, f480m=3 ')
    assert fm.kfac_values() == {'F212N': 4.0, 'F480M': 3.0}
    assert fm.mask_params('F212N') == (4.0, 2.0)
    assert fm.mask_params('f480m') == (3.0, 2.0)
    # a band no pair names is off, and its margin is not read
    monkeypatch.setenv(fm.ENV_MARGIN, 'not a number')
    assert fm.mask_params('F405N') == (0.0, 2.0)


def test_per_band_kfac_without_a_band_is_the_largest_value(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, 'F212N=0,F480M=3')
    assert fm.mask_params() == (3.0, 2.0)
    assert fm.mask_params('F212N') == (0.0, 2.0)
    monkeypatch.setenv(fm.ENV_KFAC, 'F212N=0,F480M=0')
    assert fm.mask_params() == (0.0, 2.0)


def test_per_band_kfac_turns_the_other_settings_on_when_any_band_is_on(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, 'F480M=3')
    monkeypatch.setenv(fm.ENV_EDGE_PX, '8')
    monkeypatch.setenv(fm.ENV_DQSAT_PX, '4')
    assert fm.edge_params() == 8.0
    assert fm.dqsat_params() == (4.0, fm.DEFAULT_DQSAT_MIN_PX)


@pytest.mark.parametrize('value', [
    'F212N', 'F212N=', '=4', 'F212N=4,4', '4,F480M=3', 'F212N=4,F212N=3', 'F212N=-1',
    'F212N=nan', 'F212N=abc', 'F212N=4=3', 'F2 12N=4',
])
def test_per_band_kfac_typo_raises_naming_the_variable(monkeypatch, value):
    monkeypatch.setenv(fm.ENV_KFAC, value)
    with pytest.raises(ValueError, match=fm.ENV_KFAC):
        fm.mask_params('F212N')


def test_the_ring_extension_is_off_by_default_and_unread_while_it_is_off(monkeypatch):
    assert fm.ring_params() == (None, 0.0)
    # the mask itself is off: neither ring variable is read
    monkeypatch.setenv(fm.ENV_RING_FLUX_MIN, 'abc')
    monkeypatch.setenv(fm.ENV_RING_RADIUS_PX, '-3')
    assert fm.ring_params() == (None, 0.0)
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    with pytest.raises(ValueError, match=fm.ENV_RING_FLUX_MIN):
        fm.ring_params()
    # a flux of 0 or a blank one is off, and the radius is then not read
    monkeypatch.setenv(fm.ENV_RING_FLUX_MIN, '0')
    assert fm.ring_params() == (None, 0.0)
    monkeypatch.setenv(fm.ENV_RING_FLUX_MIN, '  ')
    assert fm.ring_params() == (None, 0.0)


@pytest.mark.parametrize('flux, radius, expected', [
    ('1e6', '25', (1e6, 25.0)), ('500000', '12.5', (5e5, 12.5)),
])
def test_ring_values(monkeypatch, flux, radius, expected):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_RING_FLUX_MIN, flux)
    monkeypatch.setenv(fm.ENV_RING_RADIUS_PX, radius)
    assert fm.ring_params() == expected


@pytest.mark.parametrize('name, value', [
    (fm.ENV_RING_FLUX_MIN, 'abc'), (fm.ENV_RING_FLUX_MIN, '-1'),
    (fm.ENV_RING_FLUX_MIN, 'nan'), (fm.ENV_RING_FLUX_MIN, 'inf'),
    (fm.ENV_RING_RADIUS_PX, 'abc'), (fm.ENV_RING_RADIUS_PX, '-3'),
    (fm.ENV_RING_RADIUS_PX, 'inf'),
])
def test_ring_typo_raises_naming_the_variable(monkeypatch, name, value):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_RING_FLUX_MIN, '1e6')
    monkeypatch.setenv(fm.ENV_RING_RADIUS_PX, '25')
    monkeypatch.setenv(name, value)
    with pytest.raises(ValueError, match=name):
        fm.ring_params()


@pytest.mark.parametrize('radius', [None, '', '0'])
def test_a_ring_flux_without_a_radius_raises_naming_both_variables(monkeypatch, radius):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_RING_FLUX_MIN, '1e6')
    if radius is not None:
        monkeypatch.setenv(fm.ENV_RING_RADIUS_PX, radius)
    with pytest.raises(ValueError, match=fm.ENV_RING_RADIUS_PX) as err:
        fm.ring_params()
    assert fm.ENV_RING_FLUX_MIN in str(err.value)


def test_the_second_ring_tier_is_off_by_default_and_unread_while_it_is_off(monkeypatch):
    assert fm.ring2_params() == (None, 0.0)
    # the mask itself is off: neither variable of the second tier is read
    monkeypatch.setenv(fm.ENV_RING2_FLUX_MIN, 'abc')
    monkeypatch.setenv(fm.ENV_RING2_RADIUS_PX, '-3')
    assert fm.ring2_params() == (None, 0.0)
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    with pytest.raises(ValueError, match=fm.ENV_RING2_FLUX_MIN):
        fm.ring2_params()
    # a flux of 0 or a blank one is off, and the radius is then not read
    monkeypatch.setenv(fm.ENV_RING2_FLUX_MIN, '0')
    assert fm.ring2_params() == (None, 0.0)
    monkeypatch.setenv(fm.ENV_RING2_FLUX_MIN, '  ')
    assert fm.ring2_params() == (None, 0.0)


@pytest.mark.parametrize('flux, radius, expected', [
    ('3e4', '8', (3e4, 8.0)), ('10000', '10.5', (1e4, 10.5)),
])
def test_ring2_values(monkeypatch, flux, radius, expected):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_RING2_FLUX_MIN, flux)
    monkeypatch.setenv(fm.ENV_RING2_RADIUS_PX, radius)
    assert fm.ring2_params() == expected


@pytest.mark.parametrize('name, value', [
    (fm.ENV_RING2_FLUX_MIN, 'abc'), (fm.ENV_RING2_FLUX_MIN, '-1'),
    (fm.ENV_RING2_FLUX_MIN, 'nan'), (fm.ENV_RING2_FLUX_MIN, 'inf'),
    (fm.ENV_RING2_RADIUS_PX, 'abc'), (fm.ENV_RING2_RADIUS_PX, '-3'),
    (fm.ENV_RING2_RADIUS_PX, 'inf'),
])
def test_ring2_typo_raises_naming_the_variable(monkeypatch, name, value):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_RING2_FLUX_MIN, '3e4')
    monkeypatch.setenv(fm.ENV_RING2_RADIUS_PX, '8')
    monkeypatch.setenv(name, value)
    with pytest.raises(ValueError, match=name):
        fm.ring2_params()


@pytest.mark.parametrize('radius', [None, '', '0'])
def test_a_ring2_flux_without_a_radius_raises_naming_both_variables(monkeypatch, radius):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_RING2_FLUX_MIN, '3e4')
    if radius is not None:
        monkeypatch.setenv(fm.ENV_RING2_RADIUS_PX, radius)
    with pytest.raises(ValueError, match=fm.ENV_RING2_RADIUS_PX) as err:
        fm.ring2_params()
    assert fm.ENV_RING2_FLUX_MIN in str(err.value)


def test_the_two_ring_tiers_are_read_from_their_own_variables(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_RING2_FLUX_MIN, '3e4')
    monkeypatch.setenv(fm.ENV_RING2_RADIUS_PX, '8')
    # the second tier alone: the first one stays off
    assert fm.ring_params() == (None, 0.0)
    assert fm.ring2_params() == (3e4, 8.0)
    monkeypatch.setenv(fm.ENV_RING_FLUX_MIN, '1e6')
    monkeypatch.setenv(fm.ENV_RING_RADIUS_PX, '25')
    assert fm.ring_params() == (1e6, 25.0)
    assert fm.ring2_params() == (3e4, 8.0)
    # a typo in one tier does not stop the other from being read
    monkeypatch.setenv(fm.ENV_RING_FLUX_MIN, 'abc')
    assert fm.ring2_params() == (3e4, 8.0)
    with pytest.raises(ValueError, match=fm.ENV_RING_FLUX_MIN):
        fm.ring_params()


def test_the_mask_is_scoped_to_m7_by_default():
    assert fm.mask_passes() == fm.DEFAULT_PASSES == ('m7',)


@pytest.mark.parametrize('raw, expected', [
    ('m7', ('m7',)), ('m6,m7', ('m6', 'm7')), ('m3 m4  m7', ('m3', 'm4', 'm7')),
    ('M7, M2', ('m7', 'm2')), ('  ', ('m7',)),
])
def test_pass_list_values(monkeypatch, raw, expected):
    monkeypatch.setenv(fm.ENV_PASSES, raw)
    assert fm.mask_passes() == expected


@pytest.mark.parametrize('raw', ['m1', 'm12', 'm8', 'm7,m9', 'final', 'iter7'])
def test_pass_list_typo_raises_naming_the_variable(monkeypatch, raw):
    monkeypatch.setenv(fm.ENV_PASSES, raw)
    with pytest.raises(ValueError, match=fm.ENV_PASSES):
        fm.mask_passes()


def test_applies_to_needs_the_switch_on_and_the_pass_selected(monkeypatch):
    assert not any(fm.applies_to(label) for label in fm.PASS_LABELS)
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    assert [label for label in fm.PASS_LABELS if fm.applies_to(label)] == ['m7']
    assert not fm.applies_to(None) and not fm.applies_to('')
    monkeypatch.setenv(fm.ENV_PASSES, 'm3, m7')
    assert [label for label in fm.PASS_LABELS if fm.applies_to(label)] == ['m3', 'm7']


def test_applies_to_follows_the_per_band_kfac(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, 'F212N=4,F480M=3')
    assert fm.applies_to('m7', 'F212N') and fm.applies_to('m7', 'F480M')
    assert not fm.applies_to('m7', 'F405N')
    assert not fm.applies_to('m6', 'F212N')
    monkeypatch.setenv(fm.ENV_KFAC, 'F212N=0,F480M=3')
    assert not fm.applies_to('m7', 'F212N') and fm.applies_to('m7', 'F480M')


def test_a_stray_pass_list_cannot_break_a_run_with_the_switch_off(monkeypatch):
    monkeypatch.setenv(fm.ENV_PASSES, 'not a pass')
    assert fm.applies_to('m7') is False
    monkeypatch.setenv(fm.ENV_KFAC, '0')
    assert fm.applies_to('m7') is False


def test_native_pixel_scale_follows_the_channel():
    assert fm.native_pixel_scale_arcsec('F212N') == pytest.approx(0.031)
    assert fm.native_pixel_scale_arcsec('F480M', 'NIRCAM') == pytest.approx(0.063)
    assert fm.native_pixel_scale_arcsec('F770W', 'MIRI') == pytest.approx(0.11)


# --- the disks ----------------------------------------------------------------------

def test_mask_disks_blank_exactly_the_pixels_within_the_radius():
    sci = np.ones(SHAPE, 'float32')
    n = fm.mask_disks(sci, [30.0, 55.3], [25.0, 40.6], [4.78, 3.2])
    expected = _disk(30.0, 25.0, 4.78) | _disk(55.3, 40.6, 3.2)
    assert np.array_equal(np.isnan(sci), expected)
    assert n == int(expected.sum())
    assert np.all(sci[~expected] == 1.0)


def test_mask_disks_clip_at_the_edge_and_count_only_finite_pixels():
    sci = np.ones(SHAPE, 'float32')
    sci[2, 3] = np.nan                                  # already blank: not counted again
    n = fm.mask_disks(sci, [0.0], [0.0], [5.0])
    expected = _disk(0.0, 0.0, 5.0)
    assert expected[2, 3]                               # inside the disk, so it was blank twice
    assert np.array_equal(np.isnan(sci), expected)
    assert n == int(expected.sum()) - 1


def test_mask_disks_skip_rows_without_a_finite_position_or_radius_or_on_the_image():
    sci = np.ones(SHAPE, 'float32')
    n = fm.mask_disks(sci, [np.nan, 10.0, 10.0, 500.0], [10.0, np.inf, 10.0, 10.0],
                      [3.0, 3.0, np.nan, 3.0])
    assert n == 0
    assert np.all(sci == 1.0)


# --- the i2d ------------------------------------------------------------------------

def test_residual_i2d_radius_is_the_saturated_area_radius_times_kfac_plus_margin(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    data = np.arange(np.prod(SHAPE), dtype='float32').reshape(SHAPE)
    _write_i2d(path, data)
    stars = _satstars(_i2d_wcs(), [(30.0, 25.0), (55.3, 40.6)], [20.0, 45.0])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.5, margin_px=1.0)
    r = [1.5 * math.sqrt(a / math.pi) + 1.0 for a in (20.0, 45.0)]
    expected = _disk(30.0, 25.0, r[0]) | _disk(55.3, 40.6, r[1])
    with fits.open(path) as h:
        sci = h['SCI'].data
        assert np.array_equal(np.isnan(sci), expected)
        assert np.array_equal(sci[~expected], data[~expected])
        assert [h['SCI'].header[k] for k in ('FPMASKK', 'FPMASKM', 'FPMASKN')] == [1.5, 1.0, 2]
    assert out['rows'] == 2
    assert out['pixels'] == int(expected.sum())
    assert out['finite'] == data.size
    assert out['scale'] == pytest.approx(SCALE)
    assert out['radius_max'] == pytest.approx(max(r))
    assert out['radius_p50'] == pytest.approx(np.median(r))


def test_residual_i2d_radius_is_in_mosaic_pixels_not_native_ones(tmp_path):
    # the mosaic pixel is half the F480M native pixel, so every native pixel of the
    # footprint radius is two mosaic pixels
    path = str(tmp_path / 'resid_i2d.fits')
    wcs = _i2d_wcs(SCALE / 2.0)
    _write_i2d(path, wcs=wcs)
    stars = _satstars(wcs, [(40.0, 30.0)], [20.0])
    fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0)
    expected = _disk(40.0, 30.0, 2.0 * math.sqrt(20.0 / math.pi) + 2.0)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)


def test_residual_i2d_rows_without_a_positive_saturated_area_have_no_footprint(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(10.0, 10.0), (20.0, 20.0), (30.0, 30.0), (40.0, 40.0)],
                      [0.0, np.nan, -3.0, 12.0])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0)
    assert out['rows'] == 1
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              _disk(40.0, 40.0, math.sqrt(12.0 / math.pi) + 2.0))


def test_residual_i2d_with_no_footprint_row_is_unchanged_but_records_the_setting(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(10.0, 10.0)], [0.0])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0)
    assert out['rows'] == 0 and out['pixels'] == 0
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert h['SCI'].header['FPMASKN'] == 0


# --- the ring-zone extension of the i2d mask ---------------------------------------------

def test_residual_i2d_ring_extension_widens_the_disks_of_the_bright_rows(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(20.0, 20.0), (55.0, 40.0), (40.0, 10.0)],
                      [20.0, 20.0, 20.0], flux=[2e6, 1e6, 9.9e5])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring_flux_min=1e6, ring_radius_px=9.3)
    small = math.sqrt(20.0 / math.pi) + 2.0
    # the flux of the second row is exactly the minimum: included; the third is below it
    expected = _disk(20.0, 20.0, 9.3) | _disk(55.0, 40.0, 9.3) | _disk(40.0, 10.0, small)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert [hdr[k] for k in ('FPMASKN', 'FPRINGF', 'FPRINGR', 'FPRINGN')] == [3, 1e6, 9.3, 2]
    assert out['rows'] == 3 and out['ring_rows'] == 2
    assert out['pixels'] == int(expected.sum())
    assert out['radius_max'] == pytest.approx(9.3)


def test_residual_i2d_ring_extension_never_shrinks_a_larger_footprint_disk(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(40.0, 30.0)], [400.0], flux=[3e6])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring_flux_min=1e6, ring_radius_px=6.0)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              _disk(40.0, 30.0, math.sqrt(400.0 / math.pi) + 2.0))
    assert out['ring_rows'] == 1       # counted: at or above the flux, widened or not


def test_residual_i2d_ring_extension_skips_rows_without_a_footprint_or_a_finite_flux(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(15.0, 15.0), (40.0, 30.0), (65.0, 45.0)],
                      [0.0, 12.0, 12.0], flux=[5e6, np.nan, 5e6])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring_flux_min=1e6, ring_radius_px=8.3)
    expected = (_disk(40.0, 30.0, math.sqrt(12.0 / math.pi) + 2.0)
                | _disk(65.0, 45.0, 8.3))
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
    assert out['rows'] == 2 and out['ring_rows'] == 1


def test_residual_i2d_ring_radius_is_in_mosaic_pixels_not_native_ones(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    wcs = _i2d_wcs(SCALE / 2.0)
    _write_i2d(path, wcs=wcs)
    stars = _satstars(wcs, [(40.0, 30.0)], [20.0], flux=[2e6])
    fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                         ring_flux_min=1e6, ring_radius_px=10.3)
    # the footprint radius there is 2 * 2.52 + 2 = 7.05 mosaic pixels
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), _disk(40.0, 30.0, 10.3))


def test_residual_i2d_without_the_ring_extension_records_no_ring_setting(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(40.0, 30.0)], [20.0], flux=[5e7])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0)
    assert out['ring_rows'] == 0
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              _disk(40.0, 30.0, math.sqrt(20.0 / math.pi) + 2.0))
        assert not [k for k in h['SCI'].header if k.startswith('FPRING')]


def test_residual_i2d_ring_extension_needs_the_flux_column_and_leaves_the_file_alone(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(40.0, 30.0)], [20.0])
    with pytest.raises(fm.FootprintMaskUnavailable, match='flux_fit'):
        fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                             ring_flux_min=1e6, ring_radius_px=9.0)
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPMASKK' not in h['SCI'].header


# --- the second ring-zone tier of the i2d mask -------------------------------------------

def test_residual_i2d_second_ring_tier_widens_the_disks_of_the_fainter_rows(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(20.0, 20.0), (55.0, 40.0), (40.0, 10.0), (65.0, 15.0)],
                      [20.0] * 4, flux=[2e6, 5e4, 3e4, 2.9e4])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring_flux_min=1e6, ring_radius_px=9.3,
                               ring2_flux_min=3e4, ring2_radius_px=6.3)
    small = math.sqrt(20.0 / math.pi) + 2.0
    # the flux of the third row is exactly the minimum of the second tier: included; the
    # fourth is below it
    expected = (_disk(20.0, 20.0, 9.3) | _disk(55.0, 40.0, 6.3) | _disk(40.0, 10.0, 6.3)
                | _disk(65.0, 15.0, small))
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert [hdr[k] for k in ('FPMASKN', 'FPRINGN', 'FPRNG2F', 'FPRNG2R', 'FPRNG2N')] \
            == [4, 1, 3e4, 6.3, 3]
    # the second tier counts every row at or above its flux, the brightest one included
    assert out['rows'] == 4 and out['ring_rows'] == 1 and out['ring2_rows'] == 3
    assert out['pixels'] == int(expected.sum())
    assert out['radius_max'] == pytest.approx(9.3)


def test_residual_i2d_a_row_takes_the_largest_radius_of_the_tiers_it_reaches(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(40.0, 30.0)], [20.0], flux=[2e6])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring_flux_min=1e6, ring_radius_px=9.3,
                               ring2_flux_min=3e4, ring2_radius_px=11.3)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), _disk(40.0, 30.0, 11.3))
    assert out['ring_rows'] == 1 and out['ring2_rows'] == 1


def test_residual_i2d_second_ring_tier_never_shrinks_a_larger_footprint_disk(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(40.0, 30.0)], [400.0], flux=[3e5])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring2_flux_min=3e4, ring2_radius_px=6.0)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              _disk(40.0, 30.0, math.sqrt(400.0 / math.pi) + 2.0))
    assert out['ring2_rows'] == 1       # counted: at or above the flux, widened or not


def test_residual_i2d_second_ring_tier_alone_skips_rows_without_a_footprint_or_a_finite_flux(
        tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(15.0, 15.0), (40.0, 30.0), (65.0, 45.0)],
                      [0.0, 12.0, 12.0], flux=[5e6, np.nan, 5e4])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring2_flux_min=3e4, ring2_radius_px=8.3)
    expected = (_disk(40.0, 30.0, math.sqrt(12.0 / math.pi) + 2.0)
                | _disk(65.0, 45.0, 8.3))
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert not [k for k in hdr if k.startswith('FPRING')]
        assert [hdr[k] for k in ('FPRNG2F', 'FPRNG2R', 'FPRNG2N')] == [3e4, 8.3, 1]
    assert out['rows'] == 2 and out['ring_rows'] == 0 and out['ring2_rows'] == 1


def test_residual_i2d_without_the_second_ring_tier_records_no_tier_2_setting(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(40.0, 30.0)], [20.0], flux=[5e7])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring_flux_min=1e6, ring_radius_px=9.3)
    assert out['ring_rows'] == 1 and out['ring2_rows'] == 0
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), _disk(40.0, 30.0, 9.3))
        assert 'FPRINGN' in h['SCI'].header
        assert not [k for k in h['SCI'].header if k.startswith('FPRNG2')]


def test_residual_i2d_second_ring_tier_needs_the_flux_column_and_leaves_the_file_alone(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(40.0, 30.0)], [20.0])
    with pytest.raises(fm.FootprintMaskUnavailable, match='flux_fit') as err:
        fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                             ring2_flux_min=3e4, ring2_radius_px=9.0)
    assert fm.ENV_RING2_FLUX_MIN in str(err.value)
    assert fm.ENV_RING_FLUX_MIN not in str(err.value)
    with pytest.raises(fm.FootprintMaskUnavailable, match='flux_fit') as both:
        fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                             ring_flux_min=1e6, ring_radius_px=9.0,
                             ring2_flux_min=3e4, ring2_radius_px=9.0)
    assert fm.ENV_RING_FLUX_MIN in str(both.value) and fm.ENV_RING2_FLUX_MIN in str(both.value)
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPMASKK' not in h['SCI'].header


def test_residual_i2d_second_ring_tier_widens_the_rejected_rows_too(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    wcs = _i2d_wcs()
    stars = _satstars(wcs, [(20.0, 20.0)], [20.0], flux=[2e5])
    rejected = _satstars(wcs, [(55.0, 40.0), (40.0, 10.0)], [20.0, 20.0], flux=[5e4, 2e4])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring2_flux_min=3e4, ring2_radius_px=8.3, rejected=rejected)
    small = math.sqrt(20.0 / math.pi) + 2.0
    expected = _disk(20.0, 20.0, 8.3) | _disk(55.0, 40.0, 8.3) | _disk(40.0, 10.0, small)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert [hdr[k] for k in ('FPMASKN', 'FPREJN', 'FPRNG2N')] == [1, 2, 2]
    assert out['rows'] == 1 and out['rejected_rows'] == 2
    assert out['ring_rows'] == 0 and out['ring2_rows'] == 2


def test_residual_i2d_second_ring_tier_needs_the_flux_column_of_the_rejected_rows_too(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    wcs = _i2d_wcs()
    stars = _satstars(wcs, [(40.0, 30.0)], [20.0], flux=[1e6])
    rejected = _satstars(wcs, [(20.0, 20.0)], [20.0])
    with pytest.raises(fm.FootprintMaskUnavailable,
                       match='rejected satstar catalog has no flux_fit'):
        fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                             ring2_flux_min=3e4, ring2_radius_px=9.0, rejected=rejected)
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPMASKK' not in h['SCI'].header


# --- the catalog ---------------------------------------------------------------------

PID, FIELD = '10678', '105'


def _cache_path(basepath, filtername='F212N'):
    return merge_catalogs.consolidated_satstar_cache_path(
        basepath, filtername, merge_catalogs.satstar_obs_scope(PID, FIELD))


def _write_cache(basepath, tbl, filtername='F212N'):
    path = _cache_path(basepath, filtername)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tbl.write(path)
    return path


def test_read_satstars_returns_the_consolidated_cache_of_the_observation(tmp_path):
    stars = _satstars(_i2d_wcs(), [(30.0, 25.0), (50.0, 40.0)], [20.0, 30.0])
    stars['flux_fit'] = [1.0e6, 2.0e6]
    _write_cache(str(tmp_path), stars)
    got = fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD)
    assert len(got) == 2
    assert np.allclose(got['sat_area'], [20.0, 30.0])
    assert got['skycoord_fit'].separation(stars['skycoord_fit']).arcsec.max() < 1e-6


def test_read_satstars_without_a_cache_names_the_path(tmp_path):
    with pytest.raises(fm.FootprintMaskUnavailable, match='consolidated_satstar_catalog'):
        fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD)


@pytest.mark.parametrize('drop', ['sat_area', 'skycoord_fit'])
def test_read_satstars_without_the_footprint_columns_names_the_column(tmp_path, drop):
    stars = _satstars(_i2d_wcs(), [(30.0, 25.0)], [20.0])
    stars.remove_column(drop)
    stars['flux_fit'] = [1.0e6]
    _write_cache(str(tmp_path), stars)
    with pytest.raises(fm.FootprintMaskUnavailable, match=drop):
        fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD)


def test_read_satstars_leaves_the_primary_catalog_to_the_merge(tmp_path, monkeypatch):
    # a stale consolidated cache beside a primary catalog is not what the merge read
    _write_cache(str(tmp_path), _satstars(_i2d_wcs(), [(30.0, 25.0)], [20.0]))
    monkeypatch.setattr(merge_catalogs, '_obs_filters_for', lambda t: {'10678': ['f212n']})
    monkeypatch.setattr(merge_catalogs, '_primary_satstar_catalog_path',
                        lambda *a, **k: '/x/primary_satstar_catalog.fits')
    with pytest.raises(fm.FootprintMaskUnavailable, match='primary_satstar_catalog'):
        fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD, target='gc-treasury')


def test_read_satstars_for_a_target_with_no_primary_reads_the_cache(tmp_path, monkeypatch):
    _write_cache(str(tmp_path), _satstars(_i2d_wcs(), [(30.0, 25.0)], [20.0]))
    monkeypatch.setattr(merge_catalogs, '_obs_filters_for', lambda t: {'10678': ['f212n']})
    monkeypatch.setattr(merge_catalogs, '_primary_satstar_catalog_path',
                        lambda *a, **k: None)
    assert len(fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD, target='gc-treasury')) == 1


def test_read_satstars_for_an_unregistered_target_does_not_look_for_a_primary(tmp_path,
                                                                             monkeypatch):
    _write_cache(str(tmp_path), _satstars(_i2d_wcs(), [(30.0, 25.0)], [20.0]))

    def _never(*a, **k):
        raise AssertionError('the primary-catalog lookup is for registered targets only')

    monkeypatch.setattr(merge_catalogs, '_primary_satstar_catalog_path', _never)
    assert len(fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD, target='e2e')) == 1


def test_read_satstars_reads_the_flux_column_only_for_the_ring_extension(tmp_path):
    stars = _satstars(_i2d_wcs(), [(30.0, 25.0)], [20.0])
    _write_cache(str(tmp_path), stars)
    assert len(fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD)) == 1
    with pytest.raises(fm.FootprintMaskUnavailable, match='flux_fit'):
        fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD, need_flux=True)


# --- build_mergedcat_residuals -> the mask -----------------------------------------------

def _build(root, monkeypatch, capsys, env=None, cache=True, written=None,
           iteration_label=E2E_ITER, flux=None, rejected=None, frame_dq=None,
           i2d_data=None):
    """Run build_mergedcat_residuals on the render-procs fixture with ``_resample_to_i2d``
    writing a real i2d, optionally with the footprint mask on and a consolidated
    satstar cache beside it (with a ``flux_fit`` column when ``flux`` is given).
    ``written`` collects the per-frame files the residual writer was given.
    ``iteration_label`` is the pass the residual is built for.  ``rejected`` is a
    table written as the ``iteration_label`` rejected-satstar file of the first
    frame.  ``frame_dq`` is a list with one ``(dq, shift)`` per frame in render order: the
    residual writer then writes a real per-frame file (``_write_frame``) with that DQ
    (None for no DQ extension) and the WCS of ``_frame_wcs(*shift)``; a frame beyond the list
    gets an all-zero DQ and no shift.  ``i2d_data`` is the image the resample writes (ones
    by default).
    Returns (residual i2d path, captured stdout)."""
    for var in ('MERGEDCAT_SATSTAR_COVER', 'MERGEDCAT_SATSTAR_COVER_RADIUS_FWHM',
                'MERGE_RENDER_PSF_SHAPE', 'MERGE_RENDER_FWHM_MULT',
                'MERGE_SATSTAR_RENDER_CAP', 'GC_INSTRUMENT_OVERRIDE'):
        monkeypatch.delenv(var, raising=False)
    for name, value in (env or {}).items():
        monkeypatch.setenv(name, value)
    root.mkdir()
    frames, merged = _setup(root, iteration_label)
    if cache:
        path = merge_catalogs.consolidated_satstar_cache_path(
            str(root), 'F480M', merge_catalogs.satstar_obs_scope(E2E_PID, E2E_FIELD))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        _satstars(_i2d_wcs(), [(30.0, 25.0), (55.3, 40.6)], [20.0, 45.0],
                  flux=flux).write(path)
    if rejected is not None:
        rejected.write(frames[0].replace('.fits', f'_{iteration_label}_satstar_rejected.fits'))
    written = [] if written is None else written

    def _resample(files, pdir, name, **kw):
        out = os.path.join(pdir, f'{name}_i2d.fits')
        _write_i2d(out, i2d_data)
        return out

    monkeypatch.setattr(L.psf_preflight, 'preflight_psf_data', lambda *a, **k: None)
    monkeypatch.setattr(L, 'get_psf_model', lambda *a, module=None, **k: (_e2e_grid(), None))
    monkeypatch.setattr(filtering, 'get_fwhm', lambda hdr, *a, **k: (0.164, E2E_FWHM_PIX))
    n_residuals = [0]

    def _save(input_filename, output_filename, data, **kw):
        written.append(output_filename)
        if frame_dq is not None and output_filename.endswith('_mergedcat_residual.fits'):
            k = n_residuals[0]
            n_residuals[0] += 1
            dq, shift = (frame_dq[k] if k < len(frame_dq)
                         else (np.zeros(FRAME_SHAPE, 'uint32'), (0.0, 0.0)))
            _write_frame(output_filename, dq, shift)

    monkeypatch.setattr(L, 'save_residual_datamodel', _save)
    monkeypatch.setattr(L, '_resample_to_i2d', _resample)
    outpaths = L.build_mergedcat_residuals(
        str(root), str(root), merged, 'F480M', E2E_PID, E2E_FIELD, 'merged',
        _e2e_options(), frames, iteration_label, ['basic'], satstar_label=None,
        write_model_i2d=False)
    return outpaths['basic'], capsys.readouterr().out


def test_switch_off_leaves_the_residual_i2d_alone(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'a', monkeypatch, capsys)
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPMASKK' not in h['SCI'].header
    assert 'footprint mask' not in out and 'resid i2d footprint' not in out


def test_switch_on_blanks_the_footprints_of_the_consolidated_satstars(tmp_path, monkeypatch,
                                                                       capsys):
    path, out = _build(tmp_path / 'b', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1'})
    r = [1.5 * math.sqrt(a / math.pi) + 1.0 for a in (20.0, 45.0)]
    expected = _disk(30.0, 25.0, r[0]) | _disk(55.3, 40.6, r[1])
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPMASKN'] == 2
    assert f"NaN'd {int(expected.sum())} px" in out
    assert 'around 2 satstar rows' in out


def test_switch_on_without_a_cache_warns_and_keeps_the_image(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'c', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1'}, cache=False)
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
    assert 'WARNING mergedcat: resid i2d footprint mask skipped' in out


def test_a_typo_in_the_switch_fails_before_any_residual_is_rendered(tmp_path, monkeypatch,
                                                                    capsys):
    written = []
    with pytest.raises(ValueError, match=fm.ENV_KFAC):
        _build(tmp_path / 'd', monkeypatch, capsys, env={fm.ENV_KFAC: 'oops'},
               written=written)
    assert written == []


def test_the_switch_leaves_the_residual_i2d_of_an_earlier_pass_alone(tmp_path, monkeypatch,
                                                                     capsys):
    path, out = _build(tmp_path / 'e', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1'}, iteration_label='m3')
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPMASKK' not in h['SCI'].header
    assert f'pass m3 is not in {fm.ENV_PASSES} (m7)' in out
    assert 'resid i2d footprint mask' not in out


def test_the_pass_list_selects_the_pass_to_mask(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'f', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1', fm.ENV_PASSES: 'm3,m7'},
                       iteration_label='m3')
    with fits.open(path) as h:
        assert np.isnan(h['SCI'].data).any()
        assert h['SCI'].header['FPMASKN'] == 2
    assert 'the m3 residual i2d is NaN inside' in out


def test_a_typo_in_the_pass_list_fails_before_any_residual_is_rendered(tmp_path, monkeypatch,
                                                                       capsys):
    written = []
    with pytest.raises(ValueError, match=fm.ENV_PASSES):
        _build(tmp_path / 'g', monkeypatch, capsys,
               env={fm.ENV_KFAC: '1', fm.ENV_PASSES: 'm77'}, written=written)
    assert written == []


def test_the_ring_extension_widens_the_bright_row_in_the_render(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'h', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1',
                            fm.ENV_RING_FLUX_MIN: '1e6', fm.ENV_RING_RADIUS_PX: '12.3'},
                       flux=[2e6, 1e5])
    r = [1.5 * math.sqrt(a / math.pi) + 1.0 for a in (20.0, 45.0)]
    expected = _disk(30.0, 25.0, 12.3) | _disk(55.3, 40.6, r[1])
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPRINGN'] == 1
    assert 'and inside at least 12.3 px of every row with flux_fit >= 1e+06' in out
    assert '(1 of them out to at least 12.3 px)' in out


def test_the_ring_extension_without_a_flux_column_warns_and_keeps_the_image(tmp_path, monkeypatch,
                                                                           capsys):
    path, out = _build(tmp_path / 'i', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1', fm.ENV_RING_FLUX_MIN: '1e6',
                            fm.ENV_RING_RADIUS_PX: '12'})
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
    assert 'WARNING mergedcat: resid i2d footprint mask skipped' in out
    assert 'flux_fit' in out


def test_a_ring_typo_fails_before_any_residual_is_rendered(tmp_path, monkeypatch, capsys):
    written = []
    with pytest.raises(ValueError, match=fm.ENV_RING_RADIUS_PX):
        _build(tmp_path / 'j', monkeypatch, capsys, written=written,
               env={fm.ENV_KFAC: '1', fm.ENV_RING_FLUX_MIN: '1e6'})
    assert written == []


def test_ring_variables_do_nothing_while_the_mask_is_off(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'k', monkeypatch, capsys,
                       env={fm.ENV_RING_FLUX_MIN: 'oops', fm.ENV_RING_RADIUS_PX: '-1'})
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
    assert 'footprint mask' not in out


def test_the_second_ring_tier_widens_the_fainter_row_in_the_render(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'q1', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1',
                            fm.ENV_RING_FLUX_MIN: '1e6', fm.ENV_RING_RADIUS_PX: '12.3',
                            fm.ENV_RING2_FLUX_MIN: '5e4', fm.ENV_RING2_RADIUS_PX: '8.3'},
                       flux=[2e6, 1e5])
    # the footprint disk of the second row is 6.7 px: the second tier widens it to 8.3 px
    expected = _disk(30.0, 25.0, 12.3) | _disk(55.3, 40.6, 8.3)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert hdr['FPRINGN'] == 1 and hdr['FPRNG2N'] == 2
        assert hdr['FPRNG2F'] == 5e4 and hdr['FPRNG2R'] == 8.3
    assert 'and inside at least 12.3 px of every row with flux_fit >= 1e+06' in out
    assert 'and inside at least 8.3 px of every row with flux_fit >= 50000' in out
    assert '(1 of them out to at least 12.3 px)' in out
    assert '(2 of them out to at least 8.3 px)' in out


def test_the_second_ring_tier_works_without_the_first_one(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'q2', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1',
                            fm.ENV_RING2_FLUX_MIN: '5e4', fm.ENV_RING2_RADIUS_PX: '8.3'},
                       flux=[2e6, 1e3])
    r = 1.5 * math.sqrt(45.0 / math.pi) + 1.0
    expected = _disk(30.0, 25.0, 8.3) | _disk(55.3, 40.6, r)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert 'FPRINGN' not in hdr and hdr['FPRNG2N'] == 1
    assert 'and inside at least 8.3 px of every row with flux_fit >= 50000' in out
    assert 'every row with flux_fit >= 1e+06' not in out


def test_the_second_ring_tier_without_a_flux_column_warns_and_keeps_the_image(
        tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'q3', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1', fm.ENV_RING2_FLUX_MIN: '3e4',
                            fm.ENV_RING2_RADIUS_PX: '12'})
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
    assert 'WARNING mergedcat: resid i2d footprint mask skipped' in out
    assert 'flux_fit' in out


def test_a_second_ring_tier_typo_fails_before_any_residual_is_rendered(tmp_path, monkeypatch,
                                                                       capsys):
    written = []
    with pytest.raises(ValueError, match=fm.ENV_RING2_RADIUS_PX):
        _build(tmp_path / 'q4', monkeypatch, capsys, written=written,
               env={fm.ENV_KFAC: '1', fm.ENV_RING2_FLUX_MIN: '3e4'})
    assert written == []


def test_second_ring_tier_variables_do_nothing_while_the_mask_is_off(tmp_path, monkeypatch,
                                                                     capsys):
    path, out = _build(tmp_path / 'q5', monkeypatch, capsys,
                       env={fm.ENV_RING2_FLUX_MIN: 'oops', fm.ENV_RING2_RADIUS_PX: '-1'})
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
    assert 'footprint mask' not in out


# --- the gate-rejected fits (MERGEDCAT_FOOTPRINT_MASK_REJECTED) ----------------------------

def test_the_rejected_extension_is_off_by_default_and_unread_while_the_mask_is_off(monkeypatch):
    assert fm.rejected_enabled() is False
    monkeypatch.setenv(fm.ENV_REJECTED, 'oops')
    assert fm.rejected_enabled() is False


@pytest.mark.parametrize('raw, expected', [
    ('1', True), ('true', True), (' YES ', True), ('On', True),
    ('0', False), ('false', False), ('no', False), ('OFF', False), ('', False), ('  ', False)])
def test_rejected_switch_values(monkeypatch, raw, expected):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_REJECTED, raw)
    assert fm.rejected_enabled() is expected


@pytest.mark.parametrize('raw', ['maybe', '2', 'tru'])
def test_rejected_switch_typo_raises_naming_the_variable(monkeypatch, raw):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_REJECTED, raw)
    with pytest.raises(ValueError, match=fm.ENV_REJECTED):
        fm.rejected_enabled()


def _flagged(wcs, xy, area, flag, flux=None):
    tbl = _satstars(wcs, xy, area, flux=flux)
    tbl[fm.MASKABLE_COLUMN] = np.asarray(flag, bool)
    return tbl


def test_residual_i2d_masks_the_rejected_rows_with_the_same_radius(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    wcs = _i2d_wcs()
    stars = _satstars(wcs, [(20.0, 20.0)], [20.0])
    rejected = _satstars(wcs, [(55.0, 40.0), (40.0, 10.0)], [45.0, 0.0])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               rejected=rejected)
    r = [math.sqrt(a / math.pi) + 2.0 for a in (20.0, 45.0)]
    # the second rejected row has no saturated area: no footprint
    expected = _disk(20.0, 20.0, r[0]) | _disk(55.0, 40.0, r[1])
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert hdr['FPMASKN'] == 1 and hdr['FPREJN'] == 1
    assert out['rows'] == 1 and out['rejected_rows'] == 1
    assert out['pixels'] == int(expected.sum())
    assert out['radius_max'] == pytest.approx(r[1])


def test_residual_i2d_without_rejected_rows_records_no_rejected_count(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    out = fm.mask_residual_i2d(path, _satstars(_i2d_wcs(), [(20.0, 20.0)], [20.0]),
                               'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0)
    assert out['rejected_rows'] == 0
    with fits.open(path) as h:
        assert 'FPREJN' not in h['SCI'].header


def test_residual_i2d_with_an_empty_rejected_table_records_a_zero_count(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    wcs = _i2d_wcs()
    rejected = _satstars(wcs, [(55.0, 40.0)], [45.0])[:0]
    out = fm.mask_residual_i2d(path, _satstars(wcs, [(20.0, 20.0)], [20.0]),
                               'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0, rejected=rejected)
    expected = _disk(20.0, 20.0, math.sqrt(20.0 / math.pi) + 2.0)
    assert out['rows'] == 1 and out['rejected_rows'] == 0
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPREJN'] == 0


def test_residual_i2d_masks_the_rejected_rows_alone_when_there_is_no_consolidated_row(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    wcs = _i2d_wcs()
    out = fm.mask_residual_i2d(path, _satstars(wcs, [(20.0, 20.0)], [0.0]), 'F480M',
                               'NIRCAM', kfac=1.0, margin_px=2.0,
                               rejected=_satstars(wcs, [(55.0, 40.0)], [45.0]))
    assert out['rows'] == 0 and out['rejected_rows'] == 1
    assert out['pixels'] == int(_disk(55.0, 40.0, math.sqrt(45.0 / math.pi) + 2.0).sum())


def test_residual_i2d_ring_extension_widens_the_rejected_rows_too(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    wcs = _i2d_wcs()
    stars = _satstars(wcs, [(20.0, 20.0)], [20.0], flux=[2e6])
    rejected = _satstars(wcs, [(55.0, 40.0), (40.0, 10.0)], [20.0, 20.0], flux=[1e6, 5e5])
    out = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                               ring_flux_min=1e6, ring_radius_px=9.3, rejected=rejected)
    small = math.sqrt(20.0 / math.pi) + 2.0
    expected = _disk(20.0, 20.0, 9.3) | _disk(55.0, 40.0, 9.3) | _disk(40.0, 10.0, small)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert [hdr[k] for k in ('FPMASKN', 'FPREJN', 'FPRINGN')] == [1, 2, 2]
    assert out['rows'] == 1 and out['rejected_rows'] == 2 and out['ring_rows'] == 2


def test_residual_i2d_ring_extension_needs_the_flux_column_of_the_rejected_rows_too(tmp_path):
    path = str(tmp_path / 'resid_i2d.fits')
    _write_i2d(path)
    wcs = _i2d_wcs()
    stars = _satstars(wcs, [(40.0, 30.0)], [20.0], flux=[1e6])
    rejected = _satstars(wcs, [(20.0, 20.0)], [20.0])
    with pytest.raises(fm.FootprintMaskUnavailable,
                       match='rejected satstar catalog has no flux_fit'):
        fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', kfac=1.0, margin_px=2.0,
                             ring_flux_min=1e6, ring_radius_px=9.0, rejected=rejected)
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPMASKK' not in h['SCI'].header


# --- the rejected-fit reader ---------------------------------------------------------------

#: the observation the readers are scoped to (PID/FIELD above) and one exposure of it in
#: the two frame variants that coexist in a tree
FRAME_A = 'jw10678105001_02101_00001_nrca1_destreak_o105_crf'
FRAME_A_ALIGN = 'jw10678105001_02101_00001_nrca1_align_o105_crf'
FRAME_B = 'jw10678105001_02101_00002_nrca1_destreak_o105_crf'
FRAME_OTHER_OBS = 'jw10678130001_02101_00001_nrca1_destreak_o130_crf'


def _moved_wcs():
    """The WCS the rejected files were written under: 90 mas from the frames'."""
    w = _i2d_wcs()
    w.wcs.crval = [w.wcs.crval[0] + 0.09 / 3600.0 / math.cos(math.radians(-28.9)),
                   w.wcs.crval[1]]
    return w


def _rejected_file(root, stem, phase, xy, area, flag=True, filtername='F212N', flux=None):
    """Write ``stem``'s frame (if it is not there) and its ``phase`` rejected file with the
    stored sky under the moved WCS.  ``flag`` is one flag per row (a bool for every row), or
    None to leave the column out.  Returns the frame path."""
    pdir = root / filtername / 'pipeline'
    pdir.mkdir(parents=True, exist_ok=True)
    frame = pdir / f'{stem}.fits'
    if not frame.exists():
        _write_i2d(str(frame))
    x = np.array([p[0] for p in xy], float)
    y = np.array([p[1] for p in xy], float)
    tbl = Table({'xcentroid': x, 'ycentroid': y,
                 'skycoord_fit': _moved_wcs().pixel_to_world(x, y),
                 'sat_area': np.asarray(area, float)})
    if flux is not None:
        tbl['flux_fit'] = np.asarray(flux, float)
    if flag is not None:
        tbl[fm.MASKABLE_COLUMN] = (np.full(len(xy), flag) if isinstance(flag, bool)
                                   else np.asarray(flag, bool))
    tbl.write(str(pdir / f'{stem}_{phase}_satstar_rejected.fits'))
    return str(frame)


def _sky_sep_mas(tbl, x, y):
    now = _i2d_wcs().pixel_to_world(np.asarray(x, float), np.asarray(y, float))
    return tbl['skycoord_fit'].separation(now).to('mas').value


def test_read_maskable_rejected_returns_the_flagged_rows_on_the_current_frame(tmp_path):
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0), (30.0, 20.0), (50.0, 40.0)],
                           [20.0, 20.0, 45.0], flag=[True, False, True])
    got = fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                    frames=[frame])
    assert len(got) == 2
    assert list(got['sat_area']) == [20.0, 45.0]
    # stored under the moved WCS, served on the frame's current one
    assert np.all(_sky_sep_mas(got, [10.0, 50.0], [10.0, 40.0]) < 0.01)
    assert np.all(_moved_wcs().pixel_to_world([10.0, 50.0], [10.0, 40.0])
                  .separation(got['skycoord_fit']).to('mas').value > 50)


def test_read_maskable_rejected_follows_the_phase_of_the_merge(tmp_path):
    frame = _rejected_file(tmp_path, FRAME_A, 'm6', [(5.0, 5.0)], [20.0])
    _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0])
    got = fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                    frames=[frame])
    assert np.all(_sky_sep_mas(got, [10.0], [10.0]) < 0.01) and len(got) == 1
    got = fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m6',
                                    frames=[frame])
    assert np.all(_sky_sep_mas(got, [5.0], [5.0]) < 0.01) and len(got) == 1


def test_read_maskable_rejected_follows_the_frame_variant_of_the_merge(tmp_path):
    frame_a = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0])
    frame_b = _rejected_file(tmp_path, FRAME_A_ALIGN, 'm7', [(20.0, 20.0)], [20.0])
    got = fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                    frames=[frame_a])
    assert len(got) == 1 and np.all(_sky_sep_mas(got, [10.0], [10.0]) < 0.01)
    got = fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                    frames=[frame_b])
    assert len(got) == 1 and np.all(_sky_sep_mas(got, [20.0], [20.0]) < 0.01)


def test_read_maskable_rejected_is_scoped_to_the_observation(tmp_path):
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0])
    _rejected_file(tmp_path, FRAME_OTHER_OBS, 'm7', [(40.0, 40.0)], [20.0])
    got = fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                    frames=[frame])
    assert len(got) == 1 and np.all(_sky_sep_mas(got, [10.0], [10.0]) < 0.01)


def test_read_maskable_rejected_masks_nothing_of_a_file_written_without_the_flag(tmp_path):
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0])
    # an exposure an older satstar run wrote: no flag column
    _rejected_file(tmp_path, FRAME_B, 'm7', [(40.0, 40.0)], [20.0], flag=None)
    got = fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                    frames=[frame])
    assert len(got) == 1 and np.all(_sky_sep_mas(got, [10.0], [10.0]) < 0.01)


def test_read_maskable_rejected_with_every_row_unflagged_returns_an_empty_table(tmp_path):
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0], flag=False)
    got = fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                    frames=[frame])
    assert len(got) == 0


def test_read_maskable_rejected_without_the_flag_column_names_it(tmp_path):
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0], flag=None)
    with pytest.raises(fm.FootprintMaskUnavailable, match=fm.MASKABLE_COLUMN):
        fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                  frames=[frame])


def test_read_maskable_rejected_without_rejected_files_says_so(tmp_path):
    with pytest.raises(fm.FootprintMaskUnavailable, match='no gate-rejected satstar files'):
        fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7')


def test_read_maskable_rejected_reads_the_flux_column_only_for_the_ring_extension(tmp_path):
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0])
    assert len(fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                         frames=[frame])) == 1
    with pytest.raises(fm.FootprintMaskUnavailable, match='flux_fit'):
        fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, phase='m7',
                                  frames=[frame], need_flux=True)


def test_read_maskable_rejected_leaves_the_primary_catalog_to_the_merge(tmp_path, monkeypatch):
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0])
    monkeypatch.setattr(merge_catalogs, '_obs_filters_for', lambda t: {'10678': ['f212n']})
    monkeypatch.setattr(merge_catalogs, '_primary_satstar_catalog_path',
                        lambda *a, **k: '/x/primary_satstar_catalog.fits')
    with pytest.raises(fm.FootprintMaskUnavailable, match='primary_satstar_catalog'):
        fm.read_maskable_rejected(str(tmp_path), 'F212N', PID, FIELD, target='gc-treasury',
                                  phase='m7', frames=[frame])


@pytest.mark.parametrize('target, passed', [('gc-treasury', {'target': 'gc-treasury'}),
                                            (None, {}), ('', {})])
def test_read_maskable_rejected_hands_the_merges_scope_to_the_loader(monkeypatch, target, passed):
    seen = {}

    def _loader(filtername, **kwargs):
        seen.update(kwargs, filtername=filtername)
        return _flagged(_i2d_wcs(), [(10.0, 10.0)], [20.0], [True])

    monkeypatch.setattr(merge_catalogs, '_obs_filters_for', lambda t: None)
    monkeypatch.setattr(merge_catalogs, 'load_rejected_satstar_catalog', _loader)
    got = fm.read_maskable_rejected(
        '/base', 'F212N', PID, FIELD, target=target, phase='m7',
        frames=[f'/p/{FRAME_A}.fits', f'/p/{FRAME_A_ALIGN}.fits', '/p/not_an_exposure.fits'])
    assert len(got) == 1
    assert seen == dict(passed, filtername='F212N', basepath='/base', proposal_id=PID,
                        field=FIELD, phase='m7', refresh_sky=True,
                        frame_variants=frozenset({'destreak_o105_crf', 'align_o105_crf'}))


# --- build_mergedcat_residuals -> the rejected fits --------------------------------------

@pytest.fixture
def _registered_target(monkeypatch):
    """The render fixture's target ('e2e') is not in the target registry, and the loader of the
    rejected files looks its primary catalog up there; a real run's target is always registered.
    Register it with no filters: it then has no primary catalog."""
    monkeypatch.setattr(merge_catalogs, '_obs_filters_for', lambda target: {})


#: a flagged and an unflagged rejected fit of the first frame, beside the two consolidated rows
#: at (30, 25) and (55.3, 40.6) of ``_build``
def _rejected_of_build(flux=None):
    return _flagged(_i2d_wcs(), [(12.0, 45.0), (70.0, 10.0)], [30.0, 30.0], [True, False],
                    flux=flux)


@pytest.mark.usefixtures('_registered_target')
def test_the_rejected_extension_blanks_the_flagged_rejected_fits_in_the_render(
        tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'r1', monkeypatch, capsys, rejected=_rejected_of_build(),
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_REJECTED: '1'})
    r = [1.5 * math.sqrt(a / math.pi) + 1.0 for a in (20.0, 45.0, 30.0)]
    expected = _disk(30.0, 25.0, r[0]) | _disk(55.3, 40.6, r[1]) | _disk(12.0, 45.0, r[2])
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPMASKN'] == 2 and h['SCI'].header['FPREJN'] == 1
    assert f"and of every gate-rejected satstar fit flagged {fm.MASKABLE_COLUMN}" in out
    assert f"1 gate-rejected satstar fit(s) flagged {fm.MASKABLE_COLUMN}" in out
    assert 'around 2 satstar rows and 1 gate-rejected fit(s)' in out


@pytest.mark.usefixtures('_registered_target')
def test_the_rejected_fits_stay_in_the_image_while_the_extension_is_off(tmp_path, monkeypatch,
                                                                       capsys):
    path, out = _build(tmp_path / 'r2', monkeypatch, capsys, rejected=_rejected_of_build(),
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1'})
    r = [1.5 * math.sqrt(a / math.pi) + 1.0 for a in (20.0, 45.0)]
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              _disk(30.0, 25.0, r[0]) | _disk(55.3, 40.6, r[1]))
        assert 'FPREJN' not in h['SCI'].header
    assert 'gate-rejected' not in out


@pytest.mark.usefixtures('_registered_target')
def test_the_rejected_extension_without_the_flag_column_warns_and_masks_the_consolidated_rows(
        tmp_path, monkeypatch, capsys):
    rejected = _rejected_of_build()
    rejected.remove_column(fm.MASKABLE_COLUMN)
    path, out = _build(tmp_path / 'r3', monkeypatch, capsys, rejected=rejected,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_REJECTED: '1'})
    r = [1.5 * math.sqrt(a / math.pi) + 1.0 for a in (20.0, 45.0)]
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              _disk(30.0, 25.0, r[0]) | _disk(55.3, 40.6, r[1]))
        assert 'FPREJN' not in h['SCI'].header
    assert 'WARNING mergedcat: resid i2d footprint mask: the gate-rejected satstar fits are ' \
           f'skipped' in out
    assert fm.MASKABLE_COLUMN in out


@pytest.mark.usefixtures('_registered_target')
def test_the_rejected_extension_without_rejected_files_warns_and_masks_the_consolidated_rows(
        tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'r4', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_REJECTED: '1'})
    with fits.open(path) as h:
        assert h['SCI'].header['FPMASKN'] == 2 and 'FPREJN' not in h['SCI'].header
        assert np.isnan(h['SCI'].data).any()
    assert 'the gate-rejected satstar fits are skipped: no gate-rejected satstar files' in out


@pytest.mark.usefixtures('_registered_target')
def test_the_rejected_ring_extension_needs_the_flux_of_the_rejected_fits(tmp_path, monkeypatch,
                                                                         capsys):
    path, out = _build(tmp_path / 'r5', monkeypatch, capsys, rejected=_rejected_of_build(),
                       env={fm.ENV_KFAC: '1', fm.ENV_REJECTED: '1',
                            fm.ENV_RING_FLUX_MIN: '1e6', fm.ENV_RING_RADIUS_PX: '12'},
                       flux=[2e6, 1e5])
    with fits.open(path) as h:
        assert 'FPREJN' not in h['SCI'].header
        assert h['SCI'].header['FPRINGN'] == 1
    assert 'the gate-rejected satstar fits are skipped' in out and 'flux_fit' in out


@pytest.mark.usefixtures('_registered_target')
def test_the_rejected_ring_extension_widens_the_bright_rejected_fit(tmp_path, monkeypatch,
                                                                     capsys):
    path, out = _build(tmp_path / 'r6', monkeypatch, capsys,
                       rejected=_rejected_of_build(flux=[3e6, 3e6]),
                       env={fm.ENV_KFAC: '1', fm.ENV_MARGIN: '1', fm.ENV_REJECTED: '1',
                            fm.ENV_RING_FLUX_MIN: '1e6', fm.ENV_RING_RADIUS_PX: '9.3'},
                       flux=[2e6, 1e5])
    small = math.sqrt(45.0 / math.pi) + 1.0
    # the unflagged rejected fit at (70, 10) is not masked however bright it is
    expected = _disk(30.0, 25.0, 9.3) | _disk(55.3, 40.6, small) | _disk(12.0, 45.0, 9.3)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPRINGN'] == 2


@pytest.mark.usefixtures('_registered_target')
def test_the_second_ring_tier_needs_the_flux_of_the_rejected_fits(tmp_path, monkeypatch,
                                                                  capsys):
    path, out = _build(tmp_path / 'r7', monkeypatch, capsys, rejected=_rejected_of_build(),
                       env={fm.ENV_KFAC: '1', fm.ENV_REJECTED: '1',
                            fm.ENV_RING2_FLUX_MIN: '3e4', fm.ENV_RING2_RADIUS_PX: '12'},
                       flux=[2e6, 1e5])
    with fits.open(path) as h:
        assert 'FPREJN' not in h['SCI'].header
        assert h['SCI'].header['FPRNG2N'] == 2
    assert 'the gate-rejected satstar fits are skipped' in out and 'flux_fit' in out


@pytest.mark.usefixtures('_registered_target')
def test_the_second_ring_tier_widens_the_flagged_rejected_fit_without_the_first_one(
        tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'r8', monkeypatch, capsys,
                       rejected=_rejected_of_build(flux=[5e4, 5e4]),
                       env={fm.ENV_KFAC: '1', fm.ENV_MARGIN: '1', fm.ENV_REJECTED: '1',
                            fm.ENV_RING2_FLUX_MIN: '3e4', fm.ENV_RING2_RADIUS_PX: '9.3'},
                       flux=[2e6, 1e5])
    # the unflagged rejected fit at (70, 10) is not masked however bright it is
    expected = _disk(30.0, 25.0, 9.3) | _disk(55.3, 40.6, 9.3) | _disk(12.0, 45.0, 9.3)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert 'FPRINGN' not in hdr and hdr['FPRNG2N'] == 3 and hdr['FPREJN'] == 1


@pytest.mark.usefixtures('_registered_target')
def test_a_typo_in_the_rejected_switch_fails_before_any_residual_is_rendered(
        tmp_path, monkeypatch, capsys):
    written = []
    with pytest.raises(ValueError, match=fm.ENV_REJECTED):
        _build(tmp_path / 'r7', monkeypatch, capsys, written=written,
               env={fm.ENV_KFAC: '1', fm.ENV_REJECTED: 'maybe'})
    assert written == []


@pytest.mark.usefixtures('_registered_target')
def test_the_rejected_switch_does_nothing_while_the_mask_is_off(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'r8', monkeypatch, capsys, rejected=_rejected_of_build(),
                       env={fm.ENV_REJECTED: 'maybe'})
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
    assert 'footprint mask' not in out


@pytest.mark.usefixtures('_registered_target')
def test_the_rejected_files_are_not_read_for_a_pass_the_mask_skips(tmp_path, monkeypatch,
                                                                  capsys):
    def _never(*a, **k):
        raise AssertionError('the rejected files are read for the masked pass only')

    monkeypatch.setattr(merge_catalogs, 'load_rejected_satstar_catalog', _never)
    path, out = _build(tmp_path / 'r9', monkeypatch, capsys, iteration_label='m3',
                       rejected=_rejected_of_build(),
                       env={fm.ENV_KFAC: '1', fm.ENV_REJECTED: '1'})
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)


# --- the DQ_SATURATED footprint (MERGEDCAT_FOOTPRINT_MASK_DQSAT_PX) ------------------------

def test_the_dqsat_extension_is_off_by_default_and_unread_while_it_is_off(monkeypatch):
    assert fm.dqsat_params() == (0.0, fm.DEFAULT_DQSAT_MIN_PX) == (0.0, 4)
    # the mask itself is off: neither variable is read
    monkeypatch.setenv(fm.ENV_DQSAT_PX, 'abc')
    monkeypatch.setenv(fm.ENV_DQSAT_MIN_PX, '-3')
    assert fm.dqsat_params() == (0.0, 4)
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    with pytest.raises(ValueError, match=fm.ENV_DQSAT_PX):
        fm.dqsat_params()
    # a dilation of 0 or a blank one is off, and the component size is then not read
    monkeypatch.setenv(fm.ENV_DQSAT_PX, '0')
    assert fm.dqsat_params() == (0.0, 4)
    monkeypatch.setenv(fm.ENV_DQSAT_PX, '  ')
    assert fm.dqsat_params() == (0.0, 4)


@pytest.mark.parametrize('dilate, min_px, expected', [
    ('4', None, (4.0, 4)),
    ('3', '15', (3.0, 15)),
    ('2.5', '1', (2.5, 1)),
])
def test_dqsat_values(monkeypatch, dilate, min_px, expected):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_DQSAT_PX, dilate)
    if min_px is not None:
        monkeypatch.setenv(fm.ENV_DQSAT_MIN_PX, min_px)
    assert fm.dqsat_params() == expected


@pytest.mark.parametrize('name, value', [
    (fm.ENV_DQSAT_PX, 'abc'), (fm.ENV_DQSAT_PX, '-1'), (fm.ENV_DQSAT_PX, 'nan'),
    (fm.ENV_DQSAT_PX, 'inf'), (fm.ENV_DQSAT_MIN_PX, 'abc'), (fm.ENV_DQSAT_MIN_PX, '0'),
    (fm.ENV_DQSAT_MIN_PX, '2.5'), (fm.ENV_DQSAT_MIN_PX, '-4'), (fm.ENV_DQSAT_MIN_PX, 'nan'),
])
def test_dqsat_typo_raises_naming_the_variable(monkeypatch, name, value):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_DQSAT_PX, '3')
    monkeypatch.setenv(name, value)
    with pytest.raises(ValueError, match=name):
        fm.dqsat_params()


@pytest.mark.parametrize('shift, x0, y0', [
    ((5.0, 3.0), 15, 23),
    ((5.4, 3.4), 15, 23),       # nearest mosaic pixel
    ((5.6, 3.6), 16, 24),
])
def test_dqsat_footprint_lands_each_frame_on_the_mosaic_grid(tmp_path, shift, x0, y0):
    frame = str(tmp_path / 'f.fits')
    _write_frame(frame, _frame_dq([(10, 20, 3, 3, fm.DQ_SATURATED)]), shift)
    flagged, components, pixels = fm.dqsat_footprint([frame], _i2d_wcs(), SHAPE)
    assert np.array_equal(flagged, _mosaic_flags([(x0, y0, 3, 3)]))
    assert (components, pixels) == (1, 9)


@pytest.mark.parametrize('min_px, components, pixels', [
    (1, 5, 25),         # the 2 px component counts as well
    (4, 4, 23),         # the chain of 4 px touching at corners is one component
    (5, 2, 15),         # the two 4 px components drop out
    (7, 1, 9),
    (10, 0, 0),
])
def test_dqsat_footprint_keeps_only_the_connected_components_of_the_minimum_size(
        tmp_path, min_px, components, pixels):
    sat = fm.DQ_SATURATED
    dq = _frame_dq([(10, 20, 3, 3, sat),            # 9 px
                    (30, 10, 2, 1, sat),            # 2 px
                    (20, 5, 2, 2, sat | 1),         # 4 px: saturated and DO_NOT_USE
                    (5, 36, 3, 2, sat),             # 6 px
                    (0, 0, 5, 5, 1)])               # DO_NOT_USE only: never counts
    for k in range(4):                              # 4 px, touching at corners only
        dq[30 + k, 40 + k] |= sat
    frame = str(tmp_path / 'f.fits')
    _write_frame(frame, dq)
    flagged, n, px = fm.dqsat_footprint([frame], _i2d_wcs(), SHAPE, min_px)
    assert (n, px) == (components, pixels)
    assert int(flagged.sum()) == pixels


def test_dqsat_footprint_is_the_union_over_the_frames(tmp_path):
    sat = fm.DQ_SATURATED
    a, b = str(tmp_path / 'a.fits'), str(tmp_path / 'b.fits')
    _write_frame(a, _frame_dq([(10, 20, 3, 3, sat)]))
    _write_frame(b, _frame_dq([(11, 21, 3, 3, sat)]), shift=(2.0, 1.0))
    flagged, components, pixels = fm.dqsat_footprint([a, b], _i2d_wcs(), SHAPE)
    # frame b lands on mosaic columns 13-15, rows 22-24; frame a on columns 10-12, rows 20-22
    assert np.array_equal(flagged, _mosaic_flags([(10, 20, 3, 3), (13, 22, 3, 3)]))
    assert (components, pixels) == (2, 18)


def test_dqsat_footprint_drops_the_pixels_outside_the_mosaic(tmp_path):
    sat = fm.DQ_SATURATED
    partly, outside = str(tmp_path / 'p.fits'), str(tmp_path / 'o.fits')
    _write_frame(partly, _frame_dq([(10, 20, 3, 3, sat)]), shift=(-11.0, 0.0))
    _write_frame(outside, _frame_dq([(10, 20, 3, 3, sat)]), shift=(200.0, 0.0))
    flagged, _, _ = fm.dqsat_footprint([partly, outside], _i2d_wcs(), SHAPE)
    # the block lands on mosaic columns -1 to 1: columns 0 and 1 stay
    assert np.array_equal(flagged, _mosaic_flags([(0, 20, 2, 3)]))


def test_dqsat_footprint_without_a_dq_extension_is_unavailable(tmp_path):
    frame = str(tmp_path / 'f.fits')
    _write_frame(frame, None)
    with pytest.raises(fm.FootprintMaskUnavailable, match='no DQ extension'):
        fm.dqsat_footprint([frame], _i2d_wcs(), SHAPE)


@pytest.mark.parametrize('radius', [0.0, 1.0, 1.5, 2.0, 3.2, 5.0, 7.7])
def test_dilate_disk_is_the_euclidean_distance_threshold(radius):
    rng = np.random.default_rng(3)
    flagged = np.zeros(SHAPE, bool)
    flagged[rng.integers(0, SHAPE[0], 12), rng.integers(0, SHAPE[1], 12)] = True
    flagged[0, 0] = flagged[-1, -1] = flagged[0, -1] = True        # corners: the stamp is clipped
    assert np.array_equal(fm.dilate_disk(flagged, radius),
                          ndimage.distance_transform_edt(~flagged) <= radius)


def test_dilate_disk_of_nothing_is_nothing():
    assert not fm.dilate_disk(np.zeros(SHAPE, bool), 4.0).any()


def test_mask_residual_dqsat_blanks_the_dilated_footprint_and_records_the_setting(tmp_path):
    sat = fm.DQ_SATURATED
    a, b = str(tmp_path / 'a.fits'), str(tmp_path / 'b.fits')
    _write_frame(a, _frame_dq([(10, 20, 3, 3, sat)]), shift=(5.0, 3.0))
    _write_frame(b, _frame_dq([(8, 25, 2, 2, sat)]), shift=(30.0, 10.0))
    i2d = str(tmp_path / 'i2d.fits')
    _write_i2d(i2d)
    summary = fm.mask_residual_dqsat(i2d, [a, b], 2.0, 4)
    flagged = _mosaic_flags([(15, 23, 3, 3), (38, 35, 2, 2)])
    expected = ndimage.distance_transform_edt(~flagged) <= 2.0
    with fits.open(i2d) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert np.all(h['SCI'].data[~expected] == 1.0)
        header = h['SCI'].header
        assert (header['FPDQSATD'], header['FPDQSATM'], header['FPDQSATN']) == (2.0, 4, 2)
    assert summary == {'frames': 2, 'components': 2, 'saturated_pixels': 13, 'flagged': 13,
                       'pixels': int(expected.sum()), 'finite': SHAPE[0] * SHAPE[1]}


def test_mask_residual_dqsat_counts_only_the_pixels_it_blanks(tmp_path):
    frame = str(tmp_path / 'f.fits')
    _write_frame(frame, _frame_dq([(10, 20, 3, 3, fm.DQ_SATURATED)]))
    data = np.ones(SHAPE, 'float32')
    data[:, :12] = np.nan                       # already blank, inside the footprint
    i2d = str(tmp_path / 'i2d.fits')
    _write_i2d(i2d, data)
    summary = fm.mask_residual_dqsat(i2d, [frame], 1.0, 4)
    expected = ndimage.distance_transform_edt(~_mosaic_flags([(10, 20, 3, 3)])) <= 1.0
    with fits.open(i2d) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected | np.isnan(data))
    assert summary['finite'] == int(np.isfinite(data).sum())
    assert summary['pixels'] == int((expected & np.isfinite(data)).sum())


def test_mask_residual_dqsat_without_saturated_pixels_keeps_the_image_and_records_the_setting(
        tmp_path):
    frame = str(tmp_path / 'f.fits')
    _write_frame(frame, _frame_dq([(10, 20, 3, 3, 1)]))      # DO_NOT_USE only
    i2d = str(tmp_path / 'i2d.fits')
    _write_i2d(i2d)
    summary = fm.mask_residual_dqsat(i2d, [frame], 3.0)
    with fits.open(i2d) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert h['SCI'].header['FPDQSATM'] == fm.DEFAULT_DQSAT_MIN_PX
    assert (summary['components'], summary['flagged'], summary['pixels']) == (0, 0, 0)


def test_mask_residual_dqsat_leaves_the_image_alone_when_a_frame_has_no_dq(tmp_path):
    good, bad = str(tmp_path / 'g.fits'), str(tmp_path / 'b.fits')
    _write_frame(good, _frame_dq([(10, 20, 3, 3, fm.DQ_SATURATED)]))
    _write_frame(bad, None)
    i2d = str(tmp_path / 'i2d.fits')
    _write_i2d(i2d)
    with pytest.raises(fm.FootprintMaskUnavailable):
        fm.mask_residual_dqsat(i2d, [good, bad], 2.0, 4)
    with fits.open(i2d) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPDQSATD' not in h['SCI'].header


# --- the DQ_SATURATED footprint in the render (hand-over from build_mergedcat_residuals) ----

def _render_frames():
    """Two frames of the render fixture with saturated blocks: on the mosaic they cover
    columns 15-17 of rows 23-25 and columns 38-39 of rows 35-36, away from the satstar disks
    of ``_build``."""
    sat = fm.DQ_SATURATED
    return [(_frame_dq([(10, 20, 3, 3, sat)]), (5.0, 3.0)),
            (_frame_dq([(8, 25, 2, 2, sat)]), (30.0, 10.0))]


def _disks_of_build(kfac=1.5, margin=1.0):
    r = [kfac * math.sqrt(a / math.pi) + margin for a in (20.0, 45.0)]
    return _disk(30.0, 25.0, r[0]) | _disk(55.3, 40.6, r[1])


def test_the_dqsat_extension_blanks_the_saturated_footprint_of_the_frames_in_the_render(
        tmp_path, monkeypatch, capsys):
    written = []
    path, out = _build(tmp_path / 'q1', monkeypatch, capsys, written=written,
                       frame_dq=_render_frames(),
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_DQSAT_PX: '2'})
    flagged = _mosaic_flags([(15, 23, 3, 3), (38, 35, 2, 2)])
    dq_part = ndimage.distance_transform_edt(~flagged) <= 2.0
    assert not (dq_part & _disks_of_build()).any()
    n_frames = len([w for w in written if w.endswith('_mergedcat_residual.fits')])
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), _disks_of_build() | dq_part)
        header = h['SCI'].header
        assert header['FPMASKN'] == 2
        assert (header['FPDQSATD'], header['FPDQSATM'], header['FPDQSATN']) == (2.0, 4, n_frames)
    assert ("is also NaN within 2 px of every mosaic pixel that a DQ_SATURATED component "
            "of >= 4 detector px of a resampled frame falls on") in out
    assert f"[resid i2d DQ_SAT mask] NaN'd {int(dq_part.sum())} px" in out
    assert (f"within 2 px of 13 mosaic px under 2 saturated components of >= 4 px "
            f"(13 detector px) in {n_frames} frames") in out


def test_the_dqsat_component_size_is_read_from_the_environment(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'q2', monkeypatch, capsys, frame_dq=_render_frames(),
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_DQSAT_PX: '2',
                            fm.ENV_DQSAT_MIN_PX: '5'})
    # the block of 4 px of the second frame drops out
    flagged = _mosaic_flags([(15, 23, 3, 3)])
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              _disks_of_build() | (ndimage.distance_transform_edt(~flagged) <= 2.0))
        assert h['SCI'].header['FPDQSATM'] == 5
    assert "1 saturated components of >= 5 px (9 detector px)" in out


def test_the_dqsat_footprint_stays_in_the_image_while_the_extension_is_off(tmp_path, monkeypatch,
                                                                         capsys):
    path, out = _build(tmp_path / 'q3', monkeypatch, capsys, frame_dq=_render_frames(),
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1'})
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), _disks_of_build())
        assert 'FPDQSATD' not in h['SCI'].header
    assert 'DQ_SAT' not in out


def test_the_dqsat_variables_do_nothing_while_the_mask_is_off(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'q4', monkeypatch, capsys, frame_dq=_render_frames(),
                       env={fm.ENV_DQSAT_PX: 'oops', fm.ENV_DQSAT_MIN_PX: '-1'})
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPDQSATD' not in h['SCI'].header
    assert 'DQ_SAT' not in out


def test_the_dqsat_extension_leaves_the_residual_i2d_of_an_earlier_pass_alone(
        tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'q5', monkeypatch, capsys, frame_dq=_render_frames(),
                       env={fm.ENV_KFAC: '1', fm.ENV_DQSAT_PX: '2'}, iteration_label='m3')
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert 'FPDQSATD' not in h['SCI'].header
    assert f'pass m3 is not in {fm.ENV_PASSES} (m7)' in out
    assert 'DQ_SAT' not in out


@pytest.mark.parametrize('name, value', [
    (fm.ENV_DQSAT_PX, 'two'), (fm.ENV_DQSAT_MIN_PX, '0'),
])
def test_a_dqsat_typo_fails_before_any_residual_is_rendered(tmp_path, monkeypatch, capsys,
                                                            name, value):
    written = []
    env = {fm.ENV_KFAC: '1', fm.ENV_DQSAT_PX: '2', name: value}
    with pytest.raises(ValueError, match=name):
        _build(tmp_path / 'q6', monkeypatch, capsys, env=env, written=written,
               frame_dq=_render_frames())
    assert written == []


def test_a_frame_without_dq_skips_the_dqsat_mask_and_keeps_the_satstar_disks(
        tmp_path, monkeypatch, capsys):
    frames = _render_frames()
    frames[1] = (None, frames[1][1])
    path, out = _build(tmp_path / 'q7', monkeypatch, capsys, frame_dq=frames,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_DQSAT_PX: '2'})
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), _disks_of_build())
        assert 'FPDQSATD' not in h['SCI'].header
    assert 'WARNING mergedcat: resid i2d DQ_SAT mask skipped' in out
    assert 'no DQ extension' in out


def test_a_frame_whose_gwcs_cannot_be_read_skips_the_dqsat_mask_and_keeps_the_satstar_disks(
        tmp_path, monkeypatch, capsys):
    def unreadable(path):
        raise GwcsReadError(f"{path}: the ASDF extension holds no readable GWCS")

    monkeypatch.setattr(fm, 'frame_wcs', unreadable)
    path, out = _build(tmp_path / 'q9', monkeypatch, capsys, frame_dq=_render_frames(),
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_DQSAT_PX: '2'})
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), _disks_of_build())
        assert 'FPDQSATD' not in h['SCI'].header
    assert 'WARNING mergedcat: resid i2d DQ_SAT mask skipped' in out
    assert 'the ASDF extension holds no readable GWCS' in out
    assert 'WARNING mergedcat: resid i2d footprint mask skipped' not in out


def test_the_dqsat_mask_does_not_need_the_satstar_cache(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'q8', monkeypatch, capsys, frame_dq=_render_frames(),
                       cache=False, env={fm.ENV_KFAC: '1.5', fm.ENV_DQSAT_PX: '2'})
    flagged = _mosaic_flags([(15, 23, 3, 3), (38, 35, 2, 2)])
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              ndimage.distance_transform_edt(~flagged) <= 2.0)
        assert 'FPMASKK' not in h['SCI'].header and 'FPDQSATD' in h['SCI'].header
    assert 'WARNING mergedcat: resid i2d footprint mask skipped' in out


# --- the footprint-edge guard band (MERGEDCAT_FOOTPRINT_MASK_EDGE_PX) ------------------------

def _wedge(columns):
    """Test i2d data: ones, NaN in the first ``columns`` columns (the outside of a footprint
    that starts at column ``columns``)."""
    data = np.ones(SHAPE, 'float32')
    data[:, :columns] = np.nan
    return data


def _band_of(outside, width):
    """The band by the definition: the Euclidean distance to the outside, with the image
    border as the edge of the data."""
    padded = np.pad(outside, 1, constant_values=True)
    return (ndimage.distance_transform_edt(~padded) <= width)[1:-1, 1:-1]


def test_the_edge_band_is_off_by_default_and_unread_while_it_is_off(monkeypatch):
    assert fm.edge_params() == 0.0
    # the mask itself is off: the variable is not read
    monkeypatch.setenv(fm.ENV_EDGE_PX, 'abc')
    assert fm.edge_params() == 0.0
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    with pytest.raises(ValueError, match=fm.ENV_EDGE_PX):
        fm.edge_params()
    # a width of 0 or a blank one is off
    monkeypatch.setenv(fm.ENV_EDGE_PX, '0')
    assert fm.edge_params() == 0.0
    monkeypatch.setenv(fm.ENV_EDGE_PX, '  ')
    assert fm.edge_params() == 0.0


@pytest.mark.parametrize('width, expected', [('8', 8.0), ('2.5', 2.5), ('0.5', 0.5)])
def test_edge_values(monkeypatch, width, expected):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_EDGE_PX, width)
    assert fm.edge_params() == expected


@pytest.mark.parametrize('value', ['abc', '-1', 'nan', 'inf'])
def test_edge_typo_raises_naming_the_variable(monkeypatch, value):
    monkeypatch.setenv(fm.ENV_KFAC, '1')
    monkeypatch.setenv(fm.ENV_EDGE_PX, value)
    with pytest.raises(ValueError, match=fm.ENV_EDGE_PX):
        fm.edge_params()


def test_footprint_outside_is_the_nan_region_that_touches_the_border():
    sci = _wedge(10)
    sci[20:23, 30:33] = np.nan          # a blob inside the footprint: not outside
    sci[40, 10] = np.nan                # next to the wedge: part of it
    outside = fm.footprint_outside(sci)
    assert outside[:, :10].all() and outside[40, 10]
    assert not outside[20:23, 30:33].any()
    assert int(outside.sum()) == SHAPE[0] * 10 + 1


def test_footprint_outside_follows_a_diagonal_chain_of_nan_pixels_from_the_border():
    sci = np.ones(SHAPE, 'float32')
    for k in range(5):
        sci[10 + k, k] = np.nan         # touches the left border and goes up and right
        sci[40 + k, 30 + k] = np.nan    # the same chain inside the image
    outside = fm.footprint_outside(sci)
    assert outside[[10, 11, 12, 13, 14], [0, 1, 2, 3, 4]].all()
    assert not outside[40:45, 30:35].any()


def test_footprint_outside_of_a_finite_image_is_empty():
    assert not fm.footprint_outside(np.ones(SHAPE, 'float32')).any()


@pytest.mark.parametrize('width', [0.5, 1.0, 2.0, 3.5, 6.0, 9.0])
def test_edge_band_is_the_euclidean_distance_threshold_from_the_outside(width):
    sci = _wedge(9)
    sci[SHAPE[0] - 7:, SHAPE[1] - 20:] = np.nan          # a corner of the image
    yy, xx = np.mgrid[0:SHAPE[0], 0:SHAPE[1]]
    sci[(xx - 40) ** 2 + (yy - 5) ** 2 < 30] = np.nan    # touches the bottom border
    sci[(xx - 25) ** 2 + (yy - 35) ** 2 < 12] = np.nan   # inside the footprint: not outside
    outside = fm.footprint_outside(sci)
    assert not outside[(xx - 25) ** 2 + (yy - 35) ** 2 < 12].any()
    assert np.array_equal(fm.edge_band(outside, width), _band_of(outside, width))


def test_edge_band_without_an_outside_region_follows_the_image_border():
    band = fm.edge_band(np.zeros(SHAPE, bool), 3.0)
    yy, xx = np.mgrid[0:SHAPE[0], 0:SHAPE[1]]
    steps_to_the_border = np.minimum.reduce(
        [yy, SHAPE[0] - 1 - yy, xx, SHAPE[1] - 1 - xx]) + 1
    assert np.array_equal(band, steps_to_the_border <= 3)


def test_edge_band_of_a_fully_outside_image_is_the_whole_image():
    assert fm.edge_band(np.ones(SHAPE, bool), 2.0).all()


def test_mask_residual_edge_blanks_the_band_and_records_the_setting(tmp_path):
    data = _wedge(12)
    i2d = str(tmp_path / 'i2d.fits')
    _write_i2d(i2d, data)
    summary = fm.mask_residual_edge(i2d, 3.0)
    outside = np.isnan(data)
    expected = _band_of(outside, 3.0)
    with fits.open(i2d) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert np.all(h['SCI'].data[~expected] == 1.0)
        header = h['SCI'].header
        assert (header['FPEDGEPX'], header['FPEDGEN']) == (3.0, int(outside.sum()))
    assert summary == {'outside': int(outside.sum()),
                       'pixels': int((expected & ~outside).sum()),
                       'finite': int((~outside).sum())}


def test_mask_residual_edge_counts_only_the_pixels_it_blanks(tmp_path):
    data = _wedge(12)
    data[20:23, 14:16] = np.nan         # inside the band, not touching the wedge: already blank
    i2d = str(tmp_path / 'i2d.fits')
    _write_i2d(i2d, data)
    summary = fm.mask_residual_edge(i2d, 4.0)
    expected = _band_of(fm.footprint_outside(data), 4.0)
    with fits.open(i2d) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected | np.isnan(data))
    assert summary['finite'] == int(np.isfinite(data).sum())
    assert summary['pixels'] == int((expected & np.isfinite(data)).sum())


def test_mask_residual_edge_of_an_image_with_no_outside_blanks_the_border_strip(tmp_path):
    i2d = str(tmp_path / 'i2d.fits')
    _write_i2d(i2d)
    summary = fm.mask_residual_edge(i2d, 2.0)
    with fits.open(i2d) as h:
        nan = np.isnan(h['SCI'].data)
    assert summary['outside'] == 0
    assert nan.sum() == SHAPE[0] * SHAPE[1] - (SHAPE[0] - 4) * (SHAPE[1] - 4)
    assert not nan[2:-2, 2:-2].any()


# --- the guard band in the render (hand-over from build_mergedcat_residuals) ---------------

def test_the_edge_extension_blanks_the_band_along_the_footprint_edge_in_the_render(
        tmp_path, monkeypatch, capsys):
    data = _wedge(12)
    path, out = _build(tmp_path / 'g1', monkeypatch, capsys, i2d_data=data,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_EDGE_PX: '3'})
    band = _band_of(np.isnan(data), 3.0)
    assert not (band & _disks_of_build()).any()
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              np.isnan(data) | band | _disks_of_build())
        header = h['SCI'].header
        assert header['FPMASKN'] == 2
        assert (header['FPEDGEPX'], header['FPEDGEN']) == (3.0, SHAPE[0] * 12)
    assert ("is also NaN within 3 px of the edge of the data footprint "
            f"({fm.ENV_EDGE_PX})") in out
    assert (f"[resid i2d edge band] NaN'd {int((band & ~np.isnan(data)).sum())} px "
            f"(") in out
    assert f"of the {SHAPE[0] * 12} px outside the data footprint" in out


def test_the_edge_band_is_measured_before_the_satstar_disks_are_blanked(
        tmp_path, monkeypatch, capsys):
    # the disk of the first satstar (centre x = 30, radius 4.8) reaches the wedge: the band
    # comes from the wedge alone, not from the wedge and the disk that touches it
    data = _wedge(27)
    path, out = _build(tmp_path / 'g2', monkeypatch, capsys, i2d_data=data,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_EDGE_PX: '3'})
    assert (_disks_of_build() & np.isnan(data)).any()
    expected = np.isnan(data) | _band_of(np.isnan(data), 3.0) | _disks_of_build()
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPEDGEN'] == SHAPE[0] * 27


def test_the_edge_band_does_not_need_the_satstar_cache(tmp_path, monkeypatch, capsys):
    data = _wedge(12)
    path, out = _build(tmp_path / 'g3', monkeypatch, capsys, i2d_data=data, cache=False,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_EDGE_PX: '3'})
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data),
                              np.isnan(data) | _band_of(np.isnan(data), 3.0))
        assert 'FPMASKK' not in h['SCI'].header and 'FPEDGEPX' in h['SCI'].header
    assert 'WARNING mergedcat: resid i2d footprint mask skipped' in out


def test_the_edge_band_stays_out_of_the_image_while_the_extension_is_off(
        tmp_path, monkeypatch, capsys):
    data = _wedge(12)
    path, out = _build(tmp_path / 'g4', monkeypatch, capsys, i2d_data=data,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1'})
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), np.isnan(data) | _disks_of_build())
        assert 'FPEDGEPX' not in h['SCI'].header
    assert 'edge band' not in out


def test_the_edge_variable_does_nothing_while_the_mask_is_off(tmp_path, monkeypatch, capsys):
    data = _wedge(12)
    path, out = _build(tmp_path / 'g5', monkeypatch, capsys, i2d_data=data,
                       env={fm.ENV_EDGE_PX: 'oops'})
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), np.isnan(data))
        assert 'FPEDGEPX' not in h['SCI'].header
    assert 'edge band' not in out


def test_the_edge_band_leaves_the_residual_i2d_of_an_earlier_pass_alone(
        tmp_path, monkeypatch, capsys):
    data = _wedge(12)
    path, out = _build(tmp_path / 'g6', monkeypatch, capsys, i2d_data=data,
                       env={fm.ENV_KFAC: '1', fm.ENV_EDGE_PX: '3'}, iteration_label='m3')
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), np.isnan(data))
        assert 'FPEDGEPX' not in h['SCI'].header
    assert f'pass m3 is not in {fm.ENV_PASSES} (m7)' in out
    assert 'edge band' not in out


def test_an_edge_typo_fails_before_any_residual_is_rendered(tmp_path, monkeypatch, capsys):
    written = []
    with pytest.raises(ValueError, match=fm.ENV_EDGE_PX):
        _build(tmp_path / 'g7', monkeypatch, capsys,
               env={fm.ENV_KFAC: '1', fm.ENV_EDGE_PX: 'wide'}, written=written)
    assert written == []


# --- the snowball veto (SATSTAR_SNOWBALL_VETO_FRAC) leaves its rows out of the disks -------

def _snowball_cache(basepath):
    """Consolidated cache: row 0 a single-exposure fit of exposure jwA, row 1 a
    three-exposure star, row 2 a position-only single-exposure fit."""
    stars = _satstars(_i2d_wcs(), [(30.0, 25.0), (55.3, 40.6), (10.0, 10.0)],
                      [20.0, 45.0, 12.0], flux=[1.0e5, 2.0e6, 1.0e4])
    stars['n_frames_fit'] = [1, 3, 1]
    stars['satstar_expkey'] = ['jwA', 'jwA', 'jwA']
    stars['position_only'] = [False, False, True]
    _write_cache(basepath, stars)
    return stars


def _fake_veto(monkeypatch, vetoed, calls):
    """``veto_mask`` stand-in that vetoes the rows ``vetoed`` and records its arguments."""
    def _veto_mask(tbl, filtername, basepath, **kw):
        calls.append(dict(kw, filtername=filtername, n=len(tbl)))
        mask = np.zeros(len(tbl), bool)
        mask[list(vetoed)] = True
        return mask, {'frac': 0.05}
    monkeypatch.setattr(snowball, 'veto_mask', _veto_mask)


def test_read_satstars_keeps_every_row_while_the_veto_is_off(tmp_path, monkeypatch):
    _snowball_cache(str(tmp_path))
    calls = []
    _fake_veto(monkeypatch, [0], calls)
    got = fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD, phase='m7')
    assert len(got) == 3 and fm.SNOWBALL_META not in got.meta
    assert calls == []


def test_read_satstars_leaves_out_the_vetoed_rows_and_keeps_position_only_ones(
        tmp_path, monkeypatch):
    _snowball_cache(str(tmp_path))
    calls = []
    _fake_veto(monkeypatch, [0, 2], calls)
    monkeypatch.setenv(snowball.ENV_FRAC, '0.05')
    frames = [str(tmp_path / 'F212N' / 'pipeline' / f'{FRAME_A}.fits')]
    got = fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD, target='e2e',
                           phase='m7', frames=frames)
    assert list(got['n_frames_fit']) == [3, 1]
    assert list(got['position_only']) == [False, True]
    assert got.meta[fm.SNOWBALL_META] == 1
    assert len(calls) == 1
    assert calls[0]['phase'] == 'm7' and calls[0]['n'] == 3
    assert calls[0]['proposal_id'] == PID and calls[0]['field'] == FIELD
    assert calls[0]['target'] == 'e2e'
    assert calls[0]['frame_variants'] == normalise_frame_variants(
        {satstar_frame_variant(frames[0])})


def test_read_satstars_vetoes_through_the_real_verdict(tmp_path, monkeypatch):
    """The cache columns are the ones the veto reads: the single-exposure row 0,
    which exposure jwB covers with no excess, goes; the three-exposure row and the
    position-only row stay."""
    _snowball_cache(str(tmp_path))
    land_sci = np.full(SHAPE, 10.0)
    land_dq = np.zeros(SHAPE, np.int64)
    land_sci[25, 30] = 5.0e4
    land_dq[24:27, 29:32] = snowball.DQ_SATURATED
    images = {'jwA': (land_sci, land_dq),
              'jwB': (np.full(SHAPE, 10.0), np.zeros(SHAPE, np.int64))}
    monkeypatch.setattr(snowball, 'band_exposures', lambda *a, **k: (
        [snowball.Exposure(k, k) for k in images], 0))
    monkeypatch.setattr(snowball, '_read_exposure',
                        lambda frame: (_i2d_wcs(),) + images[frame])
    monkeypatch.setenv(snowball.ENV_FRAC, '0.05')
    got = fm.read_satstars(str(tmp_path), 'F212N', PID, FIELD, phase='m7')
    assert list(got['n_frames_fit']) == [3, 1]
    assert got.meta[fm.SNOWBALL_META] == 1


def test_residual_i2d_records_the_snowball_rows_left_out(tmp_path):
    path = str(tmp_path / 'r_i2d.fits')
    _write_i2d(path)
    stars = _satstars(_i2d_wcs(), [(30.0, 25.0)], [20.0])
    stars.meta[fm.SNOWBALL_META] = 4
    got = fm.mask_residual_i2d(path, stars, 'F480M', 'NIRCAM', 1.0, 0.0)
    assert got['snowball_rows'] == 4
    with fits.open(path) as h:
        assert h['SCI'].header['FPSNOWN'] == 4
    path2 = str(tmp_path / 'r2_i2d.fits')
    _write_i2d(path2)
    got = fm.mask_residual_i2d(path2, _satstars(_i2d_wcs(), [(30.0, 25.0)], [20.0]),
                               'F480M', 'NIRCAM', 1.0, 0.0)
    assert got['snowball_rows'] is None
    with fits.open(path2) as h:
        assert 'FPSNOWN' not in h['SCI'].header


def test_the_render_masks_no_disk_for_a_vetoed_row(tmp_path, monkeypatch, capsys):
    calls = []
    _fake_veto(monkeypatch, [1], calls)
    path, out = _build(tmp_path / 's1', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1',
                            snowball.ENV_FRAC: '0.05'})
    expected = _disk(30.0, 25.0, 1.5 * math.sqrt(20.0 / math.pi) + 1.0)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPMASKN'] == 1
        assert h['SCI'].header['FPSNOWN'] == 1
    assert len(calls) == 1 and calls[0]['phase'] == E2E_ITER
    assert ('around 1 satstar rows; 1 consolidated row(s) that the snowball veto '
            'vetoed are left out') in out


def test_the_render_keeps_every_disk_while_the_veto_is_off(tmp_path, monkeypatch, capsys):
    calls = []
    _fake_veto(monkeypatch, [1], calls)
    path, out = _build(tmp_path / 's2', monkeypatch, capsys,
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1'})
    with fits.open(path) as h:
        assert h['SCI'].header['FPMASKN'] == 2
        assert 'FPSNOWN' not in h['SCI'].header
    assert calls == [] and 'snowball' not in out


# --- the discs around the gate-rejected stars that nothing models ------------------------

UNFIT_ON = {fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1', fm.ENV_UNFIT: '1'}


def test_the_unfit_discs_are_off_by_default_and_unread_while_the_mask_is_off(monkeypatch):
    assert fm.unfit_params() == (0.0, None)
    monkeypatch.setenv(fm.ENV_UNFIT, 'maybe')
    monkeypatch.setenv(fm.ENV_UNFIT_RADIUS, 'abc')
    monkeypatch.setenv(fm.ENV_UNFIT_FLUX_MIN, '-1')
    assert fm.unfit_params() == (0.0, None)          # KFAC off: nothing is read
    monkeypatch.setenv(fm.ENV_KFAC, '4')
    monkeypatch.setenv(fm.ENV_UNFIT, 'off')
    assert fm.unfit_params() == (0.0, None)          # switch off: radius and flux unread


@pytest.mark.parametrize('switch, radius, flux, expected', [
    ('1', None, None, (0.47, 5000.0)),
    ('ON', '0.315', None, (0.315, 5000.0)),
    ('yes', None, '0', (0.47, 0.0)),
    ('true', '1', '2.5e4', (1.0, 25000.0)),
])
def test_unfit_values(monkeypatch, switch, radius, flux, expected):
    monkeypatch.setenv(fm.ENV_KFAC, 'F212N=4,F480M=3')
    monkeypatch.setenv(fm.ENV_UNFIT, switch)
    for name, value in ((fm.ENV_UNFIT_RADIUS, radius), (fm.ENV_UNFIT_FLUX_MIN, flux)):
        if value is not None:
            monkeypatch.setenv(name, value)
    assert fm.unfit_params() == pytest.approx(expected)


@pytest.mark.parametrize('name, value', [
    (fm.ENV_UNFIT, 'maybe'), (fm.ENV_UNFIT_RADIUS, 'abc'), (fm.ENV_UNFIT_RADIUS, '0'),
    (fm.ENV_UNFIT_RADIUS, '-0.4'), (fm.ENV_UNFIT_FLUX_MIN, 'nan'),
])
def test_unfit_typo_raises_naming_the_variable(monkeypatch, name, value):
    monkeypatch.setenv(fm.ENV_KFAC, '1.5')
    monkeypatch.setenv(fm.ENV_UNFIT, '1')
    monkeypatch.setenv(name, value)
    with pytest.raises(ValueError, match=name):
        fm.unfit_params()


@pytest.mark.parametrize('value, expected', [
    ('', False), (' off ', False), ('YES', True),
    ('F212N=1,F480M=0', {'F212N': True, 'F480M': False}),
    (' f212n = on , F480M=No ', {'F212N': True, 'F480M': False}),
    ('F480M=true', {'F480M': True}),
])
def test_unfit_switch_values_read_one_value_or_band_pairs(monkeypatch, value, expected):
    monkeypatch.setenv(fm.ENV_UNFIT, value)
    assert fm.unfit_switch_values() == expected


@pytest.mark.parametrize('value', [
    'F212N', 'F212N=', '=1', 'F212N=1,1', '1,F480M=0', 'F212N=1,F212N=0', 'F212N=2',
    'F212N=maybe', 'F212N=1=1',
])
def test_unfit_switch_pair_typo_raises_naming_the_variable(monkeypatch, value):
    monkeypatch.setenv(fm.ENV_UNFIT, value)
    with pytest.raises(ValueError, match=fm.ENV_UNFIT):
        fm.unfit_switch_values()
    monkeypatch.setenv(fm.ENV_KFAC, '4')
    with pytest.raises(ValueError, match=fm.ENV_UNFIT):
        fm.unfit_params('F212N')


def test_per_band_unfit_pairs_set_the_bands_they_name(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, '4')
    monkeypatch.setenv(fm.ENV_UNFIT, 'F212N=1,F480M=0')
    assert fm.unfit_params('F212N') == pytest.approx((0.47, 5000.0))
    assert fm.unfit_params('f212n') == pytest.approx((0.47, 5000.0))
    assert fm.unfit_params('F480M') == (0.0, None)
    assert fm.unfit_params('F187N') == (0.0, None)       # no pair names it: off
    assert fm.unfit_params() == pytest.approx((0.47, 5000.0))   # any band on
    monkeypatch.setenv(fm.ENV_UNFIT, 'F212N=0,F480M=off')
    assert fm.unfit_params() == (0.0, None)


def test_per_band_unfit_pairs_read_the_radius_only_for_a_band_that_is_on(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, '4')
    monkeypatch.setenv(fm.ENV_UNFIT, 'F212N=1,F480M=0')
    monkeypatch.setenv(fm.ENV_UNFIT_RADIUS, 'abc')
    assert fm.unfit_params('F480M') == (0.0, None)
    with pytest.raises(ValueError, match=fm.ENV_UNFIT_RADIUS):
        fm.unfit_params('F212N')


def test_per_band_unfit_pairs_follow_the_per_band_kfac(monkeypatch):
    monkeypatch.setenv(fm.ENV_KFAC, 'F212N=0,F480M=3')
    monkeypatch.setenv(fm.ENV_UNFIT, '1')
    assert fm.unfit_params('F212N') == (0.0, None)       # mask off in this band
    assert fm.unfit_params('F480M') == pytest.approx((0.47, 5000.0))


def _rejected_rows(xy, flux, reason=None, wcs=None):
    """Rejected rows at mosaic pixels ``xy`` (one per exposure and star)."""
    wcs = wcs or _i2d_wcs()
    tbl = Table({'skycoord_fit': wcs.pixel_to_world(np.array([p[0] for p in xy], float),
                                                    np.array([p[1] for p in xy], float)),
                 'flux_fit': np.asarray(flux, float)})
    if reason is not None:
        tbl['reject_reason'] = reason
    return tbl


def _sky(xy):
    return _i2d_wcs().pixel_to_world(np.array([p[0] for p in xy], float),
                                     np.array([p[1] for p in xy], float))


def test_group_unfit_rejected_merges_the_exposures_of_one_star():
    # one star in three exposures (0.4 px = 25 mas apart), a second star 5 px away
    rows = _rejected_rows([(20.0, 20.0), (20.4, 20.0), (20.0, 20.4), (25.0, 20.0)],
                          [6000.0, 9000.0, 7000.0, 8000.0],
                          ['fit_quality_gate', 'implied_peak_gate', 'fit_quality_gate',
                           'fit_quality_gate'])
    got = fm.group_unfit_rejected(rows, None, 5000.0)
    assert len(got) == 2 and got.meta == {'n_groups': 2, 'n_modelled': 0, 'n_below_flux': 0}
    assert list(got['flux_fit']) == [9000.0, 8000.0]          # brightest first, largest flux
    assert list(got['n_rows']) == [3, 1]
    assert got['reject_reason'][0] == 'fit_quality_gate,implied_peak_gate'
    mean = _sky([(60.4 / 3, 60.4 / 3)])[0]
    centre = SkyCoord(got['ra'][0], got['dec'][0], unit='deg')
    assert centre.separation(mean).to('mas').value < 0.5


def test_group_unfit_rejected_leaves_out_the_modelled_and_the_faint_stars():
    rows = _rejected_rows([(10.0, 10.0), (30.0, 30.0), (50.0, 40.0), (60.0, 15.0)],
                          [2.0e4, 2.0e4, 4999.0, np.nan])
    # a model row 1.2 px = 76 mas from the second star, one 2 px = 126 mas from the first
    modelled = _sky([(31.2, 30.0), (12.0, 10.0)])
    got = fm.group_unfit_rejected(rows, modelled, 5000.0)
    assert len(got) == 1
    assert got.meta == {'n_groups': 4, 'n_modelled': 1, 'n_below_flux': 2}
    centre = SkyCoord(got['ra'][0], got['dec'][0], unit='deg')
    assert _sky([(10.0, 10.0)])[0].separation(centre).to('mas').value < 0.5


def test_group_unfit_rejected_groups_brightest_first():
    # a chain of three rows 1.3 px (82 mas) apart: the brightest takes its neighbour only
    rows = _rejected_rows([(20.0, 20.0), (21.3, 20.0), (22.6, 20.0)], [3e4, 1e4, 2e4])
    got = fm.group_unfit_rejected(rows, None, 0.0)
    assert list(got['n_rows']) == [2, 1] and list(got['flux_fit']) == [3e4, 2e4]


def test_group_unfit_rejected_of_no_rows_is_empty():
    got = fm.group_unfit_rejected(_rejected_rows([], []), None, 5000.0)
    assert len(got) == 0 and got.meta['n_groups'] == 0
    assert got.colnames == ['ra', 'dec', 'flux_fit', 'n_rows', 'reject_reason']


def _unfit_stars(xy, flux=None):
    sky = _sky(xy)
    return Table({'ra': sky.ra.deg, 'dec': sky.dec.deg,
                  'flux_fit': np.asarray(flux if flux is not None else [1e4] * len(xy), float),
                  'n_rows': np.ones(len(xy), int),
                  'reject_reason': np.array(['fit_quality_gate'] * len(xy), dtype='U64')})


def test_mask_residual_unfit_blanks_the_discs_and_writes_the_list(tmp_path):
    path = str(tmp_path / 'x_mergedcat_residual_i2d.fits')
    _write_i2d(path)
    got = fm.mask_residual_unfit(path, _unfit_stars([(20.0, 30.0), (200.0, 30.0)]), 0.47, 5000.0)
    radius = 0.47 / SCALE
    expected = _disk(20.0, 30.0, radius)
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        hdr = h['SCI'].header
        assert hdr['FPUNFN'] == 2 and hdr['FPUNFR'] == 0.47 and hdr['FPUNFF'] == 5000.0
    assert got['pixels'] == expected.sum() and got['finite'] == SHAPE[0] * SHAPE[1]
    assert got['stars'] == 2 and got['on_image'] == 1
    assert got['radius_px'] == pytest.approx(radius) and got['scale'] == pytest.approx(SCALE)
    assert got['list_path'] == str(tmp_path / 'x_mergedcat_residual_i2d'
                                   '_unfit_rejected_satstars.ecsv')
    listed = Table.read(got['list_path'], format='ascii.ecsv')
    assert list(listed['on_image']) == [True, False]
    assert np.allclose(listed['x'], [20.0, 200.0]) and np.allclose(listed['y'], [30.0, 30.0])
    assert np.allclose(listed['radius_px'], radius)
    assert listed.meta['radius_arcsec'] == 0.47 and listed.meta['flux_min'] == 5000.0


def test_mask_residual_unfit_of_no_star_keeps_the_image_and_writes_an_empty_list(tmp_path):
    path = str(tmp_path / 'y_i2d.fits')
    _write_i2d(path)
    got = fm.mask_residual_unfit(path, _unfit_stars([]), 0.47)
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0)
        assert h['SCI'].header['FPUNFN'] == 0 and 'FPUNFF' not in h['SCI'].header
    assert got['pixels'] == 0 and len(Table.read(got['list_path'])) == 0


def test_read_unfit_rejected_reads_every_rejected_row_of_the_observation(tmp_path):
    root = str(tmp_path)
    _write_cache(root, _satstars(_i2d_wcs(), [(50.0, 40.0)], [30.0]))
    # star 1 in two exposures, unflagged; star 2 under a consolidated row; star 3 under a
    # catalog row; star 4 too faint
    frame_a = _rejected_file(tmp_path, FRAME_A, 'm7',
                             [(10.0, 10.0), (50.0, 40.0), (30.0, 20.0), (60.0, 50.0)],
                             [20.0] * 4, flag=[False, True, False, False],
                             flux=[2e4, 3e4, 2e4, 100.0])
    frame_b = _rejected_file(tmp_path, FRAME_B, 'm7', [(10.2, 10.0)], [20.0], flag=None,
                             flux=[2.5e4])
    got = fm.read_unfit_rejected(root, 'F212N', PID, FIELD, _sky([(30.5, 20.0)]),
                                 phase='m7', frames=[frame_a, frame_b])
    assert len(got) == 1 and got['n_rows'][0] == 2 and got['flux_fit'][0] == 2.5e4
    assert got.meta == {'n_groups': 4, 'n_modelled': 2, 'n_below_flux': 1}
    # served on the frames' current WCS, not the one the files were written under
    centre = SkyCoord(got['ra'][0], got['dec'][0], unit='deg')
    assert _sky([(10.1, 10.0)])[0].separation(centre).to('mas').value < 0.5


def test_read_unfit_rejected_needs_the_flux_column(tmp_path):
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0])
    _write_cache(str(tmp_path), _satstars(_i2d_wcs(), [(50.0, 40.0)], [30.0]))
    with pytest.raises(fm.FootprintMaskUnavailable, match='flux_fit'):
        fm.read_unfit_rejected(str(tmp_path), 'F212N', PID, FIELD, None, phase='m7',
                               frames=[frame])


def test_read_unfit_rejected_without_rejected_files_or_cache_is_unavailable(tmp_path):
    with pytest.raises(fm.FootprintMaskUnavailable, match='no gate-rejected'):
        fm.read_unfit_rejected(str(tmp_path), 'F212N', PID, FIELD, None, phase='m7')
    frame = _rejected_file(tmp_path, FRAME_A, 'm7', [(10.0, 10.0)], [20.0], flux=[2e4])
    with pytest.raises(fm.FootprintMaskUnavailable, match='consolidated_satstar_catalog'):
        fm.read_unfit_rejected(str(tmp_path), 'F212N', PID, FIELD, None, phase='m7',
                               frames=[frame])


def _merged_rows_on_the_i2d():
    """Mosaic pixels of the merged catalog rows of ``_setup`` (same seed, its frames' WCS
    has CRPIX (32.5, 32.5), the test i2d (40.5, 30.5))."""
    rng = np.random.default_rng(5)
    px, py = rng.uniform(4, 60, 25), rng.uniform(4, 60, 25)
    return px + 8.0, py - 2.0


#: rejected rows of the render's first frame: an unmodelled bright star (two rows), a star on
#: a merged catalog row, and a faint star
def _unfit_of_build():
    mx, my = _merged_rows_on_the_i2d()
    k = int(np.argmin(np.hypot(mx - 40.0, my - 30.0)))
    return _rejected_rows([(12.0, 45.0), (12.3, 45.0), (mx[k], my[k]), (70.0, 10.0)],
                          [2e4, 1.5e4, 2e4, 3000.0], ['fit_quality_gate'] * 4)


def _assert_clear_of_the_models(root, xy):
    merged = Table.read(str(root / 'merged_f480m_m7.fits'))
    mx, my = _merged_rows_on_the_i2d()
    got = _i2d_wcs().world_to_pixel(SkyCoord(merged['ra'], merged['dec'], unit='deg'))
    assert np.allclose(got[0], mx, atol=1e-6) and np.allclose(got[1], my, atol=1e-6)
    for x, y in xy:
        assert np.hypot(mx - x, my - y).min() > 0.1 / SCALE
        assert min(np.hypot(30.0 - x, 25.0 - y), np.hypot(55.3 - x, 40.6 - y)) > 0.1 / SCALE


@pytest.mark.usefixtures('_registered_target')
def test_the_unfit_discs_blank_the_unmodelled_rejected_star_in_the_render(
        tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'u1', monkeypatch, capsys, rejected=_unfit_of_build(),
                       env=UNFIT_ON)
    _assert_clear_of_the_models(tmp_path / 'u1', [(12.15, 45.0)])
    r = [1.5 * math.sqrt(a / math.pi) + 1.0 for a in (20.0, 45.0)]
    expected = (_disk(30.0, 25.0, r[0]) | _disk(55.3, 40.6, r[1])
                | _disk(12.15, 45.0, 0.47 / SCALE))
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPUNFN'] == 1 and h['SCI'].header['FPMASKN'] == 2
    listed = Table.read(fm.unfit_list_path(path), format='ascii.ecsv')
    assert len(listed) == 1 and listed['n_rows'][0] == 2 and listed['flux_fit'][0] == 2e4
    assert listed['x'][0] == pytest.approx(12.15, abs=1e-6)
    assert ('within 0.47 arcsec of 1 star(s) whose satstar fits the gates rejected, with '
            'flux_fit >= 5000') in out
    assert '(3 rejected stars: 1 modelled, 1 fainter)' in out
    assert '[resid i2d unfit-rejected discs] NaN' in out and '1 on the image' in out


@pytest.mark.usefixtures('_registered_target')
def test_the_unfit_discs_follow_the_radius_and_flux_settings(tmp_path, monkeypatch, capsys):
    env = dict(UNFIT_ON, **{fm.ENV_UNFIT_RADIUS: '0.2', fm.ENV_UNFIT_FLUX_MIN: '1000'})
    path, out = _build(tmp_path / 'u2', monkeypatch, capsys, rejected=_unfit_of_build(),
                       env=env)
    _assert_clear_of_the_models(tmp_path / 'u2', [(12.15, 45.0), (70.0, 10.0)])
    r = [1.5 * math.sqrt(a / math.pi) + 1.0 for a in (20.0, 45.0)]
    expected = (_disk(30.0, 25.0, r[0]) | _disk(55.3, 40.6, r[1])
                | _disk(12.15, 45.0, 0.2 / SCALE) | _disk(70.0, 10.0, 0.2 / SCALE))
    with fits.open(path) as h:
        assert np.array_equal(np.isnan(h['SCI'].data), expected)
        assert h['SCI'].header['FPUNFN'] == 2 and h['SCI'].header['FPUNFF'] == 1000.0


@pytest.mark.usefixtures('_registered_target')
def test_the_unfit_discs_stay_out_of_the_image_while_the_switch_is_off(tmp_path, monkeypatch,
                                                                      capsys):
    path, out = _build(tmp_path / 'u3', monkeypatch, capsys, rejected=_unfit_of_build(),
                       env={fm.ENV_KFAC: '1.5', fm.ENV_MARGIN: '1'})
    with fits.open(path) as h:
        assert 'FPUNFN' not in h['SCI'].header
        assert not np.isnan(h['SCI'].data[45, 12])
    assert not os.path.exists(fm.unfit_list_path(path))
    assert 'unfit-rejected' not in out and fm.ENV_UNFIT not in out


@pytest.mark.usefixtures('_registered_target')
def test_a_band_pair_that_turns_the_render_band_off_leaves_no_discs(tmp_path, monkeypatch,
                                                                   capsys):
    # _build renders F480M
    path, out = _build(tmp_path / 'u7', monkeypatch, capsys, rejected=_unfit_of_build(),
                       env=dict(UNFIT_ON, **{fm.ENV_UNFIT: 'F212N=1,F480M=0'}))
    with fits.open(path) as h:
        assert 'FPUNFN' not in h['SCI'].header
        assert not np.isnan(h['SCI'].data[45, 12])
        assert h['SCI'].header['FPMASKN'] == 2
    assert not os.path.exists(fm.unfit_list_path(path))
    assert (f'mergedcat: {fm.ENV_UNFIT} F212N=1,F480M=0: the unfit-rejected discs are off '
            f'for F480M') in out
    assert '[resid i2d unfit-rejected discs]' not in out


@pytest.mark.usefixtures('_registered_target')
def test_a_band_pair_that_turns_the_render_band_on_paints_the_discs(tmp_path, monkeypatch,
                                                                   capsys):
    path, out = _build(tmp_path / 'u8', monkeypatch, capsys, rejected=_unfit_of_build(),
                       env=dict(UNFIT_ON, **{fm.ENV_UNFIT: 'F480M=1'}))
    with fits.open(path) as h:
        assert h['SCI'].header['FPUNFN'] == 1
        assert np.isnan(h['SCI'].data[45, 12])
    assert os.path.exists(fm.unfit_list_path(path))
    assert (f'mergedcat: {fm.ENV_UNFIT} F480M=1: the unfit-rejected discs are on '
            f'for F480M') in out


@pytest.mark.usefixtures('_registered_target')
def test_a_band_pair_that_names_another_band_only_says_so(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'u9', monkeypatch, capsys, rejected=_unfit_of_build(),
                       env=dict(UNFIT_ON, **{fm.ENV_UNFIT: 'F212N=1'}))
    with fits.open(path) as h:
        assert 'FPUNFN' not in h['SCI'].header
    assert (f'mergedcat: {fm.ENV_UNFIT} F212N=1: the unfit-rejected discs are off for '
            f'F480M (no pair names it)') in out


@pytest.mark.usefixtures('_registered_target')
def test_the_unfit_switch_does_nothing_while_the_mask_is_off(tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'u4', monkeypatch, capsys, rejected=_unfit_of_build(),
                       env={fm.ENV_UNFIT: 'maybe', fm.ENV_UNFIT_RADIUS: 'abc'})
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0) and 'FPUNFN' not in h['SCI'].header


@pytest.mark.usefixtures('_registered_target')
def test_an_unfit_typo_fails_before_any_residual_is_rendered(tmp_path, monkeypatch, capsys):
    written = []
    with pytest.raises(ValueError, match=fm.ENV_UNFIT_RADIUS):
        _build(tmp_path / 'u5', monkeypatch, capsys, rejected=_unfit_of_build(),
               env=dict(UNFIT_ON, **{fm.ENV_UNFIT_RADIUS: '0'}), written=written)
    assert written == []


@pytest.mark.usefixtures('_registered_target')
def test_the_unfit_discs_without_rejected_files_warn_and_keep_the_other_masks(
        tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'u6', monkeypatch, capsys, env=UNFIT_ON)
    with fits.open(path) as h:
        assert h['SCI'].header['FPMASKN'] == 2 and 'FPUNFN' not in h['SCI'].header
    assert ('WARNING mergedcat: resid i2d unfit-rejected discs skipped: no gate-rejected '
            'satstar files') in out


@pytest.mark.usefixtures('_registered_target')
def test_the_unfit_discs_leave_the_residual_i2d_of_an_earlier_pass_alone(
        tmp_path, monkeypatch, capsys):
    path, out = _build(tmp_path / 'u7', monkeypatch, capsys, rejected=_unfit_of_build(),
                       env=UNFIT_ON, iteration_label='m6')
    with fits.open(path) as h:
        assert np.all(h['SCI'].data == 1.0) and 'FPUNFN' not in h['SCI'].header
    assert not os.path.exists(fm.unfit_list_path(path))
