"""The SATURATED negative-pixel mask (env ``NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA``,
off by default, scoped by env ``NEGATIVE_PIXEL_MASK_SATURATED_FILTERS`` to F212N
when unset): the pixel test, the two switches, and the masks that
``single_exposure_event_masks`` hands to the mosaic builders."""
import numpy as np
import pytest
from astropy.io import fits

import jwst_gc_pipeline.photometry.crowdsource_catalogs_long as L
from jwst_gc_pipeline.photometry import single_exposure_events as se

NPIX = 40
ERR = 2.0
JUMP_DET = 4


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    for name in (se.ENV_FLAG, se.ENV_NEGATIVE, se.ENV_NEGATIVE_SAT,
                 se.ENV_NEGATIVE_SAT_FILTERS):
        monkeypatch.delenv(name, raising=False)
    L._EVENT_MASK_CACHE.clear()
    yield
    L._EVENT_MASK_CACHE.clear()


# --- the pixel test -------------------------------------------------------------

def _arrays():
    sci = np.full((6, 6), 10.0)
    err = np.full((6, 6), ERR)
    dq = np.zeros((6, 6), np.int64)
    return sci, err, dq


def test_a_saturated_pixel_twenty_err_below_zero_is_masked_at_ten():
    sci, err, dq = _arrays()
    sci[2, 2] = -20 * ERR
    dq[2, 2] = se.SATURATED | JUMP_DET        # the snowball disc
    mask = se.saturated_negative_pixel_mask(sci, err, dq, 10.0)
    assert mask.dtype == bool and mask.shape == sci.shape
    assert list(zip(*np.nonzero(mask))) == [(2, 2)]
    assert not se.saturated_negative_pixel_mask(sci, err, dq, 30.0).any()  # the limit is the argument


def test_a_positive_saturated_core_is_never_masked():
    sci, err, dq = _arrays()
    sci[1:4, 1:4] = 5e4                       # a star's saturated core keeps a positive rate
    dq[1:4, 1:4] = se.SATURATED
    sci[4, 4] = 0.0                           # zero is not below -nsigma ERR either
    dq[4, 4] = se.SATURATED
    for nsigma in (0.0, 5.0, 10.0):
        assert not se.saturated_negative_pixel_mask(sci, err, dq, nsigma).any()


def test_the_saturated_mask_leaves_unflagged_and_do_not_use_pixels_alone():
    sci, err, dq = _arrays()
    sci[1, 1] = -100 * ERR                    # unflagged: negative_pixel_mask's pixel
    sci[2, 2] = -100 * ERR
    dq[2, 2] = se.SATURATED | se.DO_NOT_USE   # already dropped
    sci[3, 3] = -100 * ERR
    dq[3, 3] = se.SATURATED
    err[3, 3] = 0.0                           # no usable ERR
    sci[4, 4] = np.nan
    dq[4, 4] = se.SATURATED
    before = sci.copy()
    assert not se.saturated_negative_pixel_mask(sci, err, dq, 10.0).any()
    assert np.array_equal(sci, before, equal_nan=True)     # the input is not changed


def test_include_saturated_widens_negative_pixel_mask_to_the_saturated_pixels():
    sci, err, dq = _arrays()
    sci[1, 1] = -100 * ERR
    sci[2, 2] = -100 * ERR
    dq[2, 2] = se.SATURATED
    sci[3, 3] = -100 * ERR
    dq[3, 3] = se.DO_NOT_USE
    assert list(zip(*np.nonzero(se.negative_pixel_mask(sci, err, dq, 50.0)))) == [(1, 1)]
    wide = se.negative_pixel_mask(sci, err, dq, 50.0, include_saturated=True)
    assert list(zip(*np.nonzero(wide))) == [(1, 1), (2, 2)]


# --- the switches -------------------------------------------------------------------

@pytest.mark.parametrize('value, expected', [
    (None, None), ('', None), ('  ', None), ('0', None),
    ('10', 10.0), (' 5 ', 5.0), ('1e1', 10.0),
])
def test_saturated_nsigma_values(monkeypatch, value, expected):
    if value is not None:
        monkeypatch.setenv(se.ENV_NEGATIVE_SAT, value)
    assert se.negative_saturated_nsigma() == expected


@pytest.mark.parametrize('value', ['ten', 'nan', 'inf', '-10', '10 sigma'])
def test_saturated_nsigma_typo_raises_naming_the_variable(monkeypatch, value):
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, value)
    with pytest.raises(ValueError, match=se.ENV_NEGATIVE_SAT):
        se.negative_saturated_nsigma()


def test_the_saturated_switch_is_independent_of_the_unflagged_one(monkeypatch):
    monkeypatch.setenv(se.ENV_NEGATIVE, '50')
    assert se.negative_saturated_nsigma() is None
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    assert (se.negative_pixel_nsigma(), se.negative_saturated_nsigma()) == (50.0, 10.0)


@pytest.mark.parametrize('value, expected', [
    (None, ('F212N',)), ('', ('F212N',)), ('  ', ('F212N',)),
    ('F212N', ('F212N',)), ('f212n, F187N', ('F212N', 'F187N')),
    ('F480M F150W2', ('F480M', 'F150W2')),
])
def test_scope_values(monkeypatch, value, expected):
    if value is not None:
        monkeypatch.setenv(se.ENV_NEGATIVE_SAT_FILTERS, value)
    assert se.negative_saturated_filters() == expected


@pytest.mark.parametrize('value', ['F212', 'all', 'F212N;F480M', 'nrca1'])
def test_scope_typo_raises_naming_the_variable(monkeypatch, value):
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT_FILTERS, value)
    with pytest.raises(ValueError, match=se.ENV_NEGATIVE_SAT_FILTERS):
        se.negative_saturated_filters()


# --- the masks of the mosaic builders -------------------------------------------------

def _frame(path, band, defects=(), pupil='CLEAR'):
    """A crf-like file of ``band`` (SCI + ERR + DQ, FILTER/PUPIL in the primary
    header) with ``defects``: (x, y, value in ERR, dq) pixels written over a
    flat 10 MJy/sr sky."""
    sci = np.full((NPIX, NPIX), 10.0, dtype='float32')
    dq = np.zeros((NPIX, NPIX), dtype=np.uint32)
    for x, y, value, bits in defects:
        sci[y, x] = value * ERR
        dq[y, x] = bits
    primary = fits.PrimaryHDU()
    if band is not None:
        primary.header['FILTER'] = band
        primary.header['PUPIL'] = pupil
    fits.HDUList([primary,
                  fits.ImageHDU(sci, name='SCI'),
                  fits.ImageHDU(np.full((NPIX, NPIX), ERR, dtype='float32'), name='ERR'),
                  fits.ImageHDU(dq, name='DQ')]).writeto(path)
    return str(path)


SNOWBALL = (20, 12, -20.0, se.SATURATED | JUMP_DET)
CORE = (5, 30, 5000.0, se.SATURATED)


def test_switch_off_keeps_the_saturated_negative_pixel(tmp_path):
    files = [_frame(tmp_path / 'a_crf.fits', 'F212N', [SNOWBALL, CORE])]
    assert L.single_exposure_event_masks(files) == {}


def test_switch_on_masks_the_snowball_pixel_and_keeps_the_core(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    files = [_frame(tmp_path / 'a_crf.fits', 'F212N', [SNOWBALL, CORE]),
             _frame(tmp_path / 'b_crf.fits', 'F212N', [CORE])]
    masks = L.single_exposure_event_masks(files)
    assert list(masks) == [files[0]]
    assert masks[files[0]].sum() == 1 and masks[files[0]][12, 20]
    out = capsys.readouterr().out
    assert ('saturated negative pixels: 1 px below -10 ERR in 1 of 2 frames in '
            'scope (F212N; 2 frames given) set to DO_NOT_USE' in out)


def test_an_f480m_frame_is_untouched_under_the_default_scope(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    files = [_frame(tmp_path / 'a_crf.fits', 'F480M', [SNOWBALL])]
    assert L.single_exposure_event_masks(files) == {}
    assert '0 px below -10 ERR in 0 of 0 frames in scope (F212N; 1 frames given)' \
        in capsys.readouterr().out
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT_FILTERS, 'F480M')
    masks = L.single_exposure_event_masks(files)
    assert list(masks) == files and masks[files[0]][12, 20]


def test_the_scope_reads_the_pupil_wheel_band(tmp_path, monkeypatch):
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT_FILTERS, 'F405N')
    files = [_frame(tmp_path / 'a_crf.fits', 'F444W', [SNOWBALL], pupil='F405N')]
    assert list(L.single_exposure_event_masks(files)) == files


def test_a_frame_without_a_bandpass_raises_naming_the_variable(tmp_path, monkeypatch):
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    files = [_frame(tmp_path / 'a_crf.fits', None, [SNOWBALL])]
    with pytest.raises(ValueError, match=se.ENV_NEGATIVE_SAT):
        L.single_exposure_event_masks(files)


def test_bad_values_raise_naming_the_variable(tmp_path, monkeypatch):
    files = [_frame(tmp_path / 'a_crf.fits', 'F212N', [SNOWBALL])]
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, 'ten')
    with pytest.raises(ValueError, match=se.ENV_NEGATIVE_SAT):
        L.single_exposure_event_masks(files)
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT_FILTERS, 'F212')
    with pytest.raises(ValueError, match=se.ENV_NEGATIVE_SAT_FILTERS):
        L.single_exposure_event_masks(files)


def test_both_negative_masks_are_one_mask_per_frame_with_their_own_limits(tmp_path,
                                                                         monkeypatch):
    monkeypatch.setenv(se.ENV_NEGATIVE, '50')
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    defects = [SNOWBALL,                             # SATURATED, -20 ERR: the new switch
               (30, 30, -20.0, 0),                   # unflagged, -20 ERR: inside 50
               (33, 3, -80.0, 0)]                    # unflagged, -80 ERR: the old switch
    files = [_frame(tmp_path / 'a_crf.fits', 'F212N', defects)]
    mask = L.single_exposure_event_masks(files)[files[0]]
    assert list(zip(*np.nonzero(mask))) == [(3, 33), (12, 20)]


def test_the_cache_follows_the_saturated_switch_and_scope(tmp_path, monkeypatch):
    files = [_frame(tmp_path / 'a_crf.fits', 'F212N', [SNOWBALL])]
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    first = L.single_exposure_event_masks(files)
    assert list(first) == files
    assert L.single_exposure_event_masks(files) is first
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '30')
    assert L.single_exposure_event_masks(files) == {}
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT, '10')
    monkeypatch.setenv(se.ENV_NEGATIVE_SAT_FILTERS, 'F480M')
    assert L.single_exposure_event_masks(files) == {}
