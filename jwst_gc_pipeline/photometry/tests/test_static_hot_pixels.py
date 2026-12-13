"""The static hot-pixel list (``static_hot_pixels``, env ``STATIC_HOT_PIXEL_MASK``,
off by default): the switch, the shipped v1 lists, the build rule, the per-frame
scope, and the hand-over to the mosaic builders through
``single_exposure_event_masks``."""
import math
import os

import numpy as np
import pytest
from astropy.io import fits

import jwst_gc_pipeline.photometry.crowdsource_catalogs_long as L
from jwst_gc_pipeline.photometry import single_exposure_events as se
from jwst_gc_pipeline.photometry import static_hot_pixels as shp

ENV = shp.ENV_STATIC
#: the other switches of ``single_exposure_event_masks``; unset so only the list acts
OTHER_SWITCHES = ('SINGLE_EXPOSURE_EVENT_MASK', 'SINGLE_EXPOSURE_EVENT_RAMP',
                  'NEGATIVE_PIXEL_MASK_NSIGMA', 'NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA',
                  'POSITIVE_SPIKE_MASK_MIN_EXCESS', 'POSITIVE_SPIKE_MASK_MAX_UNUSABLE')
NPIX = 48
#: listed: JUMP_DET and 150 MJy/sr over the 5x5 median in 4 of 5 exposures
HOT = (7, 11)
#: JUMP_DET and 150 MJy/sr in 3 of 5 exposures, below the 0.8 fraction
WARM = (30, 20)
#: 300 MJy/sr in every exposure but never JUMP_DET
NOJUMP = (20, 35)
#: JUMP_DET in every exposure, 60 MJy/sr: below the excess threshold
FAINT = (40, 5)

#: the diag100 class-A pixels of the e9 F480M masked leftovers, (x, y) zero-based
CLASS_A = {'nrcalong': [(308, 1824), (336, 102), (338, 512), (1709, 85), (1909, 1413)],
           'nrcblong': [(72, 901), (379, 1903), (1845, 234)]}


@pytest.fixture(autouse=True)
def _clean(monkeypatch):
    monkeypatch.delenv(ENV, raising=False)
    for name in OTHER_SWITCHES:
        monkeypatch.delenv(name, raising=False)
    shp.load_list.cache_clear()
    L._EVENT_MASK_CACHE.clear()
    yield
    shp.load_list.cache_clear()
    L._EVENT_MASK_CACHE.clear()


def _crf(path, k, detector='NRCALONG', filt='F480M', pupil='CLEAR', npix=NPIX):
    """A crf-like file: flat sky with noise, and the four test pixels of exposure
    ``k`` (0-4)."""
    rng = np.random.default_rng(k)
    sci = (20.0 + rng.normal(0.0, 1.0, (npix, npix))).astype(np.float32)
    dq = np.zeros((npix, npix), dtype=np.uint32)

    def put(xy, excess, jump):
        x, y = xy
        if x < npix and y < npix:
            sci[y, x] += excess
            if jump:
                dq[y, x] |= shp.JUMP_DET
    put(HOT, 150.0, k != 2)            # 4 of 5
    put(WARM, 150.0, k in (0, 1, 3))   # 3 of 5
    put(NOJUMP, 300.0, False)
    put(FAINT, 60.0, True)
    primary = fits.PrimaryHDU()
    primary.header.update({'DETECTOR': detector, 'FILTER': filt, 'PUPIL': pupil,
                           'PROGRAM': '99999', 'DATE-OBS': f'2026-01-0{k + 1}'})
    hdus = fits.HDUList([primary, fits.ImageHDU(sci, name='SCI'),
                         fits.ImageHDU(np.ones_like(sci), name='ERR'),
                         fits.ImageHDU(dq, name='DQ')])
    hdus['SCI'].header['BUNIT'] = 'MJy/sr'
    hdus.writeto(path)
    return os.fspath(path)


def _frames(tmp_path, n=5, **kw):
    return [_crf(tmp_path / f'jw99999_{k:05d}_crf.fits', k, **kw) for k in range(n)]


def _subdir(tmp_path, name):
    path = tmp_path / name
    path.mkdir()
    return path


@pytest.fixture
def built_v1(tmp_path, monkeypatch):
    """A data directory with a ``v1`` list of NRCALONG built from five frames."""
    frames = _frames(_subdir(tmp_path, 'in'))
    data = tmp_path / 'data'
    assert shp.main(['--version', 'v1', '--out', os.fspath(data / 'v1')] + frames) == 0
    monkeypatch.setattr(shp, 'DATA_DIR', os.fspath(data))
    shp.load_list.cache_clear()
    return frames


# --- the switch ------------------------------------------------------------------

@pytest.mark.parametrize('value', [None, '', '  ', '0', 'false', 'No', 'OFF'])
def test_switch_off(monkeypatch, value):
    if value is not None:
        monkeypatch.setenv(ENV, value)
    assert shp.static_hot_pixel_version() is None


@pytest.mark.parametrize('value', ['1', 'true', ' Yes ', 'ON', 'v1', 'V1'])
def test_switch_on_selects_v1(monkeypatch, value):
    monkeypatch.setenv(ENV, value)
    assert shp.static_hot_pixel_version() == 'v1'


@pytest.mark.parametrize('value', ['maybe', 'v99', '2'])
def test_switch_typo_or_unknown_version_raises_naming_the_variable(monkeypatch, value):
    monkeypatch.setenv(ENV, value)
    with pytest.raises(ValueError, match=ENV):
        shp.static_hot_pixel_version()


# --- the shipped v1 lists ----------------------------------------------------------

@pytest.mark.parametrize('detector, n_rows', [('nrcalong', 100), ('nrcblong', 50)])
def test_shipped_v1_lists(detector, n_rows):
    assert shp.DEFAULT_VERSION in shp.available_versions()
    tbl = shp.load_list(detector, 'v1')
    assert len(tbl) == n_rows
    meta = tbl.meta
    assert meta['detector'] == detector.upper()
    assert meta['filters'] == ['F480M']
    assert meta['programs'] == ['10678']
    assert meta['n_exposures'] == 30 and len(meta['exposures']) == 30
    assert meta['min_count'] == 24 and meta['min_excess'] == 100.0
    assert meta['box'] == 5 and meta['jump_bit'] == 4
    assert meta['shape'] == [2048, 2048]
    assert np.all(tbl['n_counted'] >= 24) and np.all(tbl['n_counted'] <= 30)
    assert np.all(tbl['n_jump'] >= tbl['n_counted'])
    assert np.all(tbl['mean_excess'] >= 100.0)
    listed = set(zip(tbl['x'].tolist(), tbl['y'].tolist()))
    assert len(listed) == n_rows
    assert set(CLASS_A[detector]) <= listed


def test_no_list_for_a_short_wave_detector():
    assert shp.load_list('NRCA1', 'v1') is None


# --- the build rule ------------------------------------------------------------------

def test_build_lists_the_jump_and_excess_pixel_of_at_least_the_fraction(tmp_path):
    frames = _frames(tmp_path)
    tables = shp.build_lists(frames, 'v7')
    assert list(tables) == ['NRCALONG']
    tbl = tables['NRCALONG']
    assert [(int(r['x']), int(r['y'])) for r in tbl] == [HOT]
    row = tbl[0]
    assert row['n_counted'] == 4 and row['n_jump'] == 4
    # 150 above a ~20 MJy/sr sky, minus the noise of the 5x5 median
    assert row['mean_excess'] == pytest.approx(150.0, abs=3.0)
    assert tbl.meta['min_count'] == math.ceil(0.8 * 5) == 4
    assert tbl.meta['filters'] == ['F480M'] and tbl.meta['programs'] == ['99999']
    assert tbl.meta['date_obs_first'] == '2026-01-01'
    assert tbl.meta['date_obs_last'] == '2026-01-05'
    assert tbl.meta['version'] == 'v7' and tbl.meta['shape'] == [NPIX, NPIX]
    assert str(tbl['mean_excess'].unit) == 'MJy / sr'


def test_build_lower_fraction_adds_the_three_of_five_pixel(tmp_path):
    tbl = shp.build_lists(_frames(tmp_path), 'v7', min_fraction=0.6)['NRCALONG']
    assert sorted((int(r['x']), int(r['y'])) for r in tbl) == sorted([HOT, WARM])


def test_build_groups_by_detector(tmp_path):
    a = _frames(_subdir(tmp_path, 'a'))
    b = _frames(_subdir(tmp_path, 'b'), detector='NRCBLONG')
    tables = shp.build_lists(a + b, 'v7')
    assert sorted(tables) == ['NRCALONG', 'NRCBLONG']
    assert all(t.meta['n_exposures'] == 5 for t in tables.values())


def test_build_refuses_mixed_shapes(tmp_path):
    frames = _frames(tmp_path, n=2) + [_crf(tmp_path / 'small_crf.fits', 3, npix=32)]
    with pytest.raises(ValueError, match='SCI'):
        shp.build_lists(frames, 'v7')


def test_cli_refuses_a_bad_version_label(tmp_path):
    with pytest.raises(SystemExit):
        shp.main(['--version', 'latest', '--out', os.fspath(tmp_path), 'x.fits'])


# --- the per-frame scope -----------------------------------------------------------------

def test_frame_mask_scope(built_v1):
    hdr = fits.getheader(built_v1[0], 0)
    mask, why = shp.frame_mask(hdr, (NPIX, NPIX), 'v1')
    assert why == '' and mask.sum() == 1 and mask[HOT[1], HOT[0]]
    other = hdr.copy()
    other['DETECTOR'] = 'NRCBLONG'
    assert shp.frame_mask(other, (NPIX, NPIX), 'v1') == (None, 'detector')
    other = hdr.copy()
    other['FILTER'], other['PUPIL'] = 'F444W', 'F405N'     # an F405N exposure
    assert shp.frame_mask(other, (NPIX, NPIX), 'v1') == (None, 'filter')
    assert shp.frame_mask(hdr, (NPIX, NPIX - 1), 'v1') == (None, 'shape')


# --- the hand-over to the mosaic builders -----------------------------------------------

def test_event_masks_off_by_default(built_v1):
    assert L.single_exposure_event_masks(built_v1) == {}


def test_event_masks_carry_the_list_and_skip_out_of_scope_frames(
        built_v1, tmp_path, monkeypatch, capsys):
    monkeypatch.setenv(ENV, 'v1')
    other = _crf(tmp_path / 'other_band_crf.fits', 0, filt='F444W', pupil='F405N')
    masks = L.single_exposure_event_masks(built_v1 + [other])
    assert sorted(masks) == sorted(built_v1)
    for m in masks.values():
        assert m.sum() == 1 and m[HOT[1], HOT[0]]
    out = capsys.readouterr().out
    assert 'static hot pixels: list v1, 5 px set to DO_NOT_USE in 5 of 6 frames' in out
    assert '1 of another filter' in out and ENV in out


def test_masked_copies_set_do_not_use_on_the_listed_pixel(built_v1, tmp_path,
                                                         monkeypatch):
    monkeypatch.setenv(ENV, '1')
    masks = L.single_exposure_event_masks(built_v1)
    copies = L._event_masked_copies(built_v1, masks,
                                    os.fspath(_subdir(tmp_path, 'copies')))
    for src, dst in zip(built_v1, copies):
        assert dst != src
        dq_in = fits.getdata(src, 'DQ')
        dq_out = fits.getdata(dst, 'DQ')
        assert dq_out[HOT[1], HOT[0]] & se.DO_NOT_USE
        changed = (dq_out != dq_in)
        assert changed.sum() == 1 and changed[HOT[1], HOT[0]]
