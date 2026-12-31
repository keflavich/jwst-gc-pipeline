"""The post-merge cleanup and mosaics that miss part of their frames (#1512).

``_clean_offfov_dups_and_offfield`` calls a row off-field when it lies outside
the data i2d.  gc-treasury o040, o041 and o100 had mosaics laid out at the raw
pointing, up to 20" from the frames, so real stars measured on those frames were
dropped (19379 F212N rows in the o040 m7 merge).  Given the merge's own frames, a
row that lies on one of them is in the field, whatever the mosaic says.
"""
import inspect

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from jwst_gc_pipeline.photometry import cataloging as C

PIXSCALE = 0.063 / 3600.0
RA0, DEC0 = 266.70, -28.55
N = 400                                    # 25.2" on a side


def _image(path, dec_offset_arcsec=0., shape=(N, N)):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crpix = [shape[1] / 2 + 0.5, shape[0] / 2 + 0.5]
    w.wcs.crval = [RA0, DEC0 + dec_offset_arcsec / 3600.]
    w.wcs.cdelt = [-PIXSCALE, PIXSCALE]
    hdu = fits.ImageHDU(np.zeros(shape, 'f4'), header=w.to_header(), name='SCI')
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)
    return str(path)


def _table(offsets, flux, replaced):
    off = np.asarray(offsets, float)
    sc = SkyCoord(RA0 * u.deg + off[:, 0] * u.arcsec / np.cos(np.deg2rad(DEC0)),
                  DEC0 * u.deg + off[:, 1] * u.arcsec)
    return Table({'skycoord': sc, 'flux': np.asarray(flux, float),
                  'satstar_nframes': np.ones(len(off)),
                  'replaced_saturated': np.asarray(replaced, bool)})


# The mosaic spans +-12.6"; the frame sits 10" higher and spans -2.6" to 22.6".
IN, STRIP, AWAY = (0., 5.), (0., 20.), (0., 40.)


@pytest.fixture
def images(tmp_path):
    return _image(tmp_path / 'data_i2d.fits'), _image(tmp_path / 'frame_crf.fits', 10.)


def _clean(table, images, tmp_path, **kwargs):
    kwargs.setdefault('frames', [images[1]])
    out, ndup, noff = C._clean_offfov_dups_and_offfield(
        table, 'F480M', images[0], str(tmp_path), **kwargs)
    return list(np.asarray(out['flux'])), ndup, noff


def test_a_star_on_a_frame_is_not_off_field(images, tmp_path):
    t = _table([IN, STRIP, AWAY], [1., 2., 3.], [False] * 3)
    assert _clean(t, images, tmp_path) == ([1., 2.], 0, 1)


def test_without_frames_the_mosaic_alone_decides(images, tmp_path):
    t = _table([IN, STRIP, AWAY], [1., 2., 3.], [False] * 3)
    assert _clean(t, images, tmp_path, frames=None) == ([1.], 0, 2)


def test_a_satstar_pair_on_a_frame_gets_the_in_field_rule(images, tmp_path):
    """0.64" apart: the 1.0" off-FOV collapse would make them one star.  The
    in-field rule keeps two that one exposure fit side by side, and keeps the
    brighter of two that none did."""
    pair = [STRIP, (0.64, 20.)]
    t = _table(pair, [2., 3.], [True, True])
    both = SkyCoord(t['skycoord'])
    assert _clean(t, images, tmp_path) == ([2., 3.], 0, 0)
    assert _clean(t, images, tmp_path, cofit_positions=[both]) == ([2., 3.], 0, 0)
    assert _clean(t, images, tmp_path,
                  cofit_positions=[both[:1], both[1:]]) == ([3.], 1, 0)


def test_a_satstar_pair_on_no_frame_still_collapses(images, tmp_path):
    t = _table([AWAY, (0.64, 40.)], [2., 3.], [True, True])
    both = SkyCoord(t['skycoord'])
    kept, ndup, noff = _clean(t, images, tmp_path, cofit_positions=[both])
    assert len(kept) == 1 and (ndup, noff) == (1, 0)


def test_inert_when_the_mosaic_covers_its_frames(tmp_path):
    """The frame is the mosaic's own field: every row gets the same verdict."""
    images = _image(tmp_path / 'data_i2d.fits'), _image(tmp_path / 'frame_crf.fits')
    rng = np.random.default_rng(3)
    off = rng.uniform(-20., 20., (400, 2))
    t = _table(off, np.arange(400.), rng.random(400) < 0.3)
    with_frames = _clean(t, images, tmp_path)
    assert with_frames == _clean(t, images, tmp_path, frames=None)
    assert with_frames[1] and with_frames[2]        # both mechanisms had work


@pytest.mark.parametrize('x, y, on', [
    (500., 500., True),
    (-0.3, 500., True), (-0.7, 500., False),            # left
    (1031.3, 500., True), (1031.7, 500., False),        # right
    (500., -0.3, True), (500., -0.7, False),            # lower
    (500., 1023.3, True), (500., 1023.7, False)])       # upper
def test_a_frame_ends_at_the_outer_edge_of_its_pixels(tmp_path, x, y, on):
    """A MIRI frame, 1032 px wide and 1024 px high.  Pixel centres are at whole
    numbers, so the array spans -0.5 to 1031.5 in x and -0.5 to 1023.5 in y."""
    frame = _image(tmp_path / 'frame_crf.fits', shape=(1024, 1032))
    coords = WCS(fits.getheader(frame, 'SCI')).pixel_to_world([x], [y])
    assert C._on_any_frame(coords, [frame]).tolist() == [on]


def test_the_merge_passes_its_frames_except_in_cutout_runs():
    """A ``--cutout-region`` mosaic is smaller than its frames by design."""
    src = inspect.getsource(C.run_manual_pipeline)
    call = src[src.index('_clean_offfov_dups_and_offfield('):]
    call = ' '.join(call[:call.index('if _ndup or _noff')].split())
    assert ("frames=(None if getattr(options, 'cutout_region', '') "
            "else frame_cache.get((module, filt)))") in call
