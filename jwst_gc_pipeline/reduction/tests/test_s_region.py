"""A frame's ``S_REGION`` must follow its GWCS, and a mosaic must cover its frames.

Regression for #1512.  The reduction moved each frame's GWCS and FITS WCS onto
the refcat and left ``S_REGION`` at the raw pointing.  jwst's resample lays the
mosaic grid out from ``S_REGION``, so gc-treasury o040, o041 and o100, which
were moved by 6" to 20", got mosaics that miss part of their frames, and
cataloging deleted the stars there.
"""
import ast
import io
import json
import os
import pathlib

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

pytest.importorskip('jwst')

from jwst_gc_pipeline.reduction import image_roll_wcs as irw  # noqa: E402
from jwst_gc_pipeline.reduction import s_region as sr  # noqa: E402
from jwst_gc_pipeline.reduction.fits_wcs_sync import sync_header_to_gwcs  # noqa: E402
from jwst_gc_pipeline.reduction.tests.test_roll_correction import _synthetic_frame  # noqa: E402

REDUCTION = pathlib.Path(sr.__file__).resolve().parent
SHIFT = 20.3                                    # arcsec, the o040 tie


def _gwcs(path):
    from jwst.datamodels import ImageModel
    with ImageModel(path) as m:
        return m.meta.wcs


def _frame(path, shift=0., stale=True):
    """A frame moved by ``shift`` arcsec in Dec, as ``fix_alignment`` moves it.

    ``stale``: with the ``S_REGION`` the writers left behind before #1512.
    """
    from astropy import units as u
    from jwst.assign_wcs.util import update_s_region_imaging
    from jwst.datamodels import ImageModel
    from jwst.tweakreg.utils import adjust_wcs
    path = _synthetic_frame(path)
    with ImageModel(path) as m:
        update_s_region_imaging(m)
        raw = m.meta.wcsinfo.s_region
        m.data = np.arange(64. * 64.).reshape(64, 64)
        if shift:
            m.meta.wcs = adjust_wcs(m.meta.wcs, delta_dec=shift * u.arcsec)
        ww = m.meta.wcs
        m.save(path)
    with fits.open(path, mode='update') as h:
        sync_header_to_gwcs(h['SCI'].header, ww, (64, 64))
        if stale:
            h['SCI'].header['S_REGION'] = raw
    return path


def _footprint(path, inset=0.):
    """Outer corners of the array through the GWCS, (4, 2) deg."""
    lo, hi = -0.5 + inset, 63.5 - inset
    g = _gwcs(path)
    return np.column_stack(g(np.array([lo, lo, hi, hi]), np.array([lo, hi, hi, lo]),
                             with_bounding_box=False))


def _dist_mas(a, b):
    """Distance from each vertex of ``a`` to the nearest vertex of ``b``."""
    d = np.hypot((a[:, None, 0] - b[None, :, 0]) * np.cos(np.radians(b[None, :, 1])),
                 a[:, None, 1] - b[None, :, 1]) * 3.6e6
    return d.min(axis=1)


def _s_region(path):
    return fits.getheader(path, 'SCI')['S_REGION']


def _mosaic(path, frames, trim=0):
    """An i2d-like TAN mosaic that covers ``frames`` with 2 px to spare, minus
    ``trim`` px at its lower edge."""
    corners = np.vstack([_footprint(f) for f in frames])
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = corners.mean(axis=0)
    w.wcs.cdelt = [-0.031 / 3600, 0.031 / 3600]
    w.wcs.crpix = [1, 1]
    xy = w.all_world2pix(corners, 0)
    lo, hi = np.floor(xy.min(axis=0)) - 2, np.ceil(xy.max(axis=0)) + 2
    w.wcs.crpix = 1 - lo - np.array([0, trim])
    nx, ny = (hi - lo + 1).astype(int) - np.array([0, trim])
    hdu = fits.ImageHDU(np.zeros((ny, nx), 'f4'), header=w.to_header(), name='SCI')
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path, overwrite=True)
    return str(path)


# --------------------------------------------------------------------------
# the writers
# --------------------------------------------------------------------------

def test_a_moved_frame_gets_the_footprint_of_its_gwcs(tmp_path):
    fn = _frame(tmp_path / 'a_destreak.fits', shift=SHIFT, stale=False)
    corners = sr.s_region_vertices(_s_region(fn))
    assert corners.shape == (4, 2)
    assert _dist_mas(corners, _footprint(fn)).max() < 1e-2      # mas
    raw = _frame(tmp_path / 'b_destreak.fits', shift=0., stale=False)
    assert sr.s_region_shift_arcsec(_s_region(raw), _s_region(fn)) == pytest.approx(
        SHIFT, abs=1e-3)


def test_sync_adds_no_s_region_to_a_header_without_one(tmp_path):
    fn = _frame(tmp_path / 'a_destreak.fits')
    hdr = fits.Header()
    sync_header_to_gwcs(hdr, _gwcs(fn), (64, 64))
    assert 'S_REGION' not in hdr and 'CRVAL1' in hdr


def test_the_footprint_leaves_the_gwcs_alone(tmp_path):
    """Without a bounding box the footprint is that of the array.  stcal sets a
    box on such a GWCS; the frame's own GWCS must not pick that up."""
    g = _gwcs(_frame(tmp_path / 'a_destreak.fits'))
    g.bounding_box = None
    narrow = np.column_stack(g(np.array([-0.5, -0.5, 31.5, 31.5]),
                               np.array([-0.5, 63.5, 63.5, -0.5])))
    assert _dist_mas(sr.s_region_vertices(sr.s_region_from_gwcs(g, (64, 32))),
                     narrow).max() < 1e-2
    assert g.bounding_box is None


def test_roll_tool_rotates_s_region_once(tmp_path, monkeypatch):
    """``rotate_frame`` used to rotate the keyword itself.  Now that the sync
    sets it, a second rotation would show up as a double roll."""
    fn = _frame(tmp_path / 'x_destreak.fits', shift=SHIFT, stale=False)
    before = _s_region(fn)
    with fits.open(fn, mode='update') as h:
        h['SCI'].header['RAOFFSET'], h['SCI'].header['DEOFFSET'] = 0., SHIFT
    monkeypatch.setattr(irw, 'release_targets', lambda roots: frozenset())  # no scan of /orange
    irw.rotate_frame(fn, 200., (266.85 + 200 / 3600., -28.34), visit_key='10678-135-001',
                     table_sha='abc')
    assert sr.s_region_shift_arcsec(before, _s_region(fn)) > 0.05
    assert _dist_mas(sr.s_region_vertices(_s_region(fn)), _footprint(fn)).max() < 1e-2


def test_shift_is_a_distance_on_the_sky():
    """At Dec 60 deg, 0.72" of RA across the RA = 0 line is 0.36" of sky."""
    a = 'POLYGON ICRS  359.9999 60 359.9999 60.01 359.98 60.01 359.98 60'
    b = 'POLYGON ICRS  0.0001 60 359.9999 60.01 359.98 60.01 359.98 60'
    assert sr.s_region_shift_arcsec(a, b) == pytest.approx(0.36, abs=1e-6)
    assert sr.s_region_shift_arcsec(a, a) == 0.


# --------------------------------------------------------------------------
# frames already on disk
# --------------------------------------------------------------------------

def _cards(header):
    return [str(c) for c in header.cards if c.keyword != 'S_REGION']


def _raw_data(path):
    """The bytes of every HDU's data block, as they are on disk."""
    out = {}
    with fits.open(path) as h, open(path, 'rb') as f:
        for i, hdu in enumerate(h):
            info = hdu.fileinfo()
            f.seek(info['datLoc'])
            out[i, hdu.name] = f.read(info['datSpan'])
    return out


def test_refresh_changes_s_region_and_nothing_else(tmp_path):
    """The GWCS and the FITS WCS keywords must stay bit-identical: rebuild 2
    refuses a frame whose WCS fingerprint moved by more than 0.1 mas."""
    fn = _frame(tmp_path / 'a_destreak.fits', shift=SHIFT)
    y, x = np.mgrid[0:64:3, 0:64:3]
    sky0 = _gwcs(fn)(x, y)
    data0 = _raw_data(fn)
    with fits.open(fn) as h:
        cards0 = [_cards(hdu.header) for hdu in h]
        fits_sky0 = WCS(h['SCI'].header).all_pix2world(x.ravel(), y.ravel(), 0)

    changed = sr.refresh_s_region([fn], label='test')
    assert changed == {fn: pytest.approx(SHIFT, abs=1e-3)}
    assert _dist_mas(sr.s_region_vertices(_s_region(fn)), _footprint(fn)).max() < 1e-2

    data1 = _raw_data(fn)
    assert ('ASDF' in {name for _, name in data0}) and data0 == data1
    with fits.open(fn) as h:
        assert [_cards(hdu.header) for hdu in h] == cards0
        fits_sky1 = WCS(h['SCI'].header).all_pix2world(x.ravel(), y.ravel(), 0)
    sky1 = _gwcs(fn)(x, y)
    for a, b in ((sky0, sky1), (fits_sky0, fits_sky1)):
        assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


def test_jwst_reads_the_refreshed_value(tmp_path):
    """``S_REGION`` is stored in the SCI header and in the ASDF tree.  Only the
    header is rewritten, so pin that both readers resample uses take it, and that
    saving the model carries it into the tree."""
    import asdf
    from jwst.datamodels import ImageModel, ModelLibrary
    fn = _frame(tmp_path / 'a_destreak.fits', shift=SHIFT)
    stale = _s_region(fn)
    sr.refresh_s_region([fn])
    new = _s_region(fn)
    assert new != stale
    asn = tmp_path / 'asn.json'
    asn.write_text(json.dumps({'asn_id': 'a3001', 'asn_pool': 'none', 'products': [
        {'name': 'p', 'members': [{'expname': fn, 'exptype': 'science'}]}]}))
    library = ModelLibrary(str(asn), on_disk=True)
    assert library.read_metadata(0)['meta.wcsinfo.s_region'] == new
    with ImageModel(fn) as m:
        assert m.meta.wcsinfo.s_region == new
        m.save(str(tmp_path / 'resaved.fits'))
    with fits.open(tmp_path / 'resaved.fits') as h:
        tree = io.BytesIO(h['ASDF'].data.tobytes())
    with asdf.open(tree) as af:
        assert af['meta']['wcsinfo']['s_region'] == new


def test_refresh_does_not_rewrite_a_frame_that_agrees(tmp_path):
    fn = _frame(tmp_path / 'a_destreak.fits', shift=SHIFT)
    assert list(sr.refresh_s_region([fn, fn])) == [fn]
    before = os.stat(fn)
    assert sr.refresh_s_region([fn]) == {}
    after = os.stat(fn)
    assert (before.st_ino, before.st_mtime_ns) == (after.st_ino, after.st_mtime_ns)


def test_refresh_leaves_a_released_hard_link_alone(tmp_path):
    fn = _frame(tmp_path / 'a_destreak.fits', shift=SHIFT)
    released = str(tmp_path / 'released.fits')
    os.link(fn, released)
    kept = pathlib.Path(released).read_bytes()
    sr.refresh_s_region([fn])
    assert pathlib.Path(released).read_bytes() == kept
    assert _s_region(fn) != _s_region(released)


def test_refresh_writes_a_missing_s_region(tmp_path):
    fn = _frame(tmp_path / 'a_destreak.fits', shift=SHIFT, stale=False)
    want = _s_region(fn)
    with fits.open(fn, mode='update') as h:
        del h['SCI'].header['S_REGION']
    sr.refresh_s_region([fn])
    assert _s_region(fn) == want


def test_a_frame_without_a_gwcs_is_an_error(tmp_path):
    fn = tmp_path / 'plain.fits'
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(np.zeros((4, 4)), name='SCI')]).writeto(fn)
    with pytest.raises(ValueError, match='no GWCS'):
        sr.refresh_s_region([str(fn)])


# --------------------------------------------------------------------------
# the mosaic check
# --------------------------------------------------------------------------

def test_a_mosaic_that_covers_its_frames_passes(tmp_path):
    frames = [_frame(tmp_path / 'a_destreak.fits'),
              _frame(tmp_path / 'b_destreak.fits', shift=3.)]
    assert sr.assert_mosaic_covers_frames(_mosaic(tmp_path / 'i2d.fits', frames),
                                          frames) == 0.


def test_a_cropped_mosaic_raises_and_names_the_frame(tmp_path):
    """Trim 12 px where the mosaic had 2 px to spare: 10 px of frame are lost."""
    frames = [_frame(tmp_path / 'a_destreak.fits'),
              _frame(tmp_path / 'b_destreak.fits', shift=3.)]
    mosaic = _mosaic(tmp_path / 'i2d.fits', frames, trim=12)
    with pytest.raises(sr.MosaicCoverageError, match='1 of its 2 frames.*a_destreak'):
        sr.assert_mosaic_covers_frames(mosaic, frames, label='merged')
    shape = fits.getdata(mosaic, 'SCI').shape
    over = [sr.frame_overhang_px(f, WCS(fits.getheader(mosaic, 'SCI')), shape)
            for f in frames]
    assert 8 < over[0] < 12 and over[1] == 0.


@pytest.mark.parametrize('side', ['left', 'right', 'lower', 'upper'])
def test_the_check_sees_every_edge(tmp_path, side):
    frame = _frame(tmp_path / 'a_destreak.fits')
    mosaic = _mosaic(tmp_path / 'i2d.fits', [frame])
    cut = 14
    with fits.open(mosaic, mode='update') as h:
        d, hdr = h['SCI'].data, h['SCI'].header
        h['SCI'].data = {'left': d[:, cut:], 'right': d[:, :-cut],
                         'lower': d[cut:], 'upper': d[:-cut]}[side].copy()
        hdr['CRPIX1'] -= cut if side == 'left' else 0
        hdr['CRPIX2'] -= cut if side == 'lower' else 0
    with pytest.raises(sr.MosaicCoverageError, match='1 of its 1 frames'):
        sr.assert_mosaic_covers_frames(mosaic, [frame])


def test_the_check_tolerates_a_few_pixels(tmp_path):
    frames = [_frame(tmp_path / 'a_destreak.fits')]
    mosaic = _mosaic(tmp_path / 'i2d.fits', frames, trim=5)
    worst = sr.assert_mosaic_covers_frames(mosaic, frames)
    assert 0 < worst < sr.MOSAIC_OVERHANG_TOL_PX
    with pytest.raises(sr.MosaicCoverageError):
        sr.assert_mosaic_covers_frames(mosaic, frames, tol_px=worst / 2)


def test_a_non_finite_footprint_is_a_failure(tmp_path, monkeypatch):
    """``max(0., nan)`` is 0., which would read as a frame that fits."""
    frame = _frame(tmp_path / 'a_destreak.fits')
    mosaic = _mosaic(tmp_path / 'i2d.fits', [frame])
    real = _gwcs(frame)

    class OneBadCorner:
        bounding_box = real.bounding_box

        def __call__(self, x, y):
            ra, dec = (np.array(v, float) for v in real(x, y))
            ra[0] = np.nan
            return ra, dec

    sr.assert_mosaic_covers_frames(mosaic, [frame])
    monkeypatch.setattr(sr, 'gwcs_from_file', lambda path: OneBadCorner())
    with pytest.raises(ValueError, match='non-finite footprint'):
        sr.assert_mosaic_covers_frames(mosaic, [frame])


def test_a_module_mosaic_is_judged_on_its_own_frames(tmp_path):
    """An nrca mosaic does not cover the nrcb frames, and must not be asked to."""
    nrca = _frame(tmp_path / 'a_destreak.fits')
    nrcb = _frame(tmp_path / 'b_destreak.fits', shift=50.)
    mosaic = _mosaic(tmp_path / 'nrca_i2d.fits', [nrca])
    sr.assert_mosaic_covers_frames(mosaic, [nrca], label='nrca')
    with pytest.raises(sr.MosaicCoverageError):
        sr.assert_mosaic_covers_frames(mosaic, [nrca, nrcb], label='merged')


# --------------------------------------------------------------------------
# the drivers
# --------------------------------------------------------------------------

def _call_name(node):
    f = node.func
    return f.attr if isinstance(f, ast.Attribute) else getattr(f, 'id', None)


@pytest.mark.parametrize('driver, n_passes', [
    ('PipelineRerunNIRCAM-LONG.py', 2), ('PipelineRerunNIRISS.py', 1),
    ('PipelineMIRI.py', 1)])
def test_every_image3_call_is_refreshed_before_and_checked_after(driver, n_passes):
    """Read from the source, as test_merged_image3_outlier_policy.py does:
    importing the drivers starts CRDS and running them needs real exposures."""
    tree = ast.parse((REDUCTION / driver).read_text())
    calls = sorted(((n.lineno, _call_name(n), n) for n in ast.walk(tree)
                    if isinstance(n, ast.Call)
                    and (_call_name(n) in ('refresh_s_region', 'assert_mosaic_covers_frames')
                         or (_call_name(n) == 'call'
                             and ast.unparse(n.func).endswith('Image3Pipeline.call')))),
                   key=lambda c: c[0])
    names = [name for _, name, _ in calls]
    assert names == ['refresh_s_region', 'call', 'assert_mosaic_covers_frames'] * n_passes
    for k in range(n_passes):
        refresh, _, check = (c[2] for c in calls[3 * k:3 * k + 3])
        # both look at the frames of this pass
        assert ast.unparse(refresh.args[0]) in ast.unparse(check.args[1])


def test_every_module_that_moves_a_frame_syncs_its_header():
    """``adjust_wcs`` and assignments to ``meta.wcs`` are how the reduction moves
    a frame; a module that does either must go through ``sync_header_to_gwcs``,
    which is where ``S_REGION`` is set."""
    movers = []
    for path in sorted(REDUCTION.glob('*.py')):
        tree = ast.parse(path.read_text())
        moves = any(isinstance(n, ast.Assign)
                    and any(ast.unparse(t).endswith('meta.wcs') for t in n.targets)
                    for n in ast.walk(tree))
        if not moves:
            continue
        movers.append(path.name)
        assert any(isinstance(n, ast.Call) and _call_name(n) == 'sync_header_to_gwcs'
                   for n in ast.walk(tree)), path.name
    assert {'PipelineRerunNIRCAM-LONG.py', 'PipelineMIRI.py', 'PipelineRerunNIRISS.py',
            'filter_frame_correction.py', 'image_roll_wcs.py',
            'roman_tie_wcs.py'} <= set(movers)


# --------------------------------------------------------------------------
# end to end through jwst's own resample
# --------------------------------------------------------------------------

@pytest.mark.crds
def test_resample_covers_moved_frames_once_s_region_is_refreshed(tmp_path):
    """Two dithers moved by the same 40 px: with the stale keyword the mosaic
    misses part of both, after the refresh it holds them."""
    from stdatamodels.jwst.datamodels import ImageModel
    from jwst_gc_pipeline.photometry import crowdsource_catalogs_long as L
    from jwst_gc_pipeline.photometry.tests.test_cutout_mosaic_wcs import (
        _fits_imaging_gwcs, _write_frame)

    files = []
    for i, dither in enumerate((0., 7.)):
        fn = _write_frame(str(tmp_path / f'jw06151001001_02101_0000{i + 1}_nrcalong_crf.fits'),
                          dither_x=dither, seed=i)
        with ImageModel(fn) as m:
            raw = m.meta.wcsinfo.s_region
            m.data = np.random.default_rng(i).normal(1., 0.1, m.data.shape).astype('f4')
            m.meta.wcs = _fits_imaging_gwcs(crpix=(60. + dither, 20.))
            m.save(fn)
        assert _s_region(fn) == raw
        files.append(fn)

    cropped = L._resample_to_i2d(files, str(tmp_path), 'stale', crop_to_data=False)
    with pytest.raises(sr.MosaicCoverageError, match='2 of its 2 frames'):
        sr.assert_mosaic_covers_frames(cropped, files)

    assert set(sr.refresh_s_region(files)) == set(files)
    full = L._resample_to_i2d(files, str(tmp_path), 'fresh', crop_to_data=False)
    assert sr.assert_mosaic_covers_frames(full, files) < 1.
