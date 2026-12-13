"""m7 seed: the cross-band forced seed adds the rows of other bands' m6 vetted
catalogs that the band's seed misses where its detection image shows a source,
away from holes and outside the predicted footprint-mask discs of its saturated
rows.  Off by default.

The synthetic image is on the F212N grid (0.0315"/px, FWHM 2.341 px) with unit
noise and unit ERR.  The stars are Gaussians elongated 2.5x along y, so the i2d
daofind (tight roundness window only) does not detect them and every seed row
they get comes from the forced seed.
"""
import ast
import inspect
import os
import textwrap
import types

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from jwst_gc_pipeline.photometry import cataloging
from jwst_gc_pipeline.photometry.band_option import band_mopt
from jwst_gc_pipeline.photometry.cataloging import (_build_i2d_augmented_seed,
                                                   _crossband_forced_seeds,
                                                   _saturated_disc_radius_as)
from jwst_gc_pipeline.photometry.manual_defaults import MANUAL_DEFAULTS

N = 160
FWHM = 2.341               # F212N
SCALE = 0.0315
NAME = 'manual_m7_seed_crossband_forced_det_min'

STAR = (30.0, 30.0)        # amplitude 300: a forced seed at a floor of 100
FAINT = (30.0, 80.0)       # amplitude 50: below a floor of 100
SEEDED = (80.0, 30.0)      # amplitude 300, already a row of the seed
NEARSAT = (80.0, 80.0)     # amplitude 300, 6 px from a saturated own-band row
RIM = (130.0, 30.0)        # amplitude 300, 2 px left of a 10 x 10 hole
EMPTY = (130.0, 130.0)     # no star: an other-band row on blank sky
SAT = (86.0, 80.0)         # the saturated own-band row near NEARSAT
SAT_FLUX = 1e5             # predicted disc radius 1.583 * 1e5**0.186 + 2 = 10.5 px


def _wcs():
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [266.5, -28.8]
    w.wcs.crpix = [N / 2, N / 2]
    w.wcs.cdelt = [-SCALE / 3600, SCALE / 3600]
    return w


def _blob(x0, y0, amp, q=2.5):
    yy, xx = np.mgrid[0:N, 0:N]
    s = FWHM / 2.3548
    return amp * np.exp(-((xx - x0) ** 2 / (2 * s ** 2) + (yy - y0) ** 2 / (2 * (s * q) ** 2)))


def _image():
    rng = np.random.default_rng(5)
    img = rng.normal(0, 1, (N, N))
    for pos, amp in ((STAR, 300.0), (FAINT, 50.0), (SEEDED, 300.0), (NEARSAT, 300.0),
                     (RIM, 300.0)):
        img += _blob(*pos, amp)
    img[int(RIM[1]) - 5:int(RIM[1]) + 5, int(RIM[0]) + 2:int(RIM[0]) + 12] = np.nan
    return img


def _cat(path, positions, **cols):
    t = Table({'skycoord': _wcs().pixel_to_world(*np.array(positions, float).T),
               'flux': np.full(len(positions), 100.0), **cols})
    t.write(path)
    return path


def _run(tmp_path, det_min=100.0, others=None, sat_flag=True, satref=True, extra=None):
    os.makedirs(tmp_path, exist_ok=True)
    tp = str(tmp_path)
    hdr = _wcs().to_header()
    img = _image()
    hdus = [fits.PrimaryHDU(), fits.ImageHDU(img, header=hdr, name='SCI'),
            fits.ImageHDU(np.ones_like(img), header=hdr, name='ERR'),
            fits.ImageHDU(np.ones_like(img), header=hdr, name='WHT')]
    det = os.path.join(tp, 'det_i2d.fits')
    fits.HDUList(hdus).writeto(det)
    prev = _cat(os.path.join(tp, 'seed_m7_vetted.fits'), [SEEDED, (5.0, 5.0)])
    if others is None:
        others = [_cat(os.path.join(tp, 'f480m_m6_vetted.fits'),
                       [STAR, FAINT, SEEDED, NEARSAT, RIM, EMPTY, (500.0, 500.0)])]
    own = None
    if satref:
        own = _cat(os.path.join(tp, 'f212n_m6_vetted.fits'), [SAT, (150.0, 150.0)],
                   replaced_saturated=[sat_flag, False], is_saturated=[False, True])
        t = Table.read(own)
        t['flux'] = [SAT_FLUX, 10.0]
        t.write(own, overwrite=True)
    out = _build_i2d_augmented_seed(det, prev, 'F212N', local_snr_min=5.0,
                                    roundlo=-0.5, roundhi=0.5,
                                    crossband_forced_det_min=det_min,
                                    crossband_forced_paths=others,
                                    crossband_forced_satref_path=own, **(extra or {}))
    t = Table.read(out)
    x, y = _wcs().world_to_pixel(t['skycoord'])
    return t, np.c_[x, y]


def _row(xy, pos, r=1.0):
    d = np.hypot(xy[:, 0] - pos[0], xy[:, 1] - pos[1])
    return int(np.argmin(d)) if d.min() < r else None


def _forced(t):
    return np.asarray(t['seed_origin']).astype(str) == 'xband'


def test_default_is_off_and_wired():
    from jwst_gc_pipeline.photometry import crowdsource_catalogs_long as CL
    assert MANUAL_DEFAULTS[NAME] == 0.0
    src = inspect.getsource(CL)
    assert '"--manual-m7-seed-crossband-forced-det-min"' in src
    assert f'dest="{NAME}"' in src
    assert f"default=MANUAL_DEFAULTS['{NAME}']" in src


def test_off_leaves_the_seed_table_unchanged(tmp_path):
    a, _ = _run(tmp_path / 'a', det_min=0.0)
    b, _ = _run(tmp_path / 'b', det_min=0.0, others=[])
    assert 'XBDETMIN' not in a.meta
    assert not _forced(a).any()
    assert a.colnames == b.colnames and len(a) == len(b)
    assert np.all(np.asarray(a['skycoord'].ra) == np.asarray(b['skycoord'].ra))


def test_seeds_the_star_and_only_the_star(tmp_path):
    t, xy = _run(tmp_path)
    i = _row(xy, STAR)
    assert i is not None and _forced(t)[i]
    assert int(_forced(t).sum()) == 1
    assert t.meta['XBDETMIN'] == 100.0
    # blank sky, below the floor, inside a disc, beside a hole, off the image: no seed
    for pos in (EMPTY, FAINT, NEARSAT, RIM):
        assert _row(xy, pos) is None
    # the row that was a seed already stays one row
    assert _row(xy, SEEDED) is not None
    assert np.sum(np.hypot(xy[:, 0] - SEEDED[0], xy[:, 1] - SEEDED[1]) < FWHM) == 1


def test_forced_rows_carry_no_window_flags_and_a_psf_volume_flux(tmp_path):
    t, xy = _run(tmp_path, extra=dict(round_bright_max=1.5, data_i2d_path=None))
    i = _row(xy, STAR)
    assert not bool(t['seed_round_loose'][i]) and not bool(t['seed_round_bright'][i])
    img = _image()
    peak = np.nanmax(img[29:32, 29:32])
    assert t['flux'][i] == pytest.approx(peak * 2 * np.pi * (FWHM / 2.355) ** 2)


def test_floor_lets_the_faint_star_in(tmp_path):
    t, xy = _run(tmp_path, det_min=30.0)
    assert _row(xy, FAINT) is not None and _forced(t)[_row(xy, FAINT)]


def test_disc_gate_reads_the_saturated_flag(tmp_path):
    t, xy = _run(tmp_path, sat_flag=False)
    i = _row(xy, NEARSAT)
    assert i is not None and _forced(t)[i]


def test_no_own_band_catalog_gives_no_forced_seed(tmp_path):
    t, _ = _run(tmp_path, satref=False)
    assert not _forced(t).any()
    assert t.meta['XBDETMIN'] == 100.0


def test_rows_of_two_bands_give_one_seed(tmp_path):
    tp = str(tmp_path)
    os.makedirs(tp, exist_ok=True)
    a = _cat(os.path.join(tp, 'f405n_m6_vetted.fits'), [STAR])
    b = _cat(os.path.join(tp, 'f480m_m6_vetted.fits'), [(STAR[0] + 0.6, STAR[1])])
    t, xy = _run(tmp_path / 'run', others=[a, b])
    assert int(_forced(t).sum()) == 1


def test_disc_radius():
    r = _saturated_disc_radius_as(np.array([np.nan, -1.0, 1e3, 1e5, 3e4, 1e6]), 'f212n') / SCALE
    assert r[0] == pytest.approx(2.0) and r[1] == pytest.approx(2.0)
    assert r[2] == pytest.approx(1.583 * 1e3 ** 0.186 + 2)
    assert r[3] == pytest.approx(1.583 * 1e5 ** 0.186 + 2)
    # the power law is 12.8 px at 3e4, above the 8 px tier; at 1e6 it is 22.7 px,
    # below the 25 px tier
    assert r[4] == pytest.approx(1.583 * 3e4 ** 0.186 + 2)
    assert r[5] == pytest.approx(25.0)
    with pytest.raises(ValueError, match='no saturated-disc fit for F480M'):
        _saturated_disc_radius_as(np.ones(1), 'F480M')


def test_helper_refuses_a_band_without_a_disc_fit(tmp_path):
    img = np.zeros((10, 10))
    with pytest.raises(ValueError):
        _crossband_forced_seeds(img, np.zeros_like(img, bool), _wcs(), 'F480M', 2.57, 0.063,
                                100.0, [], _wcs().pixel_to_world([1.0], [1.0]), None)


def test_band_values():
    opts = types.SimpleNamespace(**{NAME: 'F212N=100'})
    assert band_mopt(opts, NAME, 'F212N') == 100.0
    assert band_mopt(opts, NAME, 'F480M') == 0.0


def test_pipeline_reads_the_floor_of_the_band_before_the_try():
    """run_manual_pipeline reads the floor of the band and checks the band outside the try
    whose except falls back to the seed without i2d detections (a bad value or a band
    without a disc fit must stop the run), and hands the builder the other bands' m6
    vetted catalogs and the band's own."""
    tree = ast.parse(textwrap.dedent(inspect.getsource(cataloging.run_manual_pipeline)))
    (call,) = [c for c in ast.walk(tree) if isinstance(c, ast.Call)
               and getattr(c.func, 'id', None) == '_build_i2d_augmented_seed']
    kw = {k.arg: ast.unparse(k.value) for k in call.keywords}
    assert kw['crossband_forced_det_min'] == '_xb_det'
    assert kw['crossband_forced_paths'] == '_xb_other'
    assert kw['crossband_forced_satref_path'] == '_xb_own'
    (read,) = [n for n in ast.walk(tree) if isinstance(n, ast.Assign)
               and any(getattr(t, 'id', None) == '_xb_det' for t in n.targets)]
    assert "band_mopt(opts_phase, 'manual_m7_seed_crossband_forced_det_min', filt" in ast.unparse(read)
    (guard,) = [t for t in ast.walk(tree) if isinstance(t, ast.Try)
                and 'i2d-augmented seed failed' in ast.unparse(t.handlers[0])]
    assert any(n is call for stmt in guard.body for n in ast.walk(stmt))
    assert not any(n is read for stmt in guard.body for n in ast.walk(stmt))
    checks = [c for c in ast.walk(tree) if isinstance(c, ast.Call)
              and getattr(c.func, 'id', None) == '_saturated_disc_radius_as']
    assert checks and not any(n is c for c in checks for stmt in guard.body
                              for n in ast.walk(stmt))
    (other,) = [n for n in ast.walk(tree) if isinstance(n, ast.Assign)
                and any(getattr(t, 'id', None) == '_xb_other' for t in n.targets)
                and isinstance(n.value, ast.ListComp)]
    assert '_f != filt' in ast.unparse(other) and '_m == module' in ast.unparse(other)
