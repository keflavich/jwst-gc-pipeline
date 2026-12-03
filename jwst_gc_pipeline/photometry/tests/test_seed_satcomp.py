"""m7 i2d seed: the satstar-companion window (env ``M7_SEED_SATCOMP_*``, off
by default) adds the stars 1.5-4 saturated radii from an accepted satstar host
that the main daofind pass loses to its ``min_separation`` or roundness bound.

The synthetic image is unit-variance noise on a 0.031"/px grid with round
Gaussian stars of the F212N FWHM.  Host 1 at (80, 80) has a masked core of
radius 4 px (``sat_area`` = 16 pi, so r_sat = 4 px).  Its companion C
(amplitude 60) lies 10 px (2.5 r_sat) east, 5 px from the brighter star B
(amplitude 300), so a ``min_separation`` of 2.5 FWHM (the photutils >= 3.0
default) keeps B only.  The far star F lies 20 px (5 r_sat) north of host 1,
5 px from another bright star.  Host 2 at (40, 120) has the same core and six
knots (amplitude 80, elongated along y so that the tight main window skips
them) 12 px out at 30 + 60 k degrees, the six-fold pattern of a residual lobe.
"""
import inspect
import os

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from jwst_gc_pipeline.photometry import cataloging
from jwst_gc_pipeline.photometry.cataloging import (_SATCOMP_DEFAULTS,
                                                   _build_i2d_augmented_seed,
                                                   _daofind_emission_floor,
                                                   _m7_seed_satcomp_config,
                                                   _satcomp_detections,
                                                   _satcomp_hosts,
                                                   _satcomp_rotation_ratio,
                                                   _satcomp_window,
                                                   compute_local_noise_map)

N = 160
FWHM = 2.341            # F212N
HOST1 = (80.0, 80.0)
HOST2 = (40.0, 120.0)
RSAT = 4.0
C = (90.0, 80.0)
B = (90.0, 85.0)
F = (80.0, 100.0)
FB = (85.0, 100.0)
KNOTS = [(HOST2[0] + 12 * np.cos(np.radians(a)), HOST2[1] + 12 * np.sin(np.radians(a)))
         for a in (30, 90, 150, 210, 270, 330)]
ENV = ('M7_SEED_SATCOMP_FILTERS', 'M7_SEED_SATCOMP_RSAT', 'M7_SEED_SATCOMP_ROUND_MAX',
       'M7_SEED_SATCOMP_PROM_MIN', 'M7_SEED_SATCOMP_ROT_MIN')


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    for k in ENV:
        monkeypatch.delenv(k, raising=False)


def _wcs():
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [266.5, -28.8]
    w.wcs.crpix = [N / 2, N / 2]
    w.wcs.cdelt = [-0.031 / 3600, 0.031 / 3600]
    return w


def _blob(x0, y0, amp, q=1.0):
    yy, xx = np.mgrid[0:N, 0:N]
    s = FWHM / 2.3548
    return amp * np.exp(-((xx - x0) ** 2 / (2 * s ** 2) + (yy - y0) ** 2 / (2 * (s * q) ** 2)))


def _image(knots=True):
    rng = np.random.default_rng(7)
    img = rng.normal(0, 1, (N, N))
    img += _blob(*C, 60.0) + _blob(*B, 300.0)
    img += _blob(*F, 60.0) + _blob(*FB, 300.0)
    if knots:
        for k in KNOTS:
            img += _blob(*k, 80.0, 1.7)
    yy, xx = np.mgrid[0:N, 0:N]
    for h in (HOST1, HOST2):
        img[np.hypot(xx - h[0], yy - h[1]) <= RSAT] = np.nan
    return img


def _write(tmp_path, img):
    hdr = _wcs().to_header()
    det = os.path.join(tmp_path, 'det_i2d.fits')
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(img, header=hdr, name='SCI'),
                  fits.ImageHDU(np.ones_like(img), header=hdr, name='ERR'),
                  fits.ImageHDU(np.ones_like(img), header=hdr, name='WHT')]).writeto(det)
    prev = Table({'skycoord': _wcs().pixel_to_world([5.0], [5.0]), 'flux': [100.0]})
    ppath = os.path.join(tmp_path, 'prev_m6_vetted.fits')
    prev.write(ppath)
    hosts = Table({'skycoord_fit': _wcs().pixel_to_world([HOST1[0], HOST2[0], 150.0, 10.0],
                                                         [HOST1[1], HOST2[1], 150.0, 10.0]),
                   'flux_fit': [1e6, 1e6, -5.0, 1e6],
                   'sat_area': [np.pi * RSAT ** 2] * 3 + [0.0],
                   'position_only': [False, False, False, False]})
    hpath = os.path.join(tmp_path, 'f212n_consolidated_satstar_catalog.fits')
    hosts.write(hpath)
    return det, ppath, hpath


def _seed(tmp_path, satcomp):
    sub = os.path.join(str(tmp_path), 'on' if satcomp else 'off')
    os.makedirs(sub)
    det, prev, hpath = _write(sub, _image())
    out = _build_i2d_augmented_seed(det, prev, 'F212N', local_snr_min=5.0,
                                    satcomp=satcomp,
                                    satcomp_hosts_path=hpath if satcomp else None)
    t = Table.read(out)
    x, y = _wcs().world_to_pixel(t['skycoord'])
    return t, np.c_[x, y]


def _row(xy, pos, r=1.5):
    d = np.hypot(xy[:, 0] - pos[0], xy[:, 1] - pos[1])
    return int(np.argmin(d)) if len(d) and d.min() < r else None


# --------------------------------------------------------------- switches
def test_off_by_default():
    assert _m7_seed_satcomp_config('F212N') is None


@pytest.mark.parametrize('val', ['', '  ', ','])
def test_blank_band_list_is_off(monkeypatch, val):
    monkeypatch.setenv('M7_SEED_SATCOMP_FILTERS', val)
    assert _m7_seed_satcomp_config('F212N') is None


def test_band_list(monkeypatch):
    monkeypatch.setenv('M7_SEED_SATCOMP_FILTERS', ' f212n ')
    cfg = _m7_seed_satcomp_config('F212N')
    assert cfg == {'rsat': _SATCOMP_DEFAULTS['rsat'], 'round_max': 1.25,
                   'prom_min': 10.0, 'rot_min': 2.0}
    assert _m7_seed_satcomp_config('F480M') is None


def test_settings(monkeypatch):
    monkeypatch.setenv('M7_SEED_SATCOMP_FILTERS', 'F212N,F480M')
    monkeypatch.setenv('M7_SEED_SATCOMP_RSAT', '1.2, 3')
    monkeypatch.setenv('M7_SEED_SATCOMP_ROUND_MAX', '0.9')
    monkeypatch.setenv('M7_SEED_SATCOMP_PROM_MIN', '0')
    monkeypatch.setenv('M7_SEED_SATCOMP_ROT_MIN', '3')
    assert _m7_seed_satcomp_config('F480M') == {'rsat': (1.2, 3.0), 'round_max': 0.9,
                                                'prom_min': 0.0, 'rot_min': 3.0}


@pytest.mark.parametrize('name,val', [
    ('M7_SEED_SATCOMP_RSAT', '3,1.5'), ('M7_SEED_SATCOMP_RSAT', '0,2'),
    ('M7_SEED_SATCOMP_RSAT', '1.5'), ('M7_SEED_SATCOMP_RSAT', '1,2,3'),
    ('M7_SEED_SATCOMP_RSAT', 'a,b'), ('M7_SEED_SATCOMP_ROUND_MAX', '0'),
    ('M7_SEED_SATCOMP_ROUND_MAX', 'nan'), ('M7_SEED_SATCOMP_PROM_MIN', '-1'),
    ('M7_SEED_SATCOMP_ROT_MIN', 'x'), ('M7_SEED_SATCOMP_ROT_MIN', 'inf')])
def test_bad_values_raise_for_every_band(monkeypatch, name, val):
    monkeypatch.setenv('M7_SEED_SATCOMP_FILTERS', 'F212N')
    monkeypatch.setenv(name, val)
    with pytest.raises(ValueError, match=name):
        _m7_seed_satcomp_config('F212N')
    with pytest.raises(ValueError, match=name):
        _m7_seed_satcomp_config('F480M')


# --------------------------------------------------------------- pieces
def test_min_separation_passthrough():
    img = np.random.default_rng(3).normal(0, 1, (N, N)) + _blob(*C, 60.0) + _blob(*B, 300.0)
    mask = np.zeros((N, N), dtype=bool)
    nm = compute_local_noise_map(img, smooth_sigma_pix=3.0)
    kw = dict(roundlo=-1.0, roundhi=1.0, sharplo=0.2, sharphi=1.2)
    d0 = _daofind_emission_floor(img, nm, mask, FWHM, min_separation=0.0, **kw)
    xy0 = np.c_[cataloging._L._best_available_xy(d0)]
    assert _row(xy0, C, 1.0) is not None and _row(xy0, B, 1.0) is not None
    # the default call is the photutils default (2.5 FWHM from photutils 3.0)
    from photutils.detection import DAOStarFinder
    dd = _daofind_emission_floor(img, nm, mask, FWHM, **kw)
    ref = DAOStarFinder(threshold=float(np.nanmin(nm[np.isfinite(nm) & (nm > 0)])),
                        fwhm=FWHM, **kw)(img, mask=mask)
    assert len(dd) == len(ref)


def test_window():
    hx, hy, hr = np.array([0.0, 30.0]), np.array([0.0, 0.0]), np.array([4.0, 2.0])
    x = np.array([5.0, 7.0, 16.0, 17.0, 26.0, 33.0, 23.0])
    y = np.zeros(len(x))
    inwin, hosts = _satcomp_window(x, y, hx, hy, hr, 1.5, 4.0)
    # 5 (1.25 r_sat) inside the core zone; 7, 16 in; 17 beyond; 26 = 2 r_sat of host 2;
    # 33 = 1.5 r_sat of host 2; 23 is 3.5 r_sat of host 2 and 5.75 of host 1
    assert inwin.tolist() == [False, True, True, False, True, True, True]
    assert hosts[1].tolist() == [0] and hosts[4].tolist() == [1]
    # inside the lo zone of host 2 and the window of host 1: excluded
    inwin, _ = _satcomp_window([14.0], [0.0], hx, hy, np.array([4.0, 12.0]), 1.5, 4.0)
    assert not inwin[0]


def test_rotation_ratio():
    img = _image()
    img2 = np.where(np.isfinite(img), img, np.nan)
    assert _satcomp_rotation_ratio(img2, *C, *HOST1) > 10
    for k in KNOTS:
        assert _satcomp_rotation_ratio(img2, *k, *HOST2) < 1.5
    # every rotated sample masked: NaN
    blank = np.full((N, N), np.nan)
    blank[80, 90] = 5.0
    assert np.isnan(_satcomp_rotation_ratio(blank, 90.0, 80.0, *HOST1))


def test_hosts(tmp_path):
    _, _, hpath = _write(str(tmp_path), _image())
    hx, hy, hr = _satcomp_hosts(hpath, _wcs())
    # the non-positive-flux and the zero-area rows are dropped
    assert np.allclose(np.c_[hx, hy], [HOST1, HOST2], atol=1e-6)
    assert np.allclose(hr, RSAT)


def _detections(cfg):
    img = _image()
    mask = ~np.isfinite(img)
    data = np.where(mask, 0.0, img)
    nm = compute_local_noise_map(np.where(mask, np.nan, data), smooth_sigma_pix=3.0)
    hosts = (np.array([HOST1[0], HOST2[0]]), np.array([HOST1[1], HOST2[1]]),
             np.array([RSAT, RSAT]))
    det = _satcomp_detections(data, mask, np.ones((N, N)), nm, FWHM, hosts,
                              np.array([B]), cfg, sharplo=0.4, sharphi=1.2,
                              local_snr_min=5.0, match_px=max(1.0, 0.5 * FWHM))
    return det, np.c_[cataloging._L._best_available_xy(det)] if len(det) else np.zeros((0, 2))


def test_detections_keep_the_companion_and_drop_the_lobes():
    cfg = dict(_SATCOMP_DEFAULTS)
    det, xy = _detections(cfg)
    assert _row(xy, C) is not None
    assert np.all(det['seed_satcomp'])
    assert _row(xy, B) is None          # a main detection
    assert _row(xy, F) is None          # 5 r_sat from host 1
    assert all(_row(xy, k) is None for k in KNOTS)
    # without the rotation test the six knots come in
    det0, xy0 = _detections(dict(cfg, rot_min=0.0))
    assert all(_row(xy0, k) is not None for k in KNOTS)
    assert _row(xy0, C) is not None
    # a prominence floor above the companion drops it
    _, xyp = _detections(dict(cfg, prom_min=1e4))
    assert len(xyp) == 0


# --------------------------------------------------------------- seed builder
def test_builder_adds_the_companion_and_keeps_every_other_row(tmp_path):
    cfg = dict(_SATCOMP_DEFAULTS)
    off, xy_off = _seed(tmp_path, None)
    on, xy_on = _seed(tmp_path, cfg)
    assert 'seed_satcomp' not in off.colnames
    assert 'SATCOMP' not in off.meta and 'NSATCOMP' not in off.meta
    # every row of the switch-off table, unchanged and in order, then the window rows
    n = len(off)
    assert np.allclose(xy_on[:n], xy_off, atol=1e-6)
    assert np.array_equal(np.asarray(on['flux'][:n]), np.asarray(off['flux']))
    assert list(on['seed_origin'][:n]) == list(off['seed_origin'])
    assert not np.any(on['seed_satcomp'][:n])
    added = np.asarray(on['seed_satcomp'], dtype=bool)
    assert added.sum() == len(on) - n == on.meta['NSATCOMP']
    if _row(xy_off, C) is None:
        # the main pass lost the companion (photutils >= 3.0 min_separation)
        assert on.meta['NSATCOMP'] >= 1
    assert set(on['seed_origin'][added]) == {'i2d'}
    i = _row(xy_on, C)
    assert i is not None and on['seed_satcomp'][i] == (_row(xy_off, C) is None)
    assert on['flux'][i] > 0
    assert all(_row(xy_on[added], k) is None for k in KNOTS)
    assert on.meta['SATCOMP'] == 'rsat=1.5,4 round=1.25 prom=10 rot=2'


def test_builder_needs_the_host_catalog(tmp_path):
    det, prev, _ = _write(str(tmp_path), _image())
    with pytest.raises(ValueError, match='no host catalog'):
        _build_i2d_augmented_seed(det, prev, 'F212N', satcomp=dict(_SATCOMP_DEFAULTS))


def test_call_site_is_m7_only_and_checks_the_catalog():
    src = inspect.getsource(cataloging)
    assert "_satcomp = _m7_seed_satcomp_config(filt) if phase == 'm7' else None" in src
    assert 'satcomp=_satcomp, satcomp_hosts_path=_satcomp_hosts_path' in src
    i = src.index("_satcomp = _m7_seed_satcomp_config(filt) if phase == 'm7' else None")
    j = src.index('prev_seed = _build_i2d_augmented_seed(', i)
    block = src[i:j]
    # read and checked before the try that falls back to a seed without i2d detections
    assert 'raise FileNotFoundError' in block and 'try:' in block
    assert block.index('raise FileNotFoundError') < block.index('try:')
    assert block.count('try:') == 1
