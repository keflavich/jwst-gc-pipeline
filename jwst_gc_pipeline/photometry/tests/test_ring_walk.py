"""Fits that walked onto a neighbour's Airy ring (``photometry/ring_walk.py``).

A bright star with a ring at 5 px, and fainter stars around it.  The table of
fits is written by hand for the unit tests; the pass tests run the real free fit
(``cataloging._manual_phot_pass``) on the same scene, where a faint seed near
the ring does walk onto it.
"""
import types

import numpy as np
import pytest
from astropy.nddata import NDData
from astropy.table import Table
from photutils.psf import GriddedPSFModel

from jwst_gc_pipeline.photometry import cataloging as C
from jwst_gc_pipeline.photometry import crowdsource_catalogs_long as L
from jwst_gc_pipeline.photometry import ring_walk as RW
from jwst_gc_pipeline.photometry.manual_defaults import MANUAL_DEFAULTS
from jwst_gc_pipeline.photometry.tests.test_group_qfit_vetting import (
    _nearest, _parse)

SHAPE = (101, 101)
SKY = 5.0
ANNULUS = (6, 10)
BRIGHT = (50.0, 50.0, 1.0e5)
R_RING = 5.0


def _psf():
    """Gaussian core plus a ring of ``R_RING`` px holding 6% of the light."""
    ov = 4
    n = 25 * ov + 1
    c = (n - 1) / 2
    yy, xx = np.mgrid[:n, :n]
    r = np.hypot(xx - c, yy - c) / ov
    core = np.exp(-r ** 2 / (2 * 1.05 ** 2))
    # clumps on the ring, as the hexagonal mirror gives
    ring = np.exp(-(r - R_RING) ** 2 / (2 * 0.8 ** 2)) * (
        1 + 0.9 * np.cos(6 * np.arctan2(yy - c, xx - c)))
    p = 0.94 * core / core.sum() + 0.06 * ring / ring.sum()
    psf = GriddedPSFModel(NDData((p * ov ** 2)[None],
                                 meta={'grid_xypos': [(0, 0)], 'oversampling': ov}))
    psf.flux.min = 0
    return psf


PSF = _psf()


def _render(sources, shape=SHAPE):
    yy, xx = np.mgrid[:shape[0], :shape[1]].astype(float)
    image = np.zeros(shape)
    for x, y, f in sources:
        stamp = (np.abs(xx - x) <= 10.5) & (np.abs(yy - y) <= 10.5)
        image[stamp] += PSF.evaluate(xx[stamp], yy[stamp], f, x, y)
    return image


def _table(rows):
    """Rows of (x_init, y_init, x_fit, y_fit, flux)."""
    a = np.array(rows, float)
    t = Table({k: a[:, i] for i, k in enumerate(
        ('x_init', 'y_init', 'x_fit', 'y_fit', 'flux_fit'))})
    t['flux_err'], t['local_bkg'], t['qfit'] = 77.0, 88.0, 0.99
    return t


def _refit(rows, stars, bad=None, params=RW.RingWalkParams(), **cols):
    t = _table(rows)
    for k, v in cols.items():
        t[k] = v
    before = t.copy()

    def model_of(keep):
        return _render([(r['x_fit'], r['y_fit'], r['flux_fit']) for r in t[keep]])

    data = _render(stars) + SKY
    if bad is not None:
        data[bad] = 1e6
    drop, info = RW.refit_ring_walks(
        t, data, model_of=model_of, error=np.ones(SHAPE),
        excluded=np.zeros(SHAPE, bool) if bad is None else bad, psf_model=PSF,
        annulus=ANNULUS, params=params)
    return t, before, drop, info


# a star 9 px from the bright one; its fit ended on the ring at 5 px, with the
# ring's flux in the 5x5 box (~2% of the bright star)
STAR = (59.0, 50.0, 300.0)
RING_FIT = (59.0, 50.0, 55.0, 50.0, 2000.0)
BRIGHT_FIT = (50.1, 49.9) + BRIGHT


def test_ring_fit_goes_back_to_its_star():
    t, before, drop, info = _refit([BRIGHT_FIT, RING_FIT], [BRIGHT, STAR])
    assert info == dict(n_walk=1, n_ring=1, n_refit=1, n_duplicate=0)
    assert not drop.any()
    row = t[1]
    assert (row['x_fit'], row['y_fit']) == (59.0, 50.0)
    np.testing.assert_allclose(row['flux_fit'], 300.0, rtol=0.02)
    assert row['ring_walk_refit'] and row['forced_refit']
    assert abs(row['ring_walk_ratio']) < 0.1
    # error, background and qfit describe the refit, not the ring fit
    assert 0 < row['flux_err'] < 10
    np.testing.assert_allclose(row['local_bkg'], SKY, atol=0.3)
    assert row['qfit'] < 0.1
    # the bright star is untouched and marked as not tested
    for name in before.colnames:
        assert t[name][0] == before[name][0], name
    assert np.isnan(t['ring_walk_ratio'][0]) and not t['ring_walk_refit'][0]


def test_fit_that_walked_to_a_real_star_is_kept():
    # the seed lay 3 px from a star that no other fit holds
    star = (55.0, 50.0, 2000.0)
    fit = (58.0, 50.0) + star
    t, before, drop, info = _refit([BRIGHT_FIT, fit], [BRIGHT, star])
    assert info == dict(n_walk=1, n_ring=0, n_refit=0, n_duplicate=0)
    assert not drop.any()
    np.testing.assert_allclose(t['ring_walk_ratio'][1], 1.0, atol=0.05)
    for name in before.colnames:
        assert np.array_equal(t[name], before[name]), name


@pytest.mark.parametrize('dx, dy, tested', [
    (1.99, 0, 0), (2.0, 0, 0), (2.01, 0, 1), (0, 2.01, 1), (1.5, 1.5, 1)])
def test_only_fits_beyond_the_limit_are_tested(dx, dy, tested):
    fit = (55.0 + dx, 50.0 + dy, 55.0, 50.0, 2000.0)
    t, before, _, info = _refit([BRIGHT_FIT, fit], [BRIGHT])
    assert info['n_walk'] == tested == info['n_ring']
    if not tested:
        assert t['x_fit'][1] == before['x_fit'][1]


@pytest.mark.parametrize('limit, ring', [(0.45, 0), (0.55, 1)])
def test_flux_ratio_limit(limit, ring):
    # half of the fitted flux belongs to a real star at the end position
    fit = (59.0, 50.0, 55.0, 50.0, 2000.0)
    t, _, _, info = _refit([BRIGHT_FIT, fit], [BRIGHT, (55.0, 50.0, 1000.0)],
                           params=RW.RingWalkParams(max_flux_ratio=limit))
    np.testing.assert_allclose(t['ring_walk_ratio'][1], 0.5, atol=0.02)
    assert info['n_ring'] == ring


def test_brighter_walker_is_removed_before_the_fainter_one_is_judged():
    """Both fits moved; the brighter ended on the star, the fainter on that
    star's ring.  Neither is in the first subtraction."""
    bright = (47.0, 50.0) + BRIGHT                       # walked 3 px, a star
    t, _, _, info = _refit([RING_FIT, bright], [BRIGHT, STAR])
    assert info['n_walk'] == 2 and info['n_ring'] == 1
    assert list(t['ring_walk_refit']) == [True, False]
    np.testing.assert_allclose(t['flux_fit'][0], 300.0, rtol=0.02)


def test_two_ring_fits_with_close_seeds_do_not_share_light():
    a, b = (59.0, 50.0, 300.0), (62.0, 50.0, 150.0)
    fits = [BRIGHT_FIT, (62.0, 50.0, 54.0, 53.0, 1500.0), RING_FIT]
    t, _, _, info = _refit(fits, [BRIGHT, a, b])
    assert info['n_refit'] == 2
    np.testing.assert_allclose(t['flux_fit'][2], 300.0, rtol=0.1)
    np.testing.assert_allclose(t['flux_fit'][1], 150.0, rtol=0.1)


def test_ring_fit_whose_star_is_another_row_is_dropped():
    own = (59.2, 50.0) + STAR
    t, _, drop, info = _refit([BRIGHT_FIT, RING_FIT, own], [BRIGHT, STAR])
    assert list(drop) == [False, True, False]
    assert info == dict(n_walk=1, n_ring=1, n_refit=0, n_duplicate=1)
    assert not t['ring_walk_refit'].any()
    # a neighbour just outside the duplicate radius is another star
    near = (60.2, 50.0, 60.1, 50.0, 200.0)
    _, _, drop, info = _refit([BRIGHT_FIT, RING_FIT, near],
                              [BRIGHT, STAR, (60.1, 50.0, 200.0)])
    assert not drop.any() and info['n_refit'] == 1


def test_keep_in_fit_duplicate_stays_in_the_fit_unlisted():
    own = (59.2, 50.0) + STAR
    t, _, drop, info = _refit([BRIGHT_FIT, RING_FIT, own], [BRIGHT, STAR],
                              keep_in_fit=[False, True, False],
                              keep_in_fit_listed=[True, True, True])
    assert not drop.any() and info['n_duplicate'] == 0
    assert list(t['keep_in_fit_listed']) == [True, False, True]
    assert t['ring_walk_refit'][1]


def test_empty_seed_position_gives_no_negative_flux():
    # a hole at the seed: forced flux would be negative
    stars = [BRIGHT, (59.0, 50.0, -200.0)]
    t, _, _, info = _refit([BRIGHT_FIT, RING_FIT], stars)
    assert info['n_refit'] == 1 and t['flux_fit'][1] == 0.0


def test_unusable_pixels_are_not_read():
    bad = np.zeros(SHAPE, bool)
    bad[50, 55] = bad[51, 60] = bad[44, 59] = True
    t, _, _, info = _refit([BRIGHT_FIT, RING_FIT], [BRIGHT, STAR], bad=bad)
    assert info['n_ring'] == 1
    np.testing.assert_allclose(t['flux_fit'][1], 300.0, rtol=0.05)


def test_walk_with_no_usable_pixel_is_left_alone():
    bad = np.zeros(SHAPE, bool)
    bad[46:55, 51:60] = True
    t, before, _, info = _refit([BRIGHT_FIT, RING_FIT], [BRIGHT, STAR], bad=bad)
    assert info['n_walk'] == 1 and info['n_ring'] == 0
    assert np.isnan(t['ring_walk_ratio'][1])
    assert t['x_fit'][1] == before['x_fit'][1]


def test_no_walk_changes_nothing_but_adds_the_columns():
    t, before, drop, info = _refit([BRIGHT_FIT], [BRIGHT])
    assert info['n_walk'] == 0 and not drop.any()
    assert t.colnames == before.colnames + ['ring_walk_ratio', 'ring_walk_refit']


def test_non_finite_rows_are_ignored():
    nan = np.nan
    fits = [BRIGHT_FIT, (nan, nan, 55., 50., 2000.), (59., 50., nan, nan, 10.),
            (59., 50., 55., 50., nan), RING_FIT]
    t = _table(fits)
    data = _render([BRIGHT, STAR]) + SKY
    ok = np.isfinite(t['x_fit']) & np.isfinite(t['flux_fit'])
    ok[1] = False                       # rendered nowhere: leave the light in
    _, info = RW.refit_ring_walks(
        t, data, model_of=lambda k: _render([(r['x_fit'], r['y_fit'], r['flux_fit'])
                                             for r in t[k & ok]]),
        error=np.ones(SHAPE), excluded=np.zeros(SHAPE, bool), psf_model=PSF,
        annulus=ANNULUS)
    assert info['n_walk'] == 1 and t['ring_walk_refit'][4]


@pytest.mark.parametrize('kw', [dict(min_walk_pix=0), dict(max_flux_ratio=0),
                                dict(max_flux_ratio=1)])
def test_params_out_of_range(kw):
    with pytest.raises(ValueError):
        RW.RingWalkParams(**kw)


def test_brightness_tiers():
    x, y = [0, 5, 10, 40, np.nan], [0] * 5
    assert list(RW.brightness_tiers(x, y, [1, 3, 2, 9, 9], radius=6)) == [1, 0, 1, 0, 0]
    assert list(RW.brightness_tiers(x, y, [3, 2, 1, 9, 9], radius=6)) == [0, 1, 2, 0, 0]
    # equal brightness: row order, and no row waits for itself
    assert list(RW.brightness_tiers([0, 1], [0, 0], [5, 5])) == [0, 1]


def test_local_forced_flux_removes_the_sky_and_recovers_the_error():
    star = (30.0, 40.0, 1000.0)
    data = _render([star]) + 50.0
    out = RW.local_forced_flux(data, PSF, [30.0, 200.0], [40.0, 40.0],
                               error=np.full(SHAPE, 2.0),
                               excluded=np.zeros(SHAPE, bool), annulus=ANNULUS)
    np.testing.assert_allclose(out['flux'][0], 1000.0, rtol=0.01)
    yy, xx = np.mgrid[38:43, 28:33].astype(float)
    p = PSF.evaluate(xx, yy, 1.0, 30.0, 40.0)
    np.testing.assert_allclose(out['flux_err'][0], 2.0 / np.sqrt((p ** 2).sum()))
    assert out['npix'][0] == 25
    assert np.isnan(out['flux'][1]) and out['npix'][1] == 0


# --- inside the per-exposure pass --------------------------------------------
# The overshoot QC repairs a ring fit whose model peak exceeds the data peak by
# 1.2x.  The fits this module is for pass that test (the ring light is really
# there); here its limit is raised so that the synthetic ring fit passes it too.
def _pass(options, seeds, stars, noise=1.0, mask=None, bad=None, with_phot=False):
    data = _render(stars) + SKY + np.random.default_rng(3).normal(0, noise, SHAPE)
    seed = Table({'x_init': [s[0] for s in seeds], 'y_init': [s[1] for s in seeds],
                  'flux_init': [float(s[2]) for s in seeds]})
    empty = np.zeros(SHAPE, bool)
    res, model, phot = C._manual_phot_pass(
        data=data, mask=empty if mask is None else mask,
        err=np.full(SHAPE, noise),
        bad=empty if bad is None else bad, dao_psf_model=PSF, init_params=seed,
        aperture_radius_pix=5.0, localbkg_inner=6, localbkg_outer=10,
        grouper=L.CappedSourceGrouper(3.0, max_size=10), options=options,
        dq=np.zeros(SHAPE, np.uint32), satstar_model_subtracted=np.zeros(SHAPE),
        label='t', near_sat_dist_pix=1.0, overshoot_ratio=5.0)
    return (res, model, data, phot) if with_phot else (res, model, data)


def _options(**kw):
    return types.SimpleNamespace(group=False, satstar_artifact_sigK=3.0,
                                 satstar_artifact_ratio=1.0, **kw)


SEEDS = [(50.2, 49.9, 1e5), (57.5, 50.0, 200.0), (20.3, 70.1, 3e3)]
STARS = [BRIGHT, (57.5, 50.0, 200.0), (20.0, 70.0, 3e3)]


def test_pass_repairs_a_real_walk():
    off, _, _ = _pass(_options(), SEEDS, STARS)
    walked = off[np.hypot(off['x_init'] - 57.5, off['y_init'] - 50.0) < 0.5]
    assert len(walked) == 1
    # the free fit did leave the star for the ring, 5x brighter than the star
    assert np.hypot(walked['x_fit'][0] - 57.5, walked['y_fit'][0] - 50.0) > 2.0
    assert walked['flux_fit'][0] > 600.0
    on, model, _ = _pass(_options(manual_ring_walk_refit=True), SEEDS, STARS)
    row = _nearest(on, (57.5, 50.0))
    assert row['ring_walk_refit']
    np.testing.assert_allclose(row['flux_fit'], 200.0, atol=5 * row['flux_err'])
    # the returned model image is the one of the corrected table
    np.testing.assert_allclose(model, _render(
        [(r['x_fit'], r['y_fit'], r['flux_fit']) for r in on]), atol=0.05)
    assert on.meta['RINGWALK'][0] == 1


def test_pass_leaves_the_other_rows_bit_identical():
    off, _, _ = _pass(_options(), SEEDS, STARS)
    on, _, _ = _pass(_options(manual_ring_walk_refit=True), SEEDS, STARS)
    for xy in ((50.0, 50.0), (20.0, 70.0)):
        a, b = _nearest(off, xy), _nearest(on, xy)
        for name in ('x_fit', 'y_fit', 'flux_fit', 'flux_err', 'qfit', 'local_bkg'):
            assert a[name] == b[name], name


def test_pass_option_off_never_calls_the_refit(monkeypatch):
    def fail(*a, **k):
        raise AssertionError('called')

    monkeypatch.setattr(C, 'refit_ring_walks', fail)
    res, _, _ = _pass(_options(), SEEDS, STARS)
    assert not {'ring_walk_refit', 'ring_walk_ratio'} & set(res.colnames)
    assert 'RINGWALK' not in res.meta
    with pytest.raises(AssertionError, match='called'):
        _pass(_options(manual_ring_walk_refit=True), SEEDS, STARS)


def test_pass_hands_over_the_limits_and_the_exclusions(monkeypatch):
    seen = {}

    def spy(results, data, **kw):
        seen.update(kw)
        return np.zeros(len(results), bool), dict(n_walk=0, n_ring=0, n_refit=0,
                                                  n_duplicate=0)

    monkeypatch.setattr(C, 'refit_ring_walks', spy)
    mask, bad = np.zeros(SHAPE, bool), np.zeros(SHAPE, bool)
    mask[5, 6] = bad[7, 8] = True
    _pass(_options(manual_ring_walk_refit=True, manual_ring_walk_min_pix=1.5,
                   manual_ring_walk_max_flux_ratio=0.25), SEEDS, STARS,
          mask=mask, bad=bad)
    assert seen['params'] == RW.RingWalkParams(1.5, 0.25)
    assert seen['annulus'] == (6, 10)
    assert np.array_equal(seen['excluded'], mask | bad)
    assert seen['error'][7, 8] == 1e10 and seen['error'][5, 6] == 1.0


def test_pass_drops_the_duplicate_from_table_and_model():
    # two seeds: one on the star, one 7.5 px out that walks onto the ring and
    # whose start is within 1 px of the first one's fit
    seeds = SEEDS + [(57.9, 50.6, 200.0)]
    off, _, _ = _pass(_options(), seeds, STARS)
    on, model, _ = _pass(_options(manual_ring_walk_refit=True), seeds, STARS)
    assert len(on) <= len(off)
    d = np.hypot(np.asarray(on['x_fit']) - 57.5, np.asarray(on['y_fit']) - 50.0)
    assert (d < 1.0).sum() == 1
    np.testing.assert_allclose(model, _render(
        [(r['x_fit'], r['y_fit'], r['flux_fit']) for r in on]), atol=0.05)


def test_pass_applies_what_the_refit_returns(monkeypatch):
    """The dropped row leaves the table, the seed list and the model image."""
    def fake(results, data, *, model_of, **kw):
        assert len(results) == 3
        model_of(np.ones(3, bool))
        results['flux_fit'][0] *= 0.5
        return (np.array([False, True, False]),
                dict(n_walk=1, n_ring=1, n_refit=0, n_duplicate=1))

    off, _, _, phot0 = _pass(_options(), SEEDS, STARS, with_phot=True)
    monkeypatch.setattr(C, 'refit_ring_walks', fake)
    on, model, _, phot = _pass(_options(manual_ring_walk_refit=True), SEEDS, STARS,
                               with_phot=True)
    assert len(off) == 3 and list(on['x_fit']) == list(off['x_fit'][[0, 2]])
    np.testing.assert_allclose(on['flux_fit'], off['flux_fit'][[0, 2]] * [0.5, 1])
    assert len(phot0.init_params) == 3
    assert list(phot.init_params['x_init']) == list(phot0.init_params['x_init'][[0, 2]])
    np.testing.assert_allclose(model, _render(
        [(r['x_fit'], r['y_fit'], r['flux_fit']) for r in on]), atol=0.05)


# --- options -------------------------------------------------------------------
def test_defaults_and_command_line(monkeypatch):
    assert MANUAL_DEFAULTS['manual_ring_walk_refit'] is False
    assert RW.RingWalkParams() == RW.RingWalkParams(
        MANUAL_DEFAULTS['manual_ring_walk_min_pix'],
        MANUAL_DEFAULTS['manual_ring_walk_max_flux_ratio'])
    o = _parse(monkeypatch, [])
    assert o.manual_ring_walk_refit is False
    o = _parse(monkeypatch, ['--manual-ring-walk-refit',
                             '--manual-ring-walk-min-pix=3',
                             '--manual-ring-walk-max-flux-ratio=0.4'])
    assert o.manual_ring_walk_refit is True
    assert o.manual_ring_walk_min_pix == 3.0
    assert o.manual_ring_walk_max_flux_ratio == 0.4
    o = _parse(monkeypatch, ['--manual-ring-walk-refit',
                             '--no-manual-ring-walk-refit'])
    assert o.manual_ring_walk_refit is False
