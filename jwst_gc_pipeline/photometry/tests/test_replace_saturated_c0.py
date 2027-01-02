"""Opt-in satstar flux scale C0 in ``replace_saturated`` (satstar_merge_c0).

Synthetic and CPU-only.  The catalog has daophot rows of unsaturated stars,
each matched by an unmasked satstar fit (``wingcal_rmask`` 0.564 px) that
reads ``DM_TRUE`` mag bright of daophot, plus masked satstar fits of
saturated stars whose daophot rows are clipped.  With the switch off the
merge must be unchanged; with it on every satstar flux of the band, matched
or appended, is multiplied by the C0 measured from the unmasked pairs only.
"""

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from jwst_gc_pipeline.photometry import merge_catalogs as MC
from jwst_gc_pipeline.photometry import satstar_cache
from jwst_gc_pipeline.photometry import satstar_merge_c0 as C0
from jwst_gc_pipeline.photometry.tests.test_frame_pixel_area_wiring import _FakeSvo

AREA_DEG2 = 0.031 ** 2 / 3600.0 ** 2
ZEROPOINT_JY = 850.0
RA0, DEC0 = 266.5, -28.7
DM_TRUE = -0.05                     # m_satstar - m_daophot of unmasked fits
C0_TRUE = 10 ** (0.4 * DM_TRUE)     # 0.955
N_CAL = 60                          # unmasked pairs
N_SAT = 5                           # masked (saturated) matched stars
SPACING = 3.0                       # arcsec between stars: no second pass


def _jy(flux):
    return (np.asarray(flux, float) * u.MJy / u.sr
            * (AREA_DEG2 * u.deg ** 2)).to_value(u.Jy)


def _positions(n, row=0):
    dec = DEC0 + (np.arange(n) * SPACING) / 3600.0
    ra = np.full(n, RA0 + row * SPACING / 3600.0)
    return ra, dec


def _catalog(cal_flux, sat_dao_flux, flavour='flux'):
    """Daophot rows: ``cal_flux`` unsaturated stars (row 0), then clipped
    rows of the saturated stars (row 1), photometry derived from the flux."""
    ra0, dec0 = _positions(len(cal_flux), row=0)
    ra1, dec1 = _positions(len(sat_dao_flux), row=1)
    ra = np.concatenate([ra0, ra1])
    dec = np.concatenate([dec0, dec1])
    flux = np.concatenate([cal_flux, sat_dao_flux]).astype(float)
    err = 0.01 * flux
    fluxcol, errcol = (('flux', 'dflux') if flavour == 'flux'
                       else ('flux_fit', 'flux_err'))
    jy, ejy = _jy(flux), _jy(err)
    cat = Table({'skycoord': SkyCoord(ra * u.deg, dec * u.deg),
                 fluxcol: flux, errcol: err,
                 'flags': np.zeros(len(flux), int),
                 'flux_jy': jy * u.Jy, 'eflux_jy': ejy * u.Jy,
                 'mag_ab': (-2.5 * np.log10(jy) + MC.ABMAG_OFFSET) * u.mag,
                 'mag_vega': (-2.5 * np.log10(jy / ZEROPOINT_JY)) * u.mag,
                 'emag_ab': (2.5 / np.log(10) * ejy / jy) * u.mag})
    cat.meta['pixelscale_deg2'] = AREA_DEG2 * u.deg ** 2
    return cat


def _satstars(cal_flux, sat_flux, cal_rmask=0.564, sat_rmask=6.0,
              n_append=0):
    """Satstar rows at the catalog positions, plus ``n_append`` stars with no
    catalog row (row 2), which the merge appends."""
    ra0, dec0 = _positions(len(cal_flux), row=0)
    ra1, dec1 = _positions(len(sat_flux), row=1)
    ra2, dec2 = _positions(n_append, row=2)
    ra = np.concatenate([ra0, ra1, ra2])
    dec = np.concatenate([dec0, dec1, dec2])
    flux = np.concatenate([cal_flux, sat_flux,
                           np.full(n_append, 7.0e5)]).astype(float)
    rmask = np.concatenate([np.broadcast_to(cal_rmask, len(cal_flux)),
                            np.full(len(sat_flux), sat_rmask),
                            np.full(n_append, sat_rmask)]).astype(float)
    n = len(flux)
    return Table({'skycoord_fit': SkyCoord(ra * u.deg, dec * u.deg),
                  'flux_fit': flux, 'flux_err': 0.01 * flux,
                  'wingcal_rmask': rmask,
                  'x_fit': np.full(n, 81.0), 'y_fit': np.full(n, 81.0),
                  'x_err': np.full(n, 0.01), 'y_err': np.full(n, 0.01),
                  'xcentroid': np.full(n, 900.0),
                  'ycentroid': np.full(n, 900.0)})


def _scene(seed=1, noise=0.01, n_cal=N_CAL, n_append=2):
    rng = np.random.default_rng(seed)
    cal_dao = np.geomspace(2.0e3, 2.0e4, n_cal)
    dm = DM_TRUE + noise * rng.standard_normal(n_cal)
    cal_sat = cal_dao * 10 ** (-0.4 * dm)
    sat_true = np.geomspace(1.0e5, 5.0e5, N_SAT)
    sat_dao = 0.3 * sat_true          # clipped daophot rows
    return cal_dao, cal_sat, sat_dao, sat_true, n_append


def _replace(monkeypatch, tmp_path, cat, satstar, env=None):
    monkeypatch.setattr(MC, 'load_satstar_catalog',
                        lambda *a, **k: satstar.copy(copy_data=True))
    monkeypatch.setattr(MC, 'SvoFps', _FakeSvo)
    monkeypatch.setenv('SATSTAR_REPLACE_RADIUS_ARCSEC', '0')
    for name in (C0.C0_ENV, C0.MIN_PAIRS_ENV, C0.MAX_SE_ENV,
                 C0.RMASK_MAX_ENV):
        monkeypatch.delenv(name, raising=False)
    for k, v in (env or {}).items():
        monkeypatch.setenv(k, v)
    MC.replace_saturated(cat, 'f212n', basepath=str(tmp_path) + '/',
                         target='brick')
    return cat


def _run(monkeypatch, tmp_path, env=None, flavour='flux', scene=None,
         **satkw):
    cal_dao, cal_sat, sat_dao, sat_true, n_append = scene or _scene()
    cat = _catalog(cal_dao, sat_dao, flavour=flavour)
    sat = _satstars(cal_sat, sat_true, n_append=n_append, **satkw)
    return _replace(monkeypatch, tmp_path, cat, sat, env=env), sat


def _fluxcol(cat):
    return 'flux' if 'flux' in cat.colnames else 'flux_fit'


# --- the switch -------------------------------------------------------------

@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
@pytest.mark.parametrize('env', [None, {C0.C0_ENV: ''},
                                 {C0.C0_ENV: 'F480M'},
                                 {C0.C0_ENV: 'F480M:0.9'}])
def test_off_or_other_band_leaves_the_merge_unchanged(tmp_path, monkeypatch,
                                                      flavour, env):
    """Unset, empty, or set for another band: every column and the meta are
    those of a merge with the variable unset."""
    ref, _ = _run(monkeypatch, tmp_path, env=None, flavour=flavour)
    got, _ = _run(monkeypatch, tmp_path, env=env, flavour=flavour)
    assert got.colnames == ref.colnames
    assert len(got) == len(ref)
    for col in ref.colnames:
        if col == 'skycoord':
            assert np.all(got[col].separation(ref[col]).arcsec == 0)
            continue
        a, b = np.asarray(got[col]), np.asarray(ref[col])
        assert np.array_equal(a, b, equal_nan=a.dtype.kind == 'f'), col
    assert dict(got.meta) == dict(ref.meta)
    for key in C0.META_KEYS:
        assert key not in got.meta


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_on_scales_every_satstar_flux_of_the_band(tmp_path, monkeypatch,
                                                  flavour):
    """Matched calibrators, matched saturated stars and appended rows all get
    satstar flux x C0, with C0 measured from the unmasked pairs."""
    off, sat = _run(monkeypatch, tmp_path, env=None, flavour=flavour)
    on, _ = _run(monkeypatch, tmp_path, env={C0.C0_ENV: 'F212N'},
                 flavour=flavour)
    fc = _fluxcol(on)
    rep = np.asarray(off['replaced_saturated'], bool)
    assert rep.sum() == N_CAL + N_SAT + 2
    assert np.array_equal(np.asarray(on['replaced_saturated'], bool), rep)
    factor = float(on.meta[C0.META_FACTOR])
    assert factor == pytest.approx(C0_TRUE, abs=0.004)
    assert on.meta[C0.META_SOURCE] == 'measured'
    assert on.meta[C0.META_NPAIRS] == N_CAL
    assert on.meta[C0.META_FILTER] == 'F212N'
    np.testing.assert_allclose(np.asarray(on[fc])[rep],
                               np.asarray(off[fc])[rep] * factor, rtol=1e-12)
    np.testing.assert_allclose(np.asarray(on['flux_jy'])[rep],
                               np.asarray(off['flux_jy'])[rep] * factor,
                               rtol=1e-12)
    # the errors scale with the flux
    ec = 'dflux' if 'dflux' in on.colnames else 'flux_err'
    np.testing.assert_allclose(np.asarray(on[ec])[rep],
                               np.asarray(off[ec])[rep] * factor, rtol=1e-12)
    np.testing.assert_allclose(np.asarray(on['eflux_jy'])[rep],
                               np.asarray(off['eflux_jy'])[rep] * factor,
                               rtol=1e-12)
    np.testing.assert_allclose(np.asarray(on['mag_ab'])[rep],
                               np.asarray(off['mag_ab'])[rep]
                               - 2.5 * np.log10(factor), atol=1e-9)
    np.testing.assert_allclose(np.asarray(on['mag_vega'])[rep],
                               np.asarray(off['mag_vega'])[rep]
                               - 2.5 * np.log10(factor), atol=1e-9)
    np.testing.assert_allclose(np.asarray(on['emag_ab'])[rep],
                               np.asarray(off['emag_ab'])[rep], rtol=1e-9)
    # the calibrators now sit on the daophot scale
    cal_dao = _scene()[0]
    dm_after = -2.5 * np.log10(np.asarray(on[fc])[:N_CAL] / cal_dao)
    assert abs(np.median(dm_after)) < 0.004


def test_unreplaced_rows_are_untouched(tmp_path, monkeypatch):
    """A daophot row with no satstar keeps its flux and photometry."""
    cal_dao, cal_sat, sat_dao, sat_true, _ = _scene()
    extra = {'skycoord': SkyCoord(RA0 + 0.01, DEC0, unit='deg'),
             'flux': 1234.0, 'dflux': 5.0, 'flags': 0,
             'flux_jy': float(_jy([1234.0])[0]),
             'eflux_jy': float(_jy([5.0])[0]),
             'mag_ab': 20.0, 'mag_vega': 19.0, 'emag_ab': 0.01}
    for env in (None, {C0.C0_ENV: 'F212N'}):
        cat = _catalog(cal_dao, sat_dao)
        cat.add_row(extra)
        sat = _satstars(cal_sat, sat_true)
        out = _replace(monkeypatch, tmp_path, cat, sat, env=env)
        row = out[N_CAL + N_SAT]
        assert not bool(row['replaced_saturated'])
        assert float(row['flux']) == 1234.0
        assert float(row['mag_ab']) == 20.0


# --- which pairs measure C0 -------------------------------------------------

def test_masked_and_far_pairs_do_not_measure_c0(tmp_path, monkeypatch):
    """Only pairs with rmask <= the limit count: making every calibrator
    masked leaves no pair, so C0 falls back to 1."""
    on, _ = _run(monkeypatch, tmp_path, env={C0.C0_ENV: 'F212N'},
                 cal_rmask=1.5)
    assert on.meta[C0.META_NPAIRS] == 0
    assert on.meta[C0.META_SOURCE] == 'none'
    assert on.meta[C0.META_FACTOR] == 1.0
    assert on.meta[C0.META_MEASURED] == C0.NOT_MEASURED
    assert on.meta[C0.META_SE] == C0.NOT_MEASURED


def test_rmask_limit_is_read_from_the_environment(tmp_path, monkeypatch):
    on, _ = _run(monkeypatch, tmp_path,
                 env={C0.C0_ENV: 'F212N', C0.RMASK_MAX_ENV: '2.0'},
                 cal_rmask=1.5)
    assert on.meta[C0.META_NPAIRS] == N_CAL
    assert on.meta[C0.META_SOURCE] == 'measured'


def test_saturated_pairs_do_not_bias_c0(tmp_path, monkeypatch):
    """Masked saturated stars sit 1.3 mag off (clipped daophot); left out by
    rmask and by the magnitude window, they do not move C0."""
    on, _ = _run(monkeypatch, tmp_path, env={C0.C0_ENV: 'F212N'},
                 sat_rmask=0.564)
    # with sat_rmask small the saturated pairs pass the rmask cut but not the
    # 0.5 mag window
    assert on.meta[C0.META_NPAIRS] == N_CAL
    assert float(on.meta[C0.META_FACTOR]) == pytest.approx(C0_TRUE, abs=0.004)


def test_second_pass_pairs_do_not_measure_c0(tmp_path, monkeypatch):
    """With the mutual-nearest second pass on, 60 more satstars 0.3" off their
    daophot rows (dm = -0.35) are paired and replaced, but they are beyond the
    tight radius, so C0 comes from the 60 exact pairs only.  Pins the
    separation gate and the radius units of the merge call."""
    rng = np.random.default_rng(3)
    n_far = 60
    cal_dao = np.geomspace(2.0e3, 2.0e4, N_CAL + n_far)
    dm = np.concatenate([DM_TRUE + 0.01 * rng.standard_normal(N_CAL),
                         np.full(n_far, -0.35)])
    cal_sat = cal_dao * 10 ** (-0.4 * dm)
    sat_true = np.geomspace(1.0e5, 5.0e5, N_SAT)
    cat = _catalog(cal_dao, 0.3 * sat_true)
    sat = _satstars(cal_sat, sat_true)
    ra = np.asarray(sat['skycoord_fit'].ra.deg).copy()
    dec = np.asarray(sat['skycoord_fit'].dec.deg).copy()
    dec[N_CAL:N_CAL + n_far] += 0.3 / 3600.0
    sat['skycoord_fit'] = SkyCoord(ra * u.deg, dec * u.deg)
    out = _replace(monkeypatch, tmp_path, cat, sat,
                   env={C0.C0_ENV: 'F212N',
                        'SATSTAR_REPLACE_RADIUS_ARCSEC': '0.5'})
    rep = np.asarray(out['replaced_saturated'], bool)
    assert rep[N_CAL:N_CAL + n_far].all()       # the second pass ran
    assert out.meta[C0.META_NPAIRS] == N_CAL
    assert float(out.meta[C0.META_FACTOR]) == pytest.approx(C0_TRUE,
                                                            abs=0.004)


def test_already_replaced_rows_are_left_out(tmp_path, monkeypatch):
    """In the cross-band call a replaced row holds a satstar flux: such pairs
    must not measure C0 (here they would read 0.3 mag off)."""
    cal_dao, cal_sat, sat_dao, sat_true, _ = _scene()
    cat = _catalog(cal_dao, sat_dao)
    cat['replaced_saturated'] = np.zeros(len(cat), bool)
    k = N_CAL // 2
    cat['replaced_saturated'][:k] = True
    cat['flux'][:k] = cat['flux'][:k] * 10 ** (0.4 * 0.3)
    out = _replace(monkeypatch, tmp_path, cat, _satstars(cal_sat, sat_true),
                   env={C0.C0_ENV: 'F212N', C0.MIN_PAIRS_ENV: '10'})
    assert out.meta[C0.META_NPAIRS] == N_CAL - k
    assert float(out.meta[C0.META_FACTOR]) == pytest.approx(C0_TRUE,
                                                            abs=0.006)


# --- gates and fallback -----------------------------------------------------

@pytest.mark.parametrize('spec, want, source', [
    ('F212N', 1.0, 'none'), ('F212N:0.97', 0.97, 'fallback')])
def test_too_few_pairs_fall_back(tmp_path, monkeypatch, spec, want, source):
    off, _ = _run(monkeypatch, tmp_path, env=None)
    on, _ = _run(monkeypatch, tmp_path,
                 env={C0.C0_ENV: spec, C0.MIN_PAIRS_ENV: str(N_CAL + 1)})
    assert on.meta[C0.META_SOURCE] == source
    assert on.meta[C0.META_FACTOR] == want
    assert on.meta[C0.META_NPAIRS] == N_CAL
    assert on.meta[C0.META_MEASURED] == pytest.approx(C0_TRUE, abs=0.004)
    rep = np.asarray(off['replaced_saturated'], bool)
    np.testing.assert_allclose(np.asarray(on['flux'])[rep],
                               np.asarray(off['flux'])[rep] * want,
                               rtol=1e-12)


def test_min_pairs_is_inclusive(tmp_path, monkeypatch):
    on, _ = _run(monkeypatch, tmp_path,
                 env={C0.C0_ENV: 'F212N', C0.MIN_PAIRS_ENV: str(N_CAL)})
    assert on.meta[C0.META_SOURCE] == 'measured'


def test_noisy_pairs_fall_back(tmp_path, monkeypatch):
    """0.15 mag scatter over 60 pairs: SE ~0.024 mag > 0.01, so no per-tile
    value."""
    on, _ = _run(monkeypatch, tmp_path, env={C0.C0_ENV: 'F212N:0.96'},
                 scene=_scene(noise=0.15))
    assert on.meta[C0.META_SE] > C0.MAX_SE_DEFAULT
    assert on.meta[C0.META_SOURCE] == 'fallback'
    assert on.meta[C0.META_FACTOR] == 0.96


def test_max_se_is_read_from_the_environment(tmp_path, monkeypatch):
    on, _ = _run(monkeypatch, tmp_path,
                 env={C0.C0_ENV: 'F212N', C0.MAX_SE_ENV: '0.05'},
                 scene=_scene(noise=0.15))
    assert on.meta[C0.META_SOURCE] == 'measured'


# --- the cross-band call ----------------------------------------------------

def test_second_call_reuses_the_first_calls_c0(tmp_path, monkeypatch):
    """The per-band table goes through FITS and a second replace_saturated
    with a fresh satstar table: the fluxes stay those of the first call (no
    second scaling, no re-measurement from the few unreplaced pairs)."""
    cal_dao, cal_sat, sat_dao, sat_true, n_append = _scene()
    env = {C0.C0_ENV: 'F212N'}
    first = _replace(monkeypatch, tmp_path, _catalog(cal_dao, sat_dao),
                     _satstars(cal_sat, sat_true, n_append=n_append), env=env)
    path = tmp_path / 'perband.fits'
    first.write(path)
    back = Table.read(path)
    # a Quantity in meta does not go into a FITS header; production per-band
    # tables carry the area as the merge wrote it
    back.meta['pixelscale_deg2'] = first.meta['pixelscale_deg2']
    assert back.meta[C0.META_FACTOR] == pytest.approx(
        first.meta[C0.META_FACTOR])
    second = _replace(monkeypatch, tmp_path, back,
                      _satstars(cal_sat, sat_true, n_append=n_append),
                      env=env)
    assert len(second) == len(first)
    np.testing.assert_allclose(np.asarray(second['flux']),
                               np.asarray(first['flux']), rtol=1e-12)
    np.testing.assert_allclose(np.asarray(second['mag_ab']),
                               np.asarray(first['mag_ab']), atol=1e-9)
    assert second.meta[C0.META_SOURCE] == 'measured'
    assert second.meta[C0.META_NPAIRS] == N_CAL


def _roundtrip(tab, path):
    tab.write(path)
    back = Table.read(path)
    back.meta['pixelscale_deg2'] = tab.meta['pixelscale_deg2']
    return back


def test_record_decides_when_the_crossband_call_has_c0_off(tmp_path,
                                                           monkeypatch,
                                                           capsys):
    """Per-band call with C0 on, cross-band call with the variable unset: the
    recorded factor is applied anyway (fluxes = the first call's, matching the
    copied meta), and the disagreement is logged."""
    cal_dao, cal_sat, sat_dao, sat_true, n_append = _scene()
    first = _replace(monkeypatch, tmp_path, _catalog(cal_dao, sat_dao),
                     _satstars(cal_sat, sat_true, n_append=n_append),
                     env={C0.C0_ENV: 'F212N'})
    back = _roundtrip(first, tmp_path / 'perband.fits')
    capsys.readouterr()
    second = _replace(monkeypatch, tmp_path, back,
                      _satstars(cal_sat, sat_true, n_append=n_append),
                      env=None)
    log = capsys.readouterr().out
    assert 'does not list this band here' in log
    np.testing.assert_allclose(np.asarray(second['flux']),
                               np.asarray(first['flux']), rtol=1e-12)
    assert second.meta[C0.META_FACTOR] == pytest.approx(
        first.meta[C0.META_FACTOR])
    assert second.meta[C0.META_SOURCE] == 'measured'


def test_crossband_c0_after_a_perband_merge_without_c0(tmp_path, monkeypatch,
                                                      capsys):
    """Per-band call off, cross-band call on: every pair is already replaced,
    so no factor is measured (C0 = 1, 'none'), the output equals the
    off/off merge, and the log says the per-band merge measured none."""
    cal_dao, cal_sat, sat_dao, sat_true, n_append = _scene()
    first = _replace(monkeypatch, tmp_path, _catalog(cal_dao, sat_dao),
                     _satstars(cal_sat, sat_true, n_append=n_append),
                     env=None)
    back = _roundtrip(first, tmp_path / 'perband.fits')
    ref = _replace(monkeypatch, tmp_path, back.copy(),
                   _satstars(cal_sat, sat_true, n_append=n_append), env=None)
    capsys.readouterr()
    second = _replace(monkeypatch, tmp_path, back.copy(),
                      _satstars(cal_sat, sat_true, n_append=n_append),
                      env={C0.C0_ENV: 'F212N'})
    log = capsys.readouterr().out
    assert 'but no C0 record' in log
    assert second.meta[C0.META_NPAIRS] == 0
    assert second.meta[C0.META_SOURCE] == 'none'
    np.testing.assert_allclose(np.asarray(second['flux']),
                               np.asarray(ref['flux']), rtol=1e-12)


def test_no_record_and_no_variable_runs_no_c0_code(tmp_path, monkeypatch):
    """The default: per-band and cross-band merges with the variable unset and
    no record never enter the C0 code, so they are main's merge."""
    def _boom(*args, **kwargs):
        raise AssertionError('C0 code ran with C0 off')
    monkeypatch.setattr(MC, '_apply_merge_c0', _boom)
    monkeypatch.setattr(MC, 'scale_satstar_fluxes', _boom)
    cal_dao, cal_sat, sat_dao, sat_true, n_append = _scene()
    first = _replace(monkeypatch, tmp_path, _catalog(cal_dao, sat_dao),
                     _satstars(cal_sat, sat_true, n_append=n_append),
                     env=None)
    back = _roundtrip(first, tmp_path / 'perband.fits')
    second = _replace(monkeypatch, tmp_path, back,
                      _satstars(cal_sat, sat_true, n_append=n_append),
                      env=None)
    for key in C0.META_KEYS:
        assert key not in first.meta and key not in second.meta


def test_record_of_another_band_is_not_reused():
    assert C0.reused_c0({C0.META_FACTOR: 0.9, C0.META_FILTER: 'F182M'},
                        'f212n') is None
    assert C0.reused_c0({C0.META_FACTOR: 0.9, C0.META_FILTER: 'F212N'},
                        'f212n') == 0.9
    assert C0.reused_c0({C0.META_FACTOR: 0.9}, 'f212n') is None


@pytest.mark.parametrize('value', [0.0, -0.5, np.nan, np.inf])
def test_a_non_positive_or_non_finite_record_is_not_reused(value):
    assert C0.reused_c0({C0.META_FACTOR: value, C0.META_FILTER: 'F212N'},
                        'f212n') is None


# --- the gray-zone clip correction -------------------------------------------

def test_gray_zone_adoption_carries_c0(tmp_path, monkeypatch):
    """A row matching an implied-peak-gate rejected fit adopts the rejected
    wing-fit flux (0.02-0.5 mag brighter).  With C0 on that flux is a satstar
    flux like the others: adopted x C0, error scaled; off: as on main."""
    cal_dao, cal_sat, sat_dao, sat_true, n_append = _scene()
    ra, dec = RA0 + 3 * SPACING / 3600.0, DEC0     # no satstar near it
    dao, rej = 1.0e4, 1.0e4 * 10 ** (0.4 * 0.2)
    rejected = Table({'skycoord_fit': SkyCoord([ra] * u.deg, [dec] * u.deg),
                      'flux_fit': [rej], 'flux_err': [0.05 * rej],
                      'qfit': [0.3], 'reject_reason': ['implied_peak_gate']})
    out = {}
    for name, env in (('off', None), ('on', {C0.C0_ENV: 'F212N'})):
        cat = _catalog(cal_dao, sat_dao)
        jy, ejy = float(_jy([dao])[0]), float(_jy([0.01 * dao])[0])
        cat.add_row({'skycoord': SkyCoord(ra, dec, unit='deg'),
                     'flux': dao, 'dflux': 0.01 * dao, 'flags': 0,
                     'flux_jy': jy, 'eflux_jy': ejy,
                     'mag_ab': -2.5 * np.log10(jy) + MC.ABMAG_OFFSET,
                     'mag_vega': -2.5 * np.log10(jy / ZEROPOINT_JY),
                     'emag_ab': 2.5 / np.log(10) * 0.01})
        monkeypatch.setattr(MC, 'load_rejected_satstar_catalog',
                            lambda *a, **k: rejected.copy(copy_data=True))
        out[name] = _replace(monkeypatch, tmp_path, cat,
                             _satstars(cal_sat, sat_true, n_append=n_append),
                             env=env)
    i = N_CAL + N_SAT
    factor = float(out['on'].meta[C0.META_FACTOR])
    assert factor == pytest.approx(C0_TRUE, abs=0.004)
    for name, want in (('off', rej), ('on', rej * factor)):
        row = out[name][i]
        assert bool(row['satclip_corrected']), name
        assert not bool(row['replaced_saturated'])
        assert float(row['flux']) == pytest.approx(want, rel=1e-12), name
        assert float(row['dflux']) == pytest.approx(
            np.hypot(0.05 * want, 0.5 * abs(want - dao)), rel=1e-9), name
    # the derived photometry moves with the adopted flux
    assert (float(out['on'][i]['flux_jy']) / float(out['off'][i]['flux_jy'])
            == pytest.approx(factor, rel=1e-9))


def test_crossband_meta_keys_survive_the_four_character_prefix():
    """The cross-band merge stores per-band meta as <band><key[:4]>."""
    assert len({k[:4] for k in C0.META_KEYS}) == len(C0.META_KEYS)
    assert all(len(k) <= 8 for k in C0.META_KEYS)


# --- parsing and arithmetic -------------------------------------------------

def test_spec_parsing():
    env = {C0.C0_ENV: ' f480m:0.955 , F212N '}
    assert C0.c0_spec('F480M', env) == {'fallback': 0.955}
    assert C0.c0_spec('f212n', env) == {'fallback': None}
    assert C0.c0_spec('F182M', env) is None
    assert C0.c0_spec('F480M', {}) is None
    assert C0.c0_spec('F480M', {C0.C0_ENV: '  '}) is None


@pytest.mark.parametrize('raw', ['F480M:abc', 'F480M:0', 'F480M:-1',
                                 'F480M:nan', 'F480M:1:2', ':0.9'])
def test_bad_spec_raises(raw):
    with pytest.raises(ValueError):
        C0.c0_spec('F480M', {C0.C0_ENV: raw})


def test_bad_gate_value_raises():
    with pytest.raises(ValueError):
        C0.c0_gates({C0.MIN_PAIRS_ENV: 'many'})
    assert C0.c0_gates({}) == (C0.MIN_PAIRS_DEFAULT, C0.MAX_SE_DEFAULT,
                               C0.RMASK_MAX_DEFAULT)


def test_measure_c0_median_and_se():
    dm = np.array([-0.08, -0.06, -0.05, -0.04, -0.02])
    factor, med, n, se = C0.measure_c0(dm)
    assert med == pytest.approx(-0.05)
    assert factor == pytest.approx(10 ** (0.4 * -0.05))
    assert n == 5
    # MAD = 0.01 mag: SE of the median = 1.2533 * 1.4826 * MAD / sqrt(n)
    assert se == pytest.approx(1.2533 * 1.4826 * 0.01 / np.sqrt(5))
    assert np.isnan(C0.measure_c0(np.array([-0.05]))[3])
    assert C0.measure_c0(np.array([]))[2] == 0


def test_measure_c0_is_a_median():
    """One outlier moves a mean by 0.06 mag, not the median."""
    dm = np.array([-0.08, -0.06, -0.05, -0.05, -0.04, -0.02, 0.45])
    factor, med, n, se = C0.measure_c0(dm)
    assert med == pytest.approx(-0.05)
    assert factor == pytest.approx(10 ** (0.4 * -0.05))
    assert se == pytest.approx(1.2533 * 1.4826 * 0.01 / np.sqrt(7))


def test_resolve_c0_gates():
    assert C0.resolve_c0(0.95, 50, 0.005, None, 50, 0.01) == (0.95, 'measured')
    assert C0.resolve_c0(0.95, 49, 0.005, None, 50, 0.01) == (1.0, 'none')
    assert C0.resolve_c0(0.95, 50, 0.011, 0.97, 50, 0.01) == (0.97,
                                                              'fallback')
    assert C0.resolve_c0(np.nan, 0, np.nan, None, 50, 0.01) == (1.0, 'none')


def test_pair_mask_window_and_finite():
    ok, dm = C0.c0_pair_mask(
        cat_flux=[100.0, 100.0, 100.0, np.nan, 100.0, 100.0, 100.0],
        sat_flux=[105.0, 200.0, 105.0, 105.0, 105.0, -1.0, 105.0],
        sat_rmask=[0.564, 0.564, 3.0, 0.564, 0.564, 0.564, np.nan],
        sep_arcsec=[0.0, 0.0, 0.0, 0.0, 0.2, 0.0, 0.0], radius_arcsec=0.05)
    # the last pair: a NaN wingcal_rmask is not 'unmasked'
    assert ok.tolist() == [True, False, False, False, False, False, False]
    assert dm[0] == pytest.approx(-2.5 * np.log10(1.05))


def test_switch_is_not_a_satstar_fit_cache_key():
    """A merge-only switch must not invalidate the cross-phase fit cache."""
    env = {C0.C0_ENV: 'F480M', C0.MIN_PAIRS_ENV: '10', C0.MAX_SE_ENV: '0.02',
           C0.RMASK_MAX_ENV: '1.5'}
    assert satstar_cache.keyed_env(env) == ()
