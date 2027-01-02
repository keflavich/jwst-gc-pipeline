"""Opt-in snowball veto of single-exposure satstar rows (``SATSTAR_SNOWBALL_VETO_FRAC``).

A cosmic-ray snowball saturates a few pixels of one exposure; the satstar fit
of that exposure (``n_frames_fit`` 1) then overwrites the daophot row of the
fainter star beneath it, or is appended.  The veto drops such a row when other
exposures of the band cover the position, none has a SATURATED core there, and
their largest unflagged core excess is below FRAC x 0.1 x flux_fit.  These
tests pin the excess measure, the threshold, the keep rules, the switch and
the restore path through ``replace_saturated``.
"""
import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.photometry import satstar_snowball_veto as V

ENV = V.ENV_FRAC
RA0, DEC0 = 266.5, -28.7
PIX_ARCSEC = 0.031


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    monkeypatch.delenv(ENV, raising=False)
    monkeypatch.delenv('SATSTAR_REPLACE_RADIUS_ARCSEC', raising=False)
    monkeypatch.delenv('SATSTAR_REPLACE_RADIUS_FWHM', raising=False)


class _LinearWCS:
    """Tangent-plane stand-in: pixel (x0, y0) at (RA0, DEC0), 0.031"/px."""

    def __init__(self, x0=100.0, y0=100.0):
        self.x0, self.y0 = x0, y0

    def world_to_pixel_values(self, ra, dec):
        ra = np.asarray(ra, dtype=float)
        dec = np.asarray(dec, dtype=float)
        x = self.x0 + (ra - RA0) * np.cos(np.radians(DEC0)) * 3600 / PIX_ARCSEC
        y = self.y0 + (dec - DEC0) * 3600 / PIX_ARCSEC
        return x, y


def _sky(dx_pix=0.0, dy_pix=0.0):
    """Sky position of pixel offset (dx, dy) from (100, 100) in a _LinearWCS."""
    ra = RA0 + dx_pix * PIX_ARCSEC / 3600 / np.cos(np.radians(DEC0))
    dec = DEC0 + dy_pix * PIX_ARCSEC / 3600
    return ra, dec


def _image(peak=0.0, bg=10.0, x=100, y=100, shape=(200, 200)):
    sci = np.full(shape, bg, dtype=float)
    dq = np.zeros(shape, dtype=np.int64)
    sci[y, x] = bg + peak
    return sci, dq


def _satcat(flux=1.0e5, nfit=1, expkey='jwA', dx=0.0, dy=0.0, extra=None):
    ra, dec = _sky(dx, dy)
    cols = {'skycoord_fit': SkyCoord([ra] * u.deg, [dec] * u.deg),
            'flux_fit': [flux], 'n_frames_fit': [nfit],
            'satstar_expkey': [expkey]}
    if extra:
        cols.update(extra)
    return Table(cols)


def _run(cat, images, frac=0.05):
    """evaluate() over ``images``: {expkey: (sci, dq)}."""
    exposures = [V.Exposure(k, k) for k in images]

    def read(frame):
        sci, dq = images[frame]
        return _LinearWCS(), sci, dq
    return V.evaluate(cat, exposures, frac, read_exposure=read)


# ---------------------------------------------------------------- switch

@pytest.mark.parametrize('raw', ['', '   ', '0', '0.0'])
def test_switch_off_values(monkeypatch, raw):
    monkeypatch.setenv(ENV, raw)
    assert V.veto_fraction() is None


def test_switch_unset_is_off():
    assert V.veto_fraction() is None


@pytest.mark.parametrize('raw,value', [('0.05', 0.05), ('0.1', 0.1), ('1', 1.0)])
def test_switch_on_values(monkeypatch, raw, value):
    monkeypatch.setenv(ENV, raw)
    assert V.veto_fraction() == pytest.approx(value)


@pytest.mark.parametrize('raw', ['abc', '-0.05', '1.5', 'nan', 'inf', '5%'])
def test_switch_bad_values_raise_naming_the_variable(monkeypatch, raw):
    monkeypatch.setenv(ENV, raw)
    with pytest.raises(ValueError, match=ENV):
        V.veto_fraction()


def test_veto_mask_is_none_when_off():
    mask, summary = V.veto_mask(_satcat(), 'F212N', '/nonexistent')
    assert mask is None and summary is None


# ---------------------------------------------------------------- excess measure

def test_excess_is_core_max_minus_annulus_median():
    sci, dq = _image(peak=40.0, bg=10.0)
    sci[95, 100] = 30.0            # inside the annulus (r = 5): median stays 10
    covers, sat_core, excess = V.core_excess(sci, dq, 100.0, 100.0)
    assert covers and not sat_core
    assert excess == pytest.approx(40.0)


def test_excess_ignores_flagged_pixels():
    sci, dq = _image(peak=40.0, bg=10.0)
    sci[100, 101] = 5000.0
    dq[100, 101] = V.DQ_DO_NOT_USE  # flagged core pixel is left out
    sci[100, 107] = 1.0e6
    dq[100, 107] = V.DQ_DO_NOT_USE  # flagged annulus pixel is left out
    covers, sat_core, excess = V.core_excess(sci, dq, 100.0, 100.0)
    assert covers and not sat_core
    assert excess == pytest.approx(40.0)


def test_core_radius_is_measured_from_the_position_not_the_pixel():
    # position 100.4: pixel 102 is 1.6 px away (outside the 1.5 px core) and
    # pixel 99 is 1.4 px away (inside), although both are within 2 px of the
    # rounded centre 100
    sci, dq = _image(peak=0.0, bg=10.0)
    sci[100, 102] = 900.0
    sci[100, 99] = 60.0
    _, _, excess = V.core_excess(sci, dq, 100.4, 100.0)
    assert excess == pytest.approx(50.0)


def test_saturated_core_counts_as_covering():
    sci, dq = _image(bg=10.0)
    dq[99:102, 99:102] = V.DQ_SATURATED | V.DQ_DO_NOT_USE
    covers, sat_core, excess = V.core_excess(sci, dq, 100.0, 100.0)
    assert covers and sat_core
    assert excess is None or np.isfinite(excess)


def test_fewer_than_three_unflagged_core_pixels_do_not_cover():
    sci, dq = _image(bg=10.0)
    dq[98:103, 98:103] = V.DQ_DO_NOT_USE
    dq[100, 100] = 0
    dq[100, 101] = 0
    covers, sat_core, excess = V.core_excess(sci, dq, 100.0, 100.0)
    assert not covers and not sat_core
    assert excess == pytest.approx(0.0)


def test_off_array_pixels_are_nan():
    sci, dq = _image(bg=10.0, x=0, y=0, peak=20.0)
    covers, _, excess = V.core_excess(sci, dq, 0.0, 0.0)
    assert covers
    assert excess == pytest.approx(20.0)


# ---------------------------------------------------------------- threshold and keep rules

def _landing():
    """The landing exposure: a SATURATED snowball core."""
    sci, dq = _image(peak=5.0e4)
    dq[99:102, 99:102] = V.DQ_SATURATED
    return sci, dq


def test_threshold_strictly_below_frac_peak_flux():
    # flux_fit 1e5: expected peak 1e4, threshold 0.05 x 1e4 = 500
    cat = _satcat(flux=1.0e5)
    below = _run(cat, {'jwA': _landing(), 'jwB': _image(peak=499.0)})
    assert below.veto[0]
    assert below.threshold[0] == pytest.approx(500.0)
    assert below.max_excess[0] == pytest.approx(499.0)
    # an excess equal to the threshold is kept (bg 0: the excess is the peak)
    at = _run(cat, {'jwA': _landing(),
                    'jwB': _image(peak=float(below.threshold[0]), bg=0.0)})
    assert at.max_excess[0] == below.threshold[0]
    assert not at.veto[0]
    above = _run(cat, {'jwA': _landing(), 'jwB': _image(peak=2000.0)})
    assert not above.veto[0]


def test_the_largest_excess_over_other_exposures_decides():
    cat = _satcat(flux=1.0e5)
    v = _run(cat, {'jwA': _landing(), 'jwB': _image(peak=100.0),
                   'jwC': _image(peak=800.0)})
    assert not v.veto[0]
    assert v.n_other_cover[0] == 2
    assert v.max_excess[0] == pytest.approx(800.0)


def test_frac_scales_the_threshold():
    cat = _satcat(flux=1.0e5)
    images = {'jwA': _landing(), 'jwB': _image(peak=800.0)}
    assert not _run(cat, images, frac=0.05).veto[0]
    assert _run(cat, images, frac=0.10).veto[0]


def test_row_with_no_other_covering_exposure_is_kept():
    cat = _satcat(flux=1.0e5)
    # the other exposure has the position off its array
    off = _image(x=10, y=10, shape=(50, 50))
    v = _run(cat, {'jwA': _landing(), 'jwB': off})
    assert v.candidate[0] and not v.veto[0]
    assert v.n_other_cover[0] == 0
    # only the landing exposure itself
    v = _run(cat, {'jwA': _landing()})
    assert not v.veto[0]


def test_landing_exposure_never_counts_as_other():
    cat = _satcat(flux=1.0e5, expkey='jwB')
    # jwB (the landing one) is quiet, jwA saturated: the row is a real star
    v = _run(cat, {'jwA': _landing(), 'jwB': _image(peak=10.0)})
    assert not v.veto[0] and v.sat_other[0]


def test_saturated_core_in_another_exposure_keeps_the_row():
    cat = _satcat(flux=1.0e5)
    v = _run(cat, {'jwA': _landing(), 'jwB': _image(peak=10.0),
                   'jwC': _landing()})
    assert not v.veto[0] and v.sat_other[0]


def test_multi_exposure_rows_are_not_candidates():
    cat = _satcat(flux=1.0e5, nfit=2)
    v = _run(cat, {'jwA': _landing(), 'jwB': _image(peak=10.0)})
    assert not v.candidate[0] and not v.veto[0]


def test_tables_without_the_columns_veto_nothing():
    cat = _satcat(flux=1.0e5)
    cat.remove_column('n_frames_fit')
    v = _run(cat, {'jwA': _landing(), 'jwB': _image(peak=10.0)})
    assert not v.veto.any() and not v.candidate.any()


def test_nan_core_row_is_judged_by_the_other_exposures():
    cat = _satcat(flux=1.0e5)
    sci, dq = _image()
    sci[97:104, 97:104] = np.nan
    dq[97:104, 97:104] = V.DQ_SATURATED | V.DQ_DO_NOT_USE
    v = _run(cat, {'jwA': (sci, dq), 'jwB': _image(peak=10.0)})
    assert v.veto[0]


# ---------------------------------------------------------------- band_exposures

def _write_satcat(path):
    Table({'flux_fit': [1.0]}).write(path)


def test_band_exposures_reads_one_phase_per_exposure_and_its_frame(tmp_path):
    pipe = tmp_path / 'F212N' / 'pipeline'
    pipe.mkdir(parents=True)
    names = ['jw10678105001_02101_00001_nrca1_destreak_o105_crf',
             'jw10678105001_02101_00002_nrca1_destreak_o105_crf',
             'jw10678105001_02101_00003_nrca1_destreak_o105_crf']
    for name in names[:2]:
        fits.HDUList([fits.PrimaryHDU()]).writeto(pipe / f'{name}.fits')
    for name in names:
        _write_satcat(pipe / f'{name}_resbgsub_m7_satstar_catalog.fits')
        _write_satcat(pipe / f'{name}_resbgsub_m6_satstar_catalog.fits')
    exposures, missing = V.band_exposures('F212N', str(tmp_path), phase='m7')
    assert missing == 1                        # the third has no frame
    assert sorted(e.expkey for e in exposures) == [
        'jw10678105001_02101_00001_nrca1', 'jw10678105001_02101_00002_nrca1']
    assert all(e.frame.endswith('_crf.fits') for e in exposures)


# ---------------------------------------------------------------- replace_saturated restore path

def _replace_setup(monkeypatch, tmp_path, images, satflux=(1.0e5, 2.0e4),
                   nfit=(1, 3)):
    """Satstar 0: a single-exposure row on daophot row 0 (a 400-flux star);
    satstar 1: a multi-exposure saturated star on daophot row 1; satstar 2: a
    single-exposure row with no daophot row.  ``images`` are the band's
    exposures as seen by the veto."""
    from jwst_gc_pipeline.photometry import merge_catalogs as M
    pos = [_sky(0, 0), _sky(0, 60), _sky(60, 0)]
    satstar = Table({
        'skycoord_fit': SkyCoord([p[0] for p in pos] * u.deg,
                                 [p[1] for p in pos] * u.deg),
        'flux_fit': [satflux[0], satflux[1], 5.0e4],
        'flux_err': [10.0, 10.0, 10.0],
        'x_fit': [100.0, 100.0, 160.0], 'y_fit': [100.0, 160.0, 100.0],
        'x_err': [0.01] * 3, 'y_err': [0.01] * 3,
        'xcentroid': [100.0, 100.0, 160.0], 'ycentroid': [100.0, 160.0, 100.0],
        'n_frames_fit': [nfit[0], nfit[1], 1],
        'satstar_expkey': ['jwA', 'jwA', 'jwA'],
    })
    monkeypatch.setattr(M, 'load_satstar_catalog', lambda *a, **k: satstar)

    class _FakeSvo:
        @staticmethod
        def get_filter_list(_):
            t = Table({'filterID': ['JWST/NIRCam.F182M'], 'ZeroPoint': [850.0]})
            t.add_index('filterID')
            return t
    monkeypatch.setattr(M, 'SvoFps', _FakeSvo)
    exposures = [V.Exposure(k, k) for k in images]
    monkeypatch.setattr(V, 'band_exposures', lambda *a, **k: (exposures, 0))
    monkeypatch.setattr(
        V, '_read_exposure', lambda frame: (_LinearWCS(), *images[frame]))
    # daophot rows 1 mas from satstars 0 and 1, and one unrelated star
    ddec = np.array([0.001, 0.0, 0.0]) / 3600.
    ra = np.array([pos[0][0], pos[1][0], _sky(-60, 0)[0]])
    dec = np.array([pos[0][1], pos[1][1], _sky(-60, 0)[1]]) + ddec
    cat = Table({
        'skycoord': SkyCoord(ra * u.deg, dec * u.deg),
        'flux': [400.0, 900.0, 300.0],
        'dflux': [5.0, 5.0, 5.0],
        'x': [100.0, 100.0, 40.0], 'y': [100.0, 160.0, 100.0],
        'dx': [0.01] * 3, 'dy': [0.01] * 3,
    })
    return M, cat


def _snowball_images():
    """Exposure jwA holds the snowball (and satstar 1's saturated core);
    exposures jwB and jwC see only the faint star at (100, 100)."""
    land = _image(peak=5.0e4)
    land[1][99:102, 99:102] = V.DQ_SATURATED
    land[1][159:162, 99:102] = V.DQ_SATURATED
    land[1][99:102, 159:162] = V.DQ_SATURATED
    other = []
    for _ in range(2):
        sci, dq = _image(peak=40.0)
        dq[159:162, 99:102] = V.DQ_SATURATED   # satstar 1 is a real star
        other.append((sci, dq))
    return {'jwA': land, 'jwB': other[0], 'jwC': other[1]}


def test_switch_off_replaces_as_before(monkeypatch, tmp_path):
    M, cat = _replace_setup(monkeypatch, tmp_path, _snowball_images())
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    assert list(np.asarray(cat['flux'], float)) == [1.0e5, 2.0e4, 300.0, 5.0e4]
    assert list(cat['replaced_saturated']) == [True, True, False, True]


def test_vetoed_row_restores_the_daophot_row_and_is_not_appended(
        monkeypatch, tmp_path, capsys):
    M, cat = _replace_setup(monkeypatch, tmp_path, _snowball_images())
    ra0 = float(cat['skycoord'][0].ra.deg)
    monkeypatch.setenv(ENV, '0.05')
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    # row 0 keeps its daophot flux and position, unflagged; satstar 1
    # replaces row 1 as before; satstar 2 (snowball, no daophot row) is not
    # appended
    assert len(cat) == 3
    assert list(np.asarray(cat['flux'], float)) == [400.0, 2.0e4, 300.0]
    assert list(cat['replaced_saturated']) == [False, True, False]
    assert list(cat['is_saturated']) == [False, True, False]
    assert float(cat['skycoord'][0].ra.deg) == ra0
    out = capsys.readouterr().out
    line = [ln for ln in out.splitlines() if 'snowball veto' in ln]
    assert len(line) == 1
    assert 'vetoed 2 of 2 single-exposure satstar row(s)' in line[0]
    assert ('1 daophot row(s) restored, 0 of them dropped' in line[0]
            and '0 kept with no other covering exposure; 1 row(s) not appended'
            in line[0])
    assert f'{ENV}=0.05' in line[0]


def test_a_star_seen_in_the_other_exposures_is_not_vetoed(monkeypatch, tmp_path):
    images = _snowball_images()
    for key in ('jwB', 'jwC'):
        images[key][0][100, 100] = 10.0 + 1.0e4     # a real 1e5 star there
        images[key][0][100, 160] = 10.0 + 5.0e3
    M, cat = _replace_setup(monkeypatch, tmp_path, images)
    monkeypatch.setenv(ENV, '0.05')
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    assert list(np.asarray(cat['flux'], float)) == [1.0e5, 2.0e4, 300.0, 5.0e4]


def test_vetoed_row_frees_a_split_twin_instead_of_deleting_it(monkeypatch, tmp_path):
    """A daophot row that lost the snowball to a nearer row is not removed as
    that row's duplicate: nothing is written there."""
    M, cat = _replace_setup(monkeypatch, tmp_path, _snowball_images())
    twin = dict(zip(cat.colnames, cat[0]))
    twin['skycoord'] = SkyCoord(cat['skycoord'][0].ra,
                                cat['skycoord'][0].dec + 30 * u.mas)
    twin['flux'] = 350.0
    cat.add_row(twin)
    monkeypatch.setenv(ENV, '0.05')
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    assert list(np.asarray(cat['flux'], float)) == [400.0, 2.0e4, 300.0, 350.0]


def test_bad_switch_value_fails_the_merge(monkeypatch, tmp_path):
    M, cat = _replace_setup(monkeypatch, tmp_path, _snowball_images())
    monkeypatch.setenv(ENV, 'yes')
    with pytest.raises(ValueError, match=ENV):
        M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')


# ---------------------------------------------------------------- restored daophot rows

def _run_restored(rows, images, frac=0.05):
    """evaluate_restored() of ``rows`` [(dx, dy, flux, landing key)] over
    ``images``: {expkey: (sci, dq)}."""
    exposures = [V.Exposure(k, k) for k in images]

    def read(frame):
        sci, dq = images[frame]
        return _LinearWCS(), sci, dq
    sky = [_sky(dx, dy) for dx, dy, _, _ in rows]
    return V.evaluate_restored([s[0] for s in sky], [s[1] for s in sky],
                               [r[2] for r in rows], [r[3] for r in rows],
                               exposures, frac, read_exposure=read)


def test_restored_row_that_no_other_exposure_shows_is_dropped():
    # daophot flux 400: expected peak 40, threshold 0.05 x 40 = 2
    row = [(0, 0, 400.0, 'jwA')]
    v = _run_restored(row, {'jwA': _landing(), 'jwB': _image(peak=1.0)})
    assert v.drop[0] and v.tested[0]
    assert v.threshold[0] == pytest.approx(2.0)
    assert v.max_excess[0] == pytest.approx(1.0)
    # an excess equal to the threshold keeps it (bg 0: the excess is the peak)
    at = float(v.threshold[0])
    v = _run_restored(row, {'jwA': _landing(), 'jwB': _image(peak=at, bg=0.0)})
    assert not v.drop[0]
    v = _run_restored(row, {'jwA': _landing(), 'jwB': _image(peak=40.0)})
    assert not v.drop[0]


def test_restored_threshold_scales_with_the_row_own_flux():
    images = {'jwA': _landing(), 'jwB': _image(peak=30.0)}
    assert not _run_restored([(0, 0, 400.0, 'jwA')], images).drop[0]
    assert _run_restored([(0, 0, 1.0e5, 'jwA')], images).drop[0]


def test_restored_row_with_no_other_covering_exposure_is_kept():
    v = _run_restored([(0, 0, 400.0, 'jwA')], {'jwA': _landing()})
    assert v.tested[0] and not v.drop[0]
    assert v.n_other_cover[0] == 0
    off = _image(x=10, y=10, shape=(50, 50))
    v = _run_restored([(0, 0, 400.0, 'jwA')], {'jwA': _landing(), 'jwB': off})
    assert not v.drop[0] and v.n_other_cover[0] == 0


def test_restored_landing_exposure_never_counts_as_other():
    v = _run_restored([(0, 0, 400.0, 'jwB')],
                      {'jwA': _image(peak=0.0), 'jwB': _image(peak=1.0e3)})
    assert v.drop[0] and v.n_other_cover[0] == 1


def test_restored_row_saturated_in_another_exposure_is_kept():
    v = _run_restored([(0, 0, 400.0, 'jwA')],
                      {'jwA': _image(peak=0.0), 'jwB': _landing()})
    assert v.sat_other[0] and not v.drop[0]


@pytest.mark.parametrize('flux,key', [(np.nan, 'jwA'), (0.0, 'jwA'),
                                      (-5.0, 'jwA'), (400.0, '')])
def test_untestable_restored_rows_are_kept(flux, key):
    v = _run_restored([(0, 0, flux, key)],
                      {'jwA': _landing(), 'jwB': _image(peak=0.0)})
    assert not v.tested[0] and not v.drop[0]


def test_restored_test_is_off_without_a_fraction():
    v = _run_restored([(0, 0, 400.0, 'jwA')],
                      {'jwA': _landing(), 'jwB': _image(peak=0.0)}, frac=None)
    assert not v.drop.any() and not v.tested.any()


def test_restored_snowball_detection_is_removed(monkeypatch, tmp_path, capsys):
    """The daophot row under the snowball is the snowball's own detection: the
    other exposures show nothing there, so it goes with the vetoed row."""
    images = _snowball_images()
    for key in ('jwB', 'jwC'):
        images[key][0][100, 100] = 10.0          # the faint star is not there
    M, cat = _replace_setup(monkeypatch, tmp_path, images)
    monkeypatch.setenv(ENV, '0.05')
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    assert len(cat) == 2
    assert list(np.asarray(cat['flux'], float)) == [2.0e4, 300.0]
    assert list(cat['replaced_saturated']) == [True, False]
    out = capsys.readouterr().out
    line = [ln for ln in out.splitlines() if 'snowball veto' in ln
            and 'vetoed' in ln]
    assert len(line) == 1
    assert '1 daophot row(s) restored, 1 of them dropped' in line[0]
    assert 'removed 1 restored daophot row(s)' in out


def test_restored_row_without_other_cover_is_kept_and_listed(
        monkeypatch, tmp_path, capsys):
    """Exposure jwB covers the vetoed satstar's core; DO_NOT_USE pixels hide the
    core of its daophot row 1.2 px away, so no other exposure covers that row:
    it is kept and listed."""
    images = _snowball_images()
    del images['jwC']
    sci, dq = images['jwB']
    sci[100, 100] = 10.0
    # the daophot row's core (radius 1.5 px around (100, 101.2))
    for x, y in ((100, 100), (100, 101), (100, 102), (99, 101), (101, 101),
                 (99, 102), (101, 102)):
        dq[y, x] = V.DQ_DO_NOT_USE
    M, cat = _replace_setup(monkeypatch, tmp_path, images)
    ra1, dec1 = _sky(0, 1.2)
    cat['skycoord'][0] = SkyCoord(ra1 * u.deg, dec1 * u.deg)
    monkeypatch.setenv(ENV, '0.05')
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    assert list(np.asarray(cat['flux'], float)) == [400.0, 2.0e4, 300.0]
    out = capsys.readouterr().out
    line = [ln for ln in out.splitlines() if 'snowball veto' in ln
            and 'vetoed' in ln]
    assert len(line) == 1
    assert '0 of them dropped' in line[0]
    assert '1 kept with no other covering exposure' in line[0]
    listed = [ln for ln in out.splitlines()
              if 'kept with no other covering exposure (ra, dec, flux)' in ln]
    assert len(listed) == 1 and f'{ra1:.6f}' in listed[0]


# ---------------------------------------------------------------- flag_near_saturated

def test_flag_near_saturated_leaves_out_vetoed_rows(monkeypatch, tmp_path, capsys):
    M, cat = _replace_setup(monkeypatch, tmp_path, _snowball_images())
    off = cat.copy()
    M.flag_near_saturated(off, 'f182m', basepath=str(tmp_path) + '/')
    assert list(off['near_saturated_f182m']) == [True, True, False]
    monkeypatch.setenv(ENV, '0.05')
    M.flag_near_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    # satstar 0 (on row 0) and satstar 2 are vetoed; satstar 1 is a real star
    assert list(cat['near_saturated_f182m']) == [False, True, False]
    line = [ln for ln in capsys.readouterr().out.splitlines()
            if 'flag_near_saturated: snowball veto' in ln]
    assert len(line) == 1
    assert 'left out 2 vetoed satstar row(s) of 3' in line[0]
    assert '1 of 2 flagged catalog row(s) are no longer' in line[0]


def test_flag_near_saturated_is_unchanged_with_the_switch_off(monkeypatch,
                                                             tmp_path, capsys):
    M, cat = _replace_setup(monkeypatch, tmp_path, _snowball_images())
    M.flag_near_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    assert list(cat['near_saturated_f182m']) == [True, True, False]
    assert 'snowball veto' not in capsys.readouterr().out


# --- the render leaves the vetoed fits out of the per-frame satstar model ---

def _render_cat(xy, flux, wcs):
    from astropy.table import Table
    xy = np.asarray(xy, dtype=float)
    sky = wcs.pixel_to_world(xy[:, 0], xy[:, 1])
    return Table({'x_fit': xy[:, 0], 'y_fit': xy[:, 1],
                  'flux_fit': np.asarray(flux, dtype=float), 'skycoord_fit': sky})


def _render_wcs():
    from astropy.wcs import WCS
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [266.7, -28.4]
    w.wcs.crpix = [100.0, 100.0]
    w.wcs.cdelt = [-0.031 / 3600, 0.031 / 3600]
    return w


def _blob(shape, x, y, flux, sigma=1.5):
    yy, xx = np.mgrid[:shape[0], :shape[1]]
    g = np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sigma ** 2))
    return flux * g / g.sum()


def test_addback_returns_the_whole_model_of_an_isolated_vetoed_fit():
    from jwst_gc_pipeline.photometry.crowdsource_catalogs_long import (
        _snowball_satstar_addback)
    w = _render_wcs()
    shape = (200, 200)
    snow = _blob(shape, 50.3, 60.7, 30000.0)
    star = _blob(shape, 150.0, 140.0, 50000.0)
    cat = _render_cat([(50.3, 60.7), (150.0, 140.0)], [30000.0, 50000.0], w)
    add, vetoed = _snowball_satstar_addback(
        snow + star, cat, w.pixel_to_world([50.3], [60.7]))
    assert vetoed.tolist() == [True, False]
    box = (slice(50, 72), slice(40, 62))
    np.testing.assert_allclose(add[box], snow[box], rtol=1e-3, atol=1e-6)
    # the star's own model stays in the satstar model
    assert np.abs(add[130:151, 140:161]).max() < 1e-5 * star.max()


def test_addback_splits_a_blend_by_the_profiles():
    from jwst_gc_pipeline.photometry.crowdsource_catalogs_long import (
        _snowball_satstar_addback)
    w = _render_wcs()
    shape = (120, 120)
    sm = _blob(shape, 60.0, 60.0, 20000.0) + _blob(shape, 66.0, 60.0, 20000.0)
    cat = _render_cat([(60.0, 60.0), (66.0, 60.0)], [20000.0, 20000.0], w)
    add, vetoed = _snowball_satstar_addback(sm, cat, w.pixel_to_world([60.0], [60.0]))
    assert vetoed.tolist() == [True, False]
    # equal fluxes: half of the model at the midpoint, most of it at the
    # vetoed fit, little of it at the other fit
    assert add[60, 63] == pytest.approx(0.5 * sm[60, 63], rel=1e-6)
    assert add[60, 60] > 0.9 * sm[60, 60]
    assert add[60, 66] < 0.1 * sm[60, 66]
    assert np.all(add <= sm + 1e-12) and np.all(add >= 0)


def test_addback_without_a_matching_fit_changes_nothing():
    from jwst_gc_pipeline.photometry.crowdsource_catalogs_long import (
        _snowball_satstar_addback)
    w = _render_wcs()
    sm = _blob((100, 100), 50.0, 50.0, 1000.0)
    cat = _render_cat([(50.0, 50.0)], [1000.0], w)
    far = w.pixel_to_world([50.0], [60.0])      # 10 px = 0.31 arcsec away
    add, vetoed = _snowball_satstar_addback(sm, cat, far)
    assert add is None and not vetoed.any()
    from astropy.coordinates import SkyCoord
    add, vetoed = _snowball_satstar_addback(sm, cat, SkyCoord([], [], unit='deg'))
    assert add is None and not vetoed.any()


def test_frame_satstar_catalog_path_follows_the_model(tmp_path):
    from jwst_gc_pipeline.photometry.crowdsource_catalogs_long import (
        _frame_satstar_catalog_path)
    frame = str(tmp_path / 'jw_frame_crf.fits')
    sfx = '_resbgsub_m7'

    def touch(kind):
        open(frame.replace('.fits', f'{sfx}{kind}'), 'w').close()

    assert _frame_satstar_catalog_path(frame, sfx) is None
    touch('_satstar_model.fits')
    assert _frame_satstar_catalog_path(frame, sfx) is None
    touch('_satstar_catalog.fits')
    assert _frame_satstar_catalog_path(frame, sfx).endswith(f'{sfx}_satstar_catalog.fits')
    # the extended model takes precedence and reads only its own catalog
    touch('_extended_satstar_model.fits')
    assert _frame_satstar_catalog_path(frame, sfx) is None
    touch('_extended_satstar_catalog.fits')
    assert _frame_satstar_catalog_path(frame, sfx).endswith(
        f'{sfx}_extended_satstar_catalog.fits')
