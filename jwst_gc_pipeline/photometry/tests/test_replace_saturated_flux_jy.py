"""``replace_saturated`` writes every photometry column it derives (#1499).

The cross-band ``merge_catalogs`` calls ``replace_saturated`` a second time on
per-band tables that already carry ``flux_jy`` / ``eflux_jy`` / ``mag_*``
(``merge_daophot`` computed them).  Nothing recomputes them after that call,
so the rows it touches must leave it with photometry that matches their flux:

* an appended satstar row (no per-band row inside the match radius) used to
  get ``flux_jy`` = ``eflux_jy`` = NaN while ``flux`` and ``mag_ab`` were
  finite -- 1,289 F212N + 587 F480M rows over the 68 production m7 merged
  catalogs;
* an overwritten row used to keep its daophot ``flux_jy`` (0.1-7.5 mag too
  faint) under the satstar ``flux`` and ``mag_ab``;
* the magnitudes were read from an array built before the satfinite cut with
  an index into the table after it, so a satstar with a non-finite position
  shifted every later star's magnitudes onto the wrong rows.

Synthetic and CPU-only.  Both catalog flavours are covered: tables with a
``flux`` column (the indivexp merge) and tables with ``flux_fit`` (daophot).
"""

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from jwst_gc_pipeline.photometry import merge_catalogs as MC
from jwst_gc_pipeline.photometry.tests.test_frame_pixel_area_wiring import _FakeSvo

AREA_DEG2 = 0.031 ** 2 / 3600.0 ** 2          # one 31 mas pixel, in deg^2
ZEROPOINT_JY = 850.0                           # _FakeSvo's F212N zero point
RA0, DEC0 = 266.5, -28.7


def _jy(flux):
    return (np.asarray(flux, float) * u.MJy / u.sr
            * (AREA_DEG2 * u.deg ** 2)).to_value(u.Jy)


def _abmag(flux):
    return -2.5 * np.log10(_jy(flux)) + MC.ABMAG_OFFSET


def _satstars(dec_offsets_arcsec, fluxes, flux_errs, nan_rows=()):
    n = len(fluxes)
    dec = DEC0 + np.asarray(dec_offsets_arcsec, float) / 3600.0
    ra = np.full(n, RA0)
    for i in nan_rows:
        ra[i] = np.nan
        dec[i] = np.nan
    return Table({
        'skycoord_fit': SkyCoord(ra * u.deg, dec * u.deg),
        'flux_fit': np.asarray(fluxes, float),
        'flux_err': np.asarray(flux_errs, float),
        'x_fit': np.full(n, 81.0), 'y_fit': np.full(n, 81.0),
        'x_err': np.full(n, 0.01), 'y_err': np.full(n, 0.01),
        'xcentroid': np.full(n, 900.0), 'ycentroid': np.full(n, 900.0)})


def _catalog(flavour, flux=1000.0, flux_err=5.0):
    """One clipped daophot row at (RA0, DEC0), photometry already derived from
    its own flux -- the state merge_daophot leaves a per-band table in."""
    fluxcol, errcol = (('flux', 'dflux') if flavour == 'flux'
                       else ('flux_fit', 'flux_err'))
    jy, ejy = _jy([flux]), _jy([flux_err])
    cat = Table({'skycoord': SkyCoord([RA0] * u.deg, [DEC0] * u.deg),
                 fluxcol: [flux], errcol: [flux_err],
                 'flux_jy': jy * u.Jy, 'eflux_jy': ejy * u.Jy,
                 'mag_ab': (-2.5 * np.log10(jy) + MC.ABMAG_OFFSET) * u.mag,
                 'mag_vega': (-2.5 * np.log10(jy / ZEROPOINT_JY)) * u.mag,
                 'emag_ab': (2.5 / np.log(10) * ejy / jy) * u.mag})
    cat.meta['pixelscale_deg2'] = AREA_DEG2 * u.deg ** 2
    return cat


def _replace(tmp_path, monkeypatch, cat, satstar):
    monkeypatch.setattr(MC, 'load_satstar_catalog', lambda *a, **k: satstar)
    monkeypatch.setattr(MC, 'SvoFps', _FakeSvo)
    MC.replace_saturated(cat, 'f212n', basepath=str(tmp_path) + '/',
                         target='brick')
    return cat


def _assert_photometry_of(row, flux, flux_err):
    """Every derived photometry column of ``row`` belongs to ``flux``."""
    jy, ejy = _jy(flux), _jy(flux_err)
    assert float(row['flux_jy']) == pytest.approx(jy, rel=1e-9)
    assert float(row['eflux_jy']) == pytest.approx(ejy, rel=1e-9)
    assert float(row['mag_ab']) == pytest.approx(_abmag(flux), abs=1e-9)
    assert float(row['mag_vega']) == pytest.approx(
        -2.5 * np.log10(jy / ZEROPOINT_JY), abs=1e-9)
    assert float(row['emag_ab']) == pytest.approx(
        2.5 / np.log(10) * ejy / jy, rel=1e-9)


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_appended_satstar_row_carries_finite_flux_jy(tmp_path, monkeypatch, flavour):
    """The second-call append path: a satstar 2" from the only catalog row
    (outside the tight radius and the mutual-nearest second pass) is appended;
    its flux_jy / eflux_jy must be the satstar's, not the NaN blank fill."""
    cat = _replace(tmp_path, monkeypatch, _catalog(flavour),
                   _satstars([2.0], [5000.0], [12.0]))
    assert len(cat) == 2
    added = cat[1]
    assert bool(added['replaced_saturated'])
    assert np.isfinite(float(added['flux_jy']))
    _assert_photometry_of(added, 5000.0, 12.0)
    # the untouched daophot row keeps its own photometry
    assert not bool(cat[0]['replaced_saturated'])
    _assert_photometry_of(cat[0], 1000.0, 5.0)


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_overwritten_row_gets_the_satstar_flux_jy(tmp_path, monkeypatch, flavour):
    """The overwrite path: the row's daophot flux_jy (clipped, 1000) must be
    replaced along with its flux, not left 1.7 mag faint under the satstar flux."""
    cat = _replace(tmp_path, monkeypatch, _catalog(flavour),
                   _satstars([0.0], [5000.0], [12.0]))
    assert len(cat) == 1
    assert bool(cat[0]['replaced_saturated'])
    assert float(cat[0]['flux']) == pytest.approx(5000.0)
    _assert_photometry_of(cat[0], 5000.0, 12.0)


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_nan_position_satstar_does_not_shift_magnitudes(tmp_path, monkeypatch, flavour):
    """A satstar with a non-finite position ahead of the matched one is cut
    before matching; the matched row must get the matched star's magnitudes,
    not those of the star that used to sit at the same unfiltered index."""
    sat = _satstars([0.0, 0.0], [100000.0, 5000.0], [50.0, 12.0], nan_rows=[0])
    cat = _replace(tmp_path, monkeypatch, _catalog(flavour), sat)
    assert len(cat) == 1
    assert bool(cat[0]['replaced_saturated'])
    assert float(cat[0]['flux']) == pytest.approx(5000.0)
    _assert_photometry_of(cat[0], 5000.0, 12.0)


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_matched_and_appended_rows_each_get_their_own_photometry(
        tmp_path, monkeypatch, flavour):
    """Two satstars, one on the catalog row and one 2" away: the matched row and
    the appended row each carry the photometry of their own star."""
    cat = _replace(tmp_path, monkeypatch, _catalog(flavour),
                   _satstars([0.0, 2.0], [5000.0, 7000.0], [12.0, 15.0]))
    assert len(cat) == 2
    assert all(np.asarray(cat['replaced_saturated'], bool))
    _assert_photometry_of(cat[0], 5000.0, 12.0)
    _assert_photometry_of(cat[1], 7000.0, 15.0)


def test_catalog_without_flux_jy_is_left_without_it(tmp_path, monkeypatch):
    """The per-band (indivexp) call sees tables with no flux_jy yet; the
    function must not invent the column there (merge_daophot adds it)."""
    cat = _catalog('flux')
    for colname in ('flux_jy', 'eflux_jy', 'mag_ab', 'mag_vega', 'emag_ab'):
        cat.remove_column(colname)
    cat = _replace(tmp_path, monkeypatch, cat, _satstars([0.0, 2.0], [5000.0, 7000.0], [12.0, 15.0]))
    assert len(cat) == 2
    for colname in ('flux_jy', 'eflux_jy'):
        assert colname not in cat.colnames
    assert list(np.asarray(cat['flux'], float)) == pytest.approx([5000.0, 7000.0])


def test_catalog_without_pixel_area_gets_nan_flux_jy_not_an_error(tmp_path, monkeypatch):
    """No pixelscale_deg2 and no PIXAREF: the conversion is skipped, and the
    rows it writes say so with NaN flux_jy (not the old daophot value)."""
    cat = _catalog('flux')
    del cat.meta['pixelscale_deg2']
    cat = _replace(tmp_path, monkeypatch, cat, _satstars([0.0, 2.0], [5000.0, 7000.0], [12.0, 15.0]))
    assert len(cat) == 2
    assert bool(cat[0]['replaced_saturated']) and bool(cat[1]['replaced_saturated'])
    for colname in ('flux_jy', 'eflux_jy', 'mag_ab'):
        assert np.all(np.isnan(np.asarray(cat[colname], float))), colname


def _rejected(flux, flux_err, reason='implied_peak_gate', qfit=0.5):
    """One gate-rejected satstar candidate on the catalog row."""
    return Table({'skycoord_fit': SkyCoord([RA0] * u.deg, [DEC0] * u.deg),
                  'flux_fit': [flux], 'flux_err': [flux_err],
                  'reject_reason': [reason], 'qfit': [qfit]})


def test_gray_zone_correction_moves_flux_jy_and_magnitudes_with_the_flux(
        tmp_path, monkeypatch):
    """The gray-zone clip correction adopts a rejected wing-fit flux 0.02-0.5
    mag brighter.  In the cross-band call the row's flux_jy / mag_* were
    derived from the clipped flux, so they must move with it (production m7:
    101 F212N + 767 F480M corrected rows kept the clipped flux_jy and mag_ab)."""
    monkeypatch.setattr(MC, 'load_rejected_satstar_catalog',
                        lambda *a, **k: _rejected(1100.0, 8.0))
    # the accepted satstar is 10" away: appended, never matched to the row
    cat = _replace(tmp_path, monkeypatch, _catalog('flux'),
                   _satstars([10.0], [5000.0], [12.0]))
    row = cat[0]
    assert not bool(row['replaced_saturated'])
    assert bool(row['satclip_corrected'])
    assert float(row['flux']) == pytest.approx(1100.0)
    new_err = np.hypot(8.0, 0.5 * 100.0)
    assert float(row['dflux']) == pytest.approx(new_err)
    _assert_photometry_of(row, 1100.0, new_err)
    assert float(row['satclip_corr_mag']) == pytest.approx(
        2.5 * np.log10(1100.0 / 1000.0))
    # the appended satstar row is untouched by the correction
    _assert_photometry_of(cat[1], 5000.0, 12.0)


def test_gray_zone_correction_without_derived_columns_still_corrects_flux(
        tmp_path, monkeypatch):
    """The per-band call's tables have no flux_jy / mag_*: only the flux and
    its error change, and no column is invented."""
    monkeypatch.setattr(MC, 'load_rejected_satstar_catalog',
                        lambda *a, **k: _rejected(1100.0, 8.0))
    cat = _catalog('flux')
    for colname in ('flux_jy', 'eflux_jy', 'mag_ab', 'mag_vega', 'emag_ab'):
        cat.remove_column(colname)
    cat = _replace(tmp_path, monkeypatch, cat, _satstars([10.0], [5000.0], [12.0]))
    assert bool(cat[0]['satclip_corrected'])
    assert float(cat[0]['flux']) == pytest.approx(1100.0)
    for colname in ('flux_jy', 'eflux_jy', 'mag_ab', 'mag_vega', 'emag_ab'):
        assert colname not in cat.colnames


def test_gray_zone_correction_without_flux_error_keeps_the_error_columns(
        tmp_path, monkeypatch):
    """No flux-error column: there is no new error to propagate, so
    eflux_jy / emag_ab keep their values while flux_jy / mag_* move."""
    monkeypatch.setattr(MC, 'load_rejected_satstar_catalog',
                        lambda *a, **k: _rejected(1100.0, 8.0))
    cat = _catalog('flux')
    cat.remove_column('dflux')
    old_ejy, old_emag = float(cat['eflux_jy'][0]), float(cat['emag_ab'][0])
    cat = _replace(tmp_path, monkeypatch, cat, _satstars([10.0], [5000.0], [12.0]))
    row = cat[0]
    assert bool(row['satclip_corrected'])
    assert float(row['flux_jy']) == pytest.approx(_jy(1100.0), rel=1e-9)
    assert float(row['mag_ab']) == pytest.approx(_abmag(1100.0), abs=1e-9)
    assert float(row['eflux_jy']) == pytest.approx(old_ejy, rel=1e-12)
    assert float(row['emag_ab']) == pytest.approx(old_emag, rel=1e-12)




def _catalog_two_rows(flavour):
    """Two clipped daophot rows 3" apart (RA0, DEC0 and DEC0 + 3"), each with
    photometry derived from its own flux."""
    fluxcol, errcol = (('flux', 'dflux') if flavour == 'flux'
                       else ('flux_fit', 'flux_err'))
    fluxes, errs = np.array([1000.0, 2000.0]), np.array([5.0, 6.0])
    jy, ejy = _jy(fluxes), _jy(errs)
    cat = Table({'skycoord': SkyCoord([RA0, RA0] * u.deg,
                                      [DEC0, DEC0 + 3.0 / 3600.0] * u.deg),
                 fluxcol: fluxes, errcol: errs,
                 'flux_jy': jy * u.Jy, 'eflux_jy': ejy * u.Jy,
                 'mag_ab': (-2.5 * np.log10(jy) + MC.ABMAG_OFFSET) * u.mag,
                 'mag_vega': (-2.5 * np.log10(jy / ZEROPOINT_JY)) * u.mag,
                 'emag_ab': (2.5 / np.log(10) * ejy / jy) * u.mag})
    cat.meta['pixelscale_deg2'] = AREA_DEG2 * u.deg ** 2
    return cat


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_two_matched_rows_each_get_the_photometry_of_their_own_satstar(
        tmp_path, monkeypatch, flavour):
    """Two catalog rows both replaced, the satstars listed in the opposite order
    to the rows: each row must end up with the flux_jy / eflux_jy / mag_* of the
    star it matched, not those of its neighbour (a single matched row cannot
    tell an index mix-up from a correct write)."""
    sat = _satstars([3.0, 0.0], [7000.0, 5000.0], [15.0, 12.0])
    cat = _replace(tmp_path, monkeypatch, _catalog_two_rows(flavour), sat)
    assert len(cat) == 2
    assert all(np.asarray(cat['replaced_saturated'], bool))
    assert float(cat[0]['flux']) == pytest.approx(5000.0)
    assert float(cat[1]['flux']) == pytest.approx(7000.0)
    _assert_photometry_of(cat[0], 5000.0, 12.0)
    _assert_photometry_of(cat[1], 7000.0, 15.0)


def _twice(tmp_path, monkeypatch, first, second):
    """Per-band call, then cross-band call, each given (rejected, satstars)."""
    cat = _catalog('flux')
    for rejected, satstar in (first, second):
        monkeypatch.setattr(MC, 'load_rejected_satstar_catalog',
                            lambda *a, **k: rejected)
        cat = _replace(tmp_path, monkeypatch, cat, satstar)
    return cat


FAR = [10.0], [5000.0], [12.0]          # an accepted satstar away from the row


def test_second_call_keeps_an_earlier_gray_zone_correction(tmp_path, monkeypatch):
    """#1508: the row holds the adopted flux, so the second call measures no
    shift; the row must not lose its flag and magnitude."""
    cat = _twice(tmp_path, monkeypatch, (_rejected(1100.0, 8.0), _satstars(*FAR)),
                 (_rejected(1100.0, 8.0), _satstars(*FAR)))
    assert len(cat) == 2
    assert list(cat['satclip_corrected']) == [True, False]
    assert list(cat['satstar_gate_rejected']) == [True, False]
    assert float(cat['flux'][0]) == pytest.approx(1100.0)
    assert float(cat['satclip_corr_mag'][0]) == pytest.approx(
        2.5 * np.log10(1100.0 / 1000.0))
    assert np.isnan(cat['satclip_corr_mag'][1])


def test_second_call_that_replaces_the_flux_drops_the_correction(
        tmp_path, monkeypatch):
    """An accepted satstar on the row takes over its flux: it is no longer the
    corrected one."""
    cat = _twice(tmp_path, monkeypatch, (_rejected(1100.0, 8.0), _satstars(*FAR)),
                 (None, _satstars([0.0, 10.0], [5000.0, 5000.0], [12.0, 12.0])))
    assert len(cat) == 2
    assert float(cat['flux'][0]) == pytest.approx(5000.0)
    assert not np.any(cat['satclip_corrected'])
    assert np.all(np.isnan(cat['satclip_corr_mag']))


def test_second_correction_records_the_total_shift(tmp_path, monkeypatch):
    """A brighter wing fit in the second call moves the flux again;
    ``satclip_corr_mag`` stays the distance to the standard-fit flux."""
    cat = _twice(tmp_path, monkeypatch, (_rejected(1100.0, 8.0), _satstars(*FAR)),
                 (_rejected(1200.0, 8.0), _satstars(*FAR)))
    assert bool(cat['satclip_corrected'][0])
    assert float(cat['flux'][0]) == pytest.approx(1200.0)
    assert float(cat['satclip_corr_mag'][0]) == pytest.approx(
        2.5 * np.log10(1200.0 / 1000.0))


def test_true_flag_without_a_magnitude_is_not_kept(tmp_path, monkeypatch):
    """Tables written before #1508 can carry True on rows that were never
    corrected (NaN magnitude); a rerun must not adopt those."""
    monkeypatch.setattr(MC, 'load_rejected_satstar_catalog', lambda *a, **k: None)
    cat = _catalog('flux')
    cat['satclip_corrected'] = [True]
    cat['satclip_corr_mag'] = [np.nan]
    cat = _replace(tmp_path, monkeypatch, cat, _satstars(*FAR))
    assert not np.any(cat['satclip_corrected'])
