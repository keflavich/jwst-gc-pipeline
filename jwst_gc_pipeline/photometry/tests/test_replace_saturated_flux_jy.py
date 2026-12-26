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
