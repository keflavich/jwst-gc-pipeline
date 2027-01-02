"""The cross-band merge does not re-append satstars to per-band tables (#1499).

``merge_catalogs`` (per band) calls ``replace_saturated`` and appends every
satstar that matched no daophot row.  The per-band dedup
(``_clean_offfov_dups_and_offfield``) and vetting (phantom-satstar veto) then
remove some of those rows on purpose, and the cross-band ``merge_catalogs``
reads the curated ``_vetted`` table and calls ``replace_saturated`` again with
the same satstar scope.  Appending there re-added the removed rows:
1,289 F212N + 587 F480M rows in the 68 production m7 merged catalogs, of which
1,548 sit within 1.0" of a replaced row the dedup kept, 326 at the exact
position of a row vetting removed, and 2 are unexplained (o040 F212N).

``append_unmatched=False`` keeps the overwrite of matched rows and drops the
append; the cross-band call passes it when the table already carries
``replaced_saturated``.  A table without that column (an i2d-flow table never
seen by replace_saturated) is treated as before.

Synthetic and CPU-only.
"""

import types

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from jwst_gc_pipeline.photometry import merge_catalogs as MC
from jwst_gc_pipeline.photometry.tests.test_replace_saturated_flux_jy import (
    _assert_photometry_of, _catalog, _satstars)
from jwst_gc_pipeline.photometry.tests.test_frame_pixel_area_wiring import _FakeSvo


def _replace(tmp_path, monkeypatch, cat, satstar, **kwargs):
    monkeypatch.setattr(MC, 'load_satstar_catalog', lambda *a, **k: satstar)
    monkeypatch.setattr(MC, 'SvoFps', _FakeSvo)
    MC.replace_saturated(cat, 'f212n', basepath=str(tmp_path) + '/',
                         target='brick', **kwargs)
    return cat


def _two_satstars():
    """One satstar on the catalog row (overwrite) and one 2" away (no row
    within the tight radius or the mutual-nearest second pass: append)."""
    return _satstars([0.0, 2.0], [5000.0, 7000.0], [12.0, 15.0])


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_no_append_still_overwrites_the_matched_row(tmp_path, monkeypatch, flavour):
    cat = _replace(tmp_path, monkeypatch, _catalog(flavour), _two_satstars(),
                   append_unmatched=False)
    assert len(cat) == 1
    assert bool(cat[0]['replaced_saturated'])
    assert float(cat[0]['flux']) == pytest.approx(5000.0)
    _assert_photometry_of(cat[0], 5000.0, 12.0)


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_default_still_appends_the_unmatched_satstar(tmp_path, monkeypatch, flavour):
    """The i2d flow (and the per-band call) keep appending."""
    cat = _replace(tmp_path, monkeypatch, _catalog(flavour), _two_satstars())
    assert len(cat) == 2
    assert bool(cat[0]['replaced_saturated']) and bool(cat[1]['replaced_saturated'])
    _assert_photometry_of(cat[0], 5000.0, 12.0)
    _assert_photometry_of(cat[1], 7000.0, 15.0)


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_a_row_the_per_band_curation_removed_stays_removed(
        tmp_path, monkeypatch, flavour):
    """Per-band call appends the 2" satstar; the dedup / vetting removes it;
    the cross-band call on the curated table must not put it back."""
    sat = _two_satstars()
    cat = _replace(tmp_path, monkeypatch, _catalog(flavour), sat)
    assert len(cat) == 2
    cat.remove_row(1)                      # the per-band curation's removal
    again = _replace(tmp_path, monkeypatch, cat.copy(), sat,
                     append_unmatched=False)
    assert len(again) == 1
    assert bool(again[0]['replaced_saturated'])
    _assert_photometry_of(again[0], 5000.0, 12.0)
    # what the cross-band call did before the guard: the removed row returns
    before = _replace(tmp_path, monkeypatch, cat.copy(), sat)
    assert len(before) == 2


@pytest.mark.parametrize('flavour', ['flux', 'flux_fit'])
def test_no_append_logs_zero_newly_added(tmp_path, monkeypatch, capsys, flavour):
    """The bench criterion reads this line from the m7 log."""
    _replace(tmp_path, monkeypatch, _catalog(flavour), _two_satstars(),
             append_unmatched=False)
    assert '0 are newly added' in capsys.readouterr().out


# --- the cross-band call site ---------------------------------------------

class _Stop(Exception):
    pass


@pytest.mark.parametrize('per_band_replaced', [True, False])
def test_cross_band_merge_appends_only_for_a_table_without_replaced_saturated(
        monkeypatch, per_band_replaced):
    jfilts = Table({'filterID': ['JWST/NIRCam.F212N', 'JWST/NIRCam.F480M'],
                    'ZeroPoint': [1.0, 1.0]})
    monkeypatch.setattr(
        MC, 'SvoFps', types.SimpleNamespace(get_filter_list=lambda fac: jfilts))
    seen = {}

    def _replace_spy(tbl, **k):
        seen['append_unmatched'] = k.get('append_unmatched', True)
        raise _Stop
    monkeypatch.setattr(MC, 'flag_near_saturated', lambda tbl, **k: None)
    monkeypatch.setattr(MC, 'replace_saturated', _replace_spy)
    t = Table({'skycoord': SkyCoord([266.0] * u.deg, [-28.9] * u.deg)})
    if per_band_replaced:
        t['replaced_saturated'] = np.array([True])
    t.meta['filter'] = 'f212n'
    t.meta['FRMVAR'] = 'destreak_o002_crf'
    with pytest.raises(_Stop):
        MC.merge_catalogs([t], catalog_type='basic', module='nrcblong',
                          ref_filter='f212n', iteration_label='m7',
                          basepath='/nowhere/')
    assert seen == {'append_unmatched': not per_band_replaced}
