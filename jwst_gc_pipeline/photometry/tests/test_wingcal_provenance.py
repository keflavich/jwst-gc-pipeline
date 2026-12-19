"""Provenance of the pooled wing calibration (#1041) in merged catalogs.

The pooled C(r) table ``catalogs/{band}_pooled_wingcal[_<phase>].ecsv`` is
shared by every observation on a tree and rebuilt whenever the calibrator
files change, so a catalog merged earlier cannot be traced back to the table
its satstar fluxes were divided by.  These tests pin the three records that
fix that: the sha256 of the applied table in the catalog header, an immutable
per-observation copy of the table, and the applied factor on every
substituted or appended satstar row.
"""
import hashlib
import os

import numpy as np
import pytest
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from jwst_gc_pipeline.photometry import merge_catalogs as MC


RA0, DEC0 = 266.5, -28.7


def _write_calibrators(pdir, phase_tok='m7', values=((1.05, 1.10), (1.07, 1.14))):
    """Two exposures' per-frame calibrator buckets (rmask 3 and 5 px)."""
    for name, (r3, r5) in zip(('a', 'b'), values):
        Table({'rmask_px': [3, 5], 'ratio_median': [r3, r5],
               'n_stars': [4, 6], 'ratio_madstd': [0.02, 0.03]}).write(
            pdir / f'{name}_{phase_tok}_wingcal_calibrators.fits', overwrite=True)


def _tree(tmp_path, band='F410M'):
    pdir = tmp_path / band / 'pipeline'
    pdir.mkdir(parents=True)
    (tmp_path / 'catalogs').mkdir()
    return pdir


def _satstar(ratios=(1.0, 1.02, 1.0), rmask=(3.0, 3.0, np.nan)):
    n = len(ratios)
    return Table({'flux_fit': np.full(n, 1000.0),
                  'flux_err': np.full(n, 10.0),
                  'wingcal_ratio': np.asarray(ratios, float),
                  'wingcal_rmask': np.asarray(rmask, float)})


def _frozen_path(base, meta):
    return os.path.join(str(base), 'catalogs', MC.WINGCAL_APPLIED_SUBDIR,
                        meta['WCTABLE'])


def _sha_of(path):
    with open(path, 'rb') as fh:
        return hashlib.sha256(fh.read()).hexdigest()


# --------------------------------------------------------------------------
# header sha256 + frozen copy
# --------------------------------------------------------------------------

def test_header_sha_is_the_sha_of_the_frozen_copy(tmp_path):
    pdir = _tree(tmp_path)
    _write_calibrators(pdir)
    out = MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                                  phase='m7', proposal_id='10678', field='63')
    meta = out.meta
    assert len(meta['WCSHA']) == 64
    assert meta['WCNAPP'] == 1
    assert meta['WCMAXSE'] == pytest.approx(MC.wingcal_max_se())
    pooled = Table.read(MC.pooled_wingcal_path(str(tmp_path), 'f410m', 'm7'),
                        format='ascii.ecsv')
    assert meta['WCSEL'] == pooled.meta['WCALSEL'] != ''
    # per-observation, phase-tagged, content-addressed name
    assert meta['WCTABLE'] == (f"f410m_pooled_wingcal_m7_jw10678_o063_"
                               f"{meta['WCSHA'][:12]}.ecsv")
    frozen = _frozen_path(tmp_path, meta)
    assert _sha_of(frozen) == meta['WCSHA']
    # the frozen copy is the applied table: same C(r) as the shared one now
    t = Table.read(frozen, format='ascii.ecsv')
    np.testing.assert_allclose(t['ratio'], pooled['ratio'])
    np.testing.assert_allclose(t['ratio_se'], pooled['ratio_se'])


def test_frozen_copy_outlives_a_rebuild_of_the_shared_table(tmp_path):
    """The failure this fixes: a later run's calibrator files rebuild the
    shared per-band table, and the earlier catalog's C(r) is gone."""
    pdir = _tree(tmp_path)
    _write_calibrators(pdir)
    first = MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                                    phase='m7', proposal_id='10678', field='63')
    f1 = _frozen_path(tmp_path, first.meta)
    r_first = float(first['wingcal_ratio'][0])

    # a later observation's run rewrites the calibrators (newer mtime)
    _write_calibrators(pdir, values=((1.20, 1.25), (1.22, 1.30)))
    later = os.path.getmtime(MC.pooled_wingcal_path(str(tmp_path), 'f410m', 'm7')) + 10
    for f in pdir.glob('*_wingcal_calibrators.fits'):
        os.utime(f, (later, later))
    second = MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                                     phase='m7', proposal_id='10678', field='64')
    assert second.meta['WCSHA'] != first.meta['WCSHA']
    assert float(second['wingcal_ratio'][0]) > r_first + 0.1

    # the first catalog's table is still there, byte for byte
    assert os.path.exists(f1)
    assert _sha_of(f1) == first.meta['WCSHA']
    t1 = Table.read(f1, format='ascii.ecsv')
    r3 = float(t1['ratio'][t1['rmask_px'] == 3][0])
    assert r3 == pytest.approx(r_first)


def test_sha_is_stable_between_a_built_and_a_reloaded_table(tmp_path):
    """The first call builds the table in memory, the second reads it back
    from disk.  Both must hash the same, or every merge would write a new
    frozen copy of an unchanged table."""
    pdir = _tree(tmp_path)
    _write_calibrators(pdir)
    a = MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                                phase='m7', proposal_id='10678', field='63')
    b = MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                                phase='m7', proposal_id='10678', field='63')
    assert a.meta['WCSHA'] == b.meta['WCSHA']
    frozen_dir = tmp_path / 'catalogs' / MC.WINGCAL_APPLIED_SUBDIR
    assert len(list(frozen_dir.iterdir())) == 1


def test_existing_frozen_copy_is_never_rewritten(tmp_path):
    pdir = _tree(tmp_path)
    _write_calibrators(pdir)
    a = MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                                phase='m7')
    f = _frozen_path(tmp_path, a.meta)
    os.utime(f, (1.0e9, 1.0e9))
    MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                            phase='m7')
    assert os.path.getmtime(f) == 1.0e9


@pytest.mark.parametrize('proposal_id,field,label', [
    ('10678', '63', '_jw10678_o063'),
    ('2221', '1', '_jw02221_o001'),        # jw_prefix zero-pads to five digits
    (2221, '001', '_jw02221_o001'),
    ('0618', None, '_jw00618'),
    ('pilot-A', '63', '_pilotA_o063'),     # not a proposal number: no 'jw'
    (None, None, ''),
    ('', '', ''),
])
def test_obs_label_uses_the_padded_jw_prefix(proposal_id, field, label):
    assert MC._wingcal_obs_label(proposal_id, field) == label


def test_frozen_copy_name_of_a_four_digit_proposal(tmp_path):
    pdir = _tree(tmp_path)
    _write_calibrators(pdir)
    a = MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                                phase='m7', proposal_id='2221', field='1')
    assert a.meta['WCTABLE'] == (
        f"f410m_pooled_wingcal_m7_jw02221_o001_{a.meta['WCSHA'][:12]}.ecsv")
    assert os.path.exists(_frozen_path(tmp_path, a.meta))


def test_no_pooled_division_records_none(tmp_path):
    pdir = _tree(tmp_path)
    _write_calibrators(pdir)
    # every row already carries a per-frame ratio: the pooled table is not used
    out = MC.apply_pooled_wingcal(_satstar(ratios=(1.03, 1.02, 1.01),
                                           rmask=(3.0, 3.0, 3.0)),
                                  'f410m', basepath=str(tmp_path), phase='m7')
    assert out.meta['WCSHA'] == 'none'
    assert out.meta['WCNAPP'] == 0
    assert out.meta['WCTABLE'] == ''
    assert not (tmp_path / 'catalogs' / MC.WINGCAL_APPLIED_SUBDIR).exists()


def test_table_without_wingcal_columns_records_none(tmp_path):
    _tree(tmp_path)
    t = Table({'flux_fit': [1.0]})
    out = MC.apply_pooled_wingcal(t, 'f410m', basepath=str(tmp_path))
    assert out.meta['WCSHA'] == 'none'
    assert out.meta['WCNAPP'] == 0


def test_unwritable_tree_still_records_the_sha(tmp_path, monkeypatch):
    pdir = _tree(tmp_path)
    _write_calibrators(pdir)

    def _refuse(*a, **k):
        raise OSError('read-only file system')
    real_replace = os.replace
    # build (and write) the shared table first, then refuse the frozen write
    MC.load_pooled_wingcal('f410m', str(tmp_path), phase='m7')
    monkeypatch.setattr(MC.os, 'replace', _refuse)
    out = MC.apply_pooled_wingcal(_satstar(), 'f410m', basepath=str(tmp_path),
                                  phase='m7')
    monkeypatch.setattr(MC.os, 'replace', real_replace)
    assert len(out.meta['WCSHA']) == 64
    assert out.meta['WCTABLE'] == ''
    assert out.meta['WCNAPP'] == 1


def test_provenance_keys_survive_the_cross_band_prefix():
    """The cross-band merge keeps band + key[:4] (``212WCSH``): every key must
    stay distinct after that truncation, or the sha is overwritten."""
    keys = MC.WINGCAL_PROVENANCE_KEYS + ('WCROWSRC',)
    assert len({k[:4] for k in keys}) == len(keys)
    assert all(len(k) <= 8 for k in keys)


# --------------------------------------------------------------------------
# per-row factor through the consolidation
# --------------------------------------------------------------------------

def _per_exposure_rows(ratios, pooled, fluxes):
    n = len(ratios)
    t = Table()
    t['skycoord_fit'] = SkyCoord(np.full(n, RA0) * u.deg,
                                 np.full(n, DEC0) * u.deg)
    t['flux_fit'] = np.asarray(fluxes, float)
    t[MC._SATSTAR_EXPKEY_COL] = np.array(
        [f'jw10678063001_02101_{e:05d}_nrcalong' for e in range(n)])
    t[MC._SATSTAR_ITER_COL] = np.array(['m7'] * n)
    t['wingcal_ratio'] = np.asarray(ratios, float)
    t['wingcal_pooled'] = np.asarray(pooled, bool)
    return t


def test_dedup_publishes_the_median_factor_and_pooled_fraction():
    t = _per_exposure_rows(ratios=[1.10, 1.02, 1.04, 1.06],
                           pooled=[True, False, True, False],
                           fluxes=[1.0e4, 1.1e4, 0.9e4, 1.05e4])
    out = MC._dedup_satstar_catalog(t)
    assert len(out) == 1
    assert float(out['wingcal_ratio_median_fit'][0]) == pytest.approx(1.05)
    assert float(out['wingcal_pooled_frac'][0]) == pytest.approx(0.5)


def test_position_only_rows_do_not_enter_the_factor():
    t = _per_exposure_rows(ratios=[1.10, 1.02, 1.30],
                           pooled=[True, False, True],
                           fluxes=[1.0e4, 1.1e4, 1.2e4])
    t['position_only'] = np.array([False, False, True])
    out = MC._dedup_satstar_catalog(t)
    assert float(out['wingcal_ratio_median_fit'][0]) == pytest.approx(1.06)
    assert float(out['wingcal_pooled_frac'][0]) == pytest.approx(0.5)


# --------------------------------------------------------------------------
# replace_saturated: per-row columns and header keys on the merged catalog
# --------------------------------------------------------------------------

class _FakeSvo:
    @staticmethod
    def get_filter_list(_):
        t = Table({'filterID': ['JWST/NIRCam.F182M'], 'ZeroPoint': [850.0]})
        t.add_index('filterID')
        return t


def _run_replace(monkeypatch, tmp_path, satstar):
    monkeypatch.setattr(MC, 'load_satstar_catalog', lambda *a, **k: satstar)
    monkeypatch.setattr(MC, 'SvoFps', _FakeSvo)
    (tmp_path / 'reduction').mkdir(exist_ok=True)
    # catalog row 0 sits at satstar 0 (substituted); satstar 1 is appended
    cat = Table({
        'skycoord': SkyCoord([RA0] * u.deg, [DEC0] * u.deg),
        'flux_fit': [1000.0],
        'flux_err': [5.0],
        'x_fit': [512.0], 'y_fit': [300.0],
        'x_err': [0.01], 'y_err': [0.01],
    })
    MC.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    return cat


def _consolidated(with_ensemble=True, with_meta=True):
    sat = Table({
        'skycoord_fit': SkyCoord([RA0, RA0 + 0.01] * u.deg, [DEC0, DEC0] * u.deg),
        'flux_fit': [5000.0, 7000.0],
        'flux_err': [10.0, 10.0],
        'x_fit': [512.3, 1400.7], 'y_fit': [300.1, 1650.2],
        'x_err': [0.01, 0.01], 'y_err': [0.01, 0.01],
        'xcentroid': [512.3, 1400.7], 'ycentroid': [300.1, 1650.2],
        # representative exposure's own values
        'wingcal_ratio': [1.08, 1.0],
        'wingcal_pooled': [True, False],
    })
    if with_ensemble:
        sat['wingcal_ratio_median_fit'] = [1.05, 1.03]
        sat['wingcal_pooled_frac'] = [0.5, 0.25]
    if with_meta:
        MC._set_wingcal_provenance(sat, sha='ab' * 32,
                                   table='f182m_pooled_wingcal_m7_abababababab.ecsv',
                                   n_applied=3, selection='0123456789abcdef')
    return sat


def test_substituted_and_appended_rows_carry_the_factor(monkeypatch, tmp_path):
    cat = _run_replace(monkeypatch, tmp_path, _consolidated())
    assert len(cat) == 2
    assert bool(cat['replaced_saturated'][0])
    np.testing.assert_allclose(cat['satstar_wingcal_ratio'], [1.05, 1.03])
    np.testing.assert_allclose(cat['satstar_wingcal_pooled_frac'], [0.5, 0.25])
    assert cat.meta['WCSHA'] == 'ab' * 32
    assert cat.meta['WCTABLE'].endswith('abababababab.ecsv')
    assert cat.meta['WCNAPP'] == 3
    assert cat.meta['WCROWSRC'] == 'ensemble_median'


def test_legacy_cache_falls_back_and_says_so(monkeypatch, tmp_path):
    """A consolidated cache written before this change: no ensemble factor,
    no header keys.  The rows get the representative exposure's values and the
    header says the table is unrecorded."""
    cat = _run_replace(monkeypatch, tmp_path,
                       _consolidated(with_ensemble=False, with_meta=False))
    np.testing.assert_allclose(cat['satstar_wingcal_ratio'], [1.08, 1.0])
    np.testing.assert_allclose(cat['satstar_wingcal_pooled_frac'], [1.0, 0.0])
    assert cat.meta['WCSHA'] == 'unrecorded'
    assert cat.meta['WCROWSRC'] == 'representative'


def test_header_keys_round_trip_through_fits(monkeypatch, tmp_path):
    cat = _run_replace(monkeypatch, tmp_path, _consolidated())
    fn = tmp_path / 'merged.fits'
    cat.write(fn)
    back = Table.read(fn)
    assert back.meta['WCSHA'] == 'ab' * 32
    assert back.meta['WCROWSRC'] == 'ensemble_median'
    np.testing.assert_allclose(back['satstar_wingcal_ratio'], [1.05, 1.03])


# --------------------------------------------------------------------------
# end to end through load_satstar_catalog: the consolidated cache keeps it
# --------------------------------------------------------------------------

def _write_exposure(path, ratio):
    t = Table()
    n = 3
    t['x_fit'] = np.arange(n, dtype=float) + 100
    t['y_fit'] = np.arange(n, dtype=float) + 100
    t['flux_fit'] = np.full(n, 1000.0)
    t['flux_err'] = np.full(n, 10.0)
    t['skycoord_fit'] = SkyCoord(np.linspace(266.5, 266.6, n) * u.deg,
                                 np.linspace(-28.6, -28.7, n) * u.deg)
    t['wingcal_ratio'] = np.full(n, ratio)
    t['wingcal_rmask'] = np.full(n, 3.0)
    t.write(path, overwrite=True)


def test_consolidated_cache_carries_the_provenance(tmp_path):
    pdir = _tree(tmp_path, band='F770W')
    _write_calibrators(pdir, phase_tok='m6')
    stem = 'jw06151002001_02103_0000{}_mirimage_o002_crf_resbgsub_m6_satstar_catalog.fits'
    _write_exposure(pdir / stem.format(1), 1.0)     # skipped -> pooled
    _write_exposure(pdir / stem.format(2), 1.02)    # per-frame calibrated
    base = str(tmp_path) + '/'
    out = MC.load_satstar_catalog('f770w', target='w51', basepath=base)
    assert len(out) == 3
    assert len(out.meta['WCSHA']) == 64
    assert out.meta['WCNAPP'] == 3
    r3 = float(Table.read(_frozen_path(tmp_path, out.meta),
                          format='ascii.ecsv')['ratio'][0])
    np.testing.assert_allclose(out['wingcal_ratio_median_fit'],
                               np.median([r3, 1.02]))
    np.testing.assert_allclose(out['wingcal_pooled_frac'], 0.5)

    # second read: served from the cache, keys intact
    again = MC.load_satstar_catalog('f770w', target='w51', basepath=base)
    assert again.meta['WCSHA'] == out.meta['WCSHA']
    assert again.meta['WCTABLE'] == out.meta['WCTABLE']


def test_cache_keys_do_not_depend_on_the_dedup_keeping_meta(tmp_path, monkeypatch):
    """The consolidation copies the keys onto the cache table explicitly, so a
    dedup or column pass that rebuilds the table cannot drop them."""
    pdir = _tree(tmp_path, band='F770W')
    _write_calibrators(pdir, phase_tok='m6')
    stem = 'jw06151002001_02103_0000{}_mirimage_o002_crf_resbgsub_m6_satstar_catalog.fits'
    _write_exposure(pdir / stem.format(1), 1.0)
    _write_exposure(pdir / stem.format(2), 1.02)
    real_dedup = MC._dedup_satstar_catalog

    def _dedup_dropping_meta(tbl, *a, **k):
        out = real_dedup(tbl, *a, **k)
        out.meta.clear()
        return out
    monkeypatch.setattr(MC, '_dedup_satstar_catalog', _dedup_dropping_meta)
    base = str(tmp_path) + '/'
    MC.load_satstar_catalog('f770w', target='w51', basepath=base)
    cache = MC.consolidated_satstar_cache_path(base, 'f770w', '')
    assert len(Table.read(cache).meta['WCSHA']) == 64
