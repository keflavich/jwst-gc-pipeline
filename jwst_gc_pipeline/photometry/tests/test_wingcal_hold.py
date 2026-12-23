"""The wing-calibration hold radius (``SATSTAR_WINGCAL_HOLD_R``).

Buckets beyond a filter's hold radius are measured and pooled but not
applied, so C(r_mask) is held at C(R) for larger masks.  Default: no hold (the 10678 recipe sets
``F480M:5``).
"""
import builtins

import numpy as np
import pytest
from astropy.table import Table

from jwst_gc_pipeline.photometry import merge_catalogs as MC
from jwst_gc_pipeline.photometry.wingcal import (
    HOLD_ENV, hold_bucket_mask, interp_wingcal_ratio, wingcal_hold_radius)
from jwst_gc_pipeline.reduction import saturated_star_finding as SSF

RS = [3, 4, 5, 6, 8, 10]
CS = [1.05, 1.08, 1.11, 1.20, 1.21, 1.33]


@pytest.mark.parametrize('spec, filt, want', [
    (None, 'F480M', None), (None, 'F212N', None), ('F480M:5', 'f480m', 5.0),
    ('', 'F480M', None), ('F212N:7, F480M:4', 'F480M', 4.0),
    ('F212N:7,F480M:4', 'F212N', 7.0), ('F212N:7', 'F480M', None),
    ('f480m:6.5', 'F480M', 6.5)])
def test_hold_radius_parsing(spec, filt, want):
    env = {} if spec is None else {HOLD_ENV: spec}
    assert wingcal_hold_radius(filt, env) == want


@pytest.mark.parametrize('spec', ['F480M', 'F480M:x', 'F480M:0', 'F480M:-1',
                                  'F480M:nan'])
def test_hold_radius_malformed_raises(spec):
    with pytest.raises(ValueError, match=HOLD_ENV):
        wingcal_hold_radius('F480M', {HOLD_ENV: spec})


def test_hold_mask_and_interp_hold_beyond_the_radius():
    keep = hold_bucket_mask(RS, 'F480M', {HOLD_ENV: 'F480M:5'})
    assert keep.tolist() == [True, True, True, False, False, False]
    rs, vs = np.asarray(RS, float)[keep], np.asarray(CS)[keep]
    c = interp_wingcal_ratio(np.array([4.0, 5.0, 7.0, 12.0]), rs, vs)
    assert c.tolist() == pytest.approx([1.08, 1.11, 1.11, 1.11])
    assert hold_bucket_mask(RS, 'F212N', {HOLD_ENV: 'F480M:5'}).all()
    assert hold_bucket_mask(RS, 'F480M', {}).all()


def _tree(tmp_path, band):
    pdir = tmp_path / band / 'pipeline'
    pdir.mkdir(parents=True)
    (tmp_path / 'catalogs').mkdir()
    for name in ('a', 'b'):
        Table({'rmask_px': RS, 'ratio_median': CS, 'n_stars': [9] * len(RS),
               'ratio_madstd': [0.01] * len(RS)}).write(
            pdir / f'{name}_m7_wingcal_calibrators.fits', overwrite=True)


def _satstar(rmask):
    n = len(rmask)
    return Table({'flux_fit': np.full(n, 1000.0), 'flux_err': np.full(n, 10.0),
                  'wingcal_ratio': np.ones(n),
                  'wingcal_rmask': np.asarray(rmask, float)})


@pytest.mark.parametrize('spec, c8', [('F480M:5', 1.11), (None, 1.21),
                                      ('', 1.21), ('F480M:6', 1.20)])
def test_pooled_application_holds_f480m(tmp_path, monkeypatch, spec, c8):
    if spec is None:
        monkeypatch.delenv(HOLD_ENV, raising=False)
    else:
        monkeypatch.setenv(HOLD_ENV, spec)
    _tree(tmp_path, 'F480M')
    out = MC.apply_pooled_wingcal(_satstar([4.0, 8.0]), 'f480m',
                                  basepath=str(tmp_path), phase='m7')
    assert out['wingcal_ratio'].tolist() == pytest.approx([1.08, c8], abs=2e-3)
    assert out['flux_fit'][1] == pytest.approx(1000.0 / c8, rel=2e-3)
    assert out.meta['WCHOLDR'] == {'F480M:5': 5.0, None: 0.0, '': 0.0,
                                   'F480M:6': 6.0}[spec]


def test_pooled_application_does_not_hold_f212n(tmp_path, monkeypatch):
    monkeypatch.setenv(HOLD_ENV, 'F480M:5')
    _tree(tmp_path, 'F212N')
    out = MC.apply_pooled_wingcal(_satstar([8.0]), 'f212n',
                                  basepath=str(tmp_path), phase='m7')
    assert out['wingcal_ratio'][0] == pytest.approx(1.21, abs=2e-3)
    assert out.meta['WCHOLDR'] == 0.0


def test_hold_radius_reaches_the_merged_catalog_keys():
    assert 'WCHOLDR' in MC.WINGCAL_PROVENANCE_KEYS


@pytest.mark.parametrize('filt, c8', [('F480M', 1.11), ('F212N', 1.21),
                                     (None, 1.21)])
def test_per_frame_application_holds(monkeypatch, filt, c8):
    """A frame with >= 8 calibrators applies its own C(r), with the same hold;
    the buckets beyond it are still published for the pool."""
    monkeypatch.setenv(HOLD_ENV, 'F480M:5')
    monkeypatch.delenv('SATSTAR_WINGCAL', raising=False)
    monkeypatch.setattr(builtins, 'satstar_wingcal_measurements', None,
                        raising=False)
    cal = {r: (c, 9, 0.01) for r, c in zip(RS, CS)}
    monkeypatch.setattr(SSF, '_wing_selfcal', lambda *a, **k: cal)
    tab = Table({'flux_fit': [1000.0, 1000.0], 'flux_err': [10.0, 10.0],
                 'wingcal_rmask': [4.0, 8.0]})
    out = SSF.apply_wing_selfcal(tab, None, None, None, None, filtername=filt)
    assert out['wingcal_ratio'].tolist() == pytest.approx([1.08, c8])
    assert builtins.satstar_wingcal_measurements['rmask_px'].tolist() == RS
