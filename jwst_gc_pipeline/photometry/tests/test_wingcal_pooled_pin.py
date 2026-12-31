"""A pinned pooled C(r) table (``SATSTAR_WINGCAL_POOLED_DIR``).

The merge rebuilds the shared per-phase pooled table whenever a calibrator
file on the tree is newer than it, so re-running a few observations of a
finished tree re-pools from their new calibrators.  With the folder set, the
merge applies the folder's table for its band and phase as written, leaves
the shared table alone, and raises when the folder has no table for the
phase.
"""
import hashlib
import io
import os
import time

import numpy as np
import pytest
from astropy.table import Table

from jwst_gc_pipeline.photometry import merge_catalogs as MC
from jwst_gc_pipeline.photometry.wingcal import (
    POOLED_DIR_ENV, pinned_pooled_dir, wingcal_method_signature)
from jwst_gc_pipeline.photometry.tests.test_wingcal_calibrator_provenance import (
    EXP1, EXP2, _calib, tree)  # noqa: F401  (tree is a fixture)


def _table_bytes(t):
    buf = io.StringIO()
    t.write(buf, format='ascii.ecsv')
    return buf.getvalue().encode('utf-8')


def _pin(folder, filtername, phase, ratio):
    """A pinned table as freeze_pooled_wingcal writes one (same serialiser)."""
    t = Table({'rmask_px': [5], 'ratio': [ratio], 'ratio_se': [0.004],
               'n_stars_total': [40], 'n_frames': [9]})
    t.meta['WCALSEL'] = 'pinned0000000000'
    fn = folder / os.path.basename(MC.pooled_wingcal_path('/x', filtername, phase))
    data = _table_bytes(t)
    fn.write_bytes(data)
    return fn, hashlib.sha256(data).hexdigest()


def _satstars(n=3):
    return Table({'flux_fit': np.full(n, 100.0), 'flux_err': np.full(n, 1.0),
                  'wingcal_ratio': np.ones(n), 'wingcal_rmask': np.full(n, 5.0)})


@pytest.mark.parametrize('value, want', [(None, None), ('', None), ('  ', None),
                                         ('/p/q', '/p/q')])
def test_pinned_pooled_dir_parsing(value, want):
    env = {} if value is None else {POOLED_DIR_ENV: value}
    assert pinned_pooled_dir(env) == want


def test_pinned_table_is_used_as_written_and_the_shared_one_is_untouched(
        tree, tmp_path, monkeypatch):
    base, pdir = tree
    cur = wingcal_method_signature()
    _calib(pdir, EXP1, 'm7', 1.10, method=cur)
    _calib(pdir, EXP2, 'm7', 1.30, method=cur)
    shared = MC.load_pooled_wingcal('f480m', str(base), phase='m7')
    shared_fn = MC.pooled_wingcal_path(str(base), 'f480m', 'm7')
    before = (open(shared_fn, 'rb').read(), os.stat(shared_fn).st_mtime_ns)
    # a rerun rewrites EXP1's calibrators: unpinned, the next merge re-pools
    fn = _calib(pdir, EXP1, 'm7', 1.50, method=cur)
    later = time.time() + 5
    os.utime(fn, (later, later))
    pins = tmp_path / 'pins'
    pins.mkdir()
    _pin(pins, 'f480m', 'm7', 1.044)
    monkeypatch.setenv(POOLED_DIR_ENV, str(pins))
    got = MC.load_pooled_wingcal('f480m', str(base), phase='m7')
    assert got['ratio'].tolist() == [pytest.approx(1.044)]
    assert got.meta['WCALSEL'] == 'pinned0000000000'
    assert (open(shared_fn, 'rb').read(), os.stat(shared_fn).st_mtime_ns) == before
    # and unpinned the same tree does re-pool (what the pin is for)
    monkeypatch.delenv(POOLED_DIR_ENV)
    repooled = MC.load_pooled_wingcal('f480m', str(base), phase='m7')
    assert repooled['ratio'].tolist() != shared['ratio'].tolist()


def test_the_phase_picks_its_own_pinned_file(tree, tmp_path, monkeypatch):
    base, _ = tree
    pins = tmp_path / 'pins'
    pins.mkdir()
    _pin(pins, 'f480m', 'm12', 1.05)
    _pin(pins, 'f480m', 'm7', 1.04)
    monkeypatch.setenv(POOLED_DIR_ENV, str(pins))
    assert MC.load_pooled_wingcal('f480m', str(base), phase='m2')['ratio'][0] == \
        pytest.approx(1.05)
    assert MC.load_pooled_wingcal('f480m', str(base), phase='m7')['ratio'][0] == \
        pytest.approx(1.04)


def test_a_missing_pinned_table_raises_instead_of_pooling(tree, tmp_path,
                                                          monkeypatch):
    base, pdir = tree
    _calib(pdir, EXP1, 'm6', 1.10, method=wingcal_method_signature())
    pins = tmp_path / 'pins'
    pins.mkdir()
    _pin(pins, 'f480m', 'm7', 1.04)
    monkeypatch.setenv(POOLED_DIR_ENV, str(pins))
    with pytest.raises(FileNotFoundError, match=POOLED_DIR_ENV):
        MC.load_pooled_wingcal('f480m', str(base), phase='m6')
    assert not os.path.exists(MC.pooled_wingcal_path(str(base), 'f480m', 'm6'))


def test_apply_records_the_sha_of_the_pinned_bytes(tree, tmp_path, monkeypatch):
    """WCSHA is the sha256 of the re-serialised table; for a table written
    by the same serialiser (a frozen copy) that is the sha of its bytes, so
    a pinned run names the same table as the run it was pinned from."""
    base, _ = tree
    pins = tmp_path / 'pins'
    pins.mkdir()
    _, sha = _pin(pins, 'f480m', 'm7', 1.25)
    monkeypatch.setenv(POOLED_DIR_ENV, str(pins))
    cat = MC.apply_pooled_wingcal(_satstars(), 'f480m', basepath=str(base),
                                  phase='m7', proposal_id='10678', field='040')
    assert cat.meta['WCSHA'] == sha
    assert cat.meta['WCNAPP'] == 3
    assert np.allclose(cat['flux_fit'], 100.0 / 1.25)
    assert cat['wingcal_pooled'].all()
