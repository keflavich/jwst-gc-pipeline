"""``scan.cutout_summary`` reports the same thing serially and on the thread pool.

The stats over every cutout frame and catalog go through ``scan._stat_all`` so
that ~2,600 cutout trees (123,407 files on 2026-12-12) fit in the hourly
refresh.  The summary itself -- counts, zero-byte files, orphan temps, newest
mtime -- must not change, and a file that vanishes between the glob and the
stat must be skipped, not fatal.
"""
import os

import pytest

from jwst_gc_pipeline.monitoring import scan

LABEL = 'probe5as'


def _touch(path, mtime, size=1):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b'x' * size)
    os.utime(path, (mtime, mtime))


@pytest.fixture
def tree(tmp_path, monkeypatch):
    base = tmp_path / 'cutouts' / LABEL
    for i in range(6):
        _touch(base / 'F212N' / 'pipeline' / f'jw{i:02d}_cal_cutout_{LABEL}.fits',
               2_000_000 + i)
    for i in range(3):
        _touch(base / 'F480M' / 'pipeline' / f'jw{i:02d}_cal_cutout_{LABEL}.fits',
               2_000_100 + i)
    # zero-byte frame and catalog: the storage-fault signature
    _touch(base / 'F480M' / 'pipeline' / f'jw99_cal_cutout_{LABEL}.fits',
           2_000_050, size=0)
    _touch(base / 'catalogs' / 'merged.fits', 2_000_200)       # newest
    _touch(base / 'catalogs' / 'merged.ecsv', 2_000_010, size=0)
    _touch(base / 'catalogs' / 'plot.png', 2_999_999)          # not stat'd
    _touch(base / 'F212N' / 'pipeline' / 'tmpabc123', 2_000_000)
    # globbed but gone by the time it is stat'd
    (base / 'F212N' / 'pipeline' / f'jw77_cal_cutout_{LABEL}.fits').symlink_to(
        tmp_path / 'does-not-exist.fits')
    monkeypatch.setattr(scan, 'basepath',
                        lambda target, cutout_label=None: str(base))
    return base


EXPECTED = {
    'n_frames': 11,          # 6 + 3 + zero-byte + dangling symlink
    'n_catalogs': 2,
    'n_pngs': 1,
    'filters': {'F212N': 7, 'F480M': 4},
    'empty_files': [f'jw99_cal_cutout_{LABEL}.fits', 'merged.ecsv'],
    'n_empty': 2,
    'orphan_tmp': ['tmpabc123'],
    'n_orphan_tmp': 1,
    'mtime': 2_000_200,
    'exists': True,
}


@pytest.mark.parametrize('threads', [1, 16])
def test_summary_values(tree, monkeypatch, threads):
    monkeypatch.setattr(scan, 'STAT_THREADS', threads)
    out = scan.cutout_summary('sgrb2', LABEL)
    for key, value in EXPECTED.items():
        assert out[key] == value, key


def test_serial_and_threaded_identical(tree, monkeypatch):
    got = {}
    for threads in (1, 16):
        monkeypatch.setattr(scan, 'STAT_THREADS', threads)
        got[threads] = scan.cutout_summary('sgrb2', LABEL)
    assert got[1] == got[16]


class _SpyPool:
    created = []

    def __init__(self, max_workers):
        _SpyPool.created.append(max_workers)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def map(self, fn, items):
        return map(fn, items)


@pytest.mark.parametrize('threads, expect_pool', [(16, [13]), (4, [4]), (1, [])])
def test_cutout_stats_use_pool(tree, monkeypatch, threads, expect_pool):
    # 13 = 11 frames + 2 catalogs; the pool is capped at the number of files.
    _SpyPool.created = []
    monkeypatch.setattr(scan, 'ThreadPoolExecutor', _SpyPool)
    monkeypatch.setattr(scan, 'STAT_THREADS', threads)
    out = scan.cutout_summary('sgrb2', LABEL)
    assert out['mtime'] == EXPECTED['mtime']
    assert _SpyPool.created == expect_pool


def test_stat_all_keeps_order(tmp_path, monkeypatch):
    monkeypatch.setattr(scan, 'STAT_THREADS', 16)
    paths = []
    for i in range(40):
        p = tmp_path / f'f{i:02d}'
        _touch(p, 1_000_000 + i)
        paths.append(str(p))
    paths.insert(7, str(tmp_path / 'missing'))
    got = scan._stat_all(scan._mtime_or_none, paths)
    assert got[7] is None
    assert [m for m in got if m is not None] == [1_000_000 + i for i in range(40)]


def test_empty_tree(tmp_path, monkeypatch):
    monkeypatch.setattr(scan, 'basepath',
                        lambda target, cutout_label=None: str(tmp_path / 'nope'))
    monkeypatch.setattr(scan, 'STAT_THREADS', 16)
    out = scan.cutout_summary('sgrb2', LABEL)
    assert (out['n_frames'], out['n_catalogs'], out['mtime'], out['exists']) == \
        (0, 0, None, False)
