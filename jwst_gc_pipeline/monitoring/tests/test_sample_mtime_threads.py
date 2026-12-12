"""``scan._sample_mtime`` gives the same answer serially and on a thread pool.

The threaded path exists only for speed on Lustre (cold ``stat`` 6-15 ms); it
must not change which mtime a bucket reports, how a vanished file is handled, or
the ``sampled`` flag.
"""
import os
import subprocess
import sys

import pytest

from jwst_gc_pipeline.monitoring import scan


def _make(tmp_path, n, newest_index):
    names = []
    for i in range(n):
        name = f'f{i:04d}_cal.fits'
        path = tmp_path / name
        path.write_bytes(b'')
        mtime = 1_000_000 + (10_000 if i == newest_index else i)
        os.utime(path, (mtime, mtime))
        names.append(name)
    return names


@pytest.mark.parametrize('threads', [1, 16])
def test_unsampled_bucket_reports_newest(tmp_path, monkeypatch, threads):
    monkeypatch.setattr(scan, 'STAT_THREADS', threads)
    names = _make(tmp_path, 10, newest_index=3)
    mtime, sampled = scan._sample_mtime(str(tmp_path), names)
    assert mtime == 1_010_000
    assert sampled is False


@pytest.mark.parametrize('threads', [1, 16])
def test_missing_files_are_skipped_not_fatal(tmp_path, monkeypatch, threads):
    monkeypatch.setattr(scan, 'STAT_THREADS', threads)
    names = _make(tmp_path, 5, newest_index=0)
    names = ['gone_before_stat.fits'] + names + ['also_gone.fits']
    mtime, sampled = scan._sample_mtime(str(tmp_path), names)
    assert mtime == 1_010_000
    assert sampled is False


@pytest.mark.parametrize('threads', [1, 16])
def test_all_missing_gives_none(tmp_path, monkeypatch, threads):
    monkeypatch.setattr(scan, 'STAT_THREADS', threads)
    mtime, sampled = scan._sample_mtime(str(tmp_path), ['a.fits', 'b.fits'])
    assert mtime is None
    assert sampled is False


def test_sampled_bucket_same_answer_both_paths(tmp_path, monkeypatch):
    # More names than the sample: the sample is deterministic, so the serial and
    # threaded paths must stat the same files and agree exactly.  The newest file
    # is the LAST name, which the sample always includes.
    n = 3 * scan.MTIME_SAMPLE + 7
    names = _make(tmp_path, n, newest_index=n - 1)
    out = {}
    for threads in (1, 16):
        monkeypatch.setattr(scan, 'STAT_THREADS', threads)
        out[threads] = scan._sample_mtime(str(tmp_path), names)
    assert out[1] == out[16]
    assert out[16] == (1_010_000, True)


def test_empty_bucket(monkeypatch):
    monkeypatch.setattr(scan, 'STAT_THREADS', 16)
    assert scan._sample_mtime('/nonexistent', []) == (None, False)


class _SpyPool:
    """Stands in for ThreadPoolExecutor and records that it was used."""
    created = []

    def __init__(self, max_workers):
        self.max_workers = max_workers
        _SpyPool.created.append(max_workers)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def map(self, fn, items):
        return map(fn, items)


@pytest.mark.parametrize('threads, expect_pool', [(16, [10]), (4, [4]), (1, [])])
def test_pool_used_only_when_threads_above_one(tmp_path, monkeypatch,
                                               threads, expect_pool):
    # Pins the speed-up itself: >1 thread must go through the pool (capped at the
    # number of files), and 1 must stay serial.
    _SpyPool.created = []
    monkeypatch.setattr(scan, 'ThreadPoolExecutor', _SpyPool)
    monkeypatch.setattr(scan, 'STAT_THREADS', threads)
    names = _make(tmp_path, 10, newest_index=2)
    assert scan._sample_mtime(str(tmp_path), names) == (1_010_000, False)
    assert _SpyPool.created == expect_pool


@pytest.mark.parametrize('value, expected', [
    (None, scan.DEFAULT_STAT_THREADS),
    ('', scan.DEFAULT_STAT_THREADS),
    ('  ', scan.DEFAULT_STAT_THREADS),
    ('8', 8),
    (' 32 ', 32),
    ('1', 1),
    ('0', 1),
    ('-3', 1),
    ('sixteen', scan.DEFAULT_STAT_THREADS),
    ('4.5', scan.DEFAULT_STAT_THREADS),
])
def test_stat_threads_env_parsing(value, expected):
    assert scan._stat_threads(value) == expected


def test_default_is_threaded():
    # The cron sets no MONITOR_STAT_THREADS; the default must use the pool.
    assert scan.DEFAULT_STAT_THREADS > 1


@pytest.mark.parametrize('env_value, expected', [
    (None, str(scan.DEFAULT_STAT_THREADS)),
    ('3', '3'),
    ('junk', str(scan.DEFAULT_STAT_THREADS)),
])
def test_module_reads_env_at_import(env_value, expected):
    # Pins the module-level ``STAT_THREADS = _stat_threads(os.environ[...])``
    # wiring (variable name included).  A fresh interpreter avoids reloading
    # ``scan`` under the rest of the suite.
    env = {k: v for k, v in os.environ.items() if k != 'MONITOR_STAT_THREADS'}
    if env_value is not None:
        env['MONITOR_STAT_THREADS'] = env_value
    repo_root = os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.dirname(os.path.abspath(__file__)))))
    env['PYTHONPATH'] = os.pathsep.join(
        p for p in (repo_root, env.get('PYTHONPATH')) if p)
    out = subprocess.run(
        [sys.executable, '-c',
         'from jwst_gc_pipeline.monitoring import scan; print(scan.STAT_THREADS)'],
        env=env, capture_output=True, text=True, timeout=300, check=True)
    assert out.stdout.strip().splitlines()[-1] == expected
