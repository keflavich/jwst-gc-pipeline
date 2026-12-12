"""``scan._sample_mtime`` gives the same answer serially and on a thread pool.

The threaded path exists only for speed on Lustre (cold ``stat`` 6-15 ms); it
must not change which mtime a bucket reports, how a vanished file is handled, or
the ``sampled`` flag.
"""
import os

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
