"""#1399: in-place writers must not reach through a release hard link.

Release staging hard-links production files into the release tree, so a writer
that modifies an EXISTING inode (``fits.open(mode='update')``, ``shutil.copy*``
onto an existing name) rewrites the released bytes too.  These tests build the
situation directly -- a "production" file with a second hard link standing in
for the release -- and check that each helper in
``jwst_gc_pipeline.inode_safety`` leaves that second link alone.
"""
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from jwst_gc_pipeline.inode_safety import (
    copy_to_new_inode, open_fits_update, unshare_inode)

REPO_ROOT = Path(__file__).resolve().parents[2]


def _make_fits(path, value=1.0, **header):
    hdu = fits.PrimaryHDU(np.full((8, 8), value, dtype='f4'))
    for key, val in header.items():
        hdu.header[key] = val
    hdu.writeto(path)
    return path


def _linked_pair(tmp_path, **header):
    """A working FITS file and a 'release' hard link to it."""
    work = _make_fits(tmp_path / 'work_crf.fits', **header)
    release = tmp_path / 'release_crf.fits'
    os.link(work, release)
    assert os.stat(work).st_ino == os.stat(release).st_ino
    assert os.stat(work).st_nlink == 2
    return work, release


def test_open_fits_update_leaves_the_released_link_alone(tmp_path):
    work, release = _linked_pair(tmp_path, STAGE='old')
    old_ino = os.stat(release).st_ino
    old_bytes = release.read_bytes()

    with open_fits_update(work) as hdul:
        hdul[0].header['STAGE'] = 'new'

    # the release copy: same inode, same bytes, same header
    assert os.stat(release).st_ino == old_ino
    assert release.read_bytes() == old_bytes
    assert fits.getheader(release)['STAGE'] == 'old'
    # the working path: a private inode carrying the edit
    assert os.stat(work).st_ino != old_ino
    assert fits.getheader(work)['STAGE'] == 'new'
    assert os.stat(work).st_nlink == 1
    assert os.stat(release).st_nlink == 1


def test_plain_fits_update_does_reach_the_link(tmp_path):
    """The premise: without the helper the released bytes DO change."""
    work, release = _linked_pair(tmp_path, STAGE='old')
    with fits.open(work, mode='update') as hdul:
        hdul[0].header['STAGE'] = 'new'
    assert fits.getheader(release)['STAGE'] == 'new'


def test_open_fits_update_edits_data(tmp_path):
    work, release = _linked_pair(tmp_path, value=1.0)
    with open_fits_update(work) as hdul:
        hdul[0].data[:] = 5.0
    assert np.all(fits.getdata(work) == 5.0)
    assert np.all(fits.getdata(release) == 1.0)


def test_open_fits_update_on_unlinked_file_keeps_the_inode(tmp_path):
    work = _make_fits(tmp_path / 'solo.fits', STAGE='old')
    ino = os.stat(work).st_ino
    with open_fits_update(work) as hdul:
        hdul[0].header['STAGE'] = 'new'
    assert os.stat(work).st_ino == ino
    assert fits.getheader(work)['STAGE'] == 'new'


def test_open_fits_update_passes_kwargs_through(tmp_path):
    work = _make_fits(tmp_path / 'solo.fits')
    with open_fits_update(work, memmap=False) as hdul:
        assert hdul._file.mode == 'update'


def test_open_fits_update_missing_file_raises_like_fits_open(tmp_path):
    with pytest.raises(FileNotFoundError):
        open_fits_update(tmp_path / 'nope.fits')


def test_unshare_inode_breaks_only_the_working_path(tmp_path):
    work, release = _linked_pair(tmp_path)
    old_ino = os.stat(release).st_ino
    old_bytes = release.read_bytes()
    mtime = os.stat(release).st_mtime_ns

    assert unshare_inode(work) is True

    assert os.stat(work).st_ino != old_ino
    assert os.stat(release).st_ino == old_ino
    assert work.read_bytes() == old_bytes
    assert os.stat(work).st_nlink == 1 and os.stat(release).st_nlink == 1
    # an unshare changes no content, so the mtime stays put
    assert os.stat(work).st_mtime_ns == mtime
    # no temporary left behind
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        'release_crf.fits', 'work_crf.fits']


def test_unshare_inode_is_free_when_not_linked(tmp_path):
    work = _make_fits(tmp_path / 'solo.fits')
    ino = os.stat(work).st_ino
    assert unshare_inode(work) is False
    assert os.stat(work).st_ino == ino


def test_unshare_inode_through_a_symlink_unshares_the_target(tmp_path):
    work, release = _linked_pair(tmp_path)
    link = tmp_path / 'via_symlink.fits'
    link.symlink_to(work)
    old_ino = os.stat(release).st_ino

    assert unshare_inode(link) is True

    assert link.is_symlink()                     # the symlink is kept ...
    assert os.stat(link).st_ino != old_ino       # ... and points at a new inode
    assert os.stat(release).st_ino == old_ino


def test_unshare_inode_removes_its_temporary_on_failure(tmp_path, monkeypatch):
    work, release = _linked_pair(tmp_path)

    def boom(src, dst, **_kw):
        Path(dst).write_bytes(b'partial')
        raise OSError('disk full')

    monkeypatch.setattr('jwst_gc_pipeline.inode_safety.shutil.copy2', boom)
    with pytest.raises(OSError, match='disk full'):
        unshare_inode(work)
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        'release_crf.fits', 'work_crf.fits']
    assert os.stat(work).st_nlink == 2           # untouched


def test_copy_to_new_inode_leaves_a_linked_destination_alone(tmp_path):
    src = tmp_path / 'member.fits'
    src.write_bytes(b'new bytes')
    dst = tmp_path / 'crf.fits'
    dst.write_bytes(b'old bytes')
    release = tmp_path / 'release_crf.fits'
    os.link(dst, release)
    old_ino = os.stat(release).st_ino

    copy_to_new_inode(src, dst)

    assert release.read_bytes() == b'old bytes'
    assert os.stat(release).st_ino == old_ino
    assert dst.read_bytes() == b'new bytes'
    assert os.stat(dst).st_ino != old_ino
    assert os.stat(dst).st_ino != os.stat(src).st_ino
    assert os.stat(dst).st_nlink == 1 and os.stat(release).st_nlink == 1
    assert src.read_bytes() == b'new bytes'


def test_plain_shutil_copy_does_reach_the_link(tmp_path):
    """The premise: ``shutil.copy`` onto an existing name rewrites the inode."""
    import shutil
    src = tmp_path / 'member.fits'
    src.write_bytes(b'new bytes')
    dst = tmp_path / 'crf.fits'
    dst.write_bytes(b'old bytes')
    release = tmp_path / 'release_crf.fits'
    os.link(dst, release)
    shutil.copy(src, dst)
    assert release.read_bytes() == b'new bytes'


def test_copy_to_new_inode_creates_a_missing_destination(tmp_path):
    src = tmp_path / 'member.fits'
    src.write_bytes(b'bytes')
    dst = tmp_path / 'fresh.fits'
    assert copy_to_new_inode(src, dst) == dst
    assert dst.read_bytes() == b'bytes'
    assert [p.name for p in tmp_path.iterdir() if p.name.startswith('.')] == []


@pytest.mark.parametrize('metadata, copies_mode', [(True, True), (False, False)])
def test_copy_to_new_inode_metadata_matches_the_shutil_call_it_replaces(
        tmp_path, metadata, copies_mode):
    """``metadata=True`` is ``shutil.copy`` (mode bits); ``False`` is
    ``shutil.copyfile`` (data only, no chmod)."""
    src = tmp_path / 'member.fits'
    src.write_bytes(b'bytes')
    os.chmod(src, 0o640)
    dst = tmp_path / 'crf.fits'
    copy_to_new_inode(src, dst, metadata=metadata)
    mode = os.stat(dst).st_mode & 0o777
    if copies_mode:
        assert mode == 0o640
    else:
        umask = os.umask(0)
        os.umask(umask)
        assert mode == 0o666 & ~umask


def test_copy_to_new_inode_removes_its_temporary_on_failure(tmp_path):
    dst = tmp_path / 'crf.fits'
    dst.write_bytes(b'old bytes')
    with pytest.raises(FileNotFoundError):
        copy_to_new_inode(tmp_path / 'missing.fits', dst)
    assert [p.name for p in tmp_path.iterdir()] == ['crf.fits']
    assert dst.read_bytes() == b'old bytes'


def test_copy_to_new_inode_through_a_symlink_keeps_the_symlink(tmp_path):
    src = tmp_path / 'member.fits'
    src.write_bytes(b'new bytes')
    real = tmp_path / 'real.fits'
    real.write_bytes(b'old bytes')
    release = tmp_path / 'release.fits'
    os.link(real, release)
    link = tmp_path / 'link.fits'
    link.symlink_to(real)

    copy_to_new_inode(src, link)

    assert link.is_symlink()
    assert link.read_bytes() == b'new bytes'
    assert release.read_bytes() == b'old bytes'


# --- grep guard ------------------------------------------------------------

#: In-place writers that are forbidden in the pipeline's reduction and
#: versioning code: they rewrite an existing inode, which a release hard-links.
_IN_PLACE = (
    ("mode='update'", "fits.open(mode='update')"),
    ('mode="update"', "fits.open(mode='update')"),
    ('shutil.copy(', 'shutil.copy onto an existing name'),
    ('shutil.copyfile(', 'shutil.copyfile onto an existing name'),
    ('shutil.copy2(', 'shutil.copy2 onto an existing name'),
)

#: Reviewed exceptions: ``{repo-relative path: {pattern: reason}}``.  Add an
#: entry rather than special-casing a caller, and give the reason.
ALLOWLIST = {
    # (none today: every in-place writer in these trees goes through
    # jwst_gc_pipeline.inode_safety)
}

_GUARDED_DIRS = ('jwst_gc_pipeline/reduction/', 'jwst_gc_pipeline/versioning/')


def _tracked_python_files():
    out = subprocess.run(
        ['git', '-C', str(REPO_ROOT), 'ls-files', '--cached', '--others',
         '--exclude-standard', '--', *[d + '*.py' for d in _GUARDED_DIRS]],
        capture_output=True, text=True, check=True).stdout.split()
    return [f for f in out
            if '/tests/' not in f and not f.rsplit('/', 1)[-1].startswith('test_')]


def _code_lines(path):
    """``(lineno, line)`` of non-comment lines (a comment may name the writer)."""
    for n, line in enumerate((REPO_ROOT / path).read_text().splitlines(), 1):
        if not line.lstrip().startswith('#'):
            yield n, line


def test_no_in_place_writers_in_reduction_or_versioning():
    """#1399: use ``inode_safety.open_fits_update`` / ``copy_to_new_inode``."""
    files = _tracked_python_files()
    assert files, 'git ls-files found no reduction/versioning sources'
    found = []
    for path in files:
        allowed = ALLOWLIST.get(path, {})
        for n, line in _code_lines(path):
            for pattern, what in _IN_PLACE:
                if pattern in line and pattern not in allowed:
                    found.append(f'{path}:{n}: {what}')
    assert not found, (
        'in-place writers rewrite an inode that a release hard-links (#1399); '
        'use jwst_gc_pipeline.inode_safety.open_fits_update / copy_to_new_inode, '
        'or add a reasoned ALLOWLIST entry:\n  ' + '\n  '.join(found))
