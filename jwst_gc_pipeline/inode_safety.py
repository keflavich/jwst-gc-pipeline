"""Writers that never modify an inode somebody else may be linked to (#1399).

Release staging HARD-LINKS production files into the release tree: a released
``exposures/*_crf.fits`` shares its inode with the working
``<filter>/pipeline/*_crf.fits``.  A writer that modifies an EXISTING inode in
place therefore rewrites the released bytes along with the working copy; a
later re-reduction silently invalidated ~3680 of 4040 released v1.9 frames
(their checksums no longer matched).

Which writers do that:

* ``fits.open(path, mode='update')`` -- rewrites the same inode;
* ``shutil.copy`` / ``copyfile`` / ``copy2`` onto an EXISTING destination --
  opens the destination ``'wb'``, truncating the same inode.

Which do not: ``HDUList.writeto(overwrite=True)`` and ``DataModel.save`` unlink
first, so they already produce a new inode and leave every other link on the
old bytes.

This module gives the in-place writers the same property:

* :func:`unshare_inode` -- give ``path`` a private inode if (and only if) it is
  hard-linked elsewhere; the other links keep the old bytes.
* :func:`copy_to_new_inode` -- ``shutil.copy``/``copyfile`` whose destination is
  always a NEW inode.
* :func:`open_fits_update` -- ``fits.open(path, mode='update')`` after
  :func:`unshare_inode`.

The normal production case (``st_nlink == 1``) costs one ``stat``.  All three
resolve a symlink ``path`` first, so a symlink is kept and its TARGET gets the
new inode -- what writing through the link did before, minus the shared bytes.
Everything is built beside the destination and moved in with ``os.replace``, so
a concurrent reader sees the old file or the new one, never a partial one.
"""
import contextlib
import os
import shutil
import uuid

__all__ = ['unshare_inode', 'copy_to_new_inode', 'open_fits_update']


def _tmp_sibling(path, tag):
    """A temporary name in ``path``'s directory (same filesystem, so
    ``os.replace`` is a rename).  The uuid is for the same reason as in
    ``atomic_io``: two nodes can hold the same pid at once."""
    head, name = os.path.split(path)
    return os.path.join(head, f'.{name}.{tag}.{os.getpid()}{uuid.uuid4().hex[:8]}.tmp')


def _discard(path):
    """Remove a leftover temporary file; it not existing is the success case."""
    with contextlib.suppress(FileNotFoundError):
        os.unlink(path)


def unshare_inode(path):
    """Give ``path`` a private inode if it is hard-linked; return whether it did.

    Copies the file (``shutil.copy2``: bytes, mode and times) to a temporary
    sibling and ``os.replace``s it over ``path``.  ``path`` then has
    ``st_nlink == 1`` and every other link keeps the old inode and bytes, so an
    in-place edit of ``path`` afterwards cannot reach a released copy.  When
    ``st_nlink == 1`` (the normal production case) nothing is copied and the
    inode is unchanged.

    Raises ``FileNotFoundError`` if ``path`` does not exist, as the in-place
    writer it precedes would.
    """
    path = os.path.realpath(os.fspath(path))
    if os.stat(path).st_nlink <= 1:
        return False
    tmp = _tmp_sibling(path, 'unshare')
    try:
        shutil.copy2(path, tmp)
        os.replace(tmp, path)
    finally:
        _discard(tmp)
    return True


def copy_to_new_inode(src, dst, *, metadata=True):
    """Copy ``src`` to ``dst`` so that ``dst`` is always a NEW inode.

    Replaces ``shutil.copy`` (``metadata=True``: data + permission bits) and
    ``shutil.copyfile`` (``metadata=False``: data only -- no ``chmod``, so no
    ``EPERM`` against a foreign-owned source; the new file is ours either way).
    The copy is made beside ``dst`` and moved over it with ``os.replace``; an
    existing ``dst`` inode, and any hard link to it, keeps its old bytes.
    """
    target = os.path.realpath(os.fspath(dst))
    tmp = _tmp_sibling(target, 'copy')
    try:
        (shutil.copy if metadata else shutil.copyfile)(src, tmp)
        os.replace(tmp, target)
    finally:
        _discard(tmp)
    return dst


def open_fits_update(path, **kwargs):
    """``fits.open(path, mode='update', **kwargs)`` that cannot edit a shared inode.

    A drop-in for the ``with fits.open(path, mode='update') as hdul:`` pattern
    (the returned ``HDUList`` is the context manager).  :func:`unshare_inode`
    runs first, so edits land on a private inode when ``path`` is also a
    released hard link.
    """
    from astropy.io import fits
    unshare_inode(path)
    return fits.open(path, mode='update', **kwargs)
