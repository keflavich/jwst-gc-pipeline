"""The per-exposure crf must be a COPY of its member frame, never a link.

On the ``skip_outlier_detection`` path (#161, the NIRCam default) each
per-exposure ``*_o<field>_crf.fits`` is written by copying the aligned member
frame -- 117 MB apiece, ~5.6 GB per module pass.  A hard link or a rename would
make that free, and the size is the obvious reason to reach for one.  It is not
safe, because the member frame is MUTATED after the crf exists, and the writers
that did it had three different inode semantics (until #1399 made every one of
them produce a new inode):

* ``shutil.copyfile(cal, align)`` -- the merged pass re-derives ``_align.fits``
  from ``_cal.fits`` for the same exposures the nrca/nrcb passes already wrote
  crf for.  ``copyfile`` opens the destination ``'wb'``, so it TRUNCATED the
  existing inode in place.  A hard-linked crf would silently become the
  unaligned ``_cal`` content -- the astrometry failure this repo keeps paying
  for, with no mtime change on the crf to show for it.
* ``fits.open(fn, mode='update')`` -- ``dva_correction.apply_dva_correction``,
  ``versioning.stamping._mirror_keys`` and the placement/filter corrections all
  edit the member's headers in place.  A hard-linked crf inherited every one of
  those edits.
* ``HDUList.writeto(fn, overwrite=True)`` / ``DataModel.save`` -- astropy
  unlinks first, so this one BREAKS the link instead of following it.

Between them the crf would sometimes track its member and sometimes fork from
it, decided by which writer happened to touch the file last.  Since #1399 the
first two go through ``jwst_gc_pipeline.inode_safety`` (``copy_to_new_inode``,
``open_fits_update``), so every writer forks: a link would now always freeze at
the old content.  That is still wrong -- the crf is a snapshot made at one
moment, and the release hard-links it -- so it stays a COPY, and the copy is
itself made with ``copy_to_new_inode`` so an existing crf that a release already
links to keeps its released bytes when the reduction is re-run.  A symlink is
worse still: it follows the path across a whole re-reduction.

``os.rename`` is not available either -- ``check_wcs(member['expname'])`` reads
the member a few lines below the crf block, and the merged pass writes to that
same path, so moving it away would delete a file both still expect.

The 4 s the copy costs (~11 GB of Lustre traffic per reduce at ~1.3 GB/s) buys
a crf that is a snapshot.  These tests read the source rather than driving
Image3, which needs CRDS, real exposures and ~30 min.  What is being guarded is
a CALL CHOICE at one site, and that is what source inspection can pin.
"""
import ast
import pathlib


SRC = (pathlib.Path(__file__).resolve().parents[1]
       / "PipelineRerunNIRCAM-LONG.py")

#: ``os.link`` and ``shutil.move`` are used legitimately elsewhere in this file
#: (the ``../*cal.fits`` staging link, the MAST download moves), so the guard is
#: scoped to the crf branch instead of grepping the whole module.
#:
#: Matched on the called NAME alone, so ``os.link``, ``from os import link`` and
#: ``Path(...).hardlink_to`` are all caught.  None of these names collides with
#: a string or path method the branch legitimately calls.
_ALIASING_NAMES = {
    "link": "a hard link",
    "hardlink_to": "a hard link",
    "symlink": "a symlink",
    "symlink_to": "a symlink",
    "rename": "a rename",
    "move": "a move",
}

#: ``replace`` needs its qualifier: the branch calls ``str.replace`` to build
#: the crf name, and only ``os.replace`` is a rename.
_ALIASING_QUALIFIED = {("os", "replace"): "a rename"}

#: The branch must copy, and since #1399 it must do so into a NEW inode.
_COPY_NAMES = {"copy", "copyfile", "copy2", "copy_to_new_inode"}

#: ``shutil`` copies that write into an EXISTING destination inode.  Onto an
#: already-released crf they would rewrite the released bytes.
_IN_PLACE_COPIES = {"copy", "copyfile", "copy2"}


def _skip_outlier_crf_branch():
    """The ``elif skip_outlier_detection:`` arm that writes crf from members."""
    tree = ast.parse(SRC.read_text())
    for node in ast.walk(tree):
        if not isinstance(node, ast.If):
            continue
        names = {n.id for n in ast.walk(node.test) if isinstance(n, ast.Name)}
        if "_prod_crf" not in names:
            continue
        cur = node
        while cur.orelse and len(cur.orelse) == 1 and isinstance(cur.orelse[0], ast.If):
            cur = cur.orelse[0]
            if (isinstance(cur.test, ast.Name)
                    and cur.test.id == "skip_outlier_detection"):
                return cur
    raise AssertionError(
        "could not find the `elif skip_outlier_detection:` crf branch")


def _calls(node):
    """``{(qualifier_or_None, name)}`` for every call under ``node``.

    ``shutil.copy(...)`` -> ``("shutil", "copy")``; a bare ``link(...)`` from
    ``from os import link`` -> ``(None, "link")``; ``Path(x).hardlink_to(...)``
    -> ``(None, "hardlink_to")``.
    """
    found = set()
    for sub in ast.walk(node):
        if not isinstance(sub, ast.Call):
            continue
        fn = sub.func
        if isinstance(fn, ast.Attribute):
            qual = fn.value.id if isinstance(fn.value, ast.Name) else None
            found.add((qual, fn.attr))
        elif isinstance(fn, ast.Name):
            found.add((None, fn.id))
    return found


def _spell(mod, name):
    return f"{mod}.{name}" if mod else name


def test_the_crf_branch_copies():
    """A copy is what makes the crf a snapshot of the member at write time."""
    calls = _calls(_skip_outlier_crf_branch())
    assert {name for _mod, name in calls} & _COPY_NAMES, (
        "the skip_outlier_detection crf branch no longer copies the member "
        "frame; the per-exposure crf must be an independent snapshot")


def test_the_crf_branch_does_not_alias_the_member_frame():
    """No link/rename: the member is mutated after the crf is written.

    Before #1399 the merged pass truncated ``_align.fits`` in place via
    ``shutil.copyfile`` and ``fix_alignment`` edited headers via
    ``mode='update'``; either reached through a hard link into an
    already-written crf.  Both now fork the member to a new inode, which would
    leave a linked crf frozen at the old content -- still not a snapshot taken
    on purpose.
    """
    aliased = {}
    for mod, name in _calls(_skip_outlier_crf_branch()):
        if name in _ALIASING_NAMES:
            aliased[_spell(mod, name)] = _ALIASING_NAMES[name]
        elif (mod, name) in _ALIASING_QUALIFIED:
            aliased[_spell(mod, name)] = _ALIASING_QUALIFIED[(mod, name)]
    assert not aliased, (
        f"the skip_outlier_detection crf branch uses "
        f"{sorted(set(aliased.values()))} ({sorted(aliased)}). The member frame "
        f"is written again after the crf exists (a new inode since #1399), so "
        f"an aliased crf would freeze at whichever generation it was linked "
        f"to, with no mtime of its own to show it.")


def test_the_crf_branch_copies_into_a_new_inode():
    """#1399: a raw ``shutil.copy*`` onto an existing crf rewrites its inode.

    The crf of a released exposure is hard-linked into the release tree; a
    re-reduction that copies the member onto the same crf name with
    ``shutil.copy`` truncates that inode and changes the released bytes.
    ``copy_to_new_inode`` builds the copy beside the crf and renames it in.
    """
    names = _calls(_skip_outlier_crf_branch())
    raw = sorted(_spell(mod, name) for mod, name in names
                 if name in _IN_PLACE_COPIES)
    assert not raw, (
        f"the skip_outlier_detection crf branch calls {raw}, which write "
        f"into an existing destination inode; use "
        f"jwst_gc_pipeline.inode_safety.copy_to_new_inode (#1399)")
    assert (None, "copy_to_new_inode") in names, (
        "the crf branch no longer copies via copy_to_new_inode")


def test_the_copy_leaves_the_old_crf_and_is_not_the_member_inode(tmp_path):
    """The behaviour the call choice buys, driven through the same helper.

    A crf that already exists and is hard-linked elsewhere (a release) keeps
    its bytes; the new crf is a snapshot of the member with its own inode, and
    a later write to the member does not reach it.
    """
    import os
    from jwst_gc_pipeline.inode_safety import copy_to_new_inode

    member = tmp_path / "jw_cal_align.fits"
    crf = tmp_path / "jw_cal_o001_crf.fits"
    released = tmp_path / "released_crf.fits"
    member.write_bytes(b"member-v2")
    crf.write_bytes(b"crf-v1")
    os.link(crf, released)

    copy_to_new_inode(member, crf)

    assert released.read_bytes() == b"crf-v1"
    assert crf.read_bytes() == b"member-v2"
    assert os.stat(crf).st_ino != os.stat(member).st_ino
    assert os.stat(crf).st_nlink == 1

    # the member is rewritten in place afterwards: the snapshot must not move
    with open(member, "wb") as fh:
        fh.write(b"member-v3")
    assert crf.read_bytes() == b"member-v2"


def test_the_reason_is_recorded_at_the_call_site():
    """Whoever tries to save the 4 s next needs the reason in front of them."""
    src = SRC.read_text()
    i = src.index("wrote {_n_crf} per-exposure crf as ")
    context = src[max(0, i - 3000):i]
    assert "NOT a hard link" in context, (
        "the crf copy lost the note explaining why it cannot be a link")
    assert "copyfile" in context and "mode='update'" in context, (
        "the note no longer names the two in-place writers that make an "
        "aliased crf unsafe")
    assert "inode_safety" in context and "NEW inode" in context, (
        "the note no longer says that those writers now produce a new inode "
        "(#1399), which is why a link would fork rather than track")
