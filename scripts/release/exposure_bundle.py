"""The detector-frame exposures a released mosaic was actually drizzled from.

A release ships mosaics, which are resampled onto a rectified sky grid.  Anyone
who wants to re-drizzle, re-fit, or check a per-exposure systematic needs the
frames in the ORIGINAL DETECTOR FRAME instead -- the last product before
``resample``, carrying the full GWCS distortion chain and this pipeline's
astrometric solution baked in.

WHICH FILE THAT IS, THE MOSAIC ALREADY RECORDED
===============================================

The reduction writes several detector-frame products per exposure -- ``_cal``,
``_destreak``/``_align``, ``_<obs>_crf``, and on some fields ``_<n>_skymatch`` --
and which one a given mosaic was built from is field-, filter- and run-dependent.
It is not reconstructible from policy, and the attempt is what makes a release
offer frames that are not the ones behind its own mosaic.

``resample`` writes one ``HDRTAB`` row per input, carrying its ``FILENAME``. That
is the drizzle's own record of what it consumed, it is present in 170 of 170 live
staged science mosaics, and it is what this module reads. Nothing is derived from
a suffix rule.

An earlier version of this module DID derive it: read the association, then
prefer a ``<stem>_<asn_id>_crf.fits`` twin if one existed on disk. That named the
wrong file for 25 of the 170, in three distinct ways --

* the pipeline REPLACES the ``_cal`` suffix when it writes the Stage-3 frame
  (``..._nrca1_o001_crf.fits``); the twin construction APPENDED to it
  (``..._nrca1_cal_o001_crf.fits``), a name that has never existed. wd1 F150W
  therefore fell back to ``_cal`` and would have shipped 96 Stage-2 frames with
  no outlier/CR flags -- under a documented claim that no ``_crf`` was ever
  written for that band, while 96 of them sat in the directory.
* where ``S_OUTLIR`` is ``SKIPPED`` no ``_crf`` belongs to the mosaic at all, and
  the twin that does exist belongs to a DIFFERENT association -- the merged
  product, not the per-module one being shipped. arches F323N, quintuplet
  F212N/F323N and four sickle bands were each offered another association's
  frames.
* a MIRI mosaic pooling two observations (``o002-998``) drew frames from one.

The lesson is narrower than "read the header": the twin rule was checked against
one field, generalised, and then written into the docstring, the README, the page
copy and a test, none of which made it true. ``HDRTAB`` needed no generalising.

The names are not always what they look like. sickle's are 96 distinct
``*_<n>_skymatch.fits``, one per exposure, which IS that field's last
detector-frame product. Whatever ``resample`` was handed is what the mosaic came
from, so that is what gets offered. The association is still read, but only for a
mosaic carrying no ``HDRTAB`` at all.

FROZEN COPIES OR LINKS
======================

``releases/<version>/`` is a frozen tree of COPIES (see its
``DO_NOT_DELETE.README``): a published mosaic must stay byte-identical even
after the pipeline regenerates its source.  Exposures are placed one of two
ways, recorded per frame as ``link_mode``:

* ``"copy"`` (``stage_release.py --copy-exposures``, implied by ``--copy``):
  a FROZEN COPY, made by :func:`copy_frame` and checksummed against its source
  as it is copied.  These carry a ``sha256`` and are listed in
  ``CHECKSUMS.sha256`` like every other frozen deliverable.  This is what a
  release must use (issue #1399).
* ``"hardlink"`` (``"symlink"`` across filesystems): the older default, kept
  for preview staging.  A link costs no space, but it is NOT frozen: the
  pipeline rewrites some of these frames IN PLACE -- ``shutil.copy`` onto an
  existing name (``write_perexposure_crf``) and ``fits.open(mode='update')``
  both write into the existing inode, which a hardlink shares.  gc-treasury
  v1.9 had 3680 of its 4040 hardlinked frames rewritten after staging, and v1.8
  1872 of 2178 (issue #1399).  A linked frame therefore carries no ``sha256``:
  a hash of bytes the pipeline may rewrite is not the frozen-copy claim
  ``CHECKSUMS.sha256`` makes.

Copies cost space: ~470 GB for gc-treasury's v1.9 frame set.  The stager
checks free space (:func:`check_copy_space`) before it copies anything.

WITHHOLDING TRACKS THE MOSAIC
=============================

Each exposure item records ``parent_dest`` -- the staged mosaic it was drizzled
into.  The pipeline's astrometric correction is baked into these frames' WCS, so
when a mosaic is withheld because its source was superseded, the frames behind it
carry the same superseded solution and are withheld with it.  ``parent_dest`` is
what couples the two; without it the page would pull a mosaic down for bad
astrometry while still offering the frames that produced it.
"""
import hashlib
import json
import re
import os
import shutil
from pathlib import Path

#: Header keyword every drizzled JWST product carries, naming its association.
ASN_KEYWORD = "ASNTABLE"

def link_frame(src, dest):
    """Place one frame in the release tree.  Returns ``"hardlink"``/``"symlink"``.

    HARDLINK, not symlink.  Both cost zero bytes on the same filesystem, but the
    Globus HTTPS data plane will not serve a symlink whose target lies outside
    the release tree -- every per-file exposure URL returned 404, with or
    without an anonymous grant on either end.  Measured against the collection:

        real file inside a granted path        200
        symlink inside a granted path          200
        symlink out to <field>/<FILT>/pipeline 404   <- every exposure
        hardlink to that same pipeline file    206

    The transfer API follows those symlinks (``globus ls`` lists them), which is
    what hid this: the bulk-download button worked while every per-frame link
    did not.

    Falls back to a symlink across filesystems, where a hardlink is impossible;
    such a frame is unservable over HTTPS and the caller reports it.
    """
    src, dest = Path(src), Path(dest)
    if dest.exists() or dest.is_symlink():
        dest.unlink()
    try:
        os.link(src, dest)
        return "hardlink"
    except OSError:
        dest.symlink_to(src)
        return "symlink"


def source_identity(path):
    """``(inode, mtime, size)`` of a frame's SOURCE, or ``None``.

    Recorded at staging and compared later by :func:`diverged_frames`.  For a
    LINKED frame the two ways a re-reduction can change the source behave
    differently: ``astropy.writeto(overwrite=True)`` and ``datamodel.save()``
    allocate a new inode, so the release keeps the old bytes; ``shutil.copy``
    onto the existing name and ``fits.open(mode='update')`` write into the
    existing inode, so a hardlinked release frame changes with it (issue
    #1399).  Either shows up here as a changed mtime (and inode, for the
    first).  For a COPIED frame it records which source state was copied.
    """
    try:
        stat = Path(path).stat()
    except OSError:
        return None
    return {"inode": stat.st_ino, "mtime": round(stat.st_mtime, 3),
            "size": stat.st_size}


class ExposureCopyError(RuntimeError):
    """A frozen copy of a detector frame could not be made, or verified, or
    would not fit on the release filesystem."""


#: Fraction of the release filesystem that must still be free AFTER the copy.
#: /orange is shared and ran at 93% used (60 TB free of 828 TB) when this was
#: written; 2% (~17 TB there) keeps a release copy from being what fills it.
COPY_RESERVE_FRACTION = 0.02


def _existing_ancestor(path):
    path = Path(path).resolve()
    while not path.exists() and path != path.parent:
        path = path.parent
    return path


def check_copy_space(dest_dir, needed_bytes,
                     reserve_fraction=COPY_RESERVE_FRACTION):
    """Refuse (``ExposureCopyError``) unless ``needed_bytes`` fits on the
    filesystem holding ``dest_dir`` with ``reserve_fraction`` of it left free.

    Run BEFORE anything is copied: running out part-way leaves a release
    holding some frozen frames and some missing ones.  Reads the filesystem's
    free space (``shutil.disk_usage``); a per-group quota below that is not
    seen.  Returns ``{"needed", "free", "reserve"}`` in bytes.
    """
    usage = shutil.disk_usage(_existing_ancestor(dest_dir))
    reserve = int(usage.total * reserve_fraction)
    report = {"needed": int(needed_bytes), "free": int(usage.free),
              "reserve": reserve}
    if needed_bytes > usage.free - reserve:
        gib = 1024 ** 3
        raise ExposureCopyError(
            f"not enough space to copy {needed_bytes / gib:.1f} GiB into "
            f"{dest_dir}: {usage.free / gib:.1f} GiB free, and "
            f"{reserve / gib:.1f} GiB ({reserve_fraction:.0%} of the "
            f"filesystem) must stay free.  Nothing was copied.")
    return report


def sha256_file(path, chunk=1 << 22):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def copy_frame(src, dest, chunk=1 << 22):
    """Place one frame in the release as a FROZEN COPY.  Returns its sha256.

    Hashes the source while copying it, then re-reads the copy and refuses
    (``ExposureCopyError``) if the two digests differ, or if the source's
    inode, size or mtime changed during the copy -- a frame being rewritten by
    a running reduction is not a state to freeze.  Writes to a temporary name
    beside ``dest`` and renames it into place, so ``dest`` is either the old
    entry or the complete verified copy; replacing an existing HARDLINK this
    way leaves the source's bytes untouched.
    """
    src, dest = Path(src), Path(dest)
    tmp = dest.with_name(f".{dest.name}.partial-{os.getpid()}")
    before = src.stat()
    digest = hashlib.sha256()
    try:
        with open(src, "rb") as fin, open(tmp, "wb") as fout:
            for block in iter(lambda: fin.read(chunk), b""):
                digest.update(block)
                fout.write(block)
        shutil.copystat(src, tmp)
        after = src.stat()
        if (before.st_ino, before.st_size, before.st_mtime_ns) != \
                (after.st_ino, after.st_size, after.st_mtime_ns):
            raise ExposureCopyError(f"{src} changed while it was being copied")
        copied = sha256_file(tmp, chunk)
        if copied != digest.hexdigest():
            raise ExposureCopyError(
                f"copy of {src} does not verify: source {digest.hexdigest()}, "
                f"copy {copied}")
        os.replace(tmp, dest)
    except (OSError, ExposureCopyError):
        if tmp.exists():
            tmp.unlink()
        raise
    return digest.hexdigest()


def link_mode_summary(exposures):
    """``"copy"``/``"hardlink"``/``"symlink"``/``"mixed"``, DERIVED from the
    entries.

    The manifest's ``exposure_mode`` used to be the literal string
    ``"hardlink"`` at both staging call sites, which made it a statement of
    intent rather than of fact: brick staged 1200 entries each correctly
    recording ``link_mode: "symlink"`` (its data live on a different filesystem
    from the release root, so ``os.link`` cannot work) underneath an
    ``exposure_mode`` that read ``"hardlink"``.  The one key a consumer reads to
    know how the frames were placed was the one key that could not disagree with
    reality.  Derive it, so it cannot.

    ``None`` when there are no exposures -- distinct from a mode.
    """
    modes = {it.get("link_mode") for it in exposures
             if it.get("category", EXPOSURE_CATEGORY) == EXPOSURE_CATEGORY}
    modes.discard(None)
    if not modes:
        return None
    if len(modes) == 1:
        return modes.pop()
    return "mixed"


def symlink_fallbacks(exposures):
    """Staged exposures that fell back to a symlink, hence are not HTTPS-servable."""
    return [it["dest"] for it in exposures if it.get("link_mode") == "symlink"]


def report_symlink_fallbacks(exposures, out=print):
    """Warn about the symlink fallbacks.  Returns the list it warned about.

    Shared by both staging paths: the warning existed only on the
    ``--exposures-only`` path, so a full ``stage()`` of a cross-filesystem field
    placed 1200 unservable links and said nothing.
    """
    fallbacks = symlink_fallbacks(exposures)
    if fallbacks:
        out(f"  WARNING: {len(fallbacks)} frame(s) fell back to a symlink "
            f"(different filesystem than the release root); those are NOT "
            f"servable over HTTPS -- they can only be taken by Globus transfer")
    return fallbacks


def same_filesystem(a, b):
    """Whether a hardlink from `a` to `b` is possible at all (same ``st_dev``).

    Checked against the nearest existing ancestor, so it answers before the
    release directory is created.
    """
    def dev(path):
        path = Path(path).resolve()
        while not path.exists() and path != path.parent:
            path = path.parent
        return path.stat().st_dev if path.exists() else None
    da, db = dev(a), dev(b)
    return da is not None and da == db


def diverged_frames(manifest):
    """LINKED exposures whose source is no longer the file they were linked to.

    ``[(dest, why)]``.  What the release now serves depends on how the source
    changed (see :func:`source_identity`): after a new-inode write the release
    keeps the older generation; after an in-place write a hardlinked frame
    serves the NEW bytes under the old manifest entry (issue #1399).  Either
    way the frame no longer matches what was staged.

    Frozen copies (``link_mode == "copy"``) are skipped: their bytes are the
    release's own and are checked against ``CHECKSUMS.sha256``, so a later
    change to the pipeline's source is not a change to the release.
    """
    out = []
    for entry in manifest.get("files", []):
        if entry.get("category") != EXPOSURE_CATEGORY:
            continue
        if entry.get("link_mode") == "copy":
            continue
        staged = entry.get("source_identity")
        if not staged:
            continue
        now = source_identity(entry.get("src"))
        if now is None:
            out.append((entry.get("dest"), "source is gone"))
            continue
        # inode, mtime AND size, because the inode alone is not enough: the
        # filesystem reuses a number as soon as the old one is released, so a
        # delete-and-rewrite -- which is exactly the pipeline's write pattern --
        # can land on the same inode and read as unchanged. Any of the three
        # differing means the release's bytes are no longer the source's.
        changed = [k for k in ("inode", "mtime", "size")
                   if staged.get(k) is not None and now[k] != staged[k]]
        if changed:
            out.append((entry.get("dest"),
                        "source was rewritten (" + ", ".join(
                            f"{k} {staged.get(k)} -> {now[k]}" for k in changed)
                        + ")"))
    return out


#: Manifest category for a detector-frame exposure.  Distinct from ``image`` so
#: that every existing gate, freshness audit and page table -- all of which
#: select on ``category == "image"`` -- keeps seeing mosaics only.
EXPOSURE_CATEGORY = "exposure"
EXPOSURE_KIND = "detector_frame"


def _asn_name(mosaic):
    """``ASNTABLE`` from a mosaic's primary header, or ``None``."""
    from astropy.io import fits
    try:
        return fits.getheader(str(mosaic), 0).get(ASN_KEYWORD)
    except (OSError, ValueError):
        return None


def asn_for_mosaic(mosaic, search_root=None):
    """Path to the association a mosaic was drizzled from, or ``None``.

    Looked for beside the mosaic first, which is where all 77 live v1.1/v1.2
    science mosaics keep it.  ``search_root`` (a field's ``data_dir``) adds a
    bounded fallback for the one shipped layout where the mosaic was moved away
    from its pipeline directory afterwards -- brick's MIRI F2550W sits in
    ``brick/images/`` while its association stayed in a ``*/pipeline/`` dir.
    The fallback is two fixed globs, not a walk of a multi-TB tree.
    """
    mosaic = Path(mosaic)
    name = _asn_name(mosaic)
    if not name:
        return None
    beside = mosaic.parent / str(name)
    if beside.is_file():
        return beside
    if search_root is not None:
        # The mosaic's OWN filter directory first. Association filenames collide
        # across filter directories -- the same `..._image3_00001_merged_asn.json`
        # exists under several -- so an unconstrained glob returns whichever
        # sorts first and can hand a LW mosaic the SW filter's association:
        # gc2211 F277W o023 resolved to F200W's, offering 32 SW frames for 8 LW.
        # When the mosaic sits under a filter directory, that directory is the
        # ONLY place its association may come from. Falling through to a broad
        # glob when the local one is absent is what produced the cross-filter
        # mix-up: a name that collides 743 times across five fields resolves to
        # whichever directory sorts first. No association is better than another
        # filter's, and with HDRTAB now the primary path this branch is reached
        # only by a mosaic carrying no HDRTAB at all (0 of 170 live).
        filt = _filter_dir_of(mosaic)
        patterns = ([f"{filt}/pipeline/{name}"] if filt else
                    [f"*/pipeline/{name}", f"pipeline/{name}",
                     f"*/*/pipeline/{name}"])
        for pattern in patterns:
            for hit in sorted(Path(search_root).glob(pattern)):
                if _is_quarantined_path(hit, search_root):
                    continue
                if hit.is_file():
                    return hit
    return None


def _filter_dir_of(mosaic):
    """The ``F###[WMN]`` directory a mosaic sits under, or ``None``."""
    for part in Path(mosaic).parts:
        if re.fullmatch(r"F\d{3,4}[WMN]2?", part):
            return part
    return None


#: Directory-name markers for a superseded/quarantined copy of a product.
QUARANTINE_DIR_MARKERS = ("stale", "badastrom", "old", "backup", "quarantine")


def _is_quarantined_path(path, root=None):
    """Is any directory component BELOW ``root`` a quarantine/backup directory?

    Relative to ``root``, never over the absolute path: the components above a
    search root belong to whoever mounted the tree and say nothing about the
    product. Scanning them matched a pytest temp directory named after the test
    that was checking for quarantine dirs, and rejected the live file.
    """
    parts = Path(path).parts[:-1]
    if root is not None:
        try:
            parts = Path(path).relative_to(root).parts[:-1]
        except ValueError:
            pass
    return any(any(marker in part.lower() for marker in QUARANTINE_DIR_MARKERS)
               for part in parts)


def _locate_frame(name, beside, search_root=None):
    """Find one HDRTAB-named frame, or ``None``.

    Beside the mosaic first.  ``search_root`` adds the same bounded fallback the
    association lookup uses, and it is needed for the same reason: a mosaic that
    was moved out of the directory it was drizzled in leaves its inputs behind.
    brick's MIRI F2550W sits in ``brick/images/`` with all 48 of its frames in a
    ``*/pipeline/`` dir, and sgrb2's ``o002-998`` mosaic pools two observations
    whose frames live under different filter directories -- both read as "none
    of them on disk" without this.
    """
    direct = Path(beside) / name
    if direct.is_file():
        return direct
    if search_root is not None:
        for pattern in (f"*/pipeline/{name}", f"pipeline/{name}",
                        f"*/*/pipeline/{name}"):
            for hit in sorted(Path(search_root).glob(pattern)):
                # A quarantine/backup directory holds a file of the RIGHT name
                # and the WRONG generation -- sgrb2 keeps one under
                # `stale_oldcrf_2026-07-11/` beside the live tree, and `sorted`
                # would reach it first. Offering it is the same defect as the
                # `_crf` twin guess: a plausible name that is not this mosaic's
                # input.
                if _is_quarantined_path(hit, search_root):
                    continue
                if hit.is_file():
                    return hit
    return None


def hdrtab_inputs(mosaic):
    """The frames ``resample`` actually consumed, from the mosaic's ``HDRTAB``.

    ``resample`` writes one ``HDRTAB`` row per input with its ``FILENAME``, so
    this is the drizzle's own record of its inputs rather than a reconstruction
    of them.  Present in 170 of 170 live staged science mosaics.

    This REPLACED an earlier rule that read the association and then preferred a
    ``<stem>_<asn_id>_crf.fits`` twin if one happened to exist on disk.  That
    rule named the wrong file for 25 of those 170:

    * the pipeline REPLACES the ``_cal`` suffix when it writes the Stage-3
      frame (``..._nrca1_o001_crf.fits``), while the twin construction APPENDED
      to it (``..._nrca1_cal_o001_crf.fits``) -- a name that has never existed.
      So wd1 F150W fell back to ``_cal`` and would have shipped 96 Stage-2
      frames with no outlier/CR flags, under a claim that no ``_crf`` was ever
      written for that band.  96 of them sit in that directory.
    * where ``S_OUTLIR`` is ``SKIPPED`` no ``_crf`` belongs to the mosaic at
      all, and the twin that exists belongs to a DIFFERENT association -- the
      merged one, not the per-module product being shipped.  arches F323N,
      quintuplet F212N/F323N and four sickle bands were each offered another
      association's frames.
    * a multi-observation MIRI mosaic (``o002-998``) drew frames from one
      observation when its inputs span two.

    Names are resolved in the mosaic's own directory.  They are not always the
    per-exposure reduction products they look like: sickle's are 96 distinct
    ``*_<n>_skymatch.fits``, one per exposure, which IS that field's last
    detector-frame product.  Whatever resample was handed is what the mosaic
    came from, so it is what gets offered.
    """
    from astropy.io import fits
    try:
        with fits.open(str(mosaic)) as hdul:
            if "HDRTAB" not in hdul:
                return None
            table = hdul["HDRTAB"].data
            if table is None or "FILENAME" not in table.names:
                return None
            return sorted({str(name) for name in table["FILENAME"] if str(name)})
    except (OSError, ValueError, KeyError):
        return None


def final_detector_frame(expname, asn_dir, asn_id):
    """The last detector-frame product for one association member.

    ``expname`` is taken verbatim from the association (absolute for MIRI,
    relative to the association's own directory for NIRCam).  Returns an
    existing ``Path``, or ``None`` when neither the member nor its ``_crf`` twin
    is on disk.
    """
    member = Path(expname)
    if not member.is_absolute():
        member = Path(asn_dir) / member.name
    # MIRI's Stage-3 association already lists `_crf` frames: there is no twin
    # to look for and `<stem>_<asn_id>_crf.fits` would be a name that never
    # existed.
    if member.name.endswith("_crf.fits"):
        return member if member.is_file() else None
    if asn_id:
        twin = member.with_name(f"{member.name[:-len('.fits')]}_{asn_id}_crf.fits")
        if twin.is_file():
            return twin
    # No `_crf` was written for this band (wd1 F150W drizzles `_cal` directly),
    # so the association member IS the final detector-frame product.
    return member if member.is_file() else None


def exposures_for_mosaic(mosaic, search_root=None):
    """``(frames, problem)`` for one science mosaic.

    ``frames`` is the sorted list of existing detector-frame products behind it;
    ``problem`` is a one-line description when the input list is incomplete or
    could not be established.

    ``HDRTAB`` first -- resample's own record of what it consumed (see
    ``hdrtab_inputs``) -- and the association only when a mosaic carries no
    ``HDRTAB``.  Neither is guessed around: globbing the pipeline directory for
    plausible-looking frames would offer another observation's exposures for a
    multi-pointing field, since they share the directory.
    """
    mosaic = Path(mosaic)
    names = hdrtab_inputs(mosaic)
    if names:
        frames, absent = [], []
        for name in names:
            path = _locate_frame(Path(name).name, mosaic.parent, search_root)
            (frames if path is not None else absent).append(
                path if path is not None else mosaic.parent / Path(name).name)
        if frames:
            problem = None
            if absent:
                # A shipped mosaic some of whose inputs have been removed since
                # it was drizzled is a fact about the release, not a detail to
                # swallow: what is offered is a PARTIAL input list.
                problem = (f"{mosaic.name}: PARTIAL -- {len(frames)} of "
                           f"{len(names)} input frame(s) on disk, "
                           f"{len(absent)} missing (e.g. {absent[0].name})")
            return sorted(frames), problem
        return [], (f"{mosaic.name}: HDRTAB lists {len(names)} input(s), none of "
                    f"them on disk (e.g. {Path(names[0]).name})")

    asn_path = asn_for_mosaic(mosaic, search_root=search_root)
    if asn_path is None:
        # Three distinguishable states, and saying the wrong one sends someone
        # looking in the wrong place: a mosaic that is not there at all (a
        # dangling staged symlink reads exactly like this), one that opens but
        # names no association, and one that names an association that is gone.
        if not mosaic.is_file():
            return [], f"{mosaic.name}: mosaic not readable at {mosaic}"
        name = _asn_name(mosaic)
        detail = (f"no HDRTAB, and ASNTABLE={name!r} not found on disk" if name
                  else "no HDRTAB and no ASNTABLE header")
        return [], f"{mosaic.name}: {detail}"
    try:
        asn = json.loads(asn_path.read_text())
        products = asn["products"]
        asn_id = asn.get("asn_id")
    except (OSError, ValueError, KeyError, TypeError) as err:
        return [], f"{mosaic.name}: unreadable association {asn_path.name} ({err})"

    frames, absent = {}, 0
    for product in products:
        for member in product.get("members", []):
            expname = member.get("expname")
            if not expname or member.get("exptype", "science") != "science":
                continue
            frame = final_detector_frame(expname, asn_path.parent, asn_id)
            if frame is None:
                absent += 1
                continue
            frames[frame.name] = frame
    if not frames:
        return [], (f"{mosaic.name}: association {asn_path.name} lists "
                    f"{absent} member(s), none of them on disk")
    problem = None
    if absent:
        problem = (f"{mosaic.name}: PARTIAL -- {len(frames)} of "
                   f"{absent + len(frames)} association member(s) on disk")
    return [frames[k] for k in sorted(frames)], problem


def discover_exposures(science_items, search_root=None, problems=None):
    """Exposure manifest items for every staged science mosaic.

    ``science_items`` are the already-discovered ``category == "image"`` /
    ``kind == "science"`` deliverables; each exposure inherits its mosaic's
    filter, observation and instrument, and records the mosaic in
    ``parent_src``.  Descriptions of mosaics whose input list could not be
    established are appended to ``problems`` when a list is passed.

    A frame shared by two shipped mosaics is emitted ONCE, against the first
    mosaic in order.  Fields whose modules are drizzled separately (arches,
    quintuplet) list disjoint members per module, so this is a guard rather
    than a routine case -- but emitting a duplicate would put two rows and two
    identical destinations in the manifest for one file.
    """
    items, claimed = [], set()
    for mosaic_item in science_items:
        # ``asn_source`` lets a caller read the association out of a DIFFERENT
        # copy of the same mosaic -- ``add_to_release`` uses the frozen copy in
        # the release tree, which is present and byte-exact even when the
        # original pipeline product has since been quarantined or re-drizzled.
        # ``parent_src`` stays the manifest's ``src`` either way, because that is
        # what the freshness audit and the page key on.
        frames, problem = exposures_for_mosaic(
            mosaic_item.get("asn_source") or mosaic_item["src"],
            search_root=search_root)
        if problem and problems is not None:
            problems.append(problem)
        for frame in frames:
            key = str(frame)
            if key in claimed:
                continue
            claimed.add(key)
            items.append({
                "category": EXPOSURE_CATEGORY,
                "kind": EXPOSURE_KIND,
                "filter": mosaic_item.get("filter"),
                "iteration": None,
                "observation": mosaic_item.get("observation"),
                "instrument": mosaic_item.get("instrument"),
                "src": key,
                # provenance both ways: which mosaic these frames made, and
                # therefore which mosaic's withholding they follow.
                "parent_src": mosaic_item["src"],
            })
    return items


def link_parents(items):
    """Fill each exposure's ``parent_dest`` from its parent mosaic's ``dest``.

    Called after ``dest`` is assigned to every item, because that is the key the
    page withholds on.  An exposure whose parent is not in ``items`` keeps
    ``parent_dest`` unset and is therefore never withheld by association -- a
    state the caller should not be able to reach, since exposures are only
    discovered from mosaics that are being staged.
    """
    dest_by_src = {it["src"]: it.get("dest") for it in items
                   if it.get("category") == "image"}
    for it in items:
        if it.get("category") == EXPOSURE_CATEGORY and it.get("parent_src"):
            parent = dest_by_src.get(it["parent_src"])
            if parent:
                it["parent_dest"] = parent
    return items


#: ``jw<proposal:5><observation:3><visit:3>_<exposure>_<n>_<detector>_...``
EXPOSURE_NAME_RE = re.compile(r"^jw(?P<prop>\d{5})(?P<obs>\d{3})(?P<visit>\d{3})_")

#: The detector-frame products, in the order the LAST one wins.  Matches the
#: fallback order in ``final_detector_frame``: Stage-3 flags where they were
#: written, otherwise the frame the mosaic would have been drizzled from.
DETECTOR_FRAME_SUFFIXES = ("cal", "align", "destreak", "align_crf", "destreak_crf")


def field_observation_keys(field_cfg):
    """``{(proposal, observation)}`` this field's release covers.

    Read from ``proposal_prefix`` (``jw02045-o001_t001_...``, possibly a list)
    plus ``observations`` (``jw02211`` + ``["o023", ...]``), which are the two
    shapes the registry uses.  These are what scope a pipeline-directory scan to
    THIS release: a multi-pointing field keeps every observation's frames in one
    directory, so an unscoped glob would hand o023's release o046's exposures.
    """
    prefixes = field_cfg.get("proposal_prefix") or []
    if isinstance(prefixes, str):
        prefixes = [prefixes]
    observations = field_cfg.get("observations")
    keys = set()
    for prefix in prefixes:
        match = re.match(r"^jw(?P<prop>\d{5})(?:-o?(?P<obs>\d{3}))?", str(prefix))
        if match is None:
            continue
        prop = match.group("prop")
        if observations:
            for obs in observations:
                keys.add((prop, str(obs).lstrip("o").zfill(3)))
        elif match.group("obs"):
            keys.add((prop, match.group("obs")))
    return keys


def enumerate_field_exposures(field_cfg, target, filters=None, requested=True):
    """Detector frames for a field found WITHOUT reading any mosaic.

    ``{(observation, FILTER): [Path, ...]}``, with ``observation`` ``None`` for a
    single-pointing field and ``oNNN`` where the registry lists observations --
    the same key the mosaic path produces, so the frames land in
    ``exposures/<obs>/<FILTER>/`` beside ``images/<obs>/<FILTER>/`` either way.
    Splitting by observation is not cosmetic: gc2211 keeps 352 F200W frames from
    o023 AND o049 in one pipeline directory, and pooling them would put one
    pointing's exposures under the other's heading.

    The normal path derives frames from a mosaic's
    ``ASNTABLE``, which is exact but requires the mosaic to exist.  Detector
    frames are a DEPENDENCY of the mosaic -- they are produced first -- so they
    can and should be releasable before it: a field mid-reduction, or one whose
    band is in an m2 correct-and-requarantine cycle with no live mosaic at all,
    still has its ``_cal``/``_destreak``/``_crf`` frames sitting on disk and
    there is nothing about them to wait for.

    Two things keep this from being the loose glob that the ASN path exists to
    avoid:

    * the frames are SCOPED to this release's (proposal, observation) pairs,
      parsed out of the exposure filename itself.  A multi-pointing field keeps
      every observation's frames in one pipeline directory, so this is what stops
      o023's release being handed o046's exposures.
    * within a filter, ONE product is chosen for the whole set -- the most
      processed one present, per ``destreak_policy`` -- rather than mixing a
      ``_crf`` for one exposure with a ``_cal`` for another.

    It remains less exact than the association: it answers "which frames belong
    to this field/observation/filter", not "which frames went into that mosaic".
    Prefer ``exposures_for_mosaic`` whenever a mosaic exists.
    """
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from jwst_gc_pipeline.photometry.naming import MIRI_FILTERS
    from jwst_gc_pipeline.reduction import destreak_policy

    data_dir = Path(field_cfg["data_dir"])
    keys = field_observation_keys(field_cfg)
    out = {}
    if not data_dir.is_dir():
        return out
    for filter_dir in sorted(data_dir.iterdir()):
        if not re.fullmatch(r"F\d{3,4}[WMN]2?", filter_dir.name):
            continue
        if filters and filter_dir.name.upper() not in {f.upper() for f in filters}:
            continue
        pipeline = filter_dir / "pipeline"
        if not pipeline.is_dir():
            continue
        # `destreak_policy` is the single authority on destreak-vs-align, and it
        # is per (field, filter) -- sickle destreaks its short filters and not
        # its long ones -- so it is asked per filter rather than per field.
        # The instrument is named from the filter directory rather than left to
        # the policy's fallback, which reads GC_INSTRUMENT_OVERRIDE: this walks
        # a whole field's filter directories, NIRCam and MIRI together, so no
        # one process-wide instrument answers for the loop.
        instrument = ("miri" if filter_dir.name.lower() in MIRI_FILTERS
                      else "nircam")
        destreaked = destreak_policy.destreaks(
            target, filter_dir.name, requested, instrument=instrument)
        token = "destreak" if destreaked else "align"
        multi = bool(field_cfg.get("observations"))
        by_product = {}
        for path in pipeline.glob("jw*.fits"):
            match = EXPOSURE_NAME_RE.match(path.name)
            if match is None:
                continue
            if keys and (match.group("prop"), match.group("obs")) not in keys:
                continue
            stem = path.name[:-len(".fits")]
            tail = "_".join(stem.split("_")[4:])
            if tail == "cal":
                product = "cal"
            elif tail == token:
                product = token
            elif re.fullmatch(rf"{token}_o\d+_crf", tail) or re.fullmatch(r"o\d+_crf", tail):
                product = f"{token}_crf"
            else:
                continue
            obs = f"o{match.group('obs')}" if multi else None
            by_product.setdefault(product, {}).setdefault(obs, []).append(path)
        # One product for the whole filter, most-processed first, rather than a
        # `_crf` for one exposure and a `_cal` for another.
        for product in reversed(DETECTOR_FRAME_SUFFIXES):
            if product in by_product:
                for obs, paths in by_product[product].items():
                    out[(obs, filter_dir.name.upper())] = sorted(paths)
                break
    return out


def add_to_release(field_dir, assign_dest, collection_root, https_base,
                   search_root=None, problems=None):
    """Add (or refresh) ONLY the detector-frame exposures of a staged release.

    Returns ``(exposure_items, manifest)`` without writing anything; the caller
    stages the links and rewrites ``MANIFEST.json``.

    WHY THIS EXISTS SEPARATELY FROM A NORMAL RE-STAGE
    =================================================

    A full ``--stage`` re-derives the whole deliverable set and re-runs every
    mosaic gate, so a field that cannot currently ship a mosaic cannot receive
    its exposures either.  arches is exactly that: its F212N mosaic is in an m2
    correct-and-requarantine cycle and has no live product, so the listed-source
    gate refuses the field outright -- while its ALREADY-PUBLISHED v1.2 release
    sits on disk, gated and frozen weeks ago.

    Adding frames to that release asserts nothing new about registration.  The
    mosaics are untouched, the gates that admitted them already ran, and each
    frame is read from the association of the mosaic it belongs to.  So this
    path deliberately does NOT re-run those gates -- there is no mosaic decision
    for them to make -- and it cannot change which mosaics ship: it only ever
    adds ``category == "exposure"`` entries.

    THE ASSOCIATION IS READ FROM THE STAGED COPY
    ============================================

    Not from ``src``.  A published release is a tree of COPIES, so the staged
    mosaic is present and byte-exact even when the pipeline has since renamed or
    re-drizzled the original -- which is the whole situation this function is
    for.  Falling back to ``src`` covers a symlink-mode release, where the
    staged path is the original.

    A consequence worth stating: the association is NEVER beside the staged copy,
    because it stayed in the pipeline directory the mosaic was drizzled in.  So
    ``search_root`` is REQUIRED on this path, where it is merely a fallback on
    the normal one; without it every mosaic reports its ``ASNTABLE`` as not found
    and the field silently gains no frames.

    ``built`` IS PRESERVED BY THE CALLER
    ====================================

    Not a detail: ``release_freshness`` compares a quarantine twin's mtime
    against ``built`` to decide whether a staged copy predates a repudiation.
    Stamping a fresh ``built`` here would make every existing twin older than
    "staging" and silently flip the field's QUARANTINED images back to LIVE --
    re-publishing, as a side effect of adding a symlink, exactly the mosaics the
    astrometry checkpoint pulled.  arches would have had both superseded F212N
    mosaics returned to its page.
    """
    field_dir = Path(field_dir)
    manifest = json.loads((field_dir / "MANIFEST.json").read_text())
    science = []
    for entry in manifest.get("files", []):
        if entry.get("category") != "image" or entry.get("kind") != "science":
            continue
        staged = field_dir / entry["dest"]
        item = dict(entry)
        # `is_file()` follows symlinks, so a dangling staged link falls through
        # to `src` rather than being read as present.
        item["asn_source"] = str(staged) if staged.is_file() else entry["src"]
        science.append(item)

    exposures = discover_exposures(science, search_root=search_root,
                                   problems=problems)
    for item in exposures:
        item["dest"] = str(assign_dest(item))
        src = Path(item["src"])
        item["size_bytes"] = src.stat().st_size if src.is_file() else None
        item.setdefault("version", manifest.get("version"))
        rel = (field_dir / item["dest"]).relative_to(collection_root)
        item["globus_path"] = "/" + str(rel)
        item["url"] = https_base + item["globus_path"]
    # parent_dest needs the mosaics' dests, which are already in the manifest
    link_parents(list(manifest.get("files", [])) + exposures)
    return exposures, manifest


def summarize(items):
    """``{(observation, filter): (count, total_bytes)}`` over exposure items."""
    out = {}
    for it in items:
        if it.get("category") != EXPOSURE_CATEGORY:
            continue
        key = (it.get("observation") or "", it.get("filter") or "")
        count, total = out.get(key, (0, 0))
        out[key] = (count + 1, total + (it.get("size_bytes") or 0))
    return out


def suffix_histogram(items):
    """``{suffix: n}`` over exposure items -- which product each frame is.

    Shown at staging time so a field that silently fell back off ``_crf`` (a
    band drizzled from ``_cal``) is visible in the log rather than only in the
    file names.
    """
    out = {}
    for it in items:
        if it.get("category") != EXPOSURE_CATEGORY:
            continue
        stem = os.path.basename(it["src"])
        suffix = "_".join(stem[:-len(".fits")].split("_")[4:]) or "?"
        out[suffix] = out.get(suffix, 0) + 1
    return out
