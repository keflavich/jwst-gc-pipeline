#!/usr/bin/env python
"""Distribute already-built HiPS layers to the two hosts that serve them.

This does NOT build anything -- `gc_treasury_rgb_images.py` (jwst_scripts) and
`publish_hips.py` do that.  It takes a layer that exists in a build directory
and makes the two public copies match it, when and only when they do not.

WHY IT EXISTS
-------------
Building is automatic and hourly; publishing was a hand-run rsync, so the
served NIRCam layer sat ~5 h and ~3700 tiles behind its build (measured
2026-09-13), and data.rc's copies were a day stale with nothing scheduled to
touch them at all.

THREE THINGS IT DOES DELIBERATELY
---------------------------------
1. **An explicit layer list, never a glob.**  The hand-run publish is
   ``rsync ... avm_images/jwst_* ...``, which sweeps any new ``jwst_*``
   directory to the web the next time anyone runs it.  That is how
   ``jwst_gc_treasury_miri_bgmatch_hips`` would have become a public layer as a
   side effect of appearing on disk rather than as a decision.  Adding a layer
   here is a diff.

2. **Gated on the source being newer.**  The gate reads `hips_release_date`
   from each `properties`, not filesystem mtime -- a copy rewrites mtime, so an
   mtime gate republishes forever.  Nothing to do is the common case and costs
   two small reads.

3. **Staged, per layer.**  Seed ``<name>.new`` from the live layer with
   ``cp -al`` (hardlinks, no space), rsync the source over it, verify it
   independently (properties parses, Norder3 present, tile count matches the
   source), then swap: old aside, new in, old deleted.  A partial tree is never
   reachable and a failed transfer leaves the live layer untouched.  ``--delete``
   is what makes the seeded tree equal the source rather than the union of both,
   and it is confined to that one ``<name>.new`` directory -- never a docroot,
   which holds other people's layers.

BOTH DESTINATIONS
-----------------
`data.rc` serves the docroot directly; starformation is a separate copy behind
ssh.  Publishing one and not the other is what left them a day apart, so a
layer is only "published" when both agree.

    python scripts/monitoring/publish_hips_layers.py --dry-run
    python scripts/monitoring/publish_hips_layers.py --layer jwst_gc_treasury_hips
"""
import argparse
import os
import re
import shlex
import signal
import subprocess
import sys
import time
import contextlib
import threading

#: Layers to distribute, and where each is BUILT.  Explicit on purpose -- see 1.
BUILD_ROOT = '/orange/adamginsburg/jwst/gc-treasury/pngs'
#: Where the RGB mosaic HiPS are built -- a different tree from the per-filter
#: quicklook pngs, and reprojected by astropy rather than by the RGB builder.
MOSAIC_BUILD = '/orange/adamginsburg/jwst/gc-treasury/mosaics'
#: Where the CMZ overview coadds are built, which is the docroot itself.
DOCROOT_BUILD = '/orange/adamginsburg/web/public/avm_images'
LAYERS = {
    'jwst_gc_treasury_hips': f'{BUILD_ROOT}/jwst_gc_treasury_hips',
    'jwst_gc_treasury_miri_hips': f'{BUILD_ROOT}/jwst_gc_treasury_miri_hips',
    'jwst_gc_treasury_miri_bgmatch_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_miri_bgmatch_hips',
    # Three stretches of the SAME NIRCam data, all published: `vminmax` is
    # fixed asinh cuts (-0.5..100 MJy/sr) and is the default everywhere;
    # the unsuffixed one stretches each field on its own percentiles; `log`
    # runs -0.5..500 and keeps structure in cluster cores that vminmax
    # saturates, at the cost of the faint end.  Registered together because
    # the gate is per layer: a flavour mid-rebuild is refused on its own
    # (`verify` reads the staged properties) without holding up the others.
    'jwst_gc_treasury_vminmax_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_vminmax_hips',
    'jwst_gc_treasury_log_hips': f'{BUILD_ROOT}/jwst_gc_treasury_log_hips',
    # The three-band colour composite: F770W red, F480M green, F212N blue, so
    # it covers only where MIRI and NIRCam both observed. Published off by
    # default in the viewer -- it is a different projection (galactic frame,
    # astropy/reproject) from the single-band layers and covers less sky, so
    # it is a thing to turn on rather than a background to work against.
    'gctreasury_mosaic_RGB_770-480-212_hips':
        f'{MOSAIC_BUILD}/gctreasury_mosaic_RGB_770-480-212_hips',
    # The same composite with its red channel taken from N. Budaiev's combined
    # F770W mosaic (gc10678_f770w_combined_i2d.fits) in place of the treasury's
    # own F770W mosaic.  This is the RGB layer the Aladin viewers load (`trgb`
    # in jwst_gc_aladin.html and in every per-field viewer); the entry above
    # is linked only from the avm_images index.  It reached both hosts by hand
    # on 2026-10-10 and had no scheduled path until this entry.
    'gctreasury_nbmosaic_RGB_770-480-212_hips':
        f'{MOSAIC_BUILD}/gctreasury_nbmosaic_RGB_770-480-212_hips',
    # Star-subtracted ("residual") twins of the layers above, built from the
    # DAOPHOT residual mosaics the cataloguing chain writes beside each i2d.
    # The quicklook builder renders a tile once its chain reaches the final
    # residual stage (resbgsub_m7 NIRCam, resbgsub_m6 MIRI), with the same
    # cuts as the image flavour so the two can be toggled on the same sky;
    # pct has no residual twin.  The residual RGB composites are registered
    # below, beside their image twins.
    'jwst_gc_treasury_residual_vminmax_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_residual_vminmax_hips',
    'jwst_gc_treasury_residual_log_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_residual_log_hips',
    # The residual vminmax cuts after removing one offset per tile and filter,
    # solved on the residual mosaics themselves (jwst_scripts
    # `--nircam-match --residual`).  The crf frames are never sky-matched, so
    # each tile sits on its own sky pedestal (up to ~2 MJy/sr apart in F480M),
    # and with the stars subtracted that pedestal is what the residual layers
    # show at every tile edge.  vminmax and log above stay uncorrected: they
    # are the last-line QA view, where a seam is a finding about the
    # reduction.  This layer is the one to read the diffuse emission from.
    'jwst_gc_treasury_residual_bgmatch_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_residual_bgmatch_hips',
    'jwst_gc_treasury_miri_residual_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_miri_residual_hips',
    # Single-filter grey versions of the NIRCam residual layer, one per band,
    # with the same fixed cuts (asinh -0.5..100 MJy/sr).
    'jwst_gc_treasury_f212n_residual_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_f212n_residual_hips',
    'jwst_gc_treasury_f480m_residual_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_f480m_residual_hips',
    # PEPPAR (Hosek's PSF-fitting code) twins of the two layers above: the
    # same tiles, stretch and builder path, with the PEPPAR FINAL residual
    # (data-qa combine_peppar_residuals.py) as the source.  A diagnostic for
    # comparing a second PSF subtraction with the DAOPHOT one.  Maintainer OK
    # to publish, and to list in the avm_images index, 2026-11-13.
    'jwst_gc_treasury_f212n_peppar_residual_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_f212n_peppar_residual_hips',
    'jwst_gc_treasury_f480m_peppar_residual_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_f480m_peppar_residual_hips',
    # PEPPAR v3.0 twins of the two layers above (PEPPAR's NaN-blanking fix, rerun on
    # every tile; data-qa combine_peppar_residuals.py --peppar-version v3 --restore-sky,
    # JWST-GC/data-qa#385), on the jicama zero point.  Diagnostic; same maintainer OK
    # as the layers above.
    'jwst_gc_treasury_f212n_peppar3_residual_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_f212n_peppar3_residual_hips',
    'jwst_gc_treasury_f480m_peppar3_residual_hips':
        f'{BUILD_ROOT}/jwst_gc_treasury_f480m_peppar3_residual_hips',
    # NIRCam-only colour composite, R=F480M G=mean B=F212N, reprojected by
    # astropy like the 770-480-212 mosaic; it covers all of the NIRCam sky.
    # The residual twin is built from the same DAOPHOT residual mosaics as
    # the quicklook residual layers.
    'gctreasury_mosaic_RGB_480-mean-212_hips':
        f'{MOSAIC_BUILD}/gctreasury_mosaic_RGB_480-mean-212_hips',
    'gctreasury_mosaic_RGB_480-mean-212_residual_hips':
        f'{MOSAIC_BUILD}/gctreasury_mosaic_RGB_480-mean-212_residual_hips',
    # Residual twin of the 770-480-212 composite, on F770W's grid, built from
    # the residual mosaics (make_residual_mosaics.py).  It covers only the MIRI
    # tiles that have residuals: 20 of the image composite's 64 as of the
    # 2026-11-14 residual mosaics.  Within that area the NIRCam residuals add
    # F480M and F212N under about 27% of the F770W pixels (measured on the
    # Norder9 tiles on 2026-12-01; 48% for the image composite), so most of
    # the layer shows F770W alone; its obs_title says only that F770W covers
    # part of the field (jwst_scripts jwst_rgb/hips_naming.py).  It stayed
    # unregistered while only five MIRI tiles had residuals and that overlap
    # was 6%.  The maintainer approved registering it on 2026-12-01.
    'gctreasury_mosaic_RGB_770-480-212_residual_hips':
        f'{MOSAIC_BUILD}/gctreasury_mosaic_RGB_770-480-212_residual_hips',
    # The CMZ overview coadds are rebuilt IN PLACE in the docroot by
    # `rebuild_jwst_cmz_hips.py`, so for these the docroot is the build
    # location and the local step is a no-op by construction: `needs_publish`
    # compares a properties file against itself, reports "up to date", and
    # nothing is copied or removed. What they need is the second destination.
    # Without them here, starformation had no scheduled path to these layers
    # at all -- its jwst_nir_hips copy was 14 months behind the docroot's
    # (2025-07-05 against 2026-09-15) and nothing reported it.
    'jwst_nir_hips': f'{DOCROOT_BUILD}/jwst_nir_hips',
    'jwst_miri_hips': f'{DOCROOT_BUILD}/jwst_miri_hips',
}

#: Served directly by data.rc.
DOCROOT = '/orange/adamginsburg/web/public/avm_images'
#: Served by starformation, reachable over ssh.
WEB_HOST = 'starformation'
WEB_DIR = ('/h/cnswww-starformation.astro/starformation.astro.ufl.edu'
           '/htdocs/avm_images')

_DATE_RE = re.compile(r'^hips_release_date\s*=\s*(.+)$', re.M)


def release_date(properties_text):
    """``hips_release_date`` from a properties file, or ``None``.

    ISO-8601 UTC as HiPS writes it, so string comparison orders correctly and
    no parsing is needed.  Returning None means "unknown", which the gate
    treats as "publish" rather than as "up to date": an unreadable destination
    is not evidence it matches.
    """
    if not properties_text:
        return None
    m = _DATE_RE.search(properties_text)
    return m.group(1).strip() if m else None


def needs_publish(src_props, dst_props, force=False):
    """Is the source strictly newer than the destination?

    Unknown on EITHER side means yes.  The failure this avoids is a silent
    no-op: a destination whose properties cannot be read looks "same" to any
    equality test, and the layer then never updates again.

    ``force`` exists because the date is the BUILDER's claim about itself, and
    a builder can rewrite every tile without advancing it.  That happened on
    2026-09-15: the MIRI treasury coadd was rebuilt at 05:59 with the corrected
    AVM in all 34 fields, and its ``hips_release_date`` still read the 04:19
    value already published, so this returned False and the corrected layer was
    unpublishable by its own publisher.  Fresh content under a stale date is
    the mirror of the case the checklist already warns about, and the date gate
    cannot see either.

    The gate stays on by default.  It is what keeps the hourly path from
    re-copying 10,000 tiles for nothing, and that is worth more than making the
    rare case automatic.
    """
    if force:
        return True
    src, dst = release_date(src_props), release_date(dst_props)
    if src is None or dst is None:
        return True
    return src > dst


def count_tiles(walker, root):
    """Number of tile files under a HiPS root.  `walker` is os.walk or a stub."""
    return sum(1 for _d, _sub, files in walker(root)
               for f in files if f.endswith(('.png', '.jpg', '.fits')))


def verify(properties_text, has_norder3, tiles, expect_tiles):
    """Is a staged copy fit to swap in?  Returns ``None`` or a reason string.

    Deliberately checks the STAGED tree rather than trusting rsync's exit code:
    a truncated transfer can exit 0 on a killed connection, and the thing that
    would then be renamed over a good layer is a partial pyramid.
    """
    if not release_date(properties_text):
        return 'no readable properties'
    if not has_norder3:
        return 'no Norder3'
    if tiles != expect_tiles:
        return f'tile count {tiles} != source {expect_tiles}'
    return None


def _run(cmd, dry):
    print(('  would run: ' if dry else '  ') + ' '.join(shlex.quote(c) for c in cmd),
          flush=True)
    if dry:
        return 0
    return subprocess.call(cmd)


def _read_local(path):
    try:
        with open(path) as fh:
            return fh.read()
    except OSError:
        return None


def _read_remote(host, path):
    done = subprocess.run(['ssh', host, f'cat {shlex.quote(path)}'],
                          capture_output=True, text=True)
    return done.stdout if done.returncode == 0 else None


# --- the build lock ----------------------------------------------------------
# `gc_treasury_rgb_images.py` (keflavich/jwst_scripts) rebuilds these coadds
# hourly and holds `<BUILD_ROOT>/.auto.lock` while it writes.  A publish that
# ignores it copies a tree being rewritten underneath it: on 2026-09-16 an
# rsync of 12,707 vminmax tiles died with `Stale file handle (116)` partway
# through, because the cron replaced the files it was reading.
#
# So the publisher takes the same lock.  Know what that costs the builder,
# because the two sides behave differently when blocked: `coadd_lock` (the
# manual --coadd path) WAITS, but `cmd_auto` -- the hourly job -- prints
# "another run holds the lock" and EXITS (gc_treasury_rgb_images.py:1066).  So
# a publish holding the lock does not delay a rebuild by the length of a
# transfer; it makes that tick do nothing, and the rebuild happens the next
# hour.  At hourly cadence against a ~30 min copy the practical difference is
# small, but "skipped" and "late" are not the same claim and the next person
# reasoning about contention needs the accurate one.
#
# The trade is still the right way round: the tick it costs is one that would
# otherwise have raced the copy, and a rebuild is idempotent -- nothing is lost
# by doing it an hour later.  What is lost by racing is a published tree that
# changed while it was being read.
#
# The protocol is COPIED from that script rather than invented, because a lock
# only works if both sides implement it the same way: same path, O_CREAT|O_EXCL
# (not exists-then-create, which lets two arrivals both proceed), the same
# `pid timestamp what` line, and release in a `finally` so a crash does not
# starve the schedule.  This side adds a trailing `job=<SLURM_JOB_ID>` token
# and a heartbeat; a three-field line from an older holder still parses, and
# is judged by file age alone.
#
# Neither removal is unconditional.  Judging a held lock calls `squeue` (up to
# `SQUEUE_TIMEOUT_S`), and a builder job that starts inside that call claims
# the lock; an `os.remove` after the verdict deleted that fresh claim, and
# after this side released no lock stood while the builder was still writing,
# so a second builder could claim it (#953).  So a stale takeover removes the
# file only while it still holds the text that was judged
# (`remove_lock_if_unchanged`), and the release only while it still holds this
# run's own claim (`release_lock`).  The heartbeat rewrites the mtime and not
# the content, so comparing content is stable across it.
LOCK_FILE = '.auto.lock'
#: A publish is minutes-to-an-hour; a rebuild is hours.  Waiting longer than
#: this means the next scheduled publish will do the job anyway.  It is the
#: budget for the whole RUN, not for each layer: see `WaitBudget`.
LOCK_WAIT_S = int(os.environ.get('HIPS_PUBLISH_LOCK_WAIT_S', 2 * 3600))
#: Age after which a lock with no liveness information is taken over.  The
#: builder job's wall is 8 h and its own build budget stops new work at 6 h, so
#: a lock that is silent for 10 h belongs to a holder that is gone or hung.  A
#: threshold at or below the wall let the publisher take the lock from a live
#: build (#953).  `HIPS_LOCK_STALE_S` overrides it for tests and incidents.
#:
#: Keep this at 10 h until the builder heartbeats `.auto.lock` as well (the
#: heartbeat in `build_lock` covers only this side): a builder that neither
#: heartbeats nor writes `job=` is judged by file age alone, and a shorter
#: threshold here would take its lock mid-build.
LOCK_STALE_S = int(os.environ.get('HIPS_LOCK_STALE_S', 10 * 3600))
#: A holder whose SLURM job is still listed keeps its lock past `LOCK_STALE_S`
#: up to this age.  It bounds a hung node, whose job `squeue` keeps listing.
LOCK_JOB_ALIVE_MAX_S = 10 * 3600
#: A lock whose job has left the queue is released once it is this old.  The
#: grace covers the gap between the job id being written and `squeue` listing
#: it, and a job that is requeued.
LOCK_JOB_GONE_GRACE_S = 600
#: How often `build_lock` touches the lock file while the publish runs.
HEARTBEAT_S = 300
#: Time limit for one `squeue` call.
SQUEUE_TIMEOUT_S = 30
#: States in which a job can be the holder of the lock: a process that wrote
#: the lock is executing, so the job that runs it is executing too.
_JOB_ALIVE = frozenset({'RUNNING', 'COMPLETING', 'CONFIGURING', 'SUSPENDED',
                        'RESIZING', 'SIGNALING', 'STAGE_OUT'})
#: States in which a listed job is certainly NOT running the process that
#: wrote the lock.  scrontab reuses one job id for every run of an entry, and
#: between runs that id is listed `PENDING` (BeginTime), or `REQUEUED` in
#: sacct.  Counting those as alive kept the lock of a publisher killed at its
#: wall for the whole `LOCK_JOB_ALIVE_MAX_S`, and the next run, carrying the
#: SAME id, waited on a lock no live process held (#1534, 2027-01-01).
_JOB_NOT_HOLDER = frozenset({'PENDING', 'REQUEUED', 'REQUEUE_HOLD',
                             'REQUEUE_FED'})
_JOB_ENDED = frozenset({'COMPLETED', 'CANCELLED', 'FAILED', 'TIMEOUT',
                        'NODE_FAIL', 'OUT_OF_MEMORY', 'PREEMPTED',
                        'BOOT_FAIL', 'DEADLINE'})


def holder_job_id(text):
    """The SLURM job id in a lock line (`pid iso what job=<id>`), or None."""
    m = re.search(r'\bjob=(\d+)\b', text)
    return m.group(1) if m else None


def job_liveness(job_id):
    """``'alive'``, ``'gone'`` or ``'unknown'`` for a SLURM job id.

    ``'gone'`` needs positive evidence: an empty listing, a terminal state, or
    the "Invalid job id" error `squeue` gives for an id it has forgotten.  A
    missing `squeue`, a timeout or any other failure is ``'unknown'`` and the
    caller falls back to the age rule.
    """
    try:
        res = subprocess.run(['squeue', '-h', '-j', str(job_id), '-o', '%T'],
                             capture_output=True, text=True,
                             timeout=SQUEUE_TIMEOUT_S)
    except (OSError, subprocess.SubprocessError) as exc:
        print(f'  squeue for job {job_id} failed ({exc!r}); '
              f'judging the lock by age', file=sys.stderr)
        return 'unknown'
    if res.returncode != 0:
        if 'invalid job id' in (res.stderr or '').lower():
            return 'gone'
        print(f'  squeue for job {job_id} exited {res.returncode} '
              f'({(res.stderr or "").strip()}); judging the lock by age',
              file=sys.stderr)
        return 'unknown'
    states = {ln.strip().upper() for ln in res.stdout.splitlines()
              if ln.strip()}
    if not states:
        return 'gone'
    if states & _JOB_ALIVE:
        return 'alive'
    if states <= _JOB_ENDED | _JOB_NOT_HOLDER:
        if states & _JOB_NOT_HOLDER:
            print(f'  squeue lists job {job_id} as '
                  f'{"/".join(sorted(states & _JOB_NOT_HOLDER))}, which '
                  f'cannot be the holder of a lock; treating it as gone',
                  file=sys.stderr)
        return 'gone'
    return 'unknown'


def holder_pid(text):
    """The pid in a lock line (`pid iso what job=<id>`), or None."""
    m = re.match(r'\s*(\d+)\s', text or '')
    return int(m.group(1)) if m else None


def pid_is_running(pid):
    """Whether ``pid`` is a live process on THIS host; None if it is not a pid
    that can be asked about."""
    if pid is None or pid <= 0:
        return None
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True                        # it exists; it is someone else's
    except OverflowError:
        return None
    return True


def own_job_holder_state(job, text):
    """``'gone'``, ``'alive'`` or None for a lock that names OUR OWN job id.

    scrontab gives every run of an entry the same `SLURM_JOB_ID`, so a lock
    naming our own id was written either by this process or by an earlier run
    that died holding it, and `squeue` cannot tell them apart: it lists the id
    RUNNING because of us.  The holder's pid can.  A pid that is not running
    here is an earlier run's (``'gone'``); one that is running belongs to this
    same job (``'alive'``).

    None when the lock is not ours to judge this way: a different job id runs
    on some other node, where a pid here means nothing, so the pid check is
    for our own job id ALONE; or there is no pid to ask about.
    """
    own = os.environ.get('SLURM_JOB_ID')
    if not own or str(job) != own:
        return None
    running = pid_is_running(holder_pid(text))
    if running is None:
        return None
    return 'alive' if running else 'gone'


_UNREAD = object()


def read_lock(path):
    """The lock file's text, or None if it is missing or unreadable."""
    try:
        with open(path, errors='replace') as fh:
            return fh.read()
    except OSError:
        return None


def lock_staleness(path, age, text=_UNREAD):
    """``(stale, why)`` for the lock at ``path`` that is ``age`` seconds old.

    A lock naming a SLURM job is judged by that job first: a listed job holds
    it up to `LOCK_JOB_ALIVE_MAX_S`, and an unlisted one releases it after
    `LOCK_JOB_GONE_GRACE_S` however recent the lock is, which recovers a
    builder killed at its wall without lowering the age threshold.  A job
    that is only queued (`PENDING`, `REQUEUED`: scrontab's state between
    runs) is not a holder, and neither is our OWN job id with a holder pid
    that is not running here (`own_job_holder_state`).  A lock with no job
    id, or a `squeue` that cannot answer, falls back to `LOCK_STALE_S`.

    ``text`` is the lock's contents as the caller read them (None if they
    could not be read).  `build_lock` passes it so the verdict is about the
    very text it will then compare before removing the file; left out, the
    file is read here.
    """
    if text is _UNREAD:
        text = read_lock(path)
    job = holder_job_id(text) if text is not None else None
    gone = f'job {job} has left the queue'
    state = own_job_holder_state(job, text) if job else None
    if state == 'gone':
        gone = (f'job {job} is this run\'s own id and its holder, pid '
                f'{holder_pid(text)}, is not running here; left over from an '
                f'earlier run')
    elif state is None:
        state = job_liveness(job) if job else 'unknown'
    if state == 'alive':
        if age > max(LOCK_STALE_S, LOCK_JOB_ALIVE_MAX_S):
            return True, (f'{age / 3600:.1f} h old and job {job} is still '
                          f'listed; past the {LOCK_JOB_ALIVE_MAX_S / 3600:.0f}'
                          f' h cap')
        return False, f'job {job} is alive'
    if state == 'gone' and age > LOCK_JOB_GONE_GRACE_S:
        return True, f'{age / 3600:.1f} h old; {gone}'
    if age > LOCK_STALE_S:
        return True, f'{age / 3600:.1f} h old'
    return False, 'held'


def claim_lock(path, what):
    """Create the lock file and return the claim line, or raise
    FileExistsError if someone beat us.

    O_CREAT|O_EXCL rather than exists() then open(): the check-then-create
    version lets two processes that arrive together both proceed, which is the
    failure the lock exists to prevent.

    The line is `<pid> <YYYY-mm-ddTHH:MM:SS> <what>[ job=<SLURM_JOB_ID>]`; the
    `job=` token is left off outside SLURM.  The returned line is this run's
    proof of ownership: `release_lock` removes the file only while it still
    holds exactly this text.
    """
    job = os.environ.get('SLURM_JOB_ID')
    tail = f' job={job}' if job and job.isdigit() else ''
    line = (f"{os.getpid()} {time.strftime('%Y-%m-%dT%H:%M:%S')} "
            f"{what}{tail}\n")
    fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    try:
        os.write(fd, line.encode())
    finally:
        os.close(fd)
    return line


def remove_lock_if_unchanged(path, expected):
    """Remove the lock at ``path`` only while it still holds ``expected``.

    Returns ``"removed"``, ``"gone"`` (nothing there) or ``"changed"`` (it
    holds something else, and is left alone).  ``expected=None`` means the
    lock could not be read when it was judged, and matches only a lock that
    still cannot be.

    Read-then-unlink, so it narrows the race rather than closing it: a second
    run that read the same stale lock, whose claim lands between this read and
    this unlink, still loses it.  That needs two takers inside the same few
    microseconds, where the window this replaces was a whole `squeue` call.
    Plain files give no atomic compare-and-remove; closing it would take a
    `flock` or a rename-aside plus verify.
    """
    current = read_lock(path)
    if current is None and not os.path.exists(path):
        return 'gone'
    if current != expected:
        return 'changed'
    try:
        os.remove(path)
    except FileNotFoundError:
        return 'gone'
    return 'removed'


def release_lock(path, claim):
    """Release the lock this run claimed as ``claim``; never anyone else's.

    If the file no longer holds this run's claim it is left in place and the
    warning says whose it is.  Returns whether this run's lock was removed.
    """
    state = remove_lock_if_unchanged(path, claim)
    if state == 'removed':
        return True
    ours = claim.strip()
    if state == 'gone':
        print(f'  WARNING: {path} was already gone at release; this run\'s '
              f'claim was `{ours}`', file=sys.stderr)
        return False
    now = read_lock(path)
    if now is None:
        print(f'  WARNING: not releasing {path}: it no longer holds this '
              f'run\'s claim (`{ours}`) and cannot be read; leaving it in '
              f'place', file=sys.stderr)
        return False
    print(f'  WARNING: not releasing {path}: it no longer holds this run\'s '
          f'claim (`{ours}`); it belongs to another run (`{now.strip()}`, '
          f'job {holder_job_id(now) or "unknown"}); leaving it in place',
          file=sys.stderr)
    return False


@contextlib.contextmanager
def _heartbeat(path, interval=None):
    """Touch ``path`` every ``interval`` seconds until the context exits.

    The lock's mtime then measures silence rather than total hold time, so a
    publish that runs for hours is not mistaken for a dead holder.
    """
    stop = threading.Event()
    period = HEARTBEAT_S if interval is None else interval

    def beat():
        while not stop.wait(period):
            try:
                os.utime(path)
            except FileNotFoundError:
                return

    thread = threading.Thread(target=beat, name='build-lock-heartbeat',
                              daemon=True)
    thread.start()
    try:
        yield
    finally:
        stop.set()
        thread.join()


class WaitBudget:
    """How long one RUN may spend waiting on the build lock, in total.

    Per layer, the wait multiplies by the layer count.  Measured 2026-09-21
    with eight registered layers and a 30 min per-layer wait against a rebuild
    that held the lock for 4 h: the run waited 30 min on each of the first four
    layers and published none of them, and because the cron line serialises
    with `flock -n`, every hourly fire inside that window was a no-op.  A run
    that gives up after its budget leaves the next hour free to try again,
    which is the property the schedule is built on.

    Time spent HOLDING the lock (the copy itself) is productive and is not
    charged; only time spent waiting for someone else is.
    """

    def __init__(self, seconds):
        self.remaining = max(0, int(seconds))

    def spend(self, seconds):
        self.remaining = max(0, self.remaining - int(seconds))


def lock_path(src):
    """The build lock guarding ``src``, or None if nothing builds it.

    Only the trees built by the hourly job are guarded. The CMZ overview
    coadds are rebuilt in the docroot by a different script that does not take
    this lock, so claiming it for them would block the treasury rebuild while
    protecting nothing.
    """
    if os.path.dirname(os.path.normpath(src)) != os.path.normpath(BUILD_ROOT):
        return None
    return os.path.join(BUILD_ROOT, LOCK_FILE)


@contextlib.contextmanager
def build_lock(src, what, wait_s=None, budget=None, poll=30, dry=False):
    """Hold the build lock for the duration, or wait for whoever has it.

    `budget`, when given, is a `WaitBudget` shared by every layer in the run:
    the wait here is capped by what is left of it, and whatever this call
    waits is deducted, so a contended run stops after one budget rather than
    one budget per layer.
    """
    path = lock_path(src)
    if path is None or dry:
        yield True
        return
    if wait_s is None:
        wait_s = LOCK_WAIT_S if budget is None else budget.remaining
    waited = 0
    while os.path.exists(path):
        # Read the text BEFORE the mtime.  A builder that replaces the lock
        # between the two then leaves old text with a young age (not stale),
        # where the other order leaves new text with the old age: a fresh lock
        # judged stale on a stale lock's age.
        text = read_lock(path)
        try:
            age = time.time() - os.path.getmtime(path)
        except FileNotFoundError:
            continue                       # released while we looked
        stale, why = lock_staleness(path, age, text)
        if stale:
            print(f'  stale build lock ({why}); taking it')
            # The claim below is O_EXCL, so the stale file has to go first --
            # but only the one that was judged: `lock_staleness` runs `squeue`,
            # and a builder that claims the lock during it must keep its claim.
            if remove_lock_if_unchanged(path, text) == 'changed':
                print('  the build lock changed while it was being judged; '
                      'judging the new holder', file=sys.stderr)
                continue
            break
        if waited == 0:
            holder = text.strip() if text is not None else 'unreadable'
            print(f'  waiting for the build lock ({age / 60:.0f} min old; '
                  f'{holder}) before {what}', flush=True)
        if waited >= wait_s:
            if budget is not None:
                budget.spend(waited)
            print(f'  build lock still held after {waited // 60} min; '
                  f'skipping {what} -- the next run will publish it',
                  file=sys.stderr)
            yield False
            return
        time.sleep(poll)
        waited += poll
    if budget is not None:
        budget.spend(waited)
    try:
        claim = claim_lock(path, what)
    except FileExistsError:
        # taken between the last look and now
        print(f'  build lock was taken while we waited; skipping {what}',
              file=sys.stderr)
        yield False
        return
    try:
        with _heartbeat(path):
            yield True
    finally:
        # In a finally, like the builder's: the other half of this lock's
        # history is runs that left the file behind and starved the schedule.
        # But only this run's own claim: a lock another run took from us is
        # left for that run.
        release_lock(path, claim)


#: Why both publish paths hardlink-seed their staging tree.
#:
#: Each destination is staged as `<name>.new` and swapped in, so a viewer never
#: sees a partial pyramid.  Building that stage as a fresh copy needs room for
#: a SECOND copy of the layer while it transfers, and the treasury NIRCam
#: layers are ~7 GB each.  starformation is at 194 G of a 200 G quota, so on
#: 2026-09-22 all three failed:
#:
#:     rsync: close failed on ".../jwst_gc_treasury_vminmax_hips.new/..."
#:            Disk quota exceeded (122)
#:     jwst_gc_treasury_vminmax_hips starformation: TRANSFER FAILED rc=11
#:
#: The small MIRI layers went through, so the log read as a partial success and
#: the three big layers silently stayed days behind what the docroot served.
#:
#: `cp -al` seeds the stage from the live layer at zero space cost, and rsync
#: then replaces only what changed -- a new tile appended to a coadd, not all
#: 21714 of them.  rsync writes each update through a temp file and renames it,
#: so the live layer's own inodes are never written through the shared link.
#: `--delete` is what makes the seeded tree equal to the source rather than the
#: union of both, and it is confined to the `.new` path this code creates.


def publish_local(name, src, dry=False, force=False):
    """Docroot copy (what data.rc serves), staged and swapped."""
    dst = os.path.join(DOCROOT, name)
    src_props = _read_local(os.path.join(src, 'properties'))
    if not needs_publish(src_props, _read_local(os.path.join(dst, 'properties')),
                         force=force):
        print(f'  {name} docroot: up to date')
        return 0
    stage = dst + '.new'
    expect = count_tiles(os.walk, src)
    rc = _run(['rm', '-rf', stage], dry)
    if rc and not dry:
        print(f'  {name} docroot: could not clear the staging path rc={rc} -- '
              f'nothing transferred, live layer untouched', file=sys.stderr)
        return rc
    if os.path.isdir(dst):
        # Seed the staging tree from the live one by HARDLINK, so staging
        # costs the DELTA rather than a second full copy.  See the note above
        # publish_local.
        rc = _run(['cp', '-al', dst, stage], dry)
        if rc and not dry:
            print(f'  {name} docroot: could not seed the staging path rc={rc} '
                  f'-- nothing transferred, live layer untouched',
                  file=sys.stderr)
            return rc
    rc = _run(['rsync', '-a', '--delete', src + '/', stage + '/'], dry)
    if rc and not dry:
        subprocess.call(['rm', '-rf', stage])
        print(f'  {name} docroot: TRANSFER FAILED rc={rc} -- live layer '
              f'untouched, staging removed', file=sys.stderr)
        return rc
    if dry:
        return rc
    why = verify(_read_local(os.path.join(stage, 'properties')),
                 os.path.isdir(os.path.join(stage, 'Norder3')),
                 count_tiles(os.walk, stage), expect)
    if why:
        subprocess.call(['rm', '-rf', stage])
        print(f'  {name} docroot: REFUSED -- {why}', file=sys.stderr)
        return 1
    old = dst + '.old'
    subprocess.call(['rm', '-rf', old])
    if os.path.isdir(dst):
        os.rename(dst, old)
    os.rename(stage, dst)
    subprocess.call(['rm', '-rf', old])
    print(f'  {name} docroot: published ({expect} tiles)')
    return 0


def publish_remote(name, src, dry=False, host=WEB_HOST, web_dir=WEB_DIR,
                   force=False):
    """starformation copy, staged and verified REMOTELY before the swap."""
    dst = f'{web_dir}/{name}'
    src_props = _read_local(os.path.join(src, 'properties'))
    if not needs_publish(src_props, _read_remote(host, f'{dst}/properties'),
                         force=force):
        print(f'  {name} {host}: up to date')
        return 0
    stage = dst + '.new'
    expect = count_tiles(os.walk, src)
    # Clear the staging path and seed it from the live layer by HARDLINK, so
    # staging costs the DELTA rather than a second full copy (see the note
    # above publish_local).
    rc = _run(['ssh', host,
               f'rm -rf {shlex.quote(stage)}; '
               f'if [ -d {shlex.quote(dst)} ]; then '
               f'cp -al {shlex.quote(dst)} {shlex.quote(stage)}; fi'], dry)
    if rc and not dry:
        print(f'  {name} {host}: could not clear the staging path rc={rc} -- '
              f'nothing transferred, live layer untouched', file=sys.stderr)
        return rc
    rc = _run(['rsync', '-az', '--delete', src + '/', f'{host}:{stage}/'], dry)
    if rc and not dry:
        # A failed transfer used to return here having printed NOTHING, so a
        # publish that moved no bytes was indistinguishable from one that had
        # nothing to do. That happened on 2026-09-15: an rsync of 11,430 tiles
        # was killed by a caller's `timeout`, and the run reported only the
        # docroot line while starformation stayed eight hours behind, with a
        # 1.2 GB partial `.new` left on the far side. The staging tree is
        # removed rather than left to be mistaken for progress.
        subprocess.call(['ssh', host, f'rm -rf {shlex.quote(stage)}'])
        print(f'  {name} {host}: TRANSFER FAILED rc={rc} -- live layer '
              f'untouched, staging removed', file=sys.stderr)
        return rc
    if dry:
        return rc
    # Verify on the far side: counting locally would check the wrong tree.
    probe = subprocess.run(
        ['ssh', host,
         f'test -d {shlex.quote(stage)}/Norder3 && echo yes || echo no; '
         f'find {shlex.quote(stage)} -type f \\( -name "*.png" -o -name "*.jpg" '
         f'-o -name "*.fits" \\) | wc -l; cat {shlex.quote(stage)}/properties'],
        capture_output=True, text=True)
    lines = probe.stdout.split('\n')
    has_n3 = lines[0].strip() == 'yes' if lines else False
    tiles = int(lines[1]) if len(lines) > 1 and lines[1].strip().isdigit() else -1
    why = verify('\n'.join(lines[2:]), has_n3, tiles, expect)
    if why:
        subprocess.call(['ssh', host, f'rm -rf {shlex.quote(stage)}'])
        print(f'  {name} {host}: REFUSED -- {why}', file=sys.stderr)
        return 1
    rc = subprocess.call([
        'ssh', host,
        f'rm -rf {shlex.quote(dst + ".old")}; '
        f'if [ -d {shlex.quote(dst)} ]; then mv {shlex.quote(dst)} '
        f'{shlex.quote(dst + ".old")}; fi; '
        f'mv {shlex.quote(stage)} {shlex.quote(dst)}; '
        f'rm -rf {shlex.quote(dst + ".old")}'])
    print(f'  {name} {host}: published ({expect} tiles)' if rc == 0
          else f'  {name} {host}: swap failed rc={rc}', flush=True)
    return rc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--layer', action='append',
                    help='publish only this layer (repeatable); default all')
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--no-wait', action='store_true',
                    help='do not wait for the build lock: skip any layer that '
                         'is being rebuilt right now, and say so')
    ap.add_argument('--skip-remote', action='store_true',
                    help='docroot only (no ssh; for a host without web access)')
    ap.add_argument('--force', action='store_true',
                    help='publish even when hips_release_date says up to date '
                         '-- for a rebuild that changed tiles without advancing '
                         'the date. Still staged and verified before the swap.')
    args = ap.parse_args(argv)

    names = args.layer or sorted(LAYERS)
    bad = [n for n in names if n not in LAYERS]
    if bad:
        # An unknown name is a typo or a layer someone forgot to register; both
        # are worth stopping for, since the alternative is publishing nothing
        # and reporting success.
        ap.error(f'unknown layer(s): {", ".join(bad)}; known: {", ".join(sorted(LAYERS))}')

    rc = 0
    waiting = WaitBudget(LOCK_WAIT_S)
    for name in names:
        src = LAYERS[name]
        print(f'{name}:', flush=True)
        if not os.path.isdir(src):
            print(f'  source missing: {src}', file=sys.stderr)
            rc = rc or 1
            continue
        # A source with no readable properties is mid-rebuild, or was left
        # half-built by a killed build.  `verify` refuses such a staged copy
        # every time, so staging it only moves a partial pyramid to both hosts
        # and holds the build lock for nothing -- and the build that would
        # finish the layer is the one waiting on that lock.  On 2026-09-27 a
        # wall-killed rebuild left jwst_gc_treasury_residual_vminmax_hips like
        # this, and each publish run spent 15+ min per host staging it.  Skip
        # it loudly and before the lock; `needs_publish` still says yes for an
        # unknown source, so this is a refusal on stderr, never a quiet no-op.
        if release_date(_read_local(os.path.join(src, 'properties'))) is None:
            print(f'  {name}: source has no readable properties (mid-rebuild, '
                  f'or left half-built by a killed build) -- not staged, both '
                  f'live copies untouched', file=sys.stderr)
            rc = rc or 1
            continue
        # The lock is taken per LAYER -- a whole-run hold would block rebuilds
        # for hours, and a layer rebuilt while a LATER one is being copied is
        # simply newer next time.  The WAIT, though, is one budget for the run
        # (`waiting`): per layer it multiplied by the layer count and ran past
        # the next scheduled fire.
        with build_lock(src, f'publishing {name}', dry=args.dry_run,
                        budget=waiting,
                        wait_s=0 if args.no_wait else None) as held:
            if not held:
                rc = rc or 1
                continue
            rc = publish_local(name, src, dry=args.dry_run,
                               force=args.force) or rc
            if not args.skip_remote:
                rc = publish_remote(name, src, dry=args.dry_run,
                                    force=args.force) or rc
    return rc


def exit_on_sigterm():
    """Turn SIGTERM into ``SystemExit`` so `build_lock`'s ``finally`` runs.

    SLURM ends a job at its time limit with SIGTERM (SIGKILL follows after
    ``KillWait``), and ``scancel`` and preemption send the same signal.
    Python's default action for SIGTERM ends the process without unwinding,
    so the ``finally`` that removes the lock never runs and the lock stays
    behind until `LOCK_STALE_S` has passed.  That happened to the
    2026-09-30 publish (job 43949285) and twice on 2026-10-04 to the build
    entry (#1005); each time every later build and publish waited the
    lock out.  Raising ``SystemExit`` unwinds the stack: the lock file is
    removed, and a running rsync/ssh child is killed by `subprocess.run`
    on the way out.  A staged ``<layer>.new`` left behind is harmless, as
    the next run reseeds it.

    Installed only when run as a script, so importing the module (tests,
    other tools) leaves the caller's signal handling alone.
    """
    def _raise(signum, frame):
        print(f'received signal {signum}; releasing the build lock and '
              f'exiting', file=sys.stderr, flush=True)
        raise SystemExit(128 + signum)
    signal.signal(signal.SIGTERM, _raise)


if __name__ == '__main__':
    exit_on_sigterm()
    sys.exit(main())
