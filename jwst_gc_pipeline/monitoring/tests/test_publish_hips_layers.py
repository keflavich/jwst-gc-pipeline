"""The HiPS distributor's gate, verification and layer list.

Publishing was a hand-run `rsync ... jwst_* ...`: the NIRCam layer sat ~5 h and
~3700 tiles behind its build, data.rc's copies were a day stale with nothing
scheduled to touch them, and the glob meant any new `jwst_*` directory became a
public layer the next time anyone ran it.
"""
import importlib.util
import os

import pytest

_MOD = os.path.abspath(os.path.join(
    os.path.dirname(__file__), '..', '..', '..',
    'scripts', 'monitoring', 'publish_hips_layers.py'))
_spec = importlib.util.spec_from_file_location('publish_hips_layers', _MOD)
ph = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ph)


def _props(date):
    return ('hips_order = 14\n'
            + (f'hips_release_date = {date}\n' if date else '')
            + 'hips_frame = galactic\n')


# --- the gate ---------------------------------------------------------------

def test_a_newer_build_publishes_and_an_older_one_does_not():
    assert ph.needs_publish(_props('2026-09-13T22:02Z'), _props('2026-09-13T17:03Z'))
    assert not ph.needs_publish(_props('2026-09-13T17:03Z'),
                                _props('2026-09-13T17:03Z'))
    assert not ph.needs_publish(_props('2026-09-13T01:19Z'),
                                _props('2026-09-13T17:03Z'))


def test_the_gate_reads_the_release_date_not_the_file_mtime():
    """A copy rewrites mtime, so an mtime gate republishes on every tick
    forever.  `hips_release_date` is a property of the BUILD."""
    assert ph.release_date(_props('2026-09-13T22:02Z')) == '2026-09-13T22:02Z'
    assert ph.release_date('hips_order = 14\n') is None
    assert ph.release_date('') is None
    assert ph.release_date(None) is None


def test_an_unreadable_destination_publishes_rather_than_looking_current():
    """The silent no-op this avoids: a destination whose properties cannot be
    read compares equal under any equality test, and the layer then never
    updates again."""
    assert ph.needs_publish(_props('2026-09-13T22:02Z'), None)
    assert ph.needs_publish(_props('2026-09-13T22:02Z'), '')
    assert ph.needs_publish(_props('2026-09-13T22:02Z'), 'hips_order = 14\n')


def test_an_unreadable_source_also_publishes_rather_than_silently_skipping():
    assert ph.needs_publish(None, _props('2026-09-13T17:03Z'))


def test_iso_dates_compare_correctly_as_strings():
    """The gate compares them as text; that only works because HiPS writes
    zero-padded ISO-8601 UTC."""
    assert ph.needs_publish(_props('2026-09-13T09:00Z'), _props('2026-09-13T08:59Z'))
    assert not ph.needs_publish(_props('2026-09-13T08:59Z'),
                                _props('2026-09-13T09:00Z'))
    assert ph.needs_publish(_props('2026-10-01T00:00Z'), _props('2026-09-30T23:59Z'))


# --- the staged verification ------------------------------------------------

def test_a_good_staged_copy_is_accepted():
    assert ph.verify(_props('2026-09-13T22:02Z'), True, 4631, 4631) is None


@pytest.mark.parametrize('props,n3,tiles,expect,why', [
    (_props(None), True, 10, 10, 'properties'),
    (None, True, 10, 10, 'properties'),
    (_props('x'), False, 10, 10, 'Norder3'),
    (_props('x'), True, 9, 10, 'tile count'),
    (_props('x'), True, 0, 10, 'tile count'),
])
def test_a_bad_staged_copy_is_refused_with_a_reason(props, n3, tiles, expect, why):
    """Checked on the STAGED tree rather than on rsync's exit code: a truncated
    transfer can exit 0 on a killed connection, and what would then be renamed
    over a good layer is a partial pyramid."""
    got = ph.verify(props, n3, tiles, expect)
    assert got is not None and why in got


def test_a_short_transfer_is_caught_even_though_it_has_tiles():
    """The dangerous case is not zero tiles, it is nearly all of them."""
    assert ph.verify(_props('x'), True, 4630, 4631) is not None


# --- the layer list ---------------------------------------------------------

def test_layers_are_listed_explicitly_and_not_globbed():
    """`rsync ... avm_images/jwst_* ...` published whatever appeared on disk.
    That is how the bg-matched MIRI layer would have gone public as a side
    effect rather than as a decision."""
    import inspect
    import re as _re
    src = inspect.getsource(ph)
    assert isinstance(ph.LAYERS, dict) and ph.LAYERS
    # A glob CALL, not the token: the module docstring quotes `jwst_*` and the
    # word "glob" precisely to explain why neither is used, so a substring test
    # fails on its own explanation.
    assert not _re.search(r'\bglob\.(glob|iglob)\s*\(', src)
    assert not _re.search(r'^\s*import glob', src, _re.M)
    # and every registered source is a literal path, not a pattern
    for name, path in ph.LAYERS.items():
        assert '*' not in path and '?' not in path, (name, path)


def test_both_serving_destinations_are_covered():
    """data.rc serves the docroot and starformation is a separate copy.
    Publishing one and not the other is what left them a day apart."""
    assert ph.DOCROOT.endswith('/avm_images')
    assert ph.WEB_DIR.endswith('/htdocs/avm_images')
    assert ph.WEB_HOST


def test_every_published_layer_is_registered_explicitly():
    """The list is a diff, never a glob -- adding a public layer is a decision.

    The CMZ overview coadds are here for a different reason from the treasury
    ones: they are BUILT in the docroot, so their local step is a no-op and
    what they need is the second destination. starformation had no scheduled
    path to them at all, and its `jwst_nir_hips` fell 14 months behind.

    The RGB composite is built in a third tree again (`mosaics/`, by
    astropy/reproject rather than by the quicklook builder), which is why the
    source path is registered per layer rather than derived from one root.
    """
    assert set(ph.LAYERS) == {
        'jwst_gc_treasury_hips',
        'jwst_gc_treasury_miri_hips',
        'jwst_gc_treasury_miri_bgmatch_hips',
        'jwst_gc_treasury_vminmax_hips',
        'jwst_gc_treasury_log_hips',
        'gctreasury_mosaic_RGB_770-480-212_hips',
        'gctreasury_nbmosaic_RGB_770-480-212_hips',
        'jwst_gc_treasury_residual_vminmax_hips',
        'jwst_gc_treasury_residual_log_hips',
        'jwst_gc_treasury_residual_bgmatch_hips',
        'jwst_gc_treasury_miri_residual_hips',
        'jwst_gc_treasury_f212n_residual_hips',
        'jwst_gc_treasury_f480m_residual_hips',
        'jwst_gc_treasury_f212n_peppar_residual_hips',
        'jwst_gc_treasury_f480m_peppar_residual_hips',
        'jwst_gc_treasury_f212n_peppar3_residual_hips',
        'jwst_gc_treasury_f480m_peppar3_residual_hips',
        'gctreasury_mosaic_RGB_480-mean-212_hips',
        'gctreasury_mosaic_RGB_480-mean-212_residual_hips',
        'gctreasury_mosaic_RGB_770-480-212_residual_hips',
        'jwst_nir_hips',
        'jwst_miri_hips',
    }
    for name, src in ph.LAYERS.items():
        assert src.endswith('/' + name), (name, src)


def test_a_docroot_built_layer_does_not_copy_over_itself():
    """For the CMZ coadds the source IS the docroot copy, so the local publish
    must be a no-op rather than an rm -rf and a re-copy of a tree onto itself.
    `needs_publish` comparing a properties file against itself is what makes
    that safe, so it is asserted rather than assumed."""
    for name in ('jwst_nir_hips', 'jwst_miri_hips'):
        assert ph.LAYERS[name] == f'{ph.DOCROOT}/{name}'
    same = 'hips_release_date = 2026-09-15T20:15Z\n'
    assert not ph.needs_publish(same, same)


def test_an_unknown_layer_name_is_an_error_not_a_silent_no_op(capsys):
    with pytest.raises(SystemExit):
        ph.main(['--layer', 'jwst_gc_treasury_typo'])
    assert 'unknown layer' in capsys.readouterr().err


# --- tile counting ----------------------------------------------------------

def test_only_tile_files_are_counted():
    tree = [('/r', ['Norder3'], ['properties', 'index.html']),
            ('/r/Norder3', [], ['Npix1.png', 'Npix2.png', 'Moc.fits'])]
    # Moc.fits counts as a tile file by extension; the point of the count is a
    # like-for-like comparison of the same walker over source and destination,
    # so any consistent rule works.
    assert ph.count_tiles(lambda root: iter(tree), '/r') == 3
    assert ph.count_tiles(lambda root: iter([('/r', [], [])]), '/r') == 0


def test_a_layer_mid_rebuild_is_refused_rather_than_shipped_partial():
    """A coadd being rebuilt has no `properties` until the build finishes, and
    the tree on disk at that moment is a strict subset of the right one.

    This is not hypothetical: a manual --coadd raced the hourly cron on
    2026-09-15 and left jwst_gc_treasury_hips at 2,007 of 11,426 tiles with a
    zero exit status. `needs_publish` says yes (unknown means yes, so a layer
    never silently stops updating), and `verify` is what stops it.
    """
    assert ph.needs_publish(None, 'hips_release_date = 2026-09-15T12:21Z\n')
    assert ph.verify(None, True, 8535, 8535) == 'no readable properties'
    # and a tree that grew under the rsync is caught by the count, not waved
    # through because rsync exited 0
    assert ph.verify('hips_release_date = 2026-09-15T20:12Z\n', True,
                     2007, 11426) == 'tile count 2007 != source 11426'


def test_a_source_without_properties_is_refused_before_staging_or_locking(
        tmp_path, monkeypatch, capsys):
    """`verify` refuses such a tree every time, so staging it is pure cost.

    On 2026-09-27 a wall-killed rebuild left the star-subtracted vminmax coadd
    with no `properties`.  Each publish run then seeded and rsynced the partial
    tree to the docroot and to starformation, 15+ min per host, only for
    `verify` to throw it away -- holding the build lock the whole time, while
    the hourly build that would have finished the layer found it held and
    exited.  The refusal must still be reported: a skipped layer is rc != 0
    with its reason on stderr, the same as a refused one.
    """
    built = tmp_path / 'aa_layer'
    built.mkdir()
    (built / 'properties').write_text(SAME)
    stranded = tmp_path / 'zz_layer'
    (stranded / 'Norder3').mkdir(parents=True)
    (stranded / 'Norder3' / 'Npix1.png').write_bytes(b'x')
    monkeypatch.setattr(ph, 'LAYERS', {'aa_layer': str(built),
                                       'zz_layer': str(stranded)})
    calls = []
    monkeypatch.setattr(ph, 'publish_local',
                        lambda name, src, dry=False, force=False:
                        calls.append(('local', name)) and 0 or 0)
    monkeypatch.setattr(ph, 'publish_remote',
                        lambda name, src, dry=False, force=False:
                        calls.append(('remote', name)) and 0 or 0)
    locked = []
    real_lock = ph.build_lock

    def spy_lock(src, what, **kw):
        locked.append(what)
        return real_lock(src, what, **kw)

    monkeypatch.setattr(ph, 'build_lock', spy_lock)
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))

    # --force bypasses the date gate only; it cannot make this tree publishable
    for argv in ([], ['--force']):
        calls.clear()
        locked.clear()
        rc = ph.main(argv)
        assert rc != 0, 'a refused layer is reported, not called a success'
        assert calls == [('local', 'aa_layer'), ('remote', 'aa_layer')], calls
        assert locked == ['publishing aa_layer'], locked
        err = capsys.readouterr().err
        assert 'zz_layer: source has no readable properties' in err
        assert 'not staged' in err


@pytest.mark.parametrize('where', ['docroot', 'remote'])
def test_a_failed_transfer_says_so_and_leaves_no_staging(where, tmp_path,
                                                         capsys, monkeypatch):
    """A publish that moved no bytes must not look like one with nothing to do.

    Measured on 2026-09-15: an rsync of 11,430 tiles was killed by a caller's
    `timeout`, and the run printed only its docroot line and exited 0.
    starformation stayed eight hours behind with a 1.2 GB partial `.new` beside
    the live layer, and the only way to notice was to fetch the served
    properties by hand.

    Both call sites, because the docroot one is not the milder case: its
    staging path is `dst + '.new'` INSIDE the directory the host serves, so a
    killed rsync leaves a partial pyramid next to the live layer on the machine
    publishing it.
    """
    src = tmp_path / 'src'
    (src / 'Norder3').mkdir(parents=True)
    (src / 'properties').write_text('hips_release_date = 2026-09-15T20:12Z\n')
    (src / 'Norder3' / 'Npix1.png').write_bytes(b'x')

    def fake_run(cmd, dry=False):
        return 124 if cmd[0] == 'rsync' else 0        # 124 = timeout's rc

    monkeypatch.setattr(ph, '_run', fake_run)
    removed = []
    monkeypatch.setattr(ph.subprocess, 'call', lambda cmd: removed.append(cmd) or 0)

    if where == 'remote':
        monkeypatch.setattr(ph, '_read_remote', lambda *a: None)
        rc = ph.publish_remote('zz_layer', str(src), host='zz_host',
                               web_dir='/zz')
        stage = '/zz/zz_layer.new'
    else:
        monkeypatch.setattr(ph, 'DOCROOT', str(tmp_path / 'docroot'))
        monkeypatch.setattr(ph, '_read_local', lambda path: (
            None if 'docroot' in path else (src / 'properties').read_text()))
        rc = ph.publish_local('zz_layer', str(src))
        stage = str(tmp_path / 'docroot' / 'zz_layer.new')

    assert rc == 124
    err = capsys.readouterr().err
    assert 'TRANSFER FAILED' in err and 'rc=124' in err
    assert 'live layer untouched' in err
    # the partial staging tree is removed rather than left to be mistaken for
    # progress by the next person who looks
    assert any(stage in ' '.join(c) and 'rm' in ' '.join(c)
               for c in removed), removed
    # and nothing was swapped
    assert not any('mv ' in ' '.join(c) for c in removed), removed


@pytest.mark.parametrize('where', ['docroot', 'remote'])
def test_a_pre_clean_failure_is_named_as_itself(where, tmp_path, capsys,
                                                monkeypatch):
    """`rc = _run(rm) or _run(rsync)` called a failed pre-clean a failed
    TRANSFER. The two want different words -- one says the destination could
    not be cleared, the other that the bytes did not arrive -- and someone
    debugging the first while being told the second loses real time.

    Asserted behaviourally. The version of this test that read
    `inspect.getsource` and checked two literal forms were absent passed
    happily on a recombination that kept the phrase in a comment and moved the
    `or` to the next line: it caught the edit it was written against rather
    than the behaviour. What the source could not express is the last
    assertion here -- that the transfer never ran at all.
    """
    src = tmp_path / 'src'
    (src / 'Norder3').mkdir(parents=True)
    (src / 'properties').write_text('hips_release_date = 2026-09-15T20:12Z\n')
    (src / 'Norder3' / 'Npix1.png').write_bytes(b'x')

    ran = []

    def fake_run(cmd, dry=False):
        ran.append(cmd)
        return 1 if ('rm' in cmd[0] or 'rm -rf' in ' '.join(cmd)) else 0

    monkeypatch.setattr(ph, '_run', fake_run)
    monkeypatch.setattr(ph.subprocess, 'call', lambda cmd: 0)

    if where == 'remote':
        monkeypatch.setattr(ph, '_read_remote', lambda *a: None)
        rc = ph.publish_remote('zz_layer', str(src), host='zz_host',
                               web_dir='/zz')
    else:
        monkeypatch.setattr(ph, 'DOCROOT', str(tmp_path / 'docroot'))
        monkeypatch.setattr(ph, '_read_local', lambda path: (
            None if 'docroot' in path else (src / 'properties').read_text()))
        rc = ph.publish_local('zz_layer', str(src))

    assert rc == 1
    err = capsys.readouterr().err
    assert 'could not clear the staging path' in err
    assert 'TRANSFER FAILED' not in err
    # the thing the source-reading version could not say
    assert not any(c[0] == 'rsync' for c in ran), ran

# --- --force: fresh content under a stale date -------------------------------

SAME = 'hips_release_date = 2026-09-15T04:19Z\n'


def test_the_date_gate_skips_an_unchanged_date_by_default():
    """What keeps the hourly path from re-copying 10,000 tiles for nothing."""
    from scripts.monitoring import publish_hips_layers as P
    assert P.needs_publish(SAME, SAME) is False


def test_force_publishes_anyway():
    """The date is the BUILDER's claim about itself, and a builder can rewrite
    every tile without advancing it. On 2026-09-15 the MIRI treasury coadd was
    rebuilt with the corrected AVM in all 34 fields and kept the 04:19 date
    already published, so the corrected layer was unpublishable by its own
    publisher."""
    from scripts.monitoring import publish_hips_layers as P
    assert P.needs_publish(SAME, SAME, force=True) is True


def test_force_does_not_change_the_normal_newer_case():
    from scripts.monitoring import publish_hips_layers as P
    newer = 'hips_release_date = 2026-09-15T06:00Z\n'
    assert P.needs_publish(newer, SAME) is True
    assert P.needs_publish(newer, SAME, force=True) is True


def test_force_reaches_both_destinations(tmp_path, monkeypatch):
    """Publishing one host and not the other is the split the tool exists to
    prevent; a flag that only reached one would reintroduce it.

    Driven through `main()` with both publishers stubbed, rather than by
    matching source text. The string this used to assert --
    `'force=args.force) or rc'` -- is satisfied by the LOCAL call site on its
    own, so deleting `force` from the remote call left the suite green while
    shipping a `--force` that republishes data.rc and silently skips
    starformation: the exact split named above.
    """
    layer = tmp_path / 'zz_layer'
    layer.mkdir()
    (layer / 'properties').write_text(SAME)
    monkeypatch.setattr(ph, 'LAYERS', {'zz_layer': str(layer)})
    seen = {}
    monkeypatch.setattr(ph, 'publish_local',
                        lambda name, src, dry=False, force=False:
                        seen.setdefault('local', force) and 0 or 0)
    monkeypatch.setattr(ph, 'publish_remote',
                        lambda name, src, dry=False, force=False:
                        seen.setdefault('remote', force) and 0 or 0)

    assert ph.main(['--layer', 'zz_layer', '--force']) == 0
    assert seen == {'local': True, 'remote': True}, seen

    seen.clear()
    assert ph.main(['--layer', 'zz_layer']) == 0
    assert seen == {'local': False, 'remote': False}, seen


def test_force_still_verifies_before_swapping():
    """It bypasses the DATE gate, not the staging and verification -- a forced
    publish of a half-written tree must still refuse."""
    import inspect
    from scripts.monitoring import publish_hips_layers as P
    for fn in (P.publish_local, P.publish_remote):
        body = inspect.getsource(fn)
        assert 'verify(' in body, fn.__name__
        assert '.new' in body, fn.__name__


# ---- the build lock ----
def test_only_the_layers_the_hourly_job_builds_are_guarded():
    """Claiming the lock for a CMZ overview coadd would block the treasury
    rebuild while protecting nothing: those are rebuilt in the docroot by a
    different script that does not take this lock."""
    assert ph.lock_path(ph.LAYERS['jwst_gc_treasury_vminmax_hips']) == \
        f'{ph.BUILD_ROOT}/.auto.lock'
    assert ph.lock_path(ph.LAYERS['jwst_nir_hips']) is None
    # the residual coadds are written by the same hourly job
    for name in ('jwst_gc_treasury_residual_vminmax_hips',
                 'jwst_gc_treasury_residual_log_hips',
                 'jwst_gc_treasury_residual_bgmatch_hips',
                 'jwst_gc_treasury_miri_residual_hips',
                 'jwst_gc_treasury_f212n_residual_hips',
                 'jwst_gc_treasury_f480m_residual_hips'):
        assert ph.lock_path(ph.LAYERS[name]) == \
            f'{ph.BUILD_ROOT}/.auto.lock', name


def test_a_publish_waits_for_a_held_lock_and_then_takes_it(tmp_path,
                                                           monkeypatch):
    """The lock is what stops an rsync reading a tree being rewritten: on
    2026-09-16 a 12,707-tile transfer died with `Stale file handle` partway
    through because the cron replaced the files underneath it."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    src = str(tmp_path / 'zz_layer')
    lock = tmp_path / '.auto.lock'
    lock.write_text('999999 2026-09-16T08:35:03 rebuilding\n')

    slept = []

    def fake_sleep(sec):
        slept.append(sec)
        lock.unlink()                      # the builder finishes while we wait

    monkeypatch.setattr(ph.time, 'sleep', fake_sleep)
    with ph.build_lock(src, 'publishing zz_layer', poll=5) as held:
        assert held
        assert lock.exists(), 'the lock must be HELD during the copy'
        holder = lock.read_text().split()
        assert holder[0] == str(os.getpid())
    assert slept == [5]
    assert not lock.exists(), 'released in a finally, or the schedule starves'


def test_the_lock_is_released_even_when_the_publish_raises(tmp_path,
                                                           monkeypatch):
    """The other half of this lock's history is runs that left the file behind."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    with pytest.raises(RuntimeError):
        with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing'):
            assert lock.exists()
            raise RuntimeError('rsync blew up')
    assert not lock.exists()


def test_no_wait_skips_a_layer_being_rebuilt_rather_than_blocking(tmp_path,
                                                                  monkeypatch,
                                                                  capsys):
    """Skipping is reported, not silent: a publish that quietly does nothing is
    the failure mode this tool has hit four times."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    (tmp_path / '.auto.lock').write_text('999999 2026-09-16T08:35:03 rebuild\n')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz', wait_s=0) as held:
        assert held is False
    err = capsys.readouterr().err
    assert 'skipping' in err


def test_a_stale_lock_is_taken_over_at_the_builders_own_threshold(tmp_path,
                                                                  monkeypatch):
    """Matches `gc_treasury_rgb_images.coadd_lock`: a shorter threshold here
    would let the publisher steal the lock from a rebuild that is merely slow,
    which is the race the lock exists to prevent, wearing the other hat."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    lock.write_text('999999 old\n')
    os.utime(lock, (0, ph.time.time() - ph.LOCK_STALE_S - 60))
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing') as held:
        assert held
    assert ph.LOCK_STALE_S == 10 * 3600


def test_the_age_threshold_outlasts_the_builder_wall_and_can_be_overridden(
        monkeypatch):
    """The builder job's wall is 8 h; a 6 h threshold took the lock from a live
    build (#953).  The env override is read at import."""
    assert ph.LOCK_STALE_S > 8 * 3600
    monkeypatch.setenv('HIPS_LOCK_STALE_S', '7200')
    spec = importlib.util.spec_from_file_location('ph_env', _MOD)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.LOCK_STALE_S == 7200


def test_an_old_format_lock_aged_3h_is_not_taken(tmp_path, monkeypatch):
    """Changeover: an old builder neither heartbeats nor writes `job=`, so
    the age rule is all there is and 3 h is inside it."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    lock.write_text('999999 old\n')
    os.utime(lock, (0, ph.time.time() - 3 * 3600))
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing',
                       wait_s=0) as held:
        assert held is False
    assert lock.read_text() == '999999 old\n'


def test_holder_job_id_parses_new_and_old_lock_lines():
    assert ph.holder_job_id('123 2026-11-13T05:00:00 auto rebuild job=45045170\n') \
        == '45045170'
    assert ph.holder_job_id('999999 old\n') is None
    assert ph.holder_job_id('123 2026-11-13T05:00:00 hijob=77\n') is None


def _old_lock(tmp_path, monkeypatch, age_s, line):
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    lock.write_text(line)
    os.utime(lock, (0, ph.time.time() - age_s))
    return lock


def test_a_listed_job_keeps_a_lock_older_than_the_age_threshold(tmp_path,
                                                                monkeypatch):
    monkeypatch.setattr(ph, 'LOCK_STALE_S', 2 * 3600)
    lock = _old_lock(tmp_path, monkeypatch, 5 * 3600,
                     '1 2026-11-13T05:00:00 auto job=4242\n')
    monkeypatch.setattr(ph, 'job_liveness', lambda j: 'alive')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing',
                       wait_s=0) as held:
        assert held is False
    assert lock.exists()


def test_a_listed_job_does_not_keep_a_lock_past_the_cap(tmp_path, monkeypatch):
    """A hung node keeps its job listed; the cap bounds that."""
    _old_lock(tmp_path, monkeypatch, ph.LOCK_JOB_ALIVE_MAX_S + 3600,
              '1 2026-11-13T05:00:00 auto job=4242\n')
    monkeypatch.setattr(ph, 'job_liveness', lambda j: 'alive')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing') as held:
        assert held


def test_an_old_lock_whose_job_is_gone_is_taken(tmp_path, monkeypatch):
    _old_lock(tmp_path, monkeypatch, ph.LOCK_STALE_S - 3600,
              '1 2026-11-13T05:00:00 auto job=4242\n')
    monkeypatch.setattr(ph, 'job_liveness', lambda j: 'gone')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing') as held:
        assert held


def test_a_young_lock_whose_job_is_gone_is_released_after_the_grace(
        tmp_path, monkeypatch):
    """A builder killed at its wall leaves a lock that is younger than the
    age threshold; the job test recovers it without lowering that threshold."""
    monkeypatch.setattr(ph, 'job_liveness', lambda j: 'gone')
    lock = _old_lock(tmp_path, monkeypatch, 120,
                     '1 2026-11-13T05:00:00 auto job=4242\n')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing',
                       wait_s=0) as held:
        assert held is False, 'inside the grace the lock is still respected'
    os.utime(lock, (0, ph.time.time() - ph.LOCK_JOB_GONE_GRACE_S - 60))
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing') as held:
        assert held


def test_an_unknown_job_state_falls_back_to_the_age_rule(tmp_path,
                                                         monkeypatch):
    monkeypatch.setattr(ph, 'job_liveness', lambda j: 'unknown')
    lock = _old_lock(tmp_path, monkeypatch, 3600,
                     '1 2026-11-13T05:00:00 auto job=4242\n')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing',
                       wait_s=0) as held:
        assert held is False
    os.utime(lock, (0, ph.time.time() - ph.LOCK_STALE_S - 60))
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing') as held:
        assert held


def _fake_squeue(monkeypatch, result=None, exc=None):
    def run(cmd, **kw):
        assert cmd[0] == 'squeue' and 'timeout' in kw
        if exc is not None:
            raise exc
        return result
    monkeypatch.setattr(ph.subprocess, 'run', run)


def _cp(rc=0, out='', err=''):
    return ph.subprocess.CompletedProcess(['squeue'], rc, out, err)


@pytest.mark.parametrize('state', ['RUNNING', 'COMPLETING', 'CONFIGURING',
                                   'SUSPENDED', 'RESIZING', 'SIGNALING',
                                   'STAGE_OUT'])
def test_job_liveness_reads_a_live_state(monkeypatch, state):
    _fake_squeue(monkeypatch, _cp(0, state + '\n'))
    assert ph.job_liveness('1') == 'alive'


@pytest.mark.parametrize('result', [
    _cp(0, ''),
    _cp(0, 'TIMEOUT\n'),
    _cp(1, '', 'slurm_load_jobs error: Invalid job id specified\n'),
])
def test_job_liveness_reads_a_gone_job(monkeypatch, result):
    _fake_squeue(monkeypatch, result)
    assert ph.job_liveness('1') == 'gone'


@pytest.mark.parametrize('kw', [
    {'exc': FileNotFoundError('squeue')},
    {'exc': ph.subprocess.TimeoutExpired('squeue', 30)},
    {'result': _cp(1, '', 'slurm_load_jobs error: Unable to contact '
                          'slurm controller')},
    {'result': _cp(0, 'WEIRD_STATE\n')},
])
def test_job_liveness_is_unknown_when_squeue_cannot_say(monkeypatch, capsys,
                                                        kw):
    """A timeout or an unreachable controller must not release a lock."""
    _fake_squeue(monkeypatch, **kw)
    assert ph.job_liveness('1') == 'unknown'


# --- a queued job is not the holder; scrontab reuses one job id (#1534) ------
#
# 2027-01-01: publisher run 55412623 (scrontab) was killed at its wall holding
# the lock.  Between runs scrontab lists the SAME id as `PENDING (BeginTime)`,
# which counted as alive, so the lock held for the 10 h cap, and the next run
# (same id, now RUNNING) waited on a lock that no live process held.

_SCRON_LOCK = '{pid} 2027-01-01T22:07:43 publishing zz job={job}\n'


def _dead_pid():
    """The pid of a process that has run and been reaped."""
    import subprocess
    import sys
    child = subprocess.Popen([sys.executable, '-c', 'pass'])
    child.wait()
    with pytest.raises(ProcessLookupError):
        os.kill(child.pid, 0)
    return child.pid


@pytest.mark.parametrize('state', ['PENDING', 'REQUEUED', 'REQUEUE_HOLD',
                                   'REQUEUE_FED'])
def test_job_liveness_a_queued_job_is_not_the_holder(monkeypatch, state):
    """A process that wrote the lock is executing; a job that is only queued
    cannot be it."""
    _fake_squeue(monkeypatch, _cp(0, state + '\n'))
    assert ph.job_liveness('1') == 'gone'


def test_job_liveness_a_running_task_keeps_the_job_alive(monkeypatch):
    """`squeue -j <array id>` lists every task; one running task is a holder."""
    _fake_squeue(monkeypatch, _cp(0, 'PENDING\nRUNNING\n'))
    assert ph.job_liveness('1') == 'alive'


@pytest.mark.parametrize('state', ['PENDING', 'REQUEUED'])
def test_a_lock_held_by_a_queued_job_is_stale_after_the_grace(
        tmp_path, monkeypatch, state):
    """The 2027-01-01 lock: the killed run's id is listed again, PENDING."""
    monkeypatch.setenv('SLURM_JOB_ID', '999001')      # some OTHER job
    _fake_squeue(monkeypatch, _cp(0, state + '\n'))
    text = _SCRON_LOCK.format(pid=_dead_pid(), job=55412623)
    lock = _old_lock(tmp_path, monkeypatch, 3600, text)
    stale, why = ph.lock_staleness(str(lock), 3600, text)
    assert stale and '55412623' in why
    stale, why = ph.lock_staleness(str(lock), ph.LOCK_JOB_GONE_GRACE_S - 60,
                                   text)
    assert not stale, 'inside the grace the lock is still respected'
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing',
                       wait_s=0) as held:
        assert held, 'a PENDING job kept the lock of a run that was killed'


def test_a_lock_held_by_a_running_job_is_not_stale(tmp_path, monkeypatch):
    monkeypatch.setenv('SLURM_JOB_ID', '999001')
    _fake_squeue(monkeypatch, _cp(0, 'RUNNING\n'))
    text = _SCRON_LOCK.format(pid=_dead_pid(), job=55412623)
    lock = _old_lock(tmp_path, monkeypatch, 3600, text)
    assert not ph.lock_staleness(str(lock), 3600, text)[0]
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing',
                       wait_s=0) as held:
        assert held is False
    assert lock.read_text() == text


def test_our_own_job_id_with_a_dead_holder_is_left_over(tmp_path, monkeypatch):
    """The next scrontab run carries the killed run's id, and `squeue` lists
    it RUNNING -- because it is this process.  The dead pid says the lock is
    an earlier run's."""
    monkeypatch.setenv('SLURM_JOB_ID', '55412623')
    _fake_squeue(monkeypatch, _cp(0, 'RUNNING\n'))
    text = _SCRON_LOCK.format(pid=_dead_pid(), job=55412623)
    lock = _old_lock(tmp_path, monkeypatch, 3600, text)
    stale, why = ph.lock_staleness(str(lock), 3600, text)
    assert stale and 'earlier run' in why and '55412623' in why
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz',
                       wait_s=0) as held:
        assert held
        assert lock.read_text().split()[0] == str(os.getpid())
    assert not lock.exists()


def test_our_own_job_id_inside_the_grace_is_still_respected(tmp_path,
                                                            monkeypatch):
    monkeypatch.setenv('SLURM_JOB_ID', '55412623')
    _fake_squeue(monkeypatch, _cp(0, 'RUNNING\n'))
    text = _SCRON_LOCK.format(pid=_dead_pid(), job=55412623)
    lock = _old_lock(tmp_path, monkeypatch, 60, text)
    assert not ph.lock_staleness(str(lock), 60, text)[0]


@pytest.mark.parametrize('listing', ['RUNNING\n', ''])
def test_our_own_job_id_with_a_live_holder_is_alive(tmp_path, monkeypatch,
                                                    listing):
    """The holder is a process of this job on this host: a live process is
    positive evidence, whatever `squeue` says at that moment."""
    monkeypatch.setenv('SLURM_JOB_ID', '55412623')
    _fake_squeue(monkeypatch, _cp(0, listing))
    text = _SCRON_LOCK.format(pid=os.getpid(), job=55412623)
    lock = _old_lock(tmp_path, monkeypatch, 3600, text)
    stale, why = ph.lock_staleness(str(lock), 3600, text)
    assert not stale and 'alive' in why
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing',
                       wait_s=0) as held:
        assert held is False
    assert lock.read_text() == text


def test_another_job_id_with_a_dead_pid_is_still_alive(tmp_path, monkeypatch):
    """Other jobs run on other nodes, so their pid means nothing here: the
    pid check applies to our own job id only."""
    monkeypatch.setenv('SLURM_JOB_ID', '999001')
    _fake_squeue(monkeypatch, _cp(0, 'RUNNING\n'))
    text = _SCRON_LOCK.format(pid=_dead_pid(), job=55412623)
    lock = _old_lock(tmp_path, monkeypatch, 3600, text)
    stale, why = ph.lock_staleness(str(lock), 3600, text)
    assert not stale and 'alive' in why


@pytest.mark.parametrize('line', [
    'garbage 2027-01-01T22:07:43 publishing zz job=55412623\n',
    '0 2027-01-01T22:07:43 publishing zz job=55412623\n',     # kill(0, 0)
    '-1 2027-01-01T22:07:43 publishing zz job=55412623\n',
])
def test_our_own_job_id_without_a_usable_pid_is_judged_by_squeue(
        tmp_path, monkeypatch, line):
    """No pid to ask about: the pid check has nothing to say, and the verdict
    comes from `squeue`.  RUNNING keeps the lock; a queued listing releases
    it."""
    monkeypatch.setenv('SLURM_JOB_ID', '55412623')
    assert ph.own_job_holder_state('55412623', line) is None
    asked = []

    def squeue(listing):
        def run(cmd, **kw):
            asked.append(cmd)
            return _cp(0, listing)
        monkeypatch.setattr(ph.subprocess, 'run', run)

    squeue('RUNNING\n')
    stale, why = ph.lock_staleness('unused', 3600, line)
    assert not stale and 'alive' in why
    assert [c[3] for c in asked] == ['55412623'], 'squeue was not asked'
    squeue('PENDING\n')
    stale, why = ph.lock_staleness('unused', 3600, line)
    assert stale and 'left the queue' in why
    assert len(asked) == 2


def test_the_holder_pid_is_read_from_the_start_of_the_line_only():
    """`job=55412623` is a number followed by whitespace at the end of the
    line; a search rather than a match would read it as the pid."""
    assert ph.holder_pid('garbage job=55412623\n') is None
    assert ph.holder_pid('garbage 2027-01-01T22:07:43 publishing zz '
                         'job=55412623\n') is None
    assert ph.holder_pid('  4084882 2027-01-01T22:07:43 zz job=1\n') == 4084882


def test_outside_slurm_no_job_id_is_ours(tmp_path, monkeypatch):
    monkeypatch.delenv('SLURM_JOB_ID', raising=False)
    _fake_squeue(monkeypatch, _cp(0, 'RUNNING\n'))
    text = _SCRON_LOCK.format(pid=_dead_pid(), job=55412623)
    lock = _old_lock(tmp_path, monkeypatch, 3600, text)
    assert not ph.lock_staleness(str(lock), 3600, text)[0]


def test_pid_is_running_reads_kill_zero(monkeypatch):
    assert ph.pid_is_running(os.getpid()) is True
    assert ph.pid_is_running(_dead_pid()) is False
    assert ph.pid_is_running(None) is None
    assert ph.pid_is_running(0) is None        # kill(0, 0) is the whole group
    assert ph.pid_is_running(-1) is None
    assert ph.pid_is_running(10 ** 30) is None

    def denied(pid, sig):
        raise PermissionError(1, 'Operation not permitted')

    monkeypatch.setattr(ph.os, 'kill', denied)
    assert ph.pid_is_running(4242) is True, 'it exists; it is someone else\'s'


def test_holder_pid_reads_the_first_field():
    assert ph.holder_pid('4084882 2027-01-01T22:07:43 publishing zz '
                         'job=55412623\n') == 4084882
    assert ph.holder_pid('999999 old\n') == 999999
    assert ph.holder_pid('') is None
    assert ph.holder_pid(None) is None
    assert ph.holder_pid('not-a-pid x\n') is None


def test_the_lock_line_carries_the_slurm_job_id(tmp_path, monkeypatch):
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    monkeypatch.setenv('SLURM_JOB_ID', '45045170')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert held
        line = lock.read_text().split()
        assert line[0] == str(os.getpid())
        assert line[-1] == 'job=45045170'
        assert ph.holder_job_id(lock.read_text()) == '45045170'
    monkeypatch.delenv('SLURM_JOB_ID')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert 'job=' not in lock.read_text()


def _mtime_advances(lock, start):
    import time
    for _ in range(200):
        if lock.stat().st_mtime > start:
            return True
        time.sleep(0.02)
    return False


def test_the_lock_is_touched_while_held_and_the_thread_stops(tmp_path,
                                                             monkeypatch):
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    monkeypatch.setattr(ph, 'HEARTBEAT_S', 0.05)
    lock = tmp_path / '.auto.lock'
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing') as held:
        assert held
        os.utime(lock, (0, 0))
        assert _mtime_advances(lock, 0), 'the heartbeat must refresh the mtime'
    assert not lock.exists()
    assert not [t for t in ph.threading.enumerate()
                if t.name == 'build-lock-heartbeat']


def test_the_heartbeat_stops_when_the_body_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    monkeypatch.setattr(ph, 'HEARTBEAT_S', 0.05)
    with pytest.raises(RuntimeError):
        with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing'):
            raise RuntimeError('rsync blew up')
    assert not [t for t in ph.threading.enumerate()
                if t.name == 'build-lock-heartbeat']
    assert not (tmp_path / '.auto.lock').exists()


def test_the_lock_claim_is_exclusive(tmp_path, monkeypatch, capsys):
    """`O_CREAT|O_EXCL`, not `O_CREAT`. The wait loop cannot cover a lock that
    appears between the last look and the claim, so exclusivity is what closes
    that window -- and it is the property the commit message leads with while
    nothing held it. The builder pinned the same thing on its side
    (jwst_scripts#19); the copy brought the code and not the test.

    Asserting the holder's bytes SURVIVE is what separates "raised and skipped"
    from "raised and clobbered": a non-exclusive claim truncates the file, so
    the other side's pid is gone even though both processes think they hold it.
    """
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    holder = '999999 2026-09-17T05:00:00 rebuilding o139\n'

    real_sleep = ph.time.sleep

    def appear(sec):
        # the builder claims it while we are waiting our turn
        lock.write_text(holder)
        real_sleep(0)

    # first look: free. then it appears, and the claim must lose.
    monkeypatch.setattr(ph.time, 'sleep', appear)
    original_open = ph.os.open
    state = {'n': 0}

    def racing_open(path, flags, mode=0o777):
        if state['n'] == 0:
            state['n'] = 1
            lock.write_text(holder)        # appears between look and claim
        return original_open(path, flags, mode)

    monkeypatch.setattr(ph.os, 'open', racing_open)
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert held is False, 'a taken lock must not be claimed twice'
    assert lock.read_text() == holder, 'the holder was clobbered'
    assert 'taken while we waited' in capsys.readouterr().err


# ---- the lock is only ever removed by the run that holds it (#953) ----
#
# Judging a held lock calls `squeue` (up to 30 s).  A builder job that starts
# inside that call claims the lock; the publisher then removed the file it had
# judged, which by then held the builder's fresh claim, and after the publisher
# released no lock stood while the builder was still writing.  A second
# builder could then claim it: two builders on one tree.

_OLD_HOLDER = '1 2026-12-31T04:00:00 --auto job=5\n'
_BUILDER = '4242 2026-12-31T13:00:00 --auto job=77\n'


def _claim_during_judging(lock, monkeypatch):
    """Job 5 is gone, and while the publisher asks `squeue` about it a new
    builder (job 77, running) claims the lock."""
    def fake(job_id):
        if str(job_id) == '5':
            lock.write_text(_BUILDER)
            return 'gone'
        return 'alive'
    monkeypatch.setattr(ph, 'job_liveness', fake)


@pytest.mark.parametrize('expected, written, result', [
    ('a\n', 'a\n', 'removed'),
    ('a\n', 'b\n', 'changed'),
    (None, 'b\n', 'changed'),
    ('a\n', None, 'gone'),
    (None, None, 'gone'),
])
def test_remove_lock_if_unchanged(tmp_path, expected, written, result):
    lock = tmp_path / '.auto.lock'
    if written is not None:
        lock.write_text(written)
    assert ph.remove_lock_if_unchanged(str(lock), expected) == result
    assert lock.exists() == (result == 'changed')


def test_a_builder_lock_claimed_while_the_old_one_is_judged_survives(
        tmp_path, monkeypatch, capsys):
    """The publisher's `os.remove` after `lock_staleness` deleted this claim.

    The old lock IS stale (its job is gone); the file the publisher would
    remove is no longer that lock.  It must judge the new holder instead, and
    here that holder is running, so the layer is skipped and the lock is kept.
    """
    lock = _old_lock(tmp_path, monkeypatch, 3 * 3600, _OLD_HOLDER)
    _claim_during_judging(lock, monkeypatch)
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz',
                       wait_s=0) as held:
        assert held is False, 'the new builder holds the lock'
        assert lock.read_text() == _BUILDER
    assert lock.read_text() == _BUILDER, 'release must not take it either'
    assert 'changed while it was being judged' in capsys.readouterr().err


def test_a_lock_replaced_while_judged_is_rejudged_and_can_then_be_taken(
        tmp_path, monkeypatch):
    """Re-judging is not just refusing: if the new holder is itself stale the
    publisher takes it, and the claim in the file is the publisher's own."""
    lock = _old_lock(tmp_path, monkeypatch, 3 * 3600, _OLD_HOLDER)
    state = {'n': 0}

    def fake(job_id):
        state['n'] += 1
        if state['n'] == 1:
            lock.write_text(_BUILDER)
            os.utime(lock, (0, ph.time.time() - 3 * 3600))
        return 'gone'                      # both holders' jobs have left

    monkeypatch.setattr(ph, 'job_liveness', fake)
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert held
        assert state['n'] == 2, 'the replacement was judged on its own'
        assert lock.read_text().split()[0] == str(os.getpid())


def test_the_lock_text_is_read_before_its_age(tmp_path, monkeypatch):
    """A builder that replaces the lock between the two reads must leave a
    YOUNG age with the old text, not the old age with the new text: a fresh
    lock must never be judged on a stale lock's age."""
    lock = _old_lock(tmp_path, monkeypatch, 11 * 3600,
                     '1 2026-12-31T04:00:00 --auto\n')     # no job: age rule
    fresh = '4242 2026-12-31T13:00:00 --auto\n'
    real = ph.os.path.getmtime
    done = []

    def getmtime(p):
        mtime = real(p)
        if str(p) == str(lock) and not done:
            done.append(1)
            lock.write_text(fresh)         # claimed right after the mtime read
        return mtime

    monkeypatch.setattr(ph.os.path, 'getmtime', getmtime)
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz',
                       wait_s=0) as held:
        assert held is False
    assert lock.read_text() == fresh


def test_a_lock_released_between_the_look_and_its_age_is_not_a_crash(
        tmp_path, monkeypatch):
    """The builder finishing in the microseconds between `exists` and the
    mtime read raised FileNotFoundError out of the publish."""
    lock = _old_lock(tmp_path, monkeypatch, 60, _BUILDER)
    real = ph.os.path.getmtime
    done = []

    def getmtime(p):
        if str(p) == str(lock) and not done:
            done.append(1)
            lock.unlink()
        return real(p)

    monkeypatch.setattr(ph.os.path, 'getmtime', getmtime)
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert held


def test_the_verdict_is_about_the_text_it_was_given_not_the_file(
        tmp_path, monkeypatch):
    """`build_lock` compares the text it read before removing, so the verdict
    has to be about that text; a re-read in `lock_staleness` could judge a
    different lock than the one that is then removed."""
    lock = tmp_path / '.auto.lock'
    lock.write_text('1 2026-12-31T04:00:00 --auto job=9\n')
    asked = []
    monkeypatch.setattr(ph, 'job_liveness',
                        lambda j: asked.append(j) or 'alive')
    ph.lock_staleness(str(lock), 60, '1 2026-12-31T04:00:00 --auto job=5\n')
    ph.lock_staleness(str(lock), 60, None)         # unreadable: age rule only
    ph.lock_staleness(str(lock), 60)               # no text given: read it
    assert asked == ['5', '9']


def test_a_stale_lock_nobody_replaced_is_still_taken_and_replaced_by_ours(
        tmp_path, monkeypatch):
    lock = _old_lock(tmp_path, monkeypatch, 3 * 3600, _OLD_HOLDER)
    monkeypatch.setattr(ph, 'job_liveness', lambda j: 'gone')
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert held
        text = lock.read_text()
        assert text != _OLD_HOLDER
        assert text.split()[0] == str(os.getpid())
    assert not lock.exists()


def test_release_leaves_a_lock_another_run_holds(tmp_path, monkeypatch,
                                                 capsys):
    """Whatever took the lock from the publisher mid-publish -- an operator,
    a builder past a wrong verdict -- must keep it: removing it leaves no lock
    while that run is still writing."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert held
        lock.unlink()
        lock.write_text(_BUILDER)
    assert lock.read_text() == _BUILDER
    err = capsys.readouterr().err
    assert 'not releasing' in err and 'job 77' in err


def test_release_leaves_the_lock_when_the_body_raises_too(tmp_path,
                                                          monkeypatch):
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    with pytest.raises(RuntimeError, match='rsync blew up'):
        with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz'):
            lock.unlink()
            lock.write_text(_BUILDER)
            raise RuntimeError('rsync blew up')
    assert lock.read_text() == _BUILDER


def test_release_when_the_lock_is_already_gone_says_so(tmp_path, monkeypatch,
                                                      capsys):
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert held
        lock.unlink()
    assert not lock.exists()
    assert 'already gone' in capsys.readouterr().err


def test_release_removes_the_publishers_own_lock_after_its_heartbeat(
        tmp_path, monkeypatch):
    """The heartbeat rewrites the mtime and not the content, so the claim
    still matches however many beats there were."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    monkeypatch.setattr(ph, 'HEARTBEAT_S', 0.05)
    monkeypatch.setenv('SLURM_JOB_ID', '45045170')
    lock = tmp_path / '.auto.lock'
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz') as held:
        assert held
        claim = lock.read_text()
        os.utime(lock, (0, 0))
        assert _mtime_advances(lock, 0)
        assert lock.read_text() == claim
    assert not lock.exists()


def test_release_lock_returns_whether_it_removed_ours(tmp_path):
    lock = tmp_path / '.auto.lock'
    claim = ph.claim_lock(str(lock), 'publishing zz')
    assert ph.release_lock(str(lock), claim) is True
    assert not lock.exists()
    lock.write_text(_BUILDER)
    assert ph.release_lock(str(lock), claim) is False
    assert lock.read_text() == _BUILDER


def test_a_layers_wait_is_deducted_from_the_runs_budget(tmp_path, monkeypatch):
    """The wait is one budget for the RUN.

    Per layer it multiplied by the layer count: eight layers at 30 min each is
    a four-hour run, and the cron line serialises with `flock -n`, so every
    hourly fire inside that window did nothing at all.
    """
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    (tmp_path / '.auto.lock').write_text('999999 2026-09-20T18:36:33 --auto\n')
    monkeypatch.setattr(ph.time, 'sleep', lambda sec: None)

    budget = ph.WaitBudget(60)
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz',
                       budget=budget, poll=10) as held:
        assert held is False
    assert budget.remaining == 0, 'the first layer spent the whole budget'


def test_a_later_layer_does_not_get_a_fresh_wait(tmp_path, monkeypatch, capsys):
    """Two layers, one held lock: the second must not restart the clock."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    (tmp_path / '.auto.lock').write_text('999999 2026-09-20T18:36:33 --auto\n')
    slept = []
    monkeypatch.setattr(ph.time, 'sleep', lambda sec: slept.append(sec))
    for name in ('aa_layer', 'zz_layer'):
        monkeypatch.setattr(ph, 'LAYERS', dict(ph.LAYERS))
        ph.LAYERS[name] = str(tmp_path / name)
        os.makedirs(tmp_path / name, exist_ok=True)
        (tmp_path / name / 'properties').write_text(SAME)

    monkeypatch.setattr(ph, 'LOCK_WAIT_S', 120)
    rc = ph.main(['--layer', 'aa_layer', '--layer', 'zz_layer'])

    assert rc != 0, 'a skipped layer is reported, not called a success'
    assert sum(slept) <= 120, f'the run waited {sum(slept)} s on a 120 s budget'
    err = capsys.readouterr().err
    assert err.count('skipping') == 2, 'both layers must be reported skipped'


def test_holding_the_lock_is_not_charged_to_the_budget(tmp_path, monkeypatch):
    """Only time spent waiting for someone ELSE is spent.  Charging the copy
    would make a slow publish shrink the next layer's patience for no reason.
    """
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    budget = ph.WaitBudget(300)
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz',
                       budget=budget) as held:
        assert held
    assert budget.remaining == 300


def test_an_uncontended_run_keeps_its_budget_for_the_layer_that_needs_it(
        tmp_path, monkeypatch):
    """A lock that clears while we wait costs only what it actually cost."""
    monkeypatch.setattr(ph, 'BUILD_ROOT', str(tmp_path))
    lock = tmp_path / '.auto.lock'
    lock.write_text('999999 2026-09-20T18:36:33 --auto\n')
    budget = ph.WaitBudget(600)

    def fake_sleep(sec):
        lock.unlink()                       # the builder finishes while we wait

    monkeypatch.setattr(ph.time, 'sleep', fake_sleep)
    with ph.build_lock(str(tmp_path / 'zz_layer'), 'publishing zz',
                       budget=budget, poll=30) as held:
        assert held
    assert budget.remaining == 570


# --- staging must not need a second copy of the layer ----------------------
#
# 2026-09-22: starformation hit its 200 G quota and all three treasury NIRCam
# layers (~7 GB each) failed with `Disk quota exceeded (122)` while the small
# MIRI ones went through, so the run read as a partial success and the big
# layers stayed days behind the docroot.  Staging as a fresh copy needs room
# for the layer twice; seeding it from the live tree by hardlink needs room
# for the delta.

class _Probe:
    """What the remote verify step reads back: Norder3 present, one tile, the
    source's own properties -- i.e. a staging tree that passes verify()."""
    stdout = 'yes\n1\nhips_release_date = 2026-09-22T10:00Z\n'
    returncode = 0


def _src_layer(tmp_path):
    src = tmp_path / 'src'
    (src / 'Norder3').mkdir(parents=True)
    (src / 'properties').write_text('hips_release_date = 2026-09-22T10:00Z\n')
    (src / 'Norder3' / 'Npix1.png').write_bytes(b'x')
    return src


def _record_runs(monkeypatch):
    runs = []

    def fake_run(cmd, dry=False):
        runs.append(cmd)
        return 0

    monkeypatch.setattr(ph, '_run', fake_run)
    return runs


@pytest.mark.parametrize('where', ['docroot', 'remote'])
def test_staging_is_seeded_from_the_live_layer_by_hardlink(where, tmp_path,
                                                           monkeypatch):
    """A fresh staging copy needs the layer's space twice; cp -al needs none."""
    src = _src_layer(tmp_path)
    runs = _record_runs(monkeypatch)
    monkeypatch.setattr(ph.subprocess, 'call', lambda cmd: 0)
    monkeypatch.setattr(ph.subprocess, 'run', lambda *a, **k: _Probe())

    if where == 'remote':
        monkeypatch.setattr(ph, '_read_remote', lambda *a: None)
        ph.publish_remote('zz_layer', str(src), host='zz_host', web_dir='/zz')
        seed = [c for c in runs if c[0] == 'ssh' and 'cp -al' in c[-1]]
        assert seed, runs
        assert '/zz/zz_layer.new' in seed[0][-1] and '/zz/zz_layer' in seed[0][-1]
        # only when there IS a live layer to seed from
        assert 'if [ -d' in seed[0][-1]
    else:
        docroot = tmp_path / 'docroot'
        live = docroot / 'zz_layer'
        (live / 'Norder3').mkdir(parents=True)
        monkeypatch.setattr(ph, 'DOCROOT', str(docroot))
        monkeypatch.setattr(ph, '_read_local', lambda path: (
            None if 'docroot' in path else (src / 'properties').read_text()))
        ph.publish_local('zz_layer', str(src))
        assert ['cp', '-al', str(live), str(live) + '.new'] in runs, runs


@pytest.mark.parametrize('where', ['docroot', 'remote'])
def test_the_seeded_stage_is_made_equal_to_the_source(where, tmp_path,
                                                      monkeypatch):
    """Seeding without --delete leaves the UNION of old and new.

    A retired tile would survive in the published tree forever, and the tile
    count the verify step gates on would never match the source again.
    """
    src = _src_layer(tmp_path)
    runs = _record_runs(monkeypatch)
    monkeypatch.setattr(ph.subprocess, 'call', lambda cmd: 0)
    monkeypatch.setattr(ph.subprocess, 'run', lambda *a, **k: _Probe())

    if where == 'remote':
        monkeypatch.setattr(ph, '_read_remote', lambda *a: None)
        ph.publish_remote('zz_layer', str(src), host='zz_host', web_dir='/zz')
    else:
        monkeypatch.setattr(ph, 'DOCROOT', str(tmp_path / 'docroot'))
        monkeypatch.setattr(ph, '_read_local', lambda path: (
            None if 'docroot' in path else (src / 'properties').read_text()))
        ph.publish_local('zz_layer', str(src))

    rsyncs = [c for c in runs if c[0] == 'rsync']
    assert rsyncs, runs
    for c in rsyncs:
        assert '--delete' in c, c
        # ...and only ever pointed at a staging path this code created
        assert c[-1].rstrip('/').endswith('.new'), c


@pytest.mark.parametrize('where', ['docroot', 'remote'])
def test_the_hardlinked_live_tiles_are_never_written_through(where, tmp_path,
                                                             monkeypatch):
    """Hardlink seeding shares inodes with the LIVE layer.

    rsync's default is a temp file plus rename, which breaks the link for the
    file it replaces and leaves the live one alone.  --inplace (or --append)
    would write through the shared inode and corrupt the layer being served.
    """
    src = _src_layer(tmp_path)
    runs = _record_runs(monkeypatch)
    monkeypatch.setattr(ph.subprocess, 'call', lambda cmd: 0)
    monkeypatch.setattr(ph.subprocess, 'run', lambda *a, **k: _Probe())

    if where == 'remote':
        monkeypatch.setattr(ph, '_read_remote', lambda *a: None)
        ph.publish_remote('zz_layer', str(src), host='zz_host', web_dir='/zz')
    else:
        monkeypatch.setattr(ph, 'DOCROOT', str(tmp_path / 'docroot'))
        monkeypatch.setattr(ph, '_read_local', lambda path: (
            None if 'docroot' in path else (src / 'properties').read_text()))
        ph.publish_local('zz_layer', str(src))

    for c in (c for c in runs if c[0] == 'rsync'):
        assert '--inplace' not in c and '--append' not in c, c


def test_a_first_publish_has_no_live_layer_to_seed_from(tmp_path, monkeypatch):
    """cp -al of a missing source is an error; the docroot path must not run it."""
    src = _src_layer(tmp_path)
    runs = _record_runs(monkeypatch)
    monkeypatch.setattr(ph.subprocess, 'call', lambda cmd: 0)
    monkeypatch.setattr(ph, 'DOCROOT', str(tmp_path / 'docroot'))
    monkeypatch.setattr(ph, '_read_local', lambda path: (
        None if 'docroot' in path else (src / 'properties').read_text()))
    ph.publish_local('zz_layer', str(src))
    assert not [c for c in runs if c[0] == 'cp'], runs
    assert [c for c in runs if c[0] == 'rsync'], runs


def test_sigterm_while_holding_the_lock_releases_it(tmp_path):
    """A SLURM time limit sends SIGTERM; the lock must not outlive the job.

    Python's default SIGTERM action skips ``finally`` blocks, so before the
    handler a publisher killed at its wall left ``.auto.lock`` in place for
    the 6 h staleness window (#1005).  Run a child that holds the lock, send
    it SIGTERM, and check that it exits through ``SystemExit`` with the lock
    file gone.
    """
    import signal
    import subprocess
    import sys
    import textwrap
    import time

    src = tmp_path / 'layer'
    src.mkdir()
    ready = tmp_path / 'ready'
    child = textwrap.dedent(f"""
        import importlib.util, time
        spec = importlib.util.spec_from_file_location('ph', {_MOD!r})
        ph = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(ph)
        ph.BUILD_ROOT = {str(tmp_path)!r}
        ph.exit_on_sigterm()
        with ph.build_lock({str(src)!r}, 'publishing layer', wait_s=0) as held:
            assert held
            open({str(ready)!r}, 'w').close()
            time.sleep(60)
    """)
    proc = subprocess.Popen([sys.executable, '-c', child],
                            stderr=subprocess.PIPE, text=True)
    lock = tmp_path / ph.LOCK_FILE
    deadline = time.time() + 30
    while not ready.exists() and time.time() < deadline:
        time.sleep(0.05)
    assert ready.exists(), proc.stderr.read() if proc.poll() is not None else ''
    assert lock.exists()
    proc.send_signal(signal.SIGTERM)
    rc = proc.wait(timeout=30)
    err = proc.stderr.read()
    assert rc == 128 + signal.SIGTERM, err
    assert not lock.exists(), 'the finally in build_lock must run on SIGTERM'
    assert 'releasing the build lock' in err


def test_the_sigterm_handler_is_installed_only_when_run_as_a_script():
    """Importing the module (as these tests do) must not change signals."""
    import inspect
    src = inspect.getsource(ph)
    main_block = src[src.index("if __name__ == '__main__':"):]
    assert 'exit_on_sigterm()' in main_block
    assert 'exit_on_sigterm()' not in inspect.getsource(ph.main)
