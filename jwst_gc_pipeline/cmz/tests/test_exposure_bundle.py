"""Detector-frame exposures offered beside a released mosaic.

The thing under test is a provenance chain, so the fixtures build the real one:
a mosaic whose ``ASNTABLE`` names an association on disk, whose members name
frames on disk.  Every assertion below is about a step in that chain being read
rather than guessed -- the failure this guards against is a release offering
frames that are not the ones behind its own mosaic.
"""
import hashlib
import importlib.util
import json
import os
import re

import pytest

# .../jwst_gc_pipeline/cmz/tests/test_exposure_bundle.py -> repo root (4 up)
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
_REL = os.path.join(_REPO, 'scripts', 'release')


def _load(name, path):
    import sys
    if _REL not in sys.path:            # scripts/release siblings import each other
        sys.path.insert(0, _REL)
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope='module')
def eb():
    return _load('exposure_bundle', os.path.join(_REL, 'exposure_bundle.py'))


def _fits(path, **cards):
    from astropy.io import fits
    hdu = fits.PrimaryHDU()
    for key, value in cards.items():
        hdu.header[key] = value
    hdu.writeto(path, overwrite=True)
    return str(path)


def _asn(path, asn_id, expnames):
    path.write_text(json.dumps({
        'asn_id': asn_id,
        'products': [{'name': 'p', 'members': [{'expname': e, 'exptype': 'science'}
                                               for e in expnames]}],
    }))
    return str(path)


@pytest.fixture
def nircam_field(tmp_path):
    """A NIRCam-shaped field: mosaic -> asn -> `_destreak` members with `_crf` twins."""
    pipe = tmp_path / 'F212N' / 'pipeline'
    pipe.mkdir(parents=True)
    stems = ['jw01234001001_02101_00001_nrca1', 'jw01234001001_02101_00001_nrca2']
    for stem in stems:
        _fits(pipe / f'{stem}_destreak.fits')
        _fits(pipe / f'{stem}_destreak_o001_crf.fits')
    _asn(pipe / 'image3_asn.json', 'o001', [f'{s}_destreak.fits' for s in stems])
    mosaic = _fits(pipe / 'mos-f212n-merged_i2d.fits', ASNTABLE='image3_asn.json')
    return {'root': tmp_path, 'pipeline': pipe, 'mosaic': mosaic, 'stems': stems}


# ---- which file is "the final detector-frame version" ----
def test_prefers_the_crf_twin_over_the_association_member(eb, nircam_field):
    """The association names the Stage-3 INPUT; the release must offer the OUTPUT.

    Offering the `_destreak` member is the plausible-looking mistake -- it is
    the name literally written in the association -- and it silently ships
    frames without the outlier/CR flags the mosaic was actually built with.
    """
    frames, problem = eb.exposures_for_mosaic(nircam_field['mosaic'])
    assert problem is None
    assert [os.path.basename(f) for f in frames] == [
        'jw01234001001_02101_00001_nrca1_destreak_o001_crf.fits',
        'jw01234001001_02101_00001_nrca2_destreak_o001_crf.fits']


def test_falls_back_to_the_member_when_no_crf_was_written(eb, tmp_path):
    """A mosaic with no HDRTAB whose association members have no `_crf` twin.

    The wd1 F150W attribution this test used to carry was wrong -- that band has
    96 `_o001_crf` frames and its mosaic names them; the twin rule missed them
    because the pipeline REPLACES the `_cal` suffix while the rule appended to
    it. Kept as the association-fallback case it actually is, with no field
    named, since the shape is real and the attribution was not.
    """
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    _fits(pipe / 'jw01234001001_02101_00001_nrca1_cal.fits')
    _asn(pipe / 'a.json', 'o001', ['jw01234001001_02101_00001_nrca1_cal.fits'])
    mosaic = _fits(pipe / 'm_i2d.fits', ASNTABLE='a.json')
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert [os.path.basename(f) for f in frames] == \
        ['jw01234001001_02101_00001_nrca1_cal.fits']
    assert problem is None


def test_member_that_is_already_a_crf_is_taken_as_is(eb, tmp_path):
    """MIRI's Stage-3 association lists `_crf` frames directly, with asn_id
    `a3001`.  Appending the asn_id anyway would look for
    `..._o002_crf_a3001_crf.fits`, a name that has never existed, and the band
    would silently ship no frames."""
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    frame = _fits(pipe / 'jw05365002001_02101_00001_mirimage_o002_crf.fits')
    _asn(pipe / 'a.json', 'a3001', [frame])          # absolute, as MIRI writes it
    mosaic = _fits(pipe / 'm_i2d.fits', ASNTABLE='a.json')
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert [str(f) for f in frames] == [frame]
    assert problem is None


def test_relative_member_resolves_against_the_association_not_the_cwd(eb,
                                                                     nircam_field,
                                                                     tmp_path,
                                                                     monkeypatch):
    """NIRCam members are bare filenames.  Resolving them against the process's
    working directory finds nothing wherever the stager is run from."""
    elsewhere = tmp_path / 'elsewhere'
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    frames, _ = eb.exposures_for_mosaic(nircam_field['mosaic'])
    assert len(frames) == 2
    assert all(os.path.isfile(f) for f in frames)


# ---- what happens when the chain cannot be read ----
def test_missing_association_is_reported_and_emits_nothing(eb, tmp_path):
    """Never guessed around: globbing the pipeline directory for
    plausible-looking frames would offer another observation's exposures for a
    multi-pointing field, since they share that directory."""
    mosaic = _fits(tmp_path / 'm_i2d.fits', ASNTABLE='gone_asn.json')
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert frames == []
    assert 'gone_asn.json' in problem and 'not found' in problem


def test_no_asntable_header_is_reported(eb, tmp_path):
    mosaic = _fits(tmp_path / 'm_i2d.fits')
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert frames == [] and 'no ASNTABLE' in problem


def test_unreadable_association_is_reported(eb, tmp_path):
    (tmp_path / 'a.json').write_text('{not json')
    mosaic = _fits(tmp_path / 'm_i2d.fits', ASNTABLE='a.json')
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert frames == [] and 'unreadable association' in problem


def test_partly_absent_member_list_still_ships_and_says_so(eb, nircam_field):
    """A shipped mosaic some of whose frames have been removed since it was
    drizzled is a fact about the release.  Dropping the frame silently would
    present a partial input list as a complete one."""
    os.remove(nircam_field['pipeline'] /
              'jw01234001001_02101_00001_nrca2_destreak_o001_crf.fits')
    os.remove(nircam_field['pipeline'] /
              'jw01234001001_02101_00001_nrca2_destreak.fits')
    frames, problem = eb.exposures_for_mosaic(nircam_field['mosaic'])
    assert len(frames) == 1
    assert '1 of 2' in problem


def test_association_with_nothing_on_disk_emits_nothing(eb, tmp_path):
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    _asn(pipe / 'a.json', 'o001', ['gone_destreak.fits'])
    mosaic = _fits(pipe / 'm_i2d.fits', ASNTABLE='a.json')
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert frames == [] and 'none of them on disk' in problem


def test_association_found_under_search_root_when_mosaic_was_moved(eb, tmp_path):
    """brick's MIRI mosaic sits in `brick/images/` while its association stayed
    in a `*/pipeline/` directory."""
    pipe = tmp_path / 'F770W' / 'pipeline'
    pipe.mkdir(parents=True)
    frame = _fits(pipe / 'jw05365002001_02101_00001_mirimage_o002_crf.fits')
    _asn(pipe / 'a.json', 'a3001', [frame])
    images = tmp_path / 'images'
    images.mkdir()
    mosaic = _fits(images / 'm_i2d.fits', ASNTABLE='a.json')
    assert eb.exposures_for_mosaic(mosaic)[0] == []          # not beside it
    frames, problem = eb.exposures_for_mosaic(mosaic, search_root=tmp_path)
    assert [str(f) for f in frames] == [frame] and problem is None


# ---- manifest items ----
def _science(src, **kw):
    item = {'category': 'image', 'kind': 'science', 'filter': 'F212N',
            'iteration': None, 'observation': None, 'instrument': 'NIRCam',
            'src': src}
    item.update(kw)
    return item


def test_items_inherit_the_mosaic_and_record_their_parent(eb, nircam_field):
    items = eb.discover_exposures([_science(nircam_field['mosaic'],
                                            observation='o023')])
    assert len(items) == 2
    for it in items:
        assert it['category'] == eb.EXPOSURE_CATEGORY
        assert it['kind'] == eb.EXPOSURE_KIND
        assert (it['filter'], it['observation'], it['instrument']) == \
            ('F212N', 'o023', 'NIRCam')
        assert it['parent_src'] == nircam_field['mosaic']


def test_a_frame_shared_by_two_mosaics_is_emitted_once(eb, nircam_field):
    """Two manifest rows for one file would also mean two identical
    destinations, i.e. one staged link claimed by two entries."""
    mosaic = nircam_field['mosaic']
    items = eb.discover_exposures([_science(mosaic), _science(mosaic)])
    assert len(items) == 2
    assert len({it['src'] for it in items}) == 2


def test_problems_accumulate_across_mosaics(eb, nircam_field, tmp_path):
    bad = _fits(tmp_path / 'bad_i2d.fits', ASNTABLE='gone.json')
    problems = []
    items = eb.discover_exposures([_science(nircam_field['mosaic']),
                                   _science(bad)], problems=problems)
    assert len(items) == 2                 # the good mosaic is unaffected
    assert len(problems) == 1 and 'gone.json' in problems[0]


def test_link_parents_fills_parent_dest(eb, nircam_field):
    mosaic = _science(nircam_field['mosaic'])
    mosaic['dest'] = 'images/F212N/mos.fits'
    items = [mosaic] + eb.discover_exposures([mosaic])
    eb.link_parents(items)
    assert all(it['parent_dest'] == 'images/F212N/mos.fits'
               for it in items if it['category'] == eb.EXPOSURE_CATEGORY)


def test_suffix_histogram_names_the_product(eb):
    items = [{'category': eb.EXPOSURE_CATEGORY,
              'src': '/x/jw01234001001_02101_00001_nrca1_destreak_o001_crf.fits'},
             {'category': eb.EXPOSURE_CATEGORY,
              'src': '/x/jw01234001001_02101_00001_nrca2_cal.fits'},
             {'category': 'image', 'src': '/x/ignored_i2d.fits'}]
    assert eb.suffix_histogram(items) == {'destreak_o001_crf': 1, 'cal': 1}


# ---- staging ----
@pytest.fixture(scope='module')
def sr():
    return _load('stage_release', os.path.join(_REL, 'stage_release.py'))


def test_exposure_layout_mirrors_the_images_layout(sr, eb):
    """`exposures/<...>/<FILTER>` beside `images/<...>/<FILTER>` is what makes
    one Globus folder link per group a usable bulk download, and what lets a
    reader find the frames behind a mosaic without a lookup."""
    def dest(**kw):
        item = {'category': eb.EXPOSURE_CATEGORY, 'filter': 'F212N',
                'observation': None, 'instrument': 'NIRCam', 'src': '/x/e.fits'}
        item.update(kw)
        return sr.assign_dest(item, 'brick').as_posix()

    assert dest() == 'exposures/F212N/e.fits'
    assert dest(observation='o023') == 'exposures/o023/F212N/e.fits'
    assert dest(instrument='MIRI', filter='F770W') == 'exposures/MIRI/F770W/e.fits'
    # ...and the mosaic side is unchanged by any of this
    assert sr.assign_dest({'category': 'image', 'filter': 'F212N',
                           'observation': 'o023', 'instrument': 'NIRCam',
                           'src': '/x/m_i2d.fits'}, 'brick').as_posix() == \
        'images/o023/F212N/m_i2d.fits'


def _stage(sr, eb, tmp_path, nircam_field, mode='copy', **kw):
    from pathlib import Path
    mosaic = _science(nircam_field['mosaic'])
    mosaic['dest'] = str(sr.assign_dest(mosaic, 'f'))
    items = [mosaic] + eb.discover_exposures([mosaic])
    for it in items:
        it.setdefault('dest', str(sr.assign_dest(it, 'f')))
        it['size_bytes'] = os.path.getsize(it['src'])
    eb.link_parents(items)
    root = tmp_path / 'releases'
    original = sr.GLOBUS_COLLECTION_ROOT
    sr.GLOBUS_COLLECTION_ROOT = Path(root)
    try:
        field_dir = sr.stage(items, 'f', 'v9-test', root, mode=mode,
                             do_checksum=True, continuity_gate='test', **kw)
    finally:
        sr.GLOBUS_COLLECTION_ROOT = original
    return field_dir, json.loads((field_dir / 'MANIFEST.json').read_text())


def test_exposures_are_links_unless_copy_exposures(sr, eb, tmp_path,
                                                   nircam_field):
    """`stage(mode='copy')` alone copies the mosaics and catalogs; the frames
    follow `copy_exposures` (which the CLI's --copy sets -- see the
    frozen-copy tests below).  A LINKED frame is a HARDLINK, not a symlink:
    the Globus HTTPS data plane will not serve a symlink whose target is
    outside the release tree, so every per-file exposure URL returned 404
    while the transfer API followed them happily -- which is what hid it."""
    field_dir, manifest = _stage(sr, eb, tmp_path, nircam_field)
    assert manifest['mode'] == 'copy' and manifest['exposure_mode'] == 'hardlink'
    for entry in manifest['files']:
        path = field_dir / entry['dest']
        if entry['category'] == eb.EXPOSURE_CATEGORY:
            assert not path.is_symlink(), entry['dest']
            assert path.stat().st_ino == os.stat(entry['src']).st_ino
            assert path.stat().st_nlink > 1        # shared, not copied
        else:
            assert not path.is_symlink(), entry['dest']


def test_linked_exposures_are_not_in_the_checksum_manifest(sr, eb, tmp_path,
                                                          nircam_field):
    """CHECKSUMS.sha256 is an integrity claim about frozen bytes.  A hash of a
    link whose target the pipeline may rewrite is not that claim, and listing
    one invites `sha256sum -c` to fail on a healthy release."""
    field_dir, manifest = _stage(sr, eb, tmp_path, nircam_field)
    exposures = [f for f in manifest['files']
                 if f['category'] == eb.EXPOSURE_CATEGORY]
    images = [f for f in manifest['files'] if f['category'] == 'image']
    assert exposures and images
    assert all('sha256' not in f for f in exposures)
    assert all('sha256' in f for f in images)
    listed = {line.split('  ', 1)[1]
              for line in (field_dir / 'CHECKSUMS.sha256').read_text().splitlines()
              if line.strip()}
    assert listed == {f['dest'] for f in images}


def test_readme_states_the_exposures_are_not_frozen(sr, eb, tmp_path, nircam_field):
    field_dir, _ = _stage(sr, eb, tmp_path, nircam_field)
    readme = (field_dir / 'README.md').read_text()
    assert '## Detector-frame exposures' in readme
    assert 'HARDLINKS' in readme
    assert 'covered by `CHECKSUMS.sha256`' in readme
    assert 'no additional storage' in readme


# How the frames were placed, stated from the SET of `link_mode`s: one case
# per combination, so no combination can borrow another's sentence (a
# hardlink+symlink tree once read "a MIX of frozen copies and links").
_PLACEMENT_CASES = [
    (['hardlink'] * 3,
     "**These are HARDLINKS to the pipeline's own frames, not frozen copies.**"),
    (['symlink'] * 3,
     "**These are SYMLINKS to the pipeline's own frames, not frozen copies.**"),
    (['hardlink', 'symlink', 'hardlink'],
     "**These are LINKS (some hard, some symbolic) to the pipeline's own "
     "frames, not frozen copies.**"),
    (['copy', 'hardlink', 'hardlink'],
     "**1 of these 3 frames are FROZEN COPIES, covered by "
     "`CHECKSUMS.sha256`; the rest are HARDLINKS to the pipeline's own "
     "frames.**"),
    (['copy', 'copy', 'symlink'],
     "**2 of these 3 frames are FROZEN COPIES, covered by "
     "`CHECKSUMS.sha256`; the rest are SYMLINKS to the pipeline's own "
     "frames.**"),
    (['copy', 'hardlink', 'symlink'],
     "**1 of these 3 frames are FROZEN COPIES, covered by "
     "`CHECKSUMS.sha256`; the rest are LINKS (some hard, some symbolic) to "
     "the pipeline's own frames.**"),
    (['hardlink', None, 'hardlink'],
     "**These are LINKS to the pipeline's own frames, not frozen copies.**"),
    (['copy'] * 3, '**These are FROZEN COPIES**'),
]


def _frames_placed(eb, tmp_path, modes):
    frames = []
    for i, mode in enumerate(modes):
        name = f'jw01182001001_01101_0000{i + 1}_nrca1_cal.fits'
        frames.append({'category': eb.EXPOSURE_CATEGORY,
                       'kind': eb.EXPOSURE_KIND,
                       'src': str(tmp_path / 'src' / name),
                       'dest': 'exposures/F212N/' + name, 'filter': 'F212N',
                       'observation': None, 'iteration': None,
                       'size_bytes': 2880, 'link_mode': mode})
    return frames


@pytest.mark.parametrize('modes, headline', _PLACEMENT_CASES,
                         ids=['+'.join(map(str, m)) for m, _ in _PLACEMENT_CASES])
def test_readme_states_the_placement_from_the_set_of_modes(sr, eb, tmp_path,
                                                          modes, headline):
    sr.write_readme(tmp_path, 'f', 'v9', _frames_placed(eb, tmp_path, modes),
                    'copy')
    readme = (tmp_path / 'README.md').read_text()
    assert headline in readme
    if 'copy' not in modes:
        # a tree with no copy must not mention copies as present
        assert 'FROZEN COPIES' not in readme
    else:
        # ...and one with copies must not call them "not frozen copies"
        assert 'not frozen copies' not in readme
    if set(modes) != {'copy'}:
        assert '**These are FROZEN COPIES**' not in readme


@pytest.mark.parametrize('modes, expected', [
    (['hardlink', 'symlink'], "These are the pipeline's live products"),
    (['copy', 'hardlink', 'symlink'], '1 of these 3 frames are frozen copies'),
    (['copy', 'copy'], 'These are frozen copies made when the release'),
])
def test_page_states_the_placement_from_the_set_of_modes(mw, sr, eb,
                                                        nircam_field, modes,
                                                        expected):
    manifest = _manifest(sr, eb, nircam_field)
    frames = [f for f in manifest['files']
              if f['category'] == eb.EXPOSURE_CATEGORY]
    template = frames[0]
    manifest['files'] = [f for f in manifest['files'] if f not in frames]
    for i, mode in enumerate(modes):
        frame = dict(template, link_mode=mode,
                     dest=template['dest'].replace('.fits', f'_{i}.fits'))
        manifest['files'].append(frame)
    page = mw.render_field_page('f', manifest, None)
    assert expected in page
    if 'copy' not in modes:
        assert 'frames are frozen copies' not in page
        assert 'These are frozen copies' not in page
    else:
        assert 'rather than frozen copies' not in page


# ---- frozen copies (--copy-exposures, issue #1399) ----
def _sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def _rewrite_in_place(path):
    """What `shutil.copy` onto an existing name and `fits.open(mode='update')`
    both do: new bytes, SAME inode."""
    ino = os.stat(path).st_ino
    with open(path, 'r+b') as handle:
        handle.seek(0, 2)
        handle.write(b'\0' * 2880)
    assert os.stat(path).st_ino == ino


def test_copied_exposures_are_frozen_checksummed_copies(sr, eb, tmp_path,
                                                        nircam_field):
    field_dir, manifest = _stage(sr, eb, tmp_path, nircam_field,
                                 copy_exposures=True)
    assert manifest['exposure_mode'] == 'copy'
    frames = [f for f in manifest['files']
              if f['category'] == eb.EXPOSURE_CATEGORY]
    assert len(frames) == 2
    listed = dict(reversed(line.split('  ', 1)) for line in
                  (field_dir / 'CHECKSUMS.sha256').read_text().splitlines())
    for entry in frames:
        path = field_dir / entry['dest']
        assert entry['link_mode'] == 'copy'
        assert not path.is_symlink()
        assert path.stat().st_ino != os.stat(entry['src']).st_ino
        assert path.stat().st_nlink == 1
        assert entry['sha256'] == _sha(path) == _sha(entry['src'])
        assert listed[entry['dest']] == entry['sha256']
    readme = (field_dir / 'README.md').read_text()
    assert '**These are FROZEN COPIES**' in readme
    assert 'not the linked `exposures/` frames' not in readme


def test_an_in_place_rewrite_reaches_a_hardlink_but_not_a_copy(
        sr, eb, tmp_path, nircam_field):
    """Issue #1399, reproduced: gc-treasury v1.9 had 3680 of 4040 hardlinked
    frames rewritten after staging, by `shutil.copy` onto the existing crf."""
    linked_dir, linked = _stage(sr, eb, tmp_path / 'a', nircam_field)
    frame = next(f for f in linked['files']
                 if f['category'] == eb.EXPOSURE_CATEGORY)
    before = _sha(linked_dir / frame['dest'])
    _rewrite_in_place(frame['src'])
    assert _sha(linked_dir / frame['dest']) != before    # the release changed

    copied_dir, copied = _stage(sr, eb, tmp_path / 'b', nircam_field,
                                copy_exposures=True)
    frame = next(f for f in copied['files']
                 if f['category'] == eb.EXPOSURE_CATEGORY)
    _rewrite_in_place(frame['src'])
    assert _sha(copied_dir / frame['dest']) == frame['sha256']   # it did not
    assert eb.diverged_frames(copied) == []


def test_restaging_a_linked_release_as_copies_breaks_the_links(
        sr, eb, tmp_path, nircam_field):
    """A hardlink matches its source on size AND mtime -- it is the same
    inode -- so the copy-mode "unchanged, keep it" test would otherwise keep
    every link and report the release frozen."""
    _stage(sr, eb, tmp_path, nircam_field)
    field_dir, manifest = _stage(sr, eb, tmp_path, nircam_field,
                                 copy_exposures=True, allow_older=True)
    for entry in manifest['files']:
        if entry['category'] == eb.EXPOSURE_CATEGORY:
            path = field_dir / entry['dest']
            assert path.stat().st_ino != os.stat(entry['src']).st_ino
            assert path.stat().st_nlink == 1


def test_restaging_copies_keeps_unchanged_copies_and_their_digest(
        sr, eb, tmp_path, nircam_field):
    field_dir, first = _stage(sr, eb, tmp_path, nircam_field,
                              copy_exposures=True)
    inodes = {f['dest']: (field_dir / f['dest']).stat().st_ino
              for f in first['files'] if f['category'] == eb.EXPOSURE_CATEGORY}
    _, second = _stage(sr, eb, tmp_path, nircam_field, copy_exposures=True,
                       allow_older=True)
    for f in second['files']:
        if f['category'] == eb.EXPOSURE_CATEGORY:
            assert (field_dir / f['dest']).stat().st_ino == inodes[f['dest']]
            assert f['sha256'] == _sha(field_dir / f['dest'])


def test_copy_space_is_checked_before_anything_is_written(
        sr, eb, tmp_path, nircam_field, monkeypatch):
    import collections
    usage = collections.namedtuple('usage', 'total used free')
    monkeypatch.setattr(eb.shutil, 'disk_usage',
                        lambda path: usage(10 ** 12, 10 ** 12 - 10, 10))
    # `sr` imports its own `exposure_bundle`, a different module object from
    # the `eb` fixture's, so the class to catch is the one `sr` raises.
    with pytest.raises(sr.exposure_bundle.ExposureCopyError,
                       match='Nothing was copied'):
        _stage(sr, eb, tmp_path, nircam_field, copy_exposures=True)
    assert not (tmp_path / 'releases').exists()


def test_a_full_stage_space_refusal_exits_2_and_writes_nothing(
        sr, eb, tmp_path, nircam_field, monkeypatch, capsys):
    """`main` stages through `stage_or_refuse`: a refused copy must come back
    as exit code 2, the code of every other refusal, or a wrapper script
    reads it as a staged release."""
    import collections
    usage = collections.namedtuple('usage', 'total used free')
    monkeypatch.setattr(eb.shutil, 'disk_usage',
                        lambda path: usage(10 ** 12, 10 ** 12 - 10, 10))
    mosaic = _science(nircam_field['mosaic'])
    mosaic['dest'] = str(sr.assign_dest(mosaic, 'f'))
    items = [mosaic] + eb.discover_exposures([mosaic])
    for it in items:
        it.setdefault('dest', str(sr.assign_dest(it, 'f')))
        it['size_bytes'] = os.path.getsize(it['src'])
    root = tmp_path / 'releases'
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', root)
    field_dir, rc = sr.stage_or_refuse(items, 'f', 'v9-test', root, 'copy',
                                       True, continuity_gate='test',
                                       copy_exposures=True)
    assert (field_dir, rc) == (None, 2)
    assert "REFUSING TO STAGE 'f'" in capsys.readouterr().err
    assert not root.exists()


def test_a_cached_digest_is_reused_only_for_the_same_size(
        sr, eb, tmp_path, nircam_field):
    """A kept copy reuses the previous manifest's sha256 only when that entry
    also records the file's size; a stale entry is re-hashed, not trusted."""
    field_dir, first = _stage(sr, eb, tmp_path, nircam_field,
                              copy_exposures=True)
    frame = next(f for f in first['files']
                 if f['category'] == eb.EXPOSURE_CATEGORY)
    frame['sha256'] = '0' * 64
    frame['size_bytes'] += 1
    (field_dir / 'MANIFEST.json').write_text(json.dumps(first))
    _, second = _stage(sr, eb, tmp_path, nircam_field, copy_exposures=True,
                       allow_older=True)
    again = next(f for f in second['files'] if f['dest'] == frame['dest'])
    assert again['sha256'] == _sha(field_dir / frame['dest']) != '0' * 64


def test_restaging_recopies_a_source_rewritten_at_the_same_size(
        sr, eb, tmp_path, nircam_field):
    """Same size, new bytes, new mtime: the mtime is what says the kept copy
    is not this source any more (a re-drizzle keeps the byte count)."""
    field_dir, first = _stage(sr, eb, tmp_path, nircam_field,
                              copy_exposures=True)
    frame = next(f for f in first['files']
                 if f['category'] == eb.EXPOSURE_CATEGORY)
    src = frame['src']
    size = os.path.getsize(src)
    with open(src, 'r+b') as handle:          # same length, different bytes
        handle.seek(size - 8)
        handle.write(b'REDUCED!')
    stat = os.stat(src)
    os.utime(src, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10 ** 10))
    assert os.path.getsize(src) == size
    _, second = _stage(sr, eb, tmp_path, nircam_field, copy_exposures=True,
                       allow_older=True)
    again = next(f for f in second['files'] if f['dest'] == frame['dest'])
    assert (field_dir / frame['dest']).read_bytes() == open(src, 'rb').read()
    assert again['sha256'] == _sha(src) != frame['sha256']


def test_a_symlink_at_dest_is_not_a_frozen_copy(sr, tmp_path):
    """A symlink to a file that matches the source's size and mtime is still
    a link: the release would serve whatever it points at later."""
    import shutil
    src = tmp_path / 'src.fits'
    src.write_bytes(b'frame' * 1000)
    copy = tmp_path / 'copy.fits'
    shutil.copy2(src, copy)
    link = tmp_path / 'link.fits'
    link.symlink_to(copy)
    assert sr._is_frozen_copy_of(copy, src.stat()) is True
    assert sr._is_frozen_copy_of(link, src.stat()) is False


def test_copy_space_keeps_a_reserve(eb, tmp_path, monkeypatch):
    """Fits in the free space but not with 2% of the filesystem left over."""
    import collections
    usage = collections.namedtuple('usage', 'total used free')
    monkeypatch.setattr(eb.shutil, 'disk_usage',
                        lambda path: usage(1000, 900, 100))
    assert eb.check_copy_space(tmp_path / 'not' / 'yet', 80)['reserve'] == 20
    with pytest.raises(eb.ExposureCopyError):
        eb.check_copy_space(tmp_path, 81)


def test_copy_frame_refuses_a_copy_that_does_not_verify(eb, tmp_path,
                                                        monkeypatch):
    src = tmp_path / 'src.fits'
    src.write_bytes(b'frame' * 1000)
    dest = tmp_path / 'out' / 'src.fits'
    dest.parent.mkdir()
    monkeypatch.setattr(eb, 'sha256_file', lambda path, chunk=0: '0' * 64)
    with pytest.raises(eb.ExposureCopyError, match='does not verify'):
        eb.copy_frame(src, dest)
    assert list(dest.parent.iterdir()) == []      # no dest, no partial file


def test_copy_frame_refuses_a_source_rewritten_during_the_copy(eb, tmp_path,
                                                              monkeypatch):
    """The copy is hashed from the stream it writes, so a torn copy of a
    frame being rewritten still verifies against itself.  The source's
    inode/size/mtime before and after is the check that catches it."""
    src = tmp_path / 'src.fits'
    src.write_bytes(b'frame' * 1000)
    dest = tmp_path / 'out' / 'src.fits'
    dest.parent.mkdir()
    real_copystat = eb.shutil.copystat

    def copystat_then_rewrite(a, b, *args, **kwargs):
        real_copystat(a, b, *args, **kwargs)
        with open(src, 'ab') as handle:     # a reduction writing meanwhile
            handle.write(b'more')

    monkeypatch.setattr(eb.shutil, 'copystat', copystat_then_rewrite)
    with pytest.raises(eb.ExposureCopyError,
                       match='changed while it was being copied'):
        eb.copy_frame(src, dest)
    assert list(dest.parent.iterdir()) == []


def test_copy_frame_replaces_a_hardlink_without_touching_the_source(
        eb, tmp_path):
    src = tmp_path / 'src.fits'
    src.write_bytes(b'frame' * 1000)
    dest = tmp_path / 'dest.fits'
    os.link(src, dest)
    digest = eb.copy_frame(src, dest)
    assert digest == _sha(src)
    assert os.stat(dest).st_ino != os.stat(src).st_ino
    assert src.read_bytes() == b'frame' * 1000


def test_exposures_only_copies_and_checksums_the_frames(
        sr, eb, tmp_path, nircam_field, monkeypatch):
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    before = json.loads((field_dir / 'MANIFEST.json').read_text())
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: field_dir)
    monkeypatch.setitem(sr.FIELDS, 'f', {'data_dir': nircam_field['root']})
    for _ in range(2):                           # and idempotent
        out_dir, n = sr.stage_exposures_only('f', 'v9-test',
                                             tmp_path / 'releases',
                                             allow_older=True, copy=True)
    assert n == 2
    after = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert after['built'] == before['built']
    assert after['exposure_mode'] == 'copy'
    lines = (field_dir / 'CHECKSUMS.sha256').read_text().splitlines()
    assert lines[0] == f"deadbeef  {before['files'][0]['dest']}"  # untouched
    frames = [f for f in after['files'] if f['category'] == eb.EXPOSURE_CATEGORY]
    assert sorted(lines[1:]) == sorted(f"{f['sha256']}  {f['dest']}"
                                       for f in frames)
    for f in frames:
        assert (field_dir / f['dest']).stat().st_nlink == 1
        assert f['sha256'] == _sha(field_dir / f['dest'])


def test_exposures_only_rehashes_a_kept_copy_with_a_stale_size(
        sr, eb, tmp_path, nircam_field, monkeypatch):
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: field_dir)
    monkeypatch.setitem(sr.FIELDS, 'f', {'data_dir': nircam_field['root']})
    sr.stage_exposures_only('f', 'v9-test', tmp_path / 'releases',
                            allow_older=True, copy=True)
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    frame = next(f for f in manifest['files']
                 if f['category'] == eb.EXPOSURE_CATEGORY)
    frame['sha256'] = '0' * 64
    frame['size_bytes'] += 1
    (field_dir / 'MANIFEST.json').write_text(json.dumps(manifest))
    sr.stage_exposures_only('f', 'v9-test', tmp_path / 'releases',
                            allow_older=True, copy=True)
    after = json.loads((field_dir / 'MANIFEST.json').read_text())
    again = next(f for f in after['files'] if f['dest'] == frame['dest'])
    assert again['sha256'] == _sha(field_dir / frame['dest']) != '0' * 64


def test_prune_removes_orphaned_staged_copies_but_not_unknown_files(sr, tmp_path):
    """A copy the previous manifest records is the release's own copy and is
    removed when no longer claimed; a real file nothing recorded is left."""
    exposures = tmp_path / 'exposures' / 'F212N'
    exposures.mkdir(parents=True)
    for name in ('kept.fits', 'orphan_copy.fits', 'stranger.fits'):
        (exposures / name).write_bytes(b'x')
    removed, unexpected = sr.prune_exposure_orphans(
        tmp_path, ['exposures/F212N/kept.fits'],
        staged_copies=['exposures/F212N/orphan_copy.fits'])
    assert removed == 1
    assert unexpected == ['exposures/F212N/stranger.fits']
    assert sorted(p.name for p in exposures.iterdir()) == ['kept.fits',
                                                          'stranger.fits']


def test_check_exposures_on_a_copied_release(sr, eb, tmp_path, nircam_field,
                                             monkeypatch, capsys):
    field_dir, manifest = _stage(sr, eb, tmp_path, nircam_field,
                                 copy_exposures=True)
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: field_dir)
    frame = next(f for f in manifest['files']
                 if f['category'] == eb.EXPOSURE_CATEGORY)
    _rewrite_in_place(frame['src'])          # irrelevant to a frozen copy
    assert sr.check_exposures('f', 'v9-test', tmp_path / 'releases') == 0
    os.remove(field_dir / frame['dest'])     # but a missing copy is not
    assert sr.check_exposures('f', 'v9-test', tmp_path / 'releases') == 1
    assert 'frozen copy is missing' in capsys.readouterr().out
    (field_dir / frame['dest']).write_bytes(b'truncated')   # nor a wrong size
    assert sr.check_exposures('f', 'v9-test', tmp_path / 'releases') == 1
    assert (f"frozen copy is 9 bytes, MANIFEST says {frame['size_bytes']}"
            in capsys.readouterr().out)


def test_cli_copy_implies_copy_exposures(sr, eb, tmp_path, nircam_field,
                                         monkeypatch):
    """A frozen release freezes its frames too: `--copy` on its own must not
    leave them as links into files the pipeline rewrites."""
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: field_dir)
    monkeypatch.setitem(sr.FIELDS, 'f', {'data_dir': nircam_field['root']})
    rc = sr.main(['--field', 'f', '--version', 'v9-test',
                  '--release-root', str(tmp_path / 'releases'),
                  '--exposures-only', '--copy', '--stage',
                  '--allow-older-version'])
    assert rc == 0
    after = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert after['exposure_mode'] == 'copy'


def test_cli_refuses_with_exit_2_when_copies_will_not_fit(
        sr, eb, tmp_path, nircam_field, monkeypatch, capsys):
    import collections
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: field_dir)
    monkeypatch.setitem(sr.FIELDS, 'f', {'data_dir': nircam_field['root']})
    usage = collections.namedtuple('usage', 'total used free')
    monkeypatch.setattr(eb.shutil, 'disk_usage',
                        lambda path: usage(10 ** 12, 10 ** 12 - 10, 10))
    before = (field_dir / 'MANIFEST.json').read_text()
    rc = sr.main(['--field', 'f', '--version', 'v9-test',
                  '--release-root', str(tmp_path / 'releases'),
                  '--exposures-only', '--copy-exposures', '--stage',
                  '--allow-older-version'])
    assert rc == 2
    assert 'not enough space' in capsys.readouterr().err
    assert (field_dir / 'MANIFEST.json').read_text() == before
    assert not (field_dir / 'exposures').exists()


# ---- the page ----
@pytest.fixture(scope='module')
def mw():
    return _load('make_webpage', os.path.join(_REL, 'make_webpage.py'))


def _manifest(sr, eb, nircam_field, observation=None):
    mosaic = _science(nircam_field['mosaic'], observation=observation)
    mosaic['dest'] = str(sr.assign_dest(mosaic, 'f'))
    items = [mosaic] + eb.discover_exposures([mosaic])
    base = '/releases/v9-test/f'
    for it in items:
        it.setdefault('dest', str(sr.assign_dest(it, 'f')))
        it['size_bytes'] = 1024
        it['version'] = 'v9-test'
        it['url'] = sr.GLOBUS_HTTPS_BASE + f"{base}/{it['dest']}"
    eb.link_parents(items)
    return {'field': 'f', 'version': 'v9-test', 'group': None,
            'release_path': base, 'built': '2026-08-17T00:00:00-04:00',
            'mode': 'copy', 'exposure_mode': 'symlink',
            'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
            'globus_https_base': sr.GLOBUS_HTTPS_BASE, 'files': items}


def test_page_offers_a_bundle_and_a_link_per_frame(mw, sr, eb, nircam_field):
    """"Links to each file" and "one click for all of them" are both asked for,
    and a table of 700 near-identical names is not a download interface -- so
    the group row carries the bundle and the per-frame links are collapsed
    underneath it."""
    page = mw.render_field_page('f', _manifest(sr, eb, nircam_field), None)
    assert 'Detector-frame exposures' in page
    # the bundle button transfers the group's own folder, not the field root
    assert 'origin_path=/releases/v9-test/f/exposures/F212N/' in page
    # every individual frame is linked
    for stem in nircam_field['stems']:
        assert f'{stem}_destreak_o001_crf.fits</a>' in page
    assert '<details class=frames>' in page


def test_page_states_the_product_and_that_they_are_not_frozen(mw, sr, eb,
                                                              nircam_field):
    page = mw.render_field_page('f', _manifest(sr, eb, nircam_field), None)
    assert 'destreak_o001_crf' in page
    # The wording moved off the maintainer's framing ("links, not frozen
    # copies", which is about how the release is stored) onto the reader's
    # ("live products", which is about what they get and whether it can
    # change). Both facts still have to be on the page.
    assert "pipeline's live products rather than" in page
    assert 'older generation than the pipeline now holds' in page
    assert 'CHECKSUMS.sha256' in page


def test_page_states_frozen_copies_when_the_frames_are_copies(mw, sr, eb,
                                                              nircam_field):
    manifest = _manifest(sr, eb, nircam_field)
    for f in manifest['files']:
        if f['category'] == eb.EXPOSURE_CATEGORY:
            f['link_mode'] = 'copy'
    page = mw.render_field_page('f', manifest, None)
    assert 'These are frozen copies made when the release was staged' in page
    assert "pipeline's live products" not in page


def test_withholding_a_mosaic_withholds_the_frames_behind_it(mw, sr, eb,
                                                             nircam_field):
    """The pipeline's astrometric correction is baked into the frame's WCS --
    it is what `resample` reads.  Pulling a mosaic for a superseded solution
    and leaving its input frames up publishes that solution one level down."""
    rf = _load('release_freshness', os.path.join(_REL, 'release_freshness.py'))
    manifest = _manifest(sr, eb, nircam_field)
    bad = next(f['dest'] for f in manifest['files'] if f['category'] == 'image')
    page = mw.render_field_page('f', manifest, None, superseded=[bad],
                                reasons={bad: rf.QUARANTINED})
    assert '/exposures/F212N/' not in page
    assert 'Detector-frame exposures' not in page


def test_withheld_notice_counts_mosaics_not_frames(mw, sr, eb, nircam_field):
    """Only mosaics are audited, so only a mosaic has a state; a frame is
    withheld by association.  Pooling them reports the frame count as if the
    audit had found that many superseded products."""
    rf = _load('release_freshness', os.path.join(_REL, 'release_freshness.py'))
    manifest = _manifest(sr, eb, nircam_field)
    bad = next(f['dest'] for f in manifest['files'] if f['category'] == 'image')
    page = mw.render_field_page('f', manifest, None, superseded=[bad],
                                reasons={bad: rf.QUARANTINED})
    assert '<b>1 withheld as bad astrometry.</b>' in page
    assert '2 detector-frame exposures behind those mosaics are withheld' in page
    # The discriminator: a frame has no entry in `reasons`, so pooling it with
    # the mosaics does not just inflate the quarantined count -- it invents a
    # SECOND bucket, reporting the field's own input frames as "withheld as
    # superseded ... they have been rebuilt or replaced since", which is a
    # public statement about files nothing was measured on.
    assert 'withheld as superseded' not in page


def test_url_lists_withhold_what_the_page_withholds(mw, sr, eb, nircam_field):
    """`<field>_files.txt` is linked from the page that carries the withholding
    notice.  Leaving a withheld product in it publishes the file anyway, to a
    `wget -i` that never shows the notice."""
    manifest = _manifest(sr, eb, nircam_field)
    bad = next(f['dest'] for f in manifest['files'] if f['category'] == 'image')
    assert len(mw.published_urls(manifest)) == 3          # 1 mosaic + 2 frames
    assert mw.published_urls(manifest, [bad]) == []       # and the frames go too
    assert mw.published_urls(manifest, categories={'image'}) == \
        [f['url'] for f in manifest['files'] if f['category'] == 'image']
    assert len(mw.published_urls(manifest,
                                 categories={mw.EXPOSURE_CATEGORY})) == 2


def test_a_page_with_no_exposures_gains_no_section(mw, sr, eb, nircam_field):
    manifest = _manifest(sr, eb, nircam_field)
    manifest['files'] = [f for f in manifest['files']
                         if f['category'] != eb.EXPOSURE_CATEGORY]
    page = mw.render_field_page('f', manifest, None)
    assert 'Detector-frame exposures' not in page
    assert '/exposures/' not in page


# ---- adding frames to an already-staged release ----
#
# A full re-stage re-derives the deliverable set and re-runs every mosaic gate,
# so a field that cannot currently ship a mosaic cannot receive its frames
# either.  arches is exactly that: F212N sits in an m2 correct-and-requarantine
# cycle with no live product, so the listed-source gate refuses the field, while
# its already-published v1.2 release sits on disk gated and frozen.

def _staged_release(sr, eb, tmp_path, nircam_field, mode='copy'):
    """A minimal staged release: one science mosaic, no exposures yet."""
    import shutil
    field_dir = tmp_path / 'releases' / 'v9-test' / 'f'
    mosaic = _science(nircam_field['mosaic'])
    mosaic['dest'] = str(sr.assign_dest(mosaic, 'f'))
    mosaic['size_bytes'] = os.path.getsize(mosaic['src'])
    mosaic['sha256'] = 'deadbeef'
    dest = field_dir / mosaic['dest']
    dest.parent.mkdir(parents=True, exist_ok=True)
    if mode == 'copy':
        shutil.copy2(mosaic['src'], dest)
    else:
        dest.symlink_to(mosaic['src'])
    manifest = {'field': 'f', 'version': 'v9-test', 'mode': mode,
                'built': '2026-08-04T12:58:26-04:00',
                'release_path': '/releases/v9-test/f',
                'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
                'globus_https_base': sr.GLOBUS_HTTPS_BASE,
                'files': [mosaic]}
    (field_dir / 'MANIFEST.json').write_text(json.dumps(manifest))
    (field_dir / 'CHECKSUMS.sha256').write_text(f"deadbeef  {mosaic['dest']}\n")
    return field_dir


def test_add_to_release_reads_the_asn_from_the_staged_copy(sr, eb, tmp_path,
                                                           nircam_field):
    """The whole point: the ORIGINAL mosaic can be gone -- quarantined by the m2
    checkpoint, or re-drizzled under a new name -- and the frames must still
    resolve, because the release tree holds a frozen copy of the exact mosaic
    that shipped and that copy names its own association."""
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    os.remove(nircam_field['mosaic'])          # the pipeline product goes away
    problems = []
    exposures, manifest = eb.add_to_release(
        field_dir, lambda it: sr.assign_dest(it, 'f'),
        tmp_path / 'releases', sr.GLOBUS_HTTPS_BASE,
        search_root=nircam_field['root'], problems=problems)
    assert not problems, problems
    assert len(exposures) == 2
    assert all(e['url'].startswith(sr.GLOBUS_HTTPS_BASE) for e in exposures)
    # ...and they still point at the mosaic that is IN the manifest, so the
    # page's withholding keys on the right thing
    assert {e['parent_dest'] for e in exposures} == {manifest['files'][0]['dest']}


def test_add_to_release_falls_back_to_src_for_a_symlink_release(sr, eb, tmp_path,
                                                                nircam_field):
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field, mode='symlink')
    exposures, _ = eb.add_to_release(
        field_dir, lambda it: sr.assign_dest(it, 'f'),
        tmp_path / 'releases', sr.GLOBUS_HTTPS_BASE,
        search_root=nircam_field['root'])
    assert len(exposures) == 2


def test_add_to_release_reports_an_unreadable_mosaic_rather_than_guessing(
        sr, eb, tmp_path, nircam_field):
    """A dangling staged symlink whose source is also gone.  It must say the
    mosaic is not readable -- 'no ASNTABLE header' would send someone looking at
    a header that was never opened."""
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field, mode='symlink')
    os.remove(nircam_field['mosaic'])
    problems = []
    exposures, _ = eb.add_to_release(
        field_dir, lambda it: sr.assign_dest(it, 'f'),
        tmp_path / 'releases', sr.GLOBUS_HTTPS_BASE, problems=problems)
    assert exposures == []
    assert len(problems) == 1 and 'not readable' in problems[0]


def test_exposures_only_preserves_built_and_the_frozen_deliverables(
        sr, eb, tmp_path, nircam_field, monkeypatch):
    """`built` is what `release_freshness` compares a quarantine twin's mtime
    against.  Stamping a fresh one here would make every existing twin older
    than "staging" and silently flip this field's QUARANTINED images back to
    LIVE -- re-publishing, as a side effect of adding a symlink, the very
    mosaics the astrometry checkpoint pulled.  arches would have had both
    superseded F212N mosaics returned to its page."""
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    before = json.loads((field_dir / 'MANIFEST.json').read_text())
    checksums_before = (field_dir / 'CHECKSUMS.sha256').read_text()
    mosaic_ino = os.stat(field_dir / before['files'][0]['dest']).st_ino

    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: field_dir)
    monkeypatch.setitem(sr.FIELDS, 'f', {'data_dir': nircam_field['root']})
    # allow_older: this fixture deliberately re-cuts a staged release.  It used
    # to pass without saying so, because the guard lived in `main()` while these
    # tests call the writer directly -- which is how a suite ends up exercising
    # only the unguarded path.
    out_dir, n = sr.stage_exposures_only('f', 'v9-test', tmp_path / 'releases',
                                         allow_older=True)

    assert out_dir == field_dir and n == 2
    after = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert after['built'] == before['built']
    assert after['exposures_added']            # recorded separately
    assert after['exposure_mode'] == 'hardlink'
    # the frozen deliverables are untouched, byte for byte and inode for inode
    assert (field_dir / 'CHECKSUMS.sha256').read_text() == checksums_before
    assert os.stat(field_dir / before['files'][0]['dest']).st_ino == mosaic_ino
    assert [f for f in after['files'] if f['category'] == 'image'] == \
        before['files']
    frames = [f for f in after['files'] if f['category'] == eb.EXPOSURE_CATEGORY]
    assert len(frames) == 2
    assert all((field_dir / f['dest']).stat().st_nlink > 1 for f in frames)


def test_exposures_only_is_idempotent(sr, eb, tmp_path, nircam_field,
                                      monkeypatch):
    """Re-running must not accumulate duplicate manifest rows for one file."""
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: field_dir)
    monkeypatch.setitem(sr.FIELDS, 'f', {'data_dir': nircam_field['root']})
    sr.stage_exposures_only('f', 'v9-test', tmp_path / 'releases',
                            allow_older=True)
    sr.stage_exposures_only('f', 'v9-test', tmp_path / 'releases',
                            allow_older=True)
    after = json.loads((field_dir / 'MANIFEST.json').read_text())
    dests = [f['dest'] for f in after['files']]
    assert len(dests) == len(set(dests)) == 3      # 1 mosaic + 2 frames


def test_add_to_release_needs_search_root_because_the_asn_is_not_beside_the_copy(
        sr, eb, tmp_path, nircam_field):
    """The association stays in the pipeline directory the mosaic was drizzled
    in, so it is NEVER beside the staged copy.  `search_root` is a fallback on
    the normal staging path and a REQUIREMENT on this one; without it every
    mosaic reports its ASNTABLE as not found and the field silently gains no
    frames at all."""
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    problems = []
    exposures, _ = eb.add_to_release(
        field_dir, lambda it: sr.assign_dest(it, 'f'),
        tmp_path / 'releases', sr.GLOBUS_HTTPS_BASE, problems=problems)
    assert exposures == []
    assert len(problems) == 1 and 'not found on disk' in problems[0]


# ---- enumeration with no mosaic at all ----
#
# Detector frames are a DEPENDENCY of the mosaic -- Stage 2/3 write them first --
# so a field can release them before anything is drizzled, and should: a
# two-filter program mid-reduction has its frames on disk and nothing about them
# is waiting on a drizzle.  Two-filter programs are the norm (JWST 10678).

def _disk_field(tmp_path, prop='02045', obs='001', filters=('F212N', 'F323N'),
                product='destreak_o{obs}_crf', n=2):
    for filt in filters:
        pipe = tmp_path / filt / 'pipeline'
        pipe.mkdir(parents=True, exist_ok=True)
        for i in range(1, n + 1):
            tail = product.format(obs=obs)
            _fits(pipe / f'jw{prop}{obs}001_02101_{i:05d}_nrca1_{tail}.fits')
    return {'data_dir': tmp_path,
            'proposal_prefix': f'jw{prop}-o{obs}_t001_nircam_clear'}


def test_enumerates_frames_with_no_mosaic_present(eb, tmp_path):
    cfg = _disk_field(tmp_path)
    found = eb.enumerate_field_exposures(cfg, 'arches')
    assert sorted(found) == [(None, 'F212N'), (None, 'F323N')]
    assert all(len(v) == 2 for v in found.values())


def test_enumeration_is_scoped_to_this_release_observations(eb, tmp_path):
    """A multi-pointing field keeps every observation's frames in ONE pipeline
    directory.  An unscoped glob hands o023's release o046's exposures, and the
    two are different sky."""
    pipe = tmp_path / 'F200W' / 'pipeline'
    pipe.mkdir(parents=True)
    for obs in ('023', '046', '099'):
        _fits(pipe / f'jw02211{obs}001_02201_00001_nrca1_destreak_o{obs}_crf.fits')
    cfg = {'data_dir': tmp_path, 'proposal_prefix': 'jw02211',
           'observations': ['o023', 'o046']}
    found = eb.enumerate_field_exposures(cfg, 'gc2211')
    # split per observation, and o099 -- not in this release -- is not there
    assert sorted(found) == [('o023', 'F200W'), ('o046', 'F200W')]
    assert all(len(v) == 1 for v in found.values())


def test_enumeration_picks_one_product_per_filter(eb, tmp_path):
    """Never a `_crf` for one exposure and a `_cal` for another: the most
    processed product present wins for the whole filter."""
    pipe = tmp_path / 'F212N' / 'pipeline'
    pipe.mkdir(parents=True)
    for tail in ('cal', 'destreak', 'destreak_o001_crf'):
        _fits(pipe / f'jw02045001001_02101_00001_nrca1_{tail}.fits')
    _fits(pipe / 'jw02045001001_02101_00002_nrca1_cal.fits')   # crf-less exposure
    cfg = {'data_dir': tmp_path,
           'proposal_prefix': 'jw02045-o001_t001_nircam_clear'}
    found = eb.enumerate_field_exposures(cfg, 'arches')
    names = [p.name for p in found[(None, 'F212N')]]
    assert names == ['jw02045001001_02101_00001_nrca1_destreak_o001_crf.fits']


def test_enumeration_falls_back_to_cal_when_that_is_all_there_is(eb, tmp_path):
    """Mid-reduction: Stage 2 has run, Stage 3 has not.  This is the state a
    field is in when its frames should already be releasable."""
    cfg = _disk_field(tmp_path, product='cal')
    found = eb.enumerate_field_exposures(cfg, 'arches')
    assert sorted(found) == [(None, 'F212N'), (None, 'F323N')]
    assert all(p.name.endswith('_cal.fits') for v in found.values() for p in v)


def test_enumeration_honours_the_destreak_policy_token(eb, tmp_path):
    """w51 does not destreak, so its frames are `_align_*`, not `_destreak_*`.
    Hard-coding either token would find nothing on half the survey."""
    cfg = _disk_field(tmp_path, filters=('F212N',), product='align_o{obs}_crf')
    found = eb.enumerate_field_exposures(cfg, 'w51')       # in EXTENDED_EMISSION_FIELDS
    assert len(found[(None, 'F212N')]) == 2
    # ...and the same files are NOT claimed for a field that DOES destreak
    assert not eb.enumerate_field_exposures(cfg, 'arches')


def test_observation_keys_read_both_registry_shapes(eb):
    assert eb.field_observation_keys(
        {'proposal_prefix': 'jw02045-o001_t001_nircam_clear'}) == {('02045', '001')}
    assert eb.field_observation_keys(
        {'proposal_prefix': 'jw02211', 'observations': ['o023', 'o046']}) == \
        {('02211', '023'), ('02211', '046')}
    assert eb.field_observation_keys(
        {'proposal_prefix': ['jw01182-o004_t001_nircam_clear',
                             'jw02221-o001_t001_nircam_clear']}) == \
        {('01182', '004'), ('02221', '001')}


# ---- a partial --fields build must not truncate the index ----

def test_partial_field_build_carries_the_rest_of_the_index(mw, tmp_path):
    """`--fields <subset>` is the obvious way to refresh one field after
    re-staging it, and it rewrote index.html from that subset alone: a one-field
    rebuild reduced the front page from fifteen cards to one, with every other
    field's page still on disk and unreachable from it.  The per-field pages are
    written independently, so only the index had this coupling, and nothing in
    the output said so."""
    out = tmp_path / 'site'
    out.mkdir()
    for field in ('arches', 'm92', 'quintuplet'):
        (out / f'{field}.html').write_text('<html></html>')
    (out / '_fields_index.json').write_text(json.dumps([
        {'field': f, 'version': 'v1', 'group': None, 'preview': None,
         'n_images': 4, 'n_catalogs': 0}
        for f in ('arches', 'm92', 'quintuplet')]))

    # a run that rebuilt ONLY arches
    roster = {e['field']: e for e in
              json.loads((out / '_fields_index.json').read_text())}
    rebuilt = [{'field': 'arches', 'version': 'v2', 'group': None,
                'preview': None, 'n_images': 4, 'n_catalogs': 0}]
    for info in rebuilt:
        roster[info['field']] = info
    roster = {f: e for f, e in roster.items() if (out / f'{f}.html').is_file()}
    index = mw.render_index([roster[f] for f in sorted(roster)])
    for field in ('arches', 'm92', 'quintuplet'):
        assert f"{field}.html" in index, field
    assert 'v2' in index          # ...and the rebuilt field's new version shows


def test_index_drops_a_field_whose_page_is_gone(mw, tmp_path):
    """Carrying entries forward must not resurrect a field dropped from the
    release: a card pointing at a 404 is worse than no card."""
    out = tmp_path / 'site'
    out.mkdir()
    (out / 'arches.html').write_text('<html></html>')
    roster = {f: {'field': f, 'version': 'v1', 'group': None, 'preview': None,
                  'n_images': 1, 'n_catalogs': 0}
              for f in ('arches', 'retired')}
    roster = {f: e for f, e in roster.items() if (out / f'{f}.html').is_file()}
    index = mw.render_index([roster[f] for f in sorted(roster)])
    assert 'arches.html' in index
    assert 'retired.html' not in index


# ---- HDRTAB: what resample actually consumed ----
#
# The earlier rule read the association and then preferred a
# `<stem>_<asn_id>_crf.fits` twin if one existed on disk.  It named the wrong
# file for 25 of the 170 live staged mosaics.  Each shape below is one of those.

def _mosaic_with_hdrtab(path, inputs, **cards):
    from astropy.io import fits
    import numpy as np
    col = fits.Column(name='FILENAME', format='A80',
                      array=np.array(inputs, dtype='U80'))
    hdu = fits.PrimaryHDU()
    for key, value in cards.items():
        hdu.header[key] = value
    tab = fits.BinTableHDU.from_columns([col], name='HDRTAB')
    fits.HDUList([hdu, tab]).writeto(path, overwrite=True)
    return str(path)


def test_hdrtab_wins_over_the_association(eb, tmp_path):
    """Both are present and they disagree; HDRTAB is resample's own record."""
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    for tail in ('destreak', 'destreak_o001_crf'):
        _fits(pipe / f'jw01234001001_02101_00001_nrca1_{tail}.fits')
    _asn(pipe / 'a.json', 'o001', ['jw01234001001_02101_00001_nrca1_destreak.fits'])
    mosaic = _mosaic_with_hdrtab(
        pipe / 'm_i2d.fits',
        ['jw01234001001_02101_00001_nrca1_destreak.fits'],
        ASNTABLE='a.json', S_OUTLIR='SKIPPED')
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert [os.path.basename(f) for f in frames] == \
        ['jw01234001001_02101_00001_nrca1_destreak.fits']
    assert problem is None


def test_crf_that_replaces_the_cal_suffix_is_found(eb, tmp_path):
    """wd1 F150W.  The pipeline REPLACES `_cal` when it writes the Stage-3
    frame; the twin rule APPENDED, looked for `..._nrca1_cal_o001_crf.fits`,
    missed, and fell back to `_cal` -- shipping 96 frames with no outlier/CR
    flags while 96 correct ones sat in the same directory."""
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    _fits(pipe / 'jw01905001001_02101_00001_nrca1_cal.fits')
    _fits(pipe / 'jw01905001001_02101_00001_nrca1_o001_crf.fits')
    mosaic = _mosaic_with_hdrtab(
        pipe / 'm_i2d.fits', ['jw01905001001_02101_00001_nrca1_o001_crf.fits'],
        S_OUTLIR='COMPLETE')
    frames, _ = eb.exposures_for_mosaic(mosaic)
    assert [os.path.basename(f) for f in frames] == \
        ['jw01905001001_02101_00001_nrca1_o001_crf.fits']


def test_outlier_skipped_mosaic_is_not_given_a_crf(eb, tmp_path):
    """arches F323N, quintuplet F212N/F323N, four sickle bands.  A `_crf` for
    that exposure exists, but it belongs to the MERGED association while the
    shipped product is the per-module one."""
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    _fits(pipe / 'jw02045001001_02101_00001_nrcalong_destreak.fits')
    _fits(pipe / 'jw02045001001_02101_00001_nrcalong_destreak_o001_crf.fits')
    mosaic = _mosaic_with_hdrtab(
        pipe / 'm-f323n-nrca_i2d.fits',
        ['jw02045001001_02101_00001_nrcalong_destreak.fits'],
        S_OUTLIR='SKIPPED')
    frames, _ = eb.exposures_for_mosaic(mosaic)
    assert [os.path.basename(f) for f in frames] == \
        ['jw02045001001_02101_00001_nrcalong_destreak.fits']


def test_skymatch_inputs_are_offered_as_the_frames(eb, tmp_path):
    """sickle: 96 distinct `*_<n>_skymatch.fits`, one per exposure.  Not the
    per-exposure names they look nothing like, but they ARE what resample was
    handed and what that field's mosaic came from."""
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    names = [f'jw03958-o007_t001_nircam_clear-f187n-nrcb_{i}_skymatch.fits'
             for i in range(3)]
    for n in names:
        _fits(pipe / n)
    mosaic = _mosaic_with_hdrtab(pipe / 'm-f187n-nrcb_i2d.fits', names)
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert sorted(os.path.basename(f) for f in frames) == sorted(names)
    assert problem is None


def test_partial_hdrtab_list_says_partial(eb, tmp_path):
    """sgrb2 F2550W had 10 of 20 inputs elsewhere.  The old message said the
    frames were NOT offered while staging every frame it did find."""
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    _fits(pipe / 'a_o002_crf.fits')
    mosaic = _mosaic_with_hdrtab(pipe / 'm_i2d.fits',
                                 ['a_o002_crf.fits', 'b_o002_crf.fits'])
    frames, problem = eb.exposures_for_mosaic(mosaic)
    assert len(frames) == 1
    assert problem.count('PARTIAL') == 1 and '1 of 2' in problem


def test_a_quarantined_copy_is_never_offered(eb, tmp_path):
    """A backup directory holds a file of the RIGHT name and the WRONG
    generation -- sgrb2 keeps one under `stale_oldcrf_2026-07-11/` -- and
    `sorted` reaches it before the live tree."""
    live = tmp_path / 'NB' / 'F2550W' / 'pipeline'
    stale = tmp_path / 'F2550W' / 'pipeline' / 'stale_oldcrf_2026-07-11'
    live.mkdir(parents=True)
    stale.mkdir(parents=True)
    name = 'jw05365002001_02105_00001_mirimage_o002_crf.fits'
    _fits(live / name)
    _fits(stale / name)
    images = tmp_path / 'images'
    images.mkdir()
    mosaic = _mosaic_with_hdrtab(images / 'm_i2d.fits', [name])
    frames, problem = eb.exposures_for_mosaic(mosaic, search_root=tmp_path)
    assert len(frames) == 1 and problem is None
    assert 'stale' not in str(frames[0])


def test_association_search_prefers_the_mosaics_own_filter(eb, tmp_path):
    """Association filenames collide across filter directories.  An
    unconstrained `*/pipeline/` glob returns whichever sorts first, which handed
    gc2211's F277W mosaic the F200W association: 32 SW frames for 8 LW ones."""
    for filt, det, n in (('F200W', 'nrca1', 2), ('F277W', 'nrcalong', 1)):
        pipe = tmp_path / filt / 'pipeline'
        pipe.mkdir(parents=True)
        names = [f'jw02211023001_02201_{i:05d}_{det}_destreak_o023_crf.fits'
                 for i in range(n)]
        for nm in names:
            _fits(pipe / nm)
        _asn(pipe / 'shared_asn.json', 'o023', names)
    mosaic = _fits(tmp_path / 'F277W' / 'pipeline' / 'x-f277w-merged_i2d.fits',
                   ASNTABLE='shared_asn.json')
    os.remove(tmp_path / 'F277W' / 'pipeline' / 'shared_asn.json')
    frames, _ = eb.exposures_for_mosaic(mosaic, search_root=tmp_path)
    # F277W's own directory has no association left, so the fallback runs -- and
    # must not silently return F200W's.  Either it finds nothing, or it finds
    # LW frames; it must never offer the SW ones.
    assert all('nrca1' not in os.path.basename(f) for f in frames), frames


# ---- astrometry provenance ----
#
# The module shipped with zero test references. Its load-bearing rule is which
# reference leg a reader should quote, and the first version of that rule was a
# one-field generalisation that told readers to cite a 19-ARCSECOND offset.

@pytest.fixture(scope='module')
def ap():
    return _load('astrometry_provenance',
                 os.path.join(_REL, 'astrometry_provenance.py'))


def test_low_contrast_leg_is_never_the_one_to_quote(ap):
    """sgrc F115W, real values. The sparse leg reads 18968 mas at contrast 9
    while the dense leg reads 4.44 mas at contrast 325. Fixed text saying
    "quote the sparse number" published the 19-arcsecond one."""
    leg, why = ap.preferred_leg({'sparse_mas': 18968.11, 'sparse_contrast': 9.0,
                                 'dense_mas': 4.44, 'dense_contrast': 325.0})
    assert leg == 'dense', why


def test_sparse_is_chosen_where_sparse_is_the_solid_leg(ap):
    """arches F212N: the case the fixed rule was generalised from. It must still
    come out sparse -- the fix is choosing per filter, not flipping the default."""
    leg, _ = ap.preferred_leg({'sparse_mas': 1.22, 'sparse_contrast': 51.0,
                               'dense_mas': 9.27, 'dense_contrast': 41.0})
    assert leg == 'sparse'


def test_no_leg_is_quoted_when_none_reaches_the_floor(ap):
    """sgrc F182M: sparse 9801 mas at contrast 4.7, dense 11.68 at 10.8. Neither
    is a measurement, so neither is published."""
    leg, why = ap.preferred_leg({'sparse_mas': 9801.45, 'sparse_contrast': 4.67,
                                 'dense_mas': 11.68, 'dense_contrast': 10.83})
    assert leg is None
    assert 'contrast' in why


def test_a_leg_with_no_contrast_recorded_is_not_quoted(ap):
    """Absent contrast cannot clear a contrast floor. Treating it as passing
    would reinstate exactly the unguarded case."""
    assert ap.preferred_leg({'sparse_mas': 1.0})[0] is None


def test_summary_names_the_three_registration_states(ap, tmp_path):
    for state, expect in (("unregistered", "not registered"),
                          ("no-table", "no offsets table"),
                          ("table", "Pointing corrections")):
        rec = {"state": state, "ties": {},
               "table": {"name": "t.csv", "exists": True, "size_bytes": 10,
                         "modified": "2026-08-17T00:00:00", "sha256": "ab"}}
        assert expect in "\n".join(ap.summary_lines(rec)), state


def test_unregistered_summary_warns_rather_than_implying_a_tie(ap):
    text = "\n".join(ap.summary_lines({"state": "unregistered", "ties": {}}))
    assert "raw" in text and "assign_wcs" in text
    assert "Do not assume" in text


def test_highest_contrast_wins_when_both_legs_clear_the_floor(ap):
    """arches F323N: sparse contrast 58, dense 107, both above the floor. Taking
    the first usable leg rather than the strongest returns sparse here and
    passes every other case in this file, so it needs its own."""
    leg, why = ap.preferred_leg({'sparse_mas': 2.10, 'sparse_contrast': 58.0,
                                 'dense_mas': 9.33, 'dense_contrast': 107.0})
    assert leg == 'dense', why
    assert '107' in why


# ---- the frozen-version guard ----
#
# It had zero test references, and four independent deletions left the suite
# green -- including replacing the call with `if False:`, which literally
# reinstates the bug it was written to close.  Same shape as the defect itself:
# one path guarded, nothing stopping the next from being added unguarded.

def _release_root(tmp_path, versions=('v1.0-2026.06', 'v1.9-2026.12')):
    root = tmp_path / 'releases'
    for version in versions:
        (root / version).mkdir(parents=True)
    return root


def _staged_field(root, version, field='f'):
    field_dir = root / version / field
    field_dir.mkdir(parents=True, exist_ok=True)
    (field_dir / 'MANIFEST.json').write_text('{}')
    return field_dir


def test_guard_refuses_a_version_that_already_holds_this_field(sr, tmp_path):
    """Keyed on the FIELD DIRECTORY existing, not on version ordering.  The
    ordering check left the NEWEST published version writable with no flag:
    v1.3-2026.08/arches was `max(existing)` when it was written, so the guard
    added in the previous round would not have stopped it."""
    root = _release_root(tmp_path)
    _staged_field(root, 'v1.9-2026.12')
    refuse, why = sr.refuse_older_version('v1.9-2026.12', root, False, 'f')
    assert refuse and 'already holds a staged f release' in why
    # a version with no staged copy of THIS field stays writable
    assert not sr.refuse_older_version('v1.9-2026.12', root, False, 'other')[0]


def test_guard_survives_a_two_digit_minor(sr, tmp_path):
    """Lexicographic ordering inverts at the first two-digit minor: with v1.9
    and v1.10 on disk, frozen v1.9 was writable and current v1.10 was refused."""
    root = _release_root(tmp_path, ('v1.9-2026.08', 'v1.10-2026.12'))
    for version in ('v1.9-2026.08', 'v1.10-2026.12'):
        _staged_field(root, version)
    assert sr.refuse_older_version('v1.9-2026.08', root, False, 'f')[0]
    assert sr.refuse_older_version('v1.10-2026.12', root, False, 'f')[0]


def test_a_new_two_digit_minor_is_newer_than_v1_9(sr, tmp_path):
    """The ordering fallback (no staged copy of this field yet) compared names
    as strings, so a NEW v1.10 was refused as 'older than v1.9'.  Found staging
    the peppar v3 external catalog: `--version v1.10-2026.12` with v1.0-v1.9
    on disk exited 2."""
    root = _release_root(tmp_path, ('v1.0-2026.06', 'v1.8-2026.09',
                                    'v1.9-2026.10'))
    _staged_field(root, 'v1.9-2026.10')
    for field in ('f', 'other', None):
        assert not sr.refuse_older_version('v1.10-2026.12', root, False,
                                           field)[0]
    # A point release above v1.9 is newer as well.
    assert not sr.refuse_older_version('v1.9.1-2026.12', root, False, 'f')[0]
    # The fallback still refuses a NEW version that is genuinely older, and
    # names the numerically newest release, not the lexicographic maximum.
    (root / 'v1.10-2026.12').mkdir()
    refuse, why = sr.refuse_older_version('v1.9.1-2026.12', root, False, 'f')
    assert refuse and "('v1.10-2026.12')" in why
    refuse, why = sr.refuse_older_version('v1.8.1-2026.12', root, False, None)
    assert refuse and "('v1.10-2026.12')" in why


def test_release_version_key_orders_numerically(sr):
    names = ['v1.9-2026.10', 'v1.10-2026.12', 'v1.2-2026.08', 'v2.0-x',
             'v1.9.1-2026.12']
    assert sorted(names, key=sr.release_version_key) == [
        'v1.2-2026.08', 'v1.9-2026.10', 'v1.9.1-2026.12', 'v1.10-2026.12',
        'v2.0-x']


def test_same_numeric_version_later_suffix_is_newer(sr):
    assert (sr.release_version_key('v1.9-2026.10')
            < sr.release_version_key('v1.9-2026.12'))


def test_malformed_label_sorts_below_numeric_ones(sr):
    """A malformed directory must never become 'the newest release on disk'
    and refuse every real version.  `isdigit()` is true for '²' but `int()`
    raises on it, so the key uses `isdecimal()`."""
    k = sr.release_version_key
    assert k('vNext') < k('v1.0-2026.06')
    assert k('v1.9rc1-2026.12') < k('v1.9-2026.10')
    assert k('v1.9²-2026.12') < k('v1.9-2026.10')


def test_malformed_dir_on_disk_does_not_block_a_new_version(sr, tmp_path):
    for name in ('v1.9-2026.10', 'vNext', 'v1.9rc1-2026.12',
                 'v1.9²-2026.12'):
        (tmp_path / name).mkdir()
    assert not sr.refuse_older_version('v1.10-2026.12', tmp_path, False,
                                       None)[0]
    refuse, why = sr.refuse_older_version('v1.8-2026.12', tmp_path, False,
                                          None)
    assert refuse and "('v1.9-2026.10')" in why


def test_allow_older_version_is_what_permits_a_recut(sr, tmp_path):
    root = _release_root(tmp_path)
    _staged_field(root, 'v1.0-2026.06')
    assert sr.refuse_older_version('v1.0-2026.06', root, False, 'f')[0]
    assert not sr.refuse_older_version('v1.0-2026.06', root, True, 'f')[0]


def test_the_writers_enforce_the_guard_not_only_main(sr, eb, tmp_path,
                                                     nircam_field, monkeypatch):
    """The guard lived in two `main()` branches while these functions did the
    writing, so every non-CLI caller bypassed it -- including this suite, whose
    two `stage_exposures_only` tests were re-cutting a staged release with no
    flag and no complaint."""
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: field_dir)
    monkeypatch.setitem(sr.FIELDS, 'f', {'data_dir': nircam_field['root']})
    with pytest.raises(sr.FrozenReleaseError):
        sr.stage_exposures_only('f', 'v9-test', tmp_path / 'releases')
    with pytest.raises(sr.FrozenReleaseError):
        sr.stage([], 'f', 'v9-test', tmp_path / 'releases', 'copy', False)


def test_a_confident_but_large_offset_is_not_an_accuracy_figure(ap):
    """sgrb2 F300M: 127.96 mas at high contrast. The contrast floor filters
    CONFIDENCE and says nothing about MAGNITUDE, so a confident measurement of a
    large offset passed straight through as the value to quote -- 8x this
    repo's own FRAME_TOL_MAS, which refuses to stage a catalog that far off."""
    leg, why = ap.preferred_leg({'sparse_mas': 127.96, 'sparse_contrast': 900.0,
                                 'dense_mas': 131.0, 'dense_contrast': 800.0})
    assert leg is None
    assert 'finding' in why and '15 mas' in why


def test_equal_contrast_does_not_fall_back_to_list_order(ap):
    """`max()` returns the first maximum and sparse is first in the iteration
    tuple, so equal contrast reinstated exactly the case the contrast rule was
    written to stop."""
    leg, _ = ap.preferred_leg({'sparse_mas': 18968.11, 'sparse_contrast': 325.0,
                               'dense_mas': 4.44, 'dense_contrast': 325.0})
    assert leg == 'dense'


def test_identical_legs_are_reported_as_agreement(ap):
    """w51 records byte-identical vs_sparse and vs_full in all 11 filters. The
    page captioned them "the two references disagree", which is false for that
    whole field, and the choice fell to list order."""
    leg, why = ap.preferred_leg({'sparse_mas': 4.0, 'sparse_contrast': 143.0,
                                 'dense_mas': 4.0, 'dense_contrast': 143.0})
    assert leg == 'sparse'
    assert 'same value' in why


# ---- tie suppression ----
#
# This fix shipped in the same commit whose message said of the guard "IT HAD
# ZERO TESTS ... the same shape as the defect", and reproduced that exactly:
# four deletions of it left the suite green.

def _manifest_with_tie_page(sr, eb, nircam_field, built, ships_table=True):
    mosaic = _science(nircam_field['mosaic'])
    mosaic['dest'] = str(sr.assign_dest(mosaic, 'f'))
    mosaic['size_bytes'] = 1
    mosaic['url'] = sr.GLOBUS_HTTPS_BASE + '/x/' + mosaic['dest']
    files = [mosaic]
    if ships_table:
        files.append({'category': 'astrometry', 'kind': 'offsets_table',
                      'filter': None, 'iteration': None, 'observation': None,
                      'dest': 'astrometry/t.csv', 'size_bytes': 10,
                      'url': sr.GLOBUS_HTTPS_BASE + '/x/astrometry/t.csv'})
    return {'field': 'f', 'version': 'v9', 'group': None,
            'release_path': '/releases/v9/f', 'built': built, 'mode': 'copy',
            'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
            'globus_https_base': sr.GLOBUS_HTTPS_BASE, 'files': files}


def test_a_tie_measured_after_the_release_is_not_shown(mw, sr, eb, ap,
                                                       nircam_field, monkeypatch):
    """A v1.0-2026.06 page printed eight accuracy rows for its shipped solution,
    two of them measured two months after that version was cut."""
    monkeypatch.setitem(mw.FIELDS, 'f', {'data_dir': nircam_field['root']})
    monkeypatch.setattr(mw.astrometry_provenance, 'collect', lambda *a, **k: {
        'field': 'f', 'state': 'table',
        'table': {'name': 't.csv', 'exists': True, 'size_bytes': 10,
                  'modified': '2026-06-01T00:00:00', 'sha256': 'ab'},
        'ties': {'F212N': {'date': '2026-08-17T00:00:00Z', 'sparse_mas': 1.0,
                           'sparse_contrast': 90.0}}})
    man = _manifest_with_tie_page(sr, eb, nircam_field, '2026-06-01T00:00:00')
    html_out = mw.render_astrometry('f', man['files'], '/releases/v9/f',
                                    manifest_built=man['built'])
    assert 'F212N' not in html_out
    # ...and the same tie IS shown for a release built after it
    later = mw.render_astrometry('f', man['files'], '/releases/v9/f',
                                 manifest_built='2026-09-01T00:00:00')
    assert 'F212N' in later


def test_a_version_shipping_no_table_shows_no_ties(mw, sr, eb, ap, nircam_field,
                                                   monkeypatch):
    monkeypatch.setitem(mw.FIELDS, 'f', {'data_dir': nircam_field['root']})
    monkeypatch.setattr(mw.astrometry_provenance, 'collect', lambda *a, **k: {
        'field': 'f', 'state': 'table',
        'table': {'name': 't.csv', 'exists': True},
        'ties': {'F212N': {'date': '2026-01-01T00:00:00Z', 'sparse_mas': 1.0,
                           'sparse_contrast': 90.0}}})
    man = _manifest_with_tie_page(sr, eb, nircam_field, '2026-06-01T00:00:00',
                                  ships_table=False)
    html_out = mw.render_astrometry('f', man['files'], '/releases/v9/f',
                                    manifest_built=man['built'])
    assert 'does not ship a pointing-correction table' in html_out
    assert 'F212N' not in html_out


def test_suppressed_ties_are_not_reported_as_absent(mw, sr, eb, ap, nircam_field,
                                                    monkeypatch):
    """Suppressed is not absent. Falling through to "no reference-tie
    measurement is recorded for this field" put a false sentence on 20 live
    pages -- sgrc has 8 on record and its page said none did."""
    monkeypatch.setitem(mw.FIELDS, 'f', {'data_dir': nircam_field['root']})
    monkeypatch.setattr(mw.astrometry_provenance, 'collect', lambda *a, **k: {
        'field': 'f', 'state': 'table', 'table': {'name': 't.csv', 'exists': True},
        'ties': {'F212N': {'date': '2026-08-17T00:00:00Z', 'sparse_mas': 1.0,
                           'sparse_contrast': 90.0}}})
    man = _manifest_with_tie_page(sr, eb, nircam_field, '2026-06-01T00:00:00',
                                  ships_table=False)
    html_out = mw.render_astrometry('f', man['files'], '/releases/v9/f',
                                    manifest_built=man['built'])
    assert 'No reference-tie measurement is recorded' not in html_out
    assert 'measurement(s) exist for this field' in html_out
    # a field with genuinely none still says so
    monkeypatch.setattr(mw.astrometry_provenance, 'collect', lambda *a, **k: {
        'field': 'f', 'state': 'unregistered', 'table': None, 'ties': {}})
    none_out = mw.render_astrometry('f', man['files'], '/releases/v9/f',
                                    manifest_built=man['built'])
    assert 'No reference-tie measurement is recorded' in none_out


def test_readme_suppresses_the_same_ties_the_page_does(ap):
    """The README is the frozen, in-tarball surface and never got the webpage's
    treatment: it claimed a shipped frozen table for a field that ships none."""
    text = "\n".join(ap.summary_lines(
        {'state': 'table-not-shipped', 'table': {'name': 't.csv'}, 'ties': {}},
        n_on_record=8))
    assert 'does not ship a pointing-correction table' in text
    assert '8 reference-tie measurement(s) exist' in text
    assert 'frozen' not in text


def test_the_guard_creates_nothing_when_it_refuses(sr, eb, tmp_path,
                                                   nircam_field, monkeypatch):
    """A refusal that has already created the directory is not a refusal.
    Moving `assert_writable` after `field_dir.mkdir` survived every guard test,
    which asserted only that it raised."""
    field_dir = _staged_release(sr, eb, tmp_path, nircam_field)
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setitem(sr.FIELDS, 'f', {'data_dir': nircam_field['root']})
    fresh = tmp_path / 'releases' / 'v9-test' / 'brand-new'
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda field, version, root: fresh)
    (tmp_path / 'releases' / 'v9-test' / 'f').mkdir(parents=True, exist_ok=True)
    (tmp_path / 'releases' / 'v9-test' / 'f' / 'MANIFEST.json').write_text('{}')
    with pytest.raises(sr.FrozenReleaseError):
        sr.stage_exposures_only('f', 'v9-test', tmp_path / 'releases')
    assert not fresh.exists(), "refusal created the release directory anyway"


def test_a_rewritten_source_is_detected_as_diverged(eb, tmp_path):
    """The property hardlinks give up. Neither `astropy.writeto(overwrite=True)`
    nor `datamodel.save()` rewrites in place -- both allocate a NEW inode -- so
    a re-reduction leaves the release holding the older generation with nothing
    to show for it. A symlink would have followed along silently; a hardlink
    cannot, so the divergence is recorded and reported instead of assumed away.
    """
    src = tmp_path / 'frame.fits'
    _fits(src)
    manifest = {'files': [{'category': eb.EXPOSURE_CATEGORY, 'dest': 'e/f.fits',
                           'src': str(src),
                           'source_identity': eb.source_identity(src)}]}
    assert eb.diverged_frames(manifest) == []
    # the pipeline's write pattern -- delete and write anew. The inode number
    # is often REUSED immediately, which is why identity is not inode alone.
    os.remove(src)
    _fits(src, EXTRA=1)
    os.utime(src, (0, 0))
    diverged = eb.diverged_frames(manifest)
    assert len(diverged) == 1 and 'rewritten' in diverged[0][1]


def test_a_vanished_source_is_reported_too(eb, tmp_path):
    src = tmp_path / 'frame.fits'
    _fits(src)
    manifest = {'files': [{'category': eb.EXPOSURE_CATEGORY, 'dest': 'e/f.fits',
                           'src': str(src),
                           'source_identity': eb.source_identity(src)}]}
    os.remove(src)
    assert eb.diverged_frames(manifest) == [('e/f.fits', 'source is gone')]


def test_pruning_removes_hardlinked_orphans(sr, tmp_path):
    """Before the switch the pruner tested `is_symlink()`, which after it would
    have matched nothing and silently pruned no orphan at all -- while the bulk
    button still transfers the folder."""
    field_dir = tmp_path / 'field'
    (field_dir / 'exposures' / 'F212N').mkdir(parents=True)
    source = tmp_path / 'src.fits'
    _fits(source)
    keep = field_dir / 'exposures' / 'F212N' / 'keep.fits'
    drop = field_dir / 'exposures' / 'F212N' / 'drop.fits'
    os.link(source, keep)
    os.link(source, drop)
    removed, unexpected = sr.prune_exposure_orphans(
        field_dir, ['exposures/F212N/keep.fits'])
    assert removed == 1 and not unexpected
    assert keep.exists() and not drop.exists()


def test_pruning_leaves_a_sole_copy_alone(sr, tmp_path):
    """A frame with link count 1 is the release's ONLY copy of those bytes.
    Deleting it destroys data rather than unpublishing it."""
    field_dir = tmp_path / 'field'
    (field_dir / 'exposures').mkdir(parents=True)
    orphan = field_dir / 'exposures' / 'sole.fits'
    _fits(orphan)
    removed, unexpected = sr.prune_exposure_orphans(field_dir, [])
    assert removed == 0
    assert unexpected == ['exposures/sole.fits'] and orphan.exists()


# ---- curated images must not suppress the generated gallery ----

def test_curated_images_do_not_suppress_the_generated_previews(mw):
    """Stopping the curated render being re-emitted under a generated caption
    gated the ENTIRE preview block on `preview_from_curated`, so every field
    with a curated image lost all of its automatically-generated previews.
    brick went 3 curated + 4 generated -> 3, and arches, quintuplet, sgrb2,
    sickle, cloudc, gc2211 and wd2 lost theirs the same way. The curated
    survivors are why it read as "the good images are gone"."""
    manifest = {'field': 'f', 'version': 'v1', 'group': None,
                'release_path': '/releases/v1/f', 'built': '2026-08-18T00:00:00',
                'mode': 'copy', 'globus_collection_id': 'x',
                'globus_https_base': 'https://example.invalid', 'files': []}
    previews = [(f'assets/f_rgb_a_b_c.jpg', 'f_rgb_a_b_c'),
                (f'assets/f_rgb_d_e_g.jpg', 'f_rgb_d_e_g')]
    page = mw.render_field_page(
        'f', manifest, 'assets/f.jpg', previews=previews,
        curated=[('assets/curated_one.jpg', 'A curated render')],
        preview_from_curated=True)
    for rel, _ in previews:
        assert rel in page, rel
    # ...and the curated headline is NOT emitted a second time as a preview
    assert page.count("src='assets/f.jpg'") == 0


def test_a_field_without_curated_still_shows_its_preview(mw):
    manifest = {'field': 'f', 'version': 'v1', 'group': None,
                'release_path': '/releases/v1/f', 'built': '2026-08-18T00:00:00',
                'mode': 'copy', 'globus_collection_id': 'x',
                'globus_https_base': 'https://example.invalid', 'files': []}
    page = mw.render_field_page('f', manifest, 'assets/f.jpg',
                                preview_from_curated=False)
    assert "src='assets/f.jpg'" in page


# ---- the manifest must not ASSERT a link mode the entries contradict ----

def _no_hardlinks(src, dest):
    """`os.link` across filesystems -- brick's and cloudc's actual case."""
    raise OSError(18, 'Invalid cross-device link')



def test_exposure_mode_is_derived_from_the_entries(eb):
    """brick published 1200 entries each correctly recording
    `link_mode: "symlink"` -- its data are on a different filesystem from the
    release root, where `os.link` cannot work -- underneath a hardcoded
    `exposure_mode: "hardlink"`. The one key a consumer reads to learn how the
    frames were placed was the one key that could not disagree with reality."""
    assert eb.link_mode_summary([{'link_mode': 'hardlink'}] * 3) == 'hardlink'
    assert eb.link_mode_summary([{'link_mode': 'symlink'}] * 3) == 'symlink'
    assert eb.link_mode_summary(
        [{'link_mode': 'hardlink'}, {'link_mode': 'symlink'}]) == 'mixed'
    assert eb.link_mode_summary([]) is None


def test_full_staging_reports_the_symlink_fallback(eb, capsys):
    """The warning lived only on the `--exposures-only` path, so a full
    `stage()` of a cross-filesystem field placed 1200 unservable links and said
    nothing -- which is why the commit message read "1200 frames hardlinked"."""
    eb.report_symlink_fallbacks([{'dest': 'exposures/F212N/a.fits',
                                  'link_mode': 'symlink'},
                                 {'dest': 'exposures/F212N/b.fits',
                                  'link_mode': 'hardlink'}])
    out = capsys.readouterr().out
    assert 'WARNING' in out and '1 frame' in out and 'HTTPS' in out


def test_stage_itself_reports_the_fallback_not_just_the_helper(sr, eb,
                                                               tmp_path,
                                                               monkeypatch,
                                                               capsys):
    """The helper being pinned is not the property: what went wrong was that
    `stage()` never CALLED it, so a full staging of a cross-filesystem field
    placed 1200 unservable links in silence. Deleting the call must fail."""
    src = tmp_path / 'src' / 'jw01182001001_01101_00001_nrca1_cal.fits'
    src.parent.mkdir(parents=True)
    _fits(src)
    items = [{'category': eb.EXPOSURE_CATEGORY, 'kind': eb.EXPOSURE_KIND,
              'src': str(src), 'dest': 'exposures/F212N/' + src.name,
              'filter': 'F212N', 'observation': None, 'iteration': None,
              'size_bytes': src.stat().st_size}]
    root = tmp_path / 'releases'
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', root)
    monkeypatch.setattr(eb.os, 'link', _no_hardlinks)
    sr.stage(items, 'brick', 'v9', root, 'copy', False)
    out = capsys.readouterr().out
    assert 'WARNING' in out and 'symlink' in out and 'HTTPS' in out


def test_no_warning_when_every_frame_is_hardlinked(eb, capsys):
    eb.report_symlink_fallbacks([{'dest': 'x', 'link_mode': 'hardlink'}])
    assert capsys.readouterr().out == ''


def test_stage_writes_the_derived_mode_not_a_hardcoded_one(sr, eb, tmp_path,
                                                           monkeypatch):
    """End to end: the manifest `stage()` writes reports what actually happened
    to the frames."""
    src = tmp_path / 'src' / 'jw01182001001_01101_00001_nrca1_cal.fits'
    src.parent.mkdir(parents=True)
    _fits(src)
    items = [{'category': eb.EXPOSURE_CATEGORY, 'kind': eb.EXPOSURE_KIND,
              'src': str(src), 'dest': 'exposures/F212N/' + src.name,
              'filter': 'F212N', 'observation': None, 'iteration': None,
              'size_bytes': src.stat().st_size}]
    root = tmp_path / 'releases'
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', root)

    # brick's case: the release root and the field's data are on different
    # filesystems, so `os.link` cannot work and every frame falls back.
    monkeypatch.setattr(eb.os, 'link', _no_hardlinks)

    field_dir = sr.stage(items, 'brick', 'v9', root, 'copy', False)
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    entry_modes = {f.get('link_mode') for f in manifest['files']
                   if f['category'] == eb.EXPOSURE_CATEGORY}
    assert entry_modes == {'symlink'}
    assert manifest['exposure_mode'] == 'symlink'
    readme = (field_dir / 'README.md').read_text()
    assert 'SYMLINKS' in readme and 'Globus transfer' in readme
    # ...and the headline sentence does not still call them hardlinks
    assert 'HARDLINKS' not in readme


def test_symlinked_frames_are_not_offered_as_per_file_links(mw):
    """A symlink pointing out of the release tree 404s over the Globus HTTPS
    data plane while the transfer API follows it, so a per-frame anchor for one
    is a link that cannot work. The name is still listed; the bundle button,
    which transfers, is still offered."""
    exposures = [{'category': 'exposure', 'dest': 'exposures/F212N/a.fits',
                  'filter': 'F212N', 'observation': None, 'size_bytes': 10,
                  'url': 'https://example.invalid/a.fits',
                  'link_mode': 'symlink'}]
    page = mw.render_exposures('brick', exposures, '/releases/v9/brick',
                               lambda sub, label, cls='btn': f'<a>{label}</a>',
                               False)
    assert "href='https://example.invalid/a.fits'" not in page
    assert 'a.fits' in page and 'bundle' in page
    assert 'Globus transfer only' in page


def test_hardlinked_frames_keep_their_per_file_links(mw):
    exposures = [{'category': 'exposure', 'dest': 'exposures/F212N/a.fits',
                  'filter': 'F212N', 'observation': None, 'size_bytes': 10,
                  'url': 'https://example.invalid/a.fits',
                  'link_mode': 'hardlink'}]
    page = mw.render_exposures('brick', exposures, '/releases/v9/brick',
                               lambda sub, label, cls='btn': f'<a>{label}</a>',
                               False)
    assert "href='https://example.invalid/a.fits'" in page
    assert 'Globus transfer only' not in page


def test_check_exposures_reports_a_rewritten_source(sr, eb, tmp_path, capsys):
    """`diverged_frames` had no caller outside the tests while the README told
    readers the release "reports any that have diverged"."""
    src = tmp_path / 'src.fits'
    _fits(src)
    field_dir = tmp_path / 'releases' / 'v9' / 'brick'
    (field_dir / 'exposures').mkdir(parents=True)
    dest = field_dir / 'exposures' / 'a.fits'
    os.link(src, dest)
    manifest = {'field': 'brick', 'version': 'v9', 'exposure_mode': 'hardlink',
                'files': [{'category': eb.EXPOSURE_CATEGORY, 'src': str(src),
                           'dest': 'exposures/a.fits', 'link_mode': 'hardlink',
                           'source_identity': eb.source_identity(src)}]}
    (field_dir / 'MANIFEST.json').write_text(json.dumps(manifest))
    assert sr.check_exposures('brick', 'v9', tmp_path / 'releases') == 0
    src.unlink()                       # the pipeline's write pattern: new inode
    _fits(src, EXTRA=1)
    assert sr.check_exposures('brick', 'v9', tmp_path / 'releases') == 1
    assert 'diverged' in capsys.readouterr().out


# ---- the two remaining unpinned wiring lines ----

def test_stage_refuses_before_it_writes_anything(sr, tmp_path, monkeypatch):
    """The frozen-release guard is called INSIDE stage(), not only from main().
    Placement is the whole property: a guard that runs after the first copy has
    already written into a published version."""
    root = tmp_path / 'releases'
    field_dir = root / 'v9' / 'brick'
    field_dir.mkdir(parents=True)
    (field_dir / 'MANIFEST.json').write_text('{"files": []}')
    src = tmp_path / 'a_i2d.fits'
    _fits(src)
    items = [{'category': 'image', 'kind': 'science', 'src': str(src),
              'dest': 'images/F212N/a_i2d.fits', 'filter': 'F212N',
              'observation': None, 'iteration': None,
              'size_bytes': src.stat().st_size}]
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', root)
    with pytest.raises(sr.FrozenReleaseError):
        sr.stage(items, 'brick', 'v9', root, 'copy', False)
    assert not (field_dir / 'images').exists()
    assert json.loads((field_dir / 'MANIFEST.json').read_text()) == {'files': []}


def test_the_guard_runs_before_the_release_directory_is_created(sr, tmp_path,
                                                                monkeypatch):
    """The ORDERING leg is where placement can be observed: the field directory
    does not exist yet, so a guard called after `field_dir.mkdir()` refuses
    while leaving a directory behind in a version it just refused to write."""
    root = tmp_path / 'releases'
    (root / 'v1.4-2026.09').mkdir(parents=True)      # a newer release on disk
    src = tmp_path / 'a_i2d.fits'
    _fits(src)
    items = [{'category': 'image', 'kind': 'science', 'src': str(src),
              'dest': 'images/F212N/a_i2d.fits', 'filter': 'F212N',
              'observation': None, 'iteration': None,
              'size_bytes': src.stat().st_size}]
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', root)
    with pytest.raises(sr.FrozenReleaseError):
        sr.stage(items, 'brick', 'v1.0-2026.06', root, 'copy', False)
    assert not (root / 'v1.0-2026.06' / 'brick').exists()


def test_check_exposures_defaults_to_the_newest_staged_version(sr, eb, tmp_path,
                                                               monkeypatch):
    """The README this PR writes into every release prints
    `--check-exposures --field <field>` with no version. That invocation used to
    exit 2 on a missing required argument -- a documented command that does not
    run. Newest is by release number, not string order: 'v1.10' > 'v1.9'."""
    root = tmp_path / 'releases'
    for version in ('v1.9-2026.09', 'v1.10-2026.10'):
        field_dir = root / version / 'brick'
        field_dir.mkdir(parents=True)
        (field_dir / 'MANIFEST.json').write_text(json.dumps(
            {'field': 'brick', 'version': version, 'files': []}))
    assert sr.latest_staged_version('brick', root) == 'v1.10-2026.10'
    assert sr.latest_staged_version('wd1', root) is None
    assert sr.main(['--check-exposures', '--field', 'brick',
                    '--release-root', str(root)]) == 0


def test_the_page_passes_the_release_build_time_to_the_tie_section(mw,
                                                                  monkeypatch):
    """A tie measured AFTER the release was cut describes a later solution.
    render_astrometry filters on that, but only if render_field_page hands it
    the manifest's `built` -- a v1.0-2026.06 page printed eight rows of accuracy
    for its solution, two of them measured two months after it was cut."""
    monkeypatch.setitem(mw.FIELDS, 'zz_test', {})
    monkeypatch.setattr(mw.astrometry_provenance, 'collect', lambda f, cfg: {
        'state': 'table', 'table': {'name': 't.csv', 'exists': True,
                                    'size_bytes': 10, 'modified': 'x'},
        'ties': {'F212N': {'date': '2026-08-30T00:00:00', 'dense_mas': 3.0,
                           'dense_contrast': 99.0}}})
    table_entry = {'category': mw.astrometry_provenance.ASTROMETRY_CATEGORY,
                   'kind': 'offsets_table', 'dest': 'astrometry/t.csv',
                   'url': 'https://example.invalid/t.csv', 'filter': None,
                   'observation': None, 'iteration': None, 'size_bytes': 10}
    manifest = {'field': 'zz_test', 'version': 'v1', 'group': None,
                'release_path': '/releases/v1/zz_test', 'mode': 'copy',
                'built': '2026-08-01T00:00:00', 'globus_collection_id': 'x',
                'globus_https_base': 'https://example.invalid',
                'files': [table_entry]}
    page = mw.render_field_page('zz_test', manifest, None)
    assert 'F212N' not in page                     # measured after this release
    manifest_later = dict(manifest, built='2026-09-01T00:00:00')
    assert 'F212N' in mw.render_field_page('zz_test', manifest_later, None)


# ---- a release that ships frames and nothing else ----
def _exposures_only_manifest(sr, eb, nircam_field):
    """A manifest with detector frames and NO mosaic or catalog.

    This is what `--exposures-only --exposures-from-disk` writes, and what
    10678 released on 2026-09-15: the tiles land level-2 only, so the frames
    exist and the mosaics do not yet.
    """
    manifest = _manifest(sr, eb, nircam_field)
    manifest['files'] = [f for f in manifest['files']
                         if f['category'] == eb.EXPOSURE_CATEGORY]
    manifest['exposure_mode'] = 'hardlink'
    return manifest


def test_a_frames_only_release_says_why_there_are_no_mosaics(mw, sr, eb,
                                                             nircam_field):
    """An empty table under a heading cannot be read.

    A reader seeing `Mosaic images` over a bare header row cannot tell a
    withheld mosaic from one that was never drizzled, and the difference is
    the whole provenance question.  The page has to say which it is.
    """
    page = mw.render_field_page('f', _exposures_only_manifest(sr, eb,
                                                              nircam_field),
                                None)
    assert 'No mosaics in this release.' in page
    assert 'No catalogs in this release.' in page
    # and the reason names the actual relationship, not just the absence
    assert 'input to the mosaics' in page
    # the frames are still the deliverable
    assert 'Detector-frame exposures' in page
    assert '/exposures/F212N/' in page


def test_a_frames_only_release_renders_no_empty_table(mw, sr, eb,
                                                      nircam_field):
    """The header row is the part that reads as a broken page, so assert the
    table is gone rather than that a sentence was added beside it."""
    page = mw.render_field_page('f', _exposures_only_manifest(sr, eb,
                                                              nircam_field),
                                None)
    assert '<th>Type</th><th>Iteration</th>' not in page
    assert '<table><tr><th>Catalog</th>' not in page
    # the same page WITH mosaics and a catalog still draws both tables
    manifest = _manifest(sr, eb, nircam_field)
    manifest['files'] = manifest['files'] + [{
        'category': 'catalog', 'kind': 'catalog_full', 'filter': None,
        'iteration': 'm7', 'observation': None, 'instrument': 'NIRCam',
        'dest': 'catalogs/f_merged.fits', 'size_bytes': 1024,
        'version': 'v9-test',
        'url': sr.GLOBUS_HTTPS_BASE + '/releases/v9-test/f/catalogs/f_merged.fits',
    }]
    full = mw.render_field_page('f', manifest, None)
    assert '<th>Type</th><th>Iteration</th>' in full
    assert '<table><tr><th>Catalog</th>' in full
    assert 'No mosaics in this release.' not in full
    assert 'No catalogs in this release.' not in full


def test_the_index_card_counts_frames_when_that_is_all_there_is(mw):
    """`0 images  0 catalogs` reads as a broken release."""
    card = mw._card_counts({'n_images': 0, 'n_catalogs': 0,
                            'n_exposures': 1974})
    assert '1,974 detector-frame exposures' == card
    # a normal release keeps its own wording, with the frames named beside it
    mixed = mw._card_counts({'n_images': 12, 'n_catalogs': 3,
                             'n_exposures': 96})
    assert '12 images' in mixed and '3 catalogs' in mixed and '96 exposures' in mixed
    # and a release with no frames says nothing about them
    assert 'exposures' not in mw._card_counts({'n_images': 12, 'n_catalogs': 3,
                                               'n_exposures': 0})


# ---- the scoping that an empty observation list silently removes ----
def _two_observation_tree(tmp_path):
    """A field directory holding two observations' frames in ONE filter dir,
    which is how every multi-tile field on disk is laid out."""
    pipeline = tmp_path / 'F212N' / 'pipeline'
    pipeline.mkdir(parents=True)
    for obs in ('001', '002'):
        for exp in ('00001', '00002'):
            (pipeline / f'jw12345{obs}001_02101_{exp}_nrca1_destreak_'
                        f'o{obs}_crf.fits').write_bytes(b'')
    return {'data_dir': tmp_path, 'proposal_prefix': 'jw12345'}


def test_an_empty_observation_list_pools_every_tile_into_one_bundle(eb, tmp_path):
    """The failure this guards is not an empty release -- it is a differently
    shaped one, with no error.

    `enumerate_field_exposures` skips its scoping filter when the list is empty
    (`if keys and (prop, obs) not in keys`), and `multi` is
    `bool(observations)`, so dropping the list keeps every frame and throws
    away which observation each belongs to: one unlabelled bundle per filter,
    staged into one directory, every tile pooled.
    """
    cfg = _two_observation_tree(tmp_path)

    scoped = eb.enumerate_field_exposures(dict(cfg, observations=['o001', 'o002']),
                                          'zz_test')
    assert sorted(scoped) == [('o001', 'F212N'), ('o002', 'F212N')]
    assert all(obs is not None for obs, _ in scoped)

    unscoped = eb.enumerate_field_exposures(dict(cfg, observations=[]), 'zz_test')
    assert sorted(unscoped) == [(None, 'F212N')]
    # same frames, one heading -- which is why the list must never be emptied
    assert (sum(len(v) for v in unscoped.values())
            == sum(len(v) for v in scoped.values()))


def test_the_treasury_entry_keeps_its_observation_list(sr):
    """gc-treasury ships 34 tiles out of one directory per filter, so its
    entry carries the scoping that `enumerate_field_exposures` needs."""
    entry = sr.FIELDS['gc-treasury']
    observations = entry.get('observations')
    assert observations, 'the list is what scopes the scan; it cannot be empty'
    assert all(re.fullmatch(r'o\d{3}', o) for o in observations)
    keys = eb_module().field_observation_keys(entry)
    assert {prop for prop, _ in keys} == {'10678'}
    assert len(keys) == len(observations)


def eb_module():
    return _load('exposure_bundle', os.path.join(_REL, 'exposure_bundle.py'))


def test_a_frames_only_release_does_not_claim_a_mosaic_drizzled_them(
        mw, sr, eb, nircam_field):
    """"the mosaics above were drizzled from" describes something that is not
    on a frames-only page, and the provenance claim is genuinely weaker there:
    the frames come from a directory scan, not from an association."""
    page = mw.render_field_page('f', _exposures_only_manifest(sr, eb,
                                                              nircam_field),
                                None)
    assert 'the mosaics above were drizzled from' not in page
    assert 'No mosaic has been drizzled from them yet' in page
    # the normal page keeps the stronger claim
    full = mw.render_field_page('f', _manifest(sr, eb, nircam_field), None)
    assert 'the mosaics above were drizzled from' in full


def test_the_page_names_the_registered_observations_it_lacks(mw):
    """32 groups with no list leaves a reader unable to tell a complete tile
    from one registered last week with nothing reduced."""
    exposures = [{'observation': 'o127'}, {'observation': 'o128'}]
    note = mw._coverage_note('gc-treasury', exposures)
    assert '2 of' in note
    assert 'o098' in note                       # registered, nothing reduced
    assert 'o127' not in note                   # present, so not listed absent

    full = [{'observation': o}
            for o in mw.FIELDS['gc-treasury']['observations']]
    assert 'All' in mw._coverage_note('gc-treasury', full)
    # a field with no registry observation list says nothing rather than guessing
    assert mw._coverage_note('zz_not_a_field', exposures) == ''


# ---- publishing a release is not the same as staging one ----
def test_set_acl_without_stage_actually_grants(sr, monkeypatch, tmp_path):
    """`--set-acl` on an already-staged release used to hit the dry-run early
    return: "Dry run." printed, exit 0, and the release still private.

    A command that reports success while doing nothing is the failure mode that
    hides longest, because the person checking is the person who ran it.
    """
    field_dir = tmp_path / 'v9-test' / 'gc-treasury'
    field_dir.mkdir(parents=True)
    (field_dir / 'MANIFEST.json').write_text('{}')

    # The real entry's data_dir is a cluster path that does not exist on a CI
    # runner. It should not matter -- granting access to an already-staged
    # release says nothing about the pipeline disk -- and this test is what
    # says so: it points the entry at an empty tmp tree and still expects the
    # ACL to be granted.
    data_dir = tmp_path / 'pipeline'
    data_dir.mkdir()
    monkeypatch.setitem(sr.FIELDS['gc-treasury'], 'data_dir', data_dir)

    calls = []
    monkeypatch.setattr(sr, 'set_acl',
                        lambda *a, **kw: calls.append((a, kw)))
    rc = sr.main(['--field', 'gc-treasury', '--version', 'v9-test',
                  '--release-root', str(tmp_path), '--set-acl'])
    assert rc == 0
    assert len(calls) == 1, 'the ACL was never granted'

    # ... and with no staged release there is nothing to publish, which is an
    # error rather than a silent grant on a path that holds nothing.
    calls.clear()
    rc = sr.main(['--field', 'gc-treasury', '--version', 'v-absent',
                  '--release-root', str(tmp_path), '--set-acl'])
    assert rc == 1
    assert calls == []


def test_public_is_what_grants_anonymous_read(sr, monkeypatch):
    """`all_authenticated_users` still requires a free Globus login. It tests
    green for whoever runs it -- they are already logged in -- and stops every
    reader without a Globus account, which is most readers of a paper."""
    ran = []
    monkeypatch.setattr(sr.subprocess, 'run',
                        lambda cmd, **kw: ran.append(cmd))
    monkeypatch.setattr(sr, 'field_release_dir',
                        lambda *a, **kw: sr.GLOBUS_COLLECTION_ROOT / 'releases'
                        / 'v9-test' / 'gc-treasury')

    sr.set_acl('gc-treasury', 'v9-test', '/ignored')
    assert [c[-1] for c in ran] == ['--all-authenticated']

    ran.clear()
    sr.set_acl('gc-treasury', 'v9-test', '/ignored', public=True)
    assert [c[-1] for c in ran] == ['--all-authenticated', '--anonymous']


def test_set_acl_still_answers_to_the_argument_guards(sr, monkeypatch, tmp_path,
                                                      capsys):
    """Moving the grant ahead of discovery must not move it ahead of argparse.

    Above the `--version` guard it reached `field_release_dir` with None and
    raised TypeError where argparse should have said what was missing; above
    `--check-exposures` it published a release without ever running the check
    the user asked for.
    """
    monkeypatch.setattr(sr, 'set_acl', lambda *a, **kw: None)
    with pytest.raises(SystemExit) as caught:
        sr.main(['--field', 'gc-treasury', '--release-root', str(tmp_path),
                 '--set-acl'])
    assert caught.value.code == 2
    assert '--version is required' in capsys.readouterr().err

    # --check-exposures wins: publishing is not a substitute for checking
    seen = []
    monkeypatch.setattr(sr, 'check_exposures',
                        lambda *a, **kw: seen.append(a) or 0)
    granted = []
    monkeypatch.setattr(sr, 'set_acl', lambda *a, **kw: granted.append(a))
    rc = sr.main(['--field', 'gc-treasury', '--version', 'v9-test',
                  '--release-root', str(tmp_path), '--set-acl',
                  '--check-exposures'])
    assert rc == 0
    assert len(seen) == 1
    assert granted == []


# ---- what produced the frames ----
def test_the_page_states_the_command_and_the_ramp_setting(mw, sr, eb,
                                                          nircam_field):
    """A release page that does not say what produced the files is asking the
    reader to trust it. The Stage-1 setting is the one that changes what is IN
    them: with `suppress_one_group` on, a 1-group ramp is discarded instead of
    fit, and the brightest stars lose their only unsaturated measurement.
    """
    manifest = _manifest(sr, eb, nircam_field)
    for item in manifest['files']:
        if item['category'] == eb.EXPOSURE_CATEGORY:
            item['provenance'] = {'GCTAG': '2026-09-13_PR867_dca0c5d-dirty',
                                  'CAL_VER': '1.21.0.dev314+g61bd2fe47',
                                  'CRDS_CTX': 'jwst_1596.pmap'}
    page = mw.render_field_page('f', manifest, None)

    assert 'How these frames were produced' in page
    assert 'PipelineRerunNIRCAM-LONG.py' in page
    assert 'suppress_one_group=False' in page
    assert '1-group ramp is FIT' in page
    # the versions come from the staged files, not from the running checkout
    assert '2026-09-13_PR867_dca0c5d-dirty' in page
    assert 'jwst_1596.pmap' in page


def test_the_internal_storage_note_is_gone(mw, sr, eb, nircam_field):
    """`they cost no extra storage` is an accounting note to the maintainer.
    What a downloader needs from that paragraph is that the frames are live
    products and are not checksummed."""
    page = mw.render_field_page('f', _manifest(sr, eb, nircam_field), None)
    assert 'cost no extra storage' not in page
    assert 'CHECKSUMS.sha256' in page          # the part that is for the reader


def test_several_pipeline_versions_are_reported_as_several(mw, sr, eb,
                                                           nircam_field):
    """The frames of one release are reduced over days as tiles arrive, so
    there is no single version. Quoting one would be the useful-looking wrong
    answer; the page shows each with its frame count."""
    manifest = _manifest(sr, eb, nircam_field)
    frames = [i for i in manifest['files']
              if i['category'] == eb.EXPOSURE_CATEGORY]
    assert len(frames) >= 2, 'fixture needs at least two frames'
    for i, item in enumerate(frames):
        item['provenance'] = {'GCTAG': f'2026-09-1{3 + (i % 2)}_PR{867 + i}_abc'}
    page = mw.render_field_page('f', manifest, None)
    for item in frames:
        assert item['provenance']['GCTAG'] in page
    assert 'More than one <code>GCTAG</code>' in page


def test_the_ramp_setting_on_the_page_is_the_one_the_pipeline_passes():
    """The page states a parameter that the JWST metadata does not record --
    `cal_step.ramp_fit` says COMPLETE, never with what -- so the only thing
    keeping the claim true is the source it is read from. If the pipeline stops
    passing it, this fails rather than the page quietly lying."""
    import re
    root = os.path.normpath(os.path.join(_REL, '..', '..'))
    for name in ('PipelineRerunNIRCAM-LONG.py', 'PipelineMIRI.py',
                 'PipelineRerunNIRISS.py'):
        path = os.path.join(root, 'jwst_gc_pipeline', 'reduction', name)
        src = open(path).read()
        # quote-agnostic: the neighbouring "refpix" key is already written
        # both ways in the same dict literal
        assert re.search(r"""["']suppress_one_group["']\s*:\s*False""", src), name
        assert re.search(r"""["']refpix["']\s*:\s*\{\s*["']use_side_ref_pixels""",
                         src), name
        # The page says `expand_large_events` is NOT disabled despite a source
        # comment saying it should be.  If someone acts on that comment, this
        # fails rather than the page keeping a claim that has quietly become
        # false -- the page claim with the least chance of being noticed.
        assert 'expand_large_events' not in re.sub(r'#[^\n]*', '', src), name


def test_staging_records_the_provenance_the_frames_carry(sr, tmp_path,
                                                         monkeypatch):
    """The page renders what the MANIFEST holds, so the rendering tests pass
    whether or not anything ever recorded it.

    Dropping `"provenance": frame_provenance(path)` from `_exposures_from_disk`
    leaves every page test green and ships a release whose version table is
    silently absent. This is the assertion that fails instead.

    Compared against what the file says rather than against literals: the
    GCTAG/GCPIPEV cards are stamped at WRITE time by
    `jwst_gc_pipeline.provenance`, so a fixture that writes them reads back the
    current checkout's values, not the ones it typed. Asserting equality with
    `fits.getheader` makes this "recorded what the file says" rather than
    "recorded what I typed twice".
    """
    from astropy.io import fits
    import numpy as np

    data_dir = tmp_path / 'field'
    pipeline = data_dir / 'F212N' / 'pipeline'
    pipeline.mkdir(parents=True)
    frame = pipeline / 'jw12345001001_02101_00001_nrca1_destreak_o001_crf.fits'
    hdu = fits.PrimaryHDU(np.zeros((2, 2), dtype='float32'))
    hdu.header['CAL_VER'] = '1.21.0.dev314+g61bd2fe47'
    hdu.header['CRDS_CTX'] = 'jwst_1596.pmap'
    fits.HDUList([hdu]).writeto(frame)

    monkeypatch.setitem(sr.FIELDS, 'zz_prov', {
        'data_dir': data_dir, 'proposal_prefix': 'jw12345',
        'observations': ['o001'],
    })
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path)

    items = sr._exposures_from_disk('zz_prov', 'v9-test',
                                    tmp_path / 'v9-test' / 'zz_prov')
    assert len(items) == 1, items
    recorded = items[0].get('provenance')
    assert recorded, 'nothing recorded the frame provenance'

    # Named, not read from the constant under test. Taking the expectation
    # from `sr.FRAME_PROVENANCE_KEYS` means a constant that lists less is
    # asked for less: narrowing it to ("CAL_VER", "CRDS_CTX") dropped GCTAG
    # and GCPIPEV from every staged release and every version table with the
    # suite still green. Those two are the pipeline-identifying pair the
    # fifteen-distinct-tags reporting rests on.
    expected = {'GCTAG', 'GCPIPEV', 'CAL_VER', 'CRDS_CTX'}
    assert set(sr.FRAME_PROVENANCE_KEYS) == expected
    on_disk = fits.getheader(frame, 0)
    for key in sorted(expected):
        assert key in recorded, key
        assert recorded[key] == str(on_disk[key]).strip(), key


def test_exposure_instruments_withholds_the_other_instruments_frames(
        sr, tmp_path, monkeypatch):
    """gc-treasury v1.9 ships NIRCam frames only: the MIRI F770W parallels
    carry neither the per-visit image roll nor their bulk correction (#956),
    and the joint catalog's roll gate refuses a release that holds them.
    `exposure_instruments` is what keeps them out; without it a MIRI frame
    reaches the release and the gate refuses the whole staging run."""
    from astropy.io import fits
    import numpy as np

    data_dir = tmp_path / 'field'
    names = {
        'F212N': 'jw12345001001_02101_00001_nrca1_destreak_o001_crf.fits',
        'F770W': 'jw12345001001_02101_00001_mirimage_o001_crf.fits',
    }
    for filt, name in names.items():
        pipeline = data_dir / filt / 'pipeline'
        pipeline.mkdir(parents=True)
        fits.HDUList([fits.PrimaryHDU(np.zeros((2, 2), dtype='float32'))]
                     ).writeto(pipeline / name)

    config = {'data_dir': data_dir, 'proposal_prefix': 'jw12345',
              'observations': ['o001']}
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path)

    monkeypatch.setitem(sr.FIELDS, 'zz_inst', dict(config))
    both = sr._exposures_from_disk('zz_inst', 'v9-test',
                                   tmp_path / 'v9-test' / 'zz_inst')
    assert sorted(it['instrument'] for it in both) == ['MIRI', 'NIRCam']

    monkeypatch.setitem(sr.FIELDS, 'zz_inst',
                        dict(config, exposure_instruments=['NIRCam']))
    kept = sr._exposures_from_disk('zz_inst', 'v9-test',
                                   tmp_path / 'v9-test' / 'zz_inst')
    assert [it['instrument'] for it in kept] == ['NIRCam']
    assert os.path.basename(kept[0]['src']) == names['F212N']


def test_the_recorded_keys_and_the_rendered_keys_are_the_same_set(sr, mw):
    """The list lives twice -- `stage_release` records it, `make_webpage`
    renders it -- and nothing compared them. Narrowing either alone drops rows
    from the version table silently, since the renderer only shows keys it
    knows and the recorder only writes keys it lists."""
    assert set(sr.FRAME_PROVENANCE_KEYS) == set(mw.FRAME_PROVENANCE_ORDER)


# ---------------------------------------------------------------------------
# gc-treasury joint NIRCam catalog (stage_release.stage_joint_catalog)
# ---------------------------------------------------------------------------
# These build a fake joint-catalog BUILD DIRECTORY -- a tiny stand-in
# .fits/.parquet (neither `check_joint_catalog` nor `stage_joint_catalog` reads
# their CONTENT, only their existence and their sha256) plus a real
# `.prov.json` in the shape `treasury_joint_catalog.build_joint_catalog`
# actually writes (`gate_override` is `None` or
# `{'allow_overlap_fail_reason': <reason>}`, never a bare string).
#
# Roll-table provenance (PR #1091 review, Blocking 2): every tile here
# defaults to the SAME fake sha (`DEFAULT_ROLL_SHA`), and `_joint_field`
# monkeypatches `roll_table_versions`/`current_roll_table_sha` so that sha IS
# the current one -- the per-observation value check then passes trivially
# for every test that does not care about it. Tests that DO exercise the
# roll-table gate override both.
DEFAULT_ROLL_SHA = 'aaaaaaaaaaaa'
ALT_ROLL_SHA = 'bbbbbbbbbbbb'


def _joint_build(root, name='2026-10-04_test', n_rows_total=100, n_tiles=2,
                 n_clusters=3, roll_corrected=True, tiles_roll=None,
                 n_failed=0, n_overlapping=1, tol_mas=30.0,
                 gate_override=None, pipeline_tag='tag-abc',
                 write_parquet=True, write_prov=True, dedup_radius_arcsec=0.2,
                 tiles_rollctab=None, tiles_path=None, write_tile_m8=True,
                 tile_m8_rollctab=None, tile_kind=None, halo_ring=None,
                 one_frame_ghost=None):
    build_dir = root / name
    build_dir.mkdir(parents=True)
    stem = 'gctreasury10678_joint_nircam'
    (build_dir / f'{stem}.fits').write_bytes(('FITSDATA-%s' % name).encode())
    if write_parquet:
        (build_dir / f'{stem}.parquet').write_bytes(b'PARQUETDATA')
    if tiles_roll is None:
        tiles_roll = {'o100': roll_corrected, 'o101': roll_corrected}
    if tiles_rollctab is None:
        tiles_rollctab = {o: f'sha1:{DEFAULT_ROLL_SHA}' for o in tiles_roll}
    tiles_path = dict(tiles_path or {})
    if write_tile_m8:
        # The per-tile m8 tables `stage_joint_catalog` ships beside the joint
        # table live in the directory the build read each tile from; give
        # every tile a path there and an m8 table whose ROLLCTAB matches
        # (or, via `tile_m8_rollctab`, deliberately does not).
        tile_dir = root.parent / f'tiles_{name}'
        tile_dir.mkdir(parents=True, exist_ok=True)
        for o in tiles_roll:
            if o in tiles_path:
                continue
            obs = o if o.startswith('o') else f'o{o}'
            tile = tile_dir / f'tile_m7_{obs}.fits'
            tile.write_bytes(b'TILE')
            tiles_path[o] = str(tile)
            rollctab = (tile_m8_rollctab or {}).get(
                o, tiles_rollctab.get(o) or f'sha1:{DEFAULT_ROLL_SHA}')
            iteration = 'm8_dedup' if tile_kind == 'm8_dedup' else 'm8'
            _tile_m8_fits(tile_dir / ('basic_merged_indivexp_photometry_tables_'
                                      f'merged_resbgsub_{iteration}_{obs}.fits'),
                          rollctab)
    if write_prov:
        prov = {
            'pipeline_tag': pipeline_tag,
            'n_rows_total': n_rows_total,
            'n_tiles': n_tiles,
            'n_clusters': n_clusters,
            'roll_corrected': roll_corrected,
            'dedup_radius_arcsec': dedup_radius_arcsec,
            **({'tile_kind': tile_kind} if tile_kind else {}),
            **({'halo_ring': halo_ring} if halo_ring else {}),
            **({'one_frame_ghost': one_frame_ghost} if one_frame_ghost else {}),
            'overlap_gate': {
                'tol_mas': tol_mas, 'n_pairs_checked': 1,
                'n_overlapping': n_overlapping, 'n_failed': n_failed,
            },
            'gate_override': gate_override,
            'tiles': {
                o: dict({'roll_corrected': v, 'rollctab': tiles_rollctab.get(o)},
                       **({'path': tiles_path[o]} if o in tiles_path else {}))
                for o, v in tiles_roll.items()
            },
        }
        (build_dir / f'{stem}.prov.json').write_text(json.dumps(prov))
    return build_dir


def _tile_m8_fits(path, rollctab):
    from astropy.io import fits
    hdu = fits.PrimaryHDU()
    if rollctab is not None:
        hdu.header['ROLLCTAB'] = rollctab
    hdu.writeto(path, overwrite=True)


def _joint_field(sr, monkeypatch, tmp_path, field='zz_joint'):
    """Register `field` in sr.FIELDS with a joint_catalog_root under tmp_path,
    and point GLOBUS_COLLECTION_ROOT there -- the same pattern every other
    test in this module uses for the exposures-only path, applied here.

    Also monkeypatches the roll-table resolvers (PR #1091 review) to a fixed,
    fake default so every test that is not specifically about the roll-table
    gate does not depend on real git history -- `DEFAULT_ROLL_SHA` covers
    both the catalog-tile obsid convention this fixture file already uses
    ('o100'/'o101') and the bare (no 'o') convention real frame filenames and
    `roll_corrections.csv` rows use ('100'/'101')."""
    root = tmp_path / 'catalogs_joint'
    monkeypatch.setitem(sr.FIELDS, field, {
        'joint_catalog_root': root,
        # `write_readme` -> `astrometry_provenance.collect` reads
        # `field_cfg["data_dir"]` unconditionally; this field is not in
        # `alignment_config.ALIGNMENT_CONFIG` so it resolves to "unregistered"
        # and never touches the directory's contents.
        'data_dir': tmp_path / 'pipeline_data_dir',
    })
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path / 'releases')
    monkeypatch.setattr(sr, 'roll_table_versions', lambda: {
        DEFAULT_ROLL_SHA: {('10678', 'o100'): 1.0, ('10678', 'o101'): 1.0,
                           ('10678', '100'): 1.0, ('10678', '101'): 1.0},
    })
    monkeypatch.setattr(sr, 'current_roll_table_sha', lambda: DEFAULT_ROLL_SHA)
    # The frozen-stage checkpoint gate (issue #1236) reads the real
    # checkpoint tree for the field; this fake field has none, which the gate
    # (correctly) refuses as unverified.  Tests that are not about that gate
    # see it pass; the ones that are override this.
    monkeypatch.setattr(sr, 'run_checkpoint_gate', lambda cmd: 0)
    return root


def _frame_fits(path, rollarc=None):
    """A minimal 2-HDU FITS (PRIMARY + 'SCI') for the Blocking-1 frame-roll
    gate. The caller picks a filename of the form ``jw<prog>-o<obs>_...`` so
    ``image_roll_wcs._prog_obs_from_name`` resolves (program, observation)
    straight from the name, with no header-only fallback needed."""
    from astropy.io import fits
    import numpy as np
    primary = fits.PrimaryHDU()
    sci = fits.ImageHDU(data=np.zeros((2, 2), dtype='float32'), name='SCI')
    if rollarc is not None:
        sci.header['ROLLARC'] = float(rollarc)
    fits.HDUList([primary, sci]).writeto(path, overwrite=True)
    return str(path)


def _exposure_item(sr, src, dest='exposures/F212N/frame.fits', filter='F212N'):
    return {
        'category': sr.exposure_bundle.EXPOSURE_CATEGORY,
        'kind': sr.exposure_bundle.EXPOSURE_KIND,
        'filter': filter, 'iteration': None, 'observation': None,
        'src': str(src), 'dest': dest,
        'size_bytes': os.path.getsize(src), 'version': 'v9-test',
    }


def test_discover_joint_catalog_picks_the_newest_prov_by_mtime(sr, tmp_path,
                                                                monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    older = _joint_build(root, name='2026-09-01_old')
    newer = _joint_build(root, name='2026-10-04_new')
    old_prov = next(older.glob('*.prov.json'))
    new_prov = next(newer.glob('*.prov.json'))
    now = os.path.getmtime(new_prov)
    os.utime(old_prov, (now - 1000, now - 1000))
    os.utime(new_prov, (now, now))
    chosen = sr.discover_joint_catalog('zz_joint')
    assert chosen == newer


def test_discover_joint_catalog_an_explicit_build_dir_wins(sr, tmp_path,
                                                            monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    newer = _joint_build(root, name='2026-10-04_new')
    older = _joint_build(root, name='2026-09-01_old')
    assert sr.discover_joint_catalog('zz_joint', build_dir=older) == older
    del newer  # unused beyond establishing "newer exists but is not chosen"


def test_discover_joint_catalog_refuses_an_unregistered_field(sr):
    with pytest.raises(sr.JointCatalogGateError, match='joint_catalog_root'):
        sr.discover_joint_catalog('zz_not_registered_joint_field')


def test_discover_joint_catalog_refuses_an_empty_root(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    root.mkdir(parents=True, exist_ok=True)
    with pytest.raises(sr.JointCatalogGateError, match='no joint-catalog build'):
        sr.discover_joint_catalog('zz_joint')


def test_check_joint_catalog_happy_path(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    summary = sr.check_joint_catalog(build_dir)
    assert summary['n_rows_total'] == 100
    assert summary['n_tiles'] == 2
    assert summary['n_clusters'] == 3
    assert summary['overlap_n_overlapping'] == 1
    assert summary['overlap_n_failed'] == 0
    assert summary['overlap_tol_mas'] == 30.0
    assert summary['gate_override'] is None
    assert summary['pipeline_tag'] == 'tag-abc'
    assert summary['roll_corrected'] is True
    assert summary['build_dir'] == str(build_dir)


def test_check_joint_catalog_refuses_overlap_failures_with_no_override(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, n_failed=2)
    with pytest.raises(sr.JointCatalogGateError, match='2 failing'):
        sr.check_joint_catalog(build_dir)


def test_check_joint_catalog_allows_a_recorded_override(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(
        root, n_failed=1,
        gate_override={'allow_overlap_fail_reason':
                       'o100|o101 known 40 mas, tracked in #999'})
    summary = sr.check_joint_catalog(build_dir)
    assert summary['overlap_n_failed'] == 1
    assert summary['gate_override']['allow_overlap_fail_reason'].startswith(
        'o100|o101')


def test_check_joint_catalog_refuses_a_raw_build(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, roll_corrected=False,
                             tiles_roll={'o100': False, 'o101': False})
    with pytest.raises(sr.JointCatalogGateError, match='roll_corrected'):
        sr.check_joint_catalog(build_dir)


def test_check_joint_catalog_refuses_a_mixed_build(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, roll_corrected=True,
                             tiles_roll={'o100': True, 'o101': False})
    with pytest.raises(sr.JointCatalogGateError, match='NOT roll-corrected'):
        sr.check_joint_catalog(build_dir)


def test_check_joint_catalog_refuses_a_missing_parquet(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, write_parquet=False)
    with pytest.raises(sr.JointCatalogGateError, match='incomplete'):
        sr.check_joint_catalog(build_dir)


def test_check_joint_catalog_refuses_an_empty_table(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, n_rows_total=0)
    with pytest.raises(sr.JointCatalogGateError, match='n_rows_total'):
        sr.check_joint_catalog(build_dir)


def test_stage_joint_catalog_gate_failure_writes_nothing(sr, tmp_path,
                                                          monkeypatch):
    _joint_field(sr, monkeypatch, tmp_path)
    root = tmp_path / 'catalogs_joint'
    _joint_build(root, n_failed=3)
    field_dir = tmp_path / 'releases' / 'v9-test' / 'zz_joint'
    with pytest.raises(sr.JointCatalogGateError):
        sr.stage_joint_catalog('zz_joint', 'v9-test', tmp_path / 'releases')
    assert not field_dir.exists()


def test_stage_joint_catalog_happy_path_fresh_release(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    field_dir, n = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    assert n == 5
    assert field_dir == tmp_path / 'releases' / 'v9-test' / 'zz_joint'
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    catalog_items = [f for f in manifest['files'] if f['category'] == 'catalog']
    assert len(catalog_items) == 5
    kinds = sorted(f['kind'] for f in catalog_items)
    assert kinds == ['catalog_joint', 'catalog_joint', 'catalog_joint_provenance',
                     'catalog_tile', 'catalog_tile']
    tiles = sorted((f['observation'], f['dest']) for f in catalog_items
                   if f['kind'] == 'catalog_tile')
    assert tiles == [
        ('o100', 'catalogs/basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_o100.fits'),
        ('o101', 'catalogs/basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_o101.fits')]
    for f in catalog_items:
        assert (field_dir / f['dest']).is_file()
        assert 'sha256' in f
    checksums = (field_dir / 'CHECKSUMS.sha256').read_text()
    for f in catalog_items:
        assert f['dest'] in checksums
    assert manifest['joint_catalog_added']
    assert manifest['joint_catalog']['n_rows_total'] == 100


# ---- the frozen-stage astrometry checkpoint gate on the joint path (#1236) ----
def _gate_seen(sr, monkeypatch, rc):
    """Replace the subprocess with one returning `rc`; record its argv."""
    seen = []

    def fake(cmd):
        seen.append(cmd)
        return rc
    monkeypatch.setattr(sr, 'run_checkpoint_gate', fake)
    return seen


def test_joint_catalog_runs_the_checkpoint_gate_on_its_shipped_stages(
        sr, tmp_path, monkeypatch):
    """The full path runs check_astrometry_checkpoints.py; --joint-catalog
    returned before reaching it.  Same gate, scoped to m7,m8 -- the stages
    whose products this path ships -- and to the field's observations."""
    root = _joint_field(sr, monkeypatch, tmp_path)
    monkeypatch.setitem(sr.FIELDS['zz_joint'], 'proposal_prefix', 'jw10678')
    monkeypatch.setitem(sr.FIELDS['zz_joint'], 'observations', ['o100', 'o101'])
    _joint_build(root)
    seen = _gate_seen(sr, monkeypatch, 0)
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    assert len(seen) == 1
    cmd = seen[0]
    assert cmd[1].endswith('check_astrometry_checkpoints.py')
    assert cmd[2:] == ['--field', 'zz_joint', '--scan',
                       '--observations', '10678-100,10678-101',
                       '--shipped-stages', 'm7,m8']
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    gate = manifest['joint_catalog']['checkpoint_gate']
    assert gate['result'] == 'passed' and gate['rc'] == 0
    assert gate['shipped_stages'] == ['m7', 'm8']
    assert 'Frozen-stage astrometry checkpoints (m7, m8; 2 observation(s)): passed.' \
        in (field_dir / 'README.md').read_text()


@pytest.mark.parametrize('rc,expect', [
    (1, 'checkpoint FAILED'),
    (2, 'could not be read'),
    (3, 'no current astrometry checkpoint verdict'),
    (127, 'could not run (rc=127)'),
])
def test_joint_catalog_refuses_on_a_red_checkpoint_gate_and_writes_nothing(
        sr, tmp_path, monkeypatch, rc, expect):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    _gate_seen(sr, monkeypatch, rc)
    with pytest.raises(sr.JointCatalogGateError, match=re.escape(expect)):
        sr.stage_joint_catalog('zz_joint', 'v9-test', tmp_path / 'releases')
    assert not (tmp_path / 'releases').exists()


def test_joint_catalog_cli_refuses_a_failed_checkpoint(sr, tmp_path, monkeypatch,
                                                       capsys):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    _gate_seen(sr, monkeypatch, 1)
    monkeypatch.delenv('ALLOW_REGISTRATION_FAIL', raising=False)
    rc = sr.main(['--field', 'zz_joint', '--version', 'v9-test',
                  '--release-root', str(tmp_path / 'releases'),
                  '--joint-catalog'])
    assert rc == 2
    assert 'checkpoint FAILED' in capsys.readouterr().err
    assert not (tmp_path / 'releases').exists()


def test_joint_catalog_override_flag_alone_is_refused(sr, tmp_path, monkeypatch,
                                                      capsys):
    """Same two-factor override as the full path: one flag cannot turn a red
    gate green."""
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    seen = _gate_seen(sr, monkeypatch, 1)
    monkeypatch.delenv('ALLOW_REGISTRATION_FAIL', raising=False)
    rc = sr.main(['--field', 'zz_joint', '--version', 'v9-test',
                  '--release-root', str(tmp_path / 'releases'),
                  '--joint-catalog', '--allow-registration-fail'])
    assert rc == 2
    assert 'also requires ALLOW_REGISTRATION_FAIL=1' in capsys.readouterr().err
    assert seen == []                       # refused before the gate ran
    assert not (tmp_path / 'releases').exists()


def test_joint_catalog_two_factor_override_stages_and_records_it(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    _gate_seen(sr, monkeypatch, 1)
    monkeypatch.setenv('ALLOW_REGISTRATION_FAIL', '1')
    rc = sr.main(['--field', 'zz_joint', '--version', 'v9-test',
                  '--release-root', str(tmp_path / 'releases'),
                  '--joint-catalog', '--allow-registration-fail'])
    assert rc == 0
    field_dir = tmp_path / 'releases' / 'v9-test' / 'zz_joint'
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    gate = manifest['joint_catalog']['checkpoint_gate']
    assert gate['result'] == 'overridden' and gate['rc'] == 1
    assert '**OVERRIDDEN** (gate exit code 1' in \
        (field_dir / 'README.md').read_text()


def test_stage_joint_catalog_preserves_an_existing_manifest(sr, tmp_path,
                                                             monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    field_dir = tmp_path / 'releases' / 'v9-test' / 'zz_joint'
    field_dir.mkdir(parents=True)
    other_file = field_dir / 'images' / 'F212N' / 'm_i2d.fits'
    other_file.parent.mkdir(parents=True)
    other_file.write_bytes(b'MOSAIC')
    other_sha = sr.sha256sum(other_file)
    prior_manifest = {
        'field': 'zz_joint', 'version': 'v9-test', 'group': None,
        'release_path': '/releases/v9-test/zz_joint',
        'built': '2026-01-01T00:00:00-05:00', 'mode': 'copy',
        'continuity_gate': 'passed',
        'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
        'globus_https_base': sr.GLOBUS_HTTPS_BASE,
        'files': [{'category': 'image', 'kind': 'science', 'filter': 'F212N',
                   'iteration': None, 'observation': None,
                   'src': str(other_file),
                   'dest': 'images/F212N/m_i2d.fits', 'sha256': other_sha,
                   'size_bytes': other_file.stat().st_size, 'version': 'v9-test'}],
    }
    (field_dir / 'MANIFEST.json').write_text(json.dumps(prior_manifest))
    (field_dir / 'CHECKSUMS.sha256').write_text(
        f'{other_sha}  images/F212N/m_i2d.fits\n')

    field_dir2, n = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                           tmp_path / 'releases',
                                           allow_older=True)
    assert field_dir2 == field_dir
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert manifest['built'] == '2026-01-01T00:00:00-05:00'   # NOT touched
    image_items = [f for f in manifest['files'] if f['category'] == 'image']
    assert image_items == prior_manifest['files']
    assert len(manifest['files']) == 1 + 3 + 2   # image + 3 joint + 2 tiles
    checksums = (field_dir / 'CHECKSUMS.sha256').read_text()
    assert f'{other_sha}  images/F212N/m_i2d.fits' in checksums
    catalog_items = [f for f in manifest['files'] if f['category'] == 'catalog']
    for f in catalog_items:
        assert f['dest'] in checksums


def test_stage_joint_catalog_restaging_replaces_not_duplicates(sr, tmp_path,
                                                                monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root, name='2026-09-01_v1', n_rows_total=100)
    field_dir, n1 = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                           tmp_path / 'releases')
    manifest1 = json.loads((field_dir / 'MANIFEST.json').read_text())
    n_catalog_1 = len([f for f in manifest1['files'] if f['category'] == 'catalog'])

    build2 = _joint_build(root, name='2026-10-04_v2', n_rows_total=200)
    older_prov = next((root / '2026-09-01_v1').glob('*.prov.json'))
    newer_prov = next(build2.glob('*.prov.json'))
    t0 = os.path.getmtime(older_prov)
    os.utime(newer_prov, (t0 + 1000, t0 + 1000))

    field_dir2, n2 = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                            tmp_path / 'releases',
                                            allow_older=True)
    assert field_dir2 == field_dir
    manifest2 = json.loads((field_dir / 'MANIFEST.json').read_text())
    catalog_items = [f for f in manifest2['files'] if f['category'] == 'catalog']
    assert len(catalog_items) == n_catalog_1   # replaced, not accumulated
    assert manifest2['joint_catalog']['n_rows_total'] == 200
    checksums = (field_dir / 'CHECKSUMS.sha256').read_text().splitlines()
    dests = [f['dest'] for f in catalog_items]
    assert len(checksums) == len(dests)   # exactly one line per dest, no dupes


def test_exposures_then_joint_catalog_share_one_release(sr, tmp_path,
                                                         monkeypatch):
    """gc-treasury's own shape: frames staged from disk first (no mosaic
    exists yet for this field), then the joint catalog added on top.  Both
    must land in the same MANIFEST.json/CHECKSUMS.sha256, and the joint
    catalog's dests must be checksummed even though the exposures beside them
    deliberately are not."""
    root = _joint_field(sr, monkeypatch, tmp_path)
    monkeypatch.setitem(sr.FIELDS['zz_joint'], 'data_dir', tmp_path / 'pipeline')

    # PR #1091 review, Blocking 1: `stage_joint_catalog` re-checks every
    # exposure already in the manifest for a matching roll WCS, so this fake
    # exposure must be a real FITS carrying a ROLLARC that agrees with the
    # fixture's mocked roll table (`_joint_field` -> 1.0" for 10678/100), and
    # named so `_prog_obs_from_name` can resolve its (program, observation).
    fake_exposure_src = tmp_path / 'pipeline_src' / 'jw10678-o100_cal.fits'
    fake_exposure_src.parent.mkdir(parents=True)
    _frame_fits(fake_exposure_src, rollarc=1.0)

    def _fake_exposures_from_disk(field, version, field_dir):
        it = {
            'category': sr.exposure_bundle.EXPOSURE_CATEGORY,
            'kind': sr.exposure_bundle.EXPOSURE_KIND,
            'filter': 'F212N', 'iteration': None, 'observation': None,
            'instrument': 'NIRCam', 'src': str(fake_exposure_src),
            'version': version, 'provenance': {},
        }
        it['dest'] = str(sr.assign_dest(it, field))
        it['size_bytes'] = fake_exposure_src.stat().st_size
        rel = (field_dir / it['dest']).relative_to(sr.GLOBUS_COLLECTION_ROOT)
        it['globus_path'] = '/' + str(rel)
        it['url'] = sr.GLOBUS_HTTPS_BASE + it['globus_path']
        return [it]

    monkeypatch.setattr(sr, '_exposures_from_disk', _fake_exposures_from_disk)
    # astrometry_provenance.stage_item would otherwise look for a real offsets
    # table for this field; there is none, so it must return None rather than
    # the test needing to fabricate one.
    monkeypatch.setattr(sr.astrometry_provenance, 'stage_item',
                        lambda *a, **kw: None)

    field_dir, n_exp = sr.stage_exposures_only(
        'zz_joint', 'v9-test', tmp_path / 'releases', from_disk=True)
    assert n_exp == 1

    _joint_build(root)
    field_dir2, n_cat = sr.stage_joint_catalog(
        'zz_joint', 'v9-test', tmp_path / 'releases', allow_older=True)
    assert field_dir2 == field_dir
    assert n_cat == 5   # 3 joint files + 2 per-tile m8 tables

    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    exposures = [f for f in manifest['files']
                if f['category'] == sr.exposure_bundle.EXPOSURE_CATEGORY]
    catalogs = [f for f in manifest['files'] if f['category'] == 'catalog']
    assert len(exposures) == 1
    assert len(catalogs) == 5

    checksums = (field_dir / 'CHECKSUMS.sha256').read_text()
    for f in catalogs:
        assert f['dest'] in checksums
    for f in exposures:
        assert f['dest'] not in checksums   # exposures are never checksummed


# ---------------------------------------------------------------------------
# Roll-table provenance gate (PR #1091 review, Blocking 1 + 2)
# ---------------------------------------------------------------------------

def test_roll_table_versions_without_git_checkout_refuses(sr, tmp_path,
                                                        monkeypatch):
    """A tree with no git history cannot resolve tile ROLLCTAB shas; that is
    a gate refusal (JointCatalogGateError -> exit 2), not a traceback."""
    monkeypatch.setattr(sr, "_roll_table_repo_root", lambda: str(tmp_path))
    with pytest.raises(sr.JointCatalogGateError, match="git history"):
        sr.roll_table_versions()


def test_roll_table_versions_includes_the_current_file(sr):
    """Real git history, no monkeypatching: the function this module's gate
    is built on must at minimum resolve the CURRENT working-tree file, even
    if its sha is not (yet) in any commit."""
    versions = sr.roll_table_versions()
    current_sha = sr.current_roll_table_sha()
    assert current_sha in versions
    assert isinstance(versions[current_sha], dict)
    assert len(versions[current_sha]) > 0
    # every real 10678 row is a bare zero-padded observation, never 'o'-prefixed
    assert all(k[0].isdigit() for k in versions[current_sha])


def test_current_roll_table_sha_matches_the_real_file(sr):
    from jwst_gc_pipeline.astrometry.catalog_roll_correction import table_sha
    from jwst_gc_pipeline.reduction.roll_correction import TABLE
    assert sr.current_roll_table_sha() == table_sha(TABLE)


def test_field_program_derives_from_proposal_prefix(sr):
    assert sr._field_program('gc-treasury') == '10678'


def test_field_program_refuses_a_field_with_no_proposal_prefix(sr):
    with pytest.raises(sr.JointCatalogGateError, match='proposal_prefix'):
        sr._field_program('zz_not_a_real_field')


def test_check_joint_catalog_refuses_unresolvable_rollctab_sha(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(
        root, tiles_rollctab={'o100': 'sha1:deadbeef0000', 'o101': 'sha1:deadbeef0000'})
    with pytest.raises(sr.JointCatalogGateError, match='does not match any version'):
        sr.check_joint_catalog(build_dir)


def test_check_joint_catalog_refuses_disagreeing_table_version(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    # the ALT table disagrees with the current one for o100 (2.0" vs 1.0")
    monkeypatch.setattr(sr, 'roll_table_versions', lambda: {
        DEFAULT_ROLL_SHA: {('10678', 'o100'): 1.0, ('10678', 'o101'): 1.0},
        ALT_ROLL_SHA: {('10678', 'o100'): 2.0, ('10678', 'o101'): 1.0},
    })
    build_dir = _joint_build(
        root, tiles_rollctab={'o100': f'sha1:{ALT_ROLL_SHA}',
                              'o101': f'sha1:{DEFAULT_ROLL_SHA}'})
    with pytest.raises(sr.JointCatalogGateError, match='disagrees with the CURRENT'):
        sr.check_joint_catalog(build_dir)


def test_check_joint_catalog_passes_with_two_agreeing_table_versions(
        sr, tmp_path, monkeypatch):
    """Tiles corrected under TWO different table versions still pass when
    each version's value for that tile's observation agrees with the
    current table -- the real 68-tile/six-version shape."""
    root = _joint_field(sr, monkeypatch, tmp_path)
    monkeypatch.setattr(sr, 'roll_table_versions', lambda: {
        DEFAULT_ROLL_SHA: {('10678', 'o100'): 1.0, ('10678', 'o101'): 1.0},
        ALT_ROLL_SHA: {('10678', 'o100'): 1.0, ('10678', 'o101'): 1.0},
    })
    build_dir = _joint_build(
        root, tiles_rollctab={'o100': f'sha1:{ALT_ROLL_SHA}',
                              'o101': f'sha1:{DEFAULT_ROLL_SHA}'})
    summary = sr.check_joint_catalog(build_dir)
    assert summary['roll_tables'] == {f'sha1:{ALT_ROLL_SHA}': 1,
                                      f'sha1:{DEFAULT_ROLL_SHA}': 1}
    assert summary['roll_value_check'] == (
        'per-observation values match current table')


def test_check_joint_catalog_refuses_missing_rollctab(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, tiles_rollctab={'o100': None, 'o101': None})
    with pytest.raises(sr.JointCatalogGateError, match='carries no ROLLCTAB'):
        sr.check_joint_catalog(build_dir)


def test_check_joint_catalog_falls_back_to_tile_header_rollctab(
        sr, tmp_path, monkeypatch):
    """A build written before PR #1091 whose prov.json lacks `rollctab` must
    still pass by reading it from the tile's own on-disk FITS header via
    `tiles[obsid]['path']` -- this is what lets the existing 2026-10-04 build
    pass without a rebuild."""
    root = _joint_field(sr, monkeypatch, tmp_path)
    tile_path = tmp_path / 'tile_o100.fits'
    from astropy.io import fits
    hdu = fits.PrimaryHDU()
    hdu.header['ROLLCTAB'] = f'sha1:{DEFAULT_ROLL_SHA}'
    hdu.writeto(tile_path)
    build_dir = _joint_build(
        root, tiles_rollctab={'o100': None, 'o101': f'sha1:{DEFAULT_ROLL_SHA}'},
        tiles_path={'o100': str(tile_path)})
    summary = sr.check_joint_catalog(build_dir)
    assert summary['roll_tables'] == {f'sha1:{DEFAULT_ROLL_SHA}': 2}


# ---------------------------------------------------------------------------
# Frame roll-WCS gate (PR #1091 review, Blocking 1)
# ---------------------------------------------------------------------------

def test_stage_joint_catalog_refuses_uncorrected_exposure_in_manifest(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    field_dir = tmp_path / 'releases' / 'v9-test' / 'zz_joint'
    field_dir.mkdir(parents=True)
    frame_path = field_dir / 'exposures' / 'F212N' / 'jw10678-o100_cal.fits'
    frame_path.parent.mkdir(parents=True)
    _frame_fits(frame_path, rollarc=None)   # no ROLLARC at all
    manifest = {
        'field': 'zz_joint', 'version': 'v9-test', 'group': None,
        'release_path': '/releases/v9-test/zz_joint',
        'built': '2026-01-01T00:00:00-05:00', 'mode': 'symlink',
        'continuity_gate': 'not_applicable(exposures-only)',
        'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
        'globus_https_base': sr.GLOBUS_HTTPS_BASE,
        'files': [_exposure_item(sr, frame_path,
                                 dest='exposures/F212N/jw10678-o100_cal.fits')],
    }
    (field_dir / 'MANIFEST.json').write_text(json.dumps(manifest))

    _joint_build(root)
    before = json.loads((field_dir / 'MANIFEST.json').read_text())
    with pytest.raises(sr.JointCatalogGateError, match='ROLLARC'):
        sr.stage_joint_catalog('zz_joint', 'v9-test', tmp_path / 'releases',
                               allow_older=True)
    after = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert after == before   # nothing written
    assert not (field_dir / 'catalogs').exists()

    rc = sr.main(['--field', 'zz_joint', '--version', 'v9-test',
                 '--release-root', str(tmp_path / 'releases'),
                 '--allow-older-version', '--joint-catalog'])
    assert rc == 2


def test_stage_joint_catalog_refuses_wrong_rollarc_value(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    field_dir = tmp_path / 'releases' / 'v9-test' / 'zz_joint'
    field_dir.mkdir(parents=True)
    frame_path = field_dir / 'exposures' / 'F212N' / 'jw10678-o100_cal.fits'
    frame_path.parent.mkdir(parents=True)
    _frame_fits(frame_path, rollarc=99.0)   # current table says 1.0 for o100
    manifest = {
        'field': 'zz_joint', 'version': 'v9-test', 'group': None,
        'release_path': '/releases/v9-test/zz_joint',
        'built': '2026-01-01T00:00:00-05:00', 'mode': 'symlink',
        'continuity_gate': 'not_applicable(exposures-only)',
        'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
        'globus_https_base': sr.GLOBUS_HTTPS_BASE,
        'files': [_exposure_item(sr, frame_path,
                                 dest='exposures/F212N/jw10678-o100_cal.fits')],
    }
    (field_dir / 'MANIFEST.json').write_text(json.dumps(manifest))

    _joint_build(root)
    with pytest.raises(sr.JointCatalogGateError, match='disagrees with the current'):
        sr.stage_joint_catalog('zz_joint', 'v9-test', tmp_path / 'releases',
                               allow_older=True)


def test_stage_joint_catalog_stages_with_correct_rollarc_value(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    field_dir = tmp_path / 'releases' / 'v9-test' / 'zz_joint'
    field_dir.mkdir(parents=True)
    frame_path = field_dir / 'exposures' / 'F212N' / 'jw10678-o100_cal.fits'
    frame_path.parent.mkdir(parents=True)
    _frame_fits(frame_path, rollarc=1.0)   # matches the mocked current table
    manifest = {
        'field': 'zz_joint', 'version': 'v9-test', 'group': None,
        'release_path': '/releases/v9-test/zz_joint',
        'built': '2026-01-01T00:00:00-05:00', 'mode': 'symlink',
        'continuity_gate': 'not_applicable(exposures-only)',
        'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
        'globus_https_base': sr.GLOBUS_HTTPS_BASE,
        'files': [_exposure_item(sr, frame_path,
                                 dest='exposures/F212N/jw10678-o100_cal.fits')],
    }
    (field_dir / 'MANIFEST.json').write_text(json.dumps(manifest))

    _joint_build(root)
    field_dir2, n = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                           tmp_path / 'releases',
                                           allow_older=True)
    assert field_dir2 == field_dir
    assert n == 5


def test_stage_exposures_only_refuses_when_joint_catalog_already_staged_and_frame_uncorrected(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    field_dir, n_cat = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                              tmp_path / 'releases')
    assert n_cat == 5

    frame_src = tmp_path / 'pipeline_src' / 'jw10678-o100_cal.fits'
    frame_src.parent.mkdir(parents=True)
    _frame_fits(frame_src, rollarc=None)   # uncorrected

    def _fake_exposures_from_disk(field, version, field_dir_):
        return [_exposure_item(sr, frame_src)]

    monkeypatch.setattr(sr, '_exposures_from_disk', _fake_exposures_from_disk)
    monkeypatch.setattr(sr.astrometry_provenance, 'stage_item',
                       lambda *a, **kw: None)

    before_manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    with pytest.raises(sr.JointCatalogGateError, match='ROLLARC'):
        sr.stage_exposures_only('zz_joint', 'v9-test', tmp_path / 'releases',
                                from_disk=True, allow_older=True)
    after_manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert after_manifest == before_manifest   # nothing linked/rewritten
    assert not (field_dir / 'exposures').exists()


def test_kind_label_covers_the_joint_catalog_kinds(mw):
    assert mw.KIND_LABEL['catalog_joint'] == 'Joint catalog (all-tile)'
    assert mw.KIND_LABEL['catalog_joint_provenance'] == 'Joint catalog provenance'


def test_joint_catalog_does_not_trigger_the_preliminary_banner(mw, sr):
    manifest = {
        'field': 'gc-treasury', 'version': 'v9-test', 'group': None,
        'release_path': '/releases/v9-test/gc-treasury',
        'built': '2026-10-04T00:00:00-04:00', 'mode': 'copy',
        'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
        'globus_https_base': sr.GLOBUS_HTTPS_BASE,
        'files': [{
            'category': 'catalog', 'kind': 'catalog_joint', 'filter': None,
            'iteration': None, 'observation': None,
            'dest': 'catalogs/gctreasury10678_joint_nircam.fits',
            'size_bytes': 2048, 'version': 'v9-test',
            'url': sr.GLOBUS_HTTPS_BASE
                   + '/releases/v9-test/gc-treasury/catalogs/'
                     'gctreasury10678_joint_nircam.fits',
        }],
    }
    page = mw.render_field_page('gc-treasury', manifest, None)
    assert 'Preliminary catalog release' not in page
    assert 'Joint catalog (all-tile)' in page


def test_a_normal_field_with_no_merged_table_still_gets_the_preliminary_banner(
        mw, sr):
    manifest = {
        'field': 'f', 'version': 'v9-test', 'group': None,
        'release_path': '/releases/v9-test/f',
        'built': '2026-10-04T00:00:00-04:00', 'mode': 'copy',
        'globus_collection_id': sr.GLOBUS_COLLECTION_ID,
        'globus_https_base': sr.GLOBUS_HTTPS_BASE,
        'files': [{
            'category': 'catalog', 'kind': 'catalog_per_filter_vetted',
            'filter': 'F212N', 'iteration': 'm7', 'observation': None,
            'dest': 'catalogs/f212n_vetted.fits', 'size_bytes': 10,
            'version': 'v9-test',
            'url': sr.GLOBUS_HTTPS_BASE
                   + '/releases/v9-test/f/catalogs/f212n_vetted.fits',
        }],
    }
    page = mw.render_field_page('f', manifest, None)
    assert 'Preliminary catalog release' in page


def test_the_treasury_field_carries_a_joint_catalog_root(sr):
    assert sr.FIELDS['gc-treasury']['joint_catalog_root'] == \
        sr.Path('/orange/adamginsburg/jwst/gc-treasury/catalogs_joint')


# ---------------------------------------------------------------------------
# Per-tile m8 tables shipped beside the joint catalog
# ---------------------------------------------------------------------------

def test_stage_joint_catalog_refuses_a_tile_with_no_m8_table(sr, tmp_path,
                                                             monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    prov = json.loads(next(build_dir.glob('*.prov.json')).read_text())
    m8 = (sr.Path(prov['tiles']['o101']['path']).parent
          / 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_o101.fits')
    m8.unlink()
    with pytest.raises(sr.JointCatalogGateError, match='tile o101: no m8 table'):
        sr.stage_joint_catalog('zz_joint', 'v9-test', tmp_path / 'releases')
    assert not (tmp_path / 'releases' / 'v9-test' / 'zz_joint').exists()


def test_stage_joint_catalog_refuses_an_m8_table_with_another_roll(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root, tile_m8_rollctab={'o100': f'sha1:{ALT_ROLL_SHA}'})
    with pytest.raises(sr.JointCatalogGateError, match='tile o100: m8 table ROLLCTAB'):
        sr.stage_joint_catalog('zz_joint', 'v9-test', tmp_path / 'releases')
    assert not (tmp_path / 'releases' / 'v9-test' / 'zz_joint').exists()


def test_tile_catalogs_accept_bare_observation_keys(sr, tmp_path, monkeypatch):
    """The real build keys tiles '040', not 'o040'."""
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, tiles_roll={'100': True, '101': True})
    found = sr.discover_tile_catalogs(build_dir)
    assert [(obs, p.name) for obs, p in found] == [
        ('o100', 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_o100.fits'),
        ('o101', 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_o101.fits')]


def test_tile_catalogs_of_an_m8_dedup_build_are_the_dedup_tables(sr, tmp_path,
                                                                 monkeypatch):
    """A build that read the m8_dedup tiles ships those same files (#1283)."""
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, tile_kind='m8_dedup')
    found = sr.discover_tile_catalogs(build_dir)
    assert [(obs, p.name) for obs, p in found] == [
        ('o100', 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_dedup_o100.fits'),
        ('o101', 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_dedup_o101.fits')]


def test_m8_dedup_build_refuses_when_only_the_raw_m8_tile_is_there(sr, tmp_path,
                                                                    monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root, tile_kind='m8_dedup')
    prov = json.loads(next(build_dir.glob('*.prov.json')).read_text())
    tile_dir = sr.Path(prov['tiles']['o101']['path']).parent
    dedup = tile_dir / ('basic_merged_indivexp_photometry_tables_merged_'
                        'resbgsub_m8_dedup_o101.fits')
    dedup.rename(dedup.with_name(dedup.name.replace('m8_dedup', 'm8')))
    with pytest.raises(sr.JointCatalogGateError, match='tile o101: no m8 table'):
        sr.discover_tile_catalogs(build_dir)


def test_stage_joint_catalog_manifest_and_readme_name_the_dedup_iteration(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root, tile_kind='m8_dedup')
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    tiles = [f for f in manifest['files'] if f['kind'] == 'catalog_tile']
    assert {f['iteration'] for f in tiles} == {'resbgsub_m8_dedup'}
    assert all('m8_dedup' in f['dest'] for f in tiles)
    readme = (field_dir / 'README.md').read_text()
    assert 'cmd_default' in readme and 'UNFILTERED' not in readme


def test_a_build_without_tile_kind_keeps_the_raw_m8_iteration(sr, tmp_path,
                                                              monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    tiles = [f for f in manifest['files'] if f['kind'] == 'catalog_tile']
    assert {f['iteration'] for f in tiles} == {'resbgsub_m8'}


def test_tile_catalog_is_a_frozen_copy(sr, tmp_path, monkeypatch):
    """Replacing the source by rename (how the pipeline rewrites tables)
    leaves the staged table's bytes and checksum unchanged."""
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    item = next(f for f in manifest['files'] if f['kind'] == 'catalog_tile')
    src = sr.Path(item['src'])
    tmp = src.with_suffix('.new')
    tmp.write_bytes(b'REWRITTEN')
    os.replace(tmp, src)
    assert sr.sha256sum(field_dir / item['dest']) == item['sha256']


def test_page_lists_tile_catalogs_under_the_joint_one(mw):
    def cat(kind, dest, obs=None):
        return {'category': 'catalog', 'kind': kind, 'filter': None,
                'iteration': 'resbgsub_m8' if obs else None, 'observation': obs,
                'dest': dest, 'size_bytes': 10, 'version': 'v1.9-2026.10',
                'url': 'https://example.invalid/' + dest}
    manifest = {'field': 'gc-treasury', 'version': 'v1.9-2026.10', 'group': None,
                'release_path': '/releases/v1.9/gc-treasury',
                'built': '2026-10-04T12:00:00', 'mode': 'copy',
                'globus_collection_id': 'x',
                'globus_https_base': 'https://example.invalid',
                'files': [cat('catalog_tile', 'catalogs/x_m8_o041.fits', 'o041'),
                          cat('catalog_joint', 'catalogs/joint.fits'),
                          cat('catalog_tile', 'catalogs/x_m8_o040.fits', 'o040')]}
    page = mw.render_field_page('gc-treasury', manifest, '')
    i_joint = page.index('catalogs/joint.fits')
    i40 = page.index('catalogs/x_m8_o040.fits')
    i41 = page.index('catalogs/x_m8_o041.fits')
    assert i_joint < i40 < i41
    assert 'Per-tile merged catalog' in page


def test_readme_describes_the_tile_tables(sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root)
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    readme = (field_dir / 'README.md').read_text()
    assert 'Per-tile tables' in readme
    assert 'UNFILTERED' in readme
    assert '(2: o100-o101)' in readme


def test_stage_joint_catalog_refuses_an_m8_table_from_another_run(
        sr, tmp_path, monkeypatch):
    # FITS writes in this package stamp the CURRENT GCTAG, so the header
    # read is stubbed rather than written.
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    prov_path = next(build_dir.glob('*.prov.json'))
    prov = json.loads(prov_path.read_text())
    for t in prov['tiles'].values():
        t['tile_pipeline_tag'] = 'run-A'
    prov_path.write_text(json.dumps(prov))
    monkeypatch.setattr(sr, '_read_header_keyword',
                        lambda path, key: 'run-B' if 'o101' in str(path) else 'run-A')
    with pytest.raises(sr.JointCatalogGateError, match="tile o101: m8 table GCTAG 'run-B'"):
        sr.stage_joint_catalog('zz_joint', 'v9-test', tmp_path / 'releases')


# ---------------------------------------------------------------------------
# Tiles fit on roll-corrected frames (roll_source == 'frame')
# ---------------------------------------------------------------------------

def _make_frame_rolled(sr, build_dir, arc=1.0, dedup=False):
    """Rewrite a `_joint_build` as a build from frame-rolled tiles: no
    ROLLCTAB anywhere, each tile with its `frame_roll` record.  With
    ``dedup``, the table the build read is the shipped m8_dedup one."""
    prov_path = next(build_dir.glob('*.prov.json'))
    prov = json.loads(prov_path.read_text())
    if dedup:
        prov['tile_kind'] = 'm8_dedup'
    for obs, tile in prov['tiles'].items():
        bare = obs.lstrip('o')
        iteration = 'm8_dedup' if dedup else 'm8'
        m8 = sr.Path(tile['path']).parent / (
            'basic_merged_indivexp_photometry_tables_merged_'
            f'resbgsub_{iteration}_o{bare}.fits')
        _tile_m8_fits(m8, None)
        if dedup:
            tile['path'] = str(m8)
        tile.update(
            rollctab=None, roll_source='frame',
            sha1=hashlib.sha1(sr.Path(tile['path']).read_bytes()).hexdigest(),
            frame_roll={'program': '10678', 'observation': bare,
                        'roll_arcsec': arc, 'n_catalogs': 60, 'n_frames': 60,
                        'rolltab': [f'sha1:{DEFAULT_ROLL_SHA}']})
    prov_path.write_text(json.dumps(prov))
    return prov_path


def _edit_tile(prov_path, obs, record=None, **changes):
    prov = json.loads(prov_path.read_text())
    prov['tiles'][obs].update(changes)
    if record:
        prov['tiles'][obs]['frame_roll'].update(record)
    prov_path.write_text(json.dumps(prov))


def test_check_joint_catalog_accepts_frame_rolled_tiles(sr, tmp_path,
                                                        monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    _make_frame_rolled(sr, build_dir)
    summary = sr.check_joint_catalog(build_dir)
    assert summary['roll_corrected'] is True
    assert summary['roll_sources'] == {'frame': 2}
    assert summary['roll_tables'] == {f'sha1:{DEFAULT_ROLL_SHA}': 2}


def test_check_joint_catalog_reads_a_missing_roll_source_as_catalog(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    summary = sr.check_joint_catalog(_joint_build(root))
    assert summary['roll_sources'] == {'catalog': 2}


@pytest.mark.parametrize('changes, record, match', [
    ({}, {'roll_arcsec': 1.5}, 'disagrees with the CURRENT'),
    ({}, {'roll_arcsec': None}, 'disagrees with the CURRENT'),
    ({}, {'roll_arcsec': float('nan')}, 'disagrees with the CURRENT'),
    ({}, {'observation': '100'}, "'frame_roll' record is for"),
    ({}, {'program': '2221'}, "'frame_roll' record is for"),
    ({}, {'n_frames': 0}, 'n_frames=0'),
    ({}, {'n_catalogs': None}, 'n_catalogs=None'),
    ({'frame_roll': None}, None, "no 'frame_roll' record"),
    ({'rollctab': f'sha1:{DEFAULT_ROLL_SHA}'}, None, 'applied twice'),
    ({'roll_source': None}, None, 'roll_source=None'),
    ({'roll_source': 'header'}, None, "roll_source='header'"),
    ({'roll_source': 'catalog'}, None, 'carries no ROLLCTAB'),
])
def test_check_joint_catalog_refuses_a_bad_frame_rolled_tile(
        sr, tmp_path, monkeypatch, changes, record, match):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    prov_path = _make_frame_rolled(sr, build_dir)
    _edit_tile(prov_path, 'o101', record=record, **changes)
    with pytest.raises(sr.JointCatalogGateError, match=match):
        sr.check_joint_catalog(build_dir)


def test_check_joint_catalog_reads_rollctab_from_a_frame_tile_header(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    prov_path = _make_frame_rolled(sr, build_dir)
    tile = json.loads(prov_path.read_text())['tiles']['o101']['path']
    _tile_m8_fits(tile, f'sha1:{DEFAULT_ROLL_SHA}')
    with pytest.raises(sr.JointCatalogGateError, match='applied twice'):
        sr.check_joint_catalog(build_dir)


def test_stage_joint_catalog_stages_a_frame_rolled_dedup_build(sr, tmp_path,
                                                               monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _make_frame_rolled(sr, _joint_build(root), dedup=True)
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert manifest['joint_catalog']['roll_sources'] == {'frame': 2}
    tiles = [f for f in manifest['files'] if f['kind'] == 'catalog_tile']
    assert len(tiles) == 2 and all('m8_dedup' in f['dest'] for f in tiles)
    readme = (field_dir / 'README.md').read_text()
    assert 'image WCS already carried the roll' in readme
    assert 'rotated at catalog level' not in readme


def test_frame_rolled_dedup_table_must_be_the_one_the_build_read(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    prov_path = _make_frame_rolled(sr, build_dir, dedup=True)
    tile = sr.Path(json.loads(prov_path.read_text())['tiles']['o101']['path'])
    tile.write_bytes(tile.read_bytes() + b' ' * 2880)
    with pytest.raises(sr.JointCatalogGateError,
                       match='tile o101: m8 table changed since the joint build'):
        sr.discover_tile_catalogs(build_dir)


def test_frame_rolled_tile_table_must_not_carry_rollctab(sr, tmp_path,
                                                         monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    prov_path = _make_frame_rolled(sr, build_dir, dedup=True)
    tile = json.loads(prov_path.read_text())['tiles']['o101']['path']
    _tile_m8_fits(tile, f'sha1:{DEFAULT_ROLL_SHA}')
    with pytest.raises(sr.JointCatalogGateError,
                       match='tile o101: m8 table carries ROLLCTAB'):
        sr.discover_tile_catalogs(build_dir)


@pytest.mark.parametrize('outcome, match', [
    ('rolled', None),
    ('raw', 'not verified as fit on rolled frames: inputs are raw'),
    ('other_angle', 'rolled by 2.0 arcsec'),
    ('inconsistent', 'inputs disagree'),
])
def test_unfiltered_m8_table_of_a_frame_rolled_tile_is_checked_itself(
        sr, tmp_path, monkeypatch, outcome, match):
    """An m7 build ships an m8 table the build never read: it needs its own
    lineage."""
    from jwst_gc_pipeline.cmz import frame_roll_lineage as frl
    root = _joint_field(sr, monkeypatch, tmp_path)
    build_dir = _joint_build(root)
    _make_frame_rolled(sr, build_dir)

    def fake_state(path, obsid):
        if 'o101' not in path or outcome == 'rolled':
            return frl.FrameRollState(True, record={'roll_arcsec': 1.0})
        if outcome == 'raw':
            return frl.FrameRollState(False, reason='inputs are raw')
        if outcome == 'other_angle':
            return frl.FrameRollState(True, record={'roll_arcsec': 2.0})
        raise frl.InconsistentFrameRollError('inputs disagree')

    monkeypatch.setattr(frl, 'tile_frame_roll_state', fake_state)
    if match is None:
        assert [obs for obs, _ in sr.discover_tile_catalogs(build_dir)] == [
            'o100', 'o101']
        return
    with pytest.raises(sr.JointCatalogGateError, match=match):
        sr.discover_tile_catalogs(build_dir)


# --- #1104: --exposures-only honours the dry-run default --------------------

def test_exposures_only_without_stage_is_a_dry_run(sr, tmp_path, monkeypatch,
                                                    capsys):
    """`--help` says the default is a dry run.  gc-treasury v1.9 was written
    by an `--exposures-only` invocation meant as one (#1104)."""
    calls = []
    monkeypatch.setattr(sr, 'stage_exposures_only',
                        lambda *a, **kw: calls.append((a, kw)) or (None, 0))
    rc = sr.main(['--field', 'gc-treasury', '--version', 'v9-test',
                  '--release-root', str(tmp_path), '--exposures-only',
                  '--exposures-from-disk'])
    assert rc == 0
    assert calls == []
    assert 'Dry run' in capsys.readouterr().out
    assert not (tmp_path / 'v9-test').exists()


def test_exposures_only_with_stage_still_writes(sr, tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(sr, 'stage_exposures_only',
                        lambda *a, **kw: calls.append((a, kw)) or (tmp_path, 3))
    rc = sr.main(['--field', 'gc-treasury', '--version', 'v9-test',
                  '--release-root', str(tmp_path), '--exposures-only',
                  '--exposures-from-disk', '--stage'])
    assert rc == 0
    assert len(calls) == 1


def test_exposures_only_and_joint_catalog_together_refuse(sr, tmp_path,
                                                          monkeypatch, capsys):
    """The two add-only paths each return first, so the pair used to stage
    the exposures and silently drop the catalog (#1104)."""
    calls = []
    monkeypatch.setattr(sr, 'stage_exposures_only',
                        lambda *a, **kw: calls.append('exp') or (tmp_path, 3))
    monkeypatch.setattr(sr, 'stage_joint_catalog',
                        lambda *a, **kw: calls.append('cat') or (tmp_path, 1))
    rc = sr.main(['--field', 'gc-treasury', '--version', 'v9-test',
                  '--release-root', str(tmp_path), '--exposures-only',
                  '--exposures-from-disk', '--joint-catalog', '--stage'])
    assert rc == 2
    assert calls == []
    assert 'two separate staging steps' in capsys.readouterr().err


# ---------------------------------------------------------------------------
# joint catalog README: the halo_ring_<band> flag (treasury_joint_catalog)
# ---------------------------------------------------------------------------
def _halo_prov():
    from jwst_gc_pipeline.cmz import treasury_joint_catalog as TJC
    return dict(bands=['f212n', 'f480m'], rule=TJC.HALO_RING_RULE,
                r_lo_fwhm=1.4, r_hi_fwhm=1.8, dm_min=3.0,
                fwhm_arcsec={'f212n': 0.072, 'f480m': 0.162},
                n_flagged={'f212n': 3600, 'f480m': 450},
                validation=TJC.HALO_RING_VALIDATION)


def test_stage_joint_catalog_readme_describes_the_halo_ring_flag(sr, tmp_path,
                                                                 monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root, tile_kind='m8_dedup', halo_ring=_halo_prov())
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    readme = ' '.join((field_dir / 'README.md').read_text().split())
    assert '`halo_ring_<band>` (f212n, f480m)' in readme
    assert '1.4 to 1.8 PSF FWHM (F212N 0.072", F480M 0.162")' in readme
    assert 'at least 3.0 mag fainter' in readme
    assert 'Rows flagged: F212N 3600, F480M 450' in readme
    assert 'the per-tile m8 tables do not carry halo_ring' in readme
    assert ('o063 against DOLPHOT + CrowdPhot: F212N 85 of 237 flagged '
            'unmatched (precision 0.36, recall 0.69)') in readme
    assert 'F480M 2 of 4 flagged unmatched (precision 0.50, recall n/a)' in readme
    assert 'lower bound on the spurious fraction' in readme
    assert 'Validation on test tiles (measured at FWHM F212N 0.072", F480M 0.162")' in readme
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert manifest['joint_catalog']['halo_ring']['n_flagged'] == {
        'f212n': 3600, 'f480m': 450}


def test_stage_joint_catalog_readme_without_halo_ring_says_nothing(sr, tmp_path,
                                                                   monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root, tile_kind='m8_dedup')
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    assert 'halo_ring' not in (field_dir / 'README.md').read_text()
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert manifest['joint_catalog']['halo_ring'] is None


def test_halo_ring_readme_lines_empty_without_bands(sr):
    assert sr.halo_ring_readme_lines(None) == []
    assert sr.halo_ring_readme_lines({'bands': []}) == []


def test_halo_ring_readme_validation_names_its_own_fwhm(sr):
    """The README prints the build's FWHM for the rule and, separately, the
    FWHM the validation numbers were measured at; they can differ."""
    halo = _halo_prov()
    halo['fwhm_arcsec'] = {'f212n': 0.072, 'f480m': 0.2}
    text = ' '.join(' '.join(sr.halo_ring_readme_lines(halo)).split())
    assert '1.4 to 1.8 PSF FWHM (F212N 0.072", F480M 0.2")' in text
    assert 'Validation on test tiles (measured at FWHM F212N 0.072", F480M 0.162")' in text


# ---------------------------------------------------------------------------
# joint catalog README: the one_frame_ghost_<band> flag (opt-in)
# ---------------------------------------------------------------------------
def _ghost_prov():
    from jwst_gc_pipeline.cmz import one_frame_ghosts as OFG
    from jwst_gc_pipeline.cmz import treasury_joint_catalog as TJC
    return dict(bands=['f212n', 'f480m'], rule=OFG.ONE_FRAME_GHOST_RULE,
                drift_min_px=2.0, drift_min_cover=2, edge_max_px=6.0,
                edge_min_cover=1, max_found=1, match_arcsec=0.06,
                match_dmag=0.7, cover_margin_px=6.0,
                n_flagged={'f212n': 1200, 'f480m': 1300},
                validation=TJC.ONE_FRAME_GHOST_VALIDATION)


def test_stage_joint_catalog_readme_describes_the_one_frame_ghost_flag(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root, tile_kind='m8_dedup', one_frame_ghost=_ghost_prov())
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    readme = ' '.join((field_dir / 'README.md').read_text().split())
    assert '`one_frame_ghost_<band>` (f212n, f480m): True where at most 1 exposure' in readme
    assert '(within 0.06" and 0.7 mag)' in readme
    assert ('moved more than 2.0 px from its start position while at least 2 '
            'exposures cover the source') in readme
    assert ('less than 6.0 px from the detector edge while at least 1 exposure '
            'covers the source') in readme
    assert 'at least 6.0 px inside its detector' in readme
    assert 'Rows flagged: F212N 1200, F480M 1300' in readme
    assert 'the per-tile m8 tables do not carry one_frame_ghost' in readme
    assert ('measured on 7 tiles of the 2026 November m8_dedup tables with their '
            'm7 fits, not on later versions of those tables (magnitudes: '
            '`mag_vega_<band>`): F212N 928 of 3329 (5% at 14-16 mag, 9% at '
            '16-18 mag, 16% at 18-19 mag, 27% at 19-20 mag, 44% at 20-21 mag); '
            'F480M 849 of 3702 (13% at 13-15 mag, 6% at 15-16 mag, 14% at '
            '16-17 mag, 28% at 17-19 mag)') in readme
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert manifest['joint_catalog']['one_frame_ghost']['n_flagged'] == {
        'f212n': 1200, 'f480m': 1300}


def test_stage_joint_catalog_readme_without_one_frame_ghost_says_nothing(
        sr, tmp_path, monkeypatch):
    root = _joint_field(sr, monkeypatch, tmp_path)
    _joint_build(root, tile_kind='m8_dedup')
    field_dir, _ = sr.stage_joint_catalog('zz_joint', 'v9-test',
                                          tmp_path / 'releases')
    assert 'one_frame_ghost' not in (field_dir / 'README.md').read_text()
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert manifest['joint_catalog']['one_frame_ghost'] is None


def test_one_frame_ghost_readme_lines_empty_without_bands(sr):
    assert sr.one_frame_ghost_readme_lines(None) == []
    assert sr.one_frame_ghost_readme_lines({'bands': []}) == []


def test_one_frame_ghost_validation_adds_up():
    """Flagged rows are the listed plus the not listed ones, per band."""
    from jwst_gc_pipeline.cmz import treasury_joint_catalog as TJC
    val = TJC.ONE_FRAME_GHOST_VALIDATION
    for band, by_mag in val['by_mag'].items():
        flagged, listed = (sum(column) for column in zip(*by_mag.values()))
        assert listed == val['listed'][band][1]
        assert flagged - listed == val['not_listed'][band][1]
