"""External-tool catalog products (``stage_release.py --external-catalog``).

The fixtures build a real release CANDIDATE directory -- catalog, per-catalog
``.prov.json``, ``MANIFEST.json``, ``SHA256SUMS``, a release note and a gate
output -- and then break exactly one thing per refusal test.  What is guarded
is the claim a release makes about an external catalog: which code (tool AND
runner, tag AND sha) built it, that the code was clean, that the bytes are the
ones the candidate checksummed, and which frame and epoch its positions are in.
"""
import hashlib
import importlib.util
import json
import os

import pytest

# .../jwst_gc_pipeline/cmz/tests/test_external_catalog.py -> repo root (4 up)
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
_REL = os.path.join(_REPO, 'scripts', 'release')

TOOL_SHA = '1' * 40
RUNNER_SHA = '2' * 40
CANDIDATE = '2026-12-18_v3.0.1_allframes'


def _load(name, path):
    import sys
    if _REL not in sys.path:            # scripts/release siblings import each other
        sys.path.insert(0, _REL)
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope='module')
def ec():
    return _load('external_catalog', os.path.join(_REL, 'external_catalog.py'))


@pytest.fixture(scope='module')
def sr():
    return _load('stage_release', os.path.join(_REL, 'stage_release.py'))


@pytest.fixture(autouse=True)
def clean_pipeline_stamp(monkeypatch):
    """Importing `jwst_gc_pipeline` hooks every FITS write to stamp GCPIPEV /
    GCTAG with the pipeline checkout's commit and tag -- `-dirty` included
    when the checkout has uncommitted changes, which is exactly what the gate
    refuses.  Pin a clean stamp so a fixture catalog does not depend on the
    state of the working tree the tests run from."""
    from jwst_gc_pipeline import provenance
    monkeypatch.setattr(provenance, 'get_pipeline_commit', lambda: 'c' * 40)
    monkeypatch.setattr(provenance, 'get_pipeline_tag', lambda: 'v0.0.0-test')
    return provenance


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _prov(**over):
    prov = {
        'code': {
            'tool': {'name': 'peppar', 'repo': 'https://example.invalid/peppar',
                     'tag': 'v3.0.1', 'sha': TOOL_SHA},
            'runner': {'name': 'pipeline-runners',
                       'repo': 'JWST-GC/pipeline-runners',
                       'tag': 'runners-2026.12.1', 'sha': RUNNER_SHA},
        },
        'astrometry': {'reference_frame': 'Gaia DR3 via Gaia+VIRAC2 refcat',
                       'epoch': 2025.24, 'pm_propagated': False},
        'n_rows': 3,
    }
    prov.update(over)
    return prov


def write_sums(cand):
    files = sorted(p for p in cand.rglob('*')
                   if p.is_file() and p.name != 'SHA256SUMS')
    (cand / 'SHA256SUMS').write_text(''.join(
        f'{_sha(p)}  {p.relative_to(cand).as_posix()}\n' for p in files))


def make_candidate(root, name=CANDIDATE, product='peppar_v3', prov=None,
                   fits_meta=None, manifest_extra=None, sums=True):
    """A valid candidate: one FITS catalog + its prov, note, gate output."""
    from astropy.table import Table
    cand = root / name
    cand.mkdir(parents=True)
    table = Table({'ra': [266.1, 266.2, 266.3], 'dec': [-29.0, -29.1, -29.2]})
    table.meta.update(fits_meta or {'TOOLTAG': 'v3.0.1'})
    table.write(cand / 'gctreasury_peppar.fits')
    (cand / 'gctreasury_peppar.fits.prov.json').write_text(
        json.dumps(prov if prov is not None else _prov()))
    (cand / 'RELEASE_NOTE.md').write_text('peppar v3.0.1 treasury catalog\n')
    (cand / 'gates').mkdir()
    (cand / 'gates' / 'overlap_gate.json').write_text(json.dumps({'n_failed': 0}))
    manifest = {'product': product, 'catalogs': ['gctreasury_peppar.fits'],
                'field': 'zz_ext', 'candidate': name,
                'release_note': 'RELEASE_NOTE.md',
                'description': 'peppar v3 PSF photometry, all tiles'}
    manifest.update(manifest_extra or {})
    (cand / 'MANIFEST.json').write_text(json.dumps(manifest))
    if sums:
        write_sums(cand)
    return cand


def _refusal(ec, cand, product='peppar_v3', field='zz_ext'):
    with pytest.raises(ec.ExternalCatalogGateError) as info:
        ec.check_candidate(cand, product, field=field)
    return str(info.value)


# ---- the candidate gate ----
def test_a_complete_candidate_passes_and_names_its_files(ec, tmp_path):
    summary = ec.check_candidate(make_candidate(tmp_path), 'peppar_v3',
                                 field='zz_ext')
    roles = {f['name']: f['role'] for f in summary['files']}
    assert roles == {
        'gctreasury_peppar.fits': ec.EXTERNAL_CATALOG_KIND,
        'gctreasury_peppar.fits.prov.json': ec.EXTERNAL_PROVENANCE_KIND,
        'MANIFEST.json': ec.EXTERNAL_SUPPORT_KIND,
        'RELEASE_NOTE.md': ec.EXTERNAL_SUPPORT_KIND,
        'gates/overlap_gate.json': ec.EXTERNAL_SUPPORT_KIND,
    }
    assert (summary['date'], summary['tag'], summary['kind']) == \
        ('2026-12-18', 'v3.0.1', 'allframes')
    assert summary['code']['tool']['sha'] == TOOL_SHA
    assert summary['code']['runner']['sha'] == RUNNER_SHA


def test_refuses_a_catalog_with_no_prov_json(ec, tmp_path):
    cand = make_candidate(tmp_path, sums=False)
    os.remove(cand / 'gctreasury_peppar.fits.prov.json')
    write_sums(cand)
    assert 'has no gctreasury_peppar.fits.prov.json' in _refusal(ec, cand)


@pytest.mark.parametrize('role,field,expect', [
    ('tool', 'tag', 'code.tool.tag is missing'),
    ('tool', 'sha', 'code.tool.sha None is not a full 40-hex'),
    ('runner', 'tag', 'code.runner.tag is missing'),
    ('runner', 'sha', 'code.runner.sha None is not a full 40-hex'),
])
def test_refuses_prov_without_tool_and_runner_tag_and_sha(ec, tmp_path, role,
                                                          field, expect):
    prov = _prov()
    del prov['code'][role][field]
    assert expect in _refusal(ec, make_candidate(tmp_path, prov=prov))


def test_refuses_prov_with_no_runner_record_at_all(ec, tmp_path):
    prov = _prov()
    del prov['code']['runner']
    assert 'code.runner is missing' in _refusal(ec, make_candidate(tmp_path,
                                                                   prov=prov))


def test_refuses_an_abbreviated_sha(ec, tmp_path):
    """A short sha is ambiguous as the repository grows; `git rev-parse HEAD`
    gives the full one for free."""
    prov = _prov()
    prov['code']['tool']['sha'] = 'abc1234'
    assert "'abc1234' is not a full 40-hex" in _refusal(
        ec, make_candidate(tmp_path, prov=prov))


def test_refuses_a_git_describe_string_as_a_tag(ec, tmp_path):
    """`v3.0.1-4-gabc1234` says the code was four commits PAST the tag."""
    prov = _prov()
    prov['code']['runner']['tag'] = 'runners-2026.12.1-4-gabc1234'
    assert 'is a `git describe` string' in _refusal(
        ec, make_candidate(tmp_path, prov=prov))


def test_refuses_dirty_tool_tag(ec, tmp_path):
    prov = _prov()
    prov['code']['tool']['tag'] = 'v3.0.1-dirty'
    message = _refusal(ec, make_candidate(tmp_path, prov=prov))
    assert "'-dirty' recorded at code.tool.tag='v3.0.1-dirty'" in message


def test_refuses_dirty_anywhere_in_the_provenance(ec, tmp_path):
    """Not only the code records: a dependency version string a builder
    recorded elsewhere in the prov is as much a statement of what ran."""
    prov = _prov(environment={'jwst_gc_pipeline': '0.9.1.dev3+g1234abc.d20261218-dirty'})
    assert "environment.jwst_gc_pipeline=" in _refusal(
        ec, make_candidate(tmp_path, prov=prov))


def test_refuses_dirty_in_the_candidate_manifest(ec, tmp_path):
    cand = make_candidate(tmp_path,
                          manifest_extra={'builder_version': 'v2-dirty'})
    assert "MANIFEST.json: '-dirty' recorded at builder_version" in \
        _refusal(ec, cand)


def test_refuses_dirty_in_a_fits_header(ec, tmp_path):
    """The catalog's own header is what a downloader sees; the prov can be
    clean while the writer stamped its dirty working tree into the file."""
    cand = make_candidate(tmp_path, fits_meta={'TOOLTAG': 'v3.0.1-dirty'})
    assert "TOOLTAG='v3.0.1-dirty'" in _refusal(ec, cand)


def test_refuses_a_catalog_written_from_a_dirty_pipeline_checkout(
        ec, tmp_path, monkeypatch, clean_pipeline_stamp):
    """The real route for the header case: a writer that imports
    `jwst_gc_pipeline` from a checkout with uncommitted changes stamps GCTAG
    `...-dirty` into the catalog it writes."""
    monkeypatch.setattr(clean_pipeline_stamp, 'get_pipeline_tag',
                        lambda: '2026-12-18_PR1467_47419b3-dirty')
    assert "GCTAG='2026-12-18_PR1467_47419b3-dirty'" in _refusal(
        ec, make_candidate(tmp_path))


def test_refuses_dirty_in_the_directory_name(ec, tmp_path):
    cand = make_candidate(tmp_path, name='2026-12-18_v3.0.1-dirty_allframes')
    assert "contains '-dirty'" in _refusal(ec, cand)


def test_refuses_a_checksum_mismatch(ec, tmp_path):
    cand = make_candidate(tmp_path)
    with open(cand / 'gctreasury_peppar.fits', 'ab') as handle:
        handle.write(b'\0' * 2880)           # rewritten after SHA256SUMS
    assert 'gctreasury_peppar.fits: sha256' in _refusal(ec, cand)


def test_refuses_a_file_not_in_sha256sums(ec, tmp_path):
    """Everything in the candidate ships, so everything must be verifiable."""
    cand = make_candidate(tmp_path)
    (cand / 'stray.txt').write_text('x')
    assert "not in SHA256SUMS (would ship unverified): ['stray.txt']" in \
        _refusal(ec, cand)


def test_refuses_a_listed_file_that_is_not_there(ec, tmp_path):
    cand = make_candidate(tmp_path)
    os.remove(cand / 'gates' / 'overlap_gate.json')
    assert "lists file(s) not in the candidate: ['gates/overlap_gate.json']" in \
        _refusal(ec, cand)


def test_refuses_without_sha256sums(ec, tmp_path):
    assert 'no SHA256SUMS' in _refusal(ec, make_candidate(tmp_path, sums=False))


@pytest.mark.parametrize('key,expect', [
    ('reference_frame', 'astrometry.reference_frame is missing'),
    ('epoch', 'astrometry.epoch is missing'),
    ('pm_propagated', 'astrometry.pm_propagated is missing'),
])
def test_refuses_without_a_frame_and_epoch_declaration(ec, tmp_path, key, expect):
    """Checklist item 1b: a catalog that does not say its frame and epoch is
    how NIRSpec 6927's MSA plan inherited a ~90 mas-off frame."""
    prov = _prov()
    del prov['astrometry'][key]
    assert expect in _refusal(ec, make_candidate(tmp_path, prov=prov))


def test_refuses_without_any_astrometry_record(ec, tmp_path):
    prov = _prov()
    del prov['astrometry']
    assert "no 'astrometry' declaration" in _refusal(
        ec, make_candidate(tmp_path, prov=prov))


def test_refuses_a_directory_not_named_date_tag_kind(ec, tmp_path):
    cand = make_candidate(tmp_path, name='peppar_latest',
                          manifest_extra={'candidate': 'peppar_latest'})
    assert 'is not <YYYY-MM-DD>_<tag>_<kind>' in _refusal(ec, cand)


def test_refuses_a_directory_tag_that_is_not_the_tool_tag(ec, tmp_path):
    cand = make_candidate(tmp_path, name='2026-12-18_v3.0.2_allframes',
                          manifest_extra={'candidate': '2026-12-18_v3.0.2_allframes'})
    assert "directory tag 'v3.0.2' is not the tool tag" in _refusal(ec, cand)


def test_refuses_staging_under_another_product_name(ec, tmp_path):
    cand = make_candidate(tmp_path)
    assert "'product' is 'peppar_v3', staging as 'jwst1pass'" in \
        _refusal(ec, cand, product='jwst1pass')


def test_refuses_another_fields_candidate(ec, tmp_path):
    cand = make_candidate(tmp_path)
    assert "'field' is 'zz_ext', staging into 'brick'" in \
        _refusal(ec, cand, field='brick')


def test_refuses_a_sha256sums_path_outside_the_candidate(ec, tmp_path):
    """An entry `../x` would let a candidate vouch for a file it does not hold."""
    cand = make_candidate(tmp_path)
    with open(cand / 'SHA256SUMS', 'a') as handle:
        handle.write(f"{'0' * 64}  ../outside.fits\n")
    assert "'../outside.fits' is not a relative path inside the candidate" in \
        _refusal(ec, cand)


def test_refuses_a_name_listed_twice_in_sha256sums(ec, tmp_path):
    cand = make_candidate(tmp_path)
    note = cand / 'RELEASE_NOTE.md'
    with open(cand / 'SHA256SUMS', 'a') as handle:
        handle.write(f"{_sha(note)}  RELEASE_NOTE.md\n")
    assert "lists 'RELEASE_NOTE.md' twice" in _refusal(ec, cand)


def test_refuses_catalogs_from_two_builds_in_one_candidate(ec, tmp_path):
    """One candidate is one build: two catalogs recording different tool
    shas cannot share one directory tag and one README line."""
    cand = make_candidate(tmp_path, sums=False)
    from astropy.table import Table
    Table({'ra': [266.4], 'dec': [-29.3]}).write(cand / 'second.fits')
    other = _prov()
    other['code']['tool']['sha'] = '3' * 40
    (cand / 'second.fits.prov.json').write_text(json.dumps(other))
    manifest = json.loads((cand / 'MANIFEST.json').read_text())
    manifest['catalogs'].append('second.fits')
    (cand / 'MANIFEST.json').write_text(json.dumps(manifest))
    write_sums(cand)
    assert 'the catalogs record different tool/runner tag+sha' in \
        _refusal(ec, cand)


def test_refuses_a_release_note_that_is_not_in_the_candidate(ec, tmp_path):
    cand = make_candidate(tmp_path, manifest_extra={'release_note': 'NOTES.md'})
    assert "release_note 'NOTES.md' is not a file in" in _refusal(ec, cand)


def test_refuses_a_directory_date_that_is_not_a_date(ec, tmp_path):
    name = '2026-13-45_v3.0.1_allframes'
    cand = make_candidate(tmp_path, name=name,
                          manifest_extra={'candidate': name})
    assert "'2026-13-45' is not a date" in _refusal(ec, cand)


@pytest.mark.parametrize('epoch,expect', [
    (True, 'astrometry.epoch is missing'),
    (float('nan'), 'not an epoch'),
    (float('inf'), 'not an epoch'),
])
def test_refuses_an_epoch_that_is_not_one(ec, tmp_path, epoch, expect):
    """`True` is an int to Python and NaN is a float; neither is an epoch."""
    prov = _prov()
    prov['astrometry']['epoch'] = epoch
    assert expect in _refusal(ec, make_candidate(tmp_path, prov=prov))


def test_refuses_dirty_in_an_upper_case_json_file(ec, tmp_path):
    cand = make_candidate(tmp_path, sums=False)
    (cand / 'gates' / 'RUN.JSON').write_text(json.dumps({'tag': 'v3-dirty'}))
    write_sums(cand)
    assert "gates/RUN.JSON: '-dirty' recorded" in _refusal(ec, cand)


def test_every_problem_is_reported_at_once(ec, tmp_path):
    """One run should tell the builder everything to fix."""
    prov = _prov()
    del prov['code']['runner']
    del prov['astrometry']['epoch']
    cand = make_candidate(tmp_path, prov=prov)
    (cand / 'stray.txt').write_text('x')
    message = _refusal(ec, cand)
    assert 'code.runner is missing' in message
    assert 'astrometry.epoch is missing' in message
    assert 'stray.txt' in message
    assert '3 problem(s)' in message


def test_parse_product_arg(ec, tmp_path):
    assert ec.parse_product_arg(f'peppar_v3={tmp_path}') == \
        ('peppar_v3', tmp_path)
    for bad in ('peppar_v3', f'={tmp_path}', 'peppar_v3=', f'../x={tmp_path}',
                f'a/b={tmp_path}'):
        with pytest.raises(ValueError):
            ec.parse_product_arg(bad)


# ---- staging ----
def _release(sr, monkeypatch, tmp_path, field='zz_ext'):
    monkeypatch.setitem(sr.FIELDS, field, {'data_dir': tmp_path / 'data'})
    monkeypatch.setattr(sr, 'GLOBUS_COLLECTION_ROOT', tmp_path)
    return tmp_path / 'releases'


def _existing_release(release_root, field='zz_ext', version='v9.1-test'):
    """A staged release with one frozen catalog already in it."""
    field_dir = release_root / version / field
    (field_dir / 'catalogs').mkdir(parents=True)
    (field_dir / 'catalogs' / 'joint.fits').write_bytes(b'joint')
    item = {'category': 'catalog', 'kind': 'catalog_joint', 'filter': None,
            'iteration': None, 'observation': None, 'src': '/x/joint.fits',
            'dest': 'catalogs/joint.fits', 'size_bytes': 5, 'sha256': 'ab' * 32}
    manifest = {'field': field, 'version': version, 'mode': 'symlink',
                'built': '2026-12-01T00:00:00-05:00', 'files': [item]}
    (field_dir / 'MANIFEST.json').write_text(json.dumps(manifest))
    (field_dir / 'CHECKSUMS.sha256').write_text(f"{'ab' * 32}  catalogs/joint.fits\n")
    return field_dir


def test_stages_frozen_copies_under_catalogs_product(sr, ec, tmp_path, monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    field_dir, summary = sr.stage_external_catalog(
        'zz_ext', 'v9.1-test', root, 'peppar_v3', cand)
    product_dir = field_dir / 'catalogs' / 'peppar_v3'
    staged = sorted(p.relative_to(product_dir).as_posix()
                    for p in product_dir.rglob('*') if p.is_file())
    assert staged == sorted(['MANIFEST.json', 'RELEASE_NOTE.md', 'SHA256SUMS',
                             'gates/overlap_gate.json', 'gctreasury_peppar.fits',
                             'gctreasury_peppar.fits.prov.json'])
    for rel in staged:
        dest = product_dir / rel
        assert not dest.is_symlink()
        # a COPY: a later rewrite of the candidate cannot reach the release
        assert dest.stat().st_ino != (cand / rel).stat().st_ino
        assert dest.stat().st_nlink == 1
    # the candidate's own SHA256SUMS verifies the staged directory
    for line in (product_dir / 'SHA256SUMS').read_text().splitlines():
        digest, rel = line.split('  ', 1)
        assert _sha(product_dir / rel) == digest
    # no staging directory is left behind
    assert [p.name for p in (field_dir / 'catalogs').iterdir()] == ['peppar_v3']


def test_manifest_checksums_and_readme_record_the_product(sr, ec, tmp_path,
                                                         monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    rows = [f for f in manifest['files'] if f.get('product') == 'peppar_v3']
    assert len(rows) == 6
    assert all(f['dest'].startswith('catalogs/peppar_v3/') for f in rows)
    assert all(f['candidate'] == CANDIDATE for f in rows)
    cat = next(f for f in rows if f['kind'] == ec.EXTERNAL_CATALOG_KIND)
    assert cat['external_catalog']['code']['tool']['sha'] == TOOL_SHA
    assert cat['external_catalog']['astrometry']['epoch'] == 2025.24
    assert cat['url'].endswith('/releases/v9.1-test/zz_ext/catalogs/peppar_v3/'
                               'gctreasury_peppar.fits')
    record = manifest['external_catalogs']['peppar_v3']
    assert record['candidate'] == CANDIDATE
    assert record['code']['runner']['tag'] == 'runners-2026.12.1'

    listed = {ln.split('  ', 1)[1]: ln.split('  ', 1)[0]
              for ln in (field_dir / 'CHECKSUMS.sha256').read_text().splitlines()}
    for f in rows:
        assert listed[f['dest']] == f['sha256'] == _sha(field_dir / f['dest'])

    readme = (field_dir / 'README.md').read_text()
    assert '## External catalog: peppar_v3 (`catalogs/peppar_v3/`)' in readme
    assert f'`{TOOL_SHA}`' in readme and f'`{RUNNER_SHA}`' in readme
    assert 'Reference frame: Gaia DR3 via Gaia+VIRAC2 refcat' in readme
    assert 'position epoch: 2025.24' in readme
    assert 'Release note: `RELEASE_NOTE.md`' in readme
    # the per-field merged-catalog text does not claim this product
    assert 'basic_merged_indivexp_photometry_tables_merged' not in readme
    assert 'image-only release' not in readme


def test_readme_names_a_release_note_addendum(sr, tmp_path, monkeypatch):
    """The candidate MANIFEST names one `release_note`; an addendum shipped
    beside it (the 2026-12 peppar/jwst1pass frame offsets) must be named
    in the README too, or readers never learn it exists."""
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates', sums=False)
    (cand / 'RELEASE_NOTE_ADDENDUM.md').write_text('Gaia DR3 offset\n')
    # a gate output under a subdirectory is not an addendum
    (cand / 'gates' / 'RELEASE_NOTE_draft.md').write_text('draft\n')
    write_sums(cand)
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    readme = (field_dir / 'README.md').read_text()
    assert 'Release note: `RELEASE_NOTE.md`.' in readme
    assert ('Release note addendum: `RELEASE_NOTE_ADDENDUM.md` -- read with '
            'the release note.') in readme
    assert 'RELEASE_NOTE_draft.md' not in readme
    # the named note is never listed again as its own addendum
    assert readme.count('`RELEASE_NOTE.md`') == 1


def test_readme_names_several_addenda_but_not_a_nested_note(sr, tmp_path,
                                                            monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates', sums=False)
    (cand / 'RELEASE_NOTE_ADDENDUM_2.md').write_text('second\n')
    (cand / 'RELEASE_NOTE_ADDENDUM.md').write_text('first\n')
    # starts with RELEASE_NOTE and ends .md, but is not top-level: the
    # path-separator guard, not the name test, must keep it out
    (cand / 'RELEASE_NOTE_extras').mkdir()
    (cand / 'RELEASE_NOTE_extras' / 'figures.md').write_text('figs\n')
    (cand / 'RELEASE_NOTE_ADDENDUM.md.bak').write_text('old\n')
    write_sums(cand)
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    readme = (field_dir / 'README.md').read_text()
    assert ('Release note addenda: `RELEASE_NOTE_ADDENDUM.md`, '
            '`RELEASE_NOTE_ADDENDUM_2.md` -- read with the release note.'
            ) in readme
    assert 'figures.md' not in readme and 'RELEASE_NOTE_extras' not in readme
    assert '.md.bak' not in readme


def test_readme_with_no_declared_note_calls_the_files_release_notes(
        sr, tmp_path, monkeypatch):
    """With no `release_note` in the candidate MANIFEST there is nothing for
    a file to be an addendum TO: the README names them as the notes."""
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates', sums=False,
                          manifest_extra={'release_note': None})
    (cand / 'RELEASE_NOTE_ADDENDUM.md').write_text('offset\n')
    write_sums(cand)
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    readme = (field_dir / 'README.md').read_text()
    assert ('Release notes: `RELEASE_NOTE.md`, `RELEASE_NOTE_ADDENDUM.md`.'
            ) in readme
    assert 'addend' not in readme.split('Release notes:')[0].lower()
    assert 'Release note:' not in readme
    assert 'read with the release note' not in readme


def test_readme_without_an_addendum_is_unchanged(sr, tmp_path, monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    assert 'addend' not in (field_dir / 'README.md').read_text().lower()


def test_adding_to_a_staged_release_keeps_built_and_existing_checksums(
        sr, tmp_path, monkeypatch):
    """`built` is what release_freshness compares quarantine twins against;
    the existing CHECKSUMS lines are cited.  Neither may move."""
    root = _release(sr, monkeypatch, tmp_path)
    field_dir = _existing_release(root)
    before = json.loads((field_dir / 'MANIFEST.json').read_text())
    cand = make_candidate(tmp_path / 'candidates')
    sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3', cand,
                              allow_older=True)
    after = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert after['built'] == before['built']
    assert after['files'][0] == before['files'][0]
    lines = (field_dir / 'CHECKSUMS.sha256').read_text().splitlines()
    assert lines[0] == f"{'ab' * 32}  catalogs/joint.fits"
    assert len(lines) == 1 + 6
    assert (field_dir / 'catalogs' / 'joint.fits').read_bytes() == b'joint'


def test_a_staged_release_is_frozen_without_allow_older(sr, tmp_path,
                                                        monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    _existing_release(root)
    cand = make_candidate(tmp_path / 'candidates')
    with pytest.raises(sr.FrozenReleaseError):
        sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3', cand)


def test_refuses_to_overwrite_a_staged_product(sr, tmp_path, monkeypatch):
    """Even with --allow-older-version: a new build is a new version."""
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    manifest_before = (field_dir / 'MANIFEST.json').read_text()
    newer = make_candidate(tmp_path / 'candidates2')
    with pytest.raises(sr.ExternalCatalogGateError, match='already staged'):
        sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3',
                                  newer, allow_older=True)
    assert (field_dir / 'MANIFEST.json').read_text() == manifest_before


def test_refuses_overwrite_when_only_the_manifest_claims_the_product(
        sr, tmp_path, monkeypatch):
    """The directory gone but the manifest still listing it is a release in
    an inconsistent state -- not a free slot."""
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    import shutil
    shutil.rmtree(field_dir / 'catalogs' / 'peppar_v3')
    with pytest.raises(sr.ExternalCatalogGateError, match='already staged'):
        sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3',
                                  cand, allow_older=True)


def test_a_product_directory_with_no_manifest_row_is_named_as_interrupted(
        sr, tmp_path, monkeypatch):
    """A run killed between the rename and the manifest write leaves the
    directory and no row.  Refuse, but say that is what happened rather than
    calling it a staged product."""
    root = _release(sr, monkeypatch, tmp_path)
    field_dir = _existing_release(root)
    (field_dir / 'catalogs' / 'peppar_v3').mkdir()
    cand = make_candidate(tmp_path / 'candidates')
    with pytest.raises(sr.ExternalCatalogGateError,
                       match='was interrupted after the copy'):
        sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3',
                                  cand, allow_older=True)


def _release_files(field_dir):
    return {name: ((field_dir / name).read_bytes()
                   if (field_dir / name).is_file() else None)
            for name in ('MANIFEST.json', 'CHECKSUMS.sha256', 'README.md')}


@pytest.mark.parametrize('fail_at', ['manifest', 'readme'])
def test_a_failed_record_write_is_rolled_back_and_a_retry_stages(
        sr, tmp_path, monkeypatch, fail_at):
    """The disk filling up after the product directory is in place (the
    manifest write, or the README after manifest and checksums are written)
    must leave the release as it was -- not a directory the overwrite
    refusal then blocks every retry on."""
    import errno
    root = _release(sr, monkeypatch, tmp_path)
    field_dir = _existing_release(root)
    before = _release_files(field_dir)
    cand = make_candidate(tmp_path / 'candidates')

    def full_disk(*args, **kwargs):
        raise OSError(errno.ENOSPC, 'No space left on device')

    with monkeypatch.context() as patch:
        if fail_at == 'manifest':
            patch.setattr(sr, '_write_text_atomic', full_disk)
        else:
            patch.setattr(sr, 'write_readme', full_disk)
        with pytest.raises(OSError, match='No space left'):
            sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                      'peppar_v3', cand, allow_older=True)
    assert _release_files(field_dir) == before
    assert sorted(p.name for p in (field_dir / 'catalogs').iterdir()) == \
        ['joint.fits']

    sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3', cand,
                              allow_older=True)
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    assert 'peppar_v3' in manifest['external_catalogs']


def test_a_sha256sums_that_changes_during_the_copy_is_not_shipped(
        sr, tmp_path, monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    real_copy2 = sr.shutil.copy2

    def corrupting_copy2(src, dest, *a, **kw):
        out = real_copy2(src, dest, *a, **kw)
        if str(src).endswith('SHA256SUMS'):
            with open(dest, 'a') as handle:
                handle.write(f"{'0' * 64}  extra.fits\n")
        return out

    monkeypatch.setattr(sr.shutil, 'copy2', corrupting_copy2)
    with pytest.raises(sr.ExternalCatalogGateError,
                       match='SHA256SUMS changed while'):
        sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3', cand)
    assert list((root / 'v9.1-test' / 'zz_ext' / 'catalogs').iterdir()) == []


def test_readme_keeps_a_catalog_subdirectory(sr, tmp_path, monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates', sums=False)
    (cand / 'tables').mkdir()
    for name in ('gctreasury_peppar.fits', 'gctreasury_peppar.fits.prov.json'):
        (cand / name).rename(cand / 'tables' / name)
    manifest = json.loads((cand / 'MANIFEST.json').read_text())
    manifest['catalogs'] = ['tables/gctreasury_peppar.fits']
    (cand / 'MANIFEST.json').write_text(json.dumps(manifest))
    write_sums(cand)
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    readme = (field_dir / 'README.md').read_text()
    assert ('- `tables/gctreasury_peppar.fits` (provenance: '
            '`tables/gctreasury_peppar.fits.prov.json`)') in readme


def test_a_refused_candidate_writes_nothing(sr, tmp_path, monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    prov = _prov()
    prov['code']['tool']['tag'] = 'v3.0.1-dirty'
    cand = make_candidate(tmp_path / 'candidates', prov=prov)
    with pytest.raises(sr.ExternalCatalogGateError):
        sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3', cand)
    assert not root.exists()


def test_dry_run_runs_the_gates_and_writes_nothing(sr, tmp_path, monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    field_dir, summary = sr.stage_external_catalog(
        'zz_ext', 'v9.1-test', root, 'peppar_v3', cand, dry_run=True)
    assert summary['candidate'] == CANDIDATE
    assert not root.exists()


def test_a_copy_that_does_not_match_the_gate_is_not_left_behind(
        sr, tmp_path, monkeypatch):
    """A source rewritten between the gate and the copy: the copy is re-hashed,
    refused, and its partial directory removed -- otherwise the overwrite
    refusal would block every later attempt."""
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    real_copy2 = sr.shutil.copy2

    def corrupting_copy2(src, dest, *a, **kw):
        out = real_copy2(src, dest, *a, **kw)
        if str(src).endswith('.fits'):
            with open(dest, 'ab') as handle:
                handle.write(b'x')
        return out

    monkeypatch.setattr(sr.shutil, 'copy2', corrupting_copy2)
    with pytest.raises(sr.ExternalCatalogGateError, match='changed while'):
        sr.stage_external_catalog('zz_ext', 'v9.1-test', root, 'peppar_v3', cand)
    catalogs = root / 'v9.1-test' / 'zz_ext' / 'catalogs'
    assert list(catalogs.iterdir()) == []
    assert not (root / 'v9.1-test' / 'zz_ext' / 'MANIFEST.json').exists()


def test_other_writers_keep_the_external_section(sr, tmp_path, monkeypatch):
    """The joint-catalog and exposures-only paths regenerate README.md from the
    manifest rows; the external section must come back from those rows."""
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    (field_dir / 'README.md').unlink()
    sr.write_readme(field_dir, 'zz_ext', 'v9.1-test', manifest['files'],
                    manifest['mode'], built_at=manifest['built'])
    assert '## External catalog: peppar_v3' in \
        (field_dir / 'README.md').read_text()


# ---- the command line ----
def _main(sr, *args):
    return sr.main(['--field', 'zz_ext', '--version', 'v9.1-test', *args])


def test_cli_is_a_dry_run_without_stage(sr, tmp_path, monkeypatch, capsys):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    rc = _main(sr, '--release-root', str(root),
               '--external-catalog', f'peppar_v3={cand}')
    assert rc == 0
    assert 'Nothing was written' in capsys.readouterr().out
    assert not root.exists()


def test_cli_refuses_a_bad_candidate_with_exit_2(sr, tmp_path, monkeypatch,
                                                 capsys):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates', sums=False)
    rc = _main(sr, '--release-root', str(root), '--stage',
               '--external-catalog', f'peppar_v3={cand}')
    assert rc == 2
    assert 'no SHA256SUMS' in capsys.readouterr().err
    assert not root.exists()


def test_cli_stages_two_products_in_one_run(sr, tmp_path, monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    peppar = make_candidate(tmp_path / 'a')
    prov = _prov()
    prov['code']['tool'].update(name='jwst1pass', tag='v1.2')
    onepass = make_candidate(tmp_path / 'b', name='2026-12-18_v1.2_f212n',
                             product='jwst1pass', prov=prov,
                             manifest_extra={'candidate': '2026-12-18_v1.2_f212n'})
    rc = _main(sr, '--release-root', str(root), '--stage',
               '--external-catalog', f'peppar_v3={peppar}',
               '--external-catalog', f'jwst1pass={onepass}')
    assert rc == 0
    manifest = json.loads((root / 'v9.1-test' / 'zz_ext' /
                           'MANIFEST.json').read_text())
    assert sorted(manifest['external_catalogs']) == ['jwst1pass', 'peppar_v3']


def test_cli_gates_every_candidate_before_staging_any(sr, tmp_path, monkeypatch):
    """A bad second candidate must not leave the first one staged alone."""
    root = _release(sr, monkeypatch, tmp_path)
    good = make_candidate(tmp_path / 'a')
    bad = make_candidate(tmp_path / 'b', product='jwst1pass', sums=False)
    rc = _main(sr, '--release-root', str(root), '--stage',
               '--external-catalog', f'peppar_v3={good}',
               '--external-catalog', f'jwst1pass={bad}')
    assert rc == 2
    assert not root.exists()


def test_cli_refuses_the_same_product_named_twice(sr, tmp_path, monkeypatch,
                                                  capsys):
    root = _release(sr, monkeypatch, tmp_path)
    first = make_candidate(tmp_path / 'a')
    second = make_candidate(tmp_path / 'b')
    with pytest.raises(SystemExit) as info:
        _main(sr, '--release-root', str(root), '--stage',
              '--external-catalog', f'peppar_v3={first}',
              '--external-catalog', f'peppar_v3={second}')
    assert info.value.code == 2
    assert 'a PRODUCT is named twice' in capsys.readouterr().err
    assert not root.exists()


def test_cli_refuses_combination_with_the_joint_catalog(sr, tmp_path,
                                                        monkeypatch):
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    assert _main(sr, '--release-root', str(root), '--stage', '--joint-catalog',
                 '--external-catalog', f'peppar_v3={cand}') == 2
    assert not root.exists()


# ---- the page ----
def test_page_names_the_external_product(sr, tmp_path, monkeypatch):
    mw = _load('make_webpage', os.path.join(_REL, 'make_webpage.py'))
    root = _release(sr, monkeypatch, tmp_path)
    cand = make_candidate(tmp_path / 'candidates')
    field_dir, _ = sr.stage_external_catalog('zz_ext', 'v9.1-test', root,
                                             'peppar_v3', cand)
    manifest = json.loads((field_dir / 'MANIFEST.json').read_text())
    page = mw.render_field_page('zz_ext', manifest, None)
    assert 'External catalog: peppar_v3' in page
    assert 'Preliminary catalog release' not in page
