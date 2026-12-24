"""A post-release NOTICE*.md in a version's directory reaches that version's page.

The v1.9 gc-treasury release needed one after its exposures were rewritten in
place (issue #1399): MANIFEST.json stays the record of what was released, so
the page has to find the notice on disk and put it above everything else.
"""
import importlib.util
import os
import sys

import pytest

# .../jwst_gc_pipeline/cmz/tests/test_release_notices.py -> repo root (4 up)
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
_REL = os.path.join(_REPO, 'scripts', 'release')


@pytest.fixture(scope='module')
def mw():
    if _REL not in sys.path:            # scripts/release siblings import each other
        sys.path.insert(0, _REL)
    spec = importlib.util.spec_from_file_location(
        'make_webpage', os.path.join(_REL, 'make_webpage.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


MANIFEST = {'globus_https_base': 'https://example.data.globus.org/',
            'release_path': '/releases/v1.9-2026.10/gc-treasury'}

NOTICE = """# Notice: exposures were modified after release

*Posted 2026-12-24. 3680 of the 4040 exposures changed; the `catalogs`
are not affected.*

## What happened

Body text that is not the summary.
"""


def test_title_summary_and_url_come_from_the_notice(mw, tmp_path):
    (tmp_path / 'NOTICE_2026-12.md').write_text(NOTICE)
    [(title, summary, url)] = mw.release_notices(tmp_path, MANIFEST)
    assert title == 'Notice: exposures were modified after release'
    # first paragraph only, joined across lines, markdown marks removed
    assert summary == ('Posted 2026-12-24. 3680 of the 4040 exposures changed; '
                       'the catalogs are not affected.')
    assert url == ('https://example.data.globus.org/releases/v1.9-2026.10/'
                   'gc-treasury/NOTICE_2026-12.md')


def test_only_top_level_notice_files_count(mw, tmp_path):
    (tmp_path / 'README.md').write_text('# Not a notice\n\ntext\n')
    (tmp_path / 'sub').mkdir()
    (tmp_path / 'sub' / 'NOTICE_x.md').write_text(NOTICE)
    (tmp_path / 'NOTICE_dir.md').mkdir()
    assert mw.release_notices(tmp_path, MANIFEST) == []


def test_several_notices_sorted_by_name_and_untitled_falls_back(mw, tmp_path):
    (tmp_path / 'NOTICE_2027-01.md').write_text('no heading here\n')
    (tmp_path / 'NOTICE_2026-12.md').write_text(NOTICE)
    notices = mw.release_notices(tmp_path, MANIFEST)
    assert [n[0] for n in notices] == [
        'Notice: exposures were modified after release', 'NOTICE_2027-01.md']
    assert notices[1][1] == 'no heading here'


def test_no_release_dir_or_no_https_base(mw, tmp_path):
    assert mw.release_notices(None, MANIFEST) == []
    (tmp_path / 'NOTICE_2026-12.md').write_text(NOTICE)
    [(_, _, url)] = mw.release_notices(tmp_path, {})
    assert url is None
    [banner] = mw._notice_banners(mw.release_notices(tmp_path, {}))
    assert 'Read the notice' not in banner


def test_banner_is_escaped(mw):
    [banner] = mw._notice_banners([('A <b> & c', 'x < y', "https://h/p?a='1'")])
    assert '<b>A &lt;b&gt; &amp; c.</b> x &lt; y' in banner
    assert "href='https://h/p?a=&#x27;1&#x27;'" in banner


def test_page_puts_the_notice_first_under_the_header(mw):
    manifest = dict(MANIFEST, field='f', version='v1.9-2026.10', group=None,
                    built='2026-10-05', mode='copy',
                    globus_collection_id='x', files=[])
    page = mw.render_field_page(
        'f', manifest, None,
        notices=[('Notice: exposures changed', 'Catalogs unaffected.', None)])
    assert 'Notice: exposures changed.</b> Catalogs unaffected.' in page
    assert page.index('</header><main>') < page.index('Notice: exposures changed')
    # and nothing when there is no notice
    assert 'Notice:' not in mw.render_field_page('f', manifest, None)




def test_main_puts_each_versions_notice_on_that_versions_page(mw, tmp_path):
    """The notice rides the page of the version whose directory holds it,
    older versions included, and no other page."""
    import json
    root, out = tmp_path / 'rel', tmp_path / 'site'
    for ver in ('v1.0-2026.06', 'v1.1-2026.07'):
        d = root / ver / 'testfield'
        d.mkdir(parents=True)
        (d / 'MANIFEST.json').write_text(json.dumps({
            'version': ver, 'built': '2026-08-04T00:00:00Z', 'files': [],
            'globus_https_base': 'https://example.invalid',
            'globus_collection_id': '00000000-0000-0000-0000-000000000000',
            'release_path': f'/releases/{ver}/testfield'}))
    (root / 'v1.0-2026.06' / 'testfield' / 'NOTICE_2026-12.md').write_text(
        '# Old-version erratum\n\nOnly the old one.\n')
    mw.main(['--fields', 'testfield', '--release-root', str(root), '--out', str(out)])
    old = (out / 'testfield.v1.0-2026.06.html').read_text()
    assert 'Old-version erratum.</b> Only the old one.' in old
    assert 'NOTICE_2026-12.md' in old
    assert 'Old-version erratum' not in (out / 'testfield.html').read_text()
