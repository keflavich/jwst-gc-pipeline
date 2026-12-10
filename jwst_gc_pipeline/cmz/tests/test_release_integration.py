"""Tests for the CMZ release orchestrator + webpage Aladin pane.

These live in scripts/release (not importable as a package), so import them from
their file paths.
"""
import importlib.util
import math
import os
import re

import pytest

# .../jwst_gc_pipeline/cmz/tests/test_release_integration.py -> repo root (4 up)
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


def _build_cmz():
    return _load('build_cmz_products',
                 os.path.join(_REL, 'build_cmz_products.py'))


def _make_webpage():
    return _load('make_webpage', os.path.join(_REL, 'make_webpage.py'))


# ---- orchestrator ----
def test_dry_run_all_steps_no_deps(tmp_path, capsys):
    bcp = _build_cmz()
    spec = {
        'version': 'v1.2', 'out_dir': str(tmp_path / 'cmz'),
        'hats': False,
        'fields': [
            {'field': 'brick', 'program': '2221', 'obsid': '001',
             'catalog': '/data/brick_m7.fits',
             'f212n_i2d': '/data/brick_f212n_i2d.fits',
             'long_i2d': '/data/brick_f405n_i2d.fits', 'long_band': 'F405N'},
            {'field': 'sgrc', 'program': '4147', 'obsid': '012',
             'catalog': '/data/sgrc_m7.fits',
             'f212n_i2d': '/data/sgrc_f212n_i2d.fits',
             'long_i2d': '/data/sgrc_f480m_i2d.fits', 'long_band': 'F480M'},
        ],
    }
    out = bcp.run(spec, dry_run=True)
    assert out == str(tmp_path / 'cmz')
    log = capsys.readouterr().out
    assert 'assembling catalog from 2 field(s)' in log
    assert 'HiPS F212N += brick' in log and 'HiPS F480M += sgrc' in log
    # two-color prefers F480M as red
    assert 'R=' in log and 'F480M' in log


def test_only_subset_and_bad_step(tmp_path):
    bcp = _build_cmz()
    spec = {'out_dir': str(tmp_path), 'fields': []}
    bcp.run(spec, only=('hips',), dry_run=True)   # empty fields -> no-op, no raise
    with pytest.raises(SystemExit):
        bcp.main(['--spec', os.devnull, '--only', 'bogus'])


def test_hats_skipped_when_not_requested(tmp_path, capsys):
    bcp = _build_cmz()
    spec = {'out_dir': str(tmp_path), 'hats': False, 'fields': []}
    bcp.run(spec, only=('hats',), dry_run=True)
    assert 'not requested' in capsys.readouterr().out


def _capture_to_hats(monkeypatch):
    """Stub hats_export.to_hats (+ the hats-import guard) and record its call."""
    from jwst_gc_pipeline.cmz import hats_export as HE
    calls = []
    monkeypatch.setattr(HE, '_require_hats_import', lambda: None)
    monkeypatch.setattr(
        HE, 'to_hats', lambda *args, **kw: calls.append((args, kw)))
    return calls


def test_hats_step_uses_assembled_catalog_coord_and_deep_order(tmp_path, monkeypatch):
    """The assembled parquet has skycoord_ref_ra/dec, not ra/dec, and the CMZ is
    too crowded for to_hats' order-7 default (PR #131 measured >600k sources in
    one order-7 pixel), so the HATS step must pass its own defaults."""
    calls = _capture_to_hats(monkeypatch)
    bcp = _build_cmz()
    stem = str(tmp_path / 'cmz_catalog')
    open(stem + '.parquet', 'w').close()
    out = bcp.build_hats({'hats': True}, str(tmp_path), stem)
    assert out == str(tmp_path / 'hats')
    (args, kw), = calls
    assert args == (stem + '.parquet', str(tmp_path / 'hats'), 'cmz_jwst')
    assert kw == {'ra_col': 'skycoord_ref_ra', 'dec_col': 'skycoord_ref_dec',
                  'highest_order': 12, 'pixel_threshold': 1_000_000,
                  'threaded': True}


def test_hats_step_spec_overrides(tmp_path, monkeypatch):
    calls = _capture_to_hats(monkeypatch)
    bcp = _build_cmz()
    stem = str(tmp_path / 'cmz_catalog')
    open(stem + '.parquet', 'w').close()
    spec = {'hats': True, 'hats_ra_col': 'ra', 'hats_dec_col': 'dec',
            'hats_highest_order': 9, 'hats_pixel_threshold': 500,
            'hats_threaded': False}
    bcp.build_hats(spec, str(tmp_path), stem)
    (_, kw), = calls
    assert kw == {'ra_col': 'ra', 'dec_col': 'dec', 'highest_order': 9,
                  'pixel_threshold': 500, 'threaded': False}


# ---- webpage Aladin pane ----
def test_cmz_explorer_html():
    mw = _make_webpage()
    html = mw.render_cmz_explorer('cmz/hips/CMZ_color',
                                  cat_hips_url='cmz/hips/cmz_cat',
                                  moc_url='cmz/cmz_f212n_coverage.fits')
    assert 'aladin-lite-div' in html
    assert 'aladin.cds.unistra.fr/AladinLite/api/v3' in html
    assert 'cmz/hips/CMZ_color' in html          # color HiPS wired
    assert 'A.catalogHiPS' in html and 'cmz/hips/cmz_cat' in html
    assert 'A.MOCFromURL' in html and 'coverage.fits' in html
    assert html.startswith('<!doctype html>')


def test_cmz_explorer_optional_layers_omitted():
    mw = _make_webpage()
    html = mw.render_cmz_explorer('cmz/hips/CMZ_color')  # no cat, no moc
    assert 'A.catalogHiPS' not in html
    assert 'A.MOCFromURL' not in html
    assert 'cmz/hips/CMZ_color' in html


# ---- webpage preview selection ----
def _fake_release(root, field, version, with_preview):
    """Minimal on-disk release: MANIFEST.json (+ an optional preview jpg)."""
    import json
    d = os.path.join(root, version, field)
    os.makedirs(d, exist_ok=True)
    json.dump({'version': version, 'built': '2026-08-04T00:00:00Z', 'files': [],
               'globus_https_base': 'https://example.invalid',
               'globus_collection_id': '00000000-0000-0000-0000-000000000000',
               'release_path': f'/releases/{version}/{field}'},
              open(os.path.join(d, 'MANIFEST.json'), 'w'))
    if with_preview:
        p = os.path.join(d, 'preview')
        os.makedirs(p, exist_ok=True)
        # 1x1 JPEG is enough: make_webpage only copies the file
        open(os.path.join(p, f'{field}_rgb_f212n_f187n_f182m.jpg'), 'wb').write(b'\xff\xd8\xff\xd9')


def test_preview_falls_back_to_an_older_version(tmp_path):
    """A re-stage that ships no preview/ of its own must not blank the card:
    the newest version that HAS a preview supplies it."""
    mw = _make_webpage()
    root, out = str(tmp_path / 'rel'), str(tmp_path / 'site')
    _fake_release(root, 'testfield', 'v1.0-2026.06', with_preview=True)
    _fake_release(root, 'testfield', 'v1.1-2026.07', with_preview=False)
    mw.main(['--fields', 'testfield', '--release-root', root, '--out', out])
    index = open(os.path.join(out, 'index.html')).read()
    assert 'assets/testfield.jpg' in index
    assert os.path.isfile(os.path.join(out, 'assets', 'testfield.jpg'))
    # the channels are still parsed from the preview filename
    assert 'R=F212N' in open(os.path.join(out, 'testfield.html')).read()


def test_no_preview_anywhere_leaves_the_card_thumbless(tmp_path):
    mw = _make_webpage()
    root, out = str(tmp_path / 'rel'), str(tmp_path / 'site')
    _fake_release(root, 'testfield', 'v1.0-2026.06', with_preview=False)
    mw.main(['--fields', 'testfield', '--release-root', root, '--out', out])
    assert 'assets/testfield.jpg' not in open(os.path.join(out, 'index.html')).read()


# ---- RGB preview: module-split fields ----
def test_science_paths_returns_every_module_mosaic(tmp_path):
    """arches/quintuplet stage one mosaic per module; all of them must be
    returned so load_science can coadd them (picking one would show half the
    field)."""
    mpr = _load('make_preview_rgb', os.path.join(_REL, 'make_preview_rgb.py'))
    import pathlib
    d = tmp_path / 'images' / 'F212N'
    d.mkdir(parents=True)
    for mod in ('nrca', 'nrcb'):
        (d / f'jw02045-o001_t001_nircam_clear-f212n-{mod}_i2d.fits').touch()
    got = mpr.science_paths(pathlib.Path(str(tmp_path)), 'F212N', None)
    assert len(got) == 2 and got == sorted(got)
    # a field WITH a merged mosaic still prefers it, alone
    (d / 'jw02045-o001_t001_nircam_clear-f212n-merged_i2d.fits').touch()
    assert len(mpr.science_paths(pathlib.Path(str(tmp_path)), 'F212N', None)) == 1


# NOTE: the gate-honesty checks that used to live here (a check with no PASS key
# is not a pass; a field where nothing could be compared is not green) were
# superseded on main by the per-module/view rework in
# registration_failsafes.scan_field, which makes could-not-verify BLOCK rather
# than warn.  They are covered by
# jwst_gc_pipeline/photometry/tests/test_registration_per_module_gate.py
# (test_errored_check_is_not_counted_as_a_pass, test_no_mosaics_is_unverified_not_pass,
# test_sole_band_with_passing_own_catalog_is_not_blocked).


# ---- README describes what is actually staged ----
def _sr():
    return _load('stage_release', os.path.join(_REL, 'stage_release.py'))


def _readme_images_section(tmp_path, srcs, kinds=()):
    sr = _sr()
    items = [{'category': 'image', 'kind': k or 'science', 'src': s, 'filter': 'F212N'}
             for s, k in zip(srcs, list(kinds) + ['science'] * len(srcs))]
    sr.write_readme(tmp_path, 'testfield', 'v9.9', items, 'copy')
    text = (tmp_path / 'README.md').read_text()
    return text.split('## Images')[1].split('##')[0]


def test_readme_calls_out_a_module_split_field(tmp_path):
    section = _readme_images_section(tmp_path, [
        '/x/jw02045-o001_t001_nircam_clear-f212n-nrca_i2d.fits',
        '/x/jw02045-o001_t001_nircam_clear-f212n-nrcb_i2d.fits'])
    assert 'nrca' in section and 'nrcb' in section
    assert 'per-module' in section


def test_readme_does_not_call_miri_a_module_split(tmp_path):
    """sgrb2 has a merged mosaic in all ten NIRCam filters PLUS MIRI; keying off
    'anything but merged' told its readers it had no full-field mosaic."""
    section = _readme_images_section(tmp_path, [
        '/x/jw05365-o001_t001_nircam_clear-f182m-merged_i2d.fits',
        '/x/jw05365-o002-998_t001_miri_clear-f770w-mirimage_data_i2d.fits'])
    assert 'per-module' not in section
    assert 'MIRI science mosaic' in section


def test_readme_omits_residual_model_lines_when_none_staged(tmp_path):
    section = _readme_images_section(
        tmp_path, ['/x/jw05365-o001_t001_nircam_clear-f182m-merged_i2d.fits'])
    assert 'residual' not in section and 'PSF model' not in section


def test_readme_says_image_only_when_no_catalogs(tmp_path):
    sr = _sr()
    sr.write_readme(tmp_path, 'testfield', 'v9.9',
                    [{'category': 'image', 'kind': 'science', 'filter': 'F182M',
                      'src': '/x/jw05365-o001_t001_nircam_clear-f182m-merged_i2d.fits'}],
                    'copy')
    assert 'image-only release: no catalogs' in (tmp_path / 'README.md').read_text()


# ---- staging guards ----
def test_image_only_fields_declare_skip_catalogs():
    """An image-only field's status must not depend on the operator remembering
    --images-only: ngc6334 is private and image-only by design, and the three
    globulars are public image-only releases.

    arches, quintuplet, sickle and sgra were on the first list while their
    catalogs were uncertified and have since left it -- each now ships catalogs,
    so declaring `skip_catalogs` would suppress them.  They are asserted the
    other way below, which is what keeps the removal deliberate rather than a
    silent drop.
    """
    sr = _sr()
    for field in ('ngc6334', 'm4', 'm92', 'ngc6397'):
        assert sr.FIELDS[field].get('skip_catalogs') is True, field
    for field in ('arches', 'quintuplet', 'sickle', 'sgra'):
        assert sr.FIELDS[field].get('skip_catalogs') is not True, field


def test_version_is_required():
    sr = _sr()
    with pytest.raises(SystemExit):
        sr.main(['--field', 'sgra'])


def test_refuses_to_stage_into_an_older_version(tmp_path, capsys, monkeypatch):
    sr = _sr()
    for name in ('v1.0-2026.06', 'v2.0-2027.01'):
        (tmp_path / name).mkdir()
    monkeypatch.setattr(sr, 'build_manifest',
                        lambda *a, **k: [{'category': 'image', 'kind': 'science',
                                          'filter': 'F212N', 'iteration': None,
                                          'observation': None, 'instrument': 'NIRCam',
                                          'src': '/x/a.fits', 'dest': 'images/F212N/a.fits',
                                          'size_bytes': 1}])
    rc = sr.main(['--field', 'sgra', '--stage', '--release-root', str(tmp_path),
                  '--version', 'v1.0-2026.06'])
    assert rc == 2
    assert 'REFUSING TO STAGE' in capsys.readouterr().err


# ---- preview grids ----
def test_grids_differ_detects_a_mixed_scale_pair(tmp_path):
    from astropy.io import fits
    import numpy as np
    mpr = _load('make_preview_rgb', os.path.join(_REL, 'make_preview_rgb.py'))
    paths = []
    for name, cdelt in (('sw.fits', 1e-5), ('lw.fits', 2e-5)):
        hdu = fits.ImageHDU(np.zeros((4, 4), dtype='float32'), name='SCI')
        hdu.header.update({'CTYPE1': 'RA---TAN', 'CTYPE2': 'DEC--TAN',
                           'CRVAL1': 266.4, 'CRVAL2': -28.9, 'CRPIX1': 2, 'CRPIX2': 2,
                           'CDELT1': -cdelt, 'CDELT2': cdelt})
        path = tmp_path / name
        fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)
        paths.append(str(path))
    assert mpr.grids_differ(paths) is True
    assert mpr.grids_differ(paths[:1]) is False


# ---- on-sky overview panel ----
def _fo():
    return _load('field_overview', os.path.join(_REL, 'field_overview.py'))


def _geom(name, lon0, lat0, size=0.05):
    """One square footprint near the Galactic Centre, in ICRS degrees."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    corners = [(lon0, lat0), (lon0 + size, lat0), (lon0 + size, lat0 + size),
               (lon0, lat0 + size)]
    icrs = [SkyCoord(l * u.deg, b * u.deg, frame='galactic').icrs for l, b in corners]
    return {'field': name, 'href': f'{name}.html',
            'polys': [[(float(c.ra.deg), float(c.dec.deg)) for c in icrs]]}


def test_section_is_empty_without_geometry():
    """No footprints -> the index must look exactly as it always did, not like a
    broken widget."""
    assert _fo().section([]) == ''


def test_every_field_is_a_link_in_the_static_map():
    fo = _fo()
    html_out = fo.section([_geom('brick', 0.2, 0.0), _geom('sgrc', -0.5, -0.1)])
    assert html_out.count('class="ov-field"') == 2
    # once in the map, once in the legend -- the legend is what keeps the
    # click-through usable if the SVG cannot render
    assert html_out.count('href="brick.html"') == 2
    assert html_out.count('href="sgrc.html"') == 2


def test_static_map_needs_no_script_to_navigate():
    """The <a> elements are plain links: JS off, strict CSP, file:// all work."""
    fo = _fo()
    svg = fo.static_svg([_geom('brick', 0.2, 0.0)], 'galactic')
    assert svg.startswith('<svg') and '<a class="ov-field" href="brick.html"' in svg
    assert 'script' not in svg


def test_galactic_longitudes_wrap_at_180():
    """The CMZ straddles l = 0; on a 0..360 axis it would split into two clumps
    at opposite ends of the map."""
    fo = _fo()
    framed, frame = fo.to_galactic([_geom('x', -0.4, 0.0)['polys'][0]])
    assert frame == 'galactic'
    assert all(-1.0 < lon < 1.0 for lon, _ in framed[0])


def test_labels_are_pushed_apart_when_they_would_overlap():
    fo = _fo()
    out = fo._spread_labels([[100.0, 50.0, 40.0], [110.0, 50.0, 40.0],
                             [900.0, 50.0, 40.0]])
    assert out[0][1] == 50.0
    assert out[1][1] >= 50.0 + fo.LABEL_DY        # collides -> moved down
    assert out[2][1] == 50.0                      # far away -> untouched


def test_collect_drops_a_field_whose_mosaics_cannot_be_read(tmp_path):
    fo = _fo()
    (tmp_path / 'images' / 'F212N').mkdir(parents=True)
    (tmp_path / 'images' / 'F212N' / 'not-a-mosaic_i2d.fits').write_text('garbage')
    assert fo.collect([('broken', tmp_path, 'broken.html')]) == []


def test_overview_sits_between_the_gc_section_and_the_next_group():
    mw = _make_webpage()
    fields = [{'field': 'brick', 'version': 'v1', 'group': None, 'preview': None,
               'n_images': 1, 'n_catalogs': 0},
              {'field': 'w51', 'version': 'v1', 'group': 'galactic_plane',
               'preview': None, 'n_images': 1, 'n_catalogs': 0}]
    page = mw.render_index(fields, overview_html='<section class=overview>MAP</section>')
    gc = page.index('>Galactic Center<')
    panel = page.index('class=overview')
    plane = page.index('>Galactic Plane<')
    assert gc < panel < plane


def test_overview_is_omitted_when_absent():
    mw = _make_webpage()
    page = mw.render_index([{'field': 'brick', 'version': 'v1', 'group': None,
                             'preview': None, 'n_images': 1, 'n_catalogs': 0}])
    assert 'class=overview' not in page


# ---- overview geometry, against real FITS rather than synthetic dicts ----
def _write_mosaic(path, crval=(266.4, -28.94), cdelt=1.0e-5, shape=(64, 64)):
    """A staged-looking i2d: rectified plain TAN, SCI extension, no SIP."""
    from astropy.io import fits
    import numpy as np
    path.parent.mkdir(parents=True, exist_ok=True)
    hdu = fits.ImageHDU(np.zeros(shape, dtype='float32'), name='SCI')
    hdu.header.update({'CTYPE1': 'RA---TAN', 'CTYPE2': 'DEC--TAN',
                       'CRVAL1': crval[0], 'CRVAL2': crval[1],
                       'CRPIX1': shape[1] / 2, 'CRPIX2': shape[0] / 2,
                       'CDELT1': -cdelt, 'CDELT2': cdelt})
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path, overwrite=True)


def test_footprint_polys_reads_the_real_corners(tmp_path):
    """The synthetic-geometry tests all pass with a broken glob or a wrong HDU
    name; this one does not."""
    fo = _fo()
    _write_mosaic(tmp_path / 'images' / 'F212N' /
                  'jw01939-o001_t001_nircam_clear-f212n-merged_i2d.fits')
    polys = fo.footprint_polys(tmp_path)
    assert len(polys) == 1 and len(polys[0]) == 4
    ras = [p[0] for p in polys[0]]
    decs = [p[1] for p in polys[0]]
    assert min(ras) < 266.4 < max(ras) and min(decs) < -28.94 < max(decs)
    # calc_footprint spans pixel centres 0.5..N+0.5, i.e. 63 px at 1e-5 deg/px
    assert abs((max(decs) - min(decs)) - 63 * 1.0e-5) < 1e-7


def test_residual_and_model_images_are_not_drawn(tmp_path):
    """A field stages residual/model i2d beside the science mosaic; including
    them triples the polygons and draws each field three times over."""
    fo = _fo()
    base = tmp_path / 'images' / 'F212N'
    _write_mosaic(base / 'x-f212n-merged_i2d.fits')
    _write_mosaic(base / 'x-f212n-merged_resbgsub_m7_daophot_basic_mergedcat_residual_i2d.fits')
    _write_mosaic(base / 'x-f212n-merged_resbgsub_m7_daophot_basic_mergedcat_model_i2d.fits')
    assert len(fo.footprint_polys(tmp_path)) == 1


def test_a_broken_wcs_does_not_shrink_every_other_field(tmp_path):
    """A CDELT typo parses as a valid TAN and yields a ~190 deg footprint;
    `_projection` mins/maxes over every corner, so one such polygon rescales the
    map until the real fields are sub-pixel."""
    fo = _fo()
    good, bad = tmp_path / 'good', tmp_path / 'bad'
    _write_mosaic(good / 'images' / 'F212N' / 'a_i2d.fits')
    _write_mosaic(bad / 'images' / 'F212N' / 'b_i2d.fits', cdelt=10.0)
    assert fo.footprint_polys(bad) == []          # dropped, with a printed reason
    geoms = fo.collect([('good', good, 'good.html'), ('bad', bad, 'bad.html')])
    assert [g['field'] for g in geoms] == ['good']
    _, _, (width, height) = fo._projection(
        [dict(g, polys=fo.to_galactic(g['polys'])[0]) for g in geoms], 'galactic')
    assert width > 100 and height > 10            # the good field still has area


def test_usable_poly_rejects_what_would_break_the_build():
    """math.ceil(nan) in the graticule raises and nothing above main() catches
    it, so one non-finite corner would cost the whole index.html."""
    fo = _fo()
    ok = [(266.40, -28.94), (266.41, -28.94), (266.41, -28.93), (266.40, -28.93)]
    assert fo.usable_poly(ok) is True
    assert fo.usable_poly([(float('nan'), -28.94)] + ok[1:]) is False
    assert fo.usable_poly([(float('inf'), -28.94)] + ok[1:]) is False
    assert fo.usable_poly([(0.0, -80.0), (190.0, -80.0),
                           (190.0, 80.0), (0.0, 80.0)]) is False
    # and the section survives the degenerate single-footprint case
    assert '<svg' in fo.section([{'field': 'x', 'href': 'x.html', 'polys': [ok]}])


def test_longitude_runs_right_to_left():
    """Galactic maps put increasing l to the LEFT; a mirrored map is wrong and
    looks entirely plausible."""
    fo = _fo()
    geoms = [dict(g, polys=fo.to_galactic(g['polys'])[0])
             for g in (_geom('left', 0.5, 0.0), _geom('right', -0.5, 0.0))]
    project, _, _ = fo._projection(geoms, 'galactic')
    x_high_l, _ = project(0.5, 0.0)
    x_low_l, _ = project(-0.5, 0.0)
    assert x_high_l < x_low_l


def test_projection_compresses_longitude_by_cos_lat():
    """Tested AT HIGH LATITUDE on purpose: at the CMZ's |b| < 0.2 deg,
    cos(lat) ~ 1, so dropping the term entirely changes nothing measurable and
    an equal-scale assertion there passes either way."""
    fo = _fo()
    geoms = [{'field': 'a', 'href': 'a.html',
              'polys': [[(0.0, 59.9), (0.4, 59.9), (0.4, 60.1), (0.0, 60.1)]]}]
    project, _, _ = fo._projection(geoms, 'galactic')
    dx = abs(project(0.0, 60.0)[0] - project(0.1, 60.0)[0])
    dy = abs(project(0.0, 60.0)[1] - project(0.0, 60.1)[1])
    # a degree of longitude at b = 60 subtends cos(60) = 0.5 of a degree of arc
    assert abs((dx / 0.1) / (dy / 0.1) - math.cos(math.radians(60.0))) < 0.02


def test_aladin_payload_carries_icrs_not_galactic():
    """Aladin works in ICRS; handing it the Galactic polygons puts every
    footprint tens of degrees from where the HiPS shows the field."""
    import json as _json
    import re as _re
    fo = _fo()
    geom = _geom('brick', 0.2, 0.0)
    out = fo.section([geom])
    payload = _json.loads(_re.search(
        r'<script id=ov-data type="application/json">(.*?)</script>', out, _re.S).group(1))
    assert payload['fields'][0]['polys'] == [[list(pt) for pt in geom['polys'][0]]]
    assert payload['fields'][0]['polys'][0][0][0] > 200            # an RA, not an l


def test_a_field_name_cannot_break_out_of_the_json_payload():
    fo = _fo()
    out = fo.section([{'field': '</script><img src=x onerror=alert(1)>',
                       'href': 'x.html',
                       'polys': [_geom('x', 0.2, 0.0)['polys'][0]]}])
    assert '</script><img' not in out
    assert '\\u003c/script' in out or '\\u003cscript' in out
    # exactly the two script elements the panel emits, both properly closed
    assert out.count('<script') == 2 and out.count('</script>') == 2


def test_aladin_failure_removes_the_overlay_it_added():
    """`.ov-aladin` is position:absolute;inset:0 over the map. Left behind after
    a failure it covers every field link while the status says the map is fine."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    assert 'function teardown()' in out
    # fail() must tear down; and the host must not be created before the loader
    # can catch a throw from A.init
    fail_body = out.split('function fail(msg) {')[1].split('}')[0]
    assert 'teardown();' in fail_body
    assert 'Promise.resolve(A && A.init)' in out


def test_survey_switcher_is_wired_to_every_listed_survey():
    """SURVEYS was serialised into the page with only entry 0 ever read."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    assert 'data.surveys.forEach' in out and 'setImageSurvey' in out
    for name, _ in fo.SURVEYS:
        assert name in out


def test_aladin_source_is_pinned():
    """`latest` lets a third party change the API under a published page."""
    fo = _fo()
    assert '/latest/' not in fo.ALADIN_JS


def test_emitted_javascript_parses(tmp_path):
    """The JS is built by an f-string with doubled braces and is only ever
    asserted as substrings, so a syntax error in the template would ship a page
    whose interactive panel silently does nothing.  Parse it."""
    import re
    import shutil as _shutil
    import subprocess
    node = _shutil.which('node') or \
        '/blue/adamginsburg/adamginsburg/miniconda3/envs/python313/bin/node'
    if not os.path.isfile(node):
        pytest.skip('node not available to parse the emitted script')
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0), _geom('sgrc', -0.5, -0.1)])
    script = re.search(r'<script>\n(.*?)\n</script>', out, re.S).group(1)
    path = tmp_path / 'emitted.js'
    path.write_text(script)
    proc = subprocess.run([node, '--check', str(path)],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr


def test_success_is_not_reported_until_the_layer_is_visible():
    """setOverlayImageLayer returns the layer object, not a promise: a HiPS that
    never resolves does not throw, so writing 'background: X' on the next line
    claims a background that never arrived -- the reported symptom exactly."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    body = out.split("b.addEventListener('click'")[1]
    setter = body.index('setBaseImageLayer')
    success = body.index("'background: '")
    assert body.index('function poll()') < success, \
        'success must be reported from the poll, not straight after the setter'
    assert setter < body.index('currentLayerId()')
    assert 'getBaseImageLayer' in out          # verified against what is displayed
    assert 'switchSeq' in out                  # a later click supersedes an older poll


def test_verification_is_gated_on_the_getter_being_available():
    """The SETTER is feature-detected, so an Aladin without `getBaseImageLayer`
    is explicitly anticipated. Polling there would return null forever and roll
    every switch back after 8 s -- reporting failure on a background that loaded
    fine, the same lie pointing the other way."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    assert "typeof aladin.getBaseImageLayer === 'function'" in out
    assert 'cannot confirm it loaded' in out
    # and the id comparison tolerates protocol / trailing-slash differences
    assert 'function normaliseId' in out
# ---- one preview per pointing, and every band in some preview ----
def _pp():
    return _load('preview_plan', os.path.join(_REL, 'preview_plan.py'))


def _stage_filters(root, layout):
    """layout: {subdir or '': [FILTER, ...]} under <root>/images/."""
    for sub, filters in layout.items():
        for filt in filters:
            d = os.path.join(root, 'images', sub, filt) if sub else \
                os.path.join(root, 'images', filt)
            os.makedirs(d, exist_ok=True)
            open(os.path.join(d, f'x-{filt.lower()}-merged_i2d.fits'), 'w').close()


def test_every_staged_band_appears_in_some_preview(tmp_path):
    """sgrb2 ships 14 bands; one RGB shows three and silently drops eleven."""
    pp = _pp()
    bands = ['F150W', 'F182M', 'F187N', 'F210M', 'F212N', 'F300M', 'F360M',
             'F405N', 'F410M', 'F466N', 'F480M']
    _stage_filters(str(tmp_path), {'': bands, 'MIRI': ['F770W', 'F1280W', 'F2550W']})
    specs = pp.plan(tmp_path)
    covered = {f for s in specs for f in s['filters']}
    assert covered == set(bands) | {'F770W', 'F1280W', 'F2550W'}
    assert len(specs) == 5
    assert all(2 <= len(s['filters']) <= 3 for s in specs)


def test_miri_is_pooled_not_treated_as_a_separate_pointing(tmp_path):
    """MIRI is the same sky at a longer wavelength.  Left as its own group,
    brick's single F2550W would be a group of one and never get an image."""
    pp = _pp()
    _stage_filters(str(tmp_path), {'': ['F405N', 'F444W', 'F466N'],
                                   'MIRI': ['F2550W']})
    specs = pp.plan(tmp_path)
    assert all(s['pointing'] is None for s in specs)
    assert 'F2550W' in {f for s in specs for f in s['filters']}
    assert any('MIRI' in s['subdirs'] for s in specs)


def test_each_pointing_gets_its_own_preview(tmp_path):
    """gc2211 is four separate pointings; one image can only show one of them."""
    pp = _pp()
    _stage_filters(str(tmp_path), {'o023': ['F200W', 'F277W'],
                                   'o028': ['F150W', 'F277W'],
                                   'o046': ['F200W', 'F277W']})
    specs = pp.plan(tmp_path)
    assert sorted(s['pointing'] for s in specs) == ['o023', 'o028', 'o046']
    # two bands -> the existing R/(G=mean)/B, only expanded spatially
    assert all(len(s['filters']) == 2 for s in specs)


def test_plan_assigns_the_reddest_band_to_red(tmp_path):
    """The name said reddest-first while the assertion exercised chunk_filters,
    which sorts BLUEST-first -- so inverting the sort inside plan(), the channel
    assignment this whole change is about, passed the suite untouched."""
    pp = _pp()
    _stage_filters(str(tmp_path), {'': ['F115W', 'F212N', 'F405N', 'F444W']})
    for spec in pp.plan(tmp_path):
        waves = [pp.wavelength_um(f) for f in spec['filters']]
        assert waves == sorted(waves, reverse=True), spec['filters']
    spec = {'pointing': None, 'filters': ['F444W', 'F410M', 'F405N'], 'subdirs': []}
    assert pp.describe(spec) == 'F444W/F410M/F405N'


def test_a_trailing_singleton_borrows_instead_of_being_dropped():
    """3+3+1 would leave the last band in a chunk that cannot make an image."""
    pp = _pp()
    seven = ['F115W', 'F150W', 'F182M', 'F212N', 'F300M', 'F405N', 'F444W']
    chunks = pp.chunk_filters(seven)
    assert [len(c) for c in chunks] == [3, 2, 2]
    assert sorted(f for c in chunks for f in c) == sorted(seven)


def test_four_bands_make_two_three_band_views_not_two_two_band_ones():
    """Exact cover turns 4 bands into 2+2, and a two-band view has no measured
    green -- make_preview_rgb synthesises it as the mean of red and blue.  So a
    4-band field got two images and not one real colour composite between them.
    cloudef_controlfield (F162M/F210M/F360M/F480M) and m92 are the two staged
    fields at this length."""
    pp = _pp()
    chunks = pp.chunk_filters(['F162M', 'F210M', 'F360M', 'F480M'])
    assert [len(c) for c in chunks] == [3, 3]
    assert chunks == [['F162M', 'F210M', 'F360M'],
                      ['F210M', 'F360M', 'F480M']]
    # every band still appears somewhere
    assert set(f for c in chunks for f in c) == {'F162M', 'F210M', 'F360M', 'F480M'}


def test_only_the_size_plus_one_length_overlaps():
    """The overlap is a targeted exception, not a new rule: from 5 bands on the
    plain split already yields a full 3-band chunk, so exact cover stands and 7
    must still be 3+2+2 (pinned above)."""
    pp = _pp()
    five = pp.chunk_filters(['F115W', 'F150W', 'F182M', 'F212N', 'F300M'])
    assert [len(c) for c in five] == [3, 2]
    flat = [f for c in five for f in c]
    assert len(flat) == len(set(flat)) == 5, 'no band may repeat at length 5'
    six = pp.chunk_filters(['F115W', 'F150W', 'F182M', 'F212N', 'F300M', 'F405N'])
    flat6 = [f for c in six for f in c]
    assert len(flat6) == len(set(flat6)) == 6


def test_four_band_plan_still_puts_the_reddest_band_in_red(tmp_path):
    """plan() reverses chunk_filters' bluest-first order; the overlapping
    windows have to survive that the same way the disjoint ones do."""
    pp = _pp()
    _stage_filters(str(tmp_path), {'': ['F162M', 'F210M', 'F360M', 'F480M']})
    specs = pp.plan(tmp_path)
    assert len(specs) == 2
    assert all(len(s['filters']) == 3 for s in specs)
    for spec in specs:
        waves = [pp.wavelength_um(f) for f in spec['filters']]
        assert waves == sorted(waves, reverse=True), spec['filters']
    assert {tuple(s['filters']) for s in specs} == {
        ('F360M', 'F210M', 'F162M'), ('F480M', 'F360M', 'F210M')}


def test_field_page_shows_every_preview(tmp_path):
    mw = _make_webpage()
    manifest = {'version': 'v1', 'built': '2026-08-05T00:00:00Z', 'files': [],
                'globus_https_base': 'https://example.invalid',
                'globus_collection_id': '0', 'release_path': '/r'}
    page = mw.render_field_page(
        'brick', manifest, 'assets/brick.jpg', None, preview_version='v1',
        previews=[('assets/brick_rgb_f187n_f182m_f115w.jpg', 'brick_rgb_f187n_f182m_f115w'),
                  ('assets/brick_rgb_f2550w_mean_f466n.jpg', 'brick_rgb_f2550w_mean_f466n')])
    assert page.count('class=preview ') == 2
    assert 'R=F187N, G=F182M, B=F115W' in page
    assert 'R=F2550W, G=mean(F2550W,F466N), B=F466N' in page


def test_single_preview_field_page_is_unchanged(tmp_path):
    mw = _make_webpage()
    manifest = {'version': 'v1', 'built': '2026-08-05T00:00:00Z', 'files': [],
                'globus_https_base': 'https://example.invalid',
                'globus_collection_id': '0', 'release_path': '/r'}
    page = mw.render_field_page('sgra', manifest, 'assets/sgra.jpg',
                                ['F405N', 'MEAN', 'F212N'], preview_version='v1',
                                previews=[('assets/sgra.jpg', 'sgra_rgb_f405n_mean_f212n')])
    assert 'class=previews' not in page
    assert 'RGB preview - R=F405N, G=mean(F405N,F212N), B=F212N' in page


def test_auto_supersedes_previews_left_over_from_an_older_plan(tmp_path):
    """Re-running --auto after the plan changes must not leave both sets on the
    page: wd1 ended up with seven files for a four-preview plan."""
    mpr = _load('make_preview_rgb', os.path.join(_REL, 'make_preview_rgb.py'))
    import pathlib
    d = pathlib.Path(tmp_path)
    for stem in ('wd1_rgb_f164n_f150w_f115w',      # in plan
                 'wd1_rgb_f187n_f150w_f115w'):     # left over
        (d / f'{stem}.jpg').touch()
        (d / f'{stem}.png').touch()
    moved = mpr.supersede_unplanned(d, {'wd1_rgb_f164n_f150w_f115w'})
    assert sorted(moved) == ['wd1_rgb_f187n_f150w_f115w.jpg',
                             'wd1_rgb_f187n_f150w_f115w.png']
    assert (d / 'wd1_rgb_f164n_f150w_f115w.jpg').is_file()      # kept
    # renamed, not deleted -- these live in a published tree
    assert (d / 'wd1_rgb_f187n_f150w_f115w.jpg.superseded').is_file()
    assert not (d / 'wd1_rgb_f187n_f150w_f115w.jpg').exists()


def test_planned_stems_match_what_main_writes():
    """The prune is only safe if it computes the SAME name the renderer does."""
    mpr = _load('make_preview_rgb', os.path.join(_REL, 'make_preview_rgb.py'))
    assert mpr.preview_stem('gc2211', 'o023', 'F277W', 'mean', 'F200W') == \
        'gc2211_o023_rgb_f277w_mean_f200w'
    assert mpr.preview_stem('brick', None, 'F444W', 'F410M', 'F405N') == \
        'brick_rgb_f444w_f410m_f405n'
    specs = [{'pointing': 'o023', 'filters': ['F277W', 'F200W'], 'subdirs': []},
             {'pointing': None, 'filters': ['F444W', 'F410M', 'F405N'], 'subdirs': []}]
    assert mpr.planned_stems('gc2211', specs) == {
        'gc2211_o023_rgb_f277w_mean_f200w', 'gc2211_rgb_f444w_f410m_f405n'}


def test_every_filter_dir_in_the_release_tree_has_a_derivable_wavelength():
    """The previous guard read `stage_release.FIELDS` -- but F164N and F250M are
    not declared there; they reach a page through the STAGED TREE, which is what
    plan() reads. Deleting them from the table left that guard green. Assert
    against the same source plan() uses."""
    pp = _pp()
    root = '/orange/adamginsburg/jwst/releases'
    if not os.path.isdir(root):
        pytest.skip('release tree not present')
    seen = set()
    for version in os.listdir(root):
        for dirpath, dirnames, _ in os.walk(os.path.join(root, version)):
            if os.path.basename(dirpath) != 'images':
                continue
            for sub in dirnames:
                if pp.FILTER_DIR_RE.match(sub):
                    seen.add(sub)
                else:
                    inner = os.path.join(dirpath, sub)
                    if os.path.isdir(inner):
                        seen.update(n for n in os.listdir(inner)
                                    if pp.FILTER_DIR_RE.match(n))
    assert seen, 'no staged filters found -- the walk is wrong, not the tree'
    for filt in sorted(seen):
        pp.wavelength_um(filt)          # raises on anything it cannot derive


def test_wavelength_is_derived_not_defaulted():
    pp = _pp()
    assert pp.wavelength_um('F164N') == 1.64      # was silently 99.0 -> into R
    assert pp.wavelength_um('F250M') == 2.50
    assert pp.wavelength_um('F2550W') == 25.50
    assert pp.wavelength_um('F150W2') == 1.50
    with pytest.raises(ValueError):
        pp.wavelength_um('NOTAFILTER')


def test_extra_subdirs_are_actually_searched(tmp_path):
    """Deleting the extra-subdir search from science_paths passed the suite:
    the MIRI test only checked that 'MIRI' appeared in spec['subdirs'], never
    that a filter living there can be found."""
    mpr = _load('make_preview_rgb', os.path.join(_REL, 'make_preview_rgb.py'))
    import pathlib
    d = tmp_path / 'images' / 'MIRI' / 'F2550W'
    d.mkdir(parents=True)
    (d / 'jw02221-o002_t001_miri_f2550w_i2d.fits').touch()
    found = mpr.science_paths(pathlib.Path(str(tmp_path)), 'F2550W', None, ['MIRI'])
    assert len(found) == 1 and found[0].endswith('f2550w_i2d.fits')
    with pytest.raises(FileNotFoundError):
        mpr.science_paths(pathlib.Path(str(tmp_path)), 'F2550W', None, [])


def test_a_one_band_group_is_skipped_not_fatal(tmp_path, capsys):
    """A singleton reached `--filters takes 2 or 3` inside the recursive main()
    and exited 2 -- killing the whole run mid-way and leaving a partial gallery
    under an 'every band appears' caption."""
    pp = _pp()
    _stage_filters(str(tmp_path), {'o023': ['F200W', 'F277W'],
                                   'MIRI': ['F2550W']})
    specs = pp.plan(tmp_path)
    assert [s['pointing'] for s in specs] == ['o023']
    assert 'cannot make a colour image' in capsys.readouterr().out


def test_a_quarantined_band_does_not_enter_the_plan(tmp_path):
    """A band whose mosaics were stale-tagged leaves the directory behind; on
    isdir alone it entered the plan and died at render time with
    FileNotFoundError -- after earlier previews had been written."""
    pp = _pp()
    _stage_filters(str(tmp_path), {'': ['F200W', 'F277W']})
    bad = tmp_path / 'images' / 'F405N'
    bad.mkdir(parents=True)
    (bad / 'x-f405n-merged_i2d_im0_badastrom.fits').touch()
    covered = {f for s in pp.plan(tmp_path) for f in s['filters']}
    assert covered == {'F200W', 'F277W'}


def test_aladin_must_prove_it_rendered():
    """Construction returning is not evidence the view works. Aladin can fail in
    its own async setup -- WebGL2 unavailable, where aladin.js throws a BARE
    STRING no try can catch -- leaving an opaque inset:0 host over the static
    map. That is a black rectangle where the map was: 'it's just not there'."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    assert 'awaitCanvas' in out
    assert "querySelector('canvas')" in out
    assert 'needs WebGL2' in out
    # the bare-string throw is captured globally, since nothing wraps it
    assert "window.addEventListener('error'" in out
    assert 'function describeError' in out
    # and the host is torn down so the static map comes back
    body = out.split('function awaitCanvas')[1]
    assert 'fail(' in body.split('READY_TRIES')[1][:600]


def test_a_one_pixel_fallback_canvas_is_not_accepted():
    """`canvas.width > 0` was satisfied by the 1-pixel canvas Aladin builds when
    it measures the container as zero -- so the panel reported success for a view
    0 px tall.  The canvas has to be laid out at a usable size."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    check = out.split('function awaitCanvas')[1].split('readyTries')[0]
    assert 'canvas.width > 0' not in check, 'a 1-pixel fallback would pass'
    assert 'MIN_CANVAS_PX' in check and 'getBoundingClientRect' in check, \
        'the LAID-OUT size is what matters, not the drawing-buffer attribute'
    assert 'rendered with no usable size' in out


def test_the_aladin_host_is_sized_inline_because_aladin_outranks_the_class():
    """aladin.js ships `.aladin-container{position:relative}` and puts that class
    on the host.  It loads after this page's <style>, equal specificity, so it
    WINS: `.ov-aladin{position:absolute}` is overridden, `inset:0` no longer
    sizes anything, and the div collapses to height 0 with no `height` rule
    visible anywhere.  Inline style is the only thing a later sheet cannot beat."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    build = out.split('function build()')[1].split('A.aladin(')[0]
    assert "host.style.position = 'absolute'" in build
    assert "host.style.height = '100%'" in build
    # ... which needs a definite height on the stage, or 100% is itself auto.
    # The VALUE moved from the static SVG's measured height to the viewport
    # (liveStageHeight) so the live map gets the display area; what this test
    # protects is that a definite PIXEL height is set here at all, before
    # Aladin measures the container.
    assert "stage.style.height = liveStageHeight() + 'px'" in build
    assert 'MIN_STAGE_PX' in fo.section([_geom('brick', 0.2, 0.0)])
    # and layout must be flushed before Aladin measures the container
    assert 'void host.offsetHeight;' in build
    assert build.index('stage.style.height') < build.index('void host.offsetHeight')
    # the pin is released on teardown, or a dead gap outlives the map
    assert "stage.style.height = '';" in out.split('function teardown')[1]


def _node():
    import shutil as _shutil
    node = _shutil.which('node') or \
        '/blue/adamginsburg/adamginsburg/miniconda3/envs/python313/bin/node'
    return node if os.path.isfile(node) else None


_DOM_HARNESS = r"""
// Minimal DOM: enough to run the panel's IIFE through one click and into
// build().  Asserting on the emitted SOURCE cannot tell whether the sizing
// actually reaches the element; running it can.
const fs = require('fs');
const emitted = fs.readFileSync(process.argv[2], 'utf8');
const payload = fs.readFileSync(process.argv[3], 'utf8');
function El(tag) {
  return {
    tagName: tag, style: {}, children: [], parentNode: null, className: '',
    textContent: '', innerHTML: '', hidden: false, disabled: false,
    _w: 0, _h: 0,
    appendChild(c) { c.parentNode = this; this.children.push(c); return c; },
    removeChild(c) {
      this.children = this.children.filter(x => x !== c); c.parentNode = null;
      return c;
    },
    querySelector(sel) { return this._q ? this._q(sel) : null; },
    getBoundingClientRect() { return {width: this._w, height: this._h}; },
    addEventListener() {}, setAttribute() {},
  };
}
const btn = El('button'), status = El('span'), stage = El('div');
const surveys = El('span'), dataEl = El('script'), head = El('head');
dataEl.textContent = payload;
const svg = El('svg'); svg._w = 1068; svg._h = 322;
// the stage is height:auto off the SVG's intrinsic ratio -- a real height
stage._w = 1068; stage._h = 322;
stage._q = (sel) => (sel === 'svg' ? svg : null);
const byId = {'ov-load': btn, 'ov-status': status, 'ov-stage': stage,
              'ov-surveys': surveys, 'ov-data': dataEl};
let clickHandler = null;
btn.addEventListener = (evt, fn) => { if (evt === 'click') clickHandler = fn; };
let injected = null;
head.appendChild = (el) => { injected = el; return el; };
globalThis.document = {
  head, getElementById: (id) => byId[id] || null,
  createElement: (tag) => El(tag),
};
globalThis.window = {addEventListener() {}, console: null, location: {}};
globalThis.setTimeout = () => 0;          // do not spin the 10 s canvas poll
globalThis.A = {
  init: Promise.resolve(),
  aladin(host) { globalThis.__host = host; return {}; },
  catalog: () => ({addSources() {}}), graphicOverlay: () => ({add() {}}),
  polygon: () => ({}), source: () => ({}), HiPS: (u) => u,
};
eval(emitted);
clickHandler();
injected.onload();
setImmediate(() => setImmediate(() => {
  const host = globalThis.__host;
  console.log(JSON.stringify({
    stageHeight: stage.style.height || null,
    hostPosition: (host && host.style.position) || null,
    hostHeight: (host && host.style.height) || null,
    hostWidth: (host && host.style.width) || null,
    attached: !!(host && host.parentNode === stage),
  }));
}));
"""


def test_running_the_panel_actually_sizes_the_aladin_host(tmp_path):
    """The bug shipped past every source-level assertion: the CSS said
    `position:absolute;inset:0` and looked right.  Run the emitted script against
    a DOM and read the geometry off the element Aladin is handed."""
    import json
    import re
    import subprocess
    node = _node()
    if node is None:
        pytest.skip('node not available to run the emitted script')
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    script = re.search(r'<script>\n(.*?)\n</script>', out, re.S).group(1)
    payload = re.search(r'<script id=ov-data[^>]*>(.*?)</script>', out, re.S).group(1)
    (tmp_path / 'emitted.js').write_text(script)
    (tmp_path / 'payload.json').write_text(payload)
    (tmp_path / 'harness.js').write_text(_DOM_HARNESS)
    proc = subprocess.run(
        [node, str(tmp_path / 'harness.js'), str(tmp_path / 'emitted.js'),
         str(tmp_path / 'payload.json')], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    got = json.loads(proc.stdout.strip().splitlines()[-1])
    assert got['attached'], 'the host never reached the stage'
    assert got['hostPosition'] == 'absolute'
    assert got['hostHeight'] == '100%' and got['hostWidth'] == '100%'
    # the stage carries a definite pixel height for that 100% to resolve against
    assert got['stageHeight'] and got['stageHeight'].endswith('px')
    assert int(got['stageHeight'][:-2]) >= 240


def test_a_prior_page_error_is_not_blamed_on_aladin():
    """`lastGlobalError` is set by a window.onerror listener installed at load
    and was never cleared, so an unrelated page error -- another script's bug,
    an ad blocker, a failed analytics fetch -- occurring BEFORE the button was
    pressed got named on a PUBLIC page as the reason the interactive view
    failed.  Reviewer's reproduction:

        status: "The interactive view could not start in this browser (Cannot
                 read properties of null (reading 'appendChild') at
                 analytics.js:12). Aladin Lite needs WebGL2. ..."

    Source-level, and deliberately so: the DOM harness does not fire a page
    error before the click, and extending it is a bigger change than the
    one-line reset it would be checking.
    """
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    click = out.split("btn.addEventListener('click'")[1].split('script.src')[0]
    assert 'lastGlobalError = null' in click, \
        'the attempt must start from a clean error slate'


def test_the_promise_path_describes_its_error_like_the_others():
    """`describeError` is used in the synchronous catch and the global
    listener; the promise catch concatenated the raw value, which prints
    "Error: ..." for a real Error and "[object Object]" for anything without a
    useful toString."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    assert "'Aladin Lite failed to start (' + err +" not in out
    assert "'Aladin Lite failed to start (' + describeError(err)" in out


def test_a_silent_timeout_does_not_assert_webgl2():
    """No canvas AND no observed error is not evidence of a missing WebGL2 --
    a slow machine or a stalled fetch reads exactly the same.  The
    canvas-present branch already worded this carefully; this one did not."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    assert 'did not start within' in out
    tail = out.split('The interactive view did not start within')[1][:200]
    assert 'WebGL2' not in tail, tail
# ---- a superseded product must never be published ----
def _rf_fresh():
    return _load('release_freshness', os.path.join(_REL, 'release_freshness.py'))


def test_quarantined_source_is_detected(tmp_path):
    """The m2 checkpoint renames a mosaic it supersedes to *_im0_badastrom.fits.
    Cloud C shipped six such images for weeks, presented as evidence that the
    astrometry is sound."""
    rf = _rf_fresh()
    live = tmp_path / 'a-f212n-merged_i2d.fits'
    live.touch()
    assert rf.source_state(str(live)) == rf.LIVE
    gone = tmp_path / 'b-f182m-merged_i2d.fits'
    (tmp_path / 'b-f182m-merged_i2d_im0_badastrom.fits').touch()
    assert rf.source_state(str(gone)) == rf.QUARANTINED
    assert rf.source_state(str(tmp_path / 'never-existed_i2d.fits')) == rf.MISSING
    assert rf.source_state(None) == rf.MISSING


def test_there_is_no_single_SUPERSEDED_name_to_compare_against():
    """An alias pointing at one of the two states is worse than no alias.
    `SUPERSEDED` used to mean EITHER stale state; re-adding it pointed at
    QUARANTINED silently stopped every comparison matching the REBUILT case --
    the majority (54 of 114) -- and shipped the branch red, because the two
    regression tests pinning the overwrite fix compare against it.  Removing the
    name fails loudly at import instead of quietly changing what it matches."""
    rf = _rf_fresh()
    assert not hasattr(rf, 'SUPERSEDED'), \
        'use is_superseded() for "either", or the two states for "which"'
    assert rf.is_superseded(rf.QUARANTINED) and rf.is_superseded(rf.REBUILT)
    assert not rf.is_superseded(rf.LIVE) and not rf.is_superseded(rf.MISSING)


def test_a_quarantine_after_staging_condemns_the_staged_copy(tmp_path):
    """The decisive signal is the twin's TIME, not the size.

    A drizzled `i2d`'s byte length is fixed by the output grid, so a re-drizzle
    after a mas-level offsets correction writes a file of IDENTICAL length --
    the size comparison sees nothing.  39 staged mosaics whose sources were
    repudiated after staging read `live` with the twin sitting unread beside
    them (sha256-checked on a sample: recorded == staged, source != recorded,
    sizes equal).  brick v1.0 was staged 2026-07-07 and its twins are dated
    2026-07-08 and 2026-07-12.
    """
    import os as _os
    rf = _rf_fresh()
    staged_at = 1_000_000.0
    src = tmp_path / 'jw01182-o001_t001_nircam_f200w-merged_i2d.fits'
    twin = tmp_path / 'jw01182-o001_t001_nircam_f200w-merged_i2d_im0_badastrom.fits'
    src.write_bytes(b'\0' * 200)
    twin.write_bytes(b'\0' * 200)

    # twin created AFTER the release was staged -> the staged copy predates a
    # repudiation, even though the size still matches exactly
    _os.utime(twin, (staged_at + 500, staged_at + 500))
    assert rf.newest_quarantine_twin(str(src)) == staged_at + 500
    assert rf.source_state(str(src), recorded_size=200,
                           staged_at=staged_at) == rf.QUARANTINED, \
        'a same-size re-drizzle after a quarantine was published as live'

    # twin OLDER than staging: the field was corrected and re-staged, which is
    # what the quarantine existed to produce
    _os.utime(twin, (staged_at - 500, staged_at - 500))
    assert rf.source_state(str(src), recorded_size=200,
                           staged_at=staged_at) == rf.LIVE
    # ... and if the source has since changed, that is a plain rebuild, NOT an
    # astrometry repudiation -- the page must not name a cause it cannot see
    assert rf.source_state(str(src), recorded_size=100,
                           staged_at=staged_at) == rf.REBUILT

    # a missing source with a twin is quarantined whatever the times say
    src.unlink()
    assert rf.source_state(str(src), recorded_size=200,
                           staged_at=staged_at) == rf.QUARANTINED


def test_audit_manifest_reads_the_release_build_time(tmp_path):
    """`source_state` cannot compare against staging time unless the caller
    passes it, and only `audit_manifest` knows it."""
    import os as _os
    rf = _rf_fresh()
    src = tmp_path / 'a_i2d.fits'
    twin = tmp_path / 'a_i2d_im0_badastrom.fits'
    src.write_bytes(b'\0' * 64)
    twin.write_bytes(b'\0' * 64)
    built = '2026-07-07T00:00:00Z'
    after = rf._staged_at({'built': built}) + 86400
    _os.utime(twin, (after, after))
    manifest = {'built': built, 'files': [
        {'category': 'image', 'dest': 'd', 'src': str(src), 'size_bytes': 64}]}
    assert rf.audit_manifest(manifest) == {'d': rf.QUARANTINED}
    # with no build time recorded the comparison is impossible, and an
    # unusable timestamp must not be read as a repudiation
    assert rf.audit_manifest({'files': manifest['files']}) == {'d': rf.LIVE}
    assert rf._staged_at({'built': 'not-a-date'}) is None


def test_a_rebuild_in_place_is_not_reported_as_a_quarantine(tmp_path):
    """Both states stop publication, but only one is knowable.  A renamed source
    is the pipeline repudiating the file; a size mismatch is a re-run, a
    re-chunk or a new stage, and nothing in a `stat` says which.  Collapsing
    them put "the m2 checkpoint quarantined this" on 23 of brick's 31 frozen
    v1.0 images, where no such thing had happened."""
    rf = _rf_fresh()
    rebuilt = tmp_path / 'c-f405n-merged_i2d.fits'
    rebuilt.write_bytes(b'12345')
    assert rf.source_state(str(rebuilt), recorded_size=5) == rf.LIVE
    assert rf.source_state(str(rebuilt), recorded_size=4096) == rf.REBUILT
    assert rf.REBUILT != rf.QUARANTINED

    quarantined = tmp_path / 'd-f405n-merged_i2d.fits'
    (tmp_path / 'd-f405n-merged_i2d_im0_badastrom.fits').touch()
    assert rf.source_state(str(quarantined), recorded_size=4096) == rf.QUARANTINED

    # both are withheld, and the reason travels with each one
    manifest = {'files': [
        {'category': 'image', 'dest': 'r', 'src': str(rebuilt), 'size_bytes': 4096},
        {'category': 'image', 'dest': 'q', 'src': str(quarantined), 'size_bytes': 4096},
    ]}
    assert rf.superseded_files(manifest) == ['q', 'r']
    assert rf.superseded_reasons(manifest) == {'r': rf.REBUILT,
                                               'q': rf.QUARANTINED}


def test_superseded_files_reads_the_manifest(tmp_path):
    rf = _rf_fresh()
    (tmp_path / 'x_i2d.fits').touch()
    (tmp_path / 'y_i2d_im0_badastrom.fits').touch()
    manifest = {'files': [
        {'category': 'image', 'dest': 'images/F212N/x.fits',
         'src': str(tmp_path / 'x_i2d.fits')},
        {'category': 'image', 'dest': 'images/F182M/y.fits',
         'src': str(tmp_path / 'y_i2d.fits')},
        {'category': 'catalog', 'dest': 'catalogs/c.fits',
         'src': str(tmp_path / 'gone.fits')},
    ]}
    assert rf.superseded_files(manifest) == ['images/F182M/y.fits']


def test_page_withholds_a_superseded_image_and_says_so():
    mw = _make_webpage()
    manifest = {'version': 'v1', 'built': '2026-08-05T00:00:00Z',
                'globus_https_base': 'https://example.invalid',
                'globus_collection_id': '0', 'release_path': '/r',
                'files': [
                    {'category': 'image', 'kind': 'science', 'filter': 'F212N',
                     'iteration': None, 'observation': None,
                     'dest': 'images/F212N/good.fits', 'url': 'u1', 'size_bytes': 1},
                    {'category': 'image', 'kind': 'science', 'filter': 'F182M',
                     'iteration': None, 'observation': None,
                     'dest': 'images/F182M/bad.fits', 'url': 'u2', 'size_bytes': 1},
                ]}
    rf = _load('release_freshness', os.path.join(_REL, 'release_freshness.py'))
    page = mw.render_field_page(
        'cloudc', manifest, None, superseded=['images/F182M/bad.fits'],
        reasons={'images/F182M/bad.fits': rf.QUARANTINED})
    assert 'withheld as bad astrometry' in page
    assert 'F182M' in page.split('withheld')[1][:500]     # named in the notice
    assert 'u2' not in page                               # no download offered
    assert 'u1' in page                                   # the current one stays


def test_the_notice_only_blames_the_astrometry_checkpoint_where_it_acted():
    """The notice used to assert -- for every withheld image -- that the m2
    checkpoint quarantined the mosaic.  That is knowable only for a RENAMED
    source; a rebuild in place is one `stat` disagreeing with a recorded size,
    and it is the majority (52 of 116).  Under the old wording, 23 of brick's
    31 frozen v1.0 images carried a quarantine that never happened."""
    mw = _make_webpage()
    rf = _load('release_freshness', os.path.join(_REL, 'release_freshness.py'))

    def _page(state):
        manifest = {'version': 'v1', 'built': '2026-08-05T00:00:00Z',
                    'globus_https_base': 'https://example.invalid',
                    'globus_collection_id': '0', 'release_path': '/r',
                    'files': [{'category': 'image', 'kind': 'science',
                               'filter': 'F182M', 'iteration': None,
                               'observation': None, 'dest': 'images/F182M/b.fits',
                               'url': 'u', 'size_bytes': 1}]}
        return mw.render_field_page('brick', manifest, None,
                                    superseded=['images/F182M/b.fits'],
                                    reasons={'images/F182M/b.fits': state})

    quarantined = _page(rf.QUARANTINED)
    assert 'astrometry checkpoint' in quarantined
    assert 'bad astrometry' in quarantined

    rebuilt = _page(rf.REBUILT)
    assert 'astrometry checkpoint' not in rebuilt, \
        'a rebuild in place is not evidence the checkpoint acted'
    assert 'quarantin' not in rebuilt.lower()
    assert 'rebuilt or replaced' in rebuilt
    assert 'no claim is made about their astrometry' in rebuilt

    # a caller that supplies no reason gets the sentence that asserts less
    unknown = mw.render_field_page(
        'brick', {'version': 'v1', 'built': '2026-08-05T00:00:00Z',
                  'globus_https_base': 'https://example.invalid',
                  'globus_collection_id': '0', 'release_path': '/r',
                  'files': [{'category': 'image', 'kind': 'science',
                             'filter': 'F182M', 'iteration': None,
                             'observation': None, 'dest': 'd', 'url': 'u',
                             'size_bytes': 1}]},
        None, superseded=['d'])
    assert 'astrometry checkpoint' not in unknown


def test_a_preview_built_from_a_withheld_band_is_not_shown():
    """Withholding the download row and leaving the picture up publishes the bad
    astrometry anyway -- the preview is what a reader actually looks at."""
    mw = _make_webpage()
    manifest = {'version': 'v1', 'built': '2026-08-05T00:00:00Z',
                'globus_https_base': 'https://example.invalid',
                'globus_collection_id': '0', 'release_path': '/r',
                'files': [{'category': 'image', 'kind': 'science', 'filter': 'F182M',
                           'iteration': None, 'observation': None,
                           'dest': 'images/F182M/bad.fits', 'url': 'u',
                           'size_bytes': 1}]}
    page = mw.render_field_page(
        'cloudc', manifest, 'assets/cloudc.jpg',
        previews=[('assets/cloudc_rgb_f212n_f187n_f182m.jpg',
                   'cloudc_rgb_f212n_f187n_f182m')],
        superseded=['images/F182M/bad.fits'])
    assert 'cloudc_rgb_f212n_f187n_f182m' not in page
    assert 'class=preview ' not in page


def _gc2211_manifest():
    """gc2211: two observations, both shipping F200W and F277W."""
    files = []
    for obs in ('o023', 'o050'):
        for band in ('F200W', 'F277W'):
            files.append({'category': 'image', 'kind': 'science', 'filter': band,
                          'iteration': None, 'observation': obs,
                          'dest': f'images/{obs}/{band}/m.fits',
                          'url': f'u-{obs}-{band}', 'size_bytes': 1})
    return {'version': 'v1', 'built': '2026-08-05T00:00:00Z',
            'globus_https_base': 'https://example.invalid',
            'globus_collection_id': '0', 'release_path': '/r', 'files': files}


def test_previews_are_withheld_by_observation_not_by_band():
    """gc2211's five observations all ship F200W/F277W, so a band-keyed rule
    drops EVERY preview when one observation is superseded -- including ones
    rendered entirely from o023's live mosaics -- while the same page still
    offers o023's F200W and F277W for download.  The manifest carries
    `observation` and the stems carry the obs token; both were ignored."""
    mw = _make_webpage()
    previews = [('a/gc2211_o023_rgb_f277w_mean_f200w.jpg',
                 'gc2211_o023_rgb_f277w_mean_f200w'),
                ('a/gc2211_o050_rgb_f277w_mean_f200w.jpg',
                 'gc2211_o050_rgb_f277w_mean_f200w')]
    page = mw.render_field_page(
        'gc2211', _gc2211_manifest(), 'assets/gc2211.jpg', previews=previews,
        superseded=['images/o050/F200W/m.fits', 'images/o050/F277W/m.fits'])
    assert 'gc2211_o023_rgb_f277w_mean_f200w' in page, \
        "the live pointing's preview was dropped for a sibling's supersession"
    assert 'gc2211_o050_rgb_f277w_mean_f200w' not in page
    # and the downloads agree with the pictures, which is what broke before
    assert 'u-o023-F200W' in page and 'u-o050-F200W' not in page

    # With the withheld render FIRST, the headline image must move to the
    # survivor: `assets/<field>.jpg` is a byte copy of previews[0], so dropping
    # it from the gallery alone leaves it as the page's main picture.
    page = mw.render_field_page(
        'gc2211', _gc2211_manifest(), 'assets/gc2211.jpg',
        previews=list(reversed(previews)),
        superseded=['images/o050/F200W/m.fits', 'images/o050/F277W/m.fits'])
    assert 'gc2211_o050_rgb_f277w_mean_f200w' not in page
    assert 'gc2211_o023_rgb_f277w_mean_f200w' in page
    assert 'assets/gc2211.jpg' not in page, \
        'the headline image is still the copy of the withheld render'


def test_an_off_convention_preview_stem_fails_closed():
    """`stem.partition("_rgb_")[2]` is '' for a stem without `_rgb_`, so the
    band intersection was empty and the preview was SHOWN.  The picture is what
    a reader looks at; one that cannot be tied to anything must not survive a
    withholding round."""
    mw = _make_webpage()
    manifest = {'version': 'v1', 'built': '2026-08-05T00:00:00Z',
                'globus_https_base': 'https://example.invalid',
                'globus_collection_id': '0', 'release_path': '/r',
                'files': [{'category': 'image', 'kind': 'science', 'filter': 'F182M',
                           'iteration': None, 'observation': None,
                           'dest': 'images/F182M/bad.fits', 'url': 'u',
                           'size_bytes': 1}]}
    page = mw.render_field_page(
        'cloudc', manifest, 'assets/cloudc.jpg',
        previews=[('assets/cloudc_pretty.jpg', 'cloudc_pretty')],
        superseded=['images/F182M/bad.fits'])
    assert 'cloudc_pretty' not in page
    # ... but with nothing withheld it is published as before
    page = mw.render_field_page(
        'cloudc', manifest, 'assets/cloudc.jpg',
        previews=[('assets/cloudc_pretty.jpg', 'cloudc_pretty')])
    assert 'cloudc_pretty' in page


# ---- the curated (beautified) images ----
def _ci():
    return _load('curated_images', os.path.join(_REL, 'curated_images.py'))


def _require_curated():
    """Skip when the curated renders are not on this machine.

    These six tests read the REAL registry -- that is the point of them: a
    fixture could not have caught a CDMatrix render being dropped or a
    label-shaped pointing publishing unconditionally.  But the renders live
    outside the repo, so on CI (and any checkout without
    /blue/.../avm_images) they fail for want of data rather than for a defect.
    """
    ci = _ci()
    if not os.path.isdir(ci.AVM):
        pytest.skip(f'curated renders not present ({ci.AVM})')
    return ci


def test_every_curated_image_in_the_registry_exists():
    """The registry mirrors avm_images/rebuild_jwst_cmz_hips.py. A rename there
    silently drops the picture from the page, so name the missing file."""
    ci = _require_curated()
    missing = {f: ci.missing(f) for f in ci.CURATED if ci.missing(f)}
    assert not missing, f"curated images listed but absent: {missing}"


def test_bricks_two_programs_are_never_combined():
    """1182 (wide) and 2221 (narrow) do not cover the same sky; crossing them
    makes an ugly footprint, which is why the curated renders keep them apart."""
    ci = _require_curated()
    labels = [e['label'] for e in ci.for_field('brick')]
    assert any('1182' in l for l in labels) and any('2221' in l for l in labels)
    assert not any('1182' in l and '2221' in l for l in labels)


def test_cloudc_miri_is_two_separate_images():
    """F2550W (prog 2221) and F770W (prog 2526) are different pointings.
    Reprojecting one onto the other's grid crops it to a corner."""
    ci = _require_curated()
    miri = [e for e in ci.for_field('cloudc') if e.get('instrument') == 'MIRI']
    assert len(miri) == 2
    assert {e['pointing'] for e in miri} == {'MIRI F770W', 'MIRI F2550W'}


def test_gc2211_has_an_image_per_pointing():
    ci = _require_curated()
    assert sorted(e['pointing'] for e in ci.for_field('gc2211')) == \
        ['o023', 'o028', 'o046', 'o049', 'o050']


def test_curated_images_survive_the_superseded_withholding():
    """Curated renders are independent products. Withholding a staged mosaic
    must not blank them -- that is what left cloudc with no image at all."""
    mw = _make_webpage()
    manifest = {'version': 'v1', 'built': '2026-08-05T00:00:00Z',
                'globus_https_base': 'https://example.invalid',
                'globus_collection_id': '0', 'release_path': '/r',
                'files': [{'category': 'image', 'kind': 'science', 'filter': 'F182M',
                           'iteration': None, 'observation': None,
                           'dest': 'images/F182M/bad.fits', 'url': 'u',
                           'size_bytes': 1}]}
    page = mw.render_field_page(
        'cloudc', manifest, None, superseded=['images/F182M/bad.fits'],
        curated=[('assets/curated_x.jpg', 'R=F466N, B=F405N')])
    # the staged mosaic is still withheld -- with no reason supplied, under the
    # sentence that asserts no cause
    assert 'withheld as superseded' in page
    assert 'assets/curated_x.jpg' in page       # ...and the curated render survives
    assert 'R=F466N, B=F405N' in page


import inspect as _inspect


def _mw():
    import importlib.util
    import pathlib
    spec = importlib.util.spec_from_file_location(
        "make_webpage",
        pathlib.Path(__file__).resolve().parents[3] / "scripts" / "release"
        / "make_webpage.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_a_curated_render_is_withheld_by_OBSERVATION_not_band():
    """BEHAVIOURAL.  The first version of this read the enclosing source, so
    `if pointing in withheld_obs:` could be replaced with `if False:` and the
    suite stayed green -- republishing gc2211 o050, the render whose source was
    quarantined a day after it was made, as the field's primary image.

    gc2211 is five observations in one field and all five share F200W/F277W,
    so a band-level test cannot express "o050 is repudiated, o049 is fine" --
    it withholds o049, the ONE region whose astrometry is good (~50 mas,
    against o050's 5.6").
    """
    mw = _make_webpage()
    o050 = {"pointing": "o050", "label": "R=F277W, G=mean, B=F200W",
            "stem": "GC2211_o050_RGB_277-mean-200_asinh"}
    o049 = {"pointing": "o049", "label": "R=F277W, G=mean, B=F200W",
            "stem": "GC2211_o049_RGB_277-mean-200_asinh"}
    withheld_obs = {"o050"}
    withheld_bands = {"F200W", "F277W"}          # both, as on the real field
    why = mw.curated_withheld_reason(o050, withheld_obs, withheld_bands)
    assert why and "o050" in why, why
    # ... and the good observation is NOT withheld, though it shares both bands
    assert mw.curated_withheld_reason(o049, withheld_obs, withheld_bands) is None


_AVM_XMP = """<?xpacket begin="" id="W5M0MpCehiHzreSzNTczkc9d"?>
<x:xmpmeta xmlns:avm="http://www.communicatingastronomy.org/avm/1.0/" xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:x="adobe:ns:meta/">
<rdf:RDF><rdf:Description>
<avm:Spatial.CoordinateFrame>ICRS</avm:Spatial.CoordinateFrame>
<avm:Spatial.ReferenceValue><rdf:Bag><rdf:li>266.5381893801516071</rdf:li><rdf:li>-28.7022742932987924</rdf:li></rdf:Bag></avm:Spatial.ReferenceValue>
<avm:Spatial.ReferenceDimension><rdf:Bag><rdf:li>1000.0000000000000000</rdf:li><rdf:li>500.0000000000000000</rdf:li></rdf:Bag></avm:Spatial.ReferenceDimension>
<avm:Spatial.ReferencePixel><rdf:Bag><rdf:li>500.0000000000000000</rdf:li><rdf:li>250.0000000000000000</rdf:li></rdf:Bag></avm:Spatial.ReferencePixel>
<avm:Spatial.Scale><rdf:Bag><rdf:li>0.0000100000000000</rdf:li><rdf:li>-0.0000100000000000</rdf:li></rdf:Bag></avm:Spatial.Scale>
<avm:Spatial.Rotation>89.0000000000000000</avm:Spatial.Rotation>
<avm:Spatial.FITSheader>CRPIX1  = 500.0 / original grid</avm:Spatial.FITSheader>
</rdf:Description></rdf:RDF></x:xmpmeta>"""


def _png_with_avm(path, size):
    """A PNG carrying AVM the way the real renders do -- an `XML:com.adobe.xmp`
    iTXt chunk.  `Image.save(..., xmp=)` is silently ignored by PIL's PNG
    writer (it only works for JPEG), so a fixture built that way would test
    nothing."""
    from PIL import Image, PngImagePlugin
    info = PngImagePlugin.PngInfo()
    info.add_itxt('XML:com.adobe.xmp', _AVM_XMP)
    Image.new('RGBA', size, (9, 9, 9, 255)).save(path, pnginfo=info)
    return path


def _avm_values_or_none(xmp, field):
    import re as _re
    if isinstance(xmp, bytes):
        xmp = xmp.decode('utf8', 'replace')
    block = _re.search(r'<avm:' + field + r'>(.*?)</avm:' + field + r'>', xmp, _re.S)
    if not block:
        return None
    return [float(v) for v in _re.findall(r'<rdf:li>(.*?)</rdf:li>', block.group(1))]


def _avm_values(xmp, field):
    import re as _re
    if isinstance(xmp, bytes):
        xmp = xmp.decode('utf8', 'replace')
    block = _re.search(r'<avm:' + field + r'>(.*?)</avm:' + field + r'>', xmp, _re.S)
    assert block, f'{field} missing from {xmp[:200]}'
    return [float(v) for v in _re.findall(r'<rdf:li>(.*?)</rdf:li>', block.group(1))]


def test_the_avm_astrometry_is_rescaled_not_copied_and_not_dropped(tmp_path):
    """These renders are 8-12k px wide and the web copy is 2200, so carrying the
    source AVM through unchanged describes a grid ~5x larger than the pixels it
    is attached to -- every source in the wrong place, on a release whose stated
    purpose is being evidence the astrometry is right.  Dropping it silently
    (what re-encoding did) turns a positioned image into a picture."""
    from PIL import Image
    mw = _make_webpage()
    src = _png_with_avm(tmp_path / 'render.png', (1000, 500))
    dest = tmp_path / 'web.jpg'
    mw.web_jpeg(src, dest, max_px=250)
    with Image.open(dest) as out:
        assert out.size == (250, 125)
        xmp = out.info.get('xmp') or out.info.get('XML:com.adobe.xmp')
    assert xmp, 'the AVM was dropped by re-encoding'
    factor = 250 / 1000
    assert _avm_values(xmp, r'Spatial\.ReferenceDimension') == [250.0, 125.0]
    # 1-based reference pixel through a centre-mapping resize
    assert _avm_values(xmp, r'Spatial\.ReferencePixel') == [
        pytest.approx((500 - 0.5) * factor + 0.5),
        pytest.approx((250 - 0.5) * factor + 0.5)]
    # deg/px GROWS as the image shrinks -- the angular size is invariant
    scale = _avm_values(xmp, r'Spatial\.Scale')
    assert scale[0] == pytest.approx(1e-5 / factor)
    assert scale[1] == pytest.approx(-1e-5 / factor)
    assert scale[0] * 250 == pytest.approx(1e-5 * 1000)
    # unchanged by a resize
    assert _avm_values(xmp, r'Spatial\.ReferenceValue')[0] == pytest.approx(266.53818938)
    # the FITS header describes the ORIGINAL grid and is not rewritten
    text = xmp.decode('utf8', 'replace') if isinstance(xmp, bytes) else xmp
    assert 'FITSheader' not in text


_AVM_CD_XMP = _AVM_XMP.replace(
    """<avm:Spatial.Scale><rdf:Bag><rdf:li>0.0000100000000000</rdf:li>\
<rdf:li>-0.0000100000000000</rdf:li></rdf:Bag></avm:Spatial.Scale>""",
    """<avm:Spatial.CDMatrix><rdf:Bag><rdf:li>-0.0000002649725452</rdf:li>\
<rdf:li>-0.0000174702244258</rdf:li><rdf:li>-0.0000174702244258</rdf:li>\
<rdf:li>0.0000002649725452</rdf:li></rdf:Bag></avm:Spatial.CDMatrix>""")


def test_a_cdmatrix_render_is_rescaled_and_not_dropped():
    """AVM gives the pixel scale EITHER as Spatial.Scale (+Rotation) OR as a
    Spatial.CDMatrix, and this set uses both.  Handling only Scale silently
    dropped the astrometry of 8 of the 32 curated renders -- every gc2211
    pointing, brick MIRI, sgrb2 MIRI, both sgrc -- because the writer bailed to
    `return None` and the JPEG went out with no AVM at all."""
    mw = _make_webpage()
    out = mw._avm_for_resize(_AVM_CD_XMP, (1000, 500), (250, 125))
    assert out is not None, 'a CDMatrix render was dropped'
    cd = _avm_values(out, r'Spatial\.CDMatrix')
    assert len(cd) == 4
    for got, want in zip(cd, [-0.0000002649725452 / 0.25,
                              -0.0000174702244258 / 0.25,
                              -0.0000174702244258 / 0.25,
                              0.0000002649725452 / 0.25]):
        assert got == pytest.approx(want)


def test_the_two_axes_are_rescaled_independently():
    """`round()` lands differently on the two axes whenever the image is not
    square: the limiting axis hits max_px exactly and the other is rounded, so
    one factor for both is wrong.  It was, on every portrait render here -- the
    angular extent came out 6e-5 to 5e-4 off, tens of mas on these fields."""
    mw = _make_webpage()
    # 6521x16577 -> height-limited at 2200 gives 865x2200; 6521*(2200/16577)
    # is 865.44, so the x factor is 865/6521, NOT 2200/16577
    out = mw._avm_for_resize(_AVM_CD_XMP, (6521, 16577), (865, 2200))
    cd = _avm_values(out, r'Spatial\.CDMatrix')
    sx, sy = 865 / 6521, 2200 / 16577
    assert sx != sy
    assert cd[0] == pytest.approx(-0.0000002649725452 / sx)
    assert cd[1] == pytest.approx(-0.0000174702244258 / sy)
    refpix = _avm_values(out, r'Spatial\.ReferencePixel')
    assert refpix == [pytest.approx((500 - 0.5) * sx + 0.5),
                      pytest.approx((250 - 0.5) * sy + 0.5)]


def test_every_curated_render_in_the_registry_keeps_its_astrometry():
    """The whole registry, against the real files.  Reading XMP does not decode
    pixels, so this costs ~0.15 s for all 32 despite them being 13-147 MB.

    Both failures this catches are ones I shipped: a scale expressed as a
    CDMatrix was dropped entirely, and a single resize factor put the angular
    extent of the five portrait renders out by up to 5e-4."""
    import math
    from PIL import Image
    mw = _make_webpage()
    ci = _require_curated()
    Image.MAX_IMAGE_PIXELS = None

    def extent(xmp, width, height):
        scale = _avm_values_or_none(xmp, r'Spatial\.Scale')
        if scale:
            return abs(scale[0]) * width, abs(scale[1]) * height
        cd = _avm_values(xmp, r'Spatial\.CDMatrix')
        return (math.hypot(cd[0], cd[2]) * width,
                math.hypot(cd[1], cd[3]) * height)

    checked = 0
    for field in sorted(ci.CURATED):
        for entry in ci.for_field(field):
            with Image.open(entry['file']) as img:
                xmp = img.info.get('XML:com.adobe.xmp') or img.info.get('xmp')
                size = img.size
            if not xmp:
                continue
            factor = min(1.0, 2200 / size[0], 2200 / size[1])
            new = ((max(1, round(size[0] * factor)),
                    max(1, round(size[1] * factor))) if factor < 1 else size)
            out = mw._avm_for_resize(xmp, size, new)
            assert out is not None, f'{entry["stem"]}: astrometry dropped'
            before = extent(xmp, *size)
            after = extent(out, *new)
            for was, now in zip(before, after):
                assert now == pytest.approx(was, rel=1e-9), \
                    f'{entry["stem"]}: angular extent changed'
            checked += 1
    assert checked >= 30, f'only {checked} renders carried AVM to check'


def test_an_unresized_render_keeps_its_avm_verbatim(tmp_path):
    from PIL import Image
    mw = _make_webpage()
    src = _png_with_avm(tmp_path / 'small.png', (100, 50))
    dest = tmp_path / 'small.jpg'
    mw.web_jpeg(src, dest, max_px=2200)
    with Image.open(dest) as out:
        xmp = out.info.get('xmp') or out.info.get('XML:com.adobe.xmp')
    assert _avm_values(xmp, r'Spatial\.ReferenceDimension') == [1000.0, 500.0]
    text = xmp.decode('utf8', 'replace') if isinstance(xmp, bytes) else xmp
    assert 'FITSheader' in text          # nothing was resized, nothing is stale


def test_a_render_with_no_avm_still_publishes(tmp_path):
    """Not every curated render carries AVM; absence must not be an error."""
    from PIL import Image
    mw = _make_webpage()
    src = tmp_path / 'plain.png'
    Image.new('RGB', (80, 40), (5, 5, 5)).save(src)
    dest = tmp_path / 'plain.jpg'
    assert mw.web_jpeg(src, dest, max_px=40).is_file()
    assert mw._published_avm_state(dest) == 'absent'


def test_a_published_curated_render_carries_provenance(tmp_path):
    """A staged mosaic reaches the page with a source, a size and a checksum; a
    curated render reached it with a filename -- while being the field's PRIMARY
    image.  The record says what it was made from and what survived."""
    from PIL import Image
    mw = _make_webpage()
    src = _png_with_avm(tmp_path / 'Brick_RGB_444-356-200_transparent.png',
                        (600, 300))
    dest = tmp_path / 'curated_brick.jpg'
    mw.web_jpeg(src, dest, max_px=300)
    sidecar = tmp_path / 'curated_brick.json'
    entry = {'stem': 'brick_rgb', 'file': str(src), 'label': 'R=F444W',
             'pointing': None, 'instrument': 'NIRCam'}
    rec = mw.curated_provenance(entry, dest, sidecar=sidecar)
    import hashlib as _h
    assert rec['source_sha256'] == _h.sha256(src.read_bytes()).hexdigest()
    assert rec['published_sha256'] == _h.sha256(dest.read_bytes()).hexdigest()
    assert rec['source_name'] == src.name and rec['published'] == dest.name
    assert rec['avm'] == 'carried'          # read back off the written file
    assert sidecar.is_file()

    # cached on (size, mtime): a second call does not re-hash 147 MB
    calls = []
    real = mw._sha256
    mw._sha256 = lambda p, **kw: (calls.append(p), real(p, **kw))[1]
    try:
        again = mw.curated_provenance(entry, dest, sidecar=sidecar)
    finally:
        mw._sha256 = real
    assert again['source_sha256'] == rec['source_sha256']
    assert str(src) not in [str(c) for c in calls], 'the source was re-hashed'

    # a source edited in place invalidates the cache
    Image.new('RGBA', (600, 300), (7, 7, 7, 255)).save(src)
    fresh = mw.curated_provenance(entry, dest, sidecar=sidecar)
    assert fresh['source_sha256'] != rec['source_sha256']

    # ... including an edit that keeps the byte count identical.  Checking size
    # alone survived, and a re-render to the same length is exactly what a
    # tweaked stretch of the same field produces.
    same_length = tmp_path / 'same.png'
    same_length.write_bytes(src.read_bytes())
    side2 = tmp_path / 'same.json'
    entry2 = dict(entry, file=str(same_length), stem='same')
    first = mw.curated_provenance(entry2, dest, sidecar=side2)
    swapped = bytearray(same_length.read_bytes())
    swapped[-1] ^= 0xFF                       # same length, different bytes
    same_length.write_bytes(bytes(swapped))
    os.utime(same_length, (rec['source_mtime'] + 50, rec['source_mtime'] + 50))
    second = mw.curated_provenance(entry2, dest, sidecar=side2)
    assert second['source_sha256'] != first['source_sha256'], \
        'the cache trusted the size alone'

    # and the recorded AVM state must come from the file, not from a constant
    plain_jpg = tmp_path / 'plain.jpg'
    Image.new('RGB', (20, 10), (0, 0, 0)).save(plain_jpg)
    entry3 = dict(entry, stem='plain')
    assert mw.curated_provenance(entry3, plain_jpg)['avm'] == 'absent'


def test_the_avm_state_is_read_back_off_the_written_file(tmp_path):
    """The defect was that every line of code said the AVM was there while
    re-encoding had dropped it, so the state is measured, not intended."""
    from PIL import Image
    mw = _make_webpage()
    p = tmp_path / 'x.jpg'
    Image.new('RGB', (10, 10), (0, 0, 0)).save(p)
    assert mw._published_avm_state(p) == 'absent'
    Image.new('RGB', (10, 10), (0, 0, 0)).save(p, xmp=_AVM_XMP.encode('utf8'))
    assert mw._published_avm_state(p) == 'carried'
    assert mw._published_avm_state(tmp_path / 'nope.jpg') == 'unknown'


def test_curated_withholding_keys_on_the_quarantine_not_the_rebuild(tmp_path):
    """A curated render has no recorded link to a particular build of the
    mosaic, so "rebuilt in place" says nothing about the picture -- while "the
    pipeline repudiated this mosaic's astrometry" condemns everything drawn
    from it.  On the REBUILT reading brick loses two of its three curated
    images to 23 rebuilt v1.0 sources and ZERO quarantines."""
    mw = _make_webpage()
    rf = _rf_fresh()
    # a source the pipeline RENAMED (repudiated) ...
    quarantined = tmp_path / 'jw02221-o050_t001_nircam_f200w_i2d.fits'
    (tmp_path / 'jw02221-o050_t001_nircam_f200w_i2d_im0_badastrom.fits').touch()
    # ... and one rebuilt in place, which is a perfectly good current file
    rebuilt = tmp_path / 'jw02221-o023_t001_nircam_f277w_i2d.fits'
    rebuilt.write_bytes(b'\0' * 100)
    manifest = {'files': [
        {'category': 'image', 'dest': 'q', 'src': str(quarantined),
         'filter': 'F200W', 'observation': 'o050', 'size_bytes': 4096},
        {'category': 'image', 'dest': 'r', 'src': str(rebuilt),
         'filter': 'F277W', 'observation': 'o023', 'size_bytes': 4096},
    ]}
    assert rf.superseded_reasons(manifest) == {'q': rf.QUARANTINED,
                                               'r': rf.REBUILT}
    obs, bands, known = mw.curated_withholding_inputs(manifest)
    assert obs == {'o050'}, 'the rebuilt observation must not withhold a render'
    assert bands == {'F200W'}
    assert known == {'o023', 'o050'}        # both are real pointings of the field

    # end to end through the rule: o050's render goes, o023's stays
    o050 = {'pointing': 'o050', 'label': 'R=F277W, G=mean, B=F200W'}
    o023 = {'pointing': 'o023', 'label': 'R=F277W, G=mean, B=F200W'}
    assert mw.curated_withheld_reason(o050, obs, bands, known_obs=known)
    assert mw.curated_withheld_reason(o023, obs, bands, known_obs=known) is None
    # a field with ONLY rebuilds withholds nothing -- the brick v1.0 case
    only_rebuilt = {'files': [manifest['files'][1]]}
    assert mw.curated_withholding_inputs(only_rebuilt) == (set(), set(), {'o023'})


def test_the_page_actually_shows_the_provenance(tmp_path):
    """Nothing passed `curated_prov=` into `render_field_page` anywhere in this
    file, so the caption line and the JSON link -- the entire user-visible
    product of the provenance work -- could both be deleted with the suite
    green.  The unit was tested; the thing a reader sees was not."""
    mw = _make_webpage()
    manifest = {'version': 'v1', 'built': '2026-08-05T00:00:00Z',
                'globus_https_base': 'https://example.invalid',
                'globus_collection_id': '0', 'release_path': '/r', 'files': []}
    prov = [{'published': 'curated_x.jpg', 'source_name': 'Brick_RGB.png',
             'source_sha256': 'abcdef0123456789' * 4, 'avm': 'carried'}]
    page = mw.render_field_page(
        'brick', manifest, 'assets/curated_x.jpg',
        curated=[('assets/curated_x.jpg', 'R=F444W, G=F356W, B=F200W')],
        curated_prov=prov, preview_from_curated=True)
    assert 'Brick_RGB.png' in page                  # what it was made from
    assert 'abcdef012345' in page                   # the checksum, abbreviated
    assert 'carries AVM/WCS' in page                # what survived
    assert 'brick_curated.json' in page             # the full record is linked

    # and a render published WITHOUT astrometry says so rather than nothing
    prov[0]['avm'] = 'absent'
    page = mw.render_field_page(
        'brick', manifest, 'assets/curated_x.jpg',
        curated=[('assets/curated_x.jpg', 'R=F444W')], curated_prov=prov,
        preview_from_curated=True)
    assert 'no AVM/WCS' in page


def test_main_writes_the_curated_record_and_links_it(tmp_path):
    """`curated_prov.append(prov)` could be deleted and the suite stayed green:
    no test ran main() far enough to see the file."""
    import json as _json
    from PIL import Image
    mw = _make_webpage()
    root, out = str(tmp_path / 'rel'), str(tmp_path / 'site')
    _fake_release(root, 'brick', 'v1.0-2026.06', with_preview=False)
    src = _png_with_avm(tmp_path / 'Fake_Brick_render.png', (400, 200))
    entry = {'stem': 'fake_brick', 'file': str(src), 'label': 'R=F444W',
             'pointing': None, 'instrument': 'NIRCam'}
    # patch the module `make_webpage` itself imported, not the test's own copy
    real = mw.curated_images.for_field
    mw.curated_images.for_field = lambda f: [entry] if f == 'brick' else []
    try:
        mw.main(['--fields', 'brick', '--release-root', root, '--out', out])
    finally:
        mw.curated_images.for_field = real
    record = os.path.join(out, 'brick_curated.json')
    assert os.path.isfile(record), 'the provenance record was never written'
    data = _json.loads(open(record).read())
    assert data['field'] == 'brick' and len(data['images']) == 1
    got = data['images'][0]
    assert got['source_name'] == 'Fake_Brick_render.png'
    assert len(got['source_sha256']) == 64 and len(got['published_sha256']) == 64
    assert got['avm'] == 'carried'
    # the served record must not leak the host path it was built from
    assert not got['source'].startswith('/'), got['source']
    assert 'brick_curated.json' in open(os.path.join(out, 'brick.html')).read()


def test_an_avm_shape_we_cannot_correct_is_dropped_not_passed_through():
    """The stated contract is that a confident wrong answer is worse than
    silence.  Nothing pinned the fail-safe that implements it: returning the
    source XMP unchanged for an un-correctable shape passed every test, and
    would attach a full-size grid's astrometry to a 2200 px image."""
    mw = _make_webpage()
    no_scale = _AVM_XMP
    for field in ('Spatial.Scale', 'Spatial.CDMatrix'):
        no_scale = re.sub(r'<avm:' + re.escape(field) + r'>.*?</avm:'
                          + re.escape(field) + r'>', '', no_scale, flags=re.S)
    assert mw._avm_for_resize(no_scale, (1000, 500), (250, 125)) is None
    no_refpix = re.sub(r'<avm:Spatial\.ReferencePixel>.*?'
                       r'</avm:Spatial\.ReferencePixel>', '', _AVM_XMP, flags=re.S)
    assert mw._avm_for_resize(no_refpix, (1000, 500), (250, 125)) is None
    # a resize that is not a resize still passes through verbatim
    assert mw._avm_for_resize(_AVM_XMP, (1000, 500), (1000, 500)) is not None


def test_a_published_jpeg_missing_the_avm_is_rebuilt_despite_its_mtime(tmp_path):
    """The mtime skip made the whole AVM change a no-op on the deployment
    target: 31 curated JPEGs there predate it, all newer than their sources, so
    a rebuild skipped every one and recorded "avm": "absent"."""
    import time
    from PIL import Image
    mw = _make_webpage()
    src = _png_with_avm(tmp_path / 'r.png', (400, 200))
    dest = tmp_path / 'r.jpg'
    Image.new('RGB', (200, 100), (0, 0, 0)).save(dest)      # no XMP, newer
    os.utime(dest, (time.time() + 10, time.time() + 10))
    assert mw._needs_avm_refresh(src, dest)
    mw.web_jpeg(src, dest, max_px=200)
    assert mw._published_avm_state(dest) == 'carried', 'the skip won again'
    # once it carries the AVM, the skip applies as before
    assert not mw._needs_avm_refresh(src, dest)
    # a source with no AVM never forces a rebuild
    plain = tmp_path / 'p.png'
    Image.new('RGB', (40, 20), (1, 1, 1)).save(plain)
    plain_dest = tmp_path / 'p.jpg'
    Image.new('RGB', (20, 10), (1, 1, 1)).save(plain_dest)
    assert not mw._needs_avm_refresh(plain, plain_dest)


def test_a_published_jpeg_with_STALE_avm_math_is_repaired(tmp_path):
    """Presence is not correctness.  A JPEG written by an older, wrong
    correction is newer than its source AND carries an AVM, so a
    "does it have XMP?" test leaves it in place for ever -- 0.4 px, up to
    144 mas, permanent."""
    import time
    from PIL import Image
    mw = _make_webpage()
    src = _png_with_avm(tmp_path / 'r.png', (1000, 500))
    dest = tmp_path / 'r.jpg'
    # publish with the OLD refpix math (p*s), everything else identical
    with Image.open(src) as img:
        xmp = img.info['XML:com.adobe.xmp']
    stale = mw._avm_bag(mw._avm_for_resize(xmp, (1000, 500), (250, 125))
                        .decode('utf8'), r'Spatial\.ReferencePixel',
                        [500 * 0.25, 250 * 0.25])
    Image.new('RGB', (250, 125), (0, 0, 0)).save(dest, xmp=stale.encode('utf8'))
    os.utime(dest, (time.time() + 10, time.time() + 10))     # newer than source

    assert mw._needs_avm_refresh(src, dest, max_px=250), \
        'a JPEG carrying the wrong correction was left in place'
    mw.web_jpeg(src, dest, max_px=250)
    with Image.open(dest) as img:
        got = _avm_values(img.info['xmp'], r'Spatial\.ReferencePixel')
    assert got == [pytest.approx((500 - 0.5) * 0.25 + 0.5),
                   pytest.approx((250 - 0.5) * 0.25 + 0.5)]
    # correct now -> no further rebuild
    assert not mw._needs_avm_refresh(src, dest, max_px=250)

    # an unreadable published copy must FAIL OPEN -- rebuild and find out.
    # Failing closed there keeps a truncated or half-written JPEG on the page
    # for ever, since it is still newer than its source.
    dest.write_bytes(b'not a jpeg')
    assert mw._needs_avm_refresh(src, dest, max_px=250)


def test_a_cdmatrix_of_the_wrong_length_is_dropped_not_half_corrected():
    """A 3-element CD passed the `not (pxscale or cdmatrix)` guard, got a
    rescaled ReferencePixel and ReferenceDimension, and kept its ORIGINAL
    scale -- a self-inconsistent packet, which is worse than none."""
    mw = _make_webpage()
    broken = re.sub(r'(<avm:Spatial\.CDMatrix>.*?)<rdf:li>[^<]*</rdf:li>\s*'
                    r'(</rdf:Bag>)', r'\1\2', _AVM_CD_XMP, flags=re.S)
    assert len(_avm_values(broken, r'Spatial\.CDMatrix')) == 3
    assert mw._avm_for_resize(broken, (1000, 500), (250, 125)) is None


def test_an_unreadable_manifest_says_withholding_is_disabled(tmp_path, capsys):
    """Silence here published every curated render with nothing said."""
    mw = _make_webpage()
    root, out = str(tmp_path / 'rel'), str(tmp_path / 'site')
    _fake_release(root, 'brick', 'v1.0-2026.06', with_preview=False)
    path = os.path.join(root, 'v1.0-2026.06', 'brick', 'MANIFEST.json')
    good = open(path).read()
    mw.main(['--fields', 'brick', '--release-root', root, '--out', out])
    open(path, 'w').write(good.replace('{', '{{', 1))        # now unparseable
    with pytest.raises(ValueError):
        mw.main(['--fields', 'brick', '--release-root', root, '--out', out])
    # the field-page loop dies on it, but the curated read warns first
    assert 'curated withholding is DISABLED' in capsys.readouterr().out


def test_the_index_thumbnail_is_the_curated_render(tmp_path):
    """A headline claim of this PR -- the card shows the beautified image, not
    a generated preview -- and nothing pinned it."""
    from PIL import Image
    mw = _make_webpage()
    root, out = str(tmp_path / 'rel'), str(tmp_path / 'site')
    _fake_release(root, 'brick', 'v1.0-2026.06', with_preview=True)
    src = _png_with_avm(tmp_path / 'Curated_brick.png', (400, 200))
    entry = {'stem': 'curated_brick_render', 'file': str(src),
             'label': 'R=F444W', 'pointing': None, 'instrument': 'NIRCam'}
    real = mw.curated_images.for_field
    mw.curated_images.for_field = lambda f: [entry] if f == 'brick' else []
    try:
        mw.main(['--fields', 'brick', '--release-root', root, '--out', out])
    finally:
        mw.curated_images.for_field = real
    curated_path = os.path.join(out, 'assets', 'curated_curated_brick_render.jpg')
    assert os.path.isfile(curated_path), 'the curated render was never published'
    assert open(os.path.join(out, 'assets', 'brick.jpg'), 'rb').read() == \
        open(curated_path, 'rb').read(), \
        'the index thumbnail is a generated preview, not the curated render'
    assert 'assets/brick.jpg' in open(os.path.join(out, 'index.html')).read()


def test_a_label_shaped_pointing_is_not_treated_as_an_observation():
    """cloudc's curated MIRI renders carry `pointing='MIRI F770W'` -- a label,
    not an obs token.  It is never in `withheld_obs`, so the observation branch
    answered "publish" and the band fallback never ran: the render was published
    unconditionally, even with F770W itself withheld."""
    mw = _make_webpage()
    ci = _require_curated()
    miri = [e for e in ci.for_field('cloudc')
            if e.get('pointing') == 'MIRI F770W']
    assert miri, 'the cloudc MIRI entry this guards is gone from the registry'
    why = mw.curated_withheld_reason(miri[0], set(), {'F770W'})
    assert why, 'a label-shaped pointing must fall through to the bands'
    # a real obs token still decides alone, with no known_obs supplied
    o049 = {'pointing': 'o049', 'label': 'R=F277W, G=mean, B=F200W'}
    o050 = {'pointing': 'o050', 'label': 'R=F277W, G=mean, B=F200W'}
    assert mw.curated_withheld_reason(o049, {'o050'}, {'F277W', 'F200W'}) is None
    assert mw.curated_withheld_reason(o050, {'o050'}, {'F277W', 'F200W'})


def test_the_curated_and_preview_paths_share_one_rule():
    """Two implementations of one rule drift, and these two already had: the
    preview path required the pointing to be a known observation and the curated
    path did not, which is how the MIRI fail-open survived."""
    import inspect as _inspect
    mw = _make_webpage()
    src = _inspect.getsource(mw)
    body = src.split('def _keep_preview')[1].split('\n    if withheld')[0]
    assert 'withheld_reason(' in body, body
    curated = src.split('def curated_withheld_reason')[1].split('def withheld_reason')[0]
    assert 'withheld_reason(' in curated


def test_a_curated_render_with_no_provenance_fails_rather_than_falls_through():
    """A curated entry that cannot be tied to a live mosaic must not be the
    field's primary image while something on the field is repudiated.  The
    original behaviour fell through and published it."""
    mw = _make_webpage()
    # no pointing, and its bands intersect the withheld set
    hit = {"label": "R=F466N, B=F405N", "stem": "cloudc_x"}
    assert mw.curated_withheld_reason(hit, set(), {"F466N"})
    # no pointing and no band names at all -> undecidable -> withheld
    blind = {"label": "a pretty picture", "stem": "cloudc_y"}
    assert mw.curated_withheld_reason(blind, set(), {"F466N"})
    # ... but with nothing repudiated on the field, it publishes
    assert mw.curated_withheld_reason(blind, set(), set()) is None
    # and a render whose bands are all live publishes
    ok = {"label": "R=F212N, B=F182M", "stem": "cloudc_z"}
    assert mw.curated_withheld_reason(ok, set(), {"F466N"}) is None


def _min_manifest():
    return {"version": "v1.1-2026.07", "built": "2026-07-11T22:57:00Z",
            "group": None, "files": [],
            "globus_https_base": "https://example.invalid",
            "globus_collection_id": "0", "release_path": "/r"}


def test_the_curated_render_is_not_emitted_twice_under_a_generated_caption():
    """`assets/<field>.jpg` is a byte copy of the first curated JPEG, but
    `preview_channels` / `_preview_caption` / `preview_version` are computed
    from `previews[0]` -- a generated preview that may not even be on the page.
    So the hand-made render was emitted a SECOND time under a heading saying it
    was automatically generated, with a caption naming bands it does not
    contain (cloudc: "R=F212N, G=F187N, B=F182M" over an F466N/F405N image,
    all three of those bands withheld) and, on gc2211, a provenance claim about
    a release the PNG came from neither of.
    """
    mw = _make_webpage()
    page = mw.render_field_page(
        "cloudc", _min_manifest(), "assets/cloudc.jpg",
        preview_channels=["F212N", "F187N", "F182M"],
        preview_version="v1.0-2026.06",
        curated=[("assets/curated_x.jpg", "R=F466N, B=F405N")],
        preview_from_curated=True)
    # shown once, in the curated block, with its own caption
    assert page.count("assets/curated_x.jpg") == 1, page.count("assets/curated_x.jpg")
    assert "assets/cloudc.jpg" not in page
    # and none of the generated-preview furniture is attached to it
    assert "R=F212N" not in page
    assert "Rendered from the v1.0-2026.06 mosaics" not in page
    assert "Automatically generated previews" not in page


def test_a_generated_preview_still_gets_its_caption_and_provenance():
    """The other direction: with no curated image, the generated preview must
    still be rendered, captioned and attributed."""
    mw = _make_webpage()
    page = mw.render_field_page(
        "cloudc", _min_manifest(), "assets/cloudc.jpg",
        preview_channels=["F212N", "F187N", "F182M"],
        preview_version="v1.0-2026.06",
        curated=[], preview_from_curated=False)
    assert "assets/cloudc.jpg" in page
    assert "R=F212N" in page
    assert "Rendered from the v1.0-2026.06 mosaics" in page


def test_the_curated_loop_actually_calls_the_withhold_check():
    """The pure function is useless uncalled, and the two behavioural tests
    above pass their own arguments in -- so `_why = curated_withheld_reason(...)`
    can be replaced with `_why = None` and they stay green.  Source-level and
    labelled: reaching the loop needs a staged release tree and PIL round-trips
    of multi-hundred-MB PNGs."""
    mw = _make_webpage()
    src = _inspect.getsource(mw)
    block = src.split('curated_items = []')[1].split('preview_items = []')[0]
    assert 'curated_withheld_reason(entry' in block, block
    assert 'continue' in block.split('curated_withheld_reason(entry')[1][:400]


def test_the_caller_actually_sets_preview_from_curated():
    """The flag is useless unwired, and the unit tests above pass it in
    themselves -- so `preview_from_curated = True` can be deleted from the
    caller with them green.  Source-level, and labelled: driving `main()` needs
    a staged release tree and PIL round-trips of multi-hundred-MB PNGs.
    """
    mw = _make_webpage()
    src = _inspect.getsource(mw)
    block = src.split('if curated_items:')[1].split('if previews:')[0]
    assert 'preview_from_curated = True' in block, block
    call = src.split('page = render_field_page(')[1][:400]
    assert 'preview_from_curated=preview_from_curated' in call, call


# ---- frame gate: detect with the bright stars, refine without them ----

def _stage_release():
    return _load('stage_release', os.path.join(_REL, 'stage_release.py'))


class _FakeOffsets:
    """Records which source list each step of the tie was handed."""

    def __init__(self):
        self.detections = []
        self.refinements = []

    @property
    def detected_with(self):
        return self.detections[0]

    @property
    def refined_with(self):
        return self.refinements[0]

    def measure_offset(self, sc, ref, **kwargs):
        self.detections.append(sc)
        return {'off': 5.0, 'dra': 3.0, 'ddec': 4.0, 'ok': True, 'swept': False}

    def local_residual_map(self, sc, ref, r, **kwargs):
        self.refinements.append(sc)
        return {'cells': [{'n': 500, 'dra_mas': -3.0, 'ddec_mas': -4.0}]}


@pytest.fixture
def fake_offsets(monkeypatch):
    import jwst_gc_pipeline.photometry.astrometry_offsets as ao
    fake = _FakeOffsets()
    monkeypatch.setattr(ao, 'measure_offset', fake.measure_offset)
    monkeypatch.setattr(ao, 'local_residual_map', fake.local_residual_map)
    return fake


def test_the_tie_is_detected_with_one_list_and_refined_with_another(fake_offsets):
    """The two steps want opposite populations. Detection needs the stars the
    reference actually contains -- the GC refcat is Gaia+VIRAC2, so in a NIRCam
    SW band most of them are saturated (3775 of brick F182M's 6322 matched
    pairs). Refinement needs unsaturated centroids. Detecting on the clean list
    lost the majority of the true pairs and walked the histogram peak onto a
    spurious lag: brick F182M read 547 mas and refused every catalog in the
    field, where the same rows tie at 1.10 mas."""
    import numpy as np
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    sr = _stage_release()
    clean = SkyCoord(np.arange(10) * u.deg, np.zeros(10) * u.deg)
    bright = SkyCoord(np.arange(30) * u.deg, np.zeros(30) * u.deg)
    ref = SkyCoord(np.arange(5) * u.deg, np.zeros(5) * u.deg)

    off, source = sr._frame_bulk_offset(clean, ref, detect_sc=bright)

    assert source == 'same-star' and off == pytest.approx(0.0, abs=1e-6)
    assert len(fake_offsets.detected_with) == 30      # bright: detection
    assert len(fake_offsets.refined_with) == 10       # clean: the gated number


def test_detection_falls_back_to_the_gated_list(fake_offsets):
    """No `detect_sc` (and the no-flags case) must behave exactly as before."""
    import numpy as np
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    sr = _stage_release()
    clean = SkyCoord(np.arange(10) * u.deg, np.zeros(10) * u.deg)
    ref = SkyCoord(np.arange(5) * u.deg, np.zeros(5) * u.deg)
    sr._frame_bulk_offset(clean, ref)
    assert len(fake_offsets.detected_with) == 10


def test_the_gate_hands_the_saturated_sources_to_the_detection_step(
        fake_offsets, tmp_path, monkeypatch):
    """The call site, not just the helper: `check_catalog_on_frame` must pass
    the full list as `detect_sc` while gating on the unsaturated subset."""
    import numpy as np
    from astropy.table import Table
    sr = _stage_release()
    n_clean, n_sat = 40, 12
    ra = np.arange(n_clean + n_sat, dtype=float) * 1e-3
    table = Table({'ra': ra, 'dec': np.zeros_like(ra),
                   'is_saturated': np.array([False] * n_clean + [True] * n_sat)})
    table['skycoord'] = __import__('astropy.coordinates',
                                   fromlist=['SkyCoord']).SkyCoord(
        ra * __import__('astropy.units', fromlist=['deg']).deg,
        np.zeros_like(ra) * __import__('astropy.units', fromlist=['deg']).deg)
    cat = tmp_path / 'f182m_vetted.fits'
    table.write(cat)
    refcat = tmp_path / 'refcat.fits'
    Table({'ra': ra[:10], 'dec': np.zeros(10)}).write(refcat)
    monkeypatch.setitem(sr.FRAME_REFCAT, 'brick', str(refcat))

    fails = sr.check_catalog_on_frame(
        [{'kind': 'catalog_per_filter_vetted', 'filter': 'F182M',
          'src': str(cat), 'observation': None}], 'brick')

    assert fails == []
    # first call pair is the GATED measurement; the second is the with-saturated
    # diagnostic the log prints beside it
    assert len(fake_offsets.detected_with) == n_clean + n_sat
    assert len(fake_offsets.refined_with) == n_clean


# ---- oksep quality-cut token: every field's own proposal, not brick's ----

def test_release_matches_any_fields_qualcuts_token():
    """The quality-cut suffix carries the field's OWN proposal token.

    "oksep" is a program-2221 label, and the release regexes spelled ``2221``
    literally, so a field whose token is its own proposal fell through the
    ``if m is None: continue`` in ``_catalog_items`` and its quality-filtered
    table was left out of the release without a word.  Both files below are on
    disk today (w51, wd1).
    """
    sr = _stage_release()
    base = 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m7'
    for token in ('2221', '6151', '1905', '2045', '1182-2221'):
        name = f'{base}_qualcuts_oksep{token}.fits'
        m = sr.COMBINED_RE.match(name)
        assert m is not None and m.group('qc') == f'_qualcuts_oksep{token}', name
    # the unfiltered table still reads as the full table, not a quality cut
    m = sr.COMBINED_RE.match(f'{base}.fits')
    assert m is not None and m.group('qc') is None
    # and the per-pointing form carries both the obs and the token
    m = sr.PERPOINT_RE.match(f'{base}_o023_qualcuts_oksep2211.fits')  # noqa: qualcuts-token
    assert m is not None and m.group('obs') == 'o023'
    assert m.group('qc') == '_qualcuts_oksep2211'  # noqa: qualcuts-token


def test_release_readme_does_not_promise_2221_to_every_field():
    """The README told every field its quality subset was named after 2221."""
    src = open(os.path.join(_REL, 'stage_release.py')).read()
    body = src[src.index('## Catalogs (`catalogs/`)'):]
    assert 'oksep2221' not in body[:600], body[:600]


def test_qualcuts_token_group_stops_at_the_suffix():
    """The character class is what keeps the group from swallowing more.

    ``_qualcuts_oksep.*`` would match too, anchored by the extension, so the
    class was untested until this: a greedy ``.*`` lets the qc group absorb an
    unrelated trailing suffix, and the file then reads as a plain quality cut
    of the wrong product.
    """
    sr = _stage_release()
    base = 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m7'
    bad = f'{base}_qualcuts_oksep6151_partial_F140M.fits'  # noqa: qualcuts-token
    m = sr.COMBINED_RE.match(bad)
    if m is not None:                       # a greedy pattern matches here
        assert '_partial_F140M' not in m.group('qc'), (
            "the qc group swallowed a trailing suffix: "
            f"{m.group('qc')!r} -- restore the character class in QUALCUTS_RE")


def test_the_fields_own_token_wins_when_both_are_on_disk(tmp_path):
    """Eleven fields hold a mislabelled 2221 table beside their own.

    Both match the pattern, and the loops assign ``entry["qualcuts"] = path``,
    so the winner is whichever the iteration yields LAST.  wd1 is the
    discriminating case: its own token (1905) sorts BEFORE the stale 2221, so
    plain alphabetical order ships the wrong catalog and only ordering on the
    registry's answer ships the right one.  (w51 hides the bug -- 2221 < 6151,
    so alphabetical order happens to land on the correct file.)
    """
    sr = _stage_release()
    base = 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m7'

    def staged(field, tokens, where):
        cat = where / 'catalogs'
        cat.mkdir(parents=True)
        (cat / f'{base}.fits').touch()
        for token in tokens:
            (cat / f'{base}_qualcuts_oksep{token}.fits').touch()
        items = sr.discover_catalogs({'data_dir': where}, field)
        return [i['src'] for i in items if i['kind'] == 'catalog_qualcut']

    own = staged('wd1', ('1905', '2221'), tmp_path / 'wd1')   # noqa: qualcuts-token
    assert len(own) == 1, own
    assert own[0].endswith('_qualcuts_oksep1905.fits'), own   # noqa: qualcuts-token

    other = staged('w51', ('2221', '6151'), tmp_path / 'w51')  # noqa: qualcuts-token
    assert len(other) == 1, other
    assert other[0].endswith('_qualcuts_oksep6151.fits'), other  # noqa: qualcuts-token


def test_both_catalog_loops_iterate_in_sorted_order():
    """Removing the sort cannot be caught by running the code.

    An unsorted ``glob`` returns whatever order the filesystem gives, which on
    a fresh tmpdir is usually the order the files were created -- so a test
    that stages two tables and checks the winner passes with the sort deleted
    and fails only on some other machine, some other day.  The wiring is
    asserted structurally instead: every ``cat_dir.glob`` in
    ``discover_catalogs`` is wrapped in ``sorted(..., key=_qualcuts_sort_key)``.

    The combined-table globs used to interpolate the module-level ``CAT_BASE``
    directly.  They now interpolate a ``base`` bound from ``cat_base(field)``,
    so a field with per-module tables globs one base per module -- the count
    below is of the glob CALLS in the source, which is unchanged, not of the
    bases they expand to at run time.
    """
    import ast
    src = open(os.path.join(_REL, 'stage_release.py')).read()
    fn = next(n for n in ast.walk(ast.parse(src))
              if isinstance(n, ast.FunctionDef) and n.name == 'discover_catalogs')
    # The two combined-table globs interpolate the per-module `base`; the
    # per-filter vetted glob is a separate literal pattern and is excluded.
    globs = [n for n in ast.walk(fn)
             if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
             and n.func.attr == 'glob'
             and any(isinstance(sub, ast.Name) and sub.id in ('base', 'base0')
                     for sub in ast.walk(n))]
    assert len(globs) == 2, (
        f'{len(globs)} combined-table globs in discover_catalogs; '
        'update this test')
    sorted_keys = [n for n in ast.walk(fn)
                   if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
                   and n.func.id == 'sorted'
                   and any(kw.arg == 'key'
                           and isinstance(kw.value, ast.Call)
                           and getattr(kw.value.func, 'id', None) == '_qualcuts_sort_key'
                           for kw in n.keywords)]
    assert len(sorted_keys) == 2, (
        f'{len(sorted_keys)} of the 2 catalog globs are sorted on the field\'s '
        'own token; an unsorted one ships whichever table the filesystem '
        'happens to list last')


def test_the_sky_view_opens_on_the_galactic_centre_not_the_anti_centre():
    """`cooFrame:'galactic'` already sets the display frame, so the target is
    l/b as a bare pair.  The old `'galactic 0 0'` did not parse as coordinates,
    Aladin treated it as an object NAME, found nothing, and kept the AIT
    default -- which is centred on the anti-centre, so the map opened at
    l=180 every time."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    ctor = out.split('A.aladin(')[1].split(');')[0]
    assert "cooFrame: 'galactic'" in ctor
    assert "target: '0 +0'" in ctor
    # the frame-prefixed form must not survive as an actual target value
    assert "target: 'galactic" not in out


def test_the_live_map_takes_the_display_area_not_the_static_panel_height():
    """The interactive map is the point of the panel, so once it is built it
    is sized from the viewport rather than inheriting the static preview's
    aspect ratio -- floored so a short window still gets a usable canvas."""
    fo = _fo()
    out = fo.section([_geom('brick', 0.2, 0.0)])
    assert 'LIVE_STAGE_VH' in out
    assert 'window.innerHeight' in out
    assert 'Math.max(Math.round(vh), MIN_STAGE_PX)' in out
    # and a resize while the map is up re-takes the display area, rather than
    # snapping back to the SVG's intrinsic height
    resize = out.split("addEventListener('resize'")[1].split('}}')[0]
    assert 'liveStageHeight()' in resize


# --- every field the pipeline knows about must be stageable -----------------

def test_every_registry_entry_can_name_its_own_products():
    """A `FIELDS` entry is what `stage_release` reads for a field's `data_dir`
    and how it finds that field's mosaics.  An entry missing either cannot
    stage -- and unlike the registry holes in #798, where an absent entry makes
    the code take a silent wrong default, here it makes the field unshippable
    with no default at all.  Pin the shape so a new entry cannot be added
    half-written."""
    sr = _sr()
    for field, cfg in sr.FIELDS.items():
        assert cfg.get("data_dir"), f"{field}: no data_dir"
        has_prefix = bool(cfg.get("proposal_prefix"))
        has_explicit = bool(cfg.get("nircam") or cfg.get("miri"))
        assert has_prefix or has_explicit, (
            f"{field}: neither proposal_prefix nor an explicit nircam/miri "
            f"list, so build_manifest has no way to find its products")
        if cfg.get("no_auto_images"):
            assert has_explicit, (
                f"{field}: no_auto_images suppresses discovery, so an explicit "
                f"nircam/miri list is the only remaining source of images")


def test_the_seven_9438_fields_are_registered_one_observation_each():
    """JWST 9438 (Schlafly) tiles the plane as seven single-observation
    pointings.  They were in `fields.yaml` and `alignment_config` but not in
    `FIELDS`, which is the registry staging actually reads, so none of them
    could be staged however complete its data got."""
    sr = _sr()
    expected = {
        'g028': 'o001', 'g033': 'o002', 'g041': 'o003', 'g054': 'o004',
        'g007': 'o005', 'crowded_l3': 'o006', 'crowded_l20': 'o007',
    }
    for field, obs in expected.items():
        cfg = sr.FIELDS[field]
        assert cfg["proposal_prefix"] == f"jw09438-{obs}_t001_nircam_clear", field
        assert cfg["group"] == "galactic_plane", field
        assert str(cfg["data_dir"]).endswith(f"/{field}"), field
    # one observation each: no two fields may share a prefix, or a stage of one
    # would pull in another's mosaics (the cloudef o002/o005 lesson).
    prefixes = [sr.FIELDS[f]["proposal_prefix"] for f in expected]
    assert len(set(prefixes)) == len(prefixes)


def test_9438_fields_skip_catalogs_until_their_cataloging_lands():
    """As of 2026-09-11 not one of the seven has a vetted catalog or an m8
    table.  Without the flag the same-run gate reports NO CATALOG PARTNER for
    every image and the stage refuses -- correctly, but for a reason that reads
    as a defect rather than as 'cataloging has not run yet'.  Drop the flag per
    field as that field completes, not as a group."""
    sr = _sr()
    for field in ('g007', 'g028', 'g033', 'g041', 'g054',
                  'crowded_l3', 'crowded_l20'):
        assert sr.FIELDS[field].get("skip_catalogs") is True, field


def test_no_9438_field_claims_a_frame_refcat_it_has_not_been_tied_to():
    """`FRAME_REFCAT` asserts the field IS on that frame; crowded_l3's m2
    records (7 of 14 passed, 11 `tie is not trustworthy`, offsets to 2648 mas)
    say 9438 is not tied yet.  A refcat file existing in the field's catalogs/
    is not the same as a measured tie -- arches and quintuplet were each
    measured before being mapped."""
    sr = _sr()
    for field in ('g007', 'g028', 'g033', 'g041', 'g054',
                  'crowded_l3', 'crowded_l20'):
        assert field not in sr.FRAME_REFCAT, (
            f"{field} mapped in FRAME_REFCAT -- map it only once its own tie "
            f"has been measured and holds")
