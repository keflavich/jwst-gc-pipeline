"""Module scoping of the satstar channel (issue #1465).

``load_satstar_catalog`` builds ONE consolidated catalog per filter from every
module's exposures, and ``replace_saturated`` appends each unmatched satstar as
a new row.  A per-module merge (``module='nrca'`` / ``'nrcb'``) measured only
that module's frames, yet every per-module m7 catalog of brick 2221 o001
carried the other module's saturated stars: 700-3000 foreign
``replaced_saturated`` rows per band, roughly half of each catalog's satstar
rows, 0 in the merged-module catalogs.  The observation footprint guard of #925
does not cover it: it runs only for a tree shared by several observations, and
one observation spans both modules.

These tests pin the fix: a per-module merge keeps only satstars inside the
footprint of THAT module's exposures (margin kept, so an off-FOV star whose
wings reach the module's frames stays), the merged-module merge is unchanged,
and a footprint that cannot be built raises instead of keeping everything.
"""
import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from jwst_gc_pipeline.photometry import merge_catalogs as MC
from jwst_gc_pipeline.photometry.satstar_phase_selection import (
    satstar_phase_selection_signature)

from .test_satstar_obs_scoping import (
    DEC0, RA0, _plain_wcs, _wcs, _write_frame, _write_satstar)

#: Module B sits this far east of module A in RA (deg): ~32", i.e. four
#: detector widths, far beyond the 1" margin.
DRA_B = 0.01

STARS = ([30.0, 90.0], [40.0, 100.0])


class _FakeSvo:
    @staticmethod
    def get_filter_list(_):
        t = Table({'filterID': ['JWST/NIRCam.F212N', 'JWST/NIRCam.F480M'],
                   'ZeroPoint': [250.0, 250.0]})
        t.add_index('filterID')
        return t


def _two_module_tree(tmp_path, monkeypatch, *, prog='02221', obs='001',
                     filt='F212N', det_a='nrca1', det_b='nrcb1',
                     frame_tail='destreak_o001_crf'):
    """One observation, two modules ~32" apart, two exposures each, one
    pipeline directory, two satstars per module (deduplicated across
    exposures)."""
    monkeypatch.setattr(MC, '_footprint_frame_wcs', _plain_wcs)
    monkeypatch.setattr(MC, 'SvoFps', _FakeSvo)
    pdir = tmp_path / filt / 'pipeline'
    pdir.mkdir(parents=True)
    (tmp_path / 'catalogs').mkdir()
    sky = {}
    wcs = {}
    for label, det, dra in (('a', det_a, 0.0), ('b', det_b, DRA_B)):
        wcs[label] = _wcs(RA0 + dra, DEC0)
        stars = []
        for expo in (1, 2):
            frame = (pdir / f'jw{prog}{obs}001_02101_0000{expo}_{det}'
                     f'_{frame_tail}.fits')
            _write_frame(str(frame), wcs[label])
            stars.append(_write_satstar(frame, wcs[label], *STARS))
        sky[label] = stars[0]
    return tmp_path, sky, wcs, pdir


def _faint_cat(filt='f212n'):
    """One faint daophot row inside module A, far from every satstar."""
    pos = SkyCoord([RA0 + 1.0 / 3600.0] * u.deg, [DEC0 - 3.0 / 3600.0] * u.deg)
    return Table({'skycoord': pos, 'flux': [10.0], 'dflux': [1.0],
                  'x': [60.0], 'y': [20.0], 'dx': [0.01], 'dy': [0.01]})


def _appended(cat):
    return SkyCoord(cat['skycoord'][np.asarray(cat['replaced_saturated'], bool)])


def _min_sep_arcsec(coords, targets):
    _, sep, _ = SkyCoord(coords).match_to_catalog_sky(SkyCoord(targets))
    return sep.to_value(u.arcsec)


def _replace(base, module, *, prog='2221', field='001', filt='f212n', **kw):
    cat = _faint_cat(filt)
    target = 'gc-treasury' if prog == '10678' else 'brick'
    MC.replace_saturated(cat, filt, target=target, basepath=str(base) + '/',
                         proposal_id=prog, field=field, module=module, **kw)
    return cat


# --- which exposures are "this module's" ----------------------------------

@pytest.mark.parametrize('module, expected', [
    ('nrca', ('nrca', 'nrca1', 'nrca2', 'nrca3', 'nrca4', 'nrcalong')),
    ('nrcb', ('nrcb', 'nrcb1', 'nrcb2', 'nrcb3', 'nrcb4', 'nrcblong')),
    ('nrcalong', ('nrcalong',)),
    ('nrcb3', ('nrcb3',)),
    ('merged', None),
    ('mirimage', None),
    ('nis', None),
    ('', None),
    (None, None),
])
def test_module_detector_tokens(module, expected):
    assert MC.module_detector_tokens(module) == expected


def test_per_frame_glob_and_satstar_cut_share_one_detector_set():
    """The per-frame glob of ``merge_individual_frames`` reads these
    detectors, in this order; the satstar cut takes the same set."""
    assert list(MC.module_detector_tokens('nrcb')) == [
        'nrcb', 'nrcb1', 'nrcb2', 'nrcb3', 'nrcb4', 'nrcblong']


@pytest.mark.parametrize('name, detector', [
    ('jw02221001001_02101_00001_nrca3_destreak_o001_crf_resbgsub_m7_satstar_catalog.fits',
     'nrca3'),
    ('/x/jw10678132001_02101_00001_nrcblong_destreak_o132_crf_m12_satstar_catalog.fits',
     'nrcblong'),
    # A visit group with a letter (wd1, sickle, g028, w51, ...): it used to
    # parse as no detector, and the module cut raised on those trees.
    ('jw01905001001_0210b_00001_nrca1_destreak_o001_crf_resbgsub_m7_satstar_catalog.fits',
     'nrca1'),
    ('/x/jw01182004001_0310e_00002_nrcblong_destreak_o004_crf_m7_satstar_catalog.fits',
     'nrcblong'),
    ('cut_o132_crf_m7_satstar_catalog.fits', None),
])
def test_satstar_catalog_detector_reads_the_exposure_name(name, detector):
    assert MC.satstar_catalog_detector(name) == detector


# --- the defect and the fix ----------------------------------------------

def test_unrestricted_merge_carries_the_other_modules_stars(tmp_path, monkeypatch):
    """The defect, kept as a baseline: with no module a merge of module A's
    frames appends module B's two stars too."""
    base, sky, _, _ = _two_module_tree(tmp_path, monkeypatch)
    cat = _replace(base, None)
    added = _appended(cat)
    assert len(added) == 4
    assert np.sum(_min_sep_arcsec(added, sky['b']) < 0.01) == 2


@pytest.mark.parametrize('module, own, other', [('nrca', 'a', 'b'),
                                                ('nrcb', 'b', 'a')])
def test_per_module_merge_inserts_only_its_own_modules_stars(
        module, own, other, tmp_path, monkeypatch, capsys):
    base, sky, _, _ = _two_module_tree(tmp_path, monkeypatch)
    cat = _replace(base, module)
    out = capsys.readouterr().out
    added = _appended(cat)
    assert len(added) == 2
    assert np.all(_min_sep_arcsec(added, sky[own]) < 0.01)
    # nothing within 30" of the other module's stars (the module gap is ~32")
    assert np.all(_min_sep_arcsec(added, sky[other]) > 25)
    assert 'per-module footprint cut dropped 2 of 4' in out, out


def test_detector_level_module_is_also_cut(tmp_path, monkeypatch):
    """merge_individual_frames(module='nrcalong') reads that detector only."""
    base, sky, _, _ = _two_module_tree(
        tmp_path, monkeypatch, prog='10678', filt='F480M',
        det_a='nrcalong', det_b='nrcblong', frame_tail='destreak_o001_crf')
    cat = _replace(base, 'nrcalong', prog='10678', field='001', filt='f480m')
    added = _appended(cat)
    assert len(added) == 2
    assert np.all(_min_sep_arcsec(added, sky['a']) < 0.01)


@pytest.mark.parametrize('module', ['merged', None])
def test_merged_module_merge_is_unchanged(module, tmp_path, monkeypatch):
    """A merged-module merge reads every frame of its filter: all four stars,
    no footprint built, and the very table a call that names no module gets."""
    base, sky, _, _ = _two_module_tree(tmp_path, monkeypatch)
    reference = _replace(base, None)

    def _no_cut(*a, **k):
        raise AssertionError('the footprint cut must not run for this module')
    monkeypatch.setattr(MC, 'satstar_in_observation_footprint', _no_cut)
    cat = _replace(base, module)
    assert len(_appended(cat)) == 4
    assert cat.colnames == reference.colnames
    for col in reference.colnames:
        if col == 'skycoord':
            assert np.all(SkyCoord(reference[col]).separation(
                SkyCoord(cat[col])).to_value(u.mas) == 0)
        else:
            np.testing.assert_array_equal(np.asarray(reference[col]),
                                          np.asarray(cat[col]))


def test_cut_does_not_fork_the_shared_cache(tmp_path, monkeypatch):
    """One consolidated cache per filter, written by whichever merge runs
    first and byte-identical after a per-module merge reads it."""
    base, _, _, _ = _two_module_tree(tmp_path, monkeypatch)
    _replace(base, 'nrca')
    cache = base / 'catalogs' / 'f212n_consolidated_satstar_catalog.fits'
    assert sorted(p.name for p in (base / 'catalogs').iterdir()) == [cache.name]
    before = cache.read_bytes()
    assert len(Table.read(cache)) == 4          # whole field, both modules
    _replace(base, 'nrcb')
    assert cache.read_bytes() == before
    assert len(list((base / 'catalogs').iterdir())) == 1


def test_cut_applies_on_a_tree_shared_by_several_observations(tmp_path, monkeypatch):
    """Independent of ``obs_scope``: gc-treasury (10678) is scoped, and a
    per-module merge of one tile is cut on top of the observation guard."""
    base, sky, _, _ = _two_module_tree(
        tmp_path, monkeypatch, prog='10678', filt='F480M',
        det_a='nrcalong', det_b='nrcblong')
    assert MC.satstar_obs_scope('10678', '001') == '_o001'
    cat = _replace(base, 'nrcblong', prog='10678', field='001', filt='f480m')
    added = _appended(cat)
    assert len(added) == 2
    assert np.all(_min_sep_arcsec(added, sky['b']) < 0.01)


# --- the margin -----------------------------------------------------------

def test_off_fov_star_within_the_margin_of_the_module_is_kept(tmp_path, monkeypatch):
    """A satstar centroid just off module A's array (0.5", inside the 1"
    margin) is kept; one 2.5" off (outside it) is dropped, as is everything
    of module B."""
    base, sky, wcs, pdir = _two_module_tree(tmp_path, monkeypatch)
    frame = pdir / 'jw02221001001_02101_00003_nrca1_destreak_o001_crf.fits'
    _write_frame(str(frame), wcs['a'])
    # x=-8 px = 0.50" off the array edge; x=-40 px = 2.52" off
    _write_satstar(frame, wcs['a'], [-8.0, -40.0], [64.0, 64.0])
    near = wcs['a'].pixel_to_world(-8.0, 64.0)
    far = wcs['a'].pixel_to_world(-40.0, 64.0)

    cat = _replace(base, 'nrca')
    added = _appended(cat)
    assert len(added) == 3
    assert _min_sep_arcsec(near, added)[0] < 0.01
    assert _min_sep_arcsec(far, added)[0] > 2.0
    assert np.all(_min_sep_arcsec(added, sky['b']) > 25)


def test_margin_is_the_observation_guards_margin(tmp_path, monkeypatch):
    """One constant: widening it keeps the 2.5"-off star too."""
    base, _, wcs, pdir = _two_module_tree(tmp_path, monkeypatch)
    frame = pdir / 'jw02221001001_02101_00003_nrca1_destreak_o001_crf.fits'
    _write_frame(str(frame), wcs['a'])
    _write_satstar(frame, wcs['a'], [-40.0], [64.0])
    inside_default = _replace(base, 'nrca')
    assert len(_appended(inside_default)) == 2
    monkeypatch.setattr(MC.satstar_in_observation_footprint, '__defaults__',
                        (3.0,))
    assert len(_appended(_replace(base, 'nrca'))) == 3


# --- the cut never degrades to "keep everything" ---------------------------

def test_per_module_cut_fails_loudly_without_a_gwcs(tmp_path, monkeypatch):
    """The synthetic frames carry no GWCS; with the real accessor a per-module
    merge raises rather than keeping the whole field, while a merged-module
    merge (no footprint needed) is unaffected."""
    base, _, _, _ = _two_module_tree(tmp_path, monkeypatch)
    monkeypatch.setattr(MC, '_footprint_frame_wcs',
                        lambda f: MC.frame_wcs(f, require_gwcs=True))
    with pytest.raises(MC.SatstarFootprintError):
        _replace(base, 'nrca')
    assert len(_appended(_replace(base, 'merged'))) == 4


def test_module_with_no_satstar_catalog_keeps_none_of_the_rows(tmp_path,
                                                               monkeypatch, capsys):
    """Module A's exposures saw no saturated star (no catalog written), module
    B's did: every consolidated row belongs to B, so A's merge appends none --
    and says so."""
    base, _, _, pdir = _two_module_tree(tmp_path, monkeypatch)
    for fn in pdir.glob('*_nrca1_*_satstar_catalog.fits'):
        fn.unlink()
    capsys.readouterr()
    cat = _replace(base, 'nrca')
    out = capsys.readouterr().out
    assert len(cat) == 1 and not np.asarray(cat['replaced_saturated']).any()
    assert 'WARNING' in out and 'keeping none of them' in out, out
    # module B still gets its own
    assert len(_appended(_replace(base, 'nrcb'))) == 2


def _tiny_consolidated():
    return Table({'skycoord_fit': SkyCoord([RA0] * u.deg, [DEC0] * u.deg)})


def test_restrict_raises_when_the_tree_has_no_satstar_catalogs(tmp_path):
    (tmp_path / 'F212N' / 'pipeline').mkdir(parents=True)
    with pytest.raises(MC.SatstarFootprintError, match='no per-exposure'):
        MC.restrict_satstar_to_module(
            _tiny_consolidated(), 'nrca', filtername='f212n',
            basepath=str(tmp_path) + '/')


def test_restrict_raises_on_a_catalog_with_no_detector_in_its_name(tmp_path):
    pdir = tmp_path / 'F212N' / 'pipeline'
    pdir.mkdir(parents=True)
    (pdir / 'handmade_crf_m7_satstar_catalog.fits').touch()
    with pytest.raises(MC.SatstarFootprintError, match='no detector'):
        MC.restrict_satstar_to_module(
            _tiny_consolidated(), 'nrca', filtername='f212n',
            basepath=str(tmp_path) + '/')


@pytest.mark.parametrize('module', ['merged', 'mirimage', None])
def test_restrict_leaves_a_non_module_merge_alone(module, tmp_path):
    """No tree on disk at all: nothing is read, the very table comes back."""
    cat = _tiny_consolidated()
    assert MC.restrict_satstar_to_module(
        cat, module, filtername='f212n', basepath=str(tmp_path) + '/') is cat
    assert MC.restrict_satstar_to_module(
        None, 'nrca', filtername='f212n', basepath=str(tmp_path)) is None


# --- the cut reads the catalogs the consolidated cache was built from ------

def test_cut_selects_the_same_catalogs_the_consolidated_cache_was_built_from(
        tmp_path, monkeypatch):
    """``_satstar_catalogs_read_by_merge`` re-states ``load_satstar_catalog``'s
    selection (glob, iteration token, phase).  Pin them together: a stale
    token-less file is excluded, and per exposure the merged phase's catalog is
    the one read."""
    base, _, wcs, pdir = _two_module_tree(tmp_path, monkeypatch)
    frame = pdir / 'jw02221001001_02101_00001_nrca1_destreak_o001_crf.fits'
    # an older phase of the same exposure, and a stale old-scheme catalog
    _write_satstar(frame, wcs['a'], *STARS)
    older = str(frame).replace('.fits', '_m7_satstar_catalog.fits')
    (pdir / 'jw02221001001_02101_00001_nrca1_destreak_o001_crf_m12_satstar_catalog.fits'
     ).write_bytes(open(older, 'rb').read())
    (pdir / 'jw02221001001_02101_00001_nrca1_old_o001_crf_satstar_catalog.fits'
     ).write_bytes(open(older, 'rb').read())

    MC.load_satstar_catalog('f212n', target='brick', basepath=str(base) + '/',
                            phase='m7')
    cache = Table.read(base / 'catalogs' / 'f212n_consolidated_satstar_catalog.fits')
    chosen = MC._satstar_catalogs_read_by_merge('f212n', str(base) + '/',
                                                phase='m7')
    assert len(chosen) == int(cache.meta['NSATSRC']) == 4
    assert satstar_phase_selection_signature(chosen) == cache.meta['SATPHSEL']
    assert not any('_old_o001' in c or '_m12_' in c for c in chosen)


# --- forwarding -----------------------------------------------------------

def test_per_filter_merge_forwards_its_module(tmp_path, monkeypatch):
    from .test_gc_treasury_obs_scoping import _stub_combine, _write_perframe
    (tmp_path / 'catalogs').mkdir()
    _write_perframe(tmp_path, '001')
    monkeypatch.setattr(MC, 'combine_singleframe', _stub_combine([]))
    seen = []
    monkeypatch.setattr(MC, 'replace_saturated',
                        lambda cat, **k: seen.append(k.get('module')))
    MC.merge_individual_frames(
        module='nrcblong', filtername='f480m', progid='10678',
        method='dao', suffix='_basic', target='gc-treasury',
        basepath=str(tmp_path), iteration_label='m2', field='001',
        do_replace_saturated=True)
    assert seen == ['nrcblong']


class _Stop(Exception):
    pass


@pytest.mark.parametrize('module', ['nrca', 'merged'])
def test_cross_band_merge_forwards_its_module(module, monkeypatch):
    """merge_daophot -> merge_catalogs calls replace_saturated a second time
    per band; a per-module cross-band catalog needs the same cut."""
    import types
    jfilts = Table({'filterID': ['JWST/NIRCam.F212N'], 'ZeroPoint': [1.0]})
    monkeypatch.setattr(
        MC, 'SvoFps', types.SimpleNamespace(get_filter_list=lambda fac: jfilts))
    seen = {}
    monkeypatch.setattr(MC, 'flag_near_saturated', lambda tbl, **k: None)

    def _replace_stop(tbl, **k):
        seen['module'] = k.get('module')
        raise _Stop
    monkeypatch.setattr(MC, 'replace_saturated', _replace_stop)
    t = Table({'skycoord': SkyCoord([266.0] * u.deg, [-28.9] * u.deg)})
    t.meta['filter'] = 'f212n'
    with pytest.raises(_Stop):
        MC.merge_catalogs([t], catalog_type='basic', module=module,
                          ref_filter='f212n', iteration_label='m7',
                          basepath='/nowhere/')
    assert seen == {'module': module}
