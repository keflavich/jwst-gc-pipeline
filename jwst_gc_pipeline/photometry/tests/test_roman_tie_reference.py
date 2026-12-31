"""ASTROM_REFERENCE=roman_tie: checkpoints of ROMTIE frames tie to the Roman-tie list (#1468/#1469).

ROMTIE frames carry a final per-frame WCS (``reduction.roman_tie_wcs``), so the
checkpoint measures them against the list the tie was fitted to -- named, with
its sha1, by the tie table's meta -- and refuses to emit offsets-table
corrections for them.
"""
import json
import os

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.astrometry.roman_frame_tie import file_sha1
from jwst_gc_pipeline.photometry import astrometry_checkpoint as ac

from .test_visit_consensus import COSD, _exposure_table, _field, _reference_sets


def _write_reference(path, coords, mags):
    cols = [fits.Column(name='RA', format='D', array=coords.ra.deg),
            fits.Column(name='DEC', format='D', array=coords.dec.deg),
            fits.Column(name='MAG', format='E', array=np.asarray(mags, float)),
            fits.Column(name='IDX', format='K', array=np.arange(len(mags)))]
    fits.BinTableHDU.from_columns(cols).writeto(path, overwrite=True)


def _write_tie_table(basepath, filtername, ref_path, sha1='auto', mag_range=(-9.6, -6.0),
                     frames=('jw10678064001_02101_00001_nrcb1',), refused=()):
    os.makedirs(os.path.join(basepath, 'offsets'), exist_ok=True)
    n = len(frames)
    cols = dict(frame=list(frames), ra0=[266.4] * n, dec0=[-28.9] * n,
                c11=[1.0] * n, c12=[0.0] * n, c13=[0.0] * n, c21=[0.0] * n, c22=[1.0] * n, c23=[0.0] * n,
                fp_x=[[0.0, 1.0, 2.0]] * n, fp_y=[[0.0, 1.0, 2.0]] * n,
                fp_ra=[[266.4] * 3] * n, fp_dec=[[-28.9] * 3] * n)
    t = Table(cols)
    t.meta.update(reference=str(ref_path), ref_mag_range=list(mag_range), ref_parity='even',
                  refused=[dict(crf=f'{k}_destreak_o064_crf.fits', ok=False) for k in refused])
    if sha1 == 'auto':
        t.meta['reference_sha1'] = file_sha1(ref_path)
    elif sha1 is not None:
        t.meta['reference_sha1'] = sha1
    path = os.path.join(basepath, 'offsets', f'roman_frame_ties_{filtername.lower()}.ecsv')
    t.write(path, format='ascii.ecsv', overwrite=True)
    return path


@pytest.fixture
def field(tmp_path, monkeypatch):
    monkeypatch.delenv('ROMAN_FRAME_TIE_TABLE', raising=False)
    rng = np.random.default_rng(11)
    ra, dec = _field(n=400, rng=rng)
    ref_all, ref_sparse = _reference_sets(ra, dec, rng=rng)
    mags = np.full(len(ref_all), -7.0)
    mags[-50:] = -11.0                       # outside the tie window: not in the checkpoint list
    ref_path = tmp_path / 'roman_ref.fits'
    _write_reference(ref_path, ref_all, mags)
    virac2 = dict(all=SkyCoord([0.0] * u.deg, [0.0] * u.deg), sparse=ref_sparse, mag=None)
    return dict(ra=ra, dec=dec, ref_all=ref_all, ref_sparse=ref_sparse, ref_path=ref_path,
                basepath=str(tmp_path), virac2=virac2, n_in_window=len(ref_all) - 50)


def test_requested_env(monkeypatch):
    monkeypatch.delenv(ac.ASTROM_REFERENCE_ENV, raising=False)
    assert ac.roman_tie_reference_requested() is False
    monkeypatch.setenv(ac.ASTROM_REFERENCE_ENV, '')
    assert ac.roman_tie_reference_requested() is False
    monkeypatch.setenv(ac.ASTROM_REFERENCE_ENV, 'roman_tie')
    assert ac.roman_tie_reference_requested() is True
    monkeypatch.setenv(ac.ASTROM_REFERENCE_ENV, 'roman')
    with pytest.raises(ValueError, match='only accepted value'):
        ac.roman_tie_reference_requested()


def test_loader_reads_the_list_the_table_names(field):
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    r = ac.load_roman_tie_reference(field['basepath'], 'F212N', sparse_refcat=field['virac2'])
    assert r['reference_kind'] == ac.REFERENCE_KIND_ROMAN_TIE
    assert len(r['all']) == field['n_in_window']          # mag window from the table meta
    assert r['dense'] is True and r['mag'] is None
    assert r['sparse'] is field['ref_sparse']               # Gaia rows of the field refcat
    assert r['reference_sha1'] == file_sha1(field['ref_path'])
    assert r['reference_path'] == os.path.abspath(field['ref_path'])
    # no field refcat: the list is its own sparse set
    r2 = ac.load_roman_tie_reference(field['basepath'], 'F212N', sparse_refcat=None)
    assert len(r2['sparse']) == field['n_in_window']


def test_loader_honours_the_table_env(field, monkeypatch, tmp_path):
    other = tmp_path / 'elsewhere'
    path = _write_tie_table(str(other), 'F212N', field['ref_path'], mag_range=(-20, 0))
    monkeypatch.setenv('ROMAN_FRAME_TIE_TABLE', path)
    r = ac.load_roman_tie_reference(field['basepath'], 'F212N')
    assert r['reference_table'] == os.path.abspath(path)
    assert len(r['all']) == len(field['ref_all'])


def test_loader_refuses_a_changed_reference(field):
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    with fits.open(field['ref_path'], mode='update') as h:
        h[1].data['RA'][0] += 1e-6
    with pytest.raises(ValueError, match='changed after the frames were tied'):
        ac.load_roman_tie_reference(field['basepath'], 'F212N')


def test_loader_refuses_a_table_without_sha1(field):
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'], sha1=None)
    with pytest.raises(ValueError, match='does not name its reference'):
        ac.load_roman_tie_reference(field['basepath'], 'F212N')


def test_loader_refuses_a_missing_table(field):
    with pytest.raises(FileNotFoundError, match='no Roman tie table for F480M'):
        ac.load_roman_tie_reference(field['basepath'], 'F480M')


def _tables(field, dra_mas, ddec_mas, seed=500):
    ra = field['ra'] + dra_mas / 3.6e6 / COSD
    dec = field['dec'] + ddec_mas / 3.6e6
    return [_exposure_table(ra, dec, exposure=e, filtername='F212N', rng=np.random.default_rng(seed + e))
            for e in range(1, 5)]


def test_m2_offset_on_romtie_frames_fails_instead_of_correcting(field, tmp_path):
    """The control (no reference_kind = VIRAC2) emits the bulk correction; the same tie against the
    Roman-tie list is a FAILURE with no correction, since an offsets row cannot move a ROMTIE frame."""
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    roman = ac.load_roman_tie_reference(field['basepath'], 'F212N', sparse_refcat=field['virac2'])
    control = dict(all=roman['all'], sparse=roman['sparse'], mag=None, dense=True, sigma_pred_mas=None)
    tables = _tables(field, 15.0, -9.0)
    rec_c = ac.run_visit_checkpoint(tables, 'm2', refcat=control, filtername='F212N',
                                    record_dir=str(tmp_path / 'ctl'), context='control')
    assert len(rec_c['corrections']) == 1 and not rec_c['failures']

    rec = ac.run_visit_checkpoint(tables, 'm2', refcat=roman, filtername='F212N',
                                  record_dir=str(tmp_path / 'rom'), context='romtie')
    assert rec['corrections'] == []
    assert rec['passed'] is False
    assert len(rec['failures']) == 1
    assert 'ROMTIE frames' in rec['failures'][0] and 're-measure the Roman frame tie' in rec['failures'][0]
    rt = rec['visits'][0]['reference_tie']
    assert rt['reference_kind'] == ac.REFERENCE_KIND_ROMAN_TIE
    assert rt['reference_sha1'] == roman['reference_sha1']
    assert rt['dra_mas'] == pytest.approx(-15.0, abs=3.0)
    with open(rec['record_path']) as fh:
        assert json.load(fh)['corrections'] == []


def test_m2_romtie_frames_on_the_list_pass(field, tmp_path):
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    roman = ac.load_roman_tie_reference(field['basepath'], 'F212N', sparse_refcat=field['virac2'])
    rec = ac.run_visit_checkpoint(_tables(field, 0.0, 0.0), 'm2', refcat=roman, filtername='F212N',
                                  record_dir=str(tmp_path), context='romtie')
    assert rec['passed'] is True and rec['corrections'] == [] and rec['failures'] == []
    assert rec['visits'][0]['reference_tie']['off_mas'] < 1.0


def test_frozen_stage_refuses_to_compare_across_references(field, tmp_path):
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    roman = ac.load_roman_tie_reference(field['basepath'], 'F212N', sparse_refcat=field['virac2'])
    rdir = str(tmp_path / 'rec')
    tables = _tables(field, 0.0, 0.0)
    assert ac.run_visit_checkpoint(tables, 'm2', refcat=roman, filtername='F212N', record_dir=rdir,
                                   context='m2')['passed']
    same = ac.run_visit_checkpoint(tables, 'm3', refcat=roman, filtername='F212N', record_dir=rdir,
                                   context='m3 roman')
    assert same['passed'] is True and not same['failures']

    # VIRAC2 6 mas off the Roman list: compared, that would read as a 6 mas MOVE since m2
    shifted = SkyCoord(roman['all'].ra + (6.0 / 3.6e6 / COSD) * u.deg, roman['all'].dec)
    virac = dict(all=shifted, sparse=roman['sparse'], mag=None, dense=True, sigma_pred_mas=None)
    rec = ac.run_visit_checkpoint(tables, 'm3', refcat=virac, filtername='F212N', record_dir=rdir,
                                  context='m3 virac')
    assert rec['passed'] is False
    assert [f for f in rec['failures'] if 'not comparable' in f] == rec['failures']
    assert rec['visits'][0]['reference_tie']['m2_reference_mismatch']

    other = dict(roman, reference_sha1='0' * 40)
    rec = ac.run_visit_checkpoint(tables, 'm3', refcat=other, filtername='F212N', record_dir=rdir,
                                  context='m3 other list')
    assert any('different Roman-tie reference files' in f for f in rec['failures'])


def test_mismatch_rule():
    v, r = ac.REFERENCE_KIND_VIRAC2, ac.REFERENCE_KIND_ROMAN_TIE
    assert ac.roman_tie_reference_mismatch(None, dict(reference_kind=r)) is None
    assert ac.roman_tie_reference_mismatch((v, None), dict(reference_kind=v)) is None
    assert ac.roman_tie_reference_mismatch((ac.REFERENCE_KIND_JWST_CONSENSUS, None),
                                           dict(reference_kind=v)) is None   # not this rule's business
    assert 'not comparable' in ac.roman_tie_reference_mismatch((r, 'a'), dict(reference_kind=v))
    assert 'not comparable' in ac.roman_tie_reference_mismatch((v, None), dict(reference_kind=r, reference_sha1='a'))
    assert ac.roman_tie_reference_mismatch((r, 'a'), dict(reference_kind=r, reference_sha1='a')) is None
    assert 'different' in ac.roman_tie_reference_mismatch((r, 'a'), dict(reference_kind=r, reference_sha1='b'))


# ---------------------------------------------------------------------------
# cataloging call sites
# ---------------------------------------------------------------------------

def _write_cat(path, coords):
    t = Table()
    t['skycoord'] = coords
    t['flux_fit'] = np.ones(len(coords))
    t.write(path, overwrite=True)
    return str(path)


def test_stage_checkpoint_hands_the_roman_list_to_the_visit_checkpoint(field, tmp_path, monkeypatch):
    from types import SimpleNamespace
    from jwst_gc_pipeline.photometry import cataloging
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    seen = {}

    def fake_run(tables, stage, refcat=None, **kw):
        seen['refcat'] = refcat
        return dict(passed=True, failures=[], corrections=[], record_path=None)

    monkeypatch.setattr(ac, 'run_visit_checkpoint', fake_run)
    monkeypatch.setenv('ASTROM_SATSTAR_CONSENSUS', '0')
    fn = _write_cat(tmp_path / 'f212n_nrcb1_m3.fits', field['ref_all'][:10])
    opts = SimpleNamespace(proposal_id=None, field=None, target=None)
    cache = {'refcat': field['virac2']}
    monkeypatch.setenv(ac.ASTROM_REFERENCE_ENV, 'roman_tie')
    cataloging._measure_stage_checkpoint([fn], 'm3', 'merged', 'F212N', field['basepath'], field['basepath'],
                                         opts, cache, '', '', False)
    assert seen['refcat']['reference_kind'] == ac.REFERENCE_KIND_ROMAN_TIE
    assert seen['refcat']['sparse'] is field['ref_sparse']
    assert cache['refcat'] is field['virac2']                 # the shared VIRAC2 entry is untouched
    assert ('roman_tie', 'F212N') in cache

    monkeypatch.delenv(ac.ASTROM_REFERENCE_ENV)
    cataloging._measure_stage_checkpoint([fn], 'm3', 'merged', 'F212N', field['basepath'], field['basepath'],
                                         opts, {'refcat': field['virac2']}, '', '', False)
    assert seen['refcat'] is field['virac2']


def test_crossfilter_anchor_uses_the_roman_list_and_refuses_two_lists(field, tmp_path, monkeypatch):
    from jwst_gc_pipeline.photometry import cataloging
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    _write_tie_table(field['basepath'], 'F480M', field['ref_path'])
    seen = {}
    monkeypatch.setattr(ac, 'run_crossfilter_checkpoint',
                        lambda catalogs, refcat=None, **kw: seen.update(refcat=refcat))
    paths = {f: _write_cat(tmp_path / f'{f}.fits', field['ref_all'][:10]) for f in ('F212N', 'F480M')}
    monkeypatch.setenv(ac.ASTROM_REFERENCE_ENV, 'roman_tie')
    cataloging._run_crossfilter_astrom_checkpoint(paths, field['basepath'], field['basepath'],
                                                  {'refcat': field['virac2']})
    assert seen['refcat']['reference_kind'] == ac.REFERENCE_KIND_ROMAN_TIE

    other = tmp_path / 'other_ref.fits'
    _write_reference(other, field['ref_all'][:-1], np.full(len(field['ref_all']) - 1, -7.0))
    _write_tie_table(field['basepath'], 'F480M', other)
    with pytest.raises(ValueError, match='different reference files'):
        cataloging._run_crossfilter_astrom_checkpoint(paths, field['basepath'], field['basepath'],
                                                      {'refcat': field['virac2']})

    monkeypatch.delenv(ac.ASTROM_REFERENCE_ENV)
    cataloging._run_crossfilter_astrom_checkpoint(paths, field['basepath'], field['basepath'],
                                                  {'refcat': field['virac2']})
    assert seen['refcat'] is field['virac2']


def test_m2_subfloor_exposure_residual_on_romtie_frames_is_recorded_not_failed(field, tmp_path):
    """One exposure 3 mas off its visit: above the 2 mas consensus tolerance, below the gc-treasury
    4 mas m2 floor.  Production passes it as sub-floor; the ROMTIE conversion must not fail it."""
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    roman = ac.load_roman_tie_reference(field['basepath'], 'F212N', sparse_refcat=field['virac2'])
    tables = _tables(field, 0.0, 0.0)
    t3 = _tables(field, 3.0, 0.0)[2]
    tables[2] = t3
    floored = ac.run_visit_checkpoint(tables, 'm2', refcat=roman, filtername='F212N', target='gc-treasury',
                                      record_dir=str(tmp_path / 'floored'), context='romtie floor')
    nofloor = ac.run_visit_checkpoint(tables, 'm2', refcat=roman, filtername='F212N', target=None,
                                      record_dir=str(tmp_path / 'nofloor'), context='romtie no floor')
    # without a floor the residual is a real ROMTIE failure (the control for the floored run)
    assert nofloor['passed'] is False and any('ROMTIE frames' in f for f in nofloor['failures'])
    assert floored['corrections'] == []
    assert not [f for f in floored['failures'] if 'ROMTIE frames' in f]
    sub = floored['roman_tie_subfloor_residuals']
    assert len(sub) >= 1 and all(c.get('exposure') is not None for c in sub)


def test_m2_bulk_on_romtie_frames_fails_even_under_the_floor(field, tmp_path):
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    roman = ac.load_roman_tie_reference(field['basepath'], 'F212N', sparse_refcat=field['virac2'])
    rec = ac.run_visit_checkpoint(_tables(field, 3.0, 0.0), 'm2', refcat=roman, filtername='F212N',
                                  target='gc-treasury', record_dir=str(tmp_path), context='romtie bulk')
    assert rec['passed'] is False
    assert any('the visit bulk' in f and 'ROMTIE frames' in f for f in rec['failures'])


def _romtie_frame(path, key=None, rid=None, ref_sha1=None):
    hdr = fits.Header()
    if key is not None:
        hdr['ROMTIE'] = True
        hdr['ROMTIEID'] = rid
        if ref_sha1 is not None:
            hdr['ROMTIREF'] = ref_sha1
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.zeros((2, 2)), header=hdr, name='SCI')]).writeto(path)
    return str(path)


def _cat_for(path, crf):
    t = Table(dict(x=[1.0]))
    t.write(path, overwrite=True)
    with fits.open(path, mode='update') as h:
        h[1].header['FILENAME'] = crf
    return str(path)


def test_frame_provenance(field, tmp_path):
    from jwst_gc_pipeline.reduction.roman_tie_wcs import row_id
    keys = ['jw10678064001_02101_00001_nrcb1', 'jw10678064001_02101_00001_nrcb2']
    tab = _write_tie_table(field['basepath'], 'F212N', field['ref_path'], frames=keys,
                           refused=['jw10678064001_02101_00001_nrcb3'])
    roman = ac.load_roman_tie_reference(field['basepath'], 'F212N')
    rows = {str(r['frame']): row_id(r) for r in Table.read(tab)}
    sha = roman['reference_sha1']
    d = tmp_path / 'pipe'
    d.mkdir()

    def crf(k, **kw):
        return _romtie_frame(d / f'{k}_destreak_o064_crf.fits', **kw)

    good = [_cat_for(tmp_path / 'c1.fits', crf(keys[0], key=keys[0], rid=rows[keys[0]], ref_sha1=sha)),
            _cat_for(tmp_path / 'c2.fits', crf(keys[1], key=keys[1], rid=rows[keys[1]], ref_sha1=sha)),
            _cat_for(tmp_path / 'c3.fits', crf('jw10678064001_02101_00001_nrcb3'))]     # refused: untied, OK
    assert ac.roman_tie_frame_problems(good, roman) == []

    (d / f'{keys[1]}_destreak_o064_crf.fits').unlink()
    crf(keys[1], key=keys[1], rid=rows[keys[1]], ref_sha1='0' * 40)
    assert any('reference sha1' in p for p in ac.roman_tie_frame_problems(good, roman))

    (d / f'{keys[1]}_destreak_o064_crf.fits').unlink()
    crf(keys[1], key=keys[1], rid='abcdefabcdef', ref_sha1=sha)
    assert any('the table row is' in p for p in ac.roman_tie_frame_problems(good, roman))

    (d / f'{keys[1]}_destreak_o064_crf.fits').unlink()
    crf(keys[1])                                                   # has a row, never tied
    assert any('carries no Roman tie' in p for p in ac.roman_tie_frame_problems(good, roman))

    stray = _cat_for(tmp_path / 'c4.fits', crf('jw10678064001_02101_00001_nrcb4'))
    assert any('not refused' in p for p in ac.roman_tie_frame_problems([stray], roman))


def test_frame_provenance_failures_fail_the_checkpoint(field, tmp_path):
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    roman = ac.load_roman_tie_reference(field['basepath'], 'F212N', sparse_refcat=field['virac2'])
    bad = dict(roman, romtie_frame_problems=['jw10678064001_02101_00001_nrcb1: carries no Roman tie'])
    rec = ac.run_visit_checkpoint(_tables(field, 0.0, 0.0), 'm3', refcat=bad, filtername='F212N',
                                  record_dir=str(tmp_path), context='prov')
    assert rec['passed'] is False
    assert any('Roman-tie frame provenance' in f for f in rec['failures'])


def test_correction_actionable_rule():
    bulk = dict(source='m2 ' + ac.REFERENCE_TIE_SOURCE_SUFFIX, dra_onsky_mas=0.1, ddec_onsky_mas=0.0)
    small = dict(source='exposure consensus', exposure=3, dra_onsky_mas=3.0, ddec_onsky_mas=0.0)
    big = dict(source='exposure consensus', exposure=3, dra_onsky_mas=3.0, ddec_onsky_mas=3.0)
    assert ac.roman_tie_correction_actionable(bulk, 4.0) is True          # bulk never floored
    assert ac.roman_tie_correction_actionable(small, 4.0) is False
    assert ac.roman_tie_correction_actionable(big, 4.0) is True           # 4.24 mas
    for bad in (dict(small, dra_onsky_mas=float('nan')), dict(small, ddec_onsky_mas=None),
                {k: v for k, v in small.items() if k != 'dra_onsky_mas'}):
        assert ac.roman_tie_correction_actionable(bad, 4.0) is True       # unreadable is not sub-floor
    assert ac._onsky_mas(dict(x=None), 'x') != ac._onsky_mas(dict(x=None), 'x')   # NaN, no TypeError


def test_stage_checkpoint_passes_frame_problems_to_the_visit_checkpoint(field, tmp_path, monkeypatch):
    """The provenance check must reach run_visit_checkpoint under roman_tie (and only then)."""
    from types import SimpleNamespace
    from jwst_gc_pipeline.photometry import cataloging
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'])
    seen = {}

    def fake_run(tables, stage, refcat=None, **kw):
        seen['refcat'] = refcat
        return dict(passed=True, failures=[], corrections=[], record_path=None)

    monkeypatch.setattr(ac, 'run_visit_checkpoint', fake_run)
    monkeypatch.setenv('ASTROM_SATSTAR_CONSENSUS', '0')
    d = tmp_path / 'pipe'
    d.mkdir()
    stem = 'jw10678064001_02101_00001_nrcb1'
    crf = _romtie_frame(d / f'{stem}_destreak_o064_crf.fits')                 # has a row, never tied
    fn = str(tmp_path / 'f212n_nrcb1_m3.fits')
    _write_cat(fn, field['ref_all'][:10])
    with fits.open(fn, mode='update') as h:
        h[1].header['FILENAME'] = crf
    opts = SimpleNamespace(proposal_id=None, field=None, target=None)
    monkeypatch.setenv(ac.ASTROM_REFERENCE_ENV, 'roman_tie')
    cache = {'refcat': field['virac2']}
    cataloging._measure_stage_checkpoint([fn], 'm3', 'merged', 'F212N', field['basepath'], field['basepath'],
                                         opts, cache, '', '', False)
    probs = seen['refcat']['romtie_frame_problems']
    assert len(probs) == 1 and 'carries no Roman tie' in probs[0]
    assert 'romtie_frame_problems' not in cache[('roman_tie', 'F212N')]    # per-call copy, cache untouched
    monkeypatch.delenv(ac.ASTROM_REFERENCE_ENV)
    cataloging._measure_stage_checkpoint([fn], 'm3', 'merged', 'F212N', field['basepath'], field['basepath'],
                                         opts, {'refcat': field['virac2']}, '', '', False)
    assert 'romtie_frame_problems' not in seen['refcat']


def test_frame_provenance_other_branches(field, tmp_path):
    keys = ['jw10678064001_02101_00001_nrcb1']
    _write_tie_table(field['basepath'], 'F212N', field['ref_path'], frames=keys)
    roman = ac.load_roman_tie_reference(field['basepath'], 'F212N')
    d = tmp_path / 'pipe'
    d.mkdir()
    stray = 'jw10678064001_02101_00001_nrcb4'
    tied_no_row = _cat_for(tmp_path / 'a.fits', _romtie_frame(d / f'{stray}_destreak_o064_crf.fits', key=stray,
                                                              rid='abcdefabcdef', ref_sha1=roman['reference_sha1']))
    assert any('has no row for it' in p for p in ac.roman_tie_frame_problems([tied_no_row], roman))
    nofile = Table(dict(x=[1.0]))
    nofile.write(tmp_path / 'b.fits')
    assert any('no FILENAME header' in p for p in ac.roman_tie_frame_problems([str(tmp_path / 'b.fits')], roman))
    gone = _cat_for(tmp_path / 'c.fits', str(d / f'{keys[0]}_destreak_o064_crf.fits'))     # never written
    assert any('not found' in p for p in ac.roman_tie_frame_problems([gone], roman))
