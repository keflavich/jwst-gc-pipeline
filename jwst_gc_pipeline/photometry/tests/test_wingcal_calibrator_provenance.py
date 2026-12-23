"""Per-frame wing-calibrator files: always written, stamped, and pooled only
when measured the current way.

The cross-frame pool (``merge_catalogs.build_pooled_wingcal``) picks one
``*_m<N>_wingcal_calibrators.fits`` per exposure by its phase token alone.
A frame used to write the file only when it measured a bucket, so a rerun
that measured none (10678 F480M: 272 of 808 frames carry a file) left the
previous run's file in place, and the pool read it as this run's.  Every
fitted frame now writes the file (empty when it measured nothing), stamped
with ``WCMETHOD`` and the PSF model, and the pool leaves out files of another
method, and unstamped files once any stamped one exists.
"""
import builtins
import os
import time

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.photometry import merge_catalogs as MC
from jwst_gc_pipeline.photometry.wingcal import (
    CALIBRATOR_COLUMNS, HOLD_ENV, METHOD_KEY, empty_calibrator_table,
    hold_bucket_mask, split_calibrators_by_method, wingcal_hold_radius,
    wingcal_method_signature)
from jwst_gc_pipeline.reduction import saturated_star_finding as SSF

EXP1 = 'jw10678130001_02101_00001_nrcalong'
EXP2 = 'jw10678130001_02101_00002_nrcblong'
EXP3 = 'jw10678131001_02101_00001_nrcalong'
TAG = 'destreak_o130_crf_resbgsub'


def _calib(pdir, exposure, phase, ratio, method=None, psfmodel=None, n=4,
           empty=False):
    fn = pdir / f'{exposure}_{TAG}_{phase}_wingcal_calibrators.fits'
    if empty:
        t = empty_calibrator_table()
    else:
        t = Table({'rmask_px': [5], 'ratio_median': [ratio], 'n_stars': [n],
                   'ratio_madstd': [0.02]})
    if method is not None:
        t.meta[METHOD_KEY] = method
    if psfmodel is not None:
        t.meta['PSFMODEL'] = psfmodel
    t.write(fn, overwrite=True)
    return fn


@pytest.fixture
def tree(tmp_path):
    pdir = tmp_path / 'F480M' / 'pipeline'
    pdir.mkdir(parents=True)
    (tmp_path / 'catalogs').mkdir()
    return tmp_path, pdir


def test_empty_table_has_the_bucket_columns_and_round_trips(tmp_path):
    t = empty_calibrator_table()
    assert tuple(t.colnames) == CALIBRATOR_COLUMNS and len(t) == 0
    t.meta[METHOD_KEY] = 'x'
    t.write(tmp_path / 'e.fits')
    back = Table.read(tmp_path / 'e.fits')
    assert len(back) == 0 and back.meta[METHOD_KEY] == 'x'
    assert fits.getheader(tmp_path / 'e.fits', 1)[METHOD_KEY] == 'x'


def test_split_keeps_the_current_method_only():
    cur = wingcal_method_signature()
    keep, rep = split_calibrators_by_method(
        {'a': cur, 'b': None, 'c': 'wsc0', 'd': cur})
    assert keep == ['a', 'd']
    assert rep['legacy'] == ['b'] and rep['other'] == ['c']
    assert not rep['legacy_used']


def test_split_keeps_unstamped_files_when_none_is_stamped():
    keep, rep = split_calibrators_by_method({'a': None, 'b': None, 'c': 'wsc0'})
    assert keep == ['a', 'b'] and rep['legacy_used']
    keep, _ = split_calibrators_by_method({'c': 'wsc0'})
    assert keep == []


def test_pool_leaves_out_an_unstamped_file_beside_stamped_ones(tree):
    """A regenerated tree: EXP1 rewritten by the new code, EXP2 still holds
    the previous run's m7 file.  Only EXP1 is pooled, and EXP2 does not fall
    back to an earlier phase."""
    base, pdir = tree
    cur = wingcal_method_signature()
    _calib(pdir, EXP1, 'm7', 1.10, method=cur, psfmodel='STPSF+EPSFCORE')
    _calib(pdir, EXP2, 'm7', 1.50)
    _calib(pdir, EXP2, 'm6', 1.40, method=cur, psfmodel='STPSF+EPSFCORE')
    files, report = MC.select_wingcal_calibrator_files('f480m', str(base),
                                                       phase='m7')
    assert [f.split('/')[-1][:len(EXP1)] for f in files] == [EXP1]
    assert len(report['method']['legacy']) == 1
    pooled = MC.build_pooled_wingcal('f480m', basepath=str(base), phase='m7')
    assert pooled['ratio'].tolist() == [pytest.approx(1.10)]
    assert pooled.meta[METHOD_KEY] == cur
    assert pooled.meta['WCPSFMOD'] == 'STPSF+EPSFCORE:1'


def test_pool_of_a_tree_that_was_never_rerun_is_unchanged(tree):
    base, pdir = tree
    _calib(pdir, EXP1, 'm7', 1.10)
    _calib(pdir, EXP2, 'm7', 1.30)
    pooled = MC.build_pooled_wingcal('f480m', basepath=str(base), phase='m7')
    assert 1.10 < pooled['ratio'][0] < 1.30
    assert pooled['n_frames'][0] == 2
    assert pooled.meta[METHOD_KEY] == 'unstamped'


def test_pool_leaves_out_another_method(tree):
    base, pdir = tree
    cur = wingcal_method_signature()
    _calib(pdir, EXP1, 'm7', 1.10, method=cur)
    _calib(pdir, EXP2, 'm7', 1.50, method=cur + 'x')
    pooled = MC.build_pooled_wingcal('f480m', basepath=str(base), phase='m7')
    assert pooled['ratio'].tolist() == [pytest.approx(1.10)]
    assert pooled['n_frames'].tolist() == [1]


def test_empty_stamped_file_replaces_the_previous_runs_buckets(tree):
    """A rerun that measured nothing on EXP2 wrote an empty stamped file over
    the old one: EXP2 contributes no bucket, and its file still counts as
    stamped, so the unstamped EXP3 is left out too."""
    base, pdir = tree
    cur = wingcal_method_signature()
    _calib(pdir, EXP1, 'm7', 1.10, method=cur)
    _calib(pdir, EXP2, 'm7', None, method=cur, empty=True)
    _calib(pdir, EXP3, 'm7', 1.60)
    pooled = MC.build_pooled_wingcal('f480m', basepath=str(base), phase='m7')
    assert pooled['ratio'].tolist() == [pytest.approx(1.10)]
    assert pooled['n_frames'].tolist() == [1]


def test_only_empty_stamped_files_give_no_table(tree):
    base, pdir = tree
    _calib(pdir, EXP1, 'm7', None, method=wingcal_method_signature(),
           empty=True)
    _calib(pdir, EXP2, 'm7', 1.60)
    assert MC.build_pooled_wingcal('f480m', basepath=str(base),
                                   phase='m7') is None


def test_load_rebuilds_a_table_built_from_unstamped_files(tree):
    base, pdir = tree
    _calib(pdir, EXP1, 'm7', 1.10)
    _calib(pdir, EXP2, 'm7', 1.50)
    first = MC.load_pooled_wingcal('f480m', str(base), phase='m7')
    assert first['n_frames'].tolist() == [2]
    # the regeneration rewrites EXP1 (newer mtime, stamped)
    fn = _calib(pdir, EXP1, 'm7', 1.12, method=wingcal_method_signature())
    later = time.time() + 5
    os.utime(fn, (later, later))
    second = MC.load_pooled_wingcal('f480m', str(base), phase='m7')
    assert second['ratio'].tolist() == [pytest.approx(1.12)]
    assert second['n_frames'].tolist() == [1]


def test_pool_warns_when_psf_models_differ(tree, capsys):
    base, pdir = tree
    cur = wingcal_method_signature()
    _calib(pdir, EXP1, 'm7', 1.10, method=cur, psfmodel='STPSF+EPSFCORE')
    _calib(pdir, EXP2, 'm7', 1.20, method=cur, psfmodel='STPSF')
    pooled = MC.build_pooled_wingcal('f480m', basepath=str(base), phase='m7')
    assert pooled.meta['WCPSFMOD'] == 'STPSF:1,STPSF+EPSFCORE:1'
    assert 'different PSF models' in capsys.readouterr().out


def test_unreadable_file_is_left_out(tree):
    base, pdir = tree
    cur = wingcal_method_signature()
    _calib(pdir, EXP1, 'm7', 1.10, method=cur)
    (pdir / f'{EXP2}_{TAG}_m7_wingcal_calibrators.fits').write_bytes(b'')
    files, report = MC.select_wingcal_calibrator_files('f480m', str(base),
                                                       phase='m7')
    assert len(files) == 1 and len(report['method']['unreadable']) == 1


# -- the writer ---------------------------------------------------------------

FRAME = f'{EXP1}_destreak_o130_crf.fits'


def _frame(tmp_path):
    fn = tmp_path / FRAME
    fits.HDUList([fits.PrimaryHDU(header=fits.Header(
                      {'INSTRUME': 'NIRCAM', 'DETECTOR': 'NRCALONG',
                       'FILTER': 'F480M', 'PUPIL': 'CLEAR'})),
                  fits.ImageHDU(data=np.zeros((8, 8), 'float32'), name='SCI'),
                  fits.ImageHDU(data=np.zeros((8, 8), 'int32'), name='DQ')]
                 ).writeto(fn, overwrite=True)
    return str(fn)


def _calfile(fn, suffix=''):
    return fn.replace('.fits', f'{suffix}_wingcal_calibrators.fits')


def _clear_builtins(monkeypatch):
    for attr in ('satstar_wingcal_measurements', 'satstar_rejected',
                 'satstar_model', 'satstar_resid', 'satstar_flagimg'):
        monkeypatch.delattr(builtins, attr, raising=False)


def test_table_is_stamped_with_method_and_psf_model():
    hdr = fits.Header({'INSTRUME': 'NIRCAM', 'DETECTOR': 'NRCALONG',
                       'FILTER': 'F480M', 'PUPIL': 'CLEAR'})
    t = SSF.wingcal_calibrator_table(None, hdr)
    assert len(t) == 0 and tuple(t.colnames) == CALIBRATOR_COLUMNS
    assert t.meta[METHOD_KEY] == wingcal_method_signature()
    assert t.meta['PSFMODEL'] in ('STPSF', 'STPSF+EPSFCORE')
    m = Table({'rmask_px': [3], 'ratio_median': [1.05], 'n_stars': [6],
               'ratio_madstd': [0.02]})
    t = SSF.wingcal_calibrator_table(m, hdr)
    assert t['ratio_median'].tolist() == [1.05]
    assert t.meta[METHOD_KEY] == wingcal_method_signature()


@pytest.mark.parametrize('fit_result', ['none', 'table'])
def test_frame_without_calibrators_writes_an_empty_stamped_file(
        tmp_path, monkeypatch, fit_result):
    """Also when the fit found no saturated star (get_saturated_stars returns
    None), and an older run's file with buckets is replaced."""
    fn = _frame(tmp_path)
    _clear_builtins(monkeypatch)
    Table({'rmask_px': [5], 'ratio_median': [1.5], 'n_stars': [4],
           'ratio_madstd': [0.02]}).write(_calfile(fn), overwrite=True)
    monkeypatch.setattr(SSF, '_find_zeroframe_for', lambda filename: None)
    monkeypatch.setattr(
        SSF, 'get_saturated_stars',
        lambda fh, **kw: None if fit_result == 'none' else Table({'flux_fit': [1.0]}))
    SSF.remove_saturated_stars(fn, recovery_signature='off')
    back = Table.read(_calfile(fn))
    assert len(back) == 0
    assert back.meta[METHOD_KEY] == wingcal_method_signature()
    assert 'PSFMODEL' in back.meta


def test_previous_frames_buckets_are_not_written_for_the_next_frame(
        tmp_path, monkeypatch):
    """The buckets reach the writer through a builtins side channel.  A
    frame that never reaches apply_wing_selfcal must not inherit the last
    frame's."""
    fn = _frame(tmp_path)
    _clear_builtins(monkeypatch)
    builtins.satstar_wingcal_measurements = Table(
        {'rmask_px': [5], 'ratio_median': [1.5], 'n_stars': [4],
         'ratio_madstd': [0.02]})
    monkeypatch.setattr(SSF, '_find_zeroframe_for', lambda filename: None)
    monkeypatch.setattr(SSF, 'get_saturated_stars',
                        lambda fh, **kw: Table({'flux_fit': [1.0]}))
    SSF.remove_saturated_stars(fn, recovery_signature='off')
    assert len(Table.read(_calfile(fn))) == 0


def test_frame_with_calibrators_writes_them_stamped(tmp_path, monkeypatch):
    fn = _frame(tmp_path)
    _clear_builtins(monkeypatch)
    monkeypatch.setattr(SSF, '_find_zeroframe_for', lambda filename: None)

    def _fit(fh, **kw):
        builtins.satstar_wingcal_measurements = Table(
            {'rmask_px': [3, 5], 'ratio_median': [1.02, 1.08],
             'n_stars': [6, 5], 'ratio_madstd': [0.02, 0.03]})
        return Table({'flux_fit': [1.0]})
    monkeypatch.setattr(SSF, 'get_saturated_stars', _fit)
    SSF.remove_saturated_stars(fn, recovery_signature='off')
    back = Table.read(_calfile(fn))
    assert back['ratio_median'].tolist() == [1.02, 1.08]
    assert back.meta[METHOD_KEY] == wingcal_method_signature()


def test_empty_files_do_not_count_toward_the_psf_model_mix(tree, capsys):
    """A frame with no calibrator contributes no bucket, so its PSF model
    does not mix into the C(r)."""
    base, pdir = tree
    cur = wingcal_method_signature()
    _calib(pdir, EXP1, 'm7', 1.10, method=cur, psfmodel='STPSF+EPSFCORE')
    _calib(pdir, EXP2, 'm7', None, method=cur, psfmodel='STPSF', empty=True)
    pooled = MC.build_pooled_wingcal('f480m', basepath=str(base), phase='m7')
    assert pooled.meta['WCPSFMOD'] == 'STPSF+EPSFCORE:1'
    assert 'different PSF models' not in capsys.readouterr().out


def test_zero_row_measurements_without_columns_give_the_bucket_columns():
    hdr = fits.Header({'INSTRUME': 'NIRCAM', 'DETECTOR': 'NRCALONG',
                       'FILTER': 'F480M', 'PUPIL': 'CLEAR'})
    t = SSF.wingcal_calibrator_table(Table(), hdr)
    assert tuple(t.colnames) == CALIBRATOR_COLUMNS and len(t) == 0



def test_only_empty_files_do_not_reuse_a_table_on_disk(tree):
    """Every frame now writes its file, empty when it measured no calibrator.
    When every current file is empty, an older table on disk (built from
    files those empty ones replaced) is not served: the pool is rebuilt and
    comes back empty.  Before, a tree with no calibrator file at all used
    such a table as written; that fallback stays for trees with no file."""
    base, pdir = tree
    cur = wingcal_method_signature()
    old = Table({'rmask_px': [3, 5], 'ratio': [1.05, 1.11],
                 'ratio_se': [0.01, 0.01], 'n_stars_total': [9, 9],
                 'n_frames': [3, 3]})
    old.write(MC.pooled_wingcal_path(str(base), 'f480m', 'm7'),
              format='ascii.ecsv')
    assert MC.load_pooled_wingcal('f480m', str(base),
                                  phase='m7')['ratio'].tolist() == [1.05, 1.11]
    _calib(pdir, EXP1, 'm7', None, method=cur, empty=True)
    _calib(pdir, EXP2, 'm7', None, method=cur, empty=True)
    assert MC.load_pooled_wingcal('f480m', str(base), phase='m7') is None


def test_header_without_a_bandpass_is_stamped_unknown(monkeypatch):
    """Provenance never stops the satstar step: a header with no FILTER /
    PUPIL (or DETECTOR) still gives a stamped table, its filter and PSF
    model recorded as UNKNOWN, and such a frame is never held."""
    monkeypatch.setenv(HOLD_ENV, 'F480M:5')
    bare = fits.Header({'INSTRUME': 'NIRCAM'})
    t = SSF.wingcal_calibrator_table(None, bare)
    assert len(t) == 0 and tuple(t.colnames) == CALIBRATOR_COLUMNS
    assert t.meta[METHOD_KEY] == wingcal_method_signature()
    assert t.meta['WCFILT'] == 'UNKNOWN' and t.meta['PSFMODEL'] == 'UNKNOWN'
    m = Table({'rmask_px': [3, 8], 'ratio_median': [1.05, 1.2],
               'n_stars': [6, 6], 'ratio_madstd': [0.02, 0.02]})
    t = SSF.wingcal_calibrator_table(m, bare)
    assert t['ratio_median'].tolist() == [1.05, 1.2]
    assert t.meta['WCFILT'] == 'UNKNOWN'
    assert wingcal_hold_radius(None) is None
    assert hold_bucket_mask(np.array([3.0, 8.0]), None).all()
    # a bandpass but no DETECTOR: the filter is recorded, every detector's
    # PSF record is used
    t = SSF.wingcal_calibrator_table(None, fits.Header(
        {'INSTRUME': 'NIRCAM', 'FILTER': 'F480M', 'PUPIL': 'CLEAR'}))
    assert t.meta['WCFILT'] == 'F480M'
    assert t.meta['PSFMODEL'] in ('STPSF', 'STPSF+EPSFCORE')


def test_frame_without_a_bandpass_still_writes_its_file(tmp_path, monkeypatch):
    """remove_saturated_stars on a frame whose header names no bandpass (as
    the severity-drop fixtures build it) writes the empty stamped file."""
    fn = str(tmp_path / FRAME)
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(data=np.zeros((8, 8), 'float32'), name='SCI'),
                  fits.ImageHDU(data=np.zeros((8, 8), 'int32'), name='DQ')]
                 ).writeto(fn, overwrite=True)
    _clear_builtins(monkeypatch)
    monkeypatch.setattr(SSF, '_find_zeroframe_for', lambda filename: None)
    monkeypatch.setattr(SSF, 'get_saturated_stars', lambda fh, **kw: None)
    SSF.remove_saturated_stars(fn, recovery_signature='off')
    back = Table.read(_calfile(fn))
    assert len(back) == 0
    assert back.meta[METHOD_KEY] == wingcal_method_signature()
    assert back.meta['WCFILT'] == 'UNKNOWN'


def _old_table_on_disk(base):
    """A pooled table written by an earlier run, newer than every file."""
    fn = MC.pooled_wingcal_path(str(base), 'f480m', 'm7')
    Table({'rmask_px': [5], 'ratio': [1.9], 'ratio_se': [0.01],
           'n_stars_total': [99], 'n_frames': [9]}).write(
        fn, format='ascii.ecsv')
    later = time.time() + 5
    os.utime(fn, (later, later))
    return fn


@pytest.mark.parametrize('kind', ['other_method', 'unreadable'])
def test_every_file_left_out_does_not_reuse_a_table_on_disk(tree, kind):
    """Calibrator files exist but the selection leaves every one out: the
    older table on disk is not served (it was built from files the current
    run does not accept).  With no file at all it still is."""
    base, pdir = tree
    fn = _old_table_on_disk(base)
    assert MC.load_pooled_wingcal('f480m', str(base),
                                  phase='m7')['ratio'].tolist() == [1.9]
    for exp in (EXP1, EXP2):
        if kind == 'other_method':
            _calib(pdir, exp, 'm7', 1.2, method=wingcal_method_signature() + 'x')
        else:
            (pdir / f'{exp}_{TAG}_m7_wingcal_calibrators.fits').write_bytes(
                b'not a fits file')
    os.utime(fn, (time.time() + 10, time.time() + 10))
    assert MC.load_pooled_wingcal('f480m', str(base), phase='m7') is None
    assert os.path.exists(fn)


def test_pooled_table_records_what_was_left_out(tree):
    base, pdir = tree
    cur = wingcal_method_signature()
    _calib(pdir, EXP1, 'm7', 1.10, method=cur)
    _calib(pdir, EXP2, 'm7', None, method=cur, empty=True)
    _calib(pdir, EXP3, 'm7', 1.60)                       # unstamped
    _calib(pdir, 'jw10678131001_02101_00002_nrcblong', 'm7', 1.5,
           method=cur + 'x')                             # another method
    (pdir / f'jw10678131001_02101_00003_nrcalong_{TAG}_m7'
            '_wingcal_calibrators.fits').write_bytes(b'')  # unreadable
    pooled = MC.load_pooled_wingcal('f480m', str(base), phase='m7')
    assert pooled['ratio'].tolist() == [pytest.approx(1.10)]
    assert pooled.meta['NWCALSRC'] == 2
    assert pooled.meta['WCNEMPTY'] == 1
    assert pooled.meta['WCNLEGCY'] == 1
    assert pooled.meta['WCNOTHER'] == 1
    assert pooled.meta['WCNUNRD'] == 1
    back = Table.read(MC.pooled_wingcal_path(str(base), 'f480m', 'm7'),
                      format='ascii.ecsv')
    assert back.meta['WCNOTHER'] == 1


def test_pooled_unstamped_files_are_not_counted_as_left_out(tree):
    """An unstamped-only tree pools its unstamped files: none is left out."""
    base, pdir = tree
    _calib(pdir, EXP1, 'm7', 1.10)
    _calib(pdir, EXP2, 'm7', 1.20)
    pooled = MC.load_pooled_wingcal('f480m', str(base), phase='m7')
    assert pooled['n_frames'].tolist() == [2]
    assert pooled.meta['WCNLEGCY'] == 0
    assert pooled.meta['NWCALSRC'] == 2


def test_file_unreadable_at_read_is_counted_without_a_report(tree):
    """``files=`` passed with no selection report: a file that fails to read
    is still counted in WCNUNRD."""
    base, pdir = tree
    good = _calib(pdir, EXP1, 'm7', 1.10, method=wingcal_method_signature())
    bad = pdir / f'{EXP2}_{TAG}_m7_wingcal_calibrators.fits'
    bad.write_bytes(b'not a fits file')
    pooled = MC.build_pooled_wingcal('f480m', basepath=str(base), write=False,
                                     phase='m7', files=[str(good), str(bad)])
    assert pooled['ratio'].tolist() == [pytest.approx(1.10)]
    assert pooled.meta['WCNUNRD'] == 1
    assert pooled.meta['WCNOTHER'] == 0 and pooled.meta['WCNLEGCY'] == 0
