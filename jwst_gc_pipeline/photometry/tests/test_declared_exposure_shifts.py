"""Declared large per-exposure shifts and the consensus table's ceiling (#1402).

A visit that re-acquired its guide star has exposures arcseconds apart.  Written
without a declaration, one such row makes every later write to the shared table
fail.  A declaration admits exactly that exposure at that value.
"""
import importlib.util
import os

import numpy as np
import pytest
from astropy.table import Table

from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
    OffsetsTableUpdateError, seed_offsets_table_from_consensus,
    update_offsets_table)
from jwst_gc_pipeline.reduction import declared_shifts

DEC = -28.412
COSD = np.cos(np.radians(DEC))
VISIT = 'jw10678113001'
HEADER = ('Visit,Filter,Exposure,Module,Vgroup,dra_onsky_arcsec,'
          'ddec_onsky_arcsec,dec_deg,reason\n')
ROW = f'{VISIT},F770W,4,mirimage,02201,6.678,0.084,{DEC},guide star\n'
SCRIPT = os.path.join(os.path.dirname(__file__), '..', '..', '..', 'scripts',
                      'reduction', 'apply_declared_shifts.py')


@pytest.fixture(autouse=True)
def declared(tmp_path, monkeypatch):
    path = tmp_path / 'declared.csv'
    path.write_text(HEADER + ROW)
    monkeypatch.setattr(declared_shifts, 'TABLE', str(path))
    monkeypatch.delenv('ASTROM_MAX_CORRECTION_ARCSEC', raising=False)
    return path


def _corr(dra_mas, ddec_mas, exposure=4, filtername='F770W', module='mirimage',
          vgroup='02201', visit=VISIT):
    return dict(visit=visit, exposure=exposure, module=module,
                filtername=filtername, vgroup=vgroup, dra_onsky_mas=dra_mas,
                ddec_onsky_mas=ddec_mas, dec_deg=DEC, source='test')


def _write(base, *corrections):
    return seed_offsets_table_from_consensus(str(base), '10678', '113',
                                             list(corrections))


def _onsky(path, exposure=4, filtername='F770W'):
    table = Table.read(path)
    row = table[(table['Exposure'] == exposure)
                & (table['Filter'] == filtername)]
    assert len(row) == 1
    return (float(row['dra (arcsec)'][0]) * COSD,
            float(row['ddec (arcsec)'][0]))


def test_declared_shift_is_written_and_later_writes_still_work(tmp_path):
    path = _write(tmp_path, _corr(6678.0, 84.0))
    # a residual on the same exposure accumulates
    _write(tmp_path, _corr(-4.0, 1.0))
    # and an unrelated filter's write is not blocked by the large row
    _write(tmp_path, _corr(2.0, 2.0, exposure=1, filtername='F212N',
                           module='nrca1', vgroup='02101'))
    assert _onsky(path) == pytest.approx((6.674, 0.085), abs=1e-6)


@pytest.mark.parametrize('correction', [
    _corr(6678.0, 84.0, exposure=5),
    _corr(6678.0, 84.0, filtername='F2100W'),
    _corr(6678.0, 84.0, module='nrca1'),
    _corr(6678.0, 84.0, vgroup='04201'),
    _corr(6678.0, 84.0, visit='jw10678114001'),
    _corr(6678.0, 84.0, visit=1),
    _corr(-6678.0, 84.0),
    _corr(6678.0, 900.0),
    _corr(13356.0, 168.0),
], ids=['exposure', 'filter', 'module', 'vgroup', 'visit', 'int-visit',
        'sign', 'one-axis', 'doubled'])
def test_anything_but_the_declared_shift_is_refused(tmp_path, correction):
    with pytest.raises(OffsetsTableUpdateError):
        _write(tmp_path, correction)


@pytest.mark.parametrize('dra, ddec, accepted', [
    (6723.0, 129.0, True), (6633.0, 39.0, True),
    (6733.0, 84.0, False), (6623.0, 84.0, False),
    (6678.0, 139.0, False), (6678.0, 29.0, False),
])
def test_acceptance_window_is_50_mas(tmp_path, dra, ddec, accepted):
    if accepted:
        assert _onsky(_write(tmp_path, _corr(dra, ddec))) == pytest.approx(
            (dra / 1000, ddec / 1000), abs=1e-6)
    else:
        with pytest.raises(OffsetsTableUpdateError):
            _write(tmp_path, _corr(dra, ddec))


def test_raising_the_ceiling_does_not_widen_the_window(tmp_path, monkeypatch):
    monkeypatch.setenv('ASTROM_MAX_CORRECTION_ARCSEC', '1.5')
    with pytest.raises(OffsetsTableUpdateError):
        _write(tmp_path, _corr(5300.0, 84.0))


def test_a_row_cannot_drift_out_of_the_window(tmp_path):
    path = _write(tmp_path, _corr(6678.0, 84.0))
    with pytest.raises(OffsetsTableUpdateError, match='row'):
        _write(tmp_path, _corr(60.0, 0.0))
    assert _onsky(path) == pytest.approx((6.678, 0.084), abs=1e-6)


@pytest.mark.parametrize('dec', [0.0, -28.6, float('nan'), None])
def test_a_wrong_declination_is_refused(tmp_path, dec):
    with pytest.raises(OffsetsTableUpdateError):
        _write(tmp_path, dict(_corr(6678.0, 84.0), dec_deg=dec))


def test_one_exposure_cannot_take_another_declared_shift(tmp_path, declared):
    declared.write_text(HEADER + ROW + ROW.replace(',4,', ',5,')
                        .replace('6.678', '6.560'))
    with pytest.raises(OffsetsTableUpdateError):
        _write(tmp_path, _corr(6678.0, 84.0, exposure=5))


def test_applying_the_declared_shift_twice_is_refused(tmp_path):
    path = _write(tmp_path, _corr(6678.0, 84.0))
    with pytest.raises(OffsetsTableUpdateError, match='row'):
        _write(tmp_path, _corr(6678.0, 84.0))
    assert _onsky(path) == pytest.approx((6.678, 0.084), abs=1e-6)


def test_undeclared_large_row_still_blocks(tmp_path, declared):
    path = _write(tmp_path, _corr(6678.0, 84.0))
    declared.write_text(HEADER)
    with pytest.raises(OffsetsTableUpdateError):
        _write(tmp_path, _corr(2.0, 2.0, exposure=1))
    assert len(Table.read(path)) == 1


def test_update_offsets_table_stays_strict(tmp_path):
    path = _write(tmp_path, _corr(1.0, 1.0))
    with pytest.raises(OffsetsTableUpdateError):
        update_offsets_table(path, [_corr(6678.0, 84.0)], 'm2')


@pytest.mark.parametrize('text', [
    HEADER + ROW + ROW,
    HEADER + ROW.replace('6.678', 'nan'),
    HEADER + ROW.replace('guide star', ''),
    HEADER + ROW.replace(',4,', ',four,'),
    HEADER.replace(',reason', '') + ROW.replace(',guide star', ''),
], ids=['duplicate', 'non-finite', 'no-reason', 'bad-exposure', 'no-column'])
def test_unreadable_declarations_raise(declared, text):
    declared.write_text(text)
    with pytest.raises(declared_shifts.DeclaredShiftError):
        declared_shifts.load_declared_shifts()


def test_shipped_table_loads():
    shipped = os.path.join(os.path.dirname(declared_shifts.__file__),
                           'declared_exposure_shifts.csv')
    shifts = declared_shifts.load_declared_shifts(shipped)
    assert all(abs(s.dra_onsky_arcsec) < 10 for s in shifts.values())
    o113 = {s.exposure: (s.filtername, s.module, s.vgroup, s.dra_onsky_arcsec,
                         s.ddec_onsky_arcsec, s.dec_deg)
            for s in shifts.values() if s.visit == VISIT}
    assert o113 == {
        4: ('F770W', 'mirimage', '02201', 6.67829, 0.08408, -28.412),
        5: ('F770W', 'mirimage', '02201', 6.56006, 0.02843, -28.412),
        6: ('F770W', 'mirimage', '02201', 6.57983, -0.01969, -28.412)}


def _script():
    spec = importlib.util.spec_from_file_location('apply_declared_shifts',
                                                  SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_apply_script_is_dry_by_default_and_idempotent(tmp_path, capsys):
    path = _write(tmp_path, _corr(1.0, 1.0, exposure=1))
    args = ['--basepath', str(tmp_path), '--proposal-id', '10678',
            '--field', '113']
    script = _script()
    assert script.main(args) == 0
    assert len(Table.read(path)) == 1
    assert script.main(args + ['--apply']) == 0
    assert script.main(args + ['--apply']) == 0
    assert 'already in table' in capsys.readouterr().out
    assert len(Table.read(path)) == 2
    assert _onsky(path) == pytest.approx((6.678, 0.084), abs=1e-6)


def test_apply_script_refuses_a_row_without_a_visit_group(tmp_path):
    path = _write(tmp_path, _corr(450.0, 1.0, vgroup=''))
    with pytest.raises(SystemExit, match='Nothing written'):
        _script().main(['--basepath', str(tmp_path), '--proposal-id', '10678',
                        '--field', '113', '--apply'])
    assert _onsky(path) == pytest.approx((0.450, 0.001), abs=1e-6)


def test_apply_script_refuses_a_conflicting_row(tmp_path):
    path = _write(tmp_path, _corr(3.0, 1.0))
    with pytest.raises(SystemExit, match='Nothing written'):
        _script().main(['--basepath', str(tmp_path), '--proposal-id', '10678',
                        '--field', '113', '--apply'])
    assert _onsky(path) == pytest.approx((0.003, 0.001), abs=1e-6)
