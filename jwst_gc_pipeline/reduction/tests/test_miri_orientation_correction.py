"""Tests for the MIRI in-frame orientation correction (#1435).

Hermetic: synthetic GWCS frames built the way assign_wcs builds them (as in
test_roll_correction.py), so adjust_wcs, the verification and the SIP sync
run for real without CRDS or data.
"""
import shutil

import numpy as np
import pytest
from astropy.io import fits

from jwst_gc_pipeline.reduction import miri_orientation_correction as moc
from jwst_gc_pipeline.reduction import roll_correction as rc

DIST = 'jwst_miri_distortion_0142.asdf'
MIRI_V = dict(v2_ref=-453.6, v3_ref=-373.8)


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    for var in ('MIRI_ORIENTATION_ARCSEC', 'MIRI_ORIENTATION_CORRECTION',
                'ROLL_CORRECTION_ARCSEC', 'ROLL_CORRECTION'):
        monkeypatch.delenv(var, raising=False)


# --------------------------------------------------------------------------
# table lookup

def _table(tmp_path, rows):
    p = tmp_path / 'ornt.csv'
    lines = ['# comment', ','.join(moc.TABLE_COLUMNS)]
    lines += [','.join(str(r.get(c, '')) for c in moc.TABLE_COLUMNS) for r in rows]
    p.write_text('\n'.join(lines) + '\n')
    return str(p)


def _trow(program='1266', observation='*', visit='*', filt='*', value=52.0, **kw):
    r = dict(program=program, observation=observation, visit=visit, filter=filt,
             distortion_ref=DIST, carries_roll='no', correction_arcsec=value,
             correction_err_arcsec=1.0, reference='VIRAC2', source='test')
    r.update(kw)
    return r


def test_shipped_table_parses_and_holds_the_measured_programs():
    rows = moc.load_table()
    assert {r['program'] for r in rows} == {'10678', '1266', '3571'}
    assert all(r['distortion_ref'] == DIST for r in rows)
    got = {p: moc.resolve_orientation_row(p, '004', '001', 'F770W')
           for p in ('10678', '1266', '3571')}
    assert got['10678']['correction_arcsec'] == 50.0 and got['10678']['carries_roll'] == 'yes'
    assert got['1266']['correction_arcsec'] == 52.0 and got['1266']['carries_roll'] == 'no'
    assert got['3571']['correction_arcsec'] == 60.9 and got['3571']['carries_roll'] == 'no'
    assert all(r['scale_ppm'] == 0.0 for r in got.values())
    # the filters with a measured scale keep their program's rotation
    for prog, filt, arcsec, ppm in (('3571', 'F1000W', 60.9, -558.0), ('3571', 'F1280W', 60.9, -554.0),
                                    ('3571', 'F1500W', 60.9, -480.0), ('1266', 'F1130W', 52.0, -489.0)):
        row = moc.resolve_orientation_row(prog, '005', '001', filt)
        assert (row['correction_arcsec'], row['scale_ppm']) == (arcsec, ppm)
        assert row['distortion_ref'] == DIST and row['carries_roll'] == 'no'
    # a filter whose scale was not measured in that program gets none
    assert moc.resolve_orientation_row('1266', '004', '001', 'F1280W')['scale_ppm'] == 0.0
    # no all-MIRI wildcard row: a program not measured gets nothing
    assert moc.resolve_orientation_row('2221', '002', '001', 'F2550W') is None
    assert moc.resolve_orientation_row(None, '002') is None


def test_most_specific_row_wins(tmp_path):
    t = _table(tmp_path, [_trow(value=52.0), _trow(observation='004', value=40.0),
                          _trow(observation='004', filt='F560W', value=30.0)])
    assert moc.resolve_orientation_row('1266', '008', '001', 'F770W', table=t)['correction_arcsec'] == 52.0
    assert moc.resolve_orientation_row('1266', '4', '001', 'F770W', table=t)['correction_arcsec'] == 40.0
    assert moc.resolve_orientation_row('1266', '004', '001', 'f560w', table=t)['correction_arcsec'] == 30.0
    assert moc.resolve_orientation_row('jw01266', '004', '001', 'F560W', table=t)['correction_arcsec'] == 30.0


def test_env_override_is_unscoped(monkeypatch):
    monkeypatch.setenv('MIRI_ORIENTATION_ARCSEC', '-7.5')
    row = moc.resolve_orientation_row('9999', '001')
    assert row['correction_arcsec'] == -7.5
    assert row['distortion_ref'] == '*' and row['carries_roll'] == '*'
    assert row['scale_ppm'] == 0.0


def test_enabled_by_default(monkeypatch):
    assert moc.correction_enabled()
    monkeypatch.setenv('MIRI_ORIENTATION_CORRECTION', '0')
    assert not moc.correction_enabled()


# --------------------------------------------------------------------------
# apply plan on bare headers

def _hdrs(rolled=False, distortion=DIST, **sci):
    h0 = fits.Header()
    h0['INSTRUME'] = 'MIRI'
    if distortion is not None:
        h0['R_DISTOR'] = f'crds://{distortion}'
    h = fits.Header()
    if rolled:
        h['ROLLCORR'] = True
        h['ROLLARC'] = 18.5
    for k, v in sci.items():
        h[k] = v
    return h0, h


ROW_NO = dict(correction_arcsec=52.0, distortion_ref=DIST, carries_roll='no', source='t')
ROW_SCALE = dict(ROW_NO, scale_ppm=-489.0)
ROW_YES = dict(correction_arcsec=50.0, distortion_ref=DIST, carries_roll='yes', source='t')


def test_plan_verdicts():
    assert moc.orientation_apply_plan(*_hdrs(), None)[0] == moc.ORNT_SKIP_NO_ROW
    assert moc.orientation_apply_plan(*_hdrs(), ROW_NO)[0] == moc.ORNT_APPLY
    assert moc.orientation_apply_plan(*_hdrs(rolled=True), ROW_YES)[0] == moc.ORNT_APPLY
    done = _hdrs(ORNTCORR=True, ORNTARC=52.0, RAOFFSET=0.1)
    assert moc.orientation_apply_plan(*done, ROW_NO)[0] == moc.ORNT_SKIP_CURRENT
    done = _hdrs(ORNTCORR=True, ORNTARC=52.0, ORNTSCL=-489.0, RAOFFSET=0.1)
    assert moc.orientation_apply_plan(*done, ROW_SCALE)[0] == moc.ORNT_SKIP_CURRENT


@pytest.mark.parametrize('hdrs, row, match', [
    (_hdrs(ORNTPEND=True), ROW_NO, 'pending'),
    (_hdrs(ORNTCORR=True, ORNTARC=40.0), ROW_NO, 'Regenerate'),
    (_hdrs(ORNTCORR=True, ORNTARC=52.0), None, 'no row'),
    (_hdrs(ORNTCORR=True, ORNTARC=52.0), ROW_SCALE, 'Regenerate'),      # older frame, no scale
    (_hdrs(ORNTCORR=True, ORNTARC=52.0, ORNTSCL=-489.0), ROW_NO, 'Regenerate'),
    (_hdrs(RAOFFSET=0.2, DEOFFSET=0.0), ROW_NO, 'before the shift'),
    (_hdrs(distortion='jwst_miri_distortion_0200.asdf'), ROW_NO, 'R_DISTOR'),
    (_hdrs(distortion=None), ROW_NO, 'R_DISTOR=missing'),
    (_hdrs(rolled=True), ROW_NO, 'unrolled'),
    (_hdrs(), ROW_YES, 'carries no roll'),
])
def test_plan_refuses_irreconcilable_state(hdrs, row, match):
    with pytest.raises(moc.MiriOrientationError, match=match):
        moc.orientation_apply_plan(*hdrs, row)


def test_plan_explicit_zero_roll_counts_as_unrolled():
    h0, h = _hdrs(ROLLCORR=True, ROLLARC=0.0)
    assert moc.orientation_apply_plan(h0, h, ROW_NO)[0] == moc.ORNT_APPLY


# --------------------------------------------------------------------------
# synthetic dithered MIRI visit

def _miri_frame(path, ra_ref, dec_ref, program='1266', observation='004',
                filt='F770W', distortion=DIST):
    from astropy import coordinates as coord
    from astropy import units as u
    from astropy.modeling import models as M
    from gwcs import coordinate_frames as cf
    from gwcs import wcs as gw
    from jwst.assign_wcs import pointing
    from jwst.datamodels import ImageModel

    m = ImageModel((64, 64))
    m.meta.instrument.name = 'MIRI'
    m.meta.instrument.detector = 'MIRIMAGE'
    m.meta.instrument.filter = filt
    m.meta.observation.program_number = program
    m.meta.observation.observation_number = observation
    m.meta.observation.visit_number = '001'
    wi = m.meta.wcsinfo
    wi.v2_ref, wi.v3_ref, wi.roll_ref = MIRI_V['v2_ref'], MIRI_V['v3_ref'], 250.3
    wi.ra_ref, wi.dec_ref = ra_ref, dec_ref
    wi.v3yangle, wi.vparity = 4.45, -1
    det2v = ((M.Shift(-32) & M.Shift(-32)) | (M.Scale(0.11) & M.Scale(0.11))
             | (M.Shift(wi.v2_ref) & M.Shift(wi.v3_ref)))
    frames = [cf.Frame2D(name=n, axes_order=(0, 1), unit=un) for n, un in
              (('detector', (u.pix, u.pix)), ('v2v3', (u.arcsec, u.arcsec)),
               ('v2v3vacorr', (u.arcsec, u.arcsec)))]
    world = cf.CelestialFrame(reference_frame=coord.ICRS(), name='world')
    m.meta.wcs = gw.WCS([(frames[0], det2v), (frames[1], M.Identity(2)),
                         (frames[2], pointing.v23tosky(m)), (world, None)])
    m.meta.wcs.bounding_box = ((-0.5, 63.5), (-0.5, 63.5))
    m.save(str(path))
    with fits.open(path, mode='update') as h:
        h['SCI'].header['RA_REF'] = ra_ref
        h['SCI'].header['DEC_REF'] = dec_ref
        if distortion is not None:
            h[0].header['R_DISTOR'] = f'crds://{distortion}'
    return str(path)


#: three dithers, ~25" apart, as in a 10678 tile
DITHERS = [(0.0, 0.0), (5.4, 24.2), (-5.4, -24.2)]
RA0, DEC0 = 266.85, -28.34


def _visit(tmp_path, prefix='jw01266004001', program='1266', filt='F770W', group='02101', **kw):
    out = []
    for i, (dx, dy) in enumerate(DITHERS, start=1):
        ra = RA0 + dx / 3600.0 / np.cos(np.radians(DEC0))
        dec = DEC0 + dy / 3600.0
        cal = _miri_frame(tmp_path / f'{prefix}_{group}_{i:05d}_mirimage_cal.fits', ra, dec,
                          program=program, filt=filt, **kw)
        align = cal.replace('_cal.fits', '_align.fits')
        shutil.copyfile(cal, align)
        out.append(align)
    return out


def _sky(fn):
    from jwst.datamodels import ImageModel
    yy, xx = np.mgrid[0:64:8, 0:64:8]
    return np.array(ImageModel(fn).meta.wcs(xx.ravel(), yy.ravel()))


def _dev_mas(a, b):
    return np.hypot((a[0] - b[0]) * np.cos(np.radians(b[1])), a[1] - b[1]) * 3.6e6


def test_visit_pivot_is_the_mean_reference_point_of_the_filter(tmp_path):
    frames = _visit(tmp_path)
    _visit(tmp_path, filt='F560W', group='04101')     # same visit, other filter
    ra, dec, n = moc.visit_pivot_sky(frames[0])
    assert n == 3
    # unit-vector mean: within 1 mas of the planar dither center
    assert _dev_mas((ra, dec), (RA0, DEC0)) < 1.0


def test_visit_pivot_refuses_without_siblings(tmp_path):
    fn = _miri_frame(tmp_path / 'jw01266004001_02101_00001_mirimage_align.fits', RA0, DEC0)
    with pytest.raises(moc.MiriOrientationError, match='visit pivot'):
        moc.visit_pivot_sky(fn)


def test_visit_rotates_rigidly_about_the_shared_pivot(tmp_path):
    frames = _visit(tmp_path)
    before = [_sky(f) for f in frames]
    for f in frames:
        assert moc.ensure_miri_orientation_before_shift(f, verbose=False) == moc.ORNT_APPLY
    for f, b in zip(frames, before):
        after = _sky(f)
        expect = rc.rotation_about_pivot(b[0], b[1], RA0, DEC0, 52.0)
        assert _dev_mas(after, expect).max() < 0.05          # one rotation for the visit
        h = fits.getheader(f, ('SCI', 1))
        assert h[moc.MARKER] is True and h['ORNTARC'] == 52.0 and h[moc.PENDING] is False
        assert h['ORNTPVN'] == 3 and h['ORNTDIST'] == DIST and h['SIPGWMAX'] < 0.05
        assert h['ORNTPVRA'] == pytest.approx(RA0) and h['ORNTPVDE'] == pytest.approx(DEC0)
    # the dithers moved: own-center rotation would have left their centers in place
    ref_moved = [_dev_mas(_sky(f)[:, 36:37], b[:, 36:37]).item() for f, b in zip(frames[1:], before[1:])]
    assert min(ref_moved) > 5.0
    # idempotent
    s1 = _sky(frames[0])
    assert moc.ensure_miri_orientation_before_shift(frames[0], verbose=False) == moc.ORNT_SKIP_CURRENT
    assert np.array_equal(_sky(frames[0]), s1)


def test_array_center_pixel():
    assert moc.array_center_pixel() == (515.5, 511.5)
    assert moc.array_center_pixel(485, 481) == (31.5, 31.5)


def test_filter_scale_shrinks_each_frame_about_the_array_center(tmp_path):
    """F1130W of 1266: the visit rotation, then 1 - 489 ppm about the array center,
    which the subarray origin puts at pixel (40, 24), off the reference pixel (32, 32)."""
    from jwst.datamodels import ImageModel
    yy, xx = np.mgrid[0:64:8, 0:64:8]
    for f in _visit(tmp_path, filt='F1130W'):
        with fits.open(f, mode='update') as hdul:
            hdul[0].header['SUBSTRT1'] = 477
            hdul[0].header['SUBSTRT2'] = 489
        center = moc.array_center_pixel(477, 489)
        assert center == (39.5, 23.5)
        before, c0 = _sky(f), np.array(ImageModel(f).meta.wcs(*center))
        assert moc.ensure_miri_orientation_before_shift(f, verbose=False) == moc.ORNT_APPLY
        after, c1 = _sky(f), np.array(ImageModel(f).meta.wcs(*center))
        rot = np.array(rc.rotation_about_pivot(*before, RA0, DEC0, 52.0))
        c = np.array(rc.rotation_about_pivot(*c0, RA0, DEC0, 52.0))
        assert _dev_mas(c1, c) < 0.05                   # the array center only rotates
        cosd = np.cos(np.radians(c[1]))
        off, pos = ((d * [[cosd], [1.0]]) for d in (after - rot, rot - c[:, None]))
        assert np.abs(off + 489e-6 * pos).max() * 3.6e6 < 0.05
        assert np.hypot(*off).max() * 3.6e6 > 2.0
        h = fits.getheader(f, ('SCI', 1))
        assert h['ORNTSCL'] == -489.0 and h['ORNTARC'] == 52.0 and h['SIPGWMAX'] < 0.05
        assert moc.ensure_miri_orientation_before_shift(f, verbose=False) == moc.ORNT_SKIP_CURRENT


def test_a_wrong_scaling_is_not_written(tmp_path, monkeypatch):
    from jwst_gc_pipeline.reduction import distortion_scale_correction as dsc
    fn = _visit(tmp_path, filt='F1130W')[0]
    before = _sky(fn)
    monkeypatch.setattr(moc, 'scaled_wcs', lambda w, ppm, **kw: dsc.scaled_wcs(w, -ppm, **kw))
    with pytest.raises(dsc.DistortionScaleError, match='NOT writing'):
        moc.ensure_miri_orientation_before_shift(fn, verbose=False)
    assert np.array_equal(_sky(fn), before)
    assert moc.MARKER not in fits.getheader(fn, ('SCI', 1))


def test_fix_alignment_shift_keeps_the_filter_scale(tmp_path, monkeypatch):
    from jwst.datamodels import ImageModel
    from jwst_gc_pipeline.reduction import alignment_config
    from jwst_gc_pipeline.reduction.PipelineMIRI import fix_alignment

    monkeypatch.setattr(alignment_config, 'inherited_bulk', lambda *a, **k: None)
    fn = _visit(tmp_path, filt='F1130W')[1]
    byhand = fn.replace('_align.fits', '_byhand.fits')
    shutil.copyfile(fn, byhand)
    moc.ensure_miri_orientation_before_shift(byhand, verbose=False)
    ra0, dec0 = ImageModel(fn).meta.wcs(32.0, 32.0)
    with fits.open(fn, mode='update') as hdul:
        hdul['SCI'].header['CRVAL1'] = ra0
        hdul['SCI'].header['CRVAL2'] = dec0
    fix_alignment(fn, proposal_id='1266', field='004', basepath=str(tmp_path),
                  regionname='gc1266', filtername='F1130W', visit='001')
    h = fits.getheader(fn, ('SCI', 1))
    assert h['ORNTSCL'] == -489.0
    want = _sky(byhand) + np.array([[h['RAOFFSET']], [h['DEOFFSET']]]) / 3600.0
    assert _dev_mas(_sky(fn), want).max() < 0.05


def test_positive_correction_moves_north_toward_east(tmp_path):
    """+N->E (roll_corrections.csv convention): a point north of the pivot moves east."""
    from jwst.datamodels import ImageModel
    frames = _visit(tmp_path)
    north = frames[1]                                   # dither 24" north of the pivot
    ra0, dec0 = ImageModel(north).meta.wcs(32.0, 32.0)
    moc.ensure_miri_orientation_before_shift(north, verbose=False)
    ra1, dec1 = ImageModel(north).meta.wcs(32.0, 32.0)
    east_mas = (ra1 - ra0) * np.cos(np.radians(dec0)) * 3.6e6
    assert east_mas == pytest.approx(24.2 * 52.0 / 206265 * 1e3, rel=0.05)


def test_off_switch_and_non_miri_frames_are_left_alone(tmp_path, monkeypatch):
    frames = _visit(tmp_path)
    before = _sky(frames[0])
    monkeypatch.setenv('MIRI_ORIENTATION_CORRECTION', '0')
    assert moc.ensure_miri_orientation_before_shift(frames[0], verbose=False) is None
    monkeypatch.delenv('MIRI_ORIENTATION_CORRECTION')
    fits.setval(frames[1], 'INSTRUME', value='NIRCAM', ext=0)
    assert moc.ensure_miri_orientation_before_shift(frames[1], verbose=False) is None
    assert np.array_equal(_sky(frames[0]), before)
    assert moc.MARKER not in fits.getheader(frames[1], ('SCI', 1))


def test_unmeasured_program_is_left_alone(tmp_path):
    frames = _visit(tmp_path, prefix='jw02221002001', program='2221')
    before = _sky(frames[0])
    assert moc.ensure_miri_orientation_before_shift(frames[0], verbose=False) == moc.ORNT_SKIP_NO_ROW
    assert np.array_equal(_sky(frames[0]), before)


def test_wrong_distortion_is_refused_before_writing(tmp_path):
    frames = _visit(tmp_path, distortion='jwst_miri_distortion_0200.asdf')
    before = _sky(frames[0])
    with pytest.raises(moc.MiriOrientationError, match='R_DISTOR'):
        moc.ensure_miri_orientation_before_shift(frames[0], verbose=False)
    assert np.array_equal(_sky(frames[0]), before)
    assert moc.PENDING not in fits.getheader(frames[0], ('SCI', 1))


def test_10678_row_is_applied_on_top_of_the_roll(tmp_path, monkeypatch):
    """The 10678 row was measured on rolled frames: it needs the roll, and the
    frame ends up carrying both rotations."""
    monkeypatch.setenv('ROLL_CORRECTION_ARCSEC', '18.5')
    frames = _visit(tmp_path, prefix='jw10678040001', program='10678')
    with pytest.raises(moc.MiriOrientationError, match='carries no roll'):
        moc.ensure_miri_orientation_before_shift(frames[0], verbose=False)
    for f in frames:
        rc.ensure_roll_correction(f, verbose=False)
        assert moc.ensure_miri_orientation_before_shift(f, verbose=False) == moc.ORNT_APPLY
        h = fits.getheader(f, ('SCI', 1))
        assert h['ROLLARC'] == 18.5 and h['ORNTARC'] == 50.0
    # the roll's header-only translation (read by the inherited bulk) is unchanged
    h = fits.getheader(frames[0], ('SCI', 1))
    assert np.hypot(*rc.roll_translation_arcsec(h)) > 0.01


def test_fix_alignment_orients_before_the_shift(tmp_path, monkeypatch):
    """Through the real MIRI fix_alignment: rotation first, then the shift, so
    the shifted frame equals shift(rotate(frame))."""
    from jwst.datamodels import ImageModel
    from jwst_gc_pipeline.reduction import alignment_config
    from jwst_gc_pipeline.reduction.PipelineMIRI import fix_alignment

    monkeypatch.setattr(alignment_config, 'inherited_bulk', lambda *a, **k: None)
    frames = _visit(tmp_path)
    fn = frames[1]
    ra0, dec0 = ImageModel(fn).meta.wcs(32.0, 32.0)
    with fits.open(fn, mode='update') as hdul:         # a real _cal carries these
        hdul['SCI'].header['CRVAL1'] = ra0
        hdul['SCI'].header['CRVAL2'] = dec0
    fix_alignment(fn, proposal_id='1266', field='004', basepath=str(tmp_path),
                  regionname='gc1266', filtername='F770W', visit='001')
    h = fits.getheader(fn, ('SCI', 1))
    assert h[moc.MARKER] is True and 'RAOFFSET' in h
    ra1, dec1 = ImageModel(fn).meta.wcs(32.0, 32.0)
    rap, decp = rc.rotation_about_pivot(ra0, dec0, RA0, DEC0, 52.0)
    want = (rap + h['RAOFFSET'] / 3600.0, decp + h['DEOFFSET'] / 3600.0)
    assert _dev_mas((ra1, dec1), want) < 0.05


def test_fix_alignment_rolls_then_orients_an_inheriting_10678_frame(tmp_path, monkeypatch):
    """Through the real fix_alignment on unrolled 10678 frames: roll, then
    orientation, then the inherited shift.  The 10678 row needs the roll, so
    orienting first would be refused."""
    from jwst_gc_pipeline.reduction.PipelineMIRI import fix_alignment
    from jwst_gc_pipeline.tests.test_miri_inherited_bulk import _row, _write

    monkeypatch.setenv('ROLL_CORRECTION_ARCSEC', '18.5')
    fn = _visit(tmp_path, prefix='jw10678040001', program='10678', observation='040')[1]
    # the same two rotations, in order, without a shift
    byhand = fn.replace('_align.fits', '_byhand.fits')
    shutil.copyfile(fn, byhand)
    rc.ensure_roll_correction(byhand, verbose=False)
    moc.ensure_miri_orientation_before_shift(byhand, verbose=False)
    bp = _write(tmp_path, [_row('F212N', 'all', -1, 0.10, -0.20, dec=DEC0)])

    fix_alignment(fn, proposal_id='10678', field='040', basepath=bp,
                  regionname='gc-treasury', filtername='F770W', visit='001')

    h = fits.getheader(fn, ('SCI', 1))
    assert h['ROLLARC'] == 18.5 and h['ORNTARC'] == 50.0
    assert abs(h['RAOFFSET']) > 0.05 and abs(h['DEOFFSET']) > 0.05
    ra, dec = _sky(byhand)[:, 36]                      # reference pixel (32, 32)
    want = (ra + h['RAOFFSET'] / 3600.0, dec + h['DEOFFSET'] / 3600.0)
    assert _dev_mas(_sky(fn)[:, 36], want) < 0.05


def test_crash_between_gwcs_and_marker_is_refused_not_rotated_twice(tmp_path, monkeypatch):
    """The pending flag must be on disk BEFORE the rotated GWCS, so the crash is
    injected as soon as the save returns."""
    from jwst.datamodels import ImageModel
    fn = _visit(tmp_path)[1]
    before = _sky(fn)
    real_save = ImageModel.save

    def save_then_crash(self, *args, **kwargs):
        real_save(self, *args, **kwargs)
        raise OSError('simulated crash after the GWCS write')

    with monkeypatch.context() as mp:
        mp.setattr(ImageModel, 'save', save_then_crash)
        with pytest.raises(OSError, match='simulated crash'):
            moc.ensure_miri_orientation_before_shift(fn, verbose=False)
    once = _sky(fn)
    assert _dev_mas(once, before).max() > 1.0          # the rotation did reach the file
    assert moc.MARKER not in fits.getheader(fn, ('SCI', 1))
    with pytest.raises(moc.MiriOrientationError, match='pending'):
        moc.ensure_miri_orientation_before_shift(fn, verbose=False)
    assert np.array_equal(_sky(fn), once)
