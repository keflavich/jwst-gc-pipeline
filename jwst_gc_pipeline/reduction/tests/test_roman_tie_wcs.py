"""Image-level per-frame Roman tie (reduction/roman_tie_wcs.py, #1468).

The synthetic frames carry the detector -> v2v3 -> v2v3vacorr -> world (v23tosky)
structure assign_wcs builds (as in test_roll_correction.py), so the tweakwcs
correction, the SIP sync and the header protocol all run for real.
"""
import ast
import os

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.reduction import roman_tie_wcs as RT

STEM = 'jw10678063001_02101_00001_nrca1'


def _synthetic_frame(path, n=64, scale=0.031, v2_ref=-82.0, v3_ref=-497.0, dec_ref=-28.97):
    from astropy import coordinates as coord
    from astropy import units as u
    from astropy.modeling import models as M
    from gwcs import coordinate_frames as cf
    from gwcs import wcs as gw
    from jwst.assign_wcs import pointing
    from jwst.datamodels import ImageModel

    m = ImageModel((n, n))
    m.meta.observation.program_number = '10678'
    m.meta.observation.observation_number = '063'
    m.meta.observation.visit_number = '001'
    wi = m.meta.wcsinfo
    wi.v2_ref, wi.v3_ref, wi.roll_ref = v2_ref, v3_ref, 90.2
    wi.ra_ref, wi.dec_ref = 266.42, dec_ref
    wi.v3yangle, wi.vparity = -0.55, -1
    det2v = ((M.Shift(-n / 2) & M.Shift(-n / 2)) | (M.Scale(scale) & M.Scale(scale))
             | (M.Shift(wi.v2_ref) & M.Shift(wi.v3_ref)))
    frames = [cf.Frame2D(name=nm, axes_order=(0, 1), unit=un) for nm, un in
              (('detector', (u.pix, u.pix)), ('v2v3', (u.arcsec, u.arcsec)),
               ('v2v3vacorr', (u.arcsec, u.arcsec)))]
    world = cf.CelestialFrame(reference_frame=coord.ICRS(), name='world')
    m.meta.wcs = gw.WCS([(frames[0], det2v), (frames[1], M.Identity(2)),
                         (frames[2], pointing.v23tosky(m)), (world, None)])
    m.meta.wcs.bounding_box = ((-0.5, n - 0.5), (-0.5, n - 0.5))
    m.save(str(path))
    return str(path)


def _wcs(fn):
    from jwst.datamodels import ImageModel
    with ImageModel(fn) as m:
        return m.meta.wcs, m.data.shape


def _C(rot_arcsec=3.0, scale_ppm=20.0, shear_ppm=8.0, shift_mas=(4.0, -3.0)):
    th = np.radians(rot_arcsec / 3600)
    s, k = scale_ppm * 1e-6, shear_ppm * 1e-6
    return np.array([[1 + s, th + k, shift_mas[0] / 1e3], [-th + k, 1 + s, shift_mas[1] / 1e3]])


def _table(tmp_path, fn, C, ra0, dec0, frame=STEM, fp_offset_mas=0.0, name='ties.ecsv', meta=None):
    w, shape = _wcs(fn)
    fx, fy = RT.fingerprint_pixels(shape)
    fra, fdec = RT.fingerprint(w, fx, fy)
    fdec = fdec + fp_offset_mas / 3.6e6
    row = dict(frame=frame, ra0=ra0, dec0=dec0, c11=C[0, 0], c12=C[0, 1], c13=C[0, 2], c21=C[1, 0], c22=C[1, 1],
               c23=C[1, 2], n=1234, rsig_mas=2.5, fp_x=fx, fp_y=fy, fp_ra=fra, fp_dec=fdec)
    p = tmp_path / name
    t = Table(rows=[row])
    t.meta.update(meta or {})
    t.write(p, format='ascii.ecsv', overwrite=True)
    return str(p)


def _grid_sky(fn, n=9):
    w, shape = _wcs(fn)
    yy, xx = np.mgrid[0:n, 0:n]
    x, y = xx.ravel() * (shape[1] - 1) / (n - 1), yy.ravel() * (shape[0] - 1) / (n - 1)
    return x, y, w(x, y)


def test_frame_key():
    assert RT.frame_key(f'/a/b/{STEM}_destreak.fits') == STEM
    assert RT.frame_key(f'{STEM}_destreak_o063_crf.fits') == STEM
    assert RT.frame_key('jw10678063001_02101_00001_nrcalong_cal.fits') == 'jw10678063001_02101_00001_nrcalong'
    with pytest.raises(ValueError):
        RT.frame_key('f212n_nrca1_o063_visit001.fits')


def test_map_sky_shift_is_east_north():
    ra0, dec0 = 266.42, -28.97
    C = np.array([[1.0, 0.0, 0.003], [0.0, 1.0, -0.002]])
    ra1, dec1 = RT.map_sky(C, np.array([ra0]), np.array([dec0]), ra0, dec0)
    assert (ra1[0] - ra0) * np.cos(np.radians(dec0)) * 3.6e6 == pytest.approx(3.0, abs=1e-6)
    assert (dec1[0] - dec0) * 3.6e6 == pytest.approx(-2.0, abs=1e-6)


def test_tied_wcs_reproduces_map(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    w0, shape = _wcs(fn)
    ra_c, dec_c = w0(32.0, 32.0)
    ra0, dec0 = ra_c + 100 / 3600 / np.cos(np.radians(dec_c)), dec_c - 30 / 3600   # tangent point off the frame
    C = _C()
    w1, worst = RT.tied_wcs(w0, {'v2_ref': -82.0, 'v3_ref': -497.0, 'roll_ref': 90.2}, C, ra0, dec0, shape)
    assert worst < 1e-3
    rng = np.random.default_rng(4)
    x, y = rng.uniform(0, 63, 500), rng.uniform(0, 63, 500)
    a = w0(x, y)
    tgt = RT.map_sky(C, a[0], a[1], ra0, dec0)
    b = w1(x, y)
    assert RT._sep_mas(b[0], b[1], tgt[0], tgt[1]).max() < 1e-3
    assert RT._sep_mas(b[0], b[1], a[0], a[1]).min() > 1.0          # the frame did move


def test_ensure_applies_marks_and_is_idempotent(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    x, y, (ra0s, dec0s) = _grid_sky(fn)
    C = _C()
    ra0, dec0 = float(np.median(ra0s)), float(np.median(dec0s))
    tab = _table(tmp_path, fn, C, ra0, dec0)
    rid = RT.ensure_roman_frame_tie(fn, tab, verbose=False)
    assert rid == RT.row_id(Table.read(tab)[0])
    _, _, (ra1, dec1) = _grid_sky(fn)
    tgt = RT.map_sky(C, ra0s, dec0s, ra0, dec0)
    assert RT._sep_mas(ra1, dec1, tgt[0], tgt[1]).max() < 1e-3
    h = fits.getheader(fn, ('SCI', 1))
    assert h[RT.MARKER] is True and h['ROMTIEID'] == rid and h[RT.PENDING] is False
    assert h['SIPGWMAX'] < 0.05 and h['ROMTIEVF'] < 1e-3 and h['ROMTIEFP'] < 1e-6
    assert RT.roman_tie_applied(fn)
    # FITS header WCS follows the GWCS
    from astropy.wcs import WCS
    w, _ = _wcs(fn)
    s = WCS(h, relax=True).pixel_to_world_values(np.array([5.0, 50.0]), np.array([7.0, 40.0]))
    g = w(np.array([5.0, 50.0]), np.array([7.0, 40.0]))
    assert np.allclose(s[0], g[0], atol=1e-7) and np.allclose(s[1], g[1], atol=1e-7)
    # idempotent
    assert RT.ensure_roman_frame_tie(fn, tab, verbose=False) is None
    _, _, (ra2, dec2) = _grid_sky(fn)
    assert np.array_equal(ra2, ra1) and np.array_equal(dec2, dec1)


def test_refuses_changed_frame(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    _, _, before = _grid_sky(fn)
    tab = _table(tmp_path, fn, _C(), float(np.median(before[0])), float(np.median(before[1])), fp_offset_mas=0.5)
    with pytest.raises(RuntimeError, match='differs from the one'):
        RT.ensure_roman_frame_tie(fn, tab, verbose=False)
    h = fits.getheader(fn, ('SCI', 1))
    assert RT.MARKER not in h and RT.PENDING not in h
    _, _, after = _grid_sky(fn)
    assert np.array_equal(before[0], after[0]) and np.array_equal(before[1], after[1])


def test_refuses_a_different_row_on_a_tied_frame(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    _, _, s0 = _grid_sky(fn)
    ra0, dec0 = float(np.median(s0[0])), float(np.median(s0[1]))
    tab = _table(tmp_path, fn, _C(), ra0, dec0, name='a.ecsv')
    RT.ensure_roman_frame_tie(fn, tab, verbose=False)
    # a re-measured map, fingerprinted on the PRE-tie WCS like the first one
    t = Table.read(tab)
    t['c13'] = t['c13'] + 0.001
    tab2 = str(tmp_path / 'b.ecsv')
    t.write(tab2, format='ascii.ecsv')
    with pytest.raises(RuntimeError, match='carries Roman tie'):
        RT.ensure_roman_frame_tie(fn, tab2, verbose=False)


def test_no_row_refused_at_measurement_is_a_noop(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    _, _, before = _grid_sky(fn)
    tab = _table(tmp_path, fn, _C(), float(np.median(before[0])), float(np.median(before[1])),
                 frame='jw10678063001_02101_00001_nrca2',
                 meta=dict(refused=[dict(file='f212n_nrca1_o063_visit001_exp00001_m7.fits',
                                         crf=f'{STEM}_destreak_o063_crf.fits', ok=False, error='no peak')]))
    assert RT.ensure_roman_frame_tie(fn, tab, verbose=False) is None
    assert RT.MARKER not in fits.getheader(fn, ('SCI', 1))
    _, _, after = _grid_sky(fn)
    assert np.array_equal(before[0], after[0])


def test_no_row_not_refused_raises(tmp_path):
    """A table that neither ties nor refused the frame does not cover it: loud, frame untouched."""
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    _, _, before = _grid_sky(fn)
    tab = _table(tmp_path, fn, _C(), float(np.median(before[0])), float(np.median(before[1])),
                 frame='jw10678063001_02101_00001_nrca2', meta=dict(refused=[]))
    with pytest.raises(RuntimeError, match='does not cover this frame'):
        RT.ensure_roman_frame_tie(fn, tab, verbose=False)
    assert RT.MARKER not in fits.getheader(fn, ('SCI', 1))


def test_table_of_another_filter_raises(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    with fits.open(fn, mode='update') as h:
        h[0].header['FILTER'], h[0].header['PUPIL'] = 'F212N', 'CLEAR'
    _, _, s0 = _grid_sky(fn)
    ra0, dec0 = float(np.median(s0[0])), float(np.median(s0[1]))
    bad = _table(tmp_path, fn, _C(), ra0, dec0, name='f480m.ecsv', meta=dict(filter='f480m'))
    with pytest.raises(RuntimeError, match='not the Roman-tie table filter'):
        RT.ensure_roman_frame_tie(fn, bad, verbose=False)
    good = _table(tmp_path, fn, _C(), ra0, dec0, name='f212n.ecsv', meta=dict(filter='F212N'))
    assert RT.ensure_roman_frame_tie(fn, good, verbose=False) is not None


def test_reference_sha1_is_stamped(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    _, _, s0 = _grid_sky(fn)
    tab = _table(tmp_path, fn, _C(), float(np.median(s0[0])), float(np.median(s0[1])),
                 meta=dict(reference_sha1='93e9f874' + '0' * 32))
    RT.ensure_roman_frame_tie(fn, tab, verbose=False)
    assert fits.getheader(fn, ('SCI', 1))['ROMTIREF'] == '93e9f874' + '0' * 32


def test_crash_after_gwcs_save_fails_loud(tmp_path, monkeypatch):
    """A crash between the datamodel save (tied GWCS on disk) and the marker write leaves PENDING set,
    so the next pass refuses the frame instead of re-running the pre-tie steps on a tied GWCS."""
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    _, _, s0 = _grid_sky(fn)
    tab = _table(tmp_path, fn, _C(), float(np.median(s0[0])), float(np.median(s0[1])))

    class Crash(Exception):
        pass

    def boom(*a, **k):
        raise Crash('simulated crash after the GWCS save')
    monkeypatch.setattr(RT, 'sync_header_to_gwcs', boom)
    with pytest.raises(Crash):
        RT.ensure_roman_frame_tie(fn, tab, verbose=False)
    h = fits.getheader(fn, ('SCI', 1))
    assert h.get(RT.PENDING) is True and RT.MARKER not in h
    _, _, s1 = _grid_sky(fn)
    assert RT._sep_mas(s1[0], s1[1], s0[0], s0[1]).min() > 1.0     # the tied GWCS did reach disk
    with pytest.raises(RuntimeError, match='pending'):
        RT.roman_tie_applied(fn)
    with pytest.raises(RuntimeError, match='pending'):
        RT.ensure_roman_frame_tie(fn, tab, verbose=False)


def test_fingerprint_sees_an_anti_diagonal_shear(tmp_path):
    """x' = x + k (x - y) fixes the main diagonal; the off-diagonal fiducials must see it."""
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits', n=2048)
    w, shape = _wcs(fn)
    fx, fy = RT.fingerprint_pixels(shape)
    ra0, dec0 = RT.fingerprint(w, fx, fy)
    k = 10e-6
    ra1, dec1 = RT.fingerprint(w, fx + k * (fx - fy), fy)
    dev = RT._sep_mas(ra1, dec1, ra0, dec0)
    assert dev.max() > RT.FP_TOL_MAS
    diag = np.isclose(fx, fy)
    assert dev[diag].max() < 1e-6          # the diagonal points alone are blind to it


def test_frame_tie_env_is_strict(monkeypatch):
    for v, want in (('1', True), ('0', False), ('', False)):
        monkeypatch.setenv('ROMAN_FRAME_TIE', v)
        assert RT.roman_frame_tie_enabled() is want
    monkeypatch.setenv('ROMAN_FRAME_TIE', 'true')
    with pytest.raises(ValueError, match='ROMAN_FRAME_TIE'):
        RT.roman_frame_tie_enabled()


def test_pending_frame_is_refused(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    _, _, s0 = _grid_sky(fn)
    tab = _table(tmp_path, fn, _C(), float(np.median(s0[0])), float(np.median(s0[1])))
    with fits.open(fn, mode='update') as h:
        h['SCI'].header[RT.PENDING] = True
    with pytest.raises(RuntimeError, match='pending'):
        RT.roman_tie_applied(fn)
    with pytest.raises(RuntimeError, match='pending'):
        RT.ensure_roman_frame_tie(fn, tab, verbose=False)


def test_row_id_tracks_map_and_fingerprint(tmp_path):
    fn = _synthetic_frame(tmp_path / f'{STEM}_destreak.fits')
    _, _, s0 = _grid_sky(fn)
    ra0, dec0 = float(np.median(s0[0])), float(np.median(s0[1]))
    r0 = Table.read(_table(tmp_path, fn, _C(), ra0, dec0, name='a.ecsv'))[0]
    r1 = Table.read(_table(tmp_path, fn, _C(shift_mas=(4.001, -3.0)), ra0, dec0, name='b.ecsv'))[0]
    r2 = Table.read(_table(tmp_path, fn, _C(), ra0, dec0, fp_offset_mas=0.01, name='c.ecsv'))[0]
    assert RT.row_id(r0) == RT.row_id(Table.read(tmp_path / 'a.ecsv')[0])
    assert len({RT.row_id(r0), RT.row_id(r1), RT.row_id(r2)}) == 3


def test_resolve_table_path(monkeypatch):
    monkeypatch.delenv('ROMAN_FRAME_TIE_TABLE', raising=False)
    assert RT.resolve_table_path('/x/gc', 'F212N') == '/x/gc/offsets/roman_frame_ties_f212n.ecsv'
    monkeypatch.setenv('ROMAN_FRAME_TIE_TABLE', '/y/t.ecsv')
    assert RT.resolve_table_path('/x/gc', 'F212N') == '/y/t.ecsv'
    monkeypatch.delenv('ROMAN_FRAME_TIE', raising=False)
    assert not RT.roman_frame_tie_enabled()


def test_fix_alignment_hook_order():
    """The FINAL-frame early return precedes every WCS-moving step; the tie is applied after the shift."""
    src_path = os.path.join(os.path.dirname(RT.__file__), 'PipelineRerunNIRCAM-LONG.py')
    src = open(src_path).read()
    fa = next(n for n in ast.walk(ast.parse(src)) if isinstance(n, ast.FunctionDef) and n.name == 'fix_alignment')
    body = ast.get_source_segment(src, fa)
    i_final = body.index('if roman_tie_applied(fn):')
    for step in ('apply_dva_correction(fn)', 'apply_placement_correction(fn)', 'apply_configured_filter_frame_correction(fn)',
                 'ensure_roll_correction(fn)', 'adjust_wcs(wcsobj, delta_ra=_apply_ra'):
        assert i_final < body.index(step), step
    i_tie = body.index('ensure_roman_frame_tie(fn,')
    assert body.index('adjust_wcs(wcsobj, delta_ra=_apply_ra') < i_tie < body.rindex('check_wcs(fn)')


# --------------------------------------------------------------------------
# End to end: per-frame catalogue -> wcs_table_rows (crf GWCS + histogram bulk + tie) -> table ->
# ensure_roman_frame_tie on the aligned frame -> the frame's WCS lands on the reference.

def _measure_inputs(tmp_path, crf, n, cat_name):
    """Reference + per-frame catalogue for ``crf``: the true sky is the frame's WCS followed by a known map."""
    w, _ = _wcs(crf)
    rng = np.random.default_rng(7)
    ns = 4000
    x, y = rng.uniform(5, n - 6, ns), rng.uniform(5, n - 6, ns)
    ra, dec = w(x, y)
    # the "true" sky = this frame's WCS followed by a known map about the frame centre
    rac, decc = w(n / 2, n / 2)
    C_true = _C(rot_arcsec=4.0, scale_ppm=-15.0, shear_ppm=5.0, shift_mas=(6.0, -4.0))
    rat, dect = RT.map_sky(C_true, ra, dec, float(rac), float(decc))
    # reference: 3000 of the stars with 2 mas noise, plus 1500 reference-only stars around the frame
    noise = 2.0 / 3.6e6
    ir = rng.choice(ns, 3000, replace=False)
    extra_ra = rac + rng.uniform(-50, 50, 1500) / 3600 / np.cos(np.radians(decc))
    extra_dec = decc + rng.uniform(-50, 50, 1500) / 3600
    ref_ra = np.r_[rat[ir] + rng.normal(0, noise, 3000) / np.cos(np.radians(decc)), extra_ra]
    ref_dec = np.r_[dect[ir] + rng.normal(0, noise, 3000), extra_dec]
    cols = [fits.Column(name='RA', format='D', array=ref_ra), fits.Column(name='DEC', format='D', array=ref_dec),
            fits.Column(name='MAG', format='D', array=np.full(len(ref_ra), -8.0)),
            fits.Column(name='IDX', format='K', array=np.arange(len(ref_ra)))]
    refp = str(tmp_path / 'ref.fits')
    fits.BinTableHDU.from_columns(cols).writeto(refp)
    # per-frame catalogue (production layout); 1 mas centroid noise.  Plus 5 clean fits just off the
    # detector edge: the GWCS bounding box returns NaN there (as on real frames), and they must not
    # void the footprint cuts of the measurement.
    xn = np.r_[x + rng.normal(0, 1 / 31, ns), [-3.0, -2.0, n + 2.0, 100.0, 200.0]]
    yn = np.r_[y + rng.normal(0, 1 / 31, ns), [100.0, 500.0, 900.0, -4.0, n + 3.0]]
    nc = len(xn)
    cat_cols = [fits.Column(name='x_fit', format='D', array=xn), fits.Column(name='y_fit', format='D', array=yn),
                fits.Column(name='flux_fit', format='D', array=np.full(nc, 1e4)),
                fits.Column(name='qfit', format='D', array=np.full(nc, 0.02)),
                fits.Column(name='flags', format='K', array=np.zeros(nc, int)),
                fits.Column(name='skycoord_centroid.ra', format='D', array=w(xn, yn)[0]),
                fits.Column(name='skycoord_centroid.dec', format='D', array=w(xn, yn)[1])]
    cat = fits.BinTableHDU.from_columns(cat_cols)
    cat.header['FILENAME'] = crf
    catp = str(tmp_path / cat_name)
    cat.writeto(catp)
    return catp, refp, x, y, rat, dect


CAT_NAME = 'f212n_nrca1_o063_visit001_vgroup02101_exp00001_resbgsub_hybpsf_m7_daophot_basic.fits'


def test_measure_then_apply_lands_on_reference(tmp_path):
    from jwst_gc_pipeline.astrometry import roman_frame_tie as RF

    n = 2048
    crf = _synthetic_frame(tmp_path / f'{STEM}_destreak_o063_crf.fits', n=n)
    w, _ = _wcs(crf)
    catp, refp, x, y, rat, dect = _measure_inputs(tmp_path, crf, n, CAT_NAME)
    ra, dec = w(x, y)
    ref = RF.read_reference(refp, -9.6, -6.0)
    rows, flogs = RF.wcs_table_rows('o063', [catp], ref, 'f212n')
    assert len(rows) == 1 and flogs[0]['ok'] and flogs[0]['cat_vs_crf_mas'] < 1e-6
    assert rows[0]['frame'] == STEM and rows[0]['n'] > 2500
    tab = str(tmp_path / 'roman_frame_ties_f212n.ecsv')
    Table(rows=rows).write(tab, format='ascii.ecsv')
    # main() refuses to overwrite the table
    with pytest.raises(SystemExit):
        RF.main(['--catalog-dir', str(tmp_path), '--tiles', 'o063', '--reference', refp, '--wcs-table', tab])

    aligned = str(tmp_path / f'{STEM}_destreak.fits')
    with open(crf, 'rb') as fi, open(aligned, 'wb') as fo:
        fo.write(fi.read())
    assert RT.ensure_roman_frame_tie(aligned, tab, verbose=False) is not None
    w1, _ = _wcs(aligned)
    ra1, dec1 = w1(x, y)
    dev = RT._sep_mas(ra1, dec1, rat, dect)
    # 3000 refs at 2 mas + 1 mas centroids: the fitted map is good to ~0.1 mas over the frame
    assert np.sqrt(np.mean(dev ** 2)) < 0.15 and dev.max() < 0.4
    before = RT._sep_mas(ra, dec, rat, dect)
    assert before.min() > 3.0                                   # the uncorrected frame was several mas off


def test_crf_dir_measures_on_the_regenerated_frame(tmp_path):
    """A catalogue made on an older crf: --crf-dir measures (and fingerprints) the regenerated frame."""
    from jwst_gc_pipeline.astrometry import roman_frame_tie as RF

    n = 2048
    old = _synthetic_frame(tmp_path / f'{STEM}_destreak_o063_crf.fits', n=n)
    regen_dir = tmp_path / 'regen'
    regen_dir.mkdir()
    # the frame regenerated from _cal since the catalogue was made sits 5 mas north of the old one, and
    # carries the other lineage token (gc-treasury F480M: _destreak_ when catalogued, _align_ since #1271)
    regen = _synthetic_frame(regen_dir / f'{STEM}_align_o063_crf.fits', n=n, dec_ref=-28.97 + 5 / 3.6e6)
    # other frames / tiles / derived products in the directory are not matches
    for other in (f'{STEM[:-1]}2_align_o063_crf.fits', f'{STEM}_align_o064_crf.fits',
                  f'{STEM}_align_o063_crf_m7_satstar_model.fits'):
        (regen_dir / other).write_bytes(b'')
    catp, refp, x, y, rat, dect = _measure_inputs(tmp_path, old, n, CAT_NAME)
    ref = RF.read_reference(refp, -9.6, -6.0)

    rows_old, _ = RF.wcs_table_rows('o063', [catp], ref, 'f212n')
    rows, flogs = RF.wcs_table_rows('o063', [catp], ref, 'f212n', crf_dir=str(regen_dir))
    assert len(rows) == 1 and flogs[0]['ok']
    assert 4.0 < flogs[0]['cat_vs_crf_mas'] < 6.0               # the catalogue's sky vs the regenerated WCS
    wr, shape = _wcs(regen)
    fra, fdec = RT.fingerprint(wr, *RT.fingerprint_pixels(shape))
    assert RT._sep_mas(np.asarray(rows[0]['fp_ra']), np.asarray(rows[0]['fp_dec']), fra, fdec).max() < 1e-6

    def aligned_copy(name):
        dst = str(tmp_path / name / f'{STEM}_destreak.fits')
        os.makedirs(os.path.dirname(dst))
        with open(regen, 'rb') as fi, open(dst, 'wb') as fo:
            fo.write(fi.read())
        return dst

    # the map measured on the OLD crf is refused on the regenerated frame ...
    t_old = str(tmp_path / 'old.ecsv')
    Table(rows=rows_old).write(t_old, format='ascii.ecsv')
    with pytest.raises(RuntimeError, match='differs from the one'):
        RT.ensure_roman_frame_tie(aligned_copy('a'), t_old, verbose=False)
    # ... the --crf-dir map applies, and lands the regenerated frame on the reference
    t_new = str(tmp_path / 'new.ecsv')
    Table(rows=rows).write(t_new, format='ascii.ecsv')
    fn = aligned_copy('b')
    assert RT.ensure_roman_frame_tie(fn, t_new, verbose=False) is not None
    w1, _ = _wcs(fn)
    dev = RT._sep_mas(*w1(x, y), rat, dect)
    assert np.sqrt(np.mean(dev ** 2)) < 0.15

    # the CLI passes --crf-dir through and records it
    t_cli = str(tmp_path / 'cli.ecsv')
    RF.main(['--catalog-dir', str(tmp_path), '--tiles', 'o063', '--reference', refp, '--wcs-table', t_cli,
             '--crf-dir', str(regen_dir)])
    tc = Table.read(t_cli)
    assert RT._sep_mas(np.asarray(tc['fp_ra'][0]), np.asarray(tc['fp_dec'][0]), fra, fdec).max() < 1e-6
    assert tc.meta['crf_dir'] == os.path.realpath(regen_dir)

    # both lineages on disk is ambiguous; a missing frame is an error, not a skip
    (regen_dir / f'{STEM}_destreak_o063_crf.fits').write_bytes(b'')
    with pytest.raises(FileNotFoundError, match='2 regenerated crf'):
        RF.wcs_table_rows('o063', [catp], ref, 'f212n', crf_dir=str(regen_dir))
    os.remove(regen_dir / f'{STEM}_destreak_o063_crf.fits')
    os.remove(regen)
    with pytest.raises(FileNotFoundError, match='0 regenerated crf'):
        RF.wcs_table_rows('o063', [catp], ref, 'f212n', crf_dir=str(regen_dir))
    # --crf-dir is image mode only: an argparse error (exit 2), not a catalogue-mode run
    with pytest.raises(SystemExit) as ex:
        RF.main(['--catalog-dir', str(regen_dir), '--tiles', 'o063', '--reference', refp,
                 '--out-dir', str(tmp_path / 'o'), '--crf-dir', str(regen_dir)])
    assert ex.value.code == 2
