"""Unit tests for the static per-(program, detector, filter) detector->v2v3
affine (detector_affine_correction.py).

Hermetic: the synthetic GWCS and ImageModel builders are shared with the
rotation-correction tests.
"""
import ast
import hashlib
import importlib.util
import json
import pathlib
import types

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.reduction import detector_affine_correction as dac
from jwst_gc_pipeline.reduction import distortion_rotation_correction as drc
from jwst_gc_pipeline.reduction import distortion_scale_correction as dsc
from jwst_gc_pipeline.reduction.tests.test_distortion_rotation_correction import (
    CEN, V2REF, V3REF, _anchor_model, _grid, _gwcs, _sep_mas, _sky, _synthetic_frame)

T = (2.974, -0.133)
MAT = ((18.42, 61.24), (-37.08, 12.1))
REF = 'jwst_nircam_distortion_0269.asdf'


def _row(prog='10678', det='NRCA3', filt='F150W', pupil='CLEAR', ref=REF, t=T, m=MAT):
    return (prog, det, filt, pupil, ref, 'F212N', t[0], t[1], m[0][0], m[0][1], m[1][0], m[1][1],
            0.1, 1.6, 68)


def _table(rows):
    return Table(rows=rows, names=dac.TABLE_COLUMNS)


def _frame(path, program='10678', **kw):
    kw.setdefault('ref', 'crds://' + REF)
    fn = _synthetic_frame(path, **kw)
    with fits.open(fn, mode='update') as h:
        h[0].header['PROGRAM'] = program
        h[0].header['DETECTOR'] = 'NRCA3'
        h[0].header['R_DISTOR'] = kw['ref']
    return fn


# --- affine math and sign ----------------------------------------------------

def test_pivot_moves_by_t_and_offsets_map_through_matrix():
    m = dac.affine_about_pivot_model(V2REF, V3REF, (3.0, -1.0), ((100.0, 50.0), (-20.0, 10.0)))
    c2, c3 = m(V2REF, V3REF)
    assert (c2 - V2REF) * 1e3 == pytest.approx(3.0, abs=1e-9)
    assert (c3 - V3REF) * 1e3 == pytest.approx(-1.0, abs=1e-9)
    d = np.array([10.0, -20.0])
    v2, v3 = m(V2REF + d[0], V3REF + d[1])
    exp = d + np.array([[100.0, 50.0], [-20.0, 10.0]]) @ d * 1e-6 + np.array([3.0, -1.0]) * 1e-3
    assert v2 - V2REF == pytest.approx(exp[0], abs=1e-12)
    assert v3 - V3REF == pytest.approx(exp[1], abs=1e-12)


def _band_from_anchor(anchor, t_mas, m_ppm):
    """A band whose detector->v2v3 is off the anchor by MINUS the correction:
    the stored correction (anchor - band) must restore the anchor."""
    c2, c3 = anchor(*dac._pivot_pixel(1, 1))
    neg_t = tuple(-v for v in t_mas)
    inv = np.linalg.inv(np.eye(2) + np.asarray(m_ppm) * 1e-6) - np.eye(2)
    return anchor | dac.affine_about_pivot_model(c2, c3, (0.0, 0.0), inv * 1e6) | \
        dac.affine_about_pivot_model(c2, c3, neg_t, ((0.0, 0.0), (0.0, 0.0)))


def test_correction_restores_anchor_and_wrong_sign_doubles():
    anchor = _anchor_model()
    band = _band_from_anchor(anchor, T, MAT)
    x, y = _grid()
    a2, a3 = anchor(x, y)
    b2, b3 = band(x, y)
    fixed, _ = dac.affine_wcs(_gwcs(band), T, MAT)
    f2, f3 = fixed.get_transform('detector', 'v2v3')(x, y)
    # residual is second order: (t and M) * M * lever ~ 1e-4 mas
    assert np.hypot(f2 - a2, f3 - a3).max() * 1e3 < 1e-3
    err_before = np.hypot(b2 - a2, b3 - a3) * 1e3
    assert err_before.min() > 0.5 and err_before.max() > 4      # mas; the term is real
    neg = tuple(tuple(-v for v in r) for r in MAT)
    wrong, _ = dac.affine_wcs(_gwcs(band), (-T[0], -T[1]), neg)
    w2, w3 = wrong.get_transform('detector', 'v2v3')(x, y)
    err_wrong = np.hypot(w2 - a2, w3 - a3) * 1e3
    assert np.allclose(err_wrong / err_before, 2.0, rtol=2e-3)


def test_pure_rotation_matrix_matches_rotation_correction():
    # a skew matrix of r ppm is a rotation by r*1e-6 rad about the same pivot
    w = _gwcs(_anchor_model())
    arcsec = 10.0
    r = np.radians(arcsec / 3600.0) * 1e6
    a, _ = dac.affine_wcs(w, (0.0, 0.0), ((0.0, -r), (r, 0.0)))
    b, _ = drc.rotated_wcs(w, arcsec)
    x, y = _grid()
    pa = a.get_transform('detector', 'v2v3')(x, y)
    pb = b.get_transform('detector', 'v2v3')(x, y)
    # first order agreement; the skew matrix lacks the cos(r)-1 ~ r^2/2 term
    assert np.hypot(pa[0] - pb[0], pa[1] - pb[1]).max() * 1e3 < 1e-3


def test_diagonal_matrix_matches_scale_correction():
    w = _gwcs(_anchor_model())
    a, pa = dac.affine_wcs(w, (0.0, 0.0), ((-34.0, 0.0), (0.0, -34.0)))
    b, pb = dsc.scaled_wcs(w, -34.0)
    assert np.allclose(pa, pb, atol=1e-12)
    x, y = _grid()
    va = a.get_transform('detector', 'v2v3')(x, y)
    vb = b.get_transform('detector', 'v2v3')(x, y)
    assert np.hypot(va[0] - vb[0], va[1] - vb[1]).max() * 1e3 < 1e-6


# --- pivot, subarray, bounding box, inverse, verification ---------------------

def test_subarray_pivot_is_full_frame_centre():
    from astropy.modeling import models as M
    xs, ys = 993, 1121
    full = _anchor_model()
    sub = (M.Shift(xs - 1) & M.Shift(ys - 1)) | full
    out_full, pv_full = dac.affine_wcs(_gwcs(full), T, MAT)
    out_sub, pv_sub = dac.affine_wcs(_gwcs(sub, bbox=((-0.5, 63.5), (-0.5, 63.5))), T, MAT,
                                     xstart=xs, ystart=ys)
    assert np.allclose(pv_sub, pv_full, atol=1e-10)
    assert np.allclose(pv_full, _anchor_model()(*CEN), atol=1e-10)
    x, y = _grid(5, 0, 63)
    a = out_sub.get_transform('detector', 'v2v3')(x, y)
    b = out_full.get_transform('detector', 'v2v3')(x + xs - 1, y + ys - 1)
    assert np.allclose(a, b, atol=1e-10)


def test_bounding_box_and_inverse_survive():
    w = _gwcs(_anchor_model())
    out, _ = dac.affine_wcs(w, T, MAT)
    assert tuple(map(tuple, out.bounding_box)) == tuple(map(tuple, w.bounding_box))
    t = out.get_transform('detector', 'v2v3')
    x, y = _grid()
    xr, yr = t.inverse(*t(x, y))
    assert np.allclose(xr, x, atol=1e-8) and np.allclose(yr, y, atol=1e-8)
    v = w.get_transform('detector', 'v2v3')(x, y)
    assert np.allclose(v, _anchor_model()(x, y), atol=1e-12)      # input untouched


def test_verify_rejects_other_transform():
    w = _gwcs(_anchor_model())
    out, pivot = dac.affine_wcs(w, T, MAT)
    assert dac.verify_affine(w, out, pivot, T, MAT, (2048, 2048)) < 1e-6
    with pytest.raises(dac.DetectorAffineError, match="verification failed"):
        dac.verify_affine(w, out, pivot, (-T[0], -T[1]), MAT, (2048, 2048))
    with pytest.raises(dac.DetectorAffineError, match="verification failed"):
        dac.verify_affine(w, out, pivot, T, ((0.0, 0.0), (0.0, 0.0)), (2048, 2048))


def test_verify_rejects_a_stale_inverse():
    # forward right, inverse still the uncorrected one: 3 mas ~ 0.1 px at 31 mas/px
    import copy
    w = _gwcs(_anchor_model())
    out, pivot = dac.affine_wcs(w, T, MAT)
    t1 = out.get_transform('detector', 'v2v3')
    bad = copy.deepcopy(t1)
    bad.inverse = w.get_transform('detector', 'v2v3').inverse
    broken = copy.deepcopy(out)
    broken.set_transform('detector', 'v2v3', bad)
    with pytest.raises(dac.DetectorAffineError, match="round trip"):
        dac.verify_affine(w, broken, pivot, T, MAT, (2048, 2048))


# --- table lookup ------------------------------------------------------------

def test_lookup_none_without_rows():
    tbl = _table([_row()])
    assert dac.lookup_affine('10678', 'NRCA3', 'F200W', 'CLEAR', REF, table=tbl) is None
    assert dac.lookup_affine('10678', 'NRCA1', 'F150W', 'CLEAR', REF, table=tbl) is None
    # another program with the same detector/filter/reference is NOT corrected
    assert dac.lookup_affine('2221', 'NRCA3', 'F150W', 'CLEAR', REF, table=tbl) is None


def test_lookup_match_normalises_program_case_and_crds_prefix():
    tbl = _table([_row()])
    for prog in ('10678', '010678', 10678):
        r = dac.lookup_affine(prog, 'nrca3', 'f150w', None, 'crds://' + REF, table=tbl)
        assert r is not None and float(r['t_v2_mas']) == pytest.approx(T[0])


def test_lookup_refuses_other_reference_and_duplicates():
    tbl = _table([_row()])
    with pytest.raises(dac.DetectorAffineError, match="re-measure"):
        dac.lookup_affine('10678', 'NRCA3', 'F150W', 'CLEAR',
                          'jwst_nircam_distortion_9999.asdf', table=tbl)
    with pytest.raises(dac.DetectorAffineError, match="expected one"):
        dac.lookup_affine('10678', 'NRCA3', 'F150W', 'CLEAR', REF,
                          table=_table([_row(), _row()]))


def test_shipped_table_sanity():
    tbl = dac.load_affine_table()
    assert set(tbl['program']) == {'10678'}
    assert set(tbl['pupil']) == {'CLEAR'}
    assert set(tbl['filter']) == {'F480M', 'F212N'}
    for r in tbl:
        assert r['n_tiles'] >= 60


def test_shipped_f480m_rows_are_rotation_only():
    """F480M carries the module rotation onto the CORRECTED F212N; the shift and
    the scale are F212N's error (Roman, VIRAC2 and Gaia agree), so copying them
    would move F480M off the sky."""
    tbl = dac.load_affine_table()
    lw = tbl[tbl['filter'] == 'F480M']
    assert sorted(lw['detector']) == ['NRCALONG', 'NRCBLONG']
    assert set(lw['anchor_filter']) == {'F212N'}
    refs = {r['detector']: r['distortion_ref'] for r in lw}
    assert refs == {'NRCALONG': 'jwst_nircam_distortion_0269.asdf',
                    'NRCBLONG': 'jwst_nircam_distortion_0314.asdf'}
    for r in lw:
        assert r['t_v2_mas'] == 0 and r['t_v3_mas'] == 0
        assert r['m22_ppm'] == 0 and r['m33_ppm'] == 0
        assert r['m23_ppm'] == -r['m32_ppm']
        assert r['m_err_ppm'] < 2
    a, b = (lw[lw['detector'] == d][0] for d in ('NRCALONG', 'NRCBLONG'))
    # rotation w = m32 onto the corrected F212N: measured onto uncorrected F212N
    # -49.2 / +12.9, plus the rotation the F212N self-calibration rows give each
    # module, +3.0 / +6.1; a direct per-frame Roman fit of F480M gives -36 / +24
    assert a['m32_ppm'] == pytest.approx(-46.1, abs=1)
    assert b['m32_ppm'] == pytest.approx(+19.0, abs=1)


_LAYOUT = {'A1': (34, -34), 'A2': (34, 34), 'A3': (-34, -34), 'A4': (-34, 34),
           'B1': (-34, 34), 'B2': (-34, -34), 'B3': (34, 34), 'B4': (34, -34)}   # V2V3 arcsec


def test_shipped_f212n_rows_are_selfcal_shifts_with_overlap_module_term():
    """F212N carries -D: each detector's 10678 within-band self-calibration shift
    relative to its module mean, which points INWARD (the detectors sit too far from
    their module centre), plus a module term from production tile overlaps (equal and
    opposite between the modules; the common part is the field tie).  No matrix."""
    tbl = dac.load_affine_table()
    sw = tbl[tbl['filter'] == 'F212N']
    assert sorted(sw['detector']) == [f'NRC{m}{i}' for m in 'AB' for i in range(1, 5)]
    assert set(sw['anchor_filter']) == {'SELFCAL+OVERLAP'}
    assert len(set(sw['distortion_ref'])) == 8
    for c in ('m22_ppm', 'm23_ppm', 'm32_ppm', 'm33_ppm', 'm_err_ppm'):
        assert all(sw[c] == 0)
    for r in sw:
        assert 0 < r['t_err_mas'] < 0.2
    T = {r['detector']: np.array([r['t_v2_mas'], r['t_v3_mas']]) for r in sw}
    ta = np.mean([T[f'NRCA{i}'] for i in range(1, 5)], 0)
    tb = np.mean([T[f'NRCB{i}'] for i in range(1, 5)], 0)
    assert ta + tb == pytest.approx([0, 0], abs=0.01)
    # A-B correction = overlap module term mean(D_B) - mean(D_A) = (-6.06, -0.86), in
    # the dva frame; self-calibration alone gives (-3.92, -2.48)
    assert ta - tb == pytest.approx([-6.06, -0.86], abs=0.05)
    for m, tm in (('A', ta), ('B', tb)):
        x = np.array([_LAYOUT[f'{m}{i}'] for i in range(1, 5)], float)
        d = np.array([T[f'NRC{m}{i}'] - tm for i in range(1, 5)])
        scale = 1e3 * np.sum(x * d) / np.sum(x * x)          # ppm of the layout
        assert -50 < scale < -15                              # -23 / -41
        assert np.abs(d).max() < 2.5


def test_merge_table_rows_replaces_only_its_program_filter(tmp_path):
    path = tmp_path / 'tbl.ecsv'
    one = _table([_row(det='NRCALONG', filt='F480M'), _row(det='NRCBLONG', filt='F480M')])
    one.meta['comments'] = ['[10678 F480M] first solve']
    dac.merge_table_rows(one, path)
    two = _table([_row(det='NRCA1', filt='F212N', t=(-2.6, 0.0))])
    two.meta['comments'] = ['[10678 F212N] sw solve']
    dac.merge_table_rows(two, path)
    again = _table([_row(det='NRCALONG', filt='F480M', t=(0.0, 0.0))])
    again.meta['comments'] = ['[10678 F480M] second solve']
    out = dac.merge_table_rows(again, path)
    back = dac.load_affine_table(path)
    assert sorted(zip(back['filter'], back['detector'])) == [('F212N', 'NRCA1'),
                                                           ('F480M', 'NRCALONG')]
    assert back[back['filter'] == 'F480M'][0]['t_v2_mas'] == 0.0
    notes = back.meta['comments']
    assert notes[:len(dac.TABLE_HEADER)] == dac.TABLE_HEADER
    # three merges: the header is written once, never stacked
    assert all(notes.count(h) == 1 for h in dac.TABLE_HEADER)
    assert '[10678 F212N] sw solve' in notes and '[10678 F480M] second solve' in notes
    assert '[10678 F480M] first solve' not in notes
    assert len(out) == 2


# --- preconditions and the apply path ----------------------------------------

def test_preconditions():
    assert dac.check_apply_preconditions(fits.Header()) == 'go'
    assert dac.check_apply_preconditions(fits.Header({dac.MARKER: True})) == 'skip'
    assert dac.check_apply_preconditions(
        fits.Header({dac.MARKER: True, 'RAOFFSET': 1e-5})) == 'skip'
    assert dac.check_apply_preconditions(fits.Header({'RAOFFSET': 1e-5})) == 'stale'
    with pytest.raises(dac.DetectorAffineError, match="pending"):
        dac.check_apply_preconditions(fits.Header({dac.PENDING: True}))
    assert dac.check_apply_preconditions(fits.Header({drc.MARKER: True, dsc.MARKER: True})) == 'go'


def test_enabled_switch(monkeypatch):
    monkeypatch.delenv('DETECTOR_AFFINE_CORRECTION', raising=False)
    assert dac.correction_enabled()
    monkeypatch.setenv('DETECTOR_AFFINE_CORRECTION', '0')
    assert not dac.correction_enabled()
    monkeypatch.setenv('DETECTOR_AFFINE_CORRECTION', '1')
    assert dac.correction_enabled()


def test_apply_end_to_end(tmp_path):
    from jwst.datamodels import ImageModel
    big_t, big_m = (40.0, -25.0), ((500.0, 300.0), (-200.0, 400.0))   # large, so measurable
    tbl = _table([_row(t=big_t, m=big_m)])
    fn = _frame(tmp_path / "syn_crf.fits")
    grid = np.mgrid[0:64:8, 0:64:8][::-1]
    v0 = ImageModel(fn).meta.wcs.get_transform('detector', 'v2v3')(*grid)
    s0 = _sky(fn)

    out = dac.apply_detector_affine_correction(fn, table=tbl, verbose=False)
    assert out == (big_t, big_m)
    v1 = ImageModel(fn).meta.wcs.get_transform('detector', 'v2v3')(*grid)
    h = fits.getheader(fn, ('SCI', 1))
    exp = dac.affine_about_pivot_model(h['DAFFPV2'], h['DAFFPV3'], big_t, big_m)(*v0)
    assert np.hypot(v1[0] - exp[0], v1[1] - exp[1]).max() * 1e3 < 1e-6
    assert np.allclose((h['DAFFPV2'], h['DAFFPV3']), _anchor_model()(*CEN), atol=1e-9)
    assert h[dac.MARKER] is True and h[dac.PENDING] is False
    assert (h['DAFFT2'], h['DAFFT3']) == big_t
    assert h['DAFFM23'] == 300.0 and h['DAFFM32'] == -200.0
    assert h['DAFFREF'] == REF and h['DAFFANC'] == 'F212N'
    assert h['SIPGWMAX'] < 0.05
    s1 = _sky(fn)
    assert _sep_mas(s1, s0).min() > 10                    # ~47 mas shift moved every pixel
    from astropy.wcs import WCS
    s = WCS(h, relax=True).pixel_to_world_values(np.array([5.0, 50.0]), np.array([7.0, 40.0]))
    g = _sky(fn, [5.0, 50.0], [7.0, 40.0])
    assert np.allclose(s[0], g[0], atol=1e-7) and np.allclose(s[1], g[1], atol=1e-7)

    # idempotent
    assert dac.apply_detector_affine_correction(fn, table=tbl, verbose=False) is None
    s2 = _sky(fn)
    assert np.array_equal(s2[0], s1[0]) and np.array_equal(s2[1], s1[1])


def test_apply_after_scale_correction_composes(tmp_path):
    from jwst.datamodels import ImageModel
    stbl = Table(rows=[('NRCA3', 'F150W', 'CLEAR', REF, -500.0, 500.0, 500.0)],
                 names=dsc.TABLE_COLUMNS)
    tbl = _table([_row()])
    fn = _frame(tmp_path / "syn_crf.fits")
    grid = np.mgrid[0:64:8, 0:64:8][::-1]
    v0 = ImageModel(fn).meta.wcs.get_transform('detector', 'v2v3')(*grid)
    dsc.apply_distortion_scale_correction(fn, table=stbl, verbose=False)
    dac.apply_detector_affine_correction(fn, table=tbl, verbose=False)
    v1 = ImageModel(fn).meta.wcs.get_transform('detector', 'v2v3')(*grid)
    h = fits.getheader(fn, ('SCI', 1))
    assert h[dsc.MARKER] is True and h[dac.MARKER] is True
    exp = dac.affine_about_pivot_model(h['DAFFPV2'], h['DAFFPV3'], T, MAT)(
        *dsc.scale_about_pivot_model(h['DSCLPV2'], h['DSCLPV3'], -500.0)(*v0))
    assert np.hypot(v1[0] - exp[0], v1[1] - exp[1]).max() * 1e3 < 1e-6


def test_apply_skips_other_program_and_frames_without_row(tmp_path):
    tbl = _table([_row()])
    for i, (prog, filt) in enumerate((('2221', 'F150W'), ('10678', 'F200W'))):
        fn = _frame(tmp_path / f"syn{i}_crf.fits", program=prog, filt=filt)
        before = _sky(fn)
        assert dac.apply_detector_affine_correction(fn, table=tbl, verbose=False) is None
        h = fits.getheader(fn, ('SCI', 1))
        assert dac.MARKER not in h and dac.PENDING not in h
        after = _sky(fn)
        assert np.array_equal(before[0], after[0]) and np.array_equal(before[1], after[1])


def test_apply_refuses_mismatched_reference(tmp_path):
    tbl = _table([_row()])
    fn = _frame(tmp_path / "syn_crf.fits", ref='crds://jwst_nircam_distortion_0999.asdf')
    with pytest.raises(dac.DetectorAffineError, match="re-measure"):
        dac.apply_detector_affine_correction(fn, table=tbl, verbose=False)
    assert dac.PENDING not in fits.getheader(fn, ('SCI', 1))


def test_apply_leaves_shift_aligned_frame_and_says_so(tmp_path, capsys):
    tbl = _table([_row()])
    fn = _frame(tmp_path / "syn_crf.fits", raoffset=1e-5)
    before = _sky(fn)
    assert dac.apply_detector_affine_correction(fn, table=tbl, verbose=False) is None
    assert "Regenerate it from _cal" in capsys.readouterr().out
    h = fits.getheader(fn, ('SCI', 1))
    assert dac.MARKER not in h and dac.PENDING not in h
    after = _sky(fn)
    assert np.array_equal(before[0], after[0])


def test_apply_refuses_crashed_frame(tmp_path):
    tbl = _table([_row()])
    fn = _frame(tmp_path / "syn_crf.fits")
    with fits.open(fn, mode='update') as h:
        h['SCI'].header[dac.PENDING] = True
    with pytest.raises(dac.DetectorAffineError, match="pending"):
        dac.apply_detector_affine_correction(fn, table=tbl, verbose=False)


def test_configured_hook_respects_switch(tmp_path, monkeypatch, capsys):
    tbl = _table([_row()])
    fn = _frame(tmp_path / "syn_crf.fits")
    monkeypatch.setenv('DETECTOR_AFFINE_CORRECTION', '0')
    assert dac.apply_configured_detector_affine_correction(fn, table=tbl) is None
    assert "NOT applied" in capsys.readouterr().out
    assert dac.MARKER not in fits.getheader(fn, ('SCI', 1))
    monkeypatch.delenv('DETECTOR_AFFINE_CORRECTION')
    assert dac.apply_configured_detector_affine_correction(fn, table=tbl, verbose=False) == (T, MAT)
    assert fits.getheader(fn, ('SCI', 1))[dac.MARKER] is True


# ---------------------------------------------------------------------------
# wiring.  fix_alignment needs CRDS and real exposures, so these read the
# source: what they pin is that the hook is CALLED, where, and that the
# catalog carries its stamp -- removing either used to leave every test green.
# ---------------------------------------------------------------------------

_PKG = pathlib.Path(__file__).resolve().parents[2]
_REPO = _PKG.parent


def _call_name(node):
    f = node.func
    return f.id if isinstance(f, ast.Name) else f.attr if isinstance(f, ast.Attribute) else None


def _fix_alignment():
    tree = ast.parse((_PKG / 'reduction' / 'PipelineRerunNIRCAM-LONG.py').read_text())
    found = [n for n in ast.walk(tree)
             if isinstance(n, ast.FunctionDef) and n.name == 'fix_alignment']
    assert len(found) == 1, 'expected exactly one fix_alignment'
    return found[0]


def test_fix_alignment_calls_the_hook_between_scale_and_filter_frame():
    """After the DVA/static/rotation/scale terms (it composes with them) and
    before the filter-frame placement, the roll and the reference tie (which
    are measured on frames that already carry it)."""
    fa = _fix_alignment()
    calls = {}
    for n in ast.walk(fa):
        if isinstance(n, ast.Call) and _call_name(n):
            calls.setdefault(_call_name(n), []).append(n.lineno)
    hook = calls.get('apply_configured_detector_affine_correction', [])
    assert len(hook) == 1, 'fix_alignment no longer calls the detector-affine hook exactly once'
    assert max(calls['apply_distortion_scale_correction']) < hook[0], 'hook moved before the scale term'
    assert hook[0] < min(calls['apply_configured_filter_frame_correction']), 'hook moved after filter-frame'
    assert hook[0] < min(calls['ensure_roll_correction']), 'hook moved after the roll'


def test_fix_alignment_hook_is_not_gated_by_the_caller():
    """The hook carries its own switch (DETECTOR_AFFINE_CORRECTION) and table
    lookup; a caller-side `if` would silently skip the default-on rows."""
    top = [s for s in _fix_alignment().body
           if isinstance(s, ast.Expr) and isinstance(s.value, ast.Call)
           and _call_name(s.value) == 'apply_configured_detector_affine_correction']
    assert len(top) == 1, 'the hook call is no longer a top-level statement of fix_alignment'


def test_catalog_generation_stamp_carries_daff_keys():
    """A catalog fit on corrected frames records it (DAFFCORR, DAFFANC), so a
    stale catalog or a re-solve on corrected inputs is detectable."""
    tree = ast.parse((_PKG / 'photometry' / 'crowdsource_catalogs_long.py').read_text())
    pairs = None
    for n in ast.walk(tree):
        if isinstance(n, ast.For) and isinstance(n.iter, ast.Tuple):
            try:
                cand = ast.literal_eval(n.iter)
            except ValueError:
                continue
            if ('CAL_VER', 'WCSGCAL') in cand:
                pairs = cand
                break
    assert pairs is not None, 'could not find the catalog generation-stamp loop'
    assert (dac.MARKER, dac.MARKER) in pairs
    assert ('DAFFANC', 'DAFFANC') in pairs


def _solver():
    path = _REPO / 'scripts' / 'analysis' / 'solve_detector_affine_10678.py'
    spec = importlib.util.spec_from_file_location('solve_detector_affine_10678', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _solver_inputs(root, s, obs, catalog_marked=False, frame_marked=False):
    (root / 'catalogs').mkdir(exist_ok=True)
    for band in (s.ANCHOR, s.BAND):
        t = Table({'x': [1.0]})
        if band == s.BAND and catalog_marked:
            t.meta[dac.MARKER] = True
        t.write(s._catalog(str(root), band, 'nrca', obs))
    pipe = root / s.BAND / 'pipeline'
    pipe.mkdir(parents=True, exist_ok=True)
    hdul = fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(name='SCI')])
    if frame_marked:
        hdul['SCI'].header[dac.MARKER] = True
    hdul.writeto(pipe / f'jw{s.PROGRAM}{obs}001_02101_00001_nrcalong_destreak_o{obs}_crf.fits')


@pytest.mark.parametrize('catalog_marked, frame_marked',
                         [(True, False), (False, True), (True, True)])
def test_solver_refuses_inputs_that_already_carry_the_correction(tmp_path, catalog_marked,
                                                                 frame_marked):
    """Regenerated tiles measure the residual; mixing them in shrinks the
    table toward zero while test_shipped_table_sanity still passes."""
    s = _solver()
    _solver_inputs(tmp_path, s, '001', catalog_marked, frame_marked)
    r = s.measure((str(tmp_path), '001', 'nrca'))
    assert r['daffcorr'] and dac.MARKER in r['error']
    clean = [dict(obs=f'{i:03d}', mod=m, t=[0.0, 0.0], M=[[0.0, 0.0], [0.0, 0.0]], refs=[REF])
             for i in range(2, 22) for m in ('nrca', 'nrcb')]
    with pytest.raises(SystemExit, match=dac.MARKER):
        s.aggregate(clean + [r], _empty_anchor_table(tmp_path))
    assert len(s.aggregate(clean, _empty_anchor_table(tmp_path))) == 2


def _empty_anchor_table(tmp_path):
    path = tmp_path / 'anchor_none.ecsv'
    _table([_row(det='NRCALONG', filt='F480M')]).write(path, format='ascii.ecsv', overwrite=True)
    return path


_MODC = {'A': np.array([86.0, -493.0]), 'B': np.array([-89.0, -493.0])}
_SIDE = 63.0                                    # SW detector side, arcsec


def _sw_grids(n=16):
    """Synthetic SW geometry for ``anchor_rotation``: each detector a uniform n x n grid of
    side _SIDE about its centre, centres at _LAYOUT about the module centre _MODC."""
    g = np.linspace(-_SIDE / 2, _SIDE / 2, n)
    xx, yy = np.meshgrid(g, g)
    out = {}
    for k, xy in _LAYOUT.items():
        p = _MODC[k[0]] + np.asarray(xy, float)
        out[f'NRC{k}'] = (np.c_[xx.ravel(), yy.ravel()] + p, p)
    return out


def _dilution(n=16):
    """Share of a detector-centre pattern in the module-wide least-squares gradient:
    a^2 / (a^2 + interior variance per axis) for the _sw_grids layout."""
    var = _SIDE ** 2 / 12 * (n + 1) / (n - 1)
    return 34.0 ** 2 / (34.0 ** 2 + var)


def _anchor_table(tmp_path, th_a=10.0, th_b=10.0, rows=None):
    """A table whose F212N rows are one rigid similarity per module (rotation th_a on
    NRCA, th_b on NRCB, scale -9 ppm) plus a module shift: the rotation reaches F480M,
    the scale and shift must not."""
    path = tmp_path / 'anchor.ecsv'
    if rows is None:
        grids = _sw_grids()
        rows = []
        for m, th in (('A', th_a), ('B', th_b)):
            S = np.array([[-9.0, -th], [th, -9.0]])
            for i in range(1, 5):
                det = f'NRC{m}{i}'
                t = np.array([-2.0 if m == 'A' else 2.0, 0.5]) + 1e-3 * S @ (grids[det][1] - _MODC[m])
                rows.append(_row(det=det, filt='F212N', t=tuple(t), m=tuple(map(tuple, S))))
    _table(rows).write(path, format='ascii.ecsv', overwrite=True)
    return path


def test_solver_stores_only_the_rotation(tmp_path):
    """Shift and symmetric matrix part are measured and noted, not applied."""
    s = _solver()
    lines = [dict(obs=f'{i:03d}', mod=m, t=[3.0, -0.1], M=[[18.0, 61.0 + (i % 3)], [-37.0, 12.0]],
                  refs=[REF]) for i in range(2, 22) for m in ('nrca', 'nrcb')]
    tbl = s.aggregate(lines, _empty_anchor_table(tmp_path))
    for r in tbl:
        assert r['t_v2_mas'] == 0 and r['t_v3_mas'] == 0
        assert r['m22_ppm'] == 0 and r['m33_ppm'] == 0
        w = (-37.0 - (61.0 + np.mean([i % 3 for i in range(2, 22)]))) / 2
        assert r['m32_ppm'] == pytest.approx(w, abs=0.01)
        assert r['m23_ppm'] == -r['m32_ppm']
    assert all(c.startswith('[10678 F480M]') for c in tbl.meta['comments'])


def _lw_lines(anchor_daffcorr=False):
    return [dict(obs=f'{i:03d}', mod=m, t=[0.0, 0.0], M=[[0.0, 40.0], [-40.0, 0.0]], refs=[REF],
                 anchor_daffcorr=anchor_daffcorr) for i in range(2, 22) for m in ('nrca', 'nrcb')]


def test_solver_adds_the_uncorrected_anchor_rotation_only(tmp_path):
    """Measured onto UNCORRECTED F212N, the F212N rows' rotation is added (per
    module); their scale and shift are F212N's own error and are not."""
    s = _solver()
    tbl = s.aggregate(_lw_lines(), _anchor_table(tmp_path, th_a=10.0, th_b=6.0), grids=_sw_grids())
    a, b = (tbl[tbl['detector'] == d][0] for d in ('NRCALONG', 'NRCBLONG'))
    assert a['m32_ppm'] == pytest.approx(-40.0 + 10.0, abs=0.01)
    assert b['m32_ppm'] == pytest.approx(-40.0 + 6.0, abs=0.01)
    for r in tbl:
        assert r['m23_ppm'] == -r['m32_ppm']
        assert r['m22_ppm'] == r['m33_ppm'] == 0
        assert r['t_v2_mas'] == r['t_v3_mas'] == 0


def test_solver_adds_nothing_onto_a_corrected_anchor_and_refuses_a_mix(tmp_path):
    s = _solver()
    tbl = s.aggregate(_lw_lines(anchor_daffcorr=True), _anchor_table(tmp_path))
    assert all(r['m32_ppm'] == pytest.approx(-40.0, abs=0.01) for r in tbl)
    mixed = _lw_lines() + _lw_lines(anchor_daffcorr=True)[:2]
    with pytest.raises(SystemExit, match='some carry'):
        s.aggregate(mixed, _anchor_table(tmp_path))


def test_anchor_rotation_of_detector_shifts_and_of_in_place_rotations(tmp_path):
    """The rotation F480M sees from F212N rows is the module-wide least-squares one:
    shifts of the four detector centres that turn about the module centre count with
    weight a^2 / (a^2 + interior variance); rotating each detector about its own
    centre counts with the rest; a scale pattern adds nothing."""
    s = _solver()
    grids, w0, f = _sw_grids(), 8.0, _dilution()
    shift_rows, inplace_rows = [], []
    for m in 'AB':
        for i in range(1, 5):
            det = f'NRC{m}{i}'
            x, y = _LAYOUT[f'{m}{i}']
            # rotation w0 (urad) of the centre plus a -30 ppm scale pattern, in mas
            t = (1e-3 * (-w0 * y - 30.0 * x), 1e-3 * (w0 * x - 30.0 * y))
            shift_rows.append(_row(det=det, filt='F212N', t=t, m=((0, 0), (0, 0))))
            inplace_rows.append(_row(det=det, filt='F212N', t=(0.0, 0.0),
                                     m=((0, -w0), (w0, 0))))
    w, n = s.anchor_rotation(_anchor_table(tmp_path, rows=shift_rows), 'nrca', grids=grids)
    assert n == 4 and w == pytest.approx(w0 * f, rel=1e-6)
    w, _ = s.anchor_rotation(_anchor_table(tmp_path, rows=inplace_rows), 'nrcb', grids=grids)
    assert w == pytest.approx(w0 * (1 - f), rel=1e-6)
    # a rigid rotation of the module is exactly its rotation
    w, _ = s.anchor_rotation(_anchor_table(tmp_path, th_a=7.0), 'nrca', grids=grids)
    assert w == pytest.approx(7.0, rel=1e-6)
    assert s.anchor_rotation(_empty_anchor_table(tmp_path), 'nrca') == (0.0, 0)


# --- the F212N solver: within-band module term + Roman similarity ----------

def _sw_solver():
    path = _REPO / 'scripts' / 'analysis' / 'solve_f212n_module_translation_10678.py'
    spec = importlib.util.spec_from_file_location('solve_f212n_module_translation_10678', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


WB_BA = np.array([-3.9, -2.5])            # within-band mean(D_B) - mean(D_A), mas
S_TRUE = (-9.0, 10.0)                     # rigid similarity Roman leaves: scale ppm, rotation urad


def _sw_line(obs, mod, pv2, refs=None, s_true=S_TRUE, common=(1.0, -0.5)):
    """One tile/module whose Roman module-centre translation is what a within-band
    term WB_BA plus a rigid similarity s_true about the SW centre would leave."""
    dets = [f'{mod.upper()}{i}' for i in range(1, 5)]
    pivots = {d: [pv2 + (i - 2.5) * 33.0, -493.0 + (i % 2) * 33.0] for i, d in enumerate(dets, 1)}
    centre = np.mean(list(pivots.values()), 0)
    c0 = np.array([-1.5, -476.5])         # mean of the A (pv2=86) and B (pv2=-89) centres
    s_ppm, th = s_true
    S = np.array([[s_ppm, -th], [th, s_ppm]])
    # residual Roman - JWST = -(error); error_A = -WB_BA/2, error_B = +WB_BA/2 (D gauge),
    # plus the rigid similarity Roman sees; the common part is the field tie
    err = (-0.5 if mod == 'nrca' else 0.5) * WB_BA
    t = -err + 1e-3 * S @ (centre - c0) + np.asarray(common)
    return dict(obs=obs, mod=mod, n=500, t=list(t), sem=[0.3, 0.3], tie=[0.0, 0.0],
                refs=refs or {d: [f'jwst_nircam_distortion_{d}.asdf'] for d in dets},
                pivots=pivots, frame='x',
                sim=dict(centre=centre.tolist(), t=t.tolist(), s_ppm=s_ppm, th_urad=th, n=500))


def _sw_lines(n=20, **kw):
    return [_sw_line(f'{i:03d}', 'nrca', 86.0, **kw) for i in range(n)] + \
           [_sw_line(f'{i:03d}', 'nrcb', -89.0, **kw) for i in range(n)]


def _wb(ba=WB_BA):
    return (np.asarray(ba, float), np.array([0.02, 0.03]), {}, {})


def test_sw_solver_rows_are_within_band_term_plus_rigid_similarity():
    """Rows = within-band module translation + S about the SW centre; S is what
    closes the Roman module-centre A-B after the within-band rows; the common
    part (field tie) is not applied."""
    s = _sw_solver()
    tbl = s.aggregate(_sw_lines(), _wb())
    assert sorted(tbl['detector']) == [f'NRC{m}{i}' for m in 'AB' for i in range(1, 5)]
    assert set(tbl['anchor_filter']) == {'SELFCAL+ROMAN_F213'}
    for r in tbl:     # one similarity on every detector
        assert r['m22_ppm'] == pytest.approx(S_TRUE[0], abs=0.01)
        assert r['m33_ppm'] == r['m22_ppm']
        assert r['m32_ppm'] == pytest.approx(S_TRUE[1], abs=0.01)
        assert r['m23_ppm'] == -r['m32_ppm']
    T = {r['detector']: np.array([r['t_v2_mas'], r['t_v3_mas']]) for r in tbl}
    a = np.mean([T[f'NRCA{i}'] for i in range(1, 5)], 0)
    b = np.mean([T[f'NRCB{i}'] for i in range(1, 5)], 0)
    assert a + b == pytest.approx([0.0, 0.0], abs=2e-3)          # no field tie
    # the A-B of the rows = within-band term + the similarity over the module separation
    sep = np.array([86.0 + 89.0, 0.0])
    S = np.array([[S_TRUE[0], -S_TRUE[1]], [S_TRUE[1], S_TRUE[0]]])
    assert a - b == pytest.approx(WB_BA + 1e-3 * S @ sep, abs=2e-3)
    # a pure within-band term (no similarity) gives a pure module translation
    tbl0 = s.aggregate(_sw_lines(s_true=(0.0, 0.0)), _wb())
    for r in tbl0:
        sign = 1 if r['detector'].startswith('NRCA') else -1
        assert (r['t_v2_mas'], r['t_v3_mas']) == pytest.approx(tuple(sign * WB_BA / 2), abs=2e-3)
        assert r['m22_ppm'] == pytest.approx(0, abs=0.01) and r['m32_ppm'] == pytest.approx(0, abs=0.01)
    assert all(c.startswith('[10678 F212N]') for c in tbl.meta['comments'])


def test_fit_similarity_recovers_an_injected_similarity_with_its_signs():
    """r = t + 1e-3 [[s, -th], [th, s]] dv: an injected (t, s, th) comes back,
    signs included, through noise and 5% gross outliers."""
    fit = _sw_solver().fit_similarity
    rng = np.random.default_rng(3)
    dv = rng.uniform(-60, 60, (800, 2))                       # arcsec about the pivot
    truth = (1.5, -0.8, -12.0, 25.0)                          # mas, mas, ppm, urad
    t2, t3, sc, th = truth
    r = np.c_[t2 + 1e-3 * (sc * dv[:, 0] - th * dv[:, 1]),
              t3 + 1e-3 * (th * dv[:, 0] + sc * dv[:, 1])]
    r += rng.normal(0, 0.05, r.shape)
    bad = rng.choice(len(r), 40, replace=False)
    r[bad] += rng.normal(0, 20, (40, 2))
    x, nkeep = fit(dv, r)
    assert x == pytest.approx(truth, abs=0.2)
    assert len(r) - 40 - 10 <= nkeep <= len(r)
    # the opposite rotation is a different answer, not a sign the fit ignores
    x2, _ = fit(dv, np.c_[r[:, 0] + 2e-3 * th * dv[:, 1], r[:, 1] - 2e-3 * th * dv[:, 0]])
    assert x2[3] == pytest.approx(-th, abs=0.3)


def test_sw_solver_separation_only_keeps_module_centres_and_drops_inner_scale():
    """scale_on='separation': same module-centre translations (the closure), but
    no scale inside a module; the rotation still acts everywhere."""
    s = _sw_solver()
    full = s.aggregate(_sw_lines(), _wb())
    sep = s.aggregate(_sw_lines(), _wb(), scale_on='separation')
    for r in sep:
        assert r['m22_ppm'] == 0 and r['m33_ppm'] == 0
        assert r['m32_ppm'] == pytest.approx(S_TRUE[1], abs=0.01)
        assert r['m23_ppm'] == -r['m32_ppm']
    for m in 'AB':
        tf = np.mean([(r['t_v2_mas'], r['t_v3_mas']) for r in full if r['detector'][3] == m], 0)
        ts = np.mean([(r['t_v2_mas'], r['t_v3_mas']) for r in sep if r['detector'][3] == m], 0)
        assert ts == pytest.approx(tf, abs=2e-3)
    # within a module the detectors differ only by the rotation now
    a = {r['detector']: np.array([r['t_v2_mas'], r['t_v3_mas']]) for r in sep}
    piv = {d: np.array(v) for d, v in _sw_lines()[0]['pivots'].items()}
    th = S_TRUE[1]
    d = piv['NRCA2'] - piv['NRCA1']
    assert a['NRCA2'] - a['NRCA1'] == pytest.approx(1e-3 * np.array([-th * d[1], th * d[0]]), abs=2e-3)
    with pytest.raises(ValueError, match='scale_on'):
        s.aggregate(_sw_lines(), _wb(), scale_on='inside')


def test_sw_solver_refuses_too_few_tiles_mixed_references_and_old_lines():
    s = _sw_solver()
    with pytest.raises(SystemExit, match='only 5 tiles'):
        s.aggregate(_sw_lines(n=5), _wb())
    lines = _sw_lines()
    lines[0]['refs'] = {f'NRCA{i}': ['other.asdf'] for i in range(1, 5)}
    with pytest.raises(SystemExit, match='several distortion references'):
        s.aggregate(lines, _wb())
    lines = _sw_lines()
    del lines[3]['sim']
    with pytest.raises(SystemExit, match='without the module similarity'):
        s.aggregate(lines, _wb())


def test_sw_solver_reads_the_within_band_json(tmp_path):
    s = _sw_solver()
    path = tmp_path / 'wb.json'
    md = dict(V2=[-3.9, 0.02], V3=[-2.5, 0.03])
    path.write_text(json.dumps(dict(program='10678', band='F212N',
                                    variants=dict(dva=dict(module_B_minus_A=md)))))
    ba, err, _, _ = s.load_within_band(path)
    assert ba.tolist() == [-3.9, -2.5] and err.tolist() == [0.02, 0.03]
    path.write_text(json.dumps(dict(program='10678', band='F480M',
                                    variants=dict(dva=dict(module_B_minus_A=md)))))
    with pytest.raises(SystemExit, match='not 10678 F212N'):
        s.load_within_band(path)


@pytest.mark.parametrize('catalog_marked, frame_marked', [(True, False), (False, True)])
def test_sw_solver_refuses_inputs_that_already_carry_the_correction(tmp_path, catalog_marked,
                                                                    frame_marked):
    s = _sw_solver()
    obs = '001'
    (tmp_path / 'catalogs').mkdir()
    t = Table({'x': [1.0]})
    if catalog_marked:
        t.meta[dac.MARKER] = True
    t.write(s._catalog(str(tmp_path), 'nrca', obs))
    pipe = tmp_path / s.BAND / 'pipeline'
    pipe.mkdir(parents=True)
    hdul = fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(name='SCI')])
    if frame_marked:
        hdul['SCI'].header[dac.MARKER] = True
    hdul.writeto(pipe / f'jw{s.PROGRAM}{obs}001_02101_00001_nrca1_destreak_o{obs}_crf.fits')
    r = s.measure((str(tmp_path), obs, 'nrca'))
    assert r['daffcorr'] and dac.MARKER in r['error']
    with pytest.raises(SystemExit, match=dac.MARKER):
        s.aggregate(_sw_lines() + [r], _wb())


# --- the F212N solver, --anchor selfcal: t = -D per detector ------------------

def _selfcal_D():
    """Synthetic self-calibration D (mas, V2V3; sum 0): module term (B - A) = (-3.9, -2.5)
    plus detectors 30 ppm too far from their module centre."""
    D = {}
    for m, sign in (('A', 1), ('B', -1)):
        for i in range(1, 5):
            x, y = _LAYOUT[f'{m}{i}']
            D[f'NRC{m}{i}'] = (sign * np.array([1.95, 1.25]) + 1e-3 * 30.0 * np.array([x, y]))
    return D


def _wb_json(tmp_path, D=None, variant='dva', spread=True, band='F212N', full=False):
    D = _selfcal_D() if D is None else D
    dets = {d: dict(V2=[float(v[0]), 0.01], V3=[float(v[1]), 0.01]) for d, v in D.items()}
    a = np.mean([v for d, v in D.items() if d.startswith('NRCA')], 0)
    b = np.mean([v for d, v in D.items() if d.startswith('NRCB')], 0)
    rec = dict(detectors=dets, module_B_minus_A=dict(V2=[b[0] - a[0], 0.02], V3=[b[1] - a[1], 0.03]),
               per_tile_summary=dict(n=67, V2_median=-3.9, V2_sd=0.08, V3_median=-2.5, V3_sd=0.2))
    if spread:
        rec['per_tile_within_module'] = {d: dict(V2=[0.0, 0.05, 68], V3=[0.0, 0.1, 68])
                                         for d in D}
    variants = {variant: rec}
    if full:        # production frames: the offsets-table rows moved B - A by (+0.4, -0.15)
        variants['full'] = dict(module_B_minus_A=dict(V2=[b[0] - a[0] + 0.4, 0.06],
                                                      V3=[b[1] - a[1] - 0.15, 0.08]))
    path = tmp_path / f'wb_{variant}.json'
    path.write_text(json.dumps(dict(program='10678', band=band, n_pairs=15000, n_tiles=68,
                                    solved='2026-12-14', variants=variants)))
    return path


def _overlap_fit(tmp_path, dv=(-5.6, -1.0)):
    path = tmp_path / 'fit_results.json'
    path.write_text(json.dumps([
        dict(label='no detector correction, all pairs', npairs=249, dV2=[-5.5, 0.17],
             dV3=[-1.2, 0.25]),
        dict(label='self-cal D (full), all pairs', npairs=249, sA=[4.9, 2.1], sB=[2.0, 1.9],
             dV2=[dv[0], 0.18], dV3=[dv[1], 0.23]),
        dict(label='self-cal D (full), same-module pairs only', npairs=94, sA=[6.3, 3.0])]))
    return path


def _refs():
    return {f'NRC{m}{i}': f'jwst_nircam_distortion_{m}{i}.asdf' for m in 'AB' for i in range(1, 5)}


def test_sw_selfcal_rows_are_minus_D_with_no_matrix(tmp_path):
    s = _sw_solver()
    D = _selfcal_D()
    tbl = s.selfcal_rows(s.load_detector_shifts(_wb_json(tmp_path)), _refs(), n_cal=10)
    assert sorted(tbl['detector']) == [f'NRC{m}{i}' for m in 'AB' for i in range(1, 5)]
    assert set(tbl['anchor_filter']) == {s.ANCHOR_SELFCAL}
    for r in tbl:
        assert (r['t_v2_mas'], r['t_v3_mas']) == pytest.approx(tuple(-D[r['detector']]), abs=1e-3)
        assert r['m22_ppm'] == r['m23_ppm'] == r['m32_ppm'] == r['m33_ppm'] == 0
        assert r['distortion_ref'] == _refs()[r['detector']]
        # error: within-module 1.2533 * 0.1 / sqrt(68) and half the module term's 0.2 / sqrt(67)
        assert r['t_err_mas'] == pytest.approx(
            np.hypot(1.2533 * 0.1 / np.sqrt(68), 0.1 / np.sqrt(67)), abs=1e-3)
        assert r['n_tiles'] == 68
    assert all(c.startswith('[10678 F212N]') for c in tbl.meta['comments'])
    # the note reports the within-module pattern of the CORRECTION: -30 ppm, no rotation
    assert any('-30.0 / -30.0 ppm and +0.0 / +0.0 urad' in c for c in tbl.meta['comments'])


def test_sw_selfcal_refuses_full_frames_missing_spread_and_wrong_refs(tmp_path):
    s = _sw_solver()
    with pytest.raises(SystemExit, match="'full' refused"):
        s.load_detector_shifts(_wb_json(tmp_path, variant='full'), variant='full')
    with pytest.raises(SystemExit, match='per_tile_within_module'):
        s.load_detector_shifts(_wb_json(tmp_path, spread=False))
    with pytest.raises(SystemExit, match='not 10678 F212N'):
        s.load_detector_shifts(_wb_json(tmp_path, band='F480M'))
    D = _selfcal_D()
    del D['NRCB4']
    with pytest.raises(SystemExit, match='expected detectors'):
        s.load_detector_shifts(_wb_json(tmp_path, D=D))
    refs = _refs()
    del refs['NRCA1']
    with pytest.raises(SystemExit, match='distortion references'):
        s.selfcal_rows(s.load_detector_shifts(_wb_json(tmp_path)), refs)


def test_sw_selfcal_distortion_refs_one_per_detector(tmp_path):
    s = _sw_solver()
    pipe = tmp_path / s.BAND / 'pipeline'
    pipe.mkdir(parents=True)

    def cal(obs, det, ref):
        h = fits.PrimaryHDU()
        h.header['R_DISTOR'] = 'crds://' + ref
        fits.HDUList([h, fits.ImageHDU(name='SCI')]).writeto(
            pipe / f'jw{s.PROGRAM}{obs}001_02101_00001_{det.lower()}_cal.fits')
    for obs in ('001', '002'):
        for det, ref in _refs().items():
            cal(obs, det, ref)
    refs, n = s.distortion_refs(str(tmp_path))
    assert refs == _refs() and n == 16
    cal('003', 'NRCA2', 'jwst_nircam_distortion_other.asdf')
    with pytest.raises(SystemExit, match='not one each'):
        s.distortion_refs(str(tmp_path))


def test_within_band_within_module_summary():
    """Per-tile D' = D - module mean; tiles missing a detector of a module are skipped
    for that module only."""
    path = _REPO / 'scripts' / 'analysis' / 'solve_within_band_selfcal_10678.py'
    spec = importlib.util.spec_from_file_location('solve_within_band_selfcal_10678', path)
    wb = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(wb)
    per_det = []
    for ax in (0, 1):
        D = {}
        for k, tile in enumerate(('001', '002', '003')):
            for m, sign in (('a', 1), ('b', -1)):
                for i in range(1, 5):
                    D[(tile, f'nrc{m}{i}')] = (sign * 2.0 + k + (i - 2.5) * (ax + 1), 0.01)
        del D[('003', 'nrcb4')]
        per_det.append(D)
    out = wb.within_module_summary(per_det)
    assert out['NRCA1']['V2'] == pytest.approx([-1.5, 0.0, 3])
    assert out['NRCA4']['V3'] == pytest.approx([3.0, 0.0, 3])
    assert out['NRCB2']['V2'] == pytest.approx([-0.5, 0.0, 2])


def _wb_solver():
    path = _REPO / 'scripts' / 'analysis' / 'solve_within_band_selfcal_10678.py'
    spec = importlib.util.spec_from_file_location('solve_within_band_selfcal_10678', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_within_band_run_solve_writes_the_within_module_summary(tmp_path):
    """Noise-free pairs over three tiles whose module term differs per tile: run_solve
    stores, for every variant, D' = D - module mean of each detector, unchanged by the
    per-tile module term."""
    wb = _wb_solver()
    D0 = {d.lower(): v for d, v in _selfcal_D().items()}
    dets = sorted(D0)
    exps = (('1', '1'), ('1', '2'), ('2', '1'))
    with open(tmp_path / 'selfcal_o001_F212N.jsonl', 'w') as fh:
        for k, tile in enumerate(('001', '002', '003')):
            D = {d: D0[d] + (0.4 * k if d[3] == 'a' else -0.4 * k) for d in dets}
            E = {e: np.array([0.3 * j, -0.2 * j]) for j, e in enumerate(exps)}
            for i, e1 in enumerate(exps):
                for e2 in exps[i + 1:]:
                    for d1 in dets:
                        for d2 in dets:
                            dv = (E[e2] + D[d2]) - (E[e1] + D[d1])
                            val = dict(dv2=float(dv[0]), dv3=float(dv[1]), ev2=0.05, ev3=0.05)
                            fh.write(json.dumps(dict(
                                kind='pair', obs=tile, obs2=tile, band='F212N', d1=d1, d2=d2,
                                v1=e1[0], e1=e1[1], v2=e2[0], e2=e2[1],
                                **{var: val for var in wb.VARIANTS})) + '\n')
    out = wb.run_solve(str(tmp_path), 'F212N')
    for var in wb.VARIANTS:
        summ = out['variants'][var]['per_tile_within_module']
        for m in 'ab':
            mu = np.mean([D0[f'nrc{m}{i}'] for i in range(1, 5)], 0)
            for i in range(1, 5):
                d = f'nrc{m}{i}'
                for ax, j in (('V2', 0), ('V3', 1)):
                    med, sd, n = summ[d.upper()][ax]
                    assert med == pytest.approx(D0[d][j] - mu[j], abs=1e-6)
                    assert sd == pytest.approx(0, abs=1e-6) and n == 3


def test_sw_selfcal_distortion_refs_refuse_a_detector_without_r_distor(tmp_path):
    s = _sw_solver()
    pipe = tmp_path / s.BAND / 'pipeline'
    pipe.mkdir(parents=True)
    for obs in ('001', '002'):
        for det, ref in _refs().items():
            h = fits.PrimaryHDU()
            if det != 'NRCB4':
                h.header['R_DISTOR'] = 'crds://' + ref
            fits.HDUList([h, fits.ImageHDU(name='SCI')]).writeto(
                pipe / f'jw{s.PROGRAM}{obs}001_02101_00001_{det.lower()}_cal.fits')
    with pytest.raises(SystemExit, match="not one each.*NRCB4.*None"):
        s.distortion_refs(str(tmp_path))


def test_sw_selfcal_overlap_is_the_cli_default(tmp_path, monkeypatch):
    """Without --anchor, main writes the self-calibration rows with the overlap module
    term (no Roman input read); --anchor selfcal writes them without it."""
    s = _sw_solver()
    seen = {}
    monkeypatch.setattr(s, 'distortion_refs', lambda root: (_refs(), 16))
    monkeypatch.setattr(s, '_report_and_write', lambda tbl, path: seen.update(tbl=tbl))
    wb = str(_wb_json(tmp_path, full=True))
    fit = str(_overlap_fit(tmp_path))
    s.main(['--within-band', wb, '--root', str(tmp_path), '--overlap-fit', fit])
    assert set(seen['tbl']['anchor_filter']) == {s.ANCHOR_OVERLAP}
    s.main(['--within-band', wb, '--root', str(tmp_path), '--anchor', 'selfcal'])
    assert set(seen['tbl']['anchor_filter']) == {s.ANCHOR_SELFCAL}


def test_sw_detector_grids_use_a_frame_with_the_rows_distortion_ref(tmp_path, monkeypatch):
    """The anchor geometry comes from a _cal frame whose R_DISTOR matches the row's, not
    the first frame of that detector; none matching is refused."""
    from stdatamodels.jwst import datamodels
    s = _solver()
    pipe = tmp_path / s.ANCHOR / 'pipeline'
    pipe.mkdir(parents=True)
    for obs, ref, off in (('001', 'jwst_nircam_distortion_old.asdf', 100.0),
                          ('002', 'jwst_nircam_distortion_A1.asdf', 0.0)):
        h = fits.PrimaryHDU()
        h.header['R_DISTOR'] = 'crds://' + ref
        h.header['OFFSET'] = off
        fits.HDUList([h]).writeto(pipe / f'jw{s.PROGRAM}{obs}001_02101_00001_nrca1_cal.fits')

    class _DM:
        def __init__(self, path):
            off = fits.getheader(path, 0)['OFFSET']
            self.meta = types.SimpleNamespace(
                subarray=types.SimpleNamespace(xstart=1, ystart=1),
                wcs=types.SimpleNamespace(get_transform=lambda a, b: (
                    lambda x, y: (np.asarray(x) * 0.031 + off, np.asarray(y) * 0.031))))

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

    monkeypatch.setattr(datamodels, 'open', _DM)
    rows = [dict(detector='NRCA1', distortion_ref='jwst_nircam_distortion_A1.asdf')]
    v, p = s.sw_detector_grids(str(tmp_path), rows, n=4)['NRCA1']
    assert v.shape == (16, 2) and v[:, 0].max() < 100
    assert p == pytest.approx([1023.5 * 0.031, 1023.5 * 0.031])
    rows = [dict(detector='NRCA1', distortion_ref='jwst_nircam_distortion_new.asdf')]
    with pytest.raises(SystemExit, match='R_DISTOR'):
        s.sw_detector_grids(str(tmp_path), rows)


def test_sw_selfcal_note_pattern_reports_rotation_with_its_sign(tmp_path):
    """D with detectors 30 ppm too far out AND rotated +20 urad about each module centre:
    the note's correction pattern is -30 ppm and -20 urad."""
    s = _sw_solver()
    D = {}
    for m, sign in (('A', 1), ('B', -1)):
        for i in range(1, 5):
            x, y = _LAYOUT[f'{m}{i}']
            D[f'NRC{m}{i}'] = (sign * np.array([1.95, 1.25])
                               + 1e-3 * (30.0 * np.array([x, y]) + 20.0 * np.array([-y, x])))
    tbl = s.selfcal_rows(s.load_detector_shifts(_wb_json(tmp_path, D=D)), _refs(), n_cal=10)
    assert any('-30.0 / -30.0 ppm and -20.0 / -20.0 urad' in c for c in tbl.meta['comments'])


def test_within_band_within_module_summary_is_median_and_scaled_mad():
    """Per detector: median of D' over tiles and 1.4826 x MAD, not mean and raw MAD."""
    wb = _wb_solver()
    per_det = []
    for ax in (0, 1):
        D = {}
        for tile, a in zip(('001', '002', '003', '004', '005'), (0.0, 1.0, 2.0, 3.0, 10.0)):
            for m in 'ab':
                for i in range(1, 5):
                    v = {('a', 1): a, ('a', 2): -a}.get((m, i), 0.0)
                    D[(tile, f'nrc{m}{i}')] = (v, 0.01)
        per_det.append(D)
    out = wb.within_module_summary(per_det)
    assert out['NRCA1']['V2'] == pytest.approx([2.0, 1.4826, 5])
    assert out['NRCA2']['V3'] == pytest.approx([-2.0, 1.4826, 5])
    assert out['NRCB3']['V2'] == pytest.approx([0.0, 0.0, 5])


def test_overlap_module_term_is_converted_to_the_table_frame(tmp_path):
    """delta = production overlap B - A minus the offsets-table rows' share (self-cal
    full - dva); errors add in quadrature; a missing or ambiguous fit is refused."""
    s = _sw_solver()
    wb = _wb_json(tmp_path, full=True)
    mt = s.load_overlap_module_term(str(_overlap_fit(tmp_path)), str(wb))
    assert mt['offsets_rows'] == pytest.approx([0.4, -0.15])
    assert mt['delta'] == pytest.approx([-5.6 - 0.4, -1.0 + 0.15])
    assert mt['err'] == pytest.approx([np.hypot(0.18, np.hypot(0.06, 0.02)),
                                       np.hypot(0.23, np.hypot(0.08, 0.03))])
    with pytest.raises(SystemExit, match='exactly one fit'):
        s.load_overlap_module_term(str(_overlap_fit(tmp_path)), str(wb),
                                   label='self-cal D (full), same-module pairs only')
    with pytest.raises(SystemExit, match='exactly one fit'):
        s.load_overlap_module_term(str(_overlap_fit(tmp_path)), str(wb), label='nope')
    fit = _overlap_fit(tmp_path)
    recs = json.loads(fit.read_text())
    fit.write_text(json.dumps(recs + [dict(recs[1], dV2=[-7.0, 0.2])]))
    with pytest.raises(SystemExit, match='exactly one fit'):
        s.load_overlap_module_term(str(fit), str(wb))
    fit.write_text(json.dumps(recs))
    assert s.load_overlap_module_term(str(fit), str(wb))['sha1'] == \
        hashlib.sha1(fit.read_bytes()).hexdigest()
    with pytest.raises(SystemExit, match='not 10678 F212N'):
        s.load_overlap_module_term(str(_overlap_fit(tmp_path)),
                                   str(_wb_json(tmp_path, full=True, band='F480M')))


def test_sw_selfcal_rows_with_overlap_module_term(tmp_path):
    """Within-module part of -D kept, module means replaced by -/+ delta / 2: the rows
    still sum to zero, B - A of D equals delta, and the error is half delta's."""
    s = _sw_solver()
    D = _selfcal_D()
    mt = dict(delta=np.array([-6.0, -0.85]), err=np.array([0.2, 0.24]),
              production=np.array([-5.6, -1.0]), production_err=np.array([0.18, 0.23]),
              offsets_rows=np.array([0.4, -0.15]), label='self-cal D (full), all pairs',
              path='fit_results.json', npairs=249, sha1='0123456789abcdef')
    tbl = s.selfcal_rows(s.load_detector_shifts(_wb_json(tmp_path)), _refs(), n_cal=10,
                         module_term=mt)
    assert set(tbl['anchor_filter']) == {s.ANCHOR_OVERLAP}
    T = {r['detector']: np.array([r['t_v2_mas'], r['t_v3_mas']]) for r in tbl}
    ta = np.mean([T[f'NRCA{i}'] for i in range(1, 5)], 0)
    tb = np.mean([T[f'NRCB{i}'] for i in range(1, 5)], 0)
    assert ta + tb == pytest.approx([0, 0], abs=2e-3)
    assert ta - tb == pytest.approx(mt['delta'], abs=2e-3)       # t = -D: t_A - t_B = D_B - D_A
    for m, tm in (('A', ta), ('B', tb)):
        dm = np.mean([D[f'NRC{m}{i}'] for i in range(1, 5)], 0)
        for i in range(1, 5):
            d = f'NRC{m}{i}'
            assert T[d] - tm == pytest.approx(-(D[d] - dm), abs=2e-3)
    for r in tbl:
        assert r['m22_ppm'] == r['m23_ppm'] == r['m32_ppm'] == r['m33_ppm'] == 0
        assert r['t_err_mas'] == pytest.approx(
            max(np.hypot(1.2533 * 0.05 / np.sqrt(68), 0.1),
                np.hypot(1.2533 * 0.1 / np.sqrt(68), 0.12)), abs=1e-3)
    notes = ' '.join(tbl.meta['comments'])
    assert '(-6.00 +- 0.20, -0.85 +- 0.24)' in notes and 'No Roman input' in notes
    assert '--anchor selfcal+overlap' in notes and 'sha1 0123456789ab)' in notes


# --- the production tile-overlap fit (overlap_dettest_10678 -> fit_overlaps_10678) ---------

def _script(name):
    path = _REPO / 'scripts' / 'analysis' / f'{name}.py'
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


OVL_TRUTH = dict(sA=20.0, sB=25.0, wA=12.0, wB=-8.0, dV2=-5.6, dV3=-1.0)   # ppm, urad, mas


def _overlap_inputs(fo, Dp, truth=OVL_TRUTH, noise=0.01, seed=7):
    """Tile-overlap groups from the documented per-view model, written independently of
    ``fit_overlaps_10678.design``:  y = M(view b) - M(view a), with
    M = s_m (x - c) + w_m rot(x - c) + [m == B] J delta + J sum_k f_k D'_mk,
    rot(E, N) = (N, -E) (N -> E), x - c in mas on the tangent plane of the module centre."""
    rng = np.random.default_rng(seed)
    geo = {}
    for i in range(6):
        obs = f'{40 + i:03d}'
        th = np.radians(2.0 + 5.0 * i)
        ra0, dec0 = 266.5 + 0.03 * i, -28.7 + 0.004 * (i % 2)
        geo[obs] = dict(obs=obs, polys=[], J=[[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]],
                        cen={'nrca': (ra0 - 0.0125, dec0), 'nrcb': (ra0 + 0.0125, dec0)})

    def M(obs, mod, ra, dec, f):
        g = geo[obs]
        J = np.asarray(g['J'])
        c = g['cen'][mod]
        x = np.array([(ra - c[0]) * np.cos(np.radians(c[1])) * 3.6e6, (dec - c[1]) * 3.6e6])
        m = mod[-1].upper()
        out = 1e-6 * truth[f's{m}'] * x + 1e-6 * truth[f'w{m}'] * np.array([x[1], -x[0]])
        if m == 'B':
            out = out + J @ np.array([truth['dV2'], truth['dV3']])
        return out + J @ sum(f[k] * np.asarray(Dp[f'{mod}{k + 1}']) for k in range(4))

    rows = []
    obs = sorted(geo)
    for i in range(len(obs) - 1):
        oa, ob = obs[i], obs[i + 1]
        for ma in ('nrca', 'nrcb'):
            for mb in ('nrca', 'nrcb'):
                for _ in range(6):
                    ra = 0.5 * (geo[oa]['cen'][ma][0] + geo[ob]['cen'][mb][0]) + rng.uniform(-0.01, 0.01)
                    dec = 0.5 * (geo[oa]['cen'][ma][1] + geo[ob]['cen'][mb][1]) + rng.uniform(-0.01, 0.01)
                    fa, fb = rng.dirichlet(np.ones(4)), rng.dirichlet(np.ones(4))
                    y = M(ob, mb, ra, dec, fb) - M(oa, ma, ra, dec, fa) + rng.normal(0, noise, 2)
                    r = dict(a=oa, ma=ma, b=ob, mb=mb, da=f'{ma}{fa.argmax() + 1}',
                             db=f'{mb}{fb.argmax() + 1}', n=int(rng.integers(30, 300)),
                             E=float(y[0]), N=float(y[1]), eE=0.1, eN=0.1, ra=float(ra), dec=float(dec))
                    for k in range(4):
                        r[f'fa{k + 1}'], r[f'fb{k + 1}'] = float(fa[k]), float(fb[k])
                    rows.append(r)
    cols = ('a', 'ma', 'b', 'mb', 'da', 'db', 'n', 'E', 'N', 'eE', 'eN', 'ra', 'dec',
            'fa1', 'fa2', 'fa3', 'fa4', 'fb1', 'fb2', 'fb3', 'fb4')
    return Table(rows=[[r[c] for c in cols] for r in rows], names=cols), geo


def test_overlap_fit_recovers_module_scale_rotation_and_offset():
    """Fixed self-cal D': the fit returns the scales, rotations and B - A put in."""
    fo = _script('fit_overlaps_10678')
    Dp = fo.within_module(fo.SELFCAL['full'])
    t, geo = _overlap_inputs(fo, Dp)
    A, y, pid, names, pairs = fo.design(t, geo, dfix=Dp)
    p, keep, sd = fo.fit(A, y, fo.weights(t, pid), pid)
    got = dict(zip(names, p))
    assert keep.mean() > 0.97 and sd < 0.03
    for k in ('sA', 'sB', 'wA', 'wB'):
        assert got[k] == pytest.approx(OVL_TRUTH[k], abs=0.3)
    for k in ('dV2', 'dV3'):
        assert got[k] == pytest.approx(OVL_TRUTH[k], abs=0.01)
    # Without the detector pattern removed, the fit is biased (D' is not a nuisance).
    A0, y0, pid0, names0, _ = fo.design(t, geo)
    p0, _, sd0 = fo.fit(A0, y0, fo.weights(t, pid0), pid0)
    assert sd0 > 10 * sd


def test_overlap_fit_free_detector_shifts_recover_the_pattern():
    fo = _script('fit_overlaps_10678')
    Dp = fo.within_module(fo.SELFCAL['dva'])
    t, geo = _overlap_inputs(fo, Dp, seed=11)
    A, y, pid, names, _ = fo.design(t, geo, dfree=True)
    p, keep, sd = fo.fit(A, y, fo.weights(t, pid), pid)
    got = dict(zip(names, p))
    for d in ('nrca1', 'nrca2', 'nrca3', 'nrcb1', 'nrcb2', 'nrcb3'):
        assert (got[f'{d}_V2'], got[f'{d}_V3']) == pytest.approx(tuple(Dp[d]), abs=0.02)
    assert (got['dV2'], got['dV3']) == pytest.approx((OVL_TRUTH['dV2'], OVL_TRUTH['dV3']), abs=0.02)


def test_overlap_fit_output_feeds_the_f212n_solver(tmp_path, capsys):
    """main() -> fit_results.json -> load_overlap_module_term: the label the solver reads
    exists, carries dV2/dV3 in mas and w in arcsec, and the offsets-row share is removed."""
    fo = _script('fit_overlaps_10678')
    t, geo = _overlap_inputs(fo, fo.within_module(fo.SELFCAL['full']))
    t.write(tmp_path / 'overlap_groups.ecsv')
    with open(tmp_path / 'tile_geometry.json', 'w') as fh:
        json.dump(list(geo.values()), fh)
    fo.main([str(tmp_path), '--roman-pertile', '', '--nboot', '20'])
    with open(tmp_path / 'fit_results.json') as fh:
        recs = json.load(fh)
    labels = [r['label'] for r in recs]
    assert labels[:6] == ['no detector correction, all pairs', 'self-cal D (full), all pairs',
                          'self-cal D (dva), all pairs', 'self-cal D (full), same-module pairs only',
                          'self-cal D (full), cross-module pairs only', 'detector shifts free, all pairs']
    assert len(recs) == 6                                      # Roman-anchored fits skipped
    assert 'dV2' not in recs[3] and 'dV2' in recs[4]           # same-module pairs carry no B - A
    full = recs[1]
    assert full['wA'][0] == pytest.approx(OVL_TRUTH['wA'] * 0.206265, abs=0.07)
    s = _sw_solver()
    mt = s.load_overlap_module_term(str(tmp_path / 'fit_results.json'), _wb_json(tmp_path, full=True))
    assert mt['production'] == pytest.approx([OVL_TRUTH['dV2'], OVL_TRUTH['dV3']], abs=0.02)
    assert mt['delta'] == pytest.approx(mt['production'] - np.array([0.4, -0.15]), abs=1e-9)
    assert mt['npairs'] == len({(r['a'], r['ma'], r['b'], r['mb']) for r in t})
    assert 'scale fixed: Roman' in capsys.readouterr().out


def test_overlap_dettest_detector_fractions_and_pair_list(tmp_path):
    od = _script('overlap_dettest_10678')
    sq = lambda x0, y0: (list(266.5 + np.array([x0, x0 + 0.01, x0 + 0.01, x0])),
                         list(-28.7 + np.array([y0, y0, y0 + 0.01, y0 + 0.01])))
    polys = []
    for det, (x0, y0), nexp in (('nrca1', (0.0, 0.0), 2), ('nrca2', (0.005, 0.0), 1), ('nrcb1', (0.0, 0.0), 3)):
        ra, dec = sq(x0, y0)
        polys += [dict(det=det, exp=f'{e:05d}', ra=ra, dec=dec) for e in range(1, nexp + 1)]
    ra = np.array([266.502, 266.507, 266.520])         # nrca1 only; nrca1 x2 + nrca2 x1; outside
    dec = np.array([-28.695, -28.695, -28.695])
    f, tot = od.fractions(ra, dec, polys, 'nrca')
    assert tot.tolist() == [2, 3, 0]
    assert f[0] == pytest.approx([1, 0, 0, 0]) and f[1] == pytest.approx([2 / 3, 1 / 3, 0, 0])
    assert f[2] == pytest.approx([0, 0, 0, 0])
    log = tmp_path / 'module_check.log'
    log.write_text('\n'.join(json.dumps(r) for r in (
        dict(kind='info', n_candidate_pairs=3),
        dict(kind='jj', a='040_nrca', b='041_nrcb', E=1.0, N=2.0),
        dict(kind='jj', a='040_nrcb', b='046_nrcb', error='tie not verified'),
        dict(kind='ref', obs='040', band='f212n', mod='nrca', E=0.1, N=0.2))) + '\nnot json\n')
    assert od.read_pairs(str(log)) == [(('040', 'nrca'), ('041', 'nrcb'))]


def test_overlap_dettest_pairs_same_stars_only_after_a_verified_tie():
    """Dense field (CLAUDE.md astrometry rule #1): pairs come from measure_offset +
    local_residual_map, so a small shift pairs each star with itself and a shift beyond
    the tie limit is refused instead of being collapsed by nearest neighbours."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    od = _script('overlap_dettest_10678')
    rng = np.random.default_rng(3)
    n = 4000                                              # ~1.1 star / arcsec^2 over 60" x 60"
    ra0, dec0 = 266.5, -28.7
    x, y = rng.uniform(-30, 30, n), rng.uniform(-30, 30, n)          # arcsec
    a = SkyCoord((ra0 + x / 3600 / np.cos(np.radians(dec0))) * u.deg, (dec0 + y / 3600) * u.deg)
    for shift_mas, ok in ((10.0, True), (200.0, False)):
        jit = rng.normal(0, 2.0, (2, n)) / 3.6e6                    # 2 mas per star, deg
        b = SkyCoord((a.ra.deg + (shift_mas / 3.6e6 + jit[0]) / np.cos(np.radians(dec0))) * u.deg,
                     (a.dec.deg - 0.5 * shift_mas / 3.6e6 + jit[1]) * u.deg)
        ia, ib, g = od.same_star_pairs(a, b)
        if ok:
            assert g['off'] == pytest.approx(np.hypot(shift_mas, 0.5 * shift_mas), abs=3)
            assert len(ia) > 0.9 * n and np.mean(ia == ib) > 0.99
        else:
            assert ia is None and ib is None and isinstance(g, str)


def _dense_pair(shift_e_mas, shift_n_mas, n=4000, seed=5, jitter_mas=2.0):
    """A dense synthetic field and the same stars shifted by (E, N) mas in a random order:
    returns a, b and perm with b[j] = shifted a[perm[j]]."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    rng = np.random.default_rng(seed)
    ra0, dec0 = 266.5, -28.7
    x, y = rng.uniform(-30, 30, n), rng.uniform(-30, 30, n)
    a = SkyCoord((ra0 + x / 3600 / np.cos(np.radians(dec0))) * u.deg, (dec0 + y / 3600) * u.deg)
    perm = rng.permutation(n)
    jit = rng.normal(0, jitter_mas, (2, n)) / 3.6e6
    b = SkyCoord((a.ra.deg[perm] + (shift_e_mas / 3.6e6 + jit[0]) / np.cos(np.radians(dec0))) * u.deg,
                 (a.dec.deg[perm] + shift_n_mas / 3.6e6 + jit[1]) * u.deg)
    return a, b, perm


def test_overlap_dettest_pair_indices_point_at_the_same_star():
    """ia indexes a and ib indexes b: with b in a different order, b[ib] is a[ia] shifted."""
    od = _script('overlap_dettest_10678')
    a, b, perm = _dense_pair(10.0, -5.0)
    ia, ib, g = od.same_star_pairs(a, b)
    assert len(ia) > 0.9 * len(a)
    assert np.mean(perm[ib] == ia) > 0.99
    assert (g['dra'], g['ddec']) == pytest.approx((10.0, -5.0), abs=1.0)    # tie is b - a


def test_overlap_dettest_refuses_unverified_ties_and_passes_its_settings(monkeypatch):
    """A tie that is not ok, swept, or >= 45 mas is refused before any pairing; a good tie
    is requested with confirm_windows and paired at 0.15 arcsec in one giant cell."""
    import astropy.units as u
    from jwst_gc_pipeline.photometry import astrometry_offsets as ao
    od = _script('overlap_dettest_10678')
    calls = {}

    def fake_lrm(a, b, g, **kw):
        calls['lrm'] = kw
        return dict(pairs=dict(ia=[0, 1], ib=[1, 0]))

    monkeypatch.setattr(ao, 'local_residual_map', fake_lrm)
    for tie, refused in ((dict(ok=False, swept=False, off=5.0), True),
                         (dict(ok=True, swept=True, off=5.0), True),
                         (dict(ok=True, swept=False, off=45.5), True),
                         (dict(ok=True, swept=False, off=44.5), False)):
        calls.clear()

        def fake_mo(a, b, **kw):
            calls['mo'] = kw
            return tie

        monkeypatch.setattr(ao, 'measure_offset', fake_mo)
        ia, ib, g = od.same_star_pairs('A', 'B')
        assert calls['mo']['confirm_windows'] is True
        if refused:
            assert ia is None and isinstance(g, str) and 'lrm' not in calls
        else:
            assert ia.tolist() == [0, 1] and ib.tolist() == [1, 0] and g is tie
            assert calls['lrm']['match_radius'] == 0.15 * u.arcsec
            assert calls['lrm']['cell_arcsec'] >= 3600 and calls['lrm']['return_pairs'] is True
    monkeypatch.setattr(ao, 'measure_offset', lambda a, b, **kw: None)
    assert od.same_star_pairs('A', 'B')[2] == 'tie not verified'


def test_overlap_dettest_job_offset_sign_and_window(monkeypatch):
    """job() reports b - a, and its 80 mas window is centred on the tie: a (42, 15) mas
    shift (inside the 45 mas tie limit) survives, which a window centred on minus the
    tie (89 mas away) would drop."""
    od = _script('overlap_dettest_10678')
    a, b, _ = _dense_pair(42.0, 15.0, jitter_mas=1.0)
    monkeypatch.setattr(od, 'coords', lambda path: a if '_o040_' in path else b)
    box = dict(det='nrca1', exp='00001', ra=list(266.5 + np.array([-1, 1, 1, -1]) * 0.02),
               dec=list(-28.7 + np.array([-1, -1, 1, 1]) * 0.02))
    geo = {o: dict(obs=o, polys=[box]) for o in ('040', '041')}
    rows = od.job((('040', 'nrca'), ('041', 'nrca'), geo, '/nonexistent'))
    allrow = [r for r in rows if r['da'] == 'ALL']
    assert len(allrow) == 1 and allrow[0]['n'] > 0.9 * len(a)
    assert (allrow[0]['E'], allrow[0]['N']) == pytest.approx((42.0, 15.0), abs=0.2)
    det = [r for r in rows if r['da'] == 'nrca1' and r['db'] == 'nrca1']
    assert len(det) == 1 and det[0]['fa1'] == det[0]['fb1'] == 1.0
