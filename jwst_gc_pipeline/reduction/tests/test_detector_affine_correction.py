"""Unit tests for the static per-(program, detector, filter) detector->v2v3
affine (detector_affine_correction.py).

Hermetic: the synthetic GWCS and ImageModel builders are shared with the
rotation-correction tests.
"""
import ast
import importlib.util
import json
import pathlib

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
    # rotation w = m32 onto the corrected F212N: NRCALONG ~ -39 urad, NRCBLONG ~ +23
    # (onto uncorrected F212N they read -49 / +13; the F212N rows rotate by ~+10);
    # a direct per-frame Roman fit of F480M gives -36 / +24
    assert -45 < a['m32_ppm'] < -30 and 15 < b['m32_ppm'] < 30
    sw = tbl[tbl['filter'] == 'F212N']
    w_sw = np.mean((sw['m32_ppm'] - sw['m23_ppm']) / 2)
    assert a['m32_ppm'] - w_sw == pytest.approx(-49.2, abs=3)
    assert b['m32_ppm'] - w_sw == pytest.approx(+12.9, abs=3)


def test_shipped_f212n_rows_are_module_term_plus_one_similarity():
    """F212N carries the 10678 within-band module term (equal and opposite
    between the modules; the common part is the field tie) plus ONE rigid
    similarity of the SW focal plane from Roman, about the SW centre."""
    tbl = dac.load_affine_table()
    sw = tbl[tbl['filter'] == 'F212N']
    assert sorted(sw['detector']) == [f'NRC{m}{i}' for m in 'AB' for i in range(1, 5)]
    assert set(sw['anchor_filter']) == {'SELFCAL+ROMAN_F213'}
    assert len(set(sw['distortion_ref'])) == 8
    mats = {(r['m22_ppm'], r['m23_ppm'], r['m32_ppm'], r['m33_ppm']) for r in sw}
    assert len(mats) == 1
    m22, m23, m32, m33 = mats.pop()
    assert m22 == m33 and m23 == -m32                 # a similarity
    assert -20 < m22 < 0 and 0 < m32 < 20             # ~ -9 ppm, ~ +10 urad
    for r in sw:
        assert r['t_err_mas'] < 0.3 and r['m_err_ppm'] < 3
    ta = np.mean([(r['t_v2_mas'], r['t_v3_mas']) for r in sw if r['detector'].startswith('NRCA')], 0)
    tb = np.mean([(r['t_v2_mas'], r['t_v3_mas']) for r in sw if r['detector'].startswith('NRCB')], 0)
    assert ta + tb == pytest.approx([0, 0], abs=0.01)
    # A-B: within-band (-3.9, -2.5) plus S over the ~175" module separation
    # (-1.7, +1.7) ~ (-5.6, -0.8); Roman minus F212N reads (-5.6, -0.8)
    assert -6.5 < ta[0] - tb[0] < -4.5 and abs(ta[1] - tb[1]) < 1.5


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


def _anchor_table(tmp_path, th_a=10.0, th_b=10.0):
    """A table whose F212N rows carry rotations th_a (NRCA) / th_b (NRCB), plus scale and
    shift that must NOT reach F480M."""
    path = tmp_path / 'anchor.ecsv'
    rows = []
    for m, th in (('A', th_a), ('B', th_b)):
        for i in range(1, 5):
            rows.append(_row(det=f'NRC{m}{i}', filt='F212N', t=(-2.0 if m == 'A' else 2.0, 0.5),
                             m=((-9.0, -th), (th, -9.0))))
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
    tbl = s.aggregate(_lw_lines(), _anchor_table(tmp_path, th_a=10.0, th_b=6.0))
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
