"""Unit tests for the field-rotation (roll) correction (roll_correction.py).

Hermetic for the rotation math, sign convention and table resolution.  The
GWCS round-trip test runs only where a real NIRCam crf is available
(ROLL_TEST_CRF env var) and is skipped otherwise.
"""
import os

import numpy as np
import pytest
from astropy.io import fits

from jwst_gc_pipeline.reduction import roll_correction as rc

PIV = (266.8528, -28.3426)


def _similarity_theta_pa(x, y, X, Y):
    """Fit X = a x - b y + tx, Y = b x + a y + ty; return theta_PA (arcsec),
    positive N->E, the convention of data-qa#346."""
    A = np.zeros((2 * len(x), 4))
    A[0::2] = np.c_[x, -y, np.ones_like(x), np.zeros_like(x)]
    A[1::2] = np.c_[y, x, np.zeros_like(x), np.ones_like(x)]
    rhs = np.empty(2 * len(x))
    rhs[0::2], rhs[1::2] = X, Y
    a, b, _, _ = np.linalg.lstsq(A, rhs, rcond=None)[0]
    return -np.degrees(np.arctan2(b, a)) * 3600.0


def test_tangent_roundtrip():
    ra = PIV[0] + np.linspace(-0.05, 0.05, 7)
    dec = PIV[1] + np.linspace(0.04, -0.04, 7)
    xi, eta = rc._tangent(ra, dec, *PIV)
    r2, d2 = rc._untangent(xi, eta, *PIV)
    assert np.allclose(r2, ra, atol=1e-11) and np.allclose(d2, dec, atol=1e-11)
    assert rc._untangent(0.0, 0.0, *PIV) == pytest.approx(PIV)


def test_pivot_is_fixed_point():
    r, d = rc.rotation_about_pivot(PIV[0], PIV[1], PIV[0], PIV[1], 25.0)
    assert r == pytest.approx(PIV[0], abs=1e-12)
    assert d == pytest.approx(PIV[1], abs=1e-12)


@pytest.mark.parametrize("theta", [-30.0, 5.0, 20.0])
def test_sign_convention_matches_similarity_fit(theta):
    rng = np.random.default_rng(1)
    ra = PIV[0] + rng.uniform(-0.04, 0.04, 200)
    dec = PIV[1] + rng.uniform(-0.03, 0.03, 200)
    r2, d2 = rc.rotation_about_pivot(ra, dec, *PIV, theta)
    x, y = rc._tangent(ra, dec, *PIV)
    X, Y = rc._tangent(r2, d2, *PIV)
    assert _similarity_theta_pa(x, y, X, Y) == pytest.approx(theta, abs=1e-6)


def test_point_north_of_pivot_moves_east_for_positive_roll():
    r, d = rc.rotation_about_pivot(PIV[0], PIV[1] + 0.05, *PIV, 20.0)
    assert r > PIV[0]            # East = increasing RA
    # displacement = lever * theta = 180" * 20"/206265" ~ 17.5 mas
    move = (r - PIV[0]) * np.cos(np.radians(d)) * 3.6e6
    assert move == pytest.approx(0.05 * 3600e3 * np.radians(20 / 3600.), rel=1e-3)


def _write_table(tmp_path, rows):
    p = tmp_path / "roll.csv"
    lines = ["# comment line",
             "program,observation,visit,delta_roll_arcsec,delta_roll_err_arcsec,reference,source"]
    lines += [",".join(map(str, r)) for r in rows]
    p.write_text("\n".join(lines) + "\n")
    return str(p)


def test_resolve_most_specific_row_wins(tmp_path, monkeypatch):
    monkeypatch.delenv("ROLL_CORRECTION_ARCSEC", raising=False)
    t = _write_table(tmp_path, [
        ("*", "*", "*", 10.0, 1, "gaia", "global"),
        (10678, "*", "*", 20.0, 1, "gaia", "program"),
        (10678, 135, "*", 22.0, 1, "gaia", "obs"),
        (10678, 135, 2, 23.0, 1, "gaia", "visit"),
    ])
    assert rc.resolve_roll_arcsec(10678, 135, 1, table=t) == 22.0
    assert rc.resolve_roll_arcsec("10678", "135", "002", table=t) == 23.0
    assert rc.resolve_roll_arcsec(10678, 40, 1, table=t) == 20.0
    assert rc.resolve_roll_arcsec(2221, 1, 1, table=t) == 10.0


def test_resolve_none_without_match(tmp_path, monkeypatch):
    monkeypatch.delenv("ROLL_CORRECTION_ARCSEC", raising=False)
    t = _write_table(tmp_path, [(2221, 1, "*", 5.0, 1, "gaia", "obs")])
    assert rc.resolve_roll_arcsec(1182, 4, 1, table=t) is None
    assert rc.resolve_roll_arcsec(1182, 4, 1, table=str(tmp_path / "missing.csv")) is None


def test_env_override(tmp_path, monkeypatch):
    t = _write_table(tmp_path, [("*", "*", "*", 10.0, 1, "gaia", "global")])
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "-7.5")
    assert rc.resolve_roll_arcsec(10678, 135, 1, table=t) == -7.5


def test_marker_gating():
    h = fits.Header()
    assert rc.roll_correction_needed(h)
    h[rc.MARKER] = True
    assert not rc.roll_correction_needed(h)


def test_shipped_table_parses(monkeypatch):
    monkeypatch.delenv("ROLL_CORRECTION_ARCSEC", raising=False)
    if not os.path.exists(rc.TABLE):
        pytest.skip("no shipped roll_corrections.csv")
    val = rc.resolve_roll_arcsec(10678, 135, 1)
    assert val is None or abs(val) < 120.0


@pytest.mark.skipif(not os.environ.get("ROLL_TEST_CRF"), reason="set ROLL_TEST_CRF to a NIRCam crf")
def test_gwcs_rotation_about_common_pivot():
    from jwst.datamodels import ImageModel
    m = ImageModel(os.environ["ROLL_TEST_CRF"])
    w0 = m.meta.wcs
    w1, (dra, ddec), piv = rc.roll_adjusted_wcs(w0, 20.0)
    worst = rc.verify_rotation(w0, w1, m.data.shape, piv, 20.0, tol_mas=0.05)
    assert worst < 0.05
    with pytest.raises(RuntimeError):
        rc.verify_rotation(w0, w1, m.data.shape, piv, -20.0, tol_mas=0.05)


# --------------------------------------------------------------------------
# End-to-end: apply_roll_correction on a synthetic NIRCam-like frame on disk.
# The GWCS carries the same v2v3 -> v2v3vacorr -> world (v23tosky) structure
# assign_wcs builds, so adjust_wcs, the pivot lookup and the SIP sync all run
# for real; no CRDS or real data needed.

def _synthetic_frame(path, raoffset=None, program='10678', observation='135',
                     v2_ref=-82.0, v3_ref=-497.0):
    from astropy import coordinates as coord
    from astropy import units as u
    from astropy.modeling import models as M
    from gwcs import coordinate_frames as cf
    from gwcs import wcs as gw
    from jwst.assign_wcs import pointing
    from jwst.datamodels import ImageModel

    m = ImageModel((64, 64))
    m.meta.observation.program_number = program
    m.meta.observation.observation_number = observation
    m.meta.observation.visit_number = '001'
    wi = m.meta.wcsinfo
    wi.v2_ref, wi.v3_ref, wi.roll_ref = v2_ref, v3_ref, 90.2
    wi.ra_ref, wi.dec_ref = 266.85, -28.34
    wi.v3yangle, wi.vparity = -0.55, -1
    det2v = ((M.Shift(-32) & M.Shift(-32)) | (M.Scale(0.031) & M.Scale(0.031))
             | (M.Shift(wi.v2_ref) & M.Shift(wi.v3_ref)))
    frames = [cf.Frame2D(name=n, axes_order=(0, 1), unit=un) for n, un in
              (('detector', (u.pix, u.pix)), ('v2v3', (u.arcsec, u.arcsec)),
               ('v2v3vacorr', (u.arcsec, u.arcsec)))]
    world = cf.CelestialFrame(reference_frame=coord.ICRS(), name='world')
    m.meta.wcs = gw.WCS([(frames[0], det2v), (frames[1], M.Identity(2)),
                         (frames[2], pointing.v23tosky(m)), (world, None)])
    m.meta.wcs.bounding_box = ((-0.5, 63.5), (-0.5, 63.5))
    m.save(str(path))
    if raoffset is not None:
        with fits.open(path, mode='update') as h:
            h['SCI'].header['RAOFFSET'] = raoffset
            h['SCI'].header['DEOFFSET'] = 0.0
    return str(path)


def _sky(fn):
    from jwst.datamodels import ImageModel
    yy, xx = np.mgrid[0:64:8, 0:64:8]
    return ImageModel(fn).meta.wcs(xx.ravel(), yy.ravel())


def test_apply_end_to_end(tmp_path, monkeypatch):
    monkeypatch.delenv("ROLL_CORRECTION_ARCSEC", raising=False)
    from jwst.datamodels import ImageModel
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    ra0, dec0 = _sky(fn)
    pivot = rc.nircam_pivot_sky(ImageModel(fn).meta.wcs)

    assert rc.apply_roll_correction(fn, 20.0, verbose=False) == 20.0
    ra1, dec1 = _sky(fn)
    rap, decp = rc.rotation_about_pivot(ra0, dec0, pivot[0], pivot[1], 20.0)
    dev = np.hypot((ra1 - rap) * np.cos(np.radians(dec1)), dec1 - decp) * 3.6e6
    assert dev.max() < 0.05                                   # mas
    moved = np.hypot((ra1 - ra0) * np.cos(np.radians(dec1)), dec1 - dec0) * 3.6e6
    assert moved.min() > 1.0                                  # the frame did move

    h = fits.getheader(fn, ('SCI', 1))
    assert h[rc.MARKER] is True and h['ROLLARC'] == 20.0 and h[rc.PENDING] is False
    assert h['SIPGWMAX'] < 0.05
    # FITS header WCS follows the GWCS
    from astropy.wcs import WCS
    s = WCS(h).pixel_to_world_values(np.array([5.0, 50.0]), np.array([7.0, 40.0]))
    g = ImageModel(fn).meta.wcs(np.array([5.0, 50.0]), np.array([7.0, 40.0]))
    assert np.allclose(s[0], g[0], atol=1e-7) and np.allclose(s[1], g[1], atol=1e-7)

    # idempotent: second call is a no-op
    assert rc.apply_roll_correction(fn, 20.0, verbose=False) is None
    ra2, dec2 = _sky(fn)
    assert np.array_equal(ra2, ra1) and np.array_equal(dec2, dec1)


def test_apply_resolves_from_env(tmp_path, monkeypatch):
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "-5.0")
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    assert rc.apply_roll_correction(fn, verbose=False) == -5.0


def test_apply_refuses_shift_aligned_frame(tmp_path):
    fn = _synthetic_frame(tmp_path / "syn_crf.fits", raoffset=1e-5)
    before = _sky(fn)
    with pytest.raises(RuntimeError, match="RAOFFSET"):
        rc.apply_roll_correction(fn, 20.0, verbose=False)
    h = fits.getheader(fn, ('SCI', 1))
    assert rc.MARKER not in h and rc.PENDING not in h         # nothing written
    after = _sky(fn)
    assert np.array_equal(before[0], after[0]) and np.array_equal(before[1], after[1])


def test_apply_refuses_pending_frame(tmp_path):
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    with fits.open(fn, mode='update') as h:
        h['SCI'].header[rc.PENDING] = True
    with pytest.raises(RuntimeError, match="pending"):
        rc.apply_roll_correction(fn, 20.0, verbose=False)


def test_resolve_handles_missing_header_values(monkeypatch):
    monkeypatch.delenv("ROLL_CORRECTION_ARCSEC", raising=False)
    assert rc.resolve_roll_arcsec(None, None) is None
    assert rc.resolve_roll_arcsec(None, '135') is None
    assert rc.resolve_roll_arcsec('10678', None) is None
    assert rc.resolve_roll_arcsec('10678', '135', None) == rc.resolve_roll_arcsec('10678', '135', '*')


# --------------------------------------------------------------------------
# ensure_roll_correction: the default-on, idempotent apply fix_alignment runs.

def _dev_mas(a, b):
    return np.hypot((a[0] - b[0]) * np.cos(np.radians(b[1])), a[1] - b[1]) * 3.6e6


def _shift(fn, raoff, deoff):
    """Shift ``fn`` in place by a coordinate offset, as fix_alignment does."""
    from astropy import units as u
    from jwst.datamodels import ImageModel
    from jwst.tweakreg.utils import adjust_wcs
    with ImageModel(fn) as m:
        m.meta.wcs = adjust_wcs(m.meta.wcs, delta_ra=raoff * u.arcsec,
                                delta_dec=deoff * u.arcsec)
        m.save(fn, overwrite=True)
    with fits.open(fn) as h:
        h['SCI'].header['RAOFFSET'] = raoff
        h['SCI'].header['DEOFFSET'] = deoff
        h.writeto(fn, overwrite=True)
    return fn


def _rolled_reference(tmp_path, name, roll, shift=None):
    """A virgin frame rolled once by ``roll`` about the NRCALL pivot (pre-shift),
    then optionally shifted: the state every other path must reproduce."""
    from jwst.datamodels import ImageModel
    fn = _synthetic_frame(tmp_path / name)
    pivot = rc.nircam_pivot_sky(ImageModel(fn).meta.wcs)
    ra0, dec0 = _sky(fn)
    ra1, dec1 = rc.rotation_about_pivot(ra0, dec0, pivot[0], pivot[1], roll)
    if shift is None:
        return np.array([ra1, dec1])
    ref = _synthetic_frame(tmp_path / ('ref_' + name))
    rc.apply_roll_correction(ref, roll, verbose=False)   # roll first, then align
    _shift(ref, *shift)
    return np.array(_sky(ref))


def test_roll_correction_enabled_by_default(monkeypatch):
    monkeypatch.delenv("ROLL_CORRECTION", raising=False)
    assert rc.roll_correction_enabled()
    monkeypatch.setenv("ROLL_CORRECTION", "1")
    assert rc.roll_correction_enabled()
    monkeypatch.setenv("ROLL_CORRECTION", "0")
    assert not rc.roll_correction_enabled()


def _hdr(**kw):
    h = fits.Header()
    for k, v in kw.items():
        h[k] = v
    return h


def test_roll_apply_plan_verdicts():
    assert rc.roll_apply_plan(_hdr(), None)[0] == rc.ROLL_SKIP_NO_ROW
    # an explicit zero row is stamped (the release gate needs ROLLARC), never deferred
    assert rc.roll_apply_plan(_hdr(), 0.0, locked_unready=True)[:2] == (rc.ROLL_APPLY_FULL, 0.0)
    v, d, _ = rc.roll_apply_plan(_hdr(), 18.0)
    assert v == rc.ROLL_APPLY_FULL and d == 18.0
    # an RAOFFSET does not block the first roll any more
    assert rc.roll_apply_plan(_hdr(RAOFFSET=1.2), 18.0)[0] == rc.ROLL_APPLY_FULL
    assert rc.roll_apply_plan(_hdr(), 18.0, locked_unready=True)[0] == rc.ROLL_DEFER_LOCKED
    rolled = _hdr(ROLLCORR=True, ROLLARC=18.0)
    assert rc.roll_apply_plan(rolled, 18.0)[0] == rc.ROLL_SKIP_CURRENT
    assert rc.roll_apply_plan(rolled, 18.0 + 5e-7)[0] == rc.ROLL_SKIP_CURRENT
    # already rolled: the locked deferral never reverts or blocks a re-correction
    v, d, _ = rc.roll_apply_plan(rolled, 20.5, locked_unready=True)
    assert v == rc.ROLL_APPLY_DELTA and d == pytest.approx(2.5)


@pytest.mark.parametrize("hdr, target, match", [
    (dict(ROLLPEND=True), 18.0, "crashed"),
    (dict(ROLLCORR=True), 18.0, "no readable ROLLARC"),
    (dict(ROLLCORR=True, ROLLARC='x'), 18.0, "no readable ROLLARC"),
    (dict(ROLLCORR=True, ROLLARC=18.0), None, "no row"),
])
def test_roll_apply_plan_refuses_irreconcilable_state(hdr, target, match):
    with pytest.raises(rc.RollStateError, match=match):
        rc.roll_apply_plan(_hdr(**hdr), target)


def test_ensure_full_on_virgin_frame_then_idempotent(tmp_path, monkeypatch):
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "20.0")
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    want = _rolled_reference(tmp_path, "ref.fits", 20.0)
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_APPLY_FULL
    got = np.array(_sky(fn))
    assert _dev_mas(got, want).max() < 0.05
    h = fits.getheader(fn, ('SCI', 1))
    assert h[rc.MARKER] is True and h['ROLLARC'] == 20.0 and h[rc.PENDING] is False
    assert h['ROLLMODE'] == 'pre-shift-nrcall' and 'ROLLDATE' in h
    assert h['ROLLPVOR'] == 0.0 and h['ROLLPVOD'] == 0.0
    assert h['SIPGWMAX'] < 0.05
    # second call: nothing moves, nothing is rewritten
    mtime = os.path.getmtime(fn)
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_SKIP_CURRENT
    assert np.array_equal(np.array(_sky(fn)), got)
    assert os.path.getmtime(fn) == mtime


def test_ensure_on_shifted_frame_equals_roll_before_shift(tmp_path, monkeypatch):
    """Rolling an already-aligned frame about the pivot through its current
    WCS lands where rolling first and shifting after would have."""
    t = (-4.4845, -19.914)                     # arcsec, o040-sized shift
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "22.0")
    fn = _shift(_synthetic_frame(tmp_path / "syn_crf.fits"), *t)
    want = _rolled_reference(tmp_path, "ref.fits", 22.0, shift=t)
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_APPLY_FULL
    assert _dev_mas(np.array(_sky(fn)), want).max() < 0.1
    h = fits.getheader(fn, ('SCI', 1))
    assert h['ROLLMODE'] == 'post-shift-nrcall'
    # the alignment keywords survive the GWCS rewrite
    assert h['RAOFFSET'] == t[0] and h['DEOFFSET'] == t[1]
    assert h['ROLLPVOR'] == t[0] and h['ROLLPVOD'] == t[1]


def test_ensure_delta_converges_to_single_rotation(tmp_path, monkeypatch):
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "20.0")
    rc.ensure_roll_correction(fn, verbose=False)
    pivot0 = fits.getheader(fn, ('SCI', 1))['ROLLPVRA']
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "25.0")     # table re-measured
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_APPLY_DELTA
    want = _rolled_reference(tmp_path, "ref.fits", 25.0)
    assert _dev_mas(np.array(_sky(fn)), want).max() < 0.05
    h = fits.getheader(fn, ('SCI', 1))
    assert h['ROLLARC'] == 25.0 and h['ROLLPREV'] == 20.0 and h['ROLLNDLT'] == 1
    assert h['ROLLPVRA'] == pivot0 and h['ROLLMODE'] == 'pre-shift-nrcall'
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_SKIP_CURRENT


def test_ensure_delta_follows_a_later_shift(tmp_path, monkeypatch):
    """roll 20 -> align by t -> table moves to 25 must equal roll 25 -> align by t:
    the delta pivot follows the shift applied since the first roll."""
    t = (3.0, -12.0)
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "20.0")
    rc.ensure_roll_correction(fn, verbose=False)
    _shift(fn, *t)
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "25.0")
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_APPLY_DELTA
    want = _rolled_reference(tmp_path, "ref.fits", 25.0, shift=t)
    assert _dev_mas(np.array(_sky(fn)), want).max() < 0.1


def test_ensure_skips_frame_rolled_elsewhere(tmp_path, monkeypatch):
    """A frame image_roll_wcs already rolled to the table value is left alone."""
    from jwst_gc_pipeline.reduction import image_roll_wcs as irw
    fn = _synthetic_frame(tmp_path / "x_destreak.fits", raoffset=0.0)
    irw.rotate_frame(fn, 20.0, PIV)
    before = np.array(_sky(fn))
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "20.0")
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_SKIP_CURRENT
    assert np.array_equal(np.array(_sky(fn)), before)


def test_ensure_refuses_rolled_frame_without_row(tmp_path, monkeypatch):
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "20.0")
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    rc.ensure_roll_correction(fn, verbose=False)
    monkeypatch.setattr(rc, "resolve_roll_arcsec", lambda *a, **k: None)
    with pytest.raises(rc.RollStateError, match="no row"):
        rc.ensure_roll_correction(fn, verbose=False)


def test_ensure_skips_without_row(tmp_path, monkeypatch):
    monkeypatch.setattr(rc, "resolve_roll_arcsec", lambda *a, **k: None)
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_SKIP_NO_ROW
    assert rc.MARKER not in fits.getheader(fn, ('SCI', 1))


def test_ensure_defers_locked_table_until_roll_ready(tmp_path, monkeypatch, capsys):
    from jwst_gc_pipeline.reduction import alignment_config as ac
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "20.0")
    monkeypatch.setattr(rc, "_DEFERRED_REPORTED", set())
    # 2221 o001 (brick) is a TABLE_LOCKED field
    fn = _synthetic_frame(tmp_path / "syn_crf.fits", program='2221', observation='001')
    before = np.array(_sky(fn))
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_DEFER_LOCKED
    assert np.array_equal(np.array(_sky(fn)), before)
    assert rc.MARKER not in fits.getheader(fn, ('SCI', 1))
    assert "DEFERRED" in capsys.readouterr().out
    # once the entry is flagged roll_ready, the same frame rolls
    monkeypatch.setattr(ac, "roll_blocked_by_locked_table", lambda *a, **k: False)
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_APPLY_FULL


def test_roll_blocked_by_locked_table():
    from jwst_gc_pipeline.reduction import alignment_config as ac
    assert ac.roll_blocked_by_locked_table('2221', '001')      # brick: locked
    assert ac.roll_blocked_by_locked_table('1182', '004')
    assert not ac.roll_blocked_by_locked_table('10678', '135')  # treasury: consensus
    assert not ac.roll_blocked_by_locked_table('2045', '001')   # arches o001: consensus
    assert not ac.roll_blocked_by_locked_table('2092', '002')   # recorded bulk
    assert not ac.roll_blocked_by_locked_table('99999', '001')  # unconfigured


def test_ensure_refuses_pending_frame(tmp_path, monkeypatch):
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "20.0")
    fn = _synthetic_frame(tmp_path / "syn_crf.fits")
    with fits.open(fn, mode='update') as h:
        h['SCI'].header[rc.PENDING] = True
    with pytest.raises(rc.RollStateError, match="crashed"):
        rc.ensure_roll_correction(fn, verbose=False)


def test_ensure_explicit_zero_row_stamps_without_moving(tmp_path, monkeypatch):
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "0.0")
    fn = _synthetic_frame(tmp_path / "syn_crf.fits", program='2221', observation='001')
    before = np.array(_sky(fn))
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_APPLY_FULL
    assert _dev_mas(np.array(_sky(fn)), before).max() < 1e-3
    h = fits.getheader(fn, ('SCI', 1))
    assert h[rc.MARKER] is True and h['ROLLARC'] == 0.0
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_SKIP_CURRENT


def test_image_roll_wcs_stamps_pivot_shift(tmp_path, monkeypatch):
    """A frame rolled by image_roll_wcs, re-aligned, then re-corrected by
    ensure_roll_correction must follow the shift exactly (no legacy fallback)."""
    from jwst_gc_pipeline.reduction import image_roll_wcs as irw
    t0, t1 = (1.0, -2.0), (4.0, -9.0)
    fn = _shift(_synthetic_frame(tmp_path / "x_destreak.fits"), *t0)
    irw.rotate_frame(fn, 20.0, PIV)
    h = fits.getheader(fn, ('SCI', 1))
    assert (h['ROLLPVOR'], h['ROLLPVOD']) == t0
    # re-align by the difference (what an APPLY_DELTA of the shift does)
    from astropy import units as u
    from jwst.datamodels import ImageModel
    from jwst.tweakreg.utils import adjust_wcs
    with ImageModel(fn) as m:
        m.meta.wcs = adjust_wcs(m.meta.wcs, delta_ra=(t1[0] - t0[0]) * u.arcsec,
                                delta_dec=(t1[1] - t0[1]) * u.arcsec)
        m.save(fn, overwrite=True)
    with fits.open(fn) as hl:
        hl['SCI'].header['RAOFFSET'], hl['SCI'].header['DEOFFSET'] = t1
        hl.writeto(fn, overwrite=True)
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "25.0")
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_APPLY_DELTA
    # reference: unshifted frame -> shift t0 -> roll 25 about PIV -> shift to t1
    ref = _shift(_synthetic_frame(tmp_path / "r_destreak.fits"), *t0)
    irw.rotate_frame(ref, 25.0, PIV)
    with ImageModel(ref) as m:
        m.meta.wcs = adjust_wcs(m.meta.wcs, delta_ra=(t1[0] - t0[0]) * u.arcsec,
                                delta_dec=(t1[1] - t0[1]) * u.arcsec)
        m.save(ref, overwrite=True)
    assert _dev_mas(np.array(_sky(fn)), np.array(_sky(ref))).max() < 0.1


# --------------------------------------------------------------------------
# roll_translation_arcsec / ensure_roll_before_shift (#1402)

#: MIRI imager reference point, about 7' from the NIRCam pivot.
_MIRI_V = dict(v2_ref=-453.6, v3_ref=-373.8)


def _ref_point(fn):
    """Sky position of the synthetic frame's reference point (pixel 32, 32)."""
    from jwst.datamodels import ImageModel
    ra, dec = ImageModel(fn).meta.wcs(32.0, 32.0)
    return np.array([float(ra), float(dec)])


@pytest.mark.parametrize("shift", [None, (-4.4, -19.9)])
def test_translation_matches_the_roll_applied_to_a_gwcs(tmp_path, monkeypatch, shift):
    """Header-only translation equals what the roll does to the GWCS, whether
    the frame is rolled before or after an alignment shift."""
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "30.0")
    virgin = _synthetic_frame(tmp_path / "virgin.fits", **_MIRI_V)
    ref0 = _ref_point(virgin)
    rc.ensure_roll_correction(virgin, verbose=False)
    moved = (_ref_point(virgin) - ref0) * 3600                 # coord arcsec
    assert np.hypot(*moved) > 0.03
    fn = _synthetic_frame(tmp_path / "syn.fits", **_MIRI_V)
    if shift is not None:
        _shift(fn, *shift)
    rc.ensure_roll_correction(fn, verbose=False)
    got = rc.roll_translation_arcsec(fits.getheader(fn, ('SCI', 1)))
    assert got == pytest.approx(tuple(moved), abs=1e-4)


def test_ensure_roll_before_shift_rolls_only_an_unshifted_frame(tmp_path, monkeypatch):
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "30.0")
    monkeypatch.delenv("ROLL_CORRECTION", raising=False)
    shifted = _synthetic_frame(tmp_path / "shifted.fits", raoffset=1.0)
    assert rc.ensure_roll_before_shift(shifted, verbose=False) is None
    assert rc.MARKER not in fits.getheader(shifted, ('SCI', 1))
    virgin = _synthetic_frame(tmp_path / "virgin.fits")
    assert rc.ensure_roll_before_shift(virgin, verbose=False) == rc.ROLL_APPLY_FULL
    assert rc.ensure_roll_before_shift(virgin, verbose=False) == rc.ROLL_SKIP_CURRENT


def test_ensure_roll_before_shift_honors_the_off_switch(tmp_path, monkeypatch):
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "30.0")
    monkeypatch.setenv("ROLL_CORRECTION", "0")
    fn = _synthetic_frame(tmp_path / "virgin.fits")
    assert rc.ensure_roll_before_shift(fn, verbose=False) is None
    assert rc.MARKER not in fits.getheader(fn, ('SCI', 1))


@pytest.mark.parametrize("instrume,blocked", [("NIRCAM", True), ("MIRI", False)])
def test_ensure_judges_the_deferral_by_the_frames_instrument(tmp_path, monkeypatch,
                                                              instrume, blocked):
    """2221 o002 is both the cloudc NIRCam prime (locked table, not roll_ready)
    and the brick MIRI parallel (its own RECORDED_BULK entry, #1416).  INSTRUME
    picks the entry that decides whether the roll waits on a table rebuild."""
    monkeypatch.setenv("ROLL_CORRECTION_ARCSEC", "20.0")
    fn = _synthetic_frame(tmp_path / "syn_crf.fits", program='2221', observation='002')
    fits.setval(fn, 'INSTRUME', value=instrume, ext=0)
    seen = {}

    def plan(hdr, target, locked_unready, fn_):
        seen['locked_unready'] = locked_unready
        return rc.ROLL_SKIP_CURRENT, 0.0, 'spy'

    monkeypatch.setattr(rc, 'roll_apply_plan', plan)
    assert rc.ensure_roll_correction(fn, verbose=False) == rc.ROLL_SKIP_CURRENT
    assert seen['locked_unready'] is blocked
