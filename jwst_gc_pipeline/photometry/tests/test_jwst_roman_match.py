"""Tests for the Roman-onto-JWST association (jwst_roman_match)."""
import numpy as np
import pytest

from jwst_gc_pipeline.photometry import jwst_roman_match as m

ARCSEC = 1.0 / 3600.0


def _field(n=4000, seed=3, dec0=-28.7, ra0=266.5, half_deg=0.01):
    rng = np.random.default_rng(seed)
    ra = ra0 + rng.uniform(-half_deg, half_deg, n) / np.cos(np.deg2rad(dec0))
    dec = dec0 + rng.uniform(-half_deg, half_deg, n)
    return ra, dec


def test_chord_roundtrip():
    for s in (0.01, 0.15, 1.0, 30.0):
        assert m.arcsec_from_chord(m.chord_from_arcsec(s)) == pytest.approx(s, rel=1e-9)


def test_exact_counterpart_found_with_small_separation():
    # sparse on purpose (~0.1 star/arcsec^2): a denser field has chance pairs closer than
    # the 0.03" jitter, where "nearest" is legitimately the other star
    j_ra, j_dec = _field(500)
    pick = np.arange(0, 500, 7)
    jit = 0.03 * ARCSEC
    r_ra = j_ra[pick] + jit / np.cos(np.deg2rad(j_dec[pick]))
    r_dec = j_dec[pick]
    res = m.match_roman_to_jwst(r_ra, r_dec, j_ra, j_dec, radius_arcsec=0.15)
    assert np.all(res['nearest'] == pick)
    assert np.all(res['sep_arcsec'] == pytest.approx(0.03, abs=1e-4))
    assert np.all(res['n_within_radius'] >= 1)
    assert np.all(res['n_within_crowd'] >= res['n_within_radius'])


def test_object_with_no_counterpart_gets_sentinels():
    j_ra, j_dec = _field()
    res = m.match_roman_to_jwst([10.0], [10.0], j_ra, j_dec)
    assert res['nearest'][0] == -1
    assert np.isnan(res['sep_arcsec'][0])
    assert res['n_within_radius'][0] == 0 and res['n_within_crowd'][0] == 0


def test_blend_counts_and_flux_sum():
    # one Roman object sitting between three JWST stars, a fourth at 0.25" (crowd only)
    ra0, dec0 = 266.5, -28.7
    off = np.array([0.0, 0.06, -0.05, 0.25]) * ARCSEC
    j_ra = ra0 + off / np.cos(np.deg2rad(dec0))
    j_dec = np.full(4, dec0)
    flux = {'f212n': np.array([1e-4, 2e-4, 3e-4, 9e-3]), 'f480m': np.array([np.nan, 1e-4, np.nan, 1e-3])}
    res = m.match_roman_to_jwst([ra0], [dec0], j_ra, j_dec, jwst_flux_jy=flux,
                                radius_arcsec=0.15, crowd_radius_arcsec=0.30)
    assert res['n_within_radius'][0] == 3
    assert res['n_within_crowd'][0] == 4
    assert res['nearest'][0] == 0
    assert res['flux_sum']['f212n'][0] == pytest.approx(6e-4)      # 4th star excluded
    assert res['flux_sum']['f480m'][0] == pytest.approx(1e-4)      # NaN fluxes ignored
    assert not res['sum_truncated'][0]


def test_flux_sum_nan_when_no_neighbour_has_flux():
    ra0, dec0 = 266.5, -28.7
    res = m.match_roman_to_jwst([ra0], [dec0], [ra0], [dec0],
                                jwst_flux_jy={'f480m': np.array([np.nan])})
    assert res['n_within_radius'][0] == 1
    assert np.isnan(res['flux_sum']['f480m'][0])


def test_truncation_flagged_when_more_neighbours_than_k():
    ra0, dec0 = 266.5, -28.7
    off = np.linspace(-0.05, 0.05, 6) * ARCSEC
    j_ra = ra0 + off / np.cos(np.deg2rad(dec0))
    j_dec = np.full(6, dec0)
    res = m.match_roman_to_jwst([ra0], [dec0], j_ra, j_dec, radius_arcsec=0.15, k=3)
    assert res['n_within_radius'][0] == 6          # the count is exact
    assert res['sum_truncated'][0]


def test_nan_positions_never_match():
    j_ra, j_dec = _field(200)
    res = m.match_roman_to_jwst([np.nan, j_ra[0]], [j_dec[0], np.nan], j_ra, j_dec)
    assert np.all(res['nearest'] == -1)


def test_match_is_correct_near_ra_wrap_and_high_dec():
    # an RA=0 wrap and a pole-ward declination must not break the unit-vector tree
    for ra0, dec0 in ((0.0, 0.0), (359.9999, 60.0), (180.0, -80.0)):
        off = 0.08 * ARCSEC
        j_ra = np.array([ra0])
        j_dec = np.array([dec0])
        r_ra = np.array([(ra0 + off / np.cos(np.deg2rad(dec0))) % 360.0])
        res = m.match_roman_to_jwst(r_ra, [dec0], j_ra, j_dec, radius_arcsec=0.15)
        assert res['nearest'][0] == 0
        assert res['sep_arcsec'][0] == pytest.approx(0.08, abs=1e-3)


def test_flux_to_mag_ab():
    assert m.flux_jy_to_mag_ab([3631.0])[0] == pytest.approx(0.0, abs=1e-9)
    out = m.flux_jy_to_mag_ab([0.0, -1.0, np.nan, 3.631e-3])
    assert np.isnan(out[:3]).all()
    assert out[3] == pytest.approx(15.0, abs=1e-9)   # 3.631 mJy = 1e-6 of 3631 Jy


def test_crowd_radius_must_not_be_smaller():
    with pytest.raises(ValueError):
        m.match_roman_to_jwst([1.0], [1.0], [1.0], [1.0], radius_arcsec=0.3, crowd_radius_arcsec=0.1)


def test_frame_blocks_exceed_tolerance_ignores_unaccepted_blocks():
    blocks = [dict(ok=True, off_mas=55.0), dict(ok=False, off_mas=900.0),
              dict(ok=True, off_mas=12.0), dict(ok=None, off_mas=None)]
    bad = m.frame_blocks_exceed_tolerance(blocks)
    assert [b['off_mas'] for b in bad] == [55.0]


def test_roman_reference_ok_excludes_clip_rescued_rows():
    # v4.1: a rescued row has a real n_astro, so only the flag keeps it out
    confused = np.array([False, False, False, True, False])
    pos_astro = np.array([True, True, False, True, True])
    n_astro = np.array([5, 5, 5, 5, 2])
    rescued = np.array([False, True, False, False, False])
    assert m.roman_reference_ok(confused, pos_astro, n_astro, rescued).tolist() == [
        True, False, False, False, False]


def test_roman_reference_ok_v4_input_has_no_rescued_column():
    # v4 has no astro_clip_rescued column: the rule is the v4 one, unchanged
    confused = np.array([False, False, True])
    pos_astro = np.array([True, True, True])
    n_astro = np.array([3, 0, 9])
    assert m.roman_reference_ok(confused, pos_astro, n_astro).tolist() == [True, False, False]
