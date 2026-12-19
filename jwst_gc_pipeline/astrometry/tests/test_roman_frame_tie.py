import numpy as np
import pytest
from scipy.spatial import cKDTree

from jwst_gc_pipeline.astrometry import roman_frame_tie as R


def test_tangent_roundtrip():
    ra0, dec0 = 266.5, -28.9
    rng = np.random.default_rng(1)
    ra = ra0 + rng.uniform(-0.05, 0.05, 100)
    dec = dec0 + rng.uniform(-0.05, 0.05, 100)
    xi, eta = R.tangent_arcsec(ra, dec, ra0, dec0)
    ra2, dec2 = R.untangent_arcsec(xi, eta, ra0, dec0)
    assert np.max(np.abs((ra2 - ra) * np.cos(np.radians(dec)))) * 3.6e6 < 1e-3
    assert np.max(np.abs(dec2 - dec)) * 3.6e6 < 1e-3


def test_parse_frame_name():
    m = R.parse_frame_name('f212n_nrca1_o063_visit001_vgroup02101_exp00001_resbgsub_hybpsf_m7_daophot_basic.fits')
    assert m['det'] == 'nrca1' and m['tile'] == 'o063' and m['exp'] == '00001'
    assert R.parse_frame_name('basic_merged_indivexp_photometry_tables_merged_o063.fits') is None
    # long-wavelength frames carry no detector digit (F480M: nrcalong / nrcblong)
    m = R.parse_frame_name('f480m_nrcalong_o063_visit001_vgroup02101_exp00001_resbgsub_hybpsf_m7_daophot_basic.fits')
    assert m is not None and m['det'] == 'nrcalong' and m['exp'] == '00001'
    assert R.parse_frame_name('f480m_nrcblong_o063_visit001_vgroup02101_exp00002_resbgsub_hybpsf_m7_daophot_basic.fits')['det'] == 'nrcblong'


def _synthetic(n_ref=20000, noise_mas=3.0, seed=2, half_width=120.0):
    rng = np.random.default_rng(seed)
    rx = rng.uniform(-half_width, half_width, n_ref)
    ry = rng.uniform(-half_width, half_width, n_ref)
    # frame = reference seen through a known linear distortion + offset
    roll = np.radians(2.0 / 3600)
    scale = 25e-6
    shear = 10e-6
    M = np.array([[1 + scale, roll + shear], [-roll + shear, 1 + scale]])
    off = np.array([0.004, -0.003])
    Minv = np.linalg.inv(M)
    fx, fy = (Minv @ (np.c_[rx, ry] - off).T)
    fx = fx + rng.normal(0, noise_mas / 1e3, n_ref)
    fy = fy + rng.normal(0, noise_mas / 1e3, n_ref)
    return rx, ry, fx, fy, M, off


def test_tie_frame_recovers_linear_map():
    rx, ry, fx, fy, M, off = _synthetic()
    tree = cKDTree(np.c_[rx, ry])
    C, info, (ii, jr) = R.tie_frame(fx, fy, rx, ry, tree, (0.0, 0.0))
    # slope errors ~3e-7 for 20k stars of 3 mas over +-120"; tolerances ~5 sigma
    assert info['n_used'] > 19000
    np.testing.assert_allclose(C[:, :2], M, atol=2e-6)
    np.testing.assert_allclose(C[:, 2], off, atol=2e-4)
    assert info['rot_arcsec'] == pytest.approx(2.0, abs=0.25)
    assert info['scale_ppm'] == pytest.approx(25.0, abs=1.5)
    assert info['skew_ppm'] == pytest.approx(10.0, abs=1.5)
    # linear beats shift-only on held-out stars when the frame is distorted
    assert np.mean(info['cv_rsig_mas']['linear']) < np.mean(info['cv_rsig_mas']['shift'])
    X, Y = R.apply_linear(C, fx[ii], fy[ii])
    assert np.std((rx[jr] - X) * 1e3) == pytest.approx(3.0, rel=0.1)


def test_tie_frame_too_few():
    rx, ry, fx, fy, _, _ = _synthetic(n_ref=30)
    with pytest.raises(R.TieFrameError):
        R.tie_frame(fx, fy, rx, ry, cKDTree(np.c_[rx, ry]), (0.0, 0.0))


def test_collate_merges_exposures():
    rng = np.random.default_rng(3)
    x = rng.uniform(0, 100, 2000)
    y = rng.uniform(0, 100, 2000)
    expos = [dict(x=x + rng.normal(0, 0.002, 2000), y=y + rng.normal(0, 0.002, 2000), m=np.zeros(2000))
             for _ in range(4)]
    col = R.collate(expos, r=0.03)
    assert len(col['x']) == 2000
    assert np.all(col['n'] == 4)
    order = np.argsort(col['x'])
    np.testing.assert_allclose(col['x'][order], np.sort(x), atol=0.005)


def test_tie_frame_shift_model_is_translation():
    rx, ry, fx, fy, M, off = _synthetic()
    C, info, _ = R.tie_frame(fx, fy, rx, ry, cKDTree(np.c_[rx, ry]), (0.0, 0.0), model='shift')
    np.testing.assert_array_equal(C[:, :2], np.eye(2))
    np.testing.assert_allclose(C[:, 2], off, atol=3e-4)
    # the linear terms are still reported as diagnostics
    assert info['scale_ppm'] == pytest.approx(25.0, abs=1.5)
    with pytest.raises(ValueError):
        R.tie_frame(fx, fy, rx, ry, cKDTree(np.c_[rx, ry]), (0.0, 0.0), model='quadratic')


def test_shift_mas_is_frame_offset_off_tile_centre():
    """A frame far from the tile tangent origin and rotated: the logged shift is the frame's offset.

    The linear map's translation C[:, 2] sits at the tile origin, so for a frame 360" away with a
    10" rotation it differs from the frame offset by ~17 mas; ``shift_mas`` must be the mean
    (reference - frame) of the final pairs, and the shift model must apply exactly that.
    """
    rng = np.random.default_rng(5)
    n = 20000
    cx, cy = 300.0, -200.0                       # frame centre in the tile tangent plane, arcsec
    rx = cx + rng.uniform(-60, 60, n)
    ry = cy + rng.uniform(-60, 60, n)
    roll = np.radians(10.0 / 3600)
    M = np.array([[1.0, roll], [-roll, 1.0]])
    off = np.array([0.002, -0.001])
    fx, fy = np.linalg.inv(M) @ (np.c_[rx, ry] - off).T
    fx = fx + rng.normal(0, 3e-3, n)
    fy = fy + rng.normal(0, 3e-3, n)
    true_mas = np.array([np.mean(rx - fx), np.mean(ry - fy)]) * 1e3
    tree = cKDTree(np.c_[rx, ry])
    C, info, (ii, jr) = R.tie_frame(fx, fy, rx, ry, tree, tuple(true_mas / 1e3))
    np.testing.assert_allclose(info['shift_mas'], true_mas, atol=0.1)
    assert np.hypot(*(np.array(info['C_origin_mas']) - true_mas)) > 10.0   # the trap is real
    np.testing.assert_allclose(info['C_origin_mas'], off * 1e3, atol=0.3)
    Cs, infos, _ = R.tie_frame(fx, fy, rx, ry, tree, tuple(true_mas / 1e3), model='shift')
    np.testing.assert_allclose(Cs[:, 2] * 1e3, infos['shift_mas'], atol=1e-9)
    np.testing.assert_allclose(infos['shift_mas'], true_mas, atol=0.1)


def test_large_offset_needs_histogram_seed():
    """A frame shifted by more than the reference's nearest-neighbour spacing (~0.85" here).

    Seeded at zero, matching inside 100 mas finds only chance pairs, and the fit is refused
    (too few clipped pairs, or the scatter gate) instead of returned.  Seeded by the density-immune histogram
    (``measure_bulk``), the same frame ties to the true map.
    """
    rx, ry, fx, fy, M, off = _synthetic()
    big = np.array([1.5, -0.9])
    fx, fy = fx - big[0], fy - big[1]
    tree = cKDTree(np.c_[rx, ry])
    with pytest.raises(R.TieFrameError):
        R.tie_frame(fx, fy, rx, ry, tree, (0.0, 0.0))
    ra0, dec0 = 266.4, -28.9
    sub = slice(0, 3000)          # a frame's worth of tie stars against the full reference
    fra, fdec = R.untangent_arcsec(fx[sub], fy[sub], ra0, dec0)
    rra, rdec = R.untangent_arcsec(rx, ry, ra0, dec0)
    bulk = R.measure_bulk(fra, fdec, rra, rdec, context='synthetic')
    assert bulk['dra'] / 1e3 == pytest.approx(big[0] + off[0], abs=0.03)
    assert bulk['ddec'] / 1e3 == pytest.approx(big[1] + off[1], abs=0.03)
    C, info, _ = R.tie_frame(fx, fy, rx, ry, tree, (bulk['dra'] / 1e3, bulk['ddec'] / 1e3))
    np.testing.assert_allclose(C[:, :2], M, atol=2e-6)
    np.testing.assert_allclose(C[:, 2], off + M @ big, atol=3e-4)


def test_scatter_gate_refuses_chance_pairs():
    rx, ry, fx, fy, _, off = _synthetic(noise_mas=30.0)
    with pytest.raises(R.TieFrameError, match='not a same-star tie'):
        R.tie_frame(fx, fy, rx, ry, cKDTree(np.c_[rx, ry]), tuple(off), min_n=20)
