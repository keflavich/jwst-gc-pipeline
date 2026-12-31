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


def test_sibling_seed_prefers_own_module_and_refuses_spread():
    sibs = [('nrcb1', [10.0, -5.0]), ('nrcb2', [12.0, -4.0]), ('nrcb4', [11.0, -6.0]),
            ('nrca1', [40.0, 30.0]), ('nrca2', [41.0, 31.0])]
    seed, info = R.sibling_seed('nrcb3', sibs)
    np.testing.assert_allclose(seed, [11.0, -5.0])
    assert info['bulk_source'] == 'siblings_module'
    assert info['bulk_sibling_dets'] == ['nrcb1', 'nrcb2', 'nrcb4']
    # fewer than SIBLING_MIN in the own module: the whole exposure, which here is too spread to seed
    with pytest.raises(R.TieFrameError, match='not one pointing'):
        R.sibling_seed('nrcb3', [('nrcb1', [10.0, -5.0])] + sibs[3:])
    seed, info = R.sibling_seed('nrcb3', [('nrcb1', [10.0, -5.0]), ('nrca1', [14.0, -3.0]), ('nrca2', [12.0, -7.0])])
    assert info['bulk_source'] == 'siblings_exposure'
    np.testing.assert_allclose(seed, [12.0, -5.0])
    with pytest.raises(R.TieFrameError, match='need 2'):
        R.sibling_seed('nrcb3', [('nrcb1', [10.0, -5.0])])


def _exposure_frames(rx, ry, shifts_mas, noise_mas=3.0, seed=7):
    """One exposure's four nrcb 'detectors' (quadrants of the reference field), each the reference
    displaced by its own shift (frame = reference - shift), with a few mas of noise."""
    rng = np.random.default_rng(seed)
    quads = [(rx < 0) & (ry < 0), (rx >= 0) & (ry < 0), (rx < 0) & (ry >= 0), (rx >= 0) & (ry >= 0)]
    ra0, dec0 = 266.4, -28.9
    items = []
    for k, (q, s) in enumerate(zip(quads, shifts_mas)):
        xi = rx[q] - s[0] / 1e3 + rng.normal(0, noise_mas / 1e3, q.sum())
        eta = ry[q] - s[1] / 1e3 + rng.normal(0, noise_mas / 1e3, q.sum())
        ra, dec = R.untangent_arcsec(xi, eta, ra0, dec0)
        F = dict(ra=ra, dec=dec, xi=xi, eta=eta, q=np.full(q.sum(), 0.05), flags=np.zeros(q.sum(), int))
        det = f'nrcb{k + 1}'
        items.append((('001', '00001'), det, F, dict(file=f'f212n_{det}_exp00001.fits', det=det)))
    ref = dict(ra=R.untangent_arcsec(rx, ry, ra0, dec0)[0], dec=R.untangent_arcsec(rx, ry, ra0, dec0)[1])
    return items, ref


def _fake_bulk(refuse, true_by_file):
    """measure_bulk stand-in: the frame's true shift, or the production refusal for the files in ``refuse``."""
    def fake(ra, dec, ref_ra, ref_dec, context=''):
        if context in refuse:
            raise R.TieFrameError(f'{context}: no confirmed bulk peak (contrast 8.0, window 60")')
        s = true_by_file[context]
        return dict(dra=s[0], ddec=s[1], contrast=50.0, window_arcsec=10.0, swept=False, ok=True)
    return fake


def test_refused_bulk_is_seeded_from_siblings(monkeypatch):
    """The o113 nrcb case: one detector's histogram is refused.  Its exposure's other detectors seed it,
    and the seeded fit is a same-star tie (passes the residual cut) recovering the detector's own shift.
    The shift (1.2") is beyond the reference's nearest-neighbour spacing, so no seed means no tie."""
    rx, ry, _, _, _, _ = _synthetic(n_ref=20000, noise_mas=0.0)
    shifts = [[1200.0, -800.0], [1206.0, -795.0], [1197.0, -803.0], [1203.0, -806.0]]
    items, ref = _exposure_frames(rx, ry, shifts)
    true_by_file = {it[3]['file']: s for it, s in zip(items, shifts)}
    target = items[2][3]['file']
    monkeypatch.setattr(R, 'measure_bulk', _fake_bulk({target}, true_by_file))
    rxi, reta, rb, tree = R._reference_tree(dict(ra=ref['ra'], dec=ref['dec']), [(it[2]['xi'], it[2]['eta']) for it in items],
                                            266.4, -28.9)
    ties = R._tie_frames(items, ref, rxi, reta, rb, tree, 0.1, 20.0, 50, 'linear')
    assert all(t is not None for t in ties)
    flog = items[2][3]
    assert flog['bulk_source'] == 'siblings_module'
    assert 'no confirmed bulk peak' in flog['bulk_refused']
    assert sorted(flog['bulk_sibling_dets']) == ['nrcb1', 'nrcb2', 'nrcb4']
    np.testing.assert_allclose(ties[2][1]['shift_mas'], shifts[2], atol=0.3)
    assert max(ties[2][1]['rsig_mas']) < 4.0
    assert all(items[k][3]['bulk_source'] == 'histogram' for k in (0, 1, 3))

    # switched off: the production refusal stands
    items, ref = _exposure_frames(rx, ry, shifts)
    ties = R._tie_frames(items, ref, rxi, reta, rb, tree, 0.1, 20.0, 50, 'linear', sibling_seeding=False)
    assert ties[2] is None and items[2][3]['ok'] is False
    assert 'no confirmed bulk peak' in items[2][3]['error']


def test_sibling_seed_still_needs_same_star_tie(monkeypatch):
    """A refused detector that is NOT where its siblings say (0.6" off them) gets a seed, but the
    seeded fit finds chance pairs only and is refused: the seed never certifies a tie by itself."""
    rx, ry, _, _, _, _ = _synthetic(n_ref=20000, noise_mas=0.0)
    shifts = [[1200.0, -800.0], [1206.0, -795.0], [1800.0, -400.0], [1203.0, -806.0]]
    items, ref = _exposure_frames(rx, ry, shifts)
    true_by_file = {it[3]['file']: s for it, s in zip(items, shifts)}
    monkeypatch.setattr(R, 'measure_bulk', _fake_bulk({items[2][3]['file']}, true_by_file))
    rxi, reta, rb, tree = R._reference_tree(ref, [(it[2]['xi'], it[2]['eta']) for it in items], 266.4, -28.9)
    ties = R._tie_frames(items, ref, rxi, reta, rb, tree, 0.1, 20.0, 50, 'linear')
    assert ties[2] is None
    err = items[2][3]['error']
    assert err.startswith(f"{items[2][3]['file']}: no confirmed bulk peak") and '; sibling seed: ' in err
    assert [t is not None for t in ties] == [True, True, False, True]


def test_sibling_seeds_only_from_histogram_ties(monkeypatch):
    """Two refused detectors of one exposure: each is seeded from the two histogram-tied ones only."""
    rx, ry, _, _, _, _ = _synthetic(n_ref=20000, noise_mas=0.0)
    shifts = [[1200.0, -800.0], [1206.0, -795.0], [1197.0, -803.0], [1203.0, -806.0]]
    items, ref = _exposure_frames(rx, ry, shifts)
    true_by_file = {it[3]['file']: s for it, s in zip(items, shifts)}
    monkeypatch.setattr(R, 'measure_bulk', _fake_bulk({items[1][3]['file'], items[2][3]['file']}, true_by_file))
    rxi, reta, rb, tree = R._reference_tree(ref, [(it[2]['xi'], it[2]['eta']) for it in items], 266.4, -28.9)
    ties = R._tie_frames(items, ref, rxi, reta, rb, tree, 0.1, 20.0, 50, 'linear')
    assert all(t is not None for t in ties)
    assert sorted(items[1][3]['bulk_sibling_dets']) == ['nrcb1', 'nrcb4']
    assert sorted(items[2][3]['bulk_sibling_dets']) == ['nrcb1', 'nrcb4']


def test_siblings_come_from_the_same_exposure_only(monkeypatch):
    """Another exposure is another pointing: its detectors never seed this one."""
    rx, ry, _, _, _, _ = _synthetic(n_ref=20000, noise_mas=0.0)
    shifts = [[1200.0, -800.0], [1206.0, -795.0], [1197.0, -803.0], [1203.0, -806.0]]
    items, ref = _exposure_frames(rx, ry, shifts)
    items[2] = (('001', '00002'),) + items[2][1:]
    true_by_file = {it[3]['file']: s for it, s in zip(items, shifts)}
    monkeypatch.setattr(R, 'measure_bulk', _fake_bulk({items[2][3]['file']}, true_by_file))
    rxi, reta, rb, tree = R._reference_tree(ref, [(it[2]['xi'], it[2]['eta']) for it in items], 266.4, -28.9)
    ties = R._tie_frames(items, ref, rxi, reta, rb, tree, 0.1, 20.0, 50, 'linear')
    assert ties[2] is None
    assert '0 tied sibling detector(s) in the exposure' in items[2][3]['error']


def test_corner_error_grows_when_pairs_bunch_in_one_corner():
    """corner_err_mas / n_quad_min report extrapolation that cv_rsig cannot see."""
    rng = np.random.default_rng(21)
    rx, ry = rng.uniform(0, 60, 4000), rng.uniform(0, 60, 4000)
    tree = cKDTree(np.c_[rx, ry])
    # spread: every star of the frame has a counterpart
    noise = 0.009 / np.sqrt(2)
    fx, fy = rx + rng.normal(0, noise, rx.size), ry + rng.normal(0, noise, ry.size)
    sel = rng.choice(rx.size, 300, replace=False)
    _, spread, _ = R.tie_frame(fx[sel], fy[sel], rx, ry, tree, (0.0, 0.0))
    # bunched: the frame still spans 0-60", but only stars in a 15" corner have counterparts
    corner = np.flatnonzero((rx < 15) & (ry < 15))[:120]
    far = rng.choice(np.flatnonzero((rx > 20) | (ry > 20)), 180, replace=False)
    bx = np.r_[fx[corner], rng.uniform(0, 60, far.size)]
    by = np.r_[fy[corner], rng.uniform(0, 60, far.size)]
    bx[corner.size:] = np.where(bx[corner.size:] < 20, bx[corner.size:] + 25, bx[corner.size:])
    _, bunched, _ = R.tie_frame(bx, by, rx, ry, tree, (0.0, 0.0))
    assert spread['n_quad_min'] > 40 and bunched['n_quad_min'] == 0
    assert np.isfinite(spread['corner_err_mas']) and spread['corner_err_mas'] < 2.0
    assert bunched['corner_err_mas'] > 3 * spread['corner_err_mas']
