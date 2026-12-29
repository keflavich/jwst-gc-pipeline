"""One-frame-ghost flag: the measurement (``cmz.one_frame_ghosts``) and its
columns in the 10678 joint catalog.  Synthetic files.

Two exposures of one detector see the same field.  A source is placed at a
"field" pixel; its pixel in an exposure is that minus the exposure's shift, and
its sky position is a distorted function of the field pixel.
"""
import datetime
import os

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from jwst_gc_pipeline.cmz import frame_roll_lineage as FRL
from jwst_gc_pipeline.cmz import one_frame_ghosts as OFG
from jwst_gc_pipeline.cmz import treasury_joint_catalog as TJC

RA0, DEC0 = 266.30, -29.10
PIXSCALE = 0.063
SHIFTS = ((0.0, 0.0), (300.0, 200.0))
BANDS = ('f212n', 'f480m')
T0 = 1.76e9
#: skycoord_ref lies this far (arcsec, in Dec) from the band positions: more than
#: the match radius, so numbers measured at the wrong position come out wrong.
REF_OFFSET = 0.1
#: Vega zero points (Jy) of the tile tables.
VEGA_JY = {'f212n': 674.84, 'f480m': 153.455}
M8_STEM = 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_dedup'
NUMBER_COLUMNS = ('frame_drift_px', 'frame_edge_px', 'frame_nfound',
                  'frame_ncover')


def sky(px, py, ra0=RA0):
    """Sky position (deg) of field pixels: linear plus ~1% distortion."""
    dx = np.asarray(px, dtype=float) - 1024.0
    dy = np.asarray(py, dtype=float) - 1024.0
    xi = PIXSCALE * (dx + 1e-5 * dx**2 + 4e-6 * dx * dy)
    eta = PIXSCALE * (dy - 8e-6 * dy**2 + 3e-6 * dx**2)
    dec = DEC0 + eta / 3600.0
    return (ra0 + xi / 3600.0 / np.cos(np.radians(DEC0))) % 360.0, dec


def background(shift):
    """Field pixels of a grid of stars filling the exposure's detector."""
    g = np.linspace(8.0, 2039.0, 16)
    x, y = np.meshgrid(g, g)
    return x.ravel() + shift[0], y.ravel() + shift[1]


def write_exposure(path, shift, sources=(), ra0=RA0):
    """A per-exposure catalog: the background grid (flux 100) plus ``sources``,
    ``(field x, field y, flux, drift in px)``."""
    bx, by = background(shift)
    extra = np.array(sources, dtype=float).reshape(-1, 4)
    px, py = np.concatenate([bx, extra[:, 0]]), np.concatenate([by, extra[:, 1]])
    ra, dec = sky(px, py, ra0)
    drift = np.concatenate([np.zeros(len(bx)), extra[:, 3]])
    table = Table()
    table['x_fit'], table['y_fit'] = px - shift[0], py - shift[1]
    table['x_init'], table['y_init'] = table['x_fit'] - 0.6 * drift, table['y_fit'] + 0.8 * drift
    table['flux_fit'] = np.concatenate([np.full(len(bx), 100.0), extra[:, 2]])
    table['skycoord_centroid'] = SkyCoord(ra * u.deg, dec * u.deg)
    table.write(path, overwrite=True)
    return str(path)


def measure(tmp_path, rows, *exposures, shifts=SHIFTS, ra0=RA0):
    """Measure merged ``rows`` (field x, field y, flux) against exposures given
    as source lists."""
    paths = [write_exposure(tmp_path / f'exp{i}.fits', shift, sources, ra0)
             for i, (shift, sources) in enumerate(zip(shifts, exposures))]
    px, py, flux = np.array(rows, dtype=float).T
    ra, dec = sky(px, py, ra0)
    numbers, info = OFG.measure_one_frame_fits(ra, dec, flux, paths)
    assert info['n_frames'] == len(paths)
    return numbers


def flagged(numbers):
    rule_a, rule_b = OFG.one_frame_ghost_rule(**numbers)
    return list(rule_a | rule_b)


# --- the rule ---------------------------------------------------------------
@pytest.mark.parametrize('drift, edge, nfound, ncover, a, b', [
    (2.01, 500, 1, 2, True, False),
    (2.00, 500, 1, 2, False, False),     # drift limit is exclusive
    (9.00, 500, 1, 1, False, False),     # A needs a second covering exposure
    (9.00, 500, 2, 2, False, False),     # a second exposure has it
    (0.10, 5.99, 1, 1, False, True),
    (0.10, 6.00, 1, 1, False, False),    # edge limit is exclusive
    (0.10, 1.00, 1, 0, False, False),    # no exposure covers it
    (0.10, 1.00, 2, 1, False, False),
    (3.00, 1.00, 1, 2, True, True),
    (np.nan, np.nan, 0, 4, False, False),    # no matching fit at all
    (np.nan, np.nan, -1, -1, False, False),  # not tested
])
def test_rule(drift, edge, nfound, ncover, a, b):
    rule_a, rule_b = OFG.one_frame_ghost_rule([drift], [edge], [nfound], [ncover])
    assert (bool(rule_a[0]), bool(rule_b[0])) == (a, b)


def test_rule_text_states_the_constants():
    assert OFG.ONE_FRAME_GHOST_RULE == (
        'A: drift > 2.0 px, nfound <= 1, ncover >= 2; '
        'B: edge < 6.0 px, nfound <= 1, ncover >= 1')


# --- the measurement --------------------------------------------------------
@pytest.mark.parametrize('ra0', [RA0, 0.0])
def test_star_in_both_exposures_and_drifted_fit_in_one(tmp_path, ra0):
    star, ghost = (1000., 1000., 50.), (1200., 900., 50.)
    out = measure(tmp_path, [star, ghost],
                  [star + (0.3,), ghost + (4.0,)], [star + (0.2,)], ra0=ra0)
    assert list(out['nfound']) == [2, 1]
    assert list(out['ncover']) == [2, 2]
    np.testing.assert_allclose(out['drift'][1], 4.0, atol=1e-6)
    np.testing.assert_allclose(out['edge'][1], 2047 - 1200, atol=1e-6)
    assert flagged(out) == [False, True]


def test_edge_fit_of_one_exposure_that_the_other_covers(tmp_path):
    # field x = 303 is 3 px from the edge of exposure 1 and inside exposure 0
    ghost = (303., 900., 50.)
    out = measure(tmp_path, [ghost], [], [ghost + (0.1,)])
    assert (out['nfound'][0], out['ncover'][0]) == (1, 1)
    np.testing.assert_allclose(out['edge'], 3.0, atol=1e-6)
    assert flagged(out) == [True]


@pytest.mark.parametrize('pixel, edge', [
    ((3.0, 900.0), 3.0), ((900.0, 3.0), 3.0),
    ((2043.0, 900.0), 4.0), ((900.0, 2043.0), 4.0)])
def test_edge_distance_counts_from_every_side(tmp_path, pixel, edge):
    out = measure(tmp_path, [pixel + (50.,)], [pixel + (50., 0.1)], [],
                  shifts=((0., 0.), (5000., 0.)))
    np.testing.assert_allclose(out['edge'], edge, atol=1e-6)
    # no other exposure covers it, so nothing contradicts it
    assert out['ncover'][0] == 0
    assert flagged(out) == [False]


@pytest.mark.parametrize('dmag, nfound', [(0.0, 2), (0.65, 2), (-0.65, 2),
                                          (0.75, 1), (-0.75, 1)])
def test_match_needs_a_consistent_flux(tmp_path, dmag, nfound):
    row = (1000., 1000., 50.)
    other = (1000., 1000., 50. * 10**(0.4 * dmag), 0.1)
    out = measure(tmp_path, [row], [row + (3.,)], [other])
    assert out['nfound'][0] == nfound
    assert flagged(out) == [nfound == 1]


@pytest.mark.parametrize('offset_px, nfound', [(0.9, 2), (1.0, 1)])
def test_match_radius(tmp_path, offset_px, nfound):
    # 0.9 px = 57 mas, 1.0 px = 63 mas
    row = (1000., 1000., 50.)
    out = measure(tmp_path, [row], [row + (3.,)],
                  [(1000. + offset_px, 1000., 50., 0.1)])
    assert out['nfound'][0] == nfound


def test_match_looks_past_a_nearer_fit_of_another_flux(tmp_path):
    row = (1000., 1000., 50.)
    blend = [(1000.2, 1000., 1000., 0.1), (1000.5, 1000., 45., 0.1)]
    out = measure(tmp_path, [row], [row + (3.,)], blend)
    assert out['nfound'][0] == 2


def test_two_fits_in_one_exposure_are_one_exposure(tmp_path):
    row = (1000., 1000., 50.)
    out = measure(tmp_path, [row],
                  [row + (3.,), (1000.5, 1000., 45., 0.1)], [])
    assert out['nfound'][0] == 1
    assert flagged(out) == [True]


@pytest.mark.parametrize('swap', [False, True])
def test_numbers_come_from_the_nearest_matching_fit(tmp_path, swap):
    row = (1000., 1000., 50.)
    near, far = (1000.1, 1000., 50., 1.5), (1000.6, 1000., 50., 5.0)
    exposures = ([far], [near]) if swap else ([near], [far])
    out = measure(tmp_path, [row], *exposures)
    np.testing.assert_allclose(out['drift'], 1.5, atol=1e-6)
    # and within one exposure
    out = measure(tmp_path, [row], [far, near], [])
    np.testing.assert_allclose(out['drift'], 1.5, atol=1e-6)


@pytest.mark.parametrize('x, ncover', [(4.0, 0), (5.5, 0), (6.5, 1), (2040.5, 1),
                                       (2041.5, 0), (2060.0, 0), (-3.0, 0)])
def test_cover_margin(tmp_path, x, ncover):
    out = measure(tmp_path, [(x, 1000., 50.)], [], shifts=((0., 0.),))
    assert out['ncover'][0] == ncover
    assert out['nfound'][0] == 0
    assert np.isnan(out['drift'][0]) and np.isnan(out['edge'][0])


def test_no_cover_far_from_the_detector(tmp_path, monkeypatch):
    """Far away the sky -> pixel polynomial folds back onto the detector; the
    linear map keeps those positions out."""
    path = write_exposure(tmp_path / 'exp0.fits', (0., 0.))
    ra0, dec0 = (float(a) for a in sky(1024., 1024.))
    g = np.arange(-80000., 80001., 400.)
    dx, dy = (a.ravel() for a in np.meshgrid(g, g))
    far = np.hypot(dx, dy) > 4000.
    dx, dy = dx[far], dy[far]
    ra = ra0 + dx * PIXSCALE / 3600. / np.cos(np.radians(DEC0))
    dec = dec0 + dy * PIXSCALE / 3600.

    def n_covered():
        out, _ = OFG.measure_one_frame_fits(ra, dec, np.ones(len(ra)), [path])
        return out['ncover'].sum()

    assert n_covered() == 0
    monkeypatch.setattr(OFG, 'LINEAR_MARGIN_PX', np.inf)
    assert n_covered() > 0      # the positions do reach the fold


def test_match_across_ra_zero(tmp_path):
    """The two fits of one star lie on either side of RA = 0."""
    out = measure(tmp_path, [(1023.9, 1000., 50.)],
                  [(1023.7, 1000., 50., 0.1)], [(1024.4, 1000., 50., 0.1)],
                  ra0=0.0)
    ra, _ = sky([1023.7, 1024.4], [1000., 1000.], 0.0)
    assert ra[0] > 359 and ra[1] < 1
    assert (out['nfound'][0], out['ncover'][0]) == (2, 2)


def test_a_map_that_misses_the_fits_raises(tmp_path):
    path = write_exposure(tmp_path / 'exp0.fits', (0., 0.))
    table = Table.read(path)
    table['x_fit'][40] += 30.0
    table.write(path, overwrite=True)
    ra, dec = sky([1000.], [1000.])
    with pytest.raises(OFG.OneFrameGhostError, match='misses a fit by'):
        OFG.measure_one_frame_fits(ra, dec, [50.], [path])


def test_too_few_fits_raise(tmp_path):
    path = write_exposure(tmp_path / 'exp0.fits', (0., 0.))
    Table.read(path)[:100].write(path, overwrite=True)
    ra, dec = sky([1000.], [1000.])
    with pytest.raises(OFG.OneFrameGhostError, match='too few'):
        OFG.measure_one_frame_fits(ra, dec, [50.], [path])


def test_fits_without_a_position_are_ignored_and_a_missing_column_raises(tmp_path):
    path = write_exposure(tmp_path / 'exp0.fits', (0., 0.),
                          [(1000., 1000., 50., 3.0)])
    table = Table.read(path)
    n = len(table)
    table['x_fit'][-1] = np.nan
    table.write(path, overwrite=True)
    assert len(OFG.read_frame_fits(path).x) == n - 1
    table.remove_column('x_init')
    table.write(path, overwrite=True)
    with pytest.raises(OFG.OneFrameGhostError, match="no column 'x_init'"):
        OFG.read_frame_fits(path)


@pytest.mark.parametrize('ra, flux', [(np.nan, 1.0), (RA0, np.nan), (RA0, 0.0)])
def test_rows_must_be_measurable(ra, flux):
    with pytest.raises(ValueError, match='finite position'):
        OFG.measure_one_frame_fits([ra], [DEC0], [flux], [])


# --- the joint catalog ------------------------------------------------------
def _stamp(path, when):
    os.utime(path, (when, when))


def write_tile(root, obs, rows, exposures, *, label='_lblmerged', cmd=None,
               cards=None, flags=None):
    """One m8_dedup tile with the files its header lists.

    ``rows``: merged rows (field x, field y, flux), the same in both bands, on
    top of the background stars.  ``exposures``: per band, one source list per
    exposure.  ``flags``: ``{column: row indices (into rows) that are True}``.
    """
    catalogs = root / 'catalogs'
    catalogs.mkdir(parents=True, exist_ok=True)
    bg = np.unique(np.concatenate([np.column_stack(background(s)) for s in SHIFTS]),
                   axis=0)
    px = np.concatenate([[r[0] for r in rows], bg[:, 0]])
    py = np.concatenate([[r[1] for r in rows], bg[:, 1]])
    flux = np.concatenate([[r[2] for r in rows], np.full(len(bg), 100.0)])
    n = len(px)
    ra, dec = sky(px, py)
    table = Table()
    table['skycoord_ref'] = SkyCoord(ra * u.deg, (dec + REF_OFFSET / 3600) * u.deg)
    for band in BANDS:
        digits, banddir = band[1:4], root / band.upper()
        banddir.mkdir(exist_ok=True)
        for i, shift in enumerate(SHIFTS):
            name = (f'{band}_nrca1_o{obs}_visit001_vgroup02101_exp{i:05d}_'
                    f'resbgsub_hybpsf_m7_daophot_basic{label}.fits')
            write_exposure(banddir / name, shift, exposures[band][i])
            _stamp(banddir / name, T0)
            table.meta[f'{digits}FN{i}'] = name
        merged = catalogs / f'{band}_merged_o{obs}_m7_vetted.fits'
        merged.write_bytes(b'BAND')
        _stamp(merged, T0 + 100)
        table.meta[f'{digits}FILE'] = str(merged)
        table.meta[f'{digits}FILT'] = band
        table[f'flux_{band}'] = flux
        table[f'flux_jy_{band}'] = flux * 1e-6
        table[f'eflux_jy_{band}'] = flux * 1e-8
        table[f'mag_vega_{band}'] = -2.5 * np.log10(flux * 1e-6 / VEGA_JY[band])
        table[f'skycoord_{band}'] = SkyCoord(ra * u.deg, dec * u.deg)
        for c in ('is_saturated', 'replaced_saturated', 'forced_filled'):
            table[f'{c}_{band}'] = np.zeros(n, dtype=bool)
    for c, idx in (flags or {}).items():
        table[c][idx] = True
    table['cmd_default'] = np.ones(n, dtype=bool)
    if cmd is not None:
        table['cmd_default'][:len(rows)] = cmd
    table['n_filt_independent'] = np.full(n, 2, dtype=np.int16)
    table.meta['VERSION'] = datetime.datetime.fromtimestamp(T0 + 200).isoformat()
    table.meta['GCTAG'] = '2026-12-28_PR0'
    table.meta.update(cards or {})
    path = catalogs / f'{M8_STEM}_o{obs}.fits'
    table.write(path, overwrite=True)
    return path


STAR, DRIFTED, ON_EDGE = (1000., 1000., 50.), (1210., 910., 50.), (303., 950., 50.)
#: F212N: both exposures see the star, one the drifted fit, one the edge fit.
#: F480M: both see all three.
EXPOSURES = {
    'f212n': [[STAR + (0.1,), DRIFTED + (4.0,)], [STAR + (0.1,), ON_EDGE + (0.1,)]],
    'f480m': [[STAR + (0.1,), DRIFTED + (4.0,), ON_EDGE + (0.1,)]] * 2,
}
ROWS = [STAR, DRIFTED, ON_EDGE]


def build(root, **kwargs):
    return TJC.build_joint_catalog(str(root / 'catalogs'), tile_kind='m8_dedup',
                                   **kwargs)


def row_of(table, source):
    ra, dec = sky(source[0], source[1])
    ref = SkyCoord(ra * u.deg, (dec + REF_OFFSET / 3600) * u.deg)
    sep = table['skycoord_ref'].separation(ref).arcsec
    assert sep.min() < 0.01
    return table[int(np.argmin(sep))]


def test_joint_catalog_columns_provenance_and_cards(tmp_path):
    write_tile(tmp_path, '040', ROWS, EXPOSURES)
    table, prov = build(tmp_path, one_frame_ghosts=True)
    star, drifted, on_edge = (row_of(table, s) for s in ROWS)
    assert [bool(r['one_frame_ghost_f212n']) for r in (star, drifted, on_edge)] == [
        False, True, True]
    assert not np.any(table['one_frame_ghost_f480m'])
    assert (star['frame_nfound_f212n'], star['frame_ncover_f212n']) == (2, 2)
    assert (drifted['frame_nfound_f212n'], drifted['frame_ncover_f212n']) == (1, 2)
    assert (on_edge['frame_nfound_f212n'], on_edge['frame_ncover_f212n']) == (1, 1)
    np.testing.assert_allclose(drifted['frame_drift_px_f212n'], 4.0, atol=1e-5)
    np.testing.assert_allclose(on_edge['frame_edge_px_f212n'], 3.0, atol=1e-3)
    assert drifted['frame_nfound_f480m'] == 2
    assert table['frame_nfound_f212n'].dtype == np.int16
    assert table['frame_drift_px_f212n'].dtype == np.float32

    block = prov['one_frame_ghost']
    assert block['bands'] == ['f212n', 'f480m']
    assert block['n_flagged'] == {'f212n': 2, 'f480m': 0}
    assert block['rule'] == OFG.ONE_FRAME_GHOST_RULE
    assert (block['drift_min_px'], block['drift_min_cover'], block['edge_max_px'],
            block['edge_min_cover'], block['max_found'], block['match_arcsec'],
            block['match_dmag'], block['cover_margin_px']) == (
                2.0, 2, 6.0, 1, 1, 0.060, 0.7, 6.0)
    assert block['pipeline_commit']
    tile = prov['tiles']['040']
    counts = tile['one_frame_ghost_tile']['f212n']
    assert counts.pop('max_map_residual_px') < 0.1
    assert counts == dict(n_tested=len(table), n_unmatched=0, n_flagged=2,
                          n_rule_a=1, n_rule_b=1, n_frames=2)
    assert tile['one_frame_ghost_kept'] == {'f212n': 2, 'f480m': 0}
    assert (table.meta['CMZOFGDR'], table.meta['CMZOFGED']) == (2.0, 6.0)


def test_joint_catalog_default_build_is_unchanged(tmp_path):
    """Without the option: no columns, no cards, a null provenance entry, and
    no need for the per-exposure catalogs.  With it: only columns added."""
    write_tile(tmp_path, '040', ROWS, EXPOSURES)
    flagged_table, _ = build(tmp_path, one_frame_ghosts=True)
    for band in BANDS:
        for path in (tmp_path / band.upper()).iterdir():
            path.unlink()
    plain, prov = build(tmp_path)
    assert prov['one_frame_ghost'] is None
    assert not any(k.startswith('one_frame_ghost') for k in prov['tiles']['040'])
    assert not any(k.startswith('CMZOFG') for k in plain.meta)
    added = set(flagged_table.colnames) - set(plain.colnames)
    assert added == {f'{c}_{b}' for b in BANDS
                     for c in NUMBER_COLUMNS + ('one_frame_ghost',)}
    assert set(plain.colnames) <= set(flagged_table.colnames)
    assert len(plain) == len(flagged_table)
    for name in plain.colnames:
        if name.startswith('skycoord'):
            assert np.all(plain[name] == flagged_table[name])
        else:
            np.testing.assert_array_equal(np.asarray(plain[name]),
                                          np.asarray(flagged_table[name]))


@pytest.mark.parametrize('column', ['is_saturated_f212n', 'replaced_saturated_f212n',
                                    'forced_filled_f212n', 'flux_f212n'])
def test_rows_without_a_fit_of_their_own_are_not_tested(tmp_path, column):
    if column == 'flux_f212n':
        path = write_tile(tmp_path, '040', ROWS, EXPOSURES)
        table = Table.read(path)
        table['flux_f212n'][[1, 2]] = [np.nan, -5.0]
        table.write(path, overwrite=True)
    else:
        write_tile(tmp_path, '040', ROWS, EXPOSURES, flags={column: [1, 2]})
    table, prov = build(tmp_path, one_frame_ghosts=True)
    for source in (DRIFTED, ON_EDGE):
        row = row_of(table, source)
        assert not row['one_frame_ghost_f212n']
        assert (row['frame_nfound_f212n'], row['frame_ncover_f212n']) == (-1, -1)
        assert np.isnan(row['frame_drift_px_f212n'])
        assert np.isnan(row['frame_edge_px_f212n'])
    counts = prov['tiles']['040']['one_frame_ghost_tile']['f212n']
    assert counts['n_tested'] == len(table) - 2


def test_a_missing_or_rewritten_exposure_catalog_stops_the_build(tmp_path):
    write_tile(tmp_path, '040', ROWS, EXPOSURES)
    path = next((tmp_path / 'F480M').iterdir())
    _stamp(path, T0 + 5000)
    with pytest.raises(FRL.UnverifiedInputsError, match='newer than') as err:
        build(tmp_path, one_frame_ghosts=True)
    assert '_o040.fits' in str(err.value)
    path.unlink()
    with pytest.raises(FRL.UnverifiedInputsError, match='is missing'):
        build(tmp_path, one_frame_ghosts=True)


def test_only_the_listed_spelling_of_an_exposure_is_read(tmp_path):
    """A second spelling of the same exposures in the directory, with a fit
    that would clear both ghosts, does not count."""
    write_tile(tmp_path, '040', ROWS, EXPOSURES)
    for path in list((tmp_path / 'F212N').iterdir()):
        shift = SHIFTS[int(path.name.split('_exp')[1][:5])]
        for other in ('_lblnrca', ''):
            twin = path.with_name(path.name.replace('_lblmerged', other))
            write_exposure(twin, shift, [r + (0.1,) for r in ROWS])
            _stamp(twin, T0)
    table, prov = build(tmp_path, one_frame_ghosts=True)
    assert prov['one_frame_ghost']['n_flagged'] == {'f212n': 2, 'f480m': 0}
    assert prov['tiles']['040']['one_frame_ghost_tile']['f212n']['n_frames'] == 2


def test_two_listed_spellings_of_one_exposure_raise(tmp_path):
    first = ('f212n_nrca1_o040_visit001_vgroup02101_exp00000_resbgsub_hybpsf_'
             'm7_daophot_basic_lblnrca.fits')
    path = write_tile(tmp_path, '040', ROWS, EXPOSURES, cards={'212FN2': first})
    write_exposure(tmp_path / 'F212N' / first, SHIFTS[0])
    _stamp(tmp_path / 'F212N' / first, T0)
    with pytest.raises(OFG.OneFrameGhostError, match='two spellings'):
        TJC.one_frame_ghost_inputs(str(path), ['f212n'])


def test_tables_that_do_not_match_the_tile_raise(tmp_path):
    path = write_tile(tmp_path, '040', ROWS, EXPOSURES)
    table = Table.read(path)
    table['flux_f480m'] *= 10.0
    table.write(path, overwrite=True)
    with pytest.raises(OFG.OneFrameGhostError, match='f480m.*no matching fit'):
        build(tmp_path, one_frame_ghosts=True)


@pytest.mark.parametrize('n_unmatched, raises', [(2, False), (3, True)])
def test_matched_share_limit_holds_per_band(tmp_path, n_unmatched, raises):
    """Rows without a fit in one band only, just below and above 0.5% of it."""
    blank = [(600. + 40. * i, 700., 50.) for i in range(n_unmatched)]
    seen = [b + (0.1,) for b in blank]
    exposures = dict(EXPOSURES, f212n=[e + seen for e in EXPOSURES['f212n']])
    path = write_tile(tmp_path, '040', ROWS + blank, exposures)
    share = n_unmatched / len(Table.read(path))
    assert (share > 0.005) == raises and 0.0035 < share < 0.0065
    if raises:
        with pytest.raises(OFG.OneFrameGhostError,
                           match=f'f480m: {n_unmatched} of .* no matching fit'):
            build(tmp_path, one_frame_ghosts=True)
    else:
        _, prov = build(tmp_path, one_frame_ghosts=True)
        counts = prov['tiles']['040']['one_frame_ghost_tile']
        assert (counts['f212n']['n_unmatched'],
                counts['f480m']['n_unmatched']) == (0, n_unmatched)


@pytest.mark.parametrize('drop', ['is_saturated_f480m', 'replaced_saturated_f480m',
                                  'flux_f480m', 'skycoord_f480m'])
def test_columns_refuse_an_incomplete_band(tmp_path, drop):
    path = write_tile(tmp_path, '040', ROWS, EXPOSURES)
    inputs = TJC.one_frame_ghost_inputs(str(path), BANDS)
    table = Table.read(path)
    table.remove_column(drop)
    with pytest.raises(KeyError, match='one-frame-ghost'):
        TJC.one_frame_ghost_columns(table, BANDS, inputs)


def test_columns_of_a_band_the_tile_lacks(tmp_path):
    path = write_tile(tmp_path, '040', ROWS, EXPOSURES)
    table = Table.read(path)
    table.remove_columns([c for c in table.colnames if c.endswith('_f480m')])
    cols, counts = TJC.one_frame_ghost_columns(
        table, BANDS, TJC.one_frame_ghost_inputs(str(path), ['f212n']))
    assert counts['f480m'] is None and counts['f212n']['n_flagged'] == 2
    assert not cols['one_frame_ghost_f480m'].any()
    assert (cols['frame_ncover_f480m'] == -1).all()


def test_flag_follows_the_surviving_row(tmp_path, monkeypatch):
    """Tiles 040 and 041 list the same sources.  040 measures both as ghosts,
    041 has them in two exposures.  041's drifted row and 040's edge row win
    the dedup; the joint rows carry the flag and numbers of the tile they came
    from."""
    monkeypatch.setattr(TJC, 'run_overlap_gate', lambda *a, **k: [])
    clean = {b: EXPOSURES['f480m'] for b in BANDS}
    write_tile(tmp_path, '040', ROWS, EXPOSURES, cmd=[True, False, True])
    # the rows are in another order, so an index taken from the wrong tile shows
    write_tile(tmp_path, '041', [ON_EDGE, STAR, DRIFTED], clean,
               cmd=[False, False, True])
    table, prov = build(tmp_path, one_frame_ghosts=True)
    drifted, on_edge = row_of(table, DRIFTED), row_of(table, ON_EDGE)
    assert (drifted['joint_tile'], on_edge['joint_tile']) == ('041', '040')
    assert not drifted['one_frame_ghost_f212n']
    assert drifted['frame_nfound_f212n'] == 2
    assert on_edge['one_frame_ghost_f212n']
    assert on_edge['frame_nfound_f212n'] == 1
    assert int(np.sum(table['one_frame_ghost_f212n'])) == 1
    tiles = prov['tiles']
    assert tiles['040']['one_frame_ghost_tile']['f212n']['n_flagged'] == 2
    assert tiles['040']['one_frame_ghost_kept']['f212n'] == 1
    assert tiles['041']['one_frame_ghost_tile']['f212n']['n_flagged'] == 0
    assert tiles['041']['one_frame_ghost_kept']['f212n'] == 0


def test_flag_follows_the_row_whatever_the_order_of_the_match_table(tmp_path):
    """The match table lists the tile's rows backwards and without the star."""
    path = write_tile(tmp_path, '040', ROWS, EXPOSURES)
    n = len(Table.read(path))
    match = Table(dict(obsid=np.full(n - 1, '040'),
                       tile_row=np.arange(n - 1, 0, -1)))
    table, _ = TJC.gather_survivor_rows(
        {'040': str(path)}, match, np.ones(n - 1, dtype=bool),
        np.full(n - 1, '', dtype=object), ghost_bands=['f212n'],
        ghost_inputs={'040': TJC.one_frame_ghost_inputs(str(path), ['f212n'])})
    flagged_rows = table[table['one_frame_ghost_f212n']]
    assert len(flagged_rows) == 2
    for source in (DRIFTED, ON_EDGE):
        assert row_of(table, source)['one_frame_ghost_f212n']
    np.testing.assert_allclose(row_of(table, DRIFTED)['frame_drift_px_f212n'], 4.0,
                               atol=1e-4)


@pytest.mark.parametrize('band', BANDS)
@pytest.mark.parametrize('column, value, match', [
    ('frame_nfound', 2, '1 row.s. disagree'),
    ('forced_filled', True, '1 flagged row'),
    ('is_saturated', True, '1 flagged row'),
    ('replaced_saturated', True, '1 flagged row'),
    ('flux', np.nan, '1 flagged row')])
def test_the_joint_check_refuses_a_mispaired_flag(tmp_path, monkeypatch, band,
                                                  column, value, match):
    # the ghosts are in `band`, the other band is clean
    exposures = {b: EXPOSURES['f212n' if b == band else 'f480m'] for b in BANDS}
    write_tile(tmp_path, '040', ROWS, exposures)
    real = TJC.gather_survivor_rows

    def mispaired(*args, **kwargs):
        table, counts = real(*args, **kwargs)
        ghost = np.flatnonzero(table[f'one_frame_ghost_{band}'])[0]
        table[f'{column}_{band}'][ghost] = value
        return table, counts

    monkeypatch.setattr(TJC, 'gather_survivor_rows', mispaired)
    with pytest.raises(OFG.OneFrameGhostError,
                       match=f'one_frame_ghost_{band}: .*{match}'):
        build(tmp_path, one_frame_ghosts=True)


def test_command_line_option(tmp_path, monkeypatch):
    seen = {}

    def fake(input_dir, **kwargs):
        seen.update(kwargs)
        return Table({'a': [1]}), dict(n_tiles=1, n_clusters=0)

    monkeypatch.setattr(TJC, 'build_joint_catalog', fake)
    monkeypatch.setattr(TJC, 'write_joint_catalog', lambda *a, **k: ['x'])
    TJC.main(['--version-tag', 't'])
    assert seen['one_frame_ghosts'] is False
    TJC.main(['--version-tag', 't', '--one-frame-ghosts'])
    assert seen['one_frame_ghosts'] is True
