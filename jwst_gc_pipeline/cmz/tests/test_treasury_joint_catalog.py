"""Tests for the 10678 all-tile JOINT catalog builder (synthetic, fast)."""
import os

import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.table import Table

from jwst_gc_pipeline.cmz import treasury_joint_catalog as TJC

SUFFIX = TJC.qualcuts_suffix()


def _write_tile(path, ra, dec, f212=None, f480=None, ef212=None,
                roll_corrected=None, gctag='2026-09-24_PR959',
                rollctab=None, rollcver=None, rollcutg=None, rollcupv=None):
    n = len(ra)
    t = Table()
    t['skycoord_ref'] = SkyCoord(ra=np.asarray(ra) * u.deg,
                                 dec=np.asarray(dec) * u.deg)
    t['flux_jy_f212n'] = np.asarray(f212 if f212 is not None else [1.0] * n,
                                    dtype=float)
    t['flux_jy_f480m'] = np.asarray(f480 if f480 is not None else [1.0] * n,
                                    dtype=float)
    t['eflux_jy_f212n'] = np.asarray(ef212 if ef212 is not None else [0.1] * n,
                                     dtype=float)
    # the per-band columns every real m7/m8 tile carries (the halo-ring flag
    # reads them): raw-unit flux, the band's own position, the satstar marker
    for band in ('f212n', 'f480m'):
        t[f'flux_{band}'] = np.asarray(t[f'flux_jy_{band}'])
        t[f'skycoord_{band}'] = t['skycoord_ref']
        t[f'replaced_saturated_{band}'] = np.zeros(n, dtype=bool)
    t['some_other_col'] = np.arange(n)
    t.meta['GCTAG'] = gctag
    if roll_corrected is not None:
        t.meta['ROLLCCAT'] = bool(roll_corrected)
    if rollctab is not None:
        t.meta['ROLLCTAB'] = rollctab
    if rollcver is not None:
        t.meta['ROLLCVER'] = rollcver
    if rollcutg is not None:
        t.meta['ROLLCUTG'] = rollcutg
    if rollcupv is not None:
        t.meta['ROLLCUPV'] = rollcupv
    t.write(path, overwrite=True)


def _grid_tile_coords(ra0, dec0, nx=6, ny=6, step_arcsec=5.0):
    step_deg = step_arcsec / 3600.0
    ra, dec = np.meshgrid(ra0 + np.arange(nx) * step_deg,
                          dec0 + np.arange(ny) * step_deg)
    return ra.ravel(), dec.ravel()


# ---------------------------------------------------------------------------
# discovery / schema helpers
# ---------------------------------------------------------------------------
def test_discover_tile_paths(tmp_path):
    for o in ('040', '041', '099'):
        _write_tile(tmp_path / f'basic_merged_m7_o{o}{SUFFIX}.fits',
                   *_grid_tile_coords(266.3 + int(o) * 0.001, -29.1))
    paths = TJC.discover_tile_paths(str(tmp_path))
    assert set(paths) == {'040', '041', '099'}
    sub = TJC.discover_tile_paths(str(tmp_path), obsids=['040', '041'])
    assert set(sub) == {'040', '041'}


def test_discover_tile_paths_empty_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        TJC.discover_tile_paths(str(tmp_path))


def test_discover_tile_paths_excludes_module_subset_siblings(tmp_path):
    # Real layout: each obsid has THREE '...<suffix>.fits' files --
    # 'basic_merged_...' (both modules) plus 'basic_nrca_...'/'basic_nrcb_...'
    # (single-module SUBSETS of the SAME pointing, not separate pointings).
    # A naive glob matches all three per obsid and, keyed by obsid, silently
    # keeps whichever sorts last ('nrcb' > 'nrca' > 'merged'), so the smoke
    # test against real 10678 data read back a single-module partial catalog
    # (35631 rows) instead of the full pointing (62933 rows) for o040.
    ra, dec = _grid_tile_coords(266.30, -29.10, nx=6, ny=6)
    for stem in ('basic_merged_indivexp_photometry_tables_merged_resbgsub_m7',
                'basic_nrca_indivexp_photometry_tables_merged_resbgsub_m7',
                'basic_nrcb_indivexp_photometry_tables_merged_resbgsub_m7'):
        _write_tile(tmp_path / f'{stem}_o040{SUFFIX}.fits', ra, dec)
    paths = TJC.discover_tile_paths(str(tmp_path))
    assert set(paths) == {'040'}   # one pointing, not double/triple-counted
    assert os.path.basename(paths['040']).startswith('basic_merged_')


def test_discover_tile_paths_module_subset_alone_is_invisible(tmp_path):
    # If ONLY the module-subset files exist for an obsid (no 'basic_merged_'
    # sibling), that obsid must not appear at all -- it is not a usable
    # pointing for this module, not a fallback to a partial catalog.
    ra, dec = _grid_tile_coords(266.30, -29.10, nx=6, ny=6)
    _write_tile(
        tmp_path / f'basic_nrca_indivexp_photometry_tables_merged_resbgsub_m7_o099{SUFFIX}.fits',
        ra, dec)
    with pytest.raises(FileNotFoundError):
        TJC.discover_tile_paths(str(tmp_path))


def test_discover_bands():
    assert TJC.discover_bands(
        ['flux_jy_f212n', 'flux_jy_f480m', 'eflux_jy_f212n', 'qfit']
    ) == ['f212n', 'f480m']
    with pytest.raises(KeyError):
        TJC.discover_bands(['qfit', 'ra', 'dec'])


def test_header_roll_corrected(tmp_path):
    p_raw = tmp_path / 'a.fits'
    p_rolled = tmp_path / 'b.fits'
    _write_tile(p_raw, *_grid_tile_coords(266.3, -29.1))
    _write_tile(p_rolled, *_grid_tile_coords(266.4, -29.1), roll_corrected=True)
    assert TJC._header_roll_corrected(str(p_raw)) is False
    assert TJC._header_roll_corrected(str(p_rolled)) is True


def test_header_roll_table_provenance(tmp_path):
    p_stamped = tmp_path / 'a.fits'
    p_bare = tmp_path / 'b.fits'
    _write_tile(p_stamped, *_grid_tile_coords(266.3, -29.1),
               roll_corrected=True, rollctab='sha1:1721e98c8599',
               rollcver='2026-09-29_PR1004-3-g0e21107b')
    _write_tile(p_bare, *_grid_tile_coords(266.4, -29.1))
    assert TJC._header_roll_table_provenance(str(p_stamped)) == (
        'sha1:1721e98c8599', '2026-09-29_PR1004-3-g0e21107b')
    assert TJC._header_roll_table_provenance(str(p_bare)) == (None, None)


def test_header_roll_upstream_provenance(tmp_path):
    p_stamped = tmp_path / 'a.fits'
    p_bare = tmp_path / 'b.fits'
    _write_tile(p_stamped, *_grid_tile_coords(266.3, -29.1),
               roll_corrected=True, rollcutg='2026-11-03_PR1266', rollcupv='921d1ef9')
    _write_tile(p_bare, *_grid_tile_coords(266.4, -29.1), roll_corrected=True)
    assert TJC._header_roll_upstream_provenance(str(p_stamped)) == (
        '2026-11-03_PR1266', '921d1ef9')
    assert TJC._header_roll_upstream_provenance(str(p_bare)) == (None, None)
    # either card alone is enough
    p_tag = tmp_path / 'c.fits'
    p_ver = tmp_path / 'd.fits'
    _write_tile(p_tag, *_grid_tile_coords(266.5, -29.1), roll_corrected=True,
               rollcutg='2026-11-03_PR1266')
    _write_tile(p_ver, *_grid_tile_coords(266.6, -29.1), roll_corrected=True,
               rollcupv='921d1ef9')
    assert TJC._header_roll_upstream_provenance(str(p_tag)) == ('2026-11-03_PR1266', None)
    assert TJC._header_roll_upstream_provenance(str(p_ver)) == (None, '921d1ef9')


def test_assert_no_mixed_roll_correction_raises():
    with pytest.raises(TJC.MixedRollCorrectionError):
        TJC.assert_no_mixed_roll_correction({'040': True, '041': False})
    TJC.assert_no_mixed_roll_correction({'040': True, '041': True})  # no raise
    TJC.assert_no_mixed_roll_correction({'040': False, '041': False})  # no raise


# ---------------------------------------------------------------------------
# edge distance
# ---------------------------------------------------------------------------
def test_edge_distance_interior_beats_corner():
    ra = np.array([0.0, 0.0, 0.002, 0.002, 0.001])
    dec = np.array([0.0, 0.002, 0.0, 0.002, 0.001])
    d = TJC.edge_distance_arcsec(ra, dec)
    assert d[-1] > d[0]          # the interior point beats a corner
    assert d[-1] > 0


def test_edge_distance_degenerate_collinear_falls_back():
    ra = np.array([0.0, 0.001, 0.002, 0.003])
    dec = np.array([0.0, 0.0, 0.0, 0.0])
    d = TJC.edge_distance_arcsec(ra, dec)   # must not raise
    assert len(d) == 4


# ---------------------------------------------------------------------------
# dedup winner rule (via dedup_match_table, on a synthetic match table)
# ---------------------------------------------------------------------------
def _match_table(ra, dec, obsid, n_bands, edge_dist, f212_err):
    t = Table()
    n = len(ra)
    t['ra'] = np.asarray(ra, float)
    t['dec'] = np.asarray(dec, float)
    t['obsid'] = np.asarray(obsid, dtype=object)
    t['n_bands'] = np.asarray(n_bands, dtype=int)
    t['edge_dist'] = np.asarray(edge_dist, dtype=float)
    t['f212_err'] = np.asarray(f212_err, dtype=float)
    t['tile_row'] = np.arange(n, dtype=np.int64)
    return t


def test_winner_rule_most_bands_wins():
    mt = _match_table(
        ra=[266.5, 266.50001], dec=[-29.0, -29.0], obsid=['040', '041'],
        n_bands=[1, 2], edge_dist=[10.0, 10.0], f212_err=[0.01, 0.01])
    keep, also_in = TJC.dedup_match_table(mt, dedup_radius_arcsec=0.2)
    assert list(keep) == [False, True]
    assert also_in[1] == '040'


def test_winner_rule_edge_distance_breaks_band_tie():
    mt = _match_table(
        ra=[266.5, 266.50001], dec=[-29.0, -29.0], obsid=['040', '041'],
        n_bands=[2, 2], edge_dist=[3.0, 30.0], f212_err=[0.01, 0.01])
    keep, also_in = TJC.dedup_match_table(mt, dedup_radius_arcsec=0.2)
    assert list(keep) == [False, True]   # row 1: larger edge distance wins


def test_winner_rule_f212_err_breaks_band_and_edge_tie():
    mt = _match_table(
        ra=[266.5, 266.50001], dec=[-29.0, -29.0], obsid=['040', '041'],
        n_bands=[2, 2], edge_dist=[10.0, 10.0], f212_err=[0.05, 0.01])
    keep, also_in = TJC.dedup_match_table(mt, dedup_radius_arcsec=0.2)
    assert list(keep) == [False, True]   # row 1: lower F212N flux err wins


def test_winner_rule_row_index_final_tiebreak():
    mt = _match_table(
        ra=[266.5, 266.50001], dec=[-29.0, -29.0], obsid=['040', '041'],
        n_bands=[2, 2], edge_dist=[10.0, 10.0], f212_err=[0.01, 0.01])
    keep, also_in = TJC.dedup_match_table(mt, dedup_radius_arcsec=0.2)
    assert list(keep) == [True, False]   # all tied -> lowest row index wins


def test_within_tile_pairs_never_merge():
    mt = _match_table(
        ra=[266.5, 266.50001], dec=[-29.0, -29.0], obsid=['040', '040'],
        n_bands=[2, 1], edge_dist=[10.0, 1.0], f212_err=[0.01, 0.05])
    keep, also_in = TJC.dedup_match_table(mt, dedup_radius_arcsec=0.2)
    assert list(keep) == [True, True]
    assert list(also_in) == ['', '']


def test_default_radius_keeps_two_stars_resolved_in_both_tiles():
    """Stars 0.1" apart, both measured in tiles 040 and 041 (positions 10 mas
    different): two rows, each with the other tile in also_in_tiles."""
    d = 0.1 / 3600 / np.cos(np.radians(-29.0))
    mt = _match_table(
        ra=[266.5, 266.5 + d, 266.5 + 0.1 * d, 266.5 + 1.1 * d], dec=[-29.0] * 4,
        obsid=['040', '040', '041', '041'],
        n_bands=[2] * 4, edge_dist=[30.0, 30.0, 3.0, 3.0], f212_err=[0.01] * 4)
    keep, also_in = TJC.dedup_match_table(mt)
    assert list(keep) == [True, True, False, False]
    assert list(also_in) == ['041', '041', '', '']


# ---------------------------------------------------------------------------
# overlap gate refusal (mocked measurement -- do not run the real estimator
# here, just the refuse/override wiring)
# ---------------------------------------------------------------------------
def test_overlap_gate_refuses_on_bad_pair(monkeypatch):
    def fake_pairwise(groups, tol_mas, context=''):
        return [dict(a='040', b='041', overlap=True, off_mas=55.0, ok=False)]
    monkeypatch.setattr(TJC, 'pairwise_overlap_offsets', fake_pairwise)
    mt = Table()
    mt['ra'] = [266.5, 266.6]
    mt['dec'] = [-29.0, -29.0]
    mt['obsid'] = np.array(['040', '041'], dtype=object)
    with pytest.raises(TJC.OverlapGateError, match='040'):
        TJC.run_overlap_gate(mt, tol_mas=30.0)


def test_overlap_gate_override_with_reason_does_not_raise(monkeypatch):
    def fake_pairwise(groups, tol_mas, context=''):
        return [dict(a='040', b='041', overlap=True, off_mas=55.0, ok=False)]
    monkeypatch.setattr(TJC, 'pairwise_overlap_offsets', fake_pairwise)
    mt = Table()
    mt['ra'] = [266.5, 266.6]
    mt['dec'] = [-29.0, -29.0]
    mt['obsid'] = np.array(['040', '041'], dtype=object)
    results = TJC.run_overlap_gate(
        mt, tol_mas=30.0,
        allow_overlap_fail_reason='known MIRI parallel, tracked in #956')
    assert results[0]['off_mas'] == 55.0


def test_overlap_gate_passes_clean_pair(monkeypatch):
    def fake_pairwise(groups, tol_mas, context=''):
        return [dict(a='040', b='041', overlap=True, off_mas=5.0, ok=True)]
    monkeypatch.setattr(TJC, 'pairwise_overlap_offsets', fake_pairwise)
    mt = Table()
    mt['ra'] = [266.5, 266.6]
    mt['dec'] = [-29.0, -29.0]
    mt['obsid'] = np.array(['040', '041'], dtype=object)
    results = TJC.run_overlap_gate(mt, tol_mas=30.0)
    assert results[0]['ok']


# ---------------------------------------------------------------------------
# output refusal
# ---------------------------------------------------------------------------
def test_refuses_forbidden_output_prefix():
    with pytest.raises(TJC.OutputRefusedError, match='937'):
        TJC._assert_output_allowed(
            TJC.FORBIDDEN_OUTPUT_PREFIX + 'gc-treasury/catalogs_joint',
            [TJC.FORBIDDEN_OUTPUT_PREFIX + 'x.fits'])


def test_refuses_to_overwrite_existing_output(tmp_path):
    existing = tmp_path / 'gctreasury10678_joint_nircam.fits'
    existing.write_text('placeholder')
    with pytest.raises(TJC.OutputRefusedError, match='overwrite'):
        TJC._assert_output_allowed(str(tmp_path), [str(existing)])


def test_write_joint_catalog_roundtrip(tmp_path):
    t = Table()
    t['ra'] = [266.5, 266.6]
    t['dec'] = [-29.0, -29.0]
    t['flux_jy_f212n'] = [1.0, 2.0]
    prov = dict(n_rows_total=2, n_tiles=1)
    out_dir = str(tmp_path / 'catalogs_joint')
    written = TJC.write_joint_catalog(t, prov, out_dir, 'smoketest',
                                      formats=('fits',))
    assert any(w.endswith('.fits') for w in written)
    assert any(w.endswith('.prov.json') for w in written)
    import json
    with open([w for w in written if w.endswith('.prov.json')][0]) as fh:
        back = json.load(fh)
    assert back['n_rows_total'] == 2
    # a second call to the SAME version-tag must refuse
    with pytest.raises(TJC.OutputRefusedError):
        TJC.write_joint_catalog(t, prov, out_dir, 'smoketest', formats=('fits',))


# ---------------------------------------------------------------------------
# end-to-end on tiny synthetic tiles (no real data; exercises the whole path
# except the real `measure_offset` astrometric gate, which is unit-tested in
# jwst_gc_pipeline/photometry/tests/ already -- here we just check the wiring
# by using tiles far enough apart that the gate's footprint-intersection step
# itself finds nothing to measure, i.e. gate passes trivially).
# ---------------------------------------------------------------------------
def test_build_joint_catalog_end_to_end_no_overlap(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=8, ny=8, step_arcsec=3.0)
    ra1, dec1 = _grid_tile_coords(266.50, -29.30, nx=8, ny=8, step_arcsec=3.0)
    _write_tile(in_dir / f'basic_merged_m7_o040{SUFFIX}.fits',
               ra0, dec0, f212=[1.0] * 64, f480=[1.0] * 64)
    _write_tile(in_dir / f'basic_merged_m7_o041{SUFFIX}.fits',
               ra1, dec1, f212=[1.0] * 64, f480=[1.0] * 64)
    table, prov = TJC.build_joint_catalog(str(in_dir))
    assert prov['n_tiles'] == 2
    assert len(table) == 128   # disjoint tiles -> nothing deduped
    assert prov['n_clusters'] == 0
    assert prov['roll_corrected'] is False
    assert 'joint_tile' in table.colnames
    assert 'also_in_tiles' in table.colnames


def test_build_joint_catalog_records_per_tile_roll_table_provenance(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=8, ny=8, step_arcsec=3.0)
    ra1, dec1 = _grid_tile_coords(266.50, -29.30, nx=8, ny=8, step_arcsec=3.0)
    _write_tile(in_dir / f'basic_merged_m7_o040{SUFFIX}.fits',
               ra0, dec0, roll_corrected=True, rollctab='sha1:1721e98c8599',
               rollcver='2026-09-29_PR1004-3-g0e21107b')
    _write_tile(in_dir / f'basic_merged_m7_o041{SUFFIX}.fits',
               ra1, dec1, roll_corrected=True, rollctab='sha1:d94358412b7b',
               rollcver='2026-10-02_PR1030')
    _, prov = TJC.build_joint_catalog(str(in_dir))
    assert prov['tiles']['040']['rollctab'] == 'sha1:1721e98c8599'
    assert prov['tiles']['040']['rollcver'] == '2026-09-29_PR1004-3-g0e21107b'
    assert prov['tiles']['041']['rollctab'] == 'sha1:d94358412b7b'
    assert prov['tiles']['041']['rollcver'] == '2026-10-02_PR1030'


def test_build_joint_catalog_records_upstream_tag_beside_gctag(tmp_path):
    """A rolled tile's GCTAG names the roll run; the producer's tag is in
    ROLLCUTG.  Both are recorded, and tile_pipeline_tag stays the GCTAG that
    stage_release compares against the m8 table (#1269)."""
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=8, ny=8, step_arcsec=3.0)
    ra1, dec1 = _grid_tile_coords(266.50, -29.30, nx=8, ny=8, step_arcsec=3.0)
    p0 = in_dir / f'basic_merged_m7_o040{SUFFIX}.fits'
    _write_tile(p0, ra0, dec0, roll_corrected=True,
               rollcutg='2026-11-03_PR1266', rollcupv='921d1ef9')
    _write_tile(in_dir / f'basic_merged_m7_o041{SUFFIX}.fits', ra1, dec1,
               roll_corrected=True)
    _, prov = TJC.build_joint_catalog(str(in_dir))
    # (the FITS write hook stamps the running tag over the fixture's gctag)
    assert prov['tiles']['040']['tile_pipeline_tag'] == TJC._tile_pipeline_tag(str(p0))
    assert prov['tiles']['040']['tile_pipeline_tag'] != '2026-11-03_PR1266'
    assert prov['tiles']['040']['rollcutg'] == '2026-11-03_PR1266'
    assert prov['tiles']['040']['rollcupv'] == '921d1ef9'
    assert prov['tiles']['041']['rollcutg'] is None
    assert prov['tiles']['041']['rollcupv'] is None


def test_build_joint_catalog_tiles_with_no_rollctab_record_none(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=4, ny=4, step_arcsec=3.0)
    _write_tile(in_dir / f'basic_merged_m7_o040{SUFFIX}.fits', ra0, dec0)
    _, prov = TJC.build_joint_catalog(str(in_dir))
    assert prov['tiles']['040']['rollctab'] is None
    assert prov['tiles']['040']['rollcver'] is None


def test_build_joint_catalog_refuses_mixed_roll_correction(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=4, ny=4, step_arcsec=3.0)
    ra1, dec1 = _grid_tile_coords(266.50, -29.30, nx=4, ny=4, step_arcsec=3.0)
    _write_tile(in_dir / f'basic_merged_m7_o040{SUFFIX}.fits',
               ra0, dec0, roll_corrected=False)
    _write_tile(in_dir / f'basic_merged_m7_o041{SUFFIX}.fits',
               ra1, dec1, roll_corrected=True)
    with pytest.raises(TJC.MixedRollCorrectionError):
        TJC.build_joint_catalog(str(in_dir))


def test_qualcuts_suffix_is_the_treasury_proposal():
    """The tile glob asks the per-field registry; for gc-treasury that is
    program 10678, the token every on-disk treasury table carries."""
    assert TJC.qualcuts_suffix().endswith('10678')


# ---------------------------------------------------------------------------
# tile_kind='m8_dedup' (#1283): every row of the m8_dedup tiles, cmd_default
# ahead of the band count in the winner rule
# ---------------------------------------------------------------------------
M8_STEM = 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_dedup'


def _write_m8_tile(path, ra, dec, cmd_default, n_indep, f480=None,
                   with_flag=True, **kwargs):
    """An m8_dedup-like tile: the _write_tile schema plus the flag and forced columns."""
    _write_tile(path, ra, dec, f480=f480, **kwargs)
    t = Table.read(path)
    if with_flag:
        t['cmd_default'] = np.asarray(cmd_default, dtype=bool)
    t['n_filt_independent'] = np.asarray(n_indep, dtype=np.int16)
    t['forced_snr_f480m'] = np.full(len(t), 50.0)
    t.write(path, overwrite=True)


def test_discover_m8_dedup_tiles_excludes_module_siblings_and_m7_subsets(tmp_path):
    ra, dec = _grid_tile_coords(266.30, -29.10)
    _write_m8_tile(tmp_path / f'{M8_STEM}_o040.fits', ra, dec, [True] * 36, [2] * 36)
    for mod in ('nrca', 'nrcb'):
        _write_m8_tile(tmp_path / f'{M8_STEM.replace("merged_i", mod + "_i", 1)}_o040.fits',
                       ra, dec, [True] * 36, [2] * 36)
    # an m7 oksep tile of another obsid is not an m8_dedup tile
    _write_tile(tmp_path / f'basic_merged_m7_o041{SUFFIX}.fits', ra, dec)
    paths = TJC.discover_tile_paths(str(tmp_path), tile_kind='m8_dedup')
    assert set(paths) == {'040'}
    assert os.path.basename(paths['040']).startswith('basic_merged_')
    # the default kind still finds only the m7 oksep tile
    assert set(TJC.discover_tile_paths(str(tmp_path))) == {'041'}


def test_unknown_tile_kind_is_refused(tmp_path):
    with pytest.raises(ValueError, match='tile_kind'):
        TJC.discover_tile_paths(str(tmp_path), tile_kind='m8')


def test_m8_dedup_tile_without_cmd_default_is_refused(tmp_path):
    ra, dec = _grid_tile_coords(266.30, -29.10)
    p = tmp_path / f'{M8_STEM}_o040.fits'
    _write_m8_tile(p, ra, dec, [True] * 36, [2] * 36, with_flag=False)
    with pytest.raises(KeyError, match='add_cmd_default_flag'):
        TJC._load_match_rows(str(p), '040', ['f212n', 'f480m'], 'm8_dedup')


def test_m7_match_rows_do_not_read_the_flag(tmp_path):
    ra, dec = _grid_tile_coords(266.30, -29.10)
    p = tmp_path / f'basic_merged_m7_o040{SUFFIX}.fits'
    _write_tile(p, ra, dec)
    rows = TJC._load_match_rows(str(p), '040', ['f212n', 'f480m'])
    assert 'cmd_default' not in rows


def test_winner_rule_prefers_cmd_default_over_more_bands():
    mt = _match_table(
        ra=[266.5, 266.50001], dec=[-29.0, -29.0], obsid=['040', '041'],
        n_bands=[2, 2], edge_dist=[30.0, 3.0], f212_err=[0.01, 0.05])
    mt['cmd_default'] = [False, True]
    mt['n_indep'] = [2.0, 2.0]
    keep, also_in = TJC.dedup_match_table(mt, dedup_radius_arcsec=0.2)
    # row 0 would win on edge distance and error; the flag decides first
    assert list(keep) == [False, True]


def test_winner_rule_prefers_independent_detections_when_flags_tie():
    mt = _match_table(
        ra=[266.5, 266.50001], dec=[-29.0, -29.0], obsid=['040', '041'],
        n_bands=[2, 2], edge_dist=[30.0, 3.0], f212_err=[0.01, 0.05])
    mt['cmd_default'] = [False, False]
    mt['n_indep'] = [1.0, 2.0]
    keep, _ = TJC.dedup_match_table(mt, dedup_radius_arcsec=0.2)
    assert list(keep) == [False, True]


def test_build_joint_catalog_m8_dedup_keeps_forced_rows_and_records_kind(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=8, ny=8, step_arcsec=3.0)
    ra1, dec1 = _grid_tile_coords(266.50, -29.30, nx=8, ny=8, step_arcsec=3.0)
    flag0 = np.arange(64) % 2 == 0          # half the rows fail cmd_default
    _write_m8_tile(in_dir / f'{M8_STEM}_o040.fits', ra0, dec0, flag0,
                   np.where(flag0, 2, 1))
    _write_m8_tile(in_dir / f'{M8_STEM}_o041.fits', ra1, dec1, [True] * 64, [2] * 64)
    table, prov = TJC.build_joint_catalog(str(in_dir), tile_kind='m8_dedup')
    assert len(table) == 128                # the flagged-out rows stay
    assert int(np.sum(table['cmd_default'])) == 32 + 64
    assert 'forced_snr_f480m' in table.colnames
    assert prov['tile_kind'] == 'm8_dedup'
    assert prov['winner_rule'][:2] == ['cmd_default', 'n_filt_independent']
    assert prov['dedup_radius_arcsec'] == 0.06
    assert prov['dedup_cluster_rule'].startswith('at most one row per tile')
    assert table.meta['CMZTKIND'] == 'm8_dedup'


def test_build_joint_catalog_default_kind_is_unchanged(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=8, ny=8, step_arcsec=3.0)
    _write_tile(in_dir / f'basic_merged_m7_o040{SUFFIX}.fits', ra0, dec0)
    table, prov = TJC.build_joint_catalog(str(in_dir))
    assert prov['tile_kind'] == 'm7_oksep'
    assert prov['winner_rule'] == ['most_finite_bands',
                                   'largest_edge_distance_arcsec',
                                   'lowest_f212n_flux_err_jy',
                                   'lowest_row_index']
    assert 'CMZTKIND' not in table.meta


# ---------------------------------------------------------------------------
# saturated-neighbour flag (m8_dedup): forced rows within 1" of a saturated source
# ---------------------------------------------------------------------------
ARCSEC = 1.0 / 3600.0


def test_saturated_neighbour_sep_excludes_self_and_respects_the_cap():
    # row 0 is saturated; rows 1, 2 sit 0.5" and 2" north of it; row 3 is 30" away
    ra = np.full(4, 266.30)
    dec = -29.10 + np.array([0.0, 0.5, 2.0, 30.0]) * ARCSEC
    sat = np.array([True, False, False, False])
    sep = TJC.saturated_neighbour_sep_arcsec(ra, dec, sat, max_sep_arcsec=5.0)
    assert np.isnan(sep[0])                      # never its own neighbour
    assert sep[1] == pytest.approx(0.5, abs=1e-3)
    assert sep[2] == pytest.approx(2.0, abs=1e-3)
    assert np.isnan(sep[3])                      # beyond the 5" cap


def test_saturated_neighbour_sep_two_saturated_sources_see_each_other():
    ra = np.full(3, 266.30)
    dec = -29.10 + np.array([0.0, 0.7, 40.0]) * ARCSEC
    sat = np.array([True, True, False])
    sep = TJC.saturated_neighbour_sep_arcsec(ra, dec, sat)
    assert sep[0] == pytest.approx(0.7, abs=1e-3)
    assert sep[1] == pytest.approx(0.7, abs=1e-3)


def test_saturated_neighbour_sep_without_saturated_sources_is_all_nan():
    sep = TJC.saturated_neighbour_sep_arcsec(
        [266.3, 266.3], [-29.1, -29.1 + ARCSEC], [False, False])
    assert np.isnan(sep).all()


def test_saturated_neighbour_sep_single_saturated_source():
    """k=1 branch: the lone saturated source is not its own neighbour (NaN);
    every other row sees it."""
    dec = -29.1 + np.array([0.0, 0.4, -1.5, 8.0]) * ARCSEC
    sep = TJC.saturated_neighbour_sep_arcsec(
        np.full(4, 266.3), dec, [True, False, False, False])
    assert np.isnan(sep[0])
    assert sep[1] == pytest.approx(0.4, abs=1e-3)
    assert sep[2] == pytest.approx(1.5, abs=1e-3)
    assert np.isnan(sep[3])          # 8" > the 5" cap


def test_saturated_neighbour_sep_cap_excludes_farther_sources():
    dec = -29.1 + np.array([0.0, 4.9, 5.1]) * ARCSEC
    sep = TJC.saturated_neighbour_sep_arcsec(
        np.full(3, 266.3), dec, [True, False, False], max_sep_arcsec=5.0)
    assert sep[1] == pytest.approx(4.9, abs=1e-3)
    assert np.isnan(sep[2])


def test_saturated_neighbour_sep_across_ra_zero():
    """A tile straddling RA = 0/360 must still pair neighbours; an unwrapped
    RA offset of ~360 deg would push every separation past the cap."""
    cosd = np.cos(np.deg2rad(-29.1))
    # 0.6" apart in RA, one on each side of RA = 0
    ra = np.array([0.0 + 0.3 * ARCSEC / cosd, 360.0 - 0.3 * ARCSEC / cosd])
    sep = TJC.saturated_neighbour_sep_arcsec(
        ra, np.full(2, -29.1), [True, False])
    assert sep[1] == pytest.approx(0.6, abs=1e-3)


def _write_satnbr_tile(path, bands=('f480m',), with_sat_cols=True):
    """One tile: S saturated; A forced 0.5" away; B forced 2" away; C NOT forced 0.5" away
    (on the other side); D forced, isolated."""
    dec = -29.10 + np.array([0.0, 0.5, 2.0, -0.5, 60.0]) * ARCSEC
    ra = np.full(5, 266.30)
    _write_m8_tile(path, ra, dec, [True] * 5, [2] * 5)
    t = Table.read(path)
    forced = np.array([False, True, True, False, True])
    saturated = np.array([True, False, False, False, False])
    for band in bands:
        t[f'forced_filled_{band}'] = forced
        if with_sat_cols:
            t[f'is_saturated_{band}'] = saturated
            t[f'replaced_saturated_{band}'] = np.zeros(5, dtype=bool)
    t.write(path, overwrite=True)


def test_forced_satnbr_columns_flag_only_forced_rows_within_radius(tmp_path):
    p = tmp_path / f'{M8_STEM}_o040.fits'
    _write_satnbr_tile(p)
    cols = TJC.forced_satnbr_columns(Table.read(p), ['f212n', 'f480m'])
    # f212n has no forced_filled column -> no columns for it
    assert set(cols) == {'satnbr_sep_f480m', 'forced_satnbr_f480m'}
    assert list(cols['forced_satnbr_f480m']) == [False, True, False, False, False]
    assert cols['satnbr_sep_f480m'][3] == pytest.approx(0.5, abs=1e-2)  # not forced: sep kept, no flag
    assert np.isnan(cols['satnbr_sep_f480m'][4])                        # isolated -> NaN
    assert cols['satnbr_sep_f480m'].dtype == np.float32


def test_forced_satnbr_columns_refuse_a_table_missing_the_saturation_columns(tmp_path):
    p = tmp_path / f'{M8_STEM}_o040.fits'
    _write_satnbr_tile(p, with_sat_cols=False)
    with pytest.raises(KeyError, match='is_saturated_f480m'):
        TJC.forced_satnbr_columns(Table.read(p), ['f480m'])


def test_build_joint_catalog_m8_dedup_carries_satnbr_columns_and_provenance(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    _write_satnbr_tile(in_dir / f'{M8_STEM}_o040.fits')
    table, prov = TJC.build_joint_catalog(str(in_dir), tile_kind='m8_dedup')
    assert 'forced_satnbr_f480m' in table.colnames and 'satnbr_sep_f480m' in table.colnames
    assert int(np.sum(table['forced_satnbr_f480m'])) == 1
    assert prov['forced_satnbr']['n_flagged'] == {'f480m': 1}
    assert prov['forced_satnbr']['radius_arcsec'] == TJC.SATNBR_RADIUS_ARCSEC
    assert table.meta['CMZSATNR'] == TJC.SATNBR_RADIUS_ARCSEC
    # fluxes are untouched: a flag, not a demotion
    assert np.all(np.asarray(table['flux_jy_f480m']) == 1.0)


def test_build_joint_catalog_default_kind_has_no_satnbr_columns(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=8, ny=8, step_arcsec=3.0)
    _write_tile(in_dir / f'basic_merged_m7_o040{SUFFIX}.fits', ra0, dec0)
    table, prov = TJC.build_joint_catalog(str(in_dir))
    assert not [c for c in table.colnames if 'satnbr' in c]
    assert prov['forced_satnbr']['bands'] == []


# ---------------------------------------------------------------------------
# halo-ring flag: rows on a replaced saturated star's first diffraction ring
# ---------------------------------------------------------------------------
RA0, DEC0 = 266.30, -29.10
FW = 0.1   # arcsec; a round FWHM for the geometry tests
DELTA = 1e-3   # FWHM units, either side of an edge


def _north(sep_fwhm, fwhm=FW):
    """(ra, dec) ``sep_fwhm`` FWHM due north of (RA0, DEC0): the great-circle
    separation is exactly the declination offset."""
    return RA0, DEC0 + sep_fwhm * fwhm * ARCSEC


def _east(sep_fwhm, fwhm=FW):
    return RA0 + sep_fwhm * fwhm * ARCSEC / np.cos(np.deg2rad(DEC0)), DEC0


def _flags(positions, flux, star, candidate=None, fwhm=FW, **kw):
    ra = np.array([p[0] for p in positions])
    dec = np.array([p[1] for p in positions])
    if candidate is None:
        candidate = np.ones(len(ra), dtype=bool)
    return TJC.halo_ring_flags(ra, dec, np.asarray(flux, dtype=float),
                               np.asarray(star, dtype=bool),
                               np.asarray(candidate, dtype=bool), fwhm, **kw)


def test_halo_ring_radial_edges():
    """r_lo is inclusive, r_hi exclusive: just inside each edge is flagged,
    just outside is not."""
    lo, hi = TJC.HALO_RING_R_LO_FWHM, TJC.HALO_RING_R_HI_FWHM
    pos = [(RA0, DEC0), _north(lo - DELTA), _north(lo + DELTA),
           _north(hi - DELTA), _north(hi + DELTA), _north(1.0), _north(2.2)]
    flux = [1e4] + [1.0] * 6                      # dm = 10 mag
    got = _flags(pos, flux, [True] + [False] * 6)
    assert list(got) == [False, False, True, True, False, False, False]


def test_halo_ring_contrast_edge_is_inclusive():
    """m_row - m_star >= dm_min: a ratio of exactly 0.1 is dm = 2.5 exactly."""
    pos = [(RA0, DEC0), _north(1.6), _east(1.6)]
    flux = [10.0, 1.0, 1.0]
    star = [True, False, False]
    assert list(_flags(pos, flux, star, dm_min=2.5)) == [False, True, True]
    assert not np.any(_flags(pos, flux, star, dm_min=2.5 + 1e-9))


def test_halo_ring_contrast_threshold_at_the_default():
    dm = TJC.HALO_RING_DM_MIN
    pos = [(RA0, DEC0), _north(1.6), _east(1.6)]
    flux = [1.0, 10 ** (-0.4 * (dm + DELTA)), 10 ** (-0.4 * (dm - DELTA))]
    assert list(_flags(pos, flux, [True, False, False])) == [False, True, False]


def test_halo_ring_defaults_are_the_preregistered_rule():
    assert (TJC.HALO_RING_R_LO_FWHM, TJC.HALO_RING_R_HI_FWHM,
            TJC.HALO_RING_DM_MIN) == (1.4, 1.8, 3.0)
    assert TJC.HALO_RING_BANDS == ('f212n', 'f480m')


def test_halo_ring_without_a_star_flags_nothing():
    pos = [(RA0, DEC0), _north(1.6)]
    got = _flags(pos, [1e4, 1.0], [False, False])
    assert got.dtype == bool and not got.any()


def test_halo_ring_nan_and_nonpositive_flux_and_nan_position():
    pos = [(RA0, DEC0), _north(1.6), _east(1.6), _north(-1.6), (np.nan, np.nan)]
    flux = [1e4, np.nan, 0.0, -1.0, 1.0]
    assert not _flags(pos, flux, [True] + [False] * 4).any()


def test_halo_ring_star_without_a_finite_flux_is_not_a_centre():
    pos = [(RA0, DEC0), _north(1.6)]
    assert not _flags(pos, [np.nan, 1.0], [True, False]).any()


def test_halo_ring_a_star_is_never_flagged_and_non_candidates_are_skipped():
    """A faint replaced star on a bright one's ring stays unflagged (stars are
    centres only), and a row outside ``candidate`` (forced) is never flagged."""
    pos = [(RA0, DEC0), _north(1.6), _east(1.6)]
    got = _flags(pos, [1e4, 1.0, 1.0], [True, True, False],
                 candidate=[True, True, False])
    assert not got.any()


def test_halo_ring_any_of_several_stars():
    """Row 2 is 8.4 FWHM from star 0 but on star 1's ring (1.6 FWHM, dm 5)."""
    pos = [(RA0, DEC0), _east(10.0), _east(10.0 - 1.6)]
    got = _flags(pos, [10.0, 100.0, 1.0], [True, True, False])
    assert list(got) == [False, False, True]


def _halo_table(rows, bands=('f212n', 'f480m'), flat_coords=False, float_flags=False):
    """``rows``: list of dicts {band: (sep_east_fwhm, flux, replaced, forced)};
    a band missing from a row's dict is a NaN value for it."""
    t = Table()
    n = len(rows)
    ra = np.full(n, RA0)
    dec = np.full(n, DEC0)
    t['skycoord_ref'] = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
    for band in bands:
        fwhm = {'f212n': 0.072, 'f480m': 0.162}[band]
        bra = np.full(n, np.nan)
        bdec = np.full(n, np.nan)
        flux = np.full(n, np.nan)
        rep = np.zeros(n, dtype=bool)
        forced = np.zeros(n, dtype=bool)
        for i, r in enumerate(rows):
            if band in r:
                sep, f, rp, fo = r[band]
                bra[i], bdec[i] = _east(sep, fwhm)
                flux[i], rep[i], forced[i] = f, rp, fo
        if flat_coords:
            t[f'skycoord_{band}.ra'] = bra
            t[f'skycoord_{band}.dec'] = bdec
        else:
            t[f'skycoord_{band}'] = SkyCoord(ra=bra * u.deg, dec=bdec * u.deg)
        t[f'flux_{band}'] = flux
        t[f'flux_jy_{band}'] = flux
        if float_flags:
            t[f'replaced_saturated_{band}'] = np.where(rep, 1.0, np.nan)
        else:
            t[f'replaced_saturated_{band}'] = rep
        t[f'forced_filled_{band}'] = forced
    return t


HALO_FWHM = {'f212n': 0.072, 'f480m': 0.162}


def test_halo_ring_columns_same_band_only():
    """Row 1 is on the F480M star's ring in F480M and has no F212N value: it is
    flagged in F480M only.  Row 2 is on the ring in F212N terms, but the star
    is replaced in F480M only, so nothing flags it in F212N."""
    rows = [
        {'f212n': (0.0, 1e4, False, False), 'f480m': (0.0, 1e4, True, False)},
        {'f480m': (1.6, 1.0, False, False)},
        {'f212n': (1.6, 1.0, False, False), 'f480m': (5.0, 1.0, False, False)},
    ]
    cols, counts = TJC.halo_ring_columns(_halo_table(rows), ['f212n', 'f480m'], HALO_FWHM)
    assert list(cols['halo_ring_f480m']) == [False, True, False]
    assert list(cols['halo_ring_f212n']) == [False, False, False]
    assert counts == {'f212n': 0, 'f480m': 1}


def test_halo_ring_columns_skip_forced_values():
    rows = [{'f480m': (0.0, 1e4, True, False)},
            {'f480m': (1.6, 1.0, False, True)},     # forced: never flagged
            {'f480m': (-1.6, 1.0, False, False)}]   # independent: flagged
    cols, _ = TJC.halo_ring_columns(_halo_table(rows, bands=('f480m',)),
                                    ['f480m'], HALO_FWHM)
    assert list(cols['halo_ring_f480m']) == [False, False, True]


def test_halo_ring_columns_read_flat_coordinates_and_float_flags():
    rows = [{'f212n': (0.0, 1e4, True, False)}, {'f212n': (1.6, 1.0, False, False)},
            {'f212n': (-1.6, 1.0, False, False)}]
    t = _halo_table(rows, bands=('f212n',), flat_coords=True, float_flags=True)
    cols, _ = TJC.halo_ring_columns(t, ['f212n'], HALO_FWHM)
    # NaN in a float-typed replaced_saturated is "not a star", not True
    assert list(cols['halo_ring_f212n']) == [False, True, True]


def test_halo_ring_columns_band_absent_from_tile_is_all_false():
    rows = [{'f212n': (0.0, 1e4, True, False)}, {'f212n': (1.6, 1.0, False, False)}]
    cols, counts = TJC.halo_ring_columns(_halo_table(rows, bands=('f212n',)),
                                         ['f212n', 'f480m'], HALO_FWHM)
    assert list(cols['halo_ring_f480m']) == [False, False]
    assert counts['f480m'] is None and counts['f212n'] == 1


def test_halo_ring_columns_only_for_validated_bands():
    rows = [{'f212n': (0.0, 1e4, True, False)}]
    cols, counts = TJC.halo_ring_columns(_halo_table(rows, bands=('f212n',)),
                                         ['f212n', 'f405n'], HALO_FWHM)
    assert set(cols) == {'halo_ring_f212n'} and set(counts) == {'f212n'}


@pytest.mark.parametrize('drop', ['replaced_saturated_f480m', 'flux_f480m',
                                  'skycoord_f480m'])
def test_halo_ring_columns_refuse_an_incomplete_band(drop):
    rows = [{'f480m': (0.0, 1e4, True, False)}, {'f480m': (1.6, 1.0, False, False)}]
    t = _halo_table(rows, bands=('f480m',))
    t.remove_column(drop)
    with pytest.raises(KeyError, match=drop):
        TJC.halo_ring_columns(t, ['f480m'], HALO_FWHM)


def test_halo_ring_fwhm_comes_from_the_table(tmp_path):
    fwhm, path = TJC.halo_ring_fwhm(['f212n', 'f480m'], basepath=str(tmp_path))
    assert fwhm == {'f212n': 0.072, 'f480m': 0.162}
    assert path.endswith('fwhm_table.ecsv')


def test_halo_ring_fwhm_field_table_overrides_the_packaged_one(tmp_path):
    from jwst_gc_pipeline.reduction.fwhm import PACKAGED
    tbl = Table.read(str(PACKAGED))
    tbl['PSF FWHM (arcsec)'][np.asarray(tbl['Filter']) == 'F480M'] = 0.2
    (tmp_path / 'reduction').mkdir()
    tbl.write(str(tmp_path / 'reduction' / 'fwhm_table.ecsv'))
    fwhm, path = TJC.halo_ring_fwhm(['f480m'], basepath=str(tmp_path))
    assert fwhm == {'f480m': 0.2}
    assert path == str(tmp_path / 'reduction' / 'fwhm_table.ecsv')


def test_halo_ring_fwhm_missing_band_raises(monkeypatch, tmp_path):
    from jwst_gc_pipeline.photometry import merge_catalogs as MC
    monkeypatch.setattr(MC, '_band_fwhm_arcsec', lambda band, basepath=None: None)
    with pytest.raises(KeyError, match='f212n'):
        TJC.halo_ring_fwhm(['f212n'], basepath=str(tmp_path))


@pytest.mark.parametrize('bad', ['forced', 'nan', 'star', 'noflux'])
def test_check_halo_ring_rows_refuses_a_flag_on_an_undescribable_value(bad):
    t = Table()
    t['halo_ring_f480m'] = [True, False]
    t['flux_f480m'] = [1.0, 1.0]
    t['forced_filled_f480m'] = [False, False]
    t['replaced_saturated_f480m'] = [False, False]
    TJC.check_halo_ring_rows(t, ['f480m'])          # consistent: no raise
    if bad == 'forced':
        t['forced_filled_f480m'][0] = True
    elif bad == 'nan':
        t['flux_f480m'][0] = np.nan
    elif bad == 'star':
        t['replaced_saturated_f480m'][0] = True
    else:
        t.remove_column('flux_f480m')
    with pytest.raises(TJC.HaloRingConsistencyError, match='f480m'):
        TJC.check_halo_ring_rows(t, ['f480m'])


def _write_halo_m8_tile(path, ra, dec, flux480, rep480, forced480, cmd_default):
    n = len(ra)
    _write_m8_tile(path, ra, dec, cmd_default, [2] * n,
                   f480=np.where(np.isfinite(flux480), flux480, np.nan))
    t = Table.read(path)
    t['flux_f480m'] = np.asarray(flux480, dtype=float)
    t['replaced_saturated_f480m'] = np.asarray(rep480, dtype=bool)
    t['is_saturated_f480m'] = np.asarray(rep480, dtype=bool)
    t['forced_filled_f480m'] = np.asarray(forced480, dtype=bool)
    t.write(path, overwrite=True)


def _ring_offsets(sep_fwhm, fwhm=0.162):
    """(dra, ddec) in deg for sep_fwhm FWHM north, south and east."""
    s = sep_fwhm * fwhm * ARCSEC
    c = np.cos(np.deg2rad(DEC0))
    return [(0.0, s), (0.0, -s), (s / c, 0.0)]


def test_build_joint_catalog_halo_ring_columns_provenance_and_cards(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra, dec = _grid_tile_coords(RA0, DEC0, nx=4, ny=4, step_arcsec=3.0)
    sx, sy = RA0 + 4.5 * ARCSEC / np.cos(np.deg2rad(DEC0)), DEC0 + 4.5 * ARCSEC
    ring = _ring_offsets(1.6)
    ra = np.concatenate([ra, [sx], [sx + d[0] for d in ring]])
    dec = np.concatenate([dec, [sy], [sy + d[1] for d in ring]])
    n = len(ra)
    flux = np.ones(n)
    flux[16] = 1e4
    rep = np.zeros(n, dtype=bool)
    rep[16] = True
    _write_halo_m8_tile(in_dir / f'{M8_STEM}_o040.fits', ra, dec, flux, rep,
                        np.zeros(n, dtype=bool), [True] * n)
    table, prov = TJC.build_joint_catalog(str(in_dir), tile_kind='m8_dedup')
    assert int(np.sum(table['halo_ring_f480m'])) == 3
    assert not np.any(table['halo_ring_f212n'])
    hp = prov['halo_ring']
    assert hp['bands'] == ['f212n', 'f480m']
    assert hp['n_flagged'] == {'f212n': 0, 'f480m': 3}
    assert (hp['r_lo_fwhm'], hp['r_hi_fwhm'], hp['dm_min']) == (1.4, 1.8, 3.0)
    assert hp['fwhm_arcsec'] == {'f212n': 0.072, 'f480m': 0.162}
    assert len(hp['fwhm_table']['sha1']) == 40
    assert hp['star_definition'].startswith('replaced_saturated_<band> only')
    assert 'forced_filled_<band>' in hp['candidate_definition']
    assert 'per-tile m8 tables do not carry halo_ring' in hp['scope_note']
    assert hp['pipeline_commit']
    assert prov['tiles']['040']['halo_ring_tile'] == {'f212n': 0, 'f480m': 3}
    assert prov['tiles']['040']['halo_ring_kept'] == {'f212n': 0, 'f480m': 3}
    assert (table.meta['CMZHALRL'], table.meta['CMZHALRH'],
            table.meta['CMZHALDM']) == (1.4, 1.8, 3.0)
    # a flag, not a demotion
    assert len(table) == n
    assert np.all(np.asarray(table['flux_f480m'])[17:] == 1.0)


def test_build_joint_catalog_default_kind_carries_halo_ring_columns(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra0, dec0 = _grid_tile_coords(266.30, -29.10, nx=8, ny=8, step_arcsec=3.0)
    _write_tile(in_dir / f'basic_merged_m7_o040{SUFFIX}.fits', ra0, dec0)
    table, prov = TJC.build_joint_catalog(str(in_dir))
    assert {'halo_ring_f212n', 'halo_ring_f480m'} <= set(table.colnames)
    assert prov['halo_ring']['n_flagged'] == {'f212n': 0, 'f480m': 0}


def test_build_joint_catalog_halo_ring_follows_the_surviving_row(tmp_path, monkeypatch):
    """Two overlapping tiles see the same star S and ring rows P, R, Q.  In tile
    040 all three are independent F480M detections on S's ring (flagged
    there).  In tile 041 P is forced in F480M and R has no F480M value, and
    041's copies win the dedup (cmd_default); Q is in 040 only.  The joint
    row for P and R must carry 041's False, Q keeps 040's True."""
    monkeypatch.setattr(TJC, 'run_overlap_gate', lambda *a, **k: [])
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    cosd = np.cos(np.deg2rad(DEC0))
    # 1.4" from the nearest 040 filler, 0.7" from the nearest 041 filler
    sx, sy = RA0 + 4.0 * ARCSEC / cosd, DEC0 + 4.0 * ARCSEC
    (pdx, pdy), (rdx, rdy), (qdx, qdy) = _ring_offsets(1.6)
    spr = ([sx, sx + pdx, sx + rdx], [sy, sy + pdy, sy + rdy])
    # tile 040: 16 fillers, S, P, R, Q
    ra_a, dec_a = _grid_tile_coords(RA0, DEC0, nx=4, ny=4, step_arcsec=3.0)
    # Z: a row of tile 040 far from every star, kept, after the rows that lose the dedup
    zx, zy = RA0 + 20.0 * ARCSEC / cosd, DEC0 + 20.0 * ARCSEC
    ra_a = np.concatenate([ra_a, spr[0], [sx + qdx], [zx]])
    dec_a = np.concatenate([dec_a, spr[1], [sy + qdy], [zy]])
    na = len(ra_a)
    flux_a = np.ones(na)
    flux_a[16] = 1e4
    rep_a = np.arange(na) == 16
    cmd_a = np.ones(na, dtype=bool)
    cmd_a[[17, 18]] = False            # 040's P and R lose the dedup
    _write_halo_m8_tile(in_dir / f'{M8_STEM}_o040.fits', ra_a, dec_a, flux_a,
                        rep_a, np.zeros(na, dtype=bool), cmd_a)
    # tile 041: 16 fillers offset 1.5" from 040's, S, P (forced), R (no F480M)
    ra_b, dec_b = _grid_tile_coords(RA0 + 1.5 * ARCSEC / cosd, DEC0 + 1.5 * ARCSEC,
                                    nx=4, ny=4, step_arcsec=3.0)
    ra_b = np.concatenate([ra_b, spr[0]])
    dec_b = np.concatenate([dec_b, spr[1]])
    nb = len(ra_b)
    flux_b = np.ones(nb)
    flux_b[16] = 1e4
    flux_b[18] = np.nan
    forced_b = np.arange(nb) == 17
    _write_halo_m8_tile(in_dir / f'{M8_STEM}_o041.fits', ra_b, dec_b, flux_b,
                        np.arange(nb) == 16, forced_b, [True] * nb)

    table, prov = TJC.build_joint_catalog(str(in_dir), tile_kind='m8_dedup')
    assert prov['tiles']['040']['halo_ring_tile']['f480m'] == 3
    jc = SkyCoord(table['skycoord_ref'])

    def row_at(x, y):
        i = int(np.argmin(jc.separation(SkyCoord(x * u.deg, y * u.deg)).arcsec))
        return table[i]

    p = row_at(sx + pdx, sy + pdy)
    r = row_at(sx + rdx, sy + rdy)
    q = row_at(sx + qdx, sy + qdy)
    assert str(p['joint_tile']) == '041' and bool(p['forced_filled_f480m'])
    assert not bool(p['halo_ring_f480m'])
    assert str(r['joint_tile']) == '041' and not np.isfinite(r['flux_f480m'])
    assert not bool(r['halo_ring_f480m'])
    assert str(q['joint_tile']) == '040' and bool(q['halo_ring_f480m'])
    z = row_at(zx, zy)
    assert str(z['joint_tile']) == '040' and not bool(z['halo_ring_f480m'])
    assert int(np.sum(table['halo_ring_f480m'])) == 1
    # per-tile counts: flagged in the tile, and among the rows that survived
    assert prov['tiles']['040']['halo_ring_kept']['f480m'] == 1
    assert prov['tiles']['041']['halo_ring_tile']['f480m'] == 0
    assert prov['tiles']['041']['halo_ring_kept']['f480m'] == 0
    # the joint-level invariant over every row
    for band in ('f212n', 'f480m'):
        flag = np.asarray(table[f'halo_ring_{band}'], dtype=bool)
        assert np.all(np.isfinite(np.asarray(table[f'flux_{band}'], dtype=float))[flag])
        if f'forced_filled_{band}' in table.colnames:
            assert not np.any(np.asarray(table[f'forced_filled_{band}'], dtype=bool)[flag])


def test_build_joint_catalog_halo_ring_check_runs_on_the_joint_table(tmp_path, monkeypatch):
    """The builder itself refuses a mispaired flag (the gather is patched to
    put a True on a forced value)."""
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    ra, dec = _grid_tile_coords(RA0, DEC0, nx=4, ny=4, step_arcsec=3.0)
    n = len(ra)
    forced = np.zeros(n, dtype=bool)
    forced[3] = True
    _write_halo_m8_tile(in_dir / f'{M8_STEM}_o040.fits', ra, dec, np.ones(n),
                        np.zeros(n, dtype=bool), forced, [True] * n)
    real = TJC.halo_ring_columns

    def mispaired(full, bands, fwhm):
        cols, counts = real(full, bands, fwhm)
        cols['halo_ring_f480m'] = np.asarray(full['forced_filled_f480m'], dtype=bool)
        return cols, counts

    monkeypatch.setattr(TJC, 'halo_ring_columns', mispaired)
    with pytest.raises(TJC.HaloRingConsistencyError):
        TJC.build_joint_catalog(str(in_dir), tile_kind='m8_dedup')


# ---------------------------------------------------------------------------
# halo-ring regression on the o063 bench arm (skipped where the data is absent)
# ---------------------------------------------------------------------------
PINRES = '/orange/adamginsburg/jwst-bench1063/devwcpinres/gc-treasury'
PINRES_XBAND = (f'{PINRES}/catalogs/basic_merged_indivexp_photometry_tables_'
                f'merged_resbgsub_hybpsf_m7_o063.fits')


def _infield(band, ra, dec):
    from astropy import wcs
    from astropy.io import fits
    p = (f'{PINRES}/{band.upper()}/pipeline/'
         f'jw10678-o063_t001_nircam_clear-{band}-merged_data_i2d.fits')
    with fits.open(p) as hdul:
        hdu = hdul['SCI'] if 'SCI' in [h.name for h in hdul] else hdul[0]
        ww = wcs.WCS(hdu.header)
        ny, nx = hdu.data.shape
    ok = np.isfinite(ra) & np.isfinite(dec)
    x = np.full(len(ra), -1e9)
    y = np.full(len(ra), -1e9)
    x[ok], y[ok] = ww.world_to_pixel(SkyCoord(ra[ok] * u.deg, dec[ok] * u.deg))
    return ok & (x >= 0) & (x <= nx - 1) & (y >= 0) & (y <= ny - 1)


@pytest.mark.skipif(not os.path.exists(PINRES_XBAND),
                    reason='o063 devwcpinres bench catalog not on this machine')
@pytest.mark.parametrize('fwhm, expected', [
    # the scan the rule was picked on (IMPROVE_satstar.md, 2026-12-27): F480M 0.160"
    ({'f212n': 0.072, 'f480m': 0.160}, {'f212n': 237, 'f480m': 68}),
    # the FWHM table the builder uses (F480M 0.162"; re-measured 2026-12-27)
    (None, {'f212n': 237, 'f480m': 71}),
])
def test_halo_ring_reproduces_the_o063_scan_counts(fwhm, expected):
    full = Table.read(PINRES_XBAND)
    if fwhm is None:
        fwhm, _ = TJC.halo_ring_fwhm(list(TJC.HALO_RING_BANDS))
    cols, _ = TJC.halo_ring_columns(full, list(TJC.HALO_RING_BANDS), fwhm)
    for band, n_exp in expected.items():
        if n_exp is None:
            continue
        ra, dec = TJC._band_radec(full, band)
        n = int(np.sum(cols[f'halo_ring_{band}'] & _infield(band, ra, dec)))
        assert n == n_exp, (band, n)


def test_halo_ring_is_saturated_without_replacement_is_not_a_star():
    """A saturated star whose photometry was not replaced is not a centre: its
    flux is a core-clipped fit (too faint), which would understate the contrast."""
    rows = [{'f480m': (0.0, 1e4, False, False)}, {'f480m': (1.6, 1.0, False, False)}]
    t = _halo_table(rows, bands=('f480m',))
    t['is_saturated_f480m'] = [True, False]
    cols, counts = TJC.halo_ring_columns(t, ['f480m'], HALO_FWHM)
    assert not cols['halo_ring_f480m'].any() and counts['f480m'] == 0


def test_halo_ring_star_without_a_finite_position_is_not_a_centre():
    pos = [(RA0, DEC0), (np.nan, np.nan), _north(1.6)]
    got = _flags(pos, [1e4, 1e4, 1.0], [True, True, False])
    assert list(got) == [False, False, True]


# ---------------------------------------------------------------------------
# flags of rows without a detection of their own in the band (#1508)
# ---------------------------------------------------------------------------
UNDETECTED_FLAGS = ('sky_clean', 'satstar_gate_rejected', 'satclip_corrected',
                    'clip_fallback')
# One F480M row of each kind, with mask and forced_filled as the merge and the m8
# forced fill leave them:
#  0 detected, flags True            3 undetected, not filled
#  1 detected, flags False           4 forced fill below the S/N cut (mask stays)
#  2 clip correction made in the     5 forced fill above it (mask cleared)
#    cross-band call
MASK480 = [False, False, False, True, True, False]
FORCED480 = [False, False, False, False, True, True]
OWN_FLAGS = {'sky_clean': [True, False, False, False, False, False],
             'satstar_gate_rejected': [True, False, True, False, False, False],
             'satclip_corrected': [True, False, True, False, False, False],
             'clip_fallback': [True, False, False, False, False, False]}


def _add_flag_columns(t, written_before_fix=True, forced=True):
    """The F480M flag columns of six rows, plus an F212N set that is all own."""
    t['mask_f212n'] = np.zeros(6, dtype=bool)
    t['mask_f480m'] = MASK480
    t['is_saturated_f212n'] = np.zeros(6, dtype=bool)
    t['is_saturated_f480m'] = np.zeros(6, dtype=bool)
    if forced:
        t['forced_filled_f212n'] = np.zeros(6, dtype=bool)
        t['forced_filled_f480m'] = FORCED480
        t['is_upper_limit_f480m'] = [False, False, False, False, True, False]
        t['independently_detected_f480m'] = [True, True, True, False, True, True]
    t['satclip_corr_mag_f480m'] = [0.3, np.nan, 0.1, np.nan, np.nan, np.nan]
    wrong = np.array(MASK480) | np.array(FORCED480)
    for flag, own in OWN_FLAGS.items():
        t[f'{flag}_f212n'] = np.ones(6, dtype=bool)
        t[f'{flag}_f480m'] = np.array(own) | (wrong & written_before_fix)
    return t


def test_reset_undetected_band_flags_keeps_every_own_measurement():
    t = _add_flag_columns(Table())
    others = [c for c in t.colnames if not c.startswith(UNDETECTED_FLAGS)]
    before = t.copy()
    counts = TJC.reset_undetected_band_flags(t, ['f212n', 'f480m'])
    assert counts == {'f212n': dict.fromkeys(UNDETECTED_FLAGS, 0),
                      'f480m': dict.fromkeys(UNDETECTED_FLAGS, 3)}
    for flag, own in OWN_FLAGS.items():
        assert list(t[f'{flag}_f480m']) == own, flag
        assert np.all(t[f'{flag}_f212n'])
    assert len(others) == 9
    for c in others:
        np.testing.assert_array_equal(t[c], before[c], err_msg=c)


def test_reset_undetected_band_flags_is_a_no_op_on_a_right_table():
    t = _add_flag_columns(Table(), written_before_fix=False)
    before = t.copy()
    zero = {b: dict.fromkeys(UNDETECTED_FLAGS, 0) for b in ('f212n', 'f480m')}
    assert TJC.reset_undetected_band_flags(t, ['f212n', 'f480m']) == zero
    for c in t.colnames:
        np.testing.assert_array_equal(t[c], before[c], err_msg=c)


def test_reset_undetected_band_flags_needs_the_mask_column():
    t = _add_flag_columns(Table())
    t.remove_column('mask_f480m')
    with pytest.raises(KeyError, match='mask_f480m'):
        TJC.reset_undetected_band_flags(t, ['f212n', 'f480m'])
    # a band without any of the flags has nothing to repair
    assert TJC.reset_undetected_band_flags(t, ['f770w']) == {}


@pytest.mark.parametrize('tile_kind', ['m8_dedup', 'm7_oksep'])
def test_build_joint_catalog_resets_the_flags_of_undetected_rows(
        tmp_path, capsys, tile_kind):
    """Two tiles written before the fix, the second without ``clip_fallback``:
    the written joint FITS has each band's own flags, and the counts are in the
    log and the provenance."""
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    m8 = tile_kind == 'm8_dedup'
    for obsid, dec0 in (('040', -29.10), ('041', -29.30)):
        path = in_dir / (f'{M8_STEM}_o{obsid}.fits' if m8
                         else f'basic_merged_m7_o{obsid}{SUFFIX}.fits')
        ra, dec = _grid_tile_coords(266.30, dec0, nx=3, ny=2)
        _write_m8_tile(path, ra, dec, [True] * 6, [2] * 6)
        t = _add_flag_columns(Table.read(path), forced=m8)
        if not m8:
            # the m7 merge fills nothing: rows 3-5 are all masked
            t['mask_f480m'] = [False, False, False, True, True, True]
        if obsid == '041':
            t.remove_columns(['clip_fallback_f212n', 'clip_fallback_f480m'])
        t.write(path, overwrite=True)
    table, prov = TJC.build_joint_catalog(str(in_dir), tile_kind=tile_kind)
    TJC.write_joint_catalog(table, prov, str(tmp_path / 'out'), 'v', formats=('fits',))
    back = Table.read(tmp_path / 'out' / 'v' / f'{TJC.OUT_STEM}.fits')
    for obsid in ('040', '041'):
        rows = back[back['joint_tile'] == obsid]
        rows.sort('some_other_col')
        for flag, own in OWN_FLAGS.items():
            absent = obsid == '041' and flag == 'clip_fallback'
            assert list(rows[f'{flag}_f480m']) == ([False] * 6 if absent else own)
            assert list(rows[f'{flag}_f212n']) == [not absent] * 6
    counts = {o: prov['tiles'][o]['undetected_flags_reset'] for o in ('040', '041')}
    assert counts['040'] == {'f212n': dict.fromkeys(UNDETECTED_FLAGS, 0),
                             'f480m': dict.fromkeys(UNDETECTED_FLAGS, 3)}
    assert counts['041']['f480m'] == dict.fromkeys(UNDETECTED_FLAGS[:3], 3)
    assert ('tile 040 f480m: sky_clean 3, satstar_gate_rejected 3, '
            'satclip_corrected 3, clip_fallback 3') in capsys.readouterr().out


def test_build_joint_catalog_names_the_tile_without_a_mask_column(tmp_path):
    in_dir = tmp_path / 'tiles'
    in_dir.mkdir()
    for obsid, dec0 in (('040', -29.10), ('041', -29.30)):
        path = in_dir / f'{M8_STEM}_o{obsid}.fits'
        ra, dec = _grid_tile_coords(266.30, dec0, nx=3, ny=2)
        _write_m8_tile(path, ra, dec, [True] * 6, [2] * 6)
        t = _add_flag_columns(Table.read(path))
        if obsid == '041':
            t.remove_column('mask_f480m')
        t.write(path, overwrite=True)
    with pytest.raises(KeyError, match='tile 041 .*mask_f480m'):
        TJC.build_joint_catalog(str(in_dir), tile_kind='m8_dedup')
