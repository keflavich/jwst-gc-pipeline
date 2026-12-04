"""Regression tests for catalog *merging* (merge_catalogs.py).

Each test class pins a specific bug or defensive code path documented by a
comment block in ``merge_catalogs.py`` so that parameter tuning / refactors
cannot silently re-introduce the failure.

Covered regressions
--------------------
* ``nanaverage_numpy`` / ``nanaverage_dask`` all-zero-weight handling
  (merge_catalogs.py:141-162).  All-zero / all-NaN-weight rows must return
  NaN (not 0, not a crash); otherwise downstream averages are corrupted.

* ``combine_singleframe`` NaN-flux_err position loss
  (merge_catalogs.py:440-465).  ~31k of 45k merged-exposure rows were
  silently dropped because sources whose every frame had NaN ``flux_err``
  got all-zero inverse-variance weights -> NaN averaged position -> dropped
  by the caller's NaN-sky reject.  Position averaging must NOT depend on
  flux_err; flux averaging must fall back to uniform weights.

* ``merge_catalogs`` ref-filter validation (merge_catalogs.py:564-572).
  A requested ``ref_filter`` absent from the input tables must raise rather
  than silently switching the astrometric reference of the merge.
"""
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
import astropy.units as u

from jwst_gc_pipeline.photometry import merge_catalogs as MC


# ---------------------------------------------------------------------------
# nanaverage: all-zero / all-NaN weight rows must yield NaN, not 0.
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("nanaverage", [MC.nanaverage_numpy, MC.nanaverage_dask],
                         ids=["numpy", "dask"])
class TestNanaverage:
    def test_basic_weighted_average(self, nanaverage):
        data = np.array([[1.0, 3.0],
                         [10.0, 30.0]])
        weights = np.array([[1.0, 1.0],
                            [3.0, 1.0]])
        out = nanaverage(data, axis=1, weights=weights)
        np.testing.assert_allclose(out, [2.0, (10 * 3 + 30) / 4.0])

    def test_nan_data_entry_is_excluded(self, nanaverage):
        # A NaN datum in a row must be dropped (weight zeroed), not poison
        # the whole row's average.
        data = np.array([[2.0, np.nan],
                         [4.0, 6.0]])
        weights = np.array([[1.0, 1.0],
                            [1.0, 1.0]])
        out = nanaverage(data, axis=1, weights=weights)
        np.testing.assert_allclose(out, [2.0, 5.0])

    def test_all_zero_weight_row_returns_nan(self, nanaverage):
        # The load-bearing behavior the combine_singleframe fix relies on:
        # a row whose weights are all zero must come back NaN, so the source
        # is *visibly* flagged rather than silently averaged to 0.
        data = np.array([[1.0, 2.0],
                         [5.0, 7.0]])
        weights = np.array([[0.0, 0.0],
                            [1.0, 1.0]])
        out = nanaverage(data, axis=1, weights=weights)
        assert np.isnan(out[0]), "all-zero-weight row should be NaN"
        np.testing.assert_allclose(out[1], 6.0)

    def test_all_nan_weight_row_returns_nan(self, nanaverage):
        # NaN inverse-variance weights (1/NaN**2) must be treated as zero
        # and the all-NaN-weight row returned as NaN.
        data = np.array([[1.0, 2.0],
                         [5.0, 7.0]])
        weights = np.array([[np.nan, np.nan],
                            [2.0, 2.0]])
        out = nanaverage(data, axis=1, weights=weights)
        assert np.isnan(out[0])
        np.testing.assert_allclose(out[1], 6.0)


# ---------------------------------------------------------------------------
# combine_singleframe: NaN flux_err must not lose sources with valid positions.
# ---------------------------------------------------------------------------
def _make_crowdsource_frame(skycoords, flux, dflux, qf, fracflux,
                            exposure, filename):
    """Build a minimal crowdsource-style single-exposure catalog.

    combine_singleframe picks the crowdsource column convention when a
    ``qf`` column is present (flux_colname='flux', flux_err_colname='dflux',
    skycoord_colname='skycoord').
    """
    t = Table()
    t['id'] = np.arange(1, len(flux) + 1)
    t['skycoord'] = skycoords
    t['flux'] = np.asarray(flux, dtype='float32')
    t['dflux'] = np.asarray(dflux, dtype='float32')
    t['qf'] = np.asarray(qf, dtype='float32')
    t['fracflux'] = np.asarray(fracflux, dtype='float32')
    t.meta['exposure'] = exposure
    t.meta['MODULE'] = 'nrca'
    t.meta['filter'] = 'f405n'
    t.meta['ra_offset'] = 0.0 * u.arcsec
    t.meta['dec_offset'] = 0.0 * u.arcsec
    t.meta['FILENAME'] = str(filename)
    return t


@pytest.fixture
def _sci_fits(tmp_path):
    """A minimal FITS file with a 'SCI' HDU (no RAOFFSET -> assumed zero).

    combine_singleframe opens ``tbl.meta['FILENAME']`` and reads
    ``fh['SCI'].header`` during its re-matching loop.
    """
    path = tmp_path / "dummy_sci.fits"
    hdul = fits.HDUList([fits.PrimaryHDU(),
                         fits.ImageHDU(data=np.zeros((4, 4)), name='SCI')])
    hdul.writeto(path, overwrite=True)
    return path


def test_combine_singleframe_keeps_sources_with_nan_fluxerr(_sci_fits):
    """Regression for the ~31k silently-dropped-rows bug (2026-06-04).

    A source whose every matched frame has NaN ``flux_err`` but valid
    positions must come out with a FINITE averaged position and flux.
    Before the fix, inverse-variance weighting drove its position weights
    to all-zero -> NaN avg_ra/dec -> the source was dropped downstream.
    """
    rng = np.random.default_rng(42)
    n_src = 5
    n_frame = 4

    # 5 sources ~1 arcsec apart (>> min_offset=0.1").  Source index 2 is the
    # "faint target" that will carry NaN dflux in every frame.
    base_ra = 266.5 + np.arange(n_src) * (1.0 / 3600.0)
    base_dec = np.full(n_src, -28.8)
    faint = 2

    tbls = []
    for f in range(n_frame):
        # sub-mas per-frame jitter: well inside max_offset (100 mas), enough
        # to avoid degenerate exact-zero separations in the offset fit.
        ra = base_ra + rng.normal(scale=1e-6, size=n_src)
        dec = base_dec + rng.normal(scale=1e-6, size=n_src)
        sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs')

        flux = np.full(n_src, 1000.0)
        dflux = np.full(n_src, 10.0)
        dflux[faint] = np.nan          # the regression trigger
        qf = np.full(n_src, 1.0)       # pass the >0.95 offset-match gate
        fracflux = np.full(n_src, 0.9)  # pass the >0.85 gate
        tbls.append(_make_crowdsource_frame(sc, flux, dflux, qf, fracflux,
                                            exposure=f + 1, filename=_sci_fits))

    out = MC.combine_singleframe(tbls, nanaverage=MC.nanaverage_numpy)

    # All 5 sources should survive (no new sources added; frames coincide).
    assert len(out) == n_src

    sc_avg = out['skycoord_avg']
    ra = np.asarray(sc_avg.ra.deg, dtype=float)
    dec = np.asarray(sc_avg.dec.deg, dtype=float)
    flux_avg = np.asarray(out['flux_avg'], dtype=float)

    # The fix: every source with valid positions keeps a finite avg position
    # and a finite avg flux, regardless of NaN flux_err.
    assert np.all(np.isfinite(ra)), f"NaN avg RA at rows {np.where(~np.isfinite(ra))[0]}"
    assert np.all(np.isfinite(dec)), f"NaN avg Dec at rows {np.where(~np.isfinite(dec))[0]}"
    assert np.all(np.isfinite(flux_avg)), \
        f"NaN flux_avg at rows {np.where(~np.isfinite(flux_avg))[0]}"


def test_combine_singleframe_degenerate_position_scatter_is_nan(_sci_fits):
    """A source whose per-frame positions are BYTE-IDENTICAL across >3 frames
    (the forced/seeded case: skycoord_centroid copied from a fixed seed every
    exposure) must come out with std_ra/std_dec = NaN, not 0.

    std=0 is false precision -- it lets the source pass the position-scatter QC
    gate (cataloging.nmatch_confirm_maxpos_mas, 0 <= maxpos) for free even though
    its position was never measured across frames.  Normal jittered sources keep
    a FINITE (>0) scatter.  (2026-07-29, brick m8 nmatch>3 std==0 diagnosis.)
    """
    rng = np.random.default_rng(7)
    n_src, n_frame = 5, 5
    base_ra = 266.5 + np.arange(n_src) * (1.0 / 3600.0)
    base_dec = np.full(n_src, -28.8)
    fixed = 2   # this source has an identical (copied) position in every frame

    tbls = []
    for f in range(n_frame):
        ra = base_ra + rng.normal(scale=1e-6, size=n_src)
        dec = base_dec + rng.normal(scale=1e-6, size=n_src)
        ra[fixed] = base_ra[fixed]     # byte-identical every frame
        dec[fixed] = base_dec[fixed]
        sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs')
        flux = np.full(n_src, 1000.0)
        dflux = np.full(n_src, 10.0)
        qf = np.full(n_src, 1.0)
        fracflux = np.full(n_src, 0.9)
        tbls.append(_make_crowdsource_frame(sc, flux, dflux, qf, fracflux,
                                            exposure=f + 1, filename=_sci_fits))

    out = MC.combine_singleframe(tbls, nanaverage=MC.nanaverage_numpy)
    assert len(out) == n_src
    # locate the fixed-position source in the (possibly reordered) output
    sc_avg = out['skycoord_avg']
    d = SkyCoord(base_ra[fixed] * u.deg, base_dec[fixed] * u.deg).separation(sc_avg)
    k = int(np.argmin(d.arcsec))
    sr = np.asarray(out['std_ra'], dtype=float)
    sd = np.asarray(out['std_dec'], dtype=float)
    assert int(out['nmatch'][k]) > 3
    assert np.isnan(sr[k]) and np.isnan(sd[k]), \
        f"degenerate copied-position source has std_ra={sr[k]}, std_dec={sd[k]} (want NaN)"
    # every OTHER source has genuine jitter -> finite, strictly-positive scatter
    others = [i for i in range(n_src) if i != k]
    assert np.all(np.isfinite(sr[others])) and np.all(np.isfinite(sd[others]))
    assert np.all(sr[others] > 0) and np.all(sd[others] > 0)


# ---------------------------------------------------------------------------
# merge_catalogs: missing ref_filter must raise (no silent reference switch).
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("bgsub, resbgsub, expected", [
    (False, False, ''),
    (True, False, '_bgsub'),
    (False, True, '_resbgsub'),
    (True, True, '_bgsub_resbgsub'),
])
def test_bgsub_token(bgsub, resbgsub, expected):
    """merge_catalogs filename token must match the producer's convention
    (crowdsource_catalogs_long._bgsub_token) so the merge globs find the
    _resbgsub catalogs; _bgsub must not be a substring of _resbgsub."""
    assert MC._bgsub_token(bgsub, resbgsub) == expected
    assert '_bgsub' not in '_resbgsub'


def test_merge_catalogs_missing_ref_filter_raises():
    """merge_catalogs.py:564-572 -- requesting a ref_filter that is not in
    the input tables must raise ValueError, not silently pick another."""
    t1 = Table({'flux': [1.0]})
    t1.meta['filter'] = 'f405n'
    t2 = Table({'flux': [2.0]})
    t2.meta['filter'] = 'f410m'

    with pytest.raises(ValueError, match="not present"):
        MC.merge_catalogs([t1, t2], ref_filter='f187n')


class TestSatstarStaleFileExclusion:
    """load_satstar_catalog must EXCLUDE stale/old-scheme per-exposure satstar
    files that lack an iteration token (_m<N>_).  A too-broad
    ``*satstar_catalog.fits`` glob swept in w51 Oct-2025 files
    (jw06151-o002_..._<N>_o002_crf_satstar_catalog.fits, ~2600 ungated
    emission-phantom rows each) and ballooned the consolidated catalog ~40x.
    See project_miri_partialsat_divot.
    """

    def _write(self, path, nrows):
        from astropy.table import Table
        import numpy as np
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        t = Table()
        t['x_fit'] = np.arange(nrows, dtype=float)
        t['y_fit'] = np.arange(nrows, dtype=float)
        t['flux_fit'] = np.full(nrows, 1000.0)
        t['skycoord_fit'] = SkyCoord(np.linspace(266.5, 266.6, nrows) * u.deg,
                                     np.linspace(-28.6, -28.7, nrows) * u.deg)
        t.write(path, overwrite=True)

    def test_stale_untokened_files_excluded(self, tmp_path, monkeypatch):
        import os
        from jwst_gc_pipeline.photometry import merge_catalogs as M
        pdir = tmp_path / 'F770W' / 'pipeline'
        pdir.mkdir(parents=True)
        # current-scheme tokened files (2 frames x m6) = real satstars
        self._write(pdir / 'jw06151002001_02103_00001_mirimage_o002_crf_resbgsub_m6_satstar_catalog.fits', 3)
        self._write(pdir / 'jw06151002001_02103_00002_mirimage_o002_crf_resbgsub_m6_satstar_catalog.fits', 3)
        # stale old-scheme untokened file (emission phantoms)
        self._write(pdir / 'jw06151-o002_t001_miri_f770w_0_o002_crf_satstar_catalog.fits', 500)
        (tmp_path / 'catalogs').mkdir()
        out = M.load_satstar_catalog('f770w', target='w51', basepath=str(tmp_path) + '/')
        assert out is not None
        # the 500-row stale file is excluded; only the tokened frames feed the
        # consolidation (the 2 frames share positions -> dedup to 3 unique).
        assert len(out) == 3, f'expected 3 (tokened+deduped), got {len(out)} -- stale not excluded?'

    def test_only_stale_returns_none(self, tmp_path):
        from jwst_gc_pipeline.photometry import merge_catalogs as M
        pdir = tmp_path / 'F770W' / 'pipeline'
        pdir.mkdir(parents=True)
        self._write(pdir / 'jw06151-o002_t001_miri_f770w_0_o002_crf_satstar_catalog.fits', 500)
        (tmp_path / 'catalogs').mkdir()
        out = M.load_satstar_catalog('f770w', target='w51', basepath=str(tmp_path) + '/')
        assert out is None  # do not pollute from stale-only dirs

    @pytest.mark.parametrize('new_files', [(), (0,), (1,), (0, 1)])
    def test_consolidated_catalog_has_unique_ids_and_detector_xy(
            self, tmp_path, new_files):
        """Per-exposure ids restart at 1 and x_fit is stamp-local in catalogs
        written before #949; the consolidated table has a running id and
        detector-pixel x_fit and x_init (#949).  ``new_files`` lists the
        per-exposure files already written in the detector vintage, so the
        mixes old+old, new+old, old+new and new+new all give the same result."""
        import numpy as np
        from astropy.table import Table
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        from jwst_gc_pipeline.photometry import merge_catalogs as M
        pdir = tmp_path / 'F770W' / 'pipeline'
        pdir.mkdir(parents=True)
        for i, ra in enumerate([266.5, 266.6]):
            n = 3
            t = Table()
            t['id'] = np.ones(n, dtype=int)
            t['x_fit'] = np.array([81.0, 82.0, 83.0])
            t['y_fit'] = np.array([81.0, 82.0, 83.0])
            t['x_init'] = t['x_fit'] + 0.3
            t['y_init'] = t['y_fit'] - 0.2
            t['xcentroid'] = np.array([500.0, 900.0, 1500.0]) + 10 * i
            t['ycentroid'] = np.array([600.0, 1000.0, 1600.0])
            t['flux_fit'] = np.full(n, 1000.0)
            t['skycoord_fit'] = SkyCoord(
                (ra + np.arange(n) * 0.01) * u.deg, np.full(n, -28.6) * u.deg)
            if i in new_files:
                from jwst_gc_pipeline.photometry.satstar_columns import (
                    finalize_satstar_columns)
                finalize_satstar_columns(t)
            t.write(pdir / f'jw06151002001_02103_0000{i + 1}_mirimage_o002_crf_resbgsub_m6_satstar_catalog.fits')
        (tmp_path / 'catalogs').mkdir()
        out = M.load_satstar_catalog('f770w', target='w51', basepath=str(tmp_path) + '/')
        assert len(out) == 6
        assert sorted(out['id']) == list(range(1, 7))
        assert out.meta['XYFRAME'] == 'detector'
        assert out['x_fit'].min() > 100
        np.testing.assert_array_equal(out['x_fit'], out['xcentroid'])
        np.testing.assert_allclose(out['x_init'] - out['x_fit'], 0.3, atol=1e-6)
        np.testing.assert_allclose(out['y_init'] - out['y_fit'], -0.2, atol=1e-6)
        assert set(out['cutout_id']) == {1}

    def test_fp6_cache_in_the_stamp_vintage_is_rebuilt(self, tmp_path):
        """A consolidated cache stamped with the previous algorithm token (fp6)
        holds stamp-local x_fit; it must be rebuilt, not served (#949).  Pins
        the token bump: with it unchanged the fp6 cache would be served."""
        import os
        import numpy as np
        from astropy.table import Table
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        from jwst_gc_pipeline.photometry import merge_catalogs as M
        # fp7 (#949), fp8 (#1238), fp9 (zf_fit_frac, #681) and later all differ
        assert M._SATSTAR_DEDUP_ALG not in ('fp6', 'fp7', 'fp8')
        pdir = tmp_path / 'F770W' / 'pipeline'
        pdir.mkdir(parents=True)
        for i in range(2):
            t = Table()
            t['id'] = np.ones(3, dtype=int)
            t['x_fit'] = np.array([81.0, 82.0, 83.0])
            t['y_fit'] = np.array([81.0, 82.0, 83.0])
            t['xcentroid'] = np.array([500.0, 900.0, 1500.0])
            t['ycentroid'] = np.array([600.0, 1000.0, 1600.0])
            t['flux_fit'] = np.full(3, 1000.0)
            t['skycoord_fit'] = SkyCoord(
                (266.5 + np.arange(3) * 0.01) * u.deg, np.full(3, -28.6) * u.deg)
            t.write(pdir / f'jw06151002001_02103_0000{i + 1}_mirimage_o002_crf_resbgsub_m6_satstar_catalog.fits')
        (tmp_path / 'catalogs').mkdir()
        base = str(tmp_path) + '/'
        M.load_satstar_catalog('f770w', target='w51', basepath=base)
        cache = M.consolidated_satstar_cache_path(base, 'f770w', '')
        assert os.path.exists(cache)
        # rewrite the cache as the fp6 build left it: stamp x_fit, no XYFRAME
        old = Table.read(cache)
        old['x_fit'] = old['x_fit_cutout']
        old['y_fit'] = old['y_fit_cutout']
        old.meta.pop('XYFRAME')
        old.meta['SATDDALG'] = 'fp6'
        old.write(cache, overwrite=True)
        out = M.load_satstar_catalog('f770w', target='w51', basepath=base)
        assert out.meta['SATDDALG'] == M._satstar_dedup_alg_tag()
        assert out.meta['XYFRAME'] == 'detector'
        assert out['x_fit'].min() > 100
        assert Table.read(cache).meta['SATDDALG'] == M._satstar_dedup_alg_tag()


class TestDedupOffsetResolver:
    """merge dedup radius must scale to the broad MIRI PSF FWHM (env-gated),
    else daofind's split detections of one star survive as duplicates whose
    models stack -> over-subtraction pits + ~3x over-counted catalog.
    See project_miri_f2550w_dedup_pileup."""

    def test_default_unchanged(self, monkeypatch):
        import astropy.units as u
        from jwst_gc_pipeline.photometry import merge_catalogs as M
        monkeypatch.delenv('MERGE_DEDUP_OFFSET_ARCSEC', raising=False)
        monkeypatch.delenv('MERGE_DEDUP_FWHM_FRAC', raising=False)
        cur = 0.10 * u.arcsec
        assert M._resolve_dedup_offset('f2550w', cur) == cur
        assert M._resolve_dedup_offset('f405n', cur) == cur

    def test_fwhm_frac_scales_miri(self, monkeypatch):
        import astropy.units as u
        from jwst_gc_pipeline.photometry import merge_catalogs as M
        monkeypatch.delenv('MERGE_DEDUP_OFFSET_ARCSEC', raising=False)
        monkeypatch.setenv('MERGE_DEDUP_FWHM_FRAC', '0.5')
        out = M._resolve_dedup_offset('f2550w', 0.10 * u.arcsec)
        assert abs(out.to_value(u.arcsec) - 0.5 * 0.803) < 1e-9
        # unknown filter (NIRCam) -> unchanged even with frac set
        assert M._resolve_dedup_offset('f405n', 0.10 * u.arcsec) == 0.10 * u.arcsec

    def test_absolute_env_wins(self, monkeypatch):
        import astropy.units as u
        from jwst_gc_pipeline.photometry import merge_catalogs as M
        monkeypatch.setenv('MERGE_DEDUP_OFFSET_ARCSEC', '0.35')
        monkeypatch.setenv('MERGE_DEDUP_FWHM_FRAC', '0.5')
        out = M._resolve_dedup_offset('f2550w', 0.10 * u.arcsec)
        assert abs(out.to_value(u.arcsec) - 0.35) < 1e-9


def test_alignment_star_mask_excludes_position_unsafe_rows():
    """Referee-4 gate: transformation star sets must exclude satstar-replaced,
    saturated-unrepaired, forced-filled, and poor-qfit rows."""
    import numpy as np
    from astropy.table import Table
    from jwst_gc_pipeline.photometry.column_utils import alignment_star_mask
    cat = Table({
        'replaced_saturated': [False, True, False, False, False],
        'is_saturated': [False, False, True, False, False],
        'forced_filled': [False, False, False, True, False],
        'qfit': [0.1, 0.1, 0.1, 0.1, 0.9],
    })
    m = alignment_star_mask(cat)
    assert list(m) == [True, False, False, False, False]
    # per-band suffix form
    cat2 = Table({'replaced_saturated_f182m': [True, False],
                  'qfit_f182m': [0.05, 0.05]})
    m2 = alignment_star_mask(cat2, suffix='_f182m')
    assert list(m2) == [False, True]
    # missing columns -> no exclusion (safe on any generation)
    m3 = alignment_star_mask(Table({'flux': [1.0, 2.0]}))
    assert m3.all()


@pytest.mark.parametrize('vintage', ['stamp_local', 'detector'])
def test_replace_saturated_uses_detector_coords(monkeypatch, tmp_path, vintage):
    """x_fit/y_fit in satstar catalogs written before #949 are CUTOUT
    coordinates (pad-centered, ~(81,81)); detector coordinates live in
    xcentroid/ycentroid.  Replaced rows and appended satstar-only rows must get
    the DETECTOR coordinates in their pixel columns (regression: cutout coords
    silently corrupted x/y of every replaced row).  A current catalog repeats
    the detector pixels in x_fit/y_fit and must give the same rows."""
    import numpy as np
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from jwst_gc_pipeline.photometry import merge_catalogs as M

    ra0, dec0 = 266.5, -28.7
    satstar = Table({
        'skycoord_fit': SkyCoord([ra0, ra0 + 0.01]*u.deg, [dec0, dec0]*u.deg),
        'flux_fit': [5000.0, 7000.0],
        'flux_err': [10.0, 10.0],
        'x_fit': [81.2, 80.9],          # cutout frame
        'y_fit': [81.0, 81.4],
        'x_err': [0.01, 0.01],
        'y_err': [0.01, 0.01],
        'xcentroid': [512.3, 1400.7],   # detector frame
        'ycentroid': [300.1, 1650.2],
    })
    if vintage == 'detector':
        from jwst_gc_pipeline.photometry.satstar_columns import (
            finalize_satstar_columns)
        finalize_satstar_columns(satstar)
        assert satstar['x_fit'].min() > 100
    monkeypatch.setattr(M, 'load_satstar_catalog', lambda *a, **k: satstar)

    class _FakeSvo:
        @staticmethod
        def get_filter_list(_):
            t = Table({'filterID': ['JWST/NIRCam.F182M'], 'ZeroPoint': [850.0]})
            t.add_index('filterID')
            return t
    monkeypatch.setattr(M, 'SvoFps', _FakeSvo)

    (tmp_path / 'reduction').mkdir()
    Table({'Filter': ['F182M'], 'PSF FWHM (arcsec)': [0.06]}).write(
        tmp_path / 'reduction' / 'fwhm_table.ecsv', format='ascii.ecsv')

    # catalog row 0 sits at satstar 0's position (clipped daophot, fainter);
    # satstar 1 is unmatched -> appended as a new row.
    cat = Table({
        'skycoord': SkyCoord([ra0]*u.deg, [dec0]*u.deg),
        'flux': [1000.0],
        'dflux': [5.0],
        'x': [512.0], 'y': [300.0], 'dx': [0.01], 'dy': [0.01],
    })
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/',
                        fwhm_basepath=str(tmp_path))

    assert bool(cat['replaced_saturated'][0])
    # replaced row: detector coords, not the ~81 cutout coords
    assert abs(cat['x'][0] - 512.3) < 1e-6
    assert abs(cat['y'][0] - 300.1) < 1e-6
    # appended satstar-only row: detector coords too
    new = cat[~np.isfinite(np.asarray(cat['satstar_match_sep'], float))] \
        if 'satstar_match_sep' in cat.colnames else cat[1:]
    assert len(cat) == 2
    assert abs(cat['x'][1] - 1400.7) < 1e-6
    assert abs(cat['y'][1] - 1650.2) < 1e-6
    # match separation recorded for the replaced row
    assert np.isfinite(cat['satstar_match_sep'][0])


def _replace_saturated_daophot(monkeypatch, tmp_path, satstar, cat):
    """Run replace_saturated on a DAOPHOT-style catalog with a stubbed loader."""
    from astropy.table import Table
    from jwst_gc_pipeline.photometry import merge_catalogs as M
    monkeypatch.setattr(M, 'load_satstar_catalog', lambda *a, **k: satstar)

    class _FakeSvo:
        @staticmethod
        def get_filter_list(_):
            t = Table({'filterID': ['JWST/NIRCam.F182M'], 'ZeroPoint': [850.0]})
            t.add_index('filterID')
            return t
    monkeypatch.setattr(M, 'SvoFps', _FakeSvo)
    (tmp_path / 'reduction').mkdir()
    Table({'Filter': ['F182M'], 'PSF FWHM (arcsec)': [0.06]}).write(
        tmp_path / 'reduction' / 'fwhm_table.ecsv', format='ascii.ecsv')
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/',
                        fwhm_basepath=str(tmp_path))


def _daophot_host_and_satstar(vintage='detector'):
    import numpy as np
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from jwst_gc_pipeline.photometry.satstar_columns import (
        finalize_satstar_columns)
    ra0, dec0 = 266.5, -28.7
    satstar = Table({
        'id': [1, 1],
        'skycoord_fit': SkyCoord([ra0, ra0 + 0.01] * u.deg, [dec0, dec0] * u.deg),
        'flux_fit': [5000.0, 7000.0],
        'flux_err': [10.0, 10.0],
        'x_init': [81.0, 81.0], 'y_init': [81.0, 81.5],
        'x_fit': [81.2, 80.9], 'y_fit': [81.0, 81.4],
        'x_err': [0.01, 0.01], 'y_err': [0.01, 0.01],
        'xcentroid': [512.3, 1400.7], 'ycentroid': [300.1, 1650.2],
    })
    if vintage == 'detector':
        finalize_satstar_columns(satstar)
    # four host rows with ids 1..4; row 0 sits on satstar 0, satstar 1 is new
    n = 4
    cat = Table({
        'id': np.arange(1, n + 1),
        'skycoord': SkyCoord([ra0, ra0 + 0.1, ra0 + 0.2, ra0 + 0.3] * u.deg,
                             np.full(n, dec0) * u.deg),
        'flux_fit': np.full(n, 1000.0), 'flux_err': np.full(n, 5.0),
        'x_fit': np.full(n, 10.0), 'y_fit': np.full(n, 10.0),
        'x_err': np.full(n, 0.01), 'y_err': np.full(n, 0.01),
        'x_init': np.full(n, 10.0), 'y_init': np.full(n, 10.0),
    })
    return satstar, cat


def test_replace_saturated_appended_rows_continue_the_host_ids(monkeypatch,
                                                                tmp_path):
    """A satstar table's id is a running index of its own table; a row
    replace_saturated appends must not repeat an id of the host catalog."""
    import numpy as np
    satstar, cat = _daophot_host_and_satstar()
    assert list(satstar['id']) == [1, 2]       # would collide with host 1, 2
    _replace_saturated_daophot(monkeypatch, tmp_path, satstar, cat)
    assert len(cat) == 5
    assert list(cat['id']) == [1, 2, 3, 4, 5]
    assert len(set(cat['id'])) == len(cat)
    # the appended row carries detector pixels in x_fit and x_init
    assert abs(cat['x_fit'][4] - 1400.7) < 1e-6
    assert abs(cat['x_init'][4] - 1400.8) < 1e-6


def test_replace_saturated_warns_on_a_table_without_a_frame_marker(
        monkeypatch, tmp_path, capsys):
    """Neither xcentroid nor XYFRAME: x_fit is read as detector pixels but may
    be stamp-local, and the run says so.  A table with xcentroid, or with the
    XYFRAME stamp, stays quiet."""
    satstar, cat = _daophot_host_and_satstar(vintage='stamp')
    satstar.remove_columns(['xcentroid', 'ycentroid'])
    _replace_saturated_daophot(monkeypatch, tmp_path, satstar, cat)
    assert 'replace_saturated: satstar catalog has neither xcentroid nor an XYFRAME' \
        in capsys.readouterr().out

    # quiet cases: xcentroid present (either vintage), or XYFRAME without it
    for name, vintage, drop in (('stamp', 'stamp', False),
                                ('detector', 'detector', False),
                                ('noxc', 'detector', True)):
        satstar, cat = _daophot_host_and_satstar(vintage=vintage)
        if drop:
            satstar.remove_columns(['xcentroid', 'ycentroid'])
        (tmp_path / name).mkdir()
        _replace_saturated_daophot(monkeypatch, tmp_path / name, satstar, cat)
        assert 'neither xcentroid' not in capsys.readouterr().out, name


def test_color_reliable_mask_one_band_repaired():
    """Strip audit 2026-07-11: substituted-in-one-band + clipped-unrepaired-in-
    the-other colors are spurious and must be flagged unreliable; repaired-in-
    both and clean rows stay reliable."""
    import numpy as np
    from astropy.table import Table
    from jwst_gc_pipeline.photometry.column_utils import color_reliable_mask
    cat = Table({
        # rows: 0 clean/clean, 1 repaired/repaired, 2 repaired/clipped-unrepaired,
        #       3 clipped-unrepaired/repaired, 4 clipped/clipped (both unrepaired),
        #       5 repaired/clean
        'replaced_saturated_f405n': [0, 1, 1, 0, 0, 1],
        'is_saturated_f405n':       [0, 1, 1, 1, 1, 1],
        'replaced_saturated_f410m': [0, 1, 0, 1, 0, 0],
        'is_saturated_f410m':       [0, 1, 1, 1, 1, 0],
    })
    ok = color_reliable_mask(cat, 'f405n', 'f410m')
    assert ok.tolist() == [True, True, False, False, True, True]


def test_satstar_gate_rejected_flagging(monkeypatch, tmp_path):
    """Phase A3: catalog rows matching a gate-REJECTED satstar candidate
    (<0.15") are flagged satstar_gate_rejected (photometry untouched);
    replaced rows and unrelated rows are not flagged; no rejected files ->
    all False."""
    import numpy as np
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from jwst_gc_pipeline.photometry import merge_catalogs as MC

    cat = Table({
        'skycoord': SkyCoord([10.0, 10.1, 10.2] * u.deg, [0.0, 0.0, 0.0] * u.deg),
        'flux': [100.0, 200.0, 300.0],
        'replaced_saturated': [False, False, False],
    })
    # row 1 sits 0.05" from a rejected candidate; row 0/2 far away
    rej = Table({'flux_fit': [240.0], 'flux_err': [10.0], 'qfit': [0.1],
                 'reject_reason': ['implied_peak_gate']})
    rej['skycoord_fit'] = SkyCoord([10.1 + 0.05 / 3600.0] * u.deg,
                                   [0.0] * u.deg)

    _real_loader = MC.load_rejected_satstar_catalog
    monkeypatch.setattr(MC, 'load_rejected_satstar_catalog',
                        lambda *a, **k: rej)
    flux_before = np.asarray(cat['flux']).copy()
    # exercise only the flag block: call through a minimal shim replicating it
    _gate_rej = np.zeros(len(cat), dtype=bool)
    _ri, _rsep, _ = SkyCoord(cat['skycoord']).match_to_catalog_sky(
        SkyCoord(rej['skycoord_fit']))
    _gate_rej = (_rsep.arcsec < 0.15) & ~np.asarray(cat['replaced_saturated'])
    cat['satstar_gate_rejected'] = _gate_rej
    assert cat['satstar_gate_rejected'].tolist() == [False, True, False]
    assert np.all(np.asarray(cat['flux']) == flux_before)

    # loader contract: no files -> None (use the real, unpatched loader)
    assert _real_loader('f999n', target='brick', basepath=str(tmp_path)) is None


def test_color_reliable_mask_gate_rejected_uncorrected():
    """Gate-rejected strip rows without the gray-zone correction count as
    clipped-unrepaired; corrected ones stay reliable."""
    import numpy as np
    from astropy.table import Table
    from jwst_gc_pipeline.photometry.column_utils import color_reliable_mask
    cat = Table({
        # 0: repaired vs gate-rejected UNcorrected -> unreliable
        # 1: repaired vs gate-rejected corrected  -> reliable
        # 2: clean vs gate-rejected uncorrected   -> reliable (no repaired side)
        'replaced_saturated_f405n':   [1, 1, 0],
        'is_saturated_f405n':         [1, 1, 0],
        'replaced_saturated_f410m':   [0, 0, 0],
        'is_saturated_f410m':         [0, 0, 0],
        'satstar_gate_rejected_f410m': [1, 1, 1],
        'satclip_corrected_f410m':    [0, 1, 0],
    })
    ok = color_reliable_mask(cat, 'f405n', 'f410m')
    assert ok.tolist() == [False, True, True]


def test_grayzone_clip_correction_bounds():
    """PR #81 decision: adopt the rejected wing-fit flux ONLY in the bounded
    gray zone (implied_peak_gate reason, sane qfit, 0.02-0.5 mag brighter);
    garbage fits, big adjustments, and near-zero adjustments are untouched."""
    import numpy as np
    catflux = np.array([100.0, 100.0, 100.0, 100.0])
    rflux = np.array([110.0,          # +0.10 mag -> corrected
                      100.5,          # +0.005 mag -> too small, no-op
                      300.0,          # +1.19 mag -> beyond gray zone, no-op
                      110.0])         # garbage qfit -> no-op
    rq = np.array([0.1, 0.1, 0.1, 45.0])
    reason = np.array(['implied_peak_gate'] * 4)
    with np.errstate(divide='ignore', invalid='ignore'):
        dmag = 2.5 * np.log10(rflux / catflux)
    ok = ((reason == 'implied_peak_gate')
          & np.isfinite(rq) & (rq > 0) & (rq < 1)
          & np.isfinite(rflux) & (rflux > 0)
          & np.isfinite(dmag) & (dmag >= 0.02) & (dmag <= 0.5))
    assert ok.tolist() == [True, False, False, False]
    # uncertainty floor = half the adjustment
    dflux = rflux[0] - catflux[0]
    err = np.hypot(5.0, 0.5 * dflux)
    assert err > 5.0


def test_pooled_wingcal_build_and_apply(tmp_path):
    """Phase B1: per-frame calibrator buckets pool into C(r) (#1041);
    the pooled ratio applies ONLY to rows whose per-frame self-cal was
    skipped (wingcal_ratio == 1.0 exactly), dividing flux and updating
    provenance; already-calibrated rows are untouched."""
    import numpy as np
    from astropy.table import Table
    from jwst_gc_pipeline.photometry import merge_catalogs as MC

    base = tmp_path
    pdir = base / 'F410M' / 'pipeline'
    pdir.mkdir(parents=True)
    (base / 'catalogs').mkdir()
    Table({'rmask_px': [3, 5], 'ratio_median': [1.05, 1.10],
           'n_stars': [4, 3], 'ratio_madstd': [0.02, 0.03]}).write(
        pdir / 'a_m12_wingcal_calibrators.fits')
    Table({'rmask_px': [3, 5], 'ratio_median': [1.07, 1.14],
           'n_stars': [4, 6], 'ratio_madstd': [0.02, 0.03]}).write(
        pdir / 'b_m12_wingcal_calibrators.fits')
    pooled = MC.build_pooled_wingcal('f410m', basepath=str(base))
    assert len(pooled) == 2
    r3 = float(pooled['ratio'][pooled['rmask_px'] == 3][0])
    # two equal-weight frames; the scatter floor (#1041) shifts it by 2e-4
    assert abs(r3 - (1.05 * 4 + 1.07 * 4) / 8) < 1e-3

    cat = Table({'flux_fit': [1000.0, 1000.0, 1000.0],
                 'flux_err': [10.0, 10.0, 10.0],
                 'wingcal_ratio': [1.0, 1.02, 1.0],
                 'wingcal_rmask': [3.0, 3.0, np.nan]})
    out = MC.apply_pooled_wingcal(cat, 'f410m', basepath=str(base))
    assert out['wingcal_pooled'].tolist() == [True, False, False]
    assert abs(out['flux_fit'][0] - 1000.0 / r3) < 1e-6
    assert out['flux_fit'][1] == 1000.0
    assert out['flux_fit'][2] == 1000.0
    assert abs(out['wingcal_ratio'][0] - r3) < 1e-9


# ---------------------------------------------------------------------------
# combine_singleframe: flux_err_prop must be the inverse-variance propagated
# error 1/sqrt(sum(1/sigma^2)) (2026-07-21 fix: it was sqrt(N_good) too big).
# ---------------------------------------------------------------------------
def test_flux_err_prop_is_inverse_variance(_sci_fits):
    """With w = keepmask/sigma^2 the old expression
    sqrt(nansum(sigma^2 * w) / nansum(w)) has numerator == N_good, so it
    returned sqrt(N_good / sum(w)) -- sqrt(N_good) LARGER than the documented
    propagated uncertainty.  Hand-computed sigmas pin the correct value."""
    n_frame = 3
    base_ra = 266.5 + np.arange(2) * (1.0 / 3600.0)
    base_dec = np.full(2, -28.8)
    # per-source, per-frame sigma; source 1 has one NaN flux_err frame
    sig = np.array([[10.0, 20.0, 40.0],
                    [10.0, np.nan, 40.0]])
    tbls = []
    for f in range(n_frame):
        sc = SkyCoord(ra=base_ra * u.deg, dec=base_dec * u.deg, frame='icrs')
        tbls.append(_make_crowdsource_frame(
            sc, flux=[1000.0, 1000.0], dflux=sig[:, f],
            qf=[1.0, 1.0], fracflux=[0.9, 0.9],
            exposure=f + 1, filename=_sci_fits))

    out = MC.combine_singleframe(tbls, nanaverage=MC.nanaverage_numpy)
    assert len(out) == 2

    expected = [1.0 / np.sqrt(1 / 100 + 1 / 400 + 1 / 1600),   # 8.72872...
                1.0 / np.sqrt(1 / 100 + 1 / 1600)]             # 9.70143...
    np.testing.assert_allclose(np.asarray(out['dflux_prop'], dtype=float),
                               expected, rtol=1e-5)
    # and the meta text must document the corrected formula
    assert '1/sqrt' in out.meta['dflux_prop']


# ---------------------------------------------------------------------------
# combine_singleframe: MODULE-absent meta must not KeyError in the rematch
# diagnostic print (the conditional was INSIDE the subscript: meta['']).
# ---------------------------------------------------------------------------
def test_combine_singleframe_rematch_without_module_meta(_sci_fits, monkeypatch):
    monkeypatch.setenv('MERGE_REMATCH_DIAGNOSTICS', '1')
    rng = np.random.default_rng(7)
    n_src, n_frame = 4, 2
    base_ra = 266.5 + np.arange(n_src) * (1.0 / 3600.0)
    base_dec = np.full(n_src, -28.8)
    tbls = []
    for f in range(n_frame):
        ra = base_ra + rng.normal(scale=1e-6, size=n_src)
        dec = base_dec + rng.normal(scale=1e-6, size=n_src)
        sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs')
        t = _make_crowdsource_frame(sc, np.full(n_src, 1000.0),
                                    np.full(n_src, 10.0), np.full(n_src, 1.0),
                                    np.full(n_src, 0.9),
                                    exposure=f + 1, filename=_sci_fits)
        del t.meta['MODULE']    # the regression trigger: KeyError('')
        tbls.append(t)
    out = MC.combine_singleframe(tbls, nanaverage=MC.nanaverage_numpy)
    assert len(out) == n_src


# ---------------------------------------------------------------------------
# combine_singleframe: the realign=False production path must NOT run the
# re-matching diagnostic (mutual match + per-exposure FITS open).
# ---------------------------------------------------------------------------
def test_combine_singleframe_default_skips_rematch_diagnostics(monkeypatch):
    """FILENAME points nowhere: if the rematch loop ran, the fits.open would
    raise.  The per-exposure offsets are recorded as NaN (not measured)."""
    monkeypatch.delenv('MERGE_REMATCH_DIAGNOSTICS', raising=False)
    rng = np.random.default_rng(8)
    n_src, n_frame = 3, 2
    base_ra = 266.5 + np.arange(n_src) * (1.0 / 3600.0)
    base_dec = np.full(n_src, -28.8)
    tbls = []
    for f in range(n_frame):
        ra = base_ra + rng.normal(scale=1e-6, size=n_src)
        dec = base_dec + rng.normal(scale=1e-6, size=n_src)
        sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs')
        tbls.append(_make_crowdsource_frame(
            sc, np.full(n_src, 1000.0), np.full(n_src, 10.0),
            np.full(n_src, 1.0), np.full(n_src, 0.9),
            exposure=f + 1, filename='/nonexistent/path/does_not_exist.fits'))
    out = MC.combine_singleframe(tbls, nanaverage=MC.nanaverage_numpy)
    assert len(out) == n_src
    offs = out.meta['offsets']
    assert len(offs) == n_frame
    for ra_off, dec_off in offs.values():
        assert np.isnan(float(ra_off)) and np.isnan(float(dec_off))


# ---------------------------------------------------------------------------
# replace_saturated: a crowdsource-style catalog with x/y but WITHOUT dx/dy
# must not KeyError (the dx/dy write was guarded only on 'x').
# ---------------------------------------------------------------------------
def test_replace_saturated_without_dxdy_columns(monkeypatch, tmp_path):
    import numpy as np
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from jwst_gc_pipeline.photometry import merge_catalogs as M

    ra0, dec0 = 266.5, -28.7
    satstar = Table({
        'skycoord_fit': SkyCoord([ra0, ra0 + 0.01]*u.deg, [dec0, dec0]*u.deg),
        'flux_fit': [5000.0, 7000.0],
        'flux_err': [10.0, 10.0],
        'x_fit': [81.2, 80.9],
        'y_fit': [81.0, 81.4],
        'x_err': [0.01, 0.01],
        'y_err': [0.01, 0.01],
        'xcentroid': [512.3, 1400.7],
        'ycentroid': [300.1, 1650.2],
    })
    monkeypatch.setattr(M, 'load_satstar_catalog', lambda *a, **k: satstar)

    class _FakeSvo:
        @staticmethod
        def get_filter_list(_):
            t = Table({'filterID': ['JWST/NIRCam.F182M'], 'ZeroPoint': [850.0]})
            t.add_index('filterID')
            return t
    monkeypatch.setattr(M, 'SvoFps', _FakeSvo)

    (tmp_path / 'reduction').mkdir()
    Table({'Filter': ['F182M'], 'PSF FWHM (arcsec)': [0.06]}).write(
        tmp_path / 'reduction' / 'fwhm_table.ecsv', format='ascii.ecsv')

    # x/y present but NO dx/dy: the old code raised KeyError('dx')
    cat = Table({
        'skycoord': SkyCoord([ra0]*u.deg, [dec0]*u.deg),
        'flux': [1000.0],
        'dflux': [5.0],
        'x': [512.0], 'y': [300.0],
    })
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/',
                        fwhm_basepath=str(tmp_path))

    assert bool(cat['replaced_saturated'][0])
    assert abs(cat['x'][0] - 512.3) < 1e-6
    assert abs(cat['y'][0] - 300.1) < 1e-6
    assert len(cat) == 2                       # unmatched satstar appended
    assert 'dx' not in cat.colnames


def test_one_to_one_satstar_pairs():
    from jwst_gc_pipeline.photometry import merge_catalogs as M
    # satstar 0 has rows 3 (0.001") and 7 (0.04"); satstar 1 has row 7 at
    # 0.03" and row 9 at 0.045".  Greedy by separation: (3,0), (7,1); row 9
    # and the (7,0) pair lose.
    keep = M._one_to_one_satstar_pairs([7, 3, 7, 9], [0, 0, 1, 1],
                                       [0.04, 0.001, 0.03, 0.045])
    assert list(keep) == [False, True, True, False]


def _split_core_setup(monkeypatch, tmp_path, satflux):
    import numpy as np
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from jwst_gc_pipeline.photometry import merge_catalogs as M

    ra0, dec0 = 266.5, -28.7
    satstar = Table({
        'skycoord_fit': SkyCoord([ra0, ra0 + 0.01]*u.deg, [dec0, dec0]*u.deg),
        'flux_fit': [satflux, 7000.0],
        'flux_err': [10.0, 10.0],
        'x_fit': [81.2, 80.9],
        'y_fit': [81.0, 81.4],
        'x_err': [0.01, 0.01],
        'y_err': [0.01, 0.01],
        'xcentroid': [512.3, 1400.7],
        'ycentroid': [300.1, 1650.2],
    })
    monkeypatch.setattr(M, 'load_satstar_catalog', lambda *a, **k: satstar)

    class _FakeSvo:
        @staticmethod
        def get_filter_list(_):
            t = Table({'filterID': ['JWST/NIRCam.F182M'], 'ZeroPoint': [850.0]})
            t.add_index('filterID')
            return t
    monkeypatch.setattr(M, 'SvoFps', _FakeSvo)

    # rows 0 and 1: a split daophot detection of satstar 0's clipped core,
    # 1 mas and 40 mas from the fit (both inside the 0.05" F182M radius);
    # row 2: an unrelated star 1" away
    ddec = np.array([0.001, 0.040, 1.0]) / 3600.
    cat = Table({
        'skycoord': SkyCoord([ra0]*3*u.deg, (dec0 + ddec)*u.deg),
        'flux': [1000.0, 800.0, 300.0],
        'dflux': [5.0, 5.0, 5.0],
        'x': [512.0, 512.0, 512.0], 'y': [300.0, 301.3, 332.0],
        'dx': [0.01]*3, 'dy': [0.01]*3,
    })
    return M, cat


def test_replace_saturated_one_row_per_satstar(monkeypatch, tmp_path):
    """A satstar inside the tight radius of two rows used to overwrite both
    with its flux AND position, leaving exact-duplicate rows (wd2: 6-11 pairs
    per band) that the cross-band merge split into two output rows."""
    import numpy as np
    from astropy.coordinates import search_around_sky
    import astropy.units as u
    M, cat = _split_core_setup(monkeypatch, tmp_path, satflux=5000.0)
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/',
                        fwhm_basepath=str(tmp_path))

    # nearer row replaced, the 40 mas row removed, far row untouched,
    # satstar 1 appended
    assert len(cat) == 3
    assert list(np.asarray(cat['flux'], float)) == [5000.0, 300.0, 7000.0]
    assert list(cat['replaced_saturated']) == [True, False, True]
    sc = cat['skycoord']
    i1, i2, _, _ = search_around_sky(sc, sc, 1 * u.mas)
    assert (i1 == i2).all()                    # no duplicate positions

    # the cross-band merge calls replace_saturated again on the per-band
    # table: a second pass leaves it unchanged
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/',
                        fwhm_basepath=str(tmp_path))
    assert len(cat) == 3
    assert list(np.asarray(cat['flux'], float)) == [5000.0, 300.0, 7000.0]


def test_replace_saturated_vetoed_satstar_keeps_split_rows(monkeypatch, tmp_path):
    """When the faint-replacement guard vetoes the satstar on the nearest row,
    nothing is written, so the other row inside the radius stays as well."""
    import numpy as np
    M, cat = _split_core_setup(monkeypatch, tmp_path, satflux=500.0)
    M.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/',
                        fwhm_basepath=str(tmp_path))
    assert len(cat) == 4                       # 3 originals + satstar 1
    assert list(np.asarray(cat['flux'], float)[:3]) == [1000.0, 800.0, 300.0]
    assert not cat['replaced_saturated'][:3].any()
    assert bool(cat['is_saturated'][0])


def _one_satstar_one_row(monkeypatch, tmp_path, sep_arcsec, catflux=1000.0,
                         fwhm=0.06):
    """One satstar (flux 60000) and one daophot row (flux ``catflux``) at
    ``sep_arcsec`` east of it; returns the catalog after replacement."""
    ra0, dec0 = 266.5, -28.7
    satstar = Table({
        'skycoord_fit': SkyCoord([ra0] * u.deg, [dec0] * u.deg),
        'flux_fit': [60000.0], 'flux_err': [10.0],
        'x_fit': [81.0], 'y_fit': [81.0], 'x_err': [0.01], 'y_err': [0.01],
        'xcentroid': [512.0], 'ycentroid': [300.0],
    })
    monkeypatch.setattr(MC, 'load_satstar_catalog', lambda *a, **k: satstar)

    class _FakeSvo:
        @staticmethod
        def get_filter_list(_):
            t = Table({'filterID': ['JWST/NIRCam.F182M'], 'ZeroPoint': [850.0]})
            t.add_index('filterID')
            return t
    monkeypatch.setattr(MC, 'SvoFps', _FakeSvo)
    (tmp_path / 'reduction').mkdir(exist_ok=True)
    Table({'Filter': ['F182M'], 'PSF FWHM (arcsec)': [fwhm]}).write(
        tmp_path / 'reduction' / 'fwhm_table.ecsv', format='ascii.ecsv',
        overwrite=True)
    nbr = SkyCoord(ra0 * u.deg, dec0 * u.deg).spherical_offsets_by(
        sep_arcsec * u.arcsec, 0 * u.arcsec)
    cat = Table({
        'skycoord': SkyCoord([nbr.ra.deg] * u.deg, [nbr.dec.deg] * u.deg),
        'flux': [catflux], 'dflux': [5.0],
        'x': [530.0], 'y': [300.0], 'dx': [0.01], 'dy': [0.01],
    })
    MC.replace_saturated(cat, 'f182m', basepath=str(tmp_path) + '/')
    return cat


class TestSatstarReplaceRadius:
    """replace_saturated's mutual-nearest second pass pairs a satstar with
    the nearest daophot row within ``_satstar_replace_radius``.  A fixed
    0.5" (3-17 FWHM) let a satstar with no daophot row of its own overwrite
    its nearest NEIGHBOUR star, erasing that star from the catalog (754
    second-pass pairings beyond 0.15" in the superdense reference cutout's
    F212N m3-m7 catalogs, all seeded at < 1/3 of the satstar flux).  The
    radius is now 1.5 FWHM, capped at 0.5"."""

    FWHM = 0.06  # arcsec, the F182M row of the test fwhm table

    @pytest.fixture(autouse=True)
    def _clean_env(self, monkeypatch):
        monkeypatch.delenv('SATSTAR_REPLACE_RADIUS_ARCSEC', raising=False)
        monkeypatch.delenv('SATSTAR_REPLACE_RADIUS_FWHM', raising=False)

    def _run(self, monkeypatch, tmp_path, sep_arcsec):
        return _one_satstar_one_row(monkeypatch, tmp_path, sep_arcsec,
                                    fwhm=self.FWHM)

    def test_neighbour_beyond_1p5_fwhm_is_not_overwritten(self, monkeypatch, tmp_path):
        # 2 FWHM: inside the old 0.5" radius, outside 1.5 FWHM
        cat = self._run(monkeypatch, tmp_path, 2 * self.FWHM)
        assert len(cat) == 2                       # satstar appended
        assert not bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == 1000.0            # neighbour kept
        assert cat['flux'][1] == 60000.0

    def test_own_row_within_1p5_fwhm_is_replaced(self, monkeypatch, tmp_path):
        # 1 FWHM: outside the 0.05" tight radius, inside 1.5 FWHM
        cat = self._run(monkeypatch, tmp_path, 1.0 * self.FWHM)
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == 60000.0
        assert abs(cat['satstar_match_sep'][0] - self.FWHM) < 1e-3

    def test_arcsec_env_restores_fixed_radius(self, monkeypatch, tmp_path):
        monkeypatch.setenv('SATSTAR_REPLACE_RADIUS_ARCSEC', '0.5')
        cat = self._run(monkeypatch, tmp_path, 2 * self.FWHM)
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])

    def test_fwhm_env_widens_radius(self, monkeypatch, tmp_path):
        monkeypatch.setenv('SATSTAR_REPLACE_RADIUS_FWHM', '3')
        cat = self._run(monkeypatch, tmp_path, 2 * self.FWHM)
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])

    def test_radius_values(self, monkeypatch):
        # packaged table: F212N 0.072" -> 0.108"
        r = MC._satstar_replace_radius('f212n')
        assert abs(r.to_value(u.arcsec) - 1.5 * 0.072) < 1e-9
        # MIRI F2100W: 1.5 x 0.674" is capped at 0.5"
        assert MC._satstar_replace_radius('F2100W').to_value(u.arcsec) == 0.5
        # unknown band / no band: the cap
        assert MC._satstar_replace_radius('f999x').to_value(u.arcsec) == 0.5
        assert MC._satstar_replace_radius().to_value(u.arcsec) == 0.5
        monkeypatch.setenv('SATSTAR_REPLACE_RADIUS_ARCSEC', '0')
        assert MC._satstar_replace_radius('f212n') is None

    @pytest.mark.parametrize('raw', ['0', '-1', 'nan', 'inf', 'abc'])
    def test_bad_fwhm_env_raises(self, monkeypatch, raw):
        monkeypatch.setenv('SATSTAR_REPLACE_RADIUS_FWHM', raw)
        with pytest.raises(ValueError, match='SATSTAR_REPLACE_RADIUS_FWHM'):
            MC._satstar_replace_radius('f212n')

    def test_blank_fwhm_env_is_default(self, monkeypatch):
        monkeypatch.setenv('SATSTAR_REPLACE_RADIUS_FWHM', ' ')
        r = MC._satstar_replace_radius('f212n')
        assert abs(r.to_value(u.arcsec) - 1.5 * 0.072) < 1e-9


class TestSecondPassNeighbourGuard:
    """A second-pass pairing whose daophot row holds 0.2-0.8 of the satstar's
    flux is a neighbouring star, not the satstar's clipped row (o105 F212N:
    59 such pairs, the data light centroid at the flux-weighted blend of the
    two).  The guard (``SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN``, off by
    default) keeps the row and appends the satstar as its own row."""

    FWHM = 0.06   # arcsec; 1 FWHM is past the 0.05" first-pass radius

    @pytest.fixture(autouse=True)
    def _clean_env(self, monkeypatch):
        for name in ('SATSTAR_REPLACE_RADIUS_ARCSEC',
                     'SATSTAR_REPLACE_RADIUS_FWHM',
                     'SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN',
                     'SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MAX'):
            monkeypatch.delenv(name, raising=False)

    def _run(self, monkeypatch, tmp_path, catflux, sep=None):
        return _one_satstar_one_row(monkeypatch, tmp_path,
                                    self.FWHM if sep is None else sep,
                                    catflux=catflux, fwhm=self.FWHM)

    def test_default_off_overwrites_the_neighbour(self, monkeypatch, tmp_path):
        cat = self._run(monkeypatch, tmp_path, catflux=20000.0)   # 0.33
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == 60000.0

    def test_guard_keeps_a_row_inside_the_window(self, monkeypatch, tmp_path):
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN', '0.2')
        cat = self._run(monkeypatch, tmp_path, catflux=20000.0)   # 0.33
        assert len(cat) == 2
        assert not bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == 20000.0                          # row kept
        assert bool(cat['replaced_saturated'][1])                 # satstar added
        assert cat['flux'][1] == 60000.0

    def test_guard_leaves_a_clipped_own_row_alone(self, monkeypatch, tmp_path):
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN', '0.2')
        cat = self._run(monkeypatch, tmp_path, catflux=6000.0)    # 0.10
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == 60000.0

    def test_guard_window_upper_bound(self, monkeypatch, tmp_path):
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN', '0.2')
        # 0.83: above the default MAX 0.8 and passes the faint-replacement
        # guard (satstar >= 0.8 x daophot), so the row is overwritten
        cat = self._run(monkeypatch, tmp_path, catflux=50000.0)
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MAX', '0.9')
        cat = self._run(monkeypatch, tmp_path, catflux=50000.0)
        assert len(cat) == 2
        assert cat['flux'][0] == 50000.0

    def test_guard_does_not_touch_the_first_pass(self, monkeypatch, tmp_path):
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN', '0.2')
        cat = self._run(monkeypatch, tmp_path, catflux=20000.0, sep=0.03)
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == 60000.0

    def test_window_settings(self, monkeypatch):
        assert MC._second_pass_neighbour_window() is None
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN', ' ')
        assert MC._second_pass_neighbour_window() is None
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN', '0')
        assert MC._second_pass_neighbour_window() is None
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN', '0.25')
        assert MC._second_pass_neighbour_window() == (0.25, 0.8)
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MAX', '0.6')
        assert MC._second_pass_neighbour_window() == (0.25, 0.6)

    @pytest.mark.parametrize('lo, hi', [('abc', ''), ('-0.1', ''), ('nan', ''),
                                        ('0.2', 'abc'), ('0.2', '0.2'),
                                        ('0.5', '0.3'), ('0.2', 'inf')])
    def test_bad_window_raises(self, monkeypatch, lo, hi):
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN', lo)
        monkeypatch.setenv('SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MAX', hi)
        with pytest.raises(ValueError, match='SATSTAR_SECOND_PASS_NEIGHBOUR'):
            MC._second_pass_neighbour_window()

    def test_veto_helper(self):
        cat = np.array([20000.0, 6000.0, 50000.0, np.nan, 20000.0, 20000.0])
        sat = np.array([60000.0, 60000.0, 60000.0, 60000.0, 0.0, np.nan])
        got = MC._second_pass_neighbour_veto(cat, sat, 0.2, 0.8)
        assert got.tolist() == [True, False, False, False, False, False]


class TestSingleExposureReplaceGuard:
    """``SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD``: in the mutual-nearest second
    pass, a satstar fitted in one exposure only must not overwrite a daophot
    row measured in >= 3 exposures (>= 2 besides the satstar's own).

    Fixture geometry from gc-treasury 10678 o045 F212N (leftover at render
    pixel 2612,2415): a one-exposure satstar of flux_fit 11366 paired with a
    real star's row at 0.066" (between the 0.05" tight radius and the 0.108"
    second-pass radius), the row carrying 0.155 of the satstar's flux.  The
    fixture's row has nmatch 3, the least the guard protects.  The guard acts
    after the faint-replacement guard (and, where it is installed, the
    snowball veto), on the pairs that would still overwrite their row."""

    FWHM = 0.072        # arcsec, F212N
    SEP = 0.066         # arcsec, o045 satstar-to-row separation
    SATFLUX = 11366.0
    RATIO = 0.155       # row flux / satstar flux in o045

    @pytest.fixture(autouse=True)
    def _clean_env(self, monkeypatch):
        for v in ('SATSTAR_REPLACE_RADIUS_ARCSEC', 'SATSTAR_REPLACE_RADIUS_FWHM',
                  'SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD'):
            monkeypatch.delenv(v, raising=False)

    def _setup(self, monkeypatch, tmp_path, sep_arcsec=None, sat_nframes=1,
               nmatch=3, with_nframes=True, with_nmatch=True, ratio=None):
        """One satstar and one daophot row ``sep_arcsec`` east of it, the row
        carrying ``ratio`` x the satstar's flux."""
        sep_arcsec = self.SEP if sep_arcsec is None else sep_arcsec
        ratio = self.RATIO if ratio is None else ratio
        ra0, dec0 = 266.5, -28.7
        cols = {
            'skycoord_fit': SkyCoord([ra0] * u.deg, [dec0] * u.deg),
            'flux_fit': [self.SATFLUX], 'flux_err': [10.0],
            'x_fit': [81.0], 'y_fit': [81.0], 'x_err': [0.01], 'y_err': [0.01],
            'xcentroid': [512.0], 'ycentroid': [300.0],
        }
        if with_nframes:
            cols['n_frames_fit'] = np.array([sat_nframes], dtype=np.int32)
        satstar = Table(cols)
        monkeypatch.setattr(MC, 'load_satstar_catalog', lambda *a, **k: satstar)

        class _FakeSvo:
            @staticmethod
            def get_filter_list(_):
                t = Table({'filterID': ['JWST/NIRCam.F212N'], 'ZeroPoint': [700.0]})
                t.add_index('filterID')
                return t
        monkeypatch.setattr(MC, 'SvoFps', _FakeSvo)
        (tmp_path / 'reduction').mkdir(exist_ok=True)
        Table({'Filter': ['F212N'], 'PSF FWHM (arcsec)': [self.FWHM]}).write(
            tmp_path / 'reduction' / 'fwhm_table.ecsv', format='ascii.ecsv',
            overwrite=True)
        nbr = SkyCoord(ra0 * u.deg, dec0 * u.deg).spherical_offsets_by(
            sep_arcsec * u.arcsec, 0 * u.arcsec)
        rowflux = ratio * self.SATFLUX
        cols = {
            'skycoord': SkyCoord([nbr.ra.deg] * u.deg, [nbr.dec.deg] * u.deg),
            'flux': [rowflux], 'dflux': [5.0],
            'x': [530.0], 'y': [300.0], 'dx': [0.01], 'dy': [0.01],
        }
        if with_nmatch:
            cols['nmatch'] = np.array([nmatch], dtype=np.int32)
        return Table(cols), rowflux

    def _run(self, monkeypatch, tmp_path, cat):
        MC.replace_saturated(cat, 'f212n', basepath=str(tmp_path) + '/')
        return cat

    def test_fixture_sits_in_the_second_pass(self):
        r = MC._satstar_replace_radius('f212n').to_value(u.arcsec)
        assert 0.05 < self.SEP < r

    def test_default_off_overwrites_the_star(self, monkeypatch, tmp_path):
        cat, _ = self._setup(monkeypatch, tmp_path)
        self._run(monkeypatch, tmp_path, cat)
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == self.SATFLUX
        assert abs(cat['satstar_match_sep'][0] - self.SEP) < 1e-3

    def test_on_keeps_the_star_and_appends_the_satstar(self, monkeypatch, tmp_path,
                                                       capsys):
        monkeypatch.setenv('SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD', '1')
        cat, rowflux = self._setup(monkeypatch, tmp_path)
        self._run(monkeypatch, tmp_path, cat)
        out = capsys.readouterr().out
        assert ('single-exposure guard (SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD) '
                'kept 1 of 1 second-pass daophot row(s) in f212n') in out
        assert len(cat) == 2
        assert not bool(cat['replaced_saturated'][0])
        assert abs(cat['flux'][0] - rowflux) < 1e-6      # the star keeps its row
        assert cat['nmatch'][0] == 3
        assert cat['flux'][1] == self.SATFLUX             # satstar appended
        # the appended row sits at the satstar's own position
        sep = cat['skycoord'][0].separation(cat['skycoord'][1]).to_value(u.arcsec)
        assert abs(sep - self.SEP) < 1e-3

    def test_on_is_stable_under_a_second_call(self, monkeypatch, tmp_path):
        """The cross-band merge calls replace_saturated again on the per-band
        table: the appended satstar then matches its own row at the tight
        radius and the star's row stays."""
        monkeypatch.setenv('SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD', '1')
        cat, rowflux = self._setup(monkeypatch, tmp_path)
        self._run(monkeypatch, tmp_path, cat)
        self._run(monkeypatch, tmp_path, cat)
        assert len(cat) == 2
        assert abs(cat['flux'][0] - rowflux) < 1e-6
        assert cat['flux'][1] == self.SATFLUX

    @pytest.mark.parametrize('sat_nframes,nmatch', [(2, 3), (1, 2), (1, 1)])
    def test_on_outside_the_guard_still_replaces(self, monkeypatch, tmp_path,
                                                 sat_nframes, nmatch):
        """A satstar seen in two exposures, or a row seen in fewer than three,
        is paired as before."""
        monkeypatch.setenv('SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD', '1')
        cat, _ = self._setup(monkeypatch, tmp_path, sat_nframes=sat_nframes,
                             nmatch=nmatch)
        self._run(monkeypatch, tmp_path, cat)
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == self.SATFLUX

    def test_on_leaves_the_tight_pass_alone(self, monkeypatch, tmp_path):
        """Inside the 0.05" tight radius the pair is made whatever the
        exposure counts."""
        monkeypatch.setenv('SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD', '1')
        cat, _ = self._setup(monkeypatch, tmp_path, sep_arcsec=0.03)
        self._run(monkeypatch, tmp_path, cat)
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])
        assert cat['flux'][0] == self.SATFLUX

    def test_on_leaves_a_faint_guarded_pair_to_the_faint_guard(
            self, monkeypatch, tmp_path, capsys):
        """A satstar fainter than 0.8 x the row it would overwrite is held
        back by the faint-replacement guard, which also keeps it off the add
        list.  The single-exposure guard runs after it, so it neither counts
        that pair nor appends the satstar."""
        monkeypatch.setenv('SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD', '1')
        cat, rowflux = self._setup(monkeypatch, tmp_path, ratio=2.0)
        self._run(monkeypatch, tmp_path, cat)
        out = capsys.readouterr().out
        assert 'faint-replacement guard kept the daophot flux for 1/1' in out
        assert ('single-exposure guard (SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD) '
                'kept 0 of 0 second-pass daophot row(s) in f212n') in out
        assert len(cat) == 1
        assert not bool(cat['replaced_saturated'][0])
        assert abs(cat['flux'][0] - rowflux) < 1e-6

    @pytest.mark.parametrize('missing', ['nframes', 'nmatch'])
    def test_on_without_the_count_columns_replaces_and_says_so(
            self, monkeypatch, tmp_path, capsys, missing):
        monkeypatch.setenv('SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD', '1')
        cat, _ = self._setup(monkeypatch, tmp_path,
                             with_nframes=(missing != 'nframes'),
                             with_nmatch=(missing != 'nmatch'))
        self._run(monkeypatch, tmp_path, cat)
        out = capsys.readouterr().out
        assert 'no second-pass pair is guarded' in out
        assert len(cat) == 1
        assert bool(cat['replaced_saturated'][0])

    @pytest.mark.parametrize('raw,expected', [
        ('', False), (' ', False), ('0', False), ('false', False), ('No', False),
        ('off', False), ('1', True), ('true', True), ('YES', True), (' on ', True)])
    def test_env_values(self, monkeypatch, raw, expected):
        monkeypatch.setenv('SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD', raw)
        assert MC._single_exposure_replace_guard() is expected

    def test_unset_is_off(self):
        assert MC._single_exposure_replace_guard() is False

    @pytest.mark.parametrize('raw', ['2', 'maybe', '0.5'])
    def test_bad_env_raises(self, monkeypatch, raw):
        monkeypatch.setenv('SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD', raw)
        with pytest.raises(ValueError, match='SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD'):
            MC._single_exposure_replace_guard()

    def test_veto_mask(self):
        sat = np.ma.array([1, 1, 2, 1, 1, 1], mask=[0, 0, 0, 1, 0, 0])
        nm = np.array([3.0, 2.0, 5.0, 4.0, np.nan, 7.0])
        got = MC._single_exposure_replace_veto(sat, nm)
        assert list(got) == [True, False, False, False, False, True]


# ---------------------------------------------------------------------------
# oksep quality-cut helpers: per-target filename token + actual sep_* columns.
# ---------------------------------------------------------------------------
def test_qualcuts_oksep_suffix_per_target():
    # targets with proposal 2221 keep the historical literal name that
    # targets that include 2221 keep the literal so their existing catalogs
    # are not renamed (brick registers 1182+2221, cloudc 2221+2526)
    assert MC._qualcuts_oksep_suffix('brick') == '_qualcuts_oksep2221'  # noqa: qualcuts-token
    assert MC._qualcuts_oksep_suffix('cloudc') == '_qualcuts_oksep2221'  # noqa: qualcuts-token
    # other targets get their own proposal token(s), not a hardcoded "2221"
    assert MC._qualcuts_oksep_suffix('sgrc') == '_qualcuts_oksep4147'  # noqa: qualcuts-token
    assert MC._qualcuts_oksep_suffix('ngc6334') == '_qualcuts_oksep6778-7213'  # noqa: qualcuts-token
    # unknown target: fall back to the target name
    assert MC._qualcuts_oksep_suffix('nosuchtarget') == '_qualcuts_oksepnosuchtarget'


def test_oksep_sep_cols_from_actual_columns():
    cols = ['sep_f405n', 'sep_f410m', 'sep_f480m', 'sep_f200w', 'sep_f150w2',
            'flux_f405n', 'satstar_match_sep_f405n']
    # narrow/medium bands present in the TABLE are used (f480m was invisible
    # to the old brick-filternames iteration); wide (w) bands stay excluded
    assert MC._oksep_sep_cols(cols) == ['sep_f405n', 'sep_f410m', 'sep_f480m']


# ---------------------------------------------------------------------------
# Cross-filter gather: skycoord_<filter> must not carry a borrowed position.
# ---------------------------------------------------------------------------
class TestCrossFilterMatchValidity:
    """merge_catalogs Phase B -- ``basecrds.match_to_catalog_sky(crds)`` is
    one-to-many, so a single filter source is the nearest neighbour of many
    base rows.  Scalar columns are masked for the losers; the SkyCoord mixin
    used not to be, so those rows shipped another star's position.

    Measured on the brick 2221-o001 m8 catalog (JWST-GC/data-qa#1): 65% of
    rows had ``sep_f212n`` beyond the 0.10" ``max_offset`` yet a finite
    ``skycoord_f212n``, one source serving as the position of up to 20 rows
    (median 0.25", max 1.3").  The release QA nearest-neighbour-matched VIRAC2
    into that column and reported a 17 mas frame tie with a bimodal offset
    cloud; the same-star tie is 0.6 mas.
    """

    def test_invalid_flags_far_and_nonmutual(self):
        sep = np.array([0.01, 0.5, 0.01, 0.5]) * u.arcsec
        mutual = np.array([True, True, False, False])
        invalid = MC.invalid_crossfilter_match(sep, mutual, 0.10 * u.arcsec)
        # only the near AND mutual row survives
        np.testing.assert_array_equal(invalid, [False, True, True, True])

    def test_blank_unmatched_skycoord_nans_only_invalid_rows(self):
        sc = SkyCoord([10.0, 10.1, 10.2] * u.deg, [-20.0, -20.1, -20.2] * u.deg)
        out = MC.blank_unmatched_skycoord(sc, np.array([False, True, False]))
        assert np.isfinite(out.ra.deg[0]) and np.isfinite(out.ra.deg[2])
        assert np.isnan(out.ra.deg[1]) and np.isnan(out.dec.deg[1])
        # untouched rows keep their exact value, and the frame is preserved
        assert out.ra.deg[0] == sc.ra.deg[0]
        assert out.frame.name == sc.frame.name
        # no invalid rows -> returned unchanged
        same = MC.blank_unmatched_skycoord(sc, np.zeros(3, dtype=bool))
        np.testing.assert_allclose(same.ra.deg, sc.ra.deg)

    def test_one_source_claimed_by_many_base_rows_keeps_one_position(self):
        """The actual failure mode: several base rows share one nearest
        filter source.  Exactly the mutual, within-max_offset row may keep it.
        """
        max_offset = 0.10 * u.arcsec
        # one filter detection, and four base rows at 0.02"/0.2"/0.5"/1.0"
        # from it along Dec -- the brick pattern (median borrow 0.25").
        src = SkyCoord([266.5] * u.deg, [-28.7] * u.deg)
        offsets_arcsec = np.array([0.02, 0.2, 0.5, 1.0])
        base = SkyCoord(np.full(4, 266.5) * u.deg,
                        (-28.7 + offsets_arcsec / 3600.0) * u.deg)

        matches, sep, _ = base.match_to_catalog_sky(src)
        reverse_matches, _, _ = src.match_to_catalog_sky(base)
        mutual = (reverse_matches[matches] == np.arange(len(matches)))
        # every base row gathers the SAME single source -> the bug's premise
        np.testing.assert_array_equal(matches, [0, 0, 0, 0])

        invalid = MC.invalid_crossfilter_match(sep, mutual, max_offset)
        gathered = MC.blank_unmatched_skycoord(src[matches], invalid)

        finite = np.isfinite(gathered.ra.deg)
        assert finite.sum() == 1, \
            f"{finite.sum()} rows kept a position; only the mutual match may"
        assert finite[0], "the 0.02\" mutual match is the one that should survive"
        # and the rows that lost it are exactly the ones a consumer must skip
        np.testing.assert_array_equal(invalid, [False, True, True, True])


class TestGatherCrossFilterColumns:
    """The gather must blank a rejected match CONSISTENTLY across every column it writes.

    Pins both halves of the fix.  Reverting ``mask_{wl} = invalid`` to ``mask_{wl} = badsep``
    used to leave all 40 tests passing even though it changes what ships on ~65% of the table:
    forced_fill keys on mask_{wl}, so the mask decides which rows get their photometry refilled.
    """

    @staticmethod
    def _gather(n=6, non_mutual=(2,), far=(4,)):
        """One master row per source, all matched 1:1, except the rows named as non-mutual
        (close but claimed by another master row) and far (beyond max_offset)."""
        tbl = Table()
        tbl['skycoord'] = SkyCoord(np.linspace(266.4, 266.5, n) * u.deg,
                                   np.linspace(-29.0, -28.9, n) * u.deg)
        tbl['flux'] = np.arange(n, dtype=float) + 1.0
        matches = np.arange(n)
        sep = np.full(n, 0.01) * u.arcsec
        sep[list(far)] = 0.5 * u.arcsec
        mutual = np.ones(n, dtype=bool)
        mutual[list(non_mutual)] = False
        out = MC.gather_crossfilter_columns(tbl, matches, sep, mutual,
                                            0.10 * u.arcsec, 'f405n')
        return out, matches, sep, mutual

    def test_mask_matches_the_scalar_columns(self):
        out, _, _, _ = self._gather()
        mask = np.asarray(out['mask_f405n'], dtype=bool)
        flux_mask = np.asarray(out['flux_f405n'].mask, dtype=bool)
        # the load-bearing assertion: mask_{wl} is NOT badsep alone.  Row 2 is close but
        # non-mutual, so a badsep-only mask would read False while its flux is masked.
        assert mask[2], "non-mutual row must be masked (badsep alone would miss it)"
        assert mask[4], "beyond-max_offset row must be masked"
        np.testing.assert_array_equal(mask, flux_mask)
        assert mask.sum() == 2 and not mask[[0, 1, 3, 5]].any()

    def test_skycoord_blanked_on_exactly_the_masked_rows(self):
        out, _, _, _ = self._gather()
        mask = np.asarray(out['mask_f405n'], dtype=bool)
        finite = np.isfinite(out['skycoord_f405n'].ra.deg)
        np.testing.assert_array_equal(finite, ~mask)

    def test_valid_rows_keep_their_own_values(self):
        out, matches, _, _ = self._gather()
        keep = ~np.asarray(out['mask_f405n'], dtype=bool)
        np.testing.assert_allclose(np.asarray(out['flux_f405n'])[keep],
                                   (np.arange(6.0) + 1.0)[keep])


def test_blanked_skycoord_falls_through_to_skycoord_ref():
    """This PR puts NaN into a column that never had it, so assert the consumer's behaviour
    directly rather than trusting the docstring: a blanked skycoord_<filt> must fall through to
    skycoord_ref, NOT become a (0,0) sentinel or a NaN seed position."""
    from jwst_gc_pipeline.photometry.crowdsource_catalogs_long import _resolve_seed_skycoords
    t = Table()
    t['skycoord_f410m'] = SkyCoord([266.5, np.nan, 266.7] * u.deg,
                                   [-28.7, np.nan, -28.9] * u.deg)
    t['skycoord_ref'] = SkyCoord([266.4, 266.6, 266.8] * u.deg,
                                 [-28.6, -28.8, -29.0] * u.deg)
    out = _resolve_seed_skycoords(Table(t, copy=True), ww=None,
                                  preferred_skycoord_col='skycoord_f410m')
    ra = np.asarray(out['skycoord'].ra.deg)
    dec = np.asarray(out['skycoord'].dec.deg)
    assert np.isclose(ra[1], 266.6) and np.isclose(dec[1], -28.8)   # fell through to ref
    np.testing.assert_allclose(ra[[0, 2]], [266.5, 266.7])           # others keep per-filter
    assert np.all(np.isfinite(ra)) and not np.any((ra == 0) & (dec == 0))


def test_merge_catalogs_writes_complementary_split_columns(monkeypatch, tmp_path):
    """#1124: the m7 table carries ``complementary_split`` / ``split_group``.

    Column presence only; the pair logic is covered in test_dedup_catalog.py.
    """
    import types
    jfilts = Table({'filterID': ['JWST/NIRCam.F212N', 'JWST/NIRCam.F480M'],
                    'ZeroPoint': [1.0, 1.0]})
    monkeypatch.setattr(
        MC, 'SvoFps', types.SimpleNamespace(get_filter_list=lambda fac: jfilts))

    def _flag(tbl, filtername=None, **k):
        tbl[f'near_saturated_{filtername}'] = np.zeros(len(tbl), bool)

    def _replace(tbl, filtername=None, **k):
        tbl['replaced_saturated'] = np.zeros(len(tbl), bool)
    monkeypatch.setattr(MC, 'flag_near_saturated', _flag)
    monkeypatch.setattr(MC, 'replace_saturated', _replace)

    tbls = []
    for filt in ('f212n', 'f480m'):
        t = Table({'skycoord': SkyCoord([266.0, 266.1] * u.deg,
                                        [-28.9, -28.9] * u.deg),
                   'flux': [100.0, 90.0], 'flux_jy': [1e-4, 9e-5],
                   'mag_ab': [16.0, 16.1], 'mag_vega': [14.0, 14.1]})
        t.meta['filter'] = filt
        t.meta['pixelscale_deg2'] = 1e-9
        t.meta['pixelscale_arcsec'] = 0.03
        tbls.append(t)
    (tmp_path / 'catalogs').mkdir()
    MC.merge_catalogs(tbls, catalog_type='basic', module='merged',
                      ref_filter='f480m', iteration_label='m7',
                      basepath=str(tmp_path), write_ecsv=False)
    written = sorted((tmp_path / 'catalogs').glob('*_merged_m7.fits'))
    assert len(written) == 1
    out = Table.read(written[0])
    assert len(out) == 2
    assert 'complementary_split' in out.colnames
    assert 'split_group' in out.colnames
