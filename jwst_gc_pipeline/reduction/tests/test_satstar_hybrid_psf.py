"""Satstar fits use the same hybrid PSF as the unsaturated fits (#1208).

With ``PSF_EPSF_CORE_DIR`` set, ``get_psf_model`` hands the unsaturated fits an
ePSF core inside 10 px; ``get_psf`` (the satstar fits) returned plain STPSF, so
a step appeared at the saturation boundary for the small cores.  Synthetic
grids and cores only, as in ``photometry/tests/test_epsf_hybrid.py``: no stpsf
data, no network.
"""
import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.photometry import epsf_hybrid as eh
from jwst_gc_pipeline.photometry import satstar_cache
from jwst_gc_pipeline.photometry.tests.test_epsf_hybrid import _core, _stpsf_grid
from jwst_gc_pipeline.reduction import saturated_star_finding as ssf


def _header(instrume='NIRCAM', detector='NRCBLONG', filt='F480M', program='10678',
            module='B'):
    hdr = fits.Header()
    hdr['INSTRUME'] = instrume
    hdr['DETECTOR'] = detector
    hdr['FILTER'] = filt
    hdr['PUPIL'] = 'CLEAR'
    hdr['MODULE'] = module
    hdr['DATE-OBS'] = '2023-02-01'
    if program is not None:
        hdr['PROGRAM'] = program
    return hdr


@pytest.fixture
def env(tmp_path, monkeypatch):
    """A get_psf that runs without stpsf data, MAST or a token: the grid file
    exists (so the cache branch is taken) and ``load_stpsf_grid`` returns the
    synthetic STPSF grid."""
    st = _stpsf_grid()
    fake = type('FakePSFGen', (), {})
    monkeypatch.setattr(ssf.stpsf, 'NIRCam', fake, raising=False)
    monkeypatch.setattr(ssf.stpsf, 'MIRI', fake, raising=False)
    monkeypatch.setattr(ssf, 'get_fwhm', lambda header, instrument_replacement=None: (0.1, 2.0))
    monkeypatch.setattr(ssf, 'load_stpsf_grid', lambda fn: st)
    monkeypatch.setenv('HOME', str(tmp_path))
    (tmp_path / '.mast_api_token').write_text('token')
    psfs = tmp_path / 'psfs'
    psfs.mkdir()
    for name in ('nircam_nrcb5_f480m', 'nircam_nrcb5_f212n', 'nircam_nrcb1_f480m',
                 'miri_mirim_f770w'):
        (psfs / f'{name}_fovp512_samp2_npsf16.fits').write_text('fake')
        (psfs / f'{name}_fovp1024_samp2_npsf16.fits').write_text('fake')
    cores = tmp_path / 'cores'
    cores.mkdir()
    eh.write_epsf_core(cores / eh.epsf_core_filename('NRCB5', 'F480M'), _core(), 'NRCB5', 'F480M')
    monkeypatch.delenv(eh.EPSF_CORE_DIR_ENV, raising=False)
    monkeypatch.delenv(eh.ALLOW_OTHER_PROGRAM_ENV, raising=False)
    # These tests exercise the hybrid satstar path: no filter is skipped or
    # split unless a test says so (the default lists are tested on their own).
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SKIP_ENV, '')
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, '')
    monkeypatch.delenv(eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV, raising=False)
    monkeypatch.setattr(eh, '_APPLIED', {})
    monkeypatch.setattr(eh, '_HYBRID_CACHE', {})
    return dict(st=st, psfs=str(psfs), cores=str(cores))


def _get(env, header, fov_pixels=1024):
    return ssf.get_psf(header, path_prefix=env['psfs'], fov_pixels=fov_pixels)


def test_unset_returns_the_stpsf_grid_object(env):
    assert _get(env, _header()) is env['st']


def test_set_returns_the_hybrid(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    grid = _get(env, _header())
    assert grid is not env['st']
    assert grid.meta['epsf_core'].endswith('epsf_core_nrcb5_f480m.fits')
    # the wing is STPSF's
    assert np.array_equal(grid.data[:, 0, :], np.stack(
        [eh._stpsf_data_at(env['st'], x, y) for (x, y) in grid.grid_xypos])[:, 0, :])


def test_miri_header_is_untouched(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    grid = _get(env, _header(instrume='MIRI', detector='MIRIMAGE', filt='F770W',
                             module='MIRIMAGE'))
    assert grid is env['st']


def test_filter_without_a_core_keeps_stpsf(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    assert _get(env, _header(filt='F212N')) is env['st']


def test_detector_is_passed_when_the_grid_meta_lacks_it(env, monkeypatch):
    """With detector=None and no ``detector`` in the grid meta the core is
    skipped with a warning; the satstar path names the detector itself."""
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    meta = {k: v for k, v in dict(env['st'].meta).items() if k != 'detector'}
    from astropy.nddata import NDData
    from photutils.psf import GriddedPSFModel
    nodetector = GriddedPSFModel(NDData(np.asarray(env['st'].data), meta=meta))
    assert eh.grid_detector(nodetector) is None
    monkeypatch.setattr(ssf, 'load_stpsf_grid', lambda fn: nodetector)
    grid = _get(env, _header())
    assert grid is not nodetector and grid.meta['epsf_core']


def test_header_without_program_does_not_raise(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    grid = _get(env, _header(program=None))
    assert grid.meta['epsf_core']


def test_leading_zero_program_matches_the_core(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    assert _get(env, _header(program='010678')).meta['epsf_core']


def test_other_program_raises_unless_allowed(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    with pytest.raises(ValueError, match='built from program'):
        _get(env, _header(program='01182'))
    monkeypatch.setenv(eh.ALLOW_OTHER_PROGRAM_ENV, '1')
    with pytest.warns(UserWarning, match='using it anyway'):
        assert _get(env, _header(program='01182')).meta['epsf_core']


# -- provenance --------------------------------------------------------------

def test_provenance_is_limited_to_the_frames_detector(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    _get(env, _header())
    hdr = _header()
    meta = eh.psf_provenance_meta('F480M', detector=ssf._psf_provenance_detector(hdr))
    assert meta['PSFMODEL'] == 'STPSF+EPSFCORE'
    assert meta['EPSFSHA'] == eh.expected_psf_signature('F480M', 'NRCBLONG')
    # another detector's core is not recorded against this frame
    assert eh.psf_provenance_meta('F480M', detector='NRCA5')['PSFMODEL'] == 'STPSF'
    # no detector given: every detector applied in the process (unchanged behaviour)
    assert eh.psf_provenance_meta('F480M')['PSFMODEL'] == 'STPSF+EPSFCORE'


def test_provenance_detector_for_merged_module_is_none():
    assert ssf._psf_provenance_detector(_header(module='merged')) is None
    assert ssf._psf_provenance_detector(_header(detector='NRCALONG')) == 'NRCA5'
    assert ssf._psf_provenance_detector(_header(detector='NRCB1')) == 'NRCB1'


# -- expected_psf_signature ----------------------------------------------------

def test_expected_signature_empty_without_a_core(env, monkeypatch):
    assert eh.expected_psf_signature('F480M', 'NRCBLONG') == ''
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    assert eh.expected_psf_signature('F212N', 'NRCBLONG') == ''
    assert eh.expected_psf_signature('F480M', 'NRCA5') == ''


def test_expected_signature_is_the_core_sha(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    path = f"{env['cores']}/epsf_core_nrcb5_f480m.fits"
    sig = eh.expected_psf_signature('F480M', 'NRCBLONG')
    assert sig == eh._sha256(path)
    assert eh.expected_psf_signature('f480m', 'nrcb5') == sig
    eh.write_epsf_core(path, _core(dx=0.05), 'NRCB5', 'F480M')
    assert eh.expected_psf_signature('F480M', 'NRCBLONG') != sig


# -- cache check ---------------------------------------------------------------

def _frame(tmp_path, detector='NRCBLONG', filt='F480M', module='B'):
    fn = tmp_path / 'frame.fits'
    fits.PrimaryHDU(header=_header(detector=detector, filt=filt, module=module)).writeto(
        fn, overwrite=True)
    return str(fn)


def _cached(tmp_path, epsfsha=None, recov='off', split=False, substpsf=False):
    t = Table({'flux': [1.0, 2.0]})
    t.meta['SATRECOV'] = recov
    if epsfsha is not None:
        t.meta['EPSFSHA'] = epsfsha
    if split:
        t.meta['SATECSPL'] = True
    if substpsf:
        t.meta['SATECSUB'] = True
    t.write(tmp_path / 'frame_satstar_catalog.fits', overwrite=True)


@pytest.fixture
def cache_env(tmp_path, monkeypatch, env):
    import jwst_gc_pipeline.photometry.crowdsource_catalogs_long as CL
    monkeypatch.setenv('SATSTAR_SEED_CORE_DQ', '0')
    calls = {'n': 0}

    def _stub(filename, overwrite=True, recovery_signature=None, **kw):
        calls['n'] += 1
        # remove_saturated_stars stamps satstar_psf_provenance_meta: no
        # EPSFSHA for a filter whose satstar fit skips the core.
        _cached(tmp_path, epsfsha=eh.satstar_psf_signature('F480M', 'NRCBLONG') or None,
                recov=str(recovery_signature),
                split=eh.satstar_split_applies('F480M', 'NRCBLONG'),
                substpsf=eh.satstar_subtract_stpsf_applies('F480M', 'NRCBLONG'))
    monkeypatch.setattr(CL, 'remove_saturated_stars', _stub)
    return CL, calls, _frame(tmp_path)


@pytest.mark.parametrize('recov', ['off', None])
def test_stpsf_cache_is_kept_by_an_stpsf_run(tmp_path, cache_env, recov):
    CL, calls, fn = cache_env
    _cached(tmp_path)
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature=recov)
    assert calls['n'] == 0


@pytest.mark.parametrize('recov', ['off', None])
def test_stpsf_cache_is_refitted_by_a_hybrid_run(tmp_path, cache_env, monkeypatch, env, recov):
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    _cached(tmp_path)
    out = CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path),
                                          recovery_signature=recov)
    assert calls['n'] == 1
    assert out.meta['EPSFSHA'] == eh.expected_psf_signature('F480M', 'NRCBLONG')


def test_hybrid_cache_is_kept_by_a_hybrid_run_and_refitted_by_an_stpsf_run(
        tmp_path, cache_env, monkeypatch, env):
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    _cached(tmp_path, epsfsha=eh.expected_psf_signature('F480M', 'NRCBLONG'))
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off')
    assert calls['n'] == 0
    monkeypatch.delenv(eh.EPSF_CORE_DIR_ENV)
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off')
    assert calls['n'] == 1


def test_changed_core_file_invalidates_the_cache(tmp_path, cache_env, monkeypatch, env):
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    _cached(tmp_path, epsfsha=eh.expected_psf_signature('F480M', 'NRCBLONG'))
    eh.write_epsf_core(f"{env['cores']}/epsf_core_nrcb5_f480m.fits", _core(dx=0.05),
                       'NRCB5', 'F480M')
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off')
    assert calls['n'] == 1


def test_filter_without_a_core_keeps_its_cache_in_a_hybrid_run(
        tmp_path, cache_env, monkeypatch, env):
    CL, calls, _ = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    fn = _frame(tmp_path, filt='F212N')
    _cached(tmp_path)
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off')
    assert calls['n'] == 0


# -- adopt_existing (the m8 forced fill, #1284 / #1379) -------------------------

@pytest.mark.parametrize('cached_core', ['none', 'other'])
def test_adopt_existing_keeps_a_cache_fitted_with_another_core(
        tmp_path, cache_env, monkeypatch, env, capsys, cached_core):
    """m8 subtracts m7's satstar model under m7's star-only model.  An m7
    catalog fitted before #1331 (no EPSFSHA), or with an older core, is
    adopted as it is, not refitted under this run's core."""
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    assert eh.expected_psf_signature('F480M', 'NRCBLONG')
    _cached(tmp_path, epsfsha=None if cached_core == 'none' else 'f' * 64)
    out = CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path),
                                          recovery_signature='off',
                                          adopt_existing=True)
    assert calls['n'] == 0
    assert list(out['flux']) == [1.0, 2.0]
    assert 'Adopting satstar catalog frame_satstar_catalog.fits' in capsys.readouterr().out


def test_adopt_existing_is_off_by_default(tmp_path, cache_env, monkeypatch, env):
    """Every fitting phase keeps the #1331 check: a pre-#1331 catalog is
    refitted by a hybrid run unless the caller asks to adopt it."""
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    _cached(tmp_path)
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off')
    assert calls['n'] == 1


@pytest.mark.parametrize('kw', [
    {'overwrite': True},
    {'flux_overrides': {'a': 1.0}},
    {'flux_drops': ['a']},
])
def test_adopt_existing_is_not_forced_into_a_refit(tmp_path, cache_env, kw):
    """``overwrite`` (outside-FOV seeds) and the cross-frame overrides force
    a refit in a fitting phase.  The adopted products already carry what the
    phase that wrote them applied, so they are kept."""
    CL, calls, fn = cache_env
    _cached(tmp_path)
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off',
                                    adopt_existing=True, **kw)
    assert calls['n'] == 0


@pytest.mark.parametrize('kw', [
    {'overwrite': True},
    {'flux_overrides': {'a': 1.0}},
    {'flux_drops': ['a']},
])
def test_overwrite_and_cross_frame_overrides_force_a_refit_by_default(
        tmp_path, cache_env, kw):
    """The fitting-phase twin of the test above: without adopt_existing an
    otherwise valid cache is refitted."""
    CL, calls, fn = cache_env
    _cached(tmp_path)
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off',
                                    **kw)
    assert calls['n'] == 1


def test_adopt_existing_still_checks_the_recovery_config(tmp_path, cache_env, capsys):
    """Only the PSF-core check is relaxed: a catalog built under another
    saturated-core recovery config is a different fit and is rebuilt, with a
    warning that the rebuild writes over the adopted phase's products."""
    CL, calls, fn = cache_env
    _cached(tmp_path, recov='zf1_ramp0_dil3')
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off',
                                    adopt_existing=True)
    assert calls['n'] == 1
    out = capsys.readouterr().out
    assert 'WARNING: cannot adopt frame_satstar_catalog.fits' in out
    assert 'No adoptable satstar catalog' not in out


def test_adopt_existing_fits_when_there_is_nothing_to_adopt(tmp_path, cache_env, capsys):
    CL, calls, fn = cache_env
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off',
                                    adopt_existing=True)
    assert calls['n'] == 1
    assert 'No adoptable satstar catalog' in capsys.readouterr().out


# -- cross-phase content key -----------------------------------------------------

def _key(tmp_path, env_dict):
    fn = tmp_path / 'key_frame.fits'
    hdul = fits.HDUList([fits.PrimaryHDU(header=_header()),
                         fits.ImageHDU(np.ones((4, 4), dtype=np.float32), name='SCI'),
                         fits.ImageHDU(np.zeros((4, 4), dtype=np.uint32), name='DQ')])
    hdul.writeto(fn, overwrite=True)
    return satstar_cache.satstar_content_key(
        str(fn), path_prefix=str(tmp_path / 'nopsfs'), env=env_dict)


def test_content_key_sees_the_core(tmp_path, env):
    base = _key(tmp_path, {})
    # an unset variable, or one with no core for this frame, leaves the key alone
    assert _key(tmp_path, {eh.EPSF_CORE_DIR_ENV: str(tmp_path / 'empty')}) == base
    hyb_env = {eh.EPSF_CORE_DIR_ENV: env['cores'], eh.SATSTAR_EPSF_CORE_SPLIT_ENV: ''}
    hybrid = _key(tmp_path, hyb_env)
    assert hybrid != base
    # the default split fit of F480M (#1479) has a key of its own
    split = _key(tmp_path, {eh.EPSF_CORE_DIR_ENV: env['cores']})
    assert split not in (base, hybrid)
    # and the skip list gives F480M satstars STPSF: the core no longer changes
    # the key (a set SATSTAR_* variable is keyed on its own)
    skip = {eh.SATSTAR_EPSF_CORE_SKIP_ENV: 'F480M'}
    assert _key(tmp_path, {eh.EPSF_CORE_DIR_ENV: env['cores'], **skip}) == _key(tmp_path, skip)
    eh.write_epsf_core(f"{env['cores']}/epsf_core_nrcb5_f480m.fits", _core(dx=0.05),
                       'NRCB5', 'F480M')
    assert _key(tmp_path, hyb_env) != hybrid


def test_content_key_unchanged_when_no_core_applies(tmp_path):
    """The psf_core term is fed only when a core applies, so an STPSF key is
    exactly what it was before."""
    h = _header()
    assert satstar_cache._psf_core_signature(h, {}) == ''
    assert satstar_cache._psf_core_signature(h, {eh.EPSF_CORE_DIR_ENV: str(tmp_path)}) == ''
    assert satstar_cache._psf_core_signature(_header(instrume='MIRI'),
                                             {eh.EPSF_CORE_DIR_ENV: str(tmp_path)}) == ''


# Digest of the key for the frame built in ``test_stpsf_content_key_is_frozen``,
# computed with the code of #1196 (before the ``psf_core`` term existed) and
# identical on this branch.  Any change to what the key feeds for an STPSF run
# invalidates every cross-phase donor under SATSTAR_CROSS_PHASE_CACHE (one refit
# of every satstar catalogue, silently); if you change the key on purpose,
# recompute this value and say so in the PR.
_STPSF_KEY_DIGEST = '31221c8fd591aaf71cdee0c2d2157c7c'


def test_stpsf_content_key_is_frozen(tmp_path, env):
    """The key of an STPSF run is a fixed value, with the variable unset and
    with it set for a frame no core covers (a filter without a core, MIRI)."""
    hdr = _header()
    sci = np.arange(16, dtype=np.float32).reshape(4, 4) / 7.0
    dq = np.arange(16, dtype=np.uint32).reshape(4, 4)
    fn = tmp_path / 'frozen_crf.fits'
    fits.HDUList([fits.PrimaryHDU(header=hdr), fits.ImageHDU(sci, name='SCI'),
                  fits.ImageHDU(dq, name='DQ')]).writeto(fn)
    key = lambda e: satstar_cache.satstar_content_key(
        str(fn), path_prefix=str(tmp_path / 'nopsfs'), env=e)
    assert key({}) == _STPSF_KEY_DIGEST
    # a core directory that has no core for F480M/NRCBLONG leaves the key alone
    assert key({eh.EPSF_CORE_DIR_ENV: str(tmp_path / 'empty')}) == _STPSF_KEY_DIGEST
    # the skip list keeps this F480M frame's satstar fit STPSF, so the core
    # directory leaves its key alone (#1479; the set variable is keyed itself)
    skip = {eh.SATSTAR_EPSF_CORE_SKIP_ENV: 'F480M'}
    assert key({eh.EPSF_CORE_DIR_ENV: env['cores'], **skip}) == key(skip)
    # the core of this frame's filter and detector changes the key, split
    # (the F480M default) or not
    assert key({eh.EPSF_CORE_DIR_ENV: env['cores']}) != _STPSF_KEY_DIGEST
    assert key({eh.EPSF_CORE_DIR_ENV: env['cores'],
                eh.SATSTAR_EPSF_CORE_SPLIT_ENV: ''}) != _STPSF_KEY_DIGEST


# -- the writer stamps what the cache check expects ---------------------------

def test_remove_saturated_stars_stamps_the_signature_the_cache_expects(
        tmp_path, env, monkeypatch):
    """The real writer, with the fitter stubbed to apply the core: the
    catalog's EPSFSHA is the one ``load_or_make_satstar_catalog`` expects for
    the frame, whatever other detectors the process has fitted; an STPSF run
    stamps no EPSFSHA, which reads back as the expected ''."""
    import builtins
    import jwst_gc_pipeline.photometry.crowdsource_catalogs_long as CL
    fn = _frame(tmp_path)
    with fits.open(fn, mode='update') as hl:
        hl.append(fits.ImageHDU(np.zeros((8, 8), 'float32'), name='SCI'))
        hl.append(fits.ImageHDU(np.zeros((8, 8), 'int32'), name='DQ'))
    for attr in ('satstar_wingcal_measurements', 'satstar_rejected',
                 'satstar_model', 'satstar_resid', 'satstar_flagimg'):
        monkeypatch.delattr(builtins, attr, raising=False)

    def fit(fh, **kw):
        eh.maybe_apply_epsf_core(env['st'], 'NRCB5', 'F480M', program='10678')
        eh._APPLIED[('NRCA5', 'F480M')] = dict(path='other.fits', sha256='x' * 64,
                                               program='10678', r0=10.0, r1=12.0,
                                               shift_max_mpix=0.0)
        return Table({'flux_fit': [1.0]})
    monkeypatch.setattr(ssf, 'get_saturated_stars', fit)
    cat = fn.replace('.fits', '_satstar_catalog.fits')
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    ssf.remove_saturated_stars(fn, recovery_signature='off')
    meta = Table.read(cat).meta
    assert meta['PSFMODEL'] == 'STPSF+EPSFCORE'
    assert meta['EPSFSHA'] == CL._satstar_psf_signature(fn) != ''
    monkeypatch.delenv(eh.EPSF_CORE_DIR_ENV)
    monkeypatch.setattr(eh, '_APPLIED', {})
    monkeypatch.setattr(ssf, 'get_saturated_stars',
                        lambda fh, **kw: Table({'flux_fit': [1.0]}))
    ssf.remove_saturated_stars(fn, recovery_signature='off')
    meta = Table.read(cat).meta
    assert meta['PSFMODEL'] == 'STPSF' and 'EPSFSHA' not in meta
    assert CL._satstar_psf_signature(fn) == ''


# -- SATSTAR_EPSF_CORE_SKIP_FILTERS (satstar keeps STPSF for listed filters) --

@pytest.mark.parametrize('value,skipped', [
    ('F480M', True), ('f480m', True), (' F212N , F480M ', True), ('F212N', False),
    ('', False), (',', False)])
def test_skip_list_parsing(value, skipped):
    env = {eh.SATSTAR_EPSF_CORE_SKIP_ENV: value}
    assert eh.satstar_epsf_core_skipped('F480M', environ=env) is skipped
    assert eh.satstar_epsf_core_skipped('f480m', environ=env) is skipped


def test_skip_list_is_empty_by_default():
    # issue #1479: F480M is split by default (below), not skipped
    assert eh.SATSTAR_EPSF_CORE_SKIP_DEFAULT == ''
    for filt in ('F480M', 'F212N', 'F115W', 'F444W'):
        assert eh.satstar_epsf_core_skipped(filt, environ={}) is False


def test_skipped_filter_keeps_the_stpsf_grid_object(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SKIP_ENV, 'F480M')
    assert _get(env, _header()) is env['st']
    # nothing was applied for the satstar fit, so nothing is recorded for it
    assert ('NRCB5', 'F480M') not in eh._APPLIED


def test_skip_list_of_another_filter_leaves_the_hybrid(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SKIP_ENV, 'F212N')
    grid = _get(env, _header())
    assert grid is not env['st']
    assert grid.meta['epsf_core'].endswith('epsf_core_nrcb5_f480m.fits')


def test_skipped_satstar_provenance_ignores_a_core_applied_to_unsaturated_fits(
        env, monkeypatch):
    """The daophot fits of the same process apply the core to this detector
    (get_psf_model); the satstar record must still say STPSF."""
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    eh.maybe_apply_epsf_core(env['st'], 'NRCB5', 'F480M', program='10678')
    det = ssf._psf_provenance_detector(_header())
    assert eh.psf_provenance_meta('F480M', detector=det)['PSFMODEL'] == 'STPSF+EPSFCORE'
    assert eh.satstar_psf_provenance_meta('F480M', detector=det)['PSFMODEL'] == 'STPSF+EPSFCORE'
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SKIP_ENV, 'F480M')
    meta = eh.satstar_psf_provenance_meta('F480M', detector=det)
    assert meta['PSFMODEL'] == 'STPSF'
    assert meta['SATECSKP'] is True
    assert 'EPSFSHA' not in meta and 'EPSFCORE' not in meta
    assert meta['EPSFDIR'] == env['cores']
    assert all(len(k) <= 8 for k in meta)


def test_skipped_filter_signatures_are_empty(env, monkeypatch, tmp_path):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    sig = eh.expected_psf_signature('F480M', 'NRCBLONG')
    assert sig and eh.satstar_psf_signature('F480M', 'NRCBLONG') == sig
    assert satstar_cache._psf_core_signature(_header(), None) == sig
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SKIP_ENV, 'F480M')
    assert eh.satstar_psf_signature('F480M', 'NRCBLONG') == ''
    assert satstar_cache._psf_core_signature(_header(), None) == ''
    # the unsaturated fits' signature is unchanged
    assert eh.expected_psf_signature('F480M', 'NRCBLONG') == sig


def test_skipped_filter_keeps_an_stpsf_cache_in_a_hybrid_run(
        tmp_path, cache_env, monkeypatch, env):
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SKIP_ENV, 'F480M')
    _cached(tmp_path)
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off')
    assert calls['n'] == 0


def test_skipped_filter_refits_a_hybrid_cache(tmp_path, cache_env, monkeypatch, env):
    """A catalog fitted with the core (main 47419b35) is refitted once the
    filter is skipped, and the refit carries no EPSFSHA."""
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    _cached(tmp_path, epsfsha=eh.expected_psf_signature('F480M', 'NRCBLONG'))
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SKIP_ENV, 'F480M')
    out = CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path),
                                          recovery_signature='off')
    assert calls['n'] == 1
    assert 'EPSFSHA' not in out.meta


def test_remove_saturated_stars_stamps_stpsf_for_a_skipped_filter(tmp_path, env, monkeypatch):
    """The real writer in a hybrid run whose unsaturated fits applied the
    core to this detector: with F480M skipped, the satstar catalog says STPSF,
    carries no EPSFSHA, and the cache check expects exactly that."""
    import builtins
    import jwst_gc_pipeline.photometry.crowdsource_catalogs_long as CL
    fn = _frame(tmp_path)
    with fits.open(fn, mode='update') as hl:
        hl.append(fits.ImageHDU(np.zeros((8, 8), 'float32'), name='SCI'))
        hl.append(fits.ImageHDU(np.zeros((8, 8), 'int32'), name='DQ'))
    for attr in ('satstar_wingcal_measurements', 'satstar_rejected',
                 'satstar_model', 'satstar_resid', 'satstar_flagimg'):
        monkeypatch.delattr(builtins, attr, raising=False)

    def fit(fh, **kw):
        # the daophot fits of the process applied the core to NRCB5/F480M
        eh.maybe_apply_epsf_core(env['st'], 'NRCB5', 'F480M', program='10678')
        return Table({'flux_fit': [1.0]})
    monkeypatch.setattr(ssf, 'get_saturated_stars', fit)
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SKIP_ENV, 'F480M')
    ssf.remove_saturated_stars(fn, recovery_signature='off')
    meta = Table.read(fn.replace('.fits', '_satstar_catalog.fits')).meta
    assert meta['PSFMODEL'] == 'STPSF' and 'EPSFSHA' not in meta
    assert meta['SATECSKP'] is True
    assert CL._satstar_psf_signature(fn) == ''


# -- SATSTAR_EPSF_CORE_SPLIT_FILTERS (STPSF positions, hybrid fluxes; #1479) --

@pytest.mark.parametrize('value,split', [
    (None, True), ('F480M', True), (' f480m , F212N ', True), ('F212N', False),
    ('', False), (',', False)])
def test_split_list_parsing(value, split):
    env = {} if value is None else {eh.SATSTAR_EPSF_CORE_SPLIT_ENV: value}
    assert eh.satstar_epsf_core_split('F480M', environ=env) is split
    assert eh.satstar_epsf_core_split('f480m', environ=env) is split


def test_split_list_default_is_f480m():
    assert eh.SATSTAR_EPSF_CORE_SPLIT_DEFAULT == 'F480M'
    for filt, split in (('F480M', True), ('f480m', True), ('F212N', False),
                        ('F115W', False), ('F444W', False)):
        assert eh.satstar_epsf_core_split(filt, environ={}) is split


def test_skip_list_wins_over_the_split_list():
    env = {eh.SATSTAR_EPSF_CORE_SKIP_ENV: 'F480M', eh.SATSTAR_EPSF_CORE_SPLIT_ENV: 'F480M'}
    assert eh.satstar_epsf_core_skipped('F480M', environ=env)
    assert not eh.satstar_epsf_core_split('F480M', environ=env)


def test_split_applies_only_where_a_core_does(env):
    on = {eh.EPSF_CORE_DIR_ENV: env['cores'],
          eh.SATSTAR_EPSF_CORE_SPLIT_ENV: 'F480M,F212N'}
    assert eh.satstar_split_applies('F480M', 'NRCBLONG', environ=on)
    # the fixture has a core for NRCB5/F480M only
    assert not eh.satstar_split_applies('F212N', 'NRCBLONG', environ=on)
    assert not eh.satstar_split_applies('F480M', 'NRCB1', environ=on)
    assert not eh.satstar_split_applies(
        'F480M', 'NRCBLONG', environ={eh.SATSTAR_EPSF_CORE_SPLIT_ENV: 'F480M'})


def test_split_active_reads_the_frame_header(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, 'F480M')
    assert ssf.satstar_epsf_split_active(_header())
    assert not ssf.satstar_epsf_split_active(_header(filt='F212N'))
    assert not ssf.satstar_epsf_split_active(_header(module='merged'))
    assert not ssf.satstar_epsf_split_active(_header(instrume='MIRI'))
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, '')
    assert not ssf.satstar_epsf_split_active(_header())


def test_split_position_grid_is_the_stpsf_grid(env, monkeypatch):
    """``get_psf(apply_core=False)`` gives the split's position fit the STPSF
    grid of a hybrid run; the default call still gives the hybrid."""
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, 'F480M')
    assert _get(env, _header()) is not env['st']
    assert ssf.get_psf(_header(), path_prefix=env['psfs'], fov_pixels=1024,
                       apply_core=False) is env['st']


def test_split_satstar_provenance(env, monkeypatch):
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    eh.maybe_apply_epsf_core(env['st'], 'NRCB5', 'F480M', program='10678')
    det = ssf._psf_provenance_detector(_header())
    assert 'SATECSPL' not in eh.satstar_psf_provenance_meta('F480M', detector=det)
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, 'F480M')
    meta = eh.satstar_psf_provenance_meta('F480M', detector=det)
    assert meta['PSFMODEL'] == 'STPSF+EPSFCORE' and meta['SATECSPL'] is True
    assert meta['EPSFSHA'] == eh.expected_psf_signature('F480M', 'NRCBLONG')
    # the merged module is never split
    assert 'SATECSPL' not in eh.satstar_psf_provenance_meta('F480M', detector=None)


def test_split_refits_a_hybrid_cache_and_keeps_its_own(tmp_path, cache_env, monkeypatch, env):
    """A catalog fitted with the core and a free position (main 47419b35) is
    refitted once F480M is split; the split catalog is then kept, and a
    plain-hybrid run refits it."""
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    sha = eh.expected_psf_signature('F480M', 'NRCBLONG')
    _cached(tmp_path, epsfsha=sha)
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, 'F480M')
    out = CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path),
                                          recovery_signature='off')
    assert calls['n'] == 1
    assert out.meta['SATECSPL'] is True and out.meta['EPSFSHA'] == sha
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off')
    assert calls['n'] == 1
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, '')
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path), recovery_signature='off')
    assert calls['n'] == 2


def test_adopt_existing_keeps_a_cache_fitted_before_the_split(
        tmp_path, cache_env, monkeypatch, env, capsys):
    """m8 subtracts what m7 fitted: an m7 hybrid catalog without the split is
    adopted as it is, and the log says so although its core is this run's."""
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, 'F480M')
    _cached(tmp_path, epsfsha=eh.expected_psf_signature('F480M', 'NRCBLONG'))
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path),
                                    recovery_signature='off', adopt_existing=True)
    assert calls['n'] == 0
    out = capsys.readouterr().out
    assert 'Adopting satstar catalog frame_satstar_catalog.fits' in out
    assert 'split fit False;' in out and 'this run splits: True' in out


def test_adopt_existing_is_quiet_for_a_matching_cache(
        tmp_path, cache_env, monkeypatch, env, capsys):
    """A catalog fitted with this run's core and split is adopted silently."""
    CL, calls, fn = cache_env
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, 'F480M')
    _cached(tmp_path, epsfsha=eh.expected_psf_signature('F480M', 'NRCBLONG'), split=True)
    CL.load_or_make_satstar_catalog(fn, path_prefix=str(tmp_path),
                                    recovery_signature='off', adopt_existing=True)
    assert calls['n'] == 0
    assert 'Adopting' not in capsys.readouterr().out


def test_remove_saturated_stars_stamps_the_split_the_cache_expects(
        tmp_path, env, monkeypatch):
    import builtins
    import jwst_gc_pipeline.photometry.crowdsource_catalogs_long as CL
    fn = _frame(tmp_path)
    with fits.open(fn, mode='update') as hl:
        hl.append(fits.ImageHDU(np.zeros((8, 8), 'float32'), name='SCI'))
        hl.append(fits.ImageHDU(np.zeros((8, 8), 'int32'), name='DQ'))
    for attr in ('satstar_wingcal_measurements', 'satstar_rejected',
                 'satstar_model', 'satstar_resid', 'satstar_flagimg'):
        monkeypatch.delattr(builtins, attr, raising=False)

    def fit(fh, **kw):
        eh.maybe_apply_epsf_core(env['st'], 'NRCB5', 'F480M', program='10678')
        return Table({'flux_fit': [1.0]})
    monkeypatch.setattr(ssf, 'get_saturated_stars', fit)
    monkeypatch.setenv(eh.EPSF_CORE_DIR_ENV, env['cores'])
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, 'F480M')
    ssf.remove_saturated_stars(fn, recovery_signature='off')
    meta = Table.read(fn.replace('.fits', '_satstar_catalog.fits')).meta
    assert meta['PSFMODEL'] == 'STPSF+EPSFCORE' and meta['SATECSPL'] is True
    assert meta['EPSFSHA'] == CL._satstar_psf_signature(fn)
    assert CL._satstar_psf_split(fn) is True
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SPLIT_ENV, '')
    assert CL._satstar_psf_split(fn) is False


def test_content_key_psf_core_term_marks_the_split(env):
    """The cross-phase key's psf_core term: the core's sha, with ``;split``
    for a split fit; the merged module is never split.  (Keys compared across
    environments also differ through the set SATSTAR_* variables, so the term
    is checked on its own.)"""
    core = {eh.EPSF_CORE_DIR_ENV: env['cores']}
    sha = eh.expected_psf_signature('F480M', 'NRCBLONG', environ=core)
    assert sha
    assert satstar_cache._psf_core_signature(_header(), core) == sha + ';split'
    assert satstar_cache._psf_core_signature(
        _header(), {**core, eh.SATSTAR_EPSF_CORE_SPLIT_ENV: ''}) == sha
    assert satstar_cache._psf_core_signature(_header(module='merged'), core) == sha


# -- SATSTAR_EPSF_CORE_SUBTRACT_STPSF_FILTERS (the image a split fit subtracts) --

def _substpsf_env(env, **extra):
    return {eh.EPSF_CORE_DIR_ENV: env['cores'], eh.SATSTAR_EPSF_CORE_SPLIT_ENV: 'F480M',
            eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV: 'F480M', **extra}


@pytest.mark.parametrize('value,on', [
    (None, False), ('', False), (',', False), ('F212N', False),
    ('F480M', True), (' f480m , F212N ', True)])
def test_subtract_stpsf_list_parsing(env, value, on):
    e = _substpsf_env(env)
    del e[eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV]
    if value is not None:
        e[eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV] = value
    assert eh.satstar_subtract_stpsf_applies('F480M', 'NRCBLONG', environ=e) is on
    assert eh.satstar_subtract_stpsf_applies('f480m', 'nrcb5', environ=e) is on


def test_subtract_stpsf_needs_a_split_fit(env):
    """Without a core, without the split, with the filter skipped or on a
    detector without a core there is no STPSF flux beside a hybrid one."""
    assert eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_DEFAULT == ''
    on = _substpsf_env(env)
    applies = lambda e, det='NRCBLONG': eh.satstar_subtract_stpsf_applies('F480M', det, environ=e)
    assert applies(on)
    assert not applies({k: v for k, v in on.items() if k != eh.EPSF_CORE_DIR_ENV})
    assert not applies({**on, eh.SATSTAR_EPSF_CORE_SPLIT_ENV: ''})
    assert not applies({**on, eh.SATSTAR_EPSF_CORE_SKIP_ENV: 'F480M'})
    assert not applies(on, det='NRCB1')


def test_subtract_stpsf_active_reads_the_frame_header(env):
    on = _substpsf_env(env)
    assert ssf.satstar_subtract_stpsf_active(_header(), environ=on)
    assert not ssf.satstar_subtract_stpsf_active(_header(filt='F212N'), environ=on)
    assert not ssf.satstar_subtract_stpsf_active(_header(module='merged'), environ=on)
    assert not ssf.satstar_subtract_stpsf_active(_header(instrume='MIRI'), environ=on)
    off = {**on, eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV: ''}
    assert not ssf.satstar_subtract_stpsf_active(_header(), environ=off)


def _set(monkeypatch, e):
    for k, v in e.items():
        monkeypatch.setenv(k, v)


def test_subtract_stpsf_provenance(env, monkeypatch):
    e = _substpsf_env(env)
    _set(monkeypatch, e)
    eh.maybe_apply_epsf_core(env['st'], 'NRCB5', 'F480M', program='10678')
    det = ssf._psf_provenance_detector(_header())
    meta = eh.satstar_psf_provenance_meta('F480M', detector=det)
    # the catalog fluxes are still the hybrid's
    assert meta['PSFMODEL'] == 'STPSF+EPSFCORE' and meta['EPSFSHA']
    assert meta['SATECSPL'] is True and meta['SATECSUB'] is True
    assert 'SATECSUB' not in eh.satstar_psf_provenance_meta('F480M', detector=None)
    for name in (eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV, eh.SATSTAR_EPSF_CORE_SPLIT_ENV):
        monkeypatch.setenv(name, '')
        assert 'SATECSUB' not in eh.satstar_psf_provenance_meta('F480M', detector=det)


def test_subtract_stpsf_refits_a_split_cache_and_keeps_its_own(
        tmp_path, cache_env, monkeypatch, env, capsys):
    CL, calls, fn = cache_env
    e = _substpsf_env(env)
    del e[eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV]
    _set(monkeypatch, e)
    load = lambda **kw: CL.load_or_make_satstar_catalog(
        fn, path_prefix=str(tmp_path), recovery_signature='off', **kw)
    _cached(tmp_path, epsfsha=eh.expected_psf_signature('F480M', 'NRCBLONG'), split=True)
    # the switch unset: a split catalog written before it existed is kept
    load()
    assert calls['n'] == 0
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV, 'F480M')
    # m8 takes the products as m7 wrote them, and says that they differ
    capsys.readouterr()
    load(adopt_existing=True)
    assert calls['n'] == 0
    assert ('subtracted the STPSF model: False, this run would: True'
            in capsys.readouterr().out)
    out = load()
    assert calls['n'] == 1 and out.meta['SATECSUB'] is True
    assert 'or STPSF subtraction False != True' in capsys.readouterr().out
    load()
    assert calls['n'] == 1
    monkeypatch.setenv(eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV, '')
    assert 'SATECSUB' not in load().meta
    assert calls['n'] == 2


def test_content_key_psf_core_term_marks_the_stpsf_subtraction(env):
    on = _substpsf_env(env)
    sha = eh.expected_psf_signature('F480M', 'NRCBLONG', environ=on)
    sig = lambda e, **h: satstar_cache._psf_core_signature(_header(**h), e)
    assert sig(on) == sha + ';split;substpsf'
    assert sig({**on, eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV: ''}) == sha + ';split'
    assert sig({**on, eh.SATSTAR_EPSF_CORE_SPLIT_ENV: ''}) == sha
    assert sig(on, module='merged') == sha


def test_cache_check_expects_the_stpsf_subtraction_only_for_a_split_frame(
        tmp_path, env, monkeypatch):
    """``_satstar_subtract_stpsf`` follows ``_satstar_psf_split``: a merged-module
    frame is never split, so its catalog never carries SATECSUB."""
    import jwst_gc_pipeline.photometry.crowdsource_catalogs_long as CL
    on = _substpsf_env(env)
    assert CL._satstar_subtract_stpsf(_frame(tmp_path), environ=on) is True
    assert CL._satstar_subtract_stpsf(
        _frame(tmp_path), environ={**on, eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV: ''}) is False
    merged = _frame(tmp_path, module='merged')
    assert CL._satstar_psf_split(merged, environ=on) is False
    assert CL._satstar_subtract_stpsf(merged, environ=on) is False


@pytest.mark.parametrize('switch', ['', 'F480M'])
def test_model_and_residual_images_say_which_model_was_subtracted(
        tmp_path, env, monkeypatch, switch):
    """SATECSUB on the catalog and on both images with the switch on; on none
    of them, as before, without it."""
    import builtins
    fn = _frame(tmp_path)
    with fits.open(fn, mode='update') as hl:
        hl.append(fits.ImageHDU(np.zeros((8, 8), 'float32'), name='SCI'))
        hl.append(fits.ImageHDU(np.zeros((8, 8), 'int32'), name='DQ'))
    for attr in ('satstar_wingcal_measurements', 'satstar_rejected', 'satstar_flagimg'):
        monkeypatch.delattr(builtins, attr, raising=False)

    def fit(fh, **kw):
        eh.maybe_apply_epsf_core(env['st'], 'NRCB5', 'F480M', program='10678')
        for attr in ('satstar_model', 'satstar_resid'):
            monkeypatch.setattr(builtins, attr, np.zeros((8, 8), 'float32'), raising=False)
        return Table({'flux_fit': [1.0]})
    monkeypatch.setattr(ssf, 'get_saturated_stars', fit)
    _set(monkeypatch, {**_substpsf_env(env), eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV: switch})
    ssf.remove_saturated_stars(fn, recovery_signature='off')
    out = lambda kind: fn.replace('.fits', f'_satstar_{kind}.fits')
    assert Table.read(out('catalog')).meta.get('SATECSUB', False) is bool(switch)
    for kind in ('model', 'residual'):
        header = fits.getheader(out(kind))
        assert ('SATECSUB' in header) is bool(switch), kind
        assert header.get('SATECSUB', False) is bool(switch), kind


STAR = (101.3, 98.6)     # detector px
STAR_FLUX = 2.0e6
STAR2 = (150.7, 130.2)   # 59 px from STAR: clear of its wings, with STAR in its fit cutout
STAR2_FLUX = 8.0e5


def _saturated_star_frame(tmp_path, st, stars=((STAR, STAR_FLUX, 4),)):
    """A 200x200 NRCBLONG F480M frame with ``stars`` ``((x, y), flux, radius)``
    drawn from the STPSF grid ``st`` on a background of 1, saturated (NaN)
    within ``radius`` px."""
    n = 200
    yy, xx = np.mgrid[0:n, 0:n].astype(float)
    star = sum(st.evaluate(xx, yy, flux, *pos) for pos, flux, _r in stars)
    rng = np.random.default_rng(4)
    err = np.sqrt(0.05 ** 2 + np.clip(star, 0, None) * 0.01)
    sci = 1.0 + star + rng.normal(size=star.shape) * err
    satur = np.any([np.hypot(xx - pos[0], yy - pos[1]) < rad for pos, _f, rad in stars], axis=0)
    sci[satur] = np.nan
    dq = np.zeros((n, n), dtype=np.uint32)
    dq[satur] = 2                                   # SATURATED
    hdr = _header()
    hdr['TELESCOP'], hdr['CHANNEL'] = 'JWST', 'LONG'
    wcs = fits.Header({'CTYPE1': 'RA---TAN', 'CTYPE2': 'DEC--TAN', 'CRPIX1': 100,
                       'CRPIX2': 100, 'CRVAL1': 266.4, 'CRVAL2': -28.9,
                       'CDELT1': -1.75e-5, 'CDELT2': 1.75e-5, 'BUNIT': 'MJy/sr'})
    return fits.HDUList([
        fits.PrimaryHDU(header=hdr), fits.ImageHDU(sci, header=wcs, name='SCI'),
        fits.ImageHDU(np.where(satur, np.nan, err), name='ERR'),
        fits.ImageHDU(dq, name='DQ'),
        fits.ImageHDU(np.where(satur, np.nan, err ** 2), name='VAR_POISSON')])


def _fit_frame(tmp_path, env, monkeypatch, switch, **frame):
    """``get_saturated_stars`` on the frame; the catalog and the model image."""
    import builtins
    e = _substpsf_env(env)
    e[eh.SATSTAR_EPSF_CORE_SUBTRACT_STPSF_ENV] = switch
    _set(monkeypatch, e)
    for attr in ('satstar_model', 'satstar_resid', 'satstar_table', 'satstar_flagimg',
                 'satstar_rejected', 'satstar_wingcal_measurements'):
        monkeypatch.delattr(builtins, attr, raising=False)
    tab = ssf.get_saturated_stars(_saturated_star_frame(tmp_path, env['st'], **frame),
                                  path_prefix=env['psfs'], plot=False)
    return tab, np.array(builtins.satstar_model), np.array(builtins.satstar_resid)


def test_get_saturated_stars_subtracts_stpsf_only_when_asked(tmp_path, env, monkeypatch):
    """The whole fit of one frame, switch off and on.  The catalog is the same
    in every fitted number; the model image is hybrid x flux_fit without the
    switch and STPSF x flux_fit_posfit with it."""
    off, model_off, resid_off = _fit_frame(tmp_path, env, monkeypatch, '')
    on, model_on, resid_on = _fit_frame(tmp_path, env, monkeypatch, 'F480M')
    assert len(off) == len(on) == 1
    for col in ('x_fit', 'y_fit', 'flux_fit', 'flux_fit_posfit', 'flux_err', 'qfit',
                'sidelobe_resid_sigma', 'ssr_ratio'):
        assert float(on[col][0]) == float(off[col][0]), col
    x, y = float(on['x_fit'][0]), float(on['y_fit'][0])
    assert np.hypot(x - STAR[0], y - STAR[1]) < 0.05
    posfit = float(on['flux_fit_posfit'][0])
    assert posfit == pytest.approx(STAR_FLUX, rel=0.02)
    yy, xx = np.mgrid[0:200, 0:200].astype(float)
    hybrid = ssf.get_psf(_header(), path_prefix=env['psfs'], fov_pixels=1024)
    assert hybrid is not env['st']
    render = lambda grid, f: np.maximum(grid.evaluate(xx, yy, f, x, y), 0)
    raw = float(on['flux_fit_raw'][0]) if 'flux_fit_raw' in on.colnames else float(on['flux_fit'][0])
    near = np.hypot(xx - STAR[0], yy - STAR[1]) < 25
    np.testing.assert_allclose(model_off[near], render(hybrid, raw)[near], rtol=1e-6)
    np.testing.assert_allclose(model_on[near], render(env['st'], posfit)[near], rtol=1e-6)
    # the star is STPSF: only that model subtracts it to the noise
    ring = (np.hypot(xx - STAR[0], yy - STAR[1]) > 5) & (np.hypot(xx - STAR[0], yy - STAR[1]) < 10)
    assert np.std(resid_on[ring]) < 0.5 * np.std(resid_off[ring])


@pytest.mark.parametrize('switch', ['', 'F480M'])
def test_a_later_star_is_fitted_on_the_data_minus_the_model_that_is_written(
        tmp_path, env, monkeypatch, switch):
    """The image handed to the second star's fit has the first star taken out
    with the same model as the written one: hybrid x its flux without the
    switch, STPSF x ``flux_fit_posfit`` with it."""
    stars = ((STAR, STAR_FLUX, 4), (STAR2, STAR2_FLUX, 3))
    seen = []
    fit = ssf._fit_infov_satstar

    def spy(psfphot, data, init_params, mask, error, **kw):
        result = fit(psfphot, data, init_params, mask, error, **kw)
        seen.append((np.array(data, float), np.array(mask, bool), kw['x0'], kw['y0'], result))
        return result
    monkeypatch.setattr(ssf, '_fit_infov_satstar', spy)
    tab, model, _ = _fit_frame(tmp_path, env, monkeypatch, switch, stars=stars)
    assert len(tab) == 2 and len(seen) == 2
    (_, _, xa, ya, first), (data, mask, xb, yb, _second) = seen
    x, y = float(first['x_fit'][0]) + xa, float(first['y_fit'][0]) + ya
    assert np.hypot(x - STAR[0], y - STAR[1]) < 0.05    # the brighter star went first
    if switch:
        grid, flux = env['st'], float(first['flux_fit_posfit'][0])
    else:
        grid = ssf.get_psf(_header(), path_prefix=env['psfs'], fov_pixels=1024)
        flux = float(first['flux_fit'][0])
    yy, xx = np.mgrid[yb:yb + data.shape[0], xb:xb + data.shape[1]].astype(float)
    taken = np.maximum(grid.evaluate(xx, yy, flux, x, y), 0)
    sci = _saturated_star_frame(tmp_path, env['st'], stars=stars)['SCI'].data
    before = sci[yb:yb + data.shape[0], xb:xb + data.shape[1]]
    good = ~mask & np.isfinite(before)
    core = good & (np.hypot(xx - STAR[0], yy - STAR[1]) < 10)
    assert core.sum() > 50                               # where the two models differ
    np.testing.assert_allclose((before - data)[good], taken[good],
                               rtol=1e-6, atol=1e-6 * float(np.nanmax(before)))
