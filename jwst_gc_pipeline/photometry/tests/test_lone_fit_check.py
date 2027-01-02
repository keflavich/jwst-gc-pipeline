"""Rows that rest on one doubtful fit (``photometry/lone_fit_check.py``).

Exposures of one 2048x2048 detector, offset in x, on a tangent-plane WCS.  An
exposure is a per-exposure catalog (a grid of stars, plus the fits under test)
and a residual image (sky and noise, plus the light under test).
"""
import inspect
import os
import types

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from jwst_gc_pipeline.photometry import cataloging as C
from jwst_gc_pipeline.photometry import crowdsource_catalogs_long as L
from jwst_gc_pipeline.photometry import lone_fit_check as LF
from jwst_gc_pipeline.photometry.manual_defaults import MANUAL_DEFAULTS
from jwst_gc_pipeline.photometry.tests.test_group_qfit_vetting import (
    _gaussian_grid_psf, _parse)

N = 2048
SKY = 30.0
ANNULUS = (6, 10)
PSF = _gaussian_grid_psf()
#: x offset (px) of each exposure: field x = pixel x + offset
OFFSETS = (0, 500, 1000)
FLUX = 5000.0
#: field position 3 px from the left edge of exposure 1, inside exposure 0
EDGE = (503.0, 900.0)
#: field position inside all three exposures
INNER = (1500.0, 1200.0)


def _wcs(offset):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [266.3, -29.1]
    w.wcs.crpix = [1025 - offset, 1025]
    w.wcs.cdelt = [-0.063 / 3600, 0.063 / 3600]
    return w


def _catalog(offset, sources):
    """``sources``: (field x, field y, flux, drift)."""
    g = np.linspace(10.0, 2037.0, 14)
    x, y = [v.ravel() for v in np.meshgrid(g, g)]
    s = np.array(sources, float).reshape(-1, 4)
    x, y = np.append(x, s[:, 0] - offset), np.append(y, s[:, 1])
    t = Table({'x_fit': x, 'y_fit': y})
    t['x_init'] = x - np.append(np.zeros(g.size ** 2), s[:, 3])
    t['y_init'] = y
    t['flux_fit'] = np.append(np.full(g.size ** 2, 100.0), s[:, 2])
    t['skycoord_centroid'] = _wcs(offset).pixel_to_world(x, y)
    return t


def _residual(offset, light=(), noise=1.0, bad=None):
    """Sky plus noise plus ``light``: (field x, field y, flux)."""
    im = SKY + np.random.default_rng(offset).normal(0, noise, (N, N))
    for fx, y, f in light:
        x = fx - offset
        box = (slice(int(y) - 12, int(y) + 13),
               slice(max(int(x) - 12, 0), int(x) + 13))
        yy, xx = np.mgrid[box].astype(float)
        im[box] += PSF.evaluate(xx, yy, f, x, y)
    if bad is not None:
        im[bad] = np.nan
    return im


def _merged(rows, **cols):
    """``rows``: (field x, field y, flux)."""
    x, y, f = np.array(rows, float).T
    t = Table({'flux': f})
    t['skycoord'] = _wcs(0).pixel_to_world(x, y)
    for k, v in cols.items():
        t[k] = v
    return t


def _check(tmp_path, rows, fits_per_exp, images, params=LF.LoneFitParams(), **cols):
    """``lone_ghost_rows`` for exposures given as (fits, residual image)."""
    paths, exps = [], {}
    for off, sources, image in zip(OFFSETS, fits_per_exp, images):
        p = str(tmp_path / f'exp{off}.fits')
        t = _catalog(off, sources)
        t.write(p, overwrite=True)
        paths.append(p)
        exps[p] = dict(image=image, wcs=_wcs(off), psf_model=PSF,
                       fit_ra=t['skycoord_centroid'].ra.deg,
                       fit_dec=t['skycoord_centroid'].dec.deg,
                       fit_flux=np.asarray(t['flux_fit']))
    return LF.lone_ghost_rows(_merged(rows, **cols), paths, exps.__getitem__,
                              annulus=ANNULUS, params=params, log=lambda m: None)


def _edge_case(tmp_path, *, light=(), fits0=(), noise=1.0, bad=None, **kw):
    """An edge fit of exposure 1 that exposure 0 covers well inside."""
    return _check(tmp_path, [EDGE + (FLUX,)],
                  [list(fits0), [EDGE + (FLUX, 0.1)]],
                  [_residual(0, light, noise, bad),
                   _residual(500)], **kw)


def test_edge_fit_without_light_in_the_other_exposure_is_a_ghost(tmp_path):
    ghost, info = _edge_case(tmp_path)
    assert list(ghost) == [True]
    assert info['rule_b'][0] and not info['rule_a'][0]
    np.testing.assert_allclose(info['light']['ratio'][0, 0], 0.0, atol=0.01)
    # exposure 1 does not cover the position (3 px from its edge)
    assert info['light']['npix'][0, 1] == 0


@pytest.mark.parametrize('share, ghost', [(0.2, True), (0.35, False), (1.0, False)])
def test_light_in_the_other_exposure_keeps_the_row(tmp_path, share, ghost):
    got, info = _edge_case(tmp_path, light=[EDGE + (share * FLUX,)])
    np.testing.assert_allclose(info['light']['ratio'][0, 0], share, atol=0.02)
    assert list(got) == [ghost]


@pytest.mark.parametrize('sep, flux, ghost', [
    (0.9, FLUX / 50, False),      # 57 mas away and 4 mag fainter: a fit is a fit
    (1.0, FLUX / 50, True)])      # 63 mas: another star
def test_another_fit_at_the_position_keeps_the_row(tmp_path, sep, flux, ghost):
    other = (EDGE[0] + sep, EDGE[1], flux, 0.0)
    assert list(_edge_case(tmp_path, fits0=[other])[0]) == [ghost]


@pytest.mark.parametrize('nbad, ghost', [(5, True), (6, False)])
def test_exposure_with_few_usable_pixels_is_no_evidence(tmp_path, nbad, ghost):
    bad = np.zeros((N, N), bool)
    ix, iy = int(EDGE[0]), int(EDGE[1])
    bad[iy - 2:iy + 3, ix - 2:ix + 3].flat[:nbad] = True
    out, info = _edge_case(tmp_path, bad=bad)
    assert info['light']['npix'][0, 0] == 25 - nbad
    assert list(out) == [ghost]


@pytest.mark.parametrize('noise, ghost', [(20.0, True), (300.0, False)])
def test_noisy_exposure_is_no_evidence(tmp_path, noise, ghost):
    out, info = _edge_case(tmp_path, noise=noise)
    # the noise is that of a forced fit on this PSF
    yy, xx = np.mgrid[898:903, 501:506].astype(float)
    p = PSF.evaluate(xx, yy, 1.0, *EDGE)
    np.testing.assert_allclose(info['light']['noise'][0, 0],
                               noise / np.sqrt((p ** 2).sum()) / FLUX, rtol=0.25)
    assert list(out) == [ghost]


def test_wandered_fit_and_the_exposures_that_speak(tmp_path):
    row = INNER + (FLUX,)
    own = [INNER + (FLUX, 4.0)]
    empty = [_residual(o) for o in OFFSETS]
    ghost, info = _check(tmp_path, [row], [[], own, []], empty)
    assert list(ghost) == [True] and info['rule_a'][0]
    assert list(info['light']['same_fit'][0]) == [False, True, False]
    # one exposure that holds the light is enough to keep the row
    lit = [empty[0], empty[1], _residual(1000, [row])]
    assert list(_check(tmp_path, [row], [[], own, []], lit)[0]) == [False]
    # light in the row's own exposure is not confirmation
    lit = [empty[0], _residual(500, [row]), empty[2]]
    assert list(_check(tmp_path, [row], [[], own, []], lit)[0]) == [True]


def test_only_doubtful_unsaturated_rows_are_tested(tmp_path):
    star, single = (700.0, 300.0), (800.0, 1500.0)
    rows = [star + (FLUX,), single + (FLUX,), EDGE + (FLUX,)]
    exposures = [[star + (FLUX, 0.1), single + (FLUX, 0.1)],
                 [star + (FLUX, 3.0), EDGE + (FLUX, 0.1)]]
    images = [_residual(0), _residual(500)]
    ghost, info = _check(tmp_path, rows, exposures, images)
    # found twice / one good fit / one edge fit
    assert list(info['index']) == [2] and list(ghost) == [False, False, True]
    ghost, info = _check(tmp_path, rows, exposures, images,
                         replaced_saturated=[False, False, True])
    assert info['index'].size == 0 and not ghost.any()


def test_params_out_of_range():
    for ratio in (0, 1, 1.5):
        with pytest.raises(ValueError):
            LF.LoneFitParams(max_flux_ratio=ratio)


# --- files -------------------------------------------------------------------
NAMES = [f'f480m_nrcalong_o065_visit001_vgroup02101_exp0000{i}_resbgsub_hybpsf_m7'
         f'_daophot_basic_lblmerged.fits' for i in (1, 2)]
STEM = 'jw10678-o065_t001_nircam_clear-f480m-'


def _write_tree(root, light=()):
    """Two exposures on disk and the merged table that names them."""
    band = root / 'F480M'
    (band / 'pipeline').mkdir(parents=True)
    for name, off, sources in zip(NAMES, OFFSETS, ([], [EDGE + (FLUX, 0.1)])):
        _catalog(off, sources).write(band / name)
        image = _residual(off, light if off == 0 else ())
        dq = np.zeros((N, N), np.uint32)
        dq[5, 5], dq[6, 6] = 1, 4                # DO_NOT_USE; a cosmic-ray flag
        err = np.ones((N, N), 'f4')
        err[7, 7] = 0
        out = name.replace('f480m_nrcalong_o065', STEM + 'nrcalong').replace(
            '.fits', '_residual.fits')
        fits.HDUList([fits.PrimaryHDU()] + [
            fits.ImageHDU(a, _wcs(off).to_header(), name=n)
            for a, n in ((image.astype('f4'), 'SCI'), (err, 'ERR'), (dq, 'DQ'))
        ]).writeto(band / 'pipeline' / out)
    # a frame list, and rows: the edge fit and a grid star
    merged = _merged([EDGE + (FLUX,), (10.0, 10.0, 100.0)])
    merged.meta.update(FN0=NAMES[0], FN1=NAMES[1], KEEPME=5)
    return merged


def _wcs_loader(hdul):
    return WCS(hdul['SCI'].header)


def _drop(merged, root, **kw):
    return LF.drop_lone_ghosts(merged, filt='F480M', catalog_dir=str(root / 'F480M'),
                               stem=lambda det: STEM + det, psf_for=lambda det: PSF,
                               annulus=ANNULUS, wcs_loader=_wcs_loader,
                               log=lambda m: None, **kw)


def test_drop_reads_the_exposures_named_by_the_merge(tmp_path):
    merged = _write_tree(tmp_path)
    kept = _drop(merged, tmp_path)
    assert list(kept['flux']) == [100.0]
    assert (kept.meta['LONECHK'][0], kept.meta['LONEDROP'][0]) == (1, 1)
    assert kept.meta['KEEPME'] == 5 and len(merged) == 2


def test_drop_keeps_a_row_with_light(tmp_path):
    merged = _write_tree(tmp_path, light=[EDGE + (FLUX,)])
    kept = _drop(merged, tmp_path)
    assert len(kept) == 2
    assert (kept.meta['LONECHK'][0], kept.meta['LONEDROP'][0]) == (1, 0)


def test_read_exposure_blanks_unusable_pixels(tmp_path):
    _write_tree(tmp_path)
    band = tmp_path / 'F480M'
    res = LF.residual_path(str(band / NAMES[0]), filt='F480M',
                           pipeline_dir=str(band / 'pipeline'),
                           stem=lambda det: STEM + det)
    got = LF.read_exposure(str(band / NAMES[0]), res, PSF, wcs_loader=_wcs_loader)
    assert np.isnan(got['image'][5, 5]) and np.isnan(got['image'][7, 7])
    assert np.isfinite(got['image'][6, 6])
    assert np.isnan(got['image']).sum() == 2


def test_drop_refuses_to_guess(tmp_path):
    merged = _write_tree(tmp_path)
    os.remove(tmp_path / 'F480M' / 'pipeline' / (
        STEM + NAMES[1].split('_', 1)[1].replace('_o065', '').replace(
            '.fits', '_residual.fits')))
    with pytest.raises(LF.LoneFitError, match='1 per-exposure file.*missing'):
        _drop(merged, tmp_path)
    merged.meta.clear()
    with pytest.raises(LF.LoneFitError, match='no per-exposure catalogs'):
        _drop(merged, tmp_path)


@pytest.mark.parametrize('merge_label', ['merged', 'nrca'])
def test_residual_name_is_the_one_the_pass_writes(merge_label):
    """``residual_path`` of the catalog a pass wrote is the residual it wrote."""
    ctx = types.SimpleNamespace(
        out_basepath='/tree', filtername='F480M', module='nrcalong',
        proposal_id='10678', field='065', inst_token='nircam', pupil='clear',
        visitid_='_visit001', vgroupid_='_vgroup02101', exposure_='_exp00001',
        desat='', bgsub='_resbgsub', epsf_='_hybpsf', blur_='', group='')
    label = C.perframe_label_token('m7', merge_label)
    written = f'{C._perframe_product_stub(ctx, "_m7", label)}_residual.fits'
    catalog = f'/tree/F480M/{NAMES[0]}'.replace('_lblmerged', label)
    assert LF.residual_path(catalog, filt='F480M',
                            pipeline_dir='/tree/F480M/pipeline',
                            stem=lambda det: STEM + det) == written


# --- in the pipeline -----------------------------------------------------------
@pytest.fixture
def frames(tmp_path):
    p = tmp_path / 'frame.fits'
    hdu = fits.PrimaryHDU()
    hdu.header['DATE-OBS'], hdu.header['INSTRUME'] = '2026-09-17', 'NIRCAM'
    hdu.writeto(p)
    return [str(p)]


def _pipeline_drop(merged, root, frames, **opts):
    return C._drop_lone_ghosts(
        merged, 'F480M', cut_bp=str(root), basepath=str(root),
        proposal_id='10678', field='065', pupil='clear',
        options=types.SimpleNamespace(**opts), frames=frames, label='t')


def test_pipeline_wrapper_finds_the_files(tmp_path, frames, monkeypatch, capsys):
    seen = {}

    def grids(*args):
        seen['args'] = args
        return lambda det: PSF

    monkeypatch.setattr(L, '_render_psf_grids', grids)
    monkeypatch.setattr(C, 'frame_wcs', _wcs_loader)
    kept = _pipeline_drop(_write_tree(tmp_path), tmp_path, frames)
    assert len(kept) == 1 and kept.meta['LONEDROP'][0] == 1
    assert seen['args'][0] == 'F480M'
    assert seen['args'][4:] == ('2026-09-17', str(tmp_path), 'NIRCAM')
    assert 't: lone-fit check: 1 rows' in capsys.readouterr().out


def test_pipeline_wrapper_passes_the_limits(tmp_path, frames, monkeypatch):
    seen = {}
    monkeypatch.setattr(L, '_render_psf_grids', lambda *a: None)
    monkeypatch.setattr(C, 'drop_lone_ghosts',
                        lambda t, **kw: seen.update(kw) or t)
    _pipeline_drop(_merged([EDGE + (1.,)]), tmp_path, frames,
                   manual_lone_fit_max_flux_ratio=0.2, manual_lone_fit_n_sigma=2.0)
    assert seen['params'] == LF.LoneFitParams(0.2, 2.0)
    # the annulus of the fit
    assert seen['annulus'] == (6, 10)


@pytest.mark.parametrize('lose', ['frames', 'cards', 'file', 'name'])
def test_pipeline_wrapper_keeps_the_table_when_it_cannot_check(
        tmp_path, frames, monkeypatch, capsys, lose):
    monkeypatch.setattr(L, '_render_psf_grids', lambda *a: lambda det: PSF)
    monkeypatch.setattr(C, 'frame_wcs', _wcs_loader)
    merged = _write_tree(tmp_path)
    if lose == 'cards':
        merged.meta.clear()
    elif lose == 'name':
        merged.meta['FN0'] = 'not_a_frame_catalog.fits'
    elif lose == 'file':
        os.remove(tmp_path / 'F480M' / NAMES[0])
    kept = _pipeline_drop(merged, tmp_path, [] if lose == 'frames' else frames)
    assert len(kept) == 2 and kept.meta['LONECHK'][0] == -1
    assert 'WARNING lone-fit check not made' in capsys.readouterr().out


def test_check_sits_between_the_vetting_and_everything_that_reads_it():
    src = inspect.getsource(C.run_manual_pipeline)
    call = src.index('_drop_lone_ghosts(')
    assert src.count('_drop_lone_ghosts(') == 1
    assert src.index('vetted = _filter_extended_emission(') < call
    assert call < src.index('vetted.write(vetted_path')
    assert call < src.index('_L.build_mergedcat_residuals(')
    gate = src[src.rindex('if (', 0, call):call]
    assert "mopt(opts_phase, 'manual_lone_fit_check')" in gate
    assert 'not _miri_field' in gate and 'cutout_region' in gate


def test_defaults_and_command_line(monkeypatch):
    assert MANUAL_DEFAULTS['manual_lone_fit_check'] is False
    p = LF.LoneFitParams()
    assert p.max_flux_ratio == MANUAL_DEFAULTS['manual_lone_fit_max_flux_ratio']
    assert p.n_sigma == MANUAL_DEFAULTS['manual_lone_fit_n_sigma']
    o = _parse(monkeypatch, [])
    assert o.manual_lone_fit_check is False
    o = _parse(monkeypatch, ['--manual-lone-fit-check',
                             '--manual-lone-fit-max-flux-ratio=0.2',
                             '--manual-lone-fit-n-sigma=3'])
    assert (o.manual_lone_fit_check, o.manual_lone_fit_max_flux_ratio,
            o.manual_lone_fit_n_sigma) == (True, 0.2, 3.0)
    o = _parse(monkeypatch, ['--manual-lone-fit-check', '--no-manual-lone-fit-check'])
    assert o.manual_lone_fit_check is False
