"""Satstar implied-peak-gate rejects must reach the daophot channel (#925).

The post-fit severity gate in ``get_saturated_stars`` rejects a fitted
"satstar" whose model cannot reach the filter's saturation level, and its
comment promised the star "falls through to the daophot channel".  It did
not: the star's core still carries any-group SATURATED DQ (late-group
saturation, valid rate), so ``_filter_near_saturation`` deleted the daophot fit
and the star vanished from both channels (gc-treasury o132 F480M: 403 stars at
12.0-12.9 with a satstar fit and no catalog row in m2-m7).

These tests pin the hand-off:

* a gate-rejected star with a late-group-SATURATED core keeps its daophot fit,
  including when its SATURATED core is larger than the 5x5 fit box (the
  gc-treasury F480M case: 12-65 px cores): the frame preparation gives the
  valid-rate core pixels back to the fit and keeps them out of the satstar fill;
* a spike / wing detection on SATURATED pixels a few px from that star, and one
  on an ACCEPTED satstar's spike, are still vetoed;
* fit-quality rejects and rejects on an accepted satstar's core are never
  handed off, except (#972) a fit-quality reject whose recorded implied and
  observed peaks are below half the saturation floor and whose flux and
  implied peak are positive (env DAOPHOT_HANDOFF_FAINT_FIT_QUALITY, default
  on);
* with no implied-peak-gate rejects the pass is identical to the old one;
* the opt-in component hand-off (env DAOPHOT_HANDOFF_UNACCEPTED_SAT, default
  off) reaches SATURATED components with no satstar row, skips components
  with no finite pixel, and applies its own data floor (env
  DAOPHOT_HANDOFF_DATA_FLOOR, default 0), never the satstar finder's.
"""
import types

import numpy as np
import pytest
from astropy.table import Table
from astropy.nddata import NDData
from photutils.psf import GriddedPSFModel
from photutils.psf import SourceGrouper

from jwst_gc_pipeline.photometry import cataloging as C
from jwst_gc_pipeline.photometry import crowdsource_catalogs_long as L

SAT = L.dqflags.pixel['SATURATED']
FWHM = 2.5
SHAPE = (100, 100)
STAR = (30.3, 40.2)          # gate-rejected, lightly saturated star (x, y)
SPIKE = (35.0, 40.0)         # spurious detection on SATURATED pixels 4.7 px away
BRIGHT = (70.0, 70.0)        # accepted satstar
BRIGHT_SPIKE = (77.0, 70.0)  # spurious detection on the accepted satstar's spike


def _scene():
    """Frame with one lightly saturated star plus an accepted satstar.

    The light star's 2x2 core is SATURATED (late group: finite data, no
    DO_NOT_USE).  A 1-px-wide SATURATED streak runs from x=34 to x=36 at its
    row (a charge-bleed / spike segment carrying a spurious detection).  The
    accepted satstar has its own saturated core and a spike at x=76..78.
    """
    yy, xx = np.mgrid[:SHAPE[0], :SHAPE[1]]
    sig = FWHM / 2.3548
    img = np.full(SHAPE, 10.0)
    # 150-amplitude bumps on the streak / spike make the spurious detections
    # stay put in the fit instead of sliding onto the neighbouring star.
    for (x0, y0), amp in ((STAR, 3000.0), (BRIGHT, 50000.0),
                          (SPIKE, 150.0), (BRIGHT_SPIKE, 1500.0)):
        img += amp * np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * sig ** 2))
    rng = np.random.default_rng(3)
    img += rng.normal(0, 1.0, SHAPE)
    dq = np.zeros(SHAPE, dtype=np.uint32)
    dq[40:42, 30:32] |= SAT              # light star core (late-group)
    dq[40, 34:37] |= SAT                 # streak under SPIKE
    dq[68:73, 68:73] |= SAT              # accepted satstar core
    dq[70, 76:79] |= SAT                 # accepted satstar spike
    return img, dq


def _gaussian_grid_psf():
    """Single-point GriddedPSFModel of a Gaussian (the pipeline renders model
    stamps through ``GriddedPSFModel.evaluate``)."""
    ov = 4
    n = 25 * ov + 1
    c = (n - 1) / 2
    yy, xx = np.mgrid[:n, :n]
    sig = FWHM / 2.3548 * ov
    p = np.exp(-((xx - c) ** 2 + (yy - c) ** 2) / (2 * sig ** 2))
    p /= p.sum() / ov ** 2
    return GriddedPSFModel(NDData(p[None], meta={'grid_xypos': [(0, 0)],
                                                 'oversampling': ov}))


def _options():
    return types.SimpleNamespace(group=False, satstar_artifact_sigK=3.0,
                                 satstar_artifact_ratio=1.0)


def _run_pass(img, dq, seed_xy, *, handoff_xy=None, handoff_radius_pix=0.0):
    err = np.ones(SHAPE)
    mask = (dq & SAT) != 0             # the fit masks any-group SATURATED
    seed = Table()
    seed['x_init'] = np.array([p[0] for p in seed_xy], float)
    seed['y_init'] = np.array([p[1] for p in seed_xy], float)
    seed['flux_init'] = np.full(len(seed_xy), 2.0e4)
    psf = _gaussian_grid_psf()
    res, _, _ = C._manual_phot_pass(
        data=img, mask=mask, err=err, bad=np.zeros(SHAPE, bool),
        dao_psf_model=psf, init_params=seed, aperture_radius_pix=2 * FWHM,
        localbkg_inner=6, localbkg_outer=10, grouper=SourceGrouper(2 * FWHM),
        options=_options(), dq=dq, satstar_model_subtracted=np.zeros(SHAPE),
        label='t', near_sat_dist_pix=1.0,
        handoff_xy=handoff_xy, handoff_radius_pix=handoff_radius_pix)
    return res


def _has_fit_near(res, xy, r=1.0):
    if res is None or len(res) == 0:
        return False
    d = np.hypot(np.asarray(res['x_fit'], float) - xy[0],
                 np.asarray(res['y_fit'], float) - xy[1])
    return bool(np.any(d <= r))


def _write_rejected(path, rows):
    t = Table()
    t['xcentroid'] = np.array([r[0] for r in rows], float)
    t['ycentroid'] = np.array([r[1] for r in rows], float)
    t['flux_fit'] = np.full(len(rows), 1.0e4)
    t['reject_reason'] = np.array([r[2] for r in rows])
    t.write(path, overwrite=True)
    return str(path)


def _add_peaks(path, peaks):
    """Add the implied/observed-peak columns get_saturated_stars records."""
    t = Table.read(path)
    t['satstar_implied_peak'] = np.array([p[0] for p in peaks], float)
    t['satstar_observed_peak'] = np.array([p[1] for p in peaks], float)
    t['sat_severity_floor'] = np.array([p[2] for p in peaks], float)
    t.write(path, overwrite=True)
    return path


def _accepted_table():
    t = Table()
    t['xcentroid'] = np.array([BRIGHT[0]])
    t['ycentroid'] = np.array([BRIGHT[1]])
    return t


# ---------------------------------------------------------------------------
# The loader: which rejects are handed off
# ---------------------------------------------------------------------------

def test_loader_hands_off_only_implied_peak_gate_rejects(tmp_path):
    path = _write_rejected(tmp_path / 'r.fits', [
        (STAR[0] + 0.1, STAR[1] - 0.2, 'implied_peak_gate'),
        (50.0, 20.0, 'fit_quality_gate'),            # garbage fit: not handed off
        (BRIGHT[0] + 0.5, BRIGHT[1], 'implied_peak_gate'),  # on an accepted core
        (np.nan, 10.0, 'implied_peak_gate'),         # no position
    ])
    xy, r = C._gate_reject_handoff_xy(path, _accepted_table(), FWHM, label='t')
    assert xy is not None and xy.shape == (1, 2)
    np.testing.assert_allclose(xy[0], [STAR[0] + 0.1, STAR[1] - 0.2])
    assert r == pytest.approx(max(1.0, 0.5 * FWHM))


@pytest.mark.parametrize('rows', [None, [], [(10.0, 10.0, 'fit_quality_gate')]])
def test_loader_returns_none_without_implied_peak_rejects(tmp_path, rows):
    path = (str(tmp_path / 'missing.fits') if rows is None
            else _write_rejected(tmp_path / 'r.fits', rows) if rows
            else str(tmp_path / 'absent.fits'))
    assert C._gate_reject_handoff_xy(path, None, FWHM) == (None, 0.0)


# ---------------------------------------------------------------------------
# The pass: the star survives, spike/wing detections do not
# ---------------------------------------------------------------------------

def test_gate_reject_is_vetoed_without_handoff():
    """The #925 failure: without the hand-off the lightly saturated star's
    daophot fit is deleted by the near-saturation filter."""
    img, dq = _scene()
    res = _run_pass(img, dq, [STAR, SPIKE, BRIGHT_SPIKE])
    assert not _has_fit_near(res, STAR)


def test_gate_reject_survives_with_handoff(tmp_path):
    img, dq = _scene()
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0] + 0.1, STAR[1] - 0.2, 'implied_peak_gate')])
    hxy, hr = C._gate_reject_handoff_xy(path, _accepted_table(), FWHM)
    res = _run_pass(img, dq, [STAR, SPIKE, BRIGHT_SPIKE],
                    handoff_xy=hxy, handoff_radius_pix=hr)
    assert _has_fit_near(res, STAR), 'the gate-rejected star must keep its fit'
    # the fit is of the star, not of a wing: flux within 10% of the truth
    d = np.hypot(np.asarray(res['x_fit']) - STAR[0],
                 np.asarray(res['y_fit']) - STAR[1])
    flux = float(np.asarray(res['flux_fit'])[np.argmin(d)])
    true = 3000.0 * 2 * np.pi * (FWHM / 2.3548) ** 2
    assert flux == pytest.approx(true, rel=0.10)
    # spike / wing detections on SATURATED pixels are still vetoed
    assert not _has_fit_near(res, SPIKE, r=1.0)
    assert not _has_fit_near(res, BRIGHT_SPIKE, r=1.0)


def test_fit_quality_reject_is_not_handed_off(tmp_path):
    img, dq = _scene()
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'fit_quality_gate')])
    hxy, hr = C._gate_reject_handoff_xy(path, None, FWHM)
    res = _run_pass(img, dq, [STAR], handoff_xy=hxy, handoff_radius_pix=hr)
    assert not _has_fit_near(res, STAR)


def test_no_handoff_is_identical_to_previous_pass():
    """Frames without implied-peak-gate rejects (MIRI, most fields) take the
    old path exactly: same rows, same values."""
    img, dq = _scene()
    seed = [STAR, SPIKE, BRIGHT_SPIKE, (15.0, 80.0)]
    a = _run_pass(img, dq, seed)
    b = _run_pass(img, dq, seed, handoff_xy=None, handoff_radius_pix=0.0)
    assert a.colnames == b.colnames and len(a) == len(b)
    for c in ('x_fit', 'y_fit', 'flux_fit'):
        np.testing.assert_array_equal(np.asarray(a[c]), np.asarray(b[c]))


# ---------------------------------------------------------------------------
# The filter itself
# ---------------------------------------------------------------------------

class _FakePhot:
    def __init__(self, results):
        self.results = results


def test_filter_exempts_only_within_radius():
    dq = np.zeros(SHAPE, dtype=np.uint32)
    dq[50, 50] |= SAT
    dq[50, 53] |= SAT
    res = Table()
    res['id'] = [1, 2]
    res['x_fit'] = [50.2, 53.0]      # at the reject; 2.8 px away on a SAT px
    res['y_fit'] = [50.1, 50.0]
    res['flux_fit'] = [1e4, 1e3]
    phot = _FakePhot(res)
    n = L._filter_near_saturation(phot, dq, max_sat_dist_pix=1.0, label='t',
                                  handoff_xy=np.array([[50.0, 50.0]]),
                                  handoff_radius_pix=1.25)
    assert n == 1
    assert list(phot.results['id']) == [1]


# ---------------------------------------------------------------------------
# Wiring: do_photometry_step_manual hands the rejects to every pass
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('target', ['gc-treasury', 'w51'])
def test_manual_step_passes_handoff_for_every_target(tmp_path, monkeypatch, target):
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'implied_peak_gate')])
    ctx = types.SimpleNamespace(
        im1=None, fwhm_pix=FWHM, satstar_rejected_path=path,
        handoff_xy=C._gate_reject_handoff_xy(path, None, FWHM)[0],
        handoff_radius=C._gate_reject_handoff_xy(path, None, FWHM)[1],
        satstar_table=None, nan_replaced_data=np.zeros(SHAPE),
        mask=np.zeros(SHAPE, bool), err=np.ones(SHAPE), bad=np.zeros(SHAPE, bool),
        dao_psf_model=None, aperture_radius_pix=5.0, localbkg_inner=6,
        localbkg_outer=10, grouper=None, dqarr=None, dq_for_satveto=None,
        satstar_model_subtracted=None, data=np.zeros(SHAPE), ww=None)
    seen = {}
    monkeypatch.setattr(C, '_prepare_frame_for_photometry',
                        lambda *a, **k: ctx)
    monkeypatch.setattr(C, '_build_manual_seed', lambda **k: Table())

    def _fake_pass(**kw):
        seen.update(kw)
        return Table(), np.zeros(SHAPE), None
    monkeypatch.setattr(C, '_manual_phot_pass', _fake_pass)
    monkeypatch.setattr(C, '_save_manual_pass', lambda **k: None)
    opts = types.SimpleNamespace(target=target)
    C.do_photometry_step_manual(opts, 'F480M', 'nrcalong', 'nrcalong', '132',
                                str(tmp_path), 'f.fits', '10678',
                                manual_phase='m7')
    assert seen['handoff_xy'] is not None
    np.testing.assert_allclose(seen['handoff_xy'], [[STAR[0], STAR[1]]])
    assert seen['handoff_radius_pix'] == pytest.approx(max(1.0, 0.5 * FWHM))


# ---------------------------------------------------------------------------
# Frame preparation: a core larger than the fit box (the o132 F480M regime)
# ---------------------------------------------------------------------------

BIG = (40.3, 50.2)            # gate reject with a 7x7 late-group SATURATED core
BIG_AMP = 3000.0


def _write_crf(path, with_truly_lost=False, dnu_row=False):
    from astropy.io import fits
    from astropy.wcs import WCS
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crpix = [50.5, 50.5]
    w.wcs.crval = [266.55, -28.80]
    w.wcs.cdelt = [-0.063 / 3600, 0.063 / 3600]
    yy, xx = np.mgrid[:SHAPE[0], :SHAPE[1]]
    sig = 2.574 / 2.3548
    img = 10.0 + BIG_AMP * np.exp(-((xx - BIG[0]) ** 2 + (yy - BIG[1]) ** 2)
                                  / (2 * sig ** 2))
    img += np.random.default_rng(5).normal(0, 1.0, SHAPE)
    dq = np.zeros(SHAPE, dtype=np.uint32)
    dq[47:54, 37:44] |= SAT                       # 49 px > 25 px fit box
    if with_truly_lost:
        dq[50, 40] |= L.dqflags.pixel['DO_NOT_USE']
        img[50, 40] = np.nan
    if dnu_row:
        # an unrecoverable edge row; the rest of the 7x7 block was recovered
        # (finite SCI, no DO_NOT_USE) and keeps its measured value
        dq[47, 37:44] |= L.dqflags.pixel['DO_NOT_USE']
        img[47, 37:44] = np.nan
    h0 = fits.Header()
    h0['INSTRUME'] = 'NIRCAM'
    h0['TELESCOP'] = 'JWST'
    h0['DATE-OBS'] = '2025-01-01'
    fits.HDUList([
        fits.PrimaryHDU(header=h0),
        fits.ImageHDU(img.astype('float32'), header=w.to_header(), name='SCI'),
        fits.ImageHDU(np.ones(SHAPE, dtype='float32'), name='ERR'),
        fits.ImageHDU(dq, name='DQ'),
    ]).writeto(path, overwrite=True)
    return img


#: A target outside C._DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS, for the tests
#: of the default-off component hand-off.
NO_DEFAULT_TARGET = 'arches'


def _prep_options(target='gc-treasury', **extra):
    return types.SimpleNamespace(
        desaturated=False, epsf=False, blur=False, group=False, cutout_region='',
        bgsub=False, use_iter3_residual_bg=False, each_exposure=True,
        target=target, max_group_size='unlimited',
        fit_satstar_outside_fov=False, satstar_partner_seed=False,
        satstar_zeroframe_recover=False, satstar_ramp_recover=False,
        deblend_satstars=False, satstar_artifact_sigK=3.0,
        satstar_artifact_ratio=1.0, **extra)


def _prepare(tmp_path, monkeypatch, *, reject_reason='implied_peak_gate',
             with_truly_lost=False, peaks=None, resbg=None,
             target='gc-treasury', dnu_row=False, **opt_extra):
    from astropy.io import fits
    for k, v in (('NIRCAM_SATSTAR_TIGHT_BOUND', '0'),
                 ('SATSTAR_COMPONENT_OVERLAP_FRAC', '0'),
                 ('NIRCAM_SATSTAR_LOCK_POS', '0'),
                 ('NIRCAM_SATSTAR_RECOVERED_CAP', '0')):
        monkeypatch.setenv(k, v)
    d = tmp_path / 'F480M' / 'pipeline'
    d.mkdir(parents=True)
    fn = str(d / 'jw10678132001_02101_00004_nrcalong_destreak_o132_crf.fits')
    img = _write_crf(fn, with_truly_lost=with_truly_lost, dnu_row=dnu_row)
    # an accepted satstar elsewhere: its (zero here) model file triggers the fill
    fits.PrimaryHDU(np.zeros(SHAPE)).writeto(
        fn.replace('.fits', '_m7_satstar_model.fits'))
    rej_fn = _write_rejected(fn.replace('.fits', '_m7_satstar_rejected.fits'),
                             [(BIG[0], BIG[1], reject_reason)])
    if peaks is not None:
        _add_peaks(rej_fn, [peaks])
    resbg_path = None
    if resbg is not None:
        # a resbg map on the frame's own grid
        resbg_path = str(tmp_path / 'resbg_i2d.fits')
        fits.PrimaryHDU(resbg.astype('float32'),
                        header=fits.getheader(fn, 'SCI')).writeto(resbg_path)
    monkeypatch.setattr(L, 'get_psf_model',
                        lambda *a, **k: (_gaussian_grid_psf_fwhm(2.574), None))
    monkeypatch.setattr(L, 'load_or_make_satstar_catalog',
                        lambda *a, **k: None)
    ctx = C._prepare_frame_for_photometry(
        _prep_options(target, **opt_extra), 'F480M', 'nrcalong', '132',
        str(tmp_path), fn,
        '10678', exposurenumber=4, visit_id=1, vgroup_id='02101',
        bg_boxsizes=None, use_webbpsf=True, pupil='clear',
        resbg_path=resbg_path, satstar_label='m7')
    return ctx, img


def _gaussian_grid_psf_fwhm(fwhm):
    ov = 4
    n = 25 * ov + 1
    c = (n - 1) / 2
    yy, xx = np.mgrid[:n, :n]
    sig = fwhm / 2.3548 * ov
    p = np.exp(-((xx - c) ** 2 + (yy - c) ** 2) / (2 * sig ** 2))
    p /= p.sum() / ov ** 2
    return GriddedPSFModel(NDData(p[None], meta={'grid_xypos': [(0, 0)],
                                                 'oversampling': ov}))


def _ctx_pass(ctx, *, handoff, dq=None):
    seed = Table()
    seed['x_init'] = [BIG[0]]
    seed['y_init'] = [BIG[1]]
    seed['flux_init'] = [2.0e4]
    res, _, _ = C._manual_phot_pass(
        data=ctx.nan_replaced_data, mask=ctx.mask, err=ctx.err, bad=ctx.bad,
        dao_psf_model=ctx.dao_psf_model, init_params=seed,
        aperture_radius_pix=ctx.aperture_radius_pix,
        localbkg_inner=ctx.localbkg_inner, localbkg_outer=ctx.localbkg_outer,
        grouper=None, options=_prep_options(),
        dq=ctx.dqarr if dq is None else dq,
        satstar_model_subtracted=np.zeros(SHAPE), label='t',
        near_sat_dist_pix=1.0,
        handoff_xy=ctx.handoff_xy if handoff else None,
        handoff_radius_pix=ctx.handoff_radius if handoff else 0.0)
    return res


def test_prepare_returns_valid_rate_core_to_the_fit(tmp_path, monkeypatch):
    ctx, img = _prepare(tmp_path, monkeypatch)
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    assert ctx.handoff_xy is not None
    assert not ctx.mask[core].any(), 'late-group core must be fittable'
    # the satstar fill must not overwrite the measured core with the model
    np.testing.assert_allclose(ctx.nan_replaced_data[core], img[core],
                               rtol=1e-5)
    res = _ctx_pass(ctx, handoff=True)
    assert _has_fit_near(res, BIG), 'the handed-off star must be catalogued'
    d = np.hypot(np.asarray(res['x_fit']) - BIG[0],
                 np.asarray(res['y_fit']) - BIG[1])
    flux = float(np.asarray(res['flux_fit'])[np.argmin(d)])
    true = BIG_AMP * 2 * np.pi * (2.574 / 2.3548) ** 2
    assert flux == pytest.approx(true, rel=0.05)


def test_prepare_without_implied_peak_reject_keeps_core_masked(tmp_path,
                                                               monkeypatch):
    """A fit-quality reject is not handed off: the frame is prepared exactly as
    before (core masked and model-filled), and the star has no daophot row.
    The component hand-off would give the core back, so it runs on a target
    where that is off by default."""
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate',
                      target=NO_DEFAULT_TARGET)
    assert ctx.handoff_xy is None
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    assert ctx.mask[core].all()
    assert np.all(ctx.nan_replaced_data[core] == 0.0)
    assert not _has_fit_near(_ctx_pass(ctx, handoff=False), BIG)


def test_prepare_never_restores_truly_lost_pixels(tmp_path, monkeypatch):
    ctx, _ = _prepare(tmp_path, monkeypatch, with_truly_lost=True)
    assert ctx.mask[50, 40], 'SATURATED & DO_NOT_USE has no rate; keep it masked'
    assert not ctx.mask[49, 39]


def _holed_resbg(level=4.0, hole=-20.0, r_hole=6.0):
    yy, xx = np.mgrid[:SHAPE[0], :SHAPE[1]]
    rr = np.hypot(xx - BIG[0], yy - BIG[1])
    bg = np.full(SHAPE, level)
    bg[rr < r_hole] = hole
    return bg, rr


def test_prepare_clips_resbg_hole_under_handed_off_star(tmp_path, monkeypatch,
                                                        capsys):
    """The resbg hole at a hand-off core must not leave a pedestal in the fitted
    data: within the clip radius they become crf - floor, not crf - hole.
    The component hand-off would add the same star a second time (2 star(s) in
    the log line), so this runs on a target where it is off by default."""
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    bg, rr = _holed_resbg()
    ctx, img = _prepare(tmp_path, monkeypatch, resbg=bg,
                        target=NO_DEFAULT_TARGET)
    assert ctx.handoff_xy is not None
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    hole = rr < 6.0
    np.testing.assert_allclose(ctx.nan_replaced_data[hole], img[hole] - 4.0,
                               atol=1e-3)
    assert hole[~core].any()
    far = rr > 16
    np.testing.assert_allclose(ctx.nan_replaced_data[far], img[far] - 4.0,
                               atol=1e-3)
    out = capsys.readouterr().out
    assert '[manual] hand-off resbg clip: 1 star(s), ' in out
    assert 'pixel(s) lowered, median 24 MJy/sr' in out


def test_prepare_leaves_resbg_hole_without_handoff(tmp_path, monkeypatch, capsys):
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    bg, rr = _holed_resbg()
    ctx, img = _prepare(tmp_path, monkeypatch, resbg=bg,
                        reject_reason='fit_quality_gate',
                        target=NO_DEFAULT_TARGET)
    assert ctx.handoff_xy is None
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    ring = (rr < 6.0) & ~core
    np.testing.assert_allclose(ctx.nan_replaced_data[ring], img[ring] + 20.0,
                               atol=1e-3)
    assert 'hand-off resbg clip' not in capsys.readouterr().out


def test_restore_skips_component_holding_an_accepted_satstar():
    dq = np.zeros(SHAPE, dtype=np.uint32)
    dq[20:30, 20:30] |= SAT
    data = np.ones(SHAPE)
    bad = np.zeros(SHAPE, bool)
    acc = Table({'xcentroid': [25.0], 'ycentroid': [25.0]})
    r = C._handoff_restore_pixels(dq, data, bad, np.array([[21.0, 21.0]]),
                                  acc, FWHM)
    assert not r.any()
    r = C._handoff_restore_pixels(dq, data, bad, np.array([[21.0, 21.0]]),
                                  None, FWHM)
    assert r.any()
    # capped at 3 FWHM from the hand-off position
    yy, xx = np.nonzero(r)
    assert np.hypot(xx - 21.0, yy - 21.0).max() <= 3 * FWHM


def test_restore_keeps_shared_component_outside_accepted_radius(capsys):
    """With ``accepted_excl_fwhm`` the component holding an accepted satstar
    is restored around the hand-off, except within that radius of the
    accepted centre; 0 restores as if there were no accepted satstar."""
    dq = np.zeros(SHAPE, dtype=np.uint32)
    dq[20:30, 20:30] |= SAT
    data = np.ones(SHAPE)
    bad = np.zeros(SHAPE, bool)
    acc = Table({'xcentroid': [25.0], 'ycentroid': [25.0]})
    hxy = np.array([[21.0, 21.0]])
    r = C._handoff_restore_pixels(dq, data, bad, hxy, acc, FWHM,
                                  accepted_excl_fwhm=1.5, label='t')
    assert r[21, 21]
    no_acc = C._handoff_restore_pixels(dq, data, bad, hxy, None, FWHM)
    yy, xx = np.mgrid[:SHAPE[0], :SHAPE[1]]
    inside = np.hypot(xx - 25.0, yy - 25.0) <= 1.5 * FWHM
    assert (no_acc & inside).any()
    assert np.array_equal(r, no_acc & ~inside)
    out = capsys.readouterr().out
    assert ('[t] hand-off restore: 1 of 1 selected SATURATED component(s) '
            'hold an accepted satstar and are kept; '
            f'{int((no_acc & inside).sum())} px within 1.5 FWHM') in out
    r0 = C._handoff_restore_pixels(dq, data, bad, hxy, acc, FWHM,
                                   accepted_excl_fwhm=0.0)
    assert np.array_equal(r0, no_acc)


def test_restore_accepted_radius_applies_to_every_selected_component():
    """The radius also masks pixels of a component that holds no accepted
    centre itself (an accepted star just outside it)."""
    dq = np.zeros(SHAPE, dtype=np.uint32)
    dq[20:30, 20:30] |= SAT
    acc = Table({'xcentroid': [31.0], 'ycentroid': [25.0]})
    hxy = np.array([[25.0, 25.0]])
    data, bad = np.ones(SHAPE), np.zeros(SHAPE, bool)
    assert C._handoff_restore_pixels(dq, data, bad, hxy, acc, FWHM)[25, 29]
    r = C._handoff_restore_pixels(dq, data, bad, hxy, acc, FWHM,
                                  accepted_excl_fwhm=1.5)
    assert r[25, 25]
    yy, xx = np.nonzero(r)
    assert np.hypot(xx - 31.0, yy - 25.0).min() > 1.5 * FWHM


def test_restore_accepted_radius_keeps_invalid_pixels_masked():
    dq = np.zeros(SHAPE, dtype=np.uint32)
    dq[20:30, 20:30] |= SAT
    dq[21, 22] |= L.dqflags.pixel['DO_NOT_USE']
    data = np.ones(SHAPE)
    data[22, 21] = np.nan
    bad = np.zeros(SHAPE, bool)
    bad[22, 22] = True
    acc = Table({'xcentroid': [25.0], 'ycentroid': [25.0]})
    r = C._handoff_restore_pixels(dq, data, bad, np.array([[21.0, 21.0]]),
                                  acc, FWHM, accepted_excl_fwhm=1.5)
    assert r[21, 21]
    assert not r[21, 22] and not r[22, 21] and not r[22, 22]


def test_restore_accepted_excl_fwhm_env(monkeypatch):
    var = 'DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM'
    monkeypatch.delenv(var, raising=False)
    assert C._daophot_handoff_restore_accepted_excl_fwhm() is None
    monkeypatch.setenv(var, '  ')
    assert C._daophot_handoff_restore_accepted_excl_fwhm() is None
    monkeypatch.setenv(var, '1.5')
    assert C._daophot_handoff_restore_accepted_excl_fwhm() == 1.5
    monkeypatch.setenv(var, '0')
    assert C._daophot_handoff_restore_accepted_excl_fwhm() == 0.0


@pytest.mark.parametrize('raw', ['abc', '-1', 'nan', 'inf'])
def test_restore_accepted_excl_fwhm_rejects_malformed_values(monkeypatch,
                                                             raw):
    monkeypatch.setenv('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM', raw)
    with pytest.raises(ValueError,
                       match='DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM'):
        C._daophot_handoff_restore_accepted_excl_fwhm()


def test_prepare_reads_restore_accepted_radius_env(tmp_path, monkeypatch,
                                                   capsys):
    """The frame preparation passes the env radius to the restore; unset, the
    restore runs as before and prints no restore line."""
    monkeypatch.delenv('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM',
                       raising=False)
    ctx, _ = _prepare(tmp_path / 'a', monkeypatch)
    assert ctx.handoff_xy is not None
    assert 'hand-off restore:' not in capsys.readouterr().out
    monkeypatch.setenv('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM', '1.5')
    ctx2, _ = _prepare(tmp_path / 'b', monkeypatch)
    assert '[manual] hand-off restore: 0 of 1 selected' in (
        capsys.readouterr().out)
    # no accepted satstar here: the same pixels are restored
    assert np.array_equal(ctx.mask, ctx2.mask)


# ---------------------------------------------------------------------------
# Fit-quality rejects whose recorded peaks say "not saturated"
# ---------------------------------------------------------------------------

def test_loader_hands_off_fit_quality_reject_below_half_floor(tmp_path):
    """gc-treasury o111 F480M: weakly saturated stars (implied peak ~1200-1400,
    observed ~850, floor 5000) whose satstar wing fit scored qfit 6-12 were
    fit_quality_gate rejects, never reached the implied-peak test, and so were
    not handed to daophot.  The recorded peaks now decide."""
    path = _write_rejected(tmp_path / 'r.fits', [
        (STAR[0], STAR[1], 'fit_quality_gate'),      # faint: handed off
        (50.0, 20.0, 'fit_quality_gate'),            # implied peak high: not
        (60.0, 20.0, 'fit_quality_gate'),            # observed peak high: not
        (80.0, 20.0, 'fit_quality_gate'),            # no implied peak: not
    ])
    _add_peaks(path, [(1220.0, 842.0, 5000.0), (2600.0, 842.0, 5000.0),
                      (1220.0, 2600.0, 5000.0), (np.nan, 842.0, 5000.0)])
    xy, r = C._gate_reject_handoff_xy(path, None, FWHM, label='t')
    assert xy is not None and xy.shape == (1, 2)
    np.testing.assert_allclose(xy[0], STAR)
    assert r == pytest.approx(max(1.0, 0.5 * FWHM))


def test_faint_fit_quality_reject_on_accepted_core_is_not_handed_off(tmp_path):
    path = _write_rejected(tmp_path / 'r.fits', [
        (BRIGHT[0] + 0.5, BRIGHT[1], 'fit_quality_gate')])
    _add_peaks(path, [(1220.0, 842.0, 5000.0)])
    assert C._gate_reject_handoff_xy(path, _accepted_table(), FWHM) == (None, 0.0)


def test_prepare_hands_off_faint_fit_quality_reject(tmp_path, monkeypatch):
    """End to end: the 7x7 late-group SATURATED core (bigger than the 5x5 fit
    box) of a faint fit-quality reject is given back to the fit and the star
    gets its daophot row at the right flux.  Without the hand-off its fit is
    fully masked (NaN) and removed by the non-positive-flux ban."""
    ctx, img = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate',
                        peaks=(1220.0, 842.0, 5000.0))
    assert ctx.handoff_xy is not None
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    assert not ctx.mask[core].any()
    np.testing.assert_allclose(ctx.nan_replaced_data[core], img[core],
                               rtol=1e-5)
    res = _ctx_pass(ctx, handoff=True)
    assert _has_fit_near(res, BIG)
    d = np.hypot(np.asarray(res['x_fit']) - BIG[0],
                 np.asarray(res['y_fit']) - BIG[1])
    flux = float(np.asarray(res['flux_fit'])[np.argmin(d)])
    true = BIG_AMP * 2 * np.pi * (2.574 / 2.3548) ** 2
    assert flux == pytest.approx(true, rel=0.05)


# ---------------------------------------------------------------------------
# Opt-in: hand off every SATURATED component without an accepted satstar
# (DAOPHOT_HANDOFF_UNACCEPTED_SAT=1)
# ---------------------------------------------------------------------------

def test_unaccepted_sat_components_exclude_accepted_cores():
    """Pre-fit severity-gate drops leave no rejected-table row; the component
    list reaches them.  A component on an accepted satstar is dropped."""
    dq = np.zeros(SHAPE, dtype=np.uint32)
    dq[20:25, 20:25] |= SAT                       # centre (22, 22): no satstar
    dq[60:65, 70:75] |= SAT                       # centre (72, 62): accepted
    acc = Table({'xcentroid': [72.3], 'ycentroid': [61.8]})
    xy = C._unaccepted_sat_component_xy(dq, acc, FWHM, label='t')
    assert xy is not None and xy.shape == (1, 2)
    np.testing.assert_allclose(xy[0], (22.0, 22.0))
    xy = C._unaccepted_sat_component_xy(dq, None, FWHM, label='t')
    assert xy.shape == (2, 2)
    assert C._unaccepted_sat_component_xy(np.zeros(SHAPE, np.uint32), acc,
                                          FWHM) is None
    assert C._unaccepted_sat_component_xy(None, acc, FWHM) is None


def test_prepare_hands_off_unaccepted_sat_component_when_enabled(tmp_path,
                                                                 monkeypatch):
    """A fit-quality reject with no recorded peaks (the loader does not hand it
    off) is recovered by the component hand-off when the env switch is on."""
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    ctx, img = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate')
    assert ctx.handoff_xy is not None
    assert ctx.handoff_radius == pytest.approx(max(1.0, 0.5 * 2.574))
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    assert not ctx.mask[core].any()
    np.testing.assert_allclose(ctx.nan_replaced_data[core], img[core],
                               rtol=1e-5)
    res = _ctx_pass(ctx, handoff=True)
    assert _has_fit_near(res, BIG)
    d = np.hypot(np.asarray(res['x_fit']) - BIG[0],
                 np.asarray(res['y_fit']) - BIG[1])
    flux = float(np.asarray(res['flux_fit'])[np.argmin(d)])
    true = BIG_AMP * 2 * np.pi * (2.574 / 2.3548) ** 2
    assert flux == pytest.approx(true, rel=0.05)


def test_prepare_component_handoff_off_by_default(tmp_path, monkeypatch):
    assert NO_DEFAULT_TARGET not in C._DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate',
                      target=NO_DEFAULT_TARGET)
    assert ctx.handoff_xy is None


def test_prepare_component_handoff_on_by_default_for_gc_treasury(
        tmp_path, monkeypatch):
    """gc-treasury is in _DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS: with the
    variable unset, the SATURATED component without an accepted satstar is
    handed off and its valid-rate core goes back to the fit."""
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate')
    assert ctx.handoff_xy is not None
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    assert not ctx.mask[core].any()


@pytest.mark.parametrize('raw', ['0', 'off', 'FALSE'])
def test_export_off_overrides_the_target_default(tmp_path, monkeypatch, raw):
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raw)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate')
    assert ctx.handoff_xy is None


def test_export_on_enables_the_handoff_for_any_target(tmp_path, monkeypatch):
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate',
                      target=NO_DEFAULT_TARGET)
    assert ctx.handoff_xy is not None


def test_gc_treasury_default_never_hands_off_on_miri(tmp_path, monkeypatch):
    """gc-treasury takes MIRI F770W in parallel; the target default must not
    reach it.  The NIRCam-only guard on the hand-off block is what stops it
    (review mutant P6), so drive the frame preparation with a MIRI
    instrument and the variable unset."""
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    _orig = L.load_data

    def _as_miri(filename):
        out = list(_orig(filename))
        out[5] = 'MIRI'
        return tuple(out)
    monkeypatch.setattr(L, 'load_data', _as_miri)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate')
    assert ctx.inst_token == 'miri'
    assert ctx.handoff_xy is None
    assert ctx.handoff_unaccepted_sat is False


@pytest.mark.parametrize('target, env, expected', [
    ('gc-treasury', None, True), (NO_DEFAULT_TARGET, None, False),
    ('gc-treasury', '0', False), (NO_DEFAULT_TARGET, '1', True)])
def test_prepare_records_the_resolved_handoff_state(tmp_path, monkeypatch,
                                                    target, env, expected):
    """The resolved switch rides on the frame context and is written to the
    per-frame catalog header (HNDOFFSA) by _save_manual_pass."""
    if env is None:
        monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    else:
        monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', env)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate',
                      target=target)
    assert ctx.handoff_unaccepted_sat is expected


def test_save_manual_pass_writes_hndoffsa():
    import inspect
    src = inspect.getsource(C._save_manual_pass)
    assert "result.meta['HNDOFFSA']" in src
    assert "getattr(ctx, 'handoff_unaccepted_sat', False)" in src


@pytest.mark.parametrize('target, expected', [
    ('gc-treasury', True), ('GC-Treasury', True), ('wd2', False),
    ('brick', False),
    ('w51', False), ('', False), (None, False)])
def test_unaccepted_sat_handoff_default(target, expected):
    opts = (types.SimpleNamespace() if target is None
            else types.SimpleNamespace(target=target))
    assert C._unaccepted_sat_handoff_default(opts) is expected


# ---------------------------------------------------------------------------
# Refinements: positivity guard, env switch, data floor, NaN-flux logging
# ---------------------------------------------------------------------------

def test_faint_fit_quality_reject_needs_positive_flux_and_implied_peak(
        tmp_path):
    """o111 F480M: 274 of the 1265 fit-quality rejects that pass the peak test
    have flux <= 0 or implied peak <= 0 -- unconstrained fits, not faint
    stars.  Only the positive one is handed off."""
    path = _write_rejected(tmp_path / 'r.fits', [
        (STAR[0], STAR[1], 'fit_quality_gate'),      # positive: handed off
        (50.0, 20.0, 'fit_quality_gate'),            # flux <= 0
        (60.0, 20.0, 'fit_quality_gate'),            # implied peak <= 0
        (80.0, 20.0, 'fit_quality_gate'),            # flux NaN
    ])
    _add_peaks(path, [(1220.0, 842.0, 5000.0), (1220.0, 842.0, 5000.0),
                      (-35.0, 842.0, 5000.0), (1220.0, 842.0, 5000.0)])
    t = Table.read(path)
    t['flux_fit'] = [1.4e4, -2.0e3, 1.4e4, np.nan]
    t.write(path, overwrite=True)
    xy, _ = C._gate_reject_handoff_xy(path, None, FWHM, label='t')
    assert xy is not None and xy.shape == (1, 2)
    np.testing.assert_allclose(xy[0], STAR)


def test_faint_fit_quality_handoff_env_switch_off(tmp_path, monkeypatch):
    monkeypatch.setenv('DAOPHOT_HANDOFF_FAINT_FIT_QUALITY', '0')
    path = _write_rejected(tmp_path / 'r.fits', [
        (STAR[0], STAR[1], 'fit_quality_gate'),
        (50.0, 20.0, 'implied_peak_gate'),
    ])
    _add_peaks(path, [(1220.0, 842.0, 5000.0), (1220.0, 842.0, 5000.0)])
    xy, _ = C._gate_reject_handoff_xy(path, None, FWHM, label='t')
    assert xy is not None and xy.shape == (1, 2)
    np.testing.assert_allclose(xy[0], (50.0, 20.0))


def _floor_scene():
    """Three SATURATED components: peak 1500, peak 400, and all-NaN SCI."""
    dq = np.zeros(SHAPE, dtype=np.uint32)
    sci = np.full(SHAPE, 10.0)
    dq[20:25, 20:25] |= SAT                       # centre (22, 22): peak 1500
    sci[22, 22] = 1500.0
    dq[60:65, 20:25] |= SAT                       # centre (22, 62): peak 400
    sci[60:65, 20:25] = 400.0
    dq[60:63, 70:73] |= SAT                       # centre (71, 61): all NaN
    sci[60:63, 70:73] = np.nan
    return dq, sci


def test_unaccepted_sat_components_respect_data_floor():
    """A SATURATED component whose finite data never reach the data floor is a
    spurious flag and is not handed off.  data_floor=0 hands off both
    components that have data; with no sci there is nothing to test, so all
    three are handed off."""
    dq, sci = _floor_scene()
    xy = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=sci,
                                        data_floor=1000.0, label='t')
    assert xy is not None and xy.shape == (1, 2)
    np.testing.assert_allclose(xy[0], (22.0, 22.0))
    xy = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=sci,
                                        data_floor=0.0)
    assert xy.shape == (2, 2)
    np.testing.assert_allclose(sorted(map(tuple, xy)),
                               [(22.0, 22.0), (22.0, 62.0)])
    assert C._unaccepted_sat_component_xy(
        dq, None, FWHM, sci=None, data_floor=1000.0).shape == (3, 2)
    assert C._unaccepted_sat_component_xy(
        dq, None, FWHM, sci=sci, data_floor=2000.0) is None


@pytest.mark.parametrize('floor', [0.0, None, 100.0])
def test_unaccepted_sat_component_without_finite_pixel_never_handed_off(
        floor, capsys):
    """o111 F480M with no floor: 477 of 3371 handed components had no finite
    pixel, so the restore step had nothing to give the fit and the position
    only gained the near-saturation exemption.  They are skipped at every
    floor, and the log line counts them."""
    dq, sci = _floor_scene()
    xy = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=sci,
                                        data_floor=floor, label='t')
    assert xy is not None
    assert not np.any(np.all(np.isclose(xy, (71.0, 61.0)), axis=1))
    assert len(xy) == 2
    out = capsys.readouterr().out
    assert '1 with no finite pixel' in out
    # a frame whose only SATURATED component has no finite pixel hands off
    # nothing
    only_nan = np.zeros(SHAPE, dtype=np.uint32)
    only_nan[60:63, 70:73] |= SAT
    assert C._unaccepted_sat_component_xy(only_nan, None, FWHM, sci=sci,
                                          data_floor=floor) is None


def test_daophot_handoff_xy_adds_components_only_when_enabled(tmp_path,
                                                              monkeypatch):
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'implied_peak_gate')])
    dq = np.zeros(SHAPE, dtype=np.uint32)
    sci = np.full(SHAPE, 10.0)
    dq[80:83, 80:83] |= SAT                       # no satstar row at all
    sci[81, 81] = 2500.0
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    xy, r = C._daophot_handoff_xy(dq, sci, None, path, FWHM,
                                  data_floor=1000.0, label='t')
    assert xy.shape == (1, 2)
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    xy, r = C._daophot_handoff_xy(dq, sci, None, path, FWHM,
                                  data_floor=1000.0, label='t')
    assert xy.shape == (2, 2)
    np.testing.assert_allclose(xy[1], (81.0, 81.0))
    assert r == pytest.approx(max(1.0, 0.5 * FWHM))
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM,
                                  data_floor=3000.0, label='t')
    assert xy.shape == (1, 2)


@pytest.mark.parametrize('satstar_floor, handoff_floor, handed', [
    ('5000', None, True),       # the finder's floor is not inherited
    ('5000', '1000', True),
    (None, '5000', False),      # the core peaks at ~3010
])
def test_prepare_component_handoff_uses_its_own_data_floor(
        tmp_path, monkeypatch, satstar_floor, handoff_floor, handed):
    """The frame preparation takes the floor from DAOPHOT_HANDOFF_DATA_FLOOR
    (default 0) and ignores the satstar finder's SATSTAR_DATA_FLOOR: the
    finder's 1000 MJy/sr F480M floor left 31-40 bright weakly saturated
    components per o111 frame unsubtracted."""
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    for name, val in (('SATSTAR_DATA_FLOOR', satstar_floor),
                      ('DAOPHOT_HANDOFF_DATA_FLOOR', handoff_floor)):
        if val is None:
            monkeypatch.delenv(name, raising=False)
        else:
            monkeypatch.setenv(name, val)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate')
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    if handed:
        assert ctx.handoff_xy is not None
        assert not ctx.mask[core].any()
    else:
        assert ctx.handoff_xy is None
        assert ctx.mask[core].all()


def test_handoff_data_floor_defaults_to_zero_and_ignores_satstar_floor(
        monkeypatch):
    """Unset (or blank), the hand-off floor is 0 whatever the satstar
    finder's floor is; setting it never changes the finder's resolution."""
    from jwst_gc_pipeline.reduction.saturated_star_finding import (
        _resolve_satstar_data_floor)
    monkeypatch.delenv('DAOPHOT_HANDOFF_DATA_FLOOR', raising=False)
    monkeypatch.delenv('SATSTAR_DATA_FLOOR', raising=False)
    finder_f480m = _resolve_satstar_data_floor('F480M')
    assert finder_f480m > 0          # the per-filter floor the hand-off skips
    assert C._daophot_handoff_data_floor() == 0.0
    monkeypatch.setenv('SATSTAR_DATA_FLOOR', '700')
    assert C._daophot_handoff_data_floor() == 0.0
    monkeypatch.setenv('DAOPHOT_HANDOFF_DATA_FLOOR', '  ')
    assert C._daophot_handoff_data_floor() == 0.0
    monkeypatch.setenv('DAOPHOT_HANDOFF_DATA_FLOOR', '250')
    assert C._daophot_handoff_data_floor() == pytest.approx(250.0)
    assert _resolve_satstar_data_floor('F480M') == pytest.approx(700.0)
    monkeypatch.delenv('SATSTAR_DATA_FLOOR')
    assert _resolve_satstar_data_floor('F480M') == pytest.approx(finder_f480m)


@pytest.mark.parametrize('raw', ['abc', '-5', 'nan', 'inf', '1e3x'])
def test_handoff_data_floor_rejects_malformed_values(monkeypatch, raw):
    monkeypatch.setenv('DAOPHOT_HANDOFF_DATA_FLOOR', raw)
    with pytest.raises(ValueError, match='DAOPHOT_HANDOFF_DATA_FLOOR'):
        C._daophot_handoff_data_floor()


def test_handoff_data_floor_read_only_when_component_handoff_on(
        tmp_path, monkeypatch):
    """With the component hand-off off (the default) the floor variable is
    never parsed, so a malformed value cannot fail a default run; with it on,
    the malformed value raises."""
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'implied_peak_gate')])
    dq, sci = _floor_scene()
    monkeypatch.setenv('DAOPHOT_HANDOFF_DATA_FLOOR', 'not-a-number')
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, label='t')
    assert xy.shape == (1, 2)
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    with pytest.raises(ValueError, match='DAOPHOT_HANDOFF_DATA_FLOOR'):
        C._daophot_handoff_xy(dq, sci, None, path, FWHM, label='t')
    # an explicit floor is used as given and the env is not read
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM,
                                  data_floor=1000.0, label='t')
    assert xy.shape == (2, 2)


def test_prepare_ignores_malformed_floor_when_component_handoff_off(
        tmp_path, monkeypatch):
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    monkeypatch.setenv('DAOPHOT_HANDOFF_DATA_FLOOR', 'not-a-number')
    ctx, _ = _prepare(tmp_path, monkeypatch, target=NO_DEFAULT_TARGET)
    assert ctx.handoff_xy is not None     # the implied-peak-gate reject


def test_daophot_handoff_xy_default_floor_is_zero(tmp_path, monkeypatch):
    """With the component hand-off on and no floor set, a component peaking
    at 400 (below the finder's F480M floor) is handed off; the all-NaN one
    is not."""
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'implied_peak_gate')])
    dq, sci = _floor_scene()
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    monkeypatch.delenv('DAOPHOT_HANDOFF_DATA_FLOOR', raising=False)
    monkeypatch.setenv('SATSTAR_DATA_FLOOR', '1000')
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, label='t')
    assert xy.shape == (3, 2)             # gate reject + 2 components
    np.testing.assert_allclose(xy[0], STAR)
    np.testing.assert_allclose(sorted(map(tuple, xy[1:])),
                               [(22.0, 22.0), (22.0, 62.0)])


# ---------------------------------------------------------------------------
# On/off env switches: 0/1, true/false, yes/no, on/off, any case
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('raw, default, expected', [
    (None, True, True), (None, False, False),
    ('', True, True), ('  ', False, False),
    ('1', False, True), ('0', True, False),
    ('true', False, True), ('False', True, False),
    (' YES ', False, True), ('no', True, False),
    ('On', False, True), ('OFF', True, False),
])
def test_handoff_env_flag_values(monkeypatch, raw, default, expected):
    if raw is None:
        monkeypatch.delenv('X_HANDOFF_FLAG', raising=False)
    else:
        monkeypatch.setenv('X_HANDOFF_FLAG', raw)
    assert C._handoff_env_flag('X_HANDOFF_FLAG', default) is expected


@pytest.mark.parametrize('raw', ['2', '1.0', 'maybe', 'tru', 'y', '-1'])
def test_handoff_env_flag_rejects_unknown_values(monkeypatch, raw):
    monkeypatch.setenv('X_HANDOFF_FLAG', raw)
    with pytest.raises(ValueError, match='X_HANDOFF_FLAG'):
        C._handoff_env_flag('X_HANDOFF_FLAG', True)


def test_faint_fit_quality_switch_accepts_words_and_rejects_typos(
        tmp_path, monkeypatch):
    path = _write_rejected(tmp_path / 'r.fits', [
        (STAR[0], STAR[1], 'fit_quality_gate'),
        (50.0, 20.0, 'implied_peak_gate'),
    ])
    _add_peaks(path, [(1220.0, 842.0, 5000.0), (1220.0, 842.0, 5000.0)])
    monkeypatch.setenv('DAOPHOT_HANDOFF_FAINT_FIT_QUALITY', 'False')
    xy, _ = C._gate_reject_handoff_xy(path, None, FWHM, label='t')
    assert xy.shape == (1, 2)
    monkeypatch.setenv('DAOPHOT_HANDOFF_FAINT_FIT_QUALITY', 'yes')
    xy, _ = C._gate_reject_handoff_xy(path, None, FWHM, label='t')
    assert xy.shape == (2, 2)
    monkeypatch.setenv('DAOPHOT_HANDOFF_FAINT_FIT_QUALITY', 'ture')
    with pytest.raises(ValueError, match='DAOPHOT_HANDOFF_FAINT_FIT_QUALITY'):
        C._gate_reject_handoff_xy(path, None, FWHM, label='t')
    # parsed before the missing-table early return, so every frame fails
    with pytest.raises(ValueError, match='DAOPHOT_HANDOFF_FAINT_FIT_QUALITY'):
        C._gate_reject_handoff_xy(None, None, FWHM, label='t')


def test_faint_fit_quality_handoff_is_on_by_default(tmp_path, monkeypatch):
    monkeypatch.delenv('DAOPHOT_HANDOFF_FAINT_FIT_QUALITY', raising=False)
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'fit_quality_gate')])
    _add_peaks(path, [(1220.0, 842.0, 5000.0)])
    xy, _ = C._gate_reject_handoff_xy(path, None, FWHM, label='t')
    assert xy is not None and xy.shape == (1, 2)


def test_component_switch_accepts_words_and_rejects_typos(tmp_path,
                                                          monkeypatch):
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'implied_peak_gate')])
    dq, sci = _floor_scene()
    monkeypatch.delenv('DAOPHOT_HANDOFF_DATA_FLOOR', raising=False)
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', 'TRUE')
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, label='t')
    assert xy.shape == (3, 2)
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', 'no')
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, label='t')
    assert xy.shape == (1, 2)
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', 'enable')
    with pytest.raises(ValueError, match='DAOPHOT_HANDOFF_UNACCEPTED_SAT'):
        C._daophot_handoff_xy(dq, sci, None, path, FWHM, label='t')


def test_prepare_component_handoff_env_floor_zero(tmp_path, monkeypatch):
    """DAOPHOT_HANDOFF_DATA_FLOOR=0 hands off a core the satstar floor
    (SATSTAR_DATA_FLOOR=5000) would have left masked."""
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    monkeypatch.setenv('SATSTAR_DATA_FLOOR', '5000')
    monkeypatch.setenv('DAOPHOT_HANDOFF_DATA_FLOOR', '0')
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate')
    core = np.zeros(SHAPE, bool)
    core[47:54, 37:44] = True
    assert ctx.handoff_xy is not None
    assert not ctx.mask[core].any()


def test_flux_ban_logs_nan_fits_separately(tmp_path, monkeypatch, capsys):
    """A fully masked fit box gives NaN flux; the ban's log line says so."""
    # the core must stay masked for the fit to be NaN: no component hand-off
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate',
                      target=NO_DEFAULT_TARGET)
    capsys.readouterr()
    _ctx_pass(ctx, handoff=False)
    out = capsys.readouterr().out
    assert 'with non-finite flux (fit had no usable pixels)' in out
    line = [ln for ln in out.splitlines() if 'non-finite flux' in ln][0]
    assert ' 1 with non-finite flux' in line


# ---------------------------------------------------------------------------
# Peak hand-off for large SATURATED components (env
# DAOPHOT_HANDOFF_PEAK_MIN_AREA, default 0 = off)
# ---------------------------------------------------------------------------

MERGED = ((30.2, 50.1), (36.3, 49.8), (35.8, 56.2))   # one merged component
LONE = (80.0, 20.0)                                    # small own component


def _merged_scene():
    """Three stars whose late-group SATURATED areas merge into one component
    (as in the wd2 core in F277W), plus one isolated small component.  Every
    SATURATED pixel has a valid rate."""
    yy, xx = np.mgrid[:SHAPE[0], :SHAPE[1]]
    sig = FWHM / 2.3548
    img = np.full(SHAPE, 10.0)
    for (x0, y0), amp in zip(MERGED + (LONE,), (20000., 12000., 16000., 3000.)):
        img += amp * np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * sig ** 2))
    img += np.random.default_rng(5).normal(0, 1.0, SHAPE)
    dq = np.where(img > 250.0, SAT, 0).astype(np.uint32)
    return img, dq


def _nearest(xy, star):
    return float(np.min(np.hypot(xy[:, 0] - star[0], xy[:, 1] - star[1])))


def test_merged_scene_is_one_large_component():
    from scipy import ndimage
    img, dq = _merged_scene()
    lab, n = ndimage.label((dq & SAT) != 0)
    assert n == 2
    labs = {int(lab[int(round(y)), int(round(x))]) for x, y in MERGED}
    assert len(labs) == 1
    assert int((lab == labs.pop()).sum()) > 60


def test_large_component_handed_off_at_its_peaks():
    """The centre of mass of the merged component is > 1.25 px (the exemption
    radius) from every star; its peaks are within 0.75 px of each one.  The
    small component keeps its centre of mass."""
    img, dq = _merged_scene()
    com = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img, label='t')
    assert com.shape == (2, 2)
    for star in MERGED:
        assert _nearest(com, star) > 0.5 * FWHM
    xy = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img, label='t',
                                        peak_min_area=40)
    assert xy.shape == (4, 2)
    for star in MERGED + (LONE,):
        assert _nearest(xy, star) < 0.75
    # an area threshold above the merged component's size changes nothing
    big = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img,
                                         peak_min_area=10 ** 6)
    np.testing.assert_allclose(big, com)
    # without sci there are no peaks to find
    nosci = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=None,
                                           peak_min_area=40)
    assert nosci.shape == (2, 2)


def test_peak_handoff_applies_data_floor_and_accepted_exclusion():
    """Peaks below the data floor are dropped, and so is a peak on an accepted
    satstar."""
    img, dq = _merged_scene()
    xy = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img,
                                        data_floor=14000.0, peak_min_area=40)
    # 20000 and 16000 peaks remain; 12000 and the 3000 component do not
    assert xy.shape == (2, 2)
    assert _nearest(xy, MERGED[1]) > 3
    acc = Table({'xcentroid': [MERGED[0][0]], 'ycentroid': [MERGED[0][1]]})
    xy = C._unaccepted_sat_component_xy(dq, acc, FWHM, sci=img,
                                        peak_min_area=40)
    assert xy.shape == (3, 2)
    assert _nearest(xy, MERGED[0]) > 3


def test_peak_handoff_collapses_a_lost_core_to_one_position():
    """A truly-lost (DO_NOT_USE, NaN) core gives one position at its centre,
    not a ring of peaks around it."""
    img, dq = _merged_scene()
    x0, y0 = int(round(MERGED[0][0])), int(round(MERGED[0][1]))
    dq[y0 - 1:y0 + 2, x0 - 1:x0 + 2] |= L.dqflags.pixel['DO_NOT_USE']
    img[y0 - 1:y0 + 2, x0 - 1:x0 + 2] = np.nan
    xy = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img,
                                        peak_min_area=40)
    assert xy.shape == (4, 2)
    d = np.hypot(xy[:, 0] - x0, xy[:, 1] - y0)
    assert int((d < 3).sum()) == 1
    assert float(d.min()) < 1e-9


def test_peak_handoff_gives_one_position_per_flat_top():
    """A flat top of tied values (here a 2x2 block at the brightest star)
    gives one position at its centre, not one per tied pixel."""
    img, dq = _merged_scene()
    x0, y0 = int(round(MERGED[0][0])), int(round(MERGED[0][1]))
    img[y0:y0 + 2, x0:x0 + 2] = img.max() + 1.0
    xy = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img,
                                        peak_min_area=40)
    assert xy.shape == (4, 2)
    d = np.hypot(xy[:, 0] - (x0 + 0.5), xy[:, 1] - (y0 + 0.5))
    assert int((d < 2).sum()) == 1
    assert float(d.min()) < 1e-9


def test_peak_handoff_logs_positions_per_component(capsys):
    img, dq = _merged_scene()
    C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img, label='t',
                                   peak_min_area=40)
    out = capsys.readouterr().out
    assert '1 of >= 40 px handed off at 3 peak(s)' in out
    assert 'median 3 / max 3 per component' in out


def _run_restored_pass(img, dq, handoff_xy):
    """``_run_pass`` with the frame preparation's pixel restore applied."""
    err = np.ones(SHAPE)
    restore = C._handoff_restore_pixels(dq, img, np.zeros(SHAPE, bool),
                                        handoff_xy, None, FWHM)
    seed = Table()
    seed['x_init'] = np.array([p[0] for p in MERGED], float)
    seed['y_init'] = np.array([p[1] for p in MERGED], float)
    seed['flux_init'] = np.full(len(MERGED), 2.0e4)
    res, _, _ = C._manual_phot_pass(
        data=img, mask=((dq & SAT) != 0) & ~restore, err=err,
        bad=np.zeros(SHAPE, bool), dao_psf_model=_gaussian_grid_psf(),
        init_params=seed, aperture_radius_pix=2 * FWHM, localbkg_inner=6,
        localbkg_outer=10, grouper=SourceGrouper(2 * FWHM), options=_options(),
        dq=dq, satstar_model_subtracted=np.zeros(SHAPE), label='t',
        near_sat_dist_pix=1.0, handoff_xy=handoff_xy,
        handoff_radius_pix=max(1.0, 0.5 * FWHM))
    return res


def test_peak_handoff_keeps_fits_the_centre_of_mass_loses():
    """With the centre-of-mass hand-off the near-saturation filter deletes
    the three merged-component fits; the peak hand-off keeps them at the
    right flux."""
    img, dq = _merged_scene()
    com = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img)
    res = _run_restored_pass(img, dq, com)
    assert not any(_has_fit_near(res, s) for s in MERGED)
    peaks = C._unaccepted_sat_component_xy(dq, None, FWHM, sci=img,
                                           peak_min_area=40)
    res = _run_restored_pass(img, dq, peaks)
    sig = FWHM / 2.3548
    for star, amp in zip(MERGED, (20000., 12000., 16000.)):
        assert _has_fit_near(res, star)
        d = np.hypot(np.asarray(res['x_fit']) - star[0],
                     np.asarray(res['y_fit']) - star[1])
        flux = float(np.asarray(res['flux_fit'])[np.argmin(d)])
        assert flux == pytest.approx(amp * 2 * np.pi * sig ** 2, rel=0.05)


def test_restore_accepted_radius_fits_neighbours_of_an_accepted_satstar():
    """The brightest star of the merged component is an accepted satstar
    (its model subtracted).  Its two neighbours are handed off at their
    peaks; the component skip leaves their cores masked and they get no fit,
    while the accepted-radius restore fits both at the right flux and keeps
    the accepted core masked."""
    img, dq = _merged_scene()
    sig = FWHM / 2.3548
    yy, xx = np.mgrid[:SHAPE[0], :SHAPE[1]]
    acc_model = 20000. * np.exp(-((xx - MERGED[0][0]) ** 2
                                  + (yy - MERGED[0][1]) ** 2) / (2 * sig ** 2))
    acc = Table({'xcentroid': [MERGED[0][0]], 'ycentroid': [MERGED[0][1]]})
    hxy = C._unaccepted_sat_component_xy(dq, acc, FWHM, sci=img,
                                         peak_min_area=40)
    assert _nearest(hxy, MERGED[0]) > 1.5 * FWHM
    assert _nearest(hxy, MERGED[1]) < 0.75 and _nearest(hxy, MERGED[2]) < 0.75
    seed = Table()
    seed['x_init'] = np.array([MERGED[1][0], MERGED[2][0]])
    seed['y_init'] = np.array([MERGED[1][1], MERGED[2][1]])
    seed['flux_init'] = np.full(2, 2.0e4)

    def run(excl):
        restore = C._handoff_restore_pixels(
            dq, img, np.zeros(SHAPE, bool), hxy, acc, FWHM,
            accepted_excl_fwhm=excl, label='t')
        mask = ((dq & SAT) != 0) & ~restore
        res, _, _ = C._manual_phot_pass(
            data=img - acc_model, mask=mask, err=np.ones(SHAPE),
            bad=np.zeros(SHAPE, bool), dao_psf_model=_gaussian_grid_psf(),
            init_params=seed, aperture_radius_pix=2 * FWHM, localbkg_inner=6,
            localbkg_outer=10, grouper=SourceGrouper(2 * FWHM),
            options=_options(), dq=dq, satstar_model_subtracted=acc_model,
            label='t', near_sat_dist_pix=1.0, handoff_xy=hxy,
            handoff_radius_pix=max(1.0, 0.5 * FWHM))
        return res, mask

    res, _ = run(None)
    assert not _has_fit_near(res, MERGED[1])
    assert not _has_fit_near(res, MERGED[2])
    res, mask = run(1.5)
    x0, y0 = int(round(MERGED[0][0])), int(round(MERGED[0][1]))
    assert mask[y0 - 1:y0 + 2, x0 - 1:x0 + 2].all()
    for star, amp in zip(MERGED[1:], (12000., 16000.)):
        assert _has_fit_near(res, star)
        d = np.hypot(np.asarray(res['x_fit']) - star[0],
                     np.asarray(res['y_fit']) - star[1])
        flux = float(np.asarray(res['flux_fit'])[np.argmin(d)])
        assert flux == pytest.approx(amp * 2 * np.pi * sig ** 2, rel=0.05)


def test_handoff_peak_min_area_env(monkeypatch):
    monkeypatch.delenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', raising=False)
    assert C._daophot_handoff_peak_min_area() == 0
    monkeypatch.setenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', '  ')
    assert C._daophot_handoff_peak_min_area() == 0
    monkeypatch.setenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', '50')
    assert C._daophot_handoff_peak_min_area() == 50


@pytest.mark.parametrize('target, phase, expected', [
    ('wd2', 'm7', True), ('WD2', 'M7', True),
    ('wd2', 'm3', False), ('wd2', 'm4', False), ('wd2', 'm5', False),
    ('wd2', 'm6', False), ('wd2', None, False),
    ('gc-treasury', 'm3', True), ('gc-treasury', 'm7', True),
    ('gc-treasury', None, True), ('arches', 'm7', False)])
def test_unaccepted_sat_handoff_default_phase(target, phase, expected):
    """wd2's default is m7-only (_DAOPHOT_HANDOFF_DEFAULT_PHASES); a target
    with no phase entry gets it in every phase."""
    opts = types.SimpleNamespace(target=target)
    assert C._unaccepted_sat_handoff_default(opts, phase=phase) is expected


def test_handoff_peak_min_area_target_default(monkeypatch):
    """wd2 defaults to 50 (#1125); other targets to 0; an export wins."""
    monkeypatch.delenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', raising=False)
    assert C._daophot_handoff_peak_min_area('wd2') == 50
    assert C._daophot_handoff_peak_min_area('WD2') == 50
    assert C._daophot_handoff_peak_min_area('gc-treasury') == 0
    assert C._daophot_handoff_peak_min_area(None) == 0
    monkeypatch.setenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', ' ')
    assert C._daophot_handoff_peak_min_area('wd2') == 50
    monkeypatch.setenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', '0')
    assert C._daophot_handoff_peak_min_area('wd2') == 0
    monkeypatch.setenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', '200')
    assert C._daophot_handoff_peak_min_area('wd2') == 200


@pytest.mark.parametrize('raw', ['abc', '-1', '2.5', 'nan'])
def test_handoff_peak_min_area_rejects_malformed_values(monkeypatch, raw):
    monkeypatch.setenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', raw)
    with pytest.raises(ValueError, match='DAOPHOT_HANDOFF_PEAK_MIN_AREA'):
        C._daophot_handoff_peak_min_area()


def test_daophot_handoff_xy_reads_peak_area_only_with_component_handoff(
        tmp_path, monkeypatch):
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'implied_peak_gate')])
    img, dq = _merged_scene()
    monkeypatch.setenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', 'not-a-number')
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    xy, _ = C._daophot_handoff_xy(dq, img, None, path, FWHM, data_floor=0.0,
                                  label='t')
    assert xy.shape == (1, 2)
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    with pytest.raises(ValueError, match='DAOPHOT_HANDOFF_PEAK_MIN_AREA'):
        C._daophot_handoff_xy(dq, img, None, path, FWHM, data_floor=0.0,
                              label='t')
    monkeypatch.delenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA')
    xy, _ = C._daophot_handoff_xy(dq, img, None, path, FWHM, data_floor=0.0,
                                  label='t')
    assert xy.shape == (3, 2)        # reject + 2 centres of mass
    monkeypatch.setenv('DAOPHOT_HANDOFF_PEAK_MIN_AREA', '40')
    xy, _ = C._daophot_handoff_xy(dq, img, None, path, FWHM, data_floor=0.0,
                                  label='t')
    assert xy.shape == (5, 2)        # reject + 3 peaks + 1 centre of mass


@pytest.mark.parametrize('filters, expected', [('F212N', False),
                                               ('f480m', True)])
def test_hndoffsa_records_the_filter_scope(tmp_path, monkeypatch, filters,
                                           expected):
    """The recorded switch is the one that ran: a bandpass outside
    DAOPHOT_HANDOFF_FILTERS runs with the component hand-off off, whatever
    the target default says, and HNDOFFSA must say so."""
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', filters)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate')
    assert ctx.handoff_unaccepted_sat is expected
