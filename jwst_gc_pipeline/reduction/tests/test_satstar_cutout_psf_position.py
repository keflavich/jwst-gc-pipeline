"""Satstar fits evaluate the PSF grid at the star's DETECTOR position (#1055).

``get_saturated_stars`` fits each saturated star on ``data[y0:y1, x0:x1]``
with ``x_0``/``y_0`` in cutout pixels.  ``GriddedPSFModel`` picks and
interpolates its nodes from ``x_0``/``y_0``, and the grids from ``get_psf``
have nodes at detector positions (0.5 ... 2047.5).  Without the cutout
origin, every star got the PSF of detector pixel ~(81, 81), the lower-left
node, wherever it really was (a 2-3% flux bias on a real F410M grid; 3-6% on
F480M per the issue).

A one-node grid cannot see this bug, so the grid here has four nodes whose
PSFs have very different widths.  The full ``get_saturated_stars`` needs real
PSF grids and a full frame, so its call sites are checked on the source, as in
``test_satstar_float_seed.py``.
"""
import ast
import inspect
import textwrap

import numpy as np
import pytest
from astropy.modeling.fitting import LevMarLSQFitter
from astropy.nddata import NDData
from astropy.table import QTable
from photutils.psf import GriddedPSFModel, PSFPhotometry

from jwst_gc_pipeline.reduction import saturated_star_finding as ssf

NODES = (0.5, 2047.5)
# node sigma (px): narrow at the lower-left node, wide everywhere else
SIGMAS = {(0.5, 0.5): 1.2, (2047.5, 0.5): 3.0,
          (0.5, 2047.5): 3.0, (2047.5, 2047.5): 3.0}


def _grid(oversampling=2, half=40, dx=0.0):
    """``dx`` [px] displaces every node PSF in x: a model whose centre is
    off, as a position-biased core would be."""
    n = 2 * half * oversampling + 1
    c = (n - 1) / 2.0
    yy, xx = np.mgrid[0:n, 0:n]
    data, xypos = [], []
    for y in NODES:
        for x in NODES:
            s = SIGMAS[(x, y)] * oversampling
            g = np.exp(-((xx - c - dx * oversampling) ** 2 + (yy - c) ** 2) / (2 * s ** 2))
            data.append(g / g.sum() * oversampling ** 2)
            xypos.append((x, y))
    return GriddedPSFModel(NDData(np.array(data),
                                  meta={'grid_xypos': xypos,
                                        'oversampling': oversampling}))


@pytest.fixture(scope='module')
def grid():
    return _grid()


# a star far from the lower-left node, and its production cutout (pad = 81)
X, Y, PAD = 1700.3, 1500.6, 81
X0, Y0 = int(round(X)) - PAD, int(round(Y)) - PAD


def _cutout_pixels():
    return np.mgrid[0:2 * PAD, 0:2 * PAD].astype(float)


def test_node_psfs_differ(grid):
    """Guard on the test itself: cutout-coordinate evaluation must be wrong."""
    yy, xx = _cutout_pixels()
    det = grid.evaluate(xx + X0, yy + Y0, 1.0, X, Y)
    cut = grid.evaluate(xx, yy, 1.0, X - X0, Y - Y0)
    assert np.max(np.abs(det - cut)) > 0.1 * det.max()


def test_cutout_view_equals_detector_evaluation(grid):
    yy, xx = _cutout_pixels()
    det = grid.evaluate(xx + X0, yy + Y0, 1.0, X, Y)
    view = ssf.psf_in_cutout_coords(grid, X0, Y0)
    np.testing.assert_allclose(view.evaluate(xx, yy, 1.0, X - X0, Y - Y0),
                               det, rtol=1e-12, atol=1e-15)
    # the same through Model.__call__ with parameters set (satstar_implied_peak)
    m = view.copy()
    m.flux, m.x_0, m.y_0 = 1.0, X - X0, Y - Y0
    np.testing.assert_allclose(m(xx, yy), det, rtol=1e-12, atol=1e-15)


def test_cutout_view_shares_the_grid(grid):
    view = ssf.psf_in_cutout_coords(grid, X0, Y0)
    assert view.data is grid.data
    assert isinstance(view, GriddedPSFModel)
    # copies keep the origin (PSFPhotometry and satstar_implied_peak copy)
    assert (view.copy()._cutout_xoff, view.copy()._cutout_yoff) == (X0, Y0)
    # the original grid is untouched
    yy, xx = _cutout_pixels()
    np.testing.assert_array_equal(grid.evaluate(xx, yy, 1.0, 5.0, 5.0),
                                  _grid().evaluate(xx, yy, 1.0, 5.0, 5.0))


def test_nested_views_add_their_origins(grid):
    yy, xx = _cutout_pixels()
    nested = ssf.psf_in_cutout_coords(ssf.psf_in_cutout_coords(grid, 1000, 900),
                                      X0 - 1000, Y0 - 900)
    np.testing.assert_allclose(nested.evaluate(xx, yy, 1.0, X - X0, Y - Y0),
                               grid.evaluate(xx + X0, yy + Y0, 1.0, X, Y),
                               rtol=1e-12, atol=1e-15)


def test_non_gridded_models_pass_through():
    from photutils.psf import CircularGaussianPRF
    m = CircularGaussianPRF(fwhm=2.0)
    assert ssf.psf_in_cutout_coords(m, 100, 200) is m


def _masked_core_fit(model, data, mask):
    init = QTable()
    init['x'] = [X - X0]
    init['y'] = [Y - Y0]
    phot = PSFPhotometry(psf_model=model, fit_shape=41, aperture_radius=10,
                         fitter=LevMarLSQFitter())
    return phot(data, init_params=init, mask=mask)


def test_masked_core_fit_recovers_flux_at_detector_position(grid):
    """The production fit: a saturated (masked) core in a cutout far from the
    lower-left node.  The cutout view recovers the flux; the bare grid does
    not."""
    flux = 1.0e6
    yy, xx = _cutout_pixels()
    data = grid.evaluate(xx + X0, yy + Y0, flux, X, Y)
    mask = (xx - (X - X0)) ** 2 + (yy - (Y - Y0)) ** 2 < 3.0 ** 2

    res = _masked_core_fit(ssf.psf_in_cutout_coords(grid, X0, Y0), data, mask)
    assert float(res['flux_fit'][0]) == pytest.approx(flux, rel=1e-4)
    assert float(res['x_fit'][0]) + X0 == pytest.approx(X, abs=1e-3)
    assert float(res['y_fit'][0]) + Y0 == pytest.approx(Y, abs=1e-3)

    bare = _masked_core_fit(grid, data, mask)
    assert abs(float(bare['flux_fit'][0]) / flux - 1) > 0.05


# ---- split fit: STPSF position, hybrid flux (#1479) ------------------------

def _bounded_phot(psf_grid):
    phot = PSFPhotometry(psf_model=ssf.psf_in_cutout_coords(psf_grid, X0, Y0),
                         fit_shape=41, aperture_radius=10, fitter=LevMarLSQFitter())
    for pname, c in (('x_0', X - X0), ('y_0', Y - Y0)):
        getattr(phot.psf_model, pname).bounds = (c - 4.0, c + 4.0)
    return phot


def _split_case(grid):
    flux = 1.0e6
    yy, xx = _cutout_pixels()
    data = grid.evaluate(xx + X0, yy + Y0, flux, X, Y)
    err = np.sqrt(data + 25.0)
    mask = (xx - (X - X0)) ** 2 + (yy - (Y - Y0)) ** 2 < 3.0 ** 2
    init = QTable()
    init['x'] = [X - X0 + 0.4]
    init['y'] = [Y - Y0 - 0.3]
    return flux, data, err, mask, init


def test_split_fit_takes_the_position_from_one_grid_and_the_flux_from_the_other(grid):
    """The star is drawn with ``grid`` (STPSF); the "hybrid" is the same grid
    displaced by 0.25 px.  Fitted alone, the hybrid puts the star 0.25 px off;
    split, the position is the STPSF one and the flux is the hybrid's at that
    position."""
    flux, data, err, mask, init = _split_case(grid)
    shifted = _grid(dx=0.25)
    free = _bounded_phot(shifted)(data, init_params=init, mask=mask, error=err)
    assert float(free['x_fit'][0]) + X0 == pytest.approx(X - 0.25, abs=0.01)

    hyb, pos = _bounded_phot(shifted), _bounded_phot(grid)
    hyb.psf_model.x_0.bounds = (X - X0 - 3.0, X - X0 + 3.0)
    res = ssf._split_position_flux_fit(hyb, pos, data, init, mask, err)
    assert float(res['x_fit'][0]) + X0 == pytest.approx(X, abs=1e-3)
    assert float(res['y_fit'][0]) + Y0 == pytest.approx(Y, abs=1e-3)
    assert float(res['flux_fit_posfit'][0]) == pytest.approx(flux, rel=1e-4)
    # the position fit ran inside the hybrid's bounds, with a free position
    assert pos.psf_model.x_0.bounds == hyb.psf_model.x_0.bounds
    assert not pos.psf_model.x_0.fixed
    # the flux is the hybrid's with the position fixed at the STPSF one
    assert hyb.psf_model.x_0.fixed and hyb.psf_model.y_0.fixed
    at = _bounded_phot(shifted)
    ssf._set_position_fixed(at.psf_model, True)
    fixed_init = QTable({'x': [float(res['x_fit'][0])], 'y': [float(res['y_fit'][0])]})
    ref = at(data, init_params=fixed_init, mask=mask, error=err)
    assert float(res['flux_fit'][0]) == pytest.approx(float(ref['flux_fit'][0]), rel=1e-6)
    assert abs(float(res['flux_fit'][0]) / flux - 1) > 1e-3
    # its position errors are the position fit's
    pos_only = _bounded_phot(grid)(data, init_params=init, mask=mask, error=err)
    for col in ('x_err', 'y_err'):
        assert float(res[col][0]) == pytest.approx(float(pos_only[col][0]), rel=1e-6)


def test_split_fit_returns_none_when_the_position_fit_fails(grid):
    flux, data, err, mask, init = _split_case(grid)
    hyb = _bounded_phot(_grid(dx=0.25))

    class _NoPosition:
        psf_model = _bounded_phot(grid).psf_model

        def __call__(self, data, **kw):
            return QTable({'x_fit': [np.nan], 'y_fit': [np.nan], 'flux_fit': [np.nan]})

    assert ssf._split_position_flux_fit(hyb, _NoPosition(), data, init, mask, err) is None
    # the hybrid's position is left free for the fit the caller falls back to
    assert not hyb.psf_model.x_0.fixed and not hyb.psf_model.y_0.fixed


# ---- one in-FOV satstar fit: when the split runs, and what it returns ------

SEED = (X - X0 + 0.4, Y - Y0 - 0.3)
POS = (X - X0 + 0.05, Y - Y0 - 0.02)
# what get_saturated_stars hands over; every fit must receive these objects
DATA = np.zeros((2 * PAD, 2 * PAD))
MASK = np.zeros((2 * PAD, 2 * PAD), dtype=bool)
ERR = np.ones((2 * PAD, 2 * PAD))


class _StubPhot:
    """Stands in for ``PSFPhotometry``: records each call's ``init_params``,
    whether the model's position was fixed then, and the data, mask and error
    it was given, and returns one row at the given position (``init_params``'
    position when ``row`` is None)."""

    def __init__(self, psf_model, row=None, flux=1.0):
        self.psf_model, self.row, self.flux, self.calls = psf_model, row, flux, []
        self.inputs = []

    def __call__(self, data, init_params=None, mask=None, error=None):
        self.inputs.append((data, mask, error))
        x, y = (self.row if self.row is not None
                else (float(init_params['x'][0]), float(init_params['y'][0])))
        self.calls.append({'x': float(init_params['x'][0]), 'y': float(init_params['y'][0]),
                           'fixed': bool(self.psf_model.x_0.fixed)})
        return QTable({'x_fit': [x], 'y_fit': [y], 'flux_fit': [self.flux],
                       'x_err': [0.5], 'y_err': [0.5]})


def _infov(monkeypatch, grid, *, split_grid, pos_row=POS, **flags):
    """Run ``_fit_infov_satstar`` with the hybrid and the STPSF position fit
    stubbed; returns the result, the hybrid stub and the position stubs."""
    made = []

    def _make(psf_model=None, **kw):
        made.append(_StubPhot(psf_model, row=pos_row, flux=2.0))
        made[-1].kwargs = kw
        return made[-1]
    monkeypatch.setattr(ssf, 'PSFPhotometry', _make)
    hyb = _StubPhot(ssf.psf_in_cutout_coords(grid, X0, Y0), flux=3.0)
    ssf._set_position_fixed(hyb.psf_model, False)
    init = QTable({'x': [SEED[0]], 'y': [SEED[1]]})
    kw = dict(is_miri=False, nc_lock=False, large_infov=False)
    kw.update(flags)
    res = ssf._fit_infov_satstar(hyb, DATA, init, MASK, ERR,
                                 split_pos_grid=split_grid, x0=X0, y0=Y0,
                                 pos_phot_kwargs={'fit_shape': 41}, label='source 7',
                                 **kw)
    return res, hyb, made


def test_infov_fit_splits_a_bounded_nircam_fit(monkeypatch, grid):
    res, hyb, made = _infov(monkeypatch, grid, split_grid=_grid(dx=0.1))
    assert len(made) == 1 and made[0].kwargs == {'fit_shape': 41}
    # the position model is a cutout view of the split grid at this cutout
    assert isinstance(made[0].psf_model, ssf._CutoutOriginGriddedPSF)
    assert (made[0].psf_model._cutout_xoff, made[0].psf_model._cutout_yoff) == (X0, Y0)
    assert made[0].calls == [{'x': SEED[0], 'y': SEED[1], 'fixed': False}]
    # the hybrid ran once, at the STPSF position, with the position fixed
    assert hyb.calls == [{'x': POS[0], 'y': POS[1], 'fixed': True}]
    assert float(res['flux_fit'][0]) == 3.0 and float(res['flux_fit_posfit'][0]) == 2.0


@pytest.mark.parametrize('flag', ['nc_lock', 'is_miri', 'large_infov'])
def test_infov_fit_does_not_split_a_locked_miri_or_large_psf_fit(monkeypatch, grid, flag):
    """A locked fit has no position to take from STPSF; MIRI and the large
    spike-resolving PSF fit as before.  Their rows get a NaN
    ``flux_fit_posfit`` so a split frame's catalog has one column set."""
    res, hyb, made = _infov(monkeypatch, grid, split_grid=_grid(dx=0.1), **{flag: True})
    assert made == []
    assert hyb.calls == [{'x': SEED[0], 'y': SEED[1], 'fixed': False}]
    assert float(res['flux_fit'][0]) == 3.0
    assert 'flux_fit_posfit' in res.colnames and np.isnan(res['flux_fit_posfit'][0])


def test_infov_fit_falls_back_to_the_free_hybrid_fit(monkeypatch, grid, capsys):
    """No finite STPSF position: the hybrid fits as it would unsplit, with a
    free position from the seed, and ``flux_fit_posfit`` is NaN."""
    res, hyb, made = _infov(monkeypatch, grid, split_grid=_grid(dx=0.1),
                            pos_row=(np.nan, np.nan))
    assert len(made) == 1 and len(made[0].calls) == 1
    assert hyb.calls == [{'x': SEED[0], 'y': SEED[1], 'fixed': False}]
    assert float(res['flux_fit'][0]) == 3.0 and np.isnan(res['flux_fit_posfit'][0])
    assert 'STPSF position fit failed for source 7' in capsys.readouterr().out


def test_infov_fit_without_a_split_grid_adds_no_column(monkeypatch, grid):
    res, hyb, made = _infov(monkeypatch, grid, split_grid=None)
    assert made == []
    assert hyb.calls == [{'x': SEED[0], 'y': SEED[1], 'fixed': False}]
    assert 'flux_fit_posfit' not in res.colnames


@pytest.mark.parametrize('pos_row', [POS, (np.nan, np.nan)], ids=['position', 'no-position'])
@pytest.mark.parametrize('split', [True, False], ids=['split-grid', 'no-split-grid'])
def test_infov_fit_hands_every_fit_the_data_mask_and_error(monkeypatch, grid, split, pos_row):
    """The STPSF position fit, the hybrid at that position and the free
    fallback all fit the cutout, mask and error (the background-scatter error,
    SATSTAR_ERR_BKG_SCATTER) that get_saturated_stars handed over."""
    res, hyb, made = _infov(monkeypatch, grid, split_grid=_grid(dx=0.1) if split else None,
                            pos_row=pos_row)
    assert len(made) == int(split) and len(hyb.inputs) == 1
    for stub in made + [hyb]:
        assert stub.inputs
        for data, mask, error in stub.inputs:
            assert data is DATA and mask is MASK and error is ERR


# ---- call sites in get_saturated_stars -------------------------------------

@pytest.fixture(scope='module')
def tree():
    return ast.parse(textwrap.dedent(inspect.getsource(ssf.get_saturated_stars)))


def _assigned(tree, name):
    return [n.value for n in ast.walk(tree) if isinstance(n, ast.Assign)
            and any(getattr(t, 'id', None) == name for t in n.targets)]


def _calls_view(node):
    return any(isinstance(n, ast.Call)
               and getattr(n.func, 'id', None) == 'psf_in_cutout_coords'
               and len(n.args) == 3
               and [getattr(a, 'id', None) for a in n.args[1:]] == ['x0', 'y0']
               for n in ast.walk(node))


@pytest.mark.parametrize('name', ['_forced_psf'])
def test_forced_psf_is_a_cutout_view(tree, name):
    values = _assigned(tree, name)
    assert values, name
    assert all(_calls_view(v) for v in values), name


def test_infov_fit_psf_is_a_cutout_view(tree):
    """``_infov_psf`` is the fit, model-image, envelope and halo-hook PSF.  The
    only non-view assignment allowed is the per-source default before the
    cutout exists."""
    values = _assigned(tree, '_infov_psf')
    views = [v for v in values if _calls_view(v)]
    assert views, 'in-FOV PSF is never the cutout view'
    for v in values:
        if not _calls_view(v):
            assert isinstance(v, ast.Name) and v.id == 'big_grid', ast.unparse(v)
    # the PSFPhotometry model is the view
    names = [getattr(v, 'id', None) for v in _phot_models(tree)]
    assert names and set(names) == {'_psf_for_fit'}, names


def _phot_models(tree):
    return [kw.value for n in ast.walk(tree) if isinstance(n, ast.Call)
            and getattr(n.func, 'id', None) == 'PSFPhotometry'
            for kw in n.keywords if kw.arg == 'psf_model']


def test_split_position_psf_is_a_cutout_view_of_the_split_grid():
    """The split fit's STPSF position model (#1479) is a view of its own grid
    at this cutout."""
    helper = ast.parse(textwrap.dedent(inspect.getsource(ssf._fit_infov_satstar)))
    names = [getattr(v, 'id', None) for v in _phot_models(helper)]
    assert names == ['_pos_psf_for_fit'], names
    pos_psf = _assigned(helper, '_pos_psf_for_fit')
    assert pos_psf and all(_calls_view(v) for v in pos_psf)
    assert all(getattr(v.args[0], 'id', None) == 'split_pos_grid' for v in pos_psf)


def test_infov_fit_gets_the_loop_state_and_the_hybrid_fit_settings(tree):
    """``get_saturated_stars`` hands ``_fit_infov_satstar`` this source's lock,
    MIRI and large-PSF state, the split grid and cutout origin, and the
    hybrid ``PSFPhotometry``'s own settings for the position fit."""
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)
             and getattr(n.func, 'id', None) == '_fit_infov_satstar']
    assert len(calls) == 1
    call = calls[0]
    assert [getattr(a, 'id', None) for a in call.args] == [
        'psfphot', 'cutout_fit', 'init_params']
    kw = {k.arg: k.value for k in call.keywords}
    expect = {'mask': 'mask', 'error': 'err_cutout_eff',
              'split_pos_grid': '_split_pos_grid', 'x0': 'x0', 'y0': 'y0',
              'is_miri': '_is_miri', 'nc_lock': '_nc_lock',
              'large_infov': '_use_large_infov'}
    assert {k: getattr(kw.get(k), 'id', None) for k in expect} == expect
    assert ast.unparse(kw['label']) == "f'source {ii + 1}'"
    hybrid = [n for n in ast.walk(tree) if isinstance(n, ast.Call)
              and getattr(n.func, 'id', None) == 'PSFPhotometry'
              and any(k.arg == 'psf_model' and getattr(k.value, 'id', None) == '_psf_for_fit'
                      for k in n.keywords)]
    assert len(hybrid) == 1
    hyb_kw = {k.arg: ast.unparse(k.value) for k in hybrid[0].keywords if k.arg != 'psf_model'}
    pos_kw = kw['pos_phot_kwargs']
    assert isinstance(pos_kw, ast.Call) and getattr(pos_kw.func, 'id', None) == 'dict'
    assert {k.arg: ast.unparse(k.value) for k in pos_kw.keywords} == hyb_kw


def test_split_position_grid_is_loaded_without_the_core(tree):
    """The split fit's position grid is ``get_psf(..., apply_core=False)``."""
    loads = [v for v in _assigned(tree, '_split_pos_grid') if isinstance(v, ast.Call)]
    assert loads
    for v in loads:
        assert getattr(v.func, 'id', None) == 'get_psf'
        kw = {k.arg: k.value for k in v.keywords}
        assert isinstance(kw.get('apply_core'), ast.Constant) and kw['apply_core'].value is False
    psf_for_fit = [v for v in _assigned(tree, '_psf_for_fit')
                   if not (isinstance(v, ast.Name) and v.id == 'big_grid')]
    assert psf_for_fit and all(getattr(v, 'id', None) == '_infov_psf'
                               for v in psf_for_fit)


PSF_NAMES = {'big_grid', 'big_grid_large', '_infov_psf', '_psf_for_fit',
             '_psf_for_model', '_forced_psf'}


def test_no_psf_is_called_with_shifted_coordinates(tree):
    """``psf(xx - x_fit, yy - y_fit)`` leaves ``x_0`` at its default, so the
    grid picks the node at detector (0, 0).  Every evaluation goes through
    ``.evaluate(x, y, flux, x_0, y_0)`` on a cutout view instead."""
    bad = [ast.unparse(n) for n in ast.walk(tree) if isinstance(n, ast.Call)
           and isinstance(n.func, ast.Name) and n.func.id in PSF_NAMES]
    assert not bad, bad


def test_evaluations_use_a_cutout_view(tree):
    """``.evaluate`` is only called on the cutout views, never on the bare
    detector grids."""
    bad = [ast.unparse(n) for n in ast.walk(tree) if isinstance(n, ast.Call)
           and isinstance(n.func, ast.Attribute) and n.func.attr == 'evaluate'
           and getattr(n.func.value, 'id', None) in {'big_grid', 'big_grid_large'}]
    assert not bad, bad


# ---- no double correction: every PSF is read ONCE at the detector position --
# A cutout view given DETECTOR coordinates adds the origin a second time; the
# bare grid given CUTOUT coordinates adds it zero times (#1055).  Both read
# the wrong node.  The halo-mode hooks are the two sites that take different
# coordinate systems, so each is pinned to its pairing.

def _calls(tree, name):
    return [n for n in ast.walk(tree) if isinstance(n, ast.Call)
            and getattr(n.func, 'id', None) == name]


def _names(node):
    return {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}


def _bound(call, func):
    """The AST argument of ``call`` for each parameter of ``func``, whether it
    was passed by position or by keyword."""
    params = list(inspect.signature(func).parameters)
    out = dict(zip(params, call.args))
    out.update({kw.arg: kw.value for kw in call.keywords if kw.arg})
    return out


VIEW_NAMES = {'_infov_psf', '_psf_for_fit', '_psf_for_model', '_forced_psf'}


def _assigns_to(tree, name):
    return [n for n in ast.walk(tree)
            if isinstance(n, (ast.Assign, ast.AugAssign, ast.AnnAssign))
            and name in {t.id for tgt in (n.targets if isinstance(n, ast.Assign) else [n.target])
                         for t in ast.walk(tgt) if isinstance(t, ast.Name)}]


def test_halo_mode_hook_reads_the_cutout_view_in_cutout_coordinates(tree):
    from jwst_gc_pipeline.photometry.satstar_halo_modes import satstar_halo_mode_ratios
    calls = _calls(tree, 'satstar_halo_mode_ratios')
    assert calls
    for c in calls:
        b = _bound(c, satstar_halo_mode_ratios)
        assert getattr(b['cutout'], 'id', None) == 'cutout_fit', ast.unparse(c)
        assert getattr(b['psf_model'], 'id', None) == '_psf_for_fit', ast.unparse(c)
        pos = ast.unparse(b['positions'])
        assert "result['x_fit']" in pos and "result['y_fit']" in pos, pos


def test_wide_halo_mode_hook_reads_the_bare_grid_in_detector_coordinates(tree):
    from jwst_gc_pipeline.photometry.satstar_halo_modes import satstar_halo_mode_ratios_wide
    calls = _calls(tree, 'satstar_halo_mode_ratios_wide')
    assert calls
    for c in calls:
        b = _bound(c, satstar_halo_mode_ratios_wide)
        assert getattr(b['data'], 'id', None) == 'data', ast.unparse(c)
        psf = b['psf_model']
        # only the bare grids: no view, no call that could build one
        assert not any(isinstance(n, ast.Call) for n in ast.walk(psf)), ast.unparse(psf)
        assert 'big_grid' in _names(psf), ast.unparse(psf)
        assert _names(psf) <= {'big_grid', 'big_grid_large', '_use_large_infov'}, ast.unparse(psf)
        assert {'x_centroid', 'y_centroid'} <= _names(b['positions']), ast.unparse(b['positions'])
    # x_centroid / y_centroid are the fitted cutout position plus the origin
    for axis in ('x', 'y'):
        col = [n for n in ast.walk(tree) if isinstance(n, ast.Assign)
               and any(ast.unparse(t) == f"result['{axis}centroid']" for t in n.targets)]
        assert col, axis
        for n in col:
            assert isinstance(n.value, ast.BinOp) and isinstance(n.value.op, ast.Add), ast.unparse(n)
            assert {f'{axis}0'} <= _names(n.value), ast.unparse(n)
            assert f"result['{axis}_fit']" in ast.unparse(n.value), ast.unparse(n)
        for n in _assigns_to(tree, f'{axis}_centroid'):
            assert f"result['{axis}centroid']" in ast.unparse(n.value), ast.unparse(n)


@pytest.mark.parametrize('name', ['big_grid', 'big_grid_large'])
def test_bare_grids_are_never_rebound_to_a_view(tree, name):
    """The wide-hook check above trusts the NAME ``big_grid``: a later
    ``big_grid = _psf_for_fit`` (or a view built in place) would pass it.  The
    bare grids are only ever loaded, indexed or unset."""
    for n in _assigns_to(tree, name):
        v = getattr(n, 'value', None)
        if v is None:
            continue
        assert not (_names(v) & VIEW_NAMES), ast.unparse(n)
        assert not any(isinstance(m, ast.Call)
                       and getattr(m.func, 'id', None) == 'psf_in_cutout_coords'
                       for m in ast.walk(v)), ast.unparse(n)


def test_wide_halo_ratios_refuse_a_cutout_view(grid):
    from jwst_gc_pipeline.photometry.satstar_halo_modes import satstar_halo_mode_ratios_wide
    frame = np.zeros((2048, 2048))
    err = np.ones_like(frame)
    dq = np.zeros(frame.shape, np.uint32)
    for view in (ssf.psf_in_cutout_coords(grid, X0, Y0),
                 ssf.psf_in_cutout_coords(grid, 0, 0),
                 ssf.psf_in_cutout_coords(ssf.psf_in_cutout_coords(grid, X0, Y0), 5, 5)):
        with pytest.raises(TypeError, match='cutout origin twice'):
            satstar_halo_mode_ratios_wide(frame, err, dq, view, [(X, Y)], 400.0)
    # the bare grid is accepted
    satstar_halo_mode_ratios_wide(frame, err, dq, grid, [(X, Y)], 400.0)


def test_implied_peak_reads_the_grid_once_at_the_detector_position(grid):
    """The implied-peak gate copies ``_psf_for_fit``: the copy keeps the
    origin, so the view at cutout coordinates is the grid at the detector
    position, and either wrong pairing is not."""
    view = ssf.psf_in_cutout_coords(grid, X0, Y0)
    assert view.copy()._cutout_xoff == X0 and view.copy()._cutout_yoff == Y0
    truth = float(grid.evaluate(np.array([X]), np.array([Y]), 1.0, X, Y)[0])
    once = ssf.satstar_implied_peak(1.0, view, X - X0, Y - Y0)
    twice = ssf.satstar_implied_peak(1.0, view, X, Y)
    never = ssf.satstar_implied_peak(1.0, grid, X - X0, Y - Y0)
    assert once == pytest.approx(truth, rel=1e-9)
    assert abs(twice / truth - 1) > 0.1 and abs(never / truth - 1) > 0.1


# ---- the image a split fit subtracts (SATSTAR_EPSF_CORE_SUBTRACT_STPSF_FILTERS) --

def _split_row(**cols):
    row = {'x_fit': X - X0, 'y_fit': Y - Y0, 'flux_fit': 90.0,
           'flux_fit_precap': 90.0, 'flux_fit_posfit': 100.0}
    row.update(cols)
    return QTable({k: [v] for k, v in row.items() if v is not None})


def _drawn(grid, flux):
    yy, xx = _cutout_pixels()
    return np.maximum(grid.evaluate(xx + X0, yy + Y0, flux, X, Y), 0)


def test_split_subtraction_image_is_the_position_grid_at_its_own_flux(grid):
    """At the star's detector position, not the cutout one (#1055)."""
    image = ssf._split_subtraction_image(np.ones((2 * PAD, 2 * PAD)), _split_row(),
                                         ssf.psf_in_cutout_coords(grid, X0, Y0))
    np.testing.assert_allclose(image, _drawn(grid, 100.0), rtol=1e-12, atol=1e-15)


def test_split_subtraction_image_keeps_the_recovered_core_cap(grid):
    """The cap cut flux_fit from 90 to 45: the STPSF flux is halved too."""
    image = ssf._split_subtraction_image(
        np.ones((2 * PAD, 2 * PAD)), _split_row(flux_fit=45.0),
        ssf.psf_in_cutout_coords(grid, X0, Y0))
    np.testing.assert_allclose(image, _drawn(grid, 50.0), rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize('posfit', [None, np.nan, 0.0, -3.0])
def test_split_subtraction_image_keeps_the_hybrid_without_an_stpsf_flux(grid, posfit):
    """A fit that was not split, or whose position fit gave no positive flux."""
    hybrid = np.ones((2 * PAD, 2 * PAD))
    row = _split_row(flux_fit_posfit=posfit)
    assert ssf._split_subtraction_image(
        hybrid, row, ssf.psf_in_cutout_coords(grid, X0, Y0)) is hybrid


def test_split_subtraction_image_is_clipped_at_zero():
    """A grid may dip below zero in its wings; the subtracted image, like the
    hybrid one, never adds light."""
    class Dipping:
        def evaluate(self, xx, yy, flux, x, y):
            return np.where(xx > x, -flux, flux)
    image = ssf._split_subtraction_image(
        np.ones((2 * PAD, 2 * PAD)), _split_row(), Dipping())
    right = _cutout_pixels()[1] > X - X0
    assert right.any() and not right.all()
    np.testing.assert_array_equal(image, np.where(right, 0.0, 100.0))


if __name__ == '__main__':
    pytest.main([__file__])
