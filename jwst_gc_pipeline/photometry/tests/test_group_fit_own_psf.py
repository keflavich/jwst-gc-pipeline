"""A group of stars is fitted with the PSF of its own frame.

photutils 2.3 to 3.0 caches the model class of an N-star group under (N, PSF
class name) only, and the class holds the PSF it was built with.  A pair fitted
after a frame with another PSF could get that frame's PSF, until the garbage
collector removed the class.  ``gc.disable`` makes that window permanent here,
so the tests do not depend on when a collection runs.
"""
import gc
import types

import numpy as np
import pytest
from astropy.modeling.fitting import LevMarLSQFitter
from astropy.nddata import NDData
from astropy.table import Table
from photutils.detection import DAOStarFinder
from photutils.psf import GriddedPSFModel, PSFPhotometry, SourceGrouper

from jwst_gc_pipeline.photometry import cataloging as C
from jwst_gc_pipeline.photometry import crowdsource_catalogs_long as L
from jwst_gc_pipeline.photometry import psf_fitting as P

SHAPE = (60, 60)
NARROW, WIDE = 1.0, 2.0                       # PSF sigma, pixels
STARS = ((25.0, 30.0, 2.0e4), (28.4, 30.3, 1.0e4), (48.0, 12.0, 1.5e4))


@pytest.fixture
def no_gc():
    gc.collect()
    gc.disable()
    P.clear_group_model_cache()
    yield
    P.clear_group_model_cache()
    gc.enable()


def _psf(sigma):
    ov, half = 4, 48
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
    p = np.exp(-(xx ** 2 + yy ** 2) / (2 * (sigma * ov) ** 2))
    p /= p.sum() / ov ** 2
    return GriddedPSFModel(NDData(p[None], meta={'grid_xypos': [(0, 0)],
                                                 'oversampling': ov}))


def _image(sigma):
    yy, xx = np.mgrid[:SHAPE[0], :SHAPE[1]]
    img = np.zeros(SHAPE)
    for x, y, f in STARS:
        img += f / (2 * np.pi * sigma ** 2) * np.exp(
            -((xx - x) ** 2 + (yy - y) ** 2) / (2 * sigma ** 2))
    return img


def _seed():
    a = np.array(STARS)
    return Table({'x_init': a[:, 0] + 0.2, 'y_init': a[:, 1] - 0.1,
                  'flux_init': a[:, 2]})


def _kwargs(sigma):
    return dict(psf_model=_psf(sigma), fit_shape=(5, 5),
                grouper=SourceGrouper(5.0), fitter=LevMarLSQFitter(),
                aperture_radius=4)


def _flux_ratio(res):
    res = res[np.argsort(np.asarray(res['id']))]
    assert list(res['group_size']) == [2, 2, 1]
    return np.asarray(res['flux_fit'], float) / np.array([s[2] for s in STARS])


@pytest.mark.parametrize('make, extra', [
    (P._make_psfphotometry, {}),
    (P._make_iterative_psfphotometry,
     dict(finder=DAOStarFinder(threshold=1.0e6, fwhm=2.5), maxiters=1)),
], ids=['single-pass', 'iterative'])
def test_pair_after_a_frame_with_another_psf(no_gc, make, extra):
    first = make(localbkg_estimator=None, **_kwargs(WIDE), **extra)
    assert _flux_ratio(first(_image(WIDE), init_params=_seed())) == pytest.approx(1, abs=0.01)
    second = make(localbkg_estimator=None, **_kwargs(NARROW), **extra)
    assert _flux_ratio(second(_image(NARROW), init_params=_seed())) == pytest.approx(1, abs=0.01)


def test_manual_pass_after_a_plain_photutils_fit(no_gc):
    """The fit that leaves the class behind need not be one of ours."""
    PSFPhotometry(**_kwargs(WIDE))(_image(WIDE), init_params=_seed())
    zero = np.zeros(SHAPE, bool)
    res, _, _ = C._manual_phot_pass(
        data=_image(NARROW), mask=zero, err=np.ones(SHAPE), bad=zero,
        dao_psf_model=_psf(NARROW), init_params=_seed(), aperture_radius_pix=4,
        localbkg_inner=8, localbkg_outer=12,
        grouper=L.CappedSourceGrouper(5.0, max_size=10),
        options=types.SimpleNamespace(group=False, satstar_artifact_sigK=3.0,
                                      satstar_artifact_ratio=1.0),
        dq=np.zeros(SHAPE, np.uint32), satstar_model_subtracted=np.zeros(SHAPE),
        label='t', near_sat_dist_pix=1.0)
    assert _flux_ratio(res) == pytest.approx(1, abs=0.02)
