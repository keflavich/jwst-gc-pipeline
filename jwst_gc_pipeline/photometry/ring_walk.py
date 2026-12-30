"""Per-exposure fits that walked off their star onto a neighbour's Airy ring.

The free-position fit solves a 5x5 px box around each seed.  A neighbour in the
same fit group is fitted together with the source; a neighbour in another group
is not, so its light stays in the box.  Next to a much brighter star the fit can
then leave its seed and settle on the star's ring a few px away.  It ends with a
good ``qfit``, because the ring light is really there, and is typically 1-3 mag
brighter than the star it started on.  The exposure loses the star, and a source
that no other exposure confirms enters the catalog and the model image.

Distance alone does not separate these fits from good ones: most fits that move
more than 2 px end on a real star that had no seed of its own.  What separates
them is the light at the end position once the models of the other fitted stars
are removed.  A real star keeps its flux; ring light disappears, because the
neighbour's own model contains it.

:func:`refit_ring_walks` measures that flux for every fit that moved more than
``min_walk_pix``.  Where less than ``max_flux_ratio`` of the fitted flux is left,
the fit is replaced by forced photometry at its seed (position fixed) on the
same neighbour-subtracted frame.  Every other fit is left as it is.

The test uses one exposure only.  A cosmic ray or detector artifact that holds
its flux in this exposure passes it; telling those from stars needs the other
exposures (``lone_fit_check``, at the merge).
"""
from dataclasses import dataclass

import numpy as np
from astropy.table import Table
from photutils.background import LocalBackground
from scipy.spatial import cKDTree

from .psf_fitting import forced_psf_photometry

__all__ = ['RingWalkParams', 'local_forced_flux', 'brightness_tiers',
           'refit_ring_walks']

#: Two sources closer than this can put light in each other's 5x5 box: model
#: images are rendered on 21x21 stamps (10 px) and the box reaches 2 px.
TIER_RADIUS_PIX = 12.0
#: A refit seed this close to another row's fit is that row's star.
DUPLICATE_PIX = 1.0


@dataclass(frozen=True)
class RingWalkParams:
    #: only fits that moved more than this from their seed are tested
    min_walk_pix: float = 2.0
    #: a tested fit is replaced when the flux left at its end position is below
    #: this fraction of its fitted flux
    max_flux_ratio: float = 0.5

    def __post_init__(self):
        if not self.min_walk_pix > 0:
            raise ValueError(f'min_walk_pix must be > 0, got {self.min_walk_pix}')
        if not 0 < self.max_flux_ratio < 1:
            raise ValueError('max_flux_ratio must be between 0 and 1, got '
                             f'{self.max_flux_ratio}')


def local_forced_flux(image, psf_model, x, y, *, error, excluded, annulus,
                      fit_shape=(5, 5)):
    """Forced PSF flux at fixed positions above the local background.

    The background is the median in ``annulus`` (inner, outer radius in px), as
    in the free fit, but measured on ``image``: with the neighbours' models
    removed it no longer contains their light.

    Returns a dict of arrays ``flux``, ``flux_err``, ``bkg``, ``qfit`` and
    ``npix`` (pixels used).  ``flux`` is NaN where the box leaves the image or
    has no usable pixel.
    """
    x = np.atleast_1d(np.asarray(x, dtype=float))
    y = np.atleast_1d(np.asarray(y, dtype=float))
    out = {k: np.full(x.size, np.nan) for k in ('flux', 'flux_err', 'bkg', 'qfit')}
    out['npix'] = np.zeros(x.size, dtype=int)
    ok = np.isfinite(x) & np.isfinite(y)
    if not ok.any():
        return out
    excluded = excluded | ~np.isfinite(image)
    image = np.where(excluded, 0.0, image)
    bkg = np.atleast_1d(LocalBackground(*annulus)(image, x[ok], y[ok],
                                                  mask=excluded))
    bkg = np.where(np.isfinite(bkg), bkg, 0.0)
    seed = Table({'x_init': x[ok], 'y_init': y[ok]})
    kwargs = dict(error=error, mask=excluded, fit_shape=fit_shape)
    fit = forced_psf_photometry(image, psf_model, seed, **kwargs)
    # the solve is linear in the data, so a constant b adds b * (flux of ones)
    ones = forced_psf_photometry(np.ones_like(image), psf_model, seed, **kwargs)
    flux = np.asarray(fit['flux_fit'], float) - bkg * np.asarray(ones['flux_fit'],
                                                                 float)
    npix = np.asarray(fit['n_pixels_fit'], int)
    qfit = np.full(flux.size, np.nan)
    hy, hx = fit_shape[0] // 2, fit_shape[1] // 2
    for k, (xs, ys) in enumerate(zip(x[ok], y[ok])):
        if not (np.isfinite(flux[k]) and flux[k] > 0):
            continue
        ix, iy = int(round(xs)), int(round(ys))
        box = (slice(iy - hy, iy + hy + 1), slice(ix - hx, ix + hx + 1))
        yy, xx = np.mgrid[box].astype(float)
        resid = image[box] - bkg[k] - psf_model.evaluate(xx, yy, flux[k], xs, ys)
        qfit[k] = np.abs(resid[~excluded[box]]).sum() / flux[k]
    for name, val in (('flux', flux), ('flux_err', fit['flux_err']),
                      ('bkg', bkg), ('qfit', qfit), ('npix', npix)):
        out[name][ok] = val
    return out


def brightness_tiers(x, y, brightness, radius=TIER_RADIUS_PIX):
    """Solve order, brightest first: 0 for a source with no brighter one within
    ``radius`` px, otherwise one more than the largest tier among those."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    bright = np.asarray(brightness, dtype=float)
    bright = np.where(np.isfinite(bright), bright, -np.inf)
    tier = np.zeros(x.size, dtype=int)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 2:
        return tier
    rows = np.flatnonzero(ok)
    near = cKDTree(np.column_stack([x[rows], y[rows]])).query_ball_point(
        np.column_stack([x[rows], y[rows]]), radius)
    order = np.lexsort((rows, -bright[rows]))
    rank = np.empty(rows.size, dtype=int)
    rank[order] = np.arange(rows.size)
    for k in order:
        ahead = [j for j in near[k] if rank[j] < rank[k]]
        if ahead:
            tier[rows[k]] = tier[rows[ahead]].max() + 1
    return tier


def _column(table, name):
    return np.asarray(np.ma.filled(np.ma.asarray(table[name], dtype=float),
                                   np.nan))


def refit_ring_walks(results, data, *, model_of, error, excluded, psf_model,
                     annulus, params=RingWalkParams()):
    """Replace the fits of ``results`` that ended on a neighbour's ring.

    Parameters
    ----------
    results : `~astropy.table.Table`
        One exposure's fits, with ``x_init``, ``y_init``, ``x_fit``, ``y_fit``
        and ``flux_fit``.  Changed in place: ``ring_walk_ratio`` (flux left at
        the end position over the fitted flux; NaN for a fit that was not
        tested) and ``ring_walk_refit`` are added, and a refit row gets the
        seed position, the forced flux, its error, background and ``qfit``.
    data : 2D array
        The frame the fits were made on.
    model_of : callable
        ``model_of(keep)`` renders the rows ``keep`` (bool array) of ``results``
        in their current state on the frame.
    error, excluded : 2D arrays
        1-sigma errors, and ``True`` for pixels the fit must not use.
    psf_model : model
        Anything with ``evaluate(x, y, flux, x_0, y_0)``.
    annulus : (float, float)
        Radii (px) of the local-background annulus of the free fit.
    params : `RingWalkParams`

    Returns
    -------
    drop : bool array
        Rows to remove: ring fits whose seed is within ``DUPLICATE_PIX`` of the
        fit of another row, so the star is already in the table.
    info : dict of int
        ``n_walk`` fits tested, ``n_ring`` found on a ring, ``n_refit`` refit at
        their seed, ``n_duplicate`` in ``drop``.
    """
    n = len(results)
    drop = np.zeros(n, dtype=bool)
    x0, y0 = _column(results, 'x_init'), _column(results, 'y_init')
    x1, y1 = _column(results, 'x_fit'), _column(results, 'y_fit')
    flux = _column(results, 'flux_fit')
    with np.errstate(invalid='ignore'):
        walk = (np.hypot(x1 - x0, y1 - y0) > params.min_walk_pix) & (flux > 0)
    ratio = np.full(n, np.nan)
    ring = np.zeros(n, dtype=bool)
    results['ring_walk_ratio'] = ratio.astype('float32')
    results['ring_walk_refit'] = np.zeros(n, dtype=bool)
    info = dict(n_walk=int(walk.sum()), n_ring=0, n_refit=0, n_duplicate=0)
    if not walk.any():
        return drop, info

    measure = dict(error=error, excluded=excluded, annulus=annulus)

    def rows_mask(rows):
        keep = np.zeros(n, dtype=bool)
        keep[rows] = True
        return keep

    # --- is the light at the end position the source's own? ---
    # Brightest first: a tested fit that holds its flux is a star, and its light
    # is removed before the fainter tested fits near it are measured.
    frame = data - model_of(~walk)
    idx = np.flatnonzero(walk)
    tier = brightness_tiers(x1[idx], y1[idx], flux[idx])
    for t in range(tier.max() + 1):
        rows = idx[tier == t]
        left = local_forced_flux(frame, psf_model, x1[rows], y1[rows], **measure)
        ratio[rows] = left['flux'] / flux[rows]
        with np.errstate(invalid='ignore'):
            ring[rows] = ratio[rows] < params.max_flux_ratio
        if not ring[rows].all():
            frame = frame - model_of(rows_mask(rows[~ring[rows]]))
    results['ring_walk_ratio'] = ratio.astype('float32')
    info['n_ring'] = int(ring.sum())
    if not ring.any():
        return drop, info

    # --- put the ring fits back on their seeds ---
    # ``frame`` now has every fit removed except the ring fits.
    idx = np.flatnonzero(ring)
    others = np.flatnonzero(~ring & np.isfinite(x1 + y1))
    if others.size:
        dist, _ = cKDTree(np.column_stack([x1[others], y1[others]])).query(
            np.column_stack([np.where(np.isfinite(x0[idx]), x0[idx], -1e6),
                             np.where(np.isfinite(y0[idx]), y0[idx], -1e6)]))
        drop[idx[dist < DUPLICATE_PIX]] = True
    if 'keep_in_fit' in results.colnames:
        # stays in the fit whatever happens; only its listing is withdrawn
        kept = drop & np.asarray(results['keep_in_fit'], dtype=bool)
        results['keep_in_fit_listed'] &= ~kept
        drop &= ~kept
    info['n_duplicate'] = int(drop.sum())
    idx = idx[~drop[idx]]
    if not idx.size:
        return drop, info
    first = local_forced_flux(frame, psf_model, x0[idx], y0[idx], **measure)
    tier = brightness_tiers(x0[idx], y0[idx], first['flux'])
    if 'forced_refit' not in results.colnames:
        results['forced_refit'] = np.zeros(n, dtype=bool)
    for t in range(tier.max() + 1):
        rows = idx[tier == t]
        fit = local_forced_flux(frame, psf_model, x0[rows], y0[rows], **measure)
        results['flux_fit'][rows] = np.where(fit['flux'] < 0, 0.0, fit['flux'])
        results['x_fit'][rows], results['y_fit'][rows] = x0[rows], y0[rows]
        for name, key in (('flux_err', 'flux_err'), ('local_bkg', 'bkg'),
                          ('qfit', 'qfit')):
            if name in results.colnames:
                results[name][rows] = fit[key]
        results['ring_walk_refit'][rows] = True
        results['forced_refit'][rows] = True
        frame = frame - model_of(rows_mask(rows))
    info['n_refit'] = int(idx.size)
    return drop, info
