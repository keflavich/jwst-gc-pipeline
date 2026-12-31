"""Merged rows that rest on one doubtful fit: is their light in the other exposures?

A row of the merged catalog can come from a single exposure although others
cover the position.  ``cmz.one_frame_ghosts`` lists two kinds that are mostly not
stars: (A) the fit moved more than 2 px from its seed, (B) the fit sits within
6 px of the detector edge.  Those rules alone would also remove real stars, for
example one that the other exposures blend with a neighbour.

This check asks the other exposures directly.  On each exposure that covers the
position, its residual image (data minus saturated stars minus its fitted stars)
is measured with forced PSF photometry at the position of the row.  A star that
the exposure did not fit still has its light there.  The row is a ghost when at
least one exposure could have shown it and none does:

* no exposure but its own has a fit within the match radius, of any flux;
* at least one covering exposure has enough usable pixels and low enough noise
  to exclude the row's flux (``flux + n_sigma * noise`` below
  ``max_flux_ratio`` of it);
* no covering exposure with enough usable pixels has more than
  ``max_flux_ratio`` of it.

Needs the other exposures, so it runs at the merge and not in the per-exposure
fit.  Removing the row there takes it out of the vetted catalog, of the model
image rendered from that catalog, and of the seed list of the next phase.
"""
import os
from dataclasses import dataclass

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from scipy.spatial import cKDTree

from .psf_fitting import annulus_scatter_sigma
from .ring_walk import local_forced_flux
from .xexp_reconcile import (frame_catalog_names, saturated_rows,
                             split_catalog_name)

__all__ = ['LoneFitError', 'LoneFitParams', 'lone_fit_candidates',
           'light_in_exposures', 'absent_from_other_exposures',
           'lone_ghost_rows', 'residual_path', 'read_exposure',
           'drop_lone_ghosts']

#: DQ bit of a pixel the pipeline marked unusable.
DO_NOT_USE = 1


class LoneFitError(RuntimeError):
    """The check cannot be made from the files at hand."""


@dataclass(frozen=True)
class LoneFitParams:
    #: the row's light is missing from an exposure that holds less than this
    #: fraction of its flux
    max_flux_ratio: float = 0.3
    #: noise margin of the exposure that has to exclude the row's flux
    n_sigma: float = 1.0
    #: usable pixels (of 25) an exposure needs in the fit box
    min_good_pix: int = 20

    def __post_init__(self):
        if not 0 < self.max_flux_ratio < 1:
            raise ValueError('max_flux_ratio must be between 0 and 1, got '
                             f'{self.max_flux_ratio}')


def lone_fit_candidates(merged, catalogs, *, flux='flux'):
    """Indices of the unsaturated rows of ``merged`` that rule A or rule B of
    ``cmz.one_frame_ghosts`` marks, with the per-exposure catalogs it was merged
    from; and the measurement behind the rules (dict of arrays, one entry per
    index)."""
    from jwst_gc_pipeline.cmz.one_frame_ghosts import (
        measure_one_frame_fits, one_frame_ghost_rule)
    sky = SkyCoord(merged['skycoord'])
    ra, dec = np.asarray(sky.ra.deg, float), np.asarray(sky.dec.deg, float)
    value = np.asarray(np.ma.filled(np.ma.asarray(merged[flux], dtype=float),
                                    np.nan))
    with np.errstate(invalid='ignore'):
        use = np.flatnonzero(np.isfinite(ra) & np.isfinite(dec) & (value > 0)
                             & np.isfinite(value) & ~saturated_rows(merged))
    if not use.size or not len(catalogs):
        return np.zeros(0, dtype=int), {}
    numbers, _ = measure_one_frame_fits(ra[use], dec[use], value[use], catalogs)
    walked, edge = one_frame_ghost_rule(numbers['drift'], numbers['edge'],
                                        numbers['nfound'], numbers['ncover'])
    pick = walked | edge
    out = {k: v[pick] for k, v in numbers.items()}
    out['rule_a'], out['rule_b'] = walked[pick], edge[pick]
    return use[pick], out


def _fits_at(sky, flux, exp):
    """``(has_fit, same_fit)`` of each row in one exposure: a fit within the
    match radius, and one that also has the row's flux."""
    from jwst_gc_pipeline.cmz.one_frame_ghosts import MATCH_ARCSEC, MATCH_DMAG
    has, same = np.zeros(flux.size, bool), np.zeros(flux.size, bool)
    fra, fdec, fflux = (np.asarray(exp[k], dtype=float)
                        for k in ('fit_ra', 'fit_dec', 'fit_flux'))
    ok = np.isfinite(fra) & np.isfinite(fdec)
    if not (ok.any() and flux.size):
        return has, same
    ra0, dec0 = sky.ra.deg[0], sky.dec.deg[0]

    def plane(a, d):
        dra = (a - ra0 + 180.0) % 360.0 - 180.0
        return np.column_stack([dra * np.cos(np.radians(dec0)), d - dec0]) * 3600.0

    near = cKDTree(plane(fra[ok], fdec[ok])).query_ball_point(
        plane(sky.ra.deg, sky.dec.deg), MATCH_ARCSEC)
    fflux = fflux[ok]
    for k, j in enumerate(near):
        if j:
            has[k] = True
            with np.errstate(invalid='ignore', divide='ignore'):
                same[k] = bool(np.any(np.abs(2.5 * np.log10(fflux[j] / flux[k]))
                                      < MATCH_DMAG))
    return has, same


def light_in_exposures(ra, dec, flux, exposures, *, annulus):
    """Forced flux at each position on every exposure's residual image.

    ``exposures`` yields dicts, one per exposure: ``image`` (residual, NaN where
    unusable), ``wcs`` (``world_to_pixel``), ``psf_model``, and the exposure's own
    fits ``fit_ra``, ``fit_dec`` (deg), ``fit_flux``.

    Returns arrays of shape (rows, exposures): ``ratio`` (forced flux over
    ``flux``), ``noise`` (its error over ``flux``, from the scatter of the
    residual image around the position), ``npix`` (usable pixels in the box; 0
    where the exposure does not cover the position), ``has_fit`` and
    ``same_fit`` (a fit within the match radius; one with the row's flux).
    """
    from jwst_gc_pipeline.cmz.one_frame_ghosts import COVER_MARGIN_PIX
    flux = np.asarray(flux, dtype=float)
    sky = SkyCoord(np.asarray(ra, dtype=float), np.asarray(dec, dtype=float),
                   unit='deg')
    cols = dict(ratio=[], noise=[], npix=[], has_fit=[], same_fit=[])
    for exp in exposures:
        image = np.asarray(exp['image'], dtype=float)
        ny, nx = image.shape
        x, y = (np.asarray(v, dtype=float) for v in exp['wcs'].world_to_pixel(sky))
        with np.errstate(invalid='ignore'):
            edge = np.minimum.reduce([x, y, nx - 1 - x, ny - 1 - y])
            rows = np.flatnonzero(edge > COVER_MARGIN_PIX)
        ratio, noise = np.full(flux.size, np.nan), np.full(flux.size, np.nan)
        npix = np.zeros(flux.size, int)
        if rows.size:
            bad = ~np.isfinite(image)
            got = local_forced_flux(image, exp['psf_model'], x[rows], y[rows],
                                    error=np.ones_like(image), excluded=bad,
                                    annulus=annulus)
            scatter = annulus_scatter_sigma(image, ~bad, x[rows], y[rows],
                                            *annulus)
            ratio[rows] = got['flux'] / flux[rows]
            # flux_err is for a pixel error of 1
            noise[rows] = got['flux_err'] * scatter / flux[rows]
            npix[rows] = got['npix']
        has, same = _fits_at(sky, flux, exp)
        for key, val in (('ratio', ratio), ('noise', noise), ('npix', npix),
                         ('has_fit', has), ('same_fit', same)):
            cols[key].append(val)
    return {k: (np.column_stack(v) if v else np.zeros((flux.size, 0)))
            for k, v in cols.items()}


def absent_from_other_exposures(light, params=LoneFitParams()):
    """``True`` where the other exposures show that a row's light is not there.

    ``light`` is the result of :func:`light_in_exposures`; the exposure with a
    fit of the row's flux is the row's own.  See the module docstring for the
    rule.
    """
    own = light['same_fit'].astype(bool)
    fitted = (light['has_fit'].astype(bool) & ~own).any(axis=1)
    other = (light['npix'] >= params.min_good_pix) & ~own
    with np.errstate(invalid='ignore'):
        excludes = other & (light['ratio'] + params.n_sigma * light['noise']
                            < params.max_flux_ratio)
        shows = other & (light['ratio'] >= params.max_flux_ratio)
    return ~fitted & excludes.any(axis=1) & ~shows.any(axis=1)


def lone_ghost_rows(merged, catalogs, exposure_of, *, annulus,
                    params=LoneFitParams(), log=print):
    """Rows of ``merged`` to remove, with the numbers behind the decision.

    ``catalogs`` are the per-exposure catalogs the table was merged from.
    ``exposure_of(path)`` returns, for one of them, the dict described in
    :func:`light_in_exposures`.

    Returns ``(ghost, info)``: ``ghost`` is a bool array over ``merged``; ``info``
    has ``index`` (tested rows), ``ghost`` (of those), the rule numbers and
    ``light``.
    """
    ghost = np.zeros(len(merged), dtype=bool)
    index, numbers = lone_fit_candidates(merged, catalogs)
    if not index.size:
        log('lone-fit check: no row rests on one doubtful fit')
        return ghost, dict(index=index, ghost=np.zeros(0, bool))
    sky = SkyCoord(merged['skycoord'])[index]
    flux = np.asarray(merged['flux'], dtype=float)[index]
    light = light_in_exposures(sky.ra.deg, sky.dec.deg, flux,
                               (exposure_of(p) for p in catalogs),
                               annulus=annulus)
    absent = absent_from_other_exposures(light, params)
    ghost[index[absent]] = True
    log(f'lone-fit check: {index.size} rows rest on one doubtful fit '
        f'({int(numbers["rule_a"].sum())} moved, {int(numbers["rule_b"].sum())} at '
        f'the edge); the light of {int(absent.sum())} is missing from the other '
        f'exposures -> removed')
    return ghost, dict(index=index, ghost=absent, light=light, **numbers)


def residual_path(catalog_path, *, filt, pipeline_dir, stem):
    """The residual image that one per-exposure pass wrote beside its catalog.

    Both names end in the same exposure, option, phase and merge-label tokens;
    ``stem(detector)`` gives what comes before them in the image name.
    """
    parts = split_catalog_name(os.path.basename(catalog_path), filt)
    if parts is None:
        raise LoneFitError(f'{catalog_path}: not a per-exposure catalog name')
    detector, _, tail = parts
    return os.path.join(pipeline_dir, f'{stem(detector)}{tail}_residual.fits')


def read_exposure(catalog_path, residual, psf_model, *, wcs_loader):
    """The dict :func:`light_in_exposures` needs, for one exposure on disk.

    Unusable pixels (not finite, DO_NOT_USE, or without a valid error) are NaN.
    """
    from jwst_gc_pipeline.cmz.one_frame_ghosts import read_frame_fits
    fits_ = read_frame_fits(catalog_path)
    with fits.open(residual) as hdul:
        image = hdul['SCI'].data.astype(float)
        err = hdul['ERR'].data
        bad = (hdul['DQ'].data & DO_NOT_USE) > 0
        with np.errstate(invalid='ignore'):
            bad |= ~(np.isfinite(err) & (err > 0))
        wcs = wcs_loader(hdul)
    return dict(image=np.where(bad, np.nan, image), wcs=wcs, psf_model=psf_model,
                fit_ra=fits_.ra, fit_dec=fits_.dec, fit_flux=fits_.flux)


def drop_lone_ghosts(vetted, *, filt, catalog_dir, stem, psf_for, annulus,
                     wcs_loader, params=LoneFitParams(), log=print):
    """``vetted`` without the rows whose light is missing from the other exposures.

    The per-exposure catalogs are the ``fn<i>`` cards of the merge, read from
    ``catalog_dir``; the residual images are read from its ``pipeline``
    subdirectory.  ``psf_for(detector)`` returns the PSF model of the fit.
    The table's meta records ``LONECHK`` (rows tested) and ``LONEDROP`` (rows
    removed).

    Raises
    ------
    LoneFitError
        The table names no per-exposure catalog, a name in it is not one of a
        per-exposure catalog, or a file is missing.  Which rows to remove cannot
        be decided then.
    """
    names = frame_catalog_names(vetted.meta)
    if not names:
        raise LoneFitError('the merged table records no per-exposure catalogs '
                           '(no fn cards)')
    pipeline_dir = os.path.join(catalog_dir, 'pipeline')
    catalogs = [os.path.join(catalog_dir, name) for name in names]
    residuals = {p: residual_path(p, filt=filt, pipeline_dir=pipeline_dir,
                                  stem=stem) for p in catalogs}
    missing = [p for pair in residuals.items() for p in pair
               if not os.path.exists(p)]
    if missing:
        raise LoneFitError(f'{len(missing)} per-exposure file(s) missing, first '
                           f'{missing[0]}')

    def exposure_of(path):
        detector = split_catalog_name(os.path.basename(path), filt)[0]
        return read_exposure(path, residuals[path], psf_for(detector),
                             wcs_loader=wcs_loader)

    ghost, info = lone_ghost_rows(vetted, catalogs, exposure_of,
                                  annulus=annulus, params=params, log=log)
    kept = vetted[~ghost]
    kept.meta['LONECHK'] = (int(info['index'].size),
                            'rows on one doubtful fit that were tested')
    kept.meta['LONEDROP'] = (int(ghost.sum()),
                             'of those, removed: no light in other exposures')
    return kept
