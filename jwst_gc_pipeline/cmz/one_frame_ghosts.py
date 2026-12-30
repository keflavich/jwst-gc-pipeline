"""One-frame ghosts: merged rows whose only fit is one bad fit in one exposure.

A merged catalog row can rest on a single exposure although other exposures
cover its position.  Two kinds of such rows are mostly not stars:

* rule A: the PSF fit walked away from where it started (``drift`` > 2 px) and
  no other covering exposure has a matching fit;
* rule B: the fit sits at the detector edge (``edge`` < 6 px) and an exposure
  that covers the position further in has no matching fit.

This module measures, for a list of merged rows of one band and the per-exposure
fit tables they were merged from:

``nfound``
    exposures with a fit within ``MATCH_ARCSEC`` of the row and within
    ``MATCH_DMAG`` mag of its flux;
``ncover``
    exposures whose detector area contains the position, more than
    ``COVER_MARGIN_PIX`` from the edge;
``drift``, ``edge``
    of the row's contributing fit, i.e. the nearest matching fit over all
    exposures: distance (px) between the start and the fitted position, and
    distance (px) of the fitted position from the nearest detector edge.

The callers decide which rows to test and which tables belong to them
(``treasury_joint_catalog``, ``frame_roll_lineage.per_exposure_inputs``).

Relation to ``photometry.xexp_reconcile`` (#1272), which measures cover and
matches at the m12 merge: its border rule (``covered_positions``) is used here.
Its ``frame_cover_and_match`` is not, because it reports a match only where the
frame covers the row (rule B needs the fits in the border), does not say which
fit matched (needed for ``drift`` and ``edge``), and reads the exposure's data
quality and WCS from the ``crf`` frame.  The frames on disk can be newer than
the fits, so here the sky -> pixel map of an exposure comes from the exposure's
own fit table, which holds both.  A large masked region of a detector therefore
counts as covered.
"""
from dataclasses import dataclass

import numpy as np
from astropy.table import Table
from scipy.spatial import cKDTree

from jwst_gc_pipeline.photometry.xexp_reconcile import (
    XexpParams, covered_positions)

__all__ = ['ONE_FRAME_GHOST_BANDS', 'ONE_FRAME_GHOST_RULE', 'OneFrameGhostError',
           'one_frame_ghost_rule', 'measure_one_frame_fits', 'read_frame_fits']

#: Bands the rule was measured on.
ONE_FRAME_GHOST_BANDS = ('f212n', 'f480m')
#: A fit of an exposure is "the same source" as a merged row.
MATCH_ARCSEC = 0.060        # exclusive
MATCH_DMAG = 0.7            # exclusive
#: An exposure covers a position this far inside its detector.
COVER_MARGIN_PIX = 6.0
#: Both rules: at most this many exposures have a matching fit.
MAX_FOUND = 1
#: Rule A.
DRIFT_MIN_PX = 2.0          # exclusive
DRIFT_MIN_COVER = 2
#: Rule B.
EDGE_MAX_PX = 6.0           # exclusive
EDGE_MIN_COVER = 1
ONE_FRAME_GHOST_RULE = (
    f'A: drift > {DRIFT_MIN_PX} px, nfound <= {MAX_FOUND}, '
    f'ncover >= {DRIFT_MIN_COVER}; '
    f'B: edge < {EDGE_MAX_PX} px, nfound <= {MAX_FOUND}, '
    f'ncover >= {EDGE_MIN_COVER}')

#: NIRCam full-frame detector (ny, nx).
DETECTOR_SHAPE = (2048, 2048)
#: Order of the sky -> pixel polynomial.  On the 60 exposures of o112 the
#: largest residual over all rows is 0.07 px at order 4 (2.1 px at order 2).
POLY_ORDER = 4
#: Largest residual accepted; a wrong map would give wrong cover counts.
POLY_MAX_RESIDUAL_PX = 0.5
#: Rows used for the polynomial fit, and the fewest that can support it.
POLY_FIT_ROWS = 5000
POLY_MIN_ROWS = 150
#: Positions this far outside the detector by the linear map are not put
#: through the polynomial, which may fold back far from the rows it was fit to.
#: The linear map is good to 15 px on the o112 exposures.
LINEAR_MARGIN_PX = 64.0
#: Smallest share of a band's tested rows that must have a matching fit; checked
#: for each band.  On the 68 November tiles with their own per-exposure catalogs
#: the lowest share is 0.9997 (F212N) and 0.9993 (F480M).  With the catalogs of
#: the December reduction, seven of them give 0.976-0.980 and 0.941-0.953.
#: The limit stops a build that reads the catalogs of such another run, or
#: fluxes in other units.  It does not notice a rerun with nearly the same fits,
#: or a few wrong files among many (the other exposures still match).  The main
#: guard is ``frame_roll_lineage.per_exposure_inputs``: it returns the files
#: listed in the tile's header and refuses one that is missing or newer than
#: the product merged from it.
MIN_MATCHED_FRACTION = 0.995

FIT_COLUMNS = ('skycoord_centroid.ra', 'skycoord_centroid.dec', 'x_init',
               'y_init', 'x_fit', 'y_fit', 'flux_fit')


class OneFrameGhostError(RuntimeError):
    """The one-frame-ghost numbers cannot be measured from the tables given."""


@dataclass(frozen=True)
class FrameFits:
    """The fits of one exposure that have a finite position."""
    ra: np.ndarray
    dec: np.ndarray
    x: np.ndarray
    y: np.ndarray
    drift: np.ndarray
    flux: np.ndarray


def _float(column):
    return np.asarray(np.ma.filled(np.ma.asarray(column, dtype=float), np.nan))


def read_frame_fits(path):
    """:class:`FrameFits` of the per-exposure catalog ``path``."""
    table = Table.read(path)
    columns = {}
    for name in FIT_COLUMNS:
        base, _, part = name.partition('.')
        if name in table.colnames:
            columns[name] = _float(table[name])
        elif part and base in table.colnames:
            columns[name] = _float(getattr(table[base], part).deg)
        else:
            raise OneFrameGhostError(f'{path}: no column {name!r}')
    ra, dec, x0, y0, x, y, flux = (columns[name] for name in FIT_COLUMNS)
    ok = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(x) & np.isfinite(y)
    return FrameFits(ra=ra[ok], dec=dec[ok], x=x[ok], y=y[ok],
                     drift=np.hypot(x - x0, y - y0)[ok], flux=flux[ok])


def _poly_terms(points, order):
    x, y = points.T
    return np.column_stack([x**i * y**j for i in range(order + 1)
                            for j in range(order + 1 - i)])


class _SkyToPixel:
    """Pixel position in one exposure, from the exposure's own fits."""

    def __init__(self, sky, pix, label):
        if len(sky) < POLY_MIN_ROWS:
            raise OneFrameGhostError(
                f'{label}: {len(sky)} fits, too few to map the sky to the '
                f'detector (need {POLY_MIN_ROWS})')
        self.mean, self.scale = sky.mean(axis=0), sky.std(axis=0)
        use = slice(None, None, max(1, len(sky) // POLY_FIT_ROWS))
        norm = self._norm(sky)
        self.coeffs = {
            order: np.linalg.lstsq(_poly_terms(norm[use], order), pix[use],
                                   rcond=None)[0]
            for order in (1, POLY_ORDER)}
        self.max_residual = float(
            np.abs(_poly_terms(norm, POLY_ORDER) @ self.coeffs[POLY_ORDER]
                   - pix).max())
        if not self.max_residual <= POLY_MAX_RESIDUAL_PX:
            raise OneFrameGhostError(
                f'{label}: the sky -> pixel map misses a fit by '
                f'{self.max_residual:.2f} px (limit {POLY_MAX_RESIDUAL_PX})')

    def _norm(self, sky):
        return (sky - self.mean) / self.scale

    def __call__(self, sky):
        """``(n, 2)`` pixel positions, NaN far outside the detector."""
        norm = self._norm(sky)
        rough = _poly_terms(norm, 1) @ self.coeffs[1]
        limit = np.array(DETECTOR_SHAPE[::-1]) - 1 + LINEAR_MARGIN_PX
        near = np.all((rough > -LINEAR_MARGIN_PX) & (rough < limit), axis=1)
        pix = np.full((len(sky), 2), np.nan)
        pix[near] = _poly_terms(norm[near], POLY_ORDER) @ self.coeffs[POLY_ORDER]
        return pix


def _edge_distance(x, y):
    ny, nx = DETECTOR_SHAPE
    return np.minimum.reduce([x, y, nx - 1 - x, ny - 1 - y])


def one_frame_ghost_rule(drift, edge, nfound, ncover):
    """``(rule A, rule B)`` boolean arrays.  A NaN drift or edge (no matching
    fit) and the -1 counts of an untested row satisfy neither."""
    drift, edge = np.asarray(drift, dtype=float), np.asarray(edge, dtype=float)
    nfound, ncover = np.asarray(nfound), np.asarray(ncover)
    alone = nfound <= MAX_FOUND
    with np.errstate(invalid='ignore'):
        rule_a = (drift > DRIFT_MIN_PX) & alone & (ncover >= DRIFT_MIN_COVER)
        rule_b = (edge < EDGE_MAX_PX) & alone & (ncover >= EDGE_MIN_COVER)
    return rule_a, rule_b


def measure_one_frame_fits(ra_deg, dec_deg, flux, frame_paths):
    """Match merged rows of one band to the exposures they were merged from.

    ``flux`` is in the units of the exposures' ``flux_fit``.  Every row needs a
    finite position and a flux > 0; the caller selects them.

    Returns ``(numbers, info)``: ``numbers`` has ``drift``, ``edge`` (float,
    NaN without a matching fit), ``nfound``, ``ncover`` (int), one entry per
    row; ``info`` has ``n_frames`` and the largest residual of the sky -> pixel
    maps (``max_map_residual_px``).
    """
    ra, dec, flux = (np.asarray(a, dtype=float) for a in (ra_deg, dec_deg, flux))
    if not (np.isfinite(ra) & np.isfinite(dec) & np.isfinite(flux)
            & (flux > 0)).all():
        raise ValueError('every row needs a finite position and a flux > 0')
    n = len(ra)
    numbers = dict(drift=np.full(n, np.nan), edge=np.full(n, np.nan),
                   nfound=np.zeros(n, dtype=int), ncover=np.zeros(n, dtype=int))
    info = dict(n_frames=len(frame_paths), max_map_residual_px=0.0)
    if n == 0:
        return numbers, info

    # plane about one row, arcsec; the offset is wrapped so that a tile across
    # RA = 0 stays in one piece
    ra0, dec0 = ra[0], float(np.median(dec))
    cosd = np.cos(np.radians(dec0))

    def plane(a, d):
        dra = (a - ra0 + 180.0) % 360.0 - 180.0
        return np.column_stack([dra * cosd, d - dec0]) * 3600.0

    sky = plane(ra, dec)
    tree = cKDTree(sky)
    usable = np.ones(DETECTOR_SHAPE, dtype=bool)
    margin = XexpParams(cover_margin_pix=COVER_MARGIN_PIX)
    best = np.full(n, np.inf)
    for path in frame_paths:
        fits_ = read_frame_fits(path)
        fit_sky = plane(fits_.ra, fits_.dec)
        to_pixel = _SkyToPixel(fit_sky, np.column_stack([fits_.x, fits_.y]), path)
        info['max_map_residual_px'] = max(info['max_map_residual_px'],
                                          to_pixel.max_residual)
        pix = to_pixel(sky)
        numbers['ncover'] += covered_positions(pix[:, 0], pix[:, 1], usable,
                                               margin)
        pairs = tree.sparse_distance_matrix(cKDTree(fit_sky), MATCH_ARCSEC,
                                            output_type='ndarray')
        row, fit, sep = pairs['i'], pairs['j'], pairs['v']
        with np.errstate(invalid='ignore', divide='ignore'):
            dmag = np.abs(2.5 * np.log10(fits_.flux[fit] / flux[row]))
            same = (sep < MATCH_ARCSEC) & (dmag < MATCH_DMAG)
        row, fit, sep = row[same], fit[same], sep[same]
        # nearest matching fit of each row in this exposure
        order = np.lexsort((fit, sep, row))
        row, first = np.unique(row[order], return_index=True)
        fit, sep = fit[order][first], sep[order][first]
        numbers['nfound'][row] += 1
        nearer = sep < best[row]
        row, fit = row[nearer], fit[nearer]
        best[row] = sep[nearer]
        numbers['drift'][row] = fits_.drift[fit]
        numbers['edge'][row] = _edge_distance(fits_.x[fit], fits_.y[fit])
    return numbers, info
