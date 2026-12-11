"""Opt-in: two rows of one frame near one base row stay two stars in the merge.

``combine_singleframe`` builds its base catalog frame by frame (Loop 1): a
frame's row starts a new base row only when it lies more than ``min_offset``
(0.1") from every base row so far.  Phase 1 then gives each base row one row per
frame, the mutual nearest neighbour.  When two rows of one frame lie within
``min_offset`` of the same base row, the nearer row takes it and the other row
is dropped: the frame's catalog holds two stars there, the merged catalog one.

``MERGE_PAIR_RESCUE_RATIO`` (see ``merge_pair_rescue``) keeps the farther row
when its flux is at least that many times the flux of the row that seeded the
base row.  A pair near that ratio is kept or lost depending on small changes in
the flux of single fits.  In gc-treasury 10678 o045 F212N (mosaic pixel
(9734, 2342)) a star of flux 2.8e3 lies 0.072" from a row of 963 that seeded the
base row.  Its ratios over the frames were 2.92 to 3.02: one run rescued it in
one frame and kept the star, a later run with ratios 2.95 to 2.98 lost it.

With ``MERGE_SAME_FRAME_SPLIT=1``, when two or more rows of one frame have the
same nearest base row, each row other than the nearest one starts its own base
row if it lies farther than the split-row radius (``split_row_radius``) from
that base row and its flux is finite, positive and at least
``MERGE_SAME_FRAME_SPLIT_FLUX_MIN`` (default 0).  The flux ratio of the two
rows does not enter.  Later rows of the second star then find the new base row
as their nearest one.  A row inside the split-row radius never starts one: two
rows of one frame that close are most often one star fitted twice.

Every other row is placed as before.  It is off unless
``MERGE_SAME_FRAME_SPLIT`` is 1.
"""
import os

import numpy as np
from astropy import units as u

SWITCH_ENV = 'MERGE_SAME_FRAME_SPLIT'
FLUX_MIN_ENV = 'MERGE_SAME_FRAME_SPLIT_FLUX_MIN'


def settings():
    """The flux floor, or None when the rule is off.

    Off when ``MERGE_SAME_FRAME_SPLIT`` is unset, blank or 0; the floor is not
    read then.  Any other value than 0 or 1, and a floor that is not a finite
    number of 0 or above, raise ``ValueError`` naming the variable.
    """
    raw = (os.environ.get(SWITCH_ENV) or '').strip()
    if raw in ('', '0'):
        return None
    if raw != '1':
        raise ValueError(f"{SWITCH_ENV}={raw!r} must be 1 (on) or 0 (off)")
    raw_min = (os.environ.get(FLUX_MIN_ENV) or '').strip()
    if not raw_min:
        return 0.0
    try:
        flux_min = float(raw_min)
    except ValueError as exc:
        raise ValueError(f"{FLUX_MIN_ENV}={raw_min!r} is not a number") from exc
    if not np.isfinite(flux_min) or flux_min < 0.0:
        raise ValueError(f"{FLUX_MIN_ENV}={raw_min!r} must be a finite number of 0 or above")
    return flux_min


def split_rows(match_inds, sep, flux, split_radius, flux_min):
    """Rows of one frame that start a base row because a nearer row of the same frame has their base row.

    Parameters
    ----------
    match_inds : `numpy.ndarray` of int
        Index of each row's nearest base row.
    sep : `~astropy.coordinates.Angle`
        Distance of each row to that base row.
    flux : `numpy.ndarray`
        Flux of each row.
    split_radius : `~astropy.units.Quantity`
        A row this close to its nearest base row never qualifies.
    flux_min : float
        A row qualifies only when its flux is finite, positive and at least this.

    Returns
    -------
    `numpy.ndarray` of bool
        True for each row that shares its nearest base row with a nearer row of
        the same frame and passes the radius and flux tests.  Of rows at equal
        distance, the one listed first counts as the nearer.
    """
    match_inds = np.asarray(match_inds)
    n = len(match_inds)
    out = np.zeros(n, dtype=bool)
    if n < 2:
        return out
    sep_arcsec = np.asarray(u.Quantity(sep).to_value(u.arcsec), dtype=float)
    order = np.lexsort((np.arange(n), sep_arcsec, match_inds))
    sorted_inds = match_inds[order]
    nearest = np.ones(n, dtype=bool)
    nearest[1:] = sorted_inds[1:] != sorted_inds[:-1]
    out[order] = ~nearest
    flux = np.asarray(flux, dtype=float)
    with np.errstate(invalid='ignore'):
        qualifies = ((sep_arcsec > u.Quantity(split_radius).to_value(u.arcsec))
                     & np.isfinite(flux) & (flux > 0) & (flux >= flux_min))
    return out & qualifies
