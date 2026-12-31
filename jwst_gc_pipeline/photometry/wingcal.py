"""Shared arithmetic of the satstar wing self-calibration (#1041).

A satstar's catalog flux is divided by C(r_mask), the ratio of a masked-core
fit to an unmasked fit, measured on bright unsaturated stars in buckets of
integer mask radius (3..30 px).  Two places apply it: the per-frame
calibration (``saturated_star_finding.apply_wing_selfcal``) and the pooled
cross-frame fallback (``merge_catalogs.apply_pooled_wingcal``).  Both used
to apply every bucket, however noisy, and clip a star's r_mask to the
smallest bucket, so a star with one masked pixel (r_mask = 0.564) received
C(3 px).  Measured across /orange: pooled buckets reached C = 12-20 at large
r_mask (n = 2-30 stars) and shifted catalog stars by up to 3 mag; on wd2 the
1-px-core rows moved 0.03-0.07 mag away from dolphot.

This module holds what both callers share: the bucket standard error with
its scatter floor, the precision gate and the interpolation anchored at
C(0) = 1.  It is
import-light so that both ``saturated_star_finding`` and ``merge_catalogs``
can use it.
"""
import os

import numpy as np

# Standard error of the median of n Gaussian draws: sqrt(pi/2) sigma/sqrt(n).
MEDIAN_SE_FACTOR = float(np.sqrt(np.pi / 2.0))
DEFAULT_MAX_SE = 0.05
# Fewest stars whose scatter may set the floor.
FLOOR_MIN_STARS = 5
# Smallest bucket ratio that is applied.  Measured buckets sit at 0.93-1.5
# where they are precise; a median near or below zero means the masked
# fits are noise, and dividing a flux by it is meaningless.
MIN_RATIO = 0.5

#: Columns of a per-frame ``*_wingcal_calibrators.fits`` (one row per bucket).
CALIBRATOR_COLUMNS = ('rmask_px', 'ratio_median', 'n_stars', 'ratio_madstd')
#: Header key of a calibrator file naming how its buckets were measured.
METHOD_KEY = 'WCMETHOD'
#: Version of the per-frame calibrator measurement
#: (``saturated_star_finding._wing_selfcal``) that a calibrator file records
#: under :data:`METHOD_KEY`.  Bump it whenever that measurement changes, so
#: the cross-frame pool never mixes files measured two ways.
METHOD_VERSION = 'wsc1'


def wingcal_method_signature():
    """What a calibrator file written now records under :data:`METHOD_KEY`."""
    return METHOD_VERSION


def empty_calibrator_table():
    """A calibrator table with the bucket columns and no rows: what a frame
    that measured no calibrator writes, so a rerun replaces the previous
    run's file instead of leaving it for the pool."""
    from astropy.table import Table
    return Table(names=CALIBRATOR_COLUMNS, dtype=(int, float, int, float))


def split_calibrators_by_method(methods, want=None):
    """Which calibrator files a pool may read, by their recorded method.

    ``methods`` maps each file to its :data:`METHOD_KEY` value, or None for a
    file that records none (written before the key existed).  A file of
    another method is always left out.  An unstamped file is left out when any
    file of the current method (``want``, default
    :func:`wingcal_method_signature`) is in the selection: on a tree that is
    being regenerated, an unstamped file is one the new code has not yet
    rewritten (a frame it has not reached, or a frame whose earlier run left
    a file the new one did not replace).  With no current-method file at all
    the unstamped files are kept, so a tree that was never rerun keeps its
    pool.

    Returns ``(keep, report)``: ``keep`` in the input order; ``report`` has
    ``current``, ``legacy`` and ``other`` (lists of files) and ``legacy_used``.
    """
    want = wingcal_method_signature() if want is None else want
    current = [f for f, m in methods.items() if m == want]
    legacy = [f for f, m in methods.items() if m is None]
    other = [f for f, m in methods.items() if m is not None and m != want]
    legacy_used = not current
    keep = [f for f in methods
            if methods[f] == want or (legacy_used and methods[f] is None)]
    return keep, dict(current=current, legacy=legacy, other=other,
                      legacy_used=legacy_used)


#: Env: the largest r_mask bucket [px] applied, per filter, as a comma list
#: ``FILTER:R`` (``'F480M:5'``).  The hold works on the measured BUCKETS:
#: every bucket with ``rmask_px > R`` is dropped before
#: :func:`interp_wingcal_ratio`, which then holds C at the largest remaining
#: bucket for every larger r_mask.  That is C(R) when bucket R itself is
#: measured and passes the standard-error gate; otherwise it is the largest
#: bucket below R (no interpolation up to R).  The buckets are the integer
#: radii ``_wing_selfcal`` measures (10678 F480M production m7 table: 3, 4,
#: 5, ... px, bucket 5 from 1145 stars in 277 frames), so ``F480M:5`` holds
#: at C(5).  An empty value applies every bucket in every filter.
HOLD_ENV = 'SATSTAR_WINGCAL_HOLD_R'
#: Default: no hold.  The 10678 F480M evidence for a 5 px hold (benchmark
#: satstar track, 12-23): beyond 5 px the pooled C(r) over-corrects real
#: saturated stars and injected ones against DOLPHOT, CrowdPhot and the
#: injected truth.  The evidence suggests why: the calibrators are 1-3 mag
#: fainter than the stars the table corrects, and beyond r ~ 5 px their
#: masked fit may see mostly the fit box's neighbour and background light,
#: which would inflate C(r) for a faint calibrator more than for a bright
#: satstar (the masked-to-truth ratio changes by 0.1-0.4 with the background
#: annulus alone).  It is one program's evidence, so the hold is set per
#: recipe (``SATSTAR_WINGCAL_HOLD_R=F480M:5``) rather than for every field.
HOLD_DEFAULT = ''


#: A folder of pooled C(r) tables to apply as written, instead of pooling.
#: The merge's pooled table is rebuilt whenever a calibrator file on the tree
#: is newer than it (``merge_catalogs.load_pooled_wingcal``), so re-running
#: some observations of a finished multi-observation tree rebuilds the shared
#: per-phase table from their new calibrators: the rerun's catalogs get a C(r)
#: no other observation has, and the shared table no longer holds the one the
#: rest of the tree was calibrated with.  Seen on the #1512 repair of three
#: 10678 tiles: the fleet's m7 table (one sha for all 68 tiles, written after a
#: cross-tile barrier) would have been re-pooled, and the m12 table on disk is
#: no longer the one the tile's December m12 merge applied (F480M C(3..6)
#: about 6 % apart).  With this set, the merge reads
#: ``<folder>/<band>_pooled_wingcal_<phase>.ecsv`` (the basename of
#: ``merge_catalogs.pooled_wingcal_path``), copies of the frozen tables in
#: ``catalogs/wingcal_applied/`` for instance, and neither pools the
#: calibrator files nor reads or rewrites the shared table.  A phase whose
#: file is missing raises rather than falling back to pooling.
POOLED_DIR_ENV = 'SATSTAR_WINGCAL_POOLED_DIR'


def pinned_pooled_dir(environ=None):
    """The folder named by :data:`POOLED_DIR_ENV`, or ``None`` when unset/empty.

    The pin covers every pooled wing calibration of the run, in every band and
    phase that reaches ``merge_catalogs.load_pooled_wingcal``.  The folder must
    therefore hold ``<band>_pooled_wingcal_<phase>.ecsv`` for each of them
    (lower-case band, e.g. ``f212n_pooled_wingcal_m7.ecsv``; phase token
    ``m12`` for m1/m2/m12): a missing file raises
    FileNotFoundError instead of pooling.  Leave the variable unset for runs
    whose bands or phases have no pinned table, e.g. a MIRI band in a NIRCam
    repair.
    """
    env = os.environ if environ is None else environ
    return (env.get(POOLED_DIR_ENV) or '').strip() or None


def wingcal_hold_radius(filtername, environ=None):
    """The largest bucket radius [px] applied for ``filtername``, or None
    (every bucket).  Read from :data:`HOLD_ENV` (default
    :data:`HOLD_DEFAULT`).  Raises ValueError on a malformed entry."""
    env = os.environ if environ is None else environ
    spec = env.get(HOLD_ENV, HOLD_DEFAULT)
    want = str(filtername or '').strip().upper()
    for item in str(spec).split(','):
        item = item.strip()
        if not item:
            continue
        filt, sep, rad = item.partition(':')
        if not sep:
            raise ValueError(f"{HOLD_ENV}: entry {item!r} is not FILTER:R")
        try:
            radius = float(rad)
        except ValueError as err:
            raise ValueError(f"{HOLD_ENV}: entry {item!r} has no numeric "
                             f"radius") from err
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError(f"{HOLD_ENV}: entry {item!r} needs a radius > 0")
        if filt.strip().upper() == want:
            return radius
    return None


def hold_bucket_mask(rs, filtername, environ=None):
    """True for the buckets of radius ``rs`` that are applied for
    ``filtername`` (all of them unless :func:`wingcal_hold_radius` is set)."""
    rs = np.asarray(rs, dtype=float)
    r_hold = wingcal_hold_radius(filtername, environ)
    if r_hold is None:
        return np.ones(rs.shape, dtype=bool)
    return rs <= r_hold


def wingcal_max_se():
    """Largest bucket standard error that is applied.

    Env ``SATSTAR_WINGCAL_MAX_SE`` (default 0.05, i.e. 5% in flux); a value
    <= 0 disables the gate.
    """
    return float(os.environ.get('SATSTAR_WINGCAL_MAX_SE', DEFAULT_MAX_SE))


def relative_scatter_floor(rs, ratios, madstds, n_stars,
                           min_stars=FLOOR_MIN_STARS):
    """Fractional scatter ``madstd / |ratio|`` at the smallest r_mask, or 0.

    A bucket's ``madstd`` comes from as few as 2 stars and can be near zero
    by chance, which gives it a tiny standard error.  The fractional scatter
    grows with r_mask (median over frames 0.04-0.13 at 3 px and 0.3-1.1
    beyond 10 px on ngc6334, wd1, brick, cloudef and wd2), so the value at
    the smallest bucket is a lower bound for every bucket.  On ngc6334
    F444W a one-frame, 3-star r=18 bucket at C = 3.2 had a fractional
    scatter of 0.005 and se = 0.012; floored at 3 px's 0.13 it has se = 0.3.

    ``rs``, ``ratios``, ``madstds`` and ``n_stars`` describe bucket
    measurements (one per bucket for a frame, one per frame and bucket for
    the pool).  Only measurements from >= ``min_stars`` stars count; the
    floor is their median at the smallest such r_mask.
    """
    r = np.asarray(rs, dtype=float)
    v = np.asarray(ratios, dtype=float)
    s = np.asarray(madstds, dtype=float)
    n = np.asarray(n_stars, dtype=float)
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = s / np.abs(v)
    ok = np.isfinite(r) & np.isfinite(rel) & (rel > 0) & (n >= min_stars)
    if not ok.any():
        return 0.0
    return float(np.median(rel[ok & (r == r[ok].min())]))


def bucket_se(madstd, n, ratio=None, rel_floor=0.0):
    """Standard error of a bucket median from its per-star ``madstd`` and
    count ``n``.  With ``ratio`` given, ``madstd`` is floored at
    ``rel_floor * |ratio|`` (see :func:`relative_scatter_floor`).  NaN when
    the inputs are unusable."""
    madstd = np.asarray(madstd, dtype=float)
    n = np.asarray(n, dtype=float)
    floor = (0.0 if ratio is None
             else rel_floor * np.abs(np.asarray(ratio, dtype=float)))
    with np.errstate(divide='ignore', invalid='ignore'):
        se = MEDIAN_SE_FACTOR * np.maximum(madstd, floor) / np.sqrt(n)
    return np.where((n > 0) & np.isfinite(madstd), se, np.nan)


def passes_se_gate(se, max_se=None, ratio=None):
    """True where a bucket's standard error is precise enough to apply.  A
    NaN standard error fails unless the gate is disabled.  With ``ratio``
    given, a bucket below :data:`MIN_RATIO` also fails (a noise-dominated
    median can sit near zero with a small standard error)."""
    if max_se is None:
        max_se = wingcal_max_se()
    se = np.asarray(se, dtype=float)
    if max_se <= 0:
        return np.ones(se.shape, dtype=bool)
    ok = np.isfinite(se) & (se <= max_se)
    if ratio is not None:
        ok &= np.asarray(ratio, dtype=float) >= MIN_RATIO
    return ok


def pool_bucket(ratios, n_stars, madstds, rel_floor=0.0):
    """Combine one r_mask bucket's per-frame medians into a pooled ratio.

    Inverse-variance mean, each frame's variance ``(1.2533 madstd)^2 / n``.
    Each frame's ``madstd`` is floored at the larger of the bucket's median
    ``madstd`` across frames and ``rel_floor`` times that frame's ratio
    (the band's :func:`relative_scatter_floor`).  The standard error is
    inflated by sqrt(chi2_red) when the frames disagree by more than their
    errors.  With no usable ``madstd`` the n-weighted mean is returned with
    a NaN standard error, which the gate rejects.

    Returns ``(ratio, ratio_se)``.
    """
    v = np.asarray(ratios, dtype=float)
    n = np.asarray(n_stars, dtype=float)
    s = np.asarray(madstds, dtype=float)
    ok = np.isfinite(v) & (n > 0)
    v, n, s = v[ok], n[ok], s[ok]
    if v.size == 0:
        return np.nan, np.nan
    usable = np.isfinite(s) & (s > 0)
    if not usable.any():
        return float(np.average(v, weights=n)), np.nan
    lo = np.maximum(float(np.median(s[usable])), rel_floor * np.abs(v))
    s_eff = np.where(usable & (s >= lo), s, lo)
    w = n / (MEDIAN_SE_FACTOR * s_eff) ** 2
    mean = float(np.sum(w * v) / np.sum(w))
    se = float(1.0 / np.sqrt(np.sum(w)))
    if v.size > 1:
        chi2_red = float(np.sum(w * (v - mean) ** 2) / (v.size - 1))
        se *= np.sqrt(max(1.0, chi2_red))
    return mean, se


def interp_wingcal_ratio(rmask, rs, vs):
    """C(r_mask) interpolated from bucket radii ``rs`` and ratios ``vs``.

    Anchored at C(0) = 1: an unmasked fit has no wing-fit bias, and a star
    whose fit masked one pixel (r_mask = sqrt(1/pi) = 0.564) is nearly
    unmasked.  Between 0 and the smallest bucket the ratio is linear; beyond
    the largest bucket it is held at the largest bucket's value.  Rows with
    a non-finite r_mask get 1.  Buckets with a ratio <= 0 are ignored even
    when the gate is disabled, since the flux is divided by C.
    """
    rs = np.asarray(rs, dtype=float)
    vs = np.asarray(vs, dtype=float)
    keep = np.isfinite(rs) & np.isfinite(vs) & (rs > 0) & (vs > 0)
    rs, vs = rs[keep], vs[keep]
    r = np.asarray(rmask, dtype=float)
    if rs.size == 0:
        return np.ones(r.shape)
    order = np.argsort(rs)
    xp = np.concatenate([[0.0], rs[order]])
    fp = np.concatenate([[1.0], vs[order]])
    with np.errstate(invalid='ignore'):
        out = np.interp(np.clip(r, 0.0, xp[-1]), xp, fp)
    return np.where(np.isfinite(r), out, 1.0)


#: Per-bandpass wing multipliers for ``SATSTAR_WING_MULT_FILTERS`` (#1036):
#: ``(r_mask nodes in px, flux divisors)``.  F150W (wd2): the bright
#: saturated stars (predicted 13.5-14.5 mag, r_mask >= 4.5 px) read about
#: 0.275 mag brighter than the narrowband prediction, a near-constant offset
#: (refit shifts of +0.274 to +0.276 mag), and stars with r_mask <= 3.5 px
#: need none.  The divisor ramps from 1 at 3.5 px to 10**(0.4 * 0.275) at
#: 5 px and is held beyond.  Fitted on 49 stars of one detector and checked
#: on a second, so the entry is specific to F150W; no other band is listed.
WING_MULT_TABLE = {
    'F150W': ((3.5, 5.0), (1.0, 10 ** (0.4 * 0.275))),
}


def wing_multiplier_ratio(rmask, bandpass):
    """Flux divisor for a satstar catalog row of ``bandpass`` from its mask
    radius ``rmask`` (px), from ``WING_MULT_TABLE``.

    Built on :func:`interp_wingcal_ratio`: 1 up to the first node, linear up
    to the second, held beyond, and 1 for a non-finite ``rmask``.  A bandpass
    without a table entry raises ``KeyError``."""
    rs, vs = WING_MULT_TABLE[str(bandpass).upper()]
    return interp_wingcal_ratio(rmask, rs, vs)
