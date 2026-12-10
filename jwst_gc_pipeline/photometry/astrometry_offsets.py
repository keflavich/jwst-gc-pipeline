"""Sanctioned astrometric-offset measurement — offset-histogram stacking.

This is the ONE public, guarded entry point for measuring the bulk (and per-tile)
on-sky offset between two source lists.  It is **density-immune**: it histograms
ALL pairwise offsets within a window and takes the peak, so it stays correct no
matter how large the shift.  This is the method that must be used instead of the
FORBIDDEN dense-nearest-neighbour-median (`match_to_catalog_sky(...).median()`),
which collapses toward ~0 in a crowded field and has repeatedly corrupted the
brick-1182 / prop-2221 astrometry.  See CLAUDE.md and
``reduction/ASTROMETRY_WCS_CORRECTION_FLOW.md``.

Do NOT write ad-hoc NN-median matching.  Call ``measure_offset`` here.

Density-immune is NOT unbiased against a DENSE reference
--------------------------------------------------------

"Density-immune" here means immune to NN-COLLAPSE, the failure this module was
written to replace.  It does NOT mean the peak is unbiased.  The histogram peak
is unbiased only while the NON-matching pair background is uniform, and against
a DENSE reference (full VIRAC2) two catalogs tracing the SAME clustered stellar
field make a correlated, non-uniform wrong-pair background that PULLS THE PEAK
by several mas.  Measured on brick (2026-07-16): the histogram read ~9-10 mas
against dense VIRAC2 with a +-6.5 mas RA term whose SIGN FLIPPED between
filters -- an artifact, since a real field offset cannot flip sign per filter --
while the same-star tie over the same data was ~0 in RA and ~-5 mas in Dec.
Against SPARSE Gaia the histogram was clean.

So against a dense reference use ``measure_offset`` to DETECT that the tie is
small, then take the PRECISE bulk value same-star, from ``local_residual_map``
(single giant cell) -- or simply call
``visit_consensus.measure_reference_tie``, which does the whole detect-then-
refine sequence and reports which route produced its number
(``bulk_source``: ``"same-star"`` / ``"histogram"``, or ``"same-star-prior"`` /
``"prior"`` when an opt-in ``bulk_prior`` unlocked the estimator, issue #819).
A shipped correction must come from the same-star bulk.  See CLAUDE.md and the
``histogram-vs-samestar-offset-bias`` note.
"""

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord, search_around_sky
from scipy.spatial import cKDTree, ConvexHull, QhullError
from scipy.special import ndtri_exp
from scipy.stats import poisson

from jwst_gc_pipeline.photometry.reference_uncertainty import (
    weighted_median, inverse_variance_weights, weights_with_unknown_fallback)


#: Default predicted-reference-sigma cap (mas) for the ``sigma_b_mas`` cut in
#: ``local_residual_map``/``same_star_region_map`` (issue #965 item 1).  Chosen
#: from the measured VIRAC2 sigma_pred distribution over the o077 gc-treasury
#: footprint (545352 stars, dt=12.72 yr to epoch 2026.72): 10/25/50/75/90/95/99
#: pct = 12.7/20.3/34.1/61.2/97.4/122.8/177.4 mas.  The proper-motion
#: propagation term dominates (median 24.7 mas) over the raw position term
#: (median 3.3 mas) at this 12.7 yr baseline, so MOST VIRAC2 stars already
#: carry a predicted uncertainty comparable to or larger than the 15 mas
#: region-map tolerance -- which is why 1-2 of ~27 cells in #965's five tiles
#: flag on the reference's own scatter with no JWST-side defect.  100 mas sits
#: at the 90th percentile: it removes the worst ~10% of stars (dominated by
#: large per-star PM errors) while keeping the bulk of the sample, and matches
#: the independent ~100 mas wrong-pair-separation cut #957 proposed for the
#: same region map.  Pairs with UNKNOWN sigma (old refcat with no sigma
#: column, or a source with no error columns) are never cut by this default --
#: only a MEASURED sigma over the cap removes a pair.
DEFAULT_SIGMA_CAP_MAS = 100.0


# Contrast (peak bin / median of the OCCUPIED bins of the pair-offset
# histogram) below this = NO coherent tie (scattered pairs), i.e. the two
# frames are NOT registered at this scale.
#
# The denominator is the median over the bins holding at least one pair --
# `H[H > 0]` in `_hist_peak`, whose docstring carries the expression -- NOT the
# median over all bins, and not a background level.  In a SPARSE histogram most
# occupied bins hold exactly one pair, so the denominator is 1 and the default
# floor of 5 means "at least 5 pairs in the peak bin" rather than "5x above
# background" (issue #400).  In a dense one the denominator is a real occupancy
# and the ratio reads as a contrast.
#
# The expression lives in `_hist_peak`'s docstring rather than here on purpose:
# the module docstring above names `match_to_catalog_sky` as the forbidden
# method, and the NN-median grep-guard
# (tests/test_no_adhoc_nn_median_astrometry.py) reports a file whose
# module-level text carries BOTH a match token and a median/mean CALL.  Inside
# the function the guard attributes the reduce where it belongs.
DEFAULT_MIN_CONTRAST = 5.0

#: Ceiling (arcsec) on the window-scaled histogram bin (issue #1232).  The bin
#: widens with the window (``window/150``) to keep the peak resolved, but the
#: contrast of a true tie scales as one plus the tie's pairs per bin over the
#: background pairs per bin, so a bin that grows with the window dilutes the
#: peak by the SQUARE of the growth: at ~10 stars/arcsec^2 a true 20" offset
#: read 3.0-3.6 and was refused, with 0.2" bins over its 30" window.  0.1" keeps
#: the 3" and 10" windows (0.02", 0.067") unchanged and costs 1200^2 bins at the
#: 60" window.
MAX_WINDOW_BIN_ARCSEC = 0.1

#: Windows up to this size (arcsec) are gated on contrast alone.  Above it the
#: capped bin is fine enough for the median occupied bin to hold several pairs
#: in a dense field, where a noise peak can reach the contrast floor, so a
#: trial-corrected peak significance is required as well (issue #1232).
SIGNIFICANCE_GATE_MIN_WINDOW_ARCSEC = 15.0

#: Sigmas above the extreme-value expectation of the noise bins that a peak
#: needs at windows above ``SIGNIFICANCE_GATE_MIN_WINDOW_ARCSEC``; see
#: ``min_peak_significance``.
PEAK_SIGNIFICANCE_EXTRA_SIGMA = 3.0


def _unit_xyz(coords):
    """(N, 3) unit-sphere cartesian positions of a SkyCoord."""
    ra = np.radians(np.asarray(coords.ra.deg, dtype=float))
    dec = np.radians(np.asarray(coords.dec.deg, dtype=float))
    return np.column_stack([np.cos(dec) * np.cos(ra),
                            np.cos(dec) * np.sin(ra),
                            np.sin(dec)])


def _chord(sep_arcsec):
    """Unit-sphere chord length equivalent to an angular separation."""
    return 2.0 * np.sin(np.radians(sep_arcsec / 3600.0) / 2.0)


class KDTreeReference:
    """A large fixed reference catalog with its KD tree built ONCE.

    ``measure_offset``'s plain path (astropy ``search_around_sky``) rebuilds
    KD trees on BOTH source lists on every call — 8x per swept measure
    (4 windows x probe+main).  Against a multi-million-star pooled reference
    measured many times (visit-consensus ties: one call per exposure of a
    192-exposure visit) the rebuilds dominate the runtime by orders of
    magnitude.  Wrap the reference once and pass the wrapper as ``b``:

        ref = KDTreeReference(consensus_coords)
        for exp in exposures:
            measure_offset(exp_coords, ref, ...)

    Queries run parallel (``workers=-1``) once there are enough of them --
    see ``_PARALLEL_MIN_QUERIES``; below that the pool spin-up dominates and
    the reuse is a slowdown, which it was on sparse fields.  Results match the
    plain path
    (same deterministic probe/subsample RNG, exact within-radius pair sets,
    same histogram) EXCEPT in the dense-subsample regime: when the pair
    budget forces subsampling, the plain path keeps a hard 2000-point floor
    while the tree path relaxes that floor to respect the total-pair budget
    (see ``_measure_at_window_tree``), so the subsample -- and hence the
    histogram -- can differ there."""

    #: Below this many QUERY points, ``workers=-1`` costs more in thread-pool
    #: spin-up than it saves.  Measured per exposure on real per-frame
    #: catalogs, plain path vs tree path:
    #:
    #:     sickle F187N   ~100 query pts   112 ms  ->  959 ms   0.12x
    #:     sickle F210M   ~471            1.38 s   -> 1.40 s    0.99x
    #:     sgrc  F162M  ~4,019           15.0 s    -> 4.05 s    3.7x
    #:     cloudc F182M ~6,195           14.3 s    -> 2.33 s    6.1x
    #:
    #: 96 F187N frames x 0.85 s is ~82 s per filter per frozen stage -- small,
    #: but sickle F187N is a sparse field and the reuse made it slower, which
    #: is the opposite of the point.
    _PARALLEL_MIN_QUERIES = 1000

    def _workers(self, xyz):
        return -1 if np.shape(xyz)[0] >= self._PARALLEL_MIN_QUERIES else 1

    def __init__(self, coords):
        self.coords = coords
        self.ra_deg = np.asarray(coords.ra.deg, dtype=float)
        self.dec_deg = np.asarray(coords.dec.deg, dtype=float)
        self._tree = cKDTree(_unit_xyz(coords))

    def __len__(self):
        return len(self.ra_deg)

    def count_within_xyz(self, xyz, sep_arcsec):
        return int(np.sum(self._tree.query_ball_point(
            xyz, _chord(sep_arcsec), workers=self._workers(xyz),
            return_length=True)))

    def pairs_within_xyz(self, xyz, sep_arcsec):
        """(ia, ib) index pairs with separation < sep_arcsec (ia into xyz,
        ib into the wrapped reference)."""
        lists = self._tree.query_ball_point(xyz, _chord(sep_arcsec),
                                            workers=self._workers(xyz))
        counts = np.fromiter((len(lst) for lst in lists), dtype=np.int64,
                             count=len(lists))
        ia = np.repeat(np.arange(len(lists)), counts)
        if counts.any():
            ib = np.concatenate([np.asarray(lst, dtype=np.int64)
                                 for lst in lists if lst])
        else:
            ib = np.zeros(0, dtype=np.int64)
        return ia, ib


class NoCoherentTieError(RuntimeError):
    """Raised when the offset-histogram peak contrast is too low to trust — the two
    source lists have no coherent astrometric tie (broken/untied WCS)."""


#: Hard ceiling (bins) on the adaptive exclusion radius in ``_peak_margin``, so
#: the exclusion cannot eat the plane.  24 bins is 480 mas over a 3" window,
#: i.e. a hill whose half-max radius alone is ~240 mas -- per-star scatter of
#: order 200 mas, an unusable measurement whatever the peak says.
#:
#: A hill wider than the cap falls back to dividing by its own shoulder, so its
#: margin reads ~1 (measured: a synthetic hill 30 bins across reads 1.11).  That
#: sends it to could-not-verify, which is the correct direction for a
#: measurement that noisy; note that ``contrast`` does NOT necessarily catch
#: this case first -- the same synthetic reads contrast 500, because contrast
#: divides by a TYPICAL bin and a broad hill still towers over one.
_MAX_PEAK_PAD_BINS = 24


def _box(shape, i, j, r):
    """Index bounds of the (2r+1)-bin Chebyshev box around ``(i, j)``, clipped."""
    return (max(i - r, 0), min(i + r + 1, shape[0]),
            max(j - r, 0), min(j + r + 1, shape[1]))


def _peak_half_width_bins(H, i, j, max_r=_MAX_PEAK_PAD_BINS):
    """Chebyshev radius (bins) at which the winner's own profile first drops
    below HALF the peak bin — the half-max radius of the hill it sits on.

    Returns ``max_r`` if it never does within that radius."""
    half = 0.5 * float(H[i, j])
    for r in range(1, int(max_r) + 1):
        lo_i, hi_i, lo_j, hi_j = _box(H.shape, i, j, r)
        sub = np.array(H[lo_i:hi_i, lo_j:hi_j], dtype=float)
        ii_lo, ii_hi, jj_lo, jj_hi = _box(H.shape, i, j, r - 1)
        sub[ii_lo - lo_i:ii_hi - lo_i, jj_lo - lo_j:jj_hi - lo_j] = 0.0
        if float(sub.max()) < half:
            return r
    return int(max_r)


def _peak_margin(H, i, j, pad=1):
    """``H.max()`` divided by the tallest bin OUTSIDE the winner's own hill.

    ``contrast`` (peak / median non-empty bin) answers "is this bin far above a
    TYPICAL bin?".  Over a +-3" window the median non-empty bin holds ONE pair,
    so any spot with a few hundred pairs reads a contrast in the hundreds no
    matter how many equally tall spots sit beside it.  The question a gate needs
    answered is "is this bin far above the RUNNER-UP?", and on a near-degenerate
    histogram those have opposite answers: measured on w51 F140M (issue #411) the
    pooled peak beat the true zero peak by 1.7% and reported ``contrast 546,
    ok=True``, i.e. a coin flip presented as a confident tie.

    The exclusion radius is ADAPTIVE — twice the peak's own half-max radius, at
    least ``pad`` bins — because a fixed one-bin pad turns this number into a
    measure of peak WIDTH rather than of degeneracy.  The bin width here is
    ``max(bin_arcsec, window/150)``, i.e. 20 mas over a 3" window, so a peak
    broadened by ordinary per-star scatter (VIRAC2's own precision is ~40 mas)
    is several bins wide and its own shoulders sit outside a one-bin pad.
    Measured on a synthetic 500 mas RIGID shift — one hill, no rival anywhere —
    against a reference with that scatter, at 0.02" bins over a 3" window:

        per-star scatter     5      10     20     30     40     50     70  mas
        margin, pad=1      75.67   3.71   1.63   1.13   1.10   1.06   1.00
        margin, adaptive  113.50  78.00  33.50  17.50  11.50   8.50  10.00

    The pad=1 row is the tell: it falls monotonically with the scatter and
    crosses any usable floor at ~25 mas, so a genuine gross offset would stop
    being reported as measured for no reason but its own noise.  What it is
    dividing by there is the same hill two bins away (at 40 mas: peak bin 23,
    shoulder bin 21, and the shells run 20/21/21/14/10/7/5/3/2/1 out to r=10).
    The adaptive row stays high because the divisor is then the background.
    A near-degenerate LATTICE is unaffected — its rivals sit at a distinct lag
    with background in between, far outside twice the half-max radius of a spot
    — and still reads ~1.0.

    Returns ``inf`` when nothing outside the hill holds anything.
    """
    pad = max(int(pad),
              min(2 * _peak_half_width_bins(H, i, j), _MAX_PEAK_PAD_BINS))
    lo_i, hi_i, lo_j, hi_j = _box(H.shape, i, j, pad)
    masked = np.array(H, dtype=float)
    masked[lo_i:hi_i, lo_j:hi_j] = 0.0
    second = float(masked.max())
    return float(H.max() / second) if second > 0 else float("inf")


#: Width (bins) of the background annulus in ``_peak_significance``.
_SIGNIFICANCE_ANNULUS_BINS = 25


def _poisson_sigma(k, mu):
    """Gaussian-equivalent sigma of seeing at least ``k`` counts when ``mu`` are
    expected: the Poisson upper tail ``P(X >= k)`` mapped through the normal
    quantile.  ``(k - mu) / sqrt(mu)`` reads 15 for 5 counts against 0.1
    expected, where the exact tail gives 5.2, so the plain ratio cannot gate a
    sparse histogram.  When the tail underflows (``k`` far above ``mu``) its
    leading term, with the geometric-series correction, stands in for it."""
    logp = poisson.logsf(k - 1, mu)
    if not np.isfinite(logp):
        logp = poisson.logpmf(k, mu) - np.log1p(-mu / (k + 1.0))
    return float(-ndtri_exp(min(logp, 0.0)))


def _peak_significance(H, i, j, maxsep_arcsec, bin_arcsec):
    """Peak excess over the local background in Poisson sigmas (issue #1232).

    The background ``mu`` is the mean bin population over the bins in an annulus
    centred on the peak that starts twice the hill's half-max radius out (at
    least three bins) and runs ``_SIGNIFICANCE_ANNULUS_BINS`` further,
    restricted to bins whose centre lies inside the search window.  A local
    annulus follows a non-uniform pair density (the footprint ridge of issue
    #158) where a mean over the whole window would sit below it.
    """
    r_in = max(3, 2 * _peak_half_width_bins(H, i, j))
    r_out = r_in + _SIGNIFICANCE_ANNULUS_BINS
    lo_i, hi_i, lo_j, hi_j = _box(H.shape, i, j, r_out)
    ii, jj = np.ogrid[lo_i:hi_i, lo_j:hi_j]
    r_bins = np.hypot(ii - i, jj - j)
    # bin centres sit at -m + (k + 0.5) * bin; the window disc is centred on 0
    x = -maxsep_arcsec + (ii + 0.5) * bin_arcsec
    y = -maxsep_arcsec + (jj + 0.5) * bin_arcsec
    sel = (r_bins >= r_in) & (r_bins <= r_out) & (np.hypot(x, y) <= maxsep_arcsec)
    if not sel.any():
        return float("nan")
    mu = float(H[lo_i:hi_i, lo_j:hi_j][sel].mean())
    if mu <= 0:
        return float("inf")
    return _poisson_sigma(float(H[i, j]), mu)


def min_peak_significance(window_arcsec, bin_arcsec):
    """Significance floor for a peak found by searching one window (issue #1232).

    The largest of ``N`` independent Gaussian bins sits near ``sqrt(2 ln N)``,
    where ``N`` is the number of bins in the window disc; the floor adds
    ``PEAK_SIGNIFICANCE_EXTRA_SIGMA`` to that, 8.3 at the 60" window with 0.1"
    bins.  The bins of a pair histogram are Poisson rather than Gaussian, which
    ``_poisson_sigma`` accounts for in the significance it is compared with.
    """
    n_bins = max(np.pi * (window_arcsec / bin_arcsec) ** 2, 2.0)
    return float(np.sqrt(2.0 * np.log(n_bins)) + PEAK_SIGNIFICANCE_EXTRA_SIGMA)


def refusal_reason(res, min_contrast):
    """Words for why a ``measure_offset`` result is not ``ok`` on the peak itself
    (contrast, or at windows above ``SIGNIFICANCE_GATE_MIN_WINDOW_ARCSEC`` the
    Poisson significance).  A peak whose contrast clears ``min_contrast`` but
    whose significance does not must not be reported as "contrast < floor"
    (issue #1232)."""
    contrast = res["contrast"]
    floor = res.get("min_peak_significance")
    if contrast >= min_contrast and floor is not None:
        return (f"best contrast {contrast:.1f} clears {min_contrast} but the peak at "
                f"the {res['window_arcsec']:.0f}\" window reads "
                f"{res['peak_significance']:.2f} sigma against the trial-corrected "
                f"significance floor {floor:.2f}")
    return f"best contrast {contrast:.1f} < {min_contrast}"


def _hist_peak(dra_arcsec, ddec_arcsec, maxsep_arcsec, bin_arcsec):
    """2-D histogram peak of a cloud of pair offsets.  Returns
    (dra_mas, ddec_mas, off_mas, npairs, contrast, dra_err_mas, ddec_err_mas,
    n_peak, peak_margin, peak_significance).

    ``contrast`` is ``H.max() / np.median(H[H > 0])`` -- the peak bin over the
    median of the OCCUPIED bins, which in a sparse histogram is 1.  See the
    ``DEFAULT_MIN_CONTRAST`` comment for what that means for the floor.

    ``peak_margin`` is the peak over the tallest bin OUTSIDE its own hill (twice
    the half-max radius), which is the quantity ``contrast`` cannot supply: a
    replica lattice puts a rival of nearly equal height elsewhere in the plane
    while the median occupied bin stays at 1, so contrast reads healthy and the
    arg-max is a coin flip.  The exclusion radius is adaptive rather than one
    bin so that the number reads degeneracy and not peak WIDTH -- see
    ``_peak_margin`` for the measured difference.

    ``peak_significance`` is the Poisson upper-tail probability of the peak bin
    given ``mu``, the mean bin population in an annulus around the peak outside
    its own hill and inside the search window, expressed as a Gaussian-
    equivalent sigma (``_peak_significance``).  Contrast divides by the median
    of the occupied bins, which at a fine bin lets a noise maximum read 4-8 in
    a dense field and 5 in a sparse one whose occupied bins hold a single pair;
    the significance counts the peak against the Poisson scatter of the LOCAL
    background, and ``min_peak_significance`` corrects it for the number of
    bins searched.
    ``inf`` when the annulus holds no pairs, ``nan`` when it holds no bins.
    """
    n = len(dra_arcsec)
    m = maxsep_arcsec
    bins = np.arange(-m, m + bin_arcsec, bin_arcsec)
    H, xe, ye = np.histogram2d(dra_arcsec, ddec_arcsec, bins=[bins, bins])
    i, j = np.unravel_index(H.argmax(), H.shape)
    margin = _peak_margin(H, i, j)
    bg = float(np.median(H[H > 0])) if (H > 0).any() else 0.0
    dra0 = (xe[i] + xe[i + 1]) / 2.0
    ddec0 = (ye[j] + ye[j + 1]) / 2.0
    # refine on the pairs within one bin of the peak; the robust scatter of those
    # near-peak pairs gives an error bar on the peak position (MAD-based standard
    # error -- an offset without an error bar cannot gate a threshold decision)
    near = (np.abs(dra_arcsec - dra0) < bin_arcsec) & (np.abs(ddec_arcsec - ddec0) < bin_arcsec)
    n_peak = int(near.sum())
    dra_err = ddec_err = float("nan")
    if n_peak >= 5:
        dra0 = float(np.median(dra_arcsec[near]))
        ddec0 = float(np.median(ddec_arcsec[near]))
        mad_scale = 1.4826 / np.sqrt(n_peak)
        dra_err = float(np.median(np.abs(dra_arcsec[near] - dra0)) * mad_scale * 1000.0)
        ddec_err = float(np.median(np.abs(ddec_arcsec[near] - ddec0)) * mad_scale * 1000.0)
    contrast = float(H.max() / bg) if bg else float("inf")
    significance = _peak_significance(H, i, j, m, bin_arcsec)
    return (dra0 * 1000.0, ddec0 * 1000.0, float(np.hypot(dra0, ddec0) * 1000.0),
            int(n), contrast, dra_err, ddec_err, n_peak, margin, significance)


# Windows (arcsec) the sweep escalates through when a narrow window shows no
# coherent tie.  A LARGE rigid offset (brick-1182 v001 was ~20") has ZERO true
# pairs inside a 3" window -> the peak is noise (low contrast, reference-dependent)
# and looks exactly like "broken/no tie".  Widening the window recovers the real
# peak.  This is the trap that made a 20" offset read as ~2"/incoherent.
DEFAULT_SWEEP_WINDOWS = (3.0, 10.0, 30.0, 60.0)


# All-pairs budget per window.  The sweep evaluates windows up to 60", where a
# dense catalog pair (e.g. a merged catalog vs the full VIRAC2 refcat) produces
# BILLIONS of pairs and kills the process.  Above this budget, ``a`` is
# subsampled (deterministically) -- the histogram PEAK is a density estimate, so
# a uniform subsample preserves both its location and its contrast statistics.
MAX_PAIRS_PER_WINDOW = 3_000_000


# --- window-edge alias (issue #158) -----------------------------------------
# The pair-offset histogram of two ADJACENT but non-overlapping footprints has
# no true peak, but it is NOT flat: the number of pairs at lag (dRA, ddec) is
# the cross-correlation of the two footprints, which grows monotonically toward
# the lag that slides one footprint onto the other.  Inside a finite search
# window that ridge is truncated at the window EDGE, and the histogram's arg-max
# lands on it.  The resulting "peak" is sharp (its bin sits on a real ridge, so
# n_peak and the MAD error bar both look excellent) and it clears the contrast
# floor -- but it is pure geometry, and it MOVES when the window moves.
#
# Measured on W51 nrcblong-vs-nrcalong (issue #158, 2026-07-28), the same
# exposure pair at windows 55/60/66/70/80/90/100":
#     off = 54.8 / 59.8 / 64.7 / 67.2 / 75.9 / 89.0 / 99.5"
# i.e. off ~ the window, every time, with contrast 6-9 throughout.  A REAL tie
# does not do that: it reports the SAME offset at every window that can contain
# it (W51 F480M reads (+20.6, -1.7) mas identically at 1/3/10/30/60").
#
# Two cheap, independent tells follow:
#   * ``window_edge_fraction`` = off / window.  ~1 means the peak is riding the
#     window edge.  Recorded on every result as a diagnostic.
#   * ``window_consistent``: re-measure at INDEPENDENT wider windows and require
#     the peak to REPRODUCE.  This is the gate (see ``confirm_peak_windows``).
WINDOW_EDGE_FRACTION = 0.85

# Edge fraction at which the confirmation probe is WORTH RUNNING (issue #600).
# Distinct from WINDOW_EDGE_FRACTION above, which labels a peak edge-riding in
# the diagnostic figures: this one only decides whether to SPEND a re-measure,
# and the re-measure rejects nothing unless it MEASURES a disagreement.  So it
# is set low, well below the diagnostic label.
#
# The probe used to be conditioned on ``swept`` alone, which reads "the peak is
# larger than the FIRST window, so a wider window is what found it".  An alias
# does not need a sweep to appear: a peak at 2.95" inside the very first 3"
# window is already riding that window's edge, and ``swept`` is False.  All 38
# gc2211 checkpoint records are exactly that -- swept False and
# ``window_consistent`` None on every one, so the guard never ran -- and the
# edge fraction separates their two populations where contrast does not:
#
#     good ties    47-116 mas   edge 0.016-0.037   n_peak  94-914
#     artifacts   895-2973 mas  edge 0.298-0.991   n_peak   6-114
#
# 0.25 sits above every good tie and below every artifact there.
CONFIRM_EDGE_FRACTION = 0.25

# Confirmation probes are placed so the candidate peak sits WELL INSIDE the
# probe window (a probe barely wider than the peak would put it back on the
# edge and confirm the artifact).  1.4x and 2.2x of the measured offset.
CONFIRM_WINDOW_FACTORS = (1.4, 2.2)

# ...and never narrower than these multiples of the window the peak came from,
# paired one-to-one with CONFIRM_WINDOW_FACTORS: a probe at the SAME window is
# not an independent measurement.  Two floors rather than one because for an
# UNSWEPT peak (off < its own window) both factors fall below a single floor
# and collapse onto the same probe window, which would have made the two probes
# one repeated measurement in precisely the case issue #600 added.
#
# WHAT THE SECOND FLOOR CHANGES, precisely (PR #757 review, B1/B3).  A repeated
# probe cannot manufacture a confirmation the single probe did not already
# give: ``consistent = any(p['agrees'])`` and ``any({p, p}) == any({p})``.  The
# collapse was a bookkeeping defect -- ``n_probes`` counted 2 where one window
# was measured -- and the fix is to run a genuinely second window, not to undo
# a false pass.  The direction of the change follows from that:
#
#   * In the COLLAPSE BAND (off/window < 1.25/2.2 = 0.568, where the old single
#     1.25 floor swallowed both factors) the new probe set is a strict SUPERSET
#     of the old -- probe 1 is unchanged and probe 2 is ADDED.  Since
#     ``consistent`` is ``any(...)`` over the measured probes, adding a probe
#     can only turn ``consistent`` False -> True, i.e. it can only make the
#     alias guard reject LESS often.  It is a permissive change there.
#     (``test_in_the_collapse_band_the_second_probe_is_added_not_moved``.)
#   * The ONE strictness path is a first probe that returns no result: the old
#     pair was then (None, None) -> ``consistent`` None -> UNDETERMINED, which
#     rejects nothing; the added wider probe can measure, disagree, and reject.
#     (``test_a_first_probe_with_no_pairs_no_longer_leaves_the_verdict_undetermined``.)
#   * ABOVE the band the second probe is not a duplicate, so it is MOVED
#     outward (2.2*off -> max(2.2*off, 2*base_w)) rather than added, and the
#     verdict direction is not fixed by the arithmetic either way.
#
# Because the collapse-band effect is permissive, the guard that has to hold is
# that an alias in that band is STILL rejected on the two independent probes:
# ``test_collapse_band_peak_is_rejected_on_two_independent_probes`` (unswept)
# and ``test_swept_footprint_alias_in_the_collapse_band_is_still_rejected``
# (the issue #158 footprint geometry).
CONFIRM_MIN_PROBE_FACTORS = (1.25, 2.0)

# Never probe past this: beyond it the pair count explodes and no per-frame or
# per-visit tie could mean anything anyway.
CONFIRM_MAX_WINDOW_ARCSEC = 300.0

# Floor on the peak-agreement tolerance between two windows (mas).  The bin
# widens with the window (``bw = window/150``, capped at
# ``MAX_WINDOW_BIN_ARCSEC``), so two windows can only be expected to agree to a
# few of the COARSER bin widths.
CONFIRM_MIN_TOL_MAS = 100.0


def _window_bin_arcsec(window_arcsec, bin_arcsec):
    """The histogram bin ``_measure_at_window`` uses at this window.

    ``window/150`` keeps the peak resolved as the window widens, capped at
    ``MAX_WINDOW_BIN_ARCSEC`` so that the contrast of a true tie does not fall
    with the square of the window (issue #1232).  The ``window/3000`` term only
    binds above 300", where it stops a custom ``sweep_windows`` entry beyond
    ``CONFIRM_MAX_WINDOW_ARCSEC`` from allocating more than 6000^2 bins.  A
    caller-supplied ``bin_arcsec`` larger than all three still wins.
    """
    return max(bin_arcsec,
               min(window_arcsec / 150.0, MAX_WINDOW_BIN_ARCSEC),
               window_arcsec / 3000.0)


def confirm_peak_windows(a, b, best, bin_arcsec=0.02, min_pairs=30,
                         factors=CONFIRM_WINDOW_FACTORS,
                         max_window_arcsec=CONFIRM_MAX_WINDOW_ARCSEC,
                         min_probe_factors=CONFIRM_MIN_PROBE_FACTORS):
    """Re-measure ``best``'s peak at INDEPENDENT wider windows; does it survive?

    A real rigid offset is a property of the two source lists, so it reads the
    same at every window large enough to contain it.  A window-edge artifact
    (see ``WINDOW_EDGE_FRACTION``) is a property of the WINDOW, so it slides to
    the new edge as soon as the window changes.

    ``min_probe_factors`` pairs one-to-one with ``factors`` and floors each
    probe window at that multiple of the peak's own window, so the two probes
    stay at DIFFERENT windows even when the peak is small relative to its window
    (an unswept edge-riding peak, issue #600); a probe repeated at one window is
    one measurement, not two.

    Returns ``dict(consistent, probes, n_probes)``; the per-window agreement
    tolerance is ``tol_mas`` on each PROBE, not a top-level key (issue #400).
    ``consistent`` is
    True when at least one probe reproduced the peak, False when every probe
    that produced a result disagreed, and None when no probe could be run (no
    pairs, or the probe window would exceed ``max_window_arcsec``) -- an
    UNDETERMINED result must never be read as a pass or as a failure.
    """
    off_arcsec = float(best["off"]) / 1000.0
    base_w = float(best["window_arcsec"])
    probes = []
    for f, floor in zip(factors, min_probe_factors):
        w = max(float(f) * off_arcsec, base_w * float(floor))
        if w > max_window_arcsec or abs(w - base_w) < 0.1 * base_w:
            continue
        if any(abs(w - p["window_arcsec"]) < 0.1 * w for p in probes):
            continue   # already probed there; not an independent measurement
        res = _measure_at_window(a, b, w, bin_arcsec, min_pairs)
        if res is None:
            probes.append(dict(window_arcsec=w, dra=None, ddec=None))
            continue
        tol = max(CONFIRM_MIN_TOL_MAS,
                  3000.0 * max(_window_bin_arcsec(w, bin_arcsec),
                               _window_bin_arcsec(base_w, bin_arcsec)))
        sep = float(np.hypot(res["dra"] - best["dra"], res["ddec"] - best["ddec"]))
        # ``off_mas`` is the canonical spelling of the offset magnitude in the
        # records this module emits (issue #267); ``off`` is written alongside
        # it for the readers and on-disk records that predate the convergence.
        probes.append(dict(window_arcsec=w, dra=res["dra"], ddec=res["ddec"],
                           off=res["off"], off_mas=float(res["off"]),
                           contrast=res["contrast"],
                           peak_margin=res["peak_margin"],
                           npairs=res["npairs"], sep_mas=sep, tol_mas=tol,
                           agrees=bool(sep <= tol)))
    measured = [p for p in probes if p.get("dra") is not None]
    if not measured:
        # UNDETERMINED -- no probe could be run.  Not a pass, not a failure.
        return dict(consistent=None, probes=probes, n_probes=0)
    return dict(consistent=any(p["agrees"] for p in measured),
                probes=probes, n_probes=len(measured))


def _measure_at_window_tree(a, ref, maxsep_arcsec, bin_arcsec, min_pairs,
                            max_pairs=MAX_PAIRS_PER_WINDOW):
    """``_measure_at_window`` against a prebuilt ``KDTreeReference`` — no tree
    rebuilds, parallel queries.  Same deterministic RNG as the plain path,
    but NOT guaranteed numerically identical when the pair budget forces
    subsampling: the plain path keeps a hard 2000-point floor whereas this
    path relaxes the floor so the total-pair budget is not blown by >~2x."""
    n_a = len(a)
    a_xyz = _unit_xyz(a)
    a_ra = np.asarray(a.ra.deg, dtype=float)
    a_dec = np.asarray(a.dec.deg, dtype=float)
    if n_a > 2000 and len(ref) > 0:
        rng = np.random.default_rng(1182)
        probe = rng.choice(n_a, 1000, replace=False)
        est_total = ref.count_within_xyz(a_xyz[probe], maxsep_arcsec) * (n_a / 1000.0)
        if est_total > max_pairs:
            keep = int(n_a * max_pairs / est_total)
            # points floor, but never let the floor blow the total-pair budget
            # by more than ~2x: a 60" window in an ultra-dense field has >1e5
            # neighbours PER point, where a hard 2000-point floor (the plain
            # path's) materializes >4e8 pairs and dominates the runtime
            per_point = max(est_total / n_a, 1.0)
            keep = max(keep, min(2000, int(2 * max_pairs / per_point)), 30)
            sel = rng.choice(n_a, min(keep, n_a), replace=False)
            a_xyz, a_ra, a_dec = a_xyz[sel], a_ra[sel], a_dec[sel]
    ia, ib = ref.pairs_within_xyz(a_xyz, maxsep_arcsec)
    if len(ia) < min_pairs:
        return None
    cosd = np.cos(np.radians(a_dec[ia]))
    ddeg = ref.ra_deg[ib] - a_ra[ia]
    ddeg = (ddeg + 180.0) % 360.0 - 180.0   # RA-wrap-safe difference
    dra = ddeg * 3600.0 * cosd
    ddec = (ref.dec_deg[ib] - a_dec[ia]) * 3600.0
    bw = _window_bin_arcsec(maxsep_arcsec, bin_arcsec)
    (dra_mas, ddec_mas, off_mas, npairs, contrast,
     dra_err_mas, ddec_err_mas, n_peak, peak_margin,
     peak_significance) = _hist_peak(dra, ddec, maxsep_arcsec, bw)
    return dict(dra=dra_mas, ddec=ddec_mas, off=off_mas, npairs=npairs,
                contrast=contrast, window_arcsec=maxsep_arcsec,
                dra_err=dra_err_mas, ddec_err=ddec_err_mas, n_peak=n_peak,
                peak_margin=peak_margin, peak_significance=peak_significance,
                bin_arcsec=bw)


def _measure_at_window(a, b, maxsep_arcsec, bin_arcsec, min_pairs,
                       max_pairs=MAX_PAIRS_PER_WINDOW):
    """Single-window histogram-peak offset.  Returns a result dict or None."""
    if isinstance(b, KDTreeReference):
        return _measure_at_window_tree(a, b, maxsep_arcsec, bin_arcsec,
                                       min_pairs, max_pairs)
    n_a = len(a)
    if n_a > 2000 and len(b) > 0:
        # probe the pair density on a small subsample, then cap the total
        rng = np.random.default_rng(1182)
        probe = rng.choice(n_a, 1000, replace=False)
        ia_p, _, _, _ = search_around_sky(a[probe], b, maxsep_arcsec * u.arcsec)
        est_total = len(ia_p) * (n_a / 1000.0)
        if est_total > max_pairs:
            keep = max(int(n_a * max_pairs / est_total), 2000)
            a = a[rng.choice(n_a, min(keep, n_a), replace=False)]
    ia, ib, _, _ = search_around_sky(a, b, maxsep_arcsec * u.arcsec)
    if len(ia) < min_pairs:
        return None
    cosd = np.cos(np.radians(a[ia].dec.value))
    dra = (b[ib].ra - a[ia].ra).to(u.arcsec).value * cosd
    ddec = (b[ib].dec - a[ia].dec).to(u.arcsec).value
    # ~150 bins across the window so the peak stays resolved as we widen,
    # capped at MAX_WINDOW_BIN_ARCSEC
    bw = _window_bin_arcsec(maxsep_arcsec, bin_arcsec)
    (dra_mas, ddec_mas, off_mas, npairs, contrast,
     dra_err_mas, ddec_err_mas, n_peak, peak_margin,
     peak_significance) = _hist_peak(dra, ddec, maxsep_arcsec, bw)
    return dict(dra=dra_mas, ddec=ddec_mas, off=off_mas, npairs=npairs,
                contrast=contrast, window_arcsec=maxsep_arcsec,
                dra_err=dra_err_mas, ddec_err=ddec_err_mas, n_peak=n_peak,
                peak_margin=peak_margin, peak_significance=peak_significance,
                bin_arcsec=bw)


def measure_offset(a, b, maxsep=3.0 * u.arcsec, bin_arcsec=0.02, min_pairs=30,
                   min_contrast=None, raise_on_low_contrast=False, context="",
                   sweep=True, sweep_windows=None, confirm_windows=False):
    """Bulk on-sky offset to move ``a`` onto ``b`` (mas), via offset-histogram
    stacking of all pairs within ``maxsep``.  Density-immune; the sanctioned
    replacement for NN-median.

    Parameters
    ----------
    a, b : SkyCoord
        Source lists.  Offset is (b - a) at the histogram peak.
    maxsep : Quantity
        Initial pair-search window.
    bin_arcsec : float
        Base histogram bin size (arcsec); the bin widens with the window to keep
        the peak resolved.
    min_contrast : float or None
        Peak/median contrast floor for a "real" tie (default
        ``DEFAULT_MIN_CONTRAST``).  Below it the tie is flagged (``ok=False``).
        At windows above ``SIGNIFICANCE_GATE_MIN_WINDOW_ARCSEC`` the peak must
        also reach ``min_peak_significance`` (issue #1232).
    raise_on_low_contrast : bool
        If True, raise ``NoCoherentTieError`` when NO window yields a coherent tie.
    sweep : bool
        If the initial window shows no coherent tie (contrast < ``min_contrast``),
        AUTO-ESCALATE the search window through ``sweep_windows`` and keep the
        highest-contrast result.  This is ON by default: it is the guard against a
        large offset masquerading as "no tie" (the brick-1182 v001 trap), and it
        is what makes the contrast threshold meaningful: with ``sweep=False``
        the contrast comes from one narrow window, in which a large offset and a
        genuine absence of a tie are indistinguishable.
    sweep_windows : iterable of float or None
        Windows (arcsec) to escalate through (default ``DEFAULT_SWEEP_WINDOWS``).
    confirm_windows : bool
        Require a peak that could be an ARTIFACT OF ITS WINDOW to reproduce at
        independent, wider windows before it is trusted
        (``confirm_peak_windows``).  A window-edge alias -- a peak that is a
        property of the search window rather than of the two source lists -- is
        rejected here (``ok`` False, ``alias_rejected`` True); see
        ``WINDOW_EDGE_FRACTION`` and issue #158.  Two peaks qualify: a SWEPT one
        (bigger than the first window, so widening is what found it) and one
        whose ``window_edge_fraction`` reaches ``CONFIRM_EDGE_FRACTION`` --
        an unswept peak already riding its FIRST window's edge, which is what
        every gc2211 checkpoint record was and what the swept-only trigger
        skipped (issue #600).  Costs one or two extra measurements, and only on
        those, so an ordinary small tie (edge fraction ~0.01) is numerically and
        computationally untouched.  Off by default so an arbitrary caller opts
        in, but the BULK reference tie (``measure_reference_tie``) now opts in:
        the earlier worry -- that it legitimately reports a large swept offset
        only the widest window can contain -- is covered by
        ``confirm_peak_windows`` rejecting only on a MEASURED disagreement, so a
        genuine gross shift reproduces at the wider probes and survives
        (``test_true_large_offset_survives_confirmation``, issues #158 and
        #257).

    Returns
    -------
    dict or None
        ``dict(dra, ddec, off, npairs, contrast, peak_margin, peak_significance,
        min_peak_significance, bin_arcsec, ok, window_arcsec,
        swept, dra_err, ddec_err, n_peak, window_edge_fraction, windows)`` (mas), or
        None if too few pairs at every window.  ``ok`` is False when NO window
        reaches ``min_contrast`` (or, with ``confirm_windows``, when a swept or
        edge-riding peak failed confirmation), and when the reported window is
        wider than ``SIGNIFICANCE_GATE_MIN_WINDOW_ARCSEC`` and the peak's
        ``peak_significance`` is below ``min_peak_significance`` (a trial-
        corrected Poisson significance against the local background; ``None``
        for the narrower windows, which are gated on contrast alone).  Window
        selection stays on contrast, except that a wide peak refused by the
        significance floor yields to a narrower window that passes its own gate
        and reads the same peak (within ``CONFIRM_MIN_TOL_MAS`` or three
        thousand of the coarser bin, as in ``confirm_peak_windows``).  The 3"
        and 10" windows have no significance test of their own, so a noise
        maximum that clears the contrast floor within that tolerance of a
        refused wide-window maximum is readmitted: of 50 pairs of independent
        uniform 50" fields (0.05-1.5 stars/arcsec^2) the default sweep reads
        ``ok`` for 1, where the base reads 50 of 50 ``ok`` (an independent
        review's 125-pair run found 2).
        Broad scatter is refused as well: at 0.3" scatter, 1.5 stars/arcsec^2
        and 20-30" true shifts, 11 of 24 fields read ``ok`` (7 within 150 mas of
        the truth) against 24 of 24 at the base, of which 11 are within 150 mas.
        ``bin_arcsec`` is the histogram bin of the reported window
        (``_window_bin_arcsec``).
        ``window_arcsec`` is the window the reported peak came from -- a value
        >> your expected offset is the tell that the tie was only found after
        widening (investigate: the frame is grossly shifted).  ``dra_err`` /
        ``ddec_err`` are MAD-based standard errors of the peak position from
        the ``n_peak`` near-peak pairs.  ``window_edge_fraction`` is
        ``off / window`` -- near 1 the peak is riding the window edge.  Two
        non-overlapping footprints have a pair-density ridge at the lag that
        slides one onto the other, and the window truncates it, so the arg-max
        lands on the cut: that is footprint geometry, not a tie (issue #158).
        Widening the window MOVES such a peak instead of removing it;
        ``confirm_windows`` / ``window_consistent`` is the gate.
        ``windows`` records every evaluated window so a record can be audited
        after the fact.

        The offset magnitude of THIS dict is ``off`` only, deliberately: three
        callers refine ``dra``/``ddec`` after the measurement and recompute
        ``off`` in place (``interframe_overlap._confirm_tie`` callers,
        ``visit_consensus`` half-bridge), so a mirrored ``off_mas`` here would
        silently go stale on a refined result.  The mirrored, canonical
        ``off_mas`` is written on the derived per-cell / per-window RECORDS
        (``measure_offset_grid`` cells, ``windows`` entries), which nothing
        mutates after the fact.  See issue #267.

        ``dra``/``ddec`` here are the HISTOGRAM PEAK, which against a DENSE
        reference carries a several-mas bias -- the correlated wrong-pair
        background described in this module's docstring, distinct from the
        NN-collapse this method is immune to.  Read it as a DETECTION of the
        tie's size, not as the precise bulk: refine same-star through
        ``local_residual_map`` (single giant cell), or call
        ``visit_consensus.measure_reference_tie``, which sequences the two and
        reports ``bulk_source``.  Against a SPARSE reference (the Gaia-only
        subset) the peak is clean and no refinement is needed.  Issue #397.
    """
    min_contrast = DEFAULT_MIN_CONTRAST if min_contrast is None else min_contrast
    maxsep_arcsec = maxsep.to(u.arcsec).value if hasattr(maxsep, "to") else float(maxsep)

    windows = [maxsep_arcsec]
    if sweep:
        extra = list(sweep_windows) if sweep_windows is not None else list(DEFAULT_SWEEP_WINDOWS)
        for w in extra:
            if w > maxsep_arcsec:
                windows.append(float(w))

    # Evaluate every window and take the GLOBAL max-contrast peak. We must not stop
    # early on a moderate peak at an intermediate window: a window still smaller than
    # the true offset contains only noise, which can clear a contrast floor by chance
    # (that noise peak is what made v001's 20" offset read as ~1.6"). Only a window
    # that actually CONTAINS the offset produces the real, dominant peak.
    best = None
    evaluated = []
    measured = []
    for w in windows:
        res = _measure_at_window(a, b, w, bin_arcsec, min_pairs)
        if res is None:
            evaluated.append(dict(window_arcsec=w, dra=None, ddec=None))
            continue
        measured.append(res)
        # both spellings of the offset magnitude -- see issue #267; ``off_mas``
        # is canonical, ``off`` is retained for already-written records
        evaluated.append(dict(window_arcsec=w, dra=res["dra"], ddec=res["ddec"],
                              off=res["off"], off_mas=float(res["off"]),
                              contrast=res["contrast"],
                              peak_margin=res["peak_margin"],
                              peak_significance=res["peak_significance"],
                              bin_arcsec=res["bin_arcsec"],
                              npairs=res["npairs"], n_peak=res["n_peak"]))
        if best is None or res["contrast"] > best["contrast"]:
            best = res

    if best is None:
        return None

    def _gate(res):
        # Above SIGNIFICANCE_GATE_MIN_WINDOW_ARCSEC the contrast alone is not
        # enough: the capped bin leaves the median occupied bin at several
        # pairs in a dense field, so a noise maximum can reach the floor
        # (issue #1232).  A NaN significance (no background bins) compares
        # False and fails the gate.
        floor = None
        ok = bool(res["contrast"] >= min_contrast)
        if res["window_arcsec"] > SIGNIFICANCE_GATE_MIN_WINDOW_ARCSEC:
            floor = min_peak_significance(res["window_arcsec"], res["bin_arcsec"])
            ok = bool(ok and res["peak_significance"] >= floor)
        return ok, floor

    best["ok"], best["min_peak_significance"] = _gate(best)
    if not best["ok"] and best["min_peak_significance"] is not None:
        # The finer wide-window bin gathers the scattered pairs of a WEAK small
        # tie into one bin, so a wide window can out-score the narrow one that
        # found the same peak and then fail a floor sized for its many bins.
        # Fall back to the highest-contrast narrower window that passes its
        # own gate and read the same peak, to within the confirmation
        # tolerance; a narrower window cannot certify a peak the wide one did
        # not see, so this never turns a refusal on a different peak into ok.
        tol = max(CONFIRM_MIN_TOL_MAS, 3000.0 * best["bin_arcsec"])
        same_peak = [
            r for r in measured
            if r["window_arcsec"] < best["window_arcsec"] and _gate(r)[0]
            and np.hypot(r["dra"] - best["dra"], r["ddec"] - best["ddec"]) <= tol]
        if same_peak:
            best = max(same_peak, key=lambda r: r["contrast"])
            best["ok"], best["min_peak_significance"] = _gate(best)
    # swept = the measured offset EXCEEDS the initial window, i.e. the narrow window
    # could not have contained it and the sweep is what found it. A True here on a
    # tie you expected to be small means the frame is grossly shifted -- investigate.
    best["swept"] = (best["off"] / 1000.0) > maxsep_arcsec
    best["windows"] = evaluated
    best["window_edge_fraction"] = (
        float(best["off"] / 1000.0 / best["window_arcsec"])
        if best["window_arcsec"] > 0 else 0.0)
    # A peak that could be an artifact of its own window must REPRODUCE at an
    # independent window or it is geometry/noise, not a tie (issue #158).  Only
    # a measured DISAGREEMENT rejects: an undetermined confirmation (no probe
    # could run) leaves the result as it was.
    best["window_consistent"] = None
    best["alias_rejected"] = False
    # ``swept`` means the peak exceeded the FIRST window; an alias riding the
    # edge of that first window is not swept and used to skip the probe
    # entirely (issue #600), so the edge fraction triggers it as well.
    if confirm_windows and best["ok"] and (
            best["swept"]
            or best["window_edge_fraction"] >= CONFIRM_EDGE_FRACTION):
        conf = confirm_peak_windows(a, b, best, bin_arcsec=bin_arcsec,
                                    min_pairs=min_pairs)
        best["window_confirmation"] = conf
        best["window_consistent"] = conf["consistent"]
        if conf["consistent"] is False:
            best["ok"] = False
            best["alias_rejected"] = True
    if not best["ok"] and raise_on_low_contrast:
        if best["alias_rejected"]:
            raise NoCoherentTieError(
                f"No trustworthy astrometric tie ({context or 'unspecified'}): the "
                f"only peak ({best['off'] / 1000.0:.1f}\" at the {best['window_arcsec']:.0f}\" "
                f"window, contrast {best['contrast']:.1f}) did NOT reproduce at an "
                f"independent window -- it rode the window edge "
                f"(off/window = {best['window_edge_fraction']:.2f}), so it is the "
                f"footprint geometry, not a tie (issue #158).")
        raise NoCoherentTieError(
            f"No coherent astrometric tie ({context or 'unspecified'}) at any window "
            f"up to {windows[-1]:.0f}\": {refusal_reason(best, min_contrast)} "
            f"({best['npairs']} pairs). The two source lists are not "
            f"registered (broken/untied WCS). Do NOT trust a NN-median 'agreement'.")
    return best


def measure_offset_grid(a, b, nx=6, ny=6, ra_bounds=None, dec_bounds=None,
                        maxsep=3.0 * u.arcsec, bin_arcsec=0.02, min_pairs=30,
                        min_contrast=None, max_off_mas=None, context=""):
    """Per-tile offset map — measure ``measure_offset`` in an ``nx`` x ``ny`` grid
    over the field.  A bulk offset ~0 can HIDE a half-mosaic that is untied
    (brick-1182 visit-001), so ALWAYS map per tile before signing off.

    ``max_off_mas`` is the per-tile offset-MAGNITUDE ceiling.  A tile can have a
    razor-sharp, high-contrast peak (contrast >> ``min_contrast``) that sits at a
    real, non-zero offset — a locally MISREGISTERED tile that is perfectly
    self-consistent.  Contrast alone (the pre-2026-07 behaviour) CANNOT see this:
    it only asks "is there a coherent peak?", not "is the peak at ZERO?".  That
    blind spot let a ~90 mas local seam residual in brick-1182 F200W (visit-001
    side, where a single rigid per-visit shift left a field-dependent residual)
    pass with contrast ~20 — and the drizzle doubled every star in the overlap.
    When ``max_off_mas`` is set, a tile is ``ok`` only if it BOTH has a coherent
    peak (contrast) AND that peak is within ``max_off_mas`` of zero.  Leave it
    ``None`` for pure offset-mapping, where you want the value and not a
    verdict.

    **No production caller passes it, and this docstring used to tell you to
    pass it "for any release/QC sign-off" (issue #392).**  That instruction was
    written when this function was the interframe-overlap gate's per-tile
    estimator; it stopped being that in 0fb1958 (2026-07-13), because a
    per-tile histogram over a 40-250-star tile produces a noise peak that
    clears any contrast floor and lands anywhere in the window.  The release
    gate's magnitude limit is now ``interframe_overlap.overlap_offset_grid(...,
    tol_mas=...)``, on matched pairs.

    The production callers of THIS function are
    ``visit_consensus.measure_reference_tie`` (every m2-m6 checkpoint),
    ``bulk_astrometry_update`` and ``diagnostics.astrometry_figs``; none passes
    ``max_off_mas``.  ``monitoring/`` names this function in comments and prose
    only -- it reads the per-tile map out of a checkpoint record and applies
    its own ``LOCAL_CELL_TOL_MAS`` test, so it is not the caller and cannot
    switch the parameter on.  With ``max_off_mas=None`` ``off_ok`` is
    unconditionally True and ``clean`` is a statement about contrast alone --
    and ``measure_reference_tie`` reads exactly that ``clean`` as its
    ``per_tile_ok``, which is one of the four terms of ``apply_ok``, the
    verdict that decides whether a measured reference tie may correct a
    field's offsets table.  So the open half of #392 is a checkpoint question,
    not a monitoring one, and it is not free: of the 312 ``clean`` per-tile
    maps in the checkpoint records on 2026-08-26, 113 carry a
    ``worst_off_mas`` above 30 mas, so a 30 mas ceiling would turn each of
    those ``apply_ok`` false.  Read that census as a bound on what ``clean``
    does NOT say, and not as 113 misregistered fields: in 102 of the 113 the
    worst CELL was measured at a SWEPT window (> 3"), the per-tile
    noise/geometry regime of issue #158, while the same records' bulk ties
    have a median of 10.9 mas.  A ceiling here therefore has to say what to do
    with a swept cell as well as what number to use.  (The counts move as the
    tree moves -- they read 434 maps / 312 ``clean`` / 120 over 30 mas one day
    earlier; recount before quoting them.)

    Use a FINE grid for QC (``nx=ny`` >= ~16 so a thin overlap strip is not
    diluted inside a coarse tile); a 4x4 grid hid the brick-1182 seam.

    **This is no longer the spatial GATE against a dense reference on a small,
    verified tie** (issue #610).  Each cell's answer is the height of one
    histogram bin over the tallest noise bin, and over a tile holding ~100
    stars in common with a reference whose positions scatter ~40 mas that
    margin is a handful of COUNTS -- on cloudef F210M vs VIRAC2 it ran -4 to
    +17 across 36 cells and went NEGATIVE in four, which reported 0.93"-5.95"
    off noise bins on a field tied at 0.334 mas same-star.  So
    ``measure_reference_tie`` gates on :func:`same_star_region_map` whenever
    same-star pairing is unambiguous, keeps THIS grid as the gate on a swept
    or otherwise unpairable tie (where matched pairs have no standing and this
    is the only estimator that works), and records which in
    ``per_tile_source``.  The map itself is still measured and recorded on
    every path.

    Returns
    -------
    dict
        ``dict(cells=[...], n_ok, n_total, worst_off_mas, min_contrast_seen,
        worst_off_cell, clean)``.  Each cell gets ``ok`` (contrast AND, if
        ``max_off_mas`` set, magnitude) and ``off_ok``.  ``clean`` is True only
        if every covered cell is ``ok``.

        Each cell's offset magnitude is available as ``off_mas`` (canonical,
        same spelling as ``local_residual_map`` cells and as the
        ``worst_off_cell`` summary) and, for back-compatibility with records
        and readers written before issue #267, also as ``off``.  Both hold the
        same value; prefer ``off_mas``.
    """
    min_contrast = DEFAULT_MIN_CONTRAST if min_contrast is None else min_contrast
    ra = a.ra.deg
    dec = a.dec.deg
    r0, r1 = ra_bounds if ra_bounds else (float(ra.min()), float(ra.max()))
    d0, d1 = dec_bounds if dec_bounds else (float(dec.min()), float(dec.max()))
    re = np.linspace(r0, r1, nx + 1)
    de = np.linspace(d0, d1, ny + 1)
    cells = []
    for i in range(nx):
        for j in range(ny):
            sel = (ra >= re[i]) & (ra < re[i + 1]) & (dec >= de[j]) & (dec < de[j + 1])
            if sel.sum() < min_pairs:
                continue
            res = measure_offset(a[sel], b, maxsep=maxsep, bin_arcsec=bin_arcsec,
                                 min_pairs=min_pairs, min_contrast=min_contrast,
                                 context=f"{context} tile[{i},{j}]")
            if res is None:
                continue
            contrast_ok = bool(res["ok"])
            off_ok = True if max_off_mas is None else (res["off"] <= max_off_mas)
            # CELL OFFSET KEY (issue #267): a cell carries the SAME number under
            # BOTH ``off_mas`` and ``off``.  ``off_mas`` is the canonical name --
            # it states the unit, it is what the ``worst_off_cell`` summary in
            # this same return dict uses, and it is what ``local_residual_map``
            # cells have always used.  ``off`` is kept only so that (a) records
            # already written to disk under the old spelling and (b) readers
            # written against them keep working; new readers should use
            # ``off_mas``.  Writing both is what lets the two spellings converge
            # without invalidating any recorded checkpoint.
            res.update(ix=i, iy=j, contrast_ok=contrast_ok, off_ok=bool(off_ok),
                       ok=bool(contrast_ok and off_ok),
                       off_mas=float(res["off"]))
            cells.append(res)
    n_ok = sum(1 for c in cells if c["ok"])
    worst = max(cells, key=lambda c: c["off_mas"], default=None)
    return dict(cells=cells, n_ok=n_ok, n_total=len(cells),
                worst_off_mas=max((c["off_mas"] for c in cells), default=float("nan")),
                worst_off_cell=(None if worst is None else dict(
                    ix=worst["ix"], iy=worst["iy"], off_mas=worst["off_mas"],
                    contrast=worst["contrast"])),
                min_contrast_seen=min((c["contrast"] for c in cells), default=float("nan")),
                clean=bool(cells) and n_ok == len(cells))


def agree_across_references(a, ref_a, ref_b, tol_mas=100.0, label_a="refA",
                           label_b="refB", **kwargs):
    """Measure the offset of ``a`` against TWO independent references and check they
    AGREE.  A spurious histogram peak (e.g. a large offset only partly captured, or
    a crowding artefact) is REFERENCE-DEPENDENT -- it moves when you swap a dense
    catalogue (VIRAC2) for a sparse one (Gaia-only).  A real rigid tie gives the
    same peak against both.  brick-1182 v001 measured at a narrow window gave
    VIRAC 2.7" vs Gaia 2.0" with dRA differing ~700 mas: that DISAGREEMENT was the
    tell it was not a clean tie (the true offset was ~20", outside the window).

    Returns
    -------
    dict
        ``dict(a=<measure_offset result>, b=<...>, ddra_mas, dddec_mas, sep_mas,
        agree)``.  ``agree`` is False if either measurement failed/low-contrast or
        the two peaks differ by more than ``tol_mas``.
    """
    ra = measure_offset(a, ref_a, context=label_a, **kwargs)
    rb = measure_offset(a, ref_b, context=label_b, **kwargs)
    out = dict(a=ra, b=rb)
    if ra is None or rb is None or not ra.get("ok") or not rb.get("ok"):
        out.update(ddra_mas=float("nan"), dddec_mas=float("nan"),
                   sep_mas=float("nan"), agree=False)
        return out
    ddra = ra["dra"] - rb["dra"]
    dddec = ra["ddec"] - rb["ddec"]
    sep = float(np.hypot(ddra, dddec))
    out.update(ddra_mas=ddra, dddec_mas=dddec, sep_mas=sep, agree=sep <= tol_mas)
    return out


class GlobalTieNotVerifiedError(RuntimeError):
    """Raised when ``local_residual_map`` is called without a verified small global
    tie.  Per-star matched-pair statistics are only meaningful AFTER the bulk
    offset is known (via ``measure_offset``) to be much smaller than the match
    radius -- otherwise the matching pairs the WRONG stars and the residual map
    fabricates false agreement (the banned dense-NN failure mode)."""


def local_residual_map(a, b, global_result, cell_arcsec=2.0,
                       match_radius=0.3 * u.arcsec, min_stars=10,
                       tol_mas=15.0, nsigma=3.0, context="", return_pairs=False,
                       sigma_b_mas=None, sigma_cap_mas=None,
                       align_to_footprint=False):
    """Fine-scale (default 2"x2" cell) residual-offset map from matched pairs,
    AFTER a verified global tie.  This is the sanctioned "histogram refinement"
    class of measurement: the coarse offset is measured first with the
    density-immune ``measure_offset``; only when that verified tie is much
    smaller than the match radius do per-star pairings become unambiguous, and
    the per-cell robust mean of the pair residuals (with a standard error) maps
    local distortion/misregistration at scales ``measure_offset_grid`` cannot
    reach (its histogram peak needs more pairs per cell than a 2" cell holds).

    A cell is only FLAGGED when it is both large AND significant:
    ``|mean| > tol_mas`` and ``|mean| > nsigma * sem`` and ``n >= min_stars``.
    A 15 mas "offset" carried by one star is not a measurement.

    Parameters
    ----------
    a, b : SkyCoord
        Source lists.  Residuals are (b - a) per matched pair, minus the global
        offset from ``global_result``.
    global_result : dict
        The ``measure_offset(a, b)`` result.  REQUIRED.  Must have ``ok=True``,
        ``swept=False``, and ``off`` < match_radius/3, else
        ``GlobalTieNotVerifiedError`` is raised.
    cell_arcsec : float
        Cell size of the residual map (arcsec).
    match_radius : Quantity
        Pair-search radius.  Keep small (default 0.3") -- ambiguity rises with
        radius in a dense field.
    min_stars : int
        Minimum matched pairs in a cell for the cell to be measurable.
    tol_mas : float
        Local residual-offset tolerance (mas).
    nsigma : float
        Significance requirement: a cell is only flagged when its mean residual
        exceeds ``nsigma`` times its standard error.
    return_pairs : bool
        Also return the per-PAIR arrays the cells were binned from
        (``pairs=dict(ia, ib, ix, iy, resid_mas)``).  ``same_star_region_map``
        needs them to count each cell's TIGHT pairs, which is how a region
        that kept only CHANCE matches is told from one that kept its own stars
        (issue #610 review); a caller that re-matched to get them would be
        re-running the pairing this function already did, on its own rules.
    sigma_b_mas : array-like or None
        Per-star PREDICTED reference-position sigma (mas), aligned to ``b``
        (issue #965 item 1, following #957).  ``None`` (default) reproduces
        today's behaviour exactly -- an old refcat with no sigma column loads
        and gates the same as before, with a logged note at the load site
        (``visit_consensus.load_reference_catalog``), not here.  When given:

        * a pair whose ``sigma_b_mas`` EXCEEDS ``sigma_cap_mas`` is DROPPED
          before it can enter a cell's ``n`` or its statistic -- a star VIRAC2
          itself cannot place better than the cap is not evidence the JWST
          frame is off by that much;
        * a pair with UNKNOWN (NaN) sigma is KEPT (never cut solely for
          lacking a sigma -- this is what makes the cut safe on a refcat with
          a partial sigma column, e.g. a Gaia leg queried before it carried
          error columns);
        * the per-cell ``dra_mas``/``ddec_mas`` become the INVERSE-VARIANCE
          WEIGHTED median of the surviving pairs
          (``reference_uncertainty.weighted_median`` /
          ``weights_with_unknown_fallback``) instead of the plain median --
          still a robust (order) statistic, per CLAUDE.md's ban on a
          mean/median NN estimator, just one that trusts a well-measured
          VIRAC2 star more than a poorly-measured one.  An unknown-sigma pair
          gets the MEDIAN weight of the cell's known-sigma pairs rather than
          zero, so it still contributes rather than silently vanishing.
    sigma_cap_mas : float or None
        The cut threshold (mas).  ``None`` (default, only meaningful when
        ``sigma_b_mas`` is given) uses ``DEFAULT_SIGMA_CAP_MAS``.
    align_to_footprint : bool
        ``False`` (default, byte-identical to the pre-#989 grid): bin on the
        plain RA/Dec-axis grid anchored at the matched pairs' own bounding
        box.  ``True``: bin on :func:`footprint_aligned_grid` fitted to ``a``
        (the FULL first-argument catalog, so the fit sees the mosaic's own
        boundary rather than just the matched subset) -- a grid rotated to
        the footprint's own angle with a cell size that divides its extent
        evenly, so the edge row/column is a full cell rather than whatever
        remainder is left over by a fixed step from an arbitrary origin (see
        that function's docstring; issue #989, the gc-treasury o084 sliver-
        column false seam).  Falls back to the plain grid, with
        ``footprint_grid['ok']=False`` and a ``reason``, when ``a`` has too
        few positions to fit a rotation (:data:`REGION_FOOTPRINT_ALIGN_MIN_POINTS`).
        Only :func:`same_star_region_map` turns this on; every other caller
        (``interframe_overlap``, ``stage_release``, ``multiepoch_pm`` -- all
        2" cells, where a remainder sliver is a small fraction of one cell)
        keeps the plain grid by default.

    Returns
    -------
    dict
        ``dict(cells=[...], n_cells, n_measured, n_pairs, n_flagged,
        worst_off_mas, worst_sig_off_mas, clean, footprint_grid)``, plus
        ``reason`` on an empty map and ``pairs`` when ``return_pairs``.
        ``footprint_grid`` is ``None`` unless ``align_to_footprint=True``, in
        which case it is the ``footprint_aligned_grid`` dict actually used
        (``ok=False`` and a ``reason`` when the fallback fired).  ``n_pairs``
        is the number of UNAMBIGUOUS matched pairs the map was built from (after the sigma cut,
        when one was applied).  Each cell:
        ``dict(ra0, dec0, ix, iy, n, dra_mas, ddec_mas, dra_sem, ddec_sem,
        off_mas, significant, flagged, n_cut)``.  ``clean`` is True when no
        cell is flagged AND at least one cell was measurable.  ``n_cut`` is 0
        unless ``sigma_b_mas`` is given, in which case it is the number of
        pairs in that specific cell dropped by the sigma cap (a cell can drop
        below ``min_stars`` and disappear from ``cells`` entirely -- that cell's
        cut pairs are counted only in the top-level ``n_sigma_cut``, not per
        surviving cell).  Top level also carries ``sigma_cap_mas`` (the
        cap actually used, ``None`` when no sigma was supplied),
        ``n_sigma_cut`` (total pairs dropped) and ``n_sigma_unknown`` (pairs
        kept with unknown sigma), so a caller (the checkpoint record) can show
        how much of the map the cut touched.

        ``off_mas`` is the canonical per-cell offset key, the same one
        ``measure_offset_grid`` cells now carry (issue #267), so one reader can
        consume cells from either producer.
    """
    if global_result is None or not global_result.get("ok"):
        raise GlobalTieNotVerifiedError(
            f"local_residual_map({context}): no verified global tie -- run "
            f"measure_offset first and fix the bulk registration before mapping "
            f"local residuals.")
    radius_arcsec = match_radius.to(u.arcsec).value if hasattr(match_radius, "to") \
        else float(match_radius)
    if global_result.get("swept"):
        raise GlobalTieNotVerifiedError(
            f"local_residual_map({context}): global tie was only found by window "
            f"SWEEP (offset {global_result['off']:.0f} mas) -- the frame is grossly "
            f"shifted; correct the bulk offset before mapping local residuals.")
    if global_result["off"] > radius_arcsec * 1000.0 / 3.0:
        raise GlobalTieNotVerifiedError(
            f"local_residual_map({context}): global offset {global_result['off']:.1f} "
            f"mas is not << match radius {radius_arcsec * 1000:.0f} mas; matched "
            f"pairs would be ambiguous. Correct the bulk offset first.")

    gdra_deg = (global_result["dra"] / 3.6e6)  # on-sky mas -> deg (Δα·cosδ)
    gddec_deg = (global_result["ddec"] / 3.6e6)

    # Fit the footprint-aligned grid from the FULL first-argument catalog
    # (issue #989) before any pairing -- it describes the mosaic's own
    # boundary regardless of how many pairs end up matching, and an empty
    # map still reports whether/why the alignment did or did not apply.
    footprint_grid = (footprint_aligned_grid(a, cell_arcsec)
                      if align_to_footprint else None)

    def _no_pairs(n_pairs=0, reason=None):
        # A map can come back empty three ways, and `n_pairs` alone separates
        # only one of them (issue #400): the "0 pairs found" and "pairs found
        # but ALL ambiguous" branches both report 0, because n_pairs counts
        # UNAMBIGUOUS pairs and the second case has none either.  The third --
        # pairs binned but every cell below min_stars -- does not come through
        # here at all; it returns the full dict with `cells=[]` and a non-zero
        # n_pairs.  `reason` names which branch this is, so a caller reporting
        # "every cell held too few stars" is not naming a cause it never
        # checked.
        out = dict(cells=[], n_cells=0, n_measured=0, n_flagged=0,
                   n_pairs=n_pairs, reason=reason,
                   worst_off_mas=float("nan"), worst_sig_off_mas=float("nan"),
                   clean=False, footprint_grid=footprint_grid)
        if return_pairs:
            empty_i = np.zeros(0, dtype=int)
            out["pairs"] = dict(ia=empty_i, ib=empty_i, ix=empty_i, iy=empty_i,
                                resid_mas=np.zeros(0, dtype=float))
        return out

    ia, ib, sep, _ = search_around_sky(a, b, radius_arcsec * u.arcsec)
    if len(ia) == 0:
        return _no_pairs(n_pairs=0, reason="no pairs within match_radius")
    # keep only the NEAREST b for each a (unambiguous association given the
    # verified small tie), then require uniqueness of the b partner
    order = np.lexsort((sep.arcsec, ia))
    ia_o, ib_o = ia[order], ib[order]
    first = np.concatenate(([True], ia_o[1:] != ia_o[:-1]))
    ia_n, ib_n = ia_o[first], ib_o[first]
    _, b_counts = np.unique(ib_n, return_counts=True)
    b_multi = set(np.unique(ib_n)[b_counts > 1])
    keep = np.array([bi not in b_multi for bi in ib_n])
    ia_n, ib_n = ia_n[keep], ib_n[keep]
    # The uniqueness filter can remove EVERY pair -- in a crowded field each `b`
    # can be the nearest partner of more than one `a`, and when that is true of
    # all of them nothing survives.  The `len(ia) == 0` guard above does not
    # cover this: pairs WERE found, they were just all ambiguous.  Falling
    # through leaves `ra_deg` zero-size and `ra_deg.min()` raises
    # "zero-size array to reduction operation minimum which has no identity",
    # which crashed the whole --refcat arbiter run of
    # check_interframe_overlap.py on brick F187N (2026-08-03) after it had
    # already cleared F182M -- an unhandled exception instead of the "could not
    # measure this pair" answer the caller is written to handle.
    if len(ia_n) == 0:
        return _no_pairs(n_pairs=0,
                         reason=f"all {len(ia)} pair(s) ambiguous "
                                f"(no unique nearest partner)")

    cosd = np.cos(np.radians(a[ia_n].dec.value))
    dra = (b[ib_n].ra - a[ia_n].ra).to(u.arcsec).value * cosd * 1000.0 - global_result["dra"]
    ddec = (b[ib_n].dec - a[ia_n].dec).to(u.arcsec).value * 1000.0 - global_result["ddec"]

    ra_deg = a[ia_n].ra.deg
    dec_deg = a[ia_n].dec.deg
    if footprint_grid is not None and footprint_grid.get("ok"):
        # Footprint-aligned grid (issue #989): rotated to the mosaic's own
        # angle, cell size chosen to divide its extent evenly -- see
        # `footprint_aligned_grid`.  Cell sky centers come back from its
        # inverse, since (ix, iy) no longer correspond to a simple RA/Dec
        # step from (r0, d0).
        ix, iy = assign_footprint_cells(ra_deg, dec_deg, footprint_grid)
        _cell_ra0, _cell_dec0 = _footprint_cell_center_radec(ix, iy, footprint_grid)
    else:
        dec_mid = float(np.median(dec_deg))
        cell_deg_dec = cell_arcsec / 3600.0
        cell_deg_ra = cell_arcsec / 3600.0 / max(np.cos(np.radians(dec_mid)), 1e-6)
        r0, d0 = float(ra_deg.min()), float(dec_deg.min())
        ix = np.floor((ra_deg - r0) / cell_deg_ra).astype(int)
        iy = np.floor((dec_deg - d0) / cell_deg_dec).astype(int)
        _cell_ra0 = _cell_dec0 = None

    # Predicted-reference-sigma cut/weight (issue #965 item 1).  `None` keeps
    # every downstream array/branch byte-identical to the pre-#965 code path --
    # `keep` is all-True and `pair_sigma` stays `None`, so the per-cell
    # statistic below takes the plain-median branch exactly as before.
    if sigma_b_mas is None:
        pair_sigma = None
        over_cap = np.zeros(len(ib_n), dtype=bool)
        cap_used = None
    else:
        pair_sigma = np.asarray(sigma_b_mas, dtype=float)[ib_n]
        cap_used = float(DEFAULT_SIGMA_CAP_MAS if sigma_cap_mas is None
                        else sigma_cap_mas)
        # A pair with UNKNOWN sigma is never cut on that basis alone -- only a
        # MEASURED sigma over the cap removes it (see the parameter docstring).
        over_cap = np.isfinite(pair_sigma) & (pair_sigma > cap_used)
    keep = ~over_cap
    n_sigma_cut = int(over_cap.sum())
    n_sigma_unknown = int((~np.isfinite(pair_sigma)).sum()) if pair_sigma is not None else 0

    cells = []
    for (cx, cy) in sorted(set(zip(ix.tolist(), iy.tolist()))):
        sel_all = (ix == cx) & (iy == cy)
        sel = sel_all & keep
        n = int(sel.sum())
        n_cut_cell = int((sel_all & over_cap).sum())
        if n < min_stars:
            continue
        if pair_sigma is None:
            cdra = float(np.median(dra[sel]))
            cddec = float(np.median(ddec[sel]))
        else:
            w = weights_with_unknown_fallback(pair_sigma[sel])
            cdra = weighted_median(dra[sel], w)
            cddec = weighted_median(ddec[sel], w)
        mad_scale = 1.4826 / np.sqrt(n)
        dra_sem = float(np.median(np.abs(dra[sel] - cdra)) * mad_scale)
        ddec_sem = float(np.median(np.abs(ddec[sel] - cddec)) * mad_scale)
        off = float(np.hypot(cdra, cddec))
        sem = float(np.hypot(dra_sem, ddec_sem))
        significant = bool(sem > 0 and off > nsigma * sem)
        if _cell_ra0 is not None:
            cell_ra0, cell_dec0 = float(_cell_ra0[sel_all][0]), float(_cell_dec0[sel_all][0])
        else:
            cell_ra0 = r0 + (cx + 0.5) * cell_deg_ra
            cell_dec0 = d0 + (cy + 0.5) * cell_deg_dec
        cells.append(dict(
            ra0=cell_ra0, dec0=cell_dec0,
            ix=int(cx), iy=int(cy), n=n, dra_mas=cdra, ddec_mas=cddec,
            dra_sem=dra_sem, ddec_sem=ddec_sem, off_mas=off,
            significant=significant, flagged=bool(off > tol_mas and significant),
            n_cut=n_cut_cell))
    flagged = [c for c in cells if c["flagged"]]
    sig = [c for c in cells if c["significant"]]
    out = dict(cells=cells, n_cells=len(cells), n_measured=len(cells),
               n_pairs=int(keep.sum()), n_flagged=len(flagged),
               sigma_cap_mas=cap_used, n_sigma_cut=n_sigma_cut,
               n_sigma_unknown=n_sigma_unknown,
               reason=(None if cells else
                       f"every cell held fewer than min_stars={min_stars} "
                       f"of the {len(ia_n)} unambiguous pair(s)"),
               worst_off_mas=max((c["off_mas"] for c in cells), default=float("nan")),
               worst_sig_off_mas=max((c["off_mas"] for c in sig), default=float("nan")),
               clean=bool(cells) and not flagged, footprint_grid=footprint_grid)
    if return_pairs:
        # `resid_mas` is the pair separation AFTER the verified global tie is
        # removed -- the distance from where this star should be, not from
        # where the frame happens to sit.
        #
        # Filtered by `keep` (issue #965 follow-up, "hidden seam"): a caller
        # such as `same_star_region_map`'s coverage arm counts matched pairs
        # PER CELL against the source catalog to decide whether a cell is
        # "covered".  If this returned the pre-sigma-cut pair set, a cell the
        # cut empties below `min_stars` (and which therefore silently drops
        # out of `cells` above) would still show its full PRE-cut pair count
        # here and read as fully covered -- the cell does not get flagged, it
        # just vanishes from the verdict, and the field can read `clean=True`
        # with a real seam hiding inside the emptied cell.  `keep` is
        # all-True when `sigma_b_mas=None`, so this is a no-op for every
        # caller that does not pass a sigma cut.
        out["pairs"] = dict(ia=ia_n[keep], ib=ib_n[keep], ix=ix[keep], iy=iy[keep],
                            resid_mas=np.hypot(dra, ddec)[keep])
    return out


#: Cell size (arcsec) of the same-star REGION map that gates a dense reference
#: tie.  Large enough that a cell holds tens of matched pairs in a GC field
#: (cloudef: 26 cells x 40-192 pairs), small enough to localise a mosaic seam.
DEFAULT_REGION_CELL_ARCSEC = 45.0
#: Matched pairs a region cell needs before its residual is a measurement.
DEFAULT_REGION_MIN_STARS = 40
#: Region cells the map needs before it can gate anything at all.
DEFAULT_REGION_MIN_CELLS = 4
#: A region cell is UNCOVERED when it holds this fraction or less of the pairs
#: the field's own match rate predicts for its source count.  A region that has
#: been DISPLACED past the match radius keeps its sources and loses its pairs,
#: which is the one seam class a matched-pair statistic cannot see in its
#: residuals -- so it is caught here instead, in the coverage.
REGION_COVERAGE_FRACTION = 0.3
#: Pair separation (mas, after the verified global tie is removed) inside which
#: a matched pair counts as TIGHT.  Coverage counted over ALL pairs inside the
#: 0.3" match radius does NOT see a displaced region against a GC-density
#: reference: at ~7 reference stars per arcsec^2 a displaced source finds a
#: DIFFERENT star to pair with (~2 candidates inside the match radius), so the
#: region keeps most of the field's pair rate and the coverage bar never fires
#: (measured on cloudef F210M with a 20" quadrant injected: 0.55 of expected,
#: over the 0.3 bar -- #667 review).  Those replacement pairs are CHANCE
#: matches and sit where chance puts them; the field's own stars sit within the
#: reference's per-star scatter (~40 mas for VIRAC2).  Counting only tight
#: pairs separates the two: the same injected region keeps 7% of the field's
#: tight-pair rate against 86% of its all-pair rate.
REGION_TIGHT_PAIR_MAS = 50.0
#: The coverage prediction is the LOWER of the source-count prediction and the
#: reference-count prediction (issue #1191).  Pairs are bounded by the
#: reference catalog, not by the JWST catalog: ``local_residual_map`` keeps a
#: pair only when its reference partner is unique, so a cell holding far more
#: JWST sources per reference star than the field at large (the Sgr A* nuclear
#: cluster, where tight pairs per JWST source fall by about an order of
#: magnitude) cannot reach the field's pairs per JWST source however well it
#: is registered.  The bound can leave such a cell too thin to test at all.
#: When the cells it rescued from "uncovered" that way exceed this fraction of
#: the source cells, the map reports ``clean=False`` ("reference too sparse to
#: test coverage") instead of passing a field whose displacement test was
#: given up over a large part of its area.
REGION_REFERENCE_UNTESTABLE_FRACTION = 0.15

#: Region-map RESIDUAL tolerance (issue #965 item 3).  A FIXED 15 mas over-flags
#: the gc-treasury tiles: VIRAC2 per-star scatter (~40 mas) plus 12.7 yr of
#: proper-motion propagation gives every 45" cell a median residual of 9-16 mas
#: and a 90th percentile of 16-38 mas even with a perfectly registered JWST
#: frame (o075/o077/o080/o084/o087, #965) -- so a fixed 15 mas bar flags normal
#: reference noise, not a defect.  ``tol_mas=None`` (the default) instead reads
#: the tolerance off the TILE'S OWN cell-to-cell spread: ``max(tol_floor_mas,
#: tol_k * mad)``, where ``mad`` is the robust (MAD, scaled by 1.4826) spread of
#: that tile's ``resid_off_mas`` (bulk already removed).  A robust spread stays
#: representative even with 1-2 flagged cells in it (MAD has a 50% breakdown
#: point), so a genuine seam does not inflate its own detection threshold away
#: -- checked against the region JSON dumps of #965 (1-2 outlier cells per
#: tile) and a synthetic brick-1182-style ~90 mas strip (up to 40% of a tile's
#: cells) in ``test_same_star_region_map.py``.
#:
#: k=3 (matching the existing ``nsigma``) and floor=30 mas were picked by
#: replaying every measurable ``per_tile_same_star`` cell set in the live
#: ``checkpoint_m2_*.json`` history (127 tile/filter/visit records, 2026-09-25):
#: of the 115 that fail the fixed 15 mas rule, floor=30/k=3 clears 102 by the
#: residual tolerance alone, the item-2 bulk-sigma/flagged-fraction demotion
#: below accounts for another 11, and the 2 that remain either sit at
#: same-star bulk sigma 2.13 mas (just over the item-2 sigma bar) or carry a
#: genuine uncovered cell (the coverage arm, untouched by this tolerance,
#: correctly keeps blocking).  No record that passed the fixed 15 mas rule
#: newly fails a higher tolerance, since raising ``tol_mas`` can only clear
#: flags, never add them.  30 mas also matches the issue's own "~30-40 mas"
#: suggestion and stays well under a brick-1182-class ~90 mas seam.
REGION_TOL_K = 3.0
REGION_TOL_FLOOR_MAS = 30.0

#: Minimum distinct positions needed to fit a footprint-aligned grid (issue
#: #989).  A convex hull built from a handful of points hallucinates whatever
#: rotation minimizes ITS OWN tiny bounding box, not the mosaic's -- below this
#: the aligned grid is refused (``footprint_aligned_grid`` returns
#: ``ok=False``) and the caller falls back to the plain RA/Dec-axis grid.  20
#: is comfortably above ``DEFAULT_REGION_MIN_STARS`` (40 matched PAIRS is
#: already a bare minimum for one region cell; a rotation fit from the same
#: order of SOURCES, which the aligned grid is built from, needs no more).
REGION_FOOTPRINT_ALIGN_MIN_POINTS = 20

#: A region cell whose matched-pair count falls below this fraction of the
#: tile's own MEDIAN cell count is recorded as ``low_coverage`` (issue #989).
#: This is now purely INFORMATIONAL -- it does not relax the flag/tol/nsigma
#: test for that cell, and a low-coverage cell that reads large still blocks
#: exactly like any other.  It exists so a cell the footprint-aligned grid
#: still leaves thin (a genuinely partial corner of an irregular mosaic, e.g.
#: the chamfered corners measured on gc-treasury o084 -- see
#: ``footprint_aligned_grid``) is named in the record rather than passing
#: silently as an ordinary cell.  0.3 is the break measured across the fleet's
#: pre-fix sliver cells (o084 46/236 = 0.19, o100 next lowest surviving
#: sliver, both a full order below the interior cells' 0.7-1.3), replayed
#: against every measurable ``per_tile_same_star`` cell in the live
#: ``checkpoint_m2_*.json`` history (2026-09-27): no interior cell in that
#: history falls below 0.3, so the bar does not fire on ordinary tile-to-tile
#: cell-count scatter.
REGION_LOW_COVERAGE_FRACTION = 0.3


def _tangent_plane_xy(ra_deg, dec_deg, ra0_deg, dec0_deg):
    """Flat-sky (arcsec) offsets from (ra0, dec0).  Valid over one mosaic's
    footprint (a few arcmin) -- the same small-angle approximation
    ``local_residual_map`` already uses for its own ``dra``/``ddec``."""
    cosd0 = max(np.cos(np.radians(dec0_deg)), 1e-6)
    x = (np.asarray(ra_deg, dtype=float) - ra0_deg) * cosd0 * 3600.0
    y = (np.asarray(dec_deg, dtype=float) - dec0_deg) * 3600.0
    return x, y


def _rotate_xy(x, y, pa_deg):
    """Rotate (x, y) arcsec offsets by ``-pa_deg`` into the (u, v) frame
    aligned with a footprint whose minimum-bounding-rectangle angle is
    ``pa_deg``."""
    theta = np.radians(-pa_deg)
    c, s = np.cos(theta), np.sin(theta)
    return x * c - y * s, x * s + y * c


def _inverse_rotate_uv(u, v, pa_deg):
    """Inverse of :func:`_rotate_xy` -- (u, v) back to (x, y)."""
    theta = np.radians(-pa_deg)
    c, s = np.cos(theta), np.sin(theta)
    return u * c + v * s, -u * s + v * c


def _min_area_rotation_deg(x, y, max_hull_points=20000, seed=1182):
    """Rotating-calipers minimum-area-bounding-rectangle angle (deg, mod 90)
    for a 2D point cloud (arcsec).

    A NIRCam mosaic footprint is a rotated rectangle (or a union of dithered
    ones), so the angle that minimizes the AXIS-ALIGNED bounding box of its
    own star positions recovers the mosaic's own roll angle straight from data
    the checkpoint already has (the matched-pair/source SkyCoord list) --
    no WCS, S_REGION, or header lookup needed, and per ASTROMETRY RULE #2
    this never builds an `astropy.wcs.WCS`.  Standard algorithm: the minimum-
    area bounding rectangle of a point set always has one side flush with a
    convex-hull edge, so it suffices to test the (up to) H angles the hull's
    own edges define and keep the one with the smallest rotated bounding-box
    area.

    Returns 0.0 (unrotated) when the cloud is degenerate for a hull (fewer
    than 3 points, all collinear, or a coincident/near-zero-area hull) --
    the caller must gate on ``footprint_aligned_grid``'s own ``ok``/
    ``n_points`` check, not treat 0.0 coming back here as a confirmed axis
    alignment.
    """
    pts = np.column_stack([np.asarray(x, dtype=float), np.asarray(y, dtype=float)])
    if len(pts) > max_hull_points:
        # Deterministic uniform subsample: the CONVEX HULL is a property of
        # the outer envelope, so a subsample that still reaches every corner
        # traces the same boundary -- the same reasoning ``_cap_stars`` uses
        # for the offset histogram, applied to a shape instead of a density.
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(len(pts), max_hull_points, replace=False))
        pts = pts[idx]
    try:
        hull = ConvexHull(pts)
    except QhullError:
        return 0.0
    hv = pts[hull.vertices]
    n = len(hv)
    if n < 3:
        return 0.0
    best_area, best_angle = np.inf, 0.0
    for i in range(n):
        edge = hv[(i + 1) % n] - hv[i]
        if edge[0] == 0.0 and edge[1] == 0.0:
            continue
        angle = np.degrees(np.arctan2(edge[1], edge[0]))
        rx, ry = _rotate_xy(hv[:, 0], hv[:, 1], angle)
        area = (rx.max() - rx.min()) * (ry.max() - ry.min())
        if area < best_area:
            best_area, best_angle = area, angle % 90.0
    return float(best_angle)


def footprint_aligned_grid(coords, cell_arcsec, min_points=REGION_FOOTPRINT_ALIGN_MIN_POINTS):
    """Rotated, EVENLY-DIVIDING region-map grid geometry for ``coords``' own
    footprint (issue #989).

    ``local_residual_map``'s plain grid anchors on the matched pairs' RA/Dec
    bounding box and steps by a FIXED ``cell_arcsec`` -- so unless the
    footprint's extent happens to be an exact multiple of the cell size, the
    last row/column is whatever is left over, not a full cell.  A NIRCam
    mosaic is a rotated rectangle (roll angle rarely a multiple of 90 deg)
    whose RA/Dec-axis extent is essentially never an exact multiple of 45":
    gc-treasury o084 F212N measures 145.3" x 356.1" against a 45" cell (3.23 x
    7.91 cells), so the last column is a ~10" sliver.  That sliver still
    collects whatever stars the rotated footprint's corner puts inside it --
    46 matched pairs against a tile median of 236 -- and 46 heavy-tailed
    pairs read as a false 57 mas "seam" that blocked the tile's reference tie
    (issue #989).

    The fix bins in a frame ROTATED to the footprint's own minimum-bounding-
    rectangle angle (:func:`_min_area_rotation_deg`, straight from the star
    positions) and picks a cell size PER AXIS that divides the footprint's
    extent EVENLY (``round(extent / cell_arcsec)`` cells, each exactly
    ``extent / n`` across) -- eliminating the remainder sliver for any
    rotation, including a field that turns out to already be axis-aligned
    (the fitted angle then comes out near a multiple of 90 deg and the grid
    is the old one, up to the even-division rounding).

    Parameters
    ----------
    coords : SkyCoord
        The footprint to fit -- pass the FULL source/consensus catalog (not
        just the matched pairs), so the fitted rectangle describes the
        mosaic's own boundary rather than wherever pairs happened to match.
    cell_arcsec : float
        Target cell size (arcsec); the actual per-axis size returned divides
        the fitted extent evenly and is only ever adjusted to make that
        exact -- never enough to change the cell count.

    Returns
    -------
    dict
        ``dict(ok, ra0, dec0, pa_deg, u_min, v_min, cell_u_arcsec,
        cell_v_arcsec, n_u, n_v, n_points, reason)``.  ``ok`` is False (with
        ``reason``) when fewer than ``min_points`` distinct positions were
        given; the caller must then fall back to the plain axis-aligned grid
        rather than trust a rotation fit from too few points.
    """
    ra = np.asarray(coords.ra.deg, dtype=float)
    dec = np.asarray(coords.dec.deg, dtype=float)
    n_points = int(len(ra))
    if n_points < min_points:
        return dict(ok=False, n_points=n_points, ra0=None, dec0=None,
                    pa_deg=None, u_min=None, v_min=None,
                    cell_u_arcsec=None, cell_v_arcsec=None, n_u=None, n_v=None,
                    reason=f"only {n_points} position(s) (< {min_points}) -- "
                           f"too few to fit a footprint rotation")
    ra0, dec0 = float(np.median(ra)), float(np.median(dec))
    x, y = _tangent_plane_xy(ra, dec, ra0, dec0)
    pa_deg = _min_area_rotation_deg(x, y)
    u, v = _rotate_xy(x, y, pa_deg)
    u_min, u_max = float(u.min()), float(u.max())
    v_min, v_max = float(v.min()), float(v.max())
    extent_u = max(u_max - u_min, 1e-6)
    extent_v = max(v_max - v_min, 1e-6)
    n_u = max(int(round(extent_u / cell_arcsec)), 1)
    n_v = max(int(round(extent_v / cell_arcsec)), 1)
    return dict(ok=True, ra0=ra0, dec0=dec0, pa_deg=pa_deg,
               u_min=u_min, v_min=v_min,
               cell_u_arcsec=extent_u / n_u, cell_v_arcsec=extent_v / n_v,
               n_u=n_u, n_v=n_v, n_points=n_points, reason=None)


def assign_footprint_cells(ra_deg, dec_deg, grid, clip=True):
    """``(ix, iy)`` of each (ra, dec) (deg) inside a :func:`footprint_aligned_grid`
    grid, clipped to its bounds -- a position measured slightly outside the
    footprint used to FIT the grid (e.g. a matched pair whose reference-
    catalog partner sits marginally beyond it) still lands in the nearest
    edge cell rather than getting a negative/overflow index.

    ``clip=False`` returns the raw indices instead, so a caller counting a
    catalog that extends well past the footprint (a reference catalog) can
    drop the out-of-bounds positions rather than pile them into the edge
    cells."""
    x, y = _tangent_plane_xy(ra_deg, dec_deg, grid["ra0"], grid["dec0"])
    u, v = _rotate_xy(x, y, grid["pa_deg"])
    ix = np.floor((u - grid["u_min"]) / grid["cell_u_arcsec"]).astype(int)
    iy = np.floor((v - grid["v_min"]) / grid["cell_v_arcsec"]).astype(int)
    if clip:
        ix = np.clip(ix, 0, grid["n_u"] - 1)
        iy = np.clip(iy, 0, grid["n_v"] - 1)
    return ix, iy


def _footprint_cell_center_radec(ix, iy, grid):
    """Sky (ra, dec) deg of a footprint-grid cell's center -- the inverse of
    :func:`assign_footprint_cells`, for cell dicts that report a sky
    position."""
    u = grid["u_min"] + (np.asarray(ix, dtype=float) + 0.5) * grid["cell_u_arcsec"]
    v = grid["v_min"] + (np.asarray(iy, dtype=float) + 0.5) * grid["cell_v_arcsec"]
    x, y = _inverse_rotate_uv(u, v, grid["pa_deg"])
    cosd0 = max(np.cos(np.radians(grid["dec0"])), 1e-6)
    ra = grid["ra0"] + x / cosd0 / 3600.0
    dec = grid["dec0"] + y / 3600.0
    return ra, dec


def _cell_counts(ix, iy):
    """``{(ix, iy): count}`` for a pair of integer cell-index arrays."""
    out = {}
    for kx, ky in zip(np.asarray(ix).tolist(), np.asarray(iy).tolist()):
        key = (int(kx), int(ky))
        out[key] = out.get(key, 0) + 1
    return out


def _connected_cells(entries):
    """4-neighbour connected components of a list of ``dict(ix=, iy=, ...)``."""
    remaining = {(e["ix"], e["iy"]): e for e in entries}
    comps = []
    while remaining:
        stack = [next(iter(remaining))]
        comp = []
        while stack:
            key = stack.pop()
            entry = remaining.pop(key, None)
            if entry is None:
                continue
            comp.append(entry)
            kx, ky = key
            for nb in ((kx + 1, ky), (kx - 1, ky), (kx, ky + 1), (kx, ky - 1)):
                if nb in remaining:
                    stack.append(nb)
        comps.append(sorted(comp, key=lambda e: (e["ix"], e["iy"])))
    return comps


def _region_coverage_buckets(keys, n_src, got_by_cell, rate, min_stars,
                             coverage_fraction, by, n_ref_by_cell=None,
                             rate_ref=None, measured=None):
    """Split source cells into UNCOVERED / STARVED / TESTABLE / DROPPED for one
    pair count.

    ``rate`` is the field's OWN pairs-per-source for the statistic named by
    ``by``, so the test is always relative to what this field/reference pair
    actually achieves -- a genuinely sparse footprint edge thins its sources and
    its pairs together and stays covered.

    ``n_ref_by_cell`` / ``rate_ref`` (issue #1191): reference-catalog stars per
    cell and the field's own pairs per reference star.  When both are given the
    prediction is ``min(n_src * rate, n_ref * rate_ref)``.  A cell whose JWST
    density far exceeds the field's (the Sgr A* nuclear cluster) is capped by
    the reference count rather than the source count, because a pair needs a
    reference partner.  The minimum only LOWERS the prediction, so a cell that
    is covered without it stays covered.  ``None`` (default) reproduces the
    source-only prediction exactly.

    A cell whose source count predicts fewer than ``min_stars`` pairs cannot be
    judged on its own; it is returned as STARVED when it also lost the pairs it
    did predict, so the caller can test a contiguous GROUP of such cells against
    the same bar (a 20" displacement never fills a 45" cell -- #667 review).

    ``measured`` (issue #965, round-3 review): the ``(ix, iy)`` keys of the
    cells ``local_residual_map`` actually turned into a residual measurement.
    It adds the fourth bucket, DROPPED: a cell whose prediction clears
    ``min_stars`` (``expected >= min_stars``) and that is not "lost"
    (``got > coverage_fraction * expected``, so most of the predicted pairs are
    there) but that is NOT in ``measured``.  The pairs behind ``got_by_cell``
    must be the ones ``local_residual_map`` counted when it chose its cells
    (the kept, post-sigma-cut ALL-pairs set), because a cell is measured
    exactly when it holds ``>= min_stars`` of them: such a cell then has
    ``got < min_stars``.  Before this bucket it fell through every list here --
    not uncovered (not lost), not starved/untestable (its prediction was never
    below ``min_stars``) -- and, being unmeasured, it was in no verdict at all,
    so a map holding it could read ``clean=True`` with the cell simply absent.
    The ``sigma_b_mas`` cut makes it easy to reach: removing a third of a
    cell's pairs moves it from "comfortably above ``min_stars``" to "just
    below" while ``coverage_fraction * expected`` stays easily cleared.  With
    ``measured=None`` (default) the bucket is empty, so a caller that does not
    know which cells were measured gets exactly the pre-round-3 classification.
    The TIGHT-pairs count must not be used here: it is always a subset of the
    all-pairs count, so ``got_tight < min_stars`` does not mean the cell was
    unmeasured.

    Returns ``(uncovered, starved, untestable, dropped)``;
    :func:`_region_coverage_scan` is the three-list view of the same call.
    """
    bounded = n_ref_by_cell is not None and rate_ref is not None
    track_dropped = measured is not None
    measured = frozenset((int(kx), int(ky)) for kx, ky in (measured or ()))
    uncovered, starved, untestable, dropped = [], [], [], []
    for (kx, ky), n_a in zip(keys, n_src):
        expected_src = float(n_a) * rate
        expected = expected_src
        got = int(got_by_cell.get((int(kx), int(ky)), 0))
        entry = dict(ix=int(kx), iy=int(ky), n_sources=int(n_a), n_pairs=got,
                     by=by)
        if bounded:
            n_ref = int(n_ref_by_cell.get((int(kx), int(ky)), 0))
            expected_ref = float(n_ref) * rate_ref
            expected = min(expected_src, expected_ref)
            entry.update(n_ref=n_ref, expected_pairs_src=expected_src,
                         expected_pairs_ref=expected_ref,
                         ref_bound_applied=bool(expected_ref < expected_src))
        entry["expected_pairs"] = expected
        lost = got <= coverage_fraction * expected
        if expected < min_stars:
            (starved if lost else untestable).append(entry)
        elif lost:
            uncovered.append(entry)
        elif track_dropped and (int(kx), int(ky)) not in measured:
            dropped.append(entry)
    return uncovered, starved, untestable, dropped


def _region_coverage_scan(keys, n_src, got_by_cell, rate, min_stars,
                          coverage_fraction, by, n_ref_by_cell=None,
                          rate_ref=None):
    """``(uncovered, starved, untestable)`` view of
    :func:`_region_coverage_buckets` (no ``measured`` set, so no DROPPED
    bucket) -- the shape every caller written before the round-3 review
    unpacks.  See that function for what each list means.
    """
    uncovered, starved, untestable, _dropped = _region_coverage_buckets(
        keys, n_src, got_by_cell, rate, min_stars, coverage_fraction, by,
        n_ref_by_cell=n_ref_by_cell, rate_ref=rate_ref)
    return uncovered, starved, untestable


def same_star_region_map(a, b, global_result, cell_arcsec=DEFAULT_REGION_CELL_ARCSEC,
                         min_stars=DEFAULT_REGION_MIN_STARS,
                         min_cells=DEFAULT_REGION_MIN_CELLS,
                         match_radius=0.3 * u.arcsec, tol_mas=None, nsigma=3.0,
                         tol_k=REGION_TOL_K, tol_floor_mas=REGION_TOL_FLOOR_MAS,
                         coverage_fraction=REGION_COVERAGE_FRACTION,
                         tight_pair_mas=REGION_TIGHT_PAIR_MAS, context="",
                         sigma_b_mas=None, sigma_cap_mas=None,
                         align_to_footprint=True,
                         low_coverage_fraction=REGION_LOW_COVERAGE_FRACTION,
                         ref_bound_coverage=True,
                         ref_untestable_fraction=REGION_REFERENCE_UNTESTABLE_FRACTION):
    """Per-REGION seam map from SAME-STAR matched pairs, bulk removed.

    ``ref_bound_coverage`` (issue #1191): ``True`` by default -- the coverage
    prediction for a cell is the LOWER of ``n_sources * pairs-per-source`` and
    ``n_reference * pairs-per-reference-star`` (see
    :func:`_region_coverage_scan`), with the reference stars counted inside the
    footprint grid.  Pairs are bounded by the reference count, so a cell where
    JWST resolves far more stars per reference star than the field at large
    (Sgr A*'s nuclear cluster) is no longer predicted a pair count it cannot
    reach.  The bound only lowers a prediction, so no cell that is covered
    without it becomes uncovered; a cell the bound makes too thin to test on
    the tight arm is named in ``ref_bound_untestable_cells``, and when the
    cells it rescued that way exceed ``ref_untestable_fraction`` of the source cells
    (``n_ref_bound_untestable``), the map is ``clean=False`` ("reference too sparse
    to test coverage", ``ref_too_sparse=True``).  ``False``
    reproduces the source-only prediction exactly.

    ``sigma_b_mas`` / ``sigma_cap_mas`` (issue #965 item 1): per-star predicted
    reference sigma for ``b``, aligned index-for-index with ``b``, and the cap
    (mas) above which a pair is cut before its cell is formed.  Passed straight
    through to :func:`local_residual_map`; see its docstring for the cut/weight
    rule.  ``None`` (default) reproduces the pre-#965 behaviour exactly.

    ``align_to_footprint`` (issue #989): ``True`` by default -- bin on
    :func:`footprint_aligned_grid` fitted to ``a`` instead of the plain
    RA/Dec-axis grid.  A NIRCam mosaic's extent is essentially never an exact
    multiple of ``cell_arcsec``, so the plain grid's edge row/column is
    whatever remainder is left over, not a full cell; gc-treasury o084 F212N
    measured a ~10" remainder column that still collected 46 matched pairs
    (against a tile median of 236) and read a false 57 mas "seam" from that
    small, heavy-tailed sample -- the tell (every low-count sliver cell in the
    fleet fell in the SAME edge column, ix at its max) is a binning artifact,
    not a spatial one.  The aligned grid rotates to the footprint's own angle
    and sizes each axis to divide its extent evenly, so there is no remainder
    left to collect a spurious sliver cell.  Falls back to the plain grid
    (with ``footprint_grid['ok']=False`` recorded) when ``a`` has too few
    positions to fit a rotation; pass ``False`` to force the plain grid (kept
    for tests exercising the pre-#989 geometry directly).
    ``low_coverage_fraction`` : a region cell whose matched-pair count falls
    below this fraction of the tile's own MEDIAN cell count is recorded (per
    cell: ``low_coverage``, ``coverage_frac``; at top level:
    ``n_low_coverage``, ``low_coverage_cells``) -- PURELY INFORMATIONALLY.  It
    does not relax the flag/tol/nsigma test for that cell: a low-coverage
    cell that still reads large keeps blocking exactly like any other cell.
    This should be rare once the grid is aligned; when it still fires (a
    genuinely partial corner of an irregular footprint) the record names it
    rather than passing it off as an ordinary cell.  See
    ``REGION_LOW_COVERAGE_FRACTION``.

    The spatial check ``measure_offset_grid`` is meant to be, measured with the
    estimator CLAUDE.md prescribes for a DENSE reference.  A per-tile histogram
    decides each cell by the height of one bin over the tallest noise bin, and
    over a tile that holds ~100 matched stars whose reference positions scatter
    by ~40 mas that margin is a handful of counts.  Measured on cloudef F210M
    vs VIRAC2 at the production nx=ny=6 (issue #610), 3" window, 20 mas bins:
    the bin holding the true tie holds 0-5 pairs out of the 13k-300k in the
    window, and another bin beats it in 22 of the 36 cells (margin -4 to +4
    counts).  In 32 of the 36 the winner is still within 31 mas -- right by
    luck -- and in FOUR the cell reports the densest noise bin in its search
    window, 0.93" to 5.95", as a measured offset.  The same field's same-star
    cells read 0.3-21 mas with a median 3-sigma of 23 mas.

    Two independent things are tested, because a matched-pair residual can only
    see a seam it can still pair across:

    * RESIDUAL -- each cell's median pair residual, with the map's own median
      removed (the bulk is the tie's job, not the map's), against ``tol_mas``
      AND ``nsigma`` times its standard error.  This catches a seam INSIDE the
      match radius: brick-1182 F200W's ~90 mas visit-001 strip is 3x the
      adaptive tolerance's FLOOR (30 mas, see ``tol_mas`` below) and, as of a
      live-fleet replay (2026-09-25), 3x every adaptive tolerance actually
      measured across 131 gc-treasury tile/filter records -- none of which
      exceeded the floor. The adaptive tolerance has no fixed ceiling of its
      own (``tol_k * cell_resid_mad`` can in principle grow with a tile's own
      spread), so this is an empirical bound over the fleet measured so far,
      not a mathematical guarantee; a single-cell size cap independent of this
      tolerance is enforced separately at the item-2 exemption (see
      ``REGION_SMALL_BULK_WORST_SIG_CAP_MAS`` in ``visit_consensus.py``, issue
      #968 review).
    * COVERAGE -- a cell that holds sources but almost none of the matched
      pairs its source count predicts.  A region displaced BEYOND the match
      radius (brick-1182 v001, ~20") keeps every source and loses its own
      stars' pairs, so it is invisible in the residuals and visible here.  The
      test is relative to the field's OWN match rate, so a genuinely sparse
      footprint edge is reported as unmeasured rather than as a seam.

      Counted THREE ways, because the plain "pairs inside the match radius per
      source" count misses the displaced region twice over (both measured, in
      the #667 review):

      - over TIGHT pairs (``tight_pair_mas``, default 50 mas).  Against a
        GC-density reference a displaced source does not lose its pair, it
        finds a DIFFERENT star: ~2 candidates sit inside a 0.3" radius at
        ~7 stars/arcsec^2, so the region keeps 0.55 of its expected pairs and
        clears a 0.3 bar.  Those replacements are chance matches spread over
        the whole radius, while real pairs sit inside the reference's ~40 mas
        per-star scatter, so the tight count reads 0.07 of expected where the
        all-pair count reads 0.86.
      - over ALL pairs inside the match radius, which is the count that fires
        against a SPARSE reference, where a displaced region finds nothing at
        all to pair with.
      - over contiguous GROUPS of cells too small to judge alone.  A 20"
        displacement never fills a 45" cell: every straddling cell keeps enough
        pairs from its undisplaced half to clear the bar, and the cells that
        are fully displaced predict fewer than ``min_stars`` pairs and are
        skipped.  A connected group of such starved cells is tested against the
        same two bars once their summed expectation reaches ``min_stars``.

      LIMIT, stated rather than implied: a displaced region whose cells cannot
      between them predict ``min_stars`` pairs is not separable from noise by a
      matched-pair statistic and is NOT caught here (a 2% corner of the cloudef
      footprint predicts ~24 pairs and stays clean).  ``n_skipped`` /
      ``skipped_expected_pairs`` report how much of the field got no coverage
      verdict, so "checked and fine" is distinguishable from "not checked".
      Whole-field displacement never reaches this map at all: ``global_result``
      must already be a verified small tie.

      ``n_skipped`` also counts a cell the pair count predicted PLENTY of
      pairs for (``expected >= min_stars``) and that is not "lost" by the
      ``coverage_fraction`` bar, but that still holds fewer than ``min_stars``
      matched pairs and so was never measured -- most often because
      ``sigma_b_mas`` cut enough of them.  Such a cell is in no other list
      (not ``cells``, not ``uncovered_cells``); before it was counted it
      vanished from the verdict, so a map that had silently lost it read
      ``clean=True`` exactly like one that had checked it.  It is counted in
      ``n_dropped_by_cut`` as well (a subset of ``n_skipped``) and named in
      ``dropped_by_cut_cells``.  It is an UNVERIFIED cell, not a displaced one,
      so like every other skipped cell it does not by itself make the map
      ``clean=False``; the reader of the record sees it in the counts.

    ``global_result`` is a ``measure_offset`` result and carries the same
    preconditions as :func:`local_residual_map` (ok, not swept, offset well
    inside the match radius) -- ``GlobalTieNotVerifiedError`` propagates, and a
    caller that cannot satisfy them has no business using a matched-pair
    statistic at all.

    Parameters
    ----------
    tol_mas : float or None
        RESIDUAL-arm tolerance (mas).  ``None`` (the default, issue #965 item
        3) sets it ADAPTIVELY from this tile's own cell-to-cell spread:
        ``max(tol_floor_mas, tol_k * mad)``, where ``mad`` is the 1.4826-scaled
        median absolute deviation of every measured cell's bulk-removed
        ``resid_off_mas`` (a fixed 15 mas over-flags VIRAC2's own ~9-16 mas
        median cell scatter; see ``REGION_TOL_K``/``REGION_TOL_FLOOR_MAS``).
        Pass an explicit float to keep the old fixed-tolerance behaviour (e.g.
        a test that wants a known threshold).  The value actually used is
        always reported back as ``tol_mas`` in the return dict, along with
        ``tol_source`` (``"adaptive"``/``"fixed"``) and the measured
        ``cell_resid_mad_mas``/``cell_resid_median_mas``.
    tol_k, tol_floor_mas : float
        The multiplier and floor used to build the adaptive tolerance (ignored
        when ``tol_mas`` is given explicitly).

    Returns
    -------
    dict
        ``dict(cells, n_cells, n_measured, n_flagged, n_uncovered,
        uncovered_cells, n_skipped, n_dropped_by_cut, dropped_by_cut_cells,
        skipped_expected_pairs, n_pairs,
        n_tight_pairs, coverage_rate_all, coverage_rate_tight,
        tight_pair_mas, worst_off_mas, worst_sig_off_mas, bulk_dra_mas,
        bulk_ddec_mas, measurable, clean, reason, tol_mas, tol_source, tol_k,
        tol_floor_mas, cell_resid_mad_mas, cell_resid_median_mas, sigma_cap_mas,
        n_sigma_cut, n_sigma_unknown, grid_aligned, grid_pa_deg,
        grid_cell_u_arcsec, grid_cell_v_arcsec, grid_n_u, grid_n_v,
        grid_fallback_reason, low_coverage_fraction, n_low_coverage,
        low_coverage_cells)``.  The three ``n_sigma_*`` fields (issue #965 item
        1) pass through from ``local_residual_map``: the cap actually used
        (``None`` when ``sigma_b_mas`` was not given), the total pairs it
        dropped, and the total kept pairs whose sigma was unknown -- so the
        checkpoint record can show how much of the map the cut touched.
        Each entry of ``uncovered_cells`` carries ``by`` (``"tight-pairs"`` /
        ``"all-pairs"``) and either ``ix``/``iy`` or, for a group, ``cells``.
        The reference-bound coverage fields (issue #1191) are
        ``n_ref_in_footprint``, ``coverage_rate_ref_all``,
        ``coverage_rate_ref_tight``, ``n_ref_bound_untestable``,
        ``ref_bound_untestable_cells``, ``ref_bound_untestable_fraction``,
        ``ref_too_sparse`` and ``ref_untestable_limit``; a single-cell entry
        also carries ``n_ref``, ``expected_pairs_src``, ``expected_pairs_ref``
        and ``ref_bound_applied``.
        ``measurable`` is False when fewer than ``min_cells`` cells could be
        measured -- the caller must then fall back rather than read ``clean``,
        which is False in that case for the same reason an unverifiable check
        never passes.  When not ``measurable``, ``tol_mas``/``cell_resid_*``
        are ``nan``: there were too few cells to measure a spread from.

        The ``grid_*`` fields (issue #989) describe the geometry
        ``align_to_footprint`` actually used: ``grid_aligned`` is False when it
        fell back to the plain axis-aligned grid (``grid_fallback_reason``
        names why -- e.g. too few points to fit a rotation), True when the PA
        (``grid_pa_deg``), even-division cell sizes (``grid_cell_u_arcsec``/
        ``grid_cell_v_arcsec``) and cell counts (``grid_n_u``/``grid_n_v``)
        below came from :func:`footprint_aligned_grid`.  ``low_coverage_cells``
        lists, per low-coverage cell (see ``low_coverage_fraction`` above),
        ``ix``/``iy``/``n``/``coverage_frac``/``resid_off_mas``/``flagged``;
        every cell in ``cells`` also carries its own ``coverage_frac`` and
        ``low_coverage`` bool.  This is recording only -- see the
        ``align_to_footprint`` docstring paragraph above for why it must never
        relax a gate.
    """
    lrm = local_residual_map(a, b, global_result, cell_arcsec=cell_arcsec,
                             match_radius=match_radius, min_stars=min_stars,
                             tol_mas=float("inf"), nsigma=nsigma,
                             context=f"{context} region map", return_pairs=True,
                             sigma_b_mas=sigma_b_mas, sigma_cap_mas=sigma_cap_mas,
                             align_to_footprint=align_to_footprint)
    footprint_grid = lrm.get("footprint_grid")
    grid_aligned = bool(footprint_grid is not None and footprint_grid.get("ok"))
    cells = list(lrm.get("cells") or [])
    pairs = lrm.get("pairs") or {}
    pair_sep_mas = np.asarray(pairs.get("resid_mas", []), dtype=float)
    tight_sel = pair_sep_mas <= float(tight_pair_mas)
    n_a_total = max(int(np.size(a)), 1)
    base = dict(n_pairs=int(lrm.get("n_pairs", 0)),
                n_tight_pairs=int(tight_sel.sum()),
                coverage_rate_all=float(len(pair_sep_mas)) / n_a_total,
                coverage_rate_tight=float(tight_sel.sum()) / n_a_total,
                tight_pair_mas=float(tight_pair_mas),
                # Reference-bound coverage prediction (issue #1191); filled in
                # below once the reference stars inside the footprint are
                # counted.  nan/0 when the map returns before that point.
                n_ref_in_footprint=0,
                coverage_rate_ref_all=float("nan"),
                coverage_rate_ref_tight=float("nan"),
                n_ref_bound_untestable=0, ref_bound_untestable_cells=[],
                ref_bound_untestable_fraction=0.0, ref_too_sparse=False,
                ref_untestable_limit=float(ref_untestable_fraction),
                bulk_dra_mas=float("nan"), bulk_ddec_mas=float("nan"),
                cell_arcsec=float(cell_arcsec), nsigma=float(nsigma),
                tol_k=float(tol_k), tol_floor_mas=float(tol_floor_mas),
                # Adaptive mode (tol_mas=None) cannot know the tolerance until
                # the cells' own spread is measured below; fixed mode already
                # knows it.  The `len(cells) < min_cells` branch returns before
                # that measurement runs, so adaptive stays nan there -- an
                # unmeasurable map reports no tolerance, matching `measurable`.
                tol_mas=(float(tol_mas) if tol_mas is not None else float("nan")),
                tol_source=("fixed" if tol_mas is not None else "adaptive"),
                cell_resid_mad_mas=float("nan"),
                cell_resid_median_mas=float("nan"),
                sigma_cap_mas=lrm.get("sigma_cap_mas"),
                n_sigma_cut=int(lrm.get("n_sigma_cut", 0)),
                n_sigma_unknown=int(lrm.get("n_sigma_unknown", 0)),
                # Grid geometry actually used (issue #989) -- recorded even
                # when the fallback fired, so a checkpoint reader can tell
                # "aligned and clean" from "fell back and clean" rather than
                # assuming every record used the same binning.
                grid_aligned=grid_aligned,
                grid_pa_deg=(footprint_grid or {}).get("pa_deg"),
                grid_cell_u_arcsec=(footprint_grid or {}).get("cell_u_arcsec"),
                grid_cell_v_arcsec=(footprint_grid or {}).get("cell_v_arcsec"),
                grid_n_u=(footprint_grid or {}).get("n_u"),
                grid_n_v=(footprint_grid or {}).get("n_v"),
                grid_fallback_reason=(None if grid_aligned or footprint_grid is None
                                     else footprint_grid.get("reason")),
                low_coverage_fraction=float(low_coverage_fraction),
                n_low_coverage=0, low_coverage_cells=[])
    if len(cells) < min_cells:
        return dict(cells=cells, n_cells=len(cells), n_measured=len(cells),
                    n_flagged=0, n_uncovered=0, uncovered_cells=[],
                    n_skipped=0, n_dropped_by_cut=0, dropped_by_cut_cells=[],
                    skipped_expected_pairs=0.0,
                    worst_off_mas=float("nan"), worst_sig_off_mas=float("nan"),
                    measurable=False, clean=False,
                    reason=(lrm.get("reason") or
                            f"only {len(cells)} region cell(s) of >= {min_stars} "
                            f"matched pairs (< {min_cells}) -- too little of the "
                            f"field is checked for a verdict to mean anything"),
                    **base)

    d = np.array([[c["dra_mas"], c["ddec_mas"]] for c in cells], dtype=float)
    # The bulk belongs to the tie; what this map tests is what VARIES across the
    # field.  Without removing it, the histogram's several-mas dense-reference
    # bias (which local_residual_map subtracted as the global offset) would show
    # up as the SAME offset in every cell and flag the whole map at once.
    bulk = np.median(d, axis=0)
    resid = d - bulk
    off_all = np.hypot(resid[:, 0], resid[:, 1])
    # ADAPTIVE tolerance (issue #965 item 3): read off THIS tile's own cell
    # spread rather than a fixed 15 mas that VIRAC2's own per-star scatter
    # (~40 mas, plus 12.7 yr of proper-motion propagation) already exceeds in a
    # normal 45" cell.  MAD is used because it stays representative with the
    # 1-2 outlier cells a real seam or a genuinely noisy tile contributes (its
    # breakdown point is 50% of the cells) -- so a seam does not inflate the
    # very threshold meant to catch it (see REGION_TOL_K/REGION_TOL_FLOOR_MAS
    # and test_same_star_region_map.py for the calibration against both the
    # live checkpoint history and a synthetic seam).
    cell_resid_median = float(np.median(off_all))
    cell_resid_mad = float(np.median(np.abs(off_all - cell_resid_median)) * 1.4826)
    if tol_mas is None:
        tol_used = float(max(tol_floor_mas, tol_k * cell_resid_mad))
        tol_source = "adaptive"
    else:
        tol_used = float(tol_mas)
        tol_source = "fixed"
    for c, (rdra, rddec), off in zip(cells, resid, off_all):
        sem = float(np.hypot(c["dra_sem"], c["ddec_sem"]))
        off = float(off)
        c["resid_dra_mas"] = float(rdra)
        c["resid_ddec_mas"] = float(rddec)
        c["resid_off_mas"] = off
        c["significant"] = bool(sem > 0 and off > nsigma * sem)
        c["flagged"] = bool(off > tol_used and c["significant"])

    # --- low-coverage recording (issue #989) -- INFORMATIONAL ONLY ------------
    # A cell whose matched-pair count `n` sits well below this tile's own
    # median is named here, but the flag/tol/nsigma test above is untouched --
    # a low-coverage cell that reads large still blocks exactly like any
    # other.  This should be rare now that the grid is footprint-aligned (see
    # `align_to_footprint`); when it still fires it is a genuinely thin part
    # of the footprint (an irregular mosaic corner), not a binning artifact,
    # and the record names it rather than passing it off as an ordinary cell
    # -- the #970 "cells must never silently drop out" hazard, one level up:
    # a cell can survive `min_stars` and still be too thin to trust the way an
    # interior cell can.
    cell_ns = [c["n"] for c in cells]
    median_cell_n = float(np.median(cell_ns)) if cell_ns else float("nan")
    low_coverage_cells = []
    for c in cells:
        frac = (float(c["n"]) / median_cell_n
                if median_cell_n and median_cell_n > 0 else float("nan"))
        c["coverage_frac"] = frac
        c["low_coverage"] = bool(np.isfinite(frac) and frac < low_coverage_fraction)
        if c["low_coverage"]:
            low_coverage_cells.append(dict(
                ix=c["ix"], iy=c["iy"], n=c["n"], coverage_frac=frac,
                resid_off_mas=c["resid_off_mas"], flagged=c["flagged"]))

    # --- coverage: sources present, matched pairs missing ---------------------
    a_ra = np.asarray(a.ra.deg, dtype=float)
    a_dec = np.asarray(a.dec.deg, dtype=float)
    if grid_aligned:
        # Reuse the SAME grid `local_residual_map` binned the pairs with --
        # authoritative, and simpler than reconstructing it (issue #989).
        a_ix, a_iy = assign_footprint_cells(a_ra, a_dec, footprint_grid)
    else:
        # Rebuild local_residual_map's own PLAIN cell grid (it anchors on the
        # minimum matched-pair position, which is why the origin is recovered
        # from a cell rather than recomputed from `a`), then count SOURCES per
        # cell.
        cell_deg_dec = cell_arcsec / 3600.0
        # Take the RA cell width from the cells THEMSELVES rather than
        # recomputing cos(dec): local_residual_map divides by the cos(dec) of
        # its matched pairs, and a grid built on a slightly different one
        # drifts out of register with the cells whose origin it is about to
        # reconstruct.
        cell_deg_ra = None
        for c in cells[1:]:
            if c["ix"] != cells[0]["ix"]:
                cell_deg_ra = ((float(c["ra0"]) - float(cells[0]["ra0"]))
                               / (c["ix"] - cells[0]["ix"]))
                break
        if not cell_deg_ra:      # one column only: nothing to measure it from
            dec_mid = float(np.median([c["dec0"] for c in cells]))
            cell_deg_ra = cell_arcsec / 3600.0 / max(np.cos(np.radians(dec_mid)), 1e-6)
        c0 = cells[0]
        r0 = float(c0["ra0"]) - (c0["ix"] + 0.5) * cell_deg_ra
        d0 = float(c0["dec0"]) - (c0["iy"] + 0.5) * cell_deg_dec
        a_ix = np.floor((a_ra - r0) / cell_deg_ra).astype(int)
        a_iy = np.floor((a_dec - d0) / cell_deg_dec).astype(int)
    keys, n_src = np.unique(np.column_stack([a_ix, a_iy]), axis=0,
                            return_counts=True)
    keys = [tuple(int(v) for v in k) for k in keys.tolist()]
    n_src = [int(v) for v in n_src.tolist()]
    # Reference stars per cell, on the grid the sources were binned with and
    # inside the sources' own footprint only.  `b` is the WHOLE reference
    # catalog, so stars outside the footprint must be dropped, not clipped into
    # the edge cells (assign_footprint_cells clips by default).
    n_ref_by_cell, n_ref_in = None, 0
    if ref_bound_coverage:
        b_ra = np.asarray(b.ra.deg, dtype=float)
        b_dec = np.asarray(b.dec.deg, dtype=float)
        if grid_aligned:
            b_ix, b_iy = assign_footprint_cells(b_ra, b_dec, footprint_grid,
                                                clip=False)
            inside = ((b_ix >= 0) & (b_ix < footprint_grid["n_u"])
                      & (b_iy >= 0) & (b_iy < footprint_grid["n_v"]))
        else:
            b_ix = np.floor((b_ra - r0) / cell_deg_ra).astype(int)
            b_iy = np.floor((b_dec - d0) / cell_deg_dec).astype(int)
            inside = ((b_ix >= a_ix.min()) & (b_ix <= a_ix.max())
                      & (b_iy >= a_iy.min()) & (b_iy <= a_iy.max()))
        n_ref_in = int(inside.sum())
        if n_ref_in > 0:
            n_ref_by_cell = _cell_counts(b_ix[inside], b_iy[inside])
    # Pairs are counted from the pair arrays rather than from `cells`, so a cell
    # holding 39 pairs against 45 expected reads as covered.  Reading `cells`
    # gave it got=0 (it never became a cell) and called it uncovered -- the
    # unmeasured/displaced conflation this map exists to remove, arriving from
    # the other side.
    p_ix = np.asarray(pairs.get("ix", []), dtype=int)
    p_iy = np.asarray(pairs.get("iy", []), dtype=int)
    got_all = _cell_counts(p_ix, p_iy)
    got_tight = _cell_counts(p_ix[tight_sel], p_iy[tight_sel])
    rate_all = base["coverage_rate_all"]
    rate_tight = base["coverage_rate_tight"]
    rate_ref_all = rate_ref_tight = None
    if n_ref_by_cell is not None:
        rate_ref_all = float(len(pair_sep_mas)) / n_ref_in
        rate_ref_tight = float(tight_sel.sum()) / n_ref_in

    # TIGHT first: it is the arm that sees a displaced region against a DENSE
    # reference, where the region keeps chance-matched pairs at nearly the
    # field's own rate.  ALL-pairs second: it is the arm that fires against a
    # SPARSE reference, where the region keeps nothing.  A cell that neither
    # arm can predict `min_stars` pairs for got no verdict at all and is
    # reported in `n_skipped`.
    unc_tight, starved_tight, untestable_tight = _region_coverage_scan(
        keys, n_src, got_tight, rate_tight, min_stars, coverage_fraction,
        "tight-pairs", n_ref_by_cell=n_ref_by_cell, rate_ref=rate_ref_tight)
    # Only the ALL-pairs arm looks for DROPPED cells: a cell is measured exactly
    # when it holds `min_stars` ALL-pairs, so that is the count whose shortfall
    # means "never measured" (a tight count below `min_stars` says nothing of
    # the kind).  And any cell the tight arm could call dropped has an
    # all-pairs prediction at least as large, so it is uncovered or dropped
    # here -- nothing is lost by leaving the tight arm out.
    measured_keys = {(c["ix"], c["iy"]) for c in cells}
    unc_all, starved_all, untestable_all, dropped_all = _region_coverage_buckets(
        keys, n_src, got_all, rate_all, min_stars, coverage_fraction,
        "all-pairs", n_ref_by_cell=n_ref_by_cell, rate_ref=rate_ref_all,
        measured=measured_keys)
    # Cells the reference bound rescued from "uncovered" by making them too
    # thin to test: the source-only prediction called them uncovered, and the
    # reference-bounded prediction cannot judge them at all.  They are the
    # cells whose displacement test the bound gave up, so they are named and
    # counted, and the map is refused when they are too large a share of the
    # field.  A cell the bound found genuinely covered (pairs per reference
    # star normal, prediction still testable) is not counted.  Counting only
    # cells that were uncovered before keeps the guard from refusing a field
    # that passes without the bound.
    ref_bound_untestable = []
    if n_ref_by_cell is not None:
        src_only = {}
        for arm, got, rate in (("tight-pairs", got_tight, rate_tight),
                               ("all-pairs", got_all, rate_all)):
            unc0, _starved0, _untest0 = _region_coverage_scan(
                keys, n_src, got, rate, min_stars, coverage_fraction, arm)
            src_only[arm] = {(c["ix"], c["iy"]) for c in unc0}
        bound_cant_judge = {
            "tight-pairs": {(c["ix"], c["iy"]) for c in
                            starved_tight + untestable_tight},
            "all-pairs": {(c["ix"], c["iy"]) for c in
                          starved_all + untestable_all}}
        still_uncovered = {(c["ix"], c["iy"]) for c in unc_tight + unc_all}
        rescued = set()
        for arm in src_only:
            rescued |= src_only[arm] & bound_cant_judge[arm]
        rescued -= still_uncovered
        sources_of = dict(zip(keys, n_src))
        ref_bound_untestable = [
            dict(ix=k[0], iy=k[1], n_sources=int(sources_of[k]),
                 n_ref=int(n_ref_by_cell.get(k, 0)))
            for k in sorted(rescued)]
    ref_untestable_share = float(len(ref_bound_untestable)) / max(len(keys), 1)
    ref_too_sparse = bool(ref_untestable_share > ref_untestable_fraction)
    uncovered, seen = [], set()
    for entry in unc_tight + unc_all:
        key = (entry["ix"], entry["iy"])
        if key not in seen:
            seen.add(key)
            uncovered.append(entry)
    # A displaced region SMALLER than a cell straddles several: each straddling
    # cell keeps its undisplaced half's pairs and clears the bar, and the cells
    # that are fully displaced predict too few pairs to judge alone.  Neither is
    # noise -- they are adjacent and they all lost their pairs -- so a connected
    # GROUP is tested against the same two bars, with no new tunable.
    grouped = set()
    for starved in (starved_tight, starved_all):
        for comp in _connected_cells(starved):
            exp_sum = float(sum(c["expected_pairs"] for c in comp))
            got_sum = int(sum(c["n_pairs"] for c in comp))
            if exp_sum < min_stars or got_sum > coverage_fraction * exp_sum:
                continue
            group = [(c["ix"], c["iy"]) for c in comp]
            # The two statistics can starve overlapping sets of cells; report
            # the region once rather than once per statistic.
            if all(k in grouped for k in group):
                continue
            grouped.update(group)
            uncovered.append(dict(cells=group, n_cells=len(group), by=comp[0]["by"],
                                  n_sources=int(sum(c["n_sources"] for c in comp)),
                                  n_pairs=got_sum, expected_pairs=exp_sum))
    # Cells no arm could judge: too few sources for either rate to predict
    # `min_stars` pairs, and not lost enough to enter a starved group.  Named,
    # because `clean=True` over a field with silently skipped cells is not the
    # same statement as `clean=True` over a field that was checked.
    # (rate_tight <= rate_all, so a cell the ALL arm cannot predict min_stars
    # pairs for is beyond the tight arm too.)
    judged = {(c["ix"], c["iy"]) for c in unc_tight + unc_all}
    judged |= {(c["ix"], c["iy"]) for c in starved_tight + starved_all}
    skipped = [c for c in untestable_all if (c["ix"], c["iy"]) not in judged]
    # DROPPED cells (see `_region_coverage_buckets`): enough sources to predict
    # `min_stars` pairs, most of those pairs present, yet fewer than
    # `min_stars` survived, so no residual was measured.  The ALL-pairs arm
    # never lists such a cell as uncovered (it is not lost there), but the
    # tight arm, or a flagged starved group, can have: that cell is already
    # reported in `uncovered`, so it is not counted as skipped as well.  A
    # starved cell whose group was NOT flagged is not "already reported", and
    # a dropped cell must not hide behind it.
    already_reported = {(c["ix"], c["iy"]) for c in unc_tight + unc_all} | grouped
    dropped_by_cut = [dict(c, reason="dropped_by_cut") for c in dropped_all
                      if (c["ix"], c["iy"]) not in already_reported]
    skipped = skipped + dropped_by_cut

    flagged = [c for c in cells if c["flagged"]]
    sig = [c for c in cells if c["significant"]]
    worst = max((c["resid_off_mas"] for c in cells), default=float("nan"))
    reason = None
    if flagged:
        reason = (f"{len(flagged)} region cell(s) above {tol_used:.1f} mas "
                  f"({tol_source} tolerance) at {nsigma}-sigma "
                  f"(worst {worst:.1f} mas)")
    elif ref_too_sparse and not uncovered:
        reason = (f"reference too sparse to test coverage: "
                  f"{len(ref_bound_untestable)} of {len(keys)} region cells "
                  f"({100 * ref_untestable_share:.0f}%) are uncovered against "
                  f"the source count but hold too few reference stars to "
                  f"predict {min_stars} pairs (limit "
                  f"{100 * ref_untestable_fraction:.0f}%), so a displaced "
                  f"region there would go unseen")
    elif uncovered:
        by = sorted({c["by"] for c in uncovered})
        reason = (f"{len(uncovered)} region cell(s)/group(s) hold sources but "
                  f"not the matched pairs the field's own rate predicts "
                  f"({', '.join(by)}; tight = within {tight_pair_mas:.0f} mas) "
                  f"-- a region displaced beyond the {match_radius} match "
                  f"radius looks exactly like this, and against a dense "
                  f"reference it keeps CHANCE pairs while losing the tight ones")
    base.update(bulk_dra_mas=float(bulk[0]), bulk_ddec_mas=float(bulk[1]),
               tol_mas=tol_used, tol_source=tol_source,
               cell_resid_mad_mas=cell_resid_mad,
               cell_resid_median_mas=cell_resid_median,
               n_low_coverage=len(low_coverage_cells),
               low_coverage_cells=low_coverage_cells,
               n_ref_in_footprint=n_ref_in,
               coverage_rate_ref_all=(rate_ref_all if rate_ref_all is not None
                                      else float("nan")),
               coverage_rate_ref_tight=(rate_ref_tight if rate_ref_tight is not None
                                        else float("nan")),
               n_ref_bound_untestable=len(ref_bound_untestable),
               ref_bound_untestable_cells=ref_bound_untestable,
               ref_bound_untestable_fraction=ref_untestable_share,
               ref_too_sparse=ref_too_sparse)
    return dict(cells=cells, n_cells=len(cells), n_measured=len(cells),
                n_flagged=len(flagged), n_uncovered=len(uncovered),
                uncovered_cells=uncovered, worst_off_mas=worst,
                n_skipped=len(skipped),
                n_dropped_by_cut=len(dropped_by_cut),
                dropped_by_cut_cells=dropped_by_cut,
                skipped_expected_pairs=float(sum(c["expected_pairs"]
                                                 for c in skipped)),
                worst_sig_off_mas=max((c["resid_off_mas"] for c in sig),
                                      default=float("nan")),
                measurable=True, reason=reason,
                clean=bool(not flagged and not uncovered and not ref_too_sparse),
                **base)


def residual_vs_magnitude(a, b, mag, global_result, match_radius=0.3 * u.arcsec,
                          bin_mag=1.0, min_stars=30, tol_mas=5.0, nsigma=3.0,
                          context=""):
    """Positional residual (a vs b matched pairs) as a function of source
    BRIGHTNESS, after a verified global tie.

    A reference catalog for pointing (NIRSpec MSA/TA) must show NO systematic
    position-vs-brightness trend: saturation-core centroid bias, wing-fit
    substitution offsets, and detector nonlinearity all imprint exactly such a
    trend, and a bulk tie (dominated by faint stars) cannot see it.  Same
    sanctioned "histogram refinement" class as ``local_residual_map``: the
    global tie must already be verified small, so a nearest pair within
    ``match_radius`` is the right star; per-magnitude-bin robust means with
    standard errors then expose any brightness systematics.

    Parameters
    ----------
    a, b : SkyCoord
        Source lists.  Residuals are (b - a) per matched pair minus the global
        offset.  ``a`` is the catalog under test; ``mag`` aligns with ``a``.
    mag : array
        Magnitude (any consistent zero point; only the ORDERING/binning is
        used) per ``a`` source.  Non-finite entries are excluded.
    global_result : dict
        The ``measure_offset(a, b)`` result; same preconditions as
        ``local_residual_map`` (ok, not swept, off << match radius).
    bin_mag : float
        Magnitude bin width.
    min_stars : int
        Minimum matched pairs per bin for the bin to be measurable.
    tol_mas : float
        Bin-mean residual tolerance (mas).
    nsigma : float
        A bin is only flagged when its mean exceeds ``nsigma`` standard errors.

    Returns
    -------
    dict
        ``dict(bins=[...], n_bins, n_flagged, slope_dra_mas_per_mag,
        slope_ddec_mas_per_mag, slope_err_dra, slope_err_ddec,
        slope_significant, worst_off_mas, clean)``.  Each bin:
        ``dict(mag_lo, mag_hi, mag_mid, n, dra_mas, ddec_mas, dra_sem,
        ddec_sem, off_mas, significant, flagged)``.  ``clean`` requires no
        flagged bin, no significant slope, and >= 2 measurable bins.
    """
    if global_result is None or not global_result.get("ok"):
        raise GlobalTieNotVerifiedError(
            f"residual_vs_magnitude({context}): no verified global tie -- run "
            f"measure_offset first.")
    radius_arcsec = match_radius.to(u.arcsec).value if hasattr(match_radius, "to") \
        else float(match_radius)
    if global_result.get("swept"):
        raise GlobalTieNotVerifiedError(
            f"residual_vs_magnitude({context}): global tie was only found by "
            f"window SWEEP -- correct the bulk offset first.")
    if global_result["off"] > radius_arcsec * 1000.0 / 3.0:
        raise GlobalTieNotVerifiedError(
            f"residual_vs_magnitude({context}): global offset "
            f"{global_result['off']:.1f} mas is not << match radius; matched "
            f"pairs would be ambiguous.")

    mag = np.asarray(mag, dtype=float)
    finite = np.isfinite(mag)
    a_f = a[finite]
    mag_f = mag[finite]
    ia, ib, sep, _ = search_around_sky(a_f, b, radius_arcsec * u.arcsec)
    empty = dict(bins=[], n_bins=0, n_flagged=0,
                 slope_dra_mas_per_mag=float("nan"),
                 slope_ddec_mas_per_mag=float("nan"),
                 slope_err_dra=float("nan"), slope_err_ddec=float("nan"),
                 slope_significant=False, worst_off_mas=float("nan"),
                 clean=False)
    if len(ia) == 0:
        return empty
    order = np.lexsort((sep.arcsec, ia))
    ia_o, ib_o = ia[order], ib[order]
    first = np.concatenate(([True], ia_o[1:] != ia_o[:-1]))
    ia_n, ib_n = ia_o[first], ib_o[first]
    _, b_counts = np.unique(ib_n, return_counts=True)
    b_multi = set(np.unique(ib_n)[b_counts > 1])
    keep = np.array([bi not in b_multi for bi in ib_n])
    ia_n, ib_n = ia_n[keep], ib_n[keep]
    if len(ia_n) < min_stars:
        return empty

    cosd = np.cos(np.radians(a_f[ia_n].dec.value))
    dra = (b[ib_n].ra - a_f[ia_n].ra).to(u.arcsec).value * cosd * 1000.0 \
        - global_result["dra"]
    ddec = (b[ib_n].dec - a_f[ia_n].dec).to(u.arcsec).value * 1000.0 \
        - global_result["ddec"]
    m = mag_f[ia_n]

    m0 = np.floor(m.min() / bin_mag) * bin_mag
    nb = max(int(np.ceil((m.max() - m0) / bin_mag)), 1)
    bins = []
    for k in range(nb):
        lo, hi = m0 + k * bin_mag, m0 + (k + 1) * bin_mag
        sel = (m >= lo) & (m < hi)
        n = int(sel.sum())
        if n < min_stars:
            continue
        cdra = float(np.median(dra[sel]))
        cddec = float(np.median(ddec[sel]))
        mad_scale = 1.4826 / np.sqrt(n)
        dra_sem = float(np.median(np.abs(dra[sel] - cdra)) * mad_scale)
        ddec_sem = float(np.median(np.abs(ddec[sel] - cddec)) * mad_scale)
        off = float(np.hypot(cdra, cddec))
        sem = float(np.hypot(dra_sem, ddec_sem))
        significant = bool(sem > 0 and off > nsigma * sem)
        bins.append(dict(mag_lo=float(lo), mag_hi=float(hi),
                         mag_mid=float(0.5 * (lo + hi)), n=n,
                         dra_mas=cdra, ddec_mas=cddec,
                         dra_sem=dra_sem, ddec_sem=ddec_sem, off_mas=off,
                         significant=significant,
                         flagged=bool(off > tol_mas and significant)))

    # weighted linear slope across the measurable bins (a smooth mas/mag drift
    # can stay under the per-bin tolerance while accumulating across the range)
    slope = dict(dra=float("nan"), ddec=float("nan"),
                 edra=float("nan"), eddec=float("nan"))
    if len(bins) >= 2:
        x = np.array([bb["mag_mid"] for bb in bins])
        for comp, err in (("dra", "dra_sem"), ("ddec", "ddec_sem")):
            y = np.array([bb[f"{comp}_mas"] for bb in bins])
            w = 1.0 / np.maximum(np.array([bb[err] for bb in bins]), 1e-3) ** 2
            xm = np.sum(w * x) / np.sum(w)
            denom = np.sum(w * (x - xm) ** 2)
            if denom > 0:
                slope[comp] = float(np.sum(w * (x - xm) * y) / denom)
                slope["e" + comp] = float(np.sqrt(1.0 / denom))
    slope_sig = bool(
        (np.isfinite(slope["dra"]) and slope["edra"] > 0
         and abs(slope["dra"]) > nsigma * slope["edra"]
         and abs(slope["dra"]) * bin_mag * len(bins) > tol_mas)
        or (np.isfinite(slope["ddec"]) and slope["eddec"] > 0
            and abs(slope["ddec"]) > nsigma * slope["eddec"]
            and abs(slope["ddec"]) * bin_mag * len(bins) > tol_mas))

    flagged = [bb for bb in bins if bb["flagged"]]
    return dict(bins=bins, n_bins=len(bins), n_flagged=len(flagged),
                slope_dra_mas_per_mag=slope["dra"],
                slope_ddec_mas_per_mag=slope["ddec"],
                slope_err_dra=slope["edra"], slope_err_ddec=slope["eddec"],
                slope_significant=slope_sig,
                worst_off_mas=max((bb["off_mas"] for bb in bins),
                                  default=float("nan")),
                clean=bool(len(bins) >= 2 and not flagged and not slope_sig))
