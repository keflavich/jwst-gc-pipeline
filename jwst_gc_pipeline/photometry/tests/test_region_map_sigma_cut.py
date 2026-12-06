"""``local_residual_map``'s sigma cut / inverse-variance weighting (issue #965
item 1): pairs whose predicted reference sigma exceeds a cap are dropped
before a cell's statistic is formed, and a surviving pair's weight in the
cell's median is ``1/sigma^2`` (unknown sigma gets the cell's median known
weight, never zero and never a cut).

These are BEHAVIOUR tests against ``local_residual_map`` itself -- the pure
math (the propagation formula, the weighted median, the unknown-sigma
fallback) is already covered by ``test_reference_uncertainty.py``.  This file
answers: does the estimator actually cut/weight the pairs it is handed.
"""
import numpy as np
import pytest
import astropy.units as u
from astropy.coordinates import SkyCoord

from jwst_gc_pipeline.photometry.astrometry_offsets import (
    local_residual_map, same_star_region_map, DEFAULT_SIGMA_CAP_MAS,
    _region_coverage_buckets, _region_coverage_scan)

RA0, DEC0 = 266.60, -28.50
COSD = float(np.cos(np.radians(DEC0)))


def _sky(x_arcsec, y_arcsec):
    x_arcsec = np.asarray(x_arcsec, dtype=float)
    y_arcsec = np.asarray(y_arcsec, dtype=float)
    return SkyCoord((RA0 + x_arcsec / 3600.0 / COSD) * u.deg,
                    (DEC0 + y_arcsec / 3600.0) * u.deg, frame="icrs")


def _tie():
    return dict(ok=True, swept=False, dra=0.0, ddec=0.0, off=0.0)


def _field(dra_mas, ddec_mas=None):
    """``n = len(dra_mas)`` stars, ``a`` all at the origin, ``b`` offset by the
    given per-star dRA (mas); one 100" cell holds everything.  Returns
    ``(a, b)``.
    """
    dra_mas = np.asarray(dra_mas, dtype=float)
    if ddec_mas is None:
        ddec_mas = np.zeros_like(dra_mas)
    n = len(dra_mas)
    # spread the stars out a little so they are not all coincident, well
    # inside one 100" cell and well inside the 0.3" match radius
    x = np.linspace(-5.0, 5.0, n)
    y = np.linspace(-5.0, 5.0, n)
    a = _sky(x, y)
    b = _sky(x + dra_mas / 1000.0, y + ddec_mas / 1000.0)
    return a, b


def _one_cell(out):
    assert out["n_cells"] == 1, out
    return out["cells"][0]


def test_pairs_over_the_cap_are_dropped_and_counted():
    n = 20
    dra = np.zeros(n)
    sigma = np.where(np.arange(n) < 10, 200.0, 10.0)  # 10 over cap, 10 under
    out = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                             min_stars=5, tol_mas=float("inf"),
                             sigma_b_mas=sigma)
    c = _one_cell(out)
    assert c["n"] == 10, c
    assert c["n_cut"] == 10, c
    assert out["n_sigma_cut"] == 10, out
    assert out["n_sigma_unknown"] == 0, out
    assert out["sigma_cap_mas"] == DEFAULT_SIGMA_CAP_MAS, out


def test_unknown_sigma_pairs_are_kept_never_cut():
    n = 20
    dra = np.zeros(n)
    sigma = np.where(np.arange(n) < 10, np.nan, 10.0)  # 10 unknown, 10 known
    out = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                             min_stars=5, tol_mas=float("inf"),
                             sigma_b_mas=sigma)
    c = _one_cell(out)
    assert c["n"] == 20, c            # nothing cut for lacking a sigma
    assert c["n_cut"] == 0, c
    assert out["n_sigma_cut"] == 0, out
    assert out["n_sigma_unknown"] == 10, out


def test_a_custom_cap_overrides_the_default():
    n = 10
    dra = np.zeros(n)
    sigma = np.full(n, 50.0)
    out_default = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                                     min_stars=2, tol_mas=float("inf"),
                                     sigma_b_mas=sigma)
    assert out_default["n_sigma_cut"] == 0   # 50 < 100 default cap
    out_tight = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                                   min_stars=2, tol_mas=float("inf"),
                                   sigma_b_mas=sigma, sigma_cap_mas=25.0)
    assert out_tight["n_sigma_cut"] == n      # 50 > 25 custom cap
    assert out_tight["sigma_cap_mas"] == 25.0


def test_sigma_none_reproduces_the_plain_median_exactly():
    """``sigma_b_mas=None`` must be bit-identical to the pre-#965 code path."""
    n = 9
    rng = np.random.RandomState(3)
    dra = rng.uniform(-20, 20, n)
    ddec = rng.uniform(-20, 20, n)
    out = local_residual_map(*_field(dra, ddec), _tie(), cell_arcsec=100.0,
                             min_stars=3, tol_mas=float("inf"))
    c = _one_cell(out)
    # sub-micro-arcsec round-trip noise from the SkyCoord deg<->arcsec
    # conversion in `_field`, not a difference in the statistic itself.
    assert np.isclose(c["dra_mas"], np.median(dra), atol=1e-4)
    assert np.isclose(c["ddec_mas"], np.median(ddec), atol=1e-4)
    assert c["n_cut"] == 0
    assert out["sigma_cap_mas"] is None
    assert out["n_sigma_cut"] == 0 and out["n_sigma_unknown"] == 0


def test_weighted_median_recovers_the_truth_a_plain_median_misses():
    """4 well-measured pairs read the true ~0 offset; 5 poorly-measured pairs
    (large sigma, still under the cap) read a spurious 95 mas.  The plain
    median is outvoted by the majority-but-uncertain group; the
    inverse-variance-weighted median is not.
    """
    dra = np.concatenate([np.full(4, 5.0), np.full(5, 95.0)])
    sigma = np.concatenate([np.full(4, 5.0), np.full(5, 90.0)])  # 90 < 100 cap
    plain = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                               min_stars=5, tol_mas=float("inf"))
    weighted = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                                  min_stars=5, tol_mas=float("inf"),
                                  sigma_b_mas=sigma)
    c_plain = _one_cell(plain)
    c_weighted = _one_cell(weighted)
    assert np.isclose(c_plain["dra_mas"], 95.0, atol=1e-4), c_plain  # outvoted
    assert np.isclose(c_weighted["dra_mas"], 5.0, atol=1e-4), c_weighted  # trusts sigma
    assert c_weighted["n_cut"] == 0                     # weighted, not cut


def test_a_cell_can_drop_below_min_stars_after_the_cut():
    n = 8
    dra = np.zeros(n)
    sigma = np.where(np.arange(n) < 4, 200.0, 10.0)  # 4 over cap, 4 under
    uncut = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                               min_stars=5, tol_mas=float("inf"))
    assert uncut["n_cells"] == 1, uncut   # 8 >= min_stars=5 with no cut
    cut = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                             min_stars=5, tol_mas=float("inf"),
                             sigma_b_mas=sigma)
    assert cut["n_cells"] == 0, cut       # 4 kept < min_stars=5: cell vanishes


def test_n_pairs_reports_the_post_cut_count_not_the_pre_cut_total():
    """Mutant: ``n_pairs`` silently reporting ``len(ib_n)`` (every unambiguous
    pair, before the sigma cut) rather than ``keep.sum()`` (what actually fed a
    cell's statistic) would pass every other test in this file -- none of them
    reads ``n_pairs`` on a run where the cut removes some but not all pairs.
    """
    n = 20
    dra = np.zeros(n)
    sigma = np.where(np.arange(n) < 8, 200.0, 10.0)  # 8 over cap, 12 under
    out = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                             min_stars=5, tol_mas=float("inf"),
                             sigma_b_mas=sigma)
    assert out["n_sigma_cut"] == 8, out
    assert out["n_pairs"] == 12, out       # NOT 20: the pre-cut total
    assert out["n_pairs"] == n - out["n_sigma_cut"], out


def _dropped_cell_field(seed=11, target_noise_mas=5.0):
    """Four well-measured cells (ix=0..3, 80 un-cut pairs each) and a fifth
    (ix=4) with 100 sources, of which 65 carry a sigma over the cap.  Returns
    ``(a, b, sigma)``; with ``min_stars=40`` the fifth cell keeps 35 pairs after
    the cut: above the ``coverage_fraction`` floor (~25), below ``min_stars``.

    ``target_noise_mas`` is the per-axis pair noise of the FIFTH cell's sources
    only (the other four stay at 5 mas).  The default reproduces the field
    exactly; 60 mas leaves most of that cell's pairs outside the 50 mas
    "tight" bar, so the tight arm reports the cell as uncovered.
    """
    rng = np.random.RandomState(seed)
    cell = 100.0
    xs, ys, sigmas = [], [], []
    for ix in range(4):
        n = 80
        xs.append(ix * cell + rng.uniform(-40, 40, n))
        ys.append(rng.uniform(-40, 40, n))
        sigmas.append(np.full(n, 10.0))
    n_t = 100
    xs.append(4 * cell + rng.uniform(-40, 40, n_t))
    ys.append(rng.uniform(-40, 40, n_t))
    sigmas.append(np.concatenate([np.full(65, 150.0), np.full(35, 10.0)]))

    x = np.concatenate(xs)
    y = np.concatenate(ys)
    sigma = np.concatenate(sigmas)
    # Per-source noise scale.  With the default (5 mas everywhere) the draws are
    # the same numbers a scalar 5.0 would give, so existing callers see an
    # identical field.
    scale = np.full(len(x), 5.0)
    scale[4 * 80:] = target_noise_mas          # the fifth cell's sources
    dra_noise = rng.randn(len(x)) * scale / 1000.0
    ddec_noise = rng.randn(len(x)) * scale / 1000.0
    return _sky(x, y), _sky(x + dra_noise, y + ddec_noise), sigma


def test_a_cell_dropped_below_min_stars_by_the_cut_is_reported_not_silently_lost():
    """Round-3 follow-up review of #970, blocker 2: a cell whose SOURCE count
    predicts plenty of pairs (``expected >= min_stars``) and which is not "lost"
    by the ``coverage_fraction`` bar (``got > coverage_fraction * expected``)
    but whose actual matched-pair count still falls short of ``min_stars`` fell
    through EVERY bucket in ``same_star_region_map``'s coverage scan: not
    ``uncovered`` (not lost enough), not ``starved``/``untestable`` (its
    ``expected`` was never below ``min_stars``), and it can't become a
    residual ``cells`` entry either (too few surviving pairs) -- it simply
    vanished from the verdict.  This is the same silent-drop class as the
    hidden-seam bug, and the sigma cut widens it directly: cutting enough of
    one cell's pairs pushes it from "well above min_stars" to "just below"
    while its coverage fraction stays comfortably clear.

    Before the fix this map read ``n_cells=4, n_skipped=0, clean=True``.
    """
    a, b, sigma = _dropped_cell_field()
    m = same_star_region_map(a, b, _tie(), cell_arcsec=100.0, min_stars=40,
                             min_cells=1, sigma_b_mas=sigma,
                             context="dropped-by-cut")
    assert m["n_cells"] == 4, m           # the target cell never becomes a `cells` entry
    assert m["n_dropped_by_cut"] == 1, m  # ...but it must be counted explicitly
    assert m["n_skipped"] == 1, m         # ...and show up in the skipped total
    assert m["n_sigma_cut"] == 65, m
    assert m["n_uncovered"] == 0, m       # it is NOT "lost" -- that would be a different bug
    # named, with the numbers that put it there
    (cell,) = m["dropped_by_cut_cells"]
    assert (cell["ix"], cell["by"], cell["reason"]) == (4, "all-pairs",
                                                       "dropped_by_cut"), cell
    assert cell["n_sources"] == 100 and cell["n_pairs"] == 35, cell
    assert cell["expected_pairs"] >= 40 and 35 > 0.3 * cell["expected_pairs"], cell
    # its predicted pairs count toward the unchecked share
    assert m["skipped_expected_pairs"] == pytest.approx(cell["expected_pairs"])


def test_dropped_cell_is_independent_of_the_sigma_cut():
    """The gap is the coverage scan's, not the cut's: any cell with a prediction
    over ``min_stars``, most of its pairs present, and fewer than ``min_stars``
    pairs left is unmeasured.  Here 65 of the fifth cell's 100 sources have no
    reference partner at all (their reference position is 5" away), with NO
    sigma cut, and the cell must still be counted."""
    a, b, _sigma = _dropped_cell_field()
    ra, dec = b.ra.deg.copy(), b.dec.deg.copy()
    is_t = np.arange(len(ra)) >= 320                  # the fifth cell's sources
    unmatched = np.where(is_t)[0][:65]
    dec[unmatched] += 5.0 / 3600.0
    b = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs")
    m = same_star_region_map(a, b, _tie(), cell_arcsec=100.0, min_stars=40,
                             min_cells=1, context="dropped-no-cut")
    assert m["n_sigma_cut"] == 0, m
    assert m["n_cells"] == 4, m
    assert m["n_dropped_by_cut"] == 1 and m["n_skipped"] == 1, m
    assert m["n_uncovered"] == 0, m


def test_a_fully_measured_field_reports_no_dropped_cells():
    """Control: with every cell holding >= ``min_stars`` surviving pairs the new
    fields are present and zero, and the verdict is unchanged."""
    a, b, _sigma = _dropped_cell_field()
    m = same_star_region_map(a, b, _tie(), cell_arcsec=100.0, min_stars=30,
                             min_cells=1, sigma_b_mas=np.full(len(a), 10.0),
                             context="no-dropped")
    assert m["n_cells"] == 5, m
    assert m["n_dropped_by_cut"] == 0 and m["dropped_by_cut_cells"] == [], m
    assert m["n_skipped"] == 0 and m["clean"] is True, m


def test_unmeasurable_map_carries_the_dropped_fields_too():
    """The ``< min_cells`` early return must expose the same keys as the full
    return, so a reader never needs ``.get`` to tell "no dropped cells" from
    "this map did not get that far"."""
    a, b, sigma = _dropped_cell_field()
    m = same_star_region_map(a, b, _tie(), cell_arcsec=100.0, min_stars=40,
                             min_cells=99, sigma_b_mas=sigma, context="unmeasurable")
    assert m["measurable"] is False and m["clean"] is False
    assert m["n_dropped_by_cut"] == 0 and m["dropped_by_cut_cells"] == []


def test_dropped_bucket_needs_the_measured_set_and_is_not_the_tight_shortfall():
    """``_region_coverage_buckets`` unit test.  Cell (0,0) is measured; (1,0) is
    not; both predict 100 pairs and hold 45 / 35 (neither "lost" at 0.3).
    Without ``measured`` nothing is dropped (the pre-round-3 classification);
    with it only the UNMEASURED cell is, so a measured cell whose count is
    below ``min_stars`` in some subset (the tight arm's, say) is not mislabeled.
    A lost cell is uncovered, never dropped; a cell whose prediction is below
    ``min_stars`` stays untestable."""
    keys = [(0, 0), (1, 0), (2, 0), (3, 0)]
    n_src = [1000, 1000, 1000, 300]
    got = {(0, 0): 45, (1, 0): 35, (2, 0): 10, (3, 0): 5}
    args = (keys, n_src, got, 0.1, 40, 0.3, "t")

    unc, starved, untest, dropped = _region_coverage_buckets(*args)
    assert dropped == []                                   # measured=None: off
    unc, starved, untest, dropped = _region_coverage_buckets(
        *args, measured={(0, 0)})
    assert [(e["ix"], e["n_pairs"]) for e in dropped] == [(1, 35)], dropped
    assert dropped[0]["expected_pairs"] == pytest.approx(100.0)
    assert [e["ix"] for e in unc] == [2]                   # lost -> uncovered
    assert [e["ix"] for e in untest] == [] and [e["ix"] for e in starved] == [3]
    # an empty measured set means "nothing was measured", not "do not look"
    *_, dropped_none = _region_coverage_buckets(*args, measured=set())
    assert sorted(e["ix"] for e in dropped_none) == [0, 1]


def test_region_coverage_scan_keeps_its_three_list_shape():
    """Callers (and ``test_same_star_region_map.py``) unpack three lists; the
    DROPPED bucket is reachable only through ``_region_coverage_buckets``."""
    keys = [(0, 0), (1, 0), (2, 0)]
    out = _region_coverage_scan(keys, [1000, 1000, 1000],
                                {(0, 0): 45, (1, 0): 35, (2, 0): 10},
                                0.1, 40, 0.3, "t")
    assert len(out) == 3
    unc, starved, untest = out
    assert [e["ix"] for e in unc] == [2] and starved == [] and untest == []


def test_returned_pairs_are_filtered_by_the_sigma_cut():
    """Mutant / hidden-seam regression (issue #965 follow-up review): a caller
    such as ``same_star_region_map``'s coverage arm reads ``out["pairs"]`` to
    count matched pairs PER CELL.  If that array were the PRE-cut pair set, a
    cell the cut empties below ``min_stars`` would still show its full
    pre-cut pair count here and never read as uncovered -- the seam this cell
    might hide would simply vanish from the verdict.  Every one of the five
    arrays in ``out["pairs"]`` must be trimmed to the SAME kept pairs as the
    cell statistics, and their length must equal ``n_pairs``.
    """
    n = 20
    dra = np.zeros(n)
    sigma = np.where(np.arange(n) < 8, 200.0, 10.0)  # 8 over cap, 12 under
    out = local_residual_map(*_field(dra), _tie(), cell_arcsec=100.0,
                             min_stars=5, tol_mas=float("inf"),
                             sigma_b_mas=sigma, return_pairs=True)
    pairs = out["pairs"]
    for key in ("ia", "ib", "ix", "iy", "resid_mas"):
        assert len(pairs[key]) == out["n_pairs"] == 12, (key, out)


# ---------------------------------------------------------------------------
# The "already reported" exclusion: a DROPPED cell that another list already
# names is not counted a second time.  (Non-blocking review note on #1430: both
# `already_reported = set()` and dropping `| grouped` survived the file above.)
# ---------------------------------------------------------------------------
def test_a_dropped_cell_the_tight_arm_calls_uncovered_is_not_counted_twice():
    """Same field as the dropped-by-cut test, but the fifth cell's pair noise is
    60 mas per axis instead of 5.  The cut still leaves it 35 pairs (below
    ``min_stars``, above the coverage floor), so the all-pairs arm still sees a
    dropped cell -- but now most of those pairs sit outside the 50 mas "tight"
    bar, so the TIGHT arm calls the same cell uncovered.  It is then already in
    ``uncovered_cells`` and must not also be listed as skipped / dropped: that
    would inflate ``skipped_expected_pairs`` and the checkpoint's "N unchecked"
    figure with a cell the map already reports.  (It would not change ``clean``.)
    """
    a, b, sigma = _dropped_cell_field(target_noise_mas=60.0)
    m = same_star_region_map(a, b, _tie(), cell_arcsec=100.0, min_stars=40,
                             min_cells=1, sigma_b_mas=sigma, context="tight-uncovered")
    # the same unmeasured fifth cell as in the 5 mas version of this field
    assert m["n_cells"] == 4 and m["n_sigma_cut"] == 65, m
    # reported once, as uncovered, by the tight arm ...
    assert m["n_uncovered"] == 1, m
    (unc,) = m["uncovered_cells"]
    assert unc["by"] == "tight-pairs" and unc["n_sources"] == 100, unc
    assert m["clean"] is False, m
    # ... and NOT again as skipped / dropped
    assert m["n_dropped_by_cut"] == 0 and m["dropped_by_cut_cells"] == [], m
    assert m["n_skipped"] == 0, m
    assert m["skipped_expected_pairs"] == 0.0, m


def _grouped_dropped_cell_field(seed=11, target_noise_mas=60.0):
    """Four well-measured cells (200 sources, 200 pairs each), a target cell of
    200 sources of which 140 carry a sigma over the cap (60 pairs survive), and
    a neighbor of 100 sources of which only 8 have a reference partner.  Returns
    ``(a, b, sigma)``; run it with ``min_stars=100, tight_pair_mas=7.0``.

    The target is a DROPPED cell on the all-pairs arm (it predicts ~158 pairs,
    keeps 60: above the coverage floor, below ``min_stars``).  On the tight arm
    its prediction (~90) is below ``min_stars`` and, at ``target_noise_mas=60``,
    it keeps almost no tight pairs, so it is STARVED; with the starved neighbor
    the pair forms a connected group that fails both bars and is reported as
    ONE uncovered group.  At ``target_noise_mas=5`` the target is not starved,
    no group forms, and it is reported as dropped.
    """
    rng = np.random.RandomState(seed)
    cell = 100.0
    n_good, n_t, n_nb, n_nb_matched = 200, 200, 100, 8
    xs, ys, sigmas = [], [], []
    for ix in range(4):
        xs.append(ix * cell + rng.uniform(-40, 40, n_good))
        ys.append(rng.uniform(-40, 40, n_good))
        sigmas.append(np.full(n_good, 10.0))
    xs.append(4 * cell + rng.uniform(-40, 40, n_t))
    ys.append(rng.uniform(-40, 40, n_t))
    sigmas.append(np.concatenate([np.full(140, 150.0), np.full(60, 10.0)]))
    xs.append(5 * cell + rng.uniform(-40, 40, n_nb))
    ys.append(rng.uniform(-40, 40, n_nb))
    sigmas.append(np.full(n_nb, 10.0))

    x = np.concatenate(xs)
    y = np.concatenate(ys)
    sigma = np.concatenate(sigmas)
    i_t0 = 4 * n_good
    i_nb0 = i_t0 + n_t
    scale = np.full(len(x), 5.0)
    scale[i_t0:i_nb0] = target_noise_mas
    dra_noise = rng.randn(len(x)) * scale / 1000.0
    ddec_noise = rng.randn(len(x)) * scale / 1000.0
    # all but `n_nb_matched` of the neighbor's sources have no reference partner
    # within the match radius (5" away); the few that do keep its cell in the
    # footprint
    ddec_noise[i_nb0 + n_nb_matched:] += 5.0          # arcsec
    return _sky(x, y), _sky(x + dra_noise, y + ddec_noise), sigma


def _grouped_map(**field_kw):
    a, b, sigma = _grouped_dropped_cell_field(**field_kw)
    return same_star_region_map(a, b, _tie(), cell_arcsec=100.0, min_stars=100,
                                min_cells=1, sigma_b_mas=sigma,
                                tight_pair_mas=7.0, context="grouped-dropped")


def test_a_dropped_cell_in_a_flagged_starved_group_is_not_counted_twice():
    """The other half of the exclusion, ``| grouped``: a cell that the all-pairs
    arm calls dropped but that the tight arm starved into a flagged GROUP is
    named once, inside that group, and not again as dropped."""
    m = _grouped_map()
    # (60 mas of noise can make a cut source ambiguous, so the cut count is 139
    # or 140 here; the point is the target cell is cut, not measured)
    assert m["n_cells"] == 4 and m["n_sigma_cut"] >= 135, m
    # the group is the only report: the target (200 sources) plus its neighbor (100)
    assert m["n_uncovered"] == 1 and m["clean"] is False, m
    (grp,) = m["uncovered_cells"]
    assert grp["n_cells"] == 2 and grp["n_sources"] == 300, grp
    assert m["n_dropped_by_cut"] == 0 and m["dropped_by_cut_cells"] == [], m
    assert m["n_skipped"] == 0 and m["skipped_expected_pairs"] == 0.0, m


def test_the_same_dropped_cell_is_listed_when_no_group_is_flagged():
    """Control for the test above: with the target's pair noise back at 5 mas it
    keeps its tight pairs, no group forms, and the very same cell (200 sources,
    60 pairs) IS counted as dropped.  This is what shows the grouped-test field
    really contains a dropped cell for the exclusion to hide."""
    m = _grouped_map(target_noise_mas=5.0)
    assert m["n_cells"] == 4 and m["n_sigma_cut"] == 140, m
    assert m["n_uncovered"] == 0, m
    assert m["n_dropped_by_cut"] == 1 and m["n_skipped"] == 1, m
    (cell,) = m["dropped_by_cut_cells"]
    assert cell["n_sources"] == 200 and cell["n_pairs"] == 60, cell
    assert cell["reason"] == "dropped_by_cut" and cell["by"] == "all-pairs", cell
    assert m["skipped_expected_pairs"] == pytest.approx(cell["expected_pairs"])
