"""Cross-match of the Roman 1054 v4 catalog onto the JWST-GC (10678) joint catalog.

Roman is the *row* catalog: one output row per Roman object.  Roman has 0.11"
pixels and a ~0.12-0.2" PSF, JWST/NIRCam F212N has a 0.07" PSF, so one Roman
object is often a blend of several JWST sources.  Choosing the row catalog this
way keeps the table at 4.7M rows (the JWST joint catalog is 20.5M) and makes the
blending explicit instead of hiding it: every row says how many JWST sources
fall inside the Roman PSF core (``n_within_radius``) and inside a wider
crowding radius (``n_within_crowd``).

What this module does NOT do: measure or apply an astrometric offset.  The two
catalogs are tied to ICRS independently (Roman v4 to Gaia DR3 by block
adjustment, the joint catalog to VIRAC2/Gaia by the pipeline), so a pooled
nearest-neighbour separation here would be exactly the dense-catalog
NN-median that CLAUDE.md "ASTROMETRY RULE #1" bans -- the nearest JWST source
to a Roman object is the wrong star whenever the frames disagree by more than
the JWST NN spacing.  The frame check (:func:`frame_offset_blocks`) therefore
uses the sanctioned offset-histogram estimator
(``astrometry_offsets.measure_offset``), only to confirm the two frames agree
well inside the match radius before a radius that small is trusted.

The match is a pure fixed-radius association (cKDTree on unit vectors).
"""
import numpy as np
from scipy.spatial import cKDTree

#: Roman bands in the v4 catalog (all carry photometry; F129/F158/F184/F213 carry astrometry).
ROMAN_BANDS = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')

#: Default association radius.  About one Roman pixel (0.11") plus the
#: centroiding error of a crowded blend; ~1.5x the F213 PSF HWHM.
DEFAULT_RADIUS_ARCSEC = 0.15

#: Wider radius used only to count crowding.
DEFAULT_CROWD_RADIUS_ARCSEC = 0.30

#: A coherent frame offset larger than this (mas) between the two catalogs makes
#: a 0.15" association untrustworthy: 40 mas is ~27% of the radius, enough to
#: push true pairs of a 0.12" PSF blend out of it.  The histogram peak against
#: a dense reference carries a few-mas bias (CLAUDE.md, histogram-vs-same-star),
#: which this tolerance deliberately swallows -- the check detects a gross tie
#: problem, it does not measure the tie.
FRAME_TOL_MAS = 40.0

_AB_ZP_JY = 3631.0


def unit_xyz(ra_deg, dec_deg):
    """Unit vectors for ICRS positions in degrees, shape (N, 3)."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=np.float64))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
    cd = np.cos(dec)
    return np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])


def chord_from_arcsec(sep_arcsec):
    """Euclidean chord length between two unit vectors ``sep_arcsec`` apart on the sky."""
    return 2.0 * np.sin(np.deg2rad(sep_arcsec / 3600.0) / 2.0)


def arcsec_from_chord(chord):
    """Inverse of :func:`chord_from_arcsec`."""
    return np.rad2deg(2.0 * np.arcsin(np.asarray(chord, dtype=np.float64) / 2.0)) * 3600.0


def flux_jy_to_mag_ab(flux_jy):
    """AB magnitude of a flux in Jy; non-positive or non-finite flux gives NaN."""
    flux = np.asarray(flux_jy, dtype=np.float64)
    out = np.full(flux.shape, np.nan)
    good = np.isfinite(flux) & (flux > 0)
    out[good] = -2.5 * np.log10(flux[good] / _AB_ZP_JY)
    return out


def match_roman_to_jwst(roman_ra, roman_dec, jwst_ra, jwst_dec, jwst_flux_jy=None,
                        radius_arcsec=DEFAULT_RADIUS_ARCSEC,
                        crowd_radius_arcsec=DEFAULT_CROWD_RADIUS_ARCSEC,
                        k=8, workers=-1):
    """Associate every Roman object with the JWST sources inside ``radius_arcsec``.

    Parameters
    ----------
    roman_ra, roman_dec, jwst_ra, jwst_dec : array-like
        ICRS degrees.  NaN positions never match.
    jwst_flux_jy : dict of {name: array} or None
        JWST fluxes (Jy), one array per band, aligned with ``jwst_ra``.  For each
        name the output has the summed flux of all JWST sources inside
        ``radius_arcsec`` (NaN fluxes ignored; NaN when none contributed).
    radius_arcsec, crowd_radius_arcsec : float
        Association and crowding radii.
    k : int
        Neighbours kept per Roman object.  Counts are exact for any number of
        neighbours; only the flux sum and the primary choice are limited to the
        ``k`` nearest, and ``sum_truncated`` marks rows where that mattered.
    workers : int
        scipy ``workers``.

    Returns
    -------
    dict
        ``nearest`` (int64, index into the JWST arrays, -1 for none),
        ``sep_arcsec`` (float64, NaN for none), ``n_within_radius``,
        ``n_within_crowd`` (int32), ``sum_truncated`` (bool),
        ``flux_sum`` ({name: float64 array}).
    """
    r_ra = np.asarray(roman_ra, dtype=np.float64)
    r_dec = np.asarray(roman_dec, dtype=np.float64)
    j_ra = np.asarray(jwst_ra, dtype=np.float64)
    j_dec = np.asarray(jwst_dec, dtype=np.float64)
    if crowd_radius_arcsec < radius_arcsec:
        raise ValueError('crowd_radius_arcsec must be >= radius_arcsec')

    n_r = r_ra.size
    nearest = np.full(n_r, -1, dtype=np.int64)
    sep = np.full(n_r, np.nan)
    n_in = np.zeros(n_r, dtype=np.int32)
    n_crowd = np.zeros(n_r, dtype=np.int32)
    truncated = np.zeros(n_r, dtype=bool)
    flux_sum = {name: np.full(n_r, np.nan) for name in (jwst_flux_jy or {})}

    jgood = np.isfinite(j_ra) & np.isfinite(j_dec)
    rgood = np.isfinite(r_ra) & np.isfinite(r_dec)
    jwst_index = np.flatnonzero(jgood)
    roman_index = np.flatnonzero(rgood)
    if jwst_index.size == 0 or roman_index.size == 0:
        return dict(nearest=nearest, sep_arcsec=sep, n_within_radius=n_in,
                    n_within_crowd=n_crowd, sum_truncated=truncated, flux_sum=flux_sum)

    tree = cKDTree(unit_xyz(j_ra[jwst_index], j_dec[jwst_index]),
                   balanced_tree=False, compact_nodes=False)
    q = unit_xyz(r_ra[roman_index], r_dec[roman_index])
    chord_in = chord_from_arcsec(radius_arcsec)

    dist, idx = tree.query(q, k=k, distance_upper_bound=chord_in, workers=workers)
    if k == 1:
        dist = dist[:, None]
        idx = idx[:, None]
    found = np.isfinite(dist)
    n_found = found.sum(axis=1)

    count_in = tree.query_ball_point(q, chord_in, return_length=True, workers=workers)
    count_crowd = tree.query_ball_point(q, chord_from_arcsec(crowd_radius_arcsec),
                                        return_length=True, workers=workers)

    has = n_found > 0
    nearest[roman_index[has]] = jwst_index[idx[has, 0]]
    sep[roman_index[has]] = arcsec_from_chord(dist[has, 0])
    n_in[roman_index] = count_in
    n_crowd[roman_index] = count_crowd
    truncated[roman_index] = count_in > k

    for name, flux in (jwst_flux_jy or {}).items():
        flux = np.asarray(flux, dtype=np.float64)
        # index n (= no neighbour) points at an appended NaN
        padded = np.append(flux[jwst_index], np.nan)
        vals = np.where(found, padded[np.where(found, idx, jwst_index.size)], np.nan)
        any_flux = np.isfinite(vals).any(axis=1)
        total = np.nansum(vals, axis=1)
        out = np.full(roman_index.size, np.nan)
        out[any_flux] = total[any_flux]
        flux_sum[name][roman_index] = out

    return dict(nearest=nearest, sep_arcsec=sep, n_within_radius=n_in,
                n_within_crowd=n_crowd, sum_truncated=truncated, flux_sum=flux_sum)


def roman_reference_ok(confused, pos_from_astro_bands, n_astro, astro_clip_rescued=None):
    """Roman 1054 objects whose position may serve as an astrometric reference.

    ``~confused & pos_from_astro_bands & n_astro >= 3``, and from v4.1 on also
    ``~astro_clip_rescued``.  In v4 the 175,137 objects whose every astrometric
    detection was rejected by the 3-sigma clip were left at the projection centre
    (266.37, -28.73) with infinite errors and ``n_astro == 0``, so the ``n_astro``
    cut already excluded them.  v4.1 gives them the unclipped mean of detections
    that disagree (median astro_rchi2 ~51) and a real ``n_astro``: 64,744 would pass
    the old cut.  They are valid detections for a crossmatch but not references.
    ``astro_clip_rescued=None`` (a v4 input, which has no such column) applies the
    v4 rule unchanged.
    """
    ok = (~np.asarray(confused, bool) & np.asarray(pos_from_astro_bands, bool)
          & (np.asarray(n_astro) >= 3))
    if astro_clip_rescued is not None:
        ok &= ~np.asarray(astro_clip_rescued, bool)
    return ok


def galactic_lb(ra_deg, dec_deg):
    """Galactic (l, b) in degrees from ICRS degrees (l wrapped to -180..180)."""
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    gal = SkyCoord(ra=np.asarray(ra_deg) * u.deg, dec=np.asarray(dec_deg) * u.deg,
                   frame='icrs').galactic
    return gal.l.wrap_at(180 * u.deg).deg, gal.b.deg


def frame_offset_blocks(roman_ra, roman_dec, jwst_ra, jwst_dec, block_edges_l, *,
                        max_per_block=60000, maxsep_arcsec=1.0, seed=1054):
    """Roman-vs-JWST frame offset per Galactic-longitude block, by histogram stacking.

    ``roman_*`` and ``jwst_*`` must already be the REFERENCE subsets (isolated,
    unsaturated, mid-brightness stars).  Uses the sanctioned
    ``astrometry_offsets.measure_offset`` (offset-histogram peak, density
    immune); never a nearest-neighbour median.

    Returns a list of dicts, one per block, with the block edges, the star
    counts, and ``dra_mas``/``ddec_mas``/``off_mas``/``contrast``/``ok`` from the
    estimator (``None`` entries when a block is too sparse to measure).  The
    offset is the shift that moves JWST onto Roman.
    """
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    from .astrometry_offsets import measure_offset

    rng = np.random.default_rng(seed)
    r_l, _ = galactic_lb(roman_ra, roman_dec)
    j_l, _ = galactic_lb(jwst_ra, jwst_dec)
    roman_ra = np.asarray(roman_ra)
    roman_dec = np.asarray(roman_dec)
    jwst_ra = np.asarray(jwst_ra)
    jwst_dec = np.asarray(jwst_dec)
    results = []
    for lo, hi in zip(block_edges_l[:-1], block_edges_l[1:]):
        ri = np.flatnonzero((r_l >= lo) & (r_l < hi))
        ji = np.flatnonzero((j_l >= lo) & (j_l < hi))
        rec = dict(l_lo=float(lo), l_hi=float(hi), n_roman=int(ri.size), n_jwst=int(ji.size),
                   dra_mas=None, ddec_mas=None, off_mas=None, contrast=None, ok=None)
        if ri.size >= 200 and ji.size >= 200:
            if ri.size > max_per_block:
                ri = rng.choice(ri, max_per_block, replace=False)
            if ji.size > max_per_block:
                ji = rng.choice(ji, max_per_block, replace=False)
            a = SkyCoord(jwst_ra[ji] * u.deg, jwst_dec[ji] * u.deg)
            b = SkyCoord(roman_ra[ri] * u.deg, roman_dec[ri] * u.deg)
            res = measure_offset(a, b, maxsep=maxsep_arcsec * u.arcsec, confirm_windows=True)
            if res is not None:
                rec.update(dra_mas=float(res['dra']), ddec_mas=float(res['ddec']),
                           off_mas=float(res['off']), contrast=float(res['contrast']),
                           ok=bool(res['ok']), swept=bool(res.get('swept')),
                           window_arcsec=float(res['window_arcsec']),
                           window_edge_fraction=float(res['window_edge_fraction']))
        results.append(rec)
    return results


def frame_blocks_exceed_tolerance(blocks, tol_mas=FRAME_TOL_MAS):
    """Blocks whose measured offset is a coherent tie larger than ``tol_mas``.

    Only blocks the estimator itself accepted (``ok``) count; a low-contrast block
    says "no tie measured", not "large offset".
    """
    return [b for b in blocks if b['ok'] and b['off_mas'] is not None and b['off_mas'] > tol_mas]
