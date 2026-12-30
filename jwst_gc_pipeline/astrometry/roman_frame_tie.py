"""Catalog-level per-frame tie to an external dense reference (prototype; keflavich/jwst-gc-pipeline#1468).

WHAT THIS IS
------------
The production astrometric tie fits, per visit, a translation (m2 offsets table)
plus a roll (data-qa#346 roll table) against Gaia DR3 + VIRAC2.  Against Roman
F213 (Anderson's Gaia-tied collation, ~5,000 stars per NIRCam exposure) the
resulting Treasury F212N frame carries per-tile scale, shear and rotation terms
of 10-35 ppm (issue #1468).  This module prototypes the alternative: a full
6-parameter linear transform for EVERY per-frame (detector x exposure) catalogue,
fitted to the dense reference, followed by a fresh collation of the corrected
frames into one catalogue per tile.

It works on finished per-frame catalogues (``skycoord_centroid`` columns, i.e.
positions from the production WCS) and writes only to ``--out-dir``.  It never
modifies its inputs, and the corrected positions are not fed back into the
pipeline.  The same collation is also run on the UNCORRECTED frames, so the
effect of the tie can be separated from differences in merge algorithm.

Coordinates are a gnomonic tangent plane (arcsec, xi east, eta north) about the
median position of the tile's frames.

The reference is DENSE (Roman F213 m -9.6..-6: ~0.3 stars/arcsec^2), so each
frame's bulk offset is first measured by offset-histogram stacking
(``astrometry_offsets.measure_offset``: window sweep + window confirmation), never
as a median of nearest-neighbour pairs (CLAUDE.md astrometry rule #1).  That peak
only SEEDS the same-star fit: matching starts at 100 mas around it, well above
the few-mas histogram bias against a dense reference and well below the ~1"
nearest-neighbour spacing.  A fit whose residual scatter exceeds
``max_rsig_mas`` (random pairs inside 40 mas scatter ~20 mas) is refused.  A frame
whose own histogram has no confirmed peak is seeded from the same-star shifts of the
tied detectors of its exposure instead (``sibling_seed``), and must pass the same cut.

Usage::

    python -P -m jwst_gc_pipeline.astrometry.roman_frame_tie \\
        --catalog-dir /orange/.../gc-treasury/F212N --filter f212n --tiles o063,o064 \\
        --reference roman_ref_radec.fits --out-dir /orange/.../prototype

IMAGE MODE (``--wcs-table T.ecsv`` instead of ``--out-dir``) measures the same per-frame
6-parameter maps from each frame's CURRENT crf GWCS and writes them, with a fingerprint
of that WCS, for ``reduction.roman_tie_wcs`` to apply in ``fix_alignment``
(``ROMAN_FRAME_TIE=1``).  When the frames have been regenerated from _cal since the catalogues
were made, pass ``--crf-dir <dir of the regenerated crf>``: the map must be measured on the WCS it
will be applied on top of, or ``roman_tie_wcs`` refuses the frame (fingerprint check).
"""
import argparse
import datetime
import glob
import hashlib
import json
import os
import re
import sys
import warnings

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from scipy.spatial import cKDTree

from jwst_gc_pipeline.photometry.astrometry_offsets import measure_offset
from jwst_gc_pipeline.reduction.roll_correction import _tangent, _untangent

__all__ = ['tangent_arcsec', 'untangent_arcsec', 'parse_frame_name', 'fit_linear', 'apply_linear',
           'measure_bulk', 'sibling_seed', 'tie_frame', 'collate', 'run_tile', 'regenerated_crf', 'wcs_table_rows',
           'file_sha1', 'read_reference', 'main']

RAD2AS = 206264.80624709636
FRAME_RE = re.compile(r'^(?P<filt>f\d+[nmw])_(?P<det>nrc[ab](?:[1-5]|long))_(?P<tile>o\d{3})_visit(?P<visit>\d{3})_'
                      r'vgroup(?P<vgroup>\d{5})_exp(?P<exp>\d{5})_(?P<rest>.+)\.fits$')
DEFAULT_STAGE = 'resbgsub_hybpsf_m7_daophot_basic'
# reference stars searched around a frame for the bulk histogram: beyond the widest
# default sweep window (60"), so a grossly shifted frame still finds its true pairs
BULK_REF_MARGIN_ARCSEC = 65.0
# tie stars per frame used for the bulk histogram: the 30"/60" sweep windows cost
# ~N_frame x 3,000 pairs each against the dense reference (22 s/frame for 8,800 stars,
# 4.6 s for 600); 600 still gives peak contrast ~60 against the floor of 5
BULK_NMAX = 600
MAX_RSIG_MAS = 10.0
# A frame whose OWN bulk histogram is refused (no confirmed peak; 33 of 3136 F212N frames over the
# 66 Treasury tiles, contrast 7-9, all four nrcb detectors of o113 exposure 1) is seeded instead from
# the same-star shifts of the other detectors of its exposure whose histogram-seeded tie succeeded.
# Over those 66 tiles the tied F212N detectors of one exposure sit at most 10.5 mas (same module) /
# 11 mas (whole exposure) from their median shift, so a median of >= SIBLING_MIN of them lands well
# inside the first 100 mas match radius.  Siblings spread over more than SIBLING_SPREAD_MAS are not
# one pointing and seed nothing.  A sibling-seeded fit must pass the same residual cut
# (MAX_RSIG_MAS) as a histogram-seeded one: that cut, not the seed, is what certifies a same-star tie.
SIBLING_MIN = 2
SIBLING_SPREAD_MAS = 25.0


class TieFrameError(RuntimeError):
    pass


def tangent_arcsec(ra, dec, ra0, dec0):
    xi, eta = _tangent(np.asarray(ra, float), np.asarray(dec, float), ra0, dec0)
    return xi * RAD2AS, eta * RAD2AS


def untangent_arcsec(xi, eta, ra0, dec0):
    return _untangent(np.asarray(xi, float) / RAD2AS, np.asarray(eta, float) / RAD2AS, ra0, dec0)


def parse_frame_name(basename):
    m = FRAME_RE.match(basename)
    if m is None:
        return None
    return m.groupdict()


def fit_linear(xs, ys, X, Y):
    """Least-squares 6-parameter map (xs, ys) -> (X, Y); returns a 2x3 array."""
    A = np.c_[xs, ys, np.ones_like(xs)]
    cx = np.linalg.lstsq(A, X, rcond=None)[0]
    cy = np.linalg.lstsq(A, Y, rcond=None)[0]
    return np.vstack([cx, cy])


def apply_linear(C, xs, ys):
    A = np.c_[xs, ys, np.ones_like(xs)]
    return A @ C[0], A @ C[1]


def _robust_sigma(a):
    return 1.4826 * np.median(np.abs(a - np.median(a)))


def _unique_nearest(d, j):
    """Mask keeping, for each reference index j, only the query with the smallest d."""
    ok = np.isfinite(d)
    idx = np.flatnonzero(ok)
    order = idx[np.argsort(d[idx], kind='stable')]
    _, first = np.unique(j[order], return_index=True)
    keep = np.zeros(len(d), bool)
    keep[order[first]] = True
    return keep


def measure_bulk(ra, dec, ref_ra, ref_dec, context=''):
    """Density-immune bulk offset (reference - frame) of one frame, via offset-histogram stacking.

    Returns the ``measure_offset`` result dict (``dra``/``ddec`` in mas, RA term x cos dec).
    Raises ``TieFrameError`` when no window yields a confirmed coherent peak.
    """
    res = measure_offset(SkyCoord(ra, dec, unit='deg'), SkyCoord(ref_ra, ref_dec, unit='deg'),
                         confirm_windows=True, context=context)
    if res is None:
        raise TieFrameError(f'{context}: too few pairs for a bulk histogram')
    if not res['ok']:
        raise TieFrameError(f"{context}: no confirmed bulk peak (contrast {res['contrast']:.1f}, "
                            f"window {res['window_arcsec']:.0f}\")")
    return res


def tie_frame(xi, eta, ref_xi, ref_eta, ref_tree, bulk_arcsec, radii=(0.10, 0.06, 0.04, 0.04), nsig=3.5, min_n=50,
              model='linear', max_rsig_mas=MAX_RSIG_MAS):
    """Fit a 6-parameter map from one frame's tie stars to the reference.

    ``xi, eta``: candidate tie stars of the frame (arcsec, tile tangent plane).
    ``bulk_arcsec``: (dxi, deta) starting offset from a density-immune measurement
    (``measure_bulk``); this function never estimates the bulk itself.
    Matching always iterates with the 6-parameter map; ``model='shift'`` then returns a
    translation-only map (the mean offset of the final pairs), as an m2 offsets-table row would
    apply.  ``info`` always carries the linear-fit terms as diagnostics.
    Returns (C, info, (i_frame, i_ref)) for the final pairs.
    """
    if model not in ('linear', 'shift'):
        raise ValueError(f'unknown model {model!r}')
    C = np.array([[1.0, 0.0, float(bulk_arcsec[0])], [0.0, 1.0, float(bulk_arcsec[1])]])
    info = {'iter': [], 'bulk_seed_mas': [float(bulk_arcsec[0] * 1e3), float(bulk_arcsec[1] * 1e3)]}
    pairs = None
    for r in radii:
        X, Y = apply_linear(C, xi, eta)
        d, j = ref_tree.query(np.c_[X, Y], distance_upper_bound=r)
        keep = _unique_nearest(d, j)
        ii = np.flatnonzero(keep)
        dx = ref_xi[j[ii]] - X[ii]
        dy = ref_eta[j[ii]] - Y[ii]
        sx, sy = _robust_sigma(dx), _robust_sigma(dy)
        good = (np.abs(dx - np.median(dx)) < nsig * sx) & (np.abs(dy - np.median(dy)) < nsig * sy)
        ii = ii[good]
        if len(ii) < min_n:
            raise TieFrameError(f'only {len(ii)} pairs after clipping at r={r}"')
        C = fit_linear(xi[ii], eta[ii], ref_xi[j[ii]], ref_eta[j[ii]])
        pairs = (ii, j[ii])
        info['iter'].append(dict(r=r, n=int(keep.sum()), n_used=int(len(ii)),
                                 sx_mas=float(sx * 1e3), sy_mas=float(sy * 1e3)))
    ii, jr = pairs
    X, Y = apply_linear(C, xi[ii], eta[ii])
    rx, ry = (ref_xi[jr] - X) * 1e3, (ref_eta[jr] - Y) * 1e3
    # Frame offset (reference - frame) over the final pairs: the translation the shift-only map
    # applies, and the linear map's displacement at the pairs' centroid (least squares with an
    # intercept leaves zero-mean residuals).  C[:, 2] is NOT this: it is the linear map's
    # translation at the TILE tangent origin, which differs from the frame offset by the frame's
    # rotation/scale times its distance from the tile centre (5 mas for 10" at 100").
    shift = np.array([np.mean(ref_xi[jr] - xi[ii]), np.mean(ref_eta[jr] - eta[ii])])
    rsig = max(_robust_sigma(rx), _robust_sigma(ry))
    if rsig > max_rsig_mas:
        # random pairs inside the final radius scatter ~r/2 per axis: the seed did not lock onto the same stars
        raise TieFrameError(f'residual scatter {rsig:.1f} mas > {max_rsig_mas} mas: not a same-star tie')
    # two-fold cross-validation: held-out residual of the linear map vs a shift only
    half = (np.arange(len(ii)) % 2) == 0
    cv = {}
    for name in ('shift', 'linear'):
        res = []
        for tr, te in ((half, ~half), (~half, half)):
            if name == 'linear':
                Ct = fit_linear(xi[ii][tr], eta[ii][tr], ref_xi[jr][tr], ref_eta[jr][tr])
            else:
                Ct = np.array([[1.0, 0.0, np.median(ref_xi[jr][tr] - xi[ii][tr])],
                               [0.0, 1.0, np.median(ref_eta[jr][tr] - eta[ii][tr])]])
            Xt, Yt = apply_linear(Ct, xi[ii][te], eta[ii][te])
            res.append(np.c_[ref_xi[jr][te] - Xt, ref_eta[jr][te] - Yt])
        res = np.vstack(res) * 1e3
        cv[name] = [float(_robust_sigma(res[:, 0])), float(_robust_sigma(res[:, 1]))]
    a, b = C[0, 0] - 1.0, C[0, 1]
    c, e = C[1, 0], C[1, 1] - 1.0
    # Precision and coverage of the map over the frame (reported, not gated): the predicted 1-sigma
    # error of the fitted map at the corners of the box spanned by ALL the frame's candidate stars
    # (an over-estimate of the frame footprint for a rotated frame), and the fewest final pairs in
    # one quadrant of that box.  cv_rsig cannot see extrapolation, because its held-out stars come
    # from the same patch as the fit.
    A = np.c_[xi[ii], eta[ii], np.ones(len(ii))]
    ata_inv = np.linalg.inv(A.T @ A)
    cx = np.array([np.nanmin(xi), np.nanmax(xi)])
    cy = np.array([np.nanmin(eta), np.nanmax(eta)])
    corners = np.array([[px, py, 1.0] for px in cx for py in cy])
    lever = np.sqrt(np.einsum('ij,jk,ik->i', corners, ata_inv, corners))
    corner_err = float(rsig * np.max(lever))
    mx, my = 0.5 * cx.sum(), 0.5 * cy.sum()
    quad = [int(np.sum(((xi[ii] >= mx) == qx) & ((eta[ii] >= my) == qy))) for qx in (False, True) for qy in (False, True)]
    info.update(n_used=int(len(ii)), rms_mas=[float(rx.std()), float(ry.std())],
                corner_err_mas=corner_err, n_quad_min=int(min(quad)),
                rsig_mas=[float(_robust_sigma(rx)), float(_robust_sigma(ry))],
                err_shift_mas=[float(rx.std() / np.sqrt(len(ii))), float(ry.std() / np.sqrt(len(ii)))],
                shift_mas=[float(shift[0] * 1e3), float(shift[1] * 1e3)],
                C_origin_mas=[float(C[0, 2] * 1e3), float(C[1, 2] * 1e3)],
                # sky-handed (xi east, eta north): rotation positive from North toward East
                rot_arcsec=float(0.5 * (b - c) * RAD2AS), scale_ppm=float(0.5 * (a + e) * 1e6),
                skew_ppm=float(0.5 * (b + c) * 1e6), aniso_ppm=float(0.5 * (a - e) * 1e6), cv_rsig_mas=cv,
                model=model)
    if model == 'shift':
        C = np.array([[1.0, 0.0, shift[0]], [0.0, 1.0, shift[1]]])
    return C, info, pairs


def collate(expos, r):
    """Collate exposures already in a common frame (xym2bar style).

    ``expos``: list of dicts with x, y, m.  A master list grows exposure by
    exposure (positions not within ``r`` of the master start new stars); every
    exposure is then re-matched to the master means, one measurement per star
    per exposure, with a 3-sigma clip when N >= 4.
    """
    mx, my = expos[0]['x'].copy(), expos[0]['y'].copy()
    for e in expos[1:]:
        d, _ = cKDTree(np.c_[mx, my]).query(np.c_[e['x'], e['y']], distance_upper_bound=r)
        new = ~np.isfinite(d)
        mx, my = np.r_[mx, e['x'][new]], np.r_[my, e['y'][new]]
    ne = len(expos)
    for it in range(3):
        t = cKDTree(np.c_[mx, my])
        MX = np.full((len(mx), ne), np.nan)
        MY = np.full((len(mx), ne), np.nan)
        MM = np.full((len(mx), ne), np.nan)
        for ie, e in enumerate(expos):
            d, j = t.query(np.c_[e['x'], e['y']], distance_upper_bound=r)
            keep = _unique_nearest(d, j)
            MX[j[keep], ie], MY[j[keep], ie], MM[j[keep], ie] = e['x'][keep], e['y'][keep], e['m'][keep]
        with np.errstate(invalid='ignore'), warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            n = np.isfinite(MX).sum(1)
            ax, ay = np.nanmean(MX, 1), np.nanmean(MY, 1)
            sx, sy = np.nanstd(MX, 1, ddof=1), np.nanstd(MY, 1, ddof=1)
            clip = (((np.abs(MX - ax[:, None]) > 3 * sx[:, None]) | (np.abs(MY - ay[:, None]) > 3 * sy[:, None]))
                    & (n[:, None] >= 4))
            MX[clip] = np.nan
            MY[clip] = np.nan
            mx, my = np.nanmean(MX, 1), np.nanmean(MY, 1)
        if it < 2:
            ok = np.isfinite(mx)
            mx, my = mx[ok], my[ok]
    with np.errstate(invalid='ignore'), warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        n = np.isfinite(MX).sum(1)
        out = dict(x=np.nanmean(MX, 1), y=np.nanmean(MY, 1), m=np.nanmean(MM, 1), n=n,
                   xsig=np.nanstd(MX, 1, ddof=1), ysig=np.nanstd(MY, 1, ddof=1))
    good = n >= 1
    return {k: v[good] for k, v in out.items()}


def file_sha1(path, chunk=1 << 22):
    h = hashlib.sha1()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(chunk), b''):
            h.update(block)
    return h.hexdigest()


def read_reference(path, mag_min, mag_max, parity=None):
    with fits.open(path) as h:
        d = h[1].data
        ra, dec, mag = (np.asarray(d[c], float) for c in ('RA', 'DEC', 'MAG'))
        idx = np.asarray(d['IDX'], np.int64) if 'IDX' in d.columns.names else np.arange(len(ra))
        epoch = h[1].header.get('EPOCH')
    s = np.isfinite(ra) & np.isfinite(dec) & (mag > mag_min) & (mag < mag_max)
    if parity is not None:
        s &= (idx % 2) == (0 if parity == 'even' else 1)
    return dict(ra=ra[s], dec=dec[s], mag=mag[s], idx=idx[s], epoch=epoch, file=os.path.abspath(path),
                sha1=file_sha1(path))


def read_frame(path, qmax):
    with fits.open(path, memmap=True) as h:
        d = h[1].data
        ra = np.asarray(d['skycoord_centroid.ra'], float)
        dec = np.asarray(d['skycoord_centroid.dec'], float)
        flux = np.asarray(d['flux_fit'], float)
        q = np.asarray(d['qfit'], float)
        flags = np.asarray(d['flags'], int)
    s = np.isfinite(ra) & np.isfinite(dec) & (flux > 0) & np.isfinite(q) & (q < qmax)
    return dict(ra=ra[s], dec=dec[s], m=-2.5 * np.log10(flux[s]), q=q[s], flags=flags[s])


def _tie_candidates(F, flog, tie_qmax, tie_qpct, min_n):
    """Indices of the frame's tie stars (clean fits below the qfit cut); updates ``flog``."""
    # Exposures with degraded PSFs (smear, o071 exp 6 / o072 exp 5-6) have few rows below the nominal
    # qfit cut, so the cut rises to the frame's tie_qpct percentile.
    clean = F['flags'] == 0
    qcut = max(tie_qmax, float(np.percentile(F['q'][clean], tie_qpct))) if clean.any() else tie_qmax
    cand = np.flatnonzero((F['q'] < qcut) & clean)
    flog.update(qcut=qcut, n_cand=int(len(cand)), q_median=float(np.median(F['q'])))
    if len(cand) < min_n:
        raise TieFrameError(f'only {len(cand)} tie candidates')
    return cand


def _frame_bulk(F, cand, ref, rxi, reta, flog):
    """The frame's own density-immune bulk (offset histogram), (dxi, deta) in mas; updates ``flog``."""
    fx, fy = F['xi'][cand], F['eta'][cand]
    near = np.flatnonzero((rxi > fx.min() - BULK_REF_MARGIN_ARCSEC) & (rxi < fx.max() + BULK_REF_MARGIN_ARCSEC)
                          & (reta > fy.min() - BULK_REF_MARGIN_ARCSEC) & (reta < fy.max() + BULK_REF_MARGIN_ARCSEC))
    sub = cand
    if len(cand) > BULK_NMAX:
        sub = np.sort(np.random.default_rng(0).choice(cand, BULK_NMAX, replace=False))
    bulk = measure_bulk(F['ra'][sub], F['dec'][sub], ref['ra'][near], ref['dec'][near], context=flog['file'])
    flog.update(bulk_hist_mas=[float(bulk['dra']), float(bulk['ddec'])], bulk_contrast=float(bulk['contrast']),
                bulk_window_arcsec=float(bulk['window_arcsec']), bulk_swept=bool(bulk['swept']))
    return np.array([bulk['dra'], bulk['ddec']], float)


def sibling_seed(det, siblings, min_n=SIBLING_MIN, max_spread_mas=SIBLING_SPREAD_MAS):
    """Bulk seed (mas) for a frame whose own histogram was refused, from tied detectors of its exposure.

    ``siblings``: (det, shift_mas) of the OTHER detectors of the same exposure whose histogram-seeded
    tie succeeded.  The detectors of ``det``'s own module are used when there are >= ``min_n`` of them
    (a per-module offsets-table row moves a module as a whole), else every sibling of the exposure.
    Returns (seed_mas, info); raises TieFrameError for too few siblings or a spread > ``max_spread_mas``.
    """
    same = [(d, s) for d, s in siblings if d[:4] == det[:4]]
    use, scope = (same, 'module') if len(same) >= min_n else (list(siblings), 'exposure')
    if len(use) < min_n:
        raise TieFrameError(f'{len(use)} tied sibling detector(s) in the exposure, need {min_n}')
    s = np.array([x[1] for x in use], float)
    med = np.median(s, axis=0)
    spread = float(np.max(np.hypot(*(s - med).T)))
    if spread > max_spread_mas:
        raise TieFrameError(f'the {len(use)} tied sibling detectors ({scope}) spread {spread:.1f} mas about their '
                            f'median shift, > {max_spread_mas} mas: not one pointing')
    return med, dict(bulk_source=f'siblings_{scope}', bulk_sibling_dets=[x[0] for x in use],
                     bulk_sibling_spread_mas=spread, bulk_seed_sibling_mas=[float(med[0]), float(med[1])])


def _tie_frames(frames, ref, rxi, reta, rb, tree, tie_qmax, tie_qpct, min_n, model, sibling_seeding=True):
    """Tie every frame of one tile to the reference.

    ``frames``: list of (exposure_key, det, F, flog), ``F`` a frame dict with ra, dec, xi, eta, q,
    flags.  Pass 1 seeds each frame's same-star fit from its own bulk histogram.  Pass 2 seeds the
    frames whose histogram was refused from their exposure's pass-1 ties (``sibling_seed``); only
    histogram-seeded siblings count, so a seed never rests on another seed.  Returns a list of
    (C, info), or None where the frame was refused (its ``flog`` then has ok=False and the error).
    """
    n = len(frames)
    out, cands, refused_bulk = [None] * n, [None] * n, {}
    for i, (_, _, F, flog) in enumerate(frames):
        try:
            cands[i] = _tie_candidates(F, flog, tie_qmax, tie_qpct, min_n)
        except TieFrameError as err:
            flog.update(ok=False, error=str(err))
            continue
        try:
            seed = _frame_bulk(F, cands[i], ref, rxi, reta, flog)
        except TieFrameError as err:
            refused_bulk[i] = str(err)
            continue
        flog['bulk_source'] = 'histogram'
        try:
            C, info, _ = tie_frame(F['xi'][cands[i]], F['eta'][cands[i]], rxi[rb], reta[rb], tree, seed / 1e3,
                                   min_n=min_n, model=model)
        except TieFrameError as err:
            flog.update(ok=False, error=str(err))
            continue
        out[i] = (C, info)
    hist_tied = [j for j in range(n) if out[j] is not None]
    for i, refusal in refused_bulk.items():
        key, det, F, flog = frames[i]
        flog['bulk_refused'] = refusal
        if not sibling_seeding:
            flog.update(ok=False, error=refusal)
            continue
        sibs = [(frames[j][1], out[j][1]['shift_mas']) for j in hist_tied if j != i and frames[j][0] == key]
        try:
            seed, sinfo = sibling_seed(det, sibs)
            flog.update(**sinfo)
            C, info, _ = tie_frame(F['xi'][cands[i]], F['eta'][cands[i]], rxi[rb], reta[rb], tree, seed / 1e3,
                                   min_n=min_n, model=model)
        except TieFrameError as err:
            flog.update(ok=False, error=f'{refusal}; sibling seed: {err}')
            continue
        out[i] = (C, info)
    return out


def _reference_tree(ref, frames_xieta, ra0, dec0):
    """Reference tangent coordinates, the indices inside the frames' footprint (+1") and their KD-tree."""
    rxi, reta = tangent_arcsec(ref['ra'], ref['dec'], ra0, dec0)
    box = np.zeros(len(rxi), bool)
    for xi, eta in frames_xieta:
        box |= ((rxi > xi.min() - 1) & (rxi < xi.max() + 1) & (reta > eta.min() - 1) & (reta < eta.max() + 1))
    rb = np.flatnonzero(box)
    return rxi, reta, rb, cKDTree(np.c_[rxi[rb], reta[rb]])


def regenerated_crf(crf_dir, crf, catalog=''):
    """The crf in ``crf_dir`` that is the same frame (exposure+detector) and tile as ``crf``.

    Matched on the frame stem and the ``_o<obs>_crf.fits`` tail, not the whole name: the lineage token
    between them follows the field's destreak policy at reduction time (gc-treasury F480M was reduced as
    ``_destreak_`` and is ``_align_`` since #1271).  Exactly one match is required; none (the frame was not
    regenerated) or two (both lineages on disk) is an error.
    """
    from jwst_gc_pipeline.reduction.roman_tie_wcs import frame_key

    base = os.path.basename(crf)
    tail = re.search(r'_o\d{3}_crf\.fits$', base)
    if tail is None:
        raise ValueError(f'{catalog}: FILENAME {base} does not end in _o<obs>_crf.fits')
    hits = sorted(glob.glob(os.path.join(crf_dir, f'{frame_key(base)}_*{tail.group(0)}')))
    if len(hits) != 1:
        raise FileNotFoundError(f'{catalog}: {len(hits)} regenerated crf for {base} in --crf-dir {crf_dir} '
                                f'({[os.path.basename(h) for h in hits]}); regenerate every frame of the tile '
                                f'(once, one lineage) before measuring its Roman maps')
    return hits[0]


def wcs_table_rows(tile, paths, ref, filt, tie_qmax=0.1, tie_qpct=20.0, keep_qmax=1.0, min_n=50, crf_dir=None,
                   sibling_seeding=True):
    """Per-frame Roman maps for the IMAGE-level tie (``reduction.roman_tie_wcs``).

    Positions come from each frame's CURRENT crf GWCS (the catalogue's FILENAME) at the catalogue's
    (x_fit, y_fit), not from the catalogue's stored sky columns, so the map and the WCS fingerprint
    stored with it describe the same WCS.  Returns (rows, frame_log).

    ``crf_dir``: evaluate the pixel positions through the SAME FRAME's crf in this directory
    (:func:`regenerated_crf`) instead of the catalogue's FILENAME.  The map has to be measured on the WCS the tie will be applied on top
    of, and ``roman_tie_wcs`` refuses any frame whose WCS misses the stored fingerprint by more than
    ``FP_TOL_MAS``.  A catalogue made on frames that have since been regenerated from _cal (newer
    offsets table, roll row, code) therefore needs the regenerated crf here: the pixel positions carry
    over (same detector pixels), the WCS does not.  ``cat_vs_crf_mas`` then reports how far the
    regenerated WCS moved the catalogue's stars.  A missing or ambiguous regenerated crf is an error.

    ``sibling_seeding``: a frame whose own bulk histogram is refused is seeded from the tied detectors
    of its exposure (:func:`sibling_seed`); each row's ``bulk_source`` says which seed it used.
    """
    from jwst.datamodels import ImageModel
    from jwst_gc_pipeline.reduction.roman_tie_wcs import fingerprint, fingerprint_pixels, frame_key

    frames = []
    for p in sorted(paths):
        meta = parse_frame_name(os.path.basename(p))
        with fits.open(p, memmap=True) as h:
            d = h[1].data
            crf = os.path.normpath(h[1].header['FILENAME'])
            if crf_dir is not None:
                crf = regenerated_crf(crf_dir, crf, p)
            x, y = np.asarray(d['x_fit'], float), np.asarray(d['y_fit'], float)
            flux, q, flags = np.asarray(d['flux_fit'], float), np.asarray(d['qfit'], float), np.asarray(d['flags'], int)
            rac = np.asarray(d['skycoord_centroid.ra'], float)
            decc = np.asarray(d['skycoord_centroid.dec'], float)
        s = np.isfinite(x) & np.isfinite(y) & (flux > 0) & np.isfinite(q) & (q < keep_qmax)
        with ImageModel(crf) as m:
            w = m.meta.wcs
            shape = m.data.shape
        ra, dec = (np.asarray(v, float) for v in w(x[s], y[s]))
        # fits off the GWCS bounding box evaluate to NaN; one NaN would void every min/max footprint cut below
        fin = np.isfinite(ra) & np.isfinite(dec)
        s = np.flatnonzero(s)[fin]
        ra, dec = ra[fin], dec[fin]
        ok = np.isfinite(rac[s]) & np.isfinite(decc[s])
        cat_dev = float(np.max(np.hypot((ra[ok] - rac[s][ok]) * np.cos(np.radians(dec[ok])), dec[ok] - decc[s][ok])) * 3.6e6) \
            if ok.any() else float('nan')
        # the per-frame catalogues are re-made in place by later cataloguing runs: record which file was read
        cat_mtime = datetime.datetime.fromtimestamp(os.stat(p).st_mtime, datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
        frames.append(dict(meta=meta, path=p, crf=crf, wcs=w, shape=shape, cat_vs_crf_mas=cat_dev, catalog_mtime=cat_mtime,
                           F=dict(ra=ra, dec=dec, m=-2.5 * np.log10(flux[s]), q=q[s], flags=flags[s])))
    ra0 = float(np.median(np.concatenate([f['F']['ra'] for f in frames])))
    dec0 = float(np.median(np.concatenate([f['F']['dec'] for f in frames])))
    for f in frames:
        f['F']['xi'], f['F']['eta'] = tangent_arcsec(f['F']['ra'], f['F']['dec'], ra0, dec0)
    rxi, reta, rb, tree = _reference_tree(ref, [(f['F']['xi'], f['F']['eta']) for f in frames], ra0, dec0)
    items = []
    for f in frames:
        meta = f['meta']
        flog = dict(file=os.path.basename(f['path']), crf=os.path.basename(f['crf']), exp=meta['exp'], det=meta['det'],
                    n_rows=int(len(f['F']['xi'])), cat_vs_crf_mas=f['cat_vs_crf_mas'], catalog_mtime=f['catalog_mtime'])
        items.append(((meta['visit'], meta['exp']), meta['det'], f['F'], flog))
    ties = _tie_frames(items, ref, rxi, reta, rb, tree, tie_qmax, tie_qpct, min_n, 'linear',
                       sibling_seeding=sibling_seeding)
    rows, flogs = [], []
    for f, (_, _, _, flog), tie in zip(frames, items, ties):
        meta = f['meta']
        if tie is None:
            flogs.append(flog)
            continue
        C, info = tie
        fpx, fpy = fingerprint_pixels(f['shape'])
        fra, fdec = fingerprint(f['wcs'], fpx, fpy)
        rows.append(dict(frame=frame_key(f['crf']), tile=tile, filter=filt, det=meta['det'], visit=meta['visit'],
                         exp=meta['exp'], ra0=ra0, dec0=dec0,
                         c11=C[0, 0], c12=C[0, 1], c13=C[0, 2], c21=C[1, 0], c22=C[1, 1], c23=C[1, 2],
                         n=int(info['n_used']), rsig_mas=float(max(info['rsig_mas'])),
                         shift_x_mas=info['shift_mas'][0], shift_y_mas=info['shift_mas'][1],
                         rot_arcsec=info['rot_arcsec'], scale_ppm=info['scale_ppm'],
                         corner_err_mas=info['corner_err_mas'], n_quad_min=info['n_quad_min'],
                         fp_x=fpx, fp_y=fpy, fp_ra=fra, fp_dec=fdec,
                         catalog=os.path.basename(f['path']), crf=os.path.basename(f['crf']),
                         cat_vs_crf_mas=f['cat_vs_crf_mas'], bulk_source=flog['bulk_source'],
                         catalog_mtime=f['catalog_mtime']))
        flog.update(ok=True, **{k: info[k] for k in ('n_used', 'rsig_mas', 'shift_mas', 'rot_arcsec', 'scale_ppm',
                                                      'corner_err_mas', 'n_quad_min')})
        flogs.append(flog)
    return rows, flogs


def run_tile(tile, paths, ref, out_dir, tie_qmax=0.1, tie_qpct=20.0, keep_qmax=1.0, collate_r=0.03, min_n=50,
             model='linear', sibling_seeding=True):
    frames = []
    for p in sorted(paths):
        meta = parse_frame_name(os.path.basename(p))
        frames.append((meta, p, read_frame(p, keep_qmax)))
    ra0 = float(np.median(np.concatenate([f[2]['ra'] for f in frames])))
    dec0 = float(np.median(np.concatenate([f[2]['dec'] for f in frames])))
    log = dict(tile=tile, ra0=ra0, dec0=dec0, reference=ref['file'], reference_sha1=ref.get('sha1'),
               ref_epoch=ref['epoch'], model=model, tie_qmax=tie_qmax, tie_qpct=tie_qpct, keep_qmax=keep_qmax,
               collate_r_arcsec=collate_r, sibling_seeding=sibling_seeding, frames=[])
    for meta, p, F in frames:
        F['xi'], F['eta'] = tangent_arcsec(F['ra'], F['dec'], ra0, dec0)
    rxi, reta, rb, tree = _reference_tree(ref, [(F['xi'], F['eta']) for _, _, F in frames], ra0, dec0)
    items = [((meta['visit'], meta['exp']), meta['det'], F,
              dict(file=os.path.basename(p), exp=meta['exp'], det=meta['det'], n_rows=int(len(F['xi']))))
             for meta, p, F in frames]
    ties = _tie_frames(items, ref, rxi, reta, rb, tree, tie_qmax, tie_qpct, min_n, model,
                       sibling_seeding=sibling_seeding)
    by_exp = {}
    for (meta, p, F), (_, _, _, flog), tie in zip(frames, items, ties):
        if tie is not None:
            C, info = tie
            flog.update(ok=True, C=C.tolist(), **info)
            X, Y = apply_linear(C, F['xi'], F['eta'])
        else:
            X = Y = None
        log['frames'].append(flog)
        e = by_exp.setdefault(meta['exp'], {'raw': [], 'tied': []})
        e['raw'].append(dict(x=F['xi'], y=F['eta'], m=F['m']))
        if X is not None:
            e['tied'].append(dict(x=X, y=Y, m=F['m']))
    out = {}
    for kind in ('raw', 'tied'):
        expos = []
        for exp in sorted(by_exp):
            parts = by_exp[exp][kind]
            if parts:
                expos.append({k: np.concatenate([p[k] for p in parts]) for k in ('x', 'y', 'm')})
        col = collate(expos, collate_r)
        ra, dec = untangent_arcsec(col['x'], col['y'], ra0, dec0)
        out.update({f'{kind}_{k}': v for k, v in col.items()})
        out[f'{kind}_ra'], out[f'{kind}_dec'] = ra, dec
        log[f'{kind}_n_exposures'] = len(expos)
        log[f'{kind}_n_stars'] = int(len(col['x']))
    np.savez(os.path.join(out_dir, f'roman_frame_tie_{tile}.npz'), **out)
    with open(os.path.join(out_dir, f'roman_frame_tie_{tile}.json'), 'w') as fh:
        json.dump(log, fh, indent=1)
    return log


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--catalog-dir', required=True)
    ap.add_argument('--filter', default='f212n')
    ap.add_argument('--stage', default=DEFAULT_STAGE)
    ap.add_argument('--tiles', required=True, help='comma-separated, e.g. o063,o064')
    ap.add_argument('--reference', required=True, help='FITS table with RA, DEC, MAG (and optional IDX)')
    ap.add_argument('--ref-mag-min', type=float, default=-9.6)
    ap.add_argument('--ref-mag-max', type=float, default=-6.0)
    ap.add_argument('--ref-parity', choices=['even', 'odd'], default=None,
                    help='use only reference rows with even/odd IDX (hold-out tests)')
    ap.add_argument('--out-dir', help='catalogue mode: directory for the tied/raw collations')
    ap.add_argument('--wcs-table', help='image mode: write the per-frame map table for reduction.roman_tie_wcs '
                                        'to this ECSV (refuses to overwrite) instead of collating catalogues')
    ap.add_argument('--crf-dir', help='image mode: measure on the same frame\'s crf in this directory (frames '
                                      'regenerated from _cal since the catalogues were made), not the '
                                      "catalogue's FILENAME")
    ap.add_argument('--tie-qmax', type=float, default=0.1)
    ap.add_argument('--collate-r', type=float, default=0.03, help='arcsec')
    ap.add_argument('--model', choices=['linear', 'shift'], default='linear',
                    help='per-frame map applied: 6-parameter linear, or translation only')
    ap.add_argument('--no-sibling-seed', dest='sibling_seed', action='store_false',
                    help='refuse a frame whose own bulk histogram is refused, instead of seeding it from the '
                         'tied detectors of its exposure')
    a = ap.parse_args(argv)
    if (a.out_dir is None) == (a.wcs_table is None):
        ap.error('give exactly one of --out-dir (catalogue mode) or --wcs-table (image mode)')
    if a.crf_dir is not None and a.wcs_table is None:
        ap.error('--crf-dir is image mode only (--wcs-table)')
    if a.wcs_table is not None:
        if a.model != 'linear':
            ap.error('--wcs-table writes 6-parameter maps; --model shift is catalogue-mode only')
        if os.path.exists(a.wcs_table):
            sys.exit(f'{a.wcs_table} exists; refusing to overwrite a Roman-tie table')
    else:
        cat_dir = os.path.realpath(a.catalog_dir)
        out_dir = os.path.realpath(a.out_dir)
        if out_dir == cat_dir or out_dir.startswith(cat_dir + os.sep):
            sys.exit('refusing to write inside the input catalogue directory')
        os.makedirs(out_dir, exist_ok=True)
    ref = read_reference(a.reference, a.ref_mag_min, a.ref_mag_max, a.ref_parity)
    print(f'reference: {len(ref["ra"])} rows from {ref["file"]}', flush=True)
    rows, flogs = [], []
    for tile in a.tiles.split(','):
        paths = glob.glob(os.path.join(a.catalog_dir, f'{a.filter}_nrc*_{tile}_visit*_exp*_{a.stage}.fits'))
        paths = [p for p in paths if parse_frame_name(os.path.basename(p)) is not None]
        if not paths:
            print(f'{tile}: no frames', flush=True)
            continue
        if a.wcs_table is not None:
            tr, tl = wcs_table_rows(tile, paths, ref, a.filter, tie_qmax=a.tie_qmax, crf_dir=a.crf_dir,
                                    sibling_seeding=a.sibling_seed)
            rows += tr
            flogs += [dict(tile=tile, **f) for f in tl]
            print(f'{tile}: {len(tr)}/{len(tl)} frames tied', flush=True)
            continue
        log = run_tile(tile, paths, ref, out_dir, tie_qmax=a.tie_qmax, collate_r=a.collate_r, model=a.model,
                       sibling_seeding=a.sibling_seed)
        ok = [f for f in log['frames'] if f['ok']]
        rs = np.median([np.mean(f['rsig_mas']) for f in ok]) if ok else np.nan
        print(f"{tile}: {len(ok)}/{len(log['frames'])} frames tied, median per-star rsig {rs:.2f} mas, "
              f"{log['tied_n_stars']} collated stars", flush=True)
    if a.wcs_table is not None:
        from astropy.table import Table
        t = Table(rows=rows)
        # reference + reference_sha1 + ref_mag_range are what the astrometry checkpoint re-reads to
        # check ROMTIE frames against the SAME list (astrometry_checkpoint.load_roman_tie_reference)
        t.meta.update(reference=ref['file'], reference_sha1=ref['sha1'], ref_epoch=ref['epoch'],
                      ref_mag_range=[a.ref_mag_min, a.ref_mag_max], sibling_seeding=a.sibling_seed,
                      ref_parity=a.ref_parity, catalog_dir=os.path.realpath(a.catalog_dir), stage=a.stage,
                      crf_dir=os.path.realpath(a.crf_dir) if a.crf_dir else None,
                      filter=a.filter, tie_qmax=a.tie_qmax, map_convention="xi' = c11 xi + c12 eta + c13, "
                      "eta' = c21 xi + c22 eta + c23; arcsec, gnomonic about (ra0, dec0), xi east, eta north",
                      catalog_mtime_range=([min(r['catalog_mtime'] for r in rows), max(r['catalog_mtime'] for r in rows)]
                                           if rows else None),
                      refused=json.loads(json.dumps([f for f in flogs if not f.get('ok')], default=float)))
        t.write(a.wcs_table, format='ascii.ecsv', overwrite=False)
        print(f'{a.wcs_table}: {len(t)} frame maps, {sum(not f.get("ok") for f in flogs)} frames refused', flush=True)


if __name__ == '__main__':
    main()
