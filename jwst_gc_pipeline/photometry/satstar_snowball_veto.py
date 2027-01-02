"""Opt-in veto of single-exposure satstar rows that the other exposures do not see.

A cosmic-ray snowball saturates a few pixels of one exposure.  The satstar
finder seeds on them, the fit of that one exposure returns a bright PSF
(``n_frames_fit`` 1), and ``replace_saturated`` writes the fit into the
merged catalog: it overwrites the daophot row of the fainter star that sits
there, or it is appended as a star of its own.  Every other exposure then
renders that flux at a position where it has none.

With ``SATSTAR_SNOWBALL_VETO_FRAC`` set to a fraction FRAC, a row of the
consolidated satstar catalog is vetoed when all of these hold:

* ``n_frames_fit`` is 1;
* at least one other exposure of the band covers its position.  "Other" means
  any exposure besides the row's ``satstar_expkey`` exposure.  An exposure
  covers the position when it has at least ``MIN_COVER_PIXELS`` finite pixels
  within ``CORE_RADIUS_PX`` that carry neither SATURATED nor DO_NOT_USE, or a
  SATURATED pixel there;
* no other covering exposure has a SATURATED pixel within ``CORE_RADIUS_PX``;
* in every other covering exposure, the excess is below
  FRAC x ``PSF_PEAK_FRAC`` x ``flux_fit``.  The excess is the largest SCI value
  within ``CORE_RADIUS_PX``, SATURATED and DO_NOT_USE pixels left out, minus
  the median of the same unflagged pixels in the ``ANNULUS_PX`` annulus (0 when
  the annulus has none).

A row that no other exposure covers is kept: nothing can confirm or refute it.
So is a row without ``n_frames_fit`` or ``satstar_expkey``, and every row when
the band's per-exposure satstar catalogs or their frames cannot be found.

``PSF_PEAK_FRAC`` x ``flux_fit`` stands for the peak pixel that a real star of
that flux puts in an exposure.  On the gc-treasury 10678 e2e7 tiles o105, o118,
o130 and o138, the 3x3 maximum of the landing-exposure satstar model divided
by ``flux_fit`` has a median of 0.100-0.101 per tile in F212N and 0.082-0.083
in F480M.  A row whose landing core is NaN is judged by the other exposures
alone, like every other row.

``replace_saturated`` applies the veto after its position match and before
the faint-replacement guard.  A vetoed row overwrites nothing and is not
appended, so the daophot row it was paired with keeps its own flux and
position and goes through the m7 vetting like any daophot row.  Pairing is
computed with the vetoed rows present, so every other satstar row is paired
exactly as without the switch.

The restored daophot row is tested the same way (``evaluate_restored``), at its
own position, with its own daophot flux as the flux, against the
exposures other than the landing exposure of the vetoed row.  It is removed when
at least one of them covers it, none has a SATURATED core pixel there, and their
largest excess is below FRAC x ``PSF_PEAK_FRAC`` x its flux: the snowball's own
daophot detection.  A restored row that no other exposure covers is kept and
listed in the log.

``flag_near_saturated`` (the cross-band merge) leaves the vetoed rows out of the
satstar positions it flags neighbours of; it reaches the verdict through
``veto_mask``, as ``replace_saturated`` does.

The switch is off in code.  The tested recipe sets
``SATSTAR_SNOWBALL_VETO_FRAC=0.05``.
"""
import os
import re
import glob
from collections import namedtuple

import numpy as np
from astropy.io import fits

#: veto on when set above 0: excess threshold as a fraction of the expected peak
ENV_FRAC = 'SATSTAR_SNOWBALL_VETO_FRAC'

#: expected peak pixel of a star as a fraction of its flux_fit
PSF_PEAK_FRAC = 0.1

#: radius in px of the core in which the excess and SATURATED pixels are read
CORE_RADIUS_PX = 1.5

#: inner and outer radius in px of the background annulus
ANNULUS_PX = (5.0, 9.0)

#: unflagged finite core pixels an exposure needs to cover a position
MIN_COVER_PIXELS = 3

#: JWST DQ bits
DQ_DO_NOT_USE = 1
DQ_SATURATED = 2

#: half-size in px of the stamp read around each position
_HALF = int(np.ceil(ANNULUS_PX[1])) + 1

_PER_EXPOSURE_TAIL = re.compile(r'_m\d+_satstar_catalog\.fits$')

#: per-row outcome of :func:`evaluate`
Verdict = namedtuple('Verdict', 'veto candidate n_other_cover sat_other '
                                'max_excess threshold')

#: one exposure of the band: its frame and its exposure key
Exposure = namedtuple('Exposure', 'frame expkey')


def veto_fraction():
    """``None`` when the veto is off, else FRAC.

    ``SATSTAR_SNOWBALL_VETO_FRAC`` unset, blank or 0 is off, the default.  A
    value that is not a finite number in [0, 1] raises ``ValueError`` naming the
    variable.
    """
    raw = os.environ.get(ENV_FRAC, '')
    if not raw.strip():
        return None
    try:
        value = float(raw)
    except ValueError:
        value = np.nan
    if not (np.isfinite(value) and 0.0 <= value <= 1.0):
        raise ValueError(f"{ENV_FRAC}={raw!r}: expected a number in [0, 1] "
                         f"(0 or blank: off)")
    return None if value == 0.0 else value


def core_excess(sci, dq, x, y):
    """``(covers, sat_core, excess)`` of one exposure at detector pixel ``(x, y)``.

    ``sci`` and ``dq`` are the exposure's full 2-D arrays (``dq`` integer).  The
    stamp is centred on the rounded position, radii are measured from the
    position itself, and pixels outside the array count as NaN with no flag.
    ``excess`` is ``None`` when the core has no finite unflagged pixel.
    """
    ny, nx = sci.shape
    jx, jy = int(round(float(x))), int(round(float(y)))
    size = 2 * _HALF + 1
    s_sci = np.full((size, size), np.nan)
    s_dq = np.zeros((size, size), dtype=np.int64)
    x0, x1 = max(jx - _HALF, 0), min(jx + _HALF + 1, nx)
    y0, y1 = max(jy - _HALF, 0), min(jy + _HALF + 1, ny)
    if x1 > x0 and y1 > y0:
        sy, sx = y0 - (jy - _HALF), x0 - (jx - _HALF)
        s_sci[sy:sy + (y1 - y0), sx:sx + (x1 - x0)] = sci[y0:y1, x0:x1]
        s_dq[sy:sy + (y1 - y0), sx:sx + (x1 - x0)] = dq[y0:y1, x0:x1]
    yy, xx = np.mgrid[-_HALF:_HALF + 1, -_HALF:_HALF + 1]
    rr = np.hypot(xx - (float(x) - jx), yy - (float(y) - jy))
    core = rr <= CORE_RADIUS_PX
    flagged = (s_dq & (DQ_SATURATED | DQ_DO_NOT_USE)) > 0
    unflagged = np.where(flagged, np.nan, s_sci)
    n_unflagged = int(np.isfinite(unflagged[core]).sum())
    sat_core = bool(((s_dq[core] & DQ_SATURATED) > 0).any())
    covers = (n_unflagged >= MIN_COVER_PIXELS) or sat_core
    if n_unflagged == 0:
        return covers, sat_core, None
    ann = unflagged[(rr >= ANNULUS_PX[0]) & (rr <= ANNULUS_PX[1])]
    ann = ann[np.isfinite(ann)]
    level = float(np.median(ann)) if ann.size else 0.0
    return covers, sat_core, float(np.nanmax(unflagged[core]) - level)


def band_exposures(filtername, basepath, target=None, proposal_id=None,
                   field=None, phase=None, frame_variants=None):
    """The exposures whose per-exposure satstar catalogs ``load_satstar_catalog``
    reads for this band, as ``(exposures, n_without_frame)``.

    The file selection repeats ``load_satstar_catalog``'s: the ``*_m<N>_satstar_catalog.fits``
    files of ``<basepath>/<FILTER>/pipeline``, scoped to the observation and
    reduced to one phase and frame variant per exposure.  Each file gives its
    frame (``frame_path_for_satstar_catalog``) and exposure key
    (``satstar_exposure_key``); files whose frame is not on disk are counted in
    ``n_without_frame``.  ``([], 0)`` when the merge reads a primary satstar
    catalog, which has no per-exposure files (checked only when ``target`` is
    given).
    """
    from jwst_gc_pipeline.photometry import merge_catalogs as mc
    from jwst_gc_pipeline.photometry.satstar_phase_selection import (
        select_satstar_phase_files)
    from jwst_gc_pipeline.photometry.satstar_wcs_refresh import (
        frame_path_for_satstar_catalog)
    if target is not None and mc._primary_satstar_catalog_path(
            filtername, target, basepath, proposal_id, field) is not None:
        return [], 0
    obs_scope = mc.satstar_obs_scope(proposal_id, field)
    files = sorted(glob.glob(
        f'{basepath}/{filtername.upper()}/pipeline/*satstar_catalog.fits'))
    if obs_scope:
        files = [f for f in files
                 if mc.satstar_catalog_in_observation(f, proposal_id, obs_scope)]
    files = [f for f in files if _PER_EXPOSURE_TAIL.search(os.path.basename(f))]
    files, _report = select_satstar_phase_files(files, phase=phase,
                                                frame_variants=frame_variants)
    exposures, missing, seen = [], 0, set()
    for path in files:
        frame = frame_path_for_satstar_catalog(path)
        if frame is None:
            missing += 1
            continue
        if frame in seen:
            continue
        seen.add(frame)
        exposures.append(Exposure(frame, mc.satstar_exposure_key(path)))
    return exposures, missing


def _column(table, name, default):
    if name not in table.colnames:
        return None
    col = table[name]
    if hasattr(col, 'filled'):
        col = col.filled(default)
    return np.asarray(col)


def evaluate(satstar_cat, exposures, frac, peak_frac=PSF_PEAK_FRAC,
             read_exposure=None):
    """Per-row ``Verdict`` arrays for ``satstar_cat`` (a consolidated satstar table).

    ``exposures`` is a list of ``Exposure``.  ``read_exposure(frame)`` returns
    ``(wcs, sci, dq)``; the default opens the frame and reads its ``SCI`` and
    ``DQ`` extensions and its GWCS (``frame_wcs``).  Frames are read only when a
    candidate row (``n_frames_fit`` 1, finite position, finite positive
    ``flux_fit``, exposure key known) exists.
    """
    n = len(satstar_cat)
    blank = Verdict(np.zeros(n, bool), np.zeros(n, bool), np.zeros(n, int),
                    np.zeros(n, bool), np.full(n, np.nan), np.full(n, np.nan))
    nfit = _column(satstar_cat, 'n_frames_fit', 0)
    expkey = _column(satstar_cat, 'satstar_expkey', '')
    if nfit is None or expkey is None or n == 0 or frac is None:
        return blank
    flux = np.asarray(_column(satstar_cat, 'flux_fit', np.nan), dtype=float)
    sky = satstar_cat['skycoord_fit']
    ra = np.asarray(sky.ra.deg, dtype=float)
    dec = np.asarray(sky.dec.deg, dtype=float)
    expkey = np.asarray(expkey).astype(str)
    candidate = ((np.nan_to_num(np.asarray(nfit, dtype=float)) == 1)
                 & np.isfinite(ra) & np.isfinite(dec)
                 & np.isfinite(flux) & (flux > 0) & (np.char.str_len(expkey) > 0))
    threshold = np.where(candidate, frac * peak_frac * flux, np.nan)
    n_other_cover, sat_other, max_excess = _other_exposures(
        ra, dec, expkey, candidate, exposures, read_exposure)
    veto = (candidate & (n_other_cover >= 1) & ~sat_other
            & np.isfinite(max_excess) & (max_excess < threshold))
    return Verdict(veto, candidate, n_other_cover, sat_other, max_excess,
                   threshold)


def _other_exposures(ra, dec, expkey, rows, exposures, read_exposure=None):
    """``(n_other_cover, sat_other, max_excess)`` at the positions where ``rows``.

    For each selected position, the exposures of ``exposures`` other than the
    one whose key is ``expkey`` of that position: how many cover it, whether
    one has a SATURATED core pixel there, and the largest ``core_excess`` of
    those without one (NaN when none has an excess).  Frames are read only when
    a position is selected.
    """
    n = len(ra)
    n_other_cover = np.zeros(n, int)
    sat_other = np.zeros(n, bool)
    max_excess = np.full(n, np.nan)
    idx = np.nonzero(rows)[0]
    if len(idx) == 0 or not exposures:
        return n_other_cover, sat_other, max_excess
    if read_exposure is None:
        read_exposure = _read_exposure
    for exp in exposures:
        wcs, sci, dq = read_exposure(exp.frame)
        ny, nx = sci.shape
        xd, yd = (np.asarray(v, dtype=float)
                  for v in wcs.world_to_pixel_values(ra[idx], dec[idx]))
        inside = (np.isfinite(xd) & np.isfinite(yd)
                  & (xd >= -0.5) & (xd < nx - 0.5)
                  & (yd >= -0.5) & (yd < ny - 0.5)
                  & (expkey[idx] != exp.expkey))
        for k in np.nonzero(inside)[0]:
            covers, sat_core, excess = core_excess(sci, dq, xd[k], yd[k])
            if not covers:
                continue
            row = idx[k]
            n_other_cover[row] += 1
            if sat_core:
                sat_other[row] = True
            elif excess is not None and not (excess <= max_excess[row]):
                max_excess[row] = excess
    return n_other_cover, sat_other, max_excess


#: per-row outcome of :func:`evaluate_restored`
RestoredVerdict = namedtuple('RestoredVerdict', 'drop tested n_other_cover '
                                                'sat_other max_excess threshold')


def evaluate_restored(ra, dec, flux, landing_expkey, exposures, frac,
                      peak_frac=PSF_PEAK_FRAC, read_exposure=None):
    """Cross-exposure test of the daophot rows that vetoed satstar rows give back.

    ``ra``, ``dec`` and ``flux`` are the restored daophot rows' own position and
    flux, and ``landing_expkey`` the ``satstar_expkey`` of the vetoed satstar row
    each was paired with.  The test is the veto's, applied to the restored row:
    it is dropped (``drop``) when at least one exposure other than the landing one
    covers its position, none of them has a SATURATED core pixel there, and their
    largest excess (``core_excess``) is below ``frac`` x ``peak_frac`` x its own
    flux.  A row with no other covering exposure is kept, and so is a row that is
    not ``tested``: non-finite position, non-finite or non-positive flux, or no
    landing key.
    """
    ra = np.atleast_1d(np.asarray(ra, dtype=float))
    dec = np.atleast_1d(np.asarray(dec, dtype=float))
    flux = np.atleast_1d(np.asarray(flux, dtype=float))
    expkey = np.atleast_1d(np.asarray(landing_expkey)).astype(str)
    n = len(ra)
    if frac is None or n == 0:
        return RestoredVerdict(np.zeros(n, bool), np.zeros(n, bool),
                               np.zeros(n, int), np.zeros(n, bool),
                               np.full(n, np.nan), np.full(n, np.nan))
    tested = (np.isfinite(ra) & np.isfinite(dec) & np.isfinite(flux)
              & (flux > 0) & (np.char.str_len(expkey) > 0))
    threshold = np.where(tested, frac * peak_frac * flux, np.nan)
    n_other_cover, sat_other, max_excess = _other_exposures(
        ra, dec, expkey, tested, exposures, read_exposure)
    drop = (tested & (n_other_cover >= 1) & ~sat_other
            & np.isfinite(max_excess) & (max_excess < threshold))
    return RestoredVerdict(drop, tested, n_other_cover, sat_other, max_excess,
                           threshold)


def _read_exposure(frame):
    from jwst_gc_pipeline.frame_wcs import frame_wcs
    with fits.open(frame, memmap=False) as hdul:
        sci = np.asarray(hdul['SCI'].data, dtype=np.float64)
        dq = np.asarray(hdul['DQ'].data).astype(np.int64)
    return frame_wcs(frame), sci, dq


def veto_mask(satstar_cat, filtername, basepath, target=None, proposal_id=None,
              field=None, phase=None, frame_variants=None):
    """``(mask, summary)`` for ``replace_saturated``, or ``(None, None)`` when off.

    ``mask`` marks the rows of ``satstar_cat`` that are vetoed; ``summary`` is a
    dict of counts for the log line, plus the band's ``exposures`` (a list of
    ``Exposure``) for the test of the restored rows (``evaluate_restored``).
    """
    frac = veto_fraction()
    if frac is None:
        return None, None
    exposures, n_missing = band_exposures(
        filtername, basepath, target=target, proposal_id=proposal_id,
        field=field, phase=phase, frame_variants=frame_variants)
    verdict = evaluate(satstar_cat, exposures, frac)
    cand = verdict.candidate
    summary = dict(
        frac=frac, n_rows=len(satstar_cat), n_candidates=int(cand.sum()),
        n_vetoed=int(verdict.veto.sum()),
        n_no_other=int((cand & (verdict.n_other_cover == 0)).sum()),
        n_sat_other=int((cand & verdict.sat_other).sum()),
        n_above=int((cand & (verdict.n_other_cover >= 1) & ~verdict.sat_other
                     & ~verdict.veto).sum()),
        n_exposures=len(exposures), n_missing_frames=n_missing,
        exposures=exposures)
    return verdict.veto, summary


def format_summary(filtername, summary, n_restored, n_not_appended,
                   n_dropped=0, n_unverified=0):
    """The one log line ``replace_saturated`` prints per band.

    ``n_restored`` daophot rows were paired with a vetoed row; ``n_dropped`` of
    them failed the cross-exposure test (``evaluate_restored``) and
    ``n_unverified`` had no other covering exposure and are kept untested.
    """
    s = summary
    return (f"replace_saturated: snowball veto {filtername} "
            f"({ENV_FRAC}={s['frac']:g}, threshold {s['frac']:g} x "
            f"{PSF_PEAK_FRAC:g} x flux_fit): vetoed {s['n_vetoed']} of "
            f"{s['n_candidates']} single-exposure satstar row(s) "
            f"({s['n_rows']} rows in all); {n_restored} daophot row(s) "
            f"restored, {n_dropped} of them dropped (excess in the other "
            f"exposures below {s['frac']:g} x {PSF_PEAK_FRAC:g} x their own "
            f"flux), {n_unverified} kept with no other covering exposure; "
            f"{n_not_appended} row(s) not appended; kept "
            f"{s['n_no_other']} with no other covering exposure, "
            f"{s['n_sat_other']} SATURATED in another exposure, "
            f"{s['n_above']} at or above the threshold; "
            f"{s['n_exposures']} exposure(s) read, "
            f"{s['n_missing_frames']} satstar catalog(s) without a frame")
