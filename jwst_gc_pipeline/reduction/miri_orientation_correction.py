"""In-frame orientation correction for MIRI imaging (default ON), issue #1435.

WHAT IS BEING CORRECTED
-----------------------
Every MIRI imager frame we have measured is rotated against the VIRAC2/Gaia
frame by about +50 to +68 arcsec (+N->E; the sign convention of
``roll_corrections.csv``).  Per-frame and per-tile fits of same-star pairs
against the checkpoint reference catalog give:

* 10678 (F770W, frames carrying the NIRCam-measured field roll): +50.0 +- 0.6"
  over 65 tiles (+68.5" on the unrolled frames);
* 1266 (unrolled): +52.0 +- 2.7";  3571 (unrolled): +60.9 +- 1.3".

The term does not depend on position angle, and all of these frames use
``jwst_miri_distortion_0142``.  It is therefore taken as a property of the
MIRI imager's orientation in the distortion solution or SIAF, not as a
pointing error of one program.  A shift-only tie cannot remove it: a 50"
rotation moves stars by ~16 mas at the frame corners and 15-25 mas at the
edges of a dithered 10678 tile.  It contributes to the +39.6 mas edge cell
(limit 30) that blocks 10678 F770W o042 at m3.

WHAT THIS APPLIES
-----------------
A sky-plane rotation of each frame's GWCS by ``correction_arcsec`` about ONE
pivot shared by every exposure of the visit (per filter): the mean of their
``_cal`` reference points (``RA_REF``/``DEC_REF``).  The rotation is applied
with :func:`roll_correction.roll_adjusted_wcs`, i.e. a roll about the frame's
own reference point plus the shift of that point along the arc about the
pivot, and is verified on a pixel grid before it is written.

WHY THE VISIT PIVOT
-------------------
One rigid rotation of the whole visit keeps every exposure registered to the
others: a star that two exposures put at the same sky position stays at one
position.  The per-exposure offsets that the m2 visit consensus already wrote
into the offsets table therefore stay valid.  Because the pivot is the visit
center, the visit's bulk position does not move either (first order), so the
bulk tie stays valid.  Rotating each exposure about its OWN center would
instead move the dithers relative to each other by theta x dither (about
6 mas for 50" and the 10678 24.8" dither) and need another m2 cycle.
Any error in the pivot position adds a translation of theta x error that is
common to the visit (0.24 mas per arcsec at 50").

The pivot is computed from the ``_cal`` frames on disk beside ``fn`` with
the same ``jwPPPPPOOOVVV`` prefix and FILTER, so every exposure of a visit
gets the same pivot no matter which caller reduces it.  ``RA_REF``/``DEC_REF``
are the commanded reference point, which neither the roll nor the shift
rewrites.

FILTER SCALE (``scale_ppm``)
----------------------------
CRDS selects the MIRI distortion file without looking at the filter, and
filters at 10 um and longer come out too large on the sky against F560W.
Same-dither star-finder centroids on ``_cal`` frames give -558 +- 7 ppm for
F1000W (3571) and -489 +- 11 ppm for F1130W (1266); F770W is +20 ppm.  At
-558 ppm a star 56" from the center is 31 mas off.  A row's ``scale_ppm``
(blank = none) multiplies the frame's scale by ``1 + scale_ppm * 1e-6``.

The scale is a detector property, so it is applied about each frame's OWN
reference point, in the same write as the rotation, and not about the visit
pivot.  Two consequences for a filter that gains a scale:

* the positions that two exposures give one star change by scale x dither
  relative to each other, so per-exposure rows measured on that filter before
  the change are no longer valid;
* the reference point is about 20" from the detector center, so the visit's
  mean position moves by about 11 mas.  Run m2 again for that filter.

WHERE THE VALUE COMES FROM
--------------------------
``miri_orientation_corrections.csv`` next to this module.  Rows match on
(program, observation, visit, filter) with ``*`` wildcards; the most specific
row wins.  The matching row also scopes the value:

* ``distortion_ref``: the frame's ``R_DISTOR`` must match, or the frame is
  refused.  A new distortion delivery may remove or change the term.
* ``carries_roll``: ``yes`` means the value was measured on frames that carry
  their ``roll_corrections.csv`` roll and is the rotation left on top of it;
  ``no`` means unrolled frames.  A frame in the other state is refused.

``MIRI_ORIENTATION_ARCSEC`` overrides the table with one value and no scope
checks (tests, or a deliberate global run).  ``MIRI_ORIENTATION_CORRECTION=0``
turns the correction off.

ORDER AND STATE
---------------
``PipelineMIRI.fix_alignment`` calls :func:`ensure_miri_orientation_before_shift`
after the field roll and before the reference shift.  The reducer copies
``_align.fits`` fresh from ``_cal`` on every run, and this correction is never
written to ``_cal``, so the frame never carries it at that point (a 10678
``_cal`` may already carry the field roll).  A frame that already carries the current value is left
alone; a frame that carries another value, or that already carries
``RAOFFSET`` without the marker, is refused (regenerate it from ``_cal``).
An ``ORNTPEND`` flag makes a crash between the GWCS write and the marker
write fail loud instead of double-rotating.

Keywords written to the SCI header: ``ORNTCORR`` (marker), ``ORNTARC``
(arcsec applied), ``ORNTSCL`` (ppm applied), ``ORNTPVRA``/``ORNTPVDE`` (pivot),
``ORNTPVN`` (frames in the pivot), ``ORNTDIST`` (R_DISTOR the row was measured with), ``ORNTVMAS``
(verification), ``ORNTDATE`` and ``ORNTPEND``.
"""
import copy
import csv
import glob
import os
import time

import numpy as np
from astropy.io import fits

from jwst_gc_pipeline.reduction.fits_wcs_sync import sync_header_to_gwcs
from jwst_gc_pipeline.reduction.roll_correction import (
    MARKER as ROLL_MARKER, _reference_sky, _tangent, _untangent, roll_adjusted_wcs,
    verify_rotation)

__all__ = ['TABLE', 'MARKER', 'PENDING', 'MiriOrientationError', 'correction_enabled',
           'load_table', 'resolve_orientation_row', 'visit_pivot_sky', 'orientation_apply_plan',
           'scaled_wcs',
           'ensure_miri_orientation_before_shift',
           'ORNT_APPLY', 'ORNT_SKIP_CURRENT', 'ORNT_SKIP_NO_ROW']

MARKER = 'ORNTCORR'
PENDING = 'ORNTPEND'
TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     'miri_orientation_corrections.csv')
TABLE_COLUMNS = ('program', 'observation', 'visit', 'filter', 'distortion_ref',
                 'carries_roll', 'correction_arcsec', 'correction_err_arcsec',
                 'scale_ppm', 'reference', 'source')

#: ``orientation_apply_plan`` verdicts.
ORNT_APPLY = 'apply'
ORNT_SKIP_CURRENT = 'skip-current'
ORNT_SKIP_NO_ROW = 'skip-no-row'

ORNT_TOL_ARCSEC = 1e-6
ORNT_TOL_PPM = 1e-3


class MiriOrientationError(RuntimeError):
    """The orientation correction cannot be applied safely to this frame."""


def correction_enabled():
    """``fix_alignment`` applies the correction unless ``MIRI_ORIENTATION_CORRECTION=0``."""
    return os.environ.get('MIRI_ORIENTATION_CORRECTION', '1') != '0'


def _norm_num(v):
    s = str(v).strip()
    return s if s == '*' else f"{int(s):03d}"


def _norm_prog(v):
    s = str(v).strip()
    return s if s == '*' else str(int(s.lstrip('jw') or 0))


def _ref_basename(ref):
    s = str(ref or '').strip()
    return s if s == '*' else os.path.basename(s.replace('crds://', ''))


def load_table(table=TABLE):
    with open(table) as fh:
        rows = list(csv.DictReader(line for line in fh if not line.lstrip().startswith('#')))
    if rows:
        missing = [c for c in TABLE_COLUMNS if c not in rows[0]]
        if missing:
            raise MiriOrientationError(f"{table}: missing column(s) {missing}; "
                                       f"expected {TABLE_COLUMNS}")
    return rows


def resolve_orientation_row(program, observation, visit='*', filtername='*', table=TABLE):
    """The table row (dict) that applies to a frame, or None.

    ``MIRI_ORIENTATION_ARCSEC`` (env) overrides the table with an unscoped row.
    """
    env = os.environ.get('MIRI_ORIENTATION_ARCSEC')
    if env not in (None, ''):
        return dict(correction_arcsec=float(env), distortion_ref='*', carries_roll='*',
                    scale_ppm=0.0, source='MIRI_ORIENTATION_ARCSEC')
    if program in (None, '') or observation in (None, '') or not os.path.exists(table):
        return None
    prog, obs = _norm_prog(program), _norm_num(observation)
    vis = '*' if visit in (None, '', '*') else _norm_num(visit)
    filt = '*' if filtername in (None, '') else str(filtername).strip().upper()
    best, best_rank = None, None
    for row in load_table(table):
        key = (_norm_prog(row['program']), _norm_num(row['observation']),
               _norm_num(row['visit']), row['filter'].strip().upper())
        if any(k not in ('*', v) for k, v in zip(key, (prog, obs, vis, filt))):
            continue
        rank = sum(k == '*' for k in key)
        if best_rank is None or rank < best_rank:
            best, best_rank = dict(row), rank
    if best is not None:
        best['correction_arcsec'] = float(best['correction_arcsec'])
        best['scale_ppm'] = float(best.get('scale_ppm') or 0.0)
    return best


def _visit_prefix(fn):
    return os.path.basename(fn).split('_')[0]          # jwPPPPPOOOVVV


def visit_pivot_sky(fn):
    """Mean reference point (deg) of the visit's ``_cal`` frames of fn's filter.

    Returns ``(ra, dec, n)``.  The mean is taken on unit vectors.  Raises if no
    sibling ``_cal`` is found, since rotating about any other point would move
    the exposures relative to each other.
    """
    filt = fits.getheader(fn, ext=0).get('FILTER')
    prefix = _visit_prefix(fn)
    cals = sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(fn)),
                                         f'{prefix}_*_mirimage_cal.fits')))
    vecs = []
    for cal in cals:
        if fits.getheader(cal, ext=0).get('FILTER') != filt:
            continue
        h = fits.getheader(cal, ext=('SCI', 1))
        ra, dec = np.radians(float(h['RA_REF'])), np.radians(float(h['DEC_REF']))
        vecs.append([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    if not vecs:
        raise MiriOrientationError(
            f"{fn}: no {prefix}_*_mirimage_cal.fits frames with FILTER={filt} beside it; "
            f"the visit pivot cannot be computed. Rotating about any other point would "
            f"move this exposure relative to the rest of its visit.")
    v = np.mean(vecs, axis=0)
    ra = float(np.degrees(np.arctan2(v[1], v[0])) % 360.0)
    dec = float(np.degrees(np.arctan2(v[2], np.hypot(v[0], v[1]))))
    return ra, dec, len(vecs)


def orientation_apply_plan(header0, header, row, fn=''):
    """What :func:`ensure_miri_orientation_before_shift` should do with one frame.

    ``header0``/``header`` are the primary and SCI headers, ``row`` the
    :func:`resolve_orientation_row` result.  Returns ``(verdict, reason)``;
    raises :class:`MiriOrientationError` for a state it will not resolve.
    Kept apart from the file I/O so the policy is testable on bare headers.
    """
    label = fn or 'this frame'
    if header.get(PENDING):
        raise MiriOrientationError(
            f"{label}: pending orientation marker without completion marker -- a previous "
            f"apply crashed mid-write. Regenerate this frame from its _cal.")
    if header.get(MARKER):
        try:
            applied = float(header['ORNTARC'])
        except (KeyError, TypeError, ValueError):
            applied = float('nan')
        if row is None or not np.isfinite(applied):
            raise MiriOrientationError(
                f"{label}: carries {MARKER} (ORNTARC={header.get('ORNTARC')!r}) but "
                f"miri_orientation_corrections.csv has no row for it. Regenerate it from _cal.")
        scaled, scale = float(header.get('ORNTSCL', 0.0)), row.get('scale_ppm', 0.0)
        if (abs(applied - row['correction_arcsec']) <= ORNT_TOL_ARCSEC
                and abs(scaled - scale) <= ORNT_TOL_PPM):
            return ORNT_SKIP_CURRENT, f'already carries {applied:+.3f}", {scaled:+.0f} ppm'
        raise MiriOrientationError(
            f"{label}: carries {applied:+.3f}\" and {scaled:+.0f} ppm but the table says "
            f"{row['correction_arcsec']:+.3f}\" and {scale:+.0f} ppm. Regenerate it from "
            f"_cal (the MIRI reducer does, on every run).")
    if row is None:
        return ORNT_SKIP_NO_ROW, 'no orientation row'
    if 'RAOFFSET' in header:
        raise MiriOrientationError(
            f"{label}: already shifted (RAOFFSET={header['RAOFFSET']}) without the "
            f"orientation correction; the rotation must come before the shift. "
            f"Regenerate it from _cal.")
    want = _ref_basename(row.get('distortion_ref', '*'))
    have = _ref_basename(header0.get('R_DISTOR'))
    if want != '*' and have != want:
        raise MiriOrientationError(
            f"{label}: R_DISTOR={have or 'missing'} but the orientation row "
            f"({row['correction_arcsec']:+.1f}\") was measured with {want}. Re-measure "
            f"(#1435) and add a row, or set MIRI_ORIENTATION_CORRECTION=0 with a reason.")
    rolled = bool(header.get(ROLL_MARKER)) and float(header.get('ROLLARC', 0.0) or 0.0) != 0.0
    needs = str(row.get('carries_roll', '*')).strip().lower()
    if needs in ('yes', 'no') and rolled != (needs == 'yes'):
        raise MiriOrientationError(
            f"{label}: the orientation row was measured on "
            f"{'rolled' if needs == 'yes' else 'unrolled'} frames but this frame "
            f"{'carries a roll' if rolled else 'carries no roll'} "
            f"(ROLLARC={header.get('ROLLARC')!r}); the value would be off by the roll. "
            f"Check ROLL_CORRECTION and roll_corrections.csv.")
    return ORNT_APPLY, (f'{row["correction_arcsec"]:+.3f}", {row.get("scale_ppm", 0.0):+.0f} ppm '
                        f'({row.get("source", "")})')


def scaled_wcs(wcs, scale_ppm, shape, tol_mas=0.5):
    """``wcs`` scaled by ``1 + scale_ppm * 1e-6`` about the frame's own reference point.

    Returns ``(new_wcs, worst_mas)``; raises if the change is not that scaling
    to ``tol_mas`` on a pixel grid.
    """
    from jwst.tweakreg.utils import adjust_wcs
    factor = 1.0 + scale_ppm * 1e-6
    ww = adjust_wcs(wcs, scale_factor=factor)
    ra0, dec0 = _reference_sky(wcs)
    yy, xx = np.mgrid[0:shape[0]:max(shape[0] // 8, 1), 0:shape[1]:max(shape[1] // 8, 1)]
    before, after = (np.array(w(xx.ravel(), yy.ravel())) for w in (wcs, ww))
    good = np.isfinite(before).all(axis=0) & np.isfinite(after).all(axis=0)
    xi, eta = _tangent(*before[:, good], ra0, dec0)
    ra, dec = _untangent(xi * factor, eta * factor, ra0, dec0)
    dev = np.hypot((after[0, good] - ra) * np.cos(np.radians(dec)), after[1, good] - dec) * 3.6e6
    worst = float(np.max(dev)) if dev.size else np.inf
    if not worst <= tol_mas:
        raise MiriOrientationError(
            f"scale verification failed: the applied change deviates from {scale_ppm:+.0f} ppm "
            f"about the reference point by up to {worst:.3f} mas (tolerance {tol_mas} mas); "
            f"NOT writing.")
    return ww, worst


def _write_orientation(fn, angle, pivot, npivot, row):
    with fits.open(fn, mode='update') as hdul:
        hdul['SCI'].header[PENDING] = (True, 'MIRI orientation apply in progress')

    from jwst.datamodels import ImageModel
    fa = ImageModel(fn)
    wcsobj = fa.meta.wcs
    ww, (dra, ddec), _ = roll_adjusted_wcs(wcsobj, angle, pivot=pivot)
    worst = verify_rotation(wcsobj, ww, fa.data.shape, pivot, angle)
    scale = float(row.get('scale_ppm', 0.0))
    if scale:
        ww, worst_scale = scaled_wcs(ww, scale, fa.data.shape)
        worst = max(worst, worst_scale)
    fa.meta.oldwcs = copy.copy(wcsobj)
    fa.meta.wcs = ww
    fa.save(fn, overwrite=True)

    with fits.open(fn) as hdul:
        h = hdul['SCI'].header
        sip_max, _ = sync_header_to_gwcs(h, ww, fa.data.shape, label=os.path.basename(fn))
        h['SIPGWMAX'] = (sip_max, '[mas] max FITS/SIP vs GWCS disagreement')
        h[MARKER] = (True, 'MIRI orientation correction applied (#1435)')
        h['ORNTARC'] = (float(angle), '[arcsec] orientation rotation applied, +N->E')
        h['ORNTSCL'] = (scale, '[ppm] filter scale applied about the ref point')
        h['ORNTPVRA'] = (pivot[0], '[deg] pivot RA (visit mean MIRI ref point)')
        h['ORNTPVDE'] = (pivot[1], '[deg] pivot Dec (visit mean MIRI ref point)')
        h['ORNTPVN'] = (int(npivot), '_cal frames averaged for the pivot')
        h['ORNTDIST'] = (_ref_basename(row.get('distortion_ref', '*')), 'R_DISTOR of the row')
        h['ORNTVMAS'] = (worst, '[mas] max deviation from the intended change')
        h['ORNTDATE'] = (time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'UTC applied')
        h[PENDING] = (False, 'MIRI orientation apply completed')
        hdul.writeto(fn, overwrite=True)
    return dra, ddec, worst


_DISABLED_REPORTED = set()


def ensure_miri_orientation_before_shift(fn, verbose=True):
    """Rotate an unshifted MIRI frame by its table orientation about the visit pivot.

    Returns the verdict (``ORNT_*``), or None when the correction is turned off
    or the frame is not a MIRI frame.
    """
    hdr0 = fits.getheader(fn, ext=0)
    if str(hdr0.get('INSTRUME', '')).strip().upper() != 'MIRI':
        return None
    program, observation = hdr0.get('PROGRAM'), hdr0.get('OBSERVTN')
    if not correction_enabled():
        if (program, observation) not in _DISABLED_REPORTED:
            _DISABLED_REPORTED.add((program, observation))
            print(f"MIRI_ORIENTATION_CORRECTION=0: program {program} obs {observation} "
                  f"keeps the assign_wcs orientation; the #1435 rotation is NOT applied "
                  f"on this run.", flush=True)
        return None
    hdr = fits.getheader(fn, ext=('SCI', 1))
    row = resolve_orientation_row(program, observation, hdr0.get('VISIT', '*'),
                                  hdr0.get('FILTER'))
    verdict, why = orientation_apply_plan(hdr0, hdr, row, fn)
    if verdict != ORNT_APPLY:
        if verbose:
            print(f"MIRI orientation: {os.path.basename(fn)}: {why}; nothing to do")
        return verdict
    ra, dec, n = visit_pivot_sky(fn)
    dra, ddec, worst = _write_orientation(fn, row['correction_arcsec'], (ra, dec), n, row)
    if verbose:
        print(f"MIRI orientation applied to {os.path.basename(fn)}: {why} about the "
              f"{n}-frame visit center ({ra:.6f}, {dec:.6f}); ref point moved "
              f"({dra * 3.6e6:+.2f}, {ddec * 3.6e6:+.2f}) mas coord; verified to "
              f"{worst:.3f} mas", flush=True)
    return verdict
