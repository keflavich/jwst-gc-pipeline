"""Image-level per-frame tie to Roman F213 (opt-in, default OFF; keflavich/jwst-gc-pipeline#1468).

WHY THIS EXISTS
---------------
Against Roman F213 (Anderson's Gaia-tied collation, ~0.3 stars/arcsec^2 at the
GC), one 6-parameter linear map per Treasury F212N frame (detector x exposure)
brings the 66-tile catalogue to 0.55 mas rms in 55" cells on Roman stars held
out of the fit (production frame: 4.0 mas), with tile overlaps agreeing to
0.23 mas median (production: 5.75 mas) and the production Gaia scale/rotation
(-25.6 ppm, +2.2") reduced to -3.6 +/- 1.8 ppm and -0.2 +/- 0.4" (#1468).
``astrometry.roman_frame_tie`` measures those maps on finished catalogues.  This
module writes them into each frame's GWCS, so the mosaics and every catalogue
built from the frames afterwards carry the tie.

WHAT IT DOES
------------
A per-frame table (ECSV, written by ``roman_frame_tie --wcs-table``) holds for
each frame, keyed by its exposure+detector stem
(``jw10678063001_02101_00001_nrca1``):

* ``ra0, dec0``: tangent point of the map [deg];
* ``c11 c12 c13 c21 c22 c23``: xi' = c11 xi + c12 eta + c13 and
  eta' = c21 xi + c22 eta + c23, gnomonic about (ra0, dec0), arcsec,
  xi east, eta north;
* a FINGERPRINT of the WCS the map was measured on: the sky position
  (``fp_ra``, ``fp_dec``) of five fiducial pixels (``fp_x``, ``fp_y``; centre and near each corner).

:func:`ensure_roman_frame_tie` applies the row to the frame on disk:

* the table is for another filter (meta ``filter`` vs the frame's FILTER/PUPIL): refused;
* no row for the frame, and the measurement refused it (meta ``refused``): nothing
  happens (the frame keeps its offsets-table tie);
* no row, and not refused: refused -- the table does not cover the frame, and a
  mosaic of Roman-tied and untied frames would pass every check silently;
* the frame already carries this row (``ROMTIEID``): nothing happens;
* the frame carries a DIFFERENT row: refused.  The maps are measured on the
  pre-tie WCS, so a re-measured map belongs on a frame regenerated from _cal;
* the frame's current WCS misses the fingerprint by more than
  ``FP_TOL_MAS``: refused.  The frame changed (offsets table, roll, DVA,
  placement, CRDS) after the map was measured, and the map would be applied
  to the wrong base;
* otherwise the map goes into the GWCS as a tangent-plane correction
  (``tweakwcs.JWSTWCSCorrector.set_correction``, the mechanism tweakreg uses).
  Its matrix and shift are fitted on a pixel grid in the corrector's own
  tangent plane, so no axis or sign convention has to be assumed, and the
  result is verified on that grid (``VERIFY_TOL_MAS``) before anything is
  written.  The FITS SIP header is re-synced, and ``ROMTIE*`` keywords record
  the row (``ROMTIREF`` = the reference list's sha1, which the roman_tie
  checkpoint compares).  A pending flag written before the datamodel that
  saves the GWCS is opened, and cleared with the marker, makes a mid-write
  crash fail loud instead of double-applying.

A frame that carries the tie is FINAL: ``fix_alignment`` skips its DVA,
placement, filter-frame, roll and offsets-table steps (:func:`roman_tie_applied`),
because each of those would move a frame whose sky placement the Roman map
now defines.  To change any of them, regenerate the frame from _cal and
re-measure the tie.

Enable with ``ROMAN_FRAME_TIE=1``.  The table is
``ROMAN_FRAME_TIE_TABLE`` if set, else
``{basepath}/offsets/roman_frame_ties_{filter}.ecsv``.
"""
import copy
import hashlib
import os
import re

import numpy as np
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.inode_safety import open_fits_update
from jwst_gc_pipeline.reduction.fits_wcs_sync import sync_header_to_gwcs
from jwst_gc_pipeline.reduction.roll_correction import _tangent, _untangent

__all__ = ['MARKER', 'PENDING', 'frame_key', 'map_sky', 'fingerprint', 'tied_wcs', 'row_id', 'read_table',
           'resolve_table_path', 'roman_frame_tie_enabled', 'roman_tie_applied', 'ensure_roman_frame_tie']

RAD2AS = 206264.80624709636
MARKER = 'ROMTIE'
PENDING = 'ROMTIEPD'
FP_TOL_MAS = 0.1
VERIFY_TOL_MAS = 0.02
# Centre + four points near the corners.  Three points on the main diagonal (the first version) leave a
# 2-parameter blind spot: a detector-plane shear that fixes the diagonal (x' = x + k (x - y)) moves the
# anti-diagonal corners by 0.5-0.6 mas at k = 10 ppm with no fingerprint change.  The apply reads the
# fiducials from the row (fp_x, fp_y), so a table written with three points still applies.
FP_FRACTIONS = ((0.5, 0.5), (0.1, 0.1), (0.9, 0.9), (0.1, 0.9), (0.9, 0.1))
COEFFS = ('c11', 'c12', 'c13', 'c21', 'c22', 'c23')
KEY_RE = re.compile(r'(jw\d{11}_\d{5}_\d{5}_nrc[ab](?:[1-5]|long))', re.IGNORECASE)


def frame_key(path):
    """Exposure+detector stem shared by a frame's _cal, _destreak and _crf files."""
    m = KEY_RE.search(os.path.basename(str(path)))
    if m is None:
        raise ValueError(f'{path}: no jw<visit>_<group>_<exp>_<detector> stem in the name')
    return m.group(1).lower()


def fingerprint_pixels(shape):
    ny, nx = shape
    return (np.array([fx * (nx - 1) for fx, _ in FP_FRACTIONS]),
            np.array([fy * (ny - 1) for _, fy in FP_FRACTIONS]))


def fingerprint(wcs, x, y):
    ra, dec = wcs(np.asarray(x, float), np.asarray(y, float))
    return np.asarray(ra, float), np.asarray(dec, float)


def _sep_mas(ra1, dec1, ra2, dec2):
    return np.hypot((np.asarray(ra1) - ra2) * np.cos(np.radians(dec2)), np.asarray(dec1) - dec2) * 3.6e6


def map_sky(C, ra, dec, ra0, dec0):
    """Apply the 2x3 map ``C`` (arcsec, gnomonic about ra0/dec0, xi east) to sky positions."""
    C = np.asarray(C, float)
    xi, eta = _tangent(np.asarray(ra, float), np.asarray(dec, float), ra0, dec0)
    xi, eta = xi * RAD2AS, eta * RAD2AS
    X = C[0, 0] * xi + C[0, 1] * eta + C[0, 2]
    Y = C[1, 0] * xi + C[1, 1] * eta + C[1, 2]
    return _untangent(X / RAD2AS, Y / RAD2AS, ra0, dec0)


def _grid(shape, n=11):
    ny, nx = shape
    yy, xx = np.mgrid[0:n, 0:n]
    return xx.ravel() * (nx - 1) / (n - 1), yy.ravel() * (ny - 1) / (n - 1)


def tied_wcs(wcs, wcsinfo, C, ra0, dec0, shape, tol_mas=VERIFY_TOL_MAS):
    """GWCS carrying the sky map ``C`` after ``wcs``; returns (new_wcs, worst grid deviation in mas).

    The map is fitted as a 6-parameter correction in the JWSTWCSCorrector tangent plane on an
    11 x 11 pixel grid and verified on the same grid plus the grid's cell centres.
    """
    from tweakwcs.correctors import JWSTWCSCorrector
    x, y = _grid(shape)
    ra, dec = wcs(x, y)
    rat, dect = map_sky(C, ra, dec, ra0, dec0)
    corr = JWSTWCSCorrector(copy.deepcopy(wcs), {k: float(wcsinfo[k]) for k in ('v2_ref', 'v3_ref', 'roll_ref')})
    t0x, t0y = corr.world_to_tanp(ra, dec)
    ttx, tty = corr.world_to_tanp(rat, dect)
    A = np.c_[t0x, t0y, np.ones_like(t0x)]
    cx = np.linalg.lstsq(A, ttx, rcond=None)[0]
    cy = np.linalg.lstsq(A, tty, rcond=None)[0]
    corr.set_correction(matrix=[[cx[0], cx[1]], [cy[0], cy[1]]], shift=[cx[2], cy[2]])
    w1 = corr.wcs
    xv = np.r_[x, x[:-1] + 0.5 * (shape[1] - 1) / 10]
    yv = np.r_[y, y[:-1] + 0.5 * (shape[0] - 1) / 10]
    ra_v, dec_v = wcs(xv, yv)
    ra_t, dec_t = map_sky(C, ra_v, dec_v, ra0, dec0)
    ra_1, dec_1 = w1(xv, yv)
    worst = float(np.nanmax(_sep_mas(ra_1, dec_1, ra_t, dec_t)))
    if not np.isfinite(worst) or worst > tol_mas:
        raise RuntimeError(f'Roman-tie GWCS verification failed: worst grid deviation {worst:.4f} mas '
                           f'> {tol_mas} mas; NOT writing')
    return w1, worst


def row_id(row):
    """Deterministic 12-hex id of a table row (frame, map, tangent point, fingerprint)."""
    parts = [str(row['frame'])] + [f'{float(row[k]):.12e}' for k in COEFFS + ('ra0', 'dec0')]
    for k in ('fp_x', 'fp_y', 'fp_ra', 'fp_dec'):
        parts += [f'{float(v):.12e}' for v in np.ravel(row[k])]
    return hashlib.sha1('|'.join(parts).encode()).hexdigest()[:12]


def read_table(path):
    t = Table.read(path, format='ascii.ecsv')
    missing = [c for c in ('frame', 'ra0', 'dec0', 'fp_x', 'fp_y', 'fp_ra', 'fp_dec') + COEFFS if c not in t.colnames]
    if missing:
        raise ValueError(f'{path}: missing columns {missing}')
    keys = [str(k) for k in t['frame']]
    if len(set(keys)) != len(keys):
        raise ValueError(f'{path}: duplicate frame rows')
    return t


def resolve_table_path(basepath, filtername):
    env = os.environ.get('ROMAN_FRAME_TIE_TABLE')
    if env:
        return env
    return os.path.join(str(basepath), 'offsets', f'roman_frame_ties_{str(filtername).lower()}.ecsv')


def roman_frame_tie_enabled():
    """``ROMAN_FRAME_TIE``: '1' on; unset, '' or '0' off; anything else raises (a 'true' must not read as off)."""
    v = os.environ.get('ROMAN_FRAME_TIE', '').strip()
    if v in ('', '0'):
        return False
    if v == '1':
        return True
    raise ValueError(f"ROMAN_FRAME_TIE={v!r}: use '1' (on) or '0'/unset (off)")


def _refused_keys(t):
    """Frame keys the measurement refused (table meta 'refused'); they keep the offsets-table frame."""
    keys = set()
    for f in t.meta.get('refused') or []:
        for name in (f.get('crf'), f.get('file')):
            if name:
                try:
                    keys.add(frame_key(name))
                except ValueError:
                    continue
    return keys


def _frame_filters(fn):
    """Lower-case FILTER and PUPIL of a frame (primary header)."""
    h0 = fits.getheader(fn, ext=0)
    return {str(h0.get(k, '')).strip().lower() for k in ('FILTER', 'PUPIL')} - {''}


def roman_tie_applied(fn):
    """True when ``fn`` carries a completed Roman frame tie (its WCS is final)."""
    hdr = fits.getheader(fn, ext=('SCI', 1))
    if hdr.get(PENDING) and not hdr.get(MARKER):
        raise RuntimeError(f'{fn}: pending Roman-tie marker without completion marker -- a previous apply '
                           f'crashed mid-write. Regenerate this frame from _cal; refusing to guess its GWCS state.')
    return bool(hdr.get(MARKER, False))


def ensure_roman_frame_tie(fn, table_path, verbose=True):
    """Apply this frame's Roman-tie row (see module docstring).  Returns the row id applied, or None."""
    key = frame_key(fn)
    t = read_table(table_path)
    tfilt = str(t.meta.get('filter') or '').strip().lower()
    if tfilt:
        ffilt = _frame_filters(fn)
        if ffilt and tfilt not in ffilt:
            raise RuntimeError(f'{fn}: frame filter {sorted(ffilt)} is not the Roman-tie table filter {tfilt!r} '
                               f'({table_path}); ROMAN_FRAME_TIE_TABLE applies to one filter only')
    sel = np.flatnonzero(np.array([str(k) for k in t['frame']]) == key)
    if len(sel) == 0:
        if key in _refused_keys(t):
            if verbose:
                print(f'Roman frame tie: {key} was REFUSED at measurement ({table_path} meta refused); '
                      f'{fn} keeps the offsets-table frame', flush=True)
            return None
        raise RuntimeError(f'{fn}: no Roman-tie row for {key} in {table_path}, and the measurement did not refuse it '
                           f'(not in meta refused): the table does not cover this frame. Re-measure with this '
                           f"frame's catalogue, or unset ROMAN_FRAME_TIE for this run.")
    row = t[sel[0]]
    rid = row_id(row)
    hdr = fits.getheader(fn, ext=('SCI', 1))
    if hdr.get(PENDING) and not hdr.get(MARKER):
        raise RuntimeError(f'{fn}: pending Roman-tie marker without completion marker -- a previous apply '
                           f'crashed mid-write. Regenerate this frame from _cal; refusing to guess its GWCS state.')
    if hdr.get(MARKER):
        if hdr.get('ROMTIEID') == rid:
            if verbose:
                print(f'Roman frame tie {rid} already applied to {fn}', flush=True)
            return None
        raise RuntimeError(f"{fn} carries Roman tie {hdr.get('ROMTIEID')}, the table row is {rid}: a re-measured "
                           f'map belongs on a frame regenerated from _cal (the map was measured on the pre-tie WCS)')

    from jwst.datamodels import ImageModel
    # Read-only pass: fingerprint gate and tied GWCS, nothing written (a refusal leaves the frame as it was).
    with ImageModel(fn) as fa:
        w0 = fa.meta.wcs
        shape = fa.data.shape
        wi = fa.meta.wcsinfo
        wcsinfo = {'v2_ref': wi.v2_ref, 'v3_ref': wi.v3_ref, 'roll_ref': wi.roll_ref}
    fp_ra, fp_dec = fingerprint(w0, np.ravel(row['fp_x']), np.ravel(row['fp_y']))
    fp_dev = float(np.max(_sep_mas(fp_ra, fp_dec, np.ravel(row['fp_ra']), np.ravel(row['fp_dec']))))
    if not fp_dev <= FP_TOL_MAS:
        raise RuntimeError(f'{fn}: WCS differs from the one the Roman map {rid} was measured on by {fp_dev:.3f} mas '
                           f'(> {FP_TOL_MAS} mas at the fiducial pixels). The frame changed after the measurement; '
                           f're-measure the tie on its current crf/catalogue.')
    C = np.array([[row['c11'], row['c12'], row['c13']], [row['c21'], row['c22'], row['c23']]], float)
    w1, worst = tied_wcs(w0, wcsinfo, C, float(row['ra0']), float(row['dec0']), shape)

    # PENDING goes on disk BEFORE the datamodel that writes the GWCS is opened: ImageModel.save rewrites
    # the file from the header it read, so a flag written after the open would be erased by the save,
    # and a crash between the save and the marker write below would leave a tied GWCS with no flag.
    # open_fits_update: a frame hard-linked into a release gets a private inode first (#1399)
    with open_fits_update(fn) as hdul:
        hdul['SCI'].header[PENDING] = (True, 'Roman frame tie apply in progress')
    with ImageModel(fn) as fa:
        fa.meta.oldwcs = copy.copy(fa.meta.wcs)
        fa.meta.wcs = w1
        fa.save(fn, overwrite=True)

    x, y = _grid(shape, n=5)
    ra_b, dec_b = w0(x, y)
    ra_a, dec_a = w1(x, y)
    moved = _sep_mas(ra_a, dec_a, ra_b, dec_b)
    with fits.open(fn) as hdul:
        h = hdul['SCI'].header
        sip_max, _ = sync_header_to_gwcs(h, w1, shape, label=os.path.basename(fn))
        h['SIPGWMAX'] = (sip_max, '[mas] max FITS/SIP vs GWCS disagreement')
        h[MARKER] = (True, 'per-frame Roman F213 tie applied (#1468)')
        h['ROMTIEID'] = (rid, 'Roman-tie table row id')
        h['ROMTIETB'] = (os.path.basename(str(table_path))[:68], 'Roman-tie table')
        if t.meta.get('reference_sha1'):
            # lets a later check confirm the frames carry the reference the checkpoint compares against
            h['ROMTIREF'] = (str(t.meta['reference_sha1'])[:40], 'Roman-tie reference sha1')
        h['ROMTIERA'] = (float(row['ra0']), '[deg] Roman-tie map tangent point RA')
        h['ROMTIEDE'] = (float(row['dec0']), '[deg] Roman-tie map tangent point Dec')
        for k in COEFFS:
            h[f'ROMT{k.upper()}'] = (float(row[k]), f'Roman-tie map {k} (arcsec map)')
        if 'n' in row.colnames:
            h['ROMTIEN'] = (int(row['n']), 'Roman-tie same-star pairs')
        if 'rsig_mas' in row.colnames:
            h['ROMTIERS'] = (float(row['rsig_mas']), '[mas] Roman-tie per-star residual sigma')
        h['ROMTIEFP'] = (fp_dev, '[mas] fingerprint deviation at apply')
        h['ROMTIEVF'] = (worst, '[mas] worst grid deviation of the tied GWCS')
        h['ROMTIEMV'] = (float(np.max(moved)), '[mas] largest move on a 5x5 pixel grid')
        h[PENDING] = (False, 'Roman frame tie apply completed')
        hdul.writeto(fn, overwrite=True)
    if verbose:
        print(f'Roman frame tie {rid} applied to {fn}: frame moved {np.min(moved):.2f}-{np.max(moved):.2f} mas, '
              f'grid verification {worst:.4f} mas, fingerprint {fp_dev:.3f} mas', flush=True)
    return rid
