"""Static per-(program, detector, filter) affine correction of ``detector -> v2v3``.

WHAT IS BEING CORRECTED
-----------------------
On gc-treasury (program 10678) the m7 cross-filter gate compares F480M with its
F212N anchor, and five records fail with bulk offsets of 5.06-6.25 mas against
a 5 mas tolerance.  None of these is a misaligned tile.  (Three more m7
records fail on the anchor F212N's own per-region tie to VIRAC2; this does
not touch them.)  Every tile carries the same F212N-minus-F480M term, measured
on same-star pairs (verified swept tie, then a one-cell ``local_residual_map``)
over all 68 tiles, ~15.6k pairs per tile and module, and expressed in the F480M
detector's own V2/V3 frame about its full-frame centre:

    module      shift (V2, V3)      matrix [[m22, m23], [m32, m33]]     rotation  scale
    NRCALONG    (+2.97, -0.13) mas  [[+18.4, +61.2], [-37.1, +12.1]] ppm  -49.2    +15.3 ppm
    NRCBLONG    (-2.80, -0.18) mas  [[+19.1, -12.7], [+13.1, +35.7]] ppm  +12.9    +27.4 ppm

(errors of the 68-tile mean: 0.11 mas, 1.3-1.8 ppm; tile-to-tile scatter
0.9 mas and 11-14 ppm.)  The two shifts point away from each other along V2,
the axis the modules are separated along: the F212N module separation is
~33 ppm larger than the F480M one, the same sign as the within-module scale
(+15 and +27 ppm).  The term is static for 10678 -- all 68 tiles were observed in
2026-09 at one roll (90.2 deg), one velocity-aberration scale (1 - VA_SCALE =
100.0 +- 0.3 ppm), one CRDS context and the same distortion references -- and
DVA is already corrected on every frame (``DVACORR``), so it is not the
inter-detector DVA term of ``dva_correction``.  It is the same class as the
NIRCam per-filter scale differences of issue #1433 (g054 F070W, +60/-90 ppm
per module).

The offsets table holds one translation per (visit, filter) for both modules,
so it cannot remove a per-module shift, scale or rotation.
``distortion_rotation_correction`` / ``distortion_scale_correction`` act per
detector about the detector centre and cannot move it, and
``filter_frame_correction`` removes the module mean, which is all there is
for a long-wave module (one detector).  For LW the detector IS the module, so
an affine about the detector centre plus a shift of that centre is exactly a
module-level affine -- the form of the measured term.

Per SW detector, the residual left after the module-level affine is <=0.9 mas,
so one affine per module describes the term.  (Separately, the four SW
detectors of each module differ from each other in within-detector rotation
against F480M; detector 1 of each module by ~45 ppm.  That is <=1.4 mas at a
detector edge and is NOT corrected here.)

WHICH BAND MOVES
----------------
F480M moves onto F212N, the field's reference filter and the m7 anchor, as the
#1133 filter-frame and #1135 rotation corrections put their bands onto F212N.
This is a relative correction.  The 68-tile comparison with VIRAC2 supports
moving F480M for the rotation part: F212N's two modules share one rotation
against VIRAC2 (+8.9 +- 2.6 and +10.3 +- 2.3 ppm), F480M's differ by 47 ppm
(-26.9 +- 2.2 and +20.3 +- 2.2).  It does not separate the bands' scales (all
within 12 ppm of VIRAC2, errors ~4 ppm), and the per-module VIRAC2 ties are
too uncertain (~2 mas) to say which band carries the module shift.  The two
module shifts nearly cancel (mean (+0.09, -0.16) mas), so the visit bulk the
offsets table holds for F480M moves by <0.2 mas.

WHAT THIS APPLIES
-----------------
For a frame whose (program, detector, filter, pupil, R_DISTOR) has a row in
``data/detector_affine_corrections.ecsv``, ``detector -> v2v3`` becomes

    v' = p + (I + M * 1e-6) (v - p) + t * 1e-3        [arcsec]

with ``p`` the V2/V3 of the full-frame detector centre (pixel 1023.5, 1023.5;
the pivot of the sibling corrections), ``M`` the 2x2 matrix in ppm and ``t``
the shift in mas.  It edits ONLY the ``detector -> v2v3`` stage of the chain,
so the result does not depend on whether DVA, roll or the reference tie were
applied before or after it: each of those edits its own fixed stage, and the
roll pivot (NRCALL, mapped through ``v2v3vacorr -> world``) does not read
``detector -> v2v3``.

SIGN
----
The stored values are the CORRECTION, ``anchor - band`` (F212N minus F480M),
added to the band.  Applying the negative doubles the error.

KEYING
------
Rows are keyed on ``(program, detector, filter, pupil, distortion_ref)``.  A
frame of a listed program whose (detector, filter, pupil) has rows but whose
``R_DISTOR`` matches none of them is refused: the term was measured with one
reference file.  A frame of any other program, or with no row, is unchanged.
The program key keeps a measurement made at one roll and epoch from being
applied to fields where it was never checked.

ON BY DEFAULT (the rows are the scope): ``fix_alignment`` calls
:func:`apply_configured_detector_affine_correction` on every frame, which
corrects only frames with a row.  ``DETECTOR_AFFINE_CORRECTION=0`` disables it.
Default-on is deliberate: an env switch that a resubmitted or replayed
regeneration can drop would silently leave some tiles uncorrected.
Idempotent via the ``DAFFCORR`` marker, with a ``DAFFPEND`` pending flag so a
crash between the GWCS write and the marker fails loud instead of applying
twice.

ONLY BEFORE THE TIE.  A frame that already carries the reference shift
(``RAOFFSET``) but not the marker is left alone with a loud warning, the same
rule the sibling corrections follow: its offsets-table rows and its recorded
fiducial (``ABASE*``/``ATGT*``) were made without the correction, and the fix
is to regenerate it from ``_cal``.  The catalog stamps ``DAFFCORR`` from the
frame header, so a catalog made from uncorrected frames is identifiable.

Solver: ``scripts/analysis/solve_detector_affine_10678.py``.
"""
import copy
import os

import numpy as np
from astropy.io import fits
from astropy.modeling.models import AffineTransformation2D, Shift
from astropy.table import Table

from jwst_gc_pipeline.reduction.distortion_rotation_correction import (
    _norm, _pivot_pixel, _ref_basename)
from jwst_gc_pipeline.reduction.fits_wcs_sync import sync_header_to_gwcs

__all__ = ['TABLE', 'MARKER', 'PENDING', 'TABLE_COLUMNS', 'DetectorAffineError',
           'correction_enabled', 'load_affine_table', 'lookup_affine',
           'affine_about_pivot_model', 'affine_wcs', 'verify_affine',
           'check_apply_preconditions', 'apply_detector_affine_correction',
           'apply_configured_detector_affine_correction']

MARKER = 'DAFFCORR'
PENDING = 'DAFFPEND'
TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data',
                     'detector_affine_corrections.ecsv')

TABLE_COLUMNS = ('program', 'detector', 'filter', 'pupil', 'distortion_ref', 'anchor_filter',
                 't_v2_mas', 't_v3_mas', 'm22_ppm', 'm23_ppm', 'm32_ppm', 'm33_ppm',
                 't_err_mas', 'm_err_ppm', 'n_tiles')


class DetectorAffineError(RuntimeError):
    """The correction cannot be applied safely to this frame."""


def correction_enabled():
    """On unless ``DETECTOR_AFFINE_CORRECTION`` is exactly ``'0'``."""
    return os.environ.get('DETECTOR_AFFINE_CORRECTION', '1') != '0'


def _norm_program(p):
    s = str(p if p is not None else '').strip()
    return str(int(s)) if s.isdigit() else s.upper()


def load_affine_table(path=TABLE):
    tbl = Table.read(path)
    missing = [c for c in TABLE_COLUMNS if c not in tbl.colnames]
    if missing:
        raise DetectorAffineError(f"{path}: missing column(s) {missing}; expected {TABLE_COLUMNS}")
    return tbl


def lookup_affine(program, detector, filtername, pupil, distortion_ref, table=None):
    """The matching table row, or None if nothing is to be done.

    None when the table has no rows for ``(program, detector, filter, pupil)``.
    Raises ``DetectorAffineError`` when it has rows for them but none for this
    ``distortion_ref``, or more than one.
    """
    tbl = load_affine_table() if table is None else table
    prog = _norm_program(program)
    det, filt, pup = _norm(detector), _norm(filtername), _norm(pupil, 'CLEAR')
    rows = [r for r in tbl if _norm_program(r['program']) == prog and _norm(r['detector']) == det
            and _norm(r['filter']) == filt and _norm(r['pupil'], 'CLEAR') == pup]
    if not rows:
        return None
    ref = _ref_basename(distortion_ref)
    match = [r for r in rows if _ref_basename(r['distortion_ref']) == ref]
    if not match:
        raise DetectorAffineError(
            f"detector-affine table has rows for program {prog} ({det}, {filt}, {pup}) with "
            f"reference(s) {sorted({str(r['distortion_ref']) for r in rows})}, but this frame "
            f"used {ref!r}.  The term was measured with one reference file; re-measure it "
            f"(scripts/analysis/solve_detector_affine_10678.py) or set "
            f"DETECTOR_AFFINE_CORRECTION=0.")
    if len(match) > 1:
        raise DetectorAffineError(
            f"detector-affine table has {len(match)} rows for program {prog} ({det}, {filt}, "
            f"{pup}, {ref}); expected one")
    return match[0]


def _row_terms(row):
    t = (float(row['t_v2_mas']), float(row['t_v3_mas']))
    m = ((float(row['m22_ppm']), float(row['m23_ppm'])),
         (float(row['m32_ppm']), float(row['m33_ppm'])))
    return t, m


def affine_about_pivot_model(v2c, v3c, t_mas, m_ppm):
    """(V2, V3) -> (V2, V3): ``p + (I + M*1e-6)(v - p) + t*1e-3`` [arcsec]
    about ``p = (v2c, v3c)``, ``t_mas = (t2, t3)``, ``m_ppm = ((m22, m23), (m32, m33))``."""
    mat = np.eye(2) + np.asarray(m_ppm, float) * 1e-6
    tr = np.asarray(t_mas, float) * 1e-3
    m = ((Shift(-v2c) & Shift(-v3c)) | AffineTransformation2D(matrix=mat, translation=tr)
         | (Shift(v2c) & Shift(v3c)))
    m.name = 'detector_affine_correction'
    return m


def affine_wcs(wcs, t_mas, m_ppm, xstart=1, ystart=1):
    """Copy of ``wcs`` with the affine appended to ``detector -> v2v3``.
    Returns ``(new_wcs, (v2c, v3c))``."""
    t = wcs.get_transform('detector', 'v2v3')
    v2c, v3c = (float(v) for v in t(*_pivot_pixel(xstart, ystart)))
    new = t | affine_about_pivot_model(v2c, v3c, t_mas, m_ppm)
    try:
        new.bounding_box = t.bounding_box
    except NotImplementedError:
        pass
    out = copy.deepcopy(wcs)
    out.set_transform('detector', 'v2v3', new)
    return out, (v2c, v3c)


def verify_affine(wcs_before, wcs_after, pivot, t_mas, m_ppm, shape, tol_mas=0.05,
                  tol_trip_px=1e-4):
    """Max deviation (mas) of the V2/V3 change from the intended affine on a
    pixel grid.  Raises above ``tol_mas``, or when the new inverse round trip
    closes worse than the original one by more than ``tol_trip_px`` (the
    delivered distortion inverse is itself a fit, ~3e-3 px on NIRCam LW, so
    the comparison is relative; a wrong appended inverse would add ~0.05 px)."""
    ny, nx = shape
    yy, xx = np.mgrid[0:ny:max(ny // 8, 1), 0:nx:max(nx // 8, 1)]
    x, y = xx.ravel().astype(float), yy.ravel().astype(float)
    t0 = wcs_before.get_transform('detector', 'v2v3')
    t1 = wcs_after.get_transform('detector', 'v2v3')
    v20, v30 = t0(x, y)
    v21, v31 = t1(x, y)
    e2, e3 = affine_about_pivot_model(pivot[0], pivot[1], t_mas, m_ppm)(v20, v30)
    dev = np.hypot(v21 - e2, v31 - e3) * 1e3
    good = np.isfinite(dev)
    worst = float(np.max(dev[good])) if good.any() else np.inf
    if good.any():
        x0r, y0r = t0.inverse(v20, v30)
        x1r, y1r = t1.inverse(v21, v31)
        trip0 = float(np.nanmax(np.hypot(x0r - x, y0r - y)))
        trip = float(np.nanmax(np.hypot(x1r - x, y1r - y)))
    else:
        trip0 = trip = np.inf
    if not (worst <= tol_mas and trip <= trip0 + tol_trip_px):
        raise DetectorAffineError(
            f"detector-affine verification failed: V2/V3 change deviates from the intended "
            f"affine by up to {worst:.4f} mas (tolerance {tol_mas} mas); inverse round trip "
            f"closes to {trip:.2e} px against {trip0:.2e} px before (tolerance "
            f"+{tol_trip_px:.0e} px); NOT writing.")
    return worst


def check_apply_preconditions(hdr, label=""):
    """``'skip'`` if already applied, ``'stale'`` if the frame was tied
    without it, ``'go'`` if safe, raise otherwise.  Pure."""
    if MARKER in hdr:
        return 'skip'
    if hdr.get(PENDING):
        raise DetectorAffineError(
            f"{label}: pending detector-affine marker without completion marker -- a previous "
            f"apply crashed mid-write.  Re-create this frame from its _cal; refusing to guess "
            f"the GWCS state.")
    if 'RAOFFSET' in hdr:
        return 'stale'
    return 'go'


def _frame_keys(hdr0, hdr):
    def get(k):
        v = hdr0.get(k)
        return hdr.get(k) if v is None else v
    return get('PROGRAM'), get('DETECTOR'), get('FILTER'), get('PUPIL'), get('R_DISTOR')


def apply_detector_affine_correction(fn, table=None, verbose=True):
    """Apply the row for ``fn``'s (program, detector, filter, pupil, R_DISTOR)
    in place, updating the ASDF GWCS and the FITS SCI-header WCS,
    idempotently.  Returns ``(t_mas, m_ppm)``, or None when skipped."""
    hdr0 = fits.getheader(fn, ext=0)
    hdr = fits.getheader(fn, ext=('SCI', 1))
    state = check_apply_preconditions(hdr, label=fn)
    if state == 'skip':
        if verbose:
            print(f"detector-affine correction skipped for {fn}: already applied")
        return None
    prog, det, filt, pupil, rdist = _frame_keys(hdr0, hdr)
    tbl = load_affine_table() if table is None else table
    if _norm_program(prog) not in {_norm_program(p) for p in tbl['program']}:
        return None
    if not rdist:
        raise DetectorAffineError(f"{fn}: no R_DISTOR keyword; cannot identify the "
                                  f"distortion reference the correction applies to")
    row = lookup_affine(prog, det, filt, pupil, rdist, table=tbl)
    if row is None:
        if verbose:
            print(f"detector-affine correction not needed for {fn}: no row for program "
                  f"{prog} ({det}, {filt}, {pupil})")
        return None
    t_mas, m_ppm = _row_terms(row)
    if state == 'stale':
        print(f"WARNING: detector-affine correction NOT applied to {fn}: the frame already "
              f"carries the reference shift (RAOFFSET) but not {MARKER}, so it was tied without "
              f"the program {prog} {det} {filt} affine.  Regenerate it from _cal to correct it; "
              f"its catalogs carry no {MARKER} stamp until then.", flush=True)
        return None

    with fits.open(fn, mode='update') as hdul:
        hdul['SCI'].header[PENDING] = (True, 'detector-affine apply in progress')

    from jwst.datamodels import ImageModel
    fa = ImageModel(fn)
    wcsobj = fa.meta.wcs
    ww, pivot = affine_wcs(wcsobj, t_mas, m_ppm, xstart=fa.meta.subarray.xstart,
                           ystart=fa.meta.subarray.ystart)
    worst = verify_affine(wcsobj, ww, pivot, t_mas, m_ppm, fa.data.shape)
    fa.meta.oldwcs = copy.copy(wcsobj)
    fa.meta.wcs = ww
    fa.save(fn, overwrite=True)

    with fits.open(fn) as hdul:
        h = hdul['SCI'].header
        _sip_max, _sip_med = sync_header_to_gwcs(h, ww, fa.data.shape, label=os.path.basename(fn))
        h['SIPGWMAX'] = (_sip_max, '[mas] max FITS/SIP vs GWCS disagreement')
        h[MARKER] = (True, 'detector->v2v3 affine applied (detector_affine)')
        h['DAFFT2'] = (t_mas[0], '[mas] V2 shift of the detector centre')
        h['DAFFT3'] = (t_mas[1], '[mas] V3 shift of the detector centre')
        h['DAFFM22'] = (m_ppm[0][0], '[ppm] affine matrix V2<-V2')
        h['DAFFM23'] = (m_ppm[0][1], '[ppm] affine matrix V2<-V3')
        h['DAFFM32'] = (m_ppm[1][0], '[ppm] affine matrix V3<-V2')
        h['DAFFM33'] = (m_ppm[1][1], '[ppm] affine matrix V3<-V3')
        h['DAFFREF'] = (_ref_basename(rdist), 'distortion ref of the DAFF terms')
        h['DAFFANC'] = (str(row['anchor_filter']), 'band the DAFF terms put this one on')
        h['DAFFPV2'] = (pivot[0], '[arcsec] affine pivot V2 (detector centre)')
        h['DAFFPV3'] = (pivot[1], '[arcsec] affine pivot V3 (detector centre)')
        h['DAFFVMAS'] = (worst, '[mas] max deviation from intended affine')
        h[PENDING] = (False, 'detector-affine apply completed')
        hdul.writeto(fn, overwrite=True)
    if verbose:
        print(f"detector-affine correction applied to {fn} (program {prog} {det} "
              f"{filt}/{pupil} onto {row['anchor_filter']}): shift ({t_mas[0]:+.2f}, "
              f"{t_mas[1]:+.2f}) mas, matrix {m_ppm} ppm about V2V3 ({pivot[0]:.3f}, "
              f"{pivot[1]:.3f}); verified to {worst:.4f} mas")
    return t_mas, m_ppm


def apply_configured_detector_affine_correction(fn, table=None, verbose=True):
    """The ``fix_alignment`` hook: apply when enabled (the default), else say
    so.  Returns what :func:`apply_detector_affine_correction` returns."""
    if not correction_enabled():
        if verbose:
            print(f"DETECTOR_AFFINE_CORRECTION=0: {fn} keeps its detector->v2v3 as "
                  f"delivered; any table row for it is NOT applied on this run.", flush=True)
        return None
    return apply_detector_affine_correction(fn, table=table, verbose=verbose)
