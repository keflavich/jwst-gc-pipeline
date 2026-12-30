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

(errors of the 68-tile mean: 0.11 mas, 1.0-1.8 ppm; tile-to-tile scatter
0.9 mas and 9-14 ppm.)  The shifts point apart along V2, the axis the modules
are separated along.

WHICH BAND CARRIES WHICH PART
-----------------------------
A cross-band measurement cannot say which band is wrong.  Two kinds of check
can: the band against itself, and external references.

1. The module SHIFT is F212N's own, and it occurs only in 10678.
   - The decisive check is WITHIN F212N, with no other band or catalog
     (``scripts/analysis/solve_within_band_selfcal_10678.py``).  Overlapping
     F212N frames of different exposures are tied (verified swept tie, then
     same-star pairs), and ``r = (E[exp2] + D[det2]) - (E[exp1] + D[det1])`` is
     solved over all frame pairs.  ``E`` is one shift per exposure, ``D`` one
     per detector.
   - In the DVA-corrected V2/V3 frame the module term mean(D_B) - mean(D_A) is
     (-3.92 +- 0.02, -2.48 +- 0.03) mas over 68 tiles (tile-to-tile scatter
     0.08 / 0.20 mas over the 67 that solve alone; o113, the guide-star
     re-acquisition tile, does not).  An own windowed-centroid extraction on the stock
     ``_cal`` frames of o060-o069 gives -4.9 / -2.6.
   - The same solve gives -0.6 / +0.3 for 10678 F480M.  Program 9257 F212N
     (the same F212N + F480M pair, 2025-09, same CRDS context, distortion and
     filteroffset references) gives +0.6 / +0.3, but NOT from the same solve:
     own windowed-centroid extraction, one pointing (o001, 3 visits, 453
     cross-module pairs, statistical errors only).  Compare it with the
     -4.9 / -2.6 of that extraction on 10678; the extractor alone moves the
     10678 value by about 1 mas in V2.
   - Cross-band and external checks agree: against the LW detector of the same
     exposure every 10678 tile gives about -5 mas along V2, and every other
     NIRCam data set checked (2022-09 to 2026-04) gives -3 to +3 mas.
   - Ruled out: the CRDS distortion and filteroffset references, DVA, the roll
     correction, the offsets table and the catalog stage.  The cause is not
     known.
2. A rigid SIMILARITY of the whole F212N focal plane, seen against Roman and in
   production tile overlaps.  Its effect on the module separation is corrected
   with a module term from the overlaps (below); its scale and rotation inside
   each module are not.
   - The within-band solve is blind to one scale and one rotation of all eight
     detectors together: each exposure's shift absorbs them.  Roman 1054 v4
     (F213 positions, tied to Gaia DR3, observed 2026-09-29..10-12, 8 to 31
     days after the 10678 F212N frames of 2026-09-11..09-21) fixes them.
   - After the within-band shift, the Roman module-centre translations of NRCA
     and NRCB still differ.  Per tile, that difference over the 173.6" module
     separation is a scale and a rotation ``S``.  Over 67 tiles, ``S`` =
     -9.8 +- 1.3 ppm and +9.7 +- 1.7 urad (tile scatter 11 ppm, 14 urad).
     An independent per-tile closure on the same catalogs gave -8.9 +- 1.6
     and +10.4 +- 1.8.
   - Its rotation is close to F212N's own module rotation against Roman
     (+12 / +10 urad) and to a per-frame Roman fit (+11.5 +- 1.2).  Its scale
     is F212N's only: F480M's module separation agrees with Roman.  A per-frame
     comparison with 9257 suggests -6.5 +- 2.5 ppm of it is specific to 10678.
   - Production tile overlaps (JWST-GC/data-qa#394 item 4; each tile held at
     its Gaia + VIRAC2 alignment shift, which imposes no scale) give the module
     offset B - A = (-5.64 +- 0.18, -1.01 +- 0.24) mas in production frames,
     near Roman's (-6.4, -0.9) and the ~-5.8 along V2 that F212N-vs-F480M
     implies, and not the within-band (-3.9, -2.5).  The within-band solve
     misses the part of the module separation that a focal-plane scale moves.
   - With the within-band module term alone, a probe of the m7 gate on the
     existing catalogs passes four of the five failing records and leaves o112
     nrca at 5.12 mas against the 5 mas tolerance (o079 nrca 4.81).  The table
     therefore takes the module term from the overlaps (data-qa#394 item 5,
     2026-12-14); with it the probe passes all five failing records at
     2.1-3.9 mas (o112 nrca 3.88, o079 nrca 3.48), against 2.4-4.0 with
     Roman's ``S``.
   - ``solve_f212n_module_translation_10678.py --anchor selfcal+roman`` writes
     the rows with Roman's ``S`` for when Roman becomes the reference.
3. The module ROTATION of F480M is F480M's.  Measured as reference minus
   JWST, in urad: F480M NRCA / NRCB -34 / +22 vs Roman, -25 / +18 vs VIRAC2,
   -31 / +26 vs Gaia.  The LW-minus-SW rotation is about the same in 9257, so
   this term is probably static; it is applied to 10678 only, where it was
   measured.
4. The within-module SCALE difference is F212N's, it is mostly the PLACEMENT
   of the four detectors, and it is corrected here for 10678 only.
   - Every SW filter of every epoch checked places its four detectors -15 to
     -55 ppm too far apart against Roman; F480M is about 0.
   - Production tile overlaps (tiles tied by a shift only, so a module scale
     is not absorbed) need 19 / 22 +- 2 ppm (A / B).  The within-band solve sees
     the same error as fixed per-detector shifts pointing out from the module
     centre, 23 / 41 ppm of the detector layout (a uniform scale is absorbed by
     each exposure's shift; a misplaced detector is not), static to 0.02-0.18
     mas tile-to-tile.  With those shifts removed the overlaps leave 5 / 2 +- 2
     ppm.  Roman places the detector centres 27 / 31 ppm too far out and agrees
     with the self-calibration shifts to 0.5-0.7 mas rms (JWST-GC/data-qa#394
     item 4).
   - The F212N rows below remove it with those shifts.  It is probably common
     to all SW programs; other programs are untouched until measured.

WHAT THE TABLE HOLDS
--------------------
- F212N (NRCA1-4, NRCB1-4): anchor ``SELFCAL+OVERLAP`` (within-band
  self-calibration for the within-module placement, production tile overlaps
  for the module term; no Roman input).
  - Each detector gets ``t = -(D - mean(D of its module)) -/+ delta / 2``
    (A / B) and ``M = 0``.  ``D`` is its within-band shift (``dva`` frame), so
    the first part is the within-module placement (item 4, up to 1.9 mas per
    detector).  ``delta`` = (-6.06 +- 0.19, -0.86 +- 0.25) mas is the overlap
    B - A (item 2) minus the share the offsets table's per-detector rows carry
    in production frames (self-calibration ``full`` - ``dva`` = (+0.42,
    -0.15)), so it refers to the frame the table acts in.
  - Not corrected: any uniform scale or rotation of the focal plane inside
    each module, and the module rotations (data-qa#394 item 6).
  - The common part of the eight detectors is the field tie, which the offsets
    table owns.  The eight shifts sum to zero and the two module means are
    equal and opposite, so the visit bulk in the offsets table (one row per
    visit and filter) moves only by the star-weighted mean of the shifts
    (median 0.14 mas over the 68 tiles, above 0.5 mas on six, at most
    0.72 mas on o040), and the m2
    checkpoint re-measures it.  Its per-detector rows absorb part of
    the within-module placement today (the ``full`` minus ``dva`` D, <= 0.6
    mas); a regenerated frame carries those old rows on top of the new ones
    until the m2 checkpoint re-measures them.
- F480M (NRCALONG, NRCBLONG): only the ROTATION part of the
  F212N-minus-F480M affine, i.e. the antisymmetric part of its matrix,
  measured onto the CORRECTED F212N.  The solver measures onto uncorrected
  F212N and adds the rotation the F212N rows give each module (a least-squares
  affine over each detector's pixels): -49.2 + 3.0 = -46.1 urad (NRCA) and
  +12.9 + 6.1 = +19.0 urad (NRCB), +-1.0 each.  A direct per-frame Roman fit of
  F480M gives -35.7 +- 2.7 and +24.2 +- 2.5: F480M follows F212N, whose module
  rotation self-calibration cannot see (Roman: +12 / +10 urad).  No shift and
  no scale.  Anchor: F212N.

With both applied, the m7 gate probe of item 2 passes all five failing records
at 2.1-3.9 mas (tolerance 5 mas).

The offsets table holds one translation per (visit, filter) for both modules,
so it cannot remove a per-module shift, scale or rotation.
``distortion_rotation_correction`` / ``distortion_scale_correction`` act per
detector about the detector centre and cannot move it, and
``filter_frame_correction`` removes the module mean, which is all there is
for a long-wave module (one detector) and is exactly the SW term here.  For
LW the detector IS the module, so an affine about the detector centre plus a
shift of that centre is exactly a module-level affine.  For SW, one
translation on all four detectors of a module is a module translation.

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
The stored values are the CORRECTION, ``anchor - band``, added to the band:
F212N minus F480M on the F480M rows; on the F212N rows, minus the within-band
self-calibration error D (``anchor_filter`` names the anchor).  Applying
the negative doubles the error.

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

Solvers: ``scripts/analysis/solve_detector_affine_10678.py`` (F480M rows) and
``scripts/analysis/solve_f212n_module_translation_10678.py`` (F212N rows, which
reads the JSON written by ``scripts/analysis/solve_within_band_selfcal_10678.py
solve``); each replaces only its own rows of the table (:func:`merge_table_rows`).
Solve F212N first: the F480M solver reads the F212N rows' rotation.
"""
import copy
import os

import numpy as np
from astropy.io import fits
from astropy.modeling.models import AffineTransformation2D, Shift
from astropy.table import Table

from jwst_gc_pipeline.inode_safety import open_fits_update
from jwst_gc_pipeline.reduction.distortion_rotation_correction import (
    _norm, _pivot_pixel, _ref_basename)
from jwst_gc_pipeline.reduction.fits_wcs_sync import sync_header_to_gwcs

__all__ = ['TABLE', 'MARKER', 'PENDING', 'TABLE_COLUMNS', 'DetectorAffineError',
           'correction_enabled', 'load_affine_table', 'lookup_affine',
           'affine_about_pivot_model', 'affine_wcs', 'verify_affine',
           'check_apply_preconditions', 'apply_detector_affine_correction',
           'apply_configured_detector_affine_correction', 'merge_table_rows', 'TABLE_HEADER']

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


TABLE_HEADER = [
    'Static detector->v2v3 corrections (detector_affine_correction.py).',
    'v_corr = p + (I + M*1e-6)(v - p) + t*1e-3 arcsec, p = V2V3 of the full-frame detector centre.',
    't_v2/t_v3 [mas], m22..m33 [ppm, rows V2, V3]: CORRECTION = anchor_filter minus filter, '
    'added to the frame.',
    't_err/m_err: largest standard error of the tile mean.  n_tiles: tiles averaged.',
    'Notes of each solve are prefixed [program FILTER]; each solver replaces only its own rows.',
]


def _note_prefix(program, filtername):
    return f'[{_norm_program(program)} {_norm(filtername)}]'


def merge_table_rows(new, path=TABLE):
    """Write ``path`` with the rows of ``new`` in place of the rows of the same
    (program, filter), keeping every other row and its prefixed notes.

    ``new.meta['comments']`` carries the new rows' notes, each prefixed
    ``[program FILTER]`` (:func:`_note_prefix`).  Returns the written table."""
    from astropy.table import vstack
    keys = {(_norm_program(r['program']), _norm(r['filter'])) for r in new}
    if os.path.exists(path):
        old = load_affine_table(path)
        keep = [i for i, r in enumerate(old)
                if (_norm_program(r['program']), _norm(r['filter'])) not in keys]
        drop = tuple(_note_prefix(p, f) for p, f in keys)
        notes = [c for c in old.meta.get('comments', [])
                 if c not in TABLE_HEADER and not c.startswith(drop)]
        out = vstack([old[keep], new], metadata_conflicts='silent') if keep else new.copy()
    else:
        notes, out = [], new.copy()
    out = out[list(TABLE_COLUMNS)]
    out.sort(['program', 'filter', 'detector'])
    out.meta.clear()
    out.meta['comments'] = TABLE_HEADER + notes + list(new.meta.get('comments', []))
    out.write(path, format='ascii.ecsv', overwrite=True)
    return out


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

    with open_fits_update(fn) as hdul:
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
