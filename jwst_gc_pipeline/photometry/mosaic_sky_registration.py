"""Per-region sky registration of a RELEASED product against a reference catalog.

Why this exists
---------------
Every other release gate compares the product with something derived from the
same reduction (its own catalog, its own exposures, the other bands).  A
mosaic whose pointing corrections were never applied is wrong in the same way
as everything it is compared with, so all of them agree and pass.  cloudc v1.1
F182M shipped 4.0" and 7.9" off the sky in two blocks of regions (the two
visits' corrections), m4 v1.1 o003 shipped 2.05" off, and wd1 v1.0/v1.1
visit 003 (the eastern third of the mosaic) shipped 2.9" off, each with every
gate green.

The only check that sees it is the one that does not depend on the reduction:
measure the PRODUCT'S OWN SKY POSITIONS against the field's reference catalog
(VIRAC2 + Gaia, already propagated to the observation epoch, for the GC fields;
the Gaia seed catalog for fields outside VIRAC2), region by region, with the
sanctioned estimator.

What is measured
----------------
Three arms, each over a grid of regions (``DEFAULT_GRID_N`` x ``DEFAULT_GRID_N``):

``img_vs_ref``   stars centroided on the mosaic itself, on the mosaic's own WCS,
                 against the reference.  BLOCKING for every checkable image.
``img_vs_cat``   the same stars against the per-filter catalog shipped beside
                 the image.  REPORT ONLY: recorded and printed, never refuses a
                 product.  (It blocked in the first version of this gate; it is
                 report-only until the wd1 F187N / F212N interior readings --
                 ``img_vs_cat`` ~340-380 mas in regions where ``img_vs_ref``
                 passes -- are explained.  Whether it blocks is the
                 maintainer's decision: ``REPORT_ONLY_ARMS`` below.)
``cat_vs_ref``   a shipped catalog's positions against the reference.  The
                 primary arm of a catalog product, and the ONLY arm of a
                 release that ships catalogs without images.

``img_vs_gaia`` (the Gaia-only subset of a dense reference) is recorded as a
diagnostic and never blocks (CLAUDE.md: Gaia is the frame, not the catalog).
The shipped catalog is still checked in its own right as a product
(``cat_vs_ref``), which BLOCKS.

The estimator is ``astrometry_offsets.measure_offset`` -- the offset-HISTOGRAM
stack, swept over 3" -> 10" -> 30" and confirmed at independent windows.  No
nearest-neighbour median is taken anywhere in this module (CLAUDE.md,
ASTROMETRY RULE #1).  Against a dense reference the histogram peak carries a
bias of a few mas; the tolerance below is two orders of magnitude larger, so
no same-star refinement is attempted and none is wanted: this gate catches
arcsecond-scale error, not the 5-15 mas tie the m2/m7 checkpoints own.

The tolerance
-------------
``DEFAULT_TOL_MAS`` = 100 mas, fixed in advance and not tuned on the products
it was first run against.  It is chosen from what a CORRECT mosaic is known to
do and what the failures it exists for look like, not from where they split:

* a correct mosaic reads 10-20 mas in every region (the current cloudc F182M
  mosaic: 0.01" median, 0.02" worst of 16); the reference's own per-star
  precision is ~40 mas and the dense-reference histogram bias a few mas, so a
  region cannot honestly be asked for less than a few tens of mas;
* the failures this gate exists for are 2.05", 2.9", 4.0" and 7.9" -- 20 to 80
  times the tolerance;
* it equals ``visit_consensus.REFERENCE_CROSSCHECK_GROSS_MAS``, the pipeline's
  existing GROSS reference tolerance, so the two are not two different notions
  of "grossly off".

It is deliberately NOT the 15 mas of the absolute-frame gate or the 30 mas of
the overlap gate: those measure with better estimators on matched pairs.  A
region this gate flags is wrong by a visible amount; a mosaic this gate passes
is not thereby certified to 15 mas.

Which catalog stars are measured
--------------------------------
Per region the gate keeps the ``MAX_STARS`` brightest catalog rows: the
reference holds the bright stars, and a table's faint tail is mostly absent from
it.  "Brightest" is read from an explicit column (:func:`choose_rank_column`): a
plain ``flux`` / ``flux_fit`` / ``flux_jy`` / ``FLUX`` (largest first), a plain
``mag`` (smallest first), or, in a multi-band table with neither, the
``flux_jy_<b>`` / ``flux_<b>`` / ``mag_<b>`` of one band -- the band of the
position (modal ``pos_band``), else the band with the most finite values.  The
column and its order are written into the product's record
(``rank_column``, ``rank_order``, ``rank_band``).  A catalog with none of these is
UNVERIFIED ("no brightness column to rank by"); it is NEVER ranked by row order:
the first 1500 rows of an unsorted table are not its brightest (peppar bands
tables: median F212N 20.1 mag in the first 1500 rows, 20.6 in the table), and
tying them reads faint-star noise as an offset.

Unmeasured regions
------------------
A region is MEASURED only when it holds at least ``MIN_STARS`` stars on both
sides and the estimator found a coherent tie.  Everything else is reported BY
NAME with its reason (``thin``: too few stars, ``no_tie``: enough stars and no
coherent peak out to 30" -- which is what a shift larger than the window looks
like, ``empty``: under ``MIN_VALID_FRACTION`` of the region has data,
``unconfirmed``: a peak above the tolerance that is not trustworthy enough to
fail the region -- below).

A FAIL needs a peak that reproduces
-----------------------------------
A noise peak in a weak histogram can sit anywhere in the search window (the
peppar bands tables, ranked on faint stars, gave 67 regions at 111-9845 mas in
random directions, 61 of them at the 10 arcsec window), so a region FAILs only
when its peak above the tolerance REPRODUCES: re-measured at independent, wider
windows (``confirm_peak_windows``, the issue #158 guard; always run for a peak
above the tolerance, where ``measure_offset``'s own trigger covers only swept or
edge-riding peaks), EVERY probe must read the same peak, read it above the
tolerance too, and itself be a coherent tie (contrast at the estimator's floor).
The estimator's own guard accepts one agreeing probe; that is right for a guard
that must not reject a tie and wrong for a verdict that blocks a release on one
region's peak.  A peak riding the window edge (``window_edge_fraction`` ~1) is
trusted only if it does reproduce: a real tie reads the same offset at every
window that can contain it, a window-edge alias does not.  A peak that fails
this is ``unconfirmed``: not measured, so it can neither FAIL nor count toward
the 75% below, and the reason is in the region's ``note``.

No separate, higher contrast floor is applied to a FAIL.  Contrast depends on the
star count (a thin region with 71 stars read 9 for a genuine, twice-reproduced
2 arcsec offset in the synthetic tests), so a floor above the estimator's own
would reject real offsets in thin regions; the noise peaks that passed one probe
had contrast 5.0-6.5 and are rejected by the every-probe rule.

* any measured region above the tolerance            -> FAIL (blocks)
* nothing measured at all                            -> UNVERIFIED (blocks)
* measured regions cover less than
  ``MIN_MEASURED_AREA_FRACTION`` (75%) of the product's valid area
                                                      -> UNVERIFIED (blocks)
* otherwise                                          -> PASS, with the
  unmeasured regions still named in the record.

An UNVERIFIED verdict names the regions it did not look at, each with its
reason: in the product's ``reasons``, in the flat ``unmeasured_regions`` of its
record, and in the CLI's and ``stage_release``'s verdict text, so that an
override is never set without seeing them.

The area weight is the valid-pixel fraction for an image and 1 per populated
cell for a catalog.  75% is the largest share that lets a few corner regions of
a rotated mosaic go unmeasured but cannot let a whole visit's worth of regions
(a quarter to a third of a two- or three-visit mosaic) pass unseen.  Both
numbers were set before the real-data runs recorded in the pull request.

Not covered
-----------
* RESIDUAL images: the stars are subtracted, so there is nothing to measure.
  Reported ``NOT_CHECKABLE``, never as a pass; a run that has nothing else is
  UNVERIFIED.  MODEL images carry the fitted stars and ARE checked.
* A field with no reference catalog.  ``img_vs_ref`` and ``cat_vs_ref`` need a
  reference; without one the product is UNVERIFIED with the reason.  An
  image-vs-own-catalog agreement alone cannot certify the sky (both come from
  the same frames), and ``img_vs_cat`` is report-only, so it never passes or
  fails a product by itself.
* An input that cannot be read as what it is claimed to be (no celestial WCS,
  an image where a catalog belongs, non-numeric RA/Dec, a truncated file).
  That is a property of the input, not a measurement of the sky: the product is
  UNVERIFIED with ``unreadable: <ExceptionType>: <message>``, the run goes on to
  the next product, and the exit code is 2, never 1.
* Anything below ~100 mas.
"""
import glob
import hashlib
import json
import os
import re
import time

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.io.fits.verify import VerifyError
from astropy.io.registry import IORegistryError
from astropy.wcs import WCS, NoConvergence
from photutils.centroids import centroid_com, centroid_sources
from photutils.detection import find_peaks

from jwst_gc_pipeline.mast_names import proposal_id_from_filename

from .astrometry_offsets import (
    measure_offset, confirm_peak_windows, footprint_aligned_grid,
    DEFAULT_MIN_CONTRAST, WINDOW_EDGE_FRACTION, _footprint_cell_center_radec,
    _tangent_plane_xy, _rotate_xy)

# --- policy constants (documented above; fixed in advance) ---------------------
#: Per-region offset ceiling (mas) above which a coherent tie BLOCKS.
DEFAULT_TOL_MAS = 100.0
#: Regions per axis.  4x4, as in the prototype that measured the failures; the
#: finer per-tile maps belong to the checkpoint gates.
DEFAULT_GRID_N = 4
#: Pair-search windows (arcsec) swept by ``measure_offset``.  Past 30" the dense
#: reference's wrong-pair background makes a noise peak likely (the estimator
#: raises its own significance floor there), and the failures this gate targets
#: are all under 10".
SWEEP_WINDOWS_ARCSEC = (3.0, 10.0, 30.0)
#: Brightest stars kept per region on the product side.
MAX_STARS = 1500
#: Fewest stars a side may have for the region to be measurable.
MIN_STARS = 30
#: A region with less than this fraction of finite, non-zero pixels is "empty".
MIN_VALID_FRACTION = 0.3
#: Share of the product's valid area that must be MEASURED for a PASS.
MIN_MEASURED_AREA_FRACTION = 0.75
#: Reference-side padding (arcsec) around a region so pairs straddling its edge
#: are not lost; at least as large as the biggest swept window.
REF_PAD_ARCSEC = 35.0
#: Reference stars compared per product star (brightest first).
REF_PER_STAR = 4

#: Bumped when the measurement or what a verdict means changes, so a stored
#: record is not reused across a change of method.  3: ``img_vs_cat`` became
#: report-only, and the policy constants joined the record key.  4: catalogs
#: are ranked by an explicit brightness column (band-suffixed columns of the
#: multi-band tables included, never row order), the rule joined the record key,
#: and a FAIL needs a peak that reproduces at EVERY independent window
#: (``unconfirmed`` regions).
METHOD_VERSION = 4

#: Arms that are recorded and printed but never decide a verdict.  ``img_vs_gaia``
#: because Gaia is the frame, not the GC reference catalog; ``img_vs_cat`` until
#: the wd1 F187N / F212N interior readings are explained (a maintainer decision:
#: remove it from this tuple to make it block again).
REPORT_ONLY_ARMS = ("img_vs_gaia", "img_vs_cat")

PASS = "PASS"
FAIL = "FAIL"
UNVERIFIED = "UNVERIFIED"
NOT_CHECKABLE = "NOT_CHECKABLE"

#: Region statuses.  ``unconfirmed``: a peak above the tolerance that is not
#: trustworthy enough to FAIL the region (weak, riding the search-window edge,
#: or not reproduced at an independent window) -- NOT measured.
OK, BAD, NO_TIE, THIN, EMPTY, UNCONFIRMED = (
    "ok", "fail", "no_tie", "thin", "empty", "unconfirmed")
MEASURED_STATUSES = (OK, BAD)

#: Names of the override variable and its reason companion (same pattern as the
#: astrometry checkpoint overrides: the reason is stored ONLY with a used flag).
OVERRIDE_ENV = "ALLOW_MOSAIC_SKY_FAIL"

_GAIA_REFCAT_RE = re.compile(r"^gaia_refcat(?:_o\d{3})?\.fits$")
_OBS_RE = re.compile(r"^jw\d{5}-o(\d{3})")
_RESIDUAL_RE = re.compile(r"_residual_i2d\.fits$")
_MODEL_RE = re.compile(r"_model_i2d\.fits$")


#: What reading a product (a FITS image, a catalog table, a reference table, a
#: WCS) raises when the file is not what it is claimed to be.  A property of the
#: INPUT, not a measurement of the sky, so it must be reported as "could not
#: verify" and must never read as a measured FAIL or crash the run.  WCS errors
#: are ValueErrors; ``NoConvergence``, ``VerifyError`` and ``IORegistryError``
#: (``Table.read`` of a file that is not a table in any known format) are not.
INPUT_ERRORS = (ValueError, TypeError, AttributeError, KeyError, OSError, IndexError,
                NoConvergence, VerifyError, IORegistryError)


def describe_unreadable(err, limit=300):
    """``unreadable: <ExceptionType>: <message>`` -- one line, bounded."""
    msg = " ".join(str(err).split())
    if len(msg) > limit:
        msg = msg[:limit - 3] + "..."
    return f"unreadable: {type(err).__name__}: {msg}"


class SkyRegistrationError(RuntimeError):
    """An input the gate needs could not be read or understood.  The caller
    records the product as UNVERIFIED with this message; it is never a pass."""


# --- small helpers ---------------------------------------------------------------
def file_sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def infer_image_kind(path):
    """``"residual"``, ``"model"`` or ``"science"`` from a mosaic's filename."""
    name = os.path.basename(str(path))
    if _RESIDUAL_RE.search(name):
        return "residual"
    if _MODEL_RE.search(name):
        return "model"
    return "science"


def proposal_obs_from_name(name):
    """``(proposal, obs)`` from ``jwPPPPP-oOOO...`` as the strings the alignment
    registry uses (``("2221", "002")``), or ``(None, None)``."""
    base = os.path.basename(str(name))
    m = _OBS_RE.match(base)
    if m is None:
        return None, None
    try:
        proposal = proposal_id_from_filename(base)
    except ValueError:
        return None, None
    return proposal, m.group(1)


def _jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.generic):
        return _jsonable(obj.item())
    if isinstance(obj, float):
        return obj if np.isfinite(obj) else None
    return obj


def override_state(env=OVERRIDE_ENV):
    """What an operator did to this gate, for the record.

    Same convention as ``astrometry_checkpoint.gate_override_state``: the
    reason (``<VAR>_REASON``) is stored only alongside a USED override; the
    flag without a reason is recorded with an empty reason and named loudly by
    the caller.  Kept local so the gate does not import the checkpoint module.
    """
    used = os.environ.get(env, "").strip() == "1"
    reason_env = f"{env}_REASON"
    reason = os.environ.get(reason_env, "").strip()
    return dict(env=env, used=used, reason=reason if used else "",
                reason_env=reason_env)


# --- reference catalog -----------------------------------------------------------
def resolve_reference(field_dir, proposal=None, obs=None, explicit=None):
    """Locate the reference catalog for one observation.

    Returns ``dict(path, kind, reason)``; ``path`` is None when none applies and
    ``reason`` says why.  Follows the m2 checkpoint's rule
    (``cataloging._astrom_checkpoint_refcat``) so the two halves of the pipeline
    cannot disagree about which sky a field is tied to:

    1. ``explicit`` (``--refcat``);
    2. ``<field_dir>/catalogs/gaia_virac2_refcat*.fits``, chosen for THIS
       proposal/observation by ``astrometry_utils.pick_refcat`` (never "the last
       one alphabetically" -- gc2211 and ngc6334 each shipped a neighbour's);
    3. a field whose alignment frame is NOT VIRAC2 falls back to the Gaia seed
       catalog ``gaia_refcat[_oNNN].fits``; a VIRAC2-framed field never does
       (tying it to Gaia would swap the frame) and is reported as missing.
    """
    if explicit:
        if not os.path.exists(explicit):
            return dict(path=None, kind=None,
                        reason=f"--refcat {explicit} does not exist")
        return dict(path=explicit, kind="explicit", reason=None)
    from jwst_gc_pipeline.astrometry_utils import pick_refcat
    from jwst_gc_pipeline.reduction import alignment_config
    catdir = os.path.join(str(field_dir), "catalogs")
    cands = sorted(glob.glob(os.path.join(catdir, "gaia_virac2_refcat*.fits")))
    try:
        path = pick_refcat(cands, field=obs, proposal=proposal)
    except ValueError as err:
        return dict(path=None, kind=None, reason=f"ambiguous reference catalog: {err}")
    if path:
        return dict(path=path, kind="virac2+gaia", reason=None)
    required = alignment_config.reference_catalog_required(proposal, obs)
    if required:
        return dict(path=None, kind=None,
                    reason=(f"no gaia_virac2_refcat under {catdir} for proposal "
                            f"{proposal} obs {obs}, and that observation's alignment "
                            f"frame is VIRAC2 so the Gaia-only catalog is not a "
                            f"substitute"))
    gcands = sorted(p for p in glob.glob(os.path.join(catdir, "gaia_refcat*.fits"))
                    if _GAIA_REFCAT_RE.match(os.path.basename(p)))
    try:
        path = pick_refcat(gcands, field=obs, proposal=proposal)
    except ValueError as err:
        return dict(path=None, kind=None, reason=f"ambiguous reference catalog: {err}")
    if path:
        return dict(path=path, kind="gaia", reason=None)
    return dict(path=None, kind=None,
                reason=f"no gaia_virac2_refcat*.fits or gaia_refcat*.fits under {catdir}")


def load_reference(path):
    """The reference as arrays: ``dict(coords, mag, is_gaia, dense, n, path)``.

    Reads through ``visit_consensus.load_reference_catalog`` (the checkpoints'
    own reader) and adds the magnitude fallback the Gaia seed catalogs need
    (column ``mag``, not ``refmag``).
    """
    from .visit_consensus import load_reference_catalog
    try:
        ref = load_reference_catalog(path)
    except INPUT_ERRORS as err:
        raise SkyRegistrationError(f"cannot read reference catalog {path}: "
                                   f"{type(err).__name__}: {err}")
    table = ref["table"]
    n = len(ref["all"])
    mag = ref["mag"]
    if mag is None:
        for col in ("refmag", "mag"):
            if col in table.colnames:
                mag = np.asarray(table[col], dtype=float)
                break
    if mag is None:
        mag = np.full(n, np.nan)
    if "source" in table.colnames:
        src = np.asarray(table["source"]).astype(str)
        is_gaia = np.char.startswith(np.char.upper(src), "GAIA")
    else:
        is_gaia = np.ones(n, dtype=bool)
    return dict(coords=ref["all"], mag=np.asarray(mag, dtype=float), is_gaia=is_gaia,
                dense=bool(ref["dense"]), n=n, path=path)


# --- shipped catalog -------------------------------------------------------------
_RA_DEC_PAIRS = (("skycoord.ra", "skycoord.dec"), ("RA", "DEC"), ("ra", "dec"),
                 ("RA_ICRS", "DE_ICRS"), ("RAJ2000", "DEJ2000"))
#: Brightness columns of a single-band catalog, in order of preference.  A flux
#: ranks largest-first, a magnitude smallest-first.
_FLUX_COLUMNS = ("flux", "flux_fit", "flux_jy", "FLUX")
_MAG_COLUMNS = ("mag", "MAG")
#: A multi-band ("bands") table carries ``flux_jy_<band>`` / ``flux_<band>`` /
#: ``mag_<band>``.  ``<band>`` must look like a JWST filter (``f212n``,
#: ``F480M``, ``f150w2``): ``flux_err_f212n`` or ``flux_chi2_f212n`` are not
#: brightnesses of a band.
_BAND_COLUMN_RE = re.compile(r"^(flux_jy|flux|mag)_(f\d{3,4}[a-z]\d?)$", re.IGNORECASE)
DESCENDING, ASCENDING = "descending", "ascending"
#: The ranking rule, part of the record key: a record computed with another rule
#: used other stars and must not be reused.
RANK_RULE = ("plain: flux|flux_fit|flux_jy|FLUX desc, then mag|MAG asc; "
             "bands table: band = modal pos_band when it has a brightness column, else "
             "the band with the most finite values (reddest on a tie); "
             "flux_jy_<b>|flux_<b> desc, then mag_<b> asc; never row order")
NO_BRIGHTNESS_REASON = "no brightness column to rank by"


class UnrankableCatalogError(SkyRegistrationError):
    """The catalog has no brightness column the gate can rank by.  The gate
    keeps the brightest stars per region; with no brightness it would keep
    whichever rows come first, and a table not sorted by brightness would then
    tie faint stars that the reference mostly lacks.  So it does not measure."""


def _band_wavelength(band):
    """The number in a band name (``f212n`` -> 212): 'reddest' on a tie."""
    digits = re.sub(r"\D", "", band)
    return int(digits) if digits else 0


def choose_rank_column(tbl, names):
    """The column a catalog is ranked by, as ``dict(column, order, band, basis)``
    or None when it has no usable brightness column.

    1. a plain flux column (largest first), then a plain ``mag`` (smallest
       first) -- the per-filter catalogs;
    2. a multi-band table (only ``<kind>_<band>`` columns): the band whose
       position the row carries (the modal ``pos_band``) when it has a
       brightness column with finite values, else the band with the most finite
       values (the reddest on a tie).  Within the band, ``flux_jy_<b>`` then
       ``flux_<b>`` (largest first), then ``mag_<b>`` (smallest first).
    Row order is never a rank."""
    for col in _FLUX_COLUMNS:
        if col in names:
            return dict(column=col, order=DESCENDING, band=None, basis="plain flux column")
    for col in _MAG_COLUMNS:
        if col in names:
            return dict(column=col, order=ASCENDING, band=None, basis="plain mag column")
    by_band = {}
    for name in names:
        m = _BAND_COLUMN_RE.match(name)
        if m:
            by_band.setdefault(m.group(2).lower(), {})[m.group(1).lower()] = name

    def best_column(band):
        cols = by_band[band]
        for kind, order in (("flux_jy", DESCENDING), ("flux", DESCENDING),
                            ("mag", ASCENDING)):
            if kind in cols:
                vals = np.asarray(tbl[cols[kind]], dtype=float)
                n_finite = int(np.isfinite(vals).sum())
                if n_finite > 0:
                    return dict(column=cols[kind], order=order, band=band,
                                n_finite=n_finite)
        return None

    usable = {b: best_column(b) for b in by_band}
    usable = {b: c for b, c in usable.items() if c is not None}
    if not usable:
        return None
    if "pos_band" in names:
        pos = np.char.lower(np.char.strip(np.asarray(tbl["pos_band"]).astype(str)))
        values, counts = np.unique(pos, return_counts=True)
        modal = str(values[np.argmax(counts)])
        if modal in usable:
            return dict(usable[modal], basis=f"band of the position (pos_band={modal})")
    band = max(usable, key=lambda b: (usable[b]["n_finite"], _band_wavelength(b)))
    return dict(usable[band], basis="band with the most finite values")


def load_catalog(path):
    """A shipped catalog as ``dict(coords, rank, n_rows, n_used, ranked_by,
    rank_column, rank_order, rank_band, rank_basis)``.

    Rows that are saturated, replaced-saturated or have no finite brightness
    are dropped (their positions are not measured centroids).  ``rank`` orders
    the rest brightest-first (larger = brighter, whichever way the column
    runs); ``rank_column`` / ``rank_order`` / ``rank_band`` say what it was
    ranked by and are written into the product's record.  A catalog with no
    brightness column raises :class:`UnrankableCatalogError` -- it is never
    ranked by row order.
    """
    if not str(path).endswith((".fits", ".fit", ".fits.gz")):
        raise SkyRegistrationError(f"{path}: only FITS catalogs are supported")
    try:
        with fits.open(path, memmap=True) as hdul:
            if not isinstance(hdul[1], (fits.BinTableHDU, fits.TableHDU)):
                raise TypeError(
                    f"{path}: extension 1 is a {type(hdul[1]).__name__}, not a table -- "
                    f"this is not a catalog")
            tbl = hdul[1].data
            names = list(tbl.columns.names)
            pair = next((p for p in _RA_DEC_PAIRS if p[0] in names and p[1] in names), None)
            if pair is None:
                raise SkyRegistrationError(
                    f"{path}: no RA/Dec column pair among {[p for p in _RA_DEC_PAIRS]} "
                    f"(columns: {names[:12]}...)")
            ra = np.asarray(tbl[pair[0]], dtype=float)
            dec = np.asarray(tbl[pair[1]], dtype=float)
            choice = choose_rank_column(tbl, names)
            if choice is None:
                raise UnrankableCatalogError(
                    f"{NO_BRIGHTNESS_REASON} ({path}; need one of {list(_FLUX_COLUMNS)}, "
                    f"{list(_MAG_COLUMNS)}, or flux_jy_<band> / flux_<band> / mag_<band>; "
                    f"columns: {names[:12]}...)")
            brightness = np.asarray(tbl[choice["column"]], dtype=float)
            bad = np.zeros(len(ra), dtype=bool)
            for col in ("is_saturated", "replaced_saturated"):
                if col in names:
                    bad |= np.asarray(tbl[col], dtype=bool)
    except OSError as err:
        raise SkyRegistrationError(f"cannot read catalog {path}: {err}")
    # (IndexError / KeyError / TypeError / ValueError -- no extension 1, a
    # non-numeric RA/Dec -- are INPUT_ERRORS: `check_product` reports them as
    # ``unreadable: <ExceptionType>: <message>`` rather than as a measurement.)
    ok = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(brightness) & ~bad
    n_rows = int(len(ra))
    ra, dec = ra[ok], dec[ok]
    brightness = brightness[ok]
    rank = brightness if choice["order"] == DESCENDING else -brightness
    return dict(coords=SkyCoord(ra * u.deg, dec * u.deg, frame="icrs"), rank=rank,
                n_rows=n_rows, n_used=int(ok.sum()), ranked_by=choice["column"],
                rank_column=choice["column"], rank_order=choice["order"],
                rank_band=choice["band"], rank_basis=choice["basis"])


def rank_fields(catalog):
    """``rank_column`` / ``rank_order`` / ``rank_band`` of a loaded catalog (or
    of None) as the dict a record stores."""
    if catalog is None:
        return dict(rank_column=None, rank_order=None, rank_band=None)
    return dict(rank_column=catalog["rank_column"], rank_order=catalog["rank_order"],
                rank_band=catalog["rank_band"])


# --- star detection on a mosaic -----------------------------------------------------
def detect_region_stars(data, x0, x1, y0, y1, nstar=MAX_STARS, min_stars=MIN_STARS):
    """Bright, unsaturated stars centroided in ``data[y0:y1, x0:x1]``.

    Returns ``dict(valid_fraction, x, y, reason)``; ``x``/``y`` are full-image
    pixel centroids, None when the region is empty or holds too few peaks.
    Saturated cores are NaN in a JWST mosaic, so a peak is dropped when its 7x7
    box has any non-finite pixel -- a saturated star's centroid is the edge of
    the hole, not the star.
    """
    sub = np.asarray(data[y0:y1, x0:x1], dtype=np.float32)
    fin = np.isfinite(sub) & (sub != 0)
    frac = float(fin.mean()) if fin.size else 0.0
    if frac < MIN_VALID_FRACTION:
        return dict(valid_fraction=frac, x=None, y=None,
                    reason=f"only {100 * frac:.0f}% of the region has data")
    vals = sub[fin]
    rng = np.random.default_rng(0)
    samp = vals if vals.size < 2_000_000 else rng.choice(vals, 2_000_000, replace=False)
    _, med, std = sigma_clipped_stats(samp, sigma=3)
    work = np.where(fin, sub, med)
    peaks = find_peaks(work, threshold=med + 10 * std, box_size=9, border_width=8)
    if peaks is None or len(peaks) < min_stars:
        n = 0 if peaks is None else len(peaks)
        return dict(valid_fraction=frac, x=None, y=None,
                    reason=f"{n} peaks above 10 sigma (< {min_stars})")
    peaks.sort("peak_value", reverse=True)
    x = np.asarray(peaks["x_peak"])
    y = np.asarray(peaks["y_peak"])
    keep = np.array([fin[yy - 3:yy + 4, xx - 3:xx + 4].all() for xx, yy in zip(x, y)])
    x, y = x[keep][:nstar], y[keep][:nstar]
    if len(x) < min_stars:
        return dict(valid_fraction=frac, x=None, y=None,
                    reason=f"{len(x)} unsaturated peaks (< {min_stars})")
    xc, yc = centroid_sources(work, x, y, box_size=7, centroid_func=centroid_com)
    good = np.isfinite(xc) & np.isfinite(yc)
    return dict(valid_fraction=frac, x=xc[good] + x0, y=yc[good] + y0, reason=None)


# --- one region's tie -------------------------------------------------------------
def _reproduction(conf, tol_mas):
    """Did a peak above ``tol_mas`` reproduce at the independent windows?

    ``conf`` is ``confirm_peak_windows``'s answer.  True only when EVERY probe
    that could be measured reads the same peak (within the probe's own
    tolerance), reads it above ``tol_mas`` too, and is itself a coherent tie
    (contrast at the estimator's floor).  A real rigid offset is a property of
    the two source lists and reads the same at every window that can contain it;
    a noise peak does not.  ``confirm_peak_windows`` itself accepts ONE agreeing
    probe (``any``), which is the right call for a guard that must not reject a
    tie, and the wrong one for a verdict that FAILs a region on the strength of
    it: measured on peppar bands tables, noise peaks of contrast 5.0-6.5 were
    "confirmed" by one probe (contrast 3.5-4.7) while the other probe read
    something else.  The probe agreement tolerance is also hundreds of mas, so
    agreement alone cannot separate a 110 mas noise peak from a 10 mas tie;
    hence the probe must read the peak above the gate tolerance.

    None when no probe could run (undetermined, which is not a confirmation)."""
    probes = [dict(window_arcsec=p["window_arcsec"], off=p.get("off"),
                   contrast=p.get("contrast"), agrees=p.get("agrees"))
              for p in conf.get("probes", []) if p.get("dra") is not None]
    for p in probes:
        for k in ("off", "contrast"):
            if p[k] is not None:
                p[k] = round(float(p[k]), 1)
        p["agrees"] = bool(p["agrees"])
    if not probes:
        return dict(reproduced=None, probes=[])
    hit = all(p["agrees"] and p["off"] is not None and p["off"] > tol_mas
              and p["contrast"] is not None and p["contrast"] >= DEFAULT_MIN_CONTRAST
              for p in probes)
    return dict(reproduced=bool(hit), probes=probes)


def region_tie(product, reference, windows=SWEEP_WINDOWS_ARCSEC, tol_mas=None):
    """The sanctioned offset-histogram tie between two ``SkyCoord`` lists, as a
    plain dict, or None when it could not be formed.

    ``measure_offset`` already re-measures a swept or edge-riding peak at
    independent windows (``confirm_windows``).  A peak ABOVE ``tol_mas`` is what
    can fail a region, so with ``tol_mas`` given it is always re-measured --
    including a small-offset noise peak in the middle of its window, which the
    estimator's own trigger leaves alone -- and ``reproduced`` / ``probes`` say
    whether it came back above the tolerance at an independent window.
    ``window_edge_fraction`` (offset / window; ~1 is a window-edge peak, issue
    #158) is recorded either way."""
    r = measure_offset(product, reference, maxsep=windows[0] * u.arcsec,
                       sweep_windows=windows, confirm_windows=True)
    if r is None:
        return None
    out = {}
    for k in ("dra", "ddec", "off", "contrast"):
        out[k] = round(float(r[k]), 1)
    out["npairs"] = int(r["npairs"])
    out["window_arcsec"] = float(r["window_arcsec"])
    out["window_edge_fraction"] = round(float(r["window_edge_fraction"]), 3)
    out["ok"] = bool(r["ok"])
    out["swept"] = bool(r["swept"])
    out["alias_rejected"] = bool(r.get("alias_rejected"))
    if tol_mas is not None and out["ok"] and out["off"] > tol_mas:
        conf = r.get("window_confirmation")
        if conf is None:
            conf = confirm_peak_windows(product, reference, r)
        out.update(_reproduction(conf, tol_mas))
    return out


def _probe_text(probes):
    return "; ".join(
        f"{p['window_arcsec']:.1f}\": {p['off']:.0f} mas, contrast {p['contrast']:.1f}, "
        f"{'agrees' if p['agrees'] else 'disagrees'}" for p in probes
        if p.get("off") is not None and p.get("contrast") is not None)


def untrusted_fail_reason(tie):
    """Why a peak above the tolerance is not trustworthy enough to FAIL a region,
    or None when it is.  A FAIL needs positive evidence, so a tie that carries
    none of the confirmation fields (``reproduced``) is untrusted too."""
    edge = tie.get("window_edge_fraction")
    edge_txt = ("" if edge is None else f"; off/window = {edge:.2f}"
                + (" (rides the window edge, issue #158)" if edge >= WINDOW_EDGE_FRACTION
                   else ""))
    if tie.get("alias_rejected"):
        return "the peak did not reproduce at an independent window" + edge_txt
    reproduced = tie.get("reproduced")
    if reproduced is False:
        probes = _probe_text(tie.get("probes") or [])
        return ("the peak above the tolerance did not reproduce at every independent "
                "window" + (f" ({probes})" if probes else "") + edge_txt)
    if reproduced is None:
        return ("the peak above the tolerance could not be re-measured at an "
                "independent window" + edge_txt)
    return None


def classify_region(n_product, n_reference, tie, tol_mas, min_stars=MIN_STARS):
    """``ok`` / ``fail`` / ``unconfirmed`` / ``no_tie`` / ``thin``.

    ``fail`` is a coherent tie above ``tol_mas`` that reproduces at every
    independent window (:func:`untrusted_fail_reason`); an above-tolerance peak
    that does not is
    ``unconfirmed`` -- not measured, named, never a FAIL.  ``empty`` is assigned
    by the caller (no data to look at)."""
    if n_product < min_stars or n_reference < min_stars:
        return THIN
    if tie is None:
        return NO_TIE
    if tie.get("alias_rejected"):
        return UNCONFIRMED
    if not tie["ok"]:
        return NO_TIE
    if tie["off"] <= tol_mas:
        return OK
    return UNCONFIRMED if untrusted_fail_reason(tie) else BAD


def _classified_region(ix, iy, ra, dec, weight, n_prod, n_ref, tie, tol_mas):
    """A measured region: its status by :func:`classify_region`, and for an
    ``unconfirmed`` one the reason in ``note``."""
    status = classify_region(n_prod, n_ref, tie, tol_mas)
    note = untrusted_fail_reason(tie) if status == UNCONFIRMED else None
    return _region(ix, iy, ra, dec, weight, status, n_prod, n_ref, tie, note)


def _region(ix, iy, ra, dec, weight, status, n_prod=0, n_ref=0, tie=None, note=None):
    return dict(name=f"r{ix}-{iy}", ix=int(ix), iy=int(iy),
                ra=None if ra is None else round(float(ra), 5),
                dec=None if dec is None else round(float(dec), 5),
                weight=round(float(weight), 4), status=status,
                n_product=int(n_prod), n_reference=int(n_ref), tie=tie, note=note)


# --- arms and verdicts ----------------------------------------------------------------
#: What each unmeasured-region reason means, for the UNVERIFIED message.
UNMEASURED_MEANING = {
    NO_TIE: "enough stars on both sides but no coherent offset peak out to 30 arcsec",
    UNCONFIRMED: ("an offset above the tolerance was seen but is not trustworthy enough to "
                  "fail the region (it did not reproduce at every independent window, or "
                  "was riding the window edge)"),
    THIN: f"fewer than {MIN_STARS} stars on one side",
    EMPTY: f"under {100 * MIN_VALID_FRACTION:.0f}% of the region has data",
}


def format_unmeasured(unmeasured, with_meaning=True):
    """``r0-1 [no_tie], r2-3 [thin]`` for a list of unmeasured-region dicts
    (``name`` and ``reason``/``status``), followed by a legend of the reasons
    that occur.  This is the text an UNVERIFIED verdict carries, so that nobody
    sets an override without seeing WHICH regions were not looked at."""
    if not unmeasured:
        return ""
    codes = [u.get("reason") or u.get("status") for u in unmeasured]
    text = ", ".join(f"{u['name']} [{c}]" for u, c in zip(unmeasured, codes))
    if with_meaning:
        legend = "; ".join(f"{c} = {UNMEASURED_MEANING[c]}"
                           for c in dict.fromkeys(codes) if c in UNMEASURED_MEANING)
        if legend:
            text += f"  ({legend})"
    return text


def unmeasured_regions(rec):
    """Every unmeasured region of a product record's blocking arms, flat:
    ``[{arm, name, reason, note}]``.  Empty for a product with none."""
    out = []
    for arm_name, arm in (rec.get("arms") or {}).items():
        if not arm.get("blocking"):
            continue
        for u in arm.get("unmeasured") or []:
            out.append(dict(arm=arm_name, name=u["name"],
                            reason=u.get("reason") or u.get("status"),
                            note=u.get("note")))
    return out


def summarize_arm(regions, tol_mas=DEFAULT_TOL_MAS,
                  min_area_fraction=MIN_MEASURED_AREA_FRACTION, blocking=True):
    """Verdict and statistics for one arm's list of region dicts.

    The rule is the one in the module docstring.  ``unmeasured`` names every
    region with data that was not measured, with its status and note, so a PASS
    never hides where it did not look.
    """
    measured = [r for r in regions if r["status"] in MEASURED_STATUSES]
    failed = [r for r in regions if r["status"] == BAD]
    # ``reason`` is the status code (no_tie / thin / empty); ``status`` is kept
    # for older readers.  Regions with no data at all (weight 0, outside the
    # footprint) are not "unmeasured" -- except when NOTHING was measured, where
    # every region is named so that an all-empty product still says where.
    unmeasured = [dict(name=r["name"], status=r["status"], reason=r["status"],
                       note=r.get("note"), weight=r["weight"])
                  for r in regions if r["status"] not in MEASURED_STATUSES
                  and (r["weight"] > 0 or not measured)]
    total_w = sum(r["weight"] for r in regions)
    meas_w = sum(r["weight"] for r in measured)
    frac = meas_w / total_w if total_w > 0 else 0.0
    offs = [r["tie"]["off"] for r in measured]
    reasons = []
    if failed:
        verdict = FAIL
        worst = max(failed, key=lambda r: r["tie"]["off"])
        reasons.append(
            f"{len(failed)} region(s) coherently tied more than {tol_mas:.0f} mas off "
            f"the reference: " + ", ".join(
                f"{r['name']} ({r['tie']['off']:.0f} mas)" for r in failed)
            + f"; worst {worst['name']} {worst['tie']['off']:.0f} mas")
    elif not measured:
        verdict = UNVERIFIED
        reasons.append("no region could be measured -- nothing was checked; unmeasured: "
                       + (format_unmeasured(unmeasured) or "(no region has any data)"))
    elif frac < min_area_fraction:
        verdict = UNVERIFIED
        reasons.append(
            f"measured regions cover {100 * frac:.0f}% of the valid area "
            f"(< {100 * min_area_fraction:.0f}%); unmeasured: "
            + format_unmeasured(unmeasured))
    else:
        verdict = PASS
    if not blocking and verdict == FAIL:
        # report-only arms are recorded and printed, never gated
        reasons.append("(report-only arm: not blocking)")
    return dict(
        verdict=verdict, blocking=bool(blocking), tol_mas=float(tol_mas),
        n_regions=len(regions), n_measured=len(measured), n_fail=len(failed),
        measured_area_fraction=round(frac, 3),
        worst_off_mas=max(offs) if offs else None,
        median_off_mas=float(np.median(offs)) if offs else None,
        failed_regions=[r["name"] for r in failed], unmeasured=unmeasured,
        reasons=reasons, regions=regions)


def product_verdict(arms, kind, image_kind=None, has_reference=True):
    """Combine a product's arms into ``(verdict, reasons)``.

    * a residual image is ``NOT_CHECKABLE``;
    * any blocking arm that FAILed -> FAIL;
    * the PRIMARY arm (``img_vs_ref`` / ``cat_vs_ref``) must be PASS, else the
      product is UNVERIFIED -- that includes a product with no reference at all;
    * the report-only arms (``REPORT_ONLY_ARMS``: ``img_vs_cat``,
      ``img_vs_gaia``) are recorded but never refuse an image, whatever they
      read; the primary arm already covers the sky and the shipped catalog is
      checked in its own right as a product (``cat_vs_ref``).
    """
    if kind == "image" and image_kind == "residual":
        return NOT_CHECKABLE, ["residual image: the stars are subtracted, nothing to measure"]
    primary = "img_vs_ref" if kind == "image" else "cat_vs_ref"
    reasons = []
    for name, arm in arms.items():
        if arm["blocking"] and arm["verdict"] == FAIL:
            reasons += [f"{name}: {r}" for r in arm["reasons"]]
    if reasons:
        return FAIL, reasons
    if not has_reference or primary not in arms:
        return UNVERIFIED, ["no reference catalog: nothing ties this product to the sky"]
    if arms[primary]["verdict"] != PASS:
        return UNVERIFIED, [f"{primary}: {r}" for r in arms[primary]["reasons"]]
    return PASS, []


def describe_unverified(records, max_products=6):
    """Which products could not be verified and WHERE, as one text block for the
    verdict line: per UNVERIFIED product its unmeasured regions with their
    reasons, or (no regions: no reference, unreadable, coverage) its first
    reason.  Capped at ``max_products`` products; the per-product lines printed
    above carry the rest."""
    bad = [r for r in records if r["verdict"] == UNVERIFIED]
    lines = []
    for r in bad[:max_products]:
        regions = r.get("unmeasured_regions") or []
        if regions:
            by_arm = {}
            for u in regions:
                by_arm.setdefault(u["arm"], []).append(u)
            where = "; ".join(f"{arm}: {format_unmeasured(us, with_meaning=False)}"
                              for arm, us in by_arm.items())
        else:
            where = (r.get("reasons") or ["no reason recorded"])[0]
        lines.append(f"{r['label']} -- {where}")
    if len(bad) > max_products:
        lines.append(f"... and {len(bad) - max_products} more UNVERIFIED product(s) "
                     f"(named in the per-product lines and the JSON record)")
    return "\n".join(lines)


def aggregate_verdict(records):
    """Field-level verdict over per-product records ``(verdict, reasons)``.

    FAIL if any product failed; else UNVERIFIED if any product is UNVERIFIED or
    if nothing was actually checked (every product NOT_CHECKABLE, or no
    products); else PASS.  Exit codes match the other release gates: 0 / 1 / 2.
    """
    verdicts = [r["verdict"] for r in records]
    if FAIL in verdicts:
        return FAIL, 1
    if UNVERIFIED in verdicts:
        return UNVERIFIED, 2
    if PASS not in verdicts:
        return UNVERIFIED, 2
    return PASS, 0


# --- measuring an image -----------------------------------------------------------
def _padded_box(rx, ry, x0, x1, y0, y1, pad):
    return (rx > x0 - pad) & (rx < x1 + pad) & (ry > y0 - pad) & (ry < y1 + pad)


def measure_image(path, reference, partner=None, grid_n=DEFAULT_GRID_N,
                  tol_mas=DEFAULT_TOL_MAS, windows=SWEEP_WINDOWS_ARCSEC,
                  verbose=False):
    """Per-region arms for one mosaic.  ``reference`` / ``partner`` come from
    :func:`load_reference` / :func:`load_catalog` (either may be None).
    Returns ``{arm: summarize_arm(...)}``; an arm with no list is omitted.
    """
    arms_regions = {"img_vs_ref": [], "img_vs_gaia": [], "img_vs_cat": []}
    try:
        hdul = fits.open(path, memmap=True)
    except OSError as err:
        raise SkyRegistrationError(f"cannot open {path} as FITS: {err}")
    with hdul:
        hdu = hdul["SCI"] if "SCI" in hdul else hdul[0]
        wcs = WCS(hdu.header, relax=True).celestial
        if wcs.naxis != 2:
            raise ValueError(
                f"{path}: no celestial WCS (CTYPE1/2 = "
                f"{hdu.header.get('CTYPE1')!r}/{hdu.header.get('CTYPE2')!r}); the "
                f"image's sky positions cannot be read")
        data = hdu.data
        if data is None or data.ndim != 2:
            raise SkyRegistrationError(f"{path}: no 2-D image data")
        ny, nx = data.shape
        scale = float(np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))) * 3600.0)
        pad = REF_PAD_ARCSEC / scale
        rx = ry = cx = cy = None
        if reference is not None:
            rx, ry = wcs.world_to_pixel(reference["coords"])
        if partner is not None:
            cx, cy = wcs.world_to_pixel(partner["coords"])
        use_gaia = reference is not None and reference["dense"]
        for i in range(grid_n):
            for j in range(grid_n):
                x0, x1 = int(i * nx / grid_n), int((i + 1) * nx / grid_n)
                y0, y1 = int(j * ny / grid_n), int((j + 1) * ny / grid_n)
                det = detect_region_stars(data, x0, x1, y0, y1)
                weight = det["valid_fraction"]
                cen = wcs.pixel_to_world((x0 + x1) / 2, (y0 + y1) / 2)
                ra, dec = cen.ra.deg, cen.dec.deg
                if det["x"] is None:
                    status = EMPTY if weight < MIN_VALID_FRACTION else THIN
                    for arm in ("img_vs_ref", "img_vs_gaia", "img_vs_cat"):
                        if (arm == "img_vs_ref" and reference is not None) or \
                           (arm == "img_vs_cat" and partner is not None) or \
                           (arm == "img_vs_gaia" and use_gaia):
                            arms_regions[arm].append(
                                _region(i, j, ra, dec, weight, status, 0, 0, None,
                                        det["reason"]))
                    continue
                stars = wcs.pixel_to_world(det["x"], det["y"])
                n = len(det["x"])
                if reference is not None:
                    inr = np.where(_padded_box(rx, ry, x0, x1, y0, y1, pad))[0]
                    idx = inr[np.argsort(reference["mag"][inr])][:REF_PER_STAR * n]
                    tie = (region_tie(stars, reference["coords"][idx], windows, tol_mas)
                           if n >= MIN_STARS and len(idx) >= MIN_STARS else None)
                    arms_regions["img_vs_ref"].append(
                        _classified_region(i, j, ra, dec, weight, n, len(idx), tie,
                                           tol_mas))
                    if use_gaia:
                        gi = inr[reference["is_gaia"][inr]]
                        gi = gi[np.argsort(reference["mag"][gi])][:REF_PER_STAR * n]
                        gtie = (region_tie(stars, reference["coords"][gi], windows, tol_mas)
                                if len(gi) >= MIN_STARS else None)
                        arms_regions["img_vs_gaia"].append(
                            _classified_region(i, j, ra, dec, weight, n, len(gi), gtie,
                                               tol_mas))
                if partner is not None:
                    inc = np.where(_padded_box(cx, cy, x0, x1, y0, y1, pad))[0]
                    idx = inc[np.argsort(-partner["rank"][inc])][:REF_PER_STAR * n]
                    tie = (region_tie(stars, partner["coords"][idx], windows, tol_mas)
                           if len(idx) >= MIN_STARS else None)
                    arms_regions["img_vs_cat"].append(
                        _classified_region(i, j, ra, dec, weight, n, len(idx), tie,
                                           tol_mas))
                if verbose:
                    print(f"    region r{i}-{j}: {n} stars", flush=True)
    arms = {}
    for name, regs in arms_regions.items():
        if regs:
            arms[name] = summarize_arm(regs, tol_mas,
                                       blocking=(name not in REPORT_ONLY_ARMS))
    return arms


# --- measuring a catalog (also the catalog-only path) -----------------------------------
def catalog_grid(coords, grid_n=DEFAULT_GRID_N):
    """A ``grid_n`` x ``grid_n`` footprint-aligned grid over the catalog's own
    sky footprint, in the geometry ``footprint_aligned_grid`` fits (rotated to
    the minimum bounding rectangle, so a roll-angle mosaic is not binned in a
    bounding box that is mostly empty).  Returns the grid dict, or None."""
    fit = footprint_aligned_grid(coords, cell_arcsec=1.0e9)
    if not fit["ok"]:
        return None
    grid = dict(fit)
    grid["n_u"] = grid["n_v"] = int(grid_n)
    grid["cell_u_arcsec"] = fit["cell_u_arcsec"] / grid_n   # n_u was 1: this is the extent
    grid["cell_v_arcsec"] = fit["cell_v_arcsec"] / grid_n
    return grid


def _grid_fx_fy(coords, grid):
    """Continuous footprint-grid coordinates (cell units) of ``coords``."""
    x, y = _tangent_plane_xy(coords.ra.deg, coords.dec.deg, grid["ra0"], grid["dec0"])
    uu, vv = _rotate_xy(x, y, grid["pa_deg"])
    return ((uu - grid["u_min"]) / grid["cell_u_arcsec"],
            (vv - grid["v_min"]) / grid["cell_v_arcsec"])


def measure_catalog(catalog, reference, grid_n=DEFAULT_GRID_N, tol_mas=DEFAULT_TOL_MAS,
                    windows=SWEEP_WINDOWS_ARCSEC):
    """``cat_vs_ref`` arm for a catalog, with regions from the catalog's own
    footprint.  ``catalog`` / ``reference`` come from :func:`load_catalog` /
    :func:`load_reference`."""
    grid = catalog_grid(catalog["coords"], grid_n)
    if grid is None:
        raise SkyRegistrationError("catalog has too few positions to define a footprint")
    cfx, cfy = _grid_fx_fy(catalog["coords"], grid)
    # the grid is fitted to these rows, so the extreme one sits exactly on the
    # upper edge; keep it in the last cell rather than dropping it
    cfx = np.minimum(cfx, grid_n - 1e-9)
    cfy = np.minimum(cfy, grid_n - 1e-9)
    rfx, rfy = _grid_fx_fy(reference["coords"], grid)
    pad_u = REF_PAD_ARCSEC / grid["cell_u_arcsec"]
    pad_v = REF_PAD_ARCSEC / grid["cell_v_arcsec"]
    regions = []
    for i in range(grid_n):
        for j in range(grid_n):
            ra, dec = _footprint_cell_center_radec(i, j, grid)
            inside = np.where((cfx >= i) & (cfx < i + 1) & (cfy >= j) & (cfy < j + 1))[0]
            if len(inside) == 0:
                regions.append(_region(i, j, ra, dec, 0.0, EMPTY, note="no catalog rows"))
                continue
            sel = inside[np.argsort(-catalog["rank"][inside])][:MAX_STARS]
            near = np.where((rfx > i - pad_u) & (rfx < i + 1 + pad_u)
                            & (rfy > j - pad_v) & (rfy < j + 1 + pad_v))[0]
            near = near[np.argsort(reference["mag"][near])][:REF_PER_STAR * len(sel)]
            tie = (region_tie(catalog["coords"][sel], reference["coords"][near], windows,
                              tol_mas)
                   if len(sel) >= MIN_STARS and len(near) >= MIN_STARS else None)
            regions.append(_classified_region(i, j, ra, dec, 1.0, len(sel), len(near),
                                              tie, tol_mas))
    return {"cat_vs_ref": summarize_arm(regions, tol_mas)}


# --- records, keyed on content ---------------------------------------------------------
def record_key(product_sha, reference_sha, partner_sha, grid_n, tol_mas, windows):
    """What a stored record must have been computed from to be reused: the
    product's bytes, the reference's bytes, the partner catalog's bytes (or
    None), the grid, the tolerance, the windows, the policy constants that
    decide whether a region is measured and whether the product passes
    (``MIN_STARS``, ``MAX_STARS``, ``MIN_VALID_FRACTION``,
    ``MIN_MEASURED_AREA_FRACTION``), the ranking rule
    that decides WHICH stars of a catalog are measured (``RANK_RULE``) and the
    method version.  Any change to one makes the record stale -- a changed
    threshold or a changed choice of stars must not be answered with a verdict
    computed under the old one.  The constants are read at call time."""
    blob = json.dumps([product_sha, reference_sha, partner_sha, int(grid_n),
                       float(tol_mas), [float(w) for w in windows],
                       int(MIN_STARS), int(MAX_STARS), float(MIN_VALID_FRACTION),
                       float(MIN_MEASURED_AREA_FRACTION), RANK_RULE, METHOD_VERSION])
    return hashlib.sha256(blob.encode()).hexdigest()


def record_path(record_dir, product_sha):
    return os.path.join(str(record_dir), f"mosaic_sky_{product_sha[:20]}.json")


def load_fresh_record(record_dir, product_sha, key):
    """The stored record for this product when it was computed from exactly
    ``key``, else None.  A record that cannot be parsed is treated as absent."""
    if not record_dir:
        return None
    path = record_path(record_dir, product_sha)
    try:
        with open(path) as fh:
            rec = json.load(fh)
    except (OSError, ValueError):
        return None
    if rec.get("key") != key or rec.get("method_version") != METHOD_VERSION:
        return None
    return rec


def write_record(record_dir, rec):
    """Write ``rec`` atomically; returns the path, or None if the directory is
    not writable (the run still reports, it just cannot be reused)."""
    if not record_dir:
        return None
    path = record_path(record_dir, rec["product"]["sha256"])
    try:
        os.makedirs(str(record_dir), exist_ok=True)
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(_jsonable(rec), fh, indent=1)
        os.replace(tmp, path)
    except OSError as err:
        print(f"  WARNING: could not write record {path}: {err}", flush=True)
        return None
    return path


def _blank_record(path, kind, image_kind, label, reference_info, grid_n, tol_mas, windows):
    return dict(schema=1, method_version=METHOD_VERSION, label=label,
                product=dict(path=str(path), kind=kind, image_kind=image_kind,
                             sha256=None),
                partner_catalog=None, reference=dict(
                    path=reference_info.get("path"), kind=reference_info.get("kind"),
                    sha256=None, note=reference_info.get("reason")),
                params=dict(grid_n=grid_n, tol_mas=tol_mas, windows=list(windows),
                            min_stars=MIN_STARS, max_stars=MAX_STARS,
                            min_measured_area_fraction=MIN_MEASURED_AREA_FRACTION,
                            rank_rule=RANK_RULE),
                # what a catalog product was ranked by (None for an image, and
                # for a catalog that could not be read or ranked)
                rank_column=None, rank_order=None, rank_band=None,
                arms={}, verdict=UNVERIFIED, reasons=[], reused=False)


def unverified_record(path, kind, reason, *, image_kind=None, label=None,
                      reference_info=None, grid_n=DEFAULT_GRID_N, tol_mas=DEFAULT_TOL_MAS,
                      windows=SWEEP_WINDOWS_ARCSEC):
    """An UNVERIFIED record for a product whose processing could not be
    completed (what :func:`check_product` returns for an unreadable input, built
    for the caller that has to make one itself so that ONE bad product never
    ends a run).  Never stored: it is a fact about this run, not a measurement."""
    rec = _blank_record(path, kind, image_kind,
                        label or os.path.basename(str(path)), reference_info or {},
                        grid_n, tol_mas, windows)
    rec["reasons"] = [reason]
    rec["unmeasured_regions"] = []
    rec["generated"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    return rec


def check_product(path, kind, *, reference_info, reference=None, partner_path=None,
                  image_kind=None, grid_n=DEFAULT_GRID_N, tol_mas=DEFAULT_TOL_MAS,
                  windows=SWEEP_WINDOWS_ARCSEC, record_dir=None, reuse=True,
                  label=None, verbose=True):
    """Check one product and return its record (reusing a fresh stored one).

    ``kind`` is ``"image"`` or ``"catalog"``.  ``reference_info`` is the dict
    from :func:`resolve_reference`; ``reference`` is the loaded array dict (it
    is loaded lazily from ``reference_info`` when needed and absent).  A
    product that cannot be read is recorded UNVERIFIED with the reason -- never
    skipped, never a pass.
    """
    t0 = time.time()
    label = label or os.path.basename(str(path))
    if kind == "image" and image_kind is None:
        image_kind = infer_image_kind(path)
    rec = _blank_record(path, kind, image_kind, label, reference_info, grid_n, tol_mas,
                        windows)
    if kind == "image" and image_kind == "residual":
        rec["verdict"], rec["reasons"] = product_verdict({}, kind, image_kind)
        rec["product"]["sha256"] = None
        if verbose:
            print(f"  {label}: {NOT_CHECKABLE} ({rec['reasons'][0]})", flush=True)
        return rec
    if not os.path.exists(str(path)):
        rec["reasons"] = [f"product not on disk: {path}"]
        return rec
    arms = {}
    errored = False
    try:
        rec["product"]["sha256"] = file_sha256(path)
        ref_sha = file_sha256(reference_info["path"]) if reference_info.get("path") else None
        rec["reference"]["sha256"] = ref_sha
        part_sha = None
        if partner_path:
            if os.path.exists(str(partner_path)):
                part_sha = file_sha256(partner_path)
            rec["partner_catalog"] = dict(path=str(partner_path), sha256=part_sha)
        key = record_key(rec["product"]["sha256"], ref_sha, part_sha, grid_n, tol_mas,
                         windows)
        rec["key"] = key
        if reuse:
            stored = load_fresh_record(record_dir, rec["product"]["sha256"], key)
            if stored is not None:
                stored["reused"] = True
                if verbose:
                    print(f"  {label}: {stored['verdict']} (fresh record reused)",
                          flush=True)
                return stored
        if reference_info.get("path") is None:
            rec["reasons"] = [reference_info.get("reason") or "no reference catalog"]
            ref = None
        else:
            ref = reference or load_reference(reference_info["path"])
        partner = None
        if partner_path:
            try:
                partner = load_catalog(partner_path)
            except UnrankableCatalogError as err:
                # img_vs_cat is report-only; a partner that cannot be ranked
                # costs that arm, not the image's own verdict -- and says so
                partner = None
                rec["partner_catalog"]["note"] = f"img_vs_cat not measured: {err}"
            else:
                rec["partner_catalog"].update(rank_fields(partner))
        if kind == "image":
            arms = measure_image(path, ref, partner, grid_n, tol_mas, windows)
        else:
            # ranked even when there is no reference: a catalog that cannot be
            # ranked is reported as that, not as merely lacking a reference
            catalog = load_catalog(path)
            rec.update(rank_fields(catalog))
            if ref is not None:
                arms = measure_catalog(catalog, ref, grid_n, tol_mas, windows)
    except SkyRegistrationError as err:
        rec["reasons"] = [str(err)]
        arms = {}
        errored = True
    except INPUT_ERRORS as err:
        # A file that is not what it is claimed to be (no celestial WCS, an
        # image where a catalog belongs, a string RA/Dec column, ...).  That is
        # a fact about the INPUT: UNVERIFIED with the exception named, never a
        # crash that the caller's exit code would read as a measured FAIL.
        rec["reasons"] = [describe_unreadable(err)]
        arms = {}
        errored = True
    rec["arms"] = arms
    if arms:
        verdict, reasons = product_verdict(
            arms, kind, image_kind,
            has_reference=reference_info.get("path") is not None)
        rec["reasons"] = reasons if verdict != PASS else []
    else:
        # nothing was measured: the reasons already recorded say why
        verdict = UNVERIFIED
        if not rec["reasons"]:
            rec["reasons"] = ["nothing was measured"]
    rec["verdict"] = verdict
    rec["unmeasured_regions"] = unmeasured_regions(rec)
    rec["elapsed_s"] = round(time.time() - t0, 1)
    rec["generated"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    if verbose:
        print(f"  {label}: {verdict}  ({rec['elapsed_s']} s)", flush=True)
    # A product that could not be READ is not stored: the cause may be transient
    # (a filesystem hiccup), and a stored UNVERIFIED would be reused until the
    # bytes changed.  A measured verdict is a function of the key and is kept.
    if not errored:
        write_record(record_dir, rec)
    return rec


def format_record(rec, indent="    "):
    """Human-readable lines for one product record, regions named."""
    lines = []
    if rec.get("rank_column"):
        lines.append(f"{indent}stars ranked by {rec['rank_column']} "
                     f"({rec['rank_order']}, brightest first)"
                     + (f", band {rec['rank_band']}" if rec.get("rank_band") else ""))
    partner = rec.get("partner_catalog") or {}
    if partner.get("note"):
        lines.append(f"{indent}partner catalog: {partner['note']}")
    for name, arm in rec.get("arms", {}).items():
        flag = "" if arm["blocking"] else " (report only, not blocking)"
        med = arm["median_off_mas"]
        worst = arm["worst_off_mas"]
        lines.append(
            f"{indent}{name}{flag}: {arm['verdict']}  measured {arm['n_measured']}/"
            f"{arm['n_regions']} regions ({100 * arm['measured_area_fraction']:.0f}% of "
            f"the valid area)"
            + (f", median {med:.0f} mas, worst {worst:.0f} mas" if worst is not None else ""))
        if not arm["blocking"]:
            continue
        for r in arm["regions"]:
            if r["status"] == BAD:
                t = r["tie"]
                lines.append(f"{indent}    FAIL {r['name']}: {t['off']:.0f} mas "
                             f"(dra {t['dra']:.0f}, ddec {t['ddec']:.0f}; contrast "
                             f"{t['contrast']:.0f}, window {t['window_arcsec']:.0f}\"; "
                             f"reproduced at an independent window)")
        for r in arm["unmeasured"]:
            lines.append(f"{indent}    not measured {r['name']} [{r.get('reason') or r['status']}]"
                         + (f": {r['note']}" if r.get("note") else ""))
    for reason in rec.get("reasons", []):
        lines.append(f"{indent}-> {reason}")
    return lines
