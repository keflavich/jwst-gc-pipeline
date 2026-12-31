"""Does a mosaic cover the frames it was built from?  (report, opt-in block)

The sky-registration check (``mosaic_sky_registration``) asks whether the stars
that are IN a mosaic sit at the right positions.  It cannot see a mosaic that
is missing part of its own input: when a mosaic's pixel grid is laid out from a
stale ``S_REGION`` (issue #1512), the corrected frames stick out past the grid,
an edge strip is simply absent, and every star that is present is still at the
right place.  This module measures that, separately and from the frames' own
GWCS.

Method.  For every input frame, the outermost pixel centres of the array
(``N_EDGE`` per side, so the four corners and the bowed edges between them) go
through the frame GWCS (``jwst_gc_pipeline.frame_wcs.frame_wcs``, never a SIP
header) to the sky and then through the mosaic's own i2d WCS to mosaic pixels.
A frame's OVERHANG is the largest distance, in mosaic pixels, by which any of
those points falls outside the mosaic array; 0 when the frame is inside.  The
record reports the maximum overhang in pixels and arcsec, the number of frames
that stick out by more than ``OVERHANG_COUNT_TOL_PX`` (5 px; a distorted
detector edge bows a pixel or two past the line between its corners, so a
correct mosaic can miss that much), and the worst frames by name.

Frames are the ones the release itself finds for a mosaic (``exposure_bundle.
exposures_for_mosaic``: the mosaic's ``HDRTAB``, else its association), or the
exposures a release ships beside it.  They are read as they are on disk NOW, so
a frame corrected after the mosaic was drizzled (the failure this is for)
shows up as an overhang.  Frames that cannot be found or read are named and
counted; they are never read as "no overhang".

Report by default.  The record carries ``blocking = False`` and a verdict of
``REPORT``.  Setting a limit (``--coverage-limit-px`` or the environment
variable ``MOSAIC_COVERAGE_LIMIT_PX``) makes an overhang above it FAIL the
product, and frames that could not be established or read make it UNVERIFIED.
Whether blocking should be the default is the maintainer's decision; there is
no default limit.

Equivalent to ``frame_overhang_px`` / ``assert_mosaic_covers_frames`` in
draft PR #1513 (``reduction/s_region.py``), which raises inside the reduction
instead of reporting from a release gate; the edge sampling is the same, so
the numbers agree.  Once that module is on main this one can import its
per-frame function.
"""
import hashlib
import json
import os
import time

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales

from jwst_gc_pipeline.frame_wcs import GwcsReadError, frame_wcs

__all__ = ["OVERHANG_COUNT_TOL_PX", "LIMIT_ENV", "METHOD_VERSION", "frame_overhang_px",
           "measure_coverage", "coverage_key", "coverage_record", "apply_coverage_gate",
           "format_coverage", "limit_from_env"]

#: A frame sticks out when it overhangs by more than this [mosaic px].
OVERHANG_COUNT_TOL_PX = 5.0

#: Pixel centres sampled per side of a frame.
N_EDGE = 33

#: Environment variable that turns the report into a gate.
LIMIT_ENV = "MOSAIC_COVERAGE_LIMIT_PX"

METHOD_VERSION = 1

REPORT, PASS, FAIL, UNVERIFIED, NOT_APPLICABLE = (
    "REPORT", "PASS", "FAIL", "UNVERIFIED", "NOT_APPLICABLE")


def limit_from_env(env=None):
    """The blocking limit [px] set in the environment, or None.  An unparsable
    value is an error rather than a silently ignored gate."""
    raw = (os.environ if env is None else env).get(LIMIT_ENV, "").strip()
    if not raw:
        return None
    try:
        limit = float(raw)
    except ValueError:
        raise ValueError(f"{LIMIT_ENV}={raw!r} is not a number of pixels")
    if not np.isfinite(limit) or limit < 0:
        raise ValueError(f"{LIMIT_ENV}={raw!r} must be a non-negative number of pixels")
    return limit


def _mosaic_grid(mosaic_path):
    """``(celestial WCS, (ny, nx), pixel scale [arcsec])`` of an i2d mosaic.

    Only the header is read.  An i2d is a rectified plain-TAN grid (no SIP), so
    its FITS WCS is exact."""
    with fits.open(str(mosaic_path), memmap=True) as hdul:
        hdu = hdul["SCI"] if "SCI" in hdul else hdul[0]
        header = hdu.header.copy()
    shape = (int(header["NAXIS2"]), int(header["NAXIS1"]))
    wcs = WCS(header, relax=True).celestial
    scale = float(np.mean(np.abs(proj_plane_pixel_scales(wcs)))) * 3600.0
    return wcs, shape, scale


def frame_overhang_px(frame_path, mosaic_wcs, mosaic_shape, n_edge=N_EDGE):
    """How far [mosaic px] the frame sticks out of the mosaic array; 0 if inside.

    The frame's footprint is its outermost pixel centres through the frame
    GWCS.  Raises ``ValueError`` (no GWCS, or a footprint that does not land
    on the mosaic grid) or ``GwcsReadError``; the caller records the frame as
    unmeasured."""
    ww = frame_wcs(frame_path, require_gwcs=True)
    header = fits.getheader(str(frame_path), "SCI")
    bbox = ww.gwcs.bounding_box
    if bbox is None:
        (x0, x1), (y0, y1) = (-0.5, header["NAXIS1"] - 0.5), (-0.5, header["NAXIS2"] - 0.5)
    else:
        (x0, x1), (y0, y1) = bbox
    t = np.linspace(0.0, 1.0, n_edge)
    xs, ys = x0 + 0.5 + t * (x1 - x0 - 1.0), y0 + 0.5 + t * (y1 - y0 - 1.0)
    x = np.concatenate([xs, xs, np.full(n_edge, xs[0]), np.full(n_edge, xs[-1])])
    y = np.concatenate([np.full(n_edge, ys[0]), np.full(n_edge, ys[-1]), ys, ys])
    ra, dec = ww.all_pix2world(x, y, 0)
    if not (np.isfinite(ra).all() and np.isfinite(dec).all()):
        raise ValueError(f"{frame_path}: the frame GWCS gives no finite footprint")
    mx, my = mosaic_wcs.wcs_world2pix(ra, dec, 0)
    ny, nx = mosaic_shape
    over = np.array([-0.5 - mx, mx - (nx - 0.5), -0.5 - my, my - (ny - 0.5)])
    if not np.isfinite(over).all():
        raise ValueError(f"{frame_path}: the frame footprint does not land on the "
                         f"mosaic grid")
    return max(0.0, float(over.max()))


def measure_coverage(mosaic_path, frame_paths, tol_px=OVERHANG_COUNT_TOL_PX, n_worst=5):
    """Overhang of every frame past the mosaic: the coverage measurement.

    Returns a dict (JSON-able): ``n_frames`` given, ``n_measured``,
    ``unmeasured`` (``[{frame, reason}]``), ``n_overhanging`` (> ``tol_px``),
    ``max_overhang_px`` / ``max_overhang_arcsec`` (None if nothing measured),
    ``pixel_scale_arcsec``, ``worst`` (the ``n_worst`` largest overhangs)."""
    frames = list(dict.fromkeys(str(p) for p in frame_paths))
    try:
        wcs, shape, scale = _mosaic_grid(mosaic_path)
    except (OSError, KeyError, ValueError) as err:
        # a mosaic whose grid cannot be read covers nothing that can be shown
        return dict(
            n_frames=len(frames), n_measured=0, tol_px=float(tol_px), n_overhanging=0,
            unmeasured=[dict(frame=os.path.basename(f),
                             reason=f"mosaic grid unreadable ({type(err).__name__}: {err})")
                        for f in frames],
            max_overhang_px=None, max_overhang_arcsec=None, pixel_scale_arcsec=None,
            mosaic_shape=None, worst=[])
    over, unmeasured = {}, []
    for frame in frames:
        try:
            over[frame] = frame_overhang_px(frame, wcs, shape)
        except (ValueError, GwcsReadError, OSError, KeyError) as err:
            unmeasured.append(dict(frame=os.path.basename(frame),
                                   reason=f"{type(err).__name__}: {err}"))
    ranked = sorted(over, key=over.get, reverse=True)
    worst_px = over[ranked[0]] if ranked else None
    return dict(
        n_frames=len(over) + len(unmeasured), n_measured=len(over),
        unmeasured=unmeasured, tol_px=float(tol_px),
        n_overhanging=int(sum(v > tol_px for v in over.values())),
        max_overhang_px=worst_px,
        max_overhang_arcsec=None if worst_px is None else worst_px * scale,
        pixel_scale_arcsec=scale, mosaic_shape=list(shape),
        worst=[dict(frame=os.path.basename(f), overhang_px=over[f],
                    overhang_arcsec=over[f] * scale) for f in ranked[:n_worst]
               if over[f] > 0])


def _fingerprint(frame_paths):
    """What the frames are, cheaply: path, mtime and size of each (a frame
    rewritten in place - which is exactly what an alignment correction does -
    changes its mtime and so the key)."""
    rows = []
    for p in sorted(dict.fromkeys(str(p) for p in frame_paths)):
        try:
            st = os.stat(p)
            rows.append([p, st.st_mtime_ns, st.st_size])
        except OSError:
            rows.append([p, None, None])
    return rows


def coverage_key(mosaic_sha, frame_paths, tol_px=OVERHANG_COUNT_TOL_PX):
    blob = json.dumps([mosaic_sha, _fingerprint(frame_paths), float(tol_px),
                       METHOD_VERSION])
    return hashlib.sha256(blob.encode()).hexdigest()


def _cache_path(record_dir, mosaic_sha):
    return os.path.join(str(record_dir), f"mosaic_cover_{mosaic_sha[:20]}.json")


def coverage_record(mosaic_path, frame_paths, frames_source, *, problem=None,
                    mosaic_sha=None, record_dir=None, reuse=True):
    """The coverage measurement as stored with a product's record.

    ``frames_source`` says where the frame list came from (``"release
    exposures"``, ``"HDRTAB"``, ``"caller"`` ...); ``problem`` is what
    ``exposures_for_mosaic`` said was wrong with the list (PARTIAL, none on
    disk).  An empty list is recorded as such - ``n_frames == 0`` - never as
    zero overhang.  Cached beside the sky records, keyed on the mosaic's sha256
    and the frames' mtimes and sizes, so a corrected frame invalidates it."""
    frame_paths = [str(p) for p in frame_paths]
    key = coverage_key(mosaic_sha, frame_paths) if mosaic_sha else None
    if reuse and key and record_dir:
        try:
            with open(_cache_path(record_dir, mosaic_sha)) as fh:
                stored = json.load(fh)
        except (OSError, ValueError):
            stored = None
        if stored and stored.get("key") == key:
            stored["reused"] = True
            return stored
    t0 = time.time()
    rec = dict(method_version=METHOD_VERSION, key=key, frames_source=frames_source,
               problem=problem, reused=False, blocking=False, verdict=REPORT)
    if not frame_paths:
        rec.update(n_frames=0, n_measured=0, unmeasured=[], n_overhanging=0,
                   max_overhang_px=None, max_overhang_arcsec=None, worst=[],
                   tol_px=OVERHANG_COUNT_TOL_PX)
    else:
        rec.update(measure_coverage(mosaic_path, frame_paths))
    rec["elapsed_s"] = round(time.time() - t0, 1)
    if key and record_dir:
        try:
            os.makedirs(str(record_dir), exist_ok=True)
            path = _cache_path(record_dir, mosaic_sha)
            tmp = f"{path}.{os.getpid()}.tmp"
            with open(tmp, "w") as fh:
                json.dump(rec, fh, indent=1)
            os.replace(tmp, path)
        except OSError as err:
            print(f"  WARNING: could not write coverage record: {err}", flush=True)
    return rec


def apply_coverage_gate(rec, limit_px):
    """Fold ``rec["coverage"]`` into the product verdict, in place.

    With ``limit_px`` None (the default) nothing changes: the coverage block
    stays a report.  With a limit, ``coverage.blocking`` is set and

    * a measured overhang above the limit is a FAIL of the product;
    * frames that could not be found or read, or none at all, are UNVERIFIED
      (a mosaic is not shown to cover frames nobody could read);
    * otherwise the product keeps its sky verdict.

    A product the sky check already FAILED stays FAILED; the coverage reason is
    appended.  Returns the coverage verdict."""
    cov = rec.get("coverage")
    if not cov:
        return NOT_APPLICABLE
    if limit_px is None:
        cov["blocking"], cov["verdict"] = False, REPORT
        return REPORT
    cov["blocking"], cov["limit_px"] = True, float(limit_px)
    worst = cov.get("max_overhang_px")
    if cov["n_measured"] and worst is not None and worst > limit_px:
        cov["verdict"] = FAIL
        reason = (f"coverage: {cov['n_overhanging']} of {cov['n_frames']} input frame(s) "
                  f"stick out of the mosaic by more than {cov['tol_px']:g} px, the worst "
                  f"{worst:.0f} px ({cov['max_overhang_arcsec']:.1f} arcsec; limit "
                  f"{limit_px:g} px): {', '.join(w['frame'] for w in cov['worst'][:3])}")
        rec["verdict"] = FAIL
    elif cov["n_measured"] == 0 or cov["unmeasured"]:
        cov["verdict"] = UNVERIFIED
        reason = (f"coverage: could not verify - {cov['n_measured']} of "
                  f"{cov['n_frames']} input frame(s) measured"
                  + (f" ({cov['problem']})" if cov.get("problem") else "")
                  + (f"; e.g. {cov['unmeasured'][0]['frame']}: "
                     f"{cov['unmeasured'][0]['reason']}" if cov["unmeasured"] else ""))
        if rec["verdict"] == "PASS":
            rec["verdict"] = UNVERIFIED
    else:
        cov["verdict"] = PASS
        return PASS
    rec.setdefault("reasons", []).append(reason)
    return cov["verdict"]


def format_coverage(cov, indent="    "):
    """Lines for a product's coverage block, printed beside its sky verdict."""
    if not cov:
        return []
    tag = ("BLOCKING at %g px: %s" % (cov["limit_px"], cov["verdict"])
           if cov.get("blocking") else "report only")
    if not cov.get("n_frames"):
        return [f"{indent}coverage ({tag}): NO INPUT FRAMES FOUND, so coverage was not "
                f"checked" + (f" ({cov['problem']})" if cov.get("problem") else "")]
    lines = [f"{indent}coverage ({tag}): {cov['n_overhanging']} of {cov['n_frames']} "
             f"frame(s) stick out of the mosaic by more than {cov['tol_px']:g} px"
             + (f"; maximum overhang {cov['max_overhang_px']:.0f} px "
                f"({cov['max_overhang_arcsec']:.2f} arcsec)"
                if cov.get("max_overhang_px") is not None else "")
             + f"  [frames: {cov['frames_source']}]"]
    for w in cov.get("worst", [])[:3]:
        lines.append(f"{indent}    {w['frame']}: {w['overhang_px']:.0f} px "
                     f"({w['overhang_arcsec']:.2f} arcsec)")
    if cov.get("problem"):
        lines.append(f"{indent}    frame list: {cov['problem']}")
    if cov.get("unmeasured"):
        lines.append(f"{indent}    {len(cov['unmeasured'])} frame(s) could not be measured; "
                     f"e.g. {cov['unmeasured'][0]['frame']}: {cov['unmeasured'][0]['reason']}")
    return lines
