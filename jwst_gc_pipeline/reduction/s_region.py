"""Keep a frame's ``S_REGION`` equal to its GWCS footprint, and check mosaics.

``S_REGION`` is the sky polygon of a frame's four corners.  assign_wcs writes
it from the pointing the telescope reported.  The reduction then moves the
frame (``fix_alignment``, the DVA / placement / distortion / roll corrections,
the Roman tie), and until #1512 none of those writers moved ``S_REGION`` with
it.

jwst's resample builds the output grid of a mosaic from the ``S_REGION`` of its
input frames, not from their GWCS (``jwst.resample.resample_utils`` ->
``stcal.alignment.util.wcs_from_sregions``).  A stale keyword therefore leaves
the grid at the raw pointing while the pixels go to the corrected one, and
whatever falls outside the grid is lost.  gc-treasury o040, o041 and o100 were
moved by 20.3", 5.6" and 10.6": their F212N frames stick out of the merged
mosaic by up to 632, 169 and 259 px, and cataloging deleted the stars there as
off-field.

Three pieces:

* :func:`sync_s_region` sets the header keyword from a GWCS.
  ``fits_wcs_sync.sync_header_to_gwcs`` calls it, and every writer that moves a
  frame's WCS goes through that function.
* :func:`refresh_s_region` does the same for frames on disk, just before
  Image3 reads them, so frames written before #1512 are covered too.
* :func:`assert_mosaic_covers_frames` compares a finished mosaic with the
  frames it was built from and raises :class:`MosaicCoverageError` if one of
  them sticks out.

Only the ``S_REGION`` card is ever written.  The GWCS and the FITS WCS keywords
stay bit-identical: later steps compare GWCS fingerprints at the 0.1 mas level.

``S_REGION`` also exists as ``meta.wcsinfo.s_region`` in the ASDF extension.
That copy is left alone on purpose, because changing it means serialising the
GWCS beside it again.  It is not read: stdatamodels takes the keyword from the
SCI header whenever the header differs from the one the ASDF tree was saved
with, and the next ``DataModel.save`` brings the tree up to date.
"""
import copy
import os

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from jwst_gc_pipeline.frame_wcs import gwcs_from_file
from jwst_gc_pipeline.inode_safety import open_fits_update

__all__ = ['MosaicCoverageError', 'MOSAIC_OVERHANG_TOL_PX', 's_region_from_gwcs',
           's_region_vertices', 's_region_shift_arcsec', 'sync_s_region',
           'refresh_s_region', 'frame_overhang_px', 'assert_mosaic_covers_frames']

#: How far [mosaic px] a frame may stick out of its mosaic before
#: :func:`assert_mosaic_covers_frames` raises.  The grid is the bounding box of
#: the frames' four corners, and a distorted detector edge bows past the line
#: between its corners, so a correct mosaic can miss a pixel or two.
MOSAIC_OVERHANG_TOL_PX = 5.0


#: :func:`refresh_s_region` leaves a frame alone when its keyword is this close
#: [arcsec] to the GWCS footprint.  1 mas is 0.03 px of the finest NIRCam mosaic.
S_REGION_TOL_ARCSEC = 1e-3


class MosaicCoverageError(RuntimeError):
    """A mosaic does not cover a frame it was built from."""


def s_region_from_gwcs(gwcs_obj, shape):
    """The ``S_REGION`` string of a ``shape = (ny, nx)`` frame with ``gwcs_obj``.

    The same call jwst's ``assign_wcs`` makes.  It runs on a copy, because stcal
    sets a bounding box on a GWCS that has none.
    """
    from stcal.alignment.util import compute_s_region_imaging
    s_region = compute_s_region_imaging(copy.deepcopy(gwcs_obj),
                                        shape=tuple(shape), center=False)
    if s_region is None:
        raise ValueError("the GWCS gives no finite footprint at the corners of its "
                         "bounding box, so S_REGION cannot be computed")
    return s_region


def s_region_vertices(s_region):
    """``(N, 2)`` array of the RA, Dec vertices [deg] of an ``S_REGION`` string."""
    from stcal.alignment.util import sregion_to_footprint
    return np.asarray(sregion_to_footprint(s_region), dtype=float)


def s_region_shift_arcsec(old, new):
    """Largest distance [arcsec] between matching vertices of two ``S_REGION``
    strings; ``inf`` when they have a different number of vertices."""
    a, b = s_region_vertices(old), s_region_vertices(new)
    if a.shape != b.shape:
        return np.inf
    dra = (a[:, 0] - b[:, 0] + 180.) % 360. - 180.
    return float(np.max(np.hypot(dra * np.cos(np.radians(b[:, 1])),
                                 a[:, 1] - b[:, 1])) * 3600.)


def sync_s_region(header, gwcs_obj, shape):
    """Set ``header['S_REGION']`` from ``gwcs_obj`` if the header has the keyword.

    Touches no other card.  A header without ``S_REGION`` (the PRIMARY header of
    a satstar product, a bare test header) is left without one.
    """
    if 'S_REGION' in header:
        header['S_REGION'] = s_region_from_gwcs(gwcs_obj, shape)


def refresh_s_region(paths, label=''):
    """Bring ``S_REGION`` of the frames ``paths`` in step with their GWCS.

    Call right before Image3.  Frames that already agree (within
    :data:`S_REGION_TOL_ARCSEC`) are not written, so their mtime and inode stay.
    A frame that needs the change is edited through
    :func:`~jwst_gc_pipeline.inode_safety.open_fits_update`, so a released hard
    link keeps its bytes; the pixels, the ASDF extension and every other card
    are carried over unchanged.  Returns ``{path: shift_arcsec}`` of the frames
    changed.
    """
    changed = {}
    paths = list(dict.fromkeys(paths))
    for path in paths:
        gwcs_obj = gwcs_from_file(path)
        if gwcs_obj is None:
            raise ValueError(f"{path}: no GWCS, so its S_REGION cannot be checked "
                             f"against the pointing Image3 will use")
        header = fits.getheader(path, 'SCI')
        new = s_region_from_gwcs(gwcs_obj, (header['NAXIS2'], header['NAXIS1']))
        old = header.get('S_REGION')
        shift = s_region_shift_arcsec(old, new) if old else np.inf
        if shift <= S_REGION_TOL_ARCSEC:
            continue
        with open_fits_update(path) as hdul:
            hdul['SCI'].header['S_REGION'] = new
        changed[path] = shift
    print(f"S_REGION ({label}): {len(changed)} of {len(paths)} frame(s) "
          f"brought in step with their GWCS"
          + (f"; largest change {max(changed.values()):.3f} arcsec "
             f"({os.path.basename(max(changed, key=changed.get))})" if changed else ''),
          flush=True)
    return changed


def frame_overhang_px(path, mosaic_wcs, mosaic_shape, n_edge=33):
    """How far [mosaic px] the frame ``path`` sticks out of a mosaic; 0 if inside.

    Follows the frame's outermost pixel centres (``n_edge`` per side) through
    its GWCS, so neither the keyword under test nor the SIP fit enters.
    """
    gwcs_obj = gwcs_from_file(path)
    if gwcs_obj is None:
        raise ValueError(f"{path}: no GWCS, so its footprint cannot be compared "
                         f"with the mosaic")
    header = fits.getheader(path, 'SCI')
    bbox = gwcs_obj.bounding_box
    if bbox is None:
        (x0, x1), (y0, y1) = (-0.5, header['NAXIS1'] - 0.5), (-0.5, header['NAXIS2'] - 0.5)
    else:
        (x0, x1), (y0, y1) = bbox
    t = np.linspace(0., 1., n_edge)
    xs, ys = x0 + 0.5 + t * (x1 - x0 - 1), y0 + 0.5 + t * (y1 - y0 - 1)
    x = np.concatenate([xs, xs, np.full(n_edge, xs[0]), np.full(n_edge, xs[-1])])
    y = np.concatenate([np.full(n_edge, ys[0]), np.full(n_edge, ys[-1]), ys, ys])
    ra, dec = gwcs_obj(x, y)
    mx, my = mosaic_wcs.all_world2pix(ra, dec, 0)
    ny, nx = mosaic_shape
    over = np.array([-0.5 - mx, mx - (nx - 0.5), -0.5 - my, my - (ny - 0.5)])
    if not np.isfinite(over).all():
        raise ValueError(f"{path}: non-finite footprint on the mosaic grid")
    return max(0., float(over.max()))


def assert_mosaic_covers_frames(mosaic_path, frame_paths, label='',
                                tol_px=MOSAIC_OVERHANG_TOL_PX):
    """Raise :class:`MosaicCoverageError` if a frame sticks out of its mosaic.

    ``frame_paths`` are the frames that mosaic was built from: a per-module
    mosaic is compared with that module's frames only.  Meant for the Image3
    products of the reduction, which take whole frames.  Mosaics that are
    cropped by design (``--cutout-region``, ``crop_to_data`` in cataloging) are
    not Image3 products and are never passed in.  Returns the largest overhang.
    """
    header = fits.getheader(mosaic_path, 'SCI')
    mosaic_wcs = WCS(header)
    shape = (header['NAXIS2'], header['NAXIS1'])
    over = {p: frame_overhang_px(p, mosaic_wcs, shape) for p in dict.fromkeys(frame_paths)}
    worst = max(over.values(), default=0.)
    bad = sorted((p for p in over if over[p] > tol_px), key=over.get, reverse=True)
    if bad:
        raise MosaicCoverageError(
            f"{mosaic_path} ({label}) does not cover {len(bad)} of its {len(over)} "
            f"frames; the worst, {os.path.basename(bad[0])}, sticks out by "
            f"{over[bad[0]]:.0f} px (tolerance {tol_px:g}). Pixels and stars out there "
            f"are lost. Image3 lays the grid out from the frames' S_REGION, so check "
            f"that keyword against the frames' GWCS (#1512).")
    print(f"mosaic coverage ({label}): {os.path.basename(mosaic_path)} covers its "
          f"{len(over)} frames, largest overhang {worst:.1f} px", flush=True)
    return worst
