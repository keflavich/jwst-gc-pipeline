print("Starting crowdsource_catalogs_long", flush=True)
import sys
import copy
import tracemalloc
import resource
import glob
import time
import re
import numpy
import regions
import numpy as np
from pathlib import Path
from jwst_gc_pipeline.frame_wcs import GwcsReadError, frame_wcs
from jwst_gc_pipeline.mast_names import jw_prefix
from jwst_gc_pipeline.photometry import frame_pool
from jwst_gc_pipeline.photometry import psf_preflight
from jwst_gc_pipeline.photometry import satstar_cache as _satstar_cache
from jwst_gc_pipeline.photometry import single_exposure_events as _single_exposure_events
from jwst_gc_pipeline.photometry import residual_footprint_mask as _residual_footprint_mask
from jwst_gc_pipeline.photometry import static_hot_pixels as _static_hot_pixels
from jwst_gc_pipeline.photometry.manual_defaults import MANUAL_DEFAULTS
from jwst_gc_pipeline.photometry.band_option import band_option_callback
from jwst_gc_pipeline.photometry.catalog_dtypes import downcast_catalog_dtypes
from astropy.convolution import convolve, convolve_fft, Gaussian2DKernel, interpolate_replace_nans
from astropy.table import Table, vstack
from astropy.coordinates import SkyCoord
from astropy.visualization import simple_norm
from astropy.modeling.fitting import LevMarLSQFitter
from astropy import wcs
from astropy import stats
from astropy import units as u
from astropy.nddata import NDData
from astropy.io import fits
from scipy import ndimage
from scipy.spatial import cKDTree
import requests
import requests.exceptions
import urllib3
import urllib3.exceptions
from jwst.datamodels import dqflags
from jwst.datamodels import ImageModel
from jwst.associations import asn_from_list
from jwst.associations.lib.rules_level3_base import DMS_Level3_Base
from jwst.resample import ResampleStep
# --- imports kept for legacy/crowdsource_step.py namespace inheritance ---
# legacy/crowdsource_step.py does globals().update(vars(this_module)), so names
# below may have no in-module use here yet still be load-bearing for the frozen
# legacy path.  Verify legacy/*.py before removing anything from this block.
from photutils.detection import DAOStarFinder
from photutils.psf import extract_stars, EPSFBuilder
# PSFPhotometry, IterativePSFPhotometry, SourceGrouper present since photutils 1.9
from photutils.psf import PSFPhotometry, IterativePSFPhotometry, SourceGrouper
# LocalBackground present since photutils 1.9
from photutils.background import MMMBackground, MedianBackground, Background2D, LocalBackground
# --- end legacy-kept imports ---

import warnings
from astropy.utils.exceptions import AstropyWarning, AstropyDeprecationWarning
warnings.simplefilter('ignore', category=AstropyWarning)


# Work around an astropy bug: overlap_slices compares small_array_shape to a
# tuple, which raises if photutils passed it as an ndarray (happens for a
# source fit just off the frame edge).  Coerce to a tuple of ints first.
import astropy.nddata.utils as _astropy_nddata_utils
_original_overlap_slices = _astropy_nddata_utils.overlap_slices


def _overlap_slices_tuple_shape(large_array_shape, small_array_shape, position,
                                mode='partial', **kwargs):
    small_array_shape = tuple(int(x) for x in small_array_shape)
    return _original_overlap_slices(large_array_shape, small_array_shape,
                                    position, mode=mode, **kwargs)


_astropy_nddata_utils.overlap_slices = _overlap_slices_tuple_shape
# photutils imports overlap_slices at module import time in several places;
# update those module-level bindings too so the patched version is used.
import photutils.utils.cutouts as _photutils_cutouts
_photutils_cutouts.overlap_slices = _overlap_slices_tuple_shape
import photutils.datasets.images as _photutils_datasets_images
_photutils_datasets_images.overlap_slices = _overlap_slices_tuple_shape
warnings.simplefilter('ignore', category=AstropyDeprecationWarning)


# photutils 2.x<->3.x compat shims (kwarg renames) + PSF-fit helpers
# (CachingGriddedPSFModel, forced_psf_photometry, ...) live in
# photometry/psf_fitting.py (2026-06-09 restructure); see that module's
# docstring for design notes.  Imported here so existing references keep
# working (including the legacy namespace copy).
from jwst_gc_pipeline.photometry.psf_fitting import (
    _PHOTUTILS_GE_3, _LOCAL_BKG_KW, _INCLUDE_LOCAL_BKG_KW,
    _make_psfphotometry, _make_iterative_psfphotometry,
    CachingGriddedPSFModel, forced_psf_photometry,
    _make_model_image, _dedup_close_sources,
)
from jwst_gc_pipeline.photometry.psf_render import stamp_function


# Used only by the parallel-chunked PSFPhotometry machinery, which lives in
# legacy/crowdsource_step.py (_par_worker_init/_par_worker_fit, lines ~35-75)
# and reaches this binding via the namespace copy.
import multiprocessing as _mp_par  # noqa: E402


def resolve_max_group_size(raw):
    """Resolve the --max-group-size option to either None (unlimited, no cap) or
    a positive int (the cap).  The value 0 is REJECTED as ambiguous: it used to
    mean "no cap" but reads like "no grouping", so callers must now be explicit
    ('unlimited' or a positive integer).  Raises SystemExit on an invalid value.
    """
    if raw is None:
        # The CLI defaults --max-group-size to 'unlimited', so None can only
        # arrive from a programmatic caller that skipped the option parser.
        raise SystemExit(
            "max_group_size=None: pass 'unlimited' or a positive integer "
            "explicitly (0 is not allowed).")
    s = str(raw).strip().lower()
    if s in ('unlimited', 'inf', 'infinite', 'nocap', 'none'):
        return None
    try:
        n = int(s)
    except ValueError:
        raise SystemExit(
            f"--max-group-size={raw!r} is invalid; use 'unlimited' or a positive "
            f"integer.")
    if n == 0:
        raise SystemExit(
            "--max-group-size=0 is ambiguous and no longer allowed: it meant "
            "'unlimited group size' but reads like 'no grouping'.  Pass "
            "--max-group-size=unlimited for no cap, or a positive integer "
            "(e.g. 10-15) for a cap.")
    if n < 0:
        raise SystemExit(
            f"--max-group-size={n} is invalid; use 'unlimited' or a positive integer.")
    return n


def kdtree_group_ids(x, y, min_separation):
    """Same partition as ``photutils.psf.SourceGrouper(min_separation)``,
    in O(N log N) time and O(N) memory.

    SourceGrouper calls ``scipy.cluster.hierarchy.fclusterdata`` (single
    linkage, ``criterion='distance'``), which builds the full condensed
    pairwise-distance matrix: 8 N(N-1)/2 bytes, 26 GB for the 80769 seeds of
    the densest sgrb2 F300M m7 frame and ~10 GB for the o105 hybpsf F480M
    frames (49153 seeds).  Single-linkage clusters cut at distance t are the
    connected components of the graph whose edges join sources at most t
    apart, which ``cKDTree.query_pairs(t)`` lists directly.  Labels are
    1..n_groups in order of first appearance, the relabelling SourceGrouper
    applies, so the returned array equals SourceGrouper's element for
    element (tests/test_group_fit_default.py).
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    x = np.atleast_1d(np.asarray(x, dtype=float))
    y = np.atleast_1d(np.asarray(y, dtype=float))
    if x.shape != y.shape:
        raise ValueError(f'x and y must have the same shape, got {x.shape} and {y.shape}')
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError('x and y coordinates must be finite (no NaN or inf values)')
    n = x.size
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    pairs = cKDTree(np.column_stack([x, y])).query_pairs(
        r=float(min_separation), output_type='ndarray')
    graph = coo_matrix((np.ones(len(pairs), dtype=np.int8),
                        (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, labels = connected_components(graph, directed=False)
    # relabel 1.. by first appearance (SourceGrouper's ordering)
    _, first = np.unique(labels, return_index=True)
    rank = np.empty(first.size, dtype=np.int64)
    rank[np.argsort(first, kind='stable')] = np.arange(1, first.size + 1)
    return rank[labels]


class CappedSourceGrouper:
    """SourceGrouper replacement that caps the maximum group size.

    photutils SourceGrouper has only a min_separation knob: any cluster of
    sources mutually within that distance becomes one group, however large.
    In dense fields with cross-band union seeds, those clusters routinely
    reach 50-100+ sources, and the joint LevMar fit cost grows roughly
    cubically with group size; brick LW iter3 saw the per-source rate
    collapse from ~5 it/s to <1 it/s in dense regions, hitting the 96 h
    walltime at ~14% completion.

    The base partition comes from ``kdtree_group_ids`` (the SourceGrouper
    partition without its O(N^2) distance matrix).  Any group larger than
    ``max_size`` is then split into ``ceil(N/max_size)`` spatially coherent
    sub-groups by sorting along the group's principal axis.  Sparse-region
    groups (already <= max_size) are returned untouched.  ``max_size=0``
    applies no cap (the SourceGrouper partition itself).
    """

    def __init__(self, min_separation, max_size=0):
        self.min_separation = min_separation
        self.max_size = int(max_size) if max_size else 0

    def __call__(self, x, y):
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        group_ids = kdtree_group_ids(x, y, self.min_separation)
        if self.max_size <= 0 or group_ids.size == 0:
            return group_ids
        next_id = int(group_ids.max()) + 1
        unique_ids, counts = np.unique(group_ids, return_counts=True)
        oversized = unique_ids[counts > self.max_size]
        if oversized.size == 0:
            return group_ids
        n_split = 0
        for gid in oversized:
            mask = group_ids == gid
            n = int(mask.sum())
            n_sub = int(np.ceil(n / self.max_size))
            xy = np.column_stack([x[mask], y[mask]])
            centered = xy - xy.mean(axis=0)
            cov = centered.T @ centered
            try:
                eigvals, eigvecs = np.linalg.eigh(cov)
                principal = eigvecs[:, int(np.argmax(eigvals))]
                if not np.all(np.isfinite(principal)) or np.linalg.norm(principal) == 0:
                    raise ValueError('degenerate principal axis')
                proj = centered @ principal
            except (ValueError, np.linalg.LinAlgError):
                proj = xy[:, 0]
            order = np.argsort(proj, kind='stable')
            sub_size = int(np.ceil(n / n_sub))
            sub_label = np.empty(n, dtype=np.int64)
            for k in range(n_sub):
                sub_label[order[k * sub_size:(k + 1) * sub_size]] = k
            new_ids = np.empty(n, dtype=group_ids.dtype)
            new_ids[sub_label == 0] = gid
            for k in range(1, n_sub):
                new_ids[sub_label == k] = next_id
                next_id += 1
            group_ids[mask] = new_ids
            n_split += 1
        print(f"CappedSourceGrouper: split {n_split} oversized "
              f"group{'s' if n_split != 1 else ''} (cap={self.max_size}); "
              f"total groups: {len(unique_ids)} -> {next_id - int(unique_ids[0])}",
              flush=True)
        return group_ids


# Filename-token helpers factored into photometry/naming.py (2026-06-09
# restructure).  Imported here so existing references keep working unchanged.
from jwst_gc_pipeline.photometry.naming import (
    _CHUNK_TOKEN_RE, _chunk_token, _strip_chunk, _iteration_token, _bgsub_token,
    MIRI_FILTERS, MULTIOBS_PROPOSALS,
    frame_identity,
    observation_field_token, perframe_obs_token,
    _instrument_from_filter, _inst_token, _instrument_override,
    residual_to_smoothed_bg_i2d, residual_to_model_i2d, residual_to_infilled_i2d,
    perframe_label_token, choose_perframe_variants,
    perframe_variant_summary,
)
from jwst_gc_pipeline.photometry.observation_merge import merge_cutout_catalogs
from jwst_gc_pipeline.photometry.perframe_write_guard import (
    assert_no_foreign_observation_overwrite, foreign_observation_conflict,
)
from jwst_gc_pipeline.mast_names import filtername_from_header
from jwst_gc_pipeline.photometry.epsf_hybrid import (
    EPSF_CORE_DIR_ENV, expected_psf_signature, hybrid_psf_token, maybe_apply_epsf_core,
    psf_provenance_meta)
from jwst_gc_pipeline.photometry.psf_paths import (
    resolve_merged_psf_grid_path, central_psf_dir,
)
# Imported as field_registry: `fields` is a local variable in these
# drivers (the --field list), and shadowed the module.
from jwst_gc_pipeline import fields as field_registry
from jwst_gc_pipeline.atomic_io import atomic_write, publish_into


def _seed_table_chunk_subset(seed_table, ww, image_shape,
                             chunk_index, n_seed_chunks):
    """Subset a seed table to one tile of an N-way image-pixel chunking.

    The image is split into a ``Gx x Gy`` grid where
    ``Gx = ceil(sqrt(N))`` and ``Gy = ceil(N / Gx)`` (so Gx * Gy >= N;
    chunks beyond N never receive sources).  Each chunk owns a half-open
    pixel rectangle; a seed is assigned to the chunk that contains its
    pixel position.  Seeds with non-finite pixel coordinates (e.g. far
    outside the FOV) are dropped.

    Returns a NEW Table; the input is not modified.
    """
    n = int(n_seed_chunks)
    if n <= 1:
        return seed_table
    ny, nx = int(image_shape[0]), int(image_shape[1])
    gx = int(np.ceil(np.sqrt(n)))
    gy = int(np.ceil(n / gx))
    cx = chunk_index % gx
    cy = chunk_index // gx
    x_lo = (nx * cx) / gx
    x_hi = (nx * (cx + 1)) / gx
    y_lo = (ny * cy) / gy
    y_hi = (ny * (cy + 1)) / gy

    seed_table = _as_table(seed_table)
    if 'skycoord' in seed_table.colnames:
        sc = seed_table['skycoord']
    else:
        sc = SkyCoord(ra=seed_table['ra'], dec=seed_table['dec'], unit='deg')
    xpix, ypix = ww.world_to_pixel(sc)
    xpix = np.asarray(xpix, dtype=float)
    ypix = np.asarray(ypix, dtype=float)
    in_tile = (
        np.isfinite(xpix) & np.isfinite(ypix)
        & (xpix >= x_lo) & (xpix < x_hi)
        & (ypix >= y_lo) & (ypix < y_hi)
    )
    n_kept = int(in_tile.sum())
    print(
        f"Seed chunking: chunk {chunk_index + 1}/{n} (grid {gx}x{gy}, "
        f"x=[{x_lo:.1f},{x_hi:.1f}) y=[{y_lo:.1f},{y_hi:.1f})): "
        f"{len(seed_table)} -> {n_kept} seeds",
        flush=True,
    )
    return seed_table[in_tile]


def _sanitize_cutout_label(s):
    """Make a cutout label safe to embed in a directory name."""
    return re.sub(r'[^A-Za-z0-9._+-]', '', str(s)) or 'cutout'


def _cutout_label_for(options):
    """Final cutout output label (filesystem-safe).  ``--cutout-label``
    overrides; else derived from the .reg basename or the ra,dec of the spec.
    Single source of truth shared by _prepare_cutout_input and the driver's
    cutout residual-mosaic so both resolve the same <basepath>/cutouts/<label>.
    """
    if getattr(options, 'cutout_label', ''):
        return _sanitize_cutout_label(options.cutout_label)
    spec = str(getattr(options, 'cutout_region', '')).strip()
    if spec.lower().endswith('.reg') or (os.path.exists(spec) and ',' not in spec):
        return _sanitize_cutout_label(os.path.splitext(os.path.basename(spec))[0])
    parts = spec.split(',')
    return _sanitize_cutout_label(f"{float(parts[0]):.5f}{float(parts[1]):+.5f}")


def _cutout_out_basepath(basepath, options):
    """``<basepath>/cutouts/<label>`` for a --cutout-region run; ``basepath``
    itself for a full-frame run (no ``--cutout-region``).  The manual pipeline
    runs full-frame in place under ``basepath`` and only namespaces into the
    ``cutouts/`` tree when a cutout region is requested."""
    if not getattr(options, 'cutout_region', ''):
        return basepath
    return os.path.join(basepath, 'cutouts', _cutout_label_for(options))


def _parse_cutout_region(spec, ww, default_size_arcsec=5.0):
    """Parse a ``--cutout-region`` spec into ``(center, size, label)``.

    ``spec`` is either a DS9 ``.reg`` file (first region; circle / box /
    point) or a comma string ``'ra,dec,size'`` or ``'ra,dec,w,h'`` (deg,
    deg, arcsec).  ``size`` is returned as an astropy Quantity suitable for
    ``Cutout2D`` (scalar -> square; ``(h, w)`` tuple otherwise).  ``label``
    is a filesystem-safe string used to namespace the cutout outputs.
    """
    spec = str(spec).strip()
    if spec.lower().endswith('.reg') or (os.path.exists(spec) and ',' not in spec):
        reg = regions.Regions.read(spec)[0]
        center = reg.center
        if not isinstance(center, SkyCoord):  # pixel region
            center = ww.pixel_to_world(center.x, center.y)
        if hasattr(reg, 'radius'):
            size = 2.0 * u.Quantity(reg.radius)
        elif hasattr(reg, 'width') and hasattr(reg, 'height'):
            size = (u.Quantity(reg.height), u.Quantity(reg.width))  # (ny, nx)
        else:  # point region: no extent -> use the default square size
            size = default_size_arcsec * u.arcsec
        label = os.path.splitext(os.path.basename(spec))[0]
    else:
        parts = [float(x) for x in spec.split(',')]
        center = SkyCoord(parts[0] * u.deg, parts[1] * u.deg)
        if len(parts) == 3:
            size = parts[2] * u.arcsec
        elif len(parts) >= 4:
            size = (parts[3] * u.arcsec, parts[2] * u.arcsec)  # (ny, nx)
        else:
            raise ValueError("--cutout-region string must be 'ra,dec,size' "
                             f"or 'ra,dec,w,h' (deg,deg,arcsec); got {spec!r}")
        label = f"{parts[0]:.5f}{parts[1]:+.5f}"
    return center, size, _sanitize_cutout_label(label)


class CutoutNoOverlap(ValueError):
    """Raised when a ``--cutout-region`` does not overlap a given exposure.

    The per-exposure driver catches this to skip the frame; it errors only if
    NO frame in the run overlaps the region.
    """


def _fits_imaging_transform_class():
    """``gwcs.fitswcs.FITSImagingWCSTransform`` if this gwcs provides it, else
    None (older gwcs builds i2d WCSs as plain compound models)."""
    try:
        from gwcs.fitswcs import FITSImagingWCSTransform
    except ImportError:
        return None
    return FITSImagingWCSTransform


def _shift_fits_imaging_transform(transform, x0, y0):
    """Sub-grid a ``FITSImagingWCSTransform`` by moving CRPIX, or None if
    ``transform`` is not one.

    ``FITSImagingWCSTransform`` evaluates ``f(x - crpix)``, so a grid whose
    origin sits at parent pixel ``(x0, y0)`` is EXACTLY the same transform with
    ``crpix -> crpix - (x0, y0)``.  Rebuilding it this way keeps the
    FITS-imaging structure ``jwst.resample`` requires of a custom
    ``output_wcs``: it accepts a ``FITSImagingWCSTransform`` directly, and
    otherwise hunts for a ``Projection`` model inside a CompoundModel.  In a
    composed ``Shift & Shift | FITSImagingWCSTransform`` the projection is a
    plain attribute of the (atomic) FITS transform rather than a node of the
    compound tree, so that hunt fails.  That is the whole of issue #159: the
    cutout / finite-crop data_i2d WCS came out as such a composition, so every mergedcat
    residual / model mosaic resample died with "could not find a Projection
    model in the output WCS transform".
    """
    cls = _fits_imaging_transform_class()
    if cls is None or not isinstance(transform, cls):
        return None
    crpix = np.asarray(transform.crpix.value, dtype=float)
    return cls(transform.projection,
               crpix=[crpix[0] - float(x0), crpix[1] - float(y0)],
               crval=list(np.asarray(transform.crval.value, dtype=float)),
               cdelt=list(np.asarray(transform.cdelt.value, dtype=float)),
               pc=np.asarray(transform.pc.value, dtype=float))


def _shift_gwcs(gwcs_obj, x0, y0):
    """GWCS for a cutout whose origin is full-frame pixel ``(x0, y0)``:
    cutout ``(x, y)`` -> full ``(x + x0, y + y0)`` -> world.

    For a rectified i2d WCS (a ``FITSImagingWCSTransform``) this re-derives the
    cutout grid as a SUB-GRID of the parent grid -- same projection, same
    cdelt/pc, CRPIX moved by the cutout origin -- so the result is still a
    FITS-imaging WCS and stays usable as a ResampleStep ``output_wcs`` (#159).
    A side benefit is that cutout mosaics land on the same pixel grid as the
    full-field ones and can be compared pixel-for-pixel.

    For anything else (e.g. a detector-frame SIP/distortion WCS, where no
    CRPIX-only sub-grid exists) it falls back to prepending a pixel ``Shift``
    to the forward transform.  That composition keeps the exact astrometry and
    still exposes its ``Projection`` node to resample, so it remains a valid
    custom output WCS.
    """
    import gwcs as _gwcs
    from astropy.modeling.models import Shift
    forward = gwcs_obj.forward_transform
    shifted = _shift_fits_imaging_transform(forward, x0, y0)
    if shifted is None:
        shifted = (Shift(float(x0)) & Shift(float(y0))) | forward
    return _gwcs.WCS(forward_transform=shifted,
                     input_frame=gwcs_obj.input_frame,
                     output_frame=gwcs_obj.output_frame)


def _crop_to_slices(a, ny, nx, yslc, xslc):
    """Crop a datamodel array to ``[yslc, xslc]``: a 2-D ``(ny, nx)`` plane or a
    3-D ``(..., ny, nx)`` cube; pass None / empty / other-shaped arrays through
    unchanged.  Shared by the cutout-input and i2d-finite-crop datamodel
    croppers (both crop the same attribute set against a fixed slice pair)."""
    if a is None or np.size(a) == 0:
        return a
    if a.ndim == 2 and a.shape == (ny, nx):
        return a[yslc, xslc]
    if a.ndim == 3 and a.shape[-2:] == (ny, nx):
        return a[:, yslc, xslc]
    return a


_FITS_LINEAR_WCS_KEYS = ('CD1_1', 'CD1_2', 'CD2_1', 'CD2_2',
                         'PC1_1', 'PC1_2', 'PC2_1', 'PC2_2',
                         'CDELT1', 'CDELT2')


def _update_fits_wcs_header(header, new_wcs_header):
    """Replace ``header``'s linear WCS with ``new_wcs_header``'s, in place.

    A plain ``header.update(...)`` leaves the OLD linear-WCS keywords behind.
    JWST cal/crf SCI headers carry a CD matrix while
    ``astropy.wcs.WCS.to_header()`` emits PC+CDELT, so the merged header ends up
    with BOTH -- which the FITS standard forbids and which astropy resolves by
    silently ignoring CDELT ("cdelt will be ignored since cd is present").  Drop
    the old CD/PC/CDELT set first so exactly one representation survives.
    """
    for key in _FITS_LINEAR_WCS_KEYS:
        if key in header and key not in new_wcs_header:
            del header[key]
    header.update(new_wcs_header)
    return header


def _prepare_cutout_input(filename, basepath, filtername, options):
    """Write a cropped *datamodel* copy of ``filename`` for a
    ``--cutout-region`` run.  Returns
    ``(label, cutout_filename, out_basepath, x0, y0)`` where ``(x0, y0)`` is
    the cutout origin in parent-image pixel coordinates.

    The cutout keeps a VALID GWCS -- the parent i2d's GWCS shifted by the
    cutout origin -- in the ASDF extension, plus a matching FITS WCS in the
    SCI header.  So (a) catalog RA/Dec are exact, (b) the per-frame residual
    / model datamodels stay resample-able, and (c) the residual-mosaic
    ResampleStep spans only the cutout region (the shifted GWCS carries a
    cutout-sized bounding box).  The cutout file lives under
    ``<basepath>/cutouts/<label>/<filtername>/pipeline/`` so every
    filename-derived output (satstar models, bg dumps, residuals) is
    namespaced and never overwrites full-frame products.
    """
    from astropy.nddata import Cutout2D, NoOverlapError
    from astropy.wcs import NoConvergence
    with fits.open(filename) as hdul:
        sci_ww = wcs.WCS(hdul['SCI'].header)
        center, size, _ = _parse_cutout_region(
            options.cutout_region, sci_ww,
            default_size_arcsec=float(getattr(options, 'cutout_size_arcsec', 5.0)))
        label = _cutout_label_for(options)
        try:
            cut = Cutout2D(np.asarray(hdul['SCI'].data), position=center, size=size,
                           wcs=sci_ww, mode='trim', copy=True)
        except (NoOverlapError, NoConvergence) as ex:
            # NoOverlapError: region projects just off the array.
            # NoConvergence: region is far off-field, so the SIP world->pixel
            # inverse diverges.  Either way the frame doesn't cover the region.
            raise CutoutNoOverlap(
                f"cutout region does not overlap {os.path.basename(filename)}") from ex
    yslc, xslc = cut.slices_original
    x0, y0 = int(xslc.start), int(yslc.start)
    ny_c, nx_c = cut.data.shape

    # A region that only grazes the detector edge trims (mode='trim') to a
    # degenerate (thin-strip) crop without raising NoOverlapError.  That is not a
    # usable frame -- treat it as a non-overlap so the per-exposure driver SKIPS
    # it (legitimate for a cutout) instead of feeding a near-empty image
    # downstream, where it crashes: the m1 local-noise map (Gaussian smooth,
    # sigma=3 px) on a <~10 px all-edge strip has no positive finite values.
    # Require each dimension to exceed the noise-smoothing scale, and a minimum
    # count of finite SCI pixels (an edge sliver is mostly NaN/DQ).
    _MIN_CUTOUT_PIX = 16          # > several * smooth_sigma_pix (3.0)
    _MIN_CUTOUT_FINITE = 64
    _n_finite = int(np.isfinite(cut.data).sum())
    if ny_c < _MIN_CUTOUT_PIX or nx_c < _MIN_CUTOUT_PIX or _n_finite < _MIN_CUTOUT_FINITE:
        raise CutoutNoOverlap(
            f"cutout region grazes {os.path.basename(filename)} -> degenerate "
            f"{ny_c}x{nx_c} crop ({_n_finite} finite px)")

    out_basepath = os.path.join(basepath, 'cutouts', label)
    out_dir = os.path.join(out_basepath, filtername, 'pipeline')
    os.makedirs(out_dir, exist_ok=True)
    cutout_filename = os.path.join(
        out_dir, os.path.basename(filename).replace('.fits', f'_cutout_{label}.fits'))

    with ImageModel(filename) as m:
        ny, nx = m.data.shape

        new = m.copy()
        for attr in ('data', 'err', 'dq', 'wht', 'con', 'var_poisson',
                     'var_rnoise', 'var_flat', 'area'):
            if hasattr(m, attr):
                setattr(new, attr, _crop_to_slices(getattr(m, attr), ny, nx, yslc, xslc))
        shifted = _shift_gwcs(m.meta.wcs, x0, y0)
        shifted.bounding_box = ((-0.5, nx_c - 0.5), (-0.5, ny_c - 0.5))
        new.meta.wcs = shifted
        new.save(cutout_filename)

    # Give the cutout a FITS WCS in its SCI header (the shifted GWCS stays in
    # the ASDF extension).  Fit it from the shifted GWCS, not from cut.wcs --
    # cut.wcs is a crop of the parent's SIP approximation and inherits its error.
    # sync_header_to_gwcs fits at 0.01 px, drops stale SIP terms, verifies the
    # result, and writes CTYPE='RA---TAN-SIP' explicitly.  Without that suffix
    # astropy still applies the A_*/B_* distortion, so catalog RA/Dec stay
    # correct, but viewers that honour CTYPE strictly (CARTA) ignore it and
    # DISPLAY the cutout ~0.3-0.5 px off from its own catalog.
    from jwst_gc_pipeline.reduction.fits_wcs_sync import sync_header_to_gwcs
    with fits.open(cutout_filename, mode='update') as h:
        sync_header_to_gwcs(h['SCI'].header, shifted, (ny_c, nx_c),
                            label=os.path.basename(cutout_filename))
        h.flush()

    print(f"CUTOUT '{label}': wrote {cut.data.shape} cutout centered "
          f"{center.to_string('hmsdms')} (origin x0={x0},y0={y0}) -> "
          f"{cutout_filename}", flush=True)
    # x0,y0 = cutout origin in the PARENT frame's pixel coords; the caller
    # uses it to re-origin the spatially-varying PSF grid so the cutout's PSF
    # matches what the full-frame fit would use at the same source positions.
    return label, cutout_filename, out_basepath, x0, y0


def _crop_datamodel_to_finite(filename, pad=4):
    """Crop an i2d datamodel in place to the bounding box of its finite,
    nonzero SCI data (plus ``pad`` px), shifting the GWCS by the crop origin.

    ResampleStep auto-allocates a near-full-frame output canvas even for a
    small cutout (the cutout data ends up filling <1% of it).  This trims the
    mosaic back to the cutout region.  i2d products are plain RA--TAN (no
    SIP), so the FITS WCS crop is an exact ``CRPIX -= origin``.
    """
    with ImageModel(filename) as m:
        d = np.asarray(m.data)
        finite = np.isfinite(d) & (d != 0)
        if not finite.any():
            return
        ys, xs = np.where(finite)
        ny, nx = d.shape
        y0 = max(0, int(ys.min()) - pad); y1 = min(ny, int(ys.max()) + 1 + pad)
        x0 = max(0, int(xs.min()) - pad); x1 = min(nx, int(xs.max()) + 1 + pad)
        if (y0, x0, y1, x1) == (0, 0, ny, nx):
            return  # already tight
        yslc, xslc = slice(y0, y1), slice(x0, x1)

        for attr in ('data', 'err', 'dq', 'wht', 'con', 'var_poisson',
                     'var_rnoise', 'var_flat', 'area'):
            if hasattr(m, attr):
                setattr(m, attr, _crop_to_slices(getattr(m, attr), ny, nx, yslc, xslc))
        ny_c, nx_c = (y1 - y0), (x1 - x0)
        shifted = _shift_gwcs(m.meta.wcs, x0, y0)
        shifted.bounding_box = ((-0.5, nx_c - 0.5), (-0.5, ny_c - 0.5))
        m.meta.wcs = shifted
        m.save(filename)

    # Keep the SCI FITS WCS consistent for astropy consumers (i2d is TAN).
    with fits.open(filename, mode='update') as h:
        for ext in ('SCI', 'ERR', 'CON', 'WHT', 'VAR_POISSON', 'VAR_RNOISE',
                    'VAR_FLAT', 'AREA'):
            if ext in h and 'CRPIX1' in h[ext].header:
                h[ext].header['CRPIX1'] -= x0
                h[ext].header['CRPIX2'] -= y0
        h.flush()
    print(f"cutout: cropped {os.path.basename(filename)} to finite region "
          f"[{x0}:{x1},{y0}:{y1}] ({nx_c}x{ny_c})", flush=True)


# _make_model_image is imported from photometry/psf_fitting.py.

import crowdsource
# fit_im is used only by legacy/crowdsource_step.py via the namespace copy.
from crowdsource.crowdsource_base import fit_im

from jwst_gc_pipeline.reduction.saturated_star_finding import (
    remove_saturated_stars, correct_dq_first_group_saturation,
    satstar_fit_switch_signature, satstar_optin_scoped,
    # `cataloging._prepare_frame_for_photometry` reaches BOTH DQ helpers through
    # this module -- `_L.correct_dq_first_group_saturation(...)` and then
    # `_L.truly_lost_saturated_mask(...)` on the very next line.  Only the first
    # was re-exported, so every per-frame fit raised AttributeError: 16 of 16
    # sgra m12 fan-out tasks died in under a minute each on 2026-08-27, and any
    # fan-out or finalize would have done the same.  Keep the pair together --
    # they are called together, and one without the other is a break.
    truly_lost_saturated_mask)

from jwst_gc_pipeline.svo_filters import SvoFps

import pylab as pl
pl.rcParams['figure.facecolor'] = 'w'
pl.rcParams['image.origin'] = 'lower'

import os
print("Importing webbpsf", flush=True)
import stpsf as webbpsf
import stpsf
print(f"Webbpsf version: {webbpsf.__version__}")
from jwst_gc_pipeline.photometry.psf_grid_io import load_stpsf_grid
import datetime
print("Done with imports", flush=True)

FWHM_TABLE = Path(__file__).resolve().parents[1] / 'reduction' / 'fwhm_table.ecsv'
# NIRISS has its own PSF-FWHM table (0.0656 arcsec/pix native scale); the shared
# fwhm_table.ecsv pixel column is NIRCam-scale and would give a wrong aperture
# radius / grouper separation for NIRISS.
FWHM_TABLE_NIRISS = Path(__file__).resolve().parents[1] / 'reduction' / 'fwhm_table_niriss.ecsv'
REGIONS_DIR = Path(__file__).resolve().parents[2] / 'regions_'


def fwhm_table_path(instrument=None):
    """Package FWHM table for the given instrument (NIRISS -> the NIRISS-scale
    table; else the shared NIRCam/MIRI table).  Reads the process-global
    instrument override when ``instrument`` is not passed."""
    inst = _instrument_from_filter('', instrument=instrument) if instrument else _instrument_override()
    return FWHM_TABLE_NIRISS if inst == 'NIRISS' else FWHM_TABLE

# MIRI_FILTERS / _instrument_from_filter / _inst_token are imported from
# photometry/naming.py (see top-of-file import) so there is one source of truth.

# DQ flags to drop from photometry.  DO_NOT_USE is the umbrella set
# the JWST pipeline already curates; SATURATED is added explicitly so
# the saturated-star branch can split it out for special handling.
# MIRI gets NON_SCIENCE (imager region masks) and PERSISTENCE (latent
# images from prior bright sources, common in MIRI long-wavelength).
_BAD_DQ_FLAGS_NIRCAM = ('DO_NOT_USE', 'SATURATED')
_BAD_DQ_FLAGS_MIRI = ('DO_NOT_USE', 'SATURATED', 'NON_SCIENCE', 'PERSISTENCE')

def _bad_dq_bitmask(instrument, *, keep_recovered_saturation=False):
    """Bitmask of DQ flags dropped from photometry for ``instrument``.

    ``keep_recovered_saturation`` omits SATURATED (the any-group flag) so that
    pixels recovered by the ramp fit stay fittable; the truly-lost core is then
    masked through ``truly_lost_saturated_mask`` and DO_NOT_USE instead (#567).
    """
    flags = _BAD_DQ_FLAGS_MIRI if str(instrument).upper() == 'MIRI' else _BAD_DQ_FLAGS_NIRCAM
    if keep_recovered_saturation:
        flags = tuple(f for f in flags if f != 'SATURATED')
    bm = 0
    for f in flags:
        bm |= int(dqflags.pixel[f])
    return bm


def normalize_vgroup_id(vgroup_id):
    if vgroup_id is None or vgroup_id == '':
        return '', None

    vgroup_token = str(vgroup_id)
    if vgroup_token.startswith('_vgroup'):
        vgroup_token = vgroup_token.removeprefix('_vgroup')

    if vgroup_token.isdigit():
        return f'_vgroup{vgroup_token}', int(vgroup_token)

    digit_match = re.search(r'\d+', vgroup_token)
    if digit_match is not None:
        return f'_vgroup{vgroup_token}', int(digit_match.group(0))

    return f'_vgroup{vgroup_token}', None


def print(*args, **kwargs):
    now = datetime.datetime.now().isoformat()
    from builtins import print as printfunc
    return printfunc(f"{now}:", *args, **kwargs)


class WrappedPSFModel(crowdsource.psf.SimplePSF):
    """
    wrapper for photutils GriddedPSFModel
    """
    def __init__(self, psfgridmodel, stampsz=19):
        self.psfgridmodel = psfgridmodel
        self.default_stampsz = stampsz

    def __call__(self, col, row, stampsz=None, deriv=False):

        if stampsz is None:
            stampsz = self.default_stampsz

        parshape = numpy.broadcast(col, row).shape
        tparshape = parshape if len(parshape) > 0 else (1,)

        # numpy uses row, column notation
        rows, cols = np.indices((stampsz, stampsz)) - (np.array([stampsz, stampsz])-1)[:, None, None] / 2.

        # explicitly broadcast
        col = np.atleast_1d(col)
        row = np.atleast_1d(row)

        # One evaluate() per source: GriddedPSFModel.evaluate forces x_0/y_0 to
        # scalars, so this cannot be vectorised without replacing photutils'
        # interpolator.  Only the (unused) crowdsource fit_im branch gets here.
        stamps = []
        for i in range(len(col)):
            stamps.append(self.psfgridmodel.evaluate(cols+col[i], rows+row[i], 1, col[i], row[i]))

        stamps = np.array(stamps)

        # for oversampled stamps, they may not be normalized
        stamps /= stamps.sum(axis=(1,2))[:,None,None]

        if deriv:
            dpsfdrow, dpsfdcol = np.gradient(stamps, axis=(1, 2))

        ret = stamps
        if parshape != tparshape:
            ret = ret.reshape(stampsz, stampsz)
            if deriv:
                dpsfdrow = dpsfdrow.reshape(stampsz, stampsz)
                dpsfdcol = dpsfdcol.reshape(stampsz, stampsz)
        if deriv:
            ret = (ret, dpsfdcol, dpsfdrow)

        return ret


def write_via_local_scratch(final_path, write_fn):
    """Build a per-frame product on node-local ``$SLURM_TMPDIR``, then copy it to
    ``final_path`` on shared storage.

    The many-small-write FITS/table construction (header padding, table
    serialisation, checksums) lands on fast local disk, and only a single
    sequential streaming copy touches the shared filesystem.  This cuts the
    random-I/O + metadata burst that ``N`` array-tasks x ``M`` workers create
    during the per-frame m12 write storm -- the failure mode behind the
    multi-hour shared-FS stall documented in ``PERFORMANCE_BRICK.md``.

    ``write_fn`` is a callable taking a path and writing the product there, e.g.
    ``lambda p: tbl.write(p, overwrite=True)``.  Falls back to writing
    ``final_path`` directly when no local scratch is configured, or if the
    local write/copy fails (e.g. scratch full), so behaviour is unchanged off
    SLURM and never loses the output.

    Every path into ``final_path`` is atomic (``atomic_io.atomic_write``): the
    copy, and the direct write, land on a hidden temporary beside it and are
    ``os.replace``-d into position.  The module pass and the ``merged`` pass
    both fit every frame and, at m12, write this same detector-keyed name
    (from m3 on the name carries the merge label,
    ``naming.perframe_label_token``), possibly at
    the same moment in two shards (#840), and a copy straight onto
    ``final_path`` left a window in which the other task could read a
    truncated catalog.
    """
    scratch = os.environ.get('SLURM_TMPDIR')
    if not scratch or not os.path.isdir(scratch):
        with atomic_write(final_path, hidden=True) as dest:
            write_fn(dest)
        return
    import tempfile
    import shutil
    fd, tmp = tempfile.mkstemp(prefix='wlc_',
                               suffix='_' + os.path.basename(final_path),
                               dir=scratch)
    os.close(fd)
    try:
        write_fn(tmp)
        with atomic_write(final_path, hidden=True) as dest:
            shutil.copyfile(tmp, dest)
    except OSError as ex:
        print(f"[io] local-scratch write for {final_path} failed ({ex}); "
              f"writing directly to shared storage", flush=True)
        with atomic_write(final_path, hidden=True) as dest:
            write_fn(dest)
    finally:
        try:
            os.remove(tmp)
        except OSError:
            pass


# Set True for --cutout-region runs: diagnostic PNGs are disabled (the fixed
# zoom regions rarely intersect a small cutout and the plots aren't useful at
# that scale).  Only affects cutout runs; full-frame diagnostics are unchanged.
# Flipped on the host module by legacy/crowdsource_step.py (do_photometry_step,
# ~line 895) when a cutout region is in use.
_SUPPRESS_DIAGNOSTICS = False


def _noop_savefig(*args, **kwargs):
    return None


def catalog_zoom_diagnostic(data, modsky, zoomcut, stars):

    # Disabled entirely for cutout runs (see _SUPPRESS_DIAGNOSTICS).
    if _SUPPRESS_DIAGNOSTICS:
        return

    # A fixed zoom region (e.g. slice(128,256)) may not intersect the image
    # -- notably for a small --cutout-region run -- leaving an empty array
    # that crashes simple_norm's percentile.  These diagnostics are
    # non-essential, so skip cleanly when the zoom is empty.
    if np.asarray(data[zoomcut]).size == 0:
        print(f"catalog_zoom_diagnostic: zoom region {zoomcut} is empty for "
              f"data shape {np.asarray(data).shape}; skipping plot", flush=True)
        return

    # make sure stars is a table
    try:
        'qf' in stars.colnames
    except AttributeError:
        stars = Table(stars)

    pl.figure(figsize=(12,12))
    im = pl.subplot(2,2,1).imshow(data[zoomcut],
                                  norm=simple_norm(data[zoomcut],
                                                   stretch='log',
                                                   max_percent=99.95,
                                                   vmin=0), cmap='gray')
    pl.xticks([]); pl.yticks([]); pl.title("Data")
    pl.colorbar(mappable=im)
    im = pl.subplot(2,2,2).imshow(modsky[zoomcut],
                                  norm=simple_norm(modsky[zoomcut],
                                                   stretch='log',
                                                   max_percent=99.95,
                                                   vmin=0), cmap='gray')
    pl.xticks([]); pl.yticks([]); pl.title("fit_im model+sky")
    pl.colorbar(mappable=im)

    resid = (data[zoomcut] - modsky[zoomcut])
    rms = stats.mad_std(resid, ignore_nan=True)
    if np.isnan(rms):
        raise ValueError("RMS is nan, this shouldn't happen")

    norm = (simple_norm(resid, stretch='asinh', max_percent=99.95, min_percent=0.5)
            if np.nanmin(resid) > 0 else
            simple_norm(resid, stretch='log', vmax=np.nanpercentile(resid, 99.95), vmin=-2*rms))

    im = pl.subplot(2,2,3).imshow(resid,
                                  norm=norm,
                                  cmap='gray')
    pl.xticks([]); pl.yticks([]); pl.title(f"data-modsky (rms={rms:10.3g})")
    pl.colorbar(mappable=im)
    im = pl.subplot(2,2,4).imshow(data[zoomcut],
                                  norm=simple_norm(data[zoomcut],
                                                   stretch='log',
                                                   max_percent=99.95,
                                                   vmin=0), cmap='gray')

    if 'qf' in stars.colnames:
        # used in analysis
        qgood = ((stars['qf'] > 0.9) &
                 (stars['spread_model'] < 0.25) &
                 (stars['fracflux'] > 0.75)
                )
        neg = stars['flux'] < 0
    elif 'qfit' in stars.colnames:
        # heuristic quality cuts for the daophot-style columns
        qgood = ((stars['qfit'] < 0.4) &
                 (stars['cfit'] < 0.1) &
                 (stars['flags'] == 0))
        neg = stars['flux_fit'] < 0
    else:
        qgood = np.ones(len(stars), dtype='bool')
        neg = np.zeros(len(stars), dtype='bool')

    axlims = pl.axis()
    if zoomcut[0].start:
        # pl.axis([0,zoomcut[0].stop-zoomcut[0].start, 0, zoomcut[1].stop-zoomcut[1].start])
        ok = ((stars['x'] >= zoomcut[1].start) &
              (stars['x'] <= zoomcut[1].stop) &
              (stars['y'] >= zoomcut[0].start) &
              (stars['y'] <= zoomcut[0].stop))
        pl.subplot(2,2,4).scatter(stars['x'][ok & ~qgood]-zoomcut[1].start,
                                  stars['y'][ok & ~qgood]-zoomcut[0].start,
                                  marker='+', color='y', s=8, linewidth=0.5)
        pl.subplot(2,2,4).scatter(stars['x'][ok & qgood]-zoomcut[1].start,
                                  stars['y'][ok & qgood]-zoomcut[0].start,
                                  marker='x', color='r', s=8, linewidth=0.5)
        pl.subplot(2,2,4).scatter(stars['x'][neg]-zoomcut[1].start,
                                  stars['y'][neg]-zoomcut[0].start,
                                  marker='1', color='b', s=8, linewidth=0.5)
    else:
        pl.subplot(2,2,4).scatter(stars['x'][~qgood],
                                  stars['y'][~qgood], marker='+', color='lime', s=5, linewidth=0.5)
        pl.subplot(2,2,4).scatter(stars['x'][qgood],
                                  stars['y'][qgood], marker='x', color='r', s=5, linewidth=0.5)
        pl.subplot(2,2,4).scatter(stars['x'][neg],
                                  stars['y'][neg], marker='1', color='b', s=5, linewidth=0.5)
    pl.axis(axlims)
    pl.xticks([]); pl.yticks([]); pl.title("Data with stars");
    pl.colorbar(mappable=im)
    pl.tight_layout()


# Table column-convention resolvers factored into photometry/column_utils.py
# (bloat refactor).  Imported here so existing references (_get_source_xy etc.,
# and _L.<name> access from cataloging.py) keep working unchanged.
from jwst_gc_pipeline.photometry.satstar_wcs_refresh import (
    refresh_satstar_skycoords)
from jwst_gc_pipeline.photometry.satstar_position_qa import log_satstar_position_qa
from jwst_gc_pipeline.photometry.satstar_columns import finalize_satstar_columns
from jwst_gc_pipeline.photometry.column_utils import (
    _XY_COLUMN_CANDIDATES, _get_source_xy, _column_to_float_array,
    _best_available_xy, _has_any_xy_columns, _skycoord_radec_arrays,
)


def _resolve_seed_skycoords(seed_table, ww=None, preferred_skycoord_col=None):
    """Ensure ``seed_table`` has a vectorised ``SkyCoord``-mixin
    ``skycoord`` column suitable for direct ``ww.world_to_pixel`` and
    bulk ``.ra.deg`` / ``.dec.deg`` access.

    Resolution order (each is one vector SkyCoord construction):
      1. Already a SkyCoord-mixin ``skycoord`` column -> verify no masked
         rows; if any are masked, fall through to step 3 to backfill.
      2. Plain ``ra``/``dec`` columns -> build mixin from those.
         (Common for union seed catalogues built by build_union_seed_catalog.py.)
      3. Merge across SkyCoord-mixin candidate columns, taking the first
         UNMASKED value per row (preferred col first).  Critical when
         vstacking heterogeneous tables (e.g. iter1 daophot rows carry
         ``skycoord_centroid``, satstar rows carry ``skycoord_fit``;
         each column is masked on the rows belonging to the other table).
         Taking the first named column and calling ``.unmasked`` reads the
         (0,0) fill sentinel on those masked rows -- the Star B regression
         of 2026-06-02 -- so the merge is per-row.
      4. Only ``(x, y)`` available + a WCS -> bulk ``ww.pixel_to_world``
         backfill for any rows still missing sky.

    Object-dtype columns of SkyCoord scalars are NOT supported: producing
    one is a bug at the call site (it forces a per-row Python loop in
    every consumer).  Raise loudly if no resolution path applies.
    """
    seed_table = _as_table(seed_table)
    nsrc = len(seed_table)
    if nsrc == 0:
        return seed_table

    def _column_mask(col):
        """Return per-row mask (True=masked) for a SkyCoord mixin column."""
        m = np.zeros(len(col), dtype=bool)
        for axis in ('ra', 'dec'):
            sub = getattr(col, axis, None)
            sub_mask = getattr(sub, 'mask', None)
            if sub_mask is None:
                continue
            sub_mask = np.asarray(sub_mask)
            if sub_mask.shape == m.shape:
                m |= sub_mask
        return m

    # 1. Already a SkyCoord column.  Accept ONLY if no rows are masked
    # (otherwise (0,0) sentinel rows would silently pass through to
    # world_to_pixel).
    if ('skycoord' in seed_table.colnames
            and isinstance(seed_table['skycoord'], SkyCoord)):
        if not np.any(_column_mask(seed_table['skycoord'])):
            return seed_table

    # 2. Plain ra/dec columns -> one vector SkyCoord.  Only take this shortcut
    # when no preferred SkyCoord column was asked for: a requested
    # ``skycoord_{filter}`` overrides the union's ra/dec and must win.
    # Regression: test_crowdsource_long_regressions.py.
    if ('skycoord' not in seed_table.colnames
            and 'ra' in seed_table.colnames and 'dec' in seed_table.colnames
            and preferred_skycoord_col is None):
        ra_arr = np.asarray(seed_table['ra'], dtype=float)
        dec_arr = np.asarray(seed_table['dec'], dtype=float)
        seed_table['skycoord'] = SkyCoord(ra=ra_arr * u.deg,
                                          dec=dec_arr * u.deg,
                                          frame='icrs')
        return seed_table

    # 3. Merge across candidate SkyCoord-mixin columns.  For each row,
    # take the first UNMASKED ra/dec across the candidate list.  Rows
    # with no valid candidate are left as NaN so downstream callers
    # filter them explicitly (not silently via a (0,0) fill).
    sky_columns = []
    if preferred_skycoord_col is not None:
        sky_columns.append(preferred_skycoord_col)
    sky_columns.extend(['skycoord', 'skycoord_fit',
                        'skycoord_centroid', 'skycoord_ref'])
    ra_master = np.full(nsrc, np.nan, dtype=float)
    dec_master = np.full(nsrc, np.nan, dtype=float)
    for colname in sky_columns:
        if colname not in seed_table.colnames:
            continue
        col = seed_table[colname]
        if not isinstance(col, SkyCoord):
            continue
        mask = _column_mask(col)
        unmasked_col = col.unmasked if hasattr(col, 'unmasked') else col
        col_ra = np.asarray(unmasked_col.ra.deg, dtype=float)
        col_dec = np.asarray(unmasked_col.dec.deg, dtype=float)
        need = np.isnan(ra_master) & ~mask
        if np.any(need):
            ra_master[need] = col_ra[need]
            dec_master[need] = col_dec[need]
        if not np.any(np.isnan(ra_master)):
            break

    # 4. Backfill any still-NaN rows from (x, y) + ww when available.
    if ww is not None and np.any(np.isnan(ra_master)) and _has_any_xy_columns(seed_table):
        xvals, yvals = _best_available_xy(seed_table)
        need = (np.isnan(ra_master)
                & np.isfinite(np.asarray(xvals, dtype=float))
                & np.isfinite(np.asarray(yvals, dtype=float)))
        if np.any(need):
            derived = ww.pixel_to_world(np.asarray(xvals)[need],
                                        np.asarray(yvals)[need])
            ra_master[need] = np.asarray(derived.ra.deg, dtype=float)
            dec_master[need] = np.asarray(derived.dec.deg, dtype=float)

    if (not np.any(np.isfinite(ra_master))
            and not any(c in seed_table.colnames
                        for c in (['ra', 'dec', 'skycoord']
                                  + sky_columns
                                  + (['x', 'y'] if ww is not None else [])))):
        raise ValueError(
            'Could not determine sky coordinates: seed table has no '
            f'skycoord/ra/dec/(x,y)+ww input. Columns: {seed_table.colnames}'
        )

    seed_table['skycoord'] = SkyCoord(ra=ra_master * u.deg,
                                      dec=dec_master * u.deg,
                                      frame='icrs')
    return seed_table


def _sample_background_map(background_map, xvals, yvals):
    """Sample a 2D background image at source coordinates using nearest-neighbor lookup."""
    sampled = np.full(len(xvals), np.nan, dtype='float32')
    if background_map is None:
        return sampled

    xi = np.rint(np.asarray(xvals)).astype(int)
    yi = np.rint(np.asarray(yvals)).astype(int)
    inbounds = ((xi >= 0) & (yi >= 0) &
                (yi < background_map.shape[0]) &
                (xi < background_map.shape[1]))
    sampled[inbounds] = background_map[yi[inbounds], xi[inbounds]]
    return sampled


# _iteration_token / _bgsub_token are imported from photometry/naming.py (see
# the import near the top of this module, beside _strip_chunk).


def obs_token(proposal_id, field):
    """Per-observation filename disambiguator for multi-obs targets.

    Proposal 2211 (gc2211) comprises 5 GC pointings (obs 023/028/046/049/050)
    that REUSE the same ``(visit, vgroup, exp)`` tuples, so the obs-less per-frame
    catalog-table name ``{filter}_{module}_visit001_vgroup02201_exp00001_...`` is
    identical across obs that share a filter and silently overwrites (= data loss;
    F200W: o023/o046/o049/o050; F277W: all 5).  Proposal 10678 (the GC Treasury
    program) is the same shape at 139 tiles: every obs images F212N+F480M under
    the one gc-treasury tree with per-obs restarted numbering, so the second tile
    would overwrite the first (issue #416).  Insert ``_o{field}`` for these
    proposals (``naming.MULTIOBS_PROPOSALS``) so each obs writes a distinct
    catalog table.  The per-frame residual/model products under
    ``{filter}/pipeline/`` already carry ``-o{field}`` and are unaffected.
    Other proposals are single-obs-per-basepath and get the empty token, so
    their filenames and existing products are unchanged.

    ``field`` goes through ``naming.observation_field_token``, which normalises
    ``'1'`` to the ``'001'`` spelling every reader of the token expects and
    refuses a field that does not name an observation -- a program registered
    with the wildcard obsid and run without ``--field`` stops here rather than
    writing a literal ``_o*`` into every catalog name it produces.
    """
    # The rule itself lives in naming.perframe_obs_token, so the merge's input
    # glob predicts exactly what this writes rather than re-deriving it
    # (issue #316).  ngc6334's two proposals (7213, 6778) share a target dir,
    # filters, obs number AND (visit, vgroup, exp) tuples, so their per-frame
    # catalog names collide and the second run overwrites the first; they are
    # tagged by proposal id there.
    return perframe_obs_token(proposal_id, field)


def _obs_token_from_options(options):
    return obs_token(getattr(options, 'proposal_id', None),
                     getattr(options, 'field', None))


def _predict_output_tokens(options, visit_id=None, vgroup_id=None,
                           exposure_id=None, iteration_label=None):
    """Reproduce the per-exposure tokens used when writing catalog outputs.

    Kept in sync with the actual writers so --skip-if-done and
    --list-missing-tasks can check whether the expected output already exists
    without running photometry:

    - daophot: ``save_photutils_results`` in this module (the ``tblfilename``
      f-string).
    - crowdsource: ``legacy/crowdsource_step.py::save_crowdsource_results``
      (its ``tblfilename`` f-string), called from ``do_photometry_step``'s
      weighted-fit loop.
    """
    visitid_ = f'_visit{int(visit_id):03d}' if visit_id not in (None, '') else ''
    vgroupid_, _ = normalize_vgroup_id(vgroup_id)
    if exposure_id in (None, ''):
        exposure_ = ''
    else:
        exposure_ = f'_exp{int(exposure_id):05d}'
    desat = '_unsatstar' if options.desaturated else ''
    bgsub = _bgsub_token(options)
    epsf_ = ('_epsf' if options.epsf else '') + hybrid_psf_token()
    blur_ = '_blur' if options.blur else ''
    group_ = '_group' if options.group else ''
    if iteration_label is None:
        iter_label = options.iteration_label or None
    else:
        iter_label = iteration_label if iteration_label != '' else None
    iter_ = _iteration_token(iter_label)
    return visitid_, vgroupid_, exposure_, desat, bgsub, epsf_, blur_, group_, iter_


def _predict_tblfilename(basepath, filtername, module, options,
                         visit_id, vgroup_id, exposure_id,
                         iteration_label=None, method='daophot',
                         basic_or_iterative='iterative', merge_label=None):
    """Predicted per-frame catalog path, as ``save_photutils_results`` names it.

    ``merge_label``: the merge label of the pass that writes it (the manual
    path's ``nrca`` / ``nrcb`` / ``merged``).  At m3..m7 it adds the
    ``_lbl{merge_label}`` token after ``_daophot_{kind}``
    (``naming.perframe_label_token``); ``None`` predicts the legacy name.
    """
    (visitid_, vgroupid_, exposure_, desat, bgsub,
     epsf_, blur_, group_, iter_) = _predict_output_tokens(
        options, visit_id, vgroup_id, exposure_id, iteration_label)
    obs_ = _obs_token_from_options(options)
    if method == 'daophot':
        _iter_label = (getattr(options, 'iteration_label', None) or None
                       if iteration_label is None else iteration_label)
        label_ = perframe_label_token(_iter_label, merge_label)
        return (f'{basepath}/{filtername}/'
                f'{filtername.lower()}_{module}{obs_}{visitid_}{vgroupid_}{exposure_}'
                f'{desat}{bgsub}{epsf_}{blur_}{group_}{iter_}'
                f'_daophot_{basic_or_iterative}{label_}.fits')
    # Crowdsource writer = legacy/crowdsource_step.py::save_crowdsource_results.
    # It writes NO obs token, and its ``{fpsf}`` slot is always '' on the live
    # path (the refit_psf loop is pinned to refit_psf=False), so neither token
    # appears here.  Including ``{obs_}`` (as this used to) made the prediction
    # never match the writer for multi-obs proposals.
    return (f'{basepath}/{filtername}/'
            f'{filtername.lower()}_{module}{visitid_}{vgroupid_}{exposure_}'
            f'{desat}{bgsub}{blur_}{iter_}'
            f'_crowdsource_{basic_or_iterative}.fits')


#: ``--manual-stop-after-phase=m12`` runs BOTH m1 and m2 and writes a file for
#: each (cataloging.py:2271 and :2291).  The last one written is the sentinel;
#: an m12 job that died between them is not done.  Every other phase writes one
#: file, labelled with the phase itself (cataloging.py:2312).
_MANUAL_PHASE_LAST_LABEL = {'m12': 'm2'}

#: Phases whose fit subtracts the residual background, so their filenames carry
#: `_resbgsub`.  PHASE-derived, not option-derived: cataloging.py:4601 computes
#: it per phase onto a per-phase COPY of the options
#: (`opts_phase.use_iter3_residual_bg`), which the launcher never sets on the
#: top-level options the predictor sees.  Reading `options` here mispredicted
#: m5/m6/m7 -- three of the six phases.
_RESBGSUB_PHASES = ('m5', 'm6', 'm7')


def _manual_sentinel_label(phase):
    """The ``iteration_label`` the manual per-frame path LAST writes for
    ``phase``, or ``None`` when there is no manual phase."""
    phase = (phase or '').strip()
    if not phase:
        return None
    return _MANUAL_PHASE_LAST_LABEL.get(phase, phase)


def _manual_phase_of(options):
    """The per-frame phase this invocation runs, or ``''``.

    ``--manual-stop-after-phase`` is the unit the per-frame SLURM fan-out
    schedules, so it names the sentinel.
    """
    return (getattr(options, 'manual_stop_after_phase', '') or '').strip()


def perframe_sentinel_key(options, module, file_detector):
    """``(file_module, manual_phase)`` for a per-exposure existence check.

    BOTH ``--list-missing-tasks`` and ``--skip-if-done`` must ask the question
    the same way, so they ask it through here.  They did not, and that is how
    #333 shipped half-fixed: the LIST path was corrected and the SKIP path was
    not, giving flatly contradictory answers about the same 1248 frames on the
    live sgrb2 tree --

        --list-missing-tasks   recognised as done   1248 / 1248
        --skip-if-done         recognised as done      0 / 1248

    -- which is worse than either answer alone, because the resume is told
    there is nothing to do and then redoes all of it.

    The two corrections, both keyed on being a manual per-frame run:

    * name by DETECTOR, not by module.  ``save_photutils_results`` writes the
      detector token unconditionally; ``module`` is only the merge label.  The
      live fan-out runs ``--modules=nrca``, so predicting ``f150w_nrca_...``
      never matched the written ``f150w_nrca1_...``.
    * label by PHASE, not by ``options.iteration_label``.  The launcher passes
      the phase per call; the top-level option the predictor sees is empty.
    """
    phase = _manual_phase_of(options)
    file_module = file_detector if (phase or module == 'merged') else module
    return file_module, phase


def _expected_output_exists(basepath, filtername, module, options,
                            visit_id, vgroup_id, exposure_id,
                            iteration_label=None, manual_phase=None,
                            source_exposure=None, merge_label=None):
    """Main output sentinel for --skip-if-done / --list-missing-tasks.

    daophot-iterative is the final step when --daophot is set (or basic when
    --basic-only); crowdsource nsky0 is the final step otherwise.

    ``manual_phase`` selects the MANUAL per-frame path.  It is an explicit
    ARGUMENT rather than something sniffed off ``options`` on purpose: the
    legacy cutout loop copies the options wholesale
    (``legacy/crowdsource_step.py:426``), so a run carrying
    ``--manual-stop-after-phase`` would otherwise have its own per-phase
    ``iteration_label`` (None/iter2/iter3/iter4) overwritten by the manual one
    and report three of its four phases already done -- a FALSE skip, which is
    far worse than the missed skip this fixes.

    On that path the writer emits ``_daophot_basic`` unconditionally
    (``_save_manual_pass``, cataloging.py:2062, never reads ``--daophot``),
    labels the file with the phase (m12 -> the m2 pass), and derives
    ``_resbgsub`` from the PHASE (cataloging.py:4601).

    ``source_exposure`` is the crf this frame would be measured on, and it
    turns ``os.path.exists`` into "does MY output exist".  Without it the
    sentinel is the mirror of the overwrite #718 is about: where two
    observations under one basepath spell one per-frame name -- 134 exposure
    keys on cloudef today -- a file the OTHER observation wrote answers
    ``True``, ``--skip-if-done`` skips every colliding frame, the run exits 0
    having measured nothing, and the foreign photometry stands in for it
    downstream.  A foreign file therefore reads as NOT done, which routes the
    frame to the writer, where ``assert_no_foreign_observation_overwrite``
    stops the run by name.  Callers that cannot name a source exposure pass
    None and get the plain existence test, as before.
    """
    manual_label = _manual_sentinel_label(manual_phase)
    if manual_label is not None:
        method = 'daophot'
        basic_or_iterative = 'basic'
        iteration_label = manual_label
        want_resbg = manual_phase in _RESBGSUB_PHASES
        if bool(getattr(options, 'use_iter3_residual_bg', False)) != want_resbg:
            options = copy.copy(options)
            options.use_iter3_residual_bg = want_resbg
    elif options.daophot:
        method = 'daophot'
        basic_or_iterative = 'basic' if options.basic_only else 'iterative'
    else:
        method = 'crowdsource'
        # The live legacy loop (legacy/crowdsource_step.py::do_photometry_step)
        # runs a single weighted fit with nsky=0 and writes suffix 'nsky0'.
        # The 'unweighted' save there is disabled (``if False:``), so the old
        # '_crowdsource_unweighted' sentinel never existed on disk and
        # --skip-if-done never matched in crowdsource mode.
        basic_or_iterative = 'nsky0'
    # ``merge_label`` (manual path): the m3..m7 per-frame name carries the
    # pass's merge label (naming.perframe_label_token), so "done" means THIS
    # label's file.  A legacy untokened file is not accepted: it predates the
    # token and may hold another label's fit of the frame, so the frame is
    # reported missing and refit (as cataloging's marker resume does).
    path = _predict_tblfilename(basepath, filtername, module, options,
                                visit_id, vgroup_id, exposure_id,
                                iteration_label=iteration_label,
                                method=method,
                                basic_or_iterative=basic_or_iterative,
                                merge_label=(merge_label if manual_label
                                             is not None else None))
    if not os.path.exists(path):
        return False
    conflict = foreign_observation_conflict(path, source_exposure)
    if conflict is not None:
        mine, theirs = conflict
        print(f"skip-if-done: {path} exists but records proposal {theirs[0]} "
              f"observation {theirs[1]}, and this frame is proposal {mine[0]} "
              f"observation {mine[1]} -- NOT done (issue #718).", flush=True)
        return False
    return True


def _as_table(data):
    if isinstance(data, Table):
        return Table(data, copy=True)
    if isinstance(data, str):
        return Table.read(data)
    return Table(data)


def _combine_seed_and_satstars(seed_catalog, satstar_table):
    seed_table = _as_table(seed_catalog)
    if 'is_saturated' not in seed_table.colnames:
        seed_table['is_saturated'] = np.zeros(len(seed_table), dtype=bool)

    if satstar_table is None:
        return seed_table

    satstar_table = _as_table(satstar_table)
    if len(satstar_table) == 0:
        return seed_table

    if 'is_saturated' not in satstar_table.colnames:
        satstar_table['is_saturated'] = np.ones(len(satstar_table), dtype=bool)

    return vstack([seed_table, satstar_table], metadata_conflicts='silent')


def _augment_seed_catalog_with_detections_sky(seed_catalog, detection_catalog, ww,
                                              match_radius_pix=1.0,
                                              preferred_seed_skycoord_col=None,
                                              return_stats=False):
    seed_table = _resolve_seed_skycoords(_as_table(seed_catalog), ww=ww,
                                         preferred_skycoord_col=preferred_seed_skycoord_col)
    detection_table = _as_table(detection_catalog)
    stats = {
        'seed_input': len(seed_table),
        'detection_input': len(detection_table),
        'detection_finite_xy': 0,
        'detection_added': 0,
        'detection_rejected_match': 0,
    }

    if len(seed_table) == 0:
        stats['detection_added'] = len(detection_table)
        if return_stats:
            return detection_table, stats
        return detection_table
    if len(detection_table) == 0:
        if return_stats:
            return seed_table, stats
        return seed_table

    det_x, det_y = _best_available_xy(detection_table)
    det_finite = np.isfinite(det_x) & np.isfinite(det_y)
    if not np.any(det_finite):
        if return_stats:
            return seed_table, stats
        return seed_table

    stats['detection_finite_xy'] = int(np.sum(det_finite))

    det_sky = ww.pixel_to_world(det_x[det_finite], det_y[det_finite])
    det_ra = np.asarray(det_sky.ra.deg, dtype=float)
    det_dec = np.asarray(det_sky.dec.deg, dtype=float)
    detection_table = detection_table[det_finite]
    # Assign the SkyCoord array directly as a mixin column.  The previous
    # per-cell loop produced an object-dtype list of scalar SkyCoords which
    # forced every downstream consumer into a Python-level per-row scan.
    detection_table['skycoord'] = det_sky
    if 'is_saturated' not in detection_table.colnames:
        detection_table['is_saturated'] = np.zeros(len(detection_table), dtype=bool)

    seed_ra, seed_dec = _skycoord_radec_arrays(seed_table, 'skycoord')
    valid_seed_idx = np.isfinite(seed_ra) & np.isfinite(seed_dec)
    if not np.any(valid_seed_idx):
        combined = vstack([seed_table, detection_table], metadata_conflicts='silent')
        if 'is_saturated' not in combined.colnames:
            combined['is_saturated'] = np.zeros(len(combined), dtype=bool)
        stats['detection_added'] = len(detection_table)
        stats['detection_rejected_match'] = 0
        if return_stats:
            return combined, stats
        return combined

    seed_sky = SkyCoord(ra=seed_ra[valid_seed_idx] * u.deg,
                        dec=seed_dec[valid_seed_idx] * u.deg,
                        frame='icrs')
    det_sky_all = SkyCoord(ra=det_ra * u.deg,
                           dec=det_dec * u.deg,
                           frame='icrs')
    _, sep2d, _ = det_sky_all.match_to_catalog_sky(seed_sky)
    pixscale = ww.proj_plane_pixel_area()**0.5
    match_radius = (match_radius_pix * pixscale).to(u.arcsec)
    keep = sep2d > match_radius

    stats['detection_added'] = int(np.sum(keep))
    stats['detection_rejected_match'] = int(len(keep) - np.sum(keep))

    combined = vstack([seed_table, detection_table[keep]], metadata_conflicts='silent')
    if 'is_saturated' not in combined.colnames:
        combined['is_saturated'] = np.zeros(len(combined), dtype=bool)
    if return_stats:
        return combined, stats
    return combined


def _protect_mask(x, y, protect_xy, protect_radius_pix):
    """Boolean mask over (x, y) fits within ``protect_radius_pix`` of any coadd-
    confirmed seed position in ``protect_xy`` (Nx2 pixel array).  Used to exempt
    real, independently-confirmed stars from the satstar-wing / near-saturation
    drops in dense fields (W51 IRS2): a real star on a bright neighbour's wing
    would otherwise be culled as a wing artifact."""
    if protect_xy is None or len(protect_xy) == 0 or protect_radius_pix <= 0:
        return np.zeros(len(x), dtype=bool)
    pts = np.column_stack([np.asarray(x, dtype=float), np.asarray(y, dtype=float)])
    finite = np.isfinite(pts[:, 0]) & np.isfinite(pts[:, 1])
    prot = np.zeros(len(x), dtype=bool)
    if not np.any(finite):
        return prot
    tree = cKDTree(np.asarray(protect_xy, dtype=float))
    dd, _ = tree.query(pts[finite], k=1)
    prot[finite] = dd <= float(protect_radius_pix)
    return prot


def _mask_pixel_tree(mask):
    """``cKDTree`` over the pixel centres ``(column, row)`` of the True pixels
    of ``mask``; ``None`` when there are none."""
    rows, cols = np.nonzero(mask)
    if len(rows) == 0:
        return None
    return cKDTree(np.column_stack([cols, rows]).astype(float))


def _continuous_sat_distance(x, y, in_frame, tree):
    """Euclidean distance from each fitted ``(x, y)`` to the centre of the
    nearest pixel in ``tree`` (``_mask_pixel_tree``), ``inf`` for rows outside
    ``in_frame`` and for an empty tree.  No rounding of the position."""
    dist = np.full(len(x), np.inf, dtype=float)
    if tree is not None and np.any(in_frame):
        dist[in_frame] = tree.query(np.column_stack([x[in_frame], y[in_frame]]))[0]
    return dist


def _seeded_companion_mask(tbl, x, y, ix, iy, in_frame, *, seed_xy,
                           seed_radius_pix, lost_dist_map, max_sat_dist_pix,
                           lost_dist=None):
    """Fits exempt from the near-saturation drop as seeded companions.

    A fit qualifies when it lies within ``seed_radius_pix`` of a seed
    position (the i2d / cross-band seed catalog the pass was seeded from),
    its nearest SATURATED pixel that the fit still treats as lost
    (``lost_dist_map``, looked up at the rounded position; or ``lost_dist``,
    the per-row distance of the continuous rule when given) is more than
    ``max_sat_dist_pix`` away, and it has a
    finite ``flux_fit > 0`` and a finite ``qfit``.  The SATURATED pixels
    closer than that are then all valid-rate pixels the frame preparation
    gave back to the fit (``_handoff_restore_pixels``), i.e. the late-group
    footprint of a handed-off bright neighbour, not the fit's own core.

    gc-treasury F480M (stars 2, 3 and 6 of the residual-pox list): i2d-seeded
    companions 4-5 px from a ~2e4 hand-off primary were fitted and then dropped
    because that primary's restored footprint reaches within 1 px of them; the
    nearest still-lost SATURATED pixel is 3-22 px away.  A table without a
    ``qfit`` column exempts nothing.
    """
    comp = _protect_mask(x, y, seed_xy, seed_radius_pix)
    if not comp.any():
        return comp
    if lost_dist is not None:
        lost = np.asarray(lost_dist, dtype=float)
    else:
        lost = np.zeros(len(x), dtype=float)
        lost[in_frame] = lost_dist_map[iy[in_frame], ix[in_frame]]
    comp &= lost > float(max_sat_dist_pix)
    flux = np.asarray(tbl['flux_fit'], dtype=float)
    comp &= np.isfinite(flux) & (flux > 0)
    if 'qfit' in tbl.colnames:
        comp &= np.isfinite(np.asarray(tbl['qfit'], dtype=float))
    else:
        comp[:] = False
    return comp


def _filter_near_saturation(phot_obj, dq, *, max_sat_dist_pix,
                            label, max_log_rows=50,
                            protect_xy=None, protect_radius_pix=0.0,
                            handoff_xy=None, handoff_radius_pix=0.0,
                            companion_seed_xy=None,
                            companion_seed_radius_pix=0.0,
                            companion_restored_mask=None,
                            continuous_dist=False):
    """Drop fits from ``phot_obj.results`` whose center is within
    ``max_sat_dist_pix`` pixels of any SATURATED-DQ pixel and keep the
    PSFPhotometry object's state consistent.

    By default the distance is read from the distance transform at the pixel
    the fit ROUNDS to (``np.rint``, half to even): a fit within half a pixel of
    a pixel centre is measured from that centre, so two fits 0.001 px apart on
    either side of a half-pixel boundary are measured from pixels one column
    apart and can fall either side of ``max_sat_dist_pix`` (a pixel edge-
    adjacent to a SATURATED pixel is at 1.0 and dropped, a diagonal one at
    1.414 and kept).  ``continuous_dist=True`` (``cataloging`` passes it for
    NIRCam under env ``NEARSAT_CONTINUOUS_DIST``) measures instead the Euclidean
    distance from the unrounded ``(x_fit, y_fit)`` to the nearest SATURATED
    pixel centre and drops at ``<= max_sat_dist_pix``; the seeded-companion
    test uses the same distance to the nearest still-lost pixel.  The two rules
    differ near the threshold: the continuous disc of radius 1.0 around a
    SATURATED pixel keeps a fit 1.0-1.5 px away along a pixel axis that the
    rounded rule drops, and drops a fit inside the disc on the diagonal
    (``0.6, 0.6`` from the centre) that the rounded rule keeps.  The log
    line of a pass states how many fits each rule would drop.

    Rationale: regular ``phot_basic``/``phot_iter`` fits placed on a
    saturated pixel are unreliable -- the central data value is "stuck"
    while the unsaturated wings drive the fit toward enormous fluxes,
    producing model-image holes of order -10 000 counts.  The dedicated
    ``satstar`` catalog handles those stars separately and lives in a
    different table, so this filter does not touch it.

    A no-op when ``dq`` is None or has no SATURATED pixels.

    Parameters
    ----------
    protect_xy, protect_radius_pix : array-like (N, 2), float
        Coadd-confirmed seed positions (extended-emission targets) exempt
        from the drop.
    handoff_xy, handoff_radius_pix : array-like (N, 2), float
        Frame-pixel positions of stars the satstar channel fitted and then
        REJECTED at its post-fit implied-peak gate (#925).  The gate hands
        such a star back to this channel, so a fit within
        ``handoff_radius_pix`` of one is exempt from the drop.  Only the
        star's own fitted position is exempt; a fit farther away (a spike or
        wing detection) is still vetoed.  ``None`` (the default) leaves the
        behaviour unchanged.
    companion_seed_xy, companion_seed_radius_pix : array-like (N, 2), float
        Frame-pixel seed positions (env ``SATPROX_SEEDED_COMPANION``).  A fit
        within ``companion_seed_radius_pix`` of one is exempt when it also
        passes ``_seeded_companion_mask`` against ``companion_restored_mask``.
        ``None`` (the default) leaves the behaviour unchanged.
    companion_restored_mask : 2-D bool array, optional
        SATURATED pixels the frame preparation gave back to the fit
        (``_handoff_restore_pixels``).  Only the SATURATED pixels NOT in it
        count as lost for the companion exemption; ``None`` counts every
        SATURATED pixel as lost, so nothing is exempt.
    continuous_dist : bool
        Measure the Euclidean distance from the unrounded fitted position to
        the nearest SATURATED pixel centre instead of reading the distance
        transform at the rounded pixel (see above).  ``False`` (the default)
        leaves the behaviour unchanged.
    """
    if dq is None:
        return 0
    sat_mask = (dq & dqflags.pixel['SATURATED']).astype(bool)
    n_sat = int(sat_mask.sum())
    if n_sat == 0:
        return 0
    # distance_transform_edt: distance to nearest True in the input mask.
    # We want distance to nearest saturated pixel, so feed ~sat_mask.
    # The continuous rule needs it only for the census of the log line.
    sat_dist_map = ndimage.distance_transform_edt(~sat_mask)
    sat_tree = _mask_pixel_tree(sat_mask) if continuous_dist else None
    use_companion = (companion_seed_xy is not None
                     and len(companion_seed_xy) > 0
                     and companion_seed_radius_pix > 0
                     and companion_restored_mask is not None)
    lost_dist_map = None
    lost_tree = None
    if use_companion:
        restored = np.asarray(companion_restored_mask, dtype=bool)
        if restored.shape != sat_mask.shape:
            raise ValueError(
                f"companion_restored_mask shape {restored.shape} != DQ shape "
                f"{sat_mask.shape}")
        lost = sat_mask & ~restored
        if lost.any():
            lost_dist_map = ndimage.distance_transform_edt(~lost)
            lost_tree = _mask_pixel_tree(lost)
        else:
            # every SATURATED pixel was restored: no lost pixel anywhere.
            # distance_transform_edt of an all-True array is not a distance
            # (it measures to a point outside the corner), so spell it out.
            lost_dist_map = np.full(sat_mask.shape, np.inf)

    res = phot_obj.results
    if res is None or len(res) == 0:
        return 0

    x = np.asarray(res['x_fit'], dtype=float)
    y = np.asarray(res['y_fit'], dtype=float)
    flux_arr = np.asarray(res['flux_fit'], dtype=float)
    ny, nx = sat_mask.shape
    ix = np.rint(x).astype(int)
    iy = np.rint(y).astype(int)
    in_frame = (np.isfinite(x) & np.isfinite(y)
                & (ix >= 0) & (ix < nx)
                & (iy >= 0) & (iy < ny))

    sat_dist = np.full(len(res), np.inf, dtype=float)
    if np.any(in_frame):
        sat_dist[in_frame] = sat_dist_map[iy[in_frame], ix[in_frame]]
    lost_dist = None
    if continuous_dist:
        rounded_drop = sat_dist <= float(max_sat_dist_pix)
        sat_dist = _continuous_sat_distance(x, y, in_frame, sat_tree)
        if use_companion:
            lost_dist = _continuous_sat_distance(x, y, in_frame, lost_tree)
        cont_drop = sat_dist <= float(max_sat_dist_pix)
        if rounded_drop.any() or cont_drop.any():
            print(f"Saturation-proximity filter ({label}): continuous distance "
                  f"<= {max_sat_dist_pix:.1f} px of a SATURATED pixel centre: "
                  f"{int(cont_drop.sum())} fits (rounded-pixel rule: "
                  f"{int(rounded_drop.sum())}; kept only by the continuous "
                  f"rule {int((rounded_drop & ~cont_drop).sum())}, dropped only "
                  f"by it {int((cont_drop & ~rounded_drop).sum())})", flush=True)

    drop = sat_dist <= float(max_sat_dist_pix)
    if drop.any() and protect_xy is not None and protect_radius_pix > 0:
        prot = _protect_mask(x, y, protect_xy, protect_radius_pix)
        n_prot = int(np.sum(drop & prot))
        if n_prot:
            drop = drop & ~prot
            print(f"Saturation-proximity filter ({label}): protected {n_prot} "
                  f"coadd-confirmed seeds from drop", flush=True)
    if drop.any() and handoff_xy is not None and handoff_radius_pix > 0:
        hand = _protect_mask(x, y, handoff_xy, handoff_radius_pix)
        n_hand = int(np.sum(drop & hand))
        if n_hand:
            drop = drop & ~hand
            print(f"Saturation-proximity filter ({label}): kept {n_hand} "
                  f"fit(s) at satstar implied-peak-gate rejects "
                  f"(r={handoff_radius_pix:.2f}px; the gate hands these "
                  f"stars to daophot)", flush=True)
    if drop.any() and use_companion:
        comp = _seeded_companion_mask(
            res, x, y, ix, iy, in_frame, seed_xy=companion_seed_xy,
            seed_radius_pix=companion_seed_radius_pix,
            lost_dist_map=lost_dist_map, max_sat_dist_pix=max_sat_dist_pix,
            lost_dist=lost_dist)
        n_comp = int(np.sum(drop & comp))
        if n_comp:
            drop = drop & ~comp
            print(f"Saturation-proximity filter ({label}): kept {n_comp} "
                  f"seeded companion fit(s) > {max_sat_dist_pix:.1f}px from "
                  f"every SATURATED pixel not restored to the fit", flush=True)
    n_drop = int(np.sum(drop))
    if n_drop == 0:
        return 0

    print(f"Saturation-proximity filter ({label}): dropping {n_drop} fits "
          f"within {max_sat_dist_pix:.1f} pix of a SATURATED-DQ pixel"
          f"{' (continuous distance)' if continuous_dist else ''} "
          f"({len(res)} -> {len(res) - n_drop}); "
          f"sat_pixels_in_frame={n_sat}", flush=True)

    # Log a sample of dropped rows for forensics.
    drop_idx = np.where(drop)[0]
    log_idx = drop_idx[np.argsort(sat_dist[drop_idx])][:max_log_rows]
    if len(log_idx) > 0:
        id_col = res['id'] if 'id' in res.colnames else np.arange(len(res))
        print(f"  dropped fits ({label}, up to {max_log_rows} closest to sat):", flush=True)
        print(f"    {'id':>6} {'x_fit':>9} {'y_fit':>9} {'flux_fit':>12} {'sat_dist':>9}",
              flush=True)
        for i in log_idx:
            sid = id_col[i]
            print(f"    {int(sid):>6d} {x[i]:>9.2f} {y[i]:>9.2f} "
                  f"{flux_arr[i]:>12.2f} {sat_dist[i]:>9.2f}", flush=True)
        if len(drop_idx) > len(log_idx):
            print(f"    ... ({len(drop_idx) - len(log_idx)} more not shown)",
                  flush=True)

    keep = ~drop
    phot_obj.results = phot_obj.results[keep]
    inner_phot = getattr(phot_obj, '_psfphot', None)
    if (inner_phot is not None
            and inner_phot.init_params is not None
            and len(inner_phot.init_params) == len(keep)):
        inner_phot.init_params = inner_phot.init_params[keep]
    if (hasattr(phot_obj, 'init_params')
            and phot_obj.init_params is not None
            and len(phot_obj.init_params) == len(keep)):
        phot_obj.init_params = phot_obj.init_params[keep]

    # IterativePSFPhotometry rebuilds its _model_image_params from the
    # per-iteration deepcopied snapshots in ``fit_results``, not from
    # ``self.results`` -- so updating ``self.results`` alone leaves the
    # rendered model image unchanged.  Filter each per-iteration snapshot
    # by the same sat-distance rule so make_model_image() agrees with
    # the saved catalog.
    fit_results = getattr(phot_obj, 'fit_results', None)
    if fit_results:
        for fr in fit_results:
            sub = getattr(fr, 'results', None)
            if sub is None or len(sub) == 0:
                continue
            sx = np.asarray(sub['x_fit'], dtype=float)
            sy = np.asarray(sub['y_fit'], dtype=float)
            s_ix = np.rint(sx).astype(int)
            s_iy = np.rint(sy).astype(int)
            s_in = (np.isfinite(sx) & np.isfinite(sy)
                    & (s_ix >= 0) & (s_ix < nx)
                    & (s_iy >= 0) & (s_iy < ny))
            s_dist = np.full(len(sub), np.inf, dtype=float)
            if continuous_dist:
                s_dist = _continuous_sat_distance(sx, sy, s_in, sat_tree)
            elif np.any(s_in):
                s_dist[s_in] = sat_dist_map[s_iy[s_in], s_ix[s_in]]
            sub_drop = s_dist <= float(max_sat_dist_pix)
            if sub_drop.any() and protect_xy is not None and protect_radius_pix > 0:
                # Apply the SAME protect exemption as the top-level drop above:
                # a protected star kept in ``phot_obj.results`` must also stay
                # in the per-iteration snapshots, otherwise make_model_image()
                # omits it (model loses the star, residual keeps it).
                sub_drop &= ~_protect_mask(sx, sy, protect_xy, protect_radius_pix)
            if sub_drop.any() and handoff_xy is not None and handoff_radius_pix > 0:
                sub_drop &= ~_protect_mask(sx, sy, handoff_xy, handoff_radius_pix)
            if sub_drop.any() and use_companion:
                sub_drop &= ~_seeded_companion_mask(
                    sub, sx, sy, s_ix, s_iy, s_in, seed_xy=companion_seed_xy,
                    seed_radius_pix=companion_seed_radius_pix,
                    lost_dist_map=lost_dist_map,
                    max_sat_dist_pix=max_sat_dist_pix,
                    lost_dist=(_continuous_sat_distance(sx, sy, s_in, lost_tree)
                               if continuous_dist else None))
            sub_keep = ~sub_drop
            if sub_drop.any():
                fr.results = sub[sub_keep]
                if (fr.init_params is not None
                        and len(fr.init_params) == len(sub_keep)):
                    fr.init_params = fr.init_params[sub_keep]
                fr.__dict__.pop('_model_image_params', None)

    phot_obj.__dict__.pop('_model_image_params', None)
    return n_drop


def _filter_satstar_artifacts(phot_obj, satstar_model, err, *,
                              sig_K, ratio_cut, label, max_log_rows=50,
                              protect_xy=None, protect_radius_pix=0.0):
    """Drop fits sitting inside significant satstar PSF wings whose own
    model contribution is < ``ratio_cut`` x ``satstar_model`` at that pixel.

    Gate: only fits where ``satstar_model[y,x] > sig_K * median(err)`` are
    candidates.  Within the gate, fits with ``dao_model[y,x] / satstar_model[y,x]
    < ratio_cut`` are dropped as PSF-wing artifacts.  The dao_model is
    rendered from ``phot_obj`` itself; we then re-render after filtering
    via the standard ``_model_image_params`` cache invalidation.

    Rationale: bright-star PSF wings carry enough flux that DAOStarFinder
    triggers along them and PSFPhotometry then fits "stars" whose total
    contribution at the detection pixel is smaller than the satstar wing
    already modeled there.  Those fits double-count satstar flux.
    """
    if satstar_model is None or ratio_cut <= 0:
        return 0
    res = phot_obj.results
    if res is None or len(res) == 0:
        return 0
    err_finite = err[np.isfinite(err) & (err > 0)]
    if err_finite.size == 0:
        return 0
    err_med = float(np.median(err_finite))
    thresh = sig_K * err_med

    modsky = _make_model_image(phot_obj, satstar_model.shape,
                               psf_shape=(21, 21), include_local_bkg=False)

    x = np.asarray(res['x_fit'], dtype=float)
    y = np.asarray(res['y_fit'], dtype=float)
    flux_arr = np.asarray(res['flux_fit'], dtype=float)
    ny, nx = satstar_model.shape
    ix = np.rint(x).astype(int)
    iy = np.rint(y).astype(int)
    in_frame = (np.isfinite(x) & np.isfinite(y)
                & (ix >= 0) & (ix < nx)
                & (iy >= 0) & (iy < ny))
    sat_val = np.zeros(len(res), dtype=float)
    dao_val = np.zeros(len(res), dtype=float)
    if np.any(in_frame):
        sat_val[in_frame] = satstar_model[iy[in_frame], ix[in_frame]]
        dao_val[in_frame] = modsky[iy[in_frame], ix[in_frame]]
    in_gate = np.isfinite(sat_val) & (sat_val > thresh)
    safe_sat = np.where(sat_val > 0, sat_val, np.nan)
    ratio = np.where(in_gate, dao_val / safe_sat, np.inf)
    drop = in_gate & np.isfinite(ratio) & (ratio < ratio_cut)
    if drop.any() and protect_xy is not None and protect_radius_pix > 0:
        prot = _protect_mask(x, y, protect_xy, protect_radius_pix)
        n_prot = int(np.sum(drop & prot))
        if n_prot:
            drop = drop & ~prot
            print(f"Satstar-artifact filter ({label}): protected {n_prot} "
                  f"coadd-confirmed seeds from drop", flush=True)
    n_drop = int(np.sum(drop))
    if n_drop == 0:
        print(f"Satstar-artifact filter ({label}): no drops "
              f"(sig_K={sig_K}, ratio_cut={ratio_cut}, "
              f"in_gate={int(in_gate.sum())}, err_med={err_med:.3g})",
              flush=True)
        return 0

    print(f"Satstar-artifact filter ({label}): dropping {n_drop} fits "
          f"with dao_model < {ratio_cut:.2f}*sat_model on sat>{sig_K:.1f}*err_med "
          f"(err_med={err_med:.3g}); {len(res)} -> {len(res) - n_drop}",
          flush=True)

    drop_idx = np.where(drop)[0]
    log_idx = drop_idx[np.argsort(ratio[drop_idx])][:max_log_rows]
    if len(log_idx) > 0:
        id_col = res['id'] if 'id' in res.colnames else np.arange(len(res))
        print(f"  dropped fits ({label}, up to {max_log_rows} smallest ratio):",
              flush=True)
        print(f"    {'id':>6} {'x_fit':>9} {'y_fit':>9} {'flux_fit':>12} "
              f"{'sat_val':>9} {'dao_val':>9} {'ratio':>7}", flush=True)
        for i in log_idx:
            sid = id_col[i]
            print(f"    {int(sid):>6d} {x[i]:>9.2f} {y[i]:>9.2f} "
                  f"{flux_arr[i]:>12.2f} {sat_val[i]:>9.2f} {dao_val[i]:>9.2f} "
                  f"{ratio[i]:>7.3f}", flush=True)
        if len(drop_idx) > len(log_idx):
            print(f"    ... ({len(drop_idx) - len(log_idx)} more not shown)",
                  flush=True)

    keep = ~drop
    phot_obj.results = phot_obj.results[keep]
    inner_phot = getattr(phot_obj, '_psfphot', None)
    if (inner_phot is not None
            and inner_phot.init_params is not None
            and len(inner_phot.init_params) == len(keep)):
        inner_phot.init_params = inner_phot.init_params[keep]
    if (hasattr(phot_obj, 'init_params')
            and phot_obj.init_params is not None
            and len(phot_obj.init_params) == len(keep)):
        phot_obj.init_params = phot_obj.init_params[keep]

    fit_results = getattr(phot_obj, 'fit_results', None)
    if fit_results:
        for fr in fit_results:
            sub = getattr(fr, 'results', None)
            if sub is None or len(sub) == 0:
                continue
            sx = np.asarray(sub['x_fit'], dtype=float)
            sy = np.asarray(sub['y_fit'], dtype=float)
            s_ix = np.rint(sx).astype(int)
            s_iy = np.rint(sy).astype(int)
            s_in = (np.isfinite(sx) & np.isfinite(sy)
                    & (s_ix >= 0) & (s_ix < nx)
                    & (s_iy >= 0) & (s_iy < ny))
            s_sat = np.zeros(len(sub), dtype=float)
            s_dao = np.zeros(len(sub), dtype=float)
            if np.any(s_in):
                s_sat[s_in] = satstar_model[s_iy[s_in], s_ix[s_in]]
                s_dao[s_in] = modsky[s_iy[s_in], s_ix[s_in]]
            s_in_gate = s_sat > thresh
            s_safe = np.where(s_sat > 0, s_sat, np.nan)
            s_ratio = np.where(s_in_gate, s_dao / s_safe, np.inf)
            sub_drop = s_in_gate & np.isfinite(s_ratio) & (s_ratio < ratio_cut)
            if sub_drop.any() and protect_xy is not None and protect_radius_pix > 0:
                # Apply the SAME protect exemption as the top-level drop above:
                # a protected star kept in ``phot_obj.results`` must also stay
                # in the per-iteration snapshots, otherwise make_model_image()
                # omits it (model loses the star, residual keeps it).
                sub_drop &= ~_protect_mask(sx, sy, protect_xy, protect_radius_pix)
            if sub_drop.any():
                sub_keep = ~sub_drop
                fr.results = sub[sub_keep]
                if (fr.init_params is not None
                        and len(fr.init_params) == len(sub_keep)):
                    fr.init_params = fr.init_params[sub_keep]
                fr.__dict__.pop('_model_image_params', None)

    phot_obj.__dict__.pop('_model_image_params', None)
    return n_drop


# _dedup_close_sources is imported from photometry/psf_fitting.py.


class SeededFinder:
    def __init__(self, seed_table, ww=None, preferred_skycoord_col=None):
        self.seed_table = _as_table(seed_table)
        self.ww = ww
        self.preferred_skycoord_col = preferred_skycoord_col

    def __call__(self, data, mask=None):
        # Empty seed (0 rows): a genuinely source-poor frame -- common at long
        # MIRI wavelengths (e.g. w51 F2100W at 21um is almost all extended
        # emission, so a single dither can detect zero point sources).
        # _resolve_seed_skycoords early-returns an empty table WITHOUT a
        # 'skycoord' column for nsrc==0, so indexing seeds['skycoord'] below
        # would KeyError and abort the whole filter on one empty frame.  Return
        # an empty result carrying the columns downstream expects instead.
        if len(self.seed_table) == 0:
            empty = Table(self.seed_table, copy=True)
            for _c in ('flux', 'xcentroid', 'ycentroid', 'x_init', 'y_init',
                       'flux_init'):
                if _c not in empty.colnames:
                    empty[_c] = np.zeros(0, dtype=float)
            return empty
        seeds = _resolve_seed_skycoords(
            Table(self.seed_table, copy=True),
            ww=self.ww,
            preferred_skycoord_col=self.preferred_skycoord_col,
        )
        if self.ww is None:
            xvals, yvals = _best_available_xy(seeds)
        else:
            # ``_resolve_seed_skycoords`` now guarantees ``seeds['skycoord']``
            # is a vectorised SkyCoord-mixin column, so we can hand it
            # directly to ``ww.world_to_pixel`` without rebuilding a fresh
            # SkyCoord from per-row floats.  This removes the previous
            # ra/dec round-trip which dominated SeededFinder runtime
            # (~487 s on 2.5M rows; new direct path is sub-second).  NaN
            # ra/dec values pass straight through gwcs as NaN x/y and are
            # caught by the finite filter below.
            sc_col = seeds['skycoord']
            xx, yy = self.ww.world_to_pixel(sc_col)
            xvals = np.asarray(xx, dtype=float)
            yvals = np.asarray(yy, dtype=float)

        # Drop seeds whose sky->pixel projection produced NaN (typically
        # rows whose sky column was masked and got resolved to the
        # (0,0) fill before _resolve_seed_skycoords was fixed
        # 2026-06-02).  Log explicitly so silent losses surface in the
        # task log instead of being invisible.
        finite = np.isfinite(xvals) & np.isfinite(yvals)
        n_finite_drop = int(np.sum(~finite))
        if n_finite_drop > 0:
            print(f"SeededFinder dropping {n_finite_drop} sources with "
                  f"non-finite sky->pixel position (input={len(seeds)}); "
                  f"check seed catalog for masked / (0,0) sky entries",
                  flush=True)
        seeds = seeds[finite]
        xvals = xvals[finite]
        yvals = yvals[finite]

        ny, nx = data.shape
        in_field = (xvals >= 0) & (yvals >= 0) & (xvals < nx) & (yvals < ny)
        if np.any(~in_field):
            print(f"SeededFinder dropping {np.sum(~in_field)} out-of-field sources (nx={nx}, ny={ny})", flush=True)
        seeds = seeds[in_field]
        xvals = xvals[in_field]
        yvals = yvals[in_field]

        if 'flux' not in seeds.colnames:
            if 'flux_fit' in seeds.colnames:
                seeds['flux'] = np.asarray(seeds['flux_fit'], dtype=float)
            else:
                seeds['flux'] = np.ones(len(seeds), dtype=float)
        seeds['xcentroid'] = np.asarray(xvals, dtype=float)
        seeds['ycentroid'] = np.asarray(yvals, dtype=float)
        seeds['x_init'] = np.asarray(xvals, dtype=float)
        seeds['y_init'] = np.asarray(yvals, dtype=float)
        seeds['flux_init'] = np.asarray(seeds['flux'], dtype=float)
        return seeds


def build_hybrid_saturated_artifact_mask(shape, satstar_table, core_radius_pix=12, halo_radius_pix=28,
                                         flux_scale_pix=1.0):
    mask = np.zeros(shape, dtype=bool)
    if satstar_table is None:
        return mask

    satstar_table = _as_table(satstar_table)
    if len(satstar_table) == 0:
        return mask

    xvals, yvals = _get_source_xy(satstar_table)
    if 'flux_fit' in satstar_table.colnames:
        fluxvals = np.asarray(satstar_table['flux_fit'], dtype=float)
    else:
        fluxvals = np.ones(len(satstar_table), dtype=float)

    yy, xx = np.indices(shape)
    for xval, yval, fluxval in zip(xvals, yvals, fluxvals):
        if not (np.isfinite(xval) and np.isfinite(yval)):
            continue
        # flux_term >= 0 (log10 of a value clipped to >= 1), so the old
        # ``max(core_radius_pix, core_radius_pix + flux_term)`` always resolved
        # to the second term, and the separate core-disk OR was a no-op (the
        # core disk is a subset of the halo disk).  Behavior identical.
        flux_term = flux_scale_pix * np.log10(max(float(fluxval), 1.0))
        core_radius = float(core_radius_pix) + flux_term
        halo_radius = max(core_radius + 2.0, halo_radius_pix + flux_term)
        distance2 = (xx - xval) ** 2 + (yy - yval) ** 2
        mask |= distance2 <= halo_radius ** 2

    return mask


def postprocess_residual_image(data, fwhm_pix, negative_threshold=0.0, satstar_table=None,
                               core_radius_pix=12, halo_radius_pix=28, flux_scale_pix=1.0):
    processed = np.array(data, dtype=float, copy=True)
    kernel = Gaussian2DKernel(x_stddev=fwhm_pix / 2.355)

    if negative_threshold is not None:
        negative_mask = processed < negative_threshold
        if np.any(negative_mask):
            processed[negative_mask] = np.nan

    if satstar_table is not None:
        saturated_mask = build_hybrid_saturated_artifact_mask(
            processed.shape,
            satstar_table,
            core_radius_pix=core_radius_pix,
            halo_radius_pix=halo_radius_pix,
            flux_scale_pix=flux_scale_pix,
        )
        if np.any(saturated_mask):
            processed[saturated_mask] = np.nan

    if np.any(np.isnan(processed)):
        processed = interpolate_replace_nans(processed, kernel, convolve=convolve_fft,
                                             allow_huge=True)

    return processed


def compute_local_noise_map(data, smooth_sigma_pix=3.0):
    """
    Build a local noise map from an image using the sequence:
    1) Gaussian smooth
    2) high-pass residual = original - smooth
    3) local variance from smoothed residual**2
    4) local noise = sqrt(local variance)
    """
    image = np.asarray(np.nan_to_num(data), dtype=float)
    smoothed = ndimage.gaussian_filter(image, sigma=float(smooth_sigma_pix))
    residual = image - smoothed
    local_var = ndimage.gaussian_filter(residual ** 2, sigma=float(smooth_sigma_pix))
    local_var = np.where(local_var < 0, 0, local_var)
    noise_map = np.sqrt(local_var)
    return noise_map


def _sample_map_at_positions(image_map, xvals, yvals):
    xpix = np.rint(np.asarray(xvals, dtype=float)).astype(int)
    ypix = np.rint(np.asarray(yvals, dtype=float)).astype(int)

    sampled = np.full(len(xpix), np.nan, dtype=float)
    valid = ((xpix >= 0) & (ypix >= 0) &
             (ypix < image_map.shape[0]) & (xpix < image_map.shape[1]))
    sampled[valid] = image_map[ypix[valid], xpix[valid]]
    return sampled


def annotate_and_filter_by_local_snr(detection_table, noise_map, snr_threshold=5.0):
    tbl = _as_table(detection_table)
    if len(tbl) == 0:
        if 'local_noise' not in tbl.colnames:
            tbl['local_noise'] = np.array([], dtype=float)
        if 'local_snr' not in tbl.colnames:
            tbl['local_snr'] = np.array([], dtype=float)
        return tbl, {'input_count': 0, 'kept_count': 0, 'dropped_count': 0}

    xvals, yvals = _best_available_xy(tbl)
    local_noise = _sample_map_at_positions(noise_map, xvals, yvals)

    if 'peak' in tbl.colnames:
        signal = np.asarray(tbl['peak'], dtype=float)
    elif 'flux' in tbl.colnames:
        signal = np.asarray(tbl['flux'], dtype=float)
    elif 'flux_fit' in tbl.colnames:
        signal = np.asarray(tbl['flux_fit'], dtype=float)
    elif 'flux_init' in tbl.colnames:
        signal = np.asarray(tbl['flux_init'], dtype=float)
    else:
        signal = np.full(len(tbl), np.nan, dtype=float)

    with np.errstate(divide='ignore', invalid='ignore'):
        local_snr = np.abs(signal) / local_noise

    tbl['local_noise'] = np.asarray(local_noise, dtype=float)
    tbl['local_snr'] = np.asarray(local_snr, dtype=float)

    keep = (np.isfinite(local_snr) & np.isfinite(local_noise) &
            (local_noise > 0) & (local_snr >= float(snr_threshold)))
    filtered = tbl[keep]
    stats = {
        'input_count': int(len(tbl)),
        'kept_count': int(np.sum(keep)),
        'dropped_count': int(len(tbl) - np.sum(keep)),
    }
    return filtered, stats


def _satstar_psf_signature(filename, environ=None):
    """``EPSFSHA`` a satstar catalog of ``filename`` carries under the current
    ``PSF_EPSF_CORE_DIR`` (``expected_psf_signature`` for the frame's detector
    and filter); ``''`` for STPSF and for a non-NIRCam frame.  The frame header
    is read only when the variable is set."""
    env = os.environ if environ is None else environ
    if not env.get(EPSF_CORE_DIR_ENV, ''):
        return ''
    header = fits.getheader(filename, 0)
    if str(header.get('INSTRUME', '')).upper() != 'NIRCAM':
        return ''
    return expected_psf_signature(
        filtername_from_header(header), header['DETECTOR'], environ=env)


@satstar_optin_scoped
def load_or_make_satstar_catalog(filename, path_prefix, use_merged_psf_for_merged=False, overwrite=False,
                                 outside_star_pixels=None, outside_star_fit_box=512,
                                 forced_grid_search_radius=5,
                                 flux_overrides=None,
                                 flux_drops=None,
                                 oversub_clamp_percentile=10.0,
                                 file_suffix='',
                                 seed_gate_image=None, seed_gate_wcs=None,
                                 deblend_with_zeroframe=False,
                                 partner_sky=None,
                                 sibling_sky=None,
                                 recovery_signature=None,
                                 adopt_existing=False):
    """
    ``file_suffix`` is inserted into the satstar output filenames before
    the ``_satstar_catalog`` / ``_satstar_model`` / ``_satstar_residual``
    tag, so that concurrent runs which differ by post-processing options
    (e.g. ``--bgsub`` and ``--iteration-label=iter2`` vs their non-bgsub
    counterparts) write to distinct files and do not race on the shared
    name when astropy's ``writeto(overwrite=True)`` tries to remove an
    existing file.

    ``adopt_existing`` is for a caller that consumes another phase's products
    rather than fitting its own: the m8 forced fill subtracts the m7 satstar
    model together with the m7 star-only model, and the latter was fitted
    against the former.  An existing catalog under ``file_suffix`` is then
    used whatever ePSF core it was fitted with (``EPSFSHA``), and
    ``overwrite`` / ``flux_overrides`` / ``flux_drops`` do not force a refit
    (the products already carry the overrides of the phase that wrote them).
    A refit under the current core would subtract a satstar model the earlier
    phase never saw (#1284, #1379).  The recovery and fit-switch checks still
    apply.
    """
    if adopt_existing:
        overwrite = False
    elif flux_overrides or flux_drops:
        # When flux_overrides are supplied (cross-frame out-of-field
        # reconciliation), force a refit: the cached catalog predates the
        # override and must be redone.
        overwrite = True
    # Prefer the *_extended_satstar_catalog.fits produced by
    # ``force_union_satstar.py`` when present: it contains the original
    # per-frame DQ-based satstar fits PLUS forced fits at positions that
    # are saturated in OTHER frames of the same filter (so the same set
    # of saturated stars is consistently fit across the whole filter).
    # See project_force_union_satstar.md for the design rationale.

    # The environment switches that change the fit (ZEROFRAME R-curve guard,
    # keep-finite, observed peak from the crf, local-qfit gate; issue #972)
    # are keyed the same way, under their own stamp.  '' means "fits as the
    # code did before those switches", which is also how an unstamped catalog
    # reads -- so a frame the switches cannot change keeps its cache.
    fit_switch_signature = (
        satstar_fit_switch_signature(
            filename, deblend_with_zeroframe=deblend_with_zeroframe)
        if recovery_signature is not None else None)

    # The ePSF core the satstar fit uses (PSF_EPSF_CORE_DIR, #1208): '' for an
    # STPSF run, which is also how an unstamped catalog reads, so STPSF caches
    # stay valid.  Read from the frame header only when a core directory is
    # set.
    psf_signature = _satstar_psf_signature(filename)

    def _cache_ok(tbl):
        # The PSF check comes first: the legacy ``recovery_signature is None``
        # path below accepts every catalog, and must not accept one fitted with
        # a different PSF.  A consumer of the products (``adopt_existing``)
        # takes them with the PSF they were fitted with.
        if (not adopt_existing
                and str(tbl.meta.get('EPSFSHA', '')) != psf_signature):
            return False
        # A cached satstar catalog is valid only if it was built with the SAME
        # saturated-core recovery config as this run.  --satstar-*-recover change
        # the FIT (they de-saturate the core before the wing fit), so reusing a
        # catalog built under a different config would silently ship the wrong
        # (e.g. pre-recovery) photometry.  A legacy cache with no SATRECOV stamp
        # was built by the pre-signature (no-recovery) pipeline, so it reads as
        # "off" -- a non-recovery re-run keeps it (no needless rebuild); only a
        # recovery run (or a different recovery config) rebuilds.
        if recovery_signature is None:
            return True
        cached_sig = str(tbl.meta.get('SATRECOV', '')) or "off"
        if cached_sig != str(recovery_signature):
            return False
        return str(tbl.meta.get('SATFITSW', '')) == fit_switch_signature

    def _config_mismatch(tbl):
        return (f"recovery config {tbl.meta.get('SATRECOV', '')!r} != "
                f"{recovery_signature!r} or fit switches "
                f"{str(tbl.meta.get('SATFITSW', ''))!r} != "
                f"{fit_switch_signature!r} or PSF core "
                f"{str(tbl.meta.get('EPSFSHA', ''))!r} != {psf_signature!r}")

    def _on_current_frame(tbl, cache_name):
        """Re-project a cache HIT onto the frame's current GWCS.

        The cache is keyed on the recovery/deblend config only, so it survives
        an offsets-table correction and a frame regeneration -- after which its
        stored ``skycoord_fit`` no longer matches its own pixel centroid.  The
        FIT is still valid, so re-project rather than refit (issue #193).

        The cache key carries no code version either, so a catalog written
        before #949 is also brought to the detector-frame column vintage
        here (idempotent; a current catalog passes through)."""
        cached_psf = str(tbl.meta.get('EPSFSHA', ''))
        if adopt_existing and cached_psf != psf_signature:
            print(f"Adopting satstar catalog {os.path.basename(cache_name)} as "
                  f"fitted (PSF core {cached_psf[:12]!r}; this run's core "
                  f"{psf_signature[:12]!r}): its model is the one the phase "
                  f"that wrote it subtracted", flush=True)
        tbl = finalize_satstar_columns(tbl)
        tbl, shift = refresh_satstar_skycoords(tbl, frame_path=filename,
                                               catalog_path=cache_name)
        if np.isfinite(shift[0]) and np.hypot(*shift) > 5.0:
            print(f"Cached satstar catalog {os.path.basename(cache_name)} "
                  f"predates the frame's current WCS; re-projected its "
                  f"{len(tbl)} sources by {shift[0]:+.1f}/{shift[1]:+.1f} mas",
                  flush=True)
        # After the re-projection, so the anchor is on the current frame (#951).
        log_satstar_position_qa(tbl, frame_path=filename,
                                label=os.path.basename(cache_name))
        return tbl

    rejected = []
    extended_filename = filename.replace(
        '.fits', f'{file_suffix}_extended_satstar_catalog.fits')
    if os.path.exists(extended_filename) and not overwrite:
        _c = Table.read(extended_filename)
        if _cache_ok(_c):
            return _on_current_frame(_c, extended_filename)
        print(f"Rebuilding satstar catalog: {os.path.basename(extended_filename)} "
              f"{_config_mismatch(_c)}", flush=True)
        rejected.append(os.path.basename(extended_filename))
        overwrite = True
    satstar_filename = filename.replace('.fits', f'{file_suffix}_satstar_catalog.fits')
    if os.path.exists(satstar_filename) and not overwrite:
        _c = Table.read(satstar_filename)
        if _cache_ok(_c):
            return _on_current_frame(_c, satstar_filename)
        print(f"Rebuilding satstar catalog: {os.path.basename(satstar_filename)} "
              f"{_config_mismatch(_c)}", flush=True)
        rejected.append(os.path.basename(satstar_filename))
        overwrite = True

    # No catalog under THIS phase's suffix.  Another phase may nonetheless have
    # fitted this frame from byte-identical inputs -- the fit reads the original
    # _crf SCI array, which no phase writes, so m3..m7 recompute m12's answer to
    # 0.000e+00.  Adopt those products rather than refit (opt-in, default OFF;
    # see photometry/satstar_cache.py).
    if adopt_existing and rejected:
        print(f"WARNING: cannot adopt {', '.join(rejected)}: its recovery config "
              f"or fit switches differ from this run's (see above).  Refitting "
              f"writes over the satstar products of the phase that wrote it "
              f"(#1379)", flush=True)
    elif adopt_existing:
        print(f"No adoptable satstar catalog under "
              f"{file_suffix or '(no suffix)'} for {os.path.basename(filename)}; "
              f"fitting one", flush=True)
    _content_key = None
    if _satstar_cache.cross_phase_cache_enabled():
        _content_key = _satstar_cache.satstar_content_key(
            filename, path_prefix=path_prefix,
            use_merged_psf_for_merged=use_merged_psf_for_merged,
            recovery_signature=recovery_signature, partner_sky=partner_sky,
            sibling_sky=sibling_sky,
            outside_star_pixels=outside_star_pixels,
            outside_star_fit_box=outside_star_fit_box,
            forced_grid_search_radius=forced_grid_search_radius,
            flux_overrides=flux_overrides, flux_drops=flux_drops,
            oversub_clamp_percentile=oversub_clamp_percentile,
            seed_gate_image=seed_gate_image,
            deblend_with_zeroframe=deblend_with_zeroframe,
            fit_switch_signature=fit_switch_signature)
        _donor = (None if overwrite else
                  _satstar_cache.find_reusable_satstar_catalog(
                      filename, file_suffix, _content_key))
        if _donor is not None:
            _written = _satstar_cache.adopt_satstar_products(
                _donor, filename, file_suffix)
            print(f"Reusing satstar fit {os.path.basename(_donor)} for "
                  f"{file_suffix or '(no suffix)'}: same content key "
                  f"{_content_key[:12]}; copied {len(_written)} product(s) "
                  f"instead of refitting", flush=True)
            _c = Table.read(_written[0])
            return _on_current_frame(_c, _written[0])

    remove_saturated_stars(filename, overwrite=overwrite, path_prefix=path_prefix,
                           recovery_signature=recovery_signature,
                           fit_switch_signature=fit_switch_signature,
                           use_merged_psf_for_merged=use_merged_psf_for_merged,
                           outside_star_pixels=outside_star_pixels,
                           outside_star_fit_box=outside_star_fit_box,
                           forced_grid_search_radius=forced_grid_search_radius,
                           flux_overrides=flux_overrides,
                           flux_drops=flux_drops,
                           oversub_clamp_percentile=oversub_clamp_percentile,
                           file_suffix=file_suffix,
                           seed_gate_image=seed_gate_image,
                           seed_gate_wcs=seed_gate_wcs,
                           deblend_with_zeroframe=deblend_with_zeroframe,
                           partner_sky=partner_sky,
                           sibling_sky=sibling_sky)
    for _fresh in (extended_filename, satstar_filename):
        if os.path.exists(_fresh) and _content_key is not None:
            # Stamp what this fit was run from, so a later phase can tell
            # whether its own inputs match without rerunning the fitter.
            _satstar_cache.stamp_content_key(_fresh, _content_key)
    if os.path.exists(satstar_filename):
        tbl = Table.read(satstar_filename)
        log_satstar_position_qa(tbl, frame_path=filename,
                                label=os.path.basename(satstar_filename))
        return tbl
    return None


def load_outside_fov_satstar_pixels(basepath, ww, data_shape=None,
                                    max_offset_arcsec=40.0):
    """Return outside-FOV satstar seed pixel positions, filtered by proximity.

    Diffraction spikes extend ~40" along the linear image axes and ~30"
    diagonally.  Stars whose nearest image pixel is more than
    ``max_offset_arcsec`` away contribute no measurable signal — drop them
    so the satstar fitter doesn't waste time on unfittable forced sources
    (which return NaN flux and stall the pipeline).

    Source-file precedence (highest first): the Spitzer/external-catalog
    prior ``saturated_stars_outside_fov_spitzer.reg`` (a prior, so the
    forced-fit grid search still refines its positions on the diffraction
    spikes), then the hand-verified ``saturated_stars_outside_fov_locked.reg``
    (used as-is, no position search), then the original coarse
    ``saturated_stars_outside_fov.reg``.  Returned tuple's ``locked`` flag is
    True only when the locked file was used; callers should set
    ``forced_grid_search_radius=0`` in that case.

    Returns
    -------
    pixels : list[tuple[float,float]]
    locked : bool
        True when positions come from ``_locked.reg``; False when from
        the original ``_outside_fov.reg``.

    Parameters
    ----------
    data_shape : tuple (ny, nx), optional
        Image shape used to compute the proximity cut.  If omitted we try
        ``ww.array_shape``; if that's also None, no proximity filter is
        applied.
    """
    # Precedence: a Spitzer/external-catalog PRIOR (refined further on the
    # diffraction spikes by the forced-fit grid search) > a fully LOCKED
    # hand-verified file (no position search) > the original coarse seeds.
    spitzer_fn = f'{basepath}/regions_/saturated_stars_outside_fov_spitzer.reg'
    locked_fn = f'{basepath}/regions_/saturated_stars_outside_fov_locked.reg'
    if os.path.exists(spitzer_fn):
        regfn = spitzer_fn
        # NOT locked: the Spitzer position is only ~50 mas; the forced-fit grid
        # search refines it onto the in-frame diffraction spikes (whose high PSF
        # value constrains the amplitude that the faint outer wings cannot).
        locked = False
        print(f"Using SPITZER-refined outside-FOV seed PRIOR: {regfn} "
              f"(grid-search refines on diffraction spikes)", flush=True)
    elif os.path.exists(locked_fn):
        regfn = locked_fn
        locked = True
        print(f"Using LOCKED outside-FOV seeds: {regfn}", flush=True)
    else:
        regfn = f'{basepath}/regions_/saturated_stars_outside_fov.reg'
        locked = False
    if not os.path.exists(regfn):
        return [], False

    reglist = regions.Regions.read(regfn)
    outside_pixels = []
    raw_pixels = []
    for reg in reglist:
        preg = reg
        if hasattr(reg, 'to_pixel'):
            preg = reg.to_pixel(ww)

        center = getattr(preg, 'center', None)
        if center is None:
            continue

        xval = float(center.x)
        yval = float(center.y)
        if np.isfinite(xval) and np.isfinite(yval):
            raw_pixels.append((xval, yval))

    # Determine image shape for the proximity cut
    if data_shape is None:
        data_shape = getattr(ww, 'array_shape', None)
    if data_shape is None or max_offset_arcsec is None:
        outside_pixels = raw_pixels
    else:
        ny, nx = int(data_shape[0]), int(data_shape[1])
        # Pixel scale in arcsec/pixel.  Use ww.proj_plane_pixel_scales as the
        # one-true source; if it isn't available, fail loudly — silently
        # picking a hard-coded number would produce wrong proximity cuts.
        scales = ww.proj_plane_pixel_scales()
        pix_arcsec = float(scales[0].to('arcsec').value)
        max_offset_pix = max_offset_arcsec / pix_arcsec
        for xv, yv in raw_pixels:
            dx = max(0.0, xv - (nx - 1)) if xv > nx - 1 else (0.0 if xv >= 0 else -xv)
            dy = max(0.0, yv - (ny - 1)) if yv > ny - 1 else (0.0 if yv >= 0 else -yv)
            dist_pix = (dx * dx + dy * dy) ** 0.5
            dist_arcsec = dist_pix * pix_arcsec
            if dist_arcsec <= max_offset_arcsec:
                outside_pixels.append((xv, yv))
                print(f"  outside-FOV seed at ({xv:.0f},{yv:.0f}) kept "
                      f"(dist={dist_arcsec:.1f}\" <= {max_offset_arcsec}\")",
                      flush=True)
            else:
                print(f"  outside-FOV seed at ({xv:.0f},{yv:.0f}) DROPPED "
                      f"(dist={dist_arcsec:.1f}\" > {max_offset_arcsec}\")",
                      flush=True)

    print(f"Loaded {len(outside_pixels)} outside-FOV saturated-star seeds "
          f"from {regfn} (of {len(raw_pixels)} in file)", flush=True)
    return outside_pixels, locked


def save_photutils_results(result, ww, filename,
                           im1, detector,
                           basepath, filtername, module, desat, bgsub, exposure_, visitid_, vgroupid_,
                           psf=None,
                           blur=False,
                           basic_or_iterative='basic',
                           options=None,
                           epsf_="",
                           group="",
                           fpsf="",
                           background_map=None,
                           iteration_label=None,
                           merge_label=None):
    """Write one frame's daophot catalog.

    ``merge_label``: the merge label of the pass writing it (manual path).  At
    m3..m7 the name carries ``_lbl{merge_label}`` after ``_daophot_{kind}``
    (``naming.perframe_label_token``) so the module pass and the ``merged``
    pass of one frame -- two fits on label-scoped inputs -- write two files.
    ``None`` (every non-manual caller) writes the legacy name.
    """
    print("Saving photutils results.")
    blur_ = "_blur" if blur else ""

    pixscale = (ww.proj_plane_pixel_area()**0.5).to(u.arcsec)
    if 'x_fit' in result.colnames:
        if hasattr(result['x_fit'], 'mask'):
            bad = result['x_fit'].mask
        else:
            bad = ~np.isfinite(result['x_fit'])
        print(f'Found and removed {np.sum(bad)} bad fits out of {len(result)} total [fit resulted in masked x_fit, y_fit]', flush=True)
        result = result[~bad]
        coords = ww.pixel_to_world(result['x_fit'], result['y_fit'])
        result['skycoord_centroid'] = coords
    elif 'xcentroid' in result.colnames:
        coords = ww.pixel_to_world(result['xcentroid'], result['ycentroid'])
    elif 'x_centroid' in result.colnames:
        # photutils >=3.0 emits x_centroid / y_centroid (with underscore)
        coords = ww.pixel_to_world(result['x_centroid'], result['y_centroid'])
        result['skycoord_centroid'] = coords
    elif 'x_init' in result.colnames:
        coords = ww.pixel_to_world(result['x_init'], result['y_init'])
        result['skycoord_init'] = coords
    else:
        raise KeyError(f"No x value found in {result.colnames}")
    print(f'len(result) = {len(result)}, len(coords) = {len(coords)}, type(result)={type(result)}', flush=True)
    if options.each_exposure:
        result.meta['exposure'] = exposure_
    if visitid_ is not None and visitid_ != '':
        result.meta['visit'] = int(visitid_[-3:])
    if vgroupid_ is not None and vgroupid_ != '':
        result.meta['vgroup'] = vgroupid_.removeprefix('_vgroup')

    result.meta['filename'] = filename
    result.meta['filter'] = filtername
    result.meta['module'] = module
    result.meta['detector'] = detector
    # PIXSCALE is in ARCSEC.  (The FITS 8-char truncation loop below folds
    # 'pixscale_as' -> 'pixscale', so the two keys are aliases and the arcsec
    # value is what lands in the header; this line used to store DEGREES and
    # rely on that silent clobber to end up correct.)
    result.meta['pixscale'] = pixscale.to(u.arcsec).value
    result.meta['pixscale_as'] = pixscale.to(u.arcsec).value
    result.meta['proposal_id'] = options.proposal_id
    # Which PSF model fitted this catalog (STPSF, or the opt-in ePSF-core hybrid):
    # the two differ in flux by 0.4-2.4%, so a catalog must say (epsf_hybrid.py).
    # Only this frame's own detector counts: a process fits several, and a
    # detector with no core file (plain STPSF) must not read as hybrid because
    # a neighbour's core was applied.
    result.meta.update(psf_provenance_meta(
        filtername, detector=_psf_provenance_detector(module, filtername)))

    if 'RAOFFSET' in im1[0].header:
        result.meta['RAOFFSET'] = im1[0].header['RAOFFSET']
        result.meta['DEOFFSET'] = im1[0].header['DEOFFSET']
    elif 'RAOFFSET' in im1[1].header:
        result.meta['RAOFFSET'] = im1[1].header['RAOFFSET']
        result.meta['DEOFFSET'] = im1[1].header['DEOFFSET']

    # WCS-GENERATION + correction-provenance stamps (2026-07-13): carry the
    # frame's generation identity and the applied-correction audit trail into
    # the catalog, so a tie solved on this catalog can verify it targets the
    # same generation (and a stale catalog is detectable WITHOUT re-reading
    # the crf).  See astrometry_utils.generation_stamp / fix_alignment ABASE*.
    for _hk, _mk in (('CAL_VER', 'WCSGCAL'), ('CRDS_CTX', 'WCSGCTX'),
                     ('DVACORR', 'WCSGDVA'), ('ABASERA', 'ABASERA'),
                     ('ABASEDE', 'ABASEDE'), ('ATGTRA', 'ATGTRA'),
                     ('ATGTDE', 'ATGTDE'), ('AOFFCONV', 'AOFFCONV'),
                     ('APROVTB', 'APROVTB'), ('APROVDT', 'APROVDT'),
                     # image-level roll correction (data-qa#346): a catalog fit
                     # on rotated frames is born rotated, and the catalog-level
                     # correction refuses it on this stamp
                     ('ROLLCORR', 'ROLLCORR'), ('ROLLMODE', 'ROLLMODE'),
                     ('ROLLARC', 'ROLLARC'), ('ROLLPVRA', 'ROLLPVRA'),
                     ('ROLLPVDE', 'ROLLPVDE')):
        for _ext in (0, 1):
            if _hk in im1[_ext].header:
                result.meta[_mk] = im1[_ext].header[_hk]
                break

    if 'x_err' in result.colnames:
        result['dra'] = result['x_err'] * pixscale
        result['ddec'] = result['y_err'] * pixscale

    if iteration_label not in (None, ''):
        result.meta['iteration'] = str(iteration_label)

    if 'local_bkg' in result.colnames:
        result.meta['BKGCOL'] = 'local_bkg'
        result.meta['BKGMETH'] = 'photutils_local'
    else:
        xpos, ypos = _get_source_xy(result)
        result['local_bkg'] = _sample_background_map(background_map, xpos, ypos)
        result.meta['BKGCOL'] = 'local_bkg'
        result.meta['BKGMETH'] = 'bkg2d_sampled' if background_map is not None else 'none'

    iter_ = _iteration_token(iteration_label)
    # Per-observation disambiguator (naming.MULTIOBS_PROPOSALS -- 2211/gc2211
    # and 10678/gc-treasury -- plus ngc6334's per-proposal `_j`; empty
    # elsewhere).  Both multi-obs proposals restart the visit/vgroup/exp tuples
    # per observation, so without _o{field} the catalog tables collide across
    # obs and silently overwrite (gc2211's 5 pointings; 10678's 139 tiles, where
    # the collision is certain at tile 2).  MUST match
    # _predict_tblfilename and the merge_catalogs.py glob.  See obs_token().
    obs_ = _obs_token_from_options(options)
    # {module} only, no detector token -- that is what merge_catalogs.py globs
    # for and what every other filename in this file uses.
    # Merge-label token, m3..m7 only (naming.perframe_label_token).  MUST
    # match _predict_tblfilename and the readers' variant choice.
    label_ = perframe_label_token(iteration_label, merge_label)
    tblfilename = f"{basepath}/{filtername}/{filtername.lower()}_{module}{obs_}{visitid_}{vgroupid_}{exposure_}{desat}{bgsub}{epsf_}{blur_}{group}{iter_}_daophot_{basic_or_iterative}{label_}.fits"

    long_keys = [k for k in result.meta if len(k) > 8]
    for k in long_keys:
        result.meta[k[:8]] = result.meta[k]
        del result.meta[k]

    print(f"tblfilename={tblfilename}, filename={filename}, filtername={filtername}, module={module}, desat={desat}, bgsub={bgsub}, fpsf={fpsf} blur={blur}")

    # Two observations under one basepath that reuse a
    # (visit, vgroup, exp, detector) tuple spell THIS filename identically
    # wherever obs_ is empty, so the write would destroy the other one's
    # catalog in silence -- cloudef obs-005 over obs-002, 528 files (#718).
    # The existing file records the exposure it was measured on, so ask it.
    assert_no_foreign_observation_overwrite(tblfilename, filename)

    # Shrink photometric-metric / counter columns to float32/int32 before the
    # write (catalog_dtypes.downcast_catalog_dtypes) -- pixel positions, their
    # errors, and every sky-coordinate column are untouched (CLAUDE.md
    # astrometry rules); this is a pure size reduction on an ALREADY-COMPUTED
    # table, not a measurement.
    downcast_catalog_dtypes(result)

    # Per-frame catalog write -- the highest-frequency per-frame output (once per
    # frame per pass).  Build on node-local scratch then copy, to spare the
    # shared FS the metadata/random-I/O burst during the m12 write storm.
    write_via_local_scratch(tblfilename, lambda p: result.write(p, overwrite=True))
    print(f"Completed {basic_or_iterative} photometry, and wrote out file {tblfilename}")

    return result


def load_data(filename):
    fh = fits.open(filename)
    im1 = fh
    # Single-group (G1-only) NIRCam pixels -> SATURATED|DO_NOT_USE + NaN, from
    # the sibling _ramp.fits, in memory, on frames whose ramp fit gave them
    # G1/TGROUP (0.75x for BRIGHT2); the default G1ONLY_SAT_DQ=auto measures
    # that per frame and skips unbiased frames.  No-op for mosaics /
    # non-NIRCam; G1ONLY_SAT_DQ=0 disables.  See reduction/g1only_dq.py.
    from jwst_gc_pipeline.reduction import g1only_dq
    g1only_dq.apply_to_hdul(im1, filename, label='load_data')
    data = im1['SCI'].data
    try:
        wht = im1['WHT'].data
    except KeyError:
        wht = None
    err = im1['ERR'].data
    instrument = im1[0].header['INSTRUME']
    telescope = im1[0].header['TELESCOP']
    obsdate = im1[0].header['DATE-OBS']
    return fh, im1, data, wht, err, instrument, telescope, obsdate


#: NIRCam's dichroic splits the short- and long-wave channels at 2.4 um.
NIRCAM_SW_LW_SPLIT_UM = 2.4

# Moved to photometry.psf_channel (reduction.saturated_star_finding needs it
# too, and importing it from here would be a cycle).  Re-exported so existing
# callers and #586 keep working.
from jwst_gc_pipeline.photometry.psf_channel import (  # noqa: E402
    nircam_channel_safe_psf_kwargs)


def nircam_is_longwave(filtername):
    """Is ``filtername`` on NIRCam's LONG-wave channel?

    Decided by the WAVELENGTH the name encodes, not by a substring.  This used
    to read

        if 'F4' in filtername.upper() or 'F3' in filtername.upper():

    which is right for F3xx/F4xx and wrong for the two LW filters whose names
    begin 'F2': **F277W** (2.77 um) and F250M (2.50 um).  Both were mapped to a
    SHORT-wave detector, and building their PSF grid then died inside stpsf:

        RuntimeError: The requested wavelengths are too long for NIRCam short
        wave channel.

    It stayed hidden because every other GC field's LW filters are F3xx/F4xx.
    gc2211 images F277W in all five observations, so its mergedcat residual /
    model i2d build failed there -- and that residual is the NEXT phase's
    detection image, so the run fails closed rather than degrading m3+ (#159).

    A NIRCam filter name is ``F`` + three digits giving the pivot wavelength in
    units of 0.01 um, optionally followed by a width code (``W``, ``M``, ``N``,
    ``W2``).  F150W2 -> 1.50 um (SW), F322W2 -> 3.22 um (LW).
    """
    m = re.match(r'F(\d{3})', str(filtername).upper())
    if not m:
        return False
    return int(m.group(1)) / 100.0 >= NIRCAM_SW_LW_SPLIT_UM


def stpsf_detector_for_module(module, filtername, instrument):
    """Map a pipeline ``module`` token to the stpsf/WebbPSF detector name.

    Returns None for the all-detectors path (e.g. module='merged'), where the
    caller must use ``psf_grid(all_detectors=True)`` instead of setting a
    single detector.

    Single source of truth for BOTH the PSF-grid cache lookup and the
    MAST/Poppy download branch in :func:`get_psf_model`.  The download branch
    used to fall through to ``module.upper()`` for LW per-frame modules,
    producing 'NRCALONG'/'NRCBLONG' — not valid stpsf detector names (stpsf
    calls the LW detectors NRCA5/NRCB5) — so a cold cache raised instead of
    building the grid.
    """
    if instrument == 'MIRI':
        # MIRI imaging: single detector (MIRIM); no module split.
        return 'MIRIM'
    if instrument == 'NIRISS':
        # NIRISS imaging: single detector (NIS); no module split.  Returning the
        # detector (not None) lets the PSF-grid cache key
        # niriss_nis_{filter}_fovp101_... hit instead of rebuilding every frame.
        return 'NIS'
    if module in ('nrca', 'nrcb'):
        return f'{module.upper()}{5 if nircam_is_longwave(filtername) else 1}'
    if module.lower() in ('nrcalong', 'nrcblong'):
        # Per-frame path passes the physical DETECTOR as ``module``
        # (cataloging sets file_module=file_detector), so LW frames arrive
        # here as 'nrcblong'.  WebbPSF/stpsf names its LW grid by detector
        # 'NRCB5', so map long->5; otherwise the lookup builds
        # nircam_nrcblong_* and misses the cached nircam_nrcb5_* grid,
        # forcing a full MAST/Poppy rebuild on every frame.
        return f'{module.lower()[:4].upper()}5'
    if 'nrc' in module:
        # SW physical detectors (nrca1..nrcb4) map directly.
        return module.upper()
    return None  # all_detectors path (e.g. module='merged')


def _psf_provenance_detector(module, filtername):
    """The stpsf detector whose PSF fitted a frame written with ``module``.

    The detector :func:`get_psf_model` gives ``maybe_apply_epsf_core``, which is
    what ``epsf_hybrid._APPLIED`` is keyed on.  None on the all-detectors path
    (``module='merged'``): that catalog records every detector applied for the
    filter, as before.  ``saturated_star_finding._psf_provenance_detector`` does
    the same for a satstar frame from its header.
    """
    return stpsf_detector_for_module(str(module or ''), filtername,
                                     _instrument_from_filter(filtername))


def get_psf_model(filtername, proposal_id, field,
                  module,
                  use_webbpsf=False,
                  obsdate=None,
                  use_grid=False,
                  blur=False,
                  target='brick',
                  stampsz=19,
                  oversample=1,
                  basepath='/blue/adamginsburg/adamginsburg/jwst/',
                  psf_cache_dir=None,
                  instrument=None):
    """
    Return two types of PSF model, the first for DAOPhot and the second for Crowdsource

    instrument: 'NIRCam' or 'MIRI'.  If None, derived from filtername.
    """

    # jwst_root is the shared root above the per-target trees; keep it so the
    # centralized PSF store (psfs_shared/) can live as a sibling of {target}/.
    jwst_root = basepath
    basepath = f'{basepath}/{target}'

    blur_ = "_blur" if blur else ""

    if instrument is None:
        instrument = _instrument_from_filter(filtername)
    inst_token = instrument.lower()

    if use_webbpsf:
        # PSF cache check: if a pre-built fovp101 samp2 file exists, load it directly
        # and skip the expensive MAST download + Poppy PSF generation (~17-20 min, ~300 GB peak).
        # Naming convention mirrors WebbPSF: {instrument}_{detector}_{filter}_fovp101_samp2_npsf16.fits
        _psf_oversample = 2
        # Default the webbpsf cache to the centralized shared store so freshly
        # downloaded grids are reused across targets/fields, not re-downloaded.
        _psf_outdir = psf_cache_dir or central_psf_dir(jwst_root)
        # None means the all_detectors path — handled below.
        _cache_detector = stpsf_detector_for_module(module, filtername, instrument)

        grid = None
        if _cache_detector is not None:
            # Try the requested oversample first, then accept whatever is on disk
            # (samp4 has higher fidelity than samp2; either is fine for fitting).
            _samp_candidates = [_psf_oversample, 4, 2, 1]
            seen = set()
            for _samp in _samp_candidates:
                if _samp in seen:
                    continue
                seen.add(_samp)
                _psf_fn = os.path.join(_psf_outdir,
                    f'{inst_token}_{_cache_detector.lower()}_{filtername.lower()}'
                    f'_fovp101_samp{_samp}_npsf16.fits')
                # Sound because the writer publishes atomically (atomic_io
                # .publish_into, below): a grid that exists is a grid that is
                # finished.  Building straight into this directory would make
                # this check load a half-written file.
                if os.path.exists(_psf_fn):
                    print(f"Loading cached PSF grid (skipping MAST/Poppy): {_psf_fn}", flush=True)
                    grid = load_stpsf_grid(_psf_fn)
                    if isinstance(grid, list):
                        grid = grid[0]
                    break

        # module='merged' has no single cache detector, and the fallback
        # (psf_grid(all_detectors=True, save=True)) rebuilds every grid on disk
        # -- ~7-8 h per phase.  Load the channel's grids from disk instead, in
        # webbpsf detector_list order, so grid[0] is what a rebuild would give.
        if grid is None and _cache_detector is None and instrument != 'MIRI':
            # LW = NIRCam long channel.  Almost all LW filters are F3xx/F4xx, but
            # F250M and F277W are LW too (no '3'/'4') -- name them explicitly so
            # they map to the 5-detectors, not the SW set (a misclassification
            # would only fail safe -> rebuild, but be correct anyway).
            _fu = filtername.upper()
            _is_lw = (_fu in ('F250M', 'F277W')
                      or (len(_fu) > 1 and _fu[1] in '34'))
            _channel_dets = (['NRCA5', 'NRCB5'] if _is_lw else
                             ['NRCA1', 'NRCA2', 'NRCA3', 'NRCA4',
                              'NRCB1', 'NRCB2', 'NRCB3', 'NRCB4'])
            _samp_candidates = [_psf_oversample, 4, 2, 1]
            _cached_files = []
            for _det in _channel_dets:
                _hit = None
                _seen = set()
                for _samp in _samp_candidates:
                    if _samp in _seen:
                        continue
                    _seen.add(_samp)
                    _fn = os.path.join(_psf_outdir,
                        f'{inst_token}_{_det.lower()}_{filtername.lower()}'
                        f'_fovp101_samp{_samp}_npsf16.fits')
                    if os.path.exists(_fn):
                        _hit = _fn
                        break
                if _hit is None:
                    # A required per-detector grid is missing -> let the rebuild
                    # below regenerate the whole channel (and populate the cache).
                    _cached_files = None
                    break
                _cached_files.append(_hit)
            if _cached_files:
                print(f"Loading {len(_cached_files)} cached PSF grids for the "
                      f"merged/all-detectors path (skipping MAST/Poppy rebuild): "
                      f"{_cached_files}", flush=True)
                grid = []
                for _fn in _cached_files:
                    _g = load_stpsf_grid(_fn)
                    grid.append(_g[0] if isinstance(_g, list) else _g)

        if grid is None:
            with open(os.path.expanduser('~/.mast_api_token'), 'r') as fh:
                api_token = fh.read().strip()
            from astroquery.mast import Mast

            for ii in range(10):
                try:
                    Mast.login(api_token.strip())
                    break
                except (requests.exceptions.ReadTimeout,
                        requests.exceptions.ConnectionError,
                        urllib3.exceptions.ReadTimeoutError,
                        urllib3.exceptions.ProtocolError,
                        ConnectionError,
                        TimeoutError) as ex:
                    # Transient MAST hiccup (incl. RemoteDisconnected wrapped
                    # in ConnectionError; this killed brick 34252892 + cloudc
                    # 34252893 mid-run on 2026-06-10 after 3-7h of work).
                    backoff = min(30, 2 ** ii)
                    print(f"Attempt {ii} to log in to MAST: {type(ex).__name__}: {ex}; sleeping {backoff}s",
                          flush=True)
                    _last_login_ex = ex
                    time.sleep(backoff)
            else:
                # All 10 attempts failed (no break).  Previously execution fell
                # through and proceeded unauthenticated, deferring the failure
                # to a confusing MAST download error much later.
                raise RuntimeError(
                    f"MAST login failed after 10 attempts; last error: "
                    f"{type(_last_login_ex).__name__}: {_last_login_ex}") from _last_login_ex
            os.environ['MAST_API_TOKEN'] = api_token.strip()

            has_downloaded = False
            ntries = 0
            while not has_downloaded:
                ntries += 1
                try:
                    print(f"Attempting to download WebbPSF data ({instrument})", flush=True)
                    if instrument == 'MIRI':
                        nrc = webbpsf.MIRI()
                    elif instrument == 'NIRISS':
                        nrc = webbpsf.NIRISS()
                    else:
                        nrc = webbpsf.NIRCam()
                    nrc.load_wss_opd_by_date(f'{obsdate}T00:00:00')
                    nrc.filter = filtername
                    # Same module->detector mapping as the cache lookup above
                    # (stpsf_detector_for_module).  This branch used to set
                    # nrc.detector = module.upper() for LW per-frame modules,
                    # yielding invalid 'NRCALONG'/'NRCBLONG' detector names
                    # that raised on every cold-cache build.
                    _dl_detector = stpsf_detector_for_module(module, filtername, instrument)
                    # Build into a private directory and move the finished grids
                    # into the shared cache.  psf_grid(save=True) writes in
                    # place, so the file exists from creation until complete and
                    # a concurrent task's os.path.exists check reads a truncated
                    # grid (see docs/RACE_CONDITIONS.md).
                    with publish_into(_psf_outdir) as _build_dir:
                        if _dl_detector is not None:
                            nrc.detector = _dl_detector
                            _chan_kw = nircam_channel_safe_psf_kwargs(nrc)
                            grid = nrc.psf_grid(num_psfs=16, all_detectors=False, verbose=True, save=True,
                                               fov_pixels=101, oversample=_psf_oversample, outdir=_build_dir,
                                               **_chan_kw)
                        else:
                            _chan_kw = nircam_channel_safe_psf_kwargs(nrc)
                            grid = nrc.psf_grid(num_psfs=16, all_detectors=True, verbose=True, save=True,
                                               fov_pixels=101, oversample=_psf_oversample, outdir=_build_dir,
                                               **_chan_kw)
                    has_downloaded = True
                except (urllib3.exceptions.ReadTimeoutError, requests.exceptions.ReadTimeout, requests.HTTPError) as ex:
                    # Transient network failure: retry with backoff.  This
                    # branch used to neither count against ntries nor sleep,
                    # so a persistent timeout became an infinite hot-loop.
                    print(f"Failed to build PSF (attempt {ntries}): {type(ex).__name__}: {ex}", flush=True)
                    if ntries > 10:
                        raise ValueError(
                            f"Failed to download PSF after {ntries} attempts; "
                            f"last error: {type(ex).__name__}: {ex}") from ex
                    time.sleep(min(2 ** ntries, 30))
                except Exception as ex:
                    # A data file that is not on this filesystem is not a
                    # transient failure: retrying it spent eleven attempts and
                    # ~4 min of backoff against a network that was never
                    # involved, then reported "Failed to download PSF" for a
                    # file that was sitting in the sibling data tree (#346).
                    # Fail immediately, naming the real cause.
                    _local = psf_preflight.missing_local_data_message(ex)
                    if _local is not None:
                        raise psf_preflight.PSFDataMissingError(
                            f"{instrument}/{filtername} PSF grid: {_local}") from ex
                    # psf_grid/load_wss_opd_by_date failure modes span stpsf,
                    # astroquery, and file I/O and are not enumerable here;
                    # cap the retries and chain the real error on exhaustion.
                    print(f"Failed to build PSF (attempt {ntries}): {type(ex).__name__}: {ex}", flush=True)
                    if ntries > 10:
                        # avoid infinite loops
                        raise ValueError(
                            f"Failed to download PSF after {ntries} attempts; "
                            f"last error: {type(ex).__name__}: {ex}") from ex
                    time.sleep(min(2 ** ntries, 30))

        # Opt-in hybrid PSF: empirical ePSF core inside 10 px, this STPSF grid
        # outside 12 px (photometry/epsf_hybrid.py, issue #1007).  A no-op --
        # the same grid object -- unless PSF_EPSF_CORE_DIR is set.  Compare
        # case-blind: the per-frame callers pass the header INSTRUME, which is
        # 'NIRCAM'; an exact 'NIRCam' match skipped the core on every frame
        # while the filenames still carried _hybpsf.
        if instrument.upper() == 'NIRCAM':
            grid = maybe_apply_epsf_core(grid, _cache_detector, filtername, program=proposal_id)

        if use_grid:
            # psf_grid(all_detectors=True) returns a LIST (one grid per detector) for
            # module='merged'; downstream wants a single grid.
            if isinstance(grid, list):
                grid = grid[0]
            return grid, WrappedPSFModel(grid, stampsz=stampsz)
        else:
            # there's no way to use a grid across all detectors.
            # the right way would be to use this as a grid of grids, but that apparently isn't supported.
            if isinstance(grid, list):
                grid = grid[0]

            # bigger PSF probably needed
            yy, xx = np.indices([61, 61], dtype=float)
            grid.x_0 = grid.y_0 = 30
            psf_model = crowdsource.psf.SimplePSF(stamp=grid(xx, yy))

            return grid, psf_model
    else:

        # Centralized PSF store: prefer the shared psfs_shared/ grid, fall back
        # to the legacy per-(proposal, field) path (resolve_merged_psf_grid_path).
        _psf_grid_path = resolve_merged_psf_grid_path(
            jwst_root, target, instrument, module, filtername,
            proposal_id, field, oversample=oversample, blur=blur)
        grid = psfgrid = load_stpsf_grid(_psf_grid_path)

        psf_model = WrappedPSFModel(grid, stampsz=stampsz)
        dao_psf_model = grid

        return grid, psf_model


def get_uncertainty(err, data, dq=None, wht=None):

    if dq is None:
        dq = np.zeros(data.shape, dtype='int')

    # crowdsource uses inverse-sigma, not inverse-variance
    weight = err**-1
    bad = np.isnan(weight) | (data == 0) | np.isnan(data) | (weight == 0) | (err == 0)
    if wht is not None:
        bad |= (wht == 0)

    # crowdsource explicitly handles weight=0, so this _should_ work.
    weight[bad] = 0

    return dq, weight, bad


def mosaic_each_exposure_residuals(basepath, filtername, proposal_id, field, module,
                                   residual_kind='iterative', desat=False, bgsub=False,
                                   epsf=False, blur=False, group=False, pupil='clear',
                                   iteration_label=None, resbgsub=False,
                                   make_starless=True, crop_to_data=False):
    """
    Resample per-exposure residual images into one JWST-style *_residual_i2d.fits product.
    """
    if residual_kind not in ('basic', 'iterative'):
        raise ValueError(f"residual_kind must be one of ('basic', 'iterative'), got {residual_kind}")

    pipeline_dir = f'{basepath}/{filtername}/pipeline'
    desat_ = '_unsatstar' if desat else ''
    # Mirror _bgsub_token: the iter3-residual-bg run appends _resbgsub after
    # _bgsub so this glob finds the residuals do_photometry_step wrote.
    bgsub_ = ('_bgsub' if bgsub else '') + ('_resbgsub' if resbgsub else '')
    epsf_ = ('_epsf' if epsf else '') + hybrid_psf_token()
    blur_ = '_blur' if blur else ''
    group_ = '_group' if group else ''
    iter_ = _iteration_token(iteration_label)
    inst_token = _inst_token(filtername)

    if proposal_id == '3958' and field == '007' and filtername in ('F187N', 'F210M') and module == 'nrcb':
        module_patterns = [f'nrcb{number}' for number in range(1, 5)]
    elif proposal_id == '5365' and field == '001' and module in ('nrca', 'nrcb'):
        module_patterns = [f'{module}{number}' for number in range(1, 5)]
    elif module == 'merged':
        # Combined nrca+nrcb mosaic.  Some pipelines save residuals with the
        # literal 'merged' token (brick/cloudc/sgrc — chunked iter3 path);
        # others save with per-detector tokens.  Include both so glob.glob
        # finds whichever variant exists.  LW per-exposures use
        # nrcalong/nrcblong tokens; SW per-exposures use nrca1-4 + nrcb1-4.
        if _instrument_from_filter(filtername) == 'MIRI':
            module_patterns = ['merged', 'mirimage']
        else:
            module_patterns = ['merged',
                               'nrcalong', 'nrcblong',
                               'nrca1', 'nrca2', 'nrca3', 'nrca4',
                               'nrcb1', 'nrcb2', 'nrcb3', 'nrcb4']
    else:
        module_patterns = [module]

    residual_files = []
    iter_regex = re.compile(r'_iter[^_]*_daophot_')
    iter_marker = f'{iter_}_daophot_' if iter_ else None
    flag_tokens = {
        '_unsatstar': desat,
        '_bgsub': bgsub,
        '_resbgsub': resbgsub,
        '_epsf': epsf,
        '_hybpsf': bool(hybrid_psf_token()),
        '_blur': blur,
        '_group': group,
    }

    def _matches_expected_tokens(residual_path):
        name = os.path.basename(residual_path)

        # Enforce exact flag matching: no accidental mixing of bgsub/non-bgsub,
        # desaturated/non-desaturated, etc.
        for token, enabled in flag_tokens.items():
            has_token = token in name
            if enabled and not has_token:
                return False
            if (not enabled) and has_token:
                return False

        # Enforce exact iteration matching: unlabeled mosaics must exclude iter* files.
        if iter_marker is None:
            if iter_regex.search(name):
                return False
        else:
            if iter_marker not in name:
                return False

        return True

    # Chunked runs write one residual per seed chunk
    # (``..._iter3_chunk00of08_daophot_basic_residual.fits``), each subtracting
    # only its own chunk's model.  Mosaicing them directly would double-count
    # the flux other chunks fit, so they are combined per frame first (below).
    chunked_iter_regex = (re.compile(re.escape(iter_) + r'_chunk\d+of\d+_daophot_')
                          if iter_ else re.compile(r'_chunk\d+of\d+_daophot_'))
    # m3..m7 per-frame residuals carry the merge label of the pass that fit
    # them (naming.perframe_label_token); ``module`` is the label this mosaic
    # is for.  Read its own, else the legacy untokened name -- one per frame.
    label_ = perframe_label_token(iteration_label, module)
    for module_pattern in module_patterns:
        for chunk_pat in ('', '_chunk*of*'):
            for tail in (('', label_) if label_ else ('',)):
                residual_glob = (
                    f'{pipeline_dir}/{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-{filtername.lower()}-'
                    f'{module_pattern}_visit*_vgroup*_exp*{desat_}{bgsub_}{epsf_}{blur_}{group_}'
                    f'{iter_}{chunk_pat}_daophot_{residual_kind}{tail}_residual.fits'
                )
                residual_files.extend(glob.glob(residual_glob))

    def _accept(fn):
        if not _matches_expected_tokens(fn):
            # Chunked variants have ``_iter3_chunkXXofYY_daophot_`` rather than
            # ``_iter3_daophot_``; accept those explicitly when iter_marker is set.
            if iter_marker and chunked_iter_regex and chunked_iter_regex.search(os.path.basename(fn)):
                # still enforce flag tokens
                name = os.path.basename(fn)
                for token, enabled in flag_tokens.items():
                    has_token = token in name
                    if enabled and not has_token:
                        return False
                    if (not enabled) and has_token:
                        return False
                return True
            return False
        return True

    residual_files = sorted(set(fn for fn in residual_files if _accept(fn)))
    if label_:
        residual_files, _variant_counts = choose_perframe_variants(
            residual_files, prefer=(str(module),), other_labels=False)
        print(perframe_variant_summary(
            _variant_counts, f"mosaic_each_exposure_residuals "
            f"{filtername}/{module} {iteration_label}", str(module)), flush=True)
    if len(residual_files) == 0:
        raise ValueError(
            f'No per-exposure residuals found for module={module} '
            f'patterns={module_patterns} filter={filtername} residual_kind={residual_kind}'
        )

    # Combine chunked per-frame residuals into a single frame-level residual.
    # For chunks of the same frame:
    #   chunk_K_residual + chunk_K_model == data_for_residual  (shared)
    # Therefore:
    #   combined_residual = data_for_residual - sum_K(model_K)
    #                     = chunk_0_residual - sum_{K>0}(model_K)
    # The combined file is written to the chunk-stripped path so the existing
    # mosaicing logic (which expects one residual per frame) works unchanged.
    _chunk_strip_re = re.compile(r'_chunk\d+of\d+')
    frame_groups = {}
    for fn in residual_files:
        key = _chunk_strip_re.sub('', fn)
        frame_groups.setdefault(key, []).append(fn)

    combined_residuals = []
    for frame_key, chunks in frame_groups.items():
        if len(chunks) == 1 and '_chunk' not in os.path.basename(chunks[0]):
            combined_residuals.append(chunks[0])
            continue
        chunks_sorted = sorted(chunks)
        base_path = chunks_sorted[0]
        with fits.open(base_path) as hdul:
            sci_ext = None
            for i, hdu in enumerate(hdul):
                if hdu.name == 'SCI' or (i == 1 and hdu.data is not None):
                    sci_ext = i
                    break
            if sci_ext is None:
                sci_ext = 1
            combined_data = hdul[sci_ext].data.astype(np.float64, copy=True)
        for ch in chunks_sorted[1:]:
            model_path = ch.replace('_residual.fits', '_model.fits')
            if not os.path.exists(model_path):
                raise FileNotFoundError(
                    f'Chunk combination needs model file {model_path} '
                    f'(missing companion to {ch})'
                )
            with fits.open(model_path) as mhdul:
                msci = None
                for i, hdu in enumerate(mhdul):
                    if hdu.name == 'SCI' or (i == 1 and hdu.data is not None):
                        msci = i
                        break
                if msci is None:
                    msci = 1
                combined_data -= mhdul[msci].data.astype(np.float64)
        print(f'  combining {len(chunks_sorted)} chunks -> {os.path.basename(frame_key)}')
        save_residual_datamodel(base_path, frame_key, combined_data.astype(np.float32))
        combined_residuals.append(frame_key)

    residual_files = sorted(set(combined_residuals))

    product_name = (
        f'{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-{filtername.lower()}-{module}'
        f'{desat_}{bgsub_}{epsf_}{blur_}{group_}{iter_}_daophot_{residual_kind}_residual'
    )
    asn = asn_from_list.asn_from_list(
        residual_files,
        rule=DMS_Level3_Base,
        product_name=product_name,
    )

    asn_filename = f'{pipeline_dir}/{product_name}_asn.json'
    with open(asn_filename, 'w') as asn_fh:
        _, serialized = asn.dump()
        asn_fh.write(serialized)

    output_filename = f'{pipeline_dir}/{product_name}_i2d.fits'
    print(f'Resampling {len(residual_files)} residual exposures into {product_name}_i2d.fits')
    resampled = ResampleStep.call(asn_filename, output_dir=pipeline_dir, save_results=False)
    resampled.save(output_filename, overwrite=True)
    if hasattr(resampled, 'close'):
        resampled.close()

    if not os.path.exists(output_filename):
        raise FileNotFoundError(f'Expected output was not created: {output_filename}')
    print(f'Wrote residual mosaic {output_filename}')

    if crop_to_data:
        # ResampleStep allocates a ~full-frame canvas even for a small cutout;
        # trim the mosaic back to the cutout region.  Done before the infilled
        # step so the infilled mosaic is cropped too.
        _crop_datamodel_to_finite(output_filename)

    fwhm_tbl = Table.read(fwhm_table_path())
    row = fwhm_tbl[fwhm_tbl['Filter'] == filtername]
    fwhm_pix = float(row['PSF FWHM (pixel)'][0])
    with ImageModel(output_filename) as model:
        # Only infill genuine NaNs (sat-pixel holes / DQ gaps).  Previously
        # ``negative_threshold=0.0`` NaN'd every slightly-negative-noise pixel
        # and then interpolated them away, which flattened the background
        # and reduced contrast without improving real features.  User policy
        # (2026-05-15): infill only NaNs or stars, not background noise.
        infilled_data = postprocess_residual_image(
            model.data,
            fwhm_pix,
            negative_threshold=None,
            satstar_table=None,
        )
        model.data = infilled_data
        infilled_filename = residual_to_infilled_i2d(output_filename)
        model.save(infilled_filename, overwrite=True)
    print(f'Wrote residual infilled mosaic {infilled_filename}')

    # Always run make_starless after producing the infilled mosaic -- unless
    # disabled (cutout runs: the target-catalog config keyed on basepath does
    # not exist for the cutout tree, and a starless map isn't needed there).
    if not make_starless:
        print("Skipping make_starless (make_starless=False).", flush=True)
        return infilled_filename

    from jwst_gc_pipeline.photometry.make_starless_image import TARGETS, make_starless_filter

    # Reverse-lookup the target config by basepath.
    cfg = None
    for tgt_cfg in TARGETS.values():
        if os.path.abspath(tgt_cfg['basepath']) == os.path.abspath(basepath):
            cfg = tgt_cfg
            break

    if cfg is None:
        raise ValueError(f'no TARGETS entry in make_starless_image for basepath={basepath!r}')

    # Some targets have per-obs seed catalogs (e.g. gc2211 has one per
    # pointing) and provide a ``catalog_rel_template`` that we format
    # with the current ``field`` (obs id).  Fall back to the static
    # ``catalog_rel`` for the common one-catalog-per-target case.
    if 'catalog_rel_template' in cfg:
        cat_rel = cfg['catalog_rel_template'].format(field=field)
    else:
        cat_rel = cfg['catalog_rel']
    cat_path = os.path.join(basepath, cat_rel)
    out_dir  = os.path.join(basepath, 'catalogs', 'starless')
    os.makedirs(out_dir, exist_ok=True)
    cfg_regs = [os.path.join(basepath, p) for p in cfg.get('force_mask_regs', [])]
    make_starless_filter(
        filtername, basepath, cat_path, out_dir,
        method=residual_kind,
        bgsub=bgsub,
        force_mask_regs=cfg_regs or None,
    )

    return infilled_filename


#: the last answer of ``single_exposure_event_masks`` (one mosaic is built at a time)
_EVENT_MASK_CACHE = {}


def single_exposure_event_masks(files):
    """``{path: bool mask}`` of the pixels to drop from per-frame images before
    they are resampled into one mosaic: the single-exposure transients of
    ``single_exposure_events`` (env ``SINGLE_EXPOSURE_EVENT_MASK``, told from a
    star by the other frames; env ``SINGLE_EXPOSURE_EVENT_RAMP``, told from a
    star by the integrations of the exposure), the extreme negative pixels
    (env ``NEGATIVE_PIXEL_MASK_NSIGMA``) and the isolated one-pixel positive
    spikes (env ``POSITIVE_SPIKE_MASK_MIN_EXCESS``; env
    ``POSITIVE_SPIKE_MASK_MAX_UNUSABLE`` lets a spike have that many missing
    neighbours, default 0).

    Empty unless one of the four is on.  ``files`` are all the per-frame images
    of ONE filter that the mosaic is built from (the original frames, or the
    ``--cutout-region`` crops).  The cross-frame test compares with the other
    frames at the sky position, so a partial list tests against fewer frames
    (and one file cannot be tested at all); the ramp test reads the sibling
    ``_ramp.fits`` of each frame and skips the frames that have none on their
    own pixel grid (a ``--cutout-region`` crop); a negative pixel and a spike
    are judged in their own frame.  Only the frames that carry a masked pixel
    are keys.  The answer is kept per (file, size, mtime) list and switch
    state, so the data and the residual mosaic of one run share one detection.

    The static list of recurring warm pixels (env ``STATIC_HOT_PIXEL_MASK``,
    ``static_hot_pixels``) is added last, to the frames of its detectors and
    filters on the full-frame grid.
    """
    events_on = _single_exposure_events.event_mask_enabled()
    ramp_on = _single_exposure_events.ramp_event_enabled()
    nsigma = _single_exposure_events.negative_pixel_nsigma()
    sat_nsigma = _single_exposure_events.negative_saturated_nsigma()
    sat_filters = (_single_exposure_events.negative_saturated_filters()
                   if sat_nsigma else ())
    spike_min = _single_exposure_events.positive_spike_min_excess()
    spike_unusable = _single_exposure_events.positive_spike_max_unusable()
    if spike_unusable and not spike_min:
        print(f"WARNING positive spikes: {_single_exposure_events.ENV_SPIKE_UNUSABLE}="
              f"{spike_unusable} has no effect while "
              f"{_single_exposure_events.ENV_SPIKE} is off", flush=True)
    hot_version = _static_hot_pixels.static_hot_pixel_version()
    if not (events_on or ramp_on or nsigma or spike_min or sat_nsigma or hot_version):
        return {}
    files = sorted({os.fspath(f) for f in files})
    key = (tuple((f, os.stat(f).st_size, os.stat(f).st_mtime_ns) for f in files),
           events_on, ramp_on, nsigma, spike_min, spike_unusable, sat_nsigma, sat_filters,
           hot_version)
    hit = _EVENT_MASK_CACHE.get(key)
    if hit is not None:
        return hit
    masks = {}
    cross_on = events_on and len(files) >= 2
    if cross_on or ramp_on:
        frames = [_single_exposure_events.CrfFrame(f) for f in files]
        shapes = {fr.name: fr.shape for fr in frames}
        path_of = {fr.name: fr.path for fr in frames}
    if cross_on:
        t0 = time.time()
        events = _single_exposure_events.find_events(frames)
        by_name = _single_exposure_events.event_masks(events, shapes)
        masks = {path_of[name]: mask for name, mask in by_name.items()}
        print(f"single-exposure events: {len(events)} in {len(masks)} of "
              f"{len(files)} frames, {sum(int(m.sum()) for m in masks.values())} "
              f"px set to DO_NOT_USE ({time.time() - t0:.0f} s)", flush=True)
    if ramp_on:
        t0 = time.time()
        events, n_tested = _single_exposure_events.find_ramp_events(frames)
        by_name = _single_exposure_events.event_masks(events, shapes)
        for name, mask in by_name.items():
            path = path_of[name]
            masks[path] = masks[path] | mask if path in masks else mask
        print(f"single-exposure ramp events: {len(events)} in {len(by_name)} of "
              f"{n_tested} frames tested ({len(files) - n_tested} of {len(files)} "
              f"without a usable ramp), {sum(int(m.sum()) for m in by_name.values())} "
              f"px set to DO_NOT_USE ({time.time() - t0:.0f} s)", flush=True)
    if nsigma:
        n_px = 0
        n_fr = 0
        for f in files:
            with fits.open(f, memmap=False) as hdul:
                neg = _single_exposure_events.negative_pixel_mask(
                    hdul['SCI'].data, hdul['ERR'].data, hdul['DQ'].data, nsigma)
            if neg.any():
                n_px += int(neg.sum())
                n_fr += 1
                masks[f] = masks[f] | neg if f in masks else neg
        print(f"negative pixels: {n_px} px below -{nsigma:g} ERR in {n_fr} of "
              f"{len(files)} frames set to DO_NOT_USE "
              f"(NEGATIVE_PIXEL_MASK_NSIGMA)", flush=True)
    if sat_nsigma:
        n_px = 0
        n_fr = 0
        n_scope = 0
        for f in files:
            with fits.open(f, memmap=False) as hdul:
                try:
                    band = filtername_from_header(hdul[0].header)
                except ValueError as ex:
                    raise ValueError(
                        f"{_single_exposure_events.ENV_NEGATIVE_SAT}={sat_nsigma:g} "
                        f"is set but the bandpass of {f} cannot be read, so the "
                        f"scope {_single_exposure_events.ENV_NEGATIVE_SAT_FILTERS}="
                        f"{','.join(sat_filters)} cannot be decided: {ex}") from ex
                if band not in sat_filters:
                    continue
                n_scope += 1
                neg = _single_exposure_events.saturated_negative_pixel_mask(
                    hdul['SCI'].data, hdul['ERR'].data, hdul['DQ'].data, sat_nsigma)
            if neg.any():
                n_px += int(neg.sum())
                n_fr += 1
                masks[f] = masks[f] | neg if f in masks else neg
        print(f"saturated negative pixels: {n_px} px below -{sat_nsigma:g} ERR in "
              f"{n_fr} of {n_scope} frames in scope ({','.join(sat_filters)}; "
              f"{len(files)} frames given) set to DO_NOT_USE "
              f"(NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA)", flush=True)
    if spike_min:
        t0 = time.time()
        n_sp = 0
        n_px = 0
        n_fr = 0
        n_missing = 0
        for f in files:
            with fits.open(f, memmap=False) as hdul:
                sci = hdul['SCI'].data
                spikes = _single_exposure_events.find_positive_spikes(
                    sci, hdul['DQ'].data, spike_min, max_unusable=spike_unusable)
                if not spikes:
                    continue
                box = _single_exposure_events.positive_spike_mask(sci.shape, spikes)
            n_missing += sum(1 for sp in spikes if sp.get('unusable'))
            n_sp += len(spikes)
            n_px += int(box.sum())
            n_fr += 1
            masks[f] = masks[f] | box if f in masks else box
        print(f"positive spikes: {n_sp} isolated one-pixel spikes of >= {spike_min:g} "
              f"MJy/sr in {n_fr} of {len(files)} frames, {n_px} px set to "
              f"DO_NOT_USE ({time.time() - t0:.0f} s) "
              f"(POSITIVE_SPIKE_MASK_MIN_EXCESS)"
              + (f"; {_single_exposure_events.ENV_SPIKE_UNUSABLE}={spike_unusable}: "
                 f"{n_missing} of the spikes have a missing neighbour"
                 if spike_unusable else ""), flush=True)
    if hot_version:
        masks = _add_static_hot_pixels(files, masks, hot_version)
    _EVENT_MASK_CACHE.clear()
    _EVENT_MASK_CACHE[key] = masks
    return masks


def _add_static_hot_pixels(files, masks, version):
    """``masks`` with the pixels of the static hot-pixel list ``version``
    (``static_hot_pixels.frame_mask``) ORed into every frame of ``files`` that
    the list applies to.  Prints one summary line."""
    masks = dict(masks)
    n_px = 0
    n_fr = 0
    skipped = {'detector': 0, 'filter': 0, 'shape': 0}
    for f in files:
        with fits.open(f, memmap=False) as hdul:
            header = hdul[0].header
            shape = hdul['SCI'].shape
        hot, reason = _static_hot_pixels.frame_mask(header, shape, version)
        if hot is None:
            skipped[reason] += 1
            continue
        n_px += int(hot.sum())
        n_fr += 1
        masks[f] = masks[f] | hot if f in masks else hot
    print(f"static hot pixels: list {version}, {n_px} px set to DO_NOT_USE in "
          f"{n_fr} of {len(files)} frames; frames left alone: "
          f"{skipped['detector']} with no list for the detector, "
          f"{skipped['filter']} of another filter, {skipped['shape']} on another "
          f"pixel grid ({_static_hot_pixels.ENV_STATIC})", flush=True)
    return masks


def _event_masks_by_frame(frames, pipeline_dir, options):
    """``{frame: bool mask}`` of the pixels :func:`single_exposure_event_masks`
    drops (single-exposure events, extreme negative pixels) in the fitter inputs
    of ``frames``: the frames themselves, or in a ``--cutout-region`` run their
    crops under ``pipeline_dir``, which are what the per-frame residuals are
    built on.  Only the frames that carry a masked pixel are keys."""
    if getattr(options, 'cutout_region', ''):
        label = _cutout_label_for(options)
        fitter_input = {f: os.path.join(
            pipeline_dir, os.path.basename(f).replace('.fits', f'_cutout_{label}.fits'))
            for f in frames}
    else:
        fitter_input = {f: f for f in frames}
    by_input = single_exposure_event_masks(list(fitter_input.values()))
    return {f: by_input[p] for f, p in fitter_input.items() if p in by_input}


def _event_masked_copies(files, masks, out_dir):
    """``files`` with every frame of ``masks`` replaced by a copy in ``out_dir``
    whose DQ carries DO_NOT_USE over the mask, so ``ResampleStep`` gives those
    pixels no weight.  The other frames are returned as given and no input is
    changed."""
    import shutil
    out = []
    for f in files:
        mask = masks.get(os.fspath(f))
        if mask is None:
            out.append(f)
            continue
        dst = os.path.join(out_dir, os.path.basename(f))
        shutil.copyfile(f, dst)
        with fits.open(dst, mode='update', memmap=False) as hdul:
            dq = hdul['DQ'].data
            if dq.shape != mask.shape:
                raise ValueError(f'{f}: DQ {dq.shape} but event mask {mask.shape}')
            hdul['DQ'].data = _single_exposure_events.apply_mask_to_dq(
                dq, mask).astype(dq.dtype)
        out.append(dst)
    return out


def _resample_event_masked(files, masks, pipeline_dir, product_name, **kwargs):
    """``_resample_to_i2d`` of ``files`` with the pixels of ``masks`` set to
    DO_NOT_USE.  The frames that carry one are resampled from copies in a private
    directory below ``pipeline_dir``, removed afterwards; the mosaic is moved into
    ``pipeline_dir`` when complete."""
    import shutil
    import tempfile
    work = tempfile.mkdtemp(prefix='.eventmask_', dir=pipeline_dir)
    try:
        out = _resample_to_i2d(_event_masked_copies(sorted(set(files)), masks, work),
                               work, product_name, **kwargs)
        final = os.path.join(pipeline_dir, os.path.basename(out))
        os.replace(out, final)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return final


def save_residual_datamodel(input_filename, output_filename, data, clear_dq=False,
                            bad_mask=None):
    """
    ``bad_mask``: boolean array of the frame's shape; DO_NOT_USE is set on it in
    the written DQ, so ``ResampleStep`` gives those pixels no weight (the
    single-exposure events of ``single_exposure_events``).  Not combined with
    ``clear_dq``: a model carries no data to mask.

    ``clear_dq`` (2026-06-20): for the MODEL image, reset DQ to GOOD and make
    ERR/variance finite.  The model is a SYNTHETIC rendered image -- every pixel
    is a valid model value, even where the DATA was DQ-SATURATED (the bright
    saturated-star CORES).  If we inherit the data's DQ, ResampleStep zero-
    weights the DO_NOT_USE/SATURATED pixels and the satstar model CORE is dropped
    from the model i2d mosaic (sickle F770W stars A/B: per-frame model has the
    core at 3378/10547, but the mosaic shows ~0 -- the saturated-core pixels were
    weighted out).  Unsaturated stars (C/D) keep good DQ so they survive; only the
    saturated cores were being lost.  Clearing DQ lets the full model resample.
    Used ONLY for the model; the RESIDUAL keeps the data DQ (a NaN core there is
    correct -- the data IS missing).

    The file is built in a private directory beside ``output_filename`` and
    moved into place when complete (``atomic_io.publish_into``), because the
    module and ``merged`` passes can write the same per-frame residual at once
    (#840).  ``publish_into`` rather than a temporary NAME: ``ImageModel.save``
    stamps the basename it is given into ``meta.filename``, so the file has to
    be written under its real name.
    """
    import astropy.io.fits as fits_io

    # Read S_REGION before opening with ImageModel; ImageModel.save() drops CONTINUE cards,
    # truncating polygons longer than one FITS card (~68 chars).
    s_region = None
    s_region_ext = None
    with fits_io.open(input_filename) as hdul:
        for i, hdu in enumerate(hdul):
            sr = hdu.header.get('S_REGION', None)
            if sr:
                s_region = sr
                s_region_ext = i
                break

    with ImageModel(input_filename) as model:
        wcs = model.meta.wcs
        model.data = data
        model.meta.wcs = wcs  # explicit re-assignment ensures GWCS is serialized to ASDF extension
        if bad_mask is not None:
            if clear_dq:
                raise ValueError('save_residual_datamodel: bad_mask and clear_dq '
                                 'are exclusive (a model has no data to mask)')
            if np.shape(bad_mask) != model.dq.shape:
                raise ValueError(f'save_residual_datamodel: bad_mask '
                                 f'{np.shape(bad_mask)} but DQ {model.dq.shape}')
            model.dq = _single_exposure_events.apply_mask_to_dq(model.dq, bad_mask)
        if clear_dq:
            # synthetic model -> every pixel valid; drop the data's DQ/SATURATED
            # flags so ResampleStep keeps the satstar model cores (see docstring).
            try:
                model.dq = np.zeros_like(model.dq)
            except Exception:
                pass
            # ResampleStep ivm-weights by variance; make it finite & uniform so no
            # model pixel is dropped for a NaN/inf inherited variance at the cores.
            for _vn in ('err', 'var_rnoise', 'var_poisson', 'var_flat'):
                try:
                    _arr = getattr(model, _vn)
                    if _arr is not None and np.size(_arr):
                        _bad = ~np.isfinite(_arr)
                        if _bad.any():
                            _arr[_bad] = 1.0
                            setattr(model, _vn, _arr)
                except Exception:
                    pass
        # These images carry no sky by construction, but the datamodel inherits
        # meta.background.level with subtracted=False, so resample would subtract
        # that sky again and leave a uniform negative pedestal in the mosaic.
        try:
            model.meta.background.level = 0.0
            model.meta.background.subtracted = True
        except Exception as _ex:
            print(f"save_residual_datamodel: could not zero meta.background "
                  f"({_ex}); i2d mosaic may show a negative pedestal", flush=True)
        out_dir = os.path.dirname(os.path.abspath(output_filename))
        with publish_into(out_dir) as building:
            staged = os.path.join(building, os.path.basename(output_filename))
            model.save(staged, overwrite=True)

            # Restore full S_REGION (with CONTINUE support) that
            # ImageModel.save() may have truncated -- before publishing, so a
            # reader never sees the truncated polygon either.
            if s_region is not None:
                with fits_io.open(staged, mode='update') as hdul:
                    for hdu in hdul:
                        if 'S_REGION' in hdu.header:
                            hdu.header['S_REGION'] = s_region
                            break
                    hdul.flush()


def _cutout_smooth_residual_bg(residual_i2d_path, median_size=3, overwrite=False):
    """Median-smooth a cutout residual mosaic into its ``_smoothed_bg`` sibling.

    Mirrors make_iter3_residual_bgmaps.smooth_one (kept in-package so the
    in-process cutout pipeline has no dependency on the brick analysis dir).
    Returns the smoothed-bg path.  ``..._residual_i2d.fits`` ->
    ``..._residual_smoothed_bg_i2d.fits``.
    """
    out_path = residual_to_smoothed_bg_i2d(residual_i2d_path)
    if os.path.exists(out_path) and not overwrite:
        return out_path
    with fits.open(residual_i2d_path) as hdul:
        names = [h.name for h in hdul]
        if 'SCI' in names:
            sci_idx = names.index('SCI')
            data = hdul[sci_idx].data.astype(np.float32)
            header = hdul[sci_idx].header
            primary_header = hdul[0].header
        else:
            data = hdul[0].data.astype(np.float32)
            header = hdul[0].header
            primary_header = None
    finite = np.isfinite(data)
    work = np.where(finite, data, 0.0)
    smoothed = ndimage.median_filter(work, size=median_size, mode='nearest')
    smoothed = np.where(finite, smoothed, np.nan).astype(np.float32)
    out = fits.HDUList()
    if primary_header is not None:
        out.append(fits.PrimaryHDU(header=primary_header))
        out.append(fits.ImageHDU(data=smoothed, header=header, name='SCI'))
    else:
        out.append(fits.PrimaryHDU(data=smoothed, header=header))
    out[0].header['HISTORY'] = (
        f'cutout pipeline: {median_size}x{median_size} median filter of '
        f'{os.path.basename(residual_i2d_path)}')
    out.writeto(out_path, overwrite=True)
    return out_path


_REDUCTION_WCS_ASDF_CACHE = {}


def _reduction_mosaic_output_wcs(pipeline_dir, proposal_id, field, inst_token,
                                 filtername):
    """Path to an ASDF holding the reduction-mosaic (image3 i2d) GWCS, or None.

    When a reduction mosaic ``jw{prop:05d}-o{field}_t001_{inst}_{filt}_i2d.fits``
    exists, the cataloging ``_data_i2d`` should be resampled onto its EXACT grid
    so the 'data' image matches the canonical reduction mosaic pixel-for-pixel
    (byte-identical: same crf + same output WCS -> max|diff|=0).
    Returns None for fields with no reduction mosaic (NIRCam fields built only by
    cataloging) or cutout runs, leaving the legacy tight-bbox behaviour intact.
    """
    mosaic = os.path.join(
        pipeline_dir,
        f'{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{filtername.lower()}_i2d.fits')
    if not os.path.exists(mosaic):
        # This pipeline names its reduction mosaic with the custom
        # 'clear-{filt}-merged' token (PipelineRerunNIRCAM-*), not the STScI
        # default '{inst}_{filt}'. Fall back to it so data_i2d lands on the exact
        # reduction grid instead of a tight crop-to-data bbox.
        alt = os.path.join(
            pipeline_dir,
            f'{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_clear-{filtername.lower()}-merged_i2d.fits')
        if os.path.exists(alt):
            mosaic = alt
        else:
            return None
    out = os.path.join(pipeline_dir,
                       f'_reduction_grid_o{field}_{filtername.lower()}.asdf')
    key = os.path.getmtime(mosaic)
    if _REDUCTION_WCS_ASDF_CACHE.get(out) == key and os.path.exists(out):
        return out
    import asdf as _asdf
    with ImageModel(mosaic) as _m:
        _asdf.AsdfFile({'wcs': _m.meta.wcs}).write_to(out)
    _REDUCTION_WCS_ASDF_CACHE[out] = key
    return out


def _check_resample_output_wcs(gwcs_obj, context=''):
    """Raise ValueError unless ``gwcs_obj`` is usable as a ResampleStep
    ``output_wcs``.

    ``jwst.resample`` accepts a custom output WCS only if its forward transform
    is a ``FITSImagingWCSTransform`` or a CompoundModel containing a
    ``Projection`` node; anything else dies deep inside ``update_fits_wcsinfo``
    AFTER the (expensive) drizzle, with no hint of which grid was at fault
    (#159).  Checking up front turns that into an immediate, named failure.
    """
    from astropy.modeling.core import CompoundModel
    from astropy.modeling.projections import Projection
    transform = gwcs_obj.forward_transform
    cls = _fits_imaging_transform_class()
    if cls is not None and isinstance(transform, cls):
        return
    if isinstance(transform, CompoundModel) and any(
            isinstance(m, Projection) for m in transform.traverse_postorder()):
        return
    raise ValueError(
        f"output_wcs{(' for ' + context) if context else ''} is not a valid "
        f"resample target: its forward transform ({type(transform).__name__}) "
        f"is neither a FITSImagingWCSTransform nor a CompoundModel containing "
        f"a Projection, so jwst.resample cannot write its FITS wcsinfo")


def _i2d_grid_output_wcs(i2d_path, out_asdf):
    """Write the GWCS of an existing i2d datamodel to ``out_asdf`` (for
    ResampleStep ``output_wcs``), or return None if the i2d is missing.

    Used to land the mergedcat RESIDUAL and MODEL mosaics on the EXACT grid of
    the ``_data_i2d`` so data / residual / model are pixel-aligned (CARTA blink).
    Previously each mosaic cropped to its OWN finite-data bbox, so the sparse
    MODEL (stars only, zero background) came out on a smaller grid than the
    full-frame residual/data (task: sgrb2 F2550W model 1104x1558 vs data/resid
    1163x1740).
    """
    if not (i2d_path and os.path.exists(i2d_path)):
        return None
    import asdf as _asdf
    with ImageModel(i2d_path) as _m:
        _check_resample_output_wcs(_m.meta.wcs,
                                   context=os.path.basename(i2d_path))
        _asdf.AsdfFile({'wcs': _m.meta.wcs}).write_to(out_asdf)
    return out_asdf


def _resample_to_i2d(files, pipeline_dir, product_name, crop_to_data=True,
                     output_wcs=None):
    """Resample an explicit list of per-frame datamodels into one i2d mosaic.

    Generic ResampleStep coadd shared by the cutout data-i2d and merged-catalog
    residual mosaics.  ``crop_to_data`` trims the (over-allocated) canvas back
    to the finite-data bbox.  ``output_wcs`` (path to an ASDF custom WCS) forces
    the output onto an explicit grid -- used to land the data_i2d on the exact
    reduction-mosaic grid; it implies no cropping (the mosaic grid is already the
    full footprint).
    """
    files = sorted(set(files))
    if not files:
        return None
    asn = asn_from_list.asn_from_list(files, rule=DMS_Level3_Base,
                                      product_name=product_name)
    asn_filename = f'{pipeline_dir}/{product_name}_asn.json'
    with open(asn_filename, 'w') as fh:
        _, serialized = asn.dump()
        fh.write(serialized)
    output_filename = f'{pipeline_dir}/{product_name}_i2d.fits'
    print(f'Resampling {len(files)} frames into {product_name}_i2d.fits', flush=True)
    _call_kw = {}
    if output_wcs:
        _call_kw['output_wcs'] = output_wcs
        crop_to_data = False
    resampled = ResampleStep.call(asn_filename, output_dir=pipeline_dir,
                                  save_results=False, **_call_kw)
    resampled.save(output_filename, overwrite=True)
    if hasattr(resampled, 'close'):
        resampled.close()
    if crop_to_data:
        _crop_datamodel_to_finite(output_filename)
    return output_filename


def mosaic_cutout_input_data(cut_bp, filtername, proposal_id, field, module,
                             label, pupil='clear', input_files=None):
    """Resample the per-frame INPUT data into a ``_data_i2d`` mosaic.

    This is the ORIGINAL (non-residual) image on the same i2d grid as the
    residual mosaics, so catalog sky positions can be overplotted on real data
    (the residuals subtract the sources, leaving nothing to register against).

    Cutout runs resample the per-frame ``*_cutout_<label>.fits`` crops; full-frame
    runs pass the original frames explicitly via ``input_files`` (no cutout crop
    exists), reprojecting them onto a common grid the same way.
    """
    pipeline_dir = f'{cut_bp}/{filtername}/pipeline'
    inst_token = _inst_token(filtername)
    if input_files is not None:
        files = sorted(input_files)
    else:
        files = sorted(glob.glob(f'{pipeline_dir}/*_cutout_{label}.fits'))
    if not files:
        print(f"mosaic_cutout_input_data: no inputs "
              f"(label={label!r}, input_files={input_files is not None}) "
              f"in {pipeline_dir}", flush=True)
        return None
    product_name = (f'{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-'
                    f'{filtername.lower()}-{module}_data')
    # Full-frame runs (input_files passed): if a reduction mosaic exists, land the
    # data_i2d on its EXACT grid so the cataloging 'data' image == the canonical
    # reduction i2d.  Cutout runs (input_files None) keep the tight-bbox crop.
    output_wcs = None
    if input_files is not None:
        output_wcs = _reduction_mosaic_output_wcs(pipeline_dir, proposal_id,
                                                  field, inst_token, filtername)
    masks = single_exposure_event_masks(files)
    if masks:
        out = _resample_event_masked(files, masks, pipeline_dir, product_name,
                                     crop_to_data=(output_wcs is None),
                                     output_wcs=output_wcs)
    else:
        out = _resample_to_i2d(files, pipeline_dir, product_name,
                               crop_to_data=(output_wcs is None),
                               output_wcs=output_wcs)
    print(f'Wrote cutout data i2d {out}', flush=True)
    return out


def mosaic_cutout_satstar_flags(cut_bp, filtername, proposal_id, field, module,
                                label, pupil='clear'):
    """OR-combine the per-frame saturated-star flag images onto the data i2d grid.

    Flags are a uint8 bitmask (1=partly saturated/nonlinear, 2=totally
    saturated/unrecoverable NaN, 4=included in a satstar fit).  Uses
    nearest-neighbour reprojection + bitwise-OR so the integer bits are
    preserved (ResampleStep's interpolation would corrupt them).  Cutout path.
    """
    from reproject import reproject_interp
    pipeline_dir = f'{cut_bp}/{filtername}/pipeline'
    inst_token = _inst_token(filtername)
    ref = (f'{pipeline_dir}/{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-'
           f'{filtername.lower()}-{module}_data_i2d.fits')
    flagfiles = sorted(glob.glob(f'{pipeline_dir}/*_cutout_{label}_satstar_flags.fits'))
    if not (os.path.exists(ref) and flagfiles):
        return None
    with fits.open(ref) as h:
        names = [x.name for x in h]
        di = names.index('SCI') if 'SCI' in names else 0
        refhdr = h[di].header
        refsh = h[di].data.shape
        refw = wcs.WCS(refhdr)
    acc = np.zeros(refsh, dtype=np.uint8)
    for fn in flagfiles:
        with fits.open(fn) as h:
            rep, _ = reproject_interp((h[0].data.astype(float), wcs.WCS(h[0].header)),
                                      refw, shape_out=refsh, order='nearest-neighbor')
        acc |= np.nan_to_num(rep).astype(np.uint8)
    out = fits.PrimaryHDU(data=acc, header=refhdr)
    out.header['FLAGBIT1'] = (1, 'partly saturated (nonlinear)')
    out.header['FLAGBIT2'] = (2, 'totally saturated (unrecoverable NaN)')
    out.header['FLAGBIT4'] = (4, 'included in saturated-star fit')
    out_fn = (f'{pipeline_dir}/{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-'
              f'{filtername.lower()}-{module}_satstar_flags_i2d.fits')
    out.writeto(out_fn, overwrite=True)
    print(f"Wrote satstar flags i2d {out_fn}", flush=True)
    return out_fn


def _build_cutout_model_i2d(cut_bp, filtername, proposal_id, field, module,
                            iteration_label, resbgsub, options, pupil='clear'):
    """Write the final model i2d = data_i2d - residual_i2d (same grid).

    Prefers the merged-catalog residual (the vetted-catalog model) when present,
    else the raw residual.  ``model = data - residual`` includes everything that
    was subtracted (satstar + point-source models), so it overplots/compares
    directly against the data in CARTA.
    """
    inst_token = _inst_token(filtername)
    desat = '_unsatstar' if options.desaturated else ''
    bgsub = ('_bgsub' if options.bgsub else '') + ('_resbgsub' if resbgsub else '')
    epsf = ('_epsf' if options.epsf else '') + hybrid_psf_token()
    blur = '_blur' if options.blur else ''
    group = '_group' if options.group else ''
    iter_ = _iteration_token(iteration_label)
    pdir = f'{cut_bp}/{filtername}/pipeline'
    stem = (f'{pdir}/{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-'
            f'{filtername.lower()}-{module}{desat}{bgsub}{epsf}{blur}{group}{iter_}'
            f'_daophot_iterative')
    data_i2d = (f'{pdir}/{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-'
                f'{filtername.lower()}-{module}_data_i2d.fits')
    for resid_i2d in (f'{stem}_mergedcat_residual_i2d.fits',
                      f'{stem}_residual_i2d.fits'):
        if os.path.exists(resid_i2d) and os.path.exists(data_i2d):
            with fits.open(data_i2d) as hd, fits.open(resid_i2d) as hr:
                dn = [h.name for h in hd]; di = dn.index('SCI') if 'SCI' in dn else 1
                rn = [h.name for h in hr]; ri = rn.index('SCI') if 'SCI' in rn else 1
                model = hd[di].data.astype('float32') - hr[ri].data.astype('float32')
                out = fits.HDUList([fits.PrimaryHDU(header=hd[0].header),
                                    fits.ImageHDU(data=model, header=hd[di].header,
                                                  name='SCI')])
                out_fn = residual_to_model_i2d(resid_i2d)
                out.writeto(out_fn, overwrite=True)
            print(f"Wrote final model i2d {out_fn}", flush=True)
            return out_fn
    print(f"model i2d: data/residual i2d not found under {pdir}; skipped", flush=True)
    return None


def _cutout_origin(orig_filename, options):
    """Return the (x0, y0) parent-frame origin of the cutout in ``orig_filename``
    (same math as _prepare_cutout_input) WITHOUT writing anything.  Returns None
    if the region doesn't overlap the frame.  Used to re-origin the PSF grid in
    the merged-catalog residual render pass.  Full-frame runs (no
    ``--cutout-region``) have no crop, so the origin is ``(0, 0)``."""
    from astropy.nddata import Cutout2D, NoOverlapError
    from astropy.wcs import NoConvergence
    if not getattr(options, 'cutout_region', ''):
        return 0, 0
    with fits.open(orig_filename) as hdul:
        sci_ww = wcs.WCS(hdul['SCI'].header)
        center, size, _ = _parse_cutout_region(
            options.cutout_region, sci_ww,
            default_size_arcsec=float(getattr(options, 'cutout_size_arcsec', 5.0)))
        try:
            cut = Cutout2D(np.asarray(hdul['SCI'].data), position=center, size=size,
                           wcs=sci_ww, mode='trim', copy=False)
        except (NoOverlapError, NoConvergence):
            return None
    yslc, xslc = cut.slices_original
    return int(xslc.start), int(yslc.start)


class _RenderPSFGrids:
    """Per-detector PSF grids for the merged-catalog render, loaded once each.

    The per-frame fit loads its grid with ``module=<the frame's detector>``
    (cataloging's phase loop sets ``file_module = file_detector``).  The render
    used to load ONE grid with the run's ``module``, so frames were rendered
    with a PSF the fit never used: ``module='nrcb'`` maps to NRCB1, so nrcb2-4
    were rendered with the NRCB1 grid, and ``module='merged'`` gave every
    frame the channel's first grid (NRCA1 / NRCA5, B-module frames included).
    A model rendered with a PSF other than the fitted one leaves a ring or a
    hole at bright stars.  This keys the render grid by the frame's detector,
    as the fit does.

    ``loader(detector)`` returns the grid for that detector token.  Grids are
    cached by stpsf detector name, so tokens naming the same grid
    ('nrcblong' / 'nrcb5') share one load.  Thread-safe: the render may run on
    several threads, and each grid is loaded once, under the lock.
    """

    def __init__(self, loader, filtername, instrument):
        import threading
        self._loader = loader
        self._filtername = filtername
        self._instrument = instrument
        self._grids = {}
        self._lock = threading.Lock()

    def key(self, detector):
        name = stpsf_detector_for_module(str(detector), self._filtername,
                                         self._instrument)
        return name if name is not None else str(detector).lower()

    def __call__(self, detector):
        key = self.key(detector)
        with self._lock:
            grid = self._grids.get(key)
            if grid is None:
                grid = self._loader(detector)
                self._grids[key] = grid
        return grid

    @property
    def loaded(self):
        return sorted(self._grids)


def _render_psf_grids(filtername, proposal_id, field, options, obsdate,
                      basepath, instrument):
    """`_RenderPSFGrids` loading through `get_psf_model` with the per-frame
    fit's arguments.  The cached grids are keyed by detector and filter only,
    so the first frame's ``obsdate`` serves every detector, as it did for the
    single render grid this replaces."""
    def _load(detector):
        grid, _ = get_psf_model(filtername, proposal_id, field, module=detector,
                                use_webbpsf=True, use_grid=options.each_exposure,
                                blur=options.blur, target=options.target,
                                obsdate=obsdate,
                                basepath='/blue/adamginsburg/adamginsburg/jwst/',
                                psf_cache_dir=os.path.join(basepath, 'psfs'),
                                instrument=instrument)
        return grid
    return _RenderPSFGrids(_load, filtername, instrument)


def _resolve_render_psf_shape(fwhm_pix, grid, default=(21, 21)):
    """Render-stamp size scaled to the PSF FWHM (detector pixels).

    The default (21,21) = +-10px is NIRCam-calibrated.  For the broad MIRI
    long-wavelength PSFs (F2550W FWHM 7.3px) it clips the diffraction wings at
    ~1.4 FWHM, so a bright star's real flux out to r~16px is never subtracted --
    it lingers as a square halo in the residual and is missing from the model
    (cloudc F2550W: "bright stars use too small a PSF footprint").  Grow the
    stamp to +-MULT*FWHM (default 3 -> 6*FWHM across), forced odd, never smaller
    than ``default``, and capped by the PSF grid's own pixel stamp (can't render
    wings the grid does not contain).  NIRCam / short-MIRI (FWHM<~3.3px) stay at
    the 21px default.  Env overrides: MERGE_RENDER_PSF_SHAPE (absolute odd int)
    and MERGE_RENDER_FWHM_MULT (float, default 3.0).
    """
    _env = os.environ.get('MERGE_RENDER_PSF_SHAPE')
    if _env is not None:
        n = int(_env)
        n = n if n % 2 else n + 1
        return (n, n)
    if not (fwhm_pix and np.isfinite(fwhm_pix) and fwhm_pix > 0):
        return default
    mult = float(os.environ.get('MERGE_RENDER_FWHM_MULT', 3.0))
    n = 2 * int(np.ceil(mult * float(fwhm_pix))) + 1   # odd, centred
    n = max(n, int(default[0]))
    # cap by the grid's own pixel stamp (over-sampled data / oversampling)
    try:
        over = int(np.atleast_1d(getattr(grid, 'oversampling', [1]))[0])
        gstamp = int(min(np.asarray(grid.data).shape[-2:]) / max(1, over))
        if gstamp >= int(default[0]):
            n = min(n, gstamp if gstamp % 2 else gstamp - 1)
    except (AttributeError, TypeError, ValueError):
        pass
    return (int(n), int(n))


def _cap_render_to_pedestal(model, base, bgbox, core_mask=None):
    """Flat-top a rendered bright-star model against the ABOVE-PEDESTAL data.

    Two failure modes of rendering a very bright star as a peaked point source on
    the large MIRI thermal-background pedestal:

      * OVER-prediction (uncovered saturated star re-rendered at its merged,
        saturation-clipped flux): model > data -> gouges a negative hole below the
        pedestal (cloudc F2550W A: model 2879 vs data-bg 2185 -> resid -711).
      * UNDER-prediction of the broad near-saturation CORE (very bright but
        un-saturated star, e.g. cloudc F2550W B): the peaked STPSF matches the
        peak but under-predicts the r3-9 shoulder -> a +110 under-sub ring.

    Both are cured by the DATA over the star's core:
      * ``cap = clip(base - bg_coarse, 0)`` (above-pedestal signal) is the ceiling
        everywhere (``min(model, cap)``) -> a model can never over-subtract into
        the pedestal (fixes over-prediction, incl. the wings).
      * inside ``core_mask`` (the star's core+shoulder footprint) the model is set
        EXACTLY to ``cap`` -> residual = bg there, filling an under-predicted
        shoulder as well (fixes under-prediction).

    ``bg_coarse`` is a coarse (bgbox) median filter of ``base``; NaN pixels in
    ``base`` are filled with its global median for the filter and left untouched
    in the result.  With ``core_mask=None`` only the cap (over-sub guard) applies.

    Returns the flat-topped model (same shape).
    """
    from scipy.ndimage import median_filter as _medfilt
    base = np.asarray(base, dtype=float)
    finite = np.isfinite(base)
    fill = float(np.nanmedian(base[finite])) if finite.any() else 0.0
    bg_coarse = _medfilt(np.where(finite, base, fill), size=int(bgbox))
    cap = np.clip(base - bg_coarse, 0, None)          # above-pedestal signal
    out = np.where(np.isfinite(cap), np.minimum(model, cap), model)
    if core_mask is not None:
        cm = np.asarray(core_mask, dtype=bool) & np.isfinite(cap)
        out = np.where(cm, cap, out)                  # fill core to data (flat-top)
    return out


def _render_model_from_table(table, psf_model, shape, psf_shape):
    """Render a model image by evaluating ``psf_model`` at each
    (x_fit, y_fit, flux_fit) row of ``table``.  Used by the active mergedcat
    residual builder (build_mergedcat_residuals) AND by the legacy parallel
    photometry path (which sees it via namespace injection), so it is shared
    and lives here in the host module.

    Stamp size is ``psf_shape`` (psf_h, psf_w); the stamp is placed
    centered on the source rounded to integer pixel coords, but the
    PSF is evaluated at exact (x_fit, y_fit) so sub-pixel registration
    is preserved.

    Each stamp comes from ``psf_render.stamp_function``: the same values
    ``psf_model.evaluate`` gives on the stamp's meshgrid, through a
    3-4x faster grid evaluation for a gridded PSF (#1220).
    """
    img = np.zeros(shape, dtype=np.float32)
    if len(table) == 0:
        return img
    psf_h, psf_w = int(psf_shape[0]), int(psf_shape[1])
    half_h, half_w = psf_h // 2, psf_w // 2
    ny, nx = shape

    xfit = np.asarray(table['x_fit'], dtype=float)
    yfit = np.asarray(table['y_fit'], dtype=float)
    flux = np.asarray(table['flux_fit'], dtype=float)

    stamp_at = stamp_function(psf_model)
    for i in range(len(table)):
        x0, y0, f0 = xfit[i], yfit[i], flux[i]
        if not (np.isfinite(x0) and np.isfinite(y0) and np.isfinite(f0)):
            continue
        ix = int(round(x0))
        iy = int(round(y0))
        y_lo = max(0, iy - half_h)
        y_hi = min(ny, iy - half_h + psf_h)
        x_lo = max(0, ix - half_w)
        x_hi = min(nx, ix - half_w + psf_w)
        if y_hi <= y_lo or x_hi <= x_lo:
            continue
        stamp = stamp_at(x_lo, x_hi, y_lo, y_hi, f0, x0, y0)
        img[y_lo:y_hi, x_lo:x_hi] += np.asarray(stamp, dtype=np.float32)
    return img


def _run_frame_renders(overlapping_frames, render_fn, n_threads, n_procs=1):
    """Apply ``render_fn`` to each frame: serial, across ``n_threads`` threads,
    or across ``n_procs`` forked processes (``frame_pool.map_frames``; takes
    precedence over ``n_threads``).

    Returns results in the SAME order as ``overlapping_frames`` in every mode, so
    the caller's downstream accumulation is deterministic and byte-identical
    regardless of thread or process count.  ``render_fn`` must be a pure function
    of its frame plus shared read-only state (no cross-frame mutation); in the
    process path its return value must pickle, and anything else it changes
    stays in the child.  Exceptions from any frame propagate (via the executor's
    ``map`` iteration in the parallel paths, or directly in the serial path) --
    no frame is silently dropped.

    Split out from ``build_mergedcat_residuals`` so the serial-vs-parallel
    equivalence of the dispatch is unit-testable (test_mergedcat_render_dispatch).
    """
    if n_procs > 1 and len(overlapping_frames) > 1:
        return frame_pool.map_frames(render_fn, overlapping_frames, n_procs)
    if n_threads > 1 and len(overlapping_frames) > 1:
        from concurrent.futures import ThreadPoolExecutor
        n = min(int(n_threads), len(overlapping_frames))
        with ThreadPoolExecutor(max_workers=n) as ex:
            return list(ex.map(render_fn, overlapping_frames))
    return [render_fn(orig) for orig in overlapping_frames]


# key of the per-frame render result that carries "this frame fell back to the
# model-threshold cover test" (build_mergedcat_residuals summary line)
_COVER_FALLBACK_KEY = '_satstar_cover_fallback'
# key of the per-frame render result that carries "this frame's raw
# residual/model were read from the LEGACY untokened name" (m3..m7 merge-label
# token; build_mergedcat_residuals summary line)
_LABEL_FALLBACK_KEY = '_merge_label_legacy_raw'


def _mergedcat_satstar_cover_mode(filtername=None):
    """``MERGEDCAT_SATSTAR_COVER``: how build_mergedcat_residuals decides that a
    frame's satstar model already subtracts a replaced_saturated merged row.

    ``accepted`` (default, unset or empty): the model-threshold test AND an
    accepted fit in the frame's own satstar catalog within
    ``MERGEDCAT_SATSTAR_COVER_RADIUS_FWHM`` (default 1.5, the radius the
    daophot hand-off uses to leave a SATURATED component to an accepted
    satstar) FWHM of the row.  A row whose star this frame's satstar pass did
    not fit is rendered from the merged catalog, also where a bright
    neighbour's satstar-model wing exceeds the threshold at its position.
    ``DAOPHOT_HANDOFF_UNACCEPTED_SAT=1`` makes the per-frame residuals (and so
    the next phase's background) agree with this render; without it only the
    merged-catalog residual subtracts those stars.

    ``model``: the model-threshold test alone, i.e. the frame's satstar model
    exceeds the cover threshold in the 7x7 box at the row (the default through
    main 6399b833).  A bright accepted neighbour's wing passes it, so a star
    this frame did not fit is subtracted by neither channel; set it to
    reproduce renders made with that default.

    MIRI always gets ``model`` (``filtername`` given): the daophot hand-off
    skips MIRI, MIRI renders uncovered satstars through its own flat-top path,
    and the ``accepted`` rule was measured on NIRCam F480M/F212N only.
    """
    mode = (os.environ.get('MERGEDCAT_SATSTAR_COVER', '') or 'accepted').strip().lower()
    if mode not in ('accepted', 'model'):
        raise ValueError(f"MERGEDCAT_SATSTAR_COVER={mode!r}: expected 'accepted' or 'model'")
    if (mode == 'accepted' and filtername is not None
            and _instrument_from_filter(filtername) == 'MIRI'):
        return 'model'
    return mode


def _mergedcat_satstar_cover_radius_fwhm():
    """``MERGEDCAT_SATSTAR_COVER_RADIUS_FWHM``: the ``accepted`` cover radius
    in FWHM.  Unset or blank gives 1.5, like the empty-means-default rule of
    ``MERGEDCAT_SATSTAR_COVER``; a value that is not a finite number > 0
    raises ``ValueError`` (0, negative or NaN would silently cover nothing)."""
    raw = os.environ.get('MERGEDCAT_SATSTAR_COVER_RADIUS_FWHM', '')
    if not raw.strip():
        return 1.5
    try:
        radius = float(raw)
    except ValueError:
        radius = np.nan
    if not (np.isfinite(radius) and radius > 0):
        raise ValueError(f"MERGEDCAT_SATSTAR_COVER_RADIUS_FWHM={raw!r}: "
                         f"expected a finite number > 0")
    return radius


def _load_frame_satstar_cover(fitter_in, sat_suffix, cover_mode):
    """The satstar model subtracted from one frame's render base and, under
    ``cover_mode == 'accepted'``, the accepted-fit positions of the SAME
    satstar pass.  Returns ``(satstar_sm, acc_xy)``.

    Model: ``<frame><sfx>_extended_satstar_model.fits`` when it exists, else
    ``<frame><sfx>_satstar_model.fits`` (the precedence
    ``_prepare_frame_for_photometry`` uses when it subtracts the model).  An
    existing but unreadable model is logged and not replaced by the other one.

    Catalog: the one written with that model.  The extended catalog adds forced
    fits at stars saturated in OTHER frames; reading the plain catalog next to
    the extended model would mark those stars uncovered and render them on top
    of the model.  So the extended model reads only
    ``_extended_satstar_catalog.fits`` and the plain model only
    ``_satstar_catalog.fits``.  A missing or unreadable catalog, or one without
    ``xcentroid``/``ycentroid``, gives ``acc_xy=None``: that frame falls back
    to the model-threshold test.  ``cover_mode == 'model'`` reads no catalog.
    """
    satstar_sm = None
    acc_xy = None
    model_path = None
    for _smp in (fitter_in.replace('.fits', f'{sat_suffix}_extended_satstar_model.fits'),
                 fitter_in.replace('.fits', f'{sat_suffix}_satstar_model.fits')):
        if os.path.exists(_smp):
            try:
                _sm = fits.getdata(_smp).astype('float32')
                satstar_sm = np.where(np.isfinite(_sm), _sm, 0.0)
                model_path = _smp
            except (OSError, ValueError) as _ex:
                print(f"mergedcat: could not read satstar model {_smp}: {_ex}",
                      flush=True)
            break
    if satstar_sm is None or cover_mode != 'accepted':
        return satstar_sm, acc_xy
    # accepted satstar fits of THIS frame (detector pixels on the model grid)
    _scp = model_path[:-len('_satstar_model.fits')] + '_satstar_catalog.fits'
    if not os.path.exists(_scp):
        print(f"mergedcat: no {os.path.basename(_scp)} next to "
              f"{os.path.basename(model_path)}; model-threshold cover test for "
              f"this frame", flush=True)
        return satstar_sm, acc_xy
    try:
        _sct = Table.read(_scp, format='fits')
    except (OSError, ValueError) as _ex:
        print(f"mergedcat: could not read satstar catalog {_scp}: {_ex}; "
              f"model-threshold cover test for this frame", flush=True)
        return satstar_sm, acc_xy
    if 'xcentroid' in _sct.colnames and 'ycentroid' in _sct.colnames:
        acc_xy = np.c_[np.asarray(_sct['xcentroid'], dtype=float),
                       np.asarray(_sct['ycentroid'], dtype=float)]
    else:
        print(f"mergedcat: {os.path.basename(_scp)} has no xcentroid/ycentroid; "
              f"model-threshold cover test for this frame", flush=True)
    return satstar_sm, acc_xy


# Snowball veto in the render (SATSTAR_SNOWBALL_VETO_FRAC): profile of the
# weights that split a frame's satstar model among its fits, the half-width of
# the box around a vetoed fit in which its share is added back, and the match
# radius between a vetoed consolidated row and a frame's satstar fit.
_SNOWBALL_ADDBACK_ALPHA_PX = 2.0
_SNOWBALL_ADDBACK_BETA = 1.5
_SNOWBALL_ADDBACK_HALF_PX = 100
_SNOWBALL_MATCH_ARCSEC = 0.1


def _frame_satstar_catalog_path(fitter_in, sat_suffix):
    """The satstar catalog written with the model ``_load_frame_satstar_cover``
    reads (extended model and catalog first, else the plain pair), or None."""
    for _kind in ('_extended_satstar', '_satstar'):
        if os.path.exists(fitter_in.replace('.fits', f'{sat_suffix}{_kind}_model.fits')):
            _cat = fitter_in.replace('.fits', f'{sat_suffix}{_kind}_catalog.fits')
            return _cat if os.path.exists(_cat) else None
    return None


def _snowball_satstar_addback(satstar_sm, sat_cat, vetoed_sky,
                              match_arcsec=_SNOWBALL_MATCH_ARCSEC,
                              half_px=_SNOWBALL_ADDBACK_HALF_PX):
    """The part of a frame's satstar model that its snowball-vetoed fits make.

    ``sat_cat`` is the frame's satstar catalog (the one written with
    ``satstar_sm``); a fit within ``match_arcsec`` of a row of ``vetoed_sky``
    (the consolidated rows that ``satstar_snowball_veto`` vetoes) is a vetoed
    fit.  The model image holds the sum of the fits, so each pixel within
    ``half_px`` of a vetoed fit gets the share ``f_v p(r_v) / sum_i f_i p(r_i)``
    of ``satstar_sm``, with ``f`` the fitted flux, ``r`` the distance to the fit
    and ``p`` a Moffat profile (alpha 2 px, beta 1.5); the sum runs over the
    frame's fits with a positive flux.  An isolated vetoed fit gets its whole
    model back; next to another fit the split follows the two profiles.

    Returns ``(addback, vetoed)``: an image on the ``satstar_sm`` grid (None
    when no fit of the frame is vetoed) and the boolean mask of the vetoed
    rows of ``sat_cat``.
    """
    n = len(sat_cat)
    vetoed = np.zeros(n, dtype=bool)
    if satstar_sm is None or n == 0 or vetoed_sky is None or len(vetoed_sky) == 0:
        return None, vetoed
    if 'skycoord_fit' not in sat_cat.colnames:
        return None, vetoed
    sc = sat_cat['skycoord_fit']
    _fin = np.isfinite(sc.ra.deg) & np.isfinite(sc.dec.deg)
    if _fin.any():
        _, sep, _ = sc[_fin].match_to_catalog_sky(vetoed_sky)
        vetoed[np.nonzero(_fin)[0][sep.to_value(u.arcsec) <= match_arcsec]] = True
    if not vetoed.any():
        return None, vetoed
    xcol, ycol = (('x_fit', 'y_fit') if 'x_fit' in sat_cat.colnames
                  else ('xcentroid', 'ycentroid'))
    x = np.asarray(sat_cat[xcol], dtype=float)
    y = np.asarray(sat_cat[ycol], dtype=float)
    f = np.asarray(np.ma.filled(np.ma.asarray(sat_cat['flux_fit'], dtype=float),
                                np.nan))
    use = np.isfinite(x) & np.isfinite(y) & np.isfinite(f) & (f > 0)
    ny, nx = satstar_sm.shape
    share = np.zeros(satstar_sm.shape, dtype=float)
    a2 = _SNOWBALL_ADDBACK_ALPHA_PX ** 2

    def _prof(dx, dy):
        return (1.0 + (dx * dx + dy * dy) / a2) ** (-_SNOWBALL_ADDBACK_BETA)

    for i in np.nonzero(vetoed & use)[0]:
        x0 = max(int(np.floor(x[i])) - half_px, 0)
        x1 = min(int(np.floor(x[i])) + half_px + 1, nx)
        y0 = max(int(np.floor(y[i])) - half_px, 0)
        y1 = min(int(np.floor(y[i])) + half_px + 1, ny)
        if x0 >= x1 or y0 >= y1:
            continue
        yy, xx = np.mgrid[y0:y1, x0:x1].astype(float)
        num = f[i] * _prof(xx - x[i], yy - y[i])
        den = np.zeros_like(num)
        for j in np.nonzero(use)[0]:
            den += f[j] * _prof(xx - x[j], yy - y[j])
        share[y0:y1, x0:x1] += num / den
    return satstar_sm * np.clip(share, 0.0, 1.0), vetoed


def _snowball_vetoed_sky(basepath, filtername, proposal_id, field, target,
                         phase, frames):
    """Sky positions of the consolidated satstar rows that the snowball veto
    vetoes (``satstar_snowball_veto.veto_mask`` on the catalog that
    ``load_satstar_catalog`` reads for the merge), or None when it is off.
    Position-only rows are never vetoed."""
    from jwst_gc_pipeline.photometry import satstar_snowball_veto
    if satstar_snowball_veto.veto_fraction() is None:
        return None
    from jwst_gc_pipeline.photometry.merge_catalogs import load_satstar_catalog
    from jwst_gc_pipeline.photometry.satstar_phase_selection import (
        normalise_frame_variants, satstar_frame_variant)
    variants = normalise_frame_variants(
        {satstar_frame_variant(f) for f in (frames or ())} - {''})
    tbl = load_satstar_catalog(filtername, target=target, basepath=basepath,
                               proposal_id=proposal_id, field=field,
                               phase=phase, frame_variants=variants)
    if tbl is None or len(tbl) == 0:
        return SkyCoord([], [], unit='deg')
    veto, _summary = satstar_snowball_veto.veto_mask(
        tbl, filtername, basepath, target=target, proposal_id=proposal_id,
        field=field, phase=phase, frame_variants=variants)
    if 'position_only' in tbl.colnames:
        veto = veto & ~np.ma.filled(
            np.ma.asarray(tbl['position_only']), False).astype(bool)
    return tbl['skycoord_fit'][veto]


def _satstar_render_covered(sx, sy, satstar_sm, cover_thresh=10.0, acc_xy=None,
                            cover_radius_px=None, frame_shape=None):
    """Per-frame 'covered' flags for replaced_saturated merged rows.

    A covered row is left to the frame's satstar model (already subtracted from
    the render base); an uncovered row is rendered from the merged catalog.
    Exactly one of the two must subtract each star in each frame.

    The model-threshold test alone (``acc_xy is None``) reads a covered flag
    from ANY satstar model flux above ``cover_thresh`` in the 7x7 box, so the
    wing of a bright accepted NEIGHBOUR marks a star covered in a frame whose
    satstar pass rejected it and whose daophot hand-off fitted it instead.
    Neither channel then subtracts it (o111 F480M m6 with the unaccepted-
    SATURATED hand-off: 60 of 79 per-frame components that kept >50% of their
    flux had a replaced_saturated vetted row, no accepted satstar within 2 px,
    and a neighbour-wing model of ~10-130 at the position).  With ``acc_xy``
    (the frame's accepted satstar positions, detector pixels) and
    ``cover_radius_px``, a row is covered only when an accepted fit also lies
    within that radius.

    ``sx``/``sy`` are the rows' pixel positions on the satstar-model grid.
    ``frame_shape`` (ny, nx) bounds the rounded position (default: the model's
    shape); the render passes the frame's own shape, as the per-row loop this
    replaced did.  Returns a boolean array.  No model -> nothing covered.
    """
    sx = np.atleast_1d(np.asarray(sx, dtype=float))
    sy = np.atleast_1d(np.asarray(sy, dtype=float))
    covered = np.zeros(len(sx), dtype=bool)
    if satstar_sm is None or len(sx) == 0:
        return covered
    ny, nx = satstar_sm.shape if frame_shape is None else frame_shape
    for k in range(len(sx)):
        if not (np.isfinite(sx[k]) and np.isfinite(sy[k])):
            continue
        xi, yi = int(round(sx[k])), int(round(sy[k]))
        if 0 <= xi < nx and 0 <= yi < ny:
            sub = satstar_sm[max(0, yi - 3):yi + 4, max(0, xi - 3):xi + 4]
            covered[k] = bool(np.isfinite(sub).any()
                              and np.nanmax(sub) > cover_thresh)
    if acc_xy is not None and cover_radius_px is not None:
        acc_xy = np.asarray(acc_xy, dtype=float).reshape(-1, 2)
        acc_xy = acc_xy[np.all(np.isfinite(acc_xy), axis=1)]
        if len(acc_xy) == 0:
            covered[:] = False
        else:
            fin = np.isfinite(sx) & np.isfinite(sy)
            dist = np.full(len(sx), np.inf)
            if fin.any():
                dist[fin] = cKDTree(acc_xy).query(np.c_[sx[fin], sy[fin]])[0]
            covered &= dist <= float(cover_radius_px)
    return covered


def _uncovered_satstar_rows(sxx, syy, sat_flux, satstar_sm, cover_thresh,
                            shape, half_w, half_h, acc_xy=None,
                            cover_radius_px=None):
    """Indices of the replaced_saturated rows one frame must render itself.

    A row is a candidate when its position and flux are finite and its render
    stamp touches the frame; a candidate is rendered unless
    ``_satstar_render_covered`` leaves it to the frame's satstar model.  With
    ``acc_xy=None`` this is the model-threshold rule alone.  ``shape`` is the
    frame's (ny, nx); ``half_w``/``half_h`` are the render stamp half-sizes.

    Returns ``(render_idx, n_wing)``: indices into ``sxx``, and the number of
    rendered rows that the model-threshold test alone would have called
    covered (a neighbour's wing with no accepted fit of this frame nearby).
    """
    sxx = np.asarray(sxx, dtype=float)
    syy = np.asarray(syy, dtype=float)
    sat_flux = np.asarray(sat_flux, dtype=float)
    ny, nx = shape
    cand = (np.isfinite(sxx) & np.isfinite(syy) & np.isfinite(sat_flux)
            & (sxx > -half_w) & (sxx < nx + half_w)
            & (syy > -half_h) & (syy < ny + half_h))
    cov_model = _satstar_render_covered(sxx[cand], syy[cand], satstar_sm,
                                        cover_thresh, frame_shape=shape)
    if acc_xy is not None:
        cov = _satstar_render_covered(sxx[cand], syy[cand], satstar_sm,
                                      cover_thresh, acc_xy=acc_xy,
                                      cover_radius_px=cover_radius_px,
                                      frame_shape=shape)
    else:
        cov = cov_model
    render_idx = np.where(cand)[0][~cov]
    n_wing = int(np.sum(cov_model & ~cov))
    return render_idx, n_wing


def _satrow_support_min():
    """``MERGE_SATROW_DATA_SUPPORT_MIN``: the fraction of a replaced_saturated
    row's merged flux that a frame's own data must show for that frame to
    render the row at the merged flux (``_satrow_supported_flux``).  Unset,
    blank or 0 is off, the default; a value that is not a finite number in
    [0, 1] raises ``ValueError``."""
    raw = os.environ.get('MERGE_SATROW_DATA_SUPPORT_MIN', '')
    if not raw.strip():
        return 0.0
    try:
        frac = float(raw)
    except ValueError:
        frac = np.nan
    if not (np.isfinite(frac) and 0.0 <= frac <= 1.0):
        raise ValueError(f"MERGE_SATROW_DATA_SUPPORT_MIN={raw!r}: "
                         f"expected a finite number in [0, 1]")
    return frac


def _satrow_data_flux(base, sxx, syy, stamp_at, core_half=2,
                      bkg_radii=(6.0, 10.0), min_bkg_px=20):
    """The flux each position carries in one frame's data ``base``.

    Least-squares amplitude of the unit-flux PSF at the position over the
    central (2 * core_half + 1)^2 pixels, after subtracting the median of the
    annulus ``bkg_radii`` (pixels).  ``stamp_at`` is ``psf_render.stamp_function``
    of the frame's render grid.

    NaN where the frame cannot test the position: a pixel of the core window
    that is not finite (a saturated or masked core says nothing about the
    peak), a window that leaves the frame, or fewer than ``min_bkg_px`` finite
    annulus pixels.
    """
    sxx = np.asarray(sxx, dtype=float)
    syy = np.asarray(syy, dtype=float)
    ny, nx = base.shape
    rmax = int(np.ceil(bkg_radii[1]))
    yy, xx = np.mgrid[-rmax:rmax + 1, -rmax:rmax + 1]
    in_ring = ((np.hypot(xx, yy) >= bkg_radii[0])
               & (np.hypot(xx, yy) <= bkg_radii[1]))
    out = np.full(len(sxx), np.nan)
    for k in range(len(sxx)):
        x0, y0 = sxx[k], syy[k]
        if not (np.isfinite(x0) and np.isfinite(y0)):
            continue
        ix, iy = int(round(x0)), int(round(y0))
        if not (rmax <= ix < nx - rmax and rmax <= iy < ny - rmax):
            continue
        core = base[iy - core_half:iy + core_half + 1,
                    ix - core_half:ix + core_half + 1]
        if not np.isfinite(core).all():
            continue
        ring = base[iy - rmax:iy + rmax + 1, ix - rmax:ix + rmax + 1][in_ring]
        ring = ring[np.isfinite(ring)]
        if len(ring) < min_bkg_px:
            continue
        stamp = np.asarray(stamp_at(ix - core_half, ix + core_half + 1,
                                    iy - core_half, iy + core_half + 1,
                                    1.0, x0, y0), dtype=float)
        denom = float(np.sum(stamp * stamp))
        if not denom > 0:
            continue
        out[k] = float(np.sum((core - np.median(ring)) * stamp) / denom)
    return out


def _satrow_supported_flux(base, sxx, syy, flux, stamp_at, min_frac, **kw):
    """The flux each uncovered replaced_saturated row is rendered at in one
    frame.

    The merged flux of such a row comes from the frames whose satstar model
    fitted it.  In a frame that did not, the row is rendered from the merged
    catalog, and where the star is absent from that frame's data (a one-frame
    saturated transient fitted as a star, or a star whose saturated-frame flux
    is several times its flux elsewhere) the render digs a crater as deep as
    the model peak.  A row whose data flux in this frame
    (``_satrow_data_flux``) is below ``min_frac`` of the merged flux is
    rendered at the data flux, floored at 0; any other row, and any row this
    frame cannot test, keeps the merged flux.

    Returns ``(flux_out, n_cut)``.
    """
    flux = np.asarray(flux, dtype=float)
    f_data = _satrow_data_flux(base, sxx, syy, stamp_at, **kw)
    cut = np.isfinite(f_data) & (flux > 0) & (f_data < min_frac * flux)
    out = flux.copy()
    out[cut] = np.clip(f_data[cut], 0.0, None)
    return out, int(cut.sum())


# a row whose rendered peak is below this (MJy/sr) cannot dig a crater worth
# testing (_resid_supported_shrink)
_RESID_SHRINK_MIN_PEAK = 25.0


def _row_resid_support_params():
    """``(MERGE_ROW_RESID_SUPPORT_MIN, MERGE_ROW_RESID_NMATCH_MAX)``.

    ``MERGE_ROW_RESID_SUPPORT_MIN``: the fraction of a row's merged flux that
    a frame's merged-catalog residual must leave standing for that frame to
    render the row at the merged flux (``_resid_supported_shrink``).  Unset,
    blank or 0 is off, the default; a value that is not a finite number in
    [0, 1] raises ``ValueError``.

    ``MERGE_ROW_RESID_NMATCH_MAX``: ordinary rows matched in at most this many
    frame catalogs are tested (default 99, every row; 1 tests the
    single-detection rows only); an integer >= 1, anything else raises
    ``ValueError``.  Uncovered saturated rows are always tested.  On gc-treasury
    10678 o105 F212N the single-detection rows alone cleared 71 -> 39 of the
    craters deeper than 500 MJy/sr and every row 71 -> 32, with no new crater
    in either.
    """
    raw = os.environ.get('MERGE_ROW_RESID_SUPPORT_MIN', '')
    if not raw.strip():
        frac = 0.0
    else:
        try:
            frac = float(raw)
        except ValueError:
            frac = np.nan
        if not (np.isfinite(frac) and 0.0 <= frac <= 1.0):
            raise ValueError(f"MERGE_ROW_RESID_SUPPORT_MIN={raw!r}: "
                             f"expected a finite number in [0, 1]")
    raw_n = os.environ.get('MERGE_ROW_RESID_NMATCH_MAX', '')
    if not raw_n.strip():
        nmax = 99
    else:
        try:
            nmax = int(raw_n)
        except ValueError:
            nmax = 0
        if nmax < 1:
            raise ValueError(f"MERGE_ROW_RESID_NMATCH_MAX={raw_n!r}: "
                             f"expected an integer >= 1")
    return frac, nmax


def _resid_supported_shrink(resid, xs, ys, flux, stamp_at, psf_shape, min_frac,
                            core_half=2, bkg_radii=(6.0, 10.0),
                            min_core_px=12, min_bkg_px=20):
    """Flux corrections for rows one frame's residual shows are over-subtracted.

    ``resid`` is the frame's merged-catalog residual (data minus every rendered
    row), ``flux`` the flux each row was rendered at.  The residual amplitude
    of a row is the least-squares amplitude of its unit-flux PSF over the
    central (2 * core_half + 1)^2 pixels of ``resid``, after subtracting the
    median of the annulus ``bkg_radii`` (pixels); the finite pixels of the core
    are used, and at least ``min_core_px`` of them (and ``min_bkg_px`` of the
    annulus) must be finite, else the frame cannot test the row.  Every other
    row is subtracted from ``resid``, so a neighbour's light does not count as
    support.  A row whose amplitude is below ``-(1 - min_frac) * flux`` is
    over-subtracted by more than that much of its flux: the frame's data show
    less than ``min_frac`` of the merged flux.  Its correction is the
    amplitude, floored at ``-flux`` (rendered flux 0).

    Rows are corrected from the largest over-subtraction down, each amplitude
    measured on the residual the earlier corrections left, so two rows that
    dig one hole share the correction instead of each removing all of it.

    Returns ``(corr, n_corrected)``; ``corr`` is 0 for the rows left alone and
    is to be added to the rendered flux (``_render_model_from_table`` of the
    corrected rows at their ``corr``).
    """
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    flux = np.asarray(flux, dtype=float)
    ny, nx = resid.shape
    work = np.array(resid, dtype=np.float32)
    rmax = int(np.ceil(bkg_radii[1]))
    gy, gx = np.mgrid[-rmax:rmax + 1, -rmax:rmax + 1]
    in_ring = ((np.hypot(gx, gy) >= bkg_radii[0])
               & (np.hypot(gx, gy) <= bkg_radii[1]))
    psf_h, psf_w = int(psf_shape[0]), int(psf_shape[1])

    def amplitude(k):
        x0, y0 = xs[k], ys[k]
        if not (np.isfinite(x0) and np.isfinite(y0)):
            return np.nan
        ix, iy = int(round(x0)), int(round(y0))
        cy0, cy1 = max(0, iy - core_half), min(ny, iy + core_half + 1)
        cx0, cx1 = max(0, ix - core_half), min(nx, ix + core_half + 1)
        wy0, wy1 = max(0, iy - rmax), min(ny, iy + rmax + 1)
        wx0, wx1 = max(0, ix - rmax), min(nx, ix + rmax + 1)
        if cy1 <= cy0 or cx1 <= cx0 or wy1 <= wy0 or wx1 <= wx0:
            return np.nan
        ring = work[wy0:wy1, wx0:wx1][
            in_ring[wy0 - (iy - rmax):wy1 - (iy - rmax),
                    wx0 - (ix - rmax):wx1 - (ix - rmax)]]
        ring = ring[np.isfinite(ring)]
        if len(ring) < min_bkg_px:
            return np.nan
        core = work[cy0:cy1, cx0:cx1].astype(float)
        u = np.asarray(stamp_at(cx0, cx1, cy0, cy1, 1.0, x0, y0), dtype=float)
        ok = np.isfinite(core) & np.isfinite(u)
        if int(ok.sum()) < min_core_px:
            return np.nan
        denom = float(np.sum(u[ok] ** 2))
        if not denom > 0:
            return np.nan
        return float(np.sum((core[ok] - np.median(ring)) * u[ok]) / denom)

    amp = np.array([amplitude(k) for k in range(len(xs))])
    hit = np.nonzero(np.isfinite(amp) & (flux > 0)
                     & (amp < -(1.0 - min_frac) * flux))[0]
    corr = np.zeros(len(xs))
    n_corrected = 0
    for k in hit[np.argsort(amp[hit])]:
        a = amplitude(k)
        if not (np.isfinite(a) and a < -(1.0 - min_frac) * flux[k]):
            continue
        c = max(a, -flux[k])
        corr[k] = c
        n_corrected += 1
        x0, y0 = xs[k], ys[k]
        ix, iy = int(round(x0)), int(round(y0))
        y_lo = max(0, iy - psf_h // 2)
        y_hi = min(ny, iy - psf_h // 2 + psf_h)
        x_lo = max(0, ix - psf_w // 2)
        x_hi = min(nx, ix - psf_w // 2 + psf_w)
        if y_hi > y_lo and x_hi > x_lo:
            work[y_lo:y_hi, x_lo:x_hi] -= np.asarray(
                stamp_at(x_lo, x_hi, y_lo, y_hi, c, x0, y0), dtype=np.float32)
    return corr, n_corrected


def build_mergedcat_residuals(cut_bp, basepath, merged_cat_path, filtername,
                              proposal_id, field, module, options,
                              overlapping_frames, iteration_label, kinds,
                              pupil='clear', psf_shape=(21, 21),
                              satstar_label=None, satstar_cover_thresh=10.0,
                              write_model_i2d=True, perframe_record=None):
    """Build residual i2d mosaics from the VETTED MERGED catalog (cutout path).

    The per-frame RAW residuals subtract every fitted source, including spurious
    detections that eat into extended emission.  The merged catalog drops those
    (quality cuts + cross-frame vetting), so a residual rendered from it shows
    the extended emission the raw residual over-subtracts.

    Construction is exact and cheap: the saved per-frame raw residual + raw model
    recover ``data_for_residual`` (= original data minus satstar, exactly as the
    fitter saw it); we re-render the model from the merged catalog (projected onto
    each frame, with the same cutout-re-origined PSF) and subtract.  No data /
    satstar reload, no re-fit.

    ``satstar_label`` (manual-path phase token, e.g. ``'m12'``/``'m3'``): when
    given, the per-frame saturated-star MODEL for that phase is added back into
    the merged-catalog MODEL mosaic *for display only* -- so the model image
    shows the saturated stars alongside the fitted point sources.  The RESIDUAL
    is unaffected (it already has the satstar model subtracted via ``base``).

    ``perframe_record``: a list.  When given, one entry per frame and kind is
    appended -- ``{'frame', 'kind', 'raw': [resid, model], 'rendered': [resid,
    model]}`` -- naming the exact per-frame files this build read and wrote.
    The phase barrier's in-run cleanup deletes from this record and nothing
    else (``retention.write_perframe_ledger``).
    """
    from astropy.nddata import NDData as _NDData
    merged = Table.read(merged_cat_path)
    # Drop saturated-star rows: ``base`` (= data_for_residual) already has the
    # per-frame satstar MODEL subtracted, and merge_individual_frames'
    # replace_saturated() re-inserts those stars (replaced_saturated=True) with
    # the satstar flux.  Rendering them here would subtract them a SECOND time
    # (and with the wrong, non-saturated PSF).  Exclude them so the merged-cat
    # residual treats satstars exactly like the raw residual does (once, via the
    # satstar model in base).
    fcol = 'flux_fit' if 'flux_fit' in merged.colnames else 'flux'
    if 'skycoord' in merged.colnames:
        _all_sc = SkyCoord(merged['skycoord'])
    else:
        _all_sc = SkyCoord(merged['ra'], merged['dec'], unit='deg')
    _all_flux = np.asarray(merged[fcol], dtype=float)
    # Saturated stars are already subtracted from ``base`` by the satstar model
    # -- but only in the frames where they were actually saturated.  Keep them
    # separate and decide per frame: covered by that frame's satstar model ->
    # skip, otherwise render as an ordinary point source.
    if 'replaced_saturated' in merged.colnames:
        _satrow = np.asarray(merged['replaced_saturated'], dtype=bool)
    else:
        _satrow = np.zeros(len(merged), dtype=bool)
    msc = _all_sc[~_satrow]
    mflux = _all_flux[~_satrow]
    sat_sc = _all_sc[_satrow]
    sat_flux = _all_flux[_satrow]
    if 'nmatch' in merged.colnames:
        mnmatch = np.ma.filled(np.ma.asarray(merged['nmatch']).astype(float),
                               np.nan)[~_satrow]
    else:
        mnmatch = None
    print(f"mergedcat: {int((~_satrow).sum())} unsaturated + {int(_satrow.sum())} "
          f"saturated rows; saturated rendered per-frame ONLY where this frame's "
          f"satstar model does not cover them (thresh={satstar_cover_thresh})",
          flush=True)

    pipeline_dir = f'{cut_bp}/{filtername}/pipeline'
    inst_token = _inst_token(filtername)

    # Load the PSF grid once (obsdate/instrument from the first frame).  Cutout
    # runs read the cropped copy; full-frame runs read the original frame.
    if getattr(options, 'cutout_region', ''):
        first_cut = os.path.join(
            pipeline_dir,
            os.path.basename(overlapping_frames[0]).replace(
                '.fits', f"_cutout_{_cutout_label_for(options)}.fits"))
    else:
        first_cut = overlapping_frames[0]
    fh, im1, _d, _w, _e, instrument, telescope, obsdate = load_data(first_cut)
    fh.close()
    # Seconds, before the PSF grid is built.  The OPD a run needs is chosen by
    # obsdate inside load_wss_opd_by_date, so there is no static manifest to
    # check -- doing the lookup IS the check.  gc2211 o050 spent 1 h 21 m and a
    # PASSED astrometry checkpoint before discovering one absent file (#346).
    psf_preflight.preflight_psf_data(instrument, filtername, obsdate)
    render_grids = _render_psf_grids(filtername, proposal_id, field, options,
                                     obsdate, basepath, instrument)
    grid = render_grids(frame_identity(overlapping_frames[0], field=field)[3])
    # FWHM-scale the render stamp so broad MIRI long-wavelength PSFs are not
    # clipped (see _resolve_render_psf_shape).  Falls back to the (21,21) default
    # for NIRCam / short-MIRI and if the FWHM lookup fails.
    from jwst_gc_pipeline.reduction.filtering import get_fwhm as _get_fwhm
    _fwhm_pix = None
    try:
        _hdr = fits.getheader(first_cut)
        _, _fwhm_pix = _get_fwhm(_hdr)
    except (KeyError, IndexError, FileNotFoundError, OSError):
        _fwhm_pix = None
    _new_shape = _resolve_render_psf_shape(_fwhm_pix, grid, default=psf_shape)
    if tuple(_new_shape) != tuple(psf_shape):
        print(f"mergedcat render psf_shape {tuple(psf_shape)} -> {tuple(_new_shape)} "
              f"(filter {filtername}, FWHM {_fwhm_pix:.1f}px detector)", flush=True)
    psf_shape = _new_shape
    half_h, half_w = int(psf_shape[0]) // 2, int(psf_shape[1]) // 2

    # satstar-model suffix matching _prepare_frame_for_photometry's
    # ``satstar_file_suffix`` (manual path); used to add the saturated-star model
    # back into the MODEL mosaic for display (never the residual).
    sat_suffix = (_bgsub_token(options) + _iteration_token(satstar_label)
                  if satstar_label is not None else None)
    # per-frame cover test for replaced_saturated rows (_satstar_render_covered)
    _cover_mode = _mergedcat_satstar_cover_mode(filtername)
    _cover_radius_px = None
    if _cover_mode == 'accepted':
        _cover_radius_px = (_mergedcat_satstar_cover_radius_fwhm()
                            * float(_fwhm_pix if _fwhm_pix else 2.0))
    print(f"mergedcat: satstar cover test = {_cover_mode}"
          + (f" (accepted fit of the frame within {_cover_radius_px:.2f} px)"
             if _cover_mode == 'accepted' else '')
          + (f" (the accepted rule is NIRCam-only; {filtername} is MIRI)"
             if _cover_mode != _mergedcat_satstar_cover_mode() else ''), flush=True)
    # SNOWBALL VETO (opt-in, SATSTAR_SNOWBALL_VETO_FRAC): a vetoed satstar row
    # is a cosmic-ray snowball, so its fit is taken out of the satstar model of
    # every frame that has it (_snowball_satstar_addback): its share of the
    # model goes back into the render base, and it no longer covers a
    # replaced_saturated row.  Without this the landing exposure keeps
    # subtracting the snowball fit and leaves a crater at the snowball.
    _snow_sky = (_snowball_vetoed_sky(cut_bp, filtername, proposal_id, field,
                                      getattr(options, 'target', None),
                                      iteration_label, overlapping_frames)
                 if sat_suffix is not None else None)
    if _snow_sky is not None:
        from jwst_gc_pipeline.photometry.satstar_snowball_veto import ENV_FRAC
        print(f"mergedcat: snowball veto ({ENV_FRAC}): {len(_snow_sky)} vetoed "
              f"satstar row(s); their fits are left out of the per-frame "
              f"satstar model", flush=True)

    # Uncovered saturated rows no frame's data support (_satrow_supported_flux);
    # off by default.  MIRI renders its uncovered satstars through the flat-top
    # path instead.
    _satrow_min = (_satrow_support_min()
                   if _instrument_from_filter(filtername) != 'MIRI' else 0.0)
    if _satrow_min > 0:
        print(f"mergedcat: an uncovered saturated row is rendered at the flux "
              f"a frame's data show where that is < {_satrow_min:g} of the "
              f"merged flux (MERGE_SATROW_DATA_SUPPORT_MIN)", flush=True)

    # Rows a frame's own residual does not support (_resid_supported_shrink);
    # off by default.
    _resid_min, _resid_nmax = (_row_resid_support_params()
                               if _instrument_from_filter(filtername) != 'MIRI'
                               else (0.0, 1))
    if _resid_min > 0:
        print(f"mergedcat: a row is rendered at the flux a frame's residual "
              f"supports where that is < {_resid_min:g} of the merged flux "
              f"(MERGE_ROW_RESID_SUPPORT_MIN); tested: uncovered saturated "
              f"rows"
              + (f" and ordinary rows matched in <= {_resid_nmax} frame "
                 f"catalogs (MERGE_ROW_RESID_NMATCH_MAX)" if mnmatch is not None
                 else "; the merged catalog has no nmatch column, so no "
                      "ordinary row is tested"), flush=True)

    # Blank the saturated footprints of the consolidated satstar catalog in the
    # residual i2d (residual_footprint_mask); off by default, and in the passes
    # of MERGEDCAT_FOOTPRINT_MASK_PASSES (m7) when on.  Read here so a typo in a
    # variable fails before the renders, not after them.
    _fp_kfac, _fp_margin = _residual_footprint_mask.mask_params(filtername)
    _fp_ring_flux, _fp_ring_px = _residual_footprint_mask.ring_params()
    _fp_ring2_flux, _fp_ring2_px = _residual_footprint_mask.ring2_params()
    _fp_need_flux = _fp_ring_flux is not None or _fp_ring2_flux is not None
    _fp_rej_on = _residual_footprint_mask.rejected_enabled()
    _fp_dq_px, _fp_dq_min = _residual_footprint_mask.dqsat_params()
    _fp_edge_px = _residual_footprint_mask.edge_params()
    _fp_unfit_r, _fp_unfit_flux = _residual_footprint_mask.unfit_params(filtername)
    _fp_on = _residual_footprint_mask.applies_to(iteration_label, filtername)
    _fp_kfac_set = _residual_footprint_mask.kfac_values()
    if isinstance(_fp_kfac_set, dict):
        print(f"mergedcat: {_residual_footprint_mask.ENV_KFAC} "
              + ','.join(f"{band}={value:g}" for band, value in _fp_kfac_set.items())
              + f": {filtername} uses {_fp_kfac:g}"
              + ("" if str(filtername).strip().upper() in _fp_kfac_set
                 else " (no pair names it: the mask is off)"), flush=True)
    if _fp_kfac > 0:
        _fp_unfit_set = _residual_footprint_mask.unfit_switch_values()
        if isinstance(_fp_unfit_set, dict):
            print(f"mergedcat: {_residual_footprint_mask.ENV_UNFIT} "
                  + ','.join(f"{band}={int(value)}"
                             for band, value in _fp_unfit_set.items())
                  + f": the unfit-rejected discs are {'on' if _fp_unfit_r > 0 else 'off'}"
                  + f" for {filtername}"
                  + ("" if str(filtername).strip().upper() in _fp_unfit_set
                     else " (no pair names it)"), flush=True)
    if _fp_on:
        print(f"mergedcat: the {iteration_label} residual i2d is NaN inside "
              f"{_fp_kfac:g} x the saturated-area radius + {_fp_margin:g} px of "
              f"every consolidated satstar row "
              f"({_residual_footprint_mask.ENV_KFAC}, "
              f"{_residual_footprint_mask.ENV_MARGIN})"
              + (f", and inside at least {_fp_ring_px:g} px of every row with "
                 f"flux_fit >= {_fp_ring_flux:g} "
                 f"({_residual_footprint_mask.ENV_RING_FLUX_MIN}, "
                 f"{_residual_footprint_mask.ENV_RING_RADIUS_PX})"
                 if _fp_ring_flux is not None else "")
              + (f", and inside at least {_fp_ring2_px:g} px of every row with "
                 f"flux_fit >= {_fp_ring2_flux:g} "
                 f"({_residual_footprint_mask.ENV_RING2_FLUX_MIN}, "
                 f"{_residual_footprint_mask.ENV_RING2_RADIUS_PX})"
                 if _fp_ring2_flux is not None else "")
              + (f", and of every gate-rejected satstar fit flagged "
                 f"{_residual_footprint_mask.MASKABLE_COLUMN} "
                 f"({_residual_footprint_mask.ENV_REJECTED})"
                 if _fp_rej_on else ""), flush=True)
    elif _fp_kfac > 0:
        print(f"mergedcat: {_residual_footprint_mask.ENV_KFAC} is set, but pass "
              f"{iteration_label} is not in {_residual_footprint_mask.ENV_PASSES} "
              f"({', '.join(_residual_footprint_mask.mask_passes())}); the "
              f"residual i2d is not masked", flush=True)
    if _fp_on and _fp_dq_px > 0:
        print(f"mergedcat: the {iteration_label} residual i2d is also NaN within "
              f"{_fp_dq_px:g} px of every mosaic pixel that a DQ_SATURATED "
              f"component of >= {_fp_dq_min} detector px of a resampled frame "
              f"falls on ({_residual_footprint_mask.ENV_DQSAT_PX}, "
              f"{_residual_footprint_mask.ENV_DQSAT_MIN_PX})", flush=True)
    if _fp_on and _fp_edge_px > 0:
        print(f"mergedcat: the {iteration_label} residual i2d is also NaN within "
              f"{_fp_edge_px:g} px of the edge of the data footprint "
              f"({_residual_footprint_mask.ENV_EDGE_PX})", flush=True)
    # The rejected fits are read once, before the renders: a missing column (the
    # satstar stage ran without SATSTAR_SIDELOBE_MASK_FRAC_MIN) is then in the
    # log before the long part, and the mask keeps the consolidated rows only.
    _fp_rejected = None
    if _fp_on and _fp_rej_on:
        try:
            _fp_rejected = _residual_footprint_mask.read_maskable_rejected(
                cut_bp, filtername, proposal_id, field,
                target=getattr(options, 'target', None), phase=iteration_label,
                frames=overlapping_frames, need_flux=_fp_need_flux)
            print(f"mergedcat: {len(_fp_rejected)} gate-rejected satstar fit(s) "
                  f"flagged {_residual_footprint_mask.MASKABLE_COLUMN} for the "
                  f"{iteration_label} footprint mask", flush=True)
        except (OSError, ValueError) as _e:
            print(f"WARNING mergedcat: resid i2d footprint mask: the "
                  f"gate-rejected satstar fits are skipped: {_e}", flush=True)
    # The stars whose satstar fits the gates rejected and that no model row
    # covers: found once, before the renders, for the same reason.
    _fp_unfit = None
    if _fp_on and _fp_unfit_r > 0:
        try:
            _fp_unfit = _residual_footprint_mask.read_unfit_rejected(
                cut_bp, filtername, proposal_id, field, _all_sc,
                target=getattr(options, 'target', None), phase=iteration_label,
                frames=overlapping_frames, flux_min=_fp_unfit_flux)
            print(f"mergedcat: the {iteration_label} residual i2d is also NaN within "
                  f"{_fp_unfit_r:g} arcsec of {len(_fp_unfit)} star(s) whose satstar "
                  f"fits the gates rejected, with flux_fit >= {_fp_unfit_flux:g} and "
                  f"no consolidated satstar row or catalog row within "
                  f"{_residual_footprint_mask.UNFIT_MATCH_ARCSEC:g} arcsec "
                  f"({_fp_unfit.meta['n_groups']} rejected stars: "
                  f"{_fp_unfit.meta['n_modelled']} modelled, "
                  f"{_fp_unfit.meta['n_below_flux']} fainter) "
                  f"({_residual_footprint_mask.ENV_UNFIT}, "
                  f"{_residual_footprint_mask.ENV_UNFIT_RADIUS}, "
                  f"{_residual_footprint_mask.ENV_UNFIT_FLUX_MIN})", flush=True)
        except (OSError, ValueError) as _e:
            print(f"WARNING mergedcat: resid i2d unfit-rejected discs skipped: {_e}",
                  flush=True)

    written = {k: [] for k in kinds}
    written_model = {k: [] for k in kinds}
    # m3..m7 per-frame products carry this label (naming.perframe_label_token)
    _label_ = perframe_label_token(iteration_label, module)

    # Per-frame renders are independent, so they can run on threads (shared
    # read-only PSF grid + catalog, no pickling).  Datamodel writes go under
    # _save_lock.  Expect a few x, not linear: the render loop holds the GIL.
    # Opt-in via --mergedcat-render-threads (default 1 = serial), deliberately
    # NOT --parallel-workers, which every production sbatch already sets.
    # Frame stems must be unique or two threads write the same file.
    _render_threads = max(1, int(getattr(options, 'mergedcat_render_threads', 1) or 1))
    # --mergedcat-render-procs forks N processes instead (frame_pool, #1230),
    # which the FITPACK lock and the GIL do not serialize: each child inherits
    # the grids, catalog and options, writes its frames' files, and returns
    # their paths.
    _render_procs = max(1, int(getattr(options, 'mergedcat_render_procs', 1) or 1))
    import threading as _threading
    _save_lock = _threading.Lock()
    # Single-exposure transients (env SINGLE_EXPOSURE_EVENT_MASK, off by default):
    # the pixels of each frame's fitter input that only that frame sees, the counts
    # that only one integration of a frame holds (env SINGLE_EXPOSURE_EVENT_RAMP,
    # off by default), the extreme negative pixels (env NEGATIVE_PIXEL_MASK_NSIGMA,
    # off by default) and the isolated one-pixel positive spikes (env
    # POSITIVE_SPIKE_MASK_MIN_EXCESS,
    # off by default).
    # They are written into the per-frame residual's DQ as DO_NOT_USE, so the
    # residual mosaic does not carry them (see single_exposure_events).
    _event_bad = _event_masks_by_frame(overlapping_frames, pipeline_dir, options)

    def _render_frame(orig):
        _result = {}
        origin = _cutout_origin(orig, options)
        if origin is None:
            return _result
        x0, y0 = origin
        # the per-frame satstar model sits next to the FITTER INPUT (the cutout
        # crop for cutout runs, the original frame full-frame), same pixel grid
        # as the per-frame residual/model
        satstar_sm = None
        acc_xy = None
        _snow_add = None
        if sat_suffix is not None:
            if getattr(options, 'cutout_region', ''):
                _fitter_in = os.path.join(
                    pipeline_dir, os.path.basename(orig).replace(
                        '.fits', f"_cutout_{_cutout_label_for(options)}.fits"))
            else:
                _fitter_in = orig
            # under 'accepted', acc_xy = this frame's accepted satstar fits: a
            # replaced_saturated row counts as covered only where the frame's
            # own satstar pass fitted it (_satstar_render_covered)
            satstar_sm, acc_xy = _load_frame_satstar_cover(
                _fitter_in, sat_suffix, _cover_mode)
            if _snow_sky is not None and len(_snow_sky) and satstar_sm is not None:
                _scp = _frame_satstar_catalog_path(_fitter_in, sat_suffix)
                if _scp is not None:
                    _snow_add, _snow_fit = _snowball_satstar_addback(
                        satstar_sm, Table.read(_scp, format='fits'), _snow_sky)
                    if _snow_add is not None:
                        satstar_sm = satstar_sm - _snow_add
                        if acc_xy is not None and len(acc_xy) == len(_snow_fit):
                            acc_xy = acc_xy[~_snow_fit]
                        print(f"mergedcat: {os.path.basename(orig)}: "
                              f"{int(_snow_fit.sum())} snowball-vetoed satstar "
                              f"fit(s) left out of the satstar model "
                              f"(sum added back {float(np.nansum(_snow_add)):.4g})",
                              flush=True)
            if _cover_mode == 'accepted' and satstar_sm is not None:
                # no usable satstar catalog: this frame keeps the
                # model-threshold test (counted in the summary line below)
                _result[_COVER_FALLBACK_KEY] = acc_xy is None
        bn = os.path.basename(orig)
        # JOINT multi-obs runs (field like '002-998'): the per-frame products fold
        # the observation number into vgroup_id (cataloging.py do_photometry frame
        # loop) so two obs that share a visit+vgroup+exposure (e.g. sgrb2 obs998's
        # redo reused obs002's tile 02101) don't collide.  `frame_identity` does
        # that fold given the field, so the raw per-frame residual/model are FOUND
        # (else this build aborts with "missing raw basic products").  Single-obs
        # runs (no '-') unchanged.
        #
        # Per-frame products are named by the actual DETECTOR (the manual path
        # writes them per-detector to avoid SW filename collisions); use it in the
        # stem so the raw residual/model are found and the mergedcat per-frame
        # products are written per-detector too.  The FINAL coadded mosaic below
        # keeps the requested ``module`` (merged-module) name.
        (visit_id, vgroup_id, exposure_id,
         frame_detector) = frame_identity(orig, field=field)
        # Render with this frame's own detector grid -- the one its fit used
        # (_RenderPSFGrids) -- re-origined to cutout pixel coords.
        fgrid = render_grids(frame_detector)
        shifted_xy = [(gx - x0, gy - y0) for (gx, gy) in fgrid.grid_xypos]
        rg = type(fgrid)(_NDData(np.asarray(fgrid.data),
                                 meta={'grid_xypos': shifted_xy,
                                       'oversampling': fgrid.oversampling}))
        (visitid_, vgroupid_, exposure_, desat, bgsub,
         epsf_, blur_, group_, iter_) = _predict_output_tokens(
            options, visit_id, vgroup_id, exposure_id, iteration_label)
        for kind in kinds:
            legacy_stem = (
                f'{pipeline_dir}/{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_'
                f'{pupil}-{filtername.lower()}-{frame_detector}{visitid_}{vgroupid_}'
                f'{exposure_}{desat}{bgsub}{epsf_}{blur_}{group_}{iter_}'
                f'_daophot_{kind}')
            # m3..m7: this label's own raw pair (``_lbl{module}``), else the
            # legacy untokened pair (fitted before the token; counted in the
            # summary line).  The renders are this label's either way, so
            # they always carry the token.
            stem = legacy_stem + _label_
            raw_resid = f'{stem}_residual.fits'
            raw_model = f'{stem}_model.fits'
            if _label_:
                _legacy_raw = False
                if not (os.path.exists(raw_resid) and os.path.exists(raw_model)):
                    _leg_resid = f'{legacy_stem}_residual.fits'
                    _leg_model = f'{legacy_stem}_model.fits'
                    if (os.path.exists(_leg_resid)
                            and os.path.exists(_leg_model)):
                        raw_resid, raw_model = _leg_resid, _leg_model
                        _legacy_raw = True
                _result[_LABEL_FALLBACK_KEY] = (
                    _result.get(_LABEL_FALLBACK_KEY, False) or _legacy_raw)
            if not (os.path.exists(raw_resid) and os.path.exists(raw_model)):
                # This frame is one of the successfully-fit overlapping frames, so
                # its per-frame residual+model MUST exist.  Missing products would
                # silently drop the frame from the residual/model mosaic, punching
                # a hole in the "final" image -- never acceptable.  Hard-crash.
                raise FileNotFoundError(
                    f"mergedcat: missing raw {kind} products for {bn} "
                    f"(expected {os.path.basename(raw_resid)} + "
                    f"{os.path.basename(raw_model)} in {pipeline_dir}).  This frame "
                    f"was fit successfully, so its per-frame products must exist; a "
                    f"missing one would punch a hole in the {kind} mosaic.  Aborting.")
            with fits.open(raw_resid) as h:
                ww = frame_wcs(h)
                base = h['SCI'].data.astype(float)
            with fits.open(raw_model) as h:
                base = base + h['SCI'].data.astype(float)  # = data_for_residual
            if _snow_add is not None and _snow_add.shape == base.shape:
                # data_for_residual has the whole satstar model subtracted; give
                # back the share of the snowball-vetoed fits
                base = base + _snow_add
            xx, yy = ww.world_to_pixel(msc)
            ny, nx = base.shape
            keep = (np.isfinite(xx) & np.isfinite(yy) & np.isfinite(mflux)
                    & (xx > -half_w) & (xx < nx + half_w)
                    & (yy > -half_h) & (yy < ny + half_h))
            kx = np.asarray(xx)[keep]
            ky = np.asarray(yy)[keep]
            kf = np.asarray(mflux)[keep]
            kn = None if mnmatch is None else np.asarray(mnmatch)[keep]
            # BRIGHT / faint split (MIRI, gated by MERGE_SATSTAR_RENDER_CAP).  A very
            # bright star's broad near-saturation core is mis-fit by the peaked
            # STPSF -- over-predicted (a pedestal-gouging hole) or under-predicted
            # (a +110 shoulder ring at r3-9; cloudc F2550W B).  Flat-top these
            # against the data (below).  A star is "bright" when its rendered PEAK
            # (flux * unit-PSF peak) exceeds MERGE_BRIGHT_FLATTOP_MULT (default 1.0)
            # x the local background pedestal -- self-calibrating across filters.
            _do_bright = (_instrument_from_filter(filtername) == 'MIRI'
                          and int(os.environ.get('MERGE_SATSTAR_RENDER_CAP', 0)))
            bright_nonsat = np.zeros(len(kf), dtype=bool)
            if _do_bright and len(kf):
                _unit = _render_model_from_table(
                    Table({'x_fit': [nx / 2.0], 'y_fit': [ny / 2.0],
                           'flux_fit': [1.0]}), rg, base.shape, psf_shape)
                _pk = float(np.nanmax(_unit)) if np.isfinite(_unit).any() else 0.0
                _ped = (float(np.nanmedian(base[np.isfinite(base)]))
                        if np.isfinite(base).any() else 0.0)
                _bmult = float(os.environ.get('MERGE_BRIGHT_FLATTOP_MULT', 1.0))
                if _pk > 0 and _ped > 0:
                    bright_nonsat = (kf * _pk) > (_bmult * _ped)
            faint = ~bright_nonsat
            rx = list(kx[faint]); ry = list(ky[faint]); rf = list(kf[faint])
            # bright non-saturated rows -> flat-topped with the saturated group
            bx = list(kx[bright_nonsat]); by = list(ky[bright_nonsat])
            bf = list(kf[bright_nonsat])
            rn = None if kn is None else kn[faint]
            # Render only the saturated stars this frame's satstar model does not
            # already cover (covered = the model has a real peak there).  They go
            # in their own arrays so the model can be capped to the data below:
            # the merged flux is saturation-clipped and over-predicts the star in
            # frames where it was not saturated, gouging a hole in the background.
            srx, sry, srf = [], [], []
            if len(sat_sc):
                sxx, syy = ww.world_to_pixel(sat_sc)
                sxx = np.asarray(sxx, dtype=float)
                syy = np.asarray(syy, dtype=float)
                _ri, n_wing = _uncovered_satstar_rows(
                    sxx, syy, sat_flux, satstar_sm, satstar_cover_thresh,
                    (ny, nx), half_w, half_h, acc_xy=acc_xy,
                    cover_radius_px=_cover_radius_px)
                for k in _ri:
                    srx.append(float(sxx[k])); sry.append(float(syy[k]))
                    srf.append(float(sat_flux[k]))
                if srx:
                    print(f"mergedcat {kind} {os.path.basename(orig)}: rendering "
                          f"{len(srx)} saturated stars NOT covered by this "
                          f"frame's satstar model (would otherwise stay in the "
                          f"residual)"
                          + (f"; {n_wing} of them sit on satstar-model flux > "
                             f"{satstar_cover_thresh:g} with no accepted fit of "
                             f"this frame within {_cover_radius_px:.1f} px "
                             f"(neighbour wing)" if n_wing else ''), flush=True)
            if srx and _satrow_min > 0:
                _sf, _n_cut = _satrow_supported_flux(
                    base, srx, sry, srf, stamp_function(rg), _satrow_min)
                srf = list(_sf)
                if _n_cut:
                    print(f"mergedcat {kind} {os.path.basename(orig)}: {_n_cut} "
                          f"of {len(srx)} uncovered saturated rows rendered at "
                          f"the flux this frame's data show (< "
                          f"{_satrow_min:g} of the merged flux)", flush=True)
            tbl = Table({'x_fit': np.asarray(rx, dtype=float),
                         'y_fit': np.asarray(ry, dtype=float),
                         'flux_fit': np.asarray(rf, dtype=float)})
            mc_model = _render_model_from_table(tbl, rg, base.shape, psf_shape)
            # BRIGHT group = bright non-saturated rows + uncovered saturated stars.
            # Render them and FLAT-TOP against the above-pedestal data over a
            # core+shoulder mask (radius k*FWHM): the cap stops a peaked/over-flux
            # model gouging the MIRI thermal pedestal (over-prediction hole), and
            # the core fill raises an under-predicted broad core to the data ->
            # residual = bg (flat).  MIRI-only; env-gated MERGE_SATSTAR_RENDER_CAP.
            gx = bx + srx; gy = by + sry; gf = bf + srf
            if _do_bright and gx:
                gtbl = Table({'x_fit': np.asarray(gx, dtype=float),
                              'y_fit': np.asarray(gy, dtype=float),
                              'flux_fit': np.asarray(gf, dtype=float)})
                mc_bright = _render_model_from_table(gtbl, rg, base.shape, psf_shape)
                _bgbox = int(max(15, round(6 * (_fwhm_pix or 3.0))))
                # core+shoulder mask: union of disks R = k*FWHM around bright stars
                _kfw = float(os.environ.get('MERGE_BRIGHT_FLATTOP_SHOULDER_FWHM', 1.5))
                _R = max(3.0, _kfw * (_fwhm_pix or 3.0))
                _yg, _xg = np.mgrid[0:ny, 0:nx]
                core_mask = np.zeros((ny, nx), dtype=bool)
                for _px, _py in zip(gx, gy):
                    if -_R < _px < nx + _R and -_R < _py < ny + _R:
                        core_mask |= (np.hypot(_xg - _px, _yg - _py) <= _R)
                mc_bright = _cap_render_to_pedestal(mc_bright, base, _bgbox,
                                                    core_mask=core_mask)
                mc_model = mc_model + mc_bright
                print(f"  [miri bright flat-top] flat-topped {len(bx)} bright + "
                      f"{len(srx)} uncovered-satstar renders to the data "
                      f"(R={_R:.0f}px, bgbox={_bgbox})", flush=True)
            elif srx:
                # flat-top disabled (or non-MIRI): render uncovered satstars at
                # merged flux as before (bright_nonsat is empty when disabled).
                stbl = Table({'x_fit': np.asarray(srx, dtype=float),
                              'y_fit': np.asarray(sry, dtype=float),
                              'flux_fit': np.asarray(srf, dtype=float)})
                mc_model = mc_model + _render_model_from_table(
                    stbl, rg, base.shape, psf_shape)
            if _resid_min > 0:
                # rows this frame's residual shows are over-subtracted: the
                # uncovered saturated rows and the single-detection rows are
                # drawn at the merged flux in every frame but that flux is
                # the detecting frame's
                _stamp_at = stamp_function(rg)
                _unit_pk = float(np.nanmax(_stamp_at(
                    0, psf_shape[1], 0, psf_shape[0], 1.0,
                    psf_shape[1] // 2, psf_shape[0] // 2)))
                _pick = (np.nonzero(rn <= _resid_nmax)[0] if rn is not None
                         else np.zeros(0, dtype=int))
                _cx = np.concatenate([np.asarray(rx, dtype=float)[_pick],
                                      np.asarray(srx, dtype=float)])
                _cy = np.concatenate([np.asarray(ry, dtype=float)[_pick],
                                      np.asarray(sry, dtype=float)])
                _cf = np.concatenate([np.asarray(rf, dtype=float)[_pick],
                                      np.asarray(srf, dtype=float)])
                _big = _cf * _unit_pk >= _RESID_SHRINK_MIN_PEAK
                _cx, _cy, _cf = _cx[_big], _cy[_big], _cf[_big]
                _corr, _n_fix = _resid_supported_shrink(
                    base - mc_model, _cx, _cy, _cf, _stamp_at, psf_shape,
                    _resid_min)
                if _n_fix:
                    _fix = _corr < 0
                    mc_model = mc_model + _render_model_from_table(
                        Table({'x_fit': _cx[_fix], 'y_fit': _cy[_fix],
                               'flux_fit': _corr[_fix]}),
                        rg, base.shape, psf_shape)
                print(f"mergedcat {kind} {os.path.basename(orig)}: "
                      f"{_n_fix} of {len(_cx)} tested rows rendered at the "
                      f"flux this frame's residual supports (< "
                      f"{_resid_min:g} of the merged flux)", flush=True)
            # What the two QA images must contain (test_residual_model_policy.py):
            #   residual  = background only, no stars.  base - mc_model, where
            #               base already has the satstars subtracted, so the
            #               subtracted model must EXCLUDE them.
            #   model i2d = stars only, no background: mc_model + satstar_sm, so
            #               the written model must INCLUDE them.
            mc_resid = (base - mc_model).astype('float32')   # residual: bg only (no stars)
            # MIRI: NaN out over-subtraction pits so the iterative background
            # never sees them.  An over-bright satstar model digs deep negative
            # holes both at the saturated core and out in the unsaturated wings,
            # so key on "deeply negative" rather than on the SATURATED DQ bit
            # (which misses every wing pit), then dilate to fill the basin.
            # Positive residual is kept -- a pit must be < 0.
            if _instrument_from_filter(filtername) == 'MIRI':
                try:
                    _fin = np.isfinite(mc_resid)
                    if _fin.any():
                        _med = np.nanmedian(mc_resid[_fin])
                        _nmad = 1.4826 * np.nanmedian(
                            np.abs(mc_resid[_fin] - _med)) + 1e-6
                        _k = float(os.environ.get('MIRI_RESID_PIT_NMAD', 15.0))
                        # over-subtraction pit: deeply negative below the bg
                        _pit = _fin & (mc_resid < _med - _k * _nmad) & (mc_resid < 0)
                        # legacy: saturated-core pits at a gentler threshold
                        with fits.open(orig) as _oh:
                            _onames = [h.name for h in _oh]
                            _dq = _oh['DQ'].data if 'DQ' in _onames else None
                        if _dq is not None and _dq.shape == mc_resid.shape:
                            _satmask = (_dq.astype(np.int64) & 2) > 0
                            _pit = _pit | (_satmask
                                           & (mc_resid < _med - 10.0 * _nmad)
                                           & (mc_resid < 0))
                        from scipy.ndimage import binary_dilation as _bd
                        _pit = _bd(_pit, iterations=int(
                            os.environ.get('MIRI_RESID_PIT_DILATE', 2)))
                        mc_resid[_pit] = np.nan
                        print(f"  [miri resid] NaN'd {int(_pit.sum())} over-sub pit "
                              f"px (deep-negative + sat-core; med={_med:.0f} "
                              f"nmad={_nmad:.0f})", flush=True)
                except (OSError, ValueError) as _dqex:
                    print(f"mergedcat: pit NaN-mask skipped for "
                          f"{os.path.basename(orig)}: {_dqex}", flush=True)
            mc_model_display = mc_model.astype('float32')     # i2d model: stars, no bg
            if satstar_sm is not None and satstar_sm.shape == mc_model.shape:
                mc_model_display = mc_model_display + satstar_sm
            out_resid = f'{stem}_mergedcat_residual.fits'
            out_model = f'{stem}_mergedcat_model.fits'
            with _save_lock:
                # the keyword only when this frame carries an event: the default
                # (switch off) call is the one every run made before it existed
                _bad_kw = ({'bad_mask': _event_bad[orig]} if orig in _event_bad
                           else {})
                save_residual_datamodel(raw_resid, out_resid, mc_resid, **_bad_kw)
                save_residual_datamodel(raw_model, out_model, mc_model_display,
                                        clear_dq=True)
            _result[kind] = (out_resid, out_model, raw_resid, raw_model)
        return _result

    if _render_procs > 1 and len(overlapping_frames) > 1:
        # Load every detector's grid before the fork, so the children share
        # the parent's copy instead of each loading its own.
        for _orig in overlapping_frames:
            render_grids(frame_identity(_orig, field=field)[3])
        print(f"mergedcat: rendering {len(overlapping_frames)} frames across "
              f"{min(_render_procs, len(overlapping_frames))} processes "
              f"(--mergedcat-render-procs"
              + (f"; --mergedcat-render-threads={_render_threads} unused"
                 if _render_threads > 1 else '') + ")", flush=True)
    elif _render_threads > 1 and len(overlapping_frames) > 1:
        print(f"mergedcat: rendering {len(overlapping_frames)} frames across "
              f"{min(_render_threads, len(overlapping_frames))} threads "
              f"(--mergedcat-render-threads)", flush=True)
    _frame_results = _run_frame_renders(overlapping_frames, _render_frame,
                                        _render_threads, _render_procs)
    # Accumulate in frame order so the resample input lists are deterministic
    # (identical to the pre-parallel serial append order).
    _n_cover_acc = _n_cover_fallback = 0
    _n_label_legacy = _n_label_own = 0
    for _orig, _res in zip(overlapping_frames, _frame_results):
        _lfb = _res.pop(_LABEL_FALLBACK_KEY, None)
        if _lfb is not None:
            _n_label_legacy += int(_lfb)
            _n_label_own += int(not _lfb)
        _fb = _res.pop(_COVER_FALLBACK_KEY, None)
        if _fb is not None:
            _n_cover_fallback += int(_fb)
            _n_cover_acc += int(not _fb)
        for kind, (out_resid, out_model, raw_resid, raw_model) in _res.items():
            written[kind].append(out_resid)
            written_model[kind].append(out_model)
            if perframe_record is not None:
                perframe_record.append({'frame': str(_orig), 'kind': kind,
                                        'raw': [raw_resid, raw_model],
                                        'rendered': [out_resid, out_model]})
    if _label_:
        print(f"mergedcat {module}/{iteration_label}: raw residual/model of "
              f"{_n_label_own} frame(s) read from {_label_} names, "
              f"{_n_label_legacy} from the LEGACY untokened name"
              + (" (fitted before the per-frame names carried the merge label; "
                 "such a pair may be another label's fit)"
                 if _n_label_legacy else ""), flush=True)
    if _cover_mode == 'accepted':
        print(f"mergedcat: satstar cover test per frame: accepted-fit rule in "
              f"{_n_cover_acc}, model-threshold fallback (no usable satstar "
              f"catalog) in {_n_cover_fallback} of "
              f"{_n_cover_acc + _n_cover_fallback} frames with a satstar model",
              flush=True)
    # Per-frame stems must be unique: a collision means two frames wrote the same
    # product (one render lost -> a hole in the mosaic), and under threading the
    # surviving writer would be nondeterministic.  Fail loudly (serial or threaded).
    for kind in kinds:
        if len(set(written[kind])) != len(written[kind]):
            _dupes = sorted({p for p in written[kind]
                             if written[kind].count(p) > 1})
            raise ValueError(
                f"mergedcat: {kind} produced duplicate per-frame output paths "
                f"(non-unique frame stems -> lost renders / mosaic holes): "
                f"{_dupes}")
    # mosaic each kind's merged-catalog residuals
    outpaths = {}
    bgsub_tok = _bgsub_token(options)
    iter_tok = _iteration_token(iteration_label)
    desat_tok = '_unsatstar' if options.desaturated else ''
    epsf_tok = ('_epsf' if options.epsf else '') + hybrid_psf_token()
    blur_tok = '_blur' if options.blur else ''
    group_tok = '_group' if options.group else ''
    # Land the residual AND model mosaics on the EXACT grid of the _data_i2d so
    # data / residual / model are pixel-aligned (CARTA blink; task sgrb2 F2550W
    # model 1104x1558 vs data/resid 1163x1740).  Falls back to per-mosaic
    # crop-to-data when the data_i2d is absent.
    _data_i2d = os.path.join(
        pipeline_dir,
        f'{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-'
        f'{filtername.lower()}-{module}_data_i2d.fits')
    _shared_wcs = _i2d_grid_output_wcs(
        _data_i2d,
        os.path.join(pipeline_dir,
                     f'_mergedcat_grid_o{field}_{filtername.lower()}.asdf'))
    if _shared_wcs is not None:
        print(f"mergedcat: landing residual+model on data_i2d grid "
              f"({os.path.basename(_data_i2d)})", flush=True)
    for kind in kinds:
        if not written[kind]:
            continue
        product_name = (f'{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-'
                        f'{filtername.lower()}-{module}{desat_tok}{bgsub_tok}'
                        f'{epsf_tok}{blur_tok}{group_tok}{iter_tok}'
                        f'_daophot_{kind}_mergedcat_residual')
        outpaths[kind] = _resample_to_i2d(
            written[kind], pipeline_dir, product_name,
            crop_to_data=(_shared_wcs is None), output_wcs=_shared_wcs)
        print(f"mergedcat: wrote {kind} residual i2d {outpaths[kind]}", flush=True)
        # FINAL coadd-level over-subtraction pit cleanup (MIRI).  The per-frame
        # pit NaN-mask + resample averaging is LEAKY: a pixel that is a deep pit
        # in only SOME overlapping frames (shallow/positive in others) averages
        # to a moderate-but-still-negative pit that survives on the mosaic
        # (w51 F770W: per-frame fix took -1.02e6 -> coadd still had -5.9e3 pits).
        # NaN any deep-negative pit that REMAINS on the assembled residual_i2d so
        # the displayed/iterated residual has NO negative holes.  Positive flux
        # KEPT (pit must be < 0).
        if (_instrument_from_filter(filtername) == 'MIRI'
                and outpaths[kind] and os.path.exists(outpaths[kind])):
            try:
                with fits.open(outpaths[kind], mode='update') as _rh:
                    _rd = _rh['SCI'].data
                    _fin = np.isfinite(_rd)
                    if _fin.any():
                        _med = np.nanmedian(_rd[_fin])
                        _nmad = 1.4826 * np.nanmedian(
                            np.abs(_rd[_fin] - _med)) + 1e-6
                        _k = float(os.environ.get('MIRI_RESID_PIT_NMAD', 15.0))
                        _pit = _fin & (_rd < _med - _k * _nmad) & (_rd < 0)
                        from scipy.ndimage import binary_dilation as _bd
                        _pit = _bd(_pit, iterations=int(
                            os.environ.get('MIRI_RESID_PIT_DILATE', 2)))
                        _rd[_pit] = np.nan
                        _rh['SCI'].data = _rd
                        _rh.flush()
                        print(f"  [miri resid i2d] NaN'd {int(_pit.sum())} coadd "
                              f"pit px (med={_med:.0f} nmad={_nmad:.0f})", flush=True)
            except (OSError, ValueError) as _e:
                print(f"mergedcat: resid i2d pit cleanup skipped: {_e}", flush=True)
        # Opt-in guard band along the edge of the data footprint: a star that the
        # edge cuts keeps a halo that no model row accounts for.  First of the
        # masks, because it reads the NaN region outside the footprint as the
        # resample left it, before a disk or a saturated blob adds to it.
        if (_fp_on and _fp_edge_px > 0 and outpaths[kind]
                and os.path.exists(outpaths[kind])):
            try:
                _fe = _residual_footprint_mask.mask_residual_edge(
                    outpaths[kind], _fp_edge_px)
                print(f"  [resid i2d edge band] NaN'd {_fe['pixels']} px "
                      f"({100.0 * _fe['pixels'] / max(_fe['finite'], 1):.2f}% of "
                      f"the finite ones) within {_fp_edge_px:g} px of the "
                      f"{_fe['outside']} px outside the data footprint", flush=True)
            except (OSError, ValueError, KeyError) as _e:
                print(f"WARNING mergedcat: resid i2d edge band skipped: {_e}",
                      flush=True)
        # Opt-in satstar footprint mask: the residual of a saturated star keeps
        # a core pit and ring craters the model cannot remove, so blank the disk.
        if _fp_on and outpaths[kind] and os.path.exists(outpaths[kind]):
            try:
                _fp = _residual_footprint_mask.mask_residual_i2d(
                    outpaths[kind],
                    _residual_footprint_mask.read_satstars(
                        cut_bp, filtername, proposal_id, field,
                        target=getattr(options, 'target', None),
                        need_flux=_fp_need_flux, phase=iteration_label,
                        frames=overlapping_frames),
                    filtername, instrument, _fp_kfac, _fp_margin,
                    ring_flux_min=_fp_ring_flux, ring_radius_px=_fp_ring_px,
                    rejected=_fp_rejected,
                    ring2_flux_min=_fp_ring2_flux, ring2_radius_px=_fp_ring2_px)
                _fp_note = ((f" and {_fp['rejected_rows']} gate-rejected fit(s)"
                             if _fp_rejected is not None else "")
                            + (f" ({_fp['ring_rows']} of them out to at least "
                               f"{_fp_ring_px:g} px)" if _fp_ring_flux is not None
                               else "")
                            + (f" ({_fp['ring2_rows']} of them out to at least "
                               f"{_fp_ring2_px:g} px)" if _fp_ring2_flux is not None
                               else ""))
                if _fp['snowball_rows'] is not None:
                    _fp_note += (f"; {_fp['snowball_rows']} consolidated row(s) "
                                 f"that the snowball veto vetoed are left out")
                print(f"  [resid i2d footprint mask] NaN'd {_fp['pixels']} px "
                      f"({100.0 * _fp['pixels'] / max(_fp['finite'], 1):.2f}% of "
                      f"the finite ones) around {_fp['rows']} satstar "
                      f"rows{_fp_note}, "
                      f"radius median {_fp['radius_p50']:.1f} / max "
                      f"{_fp['radius_max']:.1f} px of {_fp['scale']:.4f} arcsec",
                      flush=True)
            except (OSError, ValueError) as _e:
                print(f"WARNING mergedcat: resid i2d footprint mask skipped: "
                      f"{_e}", flush=True)
        # Opt-in discs around the gate-rejected stars that nothing models: their
        # wing is the residual.  Its own step, and the stars stay uncatalogued
        # (the list beside the i2d records them).
        if (_fp_unfit is not None and outpaths[kind]
                and os.path.exists(outpaths[kind])):
            try:
                _fu = _residual_footprint_mask.mask_residual_unfit(
                    outpaths[kind], _fp_unfit, _fp_unfit_r, _fp_unfit_flux)
                print(f"  [resid i2d unfit-rejected discs] NaN'd {_fu['pixels']} px "
                      f"({100.0 * _fu['pixels'] / max(_fu['finite'], 1):.2f}% of "
                      f"the finite ones) within {_fp_unfit_r:g} arcsec "
                      f"({_fu['radius_px']:.1f} px) of {_fu['stars']} star(s), "
                      f"{_fu['on_image']} on the image; list {_fu['list_path']}",
                      flush=True)
            except (OSError, ValueError, KeyError) as _e:
                print(f"WARNING mergedcat: resid i2d unfit-rejected discs skipped: "
                      f"{_e}", flush=True)
        # Opt-in DQ_SATURATED footprint: the saturated pixels of the resampled
        # frames, dilated.  Its own step, so that a frame it cannot read does not
        # take the satstar disks with it.
        if (_fp_on and _fp_dq_px > 0 and outpaths[kind]
                and os.path.exists(outpaths[kind])):
            try:
                _fq = _residual_footprint_mask.mask_residual_dqsat(
                    outpaths[kind], written[kind], _fp_dq_px, _fp_dq_min)
                print(f"  [resid i2d DQ_SAT mask] NaN'd {_fq['pixels']} px "
                      f"({100.0 * _fq['pixels'] / max(_fq['finite'], 1):.2f}% of "
                      f"the finite ones) within {_fp_dq_px:g} px of "
                      f"{_fq['flagged']} mosaic px under {_fq['components']} "
                      f"saturated components of >= {_fp_dq_min} px "
                      f"({_fq['saturated_pixels']} detector px) in "
                      f"{_fq['frames']} frames", flush=True)
            except (OSError, ValueError, KeyError, GwcsReadError) as _e:
                print(f"WARNING mergedcat: resid i2d DQ_SAT mask skipped: {_e}",
                      flush=True)
        # also mosaic the merged-catalog MODEL so the CARTA loaders can show
        # data / model / residual / bg side by side.  This is a full 192-frame
        # resample (~20 min); it is display-only (no pipeline logic reads it and
        # the release stages only the merged module's highest iteration), so
        # intermediate phases and the final phase's nrca/nrcb blocks skip it
        # (write_model_i2d=False) -- see run_manual_pipeline.
        if not write_model_i2d:
            print(f"mergedcat: skipped {kind} model i2d (an intermediate phase, "
                  f"or a module the release does not stage; "
                  f"--manual-keep-intermediate-model-i2d / "
                  f"--manual-model-i2d-all-modules to write it)", flush=True)
        else:
            model_product = product_name.replace('_mergedcat_residual',
                                                 '_mergedcat_model')
            # NOT swallowed: a missing model i2d used to be reported and
            # forgotten, which is how #159 hid an entire class of cutout runs
            # that "completed" with no mosaics.  Let it propagate to the single
            # fail-closed gate in cataloging.run_manual_pipeline.
            mpath = _resample_to_i2d(
                written_model[kind], pipeline_dir, model_product,
                crop_to_data=(_shared_wcs is None), output_wcs=_shared_wcs)
            print(f"mergedcat: wrote {kind} model i2d {mpath}", flush=True)
    return outpaths


def _flag_likely_extended_iter4(merged4_path, merged2_path, pixscale_arcsec):
    """Add a ``likely_extended`` column to the iter4 merged catalog.

    Heuristic (pillar_head F480M, 2026-06-08): a source with ``qfit > 0.1`` whose
    centroid moved > 0.5 px between iter2 and iter4 is probably a bump in extended
    emission, not a confident star (real point sources have tight centroids and
    good fits; emission bumps fit poorly and wander as the background model
    changes).  Also records ``centroid_move_iter2to4_pix``.  See
    NOTES_star_vs_extended_emission.md.
    """
    if not (os.path.exists(merged4_path) and os.path.exists(merged2_path)):
        return
    t4 = Table.read(merged4_path)
    t2 = Table.read(merged2_path)
    if len(t4) == 0:
        return
    def _sc(t):
        return (t['skycoord'] if 'skycoord' in t.colnames
                else SkyCoord(t['ra'], t['dec'], unit='deg'))
    sc4, sc2 = _sc(t4), _sc(t2)
    qcol = 'qfit' if 'qfit' in t4.colnames else ('qfit_avg' if 'qfit_avg' in t4.colnames else None)
    move_px = np.full(len(t4), np.nan)
    flag = np.zeros(len(t4), dtype=bool)
    if len(t2) > 0:
        idx, sep, _ = sc4.match_to_catalog_sky(sc2)
        mp = (sep.arcsec / pixscale_arcsec)
        # only treat as the SAME source (so the move is meaningful) within 5 px
        same = mp < 5.0
        move_px[same] = mp[same]
        if qcol is not None:
            qf = np.asarray(t4[qcol], dtype=float)
            flag = same & (qf > 0.1) & (mp > 0.5)
    t4['centroid_move_iter2to4_pix'] = move_px
    t4['likely_extended'] = flag
    t4.write(merged4_path, overwrite=True)
    print(f"iter4: flagged {int(flag.sum())}/{len(t4)} sources likely_extended "
          f"(qfit>0.1 & iter2->iter4 move>0.5px) in {os.path.basename(merged4_path)}",
          flush=True)


def build_filtered_iter2_residual_bg(cut_bp, basepath, filtername, proposal_id,
                                     field, module, options, overlapping_frames,
                                     pupil='clear', qfit_max=0.2,
                                     peak_over_bkg=20.0, psf_shape=(21, 21)):
    """EXPERIMENTAL iter4 background: smoothed iter2 residual where only confident
    STARS are subtracted, so extended-emission false detections stay in the
    background (which stops iter4 inflating fluxes to absorb them).

    A source is subtracted (kept in the model) iff it is a confident star:
      qfit <= qfit_max  OR  flags == 1 (central-saturation real star)  OR
      peak surface brightness > peak_over_bkg * local_bkg  (bright real star;
      peak SB = the peak PIXEL value at the source).
    Everything else is left in the residual (treated as extended emission).
    Returns the smoothed-bg i2d path.  See NOTES_star_vs_extended_emission.md.
    """
    from astropy.nddata import NDData as _NDData
    pipeline_dir = f'{cut_bp}/{filtername}/pipeline'
    inst_token = _inst_token(filtername)
    first_cut = os.path.join(
        pipeline_dir,
        os.path.basename(overlapping_frames[0]).replace(
            '.fits', f"_cutout_{_cutout_label_for(options)}.fits"))
    fh, im1, _d, _w, _e, instrument, telescope, obsdate = load_data(first_cut)
    fh.close()
    # Seconds, before the PSF grid is built.  The OPD a run needs is chosen by
    # obsdate inside load_wss_opd_by_date, so there is no static manifest to
    # check -- doing the lookup IS the check.  gc2211 o050 spent 1 h 21 m and a
    # PASSED astrometry checkpoint before discovering one absent file (#346).
    psf_preflight.preflight_psf_data(instrument, filtername, obsdate)
    render_grids = _render_psf_grids(filtername, proposal_id, field, options,
                                     obsdate, basepath, instrument)
    written = []
    n_kept = n_drop = 0
    for orig in overlapping_frames:
        origin = _cutout_origin(orig, options)
        if origin is None:
            continue
        x0, y0 = origin
        visit_id, vgroup_id, exposure_id, frame_detector = frame_identity(orig)
        grid = render_grids(frame_detector)
        shifted_xy = [(gx - x0, gy - y0) for (gx, gy) in grid.grid_xypos]
        rg = type(grid)(_NDData(np.asarray(grid.data),
                                meta={'grid_xypos': shifted_xy,
                                      'oversampling': grid.oversampling}))
        bn = os.path.basename(orig)
        catfn = _predict_tblfilename(cut_bp, filtername, module, options,
                                     visit_id, vgroup_id, exposure_id,
                                     iteration_label='iter2', method='daophot',
                                     basic_or_iterative='iterative')
        (visitid_, vgroupid_, exposure_, desat, bgsub,
         epsf_, blur_, group_, iter_) = _predict_output_tokens(
            options, visit_id, vgroup_id, exposure_id, 'iter2')
        stem = (f'{pipeline_dir}/{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_'
                f'{pupil}-{filtername.lower()}-{module}{visitid_}{vgroupid_}'
                f'{exposure_}{desat}{bgsub}{epsf_}{blur_}{group_}{iter_}'
                f'_daophot_iterative')
        raw_resid, raw_model = f'{stem}_residual.fits', f'{stem}_model.fits'
        if not (os.path.exists(catfn) and os.path.exists(raw_resid)
                and os.path.exists(raw_model)):
            print(f"qfilt-bg: missing iter2 products for {bn}; skip", flush=True)
            continue
        cat = Table.read(catfn)
        with fits.open(raw_resid) as h:
            base = h['SCI'].data.astype(float)
        with fits.open(raw_model) as h:
            base = base + h['SCI'].data.astype(float)  # data_for_residual
        ny, nx = base.shape
        xf = np.asarray(cat['x_fit'], float); yf = np.asarray(cat['y_fit'], float)
        qf = np.asarray(cat['qfit'], float)
        flg = np.asarray(cat['flags'], float) if 'flags' in cat.colnames else np.zeros(len(cat))
        lbk = np.asarray(cat['local_bkg'], float) if 'local_bkg' in cat.colnames else np.zeros(len(cat))
        # peak surface brightness = peak PIXEL value in a 3x3 box at the source
        peaksb = np.full(len(cat), np.nan)
        for i in range(len(cat)):
            ix, iy = int(round(xf[i])), int(round(yf[i]))
            if 0 <= iy < ny and 0 <= ix < nx:
                box = base[max(0, iy-1):iy+2, max(0, ix-1):ix+2]
                box = box[np.isfinite(box)]
                if box.size:
                    peaksb[i] = float(box.max())
        keep = ((qf <= qfit_max) | (flg == 1)
                | (np.isfinite(peaksb) & (lbk > 0) & (peaksb > peak_over_bkg * lbk)))
        n_kept += int(keep.sum()); n_drop += int((~keep).sum())
        tbl = Table({'x_fit': xf[keep], 'y_fit': yf[keep],
                     'flux_fit': np.asarray(cat['flux_fit'], float)[keep]})
        model = _render_model_from_table(tbl, rg, base.shape, psf_shape)
        resid = (base - model).astype('float32')
        out_resid = f'{stem}_qfilt_residual.fits'
        save_residual_datamodel(raw_resid, out_resid, resid)
        written.append(out_resid)
    if not written:
        return None
    desat_tok = '_unsatstar' if options.desaturated else ''
    bgsub_tok = _bgsub_token(options)
    blur_tok = '_blur' if options.blur else ''
    epsf_tok = ('_epsf' if options.epsf else '') + hybrid_psf_token()
    group_tok = '_group' if options.group else ''
    product_name = (f'{jw_prefix(proposal_id)}-o{field}_t001_{inst_token}_{pupil}-'
                    f'{filtername.lower()}-{module}{desat_tok}{bgsub_tok}'
                    f'{epsf_tok}{blur_tok}{group_tok}_iter2_daophot_iterative_qfilt_residual')
    i2d = _resample_to_i2d(written, pipeline_dir, product_name, crop_to_data=True)
    bg = _cutout_smooth_residual_bg(i2d, overwrite=True)
    print(f"qfilt-bg: kept {n_kept} subtracted / left {n_drop} in residual; "
          f"smoothed bg {bg}", flush=True)
    return bg


def main(smoothing_scales={'f182m': 0.25, 'f187n':0.25, 'f212n':0.55,
                           'f410m': 0.55, 'f405n':0.55, 'f466n':0.55,
                           'f335m': 0.55, 'f470n': 0.55, 'f480m': 0.55,
                           # MIRI starting values; revisit once tuned
                           'f560w': 0.55, 'f770w': 0.55, 'f1000w': 0.55,
                           'f1130w': 0.55, 'f1280w': 0.55, 'f1500w': 0.55,
                           'f1800w': 0.55, 'f2100w': 0.55, 'f2550w': 0.55},
        bg_boxsizes={'f182m': 19, 'f187n':11, 'f212n':11,
                     'f210m': 11, 'f150w': 19,
                     'f410m': 11, 'f405n':11, 'f466n':11,
                     'f444w': 11, 'f356w':11, 'f335m': 11, 'f470n': 11, 'f480m': 11,
                     'f300m': 11, 'f360m': 11,
                     'f200w':19, 'f115w':19,
                     # MIRI: ~5-6x FWHM (pix), odd; Sgr B2 backgrounds may want larger
                     'f560w': 11, 'f770w': 15, 'f1000w': 19,
                     'f1130w': 21, 'f1280w': 23, 'f1500w': 27,
                     'f1800w': 33, 'f2100w': 37, 'f2550w': 45,
                    },
        crowdsource_default_kwargs={'maxstars': 500000, },
        ):
    from optparse import OptionParser
    parser = OptionParser()
    parser.add_option("-f", "--filternames", dest="filternames",
                    default='F466N,F405N,F410M',
                    help="filter name list", metavar="filternames")
    parser.add_option("-m", "--modules", dest="modules",
                    default='nrca,nrcb,merged',
                    help="module list", metavar="modules")
    parser.add_option("-d", "--desaturated", dest="desaturated",
                    default=False,
                    action='store_true',
                    help="use image with saturated stars removed?", metavar="desaturated")
    parser.add_option("--daophot", dest="daophot",
                    default=False,
                    action='store_true',
                    help="run daophot?", metavar="daophot")
    parser.add_option("--skip-crowdsource", dest="nocrowdsource",
                    default=False,
                    action='store_true',
                    help="skip crowdsource?", metavar="nocrowdsource")
    parser.add_option("--bgsub", dest="bgsub",
                    default=False,
                    action='store_true',
                    help="perform global background-subtraction first?", metavar="bgsub")
    parser.add_option("--use-iter3-residual-bg", dest="use_iter3_residual_bg",
                    default=False,
                    action='store_true',
                    help=("Subtract the MERGED iter3 residual smoothed-background "
                          "mosaic (..-merged_iter3_daophot_iterative_residual_"
                          "smoothed_bg_i2d.fits), reprojected onto each exposure's "
                          "grid, before fitting.  Uses the whole-field merged "
                          "residual (max background S/N).  Output catalogs/residuals "
                          "get a '_resbgsub' filename token.  Built by "
                          "make_iter3_residual_bgmaps.py."),
                    metavar="use_iter3_residual_bg")
    parser.add_option("--residual-source", dest="residual_source",
                    type="choice", choices=["mergedcat", "rawcat", "both"],
                    default="mergedcat",
                    help=("Which residual i2d(s) to build (cutout pipeline): "
                          "'mergedcat' (default) renders the model from the VETTED "
                          "MERGED catalog (spurious sources removed -- recovers "
                          "extended emission the raw residual over-subtracts); "
                          "'rawcat' uses each frame's own fit; 'both' builds both. "
                          "Rendering is extra work, so default to mergedcat only."),
                    metavar="residual_source")
    parser.add_option("--iter4-bg-exclude-badfit", dest="iter4_bg_exclude_badfit",
                    default=False, action='store_true',
                    help=("EXPERIMENTAL (cutout iter4): build the iter4 background "
                          "from an iter2 residual that subtracts only confident "
                          "stars (qfit<=0.2, OR flags==1, OR peak-SB>20x local_bkg), "
                          "leaving extended-emission false detections in the "
                          "background so iter4 stops inflating fluxes on extended "
                          "emission.  See NOTES_star_vs_extended_emission.md."),
                    metavar="iter4_bg_exclude_badfit")
    parser.add_option("--profile-memory", dest="profile_memory",
                    default=False,
                    action='store_true',
                    help=("DEBUG ONLY: enable per-frame tracemalloc memory "
                          "profiling in do_photometry_step.  OFF by default -- it "
                          "instruments every process-wide allocation and costs "
                          "tens of seconds per snapshot, dominating run time.  "
                          "Use only when chasing a memory leak."),
                    metavar="profile_memory")
    # --- manual-iteration path (cataloging.py; replaces IterativePSFPhotometry) ---
    parser.add_option("--no-residual-background", dest="manual_residual_background",
                      default=MANUAL_DEFAULTS['manual_residual_background'],
                      action="store_false",
                      help="disable the model-subtracted footprint background "
                           "(modelsub_bkg columns); diagnostic only")
    # default from MANUAL_DEFAULTS, NOT None: mopt() is getattr(options, name,
    # DEFAULT), so an attribute present-but-None returns None and int(None)
    # would be swallowed by the fail-soft, silently disabling the column.
    parser.add_option("--residual-background-box", dest="manual_residual_background_box",
                      default=MANUAL_DEFAULTS['manual_residual_background_box'],
                      type=int,
                      help="footprint size in px for modelsub_bkg (default 3, "
                           "Jay Anderson JWST1PASS convention); forced odd")
    parser.add_option("--residual-bg-median-size", dest="manual_residual_bg_median_size",
                      default=MANUAL_DEFAULTS['manual_residual_bg_median_size'],
                      type=int,
                      help="median-filter box in i2d px for the source-masked "
                           "smoothed-residual background subtracted in the next "
                           "phase (default 3); 0 = 7 x FWHM rounded up to odd")
    parser.add_option("--residual-bg-satstar-mask-fwhm",
                      dest="manual_residual_bg_satstar_mask_fwhm",
                      default=MANUAL_DEFAULTS['manual_residual_bg_satstar_mask_fwhm'],
                      type=float,
                      help="mask the phase's per-frame satstar fit positions at "
                           "this radius (FWHM) in the residual background "
                           "(default 0 = off).  3.75 recommended when "
                           "DAOPHOT_HANDOFF_UNACCEPTED_SAT is on (wd2 F150W: "
                           "hand-off stars dm -0.03 vs control -0.035, was "
                           "+0.05..+0.13 too faint); >~5 breaks the "
                           "interpolation (12 px hole: -0.12..-0.16)")
    parser.add_option("--residual-bg-mask-fwhm", dest="manual_residual_bg_mask_fwhm",
                      default=MANUAL_DEFAULTS['manual_residual_bg_mask_fwhm'],
                      type=float,
                      help="radius (FWHM) of the disks masked at each catalogued "
                           "source in the residual background (default 2; the "
                           "disk is never smaller than 2 px, so values below "
                           "~2/FWHM_px FWHM have no effect)")
    parser.add_option("--residual-bg-fill-sigma-fwhm",
                      dest="manual_residual_bg_fill_sigma_fwhm",
                      default=MANUAL_DEFAULTS['manual_residual_bg_fill_sigma_fwhm'],
                      type=float,
                      help="sigma (FWHM) of the Gaussian kernel that refills the "
                           "masked disks of the residual background (default 1; "
                           "narrower than the 2 FWHM disk, so the fill reads the "
                           "star's own wing, #694)")
    parser.add_option("--residual-bg-fill-mode",
                      dest="manual_residual_bg_fill_mode",
                      default=MANUAL_DEFAULTS['manual_residual_bg_fill_mode'],
                      type='choice', choices=('gauss', 'annulus'),
                      help="'gauss' (default) refills the masked disks by "
                           "Gaussian interpolation; 'annulus' fills each disk "
                           "with the median of an annulus outside the star's "
                           "wing (#694)")
    parser.add_option("--residual-bg-fill-annulus-fwhm",
                      dest="manual_residual_bg_fill_annulus_fwhm",
                      default=MANUAL_DEFAULTS['manual_residual_bg_fill_annulus_fwhm'],
                      type=float,
                      help="inner radius (FWHM) of the fill annulus for "
                           "--residual-bg-fill-mode=annulus (default 3)")
    parser.add_option("--manual-iterations", dest="manual_iterations",
                    default=True, action='store_true',
                    help=("Use the default PSF photometry pipeline "
                          "(jwst_gc_pipeline.photometry.cataloging).  This is THE "
                          "default; pass --legacy-iterations to use the old "
                          "IterativePSFPhotometry pipeline instead.  BASIC "
                          "single-pass fits with explicit iter1..iter7 reseeding, "
                          "model/data-peak overshoot QC, and a strict ban on "
                          "negative-peak sources.  (End-to-end coverage is cutout "
                          "in-process today; full-frame routing is pending.)  See "
                          "PHOTOMETRY_PIPELINE.md."),
                    metavar="manual_iterations")
    parser.add_option("--legacy-iterations", dest="manual_iterations",
                    action='store_false',
                    help=("Opt out of the default manual-iteration path and use "
                          "the legacy IterativePSFPhotometry cutout pipeline "
                          "(_run_cutout_pipeline).  Also re-enables the per-filter "
                          "single-module restriction policy."))
    parser.add_option("--manual-overshoot-ratio", dest="manual_overshoot_ratio",
                    type='float', default=MANUAL_DEFAULTS['manual_overshoot_ratio'],
                    help="Flag a fit when its model peak > this x the local data peak (default 1.2).")
    parser.add_option("--manual-overshoot-action", dest="manual_overshoot_action",
                    type='choice', choices=['flag', 'drop', 'refit'], default=MANUAL_DEFAULTS['manual_overshoot_action'],
                    help="What to do with overshooting fits: flag|drop|refit (default refit at seed position).")
    parser.add_option("--manual-overshoot-drop-ratio", dest="manual_overshoot_drop_ratio",
                    type='float', default=MANUAL_DEFAULTS['manual_overshoot_drop_ratio'],
                    help="Field-agnostic FINAL drop: after refit/cap, DROP any fit whose model peak "
                         "still exceeds this x the local BACKGROUND-SUBTRACTED data peak (falling back "
                         "to the raw data peak, floored at 1, where the bkg-subtracted peak <= 0) -- a "
                         "phantom that gouges a negative crater in the residual (default 5.0; 0 disables).")
    parser.add_option("--manual-iter2-local-snr", dest="manual_iter2_local_snr",
                    type='float', default=MANUAL_DEFAULTS['manual_iter2_local_snr'],
                    help="Local-S/N threshold for daofind on residual/bg-subtracted images (default 3.0).")
    parser.add_option("--manual-detect-threshold-scale", dest="manual_detect_threshold_scale",
                    type='float', default=MANUAL_DEFAULTS['manual_detect_threshold_scale'],
                    help="Scale on the daofind DETECTION threshold (min-noise floor) for the "
                         "residual passes m2..m6; <1 detects fainter local maxima (default 1.0 = no-op). "
                         "m1 (raw data) is unaffected. Purity relies on multi-frame nmatch confirmation.")
    parser.add_option("--manual-resid-roundlo", dest="manual_resid_roundlo", type='float', default=MANUAL_DEFAULTS['manual_resid_roundlo'],
                    help="daofind roundness LOWER bound on the residual passes m2..m6 (default -1.0; "
                         "loosened from -0.3 on 2026-07-06 -- emission-safe, recovers blended companions "
                         "which are intrinsically less round). Tighten to -0.3 for the historical behaviour.")
    parser.add_option("--manual-resid-roundhi", dest="manual_resid_roundhi", type='float', default=MANUAL_DEFAULTS['manual_resid_roundhi'],
                    help="daofind roundness UPPER bound on the residual passes m2..m6 (default 1.0).")
    parser.add_option("--manual-resid-sharplo", dest="manual_resid_sharplo", type='float', default=MANUAL_DEFAULTS['manual_resid_sharplo'],
                    help="daofind sharpness LOWER bound on the residual passes m2..m6 (default 0.50).")
    parser.add_option("--manual-resid-sharphi", dest="manual_resid_sharphi", type='float', default=MANUAL_DEFAULTS['manual_resid_sharphi'],
                    help="daofind sharpness UPPER bound on the residual passes m2..m6 (default 1.00).")
    parser.add_option("--manual-ext-qfit-max", dest="manual_ext_qfit_max",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_qfit_max'],
                    help="Extended-emission vetting: keep sources with qfit <= this (default 0.2).")
    parser.add_option("--manual-ext-prom-min", dest="manual_ext_prom_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_prom_min'],
                    help="Extended-emission NIRCam vetting: HARD prominence floor on "
                         "the deep data_i2d (rise above local emission) that the "
                         "qfit/peakSB/flags/bright-isolated star tests CANNOT bypass "
                         "-- the single robust real-star-vs-emission discriminator on "
                         "bright extended fields (W51 darkfil: real median ~5, false "
                         "~0.9).  -1 (default) = AUTO: 3.0 for extended-emission NIRCam "
                         "fields, off otherwise.  0 = force off.  Satstar force-keep "
                         "(model==catalog) still overrides it.")
    parser.add_option("--manual-ext-prom-exempt-qfit", dest="manual_ext_prom_exempt_qfit",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_prom_exempt_qfit'],
                    help="Exempt from the --manual-ext-prom-min floor a source with qfit "
                         "<= this AND merged S/N >= --manual-ext-prom-exempt-snr AND "
                         "prominence >= --manual-ext-prom-exempt-prom-min (default 0.2; "
                         "0 = no exemption).  A bright star on nebular emission reads "
                         "prominence 2-3 because the annulus MAD is emission structure.")
    parser.add_option("--manual-ext-prom-exempt-snr", dest="manual_ext_prom_exempt_snr",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_prom_exempt_snr'],
                    help="Merged S/N (flux/flux_err_prop) required by the prominence-floor "
                         "exemption (default 40).")
    parser.add_option("--manual-ext-prom-exempt-prom-min", dest="manual_ext_prom_exempt_prom_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_prom_exempt_prom_min'],
                    help="Lower prominence floor that applies to exempt sources (default 2.0).")
    parser.add_option("--manual-ext-peak-over-bkg", dest="manual_ext_peak_over_bkg",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_peak_over_bkg'],
                    help="Extended-emission vetting: keep if peak-SB > this x local bkg (default 20).  "
                         "Where the data-i2d prominence is measured the test also needs "
                         "prominence >= --manual-ext-star-prom-peak-min.")
    parser.add_option("--manual-ext-star-prom-min", dest="manual_ext_star_prom_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_star_prom_min'],
                    help="Extended-emission vetting: keep a source whose data-i2d "
                         "prominence (rise above the local annulus in annulus-MAD "
                         "units) is >= this, whatever its peak-SB / local bkg; "
                         "local_bkg scatters about zero on background-subtracted "
                         "frames.  0 = off (default 7).")
    parser.add_option("--manual-ext-qfit-snr-k", dest="manual_ext_qfit_snr_k",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_qfit_snr_k'],
                    help="The --manual-ext-star-prom-min keep (and the "
                         "--manual-ext-star-prom-robust-min keep, when on) also "
                         "needs qfit <= "
                         "sqrt(qfit_max^2 + (k/S/N)^2), the qfit a point source "
                         "reaches with pixel noise (a perfect PSF fit has qfit "
                         "~3.4/S/N).  0 = no qfit bound on that keep (default 5).")
    parser.add_option("--manual-ext-star-prom-peak-min", dest="manual_ext_star_prom_peak_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_star_prom_peak_min'],
                    help="Extended-emission vetting: the peak-SB keep also needs "
                         "data-i2d prominence >= this where prominence is measured.  "
                         "A value >= --manual-ext-star-prom-min leaves the "
                         "prominence test alone.  0 = off (default 4).")
    parser.add_option("--manual-ext-star-prom-robust-min", dest="manual_ext_star_prom_robust_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_star_prom_robust_min'],
                    help="With --manual-ext-star-prom-min > 0, also keep a source whose "
                         "neighbour-robust prominence (25th-percentile annulus floor, "
                         "lower-half MAD) is >= this; neighbours' PSF wings inflate the "
                         "plain annulus MAD in crowded fields.  0 (default) = off; "
                         "< 0 = AUTO: 8 on star-dominated fields, off on "
                         "extended-emission targets, where the 25th-percentile floor "
                         "reads the dark sides of a filament.")
    parser.add_option("--manual-ext-star-prom-robust-conc", dest="manual_ext_star_prom_robust_conc",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_star_prom_robust_conc'],
                    help="The neighbour-robust prominence branch refuses a source whose "
                         "data-i2d core flux per unit fitted flux is below this "
                         "fraction of the field median for prominent stars (core "
                         "deficit > 5 sigma): a fit to a bump in a bright star's PSF "
                         "wing.  Default 0.6; 0 = off.")
    parser.add_option("--manual-ext-local-snr-min", dest="manual_ext_local_snr_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_local_snr_min'],
                    help="Extended-emission vetting: require local S/N >= this (default 5).")
    parser.add_option("--manual-ext-snr-floor-per-frame", dest="manual_ext_snr_floor_propagated",
                    action='store_false',
                    default=MANUAL_DEFAULTS['manual_ext_snr_floor_propagated'],
                    help="Apply the vetting local S/N floor (--manual-ext-local-snr-min) "
                         "to flux / flux_err, the mean PER-FRAME S/N.  By default it "
                         "uses flux / flux_err_prop, the S/N of the merged flux "
                         "(~sqrt(nmatch) higher).  The sky-clean floor "
                         "(--manual-sky-clean-snr-min) is always per-frame.")
    parser.add_option("--manual-ext-prop-floor-prom-min", dest="manual_ext_prop_floor_prom_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_prop_floor_prom_min'],
                    help="Drop a row admitted only by the propagated S/N floor when its "
                         "data-i2d prominence is measured and below this (4 is the "
                         "peak-SB value).  NaN prominence is kept.  Default 0 = off.")
    parser.add_option("--manual-ext-prop-floor-drop-flags", dest="manual_ext_prop_floor_drop_flags",
                    action='store_true',
                    default=MANUAL_DEFAULTS['manual_ext_prop_floor_drop_flags'],
                    help="Drop a row admitted only by the propagated S/N floor whose only "
                         "star-like route is the flags keep.  Default off.")
    parser.add_option("--manual-ext-prop-floor-qfit-snr-min", dest="manual_ext_prop_floor_qfit_snr_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_prop_floor_qfit_snr_min'],
                    help="Drop a row admitted only by the propagated S/N floor when "
                         "qfit x (flux / flux_err) is below this.  Default 0 = off.")
    parser.add_option("--manual-ext-snr-high-keep", dest="manual_ext_snr_high_keep",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_snr_high_keep'],
                    help="Extended-emission vetting BRIGHT-ISOLATED keep: a "
                         "group_size==1 source (trustworthy S/N) with S/N >= this "
                         "AND qfit < --manual-ext-qfit-high-keep-max is kept even "
                         "if its qfit is above the star_like qfit_max (real bright/"
                         "faint stars on bright emission whose qfit/peakSB are "
                         "degraded by the background; default 20).")
    parser.add_option("--manual-ext-qfit-high-keep-max", dest="manual_ext_qfit_high_keep_max",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_qfit_high_keep_max'],
                    help="Upper qfit cap for the bright-isolated keep (default 0.4); "
                         "extended-emission knots have worse qfit so stay rejected.")
    parser.add_option("--manual-ext-high-keep-singletons-only",
                    dest="manual_ext_high_keep_grouped", action='store_false',
                    default=MANUAL_DEFAULTS['manual_ext_high_keep_grouped'],
                    help="Restrict the bright-isolated keep to group_size==1 rows "
                         "(the behaviour before grouped fitting became the "
                         "default).  By default grouped rows qualify too: joint-"
                         "fit covariance only lowers S/N, and the singleton gate "
                         "vetted out bright close-pair members (o105 F480M "
                         "full grouped chain: 144 rows with S/N >= 20, qfit < 0.4).")
    parser.add_option("--manual-ext-group-qfit", dest="manual_ext_group_qfit",
                    action='store_true',
                    default=MANUAL_DEFAULTS['manual_ext_group_qfit'],
                    help="Group-aware qfit (#1245).  The per-frame pass writes "
                         "qfit_group for the members of a jointly fitted group "
                         "(qfit with the member's flux replaced by the light in "
                         "its fit box, partners included) and the extended-"
                         "emission vetting reads it in place of qfit for the "
                         "keep tiers and the previous-phase keep, so the fainter "
                         "member of a close pair is no longer judged by a qfit "
                         "that the brighter member's residual inflates.  The "
                         "low_fit_quality column stays on the member's own "
                         "qfit.  Needs per-frame catalogs written with this "
                         "option; without the column the vetting uses qfit.  "
                         "The qfit-confident bypass (kept regardless of S/N) "
                         "also reads it, so an admitted grouped member skips "
                         "the local S/N floor.  Default off.")
    parser.add_option("--no-manual-ext-group-qfit", dest="manual_ext_group_qfit",
                    action='store_false',
                    default=MANUAL_DEFAULTS['manual_ext_group_qfit'],
                    help="Turn --manual-ext-group-qfit off (the default).")
    parser.add_option("--manual-ext-group-qfit-min-ratio",
                    dest="manual_ext_group_qfit_min_ratio",
                    type='float',
                    default=MANUAL_DEFAULTS['manual_ext_group_qfit_min_ratio'],
                    help="A grouped member fainter than this fraction of the "
                         "brightest member of its group keeps its own qfit in "
                         "qfit_group (default 0.1; 0 = no guard).  At 0.1 a "
                         "spurious faint member within ~1 FWHM of a bright "
                         "star can pass the flat qfit gate (qfit_group is "
                         "0.13x its qfit); try 0.3 first.")
    parser.add_option("--manual-ext-hysteresis-qfit-max", dest="manual_ext_hysteresis_qfit_max",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_hysteresis_qfit_max'],
                    help="Previous-phase keep of the m3..m7 vetting (NIRCam): a "
                         "source within 0.5 FWHM of a row of the previous phase's "
                         "vetted catalog is kept while its qfit < this and its S/N "
                         ">= --manual-ext-hysteresis-snr-min, so a star near a "
                         "vetting threshold does not drop out (and reappear whole "
                         "in the residual) when a refit moves its qfit slightly.  "
                         "The overshoot drop and the extended-emission prominence "
                         "gate still apply.  Default 0.6; 0 = off.")
    parser.add_option("--manual-ext-hysteresis-snr-min", dest="manual_ext_hysteresis_snr_min",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_hysteresis_snr_min'],
                    help="S/N (flux / flux_err) floor of the previous-phase keep "
                         "(default 10).")
    parser.add_option("--manual-ext-hysteresis-satstar-guard-fwhm",
                    dest="manual_ext_hysteresis_satstar_guard_fwhm",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_hysteresis_satstar_guard_fwhm'],
                    help="Satstar guard of the previous-phase keep: a source within "
                         "this many FWHM of a saturated star gets no previous-phase "
                         "keep, so wing structure fitted as a star in one phase is "
                         "not carried into the next (default 4.5; 0 = no guard).")
    parser.add_option("--manual-ext-qfit-recover-max", dest="manual_ext_qfit_recover_max",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_qfit_recover_max'],
                    help="RECOVER-tier qfit ceiling for the extended-emission vetting "
                         "(NIRCam).  Keep a source whose qfit is in "
                         "(--manual-ext-qfit-max, this] AND S/N >= "
                         "--manual-ext-local-snr-min AND NOT within "
                         "--manual-ext-recover-satstar-guard-arcsec of a saturated "
                         "star.  Recovers real neighbour-blended stars (median qfit "
                         "~0.30) that the strict qfit<=0.2 cut deletes; spikes/emission "
                         "(qfit>~0.5) stay rejected.  Cataloged => subtracted "
                         "(invariant preserved).  Default 0.2 == qfit_max => NO-OP "
                         "(byte-identical to prior behaviour); set 0.5 to enable.")
    parser.add_option("--manual-ext-recover-satstar-guard-arcsec",
                    dest="manual_ext_recover_satstar_guard_arcsec",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_recover_satstar_guard_arcsec'],
                    help="Merged-level satstar-proximity backstop for the recover "
                         "tier: a recovered source within this many arcsec of a "
                         "catalog saturated star is rejected (diffraction-spike "
                         "guard, on top of the per-frame _filter_satstar_artifacts). "
                         "Default 2.0\".")
    parser.add_option("--manual-ext-recover-prom-log-intercept",
                    dest="manual_ext_recover_prom_log_intercept",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_recover_prom_log_intercept'],
                    help="Recover-tier prominence gate, SLOPED in (qfit, log10 prom): "
                         "a recovered source must satisfy log10(prominence) >= "
                         "intercept + slope*qfit on the data_i2d (rise above the "
                         "local emission, scaled by fit quality).  Intercept "
                         "(default -0.77).  Fit on sickle + W51 cutouts (69 real / "
                         "142 emission, F480M+F187N): keeps 63/69 real at 5/142 "
                         "emission vs 52/69 for a flat prom>=5.  NaN -> NOT recovered.")
    parser.add_option("--manual-ext-recover-prom-log-slope",
                    dest="manual_ext_recover_prom_log_slope",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_recover_prom_log_slope'],
                    help="Slope of the recover-tier prominence gate in log10(prom) "
                         "per unit qfit (default 5.6): the prominence floor RISES "
                         "with qfit so a well-fit (low-qfit) source is trusted at "
                         "lower prominence and a poorly-fit one needs much more "
                         "(high-qfit recovery is unsafe on emission fields).")
    parser.add_option("--manual-ext-recover-no-prom-gate",
                    dest="manual_ext_recover_prom_gate",
                    action='store_false', default=MANUAL_DEFAULTS['manual_ext_recover_prom_gate'],
                    help="Disable the recover-tier prominence gate (UNSAFE on "
                         "extended emission; for diagnostics only).")
    parser.add_option("--manual-ext-nmatch-confirm", dest="manual_ext_nmatch_confirm",
                    type='int', default=MANUAL_DEFAULTS['manual_ext_nmatch_confirm'],
                    help="MULTI-FRAME CONFIRMATION keep (Hosek ndet-style): keep any "
                         "source detected in >= N exposures (nmatch>=N) with qfit <= "
                         "--manual-ext-nmatch-confirm-qfit-max, regardless of the "
                         "single-catalog qfit/snr cuts.  Recovers faint stars we "
                         "DETECT but the vetting drops (Arches F212N vs Hosek: 0.43 "
                         "-> 0.58).  Default 0 = OFF; set 3 to match Hosek's ndet>=3. "
                         "STAR-FIELD TOOL: extended emission is fixed on-sky so it "
                         "ALSO repeats across dithers with a stable centroid -- the "
                         "position guard does NOT reject it (W51 dark filament: +110 "
                         "emission knots admitted).  Leave OFF on emission-dominated "
                         "fields.")
    parser.add_option("--manual-ext-nmatch-confirm-qfit-max",
                    dest="manual_ext_nmatch_confirm_qfit_max",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_nmatch_confirm_qfit_max'],
                    help="qfit ceiling for the NORMAL multi-frame confirmation keep "
                         "(default 0.6).")
    parser.add_option("--manual-ext-nmatch-confirm-strong",
                    dest="manual_ext_nmatch_confirm_strong",
                    type='int', default=MANUAL_DEFAULTS['manual_ext_nmatch_confirm_strong'],
                    help="STRONG multi-frame keep: sources with nmatch >= this are kept "
                         "regardless of qfit (many-frame positional coincidence = real star "
                         "even if the PSF fits poorly on structured emission). Default 0 = off. "
                         "Kept high-qfit survivors are flagged low_fit_quality (unreliable flux).")
    parser.add_option("--manual-ext-low-fit-quality-qfit",
                    dest="manual_ext_low_fit_quality_qfit",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_low_fit_quality_qfit'],
                    help="qfit threshold above which a kept source is flagged low_fit_quality "
                         "(positions solid, flux unreliable). Default 0 = use the nmatch qfit ceiling.")
    parser.add_option("--manual-no-sky-clean-keep", dest="manual_sky_clean_keep",
                    action='store_false',
                    default=MANUAL_DEFAULTS['manual_sky_clean_keep'],
                    help="Disable the SKY-CLEAN vetting keep tier.  By default "
                         "(enabled), a source whose deep-i2d local emission floor "
                         "(robust 25th-pct annulus) is consistent with the field's "
                         "dark-sky reference is kept on prominence + S/N alone, "
                         "IGNORING qfit: where there is no emission, a high-qfit "
                         "source is a blend-degraded real star, not an emission "
                         "knot (Brick F182M clump: recovers 7/15 real stars the "
                         "qfit gate deleted).  Inert wherever the local floor is "
                         "elevated (real nebulosity), so emission regions are "
                         "unchanged.  Satstar-proximity and overshoot guards "
                         "still apply.")
    parser.add_option("--manual-sky-clean-max-sky-snr",
                    dest="manual_sky_clean_max_sky_snr",
                    type='float', default=MANUAL_DEFAULTS['manual_sky_clean_max_sky_snr'],
                    help="Sky-clean tier, global reference: local emission floor "
                         "must be <= this many dark-sky sigmas above the dark-sky "
                         "reference (default 2).  The local reference has its "
                         "own threshold, --manual-sky-clean-local-max-err.")
    parser.add_option("--manual-sky-clean-prom-min",
                    dest="manual_sky_clean_prom_min",
                    type='float', default=MANUAL_DEFAULTS['manual_sky_clean_prom_min'],
                    help="Sky-clean tier: minimum deep-i2d prominence (default 5).")
    parser.add_option("--manual-sky-clean-snr-min",
                    dest="manual_sky_clean_snr_min",
                    type='float', default=MANUAL_DEFAULTS['manual_sky_clean_snr_min'],
                    help="Sky-clean tier: minimum per-frame fit S/N, flux / flux_err (default 3).")
    parser.add_option("--manual-sky-clean-local-arcsec",
                    dest="manual_sky_clean_local_arcsec",
                    type='float', default=MANUAL_DEFAULTS['manual_sky_clean_local_arcsec'],
                    help="Sky-clean tier: also call a source clean when its "
                         "deep-i2d annulus floor is within --manual-sky-clean-local-max-err "
                         "i2d ERR of the 5th percentile of its surrounding tile of "
                         "this size (default 3 arcsec; 0 = global dark-sky "
                         "reference only).  A smooth bright plateau is clean; "
                         "PSF-scale emission structure or crowding is not.  "
                         "Needs the i2d ERR plane (skipped, with a log line, "
                         "without it).")
    parser.add_option("--manual-sky-clean-local-max-err",
                    dest="manual_sky_clean_local_max_err",
                    type='float', default=MANUAL_DEFAULTS['manual_sky_clean_local_max_err'],
                    help="Sky-clean tier, local reference: maximum (annulus "
                         "floor - tile 5th percentile) in units of the i2d ERR "
                         "(default 2; ~2.4 sigma of pixel scatter in the Brick "
                         "dark cloud, where ERR ~ 1.2x the scatter).  The global "
                         "test's --manual-sky-clean-max-sky-snr is in dark-sky "
                         "sigma.")
    parser.add_option("--manual-seed-round-max", dest="manual_seed_round_max",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_round_max'],
                    help="DAOStarFinder roundness bound for the i2d-augmented "
                         "RESIDUAL seed detection (roundlo=-x, roundhi=+x).  Default "
                         "0.5 (tight, rejects extended emission).  On STAR-dominated "
                         "fields loosen to ~1.0: faint companions sitting on a bright "
                         "neighbour's residual gradient are distorted and fail the "
                         "tight cut (Arches: ~3x more recovered).  Do NOT loosen on "
                         "emission fields (shape is what rejects emission knots).")
    parser.add_option("--manual-seed-round-loose-max", dest="manual_seed_round_loose_max",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_round_loose_max'],
                    help="Also admit i2d residual-seed detections with roundness up "
                         "to +-x, but only those whose annulus prominence on the "
                         "detection image is >= --manual-seed-round-loose-prom-min: "
                         "a distorted faint star rises above its local structure.  "
                         "Default 0 = off.  -1 = AUTO: 0.8 on star-dominated NIRCam "
                         "fields, 0 on an extended-emission target and on MIRI "
                         "(emission knots and diffraction-spike knots also pass "
                         "the prominence test).")
    parser.add_option("--manual-seed-round-loose-prom-min", dest="manual_seed_round_loose_prom_min",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_round_loose_prom_min'],
                    help="Prominence floor of the loose-roundness i2d seeds (default 5).")
    parser.add_option("--manual-seed-round-bright-max", dest="manual_seed_round_bright_max",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_round_bright_max'],
                    help="Also admit i2d residual-seed detections with roundness beyond "
                         "the tight and loose windows, up to +-x, but only bright and "
                         "prominent ones that the previous catalog left in the residual: "
                         "ERR S/N >= --manual-seed-round-bright-snr-min, annulus "
                         "prominence >= --manual-seed-round-bright-prom-min and "
                         "residual peak / data peak >= "
                         "--manual-seed-round-bright-frac-min and width >= "
                         "--manual-seed-round-bright-width-min.  Applies to the m7 seed "
                         "only.  Default 0 = off.  A run whose detection image has no "
                         "ERR plane or whose data co-add is missing gets no such "
                         "detection.")
    parser.add_option("--manual-seed-round-bright-snr-min", dest="manual_seed_round_bright_snr_min",
                    type='string', action='callback', callback=band_option_callback,
                    metavar='VALUE|BAND=VALUE,...',
                    default=MANUAL_DEFAULTS['manual_seed_round_bright_snr_min'],
                    help="ERR S/N floor of the bright-roundness i2d seeds (default 100).  A "
                         "number applies to every band; BAND=VALUE pairs (F212N=30,F480M=100) "
                         "set the bands they name and leave every other band at the default.  "
                         "The ERR differs between the bands: 30 suits F212N, and F480M keeps "
                         "the default 100 (docs/evidence/bright_seed_roundness).")
    parser.add_option("--manual-seed-round-bright-prom-min", dest="manual_seed_round_bright_prom_min",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_round_bright_prom_min'],
                    help="Prominence floor of the bright-roundness i2d seeds (default 50).")
    parser.add_option("--manual-seed-round-bright-frac-min", dest="manual_seed_round_bright_frac_min",
                    type='string', action='callback', callback=band_option_callback,
                    metavar='VALUE|BAND=VALUE,...',
                    default=MANUAL_DEFAULTS['manual_seed_round_bright_frac_min'],
                    help="Floor of the unsubtracted fraction (3x3 peak of the detection image "
                         "over the 3x3 peak of the data co-add, both background-subtracted) of "
                         "the bright-roundness i2d seeds (default 0.9).  A number applies to "
                         "every band; BAND=VALUE pairs (F212N=0.7,F480M=0.9) set the bands they "
                         "name and leave every other band at the default.")
    parser.add_option("--manual-seed-round-bright-satstar-excl-px",
                    dest="manual_seed_round_bright_satstar_excl_px",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_round_bright_satstar_excl_px'],
                    help="Drop a bright-roundness i2d seed within this many pixels (of the "
                         "detection co-add) of a replaced_saturated row of the band's own m6 "
                         "vetted catalog (default 0 = off; recipe 3).  A run whose reference "
                         "catalog is missing or has no replaced_saturated column gets no "
                         "bright-roundness seed while this is on.")
    parser.add_option("--manual-seed-round-bright-width-min", dest="manual_seed_round_bright_width_min",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_round_bright_width_min'],
                    help="Floor of the width across the short axis of a bright-roundness "
                         "i2d seed, in units of the PSF standard deviation (FWHM / 2.355; "
                         "default 0.60): a streak or a single-pixel spike is thinner than "
                         "a star.  0 = no cut.")
    parser.add_option("--manual-m7-seed-crossband-forced-det-min",
                    dest="manual_m7_seed_crossband_forced_det_min",
                    type='string', action='callback', callback=band_option_callback,
                    metavar='VALUE|BAND=VALUE,...',
                    default=MANUAL_DEFAULTS['manual_m7_seed_crossband_forced_det_min'],
                    help="Cross-band forced seed of the m7 own-band seed: a row of another "
                         "band's m6 vetted catalog that no seed row lies within one FWHM of "
                         "becomes a seed of this band when the 3x3 peak of this band's "
                         "detection image (m6 residual minus its background, MJy/sr) there "
                         "is at least this, away from holes and outside the predicted "
                         "footprint-mask disc of every saturated row of this band's m6 "
                         "vetted catalog.  0 = off (the default).  A number applies to "
                         "every band; BAND=VALUE pairs (F212N=100,F480M=0) set the bands they "
                         "name and leave every other band off.  The disc prediction is "
                         "fitted for F212N only; another band with a positive value stops "
                         "the run (docs/evidence/crossband_forced_seed).")
    parser.add_option("--manual-seed-sharp-lo", dest="manual_seed_sharp_lo",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_sharp_lo'],
                    help="DAOStarFinder sharpness lower bound for the residual seed "
                         "detection (default 0.4; star-field loosen ~0.2).")
    parser.add_option("--manual-seed-sharp-hi", dest="manual_seed_sharp_hi",
                    type='float', default=MANUAL_DEFAULTS['manual_seed_sharp_hi'],
                    help="DAOStarFinder sharpness upper bound for the residual seed "
                         "detection (default 1.2; star-field loosen ~1.5).")
    parser.add_option("--manual-ext-nmatch-confirm-maxpos-mas",
                    dest="manual_ext_nmatch_confirm_maxpos_mas",
                    type='float', default=MANUAL_DEFAULTS['manual_ext_nmatch_confirm_maxpos_mas'],
                    help="Position-stability guard for the multi-frame keep: only "
                         "keep if the across-exposure centroid scatter "
                         "hypot(std_ra,std_dec) <= this many mas.  Rejects "
                         "position-UNSTABLE spurious (cosmic-ray / noise "
                         "coincidences).  Does NOT reject extended emission (fixed "
                         "on-sky -> stable centroid).  Default 0 = off.")
    # Structure-noise prune + coarse-bg detection.  These shape/physics-based
    # discriminators reject broad extended-emission (PAH/nebulosity) bumps while
    # keeping faint point sources (which stay sharp and outpeak the local
    # structure regardless of brightness) -- unlike raising an S/N threshold,
    # which also kills faint real stars.  Previously only the miri_tuning path
    # set these; expose them so NIRCam LW (W51/Sickle/WD2) extended-emission
    # fields can enable them.  Default 0 = disabled (prior NIRCam behaviour).
    # The miri_tuning per-phase schedule still overrides these for MIRI.
    parser.add_option("--manual-struct-noise-x", dest="struct_x",
                    type='float', default=0.0,
                    help=("Structure-noise prune: keep a detection only if its peak "
                          "exceeds smoothed_bg + struct_x*real_noise + "
                          "struct_y*structure_noise.  struct_x scales the per-pixel "
                          "photon-noise term.  0 disables (default 0.0); NIRCam LW "
                          "PAH fields try ~2-3."))
    parser.add_option("--manual-struct-noise-y", dest="struct_y",
                    type='float', default=0.0,
                    help=("Structure-noise prune: struct_y scales the local STRUCTURE "
                          "noise (RMS of data-minus-smoothed-bg) -- the term that "
                          "rejects PAH/filament bumps while sparing point sources.  "
                          "0 disables (default 0.0); NIRCam LW try ~3-4."))
    parser.add_option("--extended-emission", dest="extended_emission",
                    action="store_true", default=None,
                    help=("Force extended-emission handling ON regardless of "
                          "--target: structure-noise prune (struct_x=1/struct_y=2), "
                          "emission noise-floor / prominence detection gates, and "
                          "coadd-seed protection.  Use for bright PAH/dust "
                          "nebulosity fields not in the built-in list "
                          "(w51/sickle/wd2/...)."))
    parser.add_option("--no-extended-emission", dest="extended_emission",
                    action="store_false",
                    help=("Force extended-emission handling OFF even for a target "
                          "that is in the built-in extended-emission list."))
    parser.add_option("--nircam-prom-m1", dest="nircam_prom_m1",
                    type='float', default=MANUAL_DEFAULTS['nircam_prom_m1'],
                    help=("Extended-emission NIRCam (w51/sickle/wd2) per-pass "
                          "prominence-reject threshold for the m1 (iter1) pass: drop "
                          "fits whose data core does not rise >= this * annulus-MAD "
                          "above the local emission.  0 disables (default).  Use a "
                          "CONSERVATIVE (low) value here -- iter1 has no background "
                          "model yet."))
    parser.add_option("--nircam-prom-m2", dest="nircam_prom_m2",
                    type='float', default=MANUAL_DEFAULTS['nircam_prom_m2'],
                    help=("Same as --nircam-prom-m1 but for the m2 (iter2) pass, which "
                          "detects on the iter1 source-subtracted residual.  Use a "
                          "more AGGRESSIVE (higher) value -- real stars stand out more "
                          "once iter1 sources are removed.  0 disables (default)."))
    parser.add_option("--nircam-prom-m3plus", dest="nircam_prom_m3plus",
                    type='float', default=MANUAL_DEFAULTS['nircam_prom_m3plus'],
                    help=("Same prominence gate for m3..m6 (the background-subtracted "
                          "passes).  0 disables (default)."))
    parser.add_option("--manual-detect-noise-floor-box", dest="detect_noise_floor_box",
                    type='int', default=MANUAL_DEFAULTS['detect_noise_floor_box'],
                    help=("Extended-emission NIRCam (w51/sickle/wd2) detection cost cut: "
                          "when >0, daofind detects on the S/N image data/floor at a "
                          "fixed --manual-detect-noise-floor-k, where floor = the local "
                          "noise map median-filtered over this many px.  Raises the "
                          "detection bar on bright clumpy emission (fewer fake stars to "
                          "FIT) without a global threshold hike.  0 = off (default; the "
                          "historical min-noise threshold).  Try 61."))
    parser.add_option("--manual-detect-noise-floor-k", dest="detect_noise_floor_k",
                    type='float', default=MANUAL_DEFAULTS['detect_noise_floor_k'],
                    help=("S/N threshold for --manual-detect-noise-floor-box (peak must "
                          "exceed k * local emission-noise floor).  Default 5."))
    parser.add_option("--manual-detect-noise-floor-i2dseed", dest="detect_noise_floor_i2dseed",
                    type='int', default=MANUAL_DEFAULTS['detect_noise_floor_i2dseed'],
                    help=("Also apply the emission-noise-floor detection to the i2d "
                          "coadd-augmented seed (default 0 = per-frame passes only, so "
                          "the deep coadd still recovers faint-on-emission stars the "
                          "per-frame cut drops).  Set 1 for the most aggressive cost cut "
                          "at the expense of faint completeness."))
    parser.add_option("--manual-coarse-bg-box", dest="coarse_bg_box",
                    type='int', default=MANUAL_DEFAULTS['coarse_bg_box'],
                    help=("Detect on a coarse-background-subtracted image: subtract a "
                          "<box>px median before daofind so faint stars on a bright "
                          "but smooth extended pedestal are not lost.  0 disables "
                          "(default 0); MIRI raw rounds use 51."))
    parser.add_option("--saturation-data-floor", dest="saturation_data_floor",
                    type='float', default=-1.0,
                    help=("Only treat a SATURATED-DQ pixel as un-fittable when its "
                          "data exceeds this floor.  Guards against JUMP/persistence "
                          "artifacts mis-tagged SATURATED on unsaturated sources, "
                          "which otherwise drop a seeded real star from every frame "
                          "(e.g. W51 F480M, peak ~355 vs true saturation >1e4).  "
                          "-1 (default) = per-filter auto (NIRCam table; MIRI/unlisted "
                          "-> mask all); 0 = mask all SATURATED; >0 = explicit floor."))
    parser.add_option("--truly-lost-saturation-in-fit",
                    dest="truly_lost_saturation_in_fit",
                    action="store_true", default=False,
                    help=("Restrict the manual-path fit mask and the near-saturation "
                          "veto to truly-lost saturation (SATURATED & DO_NOT_USE) "
                          "instead of the any-group SATURATED flag, so pixels "
                          "recovered by the ramp fit stay fittable (#418, #567).  "
                          "Default off: the fit mask and the veto use every "
                          "SATURATED pixel, as before.  Applies to the "
                          "manual/cataloging path only; the legacy crowdsource "
                          "step, the injection-recovery tests and the "
                          "cross-exposure coverage mask keep the raw flag.  "
                          "Recorded per frame as catalog header TLSATFIT.  The "
                          "two arms write the same product names and "
                          "--skip-if-done markers do not record the arm: run "
                          "this arm in its own basepath."),
                    )
    parser.add_option("--manual-group-min-sep-fwhm", dest="manual_group_min_sep_fwhm",
                    type='float', default=MANUAL_DEFAULTS['manual_group_min_sep_fwhm'],
                    help=("SourceGrouper grouping radius in FWHM (manual path; "
                          "applies while grouped fitting is on, the default; "
                          "see --no-group-fit).  Sources closer than this are fit "
                          "jointly.  Raise above 2.0 to jointly fit wider close "
                          "pairs that otherwise over-subtract in the valley "
                          "between them (default 2.0)."))
    parser.add_option("--resbg-mosaic-module", dest="resbg_mosaic_module",
                    default='',
                    help=("Module token of the iter3 residual mosaic to use as "
                          "the --use-iter3-residual-bg background (default: "
                          "'merged').  Targets whose whole-field co-add is a "
                          "single detector pass that detector (e.g. sickle LW "
                          "= 'nrcb')."),
                    metavar="resbg_mosaic_module")
    parser.add_option("--cutout-region", dest="cutout_region",
                    default='',
                    help=("Run the full per-exposure pipeline on only a small "
                          "cutout.  Either a DS9 .reg file (first region) or "
                          "'ra,dec,size' / 'ra,dec,w,h' (deg,deg,arcsec).  All "
                          "outputs are written under "
                          "<basepath>/cutouts/<label>/ so they never overwrite "
                          "full-frame photometry."),
                    metavar="cutout_region")
    parser.add_option("--cutout-label", dest="cutout_label",
                    default='',
                    help="Override the auto-derived cutout output-dir label.",
                    metavar="cutout_label")
    parser.add_option("--cutout-size-arcsec", dest="cutout_size_arcsec",
                    default=5.0, type='float',
                    help="Square cutout size (arcsec) for DS9 point regions / "
                         "fallback.  Default 5.0.",
                    metavar="cutout_size_arcsec")
    parser.add_option("--inject-stars", dest="inject_stars",
                    default='',
                    help=("Artificial-star truth table (ra, dec, "
                          "flux_jy_<FILTER>) to add to every cutout frame "
                          "before fitting (photometry/injection.py; the "
                          "reference-field regression tests).  Requires "
                          "--cutout-region."),
                    metavar="inject_stars")
    parser.add_option("--inject-seed", dest="inject_seed",
                    default=0, type='int',
                    help="Seed for the injected stars' photon-noise draw.",
                    metavar="inject_seed")
    # Fit saturated stars whose centres lie OUTSIDE this frame's FOV (from
    # regions_/saturated_stars_outside_fov[_locked].reg) so their wings are
    # subtracted.  Tri-state: default (None) -> ON for normal runs, OFF for
    # --cutout-region runs.  The two flags force it on/off regardless.
    parser.add_option("--fit-satstar-outside-fov", dest="fit_satstar_outside_fov",
                    default=None, action='store_true',
                    help=("Force-enable fitting of saturated stars outside the "
                          "frame FOV (default: on for full-frame runs, off for "
                          "--cutout-region runs)."),
                    metavar="fit_satstar_outside_fov")
    parser.add_option("--no-fit-satstar-outside-fov", dest="fit_satstar_outside_fov",
                    action='store_false',
                    help="Force-disable fitting of saturated stars outside the FOV.")
    parser.add_option("--satstar-partner-seed", dest="satstar_partner_seed",
                      action="store_true", default=False,
                      help="Seed satstar fits at positions where the same star "
                           "was accepted as a satstar in the near-degenerate "
                           "PARTNER band (pair-consistent substitution, Phase "
                           "A1). Default off = unchanged behavior.")
    parser.add_option("--satstar-sibling-seed", dest="satstar_sibling_seed",
                      action="store_true", default=False,
                      help="Seed satstar fits at the SAME band's consolidated "
                           "satstar positions, so an exposure that saw a star "
                           "below its saturation threshold still measures it "
                           "and the star gets a cross-exposure position "
                           "scatter (issue #925). Rows produced this way are "
                           "position-only: they never supply flux. Default "
                           "off = unchanged behavior.")
    parser.add_option("--deblend-satstars", dest="deblend_satstars",
                    default=False, action='store_true',
                    help=("ZEROFRAME-deblend merged saturated cores: in crowded GC "
                          "fields (gc2211) bright stars' saturated cores touch and "
                          "label as one component, so the single seed lands between "
                          "stars.  Load the matching _ramp.fits ZEROFRAME and split "
                          "each merged component into one seed per star.  Auto-degrades "
                          "to legacy where a frame has no sibling _ramp.fits."),
                    metavar="deblend_satstars")
    parser.add_option("--epsf", dest="epsf",
                    default=False,
                    action='store_true',
                    help="try to make & use an ePSF?", metavar="epsf")
    parser.add_option("--blur", dest="blur",
                    default=False,
                    action='store_true',
                    help="blur the PSF?", metavar="blur")
    parser.add_option("--proposal_id", dest="proposal_id",
                    default='2221',
                    help="proposal_id", metavar="proposal_id")
    parser.add_option("--target", dest="target",
                    default='brick',
                    help="target", metavar="target")
    parser.add_option("--instrument", dest="instrument",
                    default='',
                    help="Instrument override (nircam/niriss/miri). NIRISS shares "
                    "filter names with NIRCam so it cannot be inferred from the "
                    "filter; pass --instrument niriss for NIRISS runs. Empty = "
                    "auto (filter-name heuristic). Sets GC_INSTRUMENT_OVERRIDE and "
                    "redirects the per-filter tree to <target>/niriss/<FILTER>/.",
                    metavar="instrument")
    parser.add_option("--field", dest="field",
                    default=None,
                    help="Explicit field (e.g. '023' for proposal 2211 obs 023). "
                    "Required when a target maps to multiple fields under one "
                    "proposal (e.g. gc2211 has fields 023/028/046/049/050), "
                    "and when the target claims every observation of its "
                    "proposal with the fields.yaml wildcard (gc-treasury); "
                    "otherwise the field is derived from --target via "
                    "fields.field_token_for_run.", metavar="field")
    parser.add_option("--group", dest="group",
                      default=False,
                      action='store_true',
                      help=("LEGACY: grouped fitting AND a '_group' token in "
                            "every product name (a second, parallel product "
                            "set that the merge globs and the residual HiPS "
                            "builder skip).  The manual daophot path now fits "
                            "grouped by default with canonical names "
                            "(--no-group-fit to opt out), so this flag is only "
                            "needed to write a side-by-side '_group' set."))
    parser.add_option("--no-group-fit", dest="manual_group_fit",
                      default=MANUAL_DEFAULTS['manual_group_fit'],
                      action='store_false',
                      help=("Manual daophot path: fit every source on its own "
                            "(no photutils SourceGrouper), the pre-default "
                            "behaviour.  Grouped fitting is ON by default "
                            "(radius --manual-group-min-sep-fwhm, cap "
                            "--max-group-size) and keeps the canonical product "
                            "names; --group overrides this flag."))
    parser.add_option("--group-fit", dest="manual_group_fit",
                      default=MANUAL_DEFAULTS['manual_group_fit'],
                      action='store_true',
                      help="Manual daophot path: grouped fitting (the default).")
    parser.add_option("--manual-group-fit-lm-steps", dest="manual_group_fit_lm_steps",
                      type='int', default=MANUAL_DEFAULTS['manual_group_fit_lm_steps'],
                      help=("LevMar steps per grouped fit: the fit budget "
                            "(photutils fitter_maxiters = scipy leastsq maxfev) "
                            "becomes steps*(3*n_max+1), n_max = largest group in "
                            "the pass, so an n-source group keeps the step count "
                            "an isolated source gets at the photutils default "
                            "100 (default 25; 0 = flat 100).  At the flat 100, "
                            "27-32%% of grouped o105 F480M rows hit the budget "
                            "and most lost flux_err."))
    parser.add_option('--each-exposure', dest='each_exposure',
                      default=False, action='store_true',
                      help='Photometer each exposure (REQUIRED for new runs; '
                           'mosaic-mode photometry is deprecated as of '
                           '2026-05-25 -- it skips satstar fitting and '
                           'bypasses iter3 plumbing).',
                      metavar='each_exposure')
    parser.add_option('--each-suffix', dest='each_suffix',
                      default='destreak_o001_crf',
                      help='Suffix for the level-2 products', metavar='each_suffix')
    parser.add_option('--each-suffix-overrides', dest='each_suffix_overrides',
                      default=None,
                      help=('Per-filter override of --each-suffix as a CSV of '
                            'FILTER:suffix pairs, e.g. '
                            '"F187N:destreak_o007_crf,F210M:destreak_o007_crf". '
                            'Filters not listed use --each-suffix.  Manual path '
                            'only; lets one run mix input crfs per filter (sickle '
                            'SW=destreak, LW=align) while keeping the m7 '
                            'cross-band seed.'),
                      metavar='each_suffix_overrides')
    parser.add_option('--manual-crossband-ref-filter', dest='manual_crossband_ref_filter',
                      default='',
                      help=('Astrometric reference filter for the manual-path '
                            'cross-band merge (final multifilter step).  Must be '
                            'one of --filternames.  Default: auto-select the '
                            'reddest broad/medium band (e.g. sickle -> F480M).'),
                      metavar='manual_crossband_ref_filter')
    parser.add_option('--manual-crossband-ecsv-all-modules',
                      dest='manual_crossband_ecsv_all_modules',
                      default=MANUAL_DEFAULTS['manual_crossband_ecsv_all_modules'],
                      action='store_true',
                      help=('The m7 cross-band merge writes every module\'s '
                            'table as FITS, and the ECSV twin only for the '
                            'merged module (or for every module when the run '
                            'has no merged module); a skipped module\'s ECSV '
                            'from an earlier run is removed.  Set this to also '
                            'write the nrca/nrcb ECSVs (~1 h each on sgrb2).'))
    parser.add_option('--manual-crossband-seed-dedup-mas', type=float,
                      dest='manual_crossband_seed_dedup_mas', default=30.0,
                      help=('Dedup radius (mas) for the m7 cross-band union seed '
                            '(the per-band seed uses --manual-m7-seed-dedup-fwhm): '
                            'a star seen in N co-aligned filters appears N times '
                            'within ~25 mas, so the union is deduped to one seed '
                            'per star before fitting (avoids degenerate co-located '
                            'groups that split flux).  Stay below the SW blend '
                            'limit (~64 mas) so resolvable pairs survive.  0 '
                            'disables.  Default 30.'),
                      metavar='manual_crossband_seed_dedup_mas')
    parser.add_option('--manual-crossband-seed-min-filters', type=int,
                      dest='manual_crossband_seed_min_filters', default=MANUAL_DEFAULTS['manual_crossband_seed_min_filters'],
                      help=('STRINGENT m7 cross-band seed: only seed positions '
                            'independently confirmed (SNR>min, qfit<max) in >= this '
                            'many filters.  Prevents a single-band (or i2d-structure) '
                            'detection from being force-fit into all bands as a fake '
                            'multi-band source (2026-06-30 fix).  Default 2.  Set 1 '
                            'to restore the legacy union seed (NOT recommended).'),
                      metavar='manual_crossband_seed_min_filters')
    parser.add_option('--manual-crossband-seed-snr-min', type=float,
                      dest='manual_crossband_seed_snr_min', default=MANUAL_DEFAULTS['manual_crossband_seed_snr_min'],
                      help='Per-filter SNR threshold for m7 cross-band seed confirmation. Default 5.',
                      metavar='manual_crossband_seed_snr_min')
    parser.add_option('--manual-crossband-seed-qfit-max', type=float,
                      dest='manual_crossband_seed_qfit_max', default=MANUAL_DEFAULTS['manual_crossband_seed_qfit_max'],
                      help='Per-filter qfit ceiling for m7 cross-band seed confirmation. Default 0.2.',
                      metavar='manual_crossband_seed_qfit_max')
    parser.add_option('--manual-crossband-seed-max-sep-mas', type=float,
                      dest='manual_crossband_seed_max_sep_mas', default=MANUAL_DEFAULTS['manual_crossband_seed_max_sep_mas'],
                      help='Cross-filter match radius (mas) for m7 cross-band seed confirmation clustering. Default 30.',
                      metavar='manual_crossband_seed_max_sep_mas')
    parser.add_option('--manual-crossband-seed-min-frac', type=float,
                      dest='manual_crossband_seed_min_frac', default=MANUAL_DEFAULTS['manual_crossband_seed_min_frac'],
                      help=('Seed health (#981): the m7 cross-band seed is flagged as '
                            'collapsed when any band has fewer than this fraction of '
                            'its good m6 detections inside a kept cluster (bands '
                            'mis-registered by more than the match radius).  '
                            'Default %default.'),
                      metavar='manual_crossband_seed_min_frac')
    parser.add_option('--manual-crossband-seed-collapse-action', type='choice',
                      choices=['warn', 'raise'],
                      dest='manual_crossband_seed_collapse_action', default=MANUAL_DEFAULTS['manual_crossband_seed_collapse_action'],
                      help=("What a collapsed m7 cross-band seed does: 'warn' prints "
                            "a WARNING and continues; 'raise' stops the run "
                            'before the m7 compute is spent.  Default %default.'),
                      metavar='manual_crossband_seed_collapse_action')
    parser.add_option('--manual-m7-seed-own-band', dest='manual_m7_seed_own_band',
                      action='store_true',
                      default=MANUAL_DEFAULTS['manual_m7_seed_own_band'],
                      help="Seed each band's m7 fit from the cross-band seed UNION "
                           "that band's own m6 vetted catalog, plus daofind on its "
                           "m6 residual - bg mosaic.  Default (neither flag) = "
                           "AUTO: on for star-dominated NIRCam fields, off on an "
                           "extended-emission target and for MIRI filters.")
    parser.add_option('--no-manual-m7-seed-own-band', dest='manual_m7_seed_own_band',
                      action='store_false',
                      help="Seed each band's m7 fit from the cross-band seed alone. "
                           "The own-band sources the union restores are "
                           "confirmed by an independent visit 0.4-0.8x as often "
                           "as the ones m7 already has, depending on band (full "
                           "Brick field; docs/evidence/faint_m7_seed_union).")
    parser.add_option('--manual-m7-seed-own-band-companion-fwhm',
                      dest='manual_m7_seed_own_band_companion_fwhm', type='float',
                      default=MANUAL_DEFAULTS['manual_m7_seed_own_band_companion_fwhm'],
                      help='With --manual-m7-seed-own-band: own-band sources within '
                           'this many PSF FWHM of a much brighter seed source are not '
                           'added (PSF-ring fits).  0 disables.  Default 2.5.')
    parser.add_option('--manual-m7-seed-own-band-companion-max-ratio',
                      dest='manual_m7_seed_own_band_companion_max_ratio', type='float',
                      default=MANUAL_DEFAULTS['manual_m7_seed_own_band_companion_max_ratio'],
                      help='The companion cut leaves out an own-band source only when '
                           'its flux is below this fraction of the neighbour\'s.  1.0 '
                           'cuts every fainter source within the radius.  Default 0.1.')
    parser.add_option('--manual-m7-seed-own-band-companion-keep-snr',
                      dest='manual_m7_seed_own_band_companion_keep_snr', type='string',
                      action='callback', callback=band_option_callback,
                      metavar='VALUE|BAND=VALUE,...',
                      default=MANUAL_DEFAULTS['manual_m7_seed_own_band_companion_keep_snr'],
                      help='Far-companion exemption of the companion cut: an own-band '
                           'source the cut would leave out is added when its m6 '
                           'flux / flux_err is at least this and every brighter seed '
                           'source that triggers the cut is at least '
                           '--manual-m7-seed-own-band-companion-keep-fwhm away and '
                           'unsaturated.  A number applies to every band; BAND=VALUE '
                           'pairs (F212N=50,F480M=0) set the bands they name and leave '
                           'every other band at the default.  0 = off (the default).  '
                           'The S/N of a source depends on the band: 50 suits F212N '
                           '(docs/evidence/m7_companion_keep), and at F480M it adds '
                           '2406 rows to o045 where F212N gets 53 (both counted at 1.75 '
                           'FWHM), so give F480M 0.')
    parser.add_option('--manual-m7-seed-own-band-companion-keep-fwhm',
                      dest='manual_m7_seed_own_band_companion_keep_fwhm', type='float',
                      default=MANUAL_DEFAULTS['manual_m7_seed_own_band_companion_keep_fwhm'],
                      help='Minimum separation, in PSF FWHM, of the exemption above.  '
                           'Default 1.5.')
    parser.add_option('--manual-m7-seed-dedup-fwhm',
                      dest='manual_m7_seed_dedup_fwhm', type='float',
                      default=MANUAL_DEFAULTS['manual_m7_seed_dedup_fwhm'],
                      help='With --manual-m7-seed-own-band: the cross-band to own-band '
                           'match radius of the band seed is max(match radius, this x '
                           'FWHM), and own-band sources within this many FWHM of a '
                           'cross-band position or of a brighter own-band source are '
                           'not added (one star, two seeds).  0 disables (the default until '
                           'the production seeds are rerun); 0.5 is the intended value.  '
                           'Not --manual-crossband-seed-dedup-mas, the dedup of the older '
                           'union seed.')
    parser.add_option('--xepoch-field', dest='xepoch_field',
                      default=MANUAL_DEFAULTS['xepoch_field'],
                      help='Cross-epoch m7 seed (off by default): the observation '
                           'of the OTHER epoch whose m7 vetted merged catalog of '
                           'the same band seeds this run\'s m7.  Those rows stay '
                           'in the per-exposure fit (keep_in_fit) so neighbours '
                           'are fitted jointly; the catalog lists them by the '
                           'production dedup / overshoot / flux rules.  Needs '
                           '--xepoch-proposal-id and --xepoch-target.')
    parser.add_option('--xepoch-proposal-id', dest='xepoch_proposal_id',
                      default=MANUAL_DEFAULTS['xepoch_proposal_id'],
                      help='Proposal of the --xepoch-field observation.')
    parser.add_option('--xepoch-target', dest='xepoch_target',
                      default=MANUAL_DEFAULTS['xepoch_target'],
                      help='Target (fields registry name) of the --xepoch-field '
                           'observation; its basepath holds the catalog.')
    parser.add_option('--manual-start-phase', dest='manual_start_phase',
                      default='',
                      help=('Start the manual pipeline partway through (e.g. '
                            '"m7") reusing on-disk products from earlier phases, '
                            'so the big multifilter run can be split into small '
                            'per-filter jobs (m12..m6) + one finalize job (m7 + '
                            'cross-band merge).  Requires the previous phase '
                            'complete on disk.'),
                      metavar='manual_start_phase')
    parser.add_option('--manual-stop-after-phase', dest='manual_stop_after_phase',
                      default='',
                      help=('Run the manual pipeline only through this phase '
                            '(inclusive), then stop.  Combined with '
                            '--manual-start-phase this runs exactly one phase per '
                            'job -- the unit the per-frame SLURM fan-out '
                            '(submit_cataloging_perframe.sh) schedules.'),
                      metavar='manual_stop_after_phase')
    parser.add_option('--manual-frame-shard', dest='manual_frame_shard',
                      default='',
                      help=('"I/N": in the per-frame fit, process only frames '
                            'whose index %% N == I.  Lets one phase be fanned out '
                            'across N independent small SLURM array tasks.  Default '
                            'empty = fit all frames (monolithic).'),
                      metavar='manual_frame_shard')
    parser.add_option('--manual-skip-finalize', dest='manual_skip_finalize',
                      default=False, action='store_true',
                      help=('Fan-out worker mode: fit the (sharded) frames and '
                            'write per-frame completion markers, then STOP before '
                            'the per-phase barrier (reconcile/merge/vet/residual/'
                            'bg).  Pairs with --manual-finalize-only.'))
    parser.add_option('--manual-finalize-only', dest='manual_finalize_only',
                      default=False, action='store_true',
                      help=('Barrier job: do NOT fit frames; verify every '
                            'candidate frame has its phase completion marker '
                            '(hard-crash on any miss -> no silent exposure drop), '
                            'then run the per-phase barrier over the per-frame '
                            'products already on disk.'))
    parser.add_option('--allow-partial-modules', dest='allow_partial_modules',
                      default=False, action='store_true',
                      help=('Let --manual-finalize-only run with a --modules list '
                            'that does not cover every module the field has '
                            'per-frame catalogs for (normally a REFUSAL: a '
                            'truncated list stamps a half-field catalog '
                            'complete).  Deliberate single-module finalizes '
                            'only; ALSO requires ALLOW_PARTIAL_MODULES=1 in the '
                            'environment.'))
    parser.add_option('--no-forced-fill-m8', dest='forced_fill_m8',
                      default=True, action='store_false',
                      help=('Skip the inline m8 forced cross-band fill at the end of '
                            'the multifilter finalize (m7 + cross-band merge).  Use '
                            'when the m8 fill is fanned out into per-filter jobs '
                            '(perfilter_m8.sbatch + m8_merge_partials.py) instead, '
                            'since the monolithic fill over all 264 frames overruns '
                            'the 18h wall.'))
    parser.add_option('--manual-m8-partial', dest='manual_m8_partial',
                      default=False, action='store_true',
                      help=('With --manual-start-phase=m8 and a single --filternames '
                            'entry: run the forced cross-band fill for that one band '
                            'only and write a partial catalog '
                            '(..._resbgsub_m8_partial_<FILT>.fits) instead of the '
                            'combined m8.  Lets the m8 fill (which otherwise sweeps '
                            'all 264 frames serially and overruns the 18h wall) fan '
                            'out into 5 independent per-filter jobs; '
                            'scripts/reduction/m8_merge_partials.py column-merges '
                            'them into the final ..._resbgsub_m8.fits.'))
    parser.add_option('--no-m8-spike-flag', dest='m8_spike_flag',
                      default=True, action='store_false',
                      help=('Skip the diffraction-spike artifact flag columns '
                            '(spike_wedge, single_band_crowd, spike_artifact, '
                            'n_real_bands) added to the m8_dedup catalog '
                            '(spike_flag.flag_m8_spike_artifacts).  Env '
                            'M8_SPIKE_FLAG=0 also disables.  Rows are never removed.'))
    parser.add_option('--no-m8-dedup', dest='m8_dedup',
                      default=True, action='store_false',
                      help=('Skip the post-m8 split-source de-duplication '
                            '(dedup_catalog.dedup_merged_catalog).  By default the '
                            'combined m8 is de-duplicated into a sibling '
                            '..._resbgsub_m8_dedup.fits: crowded-field cross-band '
                            'merges split a single star into two reference rows; the '
                            'dedup collapses complementary-coverage pairs while '
                            'preserving resolved binaries.'))
    parser.add_option('--m8-dedup-winner-emag-ratio',
                      dest='m8_dedup_winner_emag_ratio',
                      default=None, type='float',
                      help=('Winner hysteresis for the m8 dedup (#1278): a '
                            'merged row keeps its primary row\'s own measurement '
                            'of a band unless the other member\'s emag_ab is '
                            'below RATIO times the primary\'s (e.g. 0.8).  '
                            'Default: off, the lowest-emag member always wins.'),
                      metavar='RATIO')
    parser.add_option('--m8-dedup-band-resolve-mas',
                      dest='m8_dedup_band_resolve_mas',
                      default=None,
                      help=('Resolved-in-band guard for the m8 dedup (#1278): two '
                            'rows that a band detects independently at '
                            'skycoord_<band> positions further apart than this '
                            'are not merged whatever their magnitudes.  A number '
                            '(all bands) or BAND=MAS,... (e.g. f212n=60).  '
                            'Default: off.'),
                      metavar='MAS')
    parser.add_option('--seed-catalog', dest='seed_catalog',
                      default='',
                      help='Optional seed catalog for a seeded photometry rerun', metavar='seed_catalog')
    parser.add_option('--iteration-label', dest='iteration_label',
                      default='',
                      help='Optional iteration label to embed in output filenames', metavar='iteration_label')
    parser.add_option('--postprocess-residuals', dest='postprocess_residuals',
                      default=False,
                      action='store_true',
                      help='Apply negative-pixel masking and saturated-star infill before detection')
    parser.add_option('--basic-only', dest='basic_only',
                      default=False,
                      action='store_true',
                      help='Run only BASIC daophot photometry and residual generation')
    parser.add_option('--residual-negative-threshold', dest='residual_negative_threshold',
                      default=0.0,
                      type='float',
                      help='Pixels below this threshold are replaced with Gaussian infill before detection')
    parser.add_option('--local-snr-threshold', dest='local_snr_threshold',
                      default=MANUAL_DEFAULTS['local_snr_threshold'],
                      type='float',
                      help='Per-source local S/N threshold for retaining DAO detections')
    parser.add_option('--daofind-roundlo', dest='daofind_roundlo',
                      default=-1.0,
                      type='float',
                      help='DAOStarFinder roundness lower bound')
    parser.add_option('--daofind-roundhi', dest='daofind_roundhi',
                      default=1.0,
                      type='float',
                      help='DAOStarFinder roundness upper bound')
    parser.add_option('--satstar-artifact-ratio', dest='satstar_artifact_ratio',
                      default=1.0, type='float',
                      help='Reject post-fit sources where dao_model[y,x] '
                           '< RATIO * satstar_model[y,x] inside the gate. '
                           'Default 1.0 rejects fits dimmer than the artifact. '
                           'Set to 0 to disable.')
    parser.add_option('--satstar-artifact-sigK', dest='satstar_artifact_sigK',
                      default=3.0, type='float',
                      help='Sigma multiplier on median ERR for the gate. '
                           'Filter only applies where '
                           'satstar_model[y,x] > SIGK * median(err). '
                           'Default 3.')
    parser.add_option('--satstar-oversub-clamp-percentile',
                      dest='satstar_oversub_clamp_percentile',
                      default=10.0, type='float',
                      help='Percentile of data/model used as the over-subtraction '
                           'clamp scale for OUT-OF-FIELD (forced) saturated stars: '
                           'a smaller value enforces model<=data on a larger fraction '
                           'of the >5sigma footprint (10 -> 90%% of pixels, 1 -> 99%%, '
                           '0 -> every pixel), under-subtracting slightly instead of '
                           'leaving deep negative spike residuals. Default 10. Lower '
                           '(e.g. 1-2) for single-detector LW filters over bright '
                           'background (F335M).')
    parser.add_option("--satstar-ramp-recover", dest="satstar_ramp_recover",
                      default=False, action='store_true',
                      help=('Recover the saturated-star rim from the per-pixel ramp '
                            'SLOPE (sibling _ramp.fits, all groups), LOCALLY '
                            'calibrated to cal units.  cal is proportional to the '
                            'ramp-fit slope, not group-0, so this is flat-to-~4%% and '
                            'crowding-immune where --satstar-zeroframe-recover (group-0 '
                            'self-cal) drifts/blows up under crowding or deep ramps.  '
                            'Recovers pixels group-0 calls deep-core + yields physical '
                            'rim profiles.  Deep core (railed at group-0) falls back to '
                            'group-0 recovery then model.  No-op where no _ramp.fits '
                            'exists.  Preferred over zeroframe when set.'))
    parser.add_option("--satstar-zeroframe-recover", dest="satstar_zeroframe_recover",
                      default=False, action='store_true',
                      help=('Recover the charge-migration-INFLATED rim of the most-'
                            'saturated stars from the ramp first read (sibling '
                            '_ramp.fits group-0): replace the saturated rim with '
                            'R*group0 (R=median cal/group0 over bright unsat px) so '
                            'the PSF-subtracted residual no longer leaves a positive '
                            'ring/dot.  Deep core (group-0 also saturated) falls back '
                            'to model-replacement.  No-op where no _ramp.fits exists.'))
    parser.add_option("--satstar-zeroframe-dilate", type='int',
                      dest="satstar_zeroframe_dilate", default=3,
                      help=('Dilation (px) of the DQ-SATURATED mask for the ZEROFRAME '
                            'rim recovery, to catch charge-migration pixels spreading '
                            'beyond the hard DQ flag.  Default 3.'),
                      metavar="satstar_zeroframe_dilate")
    parser.add_option('--skip-mosaic-each-exposure-residuals',
                      dest='skip_mosaic_each_exposure_residuals',
                      default=False,
                      action='store_true',
                      help='After --each-exposure, resample all per-exposure residuals into a residual_i2d product by default; this parameter skips that step. Residual kinds are auto-determined based on enabled photometry types.')
    parser.add_option('--manual-gc-superseded-perframe',
                      dest='manual_gc_superseded_perframe',
                      default=MANUAL_DEFAULTS['manual_gc_superseded_perframe'],
                      action='store_true',
                      help=('At each phase barrier, delete the per-frame images '
                            'the barrier makes unreachable: this phase\'s '
                            '*_mergedcat_{residual,model}.fits (their i2d has '
                            'just been written) and the PREVIOUS phase\'s '
                            '*_{residual,model}.fits (their mergedcat build '
                            'finished a barrier ago).  This phase\'s own raw '
                            'pair and every mosaic are kept.  ON by default; '
                            'the same selection is available offline via '
                            'scripts/maintenance/prune_products.py.'))
    parser.add_option('--no-manual-gc-superseded-perframe',
                      dest='manual_gc_superseded_perframe',
                      action='store_false',
                      help=('Keep every intermediate phase\'s per-frame '
                            'residual/model scaffolding on disk for '
                            'inspection, instead of deleting a phase\'s raw '
                            'pair once the next phase\'s mosaic exists.'))
    parser.add_option('--manual-keep-intermediate-model-i2d',
                      dest='manual_keep_intermediate_model_i2d',
                      default=MANUAL_DEFAULTS['manual_keep_intermediate_model_i2d'],
                      action='store_true',
                      help=('By default the manual pipeline builds the merged-catalog '
                            'MODEL i2d mosaic (a 192-frame resample, ~20 min) only on the '
                            'FINAL phase -- intermediate model i2d are display-only, never '
                            'staged (release ships the highest iteration) and read by no '
                            'pipeline logic, so skipping them saves ~1 resample per '
                            'intermediate phase (~5 per filter). Set this to restore the '
                            'old behaviour of writing the model i2d every phase.'))
    parser.add_option('--manual-model-i2d-all-modules',
                      dest='manual_model_i2d_all_modules',
                      default=MANUAL_DEFAULTS['manual_model_i2d_all_modules'],
                      action='store_true',
                      help=('The final phase builds the merged-catalog MODEL i2d '
                            'for the merged module only -- the one a release '
                            'stages -- or for every module when the run has no '
                            'merged module (a disjoint field). Set this to also '
                            'build the nrca/nrcb model i2d (display-only; ~half '
                            'of the model resample time).'))
    parser.add_option('--manual-keep-intermediate-smoothed-bg',
                      dest='manual_keep_intermediate_smoothed_bg',
                      default=MANUAL_DEFAULTS['manual_keep_intermediate_smoothed_bg'],
                      action='store_true',
                      help=('By default each phase barrier deletes the smoothed-'
                            'residual background mosaic '
                            '(*_mergedcat_residual_smoothed_bg_i2d.fits) from two '
                            'phases back: a phase reads only its predecessor\'s '
                            'map, so a completed run keeps the last two.  Residual '
                            'and model mosaics are kept regardless.  Set this to '
                            'keep every phase\'s map.'))
    parser.add_option('--manual-xexp-audit', dest='manual_xexp_audit',
                      default=MANUAL_DEFAULTS['manual_xexp_audit'],
                      action='store_true',
                      help=('After the m2 per-frame merge, add ncover, nfound and '
                            'single_exposure to the merged catalog: how many '
                            'exposures cover each source, how many carry it, and '
                            'whether a bright or saturated source is carried by '
                            'one exposure of two or more that cover it.  Adds '
                            'columns only.  ON by default.'))
    parser.add_option('--no-manual-xexp-audit', dest='manual_xexp_audit',
                      default=MANUAL_DEFAULTS['manual_xexp_audit'],
                      action='store_false',
                      help='Skip the cross-exposure audit columns.')
    parser.add_option('--manual-xexp-single-snr', dest='manual_xexp_single_snr',
                      type='float', default=MANUAL_DEFAULTS['manual_xexp_single_snr'],
                      help=('single_exposure flags sources with a merged S/N of '
                            'at least this (and in the brightest '
                            '--manual-xexp-single-top-pct percent of the sources two '
                            'or more exposures cover), or any saturated source.'))
    parser.add_option('--manual-xexp-single-top-pct',
                      dest='manual_xexp_single_top_pct', type='float',
                      default=MANUAL_DEFAULTS['manual_xexp_single_top_pct'],
                      help=('single_exposure flags only sources whose merged flux '
                            'is in the brightest this-many percent of the sources '
                            'two or more exposures cover (or any saturated '
                            'source); 100 switches the rank cut off.'))
    parser.add_option('--bundle-size', dest='bundle_size',
                      default=1, type='int',
                      help='Number of consecutive per-exposure iterations each SLURM array task handles (default 1 = one exposure per task).')
    parser.add_option('--skip-if-done', dest='skip_if_done',
                      default=False, action='store_true',
                      help='In --each-exposure mode, skip any exposure whose main output catalog already exists.')
    parser.add_option('--finalize-only', dest='finalize_only',
                      default=False, action='store_true',
                      help='Skip photometry and only run mosaic_each_exposure_residuals for the filter/module/iteration labels requested.')
    parser.add_option('--iteration-labels', dest='iteration_labels',
                      default='',
                      help='Comma-separated iteration labels for --finalize-only (empty entry = None). Example: ",iter2" runs both None and iter2.')
    parser.add_option('--list-missing-tasks', dest='list_missing_tasks',
                      default=False, action='store_true',
                      help='Enumerate --each-exposure work and print a comma-separated SLURM --array spec of only the bundled task indices that still need to run. Writes only the spec to stdout; logs go to stderr.')
    parser.add_option('--max-group-size', dest='max_group_size',
                      default='10', type='string',
                      help=("Cap on photutils SourceGrouper group size.  Must be "
                            "EXPLICIT: 'unlimited' (no cap) or a POSITIVE integer. "
                            "The value 0 is REJECTED -- it was ambiguous (read as "
                            "'no grouping' but actually meant 'unlimited group "
                            "size').  Groups larger than the cap are split into "
                            "spatially coherent sub-groups via principal-axis "
                            "sorting before the joint fit.  Default 10, set with "
                            "grouped fitting on by default in the manual path: "
                            "the joint LevMar cost grows roughly cubically with "
                            "group size, and uncapped groups of 50-100+ sources "
                            "(brick LW iter3 cross-band union seeds) hit the "
                            "96 h wall.  Production m7 seed lists measured "
                            "2026-10 reach 12 sources (o105 hybpsf F480M), so "
                            "the cap rarely binds there."))
    parser.add_option('--n-seed-chunks', dest='n_seed_chunks',
                      default=1, type='int',
                      help=('Split the seed catalog into N image-pixel tiles '
                            'and fit only the seeds in this chunk\'s tile.  '
                            'Combine with --seed-chunk-index.  Output filenames '
                            'gain a _chunkXXofYY token between the iter token '
                            'and _daophot_*; merge_catalogs.py vstacks chunks '
                            'back into one per-frame catalog.'))
    parser.add_option('--seed-chunk-index', dest='seed_chunk_index',
                      default=0, type='int',
                      help='Zero-based chunk index in [0, --n-seed-chunks).')
    parser.add_option('--parallel-workers', dest='parallel_workers',
                      default=1, type='int',
                      help=('EXPERIMENTAL: parallelize per-source PSF fitting '
                            'across N forked worker processes (default 1 = '
                            'serial, original behavior).  Sources are chunked '
                            'by SourceGrouper output so spatially overlapping '
                            'sources stay in the same chunk and never get '
                            'double-fit.  Off by default; only takes effect '
                            'when >1.  Validate against the serial path before '
                            'switching production jobs.'))
    parser.add_option('--parallel-chunk-size', dest='parallel_chunk_size',
                      default=100, type='int',
                      help=('Target sources per chunk when --parallel-workers '
                            '> 1.  Larger = fewer fork events but coarser '
                            'load-balance; ~100 is reasonable for nrca1-class '
                            'frames.'))
    parser.add_option('--mergedcat-render-threads', dest='mergedcat_render_threads',
                      default=1, type='int',
                      help=('EXPERIMENTAL: render the per-frame merged-catalog '
                            'residual/model images (build_mergedcat_residuals) '
                            'across N threads.  Default 1 = serial, byte-identical '
                            'to the pre-parallel path.  Deliberately a SEPARATE '
                            'knob from --parallel-workers (which every production '
                            'sbatch sets from $SLURM_CPUS_PER_TASK) so merging '
                            'does not silently enable the threaded render on live '
                            'jobs -- validate byte-identity against the serial '
                            'path before raising it.'))
    parser.add_option('--mergedcat-render-procs', dest='mergedcat_render_procs',
                      default=1, type='int',
                      help=('Render the per-frame merged-catalog residual/model '
                            'images (build_mergedcat_residuals) in N forked '
                            'processes.  Default 1 = serial.  Frames are '
                            'gathered in frame order, so the output is identical '
                            'to the serial path (#1230).  Unlike the threads of '
                            '--mergedcat-render-threads, the processes are not '
                            'serialized by the GIL or by scipy\'s FITPACK lock; '
                            'takes precedence over that option.  Each process '
                            'adds one frame\'s working arrays to the memory in '
                            'use.'))
    parser.add_option('--forced-fill-procs', dest='forced_fill_procs',
                      default=1, type='int',
                      help=('Prepare and force-fit the m8 forced fill\'s frames '
                            'in N forked processes.  Default 1 = serial.  The '
                            'per-frame fluxes and variances are summed in frame '
                            'order, so the m8 catalog is identical to the serial '
                            'path (#1230).  Each process adds one prepared '
                            'frame to the memory in use.'))
    parser.add_option('--forced-fill-bkg-scatter', dest='forced_fill_bkg_scatter',
                      default=False, action='store_true',
                      help=('Add each m8 forced-fill source\'s local background '
                            'scatter (1.4826 MAD of the frame data in a 2.5-4.5 '
                            'FWHM annulus, inner radius at least 4 pixels, with '
                            'median ERR^2 subtracted) to the per-pixel crf ERR '
                            'in quadrature, so forced_snr, flux_ulim, emag_ab '
                            'and the detection cut rest on the larger error.  '
                            'Writes forced_bkg_sigma_<filter> (per pixel) and '
                            'forced_bkg_nframes_<filter>.  Default off: the crf '
                            'ERR holds no term for background structure and '
                            'the m8 limits on bright extended emission are '
                            'deeper than the local noise (#1120).'))
    parser.add_option('--forced-fill-nbrsub', dest='forced_fill_nbrsub',
                      default=False, action='store_true',
                      help=('Fit each m8 forced-fill frame with its own m7 '
                            'star-only model removed, and add back the m7 '
                            'sources within 40 mas of a target, so the other '
                            'stars of the band stop contributing to the fit.  '
                            'Needs the m7 per-frame model and catalogue; a '
                            'frame without both is fitted unsubtracted and '
                            'left out of the combine of any target that has '
                            'a subtracted frame; a target with none is not '
                            'promoted.  Writes forced_nbrsub_<filter> and '
                            'forced_near_m7_sep_<filter>.  Default off '
                            '(#1284).'))
    parser.add_option('--forced-fill-nrand', dest='forced_fill_nrand',
                      default=0, type='int',
                      help=('Fit N random blank positions per band in the m8 '
                            'forced fill and scale every target\'s error by '
                            'the 16-84 percentile half-width of their '
                            'flux/error (at least 1), so forced_snr, '
                            'flux_ulim and the detection cut rest on the '
                            'measured scatter.  Writes forced_err_scale_ and '
                            'forced_snr_raw_<filter>.  Default 0 = off; needs '
                            '--forced-fill-nbrsub (warns without it) '
                            '(#1284).'))
    (options, args) = parser.parse_args()

    # The m8 dedup runs at the end of the m8 phase, inside a handler that logs
    # a failure and carries on; a malformed option would cost the dedup product
    # only after the whole fill.  Reject it here instead (#1278).
    from jwst_gc_pipeline.photometry.dedup_catalog import (
        check_winner_emag_ratio, parse_band_resolve_mas)
    try:
        check_winner_emag_ratio(options.m8_dedup_winner_emag_ratio)
        parse_band_resolve_mas(options.m8_dedup_band_resolve_mas)
    except ValueError as _dedup_err:
        parser.error(f"--m8-dedup-*: {_dedup_err}")

    # Instrument override (NIRISS): filter names are shared with NIRCam, so the
    # instrument must be stated explicitly.  Set the process-global env override
    # (consulted by naming._instrument_from_filter/_inst_token/_svo_filter_id and
    # the fwhm_table_path / basepath selection) BEFORE any of those run.
    if getattr(options, 'instrument', ''):
        os.environ['GC_INSTRUMENT_OVERRIDE'] = options.instrument.strip().lower()
        print(f"cataloging: instrument override -> {os.environ['GC_INSTRUMENT_OVERRIDE']}")

    # Production run guard: refuse to run cataloging on an untagged or dirty tree
    # (so every catalog carries a real release tag) unless GC_ALLOW_DEV is set for
    # a development run.  See jwst_gc_pipeline/versioning/tags.py.
    from jwst_gc_pipeline.versioning.tags import assert_runnable_version
    _run_tag = assert_runnable_version('cataloging')
    print(f"cataloging: running under pipeline tag {_run_tag}")
    from jwst_gc_pipeline.versioning.env_switches import collect_env_switches
    print(f"cataloging: environment switches {collect_env_switches()}", flush=True)

    # Mosaic-mode photometry is retired: it cannot fit saturated stars (the
    # DQ_SATURATED gate only means something in the per-frame cal files) and
    # every later feature assumes per-frame inputs.  Require --each-exposure.
    # --finalize-only is exempt; it only mosaics existing per-frame residuals.
    if (not options.each_exposure
            and not options.finalize_only
            and not options.list_missing_tasks):
        raise SystemExit(
            'mosaic-mode photometry (no --each-exposure) is deprecated. '
            'It cannot run satstar fitting (no per-frame DQ) and bypasses '
            'iter3/postprocess/force-union plumbing.  Re-invoke with '
            '--each-exposure.  See project_satstar_artifact_filter and '
            'project_seed_union_stale_data memories for rationale.'
        )

    # Validate chunking args and fold the chunk token into iteration_label so
    # every downstream filename composition (catalog, residual, satstar,
    # diagnostic plots) automatically picks it up without further plumbing.
    if options.n_seed_chunks and int(options.n_seed_chunks) > 1:
        n_chunks = int(options.n_seed_chunks)
        chunk_index = int(options.seed_chunk_index)
        if chunk_index < 0 or chunk_index >= n_chunks:
            raise SystemExit(
                f'--seed-chunk-index={chunk_index} out of range '
                f'for --n-seed-chunks={n_chunks}')
        chunk_tok = _chunk_token(chunk_index, n_chunks)
        if options.iteration_label:
            options.iteration_label = f'{options.iteration_label}{chunk_tok}'
        else:
            # Bare-chunk (no base iter label) is meaningful for ad-hoc runs
            # but unusual; tag the label so output files don't collide.
            options.iteration_label = chunk_tok.lstrip('_')
        # Also fold into the comma-separated --iteration-labels (used by
        # --finalize-only) when set, so chunked finalize calls find the
        # correct per-chunk filenames.
        if options.iteration_labels:
            options.iteration_labels = ','.join(
                (f'{tok}{chunk_tok}' if tok else chunk_tok.lstrip('_'))
                for tok in options.iteration_labels.split(','))

    filternames = options.filternames.split(",")
    modules = options.modules.split(",")
    proposal_id = options.proposal_id
    target = options.target

    nvisits = field_registry.nvisits()
    # One registry: jwst_gc_pipeline/fields.yaml.  Proposal 2221 numbers its
    # brick and cloudc MIRI pointings opposite to its NIRCam ones, so the
    # mapping is per-instrument.
    instrument = ('miri' if 'mirimage' in [str(m).lower() for m in modules]
                  else 'nircam')
    # When multiple fields share a target (e.g. proposal 2211 / gc2211 has
    # 5 GC pointings 023/028/046/049/050), the inverted mapping collapses to
    # one entry, so prefer the explicit --field value when it's available.
    # `field_token_for_run` supplies the rest, and refuses to hand back the
    # registry's '*' wildcard: `field` is interpolated into ~40 product-name
    # f-strings as `-o{field}`, so a wildcard-owning proposal (10678) would
    # WRITE `-o*` into every mosaic, catalog and smoothed-background filename.
    if getattr(options, 'field', None):
        field = str(options.field)
    else:
        field = field_registry.field_token_for_run(target, proposal_id, instrument)

    # The field's cataloging recipe (settings it was validated with), applied by
    # run_manual_pipeline when it reaches a phase the recipe covers.
    from jwst_gc_pipeline.photometry import catalog_recipes
    catalog_recipes.prepare(parser, sys.argv[1:], target, proposal_id,
                            instrument, filternames)

    # Module restrictions per proposal/field/filter for single-module datasets
    # Sickle is NRCB-only (SUB640 subarray) but detectors differ by wavelength:
    # - Short-wavelength (F187N, F210M): nrcb1, nrcb2, nrcb3, nrcb4
    # - Long-wavelength (F335M, F470N, F480M): nrcb only
    modules_by_proposal_field_filter = {
        '3958': {
            '007': {
                'F187N': ('nrcb1', 'nrcb2', 'nrcb3', 'nrcb4'),
                'F210M': ('nrcb1', 'nrcb2', 'nrcb3', 'nrcb4'),
                'F335M': ('nrcb',),
                'F470N': ('nrcb',),
                'F480M': ('nrcb',),
            }
        }
    }
    # Check if there's a filter-specific policy
    allowed_modules = None
    if proposal_id in modules_by_proposal_field_filter:
        if field in modules_by_proposal_field_filter[proposal_id]:
            field_policy = modules_by_proposal_field_filter[proposal_id][field]
            # Check if any of the requested filters have a policy
            for filt in filternames:
                if filt in field_policy:
                    allowed_modules = field_policy[filt]
                    break
    
    # The manual-iteration path abstracts detectors behind the module TOKEN
    # (per-frame catalogs are saved as ``<filt>_<module>_...`` and get_filenames
    # / merge_individual_frames resolve SW nrcb->nrcb1-4 and LW nrcb->nrcblong
    # per filter internally), so a single token (e.g. 'nrcb') serves both a SW
    # and a LW filter in one multifilter (crossband) run.  The legacy
    # per-detector restriction below picks ONE filter's policy for all filters
    # and pre-expands SW to nrcb1-4, which breaks a mixed SW+LW manual run; skip
    # it for --manual-iterations (validated on arches F212N+F323N).
    if allowed_modules is not None and not getattr(options, 'manual_iterations', False):
        expanded_modules = []
        for module in modules:
            if proposal_id == '3958' and field == '007' and module in ('nrca', 'nrcb'):
                if any(filt in ('F187N', 'F210M') for filt in filternames):
                    expanded_modules.extend([f'{module}{number}' for number in range(1, 5)])
                    continue
            expanded_modules.append(module)

        filtered_modules = [module for module in expanded_modules if module in allowed_modules]
        if len(filtered_modules) == 0:
            raise ValueError(
                f"No requested modules are allowed for proposal_id={proposal_id} field={field} "
                f"Requested modules={modules}, expanded_modules={expanded_modules}, allowed modules={allowed_modules}"
            )
        if tuple(filtered_modules) != tuple(modules):
            print(
                f"Restricting modules for proposal_id={proposal_id} field={field} filters={filternames} "
                f"to {filtered_modules} because this dataset is explicitly single-module."
            )
        modules = filtered_modules

    basepath = field_registry.basepath(
        field_registry.target_for_obsid(proposal_id, field, instrument))

    # Non-destructive experimental runs: redirect the WHOLE basepath to a scratch
    # tree staged (stage_scratch_basepath.sh) with symlinks/copies of the real
    # INPUT frames only, so a full-frame run writes its outputs there and never
    # overwrites released products.  Off by default (empty env).  One process only
    # ever resolves one (target, filter) basepath, so a process-global env is safe.
    from jwst_gc_pipeline.scratch_basepath import apply_basepath_override
    _bp0 = basepath
    basepath = apply_basepath_override(basepath)
    if basepath != _bp0:
        print(f"GC_BASEPATH_OVERRIDE active: basepath -> {basepath}", flush=True)

    # NIRISS products live under <target>/niriss/ so its F480M/F356W do not
    # collide with NIRCam's.  Moving basepath down one level redirects every
    # downstream glob at once; stage_niriss_basepath.sh sets that tree up.
    # This runs AFTER the override, which replaces the path wholesale and so
    # used to discard the sub-level -- a redirected NIRISS run then wrote where
    # a redirected NIRCam run of the same target writes.
    if _instrument_override() == 'NIRISS':
        basepath = f'{basepath}niriss/'
        print(f"NIRISS instrument override: basepath -> {basepath}", flush=True)

    # PSF grids and catalogs are written here.  Create them: every existing
    # target tree already has both, so a new target was the only thing that
    # ever hit the missing-directory error.
    for _subdir in ('psfs', 'catalogs'):
        os.makedirs(os.path.join(basepath, _subdir), exist_ok=True)

    pl.close('all')

    if options.finalize_only:
        if options.iteration_labels != '':
            iteration_labels = [tok if tok != '' else None
                                for tok in options.iteration_labels.split(',')]
        else:
            iteration_labels = [options.iteration_label or None]
        mosaic_residual_kinds = []
        if options.daophot:
            mosaic_residual_kinds = ['basic'] if options.basic_only else ['basic', 'iterative']
        print(f"--finalize-only: running mosaics for labels={iteration_labels} kinds={mosaic_residual_kinds}",
              file=sys.stderr)
        for module in modules:
            for filtername in filternames:
                for lbl in iteration_labels:
                    for kind in mosaic_residual_kinds:
                        mosaic_each_exposure_residuals(basepath=basepath,
                                                      filtername=filtername,
                                                      proposal_id=proposal_id,
                                                      field=field,
                                                      module=module,
                                                      residual_kind=kind,
                                                      desat=options.desaturated,
                                                      bgsub=options.bgsub,
                                                      epsf=options.epsf,
                                                      blur=options.blur,
                                                      group=options.group,
                                                      pupil='clear',
                                                      iteration_label=lbl,
                                                      resbgsub=getattr(options, 'use_iter3_residual_bg', False))
        return

    if options.list_missing_tasks:
        bundle = max(1, options.bundle_size)
        # Silence log chatter so only the final array spec reaches stdout.
        _real_stdout = sys.stdout
        sys.stdout = sys.stderr
        try:
            index = -1
            missing_tasks = set()
            max_task = -1
            for module in modules:
                for filtername in filternames:
                    if not options.each_exposure:
                        continue
                    for visitid in range(1, nvisits[proposal_id][target] + 1):
                        visitid = f'{visitid:03d}'
                        try:
                            filenames = get_filenames(basepath, filtername, proposal_id,
                                                      field, visitid=visitid,
                                                      each_suffix=options.each_suffix,
                                                      module=module, pupil='clear')
                        except Exception as ex:
                            print(f"list-missing-tasks: no files for {filtername} {module} visit {visitid}: {ex}")
                            continue
                        for filename in sorted(filenames):
                            index += 1
                            task_idx = index // bundle
                            if task_idx > max_task:
                                max_task = task_idx
                            # From the BASENAME: `get_filenames` returns full
                            # paths, and an underscore in the field directory
                            # shifts every index (#472, #477).  The detector
                            # token matches the convention the main
                            # each-exposure loop above uses.
                            (visit_id, vgroup_id, exposure_id,
                             file_detector) = frame_identity(filename)
                            # The MANUAL per-frame writer names by DETECTOR
                            # unconditionally (cataloging.py:4848) -- module is
                            # only the merge label.  `module == 'merged'` is not
                            # the only case where they differ, it is the case
                            # where they coincidentally agree: the live sgrb2
                            # fan-out runs `--modules=nrca`, so this predicted
                            # `f150w_nrca_...` against a written
                            # `f150w_nrca1_...` and matched nothing (#333).
                            file_module, _phase = perframe_sentinel_key(
                                options, module, file_detector)
                            if not _expected_output_exists(
                                    basepath, filtername, file_module, options,
                                    visit_id, vgroup_id, exposure_id,
                                    iteration_label=options.iteration_label or None,
                                    manual_phase=_phase,
                                    source_exposure=filename,
                                    merge_label=module):
                                missing_tasks.add(task_idx)
        finally:
            sys.stdout = _real_stdout
        # Emit a sentinel-prefixed line so callers can grep it out of stdout
        # regardless of any module-import chatter that landed in stdout before
        # main() rerouted it.
        spec = ','.join(str(i) for i in sorted(missing_tasks))
        sys.stdout.write(f'__MISSING_TASKS__:{spec}\n')
        sys.stdout.flush()
        return

    print(f"options: {options}")

    bundle_size = max(1, options.bundle_size)
    # need to have incrementing _before_ test
    index = -1

    # --cutout-region bookkeeping: frames that don't overlap the region are
    # skipped; if NO frame in the run overlaps, that's an error (below).
    _cutout_run = bool(getattr(options, 'cutout_region', ''))
    _cutout_overlap_count = 0

    # The manual-iteration pipeline (cataloging.py) is the default.  Its phases
    # are sequential -- each detects on the previous phase's residual mosaic --
    # so it runs in-process as one job, never split across a SLURM array.
    # --legacy-iterations splits: a legacy CUTOUT run also goes in-process, via
    # _run_cutout_pipeline just below, and returns before the array loop; a
    # legacy full-frame run falls through to that loop.
    if options.each_exposure and os.getenv('SLURM_ARRAY_TASK_ID') is None:
        if getattr(options, 'manual_iterations', False):
            # Imported lazily so the legacy path never depends on it and there is
            # no import cycle (cataloging imports mosaicking/IO from this module).
            from jwst_gc_pipeline.photometry import cataloging as _cataloging
            _cataloging.run_manual_pipeline(
                options, modules, filternames, nvisits, proposal_id, target,
                field, basepath, crowdsource_default_kwargs, bg_boxsizes)
            return
        if _cutout_run:
            # Legacy crowdsource cutout path, sequestered to photometry/legacy/.
            from jwst_gc_pipeline.photometry.legacy.crowdsource_step import _run_cutout_pipeline
            _run_cutout_pipeline(options, modules, filternames, nvisits, proposal_id,
                                 target, field, basepath, crowdsource_default_kwargs,
                                 bg_boxsizes)
            return
    if getattr(options, 'manual_iterations', False) and options.each_exposure \
            and os.getenv('SLURM_ARRAY_TASK_ID') is not None:
        raise SystemExit(
            "manual-iteration pipeline runs as a single in-process job; its phases "
            "are sequential and cannot be split across a SLURM array.  Re-submit "
            "without --array (unset SLURM_ARRAY_TASK_ID), or pass --legacy-iterations "
            "for the array-parallel per-exposure path.")

    for module in modules:
        detector = module # no sub-detectors for long-NIRCAM or for MIRI
        for filtername in filternames:
            if options.each_exposure:
                for visitid in range(1, nvisits[proposal_id][target] + 1):
                    visitid = f'{visitid:03d}'
                    # allow_empty: a target's configured nvisits can exceed the
                    # visits actually present for a given filter/obs; without it
                    # get_filenames raises ValueError on a zero-frame visit and
                    # the len()>0 guard below is unreachable.
                    filenames = get_filenames(basepath, filtername, proposal_id,
                                              field, visitid=visitid,
                                              each_suffix=options.each_suffix,
                                              module=module, pupil='clear',
                                              allow_empty=True)
                    if len(filenames) == 0:
                        print(f"WARNING: zero frames found for filter={filtername} "
                              f"module={module} proposal={proposal_id} field={field} "
                              f"visitid={visitid} (each_suffix={options.each_suffix}); "
                              f"skipping this visit.", flush=True)
                    if len(filenames) > 0:
                        print(f"Looping over filenames {filenames} for filter={filtername} proposal={proposal_id} field={field} visitid={visitid}")
                        # jw02221001001_07101_00024_nrcblong_destreak_o001_crf.fits
                        for filename in sorted(filenames):

                            index += 1
                            # enable array jobs with bundle-size K: task j
                            # handles indices [j*K, j*K + K)
                            task_env = os.getenv('SLURM_ARRAY_TASK_ID')
                            if task_env is not None:
                                task_idx = int(task_env)
                                lo = task_idx * bundle_size
                                hi = lo + bundle_size
                                if index < lo or index >= hi:
                                    print(f'Task={task_env} (bundle {bundle_size}, range [{lo},{hi})) skipping index {index}')
                                    continue

                            # From the BASENAME: `get_filenames` returns full
                            # paths, and an underscore in the field directory
                            # shifts every index (#472, #477).  Outputs are
                            # named by the file's own detector token;
                            # module='merged' spans all detectors, so writing
                            # them all under 'merged' would overwrite 8 outputs
                            # per exposure down to 1.
                            (visit_id, vgroup_id, exposure_id,
                             file_detector) = frame_identity(filename)
                            file_module, _skip_phase = perframe_sentinel_key(
                                options, module, file_detector)
                            if options.skip_if_done and _expected_output_exists(
                                    basepath, filtername, file_module, options,
                                    visit_id, vgroup_id, exposure_id,
                                    iteration_label=options.iteration_label or None,
                                    manual_phase=_skip_phase,
                                    source_exposure=filename,
                                    merge_label=module):
                                print(f'skip-if-done: expected output exists for '
                                      f'{filtername} {file_module} visit={visit_id} '
                                      f'vgroup={vgroup_id} exp={exposure_id}; skipping.')
                                continue
                            try:
                                # Legacy crowdsource path, sequestered to photometry/legacy/.
                                from jwst_gc_pipeline.photometry.legacy.crowdsource_step import do_photometry_step
                                do_photometry_step(options, filtername, file_module, file_detector,
                                                   field, basepath, filename, proposal_id,
                                                   crowdsource_default_kwargs, exposurenumber=int(exposure_id),
                                                   visit_id=visit_id, vgroup_id=vgroup_id,
                                                   use_webbpsf=True,
                                                   bg_boxsizes=bg_boxsizes,
                                                   seed_catalog=options.seed_catalog or None,
                                                   iteration_label=options.iteration_label or None,
                                                   postprocess_residuals=options.postprocess_residuals or bool(options.seed_catalog),
                                                   residual_negative_threshold=options.residual_negative_threshold,
                                                   local_snr_threshold=options.local_snr_threshold,
                                                   daofind_roundlo=options.daofind_roundlo,
                                                   daofind_roundhi=options.daofind_roundhi)
                            except CutoutNoOverlap as ex:
                                # Frame doesn't cover the cutout region -- skip it.
                                print(f"cutout: skipping non-overlapping frame {filename} ({ex})",
                                      flush=True)
                                continue
                            if _cutout_run:
                                _cutout_overlap_count += 1

                if not options.skip_mosaic_each_exposure_residuals:
                    if os.getenv('SLURM_ARRAY_TASK_ID') is None:
                        # For a cutout run, mosaic the cutout residuals (under
                        # <basepath>/cutouts/<label>/) and skip make_starless
                        # (its target config is keyed on the full-frame
                        # basepath).  ResampleStep rectifies just the cutout
                        # region via the shifted GWCS on each cutout residual.
                        _mosaic_basepath = (_cutout_out_basepath(basepath, options)
                                            if _cutout_run else basepath)
                        _mosaic_starless = not _cutout_run
                        # Determine which residual kinds to mosaic based on enabled photometry types
                        mosaic_residual_kinds = []
                        if options.daophot:
                            mosaic_residual_kinds = ['basic'] if options.basic_only else ['basic', 'iterative']

                        for residual_kind in mosaic_residual_kinds:
                            mosaic_each_exposure_residuals(basepath=_mosaic_basepath,
                                                          filtername=filtername,
                                                          proposal_id=proposal_id,
                                                          field=field,
                                                          module=module,
                                                          residual_kind=residual_kind,
                                                          desat=options.desaturated,
                                                          bgsub=options.bgsub,
                                                          epsf=options.epsf,
                                                          blur=options.blur,
                                                          group=options.group,
                                                          pupil='clear',
                                                          iteration_label=options.iteration_label or None,
                                                          resbgsub=getattr(options, 'use_iter3_residual_bg', False),
                                                          make_starless=_mosaic_starless,
                                                          crop_to_data=_cutout_run)
                    else:
                        print('Skipping residual mosaicking in SLURM array-task mode.')

                # For a cutout run, also merge the per-exposure catalogs into a
                # single across-exposure catalog under the cutout tree
                # (combine_singleframe).  Saturated-star replacement runs too,
                # using the cutout's own satstar catalogs (basepath=_cut_bp);
                # only the per-filter reduction/fwhm_table.ecsv is read from
                # the real target basepath (fwhm_basepath) since the cutout
                # tree doesn't contain it.
                if (_cutout_run and os.getenv('SLURM_ARRAY_TASK_ID') is None
                        and options.daophot):
                    _cut_bp = _cutout_out_basepath(basepath, options)
                    os.makedirs(os.path.join(_cut_bp, 'catalogs'), exist_ok=True)
                    # The merge methods, the per-method handler and the
                    # observation this merge covers all live in
                    # `observation_merge.merge_cutout_catalogs`, which tests
                    # call directly -- this branch is a thousand lines inside
                    # main() and nothing drove it, so a dropped `field` was
                    # pinned only by reading the source.
                    #
                    # `field` is the RESOLVED value (the registry default when
                    # --field was omitted), not `options.field`: with --field
                    # omitted the raw option is None, and a field-less merge on
                    # a per-obs-merged proposal (10678) is refused.
                    merge_cutout_catalogs(
                        proposal_id=proposal_id, field=field, target=target,
                        module=module, filtername=filtername,
                        basepath=_cut_bp, fwhm_basepath=basepath,
                        options=options)
            else:
                # Mosaic-mode photometry deprecated 2026-05-25 (see main()
                # deprecation guard).  Unreachable in normal CLI use, but
                # raise here too as a defensive backstop for any caller that
                # imports the module and bypasses the guard.
                raise RuntimeError(
                    'mosaic-mode photometry is deprecated; pass '
                    '--each-exposure')

    # If a cutout region was requested but overlapped NO frame at all, that's
    # almost certainly a wrong region / target -- fail loudly rather than
    # exit having silently done nothing.  (In SLURM array mode a given task
    # legitimately handles only a subset of frames, so don't raise there.)
    if (_cutout_run and os.getenv('SLURM_ARRAY_TASK_ID') is None
            and _cutout_overlap_count == 0):
        raise ValueError(
            f"--cutout-region={options.cutout_region!r} overlapped none of the "
            f"processed frames (filters={filternames}, modules={modules}).  "
            f"Check the region coordinates/target.")


def get_filenames(basepath, filtername, proposal_id, field, each_suffix, module, pupil='clear', visitid='001', allow_empty=False):

    # Filenames carry a real detector token, e.g.
    #   jw02221001001_05101_00022_nrcb3_destreak_o001_crf.fits
    # so module='merged' has to be expanded to the detectors it stands for:
    # nrcalong/nrcblong for NIRCam LW, the single 'mirimage' for MIRI.
    if module == 'merged':
        if _instrument_from_filter(filtername) == 'MIRI':
            glob_modules = ['mirimage']
        else:
            # Include both LW (nrcalong/nrcblong) and SW (nrca1-4/nrcb1-4)
            # detector tokens.  glob.glob only matches tokens that actually
            # appear in filenames for this filter, so LW filters pick up only
            # nrcalong/nrcblong and SW filters pick up only nrca1..nrcb4.
            glob_modules = ['nrcalong', 'nrcblong',
                            'nrca1', 'nrca2', 'nrca3', 'nrca4',
                            'nrcb1', 'nrcb2', 'nrcb3', 'nrcb4']
    else:
        glob_modules = [module]
    # JOINT MULTI-OBS (2026-06-19): a hyphen-joined field token (e.g.
    # ``001-002``) means "catalog both observations together" -- glob each real
    # obs's frames so candidate_frames spans both pointings.  Everything
    # downstream (merge globs by vgroup* not obs; data_i2d / residual i2d
    # ResampleStep auto-unions the frame WCSs) is already obs-agnostic, so the
    # only obs-locked step is this glob.  The leading filename token encodes the
    # real obs number (jw{proposal:05d}{obs}{visit}); the ``o{obs}_crf`` suffix
    # token does too, so derive a per-obs suffix by substituting the obs digits.
    subfields = field.split('-') if '-' in str(field) else [field]
    fglob = []
    glstr_list = []
    for sf in subfields:
        if len(subfields) > 1:
            sf_suffix = re.sub(r'o\d{3}_crf', f'o{sf}_crf', each_suffix)
        else:
            sf_suffix = each_suffix
        for gm in glob_modules:
            glstr = f'{basepath}/{filtername}/pipeline/{jw_prefix(proposal_id)}{sf}{visitid}*{gm}*{sf_suffix}.fits'
            glstr_list.append(glstr)
            fglob.extend(glob.glob(glstr))
    # Exposures excluded from the survey never reach ANY stage.  Filtered here
    # because this is cataloging's single frame-enumeration point: everything
    # downstream -- `frame_cache`, the per-phase `frame_args`, the fan-out
    # shards, the merges -- reads its frames through this function, so one
    # filter covers them all.  `drop_excluded` announces the drop; a frame
    # vanishing silently is the failure this project has a hard rule against.
    from jwst_gc_pipeline.reduction.exposure_exclusions import drop_excluded
    fglob, _dropped = drop_excluded(
        fglob, label=f'get_filenames {filtername}/{module}')

    if len(fglob) == 0:
        if _dropped:
            # EVERY frame the glob found was excluded.  That is a different
            # thing from "the glob found nothing", and it must not be reported
            # as one: an operator told the files are missing goes looking for a
            # reduction that did not run, when the frames are on disk and were
            # excluded on purpose.  It also must not pass silently under
            # `allow_empty` -- a whole (filter, module, visit) vanishing without
            # a word is the silent-frame-drop failure this project hard-crashes
            # on, and `allow_empty` exists for an ABSENT visit, not an excluded
            # one.
            from jwst_gc_pipeline.reduction.exposure_exclusions import (
                exclusion_reason)
            why = exclusion_reason(_dropped[0]) or ''
            raise ValueError(
                f"every frame matching {glstr_list} is an EXCLUDED exposure "
                f"({len(_dropped)} file(s)); nothing is missing from disk. "
                f"First exclusion: {why[:200]}")
        if allow_empty:
            # Tolerated by callers sweeping a visit range (run_manual_pipeline):
            # a target's configured nvisits can exceed the visits actually
            # present for a given filter/obs (e.g. cloudc NIRCam has 2 visits but
            # the MIRI F2550W obs 001 has only visit 001), so an absent visit
            # must contribute zero frames, not crash the whole run.
            return []
        raise ValueError(f"No matches found to any of {glstr_list}")
    else:
        from jwst_gc_pipeline.photometry.requested_filters import (
            assert_one_lineage_per_exposure)
        frames = sorted(set(fglob))
        # One exposure, one lineage.  The glob is `*{detector}*{suffix}.fits`,
        # so a suffix that is a TAIL of another lineage matches both spellings:
        # the untokened `o<obs>_crf` MIRI and NIRISS write is a tail of
        # `align_o<obs>_crf`, and brick/F2550W holds 48 `_mirimage_align_o002_crf`
        # frames from an older Image3 crf-naming branch.  The day PipelineMIRI
        # writes the bare spelling beside them, this glob returns 96 files for
        # 48 exposures and every star is fitted and merged twice.  Refuse
        # instead: which of the two reductions is current is a question about
        # the directory, not one this function may answer by picking.
        assert_one_lineage_per_exposure(
            frames, each_suffix=each_suffix,
            label=f'get_filenames {filtername}/{module}')
        return frames


if __name__ == "__main__":
    main()
