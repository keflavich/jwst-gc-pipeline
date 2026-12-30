# original file : https://github.com/keflavich/brick-jwst-2221/blob/main/brick2221/reduction/saturated_star_finding.py
import os
if not os.getenv('STPSF_PATH'):
    raise ValueError("STPSF_PATH must be specified")

import contextlib
import functools
import glob
import re
from astropy.io import fits
from scipy.ndimage import label, find_objects, center_of_mass, sum_labels, binary_dilation
from astropy.modeling.fitting import LevMarLSQFitter
from jwst.datamodels import dqflags
import matplotlib.pyplot as plt

#os.environ['stpsf_PATH'] = '/orange/adamginsburg/jwst/stpsf-data/'
import stpsf
from jwst_gc_pipeline.atomic_io import atomic_write, publish_into
from jwst_gc_pipeline.mast_names import filtername_from_header
from jwst_gc_pipeline.photometry.catalog_dtypes import downcast_catalog_dtypes
from jwst_gc_pipeline.photometry.satstar_columns import finalize_satstar_columns
from jwst_gc_pipeline.photometry.psf_channel import (
    nircam_channel_safe_psf_kwargs)
from jwst_gc_pipeline.photometry.wingcal import (
    bucket_se as wingcal_bucket_se, interp_wingcal_ratio,
    MIN_RATIO as WINGCAL_MIN_RATIO, passes_se_gate as wingcal_passes_se_gate,
    relative_scatter_floor as wingcal_rel_floor, wingcal_max_se,
    WING_MULT_TABLE, wing_multiplier_ratio,
    METHOD_KEY as WINGCAL_METHOD_KEY, empty_calibrator_table,
    wingcal_method_signature, hold_bucket_mask as wingcal_hold_bucket_mask,
    wingcal_hold_radius)
from jwst_gc_pipeline.photometry.psf_fitting import annulus_scatter_sigma
from jwst_gc_pipeline.photometry.psf_grid_io import load_stpsf_grid
from jwst_gc_pipeline.photometry.epsf_hybrid import (
    maybe_apply_epsf_core, satstar_epsf_core_skipped,
    satstar_psf_provenance_meta, satstar_split_applies,
    satstar_subtract_stpsf_applies, stpsf_detector_name)
from photutils.psf import GriddedPSFModel


try:
    # version >=1.7.0, doesn't work: the PSF is broken (https://github.com/astropy/photutils/issues/1580?)
    from photutils.psf import PSFPhotometry, IterativePSFPhotometry, SourceGrouper
except ImportError:
    # version 1.6.0, which works
    from photutils.psf import BasicPSFPhotometry as PSFPhotometry, IterativelySubtractedPSFPhotometry as IterativePSFPhotometry, DAOGroup as SourceGrouper
try:
    from photutils.background import MMMBackground, MADStdBackgroundRMS, MedianBackground, Background2D, LocalBackground
except ImportError:
    from photutils.background import MMMBackground, MADStdBackgroundRMS, MedianBackground, Background2D
    from photutils.background import MMMBackground as LocalBackground


from tqdm.notebook import tqdm
from tqdm import tqdm
from astropy import wcs
from astropy.wcs import WCS
import numpy as np
from scipy import ndimage
from astropy.table import Table, QTable
from astropy import table
from astropy import log
from astropy.coordinates import SkyCoord
from astropy import units as u
from .filtering import get_filtername, get_fwhm
from ..photometry.psf_paths import legacy_merged_psf_grid_name_from_header
from ..frame_wcs import frame_wcs, gwcs_from_file
from .fits_wcs_sync import sync_header_to_gwcs
import requests
import urllib3
import builtins


# Per-source satstar diagnostics fire once per saturated source per frame per
# phase (~10 lines/source: center, mask_buffer/bkg, model-param bounds, pixel
# counts, accept/skip).  Across ~240 frames x 6 filters x 5 merge stages these
# dominated the run log (>1 GB, and starved NFS reads).  They are silenced by
# default; the per-frame SUMMARY prints below carry the signal.  Set
# SATSTAR_LOG_VERBOSE=1 to restore the per-source detail when debugging one
# frame.
_SATSTAR_LOG_VERBOSE = os.environ.get("SATSTAR_LOG_VERBOSE", "0").strip().lower() \
    not in ("", "0", "false", "no", "off")


def _vprint(*args, **kwargs):
    """print() gated on SATSTAR_LOG_VERBOSE (default silent)."""
    if _SATSTAR_LOG_VERBOSE:
        print(*args, **kwargs)


def _has_plausible_pixel_scale(ww, max_arcsec=10.0):
    """True if ``ww`` has a celestial pixel scale small enough to be a real
    JWST image (default: < 10"/px).  Works for CD-matrix and PC+CDELT headers
    alike; False for an unset/identity WCS (1 deg/px = 3600"/px) or a WCS with
    no celestial axes."""
    from astropy.wcs.utils import proj_plane_pixel_scales
    cel = ww.celestial
    if cel.naxis != 2:
        return False
    scales = np.abs(proj_plane_pixel_scales(cel)) * 3600.0
    return bool(np.all(np.isfinite(scales)) and np.all(scales < max_arcsec)
                and np.all(scales > 0))


class _CutoutOriginGriddedPSF(GriddedPSFModel):
    """A detector-position ``GriddedPSFModel`` read in cutout coordinates.

    The satstar fits run on ``data[y0:y1, x0:x1]`` with ``x_0``/``y_0`` in
    cutout pixels, and ``GriddedPSFModel`` picks and interpolates its nodes
    from ``x_0``/``y_0``.  Evaluated directly, every star got the PSF of
    detector pixel ~(81, 81), the lower-left node, wherever it was (#1055).
    This adds the cutout origin before the grid sees the position, so the
    node matches the star's detector position while every coordinate the
    caller handles stays in cutout pixels.  Build it with
    :func:`psf_in_cutout_coords`."""

    def evaluate(self, x, y, flux, x_0, y_0):
        xoff, yoff = self._cutout_xoff, self._cutout_yoff
        return super().evaluate(np.asarray(x, dtype=float) + xoff,
                                np.asarray(y, dtype=float) + yoff,
                                flux, x_0 + xoff, y_0 + yoff)


def psf_in_cutout_coords(psf_grid, x0, y0):
    """``psf_grid`` evaluated in the frame of a cutout whose pixel (0, 0) is
    detector pixel (``x0``, ``y0``).

    ``GriddedPSFModel.copy`` copies only the parameters, so the returned model
    shares the grid data and the interpolator cache with ``psf_grid`` (one
    rebuilt per source would cost ~25 s on an LW fovp1024 grid).  Any other
    PSF model has no position dependence and is returned unchanged."""
    if not isinstance(psf_grid, GriddedPSFModel):
        return psf_grid
    if isinstance(psf_grid, _CutoutOriginGriddedPSF):
        x0 = x0 + psf_grid._cutout_xoff
        y0 = y0 + psf_grid._cutout_yoff
    model = psf_grid.copy()
    model.__class__ = _CutoutOriginGriddedPSF
    model._cutout_xoff = float(x0)
    model._cutout_yoff = float(y0)
    return model


def deblend_psf_stamp(psf_grid):
    """The ``psf_stamp`` callable of ``deblend_blob_zeroframe`` for a gridded
    PSF: ``stamp(yy, xx, yc, xc)`` is the unit-flux PSF of a star at detector
    position (``yc``, ``xc``), evaluated at the detector pixels ``yy``, ``xx``
    with the grid interpolated at the star's position.  ``None`` for any other
    PSF model, which leaves the deblend without the PSF veto."""
    if not isinstance(psf_grid, GriddedPSFModel):
        return None

    def stamp(yy, xx, yc, xc):
        return psf_grid.evaluate(np.asarray(xx, dtype=float),
                                 np.asarray(yy, dtype=float), 1.0, xc, yc)
    return stamp


def _satstar_psf_fov_pixels(header):
    """PSF grid size for the in-FOV satstar fits: 1024 px on the LW detectors,
    512 px on the SW ones (see the comment where ``get_saturated_stars`` reads
    the grid)."""
    detector = header.get('DETECTOR', '').upper()
    return 1024 if detector in ('NRCALONG', 'NRCBLONG', 'NRCA5', 'NRCB5') else 512


def _psf_provenance_detector(header):
    """The stpsf detector whose core ``get_psf`` applied for this frame; None
    for the merged module, where it is read from the grid's own metadata."""
    if header.get('MODULE') == 'merged':
        return None
    return stpsf_detector_name(header['DETECTOR'])


def get_psf(header, path_prefix='.', use_merged_psf_for_merged=False, fov_pixels=None,
            apply_core=True):
    if header['INSTRUME'].lower() == 'nircam':
        psfgen = stpsf.NIRCam()
        fwhm, fwhm_pix = get_fwhm(header, instrument_replacement='NIRCam')
    elif header['INSTRUME'].lower() == 'miri':
        psfgen = stpsf.MIRI()
        fwhm, fwhm_pix = get_fwhm(header, instrument_replacement='MIRI')
    elif header['INSTRUME'].lower() == 'niriss':
        psfgen = stpsf.NIRISS()
        fwhm, fwhm_pix = get_fwhm(header, instrument_replacement='NIRISS')
    else:
        raise ValueError(f"get_psf: unsupported INSTRUME={header['INSTRUME']!r}")
    instrument = header['INSTRUME']
    filtername = get_filtername(header)
    try:
        module = header['MODULE']
    except KeyError:
        module = header['DETECTOR']
    detector = header['DETECTOR']

    ww = wcs.WCS(header)
    # Sanity-check the PIXEL SCALE, not CDELT.  Reading ``ww.wcs.cdelt`` alone
    # is wrong for any header written in CD-matrix form (every JWST cal/crf
    # SCI header, and any astropy ``to_header()`` round-trip of one): wcslib
    # normalises those to PC * CDELT=1, so a perfectly good 0.063"/px WCS
    # reports cdelt == 1 and this check cried wolf on every frame -- the
    # "This is not a valid WCS!!! CDELT is wrong!!" spam seen throughout
    # cutout runs (issue #159).  ``proj_plane_pixel_scales`` reads the full
    # CD/PC+CDELT matrix, so it is representation-agnostic and still catches a
    # genuinely unset (1 deg/px) WCS.
    if not _has_plausible_pixel_scale(ww):
        print("This is not a valid WCS!!! pixel scale is wrong!! how did this "
              "HAPPEN!?!?  (might happen if fitting a non-i2d file)")
        print("ignoring WCS failure so check that stuff is right...")

    psfgen.filter = filtername
    obsdate = header['DATE-OBS']

    with open(os.path.expanduser('~/.mast_api_token'), 'r') as fh:
        api_token = fh.read().strip()

    npsf = 16
    oversample = 2
    # Default fov_pixels: 512 if not overridden by caller.  In-FOV satstar
    # subtraction passes fov_pixels=1024 for LW (NRC?5) detectors per the
    # PSF-size-vs-flux study (fovp512 underestimates bright LW star flux
    # by 50-70%).
    if fov_pixels is None:
        fov_pixels = 512
    if detector == 'NRCALONG':
        detector = 'nrca5'
    elif detector == 'NRCBLONG':
        detector = 'nrcb5'
    if detector.lower() == 'mirimage':
        detector = 'mirim'

    psfgen.detector = detector.upper()

    psf_fn = f'{path_prefix}/{instrument.lower()}_{detector.lower()}_{filtername.lower()}_fovp{fov_pixels}_samp{oversample}_npsf{npsf}.fits'

    if module == 'merged':
        # ``path_prefix`` IS the psfs directory -- every caller passes
        # f'{basepath}/psfs' -- so it replaces the unbound ``basepath`` this
        # line used to interpolate, which made it a NameError rather than a
        # lookup.  The name comes from psf_paths so it stays identical to what
        # reduction.make_merged_psf writes, including the _oversample{N} token
        # this line omitted, and so the PROGRAM->proposal step (which used to
        # be a 4-digit-only [1:5] slice here) is pinned by its own test.
        merged_psf_fn = os.path.join(
            path_prefix, legacy_merged_psf_grid_name_from_header(
                header, filtername, oversample=oversample))
        if use_merged_psf_for_merged and os.path.exists(merged_psf_fn):
            psf_fn = merged_psf_fn
            log.info(f"Using merged PSF grid {psf_fn}")
        else:
            print("Using detector-specific WebbPSF grid for this frame", flush=True)

    if os.path.exists(str(psf_fn)):
        # As a file
        log.info(f"Loading grid from psf_fn={psf_fn}")
        big_grid = load_stpsf_grid(psf_fn)  # file created 2 cells above
        if isinstance(big_grid, list):
            print(f"PSF IS A LIST OF GRIDS!!!", flush=True)
            big_grid = big_grid[0]
    else:
        log.info(f'PSF file {psf_fn} does not exist; downloading from MAST')
        from astroquery.mast import Mast

        print(f"Attempting to load PSF for {obsdate}")
        try:
            Mast.login(api_token.strip())
            os.environ['MAST_API_TOKEN'] = api_token.strip()

            psfgen.load_wss_opd_by_date(f'{obsdate}T00:00:00')
        except (urllib3.exceptions.ReadTimeoutError,
                urllib3.exceptions.ProtocolError,
                requests.exceptions.ReadTimeout,
                requests.exceptions.ConnectionError,
                requests.HTTPError,
                ConnectionError) as ex:
            # Transient MAST hiccup (incl. RemoteDisconnected wrapped in
            # ConnectionError); proceed with whatever PSF state we have
            # rather than crashing out of a multi-hour satstar grid build.
            print(f"Failed to load WSS OPD from MAST: {type(ex).__name__}: {ex}")

        log.info(f"starfinding: Calculating grid for psf_fn={psf_fn}")
        # https://github.com/spacetelescope/webbpsf/blob/cc16c909b55b2a26e80b074b9ab79ed9a312f14c/webbpsf/webbpsf_core.py#L640
        # https://github.com/spacetelescope/webbpsf/blob/cc16c909b55b2a26e80b074b9ab79ed9a312f14c/webbpsf/gridded_library.py#L424
        # F150W2 oversteps stpsf's SHORT_WAVELENGTH_MAX, so a COLD-cache build
        # raises here just as it did in get_psf_model.  #586 patched only
        # crowdsource_catalogs_long's two sites; this one is reached by a
        # different path (load_or_make_satstar_catalog -> remove_saturated_stars)
        # and still killed every m4/ngc6397 shard (jobs 40691533, 40691535).
        #
        # ``psf_grid(save=True)`` names its own output file and writes it in
        # place, so between ``hdu.writeto``'s create and its close the shared
        # cache holds a file that EXISTS and is INCOMPLETE -- and the reader
        # in the other branch of this ``if`` gates on ``os.path.exists``
        # alone, then loads whatever is there.  A 9438 m12
        # fan-out shard read a 536 MB nrcb5/F480M grid 30 s before the shard
        # writing it finished (read 2026-09-01T20:17:40, write completed
        # 20:18:10) and died in astropy with "buffer is too small for
        # requested array", 16 h 39 m into its own work (#617, #618).  Build
        # into a private ``.building-*`` subdirectory of the cache and publish
        # each finished file with ``os.replace``, which is atomic within one
        # filesystem -- and the build directory is a CHILD of the destination,
        # so it is on that filesystem by construction.  Two shards building
        # the same grid then both succeed, one rename wins, and no reader ever
        # sees a partial file.  (``_chan_kw`` stays adjacent to the call: the
        # #605 grep-guard reads a four-line window around it.)
        _chan_kw = nircam_channel_safe_psf_kwargs(psfgen)
        with publish_into(path_prefix) as _build_dir:
            big_grid = psfgen.psf_grid(num_psfs=npsf, oversample=oversample,
                                       all_detectors=False,
                                       fov_pixels=fov_pixels,
                                       outdir=_build_dir,
                                       save=True, outfile=None, overwrite=True,
                                       **_chan_kw)
        # now the PSF should be written.  Not `assert`: asserts are stripped
        # under `python -O`, and this is the only check that the name the
        # reader will look for is the name that was published.
        if not glob.glob(psf_fn.replace(".fits", "*")):
            raise FileNotFoundError(
                f"psf_grid reported success but published nothing matching "
                f"{psf_fn} into {path_prefix}; the cache would stay cold and "
                f"every later frame would rebuild it.")
        if isinstance(big_grid, list):
            print(f"PSF FROM PSF_GEN IS A LIST OF GRIDS!!!", flush=True)
            big_grid = big_grid[0]
            # if we really want to get this right, we need to create a new grid of PSF models
            # that is some sort of average of the PSF model grid.
            # There's no way to do it _right_ right without going back to the original data,
            # which is untenable with this approach.  It's a huge project.

    # Opt-in hybrid PSF (PSF_EPSF_CORE_DIR; photometry/epsf_hybrid.py, #1208):
    # the unsaturated fits in get_psf_model use the ePSF core inside 10 px, so
    # the satstar fits must too, or a step appears at the saturation boundary
    # for the small cores whose usable pixels start inside ~12 px.  The same
    # grid object comes back when the variable is unset or has no core for this
    # detector/filter.  The detector is passed explicitly (None only for the
    # merged module, whose grid may be one of a per-detector list): with None
    # and no ``detector`` in the grid metadata the core is skipped with a
    # warning, which would reproduce the bug silently.  The large grid that
    # get_saturated_stars loads for forced and MIRI sources stays STPSF: MIRI
    # has no core, and a NIRCam forced source's core lies off the frame, where
    # the hybrid equals STPSF beyond 12 px.  A filter listed in
    # SATSTAR_EPSF_CORE_SKIP_FILTERS keeps STPSF here (epsf_hybrid.
    # satstar_epsf_core_skipped).  ``apply_core=False`` returns the STPSF grid
    # of a hybrid run: the position grid of a split satstar fit
    # (satstar_epsf_split_active).
    if (apply_core and instrument.upper() == 'NIRCAM'
            and not satstar_epsf_core_skipped(filtername)):
        big_grid = maybe_apply_epsf_core(
            big_grid, None if module == 'merged' else stpsf_detector_name(detector),
            filtername, program=header.get('PROGRAM'))

    return big_grid


def _merge_spike_satellites(saturated, sources, nsource, gap, ratio):
    """Merge small saturated diffraction-spike satellites into a dominant core.

    A bright saturated star's six diffraction spikes saturate in DISCONNECTED
    segments ~1-1.5" out from the core; ``scipy.ndimage.label`` splits each
    into its own component, so each is fit as a separate satstar -> a HEX RING
    of spurious duplicate models around the real star (brick F2550W o002: a
    316-px core + five ~50-px satellites at ~13 px).  Group components by a
    ``gap``-px dilation, and within each group fold every SMALL satellite into
    the group's dominant core -- but ONLY when the core is >= ``ratio`` x the
    satellite, so two genuinely-separate saturated stars of comparable size
    (crowded GC fields) are NEVER fused.  Satellite pixels keep the core's
    label even though they are spatially disconnected (no connectivity
    relabel), so the core's center-of-mass/area absorb them.
    """
    if gap <= 0 or nsource <= 1:
        return sources, nsource
    comp_sizes = sum_labels(saturated, sources, np.arange(nsource) + 1)
    grp, ngrp = label(binary_dilation(saturated, iterations=int(gap)))
    new_sources = sources.copy()
    n_merged = 0
    for g in range(1, ngrp + 1):
        members = np.unique(sources[(grp == g) & saturated])
        members = members[members > 0]
        if len(members) <= 1:
            continue
        msizes = comp_sizes[members - 1]
        big = int(members[int(np.argmax(msizes))])
        bigsz = float(msizes.max())
        for c, sz in zip(members, msizes):
            if int(c) == big:
                continue
            if bigsz >= ratio * float(sz):
                new_sources[sources == int(c)] = big
                n_merged += 1
    if n_merged:
        # value-remap surviving labels to a contiguous 1..K (do NOT re-label by
        # connectivity -- that would re-split the disconnected satellites).
        uniq = np.unique(new_sources[new_sources > 0])
        remap = np.zeros(int(new_sources.max()) + 1, dtype=int)
        remap[uniq] = np.arange(1, len(uniq) + 1)
        new_sources = remap[new_sources]
        print(f"Saturated starfinding: merged {n_merged} spike-tip satellite(s) "
              f"into dominant cores (gap={gap}px, ratio={ratio}); "
              f"nsources {nsource} -> {len(uniq)}", flush=True)
        return new_sources, len(uniq)
    return sources, nsource


def _merge_overlapping_components(saturated, sources, nsource, overlap_frac,
                                  min_big_px=250):
    """Merge saturated components whose cores OVERLAP into one physical star.

    A bright saturated star embedded in nebulosity (W51 darkfil F480M) fragments
    into 2+ COMPARABLE-size DQ-SATURATED components split by a thin unsaturated
    gap; ``scipy.ndimage.label`` gives each its own label, each is fit as a
    separate satstar, and the overlapping PSF models over-subtract into a crater.
    ``_merge_spike_satellites`` only folds a SMALL satellite into a >=ratio-larger
    core, so it leaves a 1.78x-area pair (blob1: 659 + 370 px) split.

    Merge b into the LARGER component a when b's centroid lies within
    ``overlap_frac`` x a's footprint radius (r = sqrt(area/pi)) -- i.e. b's centre
    is inside a's saturated core, so they are one physical saturation region.
    Gated on a being genuinely large (>= ``min_big_px``): two DISTINCT compact
    stars have small radii, so their containment distance is small and they are
    NEVER fused (a real crowded cluster of separate cores is preserved); only
    large overlapping cores (whose saturation is physically blended and
    unresolvable anyway) merge.  Size-ratio-agnostic (complements the spike
    merge).  OFF by default (overlap_frac<=0); the driver enables it for
    extended-emission NIRCam fields.  Disconnected pixels keep the root label (no
    connectivity relabel), so the merged COM/area absorb them.
    """
    if overlap_frac <= 0 or nsource <= 1:
        return sources, nsource
    labels = np.arange(1, nsource + 1)
    sizes = sum_labels(saturated, sources, labels)
    coms = center_of_mass(saturated, labels=sources, index=labels)  # list of (y,x)
    radii = np.sqrt(np.maximum(sizes, 1.0) / np.pi)
    parent = {int(l): int(l) for l in labels}

    def _find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    order = [int(l) for l in labels[np.argsort(-sizes)]]   # largest first
    for ii in range(len(order)):
        a = order[ii]
        if sizes[a - 1] < min_big_px:
            continue
        ya, xa = coms[a - 1]
        if not (np.isfinite(ya) and np.isfinite(xa)):
            continue
        for jj in range(ii + 1, len(order)):
            b = order[jj]
            yb, xb = coms[b - 1]
            if not (np.isfinite(yb) and np.isfinite(xb)):
                continue
            if np.hypot(ya - yb, xa - xb) <= overlap_frac * radii[a - 1]:
                ra_root, rb_root = _find(a), _find(b)
                if ra_root != rb_root:
                    # attach smaller root under the larger
                    if sizes[ra_root - 1] >= sizes[rb_root - 1]:
                        parent[rb_root] = ra_root
                    else:
                        parent[ra_root] = rb_root
    new_sources = sources.copy()
    n_merged = 0
    for l in labels:
        root = _find(int(l))
        if root != int(l):
            new_sources[sources == int(l)] = root
            n_merged += 1
    if n_merged:
        uniq = np.unique(new_sources[new_sources > 0])
        remap = np.zeros(int(new_sources.max()) + 1, dtype=int)
        remap[uniq] = np.arange(1, len(uniq) + 1)
        new_sources = remap[new_sources]
        print(f"Saturated starfinding: merged {n_merged} overlapping-core "
              f"component(s) into their host (overlap_frac={overlap_frac}, "
              f"min_big_px={min_big_px}); nsources {nsource} -> {len(uniq)}",
              flush=True)
        return new_sources, len(uniq)
    return sources, nsource


# Per-filter DATA-value floor (MJy/sr) for the saturated-star finder.  A pixel
# flagged DQ-SATURATED whose data (and charge-migration wings) sit BELOW this
# floor is a SPURIOUS flag (persistence / JUMP mis-tag / bad pixel), NOT a real
# saturated star: the finder would otherwise invent a satstar there and
# extrapolate an enormous flux from a faint pixel (W51 F480M: ~80% of the
# satstars around bright sources had i2d data < 500; a fake at flux 104948 was
# fit onto a 127-count DQ-SATURATED pixel, with cfit=0 because satstars bypass
# the daophot fit -- so nothing downstream rejected it).  Genuine saturated cores
# read low/NaN in the core but have NaN-variance (unrecoverable) centers and/or
# bright saturated wings, so they clear the floor.  0 = off (default for unlisted
# filters -> behaviour unchanged).  Override per run with env SATSTAR_DATA_FLOOR.
# Looked up by the science bandpass (``_satstar_floor_band``), not by FILTER.
_SATSTAR_DATA_FLOOR = {
    'f140m': 1000., 'f162m': 1000., 'f182m': 1000., 'f187n': 1000., 'f210m': 1000.,
    'f335m': 800.,  'f360m': 800.,  'f405n': 1000., 'f410m': 800.,  'f480m': 1000.,
    # channel-sibling estimates (not yet measured from per-field crf data), #950:
    # f164n from f187n, f323n and f470n from f405n.
    'f164n': 1000., 'f323n': 1000., 'f470n': 1000.,
}


# Readout bound on the data floor (#952).  A pixel that the ramp flags
# SATURATED reached the saturation level S (DN) by the mean time t_last of the
# last group at the latest, so its ramp-fit rate is at least S / t_last and its
# crf value at least about S * PHOTMJSR / t_last.  The table above was set on
# W51 F480M (SHALLOW2, 5 groups, S*P/t_last ~ 480 MJy/sr); a longer ramp or a
# smaller PHOTMJSR puts that bound below the table.  On wd2 F410M (SHALLOW4,
# 7 groups, S*P/t_last ~ 130) the components split into wing maxima of
# 10-80 MJy/sr with no star in the crf, and wing maxima that track S*P/t_k of
# the group where they first saturate (139-660, star-like).  The 800 floor
# dropped 1037 of the latter, 95% of the 15-16 mag stars, and the daophot
# channel recovered 51 of them within 0.3 mag of dolphot.  On W51 F480M the
# same split sits at 10-80 and 480-930.  The readout floor is FRAC x the bound
# with a nominal S (R_SATURA medians are 52,600-57,400 DN on those detectors)
# and only LOWERS a table entry; unlisted filters stay off.  Env
# SATSTAR_DATA_FLOOR_READOUT_FRAC overrides FRAC, and 0 restores the table.
_SATSTAR_DATA_FLOOR_READOUT_FRAC = 0.5
_NIRCAM_NOMINAL_SATURATION_DN = 50000.0


def _satstar_data_floor_readout_frac(env=None):
    """FRAC for ``satstar_readout_data_floor``: env
    SATSTAR_DATA_FLOOR_READOUT_FRAC, blank or unparsable -> the default, and
    anything not > 0 -> 0 (readout floor off)."""
    env = os.environ if env is None else env
    raw = str(env.get('SATSTAR_DATA_FLOOR_READOUT_FRAC', '')).strip()
    if not raw:
        return _SATSTAR_DATA_FLOOR_READOUT_FRAC
    try:
        frac = float(raw)
    except ValueError:
        return _SATSTAR_DATA_FLOOR_READOUT_FRAC
    return frac if np.isfinite(frac) and frac > 0 else 0.0


def satstar_readout_data_floor(header, photmjsr, frac=None, env=None):
    """FRAC x S * PHOTMJSR / t_last (MJy/sr) for a NIRCam exposure.

    ``header`` is the primary header (INSTRUME, NGROUPS, NFRAMES, GROUPGAP,
    TFRAME); ``photmjsr`` comes from the SCI header.  t_last is the mean time
    of the last group, ((NGROUPS - 1)(NFRAMES + GROUPGAP) + (NFRAMES + 1) / 2)
    x TFRAME.  Returns None for other instruments, when a keyword is missing or
    not positive, or when FRAC is 0.

    The floor does not separate all spurious components on its own.  Spurious
    DQ-SATURATED flags carry a wing max that does not scale with t_last (wd2
    F410M: up to 78 MJy/sr, against a floor of 61.6 at t_last = 349 s), so on
    longer ramps more of them pass the floor.  Downstream, ``fit_quality_gate``
    and the finder's seed gates reject them (#1083); a change that loosens
    those gates should recheck these components.
    """
    frac = (_satstar_data_floor_readout_frac(env) if frac is None
            else float(frac))
    if not frac > 0 or header is None:
        return None
    if str(header.get('INSTRUME', '')).upper() != 'NIRCAM':
        return None
    try:
        ngroups = int(header['NGROUPS'])
        nframes = int(header['NFRAMES'])
        groupgap = int(header.get('GROUPGAP', 0))
        tframe = float(header['TFRAME'])
        photmjsr = float(photmjsr)
    except (KeyError, TypeError, ValueError):
        return None
    t_last = ((ngroups - 1) * (nframes + groupgap) + (nframes + 1) / 2.) * tframe
    if not (ngroups >= 1 and nframes >= 1 and t_last > 0
            and np.isfinite(photmjsr) and photmjsr > 0):
        return None
    return frac * _NIRCAM_NOMINAL_SATURATION_DN * photmjsr / t_last


def _resolve_satstar_data_floor(filtername, explicit=None, readout_floor=None):
    """Data floor for the satstar finder: explicit arg > env SATSTAR_DATA_FLOOR >
    per-filter default, lowered to ``readout_floor`` when that is smaller
    (``satstar_readout_data_floor``) > 0 (off)."""
    if explicit is not None and float(explicit) > 0:
        return float(explicit)
    _env = os.environ.get('SATSTAR_DATA_FLOOR')
    if _env is not None:
        try:
            return float(_env)
        except ValueError:
            pass
    table = float(_SATSTAR_DATA_FLOOR.get(str(filtername).lower(), 0.0))
    if table > 0 and readout_floor is not None and 0 < readout_floor < table:
        return float(readout_floor)
    return table


# Data level (MJy/sr) at which each filter really saturates.  A DQ-SATURATED
# component peaking BELOW its filter's floor, with no unrecoverable core, holds
# no saturated star: the SATURATED bit is set on later-group pixels of an
# ordinary star.  Such fakes were once 45% of the Brick F182M satstar catalog,
# wing-fit 0.4-2.2 mag too faint and substituted over the correct daophot flux.
# f140m-f480m from the W51 saturated-pixel plateau; others are estimated from a
# channel sibling.  Unlisted (all MIRI) -> 0 = gate off.  Also cataloging's
# --saturation-data-floor default.  Env override: SATSTAR_SEVERITY_FLOOR.
SAT_SEVERITY_FLOOR = {
    'f140m': 5000., 'f162m': 5000., 'f182m': 4000., 'f187n': 8000., 'f210m': 4000.,
    'f335m': 2500., 'f360m': 2500., 'f405n': 5000., 'f410m': 2500., 'f480m': 5000.,
    # channel-sibling estimates (not yet measured from per-field crf data):
    'f212n': 4000., 'f466n': 5000., 'f115w': 4000., 'f200w': 4000.,
    'f356w': 2500., 'f444w': 2500.,
    'f164n': 8000., 'f323n': 5000., 'f470n': 5000.,
}


def _satstar_floor_band(header):
    """Lower-case science bandpass that keys ``_SATSTAR_DATA_FLOOR`` and
    ``SAT_SEVERITY_FLOOR`` (#950).

    NIRCam parks its pupil-wheel bands behind a wide blocker: F405N and F466N
    frames read ``FILTER=F444W``, F323N reads ``F322W2``, F164N and F162M read
    ``F150W2``.  A FILTER lookup gave F405N the F444W severity floor, F323N and
    F164N no floor, and left every pupil-wheel band without a data floor.
    ``''`` (floor 0, gate off) when the header names no bandpass.

    A non-bandpass pupil element (WLP8, GRISMR) also wins over FILTER here, so a
    weak-lens or grism frame reads band ``wlp8`` or ``grismr`` and gets floor
    (0, 0); neither is science imaging, and no warning fires for them."""
    return _frame_bandpass(header).lower()


_SATSTAR_FLOOR_UNLISTED_WARNED = set()


def _warn_unlisted_floor_band(band):
    """Print one line per band when a NIRCam narrow or medium band is in
    neither floor table, so that it does not run ungated unnoticed (#950).
    NIRCam wide bands and all MIRI bands (W and C suffixes) are deliberately
    unlisted (0 = gate off) and stay quiet.  Never raises."""
    band = str(band).lower()
    if (not re.fullmatch(r'f\d{3}[mn]', band)
            or band in _SATSTAR_DATA_FLOOR or band in SAT_SEVERITY_FLOOR
            or band in _SATSTAR_FLOOR_UNLISTED_WARNED):
        return
    _SATSTAR_FLOOR_UNLISTED_WARNED.add(band)
    print(f"WARNING: satstar: {band.upper()} has no entry in _SATSTAR_DATA_FLOOR "
          f"or SAT_SEVERITY_FLOOR; the data and severity gates are off for it "
          f"(set SATSTAR_DATA_FLOOR / SATSTAR_SEVERITY_FLOOR or add table rows)",
          flush=True)


def _resolve_satstar_severity_floor(filtername, explicit=None):
    """Severity floor: explicit arg > env SATSTAR_SEVERITY_FLOOR > per-filter
    SAT_SEVERITY_FLOOR > 0 (gate off)."""
    if explicit is not None and float(explicit) > 0:
        return float(explicit)
    _env = os.environ.get('SATSTAR_SEVERITY_FLOOR')
    if _env is not None:
        try:
            return float(_env)
        except ValueError:
            pass
    return float(SAT_SEVERITY_FLOOR.get(str(filtername).lower(), 0.0))


#: Columns of ``*_satstar_severity_dropped.fits``.
SEVERITY_DROP_COLUMNS = ('xcentroid', 'ycentroid', 'core_peak', 'npix',
                         'sat_severity_floor', 'sat_data_floor')


def severity_drop_records(sci, sources, drop_lab, core_peak):
    """One record per component the pre-fit severity gate drops.

    The position is the component's brightest finite ``sci`` pixel: the gate
    only drops components with no NaN-variance pixel, so the star's own peak
    is in the component, and ``_handoff_restore_pixels`` finds the component
    from the 3x3 pixels around it.
    """
    sci = np.asarray(sci, dtype=float)
    vals = np.where(np.isfinite(sci), sci, -np.inf)
    drop_lab = np.asarray(drop_lab, dtype=int)
    pos = ndimage.maximum_position(vals, labels=sources, index=drop_lab)
    npix = ndimage.sum_labels(np.ones(sources.shape), labels=sources,
                              index=drop_lab)
    return [{'xcentroid': float(p[1]), 'ycentroid': float(p[0]),
             'core_peak': float(pk), 'npix': int(n)}
            for p, pk, n in zip(pos, np.atleast_1d(core_peak),
                                np.atleast_1d(npix))]


def severity_drop_table(records, saturated, severity_floor, data_floor=None):
    """``*_satstar_severity_dropped.fits`` rows: severity-gate drops that no
    later seeding put back.

    The peak / sub-floor / partner / sibling seeding after the gate can
    re-seed a dropped star, which then reaches the fit and, if rejected, the
    gate-reject hand-off.  Only drops whose peak pixel is outside the final
    ``saturated`` mask are kept: those leave the satstar channel with no fit
    and no ``*_satstar_rejected.fits`` row, and their any-group SATURATED
    core is masked out of the daophot fit, so neither channel models them
    unless they are handed off (cataloging ``_severity_drop_handoff_xy``).
    Always returns a table (possibly empty) so a rerun overwrites a stale file.

    ``data_floor`` (the frame's ``sat_data_floor``, 0 when off) is stored per
    row for the hand-off's transient guard: a drop whose own ``core_peak`` is
    below it is not handed off.  The data-floor gate tests the 5 px maximum
    filter, so a cosmic-ray SATURATED block on the sky next to an unsaturated
    star passes it on the star's pixels.
    """
    keep = []
    ny, nx = np.shape(saturated)
    for rec in records:
        ix, iy = int(round(rec['xcentroid'])), int(round(rec['ycentroid']))
        if 0 <= iy < ny and 0 <= ix < nx and saturated[iy, ix]:
            continue
        keep.append(rec)
    tab = table.Table(
        {'xcentroid': np.array([r['xcentroid'] for r in keep], dtype=float),
         'ycentroid': np.array([r['ycentroid'] for r in keep], dtype=float),
         'core_peak': np.array([r['core_peak'] for r in keep], dtype=float),
         'npix': np.array([r['npix'] for r in keep], dtype=int),
         'sat_severity_floor': np.full(len(keep), float(severity_floor or 0.0)),
         'sat_data_floor': np.full(len(keep), float(data_floor or 0.0))})
    tab.meta['NDROPPED'] = len(records)  # gate drops before re-seeding
    return tab


def find_saturated_stars(fitsdata, min_sep_from_edge=5, edge_npix=10000,
                         spike_merge_gap=0, spike_merge_ratio=3.0,
                         sat_data_floor=0.0, severity_floor=0.0,
                         partner_xy=None, partner_frac=0.25,
                         sibling_xy=None, sibling_radius_px=None,
                         severity_drops=None, seed_require_sat_dq=False):
    """
    Identify candidate saturated stars from the DQ plane.

    This helper builds a boolean mask of saturated pixels from
    ``dqflags.pixel['SATURATED']``, explicitly removes pixels flagged as cosmic
    rays (``dqflags.pixel['JUMP_DET']``), labels connected components, and
    suppresses large edge-adjacent saturated regions.

    Parameters
    ----------
    fitsdata : astropy.io.fits.HDUList
        Open FITS HDU list containing a ``DQ`` extension.
    min_sep_from_edge : int, optional
        Dilation iterations applied when masking edge-associated saturated
        structures.
    edge_npix : int, optional
        Minimum connected saturated area (pixels) used to classify a component
        as an edge source.
    spike_merge_gap : int, optional
        If >0, merge small saturated diffraction-spike satellite components into
        a dominant nearby core within this many px (see
        ``_merge_spike_satellites``).  0 = off (legacy connectivity labeling).
    spike_merge_ratio : float, optional
        A satellite is folded into the core only if core_area >= this x
        satellite_area, protecting comparable-size separate stars.
    severity_drops : list, optional
        When given, one dict per component the pre-fit severity gate drops is
        appended to it (``severity_drop_records``): the components this
        channel disowns as weakly saturated, for the daophot hand-off.
    seed_require_sat_dq : bool, optional
        Drop the peak-based and sub-floor seeds whose component holds no
        DQ-SATURATED pixel (#991).  Those seeds exist for stars whose core is
        suppressed without being flagged; where the filter's severity floor
        sits below the flux at which the detector really flags saturation
        (F212N: floor 4000, flag onset 38017 MJy/sr) they instead pick up
        ordinary unsaturated stars.  The test reads the DQ array (SATURATED
        after the cosmic-ray cleanup, before the data-floor and severity
        gates), not the seed kind: a flagged component the severity gate
        dropped is re-seeded as ``subfloor`` and still carries the flag.
        Partner and sibling seeds are not affected.  Default off.

    Returns
    -------
    saturated : numpy.ndarray
        Boolean mask of saturated, non-cosmic-ray pixels after edge masking.
    sources : numpy.ndarray
        Integer connected-component label image returned by
        ``scipy.ndimage.label``.
    coms : list[tuple[float, float]]
        Centers of mass (y, x) for labeled saturated components.
    """

    dq = fitsdata['DQ'].data
    saturated = (dq & dqflags.pixel['SATURATED']) > 0
    # Seeding and fit-masking use DIFFERENT saturation masks.  A pixel saturated
    # in a late group but good in group 0 is recovered by the ramp fit and
    # carries no DO_NOT_USE; only 0-good-group pixels do.
    #   SEED on the FULL saturated mask.  A moderately saturated star whose core
    #     was recovered is otherwise never seeded and never cataloged -- daofind
    #     cannot fit its core either -- which lost real W51 cluster stars.
    #   FIT-MASK the DILATED saturated component (`_sat_for_mask`, the zeroframe
    #     deep core if there is one, else `saturated`, OR-ed with other sources'
    #     saturated pixels).  Recovered late-group pixels are excluded from the
    #     fit too, and apply_wing_selfcal (SATSTAR_WINGCAL) exists to correct the
    #     bias that masking the core puts into the wing fit.
    #     The FIT has never used `saturated & _unrecoverable` -- that pair only
    #     sets a diagnostic flag bit below -- and `isnan(VAR_POISSON)` is not a
    #     portable truly-lost test anyway: on a _cal product it can be empty
    #     while every SATURATED pixel is DO_NOT_USE.  Where it is populated it
    #     marks only the SATURATED pixels with no good group (SATURATED &
    #     DO_NOT_USE, SCI/ERR/VAR_* all NaN), not every SATURATED pixel: on
    #     the 10678 _cal and _destreak_crf frames that is 14.7% of them on
    #     NRCBLONG F480M and 22% on NRCB1, and the rest kept a finite
    #     ramp-fit rate and variance (identical counts in _cal and _crf).
    #     OPEN (#213): whether frame0-recovered wings should instead be fit
    #     -- see #213 and SATURATED_PIXEL_HANDLING.md section 2b.
    # SATSTAR_SEED_REQUIRE_DO_NOT_USE=1 restores the old narrow seed, for
    # debugging only.
    _truly_lost_restricted = False
    if int(os.environ.get('SATSTAR_SEED_REQUIRE_DO_NOT_USE', 0)):
        _truly_lost = saturated & ((dq & dqflags.pixel['DO_NOT_USE']) > 0)
        if np.any(_truly_lost):
            saturated = _truly_lost
            _truly_lost_restricted = True
    cosmic_rays = (dq & dqflags.pixel['JUMP_DET']) > 0
    # JUMP_DET vs SATURATED disambiguation: the JWST ramp fitter sets
    # JUMP_DET on saturated ramps because non-linear ramp curvature looks
    # like a jump.  So saturated cores of bright stars come back with
    # *every* pixel also flagged JUMP_DET.  Naively masking out (sat &
    # ~cr) erases entire saturated stars from the satstar fitter — that
    # was the cause of unsubtracted stars in 6/12 sickle F480M frames
    # for source (17:46:16.090,-28:47:49.47) on 2026-05-15.
    # Real cosmic rays are typically 1-2 pixels; saturated star cores
    # are 5+ pixel clusters.  Keep saturated pixels that belong to a
    # cluster of size >= 3 even when JUMP_DET is set (assume the JUMP_DET
    # is the ramp nonlinearity from saturation, not a CR).  Isolated
    # 1-2 px saturated+JUMP_DET pixels are removed as before.
    if np.any(saturated):
        _sat_labels_for_cr, _n = label(saturated)
        if _n > 0:
            _sat_sizes_for_cr = sum_labels(
                saturated, _sat_labels_for_cr, np.arange(_n) + 1)
            _cluster_size_at_pix = np.where(
                _sat_labels_for_cr > 0,
                _sat_sizes_for_cr[_sat_labels_for_cr - 1],
                0,
            )
            remove_as_cr = cosmic_rays & (_cluster_size_at_pix < 3)
        else:
            remove_as_cr = cosmic_rays
    else:
        remove_as_cr = cosmic_rays
    saturated = saturated & (~remove_as_cr)
    # DQ-SATURATED pixels before any gate or seed; read by seed_require_sat_dq.
    _sat_dq_pre = saturated.copy()

    sources, nsource = label(saturated)
    print('Saturated starfinding: nsources=', nsource, flush=True)
    # NOTE (2026-07-11): zero DQ-SATURATED components must NOT short-circuit
    # here -- the PEAK-BASED and SUB-FLOOR seeding blocks below can still add
    # unflagged charge-migration/suppression-strip components on a DQ-clean
    # frame (previously such frames were never seeded at all).  The label-
    # indexed gate blocks below are guarded with ``nsource`` instead, and the
    # empty short-circuit happens after seeding (the spike-merge / size /
    # edge logic below it cannot take an empty label set: ``sum_labels`` on
    # an empty index reduces with ``np.amin`` over nothing -> ValueError).

    # MIN LOST-CORE SIZE.  A genuine saturated star's truly-lost core is a COMPACT
    # cluster (W51 F480M deep-saturated star: 75 px core); scattered 1-4 px
    # truly-lost fragments on bright extended emission are isolated bad/DNU
    # pixels, not a star core.  Drop components below the floor so they never seed
    # a phantom satstar.  Applied ONLY when the truly-lost (DO_NOT_USE) restriction
    # is active -- in the SATURATED-only fallback we cannot tell a small real core
    # from a fragment, so the legacy behaviour is preserved.  Tune/disable with
    # SATSTAR_MIN_LOST_CORE (default 5; 0/1 disables).
    _min_core = int(os.environ.get('SATSTAR_MIN_LOST_CORE', 5))
    if _truly_lost_restricted and _min_core > 1 and nsource:
        _sz = sum_labels(saturated, sources, np.arange(nsource) + 1)
        _small_lab = (np.arange(nsource) + 1)[_sz < _min_core]
        if len(_small_lab):
            saturated = saturated & (~np.isin(sources, _small_lab))
            sources, nsource = label(saturated)
            print(f"Saturated starfinding: min-core ({_min_core}px) dropped "
                  f"{len(_small_lab)} scattered truly-lost fragment(s) -> "
                  f"nsources={nsource}", flush=True)
            if nsource == 0:
                return saturated, sources, [], []

    # DATA-VALUE FLOOR: drop DQ-SATURATED components sitting on FAINT data (a
    # spurious flag), keeping only genuine saturated stars (bright wings, or a
    # NaN-variance unrecoverable core).  See _SATSTAR_DATA_FLOOR docstring.  Runs
    # BEFORE spike-merge/edge logic so spurious components never participate.
    if sat_data_floor and sat_data_floor > 0 and nsource:
        sci = np.asarray(fitsdata['SCI'].data, dtype=float)
        unrec = (np.isnan(fitsdata['VAR_POISSON'].data)
                 if 'VAR_POISSON' in [h.name for h in fitsdata]
                 else np.zeros(sci.shape, dtype=bool))
        # 5px max-filter picks up the charge-migration wings just outside the
        # (low/NaN) saturated core of a real star.
        sci_wing = ndimage.maximum_filter(
            np.where(np.isfinite(sci), sci, -np.inf), size=5)
        _idx = np.arange(1, nsource + 1)
        comp_wingmax = np.asarray(
            ndimage.maximum(sci_wing, labels=sources, index=_idx), dtype=float)
        comp_unrec = np.asarray(
            ndimage.maximum(unrec.astype(np.uint8), labels=sources, index=_idx)) > 0
        drop_lab = _idx[(~comp_unrec) & np.isfinite(comp_wingmax)
                        & (comp_wingmax < float(sat_data_floor))]
        if len(drop_lab):
            saturated = saturated & (~np.isin(sources, drop_lab))
            sources, nsource = label(saturated)
            print(f"Saturated starfinding: data-floor ({sat_data_floor:g} MJy/sr) "
                  f"dropped {len(drop_lab)} spurious low-data DQ-SATURATED "
                  f"component(s) -> nsources={nsource}", flush=True)
            if nsource == 0:
                return saturated, sources, [], []

    # SATURATION-SEVERITY GATE: a component with NO unrecoverable (NaN-variance)
    # core whose brightest IN-COMPONENT pixel is below the filter's true
    # saturation level cannot be a saturated star -- it is the any-group
    # SATURATED over-flag on an ordinary star (recoverable later-group pixels).
    # Seeding it produces a wing-only satstar fit 0.4-2.2 mag too FAINT that
    # then OVERWRITES the star's correct daophot flux (the sat<->unsat CMD
    # jump; Brick F182M: 362 fakes = 45% of the satstar catalog, zero saturated
    # pixels in-frame).  Distinct from the wing data-floor above: that guard
    # kills faint spurious flags; this one kills BRIGHT-star over-flags whose
    # wings easily clear the wing floor.  See SAT_SEVERITY_FLOOR.
    if severity_floor and severity_floor > 0 and nsource:
        sci = np.asarray(fitsdata['SCI'].data, dtype=float)
        unrec = (np.isnan(fitsdata['VAR_POISSON'].data)
                 if 'VAR_POISSON' in [h.name for h in fitsdata]
                 else np.zeros(sci.shape, dtype=bool))
        _idx = np.arange(1, nsource + 1)
        comp_coremax = np.asarray(
            ndimage.maximum(np.where(np.isfinite(sci), sci, -np.inf),
                            labels=sources, index=_idx), dtype=float)
        comp_unrec = np.asarray(
            ndimage.maximum(unrec.astype(np.uint8), labels=sources,
                            index=_idx)) > 0
        drop_lab = _idx[(~comp_unrec) & np.isfinite(comp_coremax)
                        & (comp_coremax < float(severity_floor))]
        if len(drop_lab):
            if severity_drops is not None:
                severity_drops.extend(severity_drop_records(
                    sci, sources, drop_lab, comp_coremax[drop_lab - 1]))
            saturated = saturated & (~np.isin(sources, drop_lab))
            sources, nsource = label(saturated)
            print(f"Saturated starfinding: severity gate ({severity_floor:g} "
                  f"MJy/sr) dropped {len(drop_lab)} unsaturated over-flagged "
                  f"component(s) (no NaN-variance core, peak below the true "
                  f"saturation level) -> nsources={nsource}", flush=True)
            if nsource == 0:
                return saturated, sources, [], []

    # Seed-provenance image (gate diagnostics): 1 = DQ-SATURATED origin,
    # 2 = peak-based seed, 3 = sub-floor seed.  Painted as the seeding blocks
    # add pixels; per-component kind resolved at the end (min nonzero, so a
    # component containing any DQ pixels reads 'dqsat').
    _kind_img = np.where(saturated, np.uint8(1), np.uint8(0))

    # PEAK-BASED SEEDING (2026-07-10): stars whose pixels EXCEED the filter's
    # true-saturation level but were never DQ-SATURATED-flagged (brick F182M:
    # 96% of the 13.5<mB<14.25 red-offset stars have ZERO SAT pixels yet peak
    # ~7300 MJy/sr > the 4000 floor).  Their cores are charge-migration
    # suppressed (flux bled to the rim, outside daophot's 5x5 stamp), biasing
    # daophot ~0.3 mag faint -- the residual CMD red bump between the floor
    # and the DQ-flagging level.  Seed them into the satstar channel, whose
    # masked-core + calibrated-wing machinery handles migration correctly.
    if severity_floor and severity_floor > 0:
        sci_ps = np.asarray(fitsdata['SCI'].data, dtype=float)
        bright_unflagged = (np.isfinite(sci_ps) & (sci_ps > float(severity_floor))
                            & (~saturated))
        if bright_unflagged.any():
            add, nadd = label(bright_unflagged)
            # keep components of >=2 px (single hot pixels are CRs/artifacts)
            szs = np.asarray(ndimage.sum_labels(bright_unflagged, add,
                                                np.arange(1, nadd + 1)))
            keep_lab = np.arange(1, nadd + 1)[szs >= 2]
            if len(keep_lab):
                # DILATE by 2 px: charge migration suppresses the star's
                # shoulder BEYOND the pixels that exceed the floor; without
                # dilation the wing fit anchors on the partially-suppressed
                # shoulder and stays ~0.1 mag faint (brick 13.5<mB<14.25
                # residual after seeding: +0.12 vs +0.34 unseeded).
                _addmask = binary_dilation(np.isin(add, keep_lab), iterations=2)
                saturated = saturated | _addmask
                _kind_img[_addmask & (_kind_img == 0)] = 2
                sources, nsource = label(saturated)
                print(f"Saturated starfinding: peak-based seeding added "
                      f"{len(keep_lab)} unflagged charge-migration component(s) "
                      f"(data > {severity_floor:g}) -> nsources={nsource}",
                      flush=True)

    # Sub-floor seeding: core suppression fades in gradually, it is not a step at
    # the severity floor, so stars peaking at ~0.4-1.0x the floor are up to
    # ~0.4 mag too faint with nothing flagged (Brick F410M, where F405N-F410M
    # plunges just below the floor).  Seed components peaking in
    # [frac*floor, floor) so the suppressed core is masked and the flux comes
    # from the linear wings.  The mask has to be amplitude-derived -- the
    # DQ-saturated area is zero here.  The post-fit implied-peak gate then sorts
    # them out: a truly suppressed star's wing fit implies a peak above the
    # threshold, an unsuppressed one implies its own sub-floor peak and is
    # dropped.  Size-capped so extended emission cannot seed.
    _subfloor_frac = float(os.environ.get('SATSTAR_SUBFLOOR_SEED_FRAC', 0.35))
    if severity_floor and severity_floor > 0 and 0 < _subfloor_frac < 1:
        sci_ps = np.asarray(fitsdata['SCI'].data, dtype=float)
        sub_bright = (np.isfinite(sci_ps)
                      & (sci_ps > _subfloor_frac * float(severity_floor))
                      & (~saturated))
        if sub_bright.any():
            add, nadd = label(sub_bright)
            _lab_idx = np.arange(1, nadd + 1)
            szs = np.asarray(ndimage.sum_labels(sub_bright, add, _lab_idx))
            pk = np.asarray(ndimage.maximum(
                np.where(np.isfinite(sci_ps), sci_ps, -np.inf),
                labels=add, index=_lab_idx))
            # >=2 px (reject hot pixels/CRs), <=50 px (reject extended
            # emission), peak below the floor (above-floor components were
            # already seeded by the block above).
            keep_lab = _lab_idx[(szs >= 2) & (szs <= 50)
                                & (pk < float(severity_floor))]
            if len(keep_lab):
                _addmask = binary_dilation(np.isin(add, keep_lab), iterations=2)
                saturated = saturated | _addmask
                _kind_img[_addmask & (_kind_img == 0)] = 3
                sources, nsource = label(saturated)
                print(f"Saturated starfinding: sub-floor seeding added "
                      f"{len(keep_lab)} suppression-strip component(s) "
                      f"(data > {_subfloor_frac:g} x {severity_floor:g}) "
                      f"-> nsources={nsource}", flush=True)

    # SEED-REQUIRES-SAT-DQ (#991): drop peak / sub-floor components with no
    # DQ-SATURATED pixel.  Runs before the partner and sibling blocks so their
    # seeds (kinds 4, 5) can still claim the pixels; _kind_img is cleared on
    # the dropped pixels for that.  A component that merged with a flagged one
    # reads kind 1 and is kept; so is a flagged component the severity gate
    # dropped and the sub-floor block re-seeded (its _sat_dq_pre pixels).
    if seed_require_sat_dq and severity_floor and severity_floor > 0 and nsource:
        _idx = np.arange(1, nsource + 1)
        _has_dq = np.asarray(ndimage.maximum(
            _sat_dq_pre.astype(np.uint8), labels=sources, index=_idx)) > 0
        _kmin_seed = np.asarray(ndimage.minimum(
            np.where(_kind_img > 0, _kind_img, np.uint8(255)),
            labels=sources, index=_idx))
        _no_dq_lab = _idx[(~_has_dq) & np.isin(_kmin_seed, (2, 3))]
        if len(_no_dq_lab):
            _gone = np.isin(sources, _no_dq_lab)
            saturated = saturated & (~_gone)
            _kind_img[_gone] = 0
            sources, nsource = label(saturated)
            print(f"Saturated starfinding: seed-requires-SAT-DQ dropped "
                  f"{len(_no_dq_lab)} peak/sub-floor seed(s) with no "
                  f"DQ-SATURATED pixel -> nsources={nsource}", flush=True)

    # PARTNER-BAND SEEDING (Phase A1, pair-consistent substitution): positions
    # where the SAME star was accepted as a satstar in a near-degenerate
    # partner band (e.g. F410M<->F405N, F182M<->F187N).  Asymmetric
    # substitution leaves one-band-repaired colors wrong by magnitudes (strip
    # audit 2026-07-11: F410M 1490 substituted vs F405N 513).  Seed an
    # amplitude-derived blob at each partner position when local pixels exceed
    # partner_frac*floor (lower than the sub-floor frac -- the partner
    # detection is independent evidence of saturation); the post-fit
    # implied-peak gate still arbitrates, so a star genuinely unsuppressed in
    # THIS band is rejected and keeps its (correct) daophot photometry.
    if (partner_xy is not None and len(partner_xy)
            and severity_floor and severity_floor > 0):
        sci_ps = np.asarray(fitsdata['SCI'].data, dtype=float)
        _ny, _nx = sci_ps.shape
        _thr = float(partner_frac) * float(severity_floor)
        _pmask = np.zeros_like(saturated)
        _n_seeded = 0
        for _px, _py in partner_xy:
            _ix, _iy = int(round(float(_px))), int(round(float(_py)))
            if not (0 <= _iy < _ny and 0 <= _ix < _nx):
                continue
            _sl = (slice(max(_iy - 6, 0), min(_iy + 7, _ny)),
                   slice(max(_ix - 6, 0), min(_ix + 7, _nx)))
            _loc = (np.isfinite(sci_ps[_sl]) & (sci_ps[_sl] > _thr)
                    & (~saturated[_sl]))
            if _loc.any():
                _pmask[_sl] |= _loc
                _n_seeded += 1
        if _pmask.any():
            _addmask = binary_dilation(_pmask, iterations=2)
            saturated = saturated | _addmask
            _kind_img[_addmask & (_kind_img == 0)] = 4
            sources, nsource = label(saturated)
            print(f"Saturated starfinding: partner-band seeding added "
                  f"{_n_seeded} pair-consistency seed(s) "
                  f"(data > {partner_frac:g} x {severity_floor:g}) "
                  f"-> nsources={nsource}", flush=True)

    # SIBLING-EXPOSURE SEEDING (#925 item 3): positions where the SAME star in
    # the SAME band was measured in OTHER exposures of this observation.
    #
    # o132: 15.3% (F480M) / 14.7% (F212N) of star-exposures are covered by an
    # exposure that produced no satstar row there, and roughly 70% of the
    # single-measurement stars are covered by more than one exposure.  Those
    # stars therefore have no position scatter and no averaging, purely because
    # this exposure's DQ/severity state fell the other side of a threshold that
    # the star straddles.
    #
    # Unlike every seeding block above, this one applies NO amplitude
    # threshold.  The whole point is the exposure where the star is NOT
    # saturated: requiring a bright pixel here would re-impose the condition
    # that created the gap.  Seeding without an amplitude test means the
    # component often has no suppressed core at all, so the amplitude-derived
    # mask comes out empty and the "wing fit" degrades to an ordinary PSF fit
    # -- which is the correct measurement for an unsaturated star, and is why
    # these rows are POSITION-ONLY: they join the position ensemble and are
    # barred from the flux (see position_only in the output table).
    if sibling_xy is not None and len(sibling_xy):
        _sib_r = (int(sibling_radius_px) if sibling_radius_px is not None
                  else int(os.environ.get('SATSTAR_SIBLING_SEED_RADIUS_PX', 3)))
        sci_ps = np.asarray(fitsdata['SCI'].data, dtype=float)
        _ny, _nx = sci_ps.shape
        _yy, _xx = np.ogrid[-_sib_r:_sib_r + 1, -_sib_r:_sib_r + 1]
        _disc = (_xx**2 + _yy**2) <= _sib_r**2
        _smask = np.zeros_like(saturated)
        _n_sib = 0
        for _px, _py in sibling_xy:
            _ix, _iy = int(round(float(_px))), int(round(float(_py)))
            if not (0 <= _iy < _ny and 0 <= _ix < _nx):
                continue
            _y0, _y1 = max(_iy - _sib_r, 0), min(_iy + _sib_r + 1, _ny)
            _x0, _x1 = max(_ix - _sib_r, 0), min(_ix + _sib_r + 1, _nx)
            _sub = _disc[_y0 - (_iy - _sib_r):_y1 - (_iy - _sib_r),
                         _x0 - (_ix - _sib_r):_x1 - (_ix - _sib_r)]
            _new = _sub & (~saturated[_y0:_y1, _x0:_x1])
            if _new.any():
                _smask[_y0:_y1, _x0:_x1] |= _new
                _n_sib += 1
        if _smask.any():
            saturated = saturated | _smask
            _kind_img[_smask & (_kind_img == 0)] = 5
            sources, nsource = label(saturated)
            print(f"Saturated starfinding: sibling-exposure seeding added "
                  f"{_n_sib} position-only seed(s) at r={_sib_r} px "
                  f"-> nsources={nsource}", flush=True)

    if nsource == 0:
        # Nothing DQ-flagged and nothing seeded: empty result (the logic
        # below cannot take an empty label set).
        return saturated, sources, [], []

    # Fold disconnected diffraction-spike satellites into their dominant core
    # BEFORE edge/size logic so one star -> one component -> one satstar fit
    # (kills the per-frame hex of spike-tip duplicates).  Size-gated so two
    # comparable separate stars are never fused.
    sources, nsource = _merge_spike_satellites(
        saturated, sources, nsource, spike_merge_gap, spike_merge_ratio)
    # Merge COMPARABLE-size overlapping saturated cores (one bright star split by
    # a DQ gap into fragments the spike merge's ratio gate leaves separate ->
    # per-frame overlapping-PSF crater).  Ext-emission NIRCam only (driver sets
    # SATSTAR_COMPONENT_OVERLAP_FRAC); 0 = off -> other fields unchanged.
    _ovl_frac = float(os.environ.get('SATSTAR_COMPONENT_OVERLAP_FRAC', 0.0))
    _ovl_minpx = int(os.environ.get('SATSTAR_COMPONENT_OVERLAP_MIN_PX', 250))
    sources, nsource = _merge_overlapping_components(
        saturated, sources, nsource, _ovl_frac, min_big_px=_ovl_minpx)
    sizes = sum_labels(saturated, sources, np.arange(nsource)+1)
    msfe = min_sep_from_edge

    # which sources are edge sources?  Anything w/ more than edge_npix contiguous "saturated" pixels
    edge_ids = np.where(sizes > edge_npix)[0]
    # id 0 is the non-saturated zone that we've excluded [but reading this code 3/28/2026, I'm skeptical this makes sense]
    edge_ids = edge_ids[1:]
    edge_mask = np.isin(sources, edge_ids)
    _edge_remove = ndimage.binary_dilation(edge_mask, iterations=msfe)
    # PRESERVE genuine-saturation cores (2026-06-23).  The >edge_npix suppression
    # targets large detector-edge saturated bleeds, but bright EXTENDED EMISSION
    # (2526 cloud-c filament) produces large spurious DQ-SATURATED regions
    # (14717-px component) that ENGULF real saturated stars.  Erasing the whole
    # component deletes the star -- it is then never seeded or fit (the
    # "unidentified saturated star" failure).  The real star is the
    # ``unrecoverable`` (NaN-variance) core, which is genuine even inside a giant
    # spurious-DQ blob.  Keep those core pixels; only the finite spurious-DQ
    # emission is removed, so the surviving component collapses onto the real core
    # (correct COM + sat_area downstream).
    if 'VAR_POISSON' in [h.name for h in fitsdata]:
        _unrec = np.isnan(fitsdata['VAR_POISSON'].data)
        _edge_remove = _edge_remove & (~_unrec)
    saturated = saturated & (~_edge_remove)

    coms = center_of_mass(saturated, labels=sources, index=np.arange(nsource)+1)

    # Resolve per-component seed provenance (min nonzero kind -> DQ wins).
    # min nonzero kind wins, so a sibling seed that lands on a component this
    # exposure ALSO saw as saturated reports the stronger provenance and keeps
    # its flux; 'sibling' means the sibling evidence is the only reason this
    # component exists here, which is exactly the position-only case.
    _kind_names = {1: 'dqsat', 2: 'peak', 3: 'subfloor', 4: 'partner',
                   5: 'sibling'}
    if nsource:
        _kmin = ndimage.minimum(
            np.where(_kind_img > 0, _kind_img, np.uint8(255)),
            labels=sources, index=np.arange(nsource) + 1)
        seed_kinds = [_kind_names.get(int(k), 'dqsat')
                      for k in np.atleast_1d(_kmin)]
    else:
        seed_kinds = []
    return saturated, sources, coms, seed_kinds


_ENV_SWITCH_ON = ('1', 'true', 'yes', 'on')
_ENV_SWITCH_OFF = ('0', 'false', 'no', 'off')


def _env_switch(name, default, env=None):
    """Read an on/off environment switch.  Unset or blank -> ``default``;
    ``1/true/yes/on`` and ``0/false/no/off`` (any case, surrounding whitespace
    ignored) -> on / off.  Any other value raises ``ValueError`` naming the
    variable, the same convention as the daophot hand-off switches
    (``cataloging._handoff_env_flag``): these switches change the fit and the
    satstar cache key, so a typo must not be read silently as either state."""
    env = os.environ if env is None else env
    raw = env.get(name)
    if raw is None or not str(raw).strip():
        return bool(default)
    val = str(raw).strip().lower()
    if val in _ENV_SWITCH_ON:
        return True
    if val in _ENV_SWITCH_OFF:
        return False
    raise ValueError(
        f"{name}={raw!r} is not a recognised on/off value; use one of "
        f"{'/'.join(_ENV_SWITCH_ON)} or {'/'.join(_ENV_SWITCH_OFF)} "
        f"(case-insensitive), or leave it unset for the default "
        f"({'on' if default else 'off'})")


def nircam_lock_min_area_px(fitsdata, env=None):
    """Saturated area (pixels) at and above which ``NIRCAM_SATSTAR_LOCK_POS``
    locks a satstar's position; 0 means every source is locked (the behaviour
    before this gate existed).

    ``NIRCAM_SATSTAR_LOCK_MIN_AREA_ARCSEC2`` (default 0) gives the threshold in
    arcsec^2.  It is converted with the frame's pixel area (SCI ``PIXAR_A2``,
    else the WCS pixel scales), so one value serves SW and LW frames.

    The lock was introduced for large cores whose DQ-saturated extent changes
    from frame to frame (W51 darkfil F480M: 370-659 LW px, 1.5-2.6 arcsec^2);
    for those the raw mask centre of mass is the stable seed.  Compact stellar
    cores are better served by the refined centroid and a bounded fit.  On wd2
    F150W the raw centre of mass sits a median 0.21-0.27 px from the dolphot
    positions; the refined seed plus the 1.5 FWHM bounded fit lands within
    0.03-0.08 px of dolphot (and ~0.1 px of Gaia) for cores up to ~1 arcsec^2.
    Above ~1 arcsec^2 the bounded fit moved 2-3 px off Gaia for 3 of 4 cores.
    """
    env = os.environ if env is None else env
    raw = env.get('NIRCAM_SATSTAR_LOCK_MIN_AREA_ARCSEC2')
    min_as2 = float(raw) if raw is not None and str(raw).strip() else 0.0
    if not min_as2 > 0:
        return 0.0
    pixar = None
    if 'SCI' in fitsdata:
        pixar = fitsdata['SCI'].header.get('PIXAR_A2')
    if pixar is None or not float(pixar) > 0:
        from astropy.wcs.utils import proj_plane_pixel_scales
        scales = np.abs(proj_plane_pixel_scales(frame_wcs(fitsdata).celestial)) * 3600.0
        pixar = float(scales[0] * scales[1])
    return min_as2 / float(pixar)


def _zeroframe_fit_enabled(env=None):
    """``SATSTAR_ZEROFRAME_FIT`` (default ON): anchor the satstar fit on the
    ramp first read wherever a sibling ``_ramp.fits`` exists.

    Parsed by ``_env_switch`` like the #972 switches.  The earlier reader
    turned the anchor off only for ``0``/``false``/``False``, so ``off``,
    ``no`` or ``FALSE`` left it ON; it also feeds the satstar cache key
    (``satstar_fit_switch_signature``), so a misread value keyed the cache on
    the wrong state as well."""
    return _env_switch('SATSTAR_ZEROFRAME_FIT', True, env)


def satstar_fit_switches(env=None):
    """The environment switches that change the ZEROFRAME fit anchor and the
    satstar fit-quality gate (issue #972).  One reader for the fitter and for
    the cache signature (``satstar_fit_switch_signature``), so the two cannot
    drift apart.

    * ``SATSTAR_ZF_RCURVE_GUARD`` (default ON) and ``SATSTAR_ZF_RCURVE_MAXSTEP``
      (1.3): truncate the R(g0) calibration curve at the first bin-to-bin
      change larger than MAXSTEP, up or down (see
      ``zeroframe_recover_saturated``).
    * ``SATSTAR_ZF_KEEP_FINITE`` (default: ``NIRCAM_SATSTAR_RECOVERED_CAP``,
      which cataloging turns on for extended-emission NIRCam): SATURATED pixels
      with a finite, nonzero ramp-fit rate and no DO_NOT_USE are neither
      rewritten nor masked.  On wd2 (#1092), with the cap and
      ``SATSTAR_ZF_FIRST_FRAME`` on, the rewrite read 5-8% above the crf at
      the replaced F150W pixels and the 14.5-16.5 mag saturated stars read
      0.05 mag brighter than the unsaturated ones; keeping the crf removed
      that offset on F150W nrcb3 and reduced the F277W nrcblong 14-17 mag
      offset from +0.03 to -0.01.
    * ``SATSTAR_OBS_PK_FROM_CRF`` (default OFF): the implied-peak gate's
      observed-peak second chance reads the crf values, not the rewrite.
    * ``SATSTAR_ERR_BKG_SCATTER`` (default OFF; ``cataloging`` turns it on for
      extended-emission NIRCam): the robust local-background scatter is added
      to the fit errors in quadrature (``bkg_scatter_fit_error``).
    * ``SATSTAR_MASK_BUFFER_FROM_FIT_MASK`` (default OFF): where the fit mask
      is the ZEROFRAME deep core, the NIRCam adaptive mask buffer is sized
      from the source's deep-core pixels, not from its whole saturated
      component (``satstar_buffer_area``).  Acts only where the anchor runs.
    * ``SATSTAR_ZF_G0_GROUPDQ`` (default: ``NIRCAM_SATSTAR_RECOVERED_CAP``,
      which cataloging turns on for extended-emission NIRCam): first-read
      pixels that the ramp GROUPDQ flags SATURATED (integration 0, group 0)
      join the anchor's deep core instead of being rewritten from a clipped
      value (``zeroframe_recover_saturated(group0_saturated=)``).  The wd2
      F150W evidence (#1065) is from cap-on frames, and the mask needs the
      cap to read the star's own measured core (#1064): with the earlier
      cap it moved the bright stars 2 mag faint.
    * ``SATSTAR_ZF_FIRST_FRAME`` (default: ``NIRCAM_SATSTAR_RECOVERED_CAP``):
      with a multi-frame readout (NFRAMES > 1), the anchor reads the scaled
      first frame (ramp ZEROFRAME extension) where the ramp GROUPDQ flags
      group 0 SATURATED or DO_NOT_USE (``first_frame_group0``).  On wd2
      F150W (SHALLOW4) group 0 flattens once its later frames pile up; the
      jwst saturation step flags those reads DO_NOT_USE and ``ramp_fit``
      takes their rate from the first frame, while the anchor without this
      switch reads only the SATURATED bit and rewrites them as R x (flat
      group 0), up to ~20% low.
    * ``SATSTAR_ZF_RIM_BADPIX`` (default ON): DEAD, HOT and REFERENCE_PIXEL
      pixels are left out of the rim rewrite, and a rewritten rim pixel's
      error is at least the frame's median ERR (``zeroframe_rim_error``).
    * ``SATSTAR_ZF_RCURVE_SATCHECK`` (default ON): the measured R(g0) curve
      is checked against SATURATED pixels that have a ramp-fit rate (finite,
      positive, no DO_NOT_USE, group 0 clean); when the two differ by more
      than a factor ``_RCURVE_SATCHECK_MAX_RATIO`` the curve is rebuilt from
      those pixels (``zeroframe_recover_saturated``).
    * ``SATSTAR_ZF_R_HEADER`` (default: ``NIRCAM_SATSTAR_RECOVERED_CAP``):
      the rim rewrite uses PHOTMJSR / t(group 0) (``zeroframe_header_R``) in
      place of the measured R(g0) curve, on NIRCam frames where an R was
      measured.  The curve's calibration pixels are mostly the wings of
      saturated stars, inflated by charge migration: on wd2 the SW curve sat
      4-9% above the header rate on nrcb3/nrcb4 and 1-2% on nrcb1, and the
      nrcb3 satstars read 0.06 mag brighter than the nrcb1 ones (#1142).
      The rewrite subtracts the level a destreak removed after calibration,
      cal - crf per row and amplifier (``zeroframe_cal_offset``; 0 when no
      sibling cal exists or nothing was removed).
    * ``SATSTAR_ZF_FLAT`` (default OFF): the rim rewrite is divided by the
      pixel flat the calibration applied (``R_FLAT``, read from the CRDS
      cache by ``zeroframe_pixel_flat``), and a measured R(g0) curve is
      calibrated on cal x flat / group 0.  The crf is rate x PHOTMJSR /
      flat while group 0 is raw DN, so R x group 0 alone leaves each
      rewritten pixel off by its flat value (wd2 SW and LW: 16-84% range
      0.97-1.02 at the rim pixels).
    * ``SATSTAR_SEED_CORE_DQ`` (default ON): NaN-variance pixels flagged
      OUTLIER or by the bad-pixel mask are left out of the "genuine
      saturation core" the seed refinement centres on
      (``seed_saturation_core``, #1098).  Acts on every in-FOV seed, with or
      without a ramp.
    * ``SATSTAR_QFIT_LOCAL_GATE`` (default OFF), ``SATSTAR_QFIT_LOCAL_R``
      (default 0, or 10 px when the gate is on) and ``SATSTAR_QFIT_LOCAL_MAX``
      (5.0, the box qfit cap): qfit over the disk r < R around the fit
      ('qfit_local' column), used by the NIRCam fit-quality gate in place of
      the box qfit when the gate is on, for components carrying SATURATED DQ
      only (``satstar_qfit_for_gate``).  ``qfit_local`` sums |residual| over
      the ~300 px disk and divides by the star's flux, so on bright nebula the
      background structure alone lifts it above 1 for a 16-18 mag star.  On
      wd2 F150W nrcb3 (#1058), the 13-19 mag rows that failed only this test
      at 1.0 and had 1 <= qfit_local < 5 all matched a dolphot star (61 of 61,
      51 within 0.3 mag); at qfit_local >= 5, 9 of 17 had no counterpart.
    * ``SATSTAR_DEBLEND_PSF_MARGIN`` (default 0 = OFF): with the ZEROFRAME
      deblend, a secondary peak must exceed this fraction of the PSF model at
      its position after the accepted stars are fitted and subtracted
      (``satstar_deblend._psf_veto_peaks``, #1195).  The synthetic
      single-star runs split most stars on a PSF ring or spike bead without
      it.  Only the deblend reads it, so it is keyed under ``dv`` only for a
      frame whose deblend runs (``--deblend-satstars`` and a sibling
      ``_ramp.fits``).  Needs a gridded in-FOV PSF (otherwise it reports
      ``off`` and the plain search runs).  Cost: the veto fits up to 40 model
      stars by NNLS and, with a ``GriddedPSFModel``, evaluates a spline stamp
      per trial; a review of #1324 timed one synthetic 4,000 px component
      with 8 saturated stars at 10 s with one BLAS thread and 77-88 s on a
      loaded node with default threading, so export ``OMP_NUM_THREADS=1`` in
      any job that turns it on.  Known limit: where the saturated core is
      clipped by the image edge or two cores merge into one invalid region the
      accepted-star positions are wrong and the veto can return MORE centres
      than the plain search (synthetic scenes, ``test_satstar_deblend_psf_veto``).
    * ``SATSTAR_DEBLEND_ORDER`` (default OFF): with the ZEROFRAME deblend,
      the seeds of one component are fitted largest ZF-saturated core first
      (``order_key``), then the unsaturated peaks in detection order.  Every
      seed of a component carries the component's ``sat_area``, so the
      ``-sat_area`` sort alone leaves the order inside a component at the
      raster order of its cores (#1094).  ``sat_area`` itself is unchanged.
    * ``NIRCAM_SATSTAR_RECOVERED_CAP`` (default OFF) and
      ``NIRCAM_SATSTAR_RECOVERED_MIN_PSF_FRAC`` (0.005): the NIRCam
      recovered-core cap and the PSF fraction below which it is skipped
      (``recovered_cap_flux``).  The cap reads only the fitted seed's share of
      a blended component (``recovered_cap_region``).
    """
    env = os.environ if env is None else env
    qloc_gate = _env_switch('SATSTAR_QFIT_LOCAL_GATE', False, env)
    qloc_r = float(env.get('SATSTAR_QFIT_LOCAL_R', '') or (10.0 if qloc_gate else 0.0))
    # Parsed like the cap itself (get_saturated_stars).
    cap_on = bool(int(env.get('NIRCAM_SATSTAR_RECOVERED_CAP', '') or 0))
    return {
        'rcurve_guard': _env_switch('SATSTAR_ZF_RCURVE_GUARD', True, env),
        'rcurve_maxstep': float(env.get('SATSTAR_ZF_RCURVE_MAXSTEP', '') or 1.3),
        'keep_finite': _env_switch('SATSTAR_ZF_KEEP_FINITE', cap_on, env),
        'obs_pk_from_crf': _env_switch('SATSTAR_OBS_PK_FROM_CRF', False, env),
        'err_bkg_scatter': _env_switch('SATSTAR_ERR_BKG_SCATTER', False, env),
        'mask_buffer_from_fit_mask': _env_switch(
            'SATSTAR_MASK_BUFFER_FROM_FIT_MASK', False, env),
        'g0_groupdq': _env_switch('SATSTAR_ZF_G0_GROUPDQ', cap_on, env),
        'first_frame': _env_switch('SATSTAR_ZF_FIRST_FRAME', cap_on, env),
        'rim_badpix': _env_switch('SATSTAR_ZF_RIM_BADPIX', True, env),
        'rcurve_satcheck': _env_switch('SATSTAR_ZF_RCURVE_SATCHECK', True, env),
        'r_header': _env_switch('SATSTAR_ZF_R_HEADER', cap_on, env),
        'zf_flat': _env_switch('SATSTAR_ZF_FLAT', False, env),
        'seed_core_dq': _env_switch('SATSTAR_SEED_CORE_DQ', True, env),
        'deblend_order': _env_switch('SATSTAR_DEBLEND_ORDER', False, env),
        'qfit_local_gate': qloc_gate and qloc_r > 0,
        'qfit_local_r': qloc_r,
        'qfit_local_max': float(env.get('SATSTAR_QFIT_LOCAL_MAX', '') or 5.0),
        'recovered_cap': cap_on,
        'deblend_psf_margin': max(
            float(env.get('SATSTAR_DEBLEND_PSF_MARGIN', '') or 0.0), 0.0),
        'cap_min_psf_frac': float(
            env.get('NIRCAM_SATSTAR_RECOVERED_MIN_PSF_FRAC', '') or 0.005),
    }


#: The satstar fit switches that ``SATSTAR_OPTIN_FILTERS`` scopes by bandpass.
#: ``SATSTAR_QFIT_LOCAL_R`` goes with the gate: left set, an out-of-scope
#: band would still compute the ``qfit_local`` column and carry a different
#: cache key from a run that never exported the gate.
#: ``SATSTAR_MASK_BUFFER_FROM_FIT_MASK``: fleet-scoped to F480M; no F212N evidence (#1507).
SATSTAR_OPTIN_ENV = ('SATSTAR_ZF_KEEP_FINITE', 'SATSTAR_OBS_PK_FROM_CRF',
                     'SATSTAR_QFIT_LOCAL_GATE', 'SATSTAR_QFIT_LOCAL_R',
                     'SATSTAR_DEBLEND_ORDER',
                     'SATSTAR_MASK_BUFFER_FROM_FIT_MASK')
_OPTIN_BANDPASS_RE = re.compile(r'^F\d{3,4}(W2|[WMN])$')


def satstar_optin_in_scope(filtername, env=None):
    """Whether the opt-in satstar fit switches (``SATSTAR_OPTIN_ENV``) apply to
    ``filtername``.

    Env ``SATSTAR_OPTIN_FILTERS`` lists bandpasses, comma- or space-separated
    (``F480M`` or ``F480M,F405N``).  Unset or blank applies the switches to
    every bandpass, as before.  The chain launcher takes one environment per
    chain, so a field whose two bands need different switches (gc-treasury:
    F480M opt-ins, F212N without) sets the switches once and lists the band
    that gets them here.

    Raises
    ------
    ValueError
        A listed name is not a bandpass, or the variable is set and
        ``filtername`` is empty.  A typo would otherwise switch the opt-ins
        off for every bandpass without a word, and the satstar cache key
        would record the off state.
    """
    env = os.environ if env is None else env
    raw = env.get('SATSTAR_OPTIN_FILTERS', '')
    scope = [tok.upper() for tok in raw.replace(',', ' ').split()]
    bad = [tok for tok in scope if not _OPTIN_BANDPASS_RE.match(tok)]
    if bad:
        raise ValueError(
            f"SATSTAR_OPTIN_FILTERS={raw!r}: {bad} not bandpass names (e.g. "
            f"'F480M' or 'F480M,F405N'; unset applies the opt-in satstar "
            f"switches to every bandpass)")
    if not scope:
        return True
    if not filtername:
        raise ValueError(
            f"SATSTAR_OPTIN_FILTERS={raw!r} is set but the frame has no FILTER "
            f"keyword, so the opt-in scope cannot be decided")
    return str(filtername).upper() in scope


@contextlib.contextmanager
def satstar_optin_scope(filtername):
    """Run a satstar fit with the opt-in switches of ``SATSTAR_OPTIN_ENV``
    removed from the environment when ``filtername`` is outside
    ``SATSTAR_OPTIN_FILTERS``; restore them on exit.

    The fit reads these switches from ``os.environ`` at many points (the
    switch signature, the ZEROFRAME anchor, the fit-quality gate), so the
    scope is applied around the whole fit.  Removed means unset: each switch
    takes its default, exactly as in a run that never exported it.
    """
    if satstar_optin_in_scope(filtername):
        yield
        return
    saved = {k: os.environ.pop(k) for k in SATSTAR_OPTIN_ENV
             if k in os.environ}
    if saved:
        print(f"satstar: SATSTAR_OPTIN_FILTERS="
              f"{os.environ.get('SATSTAR_OPTIN_FILTERS', '')!r} does not list "
              f"{filtername}: {', '.join(sorted(saved))} unset for this frame",
              flush=True)
    try:
        yield
    finally:
        os.environ.update(saved)


def satstar_optin_scoped(func):
    """Decorate a function whose first argument is a frame path (or keyword
    ``filename``): run it under ``satstar_optin_scope`` for that frame's
    science bandpass (``mast_names.filtername_from_header``).
    The header is read only when ``SATSTAR_OPTIN_FILTERS`` is set."""
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        if not os.environ.get('SATSTAR_OPTIN_FILTERS', '').strip():
            return func(*args, **kwargs)
        filename = args[0] if args else kwargs['filename']
        # FILTER alone misreads NIRCam pupil-wheel bands: FILTER=F444W,
        # PUPIL=F405N is an F405N exposure.
        try:
            filtername = filtername_from_header(fits.getheader(filename, 0))
        except (OSError, ValueError):
            filtername = ''
        with satstar_optin_scope(filtername):
            return func(*args, **kwargs)
    return wrapper


def _satstar_data_floor_signature(filename, env=None):
    """``'dfr<FRAC>'`` when ``get_saturated_stars`` will take this frame's data
    floor from the readout (it lowers the per-filter table entry and env
    SATSTAR_DATA_FLOOR is unset), else ``''``."""
    env = os.environ if env is None else env
    raw = env.get('SATSTAR_DATA_FLOOR')
    if raw is not None:
        try:
            float(raw)
            return ''
        except ValueError:
            pass
    try:
        with fits.open(filename) as fh:
            h0 = fh[0].header
            photmjsr = fh['SCI'].header.get('PHOTMJSR', h0.get('PHOTMJSR'))
    except (OSError, KeyError):
        return ''
    table = float(_SATSTAR_DATA_FLOOR.get(_satstar_floor_band(h0), 0.0))
    readout = satstar_readout_data_floor(h0, photmjsr, env=env)
    if table > 0 and readout is not None and 0 < readout < table:
        return f"dfr{_satstar_data_floor_readout_frac(env):g}"
    return ''


def _satstar_floor_lookup_signature(filename):
    """``'sf<data>-<sev>to<data>-<sev>'`` when the bandpass lookup of the data
    and severity floor tables differs from the old FILTER lookup (#950), else
    ``''``.  The first pair is what FILTER gave, the second what the bandpass
    gives.  Only pupil-wheel frames can differ, so every other frame keeps its
    key; a catalogue fitted under the FILTER lookup is refit once."""
    try:
        with fits.open(filename) as fh:
            h0 = fh[0].header
    except OSError:
        return ''
    legacy = str(h0.get('FILTER', '')).lower()
    band = _satstar_floor_band(h0)
    old = (float(_SATSTAR_DATA_FLOOR.get(legacy, 0.0)),
           float(SAT_SEVERITY_FLOOR.get(legacy, 0.0)))
    new = (float(_SATSTAR_DATA_FLOOR.get(band, 0.0)),
           float(SAT_SEVERITY_FLOOR.get(band, 0.0)))
    if old == new:
        return ''
    return f"sf{old[0]:g}-{old[1]:g}to{new[0]:g}-{new[1]:g}"


def satstar_uncapped_flux_filters(env=None):
    """Bandpasses whose satstar CATALOG flux is reported without the
    recovered-core cap, from ``NIRCAM_SATSTAR_UNCAPPED_FLUX_FILTERS``.

    Comma- and/or space-separated bandpass names, case-insensitive (returned
    upper-case); unset or blank -> empty, i.e. no behaviour change.  See
    ``apply_uncapped_flux`` (#1186)."""
    env = os.environ if env is None else env
    raw = env.get('NIRCAM_SATSTAR_UNCAPPED_FLUX_FILTERS') or ''
    return frozenset(tok.upper() for tok in raw.replace(',', ' ').split())


def satstar_seed_require_sat_dq_filters(env=None):
    """Bandpasses whose peak-based and sub-floor satstar seeds must hold a
    DQ-SATURATED pixel (``find_saturated_stars(seed_require_sat_dq=...)``),
    from ``SATSTAR_SEED_REQUIRE_SAT_DQ_FILTERS`` (#991).

    Comma- and/or space-separated bandpass names, case-insensitive (returned
    upper-case); unset or blank -> empty, i.e. no behaviour change.  The
    variable changes the fitted seed set and the satstar cache key, so a
    name that is not a bandpass raises ``ValueError`` rather than switching
    the filter off without a word."""
    env = os.environ if env is None else env
    raw = env.get('SATSTAR_SEED_REQUIRE_SAT_DQ_FILTERS') or ''
    scope = [tok.upper() for tok in raw.replace(',', ' ').split()]
    bad = [tok for tok in scope if not _OPTIN_BANDPASS_RE.match(tok)]
    if bad:
        raise ValueError(
            f"SATSTAR_SEED_REQUIRE_SAT_DQ_FILTERS={raw!r}: {bad} not bandpass "
            f"names (e.g. 'F212N' or 'F212N,F405N')")
    return frozenset(scope)


def _frame_bandpass(header):
    """The science bandpass of an exposure header (pupil-wheel narrow/medium
    bands win over the wide filter-wheel blocker, #950), upper-case; ``''``
    when the header names no bandpass."""
    try:
        return str(filtername_from_header(header)).upper()
    except (ValueError, KeyError):
        return ''


def apply_uncapped_flux(base_tab, filtername, env=None):
    """Opt-in "option B" for the recovered-core cap (#1186): report the
    UNCAPPED satstar flux in the catalog while the model and residual keep
    the capped amplitude.

    ``NIRCAM_SATSTAR_RECOVERED_CAP`` lowers ``flux_fit`` (the pre-cap value is
    kept in ``flux_fit_precap``).  In wd2 that leaves F323N/F405N/F466N
    saturated stars +0.03..+0.05 mag faint against dolphot and the
    unsaturated scale, and the capped catalog flux carries more frame-to-frame
    scatter.  When ``filtername`` is listed in
    ``NIRCAM_SATSTAR_UNCAPPED_FLUX_FILTERS`` (see
    ``satstar_uncapped_flux_filters``), every row whose cap bound
    (finite ``flux_fit_precap`` > the capped flux) gets
    ``flux_fit = flux_fit_precap / wingcal_ratio`` (the wing self-calibration
    ratio, 1 where none was applied, so the pooled fallback in
    ``merge_catalogs.apply_pooled_wingcal`` still divides it afterwards) and
    ``flux_err`` is multiplied by the same factor as ``flux_fit`` changed,
    which keeps the row's S/N.  ``flux_uncapped`` (bool) marks the replaced
    rows; it is added only for listed bandpasses, so the default catalog
    schema (and per-frame catalogs cached before this switch) is unchanged.

    ``flux_fit_raw``, ``flux_fit_precap``, the satstar model and the residual
    are untouched.  Out-of-field (``outside_fov_seed``) rows are skipped: their
    ``flux_fit`` feeds ``reconcile_outside_fov_satstar_fluxes`` ->
    ``flux_overrides``, which sets the amplitude of the forced model, so
    uncapping them would change a subtracted model.  Frames whose bandpass is
    listed carry ``uf`` in ``satstar_fit_switch_signature``."""
    if base_tab is None:
        return base_tab
    if str(filtername).upper() not in satstar_uncapped_flux_filters(env):
        return base_tab
    n = len(base_tab)
    replaced = np.zeros(n, dtype=bool)
    if n and 'flux_fit_precap' in base_tab.colnames:
        flux = np.asarray(base_tab['flux_fit'], dtype=float)
        ratio = (np.asarray(base_tab['wingcal_ratio'], dtype=float)
                 if 'wingcal_ratio' in base_tab.colnames else np.ones(n))
        raw = (np.asarray(base_tab['flux_fit_raw'], dtype=float)
               if 'flux_fit_raw' in base_tab.colnames else flux * ratio)
        pre = np.asarray(base_tab['flux_fit_precap'], dtype=float)
        with np.errstate(invalid='ignore'):
            replaced = np.isfinite(pre) & np.isfinite(raw) & (raw > 0) & (pre > raw)
        if 'outside_fov_seed' in base_tab.colnames:
            replaced &= ~np.asarray(base_tab['outside_fov_seed'], dtype=bool)
        if replaced.any():
            factor = np.where(replaced, pre / np.where(raw > 0, raw, 1.0), 1.0)
            base_tab['flux_fit'] = np.where(replaced, pre / ratio, flux)
            if 'flux_err' in base_tab.colnames:
                base_tab['flux_err'] = (
                    np.asarray(base_tab['flux_err'], dtype=float) * factor)
            print(f"uncapped flux: {filtername}: {int(replaced.sum())}/{n} "
                  f"satstar catalog flux(es) reported without the "
                  f"recovered-core cap", flush=True)
    base_tab['flux_uncapped'] = replaced
    return base_tab


def satstar_wing_mult_filters(env=None):
    """Bandpasses whose satstar CATALOG flux gets the wing multiplier of
    ``photometry.wingcal.WING_MULT_TABLE``, from ``SATSTAR_WING_MULT_FILTERS``
    (#1036).

    Comma- and/or space-separated bandpass names, case-insensitive (returned
    upper-case); unset or blank -> empty, i.e. no behaviour change.  The
    variable changes the catalog flux and the satstar cache key, so a name
    that has no table entry raises ``ValueError`` rather than switching the
    correction off without a word."""
    env = os.environ if env is None else env
    raw = env.get('SATSTAR_WING_MULT_FILTERS') or ''
    scope = [tok.upper() for tok in raw.replace(',', ' ').split()]
    bad = [tok for tok in scope if tok not in WING_MULT_TABLE]
    if bad:
        raise ValueError(
            f"SATSTAR_WING_MULT_FILTERS={raw!r}: {bad} have no wing "
            f"multiplier; available: {sorted(WING_MULT_TABLE)}")
    return frozenset(scope)


def apply_wing_multiplier(base_tab, filtername, env=None):
    """Opt-in wing multiplier (#1036): divide the satstar CATALOG flux of a
    listed bandpass by ``wing_multiplier_ratio(wingcal_rmask)``.

    On wd2 F150W the stars with a masked core of r_mask >= 4.5 px read about
    0.3-0.4 mag bright against the narrowband predictions, and the frame
    wing self-calibration (C about 1.0-1.05) does not reach that size.  When
    ``filtername`` is listed in ``SATSTAR_WING_MULT_FILTERS`` (see
    ``satstar_wing_mult_filters``), ``flux_fit`` and ``flux_err`` are divided
    by the ratio and the ratio is recorded in ``wingmult_ratio``.  The column
    is added only for listed bandpasses, so the default catalog schema (and
    per-frame catalogs cached before this switch) is unchanged.

    The ratio stays out of ``wingcal_ratio``: the pooled fallback in
    ``merge_catalogs.apply_pooled_wingcal`` reads ``wingcal_ratio == 1.0`` as
    "per-frame calibration skipped".  ``flux_fit_raw``, ``flux_fit_precap``,
    the satstar model and the residual are untouched.  Out-of-field
    (``outside_fov_seed``) rows are skipped for the reason given in
    ``apply_uncapped_flux``.  Frames whose bandpass is listed carry ``wm`` in
    ``satstar_fit_switch_signature``."""
    if base_tab is None:
        return base_tab
    if str(filtername).upper() not in satstar_wing_mult_filters(env):
        return base_tab
    n = len(base_tab)
    ratio = np.ones(n)
    if n and 'wingcal_rmask' in base_tab.colnames:
        ratio = wing_multiplier_ratio(
            np.asarray(base_tab['wingcal_rmask'], dtype=float), filtername)
        if 'outside_fov_seed' in base_tab.colnames:
            ratio = np.where(np.asarray(base_tab['outside_fov_seed'], dtype=bool),
                             1.0, ratio)
        if (ratio != 1.0).any():
            base_tab['flux_fit'] = np.asarray(base_tab['flux_fit'],
                                              dtype=float) / ratio
            if 'flux_err' in base_tab.colnames:
                base_tab['flux_err'] = np.asarray(base_tab['flux_err'],
                                                  dtype=float) / ratio
            print(f"wing multiplier: {filtername}: {int((ratio != 1.0).sum())}/"
                  f"{n} satstar catalog flux(es) divided by the wing "
                  f"multiplier (max {np.max(ratio):.3f})", flush=True)
    base_tab['wingmult_ratio'] = ratio
    return base_tab


def satstar_epsf_split_active(header, environ=None):
    """True when the in-FOV satstar fits of this frame are split: position
    from the plain STPSF grid, flux from the hybrid grid at that position
    (``epsf_hybrid.satstar_epsf_core_split``, issue #1479).

    Needs a NIRCam detector frame whose filter is in
    ``SATSTAR_EPSF_CORE_SPLIT_FILTERS`` and a core for its detector and filter
    under ``PSF_EPSF_CORE_DIR``; an STPSF run and the merged module (whose grid
    may be a per-detector list) fit as before."""
    if str(header.get('INSTRUME', '')).upper() != 'NIRCAM':
        return False
    if header.get('MODULE') == 'merged':
        return False
    return satstar_split_applies(get_filtername(header), header.get('DETECTOR', ''),
                                 environ=environ)


def satstar_subtract_stpsf_active(header, environ=None):
    """True when this frame's split fits (``satstar_epsf_split_active``)
    subtract the STPSF model at the STPSF fit's own flux: the frame's filter is
    in ``SATSTAR_EPSF_CORE_SUBTRACT_STPSF_FILTERS``
    (``epsf_hybrid.satstar_subtract_stpsf_applies``)."""
    return (satstar_epsf_split_active(header, environ=environ)
            and satstar_subtract_stpsf_applies(
                get_filtername(header), header.get('DETECTOR', ''), environ=environ))


def _split_subtraction_image(model_image, result, pos_psf):
    """The image to subtract for one accepted split fit under
    ``satstar_subtract_stpsf_active``: ``pos_psf`` (the STPSF grid in cutout
    coordinates) at the fitted position with ``flux_fit_posfit``, clipped at
    zero like the hybrid ``model_image`` it replaces.

    The recovered-core cap (``NIRCAM_SATSTAR_RECOVERED_CAP``) lowers
    ``flux_fit`` below ``flux_fit_precap``; the STPSF flux is lowered by the
    same factor, so a capped star stays capped in the image.  ``model_image``
    itself is returned when the fit was not split (no finite positive
    ``flux_fit_posfit``)."""
    if 'flux_fit_posfit' not in result.colnames or not len(result):
        return model_image
    flux = np.array(result['flux_fit_posfit'], dtype=float)
    if 'flux_fit_precap' in result.colnames:
        precap = np.asarray(result['flux_fit_precap'], dtype=float)
        final = np.asarray(result['flux_fit'], dtype=float)
        capped = final < precap
        flux[capped] *= final[capped] / precap[capped]
    if not np.all(np.isfinite(flux) & (flux > 0)):
        return model_image
    yy, xx = np.mgrid[0:model_image.shape[0], 0:model_image.shape[1]]
    image = np.zeros_like(model_image)
    for x_fit, y_fit, _fl in zip(result['x_fit'], result['y_fit'], flux):
        image += np.maximum(
            pos_psf.evaluate(xx, yy, float(_fl), float(x_fit), float(y_fit)), 0)
    return image


def _split_position_flux_fit(psfphot, pos_phot, data, init_params, mask, error):
    """One satstar's split fit (``satstar_epsf_split_active``).

    ``pos_phot`` (the STPSF grid) fits the position, inside the ``x_0``/``y_0``
    bounds already set on ``psfphot``'s model; ``psfphot`` (the hybrid grid)
    then fits the flux with the position fixed there.  Returns ``psfphot``'s
    result with the position fit's ``x_err``/``y_err`` and its flux in
    ``flux_fit_posfit``, or None, with ``psfphot``'s model untouched, when the
    position fit gives no finite position (the caller then fits as before)."""
    model = psfphot.psf_model
    pos_model = pos_phot.psf_model
    _set_position_fixed(pos_model, False)
    for pname in ('x_0', 'y_0'):
        getattr(pos_model, pname).bounds = getattr(model, pname).bounds
    pos = pos_phot(data, init_params=init_params, mask=mask, error=error)
    if not (len(pos) and np.isfinite(float(pos['x_fit'][0]))
            and np.isfinite(float(pos['y_fit'][0]))):
        return None
    at_pos = init_params.copy()
    at_pos['x'] = [float(pos['x_fit'][0])]
    at_pos['y'] = [float(pos['y_fit'][0])]
    _set_position_fixed(model, True)
    result = psfphot(data, init_params=at_pos, mask=mask, error=error)
    for col in ('x_err', 'y_err'):
        if col in pos.colnames and col in result.colnames:
            result[col] = pos[col]
    result['flux_fit_posfit'] = np.asarray(pos['flux_fit'], dtype=float)
    return result


def _fit_infov_satstar(psfphot, data, init_params, mask, error, *,
                       split_pos_grid, x0, y0, pos_phot_kwargs,
                       is_miri, nc_lock, large_infov, label=''):
    """One in-FOV satstar fit in ``get_saturated_stars``, split or not.

    With ``split_pos_grid`` (``satstar_epsf_split_active``), a bounded NIRCam
    fit is split (``_split_position_flux_fit``): the position from a
    ``PSFPhotometry`` on a cutout view of ``split_pos_grid`` (built with
    ``pos_phot_kwargs``), the flux from ``psfphot`` at that position.  A
    locked fit (``nc_lock``) has no position to take from STPSF, and MIRI and
    the large spike-resolving PSF (``large_infov``) fit as before.  When the
    position fit fails, ``psfphot`` fits with a free position, as unsplit.
    On a split frame every row carries ``flux_fit_posfit``, NaN where the fit
    was not split."""
    result = None
    if (split_pos_grid is not None and not is_miri and not nc_lock
            and not large_infov):
        _pos_psf_for_fit = psf_in_cutout_coords(split_pos_grid, x0, y0)
        _pos_phot = PSFPhotometry(psf_model=_pos_psf_for_fit, **pos_phot_kwargs)
        result = _split_position_flux_fit(psfphot, _pos_phot, data,
                                          init_params, mask, error)
        if result is None:
            print(f"satstar split fit: STPSF position fit failed for {label}; "
                  f"fitting the hybrid with a free position", flush=True)
    if result is None:
        result = psfphot(data, init_params=init_params, mask=mask, error=error)
    if split_pos_grid is not None and 'flux_fit_posfit' not in result.colnames:
        result['flux_fit_posfit'] = np.full(len(result), np.nan)
    return result

def satstar_fit_switch_signature(filename, *, deblend_with_zeroframe=False,
                                 env=None):
    """Cache key for the ``satstar_fit_switches`` of one frame.

    Stamped into the per-exposure satstar catalog (meta ``SATFITSW``) beside
    the options-driven ``SATRECOV``, and compared when that cache is reused, so
    a catalog fitted under different switches is refit rather than silently
    returned.  It is ``''`` for every configuration that fits exactly as the
    code did before these switches existed; an unstamped (older) catalog reads
    as ``''`` too, so it stays valid wherever the switches cannot change the
    fit.

    The ZEROFRAME switches only act when the fit anchor runs, i.e. when
    ``remove_saturated_stars`` will load a first read: a sibling ``_ramp.fits``
    exists and ``SATSTAR_ZEROFRAME_FIT`` is on (or the deblend asks for the
    ZEROFRAME).  Frames without one keep ``''`` for that part.  The R-curve
    guard is ON by default, so a frame with a ramp gets a non-empty key by
    default and its older catalog is refit once.

    ``dfr<FRAC>`` marks a frame whose finder data floor comes from the readout
    (``satstar_readout_data_floor``) in place of the per-filter table.

    ``sq`` (``SATSTAR_SEED_CORE_DQ``, ON by default) moves seeds on any frame,
    so every frame's default key carries it and its older catalog is refit
    once.

    ``sf<data>-<sev>to<data>-<sev>`` (#950) marks a pupil-wheel frame whose data
    and severity floors, now keyed by the science bandpass, differ from what the
    old FILTER lookup gave (``_satstar_floor_lookup_signature``).
    """
    sw = satstar_fit_switches(env)
    parts = []
    anchor_runs = ((_zeroframe_fit_enabled(env) or deblend_with_zeroframe)
                   and _find_ramp_for(filename) is not None)
    if anchor_runs:
        zf = ''
        if sw['rcurve_guard']:
            zf += f"g{sw['rcurve_maxstep']:g}"
        if sw['keep_finite']:
            zf += 'k'
        if sw['obs_pk_from_crf']:
            zf += 'o'
        if sw['g0_groupdq']:
            zf += 'd'
        if sw['rim_badpix']:
            zf += 'b'
        if sw['first_frame']:
            zf += 'f'
        if sw['rcurve_satcheck']:
            zf += 'c'
        if sw['r_header']:
            zf += 'h'
        if sw['zf_flat']:
            zf += 'p'
        if sw['mask_buffer_from_fit_mask']:
            # sizes the buffer from the anchor's deep core: anchor frames only
            zf += 'm'
        if zf:
            parts.append('zf' + zf)
    if sw['qfit_local_r'] > 0:
        ql = f"ql{sw['qfit_local_r']:g}"
        if sw['qfit_local_gate']:
            # 's': the gate judges SATURATED-DQ components only.  A catalog
            # stamped by the earlier every-component gate ('...g1') no longer
            # matches and is refit.
            ql += f"g{sw['qfit_local_max']:g}s"
        parts.append(ql)
    if sw['recovered_cap']:
        # Acts on every cap-on NIRCam fit, with or without a ramp.  A catalog
        # stamped before the cap read only the seed's share of a blended
        # component (and before the PSF floor) has no 'cs' and is refit.
        parts.append(f"cs{sw['cap_min_psf_frac']:g}")
    if sw['seed_core_dq']:
        # Acts on every in-FOV seed, with or without a ramp.
        parts.append('sq')
    if deblend_with_zeroframe and anchor_runs and sw['deblend_psf_margin'] > 0:
        # Changes which secondary peaks the deblend keeps (#1195).  The deblend
        # reads the ZEROFRAME, so a frame without a sibling ``_ramp.fits``
        # never runs it and keeps its key.  Left out when off, so the default
        # key is the one before the veto existed.
        parts.append(f"dv{sw['deblend_psf_margin']:g}")
    if sw['deblend_order'] and deblend_with_zeroframe:
        # Reorders the seeds of a deblended component (#1094); acts only
        # where the ZEROFRAME deblend runs.
        parts.append('do')
    if sw['err_bkg_scatter']:
        # Acts on every NIRCam in-FOV fit, with or without a ramp.
        parts.append('es')
    dfr = _satstar_data_floor_signature(filename, env)
    if dfr:
        parts.append(dfr)
    # The floor tables are keyed by the science bandpass (#950); a pupil-wheel
    # frame whose floors changed from the old FILTER lookup is refit.
    sf = _satstar_floor_lookup_signature(filename)
    if sf:
        parts.append(sf)
    # Single-group (G1-only) pixels flagged from the ramp change the seeds and
    # the fit on frames that get flagged ('g1': the auto gate said biased, or
    # G1ONLY_SAT_DQ=1); a catalog fitted without it is stale there.
    from jwst_gc_pipeline.reduction import g1only_dq
    g1 = g1only_dq.signature(filename)
    if g1:
        parts.append(g1)
    # MIRI_USABLE_SLOPE_DQ changes the seeds and the fit mask.
    from jwst_gc_pipeline.reduction import miri_saturation_dq
    us = miri_saturation_dq.signature(filename)
    if us:
        parts.append(us)
    if satstar_uncapped_flux_filters(env):
        # NIRCAM_SATSTAR_UNCAPPED_FLUX_FILTERS changes the per-frame catalog
        # flux_fit/flux_err (not the model) of the listed bandpasses (#1186),
        # so a catalog written without it is stale there.  Only a frame whose
        # own bandpass is listed gets the part; the default (empty list) and
        # every unlisted band keep their keys.
        try:
            with fits.open(filename) as fh:
                _bp = _frame_bandpass(fh[0].header)
        except OSError:
            _bp = ''
        if _bp in satstar_uncapped_flux_filters(env):
            parts.append('uf')
    if satstar_seed_require_sat_dq_filters(env):
        # SATSTAR_SEED_REQUIRE_SAT_DQ_FILTERS changes the seed set (#991), so
        # a catalog written without it is stale for the listed bandpasses.
        # Same per-frame bandpass rule as 'uf'; the default (empty list) and
        # every unlisted band keep their keys.
        try:
            with fits.open(filename) as fh:
                _bp = _frame_bandpass(fh[0].header)
        except OSError:
            _bp = ''
        if _bp in satstar_seed_require_sat_dq_filters(env):
            parts.append('sd')
    if satstar_wing_mult_filters(env):
        # SATSTAR_WING_MULT_FILTERS changes the per-frame catalog
        # flux_fit/flux_err (not the model) of the listed bandpasses (#1036).
        # Same per-frame bandpass rule as 'uf'; the default (empty list) and
        # every unlisted band keep their keys.
        try:
            with fits.open(filename) as fh:
                _bp = _frame_bandpass(fh[0].header)
        except OSError:
            _bp = ''
        if _bp in satstar_wing_mult_filters(env):
            parts.append('wm')
    return '_'.join(parts)


def first_frame_group0(group0, first_frame, region, *, lo, hi,
                       group0_saturated=None, min_px=50, nbins=8,
                       min_bin=20):
    """Group 0 with its flagged pixels replaced by the scaled first frame.

    Under a multi-frame readout (NFRAMES > 1) group 0 is the average of the
    group's frames, and the ramp's ZEROFRAME extension holds the first frame
    alone.  Once the last frame of group 0 nears saturation the average
    flattens: on wd2 F150W nrcb3 (SHALLOW4) group 0 / first frame falls from
    2.66 at 4 x first frame / S = 0-0.2 to 2.44 at 1.0-1.1 and 1.69 at 2-3.
    The jwst saturation step flags those reads, SATURATED or DO_NOT_USE (its
    partial-saturation test for averaged groups), on every pixel at
    4 x first frame / S >= 0.9, and ``ramp_fit`` takes their rate from the
    first frame.  The caller passes both flags as ``group0_saturated``.

    ``k`` is the median group0 / first_frame in ``nbins`` log-spaced bins of
    the first frame, over ``region`` pixels with both positive, group 0 in
    [``lo``, ``hi``) and not flagged.  Bins need ``min_bin`` pixels; the curve
    is interpolated in log first frame and held at its end bins, and with
    fewer than two bins a single median is used (``min_px`` pixels at least).
    The ratio drifts with brightness where group 0 is unflagged too (2.66 at
    fill 0-0.2 to 2.49 at 0.7-0.9 on nrcb3), so a single median would read
    the brightest pixels ~6% high.

    A pixel of ``region`` with a positive first frame is replaced by
    ``k * first_frame`` when its group 0 is flagged or non-finite.  Pixels
    whose first frame is 0 (jwst zeroes the ZEROFRAME where it saturates) or
    negative keep their group 0.

    Returns ``(group0_eff, replaced, k_bright)``, ``k_bright`` being the
    brightest bin's ratio; ``group0`` itself, an empty mask and NaN when
    ``first_frame`` is None, has another shape, or ``k`` cannot be measured.
    """
    shp = np.shape(group0)
    nothing = (group0, np.zeros(shp, dtype=bool), np.nan)
    if first_frame is None or np.shape(first_frame) != shp:
        return nothing
    g0 = np.asarray(group0, dtype=float)
    ff = np.asarray(first_frame, dtype=float)
    ff_ok = np.isfinite(ff) & (ff > 0)
    g0_ok = np.isfinite(g0) & (g0 > 0)
    if group0_saturated is not None and np.shape(group0_saturated) == shp:
        gs0 = np.asarray(group0_saturated, dtype=bool)
    else:
        gs0 = np.zeros(shp, dtype=bool)
    cal = region & ff_ok & g0_ok & ~gs0 & (g0 >= lo) & (g0 < hi)
    if int(cal.sum()) < min_px:
        return nothing
    ratio = g0[cal] / ff[cal]
    lff = np.log(ff[cal])
    edges = np.linspace(*np.percentile(lff, [0.5, 99.5]), nbins + 1)
    ctr, med = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        inb = (lff >= a) & (lff <= b)
        if int(inb.sum()) >= min_bin:
            ctr.append(float(np.median(lff[inb])))
            med.append(float(np.median(ratio[inb])))
    if len(ctr) >= 2:
        k = np.interp(np.log(np.where(ff_ok, ff, 1.0)), ctr, med)
        k_bright = med[-1]
    else:
        k_bright = float(np.median(ratio))
        k = np.full(shp, k_bright)
    if not (np.all(np.isfinite(med)) and np.all(np.asarray(med) > 0)
            and np.isfinite(k_bright) and k_bright > 0):
        return nothing
    replaced = region & ff_ok & (~np.isfinite(g0) | gs0)
    out = np.where(replaced, k * ff, g0)
    _curve = (f"{med[0]:.4g} (first frame ~{np.exp(ctr[0]):.0f}) -> "
              f"{med[-1]:.4g} (~{np.exp(ctr[-1]):.0f}), {len(med)} bins"
              if len(med) >= 2 else f"{k_bright:.4g}")
    print(f"satstar first frame: group0/first frame k = {_curve} from "
          f"{int(cal.sum())} px; {int(replaced.sum())} flagged px read the "
          f"scaled first frame", flush=True)
    return out, replaced, k_bright
_RIM_BADPIX_BITS = (dqflags.pixel['DEAD'] | dqflags.pixel['HOT']
                    | dqflags.pixel['REFERENCE_PIXEL'])

# SATSTAR_ZF_RCURVE_SATCHECK: minimum number of measured SATURATED pixels, and
# the largest factor between the measured R(g0) curve and their cal/group0
# before the curve is rebuilt from them.
_RCURVE_SATCHECK_MIN_PX = 50
_RCURVE_SATCHECK_MAX_RATIO = 2.0


def zeroframe_header_R(header, photmjsr):
    """PHOTMJSR / t(group 0): the crf SCI / group 0 ratio implied by the
    header of a NIRCam exposure, in MJy/sr per DN.

    ``header`` is the primary header (INSTRUME, NFRAMES, TFRAME);
    ``photmjsr`` comes from the SCI header.  Group 0 averages frames
    1..NFRAMES, read at TFRAME, 2 TFRAME, ... after the reset, so
    t(group 0) = TFRAME x (NFRAMES + 1) / 2, and a pixel with rate r [DN/s]
    reads r x t(group 0) in group 0 and r x PHOTMJSR in the crf.  The measured
    R(g0) curve of 46 healthy NIRCam frames (brick, sgrb2, gc-treasury, w51,
    wd2; 2026-10) sat at 0.88-1.04 times this value.  Returns None for other
    instruments, or when a keyword is missing or not positive.
    """
    if header is None:
        return None
    if str(header.get('INSTRUME', '')).upper() != 'NIRCAM':
        return None
    try:
        nframes = int(header['NFRAMES'])
        tframe = float(header['TFRAME'])
        photmjsr = float(photmjsr)
    except (KeyError, TypeError, ValueError):
        return None
    t0 = tframe * (nframes + 1) / 2.
    if not (nframes >= 1 and t0 > 0 and np.isfinite(photmjsr)
            and photmjsr > 0):
        return None
    return photmjsr / t0


def _rcurve_bins(g, r, lo, hi, min_per_bin=20):
    """Binned medians of ``r`` in 8 log-spaced bins of ``g`` from ``lo`` to
    ``hi``; bins with fewer than ``min_per_bin`` values are skipped.  Returns
    ``(centres, medians)`` as lists."""
    edges = np.geomspace(lo, max(hi, lo * 1.01), 9)
    ctr, med = [], []
    for k in range(len(edges) - 1):
        inb = (g >= edges[k]) & (g < edges[k + 1])
        if int(inb.sum()) >= min_per_bin:
            ctr.append(np.sqrt(edges[k] * edges[k + 1]))
            med.append(float(np.nanmedian(r[inb])))
    return ctr, med


# SATSTAR_SEED_CORE_DQ: a NaN-variance pixel carrying any of these bits was
# flagged by outlier detection or by the bad-pixel mask, which says nothing
# about where a star saturated (#1098).
_SEED_CORE_EXCLUDE_BITS = 0
for _bit in ('OUTLIER', 'DEAD', 'HOT', 'WARM', 'LOW_QE', 'RC', 'TELEGRAPH',
             'NO_LIN_CORR', 'NO_SAT_CHECK', 'NO_GAIN_VALUE', 'NO_FLAT_FIELD',
             'UNRELIABLE_BIAS', 'OTHER_BAD_PIXEL', 'REFERENCE_PIXEL'):
    _SEED_CORE_EXCLUDE_BITS |= dqflags.pixel[_bit]
del _bit
# the smallest filtered fragment that still counts as a saturated core; the
# refinement itself recentres only when a component holds at least 3 such px
_SEED_CORE_MIN_PX = 3


def seed_saturation_core(unrecoverable, dq, env=None):
    """The NaN-variance pixels the seed refinement may centre on.

    ``_refine_coms_by_data`` re-centres a seed on the largest sub-cluster of
    its component's NaN-``VAR_POISSON`` pixels, taken as the star's genuinely
    saturated core.  Outlier detection and the bad-pixel mask also leave NaN
    variance.  On the 11 wd2 dolphot benchmark frames (#1098) 6244 of 12381
    NaN-variance SATURATED pixels carry only DO_NOT_USE | SATURATED; the rest
    carry HOT, NO_LIN_CORR, NO_FLAT_FIELD, DEAD, OUTLIER and similar bits.  An
    OUTLIER pair on the edge of a weakly saturated F187N star (whose own core
    has finite variance) moved its seed 2.4 px, and a WARM / HOT / TELEGRAPH
    clump moved an F250M seed 3.6 px; with ``NIRCAM_SATSTAR_TIGHT_BOUND`` the
    F250M fit ended on the 1.5 FWHM position bound, 0.95 mag faint.

    With ``SATSTAR_SEED_CORE_DQ`` on (default) and a DQ array, pixels with any
    ``_SEED_CORE_EXCLUDE_BITS`` bit are left out, and so are the fragments
    of fewer than ``_SEED_CORE_MIN_PX`` pixels that remain; otherwise
    ``unrecoverable`` is returned unchanged.  The flag image keeps the
    unfiltered mask.

    The fragment cut matters when a bad-pixel clump sits on the star's own
    peak.  On gc-treasury F480M (jw10678040001_02101_00002 nrcalong) a 5-px
    HOT / WARM clump covers the brightest pixels of a 70-px component; leaving
    it out left a 2-px DO_NOT_USE | SATURATED pair on the component's edge,
    which won the refinement and put the seed 4 px off (fit on the bound,
    flags 17).  Without the pair the seed falls back to the eroded core.
    """
    if dq is None or not satstar_fit_switches(env)['seed_core_dq']:
        return unrecoverable
    core = unrecoverable & ((np.asarray(dq).astype(np.int64)
                             & _SEED_CORE_EXCLUDE_BITS) == 0)
    lab, n = ndimage.label(core)
    if n == 0:
        return core
    size = np.bincount(lab.ravel(), minlength=n + 1)
    keep = size >= _SEED_CORE_MIN_PX
    keep[0] = False
    return keep[lab]


def zeroframe_rim_error(data, err, rim, *, floor=True):
    """1-sigma fit error with the ZEROFRAME-rewritten rim filled in.

    The crf ERR is NaN at SATURATED pixels with no good group (DO_NOT_USE),
    which the rewrite covers; SATURATED pixels with a good group keep a finite
    ERR and are left alone below.  A rewritten rim pixel gets 5% of
    its value (the per-pixel scatter of the R calibration).  With ``floor``
    that error is at least the median finite, positive ERR of the frame: a
    value read from a single group cannot be measured better than a typical
    ramp-fit pixel, and 5% of a near-zero rewrite would otherwise outweigh
    the rest of the fit box.  Pixels outside ``rim`` and rim pixels with a
    finite ERR keep their ERR.  Returns a new array.
    """
    err = np.array(err, dtype=float, copy=True)
    fix = np.asarray(rim, dtype=bool) & ~np.isfinite(err)
    if not fix.any():
        return err
    val = np.abs(np.asarray(data, dtype=float)[fix]) * 0.05
    if floor:
        ok = np.isfinite(err) & (err > 0)
        if ok.any():
            val = np.maximum(val, float(np.median(err[ok])))
    err[fix] = val
    return err


def zeroframe_recover_saturated(data, dq, group0, *, R_g0_min=2000.0,
                                g0_sat_frac=0.9, sat_dilate=3, infl_tol=0.10,
                                R=None, group0_saturated=None,
                                first_frame=None, R_header=None,
                                cal_offset=None, flat=None):
    """Recover the saturated-star RIM from the ramp first read (group-0).

    A bright star's DQ-SATURATED region reads wrong in the calibrated frame: the
    deep core is clipped LOW, but the rim is INFLATED above the true flux because
    charge migrates/blooms outward from the saturating core during the
    integration (a near-saturation well-overflow effect; the classical
    brighter-fatter effect and IPC are separate mechanisms).  Measured on sickle
    F210M (NIRCam): at the rim the saturated-frame cal sits ~15% ABOVE the ramp
    first read (recovered/cal ~ 0.85).  Subtracting a fixed PSF model from that
    inflated rim leaves a positive ring (the "+7587 dot" the user sees on the
    most-saturated stars).

    The ramp GROUP-0 (single first read, before charge migration) samples the
    TRUE stellar profile wherever group-0 is itself unsaturated.  Per frame:

        R = median(cal / group0)  over BRIGHT unsaturated pixels (group0>R_g0_min)

    is ~constant (calibration-free: cal[MJy/sr] = rate*photom/flat and
    group0[DN] ~ rate*tframe, so R ~ photom/(flat*tframe); measured 5% scatter
    for group0>2000).  The per-pixel 1/flat factor is in the crf and not in
    group 0; ``flat`` (``SATSTAR_ZF_FLAT``) puts it into the rewrite.  Then at saturated pixels whose group-0 is UNSATURATED (the
    rim), replace the inflated cal with R*group0 (de-inflated truth) so the
    PSF-subtracted residual collapses to ~0.  Where group-0 ALSO saturates (the
    deep core), it cannot be recovered -> returned in ``deep_core_mask``.

    Charge migration spreads a pixel or two BEYOND the hard DQ-SATURATED flag, so
    the search region is the SATURATED mask dilated by ``sat_dilate``; within the
    (non-DQ-flagged) dilation buffer a pixel is only rewritten if it is actually
    inflated (cal > R*group0*(1+infl_tol)), leaving clean pixels untouched.

    The R(g0) curve is truncated at the first bin-to-bin step, up or down,
    larger than ``SATSTAR_ZF_RCURVE_MAXSTEP`` (``SATSTAR_ZF_RCURVE_GUARD``,
    default ON).
    Every measured curve is logged (faint-bin R, bright-end R, R used), with a
    WARNING when the R used at the bright end is below half the faint-bin R.
    ``SATSTAR_ZF_KEEP_FINITE`` (default: ``NIRCAM_SATSTAR_RECOVERED_CAP``)
    leaves SATURATED pixels that have a valid ramp-fit rate alone.
    ``SATSTAR_ZF_RIM_BADPIX`` (default ON) leaves DEAD, HOT and
    REFERENCE_PIXEL pixels out of the rim.
    ``SATSTAR_ZF_RCURVE_SATCHECK`` (default ON) rebuilds a measured curve that
    disagrees by more than a factor 2 with the SATURATED pixels the ramp fit
    measured, and, when too few such pixels exist, replaces a curve that
    disagrees by more than a factor 2 with ``R_header``.
    ``SATSTAR_ZF_R_HEADER`` (default: ``NIRCAM_SATSTAR_RECOVERED_CAP``)
    rewrites the rim with ``R_header`` wherever an R was measured; the
    measured curve is then only logged.  See ``satstar_fit_switches``.

    Parameters
    ----------
    data : 2-D float array
        Calibrated frame SCI (MJy/sr), full detector grid.
    dq : 2-D int array or None
        DQ plane (same grid).  SATURATED bit selects the region.
    group0 : 2-D float array or None
        Ramp first read (DN), same detector grid as ``data``.
    R_g0_min : float
        Minimum group-0 (DN) for a pixel to enter the R estimate (bright regime
        where R is stable).
    g0_sat_frac : float
        Fraction of the group-0 pile-up ceiling (99.9th pct) above which group-0
        is itself treated as saturated (deep core, unrecoverable).
    sat_dilate : int
        Dilation (px) of the DQ-SATURATED mask to catch the charge-migration rim.
    infl_tol : float
        In the dilation buffer (the ring outside the DQ-SATURATED mask), only
        rewrite pixels inflated by more than this fraction above R*group0.
    R : float or None
        Precomputed ratio; if None it is measured from ``data``/``group0``.
    group0_saturated : 2-D bool array or None
        Pixels whose first read is itself saturated according to the ramp
        GROUPDQ (``_find_group0_saturation_for``).  They join the deep core
        whatever their value.  The ceiling alone misses many of them under a
        multi-frame readout: group 0 then averages several frames and its
        pile-up level varies by pixel, and on wd2 F150W nrcb3 (SHALLOW4) 3699
        of the 6488 flagged pixels sat below the 48142 DN ceiling and were
        rewritten as R x (clipped value), about half the true rate (#1065).
        The ceiling is still estimated from all positive group-0 values at
        SATURATED pixels, flagged ones included, so it keeps the plateau.
    first_frame : 2-D float array or None
        The ramp ZEROFRAME extension (integration 0) of a multi-frame readout
        (``_find_first_frame_for``), or None.  Where ``group0_saturated``
        is set (the caller then passes SATURATED | DO_NOT_USE) and the first
        frame is positive, the anchor reads the scaled first frame instead of
        group 0 (``first_frame_group0``); those pixels then follow the rim
        path.  The ceiling is still estimated from the raw group 0.
    R_header : float or None
        PHOTMJSR / t(group 0) from the frame header (``zeroframe_header_R``),
        or None.  The rim R under ``SATSTAR_ZF_R_HEADER``; otherwise used by
        the R-curve check only when fewer than ``_RCURVE_SATCHECK_MIN_PX``
        measured SATURATED pixels are available.
    cal_offset : 2-D float array or None
        The level removed from ``data`` after calibration, cal - crf in
        MJy/sr (``zeroframe_cal_offset``), or None.  R_header x group 0 is a
        cal-scale value, so wherever the rim R comes from ``R_header`` the
        rewrite is R_header x group 0 - ``cal_offset``.  A measured curve
        already carries the offset and ignores it.
    flat : 2-D float array or None
        The pixel flat the calibration divided the crf by
        (``zeroframe_pixel_flat``), or None.  With it, the R(g0) curve and the
        R-curve check are measured on ``data`` x flat / group 0, so R,
        ``R_header`` and an explicit ``R`` are all flat-free, and the
        rewrite is R x group 0 / flat (minus ``cal_offset`` for a header
        rate).

    Returns
    -------
    recovered : 2-D float array
        Copy of ``data`` with rim pixels replaced by R*group0.
    rim_mask : 2-D bool array
        Pixels that were rewritten (recovered).
    deep_core_mask : 2-D bool array
        Saturated pixels whose group-0 is also saturated (unrecoverable).
    R : float
        The ratio used (NaN if it could not be estimated -> no-op).
    """
    shp = np.shape(data)
    if group0 is None or np.shape(group0) != shp:
        return data, np.zeros(shp, dtype=bool), np.zeros(shp, dtype=bool), np.nan
    sat = ((dq & dqflags.pixel['SATURATED']) != 0) if dq is not None \
        else np.zeros(shp, dtype=bool)
    if not sat.any():
        return data, np.zeros(shp, dtype=bool), np.zeros(shp, dtype=bool), np.nan
    sat_buf = binary_dilation(sat, iterations=int(sat_dilate)) if sat_dilate else sat
    g0_finite = np.isfinite(group0)
    # group-0 SATURATION CEILING: percentile-of-the-whole-frame breaks on a
    # mostly-dark frame (brick F182M: global p99.9 = 2.6k while the true
    # first-read pile-up plateau sits at ~48k -> everything bright was called
    # "deep core").  The pile-up plateau IS visible at the DQ-SATURATED
    # pixels whose group-0 went to the rail, so estimate the ceiling there;
    # fall back to the global percentile when no positive saturated pixels
    # exist.  Some products also ZERO group-0 at flagged pixels (ramp
    # ZEROFRAME ext) -- a non-positive group-0 is INVALID, never "clean".
    _g0sat = group0[sat & g0_finite & (group0 > 0)] if sat.any() else np.array([])
    if _g0sat.size >= 10:
        ceiling = g0_sat_frac * np.nanpercentile(_g0sat, 99.0)
    elif g0_finite.any():
        ceiling = g0_sat_frac * np.nanpercentile(group0[g0_finite], 99.9)
    else:
        ceiling = np.inf
    g0_clean = g0_finite & (group0 > 0) & (group0 < ceiling)
    if group0_saturated is not None and np.shape(group0_saturated) == shp:
        g0_clean = g0_clean & ~np.asarray(group0_saturated, dtype=bool)
    # Multi-frame readouts: a group 0 whose later frames clipped reads low
    # (SATSTAR_ZF_FIRST_FRAME; first_frame_group0).  The replaced pixels are
    # valid whatever their raw value; the R(g0) calibration below still reads
    # the raw group 0 of unsaturated pixels.
    g0_eff, _ff_rep, _ = first_frame_group0(
        group0, first_frame, sat_buf, lo=R_g0_min, hi=ceiling,
        group0_saturated=group0_saturated)
    _g0_clean_raw = g0_clean
    g0_clean = g0_clean | _ff_rep
    _sw = satstar_fit_switches()
    # SATSTAR_ZF_KEEP_FINITE (default = the recovered-core cap): a SATURATED
    # pixel with a finite, nonzero SCI and no DO_NOT_USE was measured from its
    # pre-saturation groups (the crf SATURATED bit is any-group), so it is
    # data, not a clipped value.  Keep it: neither rewritten with R*group0
    # nor masked.
    # SAT&DO_NOT_USE pixels (SCI zeroed upstream) are still recovered.
    if _sw['keep_finite'] and dq is not None:
        _keep = (sat & np.isfinite(data) & (data != 0)
                 & ((dq & dqflags.pixel['DO_NOT_USE']) == 0))
    else:
        _keep = None
    # Pixel flat (SATSTAR_ZF_FLAT): the crf is rate x PHOTMJSR / flat and
    # group 0 is raw DN, so cal / group 0 carries each pixel's 1 / flat and
    # R x group 0 does not.  On wd2 the rim pixels' flat spans 0.97-1.02
    # (16-84%), and the satstars on nrcb3 sit at a median 0.988 against
    # 1.005 on nrcb1.
    _flat = None
    if flat is not None:
        _flat = np.asarray(flat, dtype=float)
        if _flat.shape != tuple(shp):
            print(f"WARNING [zeroframe flat] pixel flat has shape "
                  f"{_flat.shape}, the frame {tuple(shp)}; not applied",
                  flush=True)
            _flat = None
    _Rcurve = None
    _from_header = False
    _measured = R is None or not np.isfinite(R)
    if _measured:
        # cal/group0 DRIFTS ~25% from faint to bright pixels even after the
        # linearity step (0.229 at group0~2k -> 0.167 at ~20k on brick F182M
        # nrca1; residual single-read nonlinearity / charge migration).  A
        # scalar R therefore mis-scales the recovered rim by up to 25%
        # depending on each pixel's brightness -- a 0.1-0.3 mag flux-scale
        # systematic on zeroframe-anchored satstar fits.  Calibrate R AS A
        # FUNCTION OF group0 from this frame's bright unsaturated pixels
        # (binned medians in log g0, interpolated per rim pixel).
        good = ((~sat) & np.isfinite(data) & g0_finite & (data > 0)
                & (group0 > R_g0_min) & (group0 < ceiling))
        _guard_on = _sw['rcurve_guard']
        R = np.nan
        if int(good.sum()) >= 50:
            _g = group0[good]
            _r = data[good] / _g
            if _flat is not None:
                _r = _r * _flat[good]
            _ctr, _med = _rcurve_bins(_g, _r, R_g0_min, ceiling)
            _raw_ctr, _raw_med = list(_ctr), list(_med)
            # R-curve guard (SATSTAR_ZF_RCURVE_GUARD, default ON; issue #972):
            # above the brightest genuinely unsaturated pixel the "good" set
            # holds only offset/hot/jump pixels (large group-0 pedestal, tiny
            # cal), so cal/group0 collapses by ~100x.  gc-treasury F480M
            # (BRIGHT2, NGROUPS=4): star pixels stop at g0 ~11-13.5k DN, the
            # top three bins hold 36-58 JUMP/hot pixels at R ~0.0005 against
            # R ~0.08 below, and every weakly saturated core was rewritten to
            # ~3% of its rate.  The real drift is gradual (~25% over the whole
            # range), so truncate the curve at the first bin that departs from
            # the previous one by more than SATSTAR_ZF_RCURVE_MAXSTEP in
            # either direction (np.interp then extrapolates flat from the last
            # trustworthy bin).  Upward too: on the o111 F480M (6 frames) and
            # F212N nrcb2/nrcb3 (7 frames) curves the largest bin-to-bin rise
            # in the kept, star-pixel part is 1.008x (the largest drop is
            # 1.18x, F480M bin 3->4); rises above 1.3x occur only between
            # junk bins (up to 1.54x), and a hot bin would otherwise set a
            # bright-end R several times too high.
            if len(_ctr) >= 2 and _guard_on:
                _maxstep = _sw['rcurve_maxstep']
                _kept = 1
                for _k in range(1, len(_med)):
                    _a, _b = _med[_k - 1], _med[_k]
                    if not (_a > 0 and _b > 0
                            and max(_a / _b, _b / _a) <= _maxstep):
                        break
                    _kept += 1
                if _kept < len(_med):
                    print(f"[zeroframe R-curve guard] truncated R(g0) curve at "
                          f"bin {_kept}/{len(_med)} (g0<{_ctr[_kept-1]:.0f} DN): "
                          f"R {_med[_kept-1]:.4g} -> next {_med[_kept]:.4g} "
                          f"rejected", flush=True)
                _ctr, _med = _ctr[:_kept], _med[:_kept]
            if len(_ctr) >= 2:
                _Rcurve = (np.array(_ctr), np.array(_med))
                R = float(_med[-1])   # bright-end value, for logging/back-compat
            elif len(_ctr) == 1 and _guard_on:
                # One surviving bin: use it.  The median of every calibration
                # pixel would re-admit the junk bins the guard just rejected.
                R = float(_med[0])
            else:
                R = float(np.nanmedian(_r))
            # Per-frame R(g0) diagnostic (all settings; logging only).  A
            # healthy curve drifts ~25% from faint to bright; a bright end
            # below half the faint end means the top bins are not star pixels
            # and the anchor would rewrite saturated cores to a few % of the
            # true rate (F480M: R 0.0005 vs ~0.08).
            if _raw_med:
                _rf, _rb = _raw_med[0], _raw_med[-1]
                _ratio = _rb / _rf if _rf > 0 else np.nan
                _used_ratio = (R / _rf) if (_rf > 0 and np.isfinite(R)) else np.nan
                print(f"[zeroframe R-curve] {len(_raw_med)} bin(s) from "
                      f"{int(good.sum())} px: R_faint={_rf:.4g} "
                      f"(g0~{_raw_ctr[0]:.0f}) R_bright={_rb:.4g} "
                      f"(g0~{_raw_ctr[-1]:.0f}) R_bright/R_faint={_ratio:.3g}; "
                      f"R used at bright end={R:.4g} "
                      f"(used/R_faint={_used_ratio:.3g}, guard="
                      f"{'on' if _guard_on else 'off'})", flush=True)
                if np.isfinite(_used_ratio) and _used_ratio < 0.5:
                    _hint = ("even with the step guard on" if _guard_on else
                             "SATSTAR_ZF_RCURVE_GUARD is off; the default "
                             "guard truncates it")
                    print(f"WARNING [zeroframe R-curve] bright-end R used for "
                          f"the rim rewrite is {_used_ratio:.3g}x the faint-bin "
                          f"R (< 0.5): the R(g0) curve looks collapsed; "
                          f"saturated cores will be rewritten far below their "
                          f"true rate ({_hint})", flush=True)
    # R-curve check against the measured SATURATED pixels
    # (SATSTAR_ZF_RCURVE_SATCHECK, default ON).  The step guard above cannot
    # help when every calibration bin is junk.  On a sparse frame no star pixel
    # stays unsaturated above R_g0_min, so the "good" set holds only hot and
    # offset pixels from the first bin on: wd2 F187N nrca4 (SHALLOW4, 2026-10)
    # measured R = 0.0165 where cal/group0 of the star pixels is 1.44-1.51
    # (PHOTMJSR / t(group 0) = 1.46), and every rewritten core read ~1% of its
    # rate.  A SATURATED pixel with a finite, positive rate, no DO_NOT_USE and
    # a clean group 0 was measured by the ramp fit from its pre-saturation
    # groups, so its cal/group0 is the R of the star pixels at the group 0 of
    # the pixels being rewritten.  When the curve read at their median group 0
    # differs from their median cal/group0 by more than
    # _RCURVE_SATCHECK_MAX_RATIO, the curve is rebuilt from those pixels.
    _satchecked = False
    if _measured and np.isfinite(R) and _sw['rcurve_satcheck'] and dq is not None:
        _dqi = np.asarray(dq).astype(np.int64)
        _satcal = (sat & _g0_clean_raw & (group0 > R_g0_min)
                   & np.isfinite(data) & (data > 0)
                   & ((_dqi & (dqflags.pixel['DO_NOT_USE']
                               | _RIM_BADPIX_BITS)) == 0))
        _nsat = int(_satcal.sum())
        _satchecked = _nsat >= _RCURVE_SATCHECK_MIN_PX
        if _satchecked:
            _gs = group0[_satcal]
            _rs = data[_satcal] / _gs
            if _flat is not None:
                _rs = _rs * _flat[_satcal]
            _r_sat = float(np.median(_rs))
            _g_sat = float(np.median(_gs))
            if _Rcurve is not None:
                _r_cur = float(np.interp(np.log(_g_sat), np.log(_Rcurve[0]),
                                         _Rcurve[1]))
            else:
                _r_cur = float(R)
            _fac = _r_cur / _r_sat if _r_sat > 0 else np.nan
            if (np.isfinite(_fac) and _fac > 0
                    and max(_fac, 1.0 / _fac) > _RCURVE_SATCHECK_MAX_RATIO):
                _sc, _sm = _rcurve_bins(_gs, _rs, R_g0_min, ceiling)
                if len(_sc) >= 2:
                    _Rcurve = (np.array(_sc), np.array(_sm))
                    R = float(_sm[-1])
                else:
                    _Rcurve = None
                    R = _r_sat
                print(f"[zeroframe R-curve check] R(g0) at g0~{_g_sat:.0f} DN "
                      f"is {_fac:.3g}x the cal/group0 of {_nsat} SATURATED "
                      f"pixels with a ramp-fit rate ({_r_sat:.4g}); curve "
                      f"rebuilt from those pixels ({len(_sc)} bin(s), R used "
                      f"at bright end={R:.4g})", flush=True)
    # Header fallback of the check: on a frame with fewer than
    # _RCURVE_SATCHECK_MIN_PX measured SATURATED pixels the check above cannot
    # run (w51 F187N nrca1, 2026-10: 13 such pixels; most of its 2336
    # SATURATED pixels are DO_NOT_USE or read ~0 DN in group 0), and the
    # junk curve stayed at R = 0.0026 against PHOTMJSR / t(group 0) = 2.66.
    # The header value then serves as the reference, with the same factor.
    if (_measured and np.isfinite(R) and _sw['rcurve_satcheck']
            and not _satchecked and R_header is not None
            and np.isfinite(R_header) and R_header > 0):
        _fac = R / R_header
        if _fac > 0 and max(_fac, 1.0 / _fac) > _RCURVE_SATCHECK_MAX_RATIO:
            print(f"[zeroframe R-curve check] bright-end R {R:.4g} is "
                  f"{_fac:.3g}x the header PHOTMJSR / t(group 0) "
                  f"{R_header:.4g}, with fewer than {_RCURVE_SATCHECK_MIN_PX} "
                  f"SATURATED pixels with a ramp-fit rate to check against; "
                  f"the header value is used", flush=True)
            _Rcurve = None
            R = float(R_header)
            _from_header = True
    # Header anchor (SATSTAR_ZF_R_HEADER, default: the recovered-core cap):
    # the rim is rewritten with R_header = PHOTMJSR / t(group 0), the rate
    # group 0 itself implies, and the measured curve is only logged.  Above
    # R_g0_min the unsaturated pixels of a crowded frame are mostly the wings
    # of saturated stars, which carry charge that migrated out of the core
    # over the ramp, so the curve reads high where saturated stars are dense.
    # wd2 F150W nrcb3 (2026-10): cal/group0 at g0 2000-3000 DN falls from
    # 0.0955 at 1-2 px from SATURATED to 0.0873 beyond 25 px, and the curve
    # sat 7.5% above R_header (nrcb1: 1.5%); the far-field pixels sit within
    # 1-2% of R_header on every SW detector.  The rim and the recovered-core
    # cap inherited the excess, and the nrcb3 satstars read 0.06 mag brighter
    # than the nrcb1 ones.  On LW nrcblong the curve already equals R_header
    # (0.99-1.00) while far-field star peaks read 5-9% below it above
    # 2000 DN, so a curve measured away from saturation is not a substitute.
    # A frame on which no R could be measured is left alone, as before.
    if (_measured and np.isfinite(R) and _sw['r_header']
            and R_header is not None and np.isfinite(R_header)
            and R_header > 0):
        print(f"[zeroframe R header] rim rewritten with R_header="
              f"{R_header:.4g} (PHOTMJSR / t(group 0)); measured bright-end "
              f"R={R:.4g} is {R / R_header:.3g}x that", flush=True)
        _Rcurve = None
        R = float(R_header)
        _from_header = True
    # Cal - crf level: R_header x group 0 is a cal-scale value, and a
    # destreak run after calibration moves the crf off that scale.  The
    # legacy destreak (no DESTRKMD) removed each row's 10th percentile per
    # amplifier and restored nothing: on w51 LW (2026-10) the median
    # cal - crf is 7-17 MJy/sr, up to 0.75 R_header x group 0 at rim pixels
    # of 300-1000 DN.  Against the SATURATED pixels the anchor keeps
    # (KEEP_FINITE; their crf plus the level, same group-0 bin), the header
    # rim read 27-34% high below 2000 DN and 2-4% off once the level is
    # subtracted; the measured curve read 16-23% high below 2000 DN and
    # 5-8% low above.  On brick F356W nrcblong (+12 MJy/sr) the buffer
    # selection keeps 2501 of the curve's 3110 pixels (header alone: 261).
    # cal - crf is 0 on the wd2 align products, which are unchanged.
    _offset = None
    if _from_header and cal_offset is not None:
        _offset = np.asarray(cal_offset, dtype=float)
        if _offset.shape != tuple(shp):
            print(f"WARNING [zeroframe R header] cal - crf level has shape "
                  f"{_offset.shape}, the frame {tuple(shp)}; not applied",
                  flush=True)
            _offset = None
        else:
            _p16, _p50, _p84 = np.percentile(_offset, [16, 50, 84])
            print(f"[zeroframe R header] rim = R_header x group 0 minus the "
                  f"cal - crf level, median {_p50:.3g} MJy/sr "
                  f"(16-84%: {_p16:.3g} to {_p84:.3g})", flush=True)
    recovered = np.array(data, dtype=float, copy=True)
    rim_mask = np.zeros(shp, dtype=bool)
    if np.isfinite(R):
        if _Rcurve is not None:
            recov_val = np.interp(np.log(np.clip(g0_eff, 1, None)),
                                  np.log(_Rcurve[0]), _Rcurve[1]) * g0_eff
        else:
            recov_val = R * g0_eff
        if _flat is not None:
            recov_val = recov_val / _flat
        if _offset is not None:
            recov_val = recov_val - _offset
        # always rewrite genuinely-saturated rim pixels (group-0 clean); in the
        # (non-DQ-flagged) dilation buffer rewrite only BRIGHT (group0>R_g0_min,
        # so R*group0 is reliable) and INFLATED (charge-migration) pixels, leaving
        # faint neighbours untouched.
        rim_mask = (sat & g0_clean) | (
            sat_buf & ~sat & g0_clean & np.isfinite(data)
            & (g0_eff > R_g0_min)
            & (data > recov_val * (1.0 + infl_tol)))
        if _keep is not None:
            rim_mask = rim_mask & ~_keep
        # SATSTAR_ZF_RIM_BADPIX (default ON, #1071): dead/hot clumps carry
        # the SATURATED bit with a group-0 of ~0.001-1.2 DN, which is "clean"
        # (positive, below the ceiling), so they were rewritten to R*group0 ~
        # 1e-4-0.1 MJy/sr with a 5% error, 400-5e8x the weight of a normal
        # pixel.  Next to a +2-3 MJy/sr local background that drove four
        # 16-18 mag wd2 F150W nrcb1 stars to negative flux.  Their crf SCI and
        # ERR are NaN, so left alone they carry zero weight.  Reference pixels
        # hold no sky either.
        if _sw['rim_badpix'] and dq is not None:
            rim_mask = rim_mask & ((np.asarray(dq).astype(np.int64)
                                    & _RIM_BADPIX_BITS) == 0)
        recovered[rim_mask] = recov_val[rim_mask]
        if _flat is not None and rim_mask.any():
            _f16, _f50, _f84 = np.percentile(_flat[rim_mask], [16, 50, 84])
            print(f"[zeroframe flat] rim divided by the pixel flat, median "
                  f"{_f50:.4g} over {int(rim_mask.sum())} px (16-84%: "
                  f"{_f16:.4g} to {_f84:.4g})", flush=True)
    deep_core_mask = sat_buf & ~g0_clean
    if _keep is not None:
        deep_core_mask = deep_core_mask & ~_keep
    return recovered, rim_mask, deep_core_mask, R


#: Modes of the ZEROFRAME fit anchor, recorded by ``SATZFMOD``.
ZF_MODE_RIM = 'rim'               # rim rewritten from group 0, deep core masked
ZF_MODE_KEEPFINITE = 'keepfinite'  # nothing to rewrite, deep core masked
ZF_MODE_BLOB = 'blob'             # whole any-group SATURATED blob masked


def zeroframe_default_provenance():
    """Provenance of a frame fitted without the ZEROFRAME anchor (#681)."""
    return {'mode': ZF_MODE_BLOB, 'n_rim': 0, 'n_deep': 0, 'R': float('nan')}


def satstar_buffer_area(sat_area, sources, label, comp_slice, fit_mask, on):
    """Area that sets a NIRCam source's adaptive mask buffer
    (``compute_adaptive_mask_buffer``).

    The buffer scales with the square root of the source's saturated area,
    ``sat_area``: the component of the finder's whole saturated mask.  When
    the fit masks only part of that component (``fit_mask``: the ZEROFRAME
    deep core; None when the fit masks the whole component), the other
    pixels kept a measured rate (the rewritten rim, and under
    ``SATSTAR_ZF_KEEP_FINITE`` the SATURATED pixels with a finite rate), yet
    a large component still dilates the small masked core by the full buffer
    (up to 6 px).  With ``on`` (``SATSTAR_MASK_BUFFER_FROM_FIT_MASK``) and a
    ``fit_mask``, the area is the source's pixels in ``fit_mask`` within its
    component slice ``comp_slice``; otherwise ``sat_area``.
    """
    if not on or fit_mask is None or sat_area is None:
        return sat_area
    if comp_slice is None or comp_slice[0] is None:
        return sat_area
    return int(np.count_nonzero(np.asarray(fit_mask)[comp_slice]
                                & (sources[comp_slice] == label)))


def zeroframe_fit_anchor(data, dq, zeroframe, group0_saturated=None,
                         first_frame=None, R_header=None, cal_offset=None,
                         flat=None, provenance=None):
    """Apply the ZEROFRAME fit anchor for ``get_saturated_stars``.

    Returns ``(data, zf_deep_core, rim, rewrite_delta)``:

    * ``data``: the frame with the rim rewritten (the input when nothing was);
    * ``zf_deep_core``: the fit mask to use in place of the any-group SATURATED
      blob, or ``None`` to keep the blob (no usable R, nothing recovered);
    * ``rim``: the rewritten pixels;
    * ``rewrite_delta``: rewrite minus crf at the rim (0 elsewhere) when
      ``SATSTAR_OBS_PK_FROM_CRF`` is on, else ``None``.  It lets the
      observed-peak second chance read the UNREWRITTEN crf values while keeping
      ``data_working``'s neighbour-model subtraction.

    ``provenance`` (optional dict) is filled in place with which treatment the
    frame got (#681), for the ``SATZF*`` stamps: ``mode`` (``rim``,
    ``keepfinite`` or ``blob``), ``n_rim`` (pixels rewritten), ``n_deep``
    (pixels left masked as deep core; 0 for ``blob``, whose mask is the whole
    SATURATED blob) and ``R`` (NaN when unusable).  The group-0 scale is not
    among the return values, so this is the only way to read it.

    Under ``SATSTAR_ZF_KEEP_FINITE`` the rim can be empty with a usable R:
    every SATURATED pixel below the group-0 ceiling kept its ramp-fit rate.
    The deep-core mask is still the right fit mask then; falling back to the
    blob would mask exactly the pixels KEEP_FINITE keeps (a 45-px blob fully
    masked instead of its 9 deep-core pixels in the test scene).

    ``group0_saturated`` (GROUPDQ first-read saturation, or None),
    ``first_frame`` (the ramp ZEROFRAME extension of a multi-frame readout, or
    None), ``R_header`` (``zeroframe_header_R``, or None), ``cal_offset``
    (``zeroframe_cal_offset``, or None) and ``flat`` (``zeroframe_pixel_flat``,
    or None) are passed on to ``zeroframe_recover_saturated``.
    """
    rec, rim, deep, R = zeroframe_recover_saturated(
        data, dq, zeroframe, group0_saturated=group0_saturated,
        first_frame=first_frame, R_header=R_header, cal_offset=cal_offset,
        flat=flat)
    prov = provenance if provenance is not None else {}
    prov.update(zeroframe_default_provenance())
    prov['R'] = float(R)
    if not np.isfinite(R):
        return data, None, rim, None
    sw = satstar_fit_switches()
    if rim.any():
        print(f"satstar ZEROFRAME fit-anchor: recovered {int(rim.sum())} "
              f"rim/core pixels from group-0 (R={R:.4g}); "
              f"{int(deep.sum())} deep-core pixels remain masked",
              flush=True)
        delta = None
        if sw['obs_pk_from_crf']:
            delta = np.where(rim, np.asarray(rec, dtype=float)
                             - np.asarray(data, dtype=float), 0.0)
        prov.update(mode=ZF_MODE_RIM, n_rim=int(rim.sum()),
                    n_deep=int(deep.sum()))
        return rec, deep, rim, delta
    if sw['keep_finite']:
        print(f"satstar ZEROFRAME fit-anchor: no rim pixel to rewrite "
              f"(SATSTAR_ZF_KEEP_FINITE kept them, R={R:.4g}); masking the "
              f"{int(deep.sum())} deep-core pixels only", flush=True)
        prov.update(mode=ZF_MODE_KEEPFINITE, n_deep=int(deep.sum()))
        return data, deep, rim, None
    return data, None, rim, None


def zeroframe_reconcile_provenance(prov, zf_deep_core, rim):
    """Make ``prov`` agree with the fit mask actually used (#681), in place.

    The fit mask is ``zf_deep_core`` when it is not None and the whole SATURATED
    blob otherwise, so that is the single source of truth for ``zf_fit`` and
    ``SATZFFIT``.  ``zeroframe_fit_anchor`` fills ``prov`` from the same
    branches, but it is a second channel: an anchor that returns a deep core and
    leaves ``prov`` at its blob default would otherwise stamp "blob" on stars
    fitted on the deep core.  Where the two disagree the mask wins; ``n_rim`` and
    ``n_deep`` are then counted from the arrays.
    """
    if zf_deep_core is None:
        if prov['mode'] != ZF_MODE_BLOB:
            prov.update(zeroframe_default_provenance(), R=prov['R'])
        return prov
    if prov['mode'] == ZF_MODE_BLOB:
        n_rim = 0 if rim is None else int(np.asarray(rim).sum())
        prov.update(mode=ZF_MODE_RIM if n_rim else ZF_MODE_KEEPFINITE,
                    n_rim=n_rim, n_deep=int(np.asarray(zf_deep_core).sum()))
    return prov


def stamp_zeroframe_provenance(target, prov):
    """Write the ZEROFRAME fit-treatment keywords onto a header or table meta.

    ``SATZFFIT`` is True when the fit mask was the group-0 deep core
    (``rim`` and ``keepfinite``) and False when the whole SATURATED blob was
    masked.  ``SATZFR`` is written only when R was finite.  Products written
    before #681 carry none of these keywords, which readers take as unknown.
    """
    prov = prov if prov is not None else zeroframe_default_provenance()
    target['SATZFFIT'] = (prov['mode'] != ZF_MODE_BLOB,
                          'fit mask = group-0 deep core, not blob')
    target['SATZFMOD'] = (prov['mode'], 'ZEROFRAME mode: rim/keepfinite/blob')
    target['SATZFRIM'] = (int(prov['n_rim']), 'rim pixels rewritten (group 0)')
    target['SATZFDEP'] = (int(prov['n_deep']), 'deep-core pixels left masked')
    if np.isfinite(prov['R']):
        target['SATZFR'] = (float(prov['R']), 'group-0 to rate scale R')
    return target


def stamp_deblend_stats(target, stats):
    """Write the ZEROFRAME deblend counts onto a header or table meta (#1196).

    ``DBLNCMP`` counts the components the deblender ran on, ``DBLNSPL`` those
    it split into more than one star (after the PSF veto), ``DBLFAIL`` those
    whose deblend raised and kept their centroid and ``DBLNVET`` the residual
    peaks the PSF veto rejected (0 when ``SATSTAR_DEBLEND_PSF_MARGIN`` is off).
    Nothing is written when ``stats`` is None, so a frame fitted without the
    deblend carries none of them.  A ``fits.Header`` target gets
    ``(value, comment)`` cards; a plain dict (a table's ``meta``) gets the
    bare integers, which is what a read of the written file returns.
    """
    if stats is None:
        return target
    cards = (('DBLNCMP', int(stats.get('n_components', 0)),
              'components the ZEROFRAME deblend ran on'),
             ('DBLNSPL', int(stats.get('n_split', 0)),
              'components split into >1 star'),
             ('DBLFAIL', int(stats.get('n_failed', 0)),
              'components whose deblend raised'),
             ('DBLNVET', int(stats.get('n_vetoed', 0)),
              'secondary peaks the PSF veto rejected'))
    for key, value, comment in cards:
        target[key] = (value, comment) if isinstance(target, fits.Header) else value
    return target


def zeroframe_row_provenance(prov, rim, sources, src_label, comp_slice=None):
    """Per-source ZEROFRAME columns ``(zf_fit, zf_rim_in_core, zf_nrim_src)``.

    ``zf_fit`` is 1 when the frame was fitted with the group-0 deep core as
    the mask and 0 when the whole blob was masked.  ``zf_nrim_src`` counts the
    rewritten rim pixels inside this source's saturated component
    (``sources == src_label``), and ``zf_rim_in_core`` is 1 when there is at
    least one.  Forced and outside-FOV seeds have no component: they read 0
    and -1.  Seeds that a deblend split out of one component share its label,
    so for them the count describes the component, not the star.
    """
    zf_fit = 0 if prov['mode'] == ZF_MODE_BLOB else 1
    if src_label is None or sources is None:
        return zf_fit, 0, -1
    if rim is None:
        return zf_fit, 0, 0
    if comp_slice is not None and comp_slice[0] is not None:
        n = int((np.asarray(rim)[comp_slice]
                 & (np.asarray(sources)[comp_slice] == src_label)).sum())
    else:
        n = int((np.asarray(rim) & (np.asarray(sources) == src_label)).sum())
    return zf_fit, int(n > 0), n


def nearest_seed_cell(shape, own_yx, sibling_yx):
    """Pixels of a cutout of ``shape`` at least as near the seed ``own_yx`` as
    any seed in ``sibling_yx`` (cutout (y, x) coordinates).  All True when
    there is no sibling."""
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    d_own = (yy - own_yx[0]) ** 2 + (xx - own_yx[1]) ** 2
    cell = np.ones(shape, bool)
    for sy, sx in sibling_yx:
        cell &= d_own <= (yy - sy) ** 2 + (xx - sx) ** 2
    return cell


def recovered_cap_region(own_component, own_deep_core, own_deep_core_expanded,
                         own_cell=None):
    """Pixels the NIRCam recovered-core cap (``NIRCAM_SATSTAR_RECOVERED_CAP``)
    reads for one source, all as cutout-shaped boolean arrays.

    The cap bounds the model peak by the brightest measured pixel of THIS
    star.  Other sources' saturated cores in the cutout must not enter: they
    hold model-subtracted residuals or clipped values, so a weakly saturated
    star read against them was capped to ~1% of its flux and then rejected by
    the fit-quality gate (wd2 F150W, 2026-10).

    * ``own_deep_core`` non-empty: the dilated own deep core
      (``own_deep_core_expanded``), whose recovered ring is the measured core.
    * ``own_deep_core`` empty (weakly saturated: the ZEROFRAME anchor
      recovered every SATURATED pixel, or ``SATSTAR_ZF_KEEP_FINITE`` kept
      them): the source's own saturated component, which then holds its
      measured core.

    ``own_cell`` (optional): the pixels nearer this seed than any other seed
    of the same component (``nearest_seed_cell``).  The deblend gives every
    star of a blended component the component's label, so without it the
    region of a faint star holds its brighter sibling's core.  When the faint
    star's own peak is unmeasured, the cap then reads the sibling's
    model-subtracted core, where the faint star's PSF is a fraction of a per
    cent of its peak: on wd2 F150W a 16.3 mag star 10.6 px from a 12.9 mag
    sibling was cut from 1.5e4 to 1.6e3 by a 1.2 MJy/sr residual and then
    rejected by the fit-quality gate.
    """
    if own_cell is not None:
        own_component = own_component & own_cell
        own_deep_core = own_deep_core & own_cell
        own_deep_core_expanded = own_deep_core_expanded & own_cell
    if own_deep_core.any():
        return own_deep_core_expanded
    return own_component


def recovered_core_peak(cutout, region, unrecoverable, max_lost=0.2, min_px=3):
    """Brightest measured pixel of ``region`` for the recovered-core cap.

    Returns ``(peak, lost_frac, n_rec)``.  ``lost_frac`` is the fraction of
    ``region`` flagged ``unrecoverable``; ``n_rec`` counts its finite, positive,
    recoverable pixels.  ``peak`` is NaN (cap skipped) when ``lost_frac`` is at
    least ``max_lost`` (a deeply saturated star's recovered ring sits far below
    its true peak) or fewer than ``min_px`` pixels remain.
    """
    nreg = int(region.sum())
    lost_frac = int((region & unrecoverable).sum()) / nreg if nreg else 1.0
    rec = region & ~unrecoverable & np.isfinite(cutout) & (cutout > 0)
    n_rec = int(rec.sum())
    if lost_frac >= max_lost or n_rec < min_px:
        return np.nan, lost_frac, n_rec
    return float(np.nanmax(cutout[rec])), lost_frac, n_rec


def recovered_cap_flux(cutout, region, unrecoverable, psf_unit,
                       min_psf_frac=0.005):
    """Flux bound of the NIRCam recovered-core cap.

    ``psf_unit`` is the unit-flux PSF evaluated at the fit position on the
    cutout grid.  Returns ``(cap, psf_frac)``, or NaNs when no pixel of
    ``region`` is measured or the PSF is not positive where it is read.

    A pixel of ``region`` is measured when it is finite and not
    ``unrecoverable``, whatever its sign.

    Let ``p`` be the measured pixel where the model is brightest (nearest its
    peak).

    * ``p`` is the model's peak pixel (the maximum of ``psf_unit``):
      ``cap = max(measured) / max(psf_unit)``, the brightest measured pixel
      bounds the model peak (``psf_frac`` = 1).  Reading the maximum over the
      region, rather than the data at the model's peak pixel, tolerates a fit
      position a fraction of a pixel off the star.
    * ``cutout[p]`` is at or below zero: the same bound.  This is a refit of
      a star whose model was already subtracted, so the data nearest the
      model peak are a residual.  The positive pixels further out are
      residuals too, read where the PSF is near zero, and bound nothing.
    * Otherwise the star's peak is unmeasured (deep core) or lies outside
      ``region``, and the model must not exceed the data at ``p``:
      ``cap = cutout[p] / psf_unit[p]``, with
      ``psf_frac = psf_unit[p] / max(psf_unit)``.  The brightest measured
      pixel can belong to a neighbour that shares the region; the model of
      this star is faint there and does not bound its flux.
      When ``psf_frac`` is below ``min_psf_frac`` the cap is skipped
      (``cap`` NaN, ``psf_frac`` returned): there the data are the wings of
      other sources and their model residuals, which bound nothing about this
      star.

    Dividing a pixel away from the star by the PSF peak cut wd2 F150W stars
    to a fraction of their flux: 14.5 mag stars whose group-0-saturated
    pixels enter the deep core (6.9e6 -> 8.3e4, a recovered ring read against
    the PSF peak with 19% of the region lost), and a 16 mag star whose deep
    core was one dead pixel 3 px from its peak (1.2 mag).
    """
    measured = region & ~unrecoverable & np.isfinite(cutout)
    rec = measured & (cutout > 0)
    if not rec.any() or not np.isfinite(psf_unit).any():
        return np.nan, np.nan
    ppk = float(np.nanmax(psf_unit))
    if not ppk > 0:
        return np.nan, np.nan
    ipk = np.unravel_index(np.nanargmax(psf_unit), psf_unit.shape)
    psf_meas = np.where(measured & np.isfinite(psf_unit), psf_unit, -np.inf)
    iy, ix = np.unravel_index(np.argmax(psf_meas), cutout.shape)
    if measured[ipk] or not cutout[iy, ix] > 0:
        return float(np.max(cutout[rec])) / ppk, 1.0
    pp = float(psf_unit[iy, ix])
    if not (np.isfinite(pp) and pp > 0):
        return np.nan, np.nan
    if pp / ppk < min_psf_frac:
        return np.nan, pp / ppk
    return float(cutout[iy, ix]) / pp, pp / ppk


def satstar_observed_peak(cutout, mask, rewrite_delta=None):
    """Brightest unmasked pixel of a satstar cutout (the implied-peak gate's
    observed-peak second chance).  ``rewrite_delta`` (the matching cutout of
    ``zeroframe_fit_anchor``'s delta) is subtracted first, so the peak is read
    from the crf values rather than from the ZEROFRAME rewrite, which a
    collapsed R(g0) curve drives to ~3% of the true rate.  NaN when no pixel
    is usable."""
    src = cutout if rewrite_delta is None else cutout - rewrite_delta
    try:
        return float(np.nanmax(np.where(mask, np.nan, src)))
    except (ValueError, TypeError):
        return np.nan


def satstar_local_qfit(cutout, model_image, mask, r2, radius, local_bkg, flux):
    """qfit over the unmasked disk ``r2 < radius**2`` around the fit.

    photutils' qfit is sum|resid| over the WHOLE fit box (81x81 = 6561 px)
    divided by this source's flux, so for a faint satstar the residuals of
    NEIGHBOURS 20-50 px away (earlier-fitted bright satstars, unmodelled
    stars) dominate it -- the same failure the ssr_ratio gate was localized
    for (2026-06-08).  NaN when the disk has no usable pixel or the flux is
    not positive."""
    if not (radius > 0 and np.isfinite(flux) and flux > 0):
        return np.nan
    loc = (r2 < radius ** 2) & (~mask) & np.isfinite(cutout)
    if not loc.any():
        return np.nan
    return float(np.abs((cutout - local_bkg - model_image)[loc]).sum() / flux)


def component_carries_saturated_dq(dq, sources, label, comp_slice):
    """Whether component ``label`` of ``sources`` holds a SATURATED pixel in
    the frame's own DQ.

    ``sources`` is the label image ``find_saturated_stars`` returns and
    ``comp_slice`` its ``ndimage.find_objects`` slice for ``label`` (None, or
    a slice of Nones, for a label with no pixels: False).  The data floor and
    the severity gate remove SAT components from the finder's mask before the
    seed kinds are assigned, and the peak / sub-floor seeding can re-seed the
    same pixels, so a component seeded as ``'subfloor'`` can still carry
    SATURATED DQ; ``seed_kind`` alone does not tell."""
    if comp_slice is None or comp_slice[0] is None:
        return False
    comp = sources[comp_slice] == label
    return bool(np.any((np.asarray(dq)[comp_slice][comp]
                        & dqflags.pixel['SATURATED']) != 0))


def satstar_qfit_for_gate(qfit, qfit_local, qfit_max_keep, *, is_miri,
                          forced_source, sat_flagged, switches=None):
    """The (qfit, limit) pair the fit-quality gate should use.

    ``SATSTAR_QFIT_LOCAL_GATE`` on: a NIRCam, non-forced fit of a component
    that carries SATURATED DQ in the frame's own DQ (``sat_flagged``) with a
    finite ``qfit_local`` is judged on it against ``SATSTAR_QFIT_LOCAL_MAX``.
    Otherwise the box qfit against ``qfit_max_keep``, as before.

    A component with no SATURATED pixel at all keeps the box qfit.  Where the
    severity floor sits below the filter's saturation onset, the peak and
    sub-floor seeding make many such components out of unsaturated stars.  A
    PSF fits an unsaturated star well inside r < R, so the local qfit accepts
    it, where the box qfit rejected it for the neighbours inside the box.  On
    sgra F405N (floor 2500 MJy/sr, no-NaN SAT onset 8362) the gate on for
    every component raised the accepted satstars from 2275 to 9286 over 3
    frames, 5219 of the 7011 added being peak or subfloor seeds, and the
    daophot fits within 1.5 FWHM of an accepted satstar from 25 to 807.

    The test reads the DQ, not ``seed_kind``.  The data floor and the
    severity gate remove SAT components from the finder's mask before the
    seed kinds are assigned, and the sub-floor seeding re-seeds some of them,
    so a weakly saturated star can arrive as ``'subfloor'`` with its SAT
    pixels intact.  A ``seed_kind == 'dqsat'`` test left 36 such stars on
    cefcf F360M (3 frames) unmeasured; among the non-dqsat stars the
    every-component gate accepted, all 1640 on cefcf F360M, all 342 on
    gc-treasury F480M, 3 of 5577 on sgra F405N and 0 of 2990 on gc-treasury
    F212N carry SATURATED DQ within 2 px of the centroid
    (``component_carries_saturated_dq`` tests the whole component)."""
    sw = satstar_fit_switches() if switches is None else switches
    if (sw['qfit_local_gate'] and not is_miri and not forced_source
            and sat_flagged and np.isfinite(qfit_local)):
        return qfit_local, sw['qfit_local_max']
    return qfit, qfit_max_keep


def ramp_slope_map(ramp_sci, ramp_groupdq=None, *, ceiling=None,
                   min_good_groups=2):
    """Per-pixel count RATE (DN/group) from a least-squares fit over each pixel's
    PRE-SATURATION ramp groups, detected from the ramp DATA.

    The calibrated frame (MJy/sr) is proportional to the ramp-fit SLOPE, not the
    single first read (group-0): ``cal / slope`` is flat to ~4% and crowding-
    immune, whereas ``cal / group0`` drifts with brightness (reset pedestal +
    residual nonlinearity) and blows up under crowding / deep ramps (group-0
    rails).  So a saturated-star pixel's true pre-saturation flux is recovered
    from its SLOPE, fit over the groups BEFORE it hit the well.

    Saturation is detected from the ramp DATA.  (The ``_ramp.fits`` GROUPDQ
    does record when saturation began: on wd2 F150W nrcb3 the SATURATED counts
    per group are 6488, 41043, ..., 75446, and a flagged pixel stays flagged in
    every later group.  An earlier version of this note said GROUPDQ broadcast
    the flag to every group.)  The 2-D crf SATURATED mask is any-group
    over-inclusive.  A pixel's usable groups are the
    leading run whose DN is below the pile-up ``ceiling``; the first group
    at/above the ceiling and all after it are dropped.  (Optional
    ``ramp_groupdq`` is used ONLY to drop JUMP_DET groups -- cosmic rays.)

    Parameters
    ----------
    ramp_sci : (ngroups, ny, nx) float array
        One integration of the Detector1 ``_ramp.fits`` SCI (DN).
    ramp_groupdq : (ngroups, ny, nx) int array or None
        Matching GROUPDQ; if given, JUMP_DET groups are excluded from the fit.
    ceiling : float or None
        Pile-up DN above which a group is saturated.  If None, estimated as
        0.9 x the 99.9th percentile of the bright (>1000 DN) ramp samples.
    min_good_groups : int
        Minimum leading good groups to fit a slope; fewer -> NaN (deep core).

    Returns
    -------
    slope : (ny, nx) float array
        DN/group; NaN where fewer than ``min_good_groups`` usable groups.
    n_good : (ny, nx) int array
        Count of leading usable groups per pixel.
    """
    ramp_sci = np.asarray(ramp_sci, dtype=float)
    ng = ramp_sci.shape[0]
    if ceiling is None:
        bright = ramp_sci[np.isfinite(ramp_sci) & (ramp_sci > 1000)]
        ceiling = (0.9 * np.nanpercentile(bright, 99.9)
                   if bright.size >= 100 else 48000.0)
    below = np.isfinite(ramp_sci) & (ramp_sci < ceiling)
    if ramp_groupdq is not None:
        below &= (np.asarray(ramp_groupdq, dtype=int)
                  & dqflags.group['JUMP_DET']) == 0
    # leading run of usable groups (stop at the first saturated/jumped group)
    lead = np.cumprod(below, axis=0).astype(bool)
    n_good = lead.sum(axis=0)
    t = np.arange(ng, dtype=float)[:, None, None]
    w = lead.astype(float)
    sw = w.sum(axis=0)
    with np.errstate(invalid='ignore', divide='ignore'):
        tbar = (w * t).sum(axis=0) / sw
        sbar = (w * ramp_sci).sum(axis=0) / sw
        num = (w * (t - tbar) * (ramp_sci - sbar)).sum(axis=0)
        den = (w * (t - tbar) ** 2).sum(axis=0)
        slope = num / den
    slope[(n_good < min_good_groups) | ~np.isfinite(den) | (den <= 0)] = np.nan
    return slope, n_good


def _local_ratio_map(num, den, valid, *, block=64, min_per_block=25):
    """Smooth per-pixel ``median(num/den)`` calibration, estimated LOCALLY on a
    coarse block grid (block-median of the valid ratio) then bilinearly
    interpolated to full resolution.  Local calibration is what makes the
    recovery crowding-immune -- a frame-global ratio is polluted by bright
    diffuse emission + source confusion (gc2211).  Blocks with too few valid
    pixels inherit the global median.
    """
    ny, nx = num.shape
    r = np.where(valid, num / np.where(den == 0, np.nan, den), np.nan)
    gmed = np.nanmedian(r) if np.isfinite(r).any() else np.nan
    nby, nbx = (ny + block - 1) // block, (nx + block - 1) // block
    grid = np.full((nby, nbx), gmed, dtype=float)
    for by in range(nby):
        for bx in range(nbx):
            blk = r[by * block:(by + 1) * block, bx * block:(bx + 1) * block]
            fin = blk[np.isfinite(blk)]
            if fin.size >= min_per_block:
                grid[by, bx] = np.median(fin)
    # bilinear upsample the block grid to full res (block centers)
    ys = (np.arange(ny) - block / 2 + 0.5) / block
    xs = (np.arange(nx) - block / 2 + 0.5) / block
    ys = np.clip(ys, 0, nby - 1)
    xs = np.clip(xs, 0, nbx - 1)
    y0 = np.floor(ys).astype(int); x0 = np.floor(xs).astype(int)
    y1 = np.minimum(y0 + 1, nby - 1); x1 = np.minimum(x0 + 1, nbx - 1)
    fy = (ys - y0)[:, None]; fx = (xs - x0)[None, :]
    top = grid[y0][:, x0] * (1 - fx) + grid[y0][:, x1] * fx
    bot = grid[y1][:, x0] * (1 - fx) + grid[y1][:, x1] * fx
    return top * (1 - fy) + bot * fy


def ramp_recover_saturated(data, dq, ramp_sci, ramp_groupdq=None, *,
                           slope_min=20.0, sat_dilate=3, infl_tol=0.10,
                           cal_block=64, ceiling=None, k_band=4.0):
    """Recover the saturated-star RIM from the per-pixel ramp SLOPE, LOCALLY
    calibrated to cal units -- the crowding-immune successor to
    ``zeroframe_recover_saturated`` (which uses only group-0 + a frame-global R).

    For each DQ-SATURATED pixel that kept >=2 unsaturated ramp groups, the true
    pre-saturation rate is ``slope`` (``ramp_slope_map``); ``cal ~ K*slope`` with
    ``K = photom*flat*gain`` smooth on the sky, so the de-saturated value is
    ``slope * K_local`` where ``K_local`` is the block-local median of
    ``cal/slope`` over UNSATURATED pixels (``slope > slope_min``).  Deep-core
    pixels that saturate before two groups (no measurable slope) are returned in
    ``deep_core_mask`` for the model-replace / group-0 fallback.

    ``k_band`` bounds the block-local ``K_local`` to a multiplicative band
    ``[Kglobal/k_band, Kglobal*k_band]`` around the field-global median: the true
    calibration (photom*flat*gain) varies <~10% across a detector, so a local
    block whose ``cal/slope`` deviates several-fold is crowding contamination and
    would over-brighten the recovered rim (measured to dig a negative core crater
    on gc2211).  Default 4.0 is generous (leaves real gain variation untouched);
    ``k_band<=0`` disables the clamp.

    Returns
    -------
    recovered : (ny, nx) float array
        Copy of ``data`` with slope-recoverable rim pixels replaced by
        ``slope * K_local``.
    rim_mask : (ny, nx) bool array
        Pixels rewritten (DQ-saturated-with-slope, plus charge-migration buffer
        pixels that are BRIGHT and INFLATED above ``slope*K_local``).
    deep_core_mask : (ny, nx) bool array
        Saturated pixels with < 2 unsaturated groups (unrecoverable from data).
    K : float
        Global-median ``cal/slope`` used (for logging; the applied map is local).
    """
    shp = np.shape(data)
    if ramp_sci is None or np.shape(ramp_sci)[-2:] != shp:
        return data, np.zeros(shp, bool), np.zeros(shp, bool), np.nan
    sat = ((dq & dqflags.pixel['SATURATED']) != 0) if dq is not None \
        else np.zeros(shp, bool)
    if not sat.any():
        return data, np.zeros(shp, bool), np.zeros(shp, bool), np.nan
    slope, n_good = ramp_slope_map(ramp_sci, ramp_groupdq, ceiling=ceiling)
    has_slope = np.isfinite(slope)
    valid = (~sat & np.isfinite(data) & has_slope & (slope > slope_min)
             & (data > 0))
    if int(valid.sum()) < 50:
        return data, np.zeros(shp, bool), np.zeros(shp, bool), np.nan
    Kmap = _local_ratio_map(np.where(valid, data, np.nan),
                            np.where(valid, slope, np.nan), valid,
                            block=int(cal_block))
    Kglobal = float(np.nanmedian(data[valid] / slope[valid]))
    # CROWDING CLAMP (image-level A/B 2026-07-19): the block-local cal/slope
    # ``Kmap`` can be inflated where a bright neighbour's cal lands in a block
    # with only modest slope -- crowding, not real gain variation.  An inflated
    # K_local over-brightens the recovered rim -> the satstar fit picks up too
    # much flux -> the subtracted model digs a negative core crater (measured on
    # gc2211: a -3.2M crater where the baseline was ~0).  The true calibration
    # K = photom*flat*gain varies <~10% across a detector, so bound K_local to a
    # generous multiplicative band around the field-global median; anything
    # beyond ``k_band`` is contamination.  ``k_band<=0`` disables the clamp.
    if k_band > 0 and np.isfinite(Kglobal) and Kglobal > 0:
        klo, khi = Kglobal / float(k_band), Kglobal * float(k_band)
        n_clamped = int(np.count_nonzero(np.isfinite(Kmap)
                                         & ((Kmap < klo) | (Kmap > khi))))
        if n_clamped:
            log.info(f"ramp K-band clamp: {n_clamped} pixel(s) outside "
                     f"[{klo:.4g}, {khi:.4g}] (Kglobal={Kglobal:.4g}) clipped")
        Kmap = np.clip(Kmap, klo, khi)
    recov = slope * Kmap
    sat_buf = binary_dilation(sat, iterations=int(sat_dilate)) if sat_dilate else sat
    # A genuinely-saturated pixel that hit the well in <=ngroups cannot have a
    # true rate below slope_min, so a sub-slope_min / non-positive-recovery
    # "saturated" pixel is MISFLAGGED (the SATURATED mask is any-group
    # over-inclusive) -- gate it out of the rim so a small/negative slope can
    # never inject negative flux into the science array; route it to deep_core
    # for the group-0 / model fallback instead.
    sat_recoverable = sat & has_slope & (slope > slope_min) & (recov > 0)
    rim_mask = (sat_recoverable
                | (sat_buf & ~sat & has_slope & np.isfinite(data)
                   & (slope > slope_min) & (recov > 0)
                   & (data > recov * (1.0 + infl_tol))))
    recovered = np.array(data, dtype=float, copy=True)
    recovered[rim_mask] = recov[rim_mask]
    deep_core_mask = sat & ~sat_recoverable
    return recovered, rim_mask, deep_core_mask, Kglobal


def sort_source_records(source_records, deblend_order=False):
    """Sort satstar seed records in place into fit order: largest saturated
    component first (``sat_area``).  With ``deblend_order`` the stable second
    key is the deblender's ``order_key`` (core radius, 0 for a peak; #1094),
    largest first; records without one count as 0.  Without it the order inside
    a component is the order the records arrived in."""
    if deblend_order:
        source_records.sort(key=lambda s: (-int(s.get('sat_area') or 0),
                                           -float(s.get('order_key') or 0.0)))
    else:
        source_records.sort(key=lambda s: -int(s.get('sat_area') or 0))
    return source_records


def stamp_seed_kinds(source_records, seed_kinds):
    """Stamp per-component seed provenance onto deblended source records.

    ``find_saturated_stars`` resolves one ``seed_kind`` (dqsat / peak /
    subfloor / partner) per connected COMPONENT, in ``np.arange(nsource) + 1``
    label order, so ``seed_kinds[label - 1]`` is that component's kind.
    ``build_deblended_source_records`` stamps ``'label'`` (= component index +
    1) on every record it emits, including the extra records produced when one
    component deblends into several stars.  Deliberate semantics: all stars
    deblended out of one component inherit that component's seed kind -- the
    provenance is a property of the seed, and the deblender does not
    re-classify the individual stars.

    Records already carrying an explicit ``seed_kind`` are left alone, and a
    record whose label falls outside ``seed_kinds`` falls back to ``'dqsat'``.
    ``seed_kind`` is a diagnostic column; nothing photometric reads it.
    """
    for rec in source_records:
        lbl = int(rec.get('label', 0)) - 1
        rec.setdefault('seed_kind',
                       seed_kinds[lbl] if 0 <= lbl < len(seed_kinds)
                       else 'dqsat')
    return source_records


def _set_position_fixed(model, fixed):
    """Fix (lock) or free a PSF model's ``x_0``/``y_0``.

    The satstar loop fits every source with the SAME PSF grid object, so a
    lock set for one source persists into the next unless it is cleared.
    Under the size-gated lock (``NIRCAM_SATSTAR_LOCK_MIN_AREA_ARCSEC2``) the
    first source fitted is the largest core and is locked; without the reset
    every smaller source after it inherited the lock (wd2 F150W nrcb1: all
    803 refined seeds came back with x_fit == x_init).
    """
    model.x_0.fixed = bool(fixed)
    model.y_0.fixed = bool(fixed)


def _nircam_position_locked(*, is_miri, lock_pos, lock_min_px, sat_area):
    """Whether a NIRCam satstar is fitted flux-only at its seed.

    ``lock_pos`` is ``NIRCAM_SATSTAR_LOCK_POS``.  With the size gate off
    (``lock_min_px <= 0``) it locks every NIRCam source; with the gate on
    (``nircam_lock_min_area_px``) only components with
    ``sat_area >= lock_min_px``.  A source without a ``sat_area`` follows the
    lock.  MIRI is never locked here; its own bounded/unbounded switch applies.
    """
    if is_miri or not lock_pos:
        return False
    if lock_min_px <= 0 or sat_area is None:
        return True
    return int(sat_area) >= lock_min_px


def _lock_gated_coms(coms, data, sources, saturated, min_px,
                     unrecoverable=None):
    """Seeds for a size-gated NIRCam position lock
    (``NIRCAM_SATSTAR_LOCK_MIN_AREA_ARCSEC2``, see ``nircam_lock_min_area_px``).

    Components with ``sat_area >= min_px`` keep the raw mask centre of mass,
    which is the stable seed the lock needs; the others get the refined
    centroid from ``_refine_coms_by_data``.  Returns the seeds and the number of
    components kept on the raw centre of mass.
    """
    areas = np.atleast_1d(sum_labels(saturated, sources, np.arange(len(coms)) + 1))
    refined = _refine_coms_by_data(coms, data, sources, unrecoverable=unrecoverable)
    seeds = [c if a >= min_px else r for c, r, a in zip(coms, refined, areas)]
    return seeds, int(np.sum(areas >= min_px))


def _refine_coms_by_data(coms, data, sources, shift_warn_thresh_pix=3.0,
                         unrecoverable=None):
    """Refine DQ_SATURATED-mask centroids using the cluster bounding-box
    center as a regularizer.

    The mask centre-of-mass can be biased away from the true star centre
    when the saturated cluster shape is irregular -- JUMP_DET-contaminated
    extra pixels along the spike direction, asymmetric clipping at the
    detector edge, or partial merging with a neighbouring star.  In those
    cases the COM moves toward the longer "tail" of the irregular shape,
    away from the actual star centre.

    The cluster's bounding-box center is much more robust: real saturated
    stars produce roughly circular sat-clusters around the data peak, so
    the bounding-box center is close to the star centre.  Asymmetric
    distortion biases the bbox center much less than COM (a few extra
    saturated pixels on one side shift bbox by 0.5 px, but can shift COM
    by several px when the cluster is large).

    Centroid-from-data was tried first but pulls toward bright neighbour
    sources within ~10 px (e.g. on sickle F480M frame 0310g_00001 the
    donut centroid moved 2.8 px toward Star B's flux when computed with
    a windowed flux-weighted centroid).  Bounding-box center is immune.

    Parameters
    ----------
    coms : list of (cy, cx)
        Mask centroids from ``center_of_mass`` on the saturated mask.
    data : ndarray
        SCI image (unused now but kept in the signature for future
        data-driven refinements).
    sources : ndarray
        Labelled saturated-cluster image (output of ``scipy.ndimage.label``).
    shift_warn_thresh_pix : float
        Threshold above which a refined centroid is logged.

    Returns
    -------
    list of (cy, cx)
        Refined centroids.
    """
    refined = []
    for ii, (cy, cx) in enumerate(coms):
        if not (np.isfinite(cy) and np.isfinite(cx)):
            refined.append((cy, cx))
            continue
        cluster_id = ii + 1
        clmask = sources == cluster_id
        ys, xs = np.where(clmask)
        if len(ys) == 0:
            refined.append((cy, cx))
            continue
        # GENUINE-SATURATION CORE refinement (2026-06-23).  A real saturated star
        # buried in a LARGE spurious DQ-SATURATED emission blob (2526 cloud-c
        # filament: a 45-px unrecoverable NaN-variance core inside a 14717-px DQ
        # component of bright FINITE emission) has its mask-COM and eroded-COM
        # dragged onto the emission, several px off the star -- the fit then lands
        # on emission and is gated out, so the star is NEVER found.  The genuine
        # saturated core is the ``unrecoverable`` (NaN-variance) sub-region,
        # distinct from the finite spurious-DQ emission filling the rest of the
        # component.  When such a core exists, recentre on its LARGEST sub-cluster
        # (the real star).  This is the most reliable centre available and takes
        # priority over the eroded-mask heuristic below.  get_saturated_stars
        # passes the core without outlier / bad-pixel NaN variance
        # (seed_saturation_core, #1098): an OUTLIER pair on a star's edge
        # otherwise wins here and moves the seed off the star.
        if unrecoverable is not None:
            _core = clmask & unrecoverable
            if int(_core.sum()) >= 3:
                _cl, _cn = ndimage.label(_core)
                if _cn >= 1:
                    _sz = ndimage.sum_labels(_core, _cl, np.arange(1, _cn + 1))
                    _big = _cl == (int(np.argmax(_sz)) + 1)
                    _ncy, _ncx = ndimage.center_of_mass(_big)
                    if np.isfinite(_ncy) and np.isfinite(_ncx):
                        _sh = float(np.hypot(_ncy - cy, _ncx - cx))
                        if _sh > shift_warn_thresh_pix:
                            print(f"  [satstar centroid refine] cluster "
                                  f"{cluster_id}: mask_COM=({cx:.2f},{cy:.2f}) -> "
                                  f"genuine-core=({_ncx:.2f},{_ncy:.2f}) "
                                  f"shift={_sh:.2f} px (sat_area={len(ys)}, "
                                  f"core={int(_core.sum())})", flush=True)
                        refined.append((float(_ncy), float(_ncx)))
                        continue
        # ERODED-CORE CENTROID (2026-06-20).  The bbox centre is biased when the
        # saturated cluster is asymmetric -- the brightest 6-pointed DIFFRACTION
        # SPIKE saturates farther out than the others, or a thin saturated bleed/
        # bridge to a neighbour stretches the bounding box.  Both push the bbox
        # centre several px OFF the true core (sickle F770W star B: bbox 3.5 px
        # from the data peak -> the locked PSF model landed on a spike, core left
        # unsubtracted).  Erode the cluster a couple of px: thin spikes / bridges
        # (1-2 px wide) vanish, leaving the compact CORE; the centre-of-mass of
        # that eroded core sits on the star.  Robust to BOTH the asymmetric tails
        # the bbox was meant to handle AND the bbox's own off-centre bias.  Falls
        # back to the bbox centre when erosion empties the mask (small cores).
        _bbox_cy = (float(ys.min()) + float(ys.max())) / 2.0
        _bbox_cx = (float(xs.min()) + float(xs.max())) / 2.0
        eroded = ndimage.binary_erosion(clmask, iterations=2)
        if eroded.any():
            # largest eroded sub-blob (drops detached spike fragments)
            _el, _en = ndimage.label(eroded)
            if _en > 1:
                _sz = ndimage.sum_labels(eroded, _el, np.arange(1, _en + 1))
                eroded = _el == (int(np.argmax(_sz)) + 1)
            _ecy, _ecx = ndimage.center_of_mass(eroded)
            new_cy, new_cx = float(_ecy), float(_ecx)
        else:
            new_cy, new_cx = _bbox_cy, _bbox_cx
        shift = float(np.hypot(new_cy - cy, new_cx - cx))
        if shift > shift_warn_thresh_pix:
            print(f"  [satstar centroid refine] cluster {cluster_id}: "
                  f"mask_COM=({cx:.2f},{cy:.2f}) -> "
                  f"bbox_center=({new_cx:.2f},{new_cy:.2f}) "
                  f"shift={shift:.2f} px", flush=True)
        refined.append((new_cy, new_cx))
    return refined


def _nearest_window_bounds(center, full_size, window_size):
    """Return [start, stop) bounds of the nearest window to a given center."""
    window_size = int(min(max(1, window_size), full_size))
    if window_size >= full_size:
        return 0, full_size
    start = int(round(center - window_size / 2))
    start = max(0, min(start, full_size - window_size))
    stop = start + window_size
    return start, stop


def compute_adaptive_mask_buffer(sat_area, mask_buffer_min=2, cap=6, scale=0.4):
    """
    Return a brightness-dependent dilation radius for the saturation mask.

    Deeper saturation produces a larger saturated pixel area and a wider
    non-linear transition zone at the core boundary.  We scale the buffer
    sub-linearly with the square root of the saturated area (proxy for
    perimeter length) so that more of the non-linear fringe is excluded
    without over-masking mildly saturated sources.

    Parameters
    ----------
    sat_area : int
        Number of pixels flagged SATURATED for this source.
    mask_buffer_min : int
        Minimum buffer size (applied even for small saturated areas).
        The production default is 2 (validated against synthetic recovery
        tests; old default was 1).
    cap : int
        Maximum buffer to avoid masking all useful pixels for very bright
        stars.

    Returns
    -------
    int
        Effective dilation iterations to pass to ``binary_dilation``.

    Notes
    -----
    Calibrated against NIRCam SW synthetic recovery tests (see
    synthetic_source_recovery/run_recovery_tests.py).  Typical values:

    =========  ===========  ==============
    sat_area   sat_radius   buffer
    =========  ===========  ==============
    5          1.3          2  (= minimum)
    20         2.5          2
    80         5.0          2
    200        8.0          4
    500        12.6         5
    =========  ===========  ==============
    """
    sat_radius = np.sqrt(sat_area / np.pi)
    adaptive = int(np.ceil(sat_radius * scale))
    return int(min(cap, max(mask_buffer_min, adaptive)))


def compute_adaptive_bkg_annulus(sat_area, bkg_inner_min=15, bkg_inner_max=50):
    """
    Brightness-dependent background annulus radii for saturated-source fitting.

    Deeply saturated (bright) sources have extended PSF wings that contaminate
    the background annulus at close radii; this function scales the inner radius
    outward with the saturation extent so that the background estimate is not
    biased by unmasked PSF flux.  For marginally saturated sources the standard
    narrow annulus (15, 30) is returned.

    Parameters
    ----------
    sat_area : int
        Number of pixels flagged SATURATED for this source.
    bkg_inner_min : float
        Inner radius (pixels) used for marginally saturated sources.  Default 15.
    bkg_inner_max : float
        Upper cap on the inner radius (pixels).  Default 50.

    Returns
    -------
    bkg_inner, bkg_outer : int, int
        Inner and outer radii of the background annulus.  The outer radius is
        always 2 × inner.

    Notes
    -----
    Calibrated against NIRCam SW synthetic recovery tests: ``sat_area=37``
    (F200W mag ≈ 10.5, Δmag ≈ +4) maps to ``bkg_inner=25``, matching the
    optimal parameters found in the sweep.  The power-law exponent 0.75
    (≈ 3/4) approximates the expected scaling from a PSF wing profile that
    falls as r^{−2.8}: to maintain constant contamination,
    bkg_inner ∝ flux^{1/2.8} ∝ sat_radius^{2/2.8 × 2} = sat_radius^{1.4/2} ≈ sat_radius^{0.75}.

    Typical values for NIRCam SW at ~2 µm:

    =========  ===========  ============  ============
    sat_area   sat_radius   bkg_inner     bkg_outer
    =========  ===========  ============  ============
    1–5        0.6–1.3      15            30
    20         2.5          21            42
    37         3.4          25            50
    100        5.6          37            74
    =========  ===========  ============  ============
    """
    sat_radius = np.sqrt(sat_area / np.pi)
    bkg_inner = int(np.clip(np.round(10 * sat_radius ** 0.75), bkg_inner_min, bkg_inner_max))
    bkg_outer = 2 * bkg_inner
    return bkg_inner, bkg_outer


def bkg_scatter_fit_error(err, cutout, valid, x, y, bkg_inner, bkg_outer,
                          min_pixels=20):
    """Satstar fit errors with the background scatter added in quadrature.

    The crf ERR holds read and Poisson noise only.  In a crowded field the
    background of the fit box scatters far more than that (unresolved stars,
    nebulosity, neighbour residuals): on wd2 F150W the annulus scatter is ~12
    against a median ERR of ~0.5.  With inverse-variance weights the ~6500
    background pixels of an 81x81 box then set the flux and the core barely
    constrains it.  ``SATSTAR_ERR_BKG_SCATTER`` adds the robust scatter of the
    local-background annulus to every pixel's error.

    Parameters
    ----------
    err, cutout : 2D arrays
        Per-pixel error and data of the fit cutout.
    valid : 2D bool array
        Pixels the fit uses (True = unmasked).
    x, y : float
        Star position in cutout coordinates.
    bkg_inner, bkg_outer : float
        Radii of the local-background annulus.
    min_pixels : int
        Fewest valid finite annulus pixels needed to measure the scatter.

    Returns
    -------
    err_eff : 2D array
        ``sqrt(err**2 + sigma**2)``, or ``err`` unchanged when the scatter
        cannot be measured.
    sigma : float
        1.4826 * MAD of the annulus pixels, NaN when fewer than
        ``min_pixels`` are usable.
    """
    sigma = annulus_scatter_sigma(cutout, valid, x, y, bkg_inner, bkg_outer,
                                  min_pixels=min_pixels)
    if np.isnan(sigma):
        return err, np.nan
    if sigma <= 0:
        return err, sigma
    return np.sqrt(err ** 2 + sigma ** 2), sigma


def reconcile_outside_fov_satstar_fluxes(per_frame, match_radius=1.0 * u.arcsec,
                                         disagree_factor=2.0, min_frames=2,
                                         high_outlier_factor=3.0,
                                         low_floor_factor=4.0,
                                         min_detector_diversity=None):
    # ``min_detector_diversity`` is DEPRECATED/ignored: reconcile no longer
    # drops stars for lack of detector diversity (that deleted real off-FOV
    # sources).  ``high_outlier_factor``/``low_floor_factor`` tune the robust-low
    # flux estimate (reject runaway corner mis-fits; floor against a single
    # spurious-low frame).
    """Reconcile the flux of OUT-OF-FIELD (forced) saturated stars across frames.

    A star outside the field of view, if bright enough, has its PSF detected in
    the target frames.  It is fit independently in every frame whose PSF
    footprint it touches.  Detectors *close* to the (off-field) star catch its
    high-S/N diffraction spikes and recover a correct flux; detectors that only
    catch a spike-less *corner* of the footprint fit scattered light and return
    a badly wrong flux that over-contributes to the model.  We trust the frame
    whose detector footprint centre is CLOSEST to the star (it sees the spikes)
    and override the discordant far-frame fluxes with it.

    This nearest-detector premise REQUIRES detector diversity: the frames must
    sample the off-field star from materially different detector positions, so
    that the closest one genuinely sees more spike than the others.  For a
    SINGLE-detector filter (e.g. NIRCam LW = one nrcblong detector, only
    dithered), every frame is the same detector at ~the same place: "nearest"
    is meaningless, and if the spikes never enter that one detector's FOV then
    EVERY frame fits spike-less scattered light and no trustworthy flux exists.
    Pinning any of those (mutually-discordant, all-inflated) values just spreads
    a garbage flux to every frame -> the off-field star over-contributes a fake
    background.  When a discordant group shows no detector diversity (all member
    detector centres fall within ``min_detector_diversity``), the source is
    UNFITTABLE here: we DROP it instead of pinning a bad flux.

    Parameters
    ----------
    per_frame : list of (key, table)
        One entry per frame.  ``key`` is any hashable frame identifier; ``table``
        must have columns ``skycoord_fit`` (SkyCoord), ``flux`` (float), and
        ``outside_fov_seed`` (bool), and ``table.meta['det_center']`` must be the
        SkyCoord of that frame's detector footprint centre.
    match_radius : Quantity
        Cross-frame association radius for "same star".
    disagree_factor : float
        A far-frame flux is overridden only if it differs from the nearest-frame
        flux by more than this multiplicative factor (max(a,b)/min(a,b) > factor),
        so in-family agreement is left untouched.
    min_frames : int
        A star must be fit in at least this many frames to reconcile (else there
        is nothing to compare against and the single fit is kept as-is).
    min_detector_diversity : Quantity
        Minimum spread (max pairwise separation) of member detector centres for
        the nearest-detector premise to hold.  A discordant group whose detector
        centres are all within this radius (single detector, only dithered) has
        no trustworthy reference frame -> its source is dropped, not overridden.
        Dithers are << a detector; distinct detectors are >> a dither, so 30"
        cleanly separates "same detector dithered" from "different detectors".

    Returns
    -------
    (overrides, drops) : tuple
        ``overrides`` is a list of (SkyCoord, flux): the reconciled
        (nearest-detector) flux for every out-of-field star that had a
        cross-frame disagreement AND enough detector diversity to trust one
        frame.  The caller forwards it as ``flux_overrides`` to
        ``get_saturated_stars`` so every frame pins that star to the trusted
        flux on the next phase.
        ``drops`` is a list of SkyCoord: out-of-field stars that disagreed
        across frames but had NO detector diversity (unfittable -- no frame
        caught the spikes).  The caller forwards it as ``flux_drops`` so every
        frame SKIPS the forced source instead of contributing a garbage model.
        Both empty if nothing needed reconciling.  Pure function: it does not
        mutate the input tables.
    """
    # Gather every out-of-field forced measurement as
    # (key, row_index, SkyCoord, flux, det_center_SkyCoord).
    recs = []
    for key, tbl in per_frame:
        if tbl is None or len(tbl) == 0 or 'outside_fov_seed' not in tbl.colnames:
            continue
        # det_center is stored as float meta keys (DET_RA/DET_DEC, deg) so it
        # survives the FITS round-trip; reconstruct the SkyCoord here.
        dc = tbl.meta.get('det_center', None)
        if dc is None:
            _ra = tbl.meta.get('DET_RA', None)
            _dec = tbl.meta.get('DET_DEC', None)
            if _ra is None or _dec is None:
                continue
            dc = SkyCoord(float(_ra) * u.deg, float(_dec) * u.deg)
        oof = np.asarray(tbl['outside_fov_seed'], dtype=bool)
        sc = SkyCoord(tbl['skycoord_fit'])
        _fluxcol = 'flux_fit' if 'flux_fit' in tbl.colnames else 'flux'
        flux = np.asarray(tbl[_fluxcol], dtype=float)
        for ri in np.where(oof)[0]:
            if np.isfinite(flux[ri]):
                recs.append((key, int(ri), sc[ri], float(flux[ri]), dc))
    if len(recs) < min_frames:
        return [], []

    all_sc = SkyCoord([r[2] for r in recs])
    # Greedy single-linkage grouping by sky position (n is small: #forced fits).
    n = len(recs)
    unassigned = list(range(n))
    groups = []
    while unassigned:
        seed = unassigned.pop(0)
        seps = all_sc[unassigned].separation(all_sc[seed]) if unassigned else None
        members = [seed]
        if unassigned:
            within = [unassigned[i] for i, s in enumerate(seps) if s < match_radius]
            for w in within:
                members.append(w)
                unassigned.remove(w)
        groups.append(members)

    overrides = []
    drops = []  # retained for API compatibility; reconcile NEVER drops a star
                # that is present in the data (that would delete real flux).
    for members in groups:
        if len(members) < min_frames:
            continue
        fluxes = np.array([recs[m][3] for m in members], dtype=float)
        fluxes = fluxes[np.isfinite(fluxes) & (fluxes > 0)]
        if len(fluxes) < min_frames:
            continue
        # Act only when the cross-frame fits disagree badly; a consistent family
        # is already fine and is left untouched (each frame keeps its own fit).
        if float(fluxes.max()) / float(fluxes.min()) <= disagree_factor:
            continue
        # Robust-LOW estimate of the off-FOV star's true flux.  A saturated star
        # fit in the spike-less CORNER of a frame can only OVER-estimate it
        # (scattered light + unmodelled neighbours get attributed to the point
        # source), so the credible flux sits at the LOW end and the runaway
        # 1e9-1e11 values are corner mis-fits to reject.  We:
        #   1. reject high runaway outliers (flux > median * high_outlier_factor),
        #   2. take the MINIMUM of the survivors (least-contaminated),
        #   3. floored at survivor_median / low_floor_factor so a single
        #      anomalously-low frame cannot drive a gross UNDER-subtraction.
        # This biases LOW (avoids the over-subtracted negative holes) while still
        # modelling the star, and it NEVER drops a present source -- earlier
        # "drop when no detector diversity" wrongly deleted real, fittable
        # off-FOV stars (e.g. sickle 17:46:12.67 in F480M/F470N).
        med = float(np.median(fluxes))
        kept = fluxes[fluxes <= med * high_outlier_factor]
        if len(kept) == 0:
            kept = fluxes
        truth = max(float(np.min(kept)), float(np.median(kept)) / low_floor_factor)
        if not (truth > 0):
            continue
        # Key the override at the GROUP CENTROID (not an extreme member): the
        # per-frame forced positions scatter across the whole group (~1.2" for
        # the sickle off-FOV stars) and the caller matches each frame's seed
        # against ONE key within match_radius.  The centroid halves the max
        # key-to-member distance so every frame -- including the runaway ones
        # that most need pinning -- matches and gets the robust-low flux.
        member_sc = SkyCoord([recs[m][2] for m in members])
        centroid = SkyCoord(member_sc.cartesian.mean(), frame=member_sc.frame).icrs
        overrides.append((centroid, truth))
    return overrides, drops


# Fixed small footprint (~11px radius) for the secondary, neighbour-robust
# prominence/core check in the post-fit gate.  Independent of a source's
# (possibly spuriously huge) DQ-SATURATED sat_area so a fake on extended
# emission cannot inflate its prominence by reaching a neighbouring real star.
_SEED_SMALL_SAT_AREA = 400


def _seed_prominence(data, com, sat_area, robust=False):
    """Adaptive-radius prominence of a saturated-star SEED on the SCI data.

    ``robust``: the default denominator is the annulus MAD, which a bright
    NEIGHBOUR or structured emission in the annulus inflates -- on emission-rich
    fields (cloudc 2526 F770W) this crushes a real faint saturated star's
    prominence below the gate (28 by-eye-real stars dropped, AG 2026-06-28).
    ``robust=True`` instead measures the background as the annulus 25th-percentile
    (the emission FLOOR between neighbours) and the spread from the lower half of
    the annulus (1.4826*MAD of pixels <= the annulus median), so a single bright
    neighbour cannot inflate the denominator.  This lifts genuine faint saturated
    stars (cloudc: prominence median 7.1->16.6, min 2.3->6.0) while diffuse
    emission stays low.  Pair with a field-lowered ``seed_core_min``.

    Distinguishes a genuine saturated STAR (compact bright core + bright PSF
    wings) from a DQ-SATURATED patch of bright EXTENDED EMISSION (no compact
    core; wings ~ local background).  MIRI F770W (and other MIRI broadbands)
    saturate the detector on the Sickle's bright nebulosity, so the DQ plane
    grows many non-stellar saturated components; fitting each as a PSF point
    source produces phantom bright stars that over-subtract the data (deep
    negative residual pits) and show up in the display model.

    The core/annulus radii are scaled to the saturated footprint so the metric
    survives deeply-saturated stars whose ENTIRE core is zeroed (NaN-variance
    pixels are set to 0 upstream): a fixed r=4-10 annulus would sit inside such
    a star's zeroed core and report ~0 prominence, dropping the brightest real
    stars.  Sampling the core just OUTSIDE the saturated footprint catches the
    bright PSF wing ring instead.

    Returns ``(prominence, core)`` where ``core`` is the brightest data value in
    the wing ring (an ABSOLUTE brightness, not background-relative).  Both are
    NaN when the metric cannot be measured (too close to an edge, too few finite
    annulus pixels) -- callers treat NaN as "keep" so a real star is never
    dropped on an inability to measure it.

    Two criteria are needed because they fail on different phantoms:
      * prominence  -- (core-med)/MAD; drops DIFFUSE extended-emission saturation
        (the bulk, ~50/frame).  But a small COMPACT bump on SMOOTH emission has a
        tiny annulus MAD, so a modest absolute excess still scores high (12-55).
      * core (absolute) -- drops those compact bumps: a real saturated star's
        wing ring is intrinsically bright (>=~1191 on F770W; phantom bumps ~800).

    Calibrated on F770W Sickle o002: real hand-selected saturated stars score
    prominence >=15 (median ~130) AND core >=1191 (median ~4700); phantoms score
    prominence ~1-3 (diffuse) or have core ~800 (compact bumps).
    """
    y, x = com
    # com can map to NaN near a tile edge (sickle F1500W o002 exp00003);
    # unmeasurable -> NaN so the gate KEEPS it instead of crashing on int(NaN).
    if not (np.isfinite(x) and np.isfinite(y)):
        return np.nan, np.nan
    xi, yi = int(round(float(x))), int(round(float(y)))
    ny, nx = data.shape
    r_sat = max(2.0, np.sqrt(max(int(sat_area or 0), 1) / np.pi))
    r_core = r_sat + 3.0       # bright PSF-wing ring just outside the sat core
    r_in = r_sat + 5.0         # background annulus, beyond the wing ring
    r_out = r_sat + 15.0
    pad = int(np.ceil(r_out)) + 1
    if not (pad < xi < nx - pad and pad < yi < ny - pad):
        return np.nan, np.nan
    yy, xx = np.mgrid[yi - pad:yi + pad + 1, xi - pad:xi + pad + 1]
    r = np.hypot(xx - xi, yy - yi)
    sub = data[yi - pad:yi + pad + 1, xi - pad:xi + pad + 1]
    # exclude exactly-zero pixels: those are the zeroed (unrecoverable) sat core
    cm = (r <= r_core) & np.isfinite(sub) & (sub != 0)
    am = (r >= r_in) & (r <= r_out) & np.isfinite(sub) & (sub != 0)
    if cm.sum() < 3 or am.sum() < 10:
        return np.nan, np.nan
    core = float(np.nanmax(sub[cm]))
    a = sub[am]
    if robust:
        # emission FLOOR (between neighbours) + lower-half robust spread, so a
        # bright neighbour / structured emission in the annulus cannot inflate
        # the denominator and crush a real faint saturated star's prominence.
        bg = np.percentile(a, 25)
        lower = a[a <= np.median(a)]
        spread = (1.4826 * np.median(np.abs(lower - np.median(lower)))
                  if lower.size > 5 else np.std(a))
        if not (spread > 0):
            return np.nan, core
        return (core - bg) / spread, core
    med = np.median(a)
    mad = np.median(np.abs(a - med)) * 1.4826
    if not (mad > 0):
        return np.nan, core
    return (core - med) / mad, core


def _seed_concentration(data, com, sat_area=None):
    """Concentration of a saturated-star seed = core peak / median just OUTSIDE
    the saturated core, measured on the deep coadd.  Radii scale to the
    saturated footprint (like _seed_prominence).

    Separates a real (saturated) STAR -- a point source whose PSF falls steeply
    once you pass the (possibly large, clipped) saturated core -- from a bright
    EXTENDED EMISSION KNOT, whose profile stays flat across the same radii.

    CRITICAL: the radii MUST scale with the saturated footprint.  A fixed
    r=3-6px annulus sits INSIDE the clipped plateau of a MASSIVE saturated star
    (e.g. a 478-px core, R~12px), giving peak/median ~2 -- indistinguishable
    from a flat knot -- which wrongly DROPS the brightest real stars (sickle
    F770W o002 star at 17:46:17.515 scored 2.3 at fixed radii, 24.6 adaptive).
    With ``sat_area`` the core peak is taken within r<=Rsat+1.5 and the
    comparison annulus at Rsat+3..Rsat+8, i.e. always just outside the core.

    Calibrated on F770W Sickle o002 (adaptive): real saturated stars score
    >=1.6 (median ~12, big ones 6-25); the flattest emission knots ~1.0.
    Returns NaN when unmeasurable (near edge, core entirely zeroed) -> callers
    treat NaN as KEEP so a real star is never dropped on inability to measure.
    """
    y, x = com
    # com can map to NaN near a tile edge; unmeasurable -> NaN so the gate KEEPS
    # it (NaN=keep) instead of crashing on int(NaN).
    if not (np.isfinite(x) and np.isfinite(y)):
        return np.nan
    xi, yi = int(round(float(x))), int(round(float(y)))
    ny, nx = data.shape
    r_sat = max(2.0, np.sqrt(max(int(sat_area or 0), 1) / np.pi))
    # legacy fixed behaviour when no footprint given (Rsat clamps to 2 -> r_core
    # 3.5, ring 5-10): kept for any caller that omits sat_area.
    r_core = r_sat + 1.5
    r_in = r_sat + 3.0
    r_out = r_sat + 8.0
    pad = int(np.ceil(r_out)) + 2
    if not (pad < xi < nx - pad and pad < yi < ny - pad):
        return np.nan
    yy, xx = np.mgrid[yi - pad:yi + pad + 1, xi - pad:xi + pad + 1]
    r = np.hypot(xx - xi, yy - yi)
    sub = data[yi - pad:yi + pad + 1, xi - pad:xi + pad + 1]
    cen = (r <= r_core) & np.isfinite(sub) & (sub != 0)
    ring = (r >= r_in) & (r <= r_out) & np.isfinite(sub) & (sub != 0)
    if cen.sum() < 1 or ring.sum() < 5:
        return np.nan
    peak = float(np.nanmax(sub[cen]))
    mid = float(np.nanmedian(sub[ring]))
    if not (mid > 0):
        return np.nan
    return peak / mid


def satstar_implied_peak(flux, psf_model, x_fit, y_fit):
    """Peak pixel value the fitted satstar model implies at its own position.

    A saturated star's model must, at minimum, reach the level at which the
    filter saturates -- otherwise the "saturated star" cannot be saturated.
    Evaluated by setting the fitted (flux, x_0, y_0) on a copy of the fit PSF
    and sampling it at its centre.  Returns NaN on any failure (gate then
    stays out of the way)."""
    try:
        m = psf_model.copy()
        m.flux = float(flux)
        m.x_0 = float(x_fit)
        m.y_0 = float(y_fit)
        return float(m(float(x_fit), float(y_fit)))
    except Exception:
        return np.nan


def accept_satstar_fit(*, result_is_none, fluxerr, snr, flux, qfit,
                       sidelobe_resid_sigma, ssr_ratio, is_miri,
                       qfit_max_keep, sidelobe_min_keep, ssr_ratio_max_keep,
                       snr_min_keep, ssr_trust_snr=10.0):
    """Decide whether a fitted saturated-star candidate is accepted.

    Pure predicate factored out of ``get_saturated_stars`` so the keep-logic is
    unit-testable (see tests/test_satstar_accept_gate.py).  Behaviour is
    IDENTICAL to the former inline expressions.

    The ssr_ratio gate is the subtle one: it is unreliable for bright saturated
    stars (STPSF wing-amplitude mismatch pushes ssr_ratio>1 even for excellent
    fits with qfit<1, snr>>10), so it is DROPPED for MIRI entirely and, for
    NIRCam, applied ONLY to low-confidence fits.  A high-snr (> ``ssr_trust_snr``)
    good-qfit fit is trusted regardless of ssr_ratio -- otherwise real
    must-detect bright stars get silently deleted from the satstar catalog and
    linger in the residual.  The white-point/no-source failure ssr was built to
    catch had snr~2, qfit=27, so the snr and qfit gates already reject it.
    """
    if result_is_none or not np.isfinite(fluxerr):
        return False
    if not (snr > snr_min_keep) or not (flux > 0):
        return False
    if is_miri:
        # MIRI: ssr dropped; require a finite POSITIVE qfit below the cap.
        return bool(np.isfinite(qfit) and 0.0 < qfit < qfit_max_keep
                    and (not np.isfinite(sidelobe_resid_sigma)
                         or sidelobe_resid_sigma > sidelobe_min_keep))
    # NIRCam
    if np.isfinite(qfit) and not (qfit < qfit_max_keep):
        return False
    if (np.isfinite(sidelobe_resid_sigma)
            and not (sidelobe_resid_sigma > sidelobe_min_keep)):
        return False
    ssr_trustworthy = (np.isfinite(snr) and snr > ssr_trust_snr
                       and np.isfinite(qfit) and qfit < qfit_max_keep)
    if ssr_trustworthy:
        return True
    return bool((not np.isfinite(ssr_ratio)) or (ssr_ratio < ssr_ratio_max_keep))


def is_fake_bright(model_peak, local_peak, *, model_min=1.0e4, localpk_max=3.5e3,
                   has_saturated_core=False):
    """Pure predicate: is a satstar fit a FAKE bright star on faint emission?

    The pathology (2526 cloud-c filament, sickle phantoms): a satstar is fit with
    a HUGE amplitude (model peak 1e4-6e5) at a position where the image is faint,
    smooth extended emission with NO compact source -- gouging a bright fake star
    (and a NaN/deep-negative pit in the residual) where there is none.

    Two signals, both needed to be field-general.  An ABSOLUTE local-peak cut
    alone is ambiguous across fields: a real saturated star in a faint field can
    have a local peak of ~2000 while a fake in a bright field reaches ~2300.

      * ``model_peak > model_min`` AND ``local_peak < localpk_max`` -- the fit
        claims a very bright source the local image cannot support.
      * ``not has_saturated_core`` -- a GENUINE saturated star has an
        unrecoverable NaN (DO_NOT_USE) core in the per-frame SCI; a fake sits on
        FINITE smooth emission (MIRI's DQ-SATURATED flag there is ~99% spurious).
        So any fit with a genuine NaN core nearby is a real star and is EXEMPT
        from the fake cut regardless of how bright its model is -- this is what
        protects faint-field saturated stars (2526 SAT-faint: NaN core, local
        peak 2065) while still killing fakes (2526 FAKE: finite core, peak ~400).

    Returns False when inputs are non-finite or thresholds are disabled (<=0),
    so an unmeasurable fit is never dropped as fake.
    """
    if has_saturated_core:
        return False
    if not (model_min and model_min > 0 and localpk_max and localpk_max > 0):
        return False
    if not (np.isfinite(model_peak) and np.isfinite(local_peak)):
        return False
    return bool(model_peak > model_min and local_peak < localpk_max)


def is_bright_flux_phantom(flux, flux_init, ssr_ratio, *, flux_floor=1.0e5,
                           ssr_max=50.0, ratio_max=50.0):
    """Pure predicate: is a VERY BRIGHT satstar fit a spurious super-bright phantom
    on saturated extended emission?

    The pathology (W51 F770W, and any MIRI field where bright nebulosity saturates
    the detector): real stars and pure-emission knots saturate into ONE connected
    ~10^5-px DQ-SATURATED blob, so every PRE-fit metric fails -- an emission knot is
    a compact bright peak that the seed gate scores as MORE stellar than a genuine
    saturated star whose own core is zeroed (prominence/core/conc/data-floor/NaN-
    core/morphology all rank the phantom >= the real star; W51 F770W).  The
    two signals that DO separate them are POST-fit, and only for very bright fits
    (the ``flux_floor`` precondition protects genuine deeply-
    saturated stars whose faint wing-seed gives a large extrapolation ratio, e.g. a
    real spiky star at flux 2e4 with flux/flux_init=61):

      * ``ssr_ratio > ssr_max`` -- the model leaves a badly STRUCTURED residual
        (model-on-emission: the PSF has no counterpart in the flat data; W51 SPUR1
        ssr=139 vs a real bright star ssr=12).
      * ``flux / flux_init > ratio_max`` -- the fit EXTRAPOLATED an enormous flux
        from a faint seed (W51 SPUR2: flux_init 6677 -> flux_fit 7.0e6, 1054x).

    Requires ``flux > flux_floor`` AND (bad ssr OR bad ratio).  On W51
    F770W it flags 7/153 satstars, all confirmed emission phantoms by eye, zero real-
    star false drops (the user's real well-fit bright star: ssr=12, ratio=14 ->
    kept).  Thresholds are F770W-surface-brightness-calibrated; ``flux_floor`` is
    field/filter dependent -> override per run (MIRI_SATSTAR_PHANTOM_*).  Returns
    False when disabled (flux_floor<=0) or inputs non-finite, so a fit is never
    dropped on an inability to measure it.  See project_miri_partialsat_divot /
    the W51 F770W spurious-super-bright investigation.
    """
    if not (flux_floor and flux_floor > 0):
        return False
    if not (np.isfinite(flux) and flux > flux_floor):
        return False
    bad_ssr = (ssr_max and ssr_max > 0 and np.isfinite(ssr_ratio)
               and ssr_ratio > ssr_max)
    ratio = (flux / flux_init) if (np.isfinite(flux_init) and flux_init > 0) else np.nan
    bad_ratio = (ratio_max and ratio_max > 0 and np.isfinite(ratio)
                 and ratio > ratio_max)
    return bool(bad_ssr or bad_ratio)


def is_small_radius_emission_phantom(prom_small, core_small, *,
                                     prom_min=8.0, core_min=1000.0):
    """Pure predicate: is a fit an extended-emission phantom by its SMALL-fixed-
    radius prominence/core (neighbour-robust, independent of a spuriously large
    DQ-SATURATED sat_area)?

    The sat_area-scaled prominence is required for genuinely huge saturated stars
    (their core is zeroed to ~22px; a small ring sits inside it -> NaN -> kept),
    but on a FAKE the equally-large spurious footprint makes the scaled ring reach
    a NEIGHBOURING real star and inflates prominence past the cut (2526 FAKE-1:
    0.9 at r~11px vs 49 at r~22px).  Measuring at a small FIXED radius separates
    them: a fake reads low, a normal star reads high, and a huge real star reads
    NaN (zeroed core).  Reject only when the small-radius value is FINITE and
    below threshold (NaN -> not a phantom -> kept).
    """
    if (prom_min and prom_min > 0 and np.isfinite(prom_small)
            and prom_small < prom_min):
        return True
    if (core_min and core_min > 0 and np.isfinite(core_small)
            and core_small < core_min):
        return True
    return False


def flattop_satstar_model(model_image, data_bg_sub, plateau_frac=0.15,
                          core_mask=None):
    """Replace a saturated-star PSF model by the DATA over its flat-topped core.

    STPSF is sharply PEAKED, but a charge-bled saturated core is a flat-topped
    PLATEAU.  Subtracting ``amp*PSF`` therefore UNDER-subtracts the core (a
    bright ring at r~3px; cloudc F770W "every saturated-core star undersubtracted")
    and, when the amplitude is pushed up to clear the core, OVER-subtracts it (a
    central divot / negative pit).  Over the plateau footprint the model is
    instead set to the (background-subtracted) DATA itself, so ``data - model``
    -> ~0 there -- flat, no ring, no divot.  The PSF WINGS are left untouched
    (they are peaked-PSF-correct outside the saturated core).

    Plateau footprint (on the cutout):
      * NaN core        -- data saturated/masked; keep the PSF (only estimate
                          available; those pixels are masked downstream anyway).
      * ``core_mask``    -- the geometric core+shoulder region (a radius from the
                          fit centre scaled by the saturated footprint + PSF
                          FWHM).  This is what actually covers the under-sub RING:
                          the pipeline's peak-cap keeps the model peak AT the
                          coadd-core level, so ``model>data`` never fires in the
                          core and the shoulder ring sits just below
                          ``plateau_frac*peak`` -- a purely amplitude-based mask
                          misses it.  The geometric mask is amplitude-independent.
      * model > data     -- the PSF over-predicts; capping to data prevents the
                          over-subtraction pit (a global guard, also in the wings).
      * data > frac*peak -- the bright plateau (kept as a floor when no core_mask).

    Parameters
    ----------
    model_image : ndarray
        Rendered ``amp*PSF`` model (>=0), cutout-sized.
    data_bg_sub : ndarray
        Background-subtracted data on the SAME cutout (``cutout_fit``); NaN in
        the saturated core.
    plateau_frac : float
        Bright-plateau threshold as a fraction of the finite-data peak.
    core_mask : ndarray of bool, optional
        Geometric core+shoulder footprint (same shape).  Inside it, finite data
        is subtracted flat.  When None, only the amplitude-based terms apply
        (used by the unit tests / synthetic flat cores).

    Returns
    -------
    ndarray
        Flat-topped model (>=0), same shape.  If ``data_bg_sub`` has no finite
        pixel (a fully-saturated core with nothing to subtract) the input model
        is returned unchanged, so the caller's peaked-PSF behaviour is preserved.
    """
    db = np.asarray(data_bg_sub, dtype=float)
    mpsf = np.asarray(model_image, dtype=float)
    finite = np.isfinite(db)
    if not finite.any():
        return model_image
    peak = float(np.max(db[finite]))
    if not (np.isfinite(peak) and peak > 0):
        return model_image
    # NaN core / geometric core+shoulder / model-over-data / bright plateau all
    # get flat-topped; NaN comparisons resolve False, so ``~finite`` covers the
    # saturated core and ``core_mask`` covers the under-sub RING.
    plateau = (~finite) | (mpsf > db) | (db > plateau_frac * peak)
    if core_mask is not None:
        plateau = plateau | np.asarray(core_mask, dtype=bool)
    # In the plateau use the DATA where it exists (subtract it flat); keep the
    # PSF in the NaN core (no data to subtract) and everywhere outside.
    out = np.where(plateau & finite, db, mpsf)
    return np.maximum(out, 0)


def get_saturated_stars(fitsdata, path_prefix='/orange/adamginsburg/jwst/w51/psfs/', pad=81, size=None, min_sep_from_edge=5, edge_npix=10000, mask_buffer=2, adaptive_mask_buffer_scale=True, adaptive_bkg_annulus=True, plot=True, rindsz=3, use_merged_psf_for_merged=False, outside_star_pixels=None, outside_star_fit_box=512, forced_grid_search_radius=5, satstar_central_downweight_sigma=0.0, flux_overrides=None, flux_drops=None, oversub_clamp_percentile=10.0, seed_prominence_min=8.0, seed_core_min=1000.0, seed_conc_min=1.3, seed_prominence_robust=False, seed_oversub_ratio=3.0, seed_fake_model_min=1.0e4, seed_fake_localpk_max=3.5e3, seed_gate_image=None, seed_gate_wcs=None, zeroframe=None, zeroframe_deblend=False, zeroframe_group0_saturated=None, zeroframe_first_frame=None, zeroframe_cal_offset=None, zeroframe_flat=None, deblend_daophot_xy=None, deblend_confirm_xy=None, sat_data_floor=None, satstar_severity_floor=None, phantom_flux_floor=0.0, phantom_ssr_max=50.0, phantom_ratio_max=50.0, partner_sky=None, sibling_sky=None,
                        adaptive_fit_shape=False, adaptive_fit_scale=2.83, adaptive_fit_margin=17.0, adaptive_fit_min=21):
    # ``flux_drops``: optional list of SkyCoord.  An out-of-field (forced) source
    # whose seed sky position matches a drop within ~1.0" is SKIPPED entirely
    # (not fit, not contributed): cross-frame reconciliation found no trustworthy
    # reference for it (single detector, spikes never in FOV -> unfittable), so
    # contributing any model would over-add a fake background.
    # ``flux_overrides``: optional list of (SkyCoord, flux) pairs.  An out-of-field
    # (forced) source whose seed sky position matches an override within ~0.2" uses
    # that fixed flux instead of fitting -- the cross-frame reconciliation
    # (reconcile_outside_fov_satstar_fluxes) supplies the nearest-detector flux so a
    # far frame (which would fit the spike-less corner badly) renders the correct
    # amplitude.  See run_manual_pipeline.
    """
    Detect and PSF-fit saturated sources in a JWST image.

    This routine identifies connected saturated-pixel regions using the ``DQ``
    extension, excludes large edge-associated saturated structures, and then
    fits one source per remaining region with ``PSFPhotometry``.  Fits are
    performed on local cutouts with saturated pixels masked, and accepted
    results are stacked into a single output table.

    Parameters
    ----------
    fitsdata : astropy.io.fits.HDUList
        Open FITS HDU list containing at least ``SCI``, ``DQ``, and
        ``VAR_POISSON`` extensions.
    path_prefix : str, optional
        Directory used to load or cache PSF grid files.
    pad : int, optional
        Half-size (pixels) of the square cutout centered on each saturated
        source.
    size : int or tuple, optional
        Fit shape passed to ``PSFPhotometry``.
    min_sep_from_edge : int, optional
        Number of dilation iterations used to mask around large edge-saturated
        regions.
    edge_npix : int, optional
        Minimum saturated-pixel area used to classify a region as an edge
        source to be excluded.
    mask_buffer : int, optional
        Minimum dilation iterations applied to saturated masks before fitting.
        Default changed from 1 → 2; synthetic recovery tests show this reduces
        flux bias from ~6 % to ~3 % by excluding more of the non-linear
        transition zone at the saturation boundary.
    adaptive_mask_buffer_scale : bool, optional
        If ``True`` (default), scale the mask buffer with the size of the
        saturated region so that deeply saturated (bright) sources receive a
        larger buffer.  ``mask_buffer`` acts as the minimum.  See
        ``compute_adaptive_mask_buffer`` for the scaling formula.
    adaptive_bkg_annulus : bool, optional
        If ``True`` (default), scale the background annulus radii with the
        saturation area so that deeply saturated sources use a wider annulus
        (avoiding PSF wing contamination) while marginally saturated sources
        use the standard narrow annulus (15, 30).  See
        ``compute_adaptive_bkg_annulus`` for the calibration.
    plot : bool, optional
        If ``True``, display per-source diagnostic plots (cutout, model,
        residual, mask, thresholded model).
    rindsz : int, optional
        Reserved/legacy parameter; currently unused.
    use_merged_psf_for_merged : bool, optional
        If ``True`` and a merged PSF grid file exists, use it for merged
        mosaics.  Default is ``False`` to prefer detector-specific WebbPSF
        grids for individual frame fitting.

    Returns
    -------
    astropy.table.Table or None
        Stacked table of accepted saturated-source fits, or ``None`` if no
        valid sources are found.  Typical columns include fit parameters such
        as ``x_fit``, ``y_fit``, ``flux_fit``, uncertainties, and derived
        ``xcentroid``, ``ycentroid``, and ``skycoord_fit``.

    Notes
    -----
    - Requires ``STPSF_PATH`` to be defined before this module is imported.
    - Source acceptance currently requires finite flux uncertainty,
      ``snr > 1``, and positive fitted flux.
    - Large contiguous saturated edge structures are removed prior to fitting.
    """
    header = fitsdata[0].header
    data = fitsdata['SCI'].data
    assert data is not None

    # Per-run seed-gate overrides (env).  The seed_core_min=1000 / prom_min=8
    # defaults are F770W-Sickle-calibrated; emission-rich fields with fainter
    # saturated stars (cloudc 2526 F770W: real wing-ring cores 300-760, dropped
    # by core<1000) need a lower core floor + the neighbour-robust prominence
    # (MIRI_SATSTAR_SEED_PROM_ROBUST) so the annulus MAD inflated by neighbouring
    # stars/emission does not crush a real faint saturated star below the gate.
    # Defaults preserve the prior behaviour; set per-field in the launcher.
    # See project_cloudc_f770w_satstar_gate_miscalib.
    _env_core = os.environ.get('MIRI_SATSTAR_SEED_CORE_MIN')
    if _env_core is not None:
        seed_core_min = float(_env_core)
    _env_prom = os.environ.get('MIRI_SATSTAR_SEED_PROM_MIN')
    if _env_prom is not None:
        seed_prominence_min = float(_env_prom)
    _env_conc = os.environ.get('MIRI_SATSTAR_SEED_CONC_MIN')
    if _env_conc is not None:
        seed_conc_min = float(_env_conc)
    _env_robust = os.environ.get('MIRI_SATSTAR_SEED_PROM_ROBUST')
    if _env_robust is not None:
        seed_prominence_robust = bool(int(_env_robust))
    # Post-fit BRIGHT-PHANTOM gate (env).  Rejects spurious super-bright satstars
    # on saturated extended emission that evade every pre-fit gate (W51 F770W).
    # OFF by default (flux_floor=0); F770W-calibrated floor 1e5 / ssr 50 / ratio 50
    # set in the launcher.  See is_bright_flux_phantom.
    _env_pff = os.environ.get('MIRI_SATSTAR_PHANTOM_FLUX_FLOOR')
    if _env_pff is not None:
        phantom_flux_floor = float(_env_pff)
    _env_pssr = os.environ.get('MIRI_SATSTAR_PHANTOM_SSR_MAX')
    if _env_pssr is not None:
        phantom_ssr_max = float(_env_pssr)
    _env_prat = os.environ.get('MIRI_SATSTAR_PHANTOM_RATIO_MAX')
    if _env_prat is not None:
        phantom_ratio_max = float(_env_prat)

    # FLAT-TOPPED SATURATED-CORE MODEL (env, MIRI).  When enabled, an accepted
    # in-FOV satstar's model is replaced INSIDE its flat-topped plateau by the
    # (bg-subtracted) data, so the residual there -> ~0 (no under-sub ring, no
    # over-sub divot).  OFF by default; launcher opts in with MIRI_SATSTAR_FLATTOP=1.
    # plateau_frac tunes the bright-plateau threshold (fraction of data peak).
    # See flattop_satstar_model + the accept block below.
    _env_ft = os.environ.get('MIRI_SATSTAR_FLATTOP')
    satstar_flattop = bool(int(_env_ft)) if _env_ft is not None else False
    _env_ftf = os.environ.get('MIRI_SATSTAR_FLATTOP_PLATEAU_FRAC')
    satstar_flattop_frac = float(_env_ftf) if _env_ftf is not None else 0.15
    if satstar_flattop:
        print(f"[flat-top cfg] MIRI flat-topped saturated cores ENABLED "
              f"(frac={satstar_flattop_frac})", flush=True)

    # nan_to_num data to avoid fitting NaNs
    data[np.isnan(fitsdata['VAR_POISSON'].data)] = 0
    dq = fitsdata['DQ'].data
    full_model_image = np.zeros_like(data, dtype=float)

    # MIRI: fold saturated diffraction-spike satellites into the core so a
    # bright star is ONE component (not a hex of spike-tip duplicates).  Gated
    # by MIRI_SATSTAR_SPIKE_MERGE (gap px, default 3) + ..._RATIO (default 3.0).
    # NIRCam keeps legacy connectivity labeling (gap=0).
    _spike_gap = (int(os.environ.get('MIRI_SATSTAR_SPIKE_MERGE', 3))
                  if header['INSTRUME'].lower() == 'miri' else 0)
    _spike_ratio = float(os.environ.get('MIRI_SATSTAR_SPIKE_MERGE_RATIO', 3.0))
    _readout_floor = satstar_readout_data_floor(
        header, fitsdata['SCI'].header.get('PHOTMJSR', header.get('PHOTMJSR')))
    _floor_band = _satstar_floor_band(header)
    _warn_unlisted_floor_band(_floor_band)
    _sat_floor = _resolve_satstar_data_floor(_floor_band,
                                             explicit=sat_data_floor,
                                             readout_floor=_readout_floor)
    if _readout_floor is not None and _sat_floor == _readout_floor:
        print(f"Saturated starfinding: data floor {_sat_floor:.0f} MJy/sr from the "
              f"readout (table "
              f"{_SATSTAR_DATA_FLOOR.get(_floor_band, 0.0):g})",
              flush=True)
    _sev_floor = _resolve_satstar_severity_floor(_floor_band,
                                                 explicit=satstar_severity_floor)
    _partner_xy = None
    _sibling_xy = None
    if ((partner_sky is not None and len(partner_sky))
            or (sibling_sky is not None and len(sibling_sky))):
        try:
            _pw = frame_wcs(fitsdata)
        except Exception as _pex:
            print(f"WARNING: seed WCS unavailable: "
                  f"{type(_pex).__name__}: {_pex}", flush=True)
            _pw = None
        if _pw is not None:
            if partner_sky is not None and len(partner_sky):
                try:
                    _pxs, _pys = _pw.world_to_pixel(partner_sky)
                    _partner_xy = list(zip(np.atleast_1d(_pxs),
                                           np.atleast_1d(_pys)))
                except Exception as _pex:
                    print(f"WARNING: partner-seed WCS conversion failed: "
                          f"{type(_pex).__name__}: {_pex}", flush=True)
            if sibling_sky is not None and len(sibling_sky):
                try:
                    _sxs, _sys = _pw.world_to_pixel(sibling_sky)
                    _sibling_xy = list(zip(np.atleast_1d(_sxs),
                                           np.atleast_1d(_sys)))
                except Exception as _sex:
                    print(f"WARNING: sibling-seed WCS conversion failed: "
                          f"{type(_sex).__name__}: {_sex}", flush=True)
    _severity_drops = []
    saturated, sources, coms, _seed_kinds = find_saturated_stars(
        fitsdata, min_sep_from_edge=min_sep_from_edge, edge_npix=edge_npix,
        spike_merge_gap=_spike_gap, spike_merge_ratio=_spike_ratio,
        sat_data_floor=_sat_floor, severity_floor=_sev_floor,
        partner_xy=_partner_xy, sibling_xy=_sibling_xy,
        severity_drops=_severity_drops,
        seed_require_sat_dq=(_frame_bandpass(header)
                             in satstar_seed_require_sat_dq_filters()))
    # Weakly saturated stars the pre-fit severity gate disowned and no later
    # seeding took back: remove_saturated_stars persists them for the
    # daophot hand-off (severity_drop_table).
    builtins.satstar_severity_dropped = severity_drop_table(
        _severity_drops, saturated, _sev_floor, data_floor=_sat_floor)
    if len(_severity_drops):
        print(f"Saturated starfinding: {len(builtins.satstar_severity_dropped)} "
              f"of {len(_severity_drops)} severity-gate drop(s) were not "
              f"re-seeded (left to the daophot hand-off)", flush=True)

    # Diagnostic flag image (uint8 bitmask), written by remove_saturated_stars:
    #   bit 0 (1) = partly saturated (DQ SATURATED but recoverable / nonlinear,
    #               finite variance)
    #   bit 1 (2) = totally saturated (unrecoverable: NaN variance -> data zeroed)
    #   bit 2 (4) = pixel INCLUDED in an accepted saturated-star fit (unmasked
    #               within that source's fit window)
    _unrecoverable = np.isnan(fitsdata['VAR_POISSON'].data)
    flag_img = np.zeros(data.shape, dtype=np.uint8)
    flag_img[saturated & ~_unrecoverable] |= 1
    flag_img[saturated & _unrecoverable] |= 2
    # Re-centre on the flux-weighted centroid of the unsaturated wings; the mask
    # centre-of-mass is biased by jump contamination, edge clipping and merged
    # neighbours.  Exception: the NIRCam position lock keeps the raw mask
    # centre-of-mass, because that is stable across frames (~0.13") while the
    # refined one follows this frame's saturation extent and wanders ~0.6" --
    # the lock needs a consistent seed, not a per-frame-accurate one.
    # NIRCAM_SATSTAR_LOCK_MIN_AREA_ARCSEC2 limits the lock to large cores
    # (nircam_lock_min_area_px); smaller ones take the refined seed and the
    # bounded fit below.
    _lock_pos = bool(int(os.environ.get('NIRCAM_SATSTAR_LOCK_POS', 0)))
    _lock_min_px = nircam_lock_min_area_px(fitsdata) if _lock_pos else 0.0
    # the core the refinement centres on: outlier / bad-pixel NaN variance
    # left out (SATSTAR_SEED_CORE_DQ, #1098)
    _seed_core = seed_saturation_core(
        _unrecoverable,
        fitsdata['DQ'].data if 'DQ' in [h.name for h in fitsdata] else None)
    if not _lock_pos:
        coms = _refine_coms_by_data(coms, data, sources, unrecoverable=_seed_core)
    elif _lock_min_px > 0 and len(coms):
        coms, _n_locked = _lock_gated_coms(coms, data, sources, saturated,
                                           _lock_min_px,
                                           unrecoverable=_seed_core)
        print(f"NIRCam-ext: position lock limited to sat_area >= "
              f"{_lock_min_px:.0f} px ({_n_locked} of {len(coms)} components); "
              f"the rest use the refined seed", flush=True)

    # Precompute sat_area per labeled component so we can order in-FOV
    # source_records brightest-first for iterative-subtraction fitting
    # (see ``data_working`` setup + post-accept subtraction below).
    if sources.size and sources.max() > 0:
        _sizes_by_label = sum_labels(saturated, sources,
                                     np.arange(int(sources.max())) + 1)
    else:
        _sizes_by_label = np.array([], dtype=float)

    # ZEROFRAME DEBLEND (opt-in): when a frame-zero image is supplied, expand a
    # single merged-saturated component into one seed PER STAR.  In crowded GC
    # fields (gc2211) bright stars' saturated cores TOUCH and label as one
    # component, so the single bbox centroid lands BETWEEN two stars.  The
    # ZEROFRAME (raw first read, saturates ~Ngroup higher) resolves the cores; see
    # satstar_deblend.build_deblended_source_records.  When ``zeroframe is None``
    # this block is skipped and the behaviour is identical to before (one seed per
    # component at its refined centroid).
    _deblend_big_grid = None
    _dbl_stats = None
    if zeroframe is not None and zeroframe_deblend:
        from .satstar_deblend import build_deblended_source_records
        _inst_repl = 'MIRI' if header['INSTRUME'].lower() == 'miri' else 'NIRCam'
        _, _fwhm_pix_db = get_fwhm(header, instrument_replacement=_inst_repl)
        # PSF veto (#1195, SATSTAR_DEBLEND_PSF_MARGIN, default off): the in-FOV
        # fit grid is read here instead of further down and reused there.
        _dbl_kwargs = {}
        _dbl_margin = satstar_fit_switches()['deblend_psf_margin']
        if _dbl_margin > 0:
            _deblend_big_grid = get_psf(
                header, path_prefix=path_prefix,
                use_merged_psf_for_merged=use_merged_psf_for_merged,
                fov_pixels=_satstar_psf_fov_pixels(header))
            _dbl_stamp = deblend_psf_stamp(_deblend_big_grid)
            if _dbl_stamp is None:
                print("satstar ZEROFRAME deblend: PSF veto needs a gridded PSF; "
                      "running without it", flush=True)
            else:
                _dbl_kwargs = dict(psf_stamp=_dbl_stamp, psf_margin=_dbl_margin)
        _dbl_stats = {}
        source_records = build_deblended_source_records(
            saturated, sources, coms, _sizes_by_label, zeroframe, data,
            _fwhm_pix_db, daophot_xy=deblend_daophot_xy,
            confirm_xy=deblend_confirm_xy, stats=_dbl_stats, **_dbl_kwargs)
        if _dbl_stats.get('n_failed'):
            print(f"satstar ZEROFRAME deblend: {_dbl_stats['n_failed']} "
                  f"component(s) failed and kept their centroid; first: "
                  f"{_dbl_stats['first_error']}", flush=True)
        if _dbl_kwargs:
            print(f"satstar ZEROFRAME deblend: PSF veto (margin "
                  f"{_dbl_margin:g}) by component: "
                  f"{_dbl_stats.get('psf_veto', {})}", flush=True)
        # Inherit each record's PARENT COMPONENT seed kind via its stamped
        # label; the bare 'dqsat' default reported every deblended seed as DQ
        # even when it came from the peak / subfloor / partner logic (#212).
        stamp_seed_kinds(source_records, _seed_kinds)
        print(f"satstar ZEROFRAME deblend: {len(coms)} components -> "
              f"{len(source_records)} star seeds", flush=True)
    else:
        source_records = []
        for ii, com in enumerate(coms):
            sat_area_ii = int(_sizes_by_label[ii]) if ii < len(_sizes_by_label) else 0
            source_records.append({'com': com, 'label': ii + 1,
                                   'forced': False, 'sat_area': sat_area_ii,
                                   'seed_kind': (_seed_kinds[ii]
                                                 if ii < len(_seed_kinds)
                                                 else 'dqsat')})

    # MIRI-only: drop saturated components that are not compact stars.  MIRI
    # broadbands saturate on nebulosity, and fitting each such patch as a point
    # source produced phantom stars with runaway flux that gouged the data.  Two
    # criteria catch two kinds of phantom:
    #   prominence < seed_prominence_min -> diffuse emission (real >=15, fake 1-3)
    #   core < seed_core_min -> compact bumps on smooth emission, where a tiny
    #     annulus MAD inflates the prominence (real >=1200, fake ~800).  In
    #     surface-brightness units; the 1000 default is F770W-calibrated, so
    #     revisit it for other MIRI broadbands (0 disables just this criterion).
    # Measured on the deep coadd when one is given, not this frame: a one-frame
    # noise spike can push a phantom past the threshold in a single frame and the
    # cross-frame merge then keeps it.  Unmeasurable (NaN) is kept.
    _is_miri_gate = (header.get('INSTRUME', '').lower() == 'miri')
    if _is_miri_gate and ((seed_prominence_min and seed_prominence_min > 0)
                          or (seed_core_min and seed_core_min > 0)):
        _frame_wcs = frame_wcs(fitsdata)
        _gate_img = seed_gate_image if seed_gate_image is not None else data
        _use_coadd = seed_gate_image is not None and seed_gate_wcs is not None
        kept_records, n_prom, n_core, n_conc = [], 0, 0, 0
        # Off-footprint guard: an AUTO-detected saturated component whose centroid
        # lands in a BORDER-CONNECTED NaN region of the gate image (off the data
        # footprint, partly off-field) has no data to constrain it -> the PSF fit
        # runs away to a huge flux (brick F2550W: 215k-5.8M) and renders a bright
        # blob hugging the mosaic edge in the model_i2d.  Drop those.  INTERIOR
        # NaN (a saturated star's own zeroed core, surrounded by data) is filled
        # by binary_fill_holes, so it stays inside the footprint and the real star
        # survives.  USER-SEEDED outside-FOV satstars are added later via
        # ``outside_star_pixels`` and never enter this source_records loop, so
        # they are explicitly NOT affected (per user: keep user-seeded off-fp).
        _drop_offfp = int(os.environ.get('MIRI_DROP_OFFFP_SATSTAR', 1))
        _gate_fp = None
        if _drop_offfp:
            from scipy.ndimage import binary_fill_holes as _bfh
            _gate_fp = _bfh(np.isfinite(_gate_img))
        _gh, _gw = _gate_img.shape
        n_offfp = 0
        for rec in source_records:
            cy, cx = rec['com']
            if _use_coadd:
                # map this frame's component centroid onto the coadd grid
                try:
                    sky = _frame_wcs.pixel_to_world(float(cx), float(cy))
                    gx, gy = seed_gate_wcs.world_to_pixel(sky)
                    gate_com = (float(gy), float(gx))
                except Exception:
                    gate_com = rec['com']
            else:
                gate_com = rec['com']
            # drop auto-detected components off the data footprint (border-connected
            # NaN) -- runaway edge satstars; interior saturated cores survive.
            if _gate_fp is not None:
                _gy, _gx = gate_com
                # NaN gate_com == the component's sky maps OFF the coadd grid
                # (world_to_pixel returned NaN) == off-footprint -> drop.
                if not (np.isfinite(_gy) and np.isfinite(_gx)):
                    n_offfp += 1
                    continue
                _gyi = int(round(_gy))
                _gxi = int(round(_gx))
                if (not (0 <= _gyi < _gh and 0 <= _gxi < _gw)
                        or not _gate_fp[_gyi, _gxi]):
                    n_offfp += 1
                    continue
            # cap sat_area so a giant spurious-DQ cluster's prominence radius
            # cannot grow to grab a distant real star (see post-fit gate note).
            _seed_sa = rec.get('sat_area')
            _seed_sa_cap = (min(int(_seed_sa), 1600)
                            if _seed_sa is not None else _seed_sa)
            prom, core = _seed_prominence(_gate_img, gate_com, _seed_sa_cap,
                                          robust=seed_prominence_robust)
            conc = _seed_concentration(_gate_img, gate_com, _seed_sa_cap)
            drop_prom = (seed_prominence_min and seed_prominence_min > 0
                         and np.isfinite(prom) and prom < seed_prominence_min)
            drop_core = (seed_core_min and seed_core_min > 0
                         and np.isfinite(core) and core < seed_core_min)
            drop_conc = (seed_conc_min and seed_conc_min > 0
                         and np.isfinite(conc) and conc < seed_conc_min)
            if drop_prom or drop_core or drop_conc:
                n_prom += int(bool(drop_prom))
                n_core += int(bool(drop_core and not drop_prom))
                n_conc += int(bool(drop_conc and not drop_prom and not drop_core))
            else:
                kept_records.append(rec)
        n_dropped = len(source_records) - len(kept_records)
        if n_dropped:
            _on = 'coadd i2d' if _use_coadd else 'this frame'
            print(f"satstar seed gate (MIRI, on {_on}): dropped {n_dropped} "
                  f"non-stellar saturated components (extended-emission "
                  f"phantoms; {n_prom} by prominence<{seed_prominence_min}, "
                  f"{n_core} by faint-core<{seed_core_min}, {n_conc} by "
                  f"flat-profile/conc<{seed_conc_min}, {n_offfp} off-footprint "
                  f"edge runaways); kept "
                  f"{len(kept_records)} of {len(source_records)}", flush=True)
        source_records = kept_records

    # Sort in-FOV sources by sat_area descending (brightest saturated cores
    # first) so iterative subtraction handles them in brightness order.
    # Without this, two adjacent saturated stars (e.g. Sickle 0310g_00002
    # pair at (555,272)+(560,280), sep=0.61") fit independently against the
    # full data and each absorbs the other's PSF wings → both fluxes ~50-
    # 100% inflated → 2× over-subtraction when models are accumulated.
    # Subtracting the brighter star's PSF before fitting the fainter one
    # removes wing contamination at the cost of one PSF-model evaluation
    # per source.
    # SATSTAR_DEBLEND_ORDER (#1094): the stars of one deblended component share
    # its sat_area, so the sort above leaves them in raster order of their
    # cores.  The stable second key puts the larger cores (and then the
    # unsaturated peaks, order_key 0, in detection order) first.
    sort_source_records(source_records,
                        deblend_order=satstar_fit_switches()['deblend_order'])

    if outside_star_pixels is not None:
        for xy in outside_star_pixels:
            if xy is None:
                continue
            if len(xy) != 2:
                continue
            x_extra, y_extra = float(xy[0]), float(xy[1])
            if np.isfinite(x_extra) and np.isfinite(y_extra):
                source_records.append({'com': (y_extra, x_extra),
                                       'label': None, 'forced': True,
                                       'sat_area': None})

    nsource = len(source_records)

    # Deblended seeds of one SAT component share its label
    # (build_deblended_source_records).  The recovered-core cap splits the
    # component between them (nearest_seed_cell).
    _seeds_by_label = {}
    for _jj, _rec in enumerate(source_records):
        _c = _rec.get('com')
        if (_rec.get('forced') or _rec.get('label') is None or _c is None
                or not (np.isfinite(_c[0]) and np.isfinite(_c[1]))):
            continue
        _seeds_by_label.setdefault(_rec['label'], []).append(
            (_jj, float(_c[0]), float(_c[1])))

    # ZEROFRAME-ANCHORED FIT DATA (2026-07-10): when the ramp first read is
    # available, replace the clipped/NaN/charge-inflated DQ-SATURATED rim with
    # its group-0 truth (R * group0, self-calibrated per frame -- see
    # zeroframe_recover_saturated) BEFORE fitting.  For marginally saturated
    # stars (SW mag ~12-15.5) group-0 is unsaturated across most of the core,
    # so the amplitude is anchored by real profile pixels instead of a
    # wing-only extrapolation -- the wing extrapolation left those stars
    # 0.5-3.6 mag too faint (or, unreplaced, kept clipped daophot fluxes),
    # producing the unphysical red jog / gap / split clouds at the CMD
    # saturation boundary.  Only the group-0-SATURATED deep core stays
    # unmeasurable: ``zf_deep_core`` replaces the full any-group blob in the
    # fit mask below.  No zeroframe (or no usable R) -> zf_deep_core = None,
    # behaviour unchanged.
    zf_deep_core = None
    # rewrite - crf at the ZEROFRAME-rewritten pixels (0 elsewhere) when
    # SATSTAR_OBS_PK_FROM_CRF is on; see zeroframe_fit_anchor.
    _zf_rewrite_delta = None
    # Which treatment the frame got (#681); recorded in the per-source
    # zf_* columns and, through builtins, in the SATZF* header keywords.
    _rim = None
    _zf_prov = zeroframe_default_provenance()
    if zeroframe is not None:
        _dqarr_zf = (fitsdata['DQ'].data
                     if 'DQ' in [h.name for h in fitsdata] else None)
        data, zf_deep_core, _rim, _zf_rewrite_delta = zeroframe_fit_anchor(
            data, _dqarr_zf, zeroframe,
            group0_saturated=zeroframe_group0_saturated,
            first_frame=zeroframe_first_frame,
            cal_offset=zeroframe_cal_offset,
            flat=zeroframe_flat, provenance=_zf_prov,
            R_header=zeroframe_header_R(
                header, fitsdata['SCI'].header.get(
                    'PHOTMJSR', header.get('PHOTMJSR'))))
    # The mask (zf_deep_core is not None) decides zf_fit, not the anchor's report.
    zeroframe_reconcile_provenance(_zf_prov, zf_deep_core, _rim)
    builtins.satstar_zf_provenance = _zf_prov

    # Fit-quality switches (issue #972), read once per frame.
    _fit_switches = satstar_fit_switches()
    if (_env_switch('SATSTAR_QFIT_LOCAL_GATE', False)
            and not _fit_switches['qfit_local_gate']):
        print("WARNING satstar: SATSTAR_QFIT_LOCAL_GATE is on but "
              "SATSTAR_QFIT_LOCAL_R <= 0; the fit-quality gate keeps the box "
              "qfit", flush=True)

    # Working copy of the data that gets per-source PSF models subtracted
    # after each accepted fit, so subsequent fits see a cleaner field.
    # ``data`` itself is preserved for the final ``data - full_model_image``
    # residual and for downstream callers that read it.
    data_working = data.astype(float, copy=True)

    # Per-pixel 1-sigma uncertainty for INVERSE-VARIANCE weighting of the
    # satstar PSF fit.  Without it (error=None) PSFPhotometry weights every
    # pixel equally, so the linear-LSQ amplitude f = sum(d*p)/sum(p^2) is
    # dominated by the bright inner-wing / first-sidelobe pixels (large p).
    # That set the amplitude too high and over-subtracted the fainter SECOND
    # sidelobes (negative ~-17 MJy/sr rings seen on sickle pillar satstars,
    # 2026-06-09).  Inverse-variance weighting (w = 1/ERR^2) down-weights the
    # high-Poisson-noise bright pixels and up-weights the low-noise faint
    # sidelobes/outer wings, so the fit matches the full PSF shape instead of
    # just the bright core, removing the amplitude overshoot.  Non-finite or
    # non-positive ERR (saturated / unrecoverable pixels) is set huge so those
    # pixels carry ~zero weight even if the mask were to miss them.
    err_working = np.array(fitsdata['ERR'].data, dtype=float)
    # recovered rim pixels carry no valid ERR (NaN at SATURATED & DO_NOT_USE
    # px, i.e. no good group, in the crf);
    # assign the ~5% per-pixel scatter of the R calibration so the fit can
    # inverse-variance weight them instead of dropping/inf-weighting.
    if zf_deep_core is not None:
        err_working = zeroframe_rim_error(
            data, err_working, _rim, floor=_fit_switches['rim_badpix'])
    _bad_err = ~np.isfinite(err_working) | (err_working <= 0)
    err_working[_bad_err] = 1e10

    # LW detectors (NRCALONG/NRCBLONG, internally NRCA5/NRCB5) get a larger
    # 1024-px PSF grid for in-FOV satstar fits.  PSF-size-vs-flux study
    # showed fovp512 underestimates bright LW star flux by 50-70%; fovp1024
    # plateaus and matches catalog flux.  SW detectors keep 512 (Sickle
    # subarray data cannot diagnose larger sizes; full-frame fields may
    # need re-evaluation).
    # (the PSF-veto deblend, SATSTAR_DEBLEND_PSF_MARGIN, builds the same grid
    # earlier and it is reused here)
    if _deblend_big_grid is not None:
        big_grid = _deblend_big_grid
    else:
        big_grid = get_psf(header, path_prefix=path_prefix,
                           use_merged_psf_for_merged=use_merged_psf_for_merged,
                           fov_pixels=_satstar_psf_fov_pixels(header))

    # Split fit (satstar_epsf_split_active, #1479): the in-FOV bounded fits
    # take the position from the plain STPSF grid and the flux from big_grid
    # (the hybrid) at that position.  None: every fit uses big_grid alone.
    _split_pos_grid = None
    if satstar_epsf_split_active(header):
        _split_pos_grid = get_psf(header, path_prefix=path_prefix,
                                  use_merged_psf_for_merged=use_merged_psf_for_merged,
                                  fov_pixels=_satstar_psf_fov_pixels(header),
                                  apply_core=False)
        print(f"satstar split fit ({get_filtername(header)}): positions from "
              f"the STPSF grid, fluxes from the hybrid grid at those positions",
              flush=True)
    # Opt-in: the image a split fit subtracts is STPSF x the STPSF fit's flux,
    # not hybrid x the catalog flux (satstar_subtract_stpsf_active).
    _split_subtract_stpsf = (_split_pos_grid is not None
                             and satstar_subtract_stpsf_active(header))
    if _split_subtract_stpsf:
        print(f"satstar split fit ({get_filtername(header)}): subtracting the "
              f"STPSF model at the STPSF fit's flux; catalog fluxes stay the "
              f"hybrid's", flush=True)

    # Large PSF grid for forced (outside-FOV) sources: their diffraction spikes
    # extend ~40" into the FOV — that's 635 px (LW) to 1290 px (SW), much
    # larger than the default fov_pixels=512 grid (256 px radius).  Required
    # whenever any forced source is present; if missing, abort — the small
    # grid silently fails to model off-edge spikes and produces wrong outputs.
    # defined here (before the large-PSF block uses it); re-set identically below
    _is_miri = header['INSTRUME'].lower() == 'miri'
    big_grid_large = None
    forced_sources_present = any(s.get('forced') for s in source_records)
    # 2026-06-20: also load the large (fovp1024, spike-resolving) PSF for MIRI
    # IN-FOV saturated stars, not just forced/off-FOV ones.  A bright saturated
    # star's amplitude is set by its unsaturated 6-pointed DIFFRACTION SPIKES;
    # the small (fovp101) grid omits them, so the masked-core LSQ has nothing to
    # pin the amplitude and under-fits (sickle A/B fit ~10-30x too low).  Fitting
    # the large PSF lets the spikes constrain the amplitude (B->2.7e5, A->~1e6,
    # matching the user's by-eye).  For IN-FOV use we fall back to the small grid
    # if the large file is missing (only forced sources hard-require it).
    if forced_sources_present or _is_miri:
        _inst = header['INSTRUME'].lower()   # 'nircam' or 'miri'
        _det = header['DETECTOR']
        if _det == 'NRCALONG':
            _det = 'NRCA5'
        elif _det == 'NRCBLONG':
            _det = 'NRCB5'
        elif _det.upper() == 'MIRIMAGE':
            _det = 'mirim'
        _filt = get_filtername(header)
        # PSF grid fov_pixels sized so off-FOV diffraction spikes are modelled:
        # NIRCam SW (NRC?1-4) 2048, NIRCam LW (NRC?5) 1024; MIRI (0.11"/px,
        # spikes reach ~40"=364px) 1024.
        if _inst == 'miri':
            _fovp = 1024
        else:
            _is_lw = _det.upper().endswith('5')
            _fovp = 1024 if _is_lw else 2048
        _lg_fn = (f"{path_prefix}/{_inst}_{_det.lower()}_{_filt.lower()}"
                  f"_fovp{_fovp}_samp2_npsf16.fits")
        if not os.path.exists(_lg_fn):
            if forced_sources_present:
                raise FileNotFoundError(
                    f"Forced source(s) present but large PSF grid is missing: {_lg_fn}. "
                    f"Build it with /orange/adamginsburg/jwst/sickle/build_large_psf_grids.py "
                    f"before running with outside-FOV seeds.  Falling back to the small "
                    f"grid silently produces wrong outputs."
                )
            else:
                print(f"Large PSF grid {_lg_fn} missing; MIRI in-FOV satstars fall "
                      f"back to the small grid (amplitude may under-fit).", flush=True)
        else:
            print(f"Loading large PSF grid: {_lg_fn}", flush=True)
            big_grid_large = load_stpsf_grid(_lg_fn)
            if isinstance(big_grid_large, list):
                big_grid_large = big_grid_large[0]

    # WCS for ALL pixel->sky conversions below (sky_centroid, skycoord_fit, ...).
    # Read the frame's GWCS, never the PRIMARY header: ``header`` is
    # fitsdata[0] and only has a WCS at all because remove_saturated_stars
    # copies one in -- historically via a plain to_header() that DROPPED the SIP
    # terms, so every satstar position was ~0.1" off at the detector edges.
    # frame_wcs takes the ASDF GWCS (exact) and falls back to the SCI header's
    # SIP with relax=True; the SIP fit itself is 5-8 mas off on frames written
    # before the tight-fit change (see jwst_gc_pipeline.frame_wcs).
    ww = frame_wcs(fitsdata)

    # We force the centroid to be fixed b/c the fitter doesn't do a great job with this...
    # ....this is not optimal...
    #big_grid.fixed['x_0'] = True
    #big_grid.fixed['y_0'] = True

    # daogroup should be set super high to avoid fitting lots of "stars"... if there are a lot of saturated pixels near each other, they're probably all junk
    #daogroup = SourceGrouper(min_separation=25)

    #resid = data

    #results = []

    lmfitter = LevMarLSQFitter()
    # def levmarverbosewrapper(self, *args, **kwargs):
    #     print("Running lmfitter")
    #     log.info(f"Running lmfitter with args {args} and kwargs {kwargs}")
    #     return self(*args, **kwargs)
    # #lmfitter.__call__ = levmarverbosewrapper
    # lmfitter._run_fitter = levmarverbosewrapper

    if header['INSTRUME'].lower() == 'nircam':
        psfgen = stpsf.NIRCam()
        fwhm, fwhm_pix = get_fwhm(header, instrument_replacement='NIRCam')
    elif header['INSTRUME'].lower() == 'miri':
        psfgen = stpsf.MIRI()
        fwhm, fwhm_pix = get_fwhm(header, instrument_replacement='MIRI')
    elif header['INSTRUME'].lower() == 'niriss':
        psfgen = stpsf.NIRISS()
        fwhm, fwhm_pix = get_fwhm(header, instrument_replacement='NIRISS')
    else:
        raise ValueError(f"unsupported INSTRUME={header['INSTRUME']!r}")

    # The accept gates below (sidelobe_resid_sigma, ssr_ratio, qfit) were tuned
    # on NIRCam, where IPC makes the STPSF first-sidelobe brighter than the
    # real saturated-star PSF.  MIRI has no such sidelobe mismatch and a much wider
    # diffraction pattern at 7-25um, so the NIRCam-tuned cuts spuriously reject
    # real saturated stars (e.g. ~10 of the 34 F770W hand-selected stars are
    # DQ-saturated and were being dropped here).  Loosen for MIRI.
    _is_miri = header['INSTRUME'].lower() == 'miri'
    _qfit_max_keep = 15.0 if _is_miri else 5.0
    _sidelobe_min_keep = -40.0 if _is_miri else -10.0
    _ssr_ratio_max_keep = 2.0 if _is_miri else 1.0
    _snr_min_keep = 2.0 if _is_miri else 3.0

    # (removed dead `slices = find_objects(saturated)`: the result was never
    # used, and passing the BOOL `saturated` mask -- rather than the int-labelled
    # `sources` -- raises under newer scipy/numpy ("'numpy.bool' object cannot be
    # interpreted as an integer").  The per-source bounding boxes are taken from
    # `sources`/`source_records` below, so this call was pure dead weight.)
    # NOTE: a former ``slices = find_objects(saturated)`` lived here but its
    # result was never used (per-source windows are derived from ``src['com']``
    # below).  Newer scipy rejects the boolean ``saturated`` array
    # (find_objects needs an int label image), raising
    # "'numpy.bool' object cannot be interpreted as an integer" and aborting
    # every frame.  The dead call is removed.

    if size is None:
        size = pad

    index = 0
    print(f"Found {nsource} saturated sources to process", flush=True)
    # Per-component bounding boxes (one pass over the label image) -> a STABLE
    # sky anchor per saturated component.  The fitted satstar position of a large
    # component (extended-emission core) scatters by ~r_sat across exposures, so
    # the consolidation dedup cannot tell "one blob seen N times" from "N stars";
    # the component bbox-centre barely moves frame-to-frame, so tagging each
    # per-exposure satstar with it lets the dedup merge same-component detections
    # regardless of the (unstable) fitted flux/position.
    _comp_slices = (ndimage.find_objects(sources)
                    if sources is not None and getattr(sources, 'size', 0) else [])
    _rejected_rows = []
    for ii, src in enumerate(source_records):
        # get the center of pixels with this label

        com = src['com']
        src_label = src['label']
        forced_source = src['forced']
        _seed_kind = src.get('seed_kind', 'forced' if src.get('forced') else 'dqsat')
        # A sibling-seeded component exists only because OTHER exposures of this
        # band measured a star here; this exposure saw nothing saturated (a
        # component this exposure did see keeps the stronger seed kind, since
        # the minimum nonzero kind wins).  Its position is the measurement we
        # want, its flux is a wing fit of a star that is not saturated here.
        _position_only = (_seed_kind == 'sibling')
        _reject_reason = ''
        _implied_diag = np.nan
        _obs_pk_diag = np.nan
        # defaults (overridden in the in-FOV fit branch); guard later references
        _use_large_infov = False
        _infov_psf = big_grid
        _psf_for_fit = big_grid
        #center_of_mass(saturated, labels=sources, index=ii+1)
        # center_of_mass can return (nan, nan) for degenerate labels; guard against that
        if com is None:
            print(f"Source {ii+1}: center_of_mass returned None; skipping", flush=True)
            continue
        yf, xf = com
        if not (np.isfinite(yf) and np.isfinite(xf)):
            print(f"Source {ii+1}: center_of_mass returned NaN or infinite values ({yf}, {xf}); skipping", flush=True)
            continue
        # xcen/ycen (integer) only place the cutout window; the PSF seed and
        # the position bounds use the float xf/yf.  Seeding at the rounded
        # pixel put a locked (NIRCAM_SATSTAR_LOCK_POS) model up to 0.7 px off
        # the star: on wd2 the locked fits sat a median 0.4-0.45 px from the
        # dolphot positions, and the flux error grew with that offset from
        # -0.1 mag (<0.15 px) to +0.3..+0.8 mag (>0.75 px).
        ycen = int(round(yf))
        xcen = int(round(xf))
        _vprint(f"Source {ii+1}: center at (x, y) = ({xf:.2f}, {yf:.2f}), forced={forced_source}")

        if forced_source:
            # Cross-frame reconciliation may have flagged this off-field star as
            # unfittable here (no detector saw its spikes -> any flux is garbage).
            # Skip it entirely so it contributes no (fake-background) model.
            if flux_drops:
                try:
                    _wpos_drop = ww.pixel_to_world(xf, yf)
                    _dropped = any(
                        _wpos_drop.separation(_dsc).arcsec < 1.5 for _dsc in flux_drops)
                except Exception:
                    _dropped = False
                if _dropped:
                    print(f"Source {ii+1}: out-of-field forced source at "
                          f"(x={xcen},y={ycen}) DROPPED by cross-frame reconciliation "
                          f"(no detector diversity -> no trustworthy flux; "
                          f"unfittable here, skipping to avoid fake-background model).",
                          flush=True)
                    continue
            # DROP forced satstars the deep coadd does NOT cover (user choice
            # 2026-06-19).  An off-FOV forced star whose TRUE (seed) position
            # falls outside the joint coadd footprint has NO data anywhere to
            # constrain its flux: the LSQ locks onto edge scattered light and
            # returns a ~1e9 runaway whose wings gouge deep negative pits at the
            # tile edge (sickle joint o001+o002: 25 such at 5-7e9 -> the -70k
            # pit).  With no coadd core to cap against, the only correct action is
            # NOT to fit it (contribute no fake-background model); the mild real
            # scattered light it leaves is an honest POSITIVE edge residual, not a
            # deep pit.  Stars the coadd DOES cover (in-FOV in some frame, e.g.
            # star A) map onto finite coadd data and are KEPT (then flux-capped to
            # the coadd core downstream).  MIRI only; needs the deep coadd.
            if (_is_miri and seed_gate_image is not None
                    and seed_gate_wcs is not None):
                try:
                    _scov = ww.pixel_to_world(xf, yf)
                    _cxg, _cyg = seed_gate_wcs.world_to_pixel(_scov)
                    _cxi, _cyi = int(round(float(_cxg))), int(round(float(_cyg)))
                    _gny2, _gnx2 = seed_gate_image.shape
                    _covered = False
                    if 0 <= _cxi < _gnx2 and 0 <= _cyi < _gny2:
                        _yl, _yh = max(0, _cyi - 3), min(_gny2, _cyi + 4)
                        _xl, _xh = max(0, _cxi - 3), min(_gnx2, _cxi + 4)
                        _cw = seed_gate_image[_yl:_yh, _xl:_xh]
                        _covered = bool((np.isfinite(_cw) & (_cw != 0)).any())
                    if not _covered:
                        print(f"Source {ii+1}: forced outside-FOV star at "
                              f"(x={xcen},y={ycen}) maps OUTSIDE the deep coadd "
                              f"footprint -> DROPPED (no data to constrain flux; "
                              f"avoids ~1e9 edge runaway / deep pit).", flush=True)
                        continue
                except Exception:
                    pass
            y0, y1 = _nearest_window_bounds(ycen, data.shape[0], outside_star_fit_box)
            x0, x1 = _nearest_window_bounds(xcen, data.shape[1], outside_star_fit_box)
            size_saturated = max(5, int(3 * fwhm_pix))
        else:
            y0 = int(max(0, ycen - pad))
            y1 = int(min(data.shape[0], ycen + pad))
            x0 = int(max(0, xcen - pad))
            x1 = int(min(data.shape[1], xcen + pad))
            size_saturated = int(np.sqrt(sum_labels(saturated, labels=sources, index=src_label))/2)

        # area_saturated = sum_labels(saturated, labels=sources, index=ii+1)
        # Fit each source against ``data_working`` rather than the raw
        # ``data`` — earlier accepted fits' PSF models have been
        # subtracted from ``data_working`` already, so this fit sees a
        # field with brighter neighbour satstars removed.
        cutout = data_working[y0:y1, x0:x1]
        err_cutout = err_working[y0:y1, x0:x1]
        init_params = QTable()
        # For outside-FOV forced sources the star center may be outside the
        # cutout bounds (xcen < x0 or xcen > x1).  DO NOT clip to [0, width-1]:
        # clipping forces both seeds to (0,0), they fit the same corner bright
        # source, and produce duplicate catalog rows with the wrong position.
        # Allow the unclipped offset so the PSF is correctly initialised at its
        # true (possibly negative) position in cutout coordinates.
        if forced_source:
            x_init = float(xf - x0)
            y_init = float(yf - y0)
        else:
            x_init = float(np.clip(xf - x0, 0, max(0, cutout.shape[1] - 1)))
            y_init = float(np.clip(yf - y0, 0, max(0, cutout.shape[0] - 1)))
        init_params['x'] = [x_init]
        init_params['y'] = [y_init]
        # PSFPhotometry derives flux_init from aperture photometry by default.
        # For outside-FOV forced sources the aperture circle is mostly off-image
        # → 0 pixels → flux_init = NaN → LevMarLSQ starts from NaN → flux_fit = NaN.
        # Provide an explicit large positive flux_init so the fitter has a real
        # starting point and can scale down to the right amplitude.  Saturated
        # JWST stars are typically 1e6-1e9 counts; 1e7 is a reasonable seed.
        if forced_source:
            init_params['flux'] = [1.0e7]
        cutout[np.isnan(cutout)] = 0.0
        # if isinstance(grid, list):
        #     print(f"Grid is a list: {grid}")
        #     psf_model = WrappedPSFModel(grid[0])
        #     dao_psf_model = grid[0]
        # else:

        #psf_model = WrappedPSFModel(grid, stampsz=(size,size))

        # Compute sat_area once; used by both adaptive mask buffer and adaptive bkg annulus.
        if not forced_source:
            src_sat_area = int(sum_labels(saturated, labels=sources, index=src_label))
            # stable component anchor = bbox centre of this labeled component
            _sl = (_comp_slices[src_label - 1]
                   if 0 < src_label <= len(_comp_slices) else None)
            if _sl is not None and _sl[0] is not None:
                src_comp_cy = 0.5 * (_sl[0].start + _sl[0].stop - 1)
                src_comp_cx = 0.5 * (_sl[1].start + _sl[1].stop - 1)
            else:
                src_comp_cy = src_comp_cx = np.nan
            # read by SATSTAR_QFIT_LOCAL_GATE (satstar_qfit_for_gate)
            _comp_sat_dq = component_carries_saturated_dq(dq, sources,
                                                          src_label, _sl)
        else:
            src_sat_area = None
            _comp_sat_dq = False
            src_comp_cy = src_comp_cx = np.nan

        # Brightness-dependent mask dilation: scale buffer with saturated area
        # so deeply saturated sources exclude more of the non-linear fringe.
        # MIRI: the nonlinear/charge-bleed fringe around a saturated core is
        # WIDER than NIRCam (broad PSF, more charge spread).  The NIRCam-tuned
        # buffer (scale 0.4, cap 6) under-masks it, leaving corrupt near-core
        # pixels that drive the wing fit to overshoot (ssr_ratio~230, nan
        # flux_err on the F770W hand-selected saturated stars).  Mask farther
        # out for MIRI so only trustworthy outer wings set the amplitude.
        if adaptive_mask_buffer_scale and src_sat_area is not None:
            if _is_miri:
                effective_buffer = compute_adaptive_mask_buffer(
                    src_sat_area, mask_buffer_min=max(mask_buffer, 4),
                    cap=12, scale=0.8)
            else:
                effective_buffer = compute_adaptive_mask_buffer(
                    satstar_buffer_area(
                        src_sat_area, sources, src_label, _sl, zf_deep_core,
                        _fit_switches['mask_buffer_from_fit_mask']),
                    mask_buffer_min=mask_buffer)
        else:
            effective_buffer = mask_buffer

        # Brightness-dependent background annulus: wider for brighter sources to
        # avoid PSF-wing contamination of the background estimate.
        if adaptive_bkg_annulus and src_sat_area is not None:
            bkg_inner, bkg_outer = compute_adaptive_bkg_annulus(src_sat_area)
        else:
            bkg_inner, bkg_outer = 25, 50   # fixed wide annulus as fallback

        # For forced outside-FOV sources the star center may be hundreds of
        # pixels outside the image.  A LocalBackground annulus of 25–50 px
        # centred there contains zero image pixels, causing the estimator to
        # fail silently.  Skip local background for those sources; the frames
        # are already bgsub'd so a zero-background assumption is appropriate.
        if forced_source:
            localbkg_estimator = None
            _vprint(f"  forced source: no local-bkg (source is off-edge)  "
                  f"(sat_area=forced)", flush=True)
        else:
            _vprint(f"  mask_buffer={effective_buffer}  bkg=({bkg_inner},{bkg_outer})"
                  f"  (sat_area={src_sat_area})", flush=True)
            localbkg_estimator = LocalBackground(bkg_inner, bkg_outer)

        # Use the large-FOV PSF grid for forced (outside-FOV) sources so the
        # diffraction spike pattern (extending ~40" into the FOV) is actually
        # represented in the model.  Default 512-px grid (256 px radius) is
        # far too small for stars 200-600 px off-edge.
        # with a zeroframe anchor the recovered rim holds real data -- only
        # the group-0-saturated deep core is unmeasurable and masked.
        _sat_for_mask = zf_deep_core if zf_deep_core is not None else saturated
        saturated_mask = _sat_for_mask[y0:y1, x0:x1]
        # Only dilate the CURRENT source's saturated component.  Other
        # saturated stars in the same cutout were fit earlier (sorted by
        # sat_area desc) and their PSF models were subtracted from
        # ``data_working`` — so their wing flux has been removed.  If we
        # kept dilating those neighbours' saturated pixels by
        # ``effective_buffer`` we'd shield the fit from the cleaned wing
        # region, defeating iterative subtraction.  Their raw saturated
        # cores still need to be masked (subtracted data there is wrong:
        # the data was the saturated-clipped value, not the true peak).
        if not forced_source and src_label is not None:
            this_source_sat = (sources[y0:y1, x0:x1] == src_label) & saturated_mask
            this_source_sat_expanded = binary_dilation(
                this_source_sat, iterations=effective_buffer)
            other_sources_sat = saturated_mask & (~this_source_sat)
            satmask_combined = this_source_sat_expanded | other_sources_sat
            # effective circular-equivalent mask radius of THIS source's core
            # (drives the wing self-calibration: the wing-fit bias grows with
            # how much core is masked -- see _wing_selfcal)
            _wingcal_rmask = float(np.sqrt(
                max(int(this_source_sat_expanded.sum()), 1) / np.pi))
            # region the NIRCam recovered-core cap reads: this source only,
            # and of a blended component only this seed's share
            _sibs = [(_sy - y0, _sx - x0) for _jj, _sy, _sx
                     in _seeds_by_label.get(src_label, ()) if _jj != ii]
            _own_cell = (nearest_seed_cell(this_source_sat.shape,
                                           (com[0] - y0, com[1] - x0), _sibs)
                         if _sibs else None)
            _cap_region = recovered_cap_region(
                sources[y0:y1, x0:x1] == src_label, this_source_sat,
                this_source_sat_expanded, own_cell=_own_cell)
        else:
            # Forced sources or no src_label: fall back to dilating the
            # whole saturated mask (legacy behaviour).
            satmask_combined = binary_dilation(saturated_mask,
                                               iterations=effective_buffer)
            _wingcal_rmask = np.nan   # forced/off-FOV: no wing self-cal
            _cap_region = satmask_combined
        # NB: np.logical_or takes only TWO array operands; a 3rd positional arg
        # is interpreted as ``out``.  The previous
        # ``np.logical_or(cutout==0, np.isnan(cutout), satmask_combined)`` therefore
        # silently DISCARDED satmask_combined (used it as the output buffer), so
        # the saturated core pixels were never masked -- the fit matched their
        # clipped-low values and badly UNDER-fit the amplitude of saturated stars
        # (half-subtracted residuals).  OR all three explicitly.
        mask = (cutout == 0) | np.isnan(cutout) | satmask_combined

        # Optional extra down-weighting of pixels just outside the saturated
        # core, where charge overflow suppresses the data so the fit raises the
        # amplitude to compensate.  Ramps from ~0 at the mask edge to 1 a few px
        # out and folds into the per-pixel error.
        # DEFAULT OFF: on the sickle pillar stars it made the second-sidelobe
        # over-subtraction worse (-9 -> -30 MJy/sr) -- those low near-core pixels
        # were the thing holding the amplitude down.  Inverse-variance weighting
        # alone (above) is the win; this stays only as a knob.
        err_cutout_eff = err_cutout
        if satstar_central_downweight_sigma and satstar_central_downweight_sigma > 0:
            dist_to_sat = ndimage.distance_transform_edt(~satmask_combined)
            _sig = float(satstar_central_downweight_sigma)
            w_prox = 1.0 - np.exp(-(dist_to_sat ** 2) / (2.0 * _sig ** 2))
            w_prox = np.clip(w_prox, 1e-3, 1.0)
            err_cutout_eff = err_cutout / np.sqrt(w_prox)

        # Background-scatter error floor (NIRCam, SATSTAR_ERR_BKG_SCATTER=1):
        # see bkg_scatter_fit_error.  Without it, crowded 15-18 mag wd2 F150W
        # stars came out 0.4-0.8 mag faint.  Applied after the proximity
        # downweighting above, so where the scatter exceeds err/sqrt(w_prox)
        # it flattens that downweighting; flux_err and reduced_chi2 below are
        # computed with the floored errors.
        if (not _is_miri and not forced_source
                and _fit_switches['err_bkg_scatter']):
            err_cutout_eff, _bkg_sigma = bkg_scatter_fit_error(
                err_cutout_eff, cutout, ~mask, x_init, y_init,
                bkg_inner, bkg_outer)
            _vprint(f"  err floor: bkg scatter {_bkg_sigma:.3g} "
                    f"(median ERR {np.nanmedian(err_cutout):.3g})", flush=True)

        # MIRI 2D LOCAL BACKGROUND (2026-06-14).  MIRI-ONLY -- NIRCam backgrounds
        # are always low.  The scalar-annulus ``LocalBackground`` cannot remove
        # MIRI's EXTENDED EMISSION, so the masked-core wing fit sits on the
        # emission and inflates the satstar amplitude ~50x (ssr_ratio median ~45;
        # residual pits to -156000 MJy/sr).  Subtract a masked 2D-median-filter
        # local background BEFORE the fit so the wings see a flat field.  The bg
        # is removed only for the FIT (the star model alone is later subtracted
        # from data_working); the emission stays in the data.  Experiment
        # (scripts/miri_reduction/experiment_satstar_bottomup.py): this drops
        # ssr 45->~1 and the amplitude 5.2e7->~1e6, leaving only mild (~-130)
        # saturated-core residuals.
        cutout_fit = cutout
        bg2d = None
        if _is_miri and not forced_source:
            _srcmask = satmask_combined | (~np.isfinite(cutout)) | (cutout == 0)
            _fillval = (float(np.nanmedian(cutout[~_srcmask]))
                        if (~_srcmask).any() else 0.0)
            _filled = np.where(_srcmask, _fillval, cutout)
            _bgbox = int(max(15, round(6 * fwhm_pix)))
            bg2d = ndimage.median_filter(_filled, size=_bgbox)
            cutout_fit = cutout - bg2d
            localbkg_estimator = None  # 2D bg already removed; don't double-subtract

        if forced_source:
            # Custom 3-parameter (x, y, flux) fit for off-edge sources.
            # photutils PSFPhotometry's fit_shape is centered at source
            # position and clipped to image bounds, which gives 0 fit
            # pixels for stars whose seed is far off-edge — so it always
            # returns NaN.  Instead we evaluate the (large) PSF at every
            # cutout pixel for each candidate (dx, dy) sub-pixel offset
            # in [-FORCED_SHIFT_RADIUS, +FORCED_SHIFT_RADIUS] (integer
            # 1-pixel grid), do a linear-LSQ amplitude fit at each, and
            # pick the (dx, dy, flux) triple that minimises chi^2.
            # Iterative 3-sigma clipping then refines the amplitude to
            # suppress contributions from bright neighbour stars and
            # other unmodeled structure (otherwise the over-subtraction
            # observed empirically pulls the fitted flux too high).
            if big_grid_large is None:
                raise RuntimeError(
                    "forced_source=True but big_grid_large is None — "
                    "earlier require-large-PSF check should have raised."
                )
            # cutout-coordinate view of the detector-position grid (#1055)
            _forced_psf = psf_in_cutout_coords(big_grid_large, x0, y0)
            FORCED_SHIFT_RADIUS = int(forced_grid_search_radius)  # pixels, per-axis (0 = single-point flux-only fit at seed)
            FORCED_SIGMA_CLIP = 3.0
            FORCED_CLIP_ITERS = 3
            cy_, cx_ = cutout.shape
            yy, xx = np.mgrid[0:cy_, 0:cx_]

            # Background sigma from cutout edges — used for chi^2 metric
            # and for sigma-clipping.  Evaluate PSF at seed once just to
            # define the "background" region (where PSF is negligible).
            psf_center = _forced_psf.evaluate(xx, yy, 1.0, x_init, y_init)
            if psf_center.shape != cutout.shape:
                raise RuntimeError(
                    f"PSF eval shape {psf_center.shape} != cutout shape "
                    f"{cutout.shape}; PSF model is misconfigured."
                )
            psf_thresh = max(1e-10, float(np.nanmax(psf_center)) * 1e-6)
            # PSF significance of the in-frame footprint: brightest in-frame PSF
            # value vs the model's global peak.  For an off-FOV seed only the
            # faint outer tail clips the frame, so this ratio is tiny; a seed
            # whose bright core is in-frame gives a ratio near 1.  Used below to
            # tell negligible off-FOV overlap (skip) from a real in-frame failure.
            _psf_global_peak = float(np.nanmax(np.asarray(big_grid_large.data)))
            _inframe_peak = float(np.nanmax(psf_center))
            _inframe_psf_frac = (_inframe_peak / _psf_global_peak
                                 if _psf_global_peak > 0 else 0.0)
            bg_mask = (~mask) & np.isfinite(cutout) & (psf_center <= psf_thresh)
            if int(bg_mask.sum()) >= 100:
                bg_pix = cutout[bg_mask].astype(float)
                sigma = float(1.4826 * np.median(np.abs(bg_pix - np.median(bg_pix))))
            else:
                # No room for a background sample — pixels mostly in PSF
                # support.  Fall back to MAD of all unmasked cutout
                # pixels (less robust but defined).
                all_pix = cutout[~mask & np.isfinite(cutout)].astype(float)
                if all_pix.size < 10:
                    raise ValueError(
                        f"Forced source {ii+1}: <10 unmasked finite cutout "
                        f"pixels; cannot estimate background sigma."
                    )
                sigma = float(1.4826 * np.median(np.abs(all_pix - np.median(all_pix))))
            sigma = max(sigma, 1e-30)

            # For an out-of-field star, prefer a supplied flux override -- the
            # flux measured in whichever frame actually caught its diffraction
            # spikes -- over fitting the spike-less corner this frame sees.
            # The match tolerance has to cover cross-frame centroid scatter:
            # forced positions for one off-FOV star wander ~1.2" across a group
            # while the override is keyed at the group centroid.  1.5" covers
            # that with margin and off-FOV saturated stars are far more sparse
            # than that, so it cannot grab a different star.  (A tight 0.2"
            # tolerance missed the runaway frames that needed it most.)
            _ovr_flux = None
            if flux_overrides:
                try:
                    _wpos = ww.pixel_to_world(xf, yf)
                    for _osc, _of in flux_overrides:
                        if np.isfinite(_of) and _wpos.separation(_osc).arcsec < 1.5:
                            _ovr_flux = float(_of)
                            break
                except Exception:
                    _ovr_flux = None

            best = None   # (chi2, dx, dy, flux, flux_err, n_pix, qfit, red_chi2, resid_at_d, p_vec_at_d)
            # Track the largest number of IN-FRAME pixels where the tabulated PSF
            # rises above threshold (ignoring the data mask).  This is the PSF's
            # real reach: the stamp half-size overestimates it because the PSF
            # model is ~0 over its outer support.  Used below to tell a genuine
            # off-FOV non-overlap (PSF support never reaches the frame -> skip)
            # from a real in-frame data failure (PSF reaches but data unusable).
            max_psf_inframe = 0
            for dy in range(-FORCED_SHIFT_RADIUS, FORCED_SHIFT_RADIUS + 1):
                for dx in range(-FORCED_SHIFT_RADIUS, FORCED_SHIFT_RADIUS + 1):
                    psf_try = _forced_psf.evaluate(xx, yy, 1.0, x_init + dx,
                                                   y_init + dy)
                    psf_hot = psf_try > psf_thresh
                    max_psf_inframe = max(max_psf_inframe, int(psf_hot.sum()))
                    usable = (~mask) & np.isfinite(cutout) & psf_hot
                    n_use = int(usable.sum())
                    if n_use < 10:
                        continue
                    d_vec = cutout[usable].astype(float)
                    p_vec = psf_try[usable].astype(float)
                    denom = float(np.sum(p_vec * p_vec))
                    if denom <= 0:
                        continue
                    flux_try = float(np.sum(d_vec * p_vec) / denom)
                    # Iterative 3-sigma clip to suppress bright neighbours
                    # and unmodeled flux from biasing the amplitude high.
                    keep = np.ones_like(d_vec, dtype=bool)
                    for _ in range(FORCED_CLIP_ITERS):
                        resid_try = d_vec - flux_try * p_vec
                        new_keep = np.abs(resid_try) < FORCED_SIGMA_CLIP * sigma
                        new_keep &= keep
                        if int(new_keep.sum()) < 100 or np.array_equal(new_keep, keep):
                            keep = new_keep
                            break
                        keep = new_keep
                        d_k = d_vec[keep]; p_k = p_vec[keep]
                        denom_k = float(np.sum(p_k * p_k))
                        if denom_k <= 0:
                            break
                        flux_try = float(np.sum(d_k * p_k) / denom_k)
                    # Final residual + chi^2 on the unclipped pixel set
                    resid_try = d_vec - flux_try * p_vec
                    chi2_try = float(np.sum((resid_try / sigma) ** 2))
                    red_chi2 = chi2_try / max(n_use - 1, 1)
                    qfit_try = (float(np.sum(np.abs(resid_try)))
                                / max(abs(flux_try), 1e-30))
                    flux_err_try = sigma / np.sqrt(denom)
                    if best is None or chi2_try < best[0]:
                        best = (chi2_try, dx, dy, flux_try, flux_err_try,
                                n_use, qfit_try, red_chi2,
                                float(resid_try[0]))

            # Apply cross-frame override: pin flux to the nearest-detector value
            # at the seed position (dx=dy=0).  The grid search above this frame
            # would otherwise lock onto the spike-less corner and mis-fit; here
            # we keep the geometry (PSF at the seed) but force the trusted flux,
            # so the rendered wings carry the correct amplitude into this frame.
            if _ovr_flux is not None:
                psf_seed = _forced_psf.evaluate(xx, yy, 1.0, x_init, y_init)
                usable = ((~mask) & np.isfinite(cutout) & (psf_seed > psf_thresh))
                n_use = int(usable.sum())
                if n_use >= 10:
                    d_vec = cutout[usable].astype(float)
                    p_vec = psf_seed[usable].astype(float)
                    denom = float(np.sum(p_vec * p_vec))
                    if denom > 0:
                        resid_ovr = d_vec - _ovr_flux * p_vec
                        chi2_ovr = float(np.sum((resid_ovr / sigma) ** 2))
                        red_chi2_ovr = chi2_ovr / max(n_use - 1, 1)
                        qfit_ovr = (float(np.sum(np.abs(resid_ovr)))
                                    / max(abs(_ovr_flux), 1e-30))
                        flux_err_ovr = sigma / np.sqrt(denom)
                        best = (chi2_ovr, 0, 0, float(_ovr_flux), flux_err_ovr,
                                n_use, qfit_ovr, red_chi2_ovr,
                                float(resid_ovr[0]))
                        print(f"  Forced-source flux OVERRIDDEN by cross-frame "
                              f"reconciliation: flux={_ovr_flux:.3e} (n_pix={n_use})",
                              flush=True)

            if best is None:
                # Force-fit at this seed position produced no candidate (dx,dy)
                # with enough usable pixels.  Two cases, distinguished by whether
                # the tabulated PSF actually has support reaching into the frame:
                #   1. NON-OVERLAP: the PSF model is ~0 over the in-frame region
                #      (max_psf_inframe < 10 above-threshold pixels at ANY offset).
                #      The geometric stamp half-size overestimates the PSF reach
                #      (the model is effectively zero over its outer support), so
                #      a seed can sit "within the stamp" yet contribute nothing.
                #      Nothing to fit, nothing to subtract -- skip cleanly.
                #   2. DATA FAILURE: the PSF DOES have >=10 above-threshold pixels
                #      in-frame, but the data there are all masked/non-finite, so
                #      no usable pixels remain.  A real problem (corrupt data, bad
                #      mask) -- raise.
                _ny_frame, _nx_frame = data.shape
                _dx_out = max(0.0, -x_init, x_init - (_nx_frame - 1))
                _dy_out = max(0.0, -y_init, y_init - (_ny_frame - 1))
                _dist_outside = float(np.hypot(_dx_out, _dy_out))
                # Negligible-overlap (skip) vs real in-frame failure (raise).
                # Skip when EITHER the PSF support barely reaches the frame
                # (<10 above-threshold pixels) OR the in-frame footprint is only
                # the faint outer tail (in-frame peak < 0.1% of the PSF peak):
                # such an off-FOV seed contributes nothing fittable here even if
                # its tail technically clips a few (possibly masked) pixels.
                _SIG_FRAC = 1e-3
                if max_psf_inframe < 10 or _inframe_psf_frac < _SIG_FRAC:
                    print(f"  Forced source {ii+1} at (x={x_init:.1f},y={y_init:.1f}): "
                          f"in-frame PSF is faint tail only "
                          f"(peak {_inframe_psf_frac:.1e} of global, "
                          f"{max_psf_inframe} px above threshold; seed {_dist_outside:.0f} "
                          f"px outside the {_nx_frame}x{_ny_frame} frame); negligible "
                          f"overlap -- skipping.", flush=True)
                    continue
                raise ValueError(
                    f"Forced source {ii+1} at (x={x_init:.1f},y={y_init:.1f}): "
                    f"in-frame PSF reaches {_inframe_psf_frac:.1e} of the global peak "
                    f"({max_psf_inframe} px above threshold) but no candidate (dx,dy) in "
                    f"+/-{FORCED_SHIFT_RADIUS} px gave >= 10 USABLE (unmasked, finite) "
                    f"cutout pixels.  Seed is {_dist_outside:.0f} px outside the "
                    f"{_nx_frame}x{_ny_frame} frame; a SIGNIFICANT part of the PSF "
                    f"overlaps the data region, so the data there are all masked/"
                    f"non-finite -- a real fit failure, not an off-FOV non-overlap."
                )

            (chi2_val, best_dx, best_dy, flux_fit_val, flux_err_val,
             n_usable, qfit_val, red_chi2_val, resid0_val) = best
            x_fit_val = x_init + best_dx
            y_fit_val = y_init + best_dy

            # Post-fit check (not a fit constraint): the model must not exceed
            # the data in its >5 sigma footprint.  An off-FOV star whose core
            # never enters the frame has a weakly constrained amplitude and can
            # run away to 1e8-1e11, gouging a deep pit.  A correct fit has
            # model <= data and is untouched; an over-subtracting one is scaled
            # down to the largest amplitude that keeps model <= data (robust
            # 10th percentile, so a few noisy pixels cannot zero it).  Slight
            # under-subtraction beats over-subtraction.  Recorded as
            # oversub_clamp_scale, never silent.
            _oversub_scale = 1.0
            if forced_source and np.isfinite(flux_fit_val) and flux_fit_val > 0:
                _pmod = _forced_psf.evaluate(xx, yy, flux_fit_val, x_fit_val, y_fit_val)
                _foot = (~mask) & np.isfinite(cutout) & (_pmod > 5.0 * sigma)
                _nf = int(_foot.sum())
                if _nf >= 10:
                    _ratio = cutout[_foot].astype(float) / _pmod[_foot]  # data/model
                    _frac_over = float(np.mean(_ratio < 1.0))
                    # ``oversub_clamp_percentile`` controls how strictly model<=data
                    # is enforced over the >5sigma footprint: the scale is the Nth
                    # percentile of data/model, so a smaller N forces model<=data on
                    # a LARGER fraction of pixels (N=10 -> 90% of pixels; N=1 -> 99%;
                    # N=0 -> every pixel).  Single-detector LW off-FOV stars over a
                    # BRIGHT background (e.g. F335M at 3.35um) have no spike leverage,
                    # so every per-frame fit over-estimates and the weak 10th-pct
                    # ceiling still leaves deep negative spike residuals; a smaller
                    # percentile under-subtracts slightly instead (preferred).
                    _pct = float(np.clip(oversub_clamp_percentile, 0.0, 50.0))
                    _scale = float(np.percentile(_ratio, _pct))
                    if _scale < 1.0:
                        _oversub_scale = max(_scale, 0.0)
                        print(f"  OVER-SUB CHECK (forced src {ii+1}): model>data on "
                              f"{100*_frac_over:.0f}% of {_nf}-px >5sig footprint; "
                              f"clamping flux {flux_fit_val:.3e} -> "
                              f"{flux_fit_val*_oversub_scale:.3e} (scale="
                              f"{_oversub_scale:.3f}, pct={_pct:.1f}) so model<=data", flush=True)
                        flux_fit_val = flux_fit_val * _oversub_scale
                        flux_err_val = flux_err_val * _oversub_scale

            print(f"  Custom forced-source fit: flux={flux_fit_val:.3e}  "
                  f"flux_err={flux_err_val:.3e}  n_pix={n_usable}  "
                  f"sigma_bg={sigma:.3e}  "
                  f"(dx,dy)=({best_dx},{best_dy})  qfit={qfit_val:.3f}  "
                  f"reduced_chi2={red_chi2_val:.3f}", flush=True)
            result = QTable()
            result['id'] = [1]
            result['group_id'] = [1]
            result['group_size'] = [1]
            result['local_bkg'] = [0.0]
            result['x_init'] = [x_init]
            result['y_init'] = [y_init]
            result['flux_init'] = [float(init_params['flux'][0])]
            result['x_fit'] = [x_fit_val]
            result['y_fit'] = [y_fit_val]
            result['flux_fit'] = [flux_fit_val]
            result['x_err'] = [0.0]   # grid search; no formal positional error
            result['y_err'] = [0.0]
            result['flux_err'] = [flux_err_val]
            result['n_pixels_fit'] = [n_usable]
            result['qfit'] = [qfit_val]
            result['cfit'] = [resid0_val]
            result['reduced_chi2'] = [red_chi2_val]
            result['flags'] = [0]
            bad_fit_rows = np.zeros(1, dtype=bool)
        else:
            # MIRI in-FOV saturated stars: fit the LARGE (spike-resolving) PSF so
            # the unsaturated diffraction spikes pin the amplitude (the small grid
            # omits them -> masked-core LSQ under-fits).  Fall back to small grid.
            # ``_infov_psf`` is reused for the envelope + render so the flux stays
            # in ONE PSF's normalization (big_grid vs big_grid_large differ).
            # ONLY heavily-saturated stars (large DQ-SATURATED core) use the
            # large-PSF / uncapped path: their amplitude is set by the unsaturated
            # spikes and the coadd core is clipped/diluted (sickle A=1572, B=478,
            # the bright pillar star=8310 sat px).  MILDLY-saturated stars (C=38,
            # D=28) have a finite, trustworthy coadd core -- the small PSF + coadd-
            # core cap fits them well; the large PSF OVER-predicts them.  Threshold
            # 200 cleanly separates (A/B/bright >>200, C/D <40).
            _SAT_AREA_LARGE = 200
            _use_large_infov = (_is_miri and (not forced_source)
                                and big_grid_large is not None
                                and src_sat_area is not None
                                and int(src_sat_area) >= _SAT_AREA_LARGE)
            # Evaluated in cutout coordinates at the star's DETECTOR position:
            # the grid's nodes are detector positions (#1055).
            _infov_psf = psf_in_cutout_coords(
                big_grid_large if _use_large_infov else big_grid, x0, y0)
            _psf_for_fit = _infov_psf
            # ADAPTIVE fit footprint (opt-in): scale the PSFPhotometry ``fit_shape``
            # to THIS star's saturated-core radius instead of the global ``size``.
            # The fit-footprint sweep (scripts/satstar_deblend/fit_footprint_sweep.py)
            # showed satstar flux is set by the extended unsaturated wings the box
            # captures: a box that only reaches the masked core underestimates the
            # flux 5-90%, and the amplitude leverage grows with the core (brightest
            # stars need the full ``size``).  So a GLOBAL small box biases flux, but a
            # box scaled to the core -- large only where the core is large -- keeps
            # the bright stars accurate while shrinking the many faint/small-core
            # satstars (cheaper, and less faint-neighbour contamination in the fit).
            # scale/margin default to map the largest core (sat_area cap ~1600 ->
            # r_core ~22.6) back to size=81, so bright stars are unchanged.
            _size_eff = size
            # NIRCam in-FOV only: MIRI heavily-saturated stars deliberately fit the
            # LARGE spike-resolving PSF (see _use_large_infov above); shrinking their
            # fit_shape is untested and would strand the spike leverage.  Also skip
            # non-scalar ``size`` (an explicit (ny,nx) request) and forced sources
            # (custom LSQ path, no fit_shape).
            if (adaptive_fit_shape and not forced_source and not _is_miri
                    and src_sat_area is not None and np.isscalar(size)):
                _r_core = np.sqrt(max(int(src_sat_area), 1) / np.pi)
                _size_eff = int(np.clip(adaptive_fit_scale * _r_core + adaptive_fit_margin,
                                        adaptive_fit_min, size))
                if _size_eff % 2 == 0:   # photutils fit_shape must be ODD on both axes
                    _size_eff = min(_size_eff + 1, int(size) if int(size) % 2 else int(size) - 1)
                if _size_eff != size:
                    print(f"  adaptive fit_shape: sat_area={src_sat_area} "
                          f"r_core={_r_core:.1f} -> fit_shape={_size_eff} (was {size})",
                          flush=True)
            psfphot = PSFPhotometry(
                                    localbkg_estimator=localbkg_estimator,
                                    fitter=lmfitter,
                                    psf_model=_psf_for_fit,
                                    fit_shape=_size_eff,
                                    aperture_radius=15*fwhm_pix)
            # get the underlying model
            model = getattr(psfphot, "psf_model", None)
            if model is None:
                raise RuntimeError("psfphot.psf_model is None — can't set parameter bounds")

            # MIRI in-FOV satstars get a bounded position fit rather than a hard
            # lock: on an asymmetric saturated cluster the seed lands ~0.7" off
            # centre, and a locked PSF then subtracts in the wrong place and
            # leaves a ring of duplicate models.  The bound is 1.5*FWHM ONLY --
            # NIRCam's extra size_saturated term is what drove the old 1.5-2"
            # MIRI drift.  MIRI_SATSTAR_BOUNDED_FIT=0 restores the hard lock.
            _miri_bounded = (_is_miri
                             and int(os.environ.get('MIRI_SATSTAR_BOUNDED_FIT', 1)))
            # On NIRCam extended emission, lock the position and fit flux only.
            # The seed is stable across frames (~0.13") but a bounded fit slides
            # each frame's satstar to a different local optimum ~0.25" away, and
            # since each frame subtracts its own model, the coadd gets a two-peak
            # crater that no catalog dedup can reach.  A full lock (not a tight
            # bound) also keeps flux_err finite -- the NaN flux_err came from a
            # near-singular 2D position covariance, not from a 1D flux fit.
            # NIRCAM_SATSTAR_LOCK_POS; supersedes the bound above.
            _nc_lock = _nircam_position_locked(
                is_miri=_is_miri, lock_pos=_lock_pos,
                lock_min_px=_lock_min_px, sat_area=src_sat_area)
            if (_is_miri and not _miri_bounded) or _nc_lock:
                # hard lock: fit flux only at the seed (MIRI legacy / NIRCam ext)
                _set_position_fixed(model, True)
                print(f"{'MIRI' if _is_miri else 'NIRCam-ext'}: locked satstar "
                      f"position to seed (x={xf:.2f}, y={yf:.2f}); fitting flux only",
                      flush=True)
            else:
                # Bounded position fit.  The bound must stay >=1.5 FWHM: tighter
                # pegs x_0/y_0, giving NaN flux_err and throwing away good fits.
                # NIRCam adds a size_saturated term, MIRI does not (see above).
                # On NIRCam extended emission that term is huge (a 600-px blob ->
                # 0.76"), so the fit slides that far per frame and the coadd
                # becomes a multi-peak smear -- the same failure MIRI fixed by
                # dropping it.  NIRCAM_SATSTAR_TIGHT_BOUND drops it here too;
                # default keeps it for star-dominated fields.
                _set_position_fixed(model, False)
                _nc_tight = (not _is_miri
                             and int(os.environ.get('NIRCAM_SATSTAR_TIGHT_BOUND', 0)))
                if _is_miri or _nc_tight:
                    pos_bound = 1.5 * fwhm_pix
                else:
                    pos_bound = max(size_saturated, 1.5 * fwhm_pix)
                low_x  = x_init - pos_bound
                high_x = x_init + pos_bound
                low_y  = y_init - pos_bound
                high_y = y_init + pos_bound
                for pname, bounds in (("x_0", (low_x, high_x)), ("y_0", (low_y, high_y))):
                    if not hasattr(model, pname):
                        raise AttributeError(
                            f"PSF model has no parameter '{pname}'; "
                            f"param_names={getattr(model, 'param_names', None)}"
                        )
                    param = getattr(model, pname)
                    # Set bounds via the supported astropy.modeling API.  If
                    # this ever raises, the photutils/astropy contract has
                    # changed and we want to know — silently falling back to
                    # ``_bounds`` could leave a fitter completely unbounded
                    # and corrupt every subsequent forced photometry result.
                    param.bounds = bounds
                    _vprint(f"Set {pname}.bounds = {bounds}")

            # Split fit (#1479): bounded in-FOV NIRCam fits only; a locked
            # fit has no position to take from STPSF.
            result = _fit_infov_satstar(
                psfphot, cutout_fit, init_params, mask=mask, error=err_cutout_eff,
                split_pos_grid=_split_pos_grid, x0=x0, y0=y0,
                pos_phot_kwargs=dict(localbkg_estimator=localbkg_estimator,
                                     fitter=lmfitter, fit_shape=_size_eff,
                                     aperture_radius=15*fwhm_pix),
                is_miri=_is_miri, nc_lock=_nc_lock,
                large_infov=_use_large_infov, label=f"source {ii+1}")

            if len(result) == 0:
                # Empty result is a real fit failure for an existing
                # in-FOV saturated source — do not silently skip; raise
                # so the cause gets investigated.
                raise ValueError(
                    f"PSF photometry returned 0 rows for source {ii+1} at "
                    f"(x={xcen},y={ycen}).  Empty result means LSQ did not "
                    f"converge for an in-FOV source."
                )

            if hasattr(result['x_fit'], 'mask'):
                bad_fit_rows = result['x_fit'].mask | result['y_fit'].mask
            else:
                bad_fit_rows = (~np.isfinite(result['x_fit'])) | (~np.isfinite(result['y_fit']))

        # (Forced sources construct ``result`` + ``bad_fit_rows`` directly
        #  in the custom-fit branch above; no masked-x_fit recovery needed.)

        if np.any(bad_fit_rows):
            print(f"Removing {bad_fit_rows.sum()} invalid fit rows for source {ii+1}", flush=True)
            result = result[~bad_fit_rows]

        if len(result) == 0:
            print(f"All fit rows were invalid for source {ii+1}; skipping", flush=True)
            continue

        result['outside_fov_seed'] = np.full(len(result), forced_source, dtype=bool)

        # Saturated-footprint area (px) of the DQ-SATURATED component this seed
        # came from.  Carried into the per-exposure catalog so the consolidation
        # dedup can scale its merge radius to the footprint: a bright star's
        # per-frame satstar position scatters ~r_sat, so a LARGE footprint (e.g.
        # a saturated core embedded in extended emission, ~370px -> r~11px) needs
        # a ~0.7" merge radius to collapse to one row, while compact stars keep a
        # tight radius (so distinct close stars are not fused).  -1 == forced /
        # unmeasured seed.
        result['sat_area'] = np.full(
            len(result), int(src_sat_area) if src_sat_area else -1, dtype=int)

        # ZEROFRAME treatment of this frame and of this source's component
        # (#681).  int32 so that a catalog without the columns reads back as
        # masked, not 0, after the consolidated cache's FITS round trip.
        _zf_fit, _zf_in_core, _zf_nrim = zeroframe_row_provenance(
            _zf_prov, _rim, sources, src_label,
            comp_slice=(_comp_slices[src_label - 1]
                        if (src_label is not None
                            and 0 < src_label <= len(_comp_slices)) else None))
        result['zf_fit'] = np.full(len(result), _zf_fit, dtype=np.int32)
        result['zf_rim_in_core'] = np.full(len(result), _zf_in_core,
                                           dtype=np.int32)
        result['zf_nrim_src'] = np.full(len(result), _zf_nrim, dtype=np.int32)

        # stable saturated-component sky anchor (bbox centre) -> lets the
        # consolidation dedup merge same-component per-frame detections even when
        # the fitted position/flux is unstable (see _comp_slices note above).
        if np.isfinite(src_comp_cx) and np.isfinite(src_comp_cy):
            _canchor = ww.pixel_to_world(float(src_comp_cx), float(src_comp_cy))
            if isinstance(_canchor, SkyCoord):
                result['sat_com_ra'] = np.full(len(result), float(_canchor.ra.deg))
                result['sat_com_dec'] = np.full(len(result), float(_canchor.dec.deg))
            else:
                result['sat_com_ra'] = np.full(len(result), np.nan)
                result['sat_com_dec'] = np.full(len(result), np.nan)
        else:
            result['sat_com_ra'] = np.full(len(result), np.nan)
            result['sat_com_dec'] = np.full(len(result), np.nan)

        result['xcentroid'] = result['x_fit'] + x0
        result['ycentroid'] = result['y_fit'] + y0
        x_centroid = np.asarray(result['xcentroid'], dtype=float)
        y_centroid = np.asarray(result['ycentroid'], dtype=float)
        world_fit = ww.pixel_to_world(x_centroid, y_centroid)
        if isinstance(world_fit, SkyCoord):
            result['skycoord_fit'] = world_fit
        else:
            log.warning("pixel_to_world did not return SkyCoord; setting skycoord_fit to None")
            result['skycoord_fit'] = [None] * len(result)

        # HALO-MODE FLUX (opt-in, record-only; #1013).  The LW halo changes
        # per exposure by ~10% while the spikes do not, and the masked-core
        # fit above takes its amplitude from that halo.  Refit the same
        # pixels with free log-r rescalings of the model's smooth halo, so
        # the amplitude comes from the spikes, and record the ratio of the
        # two fits.  flux_fit itself is NOT changed.  SATSTAR_HALO_MODES=1.
        # The fit radius defaults to the photutils box half-width (40.5 px at
        # pad=81); SATSTAR_HALO_MODES_RMAX overrides it (the cutout's reach
        # still limits it).  NO GAIN at the production box: on 215
        # moderately saturated stars (obs 061, production_radius.py) the
        # dither scatter is 13.0% with the halo modes vs 12.3% without at
        # r <= 40.5 px; the gain appears only for large cores fitted to
        # r <= 200 px (scripts/analysis/satstar_halo_modes), and a core
        # larger than ~rmax/1.3 leaves no halo range (ratio NaN).
        if (int(os.environ.get('SATSTAR_HALO_MODES', 0)) and not _is_miri
                and not forced_source and len(result)):
            from ..photometry.satstar_halo_modes import satstar_halo_mode_ratios
            _rmax = float(os.environ.get('SATSTAR_HALO_MODES_RMAX',
                                         float(np.max(np.atleast_1d(_size_eff))) / 2.0))
            _ratio = satstar_halo_mode_ratios(
                cutout_fit, err_cutout_eff, mask, _psf_for_fit,
                list(zip(np.asarray(result['x_fit'], float), np.asarray(result['y_fit'], float))),
                r_core=_wingcal_rmask, rmax=_rmax)
            result['halomodes_ratio'] = _ratio
            result['flux_fit_halomodes'] = np.asarray(result['flux_fit'], dtype=float) * _ratio
            print(f"  halo-mode flux ratio (rmax={_rmax:g}): {np.round(_ratio, 4).tolist()}", flush=True)

        # WIDE-RADIUS HALO-MODE FLUX (opt-in, record-only; #1013 follow-up).
        # The same refit on a 2*200+1 px stamp of the FULL frame (DQ
        # DO_NOT_USE|SATURATED dilated 3 px masked), for cores of >= 300
        # saturated px only.  It removes the NRCBLONG x = 250-550 column
        # deficit that flux_fit carries (in band / outside 0.982 vs 0.884 for
        # cores >= 300 px, 10678 F480M; scripts/analysis/satstar_halo_modes/
        # wide_radius_production.py), at ~0.85 x the absolute scale of
        # flux_fit (halo-defined vs spike-defined amplitude), so it is
        # recorded beside flux_fit, never in place of it.  Smaller cores:
        # crowding over the wide stamp makes it WORSE -> NaN.
        # SATSTAR_HALO_MODES_WIDE=1; _RMAX / _AREA_MIN override.  The 300 px /
        # 200 px defaults are calibrated on NRCBLONG F480M (10678) only.
        if (int(os.environ.get('SATSTAR_HALO_MODES_WIDE', 0)) and not _is_miri
                and not forced_source and len(result)):
            from ..photometry.satstar_halo_modes import (
                WIDE_AREA_MIN, WIDE_RMAX, satstar_halo_mode_ratios_wide)
            _rmaxw = float(os.environ.get('SATSTAR_HALO_MODES_WIDE_RMAX', WIDE_RMAX))
            _aminw = float(os.environ.get('SATSTAR_HALO_MODES_WIDE_AREA_MIN', WIDE_AREA_MIN))
            # DETECTOR coordinates on the bare DETECTOR-position grid: not
            # _psf_for_fit, which the main fit may wrap to take cutout
            # coordinates (#1055 / #1060) -- the origin would be added twice
            _ratio_w = satstar_halo_mode_ratios_wide(
                data, err_working, dq, big_grid_large if _use_large_infov else big_grid,
                list(zip(x_centroid, y_centroid)),
                np.asarray(result['sat_area'], float), rmax=_rmaxw, area_min=_aminw)
            result['halomodes_wide_ratio'] = _ratio_w
            result['flux_fit_halomodes_wide'] = np.asarray(result['flux_fit'], dtype=float) * _ratio_w
            print(f"  wide halo-mode flux ratio (rmax={_rmaxw:g}, area>={_aminw:g}): "
                  f"{np.round(_ratio_w, 4).tolist()}", flush=True)

        # MIRI BOTTOM-UP ENVELOPE AMPLITUDE (2026-06-14).  The masked-core LSQ
        # (even on the 2D-bg-subtracted cutout) still OVER-fits some saturated
        # stars -- amplitude inflated by residual emission / wing structure ->
        # the model exceeds the data and leaves deep negative pits (-156k..-197k).
        # Instead of trusting LSQ, set the amplitude to the BOTTOM-UP ENVELOPE:
        # the value at which the model PSF just begins to exceed the data at the
        # inner wings (a low percentile of (data-bg)/psf).  By construction the
        # model then sits at/below the data across the inner wings -> it can only
        # MILDLY over-subtract (a few % of pixels), never produce a deep pit, and
        # it still subtracts the bulk of the star (100% effect).  LSQ position
        # (x_fit/y_fit) is kept; only the amplitude is replaced.  MIRI-only.
        if (_is_miri and not forced_source and bg2d is not None and len(result)):
            _yy, _xx = np.mgrid[0:cutout.shape[0], 0:cutout.shape[1]]
            _xf = float(result['x_fit'][0]); _yf = float(result['y_fit'][0])
            # use the SAME psf the fit used (flux normalization must match)
            _psfu = np.clip(_infov_psf.evaluate(_xx, _yy, 1.0, _xf, _yf), 0, None)
            # Spike-weighted amplitude: the optimal flux Sum(d*p)/Sum(p^2) over
            # finite pixels outside the genuine NaN core (+4 px buffer) with
            # non-negligible PSF, 3-sigma clipped.  The p^2 weighting puts the
            # weight on the bright diffraction-spike ridges, which carry the true
            # amplitude.  The old inner-wing p10 sampled suppressed near-core
            # pixels instead and left nearly every star under-subtracted at
            # 25-45% of the data peak.
            _data_cut_raw = data[y0:y1, x0:x1]
            _genuine_core = ~np.isfinite(_data_cut_raw)
            _core_dist = (ndimage.distance_transform_edt(~_genuine_core)
                          if _genuine_core.any()
                          else np.full(cutout.shape, np.inf, dtype=float))
            _spike_set = (np.isfinite(cutout_fit) & np.isfinite(_data_cut_raw)
                          & (_psfu > _psfu.max() * 1e-3) & (_core_dist >= 4))
            _spike_flux = None
            if int(_spike_set.sum()) >= 8:
                _sp = _psfu[_spike_set].astype(float)
                _sd = cutout_fit[_spike_set].astype(float)
                _den = float(np.sum(_sp * _sp))
                if _den > 0:
                    _sf = float(np.sum(_sd * _sp) / _den)
                    for _ in range(3):
                        _r = _sd - _sf * _sp
                        _sg = 1.4826 * np.median(np.abs(_r - np.median(_r))) + 1e-9
                        _kp = np.abs(_r) < 4.0 * _sg
                        if int(_kp.sum()) < 8 or _kp.all():
                            break
                        _spk, _sdk = _sp[_kp], _sd[_kp]
                        _dn = float(np.sum(_spk * _spk))
                        if _dn <= 0:
                            break
                        _sf = float(np.sum(_sdk * _spk) / _dn)
                    if np.isfinite(_sf) and _sf > 0:
                        _spike_flux = _sf
            # Measure the inner-wing band from the SAT-MASK BOUNDARY (distance
            # transform), NOT a fixed centre radius: the brightest stars have
            # large saturated cores whose wings sit well beyond r=25px, so a
            # fixed r<25 window falls entirely inside the (dilated) mask -> 0
            # wing pixels -> envelope skipped -> the runaway LSQ amplitude
            # (seen at 1.3e9 -> -183k pit) survives.  A boundary-referenced
            # annulus always has pixels and always lands on the inner wings,
            # whatever the core size.  Widen the band until >=8 px qualify.
            _dist = ndimage.distance_transform_edt(~satmask_combined)
            _psfok = (_psfu > _psfu.max() * 1e-5)
            # Prefer the INNERMOST wing band (dist 2-5 px from the sat mask):
            # the PSF is high there so data/psf pins the amplitude correctly.
            # A wide band (out to 12+ px) is dominated by faint outer pixels
            # whose data/psf is inflated (extended emission / noise over a tiny
            # PSF), which pushes the percentile -- hence amplitude -- too high
            # and OVER-predicts the inner wing (model ~3-14k vs data ~700 at
            # r~5 -> -280k core pit).  Start tight; widen only if <8 px qualify.
            _wing = None
            for _wid in (5, 8, 12, 20, 30, 45, 60):
                _w = ((~satmask_combined) & np.isfinite(cutout_fit)
                      & (_dist >= 2) & (_dist <= _wid) & _psfok)
                if _w.sum() >= 8:
                    _wing = _w
                    break
            # FALLBACK: edge / few-pixel stars can have no boundary band with
            # >=8 px (the runaway 1.3e9 -> -183k pit was exactly this case: an
            # at-edge fit whose wing band was empty so the envelope was skipped
            # and the LSQ amplitude survived).  Fall back to ALL unmasked finite
            # pixels with non-negligible PSF so the envelope ALWAYS applies and
            # can cap any runaway.
            if _wing is None or _wing.sum() < 8:
                _wing = ((~satmask_combined) & np.isfinite(cutout_fit) & _psfok)
            if _wing.sum() >= 1:
                _rat = (cutout_fit[_wing] / _psfu[_wing])
                _rat = _rat[np.isfinite(_rat) & (_rat > 0)]
                if _rat.size:
                    # p10 of (data-bg)/psf over the INNER wing = the bottom-up
                    # amplitude where the model just touches the data from below
                    # at the inner wing (model exceeds data at ~10% of px -> only
                    # micro over-sub).  ALWAYS cap the amplitude at this envelope:
                    # the masked-core LSQ frequently over-predicts the inner wing
                    # (flux 3.3e6 -> model peak ~282k vs data ~750 -> -280k core
                    # pit) yet sits BELOW a 99th-pct cap, so a "lower only if
                    # >99th-pct" rule let it through.  Capping at p10 fixes the
                    # over-prediction; a genuinely-fainter LSQ is kept (min).
                    _env = float(np.percentile(_rat, 10))
                    _f0 = float(result['flux_fit'][0])
                    if _spike_flux is not None and not _use_large_infov:
                        # PREFERRED (small-PSF / moderately-saturated): spike-
                        # weighted amplitude (overweight spikes, underweight core).
                        # Fixes the systemic under-subtraction (model 25-45% ->
                        # ~75% of data peak).  Downstream peak-cap still guards any
                        # over-shoot.  NOT used for the LARGE-PSF path: the fovp1024
                        # spike pattern spans ~hundreds of px, so the spike_set
                        # (n~650) sweeps in background/noise and the estimate is
                        # unstable (broke A->0, B->4.6x over-sub).  Large-PSF keeps
                        # the LSQ + env guard below.
                        _new = _spike_flux
                        _amp_src = f'spike Sum(dp)/Sum(p2) n={int(_spike_set.sum())}'
                    elif _use_large_infov:
                        # LARGE-PSF: trust LSQ, env guard (unchanged behaviour).
                        _new = (min(_f0, 3.0 * _env)
                                if (np.isfinite(_f0) and _f0 > 0) else _env)
                        _amp_src = f'env_guard p10={_env:.2e}'
                    else:
                        # small-PSF fallback: original behaviour (cap at p10)
                        _new = (min(_f0, _env) if (np.isfinite(_f0) and _f0 > 0)
                                else _env)
                        _amp_src = f'env_cap p10={_env:.2e}'
                    if _new != _f0:
                        result['flux_fit'][0] = _new
                        print(f"  [miri amp {'large' if _use_large_infov else 'small'}] "
                              f"LSQ {_f0:.2e} -> {_new:.2e} ({_amp_src}, "
                              f"wing_px={int(_wing.sum())})", flush=True)
            # Cap the model peak to the data peak (MIRI in-FOV).  With the core
            # masked, the amplitude is extrapolated from the wings, and STPSF
            # concentrates more flux into the peak than a real charge-bled star
            # does, so the model peak came out 2-5x the data and gouged deep pits.
            # A saturated star's true peak is unmeasurable, so the most we can
            # subtract is its measurable coadd core: factor 1.0, not more, which
            # leaves the small unmeasurable excess as a positive residual instead
            # of a hole.
            _peak_cap_factor = 1.0
            _psf_peak = float(np.nanmax(_psfu)) if np.isfinite(_psfu).any() else np.nan
            # Reference the cap to the DEEP COADD core peak (the star's real
            # brightness), NOT the per-frame unsaturated wing.  The per-frame
            # core is saturated/masked, and the brightest wing pixel just outside
            # it is far fainter than the true peak -- referencing the wing capped
            # bright saturated stars to ~1.5x wing and UNDER-subtracted them
            # (model peak ~1130 while their coadd cores are 5000-12000).  The
            # coadd cores are filled by dithers (not clipped), so the coadd peak
            # at the fit position IS the real core brightness.  Cap model peak <=
            # 1.5x that: subtracts the star to its core (mild, infillable
            # residual) without the runaway over-subtraction.  Fall back to the
            # per-frame wing only when the coadd is unavailable.
            _dpk = np.nan
            if seed_gate_image is not None and seed_gate_wcs is not None:
                try:
                    _xcg = x0 + float(result['x_fit'][0])
                    _ycg = y0 + float(result['y_fit'][0])
                    _skyc = ww.pixel_to_world(_xcg, _ycg)
                    _gx, _gy = seed_gate_wcs.world_to_pixel(_skyc)
                    _gxi, _gyi = int(round(float(_gx))), int(round(float(_gy)))
                    _rr = int(max(3, np.ceil(np.sqrt(
                        max(int(src_sat_area or 0), 1) / np.pi)) + 2))
                    _gny, _gnx = seed_gate_image.shape
                    if _rr < _gxi < _gnx - _rr and _rr < _gyi < _gny - _rr:
                        _wd = seed_gate_image[_gyi - _rr:_gyi + _rr + 1,
                                              _gxi - _rr:_gxi + _rr + 1]
                        _wf = np.isfinite(_wd) & (_wd != 0)
                        if _wf.any():
                            _dpk = float(np.nanmax(_wd[_wf]))
                except Exception:
                    _dpk = np.nan
            if not (np.isfinite(_dpk) and _dpk > 0):
                _near = ((~satmask_combined) & np.isfinite(cutout)
                         & (_dist >= 1) & (_dist <= 8) & _psfok)
                if _near.sum() < 3:
                    _near = ((~satmask_combined) & np.isfinite(cutout) & _psfok)
                _dpk = float(np.nanmax(cutout[_near])) if _near.any() else np.nan
            # LARGE-PSF fit (_use_large_infov): do NOT cap to the coadd core.  The
            # coadd core is the SATURATION-CLIPPED, dither-DILUTED value (sickle A:
            # coadd ~3378 while the true per-frame peak ~1.8e6); capping to it
            # under-fits the star 10-500x.  The spike-constrained LSQ + envelope
            # guard already bound the amplitude.  Keep the cap only for the
            # small-PSF fallback.
            if (not _use_large_infov
                    and np.isfinite(_psf_peak) and _psf_peak > 0
                    and np.isfinite(_dpk) and _dpk > 0):
                _flux_cap = _peak_cap_factor * _dpk / _psf_peak
                _fcur = float(result['flux_fit'][0])
                if np.isfinite(_fcur) and _fcur > _flux_cap:
                    result['flux_fit'][0] = _flux_cap
                    print(f"  [miri peak cap] flux {_fcur:.2e} -> {_flux_cap:.2e} "
                          f"(model peak {_fcur*_psf_peak:.0f} -> "
                          f"{_flux_cap*_psf_peak:.0f} vs coadd core {_dpk:.0f}; "
                          f"{_peak_cap_factor}x)", flush=True)
            # Amplitude floor: the spike-weighted fit reaches only ~75-90% of the
            # coadd core, leaving 10-27% of the bright cores in the residual, so
            # push the model peak up to 0.90x the measurable core -- never above
            # it, so the leftover stays positive even if the model centroid is a
            # pixel off.  The core is read at the fit position (see the note
            # below on why a 3x3 median): an earlier version used a
            # sat_area-scaled radius, grabbed a bright neighbour's core and
            # injected 70k-deep pits.  Spike-fit small-PSF stars only.
            if (not _use_large_infov and _spike_flux is not None
                    and np.isfinite(_psf_peak) and _psf_peak > 0
                    and seed_gate_image is not None and seed_gate_wcs is not None):
                # Reference the coadd value at the EXACT fit-centre pixel (3x3
                # MEDIAN, robust).  A box-MAX (2-4px) over-referenced a 1px-off
                # bright pixel -> the floor pushed the model above the centre value
                # -> mild core OVER-sub (-130..-500).  The 3x3 median ~ the centre
                # level (not a single hot pixel), so 0.90x it leaves a guaranteed
                # small POSITIVE core residual ("must not oversubtract").
                _rc = 1
                _dpk_core = np.nan
                try:
                    _skc = ww.pixel_to_world(x0 + float(result['x_fit'][0]),
                                             y0 + float(result['y_fit'][0]))
                    _gxc, _gyc = seed_gate_wcs.world_to_pixel(_skc)
                    _gxic, _gyic = int(round(float(_gxc))), int(round(float(_gyc)))
                    _gnyc, _gnxc = seed_gate_image.shape
                    if _rc < _gxic < _gnxc - _rc and _rc < _gyic < _gnyc - _rc:
                        _wdc = seed_gate_image[_gyic - _rc:_gyic + _rc + 1,
                                               _gxic - _rc:_gxic + _rc + 1]
                        _wfc = np.isfinite(_wdc) & (_wdc != 0)
                        if _wfc.any():
                            _dpk_core = float(np.median(_wdc[_wfc]))
                except Exception:
                    _dpk_core = np.nan
                if np.isfinite(_dpk_core) and _dpk_core > 0:
                    # 0.90 (was 0.95): leave a ~10% POSITIVE core residual margin
                    # so a 1px model-vs-data centroid offset can't drive the core
                    # negative ("must not oversubtract").
                    _floor_flux = 0.90 * _dpk_core / _psf_peak
                    _fcur3 = float(result['flux_fit'][0])
                    if np.isfinite(_fcur3) and _fcur3 < _floor_flux:
                        result['flux_fit'][0] = _floor_flux
                        print(f"  [miri amp floor] flux {_fcur3:.2e} -> "
                              f"{_floor_flux:.2e} (model peak "
                              f"{_fcur3*_psf_peak:.0f} -> {_floor_flux*_psf_peak:.0f} "
                              f"vs coadd core {_dpk_core:.0f})", flush=True)
            # ALWAYS (MIRI in-FOV): the masked-core LSQ frequently returns a
            # NaN flux_err (singular covariance from x_0/y_0 pegging the bound),
            # which would make the accept gate reject an otherwise-good fit
            # (correct 2D-bg amplitude, qfit~0.1).  Saturated stars MUST be
            # subtracted, and the amplitude is trusted (2D-bg + envelope bound),
            # so synthesize a finite positive flux_err (snr~20) when LSQ gives
            # NaN/<=0.  Keeps every saturated star through the accept gate.
            _ff = float(result['flux_fit'][0])
            if (np.isfinite(_ff) and _ff > 0
                    and (not np.isfinite(float(result['flux_err'][0]))
                         or float(result['flux_err'][0]) <= 0)):
                result['flux_err'][0] = _ff * 0.05
            if ('qfit' in result.colnames
                    and not (0 < float(result['qfit'][0]) < 1e3)):
                result['qfit'][0] = 1.0

        # NIRCam extended emission: where the saturated core was RECOVERED by the
        # ramp fit, the data is not clipped, so it is the true surface brightness
        # and a point-source model must not exceed it.  Cap the model peak to
        # the brightest recovered pixel, or, when the star's peak pixel is
        # not measured, the model at that pixel (recovered_cap_flux).
        # No fake-vs-real test is needed (there is no clean discriminator, and the
        # cap is right either way), but it only applies when the truly-lost
        # fraction is under NIRCAM_SATSTAR_RECOVERED_MAXLOST (0.2): a deeply
        # saturated star's recovered ring sits far below its true peak, so
        # capping to it would badly under-subtract.
        # NIRCAM_SATSTAR_RECOVERED_CAP.
        # flux_fit_precap: flux_fit before this cap (and before the wing
        # self-calibration); cap_psf_frac: where the cap read the model, as a
        # fraction of its peak (NaN when the cap was not evaluated).
        if result is not None and len(result):
            result['flux_fit_precap'] = np.asarray(result['flux_fit'], float)
            result['cap_psf_frac'] = np.full(len(result), np.nan)
        if (not _is_miri and int(os.environ.get('NIRCAM_SATSTAR_RECOVERED_CAP', 0))
                and len(result) and np.isfinite(float(result['flux_fit'][0]))):
            _max_lost = float(os.environ.get('NIRCAM_SATSTAR_RECOVERED_MAXLOST', 0.2))
            _drec, _lostf, _nrec = recovered_core_peak(
                cutout, _cap_region, _unrecoverable[y0:y1, x0:x1], _max_lost)
            if np.isfinite(_drec):
                _xf2 = float(result['x_fit'][0]); _yf2 = float(result['y_fit'][0])
                _yy2, _xx2 = np.mgrid[0:cutout.shape[0], 0:cutout.shape[1]]
                _psf2 = np.clip(_infov_psf.evaluate(_xx2, _yy2, 1.0, _xf2, _yf2), 0, None)
                _cap, _pfrac = recovered_cap_flux(
                    cutout, _cap_region, _unrecoverable[y0:y1, x0:x1], _psf2,
                    min_psf_frac=satstar_fit_switches()['cap_min_psf_frac'])
                result['cap_psf_frac'][0] = _pfrac
                if np.isfinite(_cap):
                    _fc = float(result['flux_fit'][0])
                    if np.isfinite(_fc) and _fc > _cap:
                        result['flux_fit'][0] = _cap
                        # the model where the cap reads it, before and after
                        _pk = _pfrac * float(np.nanmax(_psf2))
                        print(f"  [nircam recovered-core cap] ({_xf2 + x0:.1f}, "
                              f"{_yf2 + y0:.1f}) flux {_fc:.2e} -> "
                              f"{_cap:.2e} (model {_fc * _pk:.0f} -> "
                              f"{_cap * _pk:.0f} where the PSF is {_pfrac:.2f} "
                              f"of its peak; lost {_lostf*100:.0f}%, "
                              f"{_nrec} rec px)", flush=True)

        # Same coadd-core peak cap for forced / outside-FOV sources (MIRI).  With
        # only a faint spike-less PSF corner in frame, the fit is amplitude-
        # unconstrained, locks onto scattered light and returns ~1e9, which gouges
        # pits and then propagates through the cross-frame reconcile.  Bound the
        # model peak to ~1.5x the deep coadd core at the source's sky position.
        # If the coadd does not cover it, leave the flux alone.
        if _is_miri and forced_source and len(result):
            print(f"  [miri forced cap DIAG] src {ii+1}: seed_gate="
                  f"{seed_gate_image is not None}/{seed_gate_wcs is not None}, "
                  f"big_grid_large={big_grid_large is not None}, "
                  f"flux={float(result['flux_fit'][0]):.2e}, sat_area={src_sat_area}",
                  flush=True)
        if (_is_miri and forced_source and seed_gate_image is not None
                and seed_gate_wcs is not None and big_grid_large is not None
                and len(result)):
            try:
                _fpk = float(np.nanmax(_forced_psf.evaluate(
                    np.array([xf - x0]), np.array([yf - y0]), 1.0, xf - x0, yf - y0)))
                _gny, _gnx = seed_gate_image.shape
                for _ri in range(len(result)):
                    # Use the SEED center (xf,yf = the star's TRUE projected
                    # position, possibly off this frame) NOT the fitted x_fit/y_fit:
                    # for a forced off-FOV source the cutout is clamped to the frame
                    # EDGE, so x0+x_fit maps to the coadd edge (off-coadd) -- the
                    # seed position maps to the star's real coadd core.
                    _skyc = ww.pixel_to_world(xf, yf)
                    _gx, _gy = seed_gate_wcs.world_to_pixel(_skyc)
                    _gxi, _gyi = int(round(float(_gx))), int(round(float(_gy)))
                    # Use a min radius of 5px so the peak window reaches the
                    # star's bright WING, not just its (possibly still-saturated,
                    # low) coadd CENTER -- a forced star like A is saturated even
                    # in the deep coadd (core ~689) while its wing peaks ~3377;
                    # capping to the center would badly under-subtract.  Centered
                    # on the TRUE seed position, so a 5px window is the star's own
                    # wing, not a neighbour (off-coadd stars are already dropped).
                    _rr = int(max(5, np.ceil(np.sqrt(
                        max(int(src_sat_area or 0), 1) / np.pi)) + 2))
                    # Off-FOV / forced stars map to the COADD EDGE, so don't
                    # require the full +/-_rr window to fit -- clip it to the
                    # coadd bounds and use whatever core pixels are present (the
                    # star's real, dither-filled core).  Skip only if the
                    # position is entirely off the coadd.
                    _ylo, _yhi = max(0, _gyi - _rr), min(_gny, _gyi + _rr + 1)
                    _xlo, _xhi = max(0, _gxi - _rr), min(_gnx, _gxi + _rr + 1)
                    if _yhi <= _ylo or _xhi <= _xlo:
                        continue
                    _wd = seed_gate_image[_ylo:_yhi, _xlo:_xhi]
                    _wf = np.isfinite(_wd) & (_wd != 0)
                    if not _wf.any():
                        continue
                    _dpk = float(np.nanmax(_wd[_wf]))
                    if not (np.isfinite(_fpk) and _fpk > 0 and _dpk > 0):
                        continue
                    _cap = 1.5 * _dpk / _fpk
                    _fc = float(result['flux_fit'][_ri])
                    if np.isfinite(_fc) and _fc > _cap:
                        result['flux_fit'][_ri] = _cap
                        print(f"  [miri forced coadd-core cap] flux {_fc:.2e} -> "
                              f"{_cap:.2e} (model peak {_fc*_fpk:.0f} -> {_dpk*1.5:.0f}"
                              f" = 1.5x coadd core {_dpk:.0f})", flush=True)
            except Exception as _capex:
                print(f"  [miri forced coadd-core cap] skipped: {_capex}", flush=True)

        # NIRCam (and any non-MIRI in-FOV): the masked-core LSQ has the SAME
        # singular-covariance failure -> NaN flux_err -> NaN snr -> the snr
        # accept-gate tosses an otherwise-good saturated fit.  The gc2211
        # baseline-vs-deblend comparison (2026-06-18) showed this dominates
        # rejections (nan_fluxerr/snr = 387/604 components at BASELINE).  The MIRI
        # branch above already synthesises a finite flux_err for this case; mirror
        # it for NIRCam, but CONSERVATIVELY: only rescue a finite, positive-flux
        # fit whose qfit already passes the quality gate, so we convert
        # "good-qfit-but-unmeasurable-snr -> accept" WITHOUT admitting bad fits
        # (qfit/ssr still decide).  snr~20 (flux_err = 5% of flux).
        if (not _is_miri and not forced_source and len(result)
                and 'qfit' in result.colnames):
            _ff = float(result['flux_fit'][0])
            _qf = float(result['qfit'][0])
            _fe = float(result['flux_err'][0])
            if (np.isfinite(_ff) and _ff > 0 and np.isfinite(_qf)
                    and _qf < _qfit_max_keep
                    and (not np.isfinite(_fe) or _fe <= 0)):
                result['flux_err'][0] = _ff * 0.05
                print(f"  [satstar nan-fluxerr rescue] source {ii+1}: "
                      f"qfit={_qf:.2f} < {_qfit_max_keep}, flux={_ff:.3e} -> "
                      f"flux_err={_ff*0.05:.3e} (snr~20)", flush=True)

        result.pprint(max_width=-1)

        ny = cutout.shape[0]
        nx = cutout.shape[1]
        model_image = np.zeros_like(cutout)


        for x_fit, y_fit, flux in zip(result['x_fit'], result['y_fit'], result['flux_fit']):
            # Make a local grid around the source
            if np.isnan(flux):
                # NaN flux from photutils means the LSQ fit did not converge.
                # That is a real bug — silently skipping the row would produce
                # an iter3 residual image that still has the unsubtracted
                # source (the original problem we're trying to fix).  Raise
                # so the failure is loud and gets investigated.
                raise ValueError(
                    f"Fit returned NaN flux for source {ii+1} at "
                    f"(x={x_fit}, y={y_fit}), forced={forced_source}, "
                    f"flux_init={init_params['flux'][0] if 'flux' in init_params.colnames else 'auto'}. "
                    f"Investigate the fit configuration (fit_shape, PSF model "
                    f"size, position bounds) — do not silently skip."
                )
            y, x = np.mgrid[0:ny, 0:nx]
            #psf_eval = big_grid(x, y, flux=flux, x_0=x0, y_0=y0)  # works for analytic PSF
            # Use large PSF grid for forced sources so the spike pattern at
            # off-edge offsets is represented in the model image.  Required
            # to exist for forced sources; raise if it isn't (no silent
            # fallback to small grid).
            if forced_source:
                if big_grid_large is None:
                    raise RuntimeError(
                        "forced_source=True but big_grid_large is None at model "
                        "build time — earlier require-large-PSF check should have "
                        "raised already."
                    )
                _psf_for_model = _forced_psf
            else:
                # in-FOV: render with the SAME psf the amplitude was fit against
                # (big_grid_large for MIRI satstars, else big_grid) so the model
                # flux normalization matches the fit.
                _psf_for_model = _infov_psf
            psf_eval = _psf_for_model.evaluate(x, y, flux, x_fit, y_fit)
            # Stars are physically nonnegative.  GriddedPSFModel bicubic
            # interpolation produces small negative pixel values at large
            # offsets (interpolation overshoot between tabulated grid
            # points); multiplied by a bright neighbour's flux these
            # produce *negative* model holes — e.g. star at flux=8.9e4
            # gave PSF wing values of -3e-4 → −27 in the model image,
            # leaving negative residuals at locations where no star
            # exists in the catalog.  Clip to zero so the model is
            # physically valid.
            psf_eval = np.maximum(psf_eval, 0)
            # cut psf_eval to the image size
            model_image += psf_eval[0:ny, 0:nx]

        # Residual-quality gates, measured before this fit is accumulated into
        # full_model_image so a rejected one cannot corrupt it:
        #   sidelobe_resid_sigma - median residual in the first-sidelobe annulus
        #     (r=8-25 px), in units of the local background sigma (MAD over
        #     non-source, non-saturated pixels).  Strongly negative = model
        #     amplitude too high.
        #   ssr_ratio - residual sum-of-squares over that of (data - median).
        #     > 1 means the fit made the cutout worse than subtracting a constant.
        resid_cutout = cutout - model_image
        cy_cut, cx_cut = cutout.shape
        _yy_c, _xx_c = np.mgrid[0:cy_cut, 0:cx_cut]
        # Use first accepted fit position as centre (typically only one
        # row per source); fall back to the initial COM if empty.
        if len(result) > 0:
            _xf_cut = float(result['x_fit'][0])
            _yf_cut = float(result['y_fit'][0])
        else:
            _xf_cut = float(x_init)
            _yf_cut = float(y_init)
        _r2_c = (_xx_c - _xf_cut) ** 2 + (_yy_c - _yf_cut) ** 2
        _bg_pix = resid_cutout[(~mask) & (_r2_c > 50 ** 2) & np.isfinite(resid_cutout)]
        if _bg_pix.size > 100:
            _bg_sigma_local = float(1.4826 * np.median(np.abs(_bg_pix - np.median(_bg_pix))))
        else:
            _bg_sigma_local = float('nan')
        _bg_sigma_local = max(_bg_sigma_local, 1e-30)
        # First-sidelobe annulus: r=2-10 px from fit centre.  NIRCam LW
        # F480M PSF FWHM ≈ 2.5 px (λ/D=0.156"/0.063"·px-1), first Airy
        # ring at r≈3 px, sidelobe peak r≈4-7 px.  Sickle 0310g_00002
        # over-subtracted cyan-marker stars had min resid -2085 / -950 /
        # -231 etc. at r=2-10 (worst pixel at distance 2.8 px from the
        # source centroid).  An r=8-25 annulus completely misses this
        # zone and fires on background noise instead.
        _ann = ((_r2_c >= 2 ** 2) & (_r2_c < 10 ** 2)
                & (~mask) & np.isfinite(resid_cutout))
        if _ann.any():
            sidelobe_resid_sigma = float(np.median(resid_cutout[_ann]) / _bg_sigma_local)
        else:
            sidelobe_resid_sigma = float('nan')
        # SSR ratio: fit-vs-no-fit sum-of-squared-residual.
        # LOCALIZED (2026-06-08): evaluate over a DISK centred on the star
        # (radius SSR_RADIUS_PIX), using the UNMASKED pixels.  The previous
        # whole-cutout SSR was dominated by bright NEIGHBOURS and background, so
        # a real saturated star next to a brighter one (sickle
        # pillar_with_satstar A, 2"=~32 px from a 600k-count star) got
        # ssr_ratio>1 and was wrongly rejected -> never subtracted.  A disk (not
        # a thin ring) is essential: it spans the full core->background gradient,
        # so ssr_before (cutout-median) is large and a good fit reduces it
        # (ratio<1); a thin wing ring has little pre-fit variance, so subtracting
        # the steep PSF wing ADDS variance (ratio>1) and rejects good fits.  The
        # 15-px radius captures the LW PSF wings while excluding the 32-px
        # neighbour.  Falls back to the whole cutout if too few disk pixels.
        # EXPERIMENTAL: SSR_RADIUS_PIX may need per-filter tuning.
        SSR_RADIUS_PIX = 15.0
        _ssr_region = (_r2_c < SSR_RADIUS_PIX ** 2)
        _fit_pix = (_ssr_region & (~mask)
                    & np.isfinite(resid_cutout) & np.isfinite(cutout))
        if int(_fit_pix.sum()) < 10:
            # too few local pixels -> fall back to the whole-cutout SSR
            _fit_pix = (~mask) & np.isfinite(resid_cutout) & np.isfinite(cutout)
        if _fit_pix.any():
            _ssr_after = float(np.sum(resid_cutout[_fit_pix] ** 2))
            _med_cut = float(np.median(cutout[_fit_pix]))
            _ssr_before = float(np.sum((cutout[_fit_pix] - _med_cut) ** 2))
            ssr_ratio = _ssr_after / max(_ssr_before, 1e-30)
        else:
            ssr_ratio = float('nan')

        result['sidelobe_resid_sigma'] = [sidelobe_resid_sigma] * len(result)
        result['ssr_ratio'] = [ssr_ratio] * len(result)

        # LOCAL qfit (see satstar_local_qfit).  Computed, and written as the
        # diagnostic column 'qfit_local', only when SATSTAR_QFIT_LOCAL_R > 0 or
        # SATSTAR_QFIT_LOCAL_GATE is on (R then defaults to 10 px), so the
        # default catalog schema is unchanged.
        _qloc_r = _fit_switches['qfit_local_r']
        qfit_local = float('nan')
        if _qloc_r > 0 and len(result) > 0:
            _lb = (float(np.atleast_1d(result['local_bkg'])[0])
                   if 'local_bkg' in result.colnames else 0.0)
            _fl = float(np.atleast_1d(result['flux_fit'])[0])
            qfit_local = satstar_local_qfit(cutout, model_image, mask, _r2_c,
                                            _qloc_r, _lb, _fl)
            result['qfit_local'] = [qfit_local] * len(result)
            result['comp_sat_dq'] = [_comp_sat_dq] * len(result)

        threshold_image = np.zeros_like(cutout)

        #count the number of pixels above local background in the model_image
        threshold = np.nanpercentile(cutout, 99)
        threshold_image[model_image>threshold]=1
        num_pixels_above_threshold = np.nansum(threshold_image)
        _vprint(np.nanmax(model_image), flush=True)
        _vprint(f"Number of pixels above threshold ({threshold}): {num_pixels_above_threshold}", flush=True)

        if len(result) > 0:
            flux = result['flux_fit'][0]
            fluxerr = result['flux_err'][0]
            snr = result['flux_fit'][0] / result['flux_err'][0]
            qfit = result['qfit'][0]
            cfit = result['cfit'][0]

        if plot:
            fig = plt.figure(figsize=(12,12))
            ax1 = fig.add_subplot(2,3,1)
            ax1.imshow(cutout, origin='lower', cmap='viridis', vmin=0, vmax=np.nanpercentile(cutout, 99))
            ax1.set_title('Cutout')
            ax2 = fig.add_subplot(2,3,2)
            ax2.set_title('Model')
            ax2.imshow(model_image, origin='lower', cmap='viridis', vmin=0, vmax=np.nanpercentile(cutout, 99))
            ax3 = fig.add_subplot(2,3,3)
            resid_image = cutout - model_image
            ax3.imshow(resid_image, origin='lower', cmap='viridis', vmin=0, vmax=np.nanpercentile(cutout, 99))
            ax3.set_title('Residual')
            ax4 = fig.add_subplot(2,3,4)
            ax4.imshow(mask, origin='lower', cmap='gray')
            ax4.set_title('Mask')
            ax5 = fig.add_subplot(2,3,5)
            ax5.imshow(threshold_image, origin='lower', cmap='gray')
            ax5.set_title('Thresholded Model Pixels')
            # print flux, fluxerr, snr, cfit in the title
            if len(result) > 0:


                ax1.set_title(f'Cutout\nFlux={flux:.2f}, FluxErr={fluxerr:.2f}, SNR={snr:.2f}, qfit={qfit:.2f}, cfit={cfit:.2f}')

            plt.show()
            plt.close()

        # check whether the pixels with dqflag = saturated are also flagged as HOT, DEAD, and RC
        # this is a sanity check to make sure that the saturated pixels are not being used in the fit
        # modified 2026-04-18 to only check if _all_ pixels are flagged as HOT or DEAD, since some pixels may be flagged as both SATURATED and HOT/DEAD because a saturated star happened to land on top of a hot/dead pixel
        idx_saturated_in_cutout = (dq[y0:y1, x0:x1] & dqflags.pixel['SATURATED']) > 0
        saturated_dqflags = dq[y0:y1, x0:x1][idx_saturated_in_cutout]
        if saturated_dqflags.size > 0:
            if np.all((saturated_dqflags & dqflags.pixel['HOT'])!=0):
                print(f"Warning: Some saturated pixels are flagged as HOT; skipping source", flush=True)
                continue
            if np.all((saturated_dqflags & dqflags.pixel['DEAD'])!=0):
                print(f"Warning: Some saturated pixels are flagged as DEAD; skipping source", flush=True)
                continue
        #if np.any((saturated_dqflags & dqflags.pixel['RC'])!=0):
        #    print(f"Warning: Some saturated pixels are flagged as RC; skipping source", flush=True)
        #    continue



        # compare FWHM of the model and the size of saturated pixels
        #if area_saturated > num_pixels_above_threshold:
        #    print(f"Warning: Saturated mask area ({area_saturated}) is larger than number of pixels above threshold ({num_pixels_above_threshold}); skipping source", flush=True)
        #    continue

        # Reject bad fits before they reach the satstar model.  NIRCam: flux <= 0,
        # snr <= 3 (unconstrained), qfit > 5 (vs ~1 for an OK fit),
        # sidelobe_resid_sigma < -10 (badly over-fit -- STPSF's first sidelobe is
        # brighter than the real one for saturated stars, so a wing-matched fit
        # leaves a strongly negative residual there), ssr_ratio > 1 (no real
        # source).  MIRI skips the ssr gate -- its gridded-PSF ring mismatch puts
        # ssr at 17-400 even for excellent fits -- and NIRCam applies it only to
        # low-confidence fits, since it was deleting real bright stars.  MIRI's
        # thresholds are looser throughout (snr 2, qfit 15, sidelobe -40).
        # See accept_satstar_fit.
        # SATSTAR_QFIT_LOCAL_GATE: judge NIRCam in-FOV fits of components
        # carrying SATURATED DQ on qfit_local (see satstar_qfit_for_gate).
        _qfit_gate, _qfit_gate_max = satstar_qfit_for_gate(
            qfit, qfit_local, _qfit_max_keep, is_miri=_is_miri,
            forced_source=forced_source, sat_flagged=_comp_sat_dq,
            switches=_fit_switches)
        accept_source = accept_satstar_fit(
            result_is_none=(result is None), fluxerr=fluxerr, snr=snr,
            flux=flux, qfit=_qfit_gate, sidelobe_resid_sigma=sidelobe_resid_sigma,
            ssr_ratio=ssr_ratio, is_miri=_is_miri,
            qfit_max_keep=_qfit_gate_max, sidelobe_min_keep=_sidelobe_min_keep,
            ssr_ratio_max_keep=_ssr_ratio_max_keep, snr_min_keep=_snr_min_keep)
        if not accept_source:
            _reject_reason = 'fit_quality_gate'

        # Post-fit severity gate (NIRCam in-FOV): a genuine saturated star's
        # model must at least reach its filter's saturation level at its own peak.
        # The crf SATURATED bit is any-group: it flags a core that lost every
        # group (DO_NOT_USE; SCI and VAR_POISSON both NaN) and, far more
        # often, pixels that saturated only in a late group and kept a finite
        # ramp-fit rate (85% of SATURATED pixels on 10678 F480M NRCBLONG,
        # _cal and _destreak_crf alike).  The DQ alone cannot tell a real
        # saturated core from that over-flag -- but the fit can.
        # 0.5x margin for wing-fit scatter on borderline saturation.  Rejects
        # are handed to the daophot channel: they are persisted to
        # *_satstar_rejected.fits with reject_reason='implied_peak_gate', and
        # cataloging._gate_reject_handoff_xy exempts the daophot fit at that
        # position from the near-saturation filter (their cores still carry
        # any-group SATURATED DQ, which used to delete the fit -- #925).
        # MIRI and forced sources are excluded.
        if (not _is_miri and not forced_source
                and result is not None and _sev_floor and _sev_floor > 0):
            try:
                _xf = float(np.atleast_1d(result['x_fit'])[0])
                _yf = float(np.atleast_1d(result['y_fit'])[0])
            except (KeyError, IndexError, TypeError, ValueError):
                _xf = _yf = np.nan
            _implied = (satstar_implied_peak(flux, _psf_for_fit, _xf, _yf)
                        if np.isfinite(_xf) and np.isfinite(_yf) else np.nan)
            # OBSERVED-PEAK second chance: narrow-band wing fits UNDER-estimate
            # (F187N/F212N bias 0.5-0.7 at deep masks), halving the implied
            # peak and wrongly rejecting REAL deep satstars (brick F187N: only
            # 157 satstars survived vs ~300 real).  A genuinely saturated star
            # always shows near-full-well pixels in its cutout (recovered rim
            # or unflagged shoulder), so require BOTH the model-implied AND
            # the observed unmasked peak to fall below the threshold before
            # rejecting.  Fakes stay rejected (their observed peaks are far
            # below the floor by construction).
            # SATSTAR_OBS_PK_FROM_CRF: read the observed peak from the crf
            # values, not from the ZEROFRAME rewrite (R*group0).
            _obs_pk = satstar_observed_peak(
                cutout, mask,
                None if _zf_rewrite_delta is None
                else _zf_rewrite_delta[y0:y1, x0:x1])
            _implied_diag = _implied
            _obs_pk_diag = _obs_pk
            if (accept_source
                    and np.isfinite(_implied) and _implied < 0.5 * float(_sev_floor)
                    and not (np.isfinite(_obs_pk)
                             and _obs_pk >= 0.5 * float(_sev_floor))):
                if _position_only:
                    # A sibling seed is EXPECTED to fail this gate: it exists
                    # precisely because this exposure did not see the star
                    # saturated.  Rejecting it would throw away the position
                    # measurement it was created to provide, and keeping its
                    # flux would be the over-substitution the gate guards
                    # against -- so keep the row and bar it from the flux.
                    _vprint(f"Satstar severity gate: sibling-seeded source "
                            f"kept POSITION-ONLY (model peak {_implied:.0f} "
                            f"< {_sev_floor:g}; flux barred)")
                else:
                    print(f"Satstar severity gate: REJECT fitted 'satstar' whose "
                          f"model peak {_implied:.0f} MJy/sr cannot reach the "
                          f"{_sev_floor:g} saturation level (flux_fit={flux:.3g}; "
                          f"over-flagged unsaturated star -> daophot channel)",
                          flush=True)
                    accept_source = False
                    _reject_reason = 'implied_peak_gate'
        if forced_source and result is not None:
            xcent = np.asarray(result['xcentroid'], dtype=float)
            ycent = np.asarray(result['ycentroid'], dtype=float)
            accept_source = np.all(np.isfinite(xcent)) and np.all(np.isfinite(ycent))

        # POST-FIT coadd gate (MIRI, in-FOV): the pre-fit seed gate measures at
        # the DQ-component centroid, but the fit can DRIFT several px onto a
        # faint extended-emission pit (the component centroid is pulled toward a
        # bright neighbour or merged DQ blob, so the seed passes, then the fit
        # settles on the phantom).  Re-check the prominence+faint-core gate on
        # the deep coadd at the FITTED position so a drifted phantom is rejected
        # where its model actually lands.  Real saturated stars (incl. deeply-
        # saturated zeroed cores) keep core>=1191 via the adaptive wing ring;
        # phantoms that drifted off-seed read core~700.  Forced sources are
        # exempt (their position is locked, not fit-driven).
        if (_is_miri and accept_source and not forced_source
                and result is not None):
            # Per-frame FALLBACK (2026-06-23): on a field's FIRST run the deep
            # coadd data_i2d does not exist yet, so seed_gate_image is None and
            # this whole post-fit gate used to be SKIPPED -- letting FAKE bright
            # satstars (huge model on faint emission) survive (2526 cloud-c
            # filament: flux 4.4e6 on data ~340; sickle worked only because its
            # coadd pre-existed).  The FAKE-BRIGHT check is robust on the
            # per-frame SCI too (a real bright star's local peak is bright there
            # as well), so fall back to ``data``/``ww`` for it.  The noisier
            # prominence/core/conc/oversub coadd metrics stay coadd-ONLY.
            _pf_img = seed_gate_image if seed_gate_image is not None else data
            _pf_ww = seed_gate_wcs if seed_gate_wcs is not None else ww
            _have_coadd = (seed_gate_image is not None and seed_gate_wcs is not None)
            try:
                _xc = float(np.atleast_1d(result['xcentroid'])[0])
                _yc = float(np.atleast_1d(result['ycentroid'])[0])
                _sky = ww.pixel_to_world(_xc, _yc)
                _cx, _cy = _pf_ww.world_to_pixel(_sky)
                # CAP sat_area for the prominence radius (2026-06-21).  A spurious
                # DQ-SATURATED cluster (detector artifact: sat_area 8000-20000 of
                # flagged-but-finite ~1100 pixels) makes r_sat=sqrt(area/pi) grow
                # to 50-80 px, so the prominence "core" max grabs a DISTANT real
                # star -> prom inflates to 30-106 and the phantom (140k-727k model
                # on ~1100 data) slips the gate.  Cap at 1600 (~22px radius): real
                # saturated stars (A/B sat_area<=1572, pillar bright within ~22px)
                # are unaffected, but a fake's 22px-radius core is just its own
                # ~1100 data -> prom<8 -> rejected.
                _capped_sa = (min(int(src_sat_area), 1600)
                              if src_sat_area is not None else src_sat_area)
                # prominence/core/conc are calibrated on the noise-averaged COADD;
                # on the noisier per-frame fallback they over-reject real stars,
                # so measure them ONLY when the coadd is available.
                if _have_coadd:
                    _pp, _cc = _seed_prominence(seed_gate_image, (float(_cy), float(_cx)),
                                                _capped_sa, robust=seed_prominence_robust)
                    _kk = _seed_concentration(seed_gate_image, (float(_cy), float(_cx)),
                                              _capped_sa)
                    # SMALL-RADIUS prominence/core (2026-06-23).  The sat_area-
                    # scaled radius is REQUIRED for genuinely huge saturated stars
                    # (their core is zeroed out to ~22px; a small ring sits inside
                    # the zeroed core -> NaN -> kept).  But for a FAKE on extended
                    # emission the spurious DQ-SATURATED footprint is just as large,
                    # so the capped (1600 -> ~22px) ring reaches a NEIGHBOURING real
                    # star and inflates prominence past the cut (2526 FAKE-1: prom
                    # 0.9 at r~11px but 49 at r~22px -> wrongly kept).  Also measure
                    # at a small FIXED radius: a fake reads low here (its own faint
                    # emission), while a huge real star reads NaN (zeroed core ->
                    # kept) and a normal star reads high.  Reject if the small-radius
                    # value is FINITE and below threshold.
                    _pp_s, _cc_s = _seed_prominence(seed_gate_image,
                                                    (float(_cy), float(_cx)),
                                                    _SEED_SMALL_SAT_AREA,
                                                    robust=seed_prominence_robust)
                else:
                    _pp = _cc = _kk = _pp_s = _cc_s = np.nan
                # Over-subtraction ratio: model peak over the deep coadd data at
                # the fit position -- the most direct test for a model that would
                # gouge a pit.  Real stars read <=~0.5, phantoms and runaways
                # >=4, with no overlap, and it catches what concentration cannot
                # (a bright knot looks compact but reads ~100 here).  Do NOT
                # tighten seed_oversub_ratio (3.0) toward 1: a correctly
                # peak-capped real satstar reads ~1.5, and cutting there would
                # delete it and leave it unsubtracted.
                # The denominator must be the adaptive core peak (_cc), not a 3x3
                # box at the centre: a star saturated in most frames is clipped
                # even in the coadd, so a 3x3 centre reads low and the gate then
                # deletes the real star.  Falls back to the 3x3 centre if _cc is
                # unmeasurable.
                _ix, _iy = int(round(float(_cx))), int(round(float(_cy)))
                _gny, _gnx = _pf_img.shape
                _dpk = float(_cc) if (np.isfinite(_cc) and _cc > 0) else np.nan
                if not (np.isfinite(_dpk) and _dpk > 0):
                    if 1 < _ix < _gnx - 1 and 1 < _iy < _gny - 1:
                        _dwin = _pf_img[_iy - 1:_iy + 2, _ix - 1:_ix + 2]
                        _fin = np.isfinite(_dwin) & (_dwin != 0)
                        if _fin.any():
                            _dpk = float(np.nanmax(_dwin[_fin]))
                _mpk = float(np.nanmax(model_image)) if np.isfinite(model_image).any() else np.nan
                # Fake-bright gate: a source claiming a very bright model must be
                # backed by a bright coadd peak within 6 px.  Some phantoms sit on
                # smooth emission with no local peak yet get fit at 1e4-6e5 on
                # data of ~1000, and they slip past every other gate (a big
                # spurious sat_area sends them down the large-PSF branch).  Real
                # bright saturated stars have >=6000 within 6 px even when the
                # centre is NaN; these fakes stay under ~2300.  Fixed small radius
                # so an inflated sat_area cannot reach a neighbour.  Only tests
                # sources claiming a bright model, so under-subtracted real stars
                # are unaffected.
                _lpk = np.nan
                _lr = 6
                if _lr < _ix < _gnx - _lr and _lr < _iy < _gny - _lr:
                    _lwin = _pf_img[_iy - _lr:_iy + _lr + 1,
                                    _ix - _lr:_ix + _lr + 1]
                    _lfin = np.isfinite(_lwin) & (_lwin != 0)
                    if _lfin.any():
                        _lpk = float(np.nanmax(_lwin[_lfin]))
                # Genuine-saturation exemption: a real saturated star has an
                # unrecoverable NaN/zero (DO_NOT_USE) core in the PER-FRAME SCI
                # (``data`` retains it; the coadd fills it via dithers).  Check a
                # small radius around the FIT position in the frame.
                _has_satcore = False
                _fx, _fy = int(round(_xc)), int(round(_yc))
                _dny, _dnx = data.shape
                if 2 < _fx < _dnx - 2 and 2 < _fy < _dny - 2:
                    _ccut = data[_fy - 2:_fy + 3, _fx - 2:_fx + 3]
                    _has_satcore = bool(np.any(~np.isfinite(_ccut))
                                        or np.any(_ccut == 0))
                _fake_bright = is_fake_bright(
                    _mpk, _lpk, model_min=seed_fake_model_min,
                    localpk_max=seed_fake_localpk_max,
                    has_saturated_core=_has_satcore)
                # The over-subtraction ratio compares the model PEAK to the coadd
                # core.  For a LARGE-PSF in-FOV fit the model peak is the star's
                # TRUE (unclipped) brightness while the coadd core is saturation-
                # clipped + dither-diluted, so model/core is legitimately huge --
                # this gate would wrongly DELETE every correctly-fit bright
                # saturated star.  Skip it for _use_large_infov (prom/core/conc
                # still apply; ssr_ratio guards genuine over-fits).
                _oversub = (_have_coadd and (not _use_large_infov)
                            and seed_oversub_ratio and seed_oversub_ratio > 0
                            and np.isfinite(_mpk) and np.isfinite(_dpk) and _dpk > 0
                            and _mpk > seed_oversub_ratio * _dpk)
                # coadd-only metrics (prom/core/conc/oversub) gate ONLY when the
                # coadd is present; the fake-bright check runs on the per-frame
                # fallback too (it is the #1-harm failure and is robust there).
                _coadd_bad = (_have_coadd and (
                        (seed_prominence_min and seed_prominence_min > 0
                         and np.isfinite(_pp) and _pp < seed_prominence_min)
                        or (seed_core_min and seed_core_min > 0
                            and np.isfinite(_cc) and _cc < seed_core_min)
                        or (seed_conc_min and seed_conc_min > 0
                            and np.isfinite(_kk) and _kk < seed_conc_min)
                        # small-radius prominence/core: catches fakes whose
                        # inflated sat_area ring reaches a neighbour (NaN here for
                        # huge real stars -> kept)
                        or is_small_radius_emission_phantom(
                            _pp_s, _cc_s, prom_min=seed_prominence_min,
                            core_min=seed_core_min)
                        or _oversub))
                _bad = _coadd_bad or _fake_bright
                if _bad:
                    accept_source = False
                    print(f"Post-fit {'coadd' if _have_coadd else 'per-frame'} "
                          f"gate (MIRI): rejecting source {ii+1} "
                          f"-- phantom/knot/over-fit (prom={_pp:.1f}, "
                          f"core={_cc:.0f}, conc={_kk:.1f}, localpk={_lpk:.0f}, "
                          f"model/data="
                          f"{(_mpk/_dpk if (np.isfinite(_mpk) and np.isfinite(_dpk) and _dpk>0) else float('nan')):.1f}"
                          f"{' FAKE-BRIGHT' if _fake_bright else ''}"
                          f"; thresh prom{seed_prominence_min}/core{seed_core_min}/"
                          f"conc{seed_conc_min}/oversub{seed_oversub_ratio}/"
                          f"fake(model>{seed_fake_model_min:.0f}&localpk<{seed_fake_localpk_max:.0f}))",
                          flush=True)
            except Exception:
                pass

        # POST-FIT BRIGHT-PHANTOM gate (MIRI, in-FOV, auto-detected only).  A
        # spurious super-bright satstar on saturated extended emission (W51 F770W:
        # real stars + emission knots saturate into one connected ~1e5-px blob, so
        # every pre-fit gate ranks the phantom >= a real star) is caught only by
        # its very bright flux PLUS a badly structured residual (ssr_ratio) or an
        # enormous flux-from-faint-seed extrapolation (flux/flux_init).  Forced /
        # user-seeded sources are exempt (position locked, trusted).  OFF unless
        # phantom_flux_floor>0 (launcher-set for MIRI).  See is_bright_flux_phantom.
        if (_is_miri and accept_source and not forced_source
                and result is not None
                and phantom_flux_floor and phantom_flux_floor > 0):
            _pf_init = (float(np.atleast_1d(result['flux_init'])[0])
                        if 'flux_init' in result.colnames else float('nan'))
            if is_bright_flux_phantom(flux, _pf_init, ssr_ratio,
                                      flux_floor=phantom_flux_floor,
                                      ssr_max=phantom_ssr_max,
                                      ratio_max=phantom_ratio_max):
                accept_source = False
                _pf_ratio = (flux / _pf_init
                             if (np.isfinite(_pf_init) and _pf_init > 0)
                             else float('nan'))
                print(f"Post-fit bright-phantom gate (MIRI): rejecting source "
                      f"{ii+1} -- spurious super-bright emission phantom "
                      f"(flux={flux:.2e} > {phantom_flux_floor:.0e}; "
                      f"ssr_ratio={ssr_ratio:.1f} (>{phantom_ssr_max:g}?) or "
                      f"flux/flux_init={_pf_ratio:.0f} (>{phantom_ratio_max:g}?))",
                      flush=True)

        if result is not None:
            # Gate-diagnostic columns (persisted for the strip-taper analysis
            # and the pair-consistency merge logic; NaN where not computed).
            result['seed_kind'] = str(_seed_kind)
            # POSITION-ONLY (#925 item 3): this row's position joins the
            # cross-exposure ensemble; its flux never reaches the catalog.
            # merge_catalogs keeps such a row out of flux_med_fit,
            # flux_median_fit (the adopted flux_fit) and std_flux_fit,
            # out of the dedup representative, and out of replace_saturated.
            result['position_only'] = bool(_position_only)
            result['sat_severity_floor'] = (float(_sev_floor)
                                            if _sev_floor else np.nan)
            result['satstar_implied_peak'] = _implied_diag
            result['satstar_observed_peak'] = _obs_pk_diag

        if accept_source:
            # FLAT-TOPPED CORE (MIRI in-FOV, env-gated).  The gates above used
            # the peaked amp*PSF model_image; now, before it is subtracted,
            # replace it inside the saturated PLATEAU by the (bg-subtracted)
            # data so the core residual -> ~0 (no under-sub ring / over-sub
            # divot).  bg2d is required (defines the bg-subtracted data =
            # cutout_fit) and forced sources are exempt (off-FOV; no core to
            # flat-top).  OFF unless MIRI_SATSTAR_FLATTOP=1.
            if (satstar_flattop and _is_miri and not forced_source
                    and bg2d is not None):
                # Geometric core+shoulder mask (amplitude-independent): a radius
                # from the fit centre = saturated-footprint radius + k*FWHM.  The
                # peak-cap holds the model at the coadd-core level so an
                # amplitude-only plateau misses the under-sub RING just outside
                # the saturated core; this covers it.  k via
                # MIRI_SATSTAR_FLATTOP_SHOULDER_FWHM (default 2.0).
                _ft_k = float(os.environ.get(
                    'MIRI_SATSTAR_FLATTOP_SHOULDER_FWHM', 2.0))
                _r_core = np.sqrt(max(int(src_sat_area or 0), 1) / np.pi)
                _r_ft = _r_core + _ft_k * float(fwhm_pix)
                _cy_ft = (float(result['y_fit'][0]) if len(result)
                          else float(y_init))
                _cx_ft = (float(result['x_fit'][0]) if len(result)
                          else float(x_init))
                _yy_ft, _xx_ft = np.mgrid[0:cutout.shape[0], 0:cutout.shape[1]]
                _core_mask_ft = (np.hypot(_xx_ft - _cx_ft, _yy_ft - _cy_ft)
                                 <= _r_ft)
                _mi_ft = flattop_satstar_model(model_image, cutout_fit,
                                               satstar_flattop_frac,
                                               core_mask=_core_mask_ft)
                _dpk_ft = float(np.nanmax(model_image)) if np.isfinite(model_image).any() else np.nan
                print(f"  [miri flat-top] src {ii+1}: plateau data-subtract "
                      f"(R={_r_ft:.1f}px, model peak {_dpk_ft:.0f} -> "
                      f"{float(np.nanmax(_mi_ft)):.0f}, frac={satstar_flattop_frac})",
                      flush=True)
                model_image = _mi_ft
            # STPSF model for a split fit (opt-in).  The gates above judged the
            # hybrid model the catalog flux belongs to, so the accept decision
            # does not depend on the switch.
            if _split_subtract_stpsf and not forced_source:
                model_image = _split_subtraction_image(
                    model_image, result,
                    psf_in_cutout_coords(_split_pos_grid, x0, y0))
            # Only accumulate the per-source model into the global
            # full_model_image AFTER passing all gates.  Previously this
            # accumulation happened before the accept check, so a rejected
            # bad fit still corrupted the cumulative satstar model.
            full_model_image[y0:y1, x0:x1] += model_image
            # BRIGHTNESS-SCALED MODEL FOOTPRINT (MIRI).  The model is rendered
            # only over the small +-pad FIT cutout, so a BRIGHT star's PSF wings
            # are truncated at the box -> a hard SQUARE edge in the model/residual
            # (user-reported, sgrb2).  The FIT stays in the small box (stable),
            # but the bright star should be SUBTRACTED with a footprint big enough
            # to contain its wings.  Re-render the accepted model out to where its
            # wing falls below a noise floor (radius grows with brightness, capped
            # at the PSF grid FOV) and add ONLY the region exterior to the cutout
            # (interior already added above -> no double count).  Gated by
            # MIRI_SATSTAR_RENDER_FOOTPRINT (default 1).
            if (_is_miri and not forced_source
                    and int(os.environ.get('MIRI_SATSTAR_RENDER_FOOTPRINT', 1))):
                try:
                    _wfloor = float(os.environ.get('MIRI_SATSTAR_WING_FLOOR', 5.0))
                    _maxhalf = int(min(512,
                        min(_psf_for_model.data.shape[-2:])
                        // (2 * int(max(1, getattr(_psf_for_model,
                                                   'oversampling', [1])[0])))))
                    for _xf, _yf, _fl in zip(result['x_fit'], result['y_fit'],
                                             result['flux_fit']):
                        if not np.isfinite(_fl):
                            continue
                        _peak = float(_psf_for_model.evaluate(
                            np.array([float(_xf)]), np.array([float(_yf)]),
                            float(_fl), float(_xf), float(_yf))[0])
                        # ~r^-3 diffraction wing reaches _wfloor at this radius
                        _rh = (int(pad * (max(1.0, _peak / _wfloor)) ** (1.0 / 3.0))
                               if _peak > _wfloor else pad)
                        _rh = int(np.clip(_rh, pad, _maxhalf))
                        if _rh <= pad:
                            continue
                        _gcx = x0 + float(_xf)
                        _gcy = y0 + float(_yf)
                        _Y0 = int(max(0, _gcy - _rh)); _Y1 = int(min(data.shape[0], _gcy + _rh))
                        _X0 = int(max(0, _gcx - _rh)); _X1 = int(min(data.shape[1], _gcx + _rh))
                        _yb, _xb = np.mgrid[_Y0:_Y1, _X0:_X1]
                        _wing = np.maximum(_psf_for_model.evaluate(
                            _xb - x0, _yb - y0, float(_fl), float(_xf), float(_yf)), 0)
                        _ext = np.ones(_wing.shape, dtype=bool)
                        _iy0 = max(_Y0, y0); _iy1 = min(_Y1, y1)
                        _ix0 = max(_X0, x0); _ix1 = min(_X1, x1)
                        if _iy1 > _iy0 and _ix1 > _ix0:
                            _ext[_iy0 - _Y0:_iy1 - _Y0, _ix0 - _X0:_ix1 - _X0] = False
                        full_model_image[_Y0:_Y1, _X0:_X1][_ext] += _wing[_ext]
                        data_working[_Y0:_Y1, _X0:_X1][_ext] -= _wing[_ext]
                except (ValueError, TypeError, IndexError) as _wex:
                    print(f"satstar wing-render skipped src {ii+1}: {_wex}",
                          flush=True)
            # mark pixels this accepted fit actually used (unmasked in its window)
            try:
                flag_img[y0:y1, x0:x1][~mask] |= 4
            except (ValueError, NameError):
                pass
            # Also subtract from the working copy so subsequent fits in
            # this loop don't see this source's PSF wings (iterative
            # subtraction; pairs ordered by ``sat_area`` desc so the
            # brightest fits first and gets clean data).
            data_working[y0:y1, x0:x1] -= model_image
            if forced_source:
                _vprint(f"Accepting forced outside-FOV source {ii+1} with flux={flux}, fluxerr={fluxerr}, snr={snr}, "
                      f"sidelobe_resid_sigma={sidelobe_resid_sigma:.2f}, ssr_ratio={ssr_ratio:.3f}", flush=True)
            else:
                _vprint(f"Accepting source {ii+1} with flux={flux}, fluxerr={fluxerr}, snr={snr}, "
                      f"sidelobe_resid_sigma={sidelobe_resid_sigma:.2f}, ssr_ratio={ssr_ratio:.3f}", flush=True)
            result['wingcal_rmask'] = _wingcal_rmask
            if index == 0:
                base_tab = result
            else:
                base_tab = table.vstack([base_tab, result])

            index += 1
        else:
            _vprint(f"Skipping source {ii+1}: "
                  f"snr={snr}, fluxerr={fluxerr}, qfit={qfit}, "
                  f"sidelobe_resid_sigma={sidelobe_resid_sigma:.2f}, "
                  f"ssr_ratio={ssr_ratio:.3f}", flush=True)
            if result is not None:
                _rej = result.copy()
                _rej['reject_reason'] = _reject_reason or 'unspecified'
                _rejected_rows.append(_rej)

    # Per-frame summary (retains the accept/skip signal the now-silenced
    # per-source _vprint lines carried; SATSTAR_LOG_VERBOSE=1 restores detail).
    print(f"Satstar summary: {index}/{nsource} sources accepted, "
          f"{len(_rejected_rows)} rejected", flush=True)

    # NOTE: a pass-2 leave-one-out refit was attempted on 2026-05-14 but
    # produced catastrophically low fluxes for the brightest sources
    # (e.g. 1.37e6 -> 6.7e3 on the 0310g_00002 demo) — total model flux
    # dropped 60%.  Root cause not fully diagnosed; suspect that adding
    # back a single source's pass-1 PSF model to a working image whose
    # other sources had wing-contaminated (over-fit) fluxes does NOT
    # reconstruct the leave-one-out data correctly.  Reverted; single-
    # pass iter-subtract + r=2-10 gate handles 5/7 of the user's cyan
    # markers cleanly.  Remaining close-pair members ((560,280) and
    # (503,142)) still need attention; future work = proper joint fit
    # via PSFPhotometry multi-row init_params + SourceGrouper.

    # Publish gate-REJECTED candidates (not subtracted, not in the returned
    # catalog) via the same builtins side-channel as satstar_model/resid so
    # remove_saturated_stars can persist them for the strip-taper flagging.
    try:
        builtins.satstar_rejected = (table.vstack(_rejected_rows)
                                     if _rejected_rows else None)
    except Exception as _rej_err:
        print(f"WARNING: could not assemble rejected-satstar table: "
              f"{type(_rej_err).__name__}: {_rej_err}", flush=True)
        builtins.satstar_rejected = None

    # if base_tab is not defined, return None
    # this happens if no saturated stars are found
    if index == 0:
        print('No saturated stars found after processing all sources', flush=True)
        return None
    else:
        if 'x_0' not in base_tab.colnames and 'xcentroid' in base_tab.colnames:
            base_tab['x_0'] = base_tab['xcentroid']
        if 'y_0' not in base_tab.colnames and 'ycentroid' in base_tab.colnames:
            base_tab['y_0'] = base_tab['ycentroid']
        # Record this frame's footprint center so cross-frame reconciliation
        # (reconcile_outside_fov_satstar_fluxes) can pick the nearest detector
        # to an out-of-field star.  Use the full frame's pixel center.
        # Store as float RA/Dec (deg) keys so they survive the FITS round-trip
        # (a SkyCoord object cannot serialise to a FITS header card).
        try:
            _ny_full, _nx_full = data.shape
            _dc = ww.pixel_to_world((_nx_full - 1) / 2.0, (_ny_full - 1) / 2.0)
            if isinstance(_dc, SkyCoord):
                _icrs = _dc.icrs
                base_tab.meta['DET_RA'] = float(_icrs.ra.deg)
                base_tab.meta['DET_DEC'] = float(_icrs.dec.deg)
        except Exception as ex:
            log.warning(f"Could not record det_center in satstar table meta: {ex}")
        # WING SELF-CALIBRATION: correct the catalog fluxes for the frame's
        # measured wing-fit bias (STPSF wing deficit); the model/residual keep
        # the raw amplitudes (they subtract the observed wings cleanly).
        try:
            _inst_wc = 'MIRI' if header['INSTRUME'].lower() == 'miri' else 'NIRCam'
            _, _fwhm_wc = get_fwhm(header, instrument_replacement=_inst_wc)
        except Exception:
            _fwhm_wc = 2.0
        base_tab = apply_wing_selfcal(
            base_tab, data - full_model_image, err_working, saturated,
            big_grid, fwhm_pix=float(_fwhm_wc),
            severity_floor=float(_sev_floor or 0.0),
            filtername=get_filtername(header))
        # Opt-in uncapped catalog flux (#1186): catalog only, model unchanged.
        base_tab = apply_uncapped_flux(base_tab, get_filtername(header))
        # Opt-in F150W wing multiplier (#1036): catalog only, model unchanged.
        base_tab = apply_wing_multiplier(base_tab, get_filtername(header))
        # The per-source loop above works in stamp coordinates; from here on
        # the table is a catalog, so x_fit/y_fit/x_init/y_init become detector
        # pixels, the stamp values keep their own *_cutout columns, and id is
        # a running index (#949).
        base_tab = finalize_satstar_columns(base_tab)
        stamp_deblend_stats(base_tab.meta, _dbl_stats)
        builtins.satstar_table = base_tab
        builtins.satstar_model = full_model_image
        builtins.satstar_resid = data - full_model_image
        builtins.satstar_flagimg = flag_img
        return base_tab


def wingcal_calibrator_table(measurements, header):
    """The table a frame's ``*_wingcal_calibrators.fits`` holds.

    ``measurements``: the buckets ``apply_wing_selfcal`` published
    (``rmask_px``, ``ratio_median``, ``n_stars``, ``ratio_madstd``), or None
    when the frame measured none, which gives an empty table.  The meta
    carries the frame ``header``, the PSF model the frame's satstar fit used
    (``satstar_psf_provenance_meta``) and the measurement method
    (``WCMETHOD``, ``wingcal.wingcal_method_signature``), which
    ``merge_catalogs.select_wingcal_calibrator_files`` reads to keep files
    measured another way, or by an earlier run, out of the pool.

    ``WCFILT`` records the bandpass the header names.  A header that names
    none (``get_filtername`` raises ``ValueError``) gets ``WCFILT`` and
    ``PSFMODEL`` set to ``'UNKNOWN'``: the file is still written and
    stamped, because this is provenance, and provenance must not stop the
    satstar step.  Such a file is never held (``wingcal_hold_radius`` matches
    no filter for it)."""
    if measurements is None or len(measurements) == 0:
        tab = empty_calibrator_table()
    else:
        tab = measurements
    tab.meta.update(header)
    try:
        filtername = get_filtername(header)
    except ValueError as err:
        print(f"wingcal_calibrator_table: {err}; recording the filter and "
              f"PSF model as UNKNOWN", flush=True)
        filtername = None
    if filtername is None:
        tab.meta['WCFILT'] = 'UNKNOWN'
        tab.meta['PSFMODEL'] = 'UNKNOWN'
    else:
        tab.meta['WCFILT'] = filtername
        try:
            _det = _psf_provenance_detector(header)
        except KeyError:
            # no DETECTOR key: record every detector applied for the filter
            _det = None
        tab.meta.update(satstar_psf_provenance_meta(filtername, detector=_det))
    tab.meta[WINGCAL_METHOD_KEY] = wingcal_method_signature()
    return tab


def _wing_selfcal(data, err, sat_mask, psf_grid, radii, *, fwhm_pix=2.0,
                  peak_lo=None, peak_hi=None, severity_floor=0.0,
                  n_stars_max=30, min_stars=8, edge=110):
    """Per-frame WING-FIT self-calibration: measure the bias of masked-core
    PSF fitting on BRIGHT UNSATURATED stars in this very frame.

    The satstar amplitude comes from fitting the STPSF model to the wings
    (core masked).  Measured on Brick F182M (two detectors, ~60 stars): the
    real PSF carries 10-25% MORE wing flux relative to its core than the
    STPSF model (the model Airy troughs are too deep), so wing-only fits are
    systematically too BRIGHT -- bias(r_mask) = 1.02/1.11/1.20/1.27 at
    r_mask = 3/4/8/12 px and still rising, while the unmasked control fit is
    1.004.  The bias is per-filter (F187N shows none at small radii) and
    varies ~3-10% frame-to-frame, so a static correction table is unsafe:
    calibrate on each frame from its own bright unsaturated stars, fitting
    each once normally (truth) and once with the core masked to each satstar
    effective mask radius.  Median ratio precision ~ madstd/sqrt(K) ~= 3-5%
    for K ~= 20-40, removing a 0.1-0.5+ mag systematic.

    Returns dict {radius_px: (median_ratio, n_stars, madstd)} for the
    requested ``radii`` (empty dict when calibration is impossible).
    """
    from photutils.detection import DAOStarFinder
    from astropy.stats import sigma_clipped_stats, mad_std as _madstd

    if peak_hi is None:
        peak_hi = 0.875 * severity_floor if severity_floor > 0 else 0.0
    if peak_lo is None:
        peak_lo = 0.12 * severity_floor if severity_floor > 0 else 0.0
    if not (peak_hi > peak_lo > 0):
        print("wing-selfcal: no usable peak window (severity floor unset); "
              "skipping", flush=True)
        return {}

    bad = ~np.isfinite(data)
    _, med, std = sigma_clipped_stats(data[~bad], sigma=3.0, maxiters=5)
    dao = DAOStarFinder(threshold=10 * std, fwhm=fwhm_pix, exclude_border=True)
    cat = dao(np.nan_to_num(data - med), mask=bad)
    if cat is None or len(cat) == 0:
        print("wing-selfcal: no detections; skipping", flush=True)
        return {}
    xc = 'x_centroid' if 'x_centroid' in cat.colnames else 'xcentroid'
    yc = 'y_centroid' if 'y_centroid' in cat.colnames else 'ycentroid'
    x = np.asarray(cat[xc], dtype=float)
    y = np.asarray(cat[yc], dtype=float)
    peak = np.asarray(cat['peak'], dtype=float)

    ny, nx = data.shape
    cand = np.where((peak > peak_lo) & (peak < peak_hi)
                    & (x > edge) & (x < nx - edge)
                    & (y > edge) & (y < ny - edge))[0]
    sy, sx = np.nonzero(sat_mask) if sat_mask is not None else ([], [])
    sel = []
    for i in cand:
        d2 = (x - x[i]) ** 2 + (y - y[i]) ** 2
        d2[i] = np.inf
        if np.any((d2 < 20 ** 2) & (peak > 0.05 * peak[i])):
            continue
        if np.any((d2 < 60 ** 2) & (peak > 0.3 * peak[i])):
            continue
        if len(sx) and np.any((np.asarray(sx) - x[i]) ** 2
                              + (np.asarray(sy) - y[i]) ** 2 < 40 ** 2):
            continue
        sel.append(i)
    if len(sel) < 2:
        print(f"wing-selfcal: only {len(sel)} isolated bright unsaturated "
              f"star(s) (need >=2 to measure); skipping", flush=True)
        return {}
    if len(sel) < min_stars:
        # Below the per-frame APPLICATION threshold, but still MEASURE: the
        # per-star ratios are persisted and pooled across frames per
        # (filter, detector) -- the pooled C(r) is the fallback calibration
        # for frames like these (GC LW frames essentially never reach 8
        # isolated calibrators, which left the LW bands uncalibrated).
        print(f"wing-selfcal: only {len(sel)} isolated bright unsaturated "
              f"star(s) (<{min_stars}): measuring for the cross-frame pool; "
              f"per-frame application will be skipped", flush=True)
    sel = np.array(sel)[np.argsort(peak[np.array(sel)])[::-1]][:n_stars_max]
    localbkg = LocalBackground(25, 50)

    def _fit(xi, yi, fmask, fit_shape, fixed):
        m = psf_grid.copy()
        # the satstar loop sets position BOUNDS on the shared grid object;
        # a stale bound anchored to the last satstar makes every fit here
        # fail silently -- reset all constraints.
        for par in ('x_0', 'y_0', 'flux'):
            getattr(m, par).bounds = (None, None)
            getattr(m, par).fixed = False
        m.x_0.fixed = fixed
        m.y_0.fixed = fixed
        phot = PSFPhotometry(psf_model=m, fit_shape=(fit_shape, fit_shape),
                             localbkg_estimator=localbkg, aperture_radius=5)
        init = table.Table({'x_init': [xi], 'y_init': [yi]})
        try:
            res = phot(data, error=err, mask=fmask, init_params=init)
            f = float(res['flux_fit'][0])
            # A non-positive MASKED fit is a real (noisy) measurement of the
            # wings: dropping it biases the bucket median high (#1041).  The
            # truth fit is required to be positive by the caller.
            return f if np.isfinite(f) else np.nan
        except Exception:
            return np.nan

    yy, xx = np.mgrid[0:ny, 0:nx]
    truths = {}
    for i in sel:
        truths[i] = _fit(x[i], y[i], bad, 11, False)
    good = [i for i in sel if np.isfinite(truths[i]) and truths[i] > 0]
    print(f"wing-selfcal: {len(sel)} calibration star(s), {len(good)} good "
          f"truth fit(s)", flush=True)
    out = {}
    for r in sorted(set(int(round(min(max(rr, 3), 30))) for rr in radii
                        if np.isfinite(rr))):
        fs = int(min(4 * r + 21, 101)) | 1
        ratios = []
        for i in good:
            cm = ((xx - x[i]) ** 2 + (yy - y[i]) ** 2) < r ** 2
            f = _fit(x[i], y[i], bad | cm, fs, True)
            if np.isfinite(f) and truths[i] > 0:
                ratios.append(f / truths[i])
        if len(ratios) >= 2:
            ratios = np.array(ratios)
            out[r] = (float(np.median(ratios)), len(ratios),
                      float(_madstd(ratios)))
        else:
            print(f"wing-selfcal: r={r}px only {len(ratios)} usable masked "
                  f"fit(s) (<2); bucket dropped", flush=True)
    if out:
        print("wing-selfcal: " + "; ".join(
            f"r={r}px ratio={v[0]:.3f}+/-{v[2]:.3f} (n={v[1]})"
            for r, v in sorted(out.items())), flush=True)
    return out


def apply_wing_selfcal(base_tab, data_sub, err, sat_mask, psf_grid, *,
                       fwhm_pix=2.0, severity_floor=0.0, filtername=None):
    """Correct satstar CATALOG fluxes for the wing-fit bias measured on this
    frame (see _wing_selfcal).  The rendered/subtracted MODEL keeps the raw
    fitted amplitude on purpose: the fit matched the observed wings, so
    model-with-raw-flux subtracts the wings cleanly; only the total-flux
    NUMBER is biased by the model's wing deficit.  Adds columns
    ``flux_fit_raw``, ``wingcal_ratio``; divides ``flux_fit`` and
    ``flux_err`` by the per-star interpolated ratio.  Env
    SATSTAR_WINGCAL=0 disables.

    Only buckets whose median has a standard error <= SATSTAR_WINGCAL_MAX_SE
    (default 0.05) are applied, and the interpolation is anchored at
    C(0) = 1 (see :mod:`jwst_gc_pipeline.photometry.wingcal`, #1041).  When
    no bucket passes, the per-frame correction is skipped and the rows keep
    ``wingcal_ratio == 1``, which leaves them to the pooled fallback.
    Buckets beyond ``filtername``'s hold radius
    (``SATSTAR_WINGCAL_HOLD_R``, :func:`~jwst_gc_pipeline.photometry.wingcal.wingcal_hold_radius`)
    are measured and persisted but not applied, as in the pooled fallback."""
    if os.environ.get('SATSTAR_WINGCAL', '1') in ('0', 'false', 'False'):
        return base_tab
    if base_tab is None or 'wingcal_rmask' not in base_tab.colnames:
        return base_tab
    rmask = np.asarray(base_tab['wingcal_rmask'], dtype=float)
    want = rmask[np.isfinite(rmask)]
    if want.size == 0:
        print("wing-selfcal: no in-FOV satstars with a mask radius; skipping",
              flush=True)
        return base_tab
    print(f"wing-selfcal: calibrating {len(base_tab)} satstar(s), mask radii "
          f"{np.nanmin(want):.1f}-{np.nanmax(want):.1f} px, severity floor "
          f"{severity_floor:g}", flush=True)
    cal = _wing_selfcal(data_sub, err, sat_mask, psf_grid,
                        radii=list(want), fwhm_pix=fwhm_pix,
                        severity_floor=severity_floor)
    base_tab['flux_fit_raw'] = np.asarray(base_tab['flux_fit'], dtype=float)
    base_tab['wingcal_ratio'] = np.ones(len(base_tab))
    # Publish the per-frame calibrator measurements (even sub-threshold ones)
    # via the builtins side-channel; remove_saturated_stars persists them for
    # the cross-frame per-(filter,detector) pool (the LW fallback).
    if cal:
        builtins.satstar_wingcal_measurements = table.Table(
            rows=[(int(r), v[0], int(v[1]), v[2]) for r, v in sorted(cal.items())],
            names=['rmask_px', 'ratio_median', 'n_stars', 'ratio_madstd'])
    else:
        builtins.satstar_wingcal_measurements = None
    _n_frame_cal = max((v[1] for v in cal.values()), default=0)
    if not cal or _n_frame_cal < 8:
        if cal:
            print(f"wing-selfcal: max bucket n={_n_frame_cal} < 8: measurements "
                  f"persisted for pooling; per-frame application skipped",
                  flush=True)
        return base_tab
    rs = np.array(sorted(cal))
    vs = np.array([cal[r][0] for r in rs])
    ns = np.array([cal[r][1] for r in rs])
    mads = np.array([cal[r][2] for r in rs])
    se = wingcal_bucket_se(mads, ns, ratio=vs,
                           rel_floor=wingcal_rel_floor(rs, vs, mads, ns))
    use = wingcal_passes_se_gate(se, ratio=vs)
    low = ~use & ~(vs >= WINGCAL_MIN_RATIO)
    for sel, why in ((~use & ~low, f"above the SE gate ({wingcal_max_se():g})"),
                     (low, f"below the minimum ratio ({WINGCAL_MIN_RATIO:g})")):
        if sel.any():
            print(f"wing-selfcal: bucket(s) {why} not applied: " + "; ".join(
                      f"r={r}px ratio={v:.3f} se={s:.3f}"
                      for r, v, s in zip(rs[sel], vs[sel], se[sel])),
                  flush=True)
    held = use & ~wingcal_hold_bucket_mask(rs, filtername)
    if held.any():
        print(f"wing-selfcal: C held at r={wingcal_hold_radius(filtername):g} px "
              f"(SATSTAR_WINGCAL_HOLD_R); bucket(s) "
              f"r={rs[held].astype(int).tolist()} not applied", flush=True)
        use = use & ~held
    if not use.any():
        print("wing-selfcal: no bucket passes the SE gate; per-frame "
              "application skipped", flush=True)
        return base_tab
    ratio = interp_wingcal_ratio(rmask, rs[use], vs[use])
    base_tab['wingcal_ratio'] = ratio
    base_tab['flux_fit'] = base_tab['flux_fit_raw'] / ratio
    if 'flux_err' in base_tab.colnames:
        base_tab['flux_err'] = np.asarray(base_tab['flux_err'],
                                          dtype=float) / ratio
    n = int(np.sum(ratio != 1.0))
    print(f"wing-selfcal: corrected {n}/{len(base_tab)} satstar catalog "
          f"flux(es); median ratio "
          f"{np.median(ratio[ratio != 1.0]) if n else 1.0:.3f}", flush=True)
    return base_tab



def _find_ramp_for(filename):
    """Return the path to the sibling ``_ramp.fits`` for a cal/crf ``filename``,
    or None.  Shared by the ZEROFRAME loader and the first-group saturation map."""
    base = os.path.basename(filename)
    # The second field is the activity id, which can carry a letter
    # ('jw06151002001_0210d_00001_mirimage'): w51 and ngc6334 have 115 such MIRI
    # frames, and the digits-only pattern missed all their ramps.  NIRCam keeps
    # the digits-only pattern for now: widening it changes the ZEROFRAME and
    # first-group results of the NIRCam frames it currently misses.
    if '_mirimage' in base:
        m = re.match(r'(jw\d+_[0-9a-z]+_\d+_mirimage)', base)
    else:
        m = re.match(r'(jw\d+_\d+_\d+_[a-z0-9]+)', base)
    if not m:
        return None
    stem = m.group(1)
    pipedir = os.path.dirname(filename)
    cands = [os.path.join(pipedir, f'{stem}_ramp.fits'),
             os.path.join(pipedir, 'pipeline', f'{stem}_ramp.fits'),
             os.path.join(os.path.dirname(pipedir), 'pipeline', f'{stem}_ramp.fits')]
    for rf in cands:
        if os.path.exists(rf):
            return rf
    return None


def first_group_saturation_mask(filename):
    """Boolean mask of pixels saturated in the FIRST ramp group (the only
    TRULY-unrecoverable pixels), read from the sibling ``_ramp.fits`` GROUPDQ.

    The cal/crf ``SATURATED`` flag marks any pixel that saturates in ANY group.
    On bright MIRI emission that floods enormous regions (cloudc 2526 F770W:
    69852 px / 904 connected components, max 16231 px -- fusing many real point
    sources into ONE giant DQ "blob") even though the ramp fitter recovers a
    valid flux for every pixel that has >=1 good (pre-saturation) group.  Only a
    pixel whose FIRST group already saturates has no good read and is genuinely
    unrecoverable (cloudc: 720 px / 26 components, max 54 px).  Using this map in
    place of the cal SATURATED flag stops real stars-on-bright-emission from
    being swept into the satstar channel / vetoed from daophot.

    Returns the (ny, nx) boolean mask, or None if no ramp / no GROUPDQ."""
    rf = _find_ramp_for(filename)
    if rf is None:
        return None
    with fits.open(rf) as rh:
        if 'GROUPDQ' not in [e.name for e in rh]:
            return None
        gdq = rh['GROUPDQ'].data
        if gdq is None or getattr(gdq, 'ndim', 0) != 4:
            return None
        # (nint, ngroup, ny, nx): first group of each integration; a pixel is
        # truly saturated if its first read is saturated in ANY integration.
        return ((gdq[:, 0] & dqflags.pixel['SATURATED']) > 0).any(axis=0)


def correct_dq_first_group_saturation(dq, filename, instrument=''):
    """Clear the ``SATURATED`` bit on pixels that saturate only in LATER ramp
    groups (recoverable by the ramp fitter), leaving it set only where the FIRST
    group saturates.  See ``first_group_saturation_mask`` for the rationale.

    Opt-in via env ``MIRI_FIRSTGROUP_SAT_DQ`` (default off); MIRI-only.  Returns
    ``dq`` unchanged when disabled, non-MIRI, or no sibling ramp/GROUPDQ exists."""
    if dq is None or not int(os.environ.get('MIRI_FIRSTGROUP_SAT_DQ', 0)):
        return dq
    if 'MIRI' not in str(instrument).upper():
        return dq
    fg = first_group_saturation_mask(filename)
    if fg is None or fg.shape != dq.shape:
        return dq
    SAT = dqflags.pixel['SATURATED']
    clear = ((dq & SAT) > 0) & (~fg)
    n = int(clear.sum())
    if n:
        dq = dq.copy()
        dq[clear] &= ~np.array(SAT, dtype=dq.dtype)
        print(f"first-group-sat DQ correction ({os.path.basename(filename)}): cleared "
              f"SATURATED on {n} later-group-only px; kept {int(fg.sum())} "
              f"first-group-saturated", flush=True)
    return dq


def truly_lost_saturated_mask(dq):
    """Pixel mask of TRULY-LOST saturation: ``SATURATED & DO_NOT_USE``.

    A pixel flagged ``SATURATED`` only in a LATE ramp group still has a good
    group 0, so the ramp fit recovers a valid rate and it carries NO
    ``DO_NOT_USE``; only pixels the fit could not recover (0 good groups) carry
    ``DO_NOT_USE``.  The cal/crf ``SATURATED`` flag alone marks *any-group*
    saturation and so over-masks recovered data.  Verified on delivered
    products: pixels flagged ``SATURATED`` without ``DO_NOT_USE`` have 100%
    finite ``SCI`` and ``ERR`` (arches F323N, arches F212N, quintuplet F212N,
    wd1 F200W, cloudc F770W), while ``SATURATED & DO_NOT_USE`` pixels are 100%
    NaN in ``SCI``.

    Falls back to the full ``SATURATED`` mask when NO saturated pixel carries
    ``DO_NOT_USE``.  That fallback is a SYNTHETIC-data guard: it fires on none
    of the 140 delivered bands in the census (lowest is sickle F1500W at
    0.51%), so it is not a safety net for real products.  Gate off with
    ``SATSTAR_REQUIRE_DO_NOT_USE=0``.  This is the
    daophot-path twin of the ``find_saturated_stars`` finder restriction, so
    both channels agree on what "saturated" means.

    How much this removes depends on the REDUCTION, not the instrument: every
    band reduced with ``jwst <= 1.20.2`` has the two flags coextensive, so this
    is a bit-for-bit no-op there, while current products keep a median 15.7% of
    the saturation mask on NIRCam *and* MIRI alike.  Census:
    ``scripts/analysis/truly_lost_saturation_census.py``.  Callers must not
    assume this is cheap on one instrument and expensive on the other, and see
    the SCOPE note at the ``cataloging._prepare_frame_for_photometry`` call
    site for what the restriction does and does not currently reach.
    """
    SAT = dqflags.pixel['SATURATED']
    sat = (dq & SAT) > 0
    if not int(os.environ.get('SATSTAR_REQUIRE_DO_NOT_USE', 1)):
        return sat
    truly = sat & ((dq & dqflags.pixel['DO_NOT_USE']) > 0)
    return truly if np.any(truly) else sat


def _find_group0_saturation_for(filename, do_not_use=False):
    """Pixels whose ramp first read (integration 0, group 0) is SATURATED in
    the GROUPDQ of the sibling ``_ramp.fits``, or None.

    Pairs with ``_find_zeroframe_for``, which hands the anchor that first read
    (``SCI[0, 0]``); without a 4-D SCI cube the loader falls back to the
    ZEROFRAME extension, which is already 0 at saturated pixels, and this
    returns None.  See ``zeroframe_recover_saturated(group0_saturated=)``.
    ``first_group_saturation_mask`` (the MIRI DQ correction) ORs group 0 over
    every integration; the anchor reads integration 0 only, the integration
    its first read comes from.

    ``do_not_use=True`` also returns group-0 DO_NOT_USE pixels.  Under a
    multi-frame readout the jwst saturation step sets DO_NOT_USE on an
    averaged group whose next group saturates and whose value exceeds the
    saturation threshold times mean(frames) / last frame (0.625 for
    SHALLOW4): the group's last frames clipped while its average stayed
    below the threshold.  On wd2 F150W nrcb3 exposure 1, group 0 carries
    SATURATED at 1418 px and DO_NOT_USE alone at 5087 px; together they
    cover every SATURATED pixel at 4 x first frame / S >= 0.9."""
    rf = _find_ramp_for(filename)
    if rf is None:
        return None
    bits = dqflags.group['SATURATED']
    if do_not_use:
        bits = bits | dqflags.group['DO_NOT_USE']
    with fits.open(rf) as rh:
        names = [e.name for e in rh]
        if 'SCI' not in names or 'GROUPDQ' not in names:
            return None
        if getattr(rh['SCI'].data, 'ndim', 0) != 4:
            return None
        gdq = rh['GROUPDQ'].data
        if gdq is None or getattr(gdq, 'ndim', 0) != 4:
            return None
        sat0 = (np.asarray(gdq[0, 0]) & bits) != 0
    what = "saturated or DO_NOT_USE" if do_not_use else "saturated"
    print(f"satstar zeroframe: {int(sat0.sum())} px {what} in the first "
          f"read (GROUPDQ) from {rf}", flush=True)
    return sat0


def _find_first_frame_for(filename):
    """The ZEROFRAME extension (integration 0) of the sibling ``_ramp.fits``
    when its readout averages several frames per group, or None.

    ``_find_zeroframe_for`` hands the anchor group 0, the average of the
    group's NFRAMES frames; the ZEROFRAME extension holds the first frame
    alone, which stays valid after the group's later frames saturate (see
    ``first_frame_group0``).  With NFRAMES = 1 the two are the same read, and
    without a 4-D SCI cube the loader already falls back to the ZEROFRAME, so
    both return None."""
    rf = _find_ramp_for(filename)
    if rf is None:
        return None
    with fits.open(rf) as rh:
        names = [e.name for e in rh]
        if 'SCI' not in names or 'ZEROFRAME' not in names:
            return None
        if getattr(rh['SCI'].data, 'ndim', 0) != 4:
            return None
        nframes = int(rh[0].header.get('NFRAMES', 1) or 1)
        if nframes <= 1:
            return None
        zfx = rh['ZEROFRAME'].data
        if zfx is None or getattr(zfx, 'ndim', 0) != 3:
            return None
        ff = np.asarray(zfx[0], dtype=float)
    print(f"satstar zeroframe: first frame (ZEROFRAME ext, NFRAMES={nframes}) "
          f"from {rf}", flush=True)
    return ff


def _find_cal_for(filename):
    """The Image2 ``_cal.fits`` of a crf / destreak / align product, from the
    same exposure stem in the same directory, or None (also None when
    ``filename`` is that cal)."""
    m = re.match(r'(jw\d+_\d+_\d+_[a-z0-9]+)', os.path.basename(filename))
    if not m:
        return None
    cf = os.path.join(os.path.dirname(filename), f'{m.group(1)}_cal.fits')
    if not os.path.exists(cf) or os.path.abspath(cf) == os.path.abspath(filename):
        return None
    return cf


def cal_offset_map(cal, data, dq, noutputs=4, min_px=16):
    """Per-row, per-amplifier median of ``cal - data`` (MJy/sr), as a frame.

    ``destreak_data`` subtracts one value per row within each amplifier
    output (columns split into ``noutputs`` equal chunks), so after a
    destreak ``cal - crf`` is constant along a row inside a chunk.  The
    median runs over pixels finite in both, without SATURATED or DO_NOT_USE.
    A row of a chunk with fewer than ``min_px`` such pixels takes the value
    interpolated from the chunk's other rows; a chunk with none reads 0.

    The in-situ destreak (DESTRKMD) restores a smoothed 2-D level, so its
    cal - crf varies along a row and the row median keeps only its typical
    value.  On the in-situ fields surveyed in #1148 (sgrb2, sgrc, brick nrca)
    the median level is below 0.03 MJy/sr, so the variation it drops is of
    that order or smaller.
    """
    cal = np.asarray(cal, dtype=float)
    data = np.asarray(data, dtype=float)
    ok = np.isfinite(cal) & np.isfinite(data)
    if dq is not None:
        ok &= (np.asarray(dq).astype(np.int64)
               & (dqflags.pixel['SATURATED']
                  | dqflags.pixel['DO_NOT_USE'])) == 0
    diff = np.where(ok, cal - data, np.nan)
    ny, nx = diff.shape
    noutputs = int(noutputs) if noutputs and int(noutputs) > 0 else 1
    width = nx // noutputs if nx % noutputs == 0 else nx
    out = np.zeros(diff.shape, dtype=float)
    rows = np.arange(ny)
    for x0 in range(0, nx, width):
        chunk = diff[:, x0:x0 + width]
        n = ok[:, x0:x0 + width].sum(axis=1)
        good = n >= min_px
        if not good.any():
            continue
        med = np.full(ny, np.nan)
        med[good] = np.nanmedian(chunk[good], axis=1)
        if not good.all():
            med = np.interp(rows, rows[good], med[good])
        out[:, x0:x0 + width] = med[:, None]
    return out


def zeroframe_cal_offset(filename, data, dq, photmjsr=None):
    """The level removed from the crf ``data`` after calibration, cal - crf
    per row and amplifier (``cal_offset_map``, MJy/sr), or None.

    R_header x group 0 (``zeroframe_header_R``) is a cal-scale value.  A
    legacy destreak (no DESTRKMD keyword) subtracted each row's 10th
    percentile per amplifier from the cal and restored nothing, so the crf
    sits below the cal by the local sky level; the in-situ destreak restores
    a smoothed level and leaves the per-row streak difference.  Returns None
    when no sibling cal exists (``_find_cal_for``), when its shape or
    PHOTMJSR differs from the crf's, or when cal - crf is 0 everywhere (no
    destreak, e.g. wd2 align products).
    """
    cf = _find_cal_for(filename)
    if cf is None:
        return None
    with fits.open(cf) as ch:
        cal = np.asarray(ch['SCI'].data, dtype=float)
        cal_photmjsr = ch['SCI'].header.get('PHOTMJSR',
                                            ch[0].header.get('PHOTMJSR'))
        noutputs = ch[0].header.get('NOUTPUTS', 4)
    if cal.shape != np.shape(data):
        print(f"satstar zeroframe: {os.path.basename(cf)} shape {cal.shape} "
              f"differs from the frame {np.shape(data)}; no cal - crf level",
              flush=True)
        return None
    if photmjsr is not None and cal_photmjsr is not None:
        if not np.isclose(float(cal_photmjsr), float(photmjsr), rtol=1e-4):
            print(f"satstar zeroframe: {os.path.basename(cf)} PHOTMJSR "
                  f"{float(cal_photmjsr):.5g} differs from the frame's "
                  f"{float(photmjsr):.5g}; no cal - crf level", flush=True)
            return None
    off = cal_offset_map(cal, data, dq, noutputs=noutputs)
    if not np.any(off != 0):
        return None
    print(f"satstar zeroframe: cal - crf level from {os.path.basename(cf)}, "
          f"median {np.median(off):.3g} MJy/sr", flush=True)
    return off


def zeroframe_pixel_flat(header, shape, crds_dir=None):
    """The pixel flat the calibration divided the frame by, on the frame
    grid, or None.

    ``header`` is the primary header: ``R_FLAT`` names the reference
    (``crds://jwst_nircam_flat_0738.fits``), ``INSTRUME`` its CRDS
    instrument, and ``SUBSTRT1`` / ``SUBSTRT2`` the subarray origin.  The file
    is read from the CRDS cache under ``crds_dir`` (default ``CRDS_PATH``);
    nothing is fetched.  As in the jwst flat_field step, a NaN or zero flat
    value and a DO_NOT_USE or NO_FLAT_FIELD flat DQ read as 1.0 (no
    correction); a negative or infinite value does too.  Returns None, with
    a log line, when the keyword, the cache or the file is missing or the
    flat does not cover ``shape``.
    """
    from .crds_cache import cached_reference_path
    rf = str(header.get('R_FLAT', '') or '')
    name = rf.split('//')[-1].strip()
    if not name or name.upper() == 'N/A':
        print(f"satstar zeroframe: no R_FLAT in the header ({rf!r}); "
              f"rim not flat-fielded", flush=True)
        return None
    crds_dir = crds_dir or os.environ.get('CRDS_PATH')
    if not crds_dir:
        print("satstar zeroframe: CRDS_PATH is not set; rim not "
              "flat-fielded", flush=True)
        return None
    inst = str(header.get('INSTRUME', '')).lower()
    path = cached_reference_path(crds_dir, inst, name)
    if not os.path.exists(path):
        print(f"satstar zeroframe: pixel flat {name} not in {crds_dir}; "
              f"rim not flat-fielded", flush=True)
        return None
    with fits.open(path) as fh:
        flat = np.array(fh['SCI'].data, dtype=float)
        fdq = (np.asarray(fh['DQ'].data).astype(np.int64)
               if 'DQ' in [h.name for h in fh] else None)
    if flat.shape != tuple(shape):
        y0 = int(header.get('SUBSTRT2', 1)) - 1
        x0 = int(header.get('SUBSTRT1', 1)) - 1
        ny, nx = shape
        if (y0 < 0 or x0 < 0 or y0 + ny > flat.shape[0]
                or x0 + nx > flat.shape[1]):
            print(f"satstar zeroframe: pixel flat {name} {flat.shape} does "
                  f"not cover the frame {tuple(shape)} at SUBSTRT "
                  f"({x0 + 1}, {y0 + 1}); rim not flat-fielded", flush=True)
            return None
        flat = flat[y0:y0 + ny, x0:x0 + nx]
        if fdq is not None:
            fdq = fdq[y0:y0 + ny, x0:x0 + nx]
    bad = ~np.isfinite(flat) | (flat <= 0)
    if fdq is not None:
        bad |= (fdq & (dqflags.pixel['DO_NOT_USE']
                       | dqflags.pixel['NO_FLAT_FIELD'])) != 0
    flat[bad] = 1.0
    print(f"satstar zeroframe: pixel flat {name}, median "
          f"{np.median(flat):.4g}", flush=True)
    return flat


def _find_zeroframe_for(filename):
    """Locate and load the ZEROFRAME (frame zero) for a cal/crf ``filename``.

    The satstar step runs on the 2D cal/crf image, which has no ZEROFRAME; it
    lives in the matching ``_ramp.fits`` produced by Detector1 (same exposure
    stem, in this target's ``pipeline/`` directory).  Returns the ZEROFRAME 2D
    array (raw DN) or ``None`` if no ramp file is found.  Used to opt the
    ZEROFRAME deblender into ``remove_saturated_stars``."""
    rf = _find_ramp_for(filename)
    if rf is not None:
        with fits.open(rf) as rh:
            names = [e.name for e in rh]
            # PREFER the ramp SCI cube's FIRST READ (first integration, first
            # group): it is superbias/refpix/linearity-corrected by Detector1
            # (measured cal/group0 scatter 2.7-4.9% in the bright regime) and,
            # unlike the ZEROFRAME extension, is NOT zeroed at flagged pixels
            # (brick F182M ramps: ZEROFRAME ext reads 0 at every DQ-SATURATED
            # pixel -> R*0 'recoveries').  Validated on cloudc F770W: 9/10
            # blob-embedded saturated stars are distinct + unsaturated in the
            # first read.
            if 'SCI' in names:
                _sci = rh['SCI'].data
                if _sci is not None and getattr(_sci, 'ndim', 0) == 4:
                    zf = np.asarray(_sci[0, 0], dtype=float)
                    print(f"satstar zeroframe: using ramp first read SCI[0,0] "
                          f"from {rf}", flush=True)
                    return zf
            if 'ZEROFRAME' in names:
                zf = np.asarray(rh['ZEROFRAME'].data[0], dtype=float)
                print(f"satstar zeroframe: loaded ZEROFRAME ext from {rf} "
                      f"(no 4-D SCI cube)", flush=True)
                return zf
    print(f"satstar deblend: no _ramp.fits ZEROFRAME found for "
          f"{os.path.basename(filename)} (deblend disabled for this frame)", flush=True)
    return None


def _publish_satstar_product(path, write, overwrite):
    """Write one per-frame satstar product so no reader can see it half-written.

    ``write`` takes a path and writes the product there; it is pointed at a
    hidden temporary beside ``path``, which is then ``os.replace``-d into
    position (``atomic_io.atomic_write``).

    Two fan-out tasks can fit the same frame at the same time: the per-module
    pass (``nrca``/``nrcb``) and the ``merged`` pass both cover every frame
    (#840), they land in different shards, and both write these
    detector-keyed names.  Written in place, a reader in the other task -- the
    gate-reject hand-off, or the next phase's cached-catalog load -- can open
    the file between the writer's create and close.  10678 o098 m5
    (2026-10-18): the two tasks fitting nrcblong exp5 both wrote
    ``*_m5_satstar_rejected.fits`` within the same minute and it was left at
    zero bytes; the m5 finalize died four hours later in
    ``_satstar_cofit_positions`` with ``IORegistryError: Format could not be
    identified``.  o087 m5 (2026-10-18) repeated it.

    Both fits produce the same product, so last-writer-wins is harmless once
    each write is atomic.  ``overwrite=False`` keeps astropy's refusal to
    replace an existing file.
    """
    if not overwrite and os.path.exists(path):
        raise OSError(f'File {path} already exists.  If you mean to replace it '
                      f'then use the argument "overwrite=True".')
    with atomic_write(path, hidden=True) as tmp:
        write(tmp)


def remove_saturated_stars(filename, save_suffix='_unsatstar', overwrite=True,
                           file_suffix='', deblend_with_zeroframe=False,
                           recovery_signature=None, fit_switch_signature=None,
                           **kwargs):
    """
    ``file_suffix`` is inserted into the output filenames *before* the
    ``_satstar_{catalog,model,residual}`` suffix so that concurrent runs
    that differ only by post-processing options (e.g. ``--bgsub``,
    ``--iteration-label=iter2``) write to distinct files and do not race
    on ``os.remove`` during ``overwrite=True``.  Pass an empty string
    (default) to preserve the pre-existing filename scheme.

    ``recovery_signature`` and ``fit_switch_signature`` are stamped into the
    catalog meta (``SATRECOV`` / ``SATFITSW``) for the cache check in
    ``load_or_make_satstar_catalog``.
    """
    print(f"Removing saturated stars from {filename}", flush=True)
    fh = fits.open(filename)
    # Single-group (G1-only) NIRCam pixels carry a 0.75x rate with clean DQ on
    # frames whose ramp fit divided G1 by TGROUP; flag them SATURATED|DO_NOT_USE
    # (+ NaN) from the sibling _ramp.fits so the finder seeds them and the
    # first-read recovery rebuilds them.  G1ONLY_SAT_DQ=auto (default) decides
    # per frame from the data.  In memory, idempotent; G1ONLY_SAT_DQ=0
    # disables.  See g1only_dq.py.
    from jwst_gc_pipeline.reduction import g1only_dq
    g1only_dq.apply_to_hdul(fh, filename, label='satstar')
    data = fh['SCI'].data

    # Correct the SATURATED DQ bit to FIRST-group saturation (env-gated, MIRI).
    # The cal/crf SATURATED flag floods bright emission and fuses real point
    # sources into giant DQ blobs; only first-group-saturated pixels are truly
    # unrecoverable.  Correcting it here shrinks the saturated components the
    # satstar finder sees to the genuine cores.  See first_group_saturation_mask.
    if 'DQ' in fh:
        _instr = fh[0].header.get('INSTRUME', '')
        fh['DQ'].data = correct_dq_first_group_saturation(
            fh['DQ'].data, filename, _instr)
        # MIRI_USABLE_SLOPE_DQ (default on): SATURATED only where the ramp has no usable
        # slope, so recovered stars go to the normal fit.
        from jwst_gc_pipeline.reduction import miri_saturation_dq
        fh['DQ'].data = miri_saturation_dq.keep_usable_slopes(
            fh['DQ'].data, filename, _instr)

    # there are examples, especially in F405, where the variance is NaN but the value
    # is negative
    print(f"Setting NaN variance to 0", flush=True)
    #data[np.isnan(fh['VAR_POISSON'].data)] = 0

    header = fh[0].header
    if 'CRPIX1' not in header:
        # Copy a WCS -- INCLUDING the distortion -- into the satstar
        # catalog/model/residual PRIMARY header.  ``WCS(...).to_header()`` drops
        # the SIP A_i_j/B_i_j terms by default (SIP is non-standard, omitted
        # unless relax=True on BOTH read and write), so for the common JWST case
        # where the SCI CTYPE is ``RA---TAN-SIP`` the distortion was silently
        # lost and the model/residual reprojected a few 0.1" off at the detector
        # edges.  Prefer refitting the frame's GWCS at 0.01 px (verified against
        # the GWCS, so the copy is faithful rather than inheriting whatever the
        # SCI header happened to hold); fall back to copying the SCI SIP
        # verbatim with relax=True when there is no GWCS to fit.
        _gw = gwcs_from_file(filename)
        if _gw is not None:
            sync_header_to_gwcs(header, _gw, fh['SCI'].data.shape,
                                label=os.path.basename(filename))
        else:
            header.update(wcs.WCS(fh['SCI'].header, relax=True).to_header(relax=True))
    # ZEROFRAME auto-discovery.  Two independent consumers:
    #  * FIT ANCHORING (default ON; env SATSTAR_ZEROFRAME_FIT=0 disables):
    #    recovered group-0 rim pixels anchor the satstar amplitude, fixing the
    #    0.5-3.6 mag wing-extrapolation deficit for marginally saturated stars
    #    (the CMD saturation-boundary jog/gap).
    #  * DEBLEND seeding (opt-in via deblend_with_zeroframe, experimental).
    _zf_fit_on = _zeroframe_fit_enabled()
    if kwargs.get('zeroframe') is None and (_zf_fit_on or deblend_with_zeroframe):
        zf = _find_zeroframe_for(filename)
        if zf is not None:
            kwargs['zeroframe'] = zf
    # The first frame of a multi-frame readout stands in for a group 0 whose
    # later frames clipped (SATSTAR_ZF_FIRST_FRAME, on with the cap).
    _sw_zf = satstar_fit_switches()
    if (kwargs.get('zeroframe') is not None
            and kwargs.get('zeroframe_first_frame') is None
            and _sw_zf['first_frame']):
        ff = _find_first_frame_for(filename)
        if ff is not None:
            kwargs['zeroframe_first_frame'] = ff
    # GROUPDQ first-read flags for the fit anchor, which runs whenever a first
    # read is handed over (SATSTAR_ZF_G0_GROUPDQ, on with the cap): SATURATED
    # pixels are deep core even below the group-0 ceiling.  With a first frame
    # the mask also carries group-0 DO_NOT_USE, and those pixels read the
    # scaled first frame instead.
    _with_ff = kwargs.get('zeroframe_first_frame') is not None
    if (kwargs.get('zeroframe') is not None
            and kwargs.get('zeroframe_group0_saturated') is None
            and (_sw_zf['g0_groupdq'] or _with_ff)):
        g0s = (_find_group0_saturation_for(filename, do_not_use=True)
               if _with_ff else _find_group0_saturation_for(filename))
        if g0s is not None:
            kwargs['zeroframe_group0_saturated'] = g0s
    # The level a destreak removed after calibration, for a rim at the
    # header rate, which is cal-scale.  The rate comes from the header under
    # SATSTAR_ZF_R_HEADER and also through the R-curve satcheck fallback,
    # which runs with that switch off, so the level is read whenever a first
    # read is handed over; zeroframe_recover_saturated applies it only to a
    # header-rate rim.
    if (kwargs.get('zeroframe') is not None
            and kwargs.get('zeroframe_cal_offset') is None
            and 'DQ' in [h.name for h in fh]):
        _off = zeroframe_cal_offset(
            filename, fh['SCI'].data, fh['DQ'].data,
            photmjsr=fh['SCI'].header.get('PHOTMJSR',
                                          fh[0].header.get('PHOTMJSR')))
        if _off is not None:
            kwargs['zeroframe_cal_offset'] = _off
    # The pixel flat the calibration applied, for the rim rewrite
    # (SATSTAR_ZF_FLAT, default OFF).
    if (kwargs.get('zeroframe') is not None
            and kwargs.get('zeroframe_flat') is None
            and _sw_zf['zf_flat']):
        _fl = zeroframe_pixel_flat(fh[0].header, np.shape(fh['SCI'].data))
        if _fl is not None:
            kwargs['zeroframe_flat'] = _fl
    if deblend_with_zeroframe:
        kwargs['zeroframe_deblend'] = True
    print("Running get_saturated_stars", flush=True)
    builtins.satstar_severity_dropped = None
    builtins.satstar_zf_provenance = None
    # Set only by apply_wing_selfcal: a frame that never reaches it (no
    # saturated star, no mask radius, SATSTAR_WINGCAL=0) must not write the
    # previous frame's buckets under its own name.
    builtins.satstar_wingcal_measurements = None
    satstar_table = get_saturated_stars(fh, **kwargs)
    # Written whatever the fit outcome (also when nothing was accepted), and
    # empty when nothing was dropped, so a rerun never leaves a stale file for
    # the daophot hand-off to read.
    _sev_dropped = getattr(builtins, 'satstar_severity_dropped', None)
    if _sev_dropped is not None:
        _sev_fn = filename.replace(
            ".fits", f'{file_suffix}_satstar_severity_dropped.fits')
        _sev_dropped.meta.update(fh[0].header)
        # Always replaced: a frame with no saturated stars has no satstar
        # catalog to hit the cache above, so every rerun lands here with the
        # previous run's (possibly empty) file in place.  gc3571 o001 m12
        # re-run after a regeneration: 4 of 8 fan-out tasks died on
        # "already exists" for this file.
        _publish_satstar_product(
            _sev_fn, lambda p: _sev_dropped.write(p, overwrite=True), True)
        print(f"Saved {len(_sev_dropped)} severity-gate drop(s) to {_sev_fn}",
              flush=True)
    # The wing self-calibration buckets, for the cross-frame pool
    # (merge_catalogs.build_pooled_wingcal).  Written for every fitted frame,
    # EMPTY when it measured no calibrator, and always replaced: the pool
    # picks each exposure's file by its phase token alone, so a rerun that
    # wrote nothing here left the previous run's file to be pooled as this
    # run's (10678 F480M: 272 of 808 frames carry one).  Stamped with the
    # measurement method and the PSF model.
    _wcm = wingcal_calibrator_table(
        getattr(builtins, 'satstar_wingcal_measurements', None), header)
    _wcm_fn = filename.replace(
        ".fits", f'{file_suffix}_wingcal_calibrators.fits')
    _publish_satstar_product(
        _wcm_fn, lambda p: _wcm.write(p, overwrite=True), True)
    print(f"Saved {len(_wcm)} wing-selfcal calibrator bucket(s) to "
          f"{_wcm_fn}", flush=True)
    if satstar_table is not None:
        # Which ZEROFRAME treatment the fit got (#681), on the primary header
        # that the model, residual and flag products copy; the catalog meta
        # takes them from it.  Not part of SATRECOV/SATFITSW: it records the fit, it does
        # not change it, so existing cached catalogs stay valid.
        _zf_prov = getattr(builtins, 'satstar_zf_provenance', None)
        stamp_zeroframe_provenance(header, _zf_prov)
        satstar_table.meta.update(header)
        # Which PSF the fit used (PSFMODEL / EPSFSHA / ...), so a hybrid-run
        # catalog is not mistaken for an STPSF one (#1208).  After the fit, so
        # get_psf has populated the record; restricted to this frame's
        # detector, as the process may have applied others.
        satstar_table.meta.update(satstar_psf_provenance_meta(
            get_filtername(header), detector=_psf_provenance_detector(header)))
        # Stamp the saturated-core recovery config so load_or_make_satstar_catalog
        # can tell whether a cached catalog matches this run's recovery settings
        # (see _satstar_recovery_signature); without it a recovery toggle silently
        # reuses a stale catalog.
        if recovery_signature is not None:
            satstar_table.meta['SATRECOV'] = str(recovery_signature)
        # Same for the env fit switches (satstar_fit_switch_signature).  An
        # empty signature is left unstamped: it reads back as '' anyway.
        if fit_switch_signature:
            satstar_table.meta['SATFITSW'] = str(fit_switch_signature)
        print("Finished get_saturated_stars", flush=True)

        satstar_catalog_filename = filename.replace(".fits", f'{file_suffix}_satstar_catalog.fits')
        satstar_model_filename = filename.replace(".fits", f'{file_suffix}_satstar_model.fits')
        satstar_residual_filename = filename.replace(".fits", f'{file_suffix}_satstar_residual.fits')

        # Shrink photometric-metric / counter columns to float32/int32 before
        # the write (catalog_dtypes.downcast_catalog_dtypes) -- pixel
        # positions/errors and sky coordinates (incl. sat_com_ra/dec) are
        # untouched; this is a pure size reduction on the already-fit table.
        downcast_catalog_dtypes(satstar_table)
        _publish_satstar_product(
            satstar_catalog_filename,
            lambda p: satstar_table.write(p, overwrite=True), overwrite)
        print(f"Saved saturated star catalog to {satstar_catalog_filename}", flush=True)

        _rejected = getattr(builtins, 'satstar_rejected', None)
        satstar_rejected_filename = filename.replace(
            ".fits", f'{file_suffix}_satstar_rejected.fits')
        if _rejected is not None and len(_rejected):
            _rejected.meta.update(header)
            _publish_satstar_product(
                satstar_rejected_filename,
                lambda p: _rejected.write(p, overwrite=True), overwrite)
            print(f"Saved {len(_rejected)} gate-REJECTED satstar candidate(s) "
                  f"to {satstar_rejected_filename}", flush=True)

        # The catalog's SATECSUB on the two images it is about, so that a model
        # or residual image says which model was subtracted.  Written only with
        # the switch on: without it the image headers are as before.
        _subtracted = ({'SATECSUB': (True, 'STPSF x flux_fit_posfit subtracted')}
                       if satstar_table.meta.get('SATECSUB') else {})

        if hasattr(builtins, 'satstar_model'):
            _hdu = fits.PrimaryHDU(data=builtins.satstar_model, header=header)
            _hdu.header.update(_subtracted)
            _publish_satstar_product(
                satstar_model_filename,
                lambda p: _hdu.writeto(p, overwrite=True), overwrite)
            print(f"Saved saturated star model image to {satstar_model_filename}", flush=True)

        if hasattr(builtins, 'satstar_resid'):
            _hdu = fits.PrimaryHDU(data=builtins.satstar_resid, header=header)
            _hdu.header.update(_subtracted)
            _publish_satstar_product(
                satstar_residual_filename,
                lambda p: _hdu.writeto(p, overwrite=True), overwrite)
            print(f"Saved saturated star residual image to {satstar_residual_filename}", flush=True)

        if hasattr(builtins, 'satstar_flagimg'):
            # uint8 bitmask: 1=partly saturated (nonlinear), 2=totally saturated
            # (unrecoverable NaN), 4=included in a saturated-star fit.
            fh_flag = fits.PrimaryHDU(data=builtins.satstar_flagimg, header=header)
            fh_flag.header['FLAGBIT1'] = (1, 'partly saturated (nonlinear, recoverable)')
            fh_flag.header['FLAGBIT2'] = (2, 'totally saturated (unrecoverable NaN)')
            fh_flag.header['FLAGBIT4'] = (4, 'included in saturated-star fit')
            _publish_satstar_product(
                filename.replace(".fits", f'{file_suffix}_satstar_flags.fits'),
                lambda p: fh_flag.writeto(p, overwrite=True), overwrite)
            print(f"Saved saturated star flag image", flush=True)
    else:
        print("No saturated stars found", flush=True)
        return



def main():
    # The module-level guard at the top of this file raises first, so this is
    # belt and braces -- but it called os.get(), which does not exist, so it
    # would have raised AttributeError if anything ever reached it.
    if not os.environ.get('STPSF_PATH'):
        raise ValueError("STPSF_PATH must be specified")

    from optparse import OptionParser
    parser = OptionParser()
    parser.add_option("-f", "--filter", dest="filter",
                      default='F140M',
                      help="filter list", metavar="filter")
    parser.add_option("--target", dest="target",
                      default='w51',
                      help="target name", metavar="target")
    (options, args) = parser.parse_args()
    filt = options.filter
    if int(filt[1:4]) < 500:
        modules = ('nrca', 'nrcb')
    else:
        modules = ('mirim',)

    for module in modules:
        if int(filt[1:4]) < 500:
            globlist = glob.glob(f"/orange/adamginsburg/jwst/{options.target}/{filt}/pipeline/*{module}*align*crf.fits")
        else:
            globlist = glob.glob(f"/orange/adamginsburg/jwst/{options.target}/{filt}/pipeline/*mirimage_cal.fits")
        for i, fn in enumerate(globlist):
            print()
            print(fn)
            if True:
                remove_saturated_stars(fn)

    #for module in ('nrca', 'nrcb', 'merged'):
    #    for fn in glob.glob(f"/orange/adamginsburg/jwst/w51/F*/pipeline/*{module}*crf.fits"):
    #        print()
    #        print(fn)
    #        remove_saturated_stars(fn, verbose=True)




if __name__ == "__main__":
    main()
