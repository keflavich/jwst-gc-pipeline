"""Manual-iteration PSF photometry (Hosek-style) -- the PRODUCTION cataloging
path (``run_manual_pipeline``, phases m1..m8).

Motivation (2026-06-09 restructure)
-----------------------------------
The legacy ``IterativePSFPhotometry``-based path is numerically unstable for
isolated bright stars: with free position + LevMar + internal maxiters
re-detection the fit can walk the centroid and settle on a ~2x inflated-flux
minimum whose *model peak exceeds the data peak* (physically impossible for a
single positive PSF, and it passes qfit).  See
``NOTES_star_vs_extended_emission.md`` (C/D case) and ``PSFPhotometryPlan2026-06-09.md``.

This module uses **manual iterations of single-pass** ``PSFPhotometry``,
making each daofind -> fit -> residual -> reseed cycle explicit, and adds a
physical model/data-peak overshoot QC.

Pipeline phases: per-frame m1 -> m2 (no merge between) -> merge +
extended-emission filter + smoothed-bg map -> m3 (bg-subtracted) -> merge +
recompute bg -> m4..m6 -> m7 cross-band merge (multifilter) -> m8 forced fill
(``forced_fill.py``; standalone, restartable via ``--manual-start-phase=m8``).
Output filenames carry iteration labels ``m1..m8`` so products never collide
with legacy ``iter2/iter3/iter4`` ones.

The superseded legacy path is FROZEN in ``legacy/crowdsource_step.py``
(BENCHMARKS ONLY; reached via ``--legacy-iterations``).
"""
import contextlib
import copy
import functools
import glob
import json
import sys

import numpy as np
import yaml.representer
from astropy.coordinates import SkyCoord
from astropy.io.registry import IORegistryError
from astropy.table import Table
from astropy.table import vstack as table_vstack

from photutils.background import LocalBackground
from photutils.detection import DAOStarFinder
from astropy.modeling.fitting import LevMarLSQFitter

from jwst_gc_pipeline.photometry.naming import (
    _iteration_token, _bgsub_token,
    MULTIOBS_PROPOSALS, merged_catalog_obs_token, merged_catalog_module_token,
    vetted_obs_tokens,
    residual_to_smoothed_bg_i2d, smoothed_bg_to_detection_i2d, vetted_to_i2dseed,
    perframe_label_token, label_token_phase, perframe_provenance_meta,
    choose_perframe_variants, perframe_variant_summary,
    MODULE_BLIND_LABEL_ORDER, LABEL_TOKEN_PREFIX)
from jwst_gc_pipeline.photometry.observation_merge import (
    merge_frames_for_observation)
from jwst_gc_pipeline.photometry.manual_defaults import (
    MANUAL_DEFAULTS, manual_group_fit_enabled, mopt)
from jwst_gc_pipeline.photometry.band_option import band_mopt
from jwst_gc_pipeline.photometry.perframe_write_guard import (
    recorded_source_exposure)
from jwst_gc_pipeline.photometry.requested_filters import (
    RequestedFilterHasNoFramesError, assert_requested_filters_have_frames)
# Lives in atomic_io with the rest of the shared-file tools; imported here
# because every call site in this module and its tests names it.
from jwst_gc_pipeline.atomic_io import atomic_write, write_table_atomic
from jwst_gc_pipeline.mast_names import jw_prefix
from jwst_gc_pipeline.photometry.residual_background import (
    local_bkg_column_name, measure_footprint_background)
from jwst_gc_pipeline.photometry.nan_fill import replace_nans
from jwst_gc_pipeline.photometry.prop_floor_guard import prop_floor_guard_drop
from jwst_gc_pipeline.photometry.group_qfit import compute_group_qfit
from jwst_gc_pipeline.photometry.psf_fitting import (
    _make_psfphotometry, _make_model_image, _dedup_close_sources,
    forced_psf_photometry,
)

# Seed-building, local-stats, and satstar-filter helpers still live in the
# crowdsource_catalogs_long host module (column-convention helpers were
# factored into column_utils.py; a fuller split into seeds.py / image_stats.py
# / satstar_filters.py was never done).  These are imported here so
# cataloging.py uses the one canonical implementation.  Importing the host
# module at load time is fine: it does NOT import this module at top level
# (only lazily in its dispatch branch), so there is no import cycle.
from jwst_gc_pipeline.frame_wcs import frame_wcs
from jwst_gc_pipeline.reduction import miri_saturation_dq
from jwst_gc_pipeline.photometry import crowdsource_catalogs_long as _L
from jwst_gc_pipeline.photometry.crowdsource_catalogs_long import (
    SeededFinder,
    _combine_seed_and_satstars,
    _augment_seed_catalog_with_detections_sky,
    compute_local_noise_map,
    annotate_and_filter_by_local_snr,
    _filter_near_saturation,
    _filter_satstar_artifacts,
)

import os
import re
from jwst_gc_pipeline.astrometry_utils import pick_refcat as _au_pick_refcat
from jwst_gc_pipeline.photometry.epsf_hybrid import hybrid_psf_token
from jwst_gc_pipeline.photometry.m2_correction_floors import (
    m2_correction_floor)
from jwst_gc_pipeline.photometry import satstar_dao_restore as _dao_restore
import types
import uuid
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from astropy.io import fits
from astropy import wcs
from astropy import units as u
from astropy.convolution import Gaussian2DKernel
from astropy.nddata import NDData
from photutils.background import Background2D, MedianBackground, MMMBackground
from photutils.psf import SourceGrouper


class VettedCombineError(RuntimeError):
    """The per-obs vetted catalogs for one phase could not be combined.

    Fail-closed: the combined catalog is the final science catalog and the m7
    cross-band seed, so continuing would leave the previous run's version on
    disk to be read as the seed.  The inputs are found by glob rather than
    named by the caller, so the message lists them -- usually one was written
    by older code and carries an incompatible dtype for a shared column.
    (A missing or extra column does NOT get here: vstack outer-joins and masks
    it.)
    """


class MissingReferenceCatalogError(RuntimeError):
    """A VIRAC2-framed field has no absolute reference catalog on disk.

    Fail-closed, because the alternative already shipped once: without the
    refcat the astrometry checkpoints fall back to consensus-only checks, which
    verify that the exposures agree WITH EACH OTHER and say nothing about where
    that agreed frame sits on the sky.  A field can then reduce, pass every
    internal check, and ship arcseconds off -- proposal 1939's sgra mosaics sat
    ~14.8" from VIRAC2 while their offsets table went unread.

    Scoped to fields whose ``ALIGNMENT_CONFIG`` declares ``VIRAC2``: those are
    the crowded GC fields whose tie is MADE with this catalog, and every one of
    them carries a refcat today except a newly-registered one.  Gaia-framed
    fields (m4, m92, ngc6397, w51) legitimately run without this file and are
    left alone.

    ``ALLOW_CONSENSUS_ONLY_ASTROMETRY=1`` overrides, for the deliberate case of
    a first look at a field whose refcat has not been built yet.  It buys a run
    whose absolute frame is unverified, so it does not belong in a release.
    """


class MergedcatMosaicError(RuntimeError):
    """A phase could not write its merged-catalog residual / model i2d mosaics.

    Fail-closed: the residual i2d is the NEXT phase's detection image and
    background, so a run that silently continues without it produces degraded
    later phases and no mosaics at all -- the failure mode of issue #159 for
    ``--cutout-region`` runs.  Set ``ALLOW_MISSING_MERGEDCAT_MOSAIC=1`` to
    downgrade this back to a warning.
    """


MERGEDCAT_MOSAIC_OVERRIDE_ENV = 'ALLOW_MISSING_MERGEDCAT_MOSAIC'


def _handle_mergedcat_mosaic_failure(phase, module, filt, ex):
    """Fail-closed handler for a failed mergedcat residual / model i2d build.

    Re-raises as ``MergedcatMosaicError`` unless
    ``ALLOW_MISSING_MERGEDCAT_MOSAIC=1``, in which case it prints and returns so
    the run limps on (the pre-#159 behaviour).

    Why fail closed: this block used to print-and-continue, so a run whose
    mergedcat mosaics were never written still exited 0 and the operator only
    discovered the missing ``*_mergedcat_{model,residual}_i2d.fits`` later --
    which is exactly how issue #159 (every ``--cutout-region`` run vs. the
    custom ``output_wcs``) stayed unnoticed.  The residual i2d is not
    display-only: it is the NEXT phase's detection image AND its background, so
    continuing past this silently degrades every later phase.
    """
    print(f"manual [{phase}]: mergedcat residual / bg build failed: {ex}\n"
          f"{traceback.format_exc()}", flush=True)
    if os.environ.get(MERGEDCAT_MOSAIC_OVERRIDE_ENV, '') == '1':
        print(f"manual [{phase}]: {MERGEDCAT_MOSAIC_OVERRIDE_ENV}=1 set -- "
              f"continuing without the mergedcat mosaics", flush=True)
        return
    if isinstance(ex, MergedcatMosaicError):
        raise ex
    raise MergedcatMosaicError(
        f"[{phase}] {module}/{filt}: mergedcat residual / model i2d mosaic "
        f"build failed: {ex}  (set {MERGEDCAT_MOSAIC_OVERRIDE_ENV}=1 to "
        f"continue anyway)") from ex


# ---------------------------------------------------------------------------
# Physical overshoot QC: the fix qfit misses
# ---------------------------------------------------------------------------
def _filter_or_flag_model_overshoot(phot_obj, modsky, data, *,
                                    ratio=MANUAL_DEFAULTS['manual_overshoot_ratio'],
                                    action='flag', label='',
                                    box_half=1, flag_nonpositive_data=False):
    """Flag / drop fits whose rendered model peak exceeds the local
    background-subtracted DATA peak by more than ``ratio``.

    A single positive PSF cannot peak above the data; ``model_peak >> data_peak``
    means the LevMar fit walked to a spurious (typically ~2x) inflated-flux
    minimum -- the C/D inflation that qfit does not catch (qfit is *lowered* by
    the inflated denominator).  See NOTES_star_vs_extended_emission.md.

    Always annotates ``phot_obj.results`` with ``model_data_peak_ratio`` (float)
    and ``model_overshoot`` (bool).  When ``action == 'drop'`` the overshooting
    rows are removed from ``phot_obj.results`` as well.  ``action == 'flag'``
    (default) only annotates -- never silently deletes on a heuristic.  For
    ``action == 'refit'`` the caller (_manual_phot_pass) handles the forced-photometry
    re-fit, since that needs the PSF model and error array.

    Returns the boolean overshoot mask (aligned to ``phot_obj.results``).
    """
    res = phot_obj.results
    n = len(res)
    if n == 0:
        return np.zeros(0, dtype=bool)
    xf = np.asarray(res['x_fit'], dtype=float)
    yf = np.asarray(res['y_fit'], dtype=float)
    lbk = (np.asarray(res['local_bkg'], dtype=float)
           if 'local_bkg' in res.colnames else np.zeros(n, dtype=float))
    lbk = np.where(np.isfinite(lbk), lbk, 0.0)

    ny, nx = data.shape
    ratio_arr = np.full(n, np.nan, dtype=float)
    model_pk = np.full(n, np.nan, dtype=float)
    data_pk = np.full(n, np.nan, dtype=float)
    for i in range(n):
        if not (np.isfinite(xf[i]) and np.isfinite(yf[i])):
            continue
        ix = int(round(xf[i]))
        iy = int(round(yf[i]))
        ylo, yhi = max(0, iy - box_half), min(ny, iy + box_half + 1)
        xlo, xhi = max(0, ix - box_half), min(nx, ix + box_half + 1)
        if ylo >= yhi or xlo >= xhi:
            continue
        mbox = modsky[ylo:yhi, xlo:xhi]
        dbox = data[ylo:yhi, xlo:xhi]
        if not np.any(np.isfinite(mbox)) or not np.any(np.isfinite(dbox)):
            continue
        mpk = float(np.nanmax(mbox))
        dpk = float(np.nanmax(dbox)) - lbk[i]
        model_pk[i] = mpk
        data_pk[i] = dpk
        if dpk > 0:
            ratio_arr[i] = mpk / dpk
        elif flag_nonpositive_data and np.isfinite(mpk) and mpk > 0:
            # dpk<=0 BLIND SPOT (MIRI): near a bright/saturated neighbour the
            # sampled local_bkg can exceed the faint local data peak, so the
            # bkg-subtracted dpk goes <=0 and the source escapes the guard --
            # this is exactly how a group-fit-degenerate member kept a runaway
            # flux (5.94e6 on ~560 data) and drizzled to a -459k mosaic pit.
            # A real positive source must have data above background, so dpk<=0
            # with a positive model peak is spurious.  Use the RAW data peak
            # (floored at 1) as the denominator so a runaway model is still
            # caught while a genuinely faint source (mpk ~ its small peak) is
            # not over-flagged.
            _draw = float(np.nanmax(dbox))
            ratio_arr[i] = mpk / max(_draw, 1.0)

    over = np.isfinite(ratio_arr) & (ratio_arr > ratio)
    res['model_data_peak_ratio'] = ratio_arr
    res['model_overshoot'] = over
    n_over = int(np.sum(over))
    if n_over > 0:
        print(f"[{label}] model/data-peak overshoot (>{ratio:g}x): {n_over}/{n} "
              f"fits flagged (max ratio {np.nanmax(ratio_arr):.2f}); action={action}",
              flush=True)
    if action == 'drop' and n_over > 0:
        phot_obj.results = res[~over]
        phot_obj.__dict__.pop('_model_image_params', None)
    return over


# ---------------------------------------------------------------------------
# Atomic single-pass fit + post-fit cleanup
# ---------------------------------------------------------------------------
_HANDOFF_ENV_TRUE = ('1', 'true', 'yes', 'on')
_HANDOFF_ENV_FALSE = ('0', 'false', 'no', 'off')


def _handoff_env_flag(name, default):
    """On/off env switch of the satstar -> daophot hand-off.

    Unset or blank gives ``default``.  ``1/true/yes/on`` and
    ``0/false/no/off`` are accepted in any case, surrounding whitespace
    ignored.  Any other value raises ``ValueError`` naming the variable: these
    switches decide which channel measures a star, so a typo must not be read
    silently as either state (``int()`` used to raise a bare
    ``invalid literal for int()`` on ``true``/``yes``).

    Parameters
    ----------
    name : str
        Environment variable.
    default : bool
        Value when the variable is unset or blank.

    Returns
    -------
    bool
    """
    raw = os.environ.get(name)
    if raw is None or not raw.strip():
        return bool(default)
    val = raw.strip().lower()
    if val in _HANDOFF_ENV_TRUE:
        return True
    if val in _HANDOFF_ENV_FALSE:
        return False
    raise ValueError(
        f"{name}={raw!r} is not a recognised on/off value; use one of "
        f"{'/'.join(_HANDOFF_ENV_TRUE)} or {'/'.join(_HANDOFF_ENV_FALSE)} "
        f"(case-insensitive), or leave it unset for the default "
        f"({'on' if default else 'off'})")


def _bright_presub_peak_noise():
    """``DAOPHOT_BRIGHT_PRESUB_PEAK_NOISE``: seeds brighter than this many
    times the frame's median local noise are fit and subtracted before the
    m3..m7 detection (0 / unset = off, the historical behaviour).

    The m3..m7 detection image is the frame itself, so a bright unsubtracted
    star inflates the local noise map (``compute_local_noise_map`` smooths the
    squared high-pass residual) out to ~14 px and the local-S/N cut drops the
    faint neighbours there; inside ~8 px daofind finds almost nothing either.
    Satstars never show this because their model is subtracted first (#991).

    Raises ``ValueError`` on a non-numeric, negative or non-finite value.
    """
    raw = os.environ.get('DAOPHOT_BRIGHT_PRESUB_PEAK_NOISE')
    if raw is None or not raw.strip():
        return 0.0
    try:
        val = float(raw)
    except ValueError:
        raise ValueError(
            f"DAOPHOT_BRIGHT_PRESUB_PEAK_NOISE={raw!r} is not a number") from None
    if not (np.isfinite(val) and val >= 0):
        raise ValueError(
            f"DAOPHOT_BRIGHT_PRESUB_PEAK_NOISE={raw!r} must be finite and >= 0")
    return val


# fit-to-seed match radius for the SATPROX_SEEDED_COMPANION exemption
_SEEDED_COMPANION_RADIUS_PIX = 0.5


def _seeded_companion_kwargs(ctx, prev_seed_catalog, is_miri):
    """``SATPROX_SEEDED_COMPANION`` (default off): near-saturation-filter
    kwargs that exempt seeded companions of handed-off bright stars.

    A fit within ``_SEEDED_COMPANION_RADIUS_PIX`` of a ``prev_seed_catalog``
    position is kept when every SATURATED pixel within ``near_sat_dist_pix``
    of it is one the hand-off gave back to the fit (``ctx.handoff_restore``)
    and it has a finite ``flux_fit > 0`` and finite ``qfit``
    (``_L._seeded_companion_mask``).  Without it, gc-treasury F480M companions
    4-5 px from a ~2e4 hand-off primary are fitted and then dropped because
    the primary's restored late-group footprint reaches within 1 px of them.

    Returns ``{}`` (filter unchanged) when the switch is off, for MIRI, for a
    pass without a seed catalog (m1/m2), and on frames where the hand-off
    restored no pixels.  An unrecognised on/off value raises
    (``_handoff_env_flag``).
    """
    if not _handoff_env_flag('SATPROX_SEEDED_COMPANION', False):
        return {}
    restored = getattr(ctx, 'handoff_restore', None)
    if is_miri or not prev_seed_catalog or restored is None:
        return {}
    seeds = _L._resolve_seed_skycoords(Table.read(prev_seed_catalog), ww=ctx.ww)
    if len(seeds) == 0:
        return {}
    px, py = ctx.ww.world_to_pixel(seeds['skycoord'])
    px = np.asarray(px, dtype=float)
    py = np.asarray(py, dtype=float)
    ok = np.isfinite(px) & np.isfinite(py)
    print(f"[manual] SATPROX_SEEDED_COMPANION: {int(ok.sum())} seed position(s), "
          f"{int(np.sum(restored))} restored SATURATED px", flush=True)
    return dict(companion_seed_xy=np.column_stack([px[ok], py[ok]]),
                companion_seed_radius_pix=_SEEDED_COMPANION_RADIUS_PIX,
                companion_restored_mask=np.asarray(restored, dtype=bool))


def _near_sat_continuous_enabled(is_miri):
    """``NEARSAT_CONTINUOUS_DIST`` (default off): measure the near-saturation
    filter's distance from the unrounded fitted position instead of the pixel
    it rounds to (``_L._filter_near_saturation(continuous_dist=True)``).

    The default reads the distance transform at ``np.rint(x_fit), np.rint(y_fit)``
    and drops a fit at 1.0 px or less from a SATURATED pixel, so a fit 0.001 px
    either side of a half-pixel boundary can be kept or dropped
    (o105 F480M nrcalong exposure 1: x_fit 1834.500295 is kept, 1834.499118 is
    dropped, 1.27 px from the saturated pixel (1834, 1632) in both cases).  The
    continuous rule drops at ``near_sat_dist_pix`` (1.0) from the nearest
    SATURATED pixel centre.  NIRCam only: MIRI's threshold is 1.5 FWHM, where
    the rounding is a small part of the distance, and stays as it was.

    An unrecognised on/off value raises (``_handoff_env_flag``).
    """
    on = _handoff_env_flag('NEARSAT_CONTINUOUS_DIST', False)
    if on and not is_miri:
        print("[manual] NEARSAT_CONTINUOUS_DIST: near-saturation filter uses the "
              "unrounded fitted position", flush=True)
    return bool(on and not is_miri)


def _bright_presub_select(seed, data, peak_noise):
    """Boolean mask of ``seed`` rows whose 3x3 data peak exceeds
    ``peak_noise`` times the median of the frame's local noise map.

    Returns ``(bright, noise_ref)``; seeds off the frame are never bright.
    """
    from scipy import ndimage as _ndi
    noise_ref = float(np.nanmedian(compute_local_noise_map(data, smooth_sigma_pix=3.0)))
    peak = _ndi.maximum_filter(np.asarray(data, dtype=float), size=3)
    ny, nx = peak.shape
    ix = np.rint(np.asarray(seed['x_init'], dtype=float)).astype(int)
    iy = np.rint(np.asarray(seed['y_init'], dtype=float)).astype(int)
    on = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
    bright = np.zeros(len(seed), dtype=bool)
    bright[on] = peak[iy[on], ix[on]] > float(peak_noise) * noise_ref
    return bright, noise_ref


def _read_satstar_handoff_table(path, label, kind):
    """Read a satstar hand-off table that exists, or raise.

    An existing file that does not parse is a corrupt product, never "no
    hand-off": the satstar writer publishes atomically
    (``saturated_star_finding._publish_satstar_product``), so a reader cannot
    catch one mid-write.  This used to print ``hand-off skipped: unreadable``
    and carry on, which let the fan-out task exit 0 with the hand-off silently
    missing from that frame -- and the m5 finalize then read the same file in
    ``_satstar_cofit_positions`` and died hours later (10678 o098/o087,
    2026-10-18).  Raising here fails the task that can be rerun, minutes in.
    """
    try:
        return Table.read(path)
    except (OSError, ValueError, IORegistryError) as exc:
        # First line only: IORegistryError appends astropy's whole format table.
        why = (str(exc).splitlines() or [''])[0]
        raise RuntimeError(
            f"[{label}] {kind} hand-off: {path} exists but is unreadable "
            f"({type(exc).__name__}: {why}).  It is a corrupt satstar product "
            f"(a size of 0 or 2880 bytes is the usual tell).  Move it aside "
            f"with that frame's satstar catalog and completion marker, and "
            f"rerun the fan-out task that fits the frame.") from exc


def _gate_reject_handoff_xy(rejected_path, satstar_table, fwhm_pix, *,
                            label='', accepted_excl_fwhm=1.5):
    """Frame-pixel positions the satstar implied-peak gate handed to daophot.

    ``get_saturated_stars`` persists every post-fit reject to
    ``*_satstar_rejected.fits`` with a ``reject_reason``.
    ``'implied_peak_gate'`` rejects are handed off: the gate located and fitted
    the star and judged it too faint to be saturated, so the star belongs to
    the daophot channel.  A ``'fit_quality_gate'`` reject is handed off only
    when its recorded ``satstar_implied_peak`` is below half its
    ``sat_severity_floor`` and its ``satstar_observed_peak`` is not at or above
    it -- the implied-peak test, which the satstar gate skips for fits that
    failed ``accept_satstar_fit`` -- and its ``flux_fit`` and implied peak are
    both positive.  Other fit-quality rejects (garbage or unconstrained fits,
    including spurious candidates) are not handed off, and tables without the
    peak columns behave as before.  Env
    ``DAOPHOT_HANDOFF_FAINT_FIT_QUALITY=0`` (default on; parsed by
    ``_handoff_env_flag``) restricts the hand-off to implied-peak-gate
    rejects.

    Positions are the reject's own ``xcentroid``/``ycentroid`` -- frame pixels of
    the very file the satstar fit ran on, so they are immune to a later WCS
    update (the cached satstar catalog is re-projected on the sky; pixels need
    no re-projection).  A reject within ``accepted_excl_fwhm`` FWHM of an
    ACCEPTED satstar is dropped from the hand-off: that position is the
    accepted star's (model-subtracted) core, where a daophot fit would
    double-count it.

    Parameters
    ----------
    rejected_path : str or None
        Path of this frame and phase's ``*_satstar_rejected.fits``.
    satstar_table : `~astropy.table.Table` or None
        The frame's accepted satstar catalog.
    fwhm_pix : float
        PSF FWHM in pixels.
    label : str
        Log prefix.
    accepted_excl_fwhm : float
        Exclusion radius around accepted satstars, in FWHM.

    Returns
    -------
    xy : `~numpy.ndarray` (N, 2) or None
        Hand-off positions; None when there are none (the filter is then
        unchanged).
    radius_pix : float
        Exemption radius, ``max(1.0, 0.5 * fwhm_pix)``: the daophot fit of
        the handed-off star converges on the same core, while a wing or spike
        detection lies farther out.
    """
    radius_pix = max(1.0, 0.5 * float(fwhm_pix))
    # Parsed before any early return, so a malformed value fails on every
    # frame, not only on frames that happen to have a rejected table.
    faint_fq_on = _handoff_env_flag('DAOPHOT_HANDOFF_FAINT_FIT_QUALITY', True)
    if not rejected_path or not os.path.exists(rejected_path):
        return None, 0.0
    rej = _read_satstar_handoff_table(rejected_path, label, 'gate-reject')
    need = ('reject_reason', 'xcentroid', 'ycentroid')
    if len(rej) == 0 or any(c not in rej.colnames for c in need):
        return None, 0.0
    reason = np.asarray(rej['reject_reason']).astype(str)
    xr = np.asarray(rej['xcentroid'], dtype=float)
    yr = np.asarray(rej['ycentroid'], dtype=float)
    handed = reason == 'implied_peak_gate'
    # A fit_quality_gate reject never reaches the implied-peak test (the gate
    # only runs on fits that passed accept_satstar_fit), but the rejected table
    # still records both peaks.  When they say the star cannot be saturated --
    # the same test the implied-peak gate applies -- the star belongs to the
    # daophot channel just like an implied-peak reject.  Without this, a weakly
    # saturated star whose satstar wing fit scores qfit > 5 is dropped by the
    # satstar channel AND loses its daophot fit: its whole 5x5 fit box sits in
    # the any-group SATURATED disc (jump-step snowball expansion makes it
    # ~45 px), so the fit is fully masked and returns NaN
    # (gc-treasury o111 F480M: 105 fit_quality_gate rejects on one frame).
    # Env DAOPHOT_HANDOFF_FAINT_FIT_QUALITY=0 turns this extension off
    # (implied-peak-gate rejects only, the pre-extension behaviour).
    n_fq = 0
    peak_cols = ('satstar_implied_peak', 'satstar_observed_peak',
                 'sat_severity_floor')
    if faint_fq_on and all(c in rej.colnames for c in peak_cols):
        half = 0.5 * np.asarray(rej['sat_severity_floor'], dtype=float)
        imp = np.asarray(rej['satstar_implied_peak'], dtype=float)
        obs = np.asarray(rej['satstar_observed_peak'], dtype=float)
        # Positivity guard: a fit with flux <= 0 or implied peak <= 0 is an
        # unconstrained wing fit, not evidence of a faint star; "implied peak
        # below half the floor" is then trivially true (o111 F480M: 274 of the
        # 1265 fit-quality rejects meeting the peak test had flux <= 0 or
        # implied peak <= 0).
        positive = np.isfinite(imp) & (imp > 0)
        if 'flux_fit' in rej.colnames:
            flux = np.asarray(rej['flux_fit'], dtype=float)
            positive &= np.isfinite(flux) & (flux > 0)
        faint_fq = ((reason == 'fit_quality_gate') & (half > 0)
                    & positive & (imp < half)
                    & ~(np.isfinite(obs) & (obs >= half)))
        n_fq = int(faint_fq.sum())
        handed = handed | faint_fq
    keep = handed & np.isfinite(xr) & np.isfinite(yr)
    if not keep.any():
        return None, 0.0
    if n_fq:
        print(f"[{label}] gate-reject hand-off: {n_fq} fit-quality reject(s) "
              f"whose implied and observed peaks are below half the "
              f"saturation floor are handed off too", flush=True)
    xy = np.column_stack([xr[keep], yr[keep]])
    n_near_acc = 0
    if (satstar_table is not None and len(satstar_table)
            and 'xcentroid' in satstar_table.colnames
            and 'ycentroid' in satstar_table.colnames):
        xa = np.asarray(satstar_table['xcentroid'], dtype=float)
        ya = np.asarray(satstar_table['ycentroid'], dtype=float)
        ok = np.isfinite(xa) & np.isfinite(ya)
        if ok.any():
            near_acc = _L._protect_mask(
                xy[:, 0], xy[:, 1], np.column_stack([xa[ok], ya[ok]]),
                accepted_excl_fwhm * float(fwhm_pix))
            n_near_acc = int(near_acc.sum())
            xy = xy[~near_acc]
    print(f"[{label}] gate-reject hand-off: {len(xy)} gate "
          f"reject(s) ({n_fq} of them faint fit-quality) exempt from the "
          f"near-saturation filter "
          f"(r={radius_pix:.2f}px; {n_near_acc} dropped as within "
          f"{accepted_excl_fwhm:g} FWHM of an accepted satstar)", flush=True)
    if len(xy) == 0:
        return None, 0.0
    return xy, radius_pix


def _sat_component_peak_xy(sci, dqarr, lab, labels, fwhm_pix, data_floor=0.0):
    """Star positions inside the given SATURATED components, from ``sci`` peaks.

    Usable pixels have a finite ``sci`` value and no ``DO_NOT_USE`` flag.  A
    usable pixel is a peak when it is the maximum of the component pixels in
    the ``2 * ceil(fwhm_pix) + 1`` box around it, and, with ``data_floor >
    0``, reaches the floor.  Touching peak pixels (a flat top of tied values)
    give one position, their centre of mass.  Unusable component pixels (a
    truly-lost core) count as brighter than any usable pixel, so the ring
    around a lost core yields no peak; each connected group of them gives one
    position, its centre of mass.

    Parameters
    ----------
    sci : `~numpy.ndarray`
        Frame SCI data.
    dqarr : `~numpy.ndarray`
        Frame DQ array.
    lab : `~numpy.ndarray` of int
        SATURATED component labels (``scipy.ndimage.label``).
    labels : array-like of int
        Components to search.
    fwhm_pix : float
        PSF FWHM in pixels.
    data_floor : float
        Minimum value of a usable peak; 0 disables it.

    Returns
    -------
    xy : `~numpy.ndarray` (N, 2)
        Positions (x, y), frame pixels: usable peaks, then lost-core centres.
    """
    from scipy import ndimage as _ndi
    sci = np.asarray(sci, dtype=float)
    comp = np.isin(lab, np.asarray(labels, dtype=int))
    usable = (np.isfinite(sci)
              & ((dqarr & _L.dqflags.pixel['DO_NOT_USE']) == 0))
    lost = comp & ~usable
    vals = np.where(comp & usable, sci, -np.inf)
    vals[lost] = np.inf
    size = 2 * int(np.ceil(float(fwhm_pix))) + 1
    peak = (comp & usable
            & (vals == _ndi.maximum_filter(vals, size=size, mode='constant',
                                           cval=-np.inf)))
    if data_floor is not None and float(data_floor) > 0:
        peak &= vals >= float(data_floor)
    # a flat top (tied values) marks every pixel of it; keep one position
    pl, npk = _ndi.label(peak, structure=np.ones((3, 3), dtype=int))
    xy = np.asarray(_ndi.center_of_mass(peak, pl, np.arange(1, npk + 1)),
                    dtype=float).reshape(-1, 2)[:, ::-1]
    if lost.any():
        hl, nh = _ndi.label(lost)
        hc = np.asarray(_ndi.center_of_mass(lost, hl, np.arange(1, nh + 1)),
                        dtype=float).reshape(-1, 2)
        xy = np.vstack([xy, hc[:, ::-1]])
    return xy


def _unaccepted_sat_component_xy(dqarr, satstar_table, fwhm_pix, *,
                                 sci=None, data_floor=0.0,
                                 label='', accepted_excl_fwhm=1.5,
                                 peak_min_area=0):
    """Centroids of SATURATED components the satstar channel did not accept.

    The gate-reject hand-off only sees stars that reached the satstar FIT.  A
    weakly saturated star can leave the satstar channel earlier -- the
    pre-fit severity gate in ``find_saturated_stars`` drops a component with
    no NaN-variance core whose data peak is below the saturation floor, and
    records nothing -- and its any-group SATURATED core is then masked out of
    the daophot fit (NaN fit, or a fit deleted by the near-saturation filter).
    gc-treasury o111 F480M exp00003 nrcblong: 113 such pre-fit drops; 106 of
    the 146 bright non-accepted SATURATED components left >50% unsubtracted in
    the residual had no satstar row.

    Handing off every component that does not hold an accepted satstar makes
    the daophot channel responsible for all of them.  Positions within
    ``accepted_excl_fwhm`` FWHM of an accepted satstar are dropped here, and
    ``_handoff_restore_pixels`` also skips any component holding an accepted
    centre (by default; env ``DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM``
    keeps such components and masks only a radius around the centre), so
    accepted cores stay masked and model-filled.

    With ``sci``, a component with no finite ``sci`` pixel is never handed
    off, whatever ``data_floor`` is: ``_handoff_restore_pixels`` has nothing
    to give back to the fit there, and the position would only gain the
    near-saturation exemption (o111 F480M with no floor: 477 of 3371 handed
    components had no finite pixel).  With ``data_floor > 0`` as well, a
    component is handed off only when its brightest finite ``sci`` pixel is
    at or above ``data_floor``, below which a SATURATED flag is taken to be
    spurious (persistence, JUMP mis-tag, bad pixel) rather than a star.  The
    frame preparation takes the floor from ``_daophot_handoff_data_floor``
    (default 0), not from the satstar finder's ``_SATSTAR_DATA_FLOOR``.

    Validation scope (``DAOPHOT_HANDOFF_UNACCEPTED_SAT``, default floor 0).
    It is on by default only for ``_DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS``
    (gc-treasury); elsewhere it is an export.  gc-treasury F480M: o111
    nrcblong exp1-6 per frame and the 12-frame o111 m6 end-to-end run of
    #972.  Per-frame re-runs of the production m7 pass, fixC alone against
    the defaults (unmeasured SATURATED candidates; single-exposure transients
    handed off and fitted), 3 frames each:

    * gc-treasury o043 F212N: 18 -> 0; 2 transients.
    * gc-treasury o043 F480M: 923 -> 340; 4 transients.
    * sgra F405N: 2871 -> 281; 0.  cefcf F360M: 3244 -> 242; 0.
    * crowded_l3 F410M: 1581 -> 83; 0.  crowded_l20 F182M: 489 -> 24; 0.

    The transients are compact cosmic-ray hits with no JUMP flag (9-12 px;
    the other exposures show < 0.5% of their peak there).  With the hand-off
    off they stay unsubtracted and uncatalogued; with it on they get a PSF
    fit that leaves a ring.  No data floor removes them, since they are
    bright; a transient guard would.  The earlier o111 nrcb3 exp1-6 F212N
    measurement (6 of 8 single-exposure CR/snowball transients fitted) is
    the same class.  Not validated: the extended-emission targets and MIRI
    (the hand-off is NIRCam-only).  W51 F480M (12 production frames,
    selection only, no fitting run): 134.7 components per frame lie more
    than 1.5 FWHM from an accepted satstar; 41.5 of them have no finite SCI
    pixel and are skipped here, leaving 93.2 per frame to hand off, 39.5 of
    them with a finite maximum below 300 MJy/sr.
    * F212N (o111 nrcb3 exp1-6): single-exposure cosmic-ray and snowball
      SATURATED transients are handed off and fitted (6 of 8).  They are
      bright, so no data floor removes them; this needs a transient guard.
      In the o105 m7 A/B the extensions lost 263 F212N stars and gained 87
      (F480M: gained 76, lost about 0); ``DAOPHOT_HANDOFF_FILTERS`` limits
      them to listed bandpasses (``_daophot_handoff_in_filter_scope``).

    With ``peak_min_area > 0`` (and ``sci``), a kept component of at least
    ``peak_min_area`` pixels is handed off at its ``sci`` local maxima
    (``_sat_component_peak_xy``) instead of its centre of mass.  In crowded
    long-wavelength fields the late-group SATURATED flag of neighbouring stars
    merges into large components: wd2 F277W nrcblong exp1 has 19 components
    of more than 1000 px (the largest 34702 px), and for the 326 dolphot stars
    with no F277W value the centre of mass lies a median 26 px from the star,
    so neither the near-saturation exemption nor the pixel restore reaches
    them.  Local maxima (5x5 box) of one such frame lie within 1 px of 237 of
    those stars.  Default 0 keeps the centre of mass for every component.
    Validation scope: wd2 m7 A/B on the production m6 inputs (#1125).  With
    ``peak_min_area=50`` the hand-off gives a row with ``|dm| < 0.3`` against
    dolphot for 239 of the 327 bright stars with no F277W value (centre of
    mass: 7), 57 of 98 in F250M (17) and 95 of 151 in F300M (13).  The
    18.6-21 mag bins change by at most 0.002, and core rows with no dolphot
    source within 0.1" fall from 616 to 483 in F277W.  Combined with
    ``--deblend-satstars`` it recovers 48 of the 327.  Not yet validated
    through m8 or on other fields.

    Parameters
    ----------
    dqarr : `~numpy.ndarray`
        Frame DQ array.
    satstar_table : `~astropy.table.Table` or None
        Accepted satstars (``xcentroid``/``ycentroid``).
    fwhm_pix : float
        PSF FWHM in pixels.
    sci : `~numpy.ndarray` or None
        Frame SCI data (same shape as ``dqarr``), used for the finite-pixel
        test and the data floor; None skips both.
    data_floor : float
        Minimum in-component finite ``sci`` maximum; 0 disables the floor.
    label : str
        Log prefix.
    accepted_excl_fwhm : float
        Exclusion radius around accepted satstars, in FWHM.
    peak_min_area : int
        Component area (pixels) from which the hand-off uses ``sci`` local
        maxima instead of the centre of mass; 0 disables it.  Needs ``sci``.

    Returns
    -------
    xy : `~numpy.ndarray` (N, 2) or None
        Component centres of mass, or local maxima of large components
        (x, y), frame pixels; None when there are none.
    """
    from scipy import ndimage as _ndi
    if dqarr is None:
        return None
    sat = (dqarr & _L.dqflags.pixel['SATURATED']) != 0
    if not sat.any():
        return None
    lab, n = _ndi.label(sat)
    idx = np.arange(1, n + 1)
    com = np.asarray(_ndi.center_of_mass(sat, lab, idx),
                     dtype=float).reshape(-1, 2)
    xy = com[:, ::-1]
    floor_txt = ''
    n_peak_comp = 0
    if sci is not None:
        sci_f = np.asarray(sci, dtype=float)
        # brightest finite pixel per component; -inf where it has none
        cmax = np.asarray(_ndi.maximum(
            np.where(np.isfinite(sci_f), sci_f, -np.inf), labels=lab,
            index=idx), dtype=float).reshape(-1)
        keep = np.isfinite(cmax)
        floor_txt = f"{int((~keep).sum())} with no finite pixel, "
        if data_floor is not None and float(data_floor) > 0:
            above = keep & (cmax >= float(data_floor))
            floor_txt += (f"{int((keep & ~above).sum())} below the "
                          f"{float(data_floor):g} data floor, ")
            keep = above
        if peak_min_area is not None and int(peak_min_area) > 0:
            area = np.bincount(lab.ravel(), minlength=n + 1)[1:]
            big = keep & (area >= int(peak_min_area))
            if big.any():
                peak_xy = _sat_component_peak_xy(
                    sci_f, dqarr, lab, idx[big], fwhm_pix,
                    data_floor=data_floor)
                n_peak_comp = int(big.sum())
                # positions per large component (lost-core centres included)
                py = np.clip(np.rint(peak_xy[:, 1]).astype(int), 0,
                             lab.shape[0] - 1)
                px = np.clip(np.rint(peak_xy[:, 0]).astype(int), 0,
                             lab.shape[1] - 1)
                per = np.bincount(lab[py, px], minlength=n + 1)[idx[big]]
                floor_txt += (f"{n_peak_comp} of >= {int(peak_min_area)} "
                              f"px handed off at {len(peak_xy)} peak(s), "
                              f"median {np.median(per):g} / max {per.max()} "
                              f"per component, ")
                keep = keep & ~big
                xy = np.vstack([xy[keep], peak_xy])
            else:
                xy = xy[keep]
        else:
            xy = xy[keep]
    n_near_acc = 0
    if (len(xy) and satstar_table is not None and len(satstar_table)
            and 'xcentroid' in satstar_table.colnames
            and 'ycentroid' in satstar_table.colnames):
        xa = np.asarray(satstar_table['xcentroid'], dtype=float)
        ya = np.asarray(satstar_table['ycentroid'], dtype=float)
        ok = np.isfinite(xa) & np.isfinite(ya)
        if ok.any():
            near_acc = _L._protect_mask(
                xy[:, 0], xy[:, 1], np.column_stack([xa[ok], ya[ok]]),
                accepted_excl_fwhm * float(fwhm_pix))
            n_near_acc = int(near_acc.sum())
            xy = xy[~near_acc]
    what = 'position(s) from' if n_peak_comp else 'of'
    print(f"[{label}] unaccepted-SATURATED hand-off: {len(xy)} {what} {n} "
          f"SATURATED component(s) handed to daophot ({floor_txt}"
          f"{n_near_acc} dropped as within {accepted_excl_fwhm:g} FWHM of an "
          f"accepted satstar)", flush=True)
    if len(xy) == 0:
        return None
    return xy


_HANDOFF_BANDPASS_RE = re.compile(r'^F\d{3,4}(W2|[WMN])$')


def _daophot_handoff_in_filter_scope(filtername):
    """Whether the opt-in hand-off extensions apply to ``filtername``.

    Env ``DAOPHOT_HANDOFF_FILTERS``: bandpass names separated by commas
    and/or spaces, case-insensitive.  Unset or blank applies the extensions
    to every bandpass (the behaviour before this switch).  When it is set, a
    bandpass that is not listed runs with ``DAOPHOT_HANDOFF_UNACCEPTED_SAT``
    off and ``DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM`` unset, whatever
    those variables say, so an out-of-scope frame gets the same hand-offs as
    a run with the extensions off (gate rejects plus the severity drops,
    which ``_daophot_handoff_xy`` reads only while the component hand-off is
    off).

    One cataloging submission covers every filter of a field, because the m7
    finalize does the cross-band merge, so a per-bandpass choice has to be
    made here rather than in the job environment.  In the gc-treasury o105 m7
    A/B (extensions on vs off), the extensions helped F480M and hurt F212N.
    The counts are control-corrected stars that one arm fits and the other
    leaves in its residual:

    * F480M: 76 more stars, about 0 lost, and 41 fewer whole-star leftovers;
    * F212N: 263 stars lost and 87 gained.

    Every differing row lies within about 4" of an accepted satstar.

    Parameters
    ----------
    filtername : str or None
        The frame's bandpass.  None is accepted only when the variable is
        unset or blank.

    Returns
    -------
    bool

    Raises
    ------
    ValueError
        A listed name is not a bandpass (``F`` + 3-4 digits + ``W``/``M``/
        ``N``/``W2``), or the variable is set and ``filtername`` is None.  A
        typo would otherwise switch the extensions off for every filter
        without a word.
    """
    raw = os.environ.get('DAOPHOT_HANDOFF_FILTERS', '')
    scope = [tok.upper() for tok in raw.replace(',', ' ').split()]
    bad = [tok for tok in scope if not _HANDOFF_BANDPASS_RE.match(tok)]
    if bad:
        raise ValueError(
            f"DAOPHOT_HANDOFF_FILTERS={raw!r}: {bad} not bandpass names "
            f"(e.g. 'F480M' or 'F480M,F405N'; unset applies the opt-in "
            f"hand-off extensions to every bandpass)")
    if not scope:
        return True
    if filtername is None:
        raise ValueError(
            f"DAOPHOT_HANDOFF_FILTERS={raw!r} is set but the caller passed no "
            f"bandpass, so the hand-off scope cannot be decided")
    return str(filtername).upper() in scope


def _daophot_handoff_data_floor():
    """Data floor for the unaccepted-SATURATED daophot hand-off (MJy/sr).

    Env ``DAOPHOT_HANDOFF_DATA_FLOOR``; unset or blank gives 0 (no floor).
    It is independent of the satstar finder's floor (env
    ``SATSTAR_DATA_FLOOR`` / per-filter ``_SATSTAR_DATA_FLOOR``), which it
    does not read and does not change.  Inheriting the finder's 1000 MJy/sr
    F480M floor failed on gc-treasury o111 F480M: 34-48 bright weakly
    saturated stars per frame peak at 710-990 MJy/sr and stayed unsubtracted
    (31-40 bright non-accepted SATURATED components per frame left >50%
    unsubtracted, against 3-10 with no floor).  The default of 0 is
    validated only for gc-treasury F480M; see the validation scope in
    ``_unaccepted_sat_component_xy`` before enabling the hand-off elsewhere.

    Returns
    -------
    float
        The floor; 0 disables it.

    Raises
    ------
    ValueError
        The value is not a finite number >= 0.
    """
    raw = os.environ.get('DAOPHOT_HANDOFF_DATA_FLOOR', '')
    if not raw.strip():
        return 0.0
    try:
        floor = float(raw)
    except ValueError:
        floor = np.nan
    if not (np.isfinite(floor) and floor >= 0):
        raise ValueError(
            f"DAOPHOT_HANDOFF_DATA_FLOOR={raw!r} is not a finite number >= 0 "
            f"(MJy/sr; 0 or unset disables the hand-off data floor)")
    return floor


def _daophot_handoff_peak_min_area():
    """Component area from which the unaccepted-SATURATED hand-off uses peaks.

    Env ``DAOPHOT_HANDOFF_PEAK_MIN_AREA`` (pixels); unset or blank gives 0,
    which hands off every component at its centre of mass.  A positive value
    hands off components of at least that many pixels at their ``sci`` local
    maxima (see ``_unaccepted_sat_component_xy``).

    Returns
    -------
    int
        The area; 0 disables the peak hand-off.

    Raises
    ------
    ValueError
        The value is not an integer >= 0.
    """
    raw = os.environ.get('DAOPHOT_HANDOFF_PEAK_MIN_AREA', '')
    if not raw.strip():
        return 0
    try:
        area = int(raw)
    except ValueError:
        area = -1
    if area < 0:
        raise ValueError(
            f"DAOPHOT_HANDOFF_PEAK_MIN_AREA={raw!r} is not an integer >= 0 "
            f"(pixels; 0 or unset hands off component centres of mass)")
    return area


def _daophot_handoff_restore_accepted_excl_fwhm(filtername=None):
    """Accepted-satstar exclusion radius of the hand-off pixel restore.

    Env ``DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM`` (FWHM); unset or blank
    gives None, under which ``_handoff_restore_pixels`` skips every
    SATURATED component that holds an accepted satstar centre.  A value
    ``>= 0`` keeps those components and leaves masked only the pixels within
    that many FWHM of an accepted centre (see ``_handoff_restore_pixels``).
    A ``filtername`` outside ``DAOPHOT_HANDOFF_FILTERS``
    (``_daophot_handoff_in_filter_scope``) gives None; the value is parsed
    first, so a malformed one fails on every bandpass.

    Parameters
    ----------
    filtername : str or None
        The frame's bandpass.

    Returns
    -------
    float or None
        The radius in FWHM; None keeps the component skip.

    Raises
    ------
    ValueError
        The value is not a finite number >= 0.
    """
    raw = os.environ.get('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM', '')
    if not raw.strip():
        return None
    try:
        excl = float(raw)
    except ValueError:
        excl = np.nan
    if not (np.isfinite(excl) and excl >= 0):
        raise ValueError(
            f"DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM={raw!r} is not a "
            f"finite number >= 0 (FWHM; unset skips every component holding "
            f"an accepted satstar)")
    if not _daophot_handoff_in_filter_scope(filtername):
        return None
    return excl


def severity_dropped_path(rejected_path):
    """The ``*_satstar_severity_dropped.fits`` written beside a frame's
    ``*_satstar_rejected.fits`` (same satstar run and suffix); None when
    ``rejected_path`` is empty or not a ``*_satstar_rejected.fits`` name."""
    tail = '_satstar_rejected.fits'
    if not rejected_path or not str(rejected_path).endswith(tail):
        return None
    return str(rejected_path)[:-len(tail)] + '_satstar_severity_dropped.fits'


def _severity_drop_handoff_xy(drops_path, satstar_table, fwhm_pix, *,
                              label='', accepted_excl_fwhm=1.5):
    """Positions of the satstar severity-gate drops, handed off to daophot.

    ``find_saturated_stars`` drops a DQ-SATURATED component with no
    NaN-variance pixel whose data peak is below the filter's
    ``SAT_SEVERITY_FLOOR``: the star still has a valid rate from its early
    groups, so it belongs to the daophot channel.  But the drop wrote nothing,
    so no hand-off reached it, and daophot masks its any-group SATURATED core
    and deletes fits next to it -- neither channel modelled the star.  On
    10678 F480M NRCBLONG cal frames (BRIGHT2, 4 groups) the gate drops ~300-450
    components per frame with median core ~1300 MJy/sr, and the gc-treasury
    F480M residual mosaic leaves 28-37% of all stars with data peaks of
    1000-2500 MJy/sr whole.  ``remove_saturated_stars`` now persists the drops
    no later seeding took back (``severity_drop_table``); this reads them.

    The position is the component's peak pixel, so ``_handoff_restore_pixels``
    returns its late-group pixels (all of which have a valid rate: the gate
    only drops components with no NaN-variance pixel) to the fit.  Positions
    within ``accepted_excl_fwhm`` FWHM of an accepted satstar are dropped, as
    for the gate-reject hand-off.  A missing file (a satstar catalog cached
    before the file existed) hands off nothing.

    Transient guard (env ``DAOPHOT_HANDOFF_SEVERITY_DROP_PEAK_GUARD``, default
    on): a drop whose ``core_peak`` is below its row's ``sat_data_floor`` is
    not handed off.  A pixel that saturates from the star's own flux has a
    ramp-fit rate of at least the readout bound S * PHOTMJSR / t_last.  The
    default floor is the filter's table value lowered to FRAC (0.5) x that
    bound (``_resolve_satstar_data_floor``), so the bound is at least twice
    the floor.  An explicit floor, env SATSTAR_DATA_FLOOR, a
    SATSTAR_DATA_FLOOR_READOUT_FRAC above 0.5 or a header without the
    readout keywords (table value only) carries no such margin.  A cosmic
    ray that saturates a pixel leaves the rate of the groups before it: sky,
    plus any neighbour's wing.  The data-floor gate tests the 5 px maximum
    filter, so such a block passes on a neighbouring star's pixels.
    On 10678 F480M NRCBLONG (o081 + o061 exposure 1, floor 448 MJy/sr), 3
    of 503 drops fall below the floor, at 44-196 MJy/sr, and none of the 3
    has an F212N counterpart in the STScI level-3 catalog.  Two are 3x3
    SATURATED blocks on the sky beside a 480-600 MJy/sr star, and the third
    sits in a JUMP_DET patch.  Of the other 500 (670-2090 MJy/sr), 497 match
    F212N within 80 mas and 3 match F480M; a 3" offset control matches 2-4%.
    A minimum ``npix`` cannot do this job.  The jwst saturation step grows
    each flag to 3x3, so 57 of the 200 o081 drops are 9 px stars, the size of
    a 1 px hit.  Files written before the ``sat_data_floor`` column existed
    are not guarded.  A cosmic ray on the core of a star fainter than the
    floor is skipped too, and that star stays unmodelled (its SATURATED core
    is masked out of the daophot fit) as it was before the hand-off existed;
    no drop the guard skipped in these two exposures is a star.

    Returns
    -------
    xy : `~numpy.ndarray` (N, 2) or None
    radius_pix : float
        ``max(1.0, 0.5 * fwhm_pix)``; 0.0 when ``xy`` is None.
    """
    if not drops_path or not os.path.exists(drops_path):
        return None, 0.0
    tab = _read_satstar_handoff_table(drops_path, label, 'severity-drop')
    if (len(tab) == 0 or 'xcentroid' not in tab.colnames
            or 'ycentroid' not in tab.colnames):
        return None, 0.0
    n_transient = 0
    if (_handoff_env_flag('DAOPHOT_HANDOFF_SEVERITY_DROP_PEAK_GUARD', True)
            and 'core_peak' in tab.colnames
            and 'sat_data_floor' in tab.colnames):
        floor = np.asarray(tab['sat_data_floor'], dtype=float)
        peak = np.asarray(tab['core_peak'], dtype=float)
        transient = np.isfinite(floor) & (floor > 0) & ~(peak >= floor)
        n_transient = int(transient.sum())
        tab = tab[~transient]
    xy = np.column_stack([np.asarray(tab['xcentroid'], dtype=float),
                          np.asarray(tab['ycentroid'], dtype=float)])
    xy = xy[np.isfinite(xy).all(axis=1)]
    n_near_acc = 0
    if (len(xy) and satstar_table is not None and len(satstar_table)
            and 'xcentroid' in satstar_table.colnames
            and 'ycentroid' in satstar_table.colnames):
        xa = np.asarray(satstar_table['xcentroid'], dtype=float)
        ya = np.asarray(satstar_table['ycentroid'], dtype=float)
        ok = np.isfinite(xa) & np.isfinite(ya)
        if ok.any():
            near_acc = _L._protect_mask(
                xy[:, 0], xy[:, 1], np.column_stack([xa[ok], ya[ok]]),
                accepted_excl_fwhm * float(fwhm_pix))
            n_near_acc = int(near_acc.sum())
            xy = xy[~near_acc]
    radius_pix = max(1.0, 0.5 * float(fwhm_pix))
    print(f"[{label}] severity-drop hand-off: {len(xy)} weakly saturated "
          f"star(s) the satstar severity gate dropped are handed to daophot "
          f"(r={radius_pix:.2f}px; {n_near_acc} dropped as within "
          f"{accepted_excl_fwhm:g} FWHM of an accepted satstar, "
          f"{n_transient} as transients with a core below the data floor)",
          flush=True)
    if len(xy) == 0:
        return None, 0.0
    return xy, radius_pix


def _daophot_handoff_xy(dqarr, sci, satstar_table, rejected_path, fwhm_pix, *,
                        data_floor=None, unaccepted_sat_default=False,
                        label='manual', filtername=None):
    """Every position handed from the satstar channel to daophot on a frame.

    The gate-reject hand-off (``_gate_reject_handoff_xy``: implied-peak-gate
    rejects plus faint fit-quality rejects), the severity-drop hand-off
    (``_severity_drop_handoff_xy``: the components the satstar finder's
    pre-fit severity gate dropped and nothing re-seeded; env
    ``DAOPHOT_HANDOFF_SEVERITY_DROPS``, default on) and, when env
    ``DAOPHOT_HANDOFF_UNACCEPTED_SAT`` is on (parsed by
    ``_handoff_env_flag``; unset or blank gives ``unaccepted_sat_default``,
    which the frame preparation takes from
    ``_unaccepted_sat_handoff_default``: on for the targets in
    ``_DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS``, off elsewhere), every SATURATED component without an accepted
    satstar that has a finite ``sci`` pixel reaching ``data_floor``
    (``_unaccepted_sat_component_xy``).  That component hand-off includes the
    severity drops, so the drop file is not read when it is on.
    ``data_floor=None`` reads it from
    ``_daophot_handoff_data_floor``, and only when the component hand-off is
    on, so the floor variable is never parsed on the default path.  Env
    ``DAOPHOT_HANDOFF_PEAK_MIN_AREA`` (``_daophot_handoff_peak_min_area``,
    read only when the component hand-off is on) switches large components
    to a hand-off at their local maxima.  The component hand-off is
    validated for gc-treasury F212N and F480M and the fields listed in
    ``_unaccepted_sat_component_xy``.  Env ``DAOPHOT_HANDOFF_FILTERS``
    limits it to the listed bandpasses (``_daophot_handoff_in_filter_scope``,
    given ``filtername``); outside them it stays off whatever
    ``DAOPHOT_HANDOFF_UNACCEPTED_SAT`` says.

    Returns
    -------
    xy : `~numpy.ndarray` (N, 2) or None
        Hand-off positions (frame pixels).
    radius_pix : float
        Near-saturation exemption radius (0.0 when ``xy`` is None).
    """
    handoff_xy, handoff_radius = _gate_reject_handoff_xy(
        rejected_path, satstar_table, fwhm_pix, label=label)
    # Both parsed on every frame, so a malformed value fails everywhere.
    in_scope = _daophot_handoff_in_filter_scope(filtername)
    component_handoff = _handoff_env_flag('DAOPHOT_HANDOFF_UNACCEPTED_SAT',
                                          unaccepted_sat_default)
    if component_handoff and not in_scope:
        print(f"[{label}] DAOPHOT_HANDOFF_FILTERS="
              f"{os.environ.get('DAOPHOT_HANDOFF_FILTERS', '')!r} does not "
              f"list {filtername}: unaccepted-SATURATED hand-off and "
              f"accepted-component restore off for this frame", flush=True)
        component_handoff = False
    if (_handoff_env_flag('DAOPHOT_HANDOFF_SEVERITY_DROPS', True)
            and not component_handoff):
        drop_xy, drop_radius = _severity_drop_handoff_xy(
            severity_dropped_path(rejected_path), satstar_table, fwhm_pix,
            label=label)
        if drop_xy is not None:
            handoff_xy = (drop_xy if handoff_xy is None
                          else np.vstack([handoff_xy, drop_xy]))
            handoff_radius = max(handoff_radius, drop_radius)
    if component_handoff:
        if data_floor is None:
            data_floor = _daophot_handoff_data_floor()
        comp_xy = _unaccepted_sat_component_xy(
            dqarr, satstar_table, fwhm_pix, sci=sci, data_floor=data_floor,
            label=label, peak_min_area=_daophot_handoff_peak_min_area())
        if comp_xy is not None:
            handoff_xy = (comp_xy if handoff_xy is None
                          else np.vstack([handoff_xy, comp_xy]))
            handoff_radius = max(1.0, 0.5 * float(fwhm_pix))
    return handoff_xy, handoff_radius


def _handoff_restore_pixels(dqarr, data, bad, handoff_xy, satstar_table,
                            fwhm_pix, *, radius_fwhm=3.0,
                            accepted_excl_fwhm=None, label='manual'):
    """Late-group SATURATED pixels of handed-off stars that the fit may use.

    Selects the SATURATED connected components that touch a hand-off position
    (the 3x3 pixels around it), limited to ``radius_fwhm`` FWHM from that
    position, and keeps only pixels whose rate is valid: finite, not flagged
    ``bad`` by ``get_uncertainty`` and not ``DO_NOT_USE`` (truly-lost
    saturation, #567).  With ``accepted_excl_fwhm=None`` (the default) a
    component holding an ACCEPTED satstar's centre is skipped, so an accepted
    star's core stays masked and model-filled.

    With ``accepted_excl_fwhm`` set, such components are kept and the pixels
    within ``accepted_excl_fwhm`` FWHM of any accepted centre are left masked
    instead, in every selected component.  In crowded long-wavelength fields
    the late-group SATURATED areas of neighbouring stars merge, and the merged
    component nearly always holds an accepted satstar: in the wd2 core, 130 of
    133 F277W star-frames handed off at a dolphot star with no catalog value
    lie in such a component (F250M 79 of 81, F300M 95 of 96), so the skip
    leaves the handed-off star's core masked and the satstar fill writes the
    accepted star's model over it.  The exclusion of the component hand-off
    (``_unaccepted_sat_component_xy``, 1.5 FWHM) is the matching choice.
    Pixels left masked are still model-filled by the frame preparation;
    restored pixels keep their measured rate, from which the accepted star's
    model is subtracted as everywhere else.

    Parameters
    ----------
    dqarr : `~numpy.ndarray`
        Frame DQ array.
    data : `~numpy.ndarray`
        Frame SCI data.
    bad : `~numpy.ndarray` of bool
        ``get_uncertainty`` bad-pixel mask.
    handoff_xy : `~numpy.ndarray` (N, 2)
        Hand-off positions (frame pixels).
    satstar_table : `~astropy.table.Table` or None
        Accepted satstars (``xcentroid``/``ycentroid``).
    fwhm_pix : float
        PSF FWHM in pixels.
    radius_fwhm : float
        Radius cap, in FWHM.
    accepted_excl_fwhm : float or None
        None skips every component holding an accepted satstar centre; a
        value ``>= 0`` keeps them and leaves masked the pixels within this
        many FWHM of an accepted centre (0 leaves none masked).
    label : str
        Log prefix of the line printed when ``accepted_excl_fwhm`` is set.

    Returns
    -------
    restore : `~numpy.ndarray` of bool
        Pixels to unmask for the fit and to leave out of the satstar fill.
    """
    from scipy import ndimage as _ndi
    sat = (dqarr & _L.dqflags.pixel['SATURATED']) != 0
    restore = np.zeros(sat.shape, dtype=bool)
    if not sat.any() or handoff_xy is None or len(handoff_xy) == 0:
        return restore
    lab, _ = _ndi.label(sat)
    ny, nx = sat.shape

    def _labels_at(xs, ys, half):
        out = set()
        for xc, yc in zip(np.rint(xs).astype(int), np.rint(ys).astype(int)):
            y0, y1 = max(yc - half, 0), min(yc + half + 1, ny)
            x0, x1 = max(xc - half, 0), min(xc + half + 1, nx)
            if y1 > y0 and x1 > x0:
                out.update(np.unique(lab[y0:y1, x0:x1]).tolist())
        out.discard(0)
        return out

    hx = np.asarray(handoff_xy[:, 0], dtype=float)
    hy = np.asarray(handoff_xy[:, 1], dtype=float)
    labels = _labels_at(hx, hy, 1)
    acc_xy = np.zeros((0, 2))
    acc_labels = set()
    if (satstar_table is not None and len(satstar_table)
            and 'xcentroid' in satstar_table.colnames
            and 'ycentroid' in satstar_table.colnames):
        xa = np.asarray(satstar_table['xcentroid'], dtype=float)
        ya = np.asarray(satstar_table['ycentroid'], dtype=float)
        ok = np.isfinite(xa) & np.isfinite(ya)
        acc_xy = np.column_stack([xa[ok], ya[ok]])
        acc_labels = _labels_at(xa[ok], ya[ok], 0)
    if accepted_excl_fwhm is None:
        labels -= acc_labels
    if not labels:
        return restore
    comp = np.isin(lab, sorted(labels))
    yy, xx = np.nonzero(comp)
    near = _L._protect_mask(xx, yy, np.column_stack([hx, hy]),
                            radius_fwhm * float(fwhm_pix))
    if accepted_excl_fwhm is not None:
        excl = _L._protect_mask(xx, yy, acc_xy,
                                float(accepted_excl_fwhm) * float(fwhm_pix))
        print(f"[{label}] hand-off restore: {len(labels & acc_labels)} of "
              f"{len(labels)} selected SATURATED component(s) hold an "
              f"accepted satstar and are kept; {int((near & excl).sum())} "
              f"px within {float(accepted_excl_fwhm):g} FWHM of an accepted "
              f"centre left masked", flush=True)
        near &= ~excl
    restore[yy[near], xx[near]] = True
    valid = (np.isfinite(data) & ~np.asarray(bad, dtype=bool)
             & ((dqarr & _L.dqflags.pixel['DO_NOT_USE']) == 0))
    return restore & valid


# Radius (pixels) around each handed-off star inside which a negative hole in
# the subtracted resbg map is undone, and the width of the annulus outside it
# that sets the floor.  wd2 refit replay: with these values the handed-off LW
# stars go from ~-0.3 mag against dolphot to median dm +0.003 / +0.029 / +0.016
# (F250M / F277W / F300M) and SW is unchanged; with a frame-median floor,
# r = 6 px leaves F277W at +0.05 mag.
_HANDOFF_RESBG_CLIP_RADIUS_PIX = 10.0
_HANDOFF_RESBG_CLIP_ANNULUS_PIX = 5.0


def _clip_resbg_hole_at_handoff(data, bg, handoff_xy,
                                radius=_HANDOFF_RESBG_CLIP_RADIUS_PIX,
                                annulus_width=_HANDOFF_RESBG_CLIP_ANNULUS_PIX):
    """Remove the pedestal a negative resbg hole adds under hand-off stars.

    The resbg map is built from the previous phase's residuals, which never
    modelled a handed-off saturated star, so it carries a negative hole at the
    core.  ``data = crf - bg`` then sits on a positive pedestal and the fit
    inflates.  Within ``radius`` of each hand-off position the data are
    lowered by ``max(bg, floor) - bg``, so they become ``crf - max(bg,
    floor)``.  ``floor`` is the median of the valid ``bg`` in the annulus
    ``radius <= r < radius + annulus_width`` around that star, so it follows
    a background gradient.  Where two stars' circles overlap the higher floor
    applies.

    Valid ``bg`` is finite and nonzero (an exact zero is a reproject miss).
    Pixels with invalid ``bg``, non-finite ``data`` or ``data == 0`` (detector
    gap) are left alone, as is everything outside ``radius``, and so is a star
    whose annulus holds no valid ``bg``.

    Parameters
    ----------
    data : `~numpy.ndarray`
        Frame data after the ``bg`` subtraction.  Not modified.
    bg : `~numpy.ndarray`
        The subtracted background map, same shape as ``data``.
    handoff_xy : `~numpy.ndarray` (N, 2) or None
        Hand-off positions, (x, y) frame pixels.
    radius : float
        Clip radius in pixels.
    annulus_width : float
        Width in pixels of the floor annulus outside ``radius``.

    Returns
    -------
    out : `~numpy.ndarray`
        Corrected copy of ``data``.
    n_star : int
        Number of hand-off positions with a floor.
    n_pix : int
        Number of pixels changed.
    removed : `~numpy.ndarray`
        Values subtracted from the changed pixels (all positive).
    """
    out = np.array(data, copy=True)
    empty = np.zeros(0, dtype=float)
    if handoff_xy is None or len(handoff_xy) == 0 or radius <= 0:
        return out, 0, 0, empty
    bg = np.asarray(bg, dtype=float)
    valid_bg = np.isfinite(bg) & (bg != 0)
    ny, nx = out.shape
    floor = np.full(out.shape, -np.inf)
    rout = radius + max(float(annulus_width), 0.0)
    n_star = 0
    for xc, yc in np.asarray(handoff_xy, dtype=float):
        if not (np.isfinite(xc) and np.isfinite(yc)):
            continue
        x0, x1 = max(int(np.floor(xc - rout)), 0), min(int(np.ceil(xc + rout)) + 1, nx)
        y0, y1 = max(int(np.floor(yc - rout)), 0), min(int(np.ceil(yc + rout)) + 1, ny)
        if x1 <= x0 or y1 <= y0:
            continue
        yy, xx = np.mgrid[y0:y1, x0:x1]
        rr = np.hypot(xx - xc, yy - yc)
        ann = (rr >= radius) & (rr < rout) & valid_bg[y0:y1, x0:x1]
        if not ann.any():
            continue
        f = float(np.median(bg[y0:y1, x0:x1][ann]))
        win = floor[y0:y1, x0:x1]
        circ = rr < radius
        win[circ] = np.maximum(win[circ], f)
        n_star += 1
    hole = valid_bg & np.isfinite(out) & (out != 0) & (bg < floor)
    removed = (floor - bg)[hole]
    out[hole] = out[hole] - removed.astype(out.dtype)
    return out, n_star, int(hole.sum()), removed


def _apply_handoff_resbg_clip(data, background_map, handoff_xy, resbg_path):
    """Apply `_clip_resbg_hole_at_handoff` when the frame has hand-off positions
    and a subtracted resbg map; otherwise return ``data`` unchanged.

    Returns
    -------
    data : `~numpy.ndarray`
    message : str or None
        Log line, None when the clip did not run.
    """
    if handoff_xy is None or not resbg_path or background_map is None:
        return data, None
    out, n_star, n_pix, removed = _clip_resbg_hole_at_handoff(
        data, background_map, handoff_xy)
    med = float(np.median(removed)) if removed.size else 0.0
    return out, (f"[manual] hand-off resbg clip: {n_star} star(s), {n_pix} "
                 f"pixel(s) lowered, median {med:.3g} MJy/sr")


_PHOTUTILS_DEFAULT_MAXITERS = 100


def _grouped_fit_maxiters(grouper, init_params, options):
    """LevMar function-evaluation budget (photutils ``fitter_maxiters``).

    astropy's LevMarLSQFitter passes ``maxiter`` to scipy ``leastsq`` as
    ``maxfev``, a budget of FUNCTION EVALUATIONS.  The gridded PSF has no
    analytic derivative, so each LM step on an n-source group spends 3n+1
    evaluations on the finite-difference Jacobian: the photutils default of
    100 gives an isolated source 25 steps but a 7-source group 4.  On the o105
    30" cutout (m7 from the ungrouped m6 state) 32% of grouped F480M rows and
    11% of grouped F212N rows ran out of that budget (photutils flags bit 8);
    91-96% of those lost their covariance (flux_err NaN, flags bit 16), and the
    m7 vetting's S/N terms then dropped them.  This keeps the isolated-source
    step count for the largest group in the pass: ``steps * (3 n_max + 1)``
    with ``steps = manual_group_fit_lm_steps`` (25; 0 = flat 100).  A fit
    that converges stops early, so the larger budget costs time only where the
    default budget truncated the fit.
    """
    steps = int(mopt(options, 'manual_group_fit_lm_steps'))
    if grouper is None or steps <= 0 or init_params is None or len(init_params) == 0:
        return _PHOTUTILS_DEFAULT_MAXITERS
    cols = init_params.colnames
    xc = 'x_init' if 'x_init' in cols else ('x' if 'x' in cols else None)
    yc = 'y_init' if 'y_init' in cols else ('y' if 'y' in cols else None)
    if xc is None or yc is None:
        return _PHOTUTILS_DEFAULT_MAXITERS
    gid = np.asarray(grouper(np.asarray(init_params[xc], dtype=float),
                             np.asarray(init_params[yc], dtype=float)))
    n_max = int(np.unique(gid, return_counts=True)[1].max()) if gid.size else 1
    return max(_PHOTUTILS_DEFAULT_MAXITERS, steps * (3 * n_max + 1))


def _record_group_fit_meta(result, grouper, maxiters=_PHOTUTILS_DEFAULT_MAXITERS):
    """Record in ``result.meta`` whether the fit was grouped.

    Grouped and ungrouped fits write the SAME product names (the ``_group``
    token belongs to the legacy ``--group`` flag only), so the header is where
    a reader tells them apart: GRPFIT (bool), GRPSEP (grouping radius, px),
    GRPMAX (group-size cap, 0 = none) and FITMAXFE (LevMar function-evaluation
    budget).  The per-row ``group_size`` column carries the realised group
    sizes.
    """
    result.meta['GRPFIT'] = (grouper is not None,
                             'manual daophot fit used source grouping')
    result.meta['FITMAXFE'] = (int(maxiters), 'LevMar maxfev (fitter_maxiters)')
    if grouper is not None:
        result.meta['GRPSEP'] = (float(grouper.min_separation),
                                 'grouping radius (px)')
        result.meta['GRPMAX'] = (int(getattr(grouper, 'max_size', 0) or 0),
                                 'group-size cap (0 = none)')
    return result


def _seed_nearest_fit(xfit, yfit, xinit, yinit, owner):
    """For each post-fit dedup survivor, the cluster member whose seed lies
    nearest the survivor's fitted position (#1239).

    A seed a few px from a bright star (an Airy-ring or wing detection) can
    converge onto the star in the free fit.  The dedup then keeps one of the
    two rows by flux or qfit, and it can keep the neighbour's row, which still
    carries the neighbour's ``x_init/y_init``.  The overshoot refit pins a
    flagged row at that seed, so the star's flux is re-measured 2-4 px off the
    star and the star loses its row in that frame.  Handing the survivor the
    seed nearest its fit keeps the refit on the star.

    Parameters
    ----------
    xfit, yfit, xinit, yinit : array, shape (N,)
        Fitted and seed positions of every row before the dedup.
    owner : array of int, shape (N,)
        From ``_dedup_close_sources(..., return_owner=True)``: the survivor
        that absorbed each row (its own index when kept).

    Returns
    -------
    src : ndarray of int, shape (N,)
        For a survivor ``r``, the row whose seed to use: ``r`` itself or one
        of the rows it absorbed.  A non-finite seed never wins, and a tie goes
        to ``r``.  Entries for dropped rows are their own index.
    """
    owner = np.asarray(owner, dtype=np.int64)
    n = owner.size
    idx = np.arange(n)
    xfit = np.asarray(xfit, dtype=float)
    yfit = np.asarray(yfit, dtype=float)
    d = np.hypot(np.asarray(xinit, dtype=float) - xfit[owner],
                 np.asarray(yinit, dtype=float) - yfit[owner])
    d = np.where(np.isfinite(d), d, np.inf)
    # Sort by survivor, then distance, then the survivor's own row first.
    order = np.lexsort((owner != idx, d, owner))
    grp = owner[order]
    first = np.ones(n, dtype=bool)
    first[1:] = grp[1:] != grp[:-1]
    src = idx.copy()
    best = order[first]
    ok = np.isfinite(d[best])
    src[grp[first][ok]] = best[ok]
    return src


def _daophot_refit_nbrsub():
    """On/off switch (env ``DAOPHOT_REFIT_NBRSUB``, default on) of the
    neighbour-subtracted overshoot refit in ``_manual_phot_pass``.  ``0``
    restores the single-source solve on the raw frame.  Parsed like the
    hand-off switches: a malformed value raises ``ValueError`` naming the
    variable.

    Validation scope: unit tests and the gc-treasury o105 30" cutout A/B on
    #1246 (m7 only, F212N and F480M); not yet validated on a full tile.
    """
    return _handoff_env_flag('DAOPHOT_REFIT_NBRSUB', True)


def _dedup_nonpositive_refit():
    """On/off switch (env ``DAOPHOT_DEDUP_NONPOSITIVE``, default off) of the
    non-positive-flux handling in the post-fit dedup of ``_manual_phot_pass``.

    On, a fit with ``flux <= 0`` never wins a dedup cluster against a
    positive-flux fit (``_dedup_close_sources(nonpositive_loses=True)``), the
    survivor that absorbed one is re-fit by the overshoot refit pinned at the
    flux-weighted position of its cluster (``_dedup_net_positions``; its seed
    when that position is undefined), and an absorbed non-positive row whose
    own seed is a separate source stays as its own row and is re-fit at that
    seed (``_dedup_nonpositive_cluster_rows``).  The rescued row takes the
    refit's ``qfit`` and ``cfit``: the free fit's are those of a negative
    flux.  The
    refit exists only with ``overshoot_action='refit'``; with another action
    only the winner rule applies.  The m7 pass passes 0.75 FWHM as
    ``dedup_recovery_min_sep_pix`` of ``_manual_phot_pass``: two seeds closer
    than that are one source to the fit, so such an absorbed row is not
    rescued and a cancelling survivor beside a stronger row is dropped
    (``_dedup_nonpositive_duplicate_survivors``).  Parsed like the hand-off
    switches: a malformed value raises ``ValueError`` naming the variable.

    Validation scope: unit tests and one-frame replays of the gc-treasury
    10678 o130 F212N m7 fit (see the pull request); not yet validated on a
    full tile.
    """
    return _handoff_env_flag('DAOPHOT_DEDUP_NONPOSITIVE', False)


def _dedup_nonpositive_cluster_rows(xfit, yfit, flux, xinit, yinit, keep, owner,
                                    min_sep_pix=1.0, rescue_min_sep_pix=None):
    """Rows of the post-fit dedup that a non-positive-flux fit touched.

    A seed a few px from a bright star can converge onto the star in the
    grouped fit and take a negative flux: the two rows split a light total that
    the data constrain, not the split, so the positive row carries the
    negative row's magnitude as extra flux (gc-treasury o130 F212N nrca2: a
    4.4e4 star read 5.5e4 beside a -1.0e4 row 0.2 px away).  With the
    non-positive row dropped from the cluster the survivor still has the
    inflated flux, and the neighbour seed, a source in its own right, has no
    row in the frame.

    Parameters
    ----------
    xfit, yfit, flux : array, shape (N,)
        Fitted position and flux of every row before the dedup.
    xinit, yinit : array, shape (N,)
        Seed of every row, after the survivors took the seed nearest their
        fit (``_seed_nearest_fit``).
    keep, owner : array, shape (N,)
        From ``_dedup_close_sources(..., return_owner=True)``; ``keep`` is
        the rows that stay in the table.
    min_sep_pix : float, optional
        The dedup separation.
    rescue_min_sep_pix : float, optional
        Separation from the survivor's seed that a rescued row's seed needs
        (default ``min_sep_pix``; never below it).  Two seeds closer than
        about a FWHM are not two sources to the fit: on a bright star the
        grouped fit splits the one flux into a positive and a negative row,
        and a rescue turns that split into two rows whose refits each take
        the star's light (gc-treasury 10678 o045 F212N nrcb4 exposure 2:
        seeds 1.27 px apart on a 4e4 star, rows of 3.5e4 + 1.7e4 where the
        single fit gave 3.8e4).  The caller passes a fraction of the FWHM.

    Returns
    -------
    refit : ndarray of bool, shape (N,)
        Survivors with a positive flux that absorbed a non-positive-flux row,
        and the rescued rows.  The overshoot refit solves these at their seed.
    rescue : ndarray of bool, shape (N,)
        Absorbed non-positive rows to keep as their own row: the seed is at
        least ``rescue_min_sep_pix`` from the survivor's seed and at least
        ``min_sep_pix`` from every kept row (fit position or seed) and from
        the seed of each rescued row before it, so the seed is not a
        duplicate.
    """
    from scipy.spatial import cKDTree
    rescue_sep = (min_sep_pix if rescue_min_sep_pix is None
                  else max(float(rescue_min_sep_pix), min_sep_pix))
    keep = np.asarray(keep, dtype=bool)
    owner = np.asarray(owner, dtype=np.int64)
    flux = np.asarray(flux, dtype=float)
    xfit = np.asarray(xfit, dtype=float)
    yfit = np.asarray(yfit, dtype=float)
    xinit = np.asarray(xinit, dtype=float)
    yinit = np.asarray(yinit, dtype=float)
    refit = np.zeros(keep.size, dtype=bool)
    rescue = np.zeros(keep.size, dtype=bool)
    with np.errstate(invalid='ignore'):
        gone = ~keep & np.isfinite(flux) & (flux <= 0) & (flux[owner] > 0)
    if not np.any(gone):
        return refit, rescue
    refit[owner[gone]] = True
    b = np.flatnonzero(gone)
    d_surv = np.hypot(xinit[b] - xinit[owner[b]], yinit[b] - yinit[owner[b]])
    ok = np.isfinite(d_surv) & (d_surv >= rescue_sep)
    pos = np.vstack([np.column_stack([xfit[keep], yfit[keep]]),
                     np.column_stack([xinit[keep], yinit[keep]])])
    pos = pos[np.all(np.isfinite(pos), axis=1)]
    if pos.size and np.any(ok):
        dist, _ = cKDTree(pos).query(
            np.column_stack([xinit[b[ok]], yinit[b[ok]]]), k=1)
        ok[np.flatnonzero(ok)[dist < min_sep_pix]] = False
    # two absorbed rows seeded on the same source give one row, not two
    taken = []
    for i in b[ok]:
        if all(np.hypot(xinit[i] - xinit[j], yinit[i] - yinit[j]) >= min_sep_pix
               for j in taken):
            taken.append(i)
    if taken:
        rescue[np.asarray(taken, dtype=np.int64)] = True
    refit |= rescue
    return refit, rescue


def _dedup_nonpositive_duplicate_survivors(xfit, yfit, flux, xinit, yinit,
                                           keep, owner, sep_pix):
    """Survivors of the non-positive dedup that lie on a stronger row.

    A survivor whose absorbed partner has the opposite sign has a net flux of
    about zero: the pair is a dipole that the data do not place
    (:func:`_dedup_net_positions`).  Refit at its seed, the row takes light
    from a kept row within about a FWHM and splits one star into two rows
    (gc-treasury 10678 o045 F212N nrcb4 exposure 2: a +1.07e5 and a -1.06e5
    fit 0.2 px apart, 1.27 px from a 3.8e4 star, give a refit row of 1.7e4
    and cut the star to 3.5e4).  Without the non-positive dedup the dipole is
    dropped and the star keeps its row; such a survivor is a duplicate of the
    stronger row.

    Only the fitted position of the stronger row counts: the seed of a row
    that the grouped fit moved does not mark where its light lies.  In
    gc-treasury 10678 o045 F212N nrcb1 exposure 4 the seed of a 3.2e4 row lay
    1.3 px from the seed of a survivor with a net flux of 1.4e4 (a 2.6e4 fit
    that had absorbed a -1.2e4 row), but the grouped fit had put that row 4 px
    from the survivor's seed.  Counting the seed made the survivor a duplicate
    and the star was left without a row in the frame.

    Parameters
    ----------
    xfit, yfit, flux : array, shape (N,)
        Fitted position and flux of every row before the dedup.
    xinit, yinit : array, shape (N,)
        Seed position of every row.
    keep, owner : array, shape (N,)
        From ``_dedup_close_sources(..., return_owner=True)``.
    sep_pix : float
        Separation (px) from the survivor's seed to the fit of a stronger
        kept row inside which the survivor is a duplicate.

    Returns
    -------
    duplicate : ndarray of bool, shape (N,)
        The survivors to drop.  The strength of a survivor is its net flux
        (its own flux plus the non-positive fluxes it absorbed), that of any
        other kept row its fitted flux.  Survivors are judged in order of
        decreasing strength and a dropped survivor does not count as a
        stronger row.
    """
    from scipy.spatial import cKDTree
    keep = np.asarray(keep, dtype=bool)
    owner = np.asarray(owner, dtype=np.int64)
    flux = np.asarray(flux, dtype=float)
    xfit = np.asarray(xfit, dtype=float)
    yfit = np.asarray(yfit, dtype=float)
    xinit = np.asarray(xinit, dtype=float)
    yinit = np.asarray(yinit, dtype=float)
    duplicate = np.zeros(keep.size, dtype=bool)
    with np.errstate(invalid='ignore'):
        gone = ~keep & np.isfinite(flux) & (flux <= 0) & (flux[owner] > 0)
    if not np.any(gone):
        return duplicate
    strength = np.where(np.isfinite(flux), flux, -np.inf)
    np.add.at(strength, owner[gone], flux[gone])
    survivors = np.unique(owner[gone])
    cand = np.flatnonzero(keep & (strength > 0))
    pts = np.column_stack([xfit[cand], yfit[cand]])
    finite = np.all(np.isfinite(pts), axis=1)
    if not np.any(finite):
        return duplicate
    tree = cKDTree(pts[finite])
    who = cand[finite]
    for s in survivors[np.argsort(-strength[survivors])]:
        if not (np.isfinite(xinit[s]) and np.isfinite(yinit[s])):
            continue
        near = np.unique(who[tree.query_ball_point([xinit[s], yinit[s]],
                                                   sep_pix)])
        near = near[(near != s) & ~duplicate[near]]
        if np.any(strength[near] >= strength[s]):
            duplicate[s] = True
    return duplicate


def _dedup_net_positions(xfit, yfit, flux, keep, owner, survivors,
                         max_shift_pix=1.0, min_net_frac=0.5):
    """Flux-weighted position of a survivor with the non-positive rows it
    absorbed.

    The grouped fit of a star and a partner that converged onto it models one
    star as ``f1 PSF(p1) + f2 PSF(p2)`` with ``f2 < 0``.  To first order in
    ``p2 - p1`` this equals a single source of flux ``f1 + f2`` at the
    flux-weighted centroid ``(f1 p1 + f2 p2) / (f1 + f2)``: the data fix that
    flux and position and do not fix the split between the two rows.  The
    survivor's own fitted position differs from the centroid by
    ``|f2| / (f1 + f2)`` times the separation, toward the partner (0.04 px for
    the o130 F212N nrca2 exposure-4 pair).  A seed is a catalog position;
    pinning the survivor at it leaves a dipole in the residual (in the o130
    F212N mosaic the model centroids of two stars recovered that way lie 0.12
    and 0.40 px from the data's, with dipoles of 11 and 22 % of the data
    peak).

    Parameters
    ----------
    xfit, yfit, flux : array, shape (N,)
        Fitted position and flux of every row before the dedup.
    keep, owner : array, shape (N,)
        From ``_dedup_close_sources(..., return_owner=True)``.
    survivors : array of bool, shape (N,)
        The survivors to place (the non-rescued rows of
        ``_dedup_nonpositive_cluster_rows``' ``refit``).
    max_shift_pix : float, optional
        A net position farther than this from the survivor's own fit is not
        used (the first-order argument holds for a partner within the dedup
        separation).
    min_net_frac : float, optional
        A net flux at or below this fraction of the survivor's flux is not
        used: the centroid of a near-zero total is not defined by the data.

    Returns
    -------
    xnet, ynet : ndarray, shape (N,)
        The net position of each survivor with at least one absorbed
        non-positive row, NaN elsewhere and where a limit above is not met.
    """
    keep = np.asarray(keep, dtype=bool)
    owner = np.asarray(owner, dtype=np.int64)
    flux = np.asarray(flux, dtype=float)
    xfit = np.asarray(xfit, dtype=float)
    yfit = np.asarray(yfit, dtype=float)
    survivors = np.asarray(survivors, dtype=bool)
    n = keep.size
    xnet = np.full(n, np.nan)
    ynet = np.full(n, np.nan)
    with np.errstate(invalid='ignore'):
        gone = (~keep & np.isfinite(flux) & (flux <= 0) & (flux[owner] > 0)
                & np.isfinite(xfit) & np.isfinite(yfit))
    b = np.flatnonzero(gone & survivors[owner])
    if not b.size:
        return xnet, ynet
    s = owner[b]
    uniq = np.unique(s)
    ok = np.isfinite(xfit[uniq]) & np.isfinite(yfit[uniq])
    uniq = uniq[ok]
    total = flux.copy()
    wx = flux * xfit
    wy = flux * yfit
    sel = np.isin(s, uniq)
    np.add.at(total, s[sel], flux[b[sel]])
    np.add.at(wx, s[sel], flux[b[sel]] * xfit[b[sel]])
    np.add.at(wy, s[sel], flux[b[sel]] * yfit[b[sel]])
    good = total[uniq] > min_net_frac * flux[uniq]
    uniq = uniq[good]
    px = wx[uniq] / total[uniq]
    py = wy[uniq] / total[uniq]
    near = np.hypot(px - xfit[uniq], py - yfit[uniq]) <= max_shift_pix
    xnet[uniq[near]] = px[near]
    ynet[uniq[near]] = py[near]
    return xnet, ynet


# The model images here render each row on a 21x21 stamp and the overshoot
# refit solves a 5x5 box, so a row within 10 + 2 px can put light in the box.
_REFIT_TIER_RADIUS_PIX = 12.0


def _overshoot_refit_tiers(data, x, y, radius=_REFIT_TIER_RADIUS_PIX):
    """Order in which the neighbour-subtracted overshoot refit solves rows.

    A row with a brighter overshooting row within ``radius`` px is solved
    after it, on the frame with that row's refit model removed.  Brightness is
    the data peak in the 3x3 box at the seed, because the fitted fluxes of
    these rows are the ones being replaced.  Ties go to the lower index.

    Parameters
    ----------
    data : 2D array
        The frame the rows were fit on.
    x, y : array, shape (N,)
        Seed positions of the overshooting rows.
    radius : float, optional
        Separation (px) within which a brighter row is solved first.

    Returns
    -------
    tier : ndarray of int, shape (N,)
        0 for a row with no brighter overshooting row within ``radius`` (and
        for a non-finite seed); otherwise one more than the largest tier among
        those rows.
    """
    from scipy.spatial import cKDTree
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = x.size
    tier = np.zeros(n, dtype=np.int64)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 2:
        return tier
    ny, nx = data.shape
    pk = np.full(n, -np.inf)
    for i in np.flatnonzero(ok):
        ix, iy = int(round(x[i])), int(round(y[i]))
        box = data[max(iy - 1, 0):min(iy + 2, ny), max(ix - 1, 0):min(ix + 2, nx)]
        if box.size and np.any(np.isfinite(box)):
            pk[i] = float(np.nanmax(box))
    order = np.lexsort((np.arange(n), -pk))
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    iok = np.flatnonzero(ok)
    tree = cKDTree(np.c_[x[iok], y[iok]])
    for i in order:
        if not ok[i]:
            continue
        nb = iok[tree.query_ball_point((x[i], y[i]), radius)]
        nb = nb[rank[nb] < rank[i]]
        if nb.size:
            tier[i] = tier[nb].max() + 1
    return tier


def _subset_model_image(phot, keep, shape):
    """Model image (no local background) of the rows ``keep`` of
    ``phot.results`` alone.  ``phot.results`` is restored before returning.
    Rows with a non-finite or masked flux or position are left out.
    """
    full = phot.results
    keep = np.asarray(keep, dtype=bool).copy()
    for col in ('flux_fit', 'x_fit', 'y_fit'):
        keep &= np.isfinite(np.ma.filled(
            np.ma.asarray(full[col], dtype=float), np.nan))
    if not keep.any():
        return np.zeros(shape, dtype=float)
    try:
        phot.results = full[keep]
        phot.__dict__.pop('_model_image_params', None)
        return _make_model_image(phot, shape, psf_shape=(21, 21),
                                 include_local_bkg=False)
    finally:
        phot.results = full
        phot.__dict__.pop('_model_image_params', None)


def _miri_satstar_excl_xy(satstar_table):
    """Positions for the MIRI satstar-coincidence drop in ``_manual_phot_pass``.

    Returns the ``(N, 2)`` array of ``x_fit``/``y_fit`` values the drop has
    always been given, or None when there is none.  Those are the fit STAMP
    coordinates (about 40, 40), not detector pixels, so the drop only ever
    acted near that stamp position and was effectively dead.  Since #949 a
    satstar table holds detector pixels in ``x_fit``/``y_fit`` and keeps the
    stamp values in ``x_fit_cutout``/``y_fit_cutout``; this reads the stamp
    values from either vintage so the MIRI per-frame daophot output does not
    change with #949.  Activating the drop on detector positions (read
    ``xcentroid``/``ycentroid``) removes daophot rows from every MIRI frame
    and goes in its own PR.
    """
    if satstar_table is None or not len(satstar_table):
        return None
    names = satstar_table.colnames
    for xcol, ycol in (('x_fit_cutout', 'y_fit_cutout'), ('x_fit', 'y_fit')):
        if xcol in names and ycol in names:
            break
    else:
        return None
    sxv = np.asarray(satstar_table[xcol], dtype=float)
    syv = np.asarray(satstar_table[ycol], dtype=float)
    ok = np.isfinite(sxv) & np.isfinite(syv)
    if not ok.any():
        return None
    return np.column_stack([sxv[ok], syv[ok]])


def _manual_phot_pass(*, data, mask, err, bad, dao_psf_model, init_params,
                      aperture_radius_pix, localbkg_inner, localbkg_outer,
                      grouper, options, dq, satstar_model_subtracted,
                      label, xy_bounds_pix=None,
                      overshoot_ratio=MANUAL_DEFAULTS['manual_overshoot_ratio'],
                      overshoot_action=MANUAL_DEFAULTS['manual_overshoot_action'],
                      overshoot_cap_target=1.0,
                      overshoot_drop_ratio=MANUAL_DEFAULTS['manual_overshoot_drop_ratio'],
                      miri_dpk_guard=False,
                      satstar_excl_xy=None, satstar_excl_pix=0.0,
                      near_sat_dist_pix=1.0,
                      miri_prominence_snr=0.0, prominence_bg_box=0,
                      prominence_data_i2d=None, prominence_ww_i2d=None,
                      frame_ww=None, protect_xy=None, protect_radius_pix=0.0,
                      handoff_xy=None, handoff_radius_pix=0.0,
                      companion_seed_xy=None, companion_seed_radius_pix=0.0,
                      companion_restored_mask=None,
                      dedup_recovery_min_sep_pix=None, near_sat_continuous=False):
    """One single-pass ``PSFPhotometry`` fit seeded by ``init_params``, followed
    by the standard post-fit cleanup chain (mirrors the legacy BASIC block):

      dedup (1.0 px, qfit tiebreak; the survivor takes the cluster seed
      nearest its fit) -> near-saturation filter -> satstar-wing rejection ->
      model/data-peak overshoot QC -> render model image.

    ``handoff_xy``/``handoff_radius_pix`` exempt fits at the satstar channel's
    implied-peak-gate rejects from the near-saturation filter ONLY (see
    ``_gate_reject_handoff_xy``); ``None`` leaves the chain unchanged.
    ``companion_seed_xy``/``companion_seed_radius_pix``/
    ``companion_restored_mask`` likewise exempt seeded companions next to a
    handed-off star's restored footprint (``_seeded_companion_mask``, env
    ``SATPROX_SEEDED_COMPANION``); ``None`` leaves the chain unchanged.
    ``near_sat_continuous`` (env ``NEARSAT_CONTINUOUS_DIST``,
    ``_near_sat_continuous_enabled``) makes the near-saturation filter measure
    the distance from the unrounded fitted position; ``False`` leaves the chain
    unchanged.

    ``dedup_recovery_min_sep_pix`` (px) acts only with the non-positive dedup
    (``DAOPHOT_DEDUP_NONPOSITIVE``, see ``_dedup_nonpositive_refit``) and
    ``overshoot_action='refit'``.  An absorbed non-positive row is rescued
    only when its seed is at least this far from the survivor's seed, and a
    survivor whose net flux is not above that of a kept row fitted within
    this distance of the survivor's seed is dropped
    (``_dedup_nonpositive_duplicate_survivors``; the seed of the stronger row
    does not count, and a ``keep_in_fit`` survivor stays).  ``None`` leaves
    the rescue separation at the 1.0 px of the dedup.

    ``init_params`` rows with ``keep_in_fit`` True (cross-epoch seeds, see
    ``_build_manual_seed``) stay in the fit through the post-fit dedup, the
    final overshoot drop and the non-positive-flux cut, so their neighbours
    are fitted jointly with them; each of those rules is still evaluated on
    them.  The near-saturation, satstar-wing and MIRI filters apply to them
    unchanged.  At the end, the keep_in_fit rows that a rule would have
    removed, or that ``keep_in_fit_listed`` marks as not listed by the seed
    dedup, are removed from the catalog and from the returned model, so the
    catalog follows the production rules with the jointly fitted values.  The
    result keeps a ``keep_in_fit`` column; ``result.meta`` records KIFFIT
    (keep_in_fit rows fitted) and KIFLIST (listed).  Without keep_in_fit rows
    the chain is unchanged.

    Returns ``(result_table, modsky, phot_obj)``.  Does no file I/O.
    """
    extra = {}
    if xy_bounds_pix is not None:
        extra['xy_bounds'] = (xy_bounds_pix, xy_bounds_pix)

    # Empty seed (0 sources): a source-poor frame -- common at long MIRI
    # wavelengths (w51 F2100W at 21um is mostly extended emission, so a single
    # dither's residual detection can be empty).  photutils PSFPhotometry can't
    # be called with zero init_params (its LocalBackground builds a
    # CircularAnnulus from an empty positions array and raises), so short-circuit
    # to an empty per-frame catalog + zero model.  Without this one empty frame
    # aborts the whole filter (run_manual_pipeline treats any frame error as
    # fatal).  Carry init_params' columns plus the standard PSFPhotometry output
    # schema so save_photutils_results writes a valid (0-row) catalog.
    n_seed = 0 if init_params is None else len(init_params)
    if n_seed == 0:
        print(f"[{label}] empty seed (0 sources): skipping PSF fit, emitting "
              f"empty per-frame catalog", flush=True)
        res = Table(init_params, copy=True) if init_params is not None else Table()
        for _c, _dt in (('id', 'i8'), ('group_id', 'i8'), ('group_size', 'i8'),
                        ('local_bkg', 'f8'), ('x_init', 'f8'), ('y_init', 'f8'),
                        ('flux_init', 'f8'), ('x_fit', 'f8'), ('y_fit', 'f8'),
                        ('flux_fit', 'f8'), ('x_err', 'f8'), ('y_err', 'f8'),
                        ('flux_err', 'f8'), ('npixfit', 'i8'), ('qfit', 'f8'),
                        ('cfit', 'f8'), ('flags', 'i8'), ('iter_detected', 'i8')):
            if _c not in res.colnames:
                res[_c] = np.zeros(0, dtype=_dt)
        if mopt(options, 'manual_ext_group_qfit') and 'qfit_group' not in res.colnames:
            res['qfit_group'] = np.zeros(0, dtype='f8')
        modsky = np.zeros_like(data, dtype=float)
        return res, modsky, None

    # Grouped fitting is the default (manual_group_fit_enabled): close sources
    # are fit jointly, so a pair member no longer absorbs its neighbour's wing.
    use_grouper = grouper if manual_group_fit_enabled(options) else None
    fit_maxiters = _grouped_fit_maxiters(use_grouper, init_params, options)
    phot = _make_psfphotometry(
        finder=None,
        localbkg_estimator=LocalBackground(localbkg_inner, localbkg_outer),
        grouper=use_grouper,
        psf_model=dao_psf_model,
        fitter=LevMarLSQFitter(),
        fitter_maxiters=fit_maxiters,
        fit_shape=(5, 5),
        aperture_radius=aperture_radius_pix,
        progress_bar=False,
        **extra,
    )
    result = phot(data, mask=mask, init_params=init_params,
                  error=np.where(bad, 1e10, err))
    _record_group_fit_meta(result, use_grouper, fit_maxiters)
    kif = _attach_keep_in_fit(result, init_params)

    # --- post-fit dedup (1.0 px, qfit tiebreak) ---
    xfit = np.asarray(result['x_fit'], dtype=float)
    yfit = np.asarray(result['y_fit'], dtype=float)
    flux = np.asarray(result['flux_fit'], dtype=float)
    qfit = (np.asarray(result['qfit'], dtype=float)
            if 'qfit' in result.colnames else None)
    nonpos_on = _dedup_nonpositive_refit()
    keep, n_disagree, owner = _dedup_close_sources(
        xy=np.column_stack([xfit, yfit]), flux=flux,
        min_sep_pix=1.0, quality=qfit, return_owner=True,
        nonpositive_loses=nonpos_on)
    keep_fit = keep
    if kif:
        prot = np.asarray(result['keep_in_fit'], dtype=bool)
        result['keep_in_fit_listed'] &= keep
        keep_fit = keep | prot
        if np.any(prot & ~keep):
            print(f"[{label}] post-fit dedup: {int(np.sum(prot & ~keep))} "
                  f"keep_in_fit row(s) stay in the fit, not listed", flush=True)
    if int(len(keep_fit) - np.sum(keep_fit)) > 0:
        # The survivor's seed is where the overshoot refit below pins it, so
        # give it the cluster seed nearest its fit (#1239).
        res = phot.results
        if 'x_init' in res.colnames and 'y_init' in res.colnames:
            src = _seed_nearest_fit(xfit, yfit, res['x_init'], res['y_init'],
                                    owner)
            moved = np.where(keep & (src != np.arange(len(src))))[0]
            if moved.size:
                for col in ('x_init', 'y_init', 'flux_init'):
                    if col in res.colnames:
                        res[col][moved] = np.asarray(res[col])[src[moved]]
                print(f"[{label}] post-fit dedup seed hand-over: "
                      f"{moved.size} survivor(s) took an absorbed row's seed "
                      f"(nearer their fit)", flush=True)
            if nonpos_on and overshoot_action == 'refit':
                # keep_fit, not keep: a keep_in_fit row stays a row of the
                # fit and is not an absorbed row to rescue
                refit_np, rescue_np = _dedup_nonpositive_cluster_rows(
                    xfit, yfit, flux, res['x_init'], res['y_init'], keep_fit,
                    owner, min_sep_pix=1.0,
                    rescue_min_sep_pix=dedup_recovery_min_sep_pix)
                if dedup_recovery_min_sep_pix is not None:
                    dup_np = _dedup_nonpositive_duplicate_survivors(
                        xfit, yfit, flux, res['x_init'], res['y_init'],
                        keep_fit, owner, dedup_recovery_min_sep_pix)
                    if kif:
                        # a keep_in_fit row stays in the fit
                        dup_np = dup_np & ~prot
                    if np.any(dup_np):
                        keep_fit = keep_fit & ~dup_np
                        refit_np = refit_np & ~dup_np
                        rescue_np = rescue_np & ~dup_np
                        print(f"[{label}] post-fit dedup: {int(np.sum(dup_np))} "
                              f"survivor(s) of a cancelling non-positive-flux "
                              f"pair within {dedup_recovery_min_sep_pix:.2f} px "
                              f"of a stronger row dropped", flush=True)
                if np.any(refit_np):
                    # A survivor is refit pinned at the flux-weighted position
                    # of its cluster (_dedup_net_positions), the position the
                    # data constrain; its seed would leave a dipole in the
                    # residual.  Taken before the rescued rows are reset
                    # below: xfit, yfit and flux are views of the table
                    # columns, and the partner's free fit is what places the
                    # net position.
                    xnet, ynet = _dedup_net_positions(
                        xfit, yfit, flux, keep_fit, owner,
                        refit_np & ~rescue_np)
                    placed = np.isfinite(xnet) & np.isfinite(ynet)
                    if np.any(placed):
                        res['x_init'][placed] = xnet[placed]
                        res['y_init'][placed] = ynet[placed]
                    # A rescued row is its own source again: back at its seed
                    # with no flux, so the model images ignore it until the
                    # overshoot refit below solves it.  Flag bit 4 (flux <= 0)
                    # described the free fit that the refit replaces.
                    res['x_fit'][rescue_np] = np.asarray(res['x_init'])[rescue_np]
                    res['y_fit'][rescue_np] = np.asarray(res['y_init'])[rescue_np]
                    res['flux_fit'][rescue_np] = 0.0
                    if 'flags' in res.colnames:
                        res['flags'][rescue_np] = (
                            np.asarray(res['flags'])[rescue_np] & ~4)
                    res['dedup_refit'] = (refit_np.astype(np.int8)
                                          + rescue_np.astype(np.int8))
                    keep_fit = keep_fit | rescue_np
                    print(f"[{label}] post-fit dedup: {int(np.sum(refit_np & ~rescue_np))} "
                          f"survivor(s) absorbed a non-positive-flux fit "
                          f"({int(np.sum(placed))} pinned at the net position "
                          f"of the cluster) and "
                          f"{int(np.sum(rescue_np))} such row(s) with their own "
                          f"seed stay as rows; all go to the refit",
                          flush=True)
        phot.results = phot.results[keep_fit]
        # phot.init_params keeps each survivor's ORIGINAL seed, so after a
        # hand-over it no longer matches phot.results' x_init/y_init.  Nothing
        # downstream reads phot.init_params' positions; the refit reads
        # phot.results.
        if (phot.init_params is not None
                and len(phot.init_params) == len(keep_fit)):
            phot.init_params = phot.init_params[keep_fit]
        phot.__dict__.pop('_model_image_params', None)
        print(f"[{label}] post-fit dedup: {len(keep_fit)} -> {int(np.sum(keep_fit))} "
              f"({n_disagree} flux-disagree clusters)", flush=True)

    # --- near-saturation + satstar-wing rejection ---
    _filter_near_saturation(phot, dq, max_sat_dist_pix=near_sat_dist_pix,
                            label=label, protect_xy=protect_xy,
                            protect_radius_pix=protect_radius_pix,
                            handoff_xy=handoff_xy,
                            handoff_radius_pix=handoff_radius_pix,
                            companion_seed_xy=companion_seed_xy,
                            companion_seed_radius_pix=companion_seed_radius_pix,
                            companion_restored_mask=companion_restored_mask,
                            continuous_dist=near_sat_continuous)
    _filter_satstar_artifacts(phot, satstar_model_subtracted, err,
                              sig_K=float(options.satstar_artifact_sigK),
                              ratio_cut=float(options.satstar_artifact_ratio),
                              label=label, protect_xy=protect_xy,
                              protect_radius_pix=protect_radius_pix)

    # --- MIRI satstar-coincidence drop ---
    # The satstar channel OWNS saturated stars (fit + subtracted before this
    # daophot pass).  A daophot fit landing within satstar_excl_pix of a satstar
    # catalog entry double-counts that star: the satstar model AND the daophot
    # model are both subtracted, gouging a deep (-1e5) over-subtraction pit at
    # the saturated core (verified: satstar 3.3e6 + daophot 3.5e5 -> -141k).
    # The saturated core itself is masked, so any daophot "source" within ~1.5
    # FWHM of a satstar is a wing / centroid-scatter spurious fit, not a real
    # companion (a real companion that close to a bright saturated star is not
    # separable anyway).  Unlike _filter_satstar_artifacts (which only drops
    # fits DIMMER than the satstar wing), this catches the BRIGHT duplicate.
    # MIRI-only; NIRCam unaffected (satstar_excl_pix stays 0).
    if (satstar_excl_xy is not None and satstar_excl_pix > 0
            and phot.results is not None and len(phot.results)):
        _r = phot.results
        _xs = np.asarray(_r['x_fit'], dtype=float)
        _ys = np.asarray(_r['y_fit'], dtype=float)
        _sx = np.asarray(satstar_excl_xy[:, 0], dtype=float)
        _sy = np.asarray(satstar_excl_xy[:, 1], dtype=float)
        _drop = np.zeros(len(_r), dtype=bool)
        _r2 = float(satstar_excl_pix) ** 2
        for _i in range(len(_r)):
            if not (np.isfinite(_xs[_i]) and np.isfinite(_ys[_i])):
                continue
            _d2 = (_sx - _xs[_i]) ** 2 + (_sy - _ys[_i]) ** 2
            if _d2.size and float(np.min(_d2)) < _r2:
                _drop[_i] = True
        _nd = int(_drop.sum())
        if _nd:
            phot.results = _r[~_drop]
            if (phot.init_params is not None
                    and len(phot.init_params) == len(_r)):
                phot.init_params = phot.init_params[~_drop]
            phot.__dict__.pop('_model_image_params', None)
            print(f"[{label}] satstar-coincidence drop: {len(_r)} -> "
                  f"{len(_r) - _nd} ({_nd} daophot fits within "
                  f"{satstar_excl_pix:.1f}px of a satstar)", flush=True)

    # --- MIRI prominence reject: kill false sources on extended emission ---
    # The detection local-S/N is peak/high-pass-noise; the high-pass removes
    # the smooth MIRI emission from the NOISE but the peak still sits on the
    # emission pedestal, so a "source" whose flux ~= the local emission still
    # scores high S/N and is detected+fit, then over-subtracted into a negative
    # residual (user 2026-06-15: most modelled stars are false, flux at star ~=
    # flux in background).  Require the fitted source's DATA peak to rise at
    # least ``miri_prominence_snr`` * local_noise ABOVE the local median
    # background (the emission) -- i.e. a real PROMINENCE, not just flux above
    # pixel noise.  In low-emission regions bg~=0 so this reduces to ordinary
    # peak/noise and real stars pass freely; it only bites on bright emission.
    # MIRI-only; NIRCam leaves miri_prominence_snr=0 (off).
    if (miri_prominence_snr > 0
            and phot.results is not None and len(phot.results)):
        # Prominence = (data peak in core) - (median in an annulus), over the
        # annulus MAD.  The annulus (4-10 px) measures the LOCAL emission +
        # its fluctuation; a real point source's core sits far above it
        # (validated: hand-selected real F770W stars median ~126, 10th pct ~40),
        # while a false source on flat emission has core ~= annulus (~1-3).  Do
        # NOT use a high-pass noise map for the denominator: the source inflates
        # its own local high-pass variance, crushing real stars' S/N too.
        _r = phot.results
        # Measure prominence on the DEEP data i2d (frame-INVARIANT) when it is
        # supplied: a per-frame measurement is noisy (a real star can dip below
        # K in one exposure -> lost; a false bump can fluctuate above K in one
        # exposure -> the merge re-unions it back).  One value per source on the
        # deep coadd both keeps every real star and removes every false one.
        # Falls back to the per-frame ``data`` if the i2d is unavailable.
        if (prominence_data_i2d is not None and frame_ww is not None
                and prominence_ww_i2d is not None):
            _img = prominence_data_i2d
            try:
                _sk = frame_ww.pixel_to_world(np.asarray(_r['x_fit'], dtype=float),
                                              np.asarray(_r['y_fit'], dtype=float))
                _mx, _my = prominence_ww_i2d.world_to_pixel(_sk)
                _xs = np.asarray(_mx, dtype=float); _ys = np.asarray(_my, dtype=float)
            except Exception:
                _img = data
                _xs = np.asarray(_r['x_fit'], dtype=float)
                _ys = np.asarray(_r['y_fit'], dtype=float)
        else:
            _img = data
            _xs = np.asarray(_r['x_fit'], dtype=float)
            _ys = np.asarray(_r['y_fit'], dtype=float)
        _ny, _nx = _img.shape
        _H = 10
        _yo, _xo = np.mgrid[-_H:_H + 1, -_H:_H + 1]
        _rr = np.hypot(_xo, _yo)
        _cm = _rr < 1.5
        _am = (_rr >= 4) & (_rr <= _H)
        _dropp = np.zeros(len(_r), dtype=bool)
        # Neighbour-robust prominence (env MIRI_DAOPHOT_PROM_ROBUST): on bright
        # structured emission a bright neighbour in the 4-10px annulus inflates
        # the annulus median+MAD and crushes a real faint star's prominence below
        # the gate (cloudc 2526 F770W: pt10-15,19 prominence 1.7-4.8 < 5 though
        # they are obvious point sources).  The robust estimate reads the annulus
        # 25th-pct emission FLOOR + the lower-half spread, immune to neighbour
        # spikes -- mirrors the satstar _seed_prominence(robust=True) fix.
        _prom_robust = bool(int(os.environ.get('MIRI_DAOPHOT_PROM_ROBUST', 0)))
        for _i in range(len(_r)):
            if not (np.isfinite(_xs[_i]) and np.isfinite(_ys[_i])):
                continue
            _ix = int(round(_xs[_i])); _iy = int(round(_ys[_i]))
            if not (_H <= _ix < _nx - _H and _H <= _iy < _ny - _H):
                continue
            _st = _img[_iy - _H:_iy + _H + 1, _ix - _H:_ix + _H + 1]
            _core = np.nanmax(_st[_cm])
            _ann = _st[_am]
            _annf = _ann[np.isfinite(_ann)]
            if _annf.size < 10 or not np.isfinite(_core):
                continue
            if _prom_robust:
                _bg = np.percentile(_annf, 25)
                _lower = _annf[_annf <= np.median(_annf)]
                _spread = (1.4826 * np.median(np.abs(_lower - np.median(_lower)))
                           if _lower.size > 5 else np.std(_annf))
            else:
                _bg = np.median(_annf)
                _spread = 1.4826 * np.median(np.abs(_annf - _bg))
            if not (np.isfinite(_bg) and _spread > 0):
                continue
            if (_core - _bg) / _spread < miri_prominence_snr:
                _dropp[_i] = True
        _ndp = int(_dropp.sum())
        if _ndp:
            phot.results = _r[~_dropp]
            if (phot.init_params is not None
                    and len(phot.init_params) == len(_r)):
                phot.init_params = phot.init_params[~_dropp]
            phot.__dict__.pop('_model_image_params', None)
            print(f"[{label}] prominence reject: {len(_r)} -> {len(_r) - _ndp} "
                  f"({_ndp} fits with core < {miri_prominence_snr:g}*annulus-MAD "
                  f"above local bg; false emission sources)", flush=True)

    # --- render model, then physical overshoot QC ---
    modsky = _make_model_image(phot, data.shape, psf_shape=(21, 21),
                               include_local_bkg=False)
    over = _filter_or_flag_model_overshoot(
        phot, modsky, data, ratio=overshoot_ratio,
        action=('flag' if overshoot_action == 'refit' else overshoot_action),
        label=label, flag_nonpositive_data=miri_dpk_guard)
    if 'dedup_refit' in phot.results.colnames:
        over = over | (np.asarray(phot.results['dedup_refit']) > 0)

    if overshoot_action == 'refit' and np.any(over):
        # Re-fit the overshooting sources as forced photometry at their SEED
        # position (flux free, position PINNED to the trusted seed) -- the
        # cap-free fix for the free-position inflation.  Crucially we pin at the
        # SEED position (x_init/y_init), NOT the drifted x_fit: the whole failure
        # mode is the centroid walking off the star, so refitting at the drifted
        # position would give a wrong (off-source) flux.  Replace rows in-place
        # and snap x_fit/y_fit back to the seed.  After the post-fit dedup the
        # seed is the one nearest the fit among the rows the dedup merged
        # (#1239), so a neighbour that converged onto this star does not pull
        # the refit to its own seed.  A survivor that absorbed a non-positive
        # row is pinned at the net position of its cluster (DAOPHOT_DEDUP_
        # NONPOSITIVE).
        res = phot.results
        xseed = (np.asarray(res['x_init'], dtype=float) if 'x_init' in res.colnames
                 else np.asarray(res['x_fit'], dtype=float))
        yseed = (np.asarray(res['y_init'], dtype=float) if 'y_init' in res.colnames
                 else np.asarray(res['y_fit'], dtype=float))
        idx = np.where(over)[0]
        refit_img = data
        tier = np.zeros(len(idx), dtype=np.int64)
        if _daophot_refit_nbrsub():
            # Default on (#932; env DAOPHOT_REFIT_NBRSUB=0 restores the solve
            # on the raw frame).  Solve on the frame with every
            # non-overshooting row's model removed.  On the raw frame the 5x5
            # single-source solve takes in the light of neighbours a few px
            # away: a ring or wing seed next to a bright star is refit with
            # part of the star's flux and the residual shows a hole at the
            # seed.  Overshooting rows are solved brightest first, so a row
            # next to a brighter overshooting row sees that row's refit model
            # removed too (_overshoot_refit_tiers).
            # There is no local_bkg term.  The row's local_bkg is a 6-10 px
            # annulus on the frame before neighbour removal, so it carries
            # neighbour light that the model subtraction already removed; on
            # the #1246 A/B (gc-treasury o105 cutout) subtracting it put
            # isolated refit rows at 0.91x (F212N) and 0.84x (F480M) of prodD.
            refit_img = data - _subset_model_image(phot, ~over, data.shape)
            tier = _overshoot_refit_tiers(data, xseed[idx], yseed[idx])
        if 'forced_refit' not in res.colnames:
            res['forced_refit'] = np.zeros(len(res), dtype=bool)
        ntier = int(tier.max()) + 1 if len(idx) else 0
        rescued_any = ('dedup_refit' in res.colnames
                       and bool(np.any(np.asarray(res['dedup_refit']) == 2)))
        for t in range(ntier):
            if t > 0:
                prev = np.zeros(len(res), dtype=bool)
                prev[idx[tier == t - 1]] = True
                refit_img = refit_img - _subset_model_image(phot, prev,
                                                            data.shape)
            gis = idx[tier == t]
            seed = Table()
            seed['x_init'] = xseed[gis]
            seed['y_init'] = yseed[gis]
            forced = forced_psf_photometry(refit_img, dao_psf_model, seed,
                                           error=np.where(bad, 1e10, err),
                                           mask=mask, fit_shape=(5, 5),
                                           nonnegative=True,
                                           return_fit_quality=rescued_any)
            for j, gi in enumerate(gis):
                res['flux_fit'][gi] = forced['flux_fit'][j]
                res['x_fit'][gi] = xseed[gi]
                res['y_fit'][gi] = yseed[gi]
                if 'flux_err' in res.colnames:
                    res['flux_err'][gi] = forced['flux_err'][j]
                if rescued_any and res['dedup_refit'][gi] == 2:
                    # The free fit's qfit and cfit are those of a negative
                    # flux (qfit < 0 reads as a perfect fit); replace them
                    # with the refit's.
                    for col in ('qfit', 'cfit'):
                        if col in res.colnames:
                            res[col][gi] = forced[col][j]
                # The source is now corrected (forced at the trusted seed
                # position); clear the overshoot flag so downstream vetting
                # does not drop a real star, but record that it was force-refit
                # for diagnostics.
                res['model_overshoot'][gi] = False
                res['forced_refit'][gi] = True
        phot.__dict__.pop('_model_image_params', None)
        print(f"[{label}] refit {len(idx)} overshooting sources as forced "
              f"photometry at the seed position (flux free; {ntier} tier(s))",
              flush=True)
        modsky = _make_model_image(phot, data.shape, psf_shape=(21, 21),
                                   include_local_bkg=False)
    if 'dedup_refit' in phot.results.colnames:
        del phot.results['dedup_refit']

    # --- HARD CAP residual overshoot (2026-06-23, MIRI) ---
    # Even after the seed refit, a mildly EXTENDED source (low concentration --
    # a bump on bright emission, or a source broader than the PSF) keeps
    # model_peak > data_peak and leaves a NEGATIVE POCKMARK in the residual
    # (2526 cloud-c filament: daophot model 449 on data 279 -> -170).  A single
    # positive PSF physically cannot peak above the data, so rescale any
    # still-overshooting fit's flux down until its model peak == the local data
    # peak.  Corrects the amplitude without dropping the source (it stays in the
    # catalog at its true, data-limited brightness).  MIRI-gated via the same
    # dpk-guard flag so NIRCam is unchanged.
    if (miri_dpk_guard and overshoot_cap_target and overshoot_cap_target > 0
            and len(phot.results)):
        modsky = _make_model_image(phot, data.shape, psf_shape=(21, 21),
                                   include_local_bkg=False)
        _capov = _filter_or_flag_model_overshoot(
            phot, modsky, data, ratio=overshoot_ratio, action='flag',
            label=f'{label}:cap', flag_nonpositive_data=miri_dpk_guard)
        if np.any(_capov):
            _res = phot.results
            _r = np.asarray(_res['model_data_peak_ratio'], dtype=float)
            _fl = np.asarray(_res['flux_fit'], dtype=float)
            _scale = np.where(_capov & np.isfinite(_r) & (_r > 0),
                              overshoot_cap_target / _r, 1.0)
            _res['flux_fit'] = _fl * _scale
            phot.__dict__.pop('_model_image_params', None)
            modsky = _make_model_image(phot, data.shape, psf_shape=(21, 21),
                                       include_local_bkg=False)
            print(f"[{label}] capped {int(np.sum(_capov))} overshooting fits to "
                  f"{overshoot_cap_target:g}x the local data peak", flush=True)

    # --- FINAL field-agnostic overshoot DROP (2026-07-11, brick F182M m6) ---
    # The refit above CLEARS model_overshoot unconditionally (it assumes the
    # seed-pinned re-fit fixed the source) and the MIRI cap is dpk-guard-gated,
    # so on NIRCam an over-fluxed fit that the refit did NOT fix -- or that was
    # never flagged because a neighbour filled its 3x3 data box -- survives with
    # a deceptively PERFECT qfit (the inflated model LOWERS qfit) and, because
    # the merge drops the per-frame model_overshoot column, the merged-catalog
    # vetting cannot catch it either.  The result is a phantom "star" whose
    # subtraction gouges a deep NEGATIVE crater in the residual (brick F182M m6:
    # flux 25434 on ~5-count sky, model peak 3352, -2419 sigma pit -- and the
    # same failure produces obvious negative stars in the W51 emission residual).
    # A single positive PSF cannot peak far above the data, so re-render the
    # FINAL model and DROP any fit still peaking > drop_ratio x the local
    # bkg-subtracted data peak.  drop_ratio=5 is safely above any real star
    # (model_peak ~ data_peak, ratio ~1) or refit-/cap-corrected fit; saturated
    # cores are already removed by the near-saturation + satstar-wing filters
    # upstream, so they do not reach here.  The exception is a star handed off
    # by the satstar implied-peak gate: it reaches here with its measured
    # (late-group, valid-rate) core restored in ``data`` by
    # _prepare_frame_for_photometry, so its ratio is ~1 like any other star.
    if (overshoot_drop_ratio and overshoot_drop_ratio > 0
            and len(phot.results)):
        modsky = _make_model_image(phot, data.shape, psf_shape=(21, 21),
                                   include_local_bkg=False)
        # flag_nonpositive_data=True (always, both instruments): a model peak on
        # data that is AT/BELOW the local background (dpk<=0) has no source to
        # support it and is the worst kind of phantom, but it is exactly the
        # dpk<=0 blind spot the flag/refit pass skips on NIRCam.  This last-resort
        # drop must close it -- it uses the RAW data peak (floored at 1) so a real
        # faint star (model peak ~ its raw peak, ratio ~1) is still safe.
        # action='drop' removes the overshooting rows from phot.results in place;
        # key the recompute + count off the LENGTH DELTA rather than the returned
        # mask (which is aligned to the pre-drop table -- robust if the helper's
        # contract changes).
        _n_before = len(phot.results)
        if kif:
            # the same test (annotation identical to action='drop'); remove
            # the rows that are not keep_in_fit, delist the ones that are
            _over = _filter_or_flag_model_overshoot(
                phot, modsky, data, ratio=overshoot_drop_ratio, action='flag',
                label=f'{label}:drop', flag_nonpositive_data=True)
            _res = phot.results
            _prot = np.asarray(_res['keep_in_fit'], dtype=bool)
            _res['keep_in_fit_listed'] &= ~_over
            if np.any(_over & ~_prot):
                phot.results = _res[~(_over & ~_prot)]
        else:
            _filter_or_flag_model_overshoot(
                phot, modsky, data, ratio=overshoot_drop_ratio, action='drop',
                label=f'{label}:drop', flag_nonpositive_data=True)
        _n_dropped = _n_before - len(phot.results)
        if _n_dropped > 0:
            phot.__dict__.pop('_model_image_params', None)
            modsky = _make_model_image(phot, data.shape, psf_shape=(21, 21),
                                       include_local_bkg=False)
            print(f"[{label}] dropped {_n_dropped} phantom (model peak "
                  f">{overshoot_drop_ratio:g}x local bkg-subtracted data peak) "
                  f"over-subtracting fits", flush=True)

    # --- ban non-positive-flux (negative-peak) sources ---
    # A PSF is strictly positive, so flux_fit <= 0 is a negative-peak model: it
    # ADDS flux to the residual rather than subtracting a star, and (because the
    # next iteration seeds from this catalog) it breeds more spurious negatives
    # at over-subtracted spots -- the pillar_with_satstar iter6 explosion.
    # Negatives are PRODUCED by the closed-form forced refit (above): its
    # unconstrained f = sum(d*p*w)/sum(p^2*w) goes negative wherever the local
    # data is net-negative (neighbour / satstar / smoothed-bg over-subtraction,
    # hence the m5+ onset).  We now clamp that refit (nonnegative=True), and the
    # bounded LevMar group fit respects flux.min=0; this ban is the final safety
    # net (e.g. an exact-0 clamp lands here) so non-positives never enter the
    # catalog or the seed.
    # NaN flux is a different failure from flux <= 0: the fit had no usable
    # pixels (e.g. a 5x5 box fully inside a masked SATURATED core), so the two
    # are counted separately in the log.
    res = phot.results
    _flux = np.asarray(res['flux_fit'], dtype=float)
    fpos = _flux > 0
    if kif:
        # keep_in_fit rows with a finite flux stay (in the model), not listed
        _kp = np.asarray(res['keep_in_fit'], dtype=bool) & np.isfinite(_flux)
        res['keep_in_fit_listed'] &= fpos
        fpos = fpos | _kp
    n_neg = int(len(fpos) - np.sum(fpos))
    if n_neg > 0:
        n_nan = int(np.sum(~np.isfinite(_flux)))
        phot.results = res[fpos]
        if (phot.init_params is not None
                and len(phot.init_params) == len(fpos)):
            phot.init_params = phot.init_params[fpos]
        phot.__dict__.pop('_model_image_params', None)
        modsky = _make_model_image(phot, data.shape, psf_shape=(21, 21),
                                   include_local_bkg=False)
        print(f"[{label}] dropped {n_neg} non-positive-flux sources: "
              f"{n_neg - n_nan} with flux <= 0 (negative-peak), {n_nan} with "
              f"non-finite flux (fit had no usable pixels)", flush=True)

    # --- group-aware qfit (#1245; manual_ext_group_qfit, default off) ---
    # Computed from the rows that survive every drop above, with the final
    # (refit) fluxes of the partners, and before the keep_in_fit listing
    # below so that keep_in_fit rows that were fitted but are not listed
    # still count as partners.
    if mopt(options, 'manual_ext_group_qfit'):
        _res = phot.results
        _qg = compute_group_qfit(
            _res, dao_psf_model, data.shape,
            min_ratio=float(mopt(options, 'manual_ext_group_qfit_min_ratio')),
            excluded=(np.asarray(mask, dtype=bool) | np.asarray(bad, dtype=bool)))
        _res['qfit_group'] = _qg
        _qo = np.asarray(_res['qfit'], dtype=float)
        # count only material reductions (a partner just outside the 5x5 box
        # lowers qfit by ~1e-8)
        _ng = int(np.sum(np.isfinite(_qg) & np.isfinite(_qo)
                         & (_qg < _qo * (1.0 - 1e-3))))
        print(f"[{label}] group-aware qfit: {_ng} of {len(_res)} rows more than "
              f"0.1% below their own qfit", flush=True)

    if kif:
        modsky = _list_keep_in_fit(phot, modsky, data.shape, label)

    return phot.results, modsky, phot


def _attach_keep_in_fit(result, init_params):
    """Copy ``keep_in_fit`` / ``keep_in_fit_listed`` from ``init_params`` to
    the fit ``result`` (photutils drops extra init columns; rows are matched by
    ``id``, which is the init row + 1 without an ``id`` column).

    Returns True when at least one fitted row is keep_in_fit, else False and
    ``result`` is left unchanged.
    """
    prot = _seed_bool_column(init_params, 'keep_in_fit')
    if not np.any(prot):
        return False
    listed = (_seed_bool_column(init_params, 'keep_in_fit_listed')
              if 'keep_in_fit_listed' in init_params.colnames
              else np.ones(len(init_params), dtype=bool))
    init_id = (np.asarray(init_params['id'], dtype=np.int64)
               if 'id' in init_params.colnames
               else np.arange(1, len(init_params) + 1))
    row = {int(i): j for j, i in enumerate(init_id)}
    j = np.array([row[int(i)] for i in np.asarray(result['id'])], dtype=np.int64)
    result['keep_in_fit'] = prot[j]
    result['keep_in_fit_listed'] = listed[j] | ~prot[j]
    return bool(np.any(prot[j]))


def _list_keep_in_fit(phot, modsky, shape, label):
    """Remove the keep_in_fit rows that are not listed (``_manual_phot_pass``)
    and re-render the model of the rows that remain."""
    res = phot.results
    prot = np.asarray(res['keep_in_fit'], dtype=bool)
    listed = np.asarray(res['keep_in_fit_listed'], dtype=bool)
    res.meta['KIFFIT'] = (int(prot.sum()), 'keep_in_fit rows fitted')
    res.meta['KIFLIST'] = (int(np.sum(prot & listed)), 'keep_in_fit rows listed')
    print(f"[{label}] keep_in_fit listing: {int(prot.sum())} rows fitted, "
          f"{int(np.sum(prot & listed))} listed", flush=True)
    del res['keep_in_fit_listed']
    if np.all(listed):
        return modsky
    phot.results = res[listed]
    if (phot.init_params is not None
            and len(phot.init_params) == len(listed)):
        phot.init_params = phot.init_params[listed]
    phot.__dict__.pop('_model_image_params', None)
    if len(phot.results) == 0:
        return np.zeros(shape, dtype=float)
    return _make_model_image(phot, shape, psf_shape=(21, 21),
                             include_local_bkg=False)


# ---------------------------------------------------------------------------
# Seed building: daofind(image) + previous catalog + satstars
# ---------------------------------------------------------------------------
def _subset_seed_to_frame(seed_table, ww, data_shape, fwhm_pix,
                          preferred_skycoord_col=None, margin_fwhm=3.0,
                          label=''):
    """Restrict a (possibly full-mosaic) seed catalog to the sources that land on
    THIS frame, plus a PSF-wing margin, BEFORE the per-frame seed build.

    The previous-phase merged seed catalog spans the WHOLE field (millions of
    rows for dense SW filters).  ``SeededFinder`` clips it to the frame at the
    end anyway, but only AFTER ``_combine_seed_and_satstars`` +
    ``_augment_seed_catalog_with_detections_sky`` + the sky->pixel projection
    carry the entire catalog (all columns) through memory -- which is the
    dominant per-frame, per-worker RAM (tens of GB for F115W/F200W: the m5 OOM
    at MaxRSS ~825 GB across 32 workers, 2026-06-23).  Subsetting to the frame
    footprint here cuts that ~100x.  Off-frame seeds cannot produce in-frame
    init params, so the fit is unchanged (the margin keeps stars whose wings
    fall onto the frame).  Row count is the cost driver, not column count, so we
    keep all columns (a few-k rows x ~100 cols is a few MB).
    """
    if seed_table is None or len(seed_table) == 0:
        return seed_table
    # Debug/benchmark escape hatch (default OFF -> subset active): set
    # _SEED_SUBSET_DISABLE=1 to keep the full-field seed (used to A/B the
    # memory savings).  Not for production.
    if os.environ.get('_SEED_SUBSET_DISABLE'):
        return seed_table
    resolved = _L._resolve_seed_skycoords(seed_table, ww=ww,
                                          preferred_skycoord_col=preferred_skycoord_col)
    x, y = ww.world_to_pixel(resolved['skycoord'])
    x = np.asarray(x, dtype=float); y = np.asarray(y, dtype=float)
    ny, nx = int(data_shape[0]), int(data_shape[1])
    margin = max(50.0, float(margin_fwhm) * float(fwhm_pix))
    keep = (np.isfinite(x) & np.isfinite(y)
            & (x > -margin) & (x < nx + margin)
            & (y > -margin) & (y < ny + margin))
    n0 = len(resolved); nk = int(np.sum(keep))
    if nk < n0:
        print(f"[{label}] seed footprint subset: {n0} -> {nk} sources on frame "
              f"({nx}x{ny}, +{margin:.0f}px margin)", flush=True)
    return resolved[keep]


def _daofind_emission_floor(detection_image, noise_map, mask, fwhm_pix, *,
                            roundlo, roundhi, sharplo, sharphi,
                            noise_floor_box=0, noise_floor_k=5.0,
                            threshold_scale=1.0, label=''):
    """daofind with either the global-min-noise threshold (default) or a
    spatially-varying EMISSION-NOISE-FLOOR S/N threshold.

    Default (noise_floor_box<=0): threshold = ``threshold_scale`` * min(noise_map)
    -- the historical over-detect-everything behaviour at threshold_scale=1.0.
    ``threshold_scale`` < 1 lowers the daofind detection floor so fainter local
    maxima (isolated stars just below min-noise, or companions exposed on the
    residual after a bright neighbour is subtracted) are detected; downstream
    purity is protected by multi-frame nmatch confirmation, not by the raw floor.
    Floor variant scales ``noise_floor_k`` by the same factor.

    Floor variant (noise_floor_box>0, extended-emission fields): detect on the
    S/N image ``data / floor`` at a fixed ``noise_floor_k``, where ``floor`` is
    the local-noise map median-filtered over ``noise_floor_box`` px.  The median
    box is large enough that an isolated star's own high-pass spike does not
    raise its own floor, but bright clumpy EMISSION (structured on the box scale)
    does -- so the detection bar is raised only on emission, cutting the W51
    F480M "fake stars on nebulosity" carpet without a global threshold hike that
    would also drop faint stars on dark sky.  Positions are detected on the S/N
    image; ``peak`` is then re-sampled from the REAL detection image so the
    downstream local-S/N annotation / struct prune use real-image values.
    """
    finite = np.isfinite(noise_map) & (noise_map > 0)
    if not np.any(finite):
        raise ValueError(f"[{label}] local noise map has no positive finite values")
    gmin = float(np.nanmin(noise_map[finite]))
    if not (noise_floor_box and noise_floor_box > 0):
        det = DAOStarFinder(threshold=gmin * float(threshold_scale), fwhm=fwhm_pix,
                            roundlo=roundlo, roundhi=roundhi,
                            sharplo=sharplo, sharphi=sharphi)(
                                detection_image, mask=mask)
        return det if det is not None else Table()
    # Emission-noise floor = a smooth local median of the noise map.  A full-res
    # median_filter(box) is O(N*box^2) and prohibitively slow on the deep coadd
    # (5645x2506, box~61) -- it timed out a 12 h F480M i2dseed run.  Downsample by
    # ~box/8, median-filter the small map (robust to star spikes), bilinear-
    # upsample back: ~64x fewer median ops for an indistinguishable floor.
    from scipy.ndimage import median_filter as _mf, zoom as _zoom
    _filled = np.where(finite, noise_map, gmin)
    _ds = max(1, int(noise_floor_box) // 8)
    if _ds > 1:
        _small = _filled[::_ds, ::_ds]
        _sm = _mf(_small, size=max(3, int(round(noise_floor_box / _ds))))
        floor = _zoom(_sm, (_filled.shape[0] / _sm.shape[0],
                            _filled.shape[1] / _sm.shape[1]), order=1)
        floor = floor[:_filled.shape[0], :_filled.shape[1]]
    else:
        floor = _mf(_filled, size=int(noise_floor_box))
    floor = np.where(floor < gmin, gmin, floor)
    sn = np.where(mask, 0.0, detection_image) / np.where(floor > 0, floor, np.inf)
    det = DAOStarFinder(threshold=float(noise_floor_k) * float(threshold_scale),
                        fwhm=fwhm_pix, roundlo=roundlo, roundhi=roundhi,
                        sharplo=sharplo, sharphi=sharphi)(sn, mask=mask)
    if det is None:
        return Table()
    # re-sample 'peak' from the REAL image so downstream S/N / prominence are
    # measured in data units, not S/N units.
    xd, yd = _L._best_available_xy(det)
    ix = np.clip(np.rint(np.asarray(xd, float)).astype(int), 0, detection_image.shape[1] - 1)
    iy = np.clip(np.rint(np.asarray(yd, float)).astype(int), 0, detection_image.shape[0] - 1)
    det['peak'] = np.asarray(detection_image, float)[iy, ix]
    print(f"[{label}] emission-floor detect (box={noise_floor_box}, k={noise_floor_k:g}): "
          f"{len(det)} detections", flush=True)
    return det


def _seed_bool_column(table, name):
    """``table[name]`` as a plain bool array, masked/absent rows False.

    Seed tables are vstacked from catalogs with different columns, so a marker
    column such as ``keep_in_fit`` is masked on the rows of the tables that
    lacked it.
    """
    if table is None or name not in table.colnames:
        return np.zeros(0 if table is None else len(table), dtype=bool)
    col = table[name]
    if hasattr(col, 'filled'):
        col = col.filled(False)
    return np.asarray(col, dtype=bool)


def _xepoch_seed_rows(catalog):
    """Seed rows from another epoch's vetted merged catalog.

    Every row with a finite position and flux, as ``skycoord`` + ``flux``, with
    ``seed_origin='xepoch'`` and ``keep_in_fit=True``.  ``is_saturated`` is
    False: the satstar channel of THIS epoch owns its saturated stars, and the
    near-saturation filter still removes fits on their cores.
    """
    cat = _L._resolve_seed_skycoords(Table(catalog, copy=False))
    if len(cat) == 0:
        out = Table()
        out['skycoord'] = SkyCoord([] * u.deg, [] * u.deg)
        out['flux'] = np.zeros(0)
        out['is_saturated'] = np.zeros(0, dtype=bool)
        out['seed_origin'] = np.zeros(0, dtype='U9')
        out['keep_in_fit'] = np.zeros(0, dtype=bool)
        return out
    sc = cat['skycoord']
    ra = np.asarray(sc.ra.deg, dtype=float)
    dec = np.asarray(sc.dec.deg, dtype=float)
    flux = (cat['flux'].filled(np.nan) if hasattr(cat['flux'], 'filled')
            else cat['flux'])
    flux = np.asarray(flux, dtype=float)
    ok = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(flux)
    out = Table()
    out['skycoord'] = SkyCoord(ra[ok] * u.deg, dec[ok] * u.deg, frame='icrs')
    out['flux'] = flux[ok]
    out['is_saturated'] = np.zeros(int(ok.sum()), dtype=bool)
    out['seed_origin'] = np.full(int(ok.sum()), 'xepoch', dtype='U9')
    out['keep_in_fit'] = np.ones(int(ok.sum()), dtype=bool)
    return out


def _union_xepoch_seed(prev_catalog, xepoch_rows):
    """``prev_catalog`` + the cross-epoch rows, with ``is_saturated`` and
    ``keep_in_fit`` filled on every row (False where a table lacked them)."""
    if prev_catalog is None or len(prev_catalog) == 0:
        return xepoch_rows
    prev = Table(prev_catalog, copy=True)
    prev['is_saturated'] = _seed_bool_column(prev, 'is_saturated')
    prev['keep_in_fit'] = _seed_bool_column(prev, 'keep_in_fit')
    if 'seed_origin' in prev.colnames:
        prev['seed_origin'] = np.asarray(prev['seed_origin']).astype(str)
    out = table_vstack([prev, xepoch_rows], metadata_conflicts='silent')
    out['is_saturated'] = _seed_bool_column(out, 'is_saturated')
    out['keep_in_fit'] = _seed_bool_column(out, 'keep_in_fit')
    return out


def _seed_dedup_keep_in_fit(xy, flux, min_sep_pix, is_saturated, keep_in_fit):
    """Seed dedup that keeps every ``keep_in_fit`` row in the fit, and records
    which of them the production dedup would list.

    The production dedup (``_dedup_close_sources``, brightest / saturated wins)
    is run on all rows to find what production would fit.  The fit set is then:

    * every ``keep_in_fit`` row;
    * the production dedup of the other rows, after removing the non-saturated
      ones within ``min_sep_pix`` of a ``keep_in_fit`` row (that row covers
      the position).

    ``listed`` marks the rows the catalog lists (the later per-pass rules still
    apply to them).  Rows that are not ``keep_in_fit`` are listed whenever
    fitted.  A ``keep_in_fit`` row is listed when the production dedup keeps
    it, or when it stands in for the production winner of its cluster: the
    winner is a seed this dedup left out of the fit, so production would fit
    it and this run has no fit of it.  When several ``keep_in_fit`` rows share
    one such winner, the one nearest the winner stands in.

    Returns ``(fit, listed, n_disagree, n_holes)``; ``n_holes`` counts
    production winners that are not fitted and have no stand-in.
    """
    from scipy.spatial import cKDTree
    xy = np.asarray(xy, dtype=float)
    flux = np.asarray(flux, dtype=float)
    n = len(xy)
    prot = np.asarray(keep_in_fit, dtype=bool)
    sat = (np.zeros(n, dtype=bool) if is_saturated is None
           else np.asarray(is_saturated, dtype=bool))
    prod_keep, _, owner = _dedup_close_sources(
        xy=xy, flux=flux, min_sep_pix=min_sep_pix, quality=None,
        is_saturated=is_saturated, return_owner=True)
    ok = np.all(np.isfinite(xy), axis=1)
    near = np.zeros(n, dtype=bool)
    if np.any(prot & ok):
        d = np.full(n, np.inf)
        d[ok], _ = cKDTree(xy[prot & ok]).query(xy[ok], k=1)
        near = ~prot & ~sat & (d <= min_sep_pix)
    sub = np.flatnonzero(~near)
    keep_sub, n_disagree = _dedup_close_sources(
        xy=xy[sub], flux=flux[sub], min_sep_pix=min_sep_pix, quality=None,
        is_saturated=None if is_saturated is None else sat[sub])
    fit = np.zeros(n, dtype=bool)
    fit[sub] = keep_sub
    fit |= prot
    listed = fit & (~prot | prod_keep)
    stand_in = {}
    for i in np.flatnonzero(prot & ~prod_keep):
        w = int(owner[i])
        if fit[w]:
            continue
        di = float(np.hypot(*(xy[i] - xy[w])))
        if w not in stand_in or di < stand_in[w][1]:
            stand_in[w] = (int(i), di)
    for i, _ in stand_in.values():
        listed[i] = True
    n_holes = int(np.sum(prod_keep & ~fit)) - len(stand_in)
    return fit, listed, int(n_disagree), n_holes


def _build_manual_seed(*, detection_image, nan_replaced_data, mask, ww, fwhm_pix,
                       satstar_table, prev_catalog,
                       local_snr_threshold, roundlo, roundhi, sharplo, sharphi,
                       preferred_seed_skycoord_col=None,
                       dedup_min_sep_pix=None, label='', apply_snr_filter=True,
                       struct_x=0.0, struct_y=0.0, coarse_bg_box=0,
                       noise_floor_box=0, noise_floor_k=5.0, threshold_scale=1.0,
                       xepoch_catalog=None):
    """Build ``seeded_init_params`` for one manual pass.

    daofind(detection_image) [local-noise-map threshold] -> local-S/N filter ->
    combine (prev_catalog + satstars) -> augment with the fresh detections (sky
    matched) -> SeededFinder -> dedup.  ``prev_catalog=None`` for the first pass.

    ``xepoch_catalog`` (another epoch's vetted merged catalog; m7 with
    ``--xepoch-field``) adds its rows to ``prev_catalog`` with
    ``seed_origin='xepoch'`` and ``keep_in_fit=True``.  Seed rows with
    ``keep_in_fit`` True, from any source, survive the seed dedup
    (``_seed_dedup_keep_in_fit``); the output then carries ``keep_in_fit`` and
    ``keep_in_fit_listed`` for ``_manual_phot_pass``.  Without such rows the
    output is unchanged.

    Mirrors the legacy seed logic but omits the iter3 union-snap / per-filter
    inject blocks (those caused the spurious-seed provenance documented in the
    NOTES); the manual recipe seeds directly from the previous merged catalog.
    """
    if dedup_min_sep_pix is None:
        dedup_min_sep_pix = 0.5 * fwhm_pix

    # Clip the previous (full-mosaic) seed catalog to this frame's footprint
    # before combine/augment/projection -- the dominant per-frame, per-worker
    # memory for dense SW fields (see _subset_seed_to_frame).
    if prev_catalog is not None and len(prev_catalog):
        prev_catalog = _subset_seed_to_frame(
            prev_catalog, ww, np.asarray(nan_replaced_data).shape, fwhm_pix,
            preferred_skycoord_col=preferred_seed_skycoord_col, label=label)
    if xepoch_catalog is not None:
        xep = _subset_seed_to_frame(
            _xepoch_seed_rows(xepoch_catalog), ww,
            np.asarray(nan_replaced_data).shape, fwhm_pix, label=f'{label}:xepoch')
        print(f"[{label}] cross-epoch seed: {len(xep)} rows on the frame "
              f"(keep_in_fit)", flush=True)
        prev_catalog = _union_xepoch_seed(prev_catalog, xep)

    # MIRI early-phase coarse background subtraction (AG 2026-06-13): the F770W
    # pedestal is huge (image min ~200 MJy/sr) but the bright stars are HIGH
    # contrast above the *local* background -- they just sit on the pedestal.
    # Subtract a coarse median (box >~ 5x FWHM so stars are not blurred into it)
    # from the DETECTION image only (the fit still uses the unaltered frame), so
    # daofind sees the stars.  Validated on the F770W hand-selected catalog:
    # 51px coarse-sub recovers 24/34 (the unsaturated ones; saturated -> satstar).
    # m5/m6 do NOT use this -- they detect on the trustworthy star-subtracted
    # background-subtracted residual instead (coarse_bg_box=0 there).
    if coarse_bg_box and coarse_bg_box > 0:
        from scipy.ndimage import median_filter as _medfilt
        _good = np.isfinite(detection_image)
        _fill = np.where(_good, detection_image, np.nanmedian(detection_image[_good]))
        detection_image = detection_image - _medfilt(_fill, size=int(coarse_bg_box))
        print(f"[{label}] coarse-bg detection: subtracted {int(coarse_bg_box)}px median",
              flush=True)

    # daofind on the detection image with a local-noise-map floor threshold
    noise_map = compute_local_noise_map(detection_image, smooth_sigma_pix=3.0)
    finite = np.isfinite(noise_map) & (noise_map > 0)
    if not np.any(finite):
        raise ValueError(f"[{label}] local noise map has no positive finite values")
    detections = _daofind_emission_floor(
        detection_image, noise_map, mask, fwhm_pix,
        roundlo=roundlo, roundhi=roundhi, sharplo=sharplo, sharphi=sharphi,
        noise_floor_box=noise_floor_box, noise_floor_k=noise_floor_k,
        threshold_scale=threshold_scale, label=label)
    if apply_snr_filter:
        detections, snr_stats = annotate_and_filter_by_local_snr(
            detections, noise_map, snr_threshold=local_snr_threshold)
        print(f"[{label}] daofind: {snr_stats['input_count']} -> "
              f"{snr_stats['kept_count']} after local-S/N>={local_snr_threshold}",
              flush=True)
    else:
        # First (unseeded) pass: do not apply the local-S/N cut.  On raw data the
        # local-noise map is high everywhere (source variance dominates), so the
        # cut would drop every real star (legacy iter1 uses daofind's own
        # threshold and does not post-filter on local S/N).  The fit + dedup +
        # overshoot QC handle any spurious detections; iter2 refines on the
        # residual where the local-S/N cut is meaningful.
        detections, _ = annotate_and_filter_by_local_snr(
            detections, noise_map, snr_threshold=0.0)
        print(f"[{label}] daofind: {len(detections)} detections "
              f"(no local-S/N cut on first pass)", flush=True)

    # structure-noise prune on the per-frame daofind detections (AG method):
    # this is the dominant junk source -- without it the per-frame daofind
    # injects emission bumps into the merged catalog at every phase.  Prune on
    # the detection image (raw/residual/bg-sub per phase) with the per-phase
    # (struct_x, struct_y) schedule.  err=None -> mad_std noise floor.
    if len(detections) and (struct_x or struct_y):
        xdt, ydt = _L._best_available_xy(detections)
        skeep = _structure_noise_keep(detection_image, None, xpix=xdt, ypix=ydt,
                                      struct_x=struct_x, struct_y=struct_y)
        n_b = len(detections)
        detections = detections[skeep]
        print(f"[{label}] per-frame struct-noise prune (x={struct_x},y={struct_y}): "
              f"{n_b} -> {len(detections)}", flush=True)

    # seed base = previous catalog (if any) + satstars
    seed = _combine_seed_and_satstars(prev_catalog, satstar_table)

    # augment with the fresh detections that are NOT already represented
    seed = _augment_seed_catalog_with_detections_sky(
        seed, detections, ww=ww,
        match_radius_pix=max(1.0, 0.5 * fwhm_pix),
        preferred_seed_skycoord_col=preferred_seed_skycoord_col)

    # project to pixel positions + flux_init via SeededFinder
    finstars = SeededFinder(seed, ww=ww,
                            preferred_skycoord_col=preferred_seed_skycoord_col)(
        nan_replaced_data, mask=mask)
    seeded = Table()
    seeded['x_init'] = np.asarray(finstars['x_init'], dtype=float)
    seeded['y_init'] = np.asarray(finstars['y_init'], dtype=float)
    seeded['flux_init'] = np.asarray(finstars['flux_init'], dtype=float)
    if 'is_saturated' in finstars.colnames:
        seeded['is_saturated'] = np.asarray(finstars['is_saturated'], dtype=bool)
    keep_in_fit = _seed_bool_column(finstars, 'keep_in_fit')

    if np.any(keep_in_fit):
        # keep_in_fit rows stay in the fit; the listing follows production
        sat = (np.asarray(seeded['is_saturated'], dtype=bool)
               if 'is_saturated' in seeded.colnames else None)
        fit, listed, _, n_holes = _seed_dedup_keep_in_fit(
            np.column_stack([seeded['x_init'], seeded['y_init']]),
            np.asarray(seeded['flux_init'], dtype=float),
            dedup_min_sep_pix, sat, keep_in_fit)
        seeded['keep_in_fit'] = keep_in_fit
        seeded['keep_in_fit_listed'] = listed
        n0 = len(seeded)
        seeded = seeded[fit]
        kf = np.asarray(seeded['keep_in_fit'], dtype=bool)
        print(f"[{label}] seed dedup (keep_in_fit): {n0} -> {len(seeded)} "
              f"within {dedup_min_sep_pix:.2f} px; {int(kf.sum())} keep_in_fit "
              f"rows fitted, {int(np.sum(kf & ~np.asarray(seeded['keep_in_fit_listed'])))} "
              f"of them not listed (production dedup drops them); "
              f"{n_holes} production seed(s) with no fit and no stand-in",
              flush=True)
        return seeded

    # dedup seeds (brightest / saturated wins within dedup_min_sep_pix)
    if len(seeded) > 1:
        keep, n_dis = _dedup_close_sources(
            xy=np.column_stack([seeded['x_init'], seeded['y_init']]),
            flux=np.asarray(seeded['flux_init'], dtype=float),
            min_sep_pix=dedup_min_sep_pix, quality=None,
            is_saturated=(np.asarray(seeded['is_saturated'], dtype=bool)
                          if 'is_saturated' in seeded.colnames else None))
        n_removed = int(len(keep) - np.sum(keep))
        if n_removed > 0:
            seeded = seeded[keep]
            print(f"[{label}] seed dedup: removed {n_removed} within "
                  f"{dedup_min_sep_pix:.2f} px", flush=True)
    return seeded


# ---------------------------------------------------------------------------
# Merged-catalog extended-emission vetting (step 9)
# ---------------------------------------------------------------------------
def _emission_keep_nircam(star_like, snr, local_snr_min, qfit_confident=None):
    """NIRCam star-vs-emission keep-mask.

    Keep a star-like source unless its local S/N is measurable and below the
    floor.  (Unmeasurable S/N -> kept; the star_like test already gated it.)

    ``qfit_confident`` (qfit <= qfit_max) sources are kept REGARDLESS of S/N.
    The formal S/N = flux / flux_err is unreliable for a source fit in a GROUP:
    a near-degenerate joint normal matrix inflates flux_err by 100-1000x (e.g.
    sickle F480M close pairs: flux 6200 / flux_err 8076 -> S/N 0.8, and 4402 /
    144220 -> S/N 0.0) while the FLUX and qfit (0.016) stay excellent.  Without
    this exemption the S/N floor silently DROPS a perfectly-fit bright star from
    the vetted catalog -> it is removed from the next phase's seed AND from the
    vetted residual mosaic, so it reappears as a strong unsubtracted source and
    is never re-fit.  An extended-emission bump has a BAD qfit (poor PSF match),
    so qfit<=qfit_max cannot re-admit emission; the model-overshoot drop still
    applies downstream.
    """
    snr_ok = (np.isfinite(snr) & (snr >= local_snr_min)) | ~np.isfinite(snr)
    keep = star_like & snr_ok
    if qfit_confident is not None:
        keep = keep | np.asarray(qfit_confident, dtype=bool)
    return keep


def _emission_keep_miri(prominence, min_prominence):
    """MIRI star-vs-emission keep-mask: deep-i2d prominence is the SOLE cut.

    A source must rise far enough above the local emission on THIS obs's data
    i2d.  NaN prominence (off-i2d / other-obs footprint, or unmeasurable near an
    edge) is dropped -- it will be vetted by the obs that owns its footprint.
    """
    return np.isfinite(prominence) & (prominence >= min_prominence)


def _tile_percentile_at(image, x, y, tile, q):
    """``q``-th percentile of ``image`` in ``tile`` x ``tile`` px tiles,
    bilinearly interpolated between tile centres to the pixel positions
    (x, y).  Tiles less than half finite are NaN; NaN at positions whose
    interpolation touches one.

    Tiles of 32 px or more are sampled at every 2nd pixel, and an odd
    ``tile`` is then rounded down to the next even size.  Memory: one
    float64 copy of ``image`` (padded to whole tiles), e.g. 0.45 GB for a
    4844 x 11542 px NIRCam detector i2d."""
    import warnings
    from scipy.ndimage import map_coordinates
    # every 2nd pixel of a large tile: same percentile, a quarter of the memory
    step = 2 if tile >= 32 else 1
    tile = int(tile) - int(tile) % step
    ny, nx = image.shape
    gy, gx = -(-ny // tile), -(-nx // tile)
    pad = np.full((gy * tile, gx * tile), np.nan)
    pad[:ny, :nx] = image
    ts = tile // step
    sub = pad[::step, ::step][:gy * ts, :gx * ts]
    blocks = sub.reshape(gy, ts, gx, ts).transpose(0, 2, 1, 3).reshape(gy, gx, -1)
    nfin = np.sum(np.isfinite(blocks), axis=-1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)    # all-NaN tiles
        grid = np.nanpercentile(blocks, q, axis=-1)
    grid[nfin < ts * ts // 2] = np.nan
    # tile centre (i + 0.5) * tile - 0.5 in pixels -> fractional tile index
    ty = (np.asarray(y, float) + 0.5) / tile - 0.5
    tx = (np.asarray(x, float) + 0.5) / tile - 0.5
    ty = np.clip(ty, 0, gy - 1)
    tx = np.clip(tx, 0, gx - 1)
    out = map_coordinates(grid, [ty, tx], order=1, mode='nearest', cval=np.nan)
    return out


def _core_concentration(data, xpix, ypix, r_core=1.5, r_ring=(2.5, 4.0),
                        r_noise=(4.0, 10.0)):
    """PSF-core flux above the local level, and its noise, at each position.

    core  = sum(data, r <= r_core) - npix_core * median(data, r_ring[0] <= r <= r_ring[1])
    sigma = s * sqrt(npix_core * (1 + npix_core / npix_ring)), with s the
            lower-half MAD of the r_noise annulus (the prominence_robust
            spread), so structure noise enters as well as pixel noise.

    Positions within r_noise[1] px of the image edge, or with fewer than 10
    finite annulus pixels, get NaN.  Returns (core, sigma).
    """
    n = len(xpix)
    core = np.full(n, np.nan, dtype=float)
    sigma = np.full(n, np.nan, dtype=float)
    ny, nx = data.shape
    h = int(np.ceil(r_noise[1]))
    yo, xo = np.mgrid[-h:h + 1, -h:h + 1]
    r0 = np.hypot(xo, yo)
    noise_mask = (r0 >= r_noise[0]) & (r0 <= r_noise[1])
    for i in range(n):
        if not (np.isfinite(xpix[i]) and np.isfinite(ypix[i])):
            continue
        ix, iy = int(round(float(xpix[i]))), int(round(float(ypix[i])))
        if not (h <= ix < nx - h and h <= iy < ny - h):
            continue
        st = data[iy - h:iy + h + 1, ix - h:ix + h + 1]
        r = np.hypot(xo - (xpix[i] - ix), yo - (ypix[i] - iy))
        cm = r <= r_core
        rm = (r >= r_ring[0]) & (r <= r_ring[1])
        ring = st[rm]
        ring = ring[np.isfinite(ring)]
        ann = st[noise_mask]
        ann = ann[np.isfinite(ann)]
        if ring.size < 5 or ann.size < 10 or not np.all(np.isfinite(st[cm])):
            continue
        low = ann[ann <= np.median(ann)]
        spread = 1.4826 * np.median(np.abs(low - np.median(low)))
        if not spread > 0:
            continue
        ncore = int(cm.sum())
        core[i] = float(np.sum(st[cm])) - ncore * float(np.median(ring))
        sigma[i] = spread * np.sqrt(ncore * (1.0 + ncore / ring.size))
    return core, sigma


def _peak_excess(data, xpix, ypix, r_peak=3.0, r_ann=(4.0, 10.0)):
    """Brightest data pixel within ``r_peak`` px of each position, minus the
    median of the ``r_ann`` annulus.

    NaN within ``r_ann[1]`` px of the image edge, with no finite pixel inside
    ``r_peak``, or with fewer than 10 finite annulus pixels.
    """
    n = len(xpix)
    out = np.full(n, np.nan, dtype=float)
    ny, nx = data.shape
    h = int(np.ceil(r_ann[1]))
    yo, xo = np.mgrid[-h:h + 1, -h:h + 1]
    for i in range(n):
        if not (np.isfinite(xpix[i]) and np.isfinite(ypix[i])):
            continue
        ix, iy = int(round(float(xpix[i]))), int(round(float(ypix[i])))
        if not (h <= ix < nx - h and h <= iy < ny - h):
            continue
        st = data[iy - h:iy + h + 1, ix - h:ix + h + 1]
        r = np.hypot(xo - (xpix[i] - ix), yo - (ypix[i] - iy))
        pk = st[r <= r_peak]
        pk = pk[np.isfinite(pk)]
        ann = st[(r >= r_ann[0]) & (r <= r_ann[1])]
        ann = ann[np.isfinite(ann)]
        if pk.size == 0 or ann.size < 10:
            continue
        out[i] = float(pk.max()) - float(np.median(ann))
    return out


def _satstar_phantom_veto_enabled():
    """``VET_SATSTAR_PHANTOM=0`` turns the phantom-satstar veto of
    :func:`_satstar_phantom_rows` off (on by default)."""
    return bool(int(os.environ.get('VET_SATSTAR_PHANTOM', 1)))


def _satstar_phantom_rows(data, xpix, ypix, flux, candidate, calib, *,
                          conc_max=0.2, peak_max=0.1, snr_min=20.0,
                          r_peak=3.0, max_calib=5000, min_calib=5):
    """Satstar rows whose catalog flux has no counterpart in the data i2d.

    A satstar fit on a single-frame artifact (SATURATED-flagged reference or
    dead pixels at a detector edge, a hot/dead cluster, a cosmic-ray or
    snowball footprint) enters the merged catalog as a ``replaced_saturated``
    row with a 1e4-1e5 flux at a position where every other exposure, and so
    the outlier-rejected data i2d, shows no star.  The force-keep then puts it
    in the vetted catalog, and the merged-catalog render subtracts that flux
    from every frame covering the position.

    For each ``candidate`` row two data-i2d measurements are compared with the
    row's flux, each calibrated on the field's own stars (``calib`` rows,
    deterministically subsampled to at most ``max_calib``):

      core_rel = core / flux / C_ref, ``core`` from :func:`_core_concentration`
                 (r <= 1.5 px sum minus the 2.5-4 px ring median), C_ref =
                 median core / flux of the calibration rows;
      peak_rel = :func:`_peak_excess` (brightest pixel within ``r_peak`` px
                 minus the 4-10 px annulus median) / flux / P_ref, P_ref =
                 median of the same quantity at r_peak = 1.5 px over the
                 calibration rows.

    A row is a phantom when ``core_rel < conc_max`` AND ``peak_rel <
    peak_max`` AND the expected core S/N ``C_ref * flux / sigma`` is at least
    ``snr_min``.  Either measurement non-finite (a NaN pixel in the core, which
    is what a star saturated in every exposure leaves in the i2d; a position
    within 10 px of the i2d edge) keeps the row.  A bright pixel within
    ``r_peak`` px (a real star at an offset position, a neighbour) keeps it
    too.  Fewer than ``min_calib`` calibration rows turns the test off.

    Thresholds (o105 prodD m7 vetted catalogs; per-row truth from the crf SCI
    of every covering exposure, a star "present" in a frame when its 3x3 peak
    or 2-4 px ring holds >= 1/4 of the flux the row predicts there):
    rows absent from >= 2 covering frames (F212N 63, F480M 4) read peak_rel
    <= 0.085; rows present in >= 2 frames at >= 1/2 of the predicted flux
    (F212N 9,606, F480M 1,070 with finite measurements) read peak_rel >=
    0.217 (F212N) and >= 0.653 (F480M).  ``peak_max`` = 0.1 sits between the
    two; rows with a star 1-3 px away at 10-20% of the predicted flux
    (peak_rel 0.1-0.2) stay kept as ambiguous.  ``conc_max`` = 0.2 is a second
    requirement (no absent row reads core_rel above 0.02 apart from one row
    with a bright star at the position, kept by peak_rel).  ``snr_min`` = 20
    keeps rows whose flux is too faint for an absent core to be measured (the
    vetoed o105 rows read expected core S/N >= 200).

    Returns ``(phantom, core_rel, peak_rel, core_snr, info)``: a boolean mask
    and three float arrays of ``len(flux)`` (NaN off the candidates), and a
    dict with ``C_ref``, ``P_ref`` and ``n_calib``.
    """
    n = len(flux)
    flux = np.asarray(flux, dtype=float)
    xpix = np.asarray(xpix, dtype=float)
    ypix = np.asarray(ypix, dtype=float)
    candidate = np.asarray(candidate, dtype=bool) & np.isfinite(flux) & (flux > 0)
    phantom = np.zeros(n, dtype=bool)
    core_rel = np.full(n, np.nan)
    peak_rel = np.full(n, np.nan)
    core_snr = np.full(n, np.nan)
    info = {'C_ref': np.nan, 'P_ref': np.nan, 'n_calib': 0}
    cal = np.flatnonzero(np.asarray(calib, dtype=bool) & ~candidate
                         & np.isfinite(flux) & (flux > 0))
    if not candidate.any() or len(cal) < int(min_calib):
        info['n_calib'] = int(len(cal))
        return phantom, core_rel, peak_rel, core_snr, info
    if len(cal) > int(max_calib):
        cal = cal[np.linspace(0, len(cal) - 1, int(max_calib)).astype(int)]
    c_core, _ = _core_concentration(data, xpix[cal], ypix[cal])
    c_peak = _peak_excess(data, xpix[cal], ypix[cal], r_peak=1.5)
    with np.errstate(divide='ignore', invalid='ignore'):
        c_conc = c_core / flux[cal]
        c_pk = c_peak / flux[cal]
    c_conc = c_conc[np.isfinite(c_conc)]
    c_pk = c_pk[np.isfinite(c_pk)]
    info['n_calib'] = int(min(len(c_conc), len(c_pk)))
    if info['n_calib'] < int(min_calib):
        return phantom, core_rel, peak_rel, core_snr, info
    C_ref, P_ref = float(np.median(c_conc)), float(np.median(c_pk))
    info['C_ref'], info['P_ref'] = C_ref, P_ref
    if not (C_ref > 0 and P_ref > 0):
        return phantom, core_rel, peak_rel, core_snr, info
    ci = np.flatnonzero(candidate)
    core, sig = _core_concentration(data, xpix[ci], ypix[ci])
    pk = _peak_excess(data, xpix[ci], ypix[ci], r_peak=r_peak)
    with np.errstate(divide='ignore', invalid='ignore'):
        core_rel[ci] = core / flux[ci] / C_ref
        peak_rel[ci] = pk / flux[ci] / P_ref
        core_snr[ci] = C_ref * flux[ci] / sig
    with np.errstate(invalid='ignore'):
        phantom[ci] = (np.isfinite(core_rel[ci]) & np.isfinite(peak_rel[ci])
                       & np.isfinite(core_snr[ci])
                       & (core_rel[ci] < float(conc_max))
                       & (peak_rel[ci] < float(peak_max))
                       & (core_snr[ci] >= float(snr_min)))
    return phantom, core_rel, peak_rel, core_snr, info


def _filter_extended_emission(catalog, data_i2d_image=None, ww_i2d=None, *,
                              qfit_max=0.2, peak_over_bkg=20.0,
                              star_prom_min=0.0,
                              qfit_snr_k=0.0,
                              star_prom_peak_min=0.0,
                              star_prom_robust_min=0.0,
                              star_prom_robust_conc=0.0,
                              star_prom_robust_conc_snr=5.0,
                              conc_ref_min_n=5,
                              min_prominence=0.0,
                              local_snr_min=5.0, keep_flags=(1,),
                              snr_floor_propagated=False,
                              prop_floor_prom_min=0.0,
                              prop_floor_drop_flags=False,
                              prop_floor_qfit_snr_min=0.0,
                              snr_high_keep=20.0, qfit_high_keep_max=0.4,
                              high_keep_grouped=False,
                              group_qfit=False,
                              qfit_recover_max=None,
                              recover_satstar_guard_arcsec=2.0,
                              recover_prom_gate=True,
                              recover_prom_log_intercept=-0.77,
                              recover_prom_log_slope=5.6,
                              nmatch_confirm=0,
                              nmatch_confirm_qfit_max=0.6,
                              nmatch_confirm_maxpos_mas=0.0,
                              ext_prom_min=0.0,
                              ext_prom_exempt_qfit=0.0,
                              ext_prom_exempt_snr=40.0,
                              ext_prom_exempt_prom_min=2.0,
                              sky_clean_keep=True,
                              sky_clean_max_sky_snr=2.0,
                              sky_clean_prom_min=5.0,
                              sky_clean_snr_min=3.0,
                              sky_clean_local_arcsec=0.0,
                              sky_clean_local_max_err=2.0,
                              err_i2d_image=None,
                              nmatch_confirm_strong=0,
                              low_fit_quality_qfit=0.0,
                              drop_overshoot=True, struct_x=0.0, struct_y=0.0,
                              prev_vetted_skycoord=None,
                              hysteresis_qfit_max=0.0,
                              hysteresis_snr_min=10.0,
                              hysteresis_match_arcsec=0.0,
                              hysteresis_satstar_guard_arcsec=0.0,
                              hysteresis_satstar_skycoord=None,
                              satstar_phantom_veto=True,
                              satstar_phantom_conc_max=0.2,
                              satstar_phantom_peak_max=0.1,
                              satstar_phantom_snr_min=20.0,
                              label=''):
    """First-pass star-vs-extended-emission vetting of a MERGED catalog.

    Keep a source iff it looks like a confident star:
        (qfit <= qfit_max)
        OR (flags in keep_flags)                  # central-saturation real star
        OR (peak_SB > peak_over_bkg * local_bkg)  # bright real star
    AND (local_snr >= local_snr_min where available)
    With ``star_prom_peak_min > 0`` the peak_SB branch also needs
    ``prominence >= star_prom_peak_min`` wherever the data-i2d prominence is
    measured.  With ``star_prom_min > 0``, ``prominence >= star_prom_min``
    (OR, with ``star_prom_robust_min > 0``,
    ``prominence_robust >= star_prom_robust_min``) keeps a source on its own;
    with ``qfit_snr_k > 0`` that keep also needs
    ``qfit <= sqrt(qfit_max**2 + (qfit_snr_k / snr)**2)``, the qfit a point
    source reaches with pixel noise (a non-finite qfit fails it; a non-finite
    or non-positive S/N gets the flat ``qfit_max``).
    ``star_prom_peak_min >= star_prom_min`` reduces the branch to the
    prominence test wherever prominence is measured.
    With ``star_prom_robust_conc > 0`` the robust branch also needs a
    PSF-concentrated core (see the block comment at the branch).
    AND (not model_overshoot, if that column exists and drop_overshoot).

    SATURATED keep: ``replaced_saturated`` / ``is_saturated`` rows are kept
    whatever the gates above say (model==catalog invariant), except rows the
    phantom-satstar veto (``satstar_phantom_veto``, :func:`_satstar_phantom_rows`)
    finds with no data-i2d counterpart; those are dropped.

    SKY-CLEAN keep tier (``sky_clean_keep``, NIRCam path): where the deep-i2d
    LOCAL EMISSION at a source is consistent with the field's dark-sky floor,
    a "star turned from extended emission" is physically impossible, so the
    qfit gate (which conflates blend-degraded real stars with emission knots)
    is replaced by prominence + S/N alone.  See the block comment below.

    PREVIOUS-PHASE keep (``hysteresis_qfit_max > 0``, NIRCam path): a source
    within ``hysteresis_match_arcsec`` of a row of the previous phase's vetted
    catalog (``prev_vetted_skycoord``) is kept while its qfit stays below
    ``hysteresis_qfit_max`` and its S/N (flux / flux_err) stays at or above
    ``hysteresis_snr_min``.  A non-saturated source within
    ``hysteresis_satstar_guard_arcsec`` of an ``is_saturated`` row, or of a
    position in ``hysteresis_satstar_skycoord`` (the merge's satstar rows
    before the in-field duplicate collapse), gets no previous-phase keep
    (0 = no guard).  The overshoot drop, the
    structure-noise prune and the extended-emission prominence gate still
    apply to it.  See the block comment at the keep.

    ``snr_floor_propagated``: the local S/N floor (``local_snr_min``) uses
    flux / flux_err_prop, the uncertainty of the merged flux, in place of
    flux / flux_err, the mean per-frame uncertainty (larger by ~sqrt(nmatch)).
    Catalogs without flux_err_prop keep flux_err.  The sky-clean floor
    (``sky_clean_snr_min``) stays on flux / flux_err: that tier ignores qfit,
    and its threshold was set on the per-frame S/N.  The bright-isolated keep
    (``snr_high_keep``) also stays on flux / flux_err.  flux_err_prop
    propagates the per-frame formal errors as if they were independent, so it
    carries only the frame-to-frame part of the uncertainty.  Error terms
    common to every frame -- the shared background model, the shared
    neighbour model and the shared seed position -- do not average down, and
    they are largest for faint stars on structured background.

    ``prop_floor_prom_min``, ``prop_floor_drop_flags`` and
    ``prop_floor_qfit_snr_min`` (issue #1025; all off by default) act on the
    rows only the propagated floor admits, those the per-frame floor would
    refuse.  Each is a separate rule (see ``prop_floor_guard``): drop a row
    with a finite prominence below ``prop_floor_prom_min``; drop a row whose
    only star-like route is the ``flags`` keep; drop a row with ``qfit * S/N``
    (S/N on flux / flux_err) below ``prop_floor_qfit_snr_min``.  Rows kept by
    ``qfit <= qfit_max`` and rows the per-frame floor admits are never
    dropped.  With all three rules at very large values and none of the tiers
    below re-admitting a row, the per-frame-floor catalogue is reproduced row
    for row.  The guard runs before the multi-frame, sky-clean and hysteresis
    tiers and the satstar force-keep, which can still admit a dropped row on
    their own criteria (the log reports how many are back in the final
    catalogue).  Without ``snr_floor_propagated`` it does nothing, and it does
    not run on the MIRI path (``min_prominence > 0``; the log says so).

    ``peak_SB`` needs a pixel value: pass the merged data i2d image + its WCS to
    sample a 3x3-box max at each source; otherwise the peak-SB criterion is
    skipped.  All thresholds are FIRST-PASS (one cutout) and CLI-tunable.

    Returns the filtered Table (does not write; the caller persists the
    ``_vetted`` file).
    """
    t = catalog
    n = len(t)
    if n == 0:
        return t

    qf = (np.asarray(t['qfit'], dtype=float)
          if 'qfit' in t.colnames else np.full(n, np.inf))
    # The member's own qfit stays the value of the diagnostics that report
    # fit quality (``low_fit_quality``, the prominence exempt).
    qf_own = qf
    if group_qfit and 'qfit_group' in t.colnames and 'qfit' in t.colnames:
        # qfit_group is the per-frame group-aware value (group_qfit.py), which
        # already carries the flux-ratio, flag-8 and overshoot-refit guards.  A
        # merged row without a finite flux_err has no covariance behind its fit
        # and keeps qfit; qfit_group never raises it.
        _qg = np.asarray(t['qfit_group'], dtype=float)
        _ok = np.isfinite(_qg)
        if 'flux_err' in t.colnames:
            _ok &= np.isfinite(np.asarray(t['flux_err'], dtype=float))
        qf = np.where(_ok, np.minimum(_qg, qf_own), qf_own)
        print(f"[{label}] group-aware qfit: {int(np.sum(qf < qf_own))} of {n} "
              f"rows judged on qfit_group", flush=True)
    elif group_qfit:
        # per-frame catalogs written before the switch carry no column; say so
        # rather than letting the run look like a normal opted-in one
        print(f"[{label}] group-aware qfit requested but the catalog has no "
              f"qfit_group column: every row is judged on its own qfit "
              f"(regenerate the per-frame catalogs with "
              f"--manual-ext-group-qfit)", flush=True)
    flg = (np.asarray(t['flags'], dtype=float)
           if 'flags' in t.colnames else np.full(n, np.nan))
    lbk = (np.asarray(t['local_bkg'], dtype=float)
           if 'local_bkg' in t.colnames else np.zeros(n))

    # local S/N: prefer an explicit column, else flux/flux_err
    if 'local_snr' in t.colnames:
        snr = np.asarray(t['local_snr'], dtype=float)
    elif 'flux' in t.colnames and 'flux_err' in t.colnames:
        with np.errstate(divide='ignore', invalid='ignore'):
            snr = (np.asarray(t['flux'], dtype=float)
                   / np.asarray(t['flux_err'], dtype=float))
    elif 'flux_fit' in t.colnames and 'flux_err' in t.colnames:
        with np.errstate(divide='ignore', invalid='ignore'):
            snr = (np.asarray(t['flux_fit'], dtype=float)
                   / np.asarray(t['flux_err'], dtype=float))
    else:
        snr = np.full(n, np.inf)

    # S/N for the FLOORS.  A merged catalog's flux is the mean over nmatch
    # per-frame fits, but its flux_err is the weighted MEAN of the per-frame
    # errors -- one frame's uncertainty.  The uncertainty of the merged flux is
    # flux_err_prop = 1/sqrt(sum 1/sigma_i^2) ~ flux_err/sqrt(nmatch_good)
    # (Brick f182m_merged_o001_indivexp_merged_resbgsub_m6_dao_basic.fits,
    # 506,114 rows: median flux_err/flux_err_prop 3.16, median
    # sqrt(nmatch_good) 3.16, median sqrt(nmatch) 3.74),
    # so a per-frame S/N floor of 5 is a ~5*sqrt(nmatch) floor on the measured
    # flux: on the dark reference field it removed injected stars up to
    # S/N_true ~20 in m2-m4.  The bright-isolated keep stays on the per-frame
    # S/N (its qfit partner is itself a per-frame mean), and so does
    # the sky-clean floor below (that tier ignores qfit; moving its S/N 3 floor
    # onto flux_err_prop admits per-frame S/N ~1 fits).
    snr_floor = snr
    if (snr_floor_propagated and 'local_snr' not in t.colnames
            and 'flux' in t.colnames and 'flux_err_prop' in t.colnames):
        _fep = np.asarray(t['flux_err_prop'], dtype=float)
        with np.errstate(divide='ignore', invalid='ignore'):
            _snr_prop = np.asarray(t['flux'], dtype=float) / _fep
        snr_floor = np.where(np.isfinite(_snr_prop) & (_fep > 0), _snr_prop, snr)

    # peak surface brightness (3x3 box max) AND annulus-MAD PROMINENCE from the
    # data i2d, if provided.  Prominence = (core peak r<1.5) - (median in a
    # 4-10px annulus) over the annulus MAD: it measures whether the "star" rises
    # above the LOCAL EMISSION, which is the single robust discriminator on the
    # DEEP coadd (validated: hand-selected real F770W stars median ~126, 10th
    # pct ~40; false emission sources ~1-3).  This is the MERGED-catalog cut --
    # measured ONCE at each final source position, so it is immune to the
    # per-frame fit-position scatter that let false sources survive the
    # per-frame cut and get re-unioned by the merge.
    # RECOVER tier needs the data-i2d PROMINENCE (rise above local emission) to
    # tell a crowded real star (high prominence) from an extended-emission ridge
    # knot (low prominence -- it sits IN the bright ridge).  qfit alone CANNOT:
    # qfit 0.2-0.5 means "crowded real star" in a dense star field but "emission
    # knot" on bright nebulosity (verified pillar_head: 1 real star prominence
    # 7.4 vs 8 emission knots prominence <=2.4).  Prominence is computed for ALL
    # sources (when a data_i2d is supplied) and PERSISTED on the catalog as the
    # 'prominence' column -- a universally-useful star-vs-emission / quality metric.
    _qrec = qfit_max if qfit_recover_max is None else float(qfit_recover_max)
    _recover_on = (_qrec > qfit_max) and (min_prominence <= 0)
    peaksb = np.full(n, np.nan, dtype=float)
    prominence = np.full(n, np.nan, dtype=float)
    # neighbour-robust prominence (25th-pct floor, lower-half MAD) for the
    # star keep; computed whatever MIRI_DAOPHOT_PROM_ROBUST selects for
    # 'prominence'
    prominence_robust = np.full(n, np.nan, dtype=float)
    # robust LOCAL EMISSION floor: 25th percentile of the same 4-10px annulus.
    # The low percentile resists stellar-wing / neighbour contamination (in a
    # dense clump the annulus median is pulled up by PSF wings, but the darkest
    # quartile still samples the true inter-star sky), so it measures the
    # DIFFUSE emission level at the source, not the crowding.
    ann_floor = np.full(n, np.nan, dtype=float)
    # median i2d ERR over the same annulus (the LOCAL sky-clean test's noise unit)
    ann_err = np.full(n, np.nan, dtype=float)
    # pixel positions on the data i2d; None when there is no data i2d
    xx = yy = None
    # the brightest pixel of the 7x7 box on the data_i2d lies within 1 px of
    # the fitted position (read by the prominence-floor exemption below)
    local_peak = np.zeros(n, dtype=bool)
    if data_i2d_image is not None and ww_i2d is not None and 'skycoord' in t.colnames:
        from astropy.coordinates import SkyCoord
        sc = t['skycoord']
        if not isinstance(sc, SkyCoord):
            sc = SkyCoord(sc)
        xx, yy = ww_i2d.world_to_pixel(sc)
        ny, nx = data_i2d_image.shape
        _H = 10
        _yo, _xo = np.mgrid[-_H:_H + 1, -_H:_H + 1]
        _rr = np.hypot(_xo, _yo)
        _cm = _rr < 1.5
        _am = (_rr >= 4) & (_rr <= _H)
        _prom_robust = bool(int(os.environ.get('MIRI_DAOPHOT_PROM_ROBUST', 0)))
        for i in range(n):
            if not (np.isfinite(xx[i]) and np.isfinite(yy[i])):
                continue
            ix, iy = int(round(float(xx[i]))), int(round(float(yy[i])))
            ylo, yhi = max(0, iy - 1), min(ny, iy + 2)
            xlo, xhi = max(0, ix - 1), min(nx, ix + 2)
            if ylo < yhi and xlo < xhi:
                box = data_i2d_image[ylo:yhi, xlo:xhi]
                if np.any(np.isfinite(box)):
                    peaksb[i] = float(np.nanmax(box))
            if _H <= ix < nx - _H and _H <= iy < ny - _H:
                st = data_i2d_image[iy - _H:iy + _H + 1, ix - _H:ix + _H + 1]
                core = np.nanmax(st[_cm])
                _box7 = st[_H - 3:_H + 4, _H - 3:_H + 4]
                if np.isfinite(core):
                    local_peak[i] = core >= np.nanmax(_box7)
                ann = st[_am]
                annf = ann[np.isfinite(ann)]
                if annf.size >= 10:
                    ann_floor[i] = np.percentile(annf, 25)
                    if err_i2d_image is not None:
                        _ea = err_i2d_image[iy - _H:iy + _H + 1, ix - _H:ix + _H + 1][_am]
                        _ea = _ea[np.isfinite(_ea) & (_ea > 0)]
                        if _ea.size >= 10:
                            ann_err[i] = np.median(_ea)
                if annf.size >= 10 and np.isfinite(core):
                    if _prom_robust:
                        # neighbour-robust: 25th-pct emission FLOOR + lower-half
                        # spread, immune to a bright neighbour inflating the MAD
                        # (cloudc faint stars on emission).  See _manual_phot_pass.
                        bg = np.percentile(annf, 25)
                        lower = annf[annf <= np.median(annf)]
                        spread = (1.4826 * np.median(np.abs(lower - np.median(lower)))
                                  if lower.size > 5 else np.std(annf))
                    else:
                        bg = np.median(annf)
                        spread = 1.4826 * np.median(np.abs(annf - bg))
                    if np.isfinite(bg) and spread > 0:
                        prominence[i] = (core - bg) / spread
                    _rbg = np.percentile(annf, 25)
                    _low = annf[annf <= np.median(annf)]
                    _rsp = (1.4826 * np.median(np.abs(_low - np.median(_low)))
                            if _low.size > 5 else np.std(annf))
                    if np.isfinite(_rbg) and _rsp > 0:
                        prominence_robust[i] = (core - _rbg) / _rsp

    # Persist the data_i2d quality metrics on the catalog so every downstream
    # cut is reproducible.  'prominence' = (core peak - annulus median)/annulus
    # MAD on the data_i2d (rise above local emission; star-vs-emission); 'peak_sb'
    # = 3x3-box peak surface brightness.  NaN where no data_i2d / off the i2d.
    t['prominence'] = prominence
    t['prominence_robust'] = prominence_robust
    t['peak_sb'] = peaksb

    # BRIGHT-ISOLATED keep (Mechanism 2): a real bright star whose qfit sits just
    # above qfit_max (e.g. sickle F480M star3: flux 6381, S/N 201, qfit 0.282,
    # peakSB only 16.8x bkg -> failed BOTH qfit and peakSB) was vetted out and
    # left strong in the residual.  A high-S/N source that is fit as a SINGLETON
    # (group_size==1, so flux_err -- hence S/N -- is NOT inflated by joint-fit
    # covariance degeneracy) with a still-PSF-like qfit (< qfit_high_keep_max) is
    # a confident star.  Extended-emission knots have BAD qfit (>~0.5, poor PSF
    # match), so this cannot re-admit emission; the group_size==1 gate keeps the
    # S/N trustworthy (a degenerate group inflates flux_err -> low fake S/N).
    #
    # ``high_keep_grouped`` (manual_ext_high_keep_grouped, default True) drops
    # the group_size==1 requirement.  The gate guards against joint-fit
    # covariance inflating flux_err; an inflated flux_err lowers S/N, which can
    # only make a row fail S/N >= snr_high_keep, so it gives no protection
    # against a false keep.  With grouped fitting on by default every member of a 0.75-2 FWHM pair
    # has group_size >= 2, and the gate dropped the members main kept here:
    # o105 30" cutout, full grouped chain, F480M m7 merged raw rows that pass
    # S/N >= 20 and qfit < 0.4 but were vetted out: 144, all group_size > 1,
    # 94 of them at main's vetted positions (0 such rows in main).  A NaN
    # flux_err (no covariance) still gives NaN S/N and no keep.
    gsz = (np.asarray(t['group_size'], dtype=float)
           if 'group_size' in t.colnames else np.ones(n))
    bright_isolated = (
        np.isfinite(snr) & (snr >= snr_high_keep)
        & np.isfinite(qf) & (qf < qfit_high_keep_max)
        & ((gsz <= 1) | bool(high_keep_grouped))
    )
    # BRIGHT-STAR branch.  peak_SB > peak_over_bkg * local_bkg needs
    # local_bkg > 0, but local_bkg is fit on BACKGROUND-SUBTRACTED frames, so
    # it scatters about zero and its sign decides the branch (W51 F187N m6:
    # local_bkg > 0 for 61% of S/N 5-8 sources).  On continuum-confirmed
    # F187N labels (a Pa-alpha knot has no F182M/F210M counterpart) the branch
    # does not separate stars from emission: in W51 its admitted and rejected
    # S/N 5-17 qfit-failing sources have the same purity (0.45 vs 0.48).
    # The same-image prominence (rise above the local annulus, in annulus-MAD
    # units) does separate them (prominence >= 5: 0.67 vs 0.24 in W51, 0.89 vs
    # 0.52 in Sgr B2).  On a full-field Brick F182M m6 replay, the rate at
    # which an independent visit (F200W) confirms a kept source, relative to
    # kept sources of the same flux, rises smoothly with prominence: 0.18 at
    # 2-3, 0.27 at 3-4, 0.40 at 4-5, 0.68 at 6-7, 0.94 at 8.5-10, > 1.1 above
    # 10.  So prominence enters twice:
    #   star_prom_peak_min > 0: the peak_SB branch also needs prominence >=
    #     this.  On the Brick replay the peak_SB-kept sources a guard of 4
    #     drops (16,809 of 377,837) are confirmed at 0.12 (prominence 1-2),
    #     0.26 (2-3) and 0.36 (3-4) of the rate of kept stars of the same
    #     flux; a guard of 5 would also drop the 4-5 band, confirmed at 0.52.
    #   star_prom_min > 0: prominence >= this keeps a source on its own,
    #     whatever the sign of local_bkg (Brick: the sources this adds at 7-10
    #     are confirmed at 0.72 of the rate of kept stars, 1.07 at 10-20).
    # Sources without a measured prominence (no data_i2d, within 10 px of the
    # i2d edge) keep the plain peak_SB test.
    # In a crowded field the annulus holds neighbours' PSF wings, which inflate
    # the annulus MAD: real faint stars in the superdense reference field (NSC,
    # F212N) read prominence 1.3-3.5 and were dropped.  star_prom_robust_min > 0
    # also admits prominence_robust (25th-percentile annulus floor, lower-half
    # MAD) >= star_prom_robust_min.  It is off by default: on the full-field
    # Brick F182M replay the 21,540 sources it adds at robust >= 8 (with
    # star_prom_min 5) are confirmed at 0.10 of the rate of kept stars, and on
    # the F187N continuum labels the prominence_robust 6-10 band has purity
    # 0.30-0.43.  On a narrow filament its floor reads the filament's dark
    # sides (_auto_star_prom_robust_min, used for --manual-ext-star-prom-robust-min
    # < 0, turns it off on extended-emission targets).
    _peak_branch = np.isfinite(peaksb) & (lbk > 0) & (peaksb > peak_over_bkg * lbk)
    _q_refused = None
    if star_prom_peak_min > 0:
        _peak_branch = _peak_branch & ~(np.isfinite(prominence)
                                        & (prominence < float(star_prom_peak_min)))
    if star_prom_min > 0:
        _has_prom = np.isfinite(prominence)
        _prom_ok = prominence >= float(star_prom_min)
        if star_prom_robust_min > 0:
            _rob_ok = prominence_robust >= float(star_prom_robust_min)
            # CONCENTRATION guard on the robust branch.  Next to a bright star
            # the 25th-percentile annulus floor reads the dark side of the
            # star's wing, so a fit to a bump in the wing (PSF mismatch) reads
            # a high robust prominence at a low plain prominence.  Such a fit
            # takes flux from the neighbour's wing: its flux is not
            # concentrated in the core like a PSF, and the residual core is
            # over-subtracted.  Sgr B2 reference field (F187N, fix stack, no
            # injections): of 48 sources with residual core matched-filter
            # S/N < -7, 26 sit at prominence < 5 (robust median 13.5, F212N
            # counterpart rate about half that of real stars at the same S/N).
            # concentration = (core / flux) / median(core / flux of prominence
            # >= 10, flags == 0 sources) [_core_concentration]; the branch
            # refuses a source at concentration < star_prom_robust_conc whose
            # core deficit (C_ref * flux - core) / sigma exceeds
            # star_prom_robust_conc_snr.  At 0.6 / 5 on the reference fields
            # (prominence < 5 sources): Sgr B2 refuses 14 of 26 over-subtracted
            # sources and none of 7 injected stars or 120 well-subtracted
            # sources; the superdense field (NSC) none of 13 injected stars;
            # the dark field (Brick) 7 of 10 over-subtracted, none of 7
            # injected.  Fewer than conc_ref_min_n calibration sources turns
            # the guard off.
            if (star_prom_robust_conc > 0 and xx is not None
                    and 'flux' in t.colnames):
                _flux = np.asarray(t['flux'], dtype=float)
                _core, _csig = _core_concentration(
                    data_i2d_image, np.asarray(xx, dtype=float),
                    np.asarray(yy, dtype=float))
                with np.errstate(divide='ignore', invalid='ignore'):
                    _conc = _core / _flux
                _cal = (np.isfinite(_conc) & (_flux > 0)
                        & np.isfinite(prominence) & (prominence >= 10)
                        & ((flg == 0) | ~np.isfinite(flg)))
                if int(_cal.sum()) >= int(conc_ref_min_n):
                    _cref = float(np.median(_conc[_cal]))
                    concentration = _conc / _cref
                    t['core_concentration'] = concentration
                    with np.errstate(divide='ignore', invalid='ignore'):
                        _deficit = (_cref * _flux - _core) / _csig
                    _diffuse = ((concentration < float(star_prom_robust_conc))
                                & (_deficit > float(star_prom_robust_conc_snr)))
                    _n_conc = int(np.sum(_has_prom & ~_prom_ok & _rob_ok & _diffuse))
                    _rob_ok = _rob_ok & ~_diffuse
                    print(f"[{label}] robust-prominence concentration guard: "
                          f"C_ref {_cref:.3g} from {int(_cal.sum())} source(s); "
                          f"refused {_n_conc} source(s) at core concentration < "
                          f"{star_prom_robust_conc:g} x C_ref (deficit > "
                          f"{star_prom_robust_conc_snr:g} sigma)", flush=True)
                else:
                    print(f"[{label}] robust-prominence concentration guard off: "
                          f"{int(_cal.sum())} calibration source(s) < "
                          f"{int(conc_ref_min_n)}", flush=True)
            _prom_ok = _prom_ok | _rob_ok
        if qfit_snr_k > 0:
            # PIXEL-NOISE qfit bound on the prominence keep.  qfit =
            # sum|resid|/flux of a perfect PSF fit is ~c/(S/N) from pixel noise
            # alone (Brick F182M dark-sky stars, selected without qfit: c ~ 3.4
            # median, 4.3 at the 90th percentile), so a point source sits at
            # qfit <= sqrt(qfit_max^2 + (k/S/N)^2) with k ~ 5.  Prominence
            # alone also admits fits whose qfit is far above that: a fit on a
            # bright star's wing or ring, a blend, an emission knot.  Full-field
            # m6 replays of this keep at prominence >= 7: the sources it adds
            # with k_eff = S/N * sqrt(qfit^2 - qfit_max^2) in 4.5-5 / 5-5.5 /
            # 8-12 match the independent-visit F200W catalog (Brick F182M) at
            # 0.53 / 0.28 / 0.03 of the chance-corrected rate of kept stars of
            # the same flux, against 1.02 at k_eff <= 3.
            _qbound = np.full(n, float(qfit_max))
            _sok = np.isfinite(snr) & (snr > 0)
            _qbound[_sok] = np.hypot(float(qfit_max), float(qfit_snr_k) / snr[_sok])
            _q_ok = np.isfinite(qf) & (qf <= _qbound)
            _q_refused = _has_prom & _prom_ok & ~_q_ok
            _prom_ok = _prom_ok & _q_ok
            print(f"[{label}] prominence keep: qfit noise bound refuses "
                  f"{int(_q_refused.sum())} source(s) with qfit > "
                  f"sqrt({qfit_max:g}^2 + ({qfit_snr_k:g}/S/N)^2)", flush=True)
        _peak_branch = _peak_branch | (_has_prom & _prom_ok)
    # star-like routes other than the flags keep, kept apart for the
    # propagated-floor guard (prop_floor_drop_flags)
    star_like_noflags = (qf <= qfit_max) | _peak_branch | bright_isolated
    star_like = (
        (qf <= qfit_max)
        | np.isin(flg, np.asarray(keep_flags, dtype=float))
        | _peak_branch
        | bright_isolated
    )
    # RECOVER tier (opt-in: qfit_recover_max > qfit_max; NIRCam only).  A real
    # star whose fit is degraded by neighbour blending sits at
    # qfit_max < qfit <= ~0.5 with good S/N -- the strict qfit<=qfit_max cut
    # deletes ~24k such real stars in crowded Arches F212N (dropped-real median
    # qfit 0.30, S/N 14.6) while diffraction spikes / emission knots sit at
    # qfit>0.5 (median 0.52).  Admit them to star_like so they are CATALOGUED
    # (=> in the model => SUBTRACTED; the "cataloged implies subtracted"
    # invariant is preserved, no floating unsubtracted source) and re-fit each
    # later phase.  Gated by: (a) the qfit ceiling, (b) the S/N floor (applied
    # below via snr_ok in _emission_keep_nircam -- recovered sources are NOT
    # qfit_confident, so they must clear local_snr_min), (c) NOT on a
    # saturated-star spike.  The per-frame _filter_satstar_artifacts already
    # drops wing/spike-dominated fits; this is the merged-level satstar-
    # proximity backstop (a recovered source within guard arcsec of a catalog
    # saturated star is rejected).  Default (qfit_recover_max None/<=qfit_max)
    # is a NO-OP -> behaviour byte-identical to before.
    # saturated-star proximity guard, shared by the RECOVER and SKY-CLEAN keep
    # tiers (both admit qfit>qfit_max sources, so both must refuse candidates
    # sitting in a satstar's wing/diffraction-spike zone).
    near_satstar = np.zeros(n, dtype=bool)
    if ((_recover_on or sky_clean_keep)
            and 'is_saturated' in t.colnames and 'skycoord' in t.colnames):
        _iss = t['is_saturated']
        _iss = np.asarray(_iss.filled(False) if hasattr(_iss, 'filled') else _iss,
                          dtype=bool)
        if _iss.any():
            from astropy.coordinates import SkyCoord
            import astropy.units as _u
            _sc = t['skycoord']
            if not isinstance(_sc, SkyCoord):
                _sc = SkyCoord(_sc)
            _, _sep, _ = _sc.match_to_catalog_sky(_sc[_iss])
            near_satstar = _sep < (float(recover_satstar_guard_arcsec) * _u.arcsec)
    if _recover_on:
        # PROMINENCE gate is MANDATORY for recover: a recovered source MUST rise
        # above the local annulus (be a point source, not a bump on a continuous
        # emission ridge).  The threshold is a SLOPED line in (qfit, log10 prom):
        #     log10(prominence) >= recover_prom_log_intercept
        #                          + recover_prom_log_slope * qfit
        # i.e. the prominence floor RISES with qfit -- a well-fit source (low
        # qfit) is trusted at lower prominence; a poorly-fit one (high qfit) must
        # be more prominent to not be emission.  Fit on labelled sickle + W51
        # cutouts (low_background=real; pillar_head + W51 darkfilament F480M/F187N
        # =emission, 69 real / 142 emission): the sloped line keeps 63/69 real at
        # 5/142 emission, vs a flat prom>=5 keeping 52/69 at 12/142.  The steep
        # slope reflects that high-qfit recovery is unsafe on emission fields
        # (emission reaches high prominence there).  Params are CLI-tunable.  NaN
        # prominence (no data_i2d / off-edge) -> NOT recovered (safe).  Without
        # this, on bright extended emission the qfit<=0.5 gate admits emission
        # knots as false "stars" (pillar_head: 8 ridge knots vs 1 real star).
        if not recover_prom_gate:
            _prom_ok = np.ones(n, dtype=bool)   # gate disabled (unit tests / opt-out)
        else:
            with np.errstate(invalid='ignore'):
                _logp = np.log10(np.where(prominence > 0, prominence, np.nan))
                _thr = (float(recover_prom_log_intercept)
                        + float(recover_prom_log_slope) * qf)
                _prom_ok = np.isfinite(_logp) & (_logp >= _thr)
        recovered = ((qf > qfit_max) & (qf <= _qrec) & ~near_satstar & _prom_ok)
        star_like = star_like | recovered
        star_like_noflags = star_like_noflags | recovered
        _n_qfit = int(((qf > qfit_max) & (qf <= _qrec) & ~near_satstar).sum())
        print(f"[{label}] recover tier: +{int(recovered.sum())} star-like "
              f"(qfit in ({qfit_max:g},{_qrec:g}], S/N>={local_snr_min:g}, "
              f"log10(prom)>={recover_prom_log_intercept:g}+"
              f"{recover_prom_log_slope:g}*qfit, not within "
              f"{recover_satstar_guard_arcsec:g}\" of a satstar); prominence gate "
              f"rejected {_n_qfit - int(recovered.sum())} emission/low-prominence "
              f"candidate(s)", flush=True)
    # MIRI and NIRCam use DIFFERENT keep-logics (see _emission_keep_miri /
    # _emission_keep_nircam).  min_prominence>0 selects the MIRI path.
    _guard_dropped = None
    if min_prominence > 0:
        if prop_floor_prom_min > 0 or prop_floor_drop_flags or prop_floor_qfit_snr_min > 0:
            print(f"[{label}] propagated-floor guard: not applied on the MIRI "
                  f"prominence path", flush=True)
        # MIRI: the deep-i2d PROMINENCE is the clean discriminator (real F770W
        # stars >=40, false emission <5), so use it ALONE.  The NIRCam-tuned
        # star_like (qfit/peakSB) + snr cuts REJECT bright real MIRI stars that
        # sit on extended emission (peakSB/local_bkg < 20 because the emission
        # raises local_bkg; qfit > 0.2 for bright/saturated) -- they dropped 10
        # of 36 hand-selected real stars.  Keep = prominent enough on THIS obs's
        # data_i2d AND not a runaway-overshoot model.  OFF-I2D SOURCES ARE
        # DROPPED: this vetting runs per-obs against one obs's data_i2d, so an
        # off-i2d source belongs to a different obs's footprint and will be
        # vetted (and kept) by that obs's own run -- keeping it here would carry
        # it through UNVETTED (that was the 74%-false o001-footprint leak when a
        # single all-obs vetting saw only o002's i2d).  The per-obs vetted
        # catalogs are then vstack-combined downstream into the un-tokened
        # all-obs catalog, each footprint cleaned by its own data_i2d.
        keep = _emission_keep_miri(prominence, min_prominence)
        n_prom = int(np.sum(np.isfinite(prominence) & (prominence < min_prominence)))
        n_off = int(np.sum(~np.isfinite(prominence)))
        print(f"[{label}] MIRI prominence gate: kept prominence>={min_prominence:g} on "
              f"this obs i2d (dropped {n_prom} false + {n_off} off-i2d/other-obs); "
              f"star_like/snr BYPASSED; per-obs vetted -> combined downstream", flush=True)
    else:
        # qfit-confident sources are kept regardless of the formal flux/flux_err
        # S/N (inflated to ~0 by group-fit covariance degeneracy for close pairs
        # -- see _emission_keep_nircam): a well-fit star must never be dropped
        # from the vetted catalog/residual on a broken uncertainty.
        # With group_qfit this bypass reads the group-aware qf, so a grouped
        # faint member whose qfit_group <= qfit_max skips the local_snr_min
        # floor (see the limits in group_qfit.py).
        keep = _emission_keep_nircam(star_like, snr_floor, local_snr_min,
                                     qfit_confident=(qf <= qfit_max))
        # PROPAGATED-FLOOR GUARD (#1025).  Rows the per-frame floor would have
        # refused and the propagated floor admits are the only candidates, so
        # the per-frame-floor catalogue is untouched.  Runs before the tiers
        # below, which admit on their own criteria.
        if (snr_floor is not snr
                and (prop_floor_prom_min > 0 or prop_floor_drop_flags
                     or prop_floor_qfit_snr_min > 0)):
            keep_pf = _emission_keep_nircam(star_like, snr, local_snr_min,
                                            qfit_confident=(qf <= qfit_max))
            _flags_only = (np.isin(flg, np.asarray(keep_flags, dtype=float))
                           & ~star_like_noflags)
            _drop, _gc = prop_floor_guard_drop(
                keep & ~keep_pf, flags_only=_flags_only, prominence=prominence,
                qf=qf, snr_per_frame=snr, prom_min=float(prop_floor_prom_min),
                drop_flags=bool(prop_floor_drop_flags),
                qfit_snr_min=float(prop_floor_qfit_snr_min))
            keep = keep & ~_drop
            _guard_dropped = _drop
            # the per-rule counts overlap; 'dropped' is their union
            print(f"[{label}] propagated-floor guard: {_gc['dropped']} of "
                  f"{_gc['prop_only']} propagated-only row(s) dropped "
                  f"(rules overlap: flags-only route {_gc['flags']}, "
                  f"prominence<{prop_floor_prom_min:g} {_gc['prominence']} "
                  f"of which {_gc['prominence_only']} outside the flags rule, "
                  f"qfit*S/N<{prop_floor_qfit_snr_min:g} {_gc['qfit_snr']} "
                  f"of which {_gc['qfit_snr_only']} outside the other two)",
                  flush=True)

    # MULTI-FRAME CONFIRMATION keep (Hosek ndet-style; opt-in, nmatch_confirm>0).
    # A source detected in >= nmatch_confirm exposures with a still-plausible qfit
    # is real -- the per-vetting qfit/snr cuts drop faint stars that DO repeat
    # across dithers (Arches F212N: we DETECT 68% of Hosek but the first vetting
    # drops faint detections 0.64 -> 0.42; nmatch>=3 recovers to 0.58).
    # SCOPE: this is a STAR-FIELD tool.  Extended emission is fixed on-sky, so an
    # emission-knot daofind bump ALSO repeats across dithers AND has a stable
    # centroid -- the nmatch_confirm_maxpos_mas position guard does NOT reject it
    # (verified on W51 dark filament: +110 admitted sources have prominence ~0.9,
    # posscatter ~0 mas).  So on emission-dominated fields this re-admits emission
    # and should be left OFF (its default) or given a real emission discriminator.
    # On star-dominated fields (Arches) it is a large clean win.  The position
    # guard only helps against genuinely position-unstable spurious (cosmic-ray /
    # noise coincidences), not fixed emission.  overshoot + struct-noise prune
    # below still apply.  Default off.
    # TIERED multi-frame keep:
    #   NORMAL tier:  nmatch>=nmatch_confirm AND qfit<=nmatch_confirm_qfit_max
    #   STRONG tier:  nmatch>=nmatch_confirm_strong (opt-in, >0) keeps ANY qfit --
    #     a source at a FIXED sky position in many frames is real regardless of how
    #     well the PSF fits it; on structured emission a faint real star fits poorly
    #     (qfit~1) but repeats, so the strong tier recovers it.  Trade-off: its FLUX
    #     is unreliable -> flagged low_fit_quality so photometry users can cut it
    #     while astrometry/completeness users keep it.  Default off (strong=0).
    # The position guard (if set) applies to BOTH tiers.
    if (nmatch_confirm > 0 or nmatch_confirm_strong > 0) and 'nmatch' in t.colnames:
        _nm = t['nmatch']
        _nm = np.asarray(_nm.filled(0) if hasattr(_nm, 'filled') else _nm, dtype=float)
        _fin = np.isfinite(_nm)
        # NORMAL tier only when explicitly enabled (nmatch_confirm>0); otherwise
        # empty so nmatch_confirm==0 does NOT admit every source via `_nm >= 0`.
        mf_normal = (_fin & (_nm >= nmatch_confirm) & (qf <= nmatch_confirm_qfit_max)
                     if nmatch_confirm > 0 else np.zeros(len(t), bool))
        mf_strong = (_fin & (_nm >= nmatch_confirm_strong)
                     if nmatch_confirm_strong > 0 else np.zeros(len(t), bool))
        mf = mf_normal | mf_strong
        if (nmatch_confirm_maxpos_mas > 0 and 'std_ra' in t.colnames
                and 'std_dec' in t.colnames):
            _sr = np.asarray(t['std_ra'], dtype=float)
            _sd = np.asarray(t['std_dec'], dtype=float)
            _posmas = np.hypot(_sr, _sd) * 3.6e6
            mf = mf & np.isfinite(_posmas) & (_posmas <= nmatch_confirm_maxpos_mas)
        _n_mf = int(np.sum(mf & ~keep))
        _n_strong = int(np.sum(mf_strong & ~mf_normal & mf & ~keep))
        keep = keep | mf
        _normal_txt = (f"nmatch>={nmatch_confirm:g}, qfit<={nmatch_confirm_qfit_max:g}"
                       if nmatch_confirm > 0 else "normal tier off")
        print(f"[{label}] multi-frame keep: +{_n_mf} ({_normal_txt}"
              f"{(', +strong nmatch>=%g any-qfit=%d' % (nmatch_confirm_strong, _n_strong)) if nmatch_confirm_strong > 0 else ''}"
              f"{(', posscatter<=%gmas' % nmatch_confirm_maxpos_mas) if nmatch_confirm_maxpos_mas > 0 else ''})",
              flush=True)

    # SKY-CLEAN keep tier (user 2026-07-09, Brick F182M selected-stars test bed):
    # the qfit gate exists to reject extended-emission knots masquerading as
    # stars, but qfit is ALSO degraded by neighbour blending -- in the Brick's
    # zero-background extinction-wall clump it deleted 7/15 detected real stars
    # (qfit 0.36-1.09, S/N 3.6-9.3, prominence 16-48 on the deep i2d) where NO
    # emission exists to be mistaken for a star.  The two cases are separable
    # PER SOURCE by the measured local emission level: compare the robust
    # annulus floor (25th pct, wing-resistant -- see ann_floor above) to the
    # field's DARK-SKY reference (5th pct of the i2d, scatter from the darkest
    # quartile; a LOW percentile so that on emission-dominated fields the
    # reference is the darkest lanes, not the median emission).  Where the
    # floor is consistent with dark sky (<= sky_clean_max_sky_snr sigma above
    # it), "emission turned into a star" is physically impossible, so keep on
    # prominence + S/N alone and ignore qfit: a >= sky_clean_prom_min rise
    # over the annulus MAD on the DEEP coadd with a >= sky_clean_snr_min fit
    # S/N is a real point source there.  Where the floor is elevated (real
    # nebulosity), this tier is inert and the conservative gates above stand
    # unchanged -- this is the per-source deep-vs-conservative switch that the
    # whole-target _is_extended_emission flag cannot provide.  Satstar
    # proximity is excluded (spike knots on dark sky are prominent + bad-qfit,
    # exactly this tier's admit pattern).  The overshoot drop below still
    # applies (inflated fits are never admitted).  MIRI (min_prominence>0)
    # keeps its prominence-alone path.  Thresholds are FIRST-PASS (Brick
    # clump) and CLI-tunable; disable with --manual-no-sky-clean-keep.
    if (sky_clean_keep and min_prominence <= 0
            and data_i2d_image is not None and np.any(np.isfinite(ann_floor))):
        _fin = data_i2d_image[np.isfinite(data_i2d_image)]
        if _fin.size > 4_000_000:
            _fin = _fin[::_fin.size // 4_000_000]
        _sky_ref = np.percentile(_fin, 5)
        _dark = _fin[_fin <= np.percentile(_fin, 25)]
        _sky_sig = 1.4826 * np.median(np.abs(_dark - np.median(_dark)))
        if np.isfinite(_sky_sig) and _sky_sig > 0:
            with np.errstate(invalid='ignore'):
                _emiss_snr = (ann_floor - _sky_ref) / _sky_sig
            sky_clean = np.isfinite(_emiss_snr) & (_emiss_snr <= sky_clean_max_sky_snr)
            _n_global = int(sky_clean.sum())
            # LOCAL reference (sky_clean_local_arcsec > 0): the global 5th
            # percentile is the darkest lane of the whole mosaic, so outside a
            # dark cloud every source reads "on emission" -- including a
            # smooth bright plateau, which cannot be turned into a star any
            # more than dark sky can.  What can is STRUCTURE: compare the
            # annulus floor to the 5th percentile of the surrounding
            # ~sky_clean_local_arcsec tile, in units of the i2d ERR
            # (sky_clean_local_max_err; the global test above is in dark-sky
            # sigma, a different unit, so the two have separate thresholds).
            # Gaussian pixel noise gives p25 - p5 = 0.97 sigma; the Brick dark
            # cloud reads 0.8 ERR, so there ERR ~ 1.2x the pixel scatter and
            # the default 2 ERR is ~ 2.4 sigma of pixel scatter.  A source on
            # a filament or in PSF-scale emission structure sits several ERR
            # above its tile's darkest pixels (W51 F187N tile p25-p5 ~ 9 ERR,
            # Sgr A* crowding ~ 13 ERR).  OR-ed with the global test, so a
            # source clean by the global reference stays clean.
            # local_structure_snr is written whenever this tier runs (NaN
            # where the local test does not), so the vetted schema is fixed.
            _struct_snr = np.full(n, np.nan)
            if sky_clean_local_arcsec > 0 and err_i2d_image is None:
                print(f"[{label}] sky-clean local reference: no i2d ERR plane, "
                      f"local test skipped (global dark-sky test only)", flush=True)
            if (sky_clean_local_arcsec > 0 and err_i2d_image is not None
                    and xx is not None):
                _pixas = float(np.sqrt(np.abs(np.linalg.det(
                    ww_i2d.pixel_scale_matrix))) * 3600.0)
                _tile = max(16, int(round(float(sky_clean_local_arcsec) / _pixas)))
                _p5_loc = _tile_percentile_at(data_i2d_image, np.asarray(xx, float),
                                              np.asarray(yy, float), _tile, 5.0)
                with np.errstate(invalid='ignore', divide='ignore'):
                    _struct_snr = (ann_floor - _p5_loc) / ann_err
                _local_clean = np.isfinite(_struct_snr) & (_struct_snr <= sky_clean_local_max_err)
                sky_clean = sky_clean | _local_clean
                print(f"[{label}] sky-clean local reference ({_tile} px tiles, floor - "
                      f"tile p5 <= {sky_clean_local_max_err:g} ERR): {_n_global} clean "
                      f"by the global reference -> {int(sky_clean.sum())} with the "
                      f"local one", flush=True)
            _sc_keep = (sky_clean
                        & np.isfinite(prominence) & (prominence >= sky_clean_prom_min)
                        & np.isfinite(snr) & (snr >= sky_clean_snr_min)
                        & ~near_satstar)
            t['local_emission_snr'] = _emiss_snr
            t['local_structure_snr'] = _struct_snr
            t['sky_clean'] = sky_clean
            _n_sc = int(np.sum(_sc_keep & ~keep))
            keep = keep | _sc_keep
            print(f"[{label}] sky-clean keep: +{_n_sc} on emission-free sky "
                  f"(local floor <= {sky_clean_max_sky_snr:g} sky-sigma over "
                  f"dark-sky ref {_sky_ref:.3g}+/-{_sky_sig:.3g}, prominence >= "
                  f"{sky_clean_prom_min:g}, S/N >= {sky_clean_snr_min:g}, "
                  f"qfit ignored; {int(sky_clean.sum())}/{n} sources on clean sky)",
                  flush=True)

    # PREVIOUS-PHASE (HYSTERESIS) keep.  Each phase re-vets its merged catalog
    # from scratch, so a star whose qfit or S/N sits near a branch threshold
    # flips in and out between phases: kept at phase K (and subtracted), it
    # is refitted at K+1, a small qfit change drops it, and the K+1 residual
    # shows the whole star again.  On the reference cutouts (cr01 runs, 11
    # seeds x 4 fields, m2..m7) 398 stars were vetted at K and vetted out at
    # K+1; 229 left a star-like residual.  The only keep branch they passed
    # at K was the bright-isolated keep for 142 (superdense F212N: median
    # qfit 0.37 at K, 0.42 at K+1, across its 0.4 cap), qfit <= qfit_max for
    # 55 and flags==1 for 53.  Requiring qfit < 0.6 and S/N >= 10 at K+1
    # keeps 181 of the 398, 137 of them star-like residuals; the other 44
    # are bright (median S/N 53) stars whose residual did not read as a
    # star.  The tier only
    # re-admits a source the previous phase already kept, so it adds no new
    # detections; the hard gates below (overshoot, structure prune, the
    # extended-emission prominence gate) still apply to it.
    if (hysteresis_qfit_max > 0 and hysteresis_match_arcsec > 0
            and prev_vetted_skycoord is not None and len(prev_vetted_skycoord)
            and 'skycoord' in t.colnames and min_prominence <= 0):
        # local import: SkyCoord is a local name of this function (imported
        # in the branches above), so the module-level name is not visible
        from astropy.coordinates import SkyCoord
        _hsc = SkyCoord(t['skycoord'])
        _pv = prev_vetted_skycoord[np.isfinite(prev_vetted_skycoord.ra.deg)
                                   & np.isfinite(prev_vetted_skycoord.dec.deg)]
        _hfin = np.isfinite(_hsc.ra.deg) & np.isfinite(_hsc.dec.deg)
        _hmatch = np.zeros(n, dtype=bool)
        if _hfin.any() and len(_pv):
            _, _hsep, _ = _hsc[_hfin].match_to_catalog_sky(_pv)
            _hmatch[_hfin] = _hsep.arcsec <= float(hysteresis_match_arcsec)
        with np.errstate(invalid='ignore'):
            _hyst = (_hmatch & np.isfinite(qf) & (qf < float(hysteresis_qfit_max))
                     & np.isfinite(snr) & (snr >= float(hysteresis_snr_min)))
        # satstar guard: in superdense F405N, 27 of the 50 sources only the
        # keep retained were over-subtracted at m7 (residual S/N <= -3), all
        # 0.11-0.63" (0.8-4.7 FWHM) from a saturated star: wing structure
        # the previous phase fitted as a star.  The kept F212N stars lie
        # 2.5-9.5 FWHM from a satstar, so the radius scales with the FWHM
        # (the caller passes it in arcsec).  The saturated rows themselves
        # are not guarded.  The centres are the is_saturated rows plus the
        # merge's satstar rows before the in-field duplicate collapse
        # (``hysteresis_satstar_skycoord``): that collapse keeps one of a
        # saturated star's position estimates, and the others lie up to
        # ~0.7" from it (superdense F405N m7: 18 of 37 rows collapsed).
        # Guarding the kept row alone left 9 of the 27 over-subtracted
        # sources, 0.61-0.79" from it and 0.48-0.63" from a collapsed one.
        _n_hguard = 0
        if hysteresis_satstar_guard_arcsec > 0:
            if 'is_saturated' in t.colnames:
                _hiss = t['is_saturated']
                _hiss = np.asarray(_hiss.filled(False) if hasattr(_hiss, 'filled')
                                   else _hiss, dtype=bool)
            else:
                _hiss = np.zeros(n, dtype=bool)
            _hcen = _hsc[_hiss & _hfin]
            if hysteresis_satstar_skycoord is not None and len(hysteresis_satstar_skycoord):
                _hx = hysteresis_satstar_skycoord
                _hx = _hx[np.isfinite(_hx.ra.deg) & np.isfinite(_hx.dec.deg)]
                if len(_hx):
                    _hcen = (SkyCoord([_hcen.icrs, _hx.icrs]) if len(_hcen)
                             else _hx.icrs)
            if len(_hcen) and _hfin.any():
                _hnear = np.zeros(n, dtype=bool)
                _, _hsd, _ = _hsc[_hfin].match_to_catalog_sky(_hcen)
                _hnear[_hfin] = _hsd.arcsec <= float(hysteresis_satstar_guard_arcsec)
                _hnear &= ~_hiss
                _n_hguard = int(np.sum(_hyst & _hnear & ~keep))
                _hyst &= ~_hnear
        _n_hyst = int(np.sum(_hyst & ~keep))
        keep = keep | _hyst
        print(f"[{label}] previous-phase keep: +{_n_hyst} vetted in the previous "
              f"phase (within {hysteresis_match_arcsec:.3g}\") with qfit < "
              f"{hysteresis_qfit_max:g} and S/N >= {hysteresis_snr_min:g}; "
              f"{_n_hguard} refused within {hysteresis_satstar_guard_arcsec:.3g}\" "
              f"of a saturated star",
              flush=True)

    # LOW-FIT-QUALITY flag: mark kept sources whose fit is poor (qfit above the
    # threshold) so downstream photometry can cut them while positions are kept.
    # Only added when the STRONG tier is active or the user explicitly requests it,
    # so a default run keeps its historical output schema (byte-identical).
    if nmatch_confirm_strong > 0 or low_fit_quality_qfit > 0:
        _lfq_thr = float(low_fit_quality_qfit) if low_fit_quality_qfit > 0 else float(nmatch_confirm_qfit_max)
        t['low_fit_quality'] = np.asarray(qf_own, dtype=float) > _lfq_thr

    # overshoot drop is shared by both instrument paths (was duplicated).
    if drop_overshoot and 'model_overshoot' in t.colnames:
        keep = keep & ~np.asarray(t['model_overshoot'], dtype=bool)

    # structure-noise prune on the MERGED catalog (AG 2026-06-13): rejects
    # emission-bump sources that the m12 round (which has no prune) carries
    # forward.  Requires the data i2d to measure peak vs local structure noise.
    n_struct = 0
    if ((struct_x or struct_y) and data_i2d_image is not None
            and ww_i2d is not None and 'skycoord' in t.colnames):
        skeep = _structure_noise_keep(data_i2d_image, None,
                                      xpix=np.asarray(xx), ypix=np.asarray(yy),
                                      struct_x=struct_x, struct_y=struct_y)
        n_struct = int(np.sum(keep & ~skeep))
        keep = keep & skeep

    # EXTENDED-EMISSION PROMINENCE GATE (NIRCam; user 2026-07-06): on a bright
    # extended-emission field the qfit / peak_SB / flags / bright-isolated
    # star_like OR-branches all leak -- an emission bump can fit with qfit<=0.2,
    # sit at peak_SB>20x the (emission-raised) local bkg, or (the dominant leak)
    # carry flags==1 because it lands in a saturated-star's wing, so ALL bypass
    # the star tests.  The ONE robust discriminator on the deep data_i2d is the
    # annulus-MAD PROMINENCE (rise above the LOCAL emission): hand-labelled W51
    # darkfilament F480M real stars have prominence median ~5 (13/14 >= 3) while
    # false emission/wing bumps sit at ~0.9 (100/108 < 3).  Apply it as a HARD
    # AND on the NIRCam keep (the MIRI path already gates on prominence alone via
    # min_prominence>0, so skip there).  NaN prominence (off-i2d / no data_i2d) is
    # NOT kept -- safe on a cutout where every source is on the i2d.  The
    # model==catalog satstar force-keep BELOW still overrides this, so real
    # subtracted saturated cores (broad => low prominence) are never dropped.
    # OFF by default (ext_prom_min<=0); the driver auto-enables it (=3.0) only for
    # extended-emission NIRCam fields, so star-dominated fields are byte-identical.
    #
    # Exemption (ext_prom_exempt_qfit > 0): a source that is a tight PSF fit
    # (qfit <= ext_prom_exempt_qfit), bright (merged S/N >= ext_prom_exempt_snr)
    # AND on a local peak of the data_i2d (the brightest pixel of the 7x7 box
    # within 1 px of the fitted position) passes at the lower prominence
    # ext_prom_exempt_prom_min.
    # On a nebular field the 4-10 px annulus MAD is set by emission structure,
    # so a real bright star reads prominence 2-3: W51 F187N injected stars at
    # S/N_true 52 and 76 (qfit 0.17, 0.09) sat at prominence 2.55 / 2.71 and
    # were deleted.  Chance-corrected purity of qfit <= 0.2, prominence 2-3
    # sources (full m6 catalogs; label = continuum counterpart within 60 mas;
    # matched/n), without -> with the local-peak requirement:
    #                     S/N_prop 30-40          40-60                    >= 60
    #   W51 F187N/F210M   1.11 (4/4)   -> same    1.00 (9/10)   -> same    1.01 (20/22) -> 1.01 (19/21)
    #   W51 F480M/F410M   0.96 (44/50) -> 1.07    0.96 (116/132)-> 1.07    0.98 (354/397)-> 1.01 (340/368)
    #   Wd2 F187N/F182M   0.0  (0/2)   -> none    0.0  (0/2)    -> none    0.81 (5/8)   -> 1.03 (4/5)
    #   Wd2 F405N/F410M   0.46 (2/6)   -> 0.92    1.19 (18/21)  -> 1.31    1.22 (23/26) -> 1.32 (20/21)
    #   Sgr B2 F187N      0.16 (6/22)  -> none    0.09 (5/30)   -> 1/1     0.53 (7/13)  -> none
    #   Sgr B2 F480M      0.57 (41/73) -> 0.69    0.71 (147/215)-> 0.90    0.94 (2674/2975) -> 1.00
    # (Sgr B2 is not an extended-emission target; it tests the exemption on
    # dense nebular emission.)  Without the peak requirement the purity below
    # S/N 60 depends on the field.  The Sgr B2 F187N exempt-region sources sit
    # off any data peak (bright-star halos and spikes), yet half of them match
    # an F182M source within 60 mas.  With it, every field is >= 0.90 at
    # S/N_prop >= 40; Sgr B2 F480M 30-40 is 0.69 (8/12), hence S/N 40.  The
    # emission bumps the floor targets sit at prominence ~0.9, below the
    # exempt floor.
    if ext_prom_min > 0 and min_prominence <= 0:
        _prom_keep = np.isfinite(prominence) & (prominence >= float(ext_prom_min))
        _n_exempt = 0
        if ext_prom_exempt_qfit > 0:
            with np.errstate(invalid='ignore'):
                _exempt = (np.isfinite(prominence)
                           & (prominence >= float(ext_prom_exempt_prom_min))
                           & np.isfinite(qf_own) & (qf_own <= float(ext_prom_exempt_qfit))
                           & np.isfinite(snr_floor)
                           & (snr_floor >= float(ext_prom_exempt_snr))
                           & local_peak)
            _n_exempt = int(np.sum(keep & _exempt & ~_prom_keep))
            _prom_keep = _prom_keep | _exempt
        _n_prom = int(np.sum(keep & ~_prom_keep))
        keep = keep & _prom_keep
        _exempt_msg = (f"; {_n_exempt} kept at prominence >= "
                       f"{ext_prom_exempt_prom_min:g} with qfit <= "
                       f"{ext_prom_exempt_qfit:g}, S/N >= {ext_prom_exempt_snr:g} "
                       f"and a local data_i2d peak"
                       if ext_prom_exempt_qfit > 0 else "")
        print(f"[{label}] extended-emission prominence gate: dropped {_n_prom} "
              f"low-prominence source(s) (prominence < {ext_prom_min:g} on data_i2d)"
              f"{_exempt_msg}", flush=True)

    # model==catalog invariant (user 2026-06-27): every saturated star that was
    # SUBTRACTED into the per-frame model (replaced_saturated) MUST appear in
    # the final catalog -- otherwise the subtracted-background MODEL image and
    # the science catalog diverge (satstars rendered in model_i2d that the
    # catalog lacks; the iterative background then trusts a catalog that is
    # missing real, already-subtracted stars).  The emission/qfit/prominence
    # gates can drop a real saturated star (the broad replaced core reads as
    # low-prominence / high-qfit), so force the subtracted satstars back in.
    _force = None
    for _sc in ('replaced_saturated', 'is_saturated'):
        if _sc in t.colnames:
            _col = np.asarray(t[_sc], dtype=bool)
            _force = _col if _force is None else (_force | _col)
    # Phantom-satstar veto [_satstar_phantom_rows]: a satstar row whose flux
    # has no counterpart in the data i2d (a single-frame satstar fit on an
    # edge reference-pixel strip, a hot/dead cluster or a cosmic-ray
    # footprint) is excluded from the force-keep AND dropped, because the
    # merged-catalog render would subtract its 1e4-1e5 flux from every frame
    # covering the position (o105 F212N: S/N -900 to -11,000 holes).  The row
    # stays in the unvetted merged catalog.  The frame whose satstar pass made
    # the fit still subtracts it through its per-frame satstar model (that
    # hole needs a finder-side fix).  ``satstar_phantom_veto=False`` (MIRI, not
    # measured) or VET_SATSTAR_PHANTOM=0 turns the veto off.
    _phantom = None
    if (_force is not None and xx is not None and 'flux' in t.colnames
            and satstar_phantom_veto and _satstar_phantom_veto_enabled()):
        _pcal = (np.isfinite(prominence) & (prominence >= 10)
                 & ((flg == 0) | ~np.isfinite(flg)))
        _phantom, _p_core, _p_peak, _p_snr, _p_info = _satstar_phantom_rows(
            data_i2d_image, np.asarray(xx, dtype=float),
            np.asarray(yy, dtype=float), np.asarray(t['flux'], dtype=float),
            _force, _pcal, conc_max=satstar_phantom_conc_max,
            peak_max=satstar_phantom_peak_max,
            snr_min=satstar_phantom_snr_min)
        _force = _force & ~_phantom
        _n_ph = int(_phantom.sum())
        print(f"[{label}] phantom-satstar veto: dropped {_n_ph} of "
              f"{int(np.sum(_force | _phantom))} saturated/replaced row(s) "
              f"with no data_i2d counterpart (core_rel < "
              f"{satstar_phantom_conc_max:g}, peak_rel < "
              f"{satstar_phantom_peak_max:g}, expected core S/N >= "
              f"{satstar_phantom_snr_min:g}; C_ref={_p_info['C_ref']:.4g}, "
              f"P_ref={_p_info['P_ref']:.4g}, n_calib={_p_info['n_calib']})",
              flush=True)
        if _n_ph:
            _ssn = (np.asarray(t['satstar_nframes'])
                    if 'satstar_nframes' in t.colnames else np.full(n, -1))
            _fl = np.asarray(t['flux'], dtype=float)
            for _i in np.flatnonzero(_phantom)[:20]:
                print(f"[{label}]   phantom row {_i}: x={float(xx[_i]):.1f} "
                      f"y={float(yy[_i]):.1f} flux={_fl[_i]:.4g} "
                      f"satstar_nframes={_ssn[_i]} core_rel="
                      f"{_p_core[_i]:.3f} peak_rel={_p_peak[_i]:.3f}",
                      flush=True)
    if _force is not None:
        n_force = int(np.sum(_force & ~keep))
        keep = keep | _force
        if n_force:
            print(f"[{label}] model==catalog: force-kept {n_force} subtracted "
                  f"saturated/replaced source(s) the emission filter dropped",
                  flush=True)
    if _phantom is not None:
        # a phantom can also pass the ordinary gates (low qfit on the
        # artifact frame), so drop it explicitly
        keep = keep & ~_phantom

    if _guard_dropped is not None:
        # the multi-frame, sky-clean and hysteresis tiers and the satstar
        # force-keep run after the guard and can admit a row it dropped
        print(f"[{label}] propagated-floor guard: {int(np.sum(_guard_dropped & keep))}"
              f" of the {int(_guard_dropped.sum())} dropped row(s) are back in "
              f"the final catalogue after the later tiers", flush=True)

    n_keep = int(np.sum(keep))
    if _q_refused is not None:
        # a refused source can still be kept by another branch
        print(f"[{label}] prominence keep: {int(np.sum(_q_refused & keep))} of the "
              f"{int(_q_refused.sum())} refused by the qfit noise bound kept by "
              f"another branch", flush=True)
    # Only report the struct-prune numbers when that gate is active (the manual
    # path always calls with struct_x=struct_y=0, which would print a
    # meaningless "dropped 0 @ x=0,y=0" every time).
    _struct_msg = (f", struct-prune dropped {n_struct} @x={struct_x},y={struct_y}"
                   if (struct_x or struct_y) else "")
    print(f"[{label}] extended-emission filter: {n} -> {n_keep} "
          f"(qfit<={qfit_max}, flags in {keep_flags}, "
          f"peakSB>{peak_over_bkg}x bkg"
          f"{f' with prominence>={star_prom_peak_min:g}' if star_prom_peak_min > 0 else ''}"
          f"{f', prominence>={star_prom_min:g}' if star_prom_min > 0 else ''}"
          f"{f' with qfit<=sqrt({qfit_max:g}^2+({qfit_snr_k:g}/S/N)^2)' if star_prom_min > 0 and qfit_snr_k > 0 else ''}"
          f"{f' or robust>={star_prom_robust_min:g}' if star_prom_min > 0 and star_prom_robust_min > 0 else ''}, "
          f"snr>={local_snr_min}"
          f"{' (flux/flux_err_prop)' if snr_floor is not snr else ''}{_struct_msg})",
          flush=True)
    return t[keep]


# ---------------------------------------------------------------------------
# Per-frame frame setup (shared load / bg / PSF / mask / satstar)
# ---------------------------------------------------------------------------
# Per-filter SATURATED data-floor (MJy/sr) for --saturation-data-floor auto mode.
# JUMP/persistence artifacts get mis-tagged SATURATED on UNsaturated sources, and
# masking those drops seeded real stars from every per-frame fit (W51 F480M).
# Only mask a SATURATED pixel when its data exceeds the per-filter floor; genuine
# saturated cores exceed it and stay masked / owned by the satstar channel.
# The table now lives in reduction.saturated_star_finding.SAT_SEVERITY_FLOOR
# (single source of truth: the satstar finder's severity gate and this
# photometry mask describe the SAME physical level -- where the filter truly
# saturates).  Filter not listed (incl. all MIRI) -> 0 = mask all SATURATED
# (original behaviour).  Override per-run with --saturation-data-floor.

# Extended-emission / crowded NIRCam fields: dense saturated regions (e.g. W51
# IRS2) need the structure-noise-prune default + the satstar-channel guards
# (in-field dedup exemption, per-frame seed protection).  Used by
# run_manual_pipeline and do_photometry_step_manual.
_EXTENDED_EMISSION_TARGETS = ('w51', 'sickle', 'wd2', 'ngc6334')

# Targets whose NIRCam frames hand every SATURATED component without an
# accepted satstar to daophot by default (DAOPHOT_HANDOFF_UNACCEPTED_SAT; an
# explicit export of the variable, on or off, wins).  Per target, not global:
# see _unaccepted_sat_component_xy for what has been validated where.
_DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS = ('gc-treasury',)


def _unaccepted_sat_handoff_default(options):
    """Default of ``DAOPHOT_HANDOFF_UNACCEPTED_SAT`` for this run: on for
    the targets in ``_DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS``, off
    elsewhere.  The variable, when set, overrides it either way."""
    return (str(getattr(options, 'target', '')).lower()
            in _DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS)


# The vetted catalog the previous-phase keep of each phase reads:
# phase -> (merge label, resbgsub) of the phase before it.
_PREV_VETTED_PHASE = {'m3': ('m2', False), 'm4': ('m3', False),
                      'm5': ('m4', False), 'm6': ('m5', True),
                      'm7': ('m6', True)}


def _satstar_row_skycoord(tab):
    """Sky positions of the ``is_saturated`` / ``replaced_saturated`` rows of
    ``tab`` with finite coordinates, or None when it has none."""
    if tab is None or not len(tab) or 'skycoord' not in tab.colnames:
        return None
    sat = np.zeros(len(tab), dtype=bool)
    for col in ('is_saturated', 'replaced_saturated'):
        if col in tab.colnames:
            c = tab[col]
            sat |= np.asarray(c.filled(False) if hasattr(c, 'filled') else c,
                              dtype=bool)
    if not sat.any():
        return None
    sc = SkyCoord(tab['skycoord'][sat])
    sc = sc[np.isfinite(sc.ra.deg) & np.isfinite(sc.dec.deg)]
    return sc if len(sc) else None


def _hysteresis_radii(filt, basepath=None, satstar_guard_fwhm=0.0):
    """(match radius, satstar guard radius) in arcsec of the previous-phase
    keep for ``filt``: 0.5 FWHM and ``satstar_guard_fwhm`` FWHM.  The FWHM
    comes from ``basepath``'s ``reduction/fwhm_table.ecsv`` when it exists,
    else the packaged table (the table the satstar replacement reads).  A
    band missing from the table gives None (the keep is off)."""
    from jwst_gc_pipeline.reduction.fwhm import fwhm_table_path
    ftab = Table.read(fwhm_table_path(basepath, _L._instrument_override()))
    row = ftab[np.char.upper(np.asarray(ftab['Filter']).astype(str))
               == str(filt).upper()]
    if not len(row):
        return None
    fwhm = float(row['PSF FWHM (arcsec)'][0])
    return 0.5 * fwhm, float(satstar_guard_fwhm) * fwhm


def _is_extended_emission(options):
    """Whether extended-emission handling is active for this run.

    Governs the structure-noise prune (struct_x=1/struct_y=2), the emission
    noise-floor / prominence detection gates, and the coadd-seed protection.
    ``--extended-emission`` forces it ON and ``--no-extended-emission`` forces it
    OFF (the ``extended_emission`` option is tri-state, default ``None``); when
    unset it falls back to membership in ``_EXTENDED_EMISSION_TARGETS`` so the
    built-in targets keep working without the flag.  Lets any bright PAH/dust
    field opt in without being hardcoded in the list.
    """
    _opt = getattr(options, 'extended_emission', None)
    if _opt is not None:
        return bool(_opt)
    return str(getattr(options, 'target', '')).lower() in _EXTENDED_EMISSION_TARGETS


def _auto_star_prom_robust_min(value, options):
    """Resolve ``--manual-ext-star-prom-robust-min``.

    The pipeline default is 0 (the neighbour-robust branch off).  ``value < 0``
    is AUTO (opt-in): 8 on star-dominated fields and 0 on an extended-emission
    target (:func:`_is_extended_emission`); ``value >= 0`` is used verbatim.

    The branch exists for crowding: neighbours' PSF wings raise the annulus MAD
    and the 25th-percentile floor and lower-half MAD stay near the inter-star
    sky.  On a narrow nebular filament the same statistics read the dark sides
    of the filament, so every point along its ridge is prominent.  In the W51
    reference field (F187N) the branch admitted three fits 2.6 px apart along a
    filament that shows the same shape in F162M and F140M and has no F360M point
    source, plus two compact nebular knots, all at prominence 3.3-4.8 and
    prominence_robust 8.3-14.
    """
    value = float(value)
    if value >= 0:
        return value
    return 0.0 if _is_extended_emission(options) else 8.0


def _auto_seed_round_loose_max(value, options, *, miri=False):
    """Resolve ``--manual-seed-round-loose-max``.

    The pipeline default is 0 (the loose window off).  ``value < 0`` is AUTO
    (opt-in): 0.8 on star-dominated NIRCam fields and 0 on an
    extended-emission target (:func:`_is_extended_emission`) and on MIRI;
    ``value >= 0`` is used verbatim.

    Annulus prominence, the loose window's only extra test, also passes
    emission knots and diffraction-spike knots.  On the full Brick and Sgr B2
    frames 29-31% of the loose-only seeds sit in the brightest tenth of the
    background (docs/evidence/faint_seed_roundness).  On the star-field
    reference fields the window moves at most one injected star per S/N bin
    on top of the own-band m7 seed (docs/evidence/faint_defaults_on).
    MIRI's residual seeds were never measured with it.
    """
    value = float(value)
    if value >= 0:
        return value
    return 0.0 if (miri or _is_extended_emission(options)) else 0.8


def _auto_m7_seed_own_band(value, options, *, miri=False):
    """Resolve ``--manual-m7-seed-own-band``.

    ``value is None`` is AUTO (the default): on for star-dominated NIRCam
    fields and off on an extended-emission target
    (:func:`_is_extended_emission`) and for a MIRI filter; ``True`` / ``False``
    (the flag / ``--no-`` flag) are used verbatim.

    The own-band seed adds this band's residual detections at m7.  Every m7
    seed position is masked out of the smoothed background, so a seed that
    vetting then drops leaves a hole in the background map.  On the W51
    reference field (F187N) the union gained one injected star and raised the
    residual excess from 0.21 to 0.48 per arcsec^2 through such holes, while on
    the three star-field reference fields it lowered the excess and gained
    stars (docs/evidence/faint_defaults_on).  All-MIRI runs drop m7; a MIRI
    filter in a mixed run was never measured with it.
    """
    if value is not None:
        return bool(value)
    return not (miri or _is_extended_emission(options))


def _phase_seed_switches(options, filtername):
    """``(m7_own_band, round_loose_max)`` for one band of one run.

    Resolves ``--manual-m7-seed-own-band`` (:func:`_auto_m7_seed_own_band`)
    and ``--manual-seed-round-loose-max`` (:func:`_auto_seed_round_loose_max`)
    with the band's instrument.  ``run_manual_pipeline`` (the m7 own-band seed
    and the i2d-augmented seed's loose window) and
    ``annotate_independent_detection`` read both switches from here, so the
    MIRI and extended-emission cases reach every call site the same way.
    """
    miri = _L._instrument_from_filter(filtername) == 'MIRI'
    return (_auto_m7_seed_own_band(mopt(options, 'manual_m7_seed_own_band'),
                                   options, miri=miri),
            _auto_seed_round_loose_max(mopt(options, 'manual_seed_round_loose_max'),
                                       options, miri=miri))


def _resolve_each_suffix(options, filtername):
    """Per-filter input per-exposure-crf suffix.

    ``--each-suffix-overrides=F187N:destreak_o007_crf,F210M:destreak_o007_crf``
    lets specific filters read a DIFFERENT per-exposure crf than the global
    ``--each-suffix``.  Sickle: SW F187N/F210M want ``destreak`` (1/f streaks are
    worse than the destreak artifacts), LW F335M/F470N/F480M want ``align``
    (destreak corrupts the bright extended emission).  Falls back to
    ``options.each_suffix`` for any filter not listed.
    """
    default = options.each_suffix
    raw = getattr(options, 'each_suffix_overrides', None)
    if not raw:
        return default
    for pair in str(raw).split(','):
        pair = pair.strip()
        if ':' not in pair:
            continue
        key, val = pair.split(':', 1)
        if key.strip().upper() == str(filtername).upper():
            return val.strip()
    return default


#: Header key on a smoothed residual background: the per-exposure crf suffix
#: of the frames whose residuals built it (#1130).
BG_FRAME_SUFFIX_KEY = 'BGFRMSUF'
BG_FRAME_SUFFIX_OVERRIDE_ENV = 'ALLOW_BG_FRAME_SUFFIX_MISMATCH'


def _stamp_bg_frame_suffix(bg_path, each_suffix):
    """Record on ``bg_path`` which per-exposure crf its residuals came from.

    The smoothed background carries the sky level of the frames the phase
    fit: the per-frame residuals keep the pristine frame level
    (``original_data``) and the smoother adds and removes none.  ``destreak``
    frames sit near 0 and ``align`` frames keep the sky, so a background
    built from one and subtracted from the other leaves the difference on
    every pixel.  wd2 SW (#1130): m1-m6 read ``destreak``, m7 read ``align``,
    0.6-7.5 MJy/sr stayed in every m7 frame, and the local-S/N gate (which
    divides the raw daofind ``peak`` by a high-pass noise map) passed 96-99%
    of the detections.
    """
    with fits.open(bg_path, mode='update') as h:
        hdu = h['SCI'] if 'SCI' in [x.name for x in h] else h[0]
        hdu.header[BG_FRAME_SUFFIX_KEY] = (
            str(each_suffix), 'per-exposure crf suffix the bg was built from')


def _check_bg_frame_suffix(bg_header, frame_suffix, label=''):
    """Compare a smoothed background's frame-suffix stamp with the frames
    about to have it subtracted.

    Returns ``'match'``, ``'unstamped'`` (a background written before the
    stamp existed; nothing to compare) or ``'mismatch'`` under the override.
    Raises ``RuntimeError`` on a mismatch unless
    ``ALLOW_BG_FRAME_SUFFIX_MISMATCH=1``.
    """
    stamped = str(bg_header.get(BG_FRAME_SUFFIX_KEY, '') or '').strip()
    if not stamped:
        return 'unstamped'
    want = str(frame_suffix).strip()
    if stamped == want:
        return 'match'
    msg = (f"{label}: smoothed bg was built from '{stamped}' frames but is "
           f"being subtracted from '{want}' frames.  The two carry different "
           f"sky levels, so the difference stays in every pixel and inflates "
           f"the local S/N of every detection (#1130).  Rebuild the bg from "
           f"'{want}' frames or run this phase on '{stamped}'.")
    if os.environ.get(BG_FRAME_SUFFIX_OVERRIDE_ENV, '') == '1':
        print(f"WARNING ({BG_FRAME_SUFFIX_OVERRIDE_ENV}=1): {msg}", flush=True)
        return 'mismatch'
    raise RuntimeError(f"{msg}  Set {BG_FRAME_SUFFIX_OVERRIDE_ENV}=1 to "
                       f"subtract it anyway.")


def _satstar_recovery_signature(options, filename=None):
    """A compact string identifying every option that changes the per-exposure
    satstar FIT.  It is stamped into the per-exposure satstar catalog (meta key
    ``SATRECOV``) and checked when that cache is reused, so toggling one of
    those options forces a refit instead of silently returning a catalog built
    under the other setting.  Keep it stable for a fixed config: only the fields
    that change the fitted flux belong here.

    Two groups are covered:

    * the saturated-core RECOVERY that ``_fill_saturated_pixels`` applies before
      the wing fit (``--satstar-zeroframe-recover`` / ``--satstar-ramp-recover``,
      and the dilation, which matters only once recovery is on);
    * ``--deblend-satstars``, which sets ``zeroframe_deblend=True`` on
      ``get_saturated_stars`` so a merged saturated blob is split into its
      components using the group-0 ZEROFRAME cores.  A deblended exposure
      catalog holds a different set of sources at different fluxes, so a cache
      built without it is not reusable with it (issue #427).

    Returns ``"off"`` when nothing here is requested (the dilation is irrelevant
    then).  A legacy cache with no stamp was built by the pre-signature pipeline,
    which had neither recovery nor deblending, so it is treated as ``"off"`` on
    read -- that way a plain re-run does NOT needlessly rebuild every field's
    satstar catalogs; only a recovery/deblend run rebuilds a legacy (or
    differently-configured) cache.

    The deblend flag is an appended ``_dbl<version>`` token rather than a
    field of the recovery triple, so that with deblending OFF this returns
    byte-identical strings to the pre-#427 version: the ~409 cached catalogs in a single
    filter of brick alone stay valid for every run that does not ask for the
    deblend.  The token carries a version: ``_dbl2`` since the deblender
    resolves stars in large blended components (#1081), so deblended catalogs
    seeded by the earlier deblender (``_dbl1``) are refit.

    With ``filename`` given, the deblend token is written only for a frame that
    has a sibling ``_ramp.fits``: ``get_saturated_stars`` deblends from the
    ZEROFRAME and fits a frame without one with the legacy seeding, so such a
    frame carries the same stamp whether or not the option is set (#1196)."""
    zf = bool(getattr(options, 'satstar_zeroframe_recover', False))
    ramp = bool(getattr(options, 'satstar_ramp_recover', False))
    deblend = bool(getattr(options, 'deblend_satstars', False))
    if deblend and filename is not None:
        from jwst_gc_pipeline.reduction.saturated_star_finding import _find_ramp_for
        deblend = _find_ramp_for(filename) is not None
    if not zf and not ramp:
        base = "off"
    else:
        base = "zf%d_ramp%d_dil%d" % (
            int(zf), int(ramp), int(getattr(options, 'satstar_zeroframe_dilate', 3)))
    return base + "_dbl2" if deblend else base


def _fill_saturated_pixels(filename, data, dqarr, was_sat, finite_model,
                           filled, options):
    """Replace the saturated pixels, best available method first.

    The rim of a heavily saturated star reads too BRIGHT in the cal frame
    (charge migration), so subtracting the PSF model there leaves a positive
    ring.  Earlier reads of the ramp still sample the true profile, so:

      1. ramp SLOPE (--satstar-ramp-recover).  cal is proportional to the
         per-pixel slope, so slope * K_local is immune to the crowding that
         makes the group-0 self-calibration below drift.  Its deep core (railed
         even at group 0) chains to method 2, then to the model.
      2. group 0 (--satstar-zeroframe-recover), same idea, one read.
      3. the PSF model, for whatever is left.

    Recovery must never break a reduction, so a bad or missing ramp file falls
    through to the next method instead of raising.
    """
    if not (getattr(options, 'satstar_ramp_recover', False)
            or getattr(options, 'satstar_zeroframe_recover', False)):
        return np.where(was_sat, finite_model, filled)

    dilate = int(getattr(options, 'satstar_zeroframe_dilate', 3))
    dataf = np.asarray(data, dtype=float)

    if getattr(options, 'satstar_ramp_recover', False):
        try:
            filled_by_ramp = _fill_from_ramp_slope(
                filename, dataf, dqarr, was_sat, finite_model, filled, dilate)
        except (OSError, ValueError, KeyError, IndexError, TypeError) as ex:
            print(f"[manual] ramp-slope recovery skipped "
                  f"({type(ex).__name__}: {ex}); falling back to "
                  f"zeroframe/model", flush=True)
        else:
            if filled_by_ramp is not None:
                return filled_by_ramp

    if getattr(options, 'satstar_zeroframe_recover', False):
        group0 = _load_ramp_group0(filename)
        if group0 is not None and group0.shape == data.shape:
            from jwst_gc_pipeline.reduction.saturated_star_finding import (
                zeroframe_recover_saturated)
            recovered, rim, deep, ratio = zeroframe_recover_saturated(
                dataf, dqarr, group0, sat_dilate=dilate)
            if np.isfinite(ratio):
                print(f"[manual] zeroframe rim recovery: R={ratio:.3f} "
                      f"rim={int(rim.sum())} deepcore={int(deep.sum())}",
                      flush=True)
                # rim -> recovered truth; everything still saturated -> model.
                return np.where(rim, recovered,
                                np.where(was_sat, finite_model, filled))

    return np.where(was_sat, finite_model, filled)


def _fill_from_ramp_slope(filename, dataf, dqarr, was_sat, finite_model,
                          filled, dilate):
    """Method 1 of `_fill_saturated_pixels`, or None if the ramp cannot do it."""
    ramp = _load_ramp_cube(filename)
    if ramp is None or ramp[0].shape[-2:] != dataf.shape:
        return None
    from jwst_gc_pipeline.reduction.saturated_star_finding import (
        ramp_recover_saturated, zeroframe_recover_saturated)
    recovered, rim, deep, slope_ratio = ramp_recover_saturated(
        dataf, dqarr, ramp[0], ramp[1], sat_dilate=dilate)
    if not np.isfinite(slope_ratio):
        return None
    filled = np.where(rim, recovered, filled)
    done = rim.copy()

    # The deep core is railed even at group 0's slope; try the group-0 recovery
    # for it.  A failure here keeps the slope rim we already have -- it must not
    # discard it and fall back to the model.
    n_group0 = 0
    try:
        group0 = _load_ramp_group0(filename)
        if group0 is not None and group0.shape == dataf.shape and deep.any():
            core_recovered, core_rim, _, core_ratio = zeroframe_recover_saturated(
                dataf, dqarr, group0, sat_dilate=dilate)
            if np.isfinite(core_ratio):
                core = deep & core_rim
                filled = np.where(core, core_recovered, filled)
                done = done | core
                n_group0 = int(core.sum())
    except (OSError, ValueError, KeyError, IndexError, TypeError) as ex:
        print(f"[manual] deep-core group-0 recovery skipped "
              f"({type(ex).__name__}: {ex}); keeping the slope rim", flush=True)

    print(f"[manual] ramp-slope rim recovery: K={slope_ratio:.3f} "
          f"slope_rim={int(rim.sum())} deepcore={int(deep.sum())} "
          f"g0_fallback={n_group0}", flush=True)
    return np.where(was_sat & ~done, finite_model, filled)


def _load_ramp_group0(crf_path):
    """Load the ramp first read (group-0) for a per-frame crf/cal file from its
    sibling Detector1 ``_ramp.fits`` (same detector pixel grid, no reprojection).

    The crf is named ``jw..._{detector}_<suffix>_crf.fits`` (suffix e.g.
    ``align_o007`` / ``destreak_o007``); the ramp is ``jw..._{detector}_ramp.fits``.
    Returns the 2-D first-read array (DN) or None if no ramp is found / not
    NIRCam.  Used by the ZEROFRAME saturated-rim recovery (#2)."""
    import re
    ramp = re.sub(r'(_nrc[ab](?:long|[1-4]))_.*\.fits$', r'\1_ramp.fits',
                  str(crf_path))
    if ramp == str(crf_path) or not os.path.exists(ramp):
        return None
    try:
        sci = fits.getdata(ramp, extname='SCI')
    except (OSError, KeyError, ValueError):
        return None
    if sci is None:
        return None
    if sci.ndim == 4:      # (nints, ngroups, ny, nx)
        g0 = sci[0, 0]
    elif sci.ndim == 3:    # (ngroups, ny, nx)
        g0 = sci[0]
    else:
        g0 = sci
    return np.asarray(g0, dtype=float)


def _load_ramp_cube(crf_path):
    """Load the full ramp cube (all groups) + GROUPDQ for a per-frame crf/cal
    file from its sibling Detector1 ``_ramp.fits``.

    Returns ``(sci, groupdq)`` where ``sci`` is ``(ngroups, ny, nx)`` DN (first
    integration) and ``groupdq`` the matching per-group DQ (or None if absent),
    or ``None`` if no ramp is found / not NIRCam.  Used by the ramp-SLOPE
    saturated-rim recovery (``ramp_recover_saturated``), the crowding-immune
    successor to the group-0 zeroframe recovery."""
    import re
    ramp = re.sub(r'(_nrc[ab](?:long|[1-4]))_.*\.fits$', r'\1_ramp.fits',
                  str(crf_path))
    if ramp == str(crf_path) or not os.path.exists(ramp):
        return None
    try:
        sci = fits.getdata(ramp, extname='SCI')
    except (OSError, KeyError, ValueError):
        return None
    if sci is None:
        return None
    sci = sci[0] if sci.ndim == 4 else sci   # -> (ngroups, ny, nx)
    if sci.ndim != 3:
        return None
    try:
        gdq = fits.getdata(ramp, extname='GROUPDQ')
        gdq = gdq[0] if gdq.ndim == 4 else gdq
        # GROUPDQ is used only to drop JUMP_DET groups; if it doesn't match SCI
        # (corrupt / unusual / nints-mismatched file) drop it rather than let a
        # broadcast error propagate -- SCI alone is sufficient (saturation is
        # read from the data).
        if gdq is None or np.shape(gdq) != np.shape(sci):
            gdq = None
    except (OSError, KeyError, ValueError):
        gdq = None
    return np.asarray(sci, dtype=float), (None if gdq is None
                                          else np.asarray(gdq, dtype=int))


def _frame_variants_of_paths(frames):
    """Frame variant tokens of frame paths (``satstar_frame_variant``), or ``None``."""
    from jwst_gc_pipeline.photometry.satstar_phase_selection import (
        normalise_frame_variants, satstar_frame_variant)
    return normalise_frame_variants(
        {satstar_frame_variant(f) for f in frames} - {''})


def _partner_satstar_seed_files(basepath, partner, proposal_id=None,
                                field=None, phase=None, frame_variants=None):
    """Satstar catalogs of the partner band that ``--satstar-partner-seed`` reads.

    The partner's consolidated catalog when it exists; otherwise its
    per-exposure accepted catalogs, observation-scoped on a tree shared by
    several observations (#925), and ONE phase per exposure (#983): the
    ``phase`` being fit, or the exposure's latest earlier phase, as
    ``load_satstar_catalog`` reads them.  Reading every phase on disk seeded
    old runs' positions, including a later phase left from a previous run.

    ``frame_variants`` is the frame variant(s) of the frames being fit
    (``satstar_frame_variant``): only per-exposure catalogs fit on those frames
    seed, as in ``load_satstar_catalog`` (#1194).  The consolidated catalog
    is read as it stands.
    """
    from jwst_gc_pipeline.photometry.merge_catalogs import (
        consolidated_satstar_cache_path, satstar_catalog_in_observation,
        satstar_obs_scope)
    from jwst_gc_pipeline.photometry.satstar_phase_selection import (
        format_phase_report, select_satstar_phase_files)
    pscope = satstar_obs_scope(proposal_id, field)
    consolidated = consolidated_satstar_cache_path(basepath, partner, pscope)
    if os.path.exists(consolidated):
        return [consolidated]
    tok = re.compile(r'_m\d+_satstar_catalog\.fits$')
    files = [f for f in sorted(glob.glob(
        f'{basepath}/{partner.upper()}/pipeline/*_m*_satstar_catalog.fits'))
        if tok.search(os.path.basename(f))]
    if pscope:
        files = [f for f in files
                 if satstar_catalog_in_observation(f, proposal_id, pscope)]
    files, report = select_satstar_phase_files(
        files, phase=phase, frame_variants=frame_variants)
    print(f"[manual] partner-band satstar seeds ({partner}): "
          f"{format_phase_report(report)}", flush=True)
    return files


def _reorigin_psf_grid(grid, cx0, cy0):
    """``grid`` with its ``grid_xypos`` moved into a cutout whose origin is
    parent pixel ``(cx0, cy0)``, so a cutout fit uses the PSF the full-frame
    fit would use at the same source positions."""
    shifted_xy = [(gx - cx0, gy - cy0) for (gx, gy) in grid.grid_xypos]
    return type(grid)(NDData(np.asarray(grid.data),
                             meta={'grid_xypos': shifted_xy,
                                   'oversampling': grid.oversampling}))


@functools.lru_cache(maxsize=4)
def _cached_injection_table(path):
    from jwst_gc_pipeline.photometry.injection import read_injection_table
    return read_injection_table(path)


def _inject_reference_stars(options, filename, original_filename, filtername,
                            module, proposal_id, field, basepath, use_webbpsf,
                            cx0, cy0):
    """``--inject-stars``: add the injection table's stars to the cutout frame
    copy ``filename`` (see ``photometry/injection.py``), with the same
    per-detector PSF grid the fit loads, re-origined to the cutout."""
    from jwst_gc_pipeline.photometry.injection import (
        frame_seed, inject_table_into_frame)
    table = _cached_injection_table(os.path.abspath(options.inject_stars))
    hdr0 = fits.getheader(filename, 0)
    grid, _ = _L.get_psf_model(
        filtername, proposal_id, field, module=module, use_webbpsf=use_webbpsf,
        use_grid=options.each_exposure, blur=options.blur, target=options.target,
        obsdate=hdr0['DATE-OBS'], basepath='/blue/adamginsburg/adamginsburg/jwst/',
        psf_cache_dir=os.path.join(basepath, 'psfs'), instrument=hdr0['INSTRUME'])
    if cx0 or cy0:
        grid = _reorigin_psf_grid(grid, cx0, cy0)
    rng = np.random.default_rng(
        frame_seed(int(getattr(options, 'inject_seed', 0)), original_filename))
    n = inject_table_into_frame(filename, table, grid, filtername, rng)
    print(f"[manual] INJECT: {n} artificial stars from "
          f"{os.path.basename(options.inject_stars)} -> {os.path.basename(filename)}",
          flush=True)
    return n


def _default_nircam_satstar_lock_env(environ, sat_ext_nircam):
    """Default the NIRCam satstar position-lock variables in ``environ``.

    LOCK the per-frame satstar position to its stable data-refined seed (flux-
    only fit) for extended-emission NIRCam.  The bounded fit splits per-frame
    positions into ~0.25" clusters -> the coadded per-frame satstar model
    (subtracted into data_for_residual) over-subtracts into a CRATER the catalog
    / consolidation dedup cannot touch (it lives in the per-frame model, not the
    catalog).  Locking makes every frame subtract at the same (per-frame-stable,
    ~0.13") seed -> one clean coadded PSF.

    ... but only for large cores.  A compact stellar core is better centred by
    the refined seed and the tight bounded fit: on wd2 F150W the locked raw
    mask centre of mass sat 0.21-0.27 px from dolphot, the bounded fit
    0.03-0.08 px, up to ~1 arcsec^2 of saturated area.  0.5 arcsec^2 keeps
    the lock on the W51 darkfil blob that motivated it (1.5-2.6 arcsec^2) and
    on every core the merge_catalogs big-core fallback treats as big
    (r >= SATSTAR_FP_BIGCORE_ARCSEC = 0.5", i.e. >= 0.79 arcsec^2).

    Variables already set in ``environ`` (a user export) are left alone.
    """
    if 'NIRCAM_SATSTAR_LOCK_POS' not in environ:
        environ['NIRCAM_SATSTAR_LOCK_POS'] = '1' if sat_ext_nircam else '0'
    if 'NIRCAM_SATSTAR_LOCK_MIN_AREA_ARCSEC2' not in environ:
        environ['NIRCAM_SATSTAR_LOCK_MIN_AREA_ARCSEC2'] = (
            '0.5' if sat_ext_nircam else '0')


def _truly_lost_fit_products(dqarr, truly_lost, instrument):
    """Fit-mask pixels and near-saturation-veto DQ for ``--truly-lost-saturation-in-fit``.

    Returns ``(fit_mask_add, dq_for_satveto)``.  ``fit_mask_add`` is the
    ``truly_lost`` set plus every non-SATURATED bad flag
    (``_bad_dq_bitmask(..., keep_recovered_saturation=True)``).
    ``dq_for_satveto`` is a copy of ``dqarr`` with SATURATED cleared outside
    ``truly_lost``, for ``_filter_near_saturation``; ``dqarr`` is not modified.
    """
    sat_bit = dqarr.dtype.type(_L.dqflags.pixel['SATURATED'])
    fit_mask_add = np.asarray(truly_lost, dtype=bool) | (
        (dqarr & _L._bad_dq_bitmask(
            instrument, keep_recovered_saturation=True)) != 0)
    dq_for_satveto = np.where(truly_lost, dqarr, dqarr & ~sat_bit)
    return fit_mask_add, dq_for_satveto


def _prepare_frame_for_photometry(options, filtername, module, field, basepath,
                                  filename, proposal_id, *, exposurenumber,
                                  visit_id, vgroup_id, bg_boxsizes, use_webbpsf,
                                  pupil, resbg_path, satstar_label,
                                  satstar_flux_overrides=None,
                                  satstar_flux_drops=None,
                                  adopt_satstar_products=False):
    """Load a frame and produce everything a manual pass needs: scaled
    aperture/annulus, filename tokens, data + error + mask, the (cutout-
    re-origined) PSF grid, the SourceGrouper, and the satstar-subtracted
    ``nan_replaced_data`` + ``satstar_model_subtracted``.

    ``adopt_satstar_products`` (the m8 forced fill): use the ``satstar_label``
    phase's satstar catalog and model as that phase fitted them, without the
    PSF-core check or a forced refit (``load_or_make_satstar_catalog``'s
    ``adopt_existing``).

    Reuses the legacy primitives (``_L.*``).  Input reads use the ORIGINAL
    ``basepath`` (PSF cache, satstar psfs); outputs go to ``out_basepath``
    (the cutout tree when ``--cutout-region`` is set), returned in the context.

    Mirrors the setup half of ``do_photometry_step`` but omits the legacy
    iteration-label seed inference and diagnostics; the manual path builds its
    own seeds and (for cutouts) PNG diagnostics are suppressed anyway.
    """
    fwhm_tbl = Table.read(_L.fwhm_table_path())
    row = fwhm_tbl[fwhm_tbl['Filter'] == filtername]
    fwhm_pix = float(row['PSF FWHM (pixel)'][0])
    aperture_radius_pix = 2.0 * fwhm_pix
    localbkg_inner = max(6, int(round(aperture_radius_pix + 0.5 * fwhm_pix)))
    localbkg_outer = localbkg_inner + max(4, int(round(fwhm_pix)))

    desat = '_unsatstar' if options.desaturated else ''
    bgsub = _bgsub_token(options)
    epsf_ = ("_epsf" if options.epsf else "") + hybrid_psf_token()
    exposure_ = f'_exp{exposurenumber:05d}' if exposurenumber is not None else ''
    visitid_ = f'_visit{int(visit_id):03d}' if visit_id is not None else ''
    vgroupid_, _vgnum = _L.normalize_vgroup_id(vgroup_id)
    blur_ = "_blur" if options.blur else ""
    group = "_group" if options.group else ""

    # cutout prep (rewrites filename to the cropped copy; redirects outputs)
    cutout_label = ''
    out_basepath = basepath
    cx0, cy0 = 0, 0
    original_filename = filename
    if getattr(options, 'cutout_region', ''):
        cutout_label, filename, out_basepath, cx0, cy0 = _L._prepare_cutout_input(
            filename, basepath, filtername, options)
    cutout_active = bool(cutout_label)

    if getattr(options, 'inject_stars', ''):
        # Reference-field truth (photometry/injection.py): add the table's stars
        # to the cropped copy ON DISK, so the cutout data i2d, the residual
        # mosaics and every phase's fit all see them.
        if not cutout_active:
            raise ValueError("--inject-stars rewrites frame pixels; it is only "
                             "allowed together with --cutout-region")
        _inject_reference_stars(options, filename, original_filename, filtername,
                                module, proposal_id, field, basepath,
                                use_webbpsf, cx0, cy0)

    fh, im1, data, wht, err, instrument, telescope, obsdate = _L.load_data(filename)
    inst_token = instrument.lower()
    # THE per-frame astrometric WCS: every catalog RA/Dec in this run comes from
    # it.  Read the GWCS (ASDF extension), not the SCI header's SIP fit -- SIP
    # is only a fitted approximation of the true distortion, and on frames
    # written before the tight-fit change it is 5-8 mas off in a
    # position-dependent way that differs per detector (see frame_wcs).  Falls
    # back to the SIP WCS, with a warning, if the product has no GWCS.
    ww = frame_wcs(filename)

    background_map = None
    original_data = data.copy()  # manual residuals are built vs the pristine data

    if options.bgsub:
        bkg = Background2D(data, box_size=bg_boxsizes[filtername.lower()],
                           bkg_estimator=MedianBackground())
        background_map = bkg.background
        zeros = data == 0
        data = data - bkg.background
        data[zeros] = 0

    if resbg_path:
        # Subtract a reprojected smoothed-residual background mosaic (m3/m4/m5).
        from reproject import reproject_interp
        if not os.path.exists(resbg_path):
            raise ValueError(f"manual resbg subtraction needs {resbg_path} to exist")
        with fits.open(resbg_path) as bgh:
            bg_hdu = bgh['SCI'] if 'SCI' in [h.name for h in bgh] else bgh[0]
            # A bg built from other frames (destreak vs align) leaves their
            # sky-level difference in every pixel after subtraction (#1130).
            if getattr(options, 'each_suffix', None):
                _bg_state = _check_bg_frame_suffix(
                    bg_hdu.header, _resolve_each_suffix(options, filtername),
                    label=os.path.basename(resbg_path))
                if _bg_state == 'unstamped':
                    print(f"[manual] {os.path.basename(resbg_path)} has no "
                          f"{BG_FRAME_SUFFIX_KEY} stamp; its frame lineage "
                          f"is not checked", flush=True)
            bg_wcs = wcs.WCS(bg_hdu.header)
            # MEMORY: crop the full-mosaic bg (~8766x11574) to just this frame's footprint
            # (+margin) BEFORE loading/reprojecting.  Reprojecting the whole mosaic in every
            # parallel worker was the OOM driver; a ~2k cutout is ~20x smaller per op.  Fall
            # back to the full mosaic only if the crop can't be computed.
            ny, nx = data.shape
            try:
                foot = ww.calc_footprint(axes=(nx, ny))            # sky corners (deg), shape (4,2)
                bx, by = bg_wcs.world_to_pixel_values(foot[:, 0], foot[:, 1])
                m = 64
                x0 = max(int(np.floor(np.nanmin(bx))) - m, 0)
                x1 = min(int(np.ceil(np.nanmax(bx))) + m, bg_hdu.shape[1])
                y0 = max(int(np.floor(np.nanmin(by))) - m, 0)
                y1 = min(int(np.ceil(np.nanmax(by))) + m, bg_hdu.shape[0])
                if x1 - x0 < 2 or y1 - y0 < 2:
                    raise ValueError("degenerate bg crop")
                bg_data = bg_hdu.section[y0:y1, x0:x1].astype(float)  # .section = read only the cutout
                bg_wcs = bg_wcs[y0:y1, x0:x1]
            except Exception as _e:
                print(f"[manual] bg crop failed ({_e}); reprojecting full mosaic", flush=True)
                bg_data = bg_hdu.data.astype(float)
        # reproject needs a real astropy/APE-14 WCS as the output grid; hand it
        # the frame's FITS WCS.  This is a background map, not astrometry --
        # the SIP fit residual is far below anything a background gradient cares
        # about.
        bg_reproj, _ = reproject_interp((bg_data, bg_wcs),
                                        getattr(ww, 'fits_wcs', ww),
                                        shape_out=data.shape)
        del bg_data
        bg_finite = np.where(np.isfinite(bg_reproj), bg_reproj, 0.0)
        zeros = data == 0
        data = data - bg_finite
        data[zeros] = 0
        background_map = bg_finite
        # median(frame - bg) is ~0 when the bg came from these frames; a
        # lineage mismatch shows up here as the sky-level difference (#1130).
        _good = ~zeros & np.isfinite(data)
        _med_after = float(np.median(data[_good])) if _good.any() else float('nan')
        print(f"[manual] subtracted reprojected smoothed-bg {os.path.basename(resbg_path)} "
              f"(sum={float(np.nansum(bg_finite)):.3e}, "
              f"median(frame-bg)={_med_after:.4g})", flush=True)

    # What LocalBackground will actually be measured on.  `local_bkg` means a
    # different physical quantity at m4 (raw frame) and m5 (smoothed-residual
    # background already removed) -- measured on brick F182M nrca1 exp1, its
    # median goes 4.43/4.45/4.40/4.42 at m1-m4 to 0.42/0.45/0.44 at m5-m7 --
    # and nothing in the catalog recorded which one you were looking at.
    _basis = []
    if options.bgsub:
        _basis.append('bgsub')
    if resbg_path:
        _basis.append('resbgsub')
    bkg_basis = '+'.join(_basis) if _basis else 'raw'

    data = data.astype('float32')

    grid, _psf_model = _L.get_psf_model(
        filtername, proposal_id, field, module=module, use_webbpsf=use_webbpsf,
        use_grid=options.each_exposure, blur=options.blur, target=options.target,
        obsdate=obsdate, basepath='/blue/adamginsburg/adamginsburg/jwst/',
        psf_cache_dir=os.path.join(basepath, 'psfs'), instrument=instrument)
    dao_psf_model = grid
    if cutout_active and (cx0 or cy0):
        dao_psf_model = _reorigin_psf_grid(dao_psf_model, cx0, cy0)
        print(f"[manual] CUTOUT: re-origined PSF grid by (-{cx0}, -{cy0})", flush=True)
    dao_psf_model.flux.min = 0

    dq, weight, bad = _L.get_uncertainty(
        err, data, wht=wht, dq=im1['DQ'].data if 'DQ' in im1 else None)

    # SourceGrouper.min_separation is a grouping RADIUS: sources closer than it
    # are fit jointly.  Default 2*FWHM leaves pairs >2*FWHM apart as singletons,
    # so close blends (e.g. sickle S2 + neighbor at 2.36*FWHM) are fit
    # independently and over-subtract in the valley between them.  Raise the
    # multiplier (--manual-group-min-sep-fwhm) to jointly fit wider pairs.
    _grp_mult = float(mopt(options, 'manual_group_min_sep_fwhm'))
    _grp_sep = _grp_mult * fwhm_pix
    # resolve_max_group_size rejects the ambiguous 0; None == 'unlimited' (no cap).
    _max_group_size = _L.resolve_max_group_size(
        getattr(options, 'max_group_size', 'unlimited'))
    # CappedSourceGrouper partitions with a KD-tree (identical to photutils
    # SourceGrouper, without its O(N^2) fclusterdata distance matrix: 26 GB
    # at the 80769 seeds of the densest sgrb2 F300M m7 frame); max_size=0 is
    # the uncapped partition.
    grouper = _L.CappedSourceGrouper(_grp_sep, max_size=_max_group_size or 0)
    if _max_group_size is None:
        if manual_group_fit_enabled(options):
            print("[manual] WARNING: grouped fitting with --max-group-size="
                  "unlimited: dense fields can form 50-100+ source groups whose "
                  "joint fit cost grows ~cubically; the default cap is 10.",
                  flush=True)

    kernel = Gaussian2DKernel(x_stddev=fwhm_pix / 2.355)
    mask = np.isnan(data) | bad
    dqarr = im1['DQ'].data if 'DQ' in im1 else None
    tl_in_fit = bool(getattr(options, 'truly_lost_saturation_in_fit', False))
    sat_bit = int(_L.dqflags.pixel['SATURATED'])
    if dqarr is not None:
        # TRULY-LOST vs recovered saturation.  The cal/crf SATURATED flag marks
        # any pixel saturated in ANY ramp group, but a late-group saturation with
        # a good group 0 is RECOVERED by the ramp fit (valid rate, no
        # DO_NOT_USE).  Restrict is_saturated to the truly-lost core
        # (SATURATED & DO_NOT_USE) so it agrees with the set the satstar FINDER
        # uses (find_saturated_stars); reads only this frame's DQ, no ramp file.
        # The MIRI-only, opt-in first-group correction is kept as a subordinate
        # pre-pass for older products where DO_NOT_USE is absent.
        #
        # SCOPE, measured -- do not restate the #418 rationale without reading
        # this.  As wired today the restriction reaches `data_` (and hence the
        # interpolated detection image) and NOTHING ELSE:
        #   * the fit `mask` is unchanged, because two lines below it ORs in
        #     `_bad_dq_bitmask(instrument)`, which lists SATURATED for BOTH
        #     instruments and puts every any-group pixel straight back;
        #   * `_filter_near_saturation` is handed the unmodified `dqarr` and
        #     recomputes `(dq & SATURATED)` itself, so the near-sat veto still
        #     fires on recovered pixels.
        # Both pinned in photometry/tests/test_truly_lost_saturation.py.
        # `--truly-lost-saturation-in-fit` (default off, #567) extends the
        # restriction to the fit mask and to the DQ handed to the veto.
        # How much this removes is a property of the REDUCTION, not of the
        # instrument: every band reduced with jwst <= 1.20.2 has SATURATED and
        # DO_NOT_USE coextensive (no-op), while current products keep a median
        # 15.7% of the mask on both NIRCam and MIRI.  See
        # scripts/analysis/truly_lost_saturation_census.py.
        dqarr = _L.correct_dq_first_group_saturation(dqarr, filename, instrument)
        # MIRI_USABLE_SLOPE_DQ (default on): SATURATED only where the ramp has
        # no usable slope.  It reaches the fit mask and the near-sat veto too,
        # because both read `dqarr` below.
        dqarr = miri_saturation_dq.keep_usable_slopes(dqarr, filename, instrument)
        truly_lost = _L.truly_lost_saturated_mask(dqarr)
        is_saturated = truly_lost
        # A real saturated core sits at/near the detector saturation level; but
        # JUMP/persistence artifacts get mis-tagged SATURATED on UNsaturated
        # sources (e.g. W51 F480M star RA=290.929589 Dec=+14.504683: DQ=6
        # SATURATED|JUMP_DET on a 7x7 island peaking ~355, real F480M saturation
        # >1e4).  Masking those drops a seeded real star from EVERY frame's fit.
        # With --saturation-data-floor > 0, only treat a SATURATED pixel as
        # un-fittable when its data actually exceeds the floor; default 0 keeps
        # the original behaviour (mask all SATURATED).
        sat_floor = float(getattr(options, 'saturation_data_floor', -1.0))
        if sat_floor < 0:  # auto: per-filter default (0 for unlisted -> mask all)
            from jwst_gc_pipeline.reduction.saturated_star_finding import (
                SAT_SEVERITY_FLOOR)
            sat_floor = SAT_SEVERITY_FLOOR.get(filtername.lower(), 0.0)
        if sat_floor > 0:
            is_saturated = is_saturated & (np.nan_to_num(data) > sat_floor)
        data_ = data.copy()
        data_[is_saturated] = np.nan
        mask |= is_saturated
        if tl_in_fit:
            # Opt-in (#567): the fit mask and the near-sat veto see only the
            # truly-lost set.  `truly_lost` is taken before the data floor so
            # the SATURATED fallback inside truly_lost_saturated_mask (frames
            # with no DO_NOT_USE saturation) is honoured and sub-floor core
            # pixels are not released.
            fit_add, dq_for_satveto = _truly_lost_fit_products(
                dqarr, truly_lost, instrument)
            mask |= fit_add
            print(f"[manual] truly-lost-saturation-in-fit: fit mask keeps "
                  f"{int(truly_lost.sum())} of "
                  f"{int(((dqarr & sat_bit) != 0).sum())} SATURATED px "
                  f"(TLSATFIT=T)", flush=True)
        else:
            mask |= (dqarr & _L._bad_dq_bitmask(instrument)) != 0
            dq_for_satveto = dqarr
    else:
        data_ = data
        dq_for_satveto = dqarr
    # MIRI detector-edge detection guard: daofind otherwise fires on the sharp
    # good/bad boundary GRADIENT at the edge-glow rim, injecting spurious "stars"
    # at the footprint border into the per-frame -> MERGED catalog.  These are
    # dropped by the per-obs vetting (which checks the data_i2d footprint) but
    # the model_i2d is built from the MERGED fits, so they render as huge edge
    # blobs (brick F2550W: 74131-peak model sources hugging the border).  Dilate
    # the BORDER-CONNECTED masked region inward by a margin so detection/fit
    # cannot trigger within it; INTERIOR NaN holes (saturated cores) are left
    # untouched so real stars there survive.  A genuine star within the margin of
    # the detector edge is measured in the overlapping neighbour tile's interior.
    _edge_margin = int(os.environ.get('MIRI_EDGE_DETECT_MARGIN', 8))
    if 'miri' in inst_token and _edge_margin > 0:
        from scipy.ndimage import binary_dilation as _bdil, label as _lab
        _lbl, _nl = _lab(mask)
        if _nl:
            _bset = set(np.unique(np.concatenate(
                [_lbl[0, :], _lbl[-1, :], _lbl[:, 0], _lbl[:, -1]]))) - {0}
            if _bset:
                _border = np.isin(_lbl, list(_bset))
                mask = mask | _bdil(_border, iterations=_edge_margin)
    # interpolate_replace_nans(data_, kernel, convolve=convolve_fft), summed
    # directly at the NaN pixels instead of by two whole-frame FFTs (#1223).
    nan_replaced_data = replace_nans(data_, kernel)

    # --- saturated-star fit + subtract (per phase, namespaced by satstar_label) ---
    satstar_table = None
    satstar_model_subtracted = None
    fit_outside = getattr(options, 'fit_satstar_outside_fov', None)
    if fit_outside is None:
        fit_outside = not cutout_active
    if fit_outside:
        outside_star_pixels, outside_locked = _L.load_outside_fov_satstar_pixels(
            basepath, ww, data_shape=nan_replaced_data.shape, max_offset_arcsec=32.0)
    else:
        outside_star_pixels, outside_locked = [], False
    # Off-FOV forced-source position search radius (px).  0 when fully LOCKED
    # (hand-verified, no search).  Otherwise wide enough to reach the in-frame
    # diffraction spikes from the seed: a Spitzer prior is ~50 mas accurate but
    # the per-FRAME WCS can be ~0.3" (5 px) off the true star (field astrometry),
    # so a +/-5 px search hits its boundary and the spike-constrained amplitude
    # is never found (the over-sub clamp then has to rescue it).  +/-9 px (~0.6")
    # covers the observed frame-WCS offset with margin so the grid locks onto the
    # spikes and the amplitude is constrained by them, not just clamped.
    forced_grid_search_radius = 0 if outside_locked else 9
    satstar_file_suffix = f'{bgsub}{_iteration_token(satstar_label)}'
    # MIRI: feed the DEEP coadded data_i2d to the satstar seed gate so the
    # extended-emission phantom rejection (prominence + faint-core) is measured
    # on the noise-averaged coadd, not this single frame.  A per-frame measure
    # lets a phantom escape via one frame's noise spike (the cross-frame satstar
    # merge then keeps it).  This is the MANUAL-pipeline path (do_photometry_step
    # is the legacy non-manual path); both must plumb the coadd.  NIRCam: the
    # gate is MIRI-only inside get_saturated_stars, so this is a no-op there.
    _seed_gate_image = _seed_gate_wcs = None
    if module == 'mirimage':
        _di2d_path = (f'{basepath}/{filtername}/pipeline/{jw_prefix(proposal_id)}-'
                      f'o{field}_t001_{_L._inst_token(filtername)}_{pupil}-'
                      f'{filtername.lower()}-{module}_data_i2d.fits')
        if os.path.exists(_di2d_path):
            try:
                with fits.open(_di2d_path) as _dih:
                    _ext = 'SCI' if 'SCI' in [h.name for h in _dih] else 0
                    _seed_gate_image = _dih[_ext].data.astype(float)
                    _seed_gate_wcs = wcs.WCS(_dih[_ext].header)
            except Exception as _gex:
                print(f"[manual] satstar seed gate: could not load coadd "
                      f"{_di2d_path}: {_gex}", flush=True)
        else:
            print(f"[manual] satstar seed gate: coadd data_i2d not found "
                  f"({_di2d_path}); gate falls back to per-frame data", flush=True)
    # Extended-emission NIRCam: use the tight (1.5*FWHM) satstar position bound
    # so a large saturated core's per-frame fit cannot slide ~0.76" across the
    # NaN-masked core -> per-frame subtracted-model scatter -> coadd smear /
    # oversubtraction crater (the "one star modelled as a cluster" residual).
    # Env because get_saturated_stars is several call layers down; one cataloging
    # process runs one filter of one target, so a process-global env is safe.  A
    # user export of NIRCAM_SATSTAR_TIGHT_BOUND is respected (not overridden).
    _sat_is_miri = (module == 'mirimage'
                    or _L._instrument_from_filter(filtername) == 'MIRI')
    _sat_ext_nircam = _is_extended_emission(options) and not _sat_is_miri
    if 'NIRCAM_SATSTAR_TIGHT_BOUND' not in os.environ:
        os.environ['NIRCAM_SATSTAR_TIGHT_BOUND'] = '1' if _sat_ext_nircam else '0'
    # Merge one bright saturated star's DQ-fragmented cores (comparable-size
    # overlapping components) into one seed so it is fit ONCE per frame -> no
    # overlapping-PSF oversubtraction crater.  Ext-emission NIRCam only; a user
    # export is respected.
    if 'SATSTAR_COMPONENT_OVERLAP_FRAC' not in os.environ:
        os.environ['SATSTAR_COMPONENT_OVERLAP_FRAC'] = '0.5' if _sat_ext_nircam else '0'
    # PARTNER-BAND SEEDS (Phase A1, opt-in --satstar-partner-seed): positions
    # accepted as satstars in the near-degenerate partner band; fixes
    # one-band-repaired colors (asymmetric substitution).  Consolidated
    # partner catalog preferred; per-frame accepted catalogs as fallback.
    _partner_sky = None
    if bool(getattr(options, 'satstar_partner_seed', False)):
        from astropy.coordinates import SkyCoord
        from jwst_gc_pipeline.photometry.saturation_continuity import DEGENERATE_PAIRS
        _pmap = {}
        for _a, _b in DEGENERATE_PAIRS:
            _pmap[_a] = _b
            _pmap[_b] = _a
        _partner = _pmap.get(filtername.lower())
        if _partner:
            _pfiles = _partner_satstar_seed_files(
                basepath, _partner, proposal_id, field, phase=satstar_label,
                frame_variants=_frame_variants_of_paths([original_filename]))
            _parts = []
            for _pf in _pfiles:
                try:
                    _pt = Table.read(_pf)
                except (OSError, ValueError) as _perr:
                    print(f"[manual] partner-band satstar seeds: unreadable "
                          f"{_pf}: {_perr}", flush=True)
                    continue
                if len(_pt) and 'skycoord_fit' in _pt.colnames:
                    _parts.append(SkyCoord(_pt['skycoord_fit']))
            if _parts:
                from astropy.coordinates import concatenate as _sc_concat
                _partner_sky = (_sc_concat(_parts) if len(_parts) > 1
                                else _parts[0])
                print(f"[manual] partner-band satstar seeds: {len(_partner_sky)} "
                      f"position(s) from {_partner} ({len(_pfiles)} file(s))",
                      flush=True)
            else:
                print(f"[manual] partner-band satstar seeds: no {_partner} "
                      f"satstar catalogs found yet (first pass?); seeding "
                      f"skipped", flush=True)
    # SIBLING-EXPOSURE SEEDS (#925 item 3, --satstar-sibling-seed): the SAME
    # band's consolidated satstar positions, so an exposure that saw this star
    # below its saturation threshold still measures it and the star gets a real
    # cross-exposure position scatter.  o132: 15.3% (F480M) / 14.7% (F212N) of
    # star-exposures are covered by an exposure that produced no row, and ~70%
    # of the single-measurement stars are covered by more than one exposure.
    #
    # Rows produced this way are POSITION-ONLY: they join the position ensemble
    # and are barred from flux_fit, the dedup representative and
    # replace_saturated, so this cannot add photometry to the catalog.
    #
    # Seeds come from the PREVIOUS iteration's consolidated catalog (the
    # pipeline re-runs the finder at every m-token), so no extra pass is needed
    # and the first pass of a band simply has nothing to seed from.
    _sibling_sky = None
    if bool(getattr(options, 'satstar_sibling_seed', False)):
        from jwst_gc_pipeline.photometry.merge_catalogs import (
            satstar_sibling_seed_positions)
        # Selection (and the position-only exclusion that bounds it) lives in
        # merge_catalogs so it is testable without a pipeline run.
        _sibling_sky = satstar_sibling_seed_positions(
            filtername, basepath, proposal_id=proposal_id, field=field)
    # Satstar position lock for extended-emission NIRCam, limited to large cores
    # (see _default_nircam_satstar_lock_env).  A user export is respected.
    _default_nircam_satstar_lock_env(os.environ, _sat_ext_nircam)
    # Cap a satstar's model to its frame0-RECOVERED core data (a recovered core is
    # not clipped, so the data is the true flux): stops an extended blob / mildly-
    # saturated star seeded as a satstar from extrapolating a huge flux -> crater.
    # Deeply-saturated (truly-lost/clipped) cores are left uncapped.  Ext-NIRCam.
    if 'NIRCAM_SATSTAR_RECOVERED_CAP' not in os.environ:
        os.environ['NIRCAM_SATSTAR_RECOVERED_CAP'] = '1' if _sat_ext_nircam else '0'
    # Add the local background scatter to the satstar fit errors (crf ERR has
    # read + Poisson noise only, so a crowded/nebular background dominates chi2
    # and the star comes out faint).  Ext-NIRCam only.  Set only when enabling,
    # so other fields keep their satstar cache keys.  A user export is respected.
    if _sat_ext_nircam and 'SATSTAR_ERR_BKG_SCATTER' not in os.environ:
        os.environ['SATSTAR_ERR_BKG_SCATTER'] = '1'
    satstar_table = _L.load_or_make_satstar_catalog(
        filename, path_prefix=f'{basepath}/psfs',
        use_merged_psf_for_merged=(module == 'merged'),
        overwrite=bool(outside_star_pixels),
        outside_star_pixels=outside_star_pixels, outside_star_fit_box=512,
        forced_grid_search_radius=forced_grid_search_radius,
        flux_overrides=satstar_flux_overrides,
        flux_drops=satstar_flux_drops,
        oversub_clamp_percentile=float(getattr(
            options, 'satstar_oversub_clamp_percentile', 10.0)),
        file_suffix=satstar_file_suffix,
        seed_gate_image=_seed_gate_image, seed_gate_wcs=_seed_gate_wcs,
        # ZEROFRAME deblend of merged saturated cores (gc2211 crowded GC fields).
        # Opt-in via --deblend-satstars; auto-degrades to legacy where the frame
        # has no sibling _ramp.fits ZEROFRAME.  See gc2211-zeroframe-satcore-deblend.
        deblend_with_zeroframe=bool(getattr(options, 'deblend_satstars', False)),
        partner_sky=_partner_sky,
        sibling_sky=_sibling_sky,
        # Saturated-core recovery signature: the satstar CATALOG is cached
        # skip-if-exists, but --satstar-zeroframe-recover / --satstar-ramp-recover
        # change the FIT (they de-saturate the core data before the wing fit).
        # Without keying the cache on that config, a re-catalog toggling recovery
        # silently reuses the pre-recovery catalog and the recovery never reaches
        # the merged/m8 photometry.  Stamp+check this signature so a config change
        # forces a rebuild.  (Diagnosed on brick 2026-07: a full recovery re-run
        # left the m8 satstar mags byte-identical because the 07-25 caches were
        # reused.)
        recovery_signature=_satstar_recovery_signature(options, filename),
        adopt_existing=adopt_satstar_products)
    satstar_rejected_path = filename.replace(
        '.fits', f'{satstar_file_suffix}_satstar_rejected.fits')
    # Satstar implied-peak-gate hand-off (#925), NIRCam, all targets: the gate
    # judged these stars unsaturated and handed them to daophot, but their
    # cores carry any-group SATURATED DQ.  Those late-group pixels have a valid
    # rate (finite SCI/ERR, no DO_NOT_USE), yet the fit mask and the satstar
    # fill below treat them as lost -- gc-treasury F480M rejects have 12-65 px
    # SAT cores, larger than the 5x5 daophot fit box, so the fit had no pixels
    # and the core data were overwritten with the (zero) satstar model.  Give
    # those pixels back to the fit, only around handed-off stars.
    handoff_xy, handoff_radius = None, 0.0
    handoff_restore = None
    # resolved DAOPHOT_HANDOFF_UNACCEPTED_SAT for this frame, recorded in the
    # per-frame catalog header (HNDOFFSA); MIRI never hands off
    handoff_unaccepted_sat = False
    if dqarr is not None and 'miri' not in inst_token:
        _unacc_default = _unaccepted_sat_handoff_default(options)
        handoff_unaccepted_sat = (
            _handoff_env_flag('DAOPHOT_HANDOFF_UNACCEPTED_SAT', _unacc_default)
            and _daophot_handoff_in_filter_scope(filtername))
        # DAOPHOT_HANDOFF_UNACCEPTED_SAT (default on for the targets in
        # _DAOPHOT_HANDOFF_UNACCEPTED_SAT_TARGETS, off elsewhere; an export
        # wins): also hand off EVERY SATURATED component without an accepted
        # satstar, including the ones the pre-fit severity gate dropped
        # before any rejected-table row was written (see
        # _unaccepted_sat_component_xy).  Components with no finite raw-SCI
        # pixel are left alone, and so are components below the hand-off's
        # own data floor (env DAOPHOT_HANDOFF_DATA_FLOOR, default 0; the
        # satstar finder's SATSTAR_DATA_FLOOR is not used).  Limited to the
        # bandpasses in DAOPHOT_HANDOFF_FILTERS when that is set.
        handoff_xy, handoff_radius = _daophot_handoff_xy(
            dqarr, original_data, satstar_table, satstar_rejected_path,
            fwhm_pix,
            unaccepted_sat_default=_unacc_default,
            label='manual', filtername=filtername)
        if handoff_xy is not None:
            # Opt-in (env DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM): restore
            # in components that also hold an accepted satstar, outside a
            # radius around its centre (merged LW components, #1125).
            handoff_restore = _handoff_restore_pixels(
                dqarr, data, bad, handoff_xy, satstar_table, fwhm_pix,
                accepted_excl_fwhm=(
                    _daophot_handoff_restore_accepted_excl_fwhm(filtername)),
                label='manual')
            n_restore = int(handoff_restore.sum())
            if n_restore:
                mask = mask & ~handoff_restore
                print(f"[manual] gate-reject hand-off: returned {n_restore} "
                      f"late-group SATURATED pixel(s) with a valid rate to the "
                      f"fit around {len(handoff_xy)} star(s)", flush=True)
            else:
                handoff_restore = None
        # The resbg map has a negative hole at each handed-off saturated core;
        # take the pedestal it adds back out of the fitted data.
        nan_replaced_data, _clip_msg = _apply_handoff_resbg_clip(
            nan_replaced_data, background_map, handoff_xy, resbg_path)
        if _clip_msg:
            print(_clip_msg, flush=True)
    ext_model = filename.replace('.fits', f'{satstar_file_suffix}_extended_satstar_model.fits')
    sat_model = filename.replace('.fits', f'{satstar_file_suffix}_satstar_model.fits')
    if os.path.exists(ext_model):
        sat_model = ext_model
    if os.path.exists(sat_model):
        try:
            sm = fits.getdata(sat_model).astype(float)
        except (OSError, ValueError) as exc:
            print(f"[manual] could not read satstar model {sat_model}: {exc}", flush=True)
        else:
            if sm.shape == nan_replaced_data.shape:
                finite_model = np.where(np.isfinite(sm), sm, 0.0)
                if dqarr is not None:
                    if tl_in_fit:
                        # `--truly-lost-saturation-in-fit` (#567): the flag
                        # un-masks the recovered pixels so the fit reads them;
                        # filling them from the satstar model (0 away from an
                        # accepted satstar) would hand the fit zeros instead of
                        # their valid rate.  Only the truly-lost set is filled.
                        was_sat = np.asarray(truly_lost, dtype=bool)
                    else:
                        was_sat = (dqarr & _L.dqflags.pixel['SATURATED']) != 0
                    if handoff_restore is not None:
                        # keep the handed-off stars' measured cores
                        was_sat = was_sat & ~handoff_restore
                    nan_replaced_data = _fill_saturated_pixels(
                        filename, data, dqarr, was_sat, finite_model,
                        nan_replaced_data, options)
                nan_replaced_data = nan_replaced_data - finite_model
                satstar_model_subtracted = finite_model
                print(f"[manual] subtracted satstar model {os.path.basename(sat_model)} "
                      f"(sum={float(np.nansum(finite_model)):.3e})", flush=True)

    return types.SimpleNamespace(
        fwhm_pix=fwhm_pix, aperture_radius_pix=aperture_radius_pix,
        localbkg_inner=localbkg_inner, localbkg_outer=localbkg_outer,
        desat=desat, bgsub=bgsub, epsf_=epsf_, blur_=blur_, group=group,
        exposure_=exposure_, visitid_=visitid_, vgroupid_=vgroupid_,
        inst_token=inst_token, im1=im1, ww=ww, data=data, err=err, bad=bad,
        dqarr=dqarr, dq_for_satveto=dq_for_satveto,
        truly_lost_in_fit=(tl_in_fit and dqarr is not None), mask=mask,
        nan_replaced_data=nan_replaced_data, dao_psf_model=dao_psf_model, grouper=grouper,
        satstar_table=satstar_table, satstar_model_subtracted=satstar_model_subtracted,
        satstar_rejected_path=satstar_rejected_path,
        handoff_xy=handoff_xy, handoff_radius=handoff_radius,
        handoff_restore=handoff_restore,
        handoff_unaccepted_sat=handoff_unaccepted_sat,
        original_data=original_data, background_map=background_map,
        bkg_basis=bkg_basis,
        out_basepath=out_basepath, filename=filename,
        proposal_id=proposal_id, field=field, filtername=filtername,
        module=module, pupil=pupil)


def _attach_residual_background(result, residual, ctx, options, label=''):
    """Add ``modelsub_bkg``/``modelsub_bkg_rms``/``modelsub_bkg_npix`` to a
    per-frame catalog, plus the ``local_bkg`` basis alias and ``LBKGBASE``.

    Measured on the star-subtracted residual, so it traces the extended
    emission at each source rather than the surrounding stars.  See
    ``photometry/residual_background.py`` for why this is kept separate from
    photutils' annulus ``local_bkg`` instead of replacing it.

    FAIL-SOFT: this is a diagnostic column set.  A failure here must not lose a
    frame's photometry, so the columns are simply absent if it cannot run.
    """
    # Guard on BOTH columns the body reads: guarding only x_fit let a table
    # without y_fit raise KeyError straight out of a function whose contract is
    # "never costs a frame its photometry".
    if not {'x_fit', 'y_fit'} <= set(result.colnames) or len(result) == 0:
        return result
    # The local_bkg alias and LBKGBASE describe photutils' OWN column and cost
    # nothing to compute, so they are written before the enable check:
    # --no-residual-background disables the footprint measurement, not the
    # record of which array local_bkg was measured on.
    try:
        basis = str(getattr(ctx, 'bkg_basis', 'raw'))
        result.meta['LBKGBASE'] = (basis, 'array LocalBackground was measured on')
        if 'local_bkg' in result.colnames:
            result[local_bkg_column_name(basis)] = np.asarray(
                result['local_bkg'], dtype=float)
    except (KeyError, AttributeError, TypeError, ValueError) as exc:
        print(f"[{label}] local_bkg alias skipped: {type(exc).__name__}: {exc}",
              flush=True)

    try:
        if not bool(mopt(options, 'manual_residual_background')):
            return result
        box = int(mopt(options, 'manual_residual_background_box')
                  or MANUAL_DEFAULTS['manual_residual_background_box'])
        mean, rms, npix = measure_footprint_background(
            residual, np.asarray(result['x_fit'], dtype=float),
            np.asarray(result['y_fit'], dtype=float),
            box=box, mask=getattr(ctx, 'mask', None))
    except (ValueError, IndexError, TypeError, KeyError, AttributeError) as exc:
        print(f"[{label}] residual-footprint background skipped: "
              f"{type(exc).__name__}: {exc}", flush=True)
        return result
    result['modelsub_bkg'] = mean
    result['modelsub_bkg_rms'] = rms
    result['modelsub_bkg_npix'] = npix
    result.meta['MSBKGBOX'] = (box, 'model-subtracted background footprint (px)')
    result.meta['MSBKGSRC'] = ('raw-satstar-starmodel',
                               'modelsub_bkg is stage-INVARIANT by construction')

    n_ok = int(np.isfinite(mean).sum())
    print(f"[{label}] model-subtracted background ({box}x{box}): "
          f"{n_ok}/{len(result)} measured, median "
          f"{np.nanmedian(mean) if n_ok else float('nan'):.4g}; "
          f"local_bkg basis={basis!r} -> {local_bkg_column_name(basis)}",
          flush=True)
    return result


def _satstar_footprint_nan_mask(dqarr, satstar_model, min_model=20.0):
    """Pixels a per-frame satstar residual should report as NOT MEASURED.

    DQ-SATURATED pixels under a subtracted accepted-satstar model.  85% of the
    flagged pixels keep a ramp-fit rate from the early, unsaturated groups (62%
    of those from group 0 alone) and ~15% are NaN, while the subtracted model
    is calibrated on the multi-group wing rates, so ``rate - model`` is not a
    measurement of the star residual there (o102 F480M, 12 frames: median
    peak |residual| within 1" of the accepted satstars 144 / 318 / 679 MJy/sr
    over the three flux terciles).  ``min_model`` (MJy/sr) keeps the flagged
    pixels of unmodelled / gate-rejected saturated stars out of the mask.

    Parameters
    ----------
    dqarr : ndarray of int, or None
        The frame's DQ array.
    satstar_model : ndarray, or None
        The accepted-satstar model subtracted from the data (MJy/sr).
    min_model : float
        A flagged pixel is masked only where the model exceeds this.

    Returns
    -------
    ndarray of bool, or None
        True where the residual is not a measurement; None when either input
        is None (no satstar model was subtracted, so there is nothing to mask).
    """
    if dqarr is None or satstar_model is None:
        return None
    flagged = (np.asarray(dqarr) & _L.dqflags.pixel['SATURATED']) != 0
    return flagged & (np.asarray(satstar_model) > float(min_model))


#: Passes ``_save_manual_pass`` writes a residual for (``m12`` is the driver
#: phase that runs m1 and m2; it is not a pass label).
_RESID_NAN_PASS_LABELS = ('m1', 'm2', 'm3', 'm4', 'm5', 'm6', 'm7')


def _resid_nan_satstar_passes():
    """Manual passes whose written residual reports the satstar footprint as NaN.

    Env ``GC_RESID_NAN_SATSTAR_PASSES`` lists iteration labels, comma- or
    space-separated (``m7`` or ``m6,m7``); unset or blank gives ``('m7',)``.
    The m3-m6 residuals seed the next pass's detection and its background
    application, and only the m7 residual has been run with NaN in it (o102,
    F480M and F212N), so the NaN is scoped to m7 until the earlier passes
    are validated.

    Returns
    -------
    tuple of str

    Raises
    ------
    ValueError
        A listed label is not a manual-pass label (``m1`` ... ``m7``).  A typo
        would otherwise switch the NaN off for every pass without a word.
    """
    raw = os.environ.get('GC_RESID_NAN_SATSTAR_PASSES', '')
    passes = tuple(tok.lower() for tok in raw.replace(',', ' ').split())
    bad = [tok for tok in passes if tok not in _RESID_NAN_PASS_LABELS]
    if bad:
        raise ValueError(
            f"GC_RESID_NAN_SATSTAR_PASSES={raw!r}: {bad} not manual-pass "
            f"labels (any of {', '.join(_RESID_NAN_PASS_LABELS)}, e.g. 'm7' "
            f"or 'm6,m7'; unset applies the NaN to m7 only)")
    return passes or ('m7',)


def _resid_nan_satstar_min_model():
    """Model floor (MJy/sr) for ``_satstar_footprint_nan_mask`` in the writer.

    Env ``GC_RESID_NAN_SATSTAR_MIN_MODEL``; unset or blank gives 20.

    Raises
    ------
    ValueError
        The value is not a finite number >= 0.
    """
    raw = os.environ.get('GC_RESID_NAN_SATSTAR_MIN_MODEL', '')
    if not raw.strip():
        return 20.0
    try:
        floor = float(raw)
    except ValueError:
        floor = np.nan
    if not (np.isfinite(floor) and floor >= 0):
        raise ValueError(
            f"GC_RESID_NAN_SATSTAR_MIN_MODEL={raw!r} is not a finite number "
            f">= 0 (MJy/sr; unset gives 20)")
    return floor


def _resid_nan_satstar_applies(iteration_label):
    """Whether the residual written for ``iteration_label`` gets the NaN.

    Needs env ``GC_RESID_NAN_SATSTAR_FOOTPRINT`` on (default OFF: unset, the
    written residual is what it was before this switch existed) and the label
    in ``_resid_nan_satstar_passes()``.  The pass list is read only when the
    switch is on, so a stray ``GC_RESID_NAN_SATSTAR_PASSES`` cannot break a
    default run.  The on/off value follows the hand-off convention
    (``_handoff_env_flag``): any other value raises.
    """
    if not _handoff_env_flag('GC_RESID_NAN_SATSTAR_FOOTPRINT', False):
        return False
    return iteration_label in _resid_nan_satstar_passes()


def _perframe_product_stub(ctx, iter_, label_=''):
    """Path stem of a manual pass's per-frame residual and model images
    (``{stub}_residual.fits``, ``{stub}_model.fits``); ``iter_`` is the
    iteration token and ``label_`` the merge-label token
    (``naming.perframe_label_token``; ``''`` is the legacy name).  The PSF
    token is ``ctx.epsf_``, so a reader that builds ``ctx`` the way the writer
    did finds the writer's files."""
    return (f'{ctx.out_basepath}/{ctx.filtername}/pipeline/'
            f'{jw_prefix(ctx.proposal_id)}-o{ctx.field}_t001_'
            f'{ctx.inst_token}_{ctx.pupil}-{ctx.filtername.lower()}-{ctx.module}'
            f'{ctx.visitid_}{ctx.vgroupid_}{ctx.exposure_}{ctx.desat}{ctx.bgsub}'
            f'{ctx.epsf_}{ctx.blur_}{ctx.group}{iter_}_daophot_basic{label_}')


def _final_phase_frame_products(ctx, frame_kwargs, merge_label=None):
    """``(model path, catalogue path)`` of the final real phase's products for
    the frame ``ctx`` prepares, for the m8 forced fill's neighbour subtraction.

    The phase is the frame kwargs' ``satstar_label`` (the phase whose satstar
    products the fill subtracts).  The model is the star-only image of
    ``_save_manual_pass``; the catalogue is the unvetted per-frame table that
    ``save_photutils_results`` wrote, with the same tokens.

    ``merge_label`` is the label of the mosaic being filled.  The pair that
    label's pass wrote (``naming.perframe_label_token``) is returned when its
    model exists, else the legacy (untokened) pair, which a run from before
    the label token wrote.  Another label's fit of the frame is never read:
    the per-label readers' rule (``naming.choose_perframe_variants``)."""
    phase = frame_kwargs['satstar_label']
    iter_ = _iteration_token(phase)
    options = frame_kwargs['options']
    obs_ = _L._obs_token_from_options(options)

    def _pair(label_):
        catalog = (f'{ctx.out_basepath}/{ctx.filtername}/'
                   f'{ctx.filtername.lower()}_{ctx.module}{obs_}{ctx.visitid_}'
                   f'{ctx.vgroupid_}{ctx.exposure_}{ctx.desat}{ctx.bgsub}'
                   f'{ctx.epsf_}{ctx.blur_}{ctx.group}{iter_}_daophot_basic'
                   f'{label_}.fits')
        return f'{_perframe_product_stub(ctx, iter_, label_)}_model.fits', catalog

    label_ = perframe_label_token(phase, merge_label)
    if label_:
        own = _pair(label_)
        if os.path.exists(own[0]):
            return own
    return _pair('')


def _save_manual_pass(ctx, result, modsky, options, iteration_label, detector):
    """Write the per-frame catalog (``save_photutils_results``) + residual +
    model for one manual pass, with the manual ``_m{N}`` iteration token.  The
    residual is built against the pristine (pre-bg-subtraction) data minus the
    satstar model minus the source model, so the smoothed-bg / mergedcat steps
    see star-subtracted residuals with the extended background retained.

    At m3..m7 all three names carry the pass's merge label
    (``naming.perframe_label_token``, ``ctx.prov_merge_label``): the module
    pass and the ``merged`` pass fit the same frame on label-scoped inputs, and
    a detector-only name let the later one overwrite the earlier.  The catalog
    header records the label and the label-scoped inputs (MERGELBL, SEEDCAT,
    RESBG) at every phase.
    """
    iter_ = _iteration_token(iteration_label)
    bp = ctx.out_basepath
    merge_label = getattr(ctx, 'prov_merge_label', None)
    label_ = perframe_label_token(iteration_label, merge_label)

    # Model-subtracted footprint background (Jay Anderson 3x3 convention).  Built from
    # the SAME residual that is written below -- pristine data minus the satstar
    # model minus the star-only model -- so it measures the extended emission at
    # the source position, which photutils' LocalBackground cannot report
    # because it runs on the array being fit.  Diagnostic only; nothing here feeds back
    # into the flux fit.  Computed BEFORE save_photutils_results because that
    # function drops rows with bad x_fit, and the columns must be filtered with
    # them rather than misaligned afterwards.
    _resbkg_base = (ctx.original_data if ctx.satstar_model_subtracted is None
                    else ctx.original_data - ctx.satstar_model_subtracted)
    _residual_for_bkg = _resbkg_base - modsky
    _attach_residual_background(result, _residual_for_bkg, ctx, options, label=iteration_label)
    # provenance: gc-treasury hands unaccepted SATURATED components to daophot
    # by default, so its trees can hold catalogs from both regimes
    result.meta['HNDOFFSA'] = (bool(getattr(ctx, 'handoff_unaccepted_sat', False)),
                               'unaccepted SATURATED comps handed to daophot')
    # provenance: which pass wrote this file and on which label-scoped inputs.
    # Before these keys a surviving file could not say which of two fits it
    # was (the m3..m7 cross-label overwrite).
    result.meta.update(perframe_provenance_meta(
        merge_label, getattr(ctx, 'prov_seed_catalog', None),
        getattr(ctx, 'prov_resbg_path', None)))
    # --truly-lost-saturation-in-fit (#567) changes the fitted pixels under the
    # SAME per-frame product names, so the header is where the A and B arms of
    # the #418 comparison are told apart
    result.meta['TLSATFIT'] = (bool(getattr(ctx, 'truly_lost_in_fit', False)),
                               'fit mask/veto use truly-lost saturation only')

    saved = _L.save_photutils_results(
        result, ctx.ww, ctx.filename, im1=ctx.im1, detector=detector,
        basepath=bp, filtername=ctx.filtername, module=ctx.module,
        desat=ctx.desat, bgsub=ctx.bgsub, blur=options.blur,
        exposure_=ctx.exposure_, visitid_=ctx.visitid_, vgroupid_=ctx.vgroupid_,
        basic_or_iterative='basic', options=options, epsf_=ctx.epsf_,
        group=ctx.group, psf=None, background_map=ctx.background_map,
        iteration_label=iteration_label, merge_label=merge_label)

    residual = _residual_for_bkg
    # [default OFF] report the accepted-satstar saturated footprint as not
    # measured, in the passes GC_RESID_NAN_SATSTAR_PASSES lists (default m7).
    # Only the WRITTEN residual changes: the modelsub_bkg diagnostic above keeps
    # the unmasked residual, the merged-catalog residual (base = raw residual +
    # raw model) inherits the NaN, and detection already masks non-finite
    # pixels of the residual i2d.
    if _resid_nan_satstar_applies(iteration_label):
        _nanm = _satstar_footprint_nan_mask(
            ctx.dqarr, ctx.satstar_model_subtracted,
            _resid_nan_satstar_min_model())
        if _nanm is not None and _nanm.any():
            residual = np.where(_nanm, np.nan, residual)
            print(f"[{iteration_label}] residual: {int(_nanm.sum())} DQ-SATURATED px "
                  f"under accepted satstar models set to NaN (not measured)",
                  flush=True)
    stub = _perframe_product_stub(ctx, iter_, label_)
    _L.save_residual_datamodel(ctx.filename, f'{stub}_residual.fits', residual)
    _L.save_residual_datamodel(ctx.filename, f'{stub}_model.fits', modsky)
    return saved


def do_photometry_step_manual(options, filtername, module, detector, field, basepath,
                              filename, proposal_id, *, manual_phase,
                              exposurenumber=None, visit_id=None, vgroup_id=None,
                              bg_boxsizes=None, use_webbpsf=False, pupil='clear',
                              prev_seed_catalog=None, resbg_path=None,
                              satstar_flux_overrides=None,
                              satstar_flux_drops=None, merge_label=None,
                              xepoch_seed_catalog=None):
    """Clean per-frame driver for the manual-iteration path.

    ``merge_label``: the merge label (``--modules`` entry) whose pass this fit
    belongs to.  It names the m3..m7 per-frame products and is recorded in the
    catalog header (``_save_manual_pass``).  ``None`` writes legacy names.

    ``xepoch_seed_catalog`` (m7 only; path from
    :func:`xepoch_seed_catalog_path`) adds another epoch's vetted merged
    catalog to the seed as keep_in_fit rows (``_build_manual_seed``).

    ``manual_phase`` in {'m12','m3','m4','m5','m6','m7'}:
      * 'm12' runs iter1 (unseeded daofind) then iter2 (daofind(residual1) +
        same-frame iter1 catalog), no merge between -- saved as m1, m2.
      * 'm3' (iter3) and 'm4' (iter4) run a single pass on the RAW frames,
        seeded by per-frame daofind + the i2d-augmented catalog (daofind on the
        raw i2d for m3, the source-subtracted residual i2d for m4); m4 builds the
        first background map.
      * 'm5'/'m6'/'m7' (iter5/6/7) run a single pass on the background-subtracted
        data, seeded by daofind + the projected previous merged / cross-band
        catalog.
    """
    overshoot_ratio = float(mopt(options, 'manual_overshoot_ratio'))
    overshoot_action = str(mopt(options, 'manual_overshoot_action'))
    overshoot_drop_ratio = float(mopt(options, 'manual_overshoot_drop_ratio'))
    iter2_snr = float(mopt(options, 'manual_iter2_local_snr'))
    # daofind detection-floor scale for the residual passes (m2 + m3..m6).  < 1
    # lowers the threshold to detect fainter local maxima; m1 (raw data) stays at
    # 1.0 to avoid flooding the first pass with noise.  Default 1.0 = no-op.
    detect_scale = float(mopt(options, 'manual_detect_threshold_scale'))
    # per-frame residual-pass (m2..m6) daofind shape cuts.  Companions sitting on a
    # brighter neighbour's PSF wing are intrinsically LESS round, so the historical
    # tight roundness (+-0.3) rejected real blended stars.  DEFAULT loosened to
    # +-1.0 (2026-07-06): emission-safe regression (pillar/W51 F187N+F480M -- the
    # extended emission stays in the residual, over-subtraction unchanged) + a free
    # depth win on star fields (arches clump 2/10 -> 7/10, purity unchanged 0.885);
    # purity is protected by the fit + nmatch confirmation, not the shape cut.  The
    # COADD i2d-seed roundness (--manual-seed-round-max) stays TIGHT (0.5) as a
    # blanket cut (loosened everywhere it plants fake stars on nebulosity in
    # emission fields).  The loose window --manual-seed-round-loose-max (opt-in,
    # default 0 = off; 0.8 tested) admits detections out to that roundness only
    # at annulus prominence >= --manual-seed-round-loose-prom-min.
    resid_roundlo = float(mopt(options, 'manual_resid_roundlo'))
    resid_roundhi = float(mopt(options, 'manual_resid_roundhi'))
    resid_sharplo = float(mopt(options, 'manual_resid_sharplo'))
    resid_sharphi = float(mopt(options, 'manual_resid_sharphi'))
    first_snr = float(mopt(options, 'local_snr_threshold'))
    # PER-FRAME struct prune is DISABLED: the (struct_x,struct_y) values are
    # tuned on the deep i2d coadd; a single exposure has far higher structure
    # noise, so the same cut drops every detection (m2: 87->0).  The structure
    # prune is applied only where it is tuned -- on the i2d daofind in
    # _build_i2d_augmented_seed (run_manual_pipeline passes struct_x/y there).
    struct_x = 0.0
    struct_y = 0.0
    # Coarse-background detection (MIRI early phases only).  run_manual_pipeline
    # sets options.coarse_bg_box=51 for m12/m3/m4 and =0 for m5/m6 (where the
    # star-subtracted background is trustworthy).  Unlike the struct prune, a
    # coarse median subtraction is safe per-frame: it only shifts the detection
    # image pedestal, it does not reject sources.
    coarse_bg_box = int(mopt(options, 'coarse_bg_box'))

    ctx = _prepare_frame_for_photometry(
        options, filtername, module, field, basepath, filename, proposal_id,
        exposurenumber=exposurenumber, visit_id=visit_id, vgroup_id=vgroup_id,
        bg_boxsizes=bg_boxsizes, use_webbpsf=use_webbpsf, pupil=pupil,
        resbg_path=resbg_path, satstar_label=manual_phase,
        satstar_flux_overrides=satstar_flux_overrides,
        satstar_flux_drops=satstar_flux_drops)
    # what _save_manual_pass names and stamps the products with
    ctx.prov_merge_label = merge_label
    ctx.prov_seed_catalog = prev_seed_catalog
    ctx.prov_resbg_path = resbg_path

    # MIRI-only: enable the dpk<=0 overshoot blind-spot guard (group-fit
    # degeneracy near bright/saturated neighbours).  NIRCam unaffected.
    try:
        _instrume = str(ctx.im1['SCI'].header.get('INSTRUME',
                        ctx.im1[0].header.get('INSTRUME', ''))).upper()
    except Exception:
        _instrume = ''
    _is_miri = 'MIRI' in _instrume

    # Extended-emission NIRCam fields (w51/sickle/wd2): optional per-pass
    # prominence gate to kill fake stars on bright nebulosity (the m2 carpet).
    # 0 = off (default -> other fields unchanged).  Tunable via options so a
    # conservative->aggressive schedule (lenient m1, strict m2) can be A/B'd.
    _is_ext_nircam = (not _is_miri) and _is_extended_emission(options)
    _nprom_m1 = float(mopt(options, 'nircam_prom_m1'))
    _nprom_m2 = float(mopt(options, 'nircam_prom_m2'))
    _nprom_m3p = float(mopt(options, 'nircam_prom_m3plus'))
    # emission-noise-floor detection (compute win: fewer emission detections to
    # fit).  0 = off (default).  Only applied for ext-emission NIRCam fields.
    _nfloor_box = (int(mopt(options, 'detect_noise_floor_box'))
                   if _is_ext_nircam else 0)
    _nfloor_k = float(mopt(options, 'detect_noise_floor_k'))
    _nircam_prom_any = _is_ext_nircam and (_nprom_m1 > 0 or _nprom_m2 > 0
                                           or _nprom_m3p > 0)

    # Load the DEEP data i2d once so the prominence cut is measured on the coadd
    # (frame-invariant), not single noisy exposures.  Path mirrors _data_i2d_path
    # in run_manual_pipeline.  MIRI always; ext-NIRCam only when a prom gate is
    # requested.  (At m12 the data_i2d is not built yet -> falls back to per-frame
    # data, which still discriminates a star core from flat emission.)
    _prom_i2d = None
    _prom_ww_i2d = None
    if _is_miri or _nircam_prom_any:
        try:
            _i2dp = (f'{basepath}/{filtername}/pipeline/{jw_prefix(proposal_id)}-o{field}'
                     f'_t001_{_L._inst_token(filtername)}_{pupil}-'
                     f'{filtername.lower()}-{module}_data_i2d.fits')
            if os.path.exists(_i2dp):
                _ih = fits.open(_i2dp)
                _prom_i2d = _ih['SCI'].data
                _prom_ww_i2d = wcs.WCS(_ih['SCI'].header)
        except Exception as _e:
            print(f"[manual] prominence i2d load failed ({_e}); "
                  f"falling back to per-frame data", flush=True)
            _prom_i2d = None

    # MIRI satstar-coincidence exclusion: daophot fits within 1.5 FWHM of a
    # satstar catalog entry are double-counts (see _manual_phot_pass).  Build
    # the satstar pixel positions once.  NIRCam: leave disabled (pix=0).
    _satstar_xy = None
    _satstar_excl_pix = 0.0
    if _is_miri:
        _satstar_xy = _miri_satstar_excl_xy(ctx.satstar_table)
        if _satstar_xy is not None:
            _satstar_excl_pix = 1.5 * ctx.fwhm_pix

    # Coadd-confirmed seed protection (extended-emission/crowded fields only):
    # exempt fits at i2d-seed positions from the satstar-wing / near-saturation
    # drops, so a real star on a bright neighbour's wing (W51 IRS2) survives the
    # per-frame fit instead of being culled as a wing artifact.  Fresh per-frame
    # daofind detections (the actual wing artifacts) are NOT in the i2d seed, so
    # the filters still remove them.
    _protect_xy = None
    _protect_radius = 0.0
    if (_is_extended_emission(options)
            and prev_seed_catalog):
        try:
            from astropy.coordinates import SkyCoord as _SkyCoord
            _pt = Table.read(prev_seed_catalog)
            _psc = _pt['skycoord'] if 'skycoord' in _pt.colnames else None
            if _psc is not None and len(_pt):
                if not isinstance(_psc, _SkyCoord):
                    _psc = _SkyCoord(_psc)
                _px, _py = ctx.ww.world_to_pixel(_psc)
                _ok = np.isfinite(_px) & np.isfinite(_py)
                if np.any(_ok):
                    _protect_xy = np.column_stack(
                        [np.asarray(_px)[_ok], np.asarray(_py)[_ok]])
                    _protect_radius = max(1.5, 0.5 * ctx.fwhm_pix)
                    print(f"[{manual_phase}] seed protection: {len(_protect_xy)} "
                          f"coadd-confirmed positions, r={_protect_radius:.1f}px",
                          flush=True)
        except (OSError, ValueError, KeyError) as _pex:
            print(f"[{manual_phase}] seed-protection setup skipped: {_pex}",
                  flush=True)

    # Satstar implied-peak-gate hand-off (#925), ALL targets.  The post-fit
    # severity gate in get_saturated_stars rejects a fitted "satstar" whose
    # model cannot reach its filter's saturation level and hands the star to
    # this channel -- but its core still carries (any-group) SATURATED DQ, so
    # the near-saturation filter below used to delete the daophot fit and the
    # star vanished from both channels (gc-treasury o132 F480M: 403 stars at
    # 12.0-12.9).  Exempt fits within a small radius of the REJECTED satstar's
    # fitted position from that one filter.  Spike/wing detections farther
    # from the fitted centre are still vetoed; accepted satstars and
    # fit-quality rejects are never handed off.  NIRCam only: MIRI skips the
    # implied-peak gate.
    # Positions and pixel restoration are set up in
    # _prepare_frame_for_photometry.
    _handoff_xy = None if _is_miri else getattr(ctx, 'handoff_xy', None)
    _handoff_radius = getattr(ctx, 'handoff_radius', 0.0)
    _companion_kw = _seeded_companion_kwargs(ctx, prev_seed_catalog, _is_miri)
    _near_sat_continuous = _near_sat_continuous_enabled(_is_miri)

    def _pass(seed, label, prom_snr=None):
        # prom_snr: per-pass prominence-reject threshold.  None -> default
        # (MIRI uses miri_prominence_snr; NIRCam 0=off).  The ext-NIRCam m12/m3+
        # branches pass an explicit schedule.
        if prom_snr is None:
            prom_snr = (float(mopt(options, 'miri_prominence_snr'))
                        if _is_miri else 0.0)
        return _manual_phot_pass(
            data=ctx.nan_replaced_data, mask=ctx.mask, err=ctx.err, bad=ctx.bad,
            dao_psf_model=ctx.dao_psf_model, init_params=seed,
            aperture_radius_pix=ctx.aperture_radius_pix,
            localbkg_inner=ctx.localbkg_inner, localbkg_outer=ctx.localbkg_outer,
            grouper=ctx.grouper, options=options,
            dq=getattr(ctx, 'dq_for_satveto', ctx.dqarr),
            satstar_model_subtracted=(ctx.satstar_model_subtracted
                                      if ctx.satstar_model_subtracted is not None
                                      else np.zeros(ctx.data.shape)),
            label=label, xy_bounds_pix=None,
            overshoot_ratio=overshoot_ratio, overshoot_action=overshoot_action,
            overshoot_drop_ratio=overshoot_drop_ratio,
            miri_dpk_guard=_is_miri,
            satstar_excl_xy=_satstar_xy, satstar_excl_pix=_satstar_excl_pix,
            near_sat_dist_pix=(1.5 * ctx.fwhm_pix if _is_miri else 1.0),
            miri_prominence_snr=prom_snr,
            prominence_bg_box=0,
            prominence_data_i2d=_prom_i2d, prominence_ww_i2d=_prom_ww_i2d,
            frame_ww=ctx.ww, protect_xy=_protect_xy,
            protect_radius_pix=_protect_radius,
            handoff_xy=_handoff_xy, handoff_radius_pix=_handoff_radius,
            dedup_recovery_min_sep_pix=0.75 * ctx.fwhm_pix,
            near_sat_continuous=_near_sat_continuous,
            **_companion_kw)

    if manual_phase == 'm12':
        seed1 = _build_manual_seed(
            detection_image=ctx.nan_replaced_data, nan_replaced_data=ctx.nan_replaced_data,
            mask=ctx.mask, ww=ctx.ww, fwhm_pix=ctx.fwhm_pix,
            satstar_table=ctx.satstar_table, prev_catalog=None,
            local_snr_threshold=first_snr, roundlo=-1.0, roundhi=1.0,
            sharplo=0.30, sharphi=1.40, dedup_min_sep_pix=0.5 * ctx.fwhm_pix,
            label='m1', apply_snr_filter=False, coarse_bg_box=coarse_bg_box,
            noise_floor_box=_nfloor_box, noise_floor_k=_nfloor_k)
        res1, modsky1, _ = _pass(seed1, 'm1',
                                 _nprom_m1 if _is_ext_nircam else None)
        saved1 = _save_manual_pass(ctx=ctx, result=res1, modsky=modsky1,
                                   options=options, iteration_label='m1',
                                   detector=detector)
        base1 = (ctx.original_data if ctx.satstar_model_subtracted is None
                 else ctx.original_data - ctx.satstar_model_subtracted)
        residual1 = base1 - modsky1
        # m1 and m3+ hand daofind the NaN-filled frame.  This residual is built
        # from the pristine data, so it carries that frame's NaN pixels, and
        # DAOStarFinder (photutils 3.0.1.dev27) returns no peak with a NaN
        # pixel within ~4 px: a synthetic star is missed at 1-4 px from one NaN
        # pixel and found at 5+ px.  Fill them the way `nan_replaced_data` was
        # filled (same kernel).
        detection2 = replace_nans(
            residual1, Gaussian2DKernel(x_stddev=ctx.fwhm_pix / 2.355))
        seed2 = _build_manual_seed(
            detection_image=detection2, nan_replaced_data=ctx.nan_replaced_data,
            mask=ctx.mask, ww=ctx.ww, fwhm_pix=ctx.fwhm_pix,
            satstar_table=ctx.satstar_table, prev_catalog=saved1,
            local_snr_threshold=iter2_snr,
            roundlo=resid_roundlo, roundhi=resid_roundhi,
            sharplo=resid_sharplo, sharphi=resid_sharphi,
            dedup_min_sep_pix=0.5 * ctx.fwhm_pix,
            label='m2', struct_x=struct_x, struct_y=struct_y,
            coarse_bg_box=coarse_bg_box,
            noise_floor_box=_nfloor_box, noise_floor_k=_nfloor_k,
            threshold_scale=detect_scale)
        res2, modsky2, _ = _pass(seed2, 'm2',
                                 _nprom_m2 if _is_ext_nircam else None)
        _save_manual_pass(ctx=ctx, result=res2, modsky=modsky2, options=options,
                          iteration_label='m2', detector=detector)
        return res2

    # m3 / m4 / m5: single seeded pass
    prev = Table.read(prev_seed_catalog) if prev_seed_catalog else None
    snr = iter2_snr
    xepoch = None
    if xepoch_seed_catalog:
        if manual_phase != 'm7':
            raise ValueError(f"xepoch_seed_catalog is an m7 seed; got phase "
                             f"{manual_phase!r}")
        if _bright_presub_peak_noise() > 0:
            # the pre-subtraction builds two seeds and dedups their union with
            # the production rule, which would duplicate or drop keep_in_fit rows
            raise ValueError("xepoch_seed_catalog cannot be combined with "
                             "DAOPHOT_BRIGHT_PRESUB_PEAK_NOISE")
        xepoch = Table.read(xepoch_seed_catalog)

    def _seed_from(detection_image, nan_replaced):
        return _build_manual_seed(
            detection_image=detection_image, nan_replaced_data=nan_replaced,
            mask=ctx.mask, ww=ctx.ww, fwhm_pix=ctx.fwhm_pix,
            satstar_table=ctx.satstar_table, prev_catalog=prev,
            local_snr_threshold=snr,
            roundlo=resid_roundlo, roundhi=resid_roundhi,
            sharplo=resid_sharplo, sharphi=resid_sharphi,
            dedup_min_sep_pix=0.5 * ctx.fwhm_pix,
            label=manual_phase, struct_x=struct_x, struct_y=struct_y,
            coarse_bg_box=coarse_bg_box,
            noise_floor_box=_nfloor_box, noise_floor_k=_nfloor_k,
            threshold_scale=detect_scale, xepoch_catalog=xepoch)

    seed = _seed_from(ctx.nan_replaced_data, ctx.nan_replaced_data)
    _presub = _bright_presub_peak_noise()
    if _presub > 0 and len(seed):
        _bright, _nref = _bright_presub_select(seed, ctx.nan_replaced_data, _presub)
        if np.any(_bright):
            seed_b = seed[_bright]
            _, modsky_b, _ = _pass(seed_b, f'{manual_phase}b')
            resid_b = np.asarray(ctx.nan_replaced_data, dtype=float) - modsky_b
            seed_r = _seed_from(resid_b, resid_b)
            both = table_vstack([seed_b, seed_r], metadata_conflicts='silent')
            keep, _ = _dedup_close_sources(
                xy=np.column_stack([np.asarray(both['x_init'], dtype=float),
                                    np.asarray(both['y_init'], dtype=float)]),
                flux=np.asarray(both['flux_init'], dtype=float),
                min_sep_pix=0.5 * ctx.fwhm_pix, quality=None,
                is_saturated=(np.asarray(both['is_saturated'], dtype=bool)
                              if 'is_saturated' in both.colnames else None))
            print(f"[{manual_phase}] bright pre-subtraction (peak > {_presub:g} x "
                  f"{_nref:.3g}): {len(seed_b)} bright seeds fit + subtracted; seeds "
                  f"{len(seed)} on the frame -> {int(np.sum(keep))} bright + detections "
                  f"on the residual ({len(seed_r)}, deduped {len(both)} -> "
                  f"{int(np.sum(keep))})", flush=True)
            seed = both[keep]
    res, modsky, _ = _pass(seed, manual_phase,
                           _nprom_m3p if _is_ext_nircam else None)
    _save_manual_pass(ctx=ctx, result=res, modsky=modsky, options=options,
                      iteration_label=manual_phase, detector=detector)
    return res


def _resolve_residual_bg_median_size(median_size, fwhm_px, n_fwhm=7.0):
    """Median-filter box (px) for the smoothed-residual background.

    ``median_size > 0`` is used as given.  ``median_size <= 0`` scales with
    the PSF: ``n_fwhm * fwhm_px`` rounded up to an odd integer, so a point
    source missing from the source mask covers a small fraction of the box
    and the median rejects it (#1039).
    """
    if median_size is not None and int(median_size) > 0:
        return int(median_size)
    n = max(3, int(np.ceil(n_fwhm * float(fwhm_px))))
    return n if n % 2 else n + 1


def _phase_satstar_product_paths(frames, sat_suffix, cutout_label=None,
                                 pipeline_dir=None):
    """Per-frame satstar products of one phase whose positions the residual bg
    masks: accepted, extended, and gate-rejected catalogs.

    ``frames`` are the original ``*_crf.fits`` paths (``frame_cache``);
    ``sat_suffix`` is ``_bgsub_token(options) + _iteration_token(phase)``, the
    writer's ``satstar_file_suffix`` in :func:`_prepare_frame_for_photometry`.
    Cutout runs write the products next to the cropped copy
    (``<pipeline_dir>/<crf stem>_cutout_<label>.fits``), full-frame runs next
    to the frame.  Paths are not checked for existence.
    """
    out = []
    for fr in frames:
        if cutout_label:
            fr = os.path.join(pipeline_dir if pipeline_dir else os.path.dirname(fr),
                              os.path.basename(fr).replace(
                                  '.fits', f'_cutout_{cutout_label}.fits'))
        for kind in ('satstar_catalog', 'extended_satstar_catalog',
                     'satstar_rejected'):
            out.append(fr.replace('.fits', f'{sat_suffix}_{kind}.fits'))
    return out


def _phase_satstar_mask_inputs(options, opts_phase, phase, frames, cut_bp, filt):
    """``(satstar_mask_radius_fwhm, satstar_catalogs)`` for
    :func:`_build_source_masked_bg` at the end of ``phase``.

    ``options`` carries ``manual_residual_bg_satstar_mask_fwhm`` and the cutout
    settings; ``opts_phase`` is the per-phase copy whose bg flags set the
    writer's suffix.  Returns ``(0.0, ())`` when the option is off.
    """
    fwhm = float(mopt(options, 'manual_residual_bg_satstar_mask_fwhm') or 0.0)
    if fwhm <= 0:
        return 0.0, ()
    is_cut = bool(getattr(options, 'cutout_region', ''))
    paths = _phase_satstar_product_paths(
        frames, f'{_bgsub_token(opts_phase)}{_iteration_token(phase)}',
        cutout_label=_L._cutout_label_for(options) if is_cut else None,
        pipeline_dir=f'{cut_bp}/{filt}/pipeline' if is_cut else None)
    return fwhm, tuple(paths)


#: Fraction of the nominal annulus area that must hold finite pixels for the
#: annulus median to be used (the rest of the hole goes to the Gaussian fill).
_ANNULUS_FILL_MIN_FRACTION = 0.25


def _plug_holes_from_annulus(work, fov, holes, fwhm_px, inner_fwhm,
                             width_fwhm=2.0):
    """Fill each masked disk of ``work`` (in place) with the median of the
    finite pixels in an annulus around it (#694).

    ``holes`` is a list of ``(xc, yc, R)`` in pixels.  The annulus runs from
    ``max(inner_fwhm * fwhm_px, R + 1)`` out to ``width_fwhm * fwhm_px`` beyond
    that, so it excludes the star's own wing out to the inner radius.  Every
    median is taken on the masked image as it was on entry (neighbours' disks
    stay NaN and earlier plugs are not read), and the plugs are written after
    the last median.  A hole whose annulus has fewer finite pixels than
    ``_ANNULUS_FILL_MIN_FRACTION`` of its nominal area stays NaN.  Returns
    ``(n_plugged, n_left_nan)``.
    """
    ny, nx = work.shape
    plugs = []
    n_left = 0
    for xc, yc, Rm in holes:
        r_in = max(inner_fwhm * fwhm_px, Rm + 1.0)
        r_out = r_in + width_fwhm * fwhm_px
        Ro = int(np.ceil(r_out))
        ix, iy = int(round(xc)), int(round(yc))
        y0, y1 = max(0, iy - Ro), min(ny, iy + Ro + 1)
        x0, x1 = max(0, ix - Ro), min(nx, ix + Ro + 1)
        if y0 >= y1 or x0 >= x1:
            continue
        yy, xx = np.mgrid[y0:y1, x0:x1]
        rr2 = (xx - xc) ** 2 + (yy - yc) ** 2
        ann = (rr2 >= r_in ** 2) & (rr2 <= r_out ** 2)
        vals = work[y0:y1, x0:x1][ann]
        vals = vals[np.isfinite(vals)]
        nominal = np.pi * (r_out ** 2 - r_in ** 2)
        if vals.size < max(3, _ANNULUS_FILL_MIN_FRACTION * nominal):
            n_left += 1
            continue
        plugs.append((y0, y1, x0, x1, rr2 <= Rm ** 2, float(np.median(vals))))
    for y0, y1, x0, x1, disk, val in plugs:
        sub = work[y0:y1, x0:x1]
        sub[disk & fov[y0:y1, x0:x1]] = val
    return len(plugs), n_left


def _residual_bg_fill_kwargs(options):
    """The ``_build_source_masked_bg`` keyword arguments set by the
    ``manual_residual_bg_*`` options (#694)."""
    return dict(
        mask_radius_fwhm=float(mopt(options, 'manual_residual_bg_mask_fwhm')),
        fill_sigma_fwhm=float(mopt(options, 'manual_residual_bg_fill_sigma_fwhm')),
        fill_mode=str(mopt(options, 'manual_residual_bg_fill_mode')),
        fill_annulus_inner_fwhm=float(
            mopt(options, 'manual_residual_bg_fill_annulus_fwhm')))


def _build_source_masked_bg(mc_i2d_path, vetted_catalog_path, filtername, *,
                            mask_radius_fwhm=2.0, median_size=3,
                            extra_source_catalogs=(),
                            satstar_catalogs=(), satstar_mask_radius_fwhm=0.0,
                            fill_sigma_fwhm=1.0, fill_mode='gauss',
                            fill_annulus_inner_fwhm=3.0):
    """Build the smoothed background map from a mergedcat residual i2d with the
    fitted SOURCE CORES MASKED OUT before smoothing.

    Why: the plain smoothed residual is biased NEGATIVE at every star core (each
    fit leaves a small negative hole there).  Subtracting that negative bg from
    the data ADDS flux at the core, so the next iteration's fit inflates, deepens
    the hole, and the bg gets more negative -- a positive-feedback loop that makes
    faint stars go progressively negative with iteration (NOTES_star_vs_extended_emission.md;
    sickle low_background sources 2026-06-09).  Masking the source disks and
    interpolating over them makes the bg represent the DIFFUSE background only
    (~0 in a star field, the true extended emission in pillar fields), so it no
    longer feeds the source holes back into the fit.

    ``median_size`` is the median-filter box in i2d px; ``<= 0`` scales it
    with the PSF (:func:`_resolve_residual_bg_median_size`).  The source mask
    only covers catalogued sources, so the box must be wide enough for the
    median to reject an uncatalogued faint star (#1039).

    ``satstar_catalogs`` / ``satstar_mask_radius_fwhm`` mask the per-frame
    satstar positions (``skycoord_fit``, else ``skycoord``) at a wider radius
    than the 2 FWHM source disks; ``0`` (default) leaves them unmasked.  See
    the comment at the masking step for the measured numbers.

    ``fill_sigma_fwhm`` / ``fill_mode`` / ``fill_annulus_inner_fwhm`` set how the
    masked disks are refilled (#694).  The default (``'gauss'``, sigma 1 FWHM)
    is a normalised Gaussian convolution whose half-width, 1.18 FWHM, is
    narrower than the 2 FWHM hole, so the fill is drawn mainly from the ring
    just outside the disk, where the star's own residual wing sits; that
    pedestal enters the bg, is subtracted from the next phase's frames and
    enlarges the wing.  ``fill_sigma_fwhm`` widens the kernel.  ``'annulus'``
    fills each disk with the median of the finite pixels in an annulus starting
    at ``max(fill_annulus_inner_fwhm * FWHM, R + 1)`` and 2 FWHM wide, with the
    other holes still masked, and leaves the disk to the Gaussian fill where the
    annulus holds too few finite pixels (image edge, crowded cores).

    Writes ``<mc_i2d>_..._smoothed_bg_i2d.fits`` (same name the plain smoother
    would produce) and returns its path.
    """
    if fill_mode not in ('gauss', 'annulus'):
        raise ValueError(f"fill_mode must be 'gauss' or 'annulus', got {fill_mode!r}")
    from astropy.io import fits as _fits
    from astropy.wcs import WCS as _WCS
    from astropy.coordinates import SkyCoord as _SkyCoord
    from astropy.convolution import (Gaussian2DKernel as _G2D,
                                     interpolate_replace_nans as _irn,
                                     convolve_fft as _cfft)
    from scipy import ndimage as _ndi

    fh = _fits.open(mc_i2d_path)
    hdu = fh['SCI'] if 'SCI' in [h.name for h in fh] else fh[0]
    w = _WCS(hdu.header)
    d = hdu.data.astype(float)
    fov = np.isfinite(d)

    # FWHM in i2d pixels
    ftab = Table.read(_L.fwhm_table_path())
    fwhm_as = float(ftab[ftab['Filter'] == filtername]['PSF FWHM (arcsec)'][0])
    pixscale_as = float(np.sqrt(np.abs(np.linalg.det(w.pixel_scale_matrix))) * 3600.0)
    fwhm_px = fwhm_as / pixscale_as
    R = max(2.0, mask_radius_fwhm * fwhm_px)
    median_size = _resolve_residual_bg_median_size(median_size, fwhm_px)

    work = d.copy()
    ny, nx = d.shape
    # Mask fitted SOURCE cores from the vetted catalog PLUS any extra source
    # catalogs (the i2d detection seed).  A real star dropped from the vetted
    # catalog -- by a group-fit flux collapse or a prior bg over-subtraction --
    # is absent from ``vetted_catalog_path``, so masking the vetted list alone
    # leaves its full flux as a positive peak in the residual.  The smoother then
    # spreads that flux into the "background"; the next phase subtracts it, drives
    # the star's fit non-positive, and the ban drops it -- so the star never
    # re-enters the vetted catalog and the bg stays contaminated.  This is a
    # self-reinforcing cycle that permanently loses real bright stars: ngc6334
    # F405N (2026-07) the reconstructed bg reached 164 at a 298-peak star (global
    # median 7), 55% of the flux, so subtracting it killed the star.  The i2d
    # detection seed still lists these coadd-confirmed point sources, so masking
    # the UNION keeps them out of the diffuse-background estimate and breaks the
    # cycle at its first iteration.  Seeds are daofind point sources, not
    # emission, so genuine extended emission is left in the background untouched.
    src_ra, src_dec = [], []
    for _cp in [vetted_catalog_path, *[c for c in extra_source_catalogs if c]]:
        try:
            _t = Table.read(_cp)
        except (OSError, ValueError, FileNotFoundError):
            print(f"[bg] source catalog unreadable ({_cp}); skipping", flush=True)
            continue
        if 'skycoord' not in _t.colnames or len(_t) == 0:
            continue
        _sc = _t['skycoord']
        if not isinstance(_sc, _SkyCoord):
            _sc = _SkyCoord(_sc)
        src_ra.append(np.atleast_1d(np.asarray(_sc.ra.deg, dtype=float)))
        src_dec.append(np.atleast_1d(np.asarray(_sc.dec.deg, dtype=float)))

    holes = []  # (xc, yc, Rm) of every masked disk, for the annulus fill

    def _mask_disks(ra_deg, dec_deg, Rm):
        """NaN out disks of radius ``Rm`` px at the given sky positions of
        ``work``; returns the number of disks that fall on the image."""
        sc = _SkyCoord(ra_deg, dec_deg, unit='deg')
        xs, ys = w.world_to_pixel(sc)
        Ri = int(np.ceil(Rm))
        n = 0
        for xc, yc in zip(np.atleast_1d(xs), np.atleast_1d(ys)):
            if not (np.isfinite(xc) and np.isfinite(yc)):
                continue
            ix, iy = int(round(float(xc))), int(round(float(yc)))
            y0, y1 = max(0, iy - Ri), min(ny, iy + Ri + 1)
            x0, x1 = max(0, ix - Ri), min(nx, ix + Ri + 1)
            if y0 >= y1 or x0 >= x1:
                continue
            yy, xx = np.mgrid[y0:y1, x0:x1]
            disk = (xx - xc) ** 2 + (yy - yc) ** 2 <= Rm ** 2
            work[y0:y1, x0:x1][disk] = np.nan
            holes.append((float(xc), float(yc), float(Rm)))
            n += 1
        return n

    n_masked = 0
    if src_ra:
        n_masked = _mask_disks(np.concatenate(src_ra), np.concatenate(src_dec), R)

    # Saturated stars the phase did not model (satstar fit rejected, or daophot
    # masks the SAT pixels) keep their PSF wings in the residual out to ~8 px
    # (F150W, FWHM 1.6 px).  The 2 FWHM disk leaves those wings in, the
    # interpolation fills the disk from them, and the bg ends up with a bump of
    # 3-5% of the star's 5x5-box flux; the next phase's daophot hand-off fit of
    # the star then reads +0.05..+0.13 mag too faint.  Masking the per-frame
    # satstar positions at a wider radius removes the wings from the bg (wd2
    # F150W: 3.75 FWHM = 6 px puts the saturated stars on the unsaturated
    # control scale, dm -0.029/-0.036/-0.027 vs control -0.035; 9 px
    # over-corrects by ~0.02; 12 px fails, -0.12..-0.16, because the
    # FWHM-wide interpolation kernel cannot fill a 24 px hole).
    n_sat, R_sat = 0, R
    if satstar_mask_radius_fwhm > 0 and satstar_catalogs:
        R_sat = max(R, satstar_mask_radius_fwhm * fwhm_px)
        sat_ra, sat_dec = [], []
        n_missing = 0  # extended catalogs exist only where extended fits ran
        for _sp in satstar_catalogs:
            if not os.path.exists(_sp):
                n_missing += 1
                continue
            try:
                _t = Table.read(_sp)
                if len(_t) == 0:
                    continue
                _col = 'skycoord_fit' if 'skycoord_fit' in _t.colnames else 'skycoord'
                _sc = _t[_col]
                if not isinstance(_sc, _SkyCoord):
                    _sc = _SkyCoord(_sc)
                _ra = np.atleast_1d(np.asarray(_sc.ra.deg, dtype=float))
                _dec = np.atleast_1d(np.asarray(_sc.dec.deg, dtype=float))
            except (OSError, ValueError, KeyError) as ex:
                print(f"[bg] satstar catalog unreadable ({_sp}: {ex}); skipping",
                      flush=True)
                continue
            # non-finite positions are skipped by _mask_disks
            sat_ra.append(_ra)
            sat_dec.append(_dec)
        if n_missing == len(satstar_catalogs):
            print(f"WARNING [bg] satstar mask requested (R_sat={R_sat:.1f}px) but "
                  f"none of the {n_missing} satstar products exist (first "
                  f"expected: {satstar_catalogs[0]}); no satstar positions "
                  f"masked", flush=True)
        elif n_missing:
            print(f"[bg] {n_missing}/{len(satstar_catalogs)} satstar product(s) "
                  f"not found; masking the rest", flush=True)
        if sat_ra and sum(len(a) for a in sat_ra):
            n_sat = _mask_disks(np.concatenate(sat_ra), np.concatenate(sat_dec), R_sat)

    if fill_mode == 'annulus' and holes:
        n_plug, n_fallback = _plug_holes_from_annulus(
            work, fov, holes, fwhm_px, fill_annulus_inner_fwhm)
        print(f"[bg] annulus fill: {n_plug} holes plugged, {n_fallback} left "
              f"to the Gaussian fill", flush=True)

    # interpolate over the masked source disks (fill from surrounding diffuse bg)
    if np.any(np.isnan(work) & fov):
        kern = _G2D(x_stddev=max(1.0, fill_sigma_fwhm * fwhm_px))
        work = _irn(work, kern, convolve=_cfft, allow_huge=True)
    sm = _ndi.median_filter(np.nan_to_num(work), size=int(median_size), mode='nearest')
    sm[~fov] = np.nan
    out = residual_to_smoothed_bg_i2d(mc_i2d_path)
    out_hdr = hdu.header.copy()
    if (fill_mode, fill_sigma_fwhm, mask_radius_fwhm) != ('gauss', 1.0, 2.0):
        # non-default fill options leave a trace in the product (#694)
        out_hdr['BGFMODE'] = (fill_mode, 'residual-bg disk fill mode')
        out_hdr['BGFSIG'] = (float(fill_sigma_fwhm), '[FWHM] fill Gaussian sigma')
        out_hdr['BGMASKR'] = (float(mask_radius_fwhm), '[FWHM] masked disk radius')
        if fill_mode == 'annulus':
            out_hdr['BGFANN'] = (float(fill_annulus_inner_fwhm),
                                 '[FWHM] fill annulus inner radius')
    _fits.PrimaryHDU(data=sm.astype('float32'), header=out_hdr).writeto(out, overwrite=True)
    print(f"[bg] wrote source-masked smoothed bg {os.path.basename(out)} "
          f"(masked {n_masked} sources, R={R:.1f}px"
          + (f", {n_sat} satstar positions at R_sat={R_sat:.1f}px"
             if n_sat else "")
          + f", median box {median_size}px"
          + (f", fill {fill_mode}" if fill_mode != 'gauss' else "")
          + (f", fill sigma {fill_sigma_fwhm:g} FWHM"
             if fill_sigma_fwhm != 1.0 else "")
          + ")", flush=True)
    return out


# ---------------------------------------------------------------------------
# Cross-band stringent seed (step 18; multifilter only)
# ---------------------------------------------------------------------------
def crossband_seed_inputs(cut_bp, modules, filternames, options):
    """The m6 vetted catalogs the m7 cross-band seed is built FROM.

    Returns ``(module, filtername, path)`` for the ones that EXIST, in
    (module, filter) order.

    ONE spelling, read by the builder below AND by the fan-out resume.  The
    seed FILE is rewritten by every m7 shard, so its own mtime says nothing
    about whether the seed changed; these inputs -- the previous phase's
    finalize output -- are what does.

    The spelling itself: ngc6334's two proposals tag the per-proposal merged
    catalog AFTER the module (matching merge_individual_frames' `_j{proposal}`
    output), as do the per-obs-MERGED proposals (10678: `_o{field}`); every
    other target keeps its token at the END.  The module-slot token is
    `naming.merged_catalog_module_token`, which is what the WRITER
    (merge_individual_frames' `out_obs_`) calls.
    """
    desat = '_unsatstar' if options.desaturated else ''
    bgsub = ('_bgsub' if options.bgsub else '') + '_resbgsub'
    blur_ = '_blur' if options.blur else ''
    _obssuf = _L.obs_token(getattr(options, 'proposal_id', None),
                           getattr(options, 'field', None))
    _modtok = merged_catalog_module_token(
        getattr(options, 'proposal_id', None),
        getattr(options, 'field', None))
    _endsuf = '' if _modtok else _obssuf
    out = []
    for module in modules:
        for filt in filternames:
            p = (f'{cut_bp}/catalogs/{filt.lower()}_{module}{_modtok}_indivexp_merged'
                 f'{desat}{bgsub}{blur_}_m6_dao_basic{_endsuf}_vetted.fits')
            if os.path.exists(p):
                out.append((module, filt, p))
    return out


def xepoch_seed_catalog_path(options, filtername):
    """The other epoch's m7 vetted merged catalog of ``filtername``, or None.

    Off (None) unless ``xepoch_field`` is set; ``xepoch_proposal_id`` and
    ``xepoch_target`` must be set with it.  The name is the one that epoch's
    own m7 finalize writes: ``merged_catalog_path`` for the ``merged`` module
    under that target's basepath (and the same ``--cutout-region`` label as
    this run), plus the vetted end token from ``vetted_obs_tokens`` for that
    epoch's proposal and observation.  The target's basepath comes from the
    fields registry; ``GC_BASEPATH_OVERRIDE`` applies to this run only.

    Raises ValueError when only some of the three are set, and
    FileNotFoundError when the catalog does not exist (the other epoch has not
    finished m7, or the options name a different observation).
    """
    vals = {k: mopt(options, k) for k in
            ('xepoch_field', 'xepoch_proposal_id', 'xepoch_target')}
    given = {k: v not in (None, '') for k, v in vals.items()}
    if not any(given.values()):
        return None
    if not all(given.values()):
        raise ValueError(
            f"the cross-epoch seed needs xepoch_field, xepoch_proposal_id and "
            f"xepoch_target together; missing "
            f"{sorted(k for k, g in given.items() if not g)}")
    from jwst_gc_pipeline import fields as field_registry
    prop = str(vals['xepoch_proposal_id'])
    field = str(vals['xepoch_field'])
    other_bp = _L._cutout_out_basepath(
        field_registry.basepath(str(vals['xepoch_target'])), options)
    merged = merged_catalog_path(other_bp, 'm7', 'merged', filtername, prop,
                                 field, desat=options.desaturated,
                                 bgsub=options.bgsub, resbgsub=True,
                                 blur=options.blur)
    vtok, _ = vetted_obs_tokens(prop, field, filtername=filtername,
                                module='merged')
    path = merged.replace('.fits', f'{vtok}_vetted.fits')
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"cross-epoch seed catalog not found: {path} (target "
            f"{vals['xepoch_target']}, proposal {prop}, observation {field}, "
            f"{filtername}); that epoch's m7 vetted merged catalog must exist "
            f"before this run's m7")
    return path


def _catalog_dva_state(meta):
    """Was the catalog fit on DVA-corrected frames?  Read from its ``WCSGDVA``
    stamp, the crf ``DVACORR`` keyword that ``crowdsource_catalogs_long``
    copies into every catalog it writes.

    ``reduction/dva_correction.py`` writes ``DVACORR = True`` when it applies
    the inter-detector DVA shift and writes nothing otherwise, so an absent
    stamp is an uncorrected frame.  A catalog older than the stamps
    (2026-07-13) is also read as uncorrected; the DVA code dates from
    2026-07-11.  On the production m6 seed inputs of 2026-10-07 this reading
    flags only wd1 (F150W, F444W corrected) and wd2 (F150W corrected).
    """
    val = meta.get('WCSGDVA')
    if val is None:
        return False
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    return str(val).strip().upper() in ('T', 'TRUE', '1')


def _check_crossband_dva_consistency(states, label='m7 crossband seed'):
    """Refuse to combine catalogs fit on DVA-corrected and uncorrected frames.

    The inter-detector DVA correction shifts each detector rigidly about the
    V1 boresight, ~540" from the NIRCam apertures, so each detector moves by
    10-25 mas and only ~5 mas of that is differential.  A reference tie
    absorbs the common part; a field without one (wd2, #1128) keeps it.  A
    band reduced before 2026-07-11 next to a band reduced after it then sits
    ~20 mas away, and a seed position taken from one group lands 0.4-0.8 SW
    px off-star in the other (wd2 F150W: overshoot-refit rows 0.5 mag faint).

    Parameters
    ----------
    states : dict
        ``{label: bool}`` per input catalog (``_catalog_dva_state``).
    label : str
        Caller name for the message.

    Raises
    ------
    RuntimeError
        When both states are present, unless env
        ``CROSSBAND_ALLOW_DVA_MISMATCH`` is on (then it prints a warning).
    """
    on = sorted(k for k, v in states.items() if v)
    off = sorted(k for k, v in states.items() if not v)
    if not (on and off):
        return
    msg = (f"{label}: the input catalogs mix DVA states (WCSGDVA). Corrected: "
           f"{on}; uncorrected or unstamped: {off}. The inter-detector DVA "
           f"correction moves "
           f"each detector by 10-25 mas unless a reference tie absorbs the "
           f"common shift, so positions from one group land off-star in the "
           f"other. Rebuild one group's crf with the other group's "
           f"APPLY_DVA_CORRECTION setting (CROSSBAND_ALLOW_DVA_MISMATCH=1 to "
           f"override).")
    if _handoff_env_flag('CROSSBAND_ALLOW_DVA_MISMATCH', False):
        print("WARNING (override): " + msg, flush=True)
    else:
        raise RuntimeError(msg)


class CrossbandSeedCollapsedError(RuntimeError):
    """The m7 cross-band seed confirmed too small a fraction of the smallest
    band's good detections (``manual_crossband_seed_collapse_action='raise'``)."""


#: Seed files whose collapse warning this process has already printed.  Every
#: m7 (module, filter) iteration rebuilds the same seed, so the message would
#: otherwise repeat once per iteration.
_CROSSBAND_SEED_COLLAPSE_WARNED = set()


def _crossband_seed_health(n_good, n_in_seed, n_seed, ras, decs, snrs, filtidx,
                           flist, *, max_sep_mas, min_frac):
    """Health of a cross-band seed: per-band confirmed fraction and a coarse
    band-to-band offset.

    The fraction of a band is ``n_in_seed[band] / min(n_good)``, capped at 1:
    how many of its good detections sit in a cluster the seed kept, over the
    size of the *shallowest* band (``n_good`` and ``n_in_seed`` are accumulated
    across modules by the caller).  The common denominator is deliberate: a
    star can only be confirmed if the shallowest band detects it, so dividing a
    deeper band by its own, larger ``n_good`` would flag every pair of unequal
    depth as collapsed although every shallow-band star is confirmed.  A
    cluster can hold several detections of one band, hence the cap.  ``frac``
    is the smallest band fraction, so one band registered away from the others
    flags the seed even when the rest agree (with three bands a pooled
    ``n_seed / min(n_good)`` would not).  A
    single-filter target has nothing to confirm against, so its fraction is None
    and it is never flagged.

    The offset is measured between the worst band and the highest median-S/N
    other band by offset-histogram stacking in a 0.3 arcsec window
    (``astrometry_offsets.measure_offset``, ``sweep=False``), as (second minus
    first, the pair ordered by median S/N) in mas with dRA carrying the cos(dec)
    factor.  It is a diagnostic: the histogram peak is only meaningful when the
    offset lies inside that window, so it is recorded only when the measurement
    reports a coherent peak (``offset_ok``); otherwise the offset is None and
    ``offset_ok`` False.  The authority on registration is the m7 cross-filter
    checkpoint.
    """
    from jwst_gc_pipeline.photometry.astrometry_offsets import measure_offset
    health = dict(n_good={k: int(v) for k, v in n_good.items()},
                  n_in_seed={k: int(n_in_seed.get(k, 0)) for k in n_good},
                  n_seed=int(n_seed), max_sep_mas=float(max_sep_mas),
                  min_frac=float(min_frac), frac=None, band_frac=None,
                  worst_band=None, collapsed=False,
                  offset_filters=None, offset_dra_mas=None,
                  offset_ddec_mas=None, offset_npairs=None, offset_ok=None,
                  offset_contrast=None, offset_window_edge_fraction=None)
    bands = [k for k, v in n_good.items() if v > 0]
    worst = None
    if len(bands) >= 2:
        n_ref = float(min(n_good[k] for k in bands))
        band_frac = {k: min(1.0, float(n_in_seed.get(k, 0)) / n_ref)
                     for k in bands}
        worst = min(bands, key=lambda k: band_frac[k])
        health['band_frac'] = band_frac
        health['worst_band'] = worst
        health['frac'] = band_frac[worst]
        health['collapsed'] = bool(health['frac'] < min_frac)
    if len(flist) >= 2:
        med = [(float(np.nanmedian(snrs[filtidx == k])) if np.any(filtidx == k)
                else -np.inf) for k in range(len(flist))]
        rank = [int(k) for k in np.argsort(-np.asarray(med), kind="stable")]
        if worst is None:
            pair = rank[:2]
        else:
            kw = flist.index(worst)
            pair = sorted([kw, next(k for k in rank if k != kw)], key=rank.index)
        k1, k2 = pair
        m1, m2 = filtidx == k1, filtidx == k2
        if m1.any() and m2.any():
            res = measure_offset(
                SkyCoord(ras[m1] * u.deg, decs[m1] * u.deg),
                SkyCoord(ras[m2] * u.deg, decs[m2] * u.deg),
                maxsep=0.3 * u.arcsec, bin_arcsec=0.01, min_pairs=200,
                sweep=False)
            if res is not None:
                health['offset_filters'] = [flist[k1], flist[k2]]
                health['offset_npairs'] = int(res['npairs'])
                health['offset_ok'] = bool(res['ok'])
                health['offset_contrast'] = float(res['contrast'])
                health['offset_window_edge_fraction'] = float(
                    res['window_edge_fraction'])
                if res['ok']:
                    health['offset_dra_mas'] = float(res['dra'])
                    health['offset_ddec_mas'] = float(res['ddec'])
    return health


def _crossband_seed_health_message(health):
    """One-line description of a collapsed seed, naming the counts and offset."""
    counts = ', '.join(f"{k}={v}" for k, v in sorted(health['n_good'].items()))
    fracs = ', '.join(f"{k}={v:.3f}"
                      for k, v in sorted(health['band_frac'].items()))
    msg = (f"WARNING [m7] crossband seed collapsed: {health['n_seed']} positions "
           f"confirmed from good m6 detections ({counts}); confirmed fraction "
           f"of the smallest band's good detections ({fracs}); worst band "
           f"{health['worst_band']} {health['frac']:.3f} < {health['min_frac']:g} "
           f"at a {health['max_sep_mas']:g} mas match radius.")
    if health['offset_dra_mas'] is not None:
        a, b = health['offset_filters']
        msg += (f" Measured {b}-{a} offset (diagnostic, 0.3 arcsec window): "
                f"dRA*cos(dec)={health['offset_dra_mas']:.1f} mas, "
                f"dDec={health['offset_ddec_mas']:.1f} mas "
                f"({health['offset_npairs']} pairs).")
    elif health['offset_ok'] is False:
        a, b = health['offset_filters']
        msg += (f" No coherent {b}-{a} offset peak inside the 0.3 arcsec "
                f"window (offset larger than the window, or unregistered); no "
                f"offset is reported.")
    msg += (" The bands are probably mis-registered by more than the match "
            "radius; repair the reference tie (issues #921, #1198) rather "
            "than widening the radius.  The m7 cross-filter checkpoint and "
            "registration_failsafes.py --scan are the authority on "
            "registration.")
    return msg


def _build_crossband_seed(cut_bp, modules, filternames, options, *,
                          max_sep_mas=MANUAL_DEFAULTS['manual_crossband_seed_max_sep_mas'],
                          min_filters=MANUAL_DEFAULTS['manual_crossband_seed_min_filters'],
                          snr_min=MANUAL_DEFAULTS['manual_crossband_seed_snr_min'],
                          qfit_max=MANUAL_DEFAULTS['manual_crossband_seed_qfit_max'],
                          dedup_radius_mas=30.0,
                          min_frac=MANUAL_DEFAULTS['manual_crossband_seed_min_frac'],
                          collapse_action=MANUAL_DEFAULTS['manual_crossband_seed_collapse_action']):
    """Cross-filter seed for m7 (iter7): STRINGENT -- only positions independently
    confirmed (S/N > snr_min AND qfit < qfit_max) in >= ``min_filters`` filters,
    clustered within ``max_sep_mas``.

    WHY (2026-06-30, root-caused with Adam): the legacy behaviour UNIONED every
    filter's m6 detection and seeded EVERY filter at EVERY position, so a single-
    band (or i2d-structure) detection was force-fit in all bands at the same
    position -> a fake multi-band source with manufactured cross-band-consistent
    positions, stored as if independently detected (the spurious "embedded
    reddened-F405N-excess" set; the cross-band agreement was an artifact of the
    shared seed).  The stringent >=N-filter confirmation -- the long-
    standing TODO -- removes single-band/structure detections from the seed so
    they never propagate.  A genuine source bright enough to matter is confirmed
    in >=2 filters; the rare pure-single-band line emitter is the deliberate cost
    of purity (lower ``min_filters`` via CLI to recover it).

    Provenance: the seed records, per kept position, ``n_filt_confirmed`` and
    ``confirming_filters`` so downstream can tell which bands independently saw it
    (see also the per-band ``independently_detected_<filt>`` flag added at merge
    by ``annotate_independent_detection``).

    CLI overrides (run_manual_pipeline wires these from options, all optional):
      manual_crossband_seed_min_filters (default 2), _snr_min (5), _qfit_max
      (0.2), _max_sep_mas (30).  Set min_filters=1 to restore union-like behavior
      (NOT recommended -- reintroduces the single-band propagation bug).

    The S/N confirmation uses flux / flux_err, the per-frame S/N, while the m6
    vetting floor uses flux / flux_err_prop (``manual_ext_snr_floor_propagated``).
    The seed's stricter definition is deliberate: a seed position is force-fit in
    every band, so it requires a detection that is significant in one frame.

    Seed health (issue #981): bands registered worse than ``max_sep_mas`` apart
    confirm almost nothing (gc-treasury has two NIRCam bands, so one band offset
    by 66-272 mas collapsed the seed on o111, o113, o063 and o138).  For each
    band the build counts the fraction of its good detections that sit in a
    kept cluster (at most 1; the smallest over bands is ``SEEDFRAC``, so with
    three or more bands one mis-registered band is flagged too).  Below
    ``manual_crossband_seed_min_frac`` (0.3) it prints a ``WARNING [m7]
    crossband seed collapsed`` line with the counts and, when the offset
    measurement finds a coherent peak, a coarse band offset.  The numbers
    go into the seed table meta (SEEDFRAC, SEEDCOLL, SEEDNGD, SEEDOFFX/Y) and a
    ``crossband_seed_manual<obs>.health.json`` beside it.
    ``manual_crossband_seed_collapse_action='raise'`` raises
    ``CrossbandSeedCollapsedError`` instead of continuing.  There is no
    wider-radius fallback: the repair is the reference tie.
    """
    from astropy.coordinates import SkyCoord
    _obssuf = _L.obs_token(getattr(options, 'proposal_id', None),
                           getattr(options, 'field', None))
    min_filters = int(getattr(options, 'manual_crossband_seed_min_filters', min_filters))
    snr_min = float(getattr(options, 'manual_crossband_seed_snr_min', snr_min))
    qfit_max = float(getattr(options, 'manual_crossband_seed_qfit_max', qfit_max))
    max_sep_mas = float(getattr(options, 'manual_crossband_seed_max_sep_mas', max_sep_mas))
    min_frac = float(getattr(options, 'manual_crossband_seed_min_frac', min_frac))
    collapse_action = str(getattr(options, 'manual_crossband_seed_collapse_action',
                                  collapse_action))
    if collapse_action not in ('warn', 'raise'):
        raise ValueError(f"manual_crossband_seed_collapse_action must be 'warn' or "
                         f"'raise', got {collapse_action!r}")

    # collect GOOD (independently-confirmed) detections from each filter's m6.
    # The path spelling lives in `crossband_seed_inputs` so the fan-out resume's
    # staleness check reads exactly the list this loop consumes.
    ras = []; decs = []; filtidx = []; snrs = []
    flist = []
    n_good = {}   # good detections per filter, summed over modules
    dva_states = {}
    for module, filt, p in crossband_seed_inputs(cut_bp, modules, filternames,
                                                 options):
        t = Table.read(p)
        if 'skycoord' not in t.colnames or len(t) == 0:
            continue
        dva_states[f'{filt.lower()}/{module}'] = _catalog_dva_state(t.meta)
        sc = t['skycoord'] if isinstance(t['skycoord'], SkyCoord) else SkyCoord(t['skycoord'])
        qf = np.asarray(t['qfit'], float) if 'qfit' in t.colnames else np.zeros(len(t))
        fx = np.asarray(t['flux'], float) if 'flux' in t.colnames else np.full(len(t), np.nan)
        fe = np.asarray(t['flux_err'], float) if 'flux_err' in t.colnames else np.full(len(t), np.nan)
        with np.errstate(invalid='ignore', divide='ignore'):
            snr = np.where(fe > 0, fx / fe, np.nan)
        good = np.isfinite(snr) & (snr > snr_min) & (qf < qfit_max)
        key = f'{filt.lower()}'
        if key not in flist:
            flist.append(key)
        k = flist.index(key)
        n_good[key] = n_good.get(key, 0) + int(good.sum())
        ras.extend(np.atleast_1d(sc.ra.deg)[good])
        decs.extend(np.atleast_1d(sc.dec.deg)[good])
        snrs.extend(snr[good])
        filtidx.extend([k] * int(good.sum()))
    _check_crossband_dva_consistency(dva_states)
    if not ras:
        raise ValueError(f"m7 crossband seed: no confirmed m6 detections under {cut_bp}/catalogs/ "
                         f"(snr>{snr_min}, qfit<{qfit_max})")
    ras = np.array(ras); decs = np.array(decs); snrs = np.array(snrs); filtidx = np.array(filtidx)
    coords = SkyCoord(ras * u.deg, decs * u.deg)
    n = len(coords)
    # union-find cluster within max_sep_mas, tracking filter membership
    parent = np.arange(n)

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    if n > 1:
        i1, i2, _, _ = coords.search_around_sky(coords, max_sep_mas * u.mas)
        for a, b in zip(np.asarray(i1), np.asarray(i2)):
            if a < b:
                ra_, rb_ = find(int(a)), find(int(b))
                if ra_ != rb_:
                    parent[max(ra_, rb_)] = min(ra_, rb_)
    roots = np.array([find(i) for i in range(n)])
    from collections import defaultdict as _dd
    members = _dd(list)
    for i, r in enumerate(roots):
        members[r].append(i)
    seed_ra = []; seed_dec = []; nfilt = []; confl = []
    n_in_seed = {}   # good detections per filter inside a kept cluster
    for r, mem in members.items():
        mem = np.array(mem)
        ufilt = np.unique(filtidx[mem])
        if len(ufilt) < min_filters:
            continue
        for k in filtidx[mem]:
            n_in_seed[flist[k]] = n_in_seed.get(flist[k], 0) + 1
        # seed position = highest-SNR member of the cluster
        best = mem[np.nanargmax(snrs[mem])]
        seed_ra.append(ras[best]); seed_dec.append(decs[best])
        nfilt.append(len(ufilt))
        confl.append(','.join(sorted(flist[k] for k in ufilt)))
    out = crossband_seed_file(cut_bp, options)
    health = _crossband_seed_health(n_good, n_in_seed, len(seed_ra), ras, decs,
                                    snrs, filtidx, flist,
                                    max_sep_mas=max_sep_mas, min_frac=min_frac)
    # the JSON is written first so that an empty or raising build leaves it
    with atomic_write(out.replace('.fits', '.health.json')) as _tmp:
        with open(_tmp, 'w') as _fh:
            json.dump(health, _fh, indent=1, sort_keys=True)
    if health['collapsed']:
        _msg = _crossband_seed_health_message(health)
        if out not in _CROSSBAND_SEED_COLLAPSE_WARNED:
            print(_msg, flush=True)
            _CROSSBAND_SEED_COLLAPSE_WARNED.add(out)
    if not seed_ra:
        raise ValueError(f"m7 crossband seed: 0 positions confirmed in >={min_filters} filters "
                         f"(from {n} good detections) -- loosen manual_crossband_seed_min_filters")
    seed = Table()
    seed['skycoord'] = SkyCoord(np.array(seed_ra) * u.deg, np.array(seed_dec) * u.deg)
    seed['n_filt_confirmed'] = np.array(nfilt, dtype='i4')
    seed['confirming_filters'] = np.array(confl)
    if health['frac'] is not None:
        seed.meta['SEEDFRAC'] = health['frac']
        seed.meta['SEEDCOLL'] = health['collapsed']
        seed.meta['SEEDNGD'] = min(v for v in n_good.values() if v > 0)
    if health['offset_dra_mas'] is not None:
        seed.meta['SEEDOFFX'] = health['offset_dra_mas']
        seed.meta['SEEDOFFY'] = health['offset_ddec_mas']
    # every m7 shard rebuilds this same path -- see write_table_atomic
    write_table_atomic(seed, out)
    print(f"[m7] wrote STRINGENT crossband seed {out} (n={len(seed)} confirmed in "
          f">={min_filters} filters @ {max_sep_mas:g} mas, SNR>{snr_min}, qfit<{qfit_max}; "
          f"from {n} good m6 detections across {len(flist)} filters)", flush=True)
    if health['collapsed'] and collapse_action == 'raise':
        raise CrossbandSeedCollapsedError(_crossband_seed_health_message(health))
    return out


def crossband_seed_file(cut_bp, options):
    """The m7 cross-band seed file ``_build_crossband_seed`` writes (shared by
    every m7 shard of the target/observation)."""
    _obssuf = _L.obs_token(getattr(options, 'proposal_id', None),
                           getattr(options, 'field', None))
    return f'{cut_bp}/catalogs/crossband_seed_manual{_obssuf}.fits'


def m7_band_seed_path(crossband_path, module, filtername):
    """The per-(module, filter) m7 seed ``_build_m7_band_seed`` writes.  The
    ``_vetted`` suffix lets ``_build_i2d_augmented_seed`` write its residual-
    augmented copy next to it (``naming.vetted_to_i2dseed``) instead of over
    the shared cross-band seed."""
    return crossband_path.replace('.fits', f'_{module}_{filtername.lower()}_vetted.fits')


def _dedup_m7_band_seed(xsc, osc, oflux, *, match_mas, dedup_mas):
    """Cross-band to own-band matching of :func:`_build_m7_band_seed` with the
    sub-FWHM dedup.  Returns ``(xflux, own_new, n_dedup)``: the flux of each
    cross-band position (1.0 without an own-band source within ``match_mas``),
    the own-band rows to add to the seed, and how many of them the dedup left
    out.  ``osc`` must not be empty (astropy cannot match against a
    length-0 catalog); the caller skips the dedup without own-band rows.

    A cross-band position takes the flux of its NEAREST own-band source within
    ``match_mas``; that source (its donor) is not added.  Any other own-band
    source is added unless it lies within ``dedup_mas`` of a cross-band
    position, of a donor, or of a brighter own-band source that is added.  An
    own-band source farther from a cross-band position than its donor, and
    wider than ``dedup_mas`` from everything above, stays an own-band seed.

    The donation is many-to-one: each cross-band position looks for its own
    nearest source, so one own-band source can donate its flux to two
    cross-band positions inside ``match_mas`` of it (a faint cross-band
    neighbour inherits the bright source's flux instead of 1.0), and that
    flux is also the neighbour's flux in the companion cut of the caller.
    Donors are marked kept before the brightest-first pass, so a faint donor
    drops a brighter non-donor row inside ``dedup_mas`` of it and that row's
    flux is not used.  Equal fluxes are ordered by position (RA, then Dec),
    so the kept row does not depend on the catalog order.
    """
    from astropy.coordinates import search_around_sky
    if len(osc) == 0:
        raise ValueError("_dedup_m7_band_seed needs at least one own-band row")
    xflux = np.ones(len(xsc))
    donor = np.zeros(len(osc), dtype=bool)
    near_xb = np.zeros(len(osc), dtype=bool)
    if len(xsc):
        idx, sep, _ = xsc.match_to_catalog_sky(osc)
        hit = sep.to_value(u.mas) < match_mas
        xflux[hit] = oflux[idx[hit]]
        donor[idx[hit]] = True
        io, _, _, _ = search_around_sky(osc, xsc, dedup_mas * u.mas)
        near_xb[io] = True
    ia, ib, _, _ = search_around_sky(osc, osc, dedup_mas * u.mas)
    pair = ia != ib
    ia, ib = ia[pair], ib[pair]
    order = np.argsort(ia, kind='stable')
    ia, ib = ia[order], ib[order]
    kept = donor.copy()
    dropped = np.zeros(len(osc), dtype=bool)
    rows = np.unique(ia)
    # brightest first: a row's brighter neighbours are decided before it is
    # (equal fluxes: by position, so the order of the catalog does not matter)
    for i in rows[np.lexsort((osc.dec.deg[rows], osc.ra.deg[rows], -oflux[rows]))]:
        if donor[i]:
            continue
        nbr = ib[np.searchsorted(ia, i, 'left'):np.searchsorted(ia, i, 'right')]
        if near_xb[i] or kept[nbr].any():
            dropped[i] = True
        else:
            kept[i] = True
    # a row near a cross-band position without a close neighbour has no pair
    dropped |= near_xb & ~donor
    return xflux, ~donor & ~dropped, int(dropped.sum())


def _flag_array(col):
    """Boolean array of a flag column stored as bool, integer or 'True' /
    'False' text; masked values are False."""
    arr = np.asarray(np.ma.filled(np.ma.asarray(col), False))
    if arr.dtype.kind in 'US':
        return np.char.lower(arr.astype(str)) == 'true'
    return arr.astype(bool)


def _own_band_snr_and_saturation(own, flux):
    """Per-row ``flux / flux_err`` (0 where ``flux_err`` is not a positive
    finite number) and saturation flag (``is_saturated`` or
    ``replaced_saturated``) of an own-band m6 vetted catalog, for the
    far-companion exemption of :func:`_build_m7_band_seed`."""
    flags = [c for c in ('is_saturated', 'replaced_saturated') if c in own.colnames]
    if 'flux_err' not in own.colnames or not flags:
        raise ValueError(
            "the far-companion exemption needs the own-band catalog's flux_err "
            "and is_saturated / replaced_saturated columns; it has "
            f"{sorted(own.colnames)}")
    ferr = np.asarray(own['flux_err'], dtype=float)
    ok = np.isfinite(ferr) & (ferr > 0)
    snr = np.zeros(len(own))
    snr[ok] = flux[ok] / ferr[ok]
    sat = np.zeros(len(own), dtype=bool)
    for c in flags:
        sat |= _flag_array(own[c])
    return snr, sat


def _build_m7_band_seed(crossband_seed_path, own_vetted_path, filtername, module, *,
                        max_sep_mas=MANUAL_DEFAULTS['manual_crossband_seed_max_sep_mas'],
                        companion_fwhm=MANUAL_DEFAULTS['manual_m7_seed_own_band_companion_fwhm'],
                        companion_max_ratio=MANUAL_DEFAULTS['manual_m7_seed_own_band_companion_max_ratio'],
                        companion_keep_snr=MANUAL_DEFAULTS['manual_m7_seed_own_band_companion_keep_snr'],
                        companion_keep_fwhm=MANUAL_DEFAULTS['manual_m7_seed_own_band_companion_keep_fwhm'],
                        dedup_fwhm=MANUAL_DEFAULTS['manual_m7_seed_dedup_fwhm'],
                        fwhm_arcsec=None, label=''):
    """m7 seed of ONE filter: the cross-band seed UNION this filter's own m6
    vetted catalog (``manual_m7_seed_own_band``; AUTO by default, see
    :func:`_auto_m7_seed_own_band`).

    The cross-band seed keeps only positions confirmed (S/N > 5, qfit < 0.2)
    in >= 2 filters.  Used ALONE as the m7 seed it leaves out every source
    that THIS band's m6 vetting accepted but that is not confirmed in a second
    band, and that m7's own detection does not find again: a third of the m6
    vetted catalog in Brick F182M, Sgr B2 and Sgr A* (126k/378k, 147k/475k,
    96k/271k).  Adding a band's own vetted sources back to ITS OWN seed does
    not propagate a single-band detection to other bands (the failure the
    stringent cross-band seed exists to prevent): each filter's seed gains
    only what that filter's own vetting accepted.

    Against an independent visit (Brick 1182/o004), the own-band sources
    production m7 lacks are confirmed 0.21x as often as the own-band sources
    it keeps (flux-matched; docs/evidence/faint_m7_seed_union).  Faint
    own-band sources close to a brighter seed source are m6 fits in the
    PSF-mismatch ring of that star: within 2 PSF FWHM, those fainter than 0.1x
    their neighbour are confirmed by o004's m6 catalog at the chance rate and
    sit at preferred position angles around it.  Brighter companions at the
    same separations are confirmed 0.3-0.9x as often as the own-band sources
    production m7 keeps (docs/evidence/m7_companion_ratio).  So an own-band
    source is not added when a seed source (cross-band or own-band) within
    ``companion_fwhm`` FWHM is more than ``1 / companion_max_ratio`` times
    brighter; ``companion_fwhm=0`` or ``companion_max_ratio=0`` disables the
    cut (for positive fluxes) and ``companion_max_ratio=1`` cuts every
    fainter source within that radius (the cut before the ratio gate).
    ``fwhm_arcsec`` defaults to the filter's entry in the FWHM table.

    A star the cut leaves out was fitted and subtracted at m6, so m6's
    residual (the image m7 detects on) no longer shows it and m7 does not
    find it again; it stays whole in the final m7 residual.

    Far-companion exemption (``companion_keep_snr``,
    ``manual_m7_seed_own_band_companion_keep_snr``): with
    ``companion_keep_snr`` > 0 an own-band source the cut would leave out is
    added when its own m6 ``flux / flux_err`` is at least
    ``companion_keep_snr`` and every seed source that triggers the cut for it
    lies at least ``companion_keep_fwhm`` FWHM away and is not saturated
    (``is_saturated`` or ``replaced_saturated`` in its m6 row; a cross-band
    position without an own-band m6 row within the match radius counts as
    saturated).  Gc-treasury 10678 F212N, tiles o045 and o105 (both modules):
    the cut leaves out 24,669 and 23,651 own-band rows, and the exemption at
    S/N 50 and 1.75 FWHM returns 53 and 42 of them
    (docs/evidence/m7_companion_keep).  The default 0 leaves the cut as
    described above; the exemption needs the own-band catalog's ``flux_err``
    and saturation columns.  The S/N of a source depends on the band, so the
    option takes a value per band (``--manual-m7-seed-own-band-companion-keep-snr
    F212N=50,F480M=0``; see :func:`band_option.parse_band_values`) and the
    caller passes this function the value of ``filtername``.

    Seed dedup (``dedup_fwhm``, ``manual_m7_seed_dedup_fwhm``): a cross-band
    position and the own-band m6 position of the same star can differ by more
    than ``max_sep_mas`` in the red bands (31 / 41 / 61 mas at p10 / 50 / 90
    in Brick F405N, where the FWHM is 136 mas), and a seed pair that close
    fits one star twice (docs/evidence/close_pair_oversub).  With
    ``dedup_fwhm`` > 0 the match radius between a cross-band position and the
    own-band sources is ``max(max_sep_mas, dedup_fwhm * FWHM)``, and an
    own-band source that is not the flux donor of a cross-band position is
    left out when it lies within ``dedup_fwhm`` FWHM of a cross-band
    position, of a donor, or of a brighter own-band source that is kept.
    Pairs wider than ``dedup_fwhm`` FWHM stay two rows.  ``dedup_fwhm=0``
    uses ``max_sep_mas`` alone and any own-band source within it of a
    cross-band position is left out, the matching before this option.
    The default is 0 (off) until the production seeds are rerun with 0.5;
    0.5 is the documented opt-in value.  The flux donation is many-to-one
    (see :func:`_dedup_m7_band_seed`): with the radius widened to 0.5 FWHM a
    faint cross-band position next to a bright one can inherit the flux of
    the bright one's own-band source.  A filter missing from the FWHM table
    needs ``fwhm_arcsec`` when ``dedup_fwhm`` > 0 or the companion cut is on.

    Seed fluxes: an own-band source keeps its m6 flux; a cross-band position
    takes the flux of the nearest own-band source within the match radius
    (else 1.0, the value ``SeededFinder`` gives a flux-less seed).  Writes
    ``<crossband seed>_<module>_<filt>_vetted.fits`` (one per shard key, as
    the per-module own-band catalogs differ) and returns its path (the
    ``_vetted`` suffix lets ``_build_i2d_augmented_seed`` add residual
    detections to it).
    """
    from astropy.coordinates import SkyCoord, search_around_sky
    # above 1 every candidate would cut itself (the pool holds the candidates)
    if not 0 <= companion_max_ratio <= 1:
        raise ValueError(f"companion_max_ratio must be in [0, 1], got {companion_max_ratio}")
    if companion_keep_snr < 0 or companion_keep_fwhm < 0:
        raise ValueError("companion_keep_snr and companion_keep_fwhm must be >= 0, got "
                         f"{companion_keep_snr} and {companion_keep_fwhm}")
    xb = Table.read(crossband_seed_path)
    xsc = xb['skycoord'] if isinstance(xb['skycoord'], SkyCoord) else SkyCoord(xb['skycoord'])
    own = _L._resolve_seed_skycoords(Table.read(own_vetted_path))
    # An empty own-band catalog still gets its own per-band file (cross-band
    # positions only): returning the shared cross-band seed path instead let
    # _build_i2d_augmented_seed write the residual detections over it.
    if len(own) == 0:
        print(f"[{label}] m7 band seed: own-band m6 vetted catalog is empty; "
              f"cross-band positions only", flush=True)
        osc, oflux = xsc[:0], np.zeros(0)
    else:
        osc = own['skycoord'] if isinstance(own['skycoord'], SkyCoord) else SkyCoord(own['skycoord'])
        oflux = None
        for _fc in ('flux', 'flux_fit'):
            if _fc in own.colnames:
                oflux = np.asarray(own[_fc], dtype=float)
                break
        if oflux is None:
            oflux = np.ones(len(own))
    good = np.isfinite(oflux) & (oflux > 0)
    osnr = osat = None
    if companion_keep_snr > 0 and companion_fwhm > 0 and len(own):
        osnr, osat = _own_band_snr_and_saturation(own, oflux)
        osnr, osat = osnr[good], osat[good]
    osc, oflux = osc[good], oflux[good]

    if dedup_fwhm < 0:
        raise ValueError(f"dedup_fwhm must be >= 0, got {dedup_fwhm}")

    def _fwhm():
        nonlocal fwhm_arcsec
        if fwhm_arcsec is None:
            ftab_path = _L.fwhm_table_path()
            ftab = Table.read(ftab_path)
            row = ftab[ftab['Filter'] == filtername.upper()]
            if len(row) == 0:
                raise ValueError(f"filter {filtername.upper()} is not in the FWHM table "
                                 f"{ftab_path}; pass fwhm_arcsec")
            fwhm_arcsec = float(row['PSF FWHM (arcsec)'][0])
        return fwhm_arcsec

    xflux = np.ones(len(xsc))
    own_new = np.ones(len(osc), dtype=bool)
    n_dedup = 0
    match_mas, dedup_mas = max_sep_mas, 0.0
    if dedup_fwhm > 0 and len(osc):
        dedup_mas = dedup_fwhm * _fwhm() * 1e3
        match_mas = max(max_sep_mas, dedup_mas)
        xflux, own_new, n_dedup = _dedup_m7_band_seed(
            xsc, osc, oflux, match_mas=match_mas, dedup_mas=dedup_mas)
    elif len(osc) and len(xsc):
        idx, sep, _ = xsc.match_to_catalog_sky(osc)
        hit = sep.to_value(u.mas) < max_sep_mas
        xflux[hit] = oflux[idx[hit]]
        _, sep_o, _ = osc.match_to_catalog_sky(xsc)
        own_new = sep_o.to_value(u.mas) >= max_sep_mas
    n_companion = n_keep = 0
    if companion_fwhm > 0 and own_new.any():
        fwhm_arcsec = _fwhm()
        cand = np.flatnonzero(own_new)
        pool_sc = SkyCoord([xsc, osc[cand]]) if len(xsc) else osc[cand]
        pool_flux = np.concatenate([xflux, oflux[cand]])
        ic, ip, sep2d, _ = search_around_sky(osc[cand], pool_sc,
                                             companion_fwhm * fwhm_arcsec * u.arcsec)
        # a flux-less cross-band position (flux 1.0) counts with that flux,
        # as SeededFinder gives it
        dominant = oflux[cand][ic] < companion_max_ratio * pool_flux[ip]
        cut = dominant
        if osnr is not None:
            # far-companion exemption: a pair does not cut a candidate whose
            # own S/N reaches the floor when the brighter source is far
            # enough away and unsaturated.  A cross-band position takes the
            # flag of the own-band row it took its flux from; one without a
            # row counts as saturated.
            pool_sat = np.ones(len(pool_flux), dtype=bool)
            if len(xsc):
                idx, sep, _ = xsc.match_to_catalog_sky(osc)
                hit = sep.to_value(u.mas) < match_mas
                pool_sat[:len(xsc)][hit] = osat[idx[hit]]
            pool_sat[len(xsc):] = osat[cand]
            keep = ((osnr[cand][ic] >= companion_keep_snr)
                    & (sep2d.to_value(u.arcsec) >= companion_keep_fwhm * fwhm_arcsec)
                    & ~pool_sat[ip])
            cut = dominant & ~keep
        companion = np.zeros(len(cand), dtype=bool)
        companion[ic[cut]] = True
        dominated = np.zeros(len(cand), dtype=bool)
        dominated[ic[dominant]] = True
        own_new[cand[companion]] = False
        n_companion = int(companion.sum())
        n_keep = int((dominated & ~companion).sum())
    n_own = int(own_new.sum())
    out = Table()
    out['skycoord'] = (SkyCoord([xsc, osc[own_new]]) if n_own and len(xsc)
                       else (xsc if len(xsc) else osc[own_new]))
    out['flux'] = np.concatenate([xflux, oflux[own_new]])
    out['seed_origin'] = np.array(['crossband'] * len(xsc) + ['own_m6'] * n_own, dtype=str)
    out.meta['COMPFWHM'] = float(companion_fwhm)
    out.meta['COMPRAT'] = float(companion_max_ratio)
    out.meta['NCOMPAN'] = n_companion
    out.meta['COMPKSNR'] = float(companion_keep_snr)
    out.meta['COMPKFWH'] = float(companion_keep_fwhm)
    out.meta['NCOMPKEP'] = n_keep
    out.meta['DEDUPFWH'] = float(dedup_fwhm)
    out.meta['NDEDUP'] = n_dedup
    outpath = m7_band_seed_path(crossband_seed_path, module, filtername)
    write_table_atomic(out, outpath)
    dedup_msg = (f"{n_dedup} within {dedup_fwhm:g} FWHM ({dedup_mas:g} mas) of a seed "
                 f"position or a brighter own-band source left out, "
                 if dedup_fwhm > 0 else "")
    keep_msg = (f", {n_keep} of the {n_keep + n_companion} sources there kept "
                f"(S/N >= {companion_keep_snr:g}, >= {companion_keep_fwhm:g} FWHM from "
                f"every brighter unsaturated neighbour)"
                if osnr is not None else "")
    print(f"[{label}] m7 band seed: {len(xsc)} cross-band + {n_own} own-band m6 "
          f"vetted (not within {match_mas:g} mas of a cross-band position; "
          f"{dedup_msg}"
          f"{n_companion} more within {companion_fwhm:g} FWHM of a seed source "
          f">{1 / companion_max_ratio:g}x brighter left out{keep_msg}) -> {len(out)} "
          f"({os.path.basename(outpath)})", flush=True)
    return outpath

CARTA_EXPORT_COLUMNS = ('flux', 'flux_err', 'qfit', 'cfit', 'flags',
                        'is_saturated', 'replaced_saturated', 'iter_found')


def _write_carta_catalog(cat, path):
    """Write a sibling catalog CARTA can load.

    CARTA rejects the SkyCoord mixin column the science catalog uses
    ("Catalog type not supported"), so give it plain float ra/dec in degrees.
    """
    if 'skycoord' in cat.colnames:
        coords = SkyCoord(cat['skycoord'])
    else:
        coords = SkyCoord(cat['ra'], cat['dec'], unit='deg')
    out = Table()
    out['ra'] = np.asarray(coords.ra.deg, dtype='float64')
    out['dec'] = np.asarray(coords.dec.deg, dtype='float64')
    for col in CARTA_EXPORT_COLUMNS:
        if col in cat.colnames:
            out[col] = np.asarray(cat[col])
    out.write(path, overwrite=True)


def _column_dtype_conflicts(paths, tables):
    """One line per column whose dtype is not the same in every input.

    astropy names the column and the dtypes but not the file, which is what
    the operator needs when the inputs came from a glob.
    """
    lines = []
    for col in sorted({c for t in tables for c in t.colnames}):
        # mixin columns (skycoord) have no dtype -- nothing to compare
        seen = {os.path.basename(p): str(t[col].dtype)
                for p, t in zip(paths, tables)
                if col in t.colnames and hasattr(t[col], 'dtype')}
        if len(set(seen.values())) > 1:
            lines.append(f"  column {col!r} differs: "
                         + ', '.join(f'{f} is {d}' for f, d in seen.items()))
    return lines


def _combine_per_obs_vetted(vetted_path, merged_path, combined_path,
                            this_obs_only, label=''):
    """Combine the per-obs `_o*_vetted` catalogs into the all-obs vetted one.

    Incremental: after obs 001 it holds 001, after 002 it holds 001+002,
    deduplicated by sky position.  Each footprint was already vetted against
    its own obs' data_i2d.

    `this_obs_only` uses just this obs' catalog, for a joint run (one vetting
    pass against the both-obs coadd is the authoritative one, and the `_o*`
    glob would also pick up stale siblings from earlier separate runs) and for
    gc2211, where each obs is a different target.
    """
    if this_obs_only:
        siblings = [vetted_path]
    else:
        siblings = sorted(glob.glob(
            merged_path.replace('.fits', '_o*_vetted.fits')))
    read, tables = [], []
    for path in siblings:
        try:
            tables.append(Table.read(path))
        except (OSError, ValueError, KeyError, IORegistryError) as ex:
            print(f"{label}: cannot read {os.path.basename(path)} ({ex})",
                  flush=True)
        else:
            read.append(path)
    if not tables:
        return
    # This catalog is the m7 seed, so it must never be stale and never be half
    # written.  Drop the previous run's file up front, so a failure below leaves
    # nothing rather than something out of date; then write through a temp file
    # and rename, so a partial write is never readable.  (Writing to the temp
    # file alone would not do -- on failure the old file would survive, which is
    # the case that matters.)
    if os.path.exists(combined_path):
        os.remove(combined_path)
    try:
        combined = tables[0] if len(tables) == 1 else table_vstack(
            tables, metadata_conflicts='silent')
    except (ValueError, TypeError) as ex:
        # Fatal by design -- continuing would leave a stale combined catalog to
        # be read as the m7 seed.  The inputs came from a glob, not from the
        # caller, so say which file is the odd one out; a bare astropy message
        # names the column and dtypes but no filename.
        detail = _column_dtype_conflicts(read, tables)
        if not detail:      # failed for some other reason -- at least say which files
            detail = [f"  inputs: {[os.path.basename(p) for p in read]}"]
        raise VettedCombineError(
            f"cannot combine the per-obs vetted catalogs for "
            f"{os.path.basename(combined_path)}: {type(ex).__name__}: {ex}\n"
            + '\n'.join(detail)) from ex
    if len(tables) > 1 and 'skycoord' in combined.colnames:
        combined = _dedup_combined_vetted(combined)
    # Was a hand-rolled temp+replace whose staging name carried no PID/shard
    # tag, so every concurrent writer of this path used the IDENTICAL temp
    # file -- two writers interleaved inside it and os.replace published the
    # mixture as a well-formed FITS file with wrong contents.  Silent, and
    # worse than the unlink race, which at least raises.  The destination is
    # also deliberately removed just above, widening the window.
    write_table_atomic(combined, combined_path)
    print(f"{label}: combined {len(siblings)} per-obs vetted -> "
          f"{os.path.basename(combined_path)} ({len(combined)} all-obs sources)",
          flush=True)
    # The CARTA sibling is a viewer convenience.  The science catalogs are
    # already on disk at this point, so a failure here must not abort the run.
    try:
        _write_carta_catalog(combined,
                             combined_path.replace('.fits', '_carta.fits'))
    except (OSError, ValueError, TypeError, KeyError, u.UnitsError) as ex:
        print(f"{label}: CARTA catalog export failed "
              f"({type(ex).__name__}: {ex})", flush=True)


def _dedup_combined_vetted(comb, min_sep_deg=0.11 / 3600.0):
    """Spatially dedup the vstacked per-obs vetted catalogs (brighter wins).

    Two former call-site bugs fixed here (2026-07-21):
    * the Euclidean radius test ran on raw RA/Dec degrees, so the RA radius
      lacked the cos(dec) foreshortening (~12% too small at the GC); dedup
      in a local tangent-ish frame (RA scaled by cos of the median dec);
    * a catalog without a ``flux`` column passed ``flux=None``, which crashes
      in ``_dedup_close_sources`` (``np.isfinite(None)``); rank uniformly
      with a finite array instead.
    """
    from astropy.coordinates import SkyCoord as _SC
    csc = _SC(comb['skycoord'])
    cosd = np.cos(np.deg2rad(np.nanmedian(np.asarray(csc.dec.deg, dtype=float))))
    keep = _dedup_close_sources(
        xy=np.column_stack([np.asarray(csc.ra.deg, dtype=float) * cosd,
                            np.asarray(csc.dec.deg, dtype=float)]),
        flux=(np.asarray(comb['flux'], dtype=float) if 'flux' in comb.colnames
              else np.ones(len(comb), dtype=float)),
        min_sep_pix=min_sep_deg, quality=None)[0]
    return comb[keep]


def crossband_ecsv_modules(modules, all_modules=False):
    """The modules whose m7 cross-band table also gets an ECSV twin.

    The merged module only, when the run has one: on the sgrb2 m7 finalize
    (2026-10) the three ECSV writes took 2.3 h against 4.6 min for the same
    tables as FITS, and a release stages only the merged module's table on a
    field whose modules overlap (``stage_release.catalog_modules``).  A run
    with no merged module (a disjoint field, a MIRI run) writes every
    module's, as does ``all_modules`` (``--manual-crossband-ecsv-all-modules``).
    The FITS table is written for every module either way (#1227).
    """
    modules = list(modules)
    if all_modules or 'merged' not in modules:
        return modules
    return ['merged']


def annotate_independent_detection(merged_path, cut_bp, filternames, options, *,
                                   radius_mas=30.0):
    """Add ``independently_detected_<filt>`` to the cross-band merged catalog.

    True iff filter ``<filt>`` has an INDEPENDENT m6 (pre-cross-band-seed)
    detection within ``radius_mas`` of the merged reference position.  This is
    the critical provenance flag: an m7 per-band measurement can be a real
    independent detection OR a cross-band-SEEDED force-fit (the m7 seed pins a
    position from another band; ``_build_crossband_seed``).  Both look identical
    in the merged catalog (same columns, mask=False), so without this flag a
    single-band source force-fit into the other bands reads as a genuine multi-
    band source.  m6 is the last per-band catalog built BEFORE the cross-band
    seed, so an m6 match == band saw it on its own.

    The m7 seed of each band also adds daofind detections on that band's own
    m6 residual (``seed_origin == 'i2d'`` rows of its
    ``crossband_seed_manual*_<module>_<filt>_i2dseed.fits``; see
    ``_build_m7_band_seed``).  Those are independent detections in that band
    too.  They are matched back at the radius the seed builder recorded
    (``DEDUPMAS``: every such row is at least that far from every other seed
    position), as the fitted position can move further than ``radius_mas``
    from the residual-image centroid.

    Tight ``radius_mas`` (30) keeps the dense-field chance-coincidence rate low
    (per-band m6 catalogs are far sparser than the merged catalog).  Additive +
    idempotent: re-running overwrites the flags.  Failure is non-fatal.
    """
    from astropy.coordinates import SkyCoord
    if not os.path.exists(merged_path):
        return
    t = Table.read(merged_path)
    if 'skycoord_ref' not in t.colnames:
        print(f"[provenance] {os.path.basename(merged_path)}: no skycoord_ref; skip", flush=True)
        return
    ref = t['skycoord_ref']
    ref = ref if isinstance(ref, SkyCoord) else SkyCoord(ref)
    desat = '_unsatstar' if options.desaturated else ''
    bgsub = ('_bgsub' if options.bgsub else '') + '_resbgsub'
    blur_ = '_blur' if options.blur else ''
    _obssuf = _L.obs_token(getattr(options, 'proposal_id', None),
                           getattr(options, 'field', None))
    nfilt_indep = np.zeros(len(t), dtype='i4')
    # ngc6334 proposals tag the per-proposal merged catalog after the
    # module (see merge_individual_frames), as do the per-obs-merged proposals
    # (10678 _o{field}; their vetted names carry NO end token); others keep
    # the end token.
    _modtok = merged_catalog_module_token(
        getattr(options, 'proposal_id', None),
        getattr(options, 'field', None))
    _endsuf = '' if _modtok else _obssuf
    _modules = (getattr(options, 'modules', '') or 'merged').split(',')
    _xbseed = crossband_seed_file(cut_bp, options)
    n_m7_i2d = 0
    # Per-filter independence is OR-ed across modules and counted ONCE per
    # filter.  (The previous module-outer loop added ``indep`` to
    # ``nfilt_indep`` once PER MODULE -- double-counting a filter for
    # multi-module runs -- while ``t[col]`` kept only the LAST module's
    # flags, so the flag and the count disagreed.)
    for filt in filternames:
        f = filt.lower()
        col = f'independently_detected_{f}'
        indep = np.zeros(len(t), dtype=bool)
        for module in _modules:
            p = (f'{cut_bp}/catalogs/{f}_{module}{_modtok}_indivexp_merged'
                 f'{desat}{bgsub}{blur_}_m6_dao_basic{_endsuf}_vetted.fits')
            if not os.path.exists(p):
                continue
            m6 = Table.read(p)
            if 'skycoord' not in m6.colnames or len(m6) == 0:
                continue
            sc6 = m6['skycoord'] if isinstance(m6['skycoord'], SkyCoord) else SkyCoord(m6['skycoord'])
            _, sep, _ = ref.match_to_catalog_sky(sc6)
            indep |= np.asarray(sep < radius_mas * u.mas)
        # only this run's m7 seeds: with the own-band seed off, a band seed
        # left over from an earlier run says nothing about this merged catalog
        _m7_own, _ = _phase_seed_switches(options, filt)
        for module in (_modules if _m7_own else []):
            p7 = vetted_to_i2dseed(m7_band_seed_path(_xbseed, module, f))
            if not os.path.exists(p7):
                continue
            s7 = Table.read(p7)
            if 'seed_origin' not in s7.colnames or len(s7) == 0:
                continue
            s7 = s7[np.asarray(s7['seed_origin']).astype(str) == 'i2d']
            if len(s7) == 0:
                continue
            sc7 = s7['skycoord'] if isinstance(s7['skycoord'], SkyCoord) else SkyCoord(s7['skycoord'])
            r7 = max(radius_mas, float(s7.meta.get('DEDUPMAS', radius_mas)))
            _, sep, _ = ref.match_to_catalog_sky(sc7)
            hit7 = np.asarray(sep < r7 * u.mas)
            n_m7_i2d += int((hit7 & ~indep).sum())
            indep |= hit7
        t[col] = indep
        nfilt_indep += indep.astype('i4')
    t['n_filt_independent'] = nfilt_indep
    t.write(merged_path, overwrite=True)
    print(f"[provenance] {os.path.basename(merged_path)}: wrote "
          f"independently_detected_<filt> (+ n_filt_independent); "
          f"{int((nfilt_indep == 0).sum())}/{len(t)} rows have NO independent "
          f"per-band detection (pure cross-band-seeded); {n_m7_i2d} (row, band) "
          f"flags from m7 residual detections alone", flush=True)


#: Columns ``annotate_independent_detection`` adds, by prefix / exact name.
_INDEP_COL_PREFIX = 'independently_detected_'
_INDEP_COUNT_COL = 'n_filt_independent'


def _ref_key_index(table):
    """``{(ra_deg, dec_deg): row}`` over ``skycoord_ref`` (None on a duplicate), and the keys."""
    ref = table['skycoord_ref']
    ref = ref if isinstance(ref, SkyCoord) else SkyCoord(ref)
    keys = list(zip(ref.ra.deg.tolist(), ref.dec.deg.tolist()))
    index = dict(zip(keys, range(len(keys))))
    return (index if len(index) == len(keys) else None), keys


def propagate_independent_detection(merged_path):
    """Copy the independent-detection flags onto the ``_qualcuts*`` subsets.

    ``merge_daophot`` writes the cross-band merged catalog and, in the same
    call, its quality-cut row subsets (``{table}_qualcuts.fits`` and
    ``{table}_qualcuts_oksep<token>.fits``).  ``annotate_independent_detection``
    runs afterwards and rewrites only ``{table}.fits``, so every subset was
    written without ``independently_detected_<filt>`` / ``n_filt_independent``
    -- and the treasury joint catalog, built from the ``_qualcuts_oksep``
    tables, inherited the gap.

    The subsets are row subsets of the merged table, and ``skycoord_ref`` is
    unique per row, so each subset row is joined back to its merged row by
    exact ``(ra, dec)``.  A subset whose rows do not all join exactly once is
    left untouched and reported: it is not a subset of this merged table (a
    stale sibling from another run), and guessing would attach flags to the
    wrong stars.  Returns ``{subset_path: n_rows or None}``.
    """
    stem = merged_path[:-len('.fits')] if merged_path.endswith('.fits') else merged_path
    subsets = sorted(glob.glob(f'{stem}_qualcuts*.fits'))
    if not subsets or not os.path.exists(merged_path):
        return {}
    parent = Table.read(merged_path)
    cols = [c for c in parent.colnames if c.startswith(_INDEP_COL_PREFIX)]
    if _INDEP_COUNT_COL in parent.colnames:
        cols.append(_INDEP_COUNT_COL)
    if not cols or 'skycoord_ref' not in parent.colnames:
        print(f"[provenance] {os.path.basename(merged_path)}: no independent-detection "
              f"columns to propagate", flush=True)
        return {}
    index, _ = _ref_key_index(parent)
    if index is None:
        print(f"[provenance] WARNING: {os.path.basename(merged_path)} has duplicate "
              f"skycoord_ref rows; subsets left without independent-detection flags",
              flush=True)
        return {p: None for p in subsets}
    done = {}
    for path in subsets:
        sub = Table.read(path)
        if 'skycoord_ref' not in sub.colnames:
            print(f"[provenance] WARNING: {os.path.basename(path)}: no skycoord_ref; "
                  f"left without independent-detection flags", flush=True)
            done[path] = None
            continue
        _, keys = _ref_key_index(sub)
        rows = np.array([index.get(k, -1) for k in keys], dtype=np.int64)
        if (rows < 0).any() or len(np.unique(rows)) != len(rows):
            print(f"[provenance] WARNING: {os.path.basename(path)}: "
                  f"{int((rows < 0).sum())}/{len(rows)} rows are not in "
                  f"{os.path.basename(merged_path)}; not a subset of it, left "
                  f"without independent-detection flags", flush=True)
            done[path] = None
            continue
        for c in cols:
            sub[c] = parent[c][rows]
        sub.write(path, overwrite=True)
        done[path] = len(sub)
        print(f"[provenance] {os.path.basename(path)}: copied {len(cols)} "
              f"independent-detection columns from {os.path.basename(merged_path)} "
              f"({len(sub)} rows)", flush=True)
    return done


def write_crossband_ecsv(merged_path):
    """Write the ECSV twin of an annotated cross-band FITS table.

    ``merge_daophot`` writes the ECSV from the in-memory table, which is
    before ``annotate_independent_detection`` adds ``independently_detected_*``
    and ``n_filt_independent`` to the FITS; the ECSV then lacked the columns
    that separate an independent per-band detection from a cross-band-seeded
    force-fit (#1228).  ``run_manual_pipeline`` now passes ``write_ecsv=False``
    to the merge and calls this once the FITS is final, so the twin has the
    FITS table's columns.  ``{stem}.ecsv`` is written beside ``{stem}.fits``;
    returns its path, or None when the FITS is absent.
    """
    from jwst_gc_pipeline.photometry import merge_catalogs as _merge_catalogs
    if not os.path.exists(merged_path):
        return None
    stem = merged_path[:-len('.fits')] if merged_path.endswith('.fits') else merged_path
    table = Table.read(merged_path)
    _merge_catalogs._sanitise_meta_for_yaml(table)
    _merge_catalogs._write_ecsv_twin(table, stem, True)
    return f'{stem}.ecsv'


def _write_crossband_ecsv_guarded(module, ecsv_modules, merged_path, phase):
    """``write_crossband_ecsv`` for the modules that get a twin; never raises.

    A failed write is reported and the run continues, as for the annotation
    steps before it.  Returns the ECSV path, or None when the module has no
    twin, the FITS is absent or the write failed.
    """
    if module not in ecsv_modules:
        return None
    try:
        return write_crossband_ecsv(merged_path)
    except (OSError, ValueError, KeyError,
            yaml.representer.RepresenterError) as exc:
        print(f"manual [{phase}]: writing the ECSV twin of "
              f"{os.path.basename(merged_path)} failed ({exc})", flush=True)
        return None


# ---------------------------------------------------------------------------
# Detection on the merged i2d -> augmented seed for the next per-frame round
# ---------------------------------------------------------------------------
def _structure_noise_keep(data, err, *, xpix, ypix, struct_x=0.0, struct_y=0.0,
                          smooth_box=51, struct_box=51, robust=False):
    """Structure-noise prune (AG 2026-06-13): keep a detection only if its data
    peak rises above the local extended-emission baseline by a combination of
    photon/read noise AND emission-structure noise:

        peak > smoothed_mean + struct_x * real_noise + struct_y * structure_noise

    smoothed_mean   = median-filtered data on ``smooth_box`` (>~5x FWHM, so it
                      follows the large-scale background and leaves the
                      filaments in ``data - smoothed``);
    real_noise      = propagated per-pixel ERR;
    structure_noise = local scatter of (data - smoothed) over ``struct_box`` -- the
                      "noise" introduced by emission structure.  This rejects
                      filament/PAH bumps (high structure noise) while keeping real
                      point sources (peak >> both noises).  Tuned high-purity on
                      sickle F770W: (struct_x, struct_y) ~ (5, 8).

    ``robust``: the default structure_noise is a 51px MEAN-of-squares RMS, which
    is contaminated by the point sources themselves -- a single bright residual
    wing or neighbouring star spikes the window and inflates the threshold for
    every faint source nearby, dropping ~80% of real faint point sources on the
    bg-subtracted m5/m6 residual (cloudc F770W: 1311 point-like detections lost,
    AG 2026-06-28).  ``robust=True`` measures the structure noise with a sliding
    MAD instead (1.4826 * median |hp - median(hp)|), which is immune to source
    spikes and tracks genuine diffuse emission only.  Use it where the bright
    sources have already been subtracted (m5/m6); the constants differ between
    the two metrics (MAD is smaller-magnitude, so it wants a larger struct_y).

    Returns a boolean keep-mask aligned with (xpix, ypix).  No-op if both x,y=0.
    """
    if struct_x == 0.0 and struct_y == 0.0:
        return np.ones(len(xpix), dtype=bool)
    from scipy.ndimage import median_filter, uniform_filter
    from astropy.stats import mad_std
    good = np.isfinite(data)
    filled = np.where(good, data, np.nanmedian(data[good]))
    smoothed = median_filter(filled, size=smooth_box)
    hp = filled - smoothed
    if robust:
        # sliding MAD: spike-immune estimate of the local emission-structure
        # scatter (mean-of-squares below is dominated by point-source spikes).
        hp_med = median_filter(hp, size=struct_box)
        struct_noise = 1.4826 * median_filter(np.abs(hp - hp_med), size=struct_box)
    else:
        struct_noise = np.sqrt(np.clip(uniform_filter(hp**2, size=struct_box), 0, None))
    rn = (np.asarray(err, dtype=float) if err is not None
          else np.full_like(data, mad_std(hp[good])))
    ny, nx = data.shape
    xi = np.clip(np.round(np.asarray(xpix)).astype(int), 0, nx - 1)
    yi = np.clip(np.round(np.asarray(ypix)).astype(int), 0, ny - 1)
    thresh = smoothed[yi, xi] + struct_x * rn[yi, xi] + struct_y * struct_noise[yi, xi]
    return data[yi, xi] > thresh


def _annulus_prominence(image, x, y, *, half=10, core_r=1.5, ann_in=4):
    """(core peak - annulus median) / annulus MAD at each (x, y), as the
    vetting's ``prominence`` column (core r < 1.5 px, annulus 4-10 px); NaN
    within ``half`` px of the edge or with < 10 finite annulus pixels."""
    ny, nx = image.shape
    yo, xo = np.mgrid[-half:half + 1, -half:half + 1]
    rr = np.hypot(xo, yo)
    cm = rr < core_r
    am = (rr >= ann_in) & (rr <= half)
    out = np.full(len(x), np.nan)
    for i, (xi, yi) in enumerate(zip(x, y)):
        if not (np.isfinite(xi) and np.isfinite(yi)):
            continue
        ix, iy = int(round(float(xi))), int(round(float(yi)))
        if not (half <= ix < nx - half and half <= iy < ny - half):
            continue
        st = image[iy - half:iy + half + 1, ix - half:ix + half + 1]
        ann = st[am]
        ann = ann[np.isfinite(ann)]
        core = np.nanmax(st[cm]) if np.any(np.isfinite(st[cm])) else np.nan
        if ann.size < 10 or not np.isfinite(core):
            continue
        bg = np.median(ann)
        spread = 1.4826 * np.median(np.abs(ann - bg))
        if spread > 0:
            out[i] = (core - bg) / spread
    return out


def _peak_fraction(resid, data, x, y):
    """3x3 maximum of ``resid`` over the 3x3 maximum of ``data`` at each (x, y)
    (two images on one grid, NaN ignored): the part of a source's peak that is
    still in the residual.  NaN when either maximum is not finite, when the
    data maximum is not positive, or off the image."""
    ny, nx = resid.shape
    out = np.full(len(x), np.nan)
    for i, (xi, yi) in enumerate(zip(x, y)):
        if not (np.isfinite(xi) and np.isfinite(yi)):
            continue
        ix, iy = int(round(float(xi))), int(round(float(yi)))
        if not (0 <= ix < nx and 0 <= iy < ny):
            continue
        sl = (slice(max(iy - 1, 0), iy + 2), slice(max(ix - 1, 0), ix + 2))
        r, d = resid[sl], data[sl]
        if not (np.isfinite(r).any() and np.isfinite(d).any()):
            continue
        dmax = np.nanmax(d)
        if dmax > 0:
            out[i] = np.nanmax(r) / dmax
    return out


# the bright roundness window keeps no detection within this many pixels of a
# hole of at least this many masked pixels: the rim of a saturated core or the
# edge of the data, where the previous catalog subtracted nothing
_BRIGHT_HOLE_MIN_AREA = 20
_BRIGHT_HOLE_RADIUS_PX = 4.0


def _near_large_hole(mask, x, y, min_area=_BRIGHT_HOLE_MIN_AREA,
                     radius=_BRIGHT_HOLE_RADIUS_PX):
    """Whether each (x, y) (pixel coordinates) lies within ``radius`` pixels of
    a pixel of a hole: an 8-connected blob of at least ``min_area`` True pixels
    of ``mask``.  False for a position that is not finite or lies off the image."""
    from scipy import ndimage
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    out = np.zeros(len(x), dtype=bool)
    lab, n = ndimage.label(np.asarray(mask, dtype=bool), structure=np.ones((3, 3), dtype=int))
    if n == 0:
        return out
    big = np.bincount(lab.ravel(), minlength=n + 1) >= int(min_area)
    big[0] = False
    holes = big[lab]
    if not holes.any():
        return out
    ny, nx = holes.shape
    r = int(np.ceil(radius))
    gy, gx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = np.hypot(gx, gy) < radius
    for i, (xi, yi) in enumerate(zip(x, y)):
        if not (np.isfinite(xi) and np.isfinite(yi)):
            continue
        ix, iy = int(round(float(xi))), int(round(float(yi)))
        y0, y1 = max(iy - r, 0), min(iy + r + 1, ny)
        x0, x1 = max(ix - r, 0), min(ix + r + 1, nx)
        if y0 >= y1 or x0 >= x1:
            continue
        out[i] = bool((holes[y0:y1, x0:x1]
                       & disk[y0 - (iy - r):y1 - (iy - r), x0 - (ix - r):x1 - (ix - r)]).any())
    return out


def _minor_axis_sigma(img, x, y, half=7, level=0.25):
    """Width across the short axis of the source at each (x, y), in pixels of
    ``img``: the square root of the smaller eigenvalue of the covariance of the
    pixel positions, weighted by the pixel values, of the 8-connected pixels at
    or above ``level`` of the 3x3 maximum around (x, y), inside the
    (2 ``half`` + 1)-pixel square window centred there.  A star of the PSF
    width has 0.65-0.9 of its PSF standard deviation (Gaussian stars, peak S/N
    30 to noiseless); a streak one pixel wide, a pair of
    adjacent hot pixels and a single-pixel spike have a smaller one (0 when the
    component has at most two pixels).  NaN when the window is not inside the
    image, or the 3x3 maximum is not finite and positive."""
    from scipy import ndimage
    ny, nx = img.shape
    out = np.full(len(x), np.nan)
    for i, (xi, yi) in enumerate(zip(x, y)):
        if not (np.isfinite(xi) and np.isfinite(yi)):
            continue
        ix, iy = int(round(float(xi))), int(round(float(yi)))
        if ix - half < 0 or iy - half < 0 or ix + half >= nx or iy + half >= ny:
            continue
        cut = img[iy - half:iy + half + 1, ix - half:ix + half + 1]
        core = cut[half - 1:half + 2, half - 1:half + 2]
        if not np.isfinite(core).any():
            continue
        peak = np.nanmax(core)
        if not peak > 0:
            continue
        py, px = np.unravel_index(np.nanargmax(core), core.shape)
        lab, _ = ndimage.label(cut >= level * peak, structure=np.ones((3, 3), dtype=int))
        sel = lab == lab[py + half - 1, px + half - 1]
        if sel.sum() <= 2:
            out[i] = 0.0
            continue
        yy, xx = np.nonzero(sel)
        cov = np.cov(np.vstack([xx, yy]), aweights=cut[sel])
        out[i] = np.sqrt(max(np.linalg.eigvalsh(cov)[0], 0.0))
    return out


def _replaced_saturated_sky(path):
    """``(SkyCoord, None)`` of the rows of catalog ``path`` whose
    ``replaced_saturated`` is True (empty when there are none), or
    ``(None, reason)`` when ``path`` is not given, does not exist, or has no
    ``replaced_saturated`` column.  A masked entry counts as False."""
    from astropy.coordinates import SkyCoord
    if not path:
        return None, 'no reference catalog'
    if not os.path.exists(path):
        return None, f'{os.path.basename(path)} is missing'
    ref = Table.read(path)
    if 'replaced_saturated' not in ref.colnames:
        return None, f'{os.path.basename(path)} has no replaced_saturated column'
    rs = np.asarray(np.ma.filled(ref['replaced_saturated'], False), dtype=bool)
    ref = ref[rs]
    if not len(ref):
        return SkyCoord([], [], unit='deg'), None
    sky = _L._resolve_seed_skycoords(ref)['skycoord']
    return (sky if isinstance(sky, SkyCoord) else SkyCoord(sky)), None
# Cross-band forced seed (opt-in, m7 seed only; see _crossband_forced_seeds).
# The residual footprint mask blanks a disc around each saturated star whose
# radius follows from the star's saturated area (KFAC 4 sqrt(sat_area / pi)
# native pixels + 2 mosaic pixels, at least 8 px from flux_fit 3e4 and 25 px
# from 1e6: the 2026-12 recipe).  The m7 seed is built before the run's satstar
# catalog is consolidated, so the forced seed predicts the disc from the flux of
# the saturated rows of the own-band m6 vetted catalog: radius = A flux^B +
# margin, and at least the radius of each flux tier the row reaches, in arcsec.
# A and B are a log-log least-squares fit of KFAC 4 sqrt(sat_area / pi) native
# pixels against flux_fit over the 33361 rows with a positive sat_area and
# flux_fit of the F212N consolidated satstar catalogs of GC Treasury (10678)
# tiles o045, o105, o118, o130 and o138 (A = 1.583 mosaic px of 0.0315", B = 0.186, scatter
# 0.057 dex).  Only bands with a fit can take the forced seed.
_XBAND_FORCED_SATDISC_AB = {'F212N': (1.583 * 0.0315, 0.186)}
_XBAND_FORCED_SATDISC_MARGIN_AS = 2 * 0.0315
_XBAND_FORCED_SATDISC_TIERS_AS = ((3e4, 8 * 0.0315), (1e6, 25 * 0.0315))


def _max3(img, x, y):
    """3x3 maximum of ``img`` (NaN ignored) at each (x, y); NaN off the image or
    where the 3x3 box has no finite pixel."""
    ny, nx = img.shape
    out = np.full(len(x), np.nan)
    for i, (xi, yi) in enumerate(zip(x, y)):
        if not (np.isfinite(xi) and np.isfinite(yi)):
            continue
        ix, iy = int(round(float(xi))), int(round(float(yi)))
        if not (0 <= ix < nx and 0 <= iy < ny):
            continue
        box = img[max(iy - 1, 0):iy + 2, max(ix - 1, 0):ix + 2]
        if np.isfinite(box).any():
            out[i] = np.nanmax(box)
    return out


def _saturated_disc_radius_as(flux, filtername):
    """Predicted radius (arcsec) of the residual-footprint-mask disc of a
    saturated star of fitted ``flux`` in ``filtername`` (see
    ``_XBAND_FORCED_SATDISC_AB``); the margin alone for a flux that is not
    positive and finite.  ``ValueError`` for a band without a fit."""
    band = str(filtername).upper()
    if band not in _XBAND_FORCED_SATDISC_AB:
        raise ValueError(f"cross-band forced seed: no saturated-disc fit for {band} "
                         f"(bands with one: {', '.join(sorted(_XBAND_FORCED_SATDISC_AB))})")
    a, b = _XBAND_FORCED_SATDISC_AB[band]
    flux = np.asarray(flux, dtype=float)
    good = np.isfinite(flux) & (flux > 0)
    radius = np.full(flux.shape, _XBAND_FORCED_SATDISC_MARGIN_AS)
    radius[good] += a * flux[good] ** b
    for flux_min, r_as in _XBAND_FORCED_SATDISC_TIERS_AS:
        radius = np.where(good & (flux >= flux_min), np.maximum(radius, r_as), radius)
    return radius


def _crossband_forced_seeds(img, mask, ww, filtername, fwhm_pix, pixscale_as,
                            det_min, other_paths, seed_sky, satref_path, label=''):
    """Positions of other-band catalog rows that the band's m7 seed misses but
    its detection image shows: the cross-band forced seed.

    ``img`` is the detection image (the m6 residual minus its smoothed
    background), ``mask`` its masked pixels, ``ww`` its WCS.  A row of a catalog
    in ``other_paths`` (the other bands' m6 vetted catalogs) becomes a seed when
      * no row of ``seed_sky`` (the seed built so far: cross-band, own-band and
        i2d rows) lies within one FWHM of the band (``fwhm_pix`` pixels),
      * the 3x3 maximum of ``img`` there is at least ``det_min``,
      * it lies at least 4 pixels from a hole of 20 or more masked pixels
        (``_near_large_hole``, the bright window's rule), and
      * it lies outside the predicted footprint-mask disc of every saturated row
        (``replaced_saturated`` or ``is_saturated``) of ``satref_path``, the
        band's own m6 vetted catalog (``_saturated_disc_radius_as``).
    Rows of different other bands within one FWHM of each other give one seed,
    the one with the higher 3x3 maximum.  The seed flux is that maximum times
    2 pi (FWHM / 2.355)^2, the volume of a Gaussian of the PSF width.

    Returns ``(SkyCoord, flux, counts)``; ``counts`` holds the number of rows
    left after each step.  With no ``satref_path`` that exists the disc gate
    cannot be applied, and no row is returned.
    """
    from astropy.coordinates import SkyCoord
    _saturated_disc_radius_as(np.zeros(0), filtername)  # ValueError for a band without a fit
    counts = dict(rows=0, far=0, on_image=0, det=0, hole=0, disc=0, kept=0)
    none = (SkyCoord(np.zeros(0), np.zeros(0), unit='deg'), np.zeros(0), counts)
    cats = []
    for p in other_paths:
        t = _L._resolve_seed_skycoords(Table.read(p))
        if len(t) == 0:
            continue
        sc = t['skycoord'] if isinstance(t['skycoord'], SkyCoord) else SkyCoord(t['skycoord'])
        cats.append(sc.icrs)
    if not cats:
        return none
    cand = SkyCoord(cats) if len(cats) > 1 else cats[0]
    counts['rows'] = len(cand)
    match_as = float(fwhm_pix) * float(pixscale_as)
    if len(seed_sky):
        _, sep, _ = cand.match_to_catalog_sky(seed_sky)
        cand = cand[sep.arcsec > match_as]
    counts['far'] = len(cand)
    if len(cand) == 0:
        return none
    x, y = (np.asarray(v, dtype=float) for v in ww.world_to_pixel(cand))
    ny, nx = img.shape
    ix, iy = np.round(x), np.round(y)
    on = np.isfinite(x) & np.isfinite(y) & (ix >= 0) & (iy >= 0) & (ix < nx) & (iy < ny)
    cand, x, y = cand[on], x[on], y[on]
    counts['on_image'] = len(cand)
    peak = _max3(np.where(mask, np.nan, img), x, y)
    keep = np.isfinite(peak) & (peak >= float(det_min))
    counts['det'] = int(keep.sum())
    if keep.any():
        keep[keep] = ~_near_large_hole(mask, x[keep], y[keep])
    counts['hole'] = int(keep.sum())
    if not (satref_path and os.path.exists(satref_path)):
        print(f"[{label}] cross-band forced seed: no own-band catalog for the "
              f"saturated-star discs ({satref_path}); none added", flush=True)
        return none
    ref = _L._resolve_seed_skycoords(Table.read(satref_path))
    sat = np.zeros(len(ref), dtype=bool)
    for col in ('replaced_saturated', 'is_saturated'):
        if col in ref.colnames:
            sat |= np.asarray(ref[col], dtype=bool)
    if sat.any() and keep.any():
        rsc = ref['skycoord'] if isinstance(ref['skycoord'], SkyCoord) else SkyCoord(ref['skycoord'])
        rsc = rsc[sat]
        rflux = (np.asarray(ref['flux'], dtype=float)[sat] if 'flux' in ref.colnames
                 else np.full(int(sat.sum()), np.nan))
        r_as = _saturated_disc_radius_as(rflux, filtername)
        # every saturated row within the largest radius, then its own radius
        # (search_around_sky returns indices into its argument first)
        idx_s, idx_c, sep, _ = cand[keep].search_around_sky(rsc, float(r_as.max()) * u.arcsec)
        inside = np.zeros(int(keep.sum()), dtype=bool)
        hit = sep.arcsec <= r_as[idx_s]
        inside[np.unique(idx_c[hit])] = True
        keep[np.where(keep)[0][inside]] = False
    counts['disc'] = int(keep.sum())
    cand, x, y, peak = cand[keep], x[keep], y[keep], peak[keep]
    # one seed per star seen in several other bands: the higher peak wins
    taken = []
    for i in np.argsort(-peak, kind='stable'):
        if not taken or np.min(np.hypot(x[taken] - x[i], y[taken] - y[i])) > float(fwhm_pix):
            taken.append(int(i))
    sel = np.sort(np.asarray(taken, dtype=int))
    counts['kept'] = len(sel)
    flux = peak[sel] * 2 * np.pi * (float(fwhm_pix) / 2.355) ** 2
    return cand[sel], flux, counts


def _build_i2d_augmented_seed(detection_i2d_path, prev_vetted_path, filtername, *,
                              local_snr_min=5.0, roundlo=-0.5, roundhi=0.5,
                              sharplo=0.4, sharphi=1.2, bg_subtract_path=None,
                              struct_x=0.0, struct_y=0.0, struct_robust=False,
                              coarse_bg_box=0, seed_struct_protect_snr=8.0,
                              noise_floor_box=0, noise_floor_k=5.0,
                              round_loose_max=0.0, round_loose_prom_min=5.0,
                              round_bright_max=0.0, round_bright_snr_min=100.0,
                              round_bright_prom_min=50.0, round_bright_frac_min=0.9,
                              round_bright_width_min=0.60,
                              round_bright_satstar_excl_px=0.0,
                              satstar_ref_path=None,
                              data_i2d_path=None,
                              crossband_forced_det_min=0.0,
                              crossband_forced_paths=(),
                              crossband_forced_satref_path=None,
                              label=''):
    """daofind on the merged i2d co-add, unioned with the previous vetted merged
    catalog, written as a seed catalog (``skycoord`` + ``flux``) for the next
    per-frame PSF-photometry round (the plan's iter3 seed = daofind(i2d) +
    previous catalog).

    ``detection_i2d_path`` is the detection co-add for this iteration, which gets
    progressively cleaner so sources hidden in one stage surface in the next:
      * iter3: raw data i2d
      * iter4: source-subtracted residual i2d (mergedcat residual)
      * iter5: residual i2d with the diffuse background also subtracted
               (``bg_subtract_path``)
    This recovers significant sources (peak/ERR S/N >> 5) that are NOT local
    maxima in the raw co-add because they sit on the wings of brighter stars or
    on nebulosity -- daofind cannot find those at ANY threshold, and lowering the
    threshold only injects noise/nebulosity false positives in crowded fields.
    Subtracting the brighter stars (and then the background) makes them clean
    local maxima with no threshold change -- region-safe.  See possible_stars.reg.

    PSF photometry is *never* run on the i2d -- the fit always runs on the raw
    (or background-subtracted) frames.  This step is detection-only.

    ``round_loose_max`` > ``roundhi`` (opt-in; default 0 = off): also admit
    detections with roundness up to +-``round_loose_max``, but only where they
    rise above their LOCAL structure: annulus prominence (core peak minus 4-10
    px annulus median, over the annulus MAD) on the detection image >=
    ``round_loose_prom_min``.  A faint star on a residual or a neighbour's wing
    is distorted past the tight bound (Brick F182M m7 residual peaks at S/N > 7:
    55% pass +-0.5, 78% pass +-0.8).  The prominence test does NOT reject
    emission knots or filament points once the residual background is
    subtracted (W51 F187N: 25-29 per phase pass prominence >= 5), nor
    diffraction-spike knots, whose thin spike covers little of the annulus.
    At full frame (m6 residual, roundness 0.8) the loose-only seeds sit on the
    brightest 10% of the smoothed background 3x as often as the previous seeds
    (Brick NRCB F182M 31% vs 11%, Sgr B2 F187N 29% vs 11%), and near bright
    stars they pile up at the spike position angles (2x the median bin, vs
    1.3x for the tight seeds).  Admitted loose detections carry
    ``seed_round_loose`` = True in the seed catalog; rows carried over from
    ``prev_vetted_path`` are False.

    ``round_bright_max`` > the outer edge of the tight and loose windows
    (opt-in; default 0 = off): also admit detections with roundness beyond that
    edge, up to +-``round_bright_max``, when they are bright and prominent:
    ERR S/N (peak / i2d ERR at the detection) >= ``round_bright_snr_min``,
    annulus prominence >= ``round_bright_prom_min`` and unsubtracted fraction
    >= ``round_bright_frac_min``: the 3x3 maximum of the detection image over
    the 3x3 maximum of ``data_i2d_path`` (the data co-add on the same grid),
    both after the same background subtraction, which is the part of the
    source's peak that the previous catalog left in the residual.  The S/N and
    prominence floors alone pass the residual lobes of subtracted stars and the
    lumps around saturated cores; the fraction separates them.  In the Brick
    o045 F480M m6 residual (the m7 detection image), 114 detections have
    roundness <= 1.5, ERR S/N >= 100 and prominence >= 50: 4 have a fraction of
    0.94-1.00 and 110 have 0.12-0.84 (median 0.47).  The rim of a hole of the
    detection image (the edge of a saturated core, the edge of the data) is
    unsubtracted as well, so a detection within 4 pixels of a hole of 20 or
    more masked pixels (8-connected) is dropped too: Brick o138 F480M nrcb
    (5614, 412) has a fraction of 0.98 and a peak of 2163 MJy/sr 1.0 pixel from
    a hole of 156 pixels.  A single masked pixel beside a star does not count
    (Brick o045 F480M nrcb (5332, 2213) has one 1.4 pixels from its peak).  A
    thin streak or a single-pixel spike passes the other tests and is not a star:
    the width across the short axis of the detection (``_minor_axis_sigma``)
    must be >= ``round_bright_width_min`` times the PSF standard deviation
    (FWHM / 2.355; 0 = no cut).  A Gaussian star of the PSF width measures
    0.65-0.9 of its standard deviation at peak S/N 30-100 (400 sub-pixel
    positions each); a compact source narrower than the PSF measures less.  Of
    the Brick candidates that reach the width gate (five tiles, every ERR S/N),
    6 of 37 (F480M) and 11 of 160 (F212N) measure 0-0.57 and 0-0.58 of the PSF
    standard deviation; the others measure 0.70-1.25 and 0.63-1.87.  In the
    cutouts most of those 17 are single pixels, or lines and bars one or two
    pixels wide; the few compact blobs among them look like the candidates
    just above the cut, so the cut cannot separate a compact source from a faint
    star.  The S/N and prominence floors are far above the ones of the
    loose window (5 and 5), and the sharpness bounds stay as for the other
    windows.  The ERR S/N floor acts as a flux floor and the ERR differs between
    the bands: of the Brick candidates that pass the other tests 27 of 31
    (F480M) and 3 of 149 (F212N) pass 100, and 31 and 132 pass 30, so F212N
    wants ``round_bright_snr_min`` = 30.  The option takes a value per band
    (``--manual-seed-round-bright-snr-min F212N=30,F480M=100``; see
    :func:`band_option.parse_band_values`) and the caller passes this function
    the value of ``filtername``; the seed catalog records it as ``RBSNRMIN``
    when the window is on.  The fraction floor takes a value per band in the
    same way (``F212N=0.7,F480M=0.9``) and is recorded as ``RBFRACMN``.

    ``round_bright_satstar_excl_px`` > 0 (opt-in; default 0 = off) drops a
    bright-window detection within that many pixels of this grid of a row of
    ``satstar_ref_path`` (the band's own m6 vetted catalog at m7) whose
    ``replaced_saturated`` is True.  Beside a saturated star the satstar fit
    fixes the host flux, and a misfit of its core leaves a residual peak that
    passes the bright gates like a companion would: on o105 F212N the
    fraction floor 0.7 added two rows 2.4-2.5 px from replaced-saturated
    hosts at 52-65 % of the host flux, which the tile test cannot tell from
    real companions.  The distance is measured on the sky and divided by the
    pixel scale of the detection co-add.  The loose and tight windows are not
    affected.  With the exclusion on, a reference that is missing or has no
    ``replaced_saturated`` column cannot be applied, so the bright class is
    dropped (as for a missing ERR plane); the value is recorded as
    ``RBSATEXC``.  A run without an ERR plane, without a
    ``data_i2d_path`` that exists, or with a data co-add of another shape gets
    no bright detection (a gate cannot be applied, so the class is dropped).
    Admitted detections carry ``seed_round_bright`` = True in the seed catalog,
    a column that exists only when the window is on; ``seed_round_loose`` is
    then True only for the detections inside the loose window.  Measurements
    per tile and band: docs/evidence/bright_seed_roundness/README.md.

    ``crossband_forced_det_min`` > 0 (opt-in; default 0 = off; the m7 seed
    only): after the i2d detections, also seed the rows of the catalogs in
    ``crossband_forced_paths`` (the other bands' m6 vetted catalogs) that no
    seed row lies within one FWHM of and where the detection image peaks at
    ``crossband_forced_det_min`` or more, outside the predicted footprint-mask
    discs of the saturated rows of ``crossband_forced_satref_path`` (the band's
    own m6 vetted catalog) and away from holes: see ``_crossband_forced_seeds``.
    Such rows carry ``seed_origin`` = 'xband' and the seed catalog records the
    floor as ``XBDETMIN``.  ``annotate_independent_detection`` does not count
    them as detections of the band (it reads the 'i2d' rows only).  In five
    GC Treasury (10678) tiles at F212N, 40 of the 53 sites where a whole star
    with no seed row and no bright neighbour is left in the masked m7 residual
    have an F480M m6 vetted row that this rule seeds at 100 MJy/sr:
    docs/evidence/crossband_forced_seed/README.md.

    The i2d cutouts are drizzled at the native detector scale (0.063"/px), so the
    per-frame pixel FWHM applies unchanged.  Returns the seed-catalog path.
    """
    from astropy.coordinates import SkyCoord

    outpath = vetted_to_i2dseed(prev_vetted_path)
    if outpath == prev_vetted_path:
        # writing the augmented seed over its own input (a shared seed such as
        # the m7 cross-band seed) corrupts every other shard that reads it
        raise ValueError(f"[{label}] i2d-augmented seed: {os.path.basename(prev_vetted_path)} "
                         f"has no '_vetted.fits' suffix, so the output would overwrite it")

    ftab = Table.read(_L.fwhm_table_path())
    fwhm_pix = float(ftab[ftab['Filter'] == filtername]['PSF FWHM (pixel)'][0])

    with fits.open(detection_i2d_path) as dh:
        names = [h.name for h in dh]
        sci = dh['SCI'] if 'SCI' in names else dh[0]
        data = np.asarray(sci.data, dtype=float)
        ww_i2d = wcs.WCS(sci.header)
        wht = (np.asarray(dh['WHT'].data, dtype=float) if 'WHT' in names else None)
        err = (np.asarray(dh['ERR'].data, dtype=float) if 'ERR' in names else None)
    mask = ~np.isfinite(data)
    if wht is not None:
        mask |= ~np.isfinite(wht) | (wht <= 0)
    # the detection image before any background subtraction: the data co-add of
    # the bright roundness window gets the same subtraction
    data_before = data.copy() if (float(round_bright_max) > 0 and data_i2d_path) else None
    # iter5: also subtract the diffuse background so faint sources sitting on
    # nebulosity become local maxima (same grid as the residual i2d)
    if bg_subtract_path and os.path.exists(bg_subtract_path):
        with fits.open(bg_subtract_path) as bh:
            bn = [h.name for h in bh]
            bsci = bh['SCI'] if 'SCI' in bn else bh[0]
            bg = np.asarray(bsci.data, dtype=float)
        if bg.shape == data.shape:
            data = data - np.where(np.isfinite(bg), bg, 0.0)
        else:
            print(f"[{label}] bg-subtract skipped: shape {bg.shape} != {data.shape}",
                  flush=True)
    elif coarse_bg_box and coarse_bg_box > 0:
        # MIRI early phases (m3/m4, no trustworthy bg map yet): coarse median
        # subtraction so high-local-contrast stars on the huge F770W pedestal
        # become detectable (AG 2026-06-13).  m5/m6 take the bg_subtract_path
        # branch above instead (the real star-subtracted background).
        from scipy.ndimage import median_filter as _medfilt
        _g = np.isfinite(data) & ~mask
        _f = np.where(_g, data, np.nanmedian(data[_g]))
        data = data - _medfilt(_f, size=int(coarse_bg_box))
        print(f"[{label}] coarse-bg detection: subtracted {int(coarse_bg_box)}px median",
              flush=True)
    pixscale_as = float(np.sqrt(np.abs(np.linalg.det(ww_i2d.pixel_scale_matrix))) * 3600.0)
    data_ref = None
    if data_before is not None:
        if not os.path.exists(data_i2d_path):
            print(f"[{label}] bright roundness: data co-add {os.path.basename(data_i2d_path)} "
                  f"is missing", flush=True)
        else:
            with fits.open(data_i2d_path) as rh:
                rn = [h.name for h in rh]
                dref = np.asarray((rh['SCI'] if 'SCI' in rn else rh[0]).data, dtype=float)
            if dref.shape == data.shape:
                data_ref = dref - (data_before - data)
            else:
                print(f"[{label}] bright roundness: data co-add shape {dref.shape} != "
                      f"{data.shape}", flush=True)
            del dref
        del data_before

    # Detection threshold from the local-noise floor (as _build_manual_seed),
    # but the S/N CUT uses the i2d's propagated ERR -- not the empirical
    # local-scatter map.  On the deep co-add the local-scatter map is
    # source-variance dominated, so a local-S/N>=5 cut rejects every real star
    # (the same trap that emptied the raw-frame iter1 seed); peak/ERR is the
    # correct, propagated detection significance here.
    noise_map = compute_local_noise_map(np.where(mask, np.nan, data), smooth_sigma_pix=3.0)
    finite = np.isfinite(noise_map) & (noise_map > 0)
    if not np.any(finite):
        raise ValueError(f"[{label}] i2d local noise map has no positive finite values")
    _tight = max(abs(roundlo), abs(roundhi))
    _loose = float(round_loose_max) > _tight
    # the outer edge of the windows whose only extra gate is the prominence
    _inner = float(round_loose_max) if _loose else _tight
    _bright = float(round_bright_max) > _inner
    if _bright:
        _wide = float(round_bright_max)
    elif _loose:
        _wide = float(round_loose_max)
    else:
        _wide = None
    det = _daofind_emission_floor(
        np.where(mask, 0.0, data), noise_map, mask, fwhm_pix,
        roundlo=roundlo if _wide is None else -_wide,
        roundhi=roundhi if _wide is None else _wide,
        sharplo=sharplo, sharphi=sharphi,
        noise_floor_box=noise_floor_box, noise_floor_k=noise_floor_k, label=label)
    if _wide is not None and len(det):
        # the detections outside the tight bound must rise above local structure
        _rc = [c for c in ('roundness1', 'roundness2') if c in det.colnames]
        _r1 = (np.asarray(det[_rc[0]], dtype=float) if _rc else np.zeros(len(det)))
        _r2 = (np.asarray(det[_rc[1]], dtype=float) if len(_rc) > 1 else _r1)
        outside = ((_r1 < roundlo) | (_r1 > roundhi) | (_r2 < roundlo) | (_r2 > roundhi))
        # beyond the loose window: the bright class, which also needs the ERR S/N
        # gate below (its prominence floor is higher)
        beyond = (outside & ((np.abs(_r1) > _inner) | (np.abs(_r2) > _inner))
                  if _bright else np.zeros(len(det), dtype=bool))
        loose_only = outside & ~beyond
        if np.any(outside):
            xo, yo = _L._best_available_xy(det[outside])
            prom = _annulus_prominence(np.where(mask, np.nan, data),
                                       np.asarray(xo, float), np.asarray(yo, float))
            prom_floor = np.where(beyond[outside], float(round_bright_prom_min),
                                  float(round_loose_prom_min))
            ok = np.ones(len(det), dtype=bool)
            ok[np.where(outside)[0]] = np.isfinite(prom) & (prom >= prom_floor)
            n_prom = n_hole = int(ok[beyond].sum())
            if _bright and np.any(beyond):
                # only a source that the previous catalog left in the residual
                if data_ref is None:
                    ok[beyond] = False
                else:
                    xb, yb = _L._best_available_xy(det[beyond])
                    frac = _peak_fraction(data, data_ref, np.asarray(xb, float),
                                          np.asarray(yb, float))
                    ok[np.where(beyond)[0]] &= (np.isfinite(frac)
                                                & (frac >= float(round_bright_frac_min)))
                    # the unsubtracted rim of a hole (saturated core, edge of the
                    # data) has a fraction near 1 as well
                    _keep = np.where(beyond)[0]
                    _keep = _keep[ok[_keep]]
                    if len(_keep):
                        xk, yk = _L._best_available_xy(det[_keep])
                        ok[_keep] &= ~_near_large_hole(mask, xk, yk)
                    n_hole = int(ok[beyond].sum())
                    # a streak or a single-pixel spike is thinner than any star
                    _keep = _keep[ok[_keep]]
                    if len(_keep) and float(round_bright_width_min) > 0:
                        xk, yk = _L._best_available_xy(det[_keep])
                        width = _minor_axis_sigma(data, np.asarray(xk, float),
                                                  np.asarray(yk, float))
                        ok[_keep] &= (np.isfinite(width)
                                      & (width >= float(round_bright_width_min)
                                         * fwhm_pix / 2.355))
            if _loose:
                print(f"[{label}] i2d daofind loose roundness: {int(loose_only.sum())} "
                      f"detection(s) with roundness in ({roundhi:g},{_inner:g}], "
                      f"{int(ok[loose_only].sum())} kept at prominence >= "
                      f"{float(round_loose_prom_min):g}", flush=True)
            if _bright:
                print(f"[{label}] i2d daofind bright roundness: {int(beyond.sum())} "
                      f"detection(s) with roundness in ({_inner:g},{_wide:g}], "
                      f"{n_prom} kept at prominence >= {float(round_bright_prom_min):g}, "
                      f"{n_hole} at unsubtracted fraction >= "
                      f"{float(round_bright_frac_min):g} and >= {_BRIGHT_HOLE_RADIUS_PX:g} px "
                      f"from a hole of {_BRIGHT_HOLE_MIN_AREA} masked px, "
                      f"{int(ok[beyond].sum())} at width >= "
                      f"{float(round_bright_width_min):g} PSF sigma"
                      + ('' if data_ref is not None else ' (no data co-add: none kept)'),
                      flush=True)
                det['seed_round_bright'] = beyond
            det['seed_round_loose'] = loose_only
            det = det[ok]
        elif _bright:
            det['seed_round_bright'] = beyond
            det['seed_round_loose'] = loose_only
    n_raw = len(det)
    if len(det):
        if err is not None:
            snr_map = np.array(err, dtype=float)
            snr_map[~np.isfinite(snr_map) | (snr_map <= 0)] = np.inf
            det, _ = annotate_and_filter_by_local_snr(
                det, snr_map, snr_threshold=local_snr_min)
            snr_basis = f'ERR S/N>={local_snr_min}'
            if _bright and len(det):
                # the bright class is admitted at the higher ERR S/N only
                _b = np.asarray(det['seed_round_bright'], dtype=bool)
                _hi = np.asarray(det['local_snr'], dtype=float) >= float(round_bright_snr_min)
                print(f"[{label}] i2d daofind bright roundness: {int(_b.sum())} "
                      f"detection(s) at ERR S/N >= {local_snr_min:g}, "
                      f"{int((_b & _hi).sum())} kept at ERR S/N >= "
                      f"{float(round_bright_snr_min):g}", flush=True)
                det = det[~_b | _hi]
        else:
            if _bright and len(det):
                # no ERR plane: the S/N gate cannot be applied, so the class is dropped
                _b = np.asarray(det['seed_round_bright'], dtype=bool)
                print(f"[{label}] i2d daofind bright roundness: no ERR plane, "
                      f"{int(_b.sum())} detection(s) dropped", flush=True)
                det = det[~_b]
            det, _ = annotate_and_filter_by_local_snr(det, noise_map, snr_threshold=0.0)
            snr_basis = 'no ERR -> no S/N cut'
    else:
        snr_basis = '(none)'
    if _bright and float(round_bright_satstar_excl_px) > 0 and len(det):
        # beside a replaced-saturated star a satstar misfit and a companion leave
        # the same residual peak, so the bright class keeps neither
        _b = np.asarray(det['seed_round_bright'], dtype=bool)
        if np.any(_b):
            _ref, _why = _replaced_saturated_sky(satstar_ref_path)
            drop = np.zeros(len(det), dtype=bool)
            if _ref is None:
                drop = _b
                print(f"[{label}] i2d daofind bright roundness: satstar exclusion "
                      f"{float(round_bright_satstar_excl_px):g} px cannot be applied ({_why}), "
                      f"{int(_b.sum())} detection(s) dropped", flush=True)
            else:
                if len(_ref):
                    xb, yb = _L._best_available_xy(det[_b])
                    bsky = ww_i2d.pixel_to_world(np.asarray(xb, dtype=float),
                                                 np.asarray(yb, dtype=float))
                    _, sep, _ = bsky.match_to_catalog_sky(_ref)
                    drop[np.where(_b)[0]] = (sep.arcsec
                                             <= float(round_bright_satstar_excl_px) * pixscale_as)
                print(f"[{label}] i2d daofind bright roundness: {int(_b.sum())} detection(s), "
                      f"{int(drop.sum())} dropped within "
                      f"{float(round_bright_satstar_excl_px):g} px of the {len(_ref)} "
                      f"replaced_saturated row(s) of {os.path.basename(satstar_ref_path)}",
                      flush=True)
            det = det[~drop]
    print(f"[{label}] i2d daofind: {n_raw} -> {len(det)} after {snr_basis}",
          flush=True)

    # structure-noise prune: reject extended-emission bumps (MIRI; AG method).
    # NEVER prune a confident point source.  The struct threshold is
    # smoothed_mean + struct_x*real_noise + struct_y*structure_noise; on a redder
    # NIRCam coadd with bright pervasive nebulosity (W51 F480M) the
    # structure_noise term is huge, so a flat struct(1,2) prune removed 70-91% of
    # i2d detections -- INCLUDING bright real stars sitting on emission, which is
    # exactly what this seed exists to recover (see docstring / possible_stars.reg
    # and the 17 hand-flagged F480M IRS2 stars, 2026-06-28).  The propagated-ERR
    # S/N cut above is the correct significance gate on a coadd; struct prune may
    # only cull MARGINAL detections.  Protect any detection at or above
    # ``seed_struct_protect_snr`` (ERR S/N) from the prune.
    if len(det) and (struct_x or struct_y):
        xd0, yd0 = _L._best_available_xy(det)
        skeep = _structure_noise_keep(np.where(mask, np.nan, data), err, xpix=xd0, ypix=yd0,
                                      struct_x=struct_x, struct_y=struct_y,
                                      robust=struct_robust)
        protect = np.zeros(len(det), dtype=bool)
        if 'local_snr' in det.colnames:
            protect = (np.asarray(det['local_snr'], dtype=float)
                       >= float(seed_struct_protect_snr))
        skeep = np.asarray(skeep, dtype=bool) | protect
        n_before = len(det)
        det = det[skeep]
        print(f"[{label}] struct-noise prune (x={struct_x},y={struct_y},"
              f"robust={struct_robust}, protect ERR S/N>={seed_struct_protect_snr:g}): "
              f"{n_before} -> {len(det)} ({int(protect.sum())} protected)", flush=True)


    # previous vetted merged catalog -> sky
    prev = _L._resolve_seed_skycoords(Table.read(prev_vetted_path))
    prev_sky = prev['skycoord']
    if not isinstance(prev_sky, SkyCoord):
        prev_sky = SkyCoord(prev_sky)
    # where each seed came from; this round's i2d detections become 'i2d'
    prev_origin = (np.asarray(prev['seed_origin']).astype(str)
                   if 'seed_origin' in prev.colnames else np.full(len(prev), 'prev'))
    # the fitted flux: per-frame catalogs use 'flux_fit', the MERGED/vetted
    # catalog uses 'flux'.  Falling through to ones() poisons the next fit --
    # bright stars then start at flux_init=1.0 (orders of magnitude too low) and
    # the free-position LevMar diverges (positions run off the frame), spawning
    # phantom catalog sources.  Try both real columns before the unit fallback.
    prev_flux = None
    for _fc in ('flux_fit', 'flux'):
        if _fc in prev.colnames:
            prev_flux = np.asarray(prev[_fc], dtype=float)
            break
    if prev_flux is None:
        prev_flux = np.ones(len(prev), dtype=float)
        print(f"[{label}] WARNING: no flux/flux_fit column in {os.path.basename(prev_vetted_path)}; "
              f"seeding flux_init=1.0", flush=True)
    # never seed from negative-peak (flux<=0) sources
    _pos = prev_flux > 0
    if not np.all(_pos):
        prev_sky = prev_sky[_pos]
        prev_flux = prev_flux[_pos]
        prev_origin = prev_origin[_pos]
        print(f"[{label}] dropped {int(np.sum(~_pos))} non-positive-flux prev seeds",
              flush=True)

    # i2d detections -> sky, keep only those NOT already in the previous catalog
    n_new = 0
    match_as = max(1.0, 0.5 * fwhm_pix) * pixscale_as
    if len(det):
        # photutils 2.x emits xcentroid/ycentroid, 3.x x_centroid/y_centroid
        xd, yd = _L._best_available_xy(det)
        det_sky = ww_i2d.pixel_to_world(np.asarray(xd, dtype=float),
                                        np.asarray(yd, dtype=float))
        det_flux = (np.asarray(det['flux'], dtype=float)
                    if 'flux' in det.colnames else np.ones(len(det), dtype=float))
        if len(prev_sky):
            _, sep, _ = det_sky.match_to_catalog_sky(prev_sky)
            fresh = sep.arcsec > match_as
        else:
            fresh = np.ones(len(det_sky), dtype=bool)
        n_new = int(np.sum(fresh))
        if n_new:
            all_sky = SkyCoord([prev_sky, det_sky[fresh]]) if len(prev_sky) else det_sky[fresh]
            all_flux = np.concatenate([prev_flux, det_flux[fresh]])
        else:
            all_sky, all_flux = prev_sky, prev_flux
    else:
        all_sky, all_flux = prev_sky, prev_flux

    # cross-band forced seed (opt-in): other-band rows the seed misses where the
    # detection image shows a source
    n_xb = 0
    _xband = float(crossband_forced_det_min) > 0
    if _xband:
        xb_sky, xb_flux, xb_counts = _crossband_forced_seeds(
            data, mask, ww_i2d, filtername, fwhm_pix, pixscale_as,
            float(crossband_forced_det_min), crossband_forced_paths, all_sky,
            crossband_forced_satref_path, label=label)
        n_xb = len(xb_flux)
        print(f"[{label}] cross-band forced seed: {xb_counts['rows']} other-band row(s), "
              f"{xb_counts['far']} beyond 1 FWHM of a seed row, {xb_counts['on_image']} on the "
              f"detection image, {xb_counts['det']} at a 3x3 peak >= "
              f"{float(crossband_forced_det_min):g}, {xb_counts['hole']} away from holes, "
              f"{xb_counts['disc']} outside the saturated-star discs, {n_xb} after merging "
              f"the bands", flush=True)
        if n_xb:
            all_sky = (SkyCoord([all_sky, xb_sky.transform_to(all_sky)]) if len(all_sky)
                       else xb_sky)
            all_flux = np.concatenate([all_flux, xb_flux])

    n_prev = len(prev_origin)
    out = Table()
    out['skycoord'] = all_sky
    out['flux'] = all_flux
    out['seed_origin'] = np.concatenate([prev_origin, np.full(n_new, 'i2d'),
                                         np.full(n_xb, 'xband')]).astype(str)
    _det_loose = (np.asarray(det['seed_round_loose'], dtype=bool)[fresh]
                  if n_new and 'seed_round_loose' in det.colnames
                  else np.zeros(n_new, dtype=bool))
    out['seed_round_loose'] = np.concatenate([np.zeros(n_prev, dtype=bool), _det_loose,
                                              np.zeros(n_xb, dtype=bool)])
    if _bright:
        # only written with the window on, so the default seed table is unchanged
        _det_bright = (np.asarray(det['seed_round_bright'], dtype=bool)[fresh]
                       if n_new and 'seed_round_bright' in det.colnames
                       else np.zeros(n_new, dtype=bool))
        out['seed_round_bright'] = np.concatenate([np.zeros(n_prev, dtype=bool), _det_bright,
                                                   np.zeros(n_xb, dtype=bool)])
    # every 'i2d' row is at least this far from every prev seed
    # (annotate_independent_detection matches them back at this radius)
    out.meta['DEDUPMAS'] = float(match_as * 1e3)
    if _bright:
        # the ERR S/N and fraction floors of this band, only with the window on
        # (see seed_round_bright)
        out.meta['RBSNRMIN'] = float(round_bright_snr_min)
        out.meta['RBFRACMN'] = float(round_bright_frac_min)
        if float(round_bright_satstar_excl_px) > 0:
            out.meta['RBSATEXC'] = float(round_bright_satstar_excl_px)
    if _xband:
        # the detection floor of the cross-band forced seed, only with it on
        out.meta['XBDETMIN'] = float(crossband_forced_det_min)
    # keyed by (filter, module), not by shard -- see write_table_atomic
    write_table_atomic(out, outpath)
    print(f"[{label}] i2d-augmented seed: {len(prev_sky)} prev + {n_new} new i2d "
          + (f"+ {n_xb} cross-band forced " if _xband else '')
          + f"-> {len(out)} ({os.path.basename(outpath)})", flush=True)
    return outpath


# ---------------------------------------------------------------------------
# Orchestrator (mirrors _run_cutout_pipeline; manual phases, basic-only)
# ---------------------------------------------------------------------------
def _run_one_frame_manual(args):
    """Pickleable per-frame worker for ProcessPoolExecutor parallelism in
    ``run_manual_pipeline``.  ``args`` is a dict whose keys mirror the kwargs of
    ``do_photometry_step_manual``.  Returns ``(filename, ok, err_str_or_None)``.

    Only ``_L.CutoutNoOverlap`` is a legitimate non-fatal outcome (a frame that
    does not overlap a requested cutout region).  EVERY other failure is reported
    back as ``(False, err)`` and the caller HARD-CRASHES the whole run: silently
    dropping any exposure from any phase irrecoverably corrupts all later steps
    and the final catalog/mosaic.  Transient I/O (e.g. a truncated FITS read on a
    busy shared filesystem) is retried a few times first so a flaky read does not
    spuriously abort a long run; a persistent failure still aborts.
    """
    import time as _time
    filename = args['filename']
    _N_RETRY = 4
    last_err = None
    for _attempt in range(_N_RETRY):
        try:
            do_photometry_step_manual(
                args['options'], args['filtername'], args['module'], args['detector'],
                args['field'], args['basepath'], filename, args['proposal_id'],
                manual_phase=args['manual_phase'],
                exposurenumber=args['exposurenumber'],
                visit_id=args['visit_id'], vgroup_id=args['vgroup_id'],
                bg_boxsizes=args['bg_boxsizes'],
                use_webbpsf=args['use_webbpsf'], pupil=args['pupil'],
                prev_seed_catalog=args['prev_seed_catalog'],
                resbg_path=args['resbg_path'],
                satstar_flux_overrides=args.get('satstar_flux_overrides'),
                satstar_flux_drops=args.get('satstar_flux_drops'),
                merge_label=args.get('merge_label'),
                xepoch_seed_catalog=args.get('xepoch_seed_catalog'))
            return (filename, True, None)
        except _L.CutoutNoOverlap as ex:
            return (filename, False, f'no-overlap: {ex}')
        except (OSError, IOError) as ex:
            # Transient shared-filesystem read errors ("Header missing END card",
            # truncated reads, stale NFS handles) -- retry with backoff.
            last_err = f'{type(ex).__name__}: {ex}\n{traceback.format_exc()}'
            if _attempt < _N_RETRY - 1:
                _time.sleep(2.0 * (_attempt + 1))
                continue
            return (filename, False, last_err)
        except Exception as ex:
            return (filename, False,
                    f'{type(ex).__name__}: {ex}\n{traceback.format_exc()}')


def _never_cofit_duplicates(sc, support, flux, cofit_positions, *,
                            dedup_arcsec=1.0, match_arcsec=0.1,
                            return_keeper=False, distinct_pairs=None,
                            demote=None):
    """Which in-field satstar rows are same-star duplicates of a better row.

    Two ``replaced_saturated`` rows within ``dedup_arcsec`` are treated as ONE
    star only when no single per-exposure satstar run ever fit both: in every
    run in ``cofit_positions`` (the accepted AND gate-rejected fits of one
    frame at one phase), at most one of the two has a fit within
    ``min(match_arcsec, sep/2)``.  A star whose truncated fit at a detector
    edge lands 0.2-0.8" from its proper fit in the other frames has no such
    frame and is collapsed.  Such a pair is a LINK.

    Duplicate sets are built by complete linkage, nearest link first: links
    are taken in order of increasing separation, and two sets merge only
    when EVERY pair across them is a link.  So every set is a clique of
    links: no two of its rows were ever fit side by side, and no two are
    more than ``dedup_arcsec`` apart.  Each set then keeps one row, chosen by
    per-exposure support (``support``, e.g. ``satstar_nframes``) and then
    flux, so the best-measured member is the one kept -- not the member
    nearest the median flux, which in a two-member set is simply the first
    row.  Support decides only the survivor, never which rows share a set.

    Worked cases (A at 0", B at 0.75", C at 1.6"; A-B and B-C within 1.0",
    A-C not; B has the most support):

    * A and C fit side by side in one run: A-B is the nearest link, so A and
      B form a set; C is co-fit with A, cannot join it, and is kept.  B and
      C remain.
    * No run fits any two of them: the same sets, B and C remain.  A and C
      were never compared (they are 1.6" apart), so they share no set.
    * A, B and C co-fit with each other: nothing is linked, all three kept.

    Growing sets in support order instead of by separation goes wrong on
    o111 F212N m6 (#975 review): a row 0.7" from a bright star, co-fit with
    a duplicate fit 0.2" from the star, would join the star's set first,
    keeping the 0.2" duplicate and dropping the co-fit star.  Nearest link
    first puts the duplicate with the star and keeps the co-fit star.

    A blended fit at the midpoint of two stars that one run resolves (A, B
    0.6" apart and co-fit; M between them with more support) keeps M and
    whichever of A/B is farther from M: the rows that remain are a blend
    plus one of its components, so that component's flux is counted twice
    in that area.  The legacy 1.0" friends-of-friends keeps a single row
    there.

    With no runs at all every pair within ``dedup_arcsec`` counts as never
    co-fit, which is the legacy collapse; :func:`_clean_offfov_dups_and_offfield`
    therefore keeps every in-field row when ``cofit_positions`` holds no
    positions.

    Parameters
    ----------
    sc : SkyCoord
        Positions of the candidate (in-field ``replaced_saturated``) rows.
    support, flux : array-like
        Per-row support count and flux; NaN sorts last.
    cofit_positions : list of SkyCoord
        One entry per per-exposure satstar run (accepted + rejected rows).
    dedup_arcsec, match_arcsec : float
        Pair radius and per-exposure match radius (arcsec).
    return_keeper : bool
        Also return, per row, the index of the kept row whose set it joined
        (its own index when kept).
    distinct_pairs : callable, optional
        ``distinct_pairs(i1, i2, sep_arcsec)`` -> bool array, called once
        with every never-co-fit pair (row indices into ``sc``).  A True pair
        is treated like a co-fit one: not a link, so its rows never share a
        set.  ``SATSTAR_INFIELD_DEDUP='cofit_residual'`` passes
        :func:`_satstar_residual_distinct_pairs` here.
    demote : array-like of bool, optional
        Rows ranked below every non-demoted row when a set picks its
        survivor (support and flux still order the rest).  Changes only
        which row survives, never which rows share a set.

    Returns
    -------
    ndarray of bool
        True for rows to drop.  With ``return_keeper``, ``(drop, keeper)``.
    """
    from astropy.coordinates import search_around_sky
    n = len(sc)
    drop = np.zeros(n, bool)
    keeper = np.arange(n)
    if n < 2:
        return (drop, keeper) if return_keeper else drop
    i1, i2, sep, _ = search_around_sky(sc, sc, dedup_arcsec * u.arcsec)
    pair = i1 < i2
    i1, i2, sep = i1[pair], i2[pair], sep.arcsec[pair]
    if len(i1) == 0:
        return (drop, keeper) if return_keeper else drop
    involved = np.unique(np.concatenate([i1, i2]))
    sc_inv = sc[involved]
    slot = np.full(n, -1)
    slot[involved] = np.arange(len(involved))
    r_pair = np.minimum(float(match_arcsec), 0.5 * sep)
    cofit = np.zeros(len(i1), bool)
    for pos in cofit_positions:
        if pos is None or len(pos) == 0:
            continue
        idx, d2d, _ = sc_inv.match_to_catalog_sky(pos)
        d = d2d.arcsec
        a, b = slot[i1], slot[i2]
        cofit |= ((d[a] < r_pair) & (d[b] < r_pair) & (idx[a] != idx[b]))
    if distinct_pairs is not None and (~cofit).any():
        cand = np.where(~cofit)[0]
        apart = np.asarray(distinct_pairs(i1[cand], i2[cand], sep[cand]),
                           dtype=bool)
        cofit[cand[apart]] = True       # a pair shown distinct: not a link
    links = {}
    for a, b in zip(i1[~cofit], i2[~cofit]):
        links.setdefault(int(a), set()).add(int(b))
        links.setdefault(int(b), set()).add(int(a))
    # complete linkage, nearest link first: merge two sets only when every
    # pair across them is a link (within the radius and never co-fit)
    root = {}                       # row -> parent row; absent = its own root
    members = {}                    # root -> rows of its set (size > 1 only)

    def _root(a):
        while a in root:
            a = root[a]
        return a

    for p in np.argsort(sep, kind='stable'):
        if cofit[p]:
            continue
        ra, rb = _root(int(i1[p])), _root(int(i2[p]))
        if ra == rb:
            continue
        ma, mb = members.get(ra, [ra]), members.get(rb, [rb])
        if all(y in links[x] for x in ma for y in mb):
            root[rb] = ra
            members[ra] = ma + mb
            members.pop(rb, None)
    sup = np.nan_to_num(np.asarray(support, dtype=float), nan=-np.inf)
    fl = np.nan_to_num(np.asarray(flux, dtype=float), nan=-np.inf)
    rank = np.empty(n, int)
    if demote is None:
        rank[np.lexsort((-fl, -sup))] = np.arange(n)
    else:
        rank[np.lexsort((-fl, -sup, np.asarray(demote, dtype=bool)))] = np.arange(n)
    for grp in members.values():
        best = min(grp, key=rank.__getitem__)
        for m in grp:
            keeper[m] = best
    drop = keeper != np.arange(n)
    return (drop, keeper) if return_keeper else drop


def _satstar_cofit_positions(pipeline_dir, proposal_id=None, field=None,
                             phase=None, frame_variants=None):
    """Per-exposure satstar fit positions for :func:`_never_cofit_duplicates`.

    One SkyCoord per per-exposure satstar run: the accepted
    (``*_m<N>_satstar_catalog.fits``) and gate-rejected
    (``*_m<N>_satstar_rejected.fits``) rows of the same frame and phase,
    re-projected through the frame's current WCS the way the consolidated
    catalog is.  On a tree shared by several observations only this
    observation's files are read (same scoping as ``load_satstar_catalog``).

    ``phase`` is the merge's iteration label.  Each exposure contributes the
    same run ``load_satstar_catalog`` reads for it (#983): that phase's
    catalog, or its latest earlier one, and the rejected file written beside
    it.  Pooling every phase on disk let an older run's detections decide
    whether two rows were ever fit side by side.

    ``frame_variants`` is the frame variant(s) of the frames the merge reads,
    as for ``load_satstar_catalog`` (#1194).

    The positions are the ``'positions'`` of :func:`_satstar_cofit_runs`.
    """
    return [run['positions'] for run in _satstar_cofit_runs(
        pipeline_dir, proposal_id=proposal_id, field=field, phase=phase,
        frame_variants=frame_variants, frame_shapes=False)]


def _satstar_cofit_runs(pipeline_dir, proposal_id=None, field=None,
                        phase=None, frame_variants=None, frame_shapes=True):
    """Per-exposure satstar runs, as read by :func:`_satstar_cofit_positions`.

    One dict per run (one frame at one phase), in the order
    :func:`_satstar_cofit_positions` returns them:

    * ``'positions'`` -- SkyCoord of the accepted then the gate-rejected
      fits (finite only), re-projected through the frame's current WCS;
    * ``'accepted'`` -- the accepted fits alone (empty when the run has no
      accepted row);
    * ``'xy'`` -- ``(N, 2)`` frame pixel ``xcentroid``/``ycentroid`` of each
      of ``'positions'`` (NaN where the column is absent; the satstar
      ``x_fit``/``y_fit`` are stamp coordinates, not frame ones);
    * ``'frame'``, ``'wcs'``, ``'shape'`` -- the exposure, its WCS and
      ``(ny, nx)``; None when the frame is not on disk or unreadable (the
      shape also when ``frame_shapes`` is False, which skips reading every
      frame's SCI header);
    * ``'residual'`` -- the run's ``*_satstar_residual.fits`` path (it may
      not exist), None when the run has no accepted catalog.

    ``SATSTAR_INFIELD_DEDUP='cofit_residual'`` reads the residual and the
    frame (:func:`_satstar_residual_distinct_pairs`) and the pixel
    positions (:func:`_satstar_edge_only_rows`).

    ``frame_variants`` selects the runs as in :func:`_satstar_cofit_positions`
    (#1194).
    """
    from jwst_gc_pipeline.photometry.merge_catalogs import (
        satstar_obs_scope, satstar_catalog_in_observation)
    from jwst_gc_pipeline.photometry.satstar_phase_selection import (
        format_phase_report, select_rejected_for_catalogs,
        select_satstar_phase_files)
    from jwst_gc_pipeline.photometry.satstar_wcs_refresh import (
        frame_path_for_satstar_catalog, refresh_satstar_skycoords)
    tail = re.compile(r'_satstar_(catalog|rejected)\.fits$')
    phase_tail = re.compile(r'_m\d+_satstar_(catalog|rejected)\.fits$')
    files = sorted(glob.glob(os.path.join(pipeline_dir, '*_satstar_catalog.fits'))
                   + glob.glob(os.path.join(pipeline_dir, '*_satstar_rejected.fits')))
    files = [f for f in files if phase_tail.search(os.path.basename(f))]
    obs_scope = satstar_obs_scope(proposal_id, field)
    if obs_scope:
        files = [f for f in files
                 if satstar_catalog_in_observation(f, proposal_id, obs_scope)]
    accepted, _acc_report = select_satstar_phase_files(
        [f for f in files if f.endswith('_satstar_catalog.fits')], phase=phase,
        frame_variants=frame_variants)
    rejected, _ = select_rejected_for_catalogs(
        [f for f in files if f.endswith('_satstar_rejected.fits')], accepted,
        phase=phase, frame_variants=frame_variants)
    print(f"  satstar co-fit positions: "
          f"{format_phase_report(_acc_report)}", flush=True)
    files = sorted(accepted + rejected)
    runs = {}
    wcs_cache = {}
    shape_cache = {}
    n_stale = 0
    for fn in files:
        tbl = Table.read(fn)
        if len(tbl) == 0 or 'skycoord_fit' not in tbl.colnames:
            continue
        # The frame is found from the ACCEPTED catalog's name (the rejected
        # file of the same run has the same stem), so both are re-projected
        # through the frame's current WCS; frame_path_for_satstar_catalog only
        # parses the *_satstar_catalog.fits tail.
        frame = frame_path_for_satstar_catalog(tail.sub('_satstar_catalog.fits', fn))
        if frame is not None:
            if frame not in wcs_cache:
                wcs_cache[frame] = frame_wcs(frame)
            tbl, _shift = refresh_satstar_skycoords(tbl, wcs=wcs_cache[frame],
                                                    catalog_path=fn)
            if frame not in shape_cache:
                shape_cache[frame] = (_frame_sci_shape(frame) if frame_shapes
                                      else None)
        else:
            n_stale += 1
        pos = SkyCoord(tbl['skycoord_fit'])
        ok = np.isfinite(pos.ra.deg) & np.isfinite(pos.dec.deg)
        if ok.any():
            stem = tail.sub('', fn)
            if 'xcentroid' in tbl.colnames and 'ycentroid' in tbl.colnames:
                xy = np.column_stack([np.asarray(tbl['xcentroid'], float),
                                      np.asarray(tbl['ycentroid'], float)])[ok]
            else:
                xy = np.full((int(ok.sum()), 2), np.nan)
            run = runs.setdefault(stem, {
                'pos': [], 'acc': [], 'xy': [], 'frame': None, 'wcs': None,
                'shape': None, 'residual': None})
            run['pos'].append(pos[ok])
            run['xy'].append(xy)
            if fn.endswith('_satstar_catalog.fits'):
                run['acc'].append(pos[ok])
                run['residual'] = stem + '_satstar_residual.fits'
            if frame is not None:
                run['frame'] = frame
                run['wcs'] = wcs_cache[frame]
                run['shape'] = shape_cache[frame]
    if n_stale:
        print(f"  satstar co-fit positions: {n_stale} of {len(files)} per-exposure "
              f"satstar file(s) have no frame on disk; their stored sky positions "
              f"are used", flush=True)
    from astropy.coordinates import concatenate as _sc_concat

    def _cat(v):
        if not v:
            return SkyCoord([], [], unit='deg')
        return _sc_concat(v) if len(v) > 1 else v[0]

    return [{'stem': stem, 'positions': _cat(r['pos']),
             'accepted': _cat(r['acc']), 'xy': np.concatenate(r['xy']),
             'frame': r['frame'], 'wcs': r['wcs'], 'shape': r['shape'],
             'residual': r['residual']}
            for stem, r in runs.items()]


def _frame_sci_shape(frame):
    """``(ny, nx)`` of a frame's SCI extension, or None (logged) when the
    header cannot be read."""
    try:
        hdr = fits.getheader(frame, 'SCI')
    except (OSError, KeyError) as ex:
        print(f"  satstar co-fit runs: no SCI header in "
              f"{os.path.basename(frame)} ({type(ex).__name__}: {ex})",
              flush=True)
        return None
    if 'NAXIS1' not in hdr or 'NAXIS2' not in hdr:
        return None
    return int(hdr['NAXIS2']), int(hdr['NAXIS1'])


#: ``SATSTAR_INFIELD_DEDUP='cofit_residual'`` keeps a never-co-fit pair as two
#: stars when, in at least one frame that fits only the better-ranked
#: member, the satstar residual at the other member holds BOTH at least this
#: fraction of its peak light above the local background ...
#: (env ``SATSTAR_INFIELD_RESID_RATIO_MIN``) ...
_RESID_DEDUP_RATIO_MIN = 0.5
#: ... AND, summed within ``_RESID_DEDUP_APER_PX`` of it, at least this
#: fraction of its own fitted flux (same frame; env
#: ``SATSTAR_INFIELD_RESID_FLUX_MIN``).  Tuned on gc-treasury 10678 m7
#: o078 + o043 only (F480M and F212N), where the kept rows sit at >= 0.29
#: (F480M) / >= 0.445 (F212N) and the rejected ones at <= 0.067 or below
#: zero; untested on other fields and filters.
_RESID_DEDUP_FLUX_MIN = 0.25
_RESID_DEDUP_APER_PX = 3.0
#: The other member is measured only where it lies at least this many
#: pixels inside the frame (array edge).
_RESID_DEDUP_INSIDE_PX = 20
#: A row every one of whose fits lies at most ``_RESID_DEDUP_EDGE_PX``
#: pixels from the science area, i.e. at most ``_RESID_DEDUP_EDGE_PX +
#: _RESID_DEDUP_REFPIX`` = 14 px from the array edge (x or y <= 14, or
#: >= n - 15, for an n-pixel axis), is demoted when its duplicate set
#: picks a survivor.
_RESID_DEDUP_EDGE_PX = 10
_RESID_DEDUP_REFPIX = 4

#: env var -> module default, read by :func:`_resid_dedup_thresholds`.
_RESID_DEDUP_ENVS = {'SATSTAR_INFIELD_RESID_RATIO_MIN': _RESID_DEDUP_RATIO_MIN,
                     'SATSTAR_INFIELD_RESID_FLUX_MIN': _RESID_DEDUP_FLUX_MIN}


def _resid_dedup_thresholds():
    """``(ratio_min, flux_min)`` of the ``'cofit_residual'`` residual test.

    ``SATSTAR_INFIELD_RESID_RATIO_MIN`` / ``SATSTAR_INFIELD_RESID_FLUX_MIN``
    override ``_RESID_DEDUP_RATIO_MIN`` / ``_RESID_DEDUP_FLUX_MIN``; empty
    means the default.  A value that is not a finite number raises
    ``ValueError`` naming the variable.
    """
    out = []
    for env, default in _RESID_DEDUP_ENVS.items():
        raw = os.environ.get(env, '').strip()
        if not raw:
            out.append(float(default))
            continue
        try:
            val = float(raw)
        except ValueError:
            raise ValueError(f"{env}={raw!r}; expected a number") from None
        if not np.isfinite(val):
            raise ValueError(f"{env}={raw!r}; expected a finite number")
        out.append(val)
    return tuple(out)


def _satstar_residual_left(resid, data, x, y, flux):
    """How much of a source is left in a satstar residual at ``(x, y)``.

    Returns ``(peak_frac, flux_frac)``.  ``bg`` is the 20th percentile of
    ``resid`` in the 31x31 box at ``(int(x), int(y))``.

    * ``peak_frac = (r - bg) / (d - bg)``, with ``r`` and ``d`` the maxima of
      ``resid`` and ``data`` in the 3x3 box at the rounded pixel; NaN when
      the data peak is not finite or not above ``bg``.
    * ``flux_frac`` = sum of ``resid - bg`` over the pixels (of that 31x31
      box) whose centres lie within ``_RESID_DEDUP_APER_PX`` of ``(x, y)``,
      divided by ``flux``; NaN when ``flux`` is not a positive number.

    The caller keeps ``(x, y)`` at least 15 px inside both arrays.
    """
    xi, yi = int(x), int(y)
    cut = np.asarray(resid[yi - 15:yi + 16, xi - 15:xi + 16], dtype=float)
    if not np.isfinite(cut).any():
        return np.nan, np.nan
    bg = np.nanpercentile(cut, 20)
    yy, xx = np.mgrid[yi - 15:yi + 16, xi - 15:xi + 16]
    aper = np.hypot(xx - x, yy - y) <= _RESID_DEDUP_APER_PX
    flux = float(flux)
    flux_frac = (float(np.nansum((cut - bg)[aper])) / flux
                 if np.isfinite(flux) and flux > 0 else np.nan)
    xr, yr = int(round(x)), int(round(y))
    box = (slice(yr - 1, yr + 2), slice(xr - 1, xr + 2))
    r = np.asarray(resid[box], dtype=float)
    d = np.asarray(data[box], dtype=float)
    if not (np.isfinite(d).any() and np.isfinite(r).any()):
        return np.nan, flux_frac
    dp, rp = float(np.nanmax(d)), float(np.nanmax(r))
    if dp <= bg:
        return np.nan, flux_frac
    return (rp - bg) / (dp - bg), flux_frac


def _satstar_residual_distinct_pairs(sc, support, flux, runs, *,
                                     match_arcsec=0.1, ratio_min=None,
                                     flux_min=None,
                                     inside_px=_RESID_DEDUP_INSIDE_PX,
                                     log_rows=None):
    """Residual test of ``SATSTAR_INFIELD_DEDUP='cofit_residual'``.

    Returns ``distinct(i1, i2, sep_arcsec)`` for the ``distinct_pairs``
    hook of :func:`_never_cofit_duplicates`, plus a ``stats`` dict it fills.

    The satstar finder fits ONE star per saturated DQ component, so two real
    stars that share a component in every frame are never fit side by side
    and the co-fit rule collapses them (gc-treasury 10678 F480M m7: about
    21 of the 32 rows collapsed in o078 + o043 are such stars, at
    0.2-1.0").  For
    a never-co-fit pair the member ranked lower by (support, flux) -- the one
    'cofit' would drop -- is tested in every ACCEPTED run of ``runs``
    (:func:`_satstar_cofit_runs`) that fit the better member within
    ``min(match_arcsec, sep/2)`` and has no fit (accepted or rejected) of
    the lower one: there, the frame's ``*_satstar_residual.fits`` still holds
    the lower member's light unless the better member's model explains it.
    The lower member's sky position is projected through the frame's WCS;
    where it lies at least ``inside_px`` inside the frame,
    :func:`_satstar_residual_left` (residual against the frame's SCI, and
    against the lower member's ``flux``) is measured.  The pair is distinct
    when at least one run gives BOTH a peak fraction ``>= ratio_min`` and an
    aperture flux fraction ``>= flux_min`` (defaults from
    :func:`_resid_dedup_thresholds`); a peak passed in one run and a flux in
    another does not count.  Any other pair keeps the 'cofit' answer (a
    link).  A run whose residual, frame or WCS is missing or unreadable
    (including a truncated file, or a residual whose shape is not the 2-D
    shape of the frame's SCI) is skipped and logged; a pair left with no
    measurement because of that is counted as a fall-back to 'cofit'.

    Why both: at separations of many PSF widths (gc-treasury F212N, 0.2-1.0"
    = 3-14 FWHM) the better member's model is negligible at the lower one,
    so the peak fraction is ~1 wherever the lower row sits, star or not.
    On o078 + o043 m7 the peak test alone kept 103 of 154 collapsed F212N
    rows, 62 of them with < 0.1 of their fitted flux in the residual (rows
    whose every fit is at a detector edge), and 2 such F480M rows next to
    much brighter stars.  Among the rows the peak test keeps there, the
    flux fraction is >= 0.29 for those kept by both tests and <= 0.067 for
    the rest (none in between).

    Only the lower member is tested: a first-ring fit 0.28" from a bright
    star with 17% of its flux (o043) leaves ~0.1 of its light where the
    star alone was fit, while the star's light in the frame that fit only
    the ring is under-subtracted, so testing the star would keep the ring.

    ``log_rows`` (optional sequence of strings, one per row of ``sc``)
    labels rows in the per-pair log line; RA/Dec otherwise.
    """
    if ratio_min is None or flux_min is None:
        _r, _f = _resid_dedup_thresholds()
        ratio_min = _r if ratio_min is None else ratio_min
        flux_min = _f if flux_min is None else flux_min
    ratio_min, flux_min = float(ratio_min), float(flux_min)
    raw_flux = np.asarray(flux, dtype=float)
    sup = np.nan_to_num(np.asarray(support, dtype=float), nan=-np.inf)
    fl = np.nan_to_num(raw_flux, nan=-np.inf)
    rank = np.empty(len(sc), int)
    rank[np.lexsort((-fl, -sup))] = np.arange(len(sc))
    stats = {'tested': 0, 'distinct': 0, 'explained': 0, 'untestable': 0,
             'fallback': 0, 'missing_files': [], 'ratio_min': ratio_min,
             'flux_min': flux_min}

    def _label(i):
        if log_rows is not None:
            return str(log_rows[i])
        return f"({sc[i].ra.deg:.6f}, {sc[i].dec.deg:+.6f})"

    def distinct(i1, i2, sep):
        i1 = np.asarray(i1, int)
        i2 = np.asarray(i2, int)
        sep = np.asarray(sep, float)
        hi = np.where(rank[i1] <= rank[i2], i1, i2)
        lo = np.where(rank[i1] <= rank[i2], i2, i1)
        r_pair = np.minimum(float(match_arcsec), 0.5 * sep)
        rows = np.unique(np.concatenate([hi, lo]))
        sc_rows = sc[rows]
        slot = np.full(len(sc), -1)
        slot[rows] = np.arange(len(rows))
        # per run: which pairs it tests (fits hi, no fit of lo)
        todo = {}                    # run index -> pair indices
        for k, run in enumerate(runs):
            acc = run.get('accepted')
            if acc is None or len(acc) == 0:
                continue
            _, d_acc, _ = sc_rows.match_to_catalog_sky(acc)
            _, d_all, _ = sc_rows.match_to_catalog_sky(run['positions'])
            d_acc, d_all = d_acc.arcsec, d_all.arcsec
            sel = np.where((d_acc[slot[hi]] < r_pair)
                           & (d_all[slot[lo]] >= r_pair))[0]
            if len(sel):
                todo[k] = sel
        measured = np.zeros(len(i1), bool)
        apart = np.zeros(len(i1), bool)
        # the passing run with the largest flux fraction, for the log line
        show_peak = np.full(len(i1), np.nan)
        show_flux = np.full(len(i1), np.nan)
        where = [''] * len(i1)
        n_skipped = np.zeros(len(i1), int)
        missing = set()
        for k, sel in todo.items():
            run = runs[k]
            stem = os.path.basename(str(run.get('stem')))
            wcs_k, shape = run.get('wcs'), run.get('shape')
            resid_path, frame = run.get('residual'), run.get('frame')
            if wcs_k is None or shape is None or frame is None:
                n_skipped[sel] += 1
                missing.add(f"{stem}: no frame / WCS")
                continue
            xs, ys = wcs_k.world_to_pixel(sc[lo[sel]])
            xs = np.atleast_1d(np.asarray(xs, float))
            ys = np.atleast_1d(np.asarray(ys, float))
            ny, nx = shape
            inside = (np.isfinite(xs) & np.isfinite(ys)
                      & (xs >= inside_px) & (ys >= inside_px)
                      & (xs < nx - inside_px) & (ys < ny - inside_px))
            if not inside.any():
                continue
            if resid_path is None or not os.path.exists(resid_path):
                n_skipped[sel[inside]] += 1
                missing.add(f"{os.path.basename(str(resid_path))}: not on disk")
                continue
            with contextlib.ExitStack() as files:
                # Reading only: a missing / garbled / truncated file, or one
                # of the wrong shape, skips the run.  A file truncated inside
                # its data raises TypeError ("buffer is too small for
                # requested array") under memmap; a 1-D residual would
                # IndexError in the cutout, hence the shape check.
                try:
                    rh = files.enter_context(fits.open(resid_path,
                                                       memmap=True))
                    fh = files.enter_context(fits.open(frame, memmap=True))
                    resid, data = rh[0].data, fh['SCI'].data
                    if resid is None or data is None:
                        raise ValueError('no image data')
                    if data.ndim != 2 or resid.shape != data.shape:
                        raise ValueError(
                            f"residual shape {resid.shape} is not the frame "
                            f"SCI shape {data.shape} (2-D)")
                except (OSError, KeyError, ValueError, TypeError) as ex:
                    n_skipped[sel[inside]] += 1
                    missing.add(f"{os.path.basename(str(resid_path))}: "
                                f"{type(ex).__name__}: {ex}")
                    continue
                for j in np.where(inside)[0]:
                    p = sel[j]
                    pk, ff = _satstar_residual_left(
                        resid, data, xs[j], ys[j], raw_flux[lo[p]])
                    if np.isfinite(pk) or np.isfinite(ff):
                        measured[p] = True
                    # both tests in the SAME run; a non-finite value (an
                    # inf pixel in the residual) proves nothing
                    if not (np.isfinite(pk) and np.isfinite(ff)
                            and pk >= ratio_min and ff >= flux_min):
                        continue
                    apart[p] = True
                    if not ff <= show_flux[p]:
                        show_peak[p], show_flux[p], where[p] = pk, ff, stem
        stats['tested'] += len(i1)
        stats['distinct'] += int(apart.sum())
        stats['explained'] += int((measured & ~apart).sum())
        stats['fallback'] += int((~measured & (n_skipped > 0)).sum())
        stats['untestable'] += int((~measured & (n_skipped == 0)).sum())
        stats['missing_files'].extend(sorted(missing))
        for m in sorted(missing):
            print(f"  satstar in-field dedup [cofit_residual]: residual test "
                  f"skipped a run ({m}); its pairs fall back to 'cofit' "
                  f"unless another run measures them", flush=True)
        for p in np.where(apart)[0]:
            print(f"  satstar in-field dedup [cofit_residual]: kept as two "
                  f"stars: {_label(lo[p])} (support {sup[lo[p]]:g}, flux "
                  f"{fl[lo[p]]:.4g}) and {_label(hi[p])} (support "
                  f"{sup[hi[p]]:g}, flux {fl[hi[p]]:.4g}), {sep[p]:.3f}\" "
                  f"apart: frames that fit only the second leave "
                  f"{show_peak[p]:.2f} of the first's peak and "
                  f"{show_flux[p]:.2f} of its flux (in {where[p]})",
                  flush=True)
        return apart

    return distinct, stats


def _satstar_edge_only_rows(sc, runs, *, match_arcsec=0.1,
                            edge_px=_RESID_DEDUP_EDGE_PX,
                            refpix=_RESID_DEDUP_REFPIX):
    """Rows whose every satstar fit lies at a detector edge.

    For each row of ``sc``, the nearest fit (accepted or rejected) of every
    run in ``runs`` (:func:`_satstar_cofit_runs`) within ``match_arcsec`` is
    taken, at its frame pixel ``xcentroid``/``ycentroid``.  A fit's edge
    distance is ``min(x, y, nx - 1 - x, ny - 1 - y) - refpix``: its distance
    from the science area, which starts ``refpix`` reference pixels in from
    the array edge.  A row is edge-only when it has at least one such fit
    and every one has edge distance ``<= edge_px``.  With the defaults
    (10 + 4) that is every fit at most 14 px from the array edge: x or y
    ``<= 14``, or ``>= n - 15`` on an n-pixel axis (385 of 400; 2033 of a
    2048-px NIRCam array).  Runs without a frame shape, and fits without a
    pixel position, are not counted.  o078 F480M m7: a star fit at 0-5 px from
    the nrcb edge in two frames outranked its interior fits (two frames,
    49-50 px in) on flux, and the interior row was the one dropped.
    """
    n = len(sc)
    dmax = np.full(n, -np.inf)
    nfit = np.zeros(n, int)
    for run in runs:
        pos, xy, shape = run.get('positions'), run.get('xy'), run.get('shape')
        if pos is None or len(pos) == 0 or xy is None or shape is None:
            continue
        idx, d2d, _ = sc.match_to_catalog_sky(pos)
        hit = d2d.arcsec < match_arcsec
        if not hit.any():
            continue
        ny, nx = shape
        x, y = xy[idx[hit], 0], xy[idx[hit], 1]
        edge = np.minimum.reduce([x, y, nx - 1 - x, ny - 1 - y]) - refpix
        good = np.isfinite(edge)
        rows = np.where(hit)[0][good]
        nfit[rows] += 1
        dmax[rows] = np.maximum(dmax[rows], edge[good])
    return (nfit > 0) & (dmax <= edge_px)


def _clean_offfov_dups_and_offfield(merged, filt, data_i2d_path, basepath, *,
                                    dedup_arcsec=1.0, fov_pad_psf=5.0,
                                    dedup_offfov_only=True,
                                    cofit_positions=None,
                                    cofit_match_arcsec=0.1,
                                    cofit_runs=None):
    """Post-merge cleanup of off-FOV satstar artifacts (per-filter merged catalog).

    A) Collapse ``replaced_saturated`` rows clustering within ``dedup_arcsec`` to a
       SINGLE representative (the median-flux member).  An off-FOV bright star is
       fit PER FRAME and the (degenerate) positions scatter wider than the 0.15"
       satstar dedup, leaving many rows at one physical location -- the catalog
       must have exactly ONE entry per off-FOV star (sickle F480M m7 had 12).
       With ``dedup_offfov_only`` (the default) and a readable FOV, only
       OFF-FOV rows are collapsed this way.  In-field rows are left alone, or,
       when ``cofit_positions`` is given, collapsed only where no per-exposure
       satstar run ever fit two of them side by side
       (:func:`_never_cofit_duplicates`).  A ``cofit_positions`` that holds
       no positions (no per-exposure satstar file was found) keeps every
       in-field row and prints a WARNING, because an empty list would make
       every close pair count as never co-fit.  ``dedup_offfov_only=False``
       restores the 1.0" friends-of-friends over every row, which drops
       distinct in-field stars (#12 of missed_satstars_20260925: 0.71" from
       #11, the two fit separately in 5 of 6 frames).  ``cofit_runs``
       (:func:`_satstar_cofit_runs`, the runs behind ``cofit_positions``;
       ``SATSTAR_INFIELD_DEDUP='cofit_residual'``) adds the residual test
       (:func:`_satstar_residual_distinct_pairs`): a never-co-fit pair whose
       lower-ranked member's light is left in the satstar residual of a
       frame that fit only the other is kept as two stars, and a member
       whose every fit is within 10 px of the science area, i.e. 14 px of
       the array edge (:func:`_satstar_edge_only_rows`), is not chosen as a
       set's survivor while another member is not.  With
       ``SATSTAR_DAO_RESTORE_FRAC_MIN`` above 0 (:mod:`satstar_dao_restore`),
       an in-field row this step would drop whose merge-time daophot row (the
       ``satstar_dao_*`` columns) lies within the satstar's flux ratio and
       separation window is kept as that daophot row instead.
    B) Drop NON-satstar rows projecting > ``fov_pad_psf`` PSF widths OUTSIDE this
       filter's data FOV.  These are m7 cross-band-seed artifacts: the shared
       seed unions positions from ALL filters, so positions covered only by other
       (e.g. SW) filters fall outside this LW filter's FOV, get fit at off-field
       locations, and are inserted as garbage (qfit up to 1e4, up to 56" out).
       replaced_saturated rows are KEPT (a real off-FOV star legitimately sits
       off-field -- but as ONE row after A).

    Returns (cleaned_table, n_dedup_removed, n_offfield_removed).
    """
    if merged is None or len(merged) == 0:
        return merged, 0, 0
    from astropy.coordinates import SkyCoord, search_around_sky
    sc = (SkyCoord(merged['skycoord']) if 'skycoord' in merged.colnames
          else SkyCoord(merged['ra'], merged['dec'], unit='deg'))
    fcol = ('flux' if 'flux' in merged.colnames
            else ('flux_fit' if 'flux_fit' in merged.colnames else None))
    rs = (np.asarray(merged['replaced_saturated'], dtype=bool)
          if 'replaced_saturated' in merged.colnames else np.zeros(len(merged), bool))
    drop = np.zeros(len(merged), bool)

    # ---- compute off-FOV (outside bbox + pad) mask up front ----
    # Used to gate mechanism A (in-field saturated stars must NOT be collapsed)
    # and for mechanism B below.  Computed once here so A can reference it.
    outside = np.zeros(len(merged), bool)
    have_fov = False
    if data_i2d_path and os.path.exists(data_i2d_path):
        try:
            with fits.open(data_i2d_path) as dh:
                _s = dh['SCI'] if 'SCI' in [x.name for x in dh] else dh[0]
                ww = wcs.WCS(_s.header); ny, nx = _s.data.shape
            px = float(ww.proj_plane_pixel_scales()[0].to('arcsec').value)
            fw = 0.16
            try:
                _ftname = ('fwhm_table_niriss.ecsv'
                           if _L._instrument_override() == 'NIRISS'
                           else 'fwhm_table.ecsv')
                _ft = Table.read(f'{basepath}/reduction/{_ftname}')
                _row = _ft[_ft['Filter'] == filt.upper()]
                if len(_row):
                    fw = float(_row['PSF FWHM (arcsec)'][0])
            except Exception:
                pass
            pad = fov_pad_psf * fw / px
            x, y = ww.world_to_pixel(sc)
            outside = ((x < -pad) | (x > nx - 1 + pad)
                       | (y < -pad) | (y > ny - 1 + pad))
            have_fov = True
        except Exception as ex:
            print(f"  off-field FOV mask skipped ({ex})", flush=True)

    # ---- A: dedup replaced_saturated clusters to one representative ----
    # The 1.0" collapse is for an OFF-FOV bright star fit per-frame, whose
    # (degenerate) positions scatter wider than the 0.15" satstar dedup.  But an
    # IN-FIELD dense saturated region (W51 IRS2: 11-23 satstars within 1.0" of a
    # single star) holds DISTINCT real stars -- collapsing them at 1.0" deletes
    # the very stars we want (2026-06-28: 7+ hand-flagged F480M stars were lost
    # this way).  When ``dedup_offfov_only`` and we have an FOV, restrict the
    # collapse to off-FOV rows; in-field replaced_saturated rows (already deduped
    # at 0.15" in satstar consolidation) are left untouched.
    n_infield = 0
    dao_rows = np.zeros(0, dtype=int)
    _dao_cfg = _dao_restore.settings()
    if rs.any() and fcol is not None:
        elig = rs.copy()
        if dedup_offfov_only and have_fov:
            elig &= outside
            n_runs = (0 if cofit_positions is None else
                      sum(1 for p in cofit_positions
                          if p is not None and len(p) > 0))
            if cofit_positions is not None and n_runs == 0:
                # No per-exposure run -> every close pair would read as
                # "never co-fit" and collapse like the legacy FoF.  Keep the
                # in-field rows instead ('none').
                print("  WARNING: satstar in-field dedup: no per-exposure "
                      "satstar positions were found, so co-fits cannot be "
                      "checked; keeping all "
                      f"{int((rs & ~outside).sum())} in-field "
                      "replaced_saturated row(s) (the 'cofit' in-field mode "
                      "falls back to 'none')", flush=True)
            elif cofit_positions is not None:
                inf_idx = np.where(rs & ~outside)[0]
                _sup = (np.asarray(merged['satstar_nframes'], dtype=float)[inf_idx]
                        if 'satstar_nframes' in merged.colnames
                        else np.ones(len(inf_idx)))
                _inf_flux = np.asarray(merged[fcol], dtype=float)[inf_idx]
                _distinct = _demote = _rstats = None
                if cofit_runs is not None:
                    _distinct, _rstats = _satstar_residual_distinct_pairs(
                        sc[inf_idx], _sup, _inf_flux, cofit_runs,
                        match_arcsec=cofit_match_arcsec)
                    _demote = _satstar_edge_only_rows(
                        sc[inf_idx], cofit_runs, match_arcsec=cofit_match_arcsec)
                _inf_drop = _never_cofit_duplicates(
                    sc[inf_idx], _sup, _inf_flux,
                    cofit_positions, dedup_arcsec=dedup_arcsec,
                    match_arcsec=cofit_match_arcsec,
                    distinct_pairs=_distinct, demote=_demote)
                if _dao_cfg is not None and _inf_drop.any():
                    dao_rows = _dao_restore.select(
                        merged, inf_idx, _inf_drop, fcol, _dao_cfg)
                    _inf_drop[np.isin(inf_idx, dao_rows)] = False
                drop[inf_idx[_inf_drop]] = True
                n_infield = int(_inf_drop.sum())
                if _rstats is not None:
                    print(f"  satstar in-field dedup [cofit_residual]: "
                          f"{_rstats['tested']} never-co-fit pair(s) tested: "
                          f"{_rstats['distinct']} kept as two stars (a frame "
                          f"that fits only the other leaves >= "
                          f"{_rstats['ratio_min']:g} of the lower member's "
                          f"peak and >= {_rstats['flux_min']:g} of its flux), "
                          f"{_rstats['explained']} collapsed on the "
                          f"measurement, {_rstats['untestable']} untestable, "
                          f"{_rstats['fallback']} fell back to 'cofit' (missing "
                          f"or unreadable residual/frame: "
                          f"{len(_rstats['missing_files'])} run(s)); "
                          f"{int(_demote.sum())} of {len(inf_idx)} in-field "
                          f"row(s) are edge-only (ranked last when a set "
                          f"picks its survivor)", flush=True)
                print(f"  satstar in-field dedup: {n_infield} of {len(inf_idx)} "
                      f"in-field replaced_saturated row(s) collapsed (never "
                      f"co-fit in any of {n_runs} per-exposure "
                      f"satstar runs within {dedup_arcsec}\")", flush=True)
        elif dedup_offfov_only:
            print("  off-FOV cleanup: no readable data i2d, so in-field and "
                  "off-FOV satstar rows cannot be told apart; collapsing ALL "
                  f"replaced_saturated rows within {dedup_arcsec}\"", flush=True)
        sat_idx = np.where(elig)[0]
        ssc = sc[sat_idx]
        i1, i2, _, _ = search_around_sky(ssc, ssc, dedup_arcsec * u.arcsec)
        parent = list(range(len(sat_idx)))
        def _find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]; a = parent[a]
            return a
        for a, b in zip(i1, i2):
            parent[_find(int(a))] = _find(int(b))
        groups = {}
        for i in range(len(sat_idx)):
            groups.setdefault(_find(i), []).append(i)
        flux = np.asarray(merged[fcol], dtype=float)
        for g in groups.values():
            if len(g) <= 1:
                continue
            gf = flux[sat_idx[g]]
            keep = g[int(np.argmin(np.abs(gf - np.nanmedian(gf))))]
            for j in g:
                if j != keep:
                    drop[sat_idx[j]] = True
    n_dedup = int(drop.sum())

    # ---- B: drop non-satstar rows far outside the FOV ----
    n_off = 0
    if have_fov:
        offfield = outside & (~rs) & (~drop)
        drop |= offfield
        n_off = int(offfield.sum())
    out = merged[~drop]
    if _dao_cfg is not None and fcol is not None:
        _dao_restore.restore(out, (np.cumsum(~drop) - 1)[dao_rows], fcol,
                             _dao_restore.flux_columns(out)[1])
    return out, n_dedup, n_off


#: Values of ``SATSTAR_INFIELD_DEDUP`` and its per-instrument variants; see
#: :func:`_infield_dedup_settings`.
_INFIELD_DEDUP_MODES = ('cofit', 'cofit_residual', 'none', 'legacy')

#: instrument -> (env var, default mode) for :func:`_infield_dedup_settings`.
_INFIELD_DEDUP_ENVS = {'nircam': ('SATSTAR_INFIELD_DEDUP', 'cofit'),
                       'miri': ('SATSTAR_INFIELD_DEDUP_MIRI', 'legacy'),
                       'niriss': ('SATSTAR_INFIELD_DEDUP_NIRISS', 'legacy')}


def _infield_dedup_mode(env_name, default):
    """Parse one ``SATSTAR_INFIELD_DEDUP*`` variable: empty -> ``default``,
    case- and whitespace-insensitive, anything outside
    ``_INFIELD_DEDUP_MODES`` raises ``ValueError``."""
    mode = os.environ.get(env_name, '').strip().lower() or default
    if mode not in _INFIELD_DEDUP_MODES:
        raise ValueError(f"{env_name}={mode!r}; expected one of "
                         f"{', '.join(repr(m) for m in _INFIELD_DEDUP_MODES)}")
    return mode


def _validate_infield_dedup_env():
    """Parse every ``SATSTAR_INFIELD_DEDUP*`` variable, before any work.

    :func:`_infield_dedup_settings` is first called at the post-merge cleanup,
    after a phase's per-frame fits have run; ``run_manual_pipeline`` calls
    this at entry so a bad value stops the run there instead.  All three
    variables are checked, whichever instrument the run turns out to be,
    because the instrument is only known per merge.  Returns
    ``{env_name: mode}``.
    """
    return {env: _infield_dedup_mode(env, default)
            for env, default in _INFIELD_DEDUP_ENVS.values()}


def _instrument_from_headers(paths):
    """Lowercase ``INSTRUME`` of the first primary header among ``paths``
    that is readable and carries one, else None.

    Used by :func:`_infield_dedup_settings`: the data i2d and the frames are
    JWST products whose primary header names the instrument, which is the one
    signal that tells NIRISS from NIRCam without ``GC_INSTRUMENT_OVERRIDE``
    (their module tokens and filter names can coincide).
    """
    for path in paths:
        if not path or not os.path.exists(path):
            continue
        try:
            val = fits.getheader(path, 0).get('INSTRUME')
        except (OSError, ValueError) as ex:
            print(f"  instrument header unreadable in {os.path.basename(path)}: "
                  f"{type(ex).__name__}: {ex}", flush=True)
            continue
        if val:
            return str(val).strip().lower()
    return None


def _infield_dedup_settings(target, module, filt, header_instrument=None):
    """How the post-merge off-FOV cleanup treats IN-FIELD satstar rows.

    Returns ``(mode, env_name, dedup_offfov_only, use_cofit)`` for
    :func:`_clean_offfov_dups_and_offfield`.  The modes:

    * ``'cofit'``  -- collapse only in-field rows that no per-exposure satstar
      run ever fit side by side (:func:`_never_cofit_duplicates`), keeping the
      best-supported member.
    * ``'cofit_residual'`` -- ``'cofit'``, except that a never-co-fit pair
      whose lower-ranked member's light is left in the satstar residual of
      a frame that fit only the other is kept as two stars
      (:func:`_satstar_residual_distinct_pairs`, thresholds
      :func:`_resid_dedup_thresholds`), and a member whose every fit is
      within 10 px of the science area (14 px of the array edge) is not a
      set's survivor while another member is
      (:func:`_satstar_edge_only_rows`).  Opt-in: the thresholds were tuned
      on gc-treasury 10678 m7 o078 + o043 F480M/F212N only.
    * ``'none'``   -- keep every in-field row.
    * ``'legacy'`` -- the 1.0" friends-of-friends over every
      ``replaced_saturated`` row, which deletes distinct in-field stars.

    NIRCam reads ``SATSTAR_INFIELD_DEDUP`` (default ``'cofit'``).  MIRI and
    NIRISS read ``SATSTAR_INFIELD_DEDUP_MIRI`` / ``SATSTAR_INFIELD_DEDUP_NIRISS``
    (default ``'legacy'``, the behaviour before these switches): the co-fit
    rule was validated on NIRCam F480M/F212N only, and on gc-treasury F770W
    o132 m6 it restores 5 rows the legacy collapse removes, unchecked.  An
    empty value means the default; any other value outside
    ``_INFIELD_DEDUP_MODES`` raises.

    The instrument is ``header_instrument`` (the data's own ``INSTRUME``,
    :func:`_instrument_from_headers`) when that names MIRI or NIRISS, and
    otherwise :func:`_instrument_for_merge` (module token, then
    ``GC_INSTRUMENT_OVERRIDE``, then the MIRI filter set).  The NIRCam path,
    and with it the ``'cofit'`` default, is taken only when every available
    signal says NIRCam.  A NIRISS run with a NIRCam-shaped module token
    (``nrcb``, ``merged``) and no override is caught by its header; it still
    reads as NIRCam only when no header could be read.

    The extended-emission targets (``_EXTENDED_EMISSION_TARGETS``) always get
    ``dedup_offfov_only=True`` with no co-fit positions, whatever the mode:
    the path they ran before these switches existed.
    """
    instrument = _instrument_for_merge(module, filt)
    header = (str(header_instrument).strip().lower()
              if header_instrument else None)
    if header in ('miri', 'niriss'):
        instrument = header
    env_name, default = _INFIELD_DEDUP_ENVS.get(
        instrument, (f'SATSTAR_INFIELD_DEDUP_{instrument.upper()}', 'legacy'))
    mode = _infield_dedup_mode(env_name, default)
    if str(target).lower() in _EXTENDED_EMISSION_TARGETS:
        return mode, env_name, True, False
    return mode, env_name, mode != 'legacy', mode in ('cofit', 'cofit_residual')


def _gc_perframe_images(this_i2d, prev_i2d, marker_dir, filt, phase):
    """Remove the per-frame images a completed phase barrier retires.

    Called only once this phase's ``*_mergedcat_residual_i2d.fits``
    (``this_i2d``) exists and its smoothed bg is built -- the state
    ``_reconstruct_smoothed_bg_path`` calls "the only cross-phase state".  Two
    classes become unreachable at that moment:

    * THIS phase's per-frame ``*_mergedcat_{residual,model}.fits``: they were
      rendered so the resample could write the i2d that now exists, and no
      other reader takes them.
    * The PREVIOUS phase's per-frame ``*_{residual,model}.fits``: their only
      consumer was that phase's own mergedcat build (``prev_i2d``, the
      detection image this phase was seeded from), one barrier ago.

    Both lists come from the ledger each build writes beside its i2d
    (``retention.write_perframe_ledger``): the exact files that build read and
    wrote, nothing matched by pattern.  A mosaic with no ledger (written before
    ledgers existed) offers nothing.

    Retiring a raw pair also removes that phase's completion markers for the
    same frames, every merge label and detector spelling, BEFORE the files go.
    A ``--skip-if-done`` restart of that phase then refits those frames
    instead of resuming from a marker whose product is gone and crashing in
    ``build_mergedcat_residuals`` on the missing pair.

    This phase's own raw pair is deliberately kept: a retry of this phase's
    mosaic still needs it, and ``build_mergedcat_residuals`` hard-crashes on a
    missing frame rather than punching a hole in the mosaic.  The final phase's
    raw pair is therefore never removed by this function at all -- there is no
    later barrier to retire it.

    Failure here is reported and swallowed: a cleanup that cannot run is not a
    reason to fail a phase that succeeded.
    """
    from jwst_gc_pipeline import retention

    freed = 0
    removed = 0

    def _unlink(path):
        nonlocal freed, removed
        try:
            size = os.path.getsize(path)
            os.unlink(path)
        except FileNotFoundError:
            # another label's barrier in this run already retired it
            return
        except OSError as ex:
            print(f"manual [{phase}]: could not remove "
                  f"{os.path.basename(path)} ({ex})", flush=True)
            return
        freed += size
        removed += 1

    if (prev_i2d and os.path.abspath(prev_i2d) != os.path.abspath(this_i2d)
            and not retention.same_run_mosaics(this_i2d, prev_i2d)):
        # The seed mosaic belongs to another run (a different module or PSF /
        # variant token): its raw pairs are that run's to retire, not ours.
        print(f"manual [{phase}]: retention keeps the raw pairs behind "
              f"{os.path.basename(prev_i2d)}: not an earlier phase of "
              f"{os.path.basename(this_i2d)}", flush=True)
        prev_i2d = None
    try:
        this_ledger = retention.read_perframe_ledger(this_i2d)
        prev_ledger = (retention.read_perframe_ledger(prev_i2d)
                       if prev_i2d and os.path.abspath(prev_i2d)
                       != os.path.abspath(this_i2d) else None)
    except (OSError, ValueError) as ex:
        print(f"manual [{phase}]: retention skipped for {filt}: unreadable "
              f"per-frame ledger ({ex})", flush=True)
        return
    for path in retention.spent_mergedcat_frames(this_ledger):
        _unlink(path)
    if prev_ledger is not None and not prev_ledger.get('raw_retired'):
        prev_phase = prev_ledger.get('phase')
        if prev_phase and marker_dir:
            for fn in retention.ledger_frames(prev_ledger):
                for det in _perframe_detector_tokens(fn):
                    for merge in (None,) + PERFRAME_MERGE_LABELS:
                        marker = perframe_marker_path(marker_dir, fn, det, filt,
                                                      prev_phase, 'ok',
                                                      merge=merge)
                        try:
                            os.unlink(marker)
                        except FileNotFoundError:
                            pass
        for path in retention.superseded_perframe_products(prev_ledger):
            _unlink(path)
        try:
            retention.mark_perframe_raw_retired(prev_i2d, prev_ledger)
        except OSError as ex:
            print(f"manual [{phase}]: could not mark "
                  f"{os.path.basename(prev_i2d)} ledger retired ({ex})",
                  flush=True)
    if removed:
        print(f"manual [{phase}]: retention removed {removed} superseded "
              f"per-frame images ({freed / 1e9:.1f} GB) for {filt}", flush=True)


def _write_mergedcat_ledger(mc_i2d, perframe_record, phase, kind='basic'):
    """Write ``mc_i2d``'s ledger from the ``kind`` entries of the record
    ``build_mergedcat_residuals(perframe_record=...)`` filled; the other
    kinds belong to their own mosaics."""
    from jwst_gc_pipeline import retention
    return retention.write_perframe_ledger(
        mc_i2d, [r for r in perframe_record if r['kind'] == kind], phase=phase)


def _gc_perframe_after_barrier(options, this_i2d, prev_i2d, marker_dir, filt,
                               phase):
    """Barrier hook: run :func:`_gc_perframe_images` unless
    ``--no-manual-gc-superseded-perframe`` turned it off."""
    if not bool(mopt(options, 'manual_gc_superseded_perframe')):
        return
    _gc_perframe_images(this_i2d, prev_i2d, marker_dir, filt, phase)


# Phases that subtract the previous phase's smoothed-bg map.  m3 and m4 fit the
# raw frames (resbg_path is None in the phase-seed switch) and read none.
_PHASES_READING_PREV_SMOOTHED_BG = ('m5', 'm6', 'm7')


def _start_phase_prev_smoothed_bg(start_phase, prev, bg_path, filt, module):
    """The previous phase's smoothed-bg path for a ``--manual-start-phase`` run.

    Returns ``bg_path`` when it exists.  When it is absent, a phase that
    subtracts it (``_PHASES_READING_PREV_SMOOTHED_BG``) raises
    ``FileNotFoundError``: running m5-m7 without its background would change
    the photometry silently.  m3 and m4 read no map, so for them an absent
    file (removed by retention two phases later) is reported and ``None``
    returned.
    """
    if os.path.exists(bg_path):
        return bg_path
    if start_phase in _PHASES_READING_PREV_SMOOTHED_BG:
        raise FileNotFoundError(
            f"--manual-start-phase={start_phase}: required {prev} "
            f"smoothed-bg for {filt}/{module} is missing (expected "
            f"{bg_path}).  Run the earlier per-filter phases first.")
    print(f"manual [{start_phase}]: {prev} smoothed-bg for {filt}/{module} "
          f"is absent ({bg_path}); not needed, this phase fits raw frames",
          flush=True)
    return None


def _prune_smoothed_bg_after_barrier(cut_bp, proposal_id, field, module, filt,
                                     phase, options, pupil):
    """Barrier hook: prune the map two phases back unless
    ``manual_keep_intermediate_smoothed_bg`` is set."""
    if bool(mopt(options, 'manual_keep_intermediate_smoothed_bg')):
        return
    _gc_superseded_smoothed_bg(cut_bp, proposal_id, field, module, filt,
                               phase, options, pupil)


# Phase order of the smoothed-bg chain.  The per-phase finalize jobs run with
# --manual-start-phase=X --manual-stop-after-phase=X, so the runtime ``phases``
# list is a single entry there; "two phases back" has to come from this order.
_SMOOTHED_BG_PHASE_ORDER = ('m12', 'm3', 'm4', 'm5', 'm6', 'm7')


def _gc_superseded_smoothed_bg(cut_bp, proposal_id, field, module, filt,
                               phase, options, pupil):
    """Remove the smoothed-bg mosaic two phases before ``phase``.

    Called once this phase's own smoothed bg is on disk.  Each phase reads only
    its predecessor's map (m5 subtracts m4's, m6 m5's, m7 m6's, and m8 reads
    m7's), so at this barrier the map two phases back in
    ``_SMOOTHED_BG_PHASE_ORDER`` has no reader left: the next phase reads this
    one, and a retry of this phase reads the one before it, which is kept.  A completed run therefore ends with the
    last two maps (m6 + m7, or m5 + m6 single-band).  The residual and model
    mosaics are never touched; they are the diagnostics.

    Failure is reported and swallowed, as in :func:`_gc_perframe_images`.
    """
    from jwst_gc_pipeline import retention

    if phase not in _SMOOTHED_BG_PHASE_ORDER:
        return
    idx = _SMOOTHED_BG_PHASE_ORDER.index(phase)
    if idx < 2:
        return
    old = _SMOOTHED_BG_PHASE_ORDER[idx - 2]
    label = 'm2' if old == 'm12' else old
    path = _reconstruct_smoothed_bg_path(cut_bp, proposal_id, field, module,
                                         filt, label, options, pupil)
    for doomed in retention.superseded_smoothed_bg(path, label=label):
        try:
            size = os.path.getsize(doomed)
            os.unlink(doomed)
        except OSError as ex:
            print(f"manual [{phase}]: could not remove {os.path.basename(doomed)}"
                  f" ({ex})", flush=True)
            continue
        print(f"manual [{phase}]: retention removed superseded {label} smoothed "
              f"bg for {filt}/{module} ({size / 1e9:.2f} GB)", flush=True)


def _reconstruct_smoothed_bg_path(cut_bp, proposal_id, field, module, filt,
                                  label, options, pupil):
    """Rebuild the on-disk smoothed-bg i2d path for a completed phase ``label``.

    Used by --manual-start-phase to recover the previous phase's background map
    (the only cross-phase state) when starting partway through.  Mirrors the
    name build_mergedcat_residuals + _build_source_masked_bg write:
    ``...-{filt}-{module}{desat}{bgsub}{epsf}{blur}{group}_{label}_daophot_basic_mergedcat_residual_smoothed_bg_i2d.fits``
    (m5/m6/m7 are resbgsub).  ``{epsf}`` is ``_epsf`` under ``--epsf`` plus
    ``_hybpsf`` when ``PSF_EPSF_CORE_DIR`` is set (``hybrid_psf_token``), the
    same expression ``build_mergedcat_residuals`` uses.  Without them, every
    per-phase job of an ePSF or hybrid-PSF run looked for a name nothing wrote:
    m3/m4 silently lost the previous phase's detection image from their seed,
    and m5 raised on the missing smoothed bg.
    """
    desat = '_unsatstar' if options.desaturated else ''
    bgsub = ('_bgsub' if options.bgsub else '') + (
        '_resbgsub' if label in ('m5', 'm6', 'm7') else '')
    epsf_ = ('_epsf' if getattr(options, 'epsf', False) else '') + hybrid_psf_token()
    blur_ = '_blur' if getattr(options, 'blur', False) else ''
    group_ = '_group' if options.group else ''
    inst = _L._inst_token(filt)
    return (f'{cut_bp}/{filt}/pipeline/{jw_prefix(proposal_id)}-o{field}_t001_{inst}_'
            f'{pupil}-{filt.lower()}-{module}{desat}{bgsub}{epsf_}{blur_}{group_}_{label}_'
            f'daophot_basic_mergedcat_residual_smoothed_bg_i2d.fits')


def _reconstruct_resid_i2d_path(cut_bp, proposal_id, field, module, filt,
                                label, options, pupil):
    """The mergedcat residual i2d (the next phase's detection image) sits next to
    the smoothed-bg i2d, differing only by the ``_smoothed_bg`` infix.  Derive it
    from ``_reconstruct_smoothed_bg_path`` so per-frame SLURM jobs can rebuild
    ``resid_i2d_for_next`` from disk (it is otherwise in-memory only)."""
    bg = _reconstruct_smoothed_bg_path(cut_bp, proposal_id, field, module, filt,
                                       label, options, pupil)
    return smoothed_bg_to_detection_i2d(bg)


def _satstar_reconciled_path(cut_bp, module, filt):
    """On-disk persistence for m12's cross-frame-reconciled out-of-FOV satstar
    fluxes (``satstar_overrides``) + drops (``satstar_drops``).  In a monolithic
    run these live only in memory and are forwarded to m3..m7; persisting them
    lets a per-frame m3..m7 fan-out worker (a fresh process) reconstruct them.

    TODO(#416): NOT obs-scoped.  Every observation under one basepath writes
    this one name, so two tiles of a per-obs-merged program running together
    overwrite each other's sidecar and a fresh m3..m7 worker reconstructs
    whichever tile wrote last -- another tile's out-of-FOV satstar flux
    overrides applied to this tile's stars.  Left shared with the rest of the
    per-run scratch pending the #416 layout decision (Option A gives each tile
    its own tree and the question disappears).
    """
    return (f'{cut_bp}/catalogs/{filt.lower()}_{module}_'
            f'satstar_reconciled_m12.fits')


def _persist_reconciled_satstars(path, ovr, drp):
    """Write the reconciled satstar overrides/drops as one flat table.
    ``ovr`` = list of (SkyCoord, flux); ``drp`` = list of SkyCoord (flux=NaN)."""
    from astropy.table import Table
    import numpy as _np
    ras, decs, fluxes, kinds = [], [], [], []
    for sc, fl in (ovr or []):
        ras.append(float(sc.ra.deg)); decs.append(float(sc.dec.deg))
        fluxes.append(float(fl)); kinds.append('override')
    for sc in (drp or []):
        ras.append(float(sc.ra.deg)); decs.append(float(sc.dec.deg))
        fluxes.append(_np.nan); kinds.append('drop')
    Table({'ra': _np.array(ras, dtype='float64'),
           'dec': _np.array(decs, dtype='float64'),
           'flux': _np.array(fluxes, dtype='float64'),
           'kind': _np.array(kinds if kinds else [], dtype='U8')}
          ).write(path, overwrite=True)


def _reconstruct_reconciled_satstars(path):
    """Inverse of :func:`_persist_reconciled_satstars`; returns ``(ovr, drp)`` in
    the in-memory shapes m3..m7 expect, or ``([], [])`` if the file is absent."""
    import os as _os
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    import astropy.units as _u
    import numpy as _np
    if not _os.path.exists(path):
        return [], []
    t = Table.read(path)
    ovr, drp = [], []
    for row in t:
        sc = SkyCoord(float(row['ra']) * _u.deg, float(row['dec']) * _u.deg)
        if str(row['kind']) == 'drop' or not _np.isfinite(row['flux']):
            drp.append(sc)
        else:
            ovr.append((sc, float(row['flux'])))
    return ovr, drp


def _reconstruct_prev_merged(merged_path):
    """Rebuild ``prev_merged_for`` = (SkyCoord, iter_found array) from a prior
    phase's on-disk merged catalog (it carries the ``iter_found`` column), so a
    per-frame finalize job can tag provenance identically to a monolithic run.
    Returns ``None`` if the catalog or its columns are unavailable."""
    import os as _os
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    import numpy as _np
    if not _os.path.exists(merged_path):
        return None
    t = Table.read(merged_path)
    if 'skycoord' not in t.colnames or 'iter_found' not in t.colnames:
        return None
    return (SkyCoord(t['skycoord']), _np.asarray(t['iter_found']))


def _resolve_crossband_ref_filter(options, filternames):
    """Pick the astrometric reference filter for the cross-band merge.

    Explicit ``--manual-crossband-ref-filter`` wins (must be one of the run's
    filters).  Otherwise auto-select the reddest BROAD/MEDIUM band (filter not
    ending in 'N'); fall back to the reddest band overall.  The reddest
    broad/medium band is the most complete, highest-S/N detection list, so it
    anchors the merged coordinate frame best (sickle -> F480M).
    """
    explicit = (getattr(options, 'manual_crossband_ref_filter', '') or '').strip()
    names = list(filternames)
    if explicit:
        match = [f for f in names if f.upper() == explicit.upper()]
        if not match:
            raise ValueError(
                f"--manual-crossband-ref-filter={explicit!r} is not one of the "
                f"run filters {names}")
        return match[0]

    def _wl(f):
        digits = ''.join(ch for ch in f if ch.isdigit())[:3]
        return int(digits) if digits else 0
    broad = [f for f in names if not f.upper().endswith('N')]
    pool = broad if broad else names
    pick = max(pool, key=_wl)
    print(f"[crossband] ref_filter auto-selected: {pick} (reddest "
          f"{'broad/medium' if broad else 'band'} of {names}); override with "
          f"--manual-crossband-ref-filter", flush=True)
    return pick


def _maybe_annotate_cmd_default(paths, label='m8'):
    """Add ``oksep_pass`` / ``cmd_default`` to each existing table in ``paths`` (#1283).

    Skipped when ``M8_CMD_DEFAULT=0`` is set.  A failure on one table is
    logged and the others still run; the rewrite is atomic, so a table is
    either annotated or left as it was.  Returns the paths that were annotated.
    """
    if os.environ.get('M8_CMD_DEFAULT', '1') == '0':
        return []
    from astropy.io.registry import IORegistryError
    from jwst_gc_pipeline.photometry.cmd_default import annotate_cmd_default
    done = []
    for _p in paths:
        if not (_p and os.path.exists(_p)):
            continue
        try:
            annotate_cmd_default(_p)
        except (OSError, KeyError, ValueError, IndexError, TypeError,
                IORegistryError) as _cex:
            print(f"manual [{label}]: cmd_default flag FAILED ({_p}): {_cex}",
                  flush=True)
            continue
        done.append(_p)
    return done


def _annotate_cmd_default_m7(xb_path, label='m7'):
    """``_maybe_annotate_cmd_default`` on a cross-band table and its ``_qualcuts*`` subsets.

    Every subset the merge wrote is matched by glob, so the field's oksep
    suffix (whatever proposal number it carries) needs no spelling here.
    """
    return _maybe_annotate_cmd_default(
        [xb_path] + sorted(glob.glob(f"{xb_path[:-len('.fits')]}_qualcuts*.fits")),
        label)


def _maybe_flag_m8_spikes(dedup_path, m8_path, options, label='m8'):
    """Add the diffraction-spike flag columns to an m8_dedup file (#1035).

    Skipped (returns False) when ``--no-m8-spike-flag`` is passed or
    ``M8_SPIKE_FLAG=0`` is set.  A failure inside the flag code is logged and
    returns False; the dedup file is rewritten atomically, so it is either
    flagged or left as dedup wrote it.  Returns True when the columns were added.
    """
    if not getattr(options, 'm8_spike_flag', True):
        return False
    if os.environ.get('M8_SPIKE_FLAG', '1') == '0':
        return False
    from jwst_gc_pipeline.photometry.spike_flag import flag_m8_spike_artifacts
    _bp = getattr(options, 'basepath', None)
    if not _bp:
        _bp = os.path.dirname(os.path.dirname(os.path.abspath(m8_path)))
    try:
        flag_m8_spike_artifacts(dedup_path, _bp)
    except (OSError, KeyError, ValueError, IndexError, TypeError) as _sex:
        print(f"manual [{label}]: m8 spike flag FAILED ({dedup_path}): {_sex}", flush=True)
        return False
    return True


def _maybe_dedup_m8(m8_path, options, label='m8'):
    """De-duplicate a combined m8 catalog into a ``..._m8_dedup`` sibling.

    The cross-band merge can split one star into two reference rows in crowded
    fields; ``dedup_catalog.dedup_merged_catalog`` collapses complementary-
    coverage pairs while preserving resolved binaries.  Best-effort and
    non-destructive: writes a sibling (never mutates the raw m8) and a failure is
    logged, not raised (the m8 product is already on disk).  Skipped when
    ``--no-m8-dedup`` is passed or the m8 file is absent.  Returns the dedup path
    or ``None``.
    """
    if not getattr(options, 'm8_dedup', True):
        return None
    if not (m8_path and os.path.exists(m8_path)):
        return None
    # The m8 path may already carry the per-observation token, since #772 made
    # the cross-band reader spell it the way the writer does.  The canonical
    # dedup name puts `_dedup` BEFORE that token (`..._m8_dedup_o001.fits`) --
    # that is the order diagnostics._CROSSBAND_RE parses and the order the
    # pre-#772 products on disk use.  Naively appending would give
    # `..._m8_o001_dedup.fits`, which that regex does not match.
    _obstok = re.search(r'(_o[0-9-]+)\.fits$', m8_path)
    if _obstok:
        _tok = _obstok.group(1)
        out = m8_path[:-len(_tok + '.fits')] + '_dedup' + _tok + '.fits'
    else:
        out = m8_path.replace('_m8.fits', '_m8_dedup.fits')
        if out == m8_path:
            out = m8_path.replace('.fits', '_dedup.fits')
    _stage = 'dedup'
    try:
        from jwst_gc_pipeline.photometry.dedup_catalog import (
            dedup_merged_catalog, parse_band_resolve_mas)
        dedup_merged_catalog(
            m8_path, out,
            winner_emag_ratio=getattr(options, 'm8_dedup_winner_emag_ratio', None),
            band_resolve_mas=parse_band_resolve_mas(
                getattr(options, 'm8_dedup_band_resolve_mas', None)))
        print(f"manual [{label}]: m8 dedup -> {out}", flush=True)
        _stage = 'spike flag'
        try:
            # Catalog-level diffraction-spike flag (#1035): adds flag columns
            # to the dedup file, never removes rows.  Best-effort.
            _maybe_flag_m8_spikes(out, m8_path, options, label)
            # Default CMD selection as columns on the full tables (#1283),
            # computed on the finished dedup table and the raw m8.
            _stage = 'cmd_default flag'
            _maybe_annotate_cmd_default([m8_path, out], label)
        finally:
            # Runs whether or not the flag step raised, so a flag failure
            # cannot skip the brick anti-clobber copy.  The stage label is
            # restored afterwards so a re-raised flag error is reported as one.
            _flag_stage, _stage = _stage, 'proposal-scoped copy'
            # PROPOSAL-SCOPED COPY (brick only): the brick 'target' spans TWO proposals that
            # share this generic filename -- jw01182 broadbands (field o004) and jw02221
            # narrows (field o001) -- so their merges CLOBBER each other's m8/m8_dedup. Write
            # an additive per-field copy so neither is lost. Primary output name is unchanged
            # (readers unaffected); a combined all-band table is built by combine_brick_allband.py.
            # Only brick collides (other targets have unique target dirs), so guard on it.
            import shutil
            _tgt = str(getattr(options, 'target', '') or '')
            _fld = str(getattr(options, 'field', '') or '')
            # Since #772 the primary name ALREADY carries the token, so copying
            # again would produce `..._m8_o001_o001.fits`.  Only scope a name that
            # is still unscoped.
            if _tgt == 'brick' and _fld:
                for _src in (m8_path, out):
                    if re.search(r'_o[0-9-]+\.fits$', _src):
                        continue
                    _scoped = _src.replace('.fits', f'_o{_fld}.fits')
                    if _scoped != _src:
                        shutil.copy(_src, _scoped)
                print(f"manual [{label}]: proposal-scoped copies -> *_o{_fld}.fits (anti-clobber)", flush=True)
            _stage = _flag_stage
        return out
    except Exception as _dex:
        print(f"manual [{label}]: m8 {_stage} FAILED ({m8_path}): {_dex}", flush=True)
        import traceback
        traceback.print_exc()
        return None


#: Selection lives in astrometry_utils so the reducer-side bulk path
#: (reduction/bulk_offset_step0.refcat_for_frame) uses the SAME rule -- two
#: halves of one field's remediation must not disagree about which sky they are
#: tying to.
_pick_refcat = _au_pick_refcat


#: Set to 1 to run a VIRAC2-framed field with no reference catalog on disk.
#: The checkpoints then verify only that the exposures agree with each other.
ALLOW_CONSENSUS_ONLY_ENV = 'ALLOW_CONSENSUS_ONLY_ASTROMETRY'


def _refcat_is_required(proposal_id, field):
    """Whether a missing reference catalog must stop the run for this field.

    True for the fields whose ``ALIGNMENT_CONFIG`` frame is VIRAC2 -- the tie
    those fields declare is MADE with this catalog, so running without it
    silently downgrades the checkpoints to internal-consistency only.  A field
    with no entry, or one framed on Gaia, keeps the previous behaviour: those
    run without this file today (m4, m92, ngc6397, w51 measured 2026-08-20).

    The rule itself lives in ``alignment_config.reference_catalog_required``
    so the reduce driver asks the SAME question before it starts, rather than
    reducing in full and stopping here.
    """
    from jwst_gc_pipeline.reduction import alignment_config as _ac
    return _ac.reference_catalog_required(proposal_id, field)


#: The Gaia-only seed refcat names the m2 fallback accepts: the untokened file
#: or one built for a single observation.  Exact names, so a backup or test
#: build (``gaia_refcat_old.fits``) is never preferred over the real one.
_GAIA_REFCAT_RE = re.compile(r'^gaia_refcat(?:_o\d{3})?\.fits$')


def _astrom_checkpoint_refcat(basepath, field, proposal_id=None, *,
                              gaia_fallback=False):
    """Locate + load the absolute reference catalog for the astrometry
    checkpoints: env ``ASTROM_REFCAT`` first, else the seed refcat matching this
    OBSERVATION (see :func:`pick_refcat`).  None (consensus-only checks) when
    the target has no seed refcat.

    ``field`` is REQUIRED and has no default on purpose.  A default would let a
    call site quietly stop passing it -- which is the whole bug: gc2211 got
    o028's catalogue at every observation, and a test suite that exercises the
    selector cannot see the omission.  Pass ``None`` explicitly for a caller
    that genuinely does not know its observation; that reads as a decision
    rather than an oversight, and it still refuses to substitute some other
    observation's catalogue.

    ``gaia_fallback`` (keyword-only, default off): when no
    ``gaia_virac2_refcat`` exists and the field is not VIRAC2-framed, use the
    Gaia-only seed refcat (``gaia_refcat.fits`` / ``gaia_refcat_oNNN.fits``).
    Only the m2 stage checkpoint asks for it (#1167); m1, m3-m8 and the m7
    cross-filter anchor tie keep the consensus-only behaviour, because a
    Gaia-only reference can make the blocking m7 anchor tie fail with
    "same-star tie could not be refined" (#1201 review)."""
    from jwst_gc_pipeline.photometry.visit_consensus import load_reference_catalog
    path = os.environ.get('ASTROM_REFCAT')
    if not path:
        cands = sorted(glob.glob(f"{basepath}/catalogs/gaia_virac2_refcat*.fits"))
        path = _pick_refcat(cands, field=field, proposal=proposal_id)
        if (gaia_fallback and not path
                and not _refcat_is_required(proposal_id, field)):
            # A field outside the VVV footprint carries only the Gaia seed
            # catalog.  Without this fallback its m2 checkpoint ran
            # consensus-only and left wd1's 25-50 mas per-visit bulks and its
            # 2.9" visit-003 offset unverified (#1167).  VIRAC2-framed fields
            # never fall back: tying them to Gaia would swap the frame.
            gcands = sorted(
                p for p in glob.glob(f"{basepath}/catalogs/gaia_refcat*.fits")
                if _GAIA_REFCAT_RE.match(os.path.basename(p)))
            path = _pick_refcat(gcands, field=field, proposal=proposal_id)
            if path:
                print(f"astrom checkpoint: no gaia_virac2_refcat under "
                      f"{basepath}/catalogs; using the Gaia-only seed refcat",
                      flush=True)
                if os.path.exists(path):
                    from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
                        REFERENCE_KIND_GAIA)
                    print(f"astrom checkpoint: reference catalog {path}",
                          flush=True)
                    out = load_reference_catalog(path)
                    # Recorded in the m2 reference_tie and named in its log
                    # line, so a Gaia tie is not reported as VIRAC2.
                    out['reference_kind'] = REFERENCE_KIND_GAIA
                    return out
    if path and os.path.exists(path):
        print(f"astrom checkpoint: reference catalog {path}", flush=True)
        return load_reference_catalog(path)
    where = f"{basepath}/catalogs"
    if _refcat_is_required(proposal_id, field):
        from jwst_gc_pipeline.photometry.naming import SHARED_TREE_PROPOSALS
        # Proposals that share one directory are told apart by proposal, not
        # observation: an `_o<NNN>` name is the same for both (#818).
        build_token = (f"--proposal-token {proposal_id}"
                       if str(proposal_id) in SHARED_TREE_PROPOSALS
                       else f"--obs-token {field}")
        msg = (f"astrom checkpoint: no reference catalog under {where} for "
               f"proposal {proposal_id} observation {field}, whose alignment "
               f"config declares the VIRAC2 frame.  Without it the checkpoints "
               f"verify only that the exposures agree with each other, which is "
               f"how a field ships arcseconds off with every internal check "
               f"green.  Build one with\n"
               f"  python -m jwst_gc_pipeline.reduction.build_gaia_virac2_refcat_byquery "
               f"--base {basepath} --epoch <YYYY.Y> --ra <deg> --dec <deg> "
               f"--radius <deg> [{build_token}]\n"
               f"or point ASTROM_REFCAT at an existing one.  Set "
               f"{ALLOW_CONSENSUS_ONLY_ENV}=1 to run without an absolute tie "
               f"(the result is not releasable).")
        if os.environ.get(ALLOW_CONSENSUS_ONLY_ENV, '') != '1':
            raise MissingReferenceCatalogError(msg)
        print(f"WARNING: {msg}", flush=True)
        print(f"astrom checkpoint: {ALLOW_CONSENSUS_ONLY_ENV}=1 -- continuing "
              f"with consensus-only checks; the absolute frame is UNVERIFIED",
              flush=True)
        return None
    print(f"astrom checkpoint: no reference catalog found under {where} "
          f"(set ASTROM_REFCAT to provide one); running consensus-only checks",
          flush=True)
    return None


def _record_pooling(record, pooled, n_before, offsets_path):
    """Persist what pooling collapsed into the checkpoint record on disk.

    The record is written before the corrections are pooled, and a pooled
    correction's membership otherwise survives only in its ``source`` string.
    The offsets table now stores that string in full -- its provenance column is
    widened to fit the value being written rather than left at whatever width
    the table happened to have, up to an announced outer bound of
    ``PROV_TEXT_MAX_CHARS`` (256) -- but the string is still a one-line summary,
    not the per-detector measurements.  Re-write the record (both the timestamped
    file and ``*_latest.json``) with a ``pooling`` section so the provenance of
    an applied shift is recoverable afterwards.
    """
    groups = [{'module': c.get('module'),
               'filtername': c.get('filtername'),
               # `visit` is the key a reader needs to match a pooled group back
               # to its exposures, and it was the one field the correction
               # carried that this dict did not write.  Without it a reader's
               # visit match short-circuits and pools across visits.
               #
               # The value written here is the correction's own visit, which
               # `resolve_full_visit_id` has upgraded to jwPPPPPOOOVVV, while
               # the exposure key carries the frame's bare VISIT metadatum
               # ('1', '2').  A reader comparing the two as strings gets
               # `'1' == 'jw02221001001'` and matches nothing, so filling this
               # field turns a working candidate sweep into an empty member
               # list.  `_same_visit` in reports/measure_pooling_population.py
               # normalises both sides through `visit_obs_key`; measured
               # 2026-08-19, 1758 of 1758 groups reconstruct with that
               # normalisation and 0 of 1758 with a string compare.
               'visit': c.get('visit'),
               'exposure': c.get('exposure'),
               'vgroup': c.get('vgroup'),
               'pooled_from': c.get('pooled_from'),
               'n': c.get('pooled_n'),
               'stat': c.get('pooled_stat'),
               # BOTH keys, for one release.  `spread_mas` is the name a
               # reader already knows, and its MEANING changed: it held a
               # peak-to-peak of magnitudes and now holds a maximum
               # pairwise vector separation.  Without the new name beside
               # it, comparing records across that boundary silently
               # compares two different quantities.  `max_pair_sep_mas` is the
               # one to read.
               'spread_mas': c.get('pooled_spread_mas'),
               'max_pair_sep_mas': c.get('pooled_max_pair_sep_mas'),
               'dra_onsky_mas': c.get('dra_onsky_mas'),
               'ddec_onsky_mas': c.get('ddec_onsky_mas')}
              for c in pooled if c.get('pooled_from')]
    record['pooling'] = {'n_before': int(n_before), 'n_after': len(pooled),
                         'offsets_table': offsets_path, 'groups': groups}
    path = record.get('record_path')
    if not path:
        return
    import json as _json
    targets = [path]
    _latest = re.sub(r'_\d{8}T\d{6}Z\.json$', '_latest.json', path)
    if _latest != path and os.path.exists(_latest):
        targets.append(_latest)
    for tgt in targets:
        # A record we cannot re-write must not abort a run whose science is
        # already decided; say so instead.  Specific errors only (repo rule).
        try:
            with open(tgt) as fh:
                doc = _json.load(fh)
            doc['pooling'] = record['pooling']
            tmp = f'{tgt}.tmp{os.getpid()}'
            with open(tmp, 'w') as fh:
                _json.dump(doc, fh, indent=2, default=str)
            os.replace(tmp, tgt)
        except (OSError, ValueError) as ex:
            print(f"astrom checkpoint: could not record pooling provenance in "
                  f"{os.path.basename(tgt)}: {type(ex).__name__}: {ex}",
                  flush=True)


#: Module tokens that name ONE instrument.  ``mirimage`` is MIRI's only module
#: and ``nis`` is NIRISS's (``run_pipeline.INSTRUMENT_MODULES``).  Every other
#: token -- a NIRCam detector/module family, or the ``merged`` pseudo-module --
#: says nothing about the instrument, which is why this map is a first signal
#: and not the whole answer.
_MODULE_INSTRUMENT = {'mirimage': 'miri', 'nis': 'niriss'}


def _instrument_for_merge(module, filtername=None):
    """Which instrument a merge belongs to: the module token, then the filter.

    The SAME two signals, in the same order, that this module already reads for
    ``_sat_is_miri`` and ``_miri_field`` (``module == 'mirimage' or
    _L._instrument_from_filter(filt) == 'MIRI'``).  A third spelling of one
    question is a third answer waiting to disagree with the other two.

    The module token alone is not enough, and the direction it fails matters:
    ``submit_cataloging.sbatch`` defaults ``MODULES`` to ``nrcb`` and a
    cross-module merge is spelled ``merged``, so a MIRI or NIRISS run can reach
    the checkpoint with a NIRCam-shaped token, read ``nircam``, and take the
    silent write path this scoping exists to close -- fail-open.
    ``_instrument_from_filter`` consults ``--instrument`` /
    ``GC_INSTRUMENT_OVERRIDE`` (part of the standard MIRI/NIRISS cataloging
    invocation, GETTING_STARTED.md) before the MIRI filter-name set, and that
    override is the ONLY signal NIRISS has beyond the ``nis`` token: its filter
    names are NIRCam's.
    """
    token = _MODULE_INSTRUMENT.get(str(module).strip().lower())
    if token is not None:
        return token
    return _L._instrument_from_filter(filtername).lower()


def _drop_inherited_bulk_corrections(corrections, proposal_id, field, module,
                                     instrument, label):
    """Remove per-visit BULK corrections for a module that inherits its bulk
    (``alignment_config.inherited_bulk``); see the call site."""
    from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
        _is_bulk_correction)
    from jwst_gc_pipeline.reduction.alignment_config import inherited_bulk
    inh_module = 'mirimage' if instrument == 'miri' else module
    if inherited_bulk(proposal_id, field, inh_module) is None:
        return corrections
    kept = [c for c in corrections if not _is_bulk_correction(c)]
    for c in corrections:
        if _is_bulk_correction(c):
            print(f"astrom checkpoint [{label}: DROPPED bulk correction for "
                  f"visit {c.get('visit')} ({c.get('dra_onsky_mas')}, "
                  f"{c.get('ddec_onsky_mas')}) mas on-sky: "
                  f"{inh_module} inherits its bulk "
                  f"(alignment_config.InheritedBulk)", flush=True)
    return kept


def _astrom_offsets_channel(proposal_id, field, instrument=None):
    """Which offsets table THIS field is aligned from, per ``alignment_config``.

    Thin delegate: the mapping lives in ``alignment_config.offsets_channel`` so
    the re-tie loop can ask the same question without importing this module.

    ``instrument`` matters because ``alignment_config`` is read by the NIRCam
    reducer alone: ``PipelineMIRI.fix_alignment`` and
    ``PipelineRerunNIRISS.fix_alignment`` open no offsets table, so a field's
    channel is not theirs to inherit.  Passing it makes those instruments
    answer ``'none'`` and the caller refuse, instead of writing rows nothing
    reads.  Omitting it keeps the previous answer for every other call site.
    """
    from jwst_gc_pipeline.reduction.alignment_config import offsets_channel
    return offsets_channel(proposal_id, field, instrument=instrument)


def _astrom_no_channel_error(merge_label, module, filt, proposal_id, field,
                             instrument, n_corrections):
    """The error for measured corrections that have nowhere to go.

    Two different reasons, and they need different instructions.  The FIELD may
    have no entry -- add one.  Or the INSTRUMENT has no reader for the table the
    entry names, so adding an entry changes nothing and the next re-tie measures
    the identical residual.

    As of 2026-09-10 only NIRISS is in the second case:
    ``PipelineRerunNIRISS.fix_alignment`` opens no offsets table.  MIRI left it
    when ``PipelineMIRI.fix_alignment`` began resolving through
    ``unified_alignment.resolve_shift`` -- it still applies its hand-measured
    per-target constants, but now SUMS the table shift on top of them.
    """
    from jwst_gc_pipeline.reduction.alignment_config import (
        instrument_has_table_channel)
    head = (f"astrom checkpoint [{merge_label}] {filt}/{module}: measured "
            f"{n_corrections} real correction(s) for proposal {proposal_id} "
            f"observation {field}, but ")
    if not instrument_has_table_channel(instrument):
        reducer = ('PipelineMIRI' if str(instrument).lower() == 'miri'
                   else 'PipelineRerunNIRISS')
        return RuntimeError(
            head +
            f"{str(instrument).upper()} has NO table-driven correction "
            f"channel: its reducer ({reducer}.fix_alignment) reads no offsets "
            f"table, so these numbers would land in a file nothing opens and "
            f"the next re-tie would re-measure the identical residual.  "
            f"Adding an alignment_config entry does not change that.  Correct "
            f"this band's astrometry outside the table channel, or teach that "
            f"reducer to resolve its shift through "
            f"jwst_gc_pipeline.reduction.unified_alignment.resolve_shift "
            f"(alignment_config's scope note tracks that work).  Nothing was "
            f"written.")
    return RuntimeError(
        head +
        f"alignment_config declares NO table-driven correction channel for "
        f"this field -- so anything written here would land in a table "
        f"fix_alignment never reads, and the next re-tie would re-measure the "
        f"identical residual (the arches/sgrb2 failure). Add an entry to "
        f"jwst_gc_pipeline/reduction/alignment_config.py declaring where this "
        f"field's tie lives before correcting it.")


def _astrom_find_offsets_table(basepath, proposal_id, field=None,
                               instrument=None):
    """The offsets table ``fix_alignment`` will consume for THIS field.

    Resolved from ``alignment_config`` -- the SAME declaration the reducer reads
    -- not by globbing for whatever table happens to be on disk.  The old
    filename-preference glob (``*locked.csv`` first, then ``*_average.csv``, then
    ``*.csv``) is what let the writer and the reader point at different files:
    the checkpoint would find and edit ``..._VIRAC2locked.csv`` while
    ``fix_alignment`` was configured to read ``..._consensus.csv``, so every
    correction landed in a table nothing consumed and the re-tie loop re-measured
    the same residual forever.  That is exactly how sgrc came out of a full
    reduction at ``RAOFFSET=0.0``.

    ``field`` is required to distinguish observations of one proposal that are
    aligned differently (2045: arches is consensus-driven, quintuplet locked).

    Returns ``None`` when the declared table is absent, and there is NO glob
    fallback: the legacy globs also matched the VVV/GNS-era tables still on disk
    and would substitute a different frame silently.  The caller raises with the
    expected filename instead.
    """
    channel = _astrom_offsets_channel(proposal_id, field, instrument=instrument)
    if channel == 'consensus':
        path = f"{basepath}/offsets/Offsets_JWST_Brick{proposal_id}_consensus.csv"
        # absent -> None, which routes the caller to seed it
        return path if os.path.exists(path) else None
    if channel == 'locked':
        path = f"{basepath}/offsets/Offsets_JWST_Brick{proposal_id}_VIRAC2locked.csv"
        if os.path.exists(path):
            return path
        # No VIRAC2locked table -> None.  There USED to be a fallback here, to
        # `*locked.csv` and then `*_average.csv`, for fields that had not been
        # locked yet.  Those globs also match the pre-VIRAC2 tables that are
        # still on disk from the VVV and GNS era:
        #
        #     Offsets_JWST_Brick1182_VVV_average.csv
        #     Offsets_JWST_Brick1182_F200ref_average.csv   (and F405ref, F444ref)
        #     Offsets_JWST_Brick2221_VVV_average.csv
        #
        # and `sorted(...)[0]` picks alphabetically, so brick/1182 would have
        # silently selected `F200ref_average` -- a table tied to a different
        # frame entirely.  Every GC field is VIRAC2 now (CLAUDE.md: Gaia is the
        # frame, VIRAC2 is the reference catalog), so the fallback can only fire
        # when the right table is missing, and what it does then is reach for a
        # frame we deliberately left.  Returning None routes the caller to say
        # so out loud instead.
        return None
    return None


#: The detector token may be followed by a per-observation token
#: (`_o023`, `_j6778`) before `_visit`.  Requiring `_visit` immediately
#: after the detector skipped every tokened field -- gc2211 and ngc6334
#: are entirely tokened, so the duplicate filters below were no-ops there.
_DETECTOR_TOKEN_RE = re.compile(
    r'_(nrc[ab](?:[1-4]|long)?)(?:_(?:o\d{3}|j\d{4,5}))?_visit')

# The per-observation / per-proposal disambiguator that `obs_token` inserts
# between the detector and the visit number (`_o023`, `_j6778`).  Names written
# before that token existed carry nothing there.
_OBS_TOKEN_RE = re.compile(r'_(o\d{3}|j\d{4,5})_visit')

#: The observation an ``_oNNN_crf.fits`` PROVENANCE path names.  Distinct from
#: `_OBS_TOKEN_RE`, which reads a token out of a CATALOG filename: a source
#: path that names no observation is not evidence of a foreign one.
_SRC_OBS_RE = re.compile(r'_o\d{3}(?:-\d{3})?_')

# What may legitimately sit between the 5-digit exposure number and the stage
# label in a per-frame catalog name.  Empty is the plain per-frame fit;
# `resbgsub` is the residual-background-subtracted variant used from m5 on.
# `group` (and `resbgsub_group`) is the grouped-fit variant -- a SECOND
# measurement of the same exposure, which must never be ingested alongside the
# plain one.  Anything new lands here deliberately rather than by `*`.
_PERFRAME_SEGMENTS = ("", "resbgsub")


def _perframe_catalog_re(merge_label, psf_token=None):
    """Match a canonical per-frame catalog basename for ``merge_label``.

    ``psf_token`` is the ``{epsf_}`` segment the per-frame writer
    (``_predict_output_tokens``) stamps after ``{bgsub}``: ``_epsf``,
    ``_hybpsf`` (``PSF_EPSF_CORE_DIR`` set), both, or empty.  ``None`` reads
    the hybrid token from the environment, which is what the writer does.
    Only THIS run's PSF token is accepted: an ``_hybpsf`` catalog and a plain
    one of the same exposure are two measurements, like the grouped fit.

    The m3..m7 merge-label token (``_daophot_basic_lbl{label}``,
    ``naming.perframe_label_token``) is accepted for ANY label: the callers
    either ask which detectors were fitted (``perframe_families_on_disk``) or
    pick one spelling per frame themselves (``choose_perframe_variants``).
    """
    if psf_token is None:
        psf_token = hybrid_psf_token()
    psf_ = (str(psf_token).lstrip("_") + "_") if psf_token else ""
    seg = "|".join(f"{s}_" for s in _PERFRAME_SEGMENTS if s)
    return re.compile(
        r'_exp\d{5}_(?:' + seg + r')?' + re.escape(psf_)
        + re.escape(str(merge_label))
        + r'(?:_chunk\d+of\d+)?_daophot_basic'
        + r'(?:' + re.escape(LABEL_TOKEN_PREFIX) + r'[a-z0-9]+)?\.fits$')


def _perframe_catalog_globs(base, merge_label):
    """Globs for one stage's per-frame catalogs under ``base``
    (``{dir}/{filt}_*visit*_vgroup*_exp*``): legacy and merge-label-tokened
    names, unchunked and chunked.  The caller filters with
    :func:`_perframe_catalog_re` and picks one spelling per frame."""
    out = []
    for chunk in ('', '_chunk*of*'):
        for tail in ('', f'{LABEL_TOKEN_PREFIX}*'):
            out.extend(glob.glob(
                f"{base}_{merge_label}{chunk}_daophot_basic{tail}.fits"))
    return sorted(set(out))


class FinalizeModuleCoverageError(RuntimeError):
    """A finalize was asked for fewer modules than the field has on disk."""


#: Which module families a NIRCam ``--modules`` entry stands for.  MIRI
#: (``mirimage``) and NIRISS (``nis``) are single-detector instruments with no
#: module split, so they have no family here and the coverage check does not
#: apply to them.
NIRCAM_MODULE_FAMILIES = ('nrca', 'nrcb')

#: The real NIRCam DETECTOR a per-exposure frame filename names
#: (``jw02221001001_05101_00022_nrcb3_destreak_o001_crf.fits`` -> ``nrcb3``).
#: Frames are the fit-independent authority on which modules a field carries:
#: they are on disk before anything is fitted, which the per-frame catalogs are
#: not.  MIRI/NIRISS detector tokens are deliberately absent -- a single-detector
#: instrument cannot be module-truncated.
_FRAME_DETECTOR_RE = re.compile(r'_(nrc[ab](?:long|[1-4]))_')

#: An observation/proposal token as it appears BETWEEN the module and ``visit``
#: in a per-frame catalog basename (``f212n_nrcb1_o037_visit001_...``).  Written
#: only for ``naming.MULTIOBS_PROPOSALS`` and ngc6334; empty elsewhere.
_PERFRAME_OBS_TOKEN_ONLY_RE = re.compile(r'\A(?:o\d{3}(?:-\d{3})?|j\d{4,5})\Z')


def perframe_module_family(basename, filt):
    """The module FAMILY a per-frame catalog basename belongs to.

    ``f212n_nrcb1_o037_visit001_vgroup...`` -> ``('nrcb', 'o037')``;
    ``f770w_mirimage_visit001_vgroup...``   -> ``('mirimage', '')``.

    Per-frame products are named by the real DETECTOR, never by the requested
    module (``file_module = file_detector`` in the phase loop, so four SW
    detectors do not collapse onto one filename), so the family is what the
    detector token starts with.  Returns ``(None, '')`` for a basename this
    cannot read rather than guessing.
    """
    head = os.path.basename(basename).split('_visit', 1)[0]
    parts = head.split('_')
    if len(parts) < 2 or parts[0].lower() != str(filt).lower():
        return None, ''
    parts = parts[1:]
    obs = ''
    if _PERFRAME_OBS_TOKEN_ONLY_RE.match(parts[-1]):
        obs = parts[-1]
        parts = parts[:-1]
    token = '_'.join(parts).lower()
    if not token:
        return None, ''
    for fam in NIRCAM_MODULE_FAMILIES:
        if token.startswith(fam):
            return fam, obs
    return token, obs


def requested_nircam_families(modules):
    """The NIRCam module families a ``--modules`` list covers.

    ``None`` means "everything": ``merged`` expands, in ``get_filenames``, to
    every detector token of the filter (both modules for NIRCam, ``mirimage``
    for MIRI), so a run that asks for it is not truncated whatever is on disk.
    An empty set means the run asked for no NIRCam module at all (a MIRI or
    NIRISS run, including one carrying the ``--modules nrcb`` sbatch default),
    and the check does not apply.
    """
    fams = set()
    for m in modules or ():
        m = str(m).strip().lower()
        if m == 'merged':
            return None
        for fam in NIRCAM_MODULE_FAMILIES:
            if m.startswith(fam):
                fams.add(fam)
    return fams


def perframe_families_on_disk(cut_bp, filt, merge_label, obs_token='',
                              psf_token=None):
    """NIRCam module families with per-frame ``merge_label`` catalogs on disk.

    Returns ``{family: example basename}``, restricted to
    :data:`NIRCAM_MODULE_FAMILIES` -- a single-detector instrument cannot be
    module-truncated, and a NIRCam-shaped ``--modules`` on a MIRI filter (the
    sbatch default is ``nrcb``) must not read ``mirimage`` as a missing module.

    Scoped to this run's observation BY NAME.  ``obs_token`` is what the
    per-frame writer emits (``crowdsource_catalogs_long.obs_token``): ``_o037``
    for 10678's 139 tiles sharing one tree, empty for everything else.  A
    catalog spelling a different token belongs to another tile, and reading it
    would refuse tile 037 for tile 042's modules.  No header is read: the
    question is which modules were fitted, and the name answers it.

    ``psf_token`` is this run's ``{epsf_}`` segment (see
    :func:`_perframe_catalog_re`).  ``None`` reads only the hybrid token from
    the environment, so a ``--epsf`` caller must pass ``"_epsf"`` (plus the
    hybrid token) or its ``_epsf`` catalogs are rejected and this layer
    reports no modules at all (#1126).
    """
    want_obs = str(obs_token or '').lstrip('_')
    base = f"{cut_bp}/{filt.upper()}/{filt.lower()}_*visit*_vgroup*_exp*"
    # any merge label's file says the detector was fitted
    fns = _perframe_catalog_globs(base, merge_label)
    accept = _perframe_catalog_re(merge_label, psf_token)
    found = {}
    for fn in fns:
        bn = os.path.basename(fn)
        if not accept.search(bn):
            continue
        fam, obs = perframe_module_family(bn, filt)
        if fam not in NIRCAM_MODULE_FAMILIES or obs != want_obs:
            continue
        found.setdefault(fam, bn)
    return found


def module_token_covers(requested, disk_token):
    """Does ``--modules`` entry ``requested`` merge the detector ``disk_token``?

    The same substring rule ``get_filenames`` globs with (``*{module}*`` against
    a filename carrying the real detector token), so the answer here is exactly
    what the merge will read: ``nrcb`` covers ``nrcb1``..``nrcb4`` and
    ``nrcblong``; ``nrcb1`` covers ``nrcb1`` alone; ``merged`` covers everything.
    """
    m = str(requested).strip().lower()
    if m == 'merged':
        return True
    return bool(m) and m in str(disk_token).lower()


def uncovered_module_tokens(modules, disk_tokens):
    """Detector tokens on disk that this ``--modules`` list would not merge."""
    return sorted(t for t in set(disk_tokens)
                  if not any(module_token_covers(m, t) for m in (modules or ())))


def frame_detector_tokens(filenames):
    """Real NIRCam detector tokens named by a set of per-exposure frame paths.

    ``jw02221001001_05101_00022_nrcb3_destreak_o001_crf.fits`` -> ``nrcb3``.
    MIRI/NIRISS frames name a single detector with no module split and are not
    returned, so a NIRCam-shaped ``--modules`` on a MIRI filter (the sbatch
    default is ``nrcb``) reads no missing module.
    """
    out = set()
    for fn in filenames or ():
        m = _FRAME_DETECTOR_RE.search(os.path.basename(str(fn)))
        if m:
            out.add(m.group(1).lower())
    return out


def assert_finalize_covers_disk_modules(cut_bp, modules, filternames,
                                        merge_label, options, obs_token='',
                                        label='finalize', *, frames_by_filter):
    """Refuse a finalize whose ``--modules`` omits a module the field carries.

    The finalize is a barrier over a per-frame fan-out, and it reports success
    for whatever module list it was handed.  Nothing compared that list against
    the field, so a truncated ``--modules`` produced a half-field catalog
    stamped complete: ``w516151-o001-m12-finalize`` ran ``modules=nrca`` against
    a field carrying nrcb1-4 frames for twelve filters and exited 0, and the
    loss surfaced 2 h 24 m later only because m3 happens to crash on the missing
    input.  ``brick2221-o001-m12-finalize`` did the same thing the same day.

    Two layers, because they fail in different places:

    ``frames_by_filter`` -- the FRAMES this run's own ``get_filenames`` resolves
    for every module (``module='merged'``), keyed by filter.  This is the
    authority, and it is REQUIRED (keyword-only, no default: a caller that
    forgets it gets a ``TypeError``, never a silent pass).  Frames exist before
    anything is fitted, so this layer holds on a tree that has never been
    cataloged -- the case every one of 10678's fresh tiles is in, and the case a
    catalog-only check cannot see, since one exported ``MODULES`` truncates the
    fan-out and the finalize together and the fan-out then writes only the
    catalogs the truncated list asked for.  Compared at DETECTOR granularity,
    so ``--modules nrcb1`` against nrcb1-4 on disk refuses too.

    The per-frame ``merge_label`` catalogs -- compared at module-FAMILY
    granularity.  Retention deletes per-exposure images under
    ``<filt>/pipeline/`` and leaves the catalogs, so this layer still answers on
    a tree whose frames are gone.  Family rather than detector because some
    fields carry stale module-level catalog names (``<filt>_nrcb_visit...``,
    24 of them in cloudef F162M) that name no detector.

    Deliberate single-module finalizes go through the two-factor override this
    repo uses for ``--allow-registration-fail``: ``--allow-partial-modules`` AND
    ``ALLOW_PARTIAL_MODULES=1``.
    """
    want = requested_nircam_families(modules)
    if want is None or not want:
        return          # `merged` covers every detector; no NIRCam module asked
    # Layer 1: the frames, at detector granularity.
    missing = {}
    for filt in filternames:
        toks = frame_detector_tokens((frames_by_filter or {}).get(filt, ()))
        for tok in uncovered_module_tokens(modules, toks):
            missing.setdefault(tok, []).append((filt, 'frames'))
    # Layer 2: the per-frame catalogs, at module-family granularity.  Spell
    # THIS run's PSF token, as the astrometry checkpoint does: a `--epsf` run
    # writes `_epsf` per-frame catalogs, and the environment-only token would
    # reject every one of them (#1126).
    _psf_token = (("_epsf" if getattr(options, "epsf", False) else "")
                  + hybrid_psf_token())
    for filt in filternames:
        have = perframe_families_on_disk(cut_bp, filt, merge_label,
                                         obs_token=obs_token,
                                         psf_token=_psf_token)
        for fam, example in sorted(have.items()):
            if fam not in want:
                missing.setdefault(fam, []).append((filt, example))
    if not missing:
        return
    detail = '\n'.join(
        f"    {tok}: {len(hits)} filter(s) -- "
        + ', '.join(f for f, _ in hits[:12])
        + (' ...' if len(hits) > 12 else '')
        + f"\n      e.g. {hits[0][1]}"
        for tok, hits in sorted(missing.items()))
    msg = (f"manual [{label}]: --modules={','.join(modules)} does not cover the "
           f"modules this field carries.  Frames (and/or per-frame "
           f"{merge_label} catalogs) exist for module(s) {sorted(missing)} that "
           f"this run would not merge, so the finalize would stamp a PARTIAL "
           f"catalog complete:\n"
           f"{detail}\n"
           f"  asked for: {sorted(modules)}\n"
           f"  not covered: {sorted(missing)}\n"
           f"  Re-run the finalize with the full module list (NIRCam fields "
           f"image `merged` too), or, for a deliberate single-module run, pass "
           f"--allow-partial-modules AND set ALLOW_PARTIAL_MODULES=1.")
    if getattr(options, 'allow_partial_modules', False):
        if os.environ.get('ALLOW_PARTIAL_MODULES') == '1':
            print(msg + "\n  (--allow-partial-modules + ALLOW_PARTIAL_MODULES=1 "
                        "-- continuing)", flush=True)
            return
        raise FinalizeModuleCoverageError(
            msg + "\n  --allow-partial-modules ALONE is not enough: it also "
                  "requires ALLOW_PARTIAL_MODULES=1 in the environment.")
    raise FinalizeModuleCoverageError(msg)


def _drop_module_level_duplicates(fns, filt, merge_label, module):
    """Drop stale MODULE-level per-frame catalogs when per-DETECTOR ones exist.

    Some fields carry both ``<filt>_nrcb_visit...`` (one catalog covering the
    whole module, left over from an older run) and ``<filt>_nrcb1..4_visit...``.
    The glob matches both, so the module-level file is ingested as if it were a
    9th detector covering the same sky -- sgrb2 F212N read +69/-110 mas for it,
    and cloudef F162M still has 24 such files next to 80 per detector.

    A module-level catalog is only dropped when that module also has a MORE
    SPECIFIC spelling of the same hardware: a numbered SW detector
    (``nrcb1..4``) or the long detector (``nrcblong``).  A module with nothing
    but bare catalogs is left alone -- a genuinely module-level field must not
    be emptied.

    ``nrcXlong`` counts as superseding, and that is the fix for issue #298.
    For an LW filter ``nrcblong`` IS the detector, so a bare ``nrcb`` catalog
    of an LW filter can only be the SAME physical detector written by a run
    invoked ``--modules nrcb`` (``crowdsource_catalogs_long`` spells MODULE
    from the invocation, the detector from the filename).  Keeping both
    ingested one physical frame twice under two module tokens; the m2 checkpoint
    then wrote per-exposure rows under both spellings, and
    ``unified_alignment._read_consensus`` -- whose ``_module_variants`` maps
    ``nrcblong -> {nrcblong, nrcb}`` -- found two rows for one frame and refused
    to reduce the field.  On cloudef 2092/002 the bare copies were in fact
    observation 005's frames, so the two row sets carried genuinely different
    corrections for the same exposure.

    The earlier form excluded ``long`` here, reasoning that "a bare ``nrca``
    would be dropped on the strength of an LW catalog with no SW per-detector
    catalog behind it".  That case cannot arise: this function sees ONE
    filter's catalogs, and a filter is imaged by one channel, so a SW filter's
    glob never contains ``nrcalong``.  What the reasoning does protect -- a
    module whose only catalogs are bare -- is preserved above and tested.
    """
    bare, per_det = {}, set()
    for fn in fns:
        m = _DETECTOR_TOKEN_RE.search(fn)
        if not m:
            continue
        det = m.group(1)
        if det in ('nrca', 'nrcb'):
            bare.setdefault(det, []).append(fn)
        elif det[4:] in '1234' or det.endswith('long'):
            per_det.add(det[:4])
    drop = {fn for det, group in bare.items() if det in per_det for fn in group}
    if drop:
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: dropping "
              f"{len(drop)} stale MODULE-level per-frame catalog(s) "
              f"({sorted({_DETECTOR_TOKEN_RE.search(f).group(1) for f in drop})}) "
              f"superseded by per-detector catalogs", flush=True)
    return [fn for fn in fns if fn not in drop]


def _resolved_obsid(options):
    """THIS run's observation id, or None when it cannot be established.

    ``--field`` carries it when it was given, and ``submit_cataloging.sbatch``
    always gives it.  A bare ``crowdsource_catalogs_long.py`` invocation may
    not, and ``main()`` then falls back to
    ``fields.default_field_token``, which returns ``obsids[0]`` -- the first
    entry the registry happens to list.

    That fallback is fine for choosing what to catalog and wrong for saying
    what a catalog on disk belongs to.  On cloudef it answers '002' whichever
    observation is running, so an o005 run would read its own 8 frames as
    foreign and drop them, and the resulting consensus -- built from the other
    observation's exposures -- would PASS.  Where the registry lists more than
    one observation for this target and instrument, this returns None and the
    caller keeps everything: the pre-existing behaviour, loud rather than
    wrong.  Where exactly one is listed there is nothing to guess and it is
    returned.

    A field registered with the ``'*'`` wildcard (10678) has no obsid list to
    validate against, so ``--field`` is accepted on SHAPE
    (``fields.is_obsid``) and a run without ``--field`` resolves to None.  The
    wildcard itself is never returned: it is a registry token, not an
    observation number, and downstream it becomes the substring ``_o*_``,
    which matches no ``crf`` (the stage-3 per-exposure product cataloging
    reads, ``..._o037_crf.fits``) on disk.
    """
    from jwst_gc_pipeline import fields as _freg
    target = getattr(options, 'target', None)
    proposal = getattr(options, 'proposal_id', None)
    known = _freg.BY_NAME.get(str(target)) if target else None
    obs = known.observation(str(proposal)) if (known is not None and proposal) else None
    modules = str(getattr(options, 'modules', '') or '').lower()
    instrument = 'miri' if 'mirimage' in modules else 'nircam'
    field = getattr(options, 'field', None)
    if field not in (None, ''):
        # VALIDATE it.  `--field` was taken verbatim, and
        # `submit_cataloging.sbatch:63` is `FIELD=${FIELD:-012}` -- so a typo
        # or a stale default produced a `want` that matches nothing on disk,
        # and the new consequence of that is a silently emptied m2 gate (at
        # m1/m12/m2 `if not fns:` only prints) or a fatal m5.  An obsid this
        # target does not have cannot be this run's, so refuse to use it and
        # keep everything -- a bad `--field` is harmless again.
        if obs is None:
            return str(field)          # unregistered target: nothing to check against
        allowed = ({str(o) for o in obs.obsids.get(instrument, ())}
                   | {str(j) for j in obs.joint_obsids.get(instrument, ())})
        if _freg.WILDCARD_OBSID in allowed:
            # This field claims EVERY observation of the proposal (10678, the
            # GC Treasury: all 139 of its observations belong to gc-treasury,
            # so fields.yaml declares the ownership and not the list).  There
            # is no membership list to check `--field` against, only its SHAPE.
            # Testing membership anyway rejects every real obsid --
            # `'042' not in {'*'}` -- and hands the checkpoint None on every
            # run, which is the "keep them all" path: one tile's per-frame
            # catalogs standing in for another tile's.
            if _freg.is_obsid(field):
                return str(field)
            print(f"astrom checkpoint: --field {field!r} is not shaped like an "
                  f"obsid of {target}/{proposal} {instrument} (which claims "
                  f"every observation of the proposal); NOT using it to "
                  f"identify this run's per-frame catalogs (keeping them all).",
                  flush=True)
            return None
        if allowed and str(field) not in allowed:
            print(f"astrom checkpoint: --field {field!r} is not an obsid of "
                  f"{target}/{proposal} {instrument} ({sorted(allowed)}); "
                  f"NOT using it to identify this run's per-frame catalogs "
                  f"(keeping them all).", flush=True)
            return None
        return str(field)
    if obs is None:
        return None
    joint = obs.joint_obsids.get(instrument, ())
    if joint:
        return str(joint[0]) if len(joint) == 1 else None
    # A wildcard is not an observation number.  Returning it would send the
    # literal '*' downstream, where `_drop_foreign_obs_duplicates` builds
    # `want = {'_o*_'}` and tests it as a plain substring against the
    # stage-3 per-exposure `..._o037_crf.fits` basenames -- matching none of
    # them and dropping every catalog, which is
    # the sgrb2/sickle joint-token failure (F770W 60 -> 0) reached by another
    # door.  Unknown means None: keep everything.
    seen = tuple(o for o in obs.obsids.get(instrument, ())
                 if o != _freg.WILDCARD_OBSID)
    return str(seen[0]) if len(seen) == 1 else None


def _catalog_source_frame(fn):
    """The crf path a per-frame catalog was measured on, or None.

    Read from the table metadata rather than the filename, because the
    filename is exactly what is ambiguous here.

    HEADER-ONLY, and that is not a nicety: this runs once per candidate
    catalog before every frozen-stage checkpoint.  ``Table.read`` pulls the
    whole binary table to reach one keyword -- measured on brick F212N at
    0.60 s/file against 0.071 s for ``fits.getheader(ext=1)``, i.e. 114 s vs
    14 s for 192 catalogs, and roughly 4 core-hours per archive pass per
    stage.  ``FILENAME`` lives in the ext-1 header, so the rows are never
    needed.  ``.ecsv`` has no such split and falls back to the full read.

    A catalog a killed job left zero-length is the routine failure here.
    Measured, because the obvious guess is wrong: a zero-length ``.fits``
    raises ``OSError`` from ``fits.getheader`` and never reaches ``Table.read``
    at all, and a zero-length ``.ecsv`` -- which does -- raises
    ``InconsistentTableError``, a ``ValueError`` subclass already covered.  An
    earlier version of this docstring had it the other way round and named
    ``IORegistryError``, which is unreachable from here.  The caller treats
    "unreadable" as KEEP.

    The body lives in ``perframe_write_guard.recorded_source_exposure``.  It
    used to be duplicated there character for character, one copy per door --
    this one reads the stamp to decide whose catalog a file IS, the guard reads
    it to decide whose catalog it is about to replace, and two copies of one
    measurement drift.  Importing is safe in this direction:
    ``perframe_write_guard`` imports ``os`` and ``re`` only.
    """
    return recorded_source_exposure(fn)


def _newest_of(tokened, untokened):
    """The most recently WRITTEN of two spellings of one exposure, or None.

    Returns ``(mtime, filename)`` -- the mtime the decision was made on, so the
    caller can report it without re-stat'ing a file that may have been removed
    in between.

    Returns None when any candidate's mtime cannot be read, and when the two
    sides are written at the same second -- both mean "the file system cannot
    separate these", and the caller then keeps its previous, name-based
    preference rather than picking arbitrarily.  A caller passing bare
    basenames (the unit tests) always lands here.

    ``os.stat`` is the only failure mode that matters: a file the glob listed
    and something removed between the glob and this call.  Catching
    ``OSError`` covers both that and an unreadable directory.
    """
    def _mtime(fn):
        try:
            return os.path.getmtime(fn)
        except OSError:
            return None
    t_times = [_mtime(f) for f in tokened]
    u_times = [_mtime(f) for f in untokened]
    if any(t is None for t in t_times + u_times):
        return None
    t_best = max(zip(t_times, tokened))
    u_best = max(zip(u_times, untokened))
    if u_best[0] > t_best[0]:
        return u_best
    if t_best[0] > u_best[0]:
        return t_best
    return None          # same second -> not separable; caller decides


def _drop_foreign_obs_duplicates(fns, obs_token, filt, merge_label, module,
                                 target, target_obs=None):
    """Drop per-frame catalogs belonging to a DIFFERENT observation/proposal.

    The checkpoint's glob is ``{filt}_*visit*_vgroup*_exp*`` -- the ``*`` after
    the filter swallows the detector AND the per-observation token, so a run of
    gc2211/o023 also matches ``f200w_nrcb1_o046_visit001_...`` and
    ``f200w_nrcb1_visit001_...``.  Those are different exposures of a different
    observation (or the same exposures under the pre-token name), but
    ``exposure_key`` carries no obs/proposal, and gc2211's five observations all
    use VISIT=001 with the same ``(vgroup, exp)`` tuples -- so they land on one
    key and ``build_visit_consensus`` raises ``DuplicateExposureError`` (issue
    #259).  Measured on the real trees: gc2211 F200W 592 files -> 192 keys,
    every key duplicated 2-5x; F277W 196 -> 48; ngc6334 F090W 180 -> 120, where
    the second copy is the SAME 6778 exposures under their pre-token name.

    ``obs_token`` here is the token the per-frame WRITER
    (``crowdsource_catalogs_long.obs_token``) emits, not the one the consensus
    catalog is named with.  Only a token that was written can be matched; see
    the call site for what filtering on the consensus token instead costs.

    Whether a pre-token basename is ambiguous depends on the FILTER, so the
    registry decides (``filter_observation_count``):

    - **more than one observation images this filter** -- an untokened basename
      could be any of them, so keep only the basenames carrying this run's
      token.  gc2211 F200W is this case: the untokened copies are a different
      observation's exposures.
    - **exactly one observation images it** -- an UNTOKENED catalog in the
      directory is this run's whatever its name, so keep both spellings and drop
      an untokened file only where the same exposure is also present under a
      tokened name.  ngc6334 F090W is this case, and its nrca detectors exist
      ONLY under the pre-token name; discarding them would build a consensus
      from nrcb alone and PASS, which is worse than the duplicate it avoids.
      Where BOTH spellings of one exposure exist, the copy written last is the
      one kept: the token is a fact about the name and does not say which
      product is current (issue #391).
      A catalog that SPELLS a different observation is still dropped here: the
      registry's count is what this branch cannot trust (0 for an unregistered
      field, and 1 for a wildcard obsid list wherever ``fields.py`` still reads
      ``('*',)`` as one observation -- both of which program 10678's
      gc-treasury returns while 139 tiles share one tree), and stripping the
      token to compare identities would collapse tile 001's and tile 002's
      copies of the same ``(visit, vgroup, exp)`` onto one key and keep tile
      001's.  Only applied when this run writes a token of its own.  The
      shared branch above drops a differing token too, so a registry that
      counts the wildcard as several (``fields.WILDCARD_OBSERVATION_COUNT``)
      reaches the same outcome by the other route.

    This narrows the checkpoint's input to one observation, which is what the
    visit consensus is defined over.  A field deliberately pooling two
    observations into one consensus would be narrowed too, so the drop is
    printed and ``DuplicateExposureError`` is kept as the backstop.
    """
    from jwst_gc_pipeline.fields import filter_observation_count
    token = str(obs_token or '').lstrip('_')
    n_obs = filter_observation_count(target, filt)
    # n_obs == 0 means the registry could not answer (unregistered field, or no
    # target threaded).  Treat that as NOT shared: keeping both UNTOKENED
    # spellings risks a DuplicateExposureError, which is loud and recoverable,
    # while dropping them risks a consensus quietly built from half the
    # detectors.  A name that SPELLS a foreign observation is dropped either
    # way -- both branches do it, which is what keeps 10678's 139 tiles apart
    # whatever the registry answers (0 unregistered, 1 where a wildcard obsid
    # list reads as one observation, several where it reads as
    # `fields.WILDCARD_OBSERVATION_COUNT`).
    shared = n_obs > 1
    drop = []
    foreign_token = []
    want = None
    # Exposures whose two spellings were separated by mtime, and the copy kept.
    # The exclusion line below names only what was DROPPED, and on a mixed
    # outcome that reads the same either way; this is what makes the tie-break
    # visible in the job output where it happened.
    recency_kept = []
    if shared:
        # More than one observation of this field images this filter, so a
        # pre-token basename cannot say which one wrote it FROM ITS NAME.
        #
        # It can say so from its CONTENTS.  Every per-frame catalog records the
        # crf it was measured on in `meta['FILENAME']`, and that path carries
        # the observation (`..._destreak_o005_crf.fits`).  The per-frame writer
        # emits a token for 2211/7213/6778 only, so on cloudef this run's token
        # and the foreign catalogs' were BOTH empty, the comparison was
        # `'' != ''`, and all 24 F360M catalogs were kept -- 8 of them
        # observation 005's frames, which is how the aliasing offsets rows in
        # issue #298 were produced.  Matching on the name cannot fix that
        # without also dropping every legacy catalog on disk and emptying the
        # input.  Read the provenance instead.
        #
        # FAIL-SAFE: a catalog whose provenance cannot be read is KEPT, with a
        # line saying so.  Dropping real exposures builds a consensus from half
        # the detectors and PASSES, which is worse than the duplicate it avoids
        # -- the same reasoning as the single-observation branch below.
        #
        # `target_obs` must be THIS run's observation and nothing else.  When
        # it is unknown the filter does not guess: `want` stays None and every
        # provenance-readable catalog is kept, exactly as before this branch
        # existed.  Guessing would mean picking `obsids[0]` from the registry,
        # and on cloudef that is '002' -- so an o005 run would discard its own
        # 8 frames and build the consensus from the other observation's.  The
        # resolution lives in `_resolved_obsid`, which returns None rather than
        # choose.
        # A JOINT obsid is a SET of observations, not a string.  sgrb2's MIRI
        # is registered `002-998` and sickle's `001-002`, and `_resolved_obsid`
        # hands the joint token straight through -- but no crf is ever named
        # `_o002-998_`; the real names are `_o002_` and `_o998_`.  Tested as a
        # single substring, `want` matched nothing and every file was dropped:
        # sgrb2 F770W 60 -> 0, sickle F770W 60 -> 0, silent at m2 and
        # AstrometryRegressionError at m5, on release-path fields.  That is the
        # exact failure the comment above records for the consensus-token
        # variant, reached through a different door.  Decompose and test
        # MEMBERSHIP.
        # The joint spelling itself is kept in the set as well: `_SRC_OBS_RE`
        # accepts `_o002-998_`, so if a product ever IS named that way it
        # must not be read as foreign to the very run it belongs to.
        want = ({f"_o{str(target_obs)}_"}
                | {f"_o{p}_" for p in str(target_obs).split('-') if p}
                if target_obs else None)

        def _identity(base):
            m = _OBS_TOKEN_RE.search(base)
            if m:
                base = base.replace('_' + m.group(1), '', 1)
            return re.sub(r'_chunk\d+of\d+', '', base)

        tokened_ids = {_identity(os.path.basename(f)) for f in fns
                       if _OBS_TOKEN_RE.search(os.path.basename(f))}
        unreadable = []
        for fn in fns:
            base = os.path.basename(fn)
            m = _OBS_TOKEN_RE.search(base)
            if m:
                if m.group(1) != token:
                    drop.append(fn)
                continue
            src = _catalog_source_frame(fn)
            if src is not None:
                # The source must NAME an observation before it can name a
                # foreign one.  `want not in basename(src)` treated "this path
                # does not spell an observation at all" identically to "it
                # spells a different one" -- fail-CLOSED, inside the one branch
                # whose stated design is that an unidentifiable catalog is
                # KEPT.  A source that is not a crf (`..._cal.fits`) emptied
                # the whole input, and at m1/m12/m2 `if not fns:` only prints
                # and returns, so the checkpoint would have silently ceased to
                # exist.  All 8 fields surveyed carry `_oNNN_` today; this is
                # one non-crf source name away from biting.
                m_src = _SRC_OBS_RE.search(os.path.basename(src))
                if want and m_src:
                    if m_src.group(0) not in want:
                        drop.append(fn)
                    elif token and _identity(base) in tokened_ids:
                        # THIS run's own exposure, under the PRE-TOKEN name,
                        # while a tokened copy of the same identity is also on
                        # disk.  Both are the same frame, so keeping both is
                        # the DuplicateExposureError of #259 by another route:
                        # the provenance check answers "whose is it", not "is
                        # it redundant", and only the unreadable-provenance
                        # branch below asked the second question.
                        #
                        # This is what emptied every gc2211 m2 record.  o050's
                        # F200W kept 84 files -- 48 tokened plus 36 pre-token
                        # copies of the same exposures, each provenance-checked
                        # and correctly identified as o050's own -- so the
                        # consensus saw 36 identities twice, refused to build,
                        # recorded 0 exposures, and the run still exited 0
                        # (#350).
                        drop.append(fn)
                    continue
                if want:
                    unreadable.append(fn)
                continue
            # Provenance unreadable.  If a TOKENED copy of the same exposure
            # exists, this one is redundant whatever it is -- drop it, which is
            # also the pre-token behaviour and what keeps issue #259's
            # DuplicateExposureError from returning.  Only a file with no
            # tokened counterpart is kept, because dropping it could remove a
            # real exposure and build a consensus from half the detectors.
            if token and _identity(base) in tokened_ids:
                drop.append(fn)
            else:
                # This run writes no token, or there is no tokened copy of
                # this exposure: keep.  In either case the file may well be
                # THIS run's own output under the pre-token name, and dropping
                # it builds a consensus from half the detectors.
                unreadable.append(fn)
        if unreadable:
            print(f"astrom checkpoint [{merge_label}] {filt}/{module}: "
                  f"{len(unreadable)} untokened per-frame catalog(s) carry no "
                  f"usable source-frame provenance; KEEPING them.  If this "
                  f"directory holds more than one observation they may belong "
                  f"to another one (issue #298) -- re-catalog to get the "
                  f"observation token in the filename.", flush=True)
    else:
        # Exactly one observation images this filter, so every catalog here is
        # this run's whatever its name.  Discarding the untokened ones would
        # throw away real exposures -- ngc6334 F090W's nrca detectors exist ONLY
        # under the pre-token name, and dropping them would build a consensus
        # from nrcb alone and PASS, which is worse than the duplicate it avoids.
        # Keep both spellings, keeping the copy of any exposure that was
        # written LAST where both exist, so the same exposure is still never
        # counted twice and a stale copy does not shadow a re-catalogued one
        # (issue #391).
        # Compare on an identity with BOTH the token and the chunk suffix
        # removed.  The checkpoint collapses `_chunk\d+of\d+` itself further
        # down, so `..._m2_chunk00of02_...` and `..._m2_...` land on one
        # exposure_key; comparing raw basenames would keep both and reach
        # DuplicateExposureError by a different route.
        def _identity(base):
            m = _OBS_TOKEN_RE.search(base)
            if m:
                base = base.replace('_' + m.group(1), '', 1)
            return re.sub(r'_chunk\d+of\d+', '', base)

        # A name that SPELLS a different observation is foreign whatever the
        # registry's count says -- and the count is exactly what cannot be
        # trusted here.  `filter_observation_count` returns 0 for an
        # unregistered field, and 1 for a field whose obsids are a wildcard
        # wherever `('*',)` still reads as one observation, so program 10678's
        # gc-treasury lands in THIS branch with 139 tiles in one tree.  The
        # identity above strips the token, so tile 001's and tile 002's
        # `_o001`/`_o002` copies of `visit001_vgroup10678001_exp00001` collapse
        # onto one identity and `sorted(group)[0]` keeps o001 -- tile 002's m2
        # visit consensus built from tile 001's exposures, at the CORRECTING
        # stage: m2 rewrites the per-proposal table of per-frame astrometric
        # offsets, renames the mosaics those offsets were measured on to
        # `*_im0_badastrom.fits` so nothing downstream reads them, and stops
        # the run for regeneration.  So the tile is "corrected" by the
        # inter-tile separation.
        #
        # Drop the differing tokens FIRST, and only when this run writes a
        # token of its own: with `token == ''` there is nothing to compare
        # against, and a tokened file may well be this run's own output from a
        # code version that stamped one.  Untokened files are still kept --
        # an untokened name leaves the observation open, and the branch's
        # fail-safe exists for exactly that (ngc6334 F090W nrca exists ONLY
        # under the pre-token name).
        if token:
            for fn in fns:
                m = _OBS_TOKEN_RE.search(os.path.basename(fn))
                if m and m.group(1) != token:
                    foreign_token.append(fn)
        if foreign_token:
            drop.extend(foreign_token)
            foreign_set = set(foreign_token)
            fns_local = [fn for fn in fns if fn not in foreign_set]
        else:
            fns_local = fns

        tokened = {}
        untokened = {}
        for fn in fns_local:
            base = os.path.basename(fn)
            m = _OBS_TOKEN_RE.search(base)
            (tokened if m else untokened).setdefault(_identity(base), []).append(fn)
        for ident, group in untokened.items():
            group = sorted(group)
            if ident in tokened:
                # Both spellings of the SAME exposure are on disk, so one of
                # them is redundant -- but "tokened" is a fact about the NAME,
                # and the name says nothing about which copy is CURRENT.
                # cloudef_controlfield F360M holds eight `_o005_` nrcblong
                # catalogs recovered from a 2026-06 quarantine beside the same
                # eight exposures re-catalogued on 2026-08-22, and the June
                # copies -- 44,148-44,760 rows against 48,666-49,135, about 10%
                # short -- won every time, so F360M's visit consensus paired a
                # June nrcblong against a same-day nrcalong (issue #391).
                # Prefer the copy written LAST.
                #
                # Only when both mtimes can be read: a caller passing bare
                # basenames (every unit test here does) gets the previous
                # tokened-wins behaviour, and so does a tie.
                newest = _newest_of(tokened[ident], group)
                keep = None if newest is None else newest[1]
                if newest is not None:
                    recency_kept.append(newest)
                if keep is None or keep in tokened[ident]:
                    drop.extend(group)
                else:
                    drop.extend(tokened[ident])
                    drop.extend([f for f in group if f != keep])
                    tokened[ident] = [keep]
            else:
                # Same exposure written twice under the same spelling can only
                # differ by chunking; keep one.
                drop.extend(group[1:])
        for ident, group in tokened.items():
            group = sorted(group)
            # Two DIFFERENT tokens on a filter only one observation images (or
            # the same exposure chunked and unchunked) still collide on
            # exposure_key.  Keep one.
            drop.extend(group[1:])
    if drop:
        foreign = sorted({(_OBS_TOKEN_RE.search(os.path.basename(f)).group(1)
                           if _OBS_TOKEN_RE.search(os.path.basename(f))
                           else '<untokened>') for f in drop})
        # Say WHAT WAS DEMANDED and how much of the input it cost.  The line
        # used to name only the filename token, so the loudest failure -- every
        # catalog dropped -- was silent about its own cause: an operator saw
        # "excluded 60 ... (['<untokened>'])" with no way to tell that `want`
        # was a joint token that can never appear in a crf name.  The
        # unreadable-provenance KEEP path already prints a specific message;
        # this is the same courtesy on the path that actually removes data.
        demanded = (f"; this run demanded {sorted(want)}"
                    if shared and want else "")
        if shared:
            why = ("this run is "
                   f"{('_' + token) if token else '<untokened>'}, and the "
                   "obs-blind glob matches every observation in the directory")
            noun = "foreign-observation"
        elif foreign_token:
            # The registry says ONE observation images this filter and the
            # names on disk say otherwise; the names win.  Say which count was
            # disbelieved, because a wrong `--field` reaches this same line.
            why = (f"the registry counts {n_obs} observation(s) of {target} "
                   f"imaging {filt}; these names spell an observation other "
                   f"than this run's (_{token})")
            noun = ("foreign-observation" if len(drop) == len(foreign_token)
                    else "foreign-observation/duplicate")
        else:
            why = (f"{filt} is imaged by ONE observation of {target}, so these "
                   "are the same exposures under their pre-token name")
            noun = "duplicate"
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: excluded "
              f"{len(drop)} of {len(fns)} {noun} per-frame catalog(s) "
              f"({foreign}){demanded} -- {why}", flush=True)
        if (shared or foreign_token) and len(drop) == len(fns):
            print(f"astrom checkpoint [{merge_label}] {filt}/{module}: that is "
                  f"EVERY catalog.  A frozen-stage gate with no inputs is a "
                  f"silently disabled gate, not a pass -- check that "
                  f"--field/target_obs names an observation these frames were "
                  f"actually taken in.", flush=True)
    if recency_kept:
        # Name the spelling that WON, not only the one that lost.  The
        # exclusion line above lists the tokens of what was DROPPED, which
        # separates the two outcomes only while every exposure goes the same
        # way: a call where some exposures resolve to the tokened copy and some
        # to the pre-token one prints both tokens and says nothing about which
        # went which way, and the abstentions (unreadable or equal mtime) print
        # a token too while no tie-break happened at all.  So say how many
        # exposures the mtime actually separated, which spelling won them, and
        # the timestamp the decision was read from -- reported from the value
        # `_newest_of` compared, so nothing is re-stat'ed (issue #391).
        import time as _time
        n_tokened = sum(1 for _, f in recency_kept
                        if _OBS_TOKEN_RE.search(os.path.basename(f)))
        n_pretoken = len(recency_kept) - n_tokened
        newest_mtime, newest_fn = max(recency_kept)
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: "
              f"{len(recency_kept)} exposure(s) present under BOTH spellings; "
              f"kept the copy written LAST -- {n_tokened} tokened, "
              f"{n_pretoken} pre-token.  Newest kept: "
              f"{os.path.basename(newest_fn)} "
              f"({_time.strftime('%Y-%m-%d', _time.localtime(newest_mtime))})",
              flush=True)
    drop = set(drop)
    return [fn for fn in fns if fn not in drop]


def _is_whole_consensus_shift(c):
    """Is this the tie of the whole visit consensus to the reference catalog?

    Keyed on the ``source`` string the checkpoint writes
    (``astrometry_checkpoint.REFERENCE_TIE_SOURCE_SUFFIX``), not on
    ``exposure is None``: a correction assembled without those keys at all
    would read as None too, so a fixture or a future caller that omits them
    would silently become un-floorable.
    """
    from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
        REFERENCE_TIE_SOURCE_SUFFIX)
    # `in`, not `endswith`: w51's live table carries three rows reading
    # 'm2 consensus->reference (cross-band tied-F210M, contrast>2900)'.  No code
    # at this head writes that parenthetical, so an endswith test fails OPEN on
    # it -- silently reinstating the floor over an absolute frame tie.
    return REFERENCE_TIE_SOURCE_SUFFIX in str(c.get('source', ''))


def _floor_actionable_corrections(corrections, floor_mas, label):
    """Corrections whose on-sky magnitude ``hypot(dra_onsky_mas, ddec_onsky_mas)``
    is at least ``floor_mas`` -- plus the consensus-to-reference tie regardless.

    The floor exists for ONE class of residual: a per-detector distortion term
    (instrument aperture model, velocity aberration) that the module-locked
    offsets table has no way to express, so applying its detector mean is what
    the previous cycle already did and the loop never converges.  That argument
    is about the SHAPE of the residual, not its size.

    It does not reach the tie of the whole visit consensus to the reference
    catalog: that is one rigid shift of every exposure together, which the table
    expresses exactly.  Flooring it would let an absolute frame error up to
    ``floor_mas`` through with nothing downstream to catch it -- a common-mode
    shift moves every band equally, so the m7 cross-band gate sees agreement,
    and the ~100 mas gross gate is two orders of magnitude away.  So the
    reference tie is always actionable, and only per-exposure residuals are
    floored.

    Reads the magnitude LOUDLY: a ``c.get(key, 0.0)`` default would read
    magnitude 0 for any correction missing ``dra_onsky_mas`` / ``ddec_onsky_mas``,
    so EVERY such correction is silently "sub-floor", ``actionable`` is empty, and
    the checkpoint PASSes applying nothing -- a real misalignment shipped as clean.
    A ``nan`` magnitude reaches the same place by a different door: ``nan >= floor``
    is False, so a non-finite correction is also silently dropped.  Raise
    ``ValueError`` naming the count and first offender for either an absent/None or
    a non-finite on-sky magnitude, rather than let an unreadable value decide the
    gate.
    """
    def _unreadable(c):
        dra, ddec = c.get('dra_onsky_mas'), c.get('ddec_onsky_mas')
        if dra is None or ddec is None:
            return True
        return not (np.isfinite(dra) and np.isfinite(ddec))
    bad = [c for c in corrections if _unreadable(c)]
    if bad:
        raise ValueError(
            f"astrom checkpoint [{label}: {len(bad)}/{len(corrections)} "
            f"correction(s) have no readable dra_onsky_mas/ddec_onsky_mas "
            f"magnitude (absent, None, or non-finite), so the "
            f"ASTROM_M2_CORRECTION_FLOOR_MAS filter cannot tell them from "
            f"sub-floor and would apply nothing. First offender: {bad[0]}")
    return [c for c in corrections
            if _is_whole_consensus_shift(c)
            or np.hypot(c['dra_onsky_mas'], c['ddec_onsky_mas']) >= floor_mas]


#: Key in the run's shared ``astrom_refcat_cache`` dict under which
#: ``_run_astrometry_stage_checkpoint`` keeps the FROZEN-stage records it has
#: already measured, keyed by ``_checkpoint_input_signature``.
_FROZEN_STAGE_RECORDS_KEY = 'frozen_stage_records'


def _checkpoint_input_signature(merge_label, filt, fns):
    """What can differ between two frozen-stage checkpoint calls of one run:
    the stage, the filter, and the exact per-frame catalogs (path, mtime_ns,
    size).  A catalog rewritten in between changes the signature."""
    files = []
    for fn in fns:
        st = os.stat(fn)
        files.append((os.path.abspath(fn), st.st_mtime_ns, st.st_size))
    return (str(merge_label), str(filt).upper(), tuple(files))


def _measure_stage_checkpoint(fns, merge_label, module, filt, cut_bp, basepath,
                              options, refcat_cache, context, obs_token,
                              warn_only):
    """Read the per-frame catalogs ``fns`` and run the visit checkpoint on them.

    The measuring half of ``_run_astrometry_stage_checkpoint``, which acts on
    the verdict.  Returns the record, or None when ``warn_only`` demoted an
    ``AstrometryRegressionError`` (there is no record to act on).
    """
    import re as _re
    from astropy.table import vstack as _vstack
    from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
        AstrometryRegressionError, attach_bulk_prior, resolve_tie_reference,
        run_visit_checkpoint)

    _chunk_re = _re.compile(r'_chunk\d+of\d+')
    groups = {}
    for fn in fns:
        groups.setdefault(_chunk_re.sub('', fn), []).append(fn)
    tables = []
    for key, chunk_fns in sorted(groups.items()):
        subs = [Table.read(f) for f in sorted(chunk_fns)]
        tables.append(subs[0] if len(subs) == 1
                      else _vstack(subs, metadata_conflicts='silent'))

    if 'refcat' not in refcat_cache:
        refcat_cache['refcat'] = _astrom_checkpoint_refcat(
            basepath, field=getattr(options, 'field', None),
            proposal_id=getattr(options, 'proposal_id', None))
    refcat = refcat_cache['refcat']
    # Only m2 may fall back to the Gaia-only seed refcat (#1167).  The result
    # is cached under its own key: 'refcat' stays exactly what every other
    # stage and the m7 cross-filter checkpoint (which shares this dict) read,
    # so none of them inherits the Gaia reference (#1201 review).
    if refcat is None and merge_label == 'm2':
        if 'refcat_m2_gaia' not in refcat_cache:
            refcat_cache['refcat_m2_gaia'] = _astrom_checkpoint_refcat(
                basepath, field=getattr(options, 'field', None),
                proposal_id=getattr(options, 'proposal_id', None),
                gaia_fallback=True)
        refcat = refcat_cache['refcat_m2_gaia']

    # gc-treasury (10678) and any other field with
    # `alignment_config.tie_through_reference_filter` ties every filter OTHER
    # than its `reference_filter` (F212N) to the reference filter's OWN JWST
    # consensus catalog instead of straight to VIRAC2 -- so a refused VIRAC2
    # tie in one band cannot leave two bands of the same field apart on the
    # sky (o063: F212N refused, F480M applied its own VIRAC2 bulk, 226 mas
    # apart).  Resolved into a LOCAL variable, never written back into
    # `refcat_cache`: that dict is shared with the m7 cross-filter checkpoint
    # below, whose anchor tie must stay against the real VIRAC2 refcat.
    # Raises `ReferenceFilterNotSettledError` (uncaught here, by design) when
    # the field is opted in but the reference filter's own tie has not
    # settled yet -- this must never fall back to VIRAC2 silently.
    tie_refcat = resolve_tie_reference(
        refcat, cut_bp, getattr(options, 'proposal_id', None),
        getattr(options, 'field', None), filt, obs_token=obs_token)
    # A hand-recorded bulk prior (alignment_config.bulk_prior_mas, issue #819)
    # rides on the local reference dict; no field carries one by default.
    tie_refcat = attach_bulk_prior(
        tie_refcat, getattr(options, 'proposal_id', None),
        getattr(options, 'field', None), filt)

    # Saturated stars have no per-frame daophot row; their repeatable satstar
    # fits join the reference-tie consensus (#957).  At a frozen stage
    # run_visit_checkpoint uses them only when the m2 record did.
    # ASTROM_SATSTAR_CONSENSUS=0 turns that off (for comparing against a record
    # made before it existed).
    satstars = None
    if os.environ.get('ASTROM_SATSTAR_CONSENSUS', '1') != '0':
        from jwst_gc_pipeline.photometry.satstar_consensus import (
            load_exposure_satstars)
        satstars = load_exposure_satstars(tables, merge_label)
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: satstar "
              f"catalogs for {len(satstars)} of {len(tables)} exposure(s)",
              flush=True)

    try:
        record = run_visit_checkpoint(
            tables, merge_label, refcat=tie_refcat, filtername=filt,
            satstars_by_exposure=satstars,
            # JWST-resolved binaries/groups out of the dense reference (#957);
            # opt-in with ASTROM_REFERENCE_BLENDS=1 at m2.  A frozen stage
            # follows its m2 record regardless.
            exclude_reference_blends=(
                os.environ.get('ASTROM_REFERENCE_BLENDS', '0') == '1'),
            basepath=cut_bp, context=context or f"{filt}/{module}",
            target=getattr(options, 'target', None),
            # ngc6334's two proposals and cloudef's two obsids share a target
            # directory AND a filter list, so the per-filter consensus catalog
            # this writes needs the same disambiguator every other per-obs
            # product carries.
            obs_token=obs_token)
    except AstrometryRegressionError:
        if warn_only:
            traceback.print_exc()
            print(f"astrom checkpoint [{merge_label}] {filt}/{module}: REGRESSION "
                  f"demoted to warning (ASTROM_CHECKPOINT_WARN_ONLY=1)", flush=True)
            return None
        raise
    return record


def _record_unverified_empty_filter(merge_label, module, filt, cut_bp,
                                    proposal_id, field, merged_path):
    """Log and record a filter whose m2 astrometry checkpoint was skipped
    because every per-frame catalog is empty.

    The checkpoint measures each exposure against the visit consensus and the
    reference catalog; with no sources there is nothing to measure, and
    ``_run_astrometry_stage_checkpoint`` has no zero-source branch.  The filter
    is therefore UNVERIFIED, not passed: the line below is loud, and the record
    sits beside the checkpoint records (``unverified_empty_<stage>_<FILTER>_
    o<field>.json``, a name no ``checkpoint_*`` reader globs) so a release audit
    can list the unverified filters.  Only reached for a pair allowlisted in
    ``alignment_config.FieldAlignment.empty_filters``.
    """
    import datetime
    import json

    from jwst_gc_pipeline.atomic_io import atomic_write
    from jwst_gc_pipeline.photometry.consensus_catalog import consensus_obs_token

    record_dir = os.path.join(cut_bp, 'astrometry_checkpoints')
    os.makedirs(record_dir, exist_ok=True)
    path = os.path.join(
        record_dir,
        f"unverified_empty_{merge_label}_{filt.upper()}"
        f"{consensus_obs_token(proposal_id, field)}.json")
    record = {
        'status': 'UNVERIFIED',
        'reason': ('every per-frame catalog has 0 sources; the pair is '
                   'allowlisted in alignment_config.FieldAlignment.empty_filters'),
        'checkpoint': 'skipped',
        'stage': merge_label,
        'proposal_id': str(proposal_id),
        'field': str(field),
        'filter': filt.upper(),
        'module': module,
        'merged_catalog': merged_path,
        'written_utc': datetime.datetime.now(datetime.timezone.utc).strftime(
            '%Y-%m-%dT%H:%M:%SZ'),
    }
    with atomic_write(path) as tmp:
        with open(tmp, 'w') as fh:
            json.dump(record, fh, indent=2)
    print(f"ASTROM CHECKPOINT [{merge_label}] UNVERIFIED: {proposal_id} "
          f"{filt.upper()}/{module} o{field}: every per-frame catalog is empty "
          f"(allowlisted), so no astrometry was measured for this filter; "
          f"record {path}", flush=True)
    return path


def _run_astrometry_stage_checkpoint(merge_label, module, filt, cut_bp, basepath,
                                     proposal_id, options, refcat_cache,
                                     context=""):
    """Visit-consensus astrometry checkpoint after each per-filter merge.

    m2 (the m12 merge): a measured misalignment (>2 mas per-exposure vs the
    visit consensus, or a multi-check-verified consensus->reference offset)
    means the im0 alignment is WRONG -- the offsets table is corrected (with
    ``ASTROM_CHECKPOINT_APPLY=1``), the im0 ``_i2d`` mosaics are stale-tagged,
    and the run STOPS (``AstrometryCorrectionRequiredError``): the catalogs
    derive from the stale crf GWCS, so continuing would propagate the error.

    m3..m6: the solution must be FROZEN -- any measured shift raises
    ``AstrometryRegressionError`` (see astrometry_checkpoint).

    Kill-switches: ``ASTROM_CHECKPOINT=0`` disables; ``ASTROM_CHECKPOINT_WARN_ONLY=1``
    demotes blocking errors to loud warnings.  Cutout runs are skipped (partial
    frames cannot form a visit consensus).
    """
    from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
        AstrometryCorrectionRequiredError, AstrometryRegressionError,
        CORRECTION_STAGES, find_i2d_for_filter, mark_i2d_stale,
        update_offsets_table)
    from jwst_gc_pipeline.photometry.consensus_catalog import consensus_obs_token
    from jwst_gc_pipeline.photometry.crowdsource_catalogs_long import (
        obs_token as _perframe_obs_token)

    if os.environ.get('ASTROM_CHECKPOINT', '1') == '0':
        return
    if getattr(options, 'cutout_region', ''):
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: SKIPPED "
              f"(cutout run; partial frames cannot form a visit consensus)",
              flush=True)
        return

    # per-frame catalogs of this (filter, stage); chunked frames vstacked.
    # Glob permissively, then ACCEPT-LIST what may sit between the exposure
    # number and the stage label -- `_exp*` alone also swallows the grouped-fit
    # variant (`_exp00001_group_m2_...`), so arches F212N pulled 96 plain + 48
    # grouped tables of the same exposures.  The two variants of one exposure sit
    # ~45 mas apart and straddle the blended consensus, so every duplicated
    # detector read 20-25 mas off and the checkpoint "corrected" pure
    # bookkeeping (all 141 arches corrections were nrca -- exactly the
    # duplicated detectors; nrcb, unduplicated, read 2-8 mas).
    #
    # Pinning `_exp[0-9]{5}` is NOT sufficient on its own: the resbgsub stages
    # are named `_exp00001_resbgsub_m5_...`, so a pinned glob matches NOTHING at
    # m5/m6/m7 and every frozen-stage gate silently becomes a no-op.  Hence the
    # explicit allow-list (empty or `resbgsub`), which also rejects the
    # `resbgsub_group` combination.
    #
    # The `*` after the filter also swallows the per-observation token, so the
    # glob is obs-BLIND: see _drop_foreign_obs_duplicates, applied below.
    #
    # Two DIFFERENT tokens, and they must not be confused:
    #
    # `_obs_token` names the consensus catalog this run WRITES.  Those files are
    # new, so `consensus_obs_token` gives every observation its own name --
    # including proposals whose per-frame writer emits nothing, which is why it
    # falls back to `_o{obsid}` unconditionally.
    #
    # `_perframe_token` is what the per-frame catalogs on disk actually SPELL,
    # and the foreign-observation filter can only match a token that was written.
    # `crowdsource_catalogs_long.obs_token` is that writer, and it returns '' for
    # every proposal except 2211/10678 (naming.MULTIOBS_PROPOSALS) and
    # 7213/6778 (ngc6334's `_j`).  Filtering on the consensus token
    # instead asks for `_o001` in a directory where the writer never emitted a
    # token, which matches nothing and empties the checkpoint's input: measured
    # on the real trees, wd1 F200W 96 -> 0, wd2 F200W 32 -> 0, cloudef F162M
    # 72 -> 0, sickle F187N 192 -> 0, silent at m2 and fatal at m3+.  For
    # gc2211 and ngc6334 -- the fields this filter exists for -- the two helpers
    # return the same string, so the drop is unchanged there (32 and 120 kept).
    _obs_token = consensus_obs_token(getattr(options, 'proposal_id', None),
                                     getattr(options, 'field', None))
    _perframe_token = _perframe_obs_token(getattr(options, 'proposal_id', None),
                                          getattr(options, 'field', None))
    base = f"{cut_bp}/{filt.upper()}/{filt.lower()}_*visit*_vgroup*_exp*"
    fns = _perframe_catalog_globs(base, merge_label)
    accept = _perframe_catalog_re(
        merge_label,
        ("_epsf" if getattr(options, "epsf", False) else "")
        + hybrid_psf_token())
    rejected = [f for f in fns if not accept.search(os.path.basename(f))]
    fns = [f for f in fns if accept.search(os.path.basename(f))]
    if rejected:
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: ignoring "
              f"{len(rejected)} non-canonical per-frame catalog(s) (e.g. "
              f"{os.path.basename(rejected[0])})", flush=True)
    # m3..m7: a frame can carry one catalog per merge label (the module pass
    # and the merged pass) plus a legacy untokened one.  The measurement is
    # MODULE-BLIND and needs one fit per frame, so keep exactly one, in a
    # fixed label order that does not depend on which block calls -- every
    # block then measures the same files and the frozen-stage reuse below
    # still applies.
    fns, _variant_counts = choose_perframe_variants(
        fns, prefer=MODULE_BLIND_LABEL_ORDER, other_labels=True)
    if _variant_counts['labelled']:
        print(perframe_variant_summary(
            _variant_counts, f"astrom checkpoint [{merge_label}] {filt}/{module}",
            'any (module-blind)'), flush=True)
    fns = _drop_foreign_obs_duplicates(fns, _perframe_token, filt, merge_label,
                                       module, getattr(options, 'target', None),
                                       target_obs=_resolved_obsid(options))
    if not fns:
        # A frozen stage with no inputs is not a pass -- it is the gate silently
        # ceasing to exist, which is how the `_group_` duplication survived so
        # long.  But "no per-frame catalogs" is only a REGRESSION when this stage
        # actually ran for this filter: sgrc/niriss F200W legitimately stops at
        # resbgsub_m6 and has no m7 products at all, and hard-stopping it would
        # be a false failure whose only escape is the global warn-only switch.
        # The merged product for THIS stage is the discriminator -- if the merge
        # produced output but no per-frame catalog matched, the inputs are wrong;
        # if there is no merge either, the stage simply did not run here.
        # ngc6334 (_j{proposal}) and the per-obs-merged proposals (10678,
        # _o{field}) tag the merged name after the module -- spell THIS run's
        # token, so another observation's merge cannot stand in for our own.
        # This glob decides whether the raise below fires, so it has to spell
        # the token the WRITER emits.  An if/else treating the two tokens as
        # mutually exclusive globs a name nothing wrote the moment a proposal
        # needs both; the glob comes back empty, and a FROZEN stage with no
        # inputs then stops raising -- the gate fails OPEN, which is the
        # outcome this whole block exists to prevent.
        _mergetok = merged_catalog_module_token(
            getattr(options, 'proposal_id', None),
            getattr(options, 'field', None))
        merged = glob.glob(f"{cut_bp}/catalogs/{filt.lower()}_{module}{_mergetok}_"
                            f"indivexp_merged*_{merge_label}_dao_basic.fits")
        msg = (f"astrom checkpoint [{merge_label}] {filt}/{module}: NO per-frame "
               f"catalogs matched ({base}_{merge_label}_daophot_basic.fits) -- "
               f"the stage checkpoint cannot run")
        if (merge_label not in ("m1", "m12", "m2") and merged
                and os.environ.get('ASTROM_ALLOW_MISSING_PERFRAME', '') != '1'
                and os.environ.get('ASTROM_CHECKPOINT_WARN_ONLY', '') != '1'):
            raise AstrometryRegressionError(
                msg + f".  The {merge_label} merge DID run for this filter "
                      f"({os.path.basename(merged[0])}), so its per-frame inputs "
                      f"are missing or misnamed -- a FROZEN stage with no inputs "
                      f"is a silently disabled gate, not a pass.  Set "
                      f"ASTROM_ALLOW_MISSING_PERFRAME=1 to demote just this "
                      f"check (ASTROM_CHECKPOINT_WARN_ONLY=1 demotes every "
                      f"checkpoint in the run).")
        if not merged and merge_label not in ("m1", "m12", "m2"):
            msg += f" (no {merge_label} merge for this filter either)"
        if merge_label in ("m1", "m12", "m2"):
            # These stages are exempt from the raise above, so a PSF-token or
            # naming mismatch here ran the checkpoint on zero frames with one
            # quiet line (the o067 `_hybpsf` mismatch surfaced only at m3,
            # #1126).  Say so loudly.
            print(f"WARNING: {msg}; skipped.  This checkpoint verified NOTHING "
                  f"for {filt}/{module}.  If per-frame {merge_label} catalogs "
                  f"exist, their names do not match this run's PSF token "
                  f"({'_epsf' if getattr(options, 'epsf', False) else ''}"
                  f"{hybrid_psf_token()!s} expected) or observation token.",
                  flush=True)
            return
        print(msg + "; skipped", flush=True)
        return
    fns = _drop_module_level_duplicates(fns, filt, merge_label, module)
    warn_only = os.environ.get('ASTROM_CHECKPOINT_WARN_ONLY', '') == '1'

    # The input set above is MODULE-blind: the glob spans every detector of
    # the filter, so the nrca, nrcb and merged blocks of one run hand this
    # function the same per-frame catalogs.  At a FROZEN stage nothing else
    # the measurement reads changes between those calls either -- its
    # baseline is the m2 record and consensus, which only a correcting stage
    # writes -- so the second and third measurements repeat the first.  The
    # sgrb2 m7 finalize (2026-10) spent ~29 min per block on it, 15.5 h of
    # its 72 h wall, two thirds of that on repeats.  Reuse the record
    # measured on the identical inputs instead; the verdict handling below
    # still runs for every module.  A CORRECTING stage always re-measures.
    # ASTROM_CHECKPOINT_REUSE=0 re-measures every call.
    signature = None
    if (merge_label not in CORRECTION_STAGES
            and os.environ.get('ASTROM_CHECKPOINT_REUSE', '1') != '0'):
        signature = _checkpoint_input_signature(merge_label, filt, fns)
    frozen_records = refcat_cache.setdefault(_FROZEN_STAGE_RECORDS_KEY, {})
    if signature is not None and signature in frozen_records:
        record = copy.deepcopy(frozen_records[signature])
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: REUSING the "
              f"record measured earlier in this run on the same {len(fns)} "
              f"per-frame catalog(s) ({record.get('context')}): "
              f"{record.get('record_path')}", flush=True)
    else:
        record = _measure_stage_checkpoint(
            fns, merge_label, module, filt, cut_bp, basepath, options,
            refcat_cache, context, _obs_token, warn_only)
        if record is None:
            return
        if signature is not None:
            frozen_records[signature] = copy.deepcopy(record)

    # A record can FAIL without implying a correction, and the corrections
    # check alone read that as a pass.  `duplicate_exposure` is the case:
    # build_visit_consensus refuses, the visit is recorded with
    # error_kind='duplicate_exposure' and appended to `failures`,
    # `_checkpoint_passed` returns False -- and then this printed "PASS (no
    # correction implied)" and returned, because nothing was measured so
    # nothing could be corrected.
    #
    # Every gc2211 observation ran that way: m2 recorded ZERO exposures with
    # passed=False, the m12 finalize exited 0, the retie loop declared
    # convergence, and the frozen m3 check failed for want of a baseline that
    # was never written (#350).  An entire field's astrometry gate was skipped
    # and the loop certified it.
    # Two different things make `passed` False, and they must not be merged:
    #
    #   failures non-empty  -> the gate could NOT RUN.  Malformed inputs
    #       (duplicate_exposure); nothing was measured, so nothing was checked.
    #       This is what this branch exists for.
    #
    #   failures empty, but the record carries unverified_blocking -> the gate
    #       RAN and REFUSED.  A measured-and-refused item (#312/#341): a gross
    #       consensus->reference tie, a module-antisymmetric alias.  It already
    #       has its own message at the writer, its own escape hatch
    #       (ALLOW_UNVERIFIED_ASTROM_CHECKPOINT=1 -- the module constant
    #       `ALLOW_UNVERIFIED_ENV`, which makes _checkpoint_passed return
    #       True so this never sees it) and its own issue.
    #
    # Reporting the second as "0 failure(s); the gate did NOT run" is false on
    # both counts, and 14 live m2 records already have exactly that shape
    # (cloudc F410M, cloudef F480M, gc2211 F200W_o023, ...).  Whether an
    # unverified-blocking item should stop the run is a separate decision from
    # this one; here it is reported as what it is and left to the existing
    # advisory.
    _failures = record.get('failures') or []
    _blocking = record.get('unverified_blocking') or []
    if _failures:
        msg = (f"astrom checkpoint [{merge_label}] {filt}/{module}: FAILED -- "
               f"{len(_failures)} failure(s); the gate did NOT run.\n"
               + "\n".join(f"  {f}" for f in _failures[:8])
               + ("\n  ..." if len(_failures) > 8 else "")
               + f"\n  record: {record.get('record_path')}")
        # The SECOND enforcement point.  `run_visit_checkpoint` already decided
        # whether a frozen-stage failure stops here or at the release
        # (ASTROM_CHECKPOINT_ENFORCE, #442) -- and then this re-raised on the
        # same `failures` list regardless, so the deferral had no effect on the
        # chain: sickle m3 and cloudef m3 both printed "the release gate refuses
        # this field" and then died anyway (2026-08-19).  Honour the same
        # policy here, for the same stages.
        #
        # A CORRECTING stage still raises: m2's stop is what sends the field
        # back for regeneration, and nothing downstream can do that for it.
        from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
            AstrometryCheckpointFailedError, CHECKPOINT_ENFORCE_ENV,
            ENFORCE_AT_RELEASE, ENFORCE_AT_STAGE, frozen_failure_is_deferred)
        if warn_only:
            print(msg + "  (ASTROM_CHECKPOINT_WARN_ONLY=1 -- continuing)",
                  flush=True)
        elif frozen_failure_is_deferred(merge_label):
            print(msg + f"\n  {CHECKPOINT_ENFORCE_ENV}={ENFORCE_AT_RELEASE} "
                        f"(the default): recorded with passed=false, the chain "
                        f"CONTINUES, and the release gate refuses this field "
                        f"(scripts/release/check_astrometry_checkpoints.py).  "
                        f"Set {CHECKPOINT_ENFORCE_ENV}={ENFORCE_AT_STAGE} to "
                        f"stop here instead.", flush=True)
        else:
            raise AstrometryCheckpointFailedError(msg)
    elif record.get('passed') is False and _blocking:
        # Name the hatch from the constant the reader ACTUALLY consults.  This
        # line used to spell it `ALLOW_UNVERIFIED_ASTROM=1`, which nothing in
        # the tree reads: an operator who set it saw no change and reached for
        # ASTROM_CHECKPOINT_WARN_ONLY=1 instead, which demotes EVERY blocking
        # failure rather than this one item (issue #400 item 1).
        from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
            ALLOW_UNVERIFIED_ENV)
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: NOT A PASS "
              f"-- {len(_blocking)} item(s) were MEASURED and REFUSED (the gate "
              f"ran).  See the checkpoint's own report above; "
              f"{ALLOW_UNVERIFIED_ENV}=1 proceeds.\n"
              + "\n".join(f"  {b}" for b in _blocking[:4])
              + ("\n  ..." if len(_blocking) > 4 else "")
              + f"\n  record: {record.get('record_path')}", flush=True)
    elif record.get('passed') is False:
        # passed=False with NEITHER list populated: the record cannot say what
        # happened, which is the fail-open shape this PR is about.
        msg = (f"astrom checkpoint [{merge_label}] {filt}/{module}: FAILED -- "
               f"the record reports passed=False with no failures and no "
               f"blocking items, so it cannot say what was checked.\n"
               f"  record: {record.get('record_path')}")
        from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
            AstrometryCheckpointFailedError, CHECKPOINT_ENFORCE_ENV,
            ENFORCE_AT_RELEASE, frozen_failure_is_deferred)
        if warn_only:
            print(msg + "  (ASTROM_CHECKPOINT_WARN_ONLY=1 -- continuing)",
                  flush=True)
        elif frozen_failure_is_deferred(merge_label):
            # Same policy as above: a record that cannot say what happened is
            # still a passed=false record, and the release gate reads it.
            print(msg + f"\n  {CHECKPOINT_ENFORCE_ENV}={ENFORCE_AT_RELEASE} "
                        f"(the default): the chain CONTINUES and the release "
                        f"gate refuses this field.", flush=True)
        else:
            raise AstrometryCheckpointFailedError(msg)

    corrections = record.get('corrections') or []

    # Whether this checkpoint PASSED is a property of the RECORD.  Both of the
    # early-return announcements below read the `corrections` list instead --
    # one for being empty, one for holding only sub-floor residuals -- and
    # neither length is a verdict.  Every branch above that lets the run
    # CONTINUE after declining to pass (the measured-and-refused one, a
    # `warn_only` demotion, a `frozen_failure_is_deferred` deferral) falls
    # through to them, so both announced a PASS on records that had just been
    # refused, and that PASS was the last word in the log.
    #
    # gc-treasury o135, m12 finalize 41922332 (2026-09-13) printed BOTH, three
    # times each -- F212N on nrca/nrcb/merged and F480M on nrca/nrcb/merged:
    #
    #   ASTROM CHECKPOINT [m2]: NOT A PASS -- 1 item(s) were MEASURED and
    #     refused ... consensus->reference offset 62.45 mas
    #   astrom checkpoint [m2] F212N/merged: NOT A PASS -- 1 item(s) ...
    #   astrom checkpoint [m2] F212N/merged: PASS (no correction implied)
    #
    #   ... F480M ... consensus->reference offset 67.91 mas ... NOT applying
    #   astrom checkpoint [m2] F480M/nrca: NOT A PASS -- 1 item(s) ...
    #   astrom checkpoint [m2] F480M/nrca: PASS with 2 sub-floor residual(s)
    #
    # The two filters differ only in whether the record carried corrections
    # (F212N 0, F480M 2), which routed them to different PASS lines; the
    # refusal, and the 62/68 mas behind it, are the same.  The finalize exited
    # 0, m3 started, and the offset is frozen into a solution no later stage
    # can correct (issue #871).
    #
    # This does not decide whether a refused bulk tie should STOP the chain:
    # #312/#341 made that non-fatal deliberately, the record already carries
    # passed=false, and the release gate reads it.  It decides only that the
    # log must not call it a pass.
    #
    # `_failures` is belt-and-braces beside the `passed` test, not a second
    # condition: `_checkpoint_passed` returns False for any non-empty failures
    # list before it looks at anything else, so a record from
    # `run_visit_checkpoint` cannot have both.
    #
    # It earns its place on a record whose `passed` key is ABSENT (records
    # predating the field).  `record.get('passed') is False` reads a missing
    # key as not-false, so without `_failures` the verdict comes out "passed"
    # on a record holding failures.  Such a record normally raises above; under
    # `warn_only` it is demoted and reaches here, which is the case
    # test_a_demoted_failure_with_NO_passed_key_does_NOT_announce_a_PASS pins.
    _not_a_pass = bool(_failures) or record.get('passed') is False

    def _no_pass_line(what):
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: "
              f"{what}, and this record is NOT a pass (see above) -- "
              f"nothing here clears it.\n"
              f"  record: {record.get('record_path')}", flush=True)

    if not corrections:
        if _not_a_pass:
            _no_pass_line("no correction to apply")
        else:
            print(f"astrom checkpoint [{merge_label}] {filt}/{module}: PASS "
                  f"(no correction implied)", flush=True)
        return

    _field = str(getattr(options, 'field', ''))
    # Scoped to the instrument this merge belongs to: `alignment_config` is
    # read by the NIRCam reducer only, so a MIRI/NIRISS merge gets 'none'
    # however the field is declared -- see the refusal below.  The module token
    # is only the FIRST signal: a MIRI/NIRISS run can carry a NIRCam-shaped
    # `--modules` (the sbatch default is `nrcb`) or the `merged` pseudo-module,
    # so the filter/`--instrument` answer decides those, exactly as it does for
    # `_sat_is_miri` and `_miri_field`.
    _instrument = _instrument_for_merge(module, filt)
    _channel = _astrom_offsets_channel(proposal_id, _field,
                                       instrument=_instrument)

    # A module whose per-visit BULK is inherited from a donor band
    # (alignment_config.InheritedBulk: 10678 MIRI <- F212N) must not get a
    # bulk row of its own.  It would SUM on top of the inherited bulk and pull
    # the band off the donor's served frame -- on 10678's refused-tie visits,
    # by 60-300 mas.  Per-exposure residuals still apply.
    corrections = _drop_inherited_bulk_corrections(
        corrections, proposal_id, _field, module, _instrument,
        f"{merge_label}] {filt}/{module}")
    if not corrections:
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: no "
              f"correction left after dropping inherited-bulk rows", flush=True)
        return

    # POOL to the target table's granularity BEFORE the floor and before the
    # apply.  The visit consensus emits one correction per DETECTOR
    # (visit_consensus.exposure_key key[2] is 'nrca1'...), but a module-locked
    # table's rows are module FAMILIES ('nrca'/'nrcalong'), so all four
    # detectors of a module land on ONE row and update_offsets_table ADDS them.
    # Each part is legal under the magnitude ceiling; their sum is not a
    # measurement.  That is the sgrc/cloudc divergence of 2026-07-30..08-01
    # (sgrc F115W: 45 detector corrections onto 12 rows, table accumulating
    # 185.7 -> 525.7 -> 1678.5 mas over three re-tie iterations).
    #
    # A family row can only express the module-COMMON shift, so pool with the
    # MEAN.  Doing it before the floor is what makes the loop converge: four
    # SIAF-class detector residuals that largely cancel pool to a sub-floor
    # module shift and the checkpoint PASSES, instead of writing their sum and
    # re-measuring a larger residual next iteration.
    #
    # Only the LOCKED channel needs this.  seed_offsets_table_from_consensus
    # keys natively by (visit, filter, exposure, module, vgroup), so a consensus
    # table gives every detector its own row -- pooling there would throw away
    # resolution the table has.
    if _channel == 'locked':
        _pool_path = _astrom_find_offsets_table(basepath, proposal_id, _field,
                                                instrument=_instrument)
        if _pool_path is not None and os.path.exists(_pool_path):
            from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
                pool_corrections_to_table_granularity)
            _n_before = len(corrections)
            corrections = pool_corrections_to_table_granularity(
                corrections, _pool_path)
            if len(corrections) != _n_before:
                print(f"astrom checkpoint [{merge_label}] {filt}/{module}: "
                      f"pooled {_n_before} per-detector correction(s) to "
                      f"{len(corrections)} at the granularity of "
                      f"{os.path.basename(_pool_path)} (module-family rows "
                      f"cannot express a per-detector shift; summing them is "
                      f"what made sgrc diverge)", flush=True)
                # Persist WHAT was pooled into the checkpoint record.  The
                # membership otherwise survives only in the correction's
                # `source`, which update_offsets_table sizes its column to fit
                # (bounded at PROV_TEXT_MAX_CHARS), so a full four-detector
                # member list now survives the write instead of being cut after
                # the second detector.  Four, not eight: `_assert_poolable`
                # refuses a group spanning module families.
                _record_pooling(record, corrections, _n_before, _pool_path)

    # Actionability floor: per-detector residuals of ~2.4-3.3 mas (measured,
    # brick-1182 F115W V12 cycle-3, 2026-07-15) are SIAF/DVA-class systematics
    # that the module-locked offsets tables cannot express -- applying their
    # detector MEANS is exactly what the previous cycle already did, so a
    # correct-and-stop here loops forever without converging. Corrections are
    # ALWAYS measured and recorded; only the stop/apply decision honours the
    # floor. Default keeps the strict 2 mas behaviour; raise deliberately via
    # ASTROM_M2_CORRECTION_FLOOR_MAS (with written justification) when the
    # residual class is known table-inexpressible.
    # Per-FIELD default (m2_correction_floors): the floor is a property of this
    # field's own per-exposure scatter, so leaving it to an operator's memory
    # means any run submitted without the env var dies at m12 and takes m3-m7
    # with it.  brick paid that twice (jobs 37614271, 39884095).  An explicitly
    # set env var still wins.
    floor_mas, floor_source = m2_correction_floor(getattr(options, 'target', None))
    if floor_mas > 0:
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: correction "
              f"floor {floor_mas} mas ({floor_source})", flush=True)
        actionable = _floor_actionable_corrections(
            corrections, floor_mas, f"{merge_label}] {filt}/{module}")
        if not actionable:
            # Same verdict test as the empty-corrections return above: a
            # sub-floor residual list is no more a pass than an empty one.
            # This is the line o135's F480M reached on all three modules while
            # its 67.91 mas consensus->reference tie sat refused.
            if _not_a_pass:
                _no_pass_line(f"{len(corrections)} sub-floor residual(s) "
                              f"(< {floor_mas} mas; floor "
                              f"source={floor_source}), nothing actionable in "
                              f"the module-locked offsets table")
            else:
                print(f"astrom checkpoint [{merge_label}] {filt}/{module}: PASS with "
                      f"{len(corrections)} sub-floor residual(s) "
                      f"(< {floor_mas} mas; floor source={floor_source}) -- "
                      f"recorded in {record.get('record_path')}, not actionable in "
                      f"the module-locked offsets table", flush=True)
            return
        corrections = actionable

    # m2 measured a real misalignment: im0 is wrong.
    assert merge_label in CORRECTION_STAGES
    if _channel == 'none':
        _no_channel = _astrom_no_channel_error(
            merge_label, module, filt, proposal_id, _field, _instrument,
            len(corrections))
        # QUARANTINE FIRST, then refuse.  The measurement stands whatever the
        # channel is: these im0 mosaics are misaligned by the amount just
        # measured, and the `_im0_badastrom` tag is what keeps them out of
        # `stage_release` (the sickle F210M precedent -- a band shipped short
        # because the tag was the only thing that could stop it).  Writing the
        # correction is what has nowhere to go; tagging the mosaics does not.
        # Gated on APPLY=1 like every other rename in this function, so a
        # measure-only run still renames nothing.
        if os.environ.get('ASTROM_CHECKPOINT_APPLY', '') == '1':
            _nc_renames = mark_i2d_stale(
                find_i2d_for_filter(cut_bp, filt,
                                    observation=_resolved_obsid(options)),
                reason=(f"{merge_label} checkpoint measured "
                        f"{len(corrections)} correction(s) with NO "
                        f"table-driven correction channel for {_instrument}"),
                record_dir=os.path.join(cut_bp, 'astrometry_checkpoints'))
            print(f"astrom checkpoint [{merge_label}] {filt}/{module}: "
                  f"{len(_nc_renames)} stale im0 mosaic(s) tagged "
                  f"_im0_badastrom (no correction channel; nothing was "
                  f"written to any offsets table)", flush=True)
        # WARN_ONLY demotes this like every other blocking error in this
        # function.  It used to be the one raise that ignored it, which broke
        # the written first-light procedure for NIRISS/sgrc
        # (NOTES_niriss_sgrc_firstlight.md): that run is documented to proceed
        # under ASTROM_CHECKPOINT_WARN_ONLY=1 with 2-10 mas per-exposure
        # jitter above sgrc's 8.0 mas floor, and a refusal it cannot demote
        # stops the run instead of warning it.
        if warn_only:
            print(f"WARNING (ASTROM_CHECKPOINT_WARN_ONLY=1): {_no_channel}",
                  flush=True)
            return
        raise _no_channel
    offsets_path = _astrom_find_offsets_table(basepath, proposal_id, _field,
                                              instrument=_instrument)
    applied = False
    seeded = False
    if os.environ.get('ASTROM_CHECKPOINT_APPLY', '') == '1':
        # A tweakreg/fix_alignment field outside the brick/cloudc VIRAC2locked
        # pathway (sgrc, cloudef, ...) uses a per-exposure CONSENSUS table.
        # update_offsets_table can only EDIT existing rows -- it hard-fails on a
        # correction with no matching row -- so it cannot (a) create the first
        # table (silent no-op) nor (b) absorb a newly-flagged exposure on later
        # iterations (the set of >tol exposures churns across the 2 mas line as
        # the applied tie removes the bulk jitter).  Route consensus tables (and
        # the no-table seed case) through the UPSERT helper instead; only the
        # brick/cloudc module-locked tables use the strict update.
        # Which helper writes is decided by the CONFIGURED channel, not by the
        # filename that happened to be found -- a filename test re-opens the
        # reader/writer split this lookup was changed to close.
        _is_consensus = _channel == 'consensus'
        if _is_consensus:
            from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
                seed_offsets_table_from_consensus)
            seeded = offsets_path is None
            offsets_path = seed_offsets_table_from_consensus(
                basepath, str(proposal_id), str(getattr(options, 'field', '')),
                corrections, stage=merge_label)
            print(f"astrom checkpoint [{merge_label}] {filt}/{module}: "
                  f"{'SEEDED' if seeded else 'UPSERTED'} consensus offsets table "
                  f"({len(corrections)} corrections) -> {offsets_path}", flush=True)
        elif offsets_path is None:
            # A LOCKED field whose table is missing.  This used to substitute
            # whatever `_*_average.csv` sorted first, which on brick/1182 is a
            # table tied to a different frame; the substitution is gone, and
            # without this branch the None fell through to
            # `update_offsets_table` -> `Table.read(None)` and an astropy
            # IORegistryError naming no field, no proposal and no filename.  A
            # silent wrong answer traded for an unattributable crash is not a
            # fix, so say which table is missing and where it goes -- the same
            # treatment the `_channel == 'none'` case above gets.
            from ..reduction.alignment_config import offsets_table_path
            raise RuntimeError(
                f"astrom checkpoint [{merge_label}] {filt}/{module}: measured "
                f"{len(corrections)} real correction(s) for proposal "
                f"{proposal_id} observation {_field}, but its LOCKED offsets "
                f"table does not exist:\n"
                # `basepath`, not `cut_bp`: the lookup four lines above probes
                # `basepath`, and the two diverge on a --cutout-region run
                # (`_cutout_out_basepath` returns `<basepath>/cutouts/<label>`).
                # Naming cut_bp sent the operator to a directory that was never
                # probed and where a locked table does not belong.
                f"    {offsets_table_path(basepath, str(proposal_id), str(_field))}\n"
                f"  A locked field's corrections belong in that file and "
                f"nowhere else.  Build it (scripts/reduction/"
                f"build_virac2_offsets.py --region <r> --per-module), or change "
                f"the field's source in alignment_config if it should not be "
                f"locked.  Nothing was written.")
        else:
            update_offsets_table(offsets_path, corrections, merge_label)
        renames = mark_i2d_stale(
            # SCOPE the stale-tag to THIS run's observation.  The lookup globs
            # on the filter alone, and every observation of a proposal writes
            # its mosaics into the same `<FILTER>/pipeline` directory, so
            # unscoped it renames the NEIGHBOURS' good mosaics to
            # `*_im0_badastrom.fits` as well -- and the release gate then
            # refuses those fields for a quarantine they did not earn.  10678
            # (139 observations in one tree) turns one tile's correction into
            # 138 false quarantines.  `_resolved_obsid` is the same vetted
            # answer the per-frame catalog filter above uses, and it returns
            # None (-> unscoped, today's behaviour) whenever this run cannot
            # establish its own obsid.  It carries the OBSID only: on a
            # shared tree (ngc6334, where proposals 6778 and 7213 both call
            # it observation 001) that still spans both proposals.  The
            # `_j{proposal}` scope exists (`observation_scope`) and the
            # `--obs-token` CLI uses it; wiring it in here would change what
            # ngc6334 cataloging quarantines, which is a separate decision.
            find_i2d_for_filter(cut_bp, filt,
                                observation=_resolved_obsid(options)),
            reason=f"{merge_label} checkpoint {'seeded' if seeded else 'corrected'} {offsets_path}",
            record_dir=os.path.join(cut_bp, 'astrometry_checkpoints'))
        applied = True
        print(f"astrom checkpoint [{merge_label}] {filt}/{module}: offsets table "
              f"{'SEEDED' if seeded else 'CORRECTED'} ({len(corrections)} corrections -> "
              f"{offsets_path}); {len(renames)} stale im0 mosaic(s) tagged "
              f"_im0_badastrom", flush=True)
    msg = (f"astrom checkpoint [{merge_label}] {filt}/{module}: measured im0 "
           f"misalignment ({len(corrections)} correction(s); "
           f"record={record.get('record_path')}). "
           + (f"Offsets table {'seeded' if seeded else 'corrected'} + im0 mosaics "
              f"stale-tagged. " if applied else
              f"NOT auto-applied (set ASTROM_CHECKPOINT_APPLY=1; "
              f"offsets table={offsets_path}). ")
           + "REGENERATE the affected frames from _cal (destreak -> fix_alignment "
             "with the corrected table -> Image3), re-make the im0 mosaics, then "
             "restart cataloging -- the current crf frames/catalogs are stale.")
    if warn_only:
        print(f"WARNING (ASTROM_CHECKPOINT_WARN_ONLY=1): {msg}", flush=True)
        return
    raise AstrometryCorrectionRequiredError(msg)


def _stamp_catalog_provenance(path, stage, options, parent_paths=None):
    """Best-effort provenance sidecar for a merged/combined catalog product.

    Records the pipeline tag, stage, code + params fingerprints, the environment
    switches and command line of this process, the output facet hashes, and -- when ``parent_paths`` is given -- the UPSTREAM output facets
    read from the parent products' sidecars (``{parent_stage: path | [paths]}``),
    which is what drives the rerun-skip cascade.  Written next to ``path``
    (``<path>.prov.json``) with the compact keys mirrored into the FITS.

    FAIL-SOFT: provenance must never break cataloging, so every failure mode
    (missing package, bad file, unknown stage, unreadable parent sidecar) is
    swallowed.
    """
    # WCS-source card first: it must not depend on the versioning package being
    # importable, because it is what identifies a catalog as GWCS- or SIP-built.
    _stamp_wcs_source(path)
    try:
        from jwst_gc_pipeline.versioning import stamping as _vstamp
        from jwst_gc_pipeline.versioning import fingerprint as _vfp
        from jwst_gc_pipeline.versioning import upstream as _vup
        from jwst_gc_pipeline.versioning import env_switches as _venv
    except ImportError:
        return
    params = None
    if options is not None:
        try:
            params = _vfp.params_hash(options, stage)
        except (TypeError, ValueError):
            params = None
    upstream = None
    if parent_paths:
        try:
            upstream = _vup.upstream_from_sidecars(parent_paths) or None
        except (OSError, ValueError, KeyError):
            upstream = None
    _vstamp.try_stamp_catalog(
        path, stage, params=params, upstream=upstream,
        env={'switches': _venv.collect_env_switches()},
        extra={'argv': sys.argv[1:]})


def _stamp_wcs_source(path):
    """Record whether this product's positions came from GWCSes or from SIP.

    Catalogs built before the GWCS-first change carry NO ``WCSSRC`` card, so its
    presence-and-value is what makes a catalog self-identifying across that
    change.  Without it the only discriminator is the build date, which is
    exactly what should not be relied on at staging time -- positions moved by
    up to ~5-8 mas (position-dependent, and a different surface per detector).

    FAIL-SOFT, like the sidecar stamping above: provenance never breaks
    cataloging.
    """
    from astropy.io import fits as _fits

    from jwst_gc_pipeline.frame_wcs import wcs_provenance_cards
    try:
        with _fits.open(path, mode='update') as _h:
            for _k, _v, _c in wcs_provenance_cards():
                _h[0].header[_k] = (_v, _c)
    except (OSError, KeyError, IndexError, ValueError):
        return


def _run_crossfilter_astrom_checkpoint(vetted_paths_by_filter, cut_bp, basepath,
                                       refcat_cache, context="",
                                       record_dir=None, obs_token="",
                                       proposal_id=None, module=""):
    """Cross-filter astrometry agreement checkpoint before the m7 cross-band
    merge (see astrometry_checkpoint.run_crossfilter_checkpoint): anchor =
    filter nearest VIRAC2 Ks; <5 mas bulk agreement per filter; no significant
    2" cell above 15 mas.  Blocking (``ALLOW_CROSSFILTER_ASTROM_FAIL=1`` or
    ``ASTROM_CHECKPOINT_WARN_ONLY=1`` to demote)."""
    from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
        CrossFilterAstrometryError, run_crossfilter_checkpoint)

    if os.environ.get('ASTROM_CHECKPOINT', '1') == '0':
        return
    catalogs = {}
    for filt, path in vetted_paths_by_filter.items():
        if os.path.exists(path):
            catalogs[filt] = Table.read(path)
        else:
            print(f"crossfilter astrom checkpoint: missing vetted catalog for "
                  f"{filt} ({path}); filter not checked", flush=True)
    if len(catalogs) < 2:
        print("crossfilter astrom checkpoint: <2 vetted catalogs; skipped", flush=True)
        return
    if 'refcat' not in refcat_cache:
        _m = re.search(r'o(\d{3})', obs_token or '')
        refcat_cache['refcat'] = _astrom_checkpoint_refcat(
            basepath, field=_m.group(1) if _m else None,
            proposal_id=proposal_id)
    try:
        run_crossfilter_checkpoint(catalogs, refcat=refcat_cache['refcat'],
                                   basepath=cut_bp, context=context,
                                   record_dir=record_dir,
                                   obs_token=obs_token, module=module)
        print("crossfilter astrom checkpoint: PASS", flush=True)
    except CrossFilterAstrometryError:
        if os.environ.get('ASTROM_CHECKPOINT_WARN_ONLY', '') == '1':
            traceback.print_exc()
            print("crossfilter astrom checkpoint: FAILURE demoted to warning "
                  "(ASTROM_CHECKPOINT_WARN_ONLY=1)", flush=True)
            return
        raise


#: Merge labels a per-frame fan-out can run under.  A fit writes ONE
#: detector-keyed product whatever label asked for it, so a marker under any of
#: these is a receipt for the same file -- which is what lets
#: ``select_resumable_frames`` resume across labels instead of refitting every
#: frame once per label (issue #840).
PERFRAME_MERGE_LABELS = ('nrca', 'nrcb', 'merged', 'mirimage', 'nis')


def perframe_cross_label_ok(prev_seed, resbg_path,
                            satstar_flux_overrides, satstar_flux_drops):
    """May a fit under one merge label be resumed from another label's marker?

    Only where the per-frame fit takes no LABEL-SCOPED input.  These four are
    exactly the ``frame_args`` values the fan-out keys on the REQUESTED module
    (``nrca`` / ``nrcb`` / ``merged``) rather than on the frame: the previous
    phase's seed catalog, the background map the frame is fitted on, and the
    reconciled satstar flux overrides / drops.  All four are ``None`` at m12 and
    all four are populated from ``{module}``-named products at m3..m7.

    So at m12 the three passes over one frame are one computation done three
    times, and at m3..m7 they are three different fits that happen to share an
    output name -- measured on brick F115W (1182/004, 2026-09-11), the m3 seed
    is 943427 rows for ``merged`` against 517025 for ``nrca``, on a separate
    ``...-f115w-{module}_..._smoothed_bg_i2d`` from m5 on.  Resuming the second
    case across labels would silently substitute one pass's fit for another's.

    Reads the values rather than the phase name so a phase that gains or loses a
    label-scoped input is covered without editing a list of phase names.
    """
    return all(q is None for q in (prev_seed, resbg_path,
                                   satstar_flux_overrides, satstar_flux_drops))


def _predicted_perframe_catalog(cut_bp, frame_arg, opts_phase, iteration_label,
                                merge_label):
    """The per-frame catalog path ``frame_arg``'s fit writes (manual path)."""
    return _L._predict_tblfilename(
        cut_bp, frame_arg['filtername'], frame_arg['module'], opts_phase,
        frame_arg['visit_id'], frame_arg['vgroup_id'],
        frame_arg['exposurenumber'], iteration_label=iteration_label,
        method='daophot', basic_or_iterative='basic', merge_label=merge_label)


def _refit_markers_without_labelled_product(todo, resumed_ok, frame_args,
                                            cut_bp, opts_phase,
                                            iteration_label, label, filt):
    """Send back to ``todo`` every resumed m3..m7 frame whose labelled
    catalog is not on disk.

    A completion marker written before the per-frame names carried the merge
    label is a receipt for a LEGACY-named product -- possibly overwritten since
    by another label's pass.  Resuming on it would make this label's merge
    fall back to that file.  Refitting costs one fit; the fallback would merge
    another pass's measurement under this label.  m12 has no token and is
    returned unchanged.
    """
    if not label_token_phase(iteration_label) or not resumed_ok:
        return todo, resumed_ok
    by_fn = {a['filename']: a for a in frame_args}
    missing = [fn for fn in resumed_ok if fn in by_fn and not os.path.exists(
        _predicted_perframe_catalog(cut_bp, by_fn[fn], opts_phase,
                                    iteration_label, label))]
    if not missing:
        return todo, resumed_ok
    gone = set(missing)
    print(f"manual [{iteration_label}] {filt}/{label}: skip-if-done REFITTING "
          f"{len(missing)} frame(s) whose completion marker has no "
          f"merge-label-tokened catalog ({LABEL_TOKEN_PREFIX}{label}) on disk -- "
          f"fitted before the per-frame names carried the label", flush=True)
    return (list(todo) + [by_fn[fn] for fn in missing],
            [fn for fn in resumed_ok if fn not in gone])


class PerframeLabelCollisionError(RuntimeError):
    """Two merge labels would write the same m3..m7 per-frame product."""


def claim_perframe_outputs(owners, iteration_label, label, filt, paths):
    """Record that ``label``'s pass writes ``paths``; refuse a cross-label clash.

    ``owners`` is one dict per PHASE (output path -> label), shared by every
    label of that phase.  At m3..m7 (``naming.label_token_phase``) a path that
    another label already claimed raises :class:`PerframeLabelCollisionError`
    before anything is fitted: the two passes fit that frame on different
    label-scoped inputs, so one write would silently replace the other -- the
    defect the merge-label token fixes, and the one this guard keeps fixed if a
    name ever loses the token again.  At m12 the labels share names by design
    (one fit serves every label, #841), so nothing is checked or recorded.

    The within-label guard in ``run_manual_pipeline`` (two FRAMES onto one
    name) is separate; this one compares LABELS.  It sees only the labels this
    process runs: a fan-out shard runs every ``--modules`` label in turn, so a
    whole-field run is covered, but labels split across separate jobs are not.
    """
    if not label_token_phase(iteration_label):
        return
    clash = []
    for p in paths:
        prev = owners.get(p)
        if prev is not None and prev != label:
            clash.append((p, prev))
    if clash:
        detail = '\n'.join(f"    {os.path.basename(p)}  (already {prev}'s)"
                           for p, prev in clash[:20])
        raise PerframeLabelCollisionError(
            f"manual [{iteration_label}] {filt}/{label}: {len(clash)} per-frame "
            f"output path(s) are also written by another merge label's pass in "
            f"this phase.  The passes fit on different label-scoped inputs (seed, "
            f"residual background, satstar overrides), so the later write would "
            f"replace the earlier one and each label's merge would read "
            f"whichever finished last.  The per-frame name must carry the merge "
            f"label (naming.perframe_label_token).  Aborting before any fit:\n"
            + detail + ('\n    ...' if len(clash) > 20 else ''))
    for p in paths:
        owners[p] = label


def perframe_marker_path(marker_dir, filename, detector, filt, phase,
                         kind='ok', merge=None):
    """Path of one frame's per-phase completion marker.

    ONE definition, used by the writer, the finalize completeness check and the
    --skip-if-done resume, so there is no second format for them to disagree
    about.  It is module-level rather than a closure so tests can exercise the
    real thing instead of a copy -- a reimplementation in the test file is how
    the previous round of this fix shipped two call sites answering the same
    question 1248-vs-0.

    kind: 'ok' (the fit produced output) or 'nooverlap' (a legitimate cutout
    miss).

    ``merge`` is the MERGE LABEL (nrca / nrcb / merged) and is part of the key
    because a frame is fitted once per label: the ``merged`` pass runs over the
    SAME files as the per-module passes, with the same detector token.  Keyed on
    detector alone all three passes wrote one name -- 1440 markers on the live
    sgrb2 tree, saturated at 10 detectors x 144 and not growing while the merged
    pass ran, because it was overwriting rather than adding.  Harmless while
    markers were only a completeness receipt; NOT harmless once --skip-if-done
    resumes from them, where it would skip every merged frame whose nrca/nrcb
    pass had finished and silently produce no merged output.

    ``merge=None`` keeps the pre-existing name, so markers already on disk still
    satisfy a finalize started before this change.
    """
    tail = f'{detector}' if merge is None else f'{merge}-{detector}'
    return os.path.join(
        marker_dir,
        f'{os.path.basename(filename)}.{filt.lower()}.{tail}.{phase}.{kind}')


def perframe_detector_token(filename):
    """The detector token of a per-frame product, e.g. ``nrca1`` / ``nrcalong``.

    ONE definition, for the same reason ``perframe_marker_path`` is one: the
    writer, the finalize completeness check and the resume all have to spell a
    marker the same way or they disagree about whether a frame was fitted.

    Basenames FIRST.  ``jw..._03107_00001_nrcalong_destreak_o049_crf.fits`` puts
    the detector at index 3, but only relative to the file name -- and callers
    hold full paths.  A field directory whose own name contains an underscore
    (``gc2211_o049``, ``cloudef_controlfield``) then contributes one to the split
    and shifts every index by one, so the token silently became the EXPOSURE
    number instead (#562):

        '/orange/.../gc2211_o049/F277W/pipeline/jw...crf.fits'.split('_')[3]
            -> '00001'      # exposure
        os.path.basename(same).split('_')[3]
            -> 'nrcalong'   # detector

    Both spellings are on the gc2211_o049 tree, 16 markers each, because
    different call sites passed different things.
    """
    return os.path.basename(filename).split('_')[3]


def perframe_legacy_detector_token(filename):
    """The pre-#562 token: the split taken on the RAW value the caller held.

    Identical to :func:`perframe_detector_token` for a basename, and for a full
    path under a field directory with no underscore in its name -- which is why
    this went unnoticed on brick / w51 / sgrb2.  It differs only on the affected
    trees, and there it returns the exposure number.

    Kept so the READERS (the finalize completeness check, the resume) can still
    see markers already on disk.  Writers must not use it: a run that writes the
    legacy spelling is what created the divergence in the first place.
    """
    return filename.split('_')[3]


def _perframe_detector_tokens(filename):
    """Detector tokens a READER should try, correct spelling first.

    One entry on an unaffected tree (the two agree); two on an affected one, so
    a marker written before #562 is still found and the frame is not needlessly
    refit -- or, worse, reported as a dropped exposure by the completeness guard.
    """
    det = perframe_detector_token(filename)
    legacy = perframe_legacy_detector_token(filename)
    return (det,) if legacy == det else (det, legacy)


def _marker_is_current(marker_path, frame_path, seed_inputs=()):
    """Is ``marker_path`` a receipt for the fit this run would do NOW?

    A marker records that a frame was fitted ONCE.  It does not record WHICH
    frame: regenerating from ``_cal`` rewrites every ``_crf`` and leaves every
    marker untouched, so an existence test cannot tell a finished frame from a
    frame whose only recorded fit predates it.

    Measured on the live tree (#570).  ``gc2211_o046`` on 2026-08-26 carried, in
    one marker directory:

        480 markers written that day, matching the frames on disk
        ~720 markers from 2026-08-11, while every `_crf` dated 2026-08-25
             (regenerated by reduce jobs 40201196 / 40246068)

    An existence-only resume reading the second group skips frames whose only
    recorded fit is of a frame deleted two weeks later, and reports success.
    That is worse than the refit it saves.  brick carried 977 of 2400 in the same
    state.

    A missing frame is NOT current: the caller sends it to ``todo`` and the
    existing dropped-exposure guard deals with it, rather than this function
    inventing a second answer for a case that already has one.

    ``seed_inputs`` -- THE SECOND HALF (2026-09-04).  The frame is the only
    input to m12.  Every later phase also fits against the PREVIOUS phase's
    finalize output: the prior vetted merged catalog, the prior mergedcat
    residual i2d, the prior smoothed background (m3..m6), and for m7 the m6
    vetted catalogs the cross-band seed is clustered from.  Re-running a
    finalize -- which the phase sbatch names as the main reason to launch it by
    hand -- or restarting the chain at an earlier phase REWRITES that seed while
    no frame's mtime moves.  Comparing against the frame alone then reports
    "current" for every frame, the whole shard resumes, and the phase keeps
    per-frame catalogs fitted against a seed that no longer exists.

    So a marker is current only if it is at least as new as the frame AND as
    every seed input that exists.  A seed input that does NOT exist is not
    evidence of anything and is ignored (the phase raises on a genuinely missing
    one, at ``--manual-start-phase``, with a better message than this could).

    Do not pass a DERIVED seed file here (the i2d-augmented seed, the crossband
    seed): every shard rebuilds those at the same path on every run, so their
    mtime is always "now" and nothing would ever resume.  Pass what they are
    built FROM.
    """
    try:
        m = os.path.getmtime(marker_path)
        if m < os.path.getmtime(frame_path):
            return False
    except OSError:
        return False
    for inp in seed_inputs:
        try:
            if m < os.path.getmtime(inp):
                return False
        except OSError:
            continue          # absent input -> no evidence either way
    return True


def select_resumable_frames(frame_args, marker_dir, filt, phase, merge,
                            seed_inputs=(), cross_label=False):
    """Split ``frame_args`` into (still to fit, already done, already no-overlap).

    The --skip-if-done resume for the per-frame fan-out.  A fan-out that hits
    its wall clock otherwise refits every frame on the next attempt and hits the
    same wall (#333).  The marker is written by the worker that SUCCEEDED, so
    unlike a predicted output filename it cannot drift from what the writer
    does -- which is how the filename-prediction half of this shipped
    disagreeing with itself.

    Returns ``(todo, resumed_ok, resumed_nooverlap)``:

    * ``todo``       -- frame_args entries still needing a fit;
    * ``resumed_ok`` -- filenames already fitted.  The caller MUST carry these
      into ``overlapping_now``, or the finalize's completeness check reads a
      resumed frame as a dropped exposure and hard-crashes on the guard that
      exists to catch real drops;
    * ``resumed_nooverlap`` -- ``(filename, reason)`` for legitimate misses.

    ``cross_label`` accepts a marker written under ANY merge label, not just
    ``merge``.  The per-frame product a fit writes is keyed by the DETECTOR and
    carries no merge token (``file_module = file_detector`` where ``frame_args``
    is built), so ONE fit of a frame serves every label that has that frame in
    scope -- a marker under ``nrca`` is a receipt for exactly the file the
    ``merged`` pass would otherwise recompute.  Without it, the standard
    ``nrca,nrcb,merged`` fits every frame TWICE (crowded_l3: 560 markers for 280
    frames; g028 m12: 560 photometry completions for 280 frames, the second
    write landing on the first's filename -- issue #840).

    It defaults to FALSE because that equivalence holds only where the fit takes
    no LABEL-SCOPED input, which is the FIRST phase and no other.  ``frame_args``
    carries four values keyed on the requested module -- ``prev_seed_catalog``,
    ``resbg_path``, ``satstar_flux_overrides``, ``satstar_flux_drops`` -- and all
    four are ``None`` at m12 and populated from ``{module}``-named products at
    m3..m7.  Measured on brick F115W (1182/004, 2026-09-11):

        phase  seed rows: nrca     nrcb    merged
        m2 vetted        111126   196255   321234   (merged > nrca+nrcb)
        m3 i2d seed      517025   440116   943427
        m4 i2d seed      226917   335089   557144

    plus a separate ``...-f115w-{nrca,nrcb,merged}_{phase}_..._smoothed_bg_i2d``
    per label from m5 on.  So at m3..m7 the ``merged`` pass fits a frame against
    a seed roughly twice the size of the one the ``nrca`` pass used, on a
    different background map: a real second fit, not a recomputation.  Resuming
    it from the other pass's marker would silently substitute one for the other.
    The CALLER decides, from the values it is about to put in ``frame_args``.

    The UNSCOPED fallback the completeness check keeps is still refused here,
    and for the reason the merge-scoped rule was written: an unscoped marker
    cannot say whether ANY pass wrote it, so resuming on one could skip a frame
    that was never fitted.  A label-scoped marker names a pass that ran.
    Re-fitting a frame is cheap; a silently absent merged catalog is not.

    The pre-#562 detector spelling IS accepted, because it is merge-scoped and so
    does say which pass wrote it.  Refusing it would make this resume refit every
    frame on the affected trees.  Note that accepting it also WIDENS what this
    function can match, so the staleness gate below is what keeps that safe --
    the two changes have to travel together (#570).

    A marker only resumes when it is at least as new as its frame AND as every
    ``seed_inputs`` path -- the previous phase's finalize products this phase
    fits against (m3..m7 have them; m12 has none).  See ``_marker_is_current``
    for why the frame alone is not enough and for what must NOT be passed.
    ``stale`` counts markers that existed but lost that test, so a caller can
    say how many frames are being refit because their input moved rather than
    because they were never done.

    Returns ``(todo, resumed_ok, resumed_nooverlap, stale)``.
    """
    seed_inputs = tuple(seed_inputs or ())
    todo, resumed_ok, resumed_nooverlap, stale = [], [], [], []
    # Every label this run could have fitted the frame under.  `merge` first so
    # the frame's own pass is preferred when several receipts exist.  Without
    # `cross_label` only the frame's own pass counts, because another label's
    # fit of this frame used different inputs (see above).
    merges = [merge] + ([m for m in PERFRAME_MERGE_LABELS if m != merge]
                        if cross_label else [])
    for a in frame_args:
        fn = a['filename']
        dets = _perframe_detector_tokens(fn)
        ok_paths = [perframe_marker_path(marker_dir, fn, det, filt, phase, 'ok',
                                         merge=m)
                    for det in dets for m in merges]
        nov_paths = [perframe_marker_path(marker_dir, fn, det, filt, phase,
                                          'nooverlap', merge=m)
                     for det in dets for m in merges]
        present = [p for p in ok_paths + nov_paths if os.path.exists(p)]
        if present and not any(_marker_is_current(p, fn, seed_inputs)
                               for p in present):
            # Fitted once, but not from the frame -- or the seed -- sitting
            # there now.
            stale.append(fn)
            todo.append(a)
            continue
        if any(os.path.exists(p) and _marker_is_current(p, fn, seed_inputs)
               for p in ok_paths):
            resumed_ok.append(fn)
        elif any(os.path.exists(p) and _marker_is_current(p, fn, seed_inputs)
                 for p in nov_paths):
            resumed_nooverlap.append((fn, 'no-overlap (marker)'))
        else:
            todo.append(a)
    return todo, resumed_ok, resumed_nooverlap, stale


def stamp_resumed_markers(marker_dir, resumed_ok, resumed_nooverlap, filt,
                          phase, merge):
    """Write THIS label's marker for every frame the resume skipped.

    A frame resumed from ANOTHER label's marker (#841) has no receipt under this
    label, and the finalize's completeness check is per label -- it would read
    every such frame as a dropped exposure and abort.  So the fan-out stamps
    this label's marker for what it skips, and the receipt matches what it
    asserts: this frame's product is on disk and current.  Measured: wd1
    F150W/merged came back with 1 merged marker where 96 were expected, because
    the merged pass resumed all of them and recorded none.

    WRITER: correct spelling only, as in ``_on_result``.  The stamp used to loop
    over ``_perframe_detector_tokens`` -- the READER list -- and so also wrote
    the pre-#562 spelling.  That spelling is ``filename.split('_')[3]`` on the
    full path, and under a tree with underscores in several directory names it
    spans a directory boundary:

        .../dolphot_benchmark/Q_integ/tree_mainfcbg//F115W/pipeline/jw..._crf.fits
            -> 'mainfcbg//F115W/pipeline/jw03523005001'

    so the marker name carried path separators, ``open`` raised
    FileNotFoundError, and every ``SKIP_IF_DONE=1`` shard that resumed a frame
    died within a minute (wd2 Q_integ mainfcbg / mainfcbgkf, 12 of 12 array
    tasks).  No pre-#562 writer can have left such a marker -- it would have
    hit the same error -- so the readers lose nothing either.
    """
    for fn in resumed_ok:
        p = perframe_marker_path(marker_dir, fn, perframe_detector_token(fn),
                                 filt, phase, 'ok', merge=merge)
        if not os.path.exists(p):
            open(p, 'w').close()
    for fn, _reason in resumed_nooverlap:
        p = perframe_marker_path(marker_dir, fn, perframe_detector_token(fn),
                                 filt, phase, 'nooverlap', merge=merge)
        if not os.path.exists(p):
            open(p, 'w').close()


def merged_catalog_path(cut_bp, label, module, filt, proposal_id, field,
                        desat=False, bgsub=False, resbgsub=False, blur=False):
    """The per-filter merged catalog name for one phase, as the merge WRITES it.

    The manual pipeline reads its own merge back at every phase (the m3..m6
    seeds, the vetting step, the frozen-stage discriminator), so this spelling
    and ``merge_individual_frames``' output name are one contract.  Two tokens
    can sit in the module slot:

    * ``_j{proposal}`` -- ngc6334 shares one target directory between proposals
      7213 and 6778 with shared filters (F200W/F470N), so the merge writes
      per-proposal merged catalogs;
    * ``_o{field}`` -- ``naming.merged_catalog_obs_token``, the per-obs-merged
      proposals (10678/gc-treasury), whose 139 tiles share one tree.

    Every other target gets both empty and the unchanged untokened name.  At
    module level (rather than inside ``run_manual_pipeline``) so a test can call
    it: these tokens decide which file each phase reads, and a reader spelling a
    name the writer never wrote finds nothing.
    """
    # One expression, from naming, so this reader and merge_individual_frames'
    # output name cannot be spelled differently (issue #316).
    _mtok = merged_catalog_module_token(proposal_id, field)
    _desat = '_unsatstar' if desat else ''
    _bgsub = ('_bgsub' if bgsub else '') + ('_resbgsub' if resbgsub else '')
    _blur = '_blur' if blur else ''
    return (f'{cut_bp}/catalogs/{filt.lower()}_{module}{_mtok}'
            f'_indivexp_merged{_desat}{_bgsub}{_blur}_{label}_dao_basic.fits')


def final_phase_model_i2d_modules(modules, all_modules=False):
    """The modules whose merged-catalog MODEL i2d the final phase writes.

    The model i2d is display-only, and a release stages only the MERGED
    module's (``stage_release.IMAGE_RE`` matches ``-merged_`` only), so the
    nrca/nrcb resamples are skipped unless ``all_modules``
    (``--manual-model-i2d-all-modules``).  A run with no merged module -- a
    disjoint field, catalogued per module -- writes every module's, since
    those are its only mosaics (#1225).
    """
    modules = list(modules)
    if all_modules or 'merged' not in modules:
        return modules
    return ['merged']


def crossband_merged_path(cut_bp, label, module, proposal_id, field,
                          psf_token=None):
    """The manual pipeline's cross-band merged catalog, as merge_daophot WRITES it.

    ``merge_catalogs``' output name puts the PSF token between ``_resbgsub`` and
    the phase.  The manual path passes no ``--epsf``, so that token is
    ``hybrid_psf_token()``.  A reader that leaves it out picks up an earlier
    STPSF run's catalog in a ``PSF_EPSF_CORE_DIR`` run (#1197: the 10678 m8
    catalogs rebuilt 2026-10-17..20 carry the VERSION of the 09-25 STPSF m7).

    ``psf_token=''`` spells the untokened name.  The m8 products keep it, since
    their readers (``stage_release``, ``m8_merge_partials``) spell it so; their
    PSFTOKEN card, copied from the m7 meta, records the variant.
    """
    psf = hybrid_psf_token() if psf_token is None else psf_token
    return (f'{cut_bp}/catalogs/basic_{module}_indivexp_photometry_tables_'
            f'merged_resbgsub{psf}_{label}'
            f'{merged_catalog_obs_token(proposal_id, field)}.fits')


def run_manual_pipeline(options, modules, filternames, nvisits, proposal_id,
                        target, field, basepath, crowdsource_default_kwargs,
                        bg_boxsizes):
    """In-process manual-iteration cutout pipeline (parallels
    ``_run_cutout_pipeline``).  Phases m12 -> m3 -> m4 -> m5 -> m6 (-> m7 if
    multifilter); BASIC-only.  m12 = per-frame iter1+iter2.  The i2d-detection
    co-add gets progressively cleaner (PSFPhotometryPlan2026-06-09):
      m3 (iter3): daofind(raw i2d),                 fit RAW frames
      m4 (iter4): daofind(residual i2d),            fit RAW frames; builds 1st bg
      m5 (iter5): daofind(residual i2d - bg),       fit bg-subtracted frames
      m6 (iter6): daofind(residual i2d - bg),       fit bg-subtracted frames
      m7 (iter7): cross-filter seed,                fit bg-subtracted frames
    After each phase: merge per-frame catalogs, tag iteration-found provenance,
    vet (extended-emission filter), build the vetted mergedcat residual i2d, and
    smooth it into the background map fed to the next phase.
    """
    import copy
    from astropy.coordinates import SkyCoord
    from jwst_gc_pipeline.photometry import merge_catalogs as _merge_catalogs
    from jwst_gc_pipeline.photometry import catalog_recipes

    # A run that starts at m7 or m8 takes the field's recipe before anything
    # reads a setting; a run that starts earlier takes it on reaching m7.
    catalog_recipes.apply_for_phase(
        options, (getattr(options, 'manual_start_phase', '') or '').strip())

    # A bad SATSTAR_INFIELD_DEDUP* value would otherwise raise only at the
    # first post-merge cleanup, after that phase's per-frame fits have run.
    # The same for the 'cofit_residual' thresholds (SATSTAR_INFIELD_RESID_*).
    _validate_infield_dedup_env()
    _resid_dedup_thresholds()
    _dao_restore.settings()     # SATSTAR_DAO_RESTORE_*: the merge and the dedup read it

    cut_bp = _L._cutout_out_basepath(basepath, options)
    os.makedirs(os.path.join(cut_bp, 'catalogs'), exist_ok=True)
    pupil = 'clear'

    # --- requested-filter preflight (issue #592) ------------------------------
    # Scan every requested filter's candidate frames ONCE, before any phase runs,
    # and refuse a filter that resolves to zero.  This used to be discovered only
    # by the finalize job's `no {filt}/{module} frames produced output` raise
    # below, which fires after the whole fan-out array has already run: wd1's
    # F150W (frames on disk as `o001_crf`, requested as `destreak_o001_crf`) cost
    # ~10 h of array time across 32 shards, each printing `0 of 0 frames ...
    # nothing to fit` and exiting 0, before the finalize noticed.  The distinction
    # that decides raise-vs-skip lives in `requested_filters`: frames on disk
    # under another lineage, or a filter fields.yaml declares for this
    # observation, are errors; a band the observation never took is dropped.
    # A per-VISIT or per-MODULE empty stays legitimate (allow_empty=True below,
    # and a module a filter does not cover); only zero across all of them fails.
    #
    # It runs HERE, ahead of `multifilter` / `phases` / `is_miri`, because a
    # skipped filter has to LEAVE `filternames`: left in the list it walks into
    # the phase loop with zero frames and raises `no {filt}/{module} frames
    # produced output in phase {phase}` -- the raise the not-observed verdict
    # exists to avoid -- and the derived decisions below (m7, the MIRI schedule)
    # must be taken on the filters that actually run.
    _preflight_frames = {}
    for _filt in filternames:
        for _mod in modules:
            _cf = []
            for _vid in range(1, nvisits[proposal_id][target] + 1):
                _cf.extend(sorted(_L.get_filenames(
                    basepath, _filt, proposal_id, field,
                    visitid=f'{_vid:03d}',
                    each_suffix=_resolve_each_suffix(options, _filt),
                    module=_mod, pupil='clear', allow_empty=True)))
            _preflight_frames[(_mod, _filt)] = _cf
            # `nvisits` is scanned as visit ids 001..nvisits for EVERY
            # observation of the proposal, so it has to cover the LARGEST
            # visit number any of them used.  When it does not, the frames in
            # the higher visits are skipped silently -- the run still finds
            # visit 001, reports success, and ships a catalog short those
            # exposures.  cloudef ran that way until 2026-09-12: `nvisits: 1`
            # against o002 visit 002 and o004 visits 002-015 cataloged 352 of
            # 792 crf frames and wrote only `..._visit001_...` products.
            # A dropped exposure has to stop the run (see the no-silent-frame-
            # drops rule), so compare against an unrestricted glob.
            _allv = _L.get_filenames(
                basepath, _filt, proposal_id, field, visitid='*',
                each_suffix=_resolve_each_suffix(options, _filt),
                module=_mod, pupil='clear', allow_empty=True)
            # jw{proposal:05d}{obs:03d}{visit:03d}_... -- visit is [10:13].
            # Only a frame whose visit token is three DIGITS can be placed
            # against the range; anything else (a test fixture's literal glob
            # token, a hand-named file) is left alone rather than reported as
            # an unplaceable drop.
            _missed = sorted(_m for _m in set(_allv) - set(_cf)
                             if os.path.basename(_m)[10:13].isdigit())
            if _missed:
                _vids = sorted({os.path.basename(_m)[10:13] for _m in _missed})
                raise ValueError(
                    f"[manual preflight] {len(_missed)} {_filt}/{_mod} frame(s) "
                    f"on disk fall outside visits 001-"
                    f"{nvisits[proposal_id][target]:03d} and would be dropped "
                    f"silently: visit id(s) {_vids}.  Raise `nvisits` for "
                    f"proposal {proposal_id} / {target} in fields.yaml to at "
                    f"least {max(int(_v) for _v in _vids)} -- it is the largest "
                    f"visit id in use, not the number of visits per "
                    f"observation.  Example: {os.path.basename(_missed[0])}")
    _drop_filters = assert_requested_filters_have_frames(
        {_filt: sum(len(_preflight_frames[(_mod, _filt)]) for _mod in modules)
         for _filt in filternames},
        target=target, proposal_id=proposal_id, field=field, basepath=basepath,
        each_suffix_for=lambda _f: _resolve_each_suffix(options, _f),
        label='manual preflight')
    if _drop_filters:
        filternames = [_f for _f in filternames if _f not in _drop_filters]
        print(f"[manual preflight] dropping {_drop_filters} from this run; "
              f"cataloging {filternames}", flush=True)
        if not filternames:
            # The drop emptied the list.  WHY it emptied decides whether that is
            # a failure, and the classifier has already decided: a band the
            # observation never took (`not-observed`) is DROPPED by design, and
            # re-escalating that here purely because the list happened to be
            # short gave the same fact two answers depending on list length --
            # F480M silently skipped inside an eleven-filter run, F480M a hard
            # error on its own.
            #
            # The short list is not hypothetical.  The per-filter finalize split
            # (`PER_FILTER_FINALIZE=1`) hands each finalize exactly ONE filter,
            # and a job that raises here leaves an `afterok` barrier that can
            # never be satisfied -- so one band the field never took would stall
            # the chain for every band it did.
            #
            # A WAIVED `declared-but-absent` band still raises: that waiver
            # exists so the run's OTHER bands produce, and there are none left.
            _verdicts = getattr(_drop_filters, 'verdicts', {})
            _not_observed = [_f for _f in _drop_filters
                             if _verdicts.get(_f) == 'not-observed']
            if len(_not_observed) == len(_drop_filters):
                print(f"[manual preflight] every requested filter "
                      f"({sorted(_drop_filters)}) is a band this observation "
                      f"never took, so there is nothing for this run to "
                      f"catalog.  Exiting without error -- the same verdict an "
                      f"eleven-filter run gives these bands, and the answer a "
                      f"per-filter finalize needs so it does not strand the "
                      f"phase barrier for the filters that DO exist.",
                      flush=True)
                return
            raise RequestedFilterHasNoFramesError(
                f"[manual preflight] every requested filter "
                f"({sorted(_drop_filters)}) resolved to zero frames and was "
                f"dropped, so this run has nothing to catalog.  A run with no "
                f"filters left must not report success.  "
                f"{sorted(set(_drop_filters) - set(_not_observed))} "
                f"was/were dropped as DECLARED-BUT-ABSENT under "
                f"ALLOW_ABSENT_REQUESTED_FILTER=1 -- that override exists so "
                f"the run's other bands still produce, and this run has none.")

    multifilter = len(filternames) > 1
    phases = ['m12', 'm3', 'm4', 'm5', 'm6']
    if multifilter:
        phases.append('m7')

    # MIRI tuning (2026-06-13).  MIRI imaging sits on dominant, structured
    # extended emission with low star/background contrast, so it needs a
    # different threshold schedule from NIRCam (same pipeline, small tweaks):
    #   (1) no cross-filter extra-deep search (drop m7) -- the bright extended
    #       background makes the union-of-filters seed unreliable;
    #   (2) higher detection thresholds in the early raw-image rounds
    #       (m12/m3/m4) so only high-confidence sources enter;
    #   (3) more aggressive (lower) thresholds on the background-subtracted
    #       rounds (m5/m6), where point sources finally stand out;
    #   (4) relaxed qfit vetting (extended background degrades qfit).
    # Applied per-phase to opts_phase below; auto-on for all-MIRI runs unless
    # --no-miri-tuning is given.
    is_miri = all(_L._instrument_from_filter(f) == 'MIRI' for f in filternames)
    miri_tuning = is_miri and not getattr(options, 'no_miri_tuning', False)
    if miri_tuning and 'm7' in phases:
        phases.remove('m7')   # tweak (1)

    print(f"MANUAL PIPELINE: phases={phases} filters={filternames} "
          f"modules={modules} miri_tuning={miri_tuning}", flush=True)

    # Extended-emission-dominated NIRCam fields (W51/Sickle/WD2): bright PAH/dust
    # nebulosity -- especially at long wavelengths -- spawns many spurious
    # DAOStarFinder detections that explode the source count and over-subtract.
    # Default the structure-noise prune to (1, 2): validated on the W51-main
    # F405N cutout to remove ~15% of detections (preferentially in bright
    # emission, dropped/kept SB ratio ~1.85) at ~zero net real-source loss vs the
    # SW F210M catalog.  Explicit --manual-struct-noise-x/-y override this.  MIRI
    # is skipped (its per-phase miri_tuning schedule sets these itself).
    if (not miri_tuning and _is_extended_emission(options)
            and float(getattr(options, 'struct_x', 0.0)) == 0.0
            and float(getattr(options, 'struct_y', 0.0)) == 0.0):
        options.struct_x = 1.0
        options.struct_y = 2.0
        print(f"  [{target}] extended-emission NIRCam field: defaulting "
              f"structure-noise prune to struct_x=1.0 struct_y=2.0 "
              f"(override with --manual-struct-noise-x/-y).", flush=True)

    # 10678/gc-treasury: 139 tiles share this tree, so the per-filter MERGED
    # catalogs are per-observation.  The spelling (both module-slot tokens)
    # lives in the module-level ``merged_catalog_path`` so a test can call it.
    def _merged_path(label, module, filt, resbgsub):
        return merged_catalog_path(cut_bp, label, module, filt,
                                   proposal_id, field,
                                   desat=options.desaturated,
                                   bgsub=options.bgsub, resbgsub=resbgsub,
                                   blur=options.blur)

    def _data_i2d_path(module, filt):
        return (f'{cut_bp}/{filt}/pipeline/{jw_prefix(proposal_id)}-o{field}_t001_'
                f'{_L._inst_token(filt)}_{pupil}-{filt.lower()}-{module}_data_i2d.fits')

    frame_cache = {}
    astrom_refcat_cache = {}  # lazy single-load of the checkpoint reference catalog
    bg_for_next = {}      # (module, filt) -> smoothed-bg path for the next phase
    resid_i2d_for_next = {}  # (module, filt) -> mergedcat residual i2d (detection image)
    prev_merged_for = {}  # (module, filt) -> (SkyCoord, iter_found array) for provenance
    # (module, filt) -> [(SkyCoord, flux)] cross-frame reconciled out-of-field
    # satstar fluxes, computed from m12's per-frame satstar catalogs and forwarded
    # to every later phase so far-detector (spike-less) fits are pinned to the
    # nearest-detector flux instead of mis-fitting scattered light.
    satstar_overrides = {}
    # (module, filt) -> [SkyCoord] out-of-field satstars that disagreed across
    # frames but had no detector diversity (single detector, spikes never in
    # FOV).  No trustworthy flux exists, so these are DROPPED (skipped, not
    # contributed) on every later phase to avoid a fake-background model.
    satstar_drops = {}
    overlap_total = 0

    # Optional partial start (e.g. an m7-only "finalize" job that reuses the
    # m12..m6 products written by per-filter jobs, so the big multifilter run can
    # be split into small queue-friendly per-filter jobs + one finalize).  The
    # ONLY cross-phase state a later phase consumes is the background map
    # (bg_for_next); reconstruct it from the previous phase's on-disk smoothed-bg
    # i2d.  m7's cross-band seed reads the previous VETTED catalogs from disk, and
    # frames re-scan because the start phase becomes phases[0].  satstar overrides
    # /drops from m12's reconcile ARE reconstructed from the persisted
    # *_satstar_reconciled_m12.fits (see the start_phase block below); the off-FOV
    # path also uses the Spitzer-prior _spitzer.reg + the model<=data clamp, which
    # load fresh each phase (believed to make the pins vestigial for off-FOV
    # stars, unverified).
    # --- per-frame fan-out controls (option C) ---------------------------------
    # These let one phase run as N independent per-exposure SLURM tasks
    # (--manual-skip-finalize) followed by a single barrier job
    # (--manual-finalize-only), chained across phases.  All default-off, so a
    # monolithic run is byte-for-byte unchanged.
    stop_after = (getattr(options, 'manual_stop_after_phase', '') or '').strip()
    skip_finalize = bool(getattr(options, 'manual_skip_finalize', False))
    finalize_only = bool(getattr(options, 'manual_finalize_only', False))
    if skip_finalize and finalize_only:
        raise ValueError("--manual-skip-finalize and --manual-finalize-only are "
                         "mutually exclusive.")
    _shard = (getattr(options, 'manual_frame_shard', '') or '').strip()
    shard_i, shard_n = 0, 1
    if _shard:
        try:
            shard_i, shard_n = (int(x) for x in _shard.split('/'))
        except (ValueError, TypeError):
            raise ValueError(f"--manual-frame-shard must be 'I/N'; got {_shard!r}")
        if not (shard_n >= 1 and 0 <= shard_i < shard_n):
            raise ValueError(f"--manual-frame-shard 'I/N' needs N>=1 and 0<=I<N; "
                             f"got {_shard!r}")
    sharded = shard_n > 1
    # Per-frame completion markers: a fan-out worker writes one per (frame,phase)
    # on success; the finalize job verifies every candidate frame has its marker
    # before merging (so a silently dropped exposure HARD-CRASHES, never slips
    # through -- mirrors the in-memory frame-completeness guard).
    _marker_dir = os.path.join(cut_bp, 'catalogs', '_perframe_markers')
    if skip_finalize or finalize_only:
        os.makedirs(_marker_dir, exist_ok=True)

    # MODULE COVERAGE.  The finalize reports success for whatever `--modules` it
    # was handed; nothing compared that list against the field, so a truncated
    # argument stamped a half-field catalog complete (#734).  Ask the FRAMES,
    # not only the catalogs: fan-out and finalize take MODULES from one exported
    # variable in one wrapper, so a truncation truncates both and a
    # catalogs-only check sees only what the truncated fan-out wrote -- which is
    # the state every fresh tile is in on its first m12.  `module='merged'`
    # expands in `get_filenames` to every detector token, so this enumerates
    # what the field HAS rather than what this run asked for; the per-frame m2
    # catalogs are still consulted inside, for a tree whose frames retention has
    # removed.  Before any merging, and once per run rather than once per phase.
    if finalize_only:
        _cov_frames = {}
        for _filt in filternames:
            _all = []
            for _vid in range(1, nvisits[proposal_id][target] + 1):
                _all.extend(_L.get_filenames(
                    basepath, _filt, proposal_id, field,
                    visitid=f'{_vid:03d}',
                    each_suffix=_resolve_each_suffix(options, _filt),
                    module='merged', pupil='clear', allow_empty=True))
            _cov_frames[_filt] = sorted(set(_all))
        assert_finalize_covers_disk_modules(
            cut_bp, modules, filternames, 'm2', options,
            obs_token=_L.obs_token(proposal_id, field),
            label='finalize-only', frames_by_filter=_cov_frames)

    def _marker_path(filename, detector, filt, phase, kind='ok', merge=None):
        return perframe_marker_path(_marker_dir, filename, detector, filt,
                                    phase, kind, merge)

    orig_last_phase = phases[-1]

    start_phase = (getattr(options, 'manual_start_phase', '') or '').strip()
    # Explicit ordering guard: with both set, start must not come after stop.
    # Without this the downstream slice (phases[_si:] then stop check) only
    # raises a cryptic "not in remaining phases", which reads as a typo rather
    # than the real out-of-order mistake.  m8 is a standalone phase (not in the
    # m12..m7 list) and handled separately below, so skip it here.
    if (start_phase and start_phase != 'm8' and stop_after
            and start_phase in phases and stop_after in phases
            and phases.index(start_phase) > phases.index(stop_after)):
        raise ValueError(
            f"--manual-start-phase={start_phase!r} comes after "
            f"--manual-stop-after-phase={stop_after!r} in {phases}; "
            f"start must be at or before stop.")
    if start_phase == 'm8':
        # Standalone forced cross-band fill: m7 is already done; reconstruct the
        # context from disk (frame_cache, bg_for_next, satstar) and run m8 only.
        _m8_partial = bool(getattr(options, 'manual_m8_partial', False))
        if not multifilter and not _m8_partial:
            raise ValueError(
                "--manual-start-phase=m8 requires multifilter (>=2 filters) unless "
                "--manual-m8-partial (single-band partial fill, merged later by "
                "scripts/reduction/m8_merge_partials.py)")
        if _m8_partial and len(filternames) != 1:
            # The partial path fills exactly one band and labels the output by it
            # (resbgsub_m8_partial_<FILT>); >1 filter would mislabel the file and
            # silently produce a multi-band catalog the merger cannot overlay.
            raise ValueError(
                f"--manual-m8-partial fills ONE band per job; got "
                f"--filternames={list(filternames)}.  Run one filter per partial "
                f"job and combine with scripts/reduction/m8_merge_partials.py.")
        import copy as _copy
        opts_phase = _copy.copy(options)
        opts_phase.iteration_label = 'm7'
        opts_phase.seed_catalog = ''
        opts_phase.use_iter3_residual_bg = True
        for _mod in modules:
            for _filt in filternames:
                _cframes = []
                for _vid in range(1, nvisits[proposal_id][target] + 1):
                    _cframes.extend(sorted(_L.get_filenames(
                        basepath, _filt, proposal_id, field,
                        visitid=f'{_vid:03d}',
                        each_suffix=_resolve_each_suffix(options, _filt),
                        module=_mod, pupil='clear', allow_empty=True)))
                frame_cache[(_mod, _filt)] = _cframes
                _bg = _reconstruct_smoothed_bg_path(
                    cut_bp, proposal_id, field, _mod, _filt, 'm7', options, pupil)
                if os.path.exists(_bg):
                    bg_for_next[(_mod, _filt)] = _bg
                else:
                    print(f"manual [m8]: m7 smoothed-bg missing for {_filt}/{_mod}: "
                          f"{_bg}", flush=True)
                _satp = _satstar_reconciled_path(cut_bp, _mod, _filt)
                _ovr, _drp = _reconstruct_reconciled_satstars(_satp)
                if _ovr:
                    satstar_overrides[(_mod, _filt)] = _ovr
                if _drp:
                    satstar_drops[(_mod, _filt)] = _drp
        # The cross-band MERGED catalog is written by merge_daophot with
        # naming.merged_catalog_obs_token (its `_obssuf`), NOT the PER-FRAME
        # token.  They differ for exactly the PER_OBS_MERGED_FIELDS entries:
        # brick's 2221/001 and 1182/004 spell '' per-frame but '_o001'/'_o004'
        # merged.  Reading with the per-frame spelling did not fail loudly -- it
        # matched a STALE untokened sibling from before #597, and the m8 forced
        # fill inherited that file's TEN bands under an _o001 name (#661).
        # Spell it the way the writer does, PSF token included (#1197).
        for module in modules:
            _xb = crossband_merged_path(cut_bp, 'm7', module, proposal_id, field)
            if not os.path.exists(_xb):
                print(f"manual [m8]: m7 merged catalog not found (module={module}): "
                      f"{_xb}", flush=True)
                continue
            if _m8_partial:
                # one band per job -> partial catalog (only this band's columns
                # are meaningful); m8_merge_partials.py overlays them onto _xb.
                _tag = '-'.join(filternames)
                _m8 = crossband_merged_path(cut_bp, f'm8_partial_{_tag}', module,
                                            proposal_id, field, psf_token='')
            else:
                _m8 = crossband_merged_path(cut_bp, 'm8', module, proposal_id,
                                            field, psf_token='')
            from jwst_gc_pipeline.photometry import forced_fill as _ff

            def _frames_for(filt, _module=module):
                return frame_cache.get((_module, filt), [])

            def _builder_for(filt, _module=module):
                _resbg = bg_for_next.get((_module, filt))

                def _b(filename):
                    return _ff._frame_args_from_filename(
                        filename, options=opts_phase, filt=filt,
                        field=field, basepath=basepath,
                        proposal_id=proposal_id, bg_boxsizes=bg_boxsizes,
                        pupil=pupil, resbg_path=_resbg,
                        satstar_overrides=satstar_overrides,
                        satstar_drops=satstar_drops, module=_module,
                        satstar_label='m7')
                return _b

            _ff.run_forced_crossband_fill(
                _xb, _m8, filternames=list(filternames), module=module,
                frames_for=_frames_for,
                prepare_frame=_prepare_frame_for_photometry,
                frame_arg_builder_for=_builder_for,
                nsigma=float(getattr(options, 'forced_fill_nsigma', 3.0)),
                n_procs=int(getattr(options, 'forced_fill_procs', 1) or 1),
                bkg_scatter=bool(getattr(options, 'forced_fill_bkg_scatter', False)),
                nbrsub=bool(getattr(options, 'forced_fill_nbrsub', False)),
                frame_products=functools.partial(
                    _final_phase_frame_products, merge_label=module),
                nrand=int(getattr(options, 'forced_fill_nrand', 0) or 0))
            # Partial fill writes one band only -> dedup waits for the merge
            # (scripts/reduction/m8_merge_partials.py); a full m8 dedups here.
            if not _m8_partial:
                _maybe_dedup_m8(_m8, options, label='m8')
            _all_crf = [f for _v in frame_cache.values() for f in _v]
            _stamp_catalog_provenance(
                _m8, 'm8', options,
                parent_paths={'m7': _xb, 'imaging': _all_crf})
        print(f"MANUAL PIPELINE DONE: m8-only forced fill, phases=[m8]", flush=True)
        return

    if start_phase:
        if start_phase not in phases:
            raise ValueError(f"--manual-start-phase={start_phase!r} not in phases "
                             f"{phases} (multifilter={multifilter})")
        _si = phases.index(start_phase)
        if _si > 0:
            _prev = phases[_si - 1]
            _prev_label = 'm2' if _prev == 'm12' else _prev
            _prev_resbgsub = _prev in ('m5', 'm6', 'm7')
            for module in modules:
                for filt in filternames:
                    # Use _prev_label (m12 -> m2) so the on-disk token matches how
                    # the m12 phase wrote its products (merge_label='m2'); passing
                    # raw _prev='m12' looks for a nonexistent *_m12_* bg and crashes
                    # any per-frame job that starts at m3.
                    _bg = _reconstruct_smoothed_bg_path(
                        cut_bp, proposal_id, field, module, filt, _prev_label, options, pupil)
                    _bg = _start_phase_prev_smoothed_bg(
                        start_phase, _prev, _bg, filt, module)
                    if _bg is not None:
                        bg_for_next[(module, filt)] = _bg
                    # mergedcat residual i2d (detection image for m4..m6 seed)
                    _ri = _reconstruct_resid_i2d_path(
                        cut_bp, proposal_id, field, module, filt, _prev_label, options, pupil)
                    if os.path.exists(_ri):
                        resid_i2d_for_next[(module, filt)] = _ri
                    # iter_found provenance from the prior merged catalog
                    _pm = _reconstruct_prev_merged(
                        _merged_path(_prev_label, module, filt, _prev_resbgsub))
                    if _pm is not None:
                        prev_merged_for[(module, filt)] = _pm
                    # m12-reconciled out-of-FOV satstar overrides/drops
                    _ov, _dr = _reconstruct_reconciled_satstars(
                        _satstar_reconciled_path(cut_bp, module, filt))
                    if _ov:
                        satstar_overrides[(module, filt)] = _ov
                    if _dr:
                        satstar_drops[(module, filt)] = _dr
                    print(f"manual [start={start_phase}]: reused {_prev} state for "
                          f"{filt}/{module} (bg, resid_i2d={'y' if os.path.exists(_ri) else 'n'}, "
                          f"prev_merged={'y' if _pm is not None else 'n'}, "
                          f"satstar_ovr={len(_ov)}, satstar_drop={len(_dr)})", flush=True)
        phases = phases[_si:]
        print(f"MANUAL PIPELINE: partial start at {start_phase}; phases now "
              f"{phases}", flush=True)

    if stop_after:
        if stop_after not in phases:
            raise ValueError(f"--manual-stop-after-phase={stop_after!r} not in "
                             f"remaining phases {phases}")
        phases = phases[:phases.index(stop_after) + 1]
        print(f"MANUAL PIPELINE: stop after {stop_after}; phases now {phases}",
              flush=True)

    # The merged-catalog MODEL i2d is a display-only 192-frame resample; only the
    # FINAL phase's is staged/read, so intermediate phases skip it by default
    # (--manual-keep-intermediate-model-i2d restores writing it every phase).
    _final_phase = phases[-1] if phases else None
    _keep_all_model_i2d = getattr(options, 'manual_keep_intermediate_model_i2d', False)
    # ... and of the final phase's, only the merged module's is staged.
    _final_model_i2d_modules = final_phase_model_i2d_modules(
        modules, getattr(options, 'manual_model_i2d_all_modules', False))

    for phase in phases:
        catalog_recipes.apply_for_phase(options, phase)
        # iter3 (m3) and iter4 (m4) fit the RAW frames; m4 produces the first
        # background map.  Background subtraction in the fit begins at iter5 (m5).
        resbgsub = phase in ('m5', 'm6', 'm7')
        merge_label = 'm2' if phase == 'm12' else phase
        # output path -> merge label, for every label of this phase
        # (claim_perframe_outputs: the cross-label collision guard)
        _phase_output_owner = {}
        opts_phase = copy.copy(options)
        opts_phase.iteration_label = merge_label
        opts_phase.seed_catalog = ''
        opts_phase.use_iter3_residual_bg = resbgsub

        if miri_tuning:
            # Prominence-gate threshold (drives BOTH MIRI prominence gates -- the
            # per-frame _manual_phot_pass reject and the per-obs
            # _filter_extended_emission vetting, both read
            # opts_phase.miri_prominence_snr).  Three modes, in priority order:
            #   1. MIRI_PROM_SNR set -> flat threshold (all phases).
            #   2. MIRI_PROM_SNR_PROGRESSIVE=1 -> loosen the threshold across
            #      iterations: STRICT on the raw, emission-heavy early rounds
            #      (m12/m3/m4) where a low cut would seed emission false sources,
            #      LOOSE on the late bg-subtracted residual rounds (m5/m6) where
            #      the emission is already removed and faint stars are trustworthy
            #      -- so the final catalog recovers the faintest real stars without
            #      ever propagating early-round emission seeds.  Schedule endpoints
            #      env-tunable (MIRI_PROM_SNR_HI raw, MIRI_PROM_SNR_LO m6).
            #   3. otherwise the prior flat default (5).
            # With the neighbour-robust prominence real stars score ~16, emission ~5.
            if os.environ.get('MIRI_PROM_SNR') is not None:
                opts_phase.miri_prominence_snr = float(os.environ['MIRI_PROM_SNR'])
            elif int(os.environ.get('MIRI_PROM_SNR_PROGRESSIVE', 0)):
                _phi = float(os.environ.get('MIRI_PROM_SNR_HI', 8.0))
                _plo = float(os.environ.get('MIRI_PROM_SNR_LO', 3.0))
                _prom_sched = {'m12': _phi, 'm3': _phi,
                               'm4': 0.5 * (_phi + _plo),
                               'm5': _plo + 0.5 * (_phi - _plo) * 0.5,
                               'm6': _plo}
                opts_phase.miri_prominence_snr = _prom_sched.get(phase, _plo)
            else:
                opts_phase.miri_prominence_snr = mopt(options, 'miri_prominence_snr')
            print(f"  [miri_tuning {phase}] prominence_snr="
                  f"{opts_phase.miri_prominence_snr:g}", flush=True)
            # tweak (2): raise thresholds on the raw-image rounds (m12/m3/m4)
            # tweak (3): lower them on the background-subtracted rounds (m5/m6)
            # tweak (4): relax qfit vetting everywhere for MIRI
            base_first = float(mopt(options, 'local_snr_threshold'))
            base_iter2 = float(mopt(options, 'manual_iter2_local_snr'))
            base_extsnr = float(mopt(options, 'manual_ext_local_snr_min'))
            base_qfit = float(mopt(options, 'manual_ext_qfit_max'))
            if phase in ('m12', 'm3', 'm4'):
                opts_phase.local_snr_threshold = max(base_first, 8.0)
                opts_phase.manual_iter2_local_snr = max(base_iter2, 6.0)
                opts_phase.manual_ext_local_snr_min = max(base_extsnr, 8.0)
                # high-purity structure-noise prune on the raw rounds
                opts_phase.struct_x = 5.0
                opts_phase.struct_y = 8.0
                # coarse-bg detection: the raw rounds detect on a 51px-median-
                # subtracted image so bright stars on the very high (but smooth)
                # MIRI background are not lost to the global pedestal.  51px beats
                # 101px (median peak/ERR 35.7 vs 18.5); captures 24/34
                # hand-selected unsaturated stars, the rest via the satstar path.
                opts_phase.coarse_bg_box = 51
            elif phase in ('m5', 'm6'):
                opts_phase.manual_iter2_local_snr = min(base_iter2, 3.0)
                opts_phase.manual_ext_local_snr_min = min(base_extsnr, 3.0)
                # background already subtracted -> structure noise is lower;
                # relax the prune to recover faint point sources (tweak 3).
                # The legacy MEAN-of-squares structure_noise was contaminated by
                # the point sources themselves (a bright residual wing / neighbour
                # spikes the 51px window), dropping ~80% of real faint point
                # sources here (cloudc F770W m6: 2520->583, 1311 point-like lost;
                # AG 2026-06-28).  Switch to the spike-immune sliding-MAD metric
                # (struct_robust) -- valid because the bright sources are already
                # subtracted on m5/m6 -- and raise struct_y to 8 (MAD is
                # smaller-magnitude than the RMS): point-like retention 22%->76%.
                opts_phase.struct_x = 3.0
                opts_phase.struct_y = 8.0
                opts_phase.struct_robust = True
                # bg already subtracted & trustworthy -> no coarse-bg detection
                opts_phase.coarse_bg_box = 0
            opts_phase.manual_ext_qfit_max = max(base_qfit, 0.4)
            print(f"  [miri_tuning {phase}] first_snr="
                  f"{mopt(opts_phase, 'local_snr_threshold')} iter2_snr="
                  f"{opts_phase.manual_iter2_local_snr} ext_snr_min="
                  f"{opts_phase.manual_ext_local_snr_min} qfit_max="
                  f"{opts_phase.manual_ext_qfit_max}", flush=True)

        for module in modules:
            for filt in filternames:
                prev_seed = None
                resbg_path = None
                # AUTO seed switches for this band (own-band m7 seed, loose
                # roundness window); see _phase_seed_switches
                _m7_own_band, _sround_loose = _phase_seed_switches(opts_phase, filt)
                # End-slot observation tokens on the vetted (_vtok) and
                # combined (_combsuf) catalog names: MIRI multi-obs targets and
                # gc2211 vet per observation, the per-obs-MERGED proposals
                # (10678) inherit the module-slot token instead, and everything
                # else gets ''.  The rule lives in naming.vetted_obs_tokens so a
                # test can call it; its docstring carries each case.
                _vtok, _combsuf = vetted_obs_tokens(proposal_id, field,
                                                    filtername=filt,
                                                    module=module)
                # m3..m6 seed = vetted previous catalog UNION daofind on a
                # progressively cleaner i2d (per PSFPhotometryPlan2026-06-09):
                #   iter3(m3): raw i2d                        fit RAW frames
                #   iter4(m4): residual i2d (m3)              fit RAW frames
                #   iter5(m5): residual i2d (m4) - bg (m4)    fit bg-sub frames
                #   iter6(m6): residual i2d (m5) - bg (m5)    fit bg-sub frames
                #   iter7(m7): cross-filter seed             fit bg-sub frames
                # resid_i2d_for_next/bg_for_next hold the PRIOR phase's products.
                vetted_prev = None
                det_i2d = None
                bg_sub = None
                # the catalog whose replaced_saturated rows the bright window's
                # satstar exclusion keeps away from (m7: the band's own m6 vetted)
                _satref = None
                # cross-band forced seed inputs (m7 own-band seed only): the
                # other bands' m6 vetted catalogs and this band's own
                _xb_other, _xb_own = [], None
                if phase == 'm3':
                    vetted_prev = _merged_path('m2', module, filt, False).replace('.fits', f'{_vtok}_vetted.fits')
                    det_i2d = _data_i2d_path(module, filt)          # raw i2d
                    resbg_path = None                                # RAW frames
                elif phase == 'm4':
                    vetted_prev = _merged_path('m3', module, filt, False).replace('.fits', f'{_vtok}_vetted.fits')
                    det_i2d = resid_i2d_for_next.get((module, filt))  # m3 residual
                    resbg_path = None                                # RAW frames
                elif phase == 'm5':
                    vetted_prev = _merged_path('m4', module, filt, False).replace('.fits', f'{_vtok}_vetted.fits')
                    det_i2d = resid_i2d_for_next.get((module, filt))  # m4 residual
                    bg_sub = bg_for_next.get((module, filt))          # minus m4 bg
                    resbg_path = bg_for_next.get((module, filt))      # fit on bg-sub frames
                elif phase == 'm6':
                    vetted_prev = _merged_path('m5', module, filt, True).replace('.fits', f'{_vtok}_vetted.fits')
                    det_i2d = resid_i2d_for_next.get((module, filt))  # m5 residual
                    bg_sub = bg_for_next.get((module, filt))          # minus m5 bg
                    resbg_path = bg_for_next.get((module, filt))      # fit on bg-sub frames
                elif phase == 'm7':
                    prev_seed = _build_crossband_seed(cut_bp, modules, filternames, options)
                    resbg_path = bg_for_next.get((module, filt))      # bg from m6
                    # cross-band seed UNION this band's own m6 vetted catalog,
                    # plus daofind on the m6 residual - m6 bg (as m6 does on
                    # m5's): see _build_m7_band_seed.  AUTO by default
                    # (_auto_m7_seed_own_band); off -> cross-band only.
                    if _m7_own_band:
                        _own = [q for _m, _f, q in crossband_seed_inputs(
                                    cut_bp, modules, filternames, options)
                                if _m == module and _f == filt]
                        if _own:
                            # NOT vetted_prev: that feeds the resume's seed
                            # provenance, and this derived file is rewritten
                            # every run (its inputs, _own and the m6 mosaics,
                            # are already listed there).
                            prev_seed = _build_m7_band_seed(
                                prev_seed, _own[0], filt, module,
                                max_sep_mas=float(mopt(opts_phase, 'manual_crossband_seed_max_sep_mas')),
                                companion_fwhm=float(mopt(opts_phase, 'manual_m7_seed_own_band_companion_fwhm')),
                                companion_max_ratio=float(mopt(opts_phase, 'manual_m7_seed_own_band_companion_max_ratio')),
                                companion_keep_snr=band_mopt(
                                    opts_phase, 'manual_m7_seed_own_band_companion_keep_snr',
                                    filt, label=f'{phase}:{filt}'),
                                companion_keep_fwhm=float(mopt(opts_phase, 'manual_m7_seed_own_band_companion_keep_fwhm')),
                                dedup_fwhm=float(mopt(opts_phase, 'manual_m7_seed_dedup_fwhm')),
                                label=f'{phase}:{filt}')
                            det_i2d = resid_i2d_for_next.get((module, filt))  # m6 residual
                            bg_sub = bg_for_next.get((module, filt))          # minus m6 bg
                            _satref = _own[0]
                            _xb_own = _own[0]
                            _xb_other = [q for _m, _f, q in crossband_seed_inputs(
                                             cut_bp, modules, filternames, options)
                                         if _m == module and _f != filt]
                        else:
                            print(f"manual [m7]: no m6 vetted {filt} catalog for "
                                  f"the own-band seed; cross-band seed only", flush=True)

                if phase in ('m3', 'm4', 'm5', 'm6') or (phase == 'm7' and det_i2d):
                    det_i2d = det_i2d or _data_i2d_path(module, filt)  # fallback
                    # the catalog the i2d detections are added to: the
                    # previous phase's vetted catalog, or m7's band seed
                    _aug_base = prev_seed if phase == 'm7' else vetted_prev
                    # the bright window is for the final seed only; its ERR S/N
                    # and fraction floors are the values of this band (read before
                    # the try: a bad value must stop the run, not be swallowed by
                    # the except)
                    _rb_max = (float(mopt(opts_phase, 'manual_seed_round_bright_max'))
                               if phase == 'm7' else 0.0)
                    _rb_snr = band_mopt(opts_phase, 'manual_seed_round_bright_snr_min', filt,
                                        label=f'{phase}:{filt}' if _rb_max > 0 else None)
                    _rb_frac = band_mopt(opts_phase, 'manual_seed_round_bright_frac_min', filt,
                                         label=f'{phase}:{filt}' if _rb_max > 0 else None)
                    # the cross-band forced seed floor of this band (m7 only),
                    # also read and checked before the try
                    _xb_det = (band_mopt(opts_phase, 'manual_m7_seed_crossband_forced_det_min',
                                         filt, label=f'{phase}:{filt}')
                               if phase == 'm7' else 0.0)
                    if _xb_det > 0:
                        _saturated_disc_radius_as(np.zeros(0), filt)  # ValueError: no disc fit
                    try:
                        _sround = float(mopt(opts_phase, 'manual_seed_round_max'))
                        prev_seed = _build_i2d_augmented_seed(
                            det_i2d, _aug_base, filt,
                            local_snr_min=float(mopt(opts_phase, 'manual_ext_local_snr_min')),
                            roundlo=-_sround, roundhi=_sround,
                            round_loose_max=_sround_loose,
                            round_loose_prom_min=float(mopt(opts_phase, 'manual_seed_round_loose_prom_min')),
                            round_bright_max=_rb_max,
                            round_bright_snr_min=_rb_snr,
                            round_bright_prom_min=float(mopt(opts_phase, 'manual_seed_round_bright_prom_min')),
                            round_bright_frac_min=_rb_frac,
                            round_bright_width_min=float(mopt(opts_phase, 'manual_seed_round_bright_width_min')),
                            round_bright_satstar_excl_px=float(mopt(opts_phase, 'manual_seed_round_bright_satstar_excl_px')),
                            satstar_ref_path=_satref,
                            data_i2d_path=_data_i2d_path(module, filt),
                            crossband_forced_det_min=_xb_det,
                            crossband_forced_paths=_xb_other,
                            crossband_forced_satref_path=_xb_own,
                            sharplo=float(mopt(opts_phase, 'manual_seed_sharp_lo')),
                            sharphi=float(mopt(opts_phase, 'manual_seed_sharp_hi')),
                            bg_subtract_path=bg_sub,
                            # Structure-noise prune / coarse-bg detection.  For
                            # MIRI the miri_tuning block sets opts_phase.struct_x/y
                            # and coarse_bg_box per phase (5/8 & 51 on raw rounds,
                            # 3/4 on bg-subtracted rounds).  For NIRCam they come
                            # straight from options (the --manual-struct-noise-x/-y
                            # and --manual-coarse-bg-box flags), defaulting to 0 so
                            # the default NIRCam pipeline is unchanged; set them to
                            # enable the prune on extended-emission fields.
                            struct_x=float(getattr(opts_phase, 'struct_x', 0.0)),
                            struct_y=float(getattr(opts_phase, 'struct_y', 0.0)),
                            struct_robust=bool(getattr(opts_phase, 'struct_robust', False)),
                            coarse_bg_box=int(mopt(opts_phase, 'coarse_bg_box')),
                            # emission-noise-floor detection: ext-emission NIRCam
                            # only (MIRI has its own coarse-bg/struct schedule).
                            # Applied to the COADD seed only when explicitly opted
                            # in (--manual-detect-noise-floor-i2dseed): per-frame-
                            # only leaves the coadd seed at the full-depth threshold
                            # so faint-on-emission stars the per-frame passes miss
                            # are still recovered here.
                            noise_floor_box=(int(mopt(options, 'detect_noise_floor_box'))
                                             if (not miri_tuning and str(target).lower()
                                                 in _EXTENDED_EMISSION_TARGETS
                                                 and int(mopt(options, 'detect_noise_floor_i2dseed')))
                                             else 0),
                            noise_floor_k=float(mopt(options, 'detect_noise_floor_k')),
                            label=f'{phase}:{filt}')
                    except Exception as ex:
                        print(f"manual [{phase}]: i2d-augmented seed failed ({ex}); "
                              f"using {os.path.basename(_aug_base)}", flush=True)
                        prev_seed = _aug_base

                # SEED PROVENANCE for the fan-out resume.  Everything this phase
                # fits against that the PREVIOUS phase's finalize wrote.  A
                # marker older than any of these is a receipt for a fit against
                # a seed that has since been replaced -- see
                # `_marker_is_current`.  The DERIVED seed files (prev_seed) are
                # deliberately absent: every shard rebuilds them at the same
                # path on every run, so their mtime is always "now".
                _seed_inputs = [q for q in (vetted_prev, det_i2d, bg_sub,
                                            resbg_path) if q]
                # cross-epoch seed (off unless --xepoch-field): the other
                # epoch's m7 vetted merged catalog, a seed input like the rest
                xepoch_seed = (xepoch_seed_catalog_path(opts_phase, filt)
                               if phase == 'm7' else None)
                if phase == 'm7':
                    _seed_inputs += [q for _m, _f, q in crossband_seed_inputs(
                        cut_bp, modules, filternames, options)]
                    if xepoch_seed:
                        _seed_inputs.append(xepoch_seed)
                        print(f"manual [m7] {filt}/{module}: cross-epoch seed "
                              f"{xepoch_seed} (keep_in_fit)", flush=True)

                # candidate frames (scan on first phase, cache thereafter)
                if phase == phases[0]:
                    # Same scan the preflight above already ran (same basepath,
                    # each_suffix, module and visit sweep); reuse it rather than
                    # globbing every filter's pipeline directory a second time.
                    candidate_frames = list(_preflight_frames[(module, filt)])
                else:
                    candidate_frames = frame_cache.get((module, filt), [])

                # MIRI FAKE-STAR FIX (2026-06-23): the satstar seed gate's
                # strongest, FIELD-GENERAL phantom rejection (coadd prominence /
                # core / concentration -- RELATIVE metrics that separate a fake on
                # smooth emission from a real saturated star regardless of field
                # brightness) needs the deep detection coadd ``_data_i2d``.  On a
                # field's FIRST run that coadd did not exist yet (it used to be
                # built only by the later mosaic step), so the gate fell back to
                # per-frame data and FAKE bright satstars survived (2526 cloud-c
                # filament: satstar flux 4.4e6 on data ~340; prom 1.6/conc 1.2 on
                # the coadd would have rejected it outright).  Build the coadd
                # ONCE up front from the input frames so EVERY per-frame satstar
                # fit gets the coadd gate.  Cheap vs the fits; skipped if present.
                if (phase == phases[0] and module == 'mirimage'
                        and candidate_frames):
                    _det_i2d = _data_i2d_path(module, filt)
                    if not os.path.exists(_det_i2d):
                        try:
                            _L.mosaic_cutout_input_data(
                                basepath, filt, proposal_id, field, module,
                                label=phase, pupil='clear',
                                input_files=candidate_frames)
                            print(f"[manual] built detection coadd for satstar "
                                  f"gate: {_det_i2d}", flush=True)
                        except Exception as _cex:
                            print(f"[manual] could not build detection coadd "
                                  f"{_det_i2d} ({_cex}); satstar gate falls back "
                                  f"to per-frame data", flush=True)

                # Build per-frame work units.  Per-frame fits within a phase
                # are independent (phase-level dependencies only); parallelize
                # them across N workers when ``--parallel-workers > 1``.
                frame_args = []
                for filename in candidate_frames:
                    # Split the BASENAME.  These indices count underscores from
                    # the left, so any underscore in the DIRECTORY shifts every
                    # one of them: with a basepath of `.../gc2211_o023/`,
                    # `filename.split("_")[0][-3:]` read '211' out of the path
                    # and the detector slot picked up '00001'.  Every frame of a
                    # filter then shared one identity, and the collision guard
                    # below -- correctly -- aborted the run.  Fields whose
                    # directory carries an underscore are ordinary now
                    # (`gc2211_o023`, `cloudef_controlfield`).
                    _base = os.path.basename(filename)
                    exposure_id = _base.split("_")[2]
                    visit_id = _base.split("_")[0][-3:]
                    vgroup_id = _base.split("_")[1]
                    file_detector = _base.split("_")[3]
                    # JOINT multi-obs runs (field like '002-998'): two observations
                    # can share visit+vgroup+exposure -- e.g. sgrb2 obs998 ("redo")
                    # reused obs002's mosaic tile numbers, so both map to tile 02101
                    # visit 001.  The per-frame output identity is named by the
                    # joint FIELD token (o002-998 for both), so the obs is otherwise
                    # lost and the two frames collide (overwrite).  Fold the per-frame
                    # observation number into vgroup_id so the name + collision key
                    # stay unique; the merge globs vgroup* so it still finds both.
                    # Single-obs runs (no '-') are unchanged.
                    if '-' in str(field):
                        obs_id = _base.split("_")[0][-6:-3]
                        vgroup_id = f'{obs_id}{vgroup_id}'
                    # Per-frame products MUST be named by the actual DETECTOR, never
                    # the (coarser) requested module.  Otherwise SW exposures whose
                    # 4 detectors (nrcb1-4) share visit+vgroup+exp collapse to one
                    # filename (module='nrcb') and 3 of 4 are silently overwritten,
                    # holing the residual/model mosaics and dropping detections from
                    # the merge.  The merged-module products downstream still glob
                    # all detector variants for module='nrcb'.
                    file_module = file_detector
                    frame_args.append({
                        'options': opts_phase, 'filtername': filt,
                        'module': file_module, 'detector': file_detector,
                        'field': field, 'basepath': basepath,
                        'filename': filename, 'proposal_id': proposal_id,
                        'manual_phase': phase,
                        'exposurenumber': int(exposure_id),
                        'visit_id': visit_id, 'vgroup_id': vgroup_id,
                        'bg_boxsizes': bg_boxsizes,
                        'use_webbpsf': True, 'pupil': pupil,
                        'prev_seed_catalog': prev_seed,
                        'resbg_path': resbg_path,
                        'satstar_flux_overrides': satstar_overrides.get((module, filt)),
                        'satstar_flux_drops': satstar_drops.get((module, filt)),
                        # the pass's label: names the m3..m7 per-frame
                        # products (naming.perframe_label_token)
                        'merge_label': module,
                        'xepoch_seed_catalog': xepoch_seed,
                    })

                # Collision guard: every frame's per-frame output identity
                # (visit+vgroup+exp+detector) MUST be unique, else two frames write
                # the same file and one is silently overwritten (= data loss).
                _ident = {}
                for a in frame_args:
                    k = (a['visit_id'], a['vgroup_id'], a['exposurenumber'], a['module'])
                    _ident.setdefault(k, []).append(a['filename'])
                _collisions = {k: v for k, v in _ident.items() if len(v) > 1}
                if _collisions:
                    _msg = '\n'.join(
                        f"    {k} <- " + ', '.join(os.path.basename(f) for f in v)
                        for k, v in _collisions.items())
                    raise RuntimeError(
                        f"manual [{phase}] {filt}/{module}: per-frame output name "
                        f"COLLISION -- {len(_collisions)} (visit,vgroup,exp,detector) "
                        f"keys map to >1 input frame; outputs would silently "
                        f"overwrite each other.  Aborting:\n{_msg}")
                # ...and across LABELS: the module pass and the merged pass of
                # one frame must not write one path at m3..m7.  Checked on the
                # full (pre-shard) frame list, before any fit.
                claim_perframe_outputs(
                    _phase_output_owner, merge_label, module, filt,
                    [_predicted_perframe_catalog(cut_bp, a, opts_phase,
                                                 merge_label, module)
                     for a in frame_args])

                max_workers = max(1, int(getattr(options, 'parallel_workers', 1) or 1))
                _is_cutout = bool(getattr(options, 'cutout_region', ''))
                overlapping_now = []
                no_overlap = []   # frames that legitimately miss a cutout region
                failures = []     # (filename, err) -- ANY of these aborts the run
                # Full candidate set (pre-shard) for the finalize completeness check.
                all_frames = [a['filename'] for a in frame_args]

                if finalize_only:
                    # Barrier job: do NOT fit.  Require every candidate frame to
                    # carry a completion marker written by a fan-out worker; a
                    # missing marker = a silently dropped exposure -> HARD-CRASH.
                    _missing_marker = []
                    for fn in all_frames:
                        # per-frame products keyed by detector; try the pre-#562
                        # spelling too, or a marker written by an earlier fan-out
                        # reads as a dropped exposure and hard-crashes below.
                        _dets = _perframe_detector_tokens(fn)
                        if any(os.path.exists(_marker_path(fn, _det, filt, phase,
                                                           'ok', merge=module))
                               or os.path.exists(
                                   _marker_path(fn, _det, filt, phase, 'ok'))
                               for _det in _dets):
                            overlapping_now.append(fn)
                        elif any(os.path.exists(_marker_path(fn, _det, filt, phase,
                                                             'nooverlap',
                                                             merge=module))
                                 or os.path.exists(
                                     _marker_path(fn, _det, filt, phase,
                                                  'nooverlap'))
                                 for _det in _dets):
                            no_overlap.append((fn, 'no-overlap (marker)'))
                        else:
                            _missing_marker.append(fn)
                    if _missing_marker:
                        raise RuntimeError(
                            f"manual [{phase}] {filt}/{module}: --manual-finalize-only "
                            f"found {len(_missing_marker)} candidate frame(s) with NO "
                            f"completion marker -- the per-frame fan-out did not finish "
                            f"them (a dropped exposure corrupts the catalog).  Re-run "
                            f"the missing shard(s):\n"
                            + '\n'.join(f"    {os.path.basename(m)}" for m in sorted(_missing_marker)))
                    print(f"manual [{phase}] {filt}/{module}: finalize-only verified "
                          f"{len(overlapping_now)} frame markers "
                          f"({len(no_overlap)} no-overlap)", flush=True)
                else:
                    # Fan-out / monolithic FIT.  In sharded mode keep only this
                    # task's slice of frames (index % shard_n == shard_i).
                    if sharded:
                        frame_args = [a for j, a in enumerate(frame_args)
                                      if j % shard_n == shard_i]
                        print(f"manual [{phase}] {filt}/{module}: frame-shard "
                              f"{shard_i}/{shard_n} -> {len(frame_args)} of "
                              f"{len(all_frames)} frames", flush=True)

                    # RESUME (OPT-IN, --skip-if-done).  A fan-out that hit its
                    # wall clock leaves every finished frame's completion marker
                    # on disk; without this the re-run refits all of them and
                    # hits the same wall (#333).  The marker is written by the
                    # worker that SUCCEEDED, so unlike a predicted output
                    # filename it cannot drift from what the writer does --
                    # which is how the filename-prediction half of this shipped
                    # disagreeing with itself.  Frames already marked are
                    # carried into `overlapping_now` so the finalize's
                    # completeness check still sees them.
                    #
                    # NOT on by default: nothing in a marker changes when the
                    # PHOTOMETRY CODE does, so a re-catalog run to apply a fit
                    # fix -- the campaign's most common reason to re-run
                    # cataloging -- would skip every frame and report green with
                    # the old photometry.  The operator asks for the resume when
                    # the code is the same and only the wall clock was hit; the
                    # hint below is printed at exactly that moment.
                    if (skip_finalize or finalize_only):
                        _resume = bool(getattr(options, 'skip_if_done', False))
                        # CROSS-LABEL resume: one fit per frame instead of one
                        # per merge label (#840).  Allowed only where this
                        # phase's fit takes NO label-scoped input -- these are
                        # the four `frame_args` values keyed on the requested
                        # module, all None at m12 and all populated from
                        # `{module}`-named products at m3..m7, where the
                        # `merged` pass fits against a seed about twice the size
                        # of the `nrca` pass's and on its own background map.
                        # Read from the values themselves, not from the phase
                        # name, so a phase that gains or loses one is covered.
                        _cross_label = perframe_cross_label_ok(
                            prev_seed, resbg_path,
                            satstar_overrides.get((module, filt)),
                            satstar_drops.get((module, filt)))
                        _todo, _ok, _nov, _stale = select_resumable_frames(
                            frame_args, _marker_dir, filt, phase, module,
                            seed_inputs=_seed_inputs,
                            cross_label=_cross_label)
                        if _resume:
                            _todo, _ok = _refit_markers_without_labelled_product(
                                _todo, _ok, frame_args, cut_bp, opts_phase,
                                merge_label, module, filt)
                        if _resume and not _cross_label:
                            print(f"manual [{phase}] {filt}/{module}: cross-label "
                                  f"resume OFF -- this phase's fit takes "
                                  f"label-scoped seed / background / satstar "
                                  f"inputs, so only this pass's own completion "
                                  f"markers resume", flush=True)
                        if not _resume:
                            # Do not skip anything -- just say the offer exists,
                            # with the count, so the operator restarting a
                            # wall-clocked array does not have to know the flag
                            # from a doc (#570).
                            _avail = len(_ok) + len(_nov)
                            if _avail:
                                print(f"manual [{phase}] {filt}/{module}: "
                                      f"{_avail} frame(s) carry a CURRENT "
                                      f"completion marker and will be refitted "
                                      f"anyway (the resume is opt-in).  Re-run "
                                      f"with SKIP_IF_DONE=1 (--skip-if-done) to "
                                      f"resume them instead -- do that only if "
                                      f"the photometry code is unchanged since "
                                      f"they were fitted", flush=True)
                        else:
                            # This label's receipt for every skipped frame, in
                            # the correct spelling only (#841; see the helper).
                            stamp_resumed_markers(_marker_dir, _ok, _nov, filt,
                                                  phase, module)
                            overlapping_now.extend(_ok)
                            no_overlap.extend(_nov)
                            _resumed = len(_ok) + len(_nov)
                            if _resumed:
                                print(f"manual [{phase}] {filt}/{module}: skip-if-done "
                                      f"resumed {_resumed} frame(s) from completion "
                                      f"markers; {len(_todo)} left to fit", flush=True)
                            if _stale:
                                # Say it loudly: a large count here means the
                                # frames were REGENERATED, or the phase's SEED
                                # was rewritten, under their markers -- and a
                                # resume that trusted existence alone would have
                                # skipped them (#570).
                                print(f"manual [{phase}] {filt}/{module}: skip-if-done "
                                      f"REFITTING {len(_stale)} frame(s) whose marker "
                                      f"is older than the frame on disk or than this "
                                      f"phase's seed inputs -- these were regenerated, "
                                      f"or re-seeded, after they were last fitted",
                                      flush=True)
                            frame_args = _todo

                    def _on_result(filename, ok, err):
                        # WRITER: correct spelling only.  Readers accept the
                        # pre-#562 one, but writing it would keep the divergence
                        # growing on the affected trees.
                        if ok:
                            overlapping_now.append(filename)
                            if skip_finalize or finalize_only:
                                open(_marker_path(filename,
                                                  perframe_detector_token(filename),
                                                  filt, phase, 'ok',
                                                  merge=module), 'w').close()
                        elif err and err.startswith('no-overlap'):
                            no_overlap.append((filename, err))
                            if skip_finalize or finalize_only:
                                open(_marker_path(filename,
                                                  perframe_detector_token(filename),
                                                  filt, phase, 'nooverlap',
                                                  merge=module), 'w').close()
                        else:
                            failures.append((filename, err))

                    if max_workers > 1 and len(frame_args) > 1:
                        n_workers = min(max_workers, len(frame_args))
                        print(f"manual [{phase}]: fitting {len(frame_args)} frames "
                              f"with {n_workers} parallel workers", flush=True)
                        with ProcessPoolExecutor(max_workers=n_workers) as ex:
                            futures = {ex.submit(_run_one_frame_manual, a): a['filename']
                                       for a in frame_args}
                            for fut in as_completed(futures):
                                filename, ok, err = fut.result()
                                _on_result(filename, ok, err)
                    else:
                        for a in frame_args:
                            filename, ok, err = _run_one_frame_manual(a)
                            _on_result(filename, ok, err)

                # HARD-CRASH on ANY frame failure.  Silently dropping even one
                # exposure from any phase irrecoverably corrupts every later
                # step and the final catalog/mosaic (missing-data holes), so a
                # failed frame must abort the whole run -- never be skipped.
                if failures:
                    _msg = '\n'.join(f"    {os.path.basename(fn)}: {er}"
                                     for fn, er in failures)
                    raise RuntimeError(
                        f"manual [{phase}] {filt}/{module}: {len(failures)} frame(s) "
                        f"FAILED -- aborting (a dropped exposure corrupts all later "
                        f"phases and the final catalog).  Fix the cause and re-run:\n"
                        f"{_msg}")
                # A non-overlapping frame is legitimate ONLY for a cutout region.
                # In a full-frame run every input exposure must overlap and be fit.
                if no_overlap and not _is_cutout:
                    _msg = '\n'.join(f"    {os.path.basename(fn)}: {er}"
                                     for fn, er in no_overlap)
                    raise RuntimeError(
                        f"manual [{phase}] {filt}/{module}: {len(no_overlap)} frame(s) "
                        f"reported NO OVERLAP in a full-frame run -- every input "
                        f"exposure must be processed.  Aborting:\n{_msg}")

                if phase == phases[0]:
                    frame_cache[(module, filt)] = overlapping_now
                    overlap_total += len(overlapping_now)
                else:
                    # Every later phase MUST process the exact same set of frames
                    # established in the first phase.  A frame that succeeded then
                    # but is missing now means a silent mid-pipeline drop -> abort.
                    _expected = set(frame_cache.get((module, filt), []))
                    _got = set(overlapping_now)
                    _missing = _expected - _got
                    if _missing:
                        raise RuntimeError(
                            f"manual [{phase}] {filt}/{module}: {len(_missing)} frame(s) "
                            f"processed in {phases[0]} did NOT produce output in {phase} "
                            f"-- a mid-pipeline drop corrupts the catalog.  Aborting:\n"
                            + '\n'.join(f"    {os.path.basename(m)}" for m in sorted(_missing)))
                if not overlapping_now:
                    # An empty slice is legitimate ONLY for a fan-out shard with
                    # more tasks than frames; that worker simply has nothing to do.
                    if sharded and skip_finalize:
                        print(f"manual [{phase}] {filt}/{module}: frame-shard "
                              f"{shard_i}/{shard_n} has no frames; nothing to fit.",
                              flush=True)
                        continue
                    if _is_cutout:
                        raise ValueError(
                            f"--cutout-region overlapped none of the {filt}/{module} "
                            f"frames in phase {phase}.")
                    raise ValueError(
                        f"no {filt}/{module} frames produced output in phase {phase}.")

                # Fan-out worker: the (sharded) per-frame fits are done and their
                # completion markers written.  Skip the per-phase barrier
                # (reconcile/merge/vet/residual/bg); a single --manual-finalize-only
                # job runs it once every shard has finished.
                if skip_finalize:
                    continue

                # --- cross-frame out-of-field satstar reconciliation (after m12) ---
                # m12 fit each frame's out-of-field bright stars independently;
                # gather those per-frame satstar catalogs and pick, per star, the
                # flux from the detector whose footprint is CLOSEST (it caught the
                # diffraction spikes).  Forward as overrides to m3..m7.
                if phase == 'm12':
                    from jwst_gc_pipeline.reduction.saturated_star_finding import (
                        reconcile_outside_fov_satstar_fluxes)
                    _ss_suffix = f'{_bgsub_token(opts_phase)}{_iteration_token("m12")}'
                    _per_frame = []
                    for _fr in overlapping_now:
                        _sp = _fr.replace('.fits', f'{_ss_suffix}_satstar_catalog.fits')
                        # A missing satstar catalog is legitimate (the frame had no
                        # saturated stars).  A catalog that EXISTS but can't be read
                        # is corruption -- do not swallow it.
                        if not os.path.exists(_sp):
                            continue
                        _per_frame.append((_fr, Table.read(_sp)))
                    try:
                        _ovr, _drp = reconcile_outside_fov_satstar_fluxes(
                            _per_frame,
                            match_radius=float(getattr(
                                options, 'satstar_reconcile_radius_arcsec', 1.0)) * u.arcsec,
                            disagree_factor=float(getattr(
                                options, 'satstar_reconcile_disagree_factor', 2.0)),
                            min_detector_diversity=float(getattr(
                                options, 'satstar_reconcile_min_diversity_arcsec',
                                30.0)) * u.arcsec)
                    except Exception as _ex:
                        print(f"manual [m12]: satstar reconciliation failed: {_ex}",
                              flush=True)
                        _ovr, _drp = [], []
                    if _ovr:
                        satstar_overrides[(module, filt)] = _ovr
                        print(f"manual [m12]: reconciled {len(_ovr)} out-of-field "
                              f"satstar flux(es) for {filt}/{module}; will pin on "
                              f"m3..m7", flush=True)
                    if _drp:
                        satstar_drops[(module, filt)] = _drp
                        print(f"manual [m12]: DROPPING {len(_drp)} out-of-field "
                              f"satstar(s) for {filt}/{module} (no detector "
                              f"diversity -> no trustworthy flux); will skip on "
                              f"m3..m7", flush=True)
                    # Persist the reconciled overrides/drops so a per-frame m3..m7
                    # fan-out (a fresh process) can reconstruct them from disk; in a
                    # monolithic run this file is simply an extra (harmless) artifact.
                    try:
                        _persist_reconciled_satstars(
                            _satstar_reconciled_path(cut_bp, module, filt), _ovr, _drp)
                    except Exception as _pex:
                        print(f"manual [m12]: persisting reconciled satstars failed "
                              f"for {filt}/{module}: {_pex}", flush=True)

                # merge per-frame catalogs (BASIC only).
                #
                # Which observation the merged catalog covers is decided in
                # observation_merge.merge_frames_for_observation, which passes
                # progid=proposal_id and the field
                # naming.merge_field_for_proposal allows: THIS observation for a
                # per-obs-merged proposal (10678; glob + output both carry
                # _o{field}), None for every other, which keeps gc2211's all-obs
                # pooling (_o* glob, untokened output) and the single-obs
                # targets' untokened names unchanged.  Tests call that helper
                # with a recording merge; this call site is 3000 lines inside
                # run_manual_pipeline and no test drives it.
                #
                # Register each per-frame catalog onto its visit consensus with
                # the offset m2 measured for it (m2_registration).  m2 acts only
                # on offsets over 2 mas AND over the field's correction floor, so
                # the sub-floor per-exposure offsets otherwise stay in every
                # merged catalog and set its across-exposure scatter (sgrb2
                # F212N: 1.35 mas as written, 0.62 registered).  Not at m1/m2:
                # those stages are the measurement; the solution is frozen from
                # m3 on.  Same record directory and token as the checkpoint
                # below, so both read one file.  Cutout runs have no checkpoint.
                # Opt-in (ASTROM_MERGE_M2_REGISTRATION=1) until the offsets are
                # also written to the offsets table, so catalogs and mosaics
                # carry the same solution.
                from jwst_gc_pipeline.photometry.m2_registration import (
                    registration_for_merge)
                _m2_registration = registration_for_merge(
                    merge_label, os.path.join(cut_bp, 'astrometry_checkpoints'),
                    filt, getattr(options, 'proposal_id', None),
                    getattr(options, 'field', None),
                    cutout=bool(getattr(options, 'cutout_region', '')))
                # An (observation, filter) listed in FieldAlignment.empty_filters
                # may have no source in any frame; the merge then writes a
                # zero-row product instead of raising AllFramesEmptyError.
                from jwst_gc_pipeline.reduction.alignment_config import (
                    empty_filter_allowed as _empty_filter_allowed)
                _empty_ok = _empty_filter_allowed(proposal_id, field, filt)
                _merged_tab = merge_frames_for_observation(
                    proposal_id, field,
                    module=module, filtername=filt.lower(),
                    m2_registration=_m2_registration,
                    allow_all_empty=_empty_ok,
                    method='dao', suffix='_basic', target=target, basepath=cut_bp,
                    iteration_label=merge_label, bgsub=options.bgsub,
                    desat=options.desaturated, epsf=options.epsf, blur=options.blur,
                    resbgsub=resbgsub, group=getattr(options, 'group', False),
                    fwhm_basepath=basepath,
                    # parallelize the otherwise-serial dense-field merge: pass the
                    # worker count so combine auto-spatial-chunks when the source
                    # volume is large (>1M detections).
                    n_spatial_chunks=int(getattr(options, 'merge_spatial_chunks', 1) or 1),
                    merge_workers=max(1, int(getattr(options, 'parallel_workers', 1) or 1)))

                if (_empty_ok and _merged_tab is not None
                        and _merged_tab.meta.get('EMPTYALL')):
                    # Nothing to register, vet, residual-subtract or smooth.
                    # The checkpoint has no zero-source branch, so it is
                    # skipped LOUDLY (UNVERIFIED line + record) rather than
                    # passed.  The later phases of this filter get no vetted
                    # catalog or smoothed background from here; they are
                    # handled when a chain past m2 is run for the tile.
                    _record_unverified_empty_filter(
                        merge_label, module, filt, cut_bp, proposal_id, field,
                        _merged_path(merge_label, module, filt, resbgsub))
                    continue

                # ---- ASTROMETRY CHECKPOINT (visit-consensus failsafe) ----
                # m2: measure every exposure vs the visit consensus + the
                # multi-check reference tie; a real misalignment STOPS the run
                # (im0 must be corrected + regenerated first).  m3..m6: the
                # solution must be frozen; any shift raises.  See
                # astrometry_checkpoint.py / ASTROMETRY_CHECKPOINTS.md.
                _run_astrometry_stage_checkpoint(
                    merge_label, module, filt, cut_bp, basepath, proposal_id,
                    options, astrom_refcat_cache,
                    context=f"{target} {filt}/{module}")

                # data i2d once (m12), for peak-SB in the vetting step.  Cutout
                # runs resample the per-frame crops (globbed by label); full-frame
                # runs resample the original overlapping frames passed explicitly.
                # Gated on the actual m12 (not phases[0]) so a single-phase finalize
                # job for a LATER phase reuses m12's data i2d instead of rebuilding
                # it; monolithically phases[0] IS m12, so behaviour is unchanged.
                if phase == 'm12':
                    try:
                        if getattr(options, 'cutout_region', ''):
                            _L.mosaic_cutout_input_data(
                                cut_bp, filt, proposal_id, field, module,
                                _L._cutout_label_for(options), pupil=pupil)
                        else:
                            _L.mosaic_cutout_input_data(
                                cut_bp, filt, proposal_id, field, module, '',
                                pupil=pupil,
                                input_files=frame_cache.get((module, filt), []))
                    except Exception as ex:
                        print(f"manual: data i2d build failed: {ex}", flush=True)

                # vet the merged catalog -> per-obs tokened _o{field}_vetted.fits.
                # The merged catalog is all-obs (merge globs all frames); the
                # VETTED is per-obs (each vetted vs its own data_i2d) so footprints
                # don't overwrite and off-i2d sources aren't carried unvetted.
                # A combine step (below) vstacks per-obs vetted -> un-tokened
                # all-obs _vetted.fits (the final science catalog + m7 seed).
                merged_path = _merged_path(merge_label, module, filt, resbgsub)
                # provenance: the seed parent of this phase is the PREVIOUS
                # phase's merged catalog (same module/filt).  m12 has no
                # cataloging parent -- its parent is the imaging frames, whose
                # upstream-frame pooling is a follow-up.
                _prev_phase = (phases[phases.index(phase) - 1]
                               if phase in phases and phases.index(phase) > 0
                               else None)
                _prev_merged = (
                    _merged_path('m2' if _prev_phase == 'm12' else _prev_phase,
                                 module, filt, resbgsub)
                    if _prev_phase else None)
                vetted_path = merged_path.replace('.fits', f'{_vtok}_vetted.fits')
                # gc2211 (prop 2211): the "combined" catalog is PER-OBS (each obs is
                # its own target -- do NOT cross-combine obs), so token it _o{field}.
                # MIRI multi-obs keeps the un-tokened all-obs combine (cloudef obs2+5
                # ARE the same field).  _combsuf is set next to _vtok above.
                combined_vetted_path = merged_path.replace('.fits', f'{_combsuf}_vetted.fits')
                merged = Table.read(merged_path)
                # the satstar rows before the collapse below, for the
                # previous-phase keep's satstar guard
                _sat_precollapse = _satstar_row_skycoord(merged)
                # post-merge off-FOV cleanup: (A) one row per off-FOV satstar
                # (the per-frame fits scatter wider than the 0.15" satstar
                # dedup), (B) drop NON-satstar rows that fall >5 PSF widths
                # outside this filter's FOV (m7 cross-band-seed unions all
                # filters' positions -> off-this-FOV garbage).  See
                # _clean_offfov_dups_and_offfield.
                #
                # Over in-field rows the 1.0" collapse deleted distinct stars:
                # 8 F480M and ~1450 F212N rows per module in gc-treasury o111
                # m6 (missed_satstars_20260925 #12, 0.71" from #11).  NIRCam
                # now collapses in-field rows only where no per-exposure
                # satstar run ever fit them side by side
                # (SATSTAR_INFIELD_DEDUP, default 'cofit').  MIRI/NIRISS keep
                # the old collapse unless SATSTAR_INFIELD_DEDUP_<INSTRUMENT>
                # says otherwise, and the extended-emission targets (W51 IRS2)
                # keep their off-FOV-only path.  See _infield_dedup_settings.
                # The instrument is also read from the data i2d / first
                # frame's INSTRUME, so a NIRISS run with a NIRCam-shaped
                # module token and no GC_INSTRUMENT_OVERRIDE is not NIRCam.
                _hdr_instrument = _instrument_from_headers(
                    [_data_i2d_path(module, filt)]
                    + list(frame_cache.get((module, filt), []))[:1])
                (_infield_mode, _infield_env, _offfov_only,
                 _want_cofit) = _infield_dedup_settings(
                    target, module, filt, header_instrument=_hdr_instrument)
                _cofit = _cofit_runs = None
                if _want_cofit:
                    if _infield_mode == 'cofit_residual':
                        # the same runs, plus each run's frame, WCS, shape
                        # and satstar residual for the residual test
                        _cofit_runs = _satstar_cofit_runs(
                            os.path.join(cut_bp, filt, 'pipeline'),
                            proposal_id=proposal_id, field=field,
                            phase=merge_label,
                            frame_variants=_frame_variants_of_paths(
                                frame_cache.get((module, filt), [])))
                        _cofit = [_r['positions'] for _r in _cofit_runs]
                    else:
                        _cofit = _satstar_cofit_positions(
                            os.path.join(cut_bp, filt, 'pipeline'),
                            proposal_id=proposal_id, field=field,
                            phase=merge_label,
                            frame_variants=_frame_variants_of_paths(
                                frame_cache.get((module, filt), [])))
                _ext_note = ('; extended-emission target, off-FOV rows only'
                             if str(target).lower() in _EXTENDED_EMISSION_TARGETS
                             else '')
                print(f"manual [{phase}] {filt}/{module}: satstar in-field "
                      f"dedup mode {_infield_mode!r} ({_infield_env}{_ext_note})",
                      flush=True)
                merged, _ndup, _noff = _clean_offfov_dups_and_offfield(
                    merged, filt, _data_i2d_path(module, filt), basepath,
                    dedup_arcsec=float(getattr(options, 'offfov_dedup_arcsec', 1.0)),
                    fov_pad_psf=float(getattr(options, 'offfield_fov_pad_psf', 5.0)),
                    dedup_offfov_only=_offfov_only,
                    cofit_positions=_cofit, cofit_runs=_cofit_runs)
                if _ndup or _noff:
                    print(f"manual [{phase}] {filt}/{module}: off-FOV cleanup "
                          f"removed {_ndup} duplicate satstar row(s) + {_noff} "
                          f"off-field cross-band-seed artifact(s) -> n={len(merged)}",
                          flush=True)
                    merged.write(merged_path, overwrite=True)
                # --- cross-exposure audit (m12 merge only) ---
                # Every frame ran alone, so nothing so far compares what the
                # exposures of one sky contain.  For each merged row: how many of
                # the merge's frames cover the position (ncover), how many carry
                # the source (nfound), and `single_exposure` for a bright or
                # saturated row that two or more frames cover and exactly one
                # carries.  Diagnostic: no row is added or removed, and the
                # columns are written with the catalog just below.  Placed after
                # the astrometry checkpoint, which can stop the run.  See
                # xexp_reconcile.py and PHOTOMETRY_PIPELINE.md.
                if (phase == 'm12' and not getattr(options, 'cutout_region', '')
                        and mopt(opts_phase, 'manual_xexp_audit')):
                    from jwst_gc_pipeline.photometry import xexp_reconcile as _xexp
                    try:
                        _xexp.audit_merged_catalog(
                            merged, filt=filt,
                            catalog_dirs=[os.path.join(cut_bp, filt),
                                          os.path.join(basepath, filt)],
                            satstar_suffix=_ss_suffix,
                            params=_xexp.params_from_options(opts_phase),
                            wcs_loader=frame_wcs,
                            bad_dq_mask=_xexp.bad_dq_mask_for(filt),
                            log=lambda _m: print(
                                f"manual [{phase}] {filt}/{module}: {_m}",
                                flush=True))
                    except (OSError, ValueError, KeyError, RuntimeError) as _xex:
                        print(f"manual [{phase}] {filt}/{module}: WARNING "
                              f"cross-exposure audit failed, no audit columns "
                              f"written ({type(_xex).__name__}: {_xex})",
                              flush=True)
                # --- iteration-found provenance: the first phase a source
                # appears in (matched across phases by sky position) ---
                _iter_num = {'m2': 2, 'm3': 3, 'm4': 4, 'm5': 5, 'm6': 6, 'm7': 7}[merge_label]
                _msc = SkyCoord(merged['skycoord'])
                _ifound = np.full(len(merged), _iter_num, dtype=int)
                _prev = prev_merged_for.get((module, filt))
                if _prev is not None and len(merged):
                    _psc, _pif = _prev
                    _ftab = Table.read(_L.fwhm_table_path())
                    _fw = float(_ftab[_ftab['Filter'] == filt]['PSF FWHM (arcsec)'][0])
                    _idx, _sep, _ = _msc.match_to_catalog_sky(_psc)
                    _m = _sep.arcsec < 0.5 * _fw   # within ~0.5 FWHM = same source
                    _ifound[_m] = np.asarray(_pif)[np.asarray(_idx)][_m]
                merged['iter_found'] = _ifound
                merged.write(merged_path, overwrite=True)
                # upstream = the imaging frames (per-exposure crf sidecars,
                # pooled) + the previous phase's merged catalog (the seed).
                # A re-reduced frame (changed crf data facet) thus forces a
                # REFIT through the pure-sidecar cascade too.
                _parents = {'imaging': frame_cache.get((module, filt), [])}
                if _prev_merged:
                    _parents[_prev_phase] = _prev_merged
                _stamp_catalog_provenance(merged_path, phase, options,
                                          parent_paths=_parents)
                prev_merged_for[(module, filt)] = (_msc, _ifound)

                d_i2d, ww_i2d, e_i2d = None, None, None
                dpath = _data_i2d_path(module, filt)
                if os.path.exists(dpath):
                    with fits.open(dpath) as dh:
                        _hn = [h.name for h in dh]
                        hdu = dh['SCI'] if 'SCI' in _hn else dh[0]
                        d_i2d = hdu.data.astype(float)
                        ww_i2d = wcs.WCS(hdu.header)
                        if 'ERR' in _hn and dh['ERR'].data is not None:
                            e_i2d = dh['ERR'].data.astype(float)
                # MIRI: required deep-i2d prominence gate kills false emission
                # sources that pass the qfit OR-branch.  NIRCam: off (0).
                _miri_field = (module == 'mirimage'
                               or _L._instrument_from_filter(filt) == 'MIRI')
                # Hard prominence floor for NIRCam extended-emission vetting.
                # --manual-ext-prom-min < 0 (default) => AUTO: 3.0 for an
                # extended-emission NIRCam field, off elsewhere; >= 0 uses the
                # value verbatim (0 forces it off).  MIRI already gates on
                # prominence via min_prominence, so leave its ext_prom_min 0.
                _ext_prom_opt = float(mopt(opts_phase, 'manual_ext_prom_min'))
                if _ext_prom_opt < 0:
                    _ext_prom_min = (3.0 if (not _miri_field
                                             and _is_extended_emission(opts_phase))
                                     else 0.0)
                else:
                    _ext_prom_min = _ext_prom_opt
                # previous-phase keep: this module/band's vetted catalog of
                # the phase before (the per-obs file this run wrote there)
                _hyst_qmax = float(mopt(opts_phase, 'manual_ext_hysteresis_qfit_max'))
                _hyst_sc, _hyst_r, _hyst_guard = None, 0.0, 0.0
                if (_hyst_qmax > 0 and not _miri_field
                        and phase in _PREV_VETTED_PHASE):
                    _hpl, _hprs = _PREV_VETTED_PHASE[phase]
                    _hpath = _merged_path(_hpl, module, filt, _hprs).replace(
                        '.fits', f'{_vtok}_vetted.fits')
                    if os.path.exists(_hpath):
                        _htab = Table.read(_hpath)
                        if len(_htab) and 'skycoord' in _htab.colnames:
                            _hradii = _hysteresis_radii(
                                filt, basepath, float(mopt(
                                    opts_phase, 'manual_ext_hysteresis_satstar_guard_fwhm')))
                            if _hradii is not None:
                                _hyst_sc = SkyCoord(_htab['skycoord'])
                                _hyst_r, _hyst_guard = _hradii
                            else:
                                print(f"manual [{phase}] {filt}/{module}: {filt} not in "
                                      f"the FWHM table; previous-phase keep off",
                                      flush=True)
                    else:
                        print(f"manual [{phase}] {filt}/{module}: no previous-phase "
                              f"vetted catalog {_hpath}; previous-phase keep off",
                              flush=True)
                vetted = _filter_extended_emission(
                    merged, data_i2d_image=d_i2d, ww_i2d=ww_i2d,
                    qfit_max=float(mopt(opts_phase, 'manual_ext_qfit_max')),
                    peak_over_bkg=float(mopt(opts_phase, 'manual_ext_peak_over_bkg')),
                    star_prom_min=float(mopt(opts_phase, 'manual_ext_star_prom_min')),
                    qfit_snr_k=float(mopt(opts_phase, 'manual_ext_qfit_snr_k')),
                    star_prom_peak_min=float(mopt(opts_phase, 'manual_ext_star_prom_peak_min')),
                    star_prom_robust_min=_auto_star_prom_robust_min(
                        mopt(opts_phase, 'manual_ext_star_prom_robust_min'), opts_phase),
                    star_prom_robust_conc=float(mopt(opts_phase, 'manual_ext_star_prom_robust_conc')),
                    min_prominence=(float(mopt(opts_phase, 'miri_prominence_snr'))
                                    if _miri_field else 0.0),
                    local_snr_min=float(mopt(opts_phase, 'manual_ext_local_snr_min')),
                    snr_floor_propagated=bool(mopt(opts_phase, 'manual_ext_snr_floor_propagated')),
                    prop_floor_prom_min=float(mopt(opts_phase, 'manual_ext_prop_floor_prom_min')),
                    prop_floor_drop_flags=bool(mopt(opts_phase, 'manual_ext_prop_floor_drop_flags')),
                    prop_floor_qfit_snr_min=float(mopt(opts_phase, 'manual_ext_prop_floor_qfit_snr_min')),
                    snr_high_keep=float(mopt(opts_phase, 'manual_ext_snr_high_keep')),
                    qfit_high_keep_max=float(mopt(opts_phase, 'manual_ext_qfit_high_keep_max')),
                    high_keep_grouped=bool(mopt(opts_phase, 'manual_ext_high_keep_grouped')),
                    group_qfit=bool(mopt(opts_phase, 'manual_ext_group_qfit')),
                    qfit_recover_max=float(mopt(opts_phase, 'manual_ext_qfit_recover_max')),
                    recover_satstar_guard_arcsec=float(mopt(opts_phase, 'manual_ext_recover_satstar_guard_arcsec')),
                    recover_prom_gate=bool(mopt(opts_phase, 'manual_ext_recover_prom_gate')),
                    recover_prom_log_intercept=float(mopt(opts_phase, 'manual_ext_recover_prom_log_intercept')),
                    recover_prom_log_slope=float(mopt(opts_phase, 'manual_ext_recover_prom_log_slope')),
                    nmatch_confirm=int(mopt(opts_phase, 'manual_ext_nmatch_confirm')),
                    nmatch_confirm_qfit_max=float(mopt(opts_phase, 'manual_ext_nmatch_confirm_qfit_max')),
                    nmatch_confirm_maxpos_mas=float(mopt(opts_phase, 'manual_ext_nmatch_confirm_maxpos_mas')),
                    nmatch_confirm_strong=int(mopt(opts_phase, 'manual_ext_nmatch_confirm_strong')),
                    low_fit_quality_qfit=float(mopt(opts_phase, 'manual_ext_low_fit_quality_qfit')),
                    ext_prom_min=_ext_prom_min,
                    ext_prom_exempt_qfit=float(mopt(opts_phase, 'manual_ext_prom_exempt_qfit')),
                    ext_prom_exempt_snr=float(mopt(opts_phase, 'manual_ext_prom_exempt_snr')),
                    ext_prom_exempt_prom_min=float(mopt(opts_phase, 'manual_ext_prom_exempt_prom_min')),
                    sky_clean_keep=bool(mopt(opts_phase, 'manual_sky_clean_keep')),
                    sky_clean_max_sky_snr=float(mopt(
                        opts_phase, 'manual_sky_clean_max_sky_snr')),
                    sky_clean_prom_min=float(mopt(
                        opts_phase, 'manual_sky_clean_prom_min')),
                    sky_clean_snr_min=float(mopt(
                        opts_phase, 'manual_sky_clean_snr_min')),
                    sky_clean_local_arcsec=float(mopt(
                        opts_phase, 'manual_sky_clean_local_arcsec')),
                    sky_clean_local_max_err=float(mopt(
                        opts_phase, 'manual_sky_clean_local_max_err')),
                    err_i2d_image=e_i2d,
                    struct_x=0.0, struct_y=0.0,  # prune at detection, not here
                    prev_vetted_skycoord=_hyst_sc,
                    hysteresis_qfit_max=_hyst_qmax,
                    hysteresis_snr_min=float(mopt(opts_phase, 'manual_ext_hysteresis_snr_min')),
                    hysteresis_match_arcsec=_hyst_r,
                    hysteresis_satstar_guard_arcsec=_hyst_guard,
                    hysteresis_satstar_skycoord=_sat_precollapse,
                    # measured on NIRCam F212N/F480M only
                    satstar_phantom_veto=not _miri_field,
                    label=f'{phase}:{filt}')
                vetted.write(vetted_path, overwrite=True)
                # -> the un-tokened all-obs vetted catalog, which is the final
                # science catalog and the m7 cross-band seed.
                if _vtok:
                    _combine_per_obs_vetted(
                        vetted_path, merged_path, combined_vetted_path,
                        this_obs_only=('-' in str(field)
                                       or str(proposal_id) in MULTIOBS_PROPOSALS),
                        label=f'manual [{phase}]')

                # build vetted mergedcat residual i2d, smooth -> bg for next phase
                try:
                    _pf_record = []
                    outpaths = _L.build_mergedcat_residuals(
                        cut_bp, basepath, vetted_path, filt, proposal_id, field,
                        module, opts_phase, frame_cache.get((module, filt), []),
                        merge_label, ['basic'], pupil=pupil, satstar_label=phase,
                        write_model_i2d=(_keep_all_model_i2d
                                         or (phase == _final_phase and
                                             module in _final_model_i2d_modules)),
                        perframe_record=_pf_record)
                    mc_i2d = outpaths.get('basic')
                    if mc_i2d and os.path.exists(mc_i2d):
                        # The exact per-frame files this build read and wrote,
                        # beside the i2d; the barrier cleanup below (and the
                        # next phase's) deletes from this list only.
                        try:
                            _write_mergedcat_ledger(mc_i2d, _pf_record, phase)
                        except OSError as _lex:
                            print(f"WARNING manual [{phase}]: per-frame ledger "
                                  f"not written for {module}/{filt} ({_lex}); "
                                  f"its per-frame images will not be cleaned "
                                  f"up in-run", flush=True)
                        # The previous phase's mosaic: its ledger names the raw
                        # pairs this barrier retires.
                        _prev_resid_i2d = resid_i2d_for_next.get((module, filt))
                        # this phase's residual i2d is the detection image for the
                        # next phase's i2d-augmented seed (blended-source recovery)
                        resid_i2d_for_next[(module, filt)] = mc_i2d
                        # source-masked smoothed bg (breaks the bg<-source-hole
                        # feedback loop that drives faint stars negative with
                        # iteration); falls back to the plain smoother on error
                        _bg_median_size = int(mopt(options, 'manual_residual_bg_median_size'))
                        _bg_fresh = False
                        try:
                            # Also mask the i2d detection seed (coadd-confirmed
                            # point sources), not just this phase's vetted
                            # catalog: a bright star dropped from the vetted list
                            # is still in the seed, so masking the union keeps its
                            # flux out of the diffuse-bg estimate and stops the
                            # bg-absorption -> over-subtraction -> non-positive-ban
                            # cycle that permanently loses it (ngc6334 F405N).
                            _seed_for_bg = locals().get('prev_seed')
                            # Wider mask at this phase's own satstar fits (the
                            # unmodeled saturated stars' PSF wings); off by
                            # default.  Same suffix as the per-frame writer.
                            # A failure here only drops the satstar mask; it
                            # must not reach the broad except below, which
                            # would switch the phase to the plain smoother.
                            try:
                                _sat_fwhm, _sat_paths = _phase_satstar_mask_inputs(
                                    options, opts_phase, phase,
                                    frame_cache.get((module, filt), []),
                                    cut_bp, filt)
                            except (AttributeError, KeyError, TypeError,
                                    ValueError) as _sex:
                                print(f"WARNING manual [{phase}]: satstar bg mask "
                                      f"inputs failed ({_sex!r}); building the bg "
                                      f"without it", flush=True)
                                _sat_fwhm, _sat_paths = 0.0, ()
                            bg_for_next[(module, filt)] = _build_source_masked_bg(
                                mc_i2d, vetted_path, filt,
                                median_size=_bg_median_size,
                                extra_source_catalogs=([_seed_for_bg]
                                                       if _seed_for_bg else ()),
                                satstar_catalogs=_sat_paths,
                                satstar_mask_radius_fwhm=_sat_fwhm,
                                **_residual_bg_fill_kwargs(options))
                            _bg_fresh = True
                        except Exception as ex:
                            print(f"manual [{phase}]: source-masked bg failed ({ex}); "
                                  f"using plain smoother", flush=True)
                            # the plain smoother has no FWHM: a fixed box is
                            # passed through, PSF-scaled mode keeps 3 px.
                            bg_for_next[(module, filt)] = _L._cutout_smooth_residual_bg(
                                mc_i2d, median_size=(_bg_median_size
                                                     if _bg_median_size > 0 else 3))
                        if _bg_fresh:
                            # The source-masked builder always rewrites the map,
                            # so the stamp names the frames this phase fit.  The
                            # plain smoother may hand back an older file; that
                            # one stays unstamped and is not checked (#1130).
                            _stamp_bg_frame_suffix(bg_for_next[(module, filt)],
                                                   _resolve_each_suffix(options, filt))
                        print(f"manual [{phase}]: smoothed bg for next phase = "
                              f"{bg_for_next[(module, filt)]}", flush=True)
                        # Everything the next phase needs is now on disk, so
                        # the scaffolding this phase and the one before it left
                        # behind is unreachable.  On by default; see the
                        # consumer audit in docs/PRODUCT_RETENTION.md.
                        # --no-manual-gc-superseded-perframe keeps it all.
                        _gc_perframe_after_barrier(options, mc_i2d,
                                                   _prev_resid_i2d,
                                                   _marker_dir, filt, phase)
                        # The map two phases back has no reader left (see
                        # _gc_superseded_smoothed_bg).  On by default; the
                        # residual and model mosaics stay either way.
                        _prune_smoothed_bg_after_barrier(
                            cut_bp, proposal_id, field, module, filt, phase,
                            options, pupil)
                    else:
                        raise MergedcatMosaicError(
                            f"[{phase}] {module}/{filt}: build_mergedcat_residuals "
                            f"returned no usable residual i2d (got {mc_i2d!r})")
                except Exception as ex:
                    _handle_mergedcat_mosaic_failure(phase, module, filt, ex)

    # -------------------------------------------------------------------
    # Cross-band merge (final step, multifilter only).  Port of the legacy
    # merge_catalogs.merge_daophot -> merge_catalogs cross-filter match: one
    # multi-filter photometry table (per-band fluxes/mags matched within
    # max_offset, anchored on ref_filter) from the per-filter m7 VETTED
    # catalogs.  Needs the per-filter reduction i2d mosaics (WCS/pixelscale),
    # which exist for full-frame runs but not cutouts -> cutouts keep the
    # per-filter catalogs + the union seed only.
    # -------------------------------------------------------------------
    last_phase = phases[-1]
    # The cross-band merge belongs ONLY to the job that completes the FINAL phase's
    # barrier: never a fan-out worker (skip_finalize), never a partial-phase job
    # (last_phase != the run's true final phase).  Monolithically both hold, so
    # this is unchanged.
    _do_crossband = (multifilter and not skip_finalize
                     and last_phase == orig_last_phase)
    if multifilter and not _do_crossband:
        print(f"manual [{last_phase}]: cross-band merge SKIPPED (partial/fan-out "
              f"job; runs in the {orig_last_phase} finalize)", flush=True)
    if _do_crossband and not getattr(options, 'cutout_region', ''):
        ref_filter = _resolve_crossband_ref_filter(options, filternames)
        # FITS for every module; the slow ECSV twin for the merged module only
        # unless the run has none (#1227).  merge_daophot never writes it
        # (and removes an earlier run's); write_crossband_ecsv writes it from
        # the annotated FITS below (#1228).
        _xb_ecsv_modules = crossband_ecsv_modules(
            modules, getattr(options, 'manual_crossband_ecsv_all_modules', False))
        for module in modules:
            # ---- CROSS-FILTER ASTROMETRY CHECKPOINT (blocking) ----
            # Every filter must agree with the VIRAC2-Ks-nearest anchor to
            # <5 mas bulk, with no significant 2" cell above 15 mas, BEFORE the
            # cross-band merge pools their positions.
            _xf_vetted = {}
            for _cf in filternames:
                _mp = _merged_path(last_phase, module, _cf, True)
                _vp = _mp.replace('.fits', '_vetted.fits')
                _xf_vetted[_cf] = _vp if os.path.exists(_vp) else _mp
            # The production m7 call passed NO record_dir, so it wrote no
            # record at all -- the brick 1182/2221 collision this branch cites
            # came from the CLI.  Tokened and recorded now, for the same reason
            # the m2 records are: two observations of one field share
            # `astrometry_checkpoints/` and the untokened name meant the second
            # run's verdict replaced the first's.
            from jwst_gc_pipeline.photometry.consensus_catalog import (
                consensus_obs_token as _xf_consensus_obs_token)
            _run_crossfilter_astrom_checkpoint(
                _xf_vetted, cut_bp, basepath, astrom_refcat_cache,
                context=f"{target} {module} [{last_phase}]",
                record_dir=os.path.join(basepath, 'astrometry_checkpoints'),
                obs_token=_xf_consensus_obs_token(
                    getattr(options, 'proposal_id', None),
                    getattr(options, 'field', None)),
                proposal_id=getattr(options, 'proposal_id', None),
                module=module)

            print(f"manual [{last_phase}]: CROSS-BAND MERGE (module={module}, "
                  f"ref_filter={ref_filter}, filters={list(filternames)})", flush=True)
            _merge_catalogs.merge_daophot(
                module=module, daophot_type='basic', indivexp=True,
                desat=bool(options.desaturated), bgsub=bool(options.bgsub),
                blur=bool(options.blur), resbgsub=True,
                iteration_label=last_phase, target=target, basepath=cut_bp,
                ref_filter=ref_filter.lower(),
                filternames_override=[f.lower() for f in filternames],
                field=field,
                progid=proposal_id,
                vetted=True,
                write_ecsv=False)
            # The cross-band MERGED catalog is written by merge_daophot with
            # naming.merged_catalog_obs_token (its `_obssuf`), NOT the PER-FRAME
            # token.  They differ for exactly the PER_OBS_MERGED_FIELDS entries:
            # brick's 2221/001 and 1182/004 spell '' per-frame but '_o001'/'_o004'
            # merged.  Reading with the per-frame spelling did not fail loudly -- it
            # matched a STALE untokened sibling from before #597, and the m8 forced
            # fill inherited that file's TEN bands under an _o001 name (#661).
            # Spell it the way the writer does, PSF token included: without it
            # a PSF_EPSF_CORE_DIR run annotated, stamped and m8-filled the STPSF
            # catalog of an earlier run (#1197).
            _xb = crossband_merged_path(cut_bp, last_phase, module, proposal_id,
                                        field)
            print(f"manual [{last_phase}]: CROSS-BAND MERGE done (module={module}) "
                  f"-> {_xb}", flush=True)

            # provenance: flag which per-band measurements are INDEPENDENT m6
            # detections vs cross-band-seeded force-fits (critical to tell a real
            # multi-band source from a single-band detection propagated by the m7
            # seed).  Additive; non-fatal.
            try:
                annotate_independent_detection(_xb, cut_bp, filternames, options)
            except Exception as _aex:
                print(f"manual [{last_phase}]: independent-detection annotation "
                      f"failed ({_aex}); merged catalog written without provenance "
                      f"flags", flush=True)
            # merge_daophot wrote the _qualcuts* subsets before annotate ran;
            # carry the flags onto them (the joint catalog reads _qualcuts_oksep).
            try:
                propagate_independent_detection(_xb)
            except (OSError, ValueError, KeyError) as _pex:
                print(f"manual [{last_phase}]: copying the independent-detection "
                      f"flags onto the _qualcuts subsets failed ({_pex})", flush=True)
            # Default CMD selection (#1283): oksep_pass / cmd_default on the
            # merged table and its subsets, after n_filt_independent exists.
            _annotate_cmd_default_m7(_xb, last_phase)
            # Last step of the post-annotation block (after any column added
            # to the FITS): the ECSV twin carries the FITS table's columns.  It
            # is written even when annotation failed, without the flags.
            _write_crossband_ecsv_guarded(module, _xb_ecsv_modules, _xb, last_phase)
            # provenance sidecar for the m7 cross-band catalog (after annotate,
            # which mutates the file); stamp as stage 'm7'.  Its seed parent is
            # the POOL of every filter's m6 merged catalog (the cross-band seed
            # unions all bands), so upstream['m6'] pools those sidecars.
            _m6_parents = [_merged_path('m6', module, _f, True)
                           for _f in filternames]
            _m7_crf = []
            for _f in filternames:
                _m7_crf.extend(frame_cache.get((module, _f), []))
            _stamp_catalog_provenance(
                _xb, 'm7', options,
                parent_paths={'imaging': _m7_crf, 'm6': _m6_parents})

            # ----------------------------------------------------------------
            # m8: forced cross-band fill.  Force-fit every band at the merged
            # reference position of sources that are a (non-saturated) NON-
            # detection in that band -- recovering the phantom non-detections
            # the independent-detection cross-match leaves behind, or producing
            # a real per-source noise limit.  Self-contained: writes a sibling
            # ..._resbgsub_m8 catalog and never mutates m7.  Failure here is
            # non-fatal (m7 already written).
            if getattr(options, 'forced_fill_m8', True):
                try:
                    from jwst_gc_pipeline.photometry import forced_fill as _ff
                    # built, not str.replace'd from _xb: with the PSF token in
                    # _xb a 'resbgsub_{last_phase}' replace matches nothing and
                    # _m8 would name the m7 catalog itself.
                    _m8 = crossband_merged_path(cut_bp, 'm8', module, proposal_id,
                                                field, psf_token='')

                    def _frames_for(filt, _module=module):
                        return frame_cache.get((_module, filt), [])

                    def _builder_for(filt, _module=module):
                        _resbg = bg_for_next.get((_module, filt))

                        def _b(filename):
                            return _ff._frame_args_from_filename(
                                filename, options=opts_phase, filt=filt,
                                field=field, basepath=basepath,
                                proposal_id=proposal_id, bg_boxsizes=bg_boxsizes,
                                pupil=pupil, resbg_path=_resbg,
                                satstar_overrides=satstar_overrides,
                                satstar_drops=satstar_drops, module=_module,
                                satstar_label=last_phase)
                        return _b

                    _ff.run_forced_crossband_fill(
                        _xb, _m8, filternames=list(filternames), module=module,
                        frames_for=_frames_for,
                        prepare_frame=_prepare_frame_for_photometry,
                        frame_arg_builder_for=_builder_for,
                        nsigma=float(getattr(options, 'forced_fill_nsigma', 3.0)),
                        n_procs=int(getattr(options, 'forced_fill_procs', 1) or 1),
                        bkg_scatter=bool(getattr(options, 'forced_fill_bkg_scatter', False)),
                        nbrsub=bool(getattr(options, 'forced_fill_nbrsub', False)),
                        frame_products=functools.partial(
                            _final_phase_frame_products, merge_label=module),
                        nrand=int(getattr(options, 'forced_fill_nrand', 0) or 0))
                    _maybe_dedup_m8(_m8, options, label=last_phase)
                    _stamp_catalog_provenance(
                        _m8, 'm8', options,
                        parent_paths={'m7': _xb, 'imaging': _m7_crf})
                except Exception as _m8ex:
                    print(f"manual [{last_phase}]: m8 forced fill FAILED "
                          f"(module={module}): {_m8ex}", flush=True)
                    traceback.print_exc()
    elif _do_crossband:
        print(f"manual [{last_phase}]: cross-band merge SKIPPED for cutout run "
              f"(no full-frame per-filter i2d mosaics); per-filter {last_phase} "
              f"catalogs + crossband seed only", flush=True)

    print(f"MANUAL PIPELINE DONE: {overlap_total} overlapping frames, "
          f"phases={phases}", flush=True)
