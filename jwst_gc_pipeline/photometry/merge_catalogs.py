import numpy as np
import time
import datetime
import os
import re
import io
import hashlib
import warnings
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits
import glob
from astropy.table import Table, Column, MaskedColumn
from astropy.table import vstack as table_vstack
from astropy.coordinates import SkyCoord
from astropy import wcs
from astropy import table
from astropy import units as u
from jwst_gc_pipeline.svo_filters import SvoFps
from astropy.stats import sigma_clip, mad_std
import dask
import dask.array
# yaml is production code here: meta values are sanitized via YAML round-trip
# before the FITS/ECSV writes (see merge_catalogs()).
import yaml
import yaml.representer
from scipy.spatial import cKDTree

from tqdm.auto import tqdm

# https://en.wikipedia.org/wiki/AB_magnitude
ABMAG_OFFSET = 8.90

#: Default ``--modules`` for the merge driver.
#:
#: ``merged-reproject`` used to be in this default and is deliberately gone
#: (issue #475).  That product is written ONCE, by
#: ``reduction/align_to_catalogs.py`` (``outsuffix='merged-reproject'``), at the
#: moment alignment is measured, and nothing ever refreshes it.  It therefore
#: carries whatever frame ``align_to_catalogs`` last wrote, INDEPENDENT of the
#: frames the rest of the pipeline is using, and which of the two files is
#: closer to the frames depends on whether the field is registered at all:
#:
#:   * registered field (m92 1334, m4 1979) -- the frames were corrected after
#:     the reproject mosaic was written, so the reproject mosaic is the
#:     PRE-correction frame.  Measured against ``gaia_refcat.fits`` with the
#:     swept offset histogram: m92's four ``-merged-reproject`` mosaics read
#:     1852-2212 mas while their plain siblings read 10-32 mas.
#:   * unregistered field (wd1 1905, no ALIGNMENT_CONFIG entry) -- the frames
#:     were never corrected, so the reproject mosaic holds the only tie there
#:     is: wd1's read ~11 mas against ~40 mas for the plain ones.
#:
#: So it is neither reliably stale nor reliably current, and a merge that takes
#: the default should not silently pull in a mosaic that may be 2" off in a
#: frame nothing else shares.  Ask for it explicitly (``--modules
#: merged,merged-reproject``) when that is what you mean.
DEFAULT_MERGE_MODULES = 'merged'

# Instrument/filter tokens live in photometry/naming.py (heavy-import-free) so
# this module shares one source of truth without importing webbpsf.  The
# flags-based bgsub token is imported as ``_bgsub_token`` (this module calls it
# with explicit booleans, matching the producer-side names).
from jwst_gc_pipeline.frame_wcs import frame_wcs
from jwst_gc_pipeline.photometry.column_utils import fill_masked_bool_columns
from jwst_gc_pipeline.photometry.dedup_catalog import flag_complementary_splits
from jwst_gc_pipeline.photometry.frame_pixel_area import (
    PIXAREF_KEY, DEG2_PER_SR, apply_frame_pixel_area,
    apply_satstar_frame_pixel_area)
from jwst_gc_pipeline.photometry.satstar_wcs_refresh import (
    frame_path_for_satstar_catalog, refresh_satstar_skycoords,
    satstar_frame_state_signature)
from jwst_gc_pipeline.photometry.satstar_columns import finalize_satstar_columns
from jwst_gc_pipeline.photometry.satstar_zf_status import (
    satstar_zf_status, satstar_zf_summary, zf_fit_fraction)
from jwst_gc_pipeline.photometry.satstar_phase_selection import (
    format_phase_report, frame_variant_families, normalise_frame_variants,
    satstar_frame_variant, satstar_phase_rank, satstar_phase_selection_signature,
    select_rejected_for_catalogs, select_satstar_phase_files)
from jwst_gc_pipeline.mast_names import jw_prefix
from jwst_gc_pipeline.photometry.satstar_merge_c0 import (
    C0_ENV, META_SOURCE as C0_META_SOURCE, c0_gates, c0_pair_mask, c0_spec,
    measure_c0, record_c0, resolve_c0, reused_c0, scale_satstar_fluxes)
from jwst_gc_pipeline.photometry.wingcal import (
    MIN_RATIO as WINGCAL_MIN_RATIO, interp_wingcal_ratio,
    passes_se_gate as wingcal_passes_se_gate,
    pool_bucket as wingcal_pool_bucket,
    relative_scatter_floor as wingcal_rel_floor, wingcal_max_se,
    METHOD_KEY as WINGCAL_METHOD_KEY, split_calibrators_by_method,
    wingcal_method_signature, HOLD_ENV as WINGCAL_HOLD_ENV,
    hold_bucket_mask as wingcal_hold_bucket_mask, wingcal_hold_radius,
    POOLED_DIR_ENV as WINGCAL_POOLED_DIR_ENV, pinned_pooled_dir)
from jwst_gc_pipeline.photometry.residual_background import (
    RESBKG_COLUMNS, combine_frames as combine_resbkg_frames)
from jwst_gc_pipeline.scratch_basepath import apply_basepath_override
from jwst_gc_pipeline.photometry.naming import (
    _inst_token, _svo_filter_id,
    PER_OBS_MERGED_PROPOSALS, merged_catalog_obs_token,
    ObservationFieldError, observation_field_token,
    perframe_obs_token, merged_catalog_module_token,
    _bgsub_token_from_flags as _bgsub_token,
    perframe_label_token, choose_perframe_variants, perframe_variant_summary,
)
from jwst_gc_pipeline.photometry.epsf_hybrid import (
    HYBRID_TOKEN, hybrid_psf_token)
from jwst_gc_pipeline.photometry.measure_offsets import (
    DenseNNMedianAstrometryError, assert_sparse_reference_for_nn_median)
# Imported as field_registry: `fields` is a local variable in these
# drivers (the --field list), and shadowed the module.
from jwst_gc_pipeline import fields as field_registry

filternames = filternames_narrow = ['f410m', 'f212n', 'f466n', 'f405n', 'f187n', 'f182m']

# Every registry that used to live here is now one YAML file: see
# jwst_gc_pipeline/fields.yaml and docs/FIELDS.md.  Adding a target is an edit
# to that file alone.
obs_filters = field_registry.obs_filters()

# NIRISS filter sets, keyed by target.  NIRISS shares filter names with NIRCam,
# so its filters cannot live in the shared ``obs_filters`` map (a NIRCam sgrc
# cross-band merge must NOT pull in the NIRISS f200w/f356w/f158m catalogs, which
# live under <target>/niriss/).  Selected at runtime by _obs_filters_for() when
# the process instrument override is NIRISS.
obs_filters_niriss = field_registry.obs_filters('niriss')


# Per-frame catalog suffix written by each photometry method.
INDIV_MERGE_SUFFIX = {'crowdsource': '_nsky0',
                      'dao': '_basic',
                      'daoiterative': '_iterative',
                      'iterative': '_iterative',
                      }

# Which all-filter merges main() runs, and whether a failure is fatal.
# 'skip' products are optional leftovers of older runs -- a missing input for
# one of them is normal.  The two 'raise' entries are the current science
# products: no inputs for those means the run did not produce what it claims to.
CROWDSOURCE_MERGES = (('', 'skip'), ('_nsky0', 'raise'), ('_unweighted', 'skip'))
DAOPHOT_MERGES = (('basic', 'raise'), ('iterative', 'skip'))


def _run_merge(merge_func, label, on_error, **kwargs):
    """Run one all-filter merge.  `on_error` is 'raise' or 'skip'."""
    if on_error not in ('raise', 'skip'):
        raise ValueError(f"on_error must be 'raise' or 'skip', got {on_error!r}")
    print(f'{label}: starting', flush=True)
    try:
        merge_func(**kwargs)
    except (ValueError, NotImplementedError, OSError, KeyError) as ex:
        if on_error == 'raise':
            raise
        print(f'{label}: skipped ({type(ex).__name__}: {ex})', flush=True)


def _obsid_for_glob(target, proposal, filtername, field=None):
    """The observation number to build an i2d filename from, for this filter.

    Instrument-aware: proposal 2221 numbers its NIRCam and MIRI pointings of
    brick and cloudc in opposite order, so one number per (target, proposal)
    can only ever be right for one of them.  Before this was wired up, a Brick
    F2550W merge globbed the NIRCam number, matched none of the MIRI files, and
    fell back to a less accurate WCS with only a printed warning.

    ``None`` when that instrument did not observe the field under that
    proposal, which callers skip rather than interpolate.

    The registry answers ``'*'`` for a proposal that lists several
    observations.  A proposal in ``PER_OBS_MERGED_PROPOSALS`` merges one
    observation at a time, so there ``field`` names the observation and
    replaces the wildcard with its three-digit token; a glob built from ``'*'``
    pools every pointing's mosaic, and the merge then takes the first match as
    the WCS and pixel-area source for all of them (#817).  A per-observation
    proposal that reaches the wildcard without a ``field``, or with one the
    registry does not list for this instrument, raises.  Registrations that
    claim a whole proposal (10678, ``fields.WILDCARD_OBSID``) have no list to
    check against, so the token is accepted on its shape, as
    ``cataloging._resolved_obsid`` does.  Every other proposal keeps the
    registry answer.
    """
    inst = _inst_token(filtername)
    registry = field_registry.glob_obsid(target, proposal, inst)
    if registry != field_registry.WILDCARD_OBSID or str(proposal) not in PER_OBS_MERGED_PROPOSALS:
        return registry
    if field in (None, ''):
        raise ObservationFieldError(
            f'proposal {proposal} merges per observation and {target} lists '
            f'several {inst} observations, so an i2d glob without --field would '
            f"use obsid '*' and pool every pointing's mosaic.  Pass --field <NNN>.")
    token = observation_field_token(field)
    if '-' in token:
        raise ObservationFieldError(
            f'field={field!r} is a joint token, but proposal {proposal} merges '
            f'one observation at a time.')
    obs = field_registry.BY_NAME[target].observation(proposal)
    listed = tuple(obs.obsids.get(inst, ())) if obs is not None else ()
    if listed and field_registry.WILDCARD_OBSID not in listed:
        if token not in listed:
            raise ObservationFieldError(
                f'field={field!r} (observation {token}) is not one of the {inst} '
                f'observations {list(listed)} that {target}/{proposal} registers, '
                f'so its i2d glob would match nothing.')
    elif not field_registry.is_obsid(token):
        raise ObservationFieldError(
            f'field={field!r} is not shaped like an observation number for '
            f'{target}/{proposal} {inst}.')
    return token


_I2D_OBSERVATION_RE = re.compile(r'-o(\d{3})_')


def _check_single_observation(i2d_matches, target, proposal, filtername):
    """Refuse (or flag) an i2d glob that matched mosaics of several observations.

    A merge reads one mosaic per filter as its WCS and pixel-area source, and
    takes the first match.  Where the matches span several observations the
    first is an arbitrary pointing.  Observations that the registry declares
    joint (sgrb2 MIRI 002 and 998, which tile one field between them) are one
    mosaic set and pass.

    A proposal that merges per observation raises: ``_obsid_for_glob`` already
    scopes its glob, so several observations here mean the scoping was
    bypassed.  Other proposals print a warning and keep the first match, so a
    field that already runs (cloudef MIRI lists three observations under
    ``'*'``) does not start failing until it has been audited.
    """
    seen = sorted({m.group(1) for x in i2d_matches
                   for m in [_I2D_OBSERVATION_RE.search(os.path.basename(x))] if m})
    if len(seen) < 2:
        return
    obs = (field_registry.BY_NAME[target].observation(proposal)
           if target in field_registry.BY_NAME else None)
    joint = obs.joint_obsids.get(_inst_token(filtername), ()) if obs is not None else ()
    if any(set(seen) <= set(token.split('-')) for token in joint):
        return
    message = (f'the {filtername} i2d glob for {target}/{proposal} matched mosaics '
               f'of observations {seen}, which the registry does not declare '
               f'joint; the merge would take {sorted(i2d_matches)[0]} as the WCS '
               f'and pixel-area source for all of them.')
    if str(proposal) in PER_OBS_MERGED_PROPOSALS:
        raise ValueError(message)
    print(f'WARNING: {message}', flush=True)


def _read_offsets_table(path_or_none):
    """Load an offsets table lazily.  `None` means the field aligns in imaging."""
    return None if path_or_none is None else Table.read(path_or_none)


def individual_frame_merge_jobs(target):
    """The (program, filter) pairs to merge.  Task *n* of the SLURM array runs
    entry *n*, so the order is derived in field_registry.merge_jobs rather than taken
    from the order anything was written down in."""
    from jwst_gc_pipeline.photometry.naming import _instrument_override
    instrument = 'niriss' if _instrument_override() == 'NIRISS' else 'nircam'
    if instrument == 'niriss' and target not in obs_filters_niriss:
        instrument = 'nircam'
    return field_registry.merge_jobs(target, instrument)


def _obs_filters_for(target):
    """This target's ``{proposal: [filters]}`` dict, with the NIRISS filter set
    substituted when the process instrument override is NIRISS.

    The key is a PROPOSAL, whatever the ``obs_filters`` name suggests; callers
    that spelled the loop variable ``obsid`` were reading it as an observation
    number."""
    from jwst_gc_pipeline.photometry.naming import _instrument_override
    if _instrument_override() == 'NIRISS' and target in obs_filters_niriss:
        return obs_filters_niriss[target]
    return obs_filters.get(target)

project_obsnum = field_registry.project_obsnum()


def getmtime(x):
    return datetime.datetime.fromtimestamp(os.path.getmtime(x)).strftime('%Y-%m-%d %H:%M:%S')


def sanity_check_individual_table(tbl):
    wl = tbl.meta['filter']
    print(f"SANITY CHECK {wl}")

    tbl = tbl.copy()
    tbl.sort('flux_jy')
    finite_fluxes = tbl['flux_jy'] > 0

    flux_jy = tbl['flux_jy'][finite_fluxes].quantity
    abmag_tbl = tbl['mag_ab'][finite_fluxes].quantity

    abmag = (-2.5 * np.log10(flux_jy / u.Jy) + ABMAG_OFFSET) * u.mag

    print(f'Units of abmag columns are: abmag={abmag.unit}, abmag_tbl={abmag_tbl.unit}')
    if len(flux_jy) == 0:
        # Everything was cut by the `flux_jy > 0` filter above.  The reductions
        # below (nanmax, min/max) have no identity on a zero-size array and
        # raise -- another diagnostic that would stop the merge.
        print("no positive-flux sources in this table, so no brightness "
              "diagnostic")
        return
    assert abmag.unit == u.mag
    assert abmag_tbl.unit == u.mag
    assert flux_jy.unit == u.Jy

    # there are negative fluxes -> nan mags
    # print(f"Maximum difference between the two tables: {np.abs(abmag-abmag_tbl).max()}")
    print(f"Nanmax difference between the two tables: {np.nanmax(np.abs(abmag-abmag_tbl))}")
    # print("NaNs: (mag, flux) ", abmag_tbl[np.isnan(abmag_tbl)], flux_jy[np.isnan(abmag_tbl)])

    fluxcolname = 'flux' if 'flux' in tbl.colnames else 'flux_fit'
    print(f"Max flux in tbl for {wl}: {tbl[fluxcolname].max()};"
          f" in jy={flux_jy.max()}; magmin={abmag_tbl.min()}={np.nanmin(abmag_tbl)}, magmax={abmag_tbl.max()}={np.nanmax(abmag_tbl)}")
    # A DIAGNOSTIC line must never be able to stop a merge.  This indexed
    # [-100] unconditionally, so any table with fewer than 100 rows raised
    # IndexError out of a print -- and because merge_daophot re-raises, it took
    # the whole stage with it.  sickle F1130W (88 sources) killed its m6
    # finalize this way, after m12-m5 had all succeeded.
    n = len(flux_jy)
    if n >= 100:
        print(f"100th brightest flux={flux_jy[-100]} abmag={abmag[-100]} "
              f"abmag_tbl={abmag_tbl[-100]}")
    elif n:
        print(f"faintest of only {n} source(s) (fewer than 100, so no 100th "
              f"brightest): flux={flux_jy[-1]} abmag={abmag[-1]} "
              f"abmag_tbl={abmag_tbl[-1]}")
    else:
        print("no sources in this table, so no brightness diagnostic")


def nanaverage_numpy(data, weights, **kwargs):
    print(data.shape, weights.shape)
    weights = np.where(np.isnan(data) | np.isnan(weights), 0, weights)
    bad = np.all(weights == 0, axis=1)
    weights[bad, :] = 1
    avg = np.average(np.nan_to_num(data),
                     weights=weights,
                     **kwargs
                     )
    avg[bad] = np.nan
    return avg


def nanaverage_dask(data, weights, **kwargs):
    weights = dask.array.from_array(weights)
    data = dask.array.from_array(data)
    weights = dask.array.where(dask.array.isnan(data) | dask.array.isnan(weights), 0, weights)
    bad = dask.array.all(weights == 0, axis=1)
    weights[bad, :] = 1
    avg = dask.array.average(np.nan_to_num(data), weights=weights, **kwargs)
    avg[bad] = np.nan
    return avg.compute()


def shift_individual_catalog(tbl, offsets_table, verbose=True):
    """
    offsets_table:
        A table to use to re-calculate sky coordinates from the WCS after
        shifting it.  This can be used because the catalogs are all
        intrinsically in pixel space, so changing the shift after the fact is OK.
        Using an offset table enables splitting out the re-alignment task from
        here; I want to be able to measure the alignment and be sure it's right
        before applying it.
    """
    if 'Visit' in tbl.meta:
        visit = int(tbl.meta['Visit'])
    elif 'VISIT' in tbl.meta:
        visit = int(tbl.meta['VISIT'])
    elif 'visit' in tbl.meta:
        visit = int(tbl.meta['visit'])
    else:
        print(tbl.meta)
        raise KeyError("'Visit' not found in meta")
    exposure = int(tbl.meta['EXPOSURE'][-5:])
    thismodule = tbl.meta['MODULE']
    if thismodule.endswith('a') or thismodule.endswith('b'):
        thismodule = thismodule+'long'
    filtername = tbl.meta['FILTER']

    offsets_visit_number = np.array([int(vis[-3:]) for vis in offsets_table['Visit']])

    match = ((offsets_visit_number == visit) &
             (offsets_table['Exposure'] == exposure) &
             ((offsets_table['Module'] == thismodule) | (offsets_table['Module'] == thismodule.strip('1234'))) &
             (offsets_table['Filter'] == filtername)
             )

    assert match.sum() == 1
    row = offsets_table[match]

    if 'RAOFFSET' in tbl.meta:
        raoffset = tbl.meta['RAOFFSET'] * u.arcsec
        decoffset = tbl.meta['DEOFFSET'] * u.arcsec
    else:
        # not measured, so we have to assume zero
        raoffset = 0 * u.arcsec
        decoffset = 0 * u.arcsec

    dra = row['dra'][0]*u.arcsec
    ddec = row['ddec'][0]*u.arcsec

    skycoord_colname = 'skycoord' if 'skycoord' in tbl.colnames else 'skycoord_centroid'

    skycoord = tbl[skycoord_colname]
    skycoord = SkyCoord(ra=skycoord.ra - raoffset + dra, dec=skycoord.dec - decoffset + ddec, frame=skycoord.frame)
    tbl[skycoord_colname] = skycoord

    # CORRECTION PROVENANCE (2026-07-13): tag in the CATALOG what was applied,
    # what base it removed, and the convention -- so any later reader can
    # re-derive/verify the table-space tie without the pipeline (mirrors the
    # ABASE*/ATGT*/AOFFCONV cards fix_alignment writes into the FITS frames).
    tbl.meta['APLBASRA'] = float(raoffset.to(u.arcsec).value)   # removed baked RAOFFSET (arcsec, coordinate)
    tbl.meta['APLBASDE'] = float(decoffset.to(u.arcsec).value)
    tbl.meta['APLDRA'] = float(dra.to(u.arcsec).value)          # applied table dra (arcsec, coordinate)
    tbl.meta['APLDDEC'] = float(ddec.to(u.arcsec).value)
    tbl.meta['APLCONV'] = 'coordinate'                          # on-sky effect = *cos(dec)
    tbl.meta['APLROW'] = f"Visit={visit} Exposure={exposure} Module={thismodule} Filter={filtername}"

    print(f"Shifted table from {raoffset:0.4f},{decoffset:0.4f} to {dra:0.4f},{ddec:0.4f}, a difference of {dra-raoffset:0.4f},{ddec-decoffset:0.4f}")

    return tbl


# MIRI imager PSF FWHM (arcsec) per filter.  Used to scale the merge dedup
# radius: the NIRCam-calibrated 0.10" min/max_offset is far TOO TIGHT for the
# broad long-wavelength MIRI PSF (F2550W FWHM 0.80"), so daofind's split
# detections of ONE star (positional scatter ~0.14") survive as many un-merged
# duplicates -> their broad-PSF models STACK in the coadd -> deep over-subtraction
# pits ("pockmarks") + a ~3x over-counted catalog (cloudc F2550W: 2268 rows,
# ~800 real).  Merging sources closer than ~0.5xFWHM is CORRECT: they are
# physically unresolvable at that FWHM.  See project_miri_f2550w_dedup_pileup.
_MIRI_FWHM_ARCSEC = {
    'f560w': 0.207, 'f770w': 0.269, 'f1000w': 0.328, 'f1130w': 0.375,
    'f1280w': 0.420, 'f1500w': 0.488, 'f1800w': 0.591, 'f2100w': 0.674,
    'f2550w': 0.803,
}


def _resolve_dedup_offset(filtername, current):
    """Merge dedup radius: env MERGE_DEDUP_OFFSET_ARCSEC (absolute) >
    MERGE_DEDUP_FWHM_FRAC * per-filter MIRI FWHM > ``current`` (unchanged default).

    Returns an ``astropy`` Quantity in arcsec.  With neither env set, returns
    ``current`` verbatim so existing (NIRCam / unset) behaviour is identical.
    """
    _abs = os.environ.get('MERGE_DEDUP_OFFSET_ARCSEC')
    if _abs is not None:
        try:
            return float(_abs) * u.arcsec
        except ValueError:
            pass
    _frac = os.environ.get('MERGE_DEDUP_FWHM_FRAC')
    if _frac is not None:
        try:
            frac = float(_frac)
        except ValueError:
            frac = 0.0
        fwhm = _MIRI_FWHM_ARCSEC.get(str(filtername).lower())
        if frac > 0 and fwhm is not None:
            return frac * fwhm * u.arcsec
    return current


def _band_fwhm_arcsec(filtername, basepath=None):
    """PSF FWHM of ``filtername`` in arcsec from the FWHM table, or None for
    no ``filtername`` or a band the table lacks.  ``basepath`` is the field
    tree whose ``reduction/fwhm_table.ecsv`` takes precedence over the
    packaged table."""
    if not filtername:
        return None
    from jwst_gc_pipeline.photometry.naming import _instrument_override as _iov
    from jwst_gc_pipeline.reduction.fwhm import fwhm_table_path
    fwhm_tbl = Table.read(fwhm_table_path(basepath, _iov()))
    row = fwhm_tbl[np.char.upper(np.asarray(fwhm_tbl['Filter']).astype(str))
                   == str(filtername).upper()]
    if not len(row):
        return None
    return float(row['PSF FWHM (arcsec)'][0])


#: Disjoint base rows closer than this many PSF FWHM are one star
#: (split_row_owners).  On brick m7, 73-96% of the merged-row pairs inside
#: 0.75 FWHM have disjoint frame sets (F212N, F405N), against 27-50% at
#: 1.0-1.25 FWHM, where real pairs fitted in alternating frames start to
#: contribute.
SPLIT_ROW_RADIUS_FWHM = 0.75


def split_row_radius(filtername, min_offset):
    """Merge radius of :func:`split_row_owners`:
    ``min(min_offset, SPLIT_ROW_RADIUS_FWHM * FWHM)``, or ``min_offset`` when
    the band's FWHM is unknown.  ``min_offset`` is the radius within which
    Loop 1 already calls two detections the same star."""
    fwhm = _band_fwhm_arcsec(filtername)
    if fwhm is None:
        return min_offset
    return min(min_offset, SPLIT_ROW_RADIUS_FWHM * fwhm * u.arcsec)


def split_row_owners(arr_ra, arr_dec, radius, block=65536):
    """Base rows of ``combine_singleframe`` that are one star split in two.

    Loop 1 adds a frame's source as a new base row when it lies more than
    ``min_offset`` from every existing row, judged at that frame's own fitted
    position.  A star whose fit drifted in one frame therefore gets a second
    base row.  Phase 1 hands each frame's single fit of the star to only one
    of the two rows (the mutual nearest-neighbour match), so the rows split the
    star's frames between them, each averages to the full flux, and their
    averaged positions converge.  The merged-catalog residual then subtracts
    the star twice in every frame (brick m7 F405N: one fit matched both
    members of a <0.5 FWHM merged pair 804 times, two distinct fits 6 times).

    Two rows are the same star when their averaged positions lie within
    ``radius`` and no frame contributed to both.  A frame that fitted two
    sources there (a real close pair, or one star fitted twice) contributes to
    both rows and keeps them apart.  Contributions are the Phase 1 matches that
    passed the ``max_offset`` and mutual nearest-neighbour cuts, so a frame
    that fitted both members of a real pair but lost one of them to those cuts
    does not count against the merge.

    Rows merge greedily, closest pair first.  A merge is refused when the two
    groups share a frame or when any two of their rows would lie more than
    ``radius`` apart, so no group is wider than ``radius``.

    Parameters
    ----------
    arr_ra, arr_dec : ndarray, shape (n_src, n_tbl)
        Per-frame positions in degrees, NaN where the frame did not contribute.
    radius : `~astropy.units.Quantity`
        Angular radius within which disjoint rows are merged.
    block : int
        Rows per block for the per-row position sums, which bounds the
        temporaries.

    Returns
    -------
    owner : ndarray of int, shape (n_src,)
        Index of the row each row merges into; ``owner[i] == i`` for a row
        that is kept.
    """
    n_src = arr_ra.shape[0]
    owner = np.arange(n_src)
    present = np.isfinite(arr_ra) & np.isfinite(arr_dec)
    nm = present.sum(axis=1)
    rows = np.nonzero(nm > 0)[0]
    if len(rows) < 2:
        return owner
    pres = present[rows]
    del present
    cnt = nm[rows].astype(float)
    # per-row mean tangent-plane offset in arcsec about one reference
    # position, summed in row blocks
    ra0 = arr_ra[rows[0], np.argmax(pres[0])]
    dec0 = arr_dec[rows[0], np.argmax(pres[0])]
    cosd = np.cos(np.deg2rad(dec0))
    xy = np.empty((len(rows), 2))
    for b0 in range(0, len(rows), block):
        rb, pb = rows[b0:b0 + block], pres[b0:b0 + block]
        dra = (arr_ra[rb] - ra0 + 180.0) % 360.0 - 180.0
        xy[b0:b0 + block, 0] = np.where(pb, dra, 0.0).sum(axis=1) * (cosd * 3600.0)
        del dra
        xy[b0:b0 + block, 1] = np.where(pb, arr_dec[rb] - dec0, 0.0).sum(axis=1) * 3600.0
    xy /= cnt[:, None]
    r_as = radius.to_value(u.arcsec)
    pairs = cKDTree(xy).query_pairs(r_as, output_type='ndarray')
    if len(pairs) == 0:
        return owner
    sep = np.hypot(*(xy[pairs[:, 0]] - xy[pairs[:, 1]]).T)
    pairs = pairs[np.argsort(sep, kind='stable')]

    # union-find over the local indices; a root carries its group's frame set,
    # frame count and member rows
    parent = np.arange(len(rows))
    members = {}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in pairs:
        ri, rj = find(i), find(j)
        if ri == rj or (pres[ri] & pres[rj]).any():
            continue
        mi, mj = members.get(ri, [ri]), members.get(rj, [rj])
        dd = xy[mi][:, None, :] - xy[mj][None, :, :]
        if np.hypot(dd[..., 0], dd[..., 1]).max() > r_as:
            continue
        # the row with more frames survives (ties: the earlier row)
        if (cnt[rj], -rj) > (cnt[ri], -ri):
            ri, rj = rj, ri
        parent[rj] = ri
        pres[ri] |= pres[rj]
        cnt[ri] += cnt[rj]
        members[ri] = mi + mj
        members.pop(rj, None)
    roots = np.array([find(i) for i in range(len(rows))])
    owner[rows] = rows[roots]
    return owner


def fold_split_rows(owner, stacks, saved_match_inds):
    """Apply :func:`split_row_owners` to the Phase 1 stacks of
    ``combine_singleframe``.

    Each absorbed row's frames are copied into its owner (the frame sets are
    disjoint, so nothing is overwritten), the absorbed rows are removed, and
    every frame's match indices are remapped onto the remaining rows.

    Parameters
    ----------
    owner : ndarray of int, shape (n_src,)
        Output of :func:`split_row_owners`.
    stacks : list of ndarray, shape (n_src, n_tbl)
        Phase 1 arrays.  The first must be the RA stack: its finite entries
        mark the contributing frames.  The list is updated in place, one array
        at a time, so a caller that holds no other reference to the arrays
        never has two full copies of the stacks in memory.
    saved_match_inds : list of ndarray
        Per-frame base-row index of every row of that frame.

    Returns
    -------
    stacks : list of ndarray
        The same list, now holding the folded arrays with absorbed rows removed.
    saved_match_inds : list of ndarray
        The remapped per-frame indices.
    """
    n_src = len(owner)
    absorbed = owner != np.arange(n_src)
    if not absorbed.any():
        return stacks, saved_match_inds
    src = np.nonzero(absorbed)[0]
    rr, cc = np.nonzero(np.isfinite(stacks[0][src]))
    dst = owner[src][rr]
    kept = ~absorbed
    for k in range(len(stacks)):
        arr = stacks[k]
        arr[dst, cc] = arr[src[rr], cc]
        stacks[k] = arr[kept]
        del arr
    final = (np.cumsum(kept) - 1)[owner].astype(np.int32)
    saved_match_inds = [final[mi] for mi in saved_match_inds]
    return stacks, saved_match_inds


def _empty_combine_output(tbls, column_names, flux_colname, flux_error_colname,
                          skycoord_colname):
    """The zero-row table ``combine_singleframe`` returns when EVERY frame is empty.

    Its columns are the ones the non-empty output would have for the same
    inputs -- ``skycoord_avg``, the scatter and count columns, and
    ``<col>_avg`` / ``std_<col>_avg`` for the flux columns and for each other
    ``column_names`` entry the frames carry -- so a caller that selects by name
    works on it unchanged.  Columns that exist only when some frame carried
    them (``forced_refit``, the residual-footprint background set) are absent:
    a frame with 0 detections never gets them
    (``cataloging._attach_residual_background`` returns early), so an
    all-empty input has none.
    """
    newtbl = Table()
    newtbl.meta = dict(tbls[0].meta)
    # not measured: the re-match diagnostics have nothing to match against
    newtbl.meta['offsets'] = {tbl.meta['exposure']: (np.nan, np.nan)
                              for tbl in tbls}
    newtbl['skycoord_avg'] = SkyCoord(np.zeros(0) * u.deg, np.zeros(0) * u.deg,
                                      frame='icrs')
    for name, dtype in (('std_ra', 'f8'), ('std_dec', 'f8'), ('nmatch', 'i4'),
                        ('nmatch_good', 'i4'), ('clip_fallback', '?')):
        newtbl[name] = np.zeros(0, dtype=dtype)
    for key in (flux_colname, flux_error_colname):
        newtbl[f'{key}_avg'] = np.zeros(0, dtype='f4')
        newtbl[f'std_{key}_avg'] = np.zeros(0, dtype='f4')
    newtbl[f'{flux_error_colname}_prop'] = np.zeros(0, dtype='f4')
    already_done = ({flux_colname, flux_error_colname, 'ra', 'dec',
                     'skycoord', skycoord_colname} | set(RESBKG_COLUMNS))
    for key in column_names:
        if key in already_done or key not in tbls[0].colnames:
            continue
        newtbl[f'{key}_avg'] = np.zeros(0, dtype='f4')
        newtbl[f'std_{key}_avg'] = np.zeros(0, dtype='f4')
    return newtbl


#: Optional per-frame columns whose presence differs between frames when the
#: catalogs come from runs before and after the option that writes them (#1245
#: ``manual_ext_group_qfit``).  Phase 2 keys on ``tbls[0]``, so a first frame
#: without the column drops it from the merge and a partial column is averaged
#: over the frames that carry it; both are logged.
_PARTIAL_COLUMN_WARN = ('qfit_group',)


def combine_singleframe(tbls, max_offset=0.10 * u.arcsec, realign=False, nanaverage=nanaverage_dask,
                        min_offset=0.10*u.arcsec,
                        offsets_table=None,
                        verbose=True,
                        filtername=None
                        ):
    """

    min_offset :
        The minimum allowed offset to declare a 'new' star.  Anything below this is assumed same star.

    offsets_table:
        A table to use to re-calculate sky coordinates from the WCS after
        shifting it.  This can be used because the catalogs are all
        intrinsically in pixel space, so changing the shift after the fact is OK.
        Using an offset table enables splitting out the re-alignment task from
        here; I want to be able to measure the alignment and be sure it's right
        before applying it.
    """
    if offsets_table is not None:
        tbls = [shift_individual_catalog(tbl, offsets_table, verbose=verbose) for tbl in tbls]

    # Filter-scale the dedup radius (broad MIRI PSF -> tighten-proof; see
    # _resolve_dedup_offset).  Default (no env) leaves min/max_offset unchanged.
    # Prefer the EXPLICIT filtername (threaded from the caller); fall back to the
    # table meta (which the manual daophot per-frame tables do not always carry).
    _filt = str(filtername) if filtername else (
        str(tbls[0].meta.get('filter', '')) if len(tbls) and hasattr(tbls[0], 'meta') else '')
    _min0, _max0 = min_offset, max_offset
    min_offset = _resolve_dedup_offset(_filt, min_offset)
    max_offset = _resolve_dedup_offset(_filt, max_offset)
    if verbose and (min_offset != _min0 or max_offset != _max0):
        print(f"combine_singleframe: filter {_filt!r} dedup radius "
              f"min_offset {_min0}->{min_offset}, max_offset {_max0}->{max_offset}",
              flush=True)

    # set up DAO vs crowd column names
    if 'qf' in tbls[0].colnames:
        qfcn = 'qf'
        ffcn = 'fracflux'
        flux_error_colname = 'dflux'
        flux_colname = 'flux'
        skycoord_colname = 'skycoord'
        column_names = (flux_colname, flux_error_colname, 'qf', 'rchi2', 'fracflux', 'fwhm', 'fluxiso', 'flags', 'spread_model', 'sky', 'ra', 'dec', 'dra', 'ddec', )
        dao = False
    else:
        dao = True
        qfcn = 'qfit'
        ffcn = 'cfit'
        flux_error_colname = 'flux_err'
        flux_colname = 'flux_fit'
        # skycoord comes in as skycoord_centroid but we want it to leave as skycoord
        skycoord_colname = 'skycoord_centroid'
        column_names = (flux_colname, flux_error_colname, 'qfit', 'qfit_group', 'cfit', 'flux_init', 'flags', 'local_bkg', 'iter_detected', 'group_id', 'group_size', 'ra', 'dec', 'dra', 'ddec', ) + RESBKG_COLUMNS

    # Loop 1: Add new sources, which are any that don't have a match in the existing catalog closer than min_offset
    # this loop _only_ adds new sources
    basecrds = None   # set by the first NON-EMPTY frame
    for ii, tbl in enumerate(tbls):
        crds = tbl[skycoord_colname]
        # corner case: some fits resulted in flagged x, y that propagate
        # through; drop rows with non-finite coordinates.
        bad = np.isnan(crds.ra) | np.isnan(crds.dec)
        if np.any(bad):
            tbl = tbl[~bad]
            crds = crds[~bad]
            tbls[ii] = tbl

        # A frame can legitimately have ZERO sources (sickle F1500W: longest
        # wavelength, mostly extended emission -> some exposures detect nothing).
        # match_to_catalog_sky crashes on a length-0 catalog, so skip empty frames
        # (they contribute no new sources) and let the first non-empty frame seed
        # the base.
        if len(crds) == 0:
            print(f"combine_singleframe: exposure "
                  f"{tbl.meta.get('exposure','?')} has 0 sources; skipping",
                  flush=True)
            continue
        if basecrds is None:
            basecrds = crds
        else:
            _, sep, _ = crds.match_to_catalog_sky(basecrds, nthneighbor=1)

            # add new sources to the cat iff their separation from an existing source in the catalog is >min
            keep = sep > min_offset

            newcrds = crds[keep]
            basecrds = SkyCoord([basecrds, newcrds])
            print(f"Added {len(newcrds)} new sources in exposure {tbl.meta['exposure']} {tbl.meta['MODULE'] if 'MODULE' in tbl.meta else ''} [total={len(basecrds)}]")
        print(f"Iteration {ii}: There are a total of {len(basecrds)} sources in the base coordinate list [method={'daophot' if dao else 'crowdsource'}]")

    if basecrds is None:
        # Every frame was empty, so there is nothing to combine.  This used to
        # fall through to ``len(basecrds)`` below and die with a bare
        # ``TypeError: object of type 'NoneType' has no len()`` (gc3571 o003,
        # 2026-11-03).  Whether an all-empty filter is acceptable is the
        # caller's decision -- ``merge_individual_frames`` refuses it unless the
        # (observation, filter) is allowlisted -- so say what happened and
        # return the zero-row table the same inputs would have produced.
        print(f"combine_singleframe: all {len(tbls)} frames have 0 sources; "
              f"returning a zero-row table", flush=True)
        return _empty_combine_output(tbls, column_names, flux_colname,
                                     flux_error_colname, skycoord_colname)

    # do one loop of re-matching
    # We use only mutual best-matches for the realignment measurement to avoid spurious matches, e.g., if there are three stars in a line, we only want to match two if they are each other's best match
    # FORBIDDEN-METHOD GUARD: when ``realign=True`` the loop below applies the
    # MEDIAN of nearest-neighbour matches to each exposure's sky coordinates.
    # Against the dense internal base catalogue that is the dense-NN-median method
    # that corrupted brick-1182; refuse it (realign defaults False, so production
    # merges are unaffected).  Re-enable relative alignment only via offset-
    # histogram stacking.
    # NB the guard is keyed on `rematch`, not on `realign` -- see below.  It is
    # evaluated after `rematch` is computed.
    # The re-matching loop is only *applied* when ``realign=True``; on the
    # production ``realign=False`` path it exists solely for the per-exposure
    # offset diagnostic print, yet it still ran the expensive mutual
    # match_to_catalog_sky pass and opened every exposure's FITS header.
    # Skip it unless realigning (or MERGE_REMATCH_DIAGNOSTICS=1 explicitly
    # requests the diagnostic); the per-exposure offsets are then recorded
    # as NaN ("not measured") in newtbl.meta['offsets'].
    rematch = realign or os.environ.get('MERGE_REMATCH_DIAGNOSTICS', '') == '1'
    # FORBIDDEN-METHOD GUARD (issue #314), and it has to bite differently in the
    # two modes.
    #
    # The loop below takes the MEDIAN of a mutual nearest-neighbour match and
    # stores it in `tbl.meta['ra_offset']`/`['dec_offset']`.  Against a dense
    # internal base catalogue that is the dense-NN-median method that corrupted
    # brick-1182.  The guard used to be keyed on `realign`, which covers only
    # the branch that APPLIES the median -- so with `realign=False` and
    # MERGE_REMATCH_DIAGNOSTICS=1 the same number was computed against the same
    # base and written to the same metadata key, ungated.  "It is only a
    # diagnostic" is not a property of the number: it is stored under a name a
    # reader can consume as a correction.
    #
    # realign=True  -> RAISE.  The median would move the coordinates.
    # realign=False -> do not raise, but REFUSE TO RECORD: the diagnostic's
    #                  other outputs (per-exposure separations, counts) are
    #                  legitimate and some callers want them on a dense base,
    #                  so the loop still runs and only the offset metadata is
    #                  NaN'd, with a line saying why.  Refusing outright would
    #                  make a forbidden-method guard the reason an unrelated
    #                  diagnostic cannot run.
    # realign=False and no flag -> the loop is not reached at all; NaN already.
    dense_nn_refused = False
    if rematch and basecrds is not None:
        try:
            assert_sparse_reference_for_nn_median(
                basecrds, max_offset,
                context=(f"combine_singleframe(realign={realign}) "
                         f"frame-to-frame base catalog"))
        except DenseNNMedianAstrometryError:
            if realign:
                raise
            dense_nn_refused = True
            print("combine_singleframe: the re-match base catalog is DENSE, so "
                  "meta['ra_offset']/['dec_offset'] will be recorded as NaN "
                  "(not measured) -- a nearest-neighbour median against a dense "
                  "reference is the method ASTROMETRY RULE #1 forbids, and "
                  "MERGE_REMATCH_DIAGNOSTICS=1 does not make the number safe to "
                  "store.  The per-exposure separations below are unaffected.",
                  flush=True)
    if not rematch:
        print("Skipping re-matching diagnostics (realign=False; set "
              "MERGE_REMATCH_DIAGNOSTICS=1 to enable)", flush=True)
    else:
        print("Starting re-matching", flush=True)
    for ii, tbl in enumerate(tbls):
        if not rematch:
            tbl.meta['ra_offset'] = np.nan
            tbl.meta['dec_offset'] = np.nan
            tbl.meta['dra_offset'] = np.nan
            tbl.meta['ddec_offset'] = np.nan
            continue
        crds = tbl[skycoord_colname]
        if len(crds) == 0:   # empty exposure -> nothing to re-match
            tbl.meta['ra_offset'] = np.nan
            tbl.meta['dec_offset'] = np.nan
            tbl.meta['dra_offset'] = np.nan
            tbl.meta['ddec_offset'] = np.nan
            continue

        match_inds, _, _ = crds.match_to_catalog_sky(basecrds, nthneighbor=1)
        reverse_match_inds, reverse_sep, _ = basecrds.match_to_catalog_sky(crds, nthneighbor=1)
        mutual_reverse_matches = (match_inds[reverse_match_inds] == np.arange(len(reverse_match_inds)))

        # do one iteration of bulk offset measurement
        radiff = (crds.ra[reverse_match_inds[mutual_reverse_matches]] - basecrds[mutual_reverse_matches].ra).to(u.arcsec)
        decdiff = (crds.dec[reverse_match_inds[mutual_reverse_matches]] - basecrds[mutual_reverse_matches].dec).to(u.arcsec)

        # don't allow sep=0, since that's self-reference.  Use stringent qf, fracflux
        # DEBUG print(f"len(crds) = {len(crds)} len(basecrds) = {len(basecrds)} len(match_inds)={len(match_inds)} match_inds.max={match_inds.max()} len(reverse_match_inds)={len(reverse_match_inds)} reverse_match_inds.max={reverse_match_inds.max()} len(mutual_matches)={len(mutual_matches)}")
        if dao:
            oksep = (reverse_sep[mutual_reverse_matches] < max_offset) & (reverse_sep[mutual_reverse_matches] != 0) & (tbl[reverse_match_inds[mutual_reverse_matches]][qfcn] < 0.40) & (tbl[reverse_match_inds[mutual_reverse_matches]][ffcn] < 0.40)
        else:
            oksep = (reverse_sep[mutual_reverse_matches] < max_offset) & (reverse_sep[mutual_reverse_matches] != 0) & (tbl[reverse_match_inds[mutual_reverse_matches]][qfcn] > 0.95) & (tbl[reverse_match_inds[mutual_reverse_matches]][ffcn] > 0.85)
        medsep_ra, medsep_dec = np.median(radiff[oksep]), np.median(decdiff[oksep])
        dmedsep_ra, dmedsep_dec = mad_std(radiff[oksep]), mad_std(decdiff[oksep])
        if dense_nn_refused:
            # NaN *carrying the same unit* the measured path stores, so a reader
            # doing `.to(u.marcsec)` or `float()` behaves the same on the refused
            # and the measured path.  A bare float here would make the refusal
            # surface as a TypeError somewhere unrelated.
            tbl.meta['ra_offset'] = np.nan * u.arcsec
            tbl.meta['dec_offset'] = np.nan * u.arcsec
            tbl.meta['dra_offset'] = np.nan * u.arcsec
            tbl.meta['ddec_offset'] = np.nan * u.arcsec
        else:
            tbl.meta['ra_offset'] = medsep_ra
            tbl.meta['dec_offset'] = medsep_dec
            tbl.meta['dra_offset'] = dmedsep_ra
            tbl.meta['ddec_offset'] = dmedsep_dec

        with fits.open(tbl.meta['FILENAME']) as fh:
            if 'RAOFFSET' in fh['SCI'].header:
                dra_header = fh['SCI'].header['RAOFFSET']
                ddec_header = fh['SCI'].header['DEOFFSET']
            else:
                # assume zero
                dra_header = 0.0
                ddec_header = 0.0

        _exp_id = (f"Exposure {tbl.meta['exposure']} "
                   f"{tbl.meta['MODULE'] if 'MODULE' in tbl.meta else ''}")
        if dense_nn_refused:
            # Print the refusal ON THE SAME LINE as the number.  "was offset by
            # X +/- Y" is measurement grammar: printed on its own it is the same
            # hazard as storing it, one step removed -- it is exactly the form
            # someone reads off a log and copies into an offsets table by hand.
            # So the value is shown only as un-usable diagnostic evidence, never
            # as a measurement.
            print(f"{_exp_id} NOT MEASURED (dense-NN-median REFUSED, "
                  f"ASTROMETRY RULE #1): the refused value was "
                  f"({medsep_ra.to(u.marcsec).value:.3f}, "
                  f"{medsep_dec.to(u.marcsec).value:.3f}) mas over "
                  f"{oksep.sum()} matches -- DO NOT copy this into an offsets "
                  f"table; it is a nearest-neighbour median against a dense "
                  f"reference and it collapses toward zero.  "
                  f"dra={dra_header:7.5g} ddec={ddec_header:7.5g}")
        else:
            print(f"{_exp_id} was offset by {medsep_ra.to(u.marcsec):10.3f}+/-{dmedsep_ra.to(u.marcsec):7.3f},"
                  f" {medsep_dec.to(u.marcsec):10.3f}+/-{dmedsep_dec.to(u.marcsec):7.3f} based on {oksep.sum()} matches.  dra={dra_header:7.5g} ddec={ddec_header:7.5g}")

        # for tbl0, should be nan (all self-match)
        if realign and not np.isnan(medsep_ra) and not np.isnan(medsep_dec):
            newcrds = SkyCoord(crds.ra - medsep_ra, crds.dec - medsep_dec, frame=crds.frame)
            tbl[skycoord_colname] = newcrds

    if realign:
        print("Realigning")
        # remake base coordinates after the rematching
        basecrds = None
        for ii, tbl in enumerate(tbls):
            crds = tbl[skycoord_colname]
            if len(crds) == 0:
                continue
            if basecrds is None:
                basecrds = crds
            else:
                _, sep, _ = crds.match_to_catalog_sky(basecrds, nthneighbor=1)

                # add new sources to the cat iff their separation from an existing source in the catalog is >min
                keep = (sep > min_offset)

                newcrds = crds[keep]
                basecrds = SkyCoord([basecrds, newcrds])
                print(f"Added {len(newcrds)} new sources in exposure {tbl.meta['exposure']} {tbl.meta['MODULE'] if 'MODULE' in tbl.meta else ''}")

    print(f"There are a total of {len(basecrds)} sources in the base coordinate list after rematching")

    assert flux_error_colname in tbls[0].colnames
    assert flux_error_colname in column_names

    # -- Memory-streaming refactor (2026-04-23) -------------------------------
    # The previous version allocated all per-column 2-D arrays of shape
    # (n_src, n_tbl) up front -- ~94 GB for the F200W brick merge, which
    # OOM'd even at 512 GB due to squaring temporaries later on.  The
    # refactor below runs in two phases:
    #
    #   Phase 1 -- allocate just ra/dec/flux/flux_err to compute the
    #              mask (sigma-clip on flux and position), weights, the
    #              position averages, and the flux/flux_err reductions.
    #              Saves per-tbl ``match_inds`` and ``keep`` so Phase 2
    #              doesn't repeat the expensive ``match_to_catalog_sky``.
    #              Peak Phase 1 memory for F200W brick ~= 4 x 4.4M x 192
    #              x 8 bytes = 27 GB.
    #   Phase 2 -- stream each remaining column one at a time: allocate
    #              one 2-D array, fill from saved match indices, compute
    #              ``_avg`` + ``std_*_avg``, free.  Peak ~7 GB per column.
    #
    # Output columns preserved: the 1-D ``_avg`` / ``std_*_avg`` columns
    # for every key in ``column_names``, plus ``skycoord_avg``, ``nmatch``,
    # ``nmatch_good``, ``std_ra``, ``std_dec``, and
    # ``f'{flux_error_colname}_prop'``.  The 2-D per-exposure arrays are
    # NOT kept in the returned table (they were the memory culprit and
    # downstream code doesn't consume them; the _allcols variant written
    # by the caller now contains only these per-source columns).
    # ------------------------------------------------------------------------

    n_src = len(basecrds)
    n_tbl = len(tbls)

    # Save per-tbl match results for Phase 2 reuse.
    # match_inds is a length-n_tbl_rows int array (index into basecrds for
    # each row in this tbl).  Kept as int32 to save RAM.
    saved_match_inds = [None] * n_tbl
    saved_keep = [None] * n_tbl

    # Phase 1: ra/dec/flux/flux_err stack.
    # ra/dec stay float64: at ~270 deg, float32 has ~0.1" quantum which
    # destroys astrometric precision (we need ~5 mas).  flux and
    # flux_err are fine in float32 (values span 10-1e6, flux ratios and
    # sigma-clip masks are tolerant to 1e-7 relative precision).
    print(f"Phase 1: stacking ra/dec/flux/flux_err for {n_src} sources x {n_tbl} tables", flush=True)
    arr_ra = np.full((n_src, n_tbl), np.nan, dtype='float64')
    arr_dec = np.full((n_src, n_tbl), np.nan, dtype='float64')
    arr_flux = np.full((n_src, n_tbl), np.nan, dtype='float32')
    arr_fluxerr = np.full((n_src, n_tbl), np.nan, dtype='float32')

    for ii, tbl in enumerate(tqdm(tbls, desc='Phase 1 (ra/dec/flux stack)')):
        crds = tbl[skycoord_colname]
        if len(crds) == 0:
            # empty exposure (e.g. F1500W frame with no detections): contributes
            # no matches; leave its column NaN.
            saved_match_inds[ii] = np.array([], dtype=np.int32)
            saved_keep[ii] = np.array([], dtype=bool)
            print(f"P1 {ii}: exposure {tbl.meta.get('exposure','?')} has 0 "
                  f"sources; skipping", flush=True)
            continue
        match_inds, sep, _ = crds.match_to_catalog_sky(basecrds, nthneighbor=1)
        reverse_match_inds, _, _ = basecrds.match_to_catalog_sky(crds, nthneighbor=1)
        mutual_matches = (reverse_match_inds[match_inds] == np.arange(len(match_inds)))
        keep = (sep < max_offset) & mutual_matches

        # Cast match_inds to int32 to halve memory (n_src < 2^31 in
        # practice) and keep keep as bool.
        saved_match_inds[ii] = match_inds.astype(np.int32, copy=False)
        saved_keep[ii] = keep

        mi_keep = match_inds[keep]
        arr_ra[mi_keep, ii] = crds.ra.deg[keep]
        arr_dec[mi_keep, ii] = crds.dec.deg[keep]
        arr_flux[mi_keep, ii] = tbl[flux_colname][keep]
        arr_fluxerr[mi_keep, ii] = tbl[flux_error_colname][keep]
        print(f"P1 {ii}: Added {keep.sum()} of {len(keep)} sources from exposure "
              f"{tbl.meta['exposure']} {tbl.meta['MODULE'] if 'MODULE' in tbl.meta else ''} [total={n_src}]",
              flush=True)

    # Rows of one star that Loop 1 split in two: their frames are disjoint and
    # their averaged positions lie within 0.75 FWHM (at most min_offset, the
    # radius Loop 1 itself calls "same star").  See split_row_owners.
    _split_radius = split_row_radius(_filt, min_offset)
    owner = split_row_owners(arr_ra, arr_dec, _split_radius)
    n_split = int((owner != np.arange(n_src)).sum())
    if n_split:
        # hand the stacks over so fold_split_rows can free each one as it goes
        stacks = [arr_ra, arr_dec, arr_flux, arr_fluxerr]
        del arr_ra, arr_dec, arr_flux, arr_fluxerr
        stacks, saved_match_inds = fold_split_rows(owner, stacks, saved_match_inds)
        arr_ra, arr_dec, arr_flux, arr_fluxerr = stacks
        del stacks
        n_src = arr_ra.shape[0]
    print(f"Phase 1: merged {n_split} split-star row(s) (disjoint frames, "
          f"averaged positions within {_split_radius.to(u.arcsec):.3f}) "
          f"[total={n_src}]", flush=True)
    del owner

    print("Phase 1 stack done; computing mask / weights / position averages", flush=True)
    nmatch = np.isfinite(arr_flux).sum(axis=1).astype(np.int32)

    # Sigma-clip flux and positions to identify per-source outliers.
    clip_flux = sigma_clip(arr_flux, stdfunc='mad_std', axis=1)
    clip_ra = sigma_clip(arr_ra, stdfunc='mad_std', axis=1)
    clip_dec = sigma_clip(arr_dec, stdfunc='mad_std', axis=1)
    to_mask = clip_flux.mask | clip_ra.mask | clip_dec.mask
    keepmask = ~to_mask

    # ALL-CLIPPED FALLBACK: with 3-4 frames, mad_std comes from two or three
    # near-equal values, so each axis can clip a frame that agrees to a few
    # per cent in flux or 1-2 mas in position, and the UNION of the three
    # per-axis masks can then cover every frame.  Such a source got
    # nmatch_good=0, a NaN position, and was dropped as "nan coordinates" by
    # the caller.  wd2 m7 (#1160): 49 / 68 / 64 rows in F277W / F250M / F300M,
    # 39 / 55 / 49 of them within 0.3 mag and 0.08" of a dolphot star; no
    # single axis masked every frame of any of them.  Fall back to every
    # frame with a finite flux and position for those sources only.
    _all_clipped = (nmatch > 0) & ~keepmask.any(axis=1)
    if _all_clipped.any():
        keepmask[_all_clipped] = (np.isfinite(arr_flux) & np.isfinite(arr_ra)
                                  & np.isfinite(arr_dec))[_all_clipped]
        print(f"Phase 1: the flux/ra/dec sigma clip masked every frame of "
              f"{int(_all_clipped.sum())} source(s); those use all their "
              f"finite frames", flush=True)
    nmatch_good = keepmask.sum(axis=1).astype(np.int32)

    # free clip objects (they reference the big arrays)
    del clip_flux, clip_ra, clip_dec

    # weights: inverse-variance flux weighting, zeroed where masked
    weights = (1.0 / (arr_fluxerr**2)) * keepmask

    # 2026-06-04: position averages MUST NOT depend on flux_err.
    # Per-frame fits with NaN flux_err (flag=48/49 near_bound +
    # no_covariance: singular covariance matrix but flux_fit / x_fit /
    # y_fit are valid) would otherwise contribute zero weight to
    # position averaging.  A source whose every matched frame has NaN
    # flux_err, or whose few valid-err matches all get sigma-clipped
    # by clip_ra/dec on tiny position spread, ends up with all-zero
    # weights -> nanaverage returns NaN -> avg_ra/dec NaN -> the
    # source is then dropped by the minimal-step NaN-sky reject in
    # ``combine_singleframe``'s caller.  Diagnosed on sickle F480M
    # iter3 star 2 faint target (basecrds[25338]): 8 valid finite
    # positions across 8 frames, 6 of 8 had NaN flux_err, the 2
    # valid-err entries were clipped by clip_ra -> all-zero weights ->
    # NaN avg -> source dropped.  ~31k of 45k merged-exposure rows
    # were silently lost this way before the fix.  Use uniform
    # (keepmask) weights for position averaging.
    pos_weights = keepmask.astype('float32')

    # For flux / flux_err averages we keep inverse-variance weighting
    # where it is available, but fall back to uniform (keepmask)
    # weights per row when the inverse-variance weights are all NaN /
    # zero -- otherwise the same sources have NaN flux_avg.
    finite_iv_per_row = np.any(np.isfinite(weights) & (weights > 0),
                               axis=1)
    weights_with_fallback = np.where(finite_iv_per_row[:, None],
                                     weights, pos_weights)

    # position averages
    _t0 = time.time()
    print(f"Phase 1: position+flux nanaverages over {n_src}x{n_tbl} "
          f"(nanaverage={getattr(nanaverage, '__name__', nanaverage)})...", flush=True)
    avg_ra = nanaverage(arr_ra, axis=1, weights=pos_weights)
    avg_dec = nanaverage(arr_dec, axis=1, weights=pos_weights)
    std_ra = nanaverage((arr_ra - avg_ra[:, None])**2, weights=pos_weights, axis=1)**0.5
    std_dec = nanaverage((arr_dec - avg_dec[:, None])**2, weights=pos_weights, axis=1)**0.5

    # A position scatter of EXACTLY 0 in both axes is never a real across-exposure
    # measurement: it means the kept per-frame positions were byte-identical, which
    # happens when a source has < 2 independently-fit positions OR its per-frame
    # positions were copied from a fixed seed (forced/seeded refit -- the on-disk
    # ``skycoord_centroid`` is the same seed value in every exposure while the flux
    # is fit per frame; ``forced_refit`` rows).  Reporting std=0 is FALSE precision
    # (a perfect "0 mas") that lets such a source pass the position-scatter QC gate
    # (``cataloging.nmatch_confirm_maxpos_mas``, ``0 <= maxpos``) for FREE, even
    # though its position was never measured across frames.  Two independently-fit
    # float positions are never bit-identical, so an exact 0 is a reliable marker of
    # this degeneracy.  Mark the scatter undefined (NaN) so the QC gate's
    # ``isfinite`` guard withholds the astrometric confirm instead of granting it.
    # (Diagnosed on brick m8 2026-07-29: ~0.2-0.6% of nmatch>3 LW sources; ~8x
    # enriched in forced_refit.  The real per-frame scatter is not recoverable at
    # merge time because skycoord_centroid was already collapsed upstream -- that
    # upstream collapse is the deeper root cause, tracked separately.)
    _pos_degenerate = np.isfinite(std_ra) & np.isfinite(std_dec) & (std_ra == 0) & (std_dec == 0)
    _n_degenerate = int(_pos_degenerate.sum())
    if _n_degenerate:
        print(f"Phase 1: {_n_degenerate} source(s) have exactly-zero position "
              f"scatter (copied/seeded per-frame positions) -> std_ra/std_dec set "
              f"NaN (undefined, not 0 mas)", flush=True)
        std_ra = np.where(_pos_degenerate, np.nan, std_ra)
        std_dec = np.where(_pos_degenerate, np.nan, std_dec)

    avgpos = SkyCoord(avg_ra, avg_dec, unit=(u.deg, u.deg), frame='icrs')
    print(f"Phase 1: position averages done in {time.time()-_t0:.1f}s", flush=True)

    # free ra/dec arrays -- no longer needed
    del arr_ra, arr_dec

    # flux and flux_err reductions
    _t0 = time.time()
    flux_avg = nanaverage(arr_flux, weights=weights_with_fallback, axis=1)
    std_flux_avg = nanaverage((arr_flux - flux_avg[:, None])**2, weights=weights_with_fallback, axis=1)**0.5
    flux_err_avg = nanaverage(arr_fluxerr, weights=weights_with_fallback, axis=1)
    std_flux_err_avg = nanaverage((arr_fluxerr - flux_err_avg[:, None])**2, weights=weights_with_fallback, axis=1)**0.5
    # flux_err_prop uses original inverse-variance weights only, since it
    # is the formal propagated uncertainty 1/sqrt(sum(1/sigma^2)) over the
    # kept (unclipped) frames; rows with no inverse-variance contribution
    # legitimately have NaN here.
    # (2026-07-21 fix: the previous expression
    #  sqrt(nansum(sigma^2 * w) / nansum(w)) with w = keepmask/sigma^2 has
    #  numerator == N_good, so it evaluated to sqrt(N_good / sum(w)) --
    #  sqrt(N_good) LARGER than the inverse-variance propagated error.)
    _sum_w = np.nansum(weights, axis=1)
    with np.errstate(divide='ignore'):
        flux_err_prop = np.where(_sum_w > 0, 1.0 / np.sqrt(_sum_w), np.nan)
    del _sum_w
    print(f"Phase 1: flux averages done in {time.time()-_t0:.1f}s", flush=True)

    # free phase-1 big arrays (keep weights / keepmask -- needed in Phase 2)
    del arr_flux, arr_fluxerr

    # Build newtbl with per-source columns
    newtbl = Table()
    newtbl.meta = dict(tbls[0].meta)
    newtbl.meta['offsets'] = {tbl.meta['exposure']: (tbl.meta['ra_offset'], tbl.meta['dec_offset'])
                              for tbl in tbls}
    newtbl['skycoord_avg'] = avgpos
    newtbl['std_ra'] = std_ra
    newtbl['std_dec'] = std_dec
    newtbl['nmatch'] = nmatch
    newtbl['nmatch_good'] = nmatch_good
    # nmatch_good == nmatch on a fallback row, the same as on a row with no
    # clipped frame; this flag tells the two apart.
    newtbl['clip_fallback'] = _all_clipped
    newtbl.meta['clip_fallback'] = (
        'True when the flux/ra/dec sigma clip masked every frame of this '
        'source, so its averages use all frames with a finite flux and '
        'position (#1160)')
    del _all_clipped
    newtbl[f'{flux_colname}_avg'] = flux_avg
    newtbl[f'std_{flux_colname}_avg'] = std_flux_avg
    newtbl[f'{flux_error_colname}_avg'] = flux_err_avg
    newtbl[f'std_{flux_error_colname}_avg'] = std_flux_err_avg
    newtbl[f'{flux_error_colname}_prop'] = flux_err_prop
    newtbl.meta[f'{flux_error_colname}_prop'] = ('propagated uncertainty on flux = 1/sqrt(sum(1/sigma^2))'
                                                 ' over kept (unclipped) frames')

    # Phase 2: stream the remaining columns one at a time.
    # ra/dec are skipped because their summaries are already in newtbl
    # (skycoord_avg, std_ra, std_dec).  flux and flux_err are already done.
    # The resbkg_* columns are excluded here and combined separately below:
    # Phase 2 weights everything by inverse FLUX variance, which is the wrong
    # weight for a background measurement (a bright star does not make its own
    # sky better determined).  They get npix/rms**2 instead.
    already_done = {flux_colname, flux_error_colname, 'ra', 'dec',
                    'skycoord', skycoord_colname} | set(RESBKG_COLUMNS)
    _p2_cols = [k for k in column_names
                if k not in already_done and k in tbls[0].colnames]
    print(f"Phase 2: streaming {len(_p2_cols)} remaining columns one at a time "
          f"(n_src={n_src}, n_tbl={n_tbl}, ~{n_src*n_tbl*4/1e9:.2f} GB/column "
          f"float32); columns={_p2_cols}", flush=True)
    for _ci, key in enumerate(column_names):
        if key in already_done:
            continue
        if key not in tbls[0].colnames:
            print(f"  Skipping {key} (not in tbls[0])", flush=True)
            if key in _PARTIAL_COLUMN_WARN:
                _have = sum(key in tbl.colnames for tbl in tbls)
                if _have:
                    print(f"  WARNING: {key} is dropped because tbls[0] lacks "
                          f"it, but {_have} of {len(tbls)} frames carry it "
                          f"(mixed per-frame catalogs from before and after "
                          f"the option)", flush=True)
            continue
        if key in _PARTIAL_COLUMN_WARN:
            _have = sum(key in tbl.colnames for tbl in tbls)
            if _have < len(tbls):
                print(f"  WARNING: {key}_avg averages only the {_have} of "
                      f"{len(tbls)} frames that carry {key}", flush=True)
        _t0 = time.time()
        print(f"  Phase 2 [{_ci}] column {key!r}: allocating + filling "
              f"({n_src}x{n_tbl})...", flush=True)
        arr = np.full((n_src, n_tbl), np.nan, dtype='float32')
        for ii, tbl in enumerate(tbls):
            if key not in tbl.colnames:
                continue
            keep = saved_keep[ii]
            mi = saved_match_inds[ii]
            arr[mi[keep], ii] = tbl[key][keep]
        _t_fill = time.time()
        print(f"  Phase 2 [{_ci}] column {key!r}: fill done in {_t_fill-_t0:.1f}s; "
              f"running nanaverage (mean) over {n_src}x{n_tbl}...", flush=True)
        # Use weights_with_fallback (same rationale as flux averages
        # in Phase 1): a basecrds source whose every matched frame has
        # NaN flux_err must still produce a non-NaN average of qfit,
        # cfit, flags, etc. or it gets dropped at the minimal step.
        key_avg = nanaverage(arr, weights=weights_with_fallback, axis=1)
        _t_mean = time.time()
        print(f"  Phase 2 [{_ci}] column {key!r}: mean done in {_t_mean-_t_fill:.1f}s; "
              f"running nanaverage (std)...", flush=True)
        std_key = nanaverage((arr - key_avg[:, None])**2, weights=weights_with_fallback, axis=1)**0.5
        newtbl[f'{key}_avg'] = key_avg
        newtbl[f'std_{key}_avg'] = std_key
        del arr
        print(f"  Phase 2 [{_ci}] column {key!r}: DONE (std {time.time()-_t_mean:.1f}s, "
              f"total {time.time()-_t0:.1f}s)", flush=True)

    # --- overshoot forced refit: carry the per-frame flag to the source ---
    # ``forced_refit`` marks a fit redone because a brighter neighbour's model
    # overshot this source (``cataloging.py``, the 1.2x overshoot pass).  Those
    # magnitudes carry a measured bias: injected stars 4-14 px from a bright
    # neighbour come back 0.31/0.44/0.76 mag too BRIGHT at 14.5-15.5, 15.5-16.5
    # and 16.5-17.5 on refit rows, against 0.01-0.05 mag on rows the refit left
    # alone and +0.002 mag for isolated stars (#932, measured on o132 F480M).
    # Phase 2's inverse-variance mean is the wrong summary for a flag, so the
    # fraction is counted over the frames that contributed a row -- unweighted,
    # so it reads as "how much of this magnitude came from the refit".  Without
    # it the merged catalog has no way to isolate the affected rows: the
    # per-frame position scatter cannot show them either (see std_ra/std_dec
    # above), and the flag existed only per frame before #931.
    if any('forced_refit' in _t.colnames for _t in tbls):
        _fr = np.zeros((n_src, n_tbl), dtype=bool)
        _fr_seen = np.zeros((n_src, n_tbl), dtype=bool)
        for ii, tbl in enumerate(tbls):
            if 'forced_refit' not in tbl.colnames:
                continue
            keep = saved_keep[ii]
            mi = saved_match_inds[ii]
            _fr[mi[keep], ii] = np.asarray(tbl['forced_refit'], dtype=bool)[keep]
            _fr_seen[mi[keep], ii] = True
        _n_forced = _fr.sum(axis=1)
        _n_seen = _fr_seen.sum(axis=1)
        newtbl['forced_refit_nframes'] = _n_forced.astype('int16')
        newtbl['forced_refit_frac'] = np.where(
            _n_seen > 0, _n_forced / np.maximum(_n_seen, 1), np.nan).astype('float32')
        newtbl.meta['forced_refit_frac'] = (
            'fraction of the frames contributing to this source whose fit came '
            'from the overshoot forced refit; those fluxes read too bright '
            '(#932).  The denominator counts only frames whose catalog carries '
            'the flag: a frame from a run predating it recorded no refits, so '
            'counting it as "not refit" would dilute the fraction and understate '
            'the contamination.  NaN when no contributing frame carried it.')
        newtbl.meta['forced_refit_nframes'] = (
            'number of contributing frames whose fit came from the overshoot '
            'forced refit')
        print(f"forced_refit: {int((_n_forced > 0).sum())} of {n_src} source(s) "
              f"have >=1 forced-refit frame; "
              f"{int((_fr_seen.sum(axis=1) > 0).sum())} source(s) have the flag "
              f"on at least one frame", flush=True)
        del _fr, _fr_seen

    # --- residual-footprint background: dedicated inverse-variance combine ---
    # Sigma-clipped across frames, weighted by npix/rms**2 (the inverse variance
    # of each footprint's MEAN), not by flux error.  See
    # photometry/residual_background.py.
    # Gate on ANY table, not tbls[0].  A frame with 0 detections never gets
    # these columns (cataloging._attach_residual_background returns early), and
    # combine_singleframe treats 0-source frames as an ordinary expected case
    # -- so a single empty exposure landing at index 0, or a partial re-run
    # leaving an old-format catalog there, silently deleted all the merged
    # columns.  The stacking loop below already handles the mixed case.
    if any(k in _t.colnames for _t in tbls for k in RESBKG_COLUMNS):
        _t0 = time.time()
        # Phase 1/2's weight arrays are dead by here and are (n_src, n_tbl)
        # each; drop them before allocating three more stacks of that size.
        del weights, pos_weights, weights_with_fallback
        print(f"Residual-footprint background: stacking {len(RESBKG_COLUMNS)} "
              f"columns ({n_src}x{n_tbl}) for the weighted combine...", flush=True)
        _stack = {}
        for key in RESBKG_COLUMNS:
            _a = np.full((n_src, n_tbl), np.nan, dtype='float32')
            for ii, tbl in enumerate(tbls):
                if key not in tbl.colnames:
                    continue
                keep = saved_keep[ii]
                mi = saved_match_inds[ii]
                _a[mi[keep], ii] = tbl[key][keep]
            _stack[key] = _a
        # npix is a count: absent frames must read 0, not NaN
        _stack['modelsub_bkg_npix'] = np.nan_to_num(_stack['modelsub_bkg_npix'], nan=0.0)
        _combined = combine_resbkg_frames(_stack['modelsub_bkg'],
                                          _stack['modelsub_bkg_rms'],
                                          _stack['modelsub_bkg_npix'])
        # Carry npix too: the per-frame docstring sells it as the discriminator
        # between "edge-clipped footprint" and "no data", and without it a
        # 2-pixel and a 9-pixel footprint are indistinguishable downstream.
        with np.errstate(invalid='ignore'):
            _npx = np.where(np.isfinite(_stack['modelsub_bkg']),
                            _stack['modelsub_bkg_npix'], np.nan)
            _combined['modelsub_bkg_npix_avg'] = np.nanmean(
                _npx, axis=1).astype('float32')
        for _k, _v in _combined.items():
            newtbl[_k] = _v
        newtbl.meta['modelsub_bkg'] = (
            'mean/RMS of a small footprint on (raw data - satstar - star '
            'model), stage-invariant by construction; combined across frames '
            'as a sigma-clipped average weighted by npix/rms**2 (the RMS '
            'column is npix-weighted instead). Diagnostic; '
            'not used by the flux fit. Cf. local_bkg_<basis>, which depends on '
            'the stage.')
        del _stack
        _n_ok = int(np.isfinite(_combined['mean_modelsub_bkg']).sum())
        print(f"Model-subtracted background: {_n_ok}/{n_src} sources combined "
              f"in {time.time()-_t0:.1f}s", flush=True)

    # keepmask, saved_match_inds, saved_keep kept until function return;
    # Python will free them after the caller drops the newtbl reference.
    # (weights/pos_weights/weights_with_fallback are freed above, before the
    # residual-background stacks are allocated.)
    return newtbl


def _skycoord_colname_for(tbl):
    """Match combine_singleframe's column-name convention (crowd vs dao)."""
    return 'skycoord' if 'qf' in tbl.colnames else 'skycoord_centroid'


def _make_spatial_tiles(ras_deg, decs_deg, n_chunks):
    """Partition the sky into ~n_chunks count-balanced rectangular CORE tiles.

    Splits RA into nx quantile bands, then each band into ny quantile rows, so
    each tile holds roughly equal source COUNT (good load balance in fields with
    strong density gradients).  Returns a list of (ra_lo, ra_hi, dec_lo, dec_hi)
    half-open core boxes whose union covers all input points (outer edges padded
    so nothing falls outside).
    """
    n_chunks = max(1, int(n_chunks))
    nx = int(np.ceil(np.sqrt(n_chunks)))
    ny = int(np.ceil(n_chunks / nx))
    eps = 1e-9
    ra_edges = np.quantile(ras_deg, np.linspace(0, 1, nx + 1))
    ra_edges[0] -= eps
    ra_edges[-1] += eps
    tiles = []
    for ix in range(nx):
        rlo, rhi = ra_edges[ix], ra_edges[ix + 1]
        in_band = (ras_deg >= rlo) & (ras_deg < rhi)
        band_decs = decs_deg[in_band]
        if band_decs.size == 0:
            continue
        dec_edges = np.quantile(band_decs, np.linspace(0, 1, ny + 1))
        dec_edges[0] -= eps
        dec_edges[-1] += eps
        for iy in range(ny):
            tiles.append((rlo, rhi, dec_edges[iy], dec_edges[iy + 1]))
    return tiles


def _subset_tables_to_region(tbls, skycoord_colname, bounds, halo_deg):
    """Subset each table to the core box grown by halo_deg (RA halo scaled by
    1/cos(dec)).  Drops tables with no rows in the region.  Returns the list of
    non-empty subset tables (meta preserved)."""
    rlo, rhi, dlo, dhi = bounds
    dec_c = 0.5 * (dlo + dhi)
    halo_ra = halo_deg / max(np.cos(np.radians(dec_c)), 1e-6)
    out = []
    for tbl in tbls:
        sc = tbl[skycoord_colname]
        ra = sc.ra.deg
        dec = sc.dec.deg
        m = ((ra >= rlo - halo_ra) & (ra < rhi + halo_ra) &
             (dec >= dlo - halo_deg) & (dec < dhi + halo_deg) &
             np.isfinite(ra) & np.isfinite(dec))
        if m.any():
            sub = tbl[m]
            sub.meta = dict(tbl.meta)
            out.append(sub)
    return out


def _combine_chunk_worker(args):
    """Pickleable worker: combine one spatial tile, then keep only sources whose
    AVERAGED position falls in the tile CORE (so each star is owned by exactly
    one tile -- the halo copies in neighbouring tiles are dropped)."""
    subset_tables, bounds, kwargs = args
    if len(subset_tables) == 0:
        return None
    newtbl = combine_singleframe(subset_tables, verbose=False, **kwargs)
    if newtbl is None or len(newtbl) == 0:
        return newtbl
    rlo, rhi, dlo, dhi = bounds
    avg = newtbl['skycoord_avg']
    ra = avg.ra.deg
    dec = avg.dec.deg
    # half-open core ownership; NaN-avg rows are kept here (and dropped by the
    # caller's existing NaN-sky reject) so they are not silently lost.
    core = ((ra >= rlo) & (ra < rhi) & (dec >= dlo) & (dec < dhi)) | ~np.isfinite(ra) | ~np.isfinite(dec)
    return newtbl[core]


def combine_singleframe_chunked(tbls, n_chunks=8, halo=2.0 * u.arcsec,
                                workers=None, **kwargs):
    """Parallel, count-balanced spatial-tiling wrapper around combine_singleframe.

    The serial combine_singleframe builds (n_src x n_tbl) arrays and runs
    per-axis sigma-clip/nanaverage over them -- O(n_src) memory and serial CPU
    that dominate dense-field merges (brick/sgrc: ~78k sources/frame, days of
    wall time at ~1 core).  Here we split the sky into ~n_chunks count-balanced
    CORE tiles, grow each by a halo (>= the cross-match radius so every core
    star gathers ALL its per-frame detections), run combine_singleframe on each
    tile IN PARALLEL, and keep only sources whose averaged position lands in the
    tile core.  Core tiles are disjoint and cover the plane, so every star has
    exactly one owner -- no edge cross-match needed, no duplicates, none lost.

    Identical output schema to combine_singleframe.  n_chunks<=1 -> no chunking.
    """
    if n_chunks is None or int(n_chunks) <= 1 or len(tbls) == 0:
        return combine_singleframe(tbls, **kwargs)

    # Each tile runs in its own subprocess; use the plain-numpy reducer so we
    # don't spawn dask worker threads inside every subprocess (oversubscription).
    kwargs.setdefault('nanaverage', nanaverage_numpy)
    skycoord_colname = _skycoord_colname_for(tbls[0])
    # global detection distribution -> count-balanced tiles
    all_ra = np.concatenate([np.asarray(t[skycoord_colname].ra.deg) for t in tbls])
    all_dec = np.concatenate([np.asarray(t[skycoord_colname].dec.deg) for t in tbls])
    finite = np.isfinite(all_ra) & np.isfinite(all_dec)
    tiles = _make_spatial_tiles(all_ra[finite], all_dec[finite], n_chunks)
    halo_deg = halo.to(u.deg).value
    print(f"combine_singleframe_chunked: {len(tbls)} frames, "
          f"{int(finite.sum())} detections -> {len(tiles)} tiles "
          f"(halo={halo.to(u.arcsec):.2f}), workers={workers}", flush=True)

    jobs = []
    for bounds in tiles:
        subset = _subset_tables_to_region(tbls, skycoord_colname, bounds, halo_deg)
        if subset:
            jobs.append((subset, bounds, kwargs))

    results = []
    nworkers = max(1, int(workers or 1))
    if nworkers > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(max_workers=min(nworkers, len(jobs))) as ex:
            futs = [ex.submit(_combine_chunk_worker, j) for j in jobs]
            # Read the results in job order, as the serial branch does.  In the
            # order the workers finish, the row order of the merged table would
            # change from run to run (#1516).
            for fut in futs:
                r = fut.result()
                if r is not None and len(r) > 0:
                    results.append(r)
    else:
        for j in jobs:
            r = _combine_chunk_worker(j)
            if r is not None and len(r) > 0:
                results.append(r)

    if not results:
        raise ValueError("combine_singleframe_chunked produced no rows from any tile")
    merged = table.vstack(results, metadata_conflicts='silent')
    merged.meta = dict(tbls[0].meta)
    print(f"combine_singleframe_chunked: stitched {len(results)} tiles "
          f"-> {len(merged)} merged sources", flush=True)
    return merged


def invalid_crossfilter_match(sep, mutual_matches, max_offset):
    """Base rows whose per-filter match is NOT a detection of that row.

    The cross-filter gather in ``merge_catalogs`` is a plain
    ``basecrds.match_to_catalog_sky(crds)``: every base row takes its nearest
    source in the filter, so ONE filter source can be claimed by arbitrarily
    many base rows.  A row's match is real only when the source is within
    ``max_offset`` AND the match is mutual (that source's own nearest base row
    is this row).  Everything else is another star's measurement.
    """
    return np.asarray(sep > max_offset) | ~np.asarray(mutual_matches, dtype=bool)


def blank_unmatched_skycoord(sc, invalid):
    """Return ``sc`` with the ``invalid`` rows' ra/dec set to NaN.

    Every scalar column of a cross-filter match is masked for the rows
    ``invalid_crossfilter_match`` selects, but the ``skycoord_<filter>`` mixin
    used to escape that masking and keep the borrowed source's position.  On
    the shipped brick 2221-o001 m8 that left 65-76% of rows (per filter)
    carrying a position that was not their own, ALL of them finite -- one
    F405N source reused as the position of up to 45 different stars, median
    0.44" and as far as 3.1" away.  It put a spurious second lobe in the
    JWST-VIRAC offset cloud and inflated the apparent frame tie from 0.6 mas
    (same-star) to 17 mas (JWST-GC/data-qa#1).

    NaN rather than a mask because a SkyCoord mixin CANNOT be masked at all --
    ``sc.mask = ...`` raises ``AttributeError: property 'mask' of 'ICRS'
    object has no setter`` -- so NaN is the only available representation, not
    a workaround for a serialization limit.  It also survives the FITS
    round-trip, and every consumer already handles it:
    ``crowdsource_catalogs_long._resolve_seed_skycoords`` leaves a NaN row for
    the next candidate column and falls back to ``skycoord_ref`` (pinned by
    ``test_blanked_skycoord_falls_through_to_skycoord_ref``), and
    ``plotting/plot_tools.py`` selects on ``~flux_<filter>.mask`` first.
    """
    invalid = np.asarray(invalid, dtype=bool)
    if not invalid.any():
        return sc
    ra = np.asarray(sc.ra.deg, dtype=float).copy()
    dec = np.asarray(sc.dec.deg, dtype=float).copy()
    ra[invalid] = np.nan
    dec[invalid] = np.nan
    return SkyCoord(ra=ra * u.deg, dec=dec * u.deg,
                    frame=sc.frame.replicate_without_data())


def gather_crossfilter_columns(tbl, matches, sep, mutual_matches, max_offset, wl):
    """Gather filter ``wl``'s rows onto the master list and suffix every column with ``_wl``.

    ``matches`` indexes ``tbl`` per master row (from a one-to-many
    ``match_to_catalog_sky``), so the SAME source can appear on many rows.  Rows that
    ``invalid_crossfilter_match`` rejects are blanked consistently across ALL of the gathered
    columns -- scalars masked, the SkyCoord NaN'd, and ``mask_{wl}`` set -- so no consumer can
    read one as valid while another says it is not.  Factored out of ``merge_catalogs`` so this
    (the part that decides what ships) is testable without the merge's file I/O.
    """
    matchtb = tbl[matches]
    badsep = sep > max_offset
    invalid = invalid_crossfilter_match(sep, mutual_matches, max_offset)
    for cn in list(matchtb.colnames):
        if isinstance(matchtb[cn], SkyCoord):
            matchtb.rename_column(cn, f"{cn}_{wl}")
            matchtb[f"{cn}_{wl}"] = blank_unmatched_skycoord(matchtb[f"{cn}_{wl}"], invalid)
            # mask_{wl} must use the SAME condition as the scalar columns below.  It used to be
            # ``badsep`` alone, so a non-mutual row had a masked flux but mask_{wl}=False --
            # and forced_fill.py keys on mask_{wl}, so it skipped exactly the rows whose
            # photometry it needed to fill.  NOTE the column's meaning changes downstream:
            # forced_fill CLEARS mask_{wl} on any row it successfully fills, so on a shipped m8
            # catalog mask_{wl} reads "still un-measured AFTER the fill", not "the merge
            # rejected this match".  ``sep_{wl}`` is the durable record of the latter.
            matchtb[f'mask_{wl}'] = invalid
        else:
            matchtb[f'{cn}_{wl}'] = MaskedColumn(data=matchtb[cn], name=f'{cn}_{wl}')
            matchtb[f'{cn}_{wl}'].mask[badsep] = True
            # mask non-mutual matches
            matchtb[f'{cn}_{wl}'].mask[~mutual_matches] = True
            if hasattr(matchtb[cn], 'meta'):
                matchtb[f'{cn}_{wl}'].meta = matchtb[cn].meta
            matchtb.remove_column(cn)
    return matchtb


def _oksep_sep_cols(colnames):
    """Non-wide ``sep_*`` columns actually present in a merged table.

    The oksep quality cut used to iterate the module-global brick
    ``filternames`` list, which silently produced NO cut (all-True) for any
    target with a different filter set.  Wide (``w``-band) filters are
    excluded, matching the original brick behaviour.
    """
    return [c for c in colnames
            if c.startswith('sep_') and 'w' not in c[len('sep_'):]]


#: Separation (arcsec) below which a band counts as matched in the oksep test.
OKSEP_MAX_SEP_ARCSEC = 0.1

#: ``CMDDEF`` header values: which test the ``cmd_default`` column applies.
CMDDEF_OKSEP = 'oksep'
CMDDEF_OKSEP_INDEP = 'oksep&n_filt_independent>=2'


def _sep_arcsec(col):
    """A ``sep_<band>`` column as a float array in arcsec; masked and NaN -> NaN.

    The m7 tables store ``sep_*`` in arcsec or degrees depending on the
    writer (the m8_dedup files carry ``TUNIT = deg``), so the unit is read
    from the column and a unitless column is taken to be arcsec.
    """
    unit = getattr(col, 'unit', None) or u.arcsec
    data = np.ma.filled(np.ma.asarray(col).astype(float), np.nan)
    return (data * u.Unit(unit)).to_value(u.arcsec)


def compute_oksep(table, max_sep_arcsec=OKSEP_MAX_SEP_ARCSEC):
    """The oksep row mask: more than one non-wide band has ``sep_<band>`` below the cut.

    A table with fewer than two non-wide ``sep_*`` columns gets an all-True
    mask, as the oksep subset written by ``merge_catalogs`` always did.
    Masked or NaN separations count as not matched.
    """
    sep_cols = _oksep_sep_cols(table.colnames)
    if len(sep_cols) < 2:
        return np.ones(len(table), dtype=bool)
    with np.errstate(invalid='ignore'):
        passed = np.array([_sep_arcsec(table[c]) < max_sep_arcsec
                           for c in sep_cols])
    return passed.sum(axis=0) > 1


def compute_cmd_default(table, max_sep_arcsec=OKSEP_MAX_SEP_ARCSEC):
    """Row masks ``(oksep, cmd_default)`` for the default CMD selection (#1283).

    ``cmd_default`` is the oksep separation test AND ``n_filt_independent >= 2``
    (at least two bands measured by their own per-band detection rather than
    by the cross-band forced fit).  A table without ``n_filt_independent``
    gets the oksep mask alone; ``cmd_default_rule`` names which test applied.
    """
    oksep = compute_oksep(table, max_sep_arcsec)
    if 'n_filt_independent' not in table.colnames:
        return oksep, oksep.copy()
    nindep = np.ma.filled(np.ma.asarray(table['n_filt_independent']).astype(float),
                          np.nan)
    with np.errstate(invalid='ignore'):
        return oksep, oksep & (nindep >= 2)


def cmd_default_rule(table):
    """The ``CMDDEF`` header value matching what ``compute_cmd_default`` applies to ``table``."""
    return (CMDDEF_OKSEP_INDEP if 'n_filt_independent' in table.colnames
            else CMDDEF_OKSEP)


def _qualcuts_oksep_suffix(target):
    """Filename suffix for the oksep quality-cut table.

    "oksep" is a hand-written label from program 2221 meaning the separations
    between a source's detections in different exposures are small enough to
    call it one real star.  The old code stamped the literal ``2221`` on every
    target's file, which is why 11 fields that have nothing to do with that
    program carry ``_qualcuts_oksep2221`` catalogs on disk today.  (noqa: qualcuts-token)

    Targets that include proposal 2221 keep the literal, for filename
    stability rather than for any reader's sake: brick registers 1182+2221 and
    cloudc 2221+2526, so the generic token would rename their existing
    catalogs to ``_qualcuts_oksep1182-2221`` / ``_qualcuts_oksep2221-2526``.  (noqa: qualcuts-token)
    Consumers read whatever token a field carries -- ``stage_release.py``
    matches ``QUALCUTS_RE`` and ``make_all_cmds_m7.py`` asks this function.
    """
    props = sorted(obs_filters.get(target, {}).keys())
    if '2221' in props:
        return '_qualcuts_oksep2221'  # noqa: qualcuts-token
    token = '-'.join(props) if props else str(target)
    return f'_qualcuts_oksep{token}'


def _sanitise_meta_for_yaml(table):
    """Stringify the ``table.meta`` values that the YAML (ECSV) dumper rejects."""
    for k, v in table.meta.items():
        # Check for astropy.io.fits.card.Undefined objects explicitly: the
        # plain yaml.dump below accepts them, astropy's ECSV dumper does not
        if isinstance(v, fits.card.Undefined):
            table.meta[k] = str(v)
            print("BAD META (Undefined):", k, type(v), v)
            continue
        try:
            yaml.dump({k: v}, )
        except (yaml.YAMLError, TypeError, ValueError, AttributeError) as ex:
            table.meta[k] = str(v)
            print("BAD META:", k, type(v), v, ex)


def _write_ecsv_twin(basetable, tablename, write_ecsv=True):
    """Write ``{tablename}.ecsv`` beside the FITS table, or remove a stale one.

    ECSV writes these tables slowly: the sgrb2 m7 finalize (2026-10) wrote
    its nrca, nrcb and merged cross-band tables (312k-618k rows x 564 columns)
    in 2144, 2072 and 4004 s as ECSV against 178, 22 and 75 s as FITS (#1227).
    With ``write_ecsv=False`` the FITS table is the only output, and an ECSV
    of the same name left by an earlier run is removed so that it cannot be
    read as this run's table.
    """
    path = f"{tablename}.ecsv"
    if not write_ecsv:
        if os.path.exists(path):
            os.remove(path)
            print(f"Removed {path}: an earlier run's ECSV twin; this run "
                  f"writes {tablename}.fits only", flush=True)
        else:
            print(f"Skipped the ECSV twin {path} (FITS only)", flush=True)
        return
    t0 = time.time()
    # takes FOR-EV-ER
    try:
        basetable.write(path, overwrite=True)
    except yaml.representer.RepresenterError:
        import astropy
        print("astropy version: ", astropy.__version__)
        # https://github.com/astropy/astropy/pull/18677 ?
        print("YAML RepresenterError: trying again after removing masks")
        raise
    print(f"Done writing table {path} in {time.time()-t0:0.1f} seconds", flush=True)


def merge_catalogs(tbls, catalog_type='crowdsource', module='nrca',
                   ref_filter='f405n',
                   epsf=False, bgsub=False, desat=False, blur=False,
                   max_offset=0.10 * u.arcsec, target='brick',
                   indivexp=False,
                   qfcut=None, fracfluxcut=None,
                   min_nmatch_narrow=4,
                   iteration_label=None,
                   resbgsub=False,
                   obs_suffix='',
                   basepath='/blue/adamginsburg/adamginsburg/jwst/brick/',
                   satstar_proposal_id=None, satstar_field=None,
                   write_ecsv=True):
    print(f'Starting merge catalogs: catalog_type: {catalog_type} module: {module} target: {target}', flush=True)

    if iteration_label in (None, ''):
        iter_token = ''
    elif str(iteration_label).startswith('_'):
        iter_token = str(iteration_label)
    else:
        iter_token = f'_{iteration_label}'

    epsf_ = ("_epsf" if epsf else "") + hybrid_psf_token()
    blur_ = "_blur" if blur else ""

    matching_ref_tables = [tb for tb in tbls if tb.meta['filter'] == ref_filter]
    if len(matching_ref_tables) == 0:
        # Silently switching ref filters changes the astrometric reference
        # of the merge.  Caller should fix the configuration explicitly.
        available = sorted({tb.meta['filter'] for tb in tbls})
        raise ValueError(
            f"Requested ref_filter={ref_filter!r} not present in input "
            f"tables; available filters = {available}"
        )
    basetable = matching_ref_tables[0].copy()
    basetable.meta['astrometric_reference_wavelength'] = ref_filter

    jfilts = SvoFps.get_filter_list('JWST')
    jfilts.add_index('filterID')

    desat = "_unsatstar" if desat else ""
    bgsub = _bgsub_token(bgsub, resbgsub)

    reffiltercol = [ref_filter] * len(basetable)
    print(f"Started with {len(basetable)} in filter {ref_filter}", flush=True)

    # build up a reference coordinate catalog by adding in those with no matches each time
    basecrds = basetable['skycoord']
    for tb in tqdm(tbls, desc='Table Meta Loop'):
        if tb.meta['filter'] == ref_filter:
            continue
        crds = tb['skycoord']

        matches, sep, _ = crds.match_to_catalog_sky(basecrds, nthneighbor=1)
        reverse_matches, reverse_sep, _ = basecrds.match_to_catalog_sky(crds, nthneighbor=1)

        mutual_matches = (reverse_matches[matches] == np.arange(len(matches)))

        newcrds = crds[(sep > max_offset) | (~mutual_matches)]
        basecrds = SkyCoord([basecrds, newcrds])

        reffiltercol += [tb.meta['filter']] * len(newcrds)
        print(f"Added {len(newcrds)} new sources in filter {tb.meta['filter']}", flush=True)
    print(f"Base coordinate length = {len(basecrds)}", flush=True)

    basetable = Table()
    basetable['skycoord_ref'] = basecrds
    basetable['skycoord_ref_filtername'] = reffiltercol

    meta = {}

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for tbl in tqdm(tbls, desc='Table Loop'):
            t0 = time.time()
            wl = tbl.meta['filter']
            # phase=iteration_label: the cross-band merge of phase P reads each
            # exposure's phase-P satstar catalog, not every phase on disk.
            # frame_variants: the frame variant(s) this filter's per-frame
            # merge read (its FRMVAR card), so the satstar rows come from the
            # same frames as the daophot rows (#1194).
            _frame_variants = _recorded_frame_variants(tbl.meta, context=wl)
            flag_near_saturated(tbl, filtername=wl, target=target, basepath=basepath,
                                proposal_id=satstar_proposal_id, field=satstar_field,
                                phase=iteration_label,
                                frame_variants=_frame_variants)
            # replace_saturated adds more rows
            replace_saturated(tbl, filtername=wl, target=target, basepath=basepath,
                              proposal_id=satstar_proposal_id, field=satstar_field,
                              phase=iteration_label,
                              frame_variants=_frame_variants,
                              module=module)

            crds = tbl['skycoord']
            matches, sep, _ = basecrds.match_to_catalog_sky(crds, nthneighbor=1)
            reverse_matches, reverse_sep, _ = crds.match_to_catalog_sky(basecrds, nthneighbor=1)

            mutual_matches = (reverse_matches[matches] == np.arange(len(matches)))
            print(f"filter {wl} has {len(tbl)} rows.  {mutual_matches.sum()} of {len(tbl)} are mutual.  Matching took {time.time()-t0:0.1f} seconds", flush=True)

            basetable.add_column(name=f"sep_{wl}", col=sep)
            basetable.add_column(name=f"id_{wl}", col=matches)
            # ``sep_{wl}`` / ``id_{wl}`` above stay unmasked ON PURPOSE: they are
            # the provenance of the rejection (how far away the claimed source
            # was, and which one), and the release QA reads them to decide which
            # rows carry a real per-filter position.
            matchtb = gather_crossfilter_columns(tbl, matches, sep, mutual_matches,
                                                 max_offset, wl)

            print(f"Max flux in tbl for {wl}: {tbl['flux'].max()}; in jy={np.nanmax(np.array(tbl['flux_jy']))}; mag={np.nanmin(np.array(tbl['mag_ab']))}")
            print(f"merging tables step: max flux for {wl} is {matchtb['flux_'+wl].max()} {matchtb['flux_jy_'+wl].max()} {matchtb['mag_ab_'+wl].min()}")
            print(f"Basetable has length {len(basetable)} and ncols={len(basetable.colnames)} before stack")

            basetable = table.hstack([basetable, matchtb], join_type='exact')
            meta[f'{wl[1:-1]}pxdg'.upper()] = tbl.meta['pixelscale_deg2']
            meta[f'{wl[1:-1]}pxas'.upper()] = tbl.meta['pixelscale_arcsec']
            for key in tbl.meta:
                if isinstance(tbl.meta[key], (str, int, float)):
                    meta[f'{wl[1:-1]}{key[:4]}'.upper()] = tbl.meta[key]
                else:
                    # specifically to handle the case of astropy.io.fits.card objects that are unserializable
                    meta[f'{wl[1:-1]}{key[:4]}'.upper()] = str(tbl.meta[key])

            print(f"Basetable has length {len(basetable)} and ncols={len(basetable.colnames)} after stack")
            print(f"merging tables step: max flux for {wl} in merged table is {basetable['flux_'+wl].max()}"
                  f" {np.nanmax(np.array(basetable['flux_jy_'+wl]))} {np.nanmin(np.array(basetable['mag_ab_'+wl]))}")
            # There can be more stars in replaced_saturated_f410m than there were stars replaced because
            # there can be multiple stars in the merged coordinate list whose closest match is a saturated
            # star.  i.e., there could be two coordinates that both see the same F410M flux.

            bad = np.isnan(tbl['mag_ab']) & (tbl['flux'] > 0)
            if any(bad):
                raise ValueError("Bad magnitudes for good fluxes")

            print(f"Flagged {tbl[f'near_saturated_{wl}'].sum()} stars that are near saturated stars "
                  f"in filter {wl} out of {len(tbl)}.  "
                  f"There are then {basetable[f'near_saturated_{wl}_{wl}'].sum()} in the merged table.  "
                  f"There are also {basetable[f'replaced_saturated_{wl}'].sum()} replaced saturated.", flush=True)

        print(f"Stacked all rows into table with len={len(basetable)}", flush=True)
        if 'flux_jy_f410m' in basetable.colnames and 'flux_jy_f405n' in basetable.colnames:
            zeropoint410 = u.Quantity(jfilts.loc['JWST/NIRCam.F410M']['ZeroPoint'], u.Jy)
            zeropoint405 = u.Quantity(jfilts.loc['JWST/NIRCam.F405N']['ZeroPoint'], u.Jy)

            # Line-subtract the F410 continuum band
            # 0.16 is from BrA_separation
            # 0.196 is the 'post-destreak' version, which might (?) be better
            # 0.11 is the theoretical version from RecombFilterDifferencing
            # 0.16 still looks like the best; 0.175ish is the median, but 0.16ish is the mode
            # but we use 0.11, the theoretica one, because we don't necessarily expect a good match!
            f405to410_scale = 0.11
            basetable.add_column(basetable['flux_jy_f410m'] - basetable['flux_jy_f405n'] * f405to410_scale, name='flux_jy_410m405')

            basetable.add_column(-2.5*np.log10(basetable['flux_jy_410m405']) + ABMAG_OFFSET, name='mag_ab_410m405')
            basetable.add_column(-2.5*np.log10(basetable['flux_jy_410m405'] / zeropoint410), name='mag_vega_410m405')
            # Then subtract that remainder back from the F405 band to get the continuum-subtracted F405
            basetable.add_column(basetable['flux_jy_f405n'] - basetable['flux_jy_410m405'], name='flux_jy_405m410')
            basetable.add_column(-2.5*np.log10(basetable['flux_jy_405m410']) + ABMAG_OFFSET, name='mag_ab_405m410')
            basetable.add_column(-2.5*np.log10(basetable['flux_jy_405m410'] / zeropoint405), name='mag_vega_405m410')

        if 'flux_jy_f182m' in basetable.colnames and 'flux_jy_f187n' in basetable.colnames:
            zeropoint182 = u.Quantity(jfilts.loc['JWST/NIRCam.F182M']['ZeroPoint'], u.Jy)
            zeropoint187 = u.Quantity(jfilts.loc['JWST/NIRCam.F187N']['ZeroPoint'], u.Jy)

            # Line-subtract the F182 continuum band
            # 0.11 is the theoretical bandwidth fraction
            # PaA_separation_nrcb gives 0.175ish -> 0.183 with "latest"
            # 0.18 is closer to the histogram mode
            f187to182_scale = 0.11
            basetable.add_column(basetable['flux_jy_f182m'] - basetable['flux_jy_f187n'] * f187to182_scale, name='flux_jy_182m187')
            basetable.add_column(-2.5*np.log10(basetable['flux_jy_182m187']) + ABMAG_OFFSET, name='mag_ab_182m187')
            basetable.add_column(-2.5*np.log10(basetable['flux_jy_182m187'] / zeropoint182), name='mag_vega_182m187')
            # Then subtract that remainder back from the F187 band to get the continuum-subtracted F187
            basetable.add_column(basetable['flux_jy_f187n'] - basetable['flux_jy_182m187'], name='flux_jy_187m182')
            basetable.add_column(-2.5*np.log10(basetable['flux_jy_187m182']) + ABMAG_OFFSET, name='mag_ab_187m182')
            basetable.add_column(-2.5*np.log10(basetable['flux_jy_187m182'] / zeropoint187), name='mag_vega_187m182')

        # Mark close row pairs whose bands are complementary, so m7 users can
        # see rows that carry a mix of two stars' bands (#1124).  Additive:
        # flux and magnitude columns are not touched.
        flag_complementary_splits(basetable)

        basetable.meta = meta
        if '212PXDG' not in meta:
            print("WARNING: 212PXDG not present in metadata for this target")

        indivexp = '_indivexp' if indivexp else ''
        tablename = f"{basepath}/catalogs/{catalog_type}_{module}{indivexp}_photometry_tables_merged{desat}{bgsub}{epsf_}{blur_}{iter_token}{obs_suffix}"
        t0 = time.time()
        print(f"Writing table {tablename} with len={len(basetable)} and ncols={len(basetable.colnames)}", flush=True)
        # use caps b/c FITS will force it to caps anyway
        basetable.meta['VERSION'] = datetime.datetime.now().isoformat()
        # The PSF variant the inputs were merged under (#1197).  The name above
        # carries it too, but the m8 forced fill copies this meta into an
        # untokened ..._resbgsub_m8 name, where the card is the only record.
        basetable.meta['PSFTOKEN'] = epsf_ or 'none'
        # FITS has no masked bool: astropy writes a masked entry as True.  Fill
        # them (False; mask_<band> True) before the write (#1508); the other
        # tables below are written from this one.
        fill_masked_bool_columns(basetable)
        # Saturated flags that arrive as floats become plain bool.
        for colname in basetable.colnames:
            if 'saturated' in colname:
                col = basetable[colname]
                if hasattr(col, 'mask'):
                    fixed = np.array(col.filled(False), dtype=bool)
                else:
                    arr = np.array(col)
                    if arr.dtype.kind in 'fc':
                        fixed = np.isfinite(arr) & (arr != 0)
                    else:
                        fixed = arr.astype(bool)
                basetable.replace_column(colname, Column(fixed, name=colname))
        # NOTE: the .ecsv twin is a convenience copy of this FITS table.  The
        # cross-band run (run_manual_pipeline) skips it here and writes it with
        # cataloging.write_crossband_ecsv once the independent-detection
        # columns have been added to the FITS (#1228).
        basetable.write(f"{tablename}.fits", overwrite=True)
        print(f"Done writing table {tablename}.fits in {time.time()-t0:0.1f} seconds", flush=True)

        _sanitise_meta_for_yaml(basetable)

        _write_ecsv_twin(basetable, tablename, write_ecsv)

        # keep any rows with at least two qf cut pass
        if qfcut is not None:
            qfkeep = np.array([basetable[qfkey] > qfcut for qfkey in basetable.colnames if 'qf' in qfkey]).sum(axis=0) > 1
            print(f"Keeping {qfkeep.sum()} sources of {len(basetable)} with qf > {qfcut}")
            basetable = basetable[qfkeep]

        if fracfluxcut is not None:
            fracfluxkeep = np.array([basetable[fracfluxkey] > fracfluxcut for fracfluxkey in basetable.colnames if 'fracflux' in fracfluxkey]).sum(axis=0) > 1
            print(f"Keeping {fracfluxkeep.sum()} sources of {len(basetable)} with fracflux > {fracfluxcut}")
            basetable = basetable[fracfluxkeep]

        if min_nmatch_narrow is not None:
            available_nmatch_cols = [f'nmatch_good_{filn}' for filn in filternames_narrow if f'nmatch_good_{filn}' in basetable.colnames]
            if len(available_nmatch_cols) >= 2:
                match_brick_narrow = np.array([basetable[colname] > min_nmatch_narrow for colname in available_nmatch_cols]).sum(axis=0) > 1
                print(f"Keeping {match_brick_narrow.sum()} sources of {len(basetable)} with at least {min_nmatch_narrow} matches in two or more of the narrower bands")
                basetable = basetable[match_brick_narrow]
            else:
                print("Skipping narrow-band nmatch cut: insufficient narrow-band columns for this target")

        if qfcut is not None or fracfluxcut is not None:
            print(f"Saving merged version with qualcuts: {tablename}_qualcuts.fits with len={len(basetable)}")
            basetable.write(f"{tablename}_qualcuts.fits", overwrite=True)

        oksep = compute_oksep(basetable)
        if len(_oksep_sep_cols(basetable.colnames)) < 2:
            print("Skipping oksep cut: insufficient sep_* columns for this target")
        oksep_fn = f"{tablename}{_qualcuts_oksep_suffix(target)}.fits"
        print(f"Writing {oksep_fn}")
        basetable[oksep].write(oksep_fn, overwrite=True)


def _want_allcols(write_allcols=None):
    """Whether to write the `_allcols` superset table.

    Precedence: explicit argument > ``GC_WRITE_ALLCOLS`` env > off.  The env
    hook exists so a debugging run can turn it back on without editing a call
    site three layers down, exactly like ``GC_BASEPATH_OVERRIDE``.
    """
    if write_allcols is not None:
        return bool(write_allcols)
    return os.environ.get('GC_WRITE_ALLCOLS', '').strip().lower() in (
        '1', 'true', 'yes', 'on')


#: Set to 1 to merge one PSF variant on purpose while the other variant's
#: per-frame catalogs are newer (an A/B comparison); see StalePSFVariantError.
PSF_VARIANT_OPTOUT_ENV = 'GC_ALLOW_STALE_PSF_VARIANT'


class StalePSFVariantError(ValueError):
    """A merge would read one PSF variant of its inputs while the other is current.

    Every per-frame catalog name carries the PSF variant (``_epsf`` and/or
    ``_hybpsf``, the latter from ``PSF_EPSF_CORE_DIR``), but the per-filter
    merged catalog name does not.  A merge run with the other
    ``PSF_EPSF_CORE_DIR`` setting therefore globs the other variant's per-frame
    catalogs and writes over the same merged file, and the cross-band merge
    reads whichever per-filter variant was written last (issue #1197: 10678
    m7 merges built from pre-roll STPSF per-frame catalogs).
    """


class AllFramesEmptyError(ValueError):
    """Every per-frame catalog of a filter has 0 sources.

    Raised by ``merge_individual_frames`` unless the caller passes
    ``allow_all_empty=True``.  A faint field can legitimately have nothing to
    detect in a band (gc3571 o003 F770W/F1280W/F1500W, o004 F770W: daofind finds
    no source in any of the 8 frames), but the same picture is what a failed
    detection run leaves behind, so the merge does not decide that itself --
    ``alignment_config.FieldAlignment.empty_filters`` lists the pairs where it
    is expected.
    """


def _psf_variant_optout(environ=None):
    env = os.environ if environ is None else environ
    return env.get(PSF_VARIANT_OPTOUT_ENV, '').strip().lower() in (
        '1', 'true', 'yes', 'on')


def _psf_variant_label(epsf_):
    return f"'{epsf_}'" if epsf_ else 'no PSF token (STPSF)'


def _other_psf_variant_path(path, head, epsf_, tail):
    """``path`` with its ``_hybpsf`` token toggled, or None if the slot is not found.

    ``head`` is the token run between ``_exp{NNNNN}`` and the PSF slot
    (``{desat}{bgsub}``) and ``tail`` the run after it
    (``{fitpsf}{blur_}{group_}{iter_token}``), as the per-frame writer spells
    them; a ``_chunk{i}of{n}`` token may follow ``tail``.
    """
    if epsf_.endswith(HYBRID_TOKEN):
        alt = epsf_[:-len(HYBRID_TOKEN)]
    else:
        alt = epsf_ + HYBRID_TOKEN
    pat = re.compile(r'(_exp\d{5}' + re.escape(head) + r')' + re.escape(epsf_)
                     + r'(' + re.escape(tail) + r'(?:_chunk\d+of\d+)?_)')
    dirname, base = os.path.split(path)
    new, n = pat.subn(lambda m: m.group(1) + alt + m.group(2), base, count=1)
    return os.path.join(dirname, new) if n else None


def _check_perframe_psf_variant(fns, head, epsf_, tail):
    """Raise StalePSFVariantError if any input has a NEWER other-variant sibling.

    A newer sibling means the latest per-frame run used the other
    ``PSF_EPSF_CORE_DIR`` setting, so this merge would replace that run's
    merged catalog with an older one under the same name.
    """
    if _psf_variant_optout():
        print(f"{PSF_VARIANT_OPTOUT_ENV} set: skipping the per-frame PSF-variant "
              f"check", flush=True)
        return
    stale = []
    for fn in fns:
        sib = _other_psf_variant_path(fn, head, epsf_, tail)
        if (sib is not None and os.path.exists(sib)
                and os.path.getmtime(sib) > os.path.getmtime(fn)):
            stale.append((fn, sib))
    if stale:
        fn, sib = stale[0]
        raise StalePSFVariantError(
            f"{len(stale)} of {len(fns)} per-frame catalogs this merge reads "
            f"({_psf_variant_label(epsf_)}) have a newer sibling of the other "
            f"PSF variant, e.g.\n    reads  {fn}\n    newer  {sib}\n"
            f"The merged catalog name carries no PSF token, so this merge would "
            f"overwrite the newer variant's merged catalog with the older one "
            f"(issue #1197).  Set PSF_EPSF_CORE_DIR as the latest per-frame run "
            f"did, or set {PSF_VARIANT_OPTOUT_ENV}=1 to merge the older variant "
            f"on purpose.")


def _recorded_psf_token(meta):
    """The ``_hybpsf`` part of the PSF variant a per-filter merged catalog records.

    Reads the PSFTOKEN card when present; otherwise infers it from the FN*
    cards (the per-frame input basenames).  Returns a set of tokens ('' or
    '_hybpsf'; more than one means mixed inputs), or None when the catalog
    records neither.
    """
    up = {str(k).upper(): v for k, v in meta.items()}
    if 'PSFTOKEN' in up:
        tok = str(up['PSFTOKEN']).strip()
        return {HYBRID_TOKEN if tok.endswith(HYBRID_TOKEN) else ''}
    fns = [os.path.basename(str(v)) for k, v in up.items()
           if re.fullmatch(r'FN\d+', k)]
    if not fns:
        return None
    return {HYBRID_TOKEN if HYBRID_TOKEN in fn else '' for fn in fns}


#: ``FRMVAR`` value of a merged catalog whose frames carry no readable variant.
FRAME_VARIANT_NONE = 'none'


def _frame_variants_of_tables(tables):
    """Frame variant tokens of per-frame tables, from their ``FILENAME`` cards."""
    found = set()
    for tb in tables:
        fn = tb.meta.get('FILENAME')
        if fn:
            found.add(satstar_frame_variant(str(fn)))
    return found - {''}


def _recorded_frame_variants(meta, context=''):
    """The frame variant set a per-filter merged catalog records, or ``None``.

    Reads the ``FRMVAR`` card (comma-joined tokens, ``'none'`` when the frames
    carried no readable variant).  A catalog written before the card existed
    has none; the satstar readers then keep their file-time tie-break and this
    says so.  Do not infer the variant from the ``fn<N>`` cards: they hold
    per-frame catalogue basenames, which do not carry it.
    """
    up = {str(k).upper(): v for k, v in meta.items()}
    if 'FRMVAR' not in up:
        print(f"WARNING: merged catalog {context or ''} has no FRMVAR card "
              f"(written before the frame variant was recorded); its satstar "
              f"rows are chosen without a frame variant, so a same-phase tie "
              f"between frame variants goes by file time (#1194)", flush=True)
        return None
    tokens = [t.strip() for t in str(up['FRMVAR']).split(',')]
    tokens = [t for t in tokens if t and t != FRAME_VARIANT_NONE]
    return normalise_frame_variants(tokens)


def merge_individual_frames(module='merged', suffix="", desat=False, filtername='f410m',
                                        progid='2221',
                                        bgsub=False, epsf=False, fitpsf=False, blur=False, target='brick',
                                        exposure_numbers=np.arange(1, 25),
                                        max_visitid=10,
                                        method='crowdsource',
                                        offsets_table=None,
                                        iteration_label=None,
                                        resbgsub=False,
                                        do_replace_saturated=True,
                                        group=False,
                                        fwhm_basepath=None,
                                        n_spatial_chunks=1,
                                        merge_workers=1,
                                        field=None,
                                        write_allcols=None,
                                        m2_registration=None,
                                        allow_all_empty=False,
                                        basepath='/blue/adamginsburg/adamginsburg/jwst/brick/'):
    """Merge one filter's per-frame catalogs into the indivexp-merged catalog.

    ``allow_all_empty``: what to do when EVERY per-frame catalog has 0 sources.
    False (default) raises ``AllFramesEmptyError``: an empty filter is more
    often a failed detection run than a faint field.  True writes a zero-row
    product (``EMPTYALL`` set in its header) -- for the (observation, filter)
    pairs listed in ``alignment_config.FieldAlignment.empty_filters``.  Frames
    that are empty while others are not need neither: they merge as before.

    ``m2_registration``: an ``m2_registration.M2Registration`` (or None).  When
    given, each per-frame catalog is shifted by the offset the m2 checkpoint
    measured for it against its visit consensus before the catalogs are
    averaged (see ``m2_registration``).  It describes the frames as baked, so
    it cannot be combined with ``offsets_table``, which re-shifts them first.
    """
    if m2_registration is not None and offsets_table is not None:
        raise ValueError(
            "merge_individual_frames: m2_registration and offsets_table were "
            "both given.  The m2 offsets were measured on the frames' BAKED "
            "positions; an offsets table re-shifts each frame first, so the "
            "registration would be applied to positions it did not measure.")

    desat = "_unsatstar" if desat else ""
    bgsub = _bgsub_token(bgsub, resbgsub)
    fitpsf = '_fitpsf' if fitpsf else ''
    # the per-frame writer (save_photutils_results, _predict_output_tokens)
    # stamps ``{epsf_}`` between {bgsub} and {blur_}; without it an --epsf or
    # PSF_EPSF_CORE_DIR (``_hybpsf``) run globs nothing and m12 dies with
    # "No tables found".  The merged OUTPUT name stays epsf-less: its readers
    # (cataloging.merged_catalog_path et al.) spell it without the token.
    epsf_ = ("_epsf" if epsf else "") + hybrid_psf_token()
    blur_ = "_blur" if blur else ""
    # the per-frame writer inserts a ``_group`` token (between {blur_} and the
    # iteration token) when sources were fit with a SourceGrouper
    group_ = "_group" if group else ""
    # iter_token is inserted *between* the {blur_} block and the
    # {method_suffix} so the per-frame filename
    # ``..._{blur_}{iter_token}_{method_suffix}{suffix}.fits``
    # matches what crowdsource_catalogs_long.py writes for iter2/iter3.
    if iteration_label in (None, ''):
        iter_token = ''
    elif str(iteration_label).startswith('_'):
        iter_token = str(iteration_label)
    else:
        iter_token = f'_{iteration_label}'
    if module == 'merged':
        modules = ['nrca', 'nrcb',]
        modules += [f'nrc{ab}{n}' for ab in 'ab' for n in range(1, 5)]
        modules += ['nrcalong', 'nrcblong']  # sgrb2 LW modules
        # iter3 LW per-frame outputs are written with module='merged'
        # in the filename (the script passes --modules=merged); include
        # the literal 'merged' token so the merge glob picks them up.
        modules += ['merged']
    elif module in ('nrca', 'nrcb'):
        # Exposure-level catalogs are saved with detector-qualified module
        # names.  SW exposures use nrc{a,b}1..4; LW exposures use nrc{a,b}long.
        # A single filter is only ever one or the other, so include BOTH
        # families here -- the globs for the absent family simply match nothing.
        # (Omitting the 'long' detector silently dropped EVERY long-wave filter
        # at merge time: module='nrcb' expanded only to nrcb1..4 and the literal
        # 'nrcb', so f335m/f470n/f480m '*_nrcblong_*' files were never found ->
        # "No tables found" crash.  Regression from the SW per-detector fix.)
        modules = list(module_detector_tokens(module))
    else:
        modules = (module, )

    if method == 'crowdsource':
        flux_error_colname = 'dflux'
        column_names = ('flux', flux_error_colname, 'skycoord', 'qf', 'rchi2', 'fracflux', 'fwhm', 'fluxiso', 'spread_model')
        method_suffix = 'crowdsource'
        # flux_colname = 'flux_fit'
    elif method in ('dao', 'daophot', 'basic', 'daobasic', 'iterative', 'daoiterative'):
        flux_error_colname = 'flux_err'
        column_names = ('flux_fit', flux_error_colname, 'skycoord', 'qfit', 'qfit_group', 'cfit', 'flux_init', 'flags', 'local_bkg', 'iter_detected', 'group_size') + RESBKG_COLUMNS
        # flux_colname = 'flux'
        method_suffix = 'daophot'
    else:
        raise ValueError(f"Method must be dao or crowdsource but was {method}")

    # Glob both the un-chunked per-frame catalogs and the chunked variants
    # produced by --n-seed-chunks > 1 in crowdsource_catalogs_long.py.  The
    # chunked filename inserts a ``_chunkXXofYY`` token between the iter
    # token and ``_{method_suffix}``; chunks for the same frame share the
    # rest of the path.
    # Per-observation token (prop 2211/gc2211 per-frame catalog tables carry
    # _o{field}; see obs_token() / save_photutils_results / _predict_tblfilename).
    # The GLOB token and the OUTPUT token differ for the all-obs merge:
    #   - field set (per-obs merge): glob only that obs (_o{field}), write per-obs.
    #     Proposal 10678 (gc-treasury, 139 tiles under one tree) ALWAYS takes
    #     this branch -- the manual pipeline passes its field through, and a
    #     field-less 10678 call is refused below: an un-tokened glob finds
    #     nothing (the per-frame writer stamps _o{field}) and an _o* glob pools
    #     other tiles' frames, both silent corruption modes (issue #416).
    #   - field unset on gc2211 (the manual pipeline's internal all-obs merge,
    #     cataloging.py:run_manual_pipeline): glob EVERY obs (_o*) so the merged
    #     catalog pools all obs-tagged tables (NOT the legacy un-tokened orphans),
    #     and write the un-tokened all-obs name that the per-obs _vtok vetting +
    #     combine step expects.
    #   - other targets: no token (single-obs basepath).
    # ngc6334 collision case: proposals 7213 + 6778 share this target and the
    # filters F200W/F470N; their per-frame catalog tables carry a ``_j{proposal}``
    # token (see obs_token() in crowdsource_catalogs_long) so the two proposals no
    # longer overwrite each other.  The two proposals image DIFFERENT, non-
    # overlapping fields, so we do NOT pool them into one catalog -- the combine's
    # cross-frame stitch drops the smaller field.  Instead each proposal's run
    # writes its OWN proposal-scoped merged catalog (glob + out token _j{progid},
    # where ``progid`` is the RUNNING proposal), spanning only its own field.
    # ``glob_obs_`` fully determines which frames are pooled, so we glob it ONCE
    # per (module, visit, exposure) -- the old per-progid loop globbed the SAME
    # pattern once per obs_filters entry and deduped, which was purely redundant.
    if str(progid) in PER_OBS_MERGED_PROPOSALS and field in (None, ''):
        raise ValueError(
            f"proposal {progid} shares one basepath across many observations "
            f"whose merged catalogs are per-obs (naming.merged_catalog_obs_token); "
            f"pass field=<obs>.  An unscoped merge would glob nothing (the "
            f"per-frame writer stamps _o{{field}}) or pool other tiles' frames.")
    # The two tokens come from the two functions that DEFINE them, so neither
    # can be spelled differently here than where it is written (issue #316,
    # item 1).  The hand-rolled `f'_o{field}'` this replaces disagreed with the
    # per-frame writer in two live cases, and a glob that disagrees does not
    # raise -- it matches nothing, `merge_individual_frames` reports "No tables
    # found", and the CLI logs "no per-frame catalogs for this filter":
    #   * a SINGLE-OBSERVATION proposal called with a field (w51/6151,
    #     sgrc/4147, cloudef/2092 ...).  The writer stamps NO token; this
    #     globbed `_o001`.
    #   * an UNPADDED field on a per-obs proposal.  The writer normalises
    #     through observation_field_token, so `--field 23` writes `_o023`
    #     while this globbed `_o23`.
    # (There was a `target == 'gc2211'` branch here that globbed `_o*` and wrote
    # an UNTOKENED merged catalog -- i.e. pooled all five pointings into one.
    # 2211 is a PER_OBS_MERGED_PROPOSAL now, so a field-less 2211 merge raises
    # above and a field-scoped one is tokened per observation: the pooling
    # branch became unreachable.  It also keyed off the literal target name,
    # which the per-observation split (#469) changed to `gc2211_o023`.., so it
    # had already stopped matching -- silently, into an un-tokened glob that
    # finds none of the `_o023`-stamped per-frame tables.)
    glob_obs_ = perframe_obs_token(progid, field)
    out_obs_ = merged_catalog_module_token(progid, field)
    # m3..m7 per-frame catalogs carry the merge label of the pass that fit
    # them (``_daophot_basic_lbl{module}``; naming.perframe_label_token): the
    # module pass and the merged pass fit one frame on different label-scoped
    # inputs.  This merge is ``module``'s, so it reads ``module``'s files, and
    # a frame with none falls back to the legacy untokened name (a tree fitted
    # before the token).  Never both for one frame, never another label's.
    label_ = (perframe_label_token(iteration_label, module)
              if method_suffix == 'daophot' else '')
    raw_fns = []
    for module_ in modules:
        for visitid in range(1, max_visitid + 1):
            for exposure in exposure_numbers:
                base_pat = (
                    f"{basepath}/{filtername.upper()}/"
                    f"{filtername.lower()}_{module_}{glob_obs_}_visit{visitid:03d}_vgroup*_exp{exposure:05d}"
                    f"{desat}{bgsub}{epsf_}{fitpsf}{blur_}{group_}{iter_token}"
                )
                for tail in (('', label_) if label_ else ('',)):
                    raw_fns.extend(glob.glob(
                        f"{base_pat}_{method_suffix}{suffix}{tail}.fits"))
                    raw_fns.extend(glob.glob(
                        f"{base_pat}_chunk*of*_{method_suffix}{suffix}{tail}.fits"))
    raw_fns = sorted(set(raw_fns))
    if label_:
        raw_fns, _variant_counts = choose_perframe_variants(
            raw_fns, prefer=(str(module),), other_labels=False)
        print(perframe_variant_summary(
            _variant_counts,
            f"merge_individual_frames {filtername.upper()}/{module} "
            f"{iteration_label}", str(module)), flush=True)

    # Group chunks of the same frame by their chunk-stripped path, then
    # vstack them so combine_singleframe sees one table per physical frame.
    _chunk_re = re.compile(r'_chunk\d+of\d+')
    frame_groups = {}
    for fn in raw_fns:
        key = _chunk_re.sub('', fn)
        frame_groups.setdefault(key, []).append(fn)

    tblfns = sorted(frame_groups.keys())
    n_chunked = sum(1 for fns in frame_groups.values() if len(fns) > 1)
    print(f"Found {len(raw_fns)} files across {len(tblfns)} frames "
          f"({n_chunked} chunked) for "
          f"{filtername.lower()}_*_visit*_exp*{desat}{bgsub}{epsf_}{fitpsf}{blur_}:")
    for key in tblfns:
        chunks = frame_groups[key]
        if len(chunks) == 1:
            print(chunks[0])
        else:
            print(f"{key}  <- vstack of {len(chunks)} chunks")

    if len(tblfns) == 0:
        raise ValueError(f"No tables found matching {basepath}/{filtername.upper()}/{filtername.lower()}_{module}....{desat}{bgsub}{epsf_}{fitpsf}{blur_}_{method}{suffix}.fits")

    # The output name below has no {epsf_}, so refuse to merge the older PSF
    # variant over the newer one (#1197).
    _check_perframe_psf_variant(raw_fns, f"{desat}{bgsub}", epsf_,
                                f"{fitpsf}{blur_}{group_}{iter_token}")

    tables = []
    for key in tblfns:
        chunks = frame_groups[key]
        if len(chunks) == 1:
            tb = Table.read(chunks[0])
        else:
            sub_tables = [Table.read(fn) for fn in sorted(chunks)]
            tb = table.vstack(sub_tables, metadata_conflicts='silent')
            # Preserve the first chunk's FILENAME (absolute path to the
            # CRF input) so combine_singleframe can fits.open it to read
            # the SCI header (RAOFFSET/DEOFFSET).
            if 'FILENAME' in sub_tables[0].meta:
                tb.meta['FILENAME'] = sub_tables[0].meta['FILENAME']
        tables.append(tb)
    for tb, fn in zip(tables, tblfns):
        if 'exposure' not in tb.meta:
            tb.meta['exposure'] = fn.split("_exp")[-1][:5]
        if 'FILENAME' not in tb.meta:
            print('tb.meta:', tb.meta)
            raise ValueError(f"Table file {fn} is not correctly formatted; it is missing FILENAME metadata")

    # Every frame empty: nothing to average.  Refuse unless the caller says an
    # empty filter is expected here (see AllFramesEmptyError); the zero-row
    # product is then built by the unchanged code below.
    all_empty = all(len(tb) == 0 for tb in tables)
    if all_empty:
        _what = (f"all {len(tables)} per-frame catalogs of "
                 f"{filtername.upper()}/{module}{out_obs_} "
                 f"({iteration_label or 'no phase'}) have 0 sources")
        if not allow_all_empty:
            raise AllFramesEmptyError(
                f"merge_individual_frames: {_what}.  Not merging: an empty "
                f"filter is more often a failed detection run than a faint "
                f"field.  If this (observation, filter) is expected to be "
                f"empty, add it to FieldAlignment.empty_filters in "
                f"reduction/alignment_config.py; otherwise look at the "
                f"per-frame detection logs.")
        print(f"merge_individual_frames: {_what}; allow_all_empty=True, so "
              f"writing a zero-row product", flush=True)

    # Register each per-frame catalog onto its m2 visit consensus before the
    # positions are averaged (m2_registration; the frames are not touched).
    m2_registration_summary = None
    if m2_registration is not None:
        from jwst_gc_pipeline.photometry.m2_registration import (
            apply_m2_registration)
        m2_registration_summary = apply_m2_registration(
            tables, m2_registration,
            context=f"{filtername.upper()}/{module} {iteration_label or ''}".strip())

    # Put every frame's flux on one pixel area before the frames are averaged:
    # a frame's flux is a sum of MJy/sr over ITS detector's pixels, and the
    # eight SW detectors differ by up to 4 % in PIXAR_SR (#1238).  Done here and
    # not in combine_singleframe, which the chunked combine re-enters per tile.
    # The stamped PIXAREF travels to the product through ``meta``.
    apply_frame_pixel_area(tables, filtername)

    # Note (2026-04-23): an earlier "dedup bug" diagnosis (realign=True +
    # min_offset=0.25") was based on analysing the FIRST 200k rows of the
    # F200W brick catalog which are exposure-adjacent and therefore
    # artificially correlated.  A random 500k-row sample found only
    # ~0.1% definite duplicates (ratio>0.95 AND nmatch_sum>24 pigeonhole);
    # median flux ratio of near-neighbour pairs was 0.38, indicating
    # most "near-neighbours" are genuinely distinct close-pair sources in
    # a dense field.  min_offset=0.25" would actively mis-merge ~36% of
    # real neighbours (separations 0.10-0.15").  Keeping the historical
    # defaults.
    # Spatial chunking parallelizes + bounds the memory of the otherwise serial
    # O(n_src) combine (the dense-field bottleneck).  n_spatial_chunks<=1 keeps
    # the exact serial path.  Auto-scale chunk count to the source volume when
    # the caller asks for chunking with workers but leaves n_spatial_chunks=1.
    _nchunks = int(n_spatial_chunks)
    if _nchunks <= 1 and int(merge_workers) > 1:
        _total_det = sum(len(t) for t in tables)
        if _total_det > 1_000_000:
            # ~one tile per 250k detections, capped at the worker count
            _nchunks = min(int(merge_workers),
                           max(2, int(np.ceil(_total_det / 250_000))))
    if _nchunks > 1:
        print(f"merge_individual_frames: spatial-chunked combine "
              f"({_nchunks} tiles, {merge_workers} workers)", flush=True)
        merged_exposure_table = combine_singleframe_chunked(
            tables, n_chunks=_nchunks, workers=int(merge_workers),
            offsets_table=offsets_table, filtername=filtername)
    else:
        merged_exposure_table = combine_singleframe(
            tables, offsets_table=offsets_table, filtername=filtername)

    # The _allcols superset is a debugging artifact, not a product: the minimal
    # table below is derived from THIS in-memory table by column selection, so
    # skipping the write costs the minimal table nothing.  Nothing downstream
    # reads it -- the note ~1000 lines up says the per-exposure 2-D arrays were
    # dropped because "downstream code doesn't consume them", and
    # diagnostics/inventory.py lists `_allcols` in _DERIVATIVE_RE, the products
    # that are never the canonical one.  It is 922 GB across the archive (798 of
    # them brick's), so it is opt-in rather than opt-out.
    if _want_allcols(write_allcols):
        outfn = f"{basepath}/catalogs/{filtername.lower()}_{module}{out_obs_}_indivexp_merged{desat}{bgsub}{fitpsf}{blur_}{iter_token}_{method}{suffix}_allcols.fits"
        print(f"Writing {outfn} with length {len(merged_exposure_table)}")
        merged_exposure_table.write(outfn, overwrite=True)
    else:
        print("Skipping the _allcols superset table (--write-allcols to keep "
              "it); the minimal table below carries every column downstream "
              "reads.", flush=True)

    # make a table that is nearly equivalent to standard tables (with no 'x' or 'y' coordinate)
    minimal_version = {colname: merged_exposure_table[f'{colname}_avg']
                       for colname in column_names if f'{colname}_avg' in merged_exposure_table.colnames}
    # The four mean_* / _nframes names have no '<col>_avg' form, so the
    # comprehension above cannot see them at all; carry them explicitly.
    # (modelsub_bkg_rms_avg and modelsub_bkg_npix_avg DO have that form and are
    # already picked up above -- but note the comprehension strips '_avg', so in
    # the released minimal table they land as 'modelsub_bkg_rms' and
    # 'modelsub_bkg_npix', which collide by name with the PER-FRAME columns of
    # the same spelling.  Same convention as flux_fit_avg -> flux_fit; the
    # *_allcols.fits table keeps the unambiguous names.)
    for key in ('dra_avg', 'ddec_avg', 'std_ra', 'std_dec', 'nmatch', 'nmatch_good',
                'clip_fallback', 'mean_modelsub_bkg', 'mean_modelsub_bkg_std',
                'mean_modelsub_bkg_err', 'modelsub_bkg_rms_avg',
                'modelsub_bkg_nframes', 'modelsub_bkg_npix_avg',
                'forced_refit_frac', 'forced_refit_nframes',
                f'{flux_error_colname}_prop'):
        if key in merged_exposure_table.colnames:
            minimal_version[key.split("_avg")[0]] = merged_exposure_table[key]

    minimal_table = Table(minimal_version)
    minimal_table.meta = merged_exposure_table.meta.copy()
    if all_empty:
        # Tells "no frame had a source" apart from a table emptied later
        # (NaN-position rejection); cataloging keys the m2 skip on it.
        minimal_table.meta['EMPTYALL'] = True
    if m2_registration_summary is not None:
        # How many per-frame catalogs were registered onto the m2 consensus,
        # and from which record; absent means the step did not run.
        _c = m2_registration_summary['counts']
        minimal_table.meta['M2REGREC'] = os.path.basename(
            m2_registration_summary['record'])
        minimal_table.meta['M2REGN'] = int(_c.get('applied', 0))
        minimal_table.meta['M2REGNOT'] = int(sum(_c.values())
                                             - _c.get('applied', 0))
    for ii, fn in enumerate(tblfns):
        minimal_table.meta[f'fn{ii}'] = os.path.basename(fn)
    # The PSF variant of the inputs, which the output name does not carry
    # (#1197); merge_daophot checks it against the cross-band run's.
    minimal_table.meta['PSFTOKEN'] = epsf_ or 'none'
    # The frame variant(s) these per-frame catalogs were measured on, so the
    # satstar rows added here and in the cross-band merge come from the same
    # frames (#1194).
    _frame_variants = _frame_variants_of_tables(tables)
    minimal_table.meta['FRMVAR'] = (','.join(sorted(_frame_variants))
                                    or FRAME_VARIANT_NONE)
    # Variants of different observations (align_o002_crf, align_o005_crf) are
    # one kind of frame; warn only when the kinds differ.
    if len(frame_variant_families(_frame_variants)) > 1:
        print(f"WARNING: {filtername.upper()}/{module}: the per-frame catalogs "
              f"span {len(_frame_variants)} frame variants "
              f"({', '.join(sorted(_frame_variants))}); an exposure with "
              f"satstar catalogs of several of them ties by file time (#1194)",
              flush=True)

    # Ensure saturated stars are represented in indivexp merged products too.
    # Skippable (do_replace_saturated=False) for cutout runs whose basepath
    # lacks full satstar catalogs.  (replace_saturated no longer needs
    # reduction/fwhm_table.ecsv -- that read was dead compute and was removed
    # -- so fwhm_basepath no longer constrains where this can run.)
    if do_replace_saturated:
        replace_saturated(minimal_table, filtername=filtername, target=target,
                          fwhm_basepath=fwhm_basepath, basepath=basepath,
                          proposal_id=progid, field=field,
                          phase=iteration_label,
                          frame_variants=_frame_variants,
                          module=module)
        if m2_registration_summary is not None:
            # Saturated-star rows come from the satstar catalogs, which are not
            # per-frame catalogs and have no m2 entry: their positions are not
            # registered.  Say so in the log and in the product.
            print("m2 registration: saturated-star positions inserted by "
                  "replace_saturated are NOT registered (no per-frame m2 entry)",
                  flush=True)
            minimal_table.meta['M2REGSAT'] = 'unregistered'

    reject = np.isnan(minimal_table['skycoord'].ra) | np.isnan(minimal_table['skycoord'].dec)
    if np.any(reject):
        print(f"Rejected {reject.sum()} sources that had nan coordinates.")
        minimal_table = minimal_table[~reject]

    outfn = f"{basepath}/catalogs/{filtername.lower()}_{module}{out_obs_}_indivexp_merged{desat}{bgsub}{fitpsf}{blur_}{iter_token}_{method}{suffix}.fits"
    print(f"Final table length is {len(minimal_table)}.  Writing {outfn}")
    minimal_table.write(outfn, overwrite=True)

    for colname in minimal_table.colnames:
        assert minimal_table[colname].ndim == 1

    return minimal_table


def merge_crowdsource(module='nrca', suffix="", desat=False, bgsub=False,
                      epsf=False, fitpsf=False, blur=False, target='brick',
                      min_qf=0.75,
                      indivexp=False,
                      iteration_label=None,
                      resbgsub=False,
                      field=None,
                      basepath='/blue/adamginsburg/adamginsburg/jwst/brick/'):
    if epsf:
        raise NotImplementedError
    print()
    print(f'Starting merge crowdsource module: {module} suffix: {suffix} target: {target} iter: {iteration_label}', flush=True)
    # `_obs_filters_for` is keyed by PROPOSAL (the observation number comes from
    # `_obsid_for_glob`); the loop variable used to be spelled `obsid`, which
    # read as if the prefix were built out of an observation number.
    imgfns = []
    _imgs_by_filter = {}
    for proposal in _obs_filters_for(target):
        for filn in _obs_filters_for(target)[proposal]:
            _obsid = _obsid_for_glob(target, proposal, filn, field=field)
            if _obsid is None:
                continue
            # sorted: glob order is the filesystem's, and the first match is
            # what the guard message names
            _matches = sorted(x for x in glob.glob(
                f"{basepath}/{filn.upper()}/pipeline/{jw_prefix(proposal)}-o{_obsid}"
                f"_t001_{_inst_token(filn)}*{filn.lower()}*{module}_i2d.fits")
                if f'{module}_' in x or f'{module}1_' in x)
            _check_single_observation(_matches, target, proposal, filn)
            imgfns.extend(_matches)
            _imgs_by_filter.setdefault(filn, []).extend(_matches)

    desat = "_unsatstar" if desat else ""
    bgsub_flag = bool(bgsub)
    bgsub = _bgsub_token(bgsub, resbgsub)
    fitpsf = '_fitpsf' if fitpsf else ''
    blur_ = "_blur" if blur else ""
    if iteration_label in (None, ''):
        iter_token = ''
    elif str(iteration_label).startswith('_'):
        iter_token = str(iteration_label)
    else:
        iter_token = f'_{iteration_label}'

    jfilts = SvoFps.get_filter_list('JWST')
    jfilts.add_index('filterID')

    filternames = [filn for obsid in _obs_filters_for(target) for filn in _obs_filters_for(target)[obsid]]
    print(f"Merging filters {filternames}", flush=True)
    if indivexp:
        catfns = [x
                  for filn in filternames
                  for x in glob.glob(f"{basepath}/catalogs/{filn.lower()}*{module}*indivexp_merged{desat}{bgsub}{fitpsf}{blur_}{iter_token}_crowdsource{suffix}.fits")
                  ]
        if len(catfns) == 0:
            filn = 'f405n'
            raise ValueError(f"{basepath}/catalogs/{filn.lower()}*{module}*indivexp_merged{desat}{bgsub}{fitpsf}{blur_}{iter_token}_crowdsource{suffix}.fits had no matches")
        if len(catfns) != len(imgfns):
            print("WARNING: Different length of imgfns & catfns!")
            print("imgfns:", imgfns)
            print("catfns:", catfns)
            print(dict(zip(imgfns, catfns)))
            raise ValueError(f"{basepath}/catalogs/FILTER*{module}*obs*indivexp_merged{desat}{bgsub}{fitpsf}{blur_}{iter_token}_crowdsource{suffix}.fits had different n(imgs) than n(cats)")
    else:
        catfns = [x
                  for filn in filternames
                  for x in glob.glob(f"{basepath}/{filn.upper()}/{filn.lower()}*{module}{desat}{bgsub}{fitpsf}{blur_}_crowdsource{suffix}.fits")
                  ]
        # The catalogues are paired with the i2d list by position below, and
        # zip() stops at the shorter list.  A filter whose catalogue exists but
        # whose (observation-scoped) i2d glob came back empty would hand the
        # next filter's WCS to this one's table, so name it instead.
        _no_i2d = [filn for filn in dict.fromkeys(filternames)
                   if not _imgs_by_filter.get(filn)
                   and glob.glob(f"{basepath}/{filn.upper()}/{filn.lower()}*{module}{desat}{bgsub}{fitpsf}{blur_}_crowdsource{suffix}.fits")]
        if _no_i2d:
            raise ValueError(
                f"No {module} i2d matched for filter(s) {_no_i2d} (target={target}, "
                f"field={field!r}) although their crowdsource catalogues exist; "
                f"without a mosaic per catalogue the WCS would be paired with "
                f"the wrong filter's table.  Looked in "
                f"{basepath}/<FILTER>/pipeline/ for the observation's "
                f"*{module}_i2d.fits.")
        # Historical per-target catalog counts (brick=10, cloudc=6) predate
        # later filter additions; warn loudly rather than hard-fail on this
        # legacy (non-indivexp) path.
        _expected_ncat = {'brick': 10, 'cloudc': 6}.get(target)
        if _expected_ncat is not None and len(catfns) != _expected_ncat:
            print(f"WARNING: expected {_expected_ncat} catalogs for "
                  f"target={target} but found {len(catfns)}.  catfns: {catfns}",
                  flush=True)

    for catfn in catfns:
        print(catfn, getmtime(catfn))

    # added a fq cut at read time to reduce memory usage during merge
    def read_cat(catfn, min_qf=min_qf):
        tbl = Table.read(catfn)
        if min_qf is not None:
            tbl = tbl[tbl['qf'] > min_qf]
        return tbl
    tbls = [read_cat(catfn) for catfn in tqdm(catfns, desc='Reading Tables')]

    for catfn, tbl in zip(catfns, tbls):
        tbl.meta['filename'] = catfn
        tbl.meta['filter'] = os.path.basename(catfn).split("_")[0]

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        # GWCS, not the SCI header's SIP fit: these WCSes turn every per-frame
        # (x, y) into the catalog's RA/Dec.  See jwst_gc_pipeline.frame_wcs.
        wcses = [frame_wcs(fn) for fn in imgfns]

    for tbl, ww in zip(tbls, wcses):
        if 'skycoord' not in tbl.colnames:
            crds = ww.pixel_to_world(tbl['x'], tbl['y'])
            tbl.add_column(crds, name='skycoord')
        else:
            crds = tbl['skycoord']
        if PIXAREF_KEY in tbl.meta:
            # per-frame fluxes were rescaled to this area by the per-filter
            # merge (#1238); the i2d pixel area would undo that
            tbl.meta['pixelscale_deg2'] = u.Quantity(float(tbl.meta[PIXAREF_KEY]), u.deg**2)
        else:
            tbl.meta['pixelscale_deg2'] = ww.proj_plane_pixel_area()
        tbl.meta['pixelscale_arcsec'] = (tbl.meta['pixelscale_deg2']**0.5).to(u.arcsec)
        print(f'Calculating Flux [Jy].  fwhm={tbl["fwhm"].mean()}, pixscale={tbl.meta["pixelscale_arcsec"]}')
        # The 'flux' is the sum of pixels whose values are each in MJy/sr.
        # To get to the correct flux, we need to multiply by the pixel area in steradians to get to megaJanskys, which can be summed
        # That's it.  There's no need to account for the FWHM.  We only needed that if tbl['flux'] was the _peak_, but it's not.
        flux_jy = (tbl['flux'] * u.MJy/u.sr * tbl.meta['pixelscale_deg2']).to(u.Jy)
        eflux_jy = (tbl['dflux'] * u.MJy/u.sr * tbl.meta['pixelscale_deg2']).to(u.Jy)
        with np.errstate(all='ignore'):
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                filtername = tbl.meta["filter"]
                zeropoint = u.Quantity(jfilts.loc[_svo_filter_id(filtername)]['ZeroPoint'], u.Jy)
                print(f"Zeropoint for {filtername} is {zeropoint}.  Max flux is {flux_jy.max()}")
                # True AB (3631 Jy zeropoint) for mag_ab; Vega (SVO zeropoint) as a separate column.
                # Previously mag_ab held the Vega magnitude, mislabeled (off by AB-Vega ~1.8 mag);
                # this matched the daophot/satstar paths' convention bug for crowdsource only.
                abmag = (-2.5 * np.log10(flux_jy / u.Jy) + ABMAG_OFFSET) * u.mag
                vegamag = -2.5 * np.log10(flux_jy / zeropoint) * u.mag
                abmag_err = 2.5 / np.log(10) * np.abs(eflux_jy / flux_jy) * u.mag
                tbl.add_column(Column(flux_jy, name='flux_jy', unit=u.Jy))
                tbl.add_column(Column(eflux_jy, name='eflux_jy', unit=u.Jy))
                tbl.add_column(Column(abmag, name='mag_ab', unit=u.mag))
                tbl.add_column(Column(vegamag, name='mag_vega', unit=u.mag))
                tbl.add_column(Column(abmag_err, name='emag_ab', unit=u.mag))
                print(f"Max flux={tbl['flux_jy'].max()}, min mag={np.nanmin(tbl['mag_ab'])}, median={np.nanmedian(tbl['mag_ab'])}")
        if hasattr(tbl['mag_ab'], 'mask'):
            print(f'ab mag tbl col has mask sum = {tbl["mag_ab"].mask.sum()} masked values')
        if hasattr(abmag, 'mask'):
            print(f'ab mag has mask sum = {abmag.mask.sum()} masked values')
        if hasattr(tbl['flux'], 'mask'):
            print(f'flux has mask sum = {tbl["flux"].mask.sum()} masked values')

    for tbl in tbls:
        try:
            sanity_check_individual_table(tbl)
        except Exception as ex:
            print(ex)
            print(tbl.meta)
            raise ex

    merge_catalogs(tbls,
                   catalog_type=f'crowdsource{suffix}{"_desat" if desat else ""}{bgsub}',
                   module=module, bgsub=bgsub_flag, resbgsub=resbgsub, desat=desat, epsf=epsf, target=target,
                   blur=blur,
                   indivexp=indivexp,
                   iteration_label=iteration_label,
                   qfcut=0.9,
                   fracfluxcut=0.75,
                   basepath=basepath)


class MissingRequiredFilterError(ValueError):
    """A caller NAMED its filters and one of them has no catalog on disk.

    ``merge_daophot(filternames_override=[...])`` is a request to merge THOSE
    bands.  Silently dropping one and merging the rest writes a partial
    cross-band product under the full product's name.
    """


def _conversion_pixel_area(meta, ww=None, warn=True):
    """``(area, side)`` as deg^2 and arcsec Quantities: the pixel area that
    converts a table's ``flux_fit`` to Jy.

    A ``PIXAREF`` stamp has precedence over everything else: the per-filter
    merge rescaled every frame's flux to that area (#1238), and the i2d's own
    pixel area would undo it.  A table without the stamp keeps the legacy
    order (i2d WCS, ``pixelscale_deg2``, ``PIXSCALE``) with a warning that its
    frames were merged with one area for every detector.  ``warn=False`` is for
    the module-level catalogs of the legacy path, which have no per-filter
    merge to rerun.
    """
    if PIXAREF_KEY in meta:
        area = u.Quantity(float(meta[PIXAREF_KEY]), u.deg**2)
        return area, (area**0.5).to(u.arcsec)
    if warn:
        print(f"WARNING: {meta.get('filter', '?')} table has no {PIXAREF_KEY}; "
              f"its frames were merged without per-detector pixel areas "
              f"(#1238) -- rerun the per-filter merge", flush=True)
    if ww is not None:
        return ww.proj_plane_pixel_area(), (ww.proj_plane_pixel_area()**0.5).to(u.arcsec)
    if 'pixelscale_deg2' in meta:
        area = meta['pixelscale_deg2']
        return area, (u.Quantity(area, u.deg**2)**0.5).to(u.arcsec)
    if 'PIXSCALE' in meta:
        side = u.Quantity(float(meta['PIXSCALE']), u.arcsec)
        return side.to(u.deg)**2, side
    raise ValueError(f"Could not determine pixel scale for {meta.get('filter', 'unknown')} "
                     f"table {meta.get('filename', '')}")


def merge_daophot(module='nrca', detector='', daophot_type='basic', desat=False, bgsub=False, epsf=False, blur=False, target='brick',
                  indivexp=False,
                  ref_filter=None,
                  iteration_label=None,
                  resbgsub=False,
                  vetted=False,
                  filternames_override=None,
                  field=None,
                  progid=None,
                  basepath='/blue/adamginsburg/adamginsburg/jwst/brick/',
                  write_ecsv=True):
    """Cross-filter merge of per-filter daophot catalogs.

    ``vetted`` (manual path): read the ``_vetted`` per-filter merged catalogs
    (the quality-cut science catalogs) instead of the raw merged ones.
    ``filternames_override``: restrict to this explicit filter list instead of
    the full ``_obs_filters_for(target)`` set -- REQUIRED for the manual NIRCam path,
    whose target (e.g. sickle) registers MIRI filters in the same obs_filters
    entry that must NOT enter the NIRCam cross-band merge.

    ``progid`` is the RUNNING proposal.  It decides the per-obs-merged
    module-slot token (``naming.merged_catalog_obs_token``) of the per-filter
    input glob; the field registry answers only for a caller that names no
    proposal.

    ``write_ecsv=False`` writes the merged table as FITS only and removes an
    ECSV twin of the same name left by an earlier run (`_write_ecsv_twin`).
    """

    desat = "_unsatstar" if desat else ""
    bgsub_flag = bool(bgsub)
    bgsub = _bgsub_token(bgsub, resbgsub)
    epsf_ = ("_epsf" if epsf else "") + hybrid_psf_token()
    blur_ = "_blur" if blur else ""
    if iteration_label in (None, ''):
        iter_token = ''
    elif str(iteration_label).startswith('_'):
        iter_token = str(iteration_label)
    else:
        iter_token = f'_{iteration_label}'

    jfilts = SvoFps.get_filter_list('JWST')
    jfilts.add_index('filterID')

    if filternames_override is not None:
        filternames = [f.lower() for f in filternames_override]
    else:
        filternames = [filn for obsid in _obs_filters_for(target) for filn in _obs_filters_for(target)[obsid]]
    print(f"Merging daophot {daophot_type}, {detector}, {module}, {desat}, {bgsub}, {epsf_}, {blur_}. filters {filternames}")

    # Use _project_for_target_filter (not a global filter->project dict)
    # so a filter shared across targets (e.g. f187n in both brick/2221 and
    # sgrb2/5365) resolves to the project matching this run's ``target``.
    # Map daophot_type -> per-filter merge filename token written by
    # merge_individual_frames(): basic uses ``dao``, iterative uses
    # ``daoiterative`` (matches the suffix-vs-method dict in main()).  The
    # pattern was once hardcoded to ``_dao_{daophot_type}`` which only matched
    # basic; the daoiterative filename is ``_daoiterative_iterative.fits``.
    method_name = 'dao' if daophot_type == 'basic' else 'daoiterative'

    # End-slot per-obs token.  This used to test `target == 'gc2211'`, which the
    # per-observation split (#469) broke by renaming the targets to
    # `gc2211_o023`..; 2211 is a PER_OBS_MERGED_PROPOSAL now, so the block below
    # supplies the token from the RUNNING PROPOSAL and overrides this.  Keying
    # off the proposal rather than a target spelling is what keeps it working
    # when a field is renamed or split.
    # MUST match _vtok/_combsuf in cataloging.py and obs_token() in
    # crowdsource_catalogs_long.
    _obssuf = ''
    # Per-obs-MERGED proposals (10678/gc-treasury) place the obs token after the
    # module instead: the per-filter merged/vetted inputs are
    # ``{filt}_{module}_o{field}_indivexp_merged..._vetted.fits`` (see
    # naming.merged_catalog_obs_token and _merged_path/_vtok in cataloging.py),
    # so the input glob must carry the module-slot token -- an unscoped ``*``
    # would match another tile's catalogs -- while the OUTPUT keeps the end-slot
    # ``_o{field}`` that cataloging's m7/m8 readers spell via obs_token().
    #
    # The RUNNING proposal decides, when the caller names it.  Reading the token
    # off the field registry alone gets it wrong in both directions: an
    # unregistered gc-treasury (no fields.yaml entry yet, issue #416) reads ''
    # and globs unscoped, and the `*` after the module swallows another tile's
    # `_o001_` -- while a target that registers 10678 ALONGSIDE another proposal
    # would hand 10678's convention to that proposal's run.  The registry scan
    # stays as the fallback for a caller that passes no progid.
    _perobs_merged_tok = ''
    if field not in (None, ''):
        if progid not in (None, ''):
            _perobs_merged_tok = merged_catalog_obs_token(progid, field)
        else:
            for _p in map(str, _obs_filters_for(target) or ()):
                _perobs_merged_tok = merged_catalog_obs_token(_p, field)
                if _perobs_merged_tok:
                    break
    if _perobs_merged_tok:
        _obssuf = _perobs_merged_tok
    # The proposal that scopes the satstar channel (#925), resolved the same
    # way: the running proposal when named, else the registry entry whose
    # per-frame products are observation-tokened for this field.
    _satstar_prop = progid
    if field not in (None, '') and progid in (None, ''):
        for _p in map(str, _obs_filters_for(target) or ()):
            if satstar_obs_scope(_p, field):
                _satstar_prop = _p
                break
    _mtk = f'{_perobs_merged_tok}_' if _perobs_merged_tok else ''
    vetted_tok = ('_vetted' if _perobs_merged_tok else f'{_obssuf}_vetted') if vetted else ''

    # Resolve each filter's catalog AND its i2d (for WCS) TOGETHER, keeping
    # filternames / catfns / imgfns / tbls / wcses strictly aligned 1:1.
    # Previously these were INDEPENDENT flattened globs: when a configured filter
    # had no catalog (e.g. a partial-filter run), the catfns glob silently
    # dropped it, then ``zip(catfns, tbls, filternames)`` paired the survivors
    # with the WRONG filter names -- a silent filter mislabel that propagated
    # wrong-band photometry.  imgfns could misalign with catfns the same way.
    # Now we iterate filters once and drop any with no catalog (with a warning),
    # so the remaining parallel lists are guaranteed consistent.
    present_filters, catfns, imgfns = [], [], []
    missing_filters = []          # [(filter, the glob/path that found nothing)]
    for filn in filternames:
        if indivexp:
            _cat_glob = (
                f"{basepath}/catalogs/{filn.lower()}*{module}*{_mtk}indivexp_merged"
                f"{desat}{bgsub}{blur_}{iter_token}_{method_name}_{daophot_type}{vetted_tok}.fits")
            _cat_matches = sorted(glob.glob(_cat_glob))
            if not _cat_matches:
                missing_filters.append((filn, _cat_glob))
                print(f"WARNING: no indivexp daophot {daophot_type} catalog for "
                      f"filter {filn} (module={module}, vetted={vetted}); dropping "
                      f"it from the cross-filter merge", flush=True)
                continue
            if len(_cat_matches) > 1:
                print(f"WARNING: multiple indivexp catalogs for {filn}; using "
                      f"{_cat_matches[0]}", flush=True)
            catfn = _cat_matches[0]
        else:
            catfn = (f"{basepath}/{filn.upper()}/{filn.lower()}_{module}{detector}"
                     f"{desat}{bgsub}{epsf_}{blur_}_daophot_{daophot_type}.fits")
            if not os.path.exists(catfn):
                missing_filters.append((filn, catfn))
                print(f"WARNING: no daophot {daophot_type} catalog {catfn} for "
                      f"filter {filn}; dropping it from the cross-filter merge",
                      flush=True)
                continue
        _proj = _project_for_target_filter(target, filn)
        _obsid = _obsid_for_glob(target, _proj, filn, field=field)
        # sorted: the first match is the WCS and pixel-area source, so it must
        # not depend on the filesystem's glob order
        _img_matches = [] if _obsid is None else sorted(x for x in glob.glob(
            f"{basepath}/{filn.upper()}/pipeline/{jw_prefix(_proj)}-o{_obsid}"
            f"_t001_{_inst_token(filn)}*{filn.lower()}*{module}_i2d.fits")
            if f'{module}_' in x or f'{module}1_' in x)
        _check_single_observation(_img_matches, target, _proj, filn)
        if not _img_matches:
            print(f"WARNING: no {module} i2d for filter {filn}; will fall back to "
                  f"the catalog's own skycoord/pixelscale for WCS", flush=True)
        present_filters.append(filn)
        catfns.append(catfn)
        imgfns.append(_img_matches[0] if _img_matches else None)

    filternames = present_filters
    if len(catfns) == 0:
        raise ValueError(
            f"No daophot {daophot_type} catalogs found across filters for "
            f"module={module} in {basepath} (indivexp={indivexp}, "
            f"iter_token={iter_token!r}, desat={desat!r}, bgsub={bgsub!r}, "
            f"vetted={vetted})")

    # A caller that NAMES its bands is asking for a merge OF THOSE BANDS.  The
    # manual m7 path always names them (cataloging.py's cross-band merge passes
    # filternames_override), and it stamps the result `m7` -- so a band dropped
    # here ships a PARTIAL cross-band catalog under the complete product's name,
    # with the warning above as its only trace.  The two guards immediately
    # upstream fail open on this same condition (the m7 cross-filter astrometry
    # checkpoint skips an unresolved filter, then skips itself entirely with
    # <2 catalogs), and nothing downstream tests per-band completeness of the
    # merged product.  10678's NIRCam prime is two filters, so one glob miss is
    # a single-band "cross-band" catalog.
    #
    # The registry-derived filter list keeps print-and-continue: there the list
    # is every band the target is registered for, and a field legitimately
    # lacks one.
    if filternames_override is not None and missing_filters:
        _miss = '\n'.join(f"    {_f}: no match for {_g}"
                          for _f, _g in missing_filters)
        raise MissingRequiredFilterError(
            f"cross-filter merge was asked for "
            f"{[str(f).lower() for f in filternames_override]} but "
            f"{[_f for _f, _ in missing_filters]} resolved to no catalog "
            f"(module={module}, indivexp={indivexp}, vetted={vetted}).  "
            f"Merging the remaining {list(filternames)} would write a partial "
            f"cross-band catalog under the full product's name.  Missing:\n"
            f"{_miss}")

    tbls = [Table.read(catfn) for catfn in catfns]

    # The per-filter indivexp names carry no PSF token, but this merge's output
    # name does ({epsf_} in merge_catalogs' tablename).  Check that each input
    # was merged under this run's PSF_EPSF_CORE_DIR setting (#1197).
    if indivexp:
        _want = HYBRID_TOKEN if HYBRID_TOKEN in epsf_ else ''
        _bad, _unknown = [], []
        for catfn, tbl in zip(catfns, tbls):
            _rec = _recorded_psf_token(tbl.meta)
            if _rec is None:
                _unknown.append(os.path.basename(catfn))
            elif _rec != {_want}:
                _bad.append(f"    {os.path.basename(catfn)}: "
                            f"{sorted(_psf_variant_label(t) for t in _rec)}")
        if _unknown:
            print(f"WARNING: no PSFTOKEN or FN* cards in {_unknown}; cannot check "
                  f"their PSF variant against {_psf_variant_label(_want)}",
                  flush=True)
        if _bad and _psf_variant_optout():
            print(f"{PSF_VARIANT_OPTOUT_ENV} set: merging per-filter catalogs of "
                  f"another PSF variant:\n" + '\n'.join(_bad), flush=True)
        elif _bad:
            raise StalePSFVariantError(
                f"cross-band merge runs with {_psf_variant_label(_want)} "
                f"(PSF_EPSF_CORE_DIR {'set' if _want else 'unset'}) but these "
                f"per-filter inputs were merged from another PSF variant:\n"
                + '\n'.join(_bad) + "\nRe-run their per-filter merge with "
                f"the same PSF_EPSF_CORE_DIR setting, or set "
                f"{PSF_VARIANT_OPTOUT_ENV}=1 to merge them anyway.")

    for catfn, tbl, filtername in zip(catfns, tbls, filternames):
        tbl.meta['filename'] = catfn
        tbl.meta['filter'] = filtername

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        # GWCS, not the SCI header's SIP fit -- see jwst_gc_pipeline.frame_wcs.
        wcses = [frame_wcs(fn) if fn is not None else None for fn in imgfns]

    from jwst_gc_pipeline.photometry.naming import _instrument_override as _iov
    from jwst_gc_pipeline.reduction.fwhm import fwhm_table_path
    # PSF FWHM is an instrument constant, so the packaged table answers for any
    # target; a field tree's own reduction/fwhm_table.ecsv still wins where it
    # exists.  A bare `{basepath}/reduction/fwhm_table.ecsv` read raised
    # FileNotFoundError on a NEW tree (gc-treasury has no such file, and nothing
    # in the repo writes one) -- at m7, after the whole m12-m6 fan-out (#646).
    fwhm_tbl = Table.read(fwhm_table_path(basepath, _iov()))

    for ii, tbl in enumerate(tbls):
        ww = wcses[ii] if ii < len(wcses) else None

        if ww is not None and 'x_fit' in tbl.colnames:
            crds = ww.pixel_to_world(tbl['x_fit'], tbl['y_fit'])
        elif ww is not None and 'x_0' in tbl.colnames:
            crds = ww.pixel_to_world(tbl['x_0'], tbl['y_0'])
        else:
            crds = tbl['skycoord']
        if 'skycoord' not in tbl.colnames:
            tbl.add_column(crds, name='skycoord')

        pixelscale_deg2, pixelscale_arcsec = _conversion_pixel_area(tbl.meta, ww, warn=indivexp)
        tbl.meta['pixelscale_deg2'] = pixelscale_deg2
        tbl.meta['pixelscale_arcsec'] = pixelscale_arcsec
        if 'flux_fit' in tbl.colnames:
            flux = tbl['flux_fit']
        elif 'flux_0' in tbl.colnames:
            flux = tbl['flux_0']
        elif 'flux' in tbl.colnames:
            flux = tbl['flux']
        else:
            raise KeyError(f"No supported flux column found in table columns={tbl.colnames}")
        filtername = tbl.meta['filter']

        row = fwhm_tbl[fwhm_tbl['Filter'] == filtername.upper()]
        fwhm = u.Quantity(float(row['PSF FWHM (arcsec)'][0]), u.arcsec)
        fwhm_pix = float(row['PSF FWHM (pixel)'][0])
        tbl.meta['fwhm_arcsec'] = fwhm
        tbl.meta['fwhm_pix'] = fwhm_pix

        with np.errstate(all='ignore'):
            flux_jy = (flux * u.MJy/u.sr * tbl.meta['pixelscale_deg2']).to(u.Jy)
            zeropoint = u.Quantity(jfilts.loc[_svo_filter_id(filtername)]['ZeroPoint'], u.Jy)
            vegamag = -2.5 * np.log10(flux_jy / zeropoint) * u.mag
            abmag = (-2.5 * np.log10(flux_jy / u.Jy) + ABMAG_OFFSET) * u.mag
            try:
                eflux_jy = (tbl['flux_unc'] * u.MJy/u.sr * tbl.meta['pixelscale_deg2']).to(u.Jy)
            except KeyError:
                eflux_jy = (tbl['flux_err'] * u.MJy/u.sr * tbl.meta['pixelscale_deg2']).to(u.Jy)
            abmag_err = 2.5 / np.log(10) * eflux_jy / flux_jy * u.mag
        tbl.add_column(Column(flux_jy, name='flux_jy', unit=u.Jy))
        tbl.add_column(Column(abmag, name='mag_ab', unit=u.mag))
        tbl.add_column(Column(vegamag, name='mag_vega', unit=u.mag))
        tbl.add_column(Column(eflux_jy, name='eflux_jy', unit=u.Jy))
        tbl.add_column(Column(abmag_err, name='emag_ab', unit=u.mag))

    for tbl in tbls:
        try:
            sanity_check_individual_table(tbl)
        except Exception as ex:
            print(ex)
            print(tbl.meta)
            raise ex

    _merge_kwargs = dict(catalog_type=daophot_type, module=module, bgsub=bgsub_flag,
                         resbgsub=resbgsub, desat=desat,
                         epsf=epsf, target=target, blur=blur, indivexp=indivexp,
                         iteration_label=iteration_label,
                         obs_suffix=_obssuf,
                         satstar_proposal_id=_satstar_prop,
                         satstar_field=field,
                         basepath=basepath,
                         write_ecsv=write_ecsv)
    if ref_filter is not None:
        _merge_kwargs['ref_filter'] = ref_filter
    merge_catalogs(tbls, **_merge_kwargs)


def _project_for_target_filter(target, filtername):
    """Return the project_id under which ``target`` observes ``filtername``.

    A global dict collapsing filter->project across all targets (the removed
    ``filter_to_project``) breaks for a filter observed by multiple targets
    (e.g. f187n appears under both brick/2221 and sgrb2/5365): it picks
    whichever target was iterated last.  This helper resolves the correct
    project for the target in hand.
    """
    target_filters = _obs_filters_for(target)
    filt_l = filtername.lower()
    for proj, filts in target_filters.items():
        if filt_l in filts:
            return proj
    raise KeyError(
        f'filter {filtername!r} not observed by target {target!r}; '
        f'known target/filter map: {target_filters}'
    )


def _ensure_satstar_aperture_photometry(cat, filtername, target, basepath,
                                        cache_path=None):
    """Ensure the consolidated satstar catalog carries i2d aperture photometry.

    Aperture flux (measured on the resampled mosaic) is added BY DEFAULT to
    every consolidated satstar catalog so it can be compared to the PSF
    ``flux_fit``.  Disable with ``SATSTAR_APERTURE_PHOT=0``.  On a cache hit that
    predates this feature the columns are backfilled once and the cache is
    rewritten atomically, so later reads are fast.  Failures to locate a mosaic
    are non-fatal (the catalog is returned without aperture columns).
    """
    if cat is None:
        return cat
    from jwst_gc_pipeline.photometry import aperture_photometry as _apphot
    if not _apphot.aperture_photometry_enabled():
        return cat
    if _apphot.has_aperture_columns(cat):
        return cat
    cat = _apphot.add_aperture_photometry(cat, filtername, target, basepath)
    if not _apphot.has_aperture_columns(cat):
        return cat
    # Do NOT persist an all-NaN result as if it succeeded.  DROP the aperture
    # columns entirely when every aperture flux is NaN (mosaic footprint does not
    # overlap the catalog, or a WCS mismatch): this makes the result identical to
    # "not measured", so whichever path writes the cache (this function's
    # cache_path branch OR the rebuild path in load_satstar_catalog, which calls
    # us with cache_path=None and writes the cache itself) stores a catalog
    # WITHOUT aper columns, and the measurement is retried next time rather than
    # frozen as a false success.
    import numpy as _np
    if not _np.any(_np.isfinite(_np.asarray(cat['aper_flux_jy'], float))):
        print(f"aperture photometry for {target}/{filtername} is all-NaN "
              f"(no mosaic overlap?); dropping aperture columns so it is retried")
        cat.remove_columns([c for c in cat.colnames if c.startswith('aper_')])
        return cat
    if cache_path is not None:
        try:
            tmp = f'{cache_path}.tmp{os.getpid()}'
            cat.write(tmp, overwrite=True, format='fits')
            os.replace(tmp, cache_path)
            print(f"Backfilled aperture photometry into {cache_path}")
        except OSError as ex:
            print(f"Could not rewrite satstar cache with aperture cols: {ex}")
    return cat


#: A refresh larger than this is worth naming in the log: the cache's stored sky
#: no longer matches its own pixels, i.e. the frame moved under it.
_SATSTAR_STALE_SKY_REPORT_MAS = 5.0


_SATSTAR_EXPKEY_RE = re.compile(r'^(jw\d+_\d+_\d+_[A-Za-z0-9]+)')
_SATSTAR_ITER_RE = re.compile(r'_(m\d+)_satstar_catalog\.fits$')

#: Name of the per-row exposure key added at consolidation time.
_SATSTAR_EXPKEY_COL = 'satstar_expkey'
#: Name of the per-row pipeline-iteration token added at consolidation time.
_SATSTAR_ITER_COL = 'satstar_itertoken'


def satstar_exposure_key(filename):
    """Exposure identity of one per-exposure satstar catalog.

    ``jw10678132001_02101_00001_nrcalong_destreak_o132_crf_m12_satstar_catalog.fits``
    -> ``jw10678132001_02101_00001_nrcalong``: observation + visit group +
    exposure number + detector, which is exactly one image.

    The pipeline directory also holds one catalog per ITERATION of the same
    exposure (``_m12``/``_m3``/.../``_m7``).  Those are re-fits of the same
    pixels, not independent samples of the star.  :func:`load_satstar_catalog`
    reads one of them per exposure (``satstar_phase_selection``), and
    :func:`_dedup_satstar_catalog` still collapses each exposure to one
    measurement before averaging across exposures, so the reported N is a
    count of IMAGES either way (including under ``SATSTAR_POOL_PHASES=all``).

    Falls back to the basename with the iteration token stripped when the name
    does not follow the JWST convention (cutout runs, hand-made products); that
    still separates exposures as long as they have distinct filenames.
    """
    base = os.path.basename(str(filename))
    match = _SATSTAR_EXPKEY_RE.match(base)
    if match is not None:
        return match.group(1)
    return _SATSTAR_ITER_RE.sub('', base)


def satstar_iteration_token(filename):
    """``m3``/``m12``/... for one per-exposure satstar catalog, else ``''``."""
    match = _SATSTAR_ITER_RE.search(os.path.basename(str(filename)))
    return match.group(1) if match is not None else ''


def _read_satstar_catalog_on_current_frame(filename, wcs_cache):
    """Read one per-exposure satstar catalog with its sky columns re-projected
    through its frame's CURRENT GWCS.

    The satstar fit is cached per exposure and is deliberately NOT invalidated
    when the frame's WCS changes (``_satstar_recovery_signature`` keys it on the
    recovery/deblend config only), so a cache written before an offsets-table
    correction, a frame regeneration, or the GWCS-first change stores a sky
    position that no longer matches its own pixel centroid.  The FIT is still
    good -- the star is at the same pixel -- so re-project rather than refit.
    See :mod:`jwst_gc_pipeline.photometry.satstar_wcs_refresh` and issue #193.

    One frame carries several stage catalogs (``_m3``/``_m4``/``_m12``/...), so
    the frame WCS is read once per frame, not once per catalog.
    """
    tbl = Table.read(filename)
    # Per-exposure catalogs written before #949 carry stamp-local x_fit/y_fit
    # and an id of 1 on every row; bring them to the detector-frame vintage
    # here (idempotent), so the consolidated table is uniform.
    tbl = finalize_satstar_columns(tbl)
    # Provenance for the ensemble statistics: which IMAGE this row was measured
    # in, and which pipeline iteration produced it.  Stamped here (the only
    # place that still knows the filename) and consumed by
    # _dedup_satstar_catalog, which otherwise sees a filename-free vstack.
    tbl[_SATSTAR_EXPKEY_COL] = np.full(len(tbl), satstar_exposure_key(filename))
    tbl[_SATSTAR_ITER_COL] = np.full(len(tbl), satstar_iteration_token(filename))
    frame = frame_path_for_satstar_catalog(filename)
    if frame is None:
        refresh_satstar_skycoords(tbl, catalog_path=filename)
        return tbl
    _wcs = wcs_cache.get(frame)
    if _wcs is None:
        _wcs = frame_wcs(frame)
        wcs_cache[frame] = _wcs
    tbl, shift = refresh_satstar_skycoords(tbl, wcs=_wcs, catalog_path=filename)
    if np.isfinite(shift[0]) and np.hypot(*shift) > _SATSTAR_STALE_SKY_REPORT_MAS:
        print(f"  satstar sky refresh: {os.path.basename(filename)} moved "
              f"{shift[0]:+.1f}/{shift[1]:+.1f} mas onto the frame's current "
              f"WCS ({len(tbl)} sources)", flush=True)
    return tbl


# --- observation scoping of the satstar channel (#925) --------------------
# A tree that holds several observations' frames under one {FILTER}/pipeline
# directory (gc-treasury: 139 tiles; m4: two pointings 174" apart) used to hand
# EVERY observation's per-exposure satstar catalogs to every observation's merge,
# and replace_saturated appends each unmatched satstar as a new row.  Measured on
# gc-treasury o132 m8: 36-49% of every tile's rows were other tiles' saturated
# stars (F480M 11.5-12.0: 3,830 rows outside the union of o132's exposures vs 124 inside).
# The rule for which trees are shared is the per-frame token's rule
# (naming.perframe_obs_token): an observation whose per-frame catalogs carry
# ``_o{obs}`` shares its tree with other observations, so its satstar catalogs
# must be scoped the same way.  Everything else (brick, cloudef, w51, ...)
# resolves to no scope and takes the unchanged code path.

#: ``jw<PPPPP><OOO><VVV>_...`` -- the proposal and observation of an exposure,
#: set by the observatory, so it holds for every per-exposure satstar name.
_SATSTAR_JW_OBS_RE = re.compile(r'^jw(\d{5})(\d{3})\d{3}_')

#: A row this far outside every exposure of its observation is not that
#: observation's star.  Generous on purpose: a saturated star at a detector
#: edge can be fit with its centroid a few pixels off the array, and the rows
#: the guard exists for sit arcminutes away (another tile).
SATSTAR_FOOTPRINT_MARGIN_ARCSEC = 1.0

#: Points sampled along each detector edge to trace a frame's footprint through
#: its GWCS (the edges of a distorted detector are not straight on the sky).
_SATSTAR_FOOTPRINT_EDGE_SAMPLES = 16


class SatstarFootprintError(RuntimeError):
    """The footprint of an observation's exposures could not be built, so the
    out-of-footprint guard cannot run.  Raised rather than skipping the guard:
    a silently unguarded merge is the failure mode the guard exists to stop."""


def satstar_obs_scope(proposal_id, field):
    """Observation token that scopes the satstar channel, or ``''``.

    ``'_o132'`` when this observation's per-frame products share their tree
    with other observations (``naming.perframe_obs_token`` returns an ``_o``
    token: ``MULTIOBS_PROPOSALS`` and ``PER_OBS_PERFRAME_FIELDS``), else
    ``''``.  ``''`` means "not scoped": the loader globs and caches exactly as
    before.

    Parameters
    ----------
    proposal_id : str or int or None
        The proposal whose observation is being merged.
    field : str or None
        The observation number (``'132'``, ``'2'``, ``'002'`` ...).

    Returns
    -------
    str
        ``'_o{obs:03d}'`` or ``''``.
    """
    if proposal_id in (None, '') or field in (None, ''):
        return ''
    tok = perframe_obs_token(proposal_id, field)
    return tok if tok.startswith('_o') else ''


def satstar_catalog_in_observation(path, proposal_id, obs_scope):
    """Whether a per-exposure satstar catalog belongs to the scoped observation.

    Read from the observatory's exposure name (``jw<PPPPP><OOO><VVV>_``), which
    every per-exposure product carries; a name without that prefix (a cutout
    or hand-made product) is accepted only if it carries the pipeline's own
    ``{obs_scope}_`` token.

    Parameters
    ----------
    path : str
        A per-exposure satstar catalog path.
    proposal_id : str or int
        The proposal being merged.
    obs_scope : str
        The token from :func:`satstar_obs_scope` (non-empty).

    Returns
    -------
    bool
    """
    base = os.path.basename(str(path))
    obs = obs_scope[2:]
    match = _SATSTAR_JW_OBS_RE.match(base)
    if match is not None:
        return (int(match.group(1)) == int(proposal_id)
                and match.group(2) == obs)
    return f'{obs_scope}_' in base


def consolidated_satstar_cache_path(basepath, filtername, obs_scope=''):
    """Path of the consolidated (deduplicated) satstar catalog cache.

    ``{basepath}/catalogs/{filter}_consolidated_satstar_catalog.fits`` when
    unscoped (unchanged), ``{filter}{obs_scope}_consolidated_satstar_catalog
    .fits`` when scoped, so two observations of one tree never share a cache.

    Parameters
    ----------
    basepath : str
    filtername : str
    obs_scope : str, optional
        From :func:`satstar_obs_scope`.

    Returns
    -------
    str
    """
    return (f'{basepath}/catalogs/'
            f'{filtername.lower()}{obs_scope}_consolidated_satstar_catalog.fits')


def _footprint_frame_wcs(frame):
    """The frame's GWCS-backed WCS; raises ``ValueError`` if it has none."""
    return frame_wcs(frame, require_gwcs=True)


def _frame_footprint_polygon(frame):
    """Sky polygon (ra, dec in deg) tracing one exposure's detector edge.

    Built from the frame's GWCS FORWARD transform along the pixel-centre
    boundary.  The GWCS is required: the FITS/SIP approximation extrapolates
    badly away from the array, which is where the rows this guards against sit.
    """
    try:
        ww = _footprint_frame_wcs(frame)
        header = fits.getheader(frame, 'SCI')
    except (OSError, KeyError, ValueError) as err:
        raise SatstarFootprintError(
            f'cannot build the footprint of {frame}: '
            f'{type(err).__name__}: {err}') from err
    nx, ny = int(header['NAXIS1']), int(header['NAXIS2'])
    t = np.linspace(0.0, 1.0, _SATSTAR_FOOTPRINT_EDGE_SAMPLES, endpoint=False)
    xs = np.concatenate([t * (nx - 1), np.full_like(t, nx - 1.0),
                         (1 - t) * (nx - 1), np.zeros_like(t)])
    ys = np.concatenate([np.zeros_like(t), t * (ny - 1),
                         np.full_like(t, ny - 1.0), (1 - t) * (ny - 1)])
    ra, dec = ww.all_pix2world(xs, ys, 0)
    ra, dec = np.asarray(ra, float), np.asarray(dec, float)
    if not (np.all(np.isfinite(ra)) and np.all(np.isfinite(dec))):
        raise SatstarFootprintError(
            f'the GWCS of {frame} returned non-finite sky on its own detector '
            f'edge; cannot build its footprint')
    return ra, dec


def _points_in_polygon(px, py, vx, vy):
    """Even-odd ray-casting point-in-polygon test (vectorised over points)."""
    inside = np.zeros(px.shape, dtype=bool)
    n = len(vx)
    for i in range(n):
        j = i - 1
        xi, yi, xj, yj = vx[i], vy[i], vx[j], vy[j]
        crosses = (yi > py) != (yj > py)
        with np.errstate(divide='ignore', invalid='ignore'):
            xint = (xj - xi) * (py - yi) / (yj - yi) + xi
        inside ^= crosses & (px < xint)
    return inside


def _distance_to_polygon(px, py, vx, vy):
    """Minimum distance from each point to the polygon's edges."""
    best = np.full(px.shape, np.inf)
    for i in range(len(vx)):
        j = i - 1
        ax, ay, bx, by = vx[j], vy[j], vx[i], vy[i]
        dx, dy = bx - ax, by - ay
        len2 = dx * dx + dy * dy
        if len2 == 0:
            d = np.hypot(px - ax, py - ay)
        else:
            s = np.clip(((px - ax) * dx + (py - ay) * dy) / len2, 0.0, 1.0)
            d = np.hypot(px - (ax + s * dx), py - (ay + s * dy))
        best = np.minimum(best, d)
    return best


def satstar_in_observation_footprint(skycoord, catalog_paths,
                                     margin_arcsec=SATSTAR_FOOTPRINT_MARGIN_ARCSEC):
    """Mask of positions inside the union of an observation's exposures.

    The footprint is the union over the exposures behind ``catalog_paths``
    (each per-exposure satstar catalog's own frame, via
    ``frame_path_for_satstar_catalog``), each traced through its GWCS and
    grown by ``margin_arcsec``.  Non-finite positions are outside.

    Parameters
    ----------
    skycoord : `~astropy.coordinates.SkyCoord`
        Positions to test.
    catalog_paths : sequence of str
        The observation's per-exposure satstar catalogs.
    margin_arcsec : float, optional
        Tolerance outside a detector edge.

    Returns
    -------
    numpy.ndarray of bool

    Raises
    ------
    SatstarFootprintError
        If no catalog is given, a catalog's frame is not on disk, or a frame
        has no usable GWCS.  The guard never degrades to "keep everything".
    """
    frames = []
    for cat in catalog_paths:
        frame = frame_path_for_satstar_catalog(cat)
        if frame is None:
            raise SatstarFootprintError(
                f'no frame on disk for satstar catalog {cat}; cannot build '
                f'the observation footprint')
        frames.append(frame)
    frames = sorted(set(frames))
    if not frames:
        raise SatstarFootprintError('no exposures to build a footprint from')
    sc = SkyCoord(skycoord)
    ra = np.atleast_1d(np.asarray(sc.icrs.ra.deg, float))
    dec = np.atleast_1d(np.asarray(sc.icrs.dec.deg, float))
    finite = np.isfinite(ra) & np.isfinite(dec)
    polys = [_frame_footprint_polygon(fr) for fr in frames]
    # Local tangent-plane (arcsec) about the footprint centre; exact enough at
    # the arcminute scale of one observation, and a gnomonic projection keeps
    # the great-circle detector edges straight.
    allra = np.concatenate([p[0] for p in polys])
    alldec = np.concatenate([p[1] for p in polys])
    centre = SkyCoord(np.median(allra) * u.deg, np.median(alldec) * u.deg)
    off_frame = centre.skyoffset_frame()

    def _plane(r, d):
        o = SkyCoord(r * u.deg, d * u.deg).transform_to(off_frame)
        return (np.asarray(o.lon.to_value(u.arcsec), float),
                np.asarray(o.lat.to_value(u.arcsec), float))

    inside = np.zeros(len(ra), dtype=bool)
    if not finite.any():
        return inside
    px, py = _plane(ra[finite], dec[finite])
    hit = np.zeros(len(px), dtype=bool)
    planes = [_plane(r, d) for r, d in polys]
    for vx, vy in planes:
        hit |= _points_in_polygon(px, py, vx, vy)
    if margin_arcsec > 0 and not hit.all():
        miss = ~hit
        for vx, vy in planes:
            near = _distance_to_polygon(px[miss], py[miss], vx, vy) <= margin_arcsec
            idx = np.where(miss)[0][near]
            hit[idx] = True
            miss[idx] = False
            if not miss.any():
                break
    inside[np.where(finite)[0]] = hit
    return inside


#: A NIRCam module as a per-module merge is asked for it (``--modules nrca``).
_NIRCAM_MODULE_RE = re.compile(r'^nrc[ab]$')
#: One NIRCam detector (``nrca1``..``nrcb4``, ``nrcalong``, ``nrcblong``).
_NIRCAM_DETECTOR_RE = re.compile(r'^nrc[ab](?:[1-4]|long)$')
#: The detector token of an observatory exposure name
#: (``jw<PPPPP><OOO><VVV>_<group>_<exp>_<detector>``).  The visit group is
#: hexadecimal-like, not all digits: ``0210b`` / ``0310e`` occur in wd1, sickle,
#: g028/g033/g041/g054, crowded_l3/l20 and w51, so it must not be ``\d+``.
_SATSTAR_DETECTOR_RE = re.compile(
    r'^jw\d+_[0-9A-Za-z]+_\d+_(?P<detector>[A-Za-z0-9]+)')
#: A per-exposure satstar catalog carrying the iteration token the pipeline
#: writes (the same filter ``load_satstar_catalog`` applies).
_SATSTAR_ITERATION_FILE_RE = re.compile(r'_m\d+_satstar_catalog\.fits$')


def module_detector_tokens(module):
    """The detector tokens a per-module merge reads, or ``None``.

    ``module`` is the merge's module label.  ``'nrca'``/``'nrcb'`` read the
    module's four short-wave detectors, its long-wave detector, and the bare
    label (the per-frame catalogs of a filter are only ever one family, so the
    other one matches nothing).  A single detector (``'nrcalong'``,
    ``'nrcb3'``) reads itself.  Anything else (``'merged'``, ``'mirimage'``,
    ``'nis'``, ``None``) is not a per-module merge and returns ``None``: it
    reads every frame of its filter, so there is nothing to restrict a
    satstar catalog to.

    The per-frame glob in :func:`merge_individual_frames` and the satstar
    restriction in :func:`restrict_satstar_to_module` both take their detector
    set from here, so they cannot disagree about what "this module" is.
    """
    label = str(module) if module is not None else ''
    if _NIRCAM_MODULE_RE.match(label):
        return ((label,) + tuple(f'{label}{n}' for n in range(1, 5))
                + (f'{label}long',))
    if _NIRCAM_DETECTOR_RE.match(label):
        return (label,)
    return None


def satstar_catalog_detector(path):
    """The detector (``'nrca3'``, ``'nrcblong'``) a per-exposure satstar
    catalog was fit on, from the observatory exposure name; ``None`` when the
    name is not one."""
    match = _SATSTAR_DETECTOR_RE.match(os.path.basename(str(path)))
    return match.group('detector') if match is not None else None


def _satstar_catalogs_read_by_merge(filtername, basepath, proposal_id=None,
                                    field=None, phase=None, frame_variants=None):
    """The per-exposure satstar catalogs :func:`load_satstar_catalog` builds
    (or validates) the consolidated catalog from, without its reporting.

    Same selection, in the same order: the pipeline directory's
    ``*satstar_catalog.fits``, scoped to the observation on a shared tree,
    restricted to those with an iteration token, then one phase and frame
    variant per exposure.  Empty when there are none.
    """
    obs_scope = satstar_obs_scope(proposal_id, field)
    files = sorted(glob.glob(
        f'{basepath}/{filtername.upper()}/pipeline/*satstar_catalog.fits'))
    if obs_scope:
        files = [f for f in files
                 if satstar_catalog_in_observation(f, proposal_id, obs_scope)]
    files = [f for f in files
             if _SATSTAR_ITERATION_FILE_RE.search(os.path.basename(f))]
    if not files:
        return []
    selected, _report = select_satstar_phase_files(
        files, phase=phase, frame_variants=frame_variants)
    return selected


def restrict_satstar_to_module(satstar_cat, module, *, filtername, basepath,
                               proposal_id=None, field=None, phase=None,
                               frame_variants=None):
    """Cut a consolidated satstar catalog to one module's exposures (#1465).

    :func:`load_satstar_catalog` builds ONE catalog per filter (per
    observation on a shared tree) from every module's exposures.  A merge of a
    single NIRCam module (``module`` = ``'nrca'``, ``'nrcb'``, or one
    detector) measured only that module's frames, yet ``replace_saturated``
    appends every unmatched satstar as a new row: brick 2221 o001's per-module
    m7 catalogs each carried the other module's 700-3000 saturated stars per
    band.  The observation footprint guard of #925 cannot help, since it only
    runs for a shared tree and the observation spans both modules.

    The cut keeps a row inside the union of the footprints of the module's own
    exposures, grown by ``SATSTAR_FOOTPRINT_MARGIN_ARCSEC`` (so an off-FOV
    star whose wings or spikes reach the module's frames stays).  The footprint
    is that of :func:`satstar_in_observation_footprint`: each frame's GWCS
    traced along its detector edge.  It is applied to the table AFTER the
    shared consolidated catalog is read, so the cache is neither forked per
    module nor re-keyed.

    The module's exposures are the ones behind this merge's per-exposure
    satstar catalogs (the same selection as :func:`load_satstar_catalog`) whose
    detector belongs to ``module``.  A frame with no saturated star writes no
    satstar catalog, so it adds no footprint of its own: a row is kept if it
    lies in the footprint of any of the module's exposures that DID write one.
    A star seen saturated only in the other module, yet lying in a frame of
    this one that saw no saturation, is dropped; this module has no satstar
    measurement of it either way.

    Parameters
    ----------
    satstar_cat : `~astropy.table.Table` or None
        The consolidated catalog; needs ``skycoord_fit``.
    module : str or None
        The merge's module label.  ``'merged'`` and every label that is not a
        NIRCam module or detector (:func:`module_detector_tokens`) leave the
        catalog untouched.
    filtername, basepath, proposal_id, field, phase, frame_variants
        As for :func:`load_satstar_catalog`; they pick the per-exposure
        catalogs, so they must be the ones the catalog was loaded with.

    Returns
    -------
    `~astropy.table.Table` or None
        ``satstar_cat`` itself when there is nothing to cut.

    Raises
    ------
    SatstarFootprintError
        If the tree has no per-exposure satstar catalog to take the module's
        exposures from, a catalog name does not carry a detector, or a frame
        has no usable GWCS.  The cut never degrades to "keep everything".
    """
    detectors = module_detector_tokens(module)
    if detectors is None or satstar_cat is None or len(satstar_cat) == 0:
        return satstar_cat
    catalogs = _satstar_catalogs_read_by_merge(
        filtername, basepath, proposal_id=proposal_id, field=field,
        phase=phase, frame_variants=frame_variants)
    if not catalogs:
        raise SatstarFootprintError(
            f'cannot restrict the {filtername} satstar catalog to module '
            f'{module}: no per-exposure satstar catalog in '
            f'{basepath}/{str(filtername).upper()}/pipeline to take its '
            f'exposures from')
    nameless = [c for c in catalogs if satstar_catalog_detector(c) is None]
    if nameless:
        raise SatstarFootprintError(
            f'cannot tell which module {len(nameless)} satstar catalog(s) '
            f'belong to (no detector in the exposure name), e.g. '
            f'{os.path.basename(nameless[0])}')
    own = [c for c in catalogs if satstar_catalog_detector(c) in detectors]
    if not own:
        print(f"WARNING: replace_saturated: none of the {len(catalogs)} "
              f"{filtername} per-exposure satstar catalog(s) is of module "
              f"{module} ({', '.join(detectors)}), so none of the "
              f"{len(satstar_cat)} consolidated row(s) was measured in its "
              f"exposures; keeping none of them", flush=True)
        return satstar_cat[:0]
    inside = satstar_in_observation_footprint(satstar_cat['skycoord_fit'], own)
    n_out = int((~inside).sum())
    if n_out:
        print(f"replace_saturated: per-module footprint cut dropped {n_out} "
              f"of {len(satstar_cat)} {filtername} satstar row(s) outside the "
              f"{module} exposures ({len(own)} satstar catalog(s); margin "
              f"{SATSTAR_FOOTPRINT_MARGIN_ARCSEC}\")", flush=True)
        return satstar_cat[inside]
    return satstar_cat


def _primary_satstar_catalog_path(filtername, target, basepath,
                                  proposal_id=None, field=None):
    """The NIRCam ``merged_i2d`` satstar catalog a merge reads, or ``None``.

    When this single-file "primary" product exists, ``load_satstar_catalog``
    reads it in place of the per-exposure catalogs, and
    ``load_rejected_satstar_catalog`` reads its sibling rejected file, so
    the two channels always come from the same product (#983).

    Targets that span multiple observations within one proposal (e.g.
    gc2211 has obs 023/028/046/049/050) don't have a single primary i2d
    satstar; they use the per-exposure catalogs in the pipeline directory.
    The primary product only exists for NIRCam (the
    ``*_nircam_clear-<filt>-merged_i2d`` naming); MIRI runs always use the
    per-exposure catalogs.
    """
    proj = _project_for_target_filter(target, filtername)
    if not (_inst_token(filtername) == 'nircam'
            and target in project_obsnum and proj in project_obsnum[target]):
        return None
    obs_scope = satstar_obs_scope(proposal_id, field)
    # A scoped observation reads ITS OWN primary, never the registry's
    # (a wildcard for gc-treasury, and o002 only for m4 -- so an m4 o003
    # merge would otherwise take o002's product).
    _primary_obs = (obs_scope[2:] if obs_scope
                    else project_obsnum[target][proj])
    primary = (f'{basepath}/{filtername.upper()}/pipeline/'
               f'{jw_prefix(proj)}-o{_primary_obs}'
               f'_t001_nircam_clear-{filtername}-merged_i2d_satstar_catalog.fits')
    # project_obsnum may hold a glob wildcard for multi-obs targets
    # (sickle/cloudef/gc2211), so resolve via glob rather than exists().
    matches = sorted(glob.glob(primary))
    return matches[0] if len(matches) == 1 else None


def load_satstar_catalog(filtername, target='brick',
                         basepath='/blue/adamginsburg/adamginsburg/jwst/brick/',
                         proposal_id=None, field=None, phase=None,
                         frame_variants=None):
    """Consolidated saturated-star catalog for one filter.

    ``proposal_id``/``field`` name the observation being merged.  When that
    observation shares its tree with others (:func:`satstar_obs_scope` is
    non-empty: gc-treasury tiles, m4's two pointings), only its own
    per-exposure catalogs are read, the cache is named per observation, and a
    row outside the union of its exposures' footprints is dropped (#925).
    Otherwise -- and whenever they are omitted -- behaviour is unchanged.

    ``phase`` is the cataloging phase being merged (the merge's iteration
    label: ``'m7'``, ``'m2'`` for the first phase, ...).  Each exposure
    contributes ONE phase's per-exposure catalog: that phase's, or its latest
    earlier one when it has none; never a later phase's.  Omitted (or a label
    that names no phase), each exposure's latest phase is read.  See
    :mod:`~jwst_gc_pipeline.photometry.satstar_phase_selection`;
    ``SATSTAR_POOL_PHASES=all`` restores the pre-fix pooling of every phase.

    ``frame_variants`` names the frame variant(s) the merge reads
    (:func:`~jwst_gc_pipeline.photometry.satstar_phase_selection.satstar_frame_variant`
    tokens, e.g. ``{'destreak_o002_crf'}``).  Only per-exposure catalogs fit on
    those frames are read, so an exposure fit on both ``_align_`` and
    ``_destreak_`` frames no longer takes whichever was written last; an
    exposure with none of the read variant contributes no rows (#1194).
    ``None`` keeps every variant eligible.  The NIRCam ``merged_i2d`` primary
    catalog (:func:`_primary_satstar_catalog_path`), when it exists, is read
    whole and ignores ``frame_variants``: it is one product per target and
    filter, not one per exposure and variant.

    The catalog spans every module's exposures.  A merge of one NIRCam module
    cuts it to that module's footprint afterwards
    (:func:`restrict_satstar_to_module`, called by ``replace_saturated``); the
    consolidated cache itself is shared and never per-module (#1465).
    """
    obs_scope = satstar_obs_scope(proposal_id, field)
    _primary = _primary_satstar_catalog_path(filtername, target, basepath,
                                             proposal_id, field)
    if _primary is not None:
        print(f"Using saturated star catalog {_primary}")
        # In memory only (idempotent): a primary product written before #949
        # is served in the same detector-frame vintage as the other paths.
        _cat = apply_pooled_wingcal(
            finalize_satstar_columns(Table.read(_primary)), filtername,
            basepath=basepath, phase=phase, proposal_id=proposal_id,
            field=field)
        # cache_path=None: NEVER rewrite the raw pipeline satstar product on
        # a read path.  Persisting the wingcal-divided flux_fit would make the
        # next read's apply_pooled_wingcal see wingcal_ratio!=1 and wipe the
        # wingcal_pooled provenance flag.  Aperture columns are added in
        # memory here (recomputed each read for this branch).
        return _ensure_satstar_aperture_photometry(
            _cat, filtername, target, basepath, cache_path=None)

    # Require an ITERATION TOKEN (_m12/_m3.../_m7) in the satstar filename.  The
    # current pipeline always writes one (..._crf[_resbgsub]_m<N>_satstar_catalog).
    # A too-broad *satstar_catalog.fits glob also swept in STALE OLD-SCHEME files
    # left in the pipeline dir -- e.g. w51 Oct-2025
    # jw06151-o002_..._<N>_o002_crf_satstar_catalog.fits (ungated emission
    # phantoms, ~2600 rows each) -- which ballooned the consolidated satstar
    # catalog ~40x (38764 vs ~150 real) and corrupted the daophot merge via
    # near-sat flagging.  See project_miri_partialsat_divot.
    # Observation scoping (#925): a tree shared by several observations holds
    # all of their per-exposure satstar catalogs in this one directory, so a
    # scoped merge keeps only its own observation's (see satstar_obs_scope).
    _all_sat = sorted(glob.glob(f'{basepath}/{filtername.upper()}/pipeline/*satstar_catalog.fits'))
    if obs_scope:
        _n_pooled = len(_all_sat)
        _all_sat = [f for f in _all_sat
                    if satstar_catalog_in_observation(f, proposal_id, obs_scope)]
        print(f"load_satstar_catalog: scoped to {jw_prefix(proposal_id)}"
              f"{obs_scope}: {len(_all_sat)} of {_n_pooled} satstar file(s) "
              f"for {filtername} belong to this observation", flush=True)
    _tok = re.compile(r'_m\d+_satstar_catalog\.fits$')
    fallback = [f for f in _all_sat if _tok.search(os.path.basename(f))]
    _n_excluded = len(_all_sat) - len(fallback)
    if _n_excluded:
        print(f"load_satstar_catalog: EXCLUDED {_n_excluded} of {len(_all_sat)} "
              f"satstar file(s) for {filtername} lacking an iteration token "
              f"(_m<N>_) -- stale/old-scheme, not this pipeline's output", flush=True)
    if len(fallback) == 0:
        if _all_sat:
            print(f"WARNING: {len(_all_sat)} satstar file(s) for {filtername} in "
                  f"{basepath}/{filtername.upper()}/pipeline but NONE carry an "
                  f"iteration token; treating as no satstar catalog (not polluting)")
        else:
            print(f"No saturated star catalog files found for {filtername} in {basepath}/{filtername.upper()}/pipeline")
        return None
    # One cataloging phase per exposure.  Every phase re-fits every exposure and
    # leaves its catalog behind, so the directory holds one per phase, each from
    # whichever code last wrote that phase; pooling them let the brightest-first
    # dedup keep a STALE phase's fit (o111 F480M m7 re-run: 387 of 1120 rows kept
    # an old m12 fit, +2.5% median / +7.4% p90 in flux).  See
    # satstar_phase_selection.
    fallback, _phase_report = select_satstar_phase_files(
        fallback, phase=phase, frame_variants=frame_variants)
    print(f"load_satstar_catalog: {filtername}: "
          f"{format_phase_report(_phase_report)}", flush=True)
    if len(fallback) == 0:
        if _phase_report['no_variant']:
            print(f"WARNING: no {filtername} satstar catalog of frame "
                  f"variant(s) {_phase_report['frame_variants']} in "
                  f"{basepath}/{filtername.upper()}/pipeline; treating as no "
                  f"satstar catalog")
        else:
            print(f"WARNING: no {filtername} satstar catalog at or before "
                  f"phase {phase!r} in {basepath}/{filtername.upper()}/pipeline; "
                  f"the later-phase files there are left over from a previous "
                  f"run, so treating as no satstar catalog")
        return None
    _phase_sig = satstar_phase_selection_signature(fallback)

    # Consolidated per-filter satstar cache.  Building the deduped catalog from
    # the ~1000-1400 per-exposure satstar FITS (read + vstack + dedup) is the
    # dominant cost of every merge: replace_saturated() / flag_near_saturated()
    # call this once each, in EVERY phase's single-filter merge_individual_frames
    # AND in the cross-band merge -- so the same ~1400-file re-read happens dozens
    # of times per run over the shared filesystem (the cross-band merge alone took
    # ~5 h).  Cache the deduped result in catalogs/ and reuse it while it is at
    # least as new as the newest per-exposure satstar catalog; rebuild (and
    # rewrite) whenever any per-exposure catalog is newer.  The cache lives in
    # catalogs/ (NOT the pipeline dir) so the *satstar_catalog.fits glob above
    # never re-globs it.  Result is identical to rebuilding every time.
    #
    # Freshness is keyed on the per-exposure catalogs (mtime + count), the dedup
    # radius, the dedup algorithm AND the FRAME STATE (SATFRMSG).  The frame term
    # is what makes the sky positions durable: everything else is a property of
    # the satstar catalogs, which a frame regeneration or re-alignment does not
    # touch, so without it the cache goes stale again the next time the offsets
    # table is corrected (issue #193).  It is also keyed on WHICH per-exposure
    # catalogs were read (SATPHSEL, the one-phase-per-exposure selection above):
    # a cache written before that selection pooled every phase, and a phase-m4
    # merge must not be served a cache built from the m7 catalogs.
    cache = consolidated_satstar_cache_path(basepath, filtername, obs_scope)
    try:
        newest_src = max(os.path.getmtime(fn) for fn in fallback)
        if os.path.exists(cache) and os.path.getmtime(cache) >= newest_src:
            cached = Table.read(cache)
            # mtime freshness alone is NOT sufficient: a phase merge can run
            # before later phases' per-exposure satstar catalogs exist, building
            # a cache from FEWER files whose mtime still passes this check on a
            # later read.  That silently dropped saturated stars from the W51
            # F480M catalog (cache of ~1500 vs the full ~27000).  Also require
            # the cache to have been built from the same NUMBER of per-exposure
            # catalogs; rebuild when more have appeared.
            _rcur = float(_satstar_dedup_radius().to(u.arcsec).value)
            # 0.15 here is FROZEN HISTORY, not the live default: caches written
            # before the SATDDUPR meta key existed were all built at the
            # then-default 0.15", so that is the radius they must be validated
            # against.  Do NOT replace with _satstar_dedup_radius() -- that
            # would auto-validate legacy caches against whatever the current
            # setting happens to be.
            _rcache = float(cached.meta.get('SATDDUPR', 0.15))
            # ...and on the FRAME STATE.  Every term above is a property of the
            # satstar catalogs, and a frame can move without any of them moving:
            # correcting the offsets table and regenerating the working copy from
            # _cal rewrites the exposure and leaves the satstar catalogs alone, so
            # the consolidated cache would keep serving the pre-correction sky.
            # That is the per-exposure staleness this cache is built from, one
            # level up -- see satstar_frame_state_signature.
            _fsig = satstar_frame_state_signature(fallback)
            if (int(cached.meta.get('NSATSRC', -1)) == len(fallback)
                    and str(cached.meta.get('SATOBSSC', '')) == obs_scope
                    and abs(_rcache - _rcur) < 1e-6
                    and str(cached.meta.get('SATDDALG', '')) == _satstar_dedup_alg_tag()
                    and str(cached.meta.get('SATFRMSG', '')) == _fsig
                    and str(cached.meta.get('SATPHSEL', '')) == _phase_sig):
                print(f"Using consolidated satstar catalog {cache} "
                      f"(cache fresh vs {len(fallback)} per-exposure catalogs, "
                      f"dedup radius {_rcur}\", alg {_satstar_dedup_alg_tag()}, "
                      f"frame state {_fsig}, phase selection {_phase_sig})")
                print(satstar_zf_summary(cached))
                return _ensure_satstar_aperture_photometry(
                    cached, filtername, target, basepath, cache_path=cache)
            if str(cached.meta.get('SATPHSEL', '')) != _phase_sig:
                print(f"Rebuilding satstar cache {cache}: built from a different "
                      f"set of per-exposure catalogs -- phase selection "
                      f"{cached.meta.get('SATPHSEL', 'unrecorded (every phase pooled)')!r}"
                      f" -> {_phase_sig!r}")
            if str(cached.meta.get('SATDDALG', '')) != _satstar_dedup_alg_tag():
                print(f"Rebuilding satstar cache {cache}: dedup algorithm changed "
                      f"{cached.meta.get('SATDDALG', 'legacy')!r} -> {_satstar_dedup_alg_tag()!r}")
            if abs(_rcache - _rcur) >= 1e-6:
                print(f"Rebuilding satstar cache {cache}: dedup radius changed "
                      f"{_rcache}\" -> {_rcur}\"")
            if str(cached.meta.get('SATFRMSG', '')) != _fsig:
                print(f"Rebuilding satstar cache {cache}: the exposures moved "
                      f"under it -- frame state "
                      f"{cached.meta.get('SATFRMSG', 'unrecorded')!r} -> {_fsig!r} "
                      f"(a regenerated or re-aligned frame changes no satstar "
                      f"catalog mtime; issue #193)")
            if int(cached.meta.get('NSATSRC', -1)) != len(fallback):
                print(f"Rebuilding satstar cache {cache}: built from "
                      f"{cached.meta.get('NSATSRC', 'unknown')} per-exposure "
                      f"catalogs but {len(fallback)} now exist")
    except OSError:
        pass  # stat/read failure -> rebuild from per-exposure catalogs below

    print(f"Building consolidated satstar catalog for {filtername} from "
          f"{len(fallback)} per-exposure catalogs")
    # Snapshot the frame state BEFORE reading, not after: if an exposure is
    # rewritten while this build runs, the recorded signature is the pre-change
    # one, so the next read rebuilds rather than trusting a half-old cache.
    _frame_sig = satstar_frame_state_signature(fallback)
    _wcs_cache = {}
    sat_tables = [_read_satstar_catalog_on_current_frame(fn, _wcs_cache)
                  for fn in fallback]
    del _wcs_cache
    # One pixel area for every exposure's fit, BEFORE the per-exposure median of
    # _dedup_satstar_catalog: a median over detectors in native-pixel units mixes
    # areas that differ by up to 4 % (#1238).  Same constant as the per-filter
    # merge's PIXAREF, so replace_saturated converts both with one area.
    _sat_area_ref = apply_satstar_frame_pixel_area(
        sat_tables, [frame_path_for_satstar_catalog(fn) for fn in fallback],
        filtername)
    combined = table.vstack(sat_tables, metadata_conflicts='silent')
    if obs_scope:
        # Footprint guard (#925): a scoped observation's catalog never carries
        # a row outside the union of its own exposures.  Applied BEFORE dedup
        # so a foreign row can never become a kept representative.  Raises
        # SatstarFootprintError if the footprint cannot be built.
        _infp = satstar_in_observation_footprint(combined['skycoord_fit'], fallback)
        if (~_infp).any():
            print(f"load_satstar_catalog: footprint guard dropped "
                  f"{int((~_infp).sum())} of {len(combined)} {filtername} "
                  f"satstar row(s) outside the {obs_scope} exposures "
                  f"(margin {SATSTAR_FOOTPRINT_MARGIN_ARCSEC}\")", flush=True)
        combined = combined[_infp]
    # The fallback globs the PER-EXPOSURE satstar catalogs, so the same physical
    # saturated star appears once per frame it was fit in.  Without dedup,
    # replace_saturated() add_row()s each copy -> the merged catalog gets N
    # duplicate rows at one position (sickle cutouts showed a star 3-8x), and
    # the merged-cat residual subtracts it N times.  Collapse to one row per
    # physical star (keep the brightest as representative).
    # Pooled wing-calibration fallback (Phase B1): rows whose per-frame
    # self-cal was skipped (ratio exactly 1.0) get the cross-frame pooled
    # C(r).  Applied to every PER-EXPOSURE row, before the dedup: a star's
    # exposures can mix per-frame-calibrated and skipped frames (GC F410M
    # skips 43 of 48), and the dedup's representative and its median over
    # exposures (_adopt_ensemble_flux) need every member in the calibrated
    # state.  Applied after the dedup it keyed on the representative alone,
    # so a skipped representative divided already-calibrated members a second
    # time and a calibrated one left skipped members raw.  Called once: a
    # second call resets wingcal_pooled.  Pre-cache, so the cache holds
    # calibrated fluxes with wingcal_pooled provenance.
    combined = apply_pooled_wingcal(combined, filtername, basepath=basepath,
                                    phase=phase, proposal_id=proposal_id,
                                    field=field)
    deduped = _dedup_satstar_catalog(combined, target=target)
    # Aperture photometry from the i2d mosaic (added by default; see
    # _ensure_satstar_aperture_photometry).  Done pre-cache so the cache holds
    # the aperture columns; cache_path=None here (the cache is written below).
    deduped = _ensure_satstar_aperture_photometry(
        deduped, filtername, target, basepath, cache_path=None)
    # The per-exposure ids restart at 1 in every catalog and collide after the
    # vstack and dedup; the consolidated table gets its own running index.
    # The per-exposure provenance is in the exposure-key and iteration columns.
    deduped = finalize_satstar_columns(deduped)
    deduped['id'] = np.arange(1, len(deduped) + 1, dtype=np.int32)
    print(satstar_zf_summary(deduped))
    # record how many per-exposure catalogs this cache was built from, so a
    # later read can detect (and rebuild) when more have since appeared.
    deduped.meta['NSATSRC'] = len(fallback)
    deduped.meta['SATDDUPR'] = float(_satstar_dedup_radius().to(u.arcsec).value)
    deduped.meta['SATDDALG'] = _satstar_dedup_alg_tag()
    if _sat_area_ref is not None:
        deduped.meta[PIXAREF_KEY] = float(_sat_area_ref * DEG2_PER_SR)
    # ...and the state of the frames those positions were re-projected onto, so
    # the next read rebuilds when a frame has since moved (issue #193).
    deduped.meta['SATFRMSG'] = _frame_sig
    # ...and which per-exposure catalogs (one phase per exposure) it was built
    # from, so a cache from a different selection -- or from the pre-selection
    # pooled read, which carries no key -- is rebuilt.
    deduped.meta['SATPHSEL'] = _phase_sig
    # ...and which pooled C(r) table its fluxes were divided by.  NOT part of
    # the freshness check above: a cache keeps serving the calibration it was
    # built with when the shared pooled table is later rebuilt, and these keys
    # (with the frozen copy they name) say exactly which one that is.
    for _k in WINGCAL_PROVENANCE_KEYS:
        if _k in combined.meta:
            deduped.meta[_k] = combined.meta[_k]
    if obs_scope:
        # Only scoped caches carry the key, so an unscoped cache is written
        # exactly as before; a scoped read requires it to match.
        deduped.meta['SATOBSSC'] = obs_scope
    try:
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        # write to a temp sibling + atomic rename so a concurrent reader never
        # sees a half-written cache
        tmp = f'{cache}.tmp{os.getpid()}'
        deduped.write(tmp, overwrite=True, format='fits')
        os.replace(tmp, cache)
        print(f"Wrote consolidated satstar catalog {cache} (n={len(deduped)})")
    except OSError as ex:
        print(f"Could not write consolidated satstar cache {cache}: {ex}")
    return deduped


# Bump when _dedup_satstar_catalog's algorithm changes so the consolidated
# satstar cache (keyed by NSATSRC + SATDDUPR) rebuilds instead of silently
# serving results from the previous algorithm.  'fp2' = footprint-scaled merge
# = footprint-scaled flux-consistent merge (default); opt-in component-anchor
# merge (SATSTAR_FP_USE_ANCHOR) and big-footprint reject (SATSTAR_FP_REJECT).
_SATSTAR_DEDUP_ALG = 'fp9'  # fp9: zf_fit_frac column (#681)
#                              fp8: per-exposure fluxes on one pixel area, PIXAREF in meta (#1238)
#                              fp7: x_fit/y_fit detector pixels, unique id (#949)
#                              fp6: flux_fit = per-exposure median (SATSTAR_FLUX_STAT)
#                              fp5: per-exposure ensemble statistics on the kept row (#925)
#                              fp4: sky columns re-projected onto the current GWCS (#193)


def _satstar_dedup_alg_tag():
    """Cache key for the consolidated catalog: the algorithm version plus
    the flux statistic, so toggling ``SATSTAR_FLUX_STAT`` rebuilds the cache
    instead of serving the other statistic's fluxes."""
    stat = _satstar_flux_statistic()
    return _SATSTAR_DEDUP_ALG if stat == 'median' else f'{_SATSTAR_DEDUP_ALG}-{stat}'


# Second-chance radius for matching a fitted satstar to its daophot row in
# replace_saturated (mutual-nearest only; see the second-pass block there).
# Satstar positions scatter ~0.08-0.15" from the true position, so the tight
# per-filter radii miss many pairings.
#
# The radius is SATSTAR_REPLACE_RADIUS_FWHM (default 1.5) times the band's
# PSF FWHM, capped at 0.5".  The fixed 0.5" used before spans 3 (F480M) to
# 17 (F070W) FWHM in the NIRCam bands, and a satstar with no daophot row of
# its own then paired with its nearest NEIGHBOUR star and overwrote it,
# erasing a real star from the catalog (superdense reference cutout, F212N,
# m3-m7 over 11 seeds: 754 second-pass pairings beyond 0.15", every one with
# a seed flux < 1/3 of the satstar flux).  Pairings with the star's own
# clipped row sit at <= 1.5 FWHM for 95-100% of rows in the short-wave bands
# and 80-89% in the long-wave bands of the production m4 catalogs checked
# (brick, sgrb2, sgra, arches; lowest brick F405N, 4 of 5, and brick F356W,
# 332 of 377; see docs/evidence/satstar_replace_radius).  A satstar left
# unpaired is appended as its own row, as before, so an own row beyond the
# radius stays in the catalog next to it.  The 0.5" cap keeps the old radius
# where 1.5 FWHM is wider (MIRI F1130W and redder).
#
# Env SATSTAR_REPLACE_RADIUS_ARCSEC overrides with a fixed radius in arcsec
# (0.5 restores the old behaviour; 0 disables the second pass).  Both
# variables are read at CALL time, so setting them after import works.
_SATSTAR_REPLACE_RADIUS_CAP_ARCSEC = 0.5


def _satstar_replace_radius_fwhm():
    """``SATSTAR_REPLACE_RADIUS_FWHM``: the second-pass radius in units of
    the band's PSF FWHM.  Unset or blank gives 1.5; a value that is not a
    finite number > 0 raises ``ValueError`` (use
    ``SATSTAR_REPLACE_RADIUS_ARCSEC=0`` to disable the second pass)."""
    raw = os.environ.get('SATSTAR_REPLACE_RADIUS_FWHM', '')
    if not raw.strip():
        return 1.5
    try:
        val = float(raw)
    except ValueError:
        val = np.nan
    if not (np.isfinite(val) and val > 0):
        raise ValueError(f"SATSTAR_REPLACE_RADIUS_FWHM={raw!r}: "
                         f"expected a finite number > 0")
    return val


def _satstar_replace_radius(filtername=None, basepath=None):
    """The second-pass pairing radius for ``filtername`` (a Quantity), or
    None when the second pass is disabled.  ``basepath`` is the field tree
    whose ``reduction/fwhm_table.ecsv`` takes precedence over the packaged
    table.  A band missing from the table, or no ``filtername``, gets the
    0.5" cap."""
    _env = os.environ.get('SATSTAR_REPLACE_RADIUS_ARCSEC')
    if _env is not None:
        try:
            val = float(_env)
        except ValueError:
            val = _SATSTAR_REPLACE_RADIUS_CAP_ARCSEC
        return (val * u.arcsec) if val > 0 else None
    cap = _SATSTAR_REPLACE_RADIUS_CAP_ARCSEC
    fwhm = _band_fwhm_arcsec(filtername, basepath)
    if fwhm is None:
        return cap * u.arcsec
    return min(cap, _satstar_replace_radius_fwhm() * fwhm) * u.arcsec


def _satstar_dedup_radius():
    """Consolidation dedup radius for per-frame satstar fits.  Default 0.15";
    override with env SATSTAR_DEDUP_ARCSEC.  A saturated star's per-frame fit
    position scatters WIDELY across exposures (the core is NaN-masked; centroid +
    flux come from the wings/DQ region and are unstable -- W51 F480M measured
    ~0.5-0.65" scatter, flux swinging 2.5x for ONE star).  At 0.15" that leaves
    5-8 duplicate rows per star, which replace_saturated() subtracts N times ->
    an over-subtraction ring whose residual spawns ~11 spurious daophot "stars"
    around every bright saturated star.  A larger radius (~0.5") collapses the
    per-frame scatter; distinct saturated stars that close already merge into one
    DQ-connected component per frame, so they are not split to begin with.
    """
    return float(os.environ.get('SATSTAR_DEDUP_ARCSEC', 0.15)) * u.arcsec


def _wingcal_phase_token(phase):
    """Phase token of a pooled wing-calibration table built for one phase.

    The first phase (``m1``/``m2``/``m12``, rank 2) is named ``m12`` like its
    per-exposure products; a label that names no phase gives ``''``.
    """
    rank = satstar_phase_rank(phase)
    if rank is None:
        return ''
    return 'm12' if rank == 2 else f'm{rank}'


def pooled_wingcal_path(basepath, filtername, phase=None):
    """Where the pooled C(r) table for ``filtername`` (and ``phase``) lives.

    One file per phase, so merges of different observations running at
    different phases on a shared tree do not overwrite each other's table.
    ``phase`` that names no phase keeps the historical name.
    """
    tok = _wingcal_phase_token(phase)
    suffix = f'_{tok}' if tok else ''
    return f'{basepath}/catalogs/{filtername.lower()}_pooled_wingcal{suffix}.ecsv'


def select_wingcal_calibrator_files(filtername, basepath, phase=None):
    """The per-exposure ``*_m<N>_wingcal_calibrators.fits`` a pool reads.

    One phase per exposure (#983), by the rule ``load_satstar_catalog`` uses
    for the satstar catalogs: ``phase``'s file, else the exposure's latest
    earlier one, never a later one.  Every observation on the tree is read (a
    band's calibrators share its PSF grid).  Files without a phase token are
    left out, as the satstar readers leave them out.

    The pool is deliberately variant-agnostic (#1194): the C(r) table is per
    band and shared by every observation and frame variant, so it cannot follow
    one merge's ``frame_variants``, and the wing profile does not depend on
    which frame's WCS the merge reads.  A same-phase tie between variants is
    settled by file time and flagged in the report.

    After the phase rule, only files of the current measurement method are
    pooled (:func:`~jwst_gc_pipeline.photometry.wingcal.split_calibrators_by_method`,
    read from each file's ``WCMETHOD`` header key).  The phase rule goes by
    the phase token alone, so on a tree that is being regenerated an
    exposure's ``_m7_`` file can still be the previous run's: a fan-out that
    has not reached the frame yet, or (before every frame wrote a file) a
    rerun that measured no calibrator there.  Such a file is left out rather
    than replaced by an earlier phase's.  An unreadable file is left out with
    a warning.

    Returns ``(files, report)`` as
    :func:`~jwst_gc_pipeline.photometry.satstar_phase_selection.select_satstar_phase_files`,
    with ``report['method']`` the method split.
    """
    _tok = re.compile(r'_m\d+_wingcal_calibrators\.fits$')
    files = [f for f in sorted(glob.glob(
        f'{basepath}/{filtername.upper()}/pipeline/*_wingcal_calibrators.fits'))
        if _tok.search(os.path.basename(f))]
    files, report = select_satstar_phase_files(files, phase=phase)
    methods = {}
    unreadable = []
    for f in files:
        try:
            methods[f] = fits.getheader(f, 1).get(WINGCAL_METHOD_KEY)
        except (OSError, IndexError) as err:
            print(f"WARNING: unreadable wingcal-calibrator file {f}: {err}; "
                  f"left out of the pool", flush=True)
            unreadable.append(f)
    kept, split = split_calibrators_by_method(methods)
    split['unreadable'] = unreadable
    report['method'] = split
    left_out = len(files) - len(kept)
    if left_out:
        print(f"select_wingcal_calibrator_files: {filtername}: pooling "
              f"{len(kept)} file(s) of method {wingcal_method_signature()!r}"
              f"{' (none written yet: the unstamped files)' if split['legacy_used'] else ''}; "
              f"left out {len(split['other'])} of another method, "
              f"{0 if split['legacy_used'] else len(split['legacy'])} unstamped "
              f"(written before {WINGCAL_METHOD_KEY}) and {len(unreadable)} "
              f"unreadable", flush=True)
    return kept, report


def build_pooled_wingcal(filtername, basepath='/blue/adamginsburg/adamginsburg/jwst/brick/',
                         write=True, phase=None, files=None, report=None):
    """Pool per-frame wing-selfcal calibrator measurements into a per-band
    C(r) table (Phase B1).

    GC LW frames essentially never reach the 8 isolated calibrators the
    per-frame self-calibration requires (F405N 48/48 frames skipped, F410M
    43/48), so their satstar fluxes carried the raw STPSF wing deficit
    (wingcal_ratio == 1.0).  The per-frame measurements (persisted even when
    sub-threshold, *_wingcal_calibrators.fits) are pooled here across all
    frames of a band: per rmask bucket, the inverse-variance mean of the
    per-frame medians with its standard error ``ratio_se``
    (:func:`~jwst_gc_pipeline.photometry.wingcal.pool_bucket`; #1041 -- the
    old n-weighted mean had no error, and buckets of 2-30 stars reached
    C = 12-20).  Same PSF grid within a band+detector, so the
    per-frame-vs-static objection (H9, epoch-specific grid defects) does not
    apply within the pool.

    Each exposure contributes ONE phase's calibrator file
    (:func:`select_wingcal_calibrator_files`).  The table records the
    selection's signature (``WCALSEL``) so :func:`load_pooled_wingcal` can
    tell when it was built from a different set of files.  ``files``
    overrides the selection (the caller has already made it).
    """
    if files is None:
        files, report = select_wingcal_calibrator_files(
            filtername, basepath, phase=phase)
        print(f"build_pooled_wingcal: {filtername}: "
              f"{format_phase_report(report, what='wingcal-calibrator')}",
              flush=True)
    if not files:
        return None
    rows = []
    methods, psfmodels = set(), {}
    n_empty, n_unread = 0, 0
    for f in files:
        try:
            # format='fits': a file that is not FITS raises OSError here, not
            # the registry's "format could not be identified" error.
            tt = Table.read(f, format='fits')
        except (OSError, ValueError) as err:
            print(f"WARNING: unreadable wingcal-calibrator file {f}: {err}")
            n_unread += 1
            continue
        methods.add(str(tt.meta.get(WINGCAL_METHOD_KEY, 'unstamped')))
        if not len(tt):
            n_empty += 1
        if len(tt):
            _pm = str(tt.meta.get('PSFMODEL', 'unrecorded'))
            psfmodels[_pm] = psfmodels.get(_pm, 0) + 1
        has_mad = 'ratio_madstd' in tt.colnames
        for row in tt:
            rows.append((int(row['rmask_px']), float(row['ratio_median']),
                         int(row['n_stars']),
                         float(row['ratio_madstd']) if has_mad else np.nan))
    if not rows:
        return None
    rs = sorted({r for r, _, _, _ in rows})
    _r, _v, _n, _s = np.array(rows, dtype=float).T
    rel_floor = wingcal_rel_floor(_r, _v, _s, _n)
    out_rows = []
    for r in rs:
        vals = np.array([(v, n, s) for rr, v, n, s in rows if rr == r])
        ratio, ratio_se = wingcal_pool_bucket(vals[:, 0], vals[:, 1],
                                              vals[:, 2], rel_floor=rel_floor)
        out_rows.append((r, ratio, ratio_se, int(vals[:, 1].sum()), len(vals)))
    pooled = Table(rows=out_rows,
                   names=['rmask_px', 'ratio', 'ratio_se', 'n_stars_total',
                          'n_frames'])
    pooled.meta['band'] = filtername.lower()
    pooled.meta['WCALSEL'] = satstar_phase_selection_signature(files)
    # How the pooled files were measured, and with which PSF model: a C(r)
    # measured with one PSF grid is wrong for fluxes fitted with another
    # (STPSF vs STPSF+EPSFCORE differ by ~0.07 at r = 3-6 px in F480M).
    pooled.meta[WINGCAL_METHOD_KEY] = ','.join(sorted(methods))
    pooled.meta['WCPSFMOD'] = ','.join(f'{k}:{v}' for k, v in sorted(psfmodels.items()))
    if len(psfmodels) > 1:
        print(f"WARNING: build_pooled_wingcal: {filtername}: the pooled "
              f"calibrator files were fitted with different PSF models "
              f"({pooled.meta['WCPSFMOD']}); the C(r) mixes them", flush=True)
    pooled.meta['WCALPHS'] = _wingcal_phase_token(phase)
    pooled.meta['NWCALSRC'] = len(files)
    # What the selection left out, so a partial refit that narrows the pool
    # is visible in the table: files of another method, unstamped files left
    # out beside stamped ones, unreadable files, and the pooled files that
    # held no bucket (frames that measured no calibrator).
    _split = (report or {}).get('method', {})
    pooled.meta['WCNOTHER'] = len(_split.get('other', ()))
    pooled.meta['WCNLEGCY'] = (0 if _split.get('legacy_used', True)
                               else len(_split.get('legacy', ())))
    pooled.meta['WCNUNRD'] = len(_split.get('unreadable', ())) + n_unread
    pooled.meta['WCNEMPTY'] = n_empty
    if write:
        outfn = pooled_wingcal_path(basepath, filtername, phase)
        try:
            os.makedirs(os.path.dirname(outfn), exist_ok=True)
            # temp sibling + atomic rename: merges of several observations
            # share this file and may rebuild it concurrently.
            tmp = f'{outfn}.tmp{os.getpid()}'
            pooled.write(tmp, format='ascii.ecsv', overwrite=True)
            os.replace(tmp, outfn)
            print(f"build_pooled_wingcal: {filtername} pooled C(r) from "
                  f"{len(files)} frame file(s) -> {outfn}")
        except OSError as err:
            print(f"Could not write pooled wingcal table {outfn}: {err}")
    return pooled


def load_pinned_pooled_wingcal(pin_dir, pooled_fn, filtername):
    """The pooled C(r) table pinned in ``pin_dir`` for the table ``pooled_fn``.

    ``pooled_fn`` is the shared table's path (:func:`pooled_wingcal_path`);
    the pinned file has the same basename.  Read as written: no calibrator
    file is selected or pooled, and the shared table is neither read nor
    rewritten.  A missing file raises: falling back to pooling would apply a
    C(r) the run was set up not to apply, with nothing in the log but the
    usual pooling lines.
    """
    fn = os.path.join(pin_dir, os.path.basename(pooled_fn))
    if not os.path.isfile(fn):
        raise FileNotFoundError(
            f"{WINGCAL_POOLED_DIR_ENV}={pin_dir}: no pinned {filtername} table "
            f"{os.path.basename(pooled_fn)} in it.  A pinned run does not fall "
            f"back to pooling: put this phase's table in the folder, or unset "
            f"{WINGCAL_POOLED_DIR_ENV} to pool the calibrator files.")
    pooled = Table.read(fn, format='ascii.ecsv')
    with open(fn, 'rb') as fh:
        sha = hashlib.sha256(fh.read()).hexdigest()
    print(f"load_pooled_wingcal: {filtername}: pinned table {fn} "
          f"(sha256 {sha[:12]}, {WINGCAL_POOLED_DIR_ENV}); calibrator files "
          f"not pooled, shared table {pooled_fn} not read or rewritten",
          flush=True)
    return pooled


def load_pooled_wingcal(filtername, basepath, phase=None):
    """The pooled C(r) table, rebuilt when its inputs changed.

    The table on disk is reused only when it was built from exactly the
    calibrator files the current selection picks (``WCALSEL``) and is at
    least as new as each of them.  Before #983 the table was written once and
    never rebuilt, so it kept whatever phases and code version first built it;
    a table with no ``WCALSEL`` (written before this check) is rebuilt.  A
    refit with changed satstar code rewrites the calibrator files, and their
    newer mtimes trigger the rebuild.  A table with no ``ratio_se`` column
    (written before #1041) is rebuilt too.

    With no calibrator file on the tree at all (per-frame products cleaned
    up), a table already on disk is used as written.  When calibrator files
    exist but the selection leaves every one out (another method, or
    unreadable), or every pooled file is empty, there is no table: an older
    one on disk was built from files the current run does not accept.

    With ``SATSTAR_WINGCAL_POOLED_DIR`` set, none of the above: the table
    for this band and phase is read from that folder as written
    (:func:`load_pinned_pooled_wingcal`).
    """
    pooled_fn = pooled_wingcal_path(basepath, filtername, phase)
    pin_dir = pinned_pooled_dir()
    if pin_dir:
        return load_pinned_pooled_wingcal(pin_dir, pooled_fn, filtername)
    files, report = select_wingcal_calibrator_files(filtername, basepath,
                                                    phase=phase)
    if not files:
        _split = report.get('method', {})
        _n_other = len(_split.get('other', ()))
        _n_unrd = len(_split.get('unreadable', ()))
        if _n_other or _n_unrd:
            print(f"load_pooled_wingcal: every {filtername} calibrator file "
                  f"was left out ({_n_other} of another method, {_n_unrd} "
                  f"unreadable); no pooled table, and the older table "
                  f"{pooled_fn} is not reused", flush=True)
            return None
        # No calibrator file to rebuild from (a tree whose per-frame products
        # were cleaned up): a table already on disk is all there is.
        if os.path.exists(pooled_fn):
            print(f"load_pooled_wingcal: no {filtername} calibrator files; "
                  f"using the existing table {pooled_fn} as written")
            return Table.read(pooled_fn, format='ascii.ecsv')
        return None
    sig = satstar_phase_selection_signature(files)
    try:
        if os.path.exists(pooled_fn):
            newest = max(os.path.getmtime(f) for f in files)
            if os.path.getmtime(pooled_fn) >= newest:
                pooled = Table.read(pooled_fn, format='ascii.ecsv')
                if 'ratio_se' not in pooled.colnames:
                    print(f"Rebuilding pooled wingcal {pooled_fn}: no "
                          f"ratio_se column (written before #1041)")
                elif str(pooled.meta.get('WCALSEL', '')) == sig:
                    return pooled
                else:
                    print(f"Rebuilding pooled wingcal {pooled_fn}: built from a "
                          f"different set of calibrator files "
                          f"({pooled.meta.get('WCALSEL', 'unrecorded')!r} -> {sig!r})")
            else:
                print(f"Rebuilding pooled wingcal {pooled_fn}: a calibrator "
                      f"file is newer than the table")
    except OSError as err:
        print(f"Rebuilding pooled wingcal {pooled_fn}: {err}")
    print(f"build_pooled_wingcal: {filtername}: "
          f"{format_phase_report(report, what='wingcal-calibrator')}", flush=True)
    return build_pooled_wingcal(filtername, basepath=basepath, write=True,
                                phase=phase, files=files, report=report)


#: Header keys that record which pooled C(r) table a catalog's satstar fluxes
#: were divided by.  ``apply_pooled_wingcal`` sets them on the satstar table,
#: the consolidated cache stores them, and ``replace_saturated`` copies them
#: onto the merged catalog.  The cross-band merge prefixes each per-band key
#: with the band and keeps its first four characters (``212WCSH``), so the
#: first four characters of every key here must differ.
#:
#: ``WCSHA``: sha256 of the frozen copy's bytes (``sha256sum`` of the file
#: named by ``WCTABLE`` reproduces it); ``'none'`` when no row was divided by
#: a pooled table.  ``WCTABLE``: basename of the frozen copy, in
#: :data:`WINGCAL_APPLIED_SUBDIR` under ``{basepath}/catalogs``.  ``WCNAPP``:
#: number of satstar rows the pooled table was applied to.  ``WCSEL``: the
#: calibrator-file selection the table was built from (its ``WCALSEL``).
#: ``WCMAXSE``: the ``ratio_se`` gate in force.  ``replace_saturated`` adds
#: ``WCROWSRC`` (:func:`_copy_wingcal_provenance`), and writes ``WCSHA =
#: 'unrecorded'`` for a satstar table that predates these keys.
WINGCAL_PROVENANCE_KEYS = ('WCSHA', 'WCTABLE', 'WCNAPP', 'WCSEL', 'WCMAXSE',
                           'WCHOLDR')

#: Frozen copies of applied pooled C(r) tables live here, under
#: ``{basepath}/catalogs``.  A subdirectory, so no ``catalogs/*`` glob sees them.
WINGCAL_APPLIED_SUBDIR = 'wingcal_applied'


def _wingcal_obs_label(proposal_id, field):
    """``'_jw10678_o063'`` style label for a frozen pooled-table copy.

    Only a label: the copy is content-addressed (its name ends in the sha256),
    so two observations that apply the same table write identical files.
    """
    parts = []
    if proposal_id not in (None, ''):
        try:
            parts.append(jw_prefix(proposal_id))
        except ValueError:
            # Not a JWST proposal number: a sanitised label, without the
            # 'jw' prefix that only jw_prefix may write.
            parts.append(re.sub(r'[^0-9A-Za-z]', '', str(proposal_id)))
    if field not in (None, ''):
        try:
            parts.append(f'o{observation_field_token(field)}')
        except ObservationFieldError:
            parts.append(re.sub(r'[^0-9A-Za-z]', '', str(field)))
    parts = [p for p in parts if p]
    return ('_' + '_'.join(parts)) if parts else ''


def freeze_pooled_wingcal(pooled, filtername, basepath, phase=None,
                          proposal_id=None, field=None):
    """Write an immutable copy of the pooled C(r) table that is being applied.

    Written to ``{basepath}/catalogs/wingcal_applied/{band}_pooled_wingcal
    [_<phase>][_jw<prop>_o<obs>]_<sha256[:12]>.ecsv``.
    The shared per-band table is rebuilt whenever the calibrator files change,
    so after a later observation's run it no longer holds the C(r) an earlier
    catalog was calibrated with.  The frozen copy does: it is named by the
    sha256 of its own bytes and is never rewritten (an existing file of that
    name already holds those bytes).

    Returns ``(sha256_hex, basename)``.  ``basename`` is ``''`` when the copy
    could not be written (a read-only tree); the hash is still returned, as it
    is computed from the serialised table, not from the file.
    """
    buf = io.StringIO()
    pooled.write(buf, format='ascii.ecsv')
    data = buf.getvalue().encode('utf-8')
    sha = hashlib.sha256(data).hexdigest()
    tok = _wingcal_phase_token(phase)
    name = (f'{filtername.lower()}_pooled_wingcal{"_" + tok if tok else ""}'
            f'{_wingcal_obs_label(proposal_id, field)}_{sha[:12]}.ecsv')
    outdir = os.path.join(f'{basepath}/catalogs', WINGCAL_APPLIED_SUBDIR)
    outfn = os.path.join(outdir, name)
    if os.path.exists(outfn):
        return sha, name
    try:
        os.makedirs(outdir, exist_ok=True)
        tmp = f'{outfn}.tmp{os.getpid()}'
        with open(tmp, 'wb') as fh:
            fh.write(data)
        os.replace(tmp, outfn)
        print(f"freeze_pooled_wingcal: {filtername}: applied C(r) table "
              f"frozen as {outfn}", flush=True)
    except OSError as err:
        print(f"WARNING: could not write the frozen pooled wingcal table "
              f"{outfn}: {err}", flush=True)
        return sha, ''
    return sha, name


def _set_wingcal_provenance(satstar_cat, sha='none', table='', n_applied=0,
                            selection='', max_se=None, hold_r=None):
    """Stamp :data:`WINGCAL_PROVENANCE_KEYS` on ``satstar_cat.meta``."""
    satstar_cat.meta['WCSHA'] = sha
    satstar_cat.meta['WCTABLE'] = table
    satstar_cat.meta['WCNAPP'] = int(n_applied)
    satstar_cat.meta['WCSEL'] = selection
    satstar_cat.meta['WCMAXSE'] = float(wingcal_max_se() if max_se is None
                                        else max_se)
    # the largest bucket radius applied (0: every bucket), wingcal.HOLD_ENV
    satstar_cat.meta['WCHOLDR'] = float(hold_r or 0.0)


def apply_pooled_wingcal(satstar_cat, filtername,
                         basepath='/blue/adamginsburg/adamginsburg/jwst/brick/',
                         phase=None, proposal_id=None, field=None):
    """Apply the pooled C(r) to satstar rows whose per-frame self-cal was
    SKIPPED (wingcal_ratio == 1.0 exactly; real per-frame ratios are never
    exactly 1).  Catalog-flux-only, like the per-frame calibration; adds
    wingcal_pooled (bool) and updates wingcal_ratio.  No pooled table and no
    calibrator files -> unchanged.  ``phase`` is the merge's iteration label;
    see :func:`load_pooled_wingcal`.

    Only buckets with ``ratio_se`` <= SATSTAR_WINGCAL_MAX_SE (default 0.05)
    are applied, and C(r) is anchored at C(0) = 1, as in the per-frame
    calibration (#1041).  A table without ``ratio_se`` (a legacy table kept
    because its calibrator files are gone) is applied ungated.

    Provenance: the table's meta gets :data:`WINGCAL_PROVENANCE_KEYS`.  When
    any row is divided by the pooled table, an immutable copy of that table is
    written (:func:`freeze_pooled_wingcal`, labelled with ``proposal_id`` /
    ``field``) and ``WCSHA`` holds the sha256 of its bytes, so a released
    catalog names the exact C(r) its fluxes carry even after the shared
    per-band table has been rebuilt by a later run."""
    if satstar_cat is None:
        return satstar_cat
    hold_r = wingcal_hold_radius(filtername)
    if ('wingcal_ratio' not in satstar_cat.colnames
            or 'wingcal_rmask' not in satstar_cat.colnames):
        _set_wingcal_provenance(satstar_cat, hold_r=hold_r)
        return satstar_cat
    pooled = load_pooled_wingcal(filtername, basepath, phase=phase)
    satstar_cat['wingcal_pooled'] = np.zeros(len(satstar_cat), dtype=bool)
    _set_wingcal_provenance(
        satstar_cat,
        selection=('' if pooled is None
                   else str(pooled.meta.get('WCALSEL', ''))),
        hold_r=hold_r)
    if pooled is None or len(pooled) == 0:
        return satstar_cat
    ratio_now = np.asarray(satstar_cat['wingcal_ratio'], float)
    rmask = np.asarray(satstar_cat['wingcal_rmask'], float)
    need = (ratio_now == 1.0) & np.isfinite(rmask)
    if not need.any():
        return satstar_cat
    rs = np.asarray(pooled['rmask_px'], float)
    vs = np.asarray(pooled['ratio'], float)
    if 'ratio_se' in pooled.colnames:
        use = wingcal_passes_se_gate(np.asarray(pooled['ratio_se'], float),
                                     ratio=vs)
        low = ~use & ~(vs >= WINGCAL_MIN_RATIO)
        for sel, why in ((~use & ~low,
                          f"above the SE gate ({wingcal_max_se():g})"),
                         (low, "below the minimum ratio "
                               f"({WINGCAL_MIN_RATIO:g})")):
            if sel.any():
                print(f"apply_pooled_wingcal: {filtername}: {int(sel.sum())} "
                      f"bucket(s) {why} not applied: "
                      f"r={rs[sel].astype(int).tolist()}")
        rs, vs = rs[use], vs[use]
    else:
        print(f"apply_pooled_wingcal: {filtername}: table has no ratio_se; "
              f"applying it without the SE gate")
    held = ~wingcal_hold_bucket_mask(rs, filtername)
    if held.any():
        print(f"apply_pooled_wingcal: {filtername}: C held at "
              f"r={wingcal_hold_radius(filtername):g} px ({WINGCAL_HOLD_ENV}); "
              f"bucket(s) r={rs[held].astype(int).tolist()} not applied")
        rs, vs = rs[~held], vs[~held]
    if rs.size == 0:
        return satstar_cat
    ratio = interp_wingcal_ratio(rmask[need], rs, vs)
    if 'flux_fit' in satstar_cat.colnames:
        satstar_cat['flux_fit'][need] = (
            np.asarray(satstar_cat['flux_fit'], float)[need] / ratio)
    if 'flux_err' in satstar_cat.colnames:
        satstar_cat['flux_err'][need] = (
            np.asarray(satstar_cat['flux_err'], float)[need] / ratio)
    satstar_cat['wingcal_ratio'][need] = ratio
    satstar_cat['wingcal_pooled'][need] = True
    sha, frozen = freeze_pooled_wingcal(pooled, filtername, basepath,
                                        phase=phase, proposal_id=proposal_id,
                                        field=field)
    _set_wingcal_provenance(satstar_cat, sha=sha, table=frozen,
                            n_applied=int(need.sum()),
                            selection=str(pooled.meta.get('WCALSEL', '')),
                            hold_r=hold_r)
    print(f"apply_pooled_wingcal: {int(need.sum())} satstar row(s) in "
          f"{filtername} calibrated from the pooled C(r) "
          f"(median ratio {np.median(ratio):.3f}; table sha256 {sha[:12]})")
    return satstar_cat


def load_rejected_satstar_catalog(filtername, target='brick',
                                  basepath='/blue/adamginsburg/adamginsburg/jwst/brick/',
                                  proposal_id=None, field=None, phase=None,
                                  frame_variants=None):
    """Table of gate-REJECTED satstar candidates for this band.

    The satstar channel (Phase A2, *_satstar_rejected.fits) records candidates
    that were seeded (DQ / peak / sub-floor) but rejected by the post-fit
    gates; their catalog rows keep clipped daophot photometry (the strip
    'gate-taper' population, individually 0.2-0.4 mag too faint).  The merge
    flags matching rows so color users can exclude them.  Returns None when no
    rejected files exist (pre-A2 products: behavior unchanged).

    ``proposal_id``/``field`` obs-scope the rejected channel exactly as
    :func:`load_satstar_catalog` scopes the accepted one: on a tree shared by
    several observations (:func:`satstar_obs_scope` non-empty: gc-treasury
    tiles, m4's two pointings) only this observation's rejected files are read.
    Without them -- and whenever the observation is not on a shared tree --
    every observation's rejected files for the band are read.

    ``phase`` selects the run the same way :func:`load_satstar_catalog` does:
    each exposure keeps only the rejected file written beside the accepted
    catalog chosen for it (same frame, background token and phase), so a
    stale phase's gate rejections -- whose wing-fit flux the gray-zone clip
    correction in :func:`replace_saturated` can adopt -- no longer reach the
    merge.  An exposure with no accepted catalog keeps its own latest rejected
    phase at or before ``phase``.

    When the NIRCam ``merged_i2d`` primary satstar catalog exists
    (:func:`_primary_satstar_catalog_path`), the accepted channel reads it
    and nothing else, so this reads only its sibling
    ``..._satstar_rejected.fits`` (``None`` when it has none).

    ``frame_variants`` is the set :func:`load_satstar_catalog` takes; it
    chooses the accepted catalogs the rejected files follow.  Like the accepted
    channel, the primary-catalog branch above ignores it.
    """
    # The accepted channel reads the NIRCam merged_i2d primary catalog when it
    # exists; the rejected candidates then come from that same product's
    # rejected file (or there are none), never from per-exposure runs the
    # accepted channel did not read (#983).
    try:
        _primary = _primary_satstar_catalog_path(filtername, target, basepath,
                                                 proposal_id, field)
    except KeyError:
        # A filter the target's registry does not list has no primary product.
        _primary = None
    if _primary is not None:
        _prej = _primary.replace('_satstar_catalog.fits', '_satstar_rejected.fits')
        if not os.path.exists(_prej):
            print(f"load_rejected_satstar_catalog: {filtername}: the accepted "
                  f"channel reads {os.path.basename(_primary)}, which has no "
                  f"rejected file; no gate-rejected candidates", flush=True)
            return None
        tt = Table.read(_prej)
        if not len(tt) or 'skycoord_fit' not in tt.colnames:
            return None
        print(f"load_rejected_satstar_catalog: {len(tt)} gate-rejected "
              f"candidate row(s) for {filtername} from {_prej}")
        return tt
    _all = sorted(glob.glob(
        f'{basepath}/{filtername.upper()}/pipeline/*satstar_rejected.fits'))
    # Observation scoping (#925/#931): a tree shared by several observations
    # holds every observation's rejected files in this one directory, so a
    # scoped merge must keep only its own -- the accepted channel already does
    # this in load_satstar_catalog.  Without it a sibling observation's
    # gate-rejected candidates flag gate-taper on this observation's rows.
    obs_scope = satstar_obs_scope(proposal_id, field)
    if obs_scope:
        _n_pooled = len(_all)
        _all = [f for f in _all
                if satstar_catalog_in_observation(f, proposal_id, obs_scope)]
        print(f"load_rejected_satstar_catalog: scoped to {jw_prefix(proposal_id)}"
              f"{obs_scope}: {len(_all)} of {_n_pooled} rejected file(s) for "
              f"{filtername} belong to this observation", flush=True)
    _tok = re.compile(r'_m\d+_satstar_rejected\.fits$')
    files = [f for f in _all if _tok.search(os.path.basename(f))]
    if files:
        # One phase per exposure, following the accepted channel's choice
        # (see load_satstar_catalog and satstar_phase_selection).
        _acc_tok = re.compile(r'_m\d+_satstar_catalog\.fits$')
        _acc = [f for f in glob.glob(f'{basepath}/{filtername.upper()}/pipeline/'
                                     f'*satstar_catalog.fits')
                if _acc_tok.search(os.path.basename(f))]
        if obs_scope:
            _acc = [f for f in _acc
                    if satstar_catalog_in_observation(f, proposal_id, obs_scope)]
        _chosen, _ = select_satstar_phase_files(
            _acc, phase=phase, frame_variants=frame_variants)
        files, _rej_report = select_rejected_for_catalogs(
            files, _chosen, phase=phase, frame_variants=frame_variants)
        print(f"load_rejected_satstar_catalog: {filtername}: "
              f"{format_phase_report(_rej_report, what='rejected-satstar')}",
              flush=True)
        if not files:
            return None
    # per-frame demo/adhoc tags (e.g. _stripDEMO_) lack the _m<N> token; accept
    # any suffix as long as the file is a sibling of an accepted catalog.
    if not files:
        files = _all
    if not files:
        return None
    parts = []
    part_frames = []
    for f in files:
        try:
            tt = Table.read(f)
        except Exception as err:
            print(f"WARNING: unreadable rejected-satstar file {f}: {err}")
            continue
        if len(tt) and 'skycoord_fit' in tt.colnames:
            parts.append(tt)
            part_frames.append(frame_path_for_satstar_catalog(
                f.replace('_satstar_rejected.fits', '_satstar_catalog.fits')))
    if not parts:
        return None
    # Same per-frame pixel area as the accepted channel (load_satstar_catalog):
    # replace_saturated compares these fluxes with the catalog's, which sit on
    # the PIXAREF scale, and adopts them in the gray-zone clip correction (#1238).
    apply_satstar_frame_pixel_area(parts, part_frames, filtername)
    out = table_vstack(parts, metadata_conflicts='silent')
    print(f"load_rejected_satstar_catalog: {len(out)} gate-rejected candidate "
          f"row(s) for {filtername} from {len(files)} file(s)")
    return out


#: Ensemble columns added to the consolidated satstar catalog by
#: :func:`_attach_satstar_ensemble`.  ``replace_saturated`` maps these onto the
#: merged catalog's own astrometry schema, so keep the two in step.
SATSTAR_ENSEMBLE_COLUMNS = ('n_frames_fit', 'n_meas_fit', 'std_ra_fit',
                            'std_ra_coord_fit', 'std_dec_fit', 'flux_med_fit',
                            'flux_median_fit', 'std_flux_fit')


def _satstar_use_ensemble_position():
    """Adopt the across-exposure mean position for the consolidated row.

    On by default; ``SATSTAR_ENSEMBLE_POSITION=0`` keeps the brightest-frame
    position (the pre-#925 behaviour) for bisecting.
    """
    return bool(int(os.environ.get('SATSTAR_ENSEMBLE_POSITION', 1)))


def _attach_satstar_ensemble(out, tbl, fin_idx, owner, kept_sorted):
    """Summarise each star's per-exposure satstar fits onto its kept row.

    ``_dedup_satstar_catalog`` keeps one row per physical star and drops the
    rest.  The dropped rows are that star measured in the OTHER exposures --
    o132 F480M has a median of 4 per star across 12 exposures, repeating to
    3 mas, and F212N 3 across 48 repeating to 1 mas -- so discarding them threw
    away both a sqrt(N) position improvement and the only scatter estimate the
    bright end of the catalog could ever have.  Issue #925: every substituted
    row in the delivered m8 catalogs carries ``std_ra`` NaN and ``nmatch_good``
    INT32_MIN because nothing upstream ever computed them.

    Two-level reduction: collapse each exposure's rows to one measurement
    first, then average across exposures.  N therefore counts IMAGES, and the
    reported scatter is between images rather than between re-fits of the same
    pixels.  The loader used to pool every pipeline ITERATION of an exposure
    (``_m12``.. ``_m7``, a median of 6 per star); it now reads one per exposure
    (``satstar_phase_selection``), and level 1 keeps N a count of images when
    ``SATSTAR_POOL_PHASES=all`` restores the pooled read.  ``n_meas_fit``
    therefore DROPS when an existing catalog is re-merged: it used to count
    every phase's re-fit of an exposure (5-8 copies of the same pixels) and now
    counts about one measurement per exposure and detector in the chosen phase.
    Compare it across catalog versions only with that in mind.

    Adds ``n_frames_fit``, ``n_meas_fit``, ``std_ra_fit``/``std_dec_fit``
    (degrees, ddof=1, NaN below two exposures), ``flux_med_fit`` (the
    across-exposure mean), ``flux_median_fit`` and ``std_flux_fit``.
    ``flux_fit`` is LEFT ALONE here: this function publishes the ensemble,
    and :func:`_adopt_ensemble_flux` decides which statistic ``flux_fit``
    carries (``SATSTAR_FLUX_STAT``).
    """
    n_out = len(out)
    if n_out == 0:
        return out

    grp_of_local = np.full(len(fin_idx), -1, dtype=np.int64)
    has_owner = owner >= 0
    if has_owner.any():
        # owner is in fin_idx-local space; map keeper -> row number in `out`
        grp_of_local[has_owner] = np.searchsorted(kept_sorted,
                                                  fin_idx[owner[has_owner]])
    member = np.where(grp_of_local >= 0)[0]
    if len(member) == 0:
        return out
    grp = grp_of_local[member]
    orig = fin_idx[member]

    if _SATSTAR_EXPKEY_COL in tbl.colnames:
        expkey = np.asarray(tbl[_SATSTAR_EXPKEY_COL], dtype=str)[orig]
    else:
        # Legacy input with no provenance stamp: every row is its own
        # exposure.  N is then an upper bound, which is why the stamp exists.
        expkey = orig.astype(str)

    coords = tbl['skycoord_fit'][orig]
    ra = np.asarray(coords.ra.deg, dtype=float)
    dec = np.asarray(coords.dec.deg, dtype=float)
    flux = (np.asarray(tbl['flux_fit'], dtype=float)[orig]
            if 'flux_fit' in tbl.colnames else np.full(len(orig), np.nan))
    # POSITION-ONLY rows (sibling-exposure seeds, #925 item 3) are a measurement
    # of WHERE the star is in an exposure that did not see it saturated.  They
    # count toward the position ensemble and are barred from the flux, so the
    # flux reductions below never see them.
    pos_only = (np.asarray(tbl['position_only'], dtype=bool)[orig]
                if 'position_only' in tbl.colnames
                else np.zeros(len(orig), dtype=bool))
    flux = np.where(pos_only, np.nan, flux)

    # ---- level 1: one measurement per (star, exposure) ----
    _, exp_id = np.unique(expkey, return_inverse=True)
    exp_id = np.ravel(exp_id).astype(np.int64)
    # Scalar composite key rather than np.unique(..., axis=1): the axis form's
    # inverse shape has changed across numpy versions, and this is both stable
    # and cheaper.
    _, per_exp = np.unique(grp * (exp_id.max() + 1) + exp_id,
                           return_inverse=True)
    per_exp = np.ravel(per_exp).astype(np.int64)
    n_exp_rows = int(per_exp.max()) + 1
    exp_grp = np.zeros(n_exp_rows, dtype=np.int64)
    exp_grp[per_exp] = grp
    exp_n = np.bincount(per_exp, minlength=n_exp_rows).astype(float)
    exp_ra = np.bincount(per_exp, weights=ra, minlength=n_exp_rows) / exp_n
    exp_dec = np.bincount(per_exp, weights=dec, minlength=n_exp_rows) / exp_n
    _fl_ok = np.isfinite(flux)
    exp_fn = np.bincount(per_exp, weights=_fl_ok.astype(float),
                         minlength=n_exp_rows)
    with np.errstate(invalid='ignore', divide='ignore'):
        exp_flux = np.where(
            exp_fn > 0,
            np.bincount(per_exp, weights=np.where(_fl_ok, flux, 0.0),
                        minlength=n_exp_rows) / np.where(exp_fn > 0, exp_fn, 1.0),
            np.nan)

    # ---- level 2: across exposures ----
    n_frames = np.bincount(exp_grp, minlength=n_out).astype(np.int32)
    n_meas = np.bincount(grp, minlength=n_out).astype(np.int32)
    inv_n = 1.0 / np.maximum(n_frames, 1)
    mean_ra = np.bincount(exp_grp, weights=exp_ra, minlength=n_out) * inv_n
    mean_dec = np.bincount(exp_grp, weights=exp_dec, minlength=n_out) * inv_n
    # ddof=1 sample std, computed as sum of squared deviations about the mean
    # so it never depends on the group ordering
    d_ra = (exp_ra - mean_ra[exp_grp]) * np.cos(np.radians(exp_dec))
    d_dec = exp_dec - mean_dec[exp_grp]
    ss_ra = np.bincount(exp_grp, weights=d_ra**2, minlength=n_out)
    ss_dec = np.bincount(exp_grp, weights=d_dec**2, minlength=n_out)
    with np.errstate(invalid='ignore', divide='ignore'):
        denom = np.where(n_frames > 1, n_frames - 1, np.nan)
        std_ra = np.sqrt(ss_ra / denom)
        std_dec = np.sqrt(ss_dec / denom)

    _ok = np.isfinite(exp_flux)
    n_flux = np.bincount(exp_grp, weights=_ok.astype(float), minlength=n_out)
    with np.errstate(invalid='ignore', divide='ignore'):
        mean_flux = np.where(
            n_flux > 0,
            np.bincount(exp_grp, weights=np.where(_ok, exp_flux, 0.0),
                        minlength=n_out) / np.where(n_flux > 0, n_flux, 1.0),
            np.nan)
        d_flux = np.where(_ok, exp_flux - mean_flux[exp_grp], 0.0)
        std_flux = np.sqrt(np.bincount(exp_grp, weights=d_flux**2,
                                       minlength=n_out)
                           / np.where(n_flux > 1, n_flux - 1, np.nan))

    out['n_frames_fit'] = n_frames
    out['n_meas_fit'] = n_meas
    out['std_ra_fit'] = std_ra
    # SAME QUANTITY, COORDINATE-RA CONVENTION.  ``std_ra_fit`` above is a true
    # angle on the sky (the cos(dec) factor is in d_ra).  The merged catalog's
    # own ``std_ra``, written by combine_singleframe, is the scatter of the RA
    # COORDINATE with no cos(dec) -- see the nanaverage of (arr_ra - avg_ra)**2
    # there.  Writing the on-sky value into that column would make one column
    # hold two conventions, and the seam would fall exactly on the bright/faint
    # boundary this change repairs: at dec -28.9 (cos 0.8755) the same 2.00 mas
    # true scatter reads 2.285 on a daophot row and 2.000 on a satstar row, so a
    # cut at hypot(std_ra, std_dec) <= 3 mas would reject a daophot row and keep
    # a satstar row of identical quality.  So feed ``std_ra`` this
    # coordinate-convention value and keep the on-sky one in ``satstar_std_ra``.
    with np.errstate(invalid='ignore', divide='ignore'):
        _cosd = np.cos(np.radians(mean_dec))
        out['std_ra_coord_fit'] = np.where(np.abs(_cosd) > 1e-12,
                                           std_ra / _cosd, np.nan)
    out['std_dec_fit'] = std_dec
    # ``flux_med_fit`` is the across-exposure MEAN (the name predates the
    # median below and is kept for readers of existing catalogs).
    out['flux_med_fit'] = mean_flux
    out['flux_median_fit'] = _group_median(exp_flux, exp_grp, n_out)
    out['std_flux_fit'] = std_flux
    # exposures that measured a usable FLUX, which is <= n_frames_fit whenever
    # sibling seeds contributed position-only rows
    out['n_frames_flux_fit'] = np.asarray(n_flux, dtype=np.int32)

    # WING CALIBRATION the flux carries.  Each per-exposure row was divided by
    # its own factor (its per-frame self-cal ratio, or the pooled C(r) at its
    # mask radius: apply_pooled_wingcal), so the representative row's
    # ``wingcal_ratio`` describes one exposure, not the median flux above.
    # ``wingcal_ratio_median_fit`` is the median over exposures of the factor,
    # taken over the same flux-carrying exposures as ``flux_median_fit``;
    # ``wingcal_pooled_frac`` is the fraction of those rows whose factor came
    # from the pooled table.  NaN for a star with no flux-carrying row.
    if 'wingcal_ratio' in tbl.colnames:
        _wr = np.asarray(tbl['wingcal_ratio'], dtype=float)[orig]
        _wr_ok = np.isfinite(_wr) & _fl_ok
        _wr_n = np.bincount(per_exp, weights=_wr_ok.astype(float),
                            minlength=n_exp_rows)
        with np.errstate(invalid='ignore', divide='ignore'):
            exp_wr = np.where(
                _wr_n > 0,
                np.bincount(per_exp, weights=np.where(_wr_ok, _wr, 0.0),
                            minlength=n_exp_rows) / np.where(_wr_n > 0, _wr_n, 1.0),
                np.nan)
        out['wingcal_ratio_median_fit'] = _group_median(exp_wr, exp_grp, n_out)
    if 'wingcal_pooled' in tbl.colnames:
        _wp = np.asarray(tbl['wingcal_pooled'], dtype=bool)[orig]
        _n_use = np.bincount(grp, weights=_fl_ok.astype(float), minlength=n_out)
        _n_pool = np.bincount(grp, weights=(_wp & _fl_ok).astype(float),
                              minlength=n_out)
        with np.errstate(invalid='ignore', divide='ignore'):
            out['wingcal_pooled_frac'] = np.where(_n_use > 0, _n_pool / _n_use,
                                                  np.nan)
    # A star EVERY exposure saw as position-only was never seen saturated
    # anywhere in this band, so it has no business in the substitution channel
    # at all; replace_saturated drops these.  Recomputed from the group rather
    # than inherited from the representative row, so it does not depend on the
    # dedup's ordering.
    n_real = np.bincount(grp, weights=(~pos_only).astype(float),
                         minlength=n_out)
    out['position_only'] = n_real < 1

    # ZEROFRAME fit treatment (#681).  ``zf_fit`` stays the representative's
    # own value; the flux the row carries can be the median over the group, so
    # also publish the fraction of the group that was fitted on the deep core.
    # Position-only members carry no flux and do not count; members from
    # catalogs that predate the column are unknown and do not count either.
    # A table without the column gets no ``zf_fit_frac``.
    if 'zf_fit' in tbl.colnames:
        out['zf_fit_frac'] = zf_fit_fraction(
            satstar_zf_status(tbl)[orig], grp, n_out, usable=~pos_only)

    if _satstar_use_ensemble_position():
        old = out['skycoord_fit']
        out['skycoord_repr_fit'] = old
        moved = np.isfinite(mean_ra) & np.isfinite(mean_dec) & (n_frames > 0)
        new_ra = np.where(moved, mean_ra, old.ra.deg)
        new_dec = np.where(moved, mean_dec, old.dec.deg)
        shift_mas = np.hypot((new_ra - old.ra.deg)
                             * np.cos(np.radians(old.dec.deg)),
                             new_dec - old.dec.deg) * 3.6e6
        out['skycoord_fit'] = SkyCoord(new_ra * u.deg, new_dec * u.deg,
                                       frame=old.frame.name)
        # The pixel columns (x_fit/y_fit/xcentroid/ycentroid) stay the
        # representative exposure's: they are detector pixels (x_fit/y_fit
        # since #949; the stamp values are in *_cutout) and no single
        # detector pixel represents an average over exposures.  Sky is the
        # ensemble's, pixels are one exposure's, and they now differ by the
        # shift reported here.
        _mm = shift_mas[np.isfinite(shift_mas)]
        if len(_mm):
            print(f"  satstar ensemble: {int((n_frames > 1).sum())}/{n_out} "
                  f"stars measured in >1 exposure (median N={int(np.median(n_frames))}); "
                  f"adopted mean position, median shift {np.median(_mm):.1f} mas, "
                  f"p95 {np.percentile(_mm, 95):.1f} mas", flush=True)
    return out


def _group_median(values, group, n_groups):
    """Median of ``values`` within each of ``n_groups`` groups, NaN-skipping.

    ``group[i]`` is the group of ``values[i]``.  Groups with no finite value
    get NaN.  An even count takes the mean of the two middle values, as
    ``np.median`` does.
    """
    values = np.asarray(values, dtype=float)
    group = np.asarray(group, dtype=np.int64)
    out = np.full(n_groups, np.nan)
    ok = np.isfinite(values)
    if not ok.any():
        return out
    v = values[ok]
    g = group[ok]
    order = np.lexsort((v, g))
    v = v[order]
    g = g[order]
    counts = np.bincount(g, minlength=n_groups)
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    has = counts > 0
    lo = starts[has] + (counts[has] - 1) // 2
    hi = starts[has] + counts[has] // 2
    out[has] = 0.5 * (v[lo] + v[hi])
    return out


def _satstar_flux_statistic():
    """Which per-exposure statistic the consolidated ``flux_fit`` carries.

    ``median`` (default): the median over exposures of each star's
    per-exposure satstar fluxes (``flux_median_fit``).  ``brightest``: the
    dedup representative's own flux, i.e. the brightest of the N exposures,
    which was the only behaviour before this switch existed.

    The brightest of N noisy fits is biased bright by construction, and the
    bias grows with the scatter between exposures.  In the GC (o132) that
    scatter is 1.6-2.8%, so brightest - median was only -0.02 to -0.03 mag
    (#925); on wd2 the per-exposure satstar fits scatter far more and the
    brightest sits 0.03-0.15 mag above the median.  Set with
    ``SATSTAR_FLUX_STAT``.
    """
    stat = os.environ.get('SATSTAR_FLUX_STAT', 'median').strip().lower()
    if stat not in ('median', 'brightest'):
        raise ValueError(f"SATSTAR_FLUX_STAT={stat!r}: expected 'median' or "
                         f"'brightest'")
    return stat


def _adopt_ensemble_flux(out):
    """Put the chosen per-exposure statistic into ``flux_fit``.

    The representative row's own flux (the brightest exposure, because the
    dedup processes rows brightest-first) is kept as ``flux_brightest_fit``
    in every mode, so both values stay on the row.  Rows without a finite
    median (a single position-only member, a legacy table) keep their
    representative flux.  ``flux_err`` keeps the representative fit's
    fractional error (scaled by median / representative); the
    between-exposure scatter is ``std_flux_fit``.  ``load_satstar_catalog``
    applies the pooled wing calibration to each per-exposure row before the
    dedup, so the median is taken over fluxes in one calibration state.
    """
    if len(out) == 0 or 'flux_fit' not in out.colnames:
        return out
    rep = np.asarray(out['flux_fit'], dtype=float).copy()
    out['flux_brightest_fit'] = rep
    if _satstar_flux_statistic() != 'median' or 'flux_median_fit' not in out.colnames:
        return out
    med = np.asarray(out['flux_median_fit'], dtype=float)
    use = np.isfinite(med) & (med > 0) & np.isfinite(rep) & (rep > 0)
    out['flux_fit'] = np.where(use, med, rep)
    if 'flux_err' in out.colnames:
        err = np.asarray(out['flux_err'], dtype=float)
        with np.errstate(invalid='ignore', divide='ignore'):
            out['flux_err'] = np.where(use, err * med / np.where(use, rep, 1.0),
                                       err)
    if use.any():
        with np.errstate(invalid='ignore', divide='ignore'):
            dmag = -2.5 * np.log10(rep[use] / med[use])
        dmag = dmag[np.isfinite(dmag)]
        if len(dmag):
            print(f"  satstar flux: adopted the per-exposure median for "
                  f"{int(use.sum())}/{len(out)} stars; brightest - median = "
                  f"{np.median(dmag):.3f} mag (median), "
                  f"{np.percentile(dmag, 10):.3f} (p10)", flush=True)
    return out


def satstar_sibling_seed_positions(filtername, basepath, verbose=True,
                                   proposal_id=None, field=None):
    """Positions to seed this band's satstar fits at in EVERY exposure (#925).

    The band's own consolidated catalog, restricted to stars some exposure DID
    see saturated.  That restriction is the bound on the whole mechanism: a
    position-only row is itself a forced measurement, so seeding from one would
    let the forced population feed on its own output and grow without limit
    across iterations (the pipeline re-runs the finder at every m-token, so
    this would compound six times per pass).  Seeding only from real saturation
    detections makes the seed list a fixed point.

    Returns ``None`` when there is nothing to seed from -- no consolidated
    catalog yet (a band's first pass), an empty one, or one whose every row is
    position-only.  Callers treat that as "seeding skipped", not an error.

    ``proposal_id``/``field`` select the observation's own consolidated cache
    on a tree shared by several observations (see ``satstar_obs_scope``);
    omitted, the unscoped cache is read as before.
    """
    path = consolidated_satstar_cache_path(
        basepath, str(filtername), satstar_obs_scope(proposal_id, field))
    if not os.path.exists(path):
        if verbose:
            print(f"sibling-exposure satstar seeds: no consolidated "
                  f"{filtername} catalog at {path} (first pass?); seeding "
                  f"skipped", flush=True)
        return None
    tbl = Table.read(path)
    if len(tbl) == 0 or 'skycoord_fit' not in tbl.colnames:
        if verbose:
            print(f"sibling-exposure satstar seeds: {os.path.basename(path)} "
                  f"has no usable rows; seeding skipped", flush=True)
        return None
    n_all = len(tbl)
    if 'position_only' in tbl.colnames:
        tbl = tbl[~np.asarray(tbl['position_only'], dtype=bool)]
    if len(tbl) == 0:
        if verbose:
            print(f"sibling-exposure satstar seeds: all {n_all} row(s) of "
                  f"{os.path.basename(path)} are position-only (no exposure "
                  f"saw any of them saturated); seeding skipped", flush=True)
        return None
    if verbose:
        print(f"sibling-exposure satstar seeds: {len(tbl)} of {n_all} "
              f"position(s) from {os.path.basename(path)} "
              f"({n_all - len(tbl)} position-only row(s) excluded)", flush=True)
    return SkyCoord(tbl['skycoord_fit'])


def _dedup_satstar_catalog(tbl, radius=None, target=None):
    """Collapse repeated per-frame satstar fits of the same physical star into
    one row, so downstream merging doesn't duplicate them.

    The kept row is the brightest member (it anchors the group), but its
    ``flux_fit`` is replaced by the median over exposures of the group's
    per-exposure fluxes (:func:`_adopt_ensemble_flux`; ``SATSTAR_FLUX_STAT=
    brightest`` keeps the representative's own flux).  The brightest of N
    noisy fits is biased bright: 0.03-0.15 mag on wd2, where the substituted
    fluxes sat 0.15-0.57 mag above dolphot (#1032).

    Greedy brightest-first spatial dedup: process stars in descending flux and
    keep one unless it falls within a merge radius of an already-kept (brighter)
    star.  Vectorized with ``search_around_sky`` (one O(N log N) KD-tree query).

    FOOTPRINT-SCALED MERGE (fix 1).  A bright saturated star's per-frame satstar
    position scatters by ~the saturated-core radius r_sat (the core is NaN-masked;
    the centroid comes from the wings/DQ region).  A fixed 0.15" radius leaves the
    scatter of a LARGE footprint un-merged: W51 F480M's extended-emission saturated
    core (~370 px, r_sat~0.7") produced ~5 separate "stars" from one blob.  When
    the per-exposure catalog carries ``sat_area`` we scale the merge radius to
    r_sat (clamped to [base, SATSTAR_FP_MERGE_MAX_ARCSEC]) so those collapse to one,
    while COMPACT stars keep the tight base radius (distinct close stars stay
    split).  A footprint-scale neighbour is absorbed only if its flux is CONSISTENT
    with the kept star (ratio <= SATSTAR_FP_FLUXRATIO) -- so a genuinely different
    neighbouring star at the same separation is NOT swallowed.  Same-position dups
    (within base radius) are absorbed regardless of flux, as before.

    BIG-FOOTPRINT INCONSISTENT REJECT (fix 2, extended-emission targets only).
    When >= SATSTAR_FP_REJECT_MIN_N comparable-brightness satstars pile onto ONE
    large saturated footprint yet disagree in flux by > SATSTAR_FP_REJECT_RATIO,
    they are unstable PSF fits on bright EXTENDED EMISSION -> drop the
    whole pile.  Gated to the extended-emission targets (w51/sickle/wd2) and
    guarded to comparable-brightness members so a real star + faint junk is never
    dropped.  Env SATSTAR_FP_REJECT (default 1) toggles it.

    Backward-compatible: without a ``sat_area`` column every source uses the base
    radius and fix 2 is inert, reproducing the old brightest-first behaviour.
    """
    if radius is None:
        radius = _satstar_dedup_radius()
    if tbl is None or len(tbl) <= 1 or 'skycoord_fit' not in tbl.colnames:
        return tbl
    from astropy.coordinates import search_around_sky
    coords = tbl['skycoord_fit']
    finite = np.isfinite(coords.ra.deg) & np.isfinite(coords.dec.deg)
    flux = np.asarray(tbl['flux_fit'], dtype=float) if 'flux_fit' in tbl.colnames \
        else np.zeros(len(tbl))
    fin_idx = np.where(finite)[0]            # original-row indices of finite rows
    if len(fin_idx) == 0:
        return tbl[[]]
    sc = coords[fin_idx]
    fl = flux[fin_idx]
    base_as = float(radius.to(u.arcsec).value)

    # --- footprint-scaled merge radius (fix 1) ---
    pixscale = float(os.environ.get('SATSTAR_PIXSCALE_ARCSEC', 0.063))
    max_as = float(os.environ.get('SATSTAR_FP_MERGE_MAX_ARCSEC', 0.8))
    frmax = float(os.environ.get('SATSTAR_FP_FLUXRATIO', 2.0))
    if 'sat_area' in tbl.colnames:
        area = np.asarray(tbl['sat_area'], dtype=float)[fin_idx]
        rsat_as = np.where(area > 0, np.sqrt(np.clip(area, 0, None) / np.pi) * pixscale, 0.0)
        merge_r = np.clip(rsat_as, base_as, max_as)
    else:
        rsat_as = np.zeros(len(fin_idx))
        merge_r = np.full(len(fin_idx), base_as)
    query_r = float(np.max(merge_r)) if len(merge_r) else base_as

    # --- component-identity anchor (primary merge key) ---
    # A footprint-scale neighbour is the SAME physical saturated source when it
    # shares the same DQ-SATURATED component; the component's bbox-centre sky
    # anchor (sat_com_ra/dec, written by the finder) is stable across exposures
    # even when the fitted position/flux is not.  Merge same-anchor neighbours
    # regardless of flux (collapses an extended-emission blob seen N times), and
    # KEEP anchor-distinct neighbours even at the same separation (preserves a
    # real crowded cluster of separate saturated cores).  Falls back to
    # flux-consistency where the anchor is missing (forced seeds / legacy caches).
    comp_as = float(os.environ.get('SATSTAR_FP_COMP_ARCSEC', 0.2))
    if 'sat_com_ra' in tbl.colnames and 'sat_com_dec' in tbl.colnames:
        anc_ra = np.asarray(tbl['sat_com_ra'], dtype=float)[fin_idx]
        anc_dec = np.asarray(tbl['sat_com_dec'], dtype=float)[fin_idx]
        has_anchor = np.isfinite(anc_ra) & np.isfinite(anc_dec)
    else:
        anc_ra = anc_dec = None
        has_anchor = np.zeros(len(fin_idx), dtype=bool)

    # Merge test = SATURATED-COMPONENT ANCHOR (sat_com_ra/dec, the DQ component's
    # stable bbox centre) for extended-emission targets, else FLUX-CONSISTENCY.
    #
    # A bright saturated core embedded in nebulosity (W51 darkfil) is fit as a
    # satstar at a position that scatters ~0.7" frame-to-frame (the core is
    # NaN-masked, so the fit slides) AND at a flux that scatters >2x -- so BOTH
    # the position-radius and the flux-consistency tests fail and the ONE star is
    # kept as 2-3 rows, force-catalogued, and modelled as a PSF cluster -> a
    # subtraction crater.  But the DQ-SATURATED COMPONENT itself is stable: all 8
    # per-frame seeds of the darkfil blob share a bbox-centre anchor to ~0.1"
    # (<< comp_as), while genuinely distinct cluster stars have SEPARATE
    # components (anchors > comp_as apart) and are preserved.  The anchor is thus
    # the correct physical-identity key; it is defaulted ON for the extended-
    # emission targets where the over-fragmentation occurs.  (An earlier note
    # claimed the COM wandered ~0.3"; that predated the bbox-centre anchor from
    # the component-identity commit, which is stable to ~0.1" here.)  Off for
    # other fields (crowded GC keeps flux-consistency); force with
    # SATSTAR_FP_USE_ANCHOR=0/1.  Falls back to flux where the anchor is missing.
    _ext_anchor_default = (target is not None
                           and any(t in str(target).lower()
                                   for t in ('w51', 'sickle', 'wd2')))
    _use_anchor = bool(int(os.environ.get('SATSTAR_FP_USE_ANCHOR',
                                          1 if _ext_anchor_default else 0)))

    # BIG-CORE fallback merge params.  The bbox-centre anchor is only stable when
    # the DQ saturated EXTENT is stable; a bright core embedded in nebulosity
    # varies 370->659 px frame-to-frame, so its anchor wanders 0.24-0.33" -- past
    # comp_as -- and the ONE star survives as 2-3 rows -> each force-catalogued
    # and rendered -> the model over-subtracts Nx into a crater.  Once the per-
    # frame satstar position is LOCKED (NIRCAM_SATSTAR_LOCK_POS) the per-frame
    # FLUXES become consistent (W51 darkfil blob: 6.0/6.6/6.9e5, ratio 1.16), so a
    # big-core + close + flux-consistent trio is recognisably one fragmented star.
    # Real crowded-cluster stars have SMALL cores (r < _big_core_as), so they never
    # trigger this and are preserved (their anchors are also genuinely distinct).
    _big_core_as = float(os.environ.get('SATSTAR_FP_BIGCORE_ARCSEC', 0.5))
    _big_merge_sep = float(os.environ.get('SATSTAR_FP_BIGCORE_MERGE_ARCSEC', 0.35))

    def _same_component(a, b, sep_as):
        _flux_ok = (max(fl[a], fl[b]) / max(min(fl[a], fl[b]), 1e-9) <= frmax)
        if _use_anchor and has_anchor[a] and has_anchor[b]:
            dra = (anc_ra[a] - anc_ra[b]) * np.cos(np.radians(anc_dec[a]))
            dsep = np.hypot(dra, anc_dec[a] - anc_dec[b]) * 3600.0
            if dsep <= comp_as:
                return True
            # anchor says DISTINCT, but the anchor is unreliable for a big variable
            # core: override ONLY when both cores are large AND close AND flux-
            # consistent (one fragmented saturated star).  Small-core real clusters
            # fail the size gate and stay separate.
            return (rsat_as[a] >= _big_core_as and rsat_as[b] >= _big_core_as
                    and sep_as <= _big_merge_sep and _flux_ok)
        # flux-consistency (default / anchor-missing)
        return _flux_ok

    # --- big-footprint inconsistent reject (fix 2, OFF by default) ---
    # Superseded by the component-identity merge above (flux-inconsistency cannot
    # distinguish a real crowded cluster from an extended-emission blob -- it
    # deleted the real W51 cluster).  Kept behind SATSTAR_FP_REJECT for
    # diagnostics; default 0.
    _ext_target = (target is not None
                   and any(t in str(target).lower() for t in ('w51', 'sickle', 'wd2')))
    reject_on = bool(int(os.environ.get('SATSTAR_FP_REJECT', 0))) and _ext_target
    big_fp = float(os.environ.get('SATSTAR_FP_BIG_ARCSEC', 0.4))
    reject_ratio = float(os.environ.get('SATSTAR_FP_REJECT_RATIO', 2.0))
    reject_min_n = int(os.environ.get('SATSTAR_FP_REJECT_MIN_N', 3))
    reject_bright_frac = float(os.environ.get('SATSTAR_FP_REJECT_BRIGHTFRAC', 0.4))

    # neighbour pairs + separations, queried at the largest merge radius in play
    i1, i2, sep2d, _ = search_around_sky(sc, sc, query_r * u.arcsec)
    sepas = sep2d.to(u.arcsec).value
    nbrs = [[] for _ in range(len(fin_idx))]
    for a, b, s in zip(i1, i2, sepas):
        if a != b:
            nbrs[a].append((int(b), float(s)))

    suppressed = np.zeros(len(fin_idx), dtype=bool)
    # Which kept row each absorbed row belongs to.  -1 = not in any group
    # (only the big-footprint reject leaves rows here).  The absorbed rows are
    # the SAME STAR measured in other exposures, so this is the ensemble the
    # statistics below are computed over; before issue #925 they were dropped
    # without ever being looked at.
    owner = np.full(len(fin_idx), -1, dtype=np.int64)
    kept_local = []
    n_reject_rows = 0
    # Brightest first, but a POSITION-ONLY row (sibling-exposure seed, #925
    # item 3) never claims a group ahead of a real one: it carries a wing fit of
    # a star this exposure did not see saturated, and the representative row is
    # what supplies flux_fit downstream.  lexsort's LAST key is primary, so this
    # is "real rows first, brightest within each class".
    #
    # INVARIANT, and the reason _attach_satstar_ensemble does NOT read
    # position_only off the kept row: this ordering is the only thing that makes
    # the representative non-position-only whenever the group has a real member.
    # Change the sort key and a representative-inherited flag would silently
    # invert 200 lines away, with every end-to-end test still green -- which is
    # exactly what happened to a mutation of that computation.  The ensemble
    # recomputes the flag from the whole group so the two are independent; see
    # test_position_only_is_computed_from_the_group_not_the_kept_row.
    _pos_only_local = (
        np.asarray(tbl['position_only'], dtype=bool)[fin_idx]
        if 'position_only' in tbl.colnames
        else np.zeros(len(fin_idx), dtype=bool))
    for i in np.lexsort((-fl, _pos_only_local)):
        if suppressed[i]:
            continue
        R_i = merge_r[i]
        # position-group: unclaimed neighbours within this footprint radius
        pg = [i] + [b for (b, s) in nbrs[i] if s <= R_i and not suppressed[b]]
        if reject_on and rsat_as[i] >= big_fp and len(pg) >= reject_min_n:
            pgfl = fl[pg]
            bright = pgfl[pgfl >= reject_bright_frac * float(pgfl.max())]
            if (len(bright) >= reject_min_n
                    and float(bright.max()) / max(float(bright.min()), 1e-9) > reject_ratio):
                # unstable extended-emission satstar pile -> drop the whole group
                for j in pg:
                    suppressed[j] = True
                n_reject_rows += len(pg)
                continue
        kept_local.append(i)
        owner[i] = i
        for (b, s) in nbrs[i]:              # absorb same-position dups + same-component nbrs
            if suppressed[b]:
                continue
            if s <= base_as or (s <= R_i and _same_component(i, b, s)):
                suppressed[b] = True
                owner[b] = i
        suppressed[i] = True
    kept = fin_idx[kept_local]
    n_drop = int(finite.sum()) - len(kept)
    if n_drop:
        print(f"  satstar dedup: {int(finite.sum())} -> {len(kept)} unique "
              f"(merged {n_drop - n_reject_rows} per-frame duplicates within "
              f"footprint radius; rejected {n_reject_rows} big-footprint "
              f"extended-emission pile rows)")
    out = tbl[np.sort(kept)]
    out = _attach_satstar_ensemble(out, tbl, fin_idx, owner, np.sort(kept))
    return _adopt_ensemble_flux(out)


def flag_near_saturated(cat, filtername, radius=None, target='brick',
                        basepath='/blue/adamginsburg/adamginsburg/jwst/brick/',
                        proposal_id=None, field=None, phase=None,
                        frame_variants=None):
    # ``phase``: the cataloging phase being merged, so each exposure's satstar
    # catalog is that phase's (load_satstar_catalog).  ``frame_variants``: the
    # frame variant(s) the merge reads (load_satstar_catalog, #1194).
    print(f"Flagging near saturated stars for filter {filtername}")
    satstar_cat = load_satstar_catalog(filtername, target=target, basepath=basepath,
                                       proposal_id=proposal_id, field=field,
                                       phase=phase, frame_variants=frame_variants)
    if satstar_cat is None:
        print(f"No saturated star catalog found for {filtername}")
        cat.add_column(np.zeros(len(cat), dtype='bool'), name=f'near_saturated_{filtername}')
        return
    # A star no exposure saw as saturated does not contaminate its neighbours,
    # so position-only rows (#925 item 3) must not widen this flag either.
    if 'position_only' in satstar_cat.colnames:
        _po = np.asarray(satstar_cat['position_only'], dtype=bool)
        if _po.any():
            satstar_cat = satstar_cat[~_po]
    satstar_coords = satstar_cat['skycoord_fit']

    cat_coords = cat['skycoord']

    if radius is None:
        # 0.55" flagging radius for every NIRCam filter in the project map;
        # keep the filter list in sync with obs_filters so shared code paths
        # (sickle/sgrb2/etc.) don't KeyError on filters that aren't listed.
        radius = {# short-wave (< ~2.5 um)
                  'f070w': 0.55*u.arcsec,   # 9438 (Schlafly) Galactic plane
                  'f090w': 0.55*u.arcsec,
                  'f115w': 0.55*u.arcsec,
                  'f140m': 0.55*u.arcsec,
                  'f150w': 0.55*u.arcsec,
                  'f150w2': 0.55*u.arcsec,
                  'f158m': 0.55*u.arcsec,   # NIRISS SW (1.58 um), sgrc
                  'f162m': 0.55*u.arcsec,
                  'f164n': 0.55*u.arcsec,
                  'f182m': 0.55*u.arcsec,
                  'f187n': 0.55*u.arcsec,
                  'f200w': 0.55*u.arcsec,
                  'f210m': 0.55*u.arcsec,
                  'f212n': 0.55*u.arcsec,
                  'f277w': 0.55*u.arcsec,
                  'f250m': 0.55*u.arcsec,
                  # long-wave (> ~2.5 um)
                  'f300m': 0.55*u.arcsec,
                  'f322w2': 0.55*u.arcsec,
                  'f323n': 0.55*u.arcsec,
                  'f335m': 0.55*u.arcsec,
                  'f356w': 0.55*u.arcsec,
                  'f360m': 0.55*u.arcsec,
                  'f405n': 0.55*u.arcsec,
                  'f410m': 0.55*u.arcsec,
                  'f430m': 0.55*u.arcsec,   # 9438 (Schlafly) Galactic plane
                  'f444w': 0.55*u.arcsec,
                  'f466n': 0.55*u.arcsec,
                  'f470n': 0.55*u.arcsec,
                  'f480m': 0.55*u.arcsec,
                  # MIRI: scale the 0.55" NIRCam value by the PSF FWHM ratio
                  # relative to F480M (0.16" FWHM) -> ~3.4x FWHM
                  'f560w': 0.7*u.arcsec,
                  'f770w': 0.9*u.arcsec,
                  'f1000w': 1.1*u.arcsec,
                  'f1130w': 1.3*u.arcsec,
                  'f1280w': 1.45*u.arcsec,
                  'f1500w': 1.7*u.arcsec,
                  'f1800w': 2.0*u.arcsec,
                  'f2100w': 2.3*u.arcsec,
                  'f2550w': 2.75*u.arcsec,
                  }
        if filtername not in radius:
            # A bare KeyError here costs a whole m7: wd2's F250M raised one
            # 10918 s into the finalize (job 39950409, 2026-08-22), after the
            # per-frame fits and the satstar consolidation were already done.
            # Say what is wrong and where to fix it.  The companion test
            # (test_satstar_radius_covers_every_observed_filter) fails in CI for
            # any filter in fields.yaml that is missing here, so this should
            # only ever be reached for a filter that is not yet registered.
            raise KeyError(
                f"no near-saturated flagging radius for {filtername!r}. "
                f"Add it to the radius map in merge_catalogs.flag_near_saturated "
                f"(every NIRCam band in the project uses 0.55 arcsec; MIRI "
                f"scales with PSF FWHM). Known: {sorted(radius)}")
        radius = radius[filtername]

    satfinite = np.isfinite(satstar_coords.ra.deg) & np.isfinite(satstar_coords.dec.deg)
    catfinite = np.isfinite(cat_coords.ra.deg) & np.isfinite(cat_coords.dec.deg)

    satstar_cat = satstar_cat[satfinite]
    satstar_coords = satstar_coords[satfinite]

    valid_cat_inds = np.where(catfinite)[0]
    if len(valid_cat_inds) > 0 and len(satstar_cat) > 0:
        idx_cat_sub, idx_sat, sep, _ = satstar_coords.search_around_sky(cat_coords[catfinite], radius)
        idx_cat = valid_cat_inds[idx_cat_sub]
    else:
        idx_cat = np.array([], dtype=int)

    near_sat = np.zeros(len(cat), dtype='bool')
    near_sat[idx_cat] = True

    cat.add_column(near_sat, name=f'near_saturated_{filtername}')



def _faint_replacement_veto(catflux, satflux, factor=0.8):
    """True where a satstar flux must NOT overwrite the daophot flux.

    A truly saturated core CLIPS the daophot flux low, so a genuine satstar
    fit always satisfies satflux >= catflux; a satstar fit FAINTER than
    ``factor`` x the daophot flux is a wing-only fit of a not-actually-
    saturated star (the any-group SAT-bit over-flag; Brick F182M: 362 such
    fakes 0.4-2.2 mag too faint) or an otherwise broken fit.  Non-finite
    fluxes are never vetoed (nothing trustworthy to compare)."""
    catflux = np.asarray(catflux, dtype=float)
    satflux = np.asarray(satflux, dtype=float)
    return (np.isfinite(catflux) & np.isfinite(satflux)
            & (satflux < factor * catflux))


def _one_to_one_satstar_pairs(idx_cat, idx_sat, sep_arcsec):
    """Keep mask reducing (catalog row, satstar) candidate pairs to one-to-one.

    ``search_around_sky`` returns EVERY catalog row within the match radius of
    a satstar.  Writing the satstar into each of them copies its flux and
    position onto all of them, so two daophot rows on one saturated core (a
    split detection 30-50 mas apart) become exact duplicates.  Greedy by
    ascending separation: a pair is kept when neither its row nor its satstar
    is already taken."""
    idx_cat = np.asarray(idx_cat, dtype=int)
    idx_sat = np.asarray(idx_sat, dtype=int)
    keep = np.zeros(len(idx_cat), dtype=bool)
    taken_cat, taken_sat = set(), set()
    for k in np.argsort(np.asarray(sep_arcsec, dtype=float), kind='stable'):
        ci, si = int(idx_cat[k]), int(idx_sat[k])
        if ci in taken_cat or si in taken_sat:
            continue
        taken_cat.add(ci)
        taken_sat.add(si)
        keep[k] = True
    return keep

#: Merged-catalog astrometry column <- consolidated-satstar ensemble column.
#: A satstar row appended by ``replace_saturated`` is usually the star's ONLY
#: row in the catalog (its core is blanked in the crf, so daophot never detects
#: it and there is nothing to overwrite), and it never passes through the
#: cross-exposure combine that writes these columns for daophot rows.  Before
#: #925 the append filled them with float NaN regardless of dtype, which puts
#: INT32_MIN in the int32 count columns: in o132's m8 merged catalog 99.8% of
#: F480M and 97.0% of F212N substituted rows carry INT32_MIN in nmatch_good
#: against 0.0% of every other row, and 99.9% / 98.2% carry a NaN std_ra
#: against 77.9% / 25.4%.
_SATSTAR_ASTROMETRY_FROM_ENSEMBLE = {
    # NOTE both counts come from the same source, so a substituted row always
    # reads nmatch_good == nmatch.  The satstar channel has no per-exposure
    # sigma-clip to disagree with (combine_singleframe's nmatch_good is nmatch
    # minus its flux/position clip), so there is nothing to subtract -- but a
    # downstream nmatch_good/nmatch ratio therefore reads exactly 1.0 on the
    # bright end and less elsewhere, which is a property of the channel and not
    # of the stars.
    'nmatch': 'n_frames_fit',
    'nmatch_good': 'n_frames_fit',
    # coordinate-RA, to match combine_singleframe's own std_ra convention
    'std_ra': 'std_ra_coord_fit',
    'std_dec': 'std_dec_fit',
    # the always-present mirrors written for matched rows just above the
    # branch; appended rows get them here so both paths agree
    'satstar_nframes': 'n_frames_fit',
    'satstar_nmeas': 'n_meas_fit',
    'satstar_std_ra': 'std_ra_fit',
    'satstar_std_dec': 'std_dec_fit',
}

#: Per-row record of the wing calibration a substituted or appended row's flux
#: carries, with the consolidated-catalog column each is read from, in order of
#: preference.  The ensemble columns (_attach_satstar_ensemble) describe the
#: median flux the row holds; a consolidated cache written before they existed
#: has only the representative exposure's ``wingcal_ratio``/``wingcal_pooled``,
#: and the catalog's ``WCROWSRC`` key says which was used.  NaN on rows with no
#: satstar, and on every row when the satstar table has no wingcal columns.
#: ``satstar_wingcal_ratio`` is the factor the flux was divided by (1.0: none);
#: ``satstar_wingcal_pooled_frac`` the fraction of the star's flux-carrying
#: exposures whose factor came from the pooled C(r) table named by ``WCSHA``.
_SATSTAR_WINGCAL_FROM_ENSEMBLE = {
    'satstar_wingcal_ratio': ('wingcal_ratio_median_fit', 'wingcal_ratio'),
    'satstar_wingcal_pooled_frac': ('wingcal_pooled_frac', 'wingcal_pooled'),
}


def _satstar_wingcal_source(satstar_cat, colname):
    """First column of ``_SATSTAR_WINGCAL_FROM_ENSEMBLE[colname]`` present."""
    for src in _SATSTAR_WINGCAL_FROM_ENSEMBLE[colname]:
        if src in satstar_cat.colnames:
            return src
    return None


def _copy_wingcal_provenance(satstar_cat, cat):
    """Carry the satstar table's :data:`WINGCAL_PROVENANCE_KEYS` onto ``cat``.

    A satstar table that predates the keys (a consolidated cache written
    before them) gives ``WCSHA = 'unrecorded'``: its fluxes may carry a pooled
    C(r), but which one is not known.  ``WCROWSRC`` says where the per-row
    ``satstar_wingcal_*`` columns came from: ``ensemble_median``,
    ``representative`` (the kept exposure only) or ``none``.
    """
    for key in WINGCAL_PROVENANCE_KEYS:
        if key in satstar_cat.meta:
            cat.meta[key] = satstar_cat.meta[key]
    if 'WCSHA' not in satstar_cat.meta:
        cat.meta['WCSHA'] = 'unrecorded'
    if 'wingcal_ratio_median_fit' in satstar_cat.colnames:
        cat.meta['WCROWSRC'] = 'ensemble_median'
    elif 'wingcal_ratio' in satstar_cat.colnames:
        cat.meta['WCROWSRC'] = 'representative'
    else:
        cat.meta['WCROWSRC'] = 'none'


def _blank_for_dtype(dtype, length):
    """Neutral fill for a column of ``dtype``: NaN floats, zero counts, False
    flags, empty strings.  ``np.nan`` cast into an integer column is where
    INT32_MIN came from, so the dtype has to be consulted."""
    kind = np.dtype(dtype).kind
    if kind == 'f':
        return np.full(length, np.nan, dtype=dtype)
    if kind in 'iu':
        return np.zeros(length, dtype=dtype)
    if kind == 'b':
        return np.zeros(length, dtype=bool)
    if kind in 'SU':
        return np.full(length, '', dtype=dtype)
    return np.full(length, np.nan)


def _continue_host_ids(satstar_toadd, cat):
    """Number appended satstar rows after the host catalog's own ``id`` values.

    A satstar table's ``id`` is a running index of that table (#949), so on an
    appended row it would repeat an id the host catalog already uses.  Rows that
    replace a host row keep the host's id.  No-op when either side has no
    ``id`` column.  Mutates ``satstar_toadd`` in place.
    """
    if 'id' not in cat.colnames or 'id' not in satstar_toadd.colnames:
        return
    if not len(satstar_toadd):
        return
    host = np.ma.filled(np.ma.asarray(cat['id']).astype(float), np.nan)
    last = int(np.nanmax(host)) if np.isfinite(host).any() else 0
    satstar_toadd['id'] = (last + np.arange(1, len(satstar_toadd) + 1)
                           ).astype(cat['id'].dtype)


def _fill_satstar_added_columns(satstar_toadd, cat):
    """Give appended satstar rows every column ``cat`` has.

    Columns with a real satstar equivalent (``_SATSTAR_ASTROMETRY_FROM_ENSEMBLE``)
    are filled from the ensemble statistics the consolidation measured; the rest
    get a dtype-appropriate blank.  Mutates ``satstar_toadd`` in place.
    """
    n = len(satstar_toadd)
    n_mapped = 0
    for colname in cat.colnames:
        if colname in satstar_toadd.colnames:
            continue
        target_dtype = cat[colname].dtype
        src = _SATSTAR_ASTROMETRY_FROM_ENSEMBLE.get(colname)
        if src is None and colname in _SATSTAR_WINGCAL_FROM_ENSEMBLE:
            src = _satstar_wingcal_source(satstar_toadd, colname)
        if src is not None and src in satstar_toadd.colnames:
            vals = np.asarray(satstar_toadd[src])
            if np.dtype(target_dtype).kind in 'iu':
                # n_frames_fit is already a count; guard the cast against NaN
                vals = np.nan_to_num(np.asarray(vals, dtype=float),
                                     nan=0.0).astype(target_dtype)
            else:
                vals = np.asarray(vals, dtype=target_dtype)
            satstar_toadd.add_column(vals, name=colname)
            n_mapped += 1
        else:
            satstar_toadd.add_column(_blank_for_dtype(target_dtype, n),
                                     name=colname)
    if n and n_mapped:
        print(f"  replace_saturated: {n} appended satstar row(s) carry "
              f"{n_mapped} astrometry column(s) from their per-exposure "
              f"ensemble instead of a NaN fill", flush=True)


#: photometry columns ``replace_saturated`` derives from the satstar flux.  A
#: matched row gets each one the catalog carries; appended rows carry them
#: through ``satstar_toadd``.
_SATSTAR_DERIVED_PHOT_COLS = ('flux_jy', 'eflux_jy', 'mag_ab', 'mag_vega',
                              'emag_ab')


def _write_satstar_photometry(cat, satstar_cat, idx_cat, idx_sat):
    """Copy the satstar-derived photometry onto the matched catalog rows.

    Reads the columns stored on ``satstar_cat`` (the table ``idx_sat`` indexes),
    never a parallel array built before the satfinite cut (#1499).
    """
    for colname in _SATSTAR_DERIVED_PHOT_COLS:
        if colname in cat.colnames:
            cat[colname][idx_cat] = satstar_cat[colname][idx_sat]


def _rescale_derived_photometry(cat, idx, flux_ratio, rel_err):
    """Move the derived photometry of rows whose flux was just multiplied by
    ``flux_ratio`` (the gray-zone clip correction, #1499).

    ``rel_err`` is the rows' new fractional flux error; where it is NaN the
    error columns are left as they are.  Columns the catalog lacks are skipped
    (the per-band call's tables carry none of them).
    """
    flux_ratio = np.asarray(flux_ratio, float)
    rel_err = np.asarray(rel_err, float)
    has_err = np.isfinite(rel_err)
    if 'flux_jy' in cat.colnames:
        new_jy = np.asarray(cat['flux_jy'], float)[idx] * flux_ratio
        cat['flux_jy'][idx] = new_jy
        if 'eflux_jy' in cat.colnames:
            cat['eflux_jy'][idx] = np.where(
                has_err, new_jy * rel_err,
                np.asarray(cat['eflux_jy'], float)[idx])
    dmag = 2.5 * np.log10(flux_ratio)
    for colname in ('mag_ab', 'mag_vega'):
        if colname in cat.colnames:
            cat[colname][idx] = np.asarray(cat[colname], float)[idx] - dmag
    if 'emag_ab' in cat.colnames:
        cat['emag_ab'][idx] = np.where(
            has_err, 2.5 / np.log(10) * rel_err,
            np.asarray(cat['emag_ab'], float)[idx])


def _apply_merge_c0(cat, satstar_cat, filtername, idx_cat, idx_sat, radius,
                    fallback, environ=None, listed=True):
    """Scale ``satstar_cat``'s fluxes by the band's C0 (satstar_merge_c0) and
    record it in ``cat.meta``.

    ``idx_cat``/``idx_sat`` are the one-to-one pairs before the faint guard.
    A C0 that an earlier call recorded for this band in ``cat.meta`` (the
    per-band call, seen again by the cross-band call) is reused unchanged, so
    the rows that call wrote get the same flux again.  The record decides:
    it is applied also when ``REPLACE_SATURATED_C0`` does not list the band
    in this call (``listed=False``), so the fluxes always agree with the
    meta; that disagreement is logged.
    """
    flux_err_colname = ('flux_err' if 'flux_err' in satstar_cat.colnames
                        else 'flux_unc')
    band = str(filtername).upper()
    reused = reused_c0(cat.meta, filtername)
    if reused is not None:
        if not listed:
            print(f"replace_saturated: WARNING {band}: {C0_ENV} does not "
                  f"list this band here, but the catalog records C0 = "
                  f"{reused:.4f} from the per-band merge; applying the "
                  f"recorded factor so the satstar fluxes match the record",
                  flush=True)
        print(f"replace_saturated: {band} satstar flux scale C0 = "
              f"{reused:.4f} reused from the catalog "
              f"({cat.meta.get(C0_META_SOURCE, '?')} in the per-band merge)",
              flush=True)
        scale_satstar_fluxes(satstar_cat, reused, flux_err_colname)
        return reused
    if ('replaced_saturated' in cat.colnames
            and np.asarray(cat['replaced_saturated'], bool).any()):
        print(f"replace_saturated: WARNING {band}: the catalog holds "
              f"{int(np.asarray(cat['replaced_saturated'], bool).sum())} "
              f"replaced row(s) but no C0 record: the per-band merge ran with "
              f"C0 off and measured no factor; the C0 below applies to the "
              f"satstar rows this call writes", flush=True)
    min_pairs, max_se, rmask_max = c0_gates(environ)
    cfcol = ('flux' if 'flux' in cat.colnames
             else ('flux_fit' if 'flux_fit' in cat.colnames else None))
    dm_sel = np.array([], float)
    if (cfcol is not None and len(idx_cat)
            and 'wingcal_rmask' in satstar_cat.colnames):
        sep = cat['skycoord'][idx_cat].separation(
            satstar_cat['skycoord_fit'][idx_sat]).to_value(u.arcsec)
        already = (np.asarray(cat['replaced_saturated'], bool)[idx_cat]
                   if 'replaced_saturated' in cat.colnames else None)
        ok, dm = c0_pair_mask(
            np.asarray(cat[cfcol], float)[idx_cat],
            np.asarray(satstar_cat['flux_fit'], float)[idx_sat],
            np.asarray(satstar_cat['wingcal_rmask'], float)[idx_sat],
            sep, u.Quantity(radius, u.arcsec).value, already, rmask_max)
        dm_sel = dm[ok]
        if 'flags' in cat.colnames and ok.any():
            _f0 = ok & (np.asarray(cat['flags'])[idx_cat] == 0)
            if _f0.any():
                print(f"replace_saturated: {band} C0 pairs with daophot "
                      f"flags == 0: {int(_f0.sum())}/{int(ok.sum())}, median "
                      f"m_sat - m_dao {np.median(dm[_f0]):+.4f} mag",
                      flush=True)
    measured, med, n, se = measure_c0(dm_sel)
    factor, source = resolve_c0(measured, n, se, fallback, min_pairs, max_se)
    print(f"replace_saturated: {band} satstar flux scale C0: {n} unmasked "
          f"pair(s) (rmask <= {rmask_max:g} px), median m_sat - m_dao "
          f"{med:+.4f} mag (SE {se:.4f}; gates n >= {min_pairs}, SE <= "
          f"{max_se:g}); applied C0 = {factor:.4f} ({source})", flush=True)
    record_c0(cat.meta, filtername, factor, measured, n, se, source)
    scale_satstar_fluxes(satstar_cat, factor, flux_err_colname)
    return factor


def replace_saturated(cat, filtername, radius=None, target='brick',
                      fwhm_basepath=None,
                      basepath='/blue/adamginsburg/adamginsburg/jwst/brick/',
                      proposal_id=None, field=None, phase=None,
                      frame_variants=None, module=None):
    # ``basepath`` locates the satstar catalogs (the cutout's own, for cutout
    # runs).  ``fwhm_basepath`` is unused (the fwhm_table.ecsv read it located
    # was dead compute and has been removed); retained for signature
    # compatibility with existing callers.  ``proposal_id``/``field`` scope the
    # satstar catalog to the observation being merged (load_satstar_catalog).
    # ``phase`` is the cataloging phase being merged: each exposure contributes
    # that phase's satstar catalog, not the brightest of every phase on disk.
    # ``frame_variants`` is the frame variant(s) the merge reads: only satstar
    # catalogs fit on those frames are used (load_satstar_catalog, #1194).
    # ``module`` is the merge's module label: a per-module merge (nrca, nrcb,
    # or one detector) measured only that module's frames, so the whole-field
    # consolidated catalog is cut to their footprint below (#1465).  'merged'
    # and None leave it whole.
    satstar_cat = load_satstar_catalog(filtername, target=target, basepath=basepath,
                                       proposal_id=proposal_id, field=field,
                                       phase=phase, frame_variants=frame_variants)
    if satstar_cat is None:
        print(f"No saturated star catalog found for {filtername}; skipping replacement")
        if 'replaced_saturated' not in cat.colnames:
            cat.add_column(np.zeros(len(cat), dtype='bool'), name='replaced_saturated')
        else:
            print(f"Found existing 'replaced_saturated' column in cat; leaving it unchanged.  "
                  f"max={np.nanmax(cat['replaced_saturated'])}, sum={np.nansum(cat['replaced_saturated'])}")
        if 'is_saturated' not in cat.colnames:
            cat.add_column(np.zeros(len(cat), dtype='bool'), name='is_saturated')
        else:
            print(f"Found existing 'is_saturated' column in cat; leaving it unchanged.  "
                  f"max={np.nanmax(cat['is_saturated'])}, sum={np.nansum(cat['is_saturated'])}")
        if 'flux_fit' in cat.colnames:
            cat.rename_column('flux_fit', 'flux')
        return

    print(f"Loaded saturated star catalog for {filtername} with {len(satstar_cat)} rows")
    # which pooled C(r) table (if any) the satstar fluxes were divided by
    _copy_wingcal_provenance(satstar_cat, cat)

    # Per-module merge: only the saturated stars of this module's own
    # exposures.  After the cache read (the consolidated catalog is shared by
    # every module), before anything is matched or appended.
    satstar_cat = restrict_satstar_to_module(
        satstar_cat, module, filtername=filtername, basepath=basepath,
        proposal_id=proposal_id, field=field, phase=phase,
        frame_variants=frame_variants)

    # POSITION-ONLY stars (#925 item 3): every exposure that measured this star
    # did so from a sibling seed, so NO exposure of this band saw it saturated.
    # It has ordinary daophot photometry and must not be substituted or
    # appended -- its rows exist to give genuinely saturated neighbours their
    # cross-exposure scatter, not to enter the catalog themselves.
    if 'position_only' in satstar_cat.colnames:
        _po = np.asarray(satstar_cat['position_only'], dtype=bool)
        if _po.any():
            print(f"  replace_saturated: dropping {int(_po.sum())} of "
                  f"{len(satstar_cat)} consolidated row(s) seen as saturated in "
                  f"no exposure (position-only)", flush=True)
            satstar_cat = satstar_cat[~_po]

    satstar_coords = satstar_cat['skycoord_fit']

    cat_coords = cat['skycoord']

    jfilts = SvoFps.get_filter_list('JWST')
    jfilts.add_index('filterID')

    if radius is None:
        radius = {# short-wave (< ~2.5 um)
                  'f070w': 0.05*u.arcsec,   # 9438 (Schlafly) Galactic plane
                  'f090w': 0.05*u.arcsec,   # globular clusters (Anderson co-I)
                  'f150w2': 0.05*u.arcsec,  # wide SW
                  'f322w2': 0.1*u.arcsec,   # wide LW
                  'f115w': 0.05*u.arcsec,
                  'f150w': 0.05*u.arcsec,
                  'f158m': 0.05*u.arcsec,   # NIRISS SW (1.58 um)
                  'f162m': 0.05*u.arcsec,
                  'f182m': 0.05*u.arcsec,
                  'f187n': 0.05*u.arcsec,
                  'f200w': 0.05*u.arcsec,
                  'f210m': 0.05*u.arcsec,
                  'f212n': 0.05*u.arcsec,
                  'f140m': 0.05*u.arcsec,
                  'f164n': 0.05*u.arcsec,
                  'f250m': 0.08*u.arcsec,
                  'f277w': 0.1*u.arcsec,
                  # long-wave (> ~2.5 um)
                  'f300m': 0.1*u.arcsec,
                  'f323n': 0.1*u.arcsec,
                  'f335m': 0.1*u.arcsec,
                  'f356w': 0.1*u.arcsec,
                  'f360m': 0.1*u.arcsec,
                  'f405n': 0.1*u.arcsec,
                  'f410m': 0.1*u.arcsec,
                  'f430m': 0.1*u.arcsec,    # 9438 (Schlafly) Galactic plane
                  'f444w': 0.1*u.arcsec,
                  'f466n': 0.1*u.arcsec,
                  'f470n': 0.1*u.arcsec,
                  'f480m': 0.1*u.arcsec,
                  # MIRI: 0.11"/pix vs NIRCam LW 0.063"/pix; scale the 0.1"
                  # LW match radius accordingly (positions are coarser)
                  'f560w': 0.2*u.arcsec,
                  'f770w': 0.2*u.arcsec,
                  'f1000w': 0.2*u.arcsec,
                  'f1130w': 0.25*u.arcsec,
                  'f1280w': 0.25*u.arcsec,
                  'f1500w': 0.3*u.arcsec,
                  'f1800w': 0.35*u.arcsec,
                  'f2100w': 0.4*u.arcsec,
                  'f2550w': 0.5*u.arcsec,
                  }
    if filtername not in radius:
        # A bare KeyError here surfaces only AFTER the fan-out has run, so it
        # costs hours to learn a band simply has no entry (9438's F070W).
        # `flag_near_saturated` already names the band and its table; do the
        # same here.  NOTE the two tables are NOT the same map -- flagging uses
        # 0.55" for every NIRCam band, this one uses 0.05" SW / 0.1" LW.
        raise KeyError(
            f"replace_saturated: no saturated-star match radius for "
            f"{filtername!r}.  Add it to the radius map in "
            f"merge_catalogs.replace_saturated (short-wave 0.05\", "
            f"long-wave 0.1\").  Known: {sorted(radius)}")
    radius = radius[filtername]

    filtername_meta = cat.meta.get('filter', filtername)
    zeropoint = u.Quantity(jfilts.loc[_svo_filter_id(filtername_meta)]['ZeroPoint'], u.Jy)

    pixelscale_deg2 = cat.meta.get('pixelscale_deg2', None)
    # The consolidated satstar fluxes sit on the reference area they carry in
    # PIXAREF (#1238); convert them with it, whatever the catalog's own area.
    _sat_area = satstar_cat.meta.get(PIXAREF_KEY)
    if _sat_area is not None:
        _sat_area = u.Quantity(float(_sat_area), u.deg**2)
        _cat_area = cat.meta.get(PIXAREF_KEY, pixelscale_deg2)
        if (_cat_area is None
                or abs(float(u.Quantity(_cat_area, u.deg**2) / _sat_area) - 1.0) > 1e-6):
            print(f"WARNING: replace_saturated {filtername}: the satstar fluxes are on "
                  f"pixel area {_sat_area} but the catalog's is {_cat_area}; the rows "
                  f"it substitutes are off by the ratio (#1238).  Rerun the "
                  f"per-filter merge.", flush=True)
        pixelscale_deg2 = _sat_area
    if pixelscale_deg2 is not None:
        flux_jy = (satstar_cat['flux_fit'] * u.MJy/u.sr * pixelscale_deg2).to(u.Jy)
        try:
            eflux_jy = (satstar_cat['flux_err'] * u.MJy/u.sr * pixelscale_deg2).to(u.Jy)
        except KeyError:
            eflux_jy = (satstar_cat['flux_unc'] * u.MJy/u.sr * pixelscale_deg2).to(u.Jy)
        abmag = (-2.5*np.log10(flux_jy / u.Jy) + ABMAG_OFFSET) * u.mag
        abvega = -2.5*np.log10(flux_jy / zeropoint) * u.mag
        abmag_err = 2.5 / np.log(10) * np.abs(eflux_jy / flux_jy) * u.mag
    else:
        print(f"Catalog metadata lacks pixelscale_deg2 for {filtername}; skipping satstar mag conversion")
        flux_jy = np.full(len(satstar_cat), np.nan) * u.Jy
        eflux_jy = np.full(len(satstar_cat), np.nan) * u.Jy
        abmag = np.full(len(satstar_cat), np.nan) * u.mag
        abvega = np.full(len(satstar_cat), np.nan) * u.mag
        abmag_err = np.full(len(satstar_cat), np.nan) * u.mag
    # Stored on the table, not kept as locals (#1499): the matched rows below
    # read them with idx_sat, which indexes the table AFTER the satfinite cut,
    # and appended rows carry them through satstar_toadd.  flux_jy/eflux_jy
    # used to stay local, so the cross-band merge's second call appended rows
    # with NaN flux_jy and left overwritten rows with their daophot flux_jy.
    satstar_cat['flux_jy'] = flux_jy
    satstar_cat['eflux_jy'] = eflux_jy
    satstar_cat['mag_ab'] = abmag
    satstar_cat['mag_vega'] = abvega
    satstar_cat['emag_ab'] = abmag_err

    satfinite = np.isfinite(satstar_coords.ra.deg) & np.isfinite(satstar_coords.dec.deg)
    catfinite = np.isfinite(cat_coords.ra.deg) & np.isfinite(cat_coords.dec.deg)

    satstar_cat = satstar_cat[satfinite]
    satstar_coords = satstar_coords[satfinite]

    valid_cat_inds = np.where(catfinite)[0]
    if len(valid_cat_inds) > 0 and len(satstar_cat) > 0:
        idx_cat_sub, idx_sat, sep, _ = satstar_coords.search_around_sky(cat_coords[catfinite], radius)
        idx_cat = valid_cat_inds[idx_cat_sub]

        # SECOND-CHANCE MUTUAL-NEAREST MATCH (2026-07-10): saturated-star fit
        # positions scatter ~0.08" (p90 0.155") from the star's catalog
        # position, so the tight per-filter radius above (0.05" SW) MISSED the
        # daophot row for most real satstars: the row kept its CLIPPED daophot
        # flux (0.5-3.6 mag too faint -- the unphysical red jog / gap /
        # distinct clouds at the CMD saturation boundary; Brick F182M: 120
        # bright rows, 62% with their correct satstar fit 0.05-0.15" away)
        # while the correct satstar row was appended as a near-duplicate.
        # Satstars unmatched at the tight radius get one more chance at
        # _satstar_replace_radius() (1.5 FWHM by default), and only as a
        # MUTUAL nearest-neighbour pair (each is the other's closest).  Mutual
        # nearest alone does not protect a neighbour: a satstar with no
        # daophot row of its own is the closest satstar to its neighbour, so
        # the radius has to stay near the PSF core.  The faint-replacement guard
        # below still vetoes any pairing whose satstar flux is below the
        # daophot flux (a clipped row is always fainter than its satstar fit).
        _wide = _satstar_replace_radius(filtername, basepath)
        _unmatched_sat = np.setdiff1d(np.arange(len(satstar_cat)), idx_sat)
        if _wide is not None and len(_unmatched_sat) and len(valid_cat_inds):
            _catc = cat_coords[catfinite]
            _i_c, _d_c, _ = satstar_coords[_unmatched_sat].match_to_catalog_sky(_catc)
            _i_s, _d_s, _ = _catc.match_to_catalog_sky(satstar_coords)
            _newc, _news = [], []
            _already = set(idx_cat.tolist())
            for k, si in enumerate(_unmatched_sat):
                ci = int(_i_c[k])
                mutual = (int(_i_s[ci]) == si) and (_d_c[k] < _wide)
                if mutual and valid_cat_inds[ci] not in _already:
                    _newc.append(valid_cat_inds[ci])
                    _news.append(si)
            if _newc:
                print(f"replace_saturated: mutual-nearest second pass matched "
                      f"{len(_newc)} satstar(s) at {radius} < sep < {_wide} "
                      f"(clipped-daophot rows recovered)", flush=True)
                idx_cat = np.concatenate([idx_cat, np.array(_newc, dtype=int)])
                idx_sat = np.concatenate([idx_sat, np.array(_news, dtype=int)])
    else:
        idx_cat = np.array([], dtype=int)
        idx_sat = np.array([], dtype=int)

    # ONE ROW PER SATSTAR: the tight-radius search above pairs a satstar with
    # every row inside the radius, and each of those rows used to be
    # overwritten with the same flux and position.  wd2 (main bd392ab8) m7
    # per-band tables carried 49 such exact-duplicate pairs over 16 bands (up to
    # 11 in F212N; one row 0.2-2 mas from the fit, its twin 30-50 mas in SW and
    # 60-100 mas in LW), and the cross-band merge then split the star's bands
    # between two output rows (#1119).  Keep the nearest
    # one-to-one pairs; a row that lost its satstar to a nearer row measures
    # the same saturated core and is removed below once that satstar is
    # actually written (a satstar vetoed by the faint guard leaves it alone).
    _lost_cat = np.array([], dtype=int)
    _lost_sat = np.array([], dtype=int)
    if len(idx_cat):
        _pair_sep = cat_coords[idx_cat].separation(
            satstar_coords[idx_sat]).to_value(u.arcsec)
        _keep1 = _one_to_one_satstar_pairs(idx_cat, idx_sat, _pair_sep)
        if not _keep1.all():
            _lost_cat = idx_cat[~_keep1]
            _lost_sat = idx_sat[~_keep1]
            idx_cat = idx_cat[_keep1]
            idx_sat = idx_sat[_keep1]

    # OPT-IN FLUX SCALE C0 (satstar_merge_c0, REPLACE_SATURATED_C0): put this
    # band's satstar fluxes on the daophot scale before the faint guard and
    # every write below, from the merge's own pairs of stars the satstar fit
    # did not mask.  A C0 recorded in cat.meta by an earlier call of this band
    # is applied whatever the variable says, so fluxes and meta agree.
    # Default off: no variable and no record, so nothing here runs.
    _c0 = c0_spec(filtername)
    if _c0 is not None or reused_c0(cat.meta, filtername) is not None:
        _apply_merge_c0(cat, satstar_cat, filtername, idx_cat, idx_sat,
                        radius, None if _c0 is None else _c0['fallback'],
                        listed=_c0 is not None)

    # FAINT-REPLACEMENT GUARD (2026-07-10): a satstar flux must EXCEED the
    # daophot flux it overwrites.  A truly saturated core CLIPS the daophot
    # flux low, so satstar >= daophot always holds for a genuine saturated
    # star; a satstar fit FAINTER than the daophot flux is a wing-only fit of
    # a NOT-actually-saturated star (the any-group SAT-bit over-flag -- Brick
    # F182M: 362 such fakes were 0.4-2.2 mag too faint) or an otherwise
    # broken fit.  Keep the daophot flux and do NOT mark the row replaced.
    # Belt-and-braces behind the finder's severity gate
    # (saturated_star_finding.SAT_SEVERITY_FLOOR): this also protects
    # catalogs built against older satstar caches.  Guard factor 0.8 allows
    # normal fit scatter for borderline cores.
    _vetoed_sat = np.array([], dtype=int)
    _vetoed_cat = np.array([], dtype=int)
    _cfcol = ('flux' if 'flux' in cat.colnames
              else ('flux_fit' if 'flux_fit' in cat.colnames else None))
    if len(idx_cat) and _cfcol is not None:
        _catflux = np.asarray(cat[_cfcol], dtype=float)[idx_cat]
        _satflux = np.asarray(satstar_cat['flux_fit'], dtype=float)[idx_sat]
        _fainter = _faint_replacement_veto(_catflux, _satflux)
        if _fainter.any():
            print(f"replace_saturated: faint-replacement guard kept the "
                  f"daophot flux for {int(_fainter.sum())}/{len(idx_cat)} "
                  f"match(es) (satstar fit < 0.8x the daophot flux it would "
                  f"overwrite -- over-flagged unsaturated star)", flush=True)
            _vetoed_sat = idx_sat[_fainter]
            _vetoed_cat = idx_cat[_fainter]
            idx_cat = idx_cat[~_fainter]
            idx_sat = idx_sat[~_fainter]

    # rows that lost their satstar to a nearer row whose replacement goes
    # ahead: duplicates of that row, removed after every index-based write
    _dup_rows = np.setdiff1d(_lost_cat[np.isin(_lost_sat, idx_sat)],
                             np.concatenate([idx_cat, _vetoed_cat]))

    replaced_sat = np.zeros(len(cat), dtype='bool')
    replaced_sat[idx_cat] = True

    if 'flux_err' in satstar_cat.colnames:
        flux_err_colname = 'flux_err'
        xerr_colname = 'x_err'
        yerr_colname = 'y_err'
    elif 'flux_unc' in satstar_cat.colnames:
        flux_err_colname = 'flux_unc'
        xerr_colname = 'x_0_unc'
        yerr_colname = 'y_0_unc'
    else:
        print(satstar_cat.colnames)
        raise KeyError("Missing flux error column")

    # Satstar catalogs written before #949 carry CUTOUT-frame x_fit/y_fit (the
    # fit runs in a pad-centered stamp, so most rows read ~(pad, pad)); the
    # detector-frame positions live in xcentroid/ycentroid (= x_fit + cutout
    # origin, the coordinates skycoord_fit is computed from).  Writing that
    # x_fit into the catalog's pixel columns silently corrupted the x/y of
    # every replaced row.  Current catalogs (XYFRAME = 'detector') hold the same
    # values in x_fit and xcentroid, so reading xcentroid is right for both.
    # Only a table with neither the XYFRAME stamp nor xcentroid falls through
    # to a stamp-local x_fit, and that case is reported.
    _sat_xcol = 'xcentroid' if 'xcentroid' in satstar_cat.colnames else 'x_fit'
    _sat_ycol = 'ycentroid' if 'ycentroid' in satstar_cat.colnames else 'y_fit'
    if (_sat_xcol == 'x_fit'
            and str(satstar_cat.meta.get('XYFRAME', '')) != 'detector'):
        print("WARNING: replace_saturated: satstar catalog has neither "
              "xcentroid nor an XYFRAME stamp; its x_fit/y_fit are read as "
              "detector pixels but are probably stamp-local (#949)", flush=True)

    # Record the daophot->satstar match separation BEFORE the position is
    # overwritten, so downstream users can cut on match quality (identity
    # swaps at GC densities move a star by up to the match radius).
    if 'skycoord' in cat.colnames and len(idx_cat):
        _presep = cat['skycoord'][idx_cat].separation(
            satstar_cat['skycoord_fit'][idx_sat]).to_value(u.arcsec)
        if 'satstar_match_sep' not in cat.colnames:
            cat['satstar_match_sep'] = np.full(len(cat), np.nan)
        cat['satstar_match_sep'][idx_cat] = _presep

    # Unambiguous per-row record of the satstar ensemble, on EVERY substituted
    # row rather than only the appended ones.  A row that overwrote a daophot
    # detection keeps that detection's nmatch/std_ra, which now describe a
    # position the row no longer holds; these columns describe the position it
    # does hold.  Zero / NaN on rows with no satstar.
    _ens_targets = (('satstar_nframes', 'n_frames_fit', np.int32, 0),
                    ('satstar_nmeas', 'n_meas_fit', np.int32, 0),
                    ('satstar_std_ra', 'std_ra_fit', float, np.nan),
                    ('satstar_std_dec', 'std_dec_fit', float, np.nan))
    for _cname, _sname, _dt, _blank in _ens_targets:
        if _cname not in cat.colnames:
            cat[_cname] = np.full(len(cat), _blank, dtype=_dt)
        if _sname in satstar_cat.colnames and len(idx_cat):
            _v = np.asarray(satstar_cat[_sname], dtype=float)[idx_sat]
            if np.dtype(_dt).kind in 'iu':
                _v = np.nan_to_num(_v, nan=0.0)
            cat[_cname][idx_cat] = _v.astype(_dt)
    # ...and the wing calibration that row's flux carries
    for _cname in _SATSTAR_WINGCAL_FROM_ENSEMBLE:
        if _cname not in cat.colnames:
            cat[_cname] = np.full(len(cat), np.nan)
        _sname = _satstar_wingcal_source(satstar_cat, _cname)
        if _sname is not None and len(idx_cat):
            cat[_cname][idx_cat] = np.asarray(satstar_cat[_sname],
                                              dtype=float)[idx_sat]

    if 'flux' in cat.colnames:
        if 'dflux' in cat.colnames:
            cat_fluxerr_col = 'dflux'
        elif 'flux_err' in cat.colnames:
            cat_fluxerr_col = 'flux_err'
        elif 'eflux' in cat.colnames:
            cat_fluxerr_col = 'eflux'
        else:
            cat_fluxerr_col = None

        cat['flux'][idx_cat] = satstar_cat['flux_fit'][idx_sat]
        if cat_fluxerr_col is not None:
            cat[cat_fluxerr_col][idx_cat] = satstar_cat[flux_err_colname][idx_sat]
        cat['skycoord'][idx_cat] = satstar_cat['skycoord_fit'][idx_sat]
        # the merged, individual field catalogs don't have these; guard each
        # write on the column(s) actually present (a catalog can carry x/y
        # without dx/dy -- writing cat['dx'] then raised KeyError)
        if 'x' in cat.colnames and 'y' in cat.colnames:
            cat['x'][idx_cat] = satstar_cat[_sat_xcol][idx_sat]
            cat['y'][idx_cat] = satstar_cat[_sat_ycol][idx_sat]
        if 'dx' in cat.colnames and 'dy' in cat.colnames:
            cat['dx'][idx_cat] = satstar_cat[xerr_colname][idx_sat]
            cat['dy'][idx_cat] = satstar_cat[yerr_colname][idx_sat]

        _write_satstar_photometry(cat, satstar_cat, idx_cat, idx_sat)

        # ID the stars that are saturated-only (not INCluded in the orig cat)
        satstar_not_inc = np.ones(len(satstar_cat), dtype='bool')
        satstar_not_inc[idx_sat] = False
        # a satstar vetoed by the faint-replacement guard matched a (correct)
        # daophot row -- appending it would duplicate the star with the bad
        # wing-fit flux, so exclude it from the add list as well.
        satstar_not_inc[_vetoed_sat] = False
        satstar_toadd = satstar_cat[satstar_not_inc]

        satstar_toadd.rename_column('flux_fit', 'flux')
        if cat_fluxerr_col is not None:
            satstar_toadd.rename_column(flux_err_colname, cat_fluxerr_col)
        satstar_toadd.rename_column('skycoord_fit', 'skycoord')
        if 'x' in cat.colnames:
            if _sat_xcol != 'x_fit':
                satstar_toadd['x_fit'] = satstar_toadd[_sat_xcol]
                satstar_toadd['y_fit'] = satstar_toadd[_sat_ycol]
            satstar_toadd.rename_column('x_fit', 'x')
            satstar_toadd.rename_column('y_fit', 'y')
            satstar_toadd.rename_column(xerr_colname, 'dx')
            satstar_toadd.rename_column(yerr_colname, 'dy')

        _continue_host_ids(satstar_toadd, cat)
        _fill_satstar_added_columns(satstar_toadd, cat)
        for colname in satstar_toadd.colnames:
            if colname not in cat.colnames:
                satstar_toadd.remove_column(colname)

        for row in satstar_toadd:
            cat.add_row(dict(row))

    elif 'flux_fit' in cat.colnames:
        # DAOPHOT
        cat['flux_fit'][idx_cat] = satstar_cat['flux_fit'][idx_sat]
        cat['flux_err'][idx_cat] = satstar_cat[flux_err_colname][idx_sat]
        cat['skycoord'][idx_cat] = satstar_cat['skycoord_fit'][idx_sat]
        if 'x_fit' in satstar_cat.colnames and 'x_fit' in cat.colnames:
            cat['x_fit'][idx_cat] = satstar_cat[_sat_xcol][idx_sat]
            cat['y_fit'][idx_cat] = satstar_cat[_sat_ycol][idx_sat]
            if 'x_err' in cat.colnames and 'y_err' in cat.colnames:
                cat['x_err'][idx_cat] = satstar_cat[xerr_colname][idx_sat]
                cat['y_err'][idx_cat] = satstar_cat[yerr_colname][idx_sat]

        _write_satstar_photometry(cat, satstar_cat, idx_cat, idx_sat)

        # ID the stars that are saturated-only (not INCluded in the orig cat)
        satstar_not_inc = np.ones(len(satstar_cat), dtype='bool')
        satstar_not_inc[idx_sat] = False
        # a satstar vetoed by the faint-replacement guard matched a (correct)
        # daophot row -- appending it would duplicate the star with the bad
        # wing-fit flux, so exclude it from the add list as well.
        satstar_not_inc[_vetoed_sat] = False
        satstar_toadd = satstar_cat[satstar_not_inc]

        satstar_toadd.rename_column('skycoord_fit', 'skycoord')
        satstar_toadd['skycoord_centroid'] = satstar_toadd['skycoord']
        if _sat_xcol != 'x_fit' and 'x_fit' in satstar_toadd.colnames:
            satstar_toadd['x_fit'] = satstar_toadd[_sat_xcol]
            satstar_toadd['y_fit'] = satstar_toadd[_sat_ycol]

        _continue_host_ids(satstar_toadd, cat)
        _fill_satstar_added_columns(satstar_toadd, cat)
        for colname in satstar_toadd.colnames:
            if colname not in cat.colnames:
                satstar_toadd.remove_column(colname)

        for row in satstar_toadd:
            cat.add_row(dict(row))

    # we've added on more rows that are all 'replaced_sat'
    replaced_sat_ = np.ones(len(cat), dtype='bool')
    replaced_sat_[:len(replaced_sat)] = replaced_sat

    print(f"Replacing {len(idx_cat)} stars that are saturated of {len(cat)} "
          f"in filter {filtername}.  "
          f"{satstar_not_inc.sum()} are newly added.  The total replaced stars={replaced_sat_.sum()}")

    # DECOUPLED FLAGS (2026-07-10): 'is_saturated' marks the STAR as saturated
    # in this band -- replaced rows AND rows that matched a satstar but whose
    # replacement was vetoed (their daophot flux is the saturation-CLIPPED
    # value: +0.2..+0.5 mag faint in narrow bands, +3..+5 in wide -- the
    # forensics 'unflagged clipped' class).  'replaced_saturated' remains the
    # actual-overwrite flag.  Downstream vetting force-keep and CMD tools can
    # now distinguish 'saturated but not repaired' from clean photometry.
    is_sat_ = replaced_sat_.copy()
    if len(_vetoed_cat):
        is_sat_[_vetoed_cat] = True
    if 'is_saturated' in cat.colnames:
        cat.remove_column('is_saturated')
    cat.add_column(is_sat_.astype(bool), name='is_saturated')

    if 'replaced_saturated' in cat.colnames:
        cat.remove_column('replaced_saturated')
    cat.add_column(replaced_sat_, name='replaced_saturated')

    # GATE-TAPER FLAG (Phase A3): rows whose star was seeded into the satstar
    # channel but REJECTED by the post-fit gates keep clipped daophot
    # photometry (strip audit: individually 0.2-0.4 mag faint; the residual
    # F410M 12-13.3 color wiggle).  Flag them so color users can exclude them;
    # photometry is NOT modified.  No rejected files (pre-A2 products) -> all
    # False, unchanged behavior.
    _gate_rej = np.zeros(len(cat), dtype=bool)
    _clip_corr = np.zeros(len(cat), dtype=bool)
    _clip_corr_mag = np.full(len(cat), np.nan)
    try:
        _rej_tab = load_rejected_satstar_catalog(filtername, target=target,
                                                 basepath=basepath,
                                                 proposal_id=proposal_id,
                                                 field=field, phase=phase,
                                                 frame_variants=frame_variants)
    except Exception as _rej_err:
        print(f"WARNING: rejected-satstar load failed for {filtername}: "
              f"{type(_rej_err).__name__}: {_rej_err}")
        _rej_tab = None
    if _rej_tab is not None and 'skycoord' in cat.colnames and len(cat):
        # NaN-safe matching: a garbage rejected fit can carry a NaN position
        # (often WHY it was rejected), and astropy's matcher raises on any NaN
        # entry.  Match only the finite rows on BOTH sides and expand back;
        # non-finite rows can never be a <0.15" match (sep = inf).
        _rej_sc_all = SkyCoord(_rej_tab['skycoord_fit'])
        _cat_sc_all = SkyCoord(cat['skycoord'])
        _rej_fin = np.isfinite(_rej_sc_all.ra.deg) & np.isfinite(_rej_sc_all.dec.deg)
        _cat_fin = np.isfinite(_cat_sc_all.ra.deg) & np.isfinite(_cat_sc_all.dec.deg)
        if (~_rej_fin).any() or (~_cat_fin).any():
            print(f"satstar gate-taper flag: excluded {int((~_rej_fin).sum())} "
                  f"rejected-candidate + {int((~_cat_fin).sum())} catalog row(s) "
                  f"with non-finite coordinates from the match ({filtername})")
        _ri = np.zeros(len(cat), dtype=int)
        _rsep_arcsec = np.full(len(cat), np.inf)
        if _rej_fin.any() and _cat_fin.any():
            _ri_f, _rsep_f, _ = _cat_sc_all[_cat_fin].match_to_catalog_sky(
                _rej_sc_all[_rej_fin])
            _ri[_cat_fin] = np.where(_rej_fin)[0][np.asarray(_ri_f)]
            _rsep_arcsec[_cat_fin] = _rsep_f.arcsec
        _gate_rej = (_rsep_arcsec < 0.15) & ~np.asarray(cat['replaced_saturated'])
        print(f"satstar gate-taper flag: {int(_gate_rej.sum())} row(s) match a "
              f"gate-rejected candidate (<0.15\") and keep clipped daophot "
              f"photometry in {filtername}")
        # GRAY-ZONE CORRECTION (PR #81 review decision): the rejected wing fit
        # is still a per-star measurement.  Where the star was rejected by the
        # IMPLIED-PEAK gate (not a garbage fit), the fit is sane (0<qfit<1),
        # and adopting it would brighten the row by a BOUNDED 0.02-0.5 mag
        # (the strip-suppression regime; an unsuppressed star's wing flux ~=
        # its daophot flux, so it self-selects out below 0.02), adopt the wing
        # flux with an uncertainty floored at half the adjustment.  Larger
        # implied clips stay uncorrected (flag only): a 0.5+ mag adoption
        # would trust exactly the fits the gate was built to distrust.
        if 'flux' in cat.colnames and 'flux_fit' in _rej_tab.colnames:
            _reason = (np.asarray(_rej_tab['reject_reason'], str)
                       if 'reject_reason' in _rej_tab.colnames
                       else np.full(len(_rej_tab), ''))
            _rq = (np.asarray(_rej_tab['qfit'], float)
                   if 'qfit' in _rej_tab.colnames
                   else np.full(len(_rej_tab), np.nan))
            _rflux = np.asarray(_rej_tab['flux_fit'], float)
            _rferr = (np.asarray(_rej_tab['flux_err'], float)
                      if 'flux_err' in _rej_tab.colnames
                      else np.full(len(_rej_tab), np.nan))
            # A rejected wing fit is a satstar fit: with a C0 recorded for the
            # band (satstar_merge_c0) it goes on the same scale as the
            # accepted satstar rows before it is compared and adopted.
            _c0_gz = reused_c0(cat.meta, filtername)
            if _c0_gz is not None and _c0_gz != 1.0:
                _rflux = _rflux * _c0_gz
                _rferr = _rferr * _c0_gz
                print(f"satstar gray-zone clip correction: rejected wing-fit "
                      f"fluxes of {filtername} scaled by C0 = {_c0_gz:.4f}",
                      flush=True)
            _catflux = np.asarray(cat['flux'], float)
            _mi = np.asarray(_ri)
            with np.errstate(divide='ignore', invalid='ignore'):
                _dmag = 2.5 * np.log10(_rflux[_mi] / _catflux)
            _ok = (_gate_rej
                   & (_reason[_mi] == 'implied_peak_gate')
                   & np.isfinite(_rq[_mi]) & (_rq[_mi] > 0) & (_rq[_mi] < 1)
                   & np.isfinite(_rflux[_mi]) & (_rflux[_mi] > 0)
                   & np.isfinite(_dmag) & (_dmag >= 0.02) & (_dmag <= 0.5))
            if _ok.any():
                _idx = np.where(_ok)[0]
                _dflux = _rflux[_mi][_idx] - _catflux[_idx]
                # before the write below: _catflux can be a view of cat['flux']
                _ratio = _rflux[_mi][_idx] / _catflux[_idx]
                cat['flux'][_idx] = _rflux[_mi][_idx]
                _relerr = np.full(len(_idx), np.nan)
                for _ec in ('dflux', 'flux_err', 'eflux'):
                    if _ec in cat.colnames:
                        _olde = np.asarray(cat[_ec], float)[_idx]
                        _newe = np.hypot(
                            np.where(np.isfinite(_rferr[_mi][_idx]),
                                     _rferr[_mi][_idx], _olde),
                            0.5 * np.abs(_dflux))
                        cat[_ec][_idx] = _newe
                        _relerr = _newe / _rflux[_mi][_idx]
                        break
                # The cross-band call's tables already carry flux_jy / mag_*
                # derived from the clipped flux, and nothing recomputes them
                # afterwards: move them with the adopted flux (#1499).
                _rescale_derived_photometry(cat, _idx, _ratio, _relerr)
                _clip_corr[_idx] = True
                _clip_corr_mag[_idx] = _dmag[_idx]
                print(f"satstar gray-zone clip correction: adopted the rejected "
                      f"wing-fit flux for {len(_idx)} row(s) in {filtername} "
                      f"(0.02-0.5 mag brighter; median "
                      f"{np.median(_dmag[_idx]):.3f} mag; uncertainty floored "
                      f"at half the adjustment)")
    # A row corrected by an earlier call (the per-band merge runs before the
    # cross-band one) already holds the wing-fit flux, so this call measures a
    # zero shift and would drop the flag.  Keep it, with the total shift, unless
    # this call replaced the row's flux (#1508).
    if 'satclip_corr_mag' in cat.colnames:
        _prev_mag = np.asarray(cat['satclip_corr_mag'], dtype=float)
        _kept = np.isfinite(_prev_mag) & ~replaced_sat_
        _clip_corr[_kept] = True
        _clip_corr_mag[_kept] = np.nan_to_num(_clip_corr_mag[_kept]) + _prev_mag[_kept]
    if 'satstar_gate_rejected' in cat.colnames:
        cat.remove_column('satstar_gate_rejected')
    cat.add_column(_gate_rej, name='satstar_gate_rejected')
    if 'satclip_corrected' in cat.colnames:
        cat.remove_column('satclip_corrected')
    cat.add_column(_clip_corr, name='satclip_corrected')
    if 'satclip_corr_mag' in cat.colnames:
        cat.remove_column('satclip_corr_mag')
    cat.add_column(_clip_corr_mag, name='satclip_corr_mag')
    if 'flux_fit' in cat.colnames:
        cat.rename_column('flux_fit', 'flux')
    else:
        print(f"Catalog did not have flux_fit.  colnames={cat.colnames}.  (this is expected for crowdsource)")

    if len(_dup_rows):
        print(f"replace_saturated: removed {len(_dup_rows)} row(s) within "
              f"{radius} of a satstar already written to a nearer row "
              f"({filtername})", flush=True)
        cat.remove_rows(_dup_rows)


def main():
    print("Starting main")
    import time
    t0 = time.time()

    from optparse import OptionParser
    parser = OptionParser()
    parser.add_option("-m", "--modules", dest="modules",
                      default=DEFAULT_MERGE_MODULES,
                      help=("module list (comma separated).  "
                            "'merged-reproject' is deliberately NOT a default "
                            "-- see DEFAULT_MERGE_MODULES."),
                      metavar="modules")
    parser.add_option('--merge-singlefields', dest='merge_singlefields',
                      default=False, action='store_true',)
    parser.add_option("--target", dest="target",
                      default='brick',
                      help="target", metavar="target")
    parser.add_option("--field", dest="field",
                      default=None,
                      help=("Restrict the merge to a single observation/field "
                            "(e.g. 023).  REQUIRED for multi-obs targets like "
                            "gc2211 whose 5 pointings share visit/vgroup/exp "
                            "tuples: the per-frame catalog tables carry an "
                            "_o{field} token, so the merge globs only that obs's "
                            "frames and tolerates filters the obs does not have. "
                            "Leave unset for single-obs targets (brick/sgrb2/...)."),
                      metavar="field")
    parser.add_option("--skip-crowdsource", dest="skip_crowdsource",
                      default=False,
                      action="store_true",
                      help="skip_crowdsource", metavar="skip_crowdsource")
    parser.add_option("--skip-daophot", dest="skip_daophot",
                      default=False,
                      action="store_true",
                      help="skip_daophot", metavar="skip_daophot")
    parser.add_option("--make-refcat", dest='make_refcat', default=False,
                      action='store_true')
    parser.add_option('--list-jobs', dest='list_jobs', default=False,
                      action='store_true',
                      help='Print the SLURM array index -> (program, filter) map '
                           'and exit.')
    parser.add_option('--max-expnum', dest='max_expnum', default=24, type='int')
    parser.add_option('--indiv-merge-methods', dest='indiv_merge_methods', default='dao,crowdsource,daoiterative')
    parser.add_option('--iteration-label', dest='iteration_label', default=None,
                      help='Filter per-frame inputs to those tagged with this iteration label '
                           '(e.g. "iter2" or "iter3").  Default merges the iter1 catalogs.')
    parser.add_option('--ref-filter', dest='ref_filter', default=None,
                      help='Astrometric reference filter for the cross-filter merge '
                           '(default: f405n, which is correct for brick/cloudc/sgrb2/etc. '
                           'Targets that do not include F405N must override -- e.g. '
                           'sickle uses f470n.)')
    parser.add_option('--use-iter3-residual-bg', dest='resbgsub',
                      default=False, action='store_true',
                      help='Merge the catalogs produced with the merged iter3 '
                           'residual-bg subtraction (filenames carry a "_resbgsub" '
                           'token).  Must match the photometry run\'s flag.')
    parser.add_option('--merge-workers', dest='merge_workers', default=4, type='int',
                      help='Number of parallel workers for the spatial-chunked merge '
                           '(combine_singleframe_chunked).  >1 triggers auto-spatial-chunking '
                           'for fields with >1M detections; safe to leave at default 4 for '
                           'smaller fields (no-op below the 1M threshold).  Requires the '
                           'SLURM job to request --cpus-per-task >= this value.')
    parser.add_option('--write-allcols', dest='write_allcols', default=False,
                      action='store_true',
                      help=('Also write the *_allcols.fits superset table for '
                            'each per-filter merge.  Off by default: the '
                            'minimal table is derived from it in memory and is '
                            'what every downstream reader uses, so the superset '
                            'is a debugging artifact that costs ~1 GB-100 GB '
                            'per filter.  GC_WRITE_ALLCOLS=1 does the same.'))
    parser.add_option('--n-spatial-chunks', dest='n_spatial_chunks', default=0, type='int',
                      help='Explicit spatial tile count for chunked merge.  0 = auto-derive '
                           'from --merge-workers (recommended).  Only needed to force a '
                           'specific tiling.')
    (options, args) = parser.parse_args()

    modules = options.modules.split(",")
    target = options.target
    indiv_merge_methods = options.indiv_merge_methods.split(",")
    print("Options:", options)

    if options.make_refcat:
        # Refused before any merge runs, not after: make_reftable.main()
        # measures offsets by nearest-neighbour median against a dense catalog,
        # which raises DenseNNMedianAstrometryError (astrometry rule #1).  The
        # old code could not run it either -- it raised without an array and its
        # import path was wrong -- so nothing regresses; say why instead.
        parser.error(
            "--make-refcat is disabled: make_reftable.main() measures offsets "
            "by nearest-neighbour median against a dense reference, which "
            "astrometry rule #1 forbids.  Build reference catalogs with "
            "make_reference_from_pipeline_catalogs.py instead.")

    # The reduction and cataloging drivers both honour this; the merge did not,
    # so a redirected run reduced and cataloged under the override and then
    # merged out of the registry's tree.
    basepath = apply_basepath_override(field_registry.basepath(target))
    if target in obs_filters:
        # Only for a target we know.  Doing it unconditionally meant a typo'd
        # --target created a directory tree for a field that does not exist.
        os.makedirs(os.path.join(basepath, 'catalogs'), exist_ok=True)

    module = modules[0]
    if len(modules) > 1:
        print(f"merging module={module} only; rerun with "
              f"--modules={','.join(modules[1:])} for the rest")

    # Step 1: per-(program, filter) merge of the individual-frame catalogs.
    # This list is the SLURM array axis -- task N runs job N.  --list-jobs
    # prints the map so the --array bounds can be checked before submitting.
    jobs = individual_frame_merge_jobs(target) if options.merge_singlefields else []
    if options.list_jobs:
        if not jobs:
            print("no per-(program, filter) jobs: without --merge-singlefields "
                  "this module runs as a single job (--array=0), the all-filter "
                  "merges only")
        for index, (progid, filtername) in enumerate(jobs):
            print(f"{index}\t{progid}\t{filtername}")
        return

    # Without --merge-singlefields there are no per-filter jobs, only the
    # all-filter merges below -- one job, index 0.
    task_id = os.getenv('SLURM_ARRAY_TASK_ID')
    task_id = int(task_id) if task_id is not None else None
    if task_id is not None and task_id >= max(len(jobs), 1):
        raise ValueError(
            f"SLURM_ARRAY_TASK_ID={task_id} is past the last job "
            f"({max(len(jobs), 1) - 1}); fix the --array bounds "
            f"(--list-jobs prints the map)"
            + ("" if jobs else ". Add --merge-singlefields to get one job "
                              "per (program, filter)"))

    for index, (progid, filtername) in enumerate(jobs):
        if task_id not in (None, index):
            continue
        for method in indiv_merge_methods:
            print(f"[{index}] merge_individual_frames {progid} {filtername} "
                  f"{method}", flush=True)
            try:
                merge_individual_frames(
                    module=module, filtername=filtername, progid=progid,
                    suffix=INDIV_MERGE_SUFFIX[method], method=method,
                    target=target, basepath=basepath, field=options.field,
                    exposure_numbers=np.arange(1, options.max_expnum + 1),
                    offsets_table=_read_offsets_table(
                        field_registry.offsets_table_path(target, progid,
                                                          basepath=basepath)),
                    iteration_label=options.iteration_label,
                    resbgsub=options.resbgsub,
                    n_spatial_chunks=int(options.n_spatial_chunks),
                    merge_workers=int(options.merge_workers),
                    write_allcols=getattr(options, 'write_allcols', None))
            except ValueError as ex:
                # A filter with no per-frame catalogs is normal -- the obs may
                # not have that filter, or this pass cataloged one instrument
                # while the target's filter list covers several.
                if 'No tables found' not in str(ex):
                    raise
                print(f"  no per-frame catalogs for {filtername} ({progid}); "
                      f"skipping", flush=True)

    # Step 2: the all-filter merged catalogs, once.
    #
    # ONCE, literally: these read EVERY filter's step-1 output and write one set
    # of files.  An array of N tasks each running this is N concurrent writers
    # of the same catalogs, most of them reading inputs their sibling tasks have
    # not produced yet.  So a task that merged one filter stops here, and the
    # all-filter merges are a separate job that depends on the whole array --
    # see scripts/reduction/submit_merge.sbatch.
    #
    # Same predicate as the registration gate below: `jobs` is empty without
    # --merge-singlefields, so a plain --array=0 run IS the whole merge and
    # goes on.  A plain run has task_id None and goes on.
    if task_id is not None and jobs:
        print(f'array task {task_id}: per-filter merge done.  The all-filter '
              f'merges need every filter, so run them once the array has '
              f'finished (a job with no --array and no --merge-singlefields).',
              flush=True)
        return

    merge_kwargs = dict(module=module, target=target, basepath=basepath,
                        indivexp=options.merge_singlefields,
                        resbgsub=options.resbgsub,
                        iteration_label=options.iteration_label,
                        field=options.field)
    if not options.skip_crowdsource:
        t0 = time.time()
        for suffix, on_error in CROWDSOURCE_MERGES:
            _run_merge(merge_crowdsource, f'crowdsource{suffix or " (no suffix)"}',
                       on_error, suffix=suffix, **merge_kwargs)
        print(f'crowdsource phase done, {time.time() - t0:.0f}s')

    if not options.skip_daophot:
        t0 = time.time()
        for daophot_type, on_error in DAOPHOT_MERGES:
            _run_merge(merge_daophot, f'daophot {daophot_type}', on_error,
                       daophot_type=daophot_type, ref_filter=options.ref_filter,
                       **merge_kwargs)
        print(f'daophot phase done, {time.time() - t0:.0f}s')


    # A whole-field cross-band scan belongs to the run that merged the whole
    # field.  That is a plain run, and also an array run with no per-filter
    # jobs (no --merge-singlefields), where task 0 IS the whole merge.  It is
    # not a per-filter array task: N of those would each launch their own scan
    # while the field is still being built.  Catches a brick-1182-style
    # local misregistration (half a mosaic shifted while the field-average
    # offset reads ~0) at build time rather than at release.  Off by default so
    # it cannot wedge a run:
    #   RUN_REGISTRATION_GATE=1     -> run it, warn on FAIL
    #   REGISTRATION_GATE_STRICT=1  -> also raise on FAIL
    if os.environ.get('RUN_REGISTRATION_GATE') == '1':
        if task_id is not None and jobs:
            print(f"registration gate skipped: array task {task_id} merged one "
                  f"(program, filter), not the field.  Run the scan once after "
                  f"the array finishes:\n"
                  f"    python -m jwst_gc_pipeline.photometry.registration_gate "
                  f"--field {options.target}", flush=True)
        else:
            from jwst_gc_pipeline.photometry.registration_gate import run_registration_gate
            strict = os.environ.get('REGISTRATION_GATE_STRICT') == '1'
            res = run_registration_gate(options.target, strict=strict)
            if res['returncode'] == 1:
                print(f"WARNING: registration gate FAILED for '{options.target}' -- a band "
                      f"is locally misregistered (see scan above). Do NOT release these "
                      f"products; set REGISTRATION_GATE_STRICT=1 to hard-fail.", flush=True)

    print("Done")


if __name__ == "__main__":
    main()
