"""Build the all-TILE JOINT NIRCam catalog for JWST program 10678 (GC Treasury).

There is no all-tile joint catalog for 10678 today: every one of the 66
per-pointing ``..._qualcuts_oksep<proposal>.fits`` tables stands alone, so a star
seen in two adjacent, overlapping pointings appears twice with two independent
positions and two independent photometry measurements.  This module assembles
the single joint table, with cross-TILE duplicates collapsed and every
surviving row carrying which OTHER tile(s) also saw it.

INPUT FILE COUNT CAVEAT: the input directory actually holds 198 files, not 66 --
each of the 66 pointings (``obsid``) has THREE ``..._qualcuts_oksep<proposal>.fits``
siblings: ``basic_merged_...`` (both NIRCam modules combined -- the one this
module wants) and ``basic_nrca_...`` / ``basic_nrcb_...`` (single-module
SUBSETS of that same pointing, not independent pointings).  A naive glob on
``*_qualcuts_oksep<proposal>.fits`` matches all three per obsid and -- keyed into a
``{obsid: path}`` dict -- silently keeps whichever sorts last
(``nrcb`` > ``nrca`` > ``merged`` alphabetically), handing the joint build a
single-module PARTIAL catalog instead of the full pointing (caught during this
PR's real-data smoke test: o040 read back only 35631 rows under the naive glob,
not the 62933 the ``basic_merged_`` file actually has).  ``discover_tile_paths``
therefore globs ``basic_merged_*_qualcuts_oksep<proposal>.fits`` specifically; see
``test_discover_tile_paths_excludes_module_subset_siblings``.

This reuses :mod:`jwst_gc_pipeline.cmz.catalog_assembly` (in particular its
``_dedup_cross_field``), but does NOT call
``catalog_assembly.assemble()`` directly: that function ``vstack``s the FULL
input tables up front, which at 10678 scale (~4.54M rows x ~101 columns after
qualcuts, across the 66 ``basic_merged_`` pointings) means holding every column
of every pointing in memory just to decide which rows survive.  Instead this
module runs the match/dedup decision on a LIGHTWEIGHT per-row table (RA/Dec,
tile id, band-coverage count, edge distance, F212N flux error -- the columns
the winner rule actually needs), then gathers the FULL rows of the survivors
tile-by-tile from disk.  See ``build_joint_catalog`` and the module README
section "Memory" below.

Grouping is by TILE (``obsid``), not by named field: each of the 66 10678
pointings is its own dedup group, so only CROSS-TILE pairs are ever merged and
a close pair inside one pointing is left exactly as the per-pointing m7
pipeline resolved it
(``catalog_assembly._dedup_cross_field(..., field_col='obsid')``).  A duplicate cluster
holds at most one row of each tile, all within ``DEFAULT_DEDUP_RADIUS_ARCSEC`` of
each other, so two stars that a tile resolves both stay.

Schema (from inspecting a real tile,
``basic_merged_indivexp_photometry_tables_merged_resbgsub_m7_o040_qualcuts_oksep<proposal>.fits``):

* position: the ``skycoord_ref`` mixin column (``skycoord_ref.ra`` /
  ``skycoord_ref.dec`` on disk) -- the position the per-tile m7 cross-band merge
  already chose as each source's reference position.  NOT ``skycoord_f212n`` /
  ``skycoord_f480m`` (the per-band centroids), which can be masked per-row when
  a band has no detection.
* bands: two NIRCam filters are present, ``f212n`` and ``f480m``, as
  ``flux_jy_<band>`` / ``eflux_jy_<band>`` (physical Jy units, comparable across
  tiles and filters -- unlike the raw ``flux_<band>`` / ``flux_err_<band>``
  DN-like columns).  Bands are discovered at runtime from the column names
  (``discover_bands``), not hardcoded, so a schema change is visible rather than
  silently mismatched.
* roll correction (data-qa#346): a tile can carry the field roll two ways.
  Catalog-level: ``catalog_roll_correction`` rotated the tile table and stamped
  ``ROLLCCAT`` (PR #1006).  Frame-level: the exposure frames' image WCS was
  rotated before the catalogs were fit, which
  ``frame_roll_lineage.tile_frame_roll_state`` verifies from the tile table's
  per-exposure input list.  Each tile records ``roll_source`` (``catalog``,
  ``frame``, or ``None`` with ``roll_reason``) in the provenance.  A build whose
  tiles mix rolled and raw is refused, as is a tile that carries both.

Astrometric gate (REQUIRED, before any dedup decision): every pair of tiles
whose footprints overlap is checked reference-free, pairwise, with
``jwst_gc_pipeline.photometry.interframe_overlap.pairwise_overlap_offsets``
(offset-histogram stacking, window-swept -- never a nearest-neighbour median
against a dense catalog; CLAUDE.md Astrometry Rule #1).  A pair that overlaps
and is not cleanly tied within ``DEFAULT_OVERLAP_TOL_MAS`` (30 mas) REFUSES the
build, naming the pair, unless overridden with a written reason
(``--allow-overlap-fail-reason``), which is stored in the provenance's
``gate_override`` block.

MIRI F770W is explicitly OUT OF SCOPE here -- see ``_miri_crossmatch_todo`` and
issue #956: a per-tile MIRI tie must be independently verified (swept
``measure_offset`` vs the joint F480M position list, contrast >= 5,
``confirm_windows=True``) before any MIRI source could be matched in; this
module only ever reads NIRCam ``..._qualcuts_oksep<proposal>.fits`` tiles.

Winner rule inside a cross-tile duplicate cluster (most-important first, each
criterion only breaks a tie left by the previous one):

1. most finite bands (``f212n``/``f480m`` ``flux_jy_*`` both finite beats one);
2. larger distance from its OWN tile's footprint edge -- computed from the
   convex hull of that tile's own source positions in a local tangent-plane
   projection centered on the tile (``edge_distance_arcsec``); a source near a
   tile's edge is covered by fewer exposures and is the less reliable of a
   duplicate pair even at equal band coverage;
3. lower F212N flux error (``eflux_jy_f212n``, Jy -- missing F212N sorts last);
4. lowest row index (deterministic final tie-break).

Input kind (``tile_kind``, #1283): ``m7_oksep`` (default) reads the m7
quality-cut row subsets described above.  ``m8_dedup`` reads every row of the
``basic_merged_*_m8_dedup_o<obsid>.fits`` tables, so an F212N-only source whose
F480M value comes from the m8 forced fit stays in the joint table with its
``forced_*`` and ``is_upper_limit_*`` columns; the default CMD selection is the
``cmd_default`` column (``photometry.cmd_default``).  The winner rule then
starts with ``cmd_default`` and ``n_filt_independent``, because after the forced
fill nearly every row has finite flux in both bands and the band count above
no longer separates a measured row from a forced-only one.

Saturated-neighbour flag (``m8_dedup`` only): ``satnbr_sep_<band>`` (arcsec to
the nearest other saturated source of the same tile, NaN beyond 5") and
``forced_satnbr_<band>`` (forced-filled rows within 1" of one).  After the #1284
neighbour-subtracted fill, a localised tail of forced rows within ~1" of a
saturated star is raised rather than lowered (wing/spike residual that
``near_saturated_*`` does not mark).  It is a flag, not a demotion: fluxes are
untouched.

First-Airy-ring flag (every build): ``halo_ring_<band>`` for F212N and F480M
marks an independent detection 1.4-1.8 PSF FWHM from a replaced saturated star
of the same tile and at least 3.0 mag fainter in the same band
(``halo_ring_columns``).  Computed from each tile's full table, like the
saturated-neighbour flag; the ``.prov.json`` ``halo_ring`` block records the
rule, the FWHM table (path + sha1) and the validation numbers.  The per-tile
m8 tables do not carry it.

One-frame-ghost flag (opt-in, ``--one-frame-ghosts``): ``one_frame_ghost_<band>``
for F212N and F480M marks an independent detection whose only matching fit is in
one exposure although others cover the position, and which either drifted more
than 2 px from its start or sits within 6 px of the detector edge
(``cmz.one_frame_ghosts``).  The numbers behind it are ``frame_drift_px_<band>``,
``frame_edge_px_<band>``, ``frame_nfound_<band>`` and ``frame_ncover_<band>``.
They are measured on the per-exposure tables that each tile table lists as its
inputs, so the phase and the spelling are the ones that were merged.  A missing
or rewritten input stops the build, as a failed overlap gate does; without the
option the columns are absent and the ``.prov.json`` ``one_frame_ghost`` entry
is null.  A flag, not a cut: no row, flux or position changes.

Undetected-row flags (every build, #1508): ``sky_clean_<band>``,
``satstar_gate_rejected_<band>``, ``satclip_corrected_<band>`` and
``clip_fallback_<band>`` are set to ``False`` on rows without a detection of
their own in the band (``reset_undetected_band_flags``); tables merged before
#1508 carry them as ``True`` there.  The counts are printed per tile and kept in
the ``.prov.json`` (``tiles.<obs>.undetected_flags_reset``).

Output: ``<out-dir>/<version-tag>/gctreasury10678_joint_nircam.{fits,parquet}``
plus a ``.prov.json`` sidecar recording input sha1s, the pipeline tag, the
per-tile ``roll_corrected`` flag, the overlap-gate results, the dedup
configuration, rows in/out per tile, and ``n_clusters``.  Refuses to overwrite
an existing output, and refuses to write under
``/blue/adamginsburg/adamginsburg/jwst/`` (issue #937).

Memory (~4.54M rows in / ~3.6M rows out x ~101 columns, full 66-pointing run of
the quality-cut m7 tables with the 0.1" connected-component dedup used then):
* match/dedup phase: one lightweight ~8-column float/str/int table for ALL
  66 pointings' rows at once (~4.54M rows x 8 columns x 8 bytes ~= 300 MB) plus
  the ``search_around_sky`` pair lists at the dedup radius (duplicates are a
  sizable fraction here -- ~20% of rows collapse -- but still far below O(N^2)
  pairs).
* gather phase: the final joint table itself, ~3.6M rows x ~101 columns,
  materialized once before writing -- this is the unavoidable floor, and the
  dominant cost: roughly 3.6M x 101 x 8 bytes ~= 2.9 GB of raw column payload,
  plus astropy/FITS overhead and the transient per-pointing full-table reads
  during gathering (each pointing read-and-discarded, so this does not
  accumulate across pointings, but the largest single pointing's full table is
  briefly held alongside the growing output list before the final ``vstack``).
  Budget ~6-8 GB peak RAM for the full 66-pointing run; the 4-tile smoke test
  in this PR used well under 1 GB.
"""
import argparse
import glob
import functools
import hashlib
import json
import os
import re

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table, vstack
from scipy.spatial import cKDTree

from jwst_gc_pipeline.cmz import catalog_assembly as CA
from jwst_gc_pipeline.cmz import one_frame_ghosts as OFG
from jwst_gc_pipeline.cmz.frame_roll_lineage import (
    per_exposure_inputs, tile_frame_roll_state)
from jwst_gc_pipeline.photometry.column_utils import fill_masked_bool_columns
from jwst_gc_pipeline.photometry.interframe_overlap import (
    DEFAULT_OVERLAP_TOL_MAS, pairwise_overlap_offsets)
from jwst_gc_pipeline.versioning.tags import get_pipeline_tag

DEFAULT_INPUT_DIR = '/orange/adamginsburg/jwst/gc-treasury/catalogs'
DEFAULT_OUTPUT_ROOT = '/orange/adamginsburg/jwst/gc-treasury/catalogs_joint'
OUT_STEM = 'gctreasury10678_joint_nircam'

# issue #937: this directory tree is forbidden for any pipeline OUTPUT (it is
# not the data root -- see memory note pipe-root-is-the-repo-not-the-data-root).
FORBIDDEN_OUTPUT_PREFIX = '/blue/adamginsburg/adamginsburg/jwst/'

# 0.83 FWHM of F212N (packaged FWHM table).  Cross-tile pairs of one star lie
# mostly within 40 mas; beyond that the pair density of the 68 December 2026 tiles
# is flat (chance pairs of neighbours).
DEFAULT_DEDUP_RADIUS_ARCSEC = 0.06

# NOTE: the input directory also carries 'basic_nrca_...'/'basic_nrcb_...'
# per-MODULE subset catalogs alongside the module-combined 'basic_merged_...'
# one, all three sharing the same obsid and the same qualcuts suffix (e.g.
# 'basic_merged_indivexp_photometry_tables_merged_resbgsub_m7_o040<suffix>.fits'
# next to 'basic_nrca_...' and 'basic_nrcb_...' siblings for the SAME o040).
# A glob on '*<suffix>.fits' matches all three; keying a dict by obsid then
# silently keeps whichever sorts LAST (alphabetically 'nrcb' > 'merged'),
# handing the module-only partial catalog to the joint build instead of the
# full tile.  Match 'basic_merged_' specifically.
#
# The suffix comes from the per-field registry
# (merge_catalogs._qualcuts_oksep_suffix), never a literal; see
# jwst_gc_pipeline/tests/test_no_hardcoded_qualcuts_token.py.
TREASURY_TARGET = 'gc-treasury'


@functools.lru_cache(maxsize=None)
def qualcuts_suffix(target=TREASURY_TARGET):
    """The quality-cut table suffix for ``target`` (10678 for gc-treasury).

    Imported lazily: merge_catalogs is a slow import, and only tile discovery
    needs it."""
    from jwst_gc_pipeline.photometry.merge_catalogs import (
        _qualcuts_oksep_suffix)
    return _qualcuts_oksep_suffix(target)


#: Which per-tile table the joint build reads (#1283).  ``m7_oksep`` is the
#: m7 quality-cut row subset (the original input); ``m8_dedup`` is every row of
#: the de-duplicated forced-fill table, with the default CMD selection carried
#: as the ``cmd_default`` column (``photometry.cmd_default``).
TILE_KIND_M7_OKSEP = 'm7_oksep'
TILE_KIND_M8_DEDUP = 'm8_dedup'
TILE_KINDS = (TILE_KIND_M7_OKSEP, TILE_KIND_M8_DEDUP)

#: Columns the ``m8_dedup`` winner rule reads, ahead of the band count.
CMD_DEFAULT_COL = 'cmd_default'
N_INDEP_COL = 'n_filt_independent'

#: Forced rows near a saturated source (``m8_dedup`` only).  After the #1284
#: neighbour-subtracted m8 fill, forced-band flux falls to ~0.5x on average, but
#: a localised tail within ~1" of a saturated star is raised instead: 70-162
#: firm (S/N >= 5) forced F480M rows per tile got >1.5x BRIGHTER on o063, o041,
#: o107, o118 and o139, none of them marked by ``near_saturated_*``.  They are
#: saturated-star wing/spike residual, already bright in the pre-#1284 table, not
#: new stars.  ``satnbr_sep_<band>`` is the distance (arcsec) to the nearest OTHER
#: saturated source of the same tile (NaN beyond ``SATNBR_MAX_SEP_ARCSEC``) and
#: ``forced_satnbr_<band>`` flags forced-filled rows within
#: ``SATNBR_RADIUS_ARCSEC`` of one.  A flag, not a demotion: fluxes are untouched.
SATNBR_RADIUS_ARCSEC = 1.0
SATNBR_MAX_SEP_ARCSEC = 5.0


def saturated_neighbour_sep_arcsec(ra_deg, dec_deg, saturated,
                                   max_sep_arcsec=SATNBR_MAX_SEP_ARCSEC):
    """Distance (arcsec) from every source to the nearest OTHER saturated source.

    A saturated source never counts as its own neighbour (it is excluded by
    index, not by distance, so a coincident duplicate row still counts).  NaN
    where no other saturated source lies within ``max_sep_arcsec`` or the tile
    has none.  Local tangent plane about the tile centroid; the cos(dec) error
    is relative to the SEPARATION (~1e-3), not the offset from the centroid.

    Only the sources passed in are searched.  The joint builder passes ONE
    tile's rows, so a saturated star just across a tile boundary is not seen:
    rows within ``max_sep_arcsec`` of a tile edge can under-report (the flag is
    a lower bound there).
    """
    ra = np.asarray(ra_deg, dtype=float)
    dec = np.asarray(dec_deg, dtype=float)
    saturated = np.asarray(saturated, dtype=bool)
    out = np.full(len(ra), np.nan)
    sat_idx = np.flatnonzero(saturated & np.isfinite(ra) & np.isfinite(dec))
    if sat_idx.size == 0:
        return out
    ok = np.isfinite(ra) & np.isfinite(dec)
    # centre on a point of the tile (not the median RA, which is wrong across
    # RA = 0/360) and wrap the offset into (-180, 180] so a tile straddling
    # RA = 0 does not push every separation past the cap.
    ra_ref, dec0 = float(ra[ok][0]), float(np.nanmedian(dec[ok]))
    dra = (ra - ra_ref + 180.0) % 360.0 - 180.0
    cosd = np.cos(np.deg2rad(dec0))
    xy = np.column_stack([dra * cosd * 3600.0, (dec - dec0) * 3600.0])
    tree = cKDTree(xy[sat_idx])
    k = min(2, sat_idx.size)
    dd, jj = tree.query(xy[ok], k=k, distance_upper_bound=max_sep_arcsec)
    dd = dd.reshape(-1, k)
    jj = jj.reshape(-1, k)
    rows = np.flatnonzero(ok)
    first_is_self = np.zeros(len(rows), dtype=bool)
    has_first = jj[:, 0] < sat_idx.size
    first_is_self[has_first] = sat_idx[jj[has_first, 0]] == rows[has_first]
    sep = dd[:, 0].copy()
    if k == 2:
        sep = np.where(first_is_self, dd[:, 1], sep)
    else:
        sep = np.where(first_is_self, np.inf, sep)
    out[rows] = np.where(np.isfinite(sep), sep, np.nan)
    return out


def forced_satnbr_columns(full, bands, radius_arcsec=SATNBR_RADIUS_ARCSEC,
                          max_sep_arcsec=SATNBR_MAX_SEP_ARCSEC):
    """``{column name: array}`` for one tile's FULL table (every row of the tile).

    Only bands with a ``forced_filled_<band>`` column get columns.  Such a band
    must also carry ``is_saturated_<band>`` and ``replaced_saturated_<band>``;
    their absence is an incomplete table, so it raises rather than flagging
    nothing.  Saturated = ``is_saturated | replaced_saturated``, the definition
    the #1284 fleet check used.
    """
    ra = np.asarray(full['skycoord_ref'].ra.deg, dtype=float)
    dec = np.asarray(full['skycoord_ref'].dec.deg, dtype=float)
    cols = {}
    for band in bands:
        if f'forced_filled_{band}' not in full.colnames:
            continue
        missing = [c for c in (f'is_saturated_{band}', f'replaced_saturated_{band}')
                   if c not in full.colnames]
        if missing:
            raise KeyError(
                f'forced_filled_{band} is present but {missing} is not; the '
                f'saturated-neighbour flag cannot be computed from this table')
        sat = np.zeros(len(full), dtype=bool)
        for c in (f'is_saturated_{band}', f'replaced_saturated_{band}'):
            sat |= np.asarray(np.ma.filled(full[c], False), dtype=bool)
        forced = np.asarray(np.ma.filled(full[f'forced_filled_{band}'], False),
                            dtype=bool)
        sep = saturated_neighbour_sep_arcsec(ra, dec, sat, max_sep_arcsec)
        with np.errstate(invalid='ignore'):
            near = forced & (sep < radius_arcsec)
        cols[f'satnbr_sep_{band}'] = sep.astype(np.float32)
        cols[f'forced_satnbr_{band}'] = near
    return cols


#: First-Airy-ring flag (``halo_ring_<band>``).  On o063, 147 F212N and 55 F480M
#: per-band detections within 2 FWHM of a replaced saturated star have no
#: counterpart in two independent catalogs, against 9 and 4 expected from the
#: field rate at the same magnitude; they bunch at 1.5-2.0 FWHM and 3-5 mag
#: fainter than the star, i.e. on its first diffraction ring.  The rule was
#: fixed on o063 before it was applied to a second tile (o129) and counted on
#: the fleet; see ``HALO_RING_VALIDATION``.  A flag, not a demotion: no row is removed.
HALO_RING_BANDS = ('f212n', 'f480m')
HALO_RING_R_LO_FWHM = 1.4   # inclusive
HALO_RING_R_HI_FWHM = 1.8   # exclusive
HALO_RING_DM_MIN = 3.0      # inclusive: m_row - m_star >= 3.0, same band
HALO_RING_RULE = (f'{HALO_RING_R_LO_FWHM} <= sep/FWHM_b < {HALO_RING_R_HI_FWHM} '
                  f'and m_b(row) - m_b(star) >= {HALO_RING_DM_MIN}')
#: Field tree whose ``reduction/fwhm_table.ecsv`` (if any) overrides the
#: packaged FWHM table -- the same lookup ``replace_saturated`` uses.
TREASURY_BASEPATH = os.path.dirname(DEFAULT_INPUT_DIR)
#: Precision / recall of the rule on the two test tiles, at the FWHM-table
#: values (0.072" / 0.162"), quoted in the release README.  Measured offline
#: (o063: bench arm at pin 1694d3ce + SATSTAR_INFIELD_DEDUP=cofit_residual, the
#: v1.10 fleet recipe; o129: main 47419b35), rows inside the band's i2d
#: footprint only.
HALO_RING_VALIDATION = dict(
    method=(
        'A flagged row with no counterpart within 0.05" in either of two '
        'independent catalogs is "unmatched".  precision = unmatched / flagged; '
        'the comparison catalogs may share ring artifacts, so it is a lower '
        'bound on the spurious fraction.  recall = (unmatched flagged - the '
        'number expected from the field rate at the same magnitude) / (the '
        'excess of unmatched detections within 2 FWHM of a replaced saturated '
        'star).'),
    tiles={
        'o063': dict(
            references='DOLPHOT + CrowdPhot',
            f212n=dict(flagged=237, unmatched=85, precision=0.36, recall=0.69),
            f480m=dict(flagged=71, unmatched=32, precision=0.45, recall=0.68)),
        'o063_alt': dict(
            references='CrowdPhot + peppar',
            f212n=dict(flagged=237, unmatched=57, precision=0.24, recall=0.64),
            f480m=dict(flagged=71, unmatched=42, precision=0.59, recall=0.73)),
        'o129': dict(
            references='CrowdPhot + peppar',
            f212n=dict(flagged=44, unmatched=13, precision=0.30, recall=0.77),
            # 2 of 4 flagged, against an excess of 1.8 rows: too few for a recall
            f480m=dict(flagged=4, unmatched=2, precision=0.50, recall=None)),
    },
    # the FWHM the numbers above were measured with (the build's own FWHM can
    # differ if the table changes; the README prints both)
    fwhm_arcsec={'f212n': 0.072, 'f480m': 0.162},
    note=('rule fixed on o063 before the o129 and fleet tests '
          '(IMPROVE_satstar.md, 2026-12-27)'),
)


class HaloRingConsistencyError(RuntimeError):
    """A joint row carries ``halo_ring_<band>`` True for a band value the flag
    cannot describe (non-finite, forced-filled or itself a saturated star)."""


def halo_ring_fwhm(bands, basepath=TREASURY_BASEPATH):
    """``({band: FWHM arcsec}, table_path)`` from the PSF-FWHM table
    (``merge_catalogs._band_fwhm_arcsec``).  No fallback: a band the table
    lacks raises, so the radii are never a silent hardcoded guess."""
    from jwst_gc_pipeline.photometry.merge_catalogs import _band_fwhm_arcsec
    from jwst_gc_pipeline.photometry.naming import _instrument_override
    from jwst_gc_pipeline.reduction.fwhm import fwhm_table_path
    fwhm = {}
    for band in bands:
        val = _band_fwhm_arcsec(band, basepath)
        if val is None or not np.isfinite(val) or val <= 0:
            raise KeyError(f'no PSF FWHM for {band!r} in the FWHM table; the '
                           f'halo-ring radii cannot be set')
        fwhm[band] = float(val)
    return fwhm, fwhm_table_path(basepath, _instrument_override())


def _float_array(col):
    """Column -> float ndarray with masked entries as NaN (numpy masked or
    astropy ``Masked`` input)."""
    mask = None
    if hasattr(col, "unmasked") and hasattr(col, "mask"):
        mask = np.asarray(col.mask, dtype=bool)
        col = col.unmasked
    arr = np.asarray(np.ma.filled(np.ma.asarray(col, dtype=float), np.nan))
    if mask is not None:
        arr = np.where(mask, np.nan, arr)
    return arr


def _bool_array(col):
    """Column -> bool ndarray; masked entries are False, and a float-typed flag
    is True only where it is finite and > 0 (a NaN must not read as True)."""
    arr = np.ma.asarray(col)
    if arr.dtype.kind == 'f':
        vals = np.ma.filled(arr, np.nan)
        with np.errstate(invalid='ignore'):
            return np.isfinite(vals) & (vals > 0)
    return np.asarray(np.ma.filled(arr.astype(bool), False), dtype=bool)


def _band_radec(full, band):
    """Per-band position (deg) -- ``skycoord_<band>`` as a SkyCoord column or as
    the flat ``skycoord_<band>.ra``/``.dec`` pair."""
    name = f'skycoord_{band}'
    if name in full.colnames:
        sc = full[name]
        return _float_array(sc.ra.deg), _float_array(sc.dec.deg)
    if f'{name}.ra' in full.colnames and f'{name}.dec' in full.colnames:
        return _float_array(full[f'{name}.ra']), _float_array(full[f'{name}.dec'])
    raise KeyError(name)


def _band_present(full, band):
    return any(c in full.colnames for c in (f'flux_{band}', f'flux_jy_{band}'))


def halo_ring_flags(ra_deg, dec_deg, flux, star, candidate, fwhm_arcsec,
                    r_lo_fwhm=HALO_RING_R_LO_FWHM, r_hi_fwhm=HALO_RING_R_HI_FWHM,
                    dm_min=HALO_RING_DM_MIN):
    """Boolean array: True where a candidate row lies at
    ``r_lo_fwhm <= sep/FWHM < r_hi_fwhm`` from some ``star`` row and is at
    least ``dm_min`` mag fainter than it (``-2.5 log10(flux/flux_star)``).

    All inputs are one band of one tile.  A star needs a finite position and
    a finite flux > 0, and so does a candidate; a row that is both is treated
    as a star only.  Separations are great-circle (``search_around_sky``).
    """
    ra = np.asarray(ra_deg, dtype=float)
    dec = np.asarray(dec_deg, dtype=float)
    flux = np.asarray(flux, dtype=float)
    with np.errstate(invalid='ignore'):
        ok = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(flux) & (flux > 0)
    s_idx = np.flatnonzero(ok & np.asarray(star, dtype=bool))
    c_idx = np.flatnonzero(ok & ~np.asarray(star, dtype=bool)
                           & np.asarray(candidate, dtype=bool))
    out = np.zeros(len(ra), dtype=bool)
    if s_idx.size == 0 or c_idx.size == 0:
        return out
    c_star = SkyCoord(ra[s_idx] * u.deg, dec[s_idx] * u.deg)
    c_cand = SkyCoord(ra[c_idx] * u.deg, dec[c_idx] * u.deg)
    # search a little past r_hi, then cut exactly: the KD-tree's chord radius
    # must not decide a boundary case
    i_star, i_cand, d2, _ = c_cand.search_around_sky(
        c_star, 1.01 * r_hi_fwhm * fwhm_arcsec * u.arcsec)
    if i_cand.size == 0:
        return out
    sep_fwhm = d2.arcsec / fwhm_arcsec
    dm = -2.5 * np.log10(flux[c_idx][i_cand] / flux[s_idx][i_star])
    hit = (sep_fwhm >= r_lo_fwhm) & (sep_fwhm < r_hi_fwhm) & (dm >= dm_min)
    out[c_idx[np.unique(i_cand[hit])]] = True
    return out


def halo_ring_columns(full, bands, fwhm):
    """``({column name: array}, {band: n flagged | None})`` for one tile's FULL
    table (every row of the tile), one ``halo_ring_<band>`` per band of
    ``bands`` that is in ``HALO_RING_BANDS``.

    * star: ``replaced_saturated_<band>`` only.  ``is_saturated_<band>``
      without a replacement is NOT a star here: its flux is the standard fit
      of a core-clipped profile (too faint), which would understate the
      contrast to its ring.
    * candidate: not a star, and not ``forced_filled_<band>`` (forced values
      are measured at a position fixed by another band; the rule was measured
      on independent detections only).
    * contrast: ``flux_<band>`` of the row and of the star, same band -- a row
      without a finite ``flux_<band>`` is never flagged in that band, and no
      other band is used.
    * separation: ``skycoord_<band>`` (the band's own fitted position).

    A tile without the band at all gets an all-False column (count ``None``);
    a tile that has the band but lacks ``flux_<band>``, ``skycoord_<band>`` or
    ``replaced_saturated_<band>`` is incomplete, so it raises.
    """
    cols, counts = {}, {}
    n = len(full)
    for band in bands:
        if band not in HALO_RING_BANDS:
            continue
        name = f'halo_ring_{band}'
        if not _band_present(full, band):
            cols[name] = np.zeros(n, dtype=bool)
            counts[band] = None
            continue
        missing = [c for c in (f'flux_{band}', f'replaced_saturated_{band}')
                   if c not in full.colnames]
        try:
            ra, dec = _band_radec(full, band)
        except KeyError:
            missing.append(f'skycoord_{band}')
        if missing:
            raise KeyError(f'{band} is present but {missing} is not; the '
                           f'halo-ring flag cannot be computed from this table')
        star = _bool_array(full[f'replaced_saturated_{band}'])
        cand = np.ones(n, dtype=bool)
        if f'forced_filled_{band}' in full.colnames:
            cand &= ~_bool_array(full[f'forced_filled_{band}'])
        flag = halo_ring_flags(ra, dec, _float_array(full[f'flux_{band}']),
                               star, cand, fwhm[band])
        cols[name] = flag
        counts[band] = int(flag.sum())
    return cols, counts


def check_halo_ring_rows(table, bands):
    """Raise ``HaloRingConsistencyError`` if any ``halo_ring_<band>`` True sits
    on a row whose band value the flag cannot describe: non-finite
    ``flux_<band>``, ``forced_filled_<band>`` or ``replaced_saturated_<band>``.
    Guards the per-tile compute + survivor gather pairing (a flag from one
    tile's row must never land on another tile's band values)."""
    bad = {}
    for band in bands:
        name = f'halo_ring_{band}'
        if name not in table.colnames:
            continue
        flag = _bool_array(table[name])
        if f'flux_{band}' in table.colnames:
            wrong = ~np.isfinite(_float_array(table[f'flux_{band}']))
        else:
            wrong = np.ones(len(table), dtype=bool)
        for c in (f'forced_filled_{band}', f'replaced_saturated_{band}'):
            if c in table.colnames:
                wrong |= _bool_array(table[c])
        nbad = int(np.sum(flag & wrong))
        if nbad:
            bad[band] = nbad
    if bad:
        raise HaloRingConsistencyError(
            f'halo_ring set on rows whose band value is non-finite, forced or '
            f'a saturated star: {bad}')


#: How often other tools list a flagged row, quoted in the provenance and the
#: release README.  ``by_mag``: range of ``mag_vega_<band>`` -> [flagged, listed].
#: Measured by ``cmz.one_frame_ghost_shares`` on the tables named in ``tables``,
#: not on those of a later rebuild: for a release made from other tables, run it
#: again on them (see RELEASE_DEPLOYMENT_CHECKLIST.md).
ONE_FRAME_GHOST_VALIDATION = dict(
    method=(
        'A flagged row is "listed" when peppar, CrowdPhot or jwst1pass has a '
        'source within 40 mas (F212N) or 50 mas (F480M) and 0.7 mag of it.  '
        'These tools use the same images, so a listed row is a PSF-like source '
        'in them, not necessarily a star.'),
    tables=('the 2026 December m8_dedup tables with their m7 fits, not on later '
            'versions of those tables'),
    tiles=['o065', 'o066', 'o071', 'o072', 'o073', 'o086', 'o112'],
    by_mag=dict(
        f212n={'14-16': [43, 4], '16-18': [397, 28], '18-19': [772, 110],
               '19-20': [1168, 297], '20-21': [1216, 501]},
        f480m={'13-15': [148, 13], '15-16': [345, 19], '16-17': [945, 126],
               '17-19': [2561, 703]}),
    # rows of the same magnitudes, flagged or not: [all, flagged]
    not_listed=dict(f212n=[64468, 2656], f480m=[48670, 3138]),
    listed=dict(f212n=[2142740, 940], f480m=[906776, 861]),
)

#: Numbers behind ``one_frame_ghost_<band>``: column prefix -> (key of
#: ``one_frame_ghosts.measure_one_frame_fits``, dtype, value of an untested row).
ONE_FRAME_GHOST_NUMBERS = {
    'frame_drift_px': ('drift', np.float32, np.nan),
    'frame_edge_px': ('edge', np.float32, np.nan),
    'frame_nfound': ('nfound', np.int16, -1),
    'frame_ncover': ('ncover', np.int16, -1),
}


def one_frame_ghost_inputs(tile_path, bands):
    """``{band: [per-exposure catalog paths]}`` behind ``tile_path`` for the
    bands of ``bands`` that the table carries
    (``frame_roll_lineage.per_exposure_inputs``, which raises when an input is
    missing or was rewritten).

    Raises ``OneFrameGhostError`` when two inputs of a band are spellings of
    one exposure: it would count twice in ``nfound`` and ``ncover``.
    """
    from jwst_gc_pipeline.photometry.naming import strip_perframe_label
    inputs = per_exposure_inputs(tile_path)
    out = {}
    for band in bands:
        paths = inputs.get(band[1:4])
        if paths is None:
            continue
        frames = [strip_perframe_label(p) for p in paths]
        if len(set(frames)) != len(frames):
            twice = sorted({f for f in frames if frames.count(f) > 1})
            raise OFG.OneFrameGhostError(
                f'{tile_path}: {len(twice)} exposure(s) of {band} are listed '
                f'under two spellings, e.g. {twice[0]}')
        out[band] = paths
    return out


def one_frame_ghost_columns(full, bands, inputs):
    """``({column name: array}, {band: counts | None})`` for one tile's FULL
    table: ``one_frame_ghost_<band>`` and the numbers behind it
    (``ONE_FRAME_GHOST_NUMBERS``) for every band of ``bands``.

    Tested rows have a finite ``skycoord_<band>`` and ``flux_<band>`` > 0 and
    are not ``is_saturated_<band>``, ``replaced_saturated_<band>`` (their
    photometry is not a fit of the per-exposure tables) or
    ``forced_filled_<band>`` (no fit of their own).  Untested rows are not
    flagged, with NaN drift and edge and -1 counts.

    A tile without the band gets untested rows only (counts ``None``).  A tile
    that has the band but lacks a column the selection needs raises, and so
    does a band where fewer than ``one_frame_ghosts.MIN_MATCHED_FRACTION`` of
    the tested rows have a matching fit in any exposure.
    """
    cols, counts = {}, {}
    n = len(full)
    for band in bands:
        for prefix, (_, dtype, untested) in ONE_FRAME_GHOST_NUMBERS.items():
            cols[f'{prefix}_{band}'] = np.full(n, untested, dtype=dtype)
        cols[f'one_frame_ghost_{band}'] = np.zeros(n, dtype=bool)
        counts[band] = None
        if not _band_present(full, band):
            continue
        flags = (f'is_saturated_{band}', f'replaced_saturated_{band}')
        missing = [c for c in (f'flux_{band}',) + flags if c not in full.colnames]
        try:
            ra, dec = _band_radec(full, band)
        except KeyError:
            missing.append(f'skycoord_{band}')
        if missing:
            raise KeyError(f'{band} is present but {missing} is not; the '
                           f'one-frame-ghost flag cannot be computed from this '
                           f'table')
        flux = _float_array(full[f'flux_{band}'])
        with np.errstate(invalid='ignore'):
            test = (np.isfinite(ra) & np.isfinite(dec) & np.isfinite(flux)
                    & (flux > 0))
        for c in flags + (f'forced_filled_{band}',):
            if c in full.colnames:
                test &= ~_bool_array(full[c])
        rows = np.flatnonzero(test)
        numbers, info = OFG.measure_one_frame_fits(
            ra[rows], dec[rows], flux[rows], inputs[band])
        n_unmatched = int(np.sum(numbers['nfound'] == 0))
        if n_unmatched > (1 - OFG.MIN_MATCHED_FRACTION) * len(rows):
            raise OFG.OneFrameGhostError(
                f'{band}: {n_unmatched} of {len(rows)} rows have no matching fit '
                f'in any of the {info["n_frames"]} exposures; the per-exposure '
                f'tables do not describe this table')
        for prefix, (key, dtype, _) in ONE_FRAME_GHOST_NUMBERS.items():
            cols[f'{prefix}_{band}'][rows] = numbers[key].astype(dtype)
        rule_a, rule_b = _one_frame_ghost_rule_of(cols, band)
        cols[f'one_frame_ghost_{band}'] = rule_a | rule_b
        counts[band] = dict(
            n_tested=len(rows), n_unmatched=n_unmatched,
            n_flagged=int(np.sum(rule_a | rule_b)),
            n_rule_a=int(rule_a.sum()), n_rule_b=int(rule_b.sum()), **info)
    return cols, counts


def _one_frame_ghost_rule_of(table, band):
    """The rule applied to the number columns of ``table`` (what a reader of
    the catalog can redo)."""
    return OFG.one_frame_ghost_rule(
        *(table[f'{prefix}_{band}'] for prefix in ONE_FRAME_GHOST_NUMBERS))


def check_one_frame_ghost_rows(table, bands):
    """Raise ``OneFrameGhostError`` if a joint row's ``one_frame_ghost_<band>``
    does not follow from its own number columns, or is True where the band value
    is non-finite, forced or saturated (see ``check_halo_ring_rows``)."""
    for band in bands:
        flag = _bool_array(table[f'one_frame_ghost_{band}'])
        rule_a, rule_b = _one_frame_ghost_rule_of(table, band)
        if f'flux_{band}' in table.colnames:
            wrong = ~np.isfinite(_float_array(table[f'flux_{band}']))
        else:
            wrong = np.ones(len(table), dtype=bool)
        for c in ('forced_filled', 'is_saturated', 'replaced_saturated'):
            if f'{c}_{band}' in table.colnames:
                wrong |= _bool_array(table[f'{c}_{band}'])
        n_rule = int(np.sum(flag != (rule_a | rule_b)))
        n_wrong = int(np.sum(flag & wrong))
        if n_rule or n_wrong:
            raise OFG.OneFrameGhostError(
                f'one_frame_ghost_{band}: {n_rule} row(s) disagree with their '
                f'own numbers, {n_wrong} flagged row(s) have a non-finite, '
                f'forced or saturated value')


def _check_tile_kind(tile_kind):
    if tile_kind not in TILE_KINDS:
        raise ValueError(f'tile_kind must be one of {TILE_KINDS}, got {tile_kind!r}')


def _tile_re(suffix, tile_kind=TILE_KIND_M7_OKSEP):
    _check_tile_kind(tile_kind)
    if tile_kind == TILE_KIND_M8_DEDUP:
        # the `basic_merged_` anchor keeps the nrca/nrcb partial tiles out
        return re.compile(
            r'^basic_merged_.*_m8_dedup_o(?P<obsid>\d+)\.fits$')
    return re.compile(
        r'^basic_merged_.*_o(?P<obsid>\d+)' + re.escape(suffix) + r'\.fits$')


_FLUX_JY_RE = re.compile(r'^flux_jy_(?P<band>.+)$')

REF_RA_COL = 'skycoord_ref.ra'
REF_DEC_COL = 'skycoord_ref.dec'


class MixedRollCorrectionError(ValueError):
    """Raised when the input tiles mix roll-corrected and raw catalogs."""


class DoubleRollCorrectionError(ValueError):
    """A tile carries the roll twice: catalog-level and frame-level."""


class OverlapGateError(RuntimeError):
    """Raised when a cross-tile overlap pair fails the astrometric gate."""


class OutputRefusedError(RuntimeError):
    """Raised when the output path is forbidden or already exists."""


# ---------------------------------------------------------------------------
# Tile discovery and per-tile metadata
# ---------------------------------------------------------------------------
def discover_tile_paths(input_dir, obsids=None, tile_kind=TILE_KIND_M7_OKSEP):
    """Return ``{obsid: path}`` for every ``..._qualcuts_oksep<proposal>.fits`` tile
    in ``input_dir``, optionally restricted to ``obsids`` (an iterable of
    3-digit-or-wider obsid strings, e.g. ``['040', '041']`` -- the smoke-test
    subsetting hook; a full production run omits it).

    With ``tile_kind='m8_dedup'`` the tiles are the
    ``basic_merged_*_m8_dedup_o<obsid>.fits`` tables instead."""
    _check_tile_kind(tile_kind)
    suffix = qualcuts_suffix()
    tile_re = _tile_re(suffix, tile_kind)
    if tile_kind == TILE_KIND_M8_DEDUP:
        pattern = 'basic_merged_*_m8_dedup_o*.fits'
    else:
        pattern = f'basic_merged_*{suffix}.fits'
    paths = sorted(glob.glob(os.path.join(input_dir, pattern)))
    out = {}
    for p in paths:
        m = tile_re.search(os.path.basename(p))
        if not m:
            continue
        obsid = m.group('obsid')
        if obsids is not None and obsid not in set(obsids):
            continue
        out[obsid] = p
    if not out:
        raise FileNotFoundError(
            f'no {tile_kind} tiles ({pattern}) found in {input_dir!r} '
            f'(obsids filter={obsids!r})')
    return dict(sorted(out.items()))


def _sha1_file(path, chunk=1 << 20):
    h = hashlib.sha1()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(chunk), b''):
            h.update(block)
    return h.hexdigest()


def _header_roll_corrected(path):
    """Read the ``ROLLCCAT`` card (PR #1006) from a tile's PRIMARY or table
    HDU header. Returns ``False`` (not an error) if the card is absent -- every
    tile written before that PR merges has no such card, and that absence IS
    the correct ``roll_corrected=False`` answer, not a missing-data condition."""
    with fits.open(path, memmap=True) as hdul:
        for hdu in hdul:
            if 'ROLLCCAT' in hdu.header:
                return bool(hdu.header['ROLLCCAT'])
    return False


def _tile_pipeline_tag(path):
    """The per-tile GCTAG stamped by the pipeline run that produced it (its own
    provenance), distinct from this module's own ``get_pipeline_tag()``."""
    with fits.open(path, memmap=True) as hdul:
        for hdu in hdul:
            if 'GCTAG' in hdu.header:
                return str(hdu.header['GCTAG'])
    return 'unknown'


def _header_roll_table_provenance(path):
    """``(ROLLCTAB, ROLLCVER)`` from a tile's PRIMARY or table HDU header, or
    ``(None, None)`` if either card is absent.

    ``jwst_gc_pipeline.astrometry.catalog_roll_correction`` stamps both on
    every roll-corrected catalog (``ROLLCTAB``: ``'sha1:<12hex>'`` of the
    ``roll_corrections.csv`` CONTENT that corrected it; ``ROLLCVER``: the code
    version that ran). Recorded per tile in the joint-catalog provenance so
    the release gate can verify which table version corrected which tile --
    PR #1091 review, Blocking 2: the 68 real input tiles were corrected with
    SIX different table versions, invisible to the gate until this landed.
    """
    with fits.open(path, memmap=True) as hdul:
        for hdu in hdul:
            if 'ROLLCTAB' in hdu.header or 'ROLLCVER' in hdu.header:
                rollctab = hdu.header.get('ROLLCTAB')
                rollcver = hdu.header.get('ROLLCVER')
                return (str(rollctab) if rollctab is not None else None,
                       str(rollcver) if rollcver is not None else None)
    return (None, None)


def _header_roll_upstream_provenance(path):
    """``(ROLLCUTG, ROLLCUPV)`` from a tile's PRIMARY or table HDU header, or
    ``(None, None)`` if the cards are absent (#1269).

    The FITS write that applies a roll correction re-stamps ``GCTAG`` and
    ``GCPIPEV`` with the roll-correction run's own values, so for a rolled tile
    they no longer name the run that produced the photometry.
    ``catalog_roll_correction`` keeps the producer's values in ``ROLLCUTG`` and
    ``ROLLCUPV``.  Tiles rolled before that change carry neither card.  The
    gate in ``stage_release`` still compares ``GCTAG`` (``tile_pipeline_tag``),
    so these are recorded beside it, not in its place."""
    with fits.open(path, memmap=True) as hdul:
        for hdu in hdul:
            if 'ROLLCUTG' in hdu.header or 'ROLLCUPV' in hdu.header:
                utg = hdu.header.get('ROLLCUTG')
                upv = hdu.header.get('ROLLCUPV')
                return (str(utg) if utg is not None else None,
                        str(upv) if upv is not None else None)
    return (None, None)


def tile_roll(path, obsid):
    """How the tile at ``path`` carries the field roll.

    Returns ``dict(roll_corrected, roll_source, frame_roll, roll_reason)``.
    ``roll_source`` is ``'catalog'`` (``ROLLCCAT``), ``'frame'`` (verified
    chain to rolled exposure frames; ``frame_roll`` is that record) or ``None``
    (not verified rolled; ``roll_reason`` says why).  Raises
    ``DoubleRollCorrectionError`` for a tile with ``ROLLCCAT`` whose merged
    per-exposure catalogs carry a roll too (whether or not the frames still
    verify), and ``InconsistentFrameRollError`` for one whose inputs
    disagree."""
    by_catalog = _header_roll_corrected(path)
    frame = tile_frame_roll_state(path, obsid)
    if by_catalog and frame.inputs_arcsec is not None:
        raise DoubleRollCorrectionError(
            f'tile {obsid} ({path}) carries ROLLCCAT and was also fit on rolled '
            f'frames ({frame.inputs_arcsec} arcsec): the roll is applied twice')
    if by_catalog:
        return dict(roll_corrected=True, roll_source='catalog',
                    frame_roll=None, roll_reason=None)
    if frame.rolled:
        return dict(roll_corrected=True, roll_source='frame',
                    frame_roll=frame.record, roll_reason=None)
    return dict(roll_corrected=False, roll_source=None, frame_roll=None,
                roll_reason=frame.reason)


def discover_bands(colnames):
    """Bands present in a tile's schema, discovered from ``flux_jy_<band>``
    column names (NOT hardcoded -- a schema change becomes visible instead of
    silently mismatched)."""
    bands = sorted(m.group('band') for c in colnames
                   for m in [_FLUX_JY_RE.match(c)] if m)
    if not bands:
        raise KeyError(
            "no 'flux_jy_<band>' columns found; cannot discover bands")
    return bands


def assert_no_mixed_roll_correction(tile_roll_flags, reasons=None):
    """``tile_roll_flags``: ``{obsid: bool}``. Raise if the set mixes True/False
    -- either every tile in this run comes from the roll-corrected directory,
    or none does; a silent mix would merge a corrected tile against a raw one
    as though they shared a frame.  ``reasons`` (``{obsid: str}``) says why a
    tile was not verified as rolled."""
    values = set(tile_roll_flags.values())
    if len(values) > 1:
        corrected = sorted(o for o, v in tile_roll_flags.items() if v)
        raw = sorted(o for o, v in tile_roll_flags.items() if not v)
        why = ''.join(f'\n  tile {o}: {reasons[o]}' for o in raw[:10]
                      if reasons and reasons.get(o))
        raise MixedRollCorrectionError(
            f'mixed roll-corrected input: {len(corrected)} tile(s) '
            f'roll-corrected ({corrected[:10]}{"..." if len(corrected) > 10 else ""}), '
            f'{len(raw)} tile(s) raw ({raw[:10]}{"..." if len(raw) > 10 else ""}). '
            f'Point --input-dir at either an all-corrected or an all-raw '
            f'directory, never a mix.{why}')


# ---------------------------------------------------------------------------
# Edge distance (winner-rule criterion 2)
# ---------------------------------------------------------------------------
def edge_distance_arcsec(ra_deg, dec_deg):
    """Distance (arcsec) of each of a tile's OWN sources from the tile's own
    footprint edge, via the convex hull of its own positions in a local
    tangent-plane projection centered on the tile's centroid.

    Chosen over a bounding-box because the 10678 tiles are not axis-aligned on
    the sky (``footprints_gc-treasury_*.json`` footprints are rotated
    quadrilaterals): a bounding box computed in RA/Dec would call a source near
    a ROTATED edge "deep interior". The convex hull of the tile's own star
    positions tracks the actual (possibly rotated) footprint boundary that
    matters for "how many overlapping exposures cover this point" -- which is
    the reliability signal this criterion is a proxy for.

    Positive = inside the hull, by that many arcsec from the nearest facet;
    negative = outside (can occur for a source right at the convex hull
    boundary due to floating point, or if the hull degenerates -- see fallback
    below). Only the RELATIVE ordering of this value is used by the winner
    rule, so a a few-mas edge case does not need to be exactly right, just
    directionally consistent.
    """
    import scipy.spatial

    ra_deg = np.asarray(ra_deg, dtype=float)
    dec_deg = np.asarray(dec_deg, dtype=float)
    n = len(ra_deg)
    if n < 3:
        return np.zeros(n)
    dec0 = float(np.mean(dec_deg))
    ra0 = float(np.mean(ra_deg))
    cosd = max(np.cos(np.radians(dec0)), 1e-6)
    x = (ra_deg - ra0) * cosd * 3600.0   # arcsec, tangent-plane
    y = (dec_deg - dec0) * 3600.0
    pts = np.column_stack([x, y])
    try:
        hull = scipy.spatial.ConvexHull(pts)
    except scipy.spatial.QhullError:
        # degenerate (collinear / near-collinear) point set: fall back to a
        # bounding-box margin in the same tangent frame, which is still a
        # valid (if cruder) "distance from the footprint edge".
        margin = np.minimum.reduce([
            x - x.min(), x.max() - x, y - y.min(), y.max() - y])
        return margin
    A = hull.equations[:, :-1]   # unit facet normals
    b = hull.equations[:, -1]
    # Qhull convention: A.x + b <= 0 for interior points: signed distance to
    # facet i (positive = inside) is -(A_i . x + b_i); the nearest facet sets
    # the distance-from-edge.
    signed = -(pts @ A.T + b[None, :])
    return signed.min(axis=1)


# ---------------------------------------------------------------------------
# Lightweight per-row match table (RA/Dec + the winner-rule inputs only)
# ---------------------------------------------------------------------------
def _load_match_rows(path, obsid, bands, tile_kind=TILE_KIND_M7_OKSEP):
    """Read ONLY the columns the match/dedup decision needs, via a memmapped
    FITS open so untouched columns are never paged into RAM. Returns a plain
    dict of numpy arrays (length = number of rows in this tile).

    For ``tile_kind='m8_dedup'`` the dict also carries ``cmd_default`` and
    ``n_indep`` (the winner rule's first two criteria); a tile without the
    ``cmd_default`` column has not been through
    ``scripts/reduction/add_cmd_default_flag.py`` and is refused."""
    with fits.open(path, memmap=True) as hdul:
        data = hdul[1].data
        ra = np.asarray(data[REF_RA_COL], dtype=float)
        dec = np.asarray(data[REF_DEC_COL], dtype=float)
        n = len(ra)
        finite = np.zeros((len(bands), n), dtype=bool)
        for i, band in enumerate(bands):
            col = f'flux_jy_{band}'
            if col in data.columns.names:
                finite[i] = np.isfinite(np.asarray(data[col], dtype=float))
        n_bands = finite.sum(axis=0)
        f212_err_col = 'eflux_jy_f212n'
        if f212_err_col in data.columns.names:
            f212_err = np.asarray(data[f212_err_col], dtype=float)
            f212_err = np.where(np.isfinite(f212_err), f212_err, np.inf)
        else:
            f212_err = np.full(n, np.inf)
        if tile_kind == TILE_KIND_M8_DEDUP:
            if CMD_DEFAULT_COL not in data.columns.names:
                raise KeyError(
                    f'{path}: no {CMD_DEFAULT_COL!r} column; run '
                    f'scripts/reduction/add_cmd_default_flag.py on this '
                    f'directory first')
            cmd_default = np.asarray(data[CMD_DEFAULT_COL], dtype=bool)
            if N_INDEP_COL in data.columns.names:
                n_indep = np.nan_to_num(
                    np.asarray(data[N_INDEP_COL], dtype=float), nan=0.0)
            else:
                n_indep = np.zeros(n)
    edge_dist = edge_distance_arcsec(ra, dec)
    rows = dict(ra=ra, dec=dec, n_bands=n_bands, edge_dist=edge_dist,
                f212_err=f212_err, obsid=np.full(n, obsid, dtype=object),
                tile_row=np.arange(n, dtype=np.int64))
    if tile_kind == TILE_KIND_M8_DEDUP:
        rows.update(cmd_default=cmd_default, n_indep=n_indep)
    return rows


def build_match_table(tile_paths, bands, tile_kind=TILE_KIND_M7_OKSEP):
    """Stack every tile's lightweight match rows into one table, carrying
    ``obsid`` + ``tile_row`` so a surviving GLOBAL row can be traced back to
    its exact (file, row) for the gather phase."""
    chunks = [_load_match_rows(p, obsid, bands, tile_kind)
             for obsid, p in tile_paths.items()]
    t = Table()
    keys = ['ra', 'dec', 'n_bands', 'edge_dist', 'f212_err', 'obsid',
            'tile_row']
    if tile_kind == TILE_KIND_M8_DEDUP:
        keys += ['cmd_default', 'n_indep']
    for key in keys:
        t[key] = np.concatenate([c[key] for c in chunks])
    return t


# ---------------------------------------------------------------------------
# Pre-merge astrometric gate (REQUIRED)
# ---------------------------------------------------------------------------
def run_overlap_gate(match_table, tol_mas=DEFAULT_OVERLAP_TOL_MAS,
                     allow_overlap_fail_reason=None):
    """Reference-free, pairwise overlap tie for every pair of tiles whose
    footprints intersect (``pairwise_overlap_offsets`` -- offset-histogram
    stacking, window-swept; never a nearest-neighbour median against a dense
    catalog, per CLAUDE.md Astrometry Rule #1).

    Raises ``OverlapGateError`` naming every pair that overlaps and is not
    cleanly tied, unless ``allow_overlap_fail_reason`` is a non-empty string
    (the override, stored by the caller in the provenance).

    Returns the full list of per-pair result dicts (for the provenance), even
    on a tolerated override.
    """
    obsid_arr = np.asarray(match_table['obsid'])
    groups = {}
    for obsid in np.unique(obsid_arr):
        m = obsid_arr == obsid
        groups[str(obsid)] = SkyCoord(
            ra=np.asarray(match_table['ra'])[m] * u.deg,
            dec=np.asarray(match_table['dec'])[m] * u.deg, frame='icrs')
    results = pairwise_overlap_offsets(groups, tol_mas=tol_mas,
                                       context='10678 joint catalog')
    bad = [r for r in results if r['overlap'] and not r['ok']]
    if bad and not allow_overlap_fail_reason:
        names = ', '.join(f"{r['a']}|{r['b']} ({r['off_mas']} mas)"
                          for r in bad)
        raise OverlapGateError(
            f'{len(bad)} overlapping tile pair(s) failed the {tol_mas} mas '
            f'astrometric gate: {names}. Fix the tiles, or override with '
            f'--allow-overlap-fail-reason (a written justification, stored '
            f'in the provenance) -- never a silent re-run.')
    return results


# ---------------------------------------------------------------------------
# Dedup (reuses catalog_assembly._dedup_cross_field, grouped by TILE)
# ---------------------------------------------------------------------------
def dedup_match_table(match_table, dedup_radius_arcsec=DEFAULT_DEDUP_RADIUS_ARCSEC):
    """Run the vectorized cross-TILE dedup on the lightweight match table.

    Winner rule (most-important first): most finite bands; larger edge
    distance; lower F212N flux error; lowest row index (the automatic final
    tie-break inside ``_dedup_cross_field``).  A match table built from
    ``m8_dedup`` tiles (it has ``cmd_default``) ranks ``cmd_default`` and then
    ``n_filt_independent`` ahead of these: after the forced fill nearly every
    row has finite flux in both bands, so the band count no longer separates
    a measured row from a forced-only one.

    Returns ``(keep, also_in_tiles)`` aligned to ``match_table``'s rows.
    """
    t = match_table.copy()
    rank_cols = ['__neg_n_bands', '__neg_edge_dist', '__f212_err']
    if 'cmd_default' in t.colnames:
        t['__neg_cmd_default'] = -np.asarray(t['cmd_default'], dtype=float)
        t['__neg_n_indep'] = -np.asarray(t['n_indep'], dtype=float)
        rank_cols = ['__neg_cmd_default', '__neg_n_indep'] + rank_cols
    t['__neg_n_bands'] = -np.asarray(t['n_bands'], dtype=float)
    t['__neg_edge_dist'] = -np.asarray(t['edge_dist'], dtype=float)
    t['__f212_err'] = np.asarray(t['f212_err'], dtype=float)
    keep, also_in = CA._dedup_cross_field(
        t, dedup_radius_arcsec, coverage_cols=None, field_col='obsid',
        rank_cols=tuple(rank_cols))
    return keep, also_in


# Per-band flags that tables written before #1508 carry as True on every row the
# band did not detect: the cross-band merge wrote their masked entries to FITS.
# is_saturated / replaced_saturated / near_saturated were filled before the write.
UNDETECTED_FALSE_FLAGS = ('sky_clean', 'satstar_gate_rejected',
                          'satclip_corrected', 'clip_fallback')


def reset_undetected_band_flags(table, bands):
    """Set ``UNDETECTED_FALSE_FLAGS`` to ``False``, in place, on the rows of
    ``table`` that have no detection of their own in the band (#1508).

    Those rows are ``mask_<band> | forced_filled_<band>``.  The merge sets
    ``mask_<band>`` where it matched no source of the band, and masks every
    other column of the band there; the m8 forced fill clears it again on the
    rows it detects, and marks those ``forced_filled_<band>``.  Every other row
    holds the band's own measurement and keeps its flags, among them the
    saturated-star rows and clip corrections of the cross-band
    ``replace_saturated`` call.

    A table with the flags but no ``mask_<band>`` raises ``KeyError``.

    Returns ``{band: {flag: number of values reset}}``, all zero for a table
    that is already right.
    """
    counts = {}
    for band in bands:
        flags = [f for f in UNDETECTED_FALSE_FLAGS
                 if f'{f}_{band}' in table.colnames]
        if not flags:
            continue
        undetected = _bool_array(table[f'mask_{band}'])
        if f'forced_filled_{band}' in table.colnames:
            undetected |= _bool_array(table[f'forced_filled_{band}'])
        counts[band] = {}
        for flag in flags:
            reset = undetected & _bool_array(table[f'{flag}_{band}'])
            table[f'{flag}_{band}'][reset] = False
            counts[band][flag] = int(reset.sum())
    return counts


# ---------------------------------------------------------------------------
# Gather phase: pull the FULL rows of the survivors, tile by tile
# ---------------------------------------------------------------------------
def gather_survivor_rows(tile_paths, match_table, keep, also_in_tiles,
                         satnbr_bands=None, halo_bands=None, halo_fwhm=None,
                         ghost_bands=None, ghost_inputs=None, flag_bands=None):
    """Re-read each tile's FULL table once, select only its surviving rows
    (by the ``tile_row`` indices recorded in ``match_table``), stamp
    ``also_in_tiles`` / ``joint_tile``, and vstack. Each tile's full table is
    read once and then dropped, so peak RAM never holds more than one tile's
    full columns plus the accumulating output.

    ``satnbr_bands`` (bands, ``m8_dedup`` only) adds ``satnbr_sep_<band>`` and
    ``forced_satnbr_<band>`` (see ``forced_satnbr_columns``), computed from each
    tile's FULL table so a saturated source whose own row lost the cross-tile
    dedup still counts as a neighbour.

    ``halo_bands`` (with ``halo_fwhm``, ``{band: FWHM arcsec}``) adds
    ``halo_ring_<band>`` (see ``halo_ring_columns``), likewise from each tile's
    FULL table, and records per tile how many rows the rule flagged in the
    tile (``halo_ring_tile``) and among the rows kept (``halo_ring_kept``).

    ``ghost_bands`` (with ``ghost_inputs``, ``{obsid: {band: [per-exposure
    catalog paths]}}``) adds ``one_frame_ghost_<band>`` and its numbers (see
    ``one_frame_ghost_columns``) the same way, with the counts of the tile
    (``one_frame_ghost_tile``) and the number of flagged rows kept
    (``one_frame_ghost_kept``).

    ``flag_bands`` applies ``reset_undetected_band_flags`` to each tile's
    surviving rows and records the counts (``undetected_flags_reset``).
    """
    obsid_arr = np.asarray(match_table['obsid'])
    tile_row_arr = np.asarray(match_table['tile_row'])
    out_chunks = []
    rows_in_out = {}
    for obsid, path in tile_paths.items():
        m = obsid_arr == obsid
        n_in = int(m.sum())
        m_keep = m & keep
        n_out = int(m_keep.sum())
        rows_in_out[obsid] = dict(rows_in=n_in, rows_out=n_out)
        if n_out == 0:
            continue
        rows = tile_row_arr[m_keep]
        order = np.argsort(rows)
        full = Table.read(path)
        sel = full[rows[order]]
        try:
            nreset = reset_undetected_band_flags(sel, flag_bands or ())
        except KeyError as err:
            raise KeyError(f'tile {obsid} has per-band flags but lacks the '
                           f'column {err} ({path})') from err
        rows_in_out[obsid]['undetected_flags_reset'] = nreset
        for band, by_flag in nreset.items():
            print(f'undetected flags reset (#1508): tile {obsid} {band}: '
                  + ', '.join(f'{f} {n}' for f, n in by_flag.items()), flush=True)
        if satnbr_bands:
            for name, arr in forced_satnbr_columns(full, satnbr_bands).items():
                sel[name] = arr[rows[order]]
        if halo_bands:
            hcols, hcounts = halo_ring_columns(full, halo_bands, halo_fwhm)
            rows_in_out[obsid]['halo_ring_tile'] = hcounts
            rows_in_out[obsid]['halo_ring_kept'] = {}
            for name, arr in hcols.items():
                sel[name] = arr[rows[order]]
                band = name[len('halo_ring_'):]
                rows_in_out[obsid]['halo_ring_kept'][band] = (
                    None if hcounts[band] is None else int(np.sum(sel[name])))
        if ghost_bands:
            gcols, gcounts = one_frame_ghost_columns(full, ghost_bands,
                                                     ghost_inputs[obsid])
            for name, arr in gcols.items():
                sel[name] = arr[rows[order]]
            rows_in_out[obsid]['one_frame_ghost_tile'] = gcounts
            rows_in_out[obsid]['one_frame_ghost_kept'] = {
                b: (None if gcounts[b] is None
                    else int(np.sum(sel[f'one_frame_ghost_{b}'])))
                for b in ghost_bands}
        sel['joint_tile'] = obsid
        sel['also_in_tiles'] = np.asarray(also_in_tiles)[m_keep][order].astype(str)
        out_chunks.append(sel)
        del full
    if not out_chunks:
        raise RuntimeError('no surviving rows in any tile -- nothing to assemble')
    combined = vstack(out_chunks, join_type='outer', metadata_conflicts='silent')
    # a flag that one tile's table lacks is masked there (#1508)
    fill_masked_bool_columns(combined)
    return combined, rows_in_out


# ---------------------------------------------------------------------------
# Top-level build
# ---------------------------------------------------------------------------
def build_joint_catalog(input_dir, obsids=None,
                        dedup_radius_arcsec=DEFAULT_DEDUP_RADIUS_ARCSEC,
                        tol_mas=DEFAULT_OVERLAP_TOL_MAS,
                        allow_overlap_fail_reason=None,
                        tile_kind=TILE_KIND_M7_OKSEP,
                        fwhm_basepath=TREASURY_BASEPATH,
                        one_frame_ghosts=False):
    """End to end: discover tiles -> roll-correction consistency check ->
    pre-merge overlap gate -> lightweight match/dedup -> gather survivor rows.

    ``tile_kind`` selects the input (see ``TILE_KINDS``).  With ``m8_dedup``
    every row of each tile is a candidate and the winner rule starts with
    ``cmd_default``; the survivors keep their ``forced_*``, ``is_upper_limit_*``,
    ``independently_detected_*`` and ``cmd_default`` columns.

    Every build adds ``halo_ring_<band>`` for the bands in ``HALO_RING_BANDS``
    (see ``halo_ring_columns``), with radii from the PSF-FWHM table under
    ``fwhm_basepath`` (``halo_ring_fwhm``).

    ``one_frame_ghosts`` adds ``one_frame_ghost_<band>`` and the numbers behind
    it for the bands in ``one_frame_ghosts.ONE_FRAME_GHOST_BANDS`` (see
    ``one_frame_ghost_columns``).  It reads the per-exposure catalogs each tile
    was merged from, and raises ``frame_roll_lineage.UnverifiedInputsError``
    before the match phase when a tile's are missing or were rewritten.

    Returns ``(table, provenance)``.
    """
    _check_tile_kind(tile_kind)
    tile_paths = discover_tile_paths(input_dir, obsids=obsids,
                                     tile_kind=tile_kind)
    rolls = {o: tile_roll(p, o) for o, p in tile_paths.items()}
    roll_flags = {o: r['roll_corrected'] for o, r in rolls.items()}
    assert_no_mixed_roll_correction(
        roll_flags, reasons={o: r['roll_reason'] for o, r in rolls.items()})
    roll_corrected = next(iter(roll_flags.values())) if roll_flags else False
    for o, r in rolls.items():
        how = (f"{r['roll_source']}-level" if r['roll_corrected']
               else f"not verified ({r['roll_reason']})")
        print(f'roll: tile {o}: {how}', flush=True)
    roll_table_prov = {o: _header_roll_table_provenance(p)
                       for o, p in tile_paths.items()}
    roll_upstream_prov = {o: _header_roll_upstream_provenance(p)
                          for o, p in tile_paths.items()}

    sample = Table.read(next(iter(tile_paths.values())), memmap=True)
    bands = discover_bands(sample.colnames)
    del sample
    halo_bands = [b for b in bands if b in HALO_RING_BANDS]
    # before the match phase: a band missing from the FWHM table fails fast
    halo_fwhm, fwhm_table = halo_ring_fwhm(halo_bands, fwhm_basepath)

    # likewise: a tile whose per-exposure catalogs are gone fails here
    ghost_bands = ([b for b in bands if b in OFG.ONE_FRAME_GHOST_BANDS]
                   if one_frame_ghosts else [])
    ghost_inputs = ({o: one_frame_ghost_inputs(p, ghost_bands)
                     for o, p in tile_paths.items()} if ghost_bands else None)

    match_table = build_match_table(tile_paths, bands, tile_kind)
    gate_results = run_overlap_gate(
        match_table, tol_mas=tol_mas,
        allow_overlap_fail_reason=allow_overlap_fail_reason)

    keep, also_in_tiles = dedup_match_table(
        match_table, dedup_radius_arcsec=dedup_radius_arcsec)
    n_clusters = int(np.sum(np.asarray(also_in_tiles) != ''))

    satnbr_bands = bands if tile_kind == TILE_KIND_M8_DEDUP else None
    combined, rows_in_out = gather_survivor_rows(
        tile_paths, match_table, keep, also_in_tiles, satnbr_bands=satnbr_bands,
        halo_bands=halo_bands, halo_fwhm=halo_fwhm,
        ghost_bands=ghost_bands, ghost_inputs=ghost_inputs, flag_bands=bands)
    check_halo_ring_rows(combined, halo_bands)
    check_one_frame_ghost_rows(combined, ghost_bands)

    prov = dict(
        pipeline_tag=get_pipeline_tag(),
        bands=bands,
        dedup_radius_arcsec=float(dedup_radius_arcsec),
        dedup_cluster_rule='at most one row per tile, all within dedup_radius_arcsec of each other',
        tile_kind=tile_kind,
        winner_rule=(
            ['cmd_default', 'n_filt_independent'] if tile_kind == TILE_KIND_M8_DEDUP
            else []) + ['most_finite_bands', 'largest_edge_distance_arcsec',
                       'lowest_f212n_flux_err_jy', 'lowest_row_index'],
        n_clusters=n_clusters,
        n_rows_total=len(combined),
        n_tiles=len(tile_paths),
        roll_corrected=roll_corrected,
        overlap_gate=dict(
            tol_mas=float(tol_mas),
            n_pairs_checked=len(gate_results),
            n_overlapping=sum(1 for r in gate_results if r['overlap']),
            n_failed=sum(1 for r in gate_results
                        if r['overlap'] and not r['ok']),
            results=gate_results,
        ),
        gate_override=(
            {'allow_overlap_fail_reason': allow_overlap_fail_reason}
            if allow_overlap_fail_reason else None),
        tiles={
            o: dict(
                path=p,
                sha1=_sha1_file(p),
                **rolls[o],
                tile_pipeline_tag=_tile_pipeline_tag(p),
                rollctab=roll_table_prov[o][0],
                rollcver=roll_table_prov[o][1],
                rollcutg=roll_upstream_prov[o][0],
                rollcupv=roll_upstream_prov[o][1],
                **rows_in_out[o],
            )
            for o, p in tile_paths.items()
        },
        miri_crossmatch='OUT OF SCOPE -- see issue #956 and _miri_crossmatch_todo()',
        forced_satnbr=_satnbr_provenance(combined, satnbr_bands),
        halo_ring=_halo_ring_provenance(combined, halo_bands, halo_fwhm,
                                        fwhm_table),
        one_frame_ghost=_one_frame_ghost_provenance(combined, ghost_bands),
    )
    combined.meta['CMZNFLD'] = len(tile_paths)
    combined.meta['CMZDEDR'] = float(dedup_radius_arcsec)
    combined.meta['CMZNSRC'] = len(combined)
    combined.meta['GCTAG'] = prov['pipeline_tag']
    if tile_kind == TILE_KIND_M8_DEDUP:
        combined.meta['CMZTKIND'] = tile_kind
        # absent (not 0.0) when the flag was not computed, so a FITS-only
        # reader cannot mistake "not computed" for a zero radius
        if prov['forced_satnbr']['bands']:
            combined.meta['CMZSATNR'] = SATNBR_RADIUS_ARCSEC
    if halo_bands:
        combined.meta['CMZHALRL'] = HALO_RING_R_LO_FWHM
        combined.meta['CMZHALRH'] = HALO_RING_R_HI_FWHM
        combined.meta['CMZHALDM'] = HALO_RING_DM_MIN
    if ghost_bands:
        combined.meta['CMZOFGDR'] = OFG.DRIFT_MIN_PX
        combined.meta['CMZOFGED'] = OFG.EDGE_MAX_PX
    return combined, prov


def _satnbr_provenance(combined, satnbr_bands):
    """Provenance block for the saturated-neighbour columns: the radius, the
    definition, and how many forced rows each band flagged.  ``bands`` is empty
    (not an error) for ``m7_oksep`` or for tiles with no ``forced_filled_*``."""
    bands = {b: int(np.sum(combined[f'forced_satnbr_{b}']))
             for b in (satnbr_bands or ())
             if f'forced_satnbr_{b}' in combined.colnames}
    return dict(
        radius_arcsec=SATNBR_RADIUS_ARCSEC,
        max_sep_arcsec=SATNBR_MAX_SEP_ARCSEC,
        saturated_definition='is_saturated_<band> | replaced_saturated_<band>, same tile',
        scope_note=('saturated sources of the row\'s own tile only; a saturated star '
                    'across a tile boundary is not seen, so the flag is a lower bound '
                    'within max_sep_arcsec of a tile edge'),
        n_flagged=bands,
        bands=sorted(bands),
    )


def _halo_ring_provenance(combined, halo_bands, halo_fwhm, fwhm_table):
    """Provenance block for ``halo_ring_<band>``: the rule and its parameters,
    the FWHM values and the table they came from (path + sha1), the star and
    candidate definitions, the validation numbers, the joint-table counts and
    the code commit.  Per-tile counts are under ``tiles.<obs>.halo_ring_*``."""
    from jwst_gc_pipeline.provenance import get_pipeline_commit
    n_flagged = {b: int(np.sum(combined[f'halo_ring_{b}'])) for b in halo_bands
                 if f'halo_ring_{b}' in combined.colnames}
    return dict(
        bands=sorted(n_flagged),
        rule=HALO_RING_RULE,
        r_lo_fwhm=HALO_RING_R_LO_FWHM,
        r_hi_fwhm=HALO_RING_R_HI_FWHM,
        dm_min=HALO_RING_DM_MIN,
        fwhm_arcsec={b: halo_fwhm[b] for b in sorted(halo_fwhm)},
        fwhm_table=dict(path=str(fwhm_table), sha1=_sha1_file(fwhm_table)),
        star_definition=(
            'replaced_saturated_<band> only, same tile and band; '
            'is_saturated_<band> without a replacement is not a star: its '
            'flux is the standard fit of a core-clipped profile, which would '
            'understate the contrast'),
        candidate_definition=(
            'finite skycoord_<band> and flux_<band> > 0, not '
            'replaced_saturated_<band>, not forced_filled_<band>'),
        separation='great-circle, between skycoord_<band> positions',
        contrast='-2.5 log10(flux_<band>(row) / flux_<band>(star)), same band only',
        scope_note=(
            'saturated stars of the row\'s own tile only, so the flag is a lower '
            'bound within r_hi_fwhm x FWHM of a tile edge; joint catalog only: '
            'the per-tile m8 tables do not carry halo_ring'),
        validation=HALO_RING_VALIDATION,
        n_flagged=n_flagged,
        pipeline_commit=get_pipeline_commit(),
    )


def _one_frame_ghost_provenance(combined, ghost_bands):
    """Provenance block for ``one_frame_ghost_<band>``: the rule and its
    parameters, the row selection, the joint-table counts and the code commit;
    ``None`` when the flag was not computed.  Per-tile counts are under
    ``tiles.<obs>.one_frame_ghost_*``."""
    if not ghost_bands:
        return None
    from jwst_gc_pipeline.provenance import get_pipeline_commit
    return dict(
        bands=sorted(ghost_bands),
        rule=OFG.ONE_FRAME_GHOST_RULE,
        drift_min_px=OFG.DRIFT_MIN_PX,
        drift_min_cover=OFG.DRIFT_MIN_COVER,
        edge_max_px=OFG.EDGE_MAX_PX,
        edge_min_cover=OFG.EDGE_MIN_COVER,
        max_found=OFG.MAX_FOUND,
        match_arcsec=OFG.MATCH_ARCSEC,
        match_dmag=OFG.MATCH_DMAG,
        cover_margin_px=OFG.COVER_MARGIN_PIX,
        tested_definition=(
            'finite skycoord_<band> and flux_<band> > 0, not is_saturated_<band>, '
            'not replaced_saturated_<band>, not forced_filled_<band>'),
        inputs=('per-exposure catalogs listed in the header of each tile table '
                '(<band>FN<i>), each older than the product merged from it'),
        scope_note=(
            'a large masked region of a detector counts as covered; joint '
            'catalog only: the per-tile m8 tables do not carry one_frame_ghost'),
        validation=ONE_FRAME_GHOST_VALIDATION,
        n_flagged={b: int(np.sum(combined[f'one_frame_ghost_{b}']))
                   for b in ghost_bands},
        pipeline_commit=get_pipeline_commit(),
    )


def _miri_crossmatch_todo():
    """TODO (issue #956): MIRI F770W is OUT OF SCOPE for this joint catalog.

    Before any MIRI source could be matched into ``gctreasury10678_joint_nircam``,
    a per-tile MIRI tie must be independently verified: a swept
    ``astrometry_offsets.measure_offset`` of the MIRI tile's own source list
    against THIS joint catalog's F480M positions, requiring contrast >= 5 and
    ``confirm_windows=True`` (never trusting the tile's own NIRCam-derived
    offset table as a MIRI proxy -- MIRI parallels have shown independent
    residuals up to tens of arcsec; see memory note
    treasury-miri-parallels-uncorrected). Not implemented here.
    """
    raise NotImplementedError(
        'MIRI F770W joint crossmatch is out of scope for this module; see '
        'issue #956. This NIRCam-only joint catalog must not be extended to '
        'include MIRI sources without that per-tile verification.')


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
def _assert_output_allowed(out_dir, stem_paths):
    if os.path.abspath(out_dir).startswith(
            os.path.abspath(FORBIDDEN_OUTPUT_PREFIX)):
        raise OutputRefusedError(
            f'refusing to write under {FORBIDDEN_OUTPUT_PREFIX!r} (issue #937) '
            f'-- that is the repo tree, not the data root; pass --out-dir '
            f'under /orange/.../gc-treasury/catalogs_joint/')
    existing = [p for p in stem_paths if os.path.exists(p)]
    if existing:
        raise OutputRefusedError(
            f'refusing to overwrite existing output: {existing}. Use a new '
            f'--version-tag directory instead.')


def write_joint_catalog(table, prov, out_dir, version_tag,
                        formats=('fits', 'parquet')):
    """Write ``<out_dir>/<version_tag>/gctreasury10678_joint_nircam.{fmt}``
    plus the ``.prov.json`` sidecar. Refuses to overwrite, and refuses the
    forbidden ``/blue/.../jwst/`` output prefix (issue #937)."""
    version_dir = os.path.join(out_dir, version_tag)
    stem = os.path.join(version_dir, OUT_STEM)
    candidate_paths = [stem + '.fits', stem + '.parquet',
                       stem + '.prov.json']
    _assert_output_allowed(out_dir, candidate_paths)
    os.makedirs(version_dir, exist_ok=True)
    written = CA.write_outputs(table, stem, formats=formats)
    prov_path = stem + '.prov.json'
    with open(prov_path + '.tmp', 'w') as fh:
        json.dump(prov, fh, indent=2, sort_keys=True, default=str)
        fh.write('\n')
    os.replace(prov_path + '.tmp', prov_path)
    written.append(prov_path)
    return written


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(
        prog='python -m jwst_gc_pipeline.cmz.treasury_joint_catalog',
        description='Build the all-tile JOINT NIRCam catalog for 10678 '
                    '(GC Treasury).')
    p.add_argument('--input-dir', default=DEFAULT_INPUT_DIR,
                   help='directory of *_qualcuts_oksep<proposal>.fits tiles '
                        '(default: the raw per-tile catalogs; point at a '
                        'catalogs_rollcorr/<tag>/ directory once roll '
                        'correction has landed for every tile -- never mix)')
    p.add_argument('--out-dir', default=DEFAULT_OUTPUT_ROOT)
    p.add_argument('--version-tag', required=True,
                   help='output subdirectory, e.g. a date tag or PR-derived '
                        'tag; the output refuses to overwrite an existing one')
    p.add_argument('--obsids', default=None,
                   help='comma-separated obsid subset for a smoke test '
                        '(e.g. "040,041,042,043"); omit for the full run')
    p.add_argument('--dedup-radius-arcsec', type=float,
                   default=DEFAULT_DEDUP_RADIUS_ARCSEC)
    p.add_argument('--overlap-tol-mas', type=float,
                   default=DEFAULT_OVERLAP_TOL_MAS)
    p.add_argument('--allow-overlap-fail-reason', default=None,
                   help='written justification to override a failed overlap '
                        'gate; stored in the provenance. Omit to fail closed.')
    p.add_argument('--tile-kind', choices=TILE_KINDS, default=TILE_KIND_M7_OKSEP,
                   help='per-tile table to read: the m7 quality-cut subset '
                        '(default) or every row of the m8_dedup table, which '
                        'needs the cmd_default column '
                        '(scripts/reduction/add_cmd_default_flag.py)')
    p.add_argument('--one-frame-ghosts', action='store_true',
                   help='add one_frame_ghost_<band> and the numbers behind it, '
                        'measured on the per-exposure catalogs each tile was '
                        'merged from; the build stops if a tile\'s are missing '
                        'or were rewritten since the merge')
    p.add_argument('--formats', default='fits,parquet')
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    obsids = args.obsids.split(',') if args.obsids else None
    table, prov = build_joint_catalog(
        args.input_dir, obsids=obsids,
        dedup_radius_arcsec=args.dedup_radius_arcsec,
        tol_mas=args.overlap_tol_mas,
        allow_overlap_fail_reason=args.allow_overlap_fail_reason,
        tile_kind=args.tile_kind,
        one_frame_ghosts=args.one_frame_ghosts)
    written = write_joint_catalog(
        table, prov, args.out_dir, args.version_tag,
        formats=tuple(args.formats.split(',')))
    print(f'assembled {len(table)} sources from {prov["n_tiles"]} tile(s), '
         f'{prov["n_clusters"]} cross-tile duplicate cluster(s) collapsed -> '
         f'{", ".join(written)}')


if __name__ == '__main__':
    main()
