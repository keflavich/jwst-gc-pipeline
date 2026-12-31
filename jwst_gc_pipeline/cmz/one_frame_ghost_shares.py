"""How often other tools list the rows flagged ``one_frame_ghost_<band>``.

Prints, as JSON, the numbers of
``treasury_joint_catalog.ONE_FRAME_GHOST_VALIDATION`` (quoted in the release
README) for the ``m8_dedup`` tile tables it is given, and per tile and band the
share of tested rows that match a fit of the tile's own per-exposure catalogs
(limit: ``one_frame_ghosts.MIN_MATCHED_FRACTION``).  Reads only.

The constant holds the numbers of the tables it names.  For a release built from
other tables, run this on them before the joint build and update the constant::

    python -m jwst_gc_pipeline.cmz.one_frame_ghost_shares \\
        --obsids 065,066,071,072,073,086,112 \\
        --peppar <joint>.parquet --crowdphot <joint>.parquet \\
        --jwst1pass <joint>.fits

A row is "listed" when one of the three catalogs has a source, among the rows
that catalog recommends, within ``LIST_ARCSEC`` and ``LIST_DMAG`` mag of it.
Magnitudes are on the scale of the tile's ``mag_vega_<band>``.  Each catalog is
first shifted onto the tile by its bulk offset
(``astrometry_offsets.measure_offset`` on bright stars), printed per tile as
``[RA mas, Dec mas, share of the bright stars that have it]``.  The script stops
at an offset above ``OFFSET_LIMIT_MAS``.  ``inputs`` lists the files it read.
"""
import argparse
import json
import os

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from scipy.spatial import cKDTree

from jwst_gc_pipeline.cmz import treasury_joint_catalog as TJC
from jwst_gc_pipeline.cmz.one_frame_ghosts import (
    ONE_FRAME_GHOST_BANDS, OneFrameGhostError)
from jwst_gc_pipeline.photometry.astrometry_offsets import measure_offset

TOOLS = ('peppar', 'crowdphot', 'jwst1pass')
LIST_ARCSEC = {'f212n': 0.040, 'f480m': 0.050}
LIST_DMAG = 0.7
#: ``mag_vega_<band>`` ranges the rule was measured on.
MAG_BINS = {'f212n': ((14, 16), (16, 18), (18, 19), (19, 20), (20, 21)),
            'f480m': ((13, 15), (15, 16), (16, 17), (17, 19))}
#: Stars brighter than this give the bulk offset of a catalog.  Raises when less
#: than ``MIN_SHARED`` of them (of the shorter list) share one offset below
#: ``MAX_OFFSET_ARCSEC``.
ALIGN_MAG = {'f212n': 18.0, 'f480m': 16.0}
MAX_OFFSET_ARCSEC = 0.3
MIN_SHARED = 0.5
#: A larger bulk offset means that a catalog is on another frame, or belongs to
#: another reduction.  It was at most 8 mas on the seven November tiles.
OFFSET_LIMIT_MAS = 50.0
#: qflag bit of jwst1pass rows that its catalog does not recommend.
J1P_REJECT_BIT = 32


def read_tool(tool, path, band):
    """``(ra, dec, flux in Jy)`` of the rows of ``band`` that ``tool``'s joint
    catalog recommends."""
    if tool == 'jwst1pass':
        name = band.upper()
        with fits.open(path, memmap=True) as hdul:
            data = hdul[1].data
            qflag = np.asarray(data[f'qflag_{name}'])
            use = (np.asarray(data['primary']).astype(bool) & (qflag >= 0)
                   & ((qflag & J1P_REJECT_BIT) == 0))
            values = [np.asarray(data[f'{c}_{name}'], dtype=float)[use]
                      for c in ('ra', 'dec', 'flux')]
    else:
        import pyarrow.parquet as pq
        names = [f'{c}_{band}' for c in ('ra', 'dec', 'flux_jy', 'default')]
        table = pq.read_table(path, columns=names)
        *values, use = (table.column(c).to_numpy(zero_copy_only=False)
                        for c in names)
        values = [v[use.astype(bool)].astype(float) for v in values]
    ra, dec, flux = values
    ok = np.isfinite(ra) & np.isfinite(dec) & (flux > 0)
    return ra[ok], dec[ok], flux[ok]


def zero_point_jy(table, band, rows):
    """Flux (Jy) of a star of ``mag_vega_<band>`` = 0, from the table itself."""
    zero = (TJC._float_array(table[f'flux_jy_{band}'])[rows]
            * 10**(0.4 * TJC._float_array(table[f'mag_vega_{band}'])[rows]))
    if not np.ptp(zero) <= 1e-3 * np.median(zero):
        raise OneFrameGhostError(
            f'mag_vega_{band} and flux_jy_{band} do not share one zero point: '
            f'{zero.min():.2f} to {zero.max():.2f} Jy')
    return float(np.median(zero))


def listed_by(ra, dec, mag, other, band):
    """``(listed, offset)`` of the rows for one other catalog, ``other`` =
    ``(ra, dec, mag)``; ``offset`` is ``[RA mas, Dec mas, share of the bright
    stars that have it]`` and moves that catalog onto the rows."""
    dec0 = float(np.mean(dec))
    cosd = np.cos(np.radians(dec0))
    pad = 1.0 / 3600
    o_ra, o_dec, o_mag = other
    near = ((o_ra > ra.min() - pad / cosd) & (o_ra < ra.max() + pad / cosd)
            & (o_dec > dec.min() - pad) & (o_dec < dec.max() + pad))
    o_ra, o_dec, o_mag = o_ra[near], o_dec[near], o_mag[near]
    bright, o_bright = mag < ALIGN_MAG[band], o_mag < ALIGN_MAG[band]
    offset = measure_offset(
        SkyCoord(o_ra[o_bright] * u.deg, o_dec[o_bright] * u.deg),
        SkyCoord(ra[bright] * u.deg, dec[bright] * u.deg),
        maxsep=MAX_OFFSET_ARCSEC * u.arcsec, sweep=False)
    shared = (0.0 if offset is None else
              offset['n_peak'] / min(bright.sum(), o_bright.sum()))
    if shared < MIN_SHARED:
        raise OneFrameGhostError(
            f'{band}: only {shared:.1%} of the bright stars of the other catalog '
            f'and this tile share an offset below {MAX_OFFSET_ARCSEC}"')
    offset = [round(float(v), 3) for v in (offset['dra'], offset['ddec'], shared)]
    if np.hypot(*offset[:2]) > OFFSET_LIMIT_MAS:
        raise OneFrameGhostError(
            f'{band}: the other catalog is ({offset[0]:.1f}, {offset[1]:.1f}) mas '
            f'from this tile, more than {OFFSET_LIMIT_MAS:.0f} mas: is it on the '
            f'same frame?')

    def plane(a, d):
        return np.column_stack([(a - ra[0]) * cosd, d - dec0]) * 3600.0

    shift = np.array(offset[:2]) / 1000.0
    pairs = cKDTree(plane(ra, dec)).sparse_distance_matrix(
        cKDTree(plane(o_ra, o_dec) + shift), LIST_ARCSEC[band],
        output_type='ndarray')
    same = np.abs(o_mag[pairs['j']] - mag[pairs['i']]) < LIST_DMAG
    listed = np.zeros(len(ra), dtype=bool)
    listed[pairs['i'][same]] = True
    return listed, offset


def measure_tile(path, others, bands=ONE_FRAME_GHOST_BANDS):
    """``{band: (mag, flagged, listed, info)}`` of the tested rows of one tile;
    ``others`` is ``{band: {tool: (ra, dec, flux in Jy)}}``."""
    table = Table.read(path)
    cols, counts = TJC.one_frame_ghost_columns(
        table, bands, TJC.one_frame_ghost_inputs(path, bands))
    out = {}
    for band in bands:
        if counts[band] is None:
            continue
        rows = np.flatnonzero(cols[f'frame_ncover_{band}'] >= 0)
        ra, dec = (a[rows] for a in TJC._band_radec(table, band))
        mag = TJC._float_array(table[f'mag_vega_{band}'])[rows]
        zero = zero_point_jy(table, band, rows)
        listed = np.zeros(len(rows), dtype=bool)
        info = dict(counts[band], zero_point_jy=zero, offset={})
        for tool, (o_ra, o_dec, o_flux) in others[band].items():
            found, offset = listed_by(
                ra, dec, mag, (o_ra, o_dec, -2.5 * np.log10(o_flux / zero)), band)
            listed |= found
            info['offset'][tool] = offset
        info['matched_share'] = 1 - info['n_unmatched'] / max(info['n_tested'], 1)
        out[band] = (mag, cols[f'one_frame_ghost_{band}'][rows], listed, info)
    return out


def summarize(measured, bands=ONE_FRAME_GHOST_BANDS):
    """The numbers of ``ONE_FRAME_GHOST_VALIDATION`` from a list of
    :func:`measure_tile` results."""
    out = dict(by_mag={}, not_listed={}, listed={})
    for band in bands:
        parts = [m[band][:3] for m in measured if band in m]
        if not parts:
            continue
        mag, flagged, listed = (np.concatenate(p) for p in zip(*parts))
        in_range = np.zeros(len(mag), dtype=bool)
        out['by_mag'][band] = {}
        for lo, hi in MAG_BINS[band]:
            here = (mag >= lo) & (mag < hi)
            in_range |= here
            out['by_mag'][band][f'{lo}-{hi}'] = [
                int(np.sum(here & flagged)), int(np.sum(here & flagged & listed))]
        for name, which in (('not_listed', ~listed), ('listed', listed)):
            out[name][band] = [int(np.sum(in_range & which)),
                               int(np.sum(in_range & which & flagged))]
    return out


def build_parser():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--input-dir', default=TJC.DEFAULT_INPUT_DIR,
                   help='directory of the m8_dedup tile tables')
    p.add_argument('--obsids', default=None,
                   help='comma-separated obsids; omit for every tile')
    for tool in TOOLS:
        p.add_argument(f'--{tool}', required=True,
                       help=f'joint catalog of {tool}')
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    obsids = args.obsids.split(',') if args.obsids else None
    paths = TJC.discover_tile_paths(args.input_dir, obsids,
                                    TJC.TILE_KIND_M8_DEDUP)
    others = {band: {tool: read_tool(tool, getattr(args, tool), band)
                     for tool in TOOLS} for band in ONE_FRAME_GHOST_BANDS}
    measured, tiles = [], {}
    for obsid, path in paths.items():
        measured.append(measure_tile(path, others))
        tiles[f'o{obsid}'] = {b: m[3] for b, m in measured[-1].items()}
    inputs = {tool: os.path.realpath(getattr(args, tool)) for tool in TOOLS}
    inputs['tables'] = [os.path.realpath(p) for p in paths.values()]
    print(json.dumps(dict(tiles=list(tiles), **summarize(measured),
                          per_tile=tiles, inputs=inputs), indent=1))


if __name__ == '__main__':
    main()
