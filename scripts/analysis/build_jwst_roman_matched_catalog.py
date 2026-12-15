#!/usr/bin/env python
"""Build the JWST-GC x Roman 1054 matched catalog (one row per Roman v4 object).

    python scripts/analysis/build_jwst_roman_matched_catalog.py \
        --out /orange/adamginsburg/jwst/gc-treasury/catalogs_joint_roman/2026-12-14_roman1054v4

Inputs (defaults are the 2026-12-12 Roman v4 release and the 2026-12-01 joint
m8_dedup catalog):

* the Roman 1054 band-merged, block-adjusted v4 catalog (4.74M objects, 8 bands, AB),
* its neighbour sidecar (crowding / bright-neighbour flags),
* the GC Treasury joint NIRCam catalog (F212N + F480M, 20.5M rows).

Writes ``gctreasury10678_x_roman1054v4.parquet``, a ``.prov.json`` and
``frame_check.json``.  Positions are left exactly as delivered: neither catalog is
shifted.  Before matching, the two frames are compared per Galactic-longitude block
with the offset-histogram estimator; the build stops if any block shows a coherent
offset larger than ``FRAME_TOL_MAS`` (see ``jwst_roman_match`` for why a plain
nearest-neighbour separation is deliberately not used for this).

Memory: ~20 GB peak (the JWST positions, the k-d tree and the 4.7M x 8 neighbour
arrays).  Time: ~15 min on 8 cpus.
"""
import argparse
import datetime
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from jwst_gc_pipeline.photometry import jwst_roman_match as jrm  # noqa: E402

ROMAN_DEFAULT = '/orange/adamginsburg/roman/gc_astrometry/v4/roman1054_gc_jwstgc_bandmerged_v4.parquet'
NEIGH_DEFAULT = '/orange/adamginsburg/roman/gc_astrometry/v4/roman1054_gc_neighbours_v4.parquet'
JWST_DEFAULT = ('/orange/adamginsburg/jwst/gc-treasury/catalogs_joint/'
                '2026-12-01_nbrsub1284_m8dedup_satnbr_roll/gctreasury10678_joint_nircam.parquet')
OUT_NAME = 'gctreasury10678_x_roman1054v4'

JWST_BANDS = ('f212n', 'f480m')

#: Roman v4 reference selection for the frame check (README "recommended selection"
#: plus an isolation cut so the reference is not a blend).
ROMAN_REF_MAG = (15.0, 19.0)
ROMAN_REF_MIN_NN_ARCSEC = 0.4
JWST_REF_MAG = (14.0, 19.5)


def _log(msg):
    print(f'[{datetime.datetime.now():%H:%M:%S}] {msg}', flush=True)


def _col(table, name, dtype=None, fill=None):
    """Column as numpy.  ``fill`` replaces nulls first: without it an integer or boolean
    column with a null comes back as float NaN, and ``NaN.astype(bool)`` is True."""
    col = table.column(name)
    if fill is not None:
        col = col.fill_null(fill)
    arr = col.to_numpy(zero_copy_only=False)
    if np.ma.isMaskedArray(arr):
        arr = arr.filled(np.nan if arr.dtype.kind == 'f' else 0)
    return arr if dtype is None else arr.astype(dtype, copy=False)


def _fstat(path):
    st = os.stat(path)
    return dict(path=str(path), size=st.st_size,
                mtime=datetime.datetime.fromtimestamp(st.st_mtime, datetime.timezone.utc).isoformat())


def _git_sha(repo):
    try:
        return subprocess.run(['git', '-C', str(repo), 'rev-parse', 'HEAD'], check=True,
                              capture_output=True, text=True).stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None


def load_roman(path, limit=None):
    cols = ['id', 'ra', 'dec', 'ra_err_mas', 'dec_err_mas', 'astro_rchi2', 'n_astro',
            'pos_from_astro_bands', 'n_det', 'n_groups', 'confused', 'n_visits', 'mjd_mean',
            'min_nn_dist_arcsec']
    for b in jrm.ROMAN_BANDS:
        cols += [f'{b}_mag', f'{b}_mag_err', f'{b}_n']
    if 'astro_clip_rescued' in pq.read_schema(path).names:   # v4.1 and later
        cols.append('astro_clip_rescued')
    t = pq.read_table(path, columns=cols)
    if limit:
        t = t.slice(0, limit)
    return t


def load_neighbours(path, n_rows, roman_ids):
    t = pq.read_table(path, columns=['id', 'nb_sep_arcsec', 'nb_saturated', 'n_brighter_within_0p4'])
    t = t.slice(0, n_rows)
    if not np.array_equal(_col(t, 'id'), roman_ids):
        raise RuntimeError('neighbour sidecar id order differs from the v4 catalog; join by id is needed')
    return t


def load_jwst(path, limit=None):
    cols = ['skycoord_ref_ra', 'skycoord_ref_dec', 'joint_tile', 'n_merged', 'n_filt_independent',
            'oksep_pass', 'cmd_default', 'spike_artifact']
    for b in JWST_BANDS:
        cols += [f'mag_ab_{b}', f'emag_ab_{b}', f'flux_jy_{b}', f'qfit_{b}', f'sky_clean_{b}',
                 f'is_saturated_{b}', f'replaced_saturated_{b}']
    t = pq.read_table(path, columns=cols)
    if limit:
        t = t.slice(0, limit)
    return t


def frame_check(roman_ra, roman_dec, roman_ref, jwst, n_blocks=8):
    j_ra = _col(jwst, 'skycoord_ref_ra')
    j_dec = _col(jwst, 'skycoord_ref_dec')
    jref = (_col(jwst, 'sky_clean_f212n', fill=False).astype(bool)
            & ~_col(jwst, 'is_saturated_f212n', fill=False).astype(bool)
            & ~_col(jwst, 'replaced_saturated_f212n', fill=False).astype(bool)
            & (_col(jwst, 'n_merged', fill=0) == 1)
            & (_col(jwst, 'mag_ab_f212n') >= JWST_REF_MAG[0])
            & (_col(jwst, 'mag_ab_f212n') <= JWST_REF_MAG[1]))
    l_all, _ = jrm.galactic_lb(roman_ra[roman_ref], roman_dec[roman_ref])
    edges = np.linspace(np.nanmin(l_all), np.nanmax(l_all), n_blocks + 1)
    edges[-1] += 1e-6
    blocks = jrm.frame_offset_blocks(roman_ra[roman_ref], roman_dec[roman_ref],
                                     j_ra[jref], j_dec[jref], edges)
    pooled = jrm.frame_offset_blocks(roman_ra[roman_ref], roman_dec[roman_ref],
                                     j_ra[jref], j_dec[jref], np.array([edges[0], edges[-1]]))[0]
    return dict(n_roman_ref=int(roman_ref.sum()), n_jwst_ref=int(jref.sum()),
                blocks=blocks, pooled=pooled, tol_mas=jrm.FRAME_TOL_MAS)


def build(args):
    t0 = time.time()
    args.out.mkdir(parents=True, exist_ok=True)
    _log('reading Roman v4')
    rom = load_roman(args.roman, args.limit)
    n = rom.num_rows
    r_ra, r_dec = _col(rom, 'ra', np.float64), _col(rom, 'dec', np.float64)
    r_id = _col(rom, 'id')
    nb = load_neighbours(args.neighbours, n, r_id)
    _log(f'{n} Roman objects; reading JWST joint catalog')
    jw = load_jwst(args.jwst, args.limit if args.limit_jwst else None)
    j_ra, j_dec = _col(jw, 'skycoord_ref_ra', np.float64), _col(jw, 'skycoord_ref_dec', np.float64)
    _log(f'{jw.num_rows} JWST rows')

    confused = _col(rom, 'confused', fill=False).astype(bool)
    pos_astro = _col(rom, 'pos_from_astro_bands', fill=False).astype(bool)
    n_astro = _col(rom, 'n_astro', fill=0)
    rescued = (_col(rom, 'astro_clip_rescued').astype(bool)
               if 'astro_clip_rescued' in rom.column_names else None)
    r_ref_ok = jrm.roman_reference_ok(confused, pos_astro, n_astro, rescued)
    if rescued is not None:
        _log(f'{int(rescued.sum())} astro_clip_rescued rows: matched, never a reference')

    f213 = _col(rom, 'f213_mag')
    ref = (r_ref_ok & (f213 >= ROMAN_REF_MAG[0]) & (f213 <= ROMAN_REF_MAG[1])
           & (_col(rom, 'min_nn_dist_arcsec') > ROMAN_REF_MIN_NN_ARCSEC))
    frame = None
    if not args.skip_frame_check:
        _log(f'frame check on {int(ref.sum())} Roman reference stars')
        frame = frame_check(r_ra, r_dec, ref, jw)
        (args.out / 'frame_check.json').write_text(json.dumps(frame, indent=1))
        bad = jrm.frame_blocks_exceed_tolerance(frame['blocks'] + [frame['pooled']])
        for b in frame['blocks'] + [frame['pooled']]:
            _log('  l %.3f..%.3f  n=%s/%s  off=%s mas  contrast=%s  ok=%s' % (
                b['l_lo'], b['l_hi'], b['n_roman'], b['n_jwst'],
                None if b['off_mas'] is None else round(b['off_mas'], 1),
                None if b['contrast'] is None else round(b['contrast'], 1), b['ok']))
        if bad and not args.allow_frame_offset:
            raise RuntimeError(f'{len(bad)} block(s) show a coherent Roman-vs-JWST offset > '
                               f'{jrm.FRAME_TOL_MAS} mas; see frame_check.json. Fix the frame tie, '
                               f'do not widen the match radius (override: --allow-frame-offset).')

    _log(f'matching at {args.radius}" (crowd {args.crowd_radius}")')
    fluxes = {b: _col(jw, f'flux_jy_{b}', np.float64) for b in JWST_BANDS}
    m = jrm.match_roman_to_jwst(r_ra, r_dec, j_ra, j_dec, jwst_flux_jy=fluxes,
                                radius_arcsec=args.radius, crowd_radius_arcsec=args.crowd_radius,
                                workers=args.workers)
    near = m['nearest']
    has = near >= 0
    _log(f'matched {int(has.sum())} / {n} ({has.mean():.3f}); '
         f'isolated {(m["n_within_crowd"] == 1).mean():.3f}; truncated sums {int(m["sum_truncated"].sum())}')

    def jcol(name, dtype=np.float32, fill=np.nan):
        src = _col(jw, name, fill=None if dtype in (np.float32, np.float64) else fill)
        out = np.full(n, fill, dtype=dtype)
        out[has] = src[near[has]]
        return out

    l_deg, b_deg = jrm.galactic_lb(r_ra, r_dec)
    cols = {
        'roman_id': r_id,
        'ra': r_ra, 'dec': r_dec,
        'l': l_deg.astype(np.float64), 'b': b_deg.astype(np.float64),
        'ra_err_mas': _col(rom, 'ra_err_mas', np.float32),
        'dec_err_mas': _col(rom, 'dec_err_mas', np.float32),
        'n_astro': n_astro.astype(np.int16),
        'pos_from_astro_bands': pos_astro,
        'confused': confused,
        'r_ref_ok': r_ref_ok,
        'astro_clip_rescued': (rescued if rescued is not None else np.zeros(n, bool)),
        'n_det': _col(rom, 'n_det').astype(np.int16),
        'n_visits': _col(rom, 'n_visits').astype(np.int16),
        'mjd_mean': _col(rom, 'mjd_mean', np.float64),
        'min_nn_dist_arcsec': _col(rom, 'min_nn_dist_arcsec', np.float32),
        'nb_sep_arcsec': _col(nb, 'nb_sep_arcsec', np.float32),
        'nb_saturated': _col(nb, 'nb_saturated', fill=False).astype(bool),
        'n_brighter_within_0p4': _col(nb, 'n_brighter_within_0p4', fill=0).astype(np.int16),
    }
    for b in jrm.ROMAN_BANDS:
        cols[f'r_{b}_mag'] = _col(rom, f'{b}_mag', np.float32)
        cols[f'r_{b}_mag_err'] = _col(rom, f'{b}_mag_err', np.float32)
        cols[f'r_{b}_n'] = _col(rom, f'{b}_n').astype(np.int16)
    cols.update({
        'j_matched': has,
        'j_sep_arcsec': m['sep_arcsec'].astype(np.float32),
        'j_n_within_radius': m['n_within_radius'].astype(np.int16),
        'j_n_within_crowd': m['n_within_crowd'].astype(np.int16),
        'j_isolated': m['n_within_crowd'] == 1,
        'j_sum_truncated': m['sum_truncated'],
        'j_ra': jcol('skycoord_ref_ra', np.float64),
        'j_dec': jcol('skycoord_ref_dec', np.float64),
        'j_n_merged': jcol('n_merged', np.int8, 0),
        'j_n_filt_independent': jcol('n_filt_independent', np.int8, 0),
        'j_cmd_default': jcol('cmd_default', bool, False),
        'j_oksep_pass': jcol('oksep_pass', bool, False),
        'j_spike_artifact': jcol('spike_artifact', bool, False),
    })
    # joint_tile stays an Arrow array: 20.5M python strings would cost >1 GB for nothing
    tile = jw.column('joint_tile').combine_chunks()
    taken = pc.take(tile, pa.array(np.where(has, near, 0)))
    cols['j_tile'] = pc.if_else(pa.array(has), taken, pa.scalar(None, type=taken.type))
    for b in JWST_BANDS:
        cols[f'j_{b}_mag'] = jcol(f'mag_ab_{b}')
        cols[f'j_{b}_mag_err'] = jcol(f'emag_ab_{b}')
        cols[f'j_{b}_qfit'] = jcol(f'qfit_{b}')
        cols[f'j_{b}_sky_clean'] = jcol(f'sky_clean_{b}', bool, False)
        cols[f'j_{b}_saturated'] = (jcol(f'is_saturated_{b}', bool, False)
                                    | jcol(f'replaced_saturated_{b}', bool, False))
        cols[f'j_{b}_sum_mag'] = jrm.flux_jy_to_mag_ab(m['flux_sum'][b]).astype(np.float32)

    table = pa.table({k: (v if isinstance(v, (pa.Array, pa.ChunkedArray)) else pa.array(v))
                      for k, v in cols.items()})
    meta = {b'description': (f'JWST-GC (10678) joint m8_dedup catalog matched onto Roman 1054 '
                             f'{Path(args.roman).name} (one row per Roman object); all magnitudes '
                             f'AB; j_* = nearest JWST source within the match radius').encode()}
    table = table.replace_schema_metadata(meta)
    args.out.mkdir(parents=True, exist_ok=True)
    final = args.out / f'{args.out_name}.parquet'
    tmp = final.with_suffix('.parquet.tmp')
    pq.write_table(table, tmp, compression='zstd', row_group_size=1 << 20)
    os.replace(tmp, final)

    joint_prov = Path(args.jwst).with_suffix('.prov.json')
    jp = json.loads(joint_prov.read_text()) if joint_prov.exists() else {}
    prov = dict(
        built=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        code_sha=_git_sha(Path(__file__).resolve().parents[2]),
        n_rows=int(n), n_columns=table.num_columns,
        radius_arcsec=args.radius, crowd_radius_arcsec=args.crowd_radius,
        frac_matched=float(has.mean()), frac_isolated=float((m['n_within_crowd'] == 1).mean()),
        n_sum_truncated=int(m['sum_truncated'].sum()),
        inputs=[_fstat(args.roman), _fstat(args.neighbours), _fstat(args.jwst)],
        joint_catalog={k: jp.get(k) for k in ('pipeline_tag', 'tile_kind', 'n_rows_total', 'n_tiles',
                                              'roll_corrected', 'dedup_radius_arcsec', 'winner_rule')},
        frame_check=frame, positions_shifted=False,
        elapsed_s=round(time.time() - t0, 1))
    (args.out / f'{args.out_name}.prov.json').write_text(json.dumps(prov, indent=1))
    _log(f'wrote {final} ({final.stat().st_size / 1e9:.2f} GB) in {time.time() - t0:.0f}s')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--roman', default=ROMAN_DEFAULT)
    ap.add_argument('--neighbours', default=NEIGH_DEFAULT)
    ap.add_argument('--jwst', default=JWST_DEFAULT)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--out-name', default=OUT_NAME,
                    help='output basename (e.g. gctreasury10678_x_roman1054v4.1 for a v4.1 input)')
    ap.add_argument('--radius', type=float, default=jrm.DEFAULT_RADIUS_ARCSEC)
    ap.add_argument('--crowd-radius', type=float, default=jrm.DEFAULT_CROWD_RADIUS_ARCSEC)
    ap.add_argument('--workers', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', -1)))
    ap.add_argument('--limit', type=int, default=None, help='first N Roman rows (test builds)')
    ap.add_argument('--limit-jwst', action='store_true', help='apply --limit to the JWST rows too')
    ap.add_argument('--skip-frame-check', action='store_true')
    ap.add_argument('--allow-frame-offset', action='store_true',
                    help='record a large frame offset but build anyway (needs a written reason)')
    build(ap.parse_args())


if __name__ == '__main__':
    main()
