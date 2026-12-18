#!/usr/bin/env python
"""Detector-aware tile-overlap offsets for the 10678 F212N module term (JWST-GC/data-qa#394 item 4).

Read-only.  Input for ``fit_overlaps_10678.py``, whose ``self-cal D (full), all pairs``
fit gives the B - A module term of the F212N detector-affine rows
(``solve_f212n_module_translation_10678.py --anchor selfcal+overlap``).

For every pair of 10678 F212N m7 vetted catalogs from different tiles whose footprints
overlap, pair the same stars, assign each star to a detector in each view from the crf
``S_REGION`` footprints (all dither exposures), and write per-(pair, det_a, det_b) group
offsets ``b - a`` (E, N; mas).  Each tile is pinned to Gaia + VIRAC2 by a shift in
production, so a module scale error appears as ``s * (c_a - c_b)`` instead of being
absorbed by free per-exposure shifts.

SAME-STAR PAIRS (CLAUDE.md astrometry rule #1): both catalogs are dense, so the pairs
come from the sanctioned path, never a hand-rolled nearest-neighbour match: a verified
``measure_offset`` tie (``confirm_windows=True``, not swept, < 45 mas), then the pairs of
``local_residual_map`` in one giant cell (match radius 0.15 arcsec).  This is the
measurement ``module_check.py`` made per pair.  Pairs more than 80 mas from the tie and
3-sigma outliers in E or N are dropped before grouping.  (The 2026-12-14 run that the
table's ``fit_results.json`` came from used a hand-rolled mutual-nearest-neighbour match
within 0.15 arcsec instead; see the PR 1452 history.)

Also writes, per tile, the V2V3 -> sky (E, N) Jacobian and the module geometric centres
from the footprints.

THE PAIR LIST (``--pairs-log``) is the ``kind == 'jj'`` records of a JSON-lines log
written by the read-only scratch script ``module_check.py`` (job 55451700, 2026-12-14,
beside the default log).  Its rule: F212N m7 vetted catalogs (``nrca``/``nrcb``) of
DIFFERENT tiles whose RA/Dec bounding boxes overlap, at least 100 stars matched within
0.15 arcsec, and a verified ``measure_offset`` tie (``confirm_windows=True``, not swept,
< 45 mas); records without ``E`` (tie not verified) are skipped here.  ``a`` is the first
catalog in sorted path order.  The 2026-12-14 run: 249 pairs, 67 tiles, 847 rows.

Outputs in OUTDIR: ``tile_geometry.json`` (reused if present) and ``overlap_groups.ecsv``.

Usage: python overlap_dettest_10678.py OUTDIR [--nproc N] [--field-root DIR] [--pairs-log FILE]
"""
import argparse
import functools
import glob
import json
import os
import re
import warnings
from multiprocessing import Pool

import numpy as np
import astropy.units as u
from astropy.io import fits
from astropy.table import Table
from astropy.utils.exceptions import AstropyWarning
from matplotlib.path import Path

FIELD_ROOT = '/orange/adamginsburg/jwst/gc-treasury'
PAIRS_LOG = (f'{FIELD_ROOT}/distortion_comparison_10678/reference_comparison_20261214/'
             'romanv4_compare/module_check_55451700.log')
MATCH_RADIUS = 0.15    # arcsec, same-star pairing after the verified tie
MAX_TIE_MAS = 45.0     # module_check.py's limit; local_residual_map needs < MATCH_RADIUS / 3
COLUMNS = ('a', 'ma', 'b', 'mb', 'da', 'db', 'n', 'E', 'N', 'eE', 'eN', 'ra', 'dec',
           'fa1', 'fa2', 'fa3', 'fa4', 'fb1', 'fb2', 'fb3', 'fb4')


def catpath(catdir, obs, mod):
    return f'{catdir}/f212n_{mod}_o{obs}_indivexp_merged_resbgsub_m7_dao_basic_vetted.fits'


def coords(path):
    from jwst_gc_pipeline.photometry.visit_consensus import catalog_coords, select_reliable_stars
    t = Table.read(path)
    return catalog_coords(t)[select_reliable_stars(t)]


def parse_sregion(s):
    v = np.array([float(x) for x in re.findall(r'[-+]?\d+\.\d+', s)])
    return v[0::2], v[1::2]


def tile_geometry(obs, pipe):
    """Footprints of every exposure x detector, module centres, and V2V3->sky Jacobian."""
    warnings.simplefilter('ignore', AstropyWarning)
    frames = sorted(glob.glob(f'{pipe}/jw10678{obs}*_nrc[ab][1-4]_destreak_o{obs}_crf.fits'))
    polys = []
    for f in frames:
        det = re.search(r'_(nrc[ab][1-4])_', f).group(1)
        ra, dec = parse_sregion(fits.getheader(f, 'SCI')['S_REGION'])
        exp = re.search(r'jw\d{11}_\d{5}_(\d{5})_', f).group(1)
        polys.append(dict(det=det, exp=exp, ra=ra.tolist(), dec=dec.tolist()))
    # V2V3 -> sky Jacobian from the header: theta = ROLL_REF + ROLLARC (deg); columns
    # (V2, V3), rows (E, N).  Checked against the production GWCS for o085:
    # J = [[-0.0041, 1.0], [-1.0, -0.0041]].
    ref = next((f for f in frames if '_nrca1_' in f), frames[0])
    h = fits.getheader(ref, 'SCI')
    th = np.radians(h['ROLL_REF'] + h.get('ROLLARC', 0.0) / 3600.0)
    J = np.array([[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]])
    cen = {}
    for m in ('nrca', 'nrcb'):
        P = [p for p in polys if p['det'].startswith(m)]
        if P:
            cen[m] = (float(np.mean([np.mean(p['ra']) for p in P])),
                      float(np.mean([np.mean(p['dec']) for p in P])))
    return dict(obs=obs, polys=polys, J=J.tolist(), cen=cen, ref=os.path.basename(ref))


def fractions(ra, dec, polys, mod):
    """Per star, fraction of covering exposures on each of the module's 4 detectors (n x 4) and total."""
    dets = [f'{mod}{k}' for k in range(1, 5)]
    ra0, de0 = np.median(ra), np.median(dec)
    cosd = np.cos(np.radians(de0))
    x, y = (ra - ra0) * cosd * 3600, (dec - de0) * 3600
    counts = np.zeros((len(ra), 4))
    for p in polys:
        if p['det'] not in dets:
            continue
        px = (np.array(p['ra']) - ra0) * cosd * 3600
        py = (np.array(p['dec']) - de0) * 3600
        counts[Path(np.c_[px, py]).contains_points(np.c_[x, y]), dets.index(p['det'])] += 1
    tot = counts.sum(1)
    return counts / np.maximum(tot, 1)[:, None], tot


def clip(v, n=5):
    m = np.ones(len(v), bool)
    for _ in range(n):
        mu, sd = np.median(v[m]), np.std(v[m])
        m = np.abs(v - mu) < 3 * sd
    return m


def same_star_pairs(a, b, radius=MATCH_RADIUS):
    """Indices (ia, ib) of same-star pairs and the verified tie, or (None, None, reason).

    measure_offset (offset-histogram peak, density-immune) must give a verified small
    tie first; only then does local_residual_map pair stars (it refuses otherwise)."""
    from jwst_gc_pipeline.photometry.astrometry_offsets import local_residual_map, measure_offset
    g = measure_offset(a, b, maxsep=3.0 * u.arcsec, confirm_windows=True)
    if g is None or not g['ok'] or g['swept'] or g['off'] > MAX_TIE_MAS:
        return None, None, ('tie not verified' if g is None
                            else f"ok={g['ok']} swept={g['swept']} off={g['off']:.1f}")
    m = local_residual_map(a, b, g, cell_arcsec=3600.0, match_radius=radius * u.arcsec,
                           min_stars=10, return_pairs=True)
    return np.asarray(m['pairs']['ia']), np.asarray(m['pairs']['ib']), g


def job(args):
    (oa, ma), (ob, mb), geo, catdir = args
    warnings.simplefilter('ignore', AstropyWarning)
    a, b = coords(catpath(catdir, oa, ma)), coords(catpath(catdir, ob, mb))
    ia, ib, g = same_star_pairs(a, b)
    if ia is None or len(ia) < 50:
        return []
    dE, dN = a[ia].spherical_offsets_to(b[ib])
    E, N = dE.to(u.mas).value, dN.to(u.mas).value
    k = (np.hypot(E - g['dra'], N - g['ddec']) < 80)
    k &= clip(E) & clip(N)
    ia, ib, E, N = ia[k], ib[k], E[k], N[k]
    ra, dec = a[ia].ra.deg, a[ia].dec.deg
    fa, ta = fractions(ra, dec, geo[oa]['polys'], ma)
    fb, tb = fractions(ra, dec, geo[ob]['polys'], mb)
    keep = (ta > 0) & (tb > 0)
    out = []
    domA, domB = fa.argmax(1), fb.argmax(1)

    def row(s, da, db):
        r = dict(a=oa, ma=ma, b=ob, mb=mb, da=da, db=db, n=int(s.sum()),
                 E=float(np.mean(E[s])), N=float(np.mean(N[s])),
                 eE=float(np.std(E[s]) / np.sqrt(s.sum())), eN=float(np.std(N[s]) / np.sqrt(s.sum())),
                 ra=float(np.mean(ra[s])), dec=float(np.mean(dec[s])))
        for kk in range(4):
            r[f'fa{kk + 1}'] = float(np.mean(fa[s, kk]))
            r[f'fb{kk + 1}'] = float(np.mean(fb[s, kk]))
        return r

    for i in range(4):
        for j in range(4):
            s = keep & (domA == i) & (domB == j)
            if s.sum() >= 20:
                out.append(row(s, f'{ma}{i + 1}', f'{mb}{j + 1}'))
    if keep.sum() >= 20:
        out.append(row(keep, 'ALL', 'ALL'))
    return out


def read_pairs(pairs_log):
    with open(pairs_log) as fh:
        rows = [json.loads(line) for line in fh if line.startswith('{')]
    return [(tuple(r['a'].split('_')), tuple(r['b'].split('_')))
            for r in rows if r.get('kind') == 'jj' and 'E' in r]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('outdir')
    ap.add_argument('--nproc', type=int, default=5)
    ap.add_argument('--field-root', default=FIELD_ROOT,
                    help='holds catalogs/ (m7 vetted) and F212N/pipeline/ (destreak crf)')
    ap.add_argument('--pairs-log', default=PAIRS_LOG,
                    help="JSON lines with kind='jj' tile pairs (see the module docstring)")
    args = ap.parse_args(argv)
    catdir = f'{args.field_root}/catalogs'
    pipe = f'{args.field_root}/F212N/pipeline'
    os.makedirs(args.outdir, exist_ok=True)
    pairs = read_pairs(args.pairs_log)
    tiles = sorted({p[0][0] for p in pairs} | {p[1][0] for p in pairs})
    gfile = f'{args.outdir}/tile_geometry.json'
    if os.path.exists(gfile):
        with open(gfile) as fh:
            geo = {g['obs']: g for g in json.load(fh)}
    else:
        with Pool(args.nproc) as pool:
            geo = {g['obs']: g for g in pool.map(functools.partial(tile_geometry, pipe=pipe), tiles)}
        with open(gfile, 'w') as fh:
            json.dump(list(geo.values()), fh)
    print(json.dumps(dict(kind='info', n_pairs=len(pairs), n_tiles=len(tiles))), flush=True)
    res = []
    work = [(p, q, {p[0]: geo[p[0]], q[0]: geo[q[0]]}, catdir) for p, q in pairs]
    with Pool(args.nproc) as pool:
        # imap (ordered): the row order of overlap_groups.ecsv follows the pair list, so
        # the bootstrap in fit_overlaps_10678.py is repeatable from run to run.
        for i, r in enumerate(pool.imap(job, work)):
            res.extend(r)
            if i % 25 == 0:
                print(json.dumps(dict(kind='progress', done=i + 1)), flush=True)
    Table(rows=[[r.get(k) for k in COLUMNS] for r in res], names=COLUMNS).write(
        f'{args.outdir}/overlap_groups.ecsv', overwrite=True)
    print(json.dumps(dict(kind='done', n_rows=len(res))), flush=True)


if __name__ == '__main__':
    main()
