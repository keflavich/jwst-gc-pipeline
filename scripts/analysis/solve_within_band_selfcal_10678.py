#!/usr/bin/env python
"""Within-band, reference-free per-detector self-consistency solve for gc-treasury (10678).

A detector placed wrongly in ``detector -> v2v3`` is a SELF-CONSISTENCY failure:
every star it shares with another detector, seen in another exposure of the same
band, lands in a different place.  This measures that directly, with no external
catalog and no second band.

``pairs`` (one tile and band at a time):

1. stars: the per-frame hybpsf m3 daophot catalogs, PIXEL positions only
   (``flags == 0``, S/N > 30, ``qfit < 0.15``, at most 4000 per frame);
2. pixel -> world through the frame's own ``_cal`` GWCS (stock ``assign_wcs`` plus
   the roll; no offsets table, no DVA correction, no detector-affine correction);
3. every pair of frames from DIFFERENT exposures sharing >= 40 stars: a verified
   swept tie (``measure_offset``, ``confirm_windows=True``, < 40 mas), then
   same-star pairs from a one-cell ``local_residual_map``;
4. residual = position(f2) - position(f1) in f1's V2V3, clipped mean, in three
   frame variants: ``cal`` (step 2 as is), ``dva`` (plus the inter-detector DVA
   translation ``DVASHRA``/``DVASHDE`` of each frame) and ``full`` (the delivered
   ``_destreak`` GWCS, which adds the offsets-table rows).

``solve`` (per band and axis, all tiles together):

    r(f1 -> f2) = (E[exp2] + D[det2]) - (E[exp1] + D[det1])

with E one offset per exposure and D one per detector, gauge sum(D) = 0, weights
1/(sem^2 + 0.3^2) and iterative 4-sigma pair clipping.  D is the position ERROR;
the correction is -D.  The module term is mean(D_B) - mean(D_A).  The per-tile
solve gives the same quantity tile by tile (tiles whose only cross-module link is
a pair of inner detectors are kept; tiles with no cross-module pair are not).

WHAT D SEES AND WHAT IT DOES NOT.  A rigid similarity of the whole focal plane
(one scale, one rotation, acting inside every detector too) moves both stars of a
pair by the same amount up to the dither, which the per-exposure E absorbs: D
cannot see it.  A detector displaced as a whole in V2V3 it does see.  So a pattern
of D that grows outward from the module centre measures the detectors' placement
minus their own scale (JWST-GC/data-qa#394 item 4: 23 / 41 ppm for module A / B in
the ``dva`` frame; production tile overlaps, which see the whole scale, leave
5 / 2 +- 2 ppm once these shifts are removed).

The ``dva`` variant is the frame the detector-affine table acts in (the table edits
``detector -> v2v3``; DVA is applied after it), so its D is what the table's F212N
rows remove (``solve_f212n_module_translation_10678.py --anchor selfcal`` writes
-D).  Its frames come from ``_cal`` plus a header translation, which the
detector-affine hook never touches (it edits the ``_destreak`` frames), so it is
always the uncorrected frame.  The ``full`` variant adds the offsets-table rows,
which the m2 checkpoint re-measures after any change of ``detector -> v2v3``.

``solve`` also writes, per detector, the tile-to-tile spread of its within-module
shift D' = D - mean(D of its module) (``per_tile_within_module``).

Usage:
    python scripts/analysis/solve_within_band_selfcal_10678.py pairs --band F212N \\
        --outdir DIR -j 48 [OBS ...]
    python scripts/analysis/solve_within_band_selfcal_10678.py solve --band F212N \\
        --outdir DIR --json within_band_F212N.json
"""
import argparse
import collections
import datetime
import glob
import json
import os
import re
import warnings
from multiprocessing import Pool

import numpy as np

FIELD_ROOT = '/orange/adamginsburg/jwst/gc-treasury'
PROGRAM = '10678'
NMAX = 4000
VARIANTS = ('cal', 'dva', 'full')


def _clipped_mean(v, n=4):
    k = np.isfinite(v)
    for _ in range(n):
        mu, sd = np.mean(v[k]), np.std(v[k])
        k &= np.abs(v - mu) < 3 * sd
    return float(np.mean(v[k])), float(np.std(v[k]) / np.sqrt(k.sum())), int(k.sum())


def _unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def load_frame(root, catpath):
    """Stars of one frame: pixel positions through the ``_cal`` GWCS, plus the per-frame
    constant translations of the ``dva`` and ``full`` variants (deg, RA coordinate)."""
    from astropy.io import fits
    from astropy.table import Table
    from stdatamodels.jwst import datamodels
    from jwst_gc_pipeline.photometry.naming import perframe_name_re
    base = os.path.basename(catpath)
    band, det, visit, vg, ex = perframe_name_re().search(base).groups()
    band = band.upper()
    obs = re.search(r'_o(\d{3})_', base).group(1)
    cal = f'{root}/{band}/pipeline/jw{PROGRAM}{obs}{visit}_{vg}_{ex}_{det}_cal.fits'
    t = Table.read(catpath)
    snr = np.asarray(t['flux_fit']) / np.asarray(t['flux_err'])
    sel = ((np.asarray(t['flags']) == 0) & (snr > 30) & (np.asarray(t['qfit']) < 0.15)
           & np.isfinite(t['x_fit']) & np.isfinite(t['y_fit']))
    idx = np.nonzero(sel)[0]
    if len(idx) > NMAX:
        idx = idx[np.argsort(-snr[idx])[:NMAX]]
    x, y = np.asarray(t['x_fit'])[idx], np.asarray(t['y_fit'])[idx]
    dm = datamodels.open(cal)
    g = dm.meta.wcs
    ra, dec = (np.asarray(v) for v in g(x, y))
    r0, d0 = g(1023.5, 1023.5)
    dm.close()
    ok = np.isfinite(ra) & np.isfinite(dec)
    ds = cal.replace('_cal.fits', '_destreak.fits')
    hd = fits.getheader(ds, 'SCI')
    dva = (float(hd.get('DVASHRA', 0.0)), float(hd.get('DVASHDE', 0.0)))
    dd = datamodels.open(ds)
    r1, d1 = dd.meta.wcs(1023.5, 1023.5)
    dd.close()
    return dict(det=det, exp=int(ex), visit=int(visit), x=x[ok], y=y[ok], ra=ra[ok], dec=dec[ok],
                g=g, cal=os.path.basename(cal),
                sh=dict(cal=(0.0, 0.0), dva=dva, full=(float(r1 - r0), float(d1 - d0))))


def measure_pair(f1, f2):
    """Residual of f2 minus f1 on their shared stars, in f1's V2V3, per variant (mas)."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from scipy.spatial import cKDTree
    from jwst_gc_pipeline.photometry.astrometry_offsets import local_residual_map, measure_offset
    r1 = np.radians(1.0 / 3600)
    # geometric overlap cut (stars of each frame with ANY star of the other within 1"): speed only
    k1 = cKDTree(_unitvec(f2['ra'], f2['dec'])).query_ball_point(
        _unitvec(f1['ra'], f1['dec']), r=r1, return_length=True) > 0
    if k1.sum() > 1500:   # deterministic cap: the first 1500 overlap stars of f1 (S/N order)
        k1[np.nonzero(k1)[0][1500:]] = False
    k2 = cKDTree(_unitvec(f1['ra'][k1], f1['dec'][k1])).query_ball_point(
        _unitvec(f2['ra'], f2['dec']), r=r1, return_length=True) > 0
    f1 = dict(f1, x=f1['x'][k1], y=f1['y'][k1], ra=f1['ra'][k1], dec=f1['dec'][k1])
    f2 = dict(f2, x=f2['x'][k2], y=f2['y'][k2], ra=f2['ra'][k2], dec=f2['dec'][k2])
    a = SkyCoord(f1['ra'] * u.deg, f1['dec'] * u.deg)
    b = SkyCoord(f2['ra'] * u.deg, f2['dec'] * u.deg)
    rec = dict(d1=f1['det'], e1=f1['exp'], v1=f1['visit'], d2=f2['det'], e2=f2['exp'],
               v2=f2['visit'])
    tie = measure_offset(a, b, maxsep=0.5 * u.arcsec, confirm_windows=True)
    if tie is None or not tie.get('ok') or tie.get('swept') or tie['off'] > 40:
        rec['error'] = 'tie'
        return rec
    mrad = max(0.1, 3.5 * float(tie['off']) / 1000.0)   # the guard needs off < radius/3
    mp = local_residual_map(a, b, tie, cell_arcsec=3600.0, match_radius=mrad * u.arcsec,
                            min_stars=10, return_pairs=True)
    ia, ib = np.asarray(mp['pairs']['ia']), np.asarray(mp['pairs']['ib'])
    if len(ia) < 15:
        rec.update(error='pairs', n=int(len(ia)))
        return rec
    w2v = f1['g'].get_transform('world', 'v2v3')
    for var in VARIANTS:
        s1, s2 = f1['sh'][var], f2['sh'][var]
        v2a, v3a = (np.asarray(t) for t in w2v(f1['ra'][ia] + s1[0], f1['dec'][ia] + s1[1]))
        v2b, v3b = (np.asarray(t) for t in w2v(f2['ra'][ib] + s2[0], f2['dec'][ib] + s2[1]))
        m2, e2, n2 = _clipped_mean((v2b - v2a) * 1e3)
        m3, e3, n3 = _clipped_mean((v3b - v3a) * 1e3)
        rec[var] = dict(dv2=m2, ev2=e2, dv3=m3, ev3=e3, n2=n2, n3=n3)
    rec.update(n=int(len(ia)), tie_mas=float(tie['off']))
    return rec


def tile_pairs(task):
    """All different-exposure frame pairs of one tile and band -> ``selfcal_{obs}_{band}.jsonl``."""
    root, outdir, obs, band = task
    out = f'{outdir}/selfcal_{obs}_{band}.jsonl'
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return out
    from scipy.spatial import cKDTree
    warnings.simplefilter('ignore')
    cats = sorted(glob.glob(f'{root}/{band}/{band.lower()}_nrc*_o{obs}_visit*_exp*'
                            f'_hybpsf_m3_daophot_basic.fits'))
    frames = [load_frame(root, c) for c in cats]
    trees = [cKDTree(_unitvec(f['ra'], f['dec'])) for f in frames]
    rad = np.radians(0.3 / 3600)
    with open(out + '.tmp', 'w') as fh:
        fh.write(json.dumps(dict(kind='frames', obs=obs, band=band, n=len(frames),
                                 frames=[dict(det=f['det'], exp=f['exp'], visit=f['visit'],
                                              nstar=len(f['x']), sh=f['sh']) for f in frames]))
                 + '\n')
        for i in range(len(frames)):
            for j in range(i + 1, len(frames)):
                if (frames[i]['exp'], frames[i]['visit']) == (frames[j]['exp'], frames[j]['visit']):
                    continue
                nn = trees[j].query_ball_point(_unitvec(frames[i]['ra'], frames[i]['dec']), r=rad,
                                               return_length=True)
                if (nn > 0).sum() < 40:
                    continue
                r = measure_pair(frames[i], frames[j])   # sequential: GWCS objects pickle slowly
                r.update(kind='pair', obs=obs, obs2=obs, band=band)
                fh.write(json.dumps(r) + '\n')
                fh.flush()
    os.replace(out + '.tmp', out)
    return out


def load_pairs(outdir, band):
    pairs = []
    for f in sorted(glob.glob(f'{outdir}/selfcal_*_{band}.jsonl')):
        with open(f) as fh:
            for line in fh:
                r = json.loads(line)
                if r.get('kind') == 'pair' and 'error' not in r:
                    pairs.append(r)
    return pairs


def solve(pairs, var, axis, per_tile=False, floor=0.3, nclip=5):
    """Least-squares E (per exposure) + D (per detector, or per tile and detector)."""
    def ekey(p, k):
        return (p['obs'] if k == 1 else p.get('obs2', p['obs']), p[f'v{k}'], p[f'e{k}'])
    if per_tile:
        dkeys = sorted({(p['obs'], p['d1']) for p in pairs} | {(p['obs'], p['d2']) for p in pairs})

        def dk(p, k):
            return (p['obs'], p[f'd{k}'])
    else:
        dkeys = [(None, d) for d in sorted({p['d1'] for p in pairs} | {p['d2'] for p in pairs})]

        def dk(p, k):
            return (None, p[f'd{k}'])
    exps = sorted({ekey(p, 1) for p in pairs} | {ekey(p, 2) for p in pairs})
    ie = {e: i for i, e in enumerate(exps)}
    idd = {d: len(exps) + i for i, d in enumerate(dkeys)}
    npar = len(exps) + len(dkeys)
    A = np.zeros((len(pairs), npar))
    y, w = np.zeros(len(pairs)), np.zeros(len(pairs))
    for i, p in enumerate(pairs):
        A[i, ie[ekey(p, 2)]] += 1
        A[i, ie[ekey(p, 1)]] -= 1
        A[i, idd[dk(p, 2)]] += 1
        A[i, idd[dk(p, 1)]] -= 1
        y[i] = p[var][f'dv{axis}']
        w[i] = 1 / (p[var][f'ev{axis}'] ** 2 + floor ** 2)
    gauges = collections.defaultdict(list)          # sum of D = 0 per tile (or globally)
    for d, j in idd.items():
        gauges[d[0]].append(j)
    G = np.zeros((len(gauges), npar))
    for i, js in enumerate(gauges.values()):
        G[i, js] = 1
    keep = np.ones(len(y), bool)
    for _ in range(nclip):
        Aw = A[keep] * np.sqrt(w[keep])[:, None]
        x, *_ = np.linalg.lstsq(np.vstack([Aw, G * 1e3]),
                                np.concatenate([y[keep] * np.sqrt(w[keep]), np.zeros(len(G))]),
                                rcond=None)
        res = y - A @ x
        s = 1.4826 * np.median(np.abs(res[keep]))
        newkeep = np.abs(res) < 4 * max(s, 0.2)
        if (newkeep == keep).all():
            break
        keep = newkeep
    Aw = A[keep] * np.sqrt(w[keep])[:, None]
    chi2 = np.sum(w[keep] * res[keep] ** 2) / max(keep.sum() - npar + len(G), 1)
    M = np.vstack([Aw, G * 1e3])
    cov = np.linalg.pinv(M.T @ M) * chi2
    D = {d: (float(x[j]), float(np.sqrt(cov[j, j]))) for d, j in idd.items()}
    stats = dict(npairs=int(len(y)), nkept=int(keep.sum()), rms=float(np.std(res[keep])),
                 chi2r=float(chi2))
    return D, stats, cov, idd, x


def module_diff(cov, idd, x, tile=None):
    """mean(D_B) - mean(D_A) and its error, for one tile (or the global solve)."""
    a = [idd[k] for k in idd if k[0] == tile and k[1][3] == 'a']
    b = [idd[k] for k in idd if k[0] == tile and k[1][3] == 'b']
    if not a or not b:
        return None
    v = np.zeros(cov.shape[0])
    v[b] = 1 / len(b)
    v[a] = -1 / len(a)
    return float(v @ x), float(np.sqrt(v @ cov @ v))


def within_module_summary(per_det):
    """Tile-to-tile spread of each detector's within-module shift D' = D - mean(D of its
    module), from the per-tile solve (``per_det``: one ``D`` dict per axis, keyed
    ``(tile, det)``).  D' needs only the module's own four detectors, so tiles without
    a cross-module pair count too.  Per detector and axis: [median, 1.4826 MAD, n]."""
    out = {}
    for ax, D in zip(('V2', 'V3'), per_det):
        vals = collections.defaultdict(list)
        for tile in sorted({k[0] for k in D}):
            for m in 'ab':
                dets = [f'nrc{m}{i}' for i in range(1, 5)]
                if not all((tile, d) in D for d in dets):
                    continue
                mu = np.mean([D[(tile, d)][0] for d in dets])
                for d in dets:
                    vals[d].append(D[(tile, d)][0] - mu)
        for d, v in vals.items():
            v = np.asarray(v)
            med = float(np.median(v))
            out.setdefault(d.upper(), {})[ax] = [med, float(1.4826 * np.median(np.abs(v - med))),
                                                 int(len(v))]
    return out


def run_solve(outdir, band):
    pairs = load_pairs(outdir, band)
    if not pairs:
        raise SystemExit(f'no {band} pairs under {outdir}')
    cross = {p['obs'] for p in pairs if p['d1'][3] != p['d2'][3]}
    out = dict(program=PROGRAM, band=band, n_pairs=len(pairs), n_tiles=len({p['obs'] for p in pairs}),
               n_tiles_cross_module=len(cross), solved=datetime.date.today().isoformat(),
               note='D = position error (correction = -D); module_B_minus_A = mean(D_B) - mean(D_A); '
                    'mas, V2V3; rigid focal-plane similarity unconstrained (gauge)', variants={})
    for var in VARIANTS:
        rec = dict(detectors={}, fit={})
        md = []
        for axis in ('2', '3'):
            D, st, cov, idd, x = solve(pairs, var, axis)
            md.append(module_diff(cov, idd, x))
            rec['fit'][f'V{axis}'] = st
            for k, v in D.items():
                rec['detectors'].setdefault(k[1].upper(), {})[f'V{axis}'] = v
        rec['module_B_minus_A'] = dict(V2=md[0], V3=md[1])
        per, per_det = [], []
        for axis in ('2', '3'):
            D, st, cov, idd, x = solve(pairs, var, axis, per_tile=True)
            per.append({t: module_diff(cov, idd, x, tile=t) for t in sorted({k[0] for k in idd})})
            per_det.append(D)
        rec['per_tile_within_module'] = within_module_summary(per_det)
        tl = [t for t in per[0] if per[0][t] and per[1][t] and t in cross]
        rec['per_tile_B_minus_A'] = {t: dict(V2=per[0][t], V3=per[1][t]) for t in tl}
        if tl:
            b2 = np.array([per[0][t][0] for t in tl])
            b3 = np.array([per[1][t][0] for t in tl])
            rec['per_tile_summary'] = dict(n=len(tl), V2_median=float(np.median(b2)),
                                           V2_sd=float(np.std(b2, ddof=1)),
                                           V3_median=float(np.median(b3)),
                                           V3_sd=float(np.std(b3, ddof=1)))
        out['variants'][var] = rec
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('step', choices=('pairs', 'solve'))
    p.add_argument('obs', nargs='*', help='pairs: tiles to measure (default: every tile)')
    p.add_argument('--band', required=True, choices=('F212N', 'F480M'))
    p.add_argument('--root', default=FIELD_ROOT)
    p.add_argument('--outdir', required=True)
    p.add_argument('--json', help='solve: write the result here')
    p.add_argument('-j', '--jobs', type=int, default=8)
    a = p.parse_args(argv)
    if a.step == 'pairs':
        os.makedirs(a.outdir, exist_ok=True)
        obs = a.obs or sorted({re.search(r'_o(\d{3})_visit', f).group(1) for f in glob.glob(
            f'{a.root}/{a.band}/{a.band.lower()}_nrc*_o*_visit*_exp*_hybpsf_m3_daophot_basic.fits')})
        with Pool(a.jobs) as pool:
            for r in pool.imap_unordered(tile_pairs, [(a.root, a.outdir, o, a.band) for o in obs]):
                print(r, flush=True)
        return
    res = run_solve(a.outdir, a.band)
    for var, rec in res['variants'].items():
        md = rec['module_B_minus_A']
        print(f"[{var}] {a.band} B-A (V2, V3) = ({md['V2'][0]:+.3f} +- {md['V2'][1]:.3f}, "
              f"{md['V3'][0]:+.3f} +- {md['V3'][1]:.3f}) mas; per-tile {rec.get('per_tile_summary')}")
    if a.json:
        with open(a.json, 'w') as fh:
            json.dump(res, fh, indent=1)
        print('wrote', a.json)


if __name__ == '__main__':
    main()
