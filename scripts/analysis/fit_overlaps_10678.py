#!/usr/bin/env python
"""Fit the F212N module scale / rotation / B - A offset to production tile-overlap offsets.

JWST-GC/data-qa#394 item 4.  The ``self-cal D (full), all pairs`` record of the output
``fit_results.json`` is the module term the F212N detector-affine rows use
(``solve_f212n_module_translation_10678.py --anchor selfcal+overlap --overlap-fit``;
the solver records the file's sha1 in the table notes).

Input: OUTDIR/overlap_groups.ecsv and OUTDIR/tile_geometry.json from
``overlap_dettest_10678.py``.  Offset y = pos(view b) - pos(view a), (E, N) mas.  Per view
v (tile t, module m, detector fractions f):

   M_v = s_m (x - c_v) + w_m rot(x - c_v) + [m == B] J_t delta + J_t sum_k f_k D'_mk

 s_m > 0  : JWST module image too large (ppm).
 w_m > 0  : JWST positions rotated N->E about the module centre (fitted in urad;
            reported in arcsec, as module_affine 'rot').
 delta    : B - A module offset ``dV2, dV3``, V2V3 mas.
 D'       : within-module detector shifts (V2V3 mas, module mean removed): fixed from
            self-calibration, or free.

Tile anchors (each tile's shift to Gaia + VIRAC2) are NOT free parameters; that is what
makes the scale observable.  Uncertainties: bootstrap over tile pairs (``--nboot``,
``--seed``).

Fits written, in order: no detector correction; self-cal D (full); self-cal D (dva);
self-cal D (full) on same-module and on cross-module pairs only; detector shifts free;
then, if ``--roman-pertile`` is given, the same with each tile's per-module mean offset
to Roman 1054 v4 removed (that removes tile-anchor noise and carries no scale
information).  Finally the residual rms with the module scales fixed to each reference's
value is printed (not written).

Usage: python fit_overlaps_10678.py [OUTDIR] [--roman-pertile CSV|''] [--nboot N] [--seed S]
"""
import argparse
import json

import numpy as np
from astropy.table import Table

ROMAN_PERTILE = ('/orange/adamginsburg/jwst/gc-treasury/distortion_comparison_10678/'
                 'reference_comparison_20261214/romanv4_compare/v4_m7_pertile.csv')
NBOOT = 400
SEED = 394
# Within-band self-calibration D per detector (V2V3 mas; position ERROR), rounded to
# 0.01 mas from the 2026-12-13 solve output (SOLVE_OUTPUT.txt beside
# solve_within_band_selfcal_10678.py's JSON).  Against the 2026-12-14 per-tile JSON
# (within_band_F212N_pertile_20261214.json) they differ by <= 0.039 mas ('full') and
# <= 0.006 mas ('dva').  Kept as constants so fit_results.json, whose sha1 the table
# records, stays reproducible.
SELFCAL = {
    'full': {'nrca1': (1.70, 1.06), 'nrca2': (2.86, 2.36), 'nrca3': (0.75, 0.17), 'nrca4': (1.64, 1.79),
             'nrcb1': (-2.41, -0.21), 'nrcb2': (-2.88, -2.65), 'nrcb3': (-0.64, 0.12), 'nrcb4': (-1.00, -2.63)},
    'dva': {'nrca1': (1.78, 0.79), 'nrca2': (3.46, 2.45), 'nrca3': (0.84, -0.14), 'nrca4': (1.76, 1.87),
            'nrcb1': (-2.75, 0.60), 'nrcb2': (-3.51, -2.56), 'nrcb3': (-0.60, 0.09), 'nrcb4': (-0.99, -3.10)},
}
# JWST-too-large module scales (ppm; F212N medians) against each reference, for the
# fixed-scale residual comparison.
FIXED_SCALES = (('free', (None, None)), ('Roman', (16.3, 24.5)), ('Gaia', (21.2, 25.1)),
                ('VIRAC2', (4.9, 9.4)), ('zero', (0.0, 0.0)))


def within_module(D):
    out = {}
    for m in ('nrca', 'nrcb'):
        ks = [f'{m}{k}' for k in range(1, 5)]
        mu = np.mean([D[k] for k in ks], axis=0)
        for k in ks:
            out[k] = np.asarray(D[k]) - mu
    return out


def load(outdir):
    t = Table.read(f'{outdir}/overlap_groups.ecsv')
    with open(f'{outdir}/tile_geometry.json') as fh:
        geo = {g['obs']: g for g in json.load(fh)}
    return t, geo


def tan(ra, dec, c):
    return np.array([(ra - c[0]) * np.cos(np.radians(c[1])) * 3.6e6, (dec - c[1]) * 3.6e6])


def design(t, geo, dfix=None, dfree=False, centres=None):
    """Return A (2n x p), y (2n), pair index (2n), parameter names, pair keys."""
    names = ['sA', 'sB', 'wA', 'wB', 'dV2', 'dV3']
    if dfree:
        for m in ('nrca', 'nrcb'):
            for k in (1, 2, 3):
                names += [f'{m}{k}_V2', f'{m}{k}_V3']
    ip = {n: i for i, n in enumerate(names)}
    A, y, pid = [], [], []
    pairs = {}
    for r in t:
        key = (r['a'], r['ma'], r['b'], r['mb'])
        pi = pairs.setdefault(key, len(pairs))
        rowE, rowN = np.zeros(len(names)), np.zeros(len(names))
        yy = np.array([r['E'], r['N']], float)
        for sgn, obs, mod, fk in ((-1, r['a'], r['ma'], 'fa'), (+1, r['b'], r['mb'], 'fb')):
            g = geo[obs]
            J = np.asarray(g['J'])
            c = centres[(obs, mod)] if centres else g['cen'][mod]
            d = tan(r['ra'], r['dec'], c)                       # mas
            M = 'A' if mod == 'nrca' else 'B'
            rowE[ip[f's{M}']] += sgn * d[0] * 1e-6
            rowN[ip[f's{M}']] += sgn * d[1] * 1e-6
            rowE[ip[f'w{M}']] += sgn * d[1] * 1e-6
            rowN[ip[f'w{M}']] += sgn * -d[0] * 1e-6
            if M == 'B':
                rowE[ip['dV2']] += sgn * J[0, 0]
                rowE[ip['dV3']] += sgn * J[0, 1]
                rowN[ip['dV2']] += sgn * J[1, 0]
                rowN[ip['dV3']] += sgn * J[1, 1]
            f = np.array([r[f'{fk}{k}'] for k in range(1, 5)])
            if dfix is not None:
                Dsum = sum(f[k] * dfix[f'{mod}{k + 1}'] for k in range(4))
                yy -= sgn * (J @ Dsum)
            if dfree:
                for k in (1, 2, 3):
                    w = f[k - 1] - f[3]                          # gauge: D4 = -(D1+D2+D3)
                    for ax, col in ((0, 'V2'), (1, 'V3')):
                        rowE[ip[f'{mod}{k}_{col}']] += sgn * w * J[0, ax]
                        rowN[ip[f'{mod}{k}_{col}']] += sgn * w * J[1, ax]
        A += [rowE, rowN]
        y += list(yy)
        pid += [pi, pi]
    return np.array(A), np.array(y), np.array(pid), names, pairs


def weights(t, pid):
    """Each tile pair gets total weight 1, shared among its detector groups by star count."""
    n = np.repeat(np.asarray(t['n'], float), 2)
    w = np.zeros_like(n)
    for p in np.unique(pid):
        s = pid == p
        w[s] = n[s] / n[s].sum()
    return w


def fit(A, y, w, pid, nclip=3):
    keep = np.ones(len(y), bool)
    for _ in range(nclip):
        sw = np.sqrt(w[keep])
        p, *_ = np.linalg.lstsq(A[keep] * sw[:, None], y[keep] * sw, rcond=None)
        r = y - A @ p
        sd = np.sqrt(np.average(r[keep] ** 2, weights=w[keep]))
        keep = np.abs(r) < 4 * sd
    return p, keep, sd


def boot(A, y, w, pid, keep, rng, nboot=NBOOT):
    ups = np.unique(pid)
    P = []
    for _ in range(nboot):
        pick = rng.choice(ups, len(ups))
        idx = np.concatenate([np.where((pid == u) & keep)[0] for u in pick])
        sw = np.sqrt(w[idx])
        p, *_ = np.linalg.lstsq(A[idx] * sw[:, None], y[idx] * sw, rcond=None)
        P.append(p)
    return np.std(P, axis=0)


def report(label, names, p, e, sd, npairs, nrow):
    out = {'label': label, 'npairs': npairs, 'nrows': nrow, 'resid_rms_mas': round(float(sd), 2)}
    for n, v, ev in zip(names, p, e):
        if n[0] == 's':
            out[n] = (round(v, 1), round(ev, 1))                       # ppm (design carries 1e-6)
        elif n[0] == 'w':
            out[n] = (round(v * 0.206265, 2), round(ev * 0.206265, 2))  # urad -> arcsec
        else:
            out[n] = (round(v, 2), round(ev, 2))                       # mas
    print(json.dumps(out), flush=True)
    return out


def roman_anchored(t, roman_pertile):
    """Rows whose two views both have a Roman per-(tile, module) mean offset, with that
    offset applied, and the Roman per-(tile, module) centres."""
    import pandas as pd
    pt = pd.read_csv(roman_pertile).set_index('key')
    ok = np.array([f"o{r['a']}_{r['ma']}" in pt.index and f"o{r['b']}_{r['mb']}" in pt.index for r in t])
    tc = t[ok].copy()
    for r in tc:
        Ra, Rb = pt.loc[f"o{r['a']}_{r['ma']}"], pt.loc[f"o{r['b']}_{r['mb']}"]
        r['E'] += Rb['E_mas'] - Ra['E_mas']
        r['N'] += Rb['N_mas'] - Ra['N_mas']
    cen = {(k[1:4], k[5:]): (v['ra_c'], v['dec_c']) for k, v in pt.iterrows()}
    return tc, cen


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('outdir', nargs='?', default='out',
                    help='holds overlap_groups.ecsv + tile_geometry.json; fit_results.json is written here')
    ap.add_argument('--roman-pertile', default=ROMAN_PERTILE,
                    help="Roman 1054 v4 per-(tile, module) mean offsets CSV; '' skips the Roman-anchored fits")
    ap.add_argument('--nboot', type=int, default=NBOOT)
    ap.add_argument('--seed', type=int, default=SEED)
    args = ap.parse_args(argv)

    t, geo = load(args.outdir)
    t = t[t['da'] != 'ALL']
    rng = np.random.default_rng(args.seed)
    same = (t['ma'] == t['mb'])
    results = []
    for label, sel, dfix, dfree in (
            ('no detector correction, all pairs', np.ones(len(t), bool), None, False),
            ('self-cal D (full), all pairs', np.ones(len(t), bool), within_module(SELFCAL['full']), False),
            ('self-cal D (dva), all pairs', np.ones(len(t), bool), within_module(SELFCAL['dva']), False),
            ('self-cal D (full), same-module pairs only', same, within_module(SELFCAL['full']), False),
            ('self-cal D (full), cross-module pairs only', ~same, within_module(SELFCAL['full']), False),
            ('detector shifts free, all pairs', np.ones(len(t), bool), None, True)):
        tt = t[sel]
        A, y, pid, names, pairs = design(tt, geo, dfix=dfix, dfree=dfree)
        # Same-module pairs alone carry no B - A information: drop dV2, dV3.
        cols = [i for i, n in enumerate(names) if not (n.startswith('d') and not np.any(tt['ma'] != tt['mb']))]
        A, names = A[:, cols], [names[i] for i in cols]
        w = weights(tt, pid)
        p, keep, sd = fit(A, y, w, pid)
        e = boot(A, y, w, pid, keep, rng, args.nboot)
        res = report(label, names, p, e, sd, len(pairs), len(tt))
        res['cond'] = float(np.linalg.cond(A[keep] * np.sqrt(w[keep])[:, None]))
        results.append(res)
    if args.roman_pertile:
        tc, cen = roman_anchored(t, args.roman_pertile)
        for label, dfix in (('Roman-anchored tiles, self-cal D (full)', within_module(SELFCAL['full'])),
                            ('Roman-anchored tiles, no detector correction', None)):
            A, y, pid, names, pairs = design(tc, geo, dfix=dfix, centres=cen)
            w = weights(tc, pid)
            p, keep, sd = fit(A, y, w, pid)
            e = boot(A, y, w, pid, keep, rng, args.nboot)
            results.append(report(label, names, p, e, sd, len(pairs), len(tc)))
    # Fixed module scales from each reference; everything else free.
    A, y, pid, names, pairs = design(t, geo, dfix=within_module(SELFCAL['full']))
    w = weights(t, pid)
    for ref, (sa, sb) in FIXED_SCALES:
        if sa is None:
            p, keep, sd = fit(A, y, w, pid)
            r = y - A @ p
        else:
            yy = y - A[:, 0] * sa - A[:, 1] * sb
            p2, keep, sd = fit(A[:, 2:], yy, w, pid)
            r = y - (A[:, 2:] @ p2 + A[:, 0] * sa + A[:, 1] * sb)
        wr = np.sqrt(np.average(r[keep] ** 2, weights=w[keep]))
        print(json.dumps(dict(label=f'scale fixed: {ref}', resid_rms_mas=round(float(wr), 3),
                              nkeep=int(keep.sum()))), flush=True)
    with open(f'{args.outdir}/fit_results.json', 'w') as fh:
        json.dump(results, fh, indent=1)


if __name__ == '__main__':
    main()
