#!/usr/bin/env python
"""Solve the gc-treasury (10678) F480M -> F212N detector-affine correction.

For every tile and NIRCam module that has m7 vetted catalogs of both bands:

1. tie F480M to F212N with the swept offset histogram (``measure_offset``) and
   require a verified, unswept tie under 33 mas;
2. take same-star pairs from a one-cell ``local_residual_map`` (0.1" match
   radius), which pairs the RIGHT star only because step 1 verified the tie;
3. push both positions of each pair through the GWCS ``world -> v2v3`` of every
   F480M exposure of that tile and module, and fit
   ``v(F212N) - v(F480M) = t + M (v(F480M) - p)`` by 3-sigma-clipped least
   squares, ``p`` the V2/V3 of the full-frame detector centre;
4. average ``t`` and ``M`` over the exposures (their shifts differ only by
   ``M`` times the dither; the mean is the shift at the mean pointing).

The per-tile results are averaged over tiles into one row per LW detector of
``jwst_gc_pipeline/reduction/data/detector_affine_corrections.ecsv``.  The
stored values are the CORRECTION to add to F480M (F212N minus F480M).

The table must be solved on UNCORRECTED F480M.  Once tiles are regenerated
with the table applied, their catalogs and frames measure only the residual,
and averaging those with uncorrected tiles shrinks the table toward zero while
it still looks sane.  So a tile whose catalog or F480M frames carry
``DAFFCORR`` is refused, and ``aggregate`` refuses the whole set if any tile
was.  To re-solve after regeneration, reduce a scratch copy with
``DETECTOR_AFFINE_CORRECTION=0``.

Read-only unless ``--write PATH`` is given.  ``--from-jsonl`` skips the
measurement and aggregates a previous run's per-tile lines.

Usage:
    python scripts/analysis/solve_detector_affine_10678.py --jsonl out.jsonl -j 12
    python scripts/analysis/solve_detector_affine_10678.py --from-jsonl out.jsonl --write table.ecsv
"""
import argparse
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
BAND, ANCHOR = 'F480M', 'F212N'
STAGE = 'resbgsub_m7'


def _catalog(root, band, mod, obs):
    return (f'{root}/catalogs/{band.lower()}_{mod}_o{obs}_indivexp_merged_{STAGE}'
            f'_dao_basic_vetted.fits')


def measure(args):
    """Per-(tile, module) fit; returns a JSON-able dict."""
    root, obs, mod = args
    import astropy.units as u
    from astropy.io import fits
    from astropy.table import Table
    from jwst_gc_pipeline.frame_wcs import frame_wcs
    from jwst_gc_pipeline.photometry.astrometry_offsets import local_residual_map, measure_offset
    from jwst_gc_pipeline.photometry.visit_consensus import catalog_coords, select_reliable_stars
    from jwst_gc_pipeline.reduction.detector_affine_correction import MARKER
    warnings.simplefilter('ignore')
    at = Table.read(_catalog(root, ANCHOR, mod, obs))
    bt = Table.read(_catalog(root, BAND, mod, obs))
    det = f'{mod}long'
    frames = sorted(glob.glob(f'{root}/{BAND}/pipeline/jw{PROGRAM}{obs}*_{det}_destreak_o{obs}_crf.fits'))
    corrected = ([f'catalog {os.path.basename(_catalog(root, BAND, mod, obs))}']
                 if bt.meta.get(MARKER) else [])
    corrected += [os.path.basename(f) for f in frames if fits.getheader(f, 'SCI').get(MARKER)]
    if corrected:
        return dict(obs=obs, mod=mod, daffcorr=corrected,
                    error=f'{len(corrected)} input(s) already carry {MARKER} (would measure the '
                          f'residual, not the term): {corrected[:3]}')
    anc = catalog_coords(at)[select_reliable_stars(at)]
    co = catalog_coords(bt)[select_reliable_stars(bt)]
    g = measure_offset(co, anc, sweep=True)
    if not g['ok'] or g['swept'] or g['off'] > 33:
        return dict(obs=obs, mod=mod, error=f"tie not verified ({g['dra']:+.1f}, {g['ddec']:+.1f}) "
                                            f"ok={g['ok']} swept={g['swept']}")
    m = local_residual_map(co, anc, g, cell_arcsec=3600.0, match_radius=0.1 * u.arcsec,
                           min_stars=10, return_pairs=True)
    a, b = co[m['pairs']['ia']], anc[m['pairs']['ib']]
    per, refs = [], set()
    for f in frames:
        refs.add(os.path.basename(str(fits.getheader(f, 0).get('R_DISTOR', ''))
                                  .replace('crds://', '')))
        gw = frame_wcs(f).gwcs
        w2v = gw.get_transform('world', 'v2v3')
        pv2, pv3 = (float(v) for v in gw.get_transform('detector', 'v2v3')(1023.5, 1023.5))
        a2, a3 = (np.asarray(v, float) for v in w2v(a.ra.deg, a.dec.deg))
        b2, b3 = (np.asarray(v, float) for v in w2v(b.ra.deg, b.dec.deg))
        x, y = a2 - pv2, a3 - pv3
        d2, d3 = (b2 - a2) * 1e3, (b3 - a3) * 1e3
        ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(d2) & np.isfinite(d3)
        x, y, d2, d3 = x[ok], y[ok], d2[ok], d3[ok]
        A = np.column_stack([np.ones_like(x), x, y])
        keep = np.ones(len(x), bool)
        for _ in range(3):
            c2, *_ = np.linalg.lstsq(A[keep], d2[keep], rcond=None)
            c3, *_ = np.linalg.lstsq(A[keep], d3[keep], rcond=None)
            res = np.hypot(d2 - A @ c2, d3 - A @ c3)
            sig = np.sqrt(np.mean(res[keep] ** 2))
            keep = res < 3 * sig
        per.append(dict(n=int(keep.sum()), pivot=[pv2, pv3], t=[float(c2[0]), float(c3[0])],
                        M=[[float(c2[1] * 1e3), float(c2[2] * 1e3)],
                           [float(c3[1] * 1e3), float(c3[2] * 1e3)]],
                        rms=float(sig), xc=[float(x[keep].mean()), float(y[keep].mean())]))
    if not per:
        return dict(obs=obs, mod=mod, error=f'no {BAND} {det} frames')
    return dict(obs=obs, mod=mod, nexp=len(per), n=per[0]['n'], refs=sorted(refs),
                t=np.mean([p['t'] for p in per], 0).tolist(),
                M=np.mean([p['M'] for p in per], 0).tolist(),
                rms=per[0]['rms'], xc=per[0]['xc'], pivot=per[0]['pivot'])


def aggregate(lines):
    """One table row per LW detector from the per-tile lines."""
    from astropy.table import Table
    from jwst_gc_pipeline.reduction.detector_affine_correction import MARKER, TABLE_COLUMNS
    stale = [f"o{r['obs']} {r['mod']}" for r in lines if r.get('daffcorr')]
    if stale:
        raise SystemExit(f'{len(stale)} tile/module(s) measured inputs that already carry {MARKER} '
                         f'({", ".join(stale[:8])}); solve on uncorrected {BAND} '
                         f'(DETECTOR_AFFINE_CORRECTION=0 in a scratch reduction)')
    good = [r for r in lines if 'error' not in r]
    rows, notes = [], []
    for mod in ('nrca', 'nrcb'):
        r = [x for x in good if x['mod'] == mod]
        if len(r) < 10:
            raise SystemExit(f'{mod}: only {len(r)} tiles with a verified tie')
        refs = {ref for x in r for ref in x['refs']}
        if len(refs) != 1:
            raise SystemExit(f'{mod}: tiles use several distortion references {sorted(refs)}; '
                             f'solve each separately')
        T = np.array([x['t'] for x in r])
        Mx = np.array([x['M'] for x in r])
        n = len(r)
        t_err = T.std(0, ddof=1) / np.sqrt(n)
        m_err = Mx.std(0, ddof=1) / np.sqrt(n)
        t, m = T.mean(0), Mx.mean(0)
        rows.append((PROGRAM, f'{mod.upper()}LONG', BAND, 'CLEAR', refs.pop(), ANCHOR,
                     round(float(t[0]), 3), round(float(t[1]), 3),
                     round(float(m[0, 0]), 2), round(float(m[0, 1]), 2),
                     round(float(m[1, 0]), 2), round(float(m[1, 1]), 2),
                     round(float(t_err.max()), 3), round(float(m_err.max()), 2), n))
        notes.append(f'{mod}: tile scatter t {T.std(0).round(2).tolist()} mas, '
                     f'M {Mx.std(0).round(1).tolist()} ppm')
    tbl = Table(rows=rows, names=TABLE_COLUMNS)
    tbl.meta['comments'] = [
        'Static detector->v2v3 affine for gc-treasury (10678) F480M onto F212N (m7 cross-filter gate).',
        'v_corr = p + (I + M*1e-6)(v - p) + t*1e-3 arcsec, p = V2V3 of the full-frame detector centre.',
        't_v2/t_v3 [mas], m22..m33 [ppm, rows V2, V3]: CORRECTION = F212N minus F480M, added to F480M.',
        't_err/m_err: largest standard error of the tile mean.  n_tiles: tiles averaged.',
        f'Solved {datetime.date.today().isoformat()} by scripts/analysis/solve_detector_affine_10678.py '
        f'from the {STAGE} vetted catalogs; same-star pairs after a verified swept tie.',
    ] + notes
    return tbl


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--root', default=FIELD_ROOT)
    p.add_argument('--jsonl', help='write per-tile lines here')
    p.add_argument('--from-jsonl', help='aggregate these per-tile lines instead of measuring')
    p.add_argument('--write', help='write the aggregated ECSV table here')
    p.add_argument('-j', '--jobs', type=int, default=8)
    a = p.parse_args(argv)
    if a.from_jsonl:
        with open(a.from_jsonl) as fh:
            lines = [json.loads(l) for l in fh if l.strip()]
    else:
        obs = sorted({re.search(r'_o(\d{3})_', f).group(1)
                      for f in glob.glob(_catalog(a.root, BAND, 'nrca', '*'))})
        jobs = [(a.root, o, m) for o in obs for m in ('nrca', 'nrcb')]
        lines = []
        out = open(a.jsonl, 'w') if a.jsonl else None
        with Pool(a.jobs) as pool:
            for r in pool.imap(measure, jobs):
                lines.append(r)
                if out:
                    out.write(json.dumps(r) + '\n')
                    out.flush()
        if out:
            out.close()
    for r in lines:
        if 'error' in r:
            print(f"o{r['obs']} {r['mod']}: {r['error']}")
    tbl = aggregate(lines)
    tbl.pprint(max_width=200)
    if a.write:
        tbl.write(a.write, format='ascii.ecsv', overwrite=True)
        print('wrote', a.write)


if __name__ == '__main__':
    main()
