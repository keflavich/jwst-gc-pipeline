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
``jwst_gc_pipeline/reduction/data/detector_affine_corrections.ecsv``.  Only
the ROTATION part is stored: ``w = (m32 - m23) / 2`` per tile, averaged, as
``M = [[0, -w], [w, 0]]`` with no shift.  The shift and the symmetric part
(scale, shear) are F212N's error, not F480M's (Roman 1054, VIRAC2 and Gaia
agree; see ``detector_affine_correction.py``), so moving F480M by them would
copy F212N's error into F480M.  The F212N module shift is corrected on F212N
itself (``solve_f212n_module_translation_10678.py``); the full measured
affine is kept in the table notes.  The stored values are the CORRECTION to
add to F480M (F212N minus F480M).

The anchor is the CORRECTED F212N.  Its rows (``solve_f212n_module_translation_
10678.py``, read from ``--anchor-table``) move each of the four SW detectors of
a module on its own, and a pattern of detector shifts that turns about the
module centre rotates the anchor as F480M's same-star fit sees it.  So when the
F212N catalogs are uncorrected (no ``DAFFCORR``), that rotation is added to the
measured one: the antisymmetric part of the least-squares affine fitted to the
F212N rows' correction over a uniform grid of each detector's pixels (each row's
own shift and matrix about its own detector centre; :func:`anchor_rotation`,
detector geometry from one F212N ``_cal`` GWCS per detector).  For rows that are
one rigid similarity of the module this is exactly its rotation.  When the F212N
catalogs are all corrected it is already in the measurement and nothing is
added; a mix is refused.  The F212N scale and module translations are F212N's
own error and are not added.

The table must be solved on UNCORRECTED F480M.  Once tiles are regenerated
with the table applied, their catalogs and frames measure only the residual,
and averaging those with uncorrected tiles shrinks the table toward zero while
it still looks sane.  So a tile whose catalog or F480M frames carry
``DAFFCORR`` is refused, and ``aggregate`` refuses the whole set if any tile
was.  To re-solve after regeneration, reduce a scratch copy with
``DETECTOR_AFFINE_CORRECTION=0``.

Read-only unless ``--write PATH`` is given, which replaces this program's
F480M rows of that table and keeps every other row.  ``--from-jsonl`` skips
the measurement and aggregates a previous run's per-tile lines.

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
    anchor_daffcorr = bool(at.meta.get(MARKER))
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
                anchor_daffcorr=anchor_daffcorr,
                t=np.mean([p['t'] for p in per], 0).tolist(),
                M=np.mean([p['M'] for p in per], 0).tolist(),
                rms=per[0]['rms'], xc=per[0]['xc'], pivot=per[0]['pivot'])


def sw_detector_grids(root, rows, n=16):
    """``{detector: (v, p)}`` for the F212N rows ``rows``: ``v`` the V2V3 (arcsec) of an
    ``n`` x ``n`` grid over the full-frame pixels and ``p`` the V2V3 of the full-frame
    centre, through ``detector -> v2v3`` of one ``_cal`` frame with the row's
    distortion reference."""
    from astropy.io import fits
    from stdatamodels.jwst import datamodels
    from jwst_gc_pipeline.reduction.distortion_rotation_correction import (
        _pivot_pixel, _ref_basename)
    out = {}
    xx, yy = np.meshgrid(np.linspace(0, 2047, n), np.linspace(0, 2047, n))
    for r in rows:
        det = str(r['detector']).upper()
        want = _ref_basename(r['distortion_ref'])
        cal = next((c for c in sorted(glob.glob(
            f'{root}/{ANCHOR}/pipeline/jw{PROGRAM}*_{det.lower()}_cal.fits'))
            if _ref_basename(fits.getheader(c, 0).get('R_DISTOR')) == want), None)
        if cal is None:
            raise SystemExit(f'no {PROGRAM} {ANCHOR} {det} _cal frame with R_DISTOR {want} '
                             f'under {root}; needed for the anchor rows\' geometry')
        with datamodels.open(cal) as dm:
            t = dm.meta.wcs.get_transform('detector', 'v2v3')
            v2, v3 = t(xx.ravel(), yy.ravel())
            p = t(*_pivot_pixel(dm.meta.subarray.xstart, dm.meta.subarray.ystart))
        out[det] = (np.c_[v2, v3], np.asarray(p, float))
    return out


def anchor_rotation(table_path, mod, grids=None, root=FIELD_ROOT):
    """Rotation (urad) that this program's F212N rows on module ``mod`` give the module
    as a whole: the antisymmetric part of the least-squares affine fitted to their
    correction, each row's ``t`` and ``M`` about its own detector centre, over a
    uniform grid of every detector's pixels (``grids``, :func:`sw_detector_grids`).
    Returns ``(rotation, n_rows)``; ``(0, 0)`` if there are no rows."""
    from jwst_gc_pipeline.reduction.detector_affine_correction import load_affine_table
    t = load_affine_table(table_path)
    sel = [r for r in t if str(r['program']) == PROGRAM and r['filter'] == ANCHOR
           and str(r['detector']).upper().startswith(mod.upper())]
    if not sel:
        return 0.0, 0
    if grids is None:
        grids = sw_detector_grids(root, sel)
    vs, ds = [], []
    for r in sel:
        v, p = grids[str(r['detector']).upper()]
        M = 1e-6 * np.array([[r['m22_ppm'], r['m23_ppm']], [r['m32_ppm'], r['m33_ppm']]], float)
        vs.append(v)
        ds.append((v - p) @ M.T + 1e-3 * np.array([r['t_v2_mas'], r['t_v3_mas']], float))
    v, d = np.vstack(vs), np.vstack(ds)
    coef = np.linalg.lstsq(np.c_[np.ones(len(v)), v - v.mean(0)], d, rcond=None)[0]
    G = coef[1:].T                                  # rows (dV2, dV3), columns (V2, V3)
    return float(1e6 * (G[1, 0] - G[0, 1]) / 2), len(sel)


def aggregate(lines, anchor_table=None, grids=None, root=FIELD_ROOT):
    """One table row per LW detector from the per-tile lines.  ``anchor_table``: the
    table holding the F212N rows whose rotation is added (see the module notes);
    ``grids``/``root``: their detector geometry (:func:`anchor_rotation`)."""
    from astropy.table import Table
    from jwst_gc_pipeline.reduction.detector_affine_correction import (
        MARKER, TABLE, TABLE_COLUMNS)
    stale = [f"o{r['obs']} {r['mod']}" for r in lines if r.get('daffcorr')]
    if stale:
        raise SystemExit(f'{len(stale)} tile/module(s) measured inputs that already carry {MARKER} '
                         f'({", ".join(stale[:8])}); solve on uncorrected {BAND} '
                         f'(DETECTOR_AFFINE_CORRECTION=0 in a scratch reduction)')
    good = [r for r in lines if 'error' not in r]
    states = {bool(r.get('anchor_daffcorr')) for r in good}
    if len(states) > 1:
        raise SystemExit(f'{ANCHOR} anchor catalogs: some carry {MARKER} and some do not; '
                         f'solve against one state')
    anchor_corrected = states == {True}
    pre = f'[{PROGRAM} {BAND}]'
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
        # rotation only: the antisymmetric part of each tile's matrix
        w = (Mx[:, 1, 0] - Mx[:, 0, 1]) / 2
        w_meas, w_err = float(w.mean()), float(w.std(ddof=1) / np.sqrt(n))
        w_anchor, n_anchor = ((0.0, 0) if anchor_corrected
                              else anchor_rotation(anchor_table or TABLE, mod, grids=grids,
                                                   root=root))
        w_mean = w_meas + w_anchor
        t, m = T.mean(0), Mx.mean(0)
        rows.append((PROGRAM, f'{mod.upper()}LONG', BAND, 'CLEAR', refs.pop(), ANCHOR,
                     0.0, 0.0, 0.0, round(-w_mean, 2), round(w_mean, 2), 0.0,
                     0.0, round(w_err, 2), n))
        notes.append(f'{pre} {mod}: rotation {w_mean:+.2f} +- {w_err:.2f} urad applied = measured '
                     f'onto {"corrected" if anchor_corrected else "uncorrected"} {ANCHOR} '
                     f'{w_meas:+.2f} (tile scatter {w.std(ddof=1):.1f}) + {ANCHOR} module rotation of its rows '
                     f'{w_anchor:+.2f} ({n_anchor} rows); NOT applied (F212N\'s error): shift '
                     f'{t.round(2).tolist()} mas, full matrix {m.round(1).tolist()} ppm')
    tbl = Table(rows=rows, names=TABLE_COLUMNS)
    tbl.meta['comments'] = [
        f'{pre} module rotation of F480M onto the corrected F212N (m7 cross-filter gate); no '
        f'shift, no scale.',
        f'{pre} solved {datetime.date.today().isoformat()} by '
        f'scripts/analysis/solve_detector_affine_10678.py from the {STAGE} vetted catalogs; '
        f'same-star pairs after a verified swept tie.',
    ] + notes
    return tbl


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--root', default=FIELD_ROOT)
    p.add_argument('--jsonl', help='write per-tile lines here')
    p.add_argument('--from-jsonl', help='aggregate these per-tile lines instead of measuring')
    p.add_argument('--write', help="replace this program's F480M rows of this ECSV table")
    p.add_argument('--anchor-table', help='table holding the F212N rows whose rotation is added '
                                          '(default: --write if given, else the in-repo table)')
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
    tbl = aggregate(lines, a.anchor_table or a.write, root=a.root)
    print('\n'.join(tbl.meta['comments']))
    tbl.pprint(max_width=200)
    if a.write:
        from jwst_gc_pipeline.reduction.detector_affine_correction import merge_table_rows
        merge_table_rows(tbl, a.write)
        print('wrote', a.write)


if __name__ == '__main__':
    main()
