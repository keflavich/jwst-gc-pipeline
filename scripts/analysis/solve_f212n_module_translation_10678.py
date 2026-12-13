#!/usr/bin/env python
"""Solve the gc-treasury (10678) F212N per-module translation against Roman.

In 10678 the two NIRCam short-wave modules sit ~5 mas too far apart along the
module axis (V2), relative to the long-wave F480M modules of the same
exposures and relative to the sky.  The same F212N+F480M pair in program 9257
(2025-09) and NIRCam data of 2022-09..2026-04 do not show it, the stock
``_cal`` frames carry it, and it is constant across the 2026-09 campaign
within the tile-to-tile scatter (see ``detector_affine_correction.py``).

For every tile and module that has an m7 vetted F212N catalog:

1. tie F212N to the Roman 1054 v4 astrometric reference subset (F213 positions,
   ``~confused & pos_from_astro_bands & n_astro >= 3 & f213_n >= 1 &
   f213_mag >= 15``) with the swept offset histogram (``measure_offset``,
   ``confirm_windows=True``) and require a verified, unswept tie under 45 mas;
2. take same-star pairs from a one-cell ``local_residual_map`` (0.15" match
   radius), which pairs the RIGHT star only because step 1 verified the tie;
3. push both positions of each pair through the GWCS ``world -> v2v3`` of the
   tile's first F212N exposure of that module;
4. take the 3-sigma-clipped mean of Roman minus JWST in V2/V3: the module's
   translation for that tile.

The aggregate keeps tiles with both modules and averages ``d = t_A - t_B``.
The common part ``(t_A + t_B) / 2`` is the field tie (the offsets table owns
it) and is NOT corrected.  The correction is the projection of ``d`` on the
module axis ``u`` (unit vector from the mean NRCB detector centre to the mean
NRCA one, ~V2), split antisymmetrically: ``+(d.u)/2 u`` on every NRCA
detector and ``-(d.u)/2 u`` on every NRCB detector.  The orthogonal component
is reported, not applied: Roman measures a similar one for F480M, so it is not
the F212N term.

The stored values are the CORRECTION (Roman minus F212N), added to F212N.

The term must be solved on UNCORRECTED F212N: a tile whose catalog or F212N
frames carry ``DAFFCORR`` is refused, and ``aggregate`` refuses the whole set
if any tile was.  To re-solve after regeneration, reduce a scratch copy with
``DETECTOR_AFFINE_CORRECTION=0``.

Read-only unless ``--write PATH`` is given, which replaces this program's
F212N rows of that table and keeps every other row.  ``--from-jsonl`` skips the
measurement and aggregates a previous run's per-tile lines.

Usage:
    python scripts/analysis/solve_f212n_module_translation_10678.py --jsonl out.jsonl -j 12
    python scripts/analysis/solve_f212n_module_translation_10678.py --from-jsonl out.jsonl \\
        --write jwst_gc_pipeline/reduction/data/detector_affine_corrections.ecsv
"""
import argparse
import datetime
import glob
import json
import multiprocessing
import os
import re
import warnings

import numpy as np

FIELD_ROOT = '/orange/adamginsburg/jwst/gc-treasury'
ROMAN = '/orange/adamginsburg/roman/gc_astrometry/v4/roman1054_gc_jwstgc_bandmerged_v4.parquet'
PROGRAM = '10678'
BAND = 'F212N'
ANCHOR = 'ROMAN_F213'
STAGE = 'resbgsub_m7'
F213_MIN = 15.0

_ROMAN = None


def _catalog(root, mod, obs):
    return (f'{root}/catalogs/{BAND.lower()}_{mod}_o{obs}_indivexp_merged_{STAGE}'
            f'_dao_basic_vetted.fits')


def _frames(root, mod, obs):
    return sorted(glob.glob(f'{root}/{BAND}/pipeline/jw{PROGRAM}{obs}*_{mod}[1-4]_destreak_o{obs}_crf.fits'))


def load_roman(path=ROMAN):
    """(ra, dec) in deg of the Roman astrometric reference subset, F213 positions."""
    import pandas as pd
    cols = ['ra', 'dec', 'confused', 'n_astro', 'pos_from_astro_bands', 'f213_n', 'f213_mag',
            'f213_dra_mas', 'f213_ddec_mas']
    R = pd.read_parquet(path, columns=cols)
    ok = (~R.confused.astype(bool)) & R.pos_from_astro_bands.astype(bool) & (R.n_astro >= 3)
    ok &= (R.f213_n.fillna(0) >= 1) & (R.f213_mag >= F213_MIN)
    ok &= np.isfinite(R.f213_dra_mas) & np.isfinite(R.f213_ddec_mas)
    R = R[ok]
    dec = R.dec.values + R.f213_ddec_mas.values / 3.6e6
    ra = R.ra.values + R.f213_dra_mas.values / 3.6e6 / np.cos(np.radians(R.dec.values))
    return ra, dec


def _init(roman):
    global _ROMAN
    _ROMAN = roman


def measure(args):
    """Per-(tile, module) Roman minus F212N translation in V2/V3; a JSON-able dict."""
    root, obs, mod = args
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy.table import Table
    from jwst_gc_pipeline.frame_wcs import frame_wcs
    from jwst_gc_pipeline.photometry.astrometry_offsets import local_residual_map, measure_offset
    from jwst_gc_pipeline.photometry.visit_consensus import catalog_coords, select_reliable_stars
    from jwst_gc_pipeline.reduction.detector_affine_correction import MARKER
    warnings.simplefilter('ignore')
    cat = _catalog(root, mod, obs)
    frames = _frames(root, mod, obs)
    jt = Table.read(cat)
    corrected = [f'catalog {os.path.basename(cat)}'] if jt.meta.get(MARKER) else []
    corrected += [os.path.basename(f) for f in frames if fits.getheader(f, 'SCI').get(MARKER)]
    if corrected:
        return dict(obs=obs, mod=mod, daffcorr=corrected,
                    error=f'{len(corrected)} input(s) already carry {MARKER} (would measure the '
                          f'residual, not the term): {corrected[:3]}')
    if not frames:
        return dict(obs=obs, mod=mod, error=f'no {BAND} {mod} frames')
    a = catalog_coords(jt)[select_reliable_stars(jt)]
    rra, rdec = _ROMAN
    s = ((rra > a.ra.deg.min() - 0.01) & (rra < a.ra.deg.max() + 0.01)
         & (rdec > a.dec.deg.min() - 0.01) & (rdec < a.dec.deg.max() + 0.01))
    b = SkyCoord(rra[s] * u.deg, rdec[s] * u.deg)
    if len(a) < 150 or len(b) < 150:
        return dict(obs=obs, mod=mod, error=f'too few stars (JWST {len(a)}, Roman {len(b)})')
    g = measure_offset(a, b, maxsep=3.0 * u.arcsec, confirm_windows=True,
                       context=f'o{obs} {mod} F212N vs Roman')
    if g is None or not g['ok'] or g['swept'] or g['off'] >= 45:
        return dict(obs=obs, mod=mod, error='tie not verified' if g is None else
                    f"tie not verified ({g['dra']:+.1f}, {g['ddec']:+.1f}) ok={g['ok']} "
                    f"swept={g['swept']}")
    m = local_residual_map(a, b, g, cell_arcsec=3600.0, match_radius=0.15 * u.arcsec,
                           min_stars=10, return_pairs=True)
    pa, pb = a[m['pairs']['ia']], b[m['pairs']['ib']]

    first = sorted(f for f in frames if re.search(r'_00001_', f)) or frames
    expkey = re.search(r'(jw\d+_\d+_\d+)_', os.path.basename(first[0])).group(1)
    refs, pivots = {}, {}
    for f in frames:
        det = str(fits.getheader(f, 0)['DETECTOR']).upper()
        refs.setdefault(det, set()).add(os.path.basename(
            str(fits.getheader(f, 0).get('R_DISTOR', '')).replace('crds://', '')))
        if os.path.basename(f).startswith(expkey) and det not in pivots:
            gw = frame_wcs(f).gwcs
            pivots[det] = [float(v) for v in gw.get_transform('detector', 'v2v3')(1023.5, 1023.5)]
    gw = frame_wcs(first[0]).gwcs
    w2v = gw.get_transform('world', 'v2v3')
    a2, a3 = (np.asarray(v, float) for v in w2v(pa.ra.deg, pa.dec.deg))
    b2, b3 = (np.asarray(v, float) for v in w2v(pb.ra.deg, pb.dec.deg))
    d2, d3 = (b2 - a2) * 1e3, (b3 - a3) * 1e3
    ok = np.isfinite(d2) & np.isfinite(d3) & (np.hypot(d2, d3) < 80.0)
    d2, d3 = d2[ok], d3[ok]
    keep = np.ones(len(d2), bool)
    for _ in range(6):
        m2, m3 = d2[keep].mean(), d3[keep].mean()
        s2, s3 = d2[keep].std(), d3[keep].std()
        keep = (np.abs(d2 - m2) < 3 * s2) & (np.abs(d3 - m3) < 3 * s3)
    n = int(keep.sum())
    if n < 30:
        return dict(obs=obs, mod=mod, error=f'only {n} same-star pairs')
    return dict(obs=obs, mod=mod, n=n, t=[float(d2[keep].mean()), float(d3[keep].mean())],
                sem=[float(d2[keep].std() / np.sqrt(n)), float(d3[keep].std() / np.sqrt(n))],
                tie=[float(g['dra']), float(g['ddec'])],
                refs={k: sorted(v) for k, v in refs.items()}, pivots=pivots,
                frame=os.path.basename(first[0]))


def aggregate(lines):
    """Eight table rows (one per SW detector) from the per-tile lines."""
    from astropy.table import Table
    from jwst_gc_pipeline.reduction.detector_affine_correction import MARKER, TABLE_COLUMNS
    stale = [f"o{r['obs']} {r['mod']}" for r in lines if r.get('daffcorr')]
    if stale:
        raise SystemExit(f'{len(stale)} tile/module(s) measured inputs that already carry {MARKER} '
                         f'({", ".join(stale[:8])}); solve on uncorrected {BAND} '
                         f'(DETECTOR_AFFINE_CORRECTION=0 in a scratch reduction)')
    good = {(r['obs'], r['mod']): r for r in lines if 'error' not in r}
    tiles = sorted({o for o, _ in good if (o, 'nrca') in good and (o, 'nrcb') in good})
    if len(tiles) < 10:
        raise SystemExit(f'only {len(tiles)} tiles with a verified tie in both modules')
    refs = {}
    for r in good.values():
        for det, rr in r['refs'].items():
            refs.setdefault(det, set()).update(rr)
    many = {d: sorted(v) for d, v in refs.items() if len(v) != 1}
    if many:
        raise SystemExit(f'detectors with several distortion references {many}; solve each separately')
    want = [f'NRC{m}{i}' for m in 'AB' for i in range(1, 5)]
    if sorted(refs) != want:
        raise SystemExit(f'expected detectors {want}, found {sorted(refs)}')

    def centre(mod):
        p = [v for o in tiles for det, v in good[(o, mod)]['pivots'].items()]
        return np.mean(p, 0)

    axis = centre('nrca') - centre('nrcb')
    u = axis / np.hypot(*axis)
    perp = np.array([-u[1], u[0]])
    D = np.array([np.subtract(good[(o, 'nrca')]['t'], good[(o, 'nrcb')]['t']) for o in tiles])
    n = len(tiles)
    along, across = D @ u, D @ perp
    a_mean, a_err = float(along.mean()), float(along.std(ddof=1) / np.sqrt(n))
    x_mean, x_err = float(across.mean()), float(across.std(ddof=1) / np.sqrt(n))
    c = 0.5 * a_mean * u
    rows = []
    for det in want:
        sign = 1.0 if det[3] == 'A' else -1.0
        rows.append((PROGRAM, det, BAND, 'CLEAR', next(iter(refs[det])), ANCHOR,
                     round(float(sign * c[0]), 3), round(float(sign * c[1]), 3),
                     0.0, 0.0, 0.0, 0.0, round(0.5 * a_err, 3), 0.0, n))
    common = np.array([0.5 * np.add(good[(o, 'nrca')]['t'], good[(o, 'nrcb')]['t']) for o in tiles])
    tbl = Table(rows=rows, names=TABLE_COLUMNS)
    pre = f'[{PROGRAM} {BAND}]'
    tbl.meta['comments'] = [
        f'{pre} per-module translation onto Roman 1054 v4 (F213 positions, F213 >= {F213_MIN:g}); '
        f'CORRECTION = Roman minus F212N, +/- along the module axis, no matrix.',
        f'{pre} module axis u (NRCB -> NRCA detector-centre mean, V2V3) = '
        f'({u[0]:+.4f}, {u[1]:+.4f}); A-B (Roman - JWST) along u {a_mean:+.2f} +- {a_err:.2f} mas, '
        f'across u {x_mean:+.2f} +- {x_err:.2f} mas (NOT applied; F480M shows a similar one).',
        f'{pre} tile scatter of A-B along u {along.std(ddof=1):.2f} mas over {n} tiles; '
        f'common (A+B)/2 = ({common[:, 0].mean():+.2f}, {common[:, 1].mean():+.2f}) mas is the '
        f'field tie, left to the offsets table.',
        f'{pre} solved {datetime.date.today().isoformat()} by '
        f'scripts/analysis/solve_f212n_module_translation_10678.py from the {STAGE} vetted '
        f'catalogs; same-star pairs after a verified swept tie.',
    ]
    return tbl


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--root', default=FIELD_ROOT)
    p.add_argument('--roman', default=ROMAN)
    p.add_argument('--jsonl', help='write per-tile lines here')
    p.add_argument('--from-jsonl', help='aggregate these per-tile lines instead of measuring')
    p.add_argument('--write', help="replace this program's F212N rows of this ECSV table")
    p.add_argument('-j', '--jobs', type=int, default=8)
    a = p.parse_args(argv)
    if a.from_jsonl:
        with open(a.from_jsonl) as fh:
            lines = [json.loads(l) for l in fh if l.strip()]
    else:
        obs = sorted({re.search(r'_o(\d{3})_', f).group(1)
                      for f in glob.glob(_catalog(a.root, 'nrca', '*'))})
        jobs = [(a.root, o, m) for o in obs for m in ('nrca', 'nrcb')]
        roman = load_roman(a.roman)
        print(f'Roman reference stars: {len(roman[0])}', flush=True)
        lines = []
        out = open(a.jsonl, 'w') if a.jsonl else None
        ctx = multiprocessing.get_context('fork')
        with ctx.Pool(a.jobs, initializer=_init, initargs=(roman,)) as pool:
            for r in pool.imap(measure, jobs):
                lines.append(r)
                print(json.dumps({k: v for k, v in r.items() if k not in ('refs', 'pivots')}),
                      flush=True)
                if out:
                    out.write(json.dumps(r) + '\n')
                    out.flush()
        if out:
            out.close()
    for r in lines:
        if 'error' in r:
            print(f"o{r['obs']} {r['mod']}: {r['error']}")
    tbl = aggregate(lines)
    print('\n'.join(tbl.meta['comments']))
    tbl.pprint(max_width=200)
    if a.write:
        from jwst_gc_pipeline.reduction.detector_affine_correction import merge_table_rows
        merge_table_rows(tbl, a.write)
        print('wrote', a.write)


if __name__ == '__main__':
    main()
