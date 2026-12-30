#!/usr/bin/env python
"""Build the JWST x Roman CMD/CCD explorer: 2' Galactic cells, three diagrams.

    python scripts/quicklook/build_cmd_ccd_explorer.py --out <dir>

Writes into ``--out``:

* ``cmd_ccd_explorer.html``: the page (``quicklook/cmdccdview.py``);
* ``cmd_ccd_explorer_data.json``: the grid, the cells, match provenance;
* ``cmd_ccd_explorer_<diagram>.json``: one hexmap per cell for that diagram,
  loaded by the page only when the diagram is chosen.

The three diagrams (``roman_jwst_cells.DIAGRAMS``):

1. F212N - F480M vs F480M (JWST jwst1pass only);
2. F184 - F212N vs F212N - F480M, after an S/N cut (``--max-err``);
3. F184 - F212N vs F212N.

F184 is Roman rst1pass (AB, converted to Vega with the CRDS offset), F212N and
F480M are JWST jwst1pass (Vega).  The match is mutual nearest neighbour gated
on F213 - F212N; see ``roman_jwst_cells`` for why.

Runs on a compute node: the jwst1pass joint catalog is 9 GB and is read once
into ``--cache`` (a few hundred MB of npz), as are the Roman tiles.  After
that a rebuild is about a minute.
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from jwst_gc_pipeline.quicklook import hexbin                     # noqa: E402
from jwst_gc_pipeline.quicklook import roman_jwst_cells as RJ      # noqa: E402
from jwst_gc_pipeline.quicklook import cmdccdview                  # noqa: E402

DEFAULT_CACHE = '/orange/adamginsburg/jwst/quicklook/cmd_ccd_cache'

#: Pinned plot limits (x0, x1, y0, y1), so successive builds draw the same box.
#: From the 0.2/99.8 percentiles of the first full build (2026-12-23,
#: jwst1pass v1 x rst1pass mosaic_v2), rounded out:
#:   cmd480 x -0.00..5.23, y 9.41..19.27;  ccd x -0.01..2.01, y -0.01..3.52;
#:   cmd212 x -0.06..2.03, y 10.21..19.88.
#: None = take the 0.2/99.8 percentiles of this build, rounded out.
DEFAULT_EXTENTS = {
    'cmd480': (0.0, 5.5, 9.5, 19.5),
    'ccd': (-0.5, 2.5, -0.5, 4.0),
    'cmd212': (-0.5, 2.5, 10.0, 20.0),
}
EXTENT_ROUND = 0.5


def rounded_extent(x, y, step=EXTENT_ROUND):
    """0.2/99.8 percentile limits, each moved outward to a multiple of ``step``."""
    x0, x1, y0, y1 = hexbin.percentile_extent(x, y)
    return (math.floor(x0 / step) * step, math.ceil(x1 / step) * step,
            math.floor(y0 / step) * step, math.ceil(y1 / step) * step)

#: Pivot wavelengths (um) for the reddening vector.
PIVOT_UM = {'F184': 1.84, 'F212N': 2.121, 'F480M': 4.817}


def reddening_per_mag():
    """``{diagram: [dx, dy]}`` for A(F212N) = 1 mag, CT06_MWGC (never Fritz)."""
    import astropy.units as u
    from dust_extinction.averages import CT06_MWGC
    ext = CT06_MWGC()
    a = {b: float(ext(w * u.um)) for b, w in PIVOT_UM.items()}
    r184, r480 = a['F184'] / a['F212N'], a['F480M'] / a['F212N']
    return {'cmd480': [1 - r480, r480],
            'ccd': [r184 - 1, 1 - r480],
            'cmd212': [r184 - 1, 1.0]}, {'A_F184/A_F212N': r184,
                                         'A_F480M/A_F212N': r480}


def pack(cells):
    """``[[q, r, n], ...]`` -> flat ``[q, r, n, q, r, n, ...]`` (smaller JSON)."""
    return [v for c in cells for v in c]


def build(args):
    t0 = time.time()
    size = args.cell_arcmin / 60.0
    jwst = RJ.load_jwst1pass(args.jwst1pass, args.cache)
    print(f'jwst1pass: {len(jwst["ra"]):,} primary rows ({time.time() - t0:.0f} s)')
    lmin, lmax = float(np.nanmin(jwst['l'])), float(np.nanmax(jwst['l']))
    bmin, bmax = float(np.nanmin(jwst['b'])), float(np.nanmax(jwst['b']))
    files = RJ.roman_tiles_in(args.roman, lmin - 0.01, lmax + 0.01,
                              bmin - 0.01, bmax + 0.01)
    roman = RJ.load_roman(args.roman, files, args.cache)
    print(f'rst1pass: {len(roman["ra"]):,} rows from {len(files)} tiles '
          f'({time.time() - t0:.0f} s)')
    # Roman covers far more sky than JWST; keep its rows in cells JWST
    # touches, dilated by one cell so no pair is lost across an edge.
    inside = RJ.in_cells(roman['l'], roman['b'],
                         RJ.occupied_cells(jwst['l'], jwst['b'], size, dilate=1), size)
    roman = {k: v[inside] for k, v in roman.items()}
    print(f'rst1pass: {len(roman["ra"]):,} rows in JWST-covered cells')

    ij, ir, match = RJ.gated_match(jwst, roman, args.match_mas, args.dmag_gate)
    chance = RJ.chance_rate(jwst, roman, args.match_mas, args.dmag_gate,
                            match['f213_minus_f212n_vega_median'])
    match['chance'] = chance
    print(f'match: {match["n_mutual"]:,} mutual within {args.match_mas:g} mas, '
          f'{match["n_kept"]:,} within {args.dmag_gate:g} mag of the median '
          f'F213-F212N = {match["f213_minus_f212n_vega_median"]:+.3f} (Vega); '
          f'shifted-list chance pairs {chance["n_gated"]:,} gated '
          f'({100 * chance["n_gated"] / max(match["n_kept"], 1):.2f}%)')

    samples, notes = RJ.diagram_samples(jwst, roman, ij, ir, args.max_err)
    vec, ratios = reddening_per_mag()

    # The cells: every cell holding at least --min-stars of diagram 1, the
    # JWST-only one, so the grid follows the JWST footprint.
    x, y, l, b = samples['cmd480']
    ci, cj = RJ.cell_index(l, b, size)
    keys, counts = np.unique(np.stack([ci, cj], 1), axis=0, return_counts=True)
    keep = counts >= args.min_stars
    cell_keys = [(int(i), int(j)) for (i, j) in keys[keep]]
    print(f'{len(cell_keys)} cells of {args.cell_arcmin:g}\' with >= '
          f'{args.min_stars} stars in {RJ.DIAGRAMS[0][0]} '
          f'({int((~keep).sum())} edge cells below that left out)')
    cell_set = set(cell_keys)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    diagrams = []
    per_cell_n = {k: {} for k in cell_keys}
    for did, label, xlabel, ylabel, invert in RJ.DIAGRAMS:
        x, y, l, b = samples[did]
        if len(x) < 2:
            raise SystemExit(f'{did}: {len(x)} stars pass the selection; nothing to plot')
        derived = hexbin.percentile_extent(x, y)
        pinned = args.extent.get(did) or DEFAULT_EXTENTS[did]
        ext = tuple(pinned) if pinned else rounded_extent(x, y)
        print(f'  {did}: {len(x):,} stars; extent {ext} '
              f'({"pinned" if pinned else "from this build"}); 0.2-99.8% '
              f'({derived[0]:.2f}, {derived[1]:.2f}, {derived[2]:.2f}, {derived[3]:.2f})')
        grid = hexbin.Grid(*ext, nx=args.nx)
        all_cells, all_max, all_n = grid.bin(x, y)
        ci, cj = RJ.cell_index(l, b, size)
        order = np.lexsort((cj, ci))
        ci, cj, xs, ys = ci[order], cj[order], np.asarray(x)[order], np.asarray(y)[order]
        bounds = np.flatnonzero(np.diff(ci) | np.diff(cj)) + 1
        starts = np.concatenate([[0], bounds])
        ends = np.concatenate([bounds, [len(ci)]])
        cells_out = {}
        for s, e in zip(starts, ends):
            if s == e:
                continue
            key = (int(ci[s]), int(cj[s]))
            if key not in cell_set:
                continue
            hexes, peak, n_in = grid.bin(xs[s:e], ys[s:e])
            if n_in:
                cells_out[f'{key[0]},{key[1]}'] = {'m': int(peak), 'h': pack(hexes)}
                per_cell_n[key][did] = int(n_in)
        payload = {'id': did, 'grid': grid.to_json(),
                   'all': {'m': int(all_max), 'n': int(all_n), 'h': pack(all_cells)},
                   'cells': cells_out}
        fname = f'cmd_ccd_explorer_{did}.json'
        (out_dir / fname).write_text(json.dumps(payload, separators=(',', ':')))
        size_kb = (out_dir / fname).stat().st_size / 1024
        print(f'  wrote {fname}: {len(cells_out)} cells, {size_kb:.0f} kB')
        diagrams.append({'id': did, 'label': label, 'x': xlabel, 'y': ylabel,
                         'invert_y': bool(invert), 'file': fname,
                         'n': int(all_n), 'extent': list(ext), 'note': notes[did],
                         'redvec': vec[did]})

    cells = []
    for (i, j) in cell_keys:
        cells.append({'k': f'{i},{j}', 'i': i, 'j': j,
                      'l': round((i + 0.5) * size, 5), 'b': round((j + 0.5) * size, 5),
                      'n': per_cell_n[(i, j)],
                      'poly': RJ.cell_polygon_icrs(i, j, size)})
    centre = None
    if cells:
        lc = 0.5 * (min(c['l'] for c in cells) + max(c['l'] for c in cells))
        bc = 0.5 * (min(c['b'] for c in cells) + max(c['b'] for c in cells))
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        ic = SkyCoord(l=lc * u.deg, b=bc * u.deg, frame='galactic').icrs
        centre = [round(float(ic.ra.deg), 5), round(float(ic.dec.deg), 5)]
    data = {
        'built': time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime()),
        'cell_deg': size, 'cell_arcmin': args.cell_arcmin,
        'centre': centre,
        'fov': args.fov,
        'diagrams': diagrams,
        'cells': cells,
        'match': match,
        'reddening': {'law': 'CT06_MWGC (dust_extinction)', 'pivot_um': PIVOT_UM,
                      **ratios},
        'inputs': {'jwst1pass': str(args.jwst1pass), 'roman': str(args.roman),
                   'roman_tiles': len(files),
                   'roman_ab_minus_vega': RJ.ROMAN_AB_MINUS_VEGA},
        'max_err': args.max_err, 'min_stars': args.min_stars,
    }
    data_path = out_dir / cmdccdview.DATA_FILE
    data_path.write_text(json.dumps(data, separators=(',', ':')))
    html_path = out_dir / cmdccdview.PAGE_FILE
    html_path.write_text(cmdccdview.render(data, data_path.name))
    print(f'wrote {html_path} and {data_path.name} '
          f'({data_path.stat().st_size / 1024:.0f} kB) in {time.time() - t0:.0f} s')
    return 0


def _extent_arg(text):
    did, _, vals = text.partition('=')
    nums = [float(v) for v in vals.split(',')]
    if did not in {d[0] for d in RJ.DIAGRAMS} or len(nums) != 4:
        raise argparse.ArgumentTypeError(
            f'--extent takes ID=x0,x1,y0,y1 with ID one of '
            f'{", ".join(d[0] for d in RJ.DIAGRAMS)}: got {text!r}')
    return did, tuple(nums)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--jwst1pass', default=RJ.DEFAULT_JWST1PASS)
    ap.add_argument('--roman', default=RJ.DEFAULT_ROMAN,
                    help='rst1pass band-merged catalog directory (tiles.csv, tiles/)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--cache', default=DEFAULT_CACHE)
    ap.add_argument('--cell-arcmin', type=float, default=RJ.CELL_ARCMIN)
    # 2026-12-23 sweep (mutual pairs gated at 0.5 mag; shifted-list chance):
    #   40 mas 1.786M (0.4%), 60 mas 1.855M (0.8%), 80 mas 1.872M (1.4%),
    #   150 mas 1.876M (4.1%); pair separation p50 7.7, p90 30 mas.
    ap.add_argument('--match-mas', type=float, default=60.0,
                    help='mutual-nearest-neighbour radius, JWST F212N to Roman F213')
    ap.add_argument('--dmag-gate', type=float, default=0.5,
                    help='keep pairs with |F213 - F212N - median| below this (mag)')
    ap.add_argument('--max-err', type=float, default=0.05,
                    help='S/N cut for the color-color diagram: largest magnitude '
                         'error allowed in each of F184, F212N and F480M')
    ap.add_argument('--min-stars', type=int, default=50,
                    help='a cell is drawn if it holds this many diagram-1 stars')
    ap.add_argument('--nx', type=int, default=hexbin.DEFAULT_NX)
    ap.add_argument('--extent', type=_extent_arg, action='append', default=[],
                    metavar='ID=x0,x1,y0,y1', help='override a pinned plot extent')
    ap.add_argument('--fov', type=float, default=1.2)
    args = ap.parse_args(argv)
    args.extent = dict(args.extent)
    if not math.isfinite(args.max_err) or args.max_err <= 0:
        ap.error('--max-err must be a positive number of magnitudes')
    return build(args)


if __name__ == '__main__':
    sys.exit(main())
