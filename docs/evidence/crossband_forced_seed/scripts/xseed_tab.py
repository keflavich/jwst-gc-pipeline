"""Tabulate xseed_cands_<tile>_<src>.fits (xseed_offline.py): per source catalog, threshold and seed-time gate, the candidates kept,
how many of them the e9 masked render blanks (leak), how many unmasked candidates the gate drops (lost), the diag100 sites hit by
class and the whole-star share of the unmasked kept rows.
usage: python -I xseed_tab.py   (stdout + xseed_tab.json)"""
import json
import numpy as np
from astropy.table import Table, vstack

D = '/blue/adamginsburg/adamginsburg/tmp/claude-3663/-blue-adamginsburg-adamginsburg-jwst-brick-astrometry-paper/5803da77-292b-4dee-b758-444f6db8990e/scratchpad/diag100'
OUT = {}
for src in ('m6', 'm7'):
    T = vstack([Table.read(f'{D}/xseed_cands_{t}_{src}.fits') for t in ('o045', 'o105', 'o118', 'o130', 'o138')])
    frac = np.nan_to_num(np.asarray(T['frac'], float), nan=-1)
    for thr in (50, 100):
        base = np.asarray(T['det3']) >= thr
        gates = {
            'none': np.ones(len(T), bool),
            'hole': ~np.asarray(T['hole']),
            'fp': ~np.asarray(T['fp']),
            'sat3': ~np.asarray(T['sat3']),
            'hole+fp': ~np.asarray(T['hole']) & ~np.asarray(T['fp']),
            'hole+fp+frac0.5': ~np.asarray(T['hole']) & ~np.asarray(T['fp']) & (frac >= 0.5),
            'hole+fp+frac0.7': ~np.asarray(T['hole']) & ~np.asarray(T['fp']) & (frac >= 0.7),
            'hole+frac0.7': ~np.asarray(T['hole']) & (frac >= 0.7),
            'frac0.7': frac >= 0.7,
            'hole+fp+frac0.9': ~np.asarray(T['hole']) & ~np.asarray(T['fp']) & (frac >= 0.9),
        }
        rm = np.asarray(T['rmask'])
        wh = np.asarray(T['whole'])
        hc = np.asarray(T['hitcls']).astype(str)
        for g, keep in gates.items():
            k = base & keep
            hits = hc[k & (hc != '')]
            cls = {c: int((hits == c).sum()) for c in sorted(set(hits))}
            rec = dict(n=int(k.sum()), leak=int((k & rm).sum()), lost_unmasked=int((base & ~keep & ~rm).sum()),
                       lost_hits=int((base & ~keep & (hc != '')).sum()), hits=int(len(hits)), hit_cls=cls,
                       unmasked=int((k & ~rm).sum()), whole_unmasked=int((k & ~rm & wh).sum()))
            OUT[f'{src}_det{thr}_{g}'] = rec
            print(f'{src} det>={thr:3d} {g:18s} n {rec["n"]:4d} leak {rec["leak"]:3d} unmasked {rec["unmasked"]:4d} whole {rec["whole_unmasked"]:4d} '
                  f'hits {rec["hits"]:3d} {cls} lost(unmasked) {rec["lost_unmasked"]:3d} lost hits {rec["lost_hits"]}')
    # frac distribution of hits vs unmasked non-hits at det >= 100
    b = (np.asarray(T['det3']) >= 100) & ~np.asarray(T['rmask'])
    h = b & (hc != '')
    nh = b & (hc == '')
    q = lambda v: [round(float(x), 2) for x in np.nanpercentile(v, [0, 10, 50, 90, 100])] if len(v) else None
    print(src, 'frac of hits (min p10 p50 p90 max)', q(frac[h]), 'non-hits', q(frac[nh]), 'n', int(h.sum()), int(nh.sum()))
    print(src, 'non-hit unmasked whole', int((nh & np.asarray(T['whole'])).sum()), 'of', int(nh.sum()))
json.dump(OUT, open(f'{D}/xseed_tab.json', 'w'), indent=1)
