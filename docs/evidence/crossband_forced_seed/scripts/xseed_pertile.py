"""Per tile: candidates kept by the seed-time rule (det3 >= 100, no hole, outside the proxy discs) on xseed_cands_<tile>_m6_det100_proxy.fits,
the e9 render-mask leaks among them, the diag100 F212N sites hit by class, and the class-J sites of the tile."""
import json
import numpy as np
from astropy.table import Table
D = '/blue/adamginsburg/adamginsburg/tmp/claude-3663/-blue-adamginsburg-adamginsburg-jwst-brick-astrometry-paper/5803da77-292b-4dee-b758-444f6db8990e/scratchpad/diag100'
S = json.load(open(f'{D}/classes2.json'))
for t in ('o045', 'o105', 'o118', 'o130', 'o138'):
    c = Table.read(f'{D}/xseed_cands_{t}_m6_det100_proxy.fits')
    k = ~np.asarray(c['proxy']) & ~np.asarray(c['hole'])
    hc = np.asarray(c['hitcls']).astype(str)[k]
    nJ = sum(1 for s in S if s['tile'] == t and s['band'] == 'F212N' and s['class'][:2] == 'J_')
    print(t, 'kept', int(k.sum()), 'leak', int((k & np.asarray(c['rmask'])).sum()), 'hits', {h: int((hc == h).sum()) for h in sorted(set(hc)) if h}, 'J sites', nJ)
