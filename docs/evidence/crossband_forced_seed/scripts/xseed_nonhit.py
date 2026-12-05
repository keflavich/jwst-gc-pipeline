import numpy as np
from astropy.table import Table
D = '/blue/adamginsburg/adamginsburg/tmp/claude-3663/-blue-adamginsburg-adamginsburg-jwst-brick-astrometry-paper/5803da77-292b-4dee-b758-444f6db8990e/scratchpad/diag100'
for t in ('o045', 'o105', 'o118', 'o130', 'o138'):
    c = Table.read(f'{D}/xseed_cands_{t}_m6_det100_proxy.fits')
    k = ~np.asarray(c['proxy'], bool) & ~np.asarray(c['hole'], bool) & ~np.asarray(c['rmask'], bool) & (np.asarray(c['hitcls']).astype(str) == '')
    for r in c[k]:
        print(t, f"x {r['x']:.1f} y {r['y']:.1f} det3 {r['det3']:.0f} r3 {r['r3']:.1f} h3 {r['h3']:.1f} whole {r['whole']} frac {r['frac']:.2f}")
