"""Unique class-J sites hit by the kept cross-band candidates (det3>=100, outside proxy disc, not near hole), with and
without the pipeline's one-FWHM peak-ordered dedup.  usage: python -I xseed_unique.py"""
import json
import numpy as np
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u
D = '/blue/adamginsburg/adamginsburg/tmp/claude-3663/-blue-adamginsburg-adamginsburg-jwst-brick-astrometry-paper/5803da77-292b-4dee-b758-444f6db8990e/scratchpad/diag100'
S = json.load(open(f'{D}/classes2.json'))
FW = 2.341 * 0.0315
out = {}
for t in ('o045', 'o105', 'o118', 'o130', 'o138'):
    c = Table.read(f'{D}/xseed_cands_{t}_m6_det100_proxy.fits')
    k = ~np.asarray(c['proxy'], bool) & ~np.asarray(c['hole'], bool)
    c = c[k]
    # pipeline dedup: by descending det3, drop within one FWHM (px) of a taken one
    x, y, p = np.asarray(c['x']), np.asarray(c['y']), np.asarray(c['det3'])
    taken = []
    for i in np.argsort(-p, kind='stable'):
        if not taken or np.min(np.hypot(x[taken] - x[i], y[taken] - y[i])) > 2.341:
            taken.append(i)
    J = [s for s in S if s['tile'] == t and s['band'] == 'F212N' and s['class'][:2] == 'J_']
    allS = [s for s in S if s['tile'] == t and s['band'] == 'F212N']
    rec = dict(kept=len(c), kept_dedup=len(taken), J_sites=len(J))
    for name, sel in (('all', np.arange(len(c))), ('dedup', np.array(taken, int))):
        cc = SkyCoord(np.asarray(c['ra'])[sel] * u.deg, np.asarray(c['dec'])[sel] * u.deg)
        hitJ, hitAny, cls = set(), set(), {}
        if len(allS) and len(cc):
            ssc = SkyCoord([s['ra'] for s in allS] * u.deg, [s['dec'] for s in allS] * u.deg)
            ii, d2, _ = cc.match_to_catalog_sky(ssc)
            for j, dd in zip(ii, d2.arcsec):
                if dd <= FW:
                    hitAny.add(int(j)); cls[allS[j]['class'][:2]] = cls.get(allS[j]['class'][:2], 0) + 1
                    if allS[j]['class'][:2] == 'J_':
                        hitJ.add(int(j))
            # also: every J site within one FWHM of any candidate (not only nearest)
            idx_s, idx_c, d2b, _ = cc.search_around_sky(ssc, FW * u.arcsec)
            anyJ = {int(j) for j in idx_s if allS[j]['class'][:2] == 'J_'}
        else:
            anyJ = set()
        rec[name] = dict(rows_hitting=sum(cls.values()), by_class=cls, unique_sites=len(hitAny),
                         unique_J=len(hitJ), J_within_fwhm_any=len(anyJ))
    out[t] = rec
    print(t, rec, flush=True)
tot = {k: sum(out[t][n][k] for t in out) for n in ('all', 'dedup') for k in ('unique_J',)}
print('total unique J (all, dedup):', sum(out[t]['all']['unique_J'] for t in out), sum(out[t]['dedup']['unique_J'] for t in out),
      'J within fwhm any:', sum(out[t]['all']['J_within_fwhm_any'] for t in out),
      'J sites:', sum(out[t]['J_sites'] for t in out), 'kept', sum(out[t]['kept'] for t in out), 'kept_dedup', sum(out[t]['kept_dedup'] for t in out))
json.dump(out, open(f'{D}/xseed_unique.json', 'w'), indent=1)
