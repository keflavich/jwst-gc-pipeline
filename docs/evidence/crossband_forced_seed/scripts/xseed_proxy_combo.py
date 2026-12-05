"""Seed-time proxy for the footprint discs (xseed design, step 2).

At the F212N m7 seed the consolidated satstar catalog of the run does not exist yet (it is rebuilt at finalize), so the seed can not
read sat_area.  The own-band m6 vetted catalog is there (the bright window already reads it as satstar_ref_path), with flux and
replaced_saturated / is_saturated.  This script
 1. fits the recipe disc radius (KFAC 4 sqrt(sat_area/pi) native/scale + 2, ring tiers 3e4 -> 8 px, 1e6 -> 25 px) of the consolidated
    satstar rows as a power law of flux_fit, five tiles pooled (log-log least squares, rows with flux_fit > 0);
 2. builds proxy discs from the m6 vetted rows with replaced_saturated or is_saturated: radius = A flux^B + 2 (times a scale S), and the
    same tiers on flux;
 3. counts, on xseed_cands_<tile>_m6.fits at det3 >= 100 and >= 50, the candidates inside a proxy disc against the render-mask truth.
usage: python -I xseed_proxy.py   (stdout + xseed_proxy.json)"""
import json
import numpy as np
from astropy.table import Table
from astropy.wcs import WCS
from astropy.io import fits
from astropy.coordinates import SkyCoord

SCR = '/blue/adamginsburg/adamginsburg/tmp/claude-3663/-blue-adamginsburg-adamginsburg-jwst-brick-astrometry-paper/5803da77-292b-4dee-b758-444f6db8990e/scratchpad'
E, D = f'{SCR}/e2e9', f'{SCR}/diag100'
TILES = ('o045', 'o105', 'o118', 'o130', 'o138')
NATIVE, SCALE = 0.031, 0.0315


def sky(c):
    return c if isinstance(c, SkyCoord) else SkyCoord(c)


lf, lr = [], []
for t in TILES:
    s = Table.read(f'{E}/opt/{t}/gc-treasury/catalogs/f212n_{t}_consolidated_satstar_catalog.fits')
    a = np.asarray(s['sat_area'], float)
    f = np.asarray(s['flux_fit'], float)
    ok = np.isfinite(a) & (a > 0) & np.isfinite(f) & (f > 0)
    r = 4.0 * np.sqrt(a[ok] / np.pi) * NATIVE / SCALE
    lf.append(np.log10(f[ok]))
    lr.append(np.log10(r))
lf, lr = np.concatenate(lf), np.concatenate(lr)
B, logA = np.polyfit(lf, lr, 1)
resid = lr - (B * lf + logA)
print(f'disc radius (no margin) = 10^{logA:.3f} flux^{B:.3f}; n {len(lf)}; log10 scatter {np.std(resid):.3f}; '
      f'p90 resid {np.percentile(resid, 90):.3f}')
OUT = dict(A=float(10 ** logA), B=float(B), scatter=float(np.std(resid)), n=int(len(lf)), rows={})
for S in (1.0,):
    for thr in (100, 50):
        tot = dict(n=0, masked=0, leak_kept=0, unmasked=0, unmasked_cut=0, hit_cut=0, J_cut=0)
        for t in TILES:
            c = Table.read(f'{D}/xseed_cands_{t}_m6.fits')
            c = c[np.asarray(c['det3']) >= thr]
            own = Table.read(f'{E}/opt/{t}/gc-treasury/catalogs/f212n_merged_{t}_indivexp_merged_resbgsub_m6_dao_basic_vetted.fits')
            sat = np.asarray(own['replaced_saturated'], bool) | np.asarray(own['is_saturated'], bool)
            fl = np.asarray(own['flux'], float)[sat]
            stem = f'{E}/opt/{t}/gc-treasury/F212N/pipeline/jw10678-{t}_t001_nircam_clear-f212n-merged'
            with fits.open(f'{stem}_resbgsub_hybpsf_m6_daophot_basic_mergedcat_residual_i2d.fits', memmap=False) as hh:
                w = WCS(hh['SCI'].header if 'SCI' in [h.name for h in hh] else hh[0].header)
            sx, sy = (np.asarray(v, float) for v in w.world_to_pixel(sky(own['skycoord'][sat])))
            with np.errstate(invalid='ignore', divide='ignore'):
                rad = S * 10 ** logA * np.where(fl > 0, fl, np.nan) ** B + 2.0
            rad = np.where(np.isfinite(rad), rad, 2.0)
            rad = np.where(fl >= 3e4, np.maximum(rad, 8.0), rad)
            rad = np.where(fl >= 1e6, np.maximum(rad, 25.0), rad)
            inside = np.zeros(len(c), bool)
            for k, (x, y) in enumerate(zip(np.asarray(c['x']), np.asarray(c['y']))):
                d = np.hypot(sx - x, sy - y)
                inside[k] = bool(np.any(d <= rad))
            rm = np.asarray(c['rmask'], bool)
            fr = np.nan_to_num(np.asarray(c['frac'], float), nan=-1)
            hol = np.asarray(c['hole'], bool)
            for fm in (0.0, 0.5, 0.7):
                g = inside | (fr < fm) | hol
                kk = f'combo_f{fm}_det{thr}'
                OUT.setdefault(kk, dict(kept=0, leak=0, unmasked_cut=0, J_cut=0, hit_cut=0))
                OUT[kk]['kept'] += int((~g).sum()); OUT[kk]['leak'] += int((rm & ~g).sum()); OUT[kk]['unmasked_cut'] += int((~rm & g).sum())
                OUT[kk]['J_cut'] += int(((np.asarray(c['hitcls']).astype(str) == 'J_') & g).sum()); OUT[kk]['hit_cut'] += int(((np.asarray(c['hitcls']).astype(str) != '') & g).sum())
            c['proxy'] = inside
            c.write(f'{D}/xseed_cands_{t}_m6_det{thr}_proxy.fits', overwrite=True)
            hc = np.asarray(c['hitcls']).astype(str)
            tot['n'] += len(c)
            tot['masked'] += int(rm.sum())
            tot['leak_kept'] += int((rm & ~inside).sum())
            tot['unmasked'] += int((~rm).sum())
            tot['unmasked_cut'] += int((~rm & inside).sum())
            tot['hit_cut'] += int(((hc != '') & inside).sum())
            tot['J_cut'] += int(((hc == 'J_') & inside).sum())
        OUT['rows'][f'S{S}_det{thr}'] = tot
        print(f'S {S:4.2f} det>={thr:3d} {tot}')
[print(k, v) for k, v in OUT.items() if k.startswith('combo')]
json.dump(OUT, open(f'{D}/xseed_proxy_combo.json', 'w'), indent=1)
