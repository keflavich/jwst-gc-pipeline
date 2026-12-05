"""Design study for the cross-band forced seed (F480M rows -> F212N m7 seed), e9 recipe products, five tiles, merged module.

Candidates: rows of an F480M catalog (SRC = m6 vetted, available when the F212N m7 seed is built, or m7 vetted, available only after
F480M m7) with no row of the final F212N m7 seed (crossband_seed_manual_<tile>_merged_f212n_i2dseed.fits) within MATCH F212N FWHM,
and with a 3x3 maximum of the F212N detection image (m6 mergedcat residual i2d minus its smoothed bg, the image the i2d seed detects on)
of at least THR MJy/sr.
Per candidate:
  frac   unsubtracted fraction (cataloging._peak_fraction of the detection image over the data i2d minus the same bg)
  hole   within 4 px of a hole of >= 20 non-finite px of the detection image (cataloging._near_large_hole, the bright window's rule)
  fp     inside a footprint disc of the F212N consolidated satstar catalog (residual_footprint_mask._footprint_disks, recipe KFAC 4,
         margin 2, ring tiers 3e4 -> 8 px, 1e6 -> 25 px); the catalog on disk is the m7 one (the seed would read the m6 one)
  sat3   within 3 px of a replaced_saturated row of the F212N m6 vetted catalog
  rmask  the e9fin masked F212N render is NaN at the candidate pixel (truth for 'inside the masks')
  whole  masked render 3x3 max >= 50 and >= 0.7 x the data 3x3 max (sits on a whole unfit star)
  hit    a diag100 site (any class) within 1 F212N FWHM; hitcls its class
usage: python -I xseed_offline.py   -> xseed_offline.json, xseed_cands_<tile>.fits
"""
import json
import os
import sys
import warnings
import numpy as np

SCR = '/blue/adamginsburg/adamginsburg/tmp/claude-3663/-blue-adamginsburg-adamginsburg-jwst-brick-astrometry-paper/5803da77-292b-4dee-b758-444f6db8990e/scratchpad'
sys.path.insert(0, f'{SCR}/wt_e2e9')
os.environ.setdefault('GC_ALLOW_DEV', '1')
from astropy.io import fits                                                  # noqa: E402
from astropy.wcs import WCS                                                  # noqa: E402
from astropy.table import Table                                              # noqa: E402
from astropy.coordinates import SkyCoord                                     # noqa: E402
import astropy.units as u                                                    # noqa: E402
from jwst_gc_pipeline.photometry import cataloging as C                      # noqa: E402
from jwst_gc_pipeline.photometry import residual_footprint_mask as RFM      # noqa: E402

warnings.filterwarnings('ignore')
E = f'{SCR}/e2e9'
D = f'{SCR}/diag100'
FWHM_PX = 2.341
MATCH = 1.0
SITES = json.load(open(f'{D}/classes2.json'))


def img(p):
    with fits.open(p, memmap=False) as hh:
        ext = 'SCI' if 'SCI' in [h.name for h in hh] else 0
        return WCS(hh[ext].header), np.asarray(hh[ext].data, float)


def sky(t):
    s = t['skycoord']
    return s if isinstance(s, SkyCoord) else SkyCoord(s)


def max3(a, x, y):
    ny, nx = a.shape
    xi, yi = np.round(x).astype(int), np.round(y).astype(int)
    st = np.stack([a[np.clip(yi + dy, 0, ny - 1), np.clip(xi + dx, 0, nx - 1)] for dy in (-1, 0, 1) for dx in (-1, 0, 1)])
    return np.nanmax(st, axis=0)


OUT = {}
for tile in ('o045', 'o105', 'o118', 'o130', 'o138'):
    cat = f'{E}/opt/{tile}/gc-treasury/catalogs'
    pdir = f'{E}/opt/{tile}/gc-treasury/F212N/pipeline'
    stem = f'{pdir}/jw10678-{tile}_t001_nircam_clear-f212n-merged'
    w, det = img(f'{stem}_resbgsub_hybpsf_m6_daophot_basic_mergedcat_residual_i2d.fits')
    _, bg = img(f'{stem}_resbgsub_hybpsf_m6_daophot_basic_mergedcat_residual_smoothed_bg_i2d.fits')
    bg = np.where(np.isfinite(bg), bg, 0.0)
    det = det - bg
    _, dat = img(f'{stem}_data_i2d.fits')
    dat = dat - bg
    del bg
    scale = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600)
    rad = MATCH * FWHM_PX * 0.0315 * u.arcsec
    seed = sky(Table.read(f'{cat}/crossband_seed_manual_{tile}_merged_f212n_i2dseed.fits'))
    own = Table.read(f'{cat}/f212n_merged_{tile}_indivexp_merged_resbgsub_m6_dao_basic_vetted.fits')
    rs = np.asarray(own['replaced_saturated'], bool) if 'replaced_saturated' in own.colnames else np.zeros(len(own), bool)
    rsx, rsy = w.world_to_pixel(sky(own)[rs]) if rs.any() else (np.zeros(0), np.zeros(0))
    sat = Table.read(f'{cat}/f212n_{tile}_consolidated_satstar_catalog.fits')
    if not isinstance(sat['skycoord_fit'], SkyCoord):
        sat['skycoord_fit'] = SkyCoord(sat['skycoord_fit'])
    fx, fy, frad, _ = RFM._footprint_disks(sat, w, RFM.native_pixel_scale_arcsec('F212N'), scale, 4.0, 2.0, [(1e6, 25.0), (3e4, 8.0)])
    hub = f'{E}/hub/scanroot/{tile}/e9fin/F212N/pipeline/jw10678-{tile}_t001_nircam_clear-f212n-merged'
    wr, rm = img(f'{hub}_resbgsub_hybpsf_m7_daophot_basic_mergedcat_residual_i2d.fits')
    _, hd = img(f'{hub}_data_i2d.fits')
    st = [s for s in SITES if s['tile'] == tile and s['band'] == 'F212N']
    ssc = SkyCoord([s['ra'] for s in st] * u.deg, [s['dec'] for s in st] * u.deg) if st else None
    rec = {}
    for src, fn in (('m6', f'f480m_merged_{tile}_indivexp_merged_resbgsub_m6_dao_basic_vetted.fits'),
                    ('m7', f'f480m_merged_{tile}_indivexp_merged_resbgsub_m7_dao_basic_vetted.fits')):
        osc = sky(Table.read(f'{cat}/{fn}'))
        _, d2, _ = osc.match_to_catalog_sky(seed)
        c = osc[d2 > rad]
        x, y = (np.asarray(v, float) for v in w.world_to_pixel(c))
        inside = (x >= 0) & (y >= 0) & (x < det.shape[1] - 0.5) & (y < det.shape[0] - 0.5)
        c, x, y = c[inside], x[inside], y[inside]
        d3 = max3(det, x, y)
        sel = np.nan_to_num(d3, nan=-1) >= 50
        c, x, y, d3 = c[sel], x[sel], y[sel], d3[sel]
        frac = C._peak_fraction(det, dat, x, y)
        hole = C._near_large_hole(~np.isfinite(det), x, y)
        fp = np.zeros(len(x), bool)
        for xx, yy, rr in zip(fx, fy, frad):
            fp |= np.hypot(x - xx, y - yy) <= rr
        sat3 = np.zeros(len(x), bool)
        for xx, yy in zip(rsx, rsy):
            sat3 |= np.hypot(x - xx, y - yy) <= 3.0
        rx, ry = (np.asarray(v, float) for v in wr.world_to_pixel(c))
        rxi = np.clip(np.round(rx).astype(int), 0, rm.shape[1] - 1)
        ryi = np.clip(np.round(ry).astype(int), 0, rm.shape[0] - 1)
        rmask = ~np.isfinite(rm[ryi, rxi])
        r3, h3 = max3(rm, rx, ry), max3(hd, rx, ry)
        whole = (np.nan_to_num(r3) >= 50) & (np.nan_to_num(r3) >= 0.7 * np.nan_to_num(h3, nan=np.inf))
        hitcls = np.array([''] * len(c), dtype=object)
        if ssc is not None and len(c):
            ii, d2s, _ = c.match_to_catalog_sky(ssc)
            for k in np.where(d2s <= rad)[0]:
                hitcls[k] = st[ii[k]]['class'][:2]
        t = Table(dict(ra=c.ra.deg, dec=c.dec.deg, x=x, y=y, det3=d3, frac=frac, hole=hole, fp=fp, sat3=sat3, rmask=rmask,
                       r3=r3, h3=h3, whole=whole, hitcls=hitcls.astype(str)))
        t.write(f'{D}/xseed_cands_{tile}_{src}.fits', overwrite=True)
        rec[src] = len(t)
    OUT[tile] = rec
    print(tile, rec, flush=True)
json.dump(OUT, open(f'{D}/xseed_offline.json', 'w'), indent=1)
print('done', flush=True)
