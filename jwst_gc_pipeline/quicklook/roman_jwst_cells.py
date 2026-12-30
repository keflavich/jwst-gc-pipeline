"""JWST jwst1pass x Roman rst1pass photometry on a regular Galactic grid.

The data half of the CMD/CCD explorer (``scripts/quicklook/build_cmd_ccd_explorer.py``,
page in ``cmdccdview.py``).  Two catalogs, both from Jay Anderson's one-pass
PSF fitting:

* **JWST**: the jwst1pass joint catalog of GO 10678 (F212N + F480M, Vega),
  primary rows only.  Its positions are tied per tile and band to Roman F213
  (``astrom_ref``), so the two catalogs share a frame by construction.
* **Roman**: the rst1pass band-merged catalog of program 1054 (8 filters, AB).
  Only F184 and F213 are read: F184 is the third band of the diagrams, F213
  is the magnitude used to vet a match against JWST F212N.

WHY THE MATCH IS GATED ON MAGNITUDE

JWST F212N is ~5 rows/arcsec^2 here, so a 0.1" radius around any Roman source
holds ~0.15 unrelated JWST rows on average.  Mutual nearest neighbours cut
that, but a dense field still pairs the wrong star often enough to draw a
spurious sequence on a colour axis.  F213 and F212N see nearly the same
light, so a real pair has ``F213 - F212N`` close to one field-wide constant;
a chance pair does not.  The gate keeps pairs within ``DMAG_GATE`` of the
measured median and the build reports the shifted-list chance rate with and
without it.  This is SOURCE ASSOCIATION for photometry, not an astrometric
offset measurement: nothing here estimates or corrects a frame offset.

THE GRID

Cells are ``CELL_ARCMIN`` on a side, edges on integer multiples of the cell
size in Galactic l and b (l wrapped to -180..180), so cell ``(i, j)`` covers
``l in [i*s, (i+1)*s)``, ``b in [j*s, (j+1)*s)``.  The browser maps a mouse
position to a cell with the same two floors, no hit-testing.
"""
import hashlib
import os
from pathlib import Path

import numpy as np

#: Release copy of jwst1pass v1 (read only; the staged v1.10 tree).
DEFAULT_JWST1PASS = ('/orange/adamginsburg/jwst/releases/v1.10-2026.12/gc-treasury/'
                     'catalogs/jwst1pass_v1/joint_F212N_F480M_h4.fits')
#: HiPerGator copy of the Roman rst1pass band-merged catalog (mosaic_v2).
DEFAULT_ROMAN = '/orange/adamginsburg/roman/rst1pass_bandmergedcatalog'

CELL_ARCMIN = 2.0

#: Roman AB - Vega, CRDS ``abvegaoffset`` averaged over the 18 detectors
#: (README_catalog.md section 4).  Pre-launch synthetic values, not measured.
ROMAN_AB_MINUS_VEGA = {'F184': 1.571, 'F213': 1.831}

#: jwst1pass qflag bit 32: halo/spike candidate near a much brighter star.
#: The release note's recommended cut for spurious sources.
QFLAG_HALO = 32

JWST_COLUMNS = ('ra', 'dec', 'mag_F212N', 'emag_F212N', 'qflag_F212N',
                'mag_F480M', 'emag_F480M', 'qflag_F480M')
ROMAN_COLUMNS = ('ra', 'dec', 'l', 'b', 'nfilt',
                 'F184_mag', 'F184_mag_rms', 'F184_n_det', 'F184_n_sat',
                 'F213_mag', 'F213_n_det')


# ---- coordinates and the grid ----------------------------------------------------
def wrap_l(l):
    """Galactic longitude in degrees, wrapped to [-180, 180)."""
    l = np.asarray(l, dtype=float)
    return (l + 180.0) % 360.0 - 180.0


def galactic(ra, dec):
    """``(l, b)`` in degrees, l wrapped to [-180, 180)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    g = SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg, frame='icrs').galactic
    return wrap_l(g.l.deg), g.b.deg


def cell_index(l, b, size_deg):
    """Integer ``(i, j)`` of the cell holding each ``(l, b)``."""
    return (np.floor(np.asarray(l) / size_deg).astype(np.int64),
            np.floor(np.asarray(b) / size_deg).astype(np.int64))


def _cell_code(i, j):
    """One int64 per cell (|i|, |j| < 2**31), for fast set membership."""
    return (np.asarray(i, np.int64) << 32) + (np.asarray(j, np.int64) + (1 << 31))


def occupied_cells(l, b, size_deg, dilate=0):
    """Codes of the cells holding any of ``(l, b)``, grown by ``dilate`` cells."""
    ci, cj = cell_index(l, b, size_deg)
    codes = np.unique(_cell_code(ci, cj))
    if not dilate:
        return codes
    i = codes >> 32
    j = (codes & ((1 << 32) - 1)) - (1 << 31)
    grown = [_cell_code(i + di, j + dj) for di in range(-dilate, dilate + 1)
             for dj in range(-dilate, dilate + 1)]
    return np.unique(np.concatenate(grown))


def in_cells(l, b, codes, size_deg):
    """True where ``(l, b)`` falls in one of the cells ``codes``."""
    ci, cj = cell_index(l, b, size_deg)
    return np.isin(_cell_code(ci, cj), codes)


def cell_polygon_icrs(i, j, size_deg, n_per_edge=2):
    """ICRS ``[[ra, dec], ...]`` outline of cell ``(i, j)``.

    Edges are straight in (l, b); ``n_per_edge`` points per edge is plenty at
    2' (the curvature of a 2' Galactic edge in ICRS is far below a pixel).
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    l0, b0 = i * size_deg, j * size_deg
    t = np.linspace(0.0, 1.0, n_per_edge, endpoint=False)
    ls = np.concatenate([l0 + t * size_deg, np.full_like(t, l0 + size_deg),
                         l0 + size_deg - t * size_deg, np.full_like(t, l0)])
    bs = np.concatenate([np.full_like(t, b0), b0 + t * size_deg,
                         np.full_like(t, b0 + size_deg), b0 + size_deg - t * size_deg])
    c = SkyCoord(l=ls * u.deg, b=bs * u.deg, frame='galactic').icrs
    return [[round(float(r), 6), round(float(d), 6)] for r, d in zip(c.ra.deg, c.dec.deg)]


# ---- matching ----------------------------------------------------------------------
def unit_vectors(ra, dec):
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    cd = np.cos(dec)
    return np.stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)], axis=1)


def mutual_nearest(ra_a, dec_a, ra_b, dec_b, radius_mas):
    """Indices ``(ia, ib)`` and separations (mas) of mutual nearest neighbours.

    A pair is kept only if each is the other's nearest within ``radius_mas``.
    KD-tree on unit vectors: the chord equals the angle to <1e-12 at these
    separations, and there is no tangent-plane distortion across the field.
    """
    from scipy.spatial import cKDTree
    a = unit_vectors(ra_a, dec_a)
    b = unit_vectors(ra_b, dec_b)
    if not len(a) or not len(b):
        empty = np.zeros(0, dtype=np.int64)
        return empty, empty, np.zeros(0)
    rad = np.radians(radius_mas / 3.6e6)
    tb, ta = cKDTree(b), cKDTree(a)
    d_ab, i_ab = tb.query(a, distance_upper_bound=rad, workers=-1)
    d_ba, i_ba = ta.query(b, distance_upper_bound=rad, workers=-1)
    has = np.isfinite(d_ab)
    ia = np.nonzero(has)[0]
    ib = i_ab[has]
    mutual = i_ba[ib] == ia
    sep = np.degrees(d_ab[has][mutual]) * 3.6e6
    return ia[mutual], ib[mutual], sep


def gated_match(jwst, roman, radius_mas, dmag_gate, calib_range=(13.0, 17.0)):
    """Match JWST F212N rows to Roman F213 sources, gated on F213 - F212N.

    Returns ``(ij, ir, info)``: indices into ``jwst`` and ``roman`` and a dict
    with the measured median offset and counts.  ``calib_range`` is the F212N
    (Vega) range used for the median: bright enough that chance pairs are a
    small share, faint enough to avoid saturation in either catalog.
    """
    jsel = np.nonzero(np.isfinite(jwst['mag_F212N']))[0]
    rsel = np.nonzero(np.isfinite(roman['F213_mag']))[0]
    ia, ib, sep = mutual_nearest(jwst['ra'][jsel], jwst['dec'][jsel],
                                 roman['ra'][rsel], roman['dec'][rsel], radius_mas)
    ij, ir = jsel[ia], rsel[ib]
    f213 = roman['F213_mag'][ir] - ROMAN_AB_MINUS_VEGA['F213']
    f212 = jwst['mag_F212N'][ij]
    dm = f213 - f212
    calib = (f212 > calib_range[0]) & (f212 < calib_range[1])
    if not calib.any():
        raise ValueError('no mutual pairs in the F212N calibration range '
                         f'{calib_range}; cannot set the magnitude gate')
    med = float(np.median(dm[calib]))
    keep = np.abs(dm - med) < dmag_gate
    info = {'radius_mas': float(radius_mas), 'dmag_gate': float(dmag_gate),
            'f213_minus_f212n_vega_median': med,
            'calib_range_f212n': list(calib_range),
            'n_mutual': int(len(ij)), 'n_kept': int(keep.sum()),
            'sep_mas_p50': float(np.median(sep[keep])) if keep.any() else None,
            'sep_mas_p90': float(np.percentile(sep[keep], 90)) if keep.any() else None}
    return ij[keep], ir[keep], info


def chance_rate(jwst, roman, radius_mas, dmag_gate, median, shift_arcsec=3.0):
    """Shifted-list test: matches found with Roman moved ``shift_arcsec`` north.

    The count of gated pairs after the shift estimates the chance pairs in the
    real match.  Reported, never subtracted.
    """
    jsel = np.nonzero(np.isfinite(jwst['mag_F212N']))[0]
    rsel = np.nonzero(np.isfinite(roman['F213_mag']))[0]
    ia, ib, _ = mutual_nearest(jwst['ra'][jsel], jwst['dec'][jsel],
                               roman['ra'][rsel], roman['dec'][rsel] + shift_arcsec / 3600.0,
                               radius_mas)
    dm = (roman['F213_mag'][rsel][ib] - ROMAN_AB_MINUS_VEGA['F213']
          - jwst['mag_F212N'][jsel][ia])
    return {'shift_arcsec': shift_arcsec, 'n_mutual': int(len(ia)),
            'n_gated': int((np.abs(dm - median) < dmag_gate).sum())}


# ---- reading, with a cache -------------------------------------------------------
def _cache_path(cache_dir, tag, inputs):
    parts = [tag] + [f'{p}:{os.path.getmtime(p):.0f}' for p in inputs]
    key = hashlib.sha256('|'.join(parts).encode()).hexdigest()[:16]
    return Path(cache_dir) / f'{tag}_{key}.npz'


def _save(path, arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.stem + '.tmp.npz')      # see build_cmd_viewer
    np.savez(tmp, **arrays)
    tmp.replace(path)


def load_jwst1pass(path=DEFAULT_JWST1PASS, cache_dir=None):
    """Primary rows of the jwst1pass joint catalog, needed columns plus (l, b)."""
    if cache_dir is not None:
        cached = _cache_path(cache_dir, 'jwst1pass', [path])
        if cached.exists():
            with np.load(cached) as z:
                return {k: z[k] for k in z.files}
    from astropy.io import fits
    with fits.open(path, memmap=True) as h:
        d = h[1].data
        prim = np.asarray(d['primary'], dtype=bool)
        out = {c: np.asarray(d[c])[prim] for c in JWST_COLUMNS}
    out['l'], out['b'] = galactic(out['ra'], out['dec'])
    if cache_dir is not None:
        _save(cached, out)
    return out


def roman_tiles_in(roman_dir, lmin, lmax, bmin, bmax):
    """Roman tile files whose (l, b) range touches the box (l wrapped)."""
    import pandas as pd
    t = pd.read_csv(Path(roman_dir) / 'tiles.csv')
    tl0, tl1 = wrap_l(t.l_min.to_numpy()), wrap_l(t.l_max.to_numpy())
    use = (tl1 > lmin) & (tl0 < lmax) & (t.b_max > bmin) & (t.b_min < bmax)
    return sorted(t.file[use])


def load_roman(roman_dir, files, cache_dir=None):
    """Needed columns of the listed Roman tiles, l wrapped to [-180, 180)."""
    import pandas as pd
    paths = [Path(roman_dir) / 'tiles' / f for f in files]
    if cache_dir is not None:
        cached = _cache_path(cache_dir, 'rst1pass', [str(p) for p in paths])
        if cached.exists():
            with np.load(cached) as z:
                return {k: z[k] for k in z.files}
    df = pd.concat([pd.read_parquet(p, columns=list(ROMAN_COLUMNS)) for p in paths],
                   ignore_index=True)
    out = {c: df[c].to_numpy() for c in ROMAN_COLUMNS}
    out['l'] = wrap_l(out['l'])
    if cache_dir is not None:
        _save(cached, out)
    return out


# ---- the three diagrams ------------------------------------------------------------
def halo_clean(qflag):
    """True where qflag bit 32 is clear (a missing band, qflag -1, is not clean)."""
    q = np.asarray(qflag)
    return (q >= 0) & ((q & QFLAG_HALO) == 0)


def roman_mag_error(mag_rms, n_det):
    """Error of the mean magnitude from the exposure scatter: rms / sqrt(n).

    NaN for a single detection, which has no scatter to measure.
    """
    n = np.asarray(n_det, dtype=float)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(n >= 2, np.asarray(mag_rms, float) / np.sqrt(n), np.nan)


#: F212N (Vega) brighter than which the cmd212 note reports the share of rows
#: with a saturated F184 exposure.
SATURATED_NOTE_F212N = 11.0


#: id, menu label, x label, y label, y inverted (magnitude axes are).
#: "A vs B" puts A on x, as in the request ("f212n-f480m vs f480m ... 480 on
#: y"); so the CCD has F184 - F212N on x, and shares that axis with diagram 3.
DIAGRAMS = (
    ('cmd480', 'F212N − F480M vs F480M',
     'F212N − F480M (Vega)', 'F480M (Vega)', True),
    ('ccd', 'F184 − F212N vs F212N − F480M (S/N cut)',
     'F184 − F212N (Vega)', 'F212N − F480M (Vega)', False),
    ('cmd212', 'F184 − F212N vs F212N',
     'F184 − F212N (Vega)', 'F212N (Vega)', True),
)


def diagram_samples(jwst, roman, ij, ir, snr_max_err):
    """``{id: (x, y, l, b)}`` for the three diagrams, plus the selection notes.

    * ``cmd480``: JWST rows with both bands, bit 32 clear in both.
    * ``cmd212``: matched rows with F212N (bit 32 clear) and a Roman F184 seen
      in 2+ exposures (the catalog's own clean-sample rule).
    * ``ccd``: matched rows with all three bands and every magnitude error
      at or below ``snr_max_err``, unsaturated in Roman F184.
    """
    f212, f480 = jwst['mag_F212N'], jwst['mag_F480M']
    both = np.isfinite(f212) & np.isfinite(f480)
    clean212 = halo_clean(jwst['qflag_F212N'])
    clean480 = halo_clean(jwst['qflag_F480M'])
    s1 = both & clean212 & clean480
    out = {'cmd480': (f212[s1] - f480[s1], f480[s1], jwst['l'][s1], jwst['b'][s1])}

    f184 = roman['F184_mag'][ir] - ROMAN_AB_MINUS_VEGA['F184']
    n184 = roman['F184_n_det'][ir]
    e184 = roman_mag_error(roman['F184_mag_rms'][ir], n184)
    sat184 = roman['F184_n_sat'][ir] > 0
    mj = {k: jwst[k][ij] for k in ('mag_F212N', 'mag_F480M', 'emag_F212N',
                                   'emag_F480M', 'qflag_F212N', 'qflag_F480M', 'l', 'b')}
    has184 = np.isfinite(f184) & (n184 >= 2)
    s3 = has184 & np.isfinite(mj['mag_F212N']) & halo_clean(mj['qflag_F212N'])
    out['cmd212'] = (f184[s3] - mj['mag_F212N'][s3], mj['mag_F212N'][s3],
                     mj['l'][s3], mj['b'][s3])

    s2 = (s3 & np.isfinite(mj['mag_F480M']) & halo_clean(mj['qflag_F480M'])
          & ~sat184
          & (e184 <= snr_max_err)
          & (mj['emag_F212N'] <= snr_max_err) & (mj['emag_F480M'] <= snr_max_err))
    out['ccd'] = (f184[s2] - mj['mag_F212N'][s2],
                  mj['mag_F212N'][s2] - mj['mag_F480M'][s2], mj['l'][s2], mj['b'][s2])
    # cmd212 keeps rows whose F184 saturated in some exposure, which can be most
    # of its bright end; the note says what share they are.
    bright = s3 & (mj['mag_F212N'] < SATURATED_NOTE_F212N)
    share = (f' ({100.0 * float(sat184[bright].mean()):.0f}% of the rows brighter '
             f'than F212N = {SATURATED_NOTE_F212N:g})') if bright.any() else ''
    notes = {
        'cmd480': 'jwst1pass primary rows with F212N and F480M; qflag bit 32 '
                  '(halo/spike candidate) clear in both bands.',
        'cmd212': ('jwst1pass F212N (bit 32 clear) matched to Roman rst1pass '
                   'F184 detected in 2 or more exposures.  Rows with F184 '
                   f'saturated in one or more exposures are kept here{share}; '
                   'the color-color diagram drops them.'),
        'ccd': (f'Matched rows with F184, F212N and F480M, each with a magnitude '
                f'error <= {snr_max_err:g} mag (S/N >= {1.0857 / snr_max_err:.0f}); '
                f'F184 unsaturated in every exposure; bit 32 clear in both JWST '
                f'bands.  Roman error = exposure rms / sqrt(n_det).'),
    }
    return out, notes
