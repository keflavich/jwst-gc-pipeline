#!/usr/bin/env python
"""Solve the gc-treasury (10678) F212N detector rows: within-band self-calibration shifts.

In 10678 the eight NIRCam short-wave detectors are misplaced in ``detector ->
v2v3`` in two ways that F212N's own frame-pair overlaps measure
(``solve_within_band_selfcal_10678.py``, a self-consistency check with no
external catalog):

1. a MODULE term: module B is displaced from module A by (B - A) = (-3.92,
   -2.48) mas in V2V3 (``dva`` frame), mostly further apart along V2, the axis
   the modules are separated along.  Program 9257 (the same F212N +
   F480M pair, 2025-09) does not show it (see ``detector_affine_correction.py``);
2. a WITHIN-MODULE pattern: each module's four detectors sit too far from the
   module centre, by 23 / 41 ppm of the detector layout in module A / B (up to
   1.9 mas per detector).  Static: 0.02-0.18 mas tile-to-tile.  It is the
   detectors' placement minus their own scale; production tile overlaps, which
   see the whole module scale, need 19 / 22 ppm before these shifts and
   5 / 2 +- 2 ppm after them (JWST-GC/data-qa#394 item 4).  Roman 1054 places the
   detector centres 27 / 31 ppm too far out and agrees with the self-calibration
   shifts to 0.5-0.7 mas rms.

``--anchor selfcal`` (the default): each detector's row is the CORRECTION -D of
its self-calibration shift D (``dva`` variant, gauge sum(D) = 0 over the eight
detectors): ``t = -D``, ``M = 0``.  This removes both terms above.  The common
part of the eight detectors is the field tie, which the offsets table owns; the
gauge leaves it alone.  What it does NOT remove: any uniform scale or rotation of
the whole focal plane (self-calibration cannot see one; the overlaps leave
5 / 2 +- 2 ppm), and the ~1.5 mas by which the self-calibration module term
falls short of the A - B offset that Roman (-6.4, -0.9) and the tile overlaps
(-5.5, -1.2) measure.  The per-detector distortion references are read from
the F212N ``_cal`` headers (``R_DISTOR``), one per detector or refused.

``--anchor selfcal+roman``: the module term from self-calibration plus one rigid
similarity ``S`` of the SW focal plane fixed from Roman 1054 v4 (kept for when
Roman becomes the reference).  For every tile and module with an m7 vetted F212N
catalog:
   a. tie F212N to the Roman astrometric reference subset (F213 positions,
      ``~confused & pos_from_astro_bands & n_astro >= 3 & f213_n >= 1 &
      f213_mag >= 15``) with the swept offset histogram (``measure_offset``,
      ``confirm_windows=True``) and require a verified, unswept tie under 45 mas;
   b. take same-star pairs from a one-cell ``local_residual_map`` (0.15" match
      radius), which pairs the RIGHT star only because step a verified the tie;
   c. push both positions of each pair through the GWCS ``world -> v2v3`` of the
      tile's first F212N exposure of that module, and fit Roman minus JWST with a
      similarity (translation, scale, rotation) about the module centre (the mean
      V2V3 of its four detector centres), 3.5-sigma clipped.
   After the within-band translation, the module-centre translations of the two
   modules must agree.  Per tile, the residual A-B translation ``dr`` and the
   A-B centre separation ``dc`` give the similarity ``S`` with
   ``dr = 1e-3 [[s, -th], [th, s]] dc``; ``S`` is averaged over tiles.
Each detector's row is then the within-band translation of its module plus
``S`` about the SW focal-plane centre ``C0`` (mean of the eight detector
centres): ``t = t_module + 1e-3 S (p - C0)``, ``M = S`` (``p`` the detector
centre); ``--scale-on separation`` applies S's scale to the module separation
only.  This mode does not apply the within-module pattern.

The stored values are the CORRECTION, added to F212N.

The term must be solved on UNCORRECTED F212N.  The self-calibration ``dva``
frames are always uncorrected (``_cal`` GWCS plus a header translation; the
detector-affine hook edits ``_destreak``); the ``full`` variant is refused.  In
the Roman mode a tile whose catalog or F212N frames carry ``DAFFCORR`` is
refused, and ``aggregate`` refuses the whole set if any tile was.  To re-solve
after regeneration, reduce a scratch copy with ``DETECTOR_AFFINE_CORRECTION=0``.

Read-only unless ``--write PATH`` is given, which replaces this program's
F212N rows of that table and keeps every other row.  Solve F212N before F480M:
``solve_detector_affine_10678.py`` reads these rows.

Usage:
    python scripts/analysis/solve_within_band_selfcal_10678.py solve --band F212N \\
        --outdir DIR --json within_band_F212N.json
    python scripts/analysis/solve_f212n_module_translation_10678.py \\
        --within-band within_band_F212N.json \\
        --write jwst_gc_pipeline/reduction/data/detector_affine_corrections.ecsv
    # Roman mode:
    python scripts/analysis/solve_f212n_module_translation_10678.py --anchor selfcal+roman \\
        --jsonl out.jsonl -j 12 --within-band within_band_F212N.json
    python scripts/analysis/solve_f212n_module_translation_10678.py --anchor selfcal+roman \\
        --from-jsonl out.jsonl --within-band within_band_F212N.json --write TABLE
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
ANCHOR = 'SELFCAL+ROMAN_F213'      # --anchor selfcal+roman
ANCHOR_SELFCAL = 'SELFCAL'          # --anchor selfcal (default)
SELFCAL_VARIANTS = ('dva', 'cal')   # uncorrected frames only; 'full' carries the offsets table
WITHIN_BAND_VARIANT = 'dva'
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


def fit_similarity(dv, r, nit=6, nsig=3.5):
    """Clipped least-squares ``r = t + 1e-3 [[s, -th], [th, s]] dv``.

    ``dv`` (N, 2) arcsec about the pivot, ``r`` (N, 2) mas.  Returns
    ``(t2, t3, s, th)`` in mas, mas, ppm, urad and the number of stars kept."""
    n = len(dv)
    A = np.zeros((2 * n, 4))
    A[0::2, 0] = 1
    A[1::2, 1] = 1
    A[0::2, 2] = 1e-3 * dv[:, 0]
    A[0::2, 3] = -1e-3 * dv[:, 1]
    A[1::2, 2] = 1e-3 * dv[:, 1]
    A[1::2, 3] = 1e-3 * dv[:, 0]
    y = np.asarray(r, float).ravel()
    keep = np.ones(n, bool)
    for _ in range(nit):
        k2 = np.repeat(keep, 2)
        x, *_ = np.linalg.lstsq(A[k2], y[k2], rcond=None)
        res = (y - A @ x).reshape(-1, 2)
        sig = 1.4826 * np.median(np.abs(res[keep]), 0)
        keep = (np.abs(res) < nsig * sig).all(1)
    return x, int(keep.sum())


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
    centre = np.mean(list(pivots.values()), 0)
    sim, nsim = fit_similarity(np.c_[a2[ok], a3[ok]] - centre, np.c_[d2, d3])
    return dict(obs=obs, mod=mod, n=n, t=[float(d2[keep].mean()), float(d3[keep].mean())],
                sem=[float(d2[keep].std() / np.sqrt(n)), float(d3[keep].std() / np.sqrt(n))],
                sim=dict(centre=centre.tolist(), t=[float(sim[0]), float(sim[1])],
                         s_ppm=float(sim[2]), th_urad=float(sim[3]), n=nsim),
                tie=[float(g['dra']), float(g['ddec'])],
                refs={k: sorted(v) for k, v in refs.items()}, pivots=pivots,
                frame=os.path.basename(first[0]))


def load_within_band(path, variant=WITHIN_BAND_VARIANT):
    """Module term mean(D_B) - mean(D_A) (mas, V2V3) and its error from the within-band solve."""
    with open(path) as fh:
        wb = json.load(fh)
    if wb.get('band') != BAND or str(wb.get('program')) != PROGRAM:
        raise SystemExit(f"{path}: within-band solve is for {wb.get('program')} {wb.get('band')}, "
                         f"not {PROGRAM} {BAND}")
    md = wb['variants'][variant]['module_B_minus_A']
    return (np.array([md['V2'][0], md['V3'][0]]), np.array([md['V2'][1], md['V3'][1]]),
            wb['variants'][variant].get('per_tile_summary', {}), wb)


SW_DETECTORS = tuple(f'NRC{m}{i}' for m in 'AB' for i in range(1, 5))


def load_detector_shifts(path, variant=WITHIN_BAND_VARIANT):
    """Per-detector self-calibration shifts D (the position ERROR, mas, V2V3; gauge
    sum(D) = 0) from the within-band solve JSON, with the tile-to-tile spread of the
    within-module part.  Returns ``(wb, D, spread)``: ``D[det] = (2,)`` array,
    ``spread[det] = {'V2': [median, sd, n], 'V3': ...}``."""
    if variant not in SELFCAL_VARIANTS:
        raise SystemExit(f"self-calibration variant {variant!r} refused: use one of "
                         f"{SELFCAL_VARIANTS} (the 'full' frames carry the offsets-table rows, "
                         f"which the m2 checkpoint re-measures, and DAFFCORR once regenerated)")
    with open(path) as fh:
        wb = json.load(fh)
    if wb.get('band') != BAND or str(wb.get('program')) != PROGRAM:
        raise SystemExit(f"{path}: within-band solve is for {wb.get('program')} {wb.get('band')}, "
                         f"not {PROGRAM} {BAND}")
    rec = wb['variants'][variant]
    dets = rec['detectors']
    if sorted(dets) != list(SW_DETECTORS):
        raise SystemExit(f'{path}: expected detectors {list(SW_DETECTORS)}, found {sorted(dets)}')
    spread = rec.get('per_tile_within_module')
    if not spread or sorted(spread) != list(SW_DETECTORS):
        raise SystemExit(f'{path}: no per-tile within-module spread for every detector; re-run '
                         f'solve_within_band_selfcal_10678.py solve (it writes '
                         f'per_tile_within_module)')
    D = {d: np.array([dets[d]['V2'][0], dets[d]['V3'][0]]) for d in SW_DETECTORS}
    return wb, D, spread


def _read_rdistor(path):
    from astropy.io import fits
    h0 = fits.getheader(path, 0)
    if h0.get('R_DISTOR'):
        return path, h0['R_DISTOR']
    return path, fits.getheader(path, 'SCI').get('R_DISTOR')


def distortion_refs(root, nthreads=16):
    """The one distortion reference (``R_DISTOR`` basename) of each SW detector over
    every 10678 F212N ``_cal`` frame; refused when a detector has none or several."""
    from concurrent.futures import ThreadPoolExecutor
    from jwst_gc_pipeline.reduction.distortion_rotation_correction import _ref_basename
    cals = sorted(glob.glob(f'{root}/{BAND}/pipeline/jw{PROGRAM}*_nrc[ab][1-4]_cal.fits'))
    if not cals:
        raise SystemExit(f'no {PROGRAM} {BAND} _cal frames under {root}/{BAND}/pipeline')
    refs = {}
    with ThreadPoolExecutor(nthreads) as ex:
        for path, ref in ex.map(_read_rdistor, cals):
            det = re.search(r'_(nrc[ab][1-4])_cal', path).group(1).upper()
            refs.setdefault(det, set()).add(_ref_basename(ref) if ref else None)
    bad = {d: sorted(map(str, v)) for d, v in refs.items() if len(v) != 1 or None in v}
    if bad or sorted(refs) != list(SW_DETECTORS):
        raise SystemExit(f'distortion references per detector are not one each: '
                         f'{bad or sorted(refs)}; solve each reference separately')
    return {d: v.pop() for d, v in refs.items()}, len(cals)


def selfcal_rows(shifts, refs, variant=WITHIN_BAND_VARIANT, n_cal=None):
    """Eight F212N rows: the correction ``t = -D`` of each detector's self-calibration
    shift, ``M = 0``.  ``shifts``: :func:`load_detector_shifts`; ``refs``: detector ->
    distortion reference basename (:func:`distortion_refs`)."""
    from astropy.table import Table
    from jwst_gc_pipeline.reduction.detector_affine_correction import TABLE_COLUMNS
    wb, D, spread = shifts
    if sorted(refs) != list(SW_DETECTORS):
        raise SystemExit(f'expected distortion references for {list(SW_DETECTORS)}, '
                         f'found {sorted(refs)}')
    rec = wb['variants'][variant]
    md = rec['module_B_minus_A']
    pts = rec.get('per_tile_summary', {})
    n = int(wb['n_tiles'])
    # error of a detector's correction: its within-module part (error of the tile median,
    # 1.2533 sd / sqrt(n)) and half the module term's (tile sd / sqrt(n))
    e_mod = 0.5 * np.array([pts.get('V2_sd', np.nan), pts.get('V3_sd', np.nan)]) / np.sqrt(
        max(pts.get('n', 1), 1))
    rows = []
    for det in SW_DETECTORS:
        t = -D[det]
        e_in = np.array([1.2533 * spread[det][ax][1] / np.sqrt(spread[det][ax][2])
                         for ax in ('V2', 'V3')])
        t_err = float(np.max(np.hypot(e_in, e_mod)))
        rows.append((PROGRAM, det, BAND, 'CLEAR', refs[det], ANCHOR_SELFCAL,
                     round(float(t[0]), 3), round(float(t[1]), 3), 0.0, 0.0, 0.0, 0.0,
                     round(t_err, 3), 0.0, n))
    tbl = Table(rows=rows, names=TABLE_COLUMNS)
    pre = f'[{PROGRAM} {BAND}]'

    def _pattern(m):
        """Scale (ppm) and rotation (urad) of the within-module correction about the module
        centre, on the nominal layout (+-34, +-34)" (for the notes only)."""
        lay = {'A1': (34, -34), 'A2': (34, 34), 'A3': (-34, -34), 'A4': (-34, 34),
               'B1': (-34, 34), 'B2': (-34, -34), 'B3': (34, 34), 'B4': (34, -34)}
        dets = [f'NRC{m}{i}' for i in range(1, 5)]
        mu = np.mean([-D[d] for d in dets], 0)
        num_s = num_w = den = 0.0
        for d in dets:
            x, y = lay[d[3:]]
            t = -D[d] - mu
            num_s += x * t[0] + y * t[1]
            num_w += x * t[1] - y * t[0]
            den += x * x + y * y
        return 1e3 * num_s / den, 1e3 * num_w / den
    (sa, wa), (sb, wb_) = _pattern('A'), _pattern('B')
    within = {d: (round(spread[d]['V2'][0], 2), round(spread[d]['V3'][0], 2),
                  round(max(spread[d]['V2'][1], spread[d]['V3'][1]), 2)) for d in SW_DETECTORS}
    tbl.meta['comments'] = [
        f'{pre} within-band self-calibration shifts ({variant} frame, '
        f'solve_within_band_selfcal_10678.py, {wb["n_pairs"]} frame pairs over {n} tiles, solved '
        f'{wb.get("solved")}): t = -D per detector, M = 0; CORRECTION, added to F212N.  No '
        f'external reference.',
        f'{pre} module term mean(D_B) - mean(D_A) = ({md["V2"][0]:+.3f} +- {md["V2"][1]:.3f}, '
        f'{md["V3"][0]:+.3f} +- {md["V3"][1]:.3f}) mas; tile-to-tile sd '
        f'({pts.get("V2_sd", np.nan):.2f}, {pts.get("V3_sd", np.nan):.2f}) over '
        f'{pts.get("n")} tiles.',
        f'{pre} within-module part D - mean(D of the module), per-tile median (V2, V3, larger '
        f'tile-to-tile sd) mas: {within}.  As a pattern about each module centre on the nominal '
        f'(+-34, +-34)" layout the correction is {sa:+.1f} / {sb:+.1f} ppm and {wa:+.1f} / '
        f'{wb_:+.1f} urad (A / B).',
        f'{pre} not corrected: the common translation of the eight detectors (field tie, offsets '
        f'table); a uniform scale or rotation of the whole focal plane (self-calibration cannot '
        f'see one; production tile overlaps leave 5 / 2 +- 2 ppm, JWST-GC/data-qa#394 item 4); the '
        f'~1.5 mas by which the module term falls short of the A-B that Roman 1054 and the tile '
        f'overlaps measure.  Systematic floor: the extractor moves the module term by ~1 mas in '
        f'V2; Roman per-detector shifts agree with self-calibration to 0.5-0.7 mas rms.',
        f'{pre} distortion references from R_DISTOR of {n_cal} F212N _cal frames.  Solved '
        f'{datetime.date.today().isoformat()} by scripts/analysis/'
        f'solve_f212n_module_translation_10678.py --anchor selfcal.',
    ]
    return tbl


def aggregate(lines, within_band, scale_on='all'):
    """Eight table rows (one per SW detector) from the per-tile Roman lines and the
    within-band module term (``load_within_band``).

    ``scale_on='all'``: ``S`` acts on every detector, ``t = t_module + 1e-3 S (p - C0)``,
    ``M = S``.  ``scale_on='separation'``: ``S``'s rotation acts the same way, but its
    scale moves only the two module centres apart, ``t = t_module + 1e-3 R (p - C0) +
    1e-3 s (c_module - C0)``, ``M = R``; the module-centre translations, and so the
    closure, are the same either way."""
    if scale_on not in ('all', 'separation'):
        raise ValueError(f'scale_on must be "all" or "separation", not {scale_on!r}')
    from astropy.table import Table
    from jwst_gc_pipeline.reduction.detector_affine_correction import MARKER, TABLE_COLUMNS
    stale = [f"o{r['obs']} {r['mod']}" for r in lines if r.get('daffcorr')]
    if stale:
        raise SystemExit(f'{len(stale)} tile/module(s) measured inputs that already carry {MARKER} '
                         f'({", ".join(stale[:8])}); solve on uncorrected {BAND} '
                         f'(DETECTOR_AFFINE_CORRECTION=0 in a scratch reduction)')
    ba, ba_err, ba_tiles, _ = within_band
    good = {(r['obs'], r['mod']): r for r in lines if 'error' not in r}
    tiles = sorted({o for o, _ in good if (o, 'nrca') in good and (o, 'nrcb') in good})
    if len(tiles) < 10:
        raise SystemExit(f'only {len(tiles)} tiles with a verified tie in both modules')
    missing = [o for o in tiles if 'sim' not in good[(o, 'nrca')] or 'sim' not in good[(o, 'nrcb')]]
    if missing:
        raise SystemExit(f'{len(missing)} tiles were measured without the module similarity '
                         f'(older per-tile lines?): {missing[:5]}; re-measure')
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

    # within-band correction per module: D is the error, the correction is -D;
    # gauge D_A = -D_B, so the NRCA correction is +(B-A)/2 and the NRCB one -(B-A)/2
    t_mod = {'A': 0.5 * ba, 'B': -0.5 * ba}
    raw, S_tile = [], []
    for o in tiles:
        sa, sb = good[(o, 'nrca')]['sim'], good[(o, 'nrcb')]['sim']
        dc = np.subtract(sa['centre'], sb['centre'])                  # arcsec
        d_raw = np.subtract(sa['t'], sb['t'])                         # Roman - JWST, A - B, mas
        dr = d_raw - (t_mod['A'] - t_mod['B'])                        # left after the within-band rows
        A = np.array([[dc[0], -dc[1]], [dc[1], dc[0]]])
        S_tile.append(np.linalg.solve(A, 1e3 * dr))                   # (s ppm, th urad)
        raw.append(np.r_[d_raw, sa['s_ppm'], sa['th_urad'], sb['s_ppm'], sb['th_urad']])
    S_tile, raw = np.array(S_tile), np.array(raw)
    n = len(tiles)
    s_ppm, th_urad = S_tile.mean(0)
    s_err, th_err = S_tile.std(0, ddof=1) / np.sqrt(n)
    S = np.array([[s_ppm, -th_urad], [th_urad, s_ppm]])

    piv = {}
    for o in tiles:
        for mod in ('nrca', 'nrcb'):
            for det, v in good[(o, mod)]['pivots'].items():
                piv.setdefault(det, []).append(v)
    piv = {d: np.mean(v, 0) for d, v in piv.items()}
    c0 = np.mean([piv[d] for d in want], 0)
    c_mod = {m: np.mean([piv[d] for d in want if d[3] == m], 0) for m in 'AB'}
    R = np.array([[0.0, -th_urad], [th_urad, 0.0]])
    M = S if scale_on == 'all' else R
    rows = []
    for det in want:
        dv = piv[det] - c0
        if scale_on == 'all':
            t = t_mod[det[3]] + 1e-3 * S @ dv
        else:
            t = t_mod[det[3]] + 1e-3 * R @ dv + 1e-3 * s_ppm * (c_mod[det[3]] - c0)
        t_err = float(np.hypot(0.5 * np.hypot(*ba_err),
                               1e-3 * np.hypot(*dv) * np.hypot(s_err, th_err)))
        rows.append((PROGRAM, det, BAND, 'CLEAR', next(iter(refs[det])), ANCHOR,
                     round(float(t[0]), 3), round(float(t[1]), 3),
                     round(float(M[0, 0]), 2), round(float(M[0, 1]), 2),
                     round(float(M[1, 0]), 2), round(float(M[1, 1]), 2),
                     round(t_err, 3), round(float(max(s_err, th_err)), 2), n))
    tbl = Table(rows=rows, names=TABLE_COLUMNS)
    pre = f'[{PROGRAM} {BAND}]'
    rm, re_ = raw.mean(0), raw.std(0, ddof=1) / np.sqrt(n)
    tiles_note = {k: round(v, 3) if isinstance(v, float) else v for k, v in ba_tiles.items()}
    tbl.meta['comments'] = [
        f'{pre} within-band module term + rigid focal-plane similarity S from Roman 1054 v4 (F213 '
        f'positions, F213 >= {F213_MIN:g}); '
        + ('t = t_module + 1e-3 S (p - C0), M = S' if scale_on == 'all' else
           "t = t_module + 1e-3 R (p - C0) + 1e-3 s (c_module - C0), M = R (S's rotation R "
           "everywhere, its scale s on the module separation only)")
        + '; CORRECTION, added to F212N.',
        f'{pre} within-band ({WITHIN_BAND_VARIANT} frame) mean(D_B) - mean(D_A) = '
        f'({ba[0]:+.3f} +- {ba_err[0]:.3f}, {ba[1]:+.3f} +- {ba_err[1]:.3f}) mas; per-tile '
        f'{tiles_note}.',
        f'{pre} Roman - JWST before correction, {n} tiles: A-B module-centre translation '
        f'({rm[0]:+.2f} +- {re_[0]:.2f}, {rm[1]:+.2f} +- {re_[1]:.2f}) mas; module similarity '
        f'A scale {rm[2]:+.1f} rot {rm[3]:+.1f}, B scale {rm[4]:+.1f} rot {rm[5]:+.1f} (ppm, urad).',
        f'{pre} S from the A-B closure after the within-band rows: scale {s_ppm:+.2f} +- '
        f'{s_err:.2f} ppm, rotation {th_urad:+.2f} +- {th_err:.2f} urad (tile scatter '
        f'{S_tile[:, 0].std(ddof=1):.1f} ppm, {S_tile[:, 1].std(ddof=1):.1f} urad), about C0 = '
        f'({c0[0]:+.3f}, {c0[1]:+.3f}) arcsec V2V3.',
        f'{pre} not corrected: the common (A+B)/2 translation (field tie, offsets table) and the '
        f'static within-module placement of the four detectors (same in 9257).',
        f'{pre} solved {datetime.date.today().isoformat()} by '
        f'scripts/analysis/solve_f212n_module_translation_10678.py from the {STAGE} vetted '
        f'catalogs (same-star pairs after a verified swept tie) and '
        f'scripts/analysis/solve_within_band_selfcal_10678.py.',
    ]
    return tbl


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--root', default=FIELD_ROOT)
    p.add_argument('--roman', default=ROMAN)
    p.add_argument('--jsonl', help='write per-tile lines here')
    p.add_argument('--from-jsonl', help='aggregate these per-tile lines instead of measuring')
    p.add_argument('--within-band', required=True,
                   help='JSON from solve_within_band_selfcal_10678.py solve --band F212N')
    p.add_argument('--anchor', choices=('selfcal', 'selfcal+roman'), default='selfcal',
                   help='selfcal (default): t = -D per detector from the within-band solve, '
                        'no external reference; selfcal+roman: module term plus one rigid '
                        'similarity from Roman 1054 v4')
    p.add_argument('--variant', choices=SELFCAL_VARIANTS, default=WITHIN_BAND_VARIANT,
                   help='within-band frame for --anchor selfcal (default dva, the frame the '
                        'table acts in)')
    p.add_argument('--scale-on', choices=('all', 'separation'), default='all',
                   help="where S's scale acts: every detector (all, default) or only the "
                        "module separation (separation); its rotation acts everywhere")
    p.add_argument('--write', help="replace this program's F212N rows of this ECSV table")
    p.add_argument('-j', '--jobs', type=int, default=8)
    a = p.parse_args(argv)
    if a.anchor == 'selfcal':
        refs, n_cal = distortion_refs(a.root)
        tbl = selfcal_rows(load_detector_shifts(a.within_band, a.variant), refs,
                           variant=a.variant, n_cal=n_cal)
        _report_and_write(tbl, a.write)
        return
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
    _report_and_write(aggregate(lines, load_within_band(a.within_band), scale_on=a.scale_on),
                      a.write)


def _report_and_write(tbl, path):
    print('\n'.join(tbl.meta['comments']))
    tbl.pprint(max_width=200)
    if path:
        from jwst_gc_pipeline.reduction.detector_affine_correction import merge_table_rows
        merge_table_rows(tbl, path)
        print('wrote', path)


if __name__ == '__main__':
    main()
