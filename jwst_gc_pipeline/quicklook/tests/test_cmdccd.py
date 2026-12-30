"""The JWST x Roman CMD/CCD explorer: grid, match, selections, page.

The things that are easy to get wrong and silent when wrong:

* the browser and the builder must put a star in the SAME 2' cell, so the
  page's own ICRS -> Galactic code is run under node and compared with astropy;
* the match must not pair a star with a neighbour, so mutual-NN and the
  magnitude gate are tested on fields built to fool each alone;
* the S/N cut, the halo bit and the F184 saturation flag each remove what
  they say and nothing else.
"""
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from jwst_gc_pipeline.quicklook import cmdccdview
from jwst_gc_pipeline.quicklook import roman_jwst_cells as RJ

REPO = Path(__file__).resolve().parents[3]
SIZE = 2.0 / 60.0


# ---- grid ------------------------------------------------------------------------
def test_wrap_l_puts_the_galactic_centre_at_zero():
    assert RJ.wrap_l([359.9, 0.1, 180.0, 179.9]).tolist() == pytest.approx(
        [-0.1, 0.1, -180.0, 179.9])


def test_cell_index_floors_negative_coordinates_downward():
    """``int()`` truncates toward zero and would merge cells -1 and 0 into a
    4' cell straddling l = 0 -- exactly where the Galactic Centre is."""
    i, j = RJ.cell_index([-1e-6, 1e-6, -SIZE, SIZE * 1.5], [-1e-6, 0, 0, -SIZE * 0.5], SIZE)
    assert i.tolist() == [-1, 0, -1, 1]
    assert j.tolist() == [-1, 0, 0, -1]


def test_occupied_cells_dilate_and_membership_round_trip():
    l = np.array([-0.5 * SIZE, 2.5 * SIZE])
    b = np.array([-0.5 * SIZE, -3.5 * SIZE])
    codes = RJ.occupied_cells(l, b, SIZE)
    assert len(codes) == 2
    grown = RJ.occupied_cells(l, b, SIZE, dilate=1)
    assert len(grown) == 18
    # a point one cell east of the first star is in the grown set only
    probe_l, probe_b = np.array([0.5 * SIZE]), np.array([-0.5 * SIZE])
    assert not RJ.in_cells(probe_l, probe_b, codes, SIZE)[0]
    assert RJ.in_cells(probe_l, probe_b, grown, SIZE)[0]
    # two cells away is in neither
    assert not RJ.in_cells(np.array([1.5 * SIZE]), probe_b, grown, SIZE)[0]


def test_cell_outline_encloses_its_centre_and_has_the_cell_size():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    poly = np.array(RJ.cell_polygon_icrs(-3, 4, SIZE))
    g = SkyCoord(poly[:, 0] * u.deg, poly[:, 1] * u.deg).galactic
    l = RJ.wrap_l(g.l.deg)
    assert l.min() == pytest.approx(-3 * SIZE, abs=1e-6)
    assert l.max() == pytest.approx(-2 * SIZE, abs=1e-6)
    assert g.b.deg.min() == pytest.approx(4 * SIZE, abs=1e-6)
    assert g.b.deg.max() == pytest.approx(5 * SIZE, abs=1e-6)


def test_page_rotation_matrix_matches_astropy():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    rng = np.random.default_rng(1)
    ra = rng.uniform(265.5, 267.5, 200)
    dec = rng.uniform(-30.0, -28.0, 200)
    R = np.array(cmdccdview.ICRS_TO_GALACTIC)
    g = R @ RJ.unit_vectors(ra, dec).T
    l = np.degrees(np.arctan2(g[1], g[0]))
    b = np.degrees(np.arcsin(g[2]))
    ref = SkyCoord(ra * u.deg, dec * u.deg).galactic
    assert np.max(np.abs(l - RJ.wrap_l(ref.l.deg))) * 3.6e6 < 1.0      # mas
    assert np.max(np.abs(b - ref.b.deg)) * 3.6e6 < 1.0


def _js_functions(*names):
    src = cmdccdview._SCRIPT
    out = []
    for name in names:
        m = re.search(r'^function ' + name + r'\(.*?^\}', src, re.S | re.M)
        assert m, f'{name} not found in the page script'
        out.append(m.group(0))
    return '\n'.join(out)


@pytest.mark.skipif(shutil.which('node') is None, reason='node not installed')
def test_the_page_and_the_builder_agree_on_every_star_s_cell(tmp_path):
    """Run the page's own icrsToGal + cellKeyAt under node."""
    rng = np.random.default_rng(2)
    ra = rng.uniform(265.8, 267.2, 3000)
    dec = rng.uniform(-29.6, -28.4, 3000)
    l, b = RJ.galactic(ra, dec)
    i, j = RJ.cell_index(l, b, SIZE)
    expect = [f'{a},{c}' for a, c in zip(i, j)]
    script = (f'var ICRS_TO_GAL = {json.dumps(cmdccdview.ICRS_TO_GALACTIC)};\n'
              f'var DATA = {{cell_deg: {SIZE!r}}};\n'
              + _js_functions('icrsToGal', 'cellKeyAt') +
              f'\nvar ra = {json.dumps(ra.tolist())}, dec = {json.dumps(dec.tolist())};\n'
              'var out = ra.map(function (r, k) { var g = icrsToGal(r, dec[k]);'
              ' return cellKeyAt(g[0], g[1]); });\n'
              'process.stdout.write(JSON.stringify(out));\n')
    p = tmp_path / 'cells.js'
    p.write_text(script)
    got = json.loads(subprocess.run(['node', str(p)], capture_output=True, text=True,
                                    check=True).stdout)
    # A star within ~1 mas of an edge may legitimately land either side.
    edge = ((np.abs(l / SIZE - np.round(l / SIZE)) * SIZE * 3.6e6 < 1) |
            (np.abs(b / SIZE - np.round(b / SIZE)) * SIZE * 3.6e6 < 1))
    mismatch = [k for k in range(len(expect)) if got[k] != expect[k] and not edge[k]]
    assert not mismatch, [(expect[k], got[k]) for k in mismatch[:5]]


# ---- match ----------------------------------------------------------------------
def _field(n, rng, ra0=266.4, dec0=-28.9, half_arcsec=20.0):
    ra = ra0 + rng.uniform(-1, 1, n) * half_arcsec / 3600 / np.cos(np.radians(dec0))
    dec = dec0 + rng.uniform(-1, 1, n) * half_arcsec / 3600
    return ra, dec


def test_mutual_nearest_refuses_a_one_sided_match():
    """B1 is A0's nearest, but A1 is B1's nearest: A0 must stay unmatched."""
    mas = 1 / 3.6e6
    ra_a = np.array([0.0, 30 * mas]) + 10.0
    ra_b = np.array([40 * mas]) + 10.0
    ia, ib, sep = RJ.mutual_nearest(ra_a, np.zeros(2), ra_b, np.zeros(1), 80)
    assert ia.tolist() == [1] and ib.tolist() == [0]
    assert sep[0] == pytest.approx(10, abs=1e-3)


def test_mutual_nearest_respects_the_radius():
    mas = 1 / 3.6e6
    ia, _, _ = RJ.mutual_nearest(np.array([10.0]), np.array([0.0]),
                                 np.array([10.0 + 90 * mas]), np.array([0.0]), 80)
    assert len(ia) == 0


def test_mutual_nearest_handles_an_empty_side():
    ia, ib, sep = RJ.mutual_nearest(np.array([10.0]), np.array([0.0]),
                                    np.zeros(0), np.zeros(0), 80)
    assert len(ia) == len(ib) == len(sep) == 0


def _pair_catalogs(rng, n=4000, n_extra=4000, offset=-0.2):
    ra, dec = _field(n, rng)
    f212 = rng.uniform(12, 20, n)
    jitter = 15 / 3.6e6
    jwst = {'ra': ra, 'dec': dec, 'mag_F212N': f212}
    # Roman sees the same stars, 15 mas jitter, F213 = F212N + offset (Vega),
    # plus as many unrelated faint stars that JWST does not have.
    rra, rdec = _field(n_extra, rng)
    roman = {'ra': np.concatenate([ra + rng.normal(0, jitter, n), rra]),
             'dec': np.concatenate([dec + rng.normal(0, jitter, n), rdec]),
             'F213_mag': np.concatenate([f212 + offset + RJ.ROMAN_AB_MINUS_VEGA['F213']
                                         + rng.normal(0, 0.03, n),
                                         rng.uniform(18, 23, n_extra)])}
    return jwst, roman, n


def test_gated_match_recovers_the_offset_and_drops_magnitude_mismatches():
    rng = np.random.default_rng(3)
    jwst, roman, n = _pair_catalogs(rng)
    ij, ir, info = RJ.gated_match(jwst, roman, 80, 0.5)
    assert info['f213_minus_f212n_vega_median'] == pytest.approx(-0.2, abs=0.01)
    # Every kept pair is a true pair: Roman index < n is "the same star".
    true = (ir < n) & (ir == ij)
    assert true.mean() > 0.995
    assert info['n_kept'] <= info['n_mutual']
    assert len(ij) > 0.9 * n


def test_the_magnitude_gate_is_two_sided():
    """A Roman source 1 mag brighter than its JWST pair (a blend) is dropped,
    as is one 1 mag fainter; a one-sided gate would keep the brighter ones."""
    rng = np.random.default_rng(7)
    jwst, roman, n = _pair_catalogs(rng)
    brighter, fainter = np.arange(0, 200), np.arange(200, 400)
    roman['F213_mag'][brighter] -= 1.0
    roman['F213_mag'][fainter] += 1.0
    ij, ir, info = RJ.gated_match(jwst, roman, 80, 0.5)
    assert info['n_mutual'] - info['n_kept'] >= 400
    assert not np.isin(ir, brighter).any()
    assert not np.isin(ir, fainter).any()
    assert len(ij) > 0.85 * n


def test_chance_rate_with_no_shift_reproduces_the_gated_match():
    """At zero shift the 'chance' test is the real match, gate and Vega
    conversion included, so it must count exactly the kept pairs."""
    rng = np.random.default_rng(8)
    jwst, roman, n = _pair_catalogs(rng)
    _, _, info = RJ.gated_match(jwst, roman, 80, 0.5)
    ch = RJ.chance_rate(jwst, roman, 80, 0.5, info['f213_minus_f212n_vega_median'],
                        shift_arcsec=0.0)
    assert ch['n_mutual'] == info['n_mutual']
    assert ch['n_gated'] == info['n_kept']


def test_chance_rate_is_small_for_an_uncorrelated_shift():
    rng = np.random.default_rng(4)
    jwst, roman, n = _pair_catalogs(rng)
    _, _, info = RJ.gated_match(jwst, roman, 80, 0.5)
    ch = RJ.chance_rate(jwst, roman, 80, 0.5, info['f213_minus_f212n_vega_median'])
    assert ch['n_gated'] < 0.02 * info['n_kept']


def test_gated_match_refuses_without_calibration_stars():
    rng = np.random.default_rng(5)
    jwst, roman, _ = _pair_catalogs(rng)
    jwst['mag_F212N'] = jwst['mag_F212N'] * 0 + 22.0
    with pytest.raises(ValueError, match='calibration range'):
        RJ.gated_match(jwst, roman, 80, 0.5)


# ---- selections -----------------------------------------------------------------
def test_roman_error_is_nan_for_a_single_detection():
    e = RJ.roman_mag_error([0.04, 0.04, 0.04], [1, 4, 0])
    assert np.isnan(e[0]) and e[1] == pytest.approx(0.02) and np.isnan(e[2])


def test_halo_clean_treats_a_missing_band_as_not_clean():
    assert RJ.halo_clean([0, 1, 32, 33, -1]).tolist() == [True, True, False, False, False]


def _three_band(nrow=9):
    """Matched stars, each failing exactly one selection (row 0 passes all).

    ``l`` is the row number, so a test can name the rows a diagram kept.
    """
    z = np.zeros(nrow)
    jwst = {'mag_F212N': z + 15.0, 'mag_F480M': z + 13.5,
            'emag_F212N': z + 0.01, 'emag_F480M': z + 0.01,
            'qflag_F212N': np.zeros(nrow, int), 'qflag_F480M': np.zeros(nrow, int),
            'l': np.arange(nrow, dtype=float), 'b': z - 0.01}
    roman = {'F184_mag': z + 18.0, 'F184_mag_rms': z + 0.02,
             'F184_n_det': np.full(nrow, 4), 'F184_n_sat': np.zeros(nrow, int)}
    jwst['qflag_F480M'][1] = 32           # halo candidate in F480M
    jwst['emag_F212N'][2] = 0.2           # low S/N in F212N
    roman['F184_n_sat'][3] = 1            # F184 saturated in one exposure
    roman['F184_n_det'][4] = 1            # F184 single detection
    jwst['mag_F480M'][5] = np.nan         # no F480M
    jwst['qflag_F212N'][6] = 32 | 1       # halo candidate in F212N
    roman['F184_mag_rms'][7] = 0.2        # low S/N in F184: 0.2 / sqrt(4) = 0.1
    jwst['emag_F480M'][8] = 0.2           # low S/N in F480M
    idx = np.arange(nrow)
    return jwst, roman, idx


def _rows(sample):
    return sorted(int(v) for v in sample[2])


def test_each_selection_removes_only_its_own_failure():
    jwst, roman, idx = _three_band()
    s, notes = RJ.diagram_samples(jwst, roman, idx, idx, snr_max_err=0.05)
    assert _rows(s['ccd']) == [0]
    # S/N and F184 cuts belong to the CCD alone; halo flags and missing bands
    # remove a row from every diagram that uses that band.
    assert _rows(s['cmd480']) == [0, 2, 3, 4, 7, 8]
    assert _rows(s['cmd212']) == [0, 1, 2, 3, 5, 7, 8]
    assert set(notes) == {'cmd480', 'ccd', 'cmd212'}


def test_cmd_values_are_the_named_colours_and_magnitudes():
    jwst, roman, idx = _three_band()
    s, _ = RJ.diagram_samples(jwst, roman, idx, idx, snr_max_err=0.05)
    x, y, _, _ = s['cmd480']
    assert np.allclose(x, 15.0 - 13.5) and np.allclose(y, 13.5)
    x, y, _, _ = s['cmd212']
    assert np.allclose(x, 18.0 - RJ.ROMAN_AB_MINUS_VEGA['F184'] - 15.0)
    assert np.allclose(y, 15.0)


def test_the_cmd212_note_reports_the_saturated_bright_share():
    jwst, roman, idx = _three_band()
    jwst['mag_F212N'][:4] = 10.0           # rows 0-3 bright; row 3 saturated F184
    jwst['mag_F212N'][6] = 10.0            # bright but F212N halo: not in cmd212
    roman['F184_n_sat'][6] = 1             # ... so its saturation must not count
    _, notes = RJ.diagram_samples(jwst, roman, idx, idx, snr_max_err=0.05)
    assert '25% of the rows brighter than F212N = 11' in notes['cmd212']
    assert 'color-color diagram drops them' in notes['cmd212']
    jwst['mag_F212N'][:] = 15.0            # no bright rows: no percentage
    _, notes = RJ.diagram_samples(jwst, roman, idx, idx, snr_max_err=0.05)
    assert '%' not in notes['cmd212'] and 'kept here;' in notes['cmd212']


def test_f184_is_converted_to_vega():
    jwst, roman, idx = _three_band()
    s, _ = RJ.diagram_samples(jwst, roman, idx, idx, snr_max_err=0.05)
    assert s['ccd'][0][0] == pytest.approx(18.0 - RJ.ROMAN_AB_MINUS_VEGA['F184'] - 15.0)
    assert s['ccd'][1][0] == pytest.approx(1.5)


def test_diagram_axes_follow_the_request():
    """"A vs B" is A on x, as the request spells it for the first diagram."""
    ids = [d[0] for d in RJ.DIAGRAMS]
    assert ids == ['cmd480', 'ccd', 'cmd212']
    d = {x[0]: x for x in RJ.DIAGRAMS}
    assert d['cmd480'][2].startswith('F212N − F480M') and d['cmd480'][3].startswith('F480M')
    assert d['ccd'][2].startswith('F184 − F212N') and d['ccd'][3].startswith('F212N − F480M')
    assert d['cmd212'][2].startswith('F184 − F212N') and d['cmd212'][3].startswith('F212N')
    assert d['cmd480'][4] and d['cmd212'][4] and not d['ccd'][4]


# ---- page -----------------------------------------------------------------------
def _index(**over):
    data = {
        'built': '2026-12-23 20:00 UTC', 'cell_deg': SIZE, 'cell_arcmin': 2.0,
        'centre': [266.4, -28.9], 'fov': 1.2,
        'diagrams': [{'id': d[0], 'label': d[1], 'x': d[2], 'y': d[3], 'invert_y': d[4],
                      'file': f'cmd_ccd_explorer_{d[0]}.json', 'n': 10,
                      'extent': [0, 1, 0, 1], 'note': 'note ' + d[0], 'redvec': [0.5, 0.5]}
                     for d in RJ.DIAGRAMS],
        'cells': [], 'match': {'radius_mas': 80, 'dmag_gate': 0.5, 'n_kept': 1000,
                               'f213_minus_f212n_vega_median': -0.1,
                               'chance': {'shift_arcsec': 3.0, 'n_gated': 10}},
        'reddening': {'law': 'CT06_MWGC (dust_extinction)', 'A_F184/A_F212N': 1.25,
                      'A_F480M/A_F212N': 0.42},
        'inputs': {'roman_ab_minus_vega': RJ.ROMAN_AB_MINUS_VEGA},
        'min_stars': 50, 'max_err': 0.05,
    }
    data.update(over)
    return data


def test_the_page_offers_all_three_diagrams_in_a_menu():
    page = cmdccdview.render(_index())
    opts = re.findall(r"<option value='([^']+)'>", page)
    assert opts == ['cmd480', 'ccd', 'cmd212']
    assert "<select id=diagram" in page


def test_c_cycles_and_is_not_stolen_from_text_inputs_or_copy():
    page = cmdccdview.render(_index())
    assert "ev.key === 'c'" in page
    assert 'ev.ctrlKey || ev.metaKey' in page
    assert "tag === 'INPUT'" in page and 'isContentEditable' in page
    # capture phase, so Aladin's own key handling does not see it first
    assert re.search(r"addEventListener\('keydown', function \(ev\) \{.*?\}, true\);",
                     page, re.S)


def test_the_page_points_at_its_data_and_states_the_chance_rate():
    page = cmdccdview.render(_index(), 'idx.json')
    assert '"idx.json"' in page
    assert '1.0% of the pairs are chance matches' in page
    assert 'CT06_MWGC' in page and 'Fritz' not in page


def test_the_page_says_it_is_not_a_release():
    page = cmdccdview.render(_index())
    assert 'Quicklook, not a release' in page
    assert 'not yet public' in page


def test_the_background_is_roman_f184_with_the_jwst_layers_off():
    page = cmdccdview.render(_index())
    url, name = cmdccdview.BACKGROUND_HIPS
    assert 'Roman_GC_F184_hips' in url and name == 'Roman F184'
    m = re.search(r'^const BACKGROUND = (\{.*\});$', page, re.M)
    assert m and json.loads(m.group(1)) == {'url': url, 'name': name}
    # the background is set once the viewer exists, and set as an A.HiPS
    # object (a bare URL is silently ignored by some Aladin Lite v3 builds)
    boot = page[page.index('A.init.then'):]
    assert boot.index('setBackground();') < boot.index('HIPS.forEach')
    assert 'aladin.setBaseImageLayer(h)' in page
    assert 'A.HiPS(BACKGROUND.url' in page
    # the JWST layers cover every cell, so they load switched off; without
    # this the Roman background would never be seen
    loop = boot[boot.index('HIPS.forEach'):boot.index('var gridOv')]
    assert 'aladin.setOverlayImageLayer(h, L.id);' in loop
    assert loop.index('setOverlayImageLayer') < loop.index('h.setOpacity(0);')
    assert 'Roman F184, the program 1054 level-3 mosaic' in page


_SET_BACKGROUND_HARNESS = r"""
const fs = require('fs'), vm = require('vm');
const [srcFile, mode] = [process.argv[2], process.argv[3]];
const calls = {base: [], warn: []};
const aladin = {setBaseImageLayer(h) {
  if (mode === 'throw') { throw new Error('survey refused'); }
  calls.base.push(h);
}};
const A = {HiPS: (url, opts) => ({url, name: opts.name, imgFormat: opts.imgFormat})};
const sandbox = {A, aladin, console: {warn: m => calls.warn.push(String(m))}};
vm.createContext(sandbox);
vm.runInContext(fs.readFileSync(srcFile, 'utf8') + '\nsetBackground();', sandbox);
process.stdout.write(JSON.stringify(calls));
"""


@pytest.mark.skipif(shutil.which('node') is None, reason='node not installed')
@pytest.mark.parametrize('mode', ['ok', 'throw'])
def test_set_background_loads_f184_and_keeps_vvv_if_it_fails(mode, tmp_path):
    """The page's own setBackground, run under node: it hands Aladin an
    A.HiPS for the F184 layer; if Aladin refuses it, the error is caught (the
    rest of boot -- overlays, grid, mouse handlers -- still runs) and the
    warning names the VVV survey that stays up."""
    page = cmdccdview.render(_index())
    consts = re.findall(r'^const (?:BACKGROUND|BASE_SURVEY) = .*;$', page, re.M)
    assert len(consts) == 2
    fn = re.search(r'^function setBackground\(\) \{.*?^\}$', page, re.M | re.S)
    assert fn
    src = tmp_path / 'set_background.js'
    src.write_text('\n'.join(consts + [fn.group(0)]))
    js = tmp_path / 'harness.js'
    js.write_text(_SET_BACKGROUND_HARNESS)
    res = subprocess.run(['node', str(js), str(src), mode],
                         capture_output=True, text=True, timeout=60)
    assert res.returncode == 0, res.stderr
    calls = json.loads(res.stdout)
    url, name = cmdccdview.BACKGROUND_HIPS
    if mode == 'ok':
        assert calls['base'] == [{'url': url, 'name': name, 'imgFormat': 'png'}]
        assert calls['warn'] == []
    else:
        assert calls['base'] == []
        assert len(calls['warn']) == 1
        assert name in calls['warn'][0]
        assert cmdccdview.BASE_SURVEY in calls['warn'][0]


def test_the_colour_axis_of_the_ccd_is_not_inverted():
    """A colour-colour diagram runs redder-upward; only magnitude axes flip."""
    assert re.search(r'inv \? b\.y \+ v \* b\.h : b\.y \+ \(1 - v\) \* b\.h',
                     cmdccdview._SCRIPT)


# ---- end to end ------------------------------------------------------------------
def _write_inputs(tmp_path, rng):
    """A 6' x 6' field around (l, b) = (0.01, -0.02) in both catalogs."""
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy.table import Table, vstack
    import astropy.units as u
    import pandas as pd
    n = 6000
    l = 0.01 + rng.uniform(-0.05, 0.05, n)
    b = -0.02 + rng.uniform(-0.05, 0.05, n)
    c = SkyCoord(l=l * u.deg, b=b * u.deg, frame='galactic').icrs
    f212 = rng.uniform(12, 20, n)
    f480 = f212 - rng.uniform(0.5, 2.5, n)
    t = Table({'ra': c.ra.deg, 'dec': c.dec.deg, 'primary': np.ones(n, bool),
               'mag_F212N': f212, 'emag_F212N': np.full(n, 0.01),
               'qflag_F212N': np.zeros(n, np.int16),
               'mag_F480M': f480, 'emag_F480M': np.full(n, 0.02),
               'qflag_F480M': np.zeros(n, np.int16)})
    # Secondary rows (duplicates from overlapping tiles) spread over the box:
    # the builder must drop them, and the per-cell recount would see them.
    dup = t[rng.choice(n, N_SECONDARY, replace=False)]
    dup['ra'] += rng.normal(0, 2e-4, len(dup))
    dup['dec'] += rng.normal(0, 2e-4, len(dup))
    dup['primary'] = False
    t = vstack([t, dup])
    jpath = tmp_path / 'joint.fits'
    t.write(jpath)
    rdir = tmp_path / 'roman'
    (rdir / 'tiles').mkdir(parents=True)
    df = pd.DataFrame({'ra': c.ra.deg, 'dec': c.dec.deg, 'l': l % 360, 'b': b,
                       'nfilt': np.full(n, 2),
                       'F184_mag': f212 + 1.2 + RJ.ROMAN_AB_MINUS_VEGA['F184'],
                       'F184_mag_rms': np.full(n, 0.02), 'F184_n_det': np.full(n, 4),
                       'F184_n_sat': np.zeros(n, int),
                       'F213_mag': f212 - 0.1 + RJ.ROMAN_AB_MINUS_VEGA['F213'],
                       'F213_n_det': np.full(n, 4)})
    df.to_parquet(rdir / 'tiles' / 't000.parquet')
    pd.DataFrame({'file': ['t000.parquet'], 'n': [n],
                  'l_min': [float(np.min(l % 360))], 'l_max': [float(np.max(l % 360))],
                  'b_min': [float(b.min())], 'b_max': [float(b.max())]}
                 ).to_csv(rdir / 'tiles.csv', index=False)
    return jpath, rdir, n


MIN_STARS = 10
N_SECONDARY = 300


def _builder():
    sys.path.insert(0, str(REPO / 'scripts' / 'quicklook'))
    try:
        import build_cmd_ccd_explorer as B
    finally:
        sys.path.pop(0)
    return B


@pytest.fixture(scope='module')
def built(tmp_path_factory):
    """One synthetic end-to-end build, shared by the tests that read it."""
    pytest.importorskip('pyarrow')
    B = _builder()
    tmp_path = tmp_path_factory.mktemp('cmdccd_build')
    rng = np.random.default_rng(6)
    jpath, rdir, n = _write_inputs(tmp_path, rng)
    out = tmp_path / 'site'
    rc = B.main(['--jwst1pass', str(jpath), '--roman', str(rdir), '--out', str(out),
                 '--cache', str(tmp_path / 'cache'), '--min-stars', str(MIN_STARS)])
    assert rc == 0
    return {'tmp': tmp_path, 'jpath': jpath, 'rdir': rdir, 'out': out, 'n': n}


def test_build_end_to_end(built):
    tmp_path, out, n = built['tmp'], built['out'], built['n']
    idx = json.loads((out / cmdccdview.DATA_FILE).read_text())
    assert [d['id'] for d in idx['diagrams']] == ['cmd480', 'ccd', 'cmd212']
    assert idx['match']['n_kept'] > 0.95 * n
    assert idx['match']['f213_minus_f212n_vega_median'] == pytest.approx(-0.1, abs=1e-6)
    # 6' x 6' box offset from the grid -> a 4 x 4 block of 2' cells
    assert 9 <= len(idx['cells']) <= 16
    for d in idx['diagrams']:
        m = json.loads((out / d['file']).read_text())
        assert m['id'] == d['id']
        assert len(m['all']['h']) % 3 == 0
        total = sum(sum(c['h'][2::3]) for c in m['cells'].values())
        assert total <= m['all']['n']
        assert set(m['cells']) <= {c['k'] for c in idx['cells']}
    page = (out / cmdccdview.PAGE_FILE).read_text()
    assert cmdccdview.DATA_FILE in page
    assert len(list((tmp_path / 'cache').glob('*.npz'))) == 2


def test_build_per_cell_counts_match_a_recount_of_the_input(built):
    """Every input row passes the cmd480 selection and sits inside its
    extent, so each cell's cmd480 count is a plain count of input positions;
    the cell list is exactly the cells holding MIN_STARS or more."""
    from astropy.table import Table
    t = Table.read(built['jpath'])
    assert (~t['primary']).sum() == N_SECONDARY
    t = t[t['primary']]
    l, b = RJ.galactic(np.asarray(t['ra']), np.asarray(t['dec']))
    ci, cj = RJ.cell_index(l, b, SIZE)
    keys, counts = np.unique(np.stack([ci, cj], 1), axis=0, return_counts=True)
    expect = {f'{i},{j}': int(c) for (i, j), c in zip(keys, counts)}
    out = built['out']
    idx = json.loads((out / cmdccdview.DATA_FILE).read_text())
    assert {c['k'] for c in idx['cells']} == {k for k, c in expect.items()
                                               if c >= MIN_STARS}
    maps = {d['id']: json.loads((out / d['file']).read_text()) for d in idx['diagrams']}
    for c in idx['cells']:
        assert c['n']['cmd480'] == expect[c['k']]
        for did, m in maps.items():
            n = c['n'].get(did, 0)
            assert n <= c['n']['cmd480']
            hexes = m['cells'].get(c['k'])
            assert (sum(hexes['h'][2::3]) if hexes else 0) == n


def test_reddening_vectors_point_redward():
    """Per mag of A(F212N), CT06_MWGC: redder colors and fainter magnitudes."""
    vec, ratios = _builder().reddening_per_mag()
    assert ratios['A_F184/A_F212N'] == pytest.approx(1.256, abs=0.005)
    assert ratios['A_F480M/A_F212N'] == pytest.approx(0.424, abs=0.005)
    assert vec['cmd480'] == pytest.approx([0.576, 0.424], abs=0.005)
    assert vec['ccd'] == pytest.approx([0.256, 0.576], abs=0.005)
    assert vec['cmd212'] == pytest.approx([0.256, 1.0], abs=0.005)


def test_build_takes_an_extent_override(built, tmp_path):
    B = _builder()
    out = tmp_path / 'site'
    rc = B.main(['--jwst1pass', str(built['jpath']), '--roman', str(built['rdir']),
                 '--out', str(out), '--cache', str(built['tmp'] / 'cache'),
                 '--min-stars', str(MIN_STARS), '--extent', 'cmd212=0,2,11,19.5'])
    assert rc == 0
    idx = json.loads((out / cmdccdview.DATA_FILE).read_text())
    ext = {d['id']: d['extent'] for d in idx['diagrams']}
    assert ext['cmd212'] == [0, 2, 11, 19.5]
    assert ext['cmd480'] == list(B.DEFAULT_EXTENTS['cmd480'])
    grid = json.loads((out / 'cmd_ccd_explorer_cmd212.json').read_text())['grid']
    assert grid != json.loads((built['out'] / 'cmd_ccd_explorer_cmd212.json')
                              .read_text())['grid']
    with pytest.raises(SystemExit):
        B.main(['--jwst1pass', str(built['jpath']), '--roman', str(built['rdir']),
                '--out', str(out), '--extent', 'nosuch=0,1,0,1'])


_NODE_HARNESS = r"""
const fs = require('fs'), vm = require('vm'), path = require('path');
const [outDir, cellA, cellB] = [process.argv[2], JSON.parse(process.argv[3]),
                                JSON.parse(process.argv[4])];
const html = fs.readFileSync(path.join(outDir, 'cmd_ccd_explorer.html'), 'utf8');
const script = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)]
  .map(m => m[1]).find(s => s.includes('DATA_URL'));
function element(id) {
  return {id, value: '', textContent: '', checked: true, width: 520, height: 420,
          handlers: {}, addEventListener(t, f) { this.handlers[t] = f; },
          getContext() { return ctx; },
          getBoundingClientRect() { return {left: 0, top: 0, width: 400, height: 400}; }};
}
const ctx = new Proxy({}, {get: () => () => ({width: 10}), set: () => true});
const els = {};
const document = {getElementById: id => (els[id] = els[id] || element(id))};
const win = {handlers: {}, addEventListener(t, f) { win.handlers[t] = f; }};
let world = null;                      // what the stub sky returns for any pixel
// setBaseImageLayer and the layers' setOpacity are not used by this page yet;
// they are here so a page that sets a base layer or dims an overlay at boot
// (#1495) does not throw before the key handler is registered.
const aladinStub = {pix2world: () => world, setOverlayImageLayer() {}, addOverlay() {},
                    removeOverlay() {}, gotoRaDec() {}, setFoV() {},
                    setBaseImageLayer() {}};
const overlay = () => ({add() {}, removeAll() {}});
const A = {init: Promise.resolve(), aladin: () => aladinStub, graphicOverlay: overlay,
           polygon: () => ({}), HiPS: () => ({setOpacity() {}})};
function fetch(url) {
  const body = fs.readFileSync(path.join(outDir, url), 'utf8');
  return Promise.resolve({ok: true, json: () => Promise.resolve(JSON.parse(body))});
}
const sandbox = {document, window: win, A, fetch, console, Promise, Math, JSON, Object,
                 isFinite, setTimeout};
vm.createContext(sandbox);
vm.runInContext(script, sandbox);
const settle = () => new Promise(r => setTimeout(r, 20));
const key = (k, extra) => win.handlers.keydown(Object.assign(
  {key: k, target: {tagName: 'DIV'}, preventDefault() {}, stopPropagation() {}}, extra || {}));
const state = () => ({current: sandbox.current, sel: els.diagram.value,
                      hovered: sandbox.hovered && sandbox.hovered.k,
                      pinned: sandbox.pinned && sandbox.pinned.k,
                      label: els.cmdlabel.textContent});
(async () => {
  for (let i = 0; i < 5; i++) await settle();
  const log = {start: state()};
  key('c'); log.c1 = state(); key('c'); log.c2 = state(); key('c'); log.c3 = state();
  key('C'); log.back = state();
  key('c', {target: {tagName: 'INPUT', type: 'text'}}); log.input = state();
  key('c', {target: {tagName: 'TEXTAREA'}}); log.textarea = state();
  key('c', {ctrlKey: true}); log.ctrl = state();
  key('c', {target: {tagName: 'INPUT', type: 'checkbox'}}); log.checkbox = state();
  const sky = els.sky.handlers;
  world = cellA.icrs; sky.mousemove({clientX: 1, clientY: 1}); log.hoverA = state();
  sky.click({clientX: 1, clientY: 1}); log.pinA = state();
  world = cellB.icrs; sky.mousemove({clientX: 2, clientY: 2}); log.hoverB = state();
  key('c'); log.cycleOnB = state();
  sky.mouseleave(); log.left = state();
  key('Escape'); log.esc = state();
  world = cellA.icrs; sky.click({clientX: 1, clientY: 1}); sky.click({clientX: 1, clientY: 1});
  log.toggled = state();
  world = [0, 89.9]; sky.mousemove({clientX: 3, clientY: 3}); log.offgrid = state();
  process.stdout.write(JSON.stringify(log));
})();
"""


@pytest.mark.skipif(shutil.which('node') is None, reason='node not installed')
def test_the_page_script_cycles_hovers_and_pins_on_a_real_build(built, tmp_path):
    """The page's own script, run under node against the synthetic build,
    with the sky viewer and the DOM stubbed: `c` wraps both ways and is left
    alone in text fields and with a modifier, a hovered cell beats the pinned
    one and survives a diagram change, Escape and a second click unpin."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    idx = json.loads((built['out'] / cmdccdview.DATA_FILE).read_text())
    cells = sorted(idx['cells'], key=lambda c: -c['n']['cmd480'])[:2]
    arg = []
    for c in cells:
        ic = SkyCoord(l=c['l'] * u.deg, b=c['b'] * u.deg, frame='galactic').icrs
        arg.append(json.dumps({'k': c['k'], 'icrs': [float(ic.ra.deg), float(ic.dec.deg)]}))
    js = tmp_path / 'harness.js'
    js.write_text(_NODE_HARNESS)
    res = subprocess.run(['node', str(js), str(built['out'])] + arg,
                         capture_output=True, text=True, timeout=60)
    assert res.returncode == 0, res.stderr
    log = json.loads(res.stdout)
    ka, kb = cells[0]['k'], cells[1]['k']
    assert (log['start']['current'], log['start']['sel']) == (0, 'cmd480')
    assert log['start']['label'].startswith('Whole footprint')
    assert [log[s]['sel'] for s in ('c1', 'c2', 'c3', 'back')] == \
        ['ccd', 'cmd212', 'cmd480', 'cmd212']
    for s in ('input', 'textarea', 'ctrl'):
        assert log[s]['current'] == log['back']['current'], s
    assert log['checkbox']['sel'] == 'cmd480'        # a checkbox is not a text field
    assert (log['hoverA']['hovered'], log['hoverA']['pinned']) == (ka, None)
    assert log['pinA']['pinned'] == ka and log['pinA']['label'].endswith('— pinned')
    assert (log['hoverB']['hovered'], log['hoverB']['pinned']) == (kb, ka)
    assert not log['hoverB']['label'].endswith('— pinned')   # hover wins the label
    assert log['cycleOnB']['sel'] == 'ccd' and log['cycleOnB']['hovered'] == kb
    assert log['left']['hovered'] is None and log['left']['label'].endswith('— pinned')
    assert log['esc']['pinned'] is None and log['esc']['label'].startswith('Whole footprint')
    assert log['toggled']['pinned'] is None
    assert log['offgrid']['hovered'] is None


_BOOT_HARNESS = r"""
const fs = require('fs'), vm = require('vm'), path = require('path');
const outDir = process.argv[2];
const html = fs.readFileSync(path.join(outDir, 'cmd_ccd_explorer.html'), 'utf8');
const script = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)]
  .map(m => m[1]).find(s => s.includes('DATA_URL'));
function element(id) {
  return {id, value: '', textContent: '', checked: true, width: 520, height: 420,
          handlers: {}, addEventListener(t, f) { this.handlers[t] = f; },
          getContext() { return ctx; },
          getBoundingClientRect() { return {left: 0, top: 0, width: 400, height: 400}; }};
}
const ctx = new Proxy({}, {get: () => () => ({width: 10}), set: () => true});
const els = {};
const document = {getElementById: id => (els[id] = els[id] || element(id))};
const win = {handlers: {}, addEventListener(t, f) { win.handlers[t] = f; }};
// Everything the page asks of the sky viewer, in order.
const calls = [], layers = [];
function hips(url, opts) {
  const L = {url, opts, opacity: [], setOpacity(o) { this.opacity.push(o); }};
  layers.push(L);
  return L;
}
const aladinStub = {
  pix2world: () => null, removeOverlay() {}, gotoRaDec() {}, setFoV() {},
  addOverlay() { calls.push({call: 'addOverlay'}); },
  setBaseImageLayer(h) { calls.push({call: 'setBaseImageLayer', layer: layers.indexOf(h)}); },
  setOverlayImageLayer(h, id) {
    calls.push({call: 'setOverlayImageLayer', layer: layers.indexOf(h), id});
  }};
const A = {init: Promise.resolve(),
           aladin(div, opts) { calls.push({call: 'aladin', div, opts}); return aladinStub; },
           graphicOverlay: () => ({add() {}, removeAll() {}}), polygon: () => ({}),
           HiPS: hips};
function fetch(url) {
  const body = fs.readFileSync(path.join(outDir, url), 'utf8');
  return Promise.resolve({ok: true, json: () => Promise.resolve(JSON.parse(body))});
}
const warnings = [];
const sandbox = {document, window: win, A, fetch, Promise, Math, JSON, Object, isFinite,
                 setTimeout, console: {log() {}, warn(m) { warnings.push(String(m)); },
                                       error(m) { warnings.push(String(m)); }}};
vm.createContext(sandbox);
vm.runInContext(script, sandbox);
(async () => {
  for (let i = 0; i < 5; i++) await new Promise(r => setTimeout(r, 20));
  const out = {calls, warnings,
               layers: layers.map(L => ({url: L.url, opts: L.opts, opacity: L.opacity}))};
  process.stdout.write(JSON.stringify(out));
})();
"""


@pytest.mark.skipif(shutil.which('node') is None, reason='node not installed')
def test_the_page_boots_on_roman_f184_over_vvv_with_the_jwst_layers_off(built, tmp_path):
    """The page's own boot, run under node against the synthetic build with
    the sky viewer recorded: the viewer is created on the VVV survey (the
    fallback), the Roman F184 layer then replaces it as the base and is
    never dimmed, and every JWST layer is attached as an overlay and set to
    opacity 0 -- the state a visitor sees before touching the layer list."""
    js = tmp_path / 'boot.js'
    js.write_text(_BOOT_HARNESS)
    res = subprocess.run(['node', str(js), str(built['out'])],
                         capture_output=True, text=True, timeout=60)
    assert res.returncode == 0, res.stderr
    rec = json.loads(res.stdout)
    assert rec['warnings'] == []
    calls, layers = rec['calls'], rec['layers']

    made = [c for c in calls if c['call'] == 'aladin']
    assert len(made) == 1
    assert made[0]['div'] == '#sky'
    assert made[0]['opts']['survey'] == cmdccdview.BASE_SURVEY
    assert made[0]['opts']['cooFrame'] == 'galactic'

    base = [c for c in calls if c['call'] == 'setBaseImageLayer']
    assert len(base) == 1
    b = layers[base[0]['layer']]
    assert b['url'] == cmdccdview.BACKGROUND_HIPS[0]
    assert b['opts']['name'] == cmdccdview.BACKGROUND_HIPS[1]
    assert b['opts']['imgFormat'] == 'png'
    assert b['opacity'] == []                       # the background is never dimmed

    over = [c for c in calls if c['call'] == 'setOverlayImageLayer']
    assert [c['id'] for c in over] == [i for i, _, _ in cmdccdview.HIPS_LAYERS]
    for c, (_, url, name) in zip(over, cmdccdview.HIPS_LAYERS):
        L = layers[c['layer']]
        assert (L['url'], L['opts']['name']) == (url, name)
        assert L['opts']['imgFormat'] == 'png', name
        assert L['opacity'] and L['opacity'][-1] == 0, name

    # Base first, overlays after: the viewer exists before either, and no
    # overlay is attached while VVV is still the base.
    order = [c['call'] for c in calls]
    assert order.index('aladin') < order.index('setBaseImageLayer') \
        < order.index('setOverlayImageLayer')
    assert len(layers) == 1 + len(cmdccdview.HIPS_LAYERS)    # no stray HiPS objects
