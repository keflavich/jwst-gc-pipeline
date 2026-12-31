"""The numbers of ``ONE_FRAME_GHOST_VALIDATION`` as measured by
``cmz.one_frame_ghost_shares``.  Synthetic files."""
import json
import os

import numpy as np
import pytest
from astropy.table import Table

from jwst_gc_pipeline.cmz import one_frame_ghost_shares as OGS
from jwst_gc_pipeline.cmz import treasury_joint_catalog as TJC
from jwst_gc_pipeline.cmz.one_frame_ghosts import OneFrameGhostError
from jwst_gc_pipeline.cmz.tests.test_one_frame_ghosts import (
    BANDS, DEC0, DRIFTED, EXPOSURES, ON_EDGE, ROWS, SHIFTS, STAR, VEGA_JY,
    background, sky, write_tile)


def write_tool(path, extra, shift_mas, jwst1pass=False):
    """A catalog of the background stars plus ``extra``: ``(source, flux factor,
    offset in mas, selection)``.  ``selection`` is the ``default`` value, or
    ``(primary, qflag)`` for jwst1pass.  All rows are moved east by ``shift_mas``."""
    good = (True, 0) if jwst1pass else True
    bg = np.unique(np.concatenate([np.column_stack(background(s)) for s in SHIFTS]),
                   axis=0)
    rows = [((x, y, 100.), 1., 0., good) for x, y in bg] + list(extra)
    ra, dec = sky([r[0][0] for r in rows], [r[0][1] for r in rows])
    ra = ra + (shift_mas + np.array([r[2] for r in rows])) / 3.6e6 / np.cos(
        np.radians(DEC0))
    flux = np.array([r[0][2] * r[1] for r in rows]) * 1e-6
    table = Table()
    for band in BANDS:
        name = band.upper() if jwst1pass else band
        table[f'ra_{name}'], table[f'dec_{name}'] = ra, dec
        table[f'flux_{name}' if jwst1pass else f'flux_jy_{name}'] = flux
        if jwst1pass:
            table[f'qflag_{name}'] = [r[3][1] for r in rows]
        else:
            table[f'default_{name}'] = [r[3] for r in rows]
    if jwst1pass:
        table['primary'] = [r[3][0] for r in rows]
    table.write(path)
    return str(path)


def test_the_printed_numbers(tmp_path, capsys):
    """The drifted fit is in one catalog; the edge fit only in rows that must
    not count: not recommended, 1 mag off, or 60 mas away.  In F480M the star is
    saturated, so that row is not tested."""
    pytest.importorskip('pyarrow')
    tile = write_tile(tmp_path, '040', ROWS, EXPOSURES,
                      flags={'is_saturated_f480m': [0]})
    n = len(Table.read(tile))
    peppar = write_tool(tmp_path / 'p.parquet', [(STAR, 1., 0., True),
                                                 (ON_EDGE, 1., 0., False)], 0.)
    crowdphot = write_tool(tmp_path / 'c.parquet', [(ON_EDGE, 2.5, 0., True),
                                                    (ON_EDGE, 1., 60., True)], 30.)
    jwst1pass = write_tool(
        tmp_path / 'j.fits',
        [(DRIFTED, 1., 0., (True, 1)), (ON_EDGE, 1., 0., (True, 32)),
         (ON_EDGE, 1., 0., (True, -1)), (ON_EDGE, 1., 0., (False, 0))],
        -45., jwst1pass=True)
    OGS.main(['--input-dir', str(tmp_path / 'catalogs'), '--obsids', '040',
              '--peppar', peppar, '--crowdphot', crowdphot,
              '--jwst1pass', jwst1pass])
    out = json.loads(capsys.readouterr().out)
    assert out['tiles'] == ['o040']
    assert out['by_mag']['f212n'] == {'14-16': [0, 0], '16-18': [2, 1],
                                      '18-19': [0, 0], '19-20': [0, 0],
                                      '20-21': [0, 0]}
    assert out['listed'] == {'f212n': [n - 1, 1], 'f480m': [n - 2, 0]}
    assert out['not_listed'] == {'f212n': [1, 1], 'f480m': [1, 0]}
    info = out['per_tile']['o040']['f480m']
    assert (info['n_tested'], info['n_unmatched'], info['matched_share']) == (n - 1, 0, 1)
    np.testing.assert_allclose(info['zero_point_jy'], VEGA_JY['f480m'], rtol=1e-6)
    for tool, east in (('peppar', 0), ('crowdphot', -30), ('jwst1pass', 45)):
        np.testing.assert_allclose(info['offset'][tool][:2], [east, 0], atol=2)
        assert info['offset'][tool][2] > 0.99
    assert out['inputs'] == dict(peppar=os.path.realpath(peppar),
                                 crowdphot=os.path.realpath(crowdphot),
                                 jwst1pass=os.path.realpath(jwst1pass),
                                 tables=[os.path.realpath(tile)])


def test_the_constant_has_the_measured_ranges():
    by_mag = TJC.ONE_FRAME_GHOST_VALIDATION['by_mag']
    assert {b: list(v) for b, v in by_mag.items()} == {
        b: [f'{lo}-{hi}' for lo, hi in v] for b, v in OGS.MAG_BINS.items()}


def test_ranges_include_their_lower_limit_only():
    mag = np.array([12.9, 13., 14.9, 15., 18.9, 19.])
    flagged = np.ones(6, dtype=bool)
    listed = np.array([True, True, False, True, False, True])
    out = OGS.summarize([{'f480m': (mag, flagged, listed, {})}])
    assert out['by_mag'] == {'f480m': {'13-15': [2, 1], '15-16': [1, 1],
                                       '16-17': [0, 0], '17-19': [1, 0]}}
    assert (out['listed'], out['not_listed']) == ({'f480m': [2, 2]}, {'f480m': [2, 2]})


def test_two_magnitude_scales_in_one_table_raise(tmp_path):
    table = Table.read(write_tile(tmp_path, '040', ROWS, EXPOSURES))
    rows = np.arange(len(table))
    np.testing.assert_allclose(OGS.zero_point_jy(table, 'f480m', rows),
                               VEGA_JY['f480m'])
    table['mag_vega_f480m'][3] += 0.09
    with pytest.raises(OneFrameGhostError, match='f480m do not share one zero point'):
        OGS.zero_point_jy(table, 'f480m', rows)


def test_a_catalog_without_a_common_offset_raises():
    """Unrelated positions, and the same positions 0.5" away."""
    rng = np.random.default_rng(1504)
    ra, dec, o_ra, o_dec = rng.uniform(0, 100 / 3600, (4, 5000))
    mag = np.full(5000, 15.0)
    with pytest.raises(OneFrameGhostError, match='only .*% of the bright stars'):
        OGS.listed_by(ra, dec, mag, (o_ra, o_dec, mag), 'f480m')
    with pytest.raises(OneFrameGhostError, match='only .*% of the bright stars'):
        OGS.listed_by(ra, dec, mag, (ra, dec + 0.5 / 3600, mag), 'f480m')
    listed, _ = OGS.listed_by(ra, dec, mag, (ra, dec, mag), 'f480m')
    assert listed.all()


@pytest.mark.parametrize('axis', ['ra', 'dec'])
@pytest.mark.parametrize('sign', [-1, 1])
def test_a_catalog_on_another_frame_raises(sign, axis):
    """All stars share one offset, but it is too large for one frame."""
    ra, dec = np.random.default_rng(1504).uniform(0, 100 / 3600, (2, 5000))
    mag = np.full(5000, 15.0)

    def moved(mas):
        deg = sign * mas / 3.6e6
        return (ra + deg, dec, mag) if axis == 'ra' else (ra, dec + deg, mag)

    listed, _ = OGS.listed_by(ra, dec, mag, moved(45), 'f480m')
    assert listed.all()
    with pytest.raises(OneFrameGhostError, match='more than 50 mas'):
        OGS.listed_by(ra, dec, mag, moved(60), 'f480m')
