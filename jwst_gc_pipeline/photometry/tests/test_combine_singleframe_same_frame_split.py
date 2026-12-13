"""``MERGE_SAME_FRAME_SPLIT``: two rows of one frame near one base row stay two stars.

Loop 1 of ``combine_singleframe`` seeds the base catalog in frame order, and a
row within ``min_offset`` of a base row never starts one.  When a later frame
holds two rows within ``min_offset`` of the same base row, Phase 1 gives the
base row to the nearer row and drops the other (see ``merge_same_frame_split``).

The rule is off unless the variable is 1.  Rows are placed east of one point so
the separations below are the offsets themselves.  F212N has a PSF FWHM of
0.072", so the split-row radius is 0.054" and ``min_offset`` 0.1".
"""
import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord

from jwst_gc_pipeline.photometry import merge_same_frame_split as MSFS
from jwst_gc_pipeline.photometry.tests.test_combine_singleframe_pair_rescue import (
    COSD, DEC0, PAIR_BRIGHT_X, PAIR_FAINT_X, RA0, _combine, _flux_col, _frame,
    _pair_frames, _rows_near_origin)

SWITCH, FLOOR = 'MERGE_SAME_FRAME_SPLIT', 'MERGE_SAME_FRAME_SPLIT_FLUX_MIN'
NMIN = 'MERGE_SAME_FRAME_SPLIT_NMATCH_MIN'
RATIO = 'MERGE_PAIR_RESCUE_RATIO'


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    for name in (SWITCH, FLOOR, NMIN, RATIO, 'MERGE_PAIR_RESCUE_FLUX_MIN',
                 'MERGE_DEDUP_OFFSET_ARCSEC', 'MERGE_DEDUP_FWHM_FRAC'):
        monkeypatch.delenv(name, raising=False)


@pytest.mark.parametrize('dao', [True, False])
def test_the_split_keeps_the_second_star(tmp_path, monkeypatch, dao):
    monkeypatch.setenv(SWITCH, '1')
    out = _combine(_pair_frames(tmp_path, dao=dao))
    rows = _rows_near_origin(out)
    assert len(rows) == 2
    faint, bright = rows
    assert faint['nmatch'] == 5
    assert faint[_flux_col(dao)] == pytest.approx(200.0, rel=0.02)
    assert bright['nmatch'] == 4
    assert bright[_flux_col(dao)] == pytest.approx(15000.0, rel=1e-3)
    expect = SkyCoord((RA0 + np.mean(PAIR_BRIGHT_X) / 3600.0 / COSD) * u.deg, DEC0 * u.deg)
    assert bright['skycoord_avg'].separation(expect).to_value(u.mas) < 1.0
    assert out.meta['FRAMESPL'] == 1
    assert len(out) == 3


@pytest.mark.parametrize('bright', [400.0, 600.0, 15000.0])
def test_the_flux_ratio_does_not_enter(tmp_path, monkeypatch, bright):
    """A pair that the pair rescue at a ratio of 3 keeps only when the second
    row is bright enough: the split keeps it at every ratio."""
    monkeypatch.setenv(RATIO, '3')
    rescue_only = _combine(_pair_frames(tmp_path, bright=bright))
    assert len(_rows_near_origin(rescue_only)) == (2 if bright >= 600.0 else 1)
    monkeypatch.setenv(SWITCH, '1')
    out = _combine(_pair_frames(tmp_path, bright=bright))
    assert len(_rows_near_origin(out)) == 2
    assert out.meta['PAIRRESC'] + out.meta['FRAMESPL'] == 1


def test_the_fainter_second_row_also_splits(tmp_path, monkeypatch):
    """The bright star seeded the base row and the frame's other row is the
    faint one: the faint row keeps its own row."""
    frames = [_frame(tmp_path, 0, [(0.0, 15000.0, 40.0)])]
    for k, x in enumerate(PAIR_BRIGHT_X):
        frames.append(_frame(tmp_path, k + 1, [(PAIR_FAINT_X[k + 1], 15000.0, 40.0),
                                               (x, 200.0, 5.0)]))
    monkeypatch.setenv(SWITCH, '1')
    bright, faint = _rows_near_origin(_combine(frames))
    assert (bright['nmatch'], faint['nmatch']) == (5, 4)
    assert faint['flux_fit_avg'] == pytest.approx(200.0, rel=1e-3)


def test_split_is_logged(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv(SWITCH, '1')
    monkeypatch.setenv(FLOOR, '100')
    _combine(_pair_frames(tmp_path))
    assert "same-frame split (flux >= 100): 1 base row(s)" in capsys.readouterr().out


@pytest.mark.parametrize('off_value', [None, '', '  ', '0'])
def test_off_is_the_default_merge(tmp_path, monkeypatch, off_value):
    default = _combine(_pair_frames(tmp_path))
    if off_value is not None:
        monkeypatch.setenv(SWITCH, off_value)
        monkeypatch.setenv(FLOOR, 'not read while the split is off')
        monkeypatch.setenv(NMIN, 'not read either')
    out = _combine(_pair_frames(tmp_path))
    assert 'FRAMESPL' not in out.meta
    assert out.colnames == default.colnames
    for name in default.colnames:
        if name == 'skycoord_avg':
            assert np.array_equal(out[name].ra.deg, default[name].ra.deg)
            assert np.array_equal(out[name].dec.deg, default[name].dec.deg)
        else:
            assert np.array_equal(np.asarray(out[name]), np.asarray(default[name]),
                                  equal_nan=True), name


def test_rows_away_from_the_pair_are_unchanged(tmp_path, monkeypatch):
    default = _combine(_pair_frames(tmp_path))
    monkeypatch.setenv(SWITCH, '1')
    out = _combine(_pair_frames(tmp_path))
    origin = SkyCoord(RA0 * u.deg, DEC0 * u.deg)
    far_d = default[default['skycoord_avg'].separation(origin).arcsec > 5]
    far_o = out[out['skycoord_avg'].separation(origin).arcsec > 5]
    assert len(far_d) == len(far_o) == 1
    assert far_o['flux_fit_avg'][0] == far_d['flux_fit_avg'][0]
    assert far_o['nmatch'][0] == far_d['nmatch'][0] == 5
    faint_d = _rows_near_origin(default)[0]
    faint_o = _rows_near_origin(out)[0]
    assert faint_o['flux_fit_avg'] == faint_d['flux_fit_avg']
    assert faint_o['nmatch'] == faint_d['nmatch']


def test_a_frame_with_one_row_near_the_base_row_starts_nothing(tmp_path, monkeypatch):
    """The second star alone in a frame is not a same-frame pair."""
    frames = [_frame(tmp_path, 0, [(0.0, 300.0, 5.0)]),
              _frame(tmp_path, 1, [(0.085, 8000.0, 40.0)])]
    monkeypatch.setenv(SWITCH, '1')
    out = _combine(frames)
    assert out.meta['FRAMESPL'] == 0
    assert len(_rows_near_origin(out)) == 1


@pytest.mark.parametrize('bright, bright_x, floor, why', [
    (15000.0, [0.04, 0.041, 0.039, 0.04], None, 'inside the split-row radius (0.054")'),
    (900.0, PAIR_BRIGHT_X, '1000', 'below the flux floor'),
    (-50.0, PAIR_BRIGHT_X, None, 'a negative flux'),
    (np.nan, PAIR_BRIGHT_X, None, 'a NaN flux'),
])
def test_rows_that_do_not_qualify(tmp_path, monkeypatch, bright, bright_x, floor, why):
    monkeypatch.setenv(SWITCH, '1')
    if floor is not None:
        monkeypatch.setenv(FLOOR, floor)
    out = _combine(_pair_frames(tmp_path, bright=bright, bright_x=bright_x))
    assert out.meta['FRAMESPL'] == 0, why
    assert len(_rows_near_origin(out)) == 1


def test_split_rows():
    # base rows 0 and 1; rows 0-2 share base row 0, rows 3-4 share base row 1, row 5 alone
    match = np.array([0, 0, 0, 1, 1, 2])
    sep = u.Quantity([0.08, 0.01, 0.07, 0.03, 0.03, 0.09], u.arcsec)
    flux = np.array([900.0, 100.0, 50.0, 400.0, 400.0, 700.0])
    got = MSFS.split_rows(match, sep, flux, 0.054 * u.arcsec, 0.0)
    # row 1 is nearest to base row 0; rows 0 and 2 split.  Rows 3 and 4 tie:
    # row 3, listed first, is the nearer, and row 4 is inside the radius.
    # Row 5 has its base row to itself.
    assert got.tolist() == [True, False, True, False, False, False]
    got = MSFS.split_rows(match, sep, flux, 0.054 * u.arcsec, 60.0)
    assert got.tolist() == [True, False, False, False, False, False]
    assert MSFS.split_rows(np.array([3]), u.Quantity([0.09], u.arcsec), np.array([10.0]),
                           0.054 * u.arcsec, 0.0).tolist() == [False]
    assert MSFS.split_rows(np.array([], dtype=int), u.Quantity([], u.arcsec), np.array([]),
                           0.054 * u.arcsec, 0.0).tolist() == []


@pytest.mark.parametrize('switch, floor, expect', [
    (None, None, None), ('', 'junk', None), ('0', 'junk', None),
    ('1', None, 0.0), ('1', ' ', 0.0), ('1', '500', 500.0),
])
def test_settings(monkeypatch, switch, floor, expect):
    if switch is not None:
        monkeypatch.setenv(SWITCH, switch)
    if floor is not None:
        monkeypatch.setenv(FLOOR, floor)
    assert MSFS.settings() == expect


@pytest.mark.parametrize('name, value', [
    (SWITCH, '2'), (SWITCH, 'yes'), (FLOOR, 'abc'), (FLOOR, '-1'), (FLOOR, 'nan'), (FLOOR, 'inf'),
])
def test_bad_settings_name_the_variable(monkeypatch, name, value):
    monkeypatch.setenv(SWITCH, '1')
    monkeypatch.setenv(name, value)
    with pytest.raises(ValueError, match=name):
        MSFS.settings()


def test_a_bad_setting_stops_the_merge(tmp_path, monkeypatch):
    monkeypatch.setenv(SWITCH, 'true')
    with pytest.raises(ValueError, match=SWITCH):
        _combine(_pair_frames(tmp_path))


def _assert_same_table(out, ref):
    assert out.colnames == ref.colnames
    for name in ref.colnames:
        if name == 'skycoord_avg':
            assert np.array_equal(out[name].ra.deg, ref[name].ra.deg)
            assert np.array_equal(out[name].dec.deg, ref[name].dec.deg)
        else:
            assert np.array_equal(np.asarray(out[name]), np.asarray(ref[name]), equal_nan=True), name


@pytest.mark.parametrize('nmin, kept', [('', True), ('1', True), ('4', True), ('5', False)])
def test_the_nmatch_floor(tmp_path, monkeypatch, nmin, kept):
    """The second star of the pair is matched in 4 frames: a floor of 4 keeps it,
    a floor of 5 removes it and the merge is the default one."""
    default = _combine(_pair_frames(tmp_path))
    monkeypatch.setenv(SWITCH, '1')
    monkeypatch.setenv(NMIN, nmin)
    out = _combine(_pair_frames(tmp_path))
    assert out.meta['FRAMESPL'] == 1
    if nmin in ('', '1'):
        assert 'FRAMESPD' not in out.meta
    else:
        assert out.meta['FRAMESPD'] == (0 if kept else 1)
    rows = _rows_near_origin(out)
    if kept:
        assert len(rows) == 2
        assert rows['nmatch'].tolist() == [5, 4]
    else:
        _assert_same_table(out, default)


def _one_frame_pair_frames(tmp_path):
    """The second star is in one frame only (frame 2), next to the first star."""
    frames = [_frame(tmp_path, 0, [(PAIR_FAINT_X[0], 200.0, 5.0)])]
    for k in range(1, 5):
        rows = [(PAIR_FAINT_X[k], 200.0, 5.0)]
        if k == 2:
            rows.append((0.085, 1500.0, 30.0))
        frames.append(_frame(tmp_path, k, rows))
    return frames


def test_a_row_started_from_one_frame_is_removed(tmp_path, monkeypatch, capsys):
    default = _combine(_one_frame_pair_frames(tmp_path))
    monkeypatch.setenv(SWITCH, '1')
    kept = _combine(_one_frame_pair_frames(tmp_path))
    assert [r['nmatch'] for r in _rows_near_origin(kept)] == [5, 1]
    monkeypatch.setenv(NMIN, '2')
    capsys.readouterr()
    out = _combine(_one_frame_pair_frames(tmp_path))
    assert (out.meta['FRAMESPL'], out.meta['FRAMESPD']) == (1, 1)
    assert "same-frame split: removed 1 of 1 base row(s) it started, matched in fewer than 2 frames" in capsys.readouterr().out
    _assert_same_table(out, default)


def test_drop_rows():
    stacks = [np.arange(8, dtype=float).reshape(4, 2), -np.arange(8, dtype=float).reshape(4, 2)]
    inds = [np.array([0, 1, 2]), np.array([3, 1]), np.array([], dtype=int)]
    keep = [np.array([True, True, True]), np.array([True, False]), np.array([], dtype=bool)]
    stacks, inds, keep = MSFS.drop_rows(np.array([False, True, False, False]), stacks, inds, keep)
    assert stacks[0].tolist() == [[0.0, 1.0], [4.0, 5.0], [6.0, 7.0]]
    assert stacks[1].tolist() == [[-0.0, -1.0], [-4.0, -5.0], [-6.0, -7.0]]
    assert [i.tolist() for i in inds] == [[0, 0, 1], [2, 0], []]
    assert [k.tolist() for k in keep] == [[True, False, True], [True, False], []]


@pytest.mark.parametrize('value, expect', [(None, 1), ('', 1), (' ', 1), ('1', 1), ('3', 3)])
def test_nmatch_min(monkeypatch, value, expect):
    if value is not None:
        monkeypatch.setenv(NMIN, value)
    assert MSFS.nmatch_min() == expect


@pytest.mark.parametrize('value', ['x', '0', '-2', '1.5'])
def test_a_bad_nmatch_min_names_the_variable(tmp_path, monkeypatch, value):
    monkeypatch.setenv(NMIN, value)
    with pytest.raises(ValueError, match=NMIN):
        MSFS.nmatch_min()
    monkeypatch.setenv(SWITCH, '1')
    with pytest.raises(ValueError, match=NMIN):
        _combine(_pair_frames(tmp_path))
