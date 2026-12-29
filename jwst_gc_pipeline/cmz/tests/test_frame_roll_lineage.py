"""Frame-level roll lineage (``cmz.frame_roll_lineage``) and its use by the
10678 joint-catalog builder.  Synthetic files, same layout as on disk::

    <root>/F212N/pipeline/<frame>.fits            exposure frame
    <root>/F212N/<per-exposure catalog>.fits
    <root>/catalogs/<per-band merged catalog>.fits
    <root>/catalogs/<cross-band tile table>.fits
"""
import datetime
import os
import re

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.cmz import frame_roll_lineage as FRL
from jwst_gc_pipeline.cmz import treasury_joint_catalog as TJC

ARC = 19.27
BANDS = ('f212n', 'f480m')
T0 = 1.76e9


def _stamp(path, when):
    os.utime(path, (when, when))


def _write_frame(path, arc, obs, **cards):
    sci = fits.ImageHDU(data=np.zeros((2, 2), dtype='float32'), name='SCI')
    if arc is not None:
        sci.header['ROLLCORR'] = True
        sci.header['ROLLARC'] = arc
        sci.header['ROLLVIS'] = f'10678-{obs}-001'
        sci.header['ROLLTAB'] = 'sha1:ec97816c306d'
        sci.header['ROLLDATE'] = '2026-10-05T04:55:41Z'
        sci.header['ROLLMODE'] = 'posthoc-visit-pivot'
    for key, value in cards.items():
        sci.header[key] = value
    fits.HDUList([fits.PrimaryHDU(), sci]).writeto(path, overwrite=True)


def _write_exposure_catalog(path, frame, arc):
    table = Table({'x': [1.0]})
    if frame is not None:
        table.meta['FILENAME'] = str(frame)
    if arc is not None:
        table.meta['ROLLCORR'] = True
        table.meta['ROLLARC'] = arc
    table.write(path, overwrite=True)
    _stamp(path, T0)


def _build_chain(root, obs='040', ra0=266.30, dec0=-29.10, n_exp=2,
                 catalog_arcs=None, frame_arcs=None, frame_cards=None,
                 tile_meta=None, tile_name=None):
    """Write one tile's full chain under ``root``; return the tile path.

    ``catalog_arcs`` / ``frame_arcs`` override single entries, keyed by
    ``(band, exposure index)``; ``None`` means no roll stamp."""
    catalog_arcs = catalog_arcs or {}
    frame_arcs = frame_arcs or {}
    (root / 'catalogs').mkdir(parents=True, exist_ok=True)
    meta = {}
    for band in BANDS:
        digits = band[1:4]
        banddir = root / band.upper()
        (banddir / 'pipeline').mkdir(parents=True, exist_ok=True)
        for i in range(n_exp):
            key = (band, i)
            frame = banddir / 'pipeline' / (
                f'jw10678{obs}001_02101_{i:05d}_nrca1_destreak_o{obs}_crf.fits')
            _write_frame(frame, frame_arcs.get(key, ARC), obs,
                         **(frame_cards or {}))
            name = f'{band}_o{obs}_exp{i:05d}_daophot_basic.fits'
            _write_exposure_catalog(banddir / name, frame,
                                    catalog_arcs.get(key, ARC))
            meta[f'{digits}FN{i}'] = name
        band_file = root / 'catalogs' / f'{band}_merged_o{obs}_vetted.fits'
        band_file.write_bytes(b'BAND')
        _stamp(band_file, T0 + 100)
        meta[f'{digits}FILE'] = str(band_file)
        meta[f'{digits}FILT'] = band
    meta['VERSION'] = datetime.datetime.fromtimestamp(T0 + 200).isoformat()
    for key, value in (tile_meta or {}).items():
        if value is None:
            meta.pop(key, None)
        else:
            meta[key] = value

    step = 3.0 / 3600.0
    ra, dec = np.meshgrid(ra0 + np.arange(4) * step, dec0 + np.arange(4) * step)
    table = Table()
    table['skycoord_ref'] = SkyCoord(ra=ra.ravel() * u.deg, dec=dec.ravel() * u.deg)
    for band in BANDS:
        table[f'flux_jy_{band}'] = np.ones(16)
        table[f'eflux_jy_{band}'] = np.full(16, 0.1)
        table[f'flux_{band}'] = np.ones(16)
        table[f'skycoord_{band}'] = table['skycoord_ref']
        table[f'replaced_saturated_{band}'] = np.zeros(16, dtype=bool)
    table.meta.update(meta)
    name = tile_name or f'basic_merged_m7_o{obs}{TJC.qualcuts_suffix()}.fits'
    path = root / 'catalogs' / name
    table.write(path, overwrite=True)
    return path


def test_rolled_chain_is_verified(tmp_path):
    state = FRL.tile_frame_roll_state(_build_chain(tmp_path), '040')
    assert state.rolled, state.reason
    record = state.record
    assert record['roll_arcsec'] == ARC
    assert record['program'] == '10678'
    assert record['observation'] == '040'
    assert record['n_catalogs'] == 4
    assert record['n_frames'] == 4
    assert record['inputs_per_band'] == {'f212': 2, 'f480': 2}
    assert record['rolltab'] == ['sha1:ec97816c306d']


def test_pre_roll_inputs_are_not_verified_even_with_rolled_frames(tmp_path):
    """Catalogs fit before the frames were rotated: the frames read as rolled,
    the catalogs do not."""
    raw = {(b, i): None for b in BANDS for i in range(2)}
    state = FRL.tile_frame_roll_state(
        _build_chain(tmp_path, catalog_arcs=raw), '040')
    assert not state.rolled
    assert 'none of the 4 per-exposure inputs' in state.reason


@pytest.mark.parametrize('arc, match', [(None, 'do not'),
                                        (18.0, 'different ROLLARC')])
def test_disagreeing_inputs_raise(tmp_path, arc, match):
    tile = _build_chain(tmp_path, catalog_arcs={('f480m', 1): arc})
    with pytest.raises(FRL.InconsistentFrameRollError, match=match):
        FRL.tile_frame_roll_state(tile, '040')


@pytest.mark.parametrize('kwargs, match', [
    (dict(frame_arcs={('f212n', 0): ARC + 0.5}), 'the catalog was fit'),
    (dict(frame_arcs={('f212n', 0): None}), 'carries no roll'),
    (dict(frame_cards={'ROLLPEND': True}), 'ROLLPEND'),
    (dict(tile_meta={'212FN0': None, '212FN1': None}), r"band\(s\) \['212'\]"),
    (dict(tile_meta={'VERSION': None}), 'no VERSION'),
    (dict(tile_meta={'VERSION': 'yesterday'}), 'unreadable VERSION'),
    (dict(tile_meta={'212FILE': None}), 'no 212FILE'),
    (dict(tile_meta={'212FN0': 'not_there.fits'}), 'is missing'),
])
def test_broken_link_is_not_verified(tmp_path, kwargs, match):
    state = FRL.tile_frame_roll_state(_build_chain(tmp_path, **kwargs), '040')
    assert not state.rolled
    assert state.record is None
    assert re.search(match, state.reason), state.reason


def test_frames_of_another_observation_are_not_verified(tmp_path):
    state = FRL.tile_frame_roll_state(_build_chain(tmp_path), '041')
    assert not state.rolled
    assert 'is observation 040, not observation 041' in state.reason
    assert state.inputs_arcsec == ARC


@pytest.mark.parametrize('rollvis, match', [
    ('10678-041-001', 'disagrees with the file name'),
    ('9999-040-001', 'disagrees with the file name'),
    ('forty', 'unreadable ROLLVIS'),
])
def test_rollvis_contradicting_the_file_name_is_not_verified(tmp_path, rollvis,
                                                             match):
    state = FRL.tile_frame_roll_state(
        _build_chain(tmp_path, frame_cards={'ROLLVIS': rollvis}), '040')
    assert not state.rolled
    assert match in state.reason


def test_frames_rolled_by_fix_alignment_are_verified(tmp_path, monkeypatch):
    """``ensure_roll_correction`` (the in-pipeline writer) stamps neither
    ``ROLLVIS`` nor ``ROLLTAB``."""
    pytest.importorskip('jwst')
    from jwst_gc_pipeline.reduction import roll_correction as rc
    from jwst_gc_pipeline.reduction.tests.test_roll_correction import _synthetic_frame
    monkeypatch.delenv('ROLL_CORRECTION_ARCSEC', raising=False)
    arc = rc.resolve_roll_arcsec('10678', '040', '001')
    tile = _build_chain(
        tmp_path, catalog_arcs={(b, i): arc for b in BANDS for i in range(2)})
    frames = sorted(tmp_path.glob('*/pipeline/*.fits'))
    assert len(frames) == 4
    for frame in frames:
        frame.unlink()
        _synthetic_frame(frame, program='10678', observation='040')
        assert rc.ensure_roll_correction(str(frame), verbose=False) == rc.ROLL_APPLY_FULL
    assert 'ROLLVIS' not in fits.getheader(frames[0], 'SCI')

    state = FRL.tile_frame_roll_state(tile, '040')
    assert state.rolled, state.reason
    assert state.record['program'] == '10678'
    assert state.record['roll_arcsec'] == arc
    assert state.record['rolltab'] == []


def test_a_full_input_list_is_not_verified(tmp_path):
    """Past 100 inputs per band the merged header overwrites cards."""
    state = FRL.tile_frame_roll_state(
        _build_chain(tmp_path, n_exp=FRL.MAX_LISTED_INPUTS), '040')
    assert not state.rolled
    assert 'may have dropped some' in state.reason


def test_exposure_catalog_rewritten_after_the_band_merge(tmp_path):
    tile = _build_chain(tmp_path)
    catalog = tmp_path / 'F212N' / 'f212n_o040_exp00000_daophot_basic.fits'
    _stamp(catalog, T0 + 150)
    state = FRL.tile_frame_roll_state(tile, '040')
    assert not state.rolled
    assert 'is newer than the per-band catalog' in state.reason


def test_band_catalog_rewritten_after_the_tile_merge(tmp_path):
    tile = _build_chain(tmp_path)
    _stamp(tmp_path / 'catalogs' / 'f480m_merged_o040_vetted.fits', T0 + 300)
    state = FRL.tile_frame_roll_state(tile, '040')
    assert not state.rolled
    assert 'rewritten after the tile table was merged' in state.reason


def test_table_without_input_cards_is_not_verified(tmp_path):
    path = tmp_path / 'tile.fits'
    Table({'flux_jy_f212n': [1.0]}).write(path)
    state = FRL.tile_frame_roll_state(path, '040')
    assert not state.rolled
    assert 'names no per-exposure inputs' in state.reason


def test_unreadable_tile_is_not_verified(tmp_path):
    path = tmp_path / 'tile.fits'
    path.write_bytes(b'not fits')
    state = FRL.tile_frame_roll_state(path, '040')
    assert not state.rolled
    assert 'cannot read header' in state.reason


# ---------------------------------------------------------------------------
# the joint builder
# ---------------------------------------------------------------------------
def _two_tiles(tmp_path, second=None, first=None):
    paths = [
        _build_chain(tmp_path, obs='040', **(first or {})),
        _build_chain(tmp_path, obs='041', ra0=266.50, dec0=-29.30,
                     **(second or {})),
    ]
    return str(tmp_path / 'catalogs'), paths


def test_builder_records_frame_rolled_tiles(tmp_path):
    in_dir, _ = _two_tiles(tmp_path)
    table, prov = TJC.build_joint_catalog(in_dir)
    assert len(table) == 32
    assert prov['roll_corrected'] is True
    for obs in ('040', '041'):
        tile = prov['tiles'][obs]
        assert tile['roll_corrected'] is True
        assert tile['roll_source'] == 'frame'
        assert tile['roll_reason'] is None
        assert tile['rollctab'] is None
        assert tile['frame_roll']['observation'] == obs
        assert tile['frame_roll']['roll_arcsec'] == ARC


def test_builder_refuses_frame_rolled_beside_raw(tmp_path):
    raw = {(b, i): None for b in BANDS for i in range(2)}
    in_dir, _ = _two_tiles(tmp_path, second=dict(catalog_arcs=raw))
    with pytest.raises(TJC.MixedRollCorrectionError,
                       match='tile 041: none of the 4 per-exposure inputs'):
        TJC.build_joint_catalog(in_dir)


def test_builder_records_unverified_reason_for_a_raw_build(tmp_path):
    raw = dict(catalog_arcs={(b, i): None for b in BANDS for i in range(2)})
    in_dir, _ = _two_tiles(tmp_path, first=raw, second=raw)
    _, prov = TJC.build_joint_catalog(in_dir)
    assert prov['roll_corrected'] is False
    tile = prov['tiles']['040']
    assert tile['roll_source'] is None
    assert 'none of the 4' in tile['roll_reason']


def test_builder_refuses_a_double_correction(tmp_path):
    twice = dict(tile_meta={'ROLLCCAT': True})
    in_dir, _ = _two_tiles(tmp_path, first=twice, second=twice)
    with pytest.raises(TJC.DoubleRollCorrectionError, match='applied\\s+twice'):
        TJC.build_joint_catalog(in_dir)


@pytest.mark.parametrize('frame_cards', [{'ROLLPEND': True},
                                        {'ROLLVIS': 'forty'}])
def test_builder_refuses_a_double_correction_with_unverified_frames(tmp_path,
                                                                    frame_cards):
    twice = dict(tile_meta={'ROLLCCAT': True}, frame_cards=frame_cards)
    in_dir, _ = _two_tiles(tmp_path, first=twice, second=twice)
    with pytest.raises(TJC.DoubleRollCorrectionError, match='applied\\s+twice'):
        TJC.build_joint_catalog(in_dir)


def test_builder_keeps_catalog_level_tiles(tmp_path):
    raw = dict(catalog_arcs={(b, i): None for b in BANDS for i in range(2)},
               tile_meta={'ROLLCCAT': True})
    in_dir, _ = _two_tiles(tmp_path, first=raw, second=raw)
    _, prov = TJC.build_joint_catalog(in_dir)
    assert prov['roll_corrected'] is True
    assert prov['tiles']['040']['roll_source'] == 'catalog'
    assert prov['tiles']['040']['frame_roll'] is None


def test_per_exposure_inputs_lists_what_the_header_names(tmp_path):
    tile = _build_chain(tmp_path)
    # another spelling of an exposure's catalog in the same directory
    (tmp_path / 'F212N' / 'f212n_o040_exp00000_daophot_basic_lblmerged.fits'
     ).write_bytes(b'')
    assert FRL.per_exposure_inputs(str(tile)) == {
        band[1:4]: [str(tmp_path / band.upper()
                        / f'{band}_o040_exp{i:05d}_daophot_basic.fits')
                    for i in range(2)]
        for band in BANDS}


def test_per_exposure_inputs_raise_when_one_is_missing_or_newer(tmp_path):
    tile = _build_chain(tmp_path)
    victim = tmp_path / 'F480M' / 'f480m_o040_exp00001_daophot_basic.fits'
    _stamp(victim, T0 + 5000)
    with pytest.raises(FRL.UnverifiedInputsError, match='newer than'):
        FRL.per_exposure_inputs(str(tile))
    victim.unlink()
    with pytest.raises(FRL.UnverifiedInputsError, match='is missing') as err:
        FRL.per_exposure_inputs(str(tile))
    assert str(tile) in str(err.value)
