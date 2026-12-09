"""MIRI_USABLE_SLOPE_DQ: SATURATED stays only where the ramp has no usable slope."""
import numpy as np
import pytest
from astropy.io import fits

from jwst_gc_pipeline.reduction import miri_saturation_dq as msd
from jwst_gc_pipeline.reduction.saturated_star_finding import (
    remove_saturated_stars, satstar_fit_switch_signature)

SAT, DNU, JUMP = msd.SATURATED, msd.DO_NOT_USE, msd.JUMP_DET
NGROUP = 6


def _ramp_row():
    """GROUPDQ of one integration, (NGROUP, 1, 7).  MIRI flags the first and
    last group DO_NOT_USE."""
    g = np.zeros((NGROUP, 1, 7), dtype=np.uint8)
    g[0] |= DNU
    g[-1] |= DNU
    g[3:, 0, 0] |= SAT      # 0: groups 1-2 good, one pair
    g[2:, 0, 1] |= SAT      # 1: group 1 only, a single-group rate
    g[1:, 0, 2] |= SAT      # 2: no good group, group 0 not saturated
    g[0:, 0, 3] |= SAT      # 3: no good group at all
    g[3:, 0, 4] |= SAT      # 4: groups 1-2 good with a jump between them
    g[2, 0, 4] |= JUMP
    g[4:, 0, 5] |= SAT      # 5: jump at group 2, pair 2-3 after it
    g[2, 0, 5] |= JUMP
    return g                # 6: never saturates


USABLE = [True, False, False, False, False, True, True]


@pytest.fixture
def frame(tmp_path, monkeypatch):
    monkeypatch.delenv(msd.OLD_ENV, raising=False)
    monkeypatch.setenv(msd.ENV, '1')
    stem = 'jw01234001001_02101_00001_mirimage'
    dq = np.full((1, 7), SAT, dtype=np.uint32)
    dq[0, 2:4] |= DNU
    dq[0, 6] = 0
    crf = tmp_path / f'{stem}_o001_crf.fits'
    primary = fits.PrimaryHDU()
    primary.header['INSTRUME'] = 'MIRI'
    primary.header['FILTER'] = 'F560W'
    fits.HDUList([primary, fits.ImageHDU(np.zeros((1, 7)), name='SCI'),
                  fits.ImageHDU(dq, name='DQ')]).writeto(crf)
    ramp = tmp_path / f'{stem}_ramp.fits'
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(_ramp_row()[None], name='GROUPDQ')]).writeto(ramp)
    return str(crf), dq, ramp


def test_usable_slope_mask():
    assert msd.usable_slope_mask(_ramp_row()[None])[0].tolist() == USABLE


def test_single_group_integration_spoils_the_pixel():
    """Its rate is averaged with the good integration's; a fully lost
    integration contributes nothing and does no harm."""
    good = np.zeros((NGROUP, 1, 7), dtype=np.uint8)
    good[[0, -1]] |= DNU
    mask = msd.usable_slope_mask(np.stack([good, _ramp_row()]))[0]
    assert mask.tolist() == [True, False, True, True, False, True, True]


def test_dq_is_split_by_usable_slope(frame):
    crf, dq, _ = frame
    before = dq.copy()
    out = msd.keep_usable_slopes(dq, crf, 'MIRI')
    lost = SAT | DNU
    assert out[0].tolist() == [0, lost, lost, lost, lost, 0, 0]
    assert out.dtype == dq.dtype
    assert (dq == before).all()


def test_other_flags_survive(frame):
    """A pixel the outlier step masked stays masked; it is not a lost core."""
    crf, dq, _ = frame
    dq[0, 0] |= DNU
    out = msd.keep_usable_slopes(dq, crf, 'MIRI')
    assert out[0, 0] == DNU


def test_on_by_default(frame, monkeypatch):
    crf, dq, _ = frame
    explicit = msd.keep_usable_slopes(dq, crf, 'MIRI')
    monkeypatch.delenv(msd.ENV)
    assert (msd.keep_usable_slopes(dq, crf, 'MIRI') == explicit).all()
    assert (explicit != dq).any()


@pytest.mark.parametrize('env, instrument', [('0', 'MIRI'), ('1', 'NIRCAM'),
                                             ('auto', 'NIRCAM')])
def test_off_switch_and_miri_only(frame, monkeypatch, env, instrument):
    crf, dq, _ = frame
    monkeypatch.setenv(msd.ENV, env)
    assert msd.keep_usable_slopes(dq, crf, instrument) is dq


def test_unknown_value_raises(monkeypatch):
    monkeypatch.setenv(msd.ENV, 'yes')
    with pytest.raises(ValueError, match='expected'):
        msd.mode()


def test_missing_ramp_both_switches_and_cutouts_raise(frame, monkeypatch):
    crf, dq, ramp = frame
    with pytest.raises(ValueError, match='cutouts'):
        msd.keep_usable_slopes(dq[:, :3], crf, 'MIRI')
    monkeypatch.setenv(msd.OLD_ENV, '1')
    with pytest.raises(ValueError, match='both set'):
        msd.keep_usable_slopes(dq, crf, 'MIRI')
    monkeypatch.delenv(msd.OLD_ENV)
    ramp.unlink()
    with pytest.raises(FileNotFoundError):
        msd.keep_usable_slopes(dq, crf, 'MIRI')


def test_default_warns_where_it_cannot_apply(frame, monkeypatch):
    crf, dq, ramp = frame
    monkeypatch.delenv(msd.ENV)
    cut = dq[:, :3]
    with pytest.warns(msd.MIRIUsableSlopeWarning, match='cutouts'):
        assert msd.keep_usable_slopes(cut, crf, 'MIRI') is cut
    ramp.unlink()
    with pytest.warns(msd.MIRIUsableSlopeWarning, match='no sibling _ramp'):
        assert msd.keep_usable_slopes(dq, crf, 'MIRI') is dq
    assert msd.signature(crf) == ''


def test_older_switch_replaces_the_default(frame, monkeypatch, capsys):
    crf, dq, _ = frame
    monkeypatch.delenv(msd.ENV)
    monkeypatch.setenv(msd.OLD_ENV, '1')
    monkeypatch.setattr(msd, '_SAID', set())
    assert msd.keep_usable_slopes(dq, crf, 'MIRI') is dq
    assert msd.signature(crf) == ''
    assert capsys.readouterr().out.count(f'{msd.OLD_ENV}=1 replaces') == 1


def test_ramp_found_when_the_activity_id_has_a_letter(tmp_path):
    """w51/ngc6334 MIRI names like ..._0210d_... have their ramps found; a
    NIRCam name keeps the digits-only pattern (its own issue)."""
    from jwst_gc_pipeline.reduction.saturated_star_finding import _find_ramp_for
    pipe = tmp_path / 'pipeline'
    pipe.mkdir()
    for stem in ('jw06151002001_0210d_00001_mirimage', 'jw01234001001_0210d_00001_nrca1'):
        (pipe / f'{stem}_ramp.fits').touch()
    miri = pipe / 'jw06151002001_0210d_00001_mirimage_o002_crf.fits'
    assert _find_ramp_for(str(miri)) == str(pipe / 'jw06151002001_0210d_00001_mirimage_ramp.fits')
    assert _find_ramp_for(str(tmp_path / 'jw06151002001_0210d_00001_mirimage_o002_crf.fits')) is not None
    assert _find_ramp_for(str(pipe / 'jw01234001001_0210d_00001_nrca1_o001_crf.fits')) is None


def test_cache_key_follows_the_switch_and_the_ramp(frame, monkeypatch):
    crf, _, ramp = frame
    on = satstar_fit_switch_signature(crf)
    assert msd.signature(crf) and msd.signature(crf) in on
    with fits.open(ramp, mode='update') as h:
        h['GROUPDQ'].data[0, 2, 0, 0] |= SAT
    assert satstar_fit_switch_signature(crf) != on
    monkeypatch.setenv(msd.ENV, '0')
    assert msd.signature(crf) == ''
    assert 'us' not in satstar_fit_switch_signature(crf)


def test_content_key_includes_the_switch():
    from jwst_gc_pipeline.photometry.satstar_cache import keyed_env
    assert (msd.ENV, '1') in keyed_env({msd.ENV: '1'})


def test_satstar_finder_uses_the_split_dq(frame, monkeypatch):
    class Called(Exception):
        pass

    def stop(dq, filename, instrument):
        assert instrument == 'MIRI'
        raise Called

    monkeypatch.setattr(msd, 'keep_usable_slopes', stop)
    with pytest.raises(Called):
        remove_saturated_stars(frame[0])


def test_normal_fit_uses_the_split_dq(tmp_path, monkeypatch):
    """Pixels whose SATURATED bit is cleared leave the fit mask and the
    near-saturation veto."""
    from jwst_gc_pipeline.photometry.tests import test_gate_reject_handoff as G
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)

    def masked(path):
        ctx, _ = G._prepare(path, monkeypatch, reject_reason='fit_quality_gate',
                            target=G.NO_DEFAULT_TARGET)
        return ctx.mask[50, 40], bool(ctx.dq_for_satveto[50, 40] & SAT)

    assert masked(tmp_path / 'off') == (True, True)
    monkeypatch.setattr(msd, 'keep_usable_slopes',
                        lambda dq, filename, instrument: dq & ~np.uint32(SAT))
    assert masked(tmp_path / 'on') == (False, False)
