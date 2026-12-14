"""DAOPHOT_HANDOFF_FILTERS limits the opt-in hand-off extensions per bandpass.

One cataloging submission covers every filter of a field (the m7 finalize
does the cross-band merge), and in the gc-treasury o105 m7 A/B the
extensions (``DAOPHOT_HANDOFF_UNACCEPTED_SAT=1`` plus
``DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM``) helped F480M and cost F212N
stars.  These tests pin:

* unset or blank keeps the old behaviour (every bandpass);
* a listed bandpass keeps the extensions, an unlisted one runs as if both
  variables were unset, and the default-on gate-reject hand-off is unchanged;
* a malformed list, or a set list with no bandpass to test, raises.
"""
import numpy as np
import pytest

from jwst_gc_pipeline.photometry import cataloging as C
from jwst_gc_pipeline.photometry.tests.test_gate_reject_handoff import (
    FWHM, SAT, SHAPE, STAR, _prepare, _write_rejected)


@pytest.mark.parametrize('raw, filt, expected', [
    (None, 'F212N', True),
    ('', 'F212N', True),
    ('   ', None, True),
    ('F480M', 'F480M', True),
    ('F480M', 'f480m', True),
    ('f480m', 'F480M', True),
    ('F480M', 'F212N', False),
    ('F480M,F405N', 'F405N', True),
    ('F480M, F405N F466N', 'F466N', True),
    ('F150W2', 'F150W2', True),
    ('F1130W', 'F1130W', True),
])
def test_filter_scope_parse(monkeypatch, raw, filt, expected):
    if raw is None:
        monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    else:
        monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', raw)
    assert C._daophot_handoff_in_filter_scope(filt) is expected


@pytest.mark.parametrize('raw', ['F48OM', 'F480', 'yes', 'F480M;F212N',
                                 'nrcalong'])
def test_filter_scope_rejects_non_bandpass(monkeypatch, raw):
    monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', raw)
    with pytest.raises(ValueError, match='DAOPHOT_HANDOFF_FILTERS'):
        C._daophot_handoff_in_filter_scope('F480M')


def test_filter_scope_needs_a_bandpass_when_set(monkeypatch):
    monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', 'F480M')
    with pytest.raises(ValueError, match='no bandpass'):
        C._daophot_handoff_in_filter_scope(None)


def test_restore_excl_scoped(monkeypatch):
    monkeypatch.setenv('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM', '1.5')
    monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    assert C._daophot_handoff_restore_accepted_excl_fwhm() == 1.5
    assert C._daophot_handoff_restore_accepted_excl_fwhm('F212N') == 1.5
    monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', 'F480M')
    assert C._daophot_handoff_restore_accepted_excl_fwhm('F480M') == 1.5
    assert C._daophot_handoff_restore_accepted_excl_fwhm('F212N') is None
    # the value is still parsed outside the scope
    monkeypatch.setenv('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM', 'x')
    with pytest.raises(ValueError,
                       match='DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM'):
        C._daophot_handoff_restore_accepted_excl_fwhm('F212N')


def test_daophot_handoff_xy_component_scope(tmp_path, monkeypatch, capsys):
    """Outside the scope only the default-on gate-reject position is left."""
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'implied_peak_gate')])
    dq = np.zeros(SHAPE, dtype=np.uint32)
    sci = np.full(SHAPE, 10.0)
    dq[80:83, 80:83] |= SAT                       # no satstar row at all
    sci[81, 81] = 2500.0
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', 'F480M')
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, data_floor=0.0,
                                  label='t', filtername='F480M')
    assert xy.shape == (2, 2)
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, data_floor=0.0,
                                  label='t', filtername='F212N')
    assert xy.shape == (1, 2)
    np.testing.assert_allclose(xy[0], STAR, atol=0.01)
    assert 'does not list F212N' in capsys.readouterr().out
    # the switch off: no scope message, same single position
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT')
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, data_floor=0.0,
                                  label='t', filtername='F212N')
    assert xy.shape == (1, 2)
    assert 'does not list' not in capsys.readouterr().out


@pytest.mark.parametrize('scope, handed', [
    (None, True),
    ('F480M', True),
    ('F212N F480M', True),
    ('F212N', False),
])
def test_prepare_component_handoff_follows_scope(tmp_path, monkeypatch,
                                                 scope, handed):
    """The frame preparation (bandpass F480M) hands the component off only
    when F480M is in scope; out of scope it matches the switch being off."""
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    if scope is None:
        monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    else:
        monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', scope)
    ctx, _ = _prepare(tmp_path, monkeypatch, reject_reason='fit_quality_gate')
    assert (ctx.handoff_xy is not None) is handed


def _prepare_band(tmp_path, monkeypatch, filt, reject_reason,
                  target='gc-treasury', phase='m7'):
    """``test_gate_reject_handoff._prepare`` on a frame of bandpass ``filt``."""
    from astropy.io import fits
    from jwst_gc_pipeline.photometry import crowdsource_catalogs_long as L
    from jwst_gc_pipeline.photometry.tests.test_gate_reject_handoff import (
        BIG, _gaussian_grid_psf_fwhm, _prep_options, _write_crf)
    for k, v in (('NIRCAM_SATSTAR_TIGHT_BOUND', '0'),
                 ('SATSTAR_COMPONENT_OVERLAP_FRAC', '0'),
                 ('NIRCAM_SATSTAR_LOCK_POS', '0'),
                 ('NIRCAM_SATSTAR_RECOVERED_CAP', '0')):
        monkeypatch.setenv(k, v)
    if str(target).lower() in C._EXTENDED_EMISSION_TARGETS:
        # the frame preparation exports SATSTAR_ERR_BKG_SCATTER=1 for
        # extended-emission NIRCam straight into os.environ; set it here so
        # monkeypatch restores it and later tests keep their satstar cache keys
        monkeypatch.setenv('SATSTAR_ERR_BKG_SCATTER', '1')
    d = tmp_path / filt / 'pipeline'
    d.mkdir(parents=True)
    fn = str(d / 'jw10678132001_02101_00004_nrcalong_destreak_o132_crf.fits')
    _write_crf(fn)
    fits.PrimaryHDU(np.zeros(SHAPE)).writeto(
        fn.replace('.fits', f'_{phase}_satstar_model.fits'))
    _write_rejected(fn.replace('.fits', f'_{phase}_satstar_rejected.fits'),
                    [(BIG[0], BIG[1], reject_reason)])
    monkeypatch.setattr(L, 'get_psf_model',
                        lambda *a, **k: (_gaussian_grid_psf_fwhm(2.574), None))
    monkeypatch.setattr(L, 'load_or_make_satstar_catalog',
                        lambda *a, **k: None)
    # zero-argument call: test_satstar_recovery_cache patches _prep_options
    # with a wrapper that takes none
    opts = _prep_options()
    opts.target = target
    return C._prepare_frame_for_photometry(
        opts, filt, 'nrcalong', '132', str(tmp_path), fn,
        '10678', exposurenumber=4, visit_id=1, vgroup_id='02101',
        bg_boxsizes=None, use_webbpsf=True, pupil='clear', resbg_path=None,
        satstar_label=phase)


@pytest.mark.parametrize('filt, scope, handed', [
    ('F212N', None, True),
    ('F212N', 'F480M', False),
    ('F212N', 'F212N', True),
])
def test_prepare_scope_uses_the_frame_bandpass(tmp_path, monkeypatch, filt,
                                               scope, handed):
    """A non-F480M frame: the component hand-off follows the frame's own
    bandpass, so a caller that passed a fixed name would fail here."""
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    if scope is None:
        monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    else:
        monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', scope)
    ctx = _prepare_band(tmp_path, monkeypatch, filt, 'fit_quality_gate')
    assert (ctx.handoff_xy is not None) is handed


def test_prepare_passes_frame_bandpass_to_both_scoped_readers(tmp_path,
                                                              monkeypatch):
    """The gate-reject hand-off (default on) reaches the pixel restore, and
    both scoped readers receive the frame's bandpass."""
    seen = {}
    xy_orig = C._daophot_handoff_xy
    excl_orig = C._daophot_handoff_restore_accepted_excl_fwhm

    def xy_spy(*a, **k):
        seen['xy'] = k.get('filtername')
        return xy_orig(*a, **k)

    def excl_spy(*a, **k):
        seen['excl'] = a[0] if a else k.get('filtername')
        return excl_orig(*a, **k)

    monkeypatch.setattr(C, '_daophot_handoff_xy', xy_spy)
    monkeypatch.setattr(C, '_daophot_handoff_restore_accepted_excl_fwhm',
                        excl_spy)
    monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', 'F480M')
    monkeypatch.setenv('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM', '1.5')
    ctx = _prepare_band(tmp_path, monkeypatch, 'F212N', 'implied_peak_gate')
    assert ctx.handoff_xy is not None
    assert seen == {'xy': 'F212N', 'excl': 'F212N'}


# --- per-target default scope (wd2, #1125) ---------------------------------

@pytest.mark.parametrize('raw, filt, target, expected', [
    (None, 'F277W', 'wd2', True),
    (None, 'f150w', 'WD2', True),
    (None, 'F162M', 'wd2', True),
    (None, 'F250M', 'wd2', True),
    (None, 'F300M', 'wd2', True),
    (None, 'F410M', 'wd2', False),
    ('  ', 'F405N', 'wd2', False),
    ('F410M', 'F410M', 'wd2', True),       # an export replaces the default
    ('F410M', 'F277W', 'wd2', False),
    (None, 'F410M', 'gc-treasury', True),  # no default scope: every band
    (None, 'F410M', None, True),
])
def test_filter_scope_target_default(monkeypatch, raw, filt, target, expected):
    if raw is None:
        monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    else:
        monkeypatch.setenv('DAOPHOT_HANDOFF_FILTERS', raw)
    assert C._daophot_handoff_in_filter_scope(filt, target=target) is expected


def test_filter_scope_target_default_needs_a_bandpass(monkeypatch):
    monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    assert C._daophot_handoff_in_filter_scope(None, target='gc-treasury')
    with pytest.raises(ValueError, match='wd2 default hand-off bandpasses'):
        C._daophot_handoff_in_filter_scope(None, target='wd2')


def test_restore_excl_follows_target_scope(monkeypatch):
    monkeypatch.setenv('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM', '1.5')
    monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    assert C._daophot_handoff_restore_accepted_excl_fwhm(
        'F277W', target='wd2') == 1.5
    assert C._daophot_handoff_restore_accepted_excl_fwhm(
        'F410M', target='wd2') is None
    assert C._daophot_handoff_restore_accepted_excl_fwhm(
        'F410M', target='gc-treasury') == 1.5


def test_daophot_handoff_xy_target_scope_message(tmp_path, monkeypatch,
                                                 capsys):
    """Out of the wd2 default scope, the log names the default it used."""
    path = _write_rejected(tmp_path / 'r.fits',
                           [(STAR[0], STAR[1], 'implied_peak_gate')])
    dq = np.zeros(SHAPE, dtype=np.uint32)
    sci = np.full(SHAPE, 10.0)
    dq[80:83, 80:83] |= SAT                       # no satstar row at all
    sci[81, 81] = 2500.0
    monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    monkeypatch.delenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', raising=False)
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, data_floor=0.0,
                                  unaccepted_sat_default=True, label='t',
                                  filtername='F277W', target='wd2')
    assert xy.shape == (2, 2)
    xy, _ = C._daophot_handoff_xy(dq, sci, None, path, FWHM, data_floor=0.0,
                                  unaccepted_sat_default=True, label='t',
                                  filtername='F410M', target='wd2')
    assert xy.shape == (1, 2)
    out = capsys.readouterr().out
    assert ('the wd2 default hand-off bandpasses '
            'F150W,F162M,F250M,F277W,F300M does not list F410M') in out


@pytest.mark.parametrize('filt, env, handed', [
    ('F277W', {}, True),
    ('F150W', {}, True),
    ('F410M', {}, False),
    ('F410M', {'DAOPHOT_HANDOFF_FILTERS': 'F410M'}, True),
    ('F277W', {'DAOPHOT_HANDOFF_UNACCEPTED_SAT': '0'}, False),
])
def test_prepare_wd2_defaults(tmp_path, monkeypatch, filt, env, handed):
    """wd2 frames with nothing exported: the component hand-off is on for
    the five default bandpasses only, at peak area 50; exports win."""
    for k in ('DAOPHOT_HANDOFF_FILTERS', 'DAOPHOT_HANDOFF_UNACCEPTED_SAT',
              'DAOPHOT_HANDOFF_PEAK_MIN_AREA'):
        monkeypatch.delenv(k, raising=False)
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    seen = []
    comp_orig = C._unaccepted_sat_component_xy

    def comp_spy(*a, **k):
        seen.append(k.get('peak_min_area'))
        return comp_orig(*a, **k)

    monkeypatch.setattr(C, '_unaccepted_sat_component_xy', comp_spy)
    ctx = _prepare_band(tmp_path, monkeypatch, filt, 'fit_quality_gate',
                        target='wd2')
    assert ctx.handoff_unaccepted_sat is handed
    assert (ctx.handoff_xy is not None) is handed
    assert seen == ([50] if handed else [])


def test_prepare_gc_treasury_keeps_centre_of_mass(tmp_path, monkeypatch):
    """gc-treasury has no peak-area default: unchanged at 0."""
    for k in ('DAOPHOT_HANDOFF_FILTERS', 'DAOPHOT_HANDOFF_UNACCEPTED_SAT',
              'DAOPHOT_HANDOFF_PEAK_MIN_AREA'):
        monkeypatch.delenv(k, raising=False)
    seen = []
    comp_orig = C._unaccepted_sat_component_xy

    def comp_spy(*a, **k):
        seen.append(k.get('peak_min_area'))
        return comp_orig(*a, **k)

    monkeypatch.setattr(C, '_unaccepted_sat_component_xy', comp_spy)
    ctx = _prepare_band(tmp_path, monkeypatch, 'F410M', 'fit_quality_gate')
    assert ctx.handoff_unaccepted_sat is True
    assert seen == [0]


def test_prepare_passes_target_to_both_scoped_readers(tmp_path, monkeypatch):
    """The frame preparation hands options.target to both scoped readers, so
    the wd2 default scope reaches the hand-off and the pixel restore."""
    seen = {}
    xy_orig = C._daophot_handoff_xy
    excl_orig = C._daophot_handoff_restore_accepted_excl_fwhm

    def xy_spy(*a, **k):
        seen['xy'] = k.get('target')
        return xy_orig(*a, **k)

    def excl_spy(*a, **k):
        seen['excl'] = k.get('target')
        return excl_orig(*a, **k)

    monkeypatch.setattr(C, '_daophot_handoff_xy', xy_spy)
    monkeypatch.setattr(C, '_daophot_handoff_restore_accepted_excl_fwhm',
                        excl_spy)
    monkeypatch.delenv('DAOPHOT_HANDOFF_FILTERS', raising=False)
    monkeypatch.setenv('DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM', '1.5')
    ctx = _prepare_band(tmp_path, monkeypatch, 'F410M', 'implied_peak_gate',
                        target='wd2')
    assert ctx.handoff_xy is not None
    assert seen == {'xy': 'wd2', 'excl': 'wd2'}



# --- wd2 default is m7-only (#1463 review) ----------------------------------

def _comp_spy(monkeypatch):
    seen = []
    comp_orig = C._unaccepted_sat_component_xy

    def comp_spy(*a, **k):
        seen.append(k.get('peak_min_area'))
        return comp_orig(*a, **k)

    monkeypatch.setattr(C, '_unaccepted_sat_component_xy', comp_spy)
    return seen


@pytest.mark.parametrize('phase', ['m3', 'm4', 'm5', 'm6'])
def test_prepare_wd2_default_off_before_m7(tmp_path, monkeypatch, phase):
    """Nothing exported: a wd2 frame in m3..m6 runs without the component
    hand-off, in a default-scope bandpass too."""
    for k in ('DAOPHOT_HANDOFF_FILTERS', 'DAOPHOT_HANDOFF_UNACCEPTED_SAT',
              'DAOPHOT_HANDOFF_PEAK_MIN_AREA'):
        monkeypatch.delenv(k, raising=False)
    seen = _comp_spy(monkeypatch)
    ctx = _prepare_band(tmp_path, monkeypatch, 'F277W', 'fit_quality_gate',
                        target='wd2', phase=phase)
    assert ctx.handoff_unaccepted_sat is False
    assert ctx.handoff_xy is None
    assert seen == []


@pytest.mark.parametrize('phase', ['m3', 'm4', 'm5', 'm6'])
def test_prepare_wd2_export_reaches_m3_to_m6(tmp_path, monkeypatch, phase):
    """DAOPHOT_HANDOFF_UNACCEPTED_SAT=1 exported: a wd2 frame in m3..m6 hands
    off, with the wd2 default scope and peak area."""
    for k in ('DAOPHOT_HANDOFF_FILTERS', 'DAOPHOT_HANDOFF_PEAK_MIN_AREA'):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setenv('DAOPHOT_HANDOFF_UNACCEPTED_SAT', '1')
    seen = _comp_spy(monkeypatch)
    ctx = _prepare_band(tmp_path, monkeypatch, 'F277W', 'fit_quality_gate',
                        target='wd2', phase=phase)
    assert ctx.handoff_unaccepted_sat is True
    assert ctx.handoff_xy is not None
    assert seen == [50]
    # out of the default scope it stays off
    ctx = _prepare_band(tmp_path / 'b', monkeypatch, 'F410M',
                        'fit_quality_gate', target='wd2', phase=phase)
    assert ctx.handoff_unaccepted_sat is False


@pytest.mark.parametrize('phase', ['m3', 'm6'])
def test_prepare_gc_treasury_default_in_every_phase(tmp_path, monkeypatch,
                                                    phase):
    """gc-treasury has no phase entry: its default stays on in m3..m6."""
    for k in ('DAOPHOT_HANDOFF_FILTERS', 'DAOPHOT_HANDOFF_UNACCEPTED_SAT',
              'DAOPHOT_HANDOFF_PEAK_MIN_AREA'):
        monkeypatch.delenv(k, raising=False)
    ctx = _prepare_band(tmp_path, monkeypatch, 'F480M', 'fit_quality_gate',
                        phase=phase)
    assert ctx.handoff_unaccepted_sat is True
