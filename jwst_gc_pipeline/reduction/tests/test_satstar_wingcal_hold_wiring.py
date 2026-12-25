"""Wiring of the per-frame wing-calibration hold (SATSTAR_WINGCAL_HOLD_R,
#1491): ``get_saturated_stars`` passes the frame's bandpass to
``apply_wing_selfcal``, which is how the fan-out's per-frame C(r) is held.
Without the bandpass no filter matches and the hold is silently lost."""
import numpy as np

import jwst_gc_pipeline.reduction.satstar_deblend as SD
import jwst_gc_pipeline.reduction.saturated_star_finding as SSF
from jwst_gc_pipeline.reduction.tests.test_satstar_recovered_cap import (
    _two_star_frame)
from jwst_gc_pipeline.reduction.tests.test_satstar_wing_multiplier import (
    _EvalPRF)


def test_get_saturated_stars_passes_the_bandpass_to_apply_wing_selfcal(
        monkeypatch):
    fh, sat = _two_star_frame()
    n = sat.shape[0]

    def _records(saturated, sources, coms, sizes, zeroframe, data, fwhm,
                 **kw):
        return [{'com': c, 'label': 1, 'forced': False,
                 'sat_area': int(sat.sum())}
                for c in [(100.0, 93.0), (100.0, 107.0)]]

    def _anchor(data, dq, zeroframe, **kw):
        return data, sat.copy(), np.zeros_like(sat), None

    seen = []
    _orig = SSF.apply_wing_selfcal

    def _selfcal(*a, **kw):
        seen.append(kw.get('filtername'))
        return _orig(*a, **kw)

    monkeypatch.setattr(SD, 'build_deblended_source_records', _records)
    monkeypatch.setattr(SSF, 'zeroframe_fit_anchor', _anchor)
    monkeypatch.setattr(SSF, 'get_psf',
                        lambda header, **kw: _EvalPRF(fwhm=1.6))
    monkeypatch.setattr(SSF.stpsf, 'NIRCam', lambda *a, **kw: object())
    monkeypatch.setattr(SSF, 'apply_wing_selfcal', _selfcal)
    tab = SSF.get_saturated_stars(fh, zeroframe=np.ones((n, n)),
                                  zeroframe_deblend=True, plot=False)
    assert tab is not None and len(tab)
    assert seen == [SSF.get_filtername(fh[0].header)] == ['F150W']
