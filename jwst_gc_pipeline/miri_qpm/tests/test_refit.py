"""Numerical recovery, identifiability, and calibration bundle selection."""
import json
import shutil
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from scipy.signal import fftconvolve

from jwst_gc_pipeline.miri_qpm import calib, pipeline, refit, psf
from jwst_gc_pipeline.miri_qpm.workflow import sha256


def test_response_recovers_affine_in_presence_of_outliers():
    x = np.linspace(30, 450, 200)
    y = .6*x + 1.1
    y[::20] += 50
    a,b,good = refit.robust_line(x,y)
    np.testing.assert_allclose([a,b], [.6,1.1], atol=1e-10)
    assert good.sum() >= 150 and not good[::20].any()
    with pytest.raises(refit.InsufficientCalibrationData):
        refit.robust_line(np.ones(50), np.ones(50))


def test_flat_and_response_recover_forward_model():
    rng = np.random.default_rng(9)
    region = np.repeat(np.arange(1,4), 16*32).reshape(48,32)
    ref = SimpleNamespace(region=region, x0=0, y0=0)
    flat = rng.uniform(.9,1.1,region.shape)
    for g in (1,2,3):
        flat[region == g] /= np.median(flat[region == g])
    n = flat.size
    pix = np.tile(np.arange(n), 24)
    exp = np.repeat(np.arange(24), n)
    truth_a = np.array([np.nan,.6,.61,.25])
    truth_b = np.array([np.nan,1.0,1.2,.5])
    M = rng.uniform(30,450,len(pix))
    Y = flat.ravel()[pix]*(truth_a[region.ravel()[pix]]*M+truth_b[region.ravel()[pix]])
    samples = dict(pix=pix,exp=exp,field=exp//8,Y=Y,M=M)
    fitted,count = refit.fit_flat(samples,region,n_iter=12)
    np.testing.assert_allclose(fitted,flat,rtol=1e-4)
    law = refit.fit_law(refit.block_samples(samples,fitted,ref),nboot=20)
    for g in (1,2,3):
        np.testing.assert_allclose([law[str(g)]['a'],law[str(g)]['b']], [truth_a[g],truth_b[g]], atol=2e-3)
    assert count.min() >= 3


def test_kernel_recovers_forward_smear():
    yy,xx = np.mgrid[-12:13,-12:13]
    P = np.exp(-(xx**2+yy**2)/2)
    P /= P.sum()
    K = np.zeros((5,21)); K[2,10]=.75; K[2,7]=.25
    pane = fftconvolve(P,K,mode='same')
    recovered = refit.fit_kernel(P,pane)
    assert recovered.min() >= 0
    np.testing.assert_allclose(recovered,K,atol=1e-6)


def test_geometry_uses_voting_and_rejects_unconstrained_panes():
    rng = np.random.default_rng(2)
    candidates=[]
    for g in (1,2,3):
        for i in range(80):
            x,y = rng.uniform(10,230), rng.uniform(220*(g-1)+22,220*g)
            dx,dy = -3.5+.05*(x-500)/500, .2+.07*(y-500)/500
            candidates.append([i%8,g,x,y,dx,dy])
            candidates.append([i%8,g,x,y,*rng.uniform(-10,10,2)])
    models,stats = refit._geometry(np.array(candidates))
    assert all(stats[g]['n'] >= 80 for g in (1,2,3))
    np.testing.assert_allclose(models[1][0],[-3.5,.05,0],atol=1e-10)
    with pytest.raises(refit.InsufficientCalibrationData):
        refit._geometry(np.array(candidates)[:10])


def test_candidate_bundle_metadata_and_variance_follow_selected_bundle(tmp_path):
    src=calib.DATA/'F770W'
    shutil.copytree(src,tmp_path/'bundle')
    bundle=tmp_path/'bundle'
    path=bundle/'law_R1_F770W.json'
    law=json.loads(path.read_text())
    law.update(recipe='R1-refit',status='candidate',rl_variance_factors={'1':2,'2':3,'3':4},rl_iterations=30)
    law['panes']['1']['a']=.8
    path.write_text(json.dumps(law))
    sums=''.join(f'{sha256(bundle/name)}  {name}\n' for name in sorted(['qpm_R1_F770W.fits','law_R1_F770W.json','kernels_F770W.npz','geometry_F770W.json']))
    (bundle/'SHA256SUMS').write_text(sums)
    ref=calib.refdata(calibration_dir=str(bundle))
    assert ref.a[1] == .8
    hdr=pipeline._common_header(fits.Header(),pipeline.DEFAULTS,ref)
    assert hdr['QPMRECIP'] == 'R1-refit' and hdr['QPMCALST'] == 'candidate'
    assert hdr['QPMCSUM'] == ref.checksum
    var=psf.scale_variance(np.ones((1,3)),np.array([[1,2,3]]),law['rl_variance_factors'])
    np.testing.assert_array_equal(var,[[2,3,4]])
    calib.refdata.cache_clear()
    path.write_text('{}')
    with pytest.raises(ValueError,match='checksum mismatch'):
        calib.refdata(calibration_dir=str(bundle))


def test_refit_refuses_in_sample_only_validation(tmp_path):
    prepared={'config':{'calibration':{'output_dir':str(tmp_path/'candidate')}},'fields':[]}
    with pytest.raises(refit.InsufficientCalibrationData,match='training fields'):
        refit.refit(prepared)
    assert not (tmp_path/'candidate').exists()


def test_missing_stars_is_explicit_failure():
    with pytest.raises(refit.InsufficientCalibrationData,match='star stamps'):
        refit.fit_psfs({g:[] for g in range(4)})


def _training_set(tmp_path):
    fields = [dict(name=name, train=name != "validation", starless="starsub.fits",
                   exposures=[{"stem": f"jw10678{obs:03d}001_02201_00001_mirimage"} for obs in visits])
              for name, visits in [("a", range(1, 5)), ("b", range(5, 9)), ("validation", [9])]]
    options = dict(output_dir=str(tmp_path/"fit"), bootstrap=20, iterations=1)
    return dict(config=dict(calibration=options), fields=fields)


@pytest.mark.parametrize("duplicate", [1, 2])
def test_refit_rejects_repeated_exposures(tmp_path, duplicate):
    prepared = _training_set(tmp_path)
    fields = prepared["fields"]
    fields[duplicate]["exposures"].append(fields[0]["exposures"][0])
    with pytest.raises(ValueError, match="share exposure jw10678001"):
        refit.refit(prepared)
    assert not (tmp_path/"fit.partial").exists()


def test_refit_candidate_roundtrip(tmp_path, monkeypatch):
    """Fit and reload a candidate twice from synthetic stellar and diffuse measurements."""
    prepared = _training_set(tmp_path)
    yy, xx = np.mgrid[-12:13, -12:13]
    star = np.exp(-(xx**2 + yy**2) / 2)
    star /= star.sum()
    rng = np.random.default_rng(42)

    def collect(fields, ref, cfg, directory, do_stamps=False, do_samples=False):
        directory.mkdir(parents=True)
        rows = [r for field in fields for r in field["exposures"]]
        if do_stamps:
            return {g: [star]*30 for g in range(4)}, None, None, None
        if not do_samples:
            candidates = []
            for g in (1, 2, 3):
                for i in range(60):
                    x, y = rng.uniform(25, 190), rng.uniform(30, 180) + 220*(g-1)
                    candidates.append((i % len(rows), g, x, y, -3 + x/500, y/500))
            return None, np.asarray(candidates), None, None
        y, x = np.mgrid[:32, :40]
        pix = np.concatenate([np.ravel_multi_index((y+60+220*i, x+70), ref.region.shape).ravel()
                              for i in range(3)])
        truth = np.tile((40 + x*8 + y).ravel(), 3).astype(float)
        files, metadata = [], []
        for i, row in enumerate(rows):
            info = dict(pix=pix, M=truth, exp=np.full(len(pix), i), field=np.full(len(pix), i//4))
            files.append(directory / (row["stem"] + ".npz"))
            np.savez(files[-1], Y=truth * 0.5, **info)
            np.savez(directory / (row["stem"] + "_control.npz"), Y=truth, **info)
            metadata.append(dict(stem=row["stem"], visit=row["stem"][:13], mjd=61000+i))
        return None, None, files, metadata

    monkeypatch.setattr(refit, "_collect", collect)
    first = refit.refit(prepared)
    # A larger training set must update the support counts even when the seed has NSAMP.
    prepared["fields"][1]["exposures"].append({"stem": "jw10678010001_02201_00001_mirimage"})
    prepared["config"]["calibration"].update(seed_dir=str(first), output_dir=str(tmp_path/"refit"))
    second = refit.refit(prepared)
    result = calib.refdata(calibration_dir=str(second))
    assert result.law["training"]["seed_checksum"] == calib.refdata(calibration_dir=str(first)).checksum
    np.testing.assert_allclose(result.a[1:], 0.5)
    np.testing.assert_allclose(result.models[1][0], [-2, 1, 0], atol=1e-10)
    assert result.kernels[1][2, 10] == pytest.approx(1)
    with fits.open(second / "qpm_R1_F770W.fits") as hd:
        assert [h.name for h in hd].count("NSAMP") == 1
        assert hd["NSAMP"].data.max() == 9
    report = json.loads((second.parent/"calibration_report.json").read_text())
    assert report["validation_fields"] == ["validation"]
    assert report["validation_diffuse"]["0"]["1"][1]["bias"] == pytest.approx(0)
