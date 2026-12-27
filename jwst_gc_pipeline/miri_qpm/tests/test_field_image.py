"""Synthetic F770W field through the real GWCS, worker pool, drizzle and FITS writers."""
import json
from pathlib import Path

import gwcs
import numpy as np
import pytest
from astropy import coordinates, units as u
from astropy.io import fits
from astropy.modeling import models
from astropy.wcs import WCS
from gwcs import coordinate_frames as frames
from stdatamodels.jwst import datamodels

from jwst_gc_pipeline.miri_qpm import calib, mosaic, workflow

STEM = "jw10678040001_02201_00001_mirimage"


def _field(tmp_path, sky_tie):
    ref = calib.refdata()
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval, w.wcs.crpix, w.wcs.cdelt = [266.5, -28.9], [1, 1], [-3e-5, 3e-5]
    sky = np.full(calib.SHAPE, np.nan, np.float32)
    sky[:(1024 if sky_tie else 8), 300:] = 85
    reference = tmp_path / "reference.fits"
    fits.PrimaryHDU(sky, w.to_header()).writeto(reference)

    scale = models.Scale(-3e-5) & models.Scale(3e-5)
    transform = scale | models.Pix2Sky_TAN() | models.RotateNative2Celestial(266.5, -28.9, 180)
    detector = frames.Frame2D(name="detector", unit=(u.pix, u.pix))
    celestial = frames.CelestialFrame(reference_frame=coordinates.ICRS(), name="icrs")
    with datamodels.ImageModel(np.full(calib.SHAPE, 100, np.float32)) as model:
        model.dq = np.zeros(calib.SHAPE, np.uint32)
        model.meta.wcs = gwcs.WCS([(detector, transform), (celestial, None)])
        model.meta.instrument.name = "MIRI"
        model.meta.instrument.filter = "F770W"
        model.meta.subarray.name = "FULL"
        model.meta.exposure.type = "MIR_IMAGE"
        model.save(str(tmp_path / f"{STEM}_cal.fits"))

    # Imager cal/rate = 0.25. With a sky tie the measured offset should be +15.
    rate = np.full(calib.SHAPE, 400, np.float32)
    dq = np.zeros(calib.SHAPE, np.uint32)
    for g, level in enumerate((20, 100, 460), start=1):
        mask = ref.region == g
        rate[ref.crop][mask] = ref.flat[mask] * (ref.a[g] * level + ref.b[g]) / 0.25
    dq[ref.crop][ref.region == 2] = 2  # finite saturated ramps
    hdr = fits.Header(dict(INSTRUME="MIRI", EXP_TYPE="MIR_IMAGE", FILTER="F770W", SUBARRAY="FULL",
                           NGROUPS=6, TGROUP=2.775, EXPMID=61000.))
    fits.HDUList([fits.PrimaryHDU(header=hdr), fits.ImageHDU(rate, name="SCI"),
                  fits.ImageHDU(dq, name="DQ"), fits.ImageHDU(np.ones_like(rate), name="ERR")
                  ]).writeto(tmp_path / f"{STEM}_rate.fits")
    return dict(output_dir=str(tmp_path / "out"), qpm=dict(register=False, n_proc=1, quicklook=False),
                fields=[dict(name="o040", proposal="10678", observations=["040"],
                             roots=[str(tmp_path)], reference=str(reference))])


@pytest.mark.parametrize("sky_tie", [True, False])
def test_field_image(tmp_path, sky_tie):
    cfg = _field(tmp_path, sky_tie)
    prepared = workflow.prepare(workflow.gather(cfg))
    product, = workflow.image_fields(prepared)
    path = Path(product["mosaic"])
    report = json.loads(Path(product["report"]).read_text())
    assert report["science_identity"]["bit_identical"]
    assert report["sky_offset"]["measured"] == int(sky_tie)
    offset = 15 if sky_tie else 0
    with fits.open(path.parent / "exposures" / f"{STEM}_qpm.fits") as exp:
        assert exp[0].header["QPMSKY"] == pytest.approx(offset)
        dq = exp["DQ"].data
        good = np.isfinite(exp["SCI"].data)
        region = calib.refdata().region
        edge = (dq & calib.DQ_EDGE) != 0
        assert edge.any() and (good & ~edge).any()
        np.testing.assert_array_equal((dq & calib.DQ_BELOW) != 0, good & (region == 1))
        np.testing.assert_array_equal((dq & calib.DQ_ABOVE) != 0, good & (region == 3))
    with fits.open(path) as hd:
        assert hd[0].header["GCPIPEV"] and hd[0].header["GCTAG"]
        src, flags, sci = (hd[key].data for key in ("SOURCE", "FLAGS", "SCI"))
        pane = src == 2
        assert pane.any() and (src == 1).any()
        assert (sci[src == 1] == 85).all() and not flags[src == 1].any()
        assert ((flags[pane] & mosaic.FLAG_EDGE) > 0).any()
        np.testing.assert_array_equal((flags[pane] & mosaic.FLAG_NOSKY) != 0, not sky_tie)
        for bit, level in [(mosaic.FLAG_BELOW, 20), (mosaic.FLAG_SAT, 100), (mosaic.FLAG_ABOVE, 460)]:
            values = sci[pane & ((flags & bit) != 0)]
            assert len(values) > 1000
            np.testing.assert_allclose(values, level - offset, atol=1e-3)
    assert workflow.image_fields(prepared) == [product]
