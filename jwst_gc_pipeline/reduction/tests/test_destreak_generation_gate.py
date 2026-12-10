"""A staged NIRCam mosaic must not be built from mixed destreak generations.

Brick 1182 o004's merged mosaics (written 2026-09-01) were redrizzled outside the
pipeline from a ``_crf`` set whose NRCA members carried ``DESTRKMD='insitu'`` and
whose NRCB members carried none (pre-#465, sky subtracted to zero).  Median of the
left vs right half: F200W 5.97 vs 2.13 MJy/sr, F444W 15.25 vs 4.15.  The in-pipeline
guard (``destreak_generation.assert_single_destreak_generation``) cannot see a
mosaic made by an ad-hoc script, so ``stage_release.check_destreak_generation``
reads the same keyword off the members a staged mosaic's own ``HDRTAB`` says it was
built from.

Every test runs on synthetic one-pixel FITS files in ``tmp_path``; nothing reads or
writes the archive.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

_SPEC = importlib.util.spec_from_file_location(
    "stage_release",
    Path(__file__).resolve().parents[3] / "scripts" / "release" / "stage_release.py")
stage_release = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(stage_release)

PREFIX = "jw01182-o004_t001_nircam_clear"


def _member(directory, name, mode):
    primary = fits.PrimaryHDU()
    if mode is not None:
        primary.header["DESTRKMD"] = mode
    fits.HDUList([primary, fits.ImageHDU(np.zeros((2, 2), dtype="f4"), name="SCI")]
                 ).writeto(directory / name, overwrite=True)


def _mosaic(directory, filt, member_names, with_hdrtab=True):
    """A one-pixel merged i2d whose HDRTAB lists ``member_names``."""
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{PREFIX}-{filt}-merged_i2d.fits"
    hdus = [fits.PrimaryHDU(), fits.ImageHDU(np.zeros((2, 2), dtype="f4"), name="SCI")]
    if with_hdrtab:
        col = fits.Column(name="FILENAME", format="80A", array=list(member_names))
        hdus.append(fits.BinTableHDU.from_columns([col], name="HDRTAB"))
    fits.HDUList(hdus).writeto(path, overwrite=True)
    return path


def _band(tmp_path, filt, modes, instrument="NIRCam", with_hdrtab=True,
          write=None):
    """One staged science item.  ``modes`` maps member name -> DESTRKMD (or None);
    ``write`` (default: all) names the members that exist on disk."""
    pipeline = tmp_path / filt.upper() / "pipeline"
    pipeline.mkdir(parents=True, exist_ok=True)
    for name, mode in modes.items():
        if write is None or name in write:
            _member(pipeline, name, mode)
    mosaic = _mosaic(pipeline, filt, modes, with_hdrtab=with_hdrtab)
    return {"category": "image", "kind": "science", "filter": filt.upper(),
            "iteration": None, "observation": "004", "instrument": instrument,
            "src": str(mosaic), "dest": f"images/{filt.upper()}/{mosaic.name}",
            "size_bytes": 1}


A = "jw01182004001_02101_0000{n}_nrca{d}_destreak.fits"
B = "jw01182004001_02101_0000{n}_nrcb{d}_destreak.fits"


def _names(n_a, n_b):
    return ([A.format(n=1, d=d) for d in range(1, n_a + 1)]
            + [B.format(n=1, d=d) for d in range(1, n_b + 1)])


def _modes(names, a_mode, b_mode):
    return {n: (a_mode if "_nrca" in n else b_mode) for n in names}


# --------------------------------------------------------------------------
# check_destreak_generation
# --------------------------------------------------------------------------

def test_the_1182_o004_mix_is_a_complaint_naming_both_modules(tmp_path):
    item = _band(tmp_path, "f200w", _modes(_names(4, 4), "insitu", None))
    complaints = stage_release.check_destreak_generation([item], verbose=False)
    assert len(complaints) == 1, complaints
    text = complaints[0]
    assert "F200W/004" in text and "mixes destreak generations" in text
    assert "insitu: 4 (nrca=4)" in text
    assert "legacy: 4 (nrcb=4)" in text
    assert "nrca1_destreak.fits" in text and "nrcb1_destreak.fits" in text


def test_a_uniform_mosaic_passes(tmp_path):
    for mode in ("insitu", "submap", None):
        item = _band(tmp_path / str(mode), "f200w",
                     _modes(_names(2, 2), mode, mode))
        assert stage_release.check_destreak_generation([item], verbose=False) == []


def test_every_mixed_band_is_reported_separately(tmp_path):
    bands = [_band(tmp_path, "f200w", _modes(_names(2, 2), "insitu", None)),
             _band(tmp_path, "f356w", _modes(_names(2, 2), "insitu", "insitu")),
             _band(tmp_path, "f444w", _modes(_names(2, 2), None, "insitu"))]
    complaints = stage_release.check_destreak_generation(bands, verbose=False)
    assert len(complaints) == 2
    assert any("F200W" in c for c in complaints)
    assert any("F444W" in c for c in complaints)
    assert not any("F356W" in c for c in complaints)


def test_members_missing_on_disk_are_unverified_not_refused(tmp_path, capsys):
    names = _names(3, 3)
    modes = _modes(names, "insitu", "insitu")
    # NRCB members were never written beside the mosaic
    item = _band(tmp_path, "f200w", modes, write=set(_names(3, 0)))
    complaints = stage_release.check_destreak_generation([item])
    assert complaints == []
    out = capsys.readouterr().out
    assert "could NOT verify 3 of 6 HDRTAB member(s)" in out
    assert "3 of 6 HDRTAB member(s) read" in out


def test_a_mix_among_the_members_that_ARE_present_still_refuses(tmp_path, capsys):
    names = _names(2, 2) + [B.format(n=2, d=1)]
    modes = _modes(names, "insitu", None)
    item = _band(tmp_path, "f200w", modes, write=set(names[:-1]))
    complaints = stage_release.check_destreak_generation([item])
    assert len(complaints) == 1
    assert "could NOT verify 1 of 5" in capsys.readouterr().out


def test_no_member_on_disk_is_unverified_and_not_a_refusal(tmp_path, capsys):
    item = _band(tmp_path, "f200w", _modes(_names(2, 2), "insitu", None), write=set())
    assert stage_release.check_destreak_generation([item]) == []
    assert "could NOT verify 4 of 4" in capsys.readouterr().out


@pytest.mark.parametrize("instrument", ["MIRI", "NIRISS"])
def test_non_nircam_mosaics_are_skipped_with_a_note(tmp_path, capsys, instrument):
    item = _band(tmp_path, "f560w", _modes(_names(2, 2), "insitu", None),
                 instrument=instrument)
    assert stage_release.check_destreak_generation([item]) == []
    assert "NOT CHECKED" in capsys.readouterr().out


def test_a_mosaic_without_hdrtab_is_skipped_with_a_note(tmp_path, capsys):
    item = _band(tmp_path, "f200w", _modes(_names(2, 2), "insitu", None),
                 with_hdrtab=False)
    assert stage_release.check_destreak_generation([item]) == []
    out = capsys.readouterr().out
    assert "NOT CHECKED" in out and "no readable HDRTAB" in out


def test_residual_and_model_mosaics_are_not_read(tmp_path):
    """Only the science mosaic is what ships as the band; a residual/model mosaic's
    HDRTAB does not describe the frames the sky level came from."""
    item = _band(tmp_path, "f200w", _modes(_names(2, 2), "insitu", None))
    item = dict(item, kind="residual")
    assert stage_release.check_destreak_generation([item], verbose=False) == []


def test_non_image_items_are_ignored(tmp_path):
    assert stage_release.check_destreak_generation(
        [{"category": "catalog", "kind": "merged", "src": str(tmp_path / "x.fits")}],
        verbose=False) == []


# --------------------------------------------------------------------------
# main(): the gate is BLOCKING and not behind --refuse-mixed-generations
# --------------------------------------------------------------------------

def _drive(monkeypatch, tmp_path, item, argv_extra=()):
    monkeypatch.setattr(stage_release, "build_manifest",
                        lambda *a, **k: [item])
    monkeypatch.setattr(stage_release.release_freshness, "source_state",
                        lambda *a, **k: stage_release.release_freshness.LIVE)
    return stage_release.main(
        ["--field", "sgra", "--release-root", str(tmp_path / "releases"),
         "--version", "v9.9-test", *argv_extra])


def test_a_mixed_mosaic_refuses_staging_without_any_flag(tmp_path, monkeypatch, capsys):
    item = _band(tmp_path, "f200w", _modes(_names(2, 2), "insitu", None))
    rc = _drive(monkeypatch, tmp_path, item)
    captured = capsys.readouterr()
    assert rc == 2
    assert "REFUSING TO STAGE" in captured.err
    assert "destreak generation" in captured.err
    assert "MIXED DESTREAK GENERATIONS" in captured.out
    assert not (tmp_path / "releases").exists()


def test_a_mixed_mosaic_refuses_in_a_dry_run_and_under_stage(tmp_path, monkeypatch):
    item = _band(tmp_path, "f200w", _modes(_names(2, 2), "insitu", None))
    assert _drive(monkeypatch, tmp_path, item) == 2                  # dry run
    assert _drive(monkeypatch, tmp_path, item, ["--stage"]) == 2      # real run


def test_a_clean_mosaic_gets_past_the_gate(tmp_path, monkeypatch, capsys):
    item = _band(tmp_path, "f200w", _modes(_names(2, 2), "insitu", "insitu"))
    rc = _drive(monkeypatch, tmp_path, item)
    out = capsys.readouterr()
    assert rc == 0, out.err
    assert "DESTREAK GENERATION CHECK" in out.out
    assert "Dry run" in out.out
