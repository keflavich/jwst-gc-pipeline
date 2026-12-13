"""Grep-guard: forbid NEW code that reads a detector frame's SIP header for astrometry.

Every JWST detector-frame product carries an authoritative **GWCS** (ASDF
extension) and a fitted ``RA---TAN-SIP`` approximation of it (SCI header).
Building an ``astropy.wcs.WCS`` from a per-exposure SCI header therefore silently
substitutes the approximation for the truth:

* the fit residual -- 5-8 mas, position-dependent and a different surface per
  DETECTOR, on every frame written before the tight-fit change.  (The 2026-07-30
  measurement made for the astrometry paper: max 4.38 mas between two detectors
  at fixed filter; max 0.70 mas between two filters on the same detector.)  In
  pixels that same residual is up to ~165 millipixels; SIP's own forward->inverse
  round trip closes to 0.000 mpix, so it is one error seen in two units, not
  two.
* off-footprint, the iterative SIP inverse either **raises ``NoConvergence``**
  (the failure that aborted the whole W51 m8 forced fill) or, with
  ``quiet=True``, returns **finite garbage with no warning** -- which propagates
  into a catalog instead of stopping the run.  The GWCS returns ``NaN``.

Read the GWCS instead::

    from jwst_gc_pipeline.frame_wcs import frame_wcs
    ww = frame_wcs(filename_or_hdulist)

This test FAILS if a git-tracked Python file builds a ``WCS`` from something that
looks like a per-exposure SCI header, unless it is on the reviewed ``ALLOWLIST``.

``i2d`` mosaics are exempt and deliberately not matched: ``resample`` writes a
rectified plain ``RA---TAN`` grid with no SIP, so ``WCS(i2d_header)`` is exact.

See ``jwst_gc_pipeline/frame_wcs.py`` and
``reduction/ASTROMETRY_WCS_CORRECTION_FLOW.md``.
"""
import re
import pytest
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

# WCS(...) built from something named like a SCI-extension header of a frame.
# Deliberately narrow: it must mention 'SCI' (or ext=1 / ext=('SCI',1)), which is
# the detector-frame case.  i2d readers usually also say 'SCI' -- hence the
# allowlist for reviewed i2d call sites.
_SIP_WCS = re.compile(
    r"""(?:astropy_?)?(?:wcs\.)?WCS\(\s*[^)\n]*(?:
          \['SCI'\]|\["SCI"\]|                       # hdul['SCI'].header
          ext\s*=\s*\(\s*['"]SCI['"]|                # getheader(fn, ext=('SCI',1))
          ext\s*=\s*['"]SCI['"]|                     # getheader(fn, 'SCI')
          ,\s*['"]SCI['"]\s*\)                       # getheader(fn, 'SCI')
        )""",
    re.VERBOSE)

ALLOWLIST = {
    # the GWCS-first reader itself: it *is* the sanctioned SIP fallback
    "jwst_gc_pipeline/frame_wcs.py",
    # load_frame_wcs() is GWCS-first via stdatamodels (prefer_gwcs=True) and the
    # WCS(hdul['SCI'].header) below it is that reader's own warned fallback, the
    # same shape as frame_wcs.py's.  NB the fallback is NOT harmless on the
    # products this package globs: on _crf/_destreak the SIP fit disagrees with
    # the GWCS by up to ~5.5 mas, which exceeds the ~0.6-3.8 mas CRDS-vs-STDGDC
    # delta the experiment measures.  Tracked on #154; allowlisted here because
    # the call site is a deliberate fallback, not a SIP-first astrometry read.
    "jwst_gc_pipeline/astrometry_gdc/gdc_wcs.py",
    # writes/verifies the SIP header against the GWCS -- reads SIP on purpose.
    # NB _SIP_WCS does not currently MATCH this file: it builds
    # `awcs.WCS(header, relax=True)` at :217, with no 'SCI' token on the line.
    # "the regex stopped matching" is not "the file stopped reading SIP", which
    # is why there is no dead-entry test on this guard.
    "jwst_gc_pipeline/reduction/fits_wcs_sync.py",
    # Both still read SIP live -- audit_fits_gwcs_agreement.py:41 and
    # crowdsource_step.py:906 -- and were removed in error when the narrow
    # regex stopped matching them.  Restoring the review record is the point;
    # the guard is green either way.
    "scripts/release/audit_fits_gwcs_agreement.py",
    "jwst_gc_pipeline/photometry/legacy/crowdsource_step.py",
    # all astrometry here goes through frame_wcs; the one remaining
    # WCS(fh['SCI'].header, relax=True) is the no-GWCS FALLBACK of the
    # SCI->PRIMARY header copy, whose primary path is sync_header_to_gwcs.
    "jwst_gc_pipeline/reduction/saturated_star_finding.py",
    # reviewed i2d (rectified, no SIP) readers
    "jwst_gc_pipeline/photometry/cataloging.py",
    "jwst_gc_pipeline/photometry/crowdsource_catalogs_long.py",
    "scripts/release/make_preview_rgb.py",
    # the SCI header of the m7 residual i2d mosaic (rectified, no SIP), read to place the masked pixels
    "jwst_gc_pipeline/photometry/residual_footprint_mask.py",
    # PR #1019 evidence scripts: the merged data_i2d mosaic (rectified, no SIP),
    # read for a local-peak flag (compare) and the vetting replay (vet_variant).
    "docs/evidence/faint_local_skyclean/scripts/compare.py",
    "docs/evidence/faint_local_skyclean/scripts/vet_variant.py",
    # PR #1017 evidence scripts: copies of the #1019 scripts above, the same
    # merged data_i2d reads.
    "docs/evidence/faint_qfit_snr/scripts/compare.py",
    "docs/evidence/faint_qfit_snr/scripts/vet_variant.py",
    "scripts/satstar_deblend/run_satstar_compare.py",
    # aperture photometry reads only the i2d MOSAIC SCI header (rectified,
    # RA---TAN, no SIP) for the WCS + pixel solid angle; positions come from the
    # catalog skycoord, never from a per-exposure SIP header.
    "jwst_gc_pipeline/photometry/aperture_photometry.py",
    "scripts/aperture_photometry/investigate_aperture_vs_psf.py",
    "scripts/aperture_photometry/reference_apcorr_and_compare.py",
    # reference-field injection tables: reads the production merged data_i2d
    # (rectified, no SIP) for the WCS that places the injected stars and for
    # PIXAR_SR / ERR; no per-exposure header is read.
    "jwst_gc_pipeline/photometry/reference_fields/make_injections.py",
    # DISPLAY only: the WCS is handed to WCSAxes, which needs a real
    # astropy.wcs.WCS.  No catalog position is derived from it.
    "jwst_gc_pipeline/plotting/plot_tools.py",
    # PR #1020 evidence scripts: the merged m6 residual *_i2d mosaic (rectified,
    # no SIP), the seed-detection image, for pixel positions of seeds and stars.
    "docs/evidence/faint_seed_roundness/scripts/seedspike.py",
    "docs/evidence/faint_seed_roundness/scripts/spikefig.py",
    # one-off historical MIRI reduction scripts, kept for provenance.  They are
    # not on any live pipeline path; converting them cannot be validated
    # because the runs they belong to are finished.  Do NOT copy their pattern.
    "scripts/miri_reduction/apply_measured_miri_wcs_offsets.py",
    "scripts/miri_reduction/check_visit_registration.py",
    "scripts/miri_reduction/miri_f2550w_colprofile_v5.py",
    "scripts/miri_reduction/miri_f2550w_framereg_v13.py",
    "scripts/miri_reduction/miri_f2550w_skyconst_v12.py",
    "scripts/miri_reduction/miri_f2550w_tile_homogenize_v3.py",
    "scripts/miri_reduction/miri_f2550w_visitfix_v14.py",
    "scripts/miri_reduction/miri_tile_homogenize.py",
    "scripts/miri_reduction/patch_nan_holes_from_clean_frames.py",
    # frozen diagnostics/figures for a closed investigation
    "docs/pr57_recovery_investigation/make_caveat_figs.py",
    "docs/pr57_recovery_investigation/make_figs.py",
    # PR #1018 evidence scripts: the merged data_i2d mosaic (rectified, no SIP),
    # read for a local-peak flag (compare) and for the _filter_extended_emission
    # replay (vet_variant).
    "docs/evidence/faint_prominence_keep/scripts/compare.py",
    "docs/evidence/faint_prominence_keep/scripts/vet_variant.py",
    # PR #1016 evidence scripts: the merged data_i2d mosaic (rectified, no SIP),
    # read for a local-peak flag (compare) and the vetting replays
    # (replay_vetting, vet_variant).
    "docs/evidence/faint_snr_floor_propagated/scripts/compare.py",
    "docs/evidence/faint_snr_floor_propagated/scripts/replay_vetting.py",
    "docs/evidence/faint_snr_floor_propagated/scripts/vet_variant.py",
    # PR #1021 evidence scripts: merged *_i2d mosaics (rectified, no SIP) --
    # the data_i2d for prominence (build_pl) and local-peak flags
    # (anal_exempt_bins, peak_check), and data / m6 residual i2d cutouts
    # (exempt_gallery).
    "docs/evidence/faint_prom_floor_bright/scripts/anal_exempt_bins.py",
    "docs/evidence/faint_prom_floor_bright/scripts/build_pl.py",
    "docs/evidence/faint_prom_floor_bright/scripts/exempt_gallery.py",
    "docs/evidence/faint_prom_floor_bright/scripts/peak_check.py",
    # PR #1420 evidence script: the merged F212N m6 mergedcat residual *_i2d
    # mosaic (rectified, no SIP), to place the saturated rows of the m6
    # vetted catalog on the mosaic grid for the disc-proxy count.
    "docs/evidence/crossband_forced_seed/scripts/xseed_proxy_combo.py",
    "scripts/satstar_deblend/batch_validate.py",
}


def _iter_py_files():
    """Git-tracked .py files only -- the guard polices committed code, not local
    scratch scripts in the working tree."""
    try:
        out = subprocess.run(["git", "-C", str(REPO_ROOT), "ls-files", "*.py"],
                             capture_output=True, text=True, check=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError):
        return
    for line in out.splitlines():
        rel = Path(line)
        p = REPO_ROOT / rel
        if not p.is_file():
            continue
        if "tests" in rel.parts or p.name.startswith("test_"):
            continue
        yield rel, p


def _sip_offenders(text):
    """Line numbers where a SIP-header WCS is built.  Reported so a reviewer
    can look at the call site instead of at a filename."""
    return [i for i, line in enumerate(text.splitlines(), 1)
            if _SIP_WCS.search(line)] or (
        [0] if _SIP_WCS.search(text) else [])   # multi-line match


def test_no_sip_wcs_for_frame_astrometry():
    offenders = []
    for rel, path in _iter_py_files():
        if rel.as_posix() in ALLOWLIST:
            continue
        hits = _sip_offenders(path.read_text(errors="replace"))
        if hits:
            offenders.append(f"{rel.as_posix()}:{','.join(map(str, hits[:5]))}")
    assert not offenders, (
        "SIP-header WCS built from a detector-frame SCI header in "
        "non-allowlisted file(s):\n  " + "\n  ".join(sorted(offenders))
        + "\n\nSIP is a fitted approximation of the GWCS: 5-8 mas of "
        "position-dependent forward error on legacy frames, and an inverse that "
        "raises NoConvergence off-footprint. Use "
        "`from jwst_gc_pipeline.frame_wcs import frame_wcs; ww = frame_wcs(...)`. "
        "If the file genuinely reads an i2d mosaic (rectified, no SIP) or must "
        "read the SIP header on purpose, add it to ALLOWLIST with a justification."
    )


def test_allowlist_entries_exist():
    """Keep the allowlist from rotting -- every entry must point at a real file."""
    missing = [rel for rel in ALLOWLIST if not (REPO_ROOT / rel).is_file()]
    assert not missing, ("ALLOWLIST references files that no longer exist "
                         "(remove them):\n  " + "\n  ".join(sorted(missing)))


def test_the_guard_actually_matches_the_bad_pattern(tmp_path):
    """A guard that cannot fire is not a guard."""
    for bad in ("ww = wcs.WCS(hdul['SCI'].header)",
                'ww = WCS(h["SCI"].header, relax=True)',
                "w = wcs.WCS(fits.getheader(fn, ext=('SCI', 1)))",
                "w = WCS(fits.getheader(fn, 'SCI'))"):
        assert _SIP_WCS.search(bad), bad
    for ok in ("ww = frame_wcs(filename)",
               "ww = wcs.WCS(header)",
               "ww = WCS(hdr, naxis=2)"):
        assert not _SIP_WCS.search(ok), ok


def test_sip_offenders_reports_lines_and_the_multiline_fallback():
    """`_sip_offenders` had no test of its own: returning `[]` unconditionally,
    or deleting the multi-line fallback, left all three tests green because
    they exercise the REGEX, not the function that reports through it."""
    src = ("import numpy as np\n"
           "ww = frame_wcs(fn)\n"
           "w2 = WCS(h['SCI'].header, relax=True)\n")
    assert _sip_offenders(src) == [3], _sip_offenders(src)
    assert _sip_offenders("ww = frame_wcs(fn)\n") == []
    # split across lines: no single line matches, so the fallback reports 0
    multi = "w = WCS(\n    hdul['SCI'].header,\n    relax=True)\n"
    assert not any(_SIP_WCS.search(l) for l in multi.splitlines())
    assert _sip_offenders(multi) == [0], _sip_offenders(multi)


def test_the_sip_guard_reports_through_that_function(tmp_path, monkeypatch):
    """Drive the guard, not the helper: `_sip_offenders -> []` must not leave
    the guard green."""
    import pathlib
    import sys
    me = sys.modules[__name__]
    bad = tmp_path / "reader.py"
    bad.write_text("from astropy.wcs import WCS\n"
                   "w = WCS(hdul['SCI'].header, relax=True)\n")
    rel = pathlib.Path("reader.py")
    monkeypatch.setattr(me, "_iter_py_files", lambda: [(rel, bad)])
    monkeypatch.setattr(me, "ALLOWLIST", set())
    with pytest.raises(AssertionError) as exc:
        me.test_no_sip_wcs_for_frame_astrometry()
    assert "reader.py:2" in str(exc.value)
    monkeypatch.setattr(me, "ALLOWLIST", {"reader.py"})
    me.test_no_sip_wcs_for_frame_astrometry()
