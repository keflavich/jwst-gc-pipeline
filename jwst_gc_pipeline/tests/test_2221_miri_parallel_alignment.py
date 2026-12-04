"""Instrument-scoped alignment entries: brick MIRI F2550W (2221 o002).

2221 o002 is two datasets under one observation number: the cloudc NIRCam
prime (module-locked VIRAC2 table) and the brick MIRI F2550W parallel, reduced
under the brick basepath.  Before 2026-12-03 the MIRI frames resolved to the
NIRCam entry, whose locked table has no MIRI rows, so
``_shift_from_locked`` raised "module-locked offset match=0" for every frame;
the frames on disk instead carried an inline PipelineMIRI constant that fixed
only the inter-visit term and left both visits 3.85" off VIRAC2.

These tests pin (a) the MIRI-scoped entry and its per-visit totals, and (b)
that a caller naming no instrument -- every caller written before scoped
entries existed -- gets exactly the answer it got before.
"""
import numpy as np
import pytest

from jwst_gc_pipeline.reduction import alignment_config as AC

MIRI_V1 = "jw02221002001_02101_00001_mirimage_cal.fits"
MIRI_V2 = "jw02221002002_02101_00003_mirimage_cal.fits"
NIRCAM_V1 = "jw02221002001_03101_00001_nrca1_cal.fits"

#: coordinate-convention totals from _cal (adjust_wcs delta_ra, delta_dec)
TOTALS = {MIRI_V1: (0.4307, 7.7395), MIRI_V2: (1.4407, 3.6195)}


# ---------------------------------------------------------------------------
# Unscoped callers are unchanged
# ---------------------------------------------------------------------------

def test_an_unscoped_caller_still_gets_the_nircam_locked_entry():
    cfg = AC.resolve("2221", "002")
    assert cfg.source == AC.TABLE_LOCKED
    assert cfg.instruments is None
    assert AC.offsets_channel("2221", "002") == AC.CHANNEL_LOCKED


@pytest.mark.parametrize("inst", ["nircam", "NIRCam", "nrca1", "nrcblong"])
def test_nircam_callers_still_get_the_locked_entry(inst):
    cfg = AC.resolve("2221", "002", instrument=inst)
    assert cfg.source == AC.TABLE_LOCKED
    assert cfg is AC.resolve("2221", "002")


def test_no_scoped_entry_is_ever_returned_to_an_unscoped_caller():
    for cfg in AC.ALIGNMENT_CONFIG:
        if cfg.instruments is None or cfg.fields is None:
            continue
        for field in cfg.fields:
            got = AC.resolve(cfg.proposal, field)
            assert got is None or got.instruments is None, (
                f"{cfg.proposal}/{field}: unscoped resolve returned a scoped entry")


def test_naming_an_instrument_changes_nothing_where_no_scoped_entry_exists():
    for cfg in AC.ALIGNMENT_CONFIG:
        if cfg.instruments is not None or cfg.fields is None:
            continue
        for field in cfg.fields:
            for inst in sorted(AC.KNOWN_INSTRUMENTS):
                scoped = [c for c in AC.ALIGNMENT_CONFIG
                          if c.instruments is not None
                          and c.matches(cfg.proposal, field, inst)]
                if scoped:
                    continue
                assert (AC.resolve(cfg.proposal, field, instrument=inst)
                        is AC.resolve(cfg.proposal, field)), (cfg.proposal, field, inst)


def test_the_miri_scope_does_not_leak_to_the_other_2221_observation():
    # cloudc MIRI is 2221 o001; it is not covered by the o002 entry.
    cfg = AC.resolve("2221", "001", instrument="miri")
    assert cfg is AC.resolve("2221", "001")


# ---------------------------------------------------------------------------
# The MIRI-scoped entry
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("inst", ["miri", "MIRI", "mirimage"])
def test_miri_callers_get_the_recorded_bulk_entry(inst):
    cfg = AC.resolve("2221", "002", instrument=inst)
    assert cfg.instruments == ("miri",)
    assert cfg.source == AC.RECORDED_BULK
    assert cfg.reference_frame == AC.VIRAC2
    assert cfg.consensus_jitter


def test_miri_writes_to_the_consensus_table_not_the_nircam_locked_one(tmp_path):
    assert AC.offsets_channel("2221", "002", instrument="miri") == AC.CHANNEL_CONSENSUS
    bp = str(tmp_path)
    assert AC.offsets_table_path(bp, "2221", "002", instrument="miri").endswith(
        "Offsets_JWST_Brick2221_consensus.csv")
    assert AC.offsets_table_path(bp, "2221", "002", instrument="nircam").endswith(
        "Offsets_JWST_Brick2221_VIRAC2locked.csv")


@pytest.mark.parametrize("fn", [MIRI_V1, MIRI_V2])
def test_per_visit_totals(fn):
    cfg = AC.resolve("2221", "002", instrument="miri")
    dra, ddec, found = AC.lookup_recorded_bulk(cfg, AC.visit_key_for(cfg, fn),
                                               "F2550W")
    assert found
    assert (dra, ddec) == pytest.approx(TOTALS[fn])


def test_visit_001_total_is_the_old_constant_plus_the_shared_correction():
    """The old inline constant (-1.01, 4.12)" fixed only the inter-visit term;
    both visits then needed the same (+1.4407, +3.6195)" on top."""
    v1, v2 = TOTALS[MIRI_V1], TOTALS[MIRI_V2]
    assert v1[0] == pytest.approx(-1.01 + v2[0])
    assert v1[1] == pytest.approx(4.12 + v2[1])


@pytest.mark.parametrize("fn", [MIRI_V1, MIRI_V2])
def test_resolve_shift_applies_the_totals_before_any_table_exists(tmp_path, fn):
    """No consensus table yet: the recorded constant alone, and table_present
    stays True so PipelineMIRI.fix_alignment applies it."""
    from jwst_gc_pipeline.reduction.unified_alignment import resolve_shift
    sh = resolve_shift(fn, "2221", "002", "F2550W", "mirimage", str(tmp_path))
    assert sh.configured and sh.table_present
    assert sh.source == AC.RECORDED_BULK
    assert (sh.total_ra, sh.total_dec) == pytest.approx(TOTALS[fn])


def test_miri_skips_tweakreg_but_nircam_does_not():
    assert AC.table_only_tie("2221", "002", instrument="miri")
    assert not AC.table_only_tie("2221", "002")
    assert AC.inherited_bulk("2221", "002", "mirimage") is None


def test_step0_reads_the_miri_entry_from_the_frame_name(tmp_path):
    from jwst_gc_pipeline.reduction import bulk_offset_step0 as s0
    dec = -28.73
    val, status = s0.recorded_bulk_mas(str(tmp_path), "2221", "002", "F2550W",
                                       "jw02221002002", dec, frame_name=MIRI_V2)
    assert status == s0.BULK_OK
    cosd = np.cos(np.radians(dec))
    assert val == pytest.approx((1.4407 * cosd * 1000.0, 3619.5))


# ---------------------------------------------------------------------------
# Helpers and validation
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("tok,want", [
    ("miri", "miri"), ("MIRI", "miri"), ("mirimage", "miri"),
    ("nis", "niriss"), ("NIRISS", "niriss"),
    ("nircam", "nircam"), ("nrca", "nircam"), ("nrcb3", "nircam"),
    ("nrcalong", "nircam"), ("merged", None), (None, None), ("", None),
])
def test_canonical_instrument(tok, want):
    assert AC.canonical_instrument(tok) == want


@pytest.mark.parametrize("fn,want", [
    (MIRI_V1, "miri"), (NIRCAM_V1, "nircam"),
    ("/a/b/jw02221002001_02101_00001_mirimage_align_o002_crf.fits", "miri"),
    ("jw02221-o002_t001_miri_f2550w_i2d.fits", "miri"),
    ("somefile.fits", None),
])
def test_instrument_from_frame_name(fn, want):
    assert AC.instrument_from_frame_name(fn) == want


@pytest.mark.parametrize("bad", [("MIRI",), ("mirimage",), ()])
def test_instruments_scope_is_validated(bad):
    with pytest.raises(ValueError):
        AC.FieldAlignment(proposal="9999", fields=("001",),
                          reference_frame=AC.VIRAC2, source=AC.RECORDED_BULK,
                          instruments=bad)


@pytest.mark.parametrize("filt,want", [
    ("F2550W", "miri"), ("f770w", "miri"), ("F560W", "miri"), ("F1130W", "miri"),
    ("F480M", None), ("F212N", None), ("F150W2", None), ("F090W", None),
    ("", None), (None, None), ("CLEAR", None),
])
def test_instrument_for_filter(filt, want):
    assert AC.instrument_for_filter(filt) == want


# ---------------------------------------------------------------------------
# Helpers MIRI frames also reach (code review of #1416)
# ---------------------------------------------------------------------------

def test_roll_block_is_judged_by_the_miri_entry():
    """The NIRCam locked entry is not roll_ready; the MIRI RECORDED_BULK entry
    is never blocked."""
    nircam = AC.resolve("2221", "002")
    assert AC.roll_blocked_by_locked_table("2221", "002") == (not nircam.roll_ready)
    assert AC.roll_blocked_by_locked_table("2221", "002", instrument="miri") is False


def test_empty_filter_lookup_reads_the_instrument_from_the_filter(monkeypatch):
    seen = []
    real = AC.resolve

    def spy(proposal_id, field, instrument=None):
        seen.append(instrument)
        return real(proposal_id, field, instrument=instrument)

    monkeypatch.setattr(AC, "resolve", spy)
    AC.empty_filter_allowed("2221", "002", "F2550W")
    AC.empty_filter_allowed("2221", "002", "F212N")
    assert seen == ["miri", None]


def test_only_2221_o002_changes_table_when_asked_as_miri():
    """The retie loop asks each MIRI band as MIRI; for every other entry that
    must name the same table as the unscoped call, or a mixed FILTERS list
    would be refused where it used to run."""
    differ = set()
    for cfg in AC.ALIGNMENT_CONFIG:
        for field in (cfg.fields or ("001",)):
            if (AC.offsets_table_path("/x", cfg.proposal, field)
                    != AC.offsets_table_path("/x", cfg.proposal, field,
                                             instrument="miri")):
                differ.add((cfg.proposal, field))
    assert differ == {("2221", "002")}


def test_roll_is_eligible_but_a_regeneration_does_not_apply_it():
    """The entry's notes: the 2221 o002 roll rows are now eligible for brick
    MIRI, but PipelineMIRI.fix_alignment rolls a frame only for an inherited
    bulk, so a regeneration applies the recorded totals to unrolled frames --
    the configuration they were verified in (job 54094831, 38.7 mas)."""
    import pathlib
    import re
    assert not AC.roll_blocked_by_locked_table("2221", "002", instrument="miri")
    assert AC.roll_blocked_by_locked_table("2221", "002")
    assert AC.inherited_bulk("2221", "002", "mirimage") is None
    src = (pathlib.Path(AC.__file__).parent / "PipelineMIRI.py").read_text()
    calls = [m.start() for m in re.finditer(r"\bensure_roll\w*\(", src)]
    assert len(calls) == 1, "PipelineMIRI gained a roll call: revisit the entry's Roll note"
    guard = src.rfind("if inherited_bulk(proposal_id, field, 'mirimage') is not None:",
                      0, calls[0])
    assert guard != -1 and src.count("\n", guard, calls[0]) <= 4
