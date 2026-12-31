"""The mosaic sky-registration gate as `scripts/release/stage_release.py` runs it.

The measurement has its own tests (`photometry/tests/test_mosaic_sky_registration.py`).
What is under test here is the wiring: that a failed or unverifiable product
refuses the field (NIRCam) or withholds the instrument (MIRI), that the
override is two-factor and leaves its reason on the record, and that
nothing-measured never reads as a pass.

Released mosaics shipped 2-8" off the sky (cloudc v1.1 F182M, m4 v1.1 o003, wd1
v1.0/v1.1 visit 003) past every other gate; this one is the check that would
have refused them.
"""
import importlib.util
import json
from pathlib import Path

import pytest

_SR_PATH = Path(__file__).resolve().parents[3] / "scripts" / "release" / "stage_release.py"
_SPEC = importlib.util.spec_from_file_location("stage_release", _SR_PATH)
sr = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(sr)

_ENV = sr.MOSAIC_SKY_OVERRIDE_ENV


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    monkeypatch.delenv(_ENV, raising=False)
    monkeypatch.delenv(f"{_ENV}_REASON", raising=False)


def _image(filt, kind="science", obs="o002", name=None):
    return {"category": "image", "kind": kind, "filter": filt, "observation": obs,
            "iteration": None, "src": f"/x/{name or filt}_i2d.fits",
            "dest": f"images/{filt}/{name or filt}_i2d.fits", "size_bytes": 1}


def _catalog(filt, obs="o002"):
    return {"category": "catalog", "kind": "catalog_per_filter_vetted", "filter": filt,
            "observation": obs, "iteration": None, "src": f"/x/{filt}_vetted.fits",
            "dest": f"catalogs/{filt}_vetted.fits", "size_bytes": 1}


def _fail(*names):
    """What the gate script writes when it MEASURED a failure (exit 1)."""
    return {"verdict": "FAIL", "failed": list(names or ["F182M r0-0 (3990 mas)"])}


def _run(rc_by_instrument, summary=None):
    calls = []

    def run(instrument, products):
        calls.append((instrument, products))
        return rc_by_instrument.get(instrument, 0), summary
    return run, calls


# ---- which products reach the gate ----------------------------------------------

def test_science_model_residual_and_vetted_catalogs_are_handed_to_the_gate():
    items = [_image("F182M"), _image("F182M", "model", name="F182M_model"),
             _image("F182M", "residual", name="F182M_residual"), _catalog("F182M"),
             {"category": "astrometry", "kind": "offsets", "filter": None,
              "src": "/x/o.csv", "dest": "o.csv"}]
    products = sr.sky_gate_products(items)
    assert sorted((p["kind"], p["image_kind"]) for p in products) == [
        ("catalog", None), ("image", "model"), ("image", "residual"),
        ("image", "science")]
    assert {p["instrument"] for p in products} == {"nircam"}


def test_a_catalog_is_given_the_image_it_ships_beside_for_its_proposal_and_observation():
    items = [_image("F182M", name="jw02221-o002_t001_nircam_clear-f182m-merged"),
             _catalog("F182M")]
    products = {p["kind"]: p for p in sr.sky_gate_products(items)}
    assert products["catalog"]["name_hint"].endswith("jw02221-o002_t001_nircam_clear-f182m-merged_i2d.fits")


def test_the_image_carries_the_catalog_it_must_agree_with():
    """Image vs shipped catalog is the report-only `img_vs_cat` arm; without the
    pairing it cannot be computed (the catalog is still checked as a product)."""
    items = [_image("F182M"), _catalog("F182M")]
    image = next(p for p in sr.sky_gate_products(items) if p["kind"] == "image")
    assert image["partner_catalog"] == "/x/F182M_vetted.fits"


def test_exposures_shipped_with_a_mosaic_are_its_frames_for_the_coverage_check():
    """The coverage report measures the frames the release ships beside each
    mosaic; a mosaic with none shipped carries `None`, and the gate script finds
    its frames the way the release does."""
    mosaic, other = _image("F182M"), _image("F212N")
    exposures = [{"category": "exposure", "kind": "detector_frame",
                  "parent_src": mosaic["src"], "src": f"/x/{n}_crf.fits",
                  "filter": "F182M", "dest": f"exposures/{n}"} for n in ("b", "a")]
    products = {p["filter"]: p for p in sr.sky_gate_products([mosaic, other] + exposures)}
    assert products["F182M"]["frames"] == ["/x/a_crf.fits", "/x/b_crf.fits"]
    assert products["F212N"]["frames"] is None
    assert not any(p["kind"] == "catalog" for p in products.values())


def test_the_coverage_limit_reaches_the_gate_script_through_the_environment(
        tmp_path, monkeypatch):
    """MOSAIC_COVERAGE_LIMIT_PX set for stage_release is the limit the gate
    script sees (the subprocess inherits the environment); unset, as it is by
    default, the script sees none: the coverage check only reports."""
    fake = tmp_path / "check_mosaic_sky_registration.py"
    fake.write_text(
        "import json, os, sys\n"
        "a = sys.argv\n"
        "json.dump({'summary': {'limit': os.environ.get('MOSAIC_COVERAGE_LIMIT_PX')}},\n"
        "          open(a[a.index('--json-out') + 1], 'w'))\n")
    monkeypatch.setattr(sr, "__file__", str(tmp_path / "stage_release.py"))
    monkeypatch.delenv("MOSAIC_COVERAGE_LIMIT_PX", raising=False)
    assert sr.run_mosaic_sky_gate("cloudc", [{"path": "/x/a.fits"}]) == (0, {"limit": None})
    monkeypatch.setenv("MOSAIC_COVERAGE_LIMIT_PX", "40")
    assert sr.run_mosaic_sky_gate("cloudc", [{"path": "/x/a.fits"}]) == (0, {"limit": "40"})


def test_miri_and_nircam_products_are_tagged_for_the_per_instrument_split():
    products = sr.sky_gate_products([_image("F405N"), _image("F770W")])
    assert {(p["filter"], p["instrument"]) for p in products} == {
        ("F405N", "nircam"), ("F770W", "miri")}


# ---- verdicts -------------------------------------------------------------------

def test_a_clean_field_stages_and_records_passed():
    items = [_image("F182M"), _image("F770W")]
    run, calls = _run({})
    kept, withheld, refusal, record = sr.gate_mosaic_sky("cloudc", items, run)
    assert (kept, withheld, refusal) == (items, {}, None)
    assert record["state"] == "passed"
    assert sorted(c[0] for c in calls) == ["miri", "nircam"]


def test_a_nircam_fail_refuses_the_field_and_names_the_override(capsys):
    items = [_image("F182M"), _image("F770W")]
    run, _ = _run({"nircam": 1}, _fail("F182M r0-0 (3990 mas)"))
    kept, withheld, refusal, record = sr.gate_mosaic_sky("cloudc", items, run)
    assert refusal and "REFUSING TO STAGE 'cloudc'" in refusal
    assert "F182M r0-0 (3990 mas)" in refusal
    assert _ENV in refusal and f"{_ENV}_REASON" in refusal
    assert record["state"] == "refused"


@pytest.mark.parametrize("rc", [2, 3, 127])
def test_a_nircam_gate_that_could_not_verify_also_refuses(rc):
    """Exit 2 is 'nothing measurable'; any other code is the gate itself
    failing to run.  Neither is a verified sky registration."""
    run, _ = _run({"nircam": rc})
    _, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert refusal and "could NOT VERIFY" in refusal
    assert record["per_instrument"]["nircam"]["verdict"] == "UNVERIFIED"


def test_a_failing_miri_product_withholds_miri_and_ships_nircam():
    items = [_image("F182M"), _image("F770W")]
    run, _ = _run({"miri": 1}, _fail("F770W r0-0 (2900 mas)"))
    kept, withheld, refusal, record = sr.gate_mosaic_sky("cloudc", items, run)
    assert refusal is None
    assert [it["filter"] for it in kept] == ["F182M"]
    assert "FAILED" in withheld["miri"]
    assert record["state"] == "withheld(miri)"


def test_withholding_everything_is_a_refusal():
    run, _ = _run({"miri": 2})
    _, _, refusal, _ = sr.gate_mosaic_sky("cloudc", [_image("F770W")], run)
    assert refusal and "leaves nothing to ship" in refusal


def test_a_release_with_nothing_the_gate_can_measure_is_not_recorded_as_passed(capsys):
    """Offsets table and nothing else: `not_applicable`, said out loud, not
    `passed`."""
    items = [{"category": "astrometry", "kind": "offsets", "filter": None,
              "src": "/x/o.csv", "dest": "o.csv"}]
    run, calls = _run({})
    kept, _, refusal, record = sr.gate_mosaic_sky("cloudc", items, run)
    assert refusal is None and kept == items and calls == []
    assert record["state"].startswith("not_applicable")
    assert "NOT COVERED" in capsys.readouterr().out


# ---- override -------------------------------------------------------------------

def test_the_override_without_the_flag_does_nothing(monkeypatch):
    monkeypatch.setenv(f"{_ENV}_REASON", "left over from last week")
    state = sr.mosaic_sky_override_state()
    assert state["used"] is False and state["reason"] == ""


def test_an_override_ships_the_field_but_records_the_reason_and_prints_it(
        monkeypatch, capsys):
    monkeypatch.setenv(_ENV, "1")
    monkeypatch.setenv(f"{_ENV}_REASON", "o004 has no VIRAC2 stars; checked by hand")
    run, _ = _run({"nircam": 1}, _fail("F182M r0-0 (3990 mas)"))
    kept, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert refusal is None and len(kept) == 1
    assert record["state"] == "overridden"
    assert record["override"]["reason"] == "o004 has no VIRAC2 stars; checked by hand"
    assert record["per_instrument"]["nircam"]["overridden"] is True
    out = capsys.readouterr().out
    assert "OVERRIDDEN" in out and "checked by hand" in out
    assert "F182M r0-0" in out, "the failure must be printed beside the override"


def test_an_override_with_no_reason_is_named_as_having_none(monkeypatch, capsys):
    monkeypatch.setenv(_ENV, "1")
    run, _ = _run({"nircam": 1}, _fail())
    _, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert refusal is None
    assert record["override"]["reason"] == ""
    assert "NO REASON GIVEN" in capsys.readouterr().out


def test_the_gate_still_runs_when_overridden(monkeypatch):
    """The override demotes the verdict, not the measurement: the failure must
    be on the record."""
    monkeypatch.setenv(_ENV, "1")
    run, calls = _run({"nircam": 1}, _fail())
    sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert [c[0] for c in calls] == ["nircam"]


# ---- exit 1 is a FAIL only when the gate says it measured one ----------------------

_TRACEBACK_SCRIPT = ("import sys\n"
                     "raise ValueError('could not convert string to float')\n")


def _real_run(tmp_path, monkeypatch, script):
    """`run_mosaic_sky_gate` against a stand-in gate script."""
    (tmp_path / "check_mosaic_sky_registration.py").write_text(script)
    monkeypatch.setattr(sr, "__file__", str(tmp_path / "stage_release.py"))
    return lambda instrument, products: sr.run_mosaic_sky_gate("cloudc", products)


def test_a_gate_that_dies_with_a_traceback_exits_1_but_is_not_a_measured_fail(
        tmp_path, monkeypatch):
    """A Python traceback exits 1 -- the code of a measured FAIL.  With no
    summary to say a region was tied off the sky, it is UNVERIFIED ("gate
    crashed or wrote no summary"), still refuses, and says what happened."""
    run = _real_run(tmp_path, monkeypatch, _TRACEBACK_SCRIPT)
    rc, summary = run("nircam", [{"path": "/x/a.fits"}])
    assert rc == 1 and summary is None                  # the raw facts
    _, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert refusal and "REFUSING TO STAGE" in refusal
    assert "crashed or wrote no summary (rc=1)" in refusal
    assert "FAILED" not in refusal and "coherently tied" not in refusal
    entry = record["per_instrument"]["nircam"]
    assert entry["verdict"] == "UNVERIFIED" and entry["rc"] == 1
    assert entry["crashed"] is True and entry["summary"] is None
    assert record["state"] == "refused"


def test_a_crashed_miri_gate_withholds_miri_and_says_it_crashed(tmp_path, monkeypatch):
    run = _real_run(tmp_path, monkeypatch, _TRACEBACK_SCRIPT)
    ok = lambda instrument, products: (                  # noqa: E731
        (0, {"verdict": "PASS"}) if instrument == "nircam" else run(instrument, products))
    _, withheld, refusal, record = sr.gate_mosaic_sky(
        "cloudc", [_image("F182M"), _image("F770W")], ok)
    assert refusal is None
    assert "crashed or wrote no summary (rc=1)" in withheld["miri"]
    assert "FAILED" not in withheld["miri"]
    assert record["per_instrument"]["miri"]["verdict"] == "UNVERIFIED"


def test_exit_1_with_a_summary_that_does_not_say_fail_is_unverified():
    """The aborted-run summary (`aborted`, verdict UNVERIFIED) with the
    traceback's exit 1: crashed, with what it stopped on."""
    summary = {"verdict": "UNVERIFIED", "failed": [], "unverified": [],
               "aborted": {"error": "RuntimeError: boom", "not_run": ["b_i2d.fits"]},
               "unverified_text": "run ended early (RuntimeError: boom); not reached: b_i2d.fits"}
    run, _ = _run({"nircam": 1}, summary)
    _, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert refusal and "crashed or wrote no summary (rc=1)" in refusal
    assert "RuntimeError: boom" in refusal and "FAILED" not in refusal
    assert record["per_instrument"]["nircam"]["verdict"] == "UNVERIFIED"


def test_exit_1_with_a_summary_that_says_fail_is_still_a_fail():
    run, _ = _run({"nircam": 1}, _fail("F182M r0-0 (3990 mas)"))
    _, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert "FAILED" in refusal and "crashed" not in refusal
    entry = record["per_instrument"]["nircam"]
    assert entry["verdict"] == "FAIL" and "crashed" not in entry


def test_a_measured_could_not_verify_is_not_called_a_crash():
    summary = {"verdict": "UNVERIFIED", "failed": [], "unverified": ["a_i2d.fits"],
               "unverified_text": "a_i2d.fits -- img_vs_ref: r0-0 [thin]"}
    run, _ = _run({"nircam": 2}, summary)
    _, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert "could NOT VERIFY" in refusal and "crashed" not in refusal
    assert "r0-0 [thin]" in refusal
    assert "crashed" not in record["per_instrument"]["nircam"]


@pytest.mark.parametrize("rc, summary, verdict, crashed", [
    (0, None, "PASS", False),
    (0, {"verdict": "PASS"}, "PASS", False),
    (1, {"verdict": "FAIL"}, "FAIL", False),
    (1, None, "UNVERIFIED", True),
    (1, {"verdict": "UNVERIFIED"}, "UNVERIFIED", True),
    (1, {"verdict": "PASS"}, "UNVERIFIED", True),
    (1, {}, "UNVERIFIED", True),
    (2, {"verdict": "UNVERIFIED"}, "UNVERIFIED", False),
    (2, None, "UNVERIFIED", True),
    (3, None, "UNVERIFIED", True),
    (127, None, "UNVERIFIED", True),
])
def test_sky_gate_outcome(rc, summary, verdict, crashed):
    assert sr.sky_gate_outcome(rc, summary) == (verdict, crashed)


# ---- the master override ---------------------------------------------------------------

def test_the_master_override_records_that_it_skipped_the_gate_and_why(monkeypatch):
    """`--allow-registration-fail` + `ALLOW_REGISTRATION_FAIL=1` is what skips
    this gate; the record says the override was USED, with the reason it was
    given -- not `used: False` beside `state: skipped(override)`."""
    monkeypatch.setenv("ALLOW_REGISTRATION_FAIL_REASON", "o004 has no VIRAC2 stars")
    rec = sr.skipped_by_master_override_record()
    assert rec["state"] == "skipped(override)"
    assert rec["override"]["used"] is True
    assert rec["override"]["env"] == "ALLOW_REGISTRATION_FAIL"
    assert rec["override"]["reason"] == "o004 has no VIRAC2 stars"
    # the gate's own override was not what skipped it, and is kept apart
    assert rec["own_override"]["env"] == _ENV and rec["own_override"]["used"] is False


def test_the_master_override_with_no_reason_names_the_absence(monkeypatch):
    monkeypatch.delenv("ALLOW_REGISTRATION_FAIL_REASON", raising=False)
    rec = sr.skipped_by_master_override_record()
    assert rec["override"]["used"] is True
    assert "NO REASON GIVEN" in rec["override"]["reason"]
    assert "ALLOW_REGISTRATION_FAIL_REASON" in rec["override"]["reason"]


def test_main_records_the_master_override_through_the_helper():
    src = _SR_PATH.read_text()
    main = src[src.index("\ndef main("):]
    assert "mosaic_sky_gate = (skipped_by_master_override_record() if override else None)" in main
    assert '"override": mosaic_sky_override_state()} if override' not in main


# ---- manifest + main() wiring ----------------------------------------------------

def test_the_manifest_records_the_gate_outcome(tmp_path, monkeypatch):
    from astropy.io import fits
    src = tmp_path / "a_i2d.fits"
    fits.PrimaryHDU().writeto(src)
    items = [{"category": "image", "kind": "science", "src": str(src),
              "dest": "images/F405N/a_i2d.fits", "filter": "F405N",
              "observation": None, "iteration": None,
              "size_bytes": src.stat().st_size}]
    root = tmp_path / "releases"
    monkeypatch.setattr(sr, "GLOBUS_COLLECTION_ROOT", root)
    gate = {"state": "overridden", "override": {"used": True, "reason": "because"},
            "per_instrument": {}}
    field_dir = sr.stage(items, "cloudc", "v9", root, "copy", False, mosaic_sky_gate=gate)
    manifest = json.loads((field_dir / "MANIFEST.json").read_text())
    assert manifest["mosaic_sky_gate"] == gate


def test_main_runs_the_gate_after_the_cheap_gates_and_hands_its_verdict_to_stage():
    src = _SR_PATH.read_text()
    main = src[src.index("\ndef main("):]
    assert "gate_mosaic_sky(" in main
    assert main.index("PHOTOMETRIC-CONTINUITY CHECK") < main.index("gate_mosaic_sky(")
    assert "mosaic_sky_gate=mosaic_sky_gate" in main
    # the two-factor registration override skips it, as it skips the other gates,
    # and the skip is recorded rather than left as None
    assert '"skipped(override)"' in main[:main.index("gate_mosaic_sky(")]


def test_the_subprocess_runs_the_sibling_script_and_reads_its_summary(
        tmp_path, monkeypatch):
    """`run_mosaic_sky_gate` shells out to `check_mosaic_sky_registration.py`
    with the products and reads the summary back from `--json-out`."""
    fake = tmp_path / "check_mosaic_sky_registration.py"
    fake.write_text(
        "import json, sys\n"
        "a = sys.argv\n"
        "products = json.load(open(a[a.index('--products-json') + 1]))\n"
        "json.dump({'summary': {'failed': [p['path'] for p in products]}},\n"
        "          open(a[a.index('--json-out') + 1], 'w'))\n"
        "sys.exit(1)\n")
    monkeypatch.setattr(sr, "__file__", str(tmp_path / "stage_release.py"))
    rc, summary = sr.run_mosaic_sky_gate("cloudc", [{"path": "/x/a.fits"}])
    assert rc == 1 and summary == {"failed": ["/x/a.fits"]}


def test_a_gate_script_that_crashes_without_output_is_unverified_not_pass(
        tmp_path, monkeypatch):
    fake = tmp_path / "check_mosaic_sky_registration.py"
    fake.write_text("import sys\nsys.exit(3)\n")
    monkeypatch.setattr(sr, "__file__", str(tmp_path / "stage_release.py"))
    rc, summary = sr.run_mosaic_sky_gate("cloudc", [{"path": "/x/a.fits"}])
    assert rc == 3 and summary is None
    run = lambda instrument, products: (rc, summary)           # noqa: E731
    _, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert refusal and "could NOT VERIFY" in refusal
    assert "crashed or wrote no summary (rc=3)" in refusal
    assert record["per_instrument"]["nircam"]["crashed"] is True


def test_an_unverified_refusal_names_the_unmeasured_regions_beside_the_override(capsys):
    """An override must not be set blind: the refusal carries the products and
    regions (with their reason) that could not be measured."""
    text = ("jw02221-o002_f182m_i2d.fits -- img_vs_ref: r2-0 [no_tie], r2-1 [thin], "
            "r3-3 [empty]")
    summary = {"unverified": ["jw02221-o002_f182m_i2d.fits"], "unverified_text": text}
    run, _ = _run({"nircam": 2}, summary)
    _, _, refusal, record = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert refusal
    for part in ("r2-0 [no_tie]", "r2-1 [thin]", "r3-3 [empty]",
                 "jw02221-o002_f182m_i2d.fits"):
        assert part in refusal
    assert _ENV in refusal and f"{_ENV}_REASON" in refusal
    # the same text is on the record (through the summary) for the manifest
    assert record["per_instrument"]["nircam"]["summary"]["unverified_text"] == text


def test_a_withheld_miri_unverified_names_the_regions_too(capsys):
    summary = {"unverified": ["miri_f770w_i2d.fits"],
               "unverified_text": "miri_f770w_i2d.fits -- img_vs_ref: r0-0 [thin]"}
    run, _ = _run({"miri": 2}, summary)
    _, withheld, refusal, _ = sr.gate_mosaic_sky(
        "cloudc", [_image("F182M"), _image("F770W")], run)
    assert refusal is None
    assert "r0-0 [thin]" in withheld["miri"]
    assert "r0-0 [thin]" in capsys.readouterr().out


def test_a_measured_fail_does_not_print_the_unverified_block():
    summary = {"verdict": "FAIL", "failed": ["x_i2d.fits"],
               "unverified_text": "x -- r0-0 [thin]"}
    run, _ = _run({"nircam": 1}, summary)
    _, _, refusal, _ = sr.gate_mosaic_sky("cloudc", [_image("F182M")], run)
    assert "Not verified" not in refusal
