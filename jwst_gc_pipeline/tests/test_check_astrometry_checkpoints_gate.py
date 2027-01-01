"""The release gate that makes deferring the frozen-stage checks safe.

Moving the stop out of the chain is only defensible if something refuses the
field before it ships.  These pin that it does, and that it fails CLOSED on
every way of not knowing.
"""
import importlib.util
import json
import os
import pathlib

import pytest

_GATE = (pathlib.Path(__file__).parents[2] / 'scripts' / 'release'
         / 'check_astrometry_checkpoints.py')


def _load():
    spec = importlib.util.spec_from_file_location('_ckpt_gate', _GATE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture
def gate(tmp_path, monkeypatch):
    monkeypatch.setenv('GC_BASEPATH_OVERRIDE', str(tmp_path))
    mod = _load()
    mod.BASE = str(tmp_path)
    return mod


def _write(tmp_path, name, passed, failures=(), unverified_blocking=()):
    d = tmp_path / 'fld' / 'astrometry_checkpoints'
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_text(json.dumps(dict(
        passed=passed, failures=list(failures),
        unverified_blocking=list(unverified_blocking),
        date='2026-08-18T00:00:00Z')))
    return d / name


def _write_correcting(tmp_path, name='checkpoint_m2_F212N_o001_latest.json'):
    """Seed the CORRECTING-stage record a well-formed field always has.

    The frozen stages ask whether the solution moved since the m2 freeze, so a
    field with no m1/m2/m12 record has no freeze for them to have held to and
    the gate refuses it (issue #728).  Tests below are about tokenisation,
    supersession and override REPORTING; they need the field to be well-formed
    in this respect so their own subject is what decides the verdict.
    """
    return _write(tmp_path, name, True)


def test_a_clean_field_passes(gate, tmp_path):
    _write_correcting(tmp_path)
    _write(tmp_path, 'checkpoint_m3_F212N_o001_latest.json', True)
    _write(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', True)
    assert gate.main(['--field', 'fld']) == 0


def test_a_failed_frozen_record_refuses(gate, tmp_path, capsys):
    _write(tmp_path, 'checkpoint_m3_F212N_o001_latest.json', False,
           failures=['F212N visit 1 [m3]: consensus->reference MOVED 30.0 mas'])
    assert gate.main(['--field', 'fld']) == 1
    both = capsys.readouterr()
    assert 'MOVED 30.0 mas' in both.out, both.out
    assert 'REFUSING TO STAGE' in both.err, both.err


def test_a_MEASURED_AND_REFUSED_item_also_refuses(gate, tmp_path, capsys):
    """`passed` is false for a measured-and-refused tie even with no `failures`
    (issue #312).  Reading only `failures` would ship the cloudc 731 mas case."""
    _write(tmp_path, 'checkpoint_m5_F410M_o002_latest.json', False,
           unverified_blocking=['consensus->reference offset 731.0 mas but the '
                                'tie is not trustworthy'])
    assert gate.main(['--field', 'fld']) == 1
    assert '731.0 mas' in capsys.readouterr().out


def test_the_m7_crossfilter_record_is_covered(gate, tmp_path):
    """It has no filter in its name, so a filter-keyed reader skips it -- and it
    is the gate that catches a field whose bands disagree with each other."""
    _write(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', False,
           failures=['F212N vs F405N: 21.4 mas'])
    assert gate.main(['--field', 'fld']) == 1


def test_a_CORRECTING_stage_record_does_not_refuse(gate, tmp_path):
    """m2 raises in place, so an m2 record on disk with passed=false is an
    iteration that was stopped and re-run.  Refusing on it would block a field
    for a pass that has since been superseded."""
    _write(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', False,
           failures=['an m2 iteration that was corrected and re-run'])
    _write(tmp_path, 'checkpoint_m3_F212N_o001_latest.json', True)
    assert gate.main(['--field', 'fld']) == 0


def test_no_records_at_all_refuses(gate, tmp_path):
    """A field that never ran the checkpoint is UNVERIFIED, not verified."""
    (tmp_path / 'fld' / 'astrometry_checkpoints').mkdir(parents=True)
    assert gate.main(['--field', 'fld']) == 3


def test_an_unreadable_record_refuses(gate, tmp_path):
    """Fail closed: a record that cannot be read is not a passing record."""
    p = _write(tmp_path, 'checkpoint_m3_F212N_o001_latest.json', True)
    p.write_text('{not json')
    assert gate.main(['--field', 'fld']) == 2


def test_observations_scope_the_scan(gate, tmp_path):
    _write_correcting(tmp_path)
    _write(tmp_path, 'checkpoint_m3_F212N_o001_latest.json', True)
    _write(tmp_path, 'checkpoint_m3_F212N_o004_latest.json', False,
           failures=['o004 moved'])
    assert gate.main(['--field', 'fld', '--observations', '001']) == 0
    assert gate.main(['--field', 'fld', '--observations', '004']) == 1
    assert gate.main(['--field', 'fld']) == 1, 'unscoped must see both'


def test_a_TOKENISED_record_supersedes_its_untokened_sibling(gate, tmp_path):
    """Obs tokens arrived partway through, so a field carries both spellings and
    the untokened one is frozen at whatever it last wrote.  sickle's untokened
    m3/F187N is from 2026-08-05 and its tokenised one from 2026-08-17; reading
    both refuses the field forever no matter what the current run measured."""
    _write_correcting(tmp_path)
    _write(tmp_path, 'checkpoint_m3_F187N_latest.json', False,
           failures=['a superseded 2026-08-05 pass'])
    _write(tmp_path, 'checkpoint_m3_F187N_o007_latest.json', True)
    assert gate.main(['--field', 'fld']) == 0


def test_an_untokened_record_with_no_sibling_is_still_read(gate, tmp_path):
    """The precedence rule must not become a way to hide a failure: a field with
    only untokened records is still fully checked."""
    _write(tmp_path, 'checkpoint_m3_F212N_latest.json', False,
           failures=['still the only record for this filter'])
    assert gate.main(['--field', 'fld']) == 1


def test_the_crossfilter_records_observation_is_read_as_an_observation(
        gate, tmp_path):
    """The m7 record has no filter slot, so an inverse that expects one reads
    ``_o050`` as the FILTER and the observation as absent.

    ``--observations`` then cannot scope it.  gc2211 quarantines o050 and
    excludes it from the release, and its
    ``checkpoint_m7_crossfilter_o050_latest.json`` carries ``passed: false``:
    the gate was refusing the field on a record it had been told to ignore.
    """
    # One per OBSERVATION: `--observations` scopes the scan before the
    # correcting-record check sees it, so an o001 record would be out of scope
    # for both runs below and each would refuse for want of a freeze.
    _write_correcting(tmp_path, 'checkpoint_m2_F212N_o023_latest.json')
    _write_correcting(tmp_path, 'checkpoint_m2_F212N_o050_latest.json')
    _write(tmp_path, 'checkpoint_m7_crossfilter_o023_latest.json', True)
    _write(tmp_path, 'checkpoint_m7_crossfilter_o050_latest.json', False,
           failures=['the quarantined observation'])
    assert gate.main(['--field', 'fld', '--observations', '023']) == 0
    assert gate.main(['--field', 'fld', '--observations', '050']) == 1
    assert gate.main(['--field', 'fld']) == 1, 'unscoped must see both'


def test_a_tokenised_crossfilter_record_supersedes_its_untokened_sibling(
        gate, tmp_path):
    """Same rule as the per-filter one, and it could not fire while the two
    names parsed to different filters -- quintuplet holds an untokened m7
    record from 2026-08-02 beside its o003 successor from 2026-08-16."""
    _write_correcting(tmp_path)
    _write(tmp_path, 'checkpoint_m7_crossfilter_latest.json', False,
           failures=['a superseded 2026-08-02 verdict'])
    _write(tmp_path, 'checkpoint_m7_crossfilter_o003_latest.json', True)
    assert gate.main(['--field', 'fld']) == 0


def test_a_shared_tree_proposal_record_is_read(gate, tmp_path):
    """ngc6334's two proposals share one record directory and are told apart by
    ``_j{proposal}`` (``naming.perframe_obs_token``).  An inverse that knows
    only ``_o<digits>`` does not match the name at all, and an unparseable name
    is SKIPPED -- so the failure below was invisible to the gate."""
    _write(tmp_path, 'checkpoint_m3_F212N_j7213_latest.json', False,
           failures=['7213 moved'])
    assert gate.main(['--field', 'fld']) == 1


def test_a_shared_tree_record_supersedes_its_untokened_sibling(gate, tmp_path):
    """``_j`` names which run wrote the record, exactly as an obs token does."""
    _write_correcting(tmp_path)
    _write(tmp_path, 'checkpoint_m3_F212N_latest.json', False,
           failures=['a superseded untokened verdict'])
    _write(tmp_path, 'checkpoint_m3_F212N_j7213_latest.json', True)
    assert gate.main(['--field', 'fld']) == 0


def test_a_joint_registration_record_is_in_scope_for_either_observation(
        gate, tmp_path):
    """A joint registration writes both observations into one token
    (``_o002-998``); it describes each of them.  Requiring the whole token to
    appear in ``--observations`` would drop the only record covering an
    observation that IS shipping."""
    _write(tmp_path, 'checkpoint_m3_F212N_o002-998_latest.json', False,
           failures=['the joint registration moved'])
    assert gate.main(['--field', 'fld', '--observations', '002']) == 1
    assert gate.main(['--field', 'fld', '--observations', '998']) == 1
    assert gate.main(['--field', 'fld', '--observations', '007']) == 3


def test_precedence_is_per_FILTER_not_per_field(gate, tmp_path):
    """One filter having a tokenised record must not silence another filter's
    untokened one."""
    _write(tmp_path, 'checkpoint_m3_F212N_o007_latest.json', True)
    _write(tmp_path, 'checkpoint_m3_F405N_latest.json', False,
           failures=['a different filter, no tokenised sibling'])
    assert gate.main(['--field', 'fld']) == 1


# ---------------------------------------------------------------------------
# a verdict on products that no longer exist is not a verdict on these ones
# ---------------------------------------------------------------------------

def _dated(tmp_path, name, passed, date, failures=(), context=None):
    p = _write(tmp_path, name, passed, failures=failures)
    rec = json.loads(p.read_text())
    rec['date'] = date
    if context is not None:
        rec['context'] = context
    p.write_text(json.dumps(rec))
    return p


def test_a_frozen_record_older_than_the_current_m2_is_SUPERSEDED(gate, tmp_path,
                                                                 capsys):
    """m2 rewrites the offsets table and the field is re-reduced from it, so a
    frozen verdict older than the newest m2 was measured on products that no
    longer exist.

    Live: arches's only frozen record is an m3/F212N from 2026-08-02 saying an
    exposure is 11.94 mas off consensus, while its m2 for the same filter last
    ran 2026-08-16 -- fourteen days and many re-reductions later.  Reading that
    as "this field FAILS" asserts a defect in products it never saw.
    """
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-16T08:38:49Z')
    _dated(tmp_path, 'checkpoint_m3_F212N_latest.json', False,
           '2026-08-02T07:00:25Z', failures=['11.94 mas off the visit consensus'])
    assert gate.main(['--field', 'fld']) == 3
    both = capsys.readouterr()
    assert 'SUPERSEDED' in both.out, both.out
    assert 'not a statement about what is on disk now' in both.out, both.out
    assert 'no verdict on the CURRENT products' in both.err, both.err


def test_a_superseded_record_does_not_become_a_PASS(gate, tmp_path):
    """The whole point of rc 3: superseded is not clean.  A field whose frozen
    stages have not run since its last m2 is unverified, and unverified does not
    ship."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m3_F212N_latest.json', True,
           '2026-08-02T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 3


def test_a_CURRENT_failure_outranks_a_superseded_one(gate, tmp_path):
    """rc 1 beats rc 3: a real failure on the current products is the more
    specific verdict, and burying it under "unverified" would understate it."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-10T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m3_F212N_o001_latest.json', False,
           '2026-08-02T00:00:00Z', failures=['superseded'])
    _dated(tmp_path, 'checkpoint_m5_F405N_o001_latest.json', False,
           '2026-08-12T00:00:00Z', failures=['measured on the current products'])
    assert gate.main(['--field', 'fld']) == 1


def test_a_frozen_record_NEWER_than_its_m2_is_current(gate, tmp_path):
    """The ordinary case, and the one that must not be swept into 'superseded':
    brick's m5/F200W is a day newer than the newest m2 for that filter, so its
    2.3 mas is a live verdict and the field is refused on it."""
    _dated(tmp_path, 'checkpoint_m2_F200W_latest.json', True,
           '2026-07-22T13:16:17Z')
    _dated(tmp_path, 'checkpoint_m5_F200W_latest.json', False,
           '2026-07-23T20:14:42Z', failures=['MOVED 2.30 mas since the m2 freeze'])
    assert gate.main(['--field', 'fld']) == 1


def test_staleness_is_judged_per_FILTER_not_per_field(gate, tmp_path):
    """One filter's m2 re-running must not supersede another filter's frozen
    verdict -- the filters are reduced and cataloged independently."""
    _dated(tmp_path, 'checkpoint_m2_F115W_o004_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m2_F200W_latest.json', True,
           '2026-07-22T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m5_F200W_latest.json', False,
           '2026-07-23T00:00:00Z', failures=['still current for F200W'])
    assert gate.main(['--field', 'fld']) == 1


def test_the_crossfilter_record_is_judged_against_its_observations_newest_m2(
        gate, tmp_path):
    """It has no filter of its own, so it has no per-filter baseline; its
    observation's newest m2 (any filter) is what can supersede it (#1237)."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', False,
           '2026-08-02T00:00:00Z', failures=['F212N vs F405N: 21.4 mas'])
    assert gate.main(['--field', 'fld']) == 3


# --------------------- m7 cross-filter staleness is per observation (#1237)

def test_another_observations_m2_does_not_supersede_a_crossfilter_failure(
        gate, tmp_path, capsys):
    """o004 re-ran m2 after o001's m7 cross-filter check failed.  The o001
    record is about o001's products and must still be graded."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-01T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', False,
           '2026-08-02T00:00:00Z', failures=['F212N vs F405N: 21.4 mas'])
    _dated(tmp_path, 'checkpoint_m2_F212N_o004_latest.json', True,
           '2026-08-16T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1


def test_the_same_observations_newer_m2_still_supersedes_it(gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', False,
           '2026-08-02T00:00:00Z', failures=['stale'])
    assert gate.main(['--field', 'fld']) == 3


def test_a_crossfilter_record_is_superseded_by_an_m2_of_any_filter_of_its_obs(
        gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F410M_o001_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', False,
           '2026-08-02T00:00:00Z', failures=['stale'])
    assert gate.main(['--field', 'fld']) == 3


def test_a_joint_token_crossfilter_record_uses_either_observations_m2(
        gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-08-01T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m2_F212N_o998_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o002-998_latest.json', False,
           '2026-08-02T00:00:00Z', failures=['stale via o998'])
    assert gate.main(['--field', 'fld']) == 3


def _crossfilter(tmp_path, name, passed, date, anchor, filters, failures=()):
    """An m7 cross-filter record that names the filters it compared, the way
    ``cataloging._run_crossfilter_astrom_checkpoint`` writes it."""
    p = _dated(tmp_path, name, passed, date, failures=failures)
    rec = json.loads(p.read_text())
    rec['anchor_filter'] = anchor
    rec['filters'] = [{'filtername': f} for f in filters]
    p.write_text(json.dumps(rec))
    return p


def test_another_INSTRUMENTS_m2_does_not_supersede_a_crossfilter_failure(
        gate, tmp_path, capsys):
    """gc-treasury, 2026-12-10: the MIRI F770W m2 of 12-07 was the newest m2 of
    o046/o063/o073/o079/o080/o112, so seven NIRCam F212N-vs-F480M failures
    read SUPERSEDED although no NIRCam frame had been re-reduced.  A record
    that names its filters is dated against those filters' m2 only."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o046_latest.json', True,
           '2026-11-06T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m2_F480M_o046_latest.json', True,
           '2026-11-06T00:00:00Z')
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_nrca_o046_latest.json',
                 False, '2026-11-09T00:17:38Z', 'F212N', ['F480M'],
                 failures=['F480M vs anchor F212N: bulk offset 5.06 mas > 5.0 mas'])
    _dated(tmp_path, 'checkpoint_m2_F770W_o046_latest.json', True,
           '2026-12-07T14:13:21Z')
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert 'FAILED m7_crossfilter/nrca/o046' in out, out
    assert 'SUPERSEDED m7_crossfilter' not in out, out


def test_a_newer_m2_of_one_of_its_OWN_filters_still_supersedes_it(gate,
                                                                 tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o046_latest.json', True,
           '2026-11-06T00:00:00Z')
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_nrca_o046_latest.json',
                 False, '2026-11-09T00:17:38Z', 'F212N', ['F480M'],
                 failures=['stale'])
    _dated(tmp_path, 'checkpoint_m2_F480M_o046_latest.json', True,
           '2026-12-07T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 3


def test_a_mixed_filter_m2_counts_as_one_of_its_own(gate, tmp_path):
    """``checkpoint_m2_all_...`` measures every filter at once."""
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', False,
                 '2026-08-02T00:00:00Z', 'F212N', ['F405N'], failures=['stale'])
    _dated(tmp_path, 'checkpoint_m2_all_o001_latest.json', True,
           '2026-08-16T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 3


def test_another_instruments_unapplied_m2_is_not_pinned_on_a_crossfilter_record(
        gate, tmp_path, capsys):
    """The m2 a cross-filter record stands on is that of its own filters, so a
    MIRI m2 with outstanding corrections is not reported as having been run
    past by a NIRCam cross-filter record written after it."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o046_latest.json', True,
           '2026-11-06T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m2_F480M_o046_latest.json', True,
           '2026-11-06T00:00:00Z')
    _m2(tmp_path, 'checkpoint_m2_F770W_o046_latest.json', '2026-11-07T00:00:00Z',
        [_corr(12.0, -9.0, filtername='F770W', module='mirimage')])
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_nrca_o046_latest.json',
                 True, '2026-11-09T00:17:38Z', 'F212N', ['F480M'])
    gate.main(['--field', 'fld'])
    out = capsys.readouterr().out
    assert 'CORRECTIONS NEVER APPLIED m2/F770W/o046' not in out, out


def test_a_newer_m2_of_its_ANCHOR_filter_supersedes_it(gate, tmp_path):
    """The anchor is one of the filters it compared, though it is not in
    ``filters``."""
    _dated(tmp_path, 'checkpoint_m2_F480M_o046_latest.json', True,
           '2026-11-06T00:00:00Z')
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_nrca_o046_latest.json',
                 False, '2026-11-09T00:17:38Z', 'F212N', ['F480M'],
                 failures=['stale'])
    _dated(tmp_path, 'checkpoint_m2_F212N_o046_latest.json', True,
           '2026-12-07T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 3


def test_an_own_filter_m2_of_ANOTHER_observation_does_not_supersede_it(
        gate, tmp_path):
    """Restricting to its own filters must not drop the per-observation rule
    of #1237."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o046_latest.json', True,
           '2026-11-06T00:00:00Z')
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_nrca_o046_latest.json',
                 False, '2026-11-09T00:17:38Z', 'F212N', ['F480M'],
                 failures=['F480M vs anchor F212N: bulk offset 5.06 mas'])
    _dated(tmp_path, 'checkpoint_m2_F212N_o047_latest.json', True,
           '2026-12-07T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1


def test_a_joint_token_m2_of_an_own_filter_supersedes_it(gate, tmp_path):
    """``checkpoint_m2_F212N_o046-998`` re-reduced o046's F212N frames."""
    _dated(tmp_path, 'checkpoint_m2_F480M_o046_latest.json', True,
           '2026-11-06T00:00:00Z')
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_nrca_o046_latest.json',
                 False, '2026-11-09T00:17:38Z', 'F212N', ['F480M'],
                 failures=['stale'])
    _dated(tmp_path, 'checkpoint_m2_F212N_o046-998_latest.json', True,
           '2026-12-07T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 3


def test_a_joint_token_m2_governs_a_joint_token_crossfilter_record(
        gate, tmp_path, capsys):
    """sickle: ``m7_crossfilter_o001-002`` stands on the joint
    ``m2_F770W_o001-002``, not on an older single-observation m2 that still
    lists corrections."""
    _m2(tmp_path, 'checkpoint_m2_F770W_o002_latest.json', '2026-09-03T00:00:00Z',
        [_corr(12.0, -9.0, filtername='F770W', module='mirimage')])
    _m2(tmp_path, 'checkpoint_m2_F770W_o001-002_latest.json',
        '2026-09-04T00:00:00Z', [])
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_o001-002_latest.json',
                 True, '2026-09-05T00:00:00Z', 'F1500W', ['F1130W', 'F770W'])
    gate.main(['--field', 'fld'])
    out = capsys.readouterr().out
    assert 'CORRECTIONS NEVER APPLIED m2/F770W/o002' not in out, out


def test_with_no_m2_of_its_own_filters_nothing_governs_it(gate, tmp_path,
                                                         capsys):
    """Not the field's newest m2 either: that is another instrument's here."""
    _m2(tmp_path, 'checkpoint_m2_F770W_o046_latest.json', '2026-11-07T00:00:00Z',
        [_corr(12.0, -9.0, filtername='F770W', module='mirimage')])
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_nrca_o046_latest.json',
                 True, '2026-11-09T00:17:38Z', 'F212N', ['F480M'])
    gate.main(['--field', 'fld'])
    out = capsys.readouterr().out
    assert 'CORRECTIONS NEVER APPLIED m2/F770W/o046' not in out, out


def test_the_NEWEST_own_filter_m2_governs_it(gate, tmp_path, capsys):
    """An older own-filter m2 whose corrections a later m2 answered is not
    the one the record stands on."""
    _m2(tmp_path, 'checkpoint_m2_F212N_o046_latest.json', '2026-11-05T00:00:00Z',
        [_corr(12.0, -9.0, filtername='F212N', module='nrca1')])
    _m2(tmp_path, 'checkpoint_m2_F480M_o046_latest.json', '2026-11-06T00:00:00Z',
        [])
    _crossfilter(tmp_path, 'checkpoint_m7_crossfilter_nrca_o046_latest.json',
                 True, '2026-11-09T00:17:38Z', 'F212N', ['F480M'])
    gate.main(['--field', 'fld'])
    out = capsys.readouterr().out
    assert 'CORRECTIONS NEVER APPLIED m2/F212N/o046' not in out, out


def test_a_malformed_filters_field_falls_back_instead_of_raising(gate,
                                                                tmp_path):
    p = _dated(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', False,
               '2026-08-02T00:00:00Z', failures=['stale'])
    rec = json.loads(p.read_text())
    rec['filters'] = 5
    p.write_text(json.dumps(rec))
    _dated(tmp_path, 'checkpoint_m2_F410M_o001_latest.json', True,
           '2026-08-16T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 3


def test_an_obsless_crossfilter_record_falls_back_to_the_fields_newest_m2(
        gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o004_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_latest.json', False,
           '2026-08-02T00:00:00Z', failures=['no observation'])
    assert gate.main(['--field', 'fld']) == 3


def test_a_field_that_NEVER_ran_a_frozen_stage_says_so(gate, tmp_path, capsys):
    """rc 3 covers two states, and they are different situations for whoever
    picks the field up.

    sgrb2 has 33 m2 records and no frozen record at all.  Telling it that "all 0
    frozen record(s) predate the field's newest m2, so they describe products
    that have since been re-reduced" states two things that are not true of it:
    nothing predates anything and nothing describes anything."""
    _write(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True)
    assert gate.main(['--field', 'fld']) == 3
    err = capsys.readouterr().err
    assert 'NEVER RUN' in err, err
    assert 'predate' not in err, err


def test_SUPERSEDED_records_get_the_supersession_message_not_the_other_one(
        gate, tmp_path, capsys):
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m3_F212N_latest.json', True,
           '2026-08-02T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 3
    err = capsys.readouterr().err
    assert 'predate' in err, err
    assert 'NEVER RUN' not in err, err


def test_a_superseded_record_does_not_condemn_a_field_whose_CURRENT_ones_pass(
        gate, tmp_path):
    """The positive case the supersession rule exists for, and the combination
    the other tests miss: a stale record sitting beside current ones that pass.

    Live: quintuplet (12 frozen, 1 superseded) and sgra (12 frozen, 4
    superseded) both pass today.  Refusing on the presence of a stale record
    would flip both to REFUSE, which is the failure this rule was written to
    prevent rather than to cause."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-10T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m3_F212N_latest.json', False,
           '2026-08-02T00:00:00Z', failures=['superseded, and it FAILED'])
    _dated(tmp_path, 'checkpoint_m5_F212N_o001_latest.json', True,
           '2026-08-12T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0


def test_the_summary_is_printed_before_the_verdict_that_cites_it(tmp_path):
    """stdout and stderr interleave by order of printing on a terminal, so a
    verdict quoting counts printed after it reads backwards.

    Run as a SUBPROCESS with the two streams MERGED (`stderr=STDOUT`).  capsys
    keeps them apart and `capture_output=True` gives them separate pipes, so
    neither can see the ordering this is about -- and without the explicit
    flush, stdout is block-buffered down a pipe and lands after stderr.
    """
    import subprocess
    import sys as _sys
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-16T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m3_F212N_latest.json', True,
           '2026-08-02T00:00:00Z')
    # Prepend this WORKTREE's root to PYTHONPATH: an editable install resolves
    # `import jwst_gc_pipeline` to wherever it was `pip install -e`'d (usually
    # the main checkout), not this worktree, so a bare subprocess would import
    # the gate script's own `jwst_gc_pipeline.photometry.visit_consensus`
    # import from the wrong tree (memory: worktree-script-imports-main-checkout).
    _repo_root = str(_GATE.parents[2])
    _pythonpath = os.pathsep.join(
        p for p in (_repo_root, os.environ.get('PYTHONPATH')) if p)
    env = dict(os.environ, GC_BASEPATH_OVERRIDE=str(tmp_path),
              PYTHONPATH=_pythonpath)
    r = subprocess.run([_sys.executable, str(_GATE), '--field', 'fld'],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, env=env, stdin=subprocess.DEVNULL)
    assert 'superseded)' in r.stdout, r.stdout
    assert 'REFUSING' in r.stdout, r.stdout
    assert r.stdout.index('superseded)') < r.stdout.index('REFUSING'), (
        f'the counts must be readable above the verdict that cites them:\n'
        f'{r.stdout}')


# ---------------------------------------------------------------------------
# whether the run STOPPED at the gate or walked past it (issue #258)
# ---------------------------------------------------------------------------

def _write_with_override(tmp_path, name, override):
    """A failed frozen record carrying (or lacking) a `gate_override` block."""
    d = tmp_path / 'fld' / 'astrometry_checkpoints'
    d.mkdir(parents=True, exist_ok=True)
    doc = dict(passed=False,
               failures=["F200W visit 2 [m5]: exposure MOVED 2.30 mas"],
               unverified_blocking=[], date='2026-08-18T00:00:00Z')
    if override is not _ABSENT:
        doc['gate_override'] = override
    (d / name).write_text(json.dumps(doc))
    return d / name


_ABSENT = object()


def test_an_overridden_failure_says_the_run_continued(gate, tmp_path, capsys):
    """`passed: false` alone cannot say whether the chain stopped here.  Both
    states produced identical records until the override was recorded, which is
    why issue #258 could not be answered from disk two weeks later."""
    _write_with_override(tmp_path, 'checkpoint_m5_F200W_o001_latest.json',
                         dict(env='ALLOW_LATE_STAGE_ASTROM_SHIFT', used=True,
                              reason='transient, m6/m7 green',
                              reason_env='ALLOW_LATE_STAGE_ASTROM_SHIFT_REASON',
                              enforcement='release'))
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert 'ALLOW_LATE_STAGE_ASTROM_SHIFT=1 was set' in out, out
    assert 'transient, m6/m7 green' in out, out


def test_an_unjustified_override_is_named_as_such(gate, tmp_path, capsys):
    """CLAUDE.md requires written justification for this override.  An override
    with none is the state to surface, not to render as a blank line."""
    _write_with_override(tmp_path, 'checkpoint_m5_F200W_o001_latest.json',
                         dict(env='ALLOW_LATE_STAGE_ASTROM_SHIFT', used=True,
                              reason='',
                              reason_env='ALLOW_LATE_STAGE_ASTROM_SHIFT_REASON',
                              enforcement='release'))
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert 'NO JUSTIFICATION RECORDED' in out, out
    assert 'ALLOW_LATE_STAGE_ASTROM_SHIFT_REASON' in out, out


def test_a_failure_that_stopped_the_run_is_not_reported_as_overridden(
        gate, tmp_path, capsys):
    _write_with_override(tmp_path, 'checkpoint_m5_F200W_o001_latest.json',
                         dict(env='ALLOW_LATE_STAGE_ASTROM_SHIFT', used=False,
                              reason='',
                              reason_env='ALLOW_LATE_STAGE_ASTROM_SHIFT_REASON',
                              enforcement='stage'))
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert 'was set' not in out, out
    assert 'NO JUSTIFICATION RECORDED' not in out, out


def test_a_record_predating_the_field_says_it_cannot_answer(gate, tmp_path,
                                                            capsys):
    """Every record written before this change lacks the field.  Reporting that
    as "not overridden" would assert something the file does not say -- and the
    one record this was built for, brick m5 F200W, is exactly such a file."""
    _write_with_override(tmp_path, 'checkpoint_m5_F200W_o001_latest.json',
                         _ABSENT)
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert 'not recorded' in out, out
    assert 'was set' not in out, out


# ---------------------------------------------------------------------------
# an OVERRIDDEN PASS (issue #581)
#
# The block above lives inside the `failed` loop.  ASTROM_CHECKPOINT_WARN_ONLY
# never produces a record that reaches it: the raise is demoted, so the record
# is written `passed: true`, and a correcting stage is skipped before it enters
# any list.  arches ran that way and this gate printed "0 FAILED", exit 0.
# ---------------------------------------------------------------------------

def _warn_only(reason='arches F323N: 4.02/4.00 mas against a 4.0 floor'):
    return dict(env='ASTROM_CHECKPOINT_WARN_ONLY', used=True, reason=reason,
                reason_env='ASTROM_CHECKPOINT_WARN_ONLY_REASON',
                enforcement='release')


def _write_passing_with_override(tmp_path, name, override, date=None):
    d = tmp_path / 'fld' / 'astrometry_checkpoints'
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_text(json.dumps(dict(
        passed=True, correcting=name.startswith('checkpoint_m2'),
        failures=[], unverified_blocking=[],
        date=date or '2026-08-18T00:00:00Z', gate_override=override)))
    return d / name


def test_an_overridden_CORRECTING_record_is_reported(gate, tmp_path, capsys):
    """The arches case verbatim: an m2 record, passed, demoted.  m2 is skipped
    before the gate builds any list, so nothing here reported it at all."""
    _write_passing_with_override(tmp_path,
                                 'checkpoint_m2_F323N_o001_latest.json',
                                 _warn_only())
    _write(tmp_path, 'checkpoint_m3_F323N_o001_latest.json', True)
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'OVERRIDDEN m2/F323N/o001' in out, out
    assert 'ASTROM_CHECKPOINT_WARN_ONLY=1 was set' in out, out
    assert '4.02/4.00 mas against a 4.0 floor' in out, out


def test_an_overridden_PASSING_frozen_record_is_reported(gate, tmp_path,
                                                         capsys):
    """`passed: true` kept it out of the `failed` loop, which is the only place
    the block was printed."""
    _write_correcting(tmp_path)
    _write_passing_with_override(tmp_path,
                                 'checkpoint_m5_F200W_o001_latest.json',
                                 _warn_only(reason=''))
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'OVERRIDDEN m5/F200W/o001' in out, out
    assert 'NO JUSTIFICATION RECORDED' in out, out
    assert 'ASTROM_CHECKPOINT_WARN_ONLY_REASON' in out, out


def test_reporting_an_overridden_pass_does_not_change_the_verdict(gate,
                                                                  tmp_path):
    """Whether an overridden pass should REFUSE is a policy question this
    change does not answer.  Pinned so the reporting cannot quietly become a
    gate, and so the reverse -- a real failure going green because it also
    carries an override -- cannot happen either."""
    _write_correcting(tmp_path)
    _write_passing_with_override(tmp_path,
                                 'checkpoint_m3_F212N_o001_latest.json',
                                 _warn_only())
    assert gate.main(['--field', 'fld']) == 0
    _write(tmp_path, 'checkpoint_m5_F200W_o001_latest.json', False,
           failures=['F200W visit 2 [m5]: exposure MOVED 2.30 mas'])
    assert gate.main(['--field', 'fld']) == 1


def test_a_clean_pass_is_not_reported_as_overridden(gate, tmp_path, capsys):
    _write_correcting(tmp_path)
    _write_passing_with_override(tmp_path,
                                 'checkpoint_m3_F212N_o001_latest.json',
                                 None)
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'OVERRIDDEN' not in out, out


def test_an_overridden_SUPERSEDED_record_is_left_to_the_superseded_line(
        gate, tmp_path, capsys):
    """A record the newest m2 has superseded describes products that no longer
    exist; repeating its waiver as live would send someone after a run that has
    been re-reduced away."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-08-20T00:00:00Z')
    _write_passing_with_override(tmp_path,
                                 'checkpoint_m5_F212N_o001_latest.json',
                                 _warn_only(), date='2026-08-02T00:00:00Z')
    gate.main(['--field', 'fld'])
    out = capsys.readouterr().out
    assert 'SUPERSEDED m5/F212N/o001' in out, out
    assert 'OVERRIDDEN m5' not in out, out


def test_an_overridden_FAILURE_is_still_reported_once(gate, tmp_path, capsys):
    """The `failed` loop already names it; the new block must not print it a
    second time."""
    _write_with_override(tmp_path, 'checkpoint_m5_F200W_o001_latest.json',
                         _warn_only())
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert out.count('ASTROM_CHECKPOINT_WARN_ONLY=1 was set') == 1, out
    assert 'OVERRIDDEN' not in out, out


# ---------------------------------------------------------------------------
# m2 measured corrections and nothing applied them (issue #746)
# ---------------------------------------------------------------------------

def _m2(tmp_path, name, date, corrections, floor_mas=0.0, passed=True,
        pooling=None):
    """A correcting-stage record carrying what m2 measured.

    ``pooling`` is the ``record['pooling']`` block m2 writes when it pools the
    per-detector corrections to the offsets table's granularity; omitted, the
    record has none.
    """
    d = tmp_path / 'fld' / 'astrometry_checkpoints'
    d.mkdir(parents=True, exist_ok=True)
    doc = dict(
        stage='m2', passed=passed, correcting=True, failures=[],
        unverified_blocking=[], date=date, corrections=list(corrections),
        tolerances=dict(correction_floor_mas=floor_mas,
                        correction_floor_source='default'))
    if pooling is not None:
        doc['pooling'] = pooling
    (d / name).write_text(json.dumps(doc))
    return d / name


def _corr(dra, ddec, source='m2 visit-consensus', **kw):
    c = dict(visit='jw01905001001', exposure=2, module='nrca1',
             filtername='F115W', dra_onsky_mas=dra, ddec_onsky_mas=ddec,
             source=source)
    c.update(kw)
    return c


def test_m2_corrections_the_chain_ran_past_are_REFUSED(gate, tmp_path, capsys):
    """wd1, live on 2026-09-04: eleven m2 records from 30-31 August holding 523
    corrections between them, `_crf` still dated 1 July, and m3..m6 records from
    2-4 September.  Every frozen record is NEWER than its m2, so none is
    superseded and the field reads clean -- while the solution those stages
    certify as unmoved is the one m2 said to move."""
    _m2(tmp_path, 'checkpoint_m2_F115W_o001_latest.json', '2026-08-30T20:51:39Z',
        [_corr(7.89, -4.04), _corr(-11.2, 3.1)])
    _dated(tmp_path, 'checkpoint_m3_F115W_o001_latest.json', True,
           '2026-09-02T06:13:48Z')
    assert gate.main(['--field', 'fld']) == 1
    both = capsys.readouterr()
    assert 'CORRECTIONS NEVER APPLIED m2/F115W/o001' in both.out, both.out
    assert '2 correction(s)' in both.out, both.out
    assert 'MEASURED and never applied' in both.err, both.err


def test_the_post_regeneration_m2_record_is_a_PASS(gate, tmp_path):
    """The sanctioned flow ends with m2 re-run on the regenerated frames, and
    that record carries no corrections.  The rule must not fire on the state it
    is asking for, or every correctly-remediated field is refused forever."""
    _m2(tmp_path, 'checkpoint_m2_F115W_o001_latest.json', '2026-09-01T00:00:00Z',
        [])
    _dated(tmp_path, 'checkpoint_m3_F115W_o001_latest.json', True,
           '2026-09-02T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0


def test_SUB_FLOOR_corrections_do_not_refuse(gate, tmp_path):
    """m2 writes its record BEFORE the correction floor filters the list, so a
    field with a standing floor passes and goes on with a non-empty
    `corrections` -- cloudc and sgrc sit at 8.0 mas (`m2_correction_floors`).
    Reading the raw list would refuse them for being in the state they are
    supposed to be in."""
    _m2(tmp_path, 'checkpoint_m2_F182M_o002_latest.json', '2026-09-01T00:00:00Z',
        [_corr(3.0, 2.0), _corr(-1.5, 0.5)], floor_mas=8.0)
    _dated(tmp_path, 'checkpoint_m3_F182M_o002_latest.json', True,
           '2026-09-02T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0


def test_the_reference_TIE_is_never_floored_away(gate, tmp_path, capsys):
    """The floor is for per-detector terms the module-locked table cannot
    express; a rigid whole-consensus tie onto the reference catalog is not one
    of those, and `cataloging._is_whole_consensus_shift` exempts it.  Flooring
    it here would let an absolute frame error up to the floor through with
    nothing downstream to catch it -- a common-mode shift moves every band
    equally, so the m7 cross-band gate sees agreement."""
    _m2(tmp_path, 'checkpoint_m2_F182M_o002_latest.json', '2026-09-01T00:00:00Z',
        [_corr(4.0, 2.0, source='m2 consensus->reference (contrast>2900)')],
        floor_mas=8.0)
    _dated(tmp_path, 'checkpoint_m3_F182M_o002_latest.json', True,
           '2026-09-02T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    assert 'consensus->reference' in capsys.readouterr().out


def test_an_UNREADABLE_correction_magnitude_is_counted_not_dropped(gate,
                                                                   tmp_path):
    """A correction with no finite on-sky magnitude cannot be shown to be
    sub-floor.  `cataloging._floor_actionable_corrections` raises on it for the
    same reason: a reader that drops what it cannot measure reports a clean
    field on the strength of a broken record."""
    _m2(tmp_path, 'checkpoint_m2_F182M_o002_latest.json', '2026-09-01T00:00:00Z',
        [_corr(None, None), _corr(float('nan'), 1.0)], floor_mas=8.0)
    _dated(tmp_path, 'checkpoint_m3_F182M_o002_latest.json', True,
           '2026-09-02T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1


def test_a_stopped_field_awaiting_regeneration_still_reads_rc3(gate, tmp_path):
    """m2 corrected and STOPPED is the correct behaviour, and it already has a
    verdict: the frozen records predate the new m2, so they are superseded and
    the field is unverified (rc 3).  This rule is about the chain that went ON,
    so it must not restate the stopped case as a failure."""
    _dated(tmp_path, 'checkpoint_m3_F115W_o001_latest.json', True,
           '2026-08-20T00:00:00Z')
    _m2(tmp_path, 'checkpoint_m2_F115W_o001_latest.json', '2026-09-01T00:00:00Z',
        [_corr(7.89, -4.04)])
    assert gate.main(['--field', 'fld']) == 3


def test_the_rule_is_keyed_per_FILTER(gate, tmp_path, capsys):
    """The filters are cataloged independently, so one filter's unapplied
    corrections must refuse the field without being attributed to a filter whose
    m2 came back clean."""
    _m2(tmp_path, 'checkpoint_m2_F115W_o001_latest.json', '2026-09-01T00:00:00Z',
        [_corr(7.89, -4.04)])
    _m2(tmp_path, 'checkpoint_m2_F405N_o001_latest.json', '2026-09-01T00:00:00Z',
        [])
    _dated(tmp_path, 'checkpoint_m3_F115W_o001_latest.json', True,
           '2026-09-02T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m3_F405N_o001_latest.json', True,
           '2026-09-02T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert 'CORRECTIONS NEVER APPLIED m2/F115W/o001' in out, out
    assert 'CORRECTIONS NEVER APPLIED m2/F405N' not in out, out


def test_a_LATER_m2_with_no_corrections_clears_an_earlier_one(gate, tmp_path):
    """Only the NEWEST correcting record for a key is read.  A field that was
    corrected, regenerated and re-run keeps the old record on disk under its
    timestamped name, and reading that one would refuse the field for a state it
    has already left."""
    _m2(tmp_path, 'checkpoint_m2_F115W_o001_20260830T205139Z.json',
        '2026-08-30T20:51:39Z', [_corr(7.89, -4.04)])
    _m2(tmp_path, 'checkpoint_m2_F115W_o001_latest.json', '2026-09-01T00:00:00Z',
        [])
    _dated(tmp_path, 'checkpoint_m3_F115W_o001_latest.json', True,
           '2026-09-02T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0


def test_a_frozen_FAILURE_is_still_refused_and_still_reported(gate, tmp_path,
                                                             capsys):
    """The gate this touches must keep catching what it caught.  A 1.5 arcsec
    frozen-stage misregistration refuses the field on its own terms, and its
    detail still reaches the operator, whether or not an m2 correction is also
    outstanding."""
    _m2(tmp_path, 'checkpoint_m2_F115W_o001_latest.json', '2026-09-01T00:00:00Z',
        [_corr(7.89, -4.04)])
    _dated(tmp_path, 'checkpoint_m5_F115W_o001_latest.json', False,
           '2026-09-02T00:00:00Z',
           failures=['F115W visit 1 [m5]: consensus->reference MOVED 1500.0 mas'])
    assert gate.main(['--field', 'fld']) == 1
    both = capsys.readouterr()
    assert 'MOVED 1500.0 mas' in both.out, both.out
    assert 'checkpoint(s) FAILED' in ' '.join(both.err.split()), both.err
    assert 'MEASURED and never applied' in ' '.join(both.err.split()), both.err


def test_a_field_with_NO_correcting_record_refuses(gate, tmp_path, capsys):
    """The frozen stages certify that nothing moved since a freeze that never
    happened.

    wd2 is the live case (issue #728): 73 checkpoint records, every one m7 and
    not a single m1/m2/m12, and the gate printed "18 at a frozen stage, 0
    FAILED" and exited 0.  Measured across every field on disk 2026-09-07, wd2
    is the only one this refuses; the other 23 all carry correcting records.
    """
    _write(tmp_path, 'checkpoint_m7_F212N_o001_latest.json', True)
    _write(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', True)
    assert gate.main(['--field', 'fld']) == 1
    err = capsys.readouterr().err
    assert 'not one CORRECTING-stage record' in err, err


def test_the_no_correcting_refusal_does_not_fire_on_an_empty_field(gate,
                                                                   tmp_path):
    """A field with no records AT ALL keeps its own rc=3 verdict.

    The two states want different sentences: "never ran the checkpoint" and
    "ran only the frozen half" are different situations for whoever picks the
    field up, and rc=3 already says the first one accurately.
    """
    d = tmp_path / 'fld' / 'astrometry_checkpoints'
    d.mkdir(parents=True, exist_ok=True)
    assert gate.main(['--field', 'fld']) == 3


def test_a_correcting_record_alone_is_not_certified_as_a_pass(gate, tmp_path):
    """m2 ran, the frozen stages did not: still rc=3, not the new refusal."""
    _write_correcting(tmp_path)
    assert gate.main(['--field', 'fld']) == 3


# ---------------------------------------------------------------------------
# same-star region-map demotion, re-verified at the gate (issue #965 item 2)
# ---------------------------------------------------------------------------

def _region_map(status, n_measured=26, n_flagged=1, n_uncovered=0,
                sigma=1.77, sigma_tol=2.0, max_frac=0.10,
                worst_sig=22.98, worst_sig_cap=50.0,
                n_low_coverage=0, grid_aligned=True):
    return dict(status=status, n_measured=n_measured, n_flagged=n_flagged,
               n_uncovered=n_uncovered, same_star_sigma_mas=sigma,
               sigma_tol_mas=sigma_tol, max_flagged_fraction=max_frac,
               worst_sig_off_mas=worst_sig, worst_sig_off_cap_mas=worst_sig_cap,
               n_low_coverage=n_low_coverage, grid_aligned=grid_aligned)


def _visit_with_region(visit, region_map):
    return dict(visit=visit, reference_tie=dict(region_map=region_map))


def _m2_with_visits(tmp_path, name, date, visits, passed=True):
    """A correcting-stage record carrying per-visit ``reference_tie`` blocks."""
    d = tmp_path / 'fld' / 'astrometry_checkpoints'
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_text(json.dumps(dict(
        stage='m2', passed=passed, correcting=True, failures=[],
        unverified_blocking=[], date=date, corrections=[],
        tolerances=dict(correction_floor_mas=0.0,
                        correction_floor_source='default'),
        visits=visits)))
    return d / name


def test_a_verified_region_map_demotion_does_not_refuse(gate, tmp_path, capsys):
    """o075, live: a 7.5 mas bulk measured to +/-1.77 mas with 1/26 cells over
    the adaptive tolerance.  A demotion that checks out against its own
    recorded numbers is non-blocking and reported, not refused."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o075_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(1, _region_map('recorded_nonblocking'))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o075_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'REGION MAP DEMOTED (verified)' in out, out
    assert 'm2/F212N/o075' in out, out


def test_an_unverified_region_map_demotion_refuses(gate, tmp_path, capsys):
    """The claim does not check out against the record's own numbers -- here
    the flagged fraction (5/26 = 19.2%) exceeds the recorded 10% bar -- so the
    gate does not take the stored ``status`` string on faith."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o999_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(
                        1, _region_map('recorded_nonblocking', n_flagged=5))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o999_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    both = capsys.readouterr()
    assert 'REGION MAP DEMOTION UNVERIFIED' in both.out, both.out
    assert 'same-star region-map demotion' in both.err, both.err


def test_an_uncovered_cell_defeats_the_demotion_even_with_a_clean_sigma(
        gate, tmp_path):
    """A cell with no matched pair at all is never absorbed into the
    exemption, no matter how precise the bulk reads -- coverage failures stay
    gross-displacement gates."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o998_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(
                        1, _region_map('recorded_nonblocking', n_uncovered=1))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o998_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1


def test_a_blocking_region_map_is_reported_but_not_a_new_refusal(gate,
                                                                  tmp_path,
                                                                  capsys):
    """``status: blocking`` reaching disk means m2 already raised (or was
    overridden) on it -- that machinery is covered elsewhere.  This gate only
    surfaces it for visibility; it must not double-refuse."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o997_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(1, _region_map('blocking'))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o997_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0
    assert 'REGION MAP BLOCKING' in capsys.readouterr().out


def test_clean_and_not_applicable_region_maps_are_silent(gate, tmp_path,
                                                          capsys):
    """The ordinary case -- most fields never trip item 2 at all -- must not
    grow a spurious line in the report."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o001_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(1, _region_map('clean')),
                     _visit_with_region(2, _region_map('not_applicable'))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o001_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'REGION MAP' not in out, out


def test_a_clean_region_map_with_a_low_coverage_cell_does_not_refuse(
        gate, tmp_path, capsys):
    """PR #989 review, BLOCKING: a `clean` status with ``n_low_coverage`` > 0
    is a grid-geometry NOTE, not a demotion.  Before this fix it fell into
    `region_unverified` and the gate printed REFUSING TO STAGE naming a
    demotion that never happened -- a clean tile with a thin chamfered corner
    would block staging forever."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o993_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(
                        1, _region_map('clean', n_low_coverage=1))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o993_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'REGION MAP GEOMETRY NOTE' in out, out
    assert 'REFUSING TO STAGE' not in out, out


def test_a_clean_region_map_with_an_unaligned_grid_does_not_refuse(
        gate, tmp_path, capsys):
    """Same BLOCKING fix, the other trigger: a `clean` status whose grid could
    not be footprint-aligned (``grid_aligned=False``) is also informational
    only and must not refuse the field."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o992_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(
                        1, _region_map('clean', grid_aligned=False))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o992_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'REGION MAP GEOMETRY NOTE' in out, out
    assert 'REFUSING TO STAGE' not in out, out


def test_an_unrecognized_region_map_status_is_treated_as_unverified(
        gate, tmp_path):
    """A status string this gate does not know is not silently trusted -- a
    future third state must be reviewed here before it can ship quietly."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o996_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(1, _region_map('some_future_status'))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o996_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1


def test_a_worst_cell_over_the_cap_defeats_the_demotion(gate, tmp_path,
                                                          capsys):
    """o084, live (issue #968 review): sigma (1.61 mas) and flagged fraction
    (1/28) both clear their own bars, same as o075/o080/o087, but the worst
    SIGNIFICANT cell reads 57.35 mas (46 stars) -- over
    REGION_SMALL_BULK_WORST_SIG_CAP_MAS (50.0). A record that still claims
    ``recorded_nonblocking`` for it does not check out, and the gate refuses
    rather than printing 'verified' and exiting 0."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o084_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(
                        1, _region_map('recorded_nonblocking', n_measured=28,
                                       sigma=1.61, worst_sig=57.35))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o084_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    both = capsys.readouterr()
    assert 'REGION MAP DEMOTION UNVERIFIED' in both.out, both.out
    assert 'worst_sig_off=57.35' in both.out, both.out


def test_a_90_mas_seam_in_a_small_minority_of_cells_is_refused_at_the_gate(
        gate, tmp_path, capsys):
    """The reviewer's exact counter-example, replayed at the gate level: a
    90 mas seam confined to 1/26 cells, sigma 1.77 mas -- both legacy bars
    clear, but the stored claim must not check out against the worst-cell
    cap."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o995_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(
                        1, _region_map('recorded_nonblocking', worst_sig=90.0))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o995_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    assert 'REGION MAP DEMOTION UNVERIFIED' in capsys.readouterr().out


def test_a_verified_demotion_reports_the_worst_cell_below_the_cap(
        gate, tmp_path, capsys):
    """A genuinely clean demotion's report line now also names the worst
    significant cell and its cap, not just sigma and flagged fraction."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o075_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(1, _region_map('recorded_nonblocking'))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o075_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'worst_sig_off=22.98' in out, out
    assert '<= 50.0' in out, out


def test_a_stale_recorded_threshold_is_called_out(gate, tmp_path, capsys):
    """The gate re-derives from ITS OWN constants, not the record's stored
    copies -- so a record whose stored threshold has drifted from the live
    constant (a hand-edit, or an older run predating a tightened bar) is
    flagged rather than silently trusted, even when the live numbers still
    verify clean."""
    _m2_with_visits(tmp_path, 'checkpoint_m2_F212N_o994_latest.json',
                    '2026-09-20T00:00:00Z',
                    [_visit_with_region(
                        1, _region_map('recorded_nonblocking',
                                       worst_sig_cap=999.0))])
    _dated(tmp_path, 'checkpoint_m3_F212N_o994_latest.json', True,
          '2026-09-21T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'STALE THRESHOLDS' in out, out


# ---------------------------------------------- per-module m7 cross-filter
# (issue #1254)

def test_an_nrcb_crossfilter_FAIL_is_not_hidden_by_a_later_merged_PASS(
        gate, tmp_path, capsys):
    """cloudef o002: nrcb F162M failed, then merged passed.  Both runs wrote
    the same module-less name, so `_latest` held only the merged PASS."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-10-28T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_nrcb_o002_latest.json', False,
           '2026-10-29T02:50:26Z', failures=['F162M vs F212N: 9.1 mas'])
    _dated(tmp_path, 'checkpoint_m7_crossfilter_merged_o002_latest.json', True,
           '2026-10-29T05:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    assert 'm7_crossfilter/nrcb/o002' in capsys.readouterr().out


def test_all_module_crossfilter_records_passing_is_clean(gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-10-28T00:00:00Z')
    for mod in ('nrca', 'nrcb', 'merged'):
        _dated(tmp_path, f'checkpoint_m7_crossfilter_{mod}_o002_latest.json',
               True, '2026-10-29T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0


def test_an_old_modulless_crossfilter_record_still_grades(gate, tmp_path):
    """Records written before #1254 have no module and must stay readable."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-10-28T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o002_latest.json', False,
           '2026-10-29T00:00:00Z', failures=['legacy failure'],
           context='cloudef nrcb [m7]')
    assert gate.main(['--field', 'fld']) == 1


def test_a_modulless_record_is_superseded_by_newer_module_records(
        gate, tmp_path):
    """The module records come from a run that re-measured every module, so
    the legacy file (whichever module ran last) is superseded by them."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-10-28T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o002_latest.json', False,
           '2026-10-29T00:00:00Z', failures=['legacy failure'],
           context='cloudef nrcb [m7]')
    for mod in ('nrca', 'nrcb', 'merged'):
        _dated(tmp_path, f'checkpoint_m7_crossfilter_{mod}_o002_latest.json',
               True, '2026-10-30T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0


def test_a_modulless_record_NEWER_than_the_module_records_still_grades(
        gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-10-28T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_nrcb_o002_latest.json', True,
           '2026-10-29T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o002_latest.json', False,
           '2026-10-30T00:00:00Z', failures=['later legacy failure'],
           context='cloudef nrcb [m7]')
    assert gate.main(['--field', 'fld']) == 1


def test_a_modulless_record_of_another_observation_is_not_superseded(
        gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o001_latest.json', True,
           '2026-10-28T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o001_latest.json', False,
           '2026-10-29T00:00:00Z', failures=['o001 failure'])
    _dated(tmp_path, 'checkpoint_m7_crossfilter_nrcb_o002_latest.json', True,
           '2026-10-30T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1


def test_a_legacy_nrca_FAIL_survives_a_newer_nrcb_only_module_record(
        gate, tmp_path, capsys):
    """A MODULES=nrcb run must not hide a legacy nrca failure it never re-measured."""
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-10-28T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o002_latest.json', False,
           '2026-10-29T00:00:00Z', failures=['nrca legacy'],
           context='cloudef nrca [m7]')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_nrcb_o002_latest.json', True,
           '2026-10-30T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    assert 'm7_crossfilter/nrca(legacy)/o002' in capsys.readouterr().out


def test_a_legacy_nrcb_FAIL_is_superseded_by_a_newer_nrcb_PASS(gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-10-28T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o002_latest.json', False,
           '2026-10-29T00:00:00Z', failures=['nrcb legacy'],
           context='cloudef nrcb [m7]')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_nrcb_o002_latest.json', True,
           '2026-10-30T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0


def test_a_legacy_record_with_unparseable_context_is_always_graded(
        gate, tmp_path):
    _dated(tmp_path, 'checkpoint_m2_F212N_o002_latest.json', True,
           '2026-10-28T00:00:00Z')
    _dated(tmp_path, 'checkpoint_m7_crossfilter_o002_latest.json', False,
           '2026-10-29T00:00:00Z', failures=['unknown module'],
           context='cli')
    for mod in ('nrca', 'nrcb', 'merged'):
        _dated(tmp_path, f'checkpoint_m7_crossfilter_{mod}_o002_latest.json',
               True, '2026-10-30T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1


# --------------------------------------------------------------------------
# Inherited bulk terms (10678 MIRI, issue #1402): dropped by the run on
# purpose, so listed rather than refused while small.

def _inherited(dra, ddec, **kw):
    kw.setdefault('visit', 'jw10678066001')
    kw.setdefault('filtername', 'F770W')
    kw.setdefault('exposure', None)
    kw.setdefault('module', None)
    return _corr(dra, ddec, source='m2 consensus->reference', **kw)


def _miri_field(tmp_path, corrections, floor_mas=4.0):
    _m2(tmp_path, 'checkpoint_m2_F770W_o066_latest.json', '2026-09-27T19:05:37Z',
        corrections, floor_mas=floor_mas)
    _dated(tmp_path, 'checkpoint_m3_F770W_o066_latest.json', True,
           '2026-09-28T00:00:00Z')


def test_a_small_inherited_bulk_term_is_listed_and_does_not_refuse(
        gate, tmp_path, capsys):
    _miri_field(tmp_path, [_inherited(-10.4, 5.1)])
    assert gate.main(['--field', 'fld']) == 0
    out = capsys.readouterr().out
    assert 'INHERITED BULK NOT APPLIED m2/F770W/o066' in out, out
    assert '11.6 mas on-sky' in out, out
    assert '1 inherited-bulk term(s) under 20 mas' in out, out
    assert 'CORRECTIONS NEVER APPLIED' not in out, out


@pytest.mark.parametrize('dra, ddec', [(20.0, 0.0), (-40.0, 12.0),
                                       (14.2, 14.2)])
def test_an_inherited_bulk_term_at_or_above_the_cap_refuses(
        gate, tmp_path, capsys, dra, ddec):
    _miri_field(tmp_path, [_inherited(dra, ddec)])
    assert gate.main(['--field', 'fld']) == 1
    out, err = capsys.readouterr()
    assert 'CORRECTIONS NEVER APPLIED' in out, out
    assert 'a table row is not the remedy' in out, out
    assert 'INHERITED BULK NOT APPLIED' not in out, out
    assert 'do NOT write those to an offsets table' in err, err
    assert 'Apply the corrections' not in err, err


@pytest.mark.parametrize('kw', [
    dict(visit='jw02221001001'),                     # program without inheritance
    dict(filtername='F212N'),                        # NIRCam band of 10678
    dict(visit='not-a-visit-id'),
    dict(exposure=5, module='mirimage'),             # per-exposure term
    dict(exposure=5),
    dict(module='mirimage'),                         # per-module term
])
def test_other_corrections_under_the_cap_still_refuse(gate, tmp_path, capsys,
                                                      kw):
    _miri_field(tmp_path, [_inherited(-10.4, 5.1, **kw)])
    assert gate.main(['--field', 'fld']) == 1
    out, err = capsys.readouterr()
    assert 'a table row is not the remedy' not in out, out
    assert 'Apply the corrections' in err, err
    assert 'do NOT write those' not in err, err


@pytest.mark.parametrize('source', ['m2 visit-consensus', ''])
def test_only_a_reference_tie_term_is_tolerated(gate, tmp_path, source):
    corr = _inherited(-10.4, 5.1)
    corr['source'] = source
    _miri_field(tmp_path, [corr])
    assert gate.main(['--field', 'fld']) == 1


def test_a_numeric_string_magnitude_is_listed(gate, tmp_path, capsys):
    _miri_field(tmp_path, [_inherited('-10.4', '5.1')])
    assert gate.main(['--field', 'fld']) == 0
    assert '(-10.4, +5.1) mas' in capsys.readouterr().out


@pytest.mark.parametrize('dra', [None, float('nan'), float('inf'), 'junk'])
def test_an_unreadable_inherited_bulk_term_refuses(gate, tmp_path, dra):
    _miri_field(tmp_path, [_inherited(dra, 5.1)])
    assert gate.main(['--field', 'fld']) == 1


@pytest.mark.parametrize('key', ['source', 'visit', 'filtername'])
def test_a_term_that_cannot_be_identified_refuses(gate, tmp_path, key):
    corr = _inherited(-10.4, 5.1)
    del corr[key]
    _miri_field(tmp_path, [corr])
    assert gate.main(['--field', 'fld']) == 1


def test_a_tolerated_term_does_not_hide_a_per_exposure_one(gate, tmp_path,
                                                           capsys):
    _miri_field(tmp_path, [
        _inherited(-10.4, 5.1),
        _corr(4.5, 0.0, visit='jw10678066001', filtername='F770W',
              module='mirimage', exposure=5)])
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert '1 correction(s) at or above' in out, out
    assert 'INHERITED BULK NOT APPLIED' in out, out


# --------------------------------------------------------------------------
# m2 floors the POOLED corrections; the gate must read the same list (#1527)
#
# sgrb2's module-locked offsets table has module-family rows, so m2 pools the
# per-detector corrections to one vector per (visit, exposure, vgroup, module)
# BEFORE it applies the correction floor, and records the groups in
# `record['pooling']`.  Flooring the raw per-detector list instead refused a
# field whose m2 had passed: F150W has 8 raw corrections >= 4.0 mas and 0 pooled
# ones.  The fixtures below are excerpts of that record
# (checkpoint_m2_F150W_o001_latest.json, 2026-12-21; vgroup 13101, exposure 17),
# rounded to 0.01 mas; the pooled vector is recomputed from the rounded members.

def _det(module, dra, ddec, exposure=17, **kw):
    """One per-detector sgrb2 F150W correction, as m2 writes it."""
    c = dict(visit='jw05365001001', exposure=exposure, module=module,
             filtername='F150W', vgroup='13101', dra_onsky_mas=dra,
             ddec_onsky_mas=ddec, dec_deg=-28.4, source='m2 visit-consensus')
    c.update(kw)
    return c


def _pooled(members, module):
    """The ``pooling.groups`` entry m2 writes for ``members``
    (``cataloging._record_pooling``): the mean vector, and no ``source``."""
    dra = sum(m['dra_onsky_mas'] for m in members) / len(members)
    ddec = sum(m['ddec_onsky_mas'] for m in members) / len(members)
    return dict(module=module, filtername=members[0]['filtername'],
                visit=members[0]['visit'], exposure=members[0]['exposure'],
                vgroup=members[0]['vgroup'],
                pooled_from=[m['module'] for m in members], n=len(members),
                stat='mean', spread_mas=1.0, max_pair_sep_mas=1.0,
                dra_onsky_mas=dra, ddec_onsky_mas=ddec)


def _pooling(n_before, groups, n_after=None):
    return dict(n_before=n_before,
                n_after=len(groups) if n_after is None else n_after,
                offsets_table='Offsets_JWST_Brick5365_VIRAC2locked.csv',
                groups=list(groups))


#: raw nrca4 is 4.32 mas against the 4.0 floor; the four pool to 2.55 mas.
_NRCA_17 = [_det('nrca1', -2.04, 0.32), _det('nrca2', -0.15, 3.31),
            _det('nrca3', -1.22, 1.66), _det('nrca4', -3.96, 1.74)]
#: raw nrcb1 is 4.83 and nrcb2 3.85; the four pool to 3.67 mas.
_NRCB_17 = [_det('nrcb1', -4.24, 2.32), _det('nrcb2', -3.54, 1.51),
            _det('nrcb3', -2.33, 2.07), _det('nrcb4', -2.63, 1.42)]


def _sgrb2_rec(extra=(), groups=None, floor_mas=4.0, with_pooling=True):
    """An sgrb2-F150W-shaped m2 record: two pooled groups plus ``extra`` raw
    corrections that no group covers."""
    raw = _NRCA_17 + _NRCB_17 + list(extra)
    groups = ([_pooled(_NRCA_17, 'nrca'), _pooled(_NRCB_17, 'nrcb')]
              if groups is None else groups)
    rec = dict(stage='m2', corrections=raw,
               tolerances=dict(correction_floor_mas=floor_mas))
    if with_pooling:
        rec['pooling'] = _pooling(len(raw), groups,
                                  n_after=len(groups) + len(extra))
    return rec


def test_pooled_values_under_the_floor_are_not_actionable(gate):
    """Raw values straddle the 4.0 floor (4.32 and 4.83) and the pooled ones do
    not (2.55, 3.67): m2 passed, so there is nothing the run failed to apply."""
    rec = _sgrb2_rec()
    raw_over = [c for c in rec['corrections']
                if gate._magnitude(c) >= 4.0]
    assert len(raw_over) == 2, 'the fixture must straddle the floor'
    assert gate._actionable_corrections(rec) == []


def test_the_same_record_without_pooling_is_read_as_before(gate):
    """No `pooling` block: the raw list is floored exactly as it always was."""
    rec = _sgrb2_rec(with_pooling=False)
    out = gate._actionable_corrections(rec)
    assert sorted(c['module'] for c in out) == ['nrca4', 'nrcb1']


@pytest.mark.parametrize('block', [None, {}, {'groups': []},
                                   {'groups': 'junk'}, 'junk',
                                   {'groups': ['junk', 3]}])
def test_an_unusable_pooling_block_falls_back_to_the_raw_list(gate, block):
    """A pooling block that names no group is not evidence of any pooling."""
    rec = _sgrb2_rec(with_pooling=False)
    if block is not None:
        rec['pooling'] = block
    assert sorted(c['module'] for c in gate._actionable_corrections(rec)) \
        == ['nrca4', 'nrcb1']


def test_a_pooled_group_over_the_floor_is_actionable(gate):
    """One pooled vector at or above the floor is a correction m2 had to apply.
    What is returned is the GROUP, not its members."""
    hot = [_det('nrcb1', -4.6, 2.4, exposure=18),
           _det('nrcb2', -4.4, 2.2, exposure=18)]
    rec = _sgrb2_rec(groups=[_pooled(_NRCA_17, 'nrca'),
                             _pooled(_NRCB_17, 'nrcb'),
                             _pooled(hot, 'nrcb')])
    rec['corrections'] = rec['corrections'] + hot
    out = gate._actionable_corrections(rec)
    assert [c['pooled_from'] for c in out] == [['nrcb1', 'nrcb2']]
    assert gate._magnitude(out[0]) >= 4.0
    assert out[0]['exposure'] == 18


def test_a_correction_no_group_covers_is_floored_on_its_own(gate):
    """A detector that owned its table row alone is passed through unpooled by
    m2 and is not written to `pooling.groups`; it must still be tested."""
    lone_hot = _det('nrcb1', -4.0, 2.4, exposure=10)           # 4.66 mas
    lone_cold = _det('nrca4', -1.5, 1.5, exposure=9)           # 2.12 mas
    rec = _sgrb2_rec(extra=[lone_hot, lone_cold])
    assert gate._actionable_corrections(rec) == [lone_hot]


@pytest.mark.parametrize('key, value', [('exposure', 18), ('vgroup', '13102'),
                                        ('visit', 'jw05365001002'),
                                        ('filtername', 'F182M')])
def test_a_member_is_matched_on_visit_exposure_vgroup_and_detector(
        gate, key, value):
    """The same detector of a DIFFERENT exposure, vgroup, visit or filter is not
    one of the group's members: covering it on the detector name alone would
    hide a real correction behind an unrelated pool.  (The detector half of the
    key is `test_a_member_is_matched_on_the_detector_too`.)"""
    other = _det('nrca4', -3.96, 1.74, **{key: value})         # 4.33 mas
    rec = _sgrb2_rec(extra=[other])
    assert gate._actionable_corrections(rec) == [other]


def test_a_member_is_matched_on_the_detector_too(gate):
    """A different DETECTOR in the same (visit, exposure, vgroup, filter) is not
    one of the group's members either.  Keying on the row alone would let the
    lone nrcb1 above the floor hide behind the sub-floor nrca pool beside it."""
    pair = [_det('nrca1', -2.04, 0.32, exposure=9),
            _det('nrca4', -1.50, 1.60, exposure=9)]
    lone = _det('nrcb1', -4.00, 2.40, exposure=9)              # 4.66 mas
    raw = pair + [lone]
    rec = dict(stage='m2', corrections=raw,
               tolerances=dict(correction_floor_mas=4.0),
               pooling=_pooling(len(raw), [_pooled(pair, 'nrca')], n_after=2))
    assert gate._actionable_corrections(rec) == [lone]


def test_a_member_is_matched_whatever_the_int_or_str_spelling(gate):
    """JSON round-trips keep 17 an int, but a hand-edited or older record may
    spell it '17'; that is still the same exposure."""
    rec = _sgrb2_rec()
    for c in rec['corrections']:
        c['exposure'] = str(c['exposure'])
    assert gate._actionable_corrections(rec) == []


def test_the_reference_tie_is_still_exempt_in_a_pooled_record(gate):
    """The whole-consensus tie to the reference catalog is not pooled (it has no
    exposure and no module) and is never floored away."""
    tie = _det(None, 2.0, 1.0, exposure=None,
               source='m2 consensus->reference (contrast>2900)')
    rec = _sgrb2_rec(extra=[tie])
    assert gate._actionable_corrections(rec) == [tie]


def test_an_unreadable_pooled_vector_is_counted(gate):
    """Unreadable is counted for a pooled group exactly as for a raw one."""
    group = _pooled(_NRCA_17, 'nrca')
    group['dra_onsky_mas'] = None
    rec = _sgrb2_rec(groups=[group, _pooled(_NRCB_17, 'nrcb')])
    assert gate._actionable_corrections(rec) == [group]


def test_a_tolerated_inherited_bulk_term_is_still_tolerated_when_pooled(gate):
    """An inherited-bulk term under the cap is never a demand, pooling or not."""
    rec = _sgrb2_rec(extra=[_inherited(-10.4, 5.1)])
    assert gate._actionable_corrections(rec) == []
    rec = _sgrb2_rec(extra=[_inherited(-40.0, 12.0)])
    assert len(gate._actionable_corrections(rec)) == 1


def test_a_field_whose_m2_passed_after_pooling_is_not_refused(gate, tmp_path):
    """The #1527 case end to end: the chain went on past an m2 that measured
    per-detector values over the floor, and pooling brought them under it."""
    rec = _sgrb2_rec()
    _m2(tmp_path, 'checkpoint_m2_F150W_o001_latest.json',
        '2026-12-21T05:57:13Z', rec['corrections'], floor_mas=4.0,
        pooling=rec['pooling'])
    _dated(tmp_path, 'checkpoint_m3_F150W_o001_latest.json', True,
           '2026-12-22T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 0


def test_the_same_record_without_its_pooling_block_is_still_refused(
        gate, tmp_path):
    """Control for the test above: the refusal it avoids is the raw-list one."""
    rec = _sgrb2_rec(with_pooling=False)
    _m2(tmp_path, 'checkpoint_m2_F150W_o001_latest.json',
        '2026-12-21T05:57:13Z', rec['corrections'], floor_mas=4.0)
    _dated(tmp_path, 'checkpoint_m3_F150W_o001_latest.json', True,
           '2026-12-22T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1


def test_the_report_names_the_pooled_vector_that_was_tested(gate, tmp_path,
                                                            capsys):
    """The 'largest' lines must show what the floor was applied to.  A pooled
    group has no `source`, and a per-detector value that m2 never floored must
    not be listed as the offender."""
    hot = [_det('nrcb1', -4.6, 2.4, exposure=18),
           _det('nrcb2', -4.4, 2.2, exposure=18)]
    rec = _sgrb2_rec(groups=[_pooled(_NRCA_17, 'nrca'),
                             _pooled(_NRCB_17, 'nrcb'), _pooled(hot, 'nrcb')])
    raw = rec['corrections'] + hot
    pooling = _pooling(len(raw), rec['pooling']['groups'], n_after=3)
    _m2(tmp_path, 'checkpoint_m2_F150W_o001_latest.json',
        '2026-12-21T05:57:13Z', raw, floor_mas=4.0, pooling=pooling)
    _dated(tmp_path, 'checkpoint_m3_F150W_o001_latest.json', True,
           '2026-12-22T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert '1 correction(s) at or above' in out, out
    assert 'm2 pooled its 10 per-detector correction(s)' in out, out
    assert '3 pooled vector(s) and 0 correction(s) pooling left alone' in out, out
    assert 'pooled mean of nrcb1,nrcb2' in out, out
    assert '[None]' not in out, out
    # The 4.83 mas nrcb1 of the sub-floor group was never floored by m2.
    assert '-4.24' not in out, out


# --------------------------------------------------------------------------
# Pre-2026-08-19 pooling blocks: groups carry no `visit` (#1528 review)
#
# 11 records on disk were written before `_record_pooling` learned to put the
# visit in each group (cloudc F182M/F187N/F212N untokened, cloudef F480M, gc2211
# F200W o046/o049/o050, sgrc F115W/F162M, sickle F187N/F210M).  No raw
# correction can be matched to such a group, so the gate must read them raw, as
# it did before pooling was understood, and not test the groups on top of the
# whole raw list.  The fixture is an excerpt of cloudc F182M
# (checkpoint_m2_F182M_latest.json, 2026-08-06): two detectors of visit '1' and
# one of visit '2', bare visit numbers, and a group with no `visit` key.

def _legacy_rec(floor_mas=2.0):
    raw = [_det('nrca1', 2.73, -0.11, visit='1', exposure=1, vgroup='06201',
                filtername='F182M'),
           _det('nrca2', 3.19, 0.45, visit='1', exposure=1, vgroup='06201',
                filtername='F182M'),
           _det('nrca2', 0.63, -2.00, visit='2', exposure=1, vgroup='06201',
                filtername='F182M')]
    group = dict(module='nrca', filtername='F182M', exposure=1, vgroup='06201',
                 pooled_from=['nrca1', 'nrca2'], n=2, stat='median',
                 spread_mas=0.49, dra_onsky_mas=2.96, ddec_onsky_mas=0.17)
    assert 'visit' not in group
    return dict(stage='m2', corrections=raw,
                tolerances=dict(correction_floor_mas=floor_mas),
                pooling=_pooling(len(raw), [group], n_after=2)), group


def test_a_legacy_pooling_block_is_read_raw_not_raw_plus_groups(gate):
    """All three raw corrections are at or above the 2.0 floor, and so is the
    legacy group's vector (2.97 mas).  Adding the group to the raw list would
    give four; the record reads as the three raw ones it always did."""
    rec, group = _legacy_rec()
    out = gate._actionable_corrections(rec)
    assert out == rec['corrections']
    assert group not in out
    assert gate._tested_corrections(rec) == (rec['corrections'], None)


def test_a_legacy_group_beside_a_matched_one_is_dropped(gate):
    """Only a group some member of which matched a raw correction is used."""
    rec = _sgrb2_rec()
    legacy = dict(module='nrca', filtername='F150W', exposure=3,
                  vgroup='13101', pooled_from=['nrca1', 'nrca2'], n=2,
                  stat='median', spread_mas=0.5, dra_onsky_mas=9.0,
                  ddec_onsky_mas=9.0)
    rec['pooling']['groups'].append(legacy)
    items, pooling = gate._tested_corrections(rec)
    assert legacy not in items
    assert pooling == (len(rec['corrections']), 2, 0)
    assert gate._actionable_corrections(rec) == []


def test_the_report_does_not_claim_pooling_for_a_legacy_record(gate, tmp_path,
                                                               capsys):
    rec, _group = _legacy_rec()
    _m2(tmp_path, 'checkpoint_m2_F182M_latest.json', '2026-08-06T04:02:54Z',
        rec['corrections'], floor_mas=2.0, pooling=rec['pooling'])
    _dated(tmp_path, 'checkpoint_m3_F182M_latest.json', True,
           '2026-08-07T00:00:00Z')
    assert gate.main(['--field', 'fld']) == 1
    out = capsys.readouterr().out
    assert '3 correction(s) at or above' in out, out
    assert 'm2 pooled its' not in out, out
    assert 'pooled mean of' not in out, out
