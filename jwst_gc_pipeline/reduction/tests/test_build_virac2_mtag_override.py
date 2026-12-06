"""``--mtag``: override the builder's per-filter merge tag for one run.

REGION's per-filter mtag names the merge stage whose per-frame catalogs the VIRAC2
tie is measured on.  It records the last COMPLETED run, so it goes stale as soon as
a re-run stops short of that stage (cloudc is recorded at ``_m3`` while its current
generation has only reached m2), and the previous generation's catalogs are still on
disk under the same names.  ``lock_filter(..., mtag_override=...)`` /
``--mtag`` points one run at the stage the current generation produced.

The flag is opt-in: with no override the REGION value must be used unchanged.
"""
import os
import subprocess
import sys

import pytest

from jwst_gc_pipeline.reduction import build_virac2_offsets as b
from jwst_gc_pipeline.reduction.build_virac2_offsets import REGION


@pytest.fixture
def gathered(monkeypatch, tmp_path):
    """A sickle-like region recorded at ``_m3``, with every stage that would touch
    the disk or the network stubbed; returns (rc, list of mtags ``_gather`` saw)."""
    rc = dict(REGION['sickle'], basepath=str(tmp_path),
              filts={'f210m': ('F210M', 2024.643, '_m3')})
    seen = []

    def fake_gather(filt, base, sub, mtag, dets, *args, **kwargs):
        seen.append(mtag)
        return {}, {}, {}

    monkeypatch.setattr(b, 'virac2', lambda ep, cache: None)
    monkeypatch.setattr(b, 'coarse_from_i2d', lambda *a, **k: (0.0, 0.0))
    monkeypatch.setattr(b, '_gather', fake_gather)
    monkeypatch.setattr(b, '_solve', lambda *a, **k: [{'dra': 0.0, 'ddec': 0.0}])
    return rc, seen


def test_default_uses_the_region_mtag(gathered):
    rc, seen = gathered
    b.lock_filter('f210m', rc)
    assert seen == ['_m3']


@pytest.mark.parametrize('empty', [None, ''])
def test_an_empty_override_is_the_default(gathered, empty):
    """``--mtag`` unset (None) or given empty must not blank the REGION mtag."""
    rc, seen = gathered
    b.lock_filter('f210m', rc, mtag_override=empty)
    assert seen == ['_m3']


def test_override_replaces_the_region_mtag(gathered):
    rc, seen = gathered
    b.lock_filter('f210m', rc, mtag_override='_m2')
    assert seen == ['_m2']


def test_override_applies_to_every_module_of_a_per_module_solve(gathered):
    rc, seen = gathered
    rc['modules'] = ('nrca', 'nrcb')
    b.lock_filter('f210m', rc, per_module=True, mtag_override='_m2')
    assert len(seen) == 2 and set(seen) == {'_m2'}


def test_override_does_not_mutate_the_region_table(gathered):
    """One run's override must not leak into REGION for the next filter or caller."""
    rc, _ = gathered
    b.lock_filter('f210m', rc, mtag_override='_m2')
    assert rc['filts']['f210m'][2] == '_m3'
    assert REGION['sickle']['filts']['f210m'][2] != '_m2'


def test_cli_offers_mtag_alongside_the_existing_options():
    """The ``--mtag`` argparse entry sits next to ``--allow-missing-crosstie-catalog``
    (adjacent insertions that conflict textually); both must survive.  This runs the
    real ``__main__`` block, which exits at ``--help`` before doing any work."""
    repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__)))))
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(
        [repo] + [p for p in [os.environ.get('PYTHONPATH')] if p]))
    res = subprocess.run(
        [sys.executable, '-m', 'jwst_gc_pipeline.reduction.build_virac2_offsets',
         '--help'], cwd=repo, env=env, capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr[-2000:]
    for opt in ('--mtag', '--allow-missing-crosstie-catalog', '--remeasure-crosstie',
                '--per-module', '--out', '--region'):
        assert opt in res.stdout, opt
