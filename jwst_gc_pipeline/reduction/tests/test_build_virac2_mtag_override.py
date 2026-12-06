"""``--mtag``: override the builder's per-filter merge tag for one run.

REGION's per-filter mtag names the merge stage whose per-frame catalogs the VIRAC2
tie is measured on.  It records the last COMPLETED run, so it goes stale as soon as
a re-run stops short of that stage (cloudc is recorded at ``_m3`` while its current
generation has only reached m2), and the previous generation's catalogs are still on
disk under the same names.  ``lock_filter(..., mtag_override=...)`` /
``--mtag`` points one run at the stage the current generation produced.

The flag is opt-in: with no override the REGION value must be used unchanged.
"""
import argparse
import ast
import os
import subprocess
import sys
import types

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


# ---------------------------------------------------------------------------
# The ``__main__`` wiring.  ``build_virac2_offsets`` has no ``main()``: its CLI is
# a top-level ``if __name__ == '__main__':`` block, so a test cannot call it and
# stub ``lock_filter`` on the imported module (``runpy`` would re-execute the file
# and redefine ``lock_filter`` from source).  Instead the block is lifted out of
# the module's AST and exec'd in a copy of the module namespace, where
# ``lock_filter`` is a recorder.  This is the real argparse + call code, not a copy.
# ---------------------------------------------------------------------------
class _SeenParser(argparse.ArgumentParser):
    """Records every parser the ``__main__`` block builds."""
    built = []

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        type(self).built.append(self)


def _main_block():
    with open(b.__file__) as fh:
        tree = ast.parse(fh.read(), b.__file__)
    blocks = [n for n in tree.body if isinstance(n, ast.If)
              and isinstance(n.test, ast.Compare)
              and isinstance(n.test.left, ast.Name) and n.test.left.id == '__name__'
              and [getattr(c, 'value', None) for c in n.test.comparators] == ['__main__']]
    assert len(blocks) == 1, "expected exactly one `if __name__ == '__main__':` block"
    return compile(ast.Module(body=blocks, type_ignores=[]), b.__file__, 'exec')


@pytest.fixture
def run_main(monkeypatch):
    """``run_main(*argv)`` -> (list of recorded ``lock_filter`` calls, the parser).

    The recorder returns no rows, so the block ends at ``sys.exit(1)`` ("no rows
    produced") before it touches any table on disk."""
    code = _main_block()
    _SeenParser.built = []

    def run(*argv):
        calls = []

        def fake_lock_filter(filt, rc, per_module=False, mtag_override=None):
            calls.append(dict(filt=filt, region_filts=tuple(rc['filts']),
                              per_module=per_module, mtag_override=mtag_override))
            return []

        # a stand-in argparse for the block only: patching the real module's
        # ArgumentParser would recurse (argparse's own super(ArgumentParser, ...))
        ns = dict(vars(b), __name__='__main__', lock_filter=fake_lock_filter,
                  argparse=types.SimpleNamespace(ArgumentParser=_SeenParser))
        monkeypatch.setattr(sys, 'argv', ['build_virac2_offsets', *argv])
        with pytest.raises(SystemExit) as exc:
            exec(code, ns)
        assert exc.value.code == 1, "the recorder returns no rows, so the block exits 1"
        return calls, _SeenParser.built[-1]

    return run


def test_cli_passes_the_parsed_mtag_to_lock_filter(run_main):
    """``--mtag _m2`` on the command line must arrive as ``mtag_override='_m2'``.
    (Mutants this kills: ``__main__`` not passing ``mtag_override``; passing a literal
    ``None``; passing a different attribute.)"""
    calls, _ = run_main('--region', 'sickle', '--mtag', '_m2', 'f210m')
    assert [(c['filt'], c['mtag_override']) for c in calls] == [('f210m', '_m2')]


def test_cli_without_mtag_passes_none(run_main):
    """No ``--mtag`` -> ``None`` (the REGION tag is used), not ``''`` or a default string."""
    calls, _ = run_main('--region', 'sickle', 'f210m')
    assert [c['mtag_override'] for c in calls] == [None]


def test_cli_mtag_reaches_every_requested_filter(run_main):
    """One ``--mtag`` applies to every filter of the run, not just the first."""
    calls, _ = run_main('--region', 'sickle', '--mtag', '_m2', 'f210m', 'f335m')
    assert [(c['filt'], c['mtag_override']) for c in calls] == [
        ('f210m', '_m2'), ('f335m', '_m2')]


def test_cli_mtag_is_orthogonal_to_per_module(run_main):
    calls, _ = run_main('--region', 'sickle', '--per-module', '--mtag', '_m2', 'f210m')
    assert [(c['per_module'], c['mtag_override']) for c in calls] == [(True, '_m2')]


def test_cli_option_string_is_exactly_mtag(run_main):
    """Pin the option string itself.  argparse accepts any unambiguous PREFIX of a
    long option, so ``--mtag _m2`` would still parse (and the ``--help`` substring
    check would still pass) if the option were renamed ``--mtag-x``; only the parser's
    own ``option_strings`` tells the two apart."""
    _, parser = run_main('--region', 'sickle', 'f210m')
    acts = [a for a in parser._actions if a.dest == 'mtag']
    assert len(acts) == 1
    assert acts[0].option_strings == ['--mtag']
    assert acts[0].default is None
    # and no other option is a longer spelling that the abbreviation would hide
    longer = [s for a in parser._actions for s in a.option_strings
              if s.startswith('--mtag') and s != '--mtag']
    assert longer == []
