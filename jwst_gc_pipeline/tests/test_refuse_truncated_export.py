"""A comma-valued variable truncated by ``sbatch --export`` must stop the job.

``sbatch --export`` is itself comma-separated.  A regen submitted as::

    sbatch --export=ALL,PROPOSAL=1182,FIELD=004,SKIP=1,MODULES=nrca,nrcb,merged,\
FILTERS="F115W F200W F356W F444W" scripts/reduction/submit_reduction.sbatch

reached the job as ``MODULES=nrca`` (``nrcb`` and ``merged`` were read as NAMES of
variables to inherit), ran rc=0 on one module, and left the other module's frames a
destreak generation behind -- brick 1182 o004, 2026-09-01.  It has happened at
least five times.  The job's own environment still holds the untruncated string in
``SLURM_EXPORT_ENV``, so ``scripts/reduction/_refuse_truncated_export.sh`` compares
the two and exits 2 on a difference.

The helper is run under ``bash`` with a synthetic environment; nothing here talks
to SLURM.
"""
import os
import re
import subprocess

import pytest


REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPTS = os.path.join(REPO, 'scripts', 'reduction')
HELPER = os.path.join(SCRIPTS, '_refuse_truncated_export.sh')

#: the string SLURM put in SLURM_EXPORT_ENV for the 1182 o004 regen
EXPORT_1182 = ('ALL,PROPOSAL=1182,FIELD=004,SKIP=1,MODULES=nrca,nrcb,merged,'
               'FILTERS=F115W F200W F356W F444W')

#: every submitter that resolves MODULES (the MIRI/NIRISS reduction sbatches take
#: no MODULES; submit_merge.sbatch has none either)
GUARDED_SUBMITTERS = [
    'submit_reduction.sbatch',
    'submit_cataloging.sbatch',
    'submit_cataloging_m7.sbatch',
    'submit_cataloging_m8_partial.sbatch',
    'submit_cataloging_m8_merge.sbatch',
    'submit_cataloging_niriss.sbatch',
    'submit_cataloging_perframe_phase.sbatch',
]


def _env(**over):
    """A clean environment: only PATH, plus what the case sets.  SLURM_EXPORT_ENV
    is never inherited from the machine running the tests."""
    env = {'PATH': os.environ['PATH']}
    env.update(over)
    return env


def _source(env, extra=''):
    """Source the helper under bash with ``env``; PASSED is printed if it returns."""
    return subprocess.run(
        ['bash', '-c', f'{extra}. "{HELPER}"; echo PASSED'],
        capture_output=True, text=True, env=env, timeout=60)


# --------------------------------------------------------------------------
# the five cases that matter
# --------------------------------------------------------------------------

def test_the_1182_truncation_is_refused():
    r = _source(_env(SLURM_EXPORT_ENV=EXPORT_1182, MODULES='nrca'))
    assert r.returncode == 2, (r.stdout, r.stderr)
    assert 'PASSED' not in r.stdout
    assert 'REFUSING' in r.stderr
    # both values named
    assert "'nrca,nrcb,merged'" in r.stderr
    assert "'nrca'" in r.stderr
    # and the correct form
    assert 'export MODULES=nrca,nrcb,merged' in r.stderr
    assert 'sbatch --export=ALL' in r.stderr


def test_the_full_value_in_the_job_passes():
    r = _source(_env(SLURM_EXPORT_ENV=EXPORT_1182, MODULES='nrca,nrcb,merged'))
    assert r.returncode == 0, r.stderr
    assert 'PASSED' in r.stdout
    assert r.stderr == ''


def test_slurm_export_env_ALL_passes():
    """The value reached the job through the environment: the safe route."""
    r = _source(_env(SLURM_EXPORT_ENV='ALL', MODULES='nrca'))
    assert r.returncode == 0, r.stderr
    assert 'PASSED' in r.stdout


def test_no_slurm_export_env_passes():
    r = _source(_env(MODULES='nrca'))
    assert r.returncode == 0, r.stderr
    assert 'PASSED' in r.stdout


def test_the_value_last_in_the_list_is_still_extracted():
    """No following ``,NAME=`` to cut at: the value runs to the end of the string."""
    export = 'ALL,PROPOSAL=1182,MODULES=nrca,nrcb,merged'
    bad = _source(_env(SLURM_EXPORT_ENV=export, MODULES='nrca'))
    assert bad.returncode == 2, bad.stderr
    assert "'nrca,nrcb,merged'" in bad.stderr
    good = _source(_env(SLURM_EXPORT_ENV=export, MODULES='nrca,nrcb,merged'))
    assert good.returncode == 0, good.stderr


# --------------------------------------------------------------------------
# the other guarded names, and what must NOT trigger
# --------------------------------------------------------------------------

def test_each_suffix_truncation_is_refused():
    r = _source(_env(
        SLURM_EXPORT_ENV='ALL,MODULES=nrcb,EACH_SUFFIX=destreak_o004_crf,x_crf,FIELD=004',
        MODULES='nrcb', EACH_SUFFIX='destreak_o004_crf'))
    assert r.returncode == 2, r.stderr
    assert "'destreak_o004_crf,x_crf'" in r.stderr
    assert 'export EACH_SUFFIX=destreak_o004_crf,x_crf' in r.stderr


def test_each_suffix_overrides_truncation_is_refused():
    """Same trap: the second filter would silently take the default suffix."""
    r = _source(_env(
        SLURM_EXPORT_ENV=('ALL,EACH_SUFFIX_OVERRIDES='
                          'F187N:destreak_o007_crf,F210M:destreak_o007_crf'),
        EACH_SUFFIX_OVERRIDES='F187N:destreak_o007_crf'))
    assert r.returncode == 2, r.stderr
    assert 'F210M:destreak_o007_crf' in r.stderr


def test_a_name_that_is_only_a_prefix_of_another_does_not_match():
    """`EACH_SUFFIX=` must not be read out of `EACH_SUFFIX_OVERRIDES=`, and
    `MODULES=` must not match inside `XMODULES=`."""
    r = _source(_env(
        SLURM_EXPORT_ENV='ALL,EACH_SUFFIX_OVERRIDES=F187N:a,F210M:b,XMODULES=q,r',
        EACH_SUFFIX='something_else', MODULES='nrcb',
        EACH_SUFFIX_OVERRIDES='F187N:a,F210M:b'))
    assert r.returncode == 0, r.stderr
    assert 'PASSED' in r.stdout


def test_a_name_not_in_slurm_export_env_is_not_checked():
    r = _source(_env(SLURM_EXPORT_ENV='ALL,PROPOSAL=1182', MODULES='nrca'))
    assert r.returncode == 0, r.stderr


def test_an_empty_intended_value_is_not_compared():
    """`--export=ALL,MODULES=,...` leaves the script default to fill it by design."""
    r = _source(_env(SLURM_EXPORT_ENV='ALL,MODULES=,FIELD=004',
                     MODULES='nrca,nrcb,merged'))
    assert r.returncode == 0, r.stderr


def test_every_truncated_variable_is_named_not_just_the_first():
    r = _source(_env(
        SLURM_EXPORT_ENV='ALL,MODULES=nrca,nrcb,EACH_SUFFIX=a,b,FIELD=004',
        MODULES='nrca', EACH_SUFFIX='a'))
    assert r.returncode == 2
    assert r.stderr.count('REFUSING') == 2
    assert 'export MODULES=nrca,nrcb' in r.stderr
    assert 'export EACH_SUFFIX=a,b' in r.stderr


def test_the_variable_list_is_configurable():
    env = _env(SLURM_EXPORT_ENV='ALL,CROSSBAND_REF=F405N,F410M,FIELD=004',
               CROSSBAND_REF='F405N')
    assert _source(env).returncode == 0          # not guarded by default
    env['REFUSE_TRUNCATED_EXPORT_VARS'] = 'CROSSBAND_REF'
    assert _source(env).returncode == 2


def test_the_helper_is_safe_under_set_eu():
    """The sbatch scripts do not set -eu, but a caller that does must not die on
    an unset variable or a non-matching test before reaching its own code."""
    r = _source(_env(SLURM_EXPORT_ENV='ALL,PROPOSAL=1182'), extra='set -eu; ')
    assert r.returncode == 0, r.stderr
    assert 'PASSED' in r.stdout


def test_the_helper_leaves_no_function_behind():
    r = subprocess.run(
        ['bash', '-c', f'. "{HELPER}"; declare -F _refuse_truncated_export || echo GONE'],
        capture_output=True, text=True, env=_env(), timeout=60)
    assert 'GONE' in r.stdout


# --------------------------------------------------------------------------
# the submitters actually source it, early, and can find it from a spool dir
# --------------------------------------------------------------------------

def _text(name):
    with open(os.path.join(SCRIPTS, name)) as fh:
        return fh.read()


@pytest.mark.parametrize('name', GUARDED_SUBMITTERS)
def test_a_submitter_sources_the_helper_right_after_resolving_modules(name):
    text = _text(name)
    lines = text.split('\n')
    modules_at = [i for i, ln in enumerate(lines)
                  if re.match(r'^MODULES=\$\{MODULES:-', ln)]
    assert len(modules_at) == 1, f'{name}: expected one MODULES default line'
    sourced_at = [i for i, ln in enumerate(lines) if ln.startswith('_RTE_H=')]
    assert sourced_at, f'{name} never locates/sources _refuse_truncated_export.sh'
    assert min(sourced_at) > modules_at[0], (
        f'{name}: the helper is sourced before MODULES is resolved')
    # ...and before any work: nothing but variable setup may sit in between, in
    # particular no python / sbatch / srun / Detector call.
    between = '\n'.join(lines[modules_at[0] + 1:min(sourced_at)])
    assert not re.search(r'^\s*("\$PYTHON"|python|sbatch|srun)\b', between, re.M), (
        f'{name}: work is launched before the truncated-export guard runs')


def _locator_block(name):
    """The helper-sourcing block as literally written in a submitter."""
    lines = _text(name).split('\n')
    i = next(k for k, ln in enumerate(lines) if ln.startswith('_RTE_H='))
    j = next(k for k in range(i, len(lines)) if lines[k].rstrip().endswith('; fi'))
    return '\n'.join(lines[i:j + 1])


@pytest.mark.parametrize('name', GUARDED_SUBMITTERS)
def test_the_block_finds_the_helper_from_a_spool_copy_and_refuses(tmp_path, name):
    """sbatch runs a COPY of the batch script from a spool dir, so the block cannot
    rely on dirname(BASH_SOURCE).  With only SLURM_SUBMIT_DIR pointing at the repo
    (what a hand submission from the checkout has) it must still find the helper."""
    spool = tmp_path / 'var' / 'spool' / 'job1'
    spool.mkdir(parents=True)
    script = spool / 'slurm_script'
    script.write_text('#!/bin/bash\n' + _locator_block(name) + '\necho REACHED\n')
    r = subprocess.run(
        ['bash', str(script)], capture_output=True, text=True, cwd=str(tmp_path),
        env=_env(SLURM_SUBMIT_DIR=REPO, SLURM_EXPORT_ENV=EXPORT_1182,
                 MODULES='nrca'), timeout=60)
    assert r.returncode == 2, (r.stdout, r.stderr)
    assert 'REFUSING' in r.stderr
    assert 'REACHED' not in r.stdout


def test_the_block_finds_the_helper_via_gc_scripts_dir(tmp_path):
    spool = tmp_path / 'spool'
    spool.mkdir()
    script = spool / 'slurm_script'
    script.write_text('#!/bin/bash\n' + _locator_block('submit_reduction.sbatch')
                      + '\necho REACHED\n')
    r = subprocess.run(
        ['bash', str(script)], capture_output=True, text=True, cwd=str(tmp_path),
        env=_env(GC_SCRIPTS_DIR=SCRIPTS, SLURM_EXPORT_ENV=EXPORT_1182,
                 MODULES='nrca'), timeout=60)
    assert r.returncode == 2, (r.stdout, r.stderr)


def test_a_missing_helper_warns_loudly_and_does_not_stop_the_job(tmp_path):
    """A guard that cannot be located must not be the reason a reduction does not
    start -- but it must not vanish silently either."""
    spool = tmp_path / 'spool'
    spool.mkdir()
    script = spool / 'slurm_script'
    script.write_text('#!/bin/bash\n' + _locator_block('submit_reduction.sbatch')
                      + '\necho REACHED\n')
    r = subprocess.run(
        ['bash', str(script)], capture_output=True, text=True, cwd=str(tmp_path),
        env=_env(SLURM_EXPORT_ENV=EXPORT_1182, MODULES='nrca'), timeout=60)
    assert r.returncode == 0, (r.stdout, r.stderr)
    assert 'REACHED' in r.stdout
    assert '_refuse_truncated_export.sh not found' in r.stderr
    assert 'would NOT be caught' in r.stderr


# --------------------------------------------------------------------------
# review of #1448: lower-case next terms, inherited SLURM_EXPORT_ENV, and a
# submit by absolute path from outside the repo
# --------------------------------------------------------------------------

@pytest.mark.parametrize('next_term', ['foo=1', 'Debug=1', '_x=2'])
def test_a_lower_or_mixed_case_next_term_ends_the_value(next_term):
    """``,foo=1`` starts the next --export term exactly as ``,FIELD=004`` does, so
    an intact MODULES followed by it is not a truncation."""
    r = _source(_env(SLURM_EXPORT_ENV=f'ALL,PROPOSAL=1182,MODULES=nrca,{next_term}',
                     MODULES='nrca'))
    assert r.returncode == 0, r.stderr
    assert 'PASSED' in r.stdout


def test_a_real_truncation_before_a_lower_case_term_is_still_refused():
    r = _source(_env(SLURM_EXPORT_ENV='ALL,MODULES=nrca,nrcb,merged,foo=1',
                     MODULES='nrca'))
    assert r.returncode == 2, (r.stdout, r.stderr)
    assert "'nrca,nrcb,merged'" in r.stderr


def test_allow_truncated_export_demotes_the_refusal_and_prints_the_reason():
    """The escape hatch for a SLURM_EXPORT_ENV inherited from a parent job."""
    r = _source(_env(SLURM_EXPORT_ENV=EXPORT_1182, MODULES='merged',
                     ALLOW_TRUNCATED_EXPORT='1',
                     ALLOW_TRUNCATED_EXPORT_REASON='child of an m8 driver job'))
    assert r.returncode == 0, r.stderr
    assert 'PASSED' in r.stdout
    assert 'REFUSING' in r.stderr          # the finding is still printed
    assert 'ALLOW_TRUNCATED_EXPORT=1' in r.stderr
    assert 'child of an m8 driver job' in r.stderr


def test_allow_truncated_export_without_a_reason_says_so():
    r = _source(_env(SLURM_EXPORT_ENV=EXPORT_1182, MODULES='nrca',
                     ALLOW_TRUNCATED_EXPORT='1'))
    assert r.returncode == 0, r.stderr
    assert 'NO REASON GIVEN' in r.stderr


@pytest.mark.parametrize('value', ['yes', 'true', '0', ''])
def test_allow_truncated_export_must_be_exactly_one(value):
    r = _source(_env(SLURM_EXPORT_ENV=EXPORT_1182, MODULES='nrca',
                     ALLOW_TRUNCATED_EXPORT=value))
    assert r.returncode == 2, (r.stdout, r.stderr)


#: submit scripts that may themselves run inside a SLURM job and call sbatch
IN_JOB_SUBMITTERS = [
    'submit_cataloging_chain.sh',
    'submit_cataloging_perframe.sh',
    'submit_cataloging_m8.sh',
    'run_field_retie_loop.sh',
]


@pytest.mark.parametrize('name', IN_JOB_SUBMITTERS)
def test_an_in_job_submitter_clears_the_parent_export_before_any_sbatch(name):
    """A child submitted with no --export (or a bare --export=ALL) inherits the
    parent's SLURM_EXPORT_ENV; the helper would judge the child against it."""
    lines = _text(name).split('\n')
    unset_at = [i for i, ln in enumerate(lines) if ln.strip() == 'unset SLURM_EXPORT_ENV']
    assert unset_at, f'{name} does not unset SLURM_EXPORT_ENV'
    sbatch_at = [i for i, ln in enumerate(lines)
                 if re.search(r'(^|[\s=(])sbatch\s', ln) and not ln.lstrip().startswith('#')]
    assert sbatch_at, f'{name}: no sbatch call found (test premise)'
    assert min(unset_at) < min(sbatch_at), (
        f'{name}: SLURM_EXPORT_ENV is cleared only after the first sbatch call')


@pytest.mark.parametrize('name', GUARDED_SUBMITTERS)
def test_the_block_finds_the_helper_from_the_submitted_command_path(tmp_path, name):
    """Submitted by absolute path from outside the repo, PIPE_ROOT and
    GC_SCRIPTS_DIR unset: only scontrol's Command= names the real location."""
    spool = tmp_path / 'spool'
    spool.mkdir()
    script = spool / 'slurm_script'
    script.write_text('#!/bin/bash\n' + _locator_block(name)
                      + '\necho REACHED\n')
    fakebin = tmp_path / 'bin'
    fakebin.mkdir()
    (fakebin / 'scontrol').write_text(
        '#!/bin/bash\n'
        'echo "JobId=$3 JobName=x"\n'
        f'echo "   Command={os.path.join(SCRIPTS, name)}"\n'
        'echo "   WorkDir=/orange/adamginsburg/jwst"\n')
    (fakebin / 'scontrol').chmod(0o755)
    env = _env(SLURM_JOB_ID='12345', SLURM_EXPORT_ENV=EXPORT_1182, MODULES='nrca')
    env['PATH'] = f'{fakebin}:{env["PATH"]}'
    r = subprocess.run(['bash', str(script)], capture_output=True, text=True,
                       cwd=str(tmp_path), env=env, timeout=60)
    assert r.returncode == 2, (r.stdout, r.stderr)
    assert 'REFUSING' in r.stderr
    assert 'REACHED' not in r.stdout


@pytest.mark.parametrize('name', GUARDED_SUBMITTERS)
def test_a_failing_scontrol_does_not_stop_the_block_under_set_e(tmp_path, name):
    spool = tmp_path / 'spool'
    spool.mkdir()
    script = spool / 'slurm_script'
    script.write_text('#!/bin/bash\nset -euo pipefail\n'
                      + _locator_block(name) + '\necho REACHED\n')
    fakebin = tmp_path / 'bin'
    fakebin.mkdir()
    (fakebin / 'scontrol').write_text('#!/bin/bash\nexit 1\n')
    (fakebin / 'scontrol').chmod(0o755)
    env = _env(SLURM_JOB_ID='12345', MODULES='nrca')
    env['PATH'] = f'{fakebin}:{env["PATH"]}'
    r = subprocess.run(['bash', str(script)], capture_output=True, text=True,
                       cwd=str(tmp_path), env=env, timeout=60)
    assert r.returncode == 0, (r.stdout, r.stderr)
    assert 'REACHED' in r.stdout


def test_the_seven_locator_blocks_are_identical():
    """The behavioural tests above run each block, but a block edited in one
    submitter only would drift silently; keep them byte-identical."""
    blocks = {name: _locator_block(name) for name in GUARDED_SUBMITTERS}
    ref = blocks['submit_reduction.sbatch']
    differ = [name for name, b in blocks.items() if b != ref]
    assert not differ, f'locator block differs from submit_reduction.sbatch in: {differ}'
