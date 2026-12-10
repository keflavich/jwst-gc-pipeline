"""JUMP flags that leave a MIRI ramp without a slope are removed except at steep
steps; every other ramp is left alone (``miri_false_jump``)."""
import ast
import os
from types import SimpleNamespace

import numpy as np
import pytest

from jwst_gc_pipeline.reduction import miri_false_jump as mfj
from jwst_gc_pipeline.reduction.miri_false_jump import (repair_groupdq,
                                                        restore_false_jumps)

DNU, SAT, JUMP = mfj.DO_NOT_USE, mfj.SATURATED, mfj.JUMP_DET

# Group-to-group differences (DN/s) and GROUPDQ copied from real star peaks.
CURVED_40 = ([2036, 1957, 1871, 1820, 1798, 1720, 1692, 1641, 1593, 1548, 1462,
              1417, -2976],
             [1, 0, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 2])    # gc3571 F560W
CURVED_6 = ([4970, 4717, 4493, 4180, -2922], [1, 0, 4, 4, 4, 3])  # 10678 F770W
HIT_6 = ([1292, 1295, 2896, 1201, 1151], [1, 0, 4, 4, 4, 1])      # 10678 F770W


def _ramp(diffs, dq):
    """One-pixel (ngroups, 1, 1) ramp; 2.775 s per group."""
    data = np.concatenate([[5000.], 5000. + 2.775 * np.cumsum(diffs)])
    return (data.astype('f4')[:, None, None],
            np.array(dq, dtype='u1')[:, None, None])


def _model(ramps, jump='COMPLETE'):
    """Model stand-in: one pixel, one integration per entry of ``ramps``."""
    data, dq = zip(*(_ramp(*r) for r in ramps))
    return SimpleNamespace(data=np.stack(data), groupdq=np.stack(dq),
                           meta=SimpleNamespace(
                               cal_step=SimpleNamespace(jump=jump)))


@pytest.mark.parametrize('ramp', [CURVED_40, CURVED_6])
def test_curved_ramp_gets_its_groups_back(ramp):
    model = restore_false_jumps(_model([ramp]))
    expected = np.array(ramp[1]) & ~JUMP
    np.testing.assert_array_equal(model.groupdq[0, :, 0, 0], expected)


def test_hit_keeps_its_flag_and_splits_the_ramp():
    """Groups 1-2 and 3-4 are usable; the step from 2 to 3 is the hit."""
    model = restore_false_jumps(_model([HIT_6]))
    np.testing.assert_array_equal(model.groupdq[0, :, 0, 0], [1, 0, 0, 4, 0, 1])


def test_only_the_affected_integration_changes():
    clean = ([1292, 1295, 2896, 1201, 1151], [1, 0, 0, 4, 4, 1])
    model = restore_false_jumps(_model([clean, HIT_6, clean]))
    for integ in (0, 2):
        np.testing.assert_array_equal(model.groupdq[integ, :, 0, 0], clean[1])
    np.testing.assert_array_equal(model.groupdq[1, :, 0, 0], [1, 0, 0, 4, 0, 1])


@pytest.mark.parametrize('dq', [
    [1, 0, 4, 0, 0, 1],   # ordinary hit: slope from groups 2-4
    [1, 0, 0, 4, 4, 1],   # slope from groups 1-2
    [1, 0, 4, 0, 4, 1],   # JUMP group 2 starts a segment, so 2-3 is usable
    [1, 0, 2, 2, 2, 3],   # one group left by saturation, no JUMP flag
    [1, 1, 1, 1, 1, 1],
])
def test_other_ramps_are_left_alone(dq):
    """Includes a hit-like step: these must not change whatever the data say."""
    model = restore_false_jumps(_model([(HIT_6[0], dq)]))
    np.testing.assert_array_equal(model.groupdq[0, :, 0, 0], dq)


def _repair(diffs, dq):
    data, groupdq = _ramp(diffs, dq)
    counts = repair_groupdq(data, groupdq)
    return counts, groupdq[:, 0, 0].tolist()


def test_single_difference_is_restored():
    assert _repair([6000, 5800, -2000, 200, 0], [1, 0, 4, 2, 2, 3]) == (
        (1, 0), [1, 0, 0, 2, 2, 3])


@pytest.mark.parametrize('diffs, expected', [
    ([1000, 1000, 3000, 0, 0], [1, 0, 0, 4, 2, 3]),
    ([1000, 3000, 1000, 0, 0], [1, 0, 4, 0, 2, 3]),
])
def test_of_two_differences_the_smaller_is_trusted(diffs, expected):
    assert _repair(diffs, [1, 0, 4, 4, 2, 3]) == ((1, 0), expected)


def test_saturated_groups_do_not_enter_the_comparison():
    """With the negative step into saturation counted, the median would drop
    and the two good differences would look like hits."""
    assert _repair([5000, 4900, 4800, -9000, -9000], [1, 0, 4, 4, 2, 2]) == (
        (1, 0), [1, 0, 0, 0, 2, 2])


def test_no_signal_is_masked():
    (repaired, masked), dq = _repair([-5, -6, -4, -5, 0], [1, 0, 4, 4, 4, 1])
    assert (repaired, masked) == (0, 1)
    assert all(v & DNU for v in dq)


@pytest.mark.parametrize('offset, flag', [(-.02, 0), (.02, JUMP)])
def test_threshold(offset, flag):
    step = 1000 * (mfj.SMOOTH_MAX_RATIO + offset)
    assert _repair([1000, step, 1000, 1000, 0], [1, 0, 4, 4, 4, 1])[1] == [
        1, 0, flag, 0, 0, 1]


def test_pixels_are_independent():
    """Pixels with different numbers of usable differences in one call."""
    cases = [CURVED_6, HIT_6, ([1000, 1000, 1000, 0, 0], [1, 0, 0, 4, 2, 3])]
    data, dq = (np.concatenate(a, axis=2) for a in zip(*(_ramp(*c) for c in cases)))
    assert repair_groupdq(data, dq) == (2, 0)
    assert dq[:, 0, :].T.tolist() == [[1, 0, 0, 0, 0, 3], [1, 0, 0, 4, 0, 1],
                                      [1, 0, 0, 4, 2, 3]]


@pytest.mark.parametrize('status', ['SKIPPED', None])
def test_no_change_when_the_jump_step_did_not_run(status):
    model = restore_false_jumps(_model([CURVED_6], jump=status))
    np.testing.assert_array_equal(model.groupdq[0, :, 0, 0], CURVED_6[1])


def test_pipeline_miri_passes_the_hook_to_the_jump_step():
    path = os.path.join(os.path.dirname(mfj.__file__), 'PipelineMIRI.py')
    with open(path) as fh:
        tree = ast.parse(fh.read())
    assigned = [node.value for node in ast.walk(tree)
                if isinstance(node, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == 'detector1_steps'
                        for t in node.targets)]
    assert len(assigned) == 1
    steps = {k.value: ast.unparse(v)
             for k, v in zip(assigned[0].keys, assigned[0].values)}
    assert steps['jump'] == "{'post_hooks': [JUMP_POST_HOOK]}"


def test_stpipe_resolves_the_hook_to_the_function():
    """stpipe runs anything it cannot import as a system command."""
    hooks = pytest.importorskip('stpipe.hooks')
    from stpipe.function_wrapper import FunctionWrapper
    from stpipe.step import Step
    hook = hooks.hook_from_string(Step(output_ext='.fits'), 'post', 0,
                                  mfj.JUMP_POST_HOOK)
    assert isinstance(hook, FunctionWrapper)
    assert hook._func is restore_false_jumps


def test_module_is_in_the_imaging_fingerprint():
    from jwst_gc_pipeline.versioning.fingerprint import STAGE_CODE_FILES
    assert ('jwst_gc_pipeline/reduction/miri_false_jump.py'
            in STAGE_CODE_FILES['imaging'])
