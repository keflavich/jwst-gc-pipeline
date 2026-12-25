"""Fan-out frame sharding (``photometry.frame_shards``).

A frame that two passes of one phase fit (its module pass and the merged pass)
must be fitted by one fan-out task, because the passes share the frame's
unlabelled saturated-star products.
"""
import pathlib

import pytest

from jwst_gc_pipeline.photometry import frame_shards
from jwst_gc_pipeline.photometry.frame_shards import (
    frame_shard_keys, frames_of_shard, shared_frames)


def _frames(detectors, exposures=6, pipeline='/data/F212N/pipeline'):
    """Frame paths named like GC Treasury 10678 o105, sorted as cataloging lists them."""
    return sorted(
        f'{pipeline}/jw10678105001_02101_{e:05d}_{d}_destreak_o105_crf.fits'
        for e in range(1, exposures + 1) for d in detectors)


SW_A = [f'nrca{i}' for i in range(1, 5)]
SW_B = [f'nrcb{i}' for i in range(1, 5)]


def _passes(a_dets, b_dets):
    """The nrca, nrcb and merged passes of one filter."""
    return {'nrca': _frames(a_dets), 'nrcb': _frames(b_dets),
            'merged': _frames(a_dets + b_dets)}


def _owners(passes, n_shards):
    """frame name -> {shard of every pass that lists it}."""
    owners = {}
    for name, frames in passes.items():
        others = [f for other, f in passes.items() if other != name]
        for shard_i in range(n_shards):
            for j in frames_of_shard(frames, others, shard_i, n_shards):
                owners.setdefault(frames[j].rsplit('/', 1)[1], {})[name] = shard_i
    return owners


@pytest.mark.parametrize('a_dets,b_dets', [(SW_A, SW_B),
                                           (['nrcalong'], ['nrcblong'])])
@pytest.mark.parametrize('n_shards', [1, 3, 8, 16, 64])
def test_every_pass_of_a_frame_runs_in_one_shard(a_dets, b_dets, n_shards):
    passes = _passes(a_dets, b_dets)
    owners = _owners(passes, n_shards)
    assert len(owners) == len(passes['merged'])
    for name, by_pass in owners.items():
        assert set(by_pass) == {'merged', 'nrca' if '_nrca' in name else 'nrcb'}
        assert len(set(by_pass.values())) == 1, (name, by_pass)


@pytest.mark.parametrize('n_shards', [1, 5, 8, 16])
def test_each_pass_is_partitioned_exactly_once(n_shards):
    passes = _passes(SW_A, SW_B)
    for name, frames in passes.items():
        others = [f for other, f in passes.items() if other != name]
        seen = []
        for shard_i in range(n_shards):
            seen.extend(frames_of_shard(frames, others, shard_i, n_shards))
        assert sorted(seen) == list(range(len(frames)))


def test_the_position_rule_splits_a_frame_across_shards():
    # The o105 case: with each pass keyed by its own positions, nrcb3 exposure
    # 1 is in task 2 for the nrcb pass and in task 6 for the merged pass.
    passes = _passes(SW_A, SW_B)
    name = 'jw10678105001_02101_00001_nrcb3_destreak_o105_crf.fits'
    by_position = {p: [f.rsplit('/', 1)[1] for f in frames].index(name) % 8
                   for p, frames in passes.items() if p != 'nrca'}
    assert by_position == {'nrcb': 2, 'merged': 6}
    assert {s for s in _owners(passes, 8)[name].values()} == {6}


def test_the_merged_pass_keeps_its_positions():
    passes = _passes(SW_A, SW_B)
    merged = passes['merged']
    assert frame_shard_keys(merged, [passes['nrca'], passes['nrcb']]) == \
        list(range(len(merged)))


@pytest.mark.parametrize('modules', [['nrcb'], ['merged'], ['nrca', 'nrcb']])
def test_passes_without_shared_frames_are_sharded_as_before(modules):
    passes = {m: _passes(SW_A, SW_B)[m] for m in modules}
    for name, frames in passes.items():
        others = [f for other, f in passes.items() if other != name]
        assert not shared_frames(frames, others)
        assert frame_shard_keys(frames, others) == list(range(len(frames)))


def test_frames_are_matched_by_file_name():
    a = _frames(['nrca1'], pipeline='/one/pipeline')
    merged = _frames(['nrca1', 'nrcb1'], pipeline='/two/pipeline')
    keys_a = frame_shard_keys(a, [merged])
    keys_m = frame_shard_keys(merged, [a])
    by_name = dict(zip((f.rsplit('/', 1)[1] for f in merged), keys_m))
    assert keys_a == [by_name[f.rsplit('/', 1)[1]] for f in a]


def test_every_shard_gets_work_in_the_10678_layout():
    passes = _passes(SW_A, SW_B)
    load = [0] * 8
    for name, frames in passes.items():
        others = [f for other, f in passes.items() if other != name]
        for shard_i in range(8):
            load[shard_i] += len(frames_of_shard(frames, others, shard_i, 8))
    assert load == [12] * 8


def test_cataloging_slices_with_the_frame_keys():
    source = (pathlib.Path(frame_shards.__file__).parent
              / 'cataloging.py').read_text()
    assert 'frames_of_shard(all_frames, _other_passes' in source
    assert 'if j % shard_n == shard_i]' not in source
