"""Which fan-out task fits which frame (``--manual-frame-shard I/N``).

A phase run as a per-frame fan-out gives array task ``I`` of ``N`` the frames
whose shard key ``k`` has ``k % N == I``.  Each pass of a phase (one module
label of one filter: ``nrca``, ``nrcb``, ``merged``, ...) has its own frame
list, and a detector's frames are in its module pass and in the ``merged`` pass.

Some per-frame products carry no pass label.  The saturated-star catalog,
model, residual and rejected-candidate files are named after the frame and the
phase only, so the first pass to reach a frame fits them and every later pass
reuses them (``load_or_make_satstar_catalog``).  In an unsharded run that is
always the module pass, which runs first.

When the key is the frame's position in its own pass, the module pass and the
merged pass of one frame can fall in two tasks.  Which of the two fits the
saturated stars then depends on which task reaches the frame first.  That
changes the per-frame catalogs slightly: the fitting pass uses the satstar
table as the fit wrote it, and a reusing pass reads it back through the cache
path, which finalizes its columns and recomputes its sky positions from the
pixel centroids.  The passes also call the fit with different arguments (the
merged pass asks for a merged PSF grid when one exists).  Two tasks that reach
the frame at the same time both fit it and both write the same files.

``frame_shard_keys`` keys the frames of a pass that shares a frame with another
pass by their position in the sorted union of every pass's frames.  All passes
of such a frame then run in one task, in pass order, as in an unsharded run.  A
pass that shares no frame keeps the positions in its own list, so a run without
shared frames is sharded as before.
"""
import os


def _frame_id(path):
    """Frames are matched across passes by file name."""
    return os.path.basename(str(path))


def shared_frames(pass_frames, other_pass_frames):
    """File names of the frames of ``pass_frames`` that another pass also lists."""
    mine = {_frame_id(f) for f in pass_frames}
    others = set()
    for frames in other_pass_frames:
        others.update(_frame_id(f) for f in frames)
    return mine & others


def frame_shard_keys(pass_frames, other_pass_frames):
    """The shard key of each frame of one pass.

    Parameters
    ----------
    pass_frames : sequence of str
        The frames of this pass, in the order the pass fits them.
    other_pass_frames : iterable of sequences of str
        The frame lists of the phase's other passes for the same filter.

    Returns
    -------
    list of int
        One key per entry of ``pass_frames``.  Task ``I`` of ``N`` fits the
        frames whose key ``k`` has ``k % N == I``.  A pass that shares no frame
        with another pass gets ``0, 1, 2, ...``; otherwise each frame gets its
        position in the sorted union of all the passes' frame names, which is
        the same in every pass that lists it.
    """
    other_pass_frames = [list(frames) for frames in other_pass_frames]
    if not shared_frames(pass_frames, other_pass_frames):
        return list(range(len(pass_frames)))
    union = {_frame_id(f) for f in pass_frames}
    for frames in other_pass_frames:
        union.update(_frame_id(f) for f in frames)
    position = {name: i for i, name in enumerate(sorted(union))}
    return [position[_frame_id(f)] for f in pass_frames]


def frames_of_shard(pass_frames, other_pass_frames, shard_i, shard_n):
    """Indices into ``pass_frames`` of the frames task ``shard_i`` of ``shard_n`` fits."""
    keys = frame_shard_keys(pass_frames, other_pass_frames)
    return [j for j, k in enumerate(keys) if k % shard_n == shard_i]
