"""Undo MIRI JUMP flags that leave a bright, uncontaminated ramp without a slope.

The problem
-----------
The slope of a bright MIRI pixel falls smoothly along the ramp (brighter-fatter
effect plus residual nonlinearity; gc3571 F560W, star peak: 2036 -> 1417 DN/s
over 12 groups).  The jump step reads the steep start as a cosmic ray, and the
MIRI CRDS parameters (``after_jump_flag_dn1/dn2`` = 500 / 1000 DN above the
median difference, ``time1/time2`` = 15 / 3000 s) then flag the groups after it.
Group 0 is DO_NOT_USE, so group 1 is all that is left.  ``PipelineMIRI.py`` runs
``ramp_fit`` with ``suppress_one_group=False``, which turns the accumulated
signal of that one group into a rate 2.2-3.2 times too high.

In short ramps few of these pixels are flagged SATURATED (13% in Treasury tile
o040), but the outlier step of Image3 masks most of them (93% in four Treasury
tiles), so the PSF fit loses the star's center.  In long ramps most are flagged
SATURATED (gc3571 o005: 91% in F560W, 95% in F770W).

Measured 2026-12-07 on aperture fluxes of the same stars in gc3571 (40 groups)
and gc1266 (5 groups x 8 integrations): +0.47 to +0.55 mag in F560W and +0.39
to +0.41 mag in F770W for stars above a sharp brightness threshold.  Treasury
10678 F770W (6 groups; first exposure of 66 tiles): a median of 44 of ~1350 star
peaks per frame.

A real hit has the same effect in a short ramp: the flagged groups after it
leave group 1 alone, and the rate is again too high.

The fix
-------
A post-hook on the jump step.  It acts only on a ramp (one pixel, one
integration) where the JUMP flags leave no pair of consecutive groups that
``ramp_fit`` can difference.  There it compares the differences between the
groups that are neither SATURATED nor DO_NOT_USE with their median, and removes
the JUMP flag from every group whose difference is <= ``SMOOTH_MAX_RATIO`` x
that median:

* a curved ramp without a hit loses all its JUMP flags and is fitted whole;
* a ramp with a hit, or with charge spilled from a saturated neighbor, keeps
  the flag on the steep step only, so ``ramp_fit`` uses the parts before and
  after it.

The median is the lower of the two middle values when their number is even,
because hits and spilled charge only add signal.  A ramp whose median
difference is not positive holds no measurable signal and is set to DO_NOT_USE.

Ramps that keep a usable pair stay as the jump step flagged them, so cosmic-ray
rejection elsewhere does not change.  Ramps left with one group by saturation
alone are not touched either.
"""
import numpy as np

DO_NOT_USE = 1
SATURATED = 2
JUMP_DET = 4

#: Largest group-to-group difference, relative to the median one, that counts
#: as curvature.  False flags at star peaks measure <= 1.24 (99th percentile in
#: two of three gc3571 F560W frames) and <= 1.11 in F770W; hits are mostly 1.3-5.
SMOOTH_MAX_RATIO = 1.25

#: What ``PipelineMIRI.py`` passes as the jump step's ``post_hooks`` entry.  A
#: dotted name, because stpipe runs a function OBJECT as a system command.
JUMP_POST_HOOK = 'jwst_gc_pipeline.reduction.miri_false_jump.restore_false_jumps'


def repair_groupdq(data, groupdq):
    """Repair the ramps of one integration that JUMP flags left without a slope.

    Parameters
    ----------
    data, groupdq : ndarray, shape (ngroups, ny, nx)
        Linearized ramp and its GROUPDQ, after the jump step.  ``groupdq`` is
        changed in place.

    Returns
    -------
    n_repaired, n_masked : int
        Ramps that have a usable slope again, and ramps set to DO_NOT_USE.
    """
    usable = (groupdq & (DO_NOT_USE | SATURATED)) == 0
    pair = usable[1:] & usable[:-1]
    # ramp_fit starts a new segment AT a JUMP group, so the difference that ends
    # on a JUMP group is the one it cannot use.
    kept = pair & ((groupdq[1:] & JUMP_DET) == 0)
    lost = pair.any(axis=0) & ~kept.any(axis=0)
    if not lost.any():
        return 0, 0
    pair = pair[:, lost]
    dq = groupdq[:, lost]
    diffs = np.where(pair, np.diff(data[:, lost].astype('float64'), axis=0),
                     np.inf)
    # Excluded differences are +inf and sort last, so the lower median of the
    # n real ones is element (n - 1) // 2.
    rank = (pair.sum(axis=0) - 1) // 2
    median = np.take_along_axis(np.sort(diffs, axis=0), rank[None], axis=0)[0]
    positive = median > 0
    clear = pair & positive & (diffs <= SMOOTH_MAX_RATIO * median)
    dq[1:][clear] &= np.uint8(0xFF ^ JUMP_DET)
    dq[:, ~positive] |= np.uint8(DO_NOT_USE)
    groupdq[:, lost] = dq
    return int(positive.sum()), int((~positive).sum())


def restore_false_jumps(model):
    """Post-hook for ``JumpStep``: repair GROUPDQ and return the model.

    Returns the input unchanged when the jump step did not run.
    """
    if model.meta.cal_step.jump != 'COMPLETE':
        print("miri_false_jump: jump step did not complete; GROUPDQ unchanged")
        return model
    groupdq = np.array(model.groupdq)
    counts = [repair_groupdq(model.data[integ], groupdq[integ])
              for integ in range(groupdq.shape[0])]
    model.groupdq = groupdq
    n_repaired, n_masked = np.sum(counts, axis=0)
    print(f"miri_false_jump: {n_repaired} ramps had no usable slope after the "
          f"jump step and were repaired, {n_masked} without signal set to "
          f"DO_NOT_USE ({len(counts)} integration(s))")
    return model
