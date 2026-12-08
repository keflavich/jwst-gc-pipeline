"""Keep MIRI pixels that saturate late in the ramp but still have a usable slope.

The ``SATURATED`` bit of a cal/crf ``DQ`` plane means "some group saturated".  In
long MIRI exposures of bright fields that is most of the detector (gc3571 o005
F770W: 65% of the active pixels), while nearly all of those pixels have two or
more good groups and a valid rate.  Cataloging drops every ``SATURATED`` pixel,
and the saturated-star fit masks them, so the stars on them are either missing
or measured from their wings only.

With ``MIRI_USABLE_SLOPE_DQ=1`` (default off, MIRI only) the sibling
``_ramp.fits`` GROUPDQ decides, in memory, for every ``SATURATED`` pixel:

* a usable slope: the ``SATURATED`` bit is cleared;
* no usable slope: ``SATURATED`` stays and ``DO_NOT_USE`` is added.  This covers
  pixels with a single good group, whose rate is not a slope and reads too high.

A usable slope is a pair of consecutive groups that are neither saturated nor
``DO_NOT_USE``, with no jump between them.  One pair is enough: in gc3571 o005
F560W the ratio of such pixels to the scaled PSF is within about 10% of the ratio
for pixels with two or three pairs.
An integration with good groups but no such pair spoils the pixel, because its
single-group rate is averaged into the result.

``MIRI_FIRSTGROUP_SAT_DQ`` is the older switch for the same problem.  It keeps
``SATURATED`` only where group 0 saturates.  Group 0 is ``DO_NOT_USE`` in most
MIRI ramps (it stays usable where group 1 or 2 saturates), so that test also
clears the bit on pixels with one usable group or none, and the saturated-star
finder then misses those cores.  Setting both switches is an error.
"""
import os
import zlib

import numpy as np
from astropy.io import fits
from jwst.datamodels import dqflags

ENV = 'MIRI_USABLE_SLOPE_DQ'
OLD_ENV = 'MIRI_FIRSTGROUP_SAT_DQ'

SATURATED = dqflags.pixel['SATURATED']
DO_NOT_USE = dqflags.pixel['DO_NOT_USE']
JUMP_DET = dqflags.pixel['JUMP_DET']


def enabled(instrument):
    """True when the switch is on and ``instrument`` is MIRI."""
    if 'MIRI' not in str(instrument).upper() or not int(os.environ.get(ENV, 0)):
        return False
    if int(os.environ.get(OLD_ENV, 0)):
        raise ValueError(f"{ENV} and {OLD_ENV} are both set; unset {OLD_ENV}")
    return True


def usable_slope_mask(groupdq):
    """(ny, nx) mask of pixels with a usable slope, from a 4-D GROUPDQ."""
    good = (groupdq & (SATURATED | DO_NOT_USE)) == 0
    no_jump = (groupdq[:, 1:] & JUMP_DET) == 0
    has_pair = (good[:, 1:] & good[:, :-1] & no_jump).any(axis=1)
    single_group = good.any(axis=1) & ~has_pair
    return has_pair.any(axis=0) & ~single_group.any(axis=0)


def _load_usable_slope_mask(filename):
    from jwst_gc_pipeline.reduction.saturated_star_finding import _find_ramp_for
    ramp = _find_ramp_for(filename)
    if ramp is None:
        raise FileNotFoundError(
            f"{ENV}=1 needs the _ramp.fits of {filename}, and there is none")
    return usable_slope_mask(fits.getdata(ramp, extname='GROUPDQ'))


def keep_usable_slopes(dq, filename, instrument):
    """Return ``dq`` with ``SATURATED`` limited to pixels without a usable slope.

    ``dq`` itself is not modified.  It is returned as is when the switch is off
    or the frame is not MIRI.
    """
    if dq is None or not enabled(instrument):
        return dq
    usable = _load_usable_slope_mask(filename)
    if usable.shape != dq.shape:
        raise ValueError(f"{ENV}: DQ shape {dq.shape} of {filename} differs from "
                         f"its ramp, {usable.shape}; cutouts are not supported")
    sat = (dq & SATURATED) != 0
    out = dq.copy()
    out[sat & usable] &= ~np.array(SATURATED, dtype=dq.dtype)
    out[sat & ~usable] |= np.array(DO_NOT_USE, dtype=dq.dtype)
    print(f"miri_saturation_dq ({os.path.basename(filename)}): {int(sat.sum())} "
          f"SATURATED px, {int((sat & usable).sum())} with a usable slope kept, "
          f"{int((sat & ~usable).sum())} lost", flush=True)
    return out


def signature(filename):
    """Satstar cache-key part: ``'us<crc32>'`` of the usable-slope mask, or ``''``.

    The checksum makes a Detector1 rerun that changes GROUPDQ refit the star
    catalogs cached for the frame.
    """
    if not int(os.environ.get(ENV, 0)):
        return ''
    if not enabled(fits.getheader(filename).get('INSTRUME', '')):
        return ''
    mask = _load_usable_slope_mask(filename)
    return f"us{zlib.crc32(np.packbits(mask).tobytes()):08x}"
