"""Keep MIRI pixels that saturate late in the ramp but still have a usable slope.

The ``SATURATED`` bit of a cal/crf ``DQ`` plane means "some group saturated".  In
long MIRI exposures of bright fields that is most of the detector (gc3571 o005
F770W: 65% of the active pixels), while nearly all of those pixels have two or
more good groups and a valid rate.  Cataloging drops every ``SATURATED`` pixel,
and the saturated-star fit masks them, so the stars on them are either missing
or measured from their wings only.

For MIRI the sibling ``_ramp.fits`` GROUPDQ therefore decides, in memory, for
every ``SATURATED`` pixel:

* a usable slope: the ``SATURATED`` bit is cleared;
* no usable slope: ``SATURATED`` stays and ``DO_NOT_USE`` is added.  This covers
  pixels with a single good group, whose rate is not a slope and reads too high.

A usable slope is a pair of consecutive groups that are neither saturated nor
``DO_NOT_USE``, with no jump between them.  One pair is enough: in gc3571 o005
F560W the ratio of such pixels to the scaled PSF is within about 10% of the ratio
for pixels with two or three pairs.
An integration with good groups but no such pair spoils the pixel, because its
single-group rate is averaged into the result.

``MIRI_USABLE_SLOPE_DQ`` controls this:

* ``auto`` (default): on.  A frame without a ``_ramp.fits``, or a cutout whose
  shape differs from its ramp, keeps its DQ as is, with a warning.
* ``1``: on, and such a frame is an error.
* ``0``: off.

``MIRI_FIRSTGROUP_SAT_DQ`` is the older switch for the same problem.  It keeps
``SATURATED`` only where group 0 saturates.  Group 0 is ``DO_NOT_USE`` in most
MIRI ramps (it stays usable where group 1 or 2 saturates), so that test also
clears the bit on pixels with one usable group or none, and the saturated-star
finder then misses those cores.  It replaces the default when it is set; setting
both switches to 1 is an error.
"""
import os
import warnings
import zlib

import numpy as np
from astropy.io import fits
from jwst.datamodels import dqflags

ENV = 'MIRI_USABLE_SLOPE_DQ'
OLD_ENV = 'MIRI_FIRSTGROUP_SAT_DQ'

SATURATED = dqflags.pixel['SATURATED']
DO_NOT_USE = dqflags.pixel['DO_NOT_USE']
JUMP_DET = dqflags.pixel['JUMP_DET']


class MIRIUsableSlopeWarning(UserWarning):
    """A MIRI frame kept its any-group SATURATED flags."""


def mode():
    """``'auto'`` (default), ``'1'`` or ``'0'``."""
    raw = os.environ.get(ENV, '').strip().lower() or 'auto'
    if raw not in ('auto', '0', '1'):
        raise ValueError(f"{ENV}={raw!r}: expected 'auto' (default), '1' or '0'")
    return raw


def enabled(instrument):
    """True when ``instrument`` is MIRI and the switch is not off."""
    if 'MIRI' not in str(instrument).upper() or mode() == '0':
        return False
    if int(os.environ.get(OLD_ENV, 0)):
        if mode() == '1':
            raise ValueError(f"{ENV} and {OLD_ENV} are both set; unset {OLD_ENV}")
        _say_once(f"{OLD_ENV}=1 replaces the default {ENV}=auto: SATURATED "
                  f"is kept only where group 0 saturates")
        return False
    return True


_SAID = set()


def _say_once(msg):
    if msg not in _SAID:
        _SAID.add(msg)
        print(f"NOTE: {msg}", flush=True)


def usable_slope_mask(groupdq):
    """(ny, nx) mask of pixels with a usable slope, from a 4-D GROUPDQ."""
    good = (groupdq & (SATURATED | DO_NOT_USE)) == 0
    no_jump = (groupdq[:, 1:] & JUMP_DET) == 0
    has_pair = (good[:, 1:] & good[:, :-1] & no_jump).any(axis=1)
    single_group = good.any(axis=1) & ~has_pair
    return has_pair.any(axis=0) & ~single_group.any(axis=0)


def _load_usable_slope_mask(filename):
    """The frame's usable-slope mask, or None when it has no ``_ramp.fits``."""
    from jwst_gc_pipeline.reduction.saturated_star_finding import _find_ramp_for
    ramp = _find_ramp_for(filename)
    if ramp is None:
        return None
    return usable_slope_mask(fits.getdata(ramp, extname='GROUPDQ'))


def _cannot_apply(filename, why, error):
    """Raise ``error`` when the switch is ``1``, warn when it is ``auto``."""
    msg = f"{ENV}={mode()}: {os.path.basename(str(filename))}: {why}"
    if mode() == '1':
        raise error(msg)
    msg += "; its SATURATED flags are used as they are"
    print(f"WARNING: {msg}", flush=True)
    warnings.warn(msg, MIRIUsableSlopeWarning, stacklevel=3)


def keep_usable_slopes(dq, filename, instrument):
    """Return ``dq`` with ``SATURATED`` limited to pixels without a usable slope.

    ``dq`` itself is not modified.  It is returned as is when the switch is off
    or the frame is not MIRI.
    """
    if dq is None or not enabled(instrument):
        return dq
    usable = _load_usable_slope_mask(filename)
    if usable is None:
        _cannot_apply(filename, "no sibling _ramp.fits", FileNotFoundError)
        return dq
    if usable.shape != dq.shape:
        _cannot_apply(filename, f"DQ shape {dq.shape} differs from its ramp, "
                      f"{usable.shape}; cutouts are not supported", ValueError)
        return dq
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
    if mode() == '0':
        return ''
    try:
        instrument = fits.getheader(filename).get('INSTRUME', '')
    except OSError:
        return ''
    if not enabled(instrument):
        return ''
    mask = _load_usable_slope_mask(filename)
    if mask is None:
        return ''
    return f"us{zlib.crc32(np.packbits(mask).tobytes()):08x}"
