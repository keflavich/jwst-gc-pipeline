"""Static list of recurring warm detector pixels that the mosaic builders drop.

Some long-wave NIRCam pixels are bright in nearly every exposure: on gc-treasury
10678 F480M, nrcalong pixel (1909, 1413) stands more than 100 MJy/sr above its
5x5 neighbourhood with JUMP_DET set in 24-30 of the 30 exposures of five tiles.
The jump step flags such a pixel but leaves it usable, so ``ResampleStep`` puts
it into the data mosaic, no catalog model subtracts it, and the merged-catalog
residual keeps a one-pixel peak at the sky position of each exposure.  The
transient tests of ``single_exposure_events`` do not catch it: it is not
SATURATED, and it is in more than one exposure.

This module holds a per-detector list of such pixels, built once from a set of
exposures, and the switch that sets them DO_NOT_USE in the per-frame DQ before
the mosaics are resampled (the route of the other masks of
``crowdsource_catalogs_long.single_exposure_event_masks``: the data mosaic and the
per-frame residuals).

The rule (``count_hot_pixels`` / ``build_lists``), for one detector and the N
exposures of one filter:

* an exposure counts a pixel when its DQ has JUMP_DET (bit value 4) and its SCI
  stands at least ``min_excess`` (100 MJy/sr) above the 5x5 median of SCI (NaN
  read as 0 for the median);
* the pixel is listed when at least ``ceil(min_fraction * N)`` exposures count
  it (``min_fraction`` 0.8: 24 of 30).

The lists are ECSV files under ``jwst_gc_pipeline/data/static_hot_pixels/<version>/
<detector>.ecsv`` (lower-case detector name), one row per pixel with zero-based
``x`` (column) and ``y`` (row) of the crf SCI array, the counts and the mean
excess.  The table meta records the rule, its parameters, the filters, programs,
observation dates and exposures it was built from.  A list applies to the frames
of its detector, of a filter it was built from, with the full-frame pixel grid it
was built on; another filter, a subarray or a ``--cutout-region`` crop is left
alone.  ``python -m jwst_gc_pipeline.photometry.static_hot_pixels --version vN
--out DIR CRF [CRF ...]`` rebuilds the lists from other exposures.

The switch is ``STATIC_HOT_PIXEL_MASK``: unset, blank or ``0/false/no/off`` is
off; ``1/true/yes/on`` uses ``DEFAULT_VERSION``; a version label (``v1``) uses
that version.  Any other value raises ``ValueError`` naming the variable.
"""
import argparse
import datetime
import functools
import math
import os
import re
import sys

import numpy as np
from astropy.io import fits
from astropy.table import Table
from scipy import ndimage

from jwst_gc_pipeline.mast_names import filtername_from_header

#: environment switch; off unless set
ENV_STATIC = 'STATIC_HOT_PIXEL_MASK'

#: directory of the versioned lists in the package
DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        'data', 'static_hot_pixels')

#: the version that ``1/true/yes/on`` selects
DEFAULT_VERSION = 'v1'

#: the JUMP_DET bit of a JWST pixel DQ array
JUMP_DET = 4

DEFAULT_MIN_EXCESS = 100.0
DEFAULT_MIN_FRACTION = 0.8
DEFAULT_BOX = 5

_SWITCH_ON = ('1', 'true', 'yes', 'on')
_SWITCH_OFF = ('0', 'false', 'no', 'off')
_VERSION_RE = re.compile(r'^v[0-9]+$')


def available_versions():
    """The version labels that have a directory under ``DATA_DIR``."""
    if not os.path.isdir(DATA_DIR):
        return []
    return sorted(d for d in os.listdir(DATA_DIR)
                  if _VERSION_RE.match(d) and os.path.isdir(os.path.join(DATA_DIR, d)))


def static_hot_pixel_version():
    """The list version ``STATIC_HOT_PIXEL_MASK`` selects, ``None`` when off.

    Unset, blank and ``0/false/no/off`` (any case) are off; ``1/true/yes/on`` give
    ``DEFAULT_VERSION``; a label such as ``v1`` gives itself.  A value that is
    neither, or a version with no directory under ``DATA_DIR``, raises
    ``ValueError`` naming the variable, so a typo is not read as off.
    """
    raw = os.environ.get(ENV_STATIC, '')
    value = raw.strip().lower()
    if not value or value in _SWITCH_OFF:
        return None
    version = DEFAULT_VERSION if value in _SWITCH_ON else value
    if version not in available_versions():
        raise ValueError(
            f"{ENV_STATIC}={raw!r}: expected one of {'/'.join(_SWITCH_ON)} (the "
            f"default list {DEFAULT_VERSION}), {'/'.join(_SWITCH_OFF)}, or a list "
            f"version under {DATA_DIR} ({', '.join(available_versions()) or 'none'})")
    return version


def list_path(detector, version):
    """Path of the list of ``detector`` (any case) in ``version``."""
    return os.path.join(DATA_DIR, version, f'{str(detector).strip().lower()}.ecsv')


@functools.lru_cache(maxsize=None)
def load_list(detector, version):
    """The list of ``detector`` in ``version`` (an astropy ``Table``), ``None``
    when the version has no list for that detector."""
    path = list_path(detector, version)
    if not os.path.exists(path):
        return None
    return Table.read(path, format='ascii.ecsv')


def frame_mask(header, shape, version):
    """``(mask, reason)`` of one frame.

    ``header`` is the primary header of the frame (``DETECTOR``, ``FILTER`` and
    ``PUPIL``) and ``shape`` the shape of its SCI array.  ``mask`` is a boolean
    array of ``shape`` with the listed pixels True, or ``None`` when the list does
    not apply; ``reason`` is then ``'detector'`` (no list for the detector),
    ``'filter'`` (the list was built from other filters) or ``'shape'`` (another
    pixel grid: a subarray or a cutout crop), and ``''`` when it applies.
    """
    detector = str(header.get('DETECTOR', '')).strip()
    tbl = load_list(detector, version) if detector else None
    if tbl is None:
        return None, 'detector'
    band = filtername_from_header(header).strip().upper()
    if band not in [str(f).upper() for f in tbl.meta['filters']]:
        return None, 'filter'
    if tuple(shape) != tuple(int(n) for n in tbl.meta['shape']):
        return None, 'shape'
    mask = np.zeros(shape, dtype=bool)
    mask[np.asarray(tbl['y'], dtype=int), np.asarray(tbl['x'], dtype=int)] = True
    return mask, ''


def count_hot_pixels(files, min_excess=DEFAULT_MIN_EXCESS, box=DEFAULT_BOX):
    """Per-pixel counts of the rule over ``files`` (crf-like: SCI and DQ).

    Returns ``(n_counted, n_jump, sum_excess)``: the number of files in which a
    pixel has JUMP_DET and stands at least ``min_excess`` above the ``box`` x
    ``box`` median of SCI (NaN read as 0 for the median), the number in which it
    has JUMP_DET, and the sum of the excess over the counted files.  The files
    must share one SCI shape.
    """
    n_counted = n_jump = sum_excess = None
    for path in files:
        with fits.open(path, memmap=False) as hdul:
            sci = np.asarray(hdul['SCI'].data, dtype=np.float32)
            dq = np.asarray(hdul['DQ'].data).astype(np.int64)
        if n_counted is not None and sci.shape != n_counted.shape:
            raise ValueError(f'{path}: SCI {sci.shape}, but the other files are '
                             f'{n_counted.shape}')
        jump = (dq & JUMP_DET) > 0
        excess = sci - ndimage.median_filter(np.nan_to_num(sci), size=box)
        with np.errstate(invalid='ignore'):
            hot = jump & (excess >= min_excess)
        if n_counted is None:
            n_counted = np.zeros(sci.shape, dtype=np.int32)
            n_jump = np.zeros(sci.shape, dtype=np.int32)
            sum_excess = np.zeros(sci.shape, dtype=np.float64)
        n_counted += hot
        n_jump += jump
        sum_excess += np.where(hot, excess, 0.0)
    return n_counted, n_jump, sum_excess


def build_lists(files, version, min_excess=DEFAULT_MIN_EXCESS,
                min_fraction=DEFAULT_MIN_FRACTION, box=DEFAULT_BOX):
    """``{detector: Table}`` of the pixels the rule lists, one table per
    ``DETECTOR`` among ``files``.

    Each detector's files are counted together (``count_hot_pixels``) and a pixel
    is listed when ``n_counted >= ceil(min_fraction * N)`` of its N files.  The
    columns are ``x``, ``y`` (zero-based column and row), ``n_counted``,
    ``n_jump`` and ``mean_excess`` (over the counted files, in the SCI unit).
    The meta holds the rule and the inputs.
    """
    if not 0.0 < min_fraction <= 1.0:
        raise ValueError(f'min_fraction={min_fraction}: expected 0 < value <= 1')
    by_det = {}
    info = {}
    for path in sorted(files):
        hdr = fits.getheader(path, 0)
        det = str(hdr['DETECTOR']).strip().upper()
        by_det.setdefault(det, []).append(path)
        info[path] = (filtername_from_header(hdr).strip().upper(),
                      str(hdr.get('PROGRAM', '')).strip(),
                      str(hdr.get('DATE-OBS', '')).strip(),
                      str(fits.getheader(path, 'SCI').get('BUNIT', '')).strip())
    out = {}
    for det, paths in sorted(by_det.items()):
        n_counted, n_jump, sum_excess = count_hot_pixels(paths, min_excess, box)
        n = len(paths)
        min_count = int(math.ceil(min_fraction * n - 1e-9))
        yy, xx = np.nonzero(n_counted >= min_count)
        tbl = Table({'x': xx.astype(np.int32), 'y': yy.astype(np.int32),
                     'n_counted': n_counted[yy, xx], 'n_jump': n_jump[yy, xx],
                     'mean_excess': (sum_excess[yy, xx] / n_counted[yy, xx]
                                     ).astype(np.float32)})
        tbl['mean_excess'].unit = info[paths[0]][3] or None
        dates = sorted(info[p][2] for p in paths if info[p][2])
        tbl.meta.update({
            'version': version,
            'detector': det,
            'filters': sorted({info[p][0] for p in paths}),
            'programs': sorted({info[p][1] for p in paths if info[p][1]}),
            'date_obs_first': dates[0] if dates else '',
            'date_obs_last': dates[-1] if dates else '',
            'n_exposures': n,
            'min_count': min_count,
            'min_fraction': float(min_fraction),
            'min_excess': float(min_excess),
            'box': int(box),
            'jump_bit': JUMP_DET,
            'shape': [int(s) for s in n_counted.shape],
            'rule': (f'listed when at least min_count of the n_exposures have DQ & '
                     f'{JUMP_DET} (JUMP_DET) and SCI - median_filter(nan_to_num(SCI), '
                     f'{box}x{box}) >= {min_excess:g}; x, y are zero-based column '
                     f'and row of the SCI array'),
            'built_by': 'python -m jwst_gc_pipeline.photometry.static_hot_pixels',
            'built_on': datetime.date.today().isoformat(),
            'exposures': [os.path.basename(p) for p in paths],
        })
        out[det] = tbl
    return out


def main(argv=None):
    """Command line: build the lists of ``CRF`` files into ``--out``."""
    parser = argparse.ArgumentParser(
        description='Build the static hot-pixel lists (one ECSV per detector).')
    parser.add_argument('--version', required=True,
                        help='list version label, v<N> (written into the meta)')
    parser.add_argument('--out', required=True,
                        help='output directory, e.g. jwst_gc_pipeline/data/'
                             'static_hot_pixels/<version>')
    parser.add_argument('--min-excess', type=float, default=DEFAULT_MIN_EXCESS)
    parser.add_argument('--min-fraction', type=float, default=DEFAULT_MIN_FRACTION)
    parser.add_argument('--box', type=int, default=DEFAULT_BOX)
    parser.add_argument('files', nargs='+', help='crf files (SCI, DQ, primary '
                        'DETECTOR/FILTER/PUPIL), all of one filter per detector')
    args = parser.parse_args(argv)
    if not _VERSION_RE.match(args.version):
        parser.error(f'--version {args.version!r}: expected v<N>')
    os.makedirs(args.out, exist_ok=True)
    for det, tbl in build_lists(args.files, args.version, args.min_excess,
                                args.min_fraction, args.box).items():
        path = os.path.join(args.out, f'{det.lower()}.ecsv')
        tbl.write(path, format='ascii.ecsv', overwrite=True)
        print(f'{det}: {len(tbl)} px listed (>= {tbl.meta["min_count"]} of '
              f'{tbl.meta["n_exposures"]} exposures) -> {path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
