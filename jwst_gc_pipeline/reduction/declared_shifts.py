"""Reviewed per-exposure shifts larger than the per-exposure correction ceiling.

A per-exposure row of an offsets table is mas-scale jitter, so
``photometry.astrometry_checkpoint`` refuses one past
``MAX_CORRECTION_ARCSEC``.  A visit that re-acquired its guide star part-way
through has exposures that really are arcseconds apart (gc-treasury o113 F770W
exposures 4-6).  Such a shift is declared in
``declared_exposure_shifts.csv`` next to this module, where it is reviewed like
code.  A consensus-table write then accepts a value for that exact exposure when
it is within the ceiling of the declared shift.  A doubled, sign-flipped or
undeclared shift is still refused.

Columns: ``Visit`` (``jw<program><obs><visit>``), ``Filter``, ``Exposure``,
``Module``, ``Vgroup``, ``dra_onsky_arcsec``, ``ddec_onsky_arcsec``,
``dec_deg``, ``reason``.  Every identity column must match; there are no
wildcards.
"""
import csv
import math
import os
from typing import NamedTuple

TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     'declared_exposure_shifts.csv')

__all__ = ['TABLE', 'DeclaredShift', 'DeclaredShiftError',
           'load_declared_shifts', 'within_declared_shift']


class DeclaredShiftError(ValueError):
    """The declared-shift table cannot be read unambiguously."""


class DeclaredShift(NamedTuple):
    visit: str
    filtername: str
    exposure: int
    module: str
    vgroup: str
    dra_onsky_arcsec: float
    ddec_onsky_arcsec: float
    dec_deg: float
    reason: str

    @property
    def identity(self):
        return _identity(self.visit, self.filtername, self.exposure,
                         self.module, self.vgroup)


def _identity(visit, filtername, exposure, module, vgroup):
    # a CSV round trip turns the vgroup '02201' into 2201
    from jwst_gc_pipeline.photometry.astrometry_checkpoint import vgroup_key
    return (str(visit), str(filtername).upper(), int(exposure), str(module),
            vgroup_key(vgroup))


def load_declared_shifts(path=None):
    """``{identity: DeclaredShift}`` from ``path`` (default :data:`TABLE`)."""
    path = TABLE if path is None else path
    out = {}
    with open(path, newline='') as fh:
        for number, row in enumerate(csv.DictReader(fh), start=2):
            try:
                shift = DeclaredShift(
                    visit=row['Visit'].strip(),
                    filtername=row['Filter'].strip(),
                    exposure=int(row['Exposure']),
                    module=row['Module'].strip(),
                    vgroup=row['Vgroup'].strip(),
                    dra_onsky_arcsec=float(row['dra_onsky_arcsec']),
                    ddec_onsky_arcsec=float(row['ddec_onsky_arcsec']),
                    dec_deg=float(row['dec_deg']),
                    reason=row['reason'].strip())
            except (KeyError, AttributeError, TypeError, ValueError) as ex:
                raise DeclaredShiftError(
                    f"{path} line {number} is unreadable ({ex!r})") from ex
            if not all(math.isfinite(value) for value in
                       (shift.dra_onsky_arcsec, shift.ddec_onsky_arcsec,
                        shift.dec_deg)):
                raise DeclaredShiftError(
                    f"{path} line {number} has a non-finite number")
            if not (shift.visit and shift.filtername and shift.module
                    and shift.reason):
                raise DeclaredShiftError(
                    f"{path} line {number} needs Visit, Filter, Module and a "
                    f"reason")
            if shift.identity in out:
                raise DeclaredShiftError(
                    f"{path} line {number} declares {shift.identity} twice")
            out[shift.identity] = shift
    return out


def within_declared_shift(visit, filtername, exposure, module, vgroup,
                          dra_onsky_arcsec, ddec_onsky_arcsec,
                          tolerance_arcsec, path=None):
    """The :class:`DeclaredShift` this value agrees with, or ``None``.

    Agreement means each axis is within ``tolerance_arcsec`` of the declared
    shift for exactly this exposure.
    """
    shift = load_declared_shifts(path).get(
        _identity(visit, filtername, exposure, module, vgroup))
    if shift is None:
        return None
    if (abs(dra_onsky_arcsec - shift.dra_onsky_arcsec) <= tolerance_arcsec
            and abs(ddec_onsky_arcsec - shift.ddec_onsky_arcsec)
            <= tolerance_arcsec):
        return shift
    return None
