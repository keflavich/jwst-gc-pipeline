"""Opt-in flux scale C0 for the saturated-star fluxes the merge writes.

``replace_saturated`` puts satstar fluxes (the saturated-star fit) into the
per-band and cross-band catalogs beside daophot fluxes of unsaturated stars.
The two fits use different PSF models and fit geometry, so they need not
share a flux scale.  The pooled wing calibration C(r) corrects the fit for
how much of a star's core it masked and is anchored at C(0) = 1: it does not
touch the scale of an unmasked satstar fit.  On 10678 o063 the unmasked
satstar rows (``wingcal_rmask`` about 0.56 px, nothing masked) read about
0.05 mag bright of daophot in F480M and 0.02-0.035 mag in F212N, flat with
magnitude (benchmark satstar track, 12-23); masked rows carry the same term
under their C(r).

With :data:`C0_ENV` set for a band, the merge measures that term from its own
pairs and multiplies every satstar flux of the band by

    C0 = 10 ** (0.4 * median(m_satstar - m_daophot))

before any row is matched, overwritten or appended, so the satstar rows land
on the daophot scale.  The pairs are the merge's one-to-one matches within the
tight per-band radius (the mutual-nearest second pass is left out) whose
satstar fit masked at most :data:`RMASK_MAX_ENV` px (equivalent radius,
``wingcal_rmask``), whose catalog row is not already ``replaced_saturated`` (in
the cross-band call those rows hold satstar fluxes, not daophot ones), with
both fluxes finite and positive and ``|m_satstar - m_daophot|`` within
:data:`DM_WINDOW` mag (a mismatched pair, not a scale term).

The measured value is used only when it has at least :data:`MIN_PAIRS_ENV`
pairs and a standard error of the median of at most :data:`MAX_SE_ENV` mag.
Otherwise the band falls back to the constant given in :data:`C0_ENV`
(``F480M:0.955``, a value pooled offline over many tiles) or, with none, to
C0 = 1.  A tile with few pairs therefore never gets a noisy per-tile value.
Setting ``REPLACE_SATURATED_C0_MIN_PAIRS`` above any pair count makes every
merge use the constant.

The cross-band merge calls ``replace_saturated`` a second time on the
per-band tables.  Those tables carry the per-band call's C0 in their meta
(:data:`META_KEYS`), and the second call reuses it, so a row that the first
call scaled is rewritten with the same flux.

The switch acts at the merge only (per-band and cross-band; the m7 finalize
for the treasury).  It changes no satstar fit input, so its names do not
contain ``SATSTAR``: ``satstar_cache.keyed_env`` keys every ``*SATSTAR*``
variable into the cross-phase fit cache, and a merge-only switch must not
invalidate fits.

Default OFF: with :data:`C0_ENV` unset or empty no band is scaled and no meta
is written, so the output is identical to a merge without this module.
"""
import os

import numpy as np
from astropy import units as u

#: Env: bands to scale, as a comma list of ``FILTER`` or ``FILTER:FALLBACK``
#: (``'F480M:0.955,F212N'``).  Case-insensitive.  Unset or empty: off.
C0_ENV = 'REPLACE_SATURATED_C0'
#: Env: fewest pairs for a measured C0 (default :data:`MIN_PAIRS_DEFAULT`).
MIN_PAIRS_ENV = 'REPLACE_SATURATED_C0_MIN_PAIRS'
#: Env: largest standard error [mag] of the median for a measured C0.
MAX_SE_ENV = 'REPLACE_SATURATED_C0_MAX_SE'
#: Env: largest satstar ``wingcal_rmask`` [px] of a pair.
RMASK_MAX_ENV = 'REPLACE_SATURATED_C0_RMASK_MAX'

MIN_PAIRS_DEFAULT = 50
MAX_SE_DEFAULT = 0.01
#: ``wingcal_rmask`` is sqrt(max(n_masked, 1) / pi): 0.564 px when the fit
#: masked nothing or one pixel; 1.0 px allows up to 3 masked pixels.
RMASK_MAX_DEFAULT = 1.0
#: Pairs further apart than this in magnitude are left out [mag].
DM_WINDOW = 0.5

#: Meta keys written on the catalog when a band is scaled.  The cross-band
#: merge copies each per-band key as ``<band><key[:4]>``, so the first four
#: characters are distinct.
META_FILTER = 'C0FILT'    # band the value belongs to
META_FACTOR = 'C0FAC'     # factor applied to the satstar fluxes
META_MEASURED = 'C0MEAS'  # measured factor (NOT_MEASURED with no pairs)
META_NPAIRS = 'C0NPAIR'   # pairs it was measured from
META_SE = 'C0SE'          # standard error of the median [mag] (or NOT_MEASURED)
META_SOURCE = 'C0SRC'     # measured / fallback / none / reused
META_KEYS = (META_FILTER, META_FACTOR, META_MEASURED, META_NPAIRS, META_SE,
             META_SOURCE)


def _band(name):
    return str(name).strip().upper()


def c0_spec(filtername, environ=None):
    """The band's entry in :data:`C0_ENV`: None when the band is not listed
    (or the variable is unset or empty), else ``{'fallback': float or None}``.

    Raises ValueError for an entry that is not ``FILTER`` or
    ``FILTER:FALLBACK`` with a positive finite fallback, so a typo fails the
    merge instead of silently leaving the band unscaled.
    """
    env = os.environ if environ is None else environ
    raw = str(env.get(C0_ENV, '') or '').strip()
    if not raw:
        return None
    want = _band(filtername)
    found = None
    for entry in raw.split(','):
        entry = entry.strip()
        if not entry:
            continue
        parts = entry.split(':')
        if len(parts) > 2 or not parts[0].strip():
            raise ValueError(f"{C0_ENV}: bad entry {entry!r}; expected "
                             f"FILTER or FILTER:FALLBACK")
        fallback = None
        if len(parts) == 2:
            try:
                fallback = float(parts[1])
            except ValueError:
                raise ValueError(f"{C0_ENV}: fallback of {entry!r} is not a "
                                 f"number") from None
            if not (np.isfinite(fallback) and fallback > 0):
                raise ValueError(f"{C0_ENV}: fallback of {entry!r} must be "
                                 f"positive and finite")
        if _band(parts[0]) == want:
            found = {'fallback': fallback}
    return found


def _env_number(environ, name, default, cast):
    env = os.environ if environ is None else environ
    raw = str(env.get(name, '') or '').strip()
    if not raw:
        return default
    try:
        return cast(raw)
    except ValueError:
        raise ValueError(f"{name}={raw!r} is not a number") from None


def c0_gates(environ=None):
    """``(min_pairs, max_se_mag, rmask_max_px)`` from the environment."""
    return (_env_number(environ, MIN_PAIRS_ENV, MIN_PAIRS_DEFAULT, int),
            _env_number(environ, MAX_SE_ENV, MAX_SE_DEFAULT, float),
            _env_number(environ, RMASK_MAX_ENV, RMASK_MAX_DEFAULT, float))


def c0_pair_mask(cat_flux, sat_flux, sat_rmask, sep_arcsec, radius_arcsec,
                 already_replaced=None, rmask_max=RMASK_MAX_DEFAULT):
    """Which matched pairs measure C0 (see the module docstring)."""
    cat_flux = np.asarray(cat_flux, float)
    sat_flux = np.asarray(sat_flux, float)
    sat_rmask = np.asarray(sat_rmask, float)
    sep_arcsec = np.asarray(sep_arcsec, float)
    ok = (np.isfinite(cat_flux) & (cat_flux > 0)
          & np.isfinite(sat_flux) & (sat_flux > 0)
          & np.isfinite(sat_rmask) & (sat_rmask <= rmask_max)
          & np.isfinite(sep_arcsec) & (sep_arcsec <= radius_arcsec))
    if already_replaced is not None:
        ok &= ~np.asarray(already_replaced, bool)
    with np.errstate(divide='ignore', invalid='ignore'):
        dm = -2.5 * np.log10(sat_flux / cat_flux)
    ok &= np.isfinite(dm) & (np.abs(dm) <= DM_WINDOW)
    return ok, dm


def measure_c0(dm):
    """``(factor, median_dm, n, se_mag)`` from ``m_satstar - m_daophot`` of
    the selected pairs.  ``se_mag`` is the standard error of the median
    (1.2533 x the MAD-based sigma / sqrt(n)); NaN for fewer than 2 pairs."""
    dm = np.asarray(dm, float)
    n = int(dm.size)
    if n == 0:
        return np.nan, np.nan, 0, np.nan
    med = float(np.median(dm))
    if n < 2:
        se = np.nan
    else:
        sigma = 1.4826 * float(np.median(np.abs(dm - med)))
        se = 1.2533 * sigma / np.sqrt(n)
    return float(10 ** (0.4 * med)), med, n, se


def resolve_c0(measured, n, se, fallback, min_pairs, max_se):
    """``(factor, source)``: the measured factor when it passes the gates,
    else the fallback constant, else 1 (``'none'``)."""
    if (n >= min_pairs and np.isfinite(measured) and measured > 0
            and np.isfinite(se) and se <= max_se):
        return float(measured), 'measured'
    if fallback is not None:
        return float(fallback), 'fallback'
    return 1.0, 'none'


def reused_c0(meta, filtername):
    """The factor an earlier call recorded for this band in ``meta``, or
    None.  Only a record of the same band is reused."""
    if META_FACTOR not in meta or META_FILTER not in meta:
        return None
    if _band(meta[META_FILTER]) != _band(filtername):
        return None
    value = float(meta[META_FACTOR])
    if not (np.isfinite(value) and value > 0):
        return None
    return value


def scale_satstar_fluxes(satstar_cat, factor, flux_err_colname):
    """Multiply the satstar fluxes, and the photometry derived from them, by
    ``factor`` in place (units and dtypes kept).  Magnitude errors are
    relative and stay."""
    if factor == 1.0:
        return
    for col in ('flux_fit', flux_err_colname, 'flux_jy', 'eflux_jy'):
        if col in satstar_cat.colnames:
            c = satstar_cat[col]
            c[...] = c * factor
    dmag = 2.5 * np.log10(factor)
    for col in ('mag_ab', 'mag_vega'):
        if col in satstar_cat.colnames:
            c = satstar_cat[col]
            c[...] = c - (dmag * c.unit if isinstance(c, u.Quantity) else dmag)


#: What :func:`record_c0` writes for a measured value or standard error that
#: does not exist (no pairs; one pair): FITS headers hold no NaN.
NOT_MEASURED = -1.0


def record_c0(meta, filtername, factor, measured, n, se, source):
    """Write the band's C0 record (:data:`META_KEYS`) into ``meta``."""
    meta[META_FILTER] = _band(filtername)
    meta[META_FACTOR] = float(factor)
    meta[META_MEASURED] = (float(measured) if np.isfinite(measured)
                           else NOT_MEASURED)
    meta[META_NPAIRS] = int(n)
    meta[META_SE] = float(se) if np.isfinite(se) else NOT_MEASURED
    meta[META_SOURCE] = str(source)
