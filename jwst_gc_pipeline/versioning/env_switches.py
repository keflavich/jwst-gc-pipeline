"""Record the environment switches a cataloging run was started with.

``GCTAG`` says which code ran and ``params_hash`` is a hash of the CLI options.
Behaviour selected through environment variables appears in neither, so two
catalogs built by the same release with different switches could not be told
apart.  The catalog provenance sidecar therefore records the switches under
``inputs.env.switches`` and the command line under ``extra.argv``, and
cataloging prints the switches once at start-up so that per-frame fan-out logs
carry them too.

Selection is by name: a variable is recorded when it belongs to one of the
families below.  ``test_env_switches.py`` scans the package for environment
variable names and fails on one that is neither recorded nor listed there as
irrelevant to the products.
"""
import os

#: Families of product-affecting variables, matched as name prefixes.
SWITCH_PREFIXES = (
    'ALLOW_', 'APPLY_', 'ASTROM_', 'BULK_VERIFY_', 'CROSSBAND_', 'CROSSFILTER_',
    'DAOPHOT_', 'DENSE_NN_', 'DISTORTION_', 'EACH_SUFFIX', 'FILTER_FRAME_',
    'FITS_GWCS_', 'FORCE_REALIGN_', 'FRAME_WCS_', 'G1ONLY_', 'GC_', 'GENLOCK_',
    'M8_', 'MERGE_', 'MERGEDCAT_', 'MIRI_', 'NAN_FILL_', 'NEARSAT_',
    'NEGATIVE_PIXEL_', 'NIRCAM_', 'OFFSETS_TABLE_', 'POSITIVE_SPIKE_', 'PSF_',
    'RAOFFSET_', 'REALIGN_', 'REF_SIGMA_', 'REGISTRATION_', 'ROLL_',
    'RUN_REGISTRATION_', 'SATPROX_', 'SATSTAR_', 'SINGLE_EXPOSURE_', 'SIP_',
    'STAGE12_', 'STATIC_', 'VET_',
)

#: Product-affecting variables recorded by exact name.
SWITCH_NAMES = (
    'CRDS_CONTEXT', 'JWST_GC_SVO_OFFLINE', 'JWST_GDC_ROOT', 'STPSF_PATH',
    'WEBBPSF_PATH',
)

# A name holding one of these is never recorded, whatever family it matches.
_SECRET_MARKERS = ('TOKEN', 'SECRET', 'PASSWORD', 'API_KEY', 'APIKEY')


def is_switch(name):
    """True when ``name`` is an environment variable that gets recorded."""
    if any(marker in name for marker in _SECRET_MARKERS):
        return False
    return name in SWITCH_NAMES or name.startswith(SWITCH_PREFIXES)


def collect_env_switches(environ=None):
    """Return ``{name: value}`` for the recorded switches set in ``environ``.

    ``environ`` defaults to ``os.environ``.  A variable that is unset is absent
    from the result, so a default run records only what its shell exported.
    """
    if environ is None:
        environ = os.environ
    return {name: environ[name] for name in sorted(environ) if is_switch(name)}
