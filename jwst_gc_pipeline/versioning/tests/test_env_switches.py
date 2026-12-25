"""Environment switches reach the catalog provenance sidecar."""
import ast
import pathlib
import re

import numpy as np
from astropy.table import Table

from jwst_gc_pipeline.versioning import env_switches, prov_sidecar, stamping

PACKAGE = pathlib.Path(env_switches.__file__).resolve().parents[1]

#: Variables the package reads that do not change a product: scheduler and
#: install locations, monitoring output and its thread pool, download retry
#: policy, credentials.
NOT_RECORDED = {
    'CONDA_PREFIX', 'CRDS_CONFIG_URI', 'CRDS_FETCH_DELAY_SECONDS',
    'CRDS_FETCH_RETRIES', 'CRDS_PATH', 'CRDS_SERVER_URL', 'GAIA_BACKENDS',
    'GAIA_TAP_BUDGET_S', 'GAIA_TAP_TIMEOUT_S', 'MAST_API_TOKEN',
    'MONITOR_STAT_THREADS', 'PCAT_JWST_LIBDIR', 'PIPE_ROOT',
    'SLURM_ARRAY_JOB_ID', 'SLURM_ARRAY_TASK_ID', 'SLURM_JOB_ID',
    'SLURM_TMPDIR',
}

_ENV_NAME = re.compile(r'[A-Z][A-Z0-9]*(_[A-Z0-9]+)+')


def _string(node, constants):
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.Name):
        return constants.get(node.id)
    return None


def _env_names_read(source):
    """Environment variable names that ``source`` reads."""
    tree = ast.parse(source)
    constants = {}
    for node in ast.walk(tree):
        if (isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant)
                and isinstance(node.value.value, str)):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    constants[target.id] = node.value.value
    found = set()
    for node in ast.walk(tree):
        candidate = None
        if isinstance(node, ast.Call) and node.args:
            called = ast.unparse(node.func).lower()
            if 'env' in called:
                candidate = _string(node.args[0], constants)
        elif isinstance(node, ast.Subscript):
            if ast.unparse(node.value).endswith('environ'):
                candidate = _string(node.slice, constants)
        elif isinstance(node, ast.Compare) and len(node.comparators) == 1:
            if ast.unparse(node.comparators[0]).endswith('environ'):
                candidate = _string(node.left, constants)
        if candidate and _ENV_NAME.fullmatch(candidate):
            found.add(candidate)
    return found


def test_scanner_sees_every_access_form():
    source = (
        "import os\n"
        "NAME_ENV = 'SATSTAR_C'\n"
        "a = os.environ.get('SATSTAR_A')\n"
        "b = os.environ['DAOPHOT_B']\n"
        "c = os.getenv(NAME_ENV)\n"
        "d = 'MERGE_D' in os.environ\n"
        "e = _env_float('MERGEDCAT_E', 1.0)\n"
    )
    assert _env_names_read(source) == {
        'SATSTAR_A', 'DAOPHOT_B', 'SATSTAR_C', 'MERGE_D', 'MERGEDCAT_E'}


def test_every_variable_the_package_reads_is_classified():
    unclassified = {}
    for path in sorted(PACKAGE.rglob('*.py')):
        if 'tests' in path.parts:
            continue
        for name in _env_names_read(path.read_text()):
            if not env_switches.is_switch(name) and name not in NOT_RECORDED:
                unclassified.setdefault(name, []).append(path.name)
    assert not unclassified, (
        "Add each name to a family in versioning/env_switches.py if it can "
        f"change a product, otherwise to NOT_RECORDED here: {unclassified}")


def test_collect_keeps_switches_and_drops_the_rest():
    environ = {
        'MERGEDCAT_FOOTPRINT_MASK_KFAC': 'F212N=4,F480M=3',
        'DAOPHOT_HANDOFF_PEAK_MIN_AREA': '50',
        'CRDS_CONTEXT': 'jwst_1628.pmap',
        'MAST_API_TOKEN': 'abc',
        'GC_MY_SECRET': 'abc',
        'HOME': '/home/someone',
        'SLURM_JOB_ID': '1',
    }
    assert env_switches.collect_env_switches(environ) == {
        'CRDS_CONTEXT': 'jwst_1628.pmap',
        'DAOPHOT_HANDOFF_PEAK_MIN_AREA': '50',
        'MERGEDCAT_FOOTPRINT_MASK_KFAC': 'F212N=4,F480M=3',
    }


def test_catalog_sidecar_holds_switches_and_argv(tmp_path):
    path = str(tmp_path / 'catalog.fits')
    Table({'flux': np.arange(3.0)}).write(path)
    switches = {'SATSTAR_QFIT_LOCAL_GATE': '1'}
    stamping.stamp_catalog(path, 'm7', env={'switches': switches},
                           extra={'argv': ['--each-exposure']})
    record = prov_sidecar.read_sidecar(path)
    assert record['inputs']['env'] == {'switches': switches}
    assert record['extra'] == {'argv': ['--each-exposure']}


def test_astrometry_restamp_keeps_the_recorded_switches(tmp_path):
    from jwst_gc_pipeline.photometry.bulk_astrometry_update import (
        _restamp_provenance)
    path = str(tmp_path / 'catalog.fits')
    Table({'flux': np.arange(3.0)}).write(path)
    env = {'switches': {'SATSTAR_QFIT_LOCAL_GATE': '1'}}
    stamping.stamp_catalog(path, 'm7', env=env,
                           extra={'argv': ['--each-exposure']})
    _restamp_provenance(path)
    record = prov_sidecar.read_sidecar(path)
    assert record['inputs']['env'] == env
    assert record['extra'] == {'argv': ['--each-exposure']}


def test_cataloging_stamp_records_this_process(tmp_path, monkeypatch):
    from jwst_gc_pipeline.photometry.cataloging import _stamp_catalog_provenance
    path = str(tmp_path / 'catalog.fits')
    Table({'flux': np.arange(3.0)}).write(path)
    monkeypatch.setenv('MERGEDCAT_FOOTPRINT_MASK_KFAC', 'F212N=4,F480M=3')
    monkeypatch.setattr('sys.argv', ['cataloging', '--each-exposure'])
    _stamp_catalog_provenance(path, 'm7', None)
    record = prov_sidecar.read_sidecar(path)
    switches = record['inputs']['env']['switches']
    assert switches['MERGEDCAT_FOOTPRINT_MASK_KFAC'] == 'F212N=4,F480M=3'
    assert record['extra'] == {'argv': ['--each-exposure']}
