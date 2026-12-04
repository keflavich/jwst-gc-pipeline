"""run_field_retie_loop.sh picks the watched offsets table per band (#1416).

2221 o002 is both the cloudc NIRCam prime (module-locked
``Offsets_JWST_Brick2221_VIRAC2locked.csv``) and the brick MIRI F2550W parallel,
whose own entry has m2 write ``Offsets_JWST_Brick2221_consensus.csv``.  Without
``INSTRUMENT`` / ``OFFSETS_TBL`` the loop asks each band in ``FILTERS`` as its
own instrument, and refuses when the bands name different tables: it watches
one, and would miss every correction written to the other.

The loop is run for real, up to its ``RETIE_PROVENANCE_ONLY=1`` exit (which
submits nothing), from this checkout -- ``python -c`` puts the working
directory ahead of ``PYTHONPATH``, so ``cwd`` must be the checkout under test.
"""
import os
import pathlib
import subprocess
import sys

_ROOT = pathlib.Path(__file__).parents[3]
_LOOP = _ROOT / 'scripts' / 'reduction' / 'run_field_retie_loop.sh'


def _run(tmp_path, filters, **env_extra):
    env = {
        'PATH': os.path.dirname(sys.executable) + ':/usr/bin:/bin',
        'HOME': os.environ.get('HOME', '/tmp'),
        'PROPOSAL': '2221', 'TARGET': 'brick', 'FIELD': '002',
        'FILTERS': filters,
        'BASE': str(tmp_path),
        'PIPE_ROOT': str(_ROOT),
        'PYTHONPATH': str(_ROOT),
        'RETIE_PROVENANCE_ONLY': '1',
        'MAXITER': '3',
    }
    env.update(env_extra)
    proc = subprocess.run(['bash', str(_LOOP)], capture_output=True, text=True,
                          env=env, cwd=str(_ROOT), timeout=600)
    return proc.returncode, proc.stdout + proc.stderr


def _watched(out):
    lines = [ln for ln in out.splitlines()
             if ln.startswith('offsets table watched for changes:')]
    assert len(lines) == 1, out
    return os.path.basename(lines[0].split(':', 1)[1].strip())


def test_a_miri_band_watches_the_miri_entrys_table(tmp_path):
    rc, out = _run(tmp_path, 'F2550W')
    assert rc == 0, out
    assert _watched(out) == 'Offsets_JWST_Brick2221_consensus.csv'


def test_a_nircam_band_keeps_the_unscoped_table(tmp_path):
    rc, out = _run(tmp_path, 'F212N F480M')
    assert rc == 0, out
    assert _watched(out) == 'Offsets_JWST_Brick2221_VIRAC2locked.csv'


def test_bands_naming_two_tables_are_refused(tmp_path):
    rc, out = _run(tmp_path, 'F2550W F212N')
    assert rc == 1, out
    assert 'REFUSING' in out and 'different offsets tables' in out
    assert 'Offsets_JWST_Brick2221_consensus.csv' in out
    assert 'Offsets_JWST_Brick2221_VIRAC2locked.csv' in out
    assert 'offsets table watched for changes' not in out


def test_an_explicit_instrument_overrides_the_filters(tmp_path):
    rc, out = _run(tmp_path, 'F2550W F212N', INSTRUMENT='miri')
    assert rc == 0, out
    assert _watched(out) == 'Offsets_JWST_Brick2221_consensus.csv'
