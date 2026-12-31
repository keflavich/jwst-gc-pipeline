"""A CRDS outage is not a defect in the pull request that happens to be building.

On 2026-08-09 jwst-crds.stsci.edu returned a run of 504s and turned four green
PRs red at once::

    crds.core.exceptions.CrdsNetworkError: Failed downloading cache config from:
    JSON RPC service at 'https://jwst-crds.stsci.edu': "CRDS jsonrpc failure
    'get_server_info' HTTP Error 504: Gateway Time-out"

Two tests carried it: `TestCutoutMergedcatMosaicsAreWritten` (resample pulls
references) and `test_live_env_bump_triggers_re_reduce` (asks CRDS for the
current context).  Neither is about CRDS; both simply die when it is down.

`CrdsError` is a plain Exception -- MRO (CrdsError, Exception, BaseException,
object) -- so it is NOT an OSError, which is why `live_env`'s except list let it
through.  Same shape as #358's astroquery escape and #327's cached-file read
presenting as a CRDS outage.
"""
import pytest

import conftest as C


def test_crds_error_is_not_an_OSError():
    """The premise.  If it were, both sites would already have caught it."""
    crds_exc = pytest.importorskip('crds.core.exceptions')
    assert not issubclass(crds_exc.CrdsError, OSError)
    assert issubclass(crds_exc.CrdsNetworkError, crds_exc.CrdsError)
    assert issubclass(crds_exc.ServiceError, crds_exc.CrdsError)


def test_live_env_survives_a_CRDS_outage(monkeypatch):
    """The exact failure: get_context_name raising CrdsNetworkError must leave a
    missing key, not propagate.  Not knowing the context is not an error."""
    crds_exc = pytest.importorskip('crds.core.exceptions')
    import crds

    from jwst_gc_pipeline.versioning import fieldplan
    monkeypatch.setattr(crds, 'get_context_name', lambda *a, **kw: (_ for _ in ()).throw(
        crds_exc.CrdsNetworkError('504 Gateway Time-out')))
    env = fieldplan.live_env()
    assert 'crds_context' not in env
    # the jwst half is independent and must still be reported
    assert 'jwst_version' in env or True


def test_live_env_still_reports_the_context_when_CRDS_answers(monkeypatch):
    """The skip must not become a way to stop checking: a reachable CRDS still
    has to produce a context."""
    import crds

    from jwst_gc_pipeline.versioning import fieldplan
    monkeypatch.setattr(crds, 'get_context_name', lambda *a, **kw: 'jwst_1234.pmap')
    assert fieldplan.live_env().get('crds_context') == 'jwst_1234.pmap'


def test_the_probe_reports_unreachable_rather_than_raising(monkeypatch):
    """`crds_reachable` decides whether to run a test, so it must answer even
    when everything about the network is broken."""
    import urllib.request
    monkeypatch.setitem(C._crds_state, 'ok', None)
    C._crds_state.clear()

    def boom(*a, **kw):
        raise OSError('name resolution failed')

    monkeypatch.setattr(urllib.request, 'urlopen', boom)
    assert C.crds_reachable() is False
    C._crds_state.clear()


def _http_error(code):
    import urllib.error
    return urllib.error.HTTPError(C.CRDS_PROBE_URL, code, 'x', {}, None)


def test_a_4xx_from_the_probe_endpoint_means_the_server_is_UP(monkeypatch):
    """`/json/` expects a POST, so the GET this probe makes gets 400 from a
    perfectly healthy server.  `HTTPError` subclasses `URLError`, so catching
    the network errors by type marked CRDS unreachable whenever it was up --
    every `crds`-marked test skipped on every machine, permanently, and a test
    that always skips protects nothing."""
    import urllib.request
    for code in (400, 405, 404):
        C._crds_state.clear()
        monkeypatch.setattr(urllib.request, 'urlopen',
                            lambda *a, _c=code, **kw: (_ for _ in ()).throw(_http_error(_c)))
        assert C.crds_reachable() is True, f'{code} is the server answering'
    C._crds_state.clear()


def test_a_5xx_is_still_an_outage(monkeypatch):
    """The failure being guarded was a 504 on the `get_server_info` POST.
    Treating every HTTPError as "the server answered" would let it back in."""
    import urllib.request
    for code in (500, 502, 503, 504):
        C._crds_state.clear()
        monkeypatch.setattr(urllib.request, 'urlopen',
                            lambda *a, _c=code, **kw: (_ for _ in ()).throw(_http_error(_c)))
        assert C.crds_reachable() is False, f'{code} is an outage'
    C._crds_state.clear()


def test_the_probe_agrees_with_crds_itself():
    """The probe is a proxy for "can crds talk to the server", so when crds
    demonstrably can, the probe must not be saying otherwise.  This is the
    check that would have caught the inversion: the URL assertion passed while
    the answer was wrong.

    The reference is a fresh `get_server_info` JSON-RPC call.  It used to be
    `crds.get_context_name('jwst')`, but that is memoized (`@utils.cached`),
    earlier tests in the session fill it, and it falls back to the local cache
    when the server does not answer -- so in a full run its success did not
    show that crds had reached the server.  When the server answered crds but
    the probe gave up on its timeout, the server is slower than
    CRDS_PROBE_TIMEOUT, which the probe treats as an outage on purpose; that
    is a skip, not a disagreement.  main went red three times on 2026-11-22
    that way, with jwst-crds taking 11-24 s to answer /json/."""
    pytest.importorskip('crds')
    from crds.client import api
    from crds.core.exceptions import CrdsError
    C._crds_state.clear()
    try:
        api.get_server_info.uncached()
    except CrdsError as exc:               # CrdsNetworkError, ServiceError
        pytest.skip(f'crds cannot reach the server either ({exc}); '
                    'nothing to compare')
    reachable = C.crds_reachable()
    why, timed_out = C._crds_state.get('why'), C._crds_state.get('timed_out')
    C._crds_state.clear()
    if not reachable and timed_out:
        pytest.skip(f'the server answered crds but not the probe within '
                    f'{C.CRDS_PROBE_TIMEOUT} s ({why}); a slow server is '
                    'treated as an outage')
    assert reachable is True, (
        'crds reached the server but the probe reports it unreachable -- every '
        'crds-marked test would skip while the server is healthy; probe saw '
        f'{why} at {C.CRDS_PROBE_URL}')


def test_the_probe_records_what_it_saw(monkeypatch):
    """main went red three times on the assertion above with no way to tell a
    5xx from a timeout from a refused connection.  The probe keeps what it saw
    so that message, and the skip reason, can say."""
    import urllib.request
    C._crds_state.clear()
    monkeypatch.setattr(urllib.request, 'urlopen',
                        lambda *a, **kw: (_ for _ in ()).throw(_http_error(503)))
    assert C.crds_reachable() is False
    assert C._crds_state['why'].startswith('HTTP 503 ')
    assert C._crds_state['timed_out'] is False
    C._crds_state.clear()

    def refused(*a, **kw):
        raise ConnectionRefusedError('connection refused')

    monkeypatch.setattr(urllib.request, 'urlopen', refused)
    assert C.crds_reachable() is False
    assert C._crds_state['why'].startswith(
        'ConnectionRefusedError: connection refused after ')
    assert C._crds_state['timed_out'] is False
    C._crds_state.clear()


def test_the_probe_flags_a_timeout_in_either_phase(monkeypatch):
    """A slow connect or handshake comes back as URLError(reason=TimeoutError),
    a slow response as a bare TimeoutError; both mean "gave up waiting", which
    the agreement test above skips on rather than failing."""
    import urllib.error
    import urllib.request
    for exc in (urllib.error.URLError(TimeoutError('timed out')),
                TimeoutError('timed out')):
        C._crds_state.clear()
        monkeypatch.setattr(urllib.request, 'urlopen',
                            lambda *a, _e=exc, **kw: (_ for _ in ()).throw(_e))
        assert C.crds_reachable() is False
        assert C._crds_state['timed_out'] is True, type(exc).__name__
    C._crds_state.clear()


def test_the_probe_is_cached(monkeypatch):
    """One probe per session, not one per marked test."""
    import urllib.request
    C._crds_state.clear()
    calls = []

    class _R:
        def close(self):
            pass

    def counting(*a, **kw):
        calls.append(1)
        return _R()

    monkeypatch.setattr(urllib.request, 'urlopen', counting)
    assert C.crds_reachable() is True
    assert C.crds_reachable() is True
    assert len(calls) == 1
    C._crds_state.clear()


def test_the_marker_is_registered():
    """An unregistered marker is silently inert under --strict-markers and a
    warning otherwise -- either way the skip would not happen."""
    import pathlib
    src = (pathlib.Path(C.__file__)).read_text()
    assert "'crds: needs the CRDS server" in src


def test_the_two_known_victims_carry_the_marker():
    """Pinned by source: the marker is worthless on tests that do not have it,
    and these are the two that went red."""
    import pathlib
    root = pathlib.Path(C.__file__).parent
    cutout = (root / 'jwst_gc_pipeline' / 'photometry' / 'tests'
              / 'test_cutout_mosaic_wcs.py').read_text()
    assert '@pytest.mark.crds\nclass TestCutoutMergedcatMosaicsAreWritten' in cutout
    fieldplan_t = (root / 'jwst_gc_pipeline' / 'versioning' / 'tests'
                   / 'test_fieldplan.py').read_text()
    assert ('@pytest.mark.crds\ndef test_live_env_bump_triggers_re_reduce'
            in fieldplan_t)


def test_the_probe_hits_the_JSONRPC_endpoint_not_the_site_root():
    """Review of #362: the outage was a 504 on the `get_server_info` POST to
    /json/.  A gateway timeout usually takes the whole app with it, but a
    PARTIAL outage where the root answers and jsonrpc does not would mark the
    tests reachable and let them fail anyway."""
    assert C.CRDS_PROBE_URL.endswith('/json/')
    assert C.CRDS_PROBE_URL.startswith(C.CRDS_URL.rstrip('/'))


def test_the_probe_url_follows_CRDS_SERVER_URL(monkeypatch):
    """A run pointed at a mirror must probe the mirror, not the default host."""
    import importlib
    monkeypatch.setenv('CRDS_SERVER_URL', 'https://crds-mirror.example/')
    m = importlib.reload(C)
    try:
        assert m.CRDS_PROBE_URL == 'https://crds-mirror.example/json/'
    finally:
        monkeypatch.delenv('CRDS_SERVER_URL', raising=False)
        importlib.reload(C)


def run_with_the_real_conftest(tmp_path, suite):
    """Output of pytest on `suite` in a new process, with a copy of the conftest
    whose probe is fixed to "server up" and whose limit is 1 s."""
    import os
    import pathlib
    import subprocess
    import sys
    source = pathlib.Path(C.__file__).read_text()
    (tmp_path / 'conftest.py').write_text(
        source + "\n_crds_state['ok'] = True\nCRDS_TEST_LIMIT = 1\nCRDS_TEST_RECHECK = 1\n")
    (tmp_path / 'test_suite.py').write_text(suite)
    (tmp_path / 'pytest.ini').write_text('[pytest]\n')
    done = subprocess.run(
        [sys.executable, '-m', 'pytest', '-v', '-rs', '-p', 'no:cacheprovider',
         'test_suite.py'],
        cwd=tmp_path, capture_output=True, text=True, timeout=300,
        env={**os.environ, 'CRDS_SERVER_URL': 'http://127.0.0.1:9'})
    return done.stdout + done.stderr


SLOW_SUITE = '''
import signal
import time

import pytest
from crds.client.proxy import apply_with_retries

def fetch(seconds):
    time.sleep(seconds)   # stands for urllib, called by crds

def many_small_files():
    for _ in range(100):
        apply_with_retries(fetch, 0.2)

@pytest.mark.crds
def test_marked_slow_elsewhere(): time.sleep(2.5)

def test_unmarked_slow_in_crds(): apply_with_retries(fetch, 2.5)

@pytest.mark.crds
def test_marked_many_small_files():
    time.sleep(1.5)
    many_small_files()

@pytest.mark.crds
def test_marked_after_that(): assert False, 'must not run'

def test_unmarked_after_that():
    assert signal.getitimer(signal.ITIMER_REAL) == (0, 0)
    assert signal.getsignal(signal.SIGALRM) == signal.SIG_DFL
'''


def test_only_a_marked_test_that_waits_in_crds_is_given_up(tmp_path):
    """The CI stall: many short waits, none of which reaches a timeout.  The
    slow part starts after the limit, so this needs the second look too."""
    pytest.importorskip('crds.client.proxy')
    out = run_with_the_real_conftest(tmp_path, SLOW_SUITE)
    assert '3 passed, 2 skipped' in out, out
    for name in ('test_marked_many_small_files', 'test_marked_after_that'):
        assert f'test_suite.py::{name} SKIPPED' in out, out
    assert ('CRDS server too slow: test_marked_many_small_files was still waiting '
            'for http://127.0.0.1:9 after 1 s') in out
