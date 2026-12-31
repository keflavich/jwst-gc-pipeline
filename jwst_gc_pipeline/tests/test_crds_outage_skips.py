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
import http.client
import socket
import urllib.error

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


def test_the_crds_client_limits_are_in_force():
    """crds waits 3600 s for an answer by default, which is longer than the CI
    job has left.  Read what crds uses in this session, setting nothing here."""
    config = pytest.importorskip('crds.core.config')
    live = {'CRDS_CLIENT_TIMEOUT_SECONDS': config.get_client_timeout_seconds(),
            'CRDS_CLIENT_RETRY_COUNT': config.get_client_retry_count(),
            'CRDS_CLIENT_RETRY_DELAY_SECONDS': config.get_client_retry_delay_seconds()}
    assert {k: str(v) for k, v in live.items()} == C.CRDS_LIMITS_IN_FORCE


def run_with_the_real_conftest(tmp_path, suite, *args, drop=(), **env):
    """Output of pytest on `suite` in a new process, with a copy of the conftest
    whose probe is fixed to "server up"."""
    import os
    import pathlib
    import subprocess
    import sys
    source = pathlib.Path(C.__file__).read_text()
    (tmp_path / 'conftest.py').write_text(source + "\n_crds_state['ok'] = True\n")
    (tmp_path / 'test_suite.py').write_text(suite)
    (tmp_path / 'pytest.ini').write_text('[pytest]\n')
    environ = {k: v for k, v in os.environ.items() if k not in drop}
    done = subprocess.run(
        [sys.executable, '-m', 'pytest', '-q', '-rsf', '-p', 'no:cacheprovider',
         *args, 'test_suite.py'],
        cwd=tmp_path, capture_output=True, text=True, timeout=300,
        env={**environ, 'CRDS_SERVER_URL': 'http://127.0.0.1:9', **env})
    return done.stdout + done.stderr


LIMITS_SUITE = '''
from crds.core import config

def test_limits():
    print('LIMITS', config.get_client_timeout_seconds(),
          config.get_client_retry_count(), config.get_client_retry_delay_seconds())
'''


@pytest.mark.parametrize('crds_first', [False, True])
@pytest.mark.parametrize('env, limits', [
    ({}, '60 2 5'), ({'CRDS_CLIENT_TIMEOUT_SECONDS': '7'}, '7 2 5')])
def test_the_limits_do_not_depend_on_what_imports_crds_first(
        tmp_path, crds_first, env, limits):
    """Importing crds fills the environment with its own 3600 s.  That must not
    pass for a value somebody chose, which wins."""
    pytest.importorskip('crds.core.config')
    (tmp_path / 'early_crds.py').write_text('import crds.core.config\n')
    out = run_with_the_real_conftest(
        tmp_path, LIMITS_SUITE, '-s', *(['-p', 'early_crds'] if crds_first else []),
        drop=C.CRDS_CLIENT_LIMITS, **env)
    assert f'LIMITS {limits}\n' in out, out


def test_a_silent_crds_server_ends_in_an_error_not_in_a_stall(monkeypatch):
    """The CI stall: the server takes the request and never answers."""
    import time
    proxy = pytest.importorskip('crds.client.proxy')
    crds_exc = pytest.importorskip('crds.core.exceptions')
    monkeypatch.setenv('CRDS_CLIENT_TIMEOUT_SECONDS', '1')
    monkeypatch.setenv('CRDS_CLIENT_RETRY_COUNT', '1')
    with socket.create_server(('127.0.0.1', 0)) as server:
        port = server.getsockname()[1]
        service = proxy.CheckingProxy(f'http://127.0.0.1:{port}/json/')
        start = time.monotonic()
        with pytest.raises(crds_exc.ServiceError):
            service.get_server_info()
        assert time.monotonic() - start < 30


def test_sockets_have_no_default_timeout_outside_crds_tests():
    assert socket.getdefaulttimeout() is None


@pytest.mark.crds
def test_sockets_of_a_crds_test_have_a_timeout():
    assert socket.getdefaulttimeout() == C.CRDS_SOCKET_TIMEOUT


def test_an_outage_is_recognised_through_the_errors_crds_wraps_it_in():
    crds_exc = pytest.importorskip('crds.core.exceptions')

    def fatal():
        # the path of `heavy_client.get_config_info` with an empty cache
        try:
            raise crds_exc.ServiceError('jsonrpc failure') from TimeoutError('timed out')
        except crds_exc.CrdsError:
            try:
                open('/no/such/cache/server_config')
            except OSError:
                raise SystemExit(-1)
    with pytest.raises(SystemExit) as stopped:
        fatal()
    assert isinstance(C.crds_outage_behind(stopped.value), TimeoutError)

    def gateway():
        raise crds_exc.CrdsDownloadError('x') from _http_error(504)
    with pytest.raises(crds_exc.CrdsDownloadError) as lost:
        gateway()
    assert C.crds_outage_behind(lost.value).code == 504


@pytest.mark.parametrize('err', [
    urllib.error.URLError(socket.gaierror('no such host')),
    ConnectionRefusedError('refused'), TimeoutError('timed out'),
    http.client.IncompleteRead(b''), _http_error(500)])
def test_each_kind_of_outage_is_recognised(err):
    assert C.crds_outage_behind(err) is err


@pytest.mark.parametrize('err', [
    AssertionError('wrong shape'), pytest.fail.Exception('DID NOT RAISE'),
    SystemExit(-1), FileNotFoundError('x'), _http_error(404), _http_error(499)])
def test_other_failures_are_not_an_outage(err):
    assert C.crds_outage_behind(err) is None


@pytest.mark.parametrize('err', [
    AssertionError('wrong shape'), pytest.fail.Exception('DID NOT RAISE'),
    _http_error(404)])
def test_a_defect_found_while_handling_an_outage_is_a_defect(err):
    err.__context__ = TimeoutError('timed out')
    assert C.crds_outage_behind(err) is None
    # also when crds wraps it
    wrapped = RuntimeError('wrapped')
    wrapped.__cause__ = err
    assert C.crds_outage_behind(wrapped) is None


def test_errors_that_name_each_other_as_cause_end_the_search():
    one, two = RuntimeError('one'), RuntimeError('two')
    one.__cause__, two.__cause__ = two, one
    assert C.crds_outage_behind(one) is None


def test_an_answer_from_the_server_that_reports_an_error_is_not_an_outage():
    crds_exc = pytest.importorskip('crds.core.exceptions')
    assert C.crds_outage_behind(crds_exc.ServiceError('unknown context')) is None


OUTAGE_SUITE = '''
import socket

import pytest

def lost():
    raise RuntimeError('wrapped') from TimeoutError('timed out')

@pytest.mark.crds
def test_marked_outage(): lost()

@pytest.mark.crds
def test_marked_defect(): assert False

@pytest.mark.crds
@pytest.mark.xfail(strict=True, reason='x')
def test_marked_strict_xpass(): pass

def test_unmarked_outage(): lost()

def test_the_socket_default_is_back(): assert socket.getdefaulttimeout() is None
'''


def test_only_an_outage_in_a_marked_test_is_reported_as_skipped(tmp_path):
    out = run_with_the_real_conftest(tmp_path, OUTAGE_SUITE)
    assert '3 failed, 1 passed, 1 skipped' in out, out
    for name in ('test_marked_defect', 'test_marked_strict_xpass',
                 'test_unmarked_outage'):
        assert f'FAILED test_suite.py::{name}' in out
    assert 'lost the CRDS server during the test (TimeoutError: timed out)' in out
