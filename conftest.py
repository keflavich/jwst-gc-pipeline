"""Repo-level pytest configuration.

Defines two markers for tests that need something the machine may not have:

``localdata``
    reads the survey products on the local cluster filesystem (/blue|/orange),
    skipped wherever that data is absent (CI, laptops).

``crds``
    needs the CRDS server at ``jwst-crds.stsci.edu``.  Skipped when it cannot be
    reached, because a CRDS outage is not a defect in the pull request that
    happens to be building at the time.  On 2026-08-09 a run of 504 Gateway
    Time-outs turned four green PRs red at once::

        crds.core.exceptions.CrdsNetworkError: Failed downloading cache config
        from: JSON RPC service at 'https://jwst-crds.stsci.edu': "CRDS jsonrpc
        failure 'get_server_info' HTTP Error 504: Gateway Time-out"

    That is the same class of problem as #327 and #358: an outage arriving as a
    failure that names something else.
"""
import http.client
import os
import socket
import sys
import time
import urllib.error
import urllib.request

import pytest

LOCAL_DATA_ROOT = '/blue/adamginsburg/adamginsburg/jwst'

#: Cheap reachability probe.  Deliberately NOT `crds.get_context_name`: that
#: pulls the whole cache config and raises the fatal error being avoided.
#:
#: Probe the JSONRPC endpoint, not the site root.  The outage was a 504 on the
#: `get_server_info` POST to /json/, and while a gateway timeout usually takes
#: the whole app with it, a PARTIAL outage where the root answers and jsonrpc
#: does not would mark the tests reachable and let them fail anyway -- which is
#: the exact failure this is here to prevent.  A GET to /json/ is not the POST
#: crds makes, so this is still a proxy; it is just a much closer one.
#:
#: Which makes the STATUS CODE the whole answer, and treating every HTTPError
#: as a failure inverted the check: /json/ expects a POST, so a GET gets 400,
#: `HTTPError` subclasses `URLError`, and the probe called a healthy server
#: unreachable -- every `crds`-marked test skipped on every machine, for ever.
#: A test that always skips protects nothing and nothing notices.
CRDS_URL = os.environ.get('CRDS_SERVER_URL', 'https://jwst-crds.stsci.edu')
CRDS_PROBE_URL = CRDS_URL.rstrip('/') + '/json/'
CRDS_PROBE_TIMEOUT = 10

#: How long one CRDS request may block.  crds itself waits 3600 s for a JSON-RPC
#: answer, so a server that accepts the request and then says nothing holds the
#: suite for an hour, and the 90-minute CI limit then cancels the run with no
#: failed test.  On 2026-12-30 two runs stood still for 3595 s and 3912 s, the
#: first one within 72 tests that hold `TestCutoutMergedcatMosaicsAreWritten`.  The
#: probe above cannot catch that, because it asks only once, at collection.
#: A server slower than this is treated as an outage, as in the probe.
CRDS_CLIENT_LIMITS = {
    'CRDS_CLIENT_TIMEOUT_SECONDS': '60',
    'CRDS_CLIENT_RETRY_COUNT': '2',
    'CRDS_CLIENT_RETRY_DELAY_SECONDS': '5',
}


def apply_crds_client_limits():
    """Put `CRDS_CLIENT_LIMITS` in the environment, where crds reads them at each
    request, and return the values now in force.

    A value that is already in the environment wins, unless crds put it there:
    `crds.core.config` writes its own defaults into the environment when it is
    imported, which a pytest plugin can do before this file is read.
    """
    config = sys.modules.get('crds.core.config')
    own = {} if config is None else {
        item.env_var: str(item.default) for item in (
            config.CLIENT_TIMEOUT, config.CLIENT_RETRY_COUNT,
            config.CLIENT_RETRY_DELAY_SECONDS)}
    for name, value in CRDS_CLIENT_LIMITS.items():
        if os.environ.get(name) in (None, own.get(name)):
            os.environ[name] = value
    return {name: os.environ[name] for name in CRDS_CLIENT_LIMITS}


CRDS_LIMITS_IN_FORCE = apply_crds_client_limits()

#: crds fetches reference files with a plain `urlopen(url)`, which has no timeout
#: of its own; the socket default is the only handle on it (`bounded_crds_io`).
CRDS_SOCKET_TIMEOUT = 120

_crds_state = {}


def crds_reachable():
    """Is the CRDS server answering?  Probed once per session.

    A connection-level failure means "not reachable"; an HTTP response is
    classified by its code (see above).  Errors are named rather than
    blanket-caught: the network ones, the DNS/socket ones, and CRDS's own,
    whose `CrdsError` is a plain `Exception` and so is NOT covered by
    `OSError`.

    What the probe saw is kept in `_crds_state['why']` (the HTTP status, or the
    exception type and message, plus the elapsed time), so a skip reason or a
    failing assertion can say why the server was judged unreachable.
    `_crds_state['timed_out']` says whether it gave up on CRDS_PROBE_TIMEOUT:
    a server slower than that is treated as an outage, the same as a 5xx.
    """
    if 'ok' in _crds_state:
        return _crds_state['ok']
    errors = [urllib.error.URLError, socket.timeout, socket.gaierror, OSError,
              ValueError]
    try:
        from crds.core.exceptions import CrdsError
        errors.append(CrdsError)
    except ImportError:
        pass
    start = time.monotonic()
    _crds_state['timed_out'] = False
    try:
        resp = urllib.request.urlopen(CRDS_PROBE_URL,
                                      timeout=CRDS_PROBE_TIMEOUT)
        seen = f'HTTP {getattr(resp, "status", "?")}'
        resp.close()
        _crds_state['ok'] = True
    except urllib.error.HTTPError as err:
        seen = f'HTTP {err.code} {err.reason}'
        # The server ANSWERED, so classify on the code rather than on the
        # exception type.  4xx means the endpoint is alive and rejecting the
        # shape of the request -- a GET to a POST-only /json/ is a 400, which
        # is what a HEALTHY server returns to this probe.  5xx is the gateway
        # or the backend failing, which is the outage: the one being guarded
        # was a 504.  Treating every HTTPError as reachable would let that 504
        # through and put the original failure back.
        _crds_state['ok'] = err.code < 500
    except tuple(errors) as err:
        seen = f'{type(err).__name__}: {err}'
        # urllib raises a bare TimeoutError when the response is slow and wraps
        # it in URLError when connect or the TLS handshake is.
        _crds_state['timed_out'] = (
            isinstance(err, TimeoutError)
            or isinstance(getattr(err, 'reason', None), TimeoutError))
        _crds_state['ok'] = False
    _crds_state['why'] = f'{seen} after {time.monotonic() - start:.2f} s'
    return _crds_state['ok']


@pytest.fixture(autouse=True)
def bounded_crds_io(request):
    """Give sockets opened by a `crds`-marked test a timeout, and only those."""
    if 'crds' not in request.keywords:
        yield
        return
    before = socket.getdefaulttimeout()
    socket.setdefaulttimeout(CRDS_SOCKET_TIMEOUT)
    try:
        yield
    finally:
        socket.setdefaulttimeout(before)


def crds_outage_behind(err):
    """The network failure that `err` is, or was raised from; else None.

    crds wraps a failed request in its own errors, and with no server and no
    cache it logs a fatal error and calls `sys.exit(-1)`, so an outage can
    arrive as a bare SystemExit.  The network failure is then in the chain of
    causes.  As in `crds_reachable`, an HTTP status below 500 is the server
    answering: a request for a file that does not exist is a defect to report.
    So is a failed assertion.  Both end the search, whatever network error was
    being handled when they were raised.
    """
    seen = set()
    while err is not None and id(err) not in seen:
        if isinstance(err, (AssertionError, pytest.fail.Exception)):
            return None
        if isinstance(err, urllib.error.HTTPError):
            return err if err.code >= 500 else None
        if isinstance(err, (urllib.error.URLError, TimeoutError,
                            ConnectionError, http.client.HTTPException)):
            return err
        seen.add(id(err))
        err = err.__cause__ or err.__context__
    return None


@pytest.hookimpl(wrapper=True)
def pytest_runtest_makereport(item, call):
    """Report a `crds`-marked test that lost the server while it ran as skipped,
    as the collection-time probe does for a server that is already down.  Any
    other failure of such a test stays a failure, among them a strict xfail that
    passed, which has no exception."""
    report = yield
    if (report.failed and call.excinfo is not None
            and 'crds' in item.keywords):
        outage = crds_outage_behind(call.excinfo.value)
        if outage is not None:
            path, line, _ = item.location
            report.outcome = 'skipped'
            report.longrepr = (path, (line or 0) + 1, crds_lost_reason(outage))
    return report


def crds_lost_reason(outage):
    return (f'Skipped: lost the CRDS server during the test '
            f'({type(outage).__name__}: {str(outage)[:200]}); a CRDS outage is '
            f'not a defect in this change')


def pytest_configure(config):
    config.addinivalue_line(
        'markers',
        'localdata: needs the survey data tree on local disk (skipped on CI)')
    config.addinivalue_line(
        'markers',
        'crds: needs the CRDS server (skipped when it cannot be reached)')


def pytest_collection_modifyitems(config, items):
    if not os.path.isdir(LOCAL_DATA_ROOT):
        skip = pytest.mark.skip(reason=f'local survey data not available '
                                       f'({LOCAL_DATA_ROOT})')
        for item in items:
            if 'localdata' in item.keywords:
                item.add_marker(skip)

    if any('crds' in item.keywords for item in items) and not crds_reachable():
        skip = pytest.mark.skip(
            reason=f'CRDS server unreachable ({CRDS_PROBE_URL}: '
                   f'{_crds_state.get("why")}); a CRDS outage is not a defect '
                   f'in this change')
        for item in items:
            if 'crds' in item.keywords:
                item.add_marker(skip)
