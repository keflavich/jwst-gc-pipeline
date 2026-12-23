"""The site links only released versions, latest by number (issue #1487).

`v1.10-2026.12/gc-treasury` was staged privately on 2026-12-19.  From the
next nightly refresh the site served a public page for it, every link on it
went to the Globus login, and the version menu ranked it below v1.9 because
versions were sorted as text.
"""
import importlib.util
import json
import os
import stat
import sys

import pytest

_REL = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    '..', '..', '..', 'scripts', 'release'))


@pytest.fixture(scope='module')
def mw():
    sys.path.insert(0, _REL)
    spec = importlib.util.spec_from_file_location(
        'make_webpage', os.path.join(_REL, 'make_webpage.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def rv(mw):
    return mw.release_visibility


# ---- which rules count ---------------------------------------------------------
_LISTING = {"DATA": [
    {"principal_type": "anonymous", "permissions": "r",
     "path": "/releases/v1.9-2026.10/gc-treasury/"},
    {"principal_type": "all_authenticated_users", "permissions": "r",
     "path": "/releases/v1.1-2026.07/sickle"},                 # no trailing slash
    {"principal_type": "anonymous", "permissions": "r",
     "path": "/releases/v1.2-2026.08/arches/images/"},          # sub-path only
    # A grant to ONE account on the whole tree: it covers every staged version
    # and must not make any of them public.
    {"principal_type": "identity", "permissions": "r", "path": "/releases/"},
    {"principal_type": "group", "permissions": "r", "path": "/releases/"},
    {"principal_type": "anonymous", "permissions": "", "path": "/releases/x/"},
]}


def test_only_anonymous_and_all_authenticated_rules_count(rv):
    assert rv.parse_public_rule_paths(_LISTING) == {
        "/releases/v1.9-2026.10/gc-treasury/",
        "/releases/v1.1-2026.07/sickle/",
        "/releases/v1.2-2026.08/arches/images/",
    }
    assert rv.parse_public_rule_paths(_LISTING["DATA"]) == \
        rv.parse_public_rule_paths(_LISTING)


@pytest.mark.parametrize("version_field, public", [
    ("v1.9-2026.10/gc-treasury", True),          # exact rule
    ("v1.10-2026.12/gc-treasury", False),        # staged only (#1487)
    ("v1.2-2026.08/arches", True),               # a sub-path rule opens it partly
    ("v1.1-2026.07/sickle", True),
    # "/releases/v1.1-2026.07/" must not read as a prefix of "v1.10-..."
    ("v1.10-2026.12/sickle", False),
    ("v1.1-2026.07/sickle2", False),
])
def test_is_public(rv, tmp_path, version_field, public):
    paths = rv.parse_public_rule_paths(_LISTING)
    release_dir = tmp_path / "releases" / version_field
    assert rv.is_public(release_dir, paths, collection_root=tmp_path) is public


def test_parent_rule_covers_the_field(rv, tmp_path):
    paths = {"/releases/v1.7-2026.09/"}
    assert rv.is_public(tmp_path / "releases/v1.7-2026.09/brick", paths,
                        collection_root=tmp_path)


def test_off_collection_directory_is_not_filtered(rv, tmp_path):
    assert rv.collection_path(tmp_path / "x", collection_root=tmp_path / "y") is None
    assert rv.is_public(tmp_path / "x", set(), collection_root=tmp_path / "y")


# ---- reading the rule list -----------------------------------------------------
def _fake_cli(tmp_path, body):
    cli = tmp_path / "globus"
    cli.write_text("#!/bin/sh\n" + body)
    cli.chmod(cli.stat().st_mode | stat.S_IXUSR)
    return cli


def test_list_reads_the_cli_json(rv, tmp_path):
    cli = _fake_cli(tmp_path, f"cat <<'EOF'\n{json.dumps(_LISTING)}\nEOF\n")
    assert rv.list_public_rule_paths("cid", cli=cli) == \
        rv.parse_public_rule_paths(_LISTING)


@pytest.mark.parametrize("body", [
    "echo 'token expired' >&2; exit 1\n",
    "echo 'not json'\n",
    # a valid listing with no public rule: what a lapsed login returns, and
    # accepted it would empty the site (pr-reviewer, #1489)
    "echo '{\"DATA\": []}'\n",
    "echo '{\"DATA\": [{\"principal_type\": \"identity\", "
    "\"permissions\": \"r\", \"path\": \"/releases/\"}]}'\n",
])
def test_list_failure_raises(rv, tmp_path, body):
    with pytest.raises(rv.ACLListingError):
        rv.list_public_rule_paths("cid", cli=_fake_cli(tmp_path, body))


def test_missing_cli_raises(rv, tmp_path):
    with pytest.raises(rv.ACLListingError):
        rv.list_public_rule_paths("cid", cli=tmp_path / "no-such-globus")


# ---- the site build ------------------------------------------------------------
def _fake_release(root, field, version):
    d = os.path.join(root, version, field)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'MANIFEST.json'), 'w') as fh:
        json.dump({'version': version, 'built': '2026-08-04T00:00:00Z',
                   'files': [], 'globus_https_base': 'https://example.invalid',
                   'globus_collection_id': '00000000-0000-0000-0000-000000000000',
                   'release_path': f'/releases/{version}/{field}'}, fh)


@pytest.fixture
def site(mw, tmp_path, monkeypatch):
    """A release root ON a fake collection, three versions of one field."""
    monkeypatch.setattr(mw.release_visibility, "GLOBUS_COLLECTION_ROOT", tmp_path)
    root, out = tmp_path / "releases", tmp_path / "site"
    for v in ("v1.8-2026.09", "v1.9-2026.10", "v1.10-2026.12"):
        _fake_release(str(root), "testfield", v)
    out.mkdir()
    return root, out


def _rules(monkeypatch, mw, versions):
    paths = {f"/releases/{v}/testfield/" for v in versions}
    monkeypatch.setattr(mw.release_visibility, "list_public_rule_paths",
                        lambda: paths)


def _other_field_public_only(monkeypatch, mw):
    """Some rule exists (an empty set is refused), none for testfield."""
    monkeypatch.setattr(mw.release_visibility, "list_public_rule_paths",
                        lambda: {"/releases/v1.9-2026.10/otherfield/"})


def test_staged_version_gets_no_page(mw, site, monkeypatch):
    root, out = site
    # A page a build before #1487 wrote for the staged version.
    (out / "testfield.v1.10-2026.12.html").write_text("stale")
    _rules(monkeypatch, mw, ["v1.8-2026.09", "v1.9-2026.10"])
    mw.main(['--fields', 'testfield', '--release-root', str(root), '--out', str(out)])
    landing = (out / "testfield.html").read_text()
    assert ">v1.9-2026.10 (latest)<" in landing
    assert "v1.10-2026.12" not in landing
    assert (out / "testfield.v1.8-2026.09.html").is_file()
    assert not (out / "testfield.v1.10-2026.12.html").exists()


def test_released_v1_10_is_the_latest(mw, site, monkeypatch):
    root, out = site
    _rules(monkeypatch, mw, ["v1.8-2026.09", "v1.9-2026.10", "v1.10-2026.12"])
    mw.main(['--fields', 'testfield', '--release-root', str(root), '--out', str(out)])
    landing = (out / "testfield.html").read_text()
    assert ">v1.10-2026.12 (latest)<" in landing
    # menu order: newest first, by number
    menu = landing[landing.index("<select"):landing.index("</select>")]
    order = [menu.index(f">{v}") for v in
             ("v1.10-2026.12", "v1.9-2026.10", "v1.8-2026.09")]
    assert order == sorted(order)
    assert (out / "testfield.v1.9-2026.10.html").is_file()


def test_unreadable_rules_stop_the_build_before_writing(mw, site, monkeypatch):
    root, out = site
    (out / "testfield.html").write_text("yesterday")

    def fail():
        raise mw.release_visibility.ACLListingError("token expired")
    monkeypatch.setattr(mw.release_visibility, "list_public_rule_paths", fail)
    with pytest.raises(SystemExit) as exc:
        mw.main(['--fields', 'testfield', '--release-root', str(root),
                 '--out', str(out)])
    assert "REFUSING" in str(exc.value)
    assert (out / "testfield.html").read_text() == "yesterday"
    assert not (out / "index.html").exists()


def test_include_unpublished_builds_every_staged_version(mw, site, monkeypatch):
    root, out = site

    def fail():
        raise AssertionError("must not read the rules")
    monkeypatch.setattr(mw.release_visibility, "list_public_rule_paths", fail)
    mw.main(['--fields', 'testfield', '--release-root', str(root), '--out', str(out),
             '--include-unpublished'])
    assert ">v1.10-2026.12 (latest)<" in (out / "testfield.html").read_text()


# ---- review follow-ups on #1488 ---------------------------------------------------
def test_rows_without_a_path_or_not_dicts_grant_nothing(rv):
    listing = {"DATA": [
        "junk", None,
        {"principal_type": "anonymous", "permissions": "r", "path": ""},
        {"principal_type": "anonymous", "permissions": "r"},
        {"principal_type": "anonymous", "permissions": "r",
         "path": "/releases/v1.9-2026.10/x/"},
    ]}
    assert rv.parse_public_rule_paths(listing) == {"/releases/v1.9-2026.10/x/"}


def test_field_name_that_prefixes_another_is_not_public(rv, tmp_path):
    # collection_path ends in "/", so "sickle" does not match a rule on "sickle2/"
    assert rv.collection_path(tmp_path / "releases/v1.1-2026.07/sickle",
                              collection_root=tmp_path).endswith("/sickle/")
    assert rv.is_public(tmp_path / "releases/v1.1-2026.07/sickle",
                        {"/releases/v1.1-2026.07/sickle2/"},
                        collection_root=tmp_path) is False


def test_nonzero_exit_with_json_on_stdout_raises(rv, tmp_path):
    body = (f"cat <<'EOF'\n{json.dumps(_LISTING)}\nEOF\nexit 3\n")
    with pytest.raises(rv.ACLListingError):
        rv.list_public_rule_paths("cid", cli=_fake_cli(tmp_path, body))


def test_cli_timeout_raises(rv, tmp_path):
    with pytest.raises(rv.ACLListingError):
        rv.list_public_rule_paths("cid", cli=_fake_cli(tmp_path, "sleep 5\n"),
                                  timeout=0.3)


def test_root_spelled_through_a_link_is_still_on_the_collection(rv, tmp_path):
    coll = tmp_path / "orange"
    (coll / "releases/v1.10-2026.12/gc-treasury").mkdir(parents=True)
    alias = tmp_path / "blue-alias"
    alias.symlink_to(coll / "releases")
    via_link = alias / "v1.10-2026.12" / "gc-treasury"
    assert rv.collection_path(via_link, collection_root=coll) == \
        "/releases/v1.10-2026.12/gc-treasury/"
    assert rv.is_public(via_link, {"/releases/v1.9-2026.10/gc-treasury/"},
                        collection_root=coll) is False


def test_linked_release_root_is_filtered_by_the_build(mw, tmp_path, monkeypatch):
    coll = tmp_path / "orange"
    monkeypatch.setattr(mw.release_visibility, "GLOBUS_COLLECTION_ROOT", coll)
    for v in ("v1.8-2026.09", "v1.9-2026.10", "v1.10-2026.12"):
        _fake_release(str(coll / "releases"), "testfield", v)
    alias = tmp_path / "blue-alias"
    alias.symlink_to(coll / "releases")
    out = tmp_path / "site"
    out.mkdir()
    _rules(monkeypatch, mw, ["v1.8-2026.09", "v1.9-2026.10"])
    mw.main(['--fields', 'testfield', '--release-root', str(alias), '--out', str(out)])
    assert ">v1.9-2026.10 (latest)<" in (out / "testfield.html").read_text()
    assert not (out / "testfield.v1.10-2026.12.html").exists()


def test_off_collection_root_says_so(mw, tmp_path, capsys):
    root, out = tmp_path / "releases", tmp_path / "site"
    _fake_release(str(root), "testfield", "v1.9-2026.10")
    out.mkdir()
    mw.main(['--fields', 'testfield', '--release-root', str(root), '--out', str(out)])
    assert "staged versions are not filtered" in capsys.readouterr().err


def test_field_with_no_public_version_loses_its_landing_page(mw, site, monkeypatch, capsys):
    root, out = site
    for name in ("testfield.html", "testfield.v1.9-2026.10.html"):
        (out / name).write_text("old")
    _other_field_public_only(monkeypatch, mw)
    mw.main(['--fields', 'testfield', '--release-root', str(root), '--out', str(out)])
    assert not (out / "testfield.html").exists()
    assert not (out / "testfield.v1.9-2026.10.html").exists()
    text = capsys.readouterr().out
    assert text.count("no page for") == 1           # once per field
    assert "skip testfield" in text


def test_field_with_nothing_staged_keeps_its_page(mw, tmp_path, monkeypatch):
    monkeypatch.setattr(mw.release_visibility, "GLOBUS_COLLECTION_ROOT", tmp_path)
    root, out = tmp_path / "releases", tmp_path / "site"
    root.mkdir()
    out.mkdir()
    (out / "testfield.html").write_text("hand-made")
    _other_field_public_only(monkeypatch, mw)
    mw.main(['--fields', 'testfield', '--release-root', str(root), '--out', str(out)])
    assert (out / "testfield.html").read_text() == "hand-made"


def test_field_dir_linked_out_of_the_collection_keeps_its_logical_path(rv, tmp_path):
    # Logical paths are tried before resolved ones: a rule names the path a
    # reader asks for, so a field directory that is a link elsewhere is still
    # judged by its place under the collection.
    coll = tmp_path / "orange"
    elsewhere = tmp_path / "elsewhere" / "arches"
    elsewhere.mkdir(parents=True)
    (coll / "releases/v1.10-2026.12").mkdir(parents=True)
    d = coll / "releases/v1.10-2026.12/arches"
    d.symlink_to(elsewhere)
    assert rv.collection_path(d, collection_root=coll) == "/releases/v1.10-2026.12/arches/"
    assert rv.is_public(d, {"/releases/v1.10-2026.12/arches/"}, collection_root=coll)


def test_empty_rule_set_stops_the_build_before_writing(mw, site, monkeypatch):
    # Whatever produced it, an empty public set must not reach the page loop:
    # it would remove every landing page and the deploy would publish that.
    root, out = site
    (out / "testfield.html").write_text("yesterday")
    monkeypatch.setattr(mw.release_visibility, "list_public_rule_paths", lambda: set())
    with pytest.raises(SystemExit) as exc:
        mw.main(['--fields', 'testfield', '--release-root', str(root), '--out', str(out)])
    assert "REFUSING" in str(exc.value)
    assert (out / "testfield.html").read_text() == "yesterday"
