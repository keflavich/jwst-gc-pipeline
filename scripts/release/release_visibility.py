"""Which staged release versions the public can read -- the site only links those.

A release version becomes readable through a Globus read rule on its path, and
`stage_release.py --set-acl [--public]` is what creates one. Staging alone
writes ``MANIFEST.json`` and grants nothing. `make_webpage.py` used to publish a
page for every version with a ``MANIFEST.json`` on disk, so a version staged
PRIVATELY got a public page at the next nightly refresh. Every link on that
page answered 307 -> the Globus login (issue #1487: ``v1.10-2026.12/gc-treasury``,
staged 2026-12-19, on the site from 2026-12-20).

The authority is the collection's own rule list, read with the Globus CLI.
Only rules for ``anonymous`` or ``all_authenticated_users`` count:

* An ``identity`` rule grants ONE account. The collection carries one on
  ``/releases/`` itself, which covers every version, staged ones included.
* A rule on a sub-path (``.../arches/images/``) still makes the version
  partly readable. v1.2-v1.4 were opened that way, so it counts.

If the rule list cannot be read, the caller is told (`ACLListingError`). It
must not guess. Guessing "public" puts a private version on the landing page
as soon as versions sort numerically. Guessing "private" drops every page, and
`deploy_site.sh --delete` then removes them from the server.
"""

import json
import os
import subprocess
from pathlib import Path

from stage_release import GLOBUS_CLI, GLOBUS_COLLECTION_ID, GLOBUS_COLLECTION_ROOT

#: Principal types whose read rule makes a path readable by people other than
#: the maintainer. `identity` and `group` rules are grants to named accounts.
PUBLIC_PRINCIPALS = ("anonymous", "all_authenticated_users")


class ACLListingError(RuntimeError):
    """The collection's read rules could not be listed."""


def parse_public_rule_paths(listing):
    """Collection paths with a public read rule, from ``globus endpoint
    permission list -F json`` output (a dict with ``DATA``, or a bare list)."""
    rows = listing.get("DATA", []) if isinstance(listing, dict) else listing
    paths = set()
    for row in rows or []:
        if not isinstance(row, dict):
            continue
        if row.get("principal_type") not in PUBLIC_PRINCIPALS:
            continue
        if "r" not in (row.get("permissions") or ""):
            continue
        path = row.get("path") or ""
        if path:
            paths.add(path if path.endswith("/") else path + "/")
    return paths


def list_public_rule_paths(collection_id=GLOBUS_COLLECTION_ID, cli=GLOBUS_CLI,
                           timeout=120):
    """Read the collection's rule list; raise `ACLListingError` if it cannot."""
    cmd = [str(cli), "endpoint", "permission", "list", collection_id, "-F", "json"]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              timeout=timeout, check=True)
    except (OSError, subprocess.CalledProcessError,
            subprocess.TimeoutExpired) as err:
        detail = getattr(err, "stderr", None) or ""
        raise ACLListingError(f"{' '.join(cmd)}: {err} {detail.strip()}".strip()) from err
    try:
        listing = json.loads(proc.stdout)
    except json.JSONDecodeError as err:
        raise ACLListingError(f"{' '.join(cmd)}: output is not JSON ({err})") from err
    public = parse_public_rule_paths(listing)
    # Zero public rules is not a state the site can be in: v1.0 onward are all
    # public.  It is what a lapsed or under-privileged login returns (an empty
    # DATA, rc 0), and accepting it would remove every page and let the deploy
    # that follows a clean exit publish an empty site.
    if not public:
        raise ACLListingError(
            f"{' '.join(cmd)}: the listing has no anonymous or all-authenticated "
            "read rule at all; treating that as a failed read, not as 'nothing "
            "is public'")
    return public


def collection_path(release_dir, collection_root=None):
    """``/releases/<version>/[<group>/]<field>/`` for a release directory, or
    None when the directory is not on the collection (a scratch release root).
    ``collection_root`` defaults to `GLOBUS_COLLECTION_ROOT`, read at call time."""
    if collection_root is None:
        collection_root = GLOBUS_COLLECTION_ROOT
    # Logical paths first: a rule names the path a reader asks for, which is
    # the path under the collection root even if a directory on the way is a
    # link.  Then resolved paths, so a release root spelled through a link to
    # the collection (a /blue alias of /orange) is still filtered.  Without
    # that second try such a spelling reads as "off the collection", nothing
    # is hidden, and every staged version gets a public page.
    for norm in (os.path.abspath, os.path.realpath):
        try:
            rel = Path(norm(release_dir)).relative_to(Path(norm(collection_root)))
        except ValueError:
            continue
        return "/" + rel.as_posix().strip("/") + "/"
    return None


def is_public(release_dir, public_paths, collection_root=None):
    """True if a public read rule covers ``release_dir`` or any path inside it.

    A directory off the collection has no rule to consult and is treated as
    public. That is the caller's own scratch build, and hiding it would only
    break the preview.
    """
    path = collection_path(release_dir, collection_root)
    if path is None:
        return True
    return any(path.startswith(rule) or rule.startswith(path)
               for rule in public_paths)
