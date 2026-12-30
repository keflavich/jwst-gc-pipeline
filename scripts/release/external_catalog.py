"""External-tool catalog products: validate a release CANDIDATE directory.

The pipeline's own catalogs reach a release through ``stage_release``'s
discovery of pipeline products.  Catalogs built by another tool on the same
data (peppar, jwst1pass, CrowdPhot, ...) have no pipeline product to
discover; they arrive as a self-describing CANDIDATE directory, and this
module decides whether one may ship.  ``stage_release.py --external-catalog
PRODUCT=DIR`` calls :func:`check_candidate` before it writes anything, and
stages the result under ``<field release>/catalogs/<PRODUCT>/``.

Candidate layout
----------------
::

    <product_root>/<YYYY-MM-DD>_<tag>_<kind>/
        MANIFEST.json          what the candidate is (schema below)
        SHA256SUMS             `sha256sum` output for EVERY other file here
        <catalog>              one or more catalog files ...
        <catalog>.prov.json    ... each with its own provenance (schema below)
        (anything else)        gate outputs, a release note: shipped as-is,
                               and covered by SHA256SUMS like the rest

``<tag>`` is the TOOL's code tag (the same string as ``code.tool.tag`` in
every ``.prov.json``) and holds no underscore; ``<kind>`` is free text.

``MANIFEST.json``::

    {"product": "peppar_v3",               # REQUIRED, == the PRODUCT name staged
     "catalogs": ["cat.fits", "cat.parquet"],   # REQUIRED, paths in the dir
     "field": "gc-treasury",               # optional; must match --field
     "candidate": "<dir name>",            # optional; must match the dir name
     "release_note": "RELEASE_NOTE.md",    # optional; must be in the dir
     "description": "..."}                 # optional free text for the README

``<catalog>.prov.json``::

    {"code": {
        "tool":   {"name": "peppar", "repo": "...", "tag": "v3.0.1",
                   "sha": "<40 hex>"},
        "runner": {"name": "pipeline-runners",
                   "repo": "JWST-GC/pipeline-runners", "tag": "...",
                   "sha": "<40 hex>"},
        ...                                # other roles optional, same shape
     },
     "astrometry": {"reference_frame": "Gaia DR3 via ...",
                    "epoch": 2025.24,      # or a string stating the epoch
                    "pm_propagated": false},
     ...}                                  # anything else: recorded, unchecked

Refusals
--------
:func:`check_candidate` collects EVERY problem and raises one
:class:`ExternalCatalogGateError` naming all of them, so one run tells the
builder everything to fix.  It refuses when:

* the directory name is not ``<YYYY-MM-DD>_<tag>_<kind>``;
* ``MANIFEST.json`` or ``SHA256SUMS`` is missing or malformed, a file in the
  directory is not listed in ``SHA256SUMS``, a listed file is missing, or a
  digest does not verify;
* a catalog has no ``<catalog>.prov.json``;
* a ``.prov.json`` lacks a ``tag`` and full 40-hex ``sha`` for ``code.tool``
  or ``code.runner``, or a tag is a ``git describe`` string (``-N-g<sha>``:
  the code was NOT at that tag);
* any recorded string -- in any JSON file of the candidate, or any FITS
  header card of a ``.fits`` file -- contains ``-dirty`` (the code had
  uncommitted changes, so no tag+sha reproduces it);
* a ``.prov.json`` does not declare ``astrometry.reference_frame``,
  ``astrometry.epoch`` and ``astrometry.pm_propagated`` (checklist item 1b);
* the catalogs of one candidate record different tool/runner tag+sha (one
  candidate is one build), or the directory's ``<tag>`` is not that tool tag.

Refusing to OVERWRITE an already-staged product is the stager's check, not
this module's: it needs the release tree.
"""
import datetime
import hashlib
import json
import math
import re
from pathlib import Path

#: Manifest kinds of the staged files (``category`` is ``"catalog"``).
EXTERNAL_CATALOG_KIND = "catalog_external"
EXTERNAL_PROVENANCE_KIND = "catalog_external_provenance"
#: The candidate's own MANIFEST.json / SHA256SUMS, gate outputs, release note.
EXTERNAL_SUPPORT_KIND = "catalog_external_support"
EXTERNAL_CATALOG_KINDS = (EXTERNAL_CATALOG_KIND, EXTERNAL_PROVENANCE_KIND,
                          EXTERNAL_SUPPORT_KIND)

CANDIDATE_MANIFEST = "MANIFEST.json"
CANDIDATE_SUMS = "SHA256SUMS"
PROV_SUFFIX = ".prov.json"
REQUIRED_CODE_ROLES = ("tool", "runner")

CANDIDATE_NAME_RE = re.compile(
    r"^(?P<date>\d{4}-\d{2}-\d{2})_(?P<tag>[^_/]+)_(?P<kind>[^/]+)$")
#: A product name becomes a directory under ``catalogs/``.
PRODUCT_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
FULL_SHA_RE = re.compile(r"^[0-9a-f]{40}$")
#: ``git describe`` output for a commit PAST a tag: ``v3.0-5-gabc1234``.
DESCRIBE_RE = re.compile(r"-\d+-g[0-9a-f]{4,40}$")
DIRTY_MARK = "-dirty"
_SUMS_LINE_RE = re.compile(r"^(?P<digest>[0-9a-fA-F]{64}) [ *](?P<name>.+)$")


class ExternalCatalogGateError(RuntimeError):
    """An external catalog candidate that must not ship, or must not be
    staged where it was asked to go."""


def parse_product_arg(text):
    """``"PRODUCT=DIR"`` -> ``(product, Path(DIR))``; ``ValueError`` if bad."""
    product, sep, directory = text.partition("=")
    product = product.strip()
    directory = directory.strip()
    if not sep or not product or not directory:
        raise ValueError(f"expected PRODUCT=DIR, got {text!r}")
    if not PRODUCT_RE.match(product):
        raise ValueError(
            f"product name {product!r} must match {PRODUCT_RE.pattern} -- it "
            f"becomes the directory catalogs/<product>/ in the release")
    return product, Path(directory)


def sha256_file(path, chunk=1 << 20):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def _safe_relpath(name):
    """``True`` for a relative path that stays inside the candidate."""
    path = Path(name)
    return (name and not path.is_absolute() and ".." not in path.parts
            and "\\" not in name)


def parse_sha256sums(path):
    """``{relative name: lowercase hex digest}`` from ``sha256sum`` output.

    Raises ``ExternalCatalogGateError`` on a malformed line, an unsafe path
    or a name listed twice -- a checksum list that cannot be read exactly is
    not one a downloader can use to check what they got.
    """
    sums = {}
    problems = []
    for lineno, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line.strip():
            continue
        match = _SUMS_LINE_RE.match(line)
        if not match:
            problems.append(f"{path.name} line {lineno} is not "
                            f"'<sha256>  <name>': {line!r}")
            continue
        name = match.group("name")
        if name.startswith("./"):
            name = name[2:]
        if not _safe_relpath(name):
            problems.append(f"{path.name} line {lineno}: {name!r} is not a "
                            f"relative path inside the candidate")
        elif name in sums:
            problems.append(f"{path.name} lists {name!r} twice")
        else:
            sums[name] = match.group("digest").lower()
    if problems:
        raise ExternalCatalogGateError("; ".join(problems))
    return sums


def dirty_strings(obj, where=""):
    """``["<key path>=<value>", ...]`` for every string in ``obj`` (nested
    dicts/lists) that contains ``-dirty``.  Keys are checked too."""
    found = []
    if isinstance(obj, dict):
        for key, value in obj.items():
            path = f"{where}.{key}" if where else str(key)
            if isinstance(key, str) and DIRTY_MARK in key:
                found.append(f"{path} (key)")
            found.extend(dirty_strings(value, path))
    elif isinstance(obj, (list, tuple)):
        for index, value in enumerate(obj):
            found.extend(dirty_strings(value, f"{where}[{index}]"))
    elif isinstance(obj, str) and DIRTY_MARK in obj:
        found.append(f"{where}={obj!r}")
    return found


def fits_dirty_cards(path):
    """``(dirty, problem)``: header cards of every HDU in a FITS file whose
    string value contains ``-dirty``, or why the headers could not be read."""
    from astropy.io import fits
    dirty = []
    try:
        with fits.open(path, memmap=True, lazy_load_hdus=False) as hdul:
            for index, hdu in enumerate(hdul):
                for card in hdu.header.cards:
                    value = card.value
                    if isinstance(value, str) and DIRTY_MARK in value:
                        dirty.append(f"HDU {index} {card.keyword}={value!r}")
    except (OSError, ValueError) as err:
        return [], f"FITS headers unreadable ({err})"
    return dirty, None


def check_code_entry(role, entry):
    """Problems with one ``code.<role>`` record (empty list if it is fine)."""
    if not isinstance(entry, dict):
        return [f"code.{role} is missing (needs a tag and a full sha)"]
    problems = []
    tag = entry.get("tag")
    sha = entry.get("sha")
    if not isinstance(tag, str) or not tag.strip():
        problems.append(f"code.{role}.tag is missing")
    elif DESCRIBE_RE.search(tag.replace(DIRTY_MARK, "")):
        problems.append(f"code.{role}.tag {tag!r} is a `git describe` string "
                        f"for a commit past a tag, not a tag")
    if not isinstance(sha, str) or not FULL_SHA_RE.match(sha):
        problems.append(f"code.{role}.sha {sha!r} is not a full 40-hex commit "
                        f"sha")
    return problems


def check_astrometry_declaration(astrometry):
    """Problems with the frame/epoch declaration (checklist item 1b)."""
    if not isinstance(astrometry, dict):
        return ["no 'astrometry' declaration (reference_frame, epoch, "
                "pm_propagated) -- checklist item 1b"]
    problems = []
    frame = astrometry.get("reference_frame")
    if not isinstance(frame, str) or not frame.strip():
        problems.append("astrometry.reference_frame is missing")
    epoch = astrometry.get("epoch")
    if isinstance(epoch, bool) or not (
            isinstance(epoch, (int, float))
            or (isinstance(epoch, str) and epoch.strip())):
        problems.append("astrometry.epoch is missing")
    elif isinstance(epoch, float) and not math.isfinite(epoch):
        problems.append(f"astrometry.epoch is {epoch!r}, not an epoch")
    if not isinstance(astrometry.get("pm_propagated"), bool):
        problems.append("astrometry.pm_propagated is missing (true/false: "
                        "were positions propagated by proper motion?)")
    return problems


def _code_key(code):
    return tuple((role, (code.get(role) or {}).get("tag"),
                  (code.get(role) or {}).get("sha"))
                 for role in REQUIRED_CODE_ROLES)


def _read_json(path, problems, label):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError) as err:
        problems.append(f"{label} is unreadable ({err})")
        return None


def check_candidate(candidate_dir, product, field=None):
    """Validate an external catalog candidate; return its summary.

    Reads every file once to verify ``SHA256SUMS``, and nothing is written.
    Raises :class:`ExternalCatalogGateError` naming every problem found.

    The summary is what the stager records::

        {"product", "candidate", "candidate_dir", "date", "tag", "kind",
         "description", "release_note",
         "files": [{"name", "role", "sha256", "size_bytes"}, ...],
         "catalogs": {name: {"code": {...}, "astrometry": {...}}},
         "code": {role: {...}}}     # the shared tool/runner records
    """
    candidate_dir = Path(candidate_dir)
    problems = []

    if not PRODUCT_RE.match(product or ""):
        problems.append(f"product name {product!r} must match "
                        f"{PRODUCT_RE.pattern}")
    if not candidate_dir.is_dir():
        raise ExternalCatalogGateError(
            f"{candidate_dir} is not a directory")
    name_match = CANDIDATE_NAME_RE.match(candidate_dir.name)
    if not name_match:
        problems.append(f"directory name {candidate_dir.name!r} is not "
                        f"<YYYY-MM-DD>_<tag>_<kind>")
    else:
        try:
            datetime.date.fromisoformat(name_match.group("date"))
        except ValueError:
            problems.append(f"directory name {candidate_dir.name!r}: "
                            f"{name_match.group('date')!r} is not a date")
    if DIRTY_MARK in candidate_dir.name:
        problems.append(f"directory name {candidate_dir.name!r} contains "
                        f"'{DIRTY_MARK}'")

    manifest_path = candidate_dir / CANDIDATE_MANIFEST
    manifest = None
    parsed = {}                 # relative name -> parsed JSON (None: unreadable)
    if not manifest_path.is_file():
        problems.append(f"no {CANDIDATE_MANIFEST}")
    else:
        manifest = _read_json(manifest_path, problems, CANDIDATE_MANIFEST)
        parsed[CANDIDATE_MANIFEST] = manifest
        if manifest is not None and not isinstance(manifest, dict):
            problems.append(f"{CANDIDATE_MANIFEST} is not a JSON object")
            manifest = None

    catalogs = []
    description = release_note = None
    if manifest is not None:
        if manifest.get("product") != product:
            problems.append(f"{CANDIDATE_MANIFEST} 'product' is "
                            f"{manifest.get('product')!r}, staging as "
                            f"{product!r}")
        if field is not None and "field" in manifest \
                and manifest["field"] != field:
            problems.append(f"{CANDIDATE_MANIFEST} 'field' is "
                            f"{manifest['field']!r}, staging into {field!r}")
        if "candidate" in manifest \
                and manifest["candidate"] != candidate_dir.name:
            problems.append(f"{CANDIDATE_MANIFEST} 'candidate' is "
                            f"{manifest['candidate']!r}, directory is "
                            f"{candidate_dir.name!r}")
        raw = manifest.get("catalogs")
        if not isinstance(raw, list) or not raw \
                or not all(isinstance(c, str) for c in raw):
            problems.append(f"{CANDIDATE_MANIFEST} 'catalogs' must be a "
                            f"non-empty list of file names")
        else:
            for cat in raw:
                if not _safe_relpath(cat):
                    problems.append(f"catalog {cat!r} is not a relative path "
                                    f"inside the candidate")
                elif cat.endswith(PROV_SUFFIX) or cat in (CANDIDATE_MANIFEST,
                                                          CANDIDATE_SUMS):
                    problems.append(f"{cat!r} cannot be a catalog")
                else:
                    catalogs.append(cat)
            if len(set(catalogs)) != len(catalogs):
                problems.append(f"{CANDIDATE_MANIFEST} 'catalogs' lists a "
                                f"file twice")
        description = manifest.get("description")
        release_note = manifest.get("release_note")
        if release_note is not None and (
                not isinstance(release_note, str)
                or not _safe_relpath(release_note)
                or not (candidate_dir / release_note).is_file()):
            problems.append(f"release_note {release_note!r} is not a file in "
                            f"the candidate")

    # ---- SHA256SUMS: every file listed, every listing present and verified
    sums_path = candidate_dir / CANDIDATE_SUMS
    sums = {}
    sums_digest = None
    if not sums_path.is_file():
        problems.append(f"no {CANDIDATE_SUMS}")
    else:
        # the stager re-hashes its copy of SHA256SUMS against this
        sums_digest = sha256_file(sums_path)
        try:
            sums = parse_sha256sums(sums_path)
        except ExternalCatalogGateError as err:
            problems.append(str(err))
    on_disk = sorted(p.relative_to(candidate_dir).as_posix()
                     for p in candidate_dir.rglob("*")
                     if p.is_file() and p != sums_path)
    files = []
    if sums_path.is_file():
        unlisted = [n for n in on_disk if n not in sums]
        if unlisted:
            problems.append(f"{len(unlisted)} file(s) not in {CANDIDATE_SUMS} "
                            f"(would ship unverified): {unlisted}")
        missing = sorted(set(sums) - set(on_disk))
        if missing:
            problems.append(f"{CANDIDATE_SUMS} lists file(s) not in the "
                            f"candidate: {missing}")
        for rel in on_disk:
            if rel not in sums:
                continue
            path = candidate_dir / rel
            actual = sha256_file(path)
            if actual != sums[rel]:
                problems.append(f"{rel}: sha256 {actual} does not match "
                                f"{CANDIDATE_SUMS} ({sums[rel]})")
            files.append({"name": rel, "sha256": actual,
                          "size_bytes": path.stat().st_size})

    # ---- per-catalog provenance
    prov_names = {f"{cat}{PROV_SUFFIX}" for cat in catalogs}
    per_catalog = {}
    for cat in catalogs:
        if not (candidate_dir / cat).is_file():
            problems.append(f"catalog {cat!r} is not in the candidate")
            continue
        prov_path = candidate_dir / f"{cat}{PROV_SUFFIX}"
        if not prov_path.is_file():
            problems.append(f"catalog {cat!r} has no {cat}{PROV_SUFFIX}")
            continue
        prov = _read_json(prov_path, problems, f"{cat}{PROV_SUFFIX}")
        parsed[f"{cat}{PROV_SUFFIX}"] = prov
        if not isinstance(prov, dict):
            if prov is not None:
                problems.append(f"{cat}{PROV_SUFFIX} is not a JSON object")
            continue
        code = prov.get("code")
        if not isinstance(code, dict):
            problems.append(f"{cat}{PROV_SUFFIX}: no 'code' record (tool and "
                            f"runner tag+sha)")
            code = {}
        for role in REQUIRED_CODE_ROLES:
            problems.extend(f"{cat}{PROV_SUFFIX}: {p}"
                            for p in check_code_entry(role, code.get(role)))
        for role, entry in code.items():
            if role not in REQUIRED_CODE_ROLES and isinstance(entry, dict):
                problems.extend(f"{cat}{PROV_SUFFIX}: {p}"
                                for p in check_code_entry(role, entry))
        problems.extend(f"{cat}{PROV_SUFFIX}: {p}" for p in
                        check_astrometry_declaration(prov.get("astrometry")))
        per_catalog[cat] = {"code": code, "astrometry": prov.get("astrometry")}

    # ---- one build per candidate, and the directory names that build
    keys = {_code_key(v["code"]) for v in per_catalog.values()}
    if len(keys) > 1:
        problems.append("the catalogs record different tool/runner tag+sha: "
                        + "; ".join(f"{cat}: {_code_key(v['code'])}"
                                    for cat, v in sorted(per_catalog.items())))
    shared_code = {}
    if per_catalog:
        first = next(iter(per_catalog.values()))["code"]
        shared_code = {role: first.get(role) for role in REQUIRED_CODE_ROLES}
        tool_tag = (first.get("tool") or {}).get("tag")
        if name_match and isinstance(tool_tag, str) \
                and name_match.group("tag") != tool_tag:
            problems.append(f"directory tag {name_match.group('tag')!r} is "
                            f"not the tool tag recorded in the provenance "
                            f"({tool_tag!r})")

    # ---- '-dirty' anywhere it was recorded
    for rel in on_disk:
        path = candidate_dir / rel
        if rel.lower().endswith(".json"):
            if rel not in parsed:      # not already read (and reported) above
                parsed[rel] = _read_json(path, problems, rel)
            if parsed[rel] is not None:
                problems.extend(f"{rel}: '{DIRTY_MARK}' recorded at {d}"
                                for d in dirty_strings(parsed[rel]))
        elif rel.lower().endswith((".fits", ".fits.gz", ".fits.fz", ".fit",
                                   ".fts")):
            dirty, problem = fits_dirty_cards(path)
            if problem:
                problems.append(f"{rel}: {problem}")
            problems.extend(f"{rel}: '{DIRTY_MARK}' recorded in {d}"
                            for d in dirty)

    if problems:
        raise ExternalCatalogGateError(
            f"{candidate_dir}: {len(problems)} problem(s) -- REFUSING to "
            f"stage '{product}':\n  " + "\n  ".join(problems))

    for entry in files:
        entry["role"] = (EXTERNAL_CATALOG_KIND if entry["name"] in catalogs
                         else EXTERNAL_PROVENANCE_KIND
                         if entry["name"] in prov_names
                         else EXTERNAL_SUPPORT_KIND)
    return {
        "product": product,
        "candidate": candidate_dir.name,
        "candidate_dir": str(candidate_dir.resolve()),
        "date": name_match.group("date"),
        "tag": name_match.group("tag"),
        "kind": name_match.group("kind"),
        "description": description,
        "release_note": release_note,
        "files": files,
        "sums_sha256": sums_digest,
        "catalogs": per_catalog,
        "code": shared_code,
    }

