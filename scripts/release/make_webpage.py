#!/usr/bin/env python
"""
Generate the static distribution website for staged JWST-GC release fields.

Reads each field's ``MANIFEST.json`` (written by stage_release.py) and emits a
self-contained site:

    <out>/index.html            field grid with preview thumbnails
    <out>/<field>.html          per-field page: preview + image/catalog tables
                                with Globus download links, sizes, checksums
    <out>/assets/<field>.jpg    field preview (copied from the release preview/)

Links point at the Globus HTTPS URLs recorded in each MANIFEST.  Deploy with
``scripts/release/deploy_site.sh`` -- NOT a hand-written rsync.  ``htdocs/jwst-gc``
also holds the pipeline monitor in ``monitor/``, which is not in <out>, so an
rsync carrying --delete removes it (as happened 2026-08-06); the script protects
that tree and verifies it is still there afterwards.
"""
import argparse
import collections
import hashlib
import html
import json
import os
import re
import shutil
import sys
import urllib.parse
from pathlib import Path

import curated_images
import field_overview
import hips_index
import release_freshness
import make_preview_rgb
import preview_plan
import release_visibility
from stage_release import FIELDS, field_release_dir, release_version_key
import astrometry_provenance
from jwst_gc_pipeline.aladin_controls import aladin_controls_js
from jwst_gc_pipeline.aladin_loader import aladin_fallback_chain_html

# Display label per group folder (None = Galactic Center, the default survey).
GROUP_LABEL = {
    None: "JWST Galactic Center survey",
    "galactic_plane": "JWST Galactic Plane fields",
    "globular_clusters": "JWST Globular Clusters",
}
GROUP_TITLE = {
    None: "Galactic Center",
    "galactic_plane": "Galactic Plane",
    "globular_clusters": "Globular Clusters",
}

GLOBUS_APP = "https://app.globus.org/file-manager"
GLOBUS_COLLECTION_ID = "d9873d5e-0fbd-4980-aedf-4ca56f65a045"

# Standalone token helper served from the site for scripted wget/curl downloads.
TOKEN_HELPER = '''#!/usr/bin/env python
"""Mint a Globus HTTPS bearer token for the JWST root collection so you can
download release files with wget/curl.

  pip install globus-sdk      # once
  python get_globus_token.py  # opens an ORCID/Globus login in your browser

Then:
  TOKEN=<paste the printed token>
  wget --header="Authorization: Bearer $TOKEN" -i sgrb2_files.txt
The token lasts ~48 h; re-run to get a fresh one.
"""
import globus_sdk

CLIENT_ID = "3b1925c0-a87b-452b-a492-2c9921d3bd14"   # Globus tutorial native client
COLLECTION = "d9873d5e-0fbd-4980-aedf-4ca56f65a045"  # JWST root

scope = f"https://auth.globus.org/scopes/{COLLECTION}/https"
client = globus_sdk.NativeAppAuthClient(CLIENT_ID)
client.oauth2_start_flow(requested_scopes=scope, refresh_tokens=False)
print("\\n1. Open this URL in a browser and log in (ORCID works):\\n")
print("   " + client.oauth2_get_authorize_url() + "\\n")
code = input("2. Paste the authorization code here: ").strip()
tokens = client.oauth2_exchange_code_for_tokens(code)
token = tokens.by_resource_server[COLLECTION]["access_token"]
print("\\nBearer token (valid ~48h):\\n")
print(token)
'''

FILTER_WAVELENGTH = {  # micron, for ordering/labels
    "F115W": 1.15, "F150W": 1.50, "F162M": 1.62, "F182M": 1.82, "F187N": 1.87,
    "F200W": 2.00, "F210M": 2.10, "F212N": 2.12, "F277W": 2.77, "F300M": 3.00,
    "F323N": 3.23, "F356W": 3.56, "F360M": 3.60, "F405N": 4.05, "F410M": 4.10,
    "F444W": 4.44, "F466N": 4.66, "F470N": 4.70, "F480M": 4.80,
    # MIRI
    "F560W": 5.6, "F770W": 7.7, "F1000W": 10.0, "F1130W": 11.3, "F1280W": 12.8,
    "F1500W": 15.0, "F1800W": 18.0, "F2100W": 21.0, "F2550W": 25.5,
}

CSS = """
:root { --bg:#0d1117; --panel:#161b22; --fg:#e6edf3; --muted:#8b949e;
        --accent:#58a6ff; --border:#30363d; }
* { box-sizing:border-box; }
body { background:var(--bg); color:var(--fg); margin:0;
       font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;
       line-height:1.5; }
a { color:var(--accent); text-decoration:none; }
a:hover { text-decoration:underline; }
header, main, footer { max-width:1100px; margin:0 auto; padding:1.5rem; }
header { border-bottom:1px solid var(--border); }
h1 { margin:0 0 .3rem; font-size:1.7rem; }
h2 { border-bottom:1px solid var(--border); padding-bottom:.3rem; margin-top:2rem; }
.muted { color:var(--muted); font-size:.9rem; }
.grid { display:grid; grid-template-columns:repeat(auto-fill,minmax(320px,1fr));
        gap:1rem; }
.card { background:var(--panel); border:1px solid var(--border); border-radius:8px;
        overflow:hidden; }
/* fixed thumbnail aspect so the grid stays aligned whatever shape the field
   is -- `contain` letterboxes (against the black background) rather than
   cropping, because a portrait field's cluster is not necessarily centered. */
.card img { width:100%; display:block; background:#000;
            aspect-ratio:2/1; object-fit:contain; }
.card .body { padding:.8rem 1rem; }
.preview { width:100%; border:1px solid var(--border); border-radius:8px;
           margin:1rem 0; background:#000; }
.previews { display:grid; grid-template-columns:repeat(auto-fit,minmax(340px,1fr));
            gap:1rem; margin:1rem 0; }
.previews figure { margin:0; }
.previews .preview { margin:0 0 .35rem; }
table { width:100%; border-collapse:collapse; font-size:.9rem; margin:.5rem 0 1.5rem; }
th, td { text-align:left; padding:.4rem .6rem; border-bottom:1px solid var(--border); }
th { color:var(--muted); font-weight:600; }
td.size { white-space:nowrap; color:var(--muted); }
code { background:#0b0f14; padding:.1rem .35rem; border-radius:4px; font-size:.82em; }
.tag { display:inline-block; background:#1f2937; color:var(--accent);
       border:1px solid var(--border); border-radius:999px; padding:.05rem .55rem;
       font-size:.78rem; }
.checksum { font-family:monospace; color:var(--muted); font-size:.78rem; }
.warn { background:#2b2011; border:1px solid #7c5e10; border-radius:8px;
        padding:.7rem 1rem; font-size:.9rem; }
.bulk { background:var(--panel); border:1px solid var(--border); border-radius:8px;
        padding:1rem 1.2rem; margin:1rem 0; }
.btn { display:inline-block; background:var(--accent); color:#0d1117;
       font-weight:600; padding:.5rem 1rem; border-radius:6px; margin:.3rem .5rem .3rem 0; }
.btn:hover { text-decoration:none; filter:brightness(1.1); }
.btn.secondary { background:#21262d; color:var(--fg); border:1px solid var(--border); }
.btn.small { padding:.25rem .7rem; font-size:.82rem; font-weight:500; }
/* The URL list beside a bundle button is the same action for a different
   tool, so it reads as a sibling rather than a second primary call. */
.btn.ghost { background:transparent; color:var(--accent);
             border:1px solid var(--accent); }
/* Per-exposure link lists. A field ships up to ~700 frames, so the individual
   links are collapsed by default and wrap into columns when opened -- the row
   above them (count, size, bundle button) is what most readers need. */
details.frames { margin:.2rem 0 0; }
details.frames summary { cursor:pointer; color:var(--muted); font-size:.85rem; }
details.frames .names { columns:3 21rem; column-gap:1.5rem; margin:.5rem 0 0;
                        font-size:.78rem; line-height:1.55; }
details.frames .names a { display:block; overflow-wrap:anywhere; }
"""

KIND_LABEL = {
    "science": "Science mosaic",
    "residual": "PSF residual",
    "model": "PSF model",
    "catalog_full": "Merged catalog (full)",
    "catalog_qualcut": "Merged catalog (quality-cut)",
    "seed": "Seed source list",
    "catalog_per_filter_vetted": "Per-filter vetted",
    "detector_frame": "Detector-frame exposure",
    # gc-treasury's all-tile joint NIRCam catalog (`stage_release.py
    # --joint-catalog`) -- its own product, not a per-field cross-band merge,
    # so it carries its own kinds rather than reusing catalog_full/_qualcut.
    "catalog_joint": "Joint catalog (all-tile)",
    "catalog_joint_provenance": "Joint catalog provenance",
    "catalog_tile": "Per-tile merged catalog",
    # External-tool products (`stage_release.py --external-catalog`): the
    # row also names the product, since several can ship side by side.
    "catalog_external": "External catalog",
    "catalog_external_provenance": "External catalog provenance",
    "catalog_external_support": "External catalog support file",
}

#: Kinds that count as "the field-wide catalog has been built" for the
#: preliminary-release banner below.  `catalog_full` is the normal per-field
#: cross-band merge; `catalog_joint` is gc-treasury's all-tile equivalent --
#: there is no per-field merge for it to be a subset of, so treating its
#: absence as "preliminary" would tell a reader the all-tile catalog
#: shipped beside it is not there.  `catalog_external` (an external tool's
#: table, `stage_release.py --external-catalog`) is the same case: the
#: banner's "only the per-filter vetted catalogs are provided" would be false.
FULL_CATALOG_KINDS = {"catalog_full", "catalog_joint", "catalog_external"}

#: Manifest category of a detector-frame exposure (see `exposure_bundle`).
#: Named here rather than imported so the page generator keeps working against
#: an older manifest that predates the exposure staging.
EXPOSURE_CATEGORY = "exposure"


def human_size(num_bytes):
    if not num_bytes:
        return "?"
    size = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if size < 1024 or unit == "TB":
            return f"{size:.0f}{unit}" if unit in ("B", "KB") else f"{size:.1f}{unit}"
        size /= 1024


def page_head(title):
    return (f"<!doctype html><html lang=en><head><meta charset=utf-8>"
            f"<meta name=viewport content='width=device-width,initial-scale=1'>"
            f"<title>{html.escape(title)}</title>"
            f"<style>{CSS}{field_overview.CSS}</style></head><body>")


def dl(item):
    return f"<a href='{html.escape(item['url'])}'>download</a>"


#: A notice a maintainer adds to a version's directory AFTER it was published
#: -- an erratum, or a correction to what the README says (v1.9 gc-treasury:
#: exposures rewritten in place after release, issue #1399).  It is not in
#: ``MANIFEST.json``, which stays the record of what was released, so the page
#: looks for it on disk.  Only top-level files count.
NOTICE_GLOB = "NOTICE*.md"


def release_notices(release_dir, manifest):
    """``(title, summary, url)`` for each top-level ``NOTICE*.md`` of a release.

    ``title`` is the first ``# `` heading (the file name if there is none);
    ``summary`` is the first paragraph after it, with markdown emphasis and
    code marks removed; ``url`` is the file's Globus HTTPS URL, or None when
    the MANIFEST records no HTTPS base.  Sorted by file name.
    """
    if release_dir is None:
        return []
    base = (manifest.get("globus_https_base") or "").rstrip("/")
    rpath = (manifest.get("release_path") or "").strip("/")
    notices = []
    for path in sorted(Path(release_dir).glob(NOTICE_GLOB)):
        if not path.is_file():
            continue
        lines = path.read_text().splitlines()
        title, start = path.name, 0
        for i, line in enumerate(lines):
            if line.startswith("# "):
                title, start = line[2:].strip(), i + 1
                break
        para = []
        for line in lines[start:]:
            if not line.strip():
                if para:
                    break
                continue
            if line.startswith("#"):
                if para:
                    break
                continue
            para.append(line.strip())
        summary = re.sub(r"[*`]", "", " ".join(para)).strip()
        url = (f"{base}/{rpath}/{urllib.parse.quote(path.name)}"
               if base and rpath else None)
        notices.append((title, summary, url))
    return notices


def _notice_banners(notices):
    out = []
    for title, summary, url in notices:
        link = (f" <a href='{html.escape(url)}'>Read the notice</a>."
                if url else "")
        out.append(f"<p class=warn><b>{html.escape(title)}.</b> "
                   f"{html.escape(summary)}{link}</p>")
    return out


def _version_dropdown(field, active_version, all_versions):
    """A <select> to switch this region's page between release versions.
    Latest -> <field>.html; older -> <field>.<version>.html (static, no server)."""
    if not all_versions or len(all_versions) < 2:
        return ""
    opts = []
    latest = all_versions[0]
    for v in all_versions:
        href = f"{field}.html" if v == latest else f"{field}.{v}.html"
        sel = " selected" if v == active_version else ""
        label = html.escape(v) + (" (latest)" if v == latest else "")
        opts.append(f"<option value='{html.escape(href)}'{sel}>{label}</option>")
    return ("<label class=muted style='margin-left:1em'>version "
            "<select onchange='if(this.value)location=this.value'>"
            + "".join(opts) + "</select></label>")


def _preview_caption(stem, field):
    """'R=F444W, G=F410M, B=F405N' (and the pointing) from a preview filename.

    Filenames are ``<field>[_<obs>]_rgb_<R>_<G>_<B>``; a two-filter preview
    writes ``mean`` for green, which is what it actually is.
    """
    head, _, bands = stem.partition("_rgb_")
    parts = bands.split("_")
    obs = head[len(field) + 1:] if head.startswith(field + "_") else ""
    label = ""
    if len(parts) == 3:
        r, g, b = (p.upper() for p in parts)
        label = (f"R={r}, G=mean({r},{b}), B={b}" if g == "MEAN"
                 else f"R={r}, G={g}, B={b}")
    return (f"{obs.upper()} - " if obs else "") + (label or stem)


def _avm_read(xmp, field):
    """The ``<rdf:li>`` values of one AVM bag as floats, or ``None``."""
    block = re.search(r'<avm:' + field + r'>(.*?)</avm:' + field + r'>', xmp, re.S)
    if not block:
        return None
    items = re.findall(r'<rdf:li>(.*?)</rdf:li>', block.group(1), re.S)
    try:
        return [float(v) for v in items] or None
    except ValueError:
        return None


def _avm_bag(xmp, field, values):
    """Rewrite one ``<avm:Field>``'s ``<rdf:li>`` values in place.

    Returns ``xmp`` unchanged when the field is absent, and rewrites however
    many items the bag holds -- ``Spatial.Scale`` has two, ``Spatial.CDMatrix``
    four.  The first version hard-coded two, which silently left a CDMatrix
    untouched while the rest of the record was rescaled.
    """
    block = re.search(r'(<avm:' + field + r'>)(.*?)(</avm:' + field + r'>)',
                      xmp, re.S)
    if block is None:
        return xmp
    inner, index = block.group(2), [0]

    def _sub(match):
        i = index[0]
        index[0] += 1
        if i >= len(values):
            return match.group(0)
        return match.group(1) + f"{values[i]:.16f}" + match.group(3)

    rewritten = re.sub(r'(<rdf:li>)(.*?)(</rdf:li>)', _sub, inner, flags=re.S)
    return xmp[:block.start()] + block.group(1) + rewritten + block.group(3) \
        + xmp[block.end():]


def _avm_for_resize(xmp, orig_size, new_size):
    """The source AVM, corrected for a resize -- or ``None`` if it cannot be.

    Carrying the AVM through UNCHANGED would be worse than dropping it: these
    renders are 8-12k px wide and the web copy is 2200, so the original
    ``Spatial.Scale`` and ``Spatial.ReferencePixel`` describe a grid ~5x larger
    than the pixels they would be attached to.  A viewer that trusts AVM would
    put every source in the wrong place, on a release whose stated purpose is
    being evidence the astrometry is right.  Silence is better than a confident
    wrong answer; a corrected answer is better than both.

    ``Spatial.FITSheader`` is DROPPED rather than corrected.  It is a full FITS
    header for the original grid (CRPIX/CD of an 11796x8219 image), it is
    redundant with the AVM keywords beside it, and rewriting a FITS header with
    regexes to keep a nice-to-have is not a trade worth making.
    """
    if not xmp:
        return None
    if isinstance(xmp, bytes):
        xmp = xmp.decode("utf-8", "replace")
    if tuple(orig_size) == tuple(new_size):
        return xmp.encode("utf-8")
    # PER AXIS, from the size actually written.  One factor for both is wrong
    # whenever `round()` lands differently on the two axes, which it does for
    # every portrait render here: the limiting axis hits 2200 exactly and the
    # other is rounded, so the true x and y factors differ.  Measured on the
    # five portrait renders that exposed it, using a single factor left the
    # angular extent off by 6e-5 to 5e-4 -- tens of mas on these fields.
    sx = new_size[0] / orig_size[0]
    sy = new_size[1] / orig_size[1]
    refpix = _avm_read(xmp, r'Spatial\.ReferencePixel')
    # The pixel scale is given EITHER as Spatial.Scale (+ Spatial.Rotation) OR
    # as a Spatial.CDMatrix; both are legal AVM and this set uses both.  Only
    # Scale was handled at first, so 8 of the 32 curated renders -- every
    # gc2211 pointing, brick MIRI, sgrb2 MIRI, both sgrc -- fell to the
    # `return None` and were published with their astrometry dropped.
    pxscale = _avm_read(xmp, r'Spatial\.Scale')
    cdmatrix = _avm_read(xmp, r'Spatial\.CDMatrix')
    if cdmatrix is not None and len(cdmatrix) != 4:
        return None          # a 3-element CD is not something to guess at
    if not refpix or len(refpix) < 2 or not (pxscale or cdmatrix):
        return None                      # not a shape we can correct
    out = _avm_bag(xmp, r'Spatial\.ReferenceDimension',
                   [float(new_size[0]), float(new_size[1])])
    # (p - 0.5)*s + 0.5, not p*s.  AVM's ReferencePixel is 1-based like FITS
    # CRPIX, and a resize maps pixel CENTRES -- verified against PIL directly:
    # for a ramp downscaled 4x, mean|v - ((x+0.5)/s - 0.5)| = 0.003 against
    # mean|v - x/s| = 1.50.  The naive form is what pyavm's own
    # `to_wcs(target_shape=)` does (`crpix *= scale`), and it puts the reference
    # pixel up to half a source pixel out: measured across these renders, the
    # published position moved by up to 155 mas against the source AVM.
    out = _avm_bag(out, r'Spatial\.ReferencePixel',
                   [(refpix[0] - 0.5) * sx + 0.5,
                    (refpix[1] - 0.5) * sy + 0.5])
    # deg/px grows as the image shrinks; the CD matrix is the same statement in
    # matrix form, so every element scales the same way.  Rotation, projection,
    # reference value and quality are all resize-invariant and left alone.
    if pxscale:
        out = _avm_bag(out, r'Spatial\.Scale', [pxscale[0] / sx, pxscale[1] / sy])
    if cdmatrix:
        # CD maps (dx, dy) -> (dxi, deta): the first and third elements multiply
        # dx, the second and fourth multiply dy.
        out = _avm_bag(out, r'Spatial\.CDMatrix',
                       [cdmatrix[0] / sx, cdmatrix[1] / sy,
                        cdmatrix[2] / sx, cdmatrix[3] / sy])
    out = re.sub(r'<avm:Spatial\.FITSheader>.*?</avm:Spatial\.FITSheader>', '',
                 out, flags=re.S)
    return out.encode("utf-8")


def _needs_avm_refresh(src, dest, max_px=2200):
    """Would re-encoding write astrometry the published copy does not have?

    Correctness-aware, not presence-aware.  Asking only "does it have SOME
    XMP?" leaves a JPEG written by an older, wrong correction in place for
    ever, because it is newer than its source and does carry an AVM: a copy
    holding the pre-`(p-0.5)*s+0.5` reference pixel is 0.4 px -- up to 144 mas
    -- out and would never be repaired.  So compare against what this code
    would write NOW.
    """
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    try:
        with Image.open(src) as img:
            xmp = img.info.get("XML:com.adobe.xmp") or img.info.get("xmp")
            size = img.size
        if not xmp:
            return False                      # nothing to carry
        with Image.open(dest) as img:
            published = img.info.get("xmp") or img.info.get("XML:com.adobe.xmp")
            written_size = img.size
    except (OSError, ValueError):
        return True            # unreadable either side -> rebuild and find out
    if not published:
        return True
    want = _avm_for_resize(xmp, size, written_size)
    if want is None:
        return False           # nothing correct to write; leave it alone
    return _avm_key_fields(want) != _avm_key_fields(published)


def _avm_key_fields(xmp):
    """The numbers a resize changes, for comparing two AVM packets."""
    return tuple(_avm_read(
        xmp.decode("utf-8", "replace") if isinstance(xmp, bytes) else xmp, field)
        for field in (r'Spatial\.ReferenceDimension', r'Spatial\.ReferencePixel',
                      r'Spatial\.Scale', r'Spatial\.CDMatrix'))


def web_jpeg(src, dest, max_px=2200):
    """Web-sized JPEG of a curated PNG, composited onto black (they carry alpha).

    Carries the AVM/XMP astrometry through, rescaled to the size actually
    written (see ``_avm_for_resize``).  Re-encoding used to drop it silently,
    which turned a WCS-carrying render into a flat picture the moment it was
    published -- the one property that made these images evidence rather than
    decoration.

    Skipped when the destination is newer than the source -- these renders are
    13-147 MB and rebuilding them every page build costs minutes for no change.
    """
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    if dest.is_file() and dest.stat().st_mtime >= os.path.getmtime(src):
        # ... but only if it already has everything this function now writes.
        # The mtime skip is what makes a page build affordable, and it silently
        # made the AVM work a no-op wherever a JPEG already existed: the
        # deployment target holds 31 curated JPEGs built before the AVM was
        # carried, every one newer than its source, so a rebuild there would
        # have skipped all 31 and written "avm": "absent" into every provenance
        # record while claiming the astrometry now survives.
        if not _needs_avm_refresh(src, dest):
            return dest
    img = Image.open(src)
    xmp = img.info.get("XML:com.adobe.xmp") or img.info.get("xmp")
    if img.mode in ("RGBA", "LA", "P"):
        img = img.convert("RGBA")
        flat = Image.new("RGB", img.size, (0, 0, 0))
        flat.paste(img, mask=img.split()[-1])
        img = flat
    else:
        img = img.convert("RGB")
    original_size = img.size
    scale = min(1.0, max_px / img.width, max_px / img.height)
    if scale < 1.0:
        img = img.resize((max(1, round(img.width * scale)),
                          max(1, round(img.height * scale))), Image.LANCZOS)
    corrected = _avm_for_resize(xmp, original_size, img.size)
    if corrected:
        img.save(dest, format="JPEG", quality=88, progressive=True, xmp=corrected)
    else:
        img.save(dest, format="JPEG", quality=88, progressive=True)
    return dest


def _sha256(path, chunk=1 << 20):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def curated_provenance(entry, published, sidecar=None):
    """What this published picture is, and what it was made from.

    A staged mosaic reaches the page with a manifest entry, a size, a checksum
    and a source path; a curated render reached it with a filename.  This PR
    makes the curated render the field's PRIMARY image, so it was the least
    accountable thing on the page while being the most prominent -- the same
    argument the superseded-source gate makes about mosaics, pointed at the
    picture instead.

    The record is written beside the asset and collected into
    ``<field>_curated.json``.  Hashing is cached on ``(size, mtime)`` in the
    sidecar: these are 13-147 MB PNGs and there are 32 of them, so re-hashing
    every build is ~4.6 GB of reads for an answer that has not changed.
    """
    src = entry["file"]
    stat = os.stat(src)
    record = None
    if sidecar is not None and sidecar.is_file():
        try:
            cached = json.loads(sidecar.read_text())
            if (cached.get("source_bytes") == stat.st_size
                    and cached.get("source_mtime") == int(stat.st_mtime)):
                record = cached
        except (OSError, ValueError):
            record = None
    if record is None:
        record = {
            "stem": entry["stem"],
            # basename + parent only: the absolute path is a host detail and
            # this record is served publicly.
            "source": os.path.join(os.path.basename(os.path.dirname(src)),
                                   os.path.basename(src)),
            "source_name": os.path.basename(src),
            "source_bytes": stat.st_size,
            "source_mtime": int(stat.st_mtime),
            "source_sha256": _sha256(src),
        }
    record.update({
        "label": entry.get("label"),
        "pointing": entry.get("pointing"),
        "instrument": entry.get("instrument"),
        "published": os.path.basename(str(published)),
        "published_sha256": _sha256(published),
        "published_bytes": os.path.getsize(published),
        "avm": _published_avm_state(published),
    })
    if sidecar is not None:
        sidecar.write_text(json.dumps(record, indent=1, sort_keys=True))
    return record


def _published_avm_state(published):
    """``carried`` / ``absent`` -- read back off the file that was WRITTEN.

    Read back rather than inferred from what the writer intended: the whole
    defect was that re-encoding dropped the AVM while every line of code still
    said it was there.
    """
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    try:
        with Image.open(published) as img:
            has = bool(img.info.get("xmp") or img.info.get("XML:com.adobe.xmp"))
    except (OSError, ValueError):
        return "unknown"
    return "carried" if has else "absent"


def curated_withholding_inputs(manifest):
    """``(withheld_obs, withheld_bands, known_obs)`` for the curated rule.

    QUARANTINED only, not every superseded state.  A curated render is an
    independent product with no recorded link to a particular build of the
    mosaic, so "the source was rebuilt in place" says nothing about the picture
    -- but "a product of this name was repudiated" condemns everything drawn
    from it, which is the gc2211 o050 case.

    This does NOT spare brick and cloudc, and an earlier version of this
    docstring claimed it did.  That claim rested on brick v1.0 reading 23
    REBUILT / 0 QUARANTINED, which was an artefact of `source_state` reading
    presence before the quarantine twin; corrected, brick is 30 quarantined and
    its two NIRCam renders are withheld.  What the distinction still buys is
    the 5 genuinely-rebuilt entries -- sgrb2's -- not being condemned, and no
    page naming an astrometry repudiation the check cannot see.

    Split out of ``main`` for the reason the rule itself was: which STATES feed
    the rule is as much of a decision as the rule, and inline it could only be
    asserted by reading the source.
    """
    if not manifest:
        return set(), set(), set()
    reasons = release_freshness.superseded_reasons(manifest)
    quarantined = {dest for dest, why in reasons.items()
                   if why == release_freshness.QUARANTINED}
    entries = [f for f in manifest.get("files", [])
               if f.get("dest") in quarantined]
    withheld_obs = set()
    for entry in entries:
        match = re.search(r'[-_](o\d{3})[_.\-]', str(entry.get("src") or ""))
        if match:
            withheld_obs.add(match.group(1).lower())
    withheld_bands = {(e.get("filter") or "").upper() for e in entries
                      if e.get("filter")}
    # Which pointings this field actually HAS.  A curated entry's `pointing` is
    # trusted as an observation only if it looks like one or is one of these --
    # cloudc's MIRI renders carry `pointing='MIRI F770W'`, which is a label.
    known_obs = {(f.get("observation") or "").lower()
                 for f in manifest.get("files", []) if f.get("observation")}
    # No `| withheld_obs`: it can never add anything.  `withheld_obs` is built
    # by the `o\d{3}` search above, so every member already matches
    # OBS_TOKEN_RE and is recognised on shape alone.  The union looked like
    # defence in depth and was unreachable -- deleting it changed no test.
    return withheld_obs, withheld_bands, known_obs


def curated_withheld_reason(entry, withheld_obs=(), withheld_bands=(),
                            known_obs=()):
    """Why this curated render must not be published, or ``None``.

    A pure function on purpose.  This lived inline in ``main()`` and the two
    tests guarding it read the enclosing SOURCE, so `if pointing in
    withheld_obs:` could be replaced with `if False:` and the suite stayed
    green -- which republishes gc2211 o050, the render whose source was
    quarantined a day after it was made, as the field's primary image.  A
    substring assertion is not a case.

    Withhold on the OBSERVATION, not the band.  gc2211 is five observations in
    one field and all five share F200W/F277W, so a band-level test cannot
    express "o050 is repudiated, o049 is fine" -- it withholds o049, the one
    region whose astrometry is actually good (~50 mas, against o050's 5.6").

    A render with no pointing to reason about falls back to the band names in
    its label, and if THAT cannot decide either it is withheld: a curated image
    whose provenance cannot be tied to a live mosaic must not be the field's
    primary image while something on that field is repudiated.
    """
    return withheld_reason(
        pointing=entry.get("pointing"),
        bands=re.findall(r'F\d{3,4}[WMN]', str(entry.get("label") or "").upper()),
        withheld_obs=withheld_obs, withheld_bands=withheld_bands,
        known_obs=known_obs)


#: What an observation token looks like (`o023`, `o001-002`).  A `pointing`
#: that is not one of these is a LABEL, and must not be reasoned about as an
#: observation -- see `withheld_reason`.
OBS_TOKEN_RE = re.compile(r'^o\d{3}(-\d{3})?$')


def withheld_reason(pointing, bands, withheld_obs=(), withheld_bands=(),
                    known_obs=()):
    """The ONE withholding rule, for a curated render or a generated preview.

    Both ask the same question -- may this picture be published, given which
    mosaics the pipeline has repudiated -- and they had two implementations of
    it, one keyed off a registry entry and one off a preview filename.  They
    already disagreed (see ``known_obs``), which is what two copies of a rule do.

    A pointing decides ALONE, but only when it is recognisably an observation.
    That qualification is the fix for a fail-open: cloudc's curated MIRI renders
    carry ``pointing='MIRI F770W'``, which is a label, not an obs token.  It is
    never in ``withheld_obs``, so the obs branch returned "publish" and the band
    fallback never ran -- the render was published unconditionally, even with
    F770W withheld.  A pointing is therefore trusted only when it LOOKS like an
    observation (``OBS_TOKEN_RE``) or is one the manifest actually has
    (``known_obs``); anything else falls through to the bands.

    Recognising the token by shape rather than by membership alone matters: a
    live pointing is usually absent from ``withheld_obs`` by definition, so a
    membership-only test withholds every pointing whose siblings share its
    bands -- which is the exact behaviour this rule exists to avoid.
    """
    withheld_obs = {str(o).lower() for o in (withheld_obs or ())}
    withheld_bands = {str(b).upper() for b in (withheld_bands or ()) if b}
    known_obs = {str(o).lower() for o in (known_obs or ())} | withheld_obs
    pointing = str(pointing or "").lower()
    if pointing and (OBS_TOKEN_RE.match(pointing) or pointing in known_obs):
        # a picture of a live pointing stays live even when a sibling pointing
        # shares every one of its bands -- the case no band rule can express
        if pointing in withheld_obs:
            return (f"observation {pointing}'s mosaic has been superseded "
                    f"since it was rendered")
        return None
    if not (withheld_obs or withheld_bands):
        return None
    bands = {str(b).upper() for b in (bands or ()) if b}
    if not bands or (bands & withheld_bands):
        return (f"cannot tie it to a live mosaic (bands="
                f"{sorted(bands) or 'unknown'}, "
                f"withheld={sorted(withheld_bands)})")
    return None


#: Heading anchors.  Applied to the finished page rather than at each
#: `out.append("<h2>...")` -- there are ~20 of those across three renderers,
#: and a helper each one has to remember to call is a helper half of them will
#: not.  Post-processing the page catches every heading, including the ones
#: added later by someone who never reads this comment.
_HEADING_RE = re.compile(r'<(h[1-6])([^>]*)>(.*?)</\1>', re.S | re.I)
_TAG_RE = re.compile(r'<[^>]+>')
_SLUG_STRIP = re.compile(r'[^a-z0-9]+')


def heading_slug(text):
    """A stable, readable id from heading text.

    Derived from the words rather than from a counter, so a link keeps working
    when a heading moves and breaks when its subject changes -- which is the
    behaviour someone pasting a link into an email wants.
    """
    plain = html.unescape(_TAG_RE.sub(' ', text))
    slug = _SLUG_STRIP.sub('-', plain.lower()).strip('-')
    return slug or 'section'


def anchor_headings(page):
    """Give every heading an ``id``, leaving any it already has alone.

    Duplicates get ``-2``, ``-3``: two headings can legitimately read the same
    (every field page has "Catalogs"), and an id that silently collides sends
    the reader to whichever came first.
    """
    seen = {}

    def add_id(match):
        tag, attrs, inner = match.groups()
        if re.search(r'\bid\s*=', attrs, re.I):
            return match.group(0)
        slug = heading_slug(inner)
        seen[slug] = seen.get(slug, 0) + 1
        if seen[slug] > 1:
            slug = f'{slug}-{seen[slug]}'
        return f'<{tag}{attrs} id="{slug}">{inner}</{tag}>'

    return _HEADING_RE.sub(add_id, page)


def render_field_page(field, manifest, preview_rel, preview_channels=None,
                      all_versions=None, preview_version=None, previews=(),
                      diagrams=(),
                      superseded=(), reasons=None, curated=(),
                      curated_prov=(), preview_from_curated=False,
                      release_dir=None, manifold=None, hips_inventory=None,
                      notices=()):
    # A staged image whose SOURCE has since been quarantined as bad-astrometry
    # must not be presented as this field's astrometry. It is withheld from the
    # page, and the withholding is stated -- the point of the release is to be
    # evidence the astrometry is right, so quietly serving a superseded mosaic
    # is worse than showing nothing. The file itself is untouched.
    superseded = set(superseded or ())
    reasons = dict(reasons or {})

    # A detector-frame exposure carries the same astrometric solution as the
    # mosaic it was drizzled into -- the pipeline's WCS correction is baked into
    # the frame, which is what `resample` then reads. So withholding a mosaic
    # for a superseded solution while still offering its input frames publishes
    # that solution anyway, one level down. `parent_dest` (written by
    # `exposure_bundle.link_parents`) is the tie; an exposure is withheld
    # exactly when its parent mosaic is.
    def _withheld(entry):
        return (entry.get("dest") in superseded
                or (entry.get("parent_dest") or "") in superseded)

    files = [f for f in manifest["files"] if not _withheld(f)]
    withheld = [f for f in manifest["files"] if _withheld(f)]
    # A preview RENDERED FROM a withheld mosaic is the thing a reader actually
    # looks at, so withholding the download row and leaving the picture up
    # publishes the bad astrometry anyway.
    #
    # Withhold on the OBSERVATION where the manifest has one.  Keying on the
    # band alone is wrong for a multi-pointing field: gc2211's five
    # observations all ship F200W/F277W, so superseding o050 dropped EVERY
    # preview -- including ones rendered entirely from o023's live mosaics --
    # while the same page still offered o023's F200W and F277W for download.
    # Both halves of the manifest entry are there; only one was being read.
    withheld_bands = {(f.get("filter") or "").upper() for f in withheld}
    withheld_obs = {(f.get("observation") or "").lower()
                    for f in withheld if f.get("observation")}
    live_obs = {(f.get("observation") or "").lower()
                for f in files if f.get("observation")}

    def _keep_preview(stem):
        # Same rule as the curated renders, through the same function -- see
        # `withheld_reason`.  Only the parsing differs: a curated entry carries
        # its pointing and bands as fields, a preview carries them in its stem.
        head, sep, bands = stem.partition("_rgb_")
        if not sep:
            # Off-convention stem: nothing can be established about what it was
            # rendered from, so there are no bands to tie it with -- which the
            # shared rule already treats as withhold-if-anything-is-withheld.
            bands = ""
        obs = head[len(field) + 1:] if head.startswith(field + "_") else ""
        return withheld_reason(
            pointing=obs, bands=[p for p in bands.split("_") if p],
            withheld_obs=withheld_obs, withheld_bands=withheld_bands,
            known_obs=live_obs) is None

    if withheld_bands or withheld_obs:
        kept = [(rel, stem) for rel, stem in previews if _keep_preview(stem)]
        if len(kept) != len(previews) and not curated:
            # `assets/<field>.jpg` is a byte COPY of previews[0], so dropping
            # that render from the gallery does not stop it being the page's
            # headline image and the index card's thumbnail.  Re-point at a
            # survivor; only an empty survivor list means no picture at all.
            #
            # Skipped when the field has a CURATED image: there `preview_rel` is
            # the curated render, which has already been through its own
            # (observation-keyed) withholding upstream, and re-pointing it at a
            # generated preview would demote the better picture.
            preview_rel = kept[0][0] if kept else None
        previews = kept
    images = [f for f in files if f["category"] == "image"]
    catalogs = [f for f in files if f["category"] == "catalog"]
    filters = sorted({f["filter"] for f in images if f["filter"]},
                     key=lambda x: FILTER_WAVELENGTH.get(x, 99))

    survey = GROUP_LABEL.get(manifest.get("group"), GROUP_LABEL[None])
    out = [page_head(f"{survey} — {field} — {manifest['version']}")]
    out.append("<header>")
    out.append(f"<h1>{html.escape(survey)} — {html.escape(field)}</h1>")
    out.append(f"<div class=muted>Release {html.escape(manifest['version'])} · "
               f"built {html.escape(manifest['built'][:10])} · "
               f"<a href='index.html'>← all fields</a>"
               f"{_version_dropdown(field, manifest['version'], all_versions)}</div>")
    out.append("</header><main>")
    # A post-release notice (`release_notices`) is the first thing on its
    # version's page: it corrects what the rest of the page and the README say.
    out.extend(_notice_banners(notices))
    if withheld:
        # Two states, two sentences.  This notice used to assert -- for every
        # withheld image -- that "the m2 astrometry checkpoint corrected the
        # offsets table and quarantined every mosaic built before it".  That is
        # true only where the pipeline actually renamed the file.  For a source
        # REBUILT in place, all that is known is one `stat` disagreeing with the
        # recorded size; a re-run, a re-chunk or a new stage all look identical,
        # and the rebuilt case is now the majority (52 of 116).  Naming a
        # quarantine that did not happen is a public-facing false statement --
        # it would have appeared on 23 of brick's 31 frozen v1.0 images.
        #
        # Counted over the AUDITED products only.  The freshness audit runs on
        # mosaics, so only a mosaic has an entry in `reasons`; a detector-frame
        # exposure is withheld by association with its parent and has none.
        # Pooling them would put every frame in the `rebuilt` bucket and read
        # "353 withheld as superseded" where one mosaic was withheld and 352
        # frames followed it -- a count that overstates by two orders of
        # magnitude what the audit actually found.
        withheld_products = [f for f in withheld
                             if f.get("category") != EXPOSURE_CATEGORY]
        withheld_frames = [f for f in withheld
                           if f.get("category") == EXPOSURE_CATEGORY]
        quarantined = [f for f in withheld_products
                       if reasons.get(f.get("dest")) == release_freshness.QUARANTINED]
        # MISSING gets its own bucket rather than falling through to `rebuilt`.
        # `rebuilt` asserts "the sources are no longer the files they were
        # copied from", which is an observation about bytes that are THERE; for
        # a source that is gone there are no bytes to have observed, and saying
        # so anyway is the same class of public-facing false statement as
        # naming a quarantine that did not happen.  See #837.
        missing = [f for f in withheld_products
                   if reasons.get(f.get("dest")) == release_freshness.MISSING]
        rebuilt = [f for f in withheld_products
                   if f not in quarantined and f not in missing]

        def _bands(group):
            return html.escape(', '.join(sorted({f.get("filter") or "?"
                                                 for f in group})))
        lines = []
        if quarantined:
            lines.append(
                f"<b>{len(quarantined)} withheld as bad astrometry.</b> The "
                f"pipeline repudiated the mosaics these were staged from -- the "
                f"m2 astrometry checkpoint corrected the offsets table and "
                f"quarantined every mosaic built before it: "
                f"<code>{_bands(quarantined)}</code>.")
        if rebuilt:
            # Deliberately says less.  This bucket is "the bytes on disk are no
            # longer the staged ones", which also covers a reason the caller did
            # not supply, so it must not name a cause of any kind.
            lines.append(
                f"<b>{len(rebuilt)} withheld as superseded.</b> The sources "
                f"these were staged from are no longer the files they were "
                f"copied from -- they have been rebuilt or replaced since, so "
                f"these are the older bytes. Why is not recorded here, and no "
                f"claim is made about their astrometry: "
                f"<code>{_bands(rebuilt)}</code>.")
        if missing:
            # Says the least of the three, and says it plainly.  The only fact
            # available is an absence, and the reason for the absence is not
            # recorded anywhere this page can read -- it may be a deliberate
            # quarantine out of tree (w51's fabricated bands), a move, or a
            # deletion.  What follows from it is the same either way: the
            # staged copy cannot be checked against anything.
            lines.append(
                f"<b>{len(missing)} withheld: source no longer on disk.</b> The "
                f"mosaics these were staged from are not where the release "
                f"recorded them, so the staged copies cannot be re-verified "
                f"against anything. Why they are gone is not recorded here: "
                f"<code>{_bands(missing)}</code>.")
        if withheld_frames:
            lines.append(
                f"The {len(withheld_frames)} detector-frame exposures behind "
                f"those mosaics are withheld with them: the same astrometric "
                f"solution is baked into the frames.")
        if lines:
            out.append(
                "<p style='border:1px solid #b58900;padding:.6rem 1rem;border-radius:6px'>"
                + " ".join(lines)
                + " They will return when the field is re-staged from current"
                  " products.</p>")

    # An instrument withheld at STAGING time is a different thing from a product
    # withheld at page-build time above: those files are in the release and are
    # being held back here; these were never staged, so nothing in `files` or in
    # the tables below can hint at them.  Without this the page shows a field
    # that simply has no MIRI, which is the one reading a partial release must
    # not invite.
    for instrument, why in sorted((manifest.get("withheld_instruments")
                                   or {}).items()):
        out.append(
            f"<p class=warn><b>{html.escape(instrument.upper())} is withheld "
            f"from this release.</b> Those products exist and were reduced, but "
            f"their inter-frame overlap gate {html.escape(str(why))}, so they "
            f"are not shipped here. The instrument(s) below are unaffected: they "
            f"are separate observations, on separate detectors, often from a "
            f"separate program, and that verdict says nothing about them. Do not "
            f"read the absence of these bands as the field not having them.</p>")
    if all_versions and manifest['version'] != all_versions[0]:
        out.append(f"<p class=muted style='border:1px solid #b58900;padding:.5em'>"
                   f"You are viewing an <b>older</b> release ({html.escape(manifest['version'])}). "
                   f"The latest is <a href='{html.escape(field)}.html'>{html.escape(all_versions[0])}</a>.</p>")

    multi = any(f.get("observation") for f in files)

    if curated:
        out.append("<p class=muted>"
                   + html.escape(curated_images.intro(field)
                                 or "Curated color images -- the published "
                                    "renders. Tuned stretches, channels chosen "
                                    "far apart, and each program combined with "
                                    "itself.")
                   + "</p>")
        # Provenance per published render, keyed on the asset filename.  These
        # are the field's PRIMARY images and they are not staged products, so
        # without this they would be the only thing on the page with no source,
        # no checksum and no statement of what survived publication.
        prov_by_asset = {p.get("published"): p for p in (curated_prov or ())}
        out.append("<div class=previews>")
        for rel, cap in curated:
            prov = prov_by_asset.get(os.path.basename(rel))
            note = ""
            if prov:
                avm = ('carries AVM/WCS' if prov.get("avm") == "carried"
                       else 'no AVM/WCS')
                note = (f"<br><span class=checksum>"
                        f"{html.escape(str(prov.get('source_name')))} · "
                        f"sha256 {html.escape(str(prov.get('source_sha256'))[:12])} · "
                        f"{avm}</span>")
            out.append(f"<figure><img class=preview src='{html.escape(rel)}' "
                       f"loading=lazy alt='{html.escape(field)} {html.escape(cap)}'>"
                       f"<figcaption class=muted>{html.escape(cap)}{note}"
                       f"</figcaption></figure>")
        out.append("</div>")
        if curated_prov:
            out.append(f"<p class=muted>Full provenance for these renders: "
                       f"<a href='{html.escape(field)}_curated.json'>"
                       f"{html.escape(field)}_curated.json</a> -- source path and "
                       f"checksum, the checksum of the bytes served, and whether "
                       f"the AVM astrometry survived resizing. These are curated "
                       f"renders, not staged data products"
                       + ("." if curated_images.intro(field) else
                          "; the mosaics they were made from are in the table "
                          "below.")
                       + "</p>")

    # `assets/<field>.jpg` is a BYTE COPY of the first curated JPEG when there
    # is one -- but `preview_channels`, `_preview_caption` and
    # `preview_version` are all computed from `previews[0]`, i.e. from a
    # generated preview that may not even be on the page.  So the hand-made
    # render was emitted a SECOND time, under a heading saying it was
    # automatically generated and a caption naming bands it does not contain:
    # cloudc showed "R=F212N, G=F187N, B=F182M" over an F466N/F405N image (and
    # those three bands were withheld), and gc2211 claimed "Rendered from the
    # v1.0-2026.06 mosaics" about a PNG from neither release.  It is already
    # shown, correctly captioned, in the curated block above; showing it again
    # under someone else's provenance is worse than not showing it.
    # `preview_from_curated` must suppress ONLY the single headline re-render
    # below, never the generated gallery: gating the whole block on it removed
    # every automatically-generated preview from every field that has a curated
    # image. brick went from 3 curated + 4 generated to 3, and arches,
    # quintuplet, sgrb2, sickle, cloudc, gc2211 and wd2 all lost theirs the same
    # way -- the curated renders were the only survivors, which is why the
    # regression read as "the good images are gone" rather than "a duplicate
    # stopped appearing".
    if previews or (preview_rel and not preview_from_curated):
        # Attribute the preview's version whenever it is not this page's. The
        # fallback exists so a re-stage does not blank the card, but "the same
        # mosaics under a new version" is not always true: cloudc, sgrc and wd1
        # all re-drizzled their preview bands between v1.0 and v1.1 (two of them
        # to a byte-different file of identical size). An older preview is still
        # a fair illustration; presenting it as this release's is not.
        stale = (preview_version and preview_version != manifest["version"])
        provenance = (f" Rendered from the {preview_version} mosaics, "
                      f"not {manifest['version']}'s." if stale else "")
        # EVERY preview, not just the first. One image cannot show a
        # multi-pointing field, and cannot carry more than three of the bands a
        # field like sgrb2 ships -- so a single preview silently hid both the
        # other pointings and most of the wavelengths.
        if previews and curated:
            out.append("<p class=muted style='margin-top:1.5rem'>Automatically "
                       "generated previews, one per pointing and enough wavelength "
                       "combinations that every released band appears in at least "
                       f"one.{html.escape(provenance)}</p>")
        if len(previews) > 1:
            out.append(f"<p class=muted>{len(previews)} color previews: one per "
                       f"pointing, and enough wavelength combinations that every "
                       f"band below appears in at least one."
                       f"{html.escape(provenance)}</p>")
            out.append("<div class=previews>")
            for rel, stem in previews:
                cap = _preview_caption(stem, field)
                out.append(f"<figure><img class=preview src='{html.escape(rel)}' "
                           f"loading=lazy alt='{html.escape(field)} {html.escape(cap)}'>"
                           f"<figcaption class=muted>{html.escape(cap)}</figcaption>"
                           f"</figure>")
            out.append("</div>")
        elif previews or not preview_from_curated:
            # `_preview_caption` rather than `preview_channels`: the latter drops
            # the pointing, so a one-preview multi-pointing field (gc2211, m4)
            # said "RGB preview (R=F277W ...)" with no hint WHICH of its
            # pointings -- the omission this whole change exists to fix.
            cap = (_preview_caption(previews[0][1], field) if previews
                   else (f"R={preview_channels[0]}, G={preview_channels[1]}, "
                         f"B={preview_channels[2]}" if preview_channels else "Preview"))
            # The GENERATED preview when there is one, never `preview_rel` --
            # that is a byte copy of the curated render whenever a field has
            # one, and emitting it here is what put the hand-made image on the
            # page a second time under a generated caption naming bands it does
            # not contain.
            single = previews[0][0] if previews else preview_rel
            out.append(f"<img class=preview src='{html.escape(single)}' "
                       f"alt='{html.escape(field)} preview'>")
            out.append(f"<div class=muted>RGB preview - {html.escape(cap)}."
                       f"{html.escape(provenance)} "
                       "Full-resolution images below.</div>")

    # Colour-colour / colour-magnitude diagrams, drawn from the SAME merged
    # table this page offers for download.  They sit with the previews rather
    # than in a section of their own: they are what the catalogue looks like,
    # next to what the sky looks like.
    if diagrams:
        out.append("<div class=previews>")
        for rel, info in diagrams:
            obs = info.get("observation")
            kind = ('color-color' if info.get("kind") == 'ccd'
                    else 'color-magnitude')
            cap = "%s%s - %s vs %s" % (
                kind, f" ({obs})" if obs else "",
                info.get("ylabel", "?"), info.get("xlabel", "?"))
            # Name the release the CATALOGUE came from.  It is often not this
            # page's version -- most fields' merged tables are still v1.0/v1.1
            # while their imagery has been re-staged since -- so without it a
            # reader cannot tell which release's photometry this is.
            cat_version = info.get("version")
            note = ("S/N &gt; %g in every band shown, and a measurement in all "
                    "%d - %s of %s catalog sources. Vega magnitudes.%s"
                    % (info.get("snr_min", 10),
                       len(set(info.get("bands") or ())),
                       f'{info.get("n", 0):,}', f'{info.get("n_total", 0):,}',
                       (" Catalog from %s." % html.escape(str(cat_version)))
                       if cat_version else ""))
            out.append(f"<figure><img class=preview src='{html.escape(rel)}' "
                       f"loading=lazy alt='{html.escape(field)} {html.escape(cap)}'>"
                       f"<figcaption class=muted>{html.escape(cap)}<br>"
                       f"<span class=checksum>{note}</span>"
                       f"</figcaption></figure>")
        out.append("</div>")

    if multi:
        out.append("<p class=muted><b>Multi-pointing / multi-epoch field.</b> "
                   "Each observation (o###) is a distinct pointing or epoch; images "
                   "are grouped by observation. The combined catalog merges all "
                   "observations (including ones whose images are not yet final and "
                   "are held for a later release); per-observation catalogs are also "
                   "provided.</p>")

    # globus-collection-relative field path (includes group folder when set)
    base = manifest.get("release_path") or f"/releases/{manifest['version']}/{field}"
    out.append("<p class=muted>Files are served from the <b>JWST&nbsp;root</b> Globus "
               "collection; downloading requires a free "
               "<a href='https://www.globus.org/'>Globus</a> login. "
               "Checksums and full provenance are in "
               f"<a href='{html.escape(manifest['globus_https_base'])}"
               f"{html.escape(base)}/MANIFEST.json'>"
               "MANIFEST.json</a>.</p>")

    # bulk download: Globus file-manager links (select-all -> transfer, no
    # tarball) + plain URL lists for scripted/wget downloads. Separate paths for
    # images, catalogs, and everything.
    coll = manifest["globus_collection_id"]
    have_images = any(f["category"] == "image" for f in files)
    have_catalogs = any(f["category"] == "catalog" for f in files)
    exposures = [f for f in files if f.get("category") == EXPOSURE_CATEGORY]

    def app_link(subpath, label, cls="btn"):
        url = (f"{GLOBUS_APP}?origin_id={coll}"
               f"&origin_path={urllib.parse.quote(subpath + '/')}")
        return f"<a class='{cls}' href='{html.escape(url)}'>⬇ {label}</a>"

    buttons = []
    if have_images and have_catalogs:
        buttons.append(app_link(base, "Everything"))
    if have_images:
        buttons.append(app_link(base + "/images",
                                "Mosaic images only (resampled onto a sky grid)"))
    if have_catalogs:
        buttons.append(app_link(base + "/catalogs", "Catalogs only"))
    if exposures:
        exp_bytes = sum(f.get("size_bytes") or 0 for f in exposures)
        buttons.append(app_link(
            base + "/exposures",
            f"All detector-frame exposures, reduced "
            f"({len(exposures)}, {human_size(exp_bytes)})"))
    txt_links = [
        f"<a href='{html.escape(field)}_files.txt'>all</a>"]
    if have_images:
        txt_links.append(
            f"<a href='{html.escape(field)}_images.txt'>mosaic images</a>")
    if have_catalogs:
        txt_links.append(f"<a href='{html.escape(field)}_catalogs.txt'>catalogs</a>")
    if exposures:
        txt_links.append(
            f"<a href='{html.escape(field)}_exposures.txt'>detector-frame exposures</a>")

    out.append(
        "<div class=bulk><b>Bulk download</b>"
        "<div class=muted style='margin:.3rem 0 .6rem'>"
        "Click a Globus button → sign in → the field's folder opens in the Globus "
        "file manager → press <b>Ctrl/Cmd-A</b> to select all, then <b>Start</b> to "
        "transfer to your own collection. Prefer scripting? Use the URL lists with "
        "<code>wget -i</code> / <code>curl</code> after authenticating.</div>"
        + "".join(buttons)
        + "<div class=muted style='margin-top:.5rem'>URL lists: "
        + " · ".join(txt_links)
        + " &nbsp;|&nbsp; <a href='download_help.html'>how to download / authenticate</a>"
        + _omitted_from_lists(manifest)
        + "</div></div>")

    obs_col = "<th>Obs</th>" if multi else ""
    order = {"science": 0, "residual": 1, "model": 2}

    # per-file version: an explicit per-file version if the manifest records one,
    # else the field release version.  Lets a mixed release (some files bumped to a
    # newer version) show each file's own version.
    def file_version(f):
        return html.escape(str(f.get("version") or manifest["version"]))

    # images table grouped by (observation, filter)
    out.append("<h2>Mosaic images <span class=muted>(resampled onto a sky grid)</span></h2>")
    tour = wavelength_tour_html(field)
    if tour:
        out.append(tour)
    # An empty table under a heading says nothing about WHY it is empty -- a
    # reader cannot tell a withheld mosaic from one that was never drizzled.
    # A release that ships only detector frames is a normal state (the frames
    # are a dependency of the mosaic, so they are ready first), and it has to
    # say so rather than render a header row over nothing.
    if not images:
        out.append(f"<p class=muted><b>No mosaics in this release.</b> "
                   f"{_no_mosaic_reason(manifest, exposures)}</p>")
    else:
        out.append(f"<table><tr>{obs_col}<th>Filter</th><th>Type</th><th>Iteration</th>"
                   "<th>Version</th><th>Size</th><th>Download</th></tr>")
        groups = {}
        for f in images:
            groups.setdefault((f.get("observation") or "", f["filter"]), []).append(f)
        for key in sorted(groups, key=lambda k: (k[0], FILTER_WAVELENGTH.get(k[1], 99))):
            obs, filt = key
            rows = sorted(groups[key], key=lambda f: order.get(f["kind"], 9))
            for i, f in enumerate(rows):
                obs_cell = (f"<td><b>{html.escape(obs)}</b></td>"
                            if multi and i == 0 else ("<td></td>" if multi else ""))
                filt_cell = (f"<b>{filt}</b> "
                             f"<span class=muted>{FILTER_WAVELENGTH.get(filt,'')}µm</span>"
                             if i == 0 else "")
                out.append(f"<tr>{obs_cell}<td>{filt_cell}</td>"
                           f"<td>{KIND_LABEL.get(f['kind'], f['kind'])}</td>"
                           f"<td><span class=tag>{html.escape(f['iteration'] or '')}</span></td>"
                           f"<td><span class=tag>{file_version(f)}</span></td>"
                           f"<td class=size>{human_size(f['size_bytes'])}</td>"
                           f"<td>{dl(f)}</td></tr>")
        out.append("</table>")

    # HiPS layers rendered from this field's mosaics, and the tours and
    # survey-wide views that include them (served from another docroot, so
    # read from the collected inventory rather than the manifest)
    hips_section = hips_index.field_section_html(field, hips_inventory)
    if hips_section:
        out.append(hips_section)

    # catalogs table
    out.append("<h2>Catalogs</h2>")
    if isinstance(manifold, dict):
        manifold = [manifold]
    for viewer in manifold or ():
        out.append(manifold_link_html(viewer, manifest.get("version"),
                                      labelled=len(manifold) > 1))
    if catalogs and not any(f["kind"] in FULL_CATALOG_KINDS for f in catalogs):
        out.append("<p class=muted><b>Preliminary catalog release.</b> The field-wide "
                   "merged photometry table is still being built; only the per-filter "
                   "vetted catalogs are provided for now. The merged table will be added "
                   "in a later update.</p>")
    if catalogs:
        out.append(catalog_columns_html())
    if not catalogs:
        out.append("<p class=muted><b>No catalogs in this release.</b> Photometry for these data is still being produced; when it is ready it will be added here under a new version.</p>")
    else:
        out.append(f"<table><tr><th>Catalog</th>{obs_col}<th>Filter</th><th>Iteration</th>"
                   "<th>Version</th><th>Size</th><th>Download</th></tr>")
        cat_order = {"catalog_full": 0, "catalog_joint": 0, "catalog_qualcut": 1,
                     "seed": 2, "catalog_per_filter_vetted": 3,
                     "catalog_joint_provenance": 4, "catalog_tile": 5,
                     "catalog_external": 6, "catalog_external_provenance": 7,
                     "catalog_external_support": 8}
        for f in sorted(catalogs, key=lambda f: (f.get("observation") or "",
                                                 cat_order.get(f["kind"], 9),
                                                 f.get("filter") or "")):
            name = KIND_LABEL.get(f["kind"], f["kind"])
            if f.get("product"):
                name = f"{name}: {html.escape(f['product'])}"
            fmt = Path(f["dest"]).suffix.lstrip(".")
            obs_cell = (f"<td>{html.escape(f.get('observation') or '—')}</td>"
                        if multi else "")
            out.append(f"<tr><td>{name} <span class=muted>({fmt})</span></td>{obs_cell}"
                       f"<td>{html.escape(f['filter'] or '—')}</td>"
                       f"<td><span class=tag>{html.escape(f['iteration'] or '')}</span></td>"
                       f"<td><span class=tag>{file_version(f)}</span></td>"
                       f"<td class=size>{human_size(f['size_bytes'])}</td>"
                       f"<td>{dl(f)}</td></tr>")
        out.append("</table>")

    out.append(render_exposures(field, exposures, base, app_link, multi,
                                have_mosaics=bool(images)))
    if release_dir:
        out.append(_offsets_section(field, release_dir, manifest))
    out.append(render_astrometry(field, files, base,
                                 manifest_built=manifest.get('built')))

    out.append("</main>")
    out.append(footer())
    out.append("</body></html>")
    return anchor_headings("\n".join(out))


#: Does the Globus HTTPS data plane serve a symlink that points out of the
#: release tree?  MEASURED 2026-09-18: no.  With an HTTPS-scoped token for the
#: collection, two paths in the SAME release under the same ACL and owner:
#:
#:     brick/exposures/F405N/...nrcalong_destreak_o001_crf.fits  symlink -> 404
#:     brick/MANIFEST.json                                       regular -> 200
#:
#: Only the link mode varies.  What made the earlier ANONYMOUS attempt useless
#: was the ACL, not the absence of a comparison: brick is not anonymously
#: readable, so every brick path 307s to a login whatever it is -- its regular
#: `images/*_i2d.fits` entries included.  The token is what made the test
#: possible; staying inside one field is what makes it clean.
#:
#: (brick's published set is 1,200 `symlink` and 45 `link_mode: None`
#: regular files, and no `hardlink` at all.  `hardlink` is a third distinct
#: value -- 3,710 entries across the other releases -- so do not go looking
#: for brick's.)
#:
#: The transfer API behaves differently, and both readings were right about
#: their own service: `globus ls --long` on the same directory reports
#: `File Type: file` with the target's size, so the COLLECTION follows these
#: symlinks while the HTTPS data plane refuses them.  That is why the page
#: sends those frames to `globus transfer --recursive` and leaves them out of
#: the URL lists.
#:
#: Flipping this to True restores those URLs everywhere they are used -- the
#: whole-field lists, the per-group files and the row rendering -- if the
#: collection is ever reconfigured to serve them.
HTTPS_SERVES_SYMLINKS = False


def published_urls(manifest, superseded=(), categories=None,
                   servable_only=True):
    """Download URLs for the files this release actually publishes.

    The ``<field>_*.txt`` lists must withhold exactly what the page withholds.
    They are linked FROM the page that carries the withholding notice, so a
    superseded mosaic pulled from the table and left in ``<field>_files.txt`` is
    still published -- one click further away, to a ``wget -i`` that fetches it
    without ever showing the notice.

    Exposures follow their parent mosaic here for the same reason they do on the
    page: the withdrawn astrometric solution is baked into the frames.

    They also drop the frames whose URL does not resolve.  A symlinked frame
    points out of the release tree, the Globus HTTPS data plane refuses it, and
    the page renders its name unlinked and says so in a notice -- while the
    same URL sat in `<field>_files.txt` for a `wget -i` that never sees the
    notice and gets a 404 per frame.  2,400 of the 6,498 published entries are
    symlinks.  `servable_only=False` returns the full set for a caller that
    wants every published path rather than every fetchable one.
    """
    superseded = set(superseded or ())

    def keep(entry):
        return (entry.get("dest") not in superseded
                and (entry.get("parent_dest") or "") not in superseded
                and (categories is None or entry.get("category") in categories)
                and not (servable_only and not HTTPS_SERVES_SYMLINKS
                         and entry.get("link_mode") == "symlink"))

    return [f["url"] for f in manifest["files"] if f.get("url") and keep(f)]


def _omitted_from_lists(manifest):
    """Say how many files the URL lists leave out, and why.

    A list that silently omits files is its own kind of wrong.  There is no
    way to mark them INSIDE the list -- `wget -i` has no comment syntax and
    fetches a `#` line as a URL -- so the count is declared beside the link
    instead.
    """
    if HTTPS_SERVES_SYMLINKS:
        return ""
    n = sum(1 for f in manifest.get("files", ())
            if f.get("url") and f.get("link_mode") == "symlink")
    if not n:
        return ""
    return (f"<br>{n:,} symlinked frame(s) are left out of these lists: they "
            f"live on another filesystem and the HTTPS route is not expected "
            f"to serve them. Take those with the bundle button or "
            f"<code>globus transfer --recursive</code>, which follow them.")


def group_url_file(field, obs, filt):
    """Name of the URL list for one (observation, filter) group of frames.

    One function so the link on the page and the file on disk cannot drift:
    a link to a list that was never written is a 404, and a list nothing links
    to is dead weight.
    """
    parts = [field, "exposures"]
    if obs:
        parts.append(str(obs))
    parts.append(str(filt))
    slug = "_".join(re.sub(r"[^A-Za-z0-9.-]+", "-", p).strip("-") for p in parts)
    return f"{slug}.txt"


def exposure_group_urls(field, exposures, superseded=()):
    """``{filename: [url, ...]}`` -- the per-group lists this page links to.

    Grouped exactly as `render_exposures` groups its rows, from the same
    manifest entries, so the list behind a row holds that row's frames.
    """
    superseded = set(superseded or ())
    out = {}
    for f in exposures:
        if f.get("dest") in superseded or (f.get("parent_dest") or "") in superseded:
            continue
        if not f.get("url"):
            continue
        if f.get("link_mode") == "symlink" and not HTTPS_SERVES_SYMLINKS:
            continue
        name = group_url_file(field, f.get("observation") or "",
                              f.get("filter") or "?")
        out.setdefault(name, []).append(f["url"])
    return {k: sorted(v) for k, v in out.items()}


def _no_mosaic_reason(manifest, exposures):
    """The sentence that follows "No mosaics in this release."

    Written from what the MANIFEST records rather than from the field name, so
    it stays true for any field that ships frames before its drizzles: the
    exposure-only mode is a state a release passes through, not a property of
    one programme.
    """
    if exposures:
        return ("This release distributes the detector-frame exposures below. "
                "They are an input to the mosaics, not a by-product of them, so "
                "they are complete and citable before any mosaic exists; the "
                "resampled images will be added under a later version.")
    return ("Nothing resampled onto a sky grid is distributed here. See the "
            "release README for what this version contains.")


#: How each instrument's detector frames were produced, and the ONE Stage-1
#: option whose setting changes what is in them.  `suppress_one_group=False`
#: keeps a 1-group ramp fit instead of discarding it, which is the difference
#: between having and not having the shortest ramps -- the brightest stars,
#: where later groups saturate.  Read from the code that runs, not from a
#: header: the JWST metadata records that `ramp_fit` COMPLETED, never the
#: parameters it completed with, so a reader cannot recover this from the file.
FRAME_RECIPES = {
    "NIRCam": ("jwst_gc_pipeline/reduction/PipelineRerunNIRCAM-LONG.py",
               "-p &lt;proposal&gt; -d &lt;field&gt; -f &lt;FILTER&gt; -m nrca,nrcb,merged"),
    "MIRI": ("jwst_gc_pipeline/reduction/PipelineMIRI.py",
             "-p &lt;proposal&gt; -d &lt;field&gt; -f &lt;FILTER&gt;"),
    "NIRISS": ("jwst_gc_pipeline/reduction/PipelineRerunNIRISS.py",
               "-p &lt;proposal&gt; -d &lt;field&gt; -f &lt;FILTER&gt;"),
}

#: Stage-1 settings this pipeline overrides, quoted as they are passed.  Every
#: instrument path sets the first one; the others are NIRCam's.
FRAME_STEP_OPTIONS = (
    ("ramp_fit", "suppress_one_group=False",
     "a 1-group ramp is FIT rather than discarded, so the brightest stars "
     "(whose later groups saturate) keep a measurement instead of a hole. "
     "Set on every instrument path"),
    ("refpix", "use_side_ref_pixels=True",
     "set on every instrument path"),
)

#: Stated because its absence is easy to assume the other way: the source
#: carries a comment about turning snowball expansion off, and the call does
#: not pass it. `jump` therefore runs at the pipeline default for this CRDS
#: context, `expand_large_events` included.
FRAME_STEP_DEFAULTS = (
    "<code>jump</code> runs at its pipeline defaults — in particular "
    "<code>expand_large_events</code> (snowball expansion) is NOT disabled, "
    "despite a comment in the source suggesting otherwise."
)


def _frame_recipe(exposures):
    """What produced these frames: the command, the versions, the settings.

    The versions come from what was STAMPED IN each staged file at staging
    time, not from the current checkout: this release's frames were reduced
    over several days as tiles arrived, so there is no single version and
    saying there is one would be the useful-looking wrong answer.
    """
    instruments = sorted({f.get("instrument") for f in exposures} - {None})
    seen = {}
    for item in exposures:
        for key, value in (item.get("provenance") or {}).items():
            seen.setdefault(key, {}).setdefault(value, 0)
            seen[key][value] += 1
    if not seen and not instruments:
        return ""

    out = ["<details class=recipe><summary><b>How these frames were "
           "produced</b> — command, versions, and the Stage-1 settings that "
           "change what is in them</summary>"]

    for instrument in instruments:
        recipe = FRAME_RECIPES.get(instrument)
        if recipe is None:
            continue
        script, args = recipe
        out.append(f"<p class=muted><b>{html.escape(instrument)}</b><br>"
                   f"<code>python {html.escape(script)} {args}</code></p>")

    out.append("<p class=muted>Stage-1 (<code>Detector1Pipeline</code>) is "
               "re-run from <code>_uncal</code> rather than taken from the "
               "archive, with these overrides:</p><ul class=muted>")
    for step, option, why in FRAME_STEP_OPTIONS:
        out.append(f"<li><code>{html.escape(step)}: {html.escape(option)}</code>"
                   f" — {html.escape(why)}</li>")
    out.append("</ul>")
    out.append(f"<p class=muted>{FRAME_STEP_DEFAULTS}</p>")

    if seen:
        out.append("<table><tr><th>Keyword</th><th>Value</th>"
                   "<th>Frames</th></tr>")
        for key in FRAME_PROVENANCE_ORDER:
            values = seen.get(key)
            if not values:
                continue
            for i, (value, count) in enumerate(
                    sorted(values.items(), key=lambda kv: (-kv[1], kv[0]))):
                label = (f"<code>{html.escape(key)}</code>" if i == 0 else "")
                out.append(f"<tr><td>{label}</td>"
                           f"<td><code>{html.escape(value)}</code></td>"
                           f"<td class=size>{count}</td></tr>")
        out.append("</table>")
        out.append("<p class=muted>Every frame carries these in its primary "
                   "header, so the table is a summary and the file is the "
                   "authority. More than one <code>GCTAG</code> means the "
                   "frames were reduced across several pipeline versions as "
                   "tiles arrived; a <code>-dirty</code> suffix means that run "
                   "had uncommitted changes in its working tree.</p>")
    out.append("</details>")
    return "\n".join(out)


#: Provenance keywords in the order a reader wants them: what code, then what
#: commit, then the JWST pipeline and its reference files.
FRAME_PROVENANCE_ORDER = ("GCTAG", "GCPIPEV", "CAL_VER", "CRDS_CTX")


def _coverage_note(field, exposures):
    """Which of the field's registered observations this release actually holds.

    A reader given 32 groups has no way to tell a tile that is complete from
    one that was registered last week and has nothing reduced yet. The registry
    knows the full list, so the page names what is absent instead of leaving
    the reader to infer it from a gap in the numbering.
    """
    registered = (FIELDS.get(field) or {}).get("observations") or []
    if not registered:
        return ""
    present = {f.get("observation") for f in exposures} - {None}
    missing = [o for o in registered if o not in present]
    if not missing:
        return (f"<p class=muted>All <b>{len(registered)}</b> registered "
                f"observations of this program are here.</p>")
    return (f"<p class=muted><b>{len(present)} of {len(registered)}</b> "
            f"registered observations are in this release. Absent, with nothing "
            f"reduced for them when it was staged: "
            f"{', '.join(html.escape(o) for o in missing)}.</p>")


#: Written beside the release by `scripts/release/build_offsets_summary.py`,
#: refreshed daily. Absent on a release that has never had it built, and the
#: section is then skipped rather than guessed at.
OFFSETS_SUMMARY_FILE = "offsets_summary.json"


#: Sorting for the offsets table.  Vanilla DOM rather than a library: the page
#: loads no JS today and one table does not justify starting.
#:
#: `obs` is its own comparator because `o98` and `o139` sort wrongly as text
#: and `o098` is not what the release calls them -- the number is what a reader
#: means by "sorted by obs".
_SORTABLE_SCRIPT = """<script>
(function () {
  var table = document.getElementById('offsets-table');
  if (!table) { return; }
  var body = table.tBodies[0];

  function key(cell, kind) {
    var text = (cell.textContent || '').trim();
    if (kind === 'obs') { return parseInt(text.replace(/^o/, ''), 10); }
    if (kind === 'frac') {
      // `35 / 48` is a fraction, and parseFloat reads it as 35. Sorted that
      // way a complete `12 / 12` ranks below a three-quarters-done `35 / 48`,
      // on the column that exists to show how complete each one is.
      var parts = text.split('/');
      if (parts.length !== 2) { return null; }
      var total = parseFloat(parts[1]);
      if (!(total > 0)) { return null; }
      return parseFloat(parts[0]) / total;
    }
    if (kind === 'num') {
      // An empty cell is "not measured", not zero: it sorts to the end either
      // way rather than into the middle of the real values.
      if (text === '') { return null; }
      return parseFloat(text.replace('+', ''));
    }
    return text.toLowerCase();
  }

  Array.prototype.forEach.call(table.tHead.rows[0].cells, function (th, i) {
    var kind = th.dataset.sort;
    if (!kind) { return; }
    th.style.cursor = 'pointer';
    th.title = 'sort by ' + th.textContent.trim();
    th.addEventListener('click', function () {
      var desc = th.dataset.dir !== 'desc';
      Array.prototype.forEach.call(table.tHead.rows[0].cells, function (o) {
        delete o.dataset.dir;
        o.textContent = o.textContent.replace(/ [\u25b2\u25bc]$/, '');
      });
      th.dataset.dir = desc ? 'desc' : 'asc';
      th.textContent = th.textContent + (desc ? ' \u25bc' : ' \u25b2');

      var rows = Array.prototype.slice.call(body.rows);
      rows.sort(function (a, b) {
        var x = key(a.cells[i], kind), y = key(b.cells[i], kind);
        if (x === null && y === null) { return 0; }
        if (x === null) { return 1; }          // blanks last, both directions
        if (y === null) { return -1; }
        if (x < y) { return desc ? 1 : -1; }
        if (x > y) { return desc ? -1 : 1; }
        return 0;
      });
      rows.forEach(function (r) { body.appendChild(r); });
    });
  });
})();
</script>"""


def _coverage_cell(row):
    """``35 / 48`` -- rows against frames, not a bare row count.

    Every F212N observation has exactly 48 frames and every F480M 12, so a
    varying row count is not a property of the observation: it is how much of
    it this table describes, 2% to 92% across the survey. A fraction reads as
    incomplete coverage; a bare count reads as something the field did
    differently.
    """
    n = row.get('n_exposure_rows', 0)
    total = row.get('n_frames')
    if total:
        return f'{n} / {total}'
    if row.get('in_release') is False:
        # The table covers the programme; this release stages part of it. "0"
        # would read as "measured nothing", which is a claim about the
        # measurement rather than about what is in the download.
        return 'not in this release'
    return str(n)


#: How each bulk tie was measured, in the words the table writes, mapped to
#: what fits in a column. The two are different measurements at different
#: scales -- the m2 tie is a per-visit consensus against the reference
#: catalogue (tens to hundreds of mas), the histogram one is a whole-mosaic
#: cross-correlation that found o040 and o041 metres off the plan (arcseconds).
#: Pooling them was this section's original defect; showing them without
#: saying which is which is the same defect one step quieter.
_SOURCE_LABELS = {
    'm2 consensus->reference': 'm2 tie',
    'consensus->reference': 'm2 tie',
    'offset-histogram swept+confirmed vs VIRAC2 (i2d mosaic)':
        'histogram vs VIRAC2 (mosaic)',
}


def _source_label(source):
    """A short name for a measurement method, or the raw string.

    Unknown sources are shown verbatim rather than mapped to a default: a new
    provenance appearing in the table is exactly the case where a reader needs
    to see it, and a fallback label hides it behind a familiar one.
    """
    source = (source or '').strip()
    return _SOURCE_LABELS.get(source, source or 'unstated')


def _offsets_section(field, release_dir, manifest=None):
    """The astrometric offsets table, and how to apply what is still owed.

    The hard part is not the arithmetic, it is that the released frames are in
    TWO states. `fix_alignment` bakes each applied shift into `RAOFFSET` /
    `DEOFFSET` in extension 1 and is idempotent on a frame that has one, so a
    release cut while the pipeline was mid-pass holds corrected and
    uncorrected frames side by side. Applying the table to all of them
    double-corrects the ones already done -- by their full shift, which is the
    largest error available to make here.
    """
    path = Path(release_dir) / OFFSETS_SUMMARY_FILE
    if not path.is_file():
        return ""
    try:
        summary = json.loads(path.read_text())
    except (OSError, ValueError) as err:
        print(f"  {field}: WARNING offsets summary unreadable ({err})")
        return ""

    frames = summary.get("frames", {}).get("totals", {})
    corrected = int(frames.get("corrected", 0))
    uncorrected = int(frames.get("uncorrected", 0))
    table = html.escape(summary.get("table_file", ""))
    rows = summary.get("per_filter", [])

    # The release tree is NOT web-served; every file on this page is reached
    # through its Globus HTTPS URL, and the manifest is where those live. A
    # site-relative path here 404s -- which is what the first version did.
    href = ""
    for item in (manifest or {}).get("files", []):
        if item.get("kind") == "offsets_table" and item.get("url"):
            href = item["url"]
            break

    out = ["<h2>Astrometric offsets</h2>"]
    out.append(
        f"<p class=muted>The correction from each exposure's <code>assign_wcs</code> "
        f"pointing to this pipeline's reference frame, "
        f"<b>{summary.get('table_rows', 0)} rows</b> over "
        f"{len(rows)} (observation, filter) pairs, measured "
        f"{html.escape(str(summary.get('table_mtime', 'unknown')))}. "
        + (f"<a href='{html.escape(href)}'>{table}</a> is the table itself and "
           if href else f"<code>{table}</code> in the release is ")
        + f"is the authority; the summary below is medians. "
        f"It is <b>re-measured as the merge stages advance and refreshed here "
        f"daily</b>, so a copy taken last week is not the current answer.</p>")

    out.append(
        f"<p class=warn><b>Do not apply this table blindly.</b> "
        f"{corrected:,} of the {corrected + uncorrected:,} released frames "
        f"ALREADY carry a correction, baked into <code>RAOFFSET</code> and "
        f"<code>DEOFFSET</code> in extension 1; {uncorrected:,} carry none "
        f"(both keywords 0.0). Applying the table to a frame that already has "
        f"one double-corrects it. What each frame still owes is the table "
        f"value MINUS what its header records.</p>")

    has_row = int(frames.get("has_row", 0))
    no_row = int(frames.get("no_row", 0))
    miri = int(frames.get("no_row_not_nircam", 0))
    if has_row or no_row:
        # MIRI is its own sentence, not a footnote on "not measured yet":
        # a NIRCam frame without a row gains one when the merge stages reach
        # it, and a MIRI frame never will, because this table is NIRCam-only.
        never = (f" The {miri:,} MIRI (F770W) frames are a different case: "
                 f"this table covers F212N and F480M only, so they will never "
                 f"gain a row and nothing here applies to them."
                 if miri else "")
        out.append(
            f"<p class=muted><b>Coverage.</b> {has_row:,} of the "
            f"{has_row + no_row:,} frames have a row in today's table; "
            f"{no_row:,} do not, and should be left alone rather than given a "
            f"neighboring exposure's shift. The merge stages fill these in as "
            f"they measure, which is why this page is refreshed daily.{never}"
            f"</p>")

    out.append("<h3>How to apply it</h3>")
    out.append(
        "<pre><code>" + html.escape(_OFFSETS_RECIPE) + "</code></pre>")
    out.append(
        "<p class=muted><b>Use the pipeline's own row matcher, not your own.</b> "
        "Selecting the row for an exposure is not a plain four-column lookup: "
        "<code>Exposure</code> and <code>Module</code> narrow only when more "
        "than one row still matches (a per-visit table has one row and no "
        "usable exposure number), <code>Module</code> matches either "
        "<code>nrcb3</code> or <code>nrcb</code>, and <code>Vgroup</code> "
        "narrows ALWAYS -- a visit can dither across disjoint sky tiles with "
        "the exposure number restarting in each, so (visit, exposure) alone "
        "can name a different pointing's shift and match exactly one row while "
        "doing it. <code>locked_row_match</code> is the same function the "
        "pipeline uses.</p>")
    out.append(
        "<p class=muted>The shift belongs on the <b>GWCS</b> in the ASDF "
        "extension, which is what <code>resample</code> reads and what "
        "<code>jwst.tweakreg.utils.adjust_wcs</code> edits. Shifting "
        "<code>CRVAL</code> in the FITS header instead moves a low-order "
        "approximation of that WCS and leaves the GWCS untouched, so the "
        "frame then carries two answers and the pipeline uses the one you did "
        "not change. <code>dra</code> is a coordinate difference in RA, not an "
        "on-sky angle: on-sky it is <code>dra &times; cos(dec)</code>, which "
        "at &delta; = &minus;29&deg; is 0.87 of it.</p>")

    if rows:
        measured = [r for r in rows if 'total_mas' in r]
        pending = [r for r in rows if 'total_mas' not in r]
        out.append("<h3>Offset to the reference frame, per observation and "
                   "filter</h3>")
        out.append(
            "<p class=muted>This is the BULK TIE: how far the visit's whole "
            "pointing sits from the reference frame, which is what "
            "&ldquo;how wrong is the astrometry&rdquo; means. Most are tens to "
            "hundreds of milliarcseconds; a few are arcseconds, and those are "
            "the ones to look at first. Do not confuse it "
            "with the per-exposure rows in the same table, which are "
            "residuals about each visit's own consensus and are a few mas: "
            "those describe how well the frames of one visit agree with each "
            "other, and say nothing about where that visit sits on the sky. "
            "The rightmost column gives that scatter separately.</p>")
        out.append(
            "<p class=muted><b>Two measurements, named per row.</b> "
            "<code>m2 tie</code> is the per-visit consensus measured against "
            "the reference catalog. <code>histogram vs VIRAC2 (mosaic)</code> "
            "is a swept, window-confirmed cross-correlation of the whole "
            "mosaic, which is how the arcsecond-scale displacements were "
            "found. They answer the same question at different scales and are "
            "shown in one table on purpose; they are never pooled into one "
            "number, which is what this table used to do.</p>")
        out.append(
            "<p class=muted><b>Coverage is partial and uneven.</b> Every "
            "F212N observation has 48 frames (8 detectors &times; 6 exposures) "
            "and every F480M has 12, but the table describes between 2% and "
            "92% of them depending on the observation &mdash; 52% overall. "
            "That reflects how many measurement passes have run and which "
            "frames each covered, not anything that differs between the "
            "fields. The frame-to-frame RMS is blank below three rows, where "
            "a standard deviation is not a scatter.</p>")
        out.append(
            "<p class=muted>Click a column to sort; click again to reverse. "
            "The default is worst offset first, because that is the order the "
            "question &ldquo;which fields are wrong&rdquo; is asked in, but "
            "<b>Obs</b> gives the survey order.</p>")
        out.append("<table class=sortable id=offsets-table><thead><tr>"
                   "<th data-sort=obs>Obs</th><th data-sort=text>Filter</th>"
                   "<th data-sort=num>&Delta;RA (mas)</th>"
                   "<th data-sort=num>&Delta;Dec (mas)</th>"
                   "<th data-sort=num>Total (mas)</th>"
                   "<th data-sort=text>Source</th>"
                   "<th data-sort=frac>Frames measured</th>"
                   "<th data-sort=num>Frame-to-frame RMS (mas)</th>"
                   "</tr></thead><tbody>")
        for row in sorted(measured, key=lambda r: -r['total_mas']):
            rms = row.get('residual_rms_mas')
            out.append(
                f"<tr><td>{html.escape(row['observation'])}</td>"
                f"<td>{html.escape(row['filter'])}</td>"
                f"<td class=size>{row['dra_arcsec'] * 1000:+.1f}</td>"
                f"<td class=size>{row['ddec_arcsec'] * 1000:+.1f}</td>"
                f"<td class=size><b>{row['total_mas']:.0f}</b></td>"
                f"<td>{html.escape(_source_label(row.get('source')))}</td>"
                f"<td class=size>{_coverage_cell(row)}</td>"
                f"<td class=size>{'' if rms is None else f'{rms:.1f}'}</td>"
                f"</tr>")
        out.append("</tbody></table>")
        out.append(_SORTABLE_SCRIPT)
        if pending:
            names = ', '.join(sorted({r['observation'] for r in pending}))
            out.append(
                f"<p class=warn><b>No measured tie yet for "
                f"{len(pending)} (observation, filter) pair(s):</b> "
                f"{html.escape(names)}. These have per-exposure residuals only "
                f"&mdash; their frames agree with each other, and how far that "
                f"agreement sits from the sky has not been measured. Their "
                f"astrometry is the raw <code>assign_wcs</code> pointing, not "
                f"a corrected one, and the size of the error is unknown rather "
                f"than small.</p>")
    return "\n".join(out)


#: Kept as a literal rather than built from the summary: it is meant to be
#: copied, and a recipe assembled from values the reader cannot see is one they
#: cannot check.
_OFFSETS_RECIPE = """\
# pip install git+https://github.com/keflavich/jwst-gc-pipeline
import astropy.units as u
from astropy.io import fits
from astropy.table import Table
from stdatamodels.jwst import datamodels
from jwst.tweakreg.utils import adjust_wcs
from jwst_gc_pipeline.reduction.unified_alignment import locked_row_match

tbl = Table.read('Offsets_JWST_Brick10678_consensus.csv')

def owed(fn):
    \"\"\"(dra, ddec) this frame still needs, arcsec, or None if no row yet.\"\"\"
    hdr0, hdr1 = fits.getheader(fn, 0), fits.getheader(fn, 1)
    parts = hdr0['FILENAME'].split('_')   # jw10678127001_02101_00001_nrca1_...
    if len(parts) < 4 or not parts[2].isdigit():
        # An association-style FILENAME (jw10678-o132_t001_miri_f770w_2_...),
        # which every MIRI frame in this release carries. The table is
        # NIRCam-only, so there is nothing to look up -- and these never gain
        # a row, unlike a NIRCam frame that is merely unmeasured.
        return None
    match = locked_row_match(tbl, visit=parts[0], exposure=int(parts[2]),
                             filtername=hdr0['FILTER'],
                             module=hdr0['DETECTOR'].lower(),
                             vgroup=parts[1])   # '02101' -> Vgroup 2101
    if match.sum() == 0:
        return None                       # not measured yet; leave it alone
    if match.sum() > 1:
        raise SystemExit(f'{fn}: {match.sum()} rows match, refusing to guess')
    row = tbl[match][0]
    total_ra = float(row['dra (arcsec)'])          # what it SHOULD carry
    total_dec = float(row['ddec (arcsec)'])
    have_ra = float(hdr1.get('RAOFFSET', 0.0) or 0.0)    # what it does carry
    have_dec = float(hdr1.get('DEOFFSET', 0.0) or 0.0)
    return total_ra - have_ra, total_dec - have_dec, total_ra, total_dec

def apply_offsets(fn):
    got = owed(fn)
    if got is None:
        return 'no row yet'
    dra, ddec, total_ra, total_dec = got
    if abs(dra) < 1e-6 and abs(ddec) < 1e-6:
        return 'up to date'
    with datamodels.open(fn) as model:
        # The GWCS in the ASDF extension, which is what `resample` reads.
        model.meta.wcs = adjust_wcs(model.meta.wcs, delta_ra=dra * u.arcsec,
                                    delta_dec=ddec * u.arcsec)
        model.save(fn)
    # Record the TOTAL now carried, not the delta just applied, so re-running
    # this is a no-op rather than a second correction.
    fits.setval(fn, 'RAOFFSET', value=total_ra, ext=1)
    fits.setval(fn, 'DEOFFSET', value=total_dec, ext=1)
    return f'applied {dra*1000:+.1f}, {ddec*1000:+.1f} mas'
"""


def render_exposures(field, exposures, base, app_link, multi,
                     have_mosaics=True):
    """The detector-frame exposures section: one row per (observation, filter).

    A per-frame row would be unusable -- wd1 ships 696 frames, and a table of
    696 near-identical file names is not a download interface.  Each group
    instead gets its count, size, a one-click bundle button for that group's
    folder, and a collapsed list of the individual links, which is where "a link
    to each file" actually lives.

    On the bundle: there is no tarball, here or anywhere else on this site, and
    that is a size decision rather than an oversight.  One field-filter is
    ~20 GB of frames and the release is several hundred GB of them; a
    pre-built archive would double that on disk for data already in the
    release tree, and for linked frames it would go stale the moment the
    pipeline re-headers a frame.  The Globus folder link transfers the whole
    group in one action, resumably, which is what the archive would have been
    for.
    """
    if not exposures:
        return ""
    out = ["<h2>Detector-frame exposures</h2>"]
    total = sum(f.get("size_bytes") or 0 for f in exposures)
    # With no mosaics, "the mosaics above" and "the frames behind the matching
    # mosaic" both describe something that is not on the page. The frames are
    # then enumerated from the pipeline directories by field/observation/filter,
    # which is a weaker claim than an association's membership list, and the
    # page says which claim it is making.
    if have_mosaics:
        provenance = ("the mosaics above were drizzled from, in the original "
                      "detector frame, carrying the full distortion solution and "
                      "this pipeline's astrometry as it stood before the images "
                      "were resampled onto a sky grid. Each group holds exactly "
                      "the frames behind the matching mosaic, taken from the "
                      "record that mosaic itself carries of what went into it.")
    else:
        provenance = ("this program has on disk, in the original detector "
                      "frame, carrying the full distortion solution and this "
                      "pipeline's astrometry. No mosaic has been drizzled from "
                      "them yet, so they are grouped by observation and filter "
                      "from the pipeline's own directories rather than from a "
                      "mosaic's membership list.")
    out.append(
        f"<p class=muted>The <b>{len(exposures)} individual exposures</b> "
        f"({human_size(total)}) {provenance} Use these to re-drizzle, re-fit, or "
        f"chase a per-exposure systematic.</p>")
    out.append(_coverage_note(field, exposures))
    # How the frames were placed is per frame (`link_mode`): frozen copies
    # under `stage_release.py --copy-exposures`, links otherwise (issue #1399).
    n_copied = sum(1 for f in exposures if f.get("link_mode") == "copy")
    if n_copied == len(exposures):
        placement = ("These are frozen copies made when the release was staged, "
                     "verified against their source as they were copied and "
                     "covered by <code>CHECKSUMS.sha256</code>; a later "
                     "re-reduction does not change them.")
    else:
        live = ("a re-reduction can replace a frame, so a frame here can "
                "become an older generation than the pipeline now holds, or "
                "rewrite it in place, so it changes under this page; they are "
                "not covered by <code>CHECKSUMS.sha256</code>.")
        placement = (
            f"These are the pipeline's live products rather than frozen "
            f"copies: {live}" if not n_copied else
            f"{n_copied:,} of these {len(exposures):,} frames are frozen "
            f"copies, made when the release was staged and covered by "
            f"<code>CHECKSUMS.sha256</code>; the rest are links to the "
            f"pipeline's live products: {live}")
    out.append(
        "<p class=muted>The last detector-frame product differs by field and "
        "filter: <code>_crf</code> is the Stage-3 outlier/CR-flagged frame where "
        "one was written, otherwise the <code>_destreak</code> / "
        "<code>_align</code> / <code>_cal</code> frame the mosaic was drizzled "
        f"from directly. {placement} Each file "
        "records its own provenance in the keywords below, so a downloaded "
        "frame can be identified without reference to this page.</p>")
    out.append(_frame_recipe(exposures))

    symlinked = [f for f in exposures if f.get("link_mode") == "symlink"]
    if symlinked:
        out.append(
            f"<p class=warn><b>Globus transfer only for "
            f"{'these' if len(symlinked) == len(exposures) else str(len(symlinked))} "
            f"frames.</b> This field's data sit on a different filesystem from the "
            f"release tree, so the frames are symlinked rather than hardlinked, and "
            f"the Globus HTTPS data plane will not serve a symlink that points out "
            f"of the release tree. Use the <b>bundle</b> button or "
            f"<code>globus transfer --recursive</code>, which follow them; a browser "
            f"or <code>wget</code> on a single frame URL returns 404. The mosaics, "
            f"catalogs and tables above are unaffected.</p>")

    groups = {}
    for f in exposures:
        groups.setdefault((f.get("observation") or "", f.get("filter") or "?"),
                          []).append(f)
    obs_col = "<th>Obs</th>" if multi else ""
    out.append(f"<table><tr>{obs_col}<th>Filter</th><th>Frames</th><th>Size</th>"
               "<th>Product</th><th>Download</th></tr>")
    for key in sorted(groups, key=lambda k: (k[0], FILTER_WAVELENGTH.get(k[1], 99))):
        obs, filt = key
        rows = sorted(groups[key], key=lambda f: f["dest"])
        size = sum(f.get("size_bytes") or 0 for f in rows)
        # The product suffix is the one thing here worth stating per group: it
        # says whether this band has Stage-3 flags or was drizzled from `_cal`.
        suffixes = sorted({_frame_product(f) for f in rows})
        subpath = Path(rows[0]["dest"]).parent.as_posix()
        obs_cell = f"<td><b>{html.escape(obs)}</b></td>" if multi else ""
        # A symlinked frame has no working per-file URL: the Globus HTTPS data
        # plane refuses a symlink pointing out of the release tree (404), while
        # the transfer API follows it. Rendering the name without an anchor says
        # "take this group with the bundle button", which is the only route that
        # works for it -- an anchor there would be a link that 404s.
        links = "".join(
            (f"<a href='{html.escape(f['url'])}'>"
             f"{html.escape(Path(f['dest']).name)}</a>"
             if f.get("url") and f.get("link_mode") != "symlink"
             else f"<span class=muted>{html.escape(Path(f['dest']).name)}</span>")
            for f in rows)
        # The list beside the button is the same group, for the people who
        # cannot use the button: it opens the Globus web file manager, which
        # is a browser and cannot be driven from a terminal.
        servable = [f for f in rows
                    if f.get("url") and (HTTPS_SERVES_SYMLINKS
                                         or f.get("link_mode") != "symlink")]
        if servable:
            list_name = group_url_file(field, obs, filt)
            urls_cell = (f" <a class='btn small ghost' "
                         f"href='{html.escape(list_name)}'>URLs</a>")
        else:
            urls_cell = (" <span class=muted title='these frames are symlinks; "
                         "their per-file URLs do not resolve'>transfer only</span>")
        out.append(
            f"<tr>{obs_cell}<td><b>{html.escape(filt)}</b></td>"
            f"<td>{len(rows)}</td>"
            f"<td class=size>{human_size(size)}</td>"
            f"<td><span class=tag>{html.escape(', '.join(suffixes))}</span></td>"
            f"<td>{app_link(f'{base}/{subpath}', 'bundle', cls='btn small')}"
            f"{urls_cell}</td></tr>")
        if links:
            out.append(
                f"<tr><td colspan={6 if multi else 5}>"
                f"<details class=frames><summary>{len(rows)} individual frames"
                f"</summary><div class=names>{links}</div></details></td></tr>")
    out.append("</table>")
    return "\n".join(out)


def render_astrometry(field, files, base, manifest_built=None):
    """What solution these products are on, and the frozen table that defines it.

    Rendered for EVERY field, including the ones with nothing to report. A page
    that offers detector frames and says nothing about their astrometry asserts
    by omission that they are tied; proposal 1939's mosaics were ~14.8" off
    while saying exactly nothing.
    """
    entry = next((f for f in files
                  if f.get("category") == astrometry_provenance.ASTROMETRY_CATEGORY),
                 None)
    try:
        record = astrometry_provenance.collect(field, FIELDS[field])
    except (KeyError, OSError, ValueError):
        return ""
    # The TABLE half is described from the manifest entry this version actually
    # ships, never from the table on disk now. Reading live disk made a page for
    # a June release quote the sha256 of a table modified today and call it
    # frozen; five of sixteen fields have a table whose mtime postdates the
    # release it would attach to. A version that shipped no table says so.
    if record.get("state") == "table" and entry is None:
        record = dict(record, state="table-not-shipped")
    # The TIE half was still read live and unconditionally, so a v1.0-2026.06
    # page said it described nothing about the shipped solution and then printed
    # eight rows of accuracy for it, two of them measured two months after that
    # version was cut. A version that ships no table has nothing to attach ties
    # to; and a tie measured after the release was built describes a later
    # solution, not this one.
    built = str(manifest_built or "")
    on_record = record.get("ties") or {}
    ties = {f: t for f, t in on_record.items()
            if not (built and str(t.get("date") or "") > built)}
    if record.get("state") == "table-not-shipped":
        ties = {}
    # Suppressed is not the same as absent. Falling through to "no reference-tie
    # measurement is recorded for this field" put a false sentence on 20 live
    # pages -- sgrc has 8 on record and its page said none did. Round 4's
    # complaint was a page saying something untrue about ties; substituting a
    # different untrue sentence is not a fix, so the two cases get two messages.
    suppressed = bool(on_record) and not ties
    record = dict(record, ties=ties)
    out = ["<h2>Astrometric provenance</h2>"]
    state = record.get("state")
    if state == "unregistered":
        out.append(
            "<p style='border:1px solid #b58900;padding:.6rem 1rem;border-radius:6px'>"
            "<b>This field has no registered pointing correction.</b> It is absent "
            "from the pipeline's alignment registry, so no per-exposure correction "
            "was applied and these products carry the raw <code>assign_wcs</code> "
            "astrometry. Do not assume they are tied to Gaia or VIRAC2. (A field in "
            "this state shipped mosaics ~14.8&Prime; off before it was noticed.)</p>")
    elif state == "no-table":
        out.append("<p class=muted>This field is registered but uses no offsets "
                   "table, so there is no per-exposure correction to preserve.</p>")
    elif state == "table-not-shipped":
        out.append("<p class=muted>This release version does not ship a "
                   "pointing-correction table. The field has one, but it was not "
                   "staged with this version, so nothing here describes the "
                   "solution these products were built on.</p>")
    else:
        table = record.get("table") or {}
        link = (f"<a href='{html.escape(entry['url'])}'>{html.escape(table.get('name',''))}</a>"
                if entry and entry.get("url") else
                f"<code>{html.escape(table.get('name') or '?')}</code>")
        out.append(
            f"<p>Pointing corrections: {link}"
            + (f" <span class=muted>({human_size(table.get('size_bytes'))}, "
               f"modified {html.escape(str(table.get('modified'))[:19])})</span>"
               if table.get("exists") else
               " <span class=muted>(not on disk)</span>")
            + "</p>")
        if table.get("sha256"):
            out.append(f"<p class=checksum>sha256 {html.escape(table['sha256'])}</p>")
        out.append(
            "<p class=muted>The table ships as a <b>frozen, checksummed copy</b>. "
            "Detector frames staged as links are not frozen -- a re-reduction can "
            "rewrite them -- so this table, not the FITS, is what keeps this "
            "version's astrometry reconstructible after linked frames have moved "
            "on.</p>")
    ties = record.get("ties") or {}
    if ties:
        out.append("<table><tr><th>Filter</th><th>vs Gaia (sparse)</th>"
                   "<th>vs VIRAC2 (dense)</th><th>Quote</th><th>Measured</th></tr>")
        for filt in sorted(ties):
            tie = ties[filt]

            def _cell(off_key, con_key, chosen):
                if off_key not in tie:
                    return "&mdash;"
                con = tie.get(con_key)
                mark = "<b>" if chosen else ""
                end = "</b>" if chosen else ""
                return (f"{mark}{tie[off_key]:.2f} mas{end}"
                        + (f" <span class=muted>(contrast {con:.0f})</span>"
                           if con is not None else ""))

            leg, why = astrometry_provenance.preferred_leg(tie)
            out.append(
                f"<tr><td><b>{html.escape(filt)}</b></td>"
                f"<td>{_cell('sparse_mas', 'sparse_contrast', leg == 'sparse')}</td>"
                f"<td>{_cell('dense_mas', 'dense_contrast', leg == 'dense')}</td>"
                f"<td>{html.escape(leg or 'neither')} "
                f"<span class=muted>{html.escape(why)}</span></td>"
                f"<td class=muted>{html.escape(str(tie.get('date') or '')[:10])}"
                f"</td></tr>")
        out.append("</table>")
        out.append(
            "<p class=muted>Where the two references differ, which one to believe "
            "is decided per filter by the <b>contrast</b> of the measurement "
            "rather than by a fixed preference &mdash; a sparse reference can "
            "have too few stars to place a peak at all. The bolded value is the "
            "one to quote. &ldquo;neither&rdquo; means the measurement is either "
            "too weak to cite or too large to be an accuracy figure, and the "
            "reason says which. Both columns are bulk offsets; a per-star error "
            "bar is a separate quantity.</p>")
    elif suppressed:
        out.append(
            f"<p class=muted>{len(on_record)} reference-tie measurement(s) exist "
            f"for this field, and none is shown here: they are not attached to "
            f"what this version ships &mdash; either the version carries no "
            f"pointing-correction table, or the measurements postdate the "
            f"release. A later version's page carries the ties that describe "
            f"it.</p>")
    else:
        out.append("<p class=muted>No reference-tie measurement is recorded for this "
                   "field, so no astrometric accuracy is claimed here.</p>")
    return "\n".join(out)


def _frame_product(entry):
    """``destreak_o001_crf`` / ``align_o001_crf`` / ``cal`` -- which product a
    frame is, taken from its name after the standard JWST exposure prefix
    (``jw<prop><obs><visit>_<exp>_<n>_<detector>_``)."""
    stem = Path(entry["dest"]).name
    if stem.endswith(".fits"):
        stem = stem[:-len(".fits")]
    return "_".join(stem.split("_")[4:]) or "?"


def footer():
    return ("<footer class=muted>JWST Galactic Center survey · "
            "data reduced with the "
            "<a href='https://github.com/keflavich/jwst-gc-pipeline'>jwst-gc-pipeline</a>"
            " · contact <a href='mailto:adamginsburg@ufl.edu'>adamginsburg@ufl.edu</a>"
            "</footer>")


def render_cmz_explorer(hips_url, cat_hips_url=None, moc_url=None,
                        target="Galactic Center"):
    """Standalone Aladin Lite page: CMZ color HiPS + catalog HiPS + coverage MOC.

    ``*_url`` are relative to the site root (the products live in the release
    tree).  Aladin Lite v3 loads from the CDS CDN, falling back to a
    self-hosted copy when CDS fails or does not answer within 8 s (see
    ``jwst_gc_pipeline.aladin_loader``); the HiPS/catalog/MOC are served
    from the same host as the page.
    """
    js_cat = (f"aladin.addCatalog(A.catalogHiPS('{cat_hips_url}', "
              f"{{onClick:'showTable', name:'CMZ catalog'}}));"
              if cat_hips_url else "")
    js_moc = (f"fetch('{moc_url}').then(r=>r.arrayBuffer()).then(b=>"
              f"aladin.addMOC(A.MOCFromURL('{moc_url}', "
              f"{{opacity:0.12, color:'#38bdf8', lineWidth:1}})));"
              if moc_url else "")
    out = [page_head("JWST-GC — CMZ explorer")]
    out.append("<header><h1>CMZ explorer</h1>"
               "<div class=muted>Two-color HiPS (B=F212N, R=F480M, G=0.5·(R+B)) "
               "with the source catalog and coverage overlaid · "
               "<a href='index.html'>← all fields</a></div></header><main>")
    out.append("<div id='aladin-lite-div' style='width:100%;height:75vh;"
               "border-radius:8px;overflow:hidden'></div>")
    out.append(aladin_fallback_chain_html())
    out.append(
        "<script>A.init.then(() => {"
        f"const aladin = A.aladin('#aladin-lite-div', {{cooFrame:'galactic', "
        f"fov:1.0, target:'{target}', showCooGrid:false, "
        f"{aladin_controls_js()}}});"
        f"aladin.setImageSurvey(aladin.createImageSurvey('cmz-color',"
        f"'CMZ two-color','{hips_url}','galactic',9,{{imgFormat:'png'}}));"
        f"{js_cat}{js_moc}"
        "});</script>")
    out.append("<p class=muted>Products: "
               f"<a href='{hips_url}'>color HiPS</a>"
               + (f" · <a href='{cat_hips_url}'>catalog HiPS</a>" if cat_hips_url else "")
               + (f" · <a href='{moc_url}'>coverage MOC</a>" if moc_url else "")
               + ".</p>")
    out.append("</main>" + footer() + "</body></html>")
    return "".join(out)


def render_help():
    out = [page_head("JWST-GC — how to download")]
    out.append("<header><h1>Downloading the data</h1>"
               "<div class=muted><a href='index.html'>← all fields</a></div>"
               "</header><main>")

    out.append("<h2>In a web browser — no token needed</h2>")
    out.append("<p>Just click any <b>download</b> link on a field page. If you are not "
               "already signed in, Globus will prompt you to log in (your "
               "<b>ORCID</b> works), then the file downloads. The bulk "
               "<b>⬇ Everything / Mosaic images / Catalogs / Detector-frame "
               "exposures</b> buttons open the folder in the "
               "Globus file manager — press <b>Ctrl/Cmd-A</b> to select all and "
               "<b>Start</b> a transfer to your own collection. "
               "<b>No access token is required for browser downloads.</b></p>")

    out.append("<h2>Command line with <code>globus</code> — recommended (one tool, no token)</h2>")
    out.append("<p>If your download destination is itself a Globus collection, this is "
               "the whole job: <code>globus</code> handles authentication and the "
               "transfer — <b>no <code>wget</code>, no token, no extra steps</b>.</p>")
    out.append("<pre><code>pip install globus-cli\n"
               "globus login                 # one-time; handles authentication\n"
               "globus transfer --recursive \\\n"
               f"  {GLOBUS_COLLECTION_ID}:/releases/&lt;version&gt;/&lt;field&gt;/ \\\n"
               "  &lt;YOUR_ENDPOINT_ID&gt;:/local/destination/</code></pre>"
               "<p class=muted>The destination must be a Globus collection. On an "
               "HPC/cluster you almost certainly already have one (ask your admin for "
               "its endpoint ID). On a laptop or workstation, install "
               "<a href='https://www.globus.org/globus-connect-personal'>Globus Connect "
               "Personal</a> once to make it a collection. Track progress with "
               "<code>globus task list</code>.</p>")
    out.append("<p>This is also the best way to take the "
               "<b>detector-frame exposures</b>: a field's <code>exposures/</code> "
               "folder runs to tens or hundreds of GB across hundreds of files, "
               "which is what a recursive, resumable Globus transfer is for. "
               "Append <code>exposures/</code> (or "
               "<code>exposures/&lt;FILTER&gt;/</code>) to the source path above "
               "to take just those.</p>")

    out.append("<h2>Can the <b>bundle</b> buttons be used from a terminal?</h2>")
    out.append(
        "<p><b>No &mdash; and there is nothing to unpack.</b> Every "
        "<b>Everything</b> / <b>bundle</b> button is a link into "
        "<code>app.globus.org/file-manager</code>, the Globus <i>web</i> file "
        "manager: it opens a browser, signs you in, and shows that folder with "
        "the transfer already aimed at it. Pasted into <code>wget</code> or "
        "<code>curl</code> it fetches the file manager's HTML, not data. The "
        "buttons package nothing, and this site ships no tarballs &mdash; one "
        "field-filter of frames is ~20&nbsp;GB and the release is several "
        "hundred GB, so a pre-built archive would duplicate data that is "
        "hardlinked precisely so it is not duplicated.</p>")
    out.append(
        "<p><b>A button&rsquo;s exact equivalent is the <code>globus</code> "
        "command above.</b> The two values it needs are in the button&rsquo;s "
        "own link: <code>origin_id</code> is the collection and "
        "<code>origin_path</code> the folder. Copy them out of any button on "
        "this site (right-click &rarr; copy link) and hand them to "
        "<a href='#command-line-with-globus-recommended-one-tool-no-token'>"
        "<code>globus transfer --recursive</code></a>. Same service, same "
        "resumable transfer, no browser after the one-time login &mdash; and it "
        "follows the symlinked frames that HTTPS cannot serve.</p>")
    out.append(
        "<p><b>No Globus collection? Use the URL lists.</b> Beside every bundle "
        "button is a <b>URLs</b> link: one URL per line for exactly that group, "
        "for <code>wget -i</code> or <code>curl</code>. Whole-field lists "
        "(<code>_files.txt</code>, <code>_images.txt</code>, "
        "<code>_catalogs.txt</code>, <code>_exposures.txt</code>) sit under "
        "<b>Bulk download</b> on each field page. This route needs a bearer "
        "token (<a href='#no-globus-collection-at-your-destination-wget-curl'>"
        "below</a>), is not resumable within a file, and cannot fetch symlinked "
        "frames: those groups show <i>transfer only</i> instead of a list, and "
        "are left out of the lists rather than shipped as links that 404.</p>")

    out.append("<h2>No Globus collection at your destination? <code>wget</code> / <code>curl</code></h2>")
    out.append("<p>Only needed if you cannot use a Globus collection as the destination "
               "(e.g. pulling straight onto a plain web server). <code>wget</code> "
               "cannot do the interactive login itself, so you first mint a short-lived "
               "bearer token. <b>The login step still happens in your browser</b> (open "
               "a URL, sign in, paste back a code); the helper then prints the token. "
               "There is no way to copy a raw token straight from a web page.</p>")
    out.append("<pre><code>pip install globus-sdk\n"
               "python get_globus_token.py        # browser login, prints a token\n"
               "TOKEN=&lt;paste the token&gt;\n"
               "wget --header=\"Authorization: Bearer $TOKEN\" -i &lt;field&gt;_files.txt</code></pre>")
    out.append("<p>Save <a href='get_globus_token_helper.txt' download='get_globus_token.py'>"
               "get_globus_token.py</a> (or copy it below). Token is valid ~48 h; re-run "
               "for a fresh one. Each field page links <code>_files.txt</code> / "
               "<code>_images.txt</code> / <code>_catalogs.txt</code> / "
               "<code>_exposures.txt</code> URL lists for <code>wget -i</code>, "
               "and each exposure group links a list of its own beside its "
               "bundle button.</p>")
    out.append("<pre><code>" + html.escape(TOKEN_HELPER) + "</code></pre>")

    out.append("</main>")
    out.append(footer())
    out.append("</body></html>")
    return anchor_headings("\n".join(out))


def _card_counts(fi):
    """What a field's index card says it holds.

    "0 images \u00b7 0 catalogs" reads as a broken release rather than as one
    that ships detector frames while its mosaics are still being drizzled, so
    the exposure count is named whenever a release has one and the frames are
    all it has.
    """
    n_exp = fi.get("n_exposures") or 0
    if not fi["n_images"] and not fi["n_catalogs"] and n_exp:
        return f"{n_exp:,} detector-frame exposures"
    parts = [f"{fi['n_images']} images", f"{fi['n_catalogs']} catalogs"]
    if n_exp:
        parts.append(f"{n_exp:,} exposures")
    return " \u00b7 ".join(parts)


def _field_cards(fields_info):
    out = ["<div class=grid>"]
    for fi in fields_info:
        thumb = (f"<img src='{html.escape(fi['preview'])}' alt='{fi['field']}'>"
                 if fi["preview"] else "")
        out.append(
            f"<a class=card href='{fi['field']}.html'>{thumb}"
            f"<div class=body><b>{html.escape(fi['field'])}</b><br>"
            f"<span class=muted>{_card_counts(fi)} · "
            f"{html.escape(fi['version'])}</span></div></a>")
    out.append("</div>")
    return out


def resolve_overview_geoms(roster, rebuilt, fresh, cached, read_from_disk):
    """Footprint geometry for every CMZ field on the roster.

    Split out of ``main`` for the reason the withholding rule was: which SOURCE
    a field's footprint comes from is as much of a decision as drawing it, and
    inline it could only be asserted by reading the source.

    ``roster`` is ``{field: card-entry}``, and only entries with ``group`` None
    are mapped -- this is a CMZ panel, and `galactic_plane` / `globular_clusters`
    fields are elsewhere on sky.  The rule lives here rather than only at the
    per-field append it mirrors, because the carry-forward paths below reach
    fields that append never sees: the first build to resolve w51, wd1 and wd2
    from disk put all three on the map, and l = 284..49 deg flattened every real
    CMZ footprint to nothing (viewBox height 415.6 -> 170.2, 10 fields -> 13).

    Three sources, in this order:

    * ``fresh`` -- ``field_overview.collect`` ran on it this build;
    * ``cached`` -- the ``_overview_geoms.json`` sidecar, so a subset run does
      not re-read every other field's mosaic headers;
    * ``read_from_disk(field, href)`` -- the authority.  A field on the roster
      that is in neither of the above is read now.  Without this the FIRST
      subset build on a site whose sidecar does not exist yet truncates the map
      exactly as #812 describes, and the sidecar would be the only thing
      standing between a partial build and a wrong page.

    A field REBUILT this run that yielded no geometry is left OFF, never filled
    in from the cache: ``collect`` returning nothing means its mosaics are
    unreadable *now*, and drawing the previous build's footprint would have the
    map assert a coverage the release has just stopped shipping.
    """
    rebuilt = set(rebuilt or ())
    out = {}
    for field in sorted(roster):
        if (roster[field] or {}).get("group") is not None:
            continue
        href = f"{field}.html"
        if field in fresh:
            out[field] = fresh[field]
        elif field in rebuilt:
            continue
        elif (cached.get(field) or {}).get("polys"):
            out[field] = dict(cached[field], href=href)
        else:
            geom = read_from_disk(field, href)
            if geom:
                out[field] = geom
    return [out[f] for f in sorted(out)]


#: Standing quicklook views that live beside the release but are not part of it.
#:
#: Two different paths, deliberately spelled differently.  The monitor is a
#: subdirectory of THIS site (``htdocs/jwst-gc/monitor/``, deployed separately
#: by ``scripts/monitoring/deploy_monitor.sh`` and protected from this site's
#: ``rsync --delete``), so it is reached relatively and keeps working from a
#: staging copy or a ``file://`` build.  The HiPS viewer lives under a different
#: docroot on the same host (``htdocs/avm_images/``), which a relative link can
#: only reach by climbing out of the release tree -- correct on the server and
#: broken everywhere else -- so it is named absolutely.
QUICKLOOKS = (
    ("monitor/", "Observing monitor",
     "Program 10678 tile by tile: what has executed, what is scheduled, "
     "what was skipped, over the survey's own imagery."),
    ("https://starformation.astro.ufl.edu/avm_images/jwst_gc_aladin.html",
     "HiPS sky viewer",
     "Pan and zoom the JWST CMZ and Treasury mosaics, NIRCam and MIRI, "
     "blended over VVV / Spitzer / MeerKAT context."),
)

#: Built by ``scripts/quicklook/build_cmd_viewer.py`` into the same output
#: directory.  Linked only when the file is actually there: the builder needs
#: catalogs, and a card pointing at a 404 is worse than no card.
CMD_VIEWER_FILE = "cmd_explorer.html"
CMD_VIEWER_CARD = (
    CMD_VIEWER_FILE, "Color-magnitude explorer",
    "Per-pointing footprints over the sky, with the F212N vs F212N-F480M "
    "diagram for the whole sample and for whichever pointing is under the "
    "cursor.")

#: Built by ``scripts/quicklook/build_cmd_ccd_explorer.py``, gated the same way.
CMD_CCD_VIEWER_FILE = "cmd_ccd_explorer.html"
CMD_CCD_VIEWER_CARD = (
    CMD_CCD_VIEWER_FILE, "JWST × Roman color-magnitude and color-color explorer",
    "2′ Galactic cells, each shown in F212N−F480M vs F480M, F184−F212N vs "
    "F212N−F480M and F184−F212N vs F212N, with Roman F184 matched to JWST "
    "F212N. Press c to cycle the diagrams.")

#: Built by ``scripts/quicklook/build_panner.py``, gated the same way: it needs
#: the per-field HiPS layers, so on a machine without them the card would point
#: at a 404.
PANNER_FILE = "slow_panner.html"
PANNER_CARD = (
    PANNER_FILE, "Slow panner",
    "The Treasury mosaic at its own pixel scale, drifting across the "
    "pointings that have imagery. Nothing to drive -- leave it running.")


#: Written when a HiPS inventory is available (see hips_index.py).
HIPS_INDEX_CARD = (
    hips_index.INDEX_PAGE, "HiPS index",
    "Every HiPS sky map made from the release fields, grouped by field, with "
    "the tours and survey-wide views that combine them.")


#: Linear color wavelength tours: an Aladin Lite page whose slider steps
#: through RGB layers of three neighboring filters, bluest triplet to reddest.
#: They are built in the ACES_Aladin_tour repository and served from a
#: different docroot on the same host, so they are named absolutely, like the
#: HiPS viewer quicklook.  A field is listed here once its tour is deployed.
WAVELENGTH_TOUR_BASE = "https://starformation.astro.ufl.edu/Aladin_tours/"
WAVELENGTH_TOURS = {
    field: f"{field}_wavelength_tour_linear.html"
    for field in ("arches", "brick", "sgra", "sgrb2", "sgrc", "sickle", "w51",
                  "wd2")
}


#: Plain-text description of every column in the released catalogs.  One file
#: covers every field (the columns are the same pattern everywhere, with the
#: filter name substituted), so it is copied once into the site directory and
#: each field page links to it from its Catalogs heading.
CATALOG_COLUMNS_SRC = Path(__file__).with_name("catalog_columns.txt")
CATALOG_COLUMNS_NAME = "catalog_columns.txt"


def catalog_columns_html():
    """The column-description link under a field page's Catalogs heading."""
    return (f"<p><a class=btn href='{CATALOG_COLUMNS_NAME}'>Column descriptions "
            "(text)</a> <span class=muted>What each catalog column means, with "
            "units and flag values.</span></p>")


def wavelength_tour_html(field):
    """The tour link under a field page's mosaic heading, or ''."""
    page = WAVELENGTH_TOURS.get(field)
    if page is None:
        return ""
    return (f"<p><a class=btn href='{html.escape(WAVELENGTH_TOUR_BASE + page)}'>"
            "Open the color wavelength tour</a> "
            "<span class=muted>Aladin Lite view of the mosaics; the slider "
            "steps through color images of three neighboring filters, from "
            "the shortest wavelengths to the longest.</span></p>")


#: Per-field catalog manifold viewers (a WebGL density view of a field's
#: catalog in color-magnitude space) are built outside this script and dropped
#: into the site tree as ``<field>_manifold/``.  The 10678 Treasury one
#: predates that naming.  A field observed by several programs that do not
#: share a filter set (brick: 2221 o001, 1182 o004) gets one viewer per
#: observation, ``<field>_o<NNN>_manifold/``.  Linked only when the viewer's
#: own ``data/manifest.json`` is there and readable, like the CMD explorer card.
MANIFOLD_DIR_OVERRIDES = {"gc-treasury": "treasury_manifold"}


def manifold_infos(out_dir, field):
    """Every manifold viewer built for ``field``, in directory order."""
    if field in MANIFOLD_DIR_OVERRIDES:
        names = [MANIFOLD_DIR_OVERRIDES[field]]
    else:
        names = [f"{field}_manifold"] + sorted(
            p.name for p in Path(out_dir).glob(f"{field}_o[0-9][0-9][0-9]_manifold"))
    infos = (manifold_info(out_dir, field, name=n) for n in names)
    return [i for i in infos if i is not None]


def manifold_info(out_dir, field, name=None):
    """Describe ``field``'s manifold viewer from its manifest, or None.

    Everything the page says about the viewer comes from the viewer's own
    ``data/manifest.json``, so the link cannot claim more than the build did.
    """
    if name is None:
        name = MANIFOLD_DIR_OVERRIDES.get(field, f"{field}_manifold")
    root = Path(out_dir) / name
    if not (root / "index.html").is_file():
        return None
    try:
        m = json.loads((root / "data" / "manifest.json").read_text())
    except (OSError, ValueError):
        return None
    if not isinstance(m, dict) or not isinstance(m.get("n"), int) or m["n"] <= 0:
        return None
    sample = m.get("sample") if isinstance(m.get("sample"), dict) else {}
    source = m.get("source") if isinstance(m.get("source"), dict) else {}
    caveats = m.get("caveats") if isinstance(m.get("caveats"), list) else []
    title = str(m.get("title") or "")
    return {"href": f"{name}/",
            "title": title,
            "n": m["n"],
            "prototype": "prototype" in title.lower(),
            "created": str(m.get("created") or ""),
            "parent": str(sample.get("parent") or ""),
            "release_version": str(source.get("release_version") or ""),
            "caveats": [str(c) for c in caveats]}


def manifold_link_html(info, page_version=None, labelled=False):
    """The viewer link under a field page's Catalogs heading.

    ``labelled`` names the viewer by its title (minus "(prototype)", which
    the tag already says), for a page that links more than one.
    """
    tag = " <span class=tag>prototype</span>" if info["prototype"] else ""
    label = "Open the catalog manifold viewer"
    if labelled and info.get("title"):
        name = re.sub(r"\s*\(prototype\)\s*", " ", info["title"],
                      flags=re.I).strip()
        label = f"Open the {name} viewer"
    desc = f"{info['n']:,} stars"
    if info["parent"]:
        desc += f" from {info['parent']}"
    desc += "."
    # The viewer is rebuilt on its own schedule from whatever catalogs it was
    # pointed at.  Claim it matches this release only when its manifest says
    # it was built from this release's files.
    if page_version and info["release_version"] == page_version:
        prov = "Built from this release's catalog files."
    elif info["release_version"]:
        prov = (f"Built from the {info['release_version']} catalog files; "
                "it can differ from the catalog files listed below.")
    else:
        when = f" as of {info['created']}" if info["created"] else ""
        prov = (f"Built from the pipeline catalogs{when}; it can differ from "
                "the catalog files listed below.")
    out = [f"<p><a class=btn href='{html.escape(info['href'])}'>"
           f"{html.escape(label, quote=False)}</a>{tag} "
           f"<span class=muted>{html.escape(desc, quote=False)} "
           f"{html.escape(prov, quote=False)} "
           "WebGL; best on a desktop GPU.</span></p>"]
    if info["caveats"]:
        out.append("<details class=muted><summary>Viewer caveats</summary><ul>"
                   + "".join(f"<li>{html.escape(c, quote=False)}</li>"
                           for c in info["caveats"])
                   + "</ul></details>")
    return "\n".join(out)


def _quicklook_cards(quicklooks):
    """Link cards for the analyses that sit alongside the release."""
    out = ["<h2>Quicklook analyses</h2>",
           "<div class=muted>Interactive views built from the same data. "
           "They are regenerated on their own schedules, so they can be ahead "
           "of or behind the release below.</div>",
           "<div class=grid>"]
    for href, title, blurb in quicklooks:
        out.append(
            f"<a class=card href='{html.escape(href)}'>"
            f"<div class=body><b>{html.escape(title)}</b><br>"
            f"<span class=muted>{html.escape(blurb)}</span></div></a>")
    out.append("</div>")
    return out


def render_index(fields_info, overview_html="", quicklooks=QUICKLOOKS):
    out = [page_head("JWST Galactic Center survey — data release")]
    out.append("<header><h1>JWST Galactic Center survey</h1>")
    out.append("<div class=muted>Final reduced mosaics, residual/model images, and "
               "PSF photometry catalogs.</div></header><main>")
    out.append("<p>Select a field. Image and catalog downloads are served via the "
               "<b>JWST root</b> Globus collection (free login required).</p>")

    # group fields into sections; Galactic Center (group None) first, then the
    # rest in a stable order. Single group -> no section header (back-compat).
    groups = {}
    for fi in fields_info:
        groups.setdefault(fi.get("group"), []).append(fi)
    if len(groups) <= 1:
        out += _field_cards(fields_info)
        # the overview maps the Galactic Centre fields, which in the single-group
        # case is the whole index -- so it still belongs directly after the cards
        if overview_html:
            out.append(overview_html)
    else:
        order = sorted(groups, key=lambda g: (g is not None, g or ""))
        for g in order:
            out.append(f"<h2>{html.escape(GROUP_TITLE.get(g, g or 'Other'))}</h2>")
            out += _field_cards(groups[g])
            # below the Galactic Centre section, above the other groups: the
            # panel maps CMZ fields only, so it must not float away from them
            if g is None and overview_html:
                out.append(overview_html)
    if quicklooks:
        out += _quicklook_cards(quicklooks)
    out.append("</main>")
    out.append(footer())
    out.append("</body></html>")
    return anchor_headings("\n".join(out))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fields", nargs="+", default=["cloudc"])
    parser.add_argument("--version", default="v1.0-2026.06")
    parser.add_argument("--release-root",
                        default="/orange/adamginsburg/jwst/releases")
    parser.add_argument("--out", default="/orange/adamginsburg/jwst/releases/site")
    parser.add_argument("--cmz-hips",
                        help="site-relative URL of the CMZ two-color HiPS "
                             "(e.g. cmz/hips/CMZ_color). If given, writes "
                             "cmz_explorer.html with an Aladin Lite pane and links "
                             "it from the index.")
    parser.add_argument("--cmz-cat-hips",
                        help="site-relative URL of the catalog HiPS (optional)")
    parser.add_argument("--hips-inventory",
                        help="HiPS inventory JSON written by hips_index.py "
                             f"(default: <out>/{hips_index.INVENTORY_NAME}); "
                             "without one the HiPS sections are omitted")
    parser.add_argument("--cmz-moc",
                        help="site-relative URL of the coverage MOC .fits (optional)")
    parser.add_argument("--include-unpublished", action="store_true",
                        help="also build pages for versions with no public Globus "
                             "read rule (staged, not released). For a private "
                             "preview into a scratch --out; never deploy it "
                             "(issue #1487)")
    args = parser.parse_args(argv)

    # Which staged versions are RELEASED is decided by the collection's read
    # rules, not by MANIFEST.json being on disk (issue #1487).  Read them before
    # anything is written: if they cannot be read, stop with the previous site
    # untouched.  Guessing either way is worse.  "All public" puts a private
    # version on the landing page now that versions sort numerically, and
    # "none public" empties the site, which `deploy_site.sh --delete` then
    # mirrors onto the server.  `refresh_offsets.sh` skips the deploy on a
    # non-zero exit.
    if args.include_unpublished:
        public_paths = None
        print("note: --include-unpublished -- building pages for staged versions "
              "too; do not deploy this build", file=sys.stderr)
    elif release_visibility.collection_path(args.release_root) is None:
        # A scratch release root (tests, previews) is not on the collection, so
        # no rule can apply to it and none is read.  Say so: a real release
        # root that somehow reads as off the collection would otherwise give
        # every staged version a page with no word in the log.
        public_paths = None
        print(f"note: --release-root {args.release_root} is not under the Globus "
              f"collection root {release_visibility.GLOBUS_COLLECTION_ROOT}; "
              "staged versions are not filtered", file=sys.stderr)
    else:
        try:
            public_paths = release_visibility.list_public_rule_paths()
            if not public_paths:     # never a real state; see list_public_rule_paths
                raise release_visibility.ACLListingError("no public read rule listed")
        except release_visibility.ACLListingError as err:
            raise SystemExit(
                "REFUSING to build the site: the collection's Globus read rules "
                f"could not be listed, so which staged versions are public is "
                f"unknown.\n  {err}\nNothing was written. Re-run once the "
                "Globus CLI works, or pass --include-unpublished for a private "
                "preview build (never deploy that one).")

    out_dir = Path(args.out)
    hips_inventory = hips_index.load_inventory(
        args.hips_inventory or out_dir / hips_index.INVENTORY_NAME)
    assets = out_dir / "assets"
    assets.mkdir(parents=True, exist_ok=True)

    hidden_versions = {}     # field -> staged versions with no public read rule

    def discover_versions(field):
        """Released versions of a field, latest first.

        The sort is numeric (`release_version_key`).  As text, ``v1.10-2026.12``
        sorts below ``v1.9-2026.10``, so the landing page stayed on the older
        version (#1487).  A version whose directory has no anonymous or
        all-authenticated read rule is staged, not released, and gets no page
        (`release_visibility`).
        """
        root = Path(args.release_root)
        found = [p.name for p in root.iterdir() if p.is_dir()
                 and (field_release_dir(field, p.name, args.release_root) / "MANIFEST.json").is_file()]
        found.sort(key=release_version_key, reverse=True)
        if public_paths is None:
            return found
        hidden = [v for v in found if not release_visibility.is_public(
            field_release_dir(field, v, args.release_root), public_paths)]
        if hidden and field not in hidden_versions:
            hidden_versions[field] = hidden
            print(f"  {field}: no page for {', '.join(hidden)} -- staged, but no "
                  f"public Globus read rule (stage_release.py --set-acl --public "
                  f"grants one)")
        return [v for v in found if v not in hidden]

    fields_info = []
    overview_entries = []          # (field, latest release dir, index-relative href)
    for field in args.fields:
        versions = discover_versions(field)
        # A page this build no longer writes would otherwise stay in --out, and
        # `deploy_site.sh` would keep serving it: the out dir is never cleared.
        # Only a version page (`<field>.<version>.html`) for a version that is
        # on disk but not public is removed.  Anything else is left alone.
        for v in hidden_versions.get(field, ()):
            stale_page = out_dir / f"{field}.{v}.html"
            if stale_page.is_file():
                stale_page.unlink()
                print(f"  {field}: removed {stale_page.name} -- {v} is not public")
        if not versions:
            # Every staged version of this field is private: its landing page
            # from an earlier build would go on being served, and the index
            # would keep its card (the roster drops a card only when the page
            # is gone).  A field with nothing staged at all is left alone.
            landing = out_dir / f"{field}.html"
            if hidden_versions.get(field) and landing.is_file():
                landing.unlink()
                print(f"  {field}: removed {landing.name} -- no version is public")
            print(f"skip {field}: no released version (MANIFEST.json and a public "
                  f"read rule)")
            continue
        latest = versions[0]
        latest_dir = field_release_dir(field, latest, args.release_root)

        # Preview from the latest version that HAS one -- a re-stage that ships the
        # same mosaics under a new version usually has no preview/ of its own, and
        # falling off the latest version would blank the field's card on the index.
        preview_rel = None
        preview_channels = None
        preview_version = None
        previews = []
        for v in versions:
            vdir = latest_dir if v == latest else field_release_dir(field, v, args.release_root)
            previews = sorted((vdir / "preview").glob("*.jpg")) \
                if (vdir / "preview").is_dir() else []
            if previews:
                preview_version = v
                if v != latest:
                    print(f"  {field}: no preview in {latest}, using {v}'s")
                break
        # Curated images first -- the published renders, better than anything
        # the planner makes.
        #
        # They are NOT independent of the mosaics they were rendered from, and
        # an earlier version of this comment said they were.  gc2211 o050's
        # render predates the quarantine of its own source by one day, and the
        # page was promoting it as the field's primary image while the mosaic
        # it came from had been repudiated.
        #
        # Withhold on the OBSERVATION, not the band.  gc2211 is five
        # observations in one field and all five share F200W/F277W, so a
        # band-level test cannot express "o050 is repudiated, o049 is fine" --
        # it withholds o049, the one region whose astrometry is actually good
        # (~50 mas, against o050's 5.6").  The curated filenames and the
        # registry both carry the obs token.
        #
        # Deliberate: this reads the LATEST manifest whichever version's page is
        # being built, so an older version's page inherits the newest
        # repudiations.  A curated render is a property of the FIELD -- one
        # picture, linked from every version -- not of a release, so the newest
        # word on whether its mosaic is still good is the right one to obey.
        # The effect is that a frozen v1.0 page can lose a curated image on the
        # strength of a v1.2-era quarantine, which is the intended direction.
        try:
            _lm = json.loads((field_release_dir(field, latest, args.release_root)
                              / "MANIFEST.json").read_text())
        except (OSError, ValueError) as err:
            # Silence here disabled curated withholding entirely and published
            # every render, with nothing said.
            print(f"  {field}: WARNING cannot read the latest MANIFEST "
                  f"({err}); curated withholding is DISABLED for this field")
            _lm = None
        withheld_obs, withheld_bands_c, known_obs_c = \
            curated_withholding_inputs(_lm)

        curated_items = []
        curated_prov = []
        for entry in curated_images.for_field(field):
            _why = curated_withheld_reason(entry, withheld_obs,
                                           withheld_bands_c,
                                           known_obs=known_obs_c)
            if _why:
                print(f"  {field}: WITHHOLDING curated {entry['stem']} -- {_why}")
                continue
            dest = assets / f"curated_{entry['stem']}.jpg"
            try:
                web_jpeg(entry["file"], dest)
            except (OSError, ValueError) as err:
                print(f"  {field}: could not prepare {entry['stem']}: {err}")
                continue
            try:
                prov = curated_provenance(
                    entry, dest, sidecar=assets / f"curated_{entry['stem']}.json")
            except (OSError, ValueError) as err:
                # A record that cannot be written is a reason to say so, not to
                # delete a picture that rendered fine.  Sharing one handler with
                # web_jpeg meant an unwritable sidecar dropped the field's
                # primary image from the page.
                print(f"  {field}: WARNING no provenance for {entry['stem']}: "
                      f"{err}")
                prov = None
            if prov:
                curated_prov.append(prov)
            if prov and prov["avm"] == "absent":
                # not fatal -- some renders genuinely carry no AVM -- but it is
                # the difference between a picture and a positioned picture, so
                # it is said out loud rather than discovered later
                print(f"  {field}: curated {entry['stem']} published without AVM")
            curated_items.append((f"assets/{dest.name}", curated_images.caption(entry)))
        for gone in curated_images.missing(field):
            print(f"  {field}: curated image listed but not on disk: "
                  f"{os.path.basename(gone)}")
        # The provenance record for every curated render actually published.
        # A staged mosaic reaches the page through MANIFEST.json; a curated
        # render is not staged, so this file is the equivalent -- what it was
        # made from, the checksum of that source, the checksum of the bytes
        # served, and whether the AVM astrometry survived publication.
        if curated_prov:
            (out_dir / f"{field}_curated.json").write_text(
                json.dumps({"field": field, "images": curated_prov},
                           indent=1, sort_keys=True))

        preview_items = []
        preview_from_curated = False
        if curated_items:
            # the front page shows the beautified image, not a generated one
            shutil.copy2(assets / os.path.basename(curated_items[0][0]),
                         assets / f"{field}.jpg")
            preview_rel = f"assets/{field}.jpg"
            # ... and the FIELD page must not then render it a second time
            # under the generated preview's caption and provenance.
            preview_from_curated = True
        if previews:
            if not curated_items:
                shutil.copy2(previews[0], assets / f"{field}.jpg")
                preview_rel = f"assets/{field}.jpg"
            parts = previews[0].stem.split("_rgb_")
            if len(parts) == 2 and parts[1].count("_") == 2:
                preview_channels = [c.upper() for c in parts[1].split("_")]
            # The index card keeps ONE thumbnail; the field page shows them all
            # -- but in PLAN order and restricted to the plan, not whatever the
            # directory happens to hold. `preview/` is never emptied, so a glob
            # shows leftovers from an older plan (brick had 5 files for a
            # 4-preview plan) under a caption claiming the set is complete.
            by_stem = {src.stem: src for src in previews}
            # read the plan from the version the previews were rendered from
            specs = preview_plan.plan(field_release_dir(
                field, preview_version, args.release_root))
            planned = make_preview_rgb.planned_stems(field, specs)
            ordered = [next(iter(make_preview_rgb.planned_stems(field, [spec])))
                       for spec in specs]
            for stem in ordered:
                src = by_stem.get(stem)
                if src is None:
                    continue
                shutil.copy2(src, assets / f"{stem}.jpg")
                preview_items.append((f"assets/{stem}.jpg", stem))
            unplanned = sorted(set(by_stem) - planned)
            if unplanned:
                print(f"  {field}: {len(unplanned)} preview(s) not in the plan, "
                      f"not shown: {', '.join(unplanned)}")

        # The catalogue diagrams.  Read from the version the CATALOGUES were
        # staged in, which is not always the latest: most fields' merged tables
        # are still the v1.0/v1.1 ones while their imagery has been re-staged
        # since.  Falling off the latest version would have shown no diagram
        # for every field but the three re-staged this cycle.
        diagram_items = []
        for v in versions:
            # `<release_root>/diagrams/<version>/<field>/`, NOT inside the
            # version tree: a published release must stay inert, and a file
            # added to it later makes its own MANIFEST/CHECKSUMS wrong
            # (review of #869).
            ddir = Path(args.release_root) / "diagrams" / v / field
            found = sorted(ddir.glob(f"{field}_ccd*.png")) if ddir.is_dir() else []
            if not found:
                continue
            for src in found:
                meta = src.with_suffix(".json")
                if not meta.is_file():
                    continue
                try:
                    info = json.loads(meta.read_text())
                except (OSError, ValueError):
                    continue
                shutil.copy2(src, assets / src.name)
                diagram_items.append((f"assets/{src.name}", info))
            if diagram_items:
                if v != latest:
                    print(f"  {field}: catalogue diagram(s) from {v}")
                break

        # one page per region for the latest (<field>.html) + one per older version
        for v in versions:
            manifest = json.loads(
                (field_release_dir(field, v, args.release_root) / "MANIFEST.json").read_text())
            # `withheld_reasons`, not `superseded_reasons`: the page's question
            # is "may these bytes be published", which is wider than "did the
            # source change since staging" by the MISSING state.  Reading the
            # narrower one is #837 -- w51's page then published exactly the two
            # bands whose sources had been moved out of the tree as fabricated,
            # and withheld the ten real ones.
            stale_reasons = release_freshness.withheld_reasons(manifest)
            stale_files = sorted(stale_reasons)
            if stale_files and v == latest:
                counts = collections.Counter(stale_reasons.values())
                print(f"  {field}: WITHHOLDING {len(stale_files)} image(s) -- "
                      + ", ".join(f"{n} {state}" for state, n
                                  in sorted(counts.items())))
            page = render_field_page(field, manifest, preview_rel, preview_channels,
                                     superseded=stale_files,
                                     reasons=stale_reasons,
                                     curated=curated_items,
                                     curated_prov=curated_prov,
                                     preview_from_curated=preview_from_curated,
                                     all_versions=versions,
                                     preview_version=preview_version,
                                     previews=preview_items,
                                     diagrams=diagram_items,
                                     manifold=(manifold_infos(out_dir, field)
                                               if v == latest else None),
                                     # the served layers today: a frozen
                                     # older page must not claim them
                                     hips_inventory=(hips_inventory
                                                     if v == latest else None),
                                     # only the CURRENT version's page: the
                                     # offsets are re-measured continuously, so
                                     # a frozen older page must not carry
                                     # today's table as if it described it
                                     release_dir=(field_release_dir(
                                         field, v, args.release_root)
                                         if v == latest else None),
                                     # every version: a notice corrects the
                                     # version it sits in, older ones included
                                     notices=release_notices(field_release_dir(
                                         field, v, args.release_root), manifest))
            fname = f"{field}.html" if v == latest else f"{field}.{v}.html"
            (out_dir / fname).write_text(page)
            if v == latest:
                def write_urls(suffix, cats):
                    urls = published_urls(manifest, stale_files, cats)
                    if urls:
                        (out_dir / f"{field}_{suffix}.txt").write_text("\n".join(urls) + "\n")
                write_urls("files", None)
                write_urls("images", {"image"})
                write_urls("catalogs", {"catalog"})
                write_urls("exposures", {EXPOSURE_CATEGORY})
                # One list per (observation, filter) group, beside that group's
                # bundle button.
                exposure_files = [f for f in manifest["files"]
                                  if f.get("category") == EXPOSURE_CATEGORY]
                for name, urls in exposure_group_urls(
                        field, exposure_files, stale_files).items():
                    (out_dir / name).write_text("\n".join(urls) + "\n")
                files = manifest["files"]
                fields_info.append({
                    "field": field, "version": manifest["version"],
                    "group": manifest.get("group"), "preview": preview_rel,
                    "n_images": sum(1 for f in files if f["category"] == "image"),
                    "n_catalogs": sum(1 for f in files if f["category"] == "catalog"),
                    "n_exposures": sum(1 for f in files
                                       if f["category"] == EXPOSURE_CATEGORY),
                })
                if manifest.get("group") is None:
                    # only the Galactic Centre group belongs on a CMZ map; the
                    # galactic_plane / globular_cluster fields are elsewhere on sky
                    overview_entries.append((field, latest_dir, f"{field}.html"))
        print(f"wrote {field}.html ({len(versions)} version(s): {', '.join(versions)})")

    cmz_explorer_link = None
    if args.cmz_hips:
        (out_dir / "cmz_explorer.html").write_text(render_cmz_explorer(
            args.cmz_hips, cat_hips_url=args.cmz_cat_hips, moc_url=args.cmz_moc))
        cmz_explorer_link = "cmz_explorer.html"
        print("wrote cmz_explorer.html (Aladin Lite pane)")

    # The on-sky overview reads each staged mosaic's HEADER only (i2d is a
    # rectified plain TAN grid, so WCS(header) is exact).  It is decorative: a
    # field whose mosaics cannot be read is simply left off the map, and if no
    # field yields geometry the panel is omitted entirely and the index is
    # exactly what it was before.
    # ---- the index covers every field the SITE has, not just this run's -------
    # `--fields <subset>` is the obvious way to refresh one field after
    # re-staging it, and it used to rewrite index.html from that subset alone:
    # a one-field rebuild silently reduced the front page from fifteen cards to
    # one, with every other field's page still sitting there unreachable. The
    # per-field pages are written independently, so only the index had this
    # coupling -- and nothing about the output said so.
    #
    # So the index is assembled from a small sidecar that accumulates: this
    # run's entries overwrite their own fields and every other field's entry is
    # carried forward. A full run is unchanged (it overwrites all of them);
    # a subset run now updates exactly what it rebuilt.
    roster_path = out_dir / "_fields_index.json"
    roster = {}
    if roster_path.is_file():
        try:
            for entry in json.loads(roster_path.read_text()):
                roster[entry["field"]] = entry
        except (OSError, ValueError, KeyError, TypeError):
            roster = {}          # unreadable sidecar: rebuilt from disk below
    # The sidecar is a CACHE, not the source of truth, and must not be the only
    # thing standing between a subset build and a truncated index: it does not
    # exist yet on any site built before this change, so keying solely off it
    # would let the very first partial build after deployment truncate exactly
    # as before. The authority is which `<field>.html` pages are on disk; the
    # sidecar only supplies their card metadata, and anything it is missing is
    # re-read from that field's staged manifest.
    rebuilt = {fi["field"] for fi in fields_info}
    for page in sorted(out_dir.glob("*.html")):
        name = page.stem
        if ("." in name or name in rebuilt or name in roster
                or name not in FIELDS):
            continue             # version pages, help pages, non-fields
        found = discover_versions(name)
        if not found:
            continue
        try:
            man = json.loads((field_release_dir(name, found[0], args.release_root)
                              / "MANIFEST.json").read_text())
        except (OSError, ValueError):
            continue
        thumb = f"assets/{name}.jpg"
        roster[name] = {
            "field": name, "version": man.get("version", found[0]),
            "group": man.get("group"),
            "preview": thumb if (out_dir / thumb).is_file() else None,
            "n_images": sum(1 for f in man.get("files", [])
                            if f.get("category") == "image"),
            "n_catalogs": sum(1 for f in man.get("files", [])
                              if f.get("category") == "catalog"),
        }
    carried = sorted(set(roster) - rebuilt)
    for info in fields_info:
        roster[info["field"]] = info
    # A field whose page is gone (dropped from the release) must not keep a card
    # pointing at a 404.
    roster = {f: e for f, e in roster.items() if (out_dir / f"{f}.html").is_file()}
    roster_path.write_text(json.dumps(list(roster.values()), indent=1,
                                      sort_keys=True))
    if carried:
        print(f"index: carrying forward {len(carried)} field(s) not rebuilt this "
              f"run ({', '.join(carried)})")
    index_fields = [roster[f] for f in sorted(roster)]

    # ---- and so does the on-sky overview, for exactly the same reason -------
    # The cards got the roster treatment above; the map did not, so it went on
    # regressing the same way in silence (#812).  Publishing
    # `cloudef_controlfield` alone redrew the panel from that one field: viewBox
    # `0 0 1068.0 322.4` -> `0 0 641.0 518.0`, axis range l = -0.5..0.75 ->
    # 0.36..0.46, and all nine `<a class="ov-field">` polygons replaced by the
    # control field's.  The build log said `16 on the index`, which was true of
    # the cards and false of the map -- the failure had no output of its own.
    #
    # The map is now drawn for every field on the ROSTER.  Geometry is cached in
    # a sidecar beside `_fields_index.json` so a subset run does not re-read
    # every other field's mosaic headers, and the cache follows the same rule:
    # it is a CACHE, never the authority.  A field that is on the roster and in
    # neither this run nor the sidecar is read from disk, or the first subset
    # build on a site with no sidecar yet would truncate exactly as before.
    geom_path = out_dir / "_overview_geoms.json"
    cached_geoms = {}
    if geom_path.is_file():
        try:
            for geom in json.loads(geom_path.read_text()):
                cached_geoms[geom["field"]] = geom
        except (OSError, ValueError, KeyError, TypeError):
            cached_geoms = {}          # unreadable sidecar: re-read from disk
    fresh_geoms = {g["field"]: g for g in field_overview.collect(overview_entries)}

    def _read_geom_from_disk(field, href):
        found = discover_versions(field)
        if not found:
            return None
        got = field_overview.collect(
            [(field, field_release_dir(field, found[0], args.release_root), href)])
        return got[0] if got else None

    overview_geoms = resolve_overview_geoms(
        roster, rebuilt, fresh_geoms, cached_geoms, _read_geom_from_disk)
    geom_path.write_text(json.dumps(overview_geoms, indent=1, sort_keys=True))
    carried_geoms = sorted({g["field"] for g in overview_geoms} - set(fresh_geoms))
    if carried_geoms:
        print(f"overview: carrying forward {len(carried_geoms)} field footprint(s) "
              f"not rebuilt this run ({', '.join(carried_geoms)})")
    if roster and not overview_geoms:
        print("note: no footprints readable -- on-sky overview omitted")
    overview_html = field_overview.section(overview_geoms)

    # The colour-magnitude explorer is built by a separate script on its own
    # schedule (it reads catalogs, not the staged release), so its presence is
    # tested rather than assumed -- a card pointing at a 404 is worse than none.
    quicklooks = list(QUICKLOOKS)
    if (out_dir / CMD_VIEWER_FILE).exists():
        quicklooks.append(CMD_VIEWER_CARD)
    if (out_dir / CMD_CCD_VIEWER_FILE).exists():
        quicklooks.append(CMD_CCD_VIEWER_CARD)
    if (out_dir / PANNER_FILE).exists():
        quicklooks.append(PANNER_CARD)
    if hips_inventory is not None:
        inv_path = Path(args.hips_inventory or out_dir / hips_index.INVENTORY_NAME)
        if inv_path.resolve() != (out_dir / hips_index.INVENTORY_NAME).resolve():
            shutil.copy2(inv_path, out_dir / hips_index.INVENTORY_NAME)
        (out_dir / hips_index.INDEX_PAGE).write_text(hips_index.render_index_page(
            sorted(roster), hips_inventory, page_head, footer))
        quicklooks.append(HIPS_INDEX_CARD)
    index_html = render_index(index_fields, overview_html=overview_html,
                              quicklooks=tuple(quicklooks))
    if cmz_explorer_link:
        # surface the explorer at the top of the index (additive; no-op otherwise)
        index_html = index_html.replace(
            "<main>",
            "<main><p class=muted style='font-size:1.1em'>🔭 "
            f"<a href='{cmz_explorer_link}'>Open the CMZ explorer</a> "
            "(interactive two-color HiPS + catalog).</p>", 1)
    (out_dir / "index.html").write_text(index_html)
    (out_dir / "download_help.html").write_text(render_help())
    # .txt extension so the web server serves it as text (a .py 500s under CGI)
    (out_dir / "get_globus_token_helper.txt").write_text(TOKEN_HELPER)
    shutil.copy2(CATALOG_COLUMNS_SRC, out_dir / CATALOG_COLUMNS_NAME)
    print(f"wrote index.html + download_help.html + get_globus_token_helper.txt "
          f"+ {CATALOG_COLUMNS_NAME} "
          f"({len(fields_info)} field(s) rebuilt, {len(index_fields)} on the "
          f"index) into {out_dir}")


if __name__ == "__main__":
    main()
