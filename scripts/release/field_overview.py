"""Whole-CMZ overview panel for the release index: where each field is on sky.

The index is a grid of cards, which says what exists but not *where*.  This adds
one framed panel showing every Galactic Centre field's real footprint over the
CMZ, with each footprint a link to that field's release page.

Two rendering paths, same geometry -- the arrangement ``jwst_gc_pipeline.monitoring.skyview``
arrived at, for the same reason:

* a **static SVG map**, inline, no script and no network.  Each field is an
  ``<a>`` wrapping its polygons, so the click-through is a plain link that works
  with JavaScript off, under a strict CSP, and from ``file://``;
* an **optional Aladin Lite upgrade**, loaded only when the reader asks for it,
  which swaps in pannable/zoomable sky with the survey's own JWST CMZ HiPS
  underneath.  Clicking a field there navigates to the same page.

Geometry comes from the staged mosaics themselves (``images/<FILT>/*_i2d.fits``):
an ``i2d`` is a rectified plain ``RA---TAN`` grid with no SIP, so
``astropy.wcs.WCS(header)`` on it is exact -- this is the case the
frame-WCS rule in CLAUDE.md explicitly exempts.  Only headers are read.

Drawn in **Galactic** coordinates: the CMZ fields span l ~ -0.6..+0.7, b ~ -0.15..+0.1,
so in l/b they lie along a grid line instead of diagonally across one, and the
panel can be a wide strip rather than mostly blank sky.  ``to_galactic`` falls
back to ICRS and labels the axes it actually has rather than claiming Galactic
and drawing something else -- though in practice ``footprint_polys`` needs
astropy too, so a build without it produces no panel at all rather than an ICRS
one.
"""
import glob
import html
import json
import math
import os

from jwst_gc_pipeline.aladin_controls import aladin_controls_js
from jwst_gc_pipeline.aladin_loader import ALADIN_JS_CDS, ALADIN_JS_URLS, ALADIN_TIMEOUT_MS

#: The survey's own imagery, first; the rest are context.  Same list the monitor
#: uses, so a reader recognises the two pages as one survey.
#:
#: The Spitzer entry read ``P/Spitzer/GLIMPSE360``, an ID the CDS MOCServer
#: matches nothing for -- so that button drew nothing on this page and never
#: had.  ``IPAC/P/GLIMPSE360`` is the real ID for that imagery, but IRSA serves
#: it without an ``Access-Control-Allow-Origin`` header and Aladin Lite v3 needs
#: one (it fetches tiles for a WebGL texture rather than loading them as
#: ``<img>``).  ``CDS/P/SPITZER/color`` is the CDS mirror of the same IRAC
#: composite, CORS-enabled, order 9, GC-centred.
#: The four JWST layers are named EXPLICITLY rather than through the
#: ``jwst_cmz_hips`` alias that used to lead this list.  That alias is a symlink
#: to ``jwst_nir_hips``, so "JWST CMZ" was the near-infrared mosaic wearing a
#: name that sounds like it covers everything -- and the MIRI mosaic beside it
#: (``jwst_miri_hips``, same order, same frame) was not offered at all.  Naming
#: the band in the label is the point: these are different sky at different
#: wavelengths, not one dataset.
#:
#: Verified reachable and CORS-enabled from this page's own origin, 2026-09-13
#: (Aladin reads tiles into a WebGL texture, so a host without
#: ``Access-Control-Allow-Origin`` renders nothing at all):
#:
#:   jwst_nir_hips               200  *  order 14  galactic
#:   jwst_miri_hips              200  *  order 14  galactic
#:   jwst_gc_treasury_hips       200  *  order 14  galactic
#:   jwst_gc_treasury_miri_hips  200  *  order 12  galactic
#:
#: The two treasury layers cover only what 10678 has observed so far, so they
#: are sparse and will stay that way for a while; they lead anyway because this
#: is the survey's own page.
_AVM = 'https://starformation.astro.ufl.edu/avm_images/'

SURVEYS = (
    ('CMZ NIR', _AVM + 'jwst_nir_hips/'),
    ('CMZ MIRI', _AVM + 'jwst_miri_hips/'),
    ('Treasury NIRCam', _AVM + 'jwst_gc_treasury_hips/'),
    ('Treasury MIRI', _AVM + 'jwst_gc_treasury_miri_hips/'),
    # Same F770W sky, background-matched between tiles; offered beside the
    # plain layer so the matching can be switched against rather than assumed.
    ('Treasury MIRI bg-matched', _AVM + 'jwst_gc_treasury_miri_bgmatch_hips/'),
    ('CMZ RGB', _AVM + 'rgb_final_uncropped_hips/'),
    # Roman first-look color image (NASA, 2026-12-07): not JWST data, covers
    # the Galactic Center only.
    ('Roman GC first look', _AVM + 'Roman_FirstLook_GalacticCenter_hips/'),
    ('Spitzer', 'CDS/P/SPITZER/color'),
    ('2MASS', 'P/2MASS/color'),
    ('DSS', 'P/DSS2/color'),
)

#: PINNED, not `latest`: this is a third-party script the live index loads, and
#: `latest` lets the API change under a published page (the upgrade path already
#: has to survive `A.init` not being a promise -- see the loader).  The pin
#: tracks the version the pattern is OBSERVED working on -- roman_footprint_gc
#: runs against `latest`, which resolves to this today -- not simply the newest
#: available; bump it when that page is seen working on a later one.
#:
#: CDS is the FIRST source the loader below tries.  aladin.cds.unistra.fr went
#: down for an extended period on 2026-10-28 (connect hung ~25 s, then
#: refused), so the loader falls back to the self-hosted copies; see
#: jwst_gc_pipeline.aladin_loader.
ALADIN_JS = ALADIN_JS_CDS

#: Every source the loader tries, in order: the loader builds one `<script>`
#: element at a time and moves to the next source when one fails to load
#: (`onerror`) or has not loaded within ALADIN_TIMEOUT_MS, so the panel still
#: works when CDS is down or hangs.
ALADIN_JS_SOURCES = ALADIN_JS_URLS

#: Distinguishable at small size against a dark background, in a fixed order so
#: a field keeps its colour between builds (the index is regenerated often).
PALETTE = ('#46bcd6', '#f6c453', '#a78bfa', '#4ade80', '#ff8ba0',
           '#7dd3fc', '#fb923c', '#c4b5fd', '#86efac', '#fca5a5',
           '#67e8f9', '#fcd34d')

#: Padding around the drawn footprints, as a fraction of the larger span.
PAD_FRAC = 0.06
#: Width of the plotted sky box; the viewBox is this plus the margins.
SVG_W = 1000.0
#: Clamp on the drawn height so one stray field cannot make a page-tall panel.
SVG_H_MAX = 460.0
#: Room outside the sky box for tick labels and axis titles.  Without it the
#: leftmost longitude tick is half off the canvas and the axis title sits on the
#: ticks.
MARGIN_LEFT, MARGIN_RIGHT, MARGIN_TOP, MARGIN_BOTTOM = 42.0, 26.0, 18.0, 40.0


#: A single JWST mosaic is arcminutes across.  Anything wider than this is a
#: broken WCS, not a footprint.
MAX_FOOTPRINT_DEG = 5.0


def usable_poly(poly):
    """Is this a polygon a real mosaic could have produced?

    Two ways a header parses cleanly and still yields nonsense:

    * **non-finite corners** -- ``math.ceil(nan)`` in the graticule raises, and
      nothing above ``main()`` catches it, so ``index.html`` is never written:
      one bad file would cost the whole site build;
    * **an implausible extent** -- a CDELT typo gives a footprint hundreds of
      degrees across, and ``_projection`` takes a raw min/max over every corner,
      so ONE such polygon rescales the map until every real field is sub-pixel.
    """
    if not all(math.isfinite(v) for pt in poly for v in pt):
        return False
    return _extent_deg(poly) <= MAX_FOOTPRINT_DEG


def _extent_deg(poly):
    """Angular size of a polygon's bounding box, degrees (RA scaled by cos dec)."""
    ras = [p[0] for p in poly]
    decs = [p[1] for p in poly]
    span_ra = (max(ras) - min(ras)) * math.cos(math.radians(sum(decs) / len(decs)))
    return max(abs(span_ra), max(decs) - min(decs))


def _science_mosaics(field_dir):
    """Staged science mosaics (not the residual/model images) under a field."""
    pattern = os.path.join(str(field_dir), 'images', '**', '*_i2d.fits')
    return sorted(p for p in glob.glob(pattern, recursive=True)
                  if '_residual' not in os.path.basename(p)
                  and '_model' not in os.path.basename(p))


def footprint_polys(field_dir):
    """Sky polygons (lists of ``(ra, dec)`` in degrees) for one staged field.

    One polygon per staged science mosaic.  Returns ``[]`` when the field has no
    readable mosaic -- a missing or corrupt image must cost the field its outline,
    never the whole index.
    """
    try:
        from astropy.io import fits
        from astropy.wcs import WCS
    except ImportError:
        return []
    polys = []
    for path in _science_mosaics(field_dir):
        try:
            header = fits.getheader(path, 'SCI')
            corners = WCS(header).calc_footprint(header)
        except (OSError, KeyError, ValueError):
            continue
        if corners is None or len(corners) < 3:
            continue
        poly = [(float(a), float(d)) for a, d in corners]
        if not usable_poly(poly):
            # a readable-but-WRONG header must cost this mosaic its outline, not
            # the panel (or the whole build) -- and must say so rather than
            # vanishing quietly
            print(f"  overview: {os.path.basename(path)} has an unusable "
                  f"footprint (non-finite, or {_extent_deg(poly):.1f} deg "
                  f"across) -- skipped")
            continue
        polys.append(poly)
    return polys


def to_galactic(polys):
    """``(polys_in_frame, frame_name)``.  Galactic when astropy is importable.

    Longitudes are wrapped at 180 deg so the CMZ (which straddles l = 0) is one
    continuous strip rather than two clumps at either end of a 0..360 axis.
    """
    if not polys:
        return [], 'icrs'
    try:
        import numpy as np
        from astropy.coordinates import SkyCoord
    except ImportError:
        return polys, 'icrs'
    counts = [len(p) for p in polys]
    flat = np.array([pt for poly in polys for pt in poly], dtype=float)
    gal = SkyCoord(flat[:, 0], flat[:, 1], unit='deg', frame='icrs').galactic
    lon = gal.l.wrap_at('180d').deg
    lat = gal.b.deg
    out, i = [], 0
    for n in counts:
        out.append([(float(lon[j]), float(lat[j])) for j in range(i, i + n)])
        i += n
    return out, 'galactic'


def collect(entries):
    """Geometry for each field that has one.

    ``entries`` is an iterable of ``(field, field_dir, href)``.  Fields whose
    mosaics cannot be read are dropped, so the panel shows what it can rather
    than nothing.
    """
    out = []
    for field, field_dir, href in entries:
        polys = footprint_polys(field_dir)
        if polys:
            out.append({'field': field, 'href': href, 'polys': polys})
    return out


def _json_for_script(obj):
    """JSON safe to inline in a ``<script>`` element.

    ``json.dumps`` escapes neither ``<`` nor ``/``, so a field name or href
    containing ``</script>`` closes the element early and the remainder of the
    payload is parsed as HTML.  ``\\u003c`` is still valid JSON and cannot start
    a tag.
    """
    return json.dumps(obj).replace('<', '\\u003c')


def _mean_point(polys):
    pts = [pt for poly in polys for pt in poly]
    return (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))


def _nice_step(span):
    """A round grid step giving roughly 4-8 lines across ``span``."""
    if span <= 0:
        return 1.0
    raw = span / 6.0
    mag = 10.0 ** math.floor(math.log10(raw))
    for mult in (1.0, 2.0, 2.5, 5.0, 10.0):
        if raw <= mult * mag:
            return mult * mag
    return 10.0 * mag


def _projection(geoms, frame):
    """Linear sky->pixel mapping plus the drawn extent.

    Plate carrée with the longitude axis compressed by ``cos(lat)``, which is an
    equal-scale projection to well under a pixel over the ~1 deg the CMZ spans.
    Longitude increases to the LEFT, the convention for a Galactic map.
    """
    pts = [pt for g in geoms for poly in g['polys'] for pt in poly]
    lon = [p[0] for p in pts]
    lat = [p[1] for p in pts]
    lon0, lon1 = min(lon), max(lon)
    lat0, lat1 = min(lat), max(lat)
    coslat = math.cos(math.radians((lat0 + lat1) / 2.0)) or 1.0
    pad = PAD_FRAC * max((lon1 - lon0) * coslat, lat1 - lat0, 1e-6)
    lon0 -= pad / coslat
    lon1 += pad / coslat
    lat0 -= pad
    lat1 += pad
    w_sky = (lon1 - lon0) * coslat
    h_sky = lat1 - lat0
    scale = SVG_W / w_sky if w_sky > 0 else 1.0
    height = h_sky * scale
    if height > SVG_H_MAX:                 # keep the panel a strip, not a wall
        scale *= SVG_H_MAX / height
        height = SVG_H_MAX
    width = w_sky * scale

    def project(lon_deg, lat_deg):
        # longitude increases leftward, latitude upward; offset into the margins
        x = MARGIN_LEFT + (lon1 - lon_deg) * coslat * scale
        y = MARGIN_TOP + (lat1 - lat_deg) * scale
        return x, y

    return project, (lon0, lon1, lat0, lat1), (width, height)


#: Vertical separation between two field labels, in viewBox units (font is 14px
#: in the same units, so this is one line plus a little air).
LABEL_DY = 17.0
#: Approximate advance width per character at that font size.  Only used to
#: decide whether two labels would overlap, so an estimate is enough.
LABEL_CHAR_W = 7.6


def label_half_width(name):
    return 0.5 * LABEL_CHAR_W * len(name)


def _spread_labels(labels):
    """Nudge overlapping labels apart vertically.

    The CMZ fields are not evenly spread -- arches, quintuplet, sickle and
    gc2211 sit within ~0.1 deg of each other -- so centroid labels collide and
    become unreadable exactly where the map is busiest.  A label that would
    overlap an already-placed one is pushed below it; the marker (the polygon)
    never moves, only its name.

    ``labels`` is a list of ``[x, y, half_width]``; modified in place and
    returned.
    """
    for index in range(len(labels)):
        x, y, half = labels[index]
        for _ in range(len(labels)):        # bounded: one pass per label, at most
            # clear the LOWEST colliding neighbour, not whichever came last in
            # the list -- taking the last one can leave the label still overlapping
            # an earlier one it had already been pushed past
            below = [other_y for other_x, other_y, other_half in labels[:index]
                     if abs(x - other_x) < half + other_half
                     and abs(y - other_y) < LABEL_DY]
            if not below:
                break
            y = max(below) + LABEL_DY
        labels[index] = [x, y, half]
    return labels


def _fmt(value):
    text = f'{value:.3f}'.rstrip('0').rstrip('.')
    return text or '0'


def _graticule(project, bounds, size, frame):
    lon0, lon1, lat0, lat1 = bounds
    width, height = size
    top, bottom = MARGIN_TOP, MARGIN_TOP + height
    left, right = MARGIN_LEFT, MARGIN_LEFT + width
    lon_label = 'l' if frame == 'galactic' else 'RA'
    lat_label = 'b' if frame == 'galactic' else 'Dec'
    parts = []
    step = _nice_step(lon1 - lon0)
    value = math.ceil(lon0 / step) * step
    while value <= lon1 + 1e-9:
        x, _ = project(value, (lat0 + lat1) / 2.0)
        parts.append(f'<line class="ov-grid" x1="{x:.1f}" y1="{top:.1f}" '
                     f'x2="{x:.1f}" y2="{bottom:.1f}"/>')
        parts.append(f'<text class="ov-tick" x="{x:.1f}" y="{bottom + 15:.1f}" '
                     f'text-anchor="middle">{_fmt(value)}</text>')
        value += step
    step = _nice_step(lat1 - lat0)
    value = math.ceil(lat0 / step) * step
    while value <= lat1 + 1e-9:
        _, y = project((lon0 + lon1) / 2.0, value)
        parts.append(f'<line class="ov-grid" x1="{left:.1f}" y1="{y:.1f}" '
                     f'x2="{right:.1f}" y2="{y:.1f}"/>')
        parts.append(f'<text class="ov-tick" x="{left - 6:.1f}" y="{y + 4:.1f}" '
                     f'text-anchor="end">{_fmt(value)}</text>')
        value += step
    parts.append(f'<text class="ov-axis" x="{left + width / 2:.1f}" '
                 f'y="{bottom + 33:.1f}" text-anchor="middle">{lon_label} (deg)</text>')
    parts.append(f'<text class="ov-axis" x="{left - 6:.1f}" y="{top - 5:.1f}" '
                 f'text-anchor="end">{lat_label}</text>')
    return parts


CSS = """
.overview { border:1px solid var(--border); border-radius:8px; background:var(--panel);
            margin:1.25rem 0 2rem; overflow:hidden; }
.overview > h3 { margin:0; padding:.7rem 1rem; font-size:1rem;
                 border-bottom:1px solid var(--border); }
.overview .ov-note { padding:.5rem 1rem 0; color:var(--muted); font-size:.85rem; }
.ov-stage { position:relative; background:#05080a; }
.ov-stage svg { display:block; width:100%; height:auto; }
.ov-grid { stroke:#26343a; stroke-width:1; stroke-dasharray:3 4; }
.ov-tick { fill:#7d919a; font-size:12px; font-family:ui-monospace,monospace; }
.ov-axis { fill:#9fb4bc; font-size:12px; font-family:ui-monospace,monospace; }
/* The dark halo that keeps a label readable over a filled footprint is a
   SEPARATE stroked copy drawn underneath, not `paint-order:stroke` on one
   element: without paint-order support the stroke paints OVER the fill and a
   14px label becomes an unreadable black smudge (rsvg does exactly that). Two
   elements need no such support anywhere. */
.ov-name { font-size:14px; font-weight:600; }
.ov-halo { stroke:#05080a; stroke-width:3px; stroke-linejoin:round; fill:none; }
.ov-field polygon { fill-opacity:.18; stroke-width:1.6; }
.ov-field:hover polygon, .ov-field:focus polygon { fill-opacity:.42; stroke-width:2.6; }
.ov-field:focus { outline:none; }
.ov-legend { display:flex; flex-wrap:wrap; gap:.4rem .9rem; padding:.7rem 1rem; }
.ov-legend a { display:inline-flex; align-items:center; gap:.35rem; font-size:.85rem; }
.ov-sw { width:14px; height:4px; border-radius:2px; display:inline-block; }
.ov-live { padding:.6rem 1rem; border-top:1px solid var(--border); }
.ov-live button { cursor:pointer; font:inherit; font-size:.82rem; padding:.3rem .8rem;
                  border-radius:4px; border:1px solid var(--border);
                  background:transparent; color:inherit; }
.ov-live button:hover { border-color:var(--muted); }
/* Aladin's OWN stylesheet loads (from aladin.js) after this one and contains
   `.aladin-container{position:relative}` -- it puts that class on whatever
   element it is handed.  Equal specificity (0,1,0), later in the cascade, so it
   WINS: the host stops being absolutely positioned, `inset:0` degrades to plain
   relative offsets that size nothing, and since every canvas Aladin puts inside
   is itself absolutely positioned the div computes to height 0.  In the
   inspector that reads as a 0-tall box with no rule mentioning `height`
   anywhere, which is exactly what it looked like.
   So the geometry that matters is set INLINE in `build()`, where no later
   stylesheet can reach it, and `.ov-stage` is given an explicit pixel height so
   that a percentage has a definite containing block to resolve against (it is
   otherwise `height:auto`, sized by the intrinsic ratio of the inline SVG, and
   a percentage against `auto` is itself `auto` -- i.e. 0 again).
   These declarations are kept as the documented intent, and as the fallback for
   an Aladin build that does not claim the container. */
.ov-aladin { position:absolute; inset:0; width:100%; height:100%; }
.ov-surveys { display:inline-flex; flex-wrap:wrap; gap:.3rem; margin-left:.6rem; }
.ov-surveys[hidden] { display:none; }
.ov-surveys button { font-size:.75rem; padding:.15rem .5rem; }
.ov-surveys button.on { border-color:var(--accent); color:var(--accent); }
"""


def static_svg(geoms, frame):
    """Inline SVG of the footprints; each field is one ``<a>``."""
    project, bounds, (width, height) = _projection(geoms, frame)
    svg_w = width + MARGIN_LEFT + MARGIN_RIGHT
    svg_h = height + MARGIN_TOP + MARGIN_BOTTOM
    # No role="img": that makes the subtree presentational, which would strip
    # the nine field links (and their labels) out of the accessibility tree --
    # the click-through this panel exists for.
    parts = [f'<svg viewBox="0 0 {svg_w:.1f} {svg_h:.1f}" '
             f'aria-label="Footprints of the released fields on sky" '
             f'xmlns="http://www.w3.org/2000/svg">']
    parts += _graticule(project, bounds, (width, height), frame)
    # place every label first, so the de-collision sees them all
    labels = _spread_labels(
        [[*project(*_mean_point(g['polys'])), label_half_width(g['field'])]
         for g in geoms])
    for index, geom in enumerate(geoms):
        color = PALETTE[index % len(PALETTE)]
        name = html.escape(geom['field'])
        parts.append(f'<a class="ov-field" href="{html.escape(geom["href"], quote=True)}" '
                     f'aria-label="{name} release page">')
        parts.append(f'<title>{name}</title>')
        for poly in geom['polys']:
            pts = ' '.join(f'{x:.1f},{y:.1f}' for x, y in
                           (project(lon, lat) for lon, lat in poly))
            parts.append(f'<polygon points="{pts}" fill="{color}" stroke="{color}"/>')
        cx, cy = labels[index][0], labels[index][1]
        parts.append(f'<text class="ov-name ov-halo" x="{cx:.1f}" y="{cy:.1f}" '
                     f'text-anchor="middle" aria-hidden="true">{name}</text>')
        parts.append(f'<text class="ov-name" x="{cx:.1f}" y="{cy:.1f}" '
                     f'text-anchor="middle" fill="{color}">{name}</text>')
        parts.append('</a>')
    parts.append('</svg>')
    return '\n'.join(parts)


def section(geoms, title='The fields on sky', aladin_src=ALADIN_JS_SOURCES,
            surveys=SURVEYS):
    """The whole panel, or ``''`` when there is no geometry to draw.

    Returning ``''`` rather than an empty frame matters: a release built where
    astropy is unavailable, or before any field is staged, should look like the
    index always did, not like a broken widget.

    ``surveys`` are the Aladin background layers, first one being the default;
    they are reachable through the switcher the loader builds.

    ``aladin_src`` is one ``aladin.js`` URL or a sequence of them, tried in
    order until one loads; each gets ``ALADIN_TIMEOUT_MS`` before the next is
    tried.
    """
    if not geoms:
        return ''
    aladin_srcs = [aladin_src] if isinstance(aladin_src, str) else list(aladin_src)
    framed, frame = to_galactic([p for g in geoms for p in g['polys']])
    # put the reframed polygons back on their fields, in order
    reframed, index = [], 0
    for geom in geoms:
        count = len(geom['polys'])
        reframed.append({**geom, 'polys': framed[index:index + count]})
        index += count

    legend = ''.join(
        f'<a href="{html.escape(g["href"], quote=True)}">'
        f'<span class="ov-sw" style="background:{PALETTE[i % len(PALETTE)]}"></span>'
        f'{html.escape(g["field"])}</a>'
        for i, g in enumerate(reframed))

    # `json.dumps` escapes neither "<" nor "/", so a field name or href
    # containing "</script>" would close this <script> element early and the
    # remainder of the payload would be parsed as HTML.  Escaping "<" as \u003c
    # is still valid JSON and cannot start a tag.
    payload = _json_for_script({
        'fields': [{'field': g['field'], 'href': g['href'],
                    # Aladin works in ICRS, so it gets the ORIGINAL sky polygons
                    'polys': geoms[i]['polys'],
                    'color': PALETTE[i % len(PALETTE)]}
                   for i, g in enumerate(reframed)],
        'surveys': [{'name': n, 'id': s} for n, s in surveys],
        'aladin': aladin_srcs,
        'aladin_timeout_ms': ALADIN_TIMEOUT_MS,
    })

    frame_note = ('Galactic coordinates' if frame == 'galactic'
                  else 'equatorial coordinates (astropy unavailable, so the '
                       'Galactic transform was skipped)')
    return f"""<section class=overview>
<h3>{html.escape(title)}</h3>
<div class=ov-note>Released footprints over the Central Molecular Zone, in
{frame_note}. Click a field to open its release page.</div>
<div class=ov-stage id=ov-stage>{static_svg(reframed, frame)}</div>
<div class=ov-legend>{legend}</div>
<div class=ov-live><button type=button id=ov-load>Load interactive sky view
(Aladin Lite, ~1.8&nbsp;MB)</button> <span id=ov-status class=muted></span>
<span id=ov-surveys class=ov-surveys hidden></span>
<span id=ov-outlines class=ov-surveys hidden></span></div>
<script id=ov-data type="application/json">{payload}</script>
<script>
(function () {{
  var btn = document.getElementById('ov-load');
  var status = document.getElementById('ov-status');
  var stage = document.getElementById('ov-stage');
  var surveyBar = document.getElementById('ov-surveys');
  var outlineBar = document.getElementById('ov-outlines');
  if (!btn || !stage) {{ return; }}
  var data;
  try {{ data = JSON.parse(document.getElementById('ov-data').textContent); }}
  catch (err) {{ btn.disabled = true; return; }}
  var host = null;
  var switchSeq = 0;              // a later click supersedes an in-flight one
  var READY_POLL_MS = 400, READY_TRIES = 25;     // ~10 s for a canvas to appear
  var MIN_STAGE_PX = 240;         // never hand Aladin a container worth nothing
  // The interactive map is the point of the panel, so it gets the display
  // area rather than inheriting the static preview's aspect ratio.  The
  // static SVG stays as it was -- this height applies only once Aladin is
  // built.  Capped so a very tall window does not push the tables off-screen,
  // floored by MIN_STAGE_PX for a short one.
  var LIVE_STAGE_VH = 0.82;
  function liveStageHeight() {{
    var vh = (window.innerHeight || 800) * LIVE_STAGE_VH;
    return Math.max(Math.round(vh), MIN_STAGE_PX);
  }}
  var MIN_CANVAS_PX = 64;         // below this the view exists but is unusable
  var svg = stage.querySelector('svg');
  var lastGlobalError = null;
  var SWITCH_POLL_MS = 500, SWITCH_TRIES = 16;   // ~8 s for a HiPS to appear
  function teardown() {{
    // Whatever went wrong, the static SVG must be visible and clickable again.
    // `host` is position:absolute;inset:0 over the map, so leaving it behind
    // covers every field link with an opaque, half-initialized panel -- while
    // the status line claims the map is unaffected.
    if (host && host.parentNode) {{ host.parentNode.removeChild(host); }}
    host = null;
    // and give the stage its height back to the SVG, or a pinned pixel height
    // outlives the map it was pinned for and the panel keeps a dead gap.
    stage.style.height = '';
  }}
  // The pinned height is a snapshot; the SVG is `width:100%` so its intrinsic
  // height tracks the viewport. Without this the map keeps its load-time size
  // and either overflows or leaves a band of background after a resize.
  window.addEventListener('resize', function () {{
    if (!host) {{ return; }}
    // While the live map is up it owns the display area; the static SVG's
    // intrinsic height is irrelevant to it.
    stage.style.height = liveStageHeight() + 'px';
  }});
  function fail(msg) {{
    teardown();
    status.textContent = msg;
    btn.disabled = false;
    btn.textContent = 'Retry interactive sky view';
  }}
  function build() {{
    if (typeof A === 'undefined') {{ fail('Aladin Lite did not load.'); return; }}
    host = document.createElement('div');
    host.className = 'ov-aladin';
    // Inline, and in pixels, because Aladin's stylesheet beats the class rule
    // (see the CSS comment): a class-only host lands in flow at height 0. The
    // stage is `height:auto` off the SVG's intrinsic ratio, so pin the height it
    // currently has -- the map keeps the size the static panel already had.
    stage.style.height = liveStageHeight() + 'px';
    host.style.position = 'absolute';
    host.style.top = '0';
    host.style.left = '0';
    host.style.width = '100%';
    host.style.height = '100%';
    stage.appendChild(host);
    // Flush layout before construction. Aladin measures the container ONCE, as
    // it is built; reading a height the browser has not laid out yet gives it 0
    // and it falls back to a 1-pixel canvas -- which would then satisfy any
    // "is there a canvas" check while showing nothing.
    void host.offsetHeight;
    // Target is read in the DISPLAY frame, which cooFrame sets to galactic,
    // so a bare pair is l/b.  Prefixing the frame name did NOT parse as a
    // coordinate pair: Aladin took it for an object name, found nothing, and
    // kept the AIT default view -- centered on the anti-center, so the map
    // opened at l=180 every time instead of on the Galactic center.
    var aladin = A.aladin(host, {{
      survey: data.surveys[0].id, projection: 'AIT', cooFrame: 'galactic',
      target: '0 +0', fov: 1.8, showReticle: false,
      showCooGrid: true,
      // every Aladin control on, from jwst_gc_pipeline.aladin_controls -- the grid
      // color is set under Settings > Grid
      {aladin_controls_js()}
    }});
    // Verification is only possible where the view can be READ back.  The
    // setter is feature-detected, so an Aladin without `getBaseImageLayer` is
    // explicitly anticipated -- and there `currentLayerId()` would return null
    // forever, the poll would never match, and every switch would roll back
    // after 8 s reporting failure on a background that loaded fine.  That is
    // the same lie as before, pointing the other way, so where the getter is
    // missing the switch says it could not be verified instead of pretending.
    var canVerify = typeof aladin.getBaseImageLayer === 'function';
    function normaliseId(value) {{
      // a URL id can come back differing by protocol or a trailing slash
      return String(value == null ? '' : value)
        .replace(/^https?:/, '').replace(/\\/+$/, '').toLowerCase();
    }}
    function currentLayerId() {{
      try {{
        var cur = aladin.getBaseImageLayer();
        return (cur && (cur.id || cur.url || cur.name)) || null;
      }} catch (err) {{ return null; }}
    }}
    // Construction returning is NOT evidence the view works: Aladin can fail
    // after it, in its own async setup (WebGL2 unavailable is the usual one),
    // and `host` is an opaque `inset:0` div over the static map. The result is
    // a black rectangle where the map used to be -- "it's just not there".
    // Require a sized canvas, and restore the static map if none appears.
    var readyTries = 0;
    (function awaitCanvas() {{
      var canvas = host && host.querySelector && host.querySelector('canvas');
      // NOT merely "> 0": handed a container it measured as zero, Aladin builds
      // a 1-pixel fallback canvas.  That passes a non-zero test, so the panel
      // would report "loaded" for a view zero pixels tall -- the reported
      // symptom, and the reason this check did not catch it.  Require the
      // canvas to be laid out at a size a person could use.
      var box = canvas && canvas.getBoundingClientRect
        ? canvas.getBoundingClientRect() : null;
      if (canvas && canvas.width > 1 && canvas.height > 1
          && box && box.height >= MIN_CANVAS_PX && box.width >= MIN_CANVAS_PX) {{
        finish(); return;
      }}
      if (++readyTries > READY_TRIES) {{
        var why = lastGlobalError ? ' (' + lastGlobalError + ')' : '';
        if (window.console) {{
          console.error('ov: aladin never rendered', lastGlobalError,
                        'canvas', canvas, 'box', box);
        }}
        fail(canvas
             ? ('The interactive view rendered with no usable size' + why
                + '. The map above is unaffected.')
             : (lastGlobalError
                ? ('The interactive view could not start in this browser' + why
                   + '. Aladin Lite needs WebGL2. The map above is unaffected.')
                // Nothing was OBSERVED to fail -- no canvas and no error.  A
                // slow machine or a stalled fetch reads exactly the same, so
                // do not assert WebGL2 as the cause.
                : ('The interactive view did not start within '
                   + Math.round(READY_TRIES * READY_POLL_MS / 1000)
                   + ' s. The map above is unaffected.')));
        return;
      }}
      setTimeout(awaitCanvas, READY_POLL_MS);
    }})();

    // nested so it closes over `aladin` and `host`
    function finish() {{
    var cat = A.catalog({{name: 'released fields', sourceSize: 14, onClick: 'showPopup'}});
    aladin.addCatalog(cat);
    // Kept so one control can hide them all.  Each field has its OWN overlay
    // (one per field is what gives each its color and name in Aladin's own
    // layer list), so there is no single object to toggle.
    var fieldOverlays = [];
    data.fields.forEach(function (f) {{
      var ov = A.graphicOverlay({{color: f.color, lineWidth: 2, name: f.field}});
      fieldOverlays.push(ov);
      aladin.addOverlay(ov);
      var lon = 0, lat = 0, n = 0;
      f.polys.forEach(function (poly) {{
        ov.add(A.polygon(poly));
        poly.forEach(function (pt) {{ lon += pt[0]; lat += pt[1]; n += 1; }});
      }});
      if (n) {{ cat.addSources([A.source(lon / n, lat / n, {{field: f.field, href: f.href}})]); }}
    }});
    aladin.on('objectClicked', function (src) {{
      if (src && src.data && src.data.href) {{ window.location.href = src.data.href; }}
    }});
    // Turn the field outlines off, for looking at the imagery itself.  The
    // rectangles are the point of this map most of the time, so they start ON
    // -- but at the treasury layers' scale a tile is smaller than the outline
    // drawn over it, and there is otherwise no way to see the data underneath.
    //
    // The clickable field MARKERS stay: they are the navigation to each field's
    // page, they do not cover the imagery the way a filled rectangle does, and
    // losing them would make a cleaned-up view a dead end.
    if (outlineBar) {{
      outlineBar.innerHTML = '';
      outlineBar.hidden = false;
      var outBtn = document.createElement('button');
      outBtn.type = 'button';
      outBtn.className = 'on';
      outBtn.textContent = 'Field outlines';
      outBtn.title = 'show or hide the released fields\u2019 footprint rectangles';
      outBtn.setAttribute('aria-pressed', 'true');
      outBtn.addEventListener('click', function () {{
        var on = outBtn.className !== 'on';
        outBtn.className = on ? 'on' : '';
        outBtn.setAttribute('aria-pressed', on ? 'true' : 'false');
        fieldOverlays.forEach(function (ov) {{
          // `show`/`hide` rather than removeOverlay: removing loses the
          // objects, so turning them back on would need them rebuilt.
          if (on) {{ ov.show(); }} else {{ ov.hide(); }}
        }});
      }});
      outlineBar.appendChild(outBtn);
    }}

    // the background switcher: without it the other entries in SURVEYS are
    // serialized into the page and never reachable
    if (surveyBar) {{
      surveyBar.innerHTML = '';
      surveyBar.hidden = false;
      data.surveys.forEach(function (s, i) {{
        var b = document.createElement('button');
        b.type = 'button';
        b.textContent = s.name;
        b.setAttribute('aria-pressed', i === 0 ? 'true' : 'false');
        if (i === 0) {{ b.className = 'on'; }}
        b.addEventListener('click', function () {{
          var previous = surveyBar.querySelector('button.on');
          var seq = ++switchSeq;
          Array.prototype.forEach.call(surveyBar.children, function (o) {{
            o.className = ''; o.setAttribute('aria-pressed', 'false');
          }});
          b.className = 'on';
          b.setAttribute('aria-pressed', 'true');
          function rollback(msg) {{
            b.className = '';
            b.setAttribute('aria-pressed', 'false');
            if (previous) {{
              previous.className = 'on';
              previous.setAttribute('aria-pressed', 'true');
            }}
            status.textContent = msg;
          }}
          var layer;
          try {{
            layer = s.id.indexOf('http') === 0 ? A.HiPS(s.id) : s.id;
            if (aladin.setBaseImageLayer) {{ aladin.setBaseImageLayer(layer); }}
            else {{ aladin.setImageSurvey(layer); }}
          }} catch (err) {{
            if (window.console) {{ console.error('ov: survey switch threw', s, err); }}
            rollback('could not switch to ' + s.name + ' (' + err + ')');
            return;
          }}
          // The setter is SYNCHRONOUS and returns the layer object -- fetching
          // the HiPS properties and its tiles is not.  Reporting success on the
          // next line would claim a background that never arrived, which is the
          // failure this panel most likely has.  Poll what is actually
          // displayed instead, and only then say it worked.
          if (!canVerify) {{
            status.textContent = 'switched to ' + s.name
                                 + ' (this Aladin build cannot confirm it loaded)';
            return;
          }}
          status.textContent = 'loading ' + s.name + '\\u2026';
          var want = normaliseId(s.id);
          var tries = 0;
          (function poll() {{
            if (seq !== switchSeq) {{ return; }}   // superseded by a later click
            var showing = currentLayerId();
            if (showing && normaliseId(showing).indexOf(want) !== -1) {{
              status.textContent = 'background: ' + s.name;
              return;
            }}
            if (++tries > SWITCH_TRIES) {{
              if (window.console) {{
                console.error('ov: survey never became visible', s, 'showing', showing);
              }}
              rollback('could not load ' + s.name + ' -- still showing '
                       + (showing || 'the previous background'));
              return;
            }}
            setTimeout(poll, SWITCH_POLL_MS);
          }})();
        }});
        surveyBar.appendChild(b);
      }});
    }}
    status.textContent = 'click a field to open its release page';
    btn.textContent = 'Interactive sky view loaded';
    }}
  }}
  function describeError(err) {{
    // aladin.js throws a BARE STRING ('WebGL2 not supported by your browser'),
    // so `err.message` is undefined for the most likely real failure.
    if (!err) {{ return 'unknown error'; }}
    return (typeof err === 'string') ? err : (err.message || String(err));
  }}
  window.addEventListener('error', function (ev) {{
    // Aladin can fail asynchronously inside its own setup, where nothing this
    // code wraps can catch it. Record it so the panel can say what happened
    // instead of leaving an opaque box.
    lastGlobalError = describeError(ev && (ev.error || ev.message));
  }});
  btn.addEventListener('click', function () {{
    btn.disabled = true;
    // Reset before this attempt.  `lastGlobalError` is set by a window.onerror
    // listener installed at load and was never cleared, so an unrelated page
    // error -- another script's bug, an ad blocker, a failed analytics fetch --
    // that happened BEFORE the button was pressed got named on a public page
    // as the reason the interactive view failed.
    lastGlobalError = null;
    status.textContent = 'loading\\u2026';
    // one source at a time, CDS first: a source that fails to load, or has
    // not loaded within data.aladin_timeout_ms, hands over to the next, so CDS
    // being down -- or hanging, which fires no onerror for ~30 s -- does not
    // lose the view
    var sources = [].concat(data.aladin);
    var winner = null;
    function loadFrom(i) {{
      var script = document.createElement('script');
      var moved = false;
      function next(why) {{
        if (moved || winner) {{ return; }}
        moved = true;
        if (i + 1 < sources.length) {{
          console.warn('Aladin Lite: ' + why + ' ' + sources[i]
                       + ', trying the next source');
          loadFrom(i + 1);
          return;
        }}
        // the static map is still on screen; say what is missing and stop
        fail('Aladin Lite could not be loaded (offline, or blocked by a content '
             + 'security policy). The map above is unaffected.');
      }}
      var timer = setTimeout(function () {{
        next('no answer within ' + data.aladin_timeout_ms + ' ms from');
      }}, data.aladin_timeout_ms);
      script.src = sources[i];
      script.onerror = function () {{
        clearTimeout(timer);
        next('failed to load');
      }};
      script.onload = function () {{
        clearTimeout(timer);
        if (winner) {{
          // a source that answered after its timeout still executes and
          // reassigns window.A; keep the library that loaded first
          window.A = winner;
          return;
        }}
        if (typeof A === 'undefined' || !A) {{
          next('no Aladin Lite in');
          return;
        }}
        winner = A;
        // A.init is documented as a promise, but this script is fetched from a
        // third party: if it is absent, or truthy-but-not-thenable, `A.init.then`
        // throws SYNCHRONOUSLY here -- outside any catch -- and the button stays
        // disabled on "loading..." forever. Promise.resolve normalizes it and the
        // try/catch covers a throw from A itself.
        try {{
          Promise.resolve(A && A.init).then(build).catch(function (err) {{
            // describeError, like the synchronous catch two lines down: bare
            // string concatenation prints "Error: ..." for a real Error and
            // "[object Object]" for anything without a useful toString.
            fail('Aladin Lite failed to start (' + describeError(err)
                 + '). The map above is unaffected.');
          }});
        }} catch (err) {{
          fail('This browser could not start Aladin Lite ('
               + describeError(err) + '). The map above is unaffected.');
        }}
      }};
      document.head.appendChild(script);
    }}
    loadFrom(0);
  }});
}})();
</script>
</section>"""
