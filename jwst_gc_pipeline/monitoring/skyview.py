"""The Aladin Lite sky view: where the survey plans to observe, and what it has.

Modelled on ``roman_footprint_gbtds.html`` from the galactic-plane-surveys repo,
with the layer set inverted for this page's purpose: **only the JWST footprints
are on by default**, and the Roman GBTDS tiles are available but off, because a
pipeline monitor is about the JWST survey and the Roman geometry is context.

Three JWST layers, deliberately separate:

* **planned NIRCam** -- one outline per pointing, covering that pointing's whole
  primary dither pattern.  The eight detectors are not drawn separately: the
  gaps between them are exactly what FULLBOX exists to fill, so eight outlines
  would advertise holes the observation does not leave;
* **planned MIRI** -- the coordinated parallel, which lands ~7.5' away from the
  prime and so covers *different sky*.  Drawing it in the NIRCam colour would
  suggest the survey covers a contiguous area it does not;
* **observed** -- its own colour and its own toggle, filled in from the APT
  visit status.  Today it is empty; the layer and its toggle still render, so
  the page shows "nothing observed yet" rather than hiding the question.

Loading
-------
The panel draws the footprints **twice**, by two routes with different
dependencies:

* a **static map** -- an inline SVG on a tangent plane, built here at render
  time.  No script, no fetch, no tiles: it is part of the HTML.  This is what
  renders in a published artifact, from a ``file://`` path, or anywhere else the
  network is unavailable, and it is what the reader sees before deciding whether
  the interactive view is worth 1.8 MB.
* the **interactive view** -- Aladin Lite over remote HiPS imagery, loaded
  lazily on request.  The script is served from this page's own directory
  (``report.publish`` links a copy in), so no third-party CDN is involved, but
  the HiPS tiles are unavoidably remote -- that is what a HiPS is.

Where the interactive route is blocked the static map simply stays up and the
caption says which part was unavailable.  Earlier this panel had only the Aladin
route and covered the map with a full-bleed overlay on failure; that overlay
also swallowed every pointer event.  There is no overlay now, which removes that
class of bug along with the blank rectangle.
"""
import json
import math
import os

from .. import jsgeom
from ..aladin_controls import aladin_controls_js

#: Where a copy of Aladin Lite is hardlinked from when publishing.  Same origin
#: as the page, so no third-party CDN is involved.
ALADIN_SOURCE = '/orange/adamginsburg/web/public/ACES_Aladin_tour/aladin.js'
ALADIN_LOCAL = 'aladin.js'

#: Written next to the page by ``report.write_report``.
FOOTPRINTS_JSON = 'footprints.json'
#: Roman GBTDS context geometry.  The static map draws these layers directly
#: (~14 kB), so their toggles work without the interactive view; this file is
#: still fetched for the interactive view, which wants the full-precision
#: polygons rather than the map's rounded ones.
ROMAN_JSON = 'roman_gbtds.json'
#: Roman Galactic Plane Survey regions, written by
#: ``scripts/monitoring/build_rgps_footprints.py``.  Same role as ROMAN_JSON:
#: context, drawn in the static map and off by default.
RGPS_JSON = 'rgps.json'

#: Layer colours.  JWST uses the page's own accent family; Roman keeps the
#: blue/orange of the source page so the two are recognisably the same layers.
COLOR_NIRCAM_PLANNED = '#46bcd6'
COLOR_MIRI_PLANNED = '#a78bfa'
COLOR_OBSERVED = '#4ade80'
#: Scheduled: on a released observing schedule with a date, but not yet run.
#: Amber reads as "imminent" between the cyan of merely-planned and the green
#: of done, and the three are separated in HUE, not only in lightness -- the
#: map is often read at a zoom where a tile is a few pixels across.
COLOR_SCHEDULED = '#fbbf24'
#: Skipped: it was on a schedule and did not run.  Drawn apart from the rest
#: because it is the one status that leaves a HOLE -- a skipped tile is not a
#: tile that has yet to come up, and until now it drew identically to one.
COLOR_SKIPPED = '#f43f5e'
COLOR_SPRING = '#1E90FF'
COLOR_ACES = '#ff6b6b'
#: RGPS components drawn here.  Only the time-domain fields: the wide-area
#: strip is a single pass over 117 deg of longitude and the deep spectroscopic
#: fields are pointed elsewhere, so at this program's ~1.6 deg field both were
#: either off-screen or a box around everything -- context that cost two
#: buttons and told a reader nothing about the Galactic Centre.  The
#: time-domain fields overlap the survey and are worth seeing.
#:
#: The parser still reads whatever components the file carries; this tuple is
#: what gets a colour, a layer and a toggle.  Adding one back is one line.
COLOR_RGPS_TDS = '#f0b429'
RGPS_COMPONENTS = (
    ('time_domain', 'rgps-tds', COLOR_RGPS_TDS, 'RGPS time domain'),
)

#: Backgrounds worth having here.  The first is the one the view opens on, so it has to be all-sky.  The survey's
#: own imagery is a CMZ-only HiPS (``hips_initial_fov`` 0.077 deg, no tiles below
#: order ~8); opening on it at a 1.6 deg field showed a black rectangle, because
#: there is nothing there to draw at that scale.  It is worth having, but as a
#: choice you zoom into, not as the default.
#:
#: IDs checked against the CDS MOCServer rather than copied: ``P/DSS2/color``,
#: ``P/2MASS/color`` and ``P/allWISE/color`` resolve (to ``CDS/P/...``), but
#: ``P/Spitzer/GLIMPSE360`` matches nothing at all -- that button named a HiPS
#: that has never existed under that ID.
#:
#: The Spitzer button pointed at ``IPAC/P/GLIMPSE360`` next, which resolves and
#: serves real tiles -- but IRSA answers without an
#: ``Access-Control-Allow-Origin`` header, so the browser blocks every tile this
#: page requests (Aladin Lite v3 fetches tiles for a WebGL texture, which is a
#: CORS read, not a plain ``<img>`` load).  ``CDS/P/SPITZER/color`` is the same
#: imagery from the CDS mirror -- an IRAC I1/I2/I4 composite whose sources are
#: GLIMPSE plus SAGE/SINGS -- served with ``Access-Control-Allow-Origin: *``.
#: It reaches order 9 (2.24e-4 deg/px) and is centred on the GC by construction
#: (``hips_initial_ra/dec`` 266.19, -29.18), so it is a better fit here than
#: GLIMPSE360 was in the first place.  Verified 2026-09-08: tiles at orders
#: 3/5/7/9 over Galactic (0,0) all return 200 with the CORS header; the IRSA
#: path returns 200 with no such header.
#:
#: The third element is an optional note for the reader: the CMZ mosaic has no
#: tiles below order 8, so it is blank until you are zoomed in past ~10'.
#: The survey's OWN imagery leads, by explicit request (2026-09-12).  This
#: reverses the ordering rule the block above records, and the trade-off is
#: real: `jwst_gc_treasury_hips` covers what 10678 has actually observed --
#: one tile of 139 as of today, `hips_initial_fov` 0.048 deg -- so at the
#: panel's opening ~1.6 deg field it is a speck of colour on black until
#: coverage grows.  That is the point of putting it first on a page whose job
#: is watching the survey arrive; it is not the CMZ mistake repeated by
#: accident.  Moving `DSS` back to the front is the one-line revert.
#:
#: Its own `properties` carries a PROVISIONAL ASTROMETRY warning: 10678 has no
#: offsets table yet, so o135 was aligned at (0,0)" on the raw assign_wcs frame
#: with no measured tie.  The note below says so, because a background layer
#: reads as ground truth otherwise.
#: The two treasury layers are drawn TOGETHER, not chosen between: MIRI is the
#: background and NIRCam rides on top as an overlay image layer, because they
#: are different sky (the MIRI parallel sits ~7.5' from its NIRCam prime) and
#: seeing both at once is the point.  NIRCam is therefore NOT in this list --
#: it is `TREASURY_NIRCAM_HIPS` below, always in front of whatever background
#: is selected, so switching to DSS still leaves the survey's own data visible.
#: `vminmax`, not the percentile build.  Fixed asinh cuts (-0.5 to 100
#: MJy/sr) mean one surface brightness is one colour across the mosaic; the
#: percentile build stretches each field on its own pixels, which on a page
#: whose subject is tile-to-tile progress renders equal sky as a brightness
#: step at every tile edge -- the artefact most easily mistaken for a real
#: difference between pointings.  Its cost is the top end: vmax=100 saturates
#: about 3.4% of F480M and 1.5% of F212N pixels.
TREASURY_NIRCAM_HIPS = (
    'https://starformation.astro.ufl.edu/avm_images/'
    'jwst_gc_treasury_vminmax_satfill_hips/')

SURVEYS = (
    # NIRCam is deliberately NOT here -- see TREASURY_NIRCAM_HIPS above. It is
    # drawn as an always-on overlay instead, so switching the background to
    # DSS or 2MASS still leaves the survey's own data visible. Adding it here
    # as well would paint the same sky twice, and the overlay wins wherever it
    # has tiles, so the background copy would be invisible AND would decide
    # nothing.
    ('JWST Treasury MIRI',
     'https://starformation.astro.ufl.edu/avm_images/jwst_gc_treasury_miri_hips/',
     'program 10678 F770W parallels as observed so far — zoom in to a tile; '
     'astrometry is provisional (no offsets table yet)'),
    # The same F770W sky, background-matched between tiles.  Offered BESIDE the
    # plain layer rather than replacing it, so the matching can be judged
    # instead of assumed: the two are a before/after pair and the useful thing
    # is switching between them.  Backgrounds here are mutually exclusive, so
    # picking one already IS the comparison -- in a viewer that stacks layers
    # (jwst_gc_aladin.html) the bg-matched one has to default OFF, or it simply
    # covers the plain one and there is nothing to see.
    ('JWST Treasury MIRI bg-matched',
     'https://starformation.astro.ufl.edu/avm_images/jwst_gc_treasury_miri_bgmatch_hips/',
     'the same F770W parallels with the inter-tile background matched — '
     'switch against the plain MIRI layer to judge it'),
    ('DSS', 'P/DSS2/color', ''),
    ('2MASS', 'P/2MASS/color', ''),
    ('Spitzer', 'CDS/P/SPITZER/color', ''),
    ('WISE', 'P/allWISE/color', ''),
    # Named explicitly rather than through the `jwst_cmz_hips` alias this
    # entry used to use.  Two reasons, and the first one broke the button:
    # the alias is a symlink that exists only in the data.rc docroot, so this
    # URL -- on starformation -- 404s, and Aladin renders a 404 layer as
    # nothing at all with no message.  (`field_overview.py` named its layers
    # explicitly for the second reason and incidentally avoided this one.)
    # Second: the alias points at `jwst_nir_hips`, so "JWST CMZ" was the
    # near-infrared mosaic wearing a name that sounds like it covers
    # everything, while the MIRI mosaic beside it was not offered at all.
    ('JWST CMZ NIRCam',
     'https://starformation.astro.ufl.edu/avm_images/jwst_nir_hips/',
     'the near-infrared survey mosaic — zoom in past ~10′ for it to appear'),
    ('JWST CMZ MIRI',
     'https://starformation.astro.ufl.edu/avm_images/jwst_miri_hips/',
     'the mid-infrared mosaic over the same fields — different sky at a '
     'different wavelength, not a rendering of the layer above'),
    ('Roman GC first look',
     'https://starformation.astro.ufl.edu/avm_images/Roman_FirstLook_GalacticCenter_hips/',
     'NASA Roman first-look color image of the Galactic Center — not JWST data; '
     'covers only the center'),
)


#: MAST's executed-results route.  The bare ``#/jwst?...`` form opens a blank,
#: UNEXECUTED search form; ``#/jwst/results?...&useStore=false`` runs the query
#: and builds it from the explicit params instead of a session-saved hash.
#: (That distinction was worked out in data-qa `observations.mast_search_url`;
#: it is repeated here rather than imported because the two repos do not share
#: a package.)
#:
#: VERIFIED: ``program`` and ``observtn`` are real JWST search columns, both
#: indexed -- from MAST's own metadata API,
#: ``search/util/api/v0.1/column_list?mission=jwst`` (2026-09-12).  ``observtn``
#: is documented there as "the observation number ... within a proposal", which
#: is exactly the tile number here.
#: NOT VERIFIED: that the search UI honours ``observtn`` as a URL parameter --
#: its bundle is lazily chunked, so grepping it settles nothing, and there is no
#: way to execute the SPA from here.  If it is ignored the link still lands on
#: this program's executed results, which is broader than intended but not
#: wrong; the link's title says which observation it asks for, so a reader can
#: see whether they got it.
MAST_RESULTS_URL = (
    'https://mast.stsci.edu/search/ui/#/jwst/results?resolve=true'
    '&data_types=spectrum,timeseries,image,other'
    '&instruments=MIRI,NIRCAM'
    '&program_id={program}&observtn={observation}&useStore=false')


#: Statuses meaning the visit has RUN.  Mirrors
#: ``build_footprints.OBSERVED_STATUSES``; the two files do not share a package,
#: and a test pins them equal so they cannot drift.
RUN_STATUSES = ('executed', 'archived', 'collecting')


#: What a link actually reaches, per lifecycle stage.  Measured against MAST on
#: 2026-09-13 (review of #852): of the twelve linked tiles, only five returned
#: anything but planning placeholders --
#:
#:     Archived     3 of 3 have data
#:     Executed     0 of 4
#:     Collecting   2 of 5
#:
#: so no status gate is both precise and complete: gating on Archived would drop
#: 131 and 139, which do have data.  Only MAST knows, and the builder does not
#: ask it.  So the link is described as what it IS -- a search for that
#: observation -- and the stage is named in the title, rather than promising
#: data the reader may not get.
STAGE_NOTE = {
    'archived': 'products are in the archive',
    'executed': 'visit ran; products not published yet',
    'collecting': 'visit ran; products may not be published yet',
}


#: How much of the panel must stay inside the map, px.  `.gcm-sky-wrap` is
#: `overflow: hidden`, so a panel dropped past an edge is clipped rather than
#: scrolled to and could never be dragged back.
DRAG_EDGE_PX = 28

#: How far the pointer may travel between `pointerdown` and `click` and still
#: count as a click rather than a pan.  A `click` is dispatched after a drag as
#: well as after a tap, so without a threshold every pan ends in a selection
#: change; 4 px is above hand jitter on a tap and far below any real pan.
DRAG_SLOP_PX = 4


def clamp_panel(left, top, wrap_w, wrap_h, panel_w, panel_h,
                edge=DRAG_EDGE_PX):
    """Where a dragged panel is allowed to land, in wrap-relative px.

    The arithmetic lives HERE, in Python, and is emitted into the page -- so it
    can be tested on its numbers instead of by grepping the rendered JS for a
    function name.  The first version of the drag tests asserted
    ``'function clampTo' in html``, which a reviewer defeated by replacing the
    body with ``return [left, top]`` while keeping the name: the exact defect
    the test named, 32 passed (review of #852).
    """
    return (min(max(left, edge - panel_w), wrap_w - edge),
            min(max(top, 0), wrap_h - edge))


def mast_url(program, observation):
    """The archive search for one observation that has RUN, or ``None``.

    Not offered for scheduled or skipped tiles, for a narrower reason than the
    first version of this claimed: a tile that has not run has no observation to
    search for.  It does NOT mean a linked tile has data -- see ``STAGE_NOTE``;
    seven of the twelve linked today reach placeholders only.
    """
    try:
        prog = int(str(program).strip())
        obs = int(str(observation).strip())
    except (TypeError, ValueError):
        return None
    return MAST_RESULTS_URL.format(program=prog, observation=obs)


def load_footprints(path):
    """The footprint JSON, or ``None``.  Built by ``scripts/monitoring/build_footprints.py``."""
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def _esc(text):
    import html
    return html.escape('' if text is None else str(text), quote=True)


CSS = """
.gcm-sky { margin-top: .75rem; }
.gcm-sky-wrap { position: relative; height: 560px; border-radius: 3px;
                overflow: hidden; border: 1px solid var(--rule);
                background: #05080a; }
/* Explicit dimensions, not just `inset: 0`.  Aladin measures its container at
   construction and falls back to a 1px-tall canvas when it reads zero -- which
   is what a container that was `display: none` a moment earlier can still
   report, since the class change had not been through layout yet.  A height it
   can read unconditionally, plus a frame's delay before construction (see
   `start`), removes both halves of that. */
#gcm-aladin { position: absolute; inset: 0; width: 100%; height: 100%; }
.gcm-sky-ui { position: absolute; top: 8px; right: 8px; z-index: 10; width: 208px;
              background: rgba(10,16,20,.86); color: #dfe9ec;
              border: 1px solid rgba(255,255,255,.13); border-radius: 4px;
              font-size: 11.5px; overflow-y: auto;
              max-height: calc(100% - 16px);
              font-family: var(--sans); backdrop-filter: blur(6px); }
/* The panel is DRAGGABLE by its header.  `overflow: hidden` on the wrap means
   a panel dragged past an edge is clipped rather than scrolled to, so the drag
   handler clamps instead of relying on the browser. */
.gcm-sky-ui.gcm-dragging { opacity: .92;
                           box-shadow: 0 6px 18px rgba(0,0,0,.45); }
/* One block for the header, drag affordance included -- it was declared twice,
   four lines apart, and the next edit would have picked one of them.
   `touch-action: none` is required: without it a touch drag scrolls the page
   and the pointermove events stop arriving mid-gesture. */
.gcm-sky-ui h4 { cursor: move; user-select: none; -webkit-user-select: none;
                 touch-action: none;
                 margin: 0; padding: 6px 10px; font-size: 11px; font-weight: 600;
                 letter-spacing: .06em; text-transform: uppercase;
                 background: rgba(255,255,255,.06); color: #9fb4bc;
                 border-bottom: 1px solid rgba(255,255,255,.1);
                 font-family: var(--mono); }
.gcm-sky-sec { padding: 6px 9px; border-bottom: 1px solid rgba(255,255,255,.07); }
/* The not-yet-observed statuses: a count that opens into its tile numbers.
   Folded by default because 59 numbers with no date between them is a wall,
   and open-able because a bare count is the one form in which an observation
   appears nowhere on the page at all. */
.gcm-sky-more { margin-top: 4px; }
.gcm-sky-more > summary { cursor: pointer; }
/* Every section is a <details>, so each one can be folded away.  The panel had
   grown to seven stacked blocks and covered a third of the map on a laptop;
   native <details> gets the fold, the keyboard and the disclosure triangle for
   no script, and a section left open stays open across a reload only if the
   browser restores it -- which is the right amount of memory for a control
   panel, since the page is regenerated hourly. */
.gcm-sky-sec > summary { cursor: pointer; list-style: none; user-select: none;
                         -webkit-user-select: none; display: flex;
                         align-items: center; gap: 5px; margin-bottom: 0; }
.gcm-sky-sec[open] > summary { margin-bottom: 5px; }
.gcm-sky-sec > summary::-webkit-details-marker { display: none; }
/* The triangle is drawn rather than inherited: the UA marker sits on the text
   baseline of an uppercase 9.5px label and reads as a stray glyph. */
.gcm-sky-sec > summary::before { content: '▸'; font-size: 8px; line-height: 1;
                                 color: #5d7178; transition: transform .12s; }
.gcm-sky-sec[open] > summary::before { transform: rotate(90deg); }
.gcm-sky-sec > summary:hover::before { color: #9fb4bc; }
.gcm-sky-sec > summary:focus-visible { outline: 2px solid var(--accent);
                                       outline-offset: 1px; }
/* The selected tile.  `!important` because the color and stroke-width are set
   as PRESENTATION ATTRIBUTES on the parent <g> (see `_layer`), and a class
   rule loses to those unless it is marked -- the highlight silently did
   nothing without it. */
.gcm-tile-hi path { stroke: #ffffff !important; stroke-width: 2.6 !important;
                    fill-opacity: .34 !important; }
.gcm-tile-dim { opacity: .28; }
.gcm-sky-stat { font-family: var(--mono); font-size: 10.5px; line-height: 1.5;
                color: #cfdde2; }
/* The Execution section is the tile roster now, so it carries ~75 numbers on a
   survey this far along -- more than the panel can be tall.  Bounded and
   scrolled rather than truncated: every tile has to stay reachable, which is
   the whole reason the dropdown could be removed.  `selectTile` scrolls the
   highlighted number into view here. */
#gcm-sky-exec .gcm-sky-stat { max-height: 156px; overflow-y: auto; }
.gcm-sky-stat b { font-weight: 600; }
.gcm-sky-stat .ex { color: #4ade80; }
.gcm-sky-stat .sk { color: #ff6b6b; }
.gcm-sky-stat a { color: inherit; text-decoration: underline dotted;
                  cursor: pointer; border-radius: 2px; padding: 0 1px; }
.gcm-sky-stat .sc { color: #fbbf24; }
/* The selected tile's number, lit from the map side.  Same white as the
   footprint highlight (`.gcm-tile-hi`), so the two ends of the association
   read as one thing. */
.gcm-sky-stat a.gcm-num-hi { background: #ffffff; color: #0a1014;
                             text-decoration: none; font-weight: 600; }
.gcm-sky-sec:last-child { border-bottom: 0; }
.gcm-sky-lab { font-size: 9.5px; text-transform: uppercase; letter-spacing: .07em;
               color: #7d919a; margin-bottom: 4px; font-family: var(--mono); }
.gcm-sky-row { display: flex; gap: 4px; flex-wrap: wrap; }
.gcm-sky-btn { cursor: pointer; padding: 3px 7px; border-radius: 3px;
               border: 1px solid rgba(255,255,255,.18);
               background: rgba(255,255,255,.06); color: #cfdde2;
               font-size: 10.5px; font-family: var(--mono); }
.gcm-sky-btn:hover { background: rgba(255,255,255,.16); color: #fff; }
.gcm-sky-btn:focus-visible { outline: 2px solid var(--accent); outline-offset: 1px; }
.gcm-sky-btn.on { border-color: currentColor; font-weight: 600; }
.gcm-sky-count { color: #6b8089; font-size: 9.5px; margin-left: .25rem; }
.gcm-sky-empty { color: #8b6f3a; }
/* Hiding is done with this class, not the `hidden` attribute: an author
   `display` beats the UA's [hidden]{display:none} on origin, and the version of
   this panel that relied on the attribute left an overlay covering the map,
   swallowing every pointer and wheel event.  !important puts this above any
   normal author `display`; only another !important could still override it. */
.gcm-sky-off { display: none !important; }

.gcm-sky-static { position: absolute; inset: 0; width: 100%; height: 100%;
                  touch-action: none; cursor: grab;
                  -webkit-user-select: none; user-select: none; }
.gcm-sky-static.gcm-dragging { cursor: grabbing; }
.gcm-sky-nostatic { position: absolute; inset: 0; display: flex;
                    align-items: center; justify-content: center;
                    color: #9fb4bc; font-size: .85rem; }
.gcm-grid-eq { fill: none; stroke: rgba(159,180,188,.17); }
.gcm-grid-gal { fill: none; stroke: rgba(255,190,120,.32); stroke-dasharray: 6 6; }
.gcm-grid-lab { fill: #61777f; font-family: var(--mono); font-size: 10px; }
.gcm-grid-lab-gal { fill: #8d7550; }
.gcm-sky-bar { stroke: #9fb4bc; stroke-width: 1.4; fill: none; }
.gcm-sky-bar text { fill: #b7c9cf; stroke: none; font-family: var(--mono);
                    font-size: 11px; }
.gcm-lyr path { stroke-linejoin: round; }
.gcm-sky-foot { font-size: .82rem; color: var(--muted); line-height: 1.65;
                margin: .55rem 0 0; }
.gcm-sky-note { display: block; margin-top: .3rem; color: var(--warn, #b08a3c); }
.gcm-sky-btn[disabled] { opacity: .38; cursor: not-allowed; }
.gcm-sky-load { display: inline-block; cursor: pointer; margin-top: .6rem;
                padding: .35rem .8rem; border-radius: 3px;
                border: 1px solid var(--accent); color: var(--accent);
                background: none; font-family: var(--mono); font-size: .78rem; }
.gcm-sky-legend { display: grid; grid-template-columns: 15px 1fr; gap: 3px 6px;
                  align-items: center; }
.gcm-sky-sw { width: 15px; height: 3px; border-radius: 2px; }
"""


def _safe_num(value, default=None):
    """A float, or ``default``.  The sky view must never take the page down.

    ``render_page`` calls this section unguarded, so a ``footprints.json`` whose
    schema has drifted -- a null ``pa_v3``, a one-element range, a string where a
    number belongs -- would raise during formatting and lose ``monitor.html``
    entirely: every pipeline check discarded for a decorative panel.
    """
    try:
        out = float(value)
    except (TypeError, ValueError):
        return default
    return out if out == out else default          # NaN -> default


# --------------------------------------------------------------------------
# Static map: the footprints as inline SVG, with no network dependency at all.
# --------------------------------------------------------------------------

#: Width of the static map's user-coordinate system.  Coordinates are rounded
#: to one unit-decimal, which over this survey's ~1.3 deg extent is ~0.5" --
#: two orders of magnitude below a detector edge -- and roughly halves the
#: inline SVG against writing full float repr.
STATIC_W = 1000.0
#: Fraction of the field added as margin on each side.
STATIC_PAD = 0.045
#: Sample points per graticule line.  The lines are near-straight over a degree;
#: this is enough that the curvature reads as a curve and not as a polygon.
GRID_SAMPLES = 33


DEG = '°'

#: The frames the static map can be drawn in. The footprint file is always ICRS;
#: anything else is a transform away, and needs astropy.
_FRAMES = {
    'galactic': {'astropy': 'galactic', 'lon': 'l', 'lat': 'b',
                 'lon_label': 'l', 'lat_label': 'b', 'wrap': 180.0},
    'icrs': {'astropy': 'icrs', 'lon': 'ra', 'lat': 'dec',
             'lon_label': 'RA', 'lat_label': 'Dec', 'wrap': 360.0},
}

#: Draw in Galactic coordinates by default. This is a Galactic-centre survey:
#: in l/b the tiled strip runs along a grid line instead of diagonally across
#: one, and every conversation about where the survey goes is already in l/b.
DEFAULT_FRAME = 'galactic'


def _transform(pairs, src, dst):
    """``[(lon, lat)]`` from frame ``src`` to frame ``dst``, in degrees.

    Returns ``None`` -- not an empty list -- when astropy is unavailable, so a
    caller can tell "nothing to convert" from "cannot convert" and fall back to
    the untransformed frame instead of silently drawing an empty map.
    """
    if src == dst:
        return list(pairs)
    if not pairs:
        return []
    try:
        from astropy.coordinates import SkyCoord
        import astropy.units as u
    except ImportError:
        return None
    a, b = _FRAMES[src], _FRAMES[dst]
    coord = SkyCoord(**{a['lon']: [p[0] for p in pairs] * u.deg,
                        a['lat']: [p[1] for p in pairs] * u.deg},
                     frame=a['astropy']).transform_to(b['astropy'])
    lon = getattr(coord, b['lon'])
    if b['wrap'] == 180.0:
        lon = lon.wrap_at(180 * u.deg)
    return list(zip([float(v) for v in lon.deg],
                    [float(v) for v in getattr(coord, b['lat']).deg]))


def _reframe(footprints, frame):
    """``(footprints in`` ``frame``, the frame actually used)``.

    Every vertex goes through **one** vectorised transform rather than one call
    per polygon: 5000 vertices as 5000 SkyCoord round trips would dominate the
    whole page build.
    """
    if frame == 'icrs' or not isinstance(footprints, dict):
        return footprints, 'icrs'
    flat, index = [], []
    for group in ('planned', 'observed'):
        for i, pointing in enumerate(footprints.get(group) or []):
            if not isinstance(pointing, dict):
                continue
            for key in ('nircam', 'miri'):
                for j, poly in enumerate(pointing.get(key) or []):
                    for k, vertex in enumerate(poly or []):
                        if len(vertex) < 2:
                            continue
                        lon, lat = _safe_num(vertex[0]), _safe_num(vertex[1])
                        if lon is None or lat is None:
                            continue
                        index.append((group, i, key, j, k))
                        flat.append((lon, lat))
    moved = _transform(flat, 'icrs', frame)
    if moved is None:                     # no astropy: draw it in ICRS instead
        return footprints, 'icrs'
    out = dict(footprints)
    for group in ('planned', 'observed'):
        out[group] = [dict(p) if isinstance(p, dict) else p
                      for p in (footprints.get(group) or [])]
        for pointing in out[group]:
            if isinstance(pointing, dict):
                for key in ('nircam', 'miri'):
                    if pointing.get(key):
                        pointing[key] = [[list(v) for v in (poly or [])]
                                         for poly in pointing[key]]
    for (group, i, key, j, k), value in zip(index, moved):
        out[group][i][key][j][k] = [value[0], value[1]]
    return out, frame


def _circ_mean_deg(values):
    """Mean of angles in degrees, wrap-safe.

    This survey does not cross RA = 0, but a footprint file for one that did
    would otherwise centre the map 180 deg from the data and project every
    vertex onto the far side of the sky.
    """
    if not values:
        return 0.0
    rad = math.pi / 180.0
    sin_sum = sum(math.sin(v * rad) for v in values)
    cos_sum = sum(math.cos(v * rad) for v in values)
    return math.degrees(math.atan2(sin_sum, cos_sum)) % 360.0


class _TanFrame(object):
    """Gnomonic (TAN) tangent plane plus the SVG mapping onto it.

    TAN because it is the projection the mosaics themselves carry, so a
    detector edge stays straight and the drawn outline is the outline the WCS
    would give.  Over a degree the choice of projection is far below the
    linewidth; what matters is that north is up and **east is left**, the
    orientation every other image of this field is shown in.
    """

    def __init__(self, ra0, dec0, xmin, xmax, ymin, ymax):
        self.ra0, self.dec0 = ra0, dec0
        span_x = max(xmax - xmin, 1e-9)
        span_y = max(ymax - ymin, 1e-9)
        pad_x, pad_y = span_x * STATIC_PAD, span_y * STATIC_PAD
        self.xmin, self.xmax = xmin - pad_x, xmax + pad_x
        self.ymin, self.ymax = ymin - pad_y, ymax + pad_y
        self.scale = STATIC_W / (self.xmax - self.xmin)      # units per degree
        self.width = STATIC_W
        self.height = round((self.ymax - self.ymin) * self.scale, 1)

    def plane(self, ra, dec):
        """Tangent-plane degrees ``(x, y)``, or ``None`` if over the horizon."""
        rad = math.pi / 180.0
        sin_d0, cos_d0 = math.sin(self.dec0 * rad), math.cos(self.dec0 * rad)
        sin_d, cos_d = math.sin(dec * rad), math.cos(dec * rad)
        dra = (ra - self.ra0) * rad
        cos_dra, sin_dra = math.cos(dra), math.sin(dra)
        denom = sin_d0 * sin_d + cos_d0 * cos_d * cos_dra
        if denom <= 0:                       # >90 deg from the tangent point
            return None
        xi = cos_d * sin_dra / denom / rad
        eta = (cos_d0 * sin_d - sin_d0 * cos_d * cos_dra) / denom / rad
        return (-xi, eta)                    # -xi: RA increases leftwards

    def xy(self, ra, dec):
        """SVG user coordinates, or ``None``."""
        pt = self.plane(ra, dec)
        if pt is None:
            return None
        return ((pt[0] - self.xmin) * self.scale,
                (self.ymax - pt[1]) * self.scale)          # y down in SVG

    def inside(self, xy, slack=0.0):
        return (xy is not None
                and -slack <= xy[0] <= self.width + slack
                and -slack <= xy[1] <= self.height + slack)


def _vertices(footprints):
    """Every (ra, dec) drawn on the static map, planned and observed."""
    out = []
    for group in ('planned', 'observed'):
        for pointing in footprints.get(group) or []:
            if not isinstance(pointing, dict):
                continue
            for key in ('nircam', 'miri'):
                for poly in pointing.get(key) or []:
                    for vertex in poly or []:
                        ra = _safe_num(vertex[0]) if len(vertex) > 1 else None
                        dec = _safe_num(vertex[1]) if len(vertex) > 1 else None
                        if ra is not None and dec is not None:
                            out.append((ra, dec))
    return out


def _frame_for(footprints):
    """A ``_TanFrame`` sized to the footprints, or ``None`` if there are none."""
    verts = _vertices(footprints)
    if len(verts) < 3:
        return None
    frame = _TanFrame(_circ_mean_deg([v[0] for v in verts]),
                      sum(v[1] for v in verts) / len(verts),
                      -1.0, 1.0, -1.0, 1.0)                 # provisional
    planar = [frame.plane(ra, dec) for ra, dec in verts]
    planar = [p for p in planar if p is not None]
    if len(planar) < 3:
        return None
    return _TanFrame(frame.ra0, frame.dec0,
                     min(p[0] for p in planar), max(p[0] for p in planar),
                     min(p[1] for p in planar), max(p[1] for p in planar))


def _num(value):
    """One decimal, without the trailing ``.0`` on whole numbers."""
    out = round(float(value), 1)
    return ('%d' % out) if out == int(out) else ('%.1f' % out)


def _polys_path(frame, polys):
    """One SVG path covering every polygon in ``polys`` (each a closed subpath)."""
    parts = []
    for poly in polys or []:
        pts = []
        for vertex in poly or []:
            if len(vertex) < 2:
                continue
            ra, dec = _safe_num(vertex[0]), _safe_num(vertex[1])
            xy = frame.xy(ra, dec) if ra is not None and dec is not None else None
            if xy is None:
                pts = []
                break
            pts.append(xy)
        if len(pts) >= 3:
            parts.append('M' + 'L'.join('%s %s' % (_num(x), _num(y))
                                        for x, y in pts) + 'Z')
    return ''.join(parts)


def _nice_step(span, target_lines=6):
    """A 1/2/5-times-power-of-ten step giving roughly ``target_lines`` lines."""
    if span <= 0:
        return 1.0
    raw = span / max(target_lines, 1)
    power = 10.0 ** math.floor(math.log10(raw))
    for mult in (1.0, 2.0, 5.0, 10.0):
        if raw <= mult * power:
            return mult * power
    return 10.0 * power


def _grid_line(frame, points):
    """A polyline path through ``points``, clipped to points on the plane."""
    drawn = [frame.xy(ra, dec) for ra, dec in points]
    drawn = [p for p in drawn if p is not None]
    if len(drawn) < 2:
        return '', None
    path = 'M' + 'L'.join('%s %s' % (_num(x), _num(y)) for x, y in drawn)
    labelled = [p for p in drawn if frame.inside(p)]
    return path, (labelled[-1] if labelled else None)


def _spread(lines, min_sep=26.0):
    """Drop labels that would land on top of one another.

    Lines of constant longitude and latitude can leave the drawn box within a
    few units of each other, and two graticules doubles the chance; the labels
    then overprint into something unreadable. Dropping one is better than
    stacking both -- the line is still there and still on a round value.
    """
    out, placed = [], []
    for path, label, text in lines:
        if label is not None:
            if any(abs(label[0] - x) < min_sep and abs(label[1] - y) < min_sep
                   for x, y in placed):
                label = None
            else:
                placed.append(label)
        out.append((path, label, text))
    return out


def _bbox_sky(frame):
    """The map's plane bounding box back on the sky, as ``(lon, lat)`` corners.

    Inverse gnomonic. The graticule needs to know what range of sky the drawn
    area covers; over a degree the corners bound it closely enough.
    """
    rad = math.pi / 180.0
    out = []
    for x, y in ((frame.xmin, frame.ymin), (frame.xmax, frame.ymin),
                 (frame.xmin, frame.ymax), (frame.xmax, frame.ymax),
                 ((frame.xmin + frame.xmax) / 2, (frame.ymin + frame.ymax) / 2)):
        xi, eta = -x * rad, y * rad
        rho = math.hypot(xi, eta)
        if rho == 0:
            out.append((frame.ra0, frame.dec0))
            continue
        c = math.atan(rho)
        lat = math.asin(math.cos(c) * math.sin(frame.dec0 * rad)
                        + eta * math.sin(c) * math.cos(frame.dec0 * rad) / rho)
        lon = frame.ra0 * rad + math.atan2(
            xi * math.sin(c),
            rho * math.cos(frame.dec0 * rad) * math.cos(c)
            - eta * math.sin(frame.dec0 * rad) * math.sin(c))
        out.append((math.degrees(lon), math.degrees(lat)))
    return out


def _graticule(frame, grid_frame, map_frame):
    """Lines of constant longitude and latitude, as ``(path, label_xy, text)``.

    ``grid_frame`` is the frame whose grid this is; ``map_frame`` is the frame
    the map itself is drawn in. When they differ the lines are generated in the
    grid's own coordinates and transformed onto the map, which is what makes the
    second graticule curve across the first instead of paralleling it.
    """
    corners = _bbox_sky(frame)
    if grid_frame != map_frame:
        corners = _transform(corners, map_frame, grid_frame)
        if corners is None:                  # no astropy: no overlay graticule
            return []
    spec = _FRAMES[grid_frame]
    lons = [c[0] for c in corners]
    if spec['wrap'] == 360.0 and max(lons) - min(lons) > 180.0:
        lons = [(v - 360.0 if v > 180.0 else v) for v in lons]
    lon_lo, lon_hi = min(lons), max(lons)
    lat_lo, lat_hi = min(c[1] for c in corners), max(c[1] for c in corners)
    lon_step = _nice_step(lon_hi - lon_lo)
    lat_step = _nice_step(lat_hi - lat_lo)

    def line(points):
        if grid_frame != map_frame:
            points = _transform(points, grid_frame, map_frame)
            if points is None:
                return '', None
        return _grid_line(frame, points)

    def span(lo, hi):
        return [lo + (hi - lo) * i / (GRID_SAMPLES - 1.0)
                for i in range(GRID_SAMPLES)]

    lines = []
    value = math.ceil(lon_lo / lon_step) * lon_step
    while value <= lon_hi:
        path, label = line([(value, v) for v in span(lat_lo, lat_hi)])
        if path:
            lines.append((path, label,
                          '%s %g' % (spec['lon_label'], round(value, 4)) + DEG))
        value += lon_step
    value = math.ceil(lat_lo / lat_step) * lat_step
    while value <= lat_hi:
        path, label = line([(v, value) for v in span(lon_lo, lon_hi)])
        if path:
            # `%+g` renders the equator as "+0", which reads as a rounded small
            # positive number rather than as the plane itself.
            shown = round(value, 4)
            text = ('%s 0' % spec['lat_label'] if shown == 0
                    else '%s %+g' % (spec['lat_label'], shown))
            lines.append((path, label, text + DEG))
        value += lat_step
    return lines


def _reframe_polys(polys, frame_name):
    """``[[(lon, lat), ...], ...]`` from ICRS into ``frame_name``.

    One vectorised transform for the whole set. Returns the input unchanged when
    the transform is unavailable, which is the same fallback ``_reframe`` makes:
    an untransformed overlay is wrong, but a *missing* one is invisible, and the
    frame fallback applies to the whole map at once.
    """
    if frame_name == 'icrs':
        return [[tuple(v[:2]) for v in (poly or []) if len(v) >= 2]
                for poly in polys]
    flat, shape = [], []
    for poly in polys:
        kept = [v for v in (poly or []) if len(v) >= 2]
        shape.append(len(kept))
        flat.extend((v[0], v[1]) for v in kept)
    moved = _transform(flat, 'icrs', frame_name)
    if moved is None:
        return [[tuple(v[:2]) for v in (poly or []) if len(v) >= 2]
                for poly in polys]
    out, at = [], 0
    for count in shape:
        out.append(moved[at:at + count])
        at += count
    return out


def _roman_polys(roman):
    """Roman GBTDS **spring** polygons from the GBTDS file.

    ``target_area`` in that file is the **JWST** target area, not a Roman layer;
    it was offered under the Roman heading, where it read as Roman context and
    was simply mislabelled.  It is not drawn.

    The autumn season is not drawn either.  Spring and autumn are the same tiles
    at two roll angles, so the two layers covered nearly the same sky twice and
    the second one added a colour and a toggle without adding information.  The
    file still carries ``autumn`` and this function still ignores it, so nothing
    has to be regenerated to change that decision back.
    """
    spring = []
    if not isinstance(roman, dict):
        return spring
    tiles = roman.get('tiles')
    if isinstance(tiles, dict):
        for tile in tiles.values():
            if not isinstance(tile, dict):
                continue
            spring.extend(tile.get('spring') or [])
    return spring


def _rgps_polys(rgps):
    """``{component: [poly, ...]}`` from the RGPS file, in declared order.

    Every component key is present even when empty, so a missing or partial
    file yields empty layers with working toggles rather than absent buttons.
    """
    out = {key: [] for key, _id, _c, _label in RGPS_COMPONENTS}
    if not isinstance(rgps, dict):
        return out
    components = rgps.get('components')
    if not isinstance(components, dict):
        return out
    for key in out:
        for region in components.get(key) or []:
            if not isinstance(region, dict):
                continue
            poly = region.get('poly')
            if poly:
                out[key].append(poly)
    return out


def _plain_layer(frame, polys, color, fill_opacity, layer_id, label, width=1.2):
    """A single group of polygons with no per-item titles."""
    path = _polys_path(frame, polys)
    return ('<g id="%s" class="gcm-lyr gcm-sky-off" data-label="%s" stroke="%s" '
            'fill="%s" fill-opacity="%s" stroke-width="%s" '
            'vector-effect="non-scaling-stroke">%s</g>'
            % (layer_id, _esc(label), color, color, fill_opacity, width,
               ('<path d="%s"/>' % path) if path else ''))


def _pointing_title(pointing):
    filters = pointing.get('filters') or {}
    bands = '/'.join(str(v) for v in (filters.get('ShortFilter'),
                                      filters.get('LongFilter')) if v)
    ra, dec = _safe_num(pointing.get('ra')), _safe_num(pointing.get('dec'))
    where = ('  %.4f %+.4f' % (ra, dec)) if ra is not None and dec is not None else ''
    return '%s%s%s' % (pointing.get('target') or ('#%s' % pointing.get('number')),
                       ('  ' + bands) if bands else '', where)


def _layer(frame, pointings, key, color, fill_opacity, layer_id, label):
    """One instrument's polygons for one group, as a titled ``<g>`` per pointing.

    Footprints used to be wrapped in an SVG ``<a>`` to MAST where the tile had
    run.  They are not any more: clicking a footprint now SELECTS it, and a
    click that sometimes selected and sometimes navigated to another site --
    depending on a status the reader cannot see under the cursor -- is not one
    gesture.  The archive link lives on the schedule table's state badge, which
    names the observation it belongs to.
    """
    body = []
    count = 0
    for pointing in pointings:
        if not isinstance(pointing, dict):
            continue
        path = _polys_path(frame, pointing.get(key))
        if not path:
            continue
        count += 1
        # data-obs is what the tile picker below keys on.  It is the
        # observation NUMBER rather than the array index: the two coincide only
        # while every pointing is drawable, and a pointing dropped for want of
        # a target coordinate would silently shift every tile after it.
        body.append('<g data-obs="%s"><title>%s</title><path d="%s"/></g>'
                    % (_esc(pointing.get('number') or ''),
                       _esc(_pointing_title(pointing)), path))
    return ('<g id="%s" class="gcm-lyr" data-label="%s" stroke="%s" fill="%s" '
            'fill-opacity="%s" stroke-width="1.1" vector-effect="non-scaling-stroke">'
            '%s</g>' % (layer_id, _esc(label), color, color,
                        fill_opacity, ''.join(body))), count


def static_map(footprints, roman=None, frame_name=DEFAULT_FRAME, rgps=None):
    """The footprints as a self-contained inline SVG.

    Returns ``(svg, info)``; ``svg`` is ``''`` when there is nothing drawable,
    in which case the caller should say so rather than showing an empty box.
    ``info['frame']`` is the frame actually drawn, which is ICRS rather than the
    requested one when astropy is missing.
    """
    data, frame_name = _reframe(footprints, frame_name)
    frame = _frame_for(data)
    if frame is None:
        return '', {}
    planned = [p for p in (data.get('planned') or []) if isinstance(p, dict)]
    observed = [p for p in (data.get('observed') or []) if isinstance(p, dict)]

    # Status splits the planned group into three drawn layers.  Anything whose
    # status is unrecognised -- including a footprint file built before statuses
    # existed, where it is absent entirely -- falls through to the plain planned
    # layer, so an older file renders exactly as it did.
    def _status_of(rec):
        return str(rec.get('status') or '').strip().lower()

    scheduled = [p for p in planned if _status_of(p) == 'scheduled']
    skipped = [p for p in planned if _status_of(p) == 'skipped']
    rest = [p for p in planned
            if _status_of(p) not in ('scheduled', 'skipped')]
    other = 'icrs' if frame_name == 'galactic' else 'galactic'

    grid = []
    native = _graticule(frame, frame_name, frame_name)
    overlay = _graticule(frame, other, frame_name)
    # Native labels get priority; the overlay's then have to avoid both those
    # and each other, so the two graticules cannot print over one another.
    native = _spread(native)
    overlay = _spread(native + overlay)[len(native):]
    for path, label, text in native:
        grid.append('<path class="gcm-grid-eq" d="%s"/>' % path)
        if label is not None:
            grid.append('<text class="gcm-grid-lab" x="%s" y="%s">%s</text>'
                        % (_num(label[0] + 3), _num(label[1] - 3), _esc(text)))
    gal = []
    for path, label, text in overlay:
        gal.append('<path class="gcm-grid-gal" d="%s"/>' % path)
        if label is not None:
            gal.append('<text class="gcm-grid-lab gcm-grid-lab-gal" x="%s" '
                       'y="%s">%s</text>'
                       % (_num(label[0] + 3), _num(label[1] - 3), _esc(text)))

    nircam, n_nircam = _layer(frame, rest, 'nircam', COLOR_NIRCAM_PLANNED,
                              '.09', 'stat-nircam', 'NIRCam planned')
    miri, n_miri = _layer(frame, rest, 'miri', COLOR_MIRI_PLANNED,
                          '.13', 'stat-miri', 'MIRI parallel planned')
    sch_n, n_sch_n = _layer(frame, scheduled, 'nircam', COLOR_SCHEDULED,
                            '.12', 'stat-sch-nircam', 'scheduled NIRCam')
    sch_m, n_sch_m = _layer(frame, scheduled, 'miri', COLOR_SCHEDULED,
                            '.12', 'stat-sch-miri', 'scheduled MIRI')
    skp_n, n_skp_n = _layer(frame, skipped, 'nircam', COLOR_SKIPPED,
                            '.16', 'stat-skp-nircam', 'skipped NIRCam')
    skp_m, n_skp_m = _layer(frame, skipped, 'miri', COLOR_SKIPPED,
                            '.16', 'stat-skp-miri', 'skipped MIRI')
    obs_n, n_obs_n = _layer(frame, observed, 'nircam', COLOR_OBSERVED,
                            '.18', 'stat-obs-nircam', 'observed NIRCam')
    obs_m, n_obs_m = _layer(frame, observed, 'miri', COLOR_OBSERVED,
                            '.18', 'stat-obs-miri', 'observed MIRI')

    # Roman is drawn here too, not only in the interactive view. It used to be
    # Aladin-only, which made its toggles do nothing at all until someone
    # loaded 1.8 MB of script -- they looked like live buttons and were not.
    # The same applies to RGPS, so it is reframed and drawn in this pass.
    spring_p = _roman_polys(roman)
    rgps_p = _rgps_polys(rgps)
    aces_p = [[tuple(v[:2]) for v in poly if len(v) >= 2]
              for poly in (footprints.get('aces') or [])]
    rgps_order = [key for key, _id, _c, _label in RGPS_COMPONENTS]
    rgps_flat = [poly for key in rgps_order for poly in rgps_p[key]]
    n_roman = len(spring_p)
    n_rgps = len(rgps_flat)
    # One reframe call for everything: it is the expensive step (a SkyCoord
    # transform per vertex), and the RGPS wide-area box alone is ~120 vertices.
    reframed = _reframe_polys(spring_p + aces_p + rgps_flat, frame_name)
    at = 0
    spring = _plain_layer(frame, reframed[at:at + len(spring_p)], COLOR_SPRING,
                          '.05', 'stat-spring', 'Roman GBTDS spring')
    at += len(spring_p)
    aces = _plain_layer(frame, reframed[at:at + len(aces_p)],
                        COLOR_ACES, '.04', 'stat-aces', 'ACES coverage',
                        width=1.6)
    at += len(aces_p)
    rgps_layers = []
    for key, layer_id, color, label in RGPS_COMPONENTS:
        count = len(rgps_p[key])
        rgps_layers.append(_plain_layer(frame, reframed[at:at + count], color,
                                        '.04', 'stat-' + layer_id, label))
        at += count

    # The HUD is rendered at zoom 1 here so it exists without JavaScript, and
    # rewritten by the viewer's zoom handler: the bar has to stay a real angular
    # length (it grows on screen as you zoom in) while its label and the compass
    # have to stay a constant *screen* size, which no single SVG unit does.
    bar = frame.scale / 60.0                      # one arcminute, user units
    bar_y = frame.height - 26
    hud = (
        '<g id="gcm-sky-hud" class="gcm-sky-bar">'
        '<path id="gcm-sky-barline" d="M28 %s h%s" '
        'vector-effect="non-scaling-stroke"/>'
        '<text id="gcm-sky-barlab" x="%s" y="%s">1′</text>'
        '<g id="gcm-sky-compass">'
        '<path d="M52 62 V26 M52 62 H16" vector-effect="non-scaling-stroke"/>'
        '<text x="52" y="20" text-anchor="middle">%s</text>'
        '<text x="10" y="66" text-anchor="end">%s</text></g></g>'
        % (_num(bar_y), _num(bar), _num(28), _num(bar_y - 7),
           # The axes are whatever the map's frame is, so the compass must say
           # so: labelling a Galactic map N/E would name the wrong directions.
           _esc(_FRAMES[frame_name]['lat_label'] + '+'),
           _esc(_FRAMES[frame_name]['lon_label'] + '+')))

    axes = ('Galactic longitude increasing left, latitude up'
            if frame_name == 'galactic' else 'north up, east left')
    svg = ('<svg id="gcm-sky-static" class="gcm-sky-static" '
           'viewBox="0 0 %s %s" preserveAspectRatio="xMidYMid meet" '
           'role="group" aria-label="Survey footprints on the sky, %s">'
           '<g id="gcm-sky-pan">%s%s%s%s%s%s%s%s%s%s%s%s%s</g>%s</svg>'
           % (_num(frame.width), _num(frame.height), _esc(axes),
              ''.join(grid), ''.join(gal), spring, ''.join(rgps_layers), aces,
              nircam, miri, sch_n, sch_m, skp_n, skp_m, obs_n, obs_m, hud))
    info = {'n_nircam': n_nircam, 'n_miri': n_miri,
            'n_observed': n_obs_n + n_obs_m, 'n_roman': n_roman,
            'n_scheduled': len(scheduled), 'n_skipped': len(skipped),
            'n_aces': len(aces_p), 'n_rgps': n_rgps,
            'n_rgps_by': {k: len(rgps_p[k]) for k in rgps_order},
            'width': frame.width, 'height': frame.height,
            'scale': frame.scale,          # SVG user units per degree
            'frame': frame_name, 'axes': axes,
            'overlay_grid': bool(gal)}
    return svg, info


def section(footprints, roman=None, aladin_src=ALADIN_LOCAL,
            data_url=FOOTPRINTS_JSON, roman_url=ROMAN_JSON,
            frame_name=DEFAULT_FRAME, rgps=None, rgps_url=RGPS_JSON):
    """The whole sky-view section, or a note when there is no footprint data."""
    if not isinstance(footprints, dict) or not footprints:
        return ('<section class="gcm-sec" id="skyview"><h2>Sky view</h2>'
                '<p class="gcm-empty">No footprint data — run '
                '<code>scripts/monitoring/build_footprints.py</code> to generate '
                '<code>footprints.json</code>.</p></section>')

    n_planned = _safe_num(footprints.get('n_planned'), 0) or 0
    n_observed = _safe_num(footprints.get('n_observed'), 0) or 0
    n_planned, n_observed = int(n_planned), int(n_observed)
    rng = footprints.get('pa_v3_range') or []
    lo = _safe_num(rng[0]) if len(rng) > 0 else None
    hi = _safe_num(rng[1]) if len(rng) > 1 else None
    pa = _safe_num(footprints.get('pa_v3'))
    pa_note = ((f'PA_V3 {pa:.0f}°' if pa is not None else 'PA_V3 unrecorded')
               + (f' (program allows {lo:.0f}–{hi:.0f}°)'
                  if lo is not None and hi is not None else ''))
    dither = footprints.get('dither') or {}
    dithered = any(p.get('dithered')
                   for p in (footprints.get('planned') or [])
                   if isinstance(p, dict))
    dither_note = ''
    if dither.get('PrimaryDitherType'):
        pattern = ('/'.join(dither.get('PrimaryDitherType', []))
                   + (' ' + '/'.join(dither.get('PrimaryDithers', []))
                      if dither.get('PrimaryDithers') else ''))
        if dithered:
            dither_note = (
                f" Each outline is one pointing's <em>whole</em>"
                f" {_esc(pattern)} dither pattern rather than a single"
                f" exposure. That pattern is what fills the ~41″ gap between the"
                f" two NIRCam modules and the gaps between detectors, so drawing"
                f" the eight detectors separately would advertise holes the"
                f" observation does not leave.")
        else:
            dither_note = (
                f" Each pointing dithers ({_esc(pattern)}) but only the nominal"
                f" position is drawn, so the covered area is larger than these"
                f" outlines.")

    # ---- tile roster (the picker) and the execution ledger ----------------
    # Built from BOTH groups: `planned` and `observed` are a display split, not
    # an identity, and a tile has to stay findable by number whichever side of
    # it it lands on.  Sorted numerically -- string order puts 10 before 2 and
    # made the picker unusable for a 139-tile survey.
    tiles = []
    for group in ('planned', 'observed'):
        for rec in (footprints.get(group) or []):
            if not isinstance(rec, dict):
                continue
            num = _safe_num(rec.get('number'))
            tiles.append({
                'n': int(num) if num is not None else None,
                'number': str(rec.get('number') or ''),
                'target': str(rec.get('target') or ''),
                'status': str(rec.get('status') or ''),
                'ra': _safe_num(rec.get('ra')),
                'dec': _safe_num(rec.get('dec')),
                'start': str(rec.get('start') or ''),
            })
    tiles = sorted([t for t in tiles if t['n'] is not None],
                   key=lambda t: t['n'])

    def _by_status(name):
        return [t for t in tiles if t['status'].strip().lower() == name]

    def _has_run(status):
        return str(status).strip().lower() in RUN_STATUSES

    def _observed_breakdown(counts):
        """' (3 archived, 7 executed)' -- the lifecycle stages behind the
        total, since 'archived' means the data is in MAST and 'collecting'
        means it is not there yet, and a reader chasing data cares which."""
        parts = ['%d %s' % (v, k.lower())
                 for k, v in sorted(counts.items()) if _has_run(k)]
        return (' <span class="gcm-sky-lab" style="display:inline">(%s)</span>'
                % ', '.join(parts)) if len(parts) > 1 else ''

    # Every status that means the visit RAN, not just 'Executed' -- STScI moves
    # a visit on to 'Collecting' and then 'Archived', and counting one value
    # made the ledger drop tiles as they progressed.
    executed = [t for t in tiles if _has_run(t['status'])]
    skipped = _by_status('skipped')
    scheduled = _by_status('scheduled')
    status_counts = footprints.get('status_counts') or {}
    status_source = footprints.get('status_source') or 'apt'

    program = footprints.get('program')

    def _tile_links(items, cls):
        """Every number here drives the MAP, and none of them leaves the page.

        This used to send executed tiles out to MAST.  The archive link now
        lives on the schedule table's state badge below, where the row already
        says which observation it is and what state it is in; a link that
        navigated away from the map, out of a control panel whose other numbers
        moved the map, was two different gestures wearing one appearance.

        Each anchor carries ``data-obs`` as well as ``data-goto`` so the map can
        light the matching number up when a footprint is clicked -- the reverse
        direction of the same association.
        """
        out = []
        for t in items:
            stage = t['status'].strip().lower()
            note = STAGE_NOTE.get(stage)
            title = '%s%s%s' % (t['target'],
                                '  ' + t['start'] if t['start'] else '',
                                '  (%s: %s)' % (t['status'], note)
                                if note else '')
            out.append('<a data-goto="%s" data-obs="%s" class="%s" '
                       'title="%s">%s</a>'
                       % (_esc(t['number']), _esc(t['number']), _esc(cls),
                          _esc(title), _esc(t['number'])))
        return ', '.join(out) or '<span class="gcm-sky-empty">none</span>'

    if status_counts:
        # "Observed", not "Executed": the 12 tiles here are spread across
        # Executed / Archived / Collecting, and labelling the total with one of
        # its three members reads as a count of that member.
        ledger_rows = [
            '<div><b class="ex">Observed %d</b>%s &nbsp;%s</div>'
            % (len(executed), _observed_breakdown(status_counts),
               _tile_links(executed, 'ex')),
            '<div><b class="sk">Skipped %d</b> &nbsp;%s</div>'
            % (len(skipped), _tile_links(skipped, 'sk')),
        ]
        # Listed with its numbers, not just a count, because this section
        # replaced the tile dropdown: that is now the only way to reach a
        # named tile that has not run.  Flight Ready stays a bare count in
        # the tail below -- 64 numbers with no date between them is a wall,
        # and none of them is findable by anything but its number anyway.
        if scheduled:
            ledger_rows.append(
                '<div><b class="sc">Scheduled %d</b> &nbsp;%s</div>'
                % (len(scheduled), _tile_links(scheduled, 'sc')))
        # The tail is what is NOT above it.  Excluding only 'executed' listed
        # Archived and Collecting again underneath, so the same three tiles were
        # counted twice on one line and 12 + 3 + 2 did not add up to anything.
        #
        # These used to be bare counts, on the reasoning that 59 numbers with
        # no date between them is a wall.  But a bare count is the one form in
        # which an observation appears NOWHERE: o062 is GC_62, status
        # Implementation, and it had no card (no data), no schedule row (not
        # scheduled) and no name here -- so "is o062 in this survey at all"
        # had no answer on the page.  Collapsed behind a <details>, the numbers
        # cost nothing until asked for and every observation is findable.
        tail = [(k, v) for k, v in sorted(status_counts.items())
                if not _has_run(k)
                and k.strip().lower() not in ('skipped', 'scheduled')]
        for label, count in tail:
            tiles_here = _by_status(label.strip().lower())
            if tiles_here:
                ledger_rows.append(
                    '<details class="gcm-sky-more"><summary class="gcm-sky-lab">'
                    '%s %d</summary><div class="gcm-sky-stat">%s</div></details>'
                    % (_esc(label), count, _tile_links(tiles_here, 'pl')))
            else:
                # Counted by the status table but not present as a tile we can
                # name -- report the count rather than inventing a list.
                ledger_rows.append(
                    '<div class="gcm-sky-lab" style="margin-top:4px">%s %d</div>'
                    % (_esc(label), count))
        ledger = ('<details class="gcm-sky-sec" id="gcm-sky-exec" open>'
                  '<summary class="gcm-sky-lab">Execution</summary>'
                  '<div class="gcm-sky-stat">%s</div></details>'
                  % ''.join(ledger_rows))
    else:
        # No status source reached: say that, rather than showing "Executed 0",
        # which asserts a fact that was never measured.
        ledger = ('<details class="gcm-sky-sec" id="gcm-sky-exec" open>'
                  '<summary class="gcm-sky-lab">Execution</summary>'
                  '<div class="gcm-sky-stat gcm-sky-empty">visit status '
                  'unavailable</div></details>')

    status_note = ("STScI's per-visit status table"
                   if status_source == 'stsci-visit-status'
                   else 'the APT visit status, which reports IMPLEMENTATION '
                        'for every visit and so cannot show a visit that has '
                        'run or been skipped')

    # There is no tile dropdown any more.  A <select> of 139 entries was a
    # scrolling list of numbers with no map next to it, and it duplicated the
    # Execution section: both existed to answer "where is tile N", one of them
    # already grouped by what the tile had DONE.  Selection now happens in the
    # Execution section or by clicking the map, and both directions light the
    # same tile.  `TILES` stays -- it is what turns a number into a position.
    jsgeom_js = jsgeom.HIT_TEST_JS
    drag_slop_px = json.dumps(DRAG_SLOP_PX)
    tile_js = [{'n': t['number'], 'ra': t['ra'], 'dec': t['dec'],
                'target': t['target'], 'status': t['status']}
               for t in tiles]
    tiles_json = json.dumps(tile_js)
    drag_edge_px = json.dumps(DRAG_EDGE_PX)
    nircam_hips_json = json.dumps(TREASURY_NIRCAM_HIPS)

    observed_cls = 'gcm-sky-empty' if not n_observed else ''

    def _survey_button(index, name, url, note):
        title = f' title="{_esc(note)}"' if note else ''
        return (f'<button class="gcm-sky-btn survey'
                f'{" on" if index == 0 else ""}"{title} '
                f'data-survey="{_esc(url)}">{_esc(name)}</button>')

    surveys = ''.join(_survey_button(i, *entry)
                      for i, entry in enumerate(SURVEYS))

    static_svg, static_info = static_map(footprints, roman, frame_name,
                                        rgps=rgps)
    if not static_svg:
        static_svg = ('<div class="gcm-sky-nostatic">Footprint data contains no '
                      'drawable polygons.</div>')
    # After static_map: it is what splits the planned group by status, so the
    # button counts have to come from its info rather than be recomputed here
    # -- two independent counts of the same thing drift.
    n_scheduled = int(_safe_num(static_info.get('n_scheduled'), 0) or 0)
    n_skipped = int(_safe_num(static_info.get('n_skipped'), 0) or 0)
    scheduled_cls = 'gcm-sky-empty' if not n_scheduled else ''
    skipped_cls = 'gcm-sky-empty' if not n_skipped else ''
    view_w = _safe_num(static_info.get('width'), 1000.0)
    view_h = _safe_num(static_info.get('height'), 1000.0)
    frame_scale = _safe_num(static_info.get('scale'), 0.0)
    drawn_frame = static_info.get('frame', 'icrs')
    spec = _FRAMES[drawn_frame]
    other = _FRAMES['icrs' if drawn_frame == 'galactic' else 'galactic']
    axes_note = ('Galactic coordinates, <em>l</em> increasing left'
                 if drawn_frame == 'galactic' else 'North up, east left')
    grid_note = ('grid %s/%s solid%s'
                 % (spec['lon_label'], spec['lat_label'],
                    (', %s/%s dashed' % (other['lon_label'], other['lat_label']))
                    if static_info.get('overlay_grid') else ''))
    spring_p = _roman_polys(roman)
    n_spring = len(spring_p)
    n_rgps_by = static_info.get('n_rgps_by') or {}
    # Enough zoom-out to reach the Roman tiles, which sit outside the JWST
    # bounding box that sets the home view; a little more when they are absent
    # would only show empty sky.
    zoom_out_max = 8 if static_info.get('n_roman') else 3

    return f"""
<section class="gcm-sec gcm-sky" id="skyview"><h2>Sky view — survey footprints</h2>
<details class="gcm-fold"><summary>about these footprints</summary>
<p class="gcm-note">Program {_esc(footprints.get('program'))},
<em>{_esc(footprints.get('title'))}</em>: {n_planned} planned pointings, NIRCam
prime with MIRI as a coordinated parallel. The MIRI parallel sits ~7.5′ from the
prime and so covers <em>different sky</em>, which is why it is drawn separately.
{_esc(pa_note)} — not fixed until each visit is scheduled, and the program may yet
request the 180° flip, so these positions are <em>indicative</em>: across the
allowed range alone the MIRI parallel moves ~125″, about the width of a NIRCam
module, and a flip moves it ~15′.{dither_note} <strong>{n_observed}</strong>
pointings observed so far, from {status_note}.</p></details>

<div class="gcm-sky-wrap">
  <div id="gcm-aladin" class="gcm-sky-off"></div>
  {static_svg}

  <div class="gcm-sky-ui" id="gcm-sky-ui">
    <h4 id="gcm-sky-grip" title="drag to move this panel">Footprints</h4>

    <details class="gcm-sky-sec" open>
      <summary class="gcm-sky-lab">JWST — planned</summary>
      <div class="gcm-sky-row">
        <button class="gcm-sky-btn on" id="lyr-nircam"
                style="color:{COLOR_NIRCAM_PLANNED}">NIRCam
          <span class="gcm-sky-count">{n_planned}</span></button>
        <button class="gcm-sky-btn on" id="lyr-miri"
                style="color:{COLOR_MIRI_PLANNED}">MIRI ∥
          <span class="gcm-sky-count">{n_planned}</span></button>
      </div>
    </details>

    <details class="gcm-sky-sec" open>
      <summary class="gcm-sky-lab">JWST — status</summary>
      <div class="gcm-sky-row">
        <button class="gcm-sky-btn on" id="lyr-observed"
                style="color:{COLOR_OBSERVED}">executed
          <span class="gcm-sky-count {observed_cls}">{n_observed or 'none yet'}</span></button>
        <button class="gcm-sky-btn on" id="lyr-scheduled"
                style="color:{COLOR_SCHEDULED}">scheduled
          <span class="gcm-sky-count {scheduled_cls}">{n_scheduled or 'none'}</span></button>
        <button class="gcm-sky-btn on" id="lyr-skipped"
                style="color:{COLOR_SKIPPED}">skipped
          <span class="gcm-sky-count {skipped_cls}">{n_skipped or 'none'}</span></button>
      </div>
    </details>

    {ledger}

    <details class="gcm-sky-sec">
      <summary class="gcm-sky-lab">Other surveys (context)</summary>
      <div class="gcm-sky-row">
        <button class="gcm-sky-btn" id="lyr-aces"
                style="color:{COLOR_ACES}">ACES</button>
        <button class="gcm-sky-btn" id="lyr-spring"
                style="color:{COLOR_SPRING}">Roman GBTDS
          <span class="gcm-sky-count">{n_spring}</span></button>
        <button class="gcm-sky-btn" id="lyr-rgps-tds"
                style="color:{COLOR_RGPS_TDS}">RGPS TDS
          <span class="gcm-sky-count">{n_rgps_by.get('time_domain', 0)}</span></button>
      </div>
    </details>

    <details class="gcm-sky-sec">
      <summary class="gcm-sky-lab">Background</summary>
      <div class="gcm-sky-row">{surveys}</div>
      <div class="gcm-sky-lab" style="margin-top:6px">Over the background</div>
      <div class="gcm-sky-row">
        <button class="gcm-sky-btn on" id="lyr-nircam-hips"
                title="program 10678 NIRCam (R=F480M G=mean B=F212N), drawn on
                       top of the background; astrometry is provisional"
                >NIRCam imagery</button>
      </div>
    </details>

    <details class="gcm-sky-sec">
      <summary class="gcm-sky-lab">Legend</summary>
      <div class="gcm-sky-legend">
        <div class="gcm-sky-sw" style="background:{COLOR_NIRCAM_PLANNED}"></div>
        <div>NIRCam planned</div>
        <div class="gcm-sky-sw" style="background:{COLOR_MIRI_PLANNED}"></div>
        <div>MIRI parallel planned</div>
        <div class="gcm-sky-sw" style="background:{COLOR_SCHEDULED}"></div>
        <div>scheduled — has a date, not yet run</div>
        <div class="gcm-sky-sw" style="background:{COLOR_SKIPPED}"></div>
        <div>skipped — was scheduled and did not run</div>
        <div class="gcm-sky-sw" style="background:{COLOR_OBSERVED}"></div>
        <div>executed</div>
      </div>
    </details>
  </div>
</div>

<details class="gcm-fold"><summary>how to use the map</summary>
<p class="gcm-sky-foot">{axes_note}; {grid_note}. Hover a pointing for its
target and filters. Drag to pan; click the map, then scroll to zoom. The
interactive view adds sky imagery you can pan across.</p></details>
<p class="gcm-sky-foot">
<button class="gcm-sky-load" id="gcm-sky-reset" type="button">reset view</button>
<button class="gcm-sky-load" id="gcm-sky-load" type="button">load interactive view</button>
<span class="gcm-sky-note" id="gcm-sky-note"></span></p>
</section>

<script>
(function () {{
  var DATA_URL = {json.dumps(data_url)};
  var ALADIN_SRC = {json.dumps(aladin_src)};
  var ROMAN_URL = {json.dumps(roman_url)};
  var ROMAN = {{}};
  var RGPS_URL = {json.dumps(rgps_url)};
  var RGPS = {{}};
  var VIEW = {json.dumps([view_w, view_h])};
  var UNITS_PER_DEG = {frame_scale:.6f};
  var C = {json.dumps({'nircam': COLOR_NIRCAM_PLANNED, 'miri': COLOR_MIRI_PLANNED,
                       'observed': COLOR_OBSERVED,
                       'scheduled': COLOR_SCHEDULED, 'skipped': COLOR_SKIPPED,
                       'spring': COLOR_SPRING,
                       'aces': COLOR_ACES,
                       'rgps-tds': COLOR_RGPS_TDS})};
  // Layer key -> component key in rgps.json, so the fetch and the toggles
  // agree without repeating either name.
  var RGPS_KEYS = {json.dumps({lid: key for key, lid, _c, _l in RGPS_COMPONENTS})};

  // Which static <g> each toggle owns.  `observed` owns two, because the
  // observed layer draws both instruments in one color.
  var STATIC_GROUPS = {{
    nircam: ['stat-nircam'], miri: ['stat-miri'],
    observed: ['stat-obs-nircam', 'stat-obs-miri'],
    scheduled: ['stat-sch-nircam', 'stat-sch-miri'],
    skipped: ['stat-skp-nircam', 'stat-skp-miri'],
    spring: ['stat-spring'], aces: ['stat-aces'],
    'rgps-tds': ['stat-rgps-tds']
  }};

  var TILES = {tiles_json};
  // number -> its polygons, filled when footprints.json arrives.  The picker
  // needs this to draw the highlight in Aladin; the static map highlights by
  // class instead and so works before any fetch.
  var FP = {{ byNumber: {{}} }};
  var svg = document.getElementById('gcm-sky-static');
  var note = document.getElementById('gcm-sky-note');
  var loadBtn = document.getElementById('gcm-sky-load');
  var resetBtn = document.getElementById('gcm-sky-reset');
  var aladinDiv = document.getElementById('gcm-aladin');

  // Layer state is shared: a toggle drives the static groups now and the Aladin
  // overlays later, so the view you built survives the upgrade.
  var on = {{ nircam: true, miri: true, observed: true,
             scheduled: true, skipped: true,
             spring: false, aces: false,
             'rgps-tds': false }};
  var L = null;                      // Aladin overlays, once they exist

  function applyLayers() {{
    Object.keys(STATIC_GROUPS).forEach(function (k) {{
      STATIC_GROUPS[k].forEach(function (id) {{
        var g = document.getElementById(id);
        if (g) {{ g.classList.toggle('gcm-sky-off', !on[k]); }}
      }});
    }});
    if (L) {{
      Object.keys(L).forEach(function (k) {{
        // `pick` is the tile highlight: it belongs to the picker, not to a
        // layer toggle, and `on.pick` is undefined -- so the generic loop
        // would hide it the first time any toggle was touched.
        if (k === 'pick') {{ return; }}
        on[k] ? L[k].show() : L[k].hide();
      }});
    }}
  }}

  [['lyr-nircam', 'nircam'], ['lyr-miri', 'miri'], ['lyr-observed', 'observed'],
   ['lyr-scheduled', 'scheduled'], ['lyr-skipped', 'skipped'],
   ['lyr-spring', 'spring'], ['lyr-aces', 'aces'],
   ['lyr-rgps-tds', 'rgps-tds']
  ].forEach(function (pair) {{
    var el = document.getElementById(pair[0]);
    if (!el) {{ return; }}
    el.classList.toggle('on', on[pair[1]]);
    el.addEventListener('click', function () {{
      on[pair[1]] = !on[pair[1]];
      el.classList.toggle('on', on[pair[1]]);
      applyLayers();
    }});
  }});

  // ------------------------------------------------------------ drag the panel
  // The controls sit ON the map, so wherever they are they hide part of it.
  // Rather than pick a corner for everyone, let the reader move them.
  (function () {{
    var panel = document.getElementById('gcm-sky-ui');
    var grip = document.getElementById('gcm-sky-grip');
    var wrap = panel && panel.parentElement;
    if (!panel || !grip || !wrap) {{ return; }}

    var dragging = false, dx = 0, dy = 0;

    // Same arithmetic as `skyview.clamp_panel`, whose tests cover the numbers;
    // EDGE is emitted from that module so the two cannot drift.
    var EDGE = {drag_edge_px};
    function clampTo(left, top) {{
      var w = wrap.clientWidth, h = wrap.clientHeight;
      var pw = panel.offsetWidth, ph = panel.offsetHeight;
      return [Math.min(Math.max(left, EDGE - pw), w - EDGE),
              Math.min(Math.max(top, 0), h - EDGE)];
    }}

    function place(left, top) {{
      var xy = clampTo(left, top);
      panel.style.left = xy[0] + 'px';
      panel.style.top = xy[1] + 'px';
      // The panel is anchored with `right` in CSS; setting `left` without
      // clearing that pins BOTH edges and the panel stretches instead of
      // moving.
      panel.style.right = 'auto';
    }}

    grip.addEventListener('pointerdown', function (ev) {{
      if (ev.button !== undefined && ev.button !== 0) {{ return; }}
      dragging = true;
      var p = panel.getBoundingClientRect(), w = wrap.getBoundingClientRect();
      dx = ev.clientX - p.left;
      dy = ev.clientY - p.top;
      place(p.left - w.left, p.top - w.top);   // right-anchored -> left-anchored
      panel.classList.add('gcm-dragging');
      if (grip.setPointerCapture) {{ grip.setPointerCapture(ev.pointerId); }}
      ev.preventDefault();
    }});

    grip.addEventListener('pointermove', function (ev) {{
      if (!dragging) {{ return; }}
      var w = wrap.getBoundingClientRect();
      place(ev.clientX - w.left - dx, ev.clientY - w.top - dy);
      // The map pans on pointer drags of its own; without this a drag that
      // wanders off the header would pan the sky underneath the panel.
      ev.preventDefault();
      ev.stopPropagation();
    }});

    function end(ev) {{
      if (!dragging) {{ return; }}
      dragging = false;
      panel.classList.remove('gcm-dragging');
      if (grip.releasePointerCapture && ev.pointerId !== undefined) {{
        try {{ grip.releasePointerCapture(ev.pointerId); }} catch (e) {{}}
      }}
    }}
    grip.addEventListener('pointerup', end);
    grip.addEventListener('pointercancel', end);

    // A panel parked near the right edge would be left off-screen by a
    // narrowing window, with no way to reach it.
    window.addEventListener('resize', function () {{
      if (panel.style.left) {{
        place(parseFloat(panel.style.left) || 0,
              parseFloat(panel.style.top) || 0);
      }}
    }});

    // Clicks inside the panel are for its own controls, never for the map.
    panel.addEventListener('pointerdown', function (ev) {{ ev.stopPropagation(); }});
    panel.addEventListener('wheel', function (ev) {{ ev.stopPropagation(); }},
                           {{ passive: true }});
  }}());

  // ------------------------------------------------------ tile selection
  // One selection, reachable from two directions and shown in both: click a
  // number in the Execution section and its footprint lights up on the map;
  // click a footprint on the map and its number lights up in the section.
  // Before this the association only ran one way, so a reader who found a tile
  // on the map had no way to learn which observation it was.
  //
  // Highlighting is done by CLASS on the static <g data-obs>, not by rewriting
  // colors: the layer toggles own the colors, and a selection that set them
  // directly would fight the toggles and win, leaving a tile lit after its
  // layer was switched off.
  var selected = '';
  var execBox = document.getElementById('gcm-sky-exec');

  function tileByNumber(n) {{
    for (var i = 0; i < TILES.length; i++) {{
      if (String(TILES[i].n) === String(n)) {{ return TILES[i]; }}
    }}
    return null;
  }}

  function applyTile() {{
    if (svg) {{
      var groups = svg.querySelectorAll('g[data-obs]');
      for (var i = 0; i < groups.length; i++) {{
        var mine = selected && groups[i].getAttribute('data-obs') === selected;
        groups[i].classList.toggle('gcm-tile-hi', !!mine);
        // Dim the rest rather than hiding them: on a 139-tile mosaic the point
        // of picking one is to see WHERE it sits, which needs its neighbors.
        groups[i].classList.toggle('gcm-tile-dim', !!selected && !mine);
      }}
    }}
    // The other end of the association.
    var nums = document.querySelectorAll('.gcm-sky-stat a[data-obs]');
    for (var j = 0; j < nums.length; j++) {{
      nums[j].classList.toggle('gcm-num-hi',
        !!selected && nums[j].getAttribute('data-obs') === selected);
    }}
    if (L && L.pick) {{
      L.pick.removeAll();
      var t = selected ? tileByNumber(selected) : null;
      if (t && FP) {{
        (FP.byNumber[selected] || []).forEach(function (poly) {{
          L.pick.add(A.polygon(poly));
        }});
      }}
    }}
  }}

  // Selecting from the MAP must not move the map: the reader is already
  // looking at the tile they clicked, and recentring under the cursor is
  // disorienting.  Only the Execution section's numbers navigate.
  function selectTile(n) {{
    var t = tileByNumber(n);
    if (!t) {{ return; }}
    selected = (String(n) === selected) ? '' : String(n);
    applyTile();
    if (selected && execBox && !execBox.open) {{
      // A number highlighted inside a folded section is a highlight nobody
      // sees; opening it is what makes the map->number direction visible.
      execBox.open = true;
    }}
    var lit = selected
      ? document.querySelector('.gcm-sky-stat a[data-obs="' +
                               CSS.escape(selected) + '"]')
      : null;
    if (lit && lit.scrollIntoView) {{
      lit.scrollIntoView({{ block: 'nearest', inline: 'nearest' }});
    }}
  }}

  function gotoTile(n) {{
    var t = tileByNumber(n);
    if (!t) {{ return; }}
    selected = String(n);
    applyTile();
    if (aladin && t.ra !== null && t.dec !== null) {{
      aladin.gotoRaDec(t.ra, t.dec);
    }} else if (svg && t.ra !== null) {{
      // Static map: center the viewBox on the tile's own drawn bbox, which is
      // in SVG user units -- the sky coordinates cannot be used directly here.
      var g = svg.querySelector('g[data-obs="' + CSS.escape(selected) + '"]');
      if (g && g.getBBox) {{
        var b = g.getBBox();
        var pad = Math.max(b.width, b.height) * 6;
        vb = [b.x + b.width / 2 - (b.width + pad) / 2,
              b.y + b.height / 2 - (b.height + pad) / 2,
              b.width + pad, b.height + pad];
        setVB();
      }}
    }}
  }}

  // Number -> map.  Every entry is `data-goto` now; none of them is an href,
  // so preventDefault is about the anchor having no destination rather than
  // about suppressing a navigation.
  document.querySelectorAll('.gcm-sky-stat a[data-goto]').forEach(function (a) {{
    a.addEventListener('click', function (ev) {{
      ev.preventDefault();
      gotoTile(a.getAttribute('data-goto'));
    }});
  }});

  // Screen-space point-in-polygon and area, for hit-testing the interactive
  // view's footprints.  Projecting to the screen and testing there keeps this
  // correct under any projection and any rotation of the sky.
{jsgeom_js}

  // A `click` is dispatched after a pointer DRAG as well as after a tap, so
  // both maps pan and then deliver a click.  Without this a pan that ended
  // over empty sky cleared the selection, and a short pan that stayed inside
  // one footprint TOGGLED that footprint off -- the feature undoing itself on
  // the commonest gesture there is.
  //
  // Distance from the pointerdown decides, rather than the static map's own
  // `moved` flag: the interactive view pans inside Aladin, where that flag
  // does not exist, and one rule covering both views is one rule to keep true.
  var DRAG_SLOP_PX = {drag_slop_px};
  function dragDetector(el) {{
    var from = null;
    el.addEventListener('pointerdown', function (ev) {{
      from = [ev.clientX, ev.clientY];
    }});
    return function (ev) {{
      if (!from) {{ return false; }}
      var dx = ev.clientX - from[0], dy = ev.clientY - from[1];
      return (dx * dx + dy * dy) > DRAG_SLOP_PX * DRAG_SLOP_PX;
    }};
  }}

  // Map -> number, static view.  `click` rather than `pointerdown`: the map
  // pans on pointer drags, and a drag that happens to start over a footprint
  // is a pan, not a selection.  A click that lands on empty sky clears the
  // selection, which is how you get back to seeing all of them.
  if (svg) {{
    var svgWasDragged = dragDetector(svg);
    svg.addEventListener('click', function (ev) {{
      if (svgWasDragged(ev)) {{ return; }}          // a pan, not a selection
      var g = ev.target && ev.target.closest
            ? ev.target.closest('g[data-obs]') : null;
      if (g) {{
        selectTile(g.getAttribute('data-obs'));
      }} else if (selected) {{
        selected = '';
        applyTile();
      }}
    }});
  }}

  // ---------------------------------------------------------------- static
  // Pan and zoom by rewriting the viewBox.  Everything scales together, which
  // keeps the angular scale bar truthful; the HUD text and the compass are
  // counter-scaled below so they stay a constant size on screen.
  var HOME = [0, 0, VIEW[0], VIEW[1]];
  // Roman's tiles lie outside the JWST bounding box that sets the home
  // view, so enabling that layer has to be followed by zooming out far
  // enough to reach it.
  var ZOOM_OUT_MAX = {zoom_out_max};
  var vb = HOME.slice();
  var armed = false;                 // wheel zooms only after a click on the map
  var BARS = [[600, '10′'], [300, '5′'], [120, '2′'], [60, '1′'],
              [30, '30″'], [10, '10″'], [5, '5″'], [2, '2″'], [1, '1″']];

  function drawHUD() {{
    var hud = document.getElementById('gcm-sky-hud');
    var line = document.getElementById('gcm-sky-barline');
    var lab = document.getElementById('gcm-sky-barlab');
    var compass = document.getElementById('gcm-sky-compass');
    if (!hud || !line || !lab) {{ return; }}
    var k = vb[2] / HOME[2];                       // user units per screen unit
    var pick = BARS[BARS.length - 1];
    for (var i = 0; i < BARS.length; i++) {{
      if (UNITS_PER_DEG * BARS[i][0] / 3600.0 < vb[2] * 0.32) {{ pick = BARS[i]; break; }}
    }}
    var len = UNITS_PER_DEG * pick[0] / 3600.0;
    var x0 = vb[0] + vb[2] * 0.035;
    var y0 = vb[1] + vb[3] * 0.955;
    line.setAttribute('d', 'M' + x0 + ' ' + y0 + ' h' + len);
    lab.setAttribute('x', x0);
    lab.setAttribute('y', y0 - 7 * k);
    lab.setAttribute('font-size', 11 * k);
    lab.textContent = pick[1];
    if (compass) {{
      compass.setAttribute('transform',
        'translate(' + (vb[0] + vb[2] * 0.03) + ',' + (vb[1] + vb[3] * 0.02) +
        ') scale(' + k + ')');
    }}
    var labels = svg ? svg.querySelectorAll('.gcm-grid-lab') : [];
    for (var j = 0; j < labels.length; j++) {{
      labels[j].setAttribute('font-size', 10 * k);
    }}
  }}

  function setVB() {{
    if (!svg) {{ return; }}
    svg.setAttribute('viewBox', vb.join(' '));
    drawHUD();
  }}

  function viewScale() {{
    // preserveAspectRatio="meet" letterboxes, so the on-screen scale is the
    // smaller of the two ratios -- using the wrong one makes cursor-anchored
    // zoom drift away from the pointer.
    var r = svg.getBoundingClientRect();
    return Math.min(r.width / vb[2], r.height / vb[3]);
  }}

  function toUser(ev) {{
    var r = svg.getBoundingClientRect();
    var s = viewScale();
    return [vb[0] + (ev.clientX - r.left - (r.width - vb[2] * s) / 2) / s,
            vb[1] + (ev.clientY - r.top - (r.height - vb[3] * s) / 2) / s];
  }}

  if (svg) {{
    svg.addEventListener('pointerdown', function (ev) {{
      armed = true;
      var start = toUser(ev);
      svg.setPointerCapture(ev.pointerId);
      svg.classList.add('gcm-dragging');
      function move(e2) {{
        var now = toUser(e2);
        vb[0] -= now[0] - start[0];
        vb[1] -= now[1] - start[1];
        setVB();
      }}
      function up() {{
        svg.removeEventListener('pointermove', move);
        svg.removeEventListener('pointerup', up);
        svg.classList.remove('gcm-dragging');
      }}
      svg.addEventListener('pointermove', move);
      svg.addEventListener('pointerup', up);
    }});
    svg.addEventListener('mouseleave', function () {{ armed = false; }});
    svg.addEventListener('wheel', function (ev) {{
      // Only after the map has been clicked: a page-long report that eats the
      // scroll wheel whenever the cursor crosses a figure is worse than a map
      // that needs one click first.
      if (!armed) {{ return; }}
      ev.preventDefault();
      var at = toUser(ev);
      var f = ev.deltaY > 0 ? 1.15 : 1 / 1.15;
      var w = Math.min(Math.max(vb[2] * f, HOME[2] / 60), HOME[2] * ZOOM_OUT_MAX);
      var h = w * HOME[3] / HOME[2];
      vb[0] = at[0] - (at[0] - vb[0]) * (w / vb[2]);
      vb[1] = at[1] - (at[1] - vb[1]) * (h / vb[3]);
      vb[2] = w;
      vb[3] = h;
      setVB();
    }}, {{ passive: false }});
    drawHUD();
  }}

  if (resetBtn) {{
    resetBtn.addEventListener('click', function () {{
      vb = HOME.slice();
      setVB();
    }});
  }}

  // ----------------------------------------------------------- interactive
  function describe(e) {{
    // aladin.js throws a bare string ('WebGL2 not supported by your browser'),
    // so e.message is undefined for the most likely real failure.
    if (!e) {{ return 'unknown error'; }}
    return (typeof e === 'string') ? e : (e.message || String(e));
  }}

  function restore() {{
    // Put the map back and take Aladin's container away.  Called from BOTH
    // failure paths: a synchronous throw inside start() -- `A` undefined, or
    // `A.init` not a thenable because the script was truncated -- happens while
    // evaluating `A.init.then` and so escapes past the inner handler to the
    // outer one, which used to report a fetch failure over a black box.
    if (aladinDiv) {{ aladinDiv.classList.add('gcm-sky-off'); }}
    if (svg) {{ svg.classList.remove('gcm-sky-off'); }}
  }}

  function fail(what) {{
    // The map stays up, so this is a note beside it, not an overlay across it:
    // the reader keeps a working footprint map either way.
    if (note) {{
      note.textContent = 'Sky imagery could not be loaded (' + what +
        '). The footprint map above is unaffected.';
    }}
    loading = false;
    if (loadBtn) {{ loadBtn.disabled = false; loadBtn.textContent = 'retry'; }}
  }}

  var aladin = null;          // the live view, once there is one
  var wanted = null;          // a background asked for before it existed
  var loading = false;

  function loadInteractive() {{
    if (aladin || loading) {{ return; }}
    loading = true;
    if (loadBtn) {{
      loadBtn.disabled = true;
      loadBtn.textContent = 'loading…';
    }}
    if (note) {{ note.textContent = ''; }}
    var s = document.createElement('script');
    s.src = ALADIN_SRC;
    s.onerror = function () {{ fail('the viewer could not be loaded'); }};
    s.onload = function () {{
      fetch(DATA_URL).then(function (r) {{
        if (!r.ok) {{ throw new Error('http ' + r.status); }}
        return r.json();
      }}).then(function (fp) {{
        // Roman is context and every one of its layers is off by default, so a
        // failure to load it must not stop the JWST view from rendering.
        // Both context files are fetched together; either failing leaves its
        // own layers empty and neither can stop the JWST view rendering.
        return Promise.all([
          fetch(ROMAN_URL).then(function (r) {{ return r.ok ? r.json() : {{}}; }})
            .catch(function () {{ return {{}}; }}),
          fetch(RGPS_URL).then(function (r) {{ return r.ok ? r.json() : {{}}; }})
            .catch(function () {{ return {{}}; }})
        ]).then(function (ctx) {{
          ROMAN = ctx[0] || {{}};
          RGPS = ctx[1] || {{}};
          return fp;
        }});
      }}).then(start).catch(function (e) {{
        restore();
        fail(describe(e));
      }});
    }};
    document.body.appendChild(s);
  }}

  if (loadBtn) {{ loadBtn.addEventListener('click', loadInteractive); }}

  // Background buttons are live from the start.  They used to be disabled until
  // the interactive view existed, which meant the row a reader sees first was a
  // row of dead controls -- and the thing they select is exactly the reason to
  // load that view, so asking for one is a perfectly good way to ask for it.
  // The NIRCam treasury layer rides ON TOP of whichever background is
  // selected, rather than being one of the choices: it and the MIRI background
  // are different sky (the parallel sits ~7.5' from its prime), so the useful
  // view is both at once.  `A.HiPS(url)` is the same constructor the
  // URL-specified backgrounds already use.
  var NIRCAM_HIPS = {nircam_hips_json};
  var NIRCAM_LAYER = 'treasury-nircam';
  var nircamOn = true;

  function applyNircamHips() {{
    if (!aladin) {{ return; }}
    // Wrapped: an Aladin build without overlay-image support would otherwise
    // throw here and take the rest of the panel's wiring down with it.  The
    // background, the footprints and the tile picker do not depend on this.
    try {{
      if (nircamOn) {{
        aladin.setOverlayImageLayer(A.HiPS(NIRCAM_HIPS), NIRCAM_LAYER);
      }} else {{
        aladin.removeImageLayer(NIRCAM_LAYER);
      }}
    }} catch (e) {{
      if (note) {{
        note.textContent = 'NIRCam imagery layer unavailable (' + e + ')';
      }}
    }}
  }}

  var nircamBtn = document.getElementById('lyr-nircam-hips');
  if (nircamBtn) {{
    nircamBtn.addEventListener('click', function () {{
      nircamOn = !nircamOn;
      nircamBtn.classList.toggle('on', nircamOn);
      if (!aladin) {{ loadInteractive(); return; }}
      applyNircamHips();
    }});
  }}

  function applySurvey(target) {{
    if (!aladin) {{
      wanted = target;
      loadInteractive();
      return;
    }}
    aladin.setImageSurvey(target.indexOf('http') === 0 ? A.HiPS(target) : target);
    // Changing the BASE can clear the overlay stack, so put NIRCam back on top
    // -- otherwise picking 2MASS silently loses the survey's own data.
    applyNircamHips();
  }}

  document.querySelectorAll('#gcm-sky-ui button.survey').forEach(function (b) {{
    b.addEventListener('click', function () {{
      document.querySelectorAll('#gcm-sky-ui button.survey')
        .forEach(function (o) {{ o.classList.remove('on'); }});
      b.classList.add('on');
      applySurvey(b.dataset.survey);
    }});
  }});

  function start(fp) {{
    // Aladin measures its container at init, so it has to be visible first --
    // initializing into a display:none div yields a 0x0 canvas.  The map stays
    // up underneath and is hidden only once there is a working view to replace
    // it with, so no failure between here and there can empty the panel.
    if (aladinDiv) {{ aladinDiv.classList.remove('gcm-sky-off'); }}
    // One frame between revealing the container and building into it, so the
    // reveal has been through layout and the container reports its real height.
    // Without this Aladin measured zero and produced a 1px-tall canvas.
    return new Promise(function (resolve) {{
      requestAnimationFrame(function () {{ resolve(); }});
    }}).then(function () {{ return A.init; }}).then(function () {{
      // Open on whichever background was asked for, so a click on '2MASS' that
      // triggered this load arrives as 2MASS rather than as the default.
      aladin = A.aladin('#gcm-aladin', {{
        survey: wanted || {json.dumps(SURVEYS[0][1])},
        target: '0 0', fov: 1.6, cooFrame: 'galactic',
        {aladin_controls_js()}
      }});
      if (wanted && wanted.indexOf('http') === 0) {{
        // A HiPS given by URL has to be built, not named.
        aladin.setImageSurvey(A.HiPS(wanted));
      }}
      wanted = null;
      applyNircamHips();          // on by default, in front of the background
      if (svg) {{ svg.classList.add('gcm-sky-off'); }}
      // Hiding the map changes nothing about the container's box, but Aladin
      // caches its size, so nudge it to re-measure once the panel is settled.
      requestAnimationFrame(function () {{
        window.dispatchEvent(new Event('resize'));
      }});
      if (loadBtn) {{
        loadBtn.textContent = 'interactive view loaded';
        loadBtn.disabled = true;
      }}
      // Pan/zoom belongs to Aladin now; the static map's reset does nothing.
      if (resetBtn) {{ resetBtn.disabled = true; }}

      function layer(name, color, width) {{
        var ov = A.graphicOverlay({{ color: color, lineWidth: width || 1.2,
                                     name: name }});
        aladin.addOverlay(ov);
        return ov;
      }}

      L = {{
        nircam: layer('JWST NIRCam (planned)', C.nircam, 1.1),
        miri: layer('JWST MIRI parallel (planned)', C.miri, 1.1),
        observed: layer('JWST executed', C.observed, 2.0),
        scheduled: layer('JWST scheduled', C.scheduled, 1.4),
        skipped: layer('JWST skipped', C.skipped, 1.8),
        spring: layer('Roman GBTDS', C.spring, 1.2),
        'rgps-tds': layer('RGPS time domain', C['rgps-tds'], 1.2),
        aces: layer('ACES coverage', C.aces, 1.6),
        // Drawn last so it sits above the layer it duplicates.
        pick: layer('selected tile', '#ffffff', 2.6)
      }};

      function remember(p) {{
        var key = String(p.number || '');
        if (!key) {{ return; }}
        FP.byNumber[key] = (p.nircam || []).concat(p.miri || []);
      }}
      (fp.planned || []).forEach(function (p) {{
        remember(p);
        // Same three-way split the static map makes, and by the same rule: an
        // unrecognized or absent status falls through to the plain planned
        // layers, so a footprint file built before statuses existed draws
        // exactly as it used to.
        var st = String(p.status || '').trim().toLowerCase();
        var target = (st === 'scheduled') ? 'scheduled'
                   : (st === 'skipped') ? 'skipped' : null;
        if (target) {{
          (p.nircam || []).forEach(function (poly) {{ L[target].add(A.polygon(poly)); }});
          (p.miri || []).forEach(function (poly) {{ L[target].add(A.polygon(poly)); }});
          return;
        }}
        (p.nircam || []).forEach(function (poly) {{ L.nircam.add(A.polygon(poly)); }});
        (p.miri || []).forEach(function (poly) {{ L.miri.add(A.polygon(poly)); }});
      }});
      (fp.observed || []).forEach(function (p) {{
        remember(p);
        (p.nircam || []).forEach(function (poly) {{ L.observed.add(A.polygon(poly)); }});
        (p.miri || []).forEach(function (poly) {{ L.observed.add(A.polygon(poly)); }});
      }});
      // A tile chosen BEFORE the interactive view loaded stays chosen after it.
      if (selected) {{ applyTile(); }}

      // Map -> number, interactive view.  Aladin's own object-hover events are
      // not relied on: which of them a given v3 build exposes varies, and the
      // footprints are plain polygons rather than catalog sources.  Instead
      // the tile outlines are projected with world2pix and the click point is
      // tested against them -- a few hundred vertices for one click.
      //
      // The smallest matching tile wins.  Where a NIRCam footprint overlaps a
      // neighbor, picking the first match would always return the same one.
      if (aladinDiv) {{
        var aladinWasDragged = dragDetector(aladinDiv);
        aladinDiv.addEventListener('click', function (ev) {{
          if (aladinWasDragged(ev)) {{ return; }}   // a pan, not a selection
          if (!aladin || !aladin.world2pix) {{ return; }}
          var box = aladinDiv.getBoundingClientRect();
          var px = ev.clientX - box.left, py = ev.clientY - box.top;
          var best = null, bestArea = Infinity;
          Object.keys(FP.byNumber).forEach(function (num) {{
            FP.byNumber[num].forEach(function (poly) {{
              var pts = [], k;
              for (k = 0; k < poly.length; k++) {{
                var q = aladin.world2pix(poly[k][0], poly[k][1]);
                if (!q) {{ return; }}
                pts.push(q);
              }}
              if (!inPoly(px, py, pts)) {{ return; }}
              var area = polyArea(pts);
              if (area < bestArea) {{ bestArea = area; best = num; }}
            }});
          }});
          if (best) {{
            selectTile(best);
          }} else if (selected) {{
            selected = '';
            applyTile();
          }}
        }});
      }}
      Object.keys(ROMAN.tiles || {{}}).forEach(function (name) {{
        var t = ROMAN.tiles[name];
        (t.spring || []).forEach(function (poly) {{ L.spring.add(A.polygon(poly)); }});
      }});
      Object.keys(RGPS_KEYS).forEach(function (lid) {{
        var regions = ((RGPS.components || {{}})[RGPS_KEYS[lid]]) || [];
        regions.forEach(function (rg) {{
          if (rg && rg.poly) {{ L[lid].add(A.polygon(rg.poly)); }}
        }});
      }});
      (fp.aces || []).forEach(function (poly) {{
        L.aces.add(A.polygon(poly));
      }});

      applyLayers();

    }}).catch(function (e) {{
      restore();
      fail(describe(e));
    }});
  }}
}})();
</script>"""
