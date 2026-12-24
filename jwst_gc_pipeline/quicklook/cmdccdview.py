"""The JWST x Roman CMD/CCD explorer page: 2' Galactic cells, three diagrams.

Same design as ``cmdview`` (the F212N - F480M explorer): every number is
computed by ``build_cmd_ccd_explorer.py`` and shipped as hexmaps, so hovering
a cell is a redraw, not a re-bin.  What differs:

* **Cells, not pointings.**  The sky is cut into a regular 2' grid in Galactic
  (l, b).  The mouse position is turned into (l, b) and floored onto the
  grid: no polygon hit-testing, and every cell is the same size, so two cells'
  diagrams compare like for like.
* **Three diagrams on one page.**  A menu picks one; ``c`` cycles to the next
  (``C`` back) while the mouse stays on a cell, which is the point: the same
  2' of sky seen in all three projections without moving.  Each diagram's
  hexmaps are a separate JSON, fetched when first shown and prefetched after
  the first draw, because the server does not compress JSON.

ICRS -> Galactic in the browser uses ``ICRS_TO_GALACTIC`` below; the test
suite checks it against astropy, so the page and the builder put a star in
the same cell.
"""
import html
import json

from ..aladin_controls import ALADIN_CONTROLS
from ..aladin_loader import aladin_fallback_chain_html
from .cmdview import BASE_SURVEY, CSS as _BASE_CSS, HIPS_LAYERS

DATA_FILE = 'cmd_ccd_explorer_data.json'
PAGE_FILE = 'cmd_ccd_explorer.html'

#: The background the page opens on: Roman program 1054 F184 (grayscale,
#: order 12), the band every diagram takes from Roman.  ``BASE_SURVEY`` (VVV)
#: stays underneath it as the fallback if this layer cannot be loaded.
BACKGROUND_HIPS = ('https://starformation.astro.ufl.edu/avm_images/'
                   'Roman_GC_F184_hips/', 'Roman F184')

#: Rotation from ICRS unit vectors to Galactic, taken from astropy's
#: ``Galactic`` frame (the image of each ICRS axis), not the Hipparcos table:
#: the two differ by ~22 mas, and the builder bins with astropy.
ICRS_TO_GALACTIC = (
    (-0.0548756577125916, -0.8734370519556159, -0.4838350736167155),
    (0.4941094371927268, -0.4448297212232952, 0.7469821839866676),
    (-0.8676661375596576, -0.1980763372730005, 0.4559838136873016),
)

CSS = _BASE_CSS + """
select { background:#21262d; color:var(--fg); border:1px solid var(--border);
         border-radius:5px; padding:4px 6px; font-size:.82rem; width:100%; }
kbd { background:#21262d; border:1px solid var(--border); border-radius:3px;
      padding:0 4px; font-size:.75rem; }
label.tog { font-size:.78rem; color:var(--muted); display:inline-flex;
            gap:4px; align-items:center; }
dl.prov { font-size:.75rem; color:var(--muted); margin:0; }
dl.prov dt { color:var(--fg); margin-top:6px; }
dl.prov dd { margin:0 0 0 10px; }
"""


def _fmt_int(n):
    return f'{int(n):,}'


def render(data, data_href=DATA_FILE,
           title='JWST × Roman color-magnitude and color-color explorer'):
    """The page.  ``data`` is the index JSON; only its summary is rendered here."""
    diags = data['diagrams']
    match = data.get('match', {})
    chance = match.get('chance', {})
    kept = match.get('n_kept', 0) or 0
    chance_pct = (100.0 * chance.get('n_gated', 0) / kept) if kept else float('nan')
    options = '\n'.join(
        f"<option value='{html.escape(d['id'])}'>{html.escape(d['label'])}</option>"
        for d in diags)
    notes = '\n'.join(
        f"<dt>{html.escape(d['label'])}</dt><dd>{html.escape(d['note'])} "
        f"{_fmt_int(d['n'])} stars in the plotted range.</dd>" for d in diags)
    ab = data.get('inputs', {}).get('roman_ab_minus_vega', {})
    red = data.get('reddening', {})
    return f"""<!doctype html>
<html lang=en>
<head>
<meta charset=utf-8>
<meta name=viewport content='width=device-width,initial-scale=1'>
<title>{html.escape(title)}</title>
<style>{CSS}</style>
</head>
<body>
<div id=wrap>
  <div id=sky></div>
  <div id=side>
    <h1>JWST &times; Roman by {data['cell_arcmin']:g}&prime; Galactic cell</h1>
    <p class=sub>Hover the sky to see that {data['cell_arcmin']:g}&prime;&times;{data['cell_arcmin']:g}&prime;
      cell in <b>viridis</b> over the whole footprint in <b>gray</b>. Click to pin
      a cell. Press <kbd>c</kbd> to cycle the diagram (<kbd>C</kbd> goes back)
      without moving the mouse.</p>
    <select id=diagram aria-label='Diagram'>
{options}
    </select>
    <canvas id=cmd width=760 height=820 style='margin-top:8px'></canvas>
    <p id=cmdlabel class=muted>loading&hellip;</p>
    <div class=bar>
      <button id=unpin>clear selection</button>
      <button id=fitsky>zoom to data</button>
      <label class=tog><input type=checkbox id=redvec checked> reddening vector</label>
    </div>

    <h2>Selections</h2>
    <dl class=prov>
{notes}
    </dl>

    <h2>Provenance</h2>
    <dl class=prov>
      <dt>JWST</dt><dd>jwst1pass v1 joint catalog of GO 10678 (F212N, F480M; Vega),
        primary rows. Positions are tied per tile to Roman F213.</dd>
      <dt>Roman</dt><dd>rst1pass band-merged catalog of program 1054 (mosaic_v2), F184
        and F213, AB converted to Vega with the CRDS offsets
        (F184 &minus;{ab.get('F184', float('nan')):.3f}, F213 &minus;{ab.get('F213', float('nan')):.3f};
        pre-launch synthetic values).</dd>
      <dt>Match</dt><dd>Mutual nearest neighbor within {match.get('radius_mas', float('nan')):g} mas,
        JWST F212N to Roman F213, kept when F213 &minus; F212N is within
        {match.get('dmag_gate', float('nan')):g} mag of its median
        ({match.get('f213_minus_f212n_vega_median', float('nan')):+.3f}, Vega):
        {_fmt_int(kept)} pairs. Moving Roman {chance.get('shift_arcsec', float('nan')):g}&Prime;
        and matching again gives {_fmt_int(chance.get('n_gated', 0))} gated pairs, so about
        {chance_pct:.1f}% of the pairs are chance matches.</dd>
      <dt>Reddening vector</dt><dd>{html.escape(str(red.get('law', '')))}:
        A(F184)/A(F212N) = {red.get('A_F184/A_F212N', float('nan')):.3f},
        A(F480M)/A(F212N) = {red.get('A_F480M/A_F212N', float('nan')):.3f}, at the
        pivot wavelengths.</dd>
      <dt>Background</dt><dd>Roman F184, the program 1054 level-3 mosaic. The JWST
        treasury NIRCam (F212N/F480M) and MIRI (F770W) layers are in Aladin's
        layer list, switched off; they cover every cell and would hide it.</dd>
      <dt>Built</dt><dd>{html.escape(str(data.get('built', '')))};
        {len(data.get('cells', []))} cells with at least {data.get('min_stars', 0)} stars
        in the first diagram.</dd>
    </dl>
    <div class=warn><b>Quicklook, not a release.</b> jwst1pass v1 is staged for
      release and not yet public; the Roman F213 absolute scale is uncertain by
      about 0.1 mag (rst1pass README). Positions are at each survey's own epoch,
      with no proper-motion correction between them.</div>
    <p class=muted id=status>loading&hellip;</p>
  </div>
</div>
{aladin_fallback_chain_html()}
<script>
const DATA_URL = {json.dumps(data_href)};
const HIPS = {json.dumps([{'id': i, 'url': u, 'name': n} for i, u, n in HIPS_LAYERS])};
const BASE_SURVEY = {json.dumps(BASE_SURVEY)};
const BACKGROUND = {json.dumps({'url': BACKGROUND_HIPS[0], 'name': BACKGROUND_HIPS[1]})};
const ALADIN_CONTROLS = {json.dumps(ALADIN_CONTROLS)};
const ICRS_TO_GAL = {json.dumps(ICRS_TO_GALACTIC)};
{_SCRIPT}
</script>
</body>
</html>
"""


_SCRIPT = r"""
var statusEl = document.getElementById('status');
var cmdEl = document.getElementById('cmd');
var labelEl = document.getElementById('cmdlabel');
var selEl = document.getElementById('diagram');
var redEl = document.getElementById('redvec');
var DATA = null, aladin = null, cellsByKey = {}, hovered = null, pinned = null;
var hiOv = null, current = 0, loaded = {}, loading = {};

var VIRIDIS = [[68,1,84],[72,40,120],[62,74,137],[49,104,142],[38,130,142],
               [31,158,137],[53,183,121],[109,205,89],[180,222,44],[253,231,37]];
function ramp(t) {
  t = Math.max(0, Math.min(1, t));
  var x = t * (VIRIDIS.length - 1), i = Math.floor(x), f = x - i;
  var a = VIRIDIS[i], b = VIRIDIS[Math.min(i + 1, VIRIDIS.length - 1)];
  return 'rgb(' + Math.round(a[0] + f * (b[0] - a[0])) + ',' +
                  Math.round(a[1] + f * (b[1] - a[1])) + ',' +
                  Math.round(a[2] + f * (b[2] - a[2])) + ')';
}
function grey(t) {
  var v = Math.round(45 + 175 * Math.max(0, Math.min(1, t)));
  return 'rgb(' + v + ',' + v + ',' + v + ')';
}
function level(count, max) { return max <= 1 ? 1 : Math.log(count) / Math.log(max); }
var HILITE = '#f0b429';

// ---- geometry -------------------------------------------------------------------
function icrsToGal(ra, dec) {
  var a = ra * Math.PI / 180, d = dec * Math.PI / 180, R = ICRS_TO_GAL;
  var v = [Math.cos(d) * Math.cos(a), Math.cos(d) * Math.sin(a), Math.sin(d)];
  var g = [0, 1, 2].map(function (k) { return R[k][0]*v[0] + R[k][1]*v[1] + R[k][2]*v[2]; });
  var l = Math.atan2(g[1], g[0]) * 180 / Math.PI;      // already in (-180, 180]
  var b = Math.asin(Math.max(-1, Math.min(1, g[2]))) * 180 / Math.PI;
  return [l, b];
}
function cellKeyAt(l, b) {
  var s = DATA.cell_deg;
  return Math.floor(l / s) + ',' + Math.floor(b / s);
}

var PAD = {l: 62, r: 12, t: 12, b: 46};
function plotBox() {
  return {x: PAD.l, y: PAD.t, w: cmdEl.width - PAD.l - PAD.r, h: cmdEl.height - PAD.t - PAD.b};
}
function diag() { return DATA.diagrams[current]; }
// Normalized (u, v) -> canvas.  v = 0 is the extent's y0.  A magnitude axis is
// drawn with y0 (bright) at the top; a color axis with y0 at the bottom.
function toPix(u, v) {
  var b = plotBox(), inv = diag().invert_y;
  return [b.x + u * b.w, inv ? b.y + v * b.h : b.y + (1 - v) * b.h];
}
function hexPath(ctx, cx, cy, rx, ry) {
  ctx.beginPath();
  for (var k = 0; k < 6; k++) {
    var a = Math.PI / 180 * (60 * k - 90);
    var x = cx + rx * Math.cos(a), y = cy + ry * Math.sin(a);
    if (k === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  }
  ctx.closePath();
}
function drawHexes(ctx, grid, flat, max, colour) {
  var R = grid.radius, b = plotBox(), rx = R * b.w * 1.08, ry = R * b.h * 1.08;
  for (var i = 0; i < flat.length; i += 3) {
    var q = flat[i], r = flat[i + 1], c = flat[i + 2];
    var p = toPix(R * Math.sqrt(3) * (q + r / 2), R * 1.5 * r);
    ctx.fillStyle = colour(level(c, max));
    hexPath(ctx, p[0], p[1], rx, ry);
    ctx.fill();
  }
}
function niceStep(span, n) {
  var raw = span / n, p = Math.pow(10, Math.floor(Math.log10(raw))), m = raw / p;
  return (m < 1.5 ? 1 : m < 3 ? 2 : m < 7 ? 5 : 10) * p;
}
function drawAxes(ctx, d) {
  var e = d.extent, b = plotBox();
  ctx.strokeStyle = '#30363d'; ctx.fillStyle = '#8b949e';
  ctx.lineWidth = 1; ctx.font = '12px system-ui, sans-serif';
  ctx.strokeRect(b.x, b.y, b.w, b.h);
  var sx = niceStep(e[1] - e[0], 5), sy = niceStep(e[3] - e[2], 6), t, p;
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (t = Math.ceil(e[0] / sx) * sx; t <= e[1] + 1e-9; t += sx) {
    p = toPix((t - e[0]) / (e[1] - e[0]), 0);
    ctx.beginPath(); ctx.moveTo(p[0], b.y + b.h); ctx.lineTo(p[0], b.y + b.h + 5); ctx.stroke();
    ctx.fillText(t.toFixed(sx < 1 ? 1 : 0), p[0], b.y + b.h + 8);
  }
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (t = Math.ceil(e[2] / sy) * sy; t <= e[3] + 1e-9; t += sy) {
    p = toPix(0, (t - e[2]) / (e[3] - e[2]));
    ctx.beginPath(); ctx.moveTo(b.x - 5, p[1]); ctx.lineTo(b.x, p[1]); ctx.stroke();
    ctx.fillText(t.toFixed(sy < 1 ? 1 : 0), b.x - 8, p[1]);
  }
  ctx.fillStyle = '#e6edf3'; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
  ctx.fillText(d.x, b.x + b.w / 2, cmdEl.height - 6);
  ctx.save(); ctx.translate(14, b.y + b.h / 2); ctx.rotate(-Math.PI / 2);
  ctx.textBaseline = 'top'; ctx.fillText(d.y, 0, 0); ctx.restore();
}
// Reddening vector for A(F212N) = AMAG mag, from a corner where it does not
// sit on the main sequence of a GC field: blue side, faint end for a CMD.
var AMAG = 2;
function drawRedVec(ctx, d) {
  if (!redEl.checked || !d.redvec) return;
  var e = d.extent, dx = d.redvec[0] * AMAG, dy = d.redvec[1] * AMAG;
  var u0 = 0.06, v0 = d.invert_y ? 0.70 : 0.62;
  var x0 = e[0] + u0 * (e[1] - e[0]), y0 = e[2] + v0 * (e[3] - e[2]);
  var a = toPix(u0, v0);
  var c = toPix((x0 + dx - e[0]) / (e[1] - e[0]), (y0 + dy - e[2]) / (e[3] - e[2]));
  ctx.strokeStyle = '#ff7b72'; ctx.fillStyle = '#ff7b72'; ctx.lineWidth = 2;
  ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(c[0], c[1]); ctx.stroke();
  var ang = Math.atan2(c[1] - a[1], c[0] - a[0]);
  ctx.beginPath(); ctx.moveTo(c[0], c[1]);
  ctx.lineTo(c[0] - 9 * Math.cos(ang - 0.4), c[1] - 9 * Math.sin(ang - 0.4));
  ctx.lineTo(c[0] - 9 * Math.cos(ang + 0.4), c[1] - 9 * Math.sin(ang + 0.4));
  ctx.closePath(); ctx.fill();
  ctx.font = '11px system-ui, sans-serif'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText('A(F212N) = ' + AMAG + ' mag', a[0], a[1] + 6);
}

function cellName(c) {
  var s = DATA.cell_deg * 60;
  return 'l = ' + (c.l >= 0 ? '+' : '') + c.l.toFixed(3) + '°, b = ' +
         (c.b >= 0 ? '+' : '') + c.b.toFixed(3) + '° (' + s + '′ cell)';
}

function draw() {
  var d = diag(), ctx = cmdEl.getContext('2d'), m = loaded[d.id];
  ctx.clearRect(0, 0, cmdEl.width, cmdEl.height);
  var cell = hovered || pinned;
  if (!m) {
    drawAxes(ctx, d);
    labelEl.textContent = 'loading ' + d.label + '…';
    return;
  }
  drawHexes(ctx, m.grid, m.all.h, m.all.m, grey);
  var cm = cell ? m.cells[cell.k] : null;
  if (cm) drawHexes(ctx, m.grid, cm.h, cm.m, ramp);
  drawAxes(ctx, d);
  drawRedVec(ctx, d);
  if (cell) {
    var n = (cell.n && cell.n[d.id]) || 0;
    labelEl.textContent = cellName(cell) + ' — ' + n.toLocaleString() +
      ' stars in this diagram' + (n ? '' : ' (none pass its selection here)') +
      (pinned && pinned.k === cell.k ? ' — pinned' : '');
  } else {
    labelEl.textContent = 'Whole footprint: ' + m.all.n.toLocaleString() + ' stars in ' +
      DATA.cells.length + ' cells. Hover the sky to pick a cell.';
  }
  highlight(cell);
}

function load(i) {
  var d = DATA.diagrams[i];
  if (loaded[d.id] || loading[d.id]) return loading[d.id] || Promise.resolve();
  loading[d.id] = fetch(d.file).then(function (r) {
    if (!r.ok) throw new Error(r.status + ' ' + r.statusText);
    return r.json();
  }).then(function (j) { loaded[d.id] = j; if (i === current) draw(); })
    .catch(function (err) { statusEl.textContent = 'could not load ' + d.file + ': ' + err; });
  return loading[d.id];
}

function choose(i) {
  current = (i + DATA.diagrams.length) % DATA.diagrams.length;
  selEl.value = DATA.diagrams[current].id;
  draw();
  load(current);
}

function highlight(cell) {
  if (!hiOv) return;
  if (typeof hiOv.removeAll === 'function') { hiOv.removeAll(); }
  else {
    if (typeof aladin.removeOverlay === 'function') aladin.removeOverlay(hiOv);
    hiOv = A.graphicOverlay({color: HILITE, lineWidth: 3, name: 'Selected cell'});
    aladin.addOverlay(hiOv);
  }
  if (cell) hiOv.add(A.polygon(cell.poly));
}

function cellAtPixel(px, py) {
  var w;
  try { w = aladin.pix2world(px, py, 'icrs'); } catch (e) { return null; }
  if (!w || !isFinite(w[0]) || !isFinite(w[1])) return null;
  var g = icrsToGal(w[0], w[1]);
  return cellsByKey[cellKeyAt(g[0], g[1])] || null;
}

function setBackground() {
  // An A.HiPS object, not a bare URL: the bare form works in some Aladin Lite
  // v3 builds and silently does nothing in others (jwst_gc_aladin.html, setBase).
  // If it throws, the VVV survey the viewer was created with stays up.
  try {
    var h = (typeof A.HiPS === 'function')
      ? A.HiPS(BACKGROUND.url, {name: BACKGROUND.name, imgFormat: 'png'})
      : A.imageHiPS(BACKGROUND.url, {name: BACKGROUND.name});
    aladin.setBaseImageLayer(h);
  } catch (err) {
    console.warn(BACKGROUND.name + ' background failed (' + err + '); keeping ' + BASE_SURVEY);
  }
}

function boot() {
  DATA.cells.forEach(function (c) { cellsByKey[c.k] = c; });
  choose(0);
  // Prefetch the other diagrams once the first is up, so `c` is instant.
  load(0).then(function () { for (var i = 1; i < DATA.diagrams.length; i++) load(i); });
  A.init.then(function () {
    aladin = A.aladin('#sky', Object.assign({}, ALADIN_CONTROLS, {
      survey: BASE_SURVEY, target: '0 0', fov: DATA.fov || 1.2, cooFrame: 'galactic'}));
    setBackground();
    HIPS.forEach(function (L) {
      var h = (typeof A.HiPS === 'function') ? A.HiPS(L.url, {name: L.name, imgFormat: 'png'})
                                             : A.imageHiPS(L.url, {name: L.name});
      aladin.setOverlayImageLayer(h, L.id);
      // Off at load: each covers the whole footprint and would hide the Roman
      // background.  The layer list's Show button puts the opacity back to 1.
      h.setOpacity(0);
    });
    var gridOv = A.graphicOverlay({color: '#58a6ff', lineWidth: 0.6, opacity: 0.45,
                                   name: DATA.cell_arcmin + '′ cells'});
    aladin.addOverlay(gridOv);
    DATA.cells.forEach(function (c) { gridOv.add(A.polygon(c.poly)); });
    hiOv = A.graphicOverlay({color: HILITE, lineWidth: 3, name: 'Selected cell'});
    aladin.addOverlay(hiOv);
    highlight(hovered || pinned);
    if (DATA.centre) { aladin.gotoRaDec(DATA.centre[0], DATA.centre[1]); }
    if (DATA.fov) { aladin.setFoV(DATA.fov); }
    var sky = document.getElementById('sky');
    sky.addEventListener('mousemove', function (ev) {
      var box = sky.getBoundingClientRect();
      var c = cellAtPixel(ev.clientX - box.left, ev.clientY - box.top);
      if (c !== hovered) { hovered = c; draw(); }
    });
    sky.addEventListener('mouseleave', function () { hovered = null; draw(); });
    sky.addEventListener('click', function (ev) {
      var box = sky.getBoundingClientRect();
      var c = cellAtPixel(ev.clientX - box.left, ev.clientY - box.top);
      if (c) { pinned = (pinned && pinned.k === c.k) ? null : c; draw(); }
    });
    statusEl.textContent = DATA.cells.length + ' cells drawn.';
  }).catch(function (err) {
    statusEl.textContent = 'Aladin Lite failed to initialize: ' + err +
      ' -- the diagrams still work.';
  });
}

selEl.addEventListener('change', function () {
  for (var i = 0; i < DATA.diagrams.length; i++)
    if (DATA.diagrams[i].id === selEl.value) { choose(i); break; }
});
redEl.addEventListener('change', function () { draw(); });
document.getElementById('unpin').addEventListener('click', function () { pinned = null; draw(); });
document.getElementById('fitsky').addEventListener('click', function () {
  if (aladin && DATA.centre) { aladin.gotoRaDec(DATA.centre[0], DATA.centre[1]);
                               aladin.setFoV(DATA.fov || 1.2); }
});
// `c` cycles the diagram.  Capture phase on window, so the sky viewer does not
// see the key first; skipped while typing in a text field (Aladin's own
// target box), and with a modifier, so copy (Ctrl/Cmd-C) still works.
window.addEventListener('keydown', function (ev) {
  if (!DATA || ev.ctrlKey || ev.metaKey || ev.altKey) return;
  var t = ev.target, tag = t && t.tagName;
  if (tag === 'INPUT' && t.type !== 'checkbox' || tag === 'TEXTAREA' || (t && t.isContentEditable)) return;
  if (ev.key === 'c' || ev.key === 'C') {
    ev.preventDefault(); ev.stopPropagation();
    choose(current + (ev.key === 'C' ? -1 : 1));
  } else if (ev.key === 'Escape' && pinned) {
    pinned = null; draw();
  }
}, true);

fetch(DATA_URL).then(function (r) {
  if (!r.ok) throw new Error(r.status + ' ' + r.statusText);
  return r.json();
}).then(function (d) { DATA = d; boot(); }).catch(function (err) {
  statusEl.textContent = 'could not load ' + DATA_URL + ': ' + err +
    (location.protocol === 'file:'
      ? ' -- this page has to be served over http, not opened from disk.' : '');
});
"""
