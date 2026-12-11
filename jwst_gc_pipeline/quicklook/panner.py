"""A page that pans slowly across the Treasury mosaic at full resolution.

The sky viewer answers "what is at this position"; this one answers "what does
the survey look like", which is a different question and is not served by a
viewer you have to drive. It walks the tiles that have imagery, at the HiPS's
own pixel scale, so the detail on screen is the detail in the data rather than
a zoomed-out summary of it.

The tour visits only pointings the coadd actually contains -- a tile that has
been observed but not yet rendered would pan the viewer across blank sky and
look like a fault. The builder takes that list from the per-field layers the
coadd was built from, not from the observing schedule.
"""
import json

from ..aladin_controls import ALADIN_CONTROLS
from ..aladin_loader import aladin_fallback_chain_html

HIPS_BASE = 'https://starformation.astro.ufl.edu/avm_images/'

#: The layer this page exists to show, and the one Adam made the default
#: everywhere else: fixed cuts, so a given surface brightness is the same
#: colour in every field.  A per-field stretch would make the pan read as
#: brightness steps at every tile edge.
SURVEY_URL = HIPS_BASE + 'jwst_gc_treasury_vminmax_satfill_hips/'

#: The products the page can switch between, in menu order; the first is the
#: default.  Each one gets its own tour, because the products do not cover the
#: same sky: MIRI is a parallel that lands several arcminutes from the NIRCam
#: pointing it rode along with, the stars-subtracted layers exist only for the
#: tiles whose catalogs are finished, and the three-colour composite exists
#: only where MIRI and NIRCam overlap.  Panning a MIRI layer along the NIRCam
#: tour would show blank sky most of the way.
#:
#: ``layers`` names the per-field layer family the coadd is built from (the
#: part between ``GCTreasury_oNNN_`` and ``_hips``); the builder reads the
#: tour's pointings from it.  ``centre`` picks the footprint the stop sits at.
#: ``coverage`` marks a product that has no per-field layers of its own: its
#: stops come from ``layers`` and are kept only where the served HiPS has a
#: tile.  ``overlap`` names a second served HiPS that must also have a tile at
#: a stop: the composite's MIRI parallels mostly sit off the NIRCam pointings,
#: and there the composite is its red channel alone.  ``note`` replaces the
#: caption's first sentence when the product is chosen.
PRODUCTS = (
    {'key': 'nircam', 'label': 'NIRCam, fixed cuts',
     'hips': 'jwst_gc_treasury_vminmax_satfill_hips',
     'layers': 'RGB_480-mean-212_vminmax', 'centre': 'nircam',
     'note': 'NIRCam <b>F212N + F480M</b>, one set of cuts for every field'},
    {'key': 'nircam-field', 'label': 'NIRCam, per-field stretch',
     'hips': 'jwst_gc_treasury_hips',
     'layers': 'RGB_480-mean-212', 'centre': 'nircam',
     'note': 'NIRCam <b>F212N + F480M</b>, each field on its own percentiles'},
    {'key': 'nircam-log', 'label': 'NIRCam, log stretch',
     'hips': 'jwst_gc_treasury_log_hips',
     'layers': 'RGB_480-mean-212_log', 'centre': 'nircam',
     'note': 'NIRCam <b>F212N + F480M</b>, log stretch'},
    {'key': 'nircam-starless', 'label': 'NIRCam, stars subtracted',
     'hips': 'jwst_gc_treasury_residual_vminmax_hips',
     'layers': 'RGB_480-mean-212_residual_vminmax', 'centre': 'nircam',
     'note': 'NIRCam <b>F212N + F480M</b> with the fitted stars subtracted, '
             'fixed cuts'},
    {'key': 'nircam-starless-log', 'label': 'NIRCam, stars subtracted (log)',
     'hips': 'jwst_gc_treasury_residual_log_hips',
     'layers': 'RGB_480-mean-212_residual_log', 'centre': 'nircam',
     'note': 'NIRCam <b>F212N + F480M</b> with the fitted stars subtracted, '
             'log stretch'},
    {'key': 'nircam-aces', 'label': 'NIRCam + ACES 3 mm',
     'hips': 'GCTreasury_radio_ACES_hips',
     'layers': 'RGB_480-mean-212_vminmax', 'centre': 'nircam',
     'coverage': True,
     'note': 'NIRCam <b>F212N + F480M</b> diffuse emission with the '
             '<b>ACES</b> 3 mm continuum'},
    {'key': 'miri', 'label': 'MIRI F770W',
     'hips': 'jwst_gc_treasury_miri_hips',
     'layers': 'MIRI_F770W', 'centre': 'miri',
     'note': 'MIRI <b>F770W</b> parallels'},
    {'key': 'miri-bgmatch', 'label': 'MIRI F770W, background-matched',
     'hips': 'jwst_gc_treasury_miri_bgmatch_hips',
     'layers': 'MIRI_F770W_bgmatch', 'centre': 'miri',
     'note': 'MIRI <b>F770W</b> parallels, backgrounds matched across fields'},
    {'key': 'miri-starless', 'label': 'MIRI F770W, stars subtracted',
     'hips': 'jwst_gc_treasury_miri_residual_hips',
     'layers': 'MIRI_F770W_residual', 'centre': 'miri',
     'note': 'MIRI <b>F770W</b> with the fitted stars subtracted'},
    {'key': 'rgb', 'label': 'MIRI + NIRCam (F770W / F480M / F212N)',
     'hips': 'gctreasury_mosaic_RGB_770-480-212_hips',
     'layers': 'MIRI_F770W', 'centre': 'miri', 'coverage': True,
     'overlap': 'jwst_gc_treasury_vminmax_satfill_hips',
     'note':'R = MIRI <b>F770W</b>, G = <b>F480M</b>, B = <b>F212N</b>, '
             'where MIRI and NIRCam overlap'},
    {'key': 'roman', 'label': 'Roman first look',
     'hips': 'Roman_FirstLook_GalacticCenter_hips',
     'layers': 'RGB_480-mean-212_vminmax', 'centre': 'nircam',
     'coverage': True,
     'note': 'tile pointings over the NASA <b>Roman</b> first-look color '
             'image (not JWST data)'},
)

#: Degrees across the viewport.  The HiPS is order 14, so its pixels are about
#: 0.019", and 0.008 deg (~29") is a little under 1:1 on a 1500 px window --
#: full zoom without magnifying past the data.
DEFAULT_FOV = 0.008

#: The HiPS order DEFAULT_FOV is chosen for.  MIRI and the three-colour
#: composite are order 12, pixels four times coarser, and the same fov would
#: magnify them fourfold -- interpolation passed off as detail.
DEFAULT_ORDER = 14

#: Arcseconds per second of wall clock.  At 2"/s a NIRCam tile (~2.2') takes
#: about a minute to cross, and the whole survey a little over half an hour.
DEFAULT_RATE = 2.0

PAGE_FILE = 'slow_panner.html'
DATA_FILE = 'slow_panner_tour.json'


def fov_for_order(order, fov=DEFAULT_FOV):
    """The fov that shows a HiPS of ``order`` at the scale ``fov`` shows an
    order-DEFAULT_ORDER one: each order down doubles the pixel size."""
    return fov * 2 ** (DEFAULT_ORDER - int(order))

CSS = """
:root { --bg:#05070c; --fg:#e6edf3; --muted:#8b949e; --accent:#58a6ff; }
* { box-sizing:border-box; }
html, body { margin:0; height:100%; background:var(--bg); color:var(--fg);
  font:14px/1.5 -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }
#sky { position:absolute; inset:0; }
.bar { position:absolute; left:0; right:0; bottom:0; z-index:5;
  display:flex; gap:.75rem; align-items:center; flex-wrap:wrap;
  padding:.6rem .9rem; background:rgba(5,7,12,.82);
  border-top:1px solid #1f2937; backdrop-filter:blur(3px); }
.bar button, .bar select { background:#0d1117; color:var(--fg);
  border:1px solid #30363d; border-radius:6px; padding:.3rem .7rem;
  font:inherit; cursor:pointer; }
.bar button:hover, .bar select:hover { border-color:var(--accent); }
.where { color:var(--muted); margin-left:auto; text-align:right;
  font-variant-numeric:tabular-nums; }
.where b { color:var(--fg); }
.pick { display:flex; align-items:center; gap:.35rem; color:var(--muted); }
/* display:flex outranks the user agent's [hidden] rule. */
.pick[hidden] { display:none; }
/* The caption used to be a banner across the top of the viewer, where it sat
   over Aladin's own fullscreen button and coordinate readout -- both of which
   live in the top corners and cannot be moved.  It rides the control bar
   instead, on its own row so it never crowds the buttons. */
.note { flex:1 0 100%; color:var(--muted); font-size:.92em; }
.note a { color:var(--accent); }
.note b { color:var(--fg); }
@media (max-width:640px) { .where { margin-left:0; text-align:left; } }
"""

_SCRIPT = r"""
// TOUR is the product on screen -- its survey, fov, rate and stops -- and
// PRODUCTS every product in the tour file, TOUR among them.
var TOUR = null, PRODUCTS = [], aladin = null, playing = true, rate = 1.0;
var leg = 0, along = 0, last = null, here = null;

function esc(text) {
  return String(text).replace(/&/g, '&amp;').replace(/</g, '&lt;')
                     .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

function fmt(deg, isRa) {
  var v = isRa ? deg / 15 : Math.abs(deg);
  var a = Math.floor(v), b = Math.floor((v - a) * 60), c = ((v - a) * 60 - b) * 60;
  var sign = (!isRa && deg < 0) ? '-' : '';
  return sign + a + (isRa ? 'h' : '°') + (b < 10 ? '0' : '') + b +
         (isRa ? 'm' : "'") + (c < 10 ? '0' : '') + c.toFixed(1) + (isRa ? 's' : '"');
}

// Great-circle interpolation. Linear interpolation in RA/Dec would run visibly
// faster in RA near the pole and, more to the point here, would not hold the
// constant on-sky rate the page promises: at dec -29 a degree of RA is 0.87
// degrees of sky.
function unit(ra, dec) {
  var r = ra * Math.PI / 180, d = dec * Math.PI / 180;
  return [Math.cos(d) * Math.cos(r), Math.cos(d) * Math.sin(r), Math.sin(d)];
}

function fromUnit(v) {
  var ra = Math.atan2(v[1], v[0]) * 180 / Math.PI;
  if (ra < 0) { ra += 360; }
  return [ra, Math.asin(Math.max(-1, Math.min(1, v[2]))) * 180 / Math.PI];
}

function slerp(a, b, t) {
  var u = unit(a[0], a[1]), w = unit(b[0], b[1]);
  var dot = Math.max(-1, Math.min(1, u[0] * w[0] + u[1] * w[1] + u[2] * w[2]));
  var ang = Math.acos(dot);
  if (ang < 1e-9) { return a.slice(); }
  var s = Math.sin(ang);
  var k1 = Math.sin((1 - t) * ang) / s, k2 = Math.sin(t * ang) / s;
  return fromUnit([k1 * u[0] + k2 * w[0], k1 * u[1] + k2 * w[1],
                   k1 * u[2] + k2 * w[2]]);
}

function sep(a, b) {
  var u = unit(a[0], a[1]), w = unit(b[0], b[1]);
  var dot = Math.max(-1, Math.min(1, u[0] * w[0] + u[1] * w[1] + u[2] * w[2]));
  return Math.acos(dot) * 180 / Math.PI * 3600;        // arcsec
}

// The tour is ordered by position on the sky, which is the right order to pan
// in and the wrong one to pick from: the menu is sorted by field so a reader
// looking for o127 finds it where they expect.  The VALUE stays the tour index,
// so selecting a field is the same operation the skip button performs.
function fillFields() {
  var box = document.getElementById('field');
  var order = [];
  for (var i = 0; i < TOUR.stops.length; i++) { order.push(i); }
  order.sort(function (a, b) {
    var x = TOUR.stops[a], y = TOUR.stops[b];
    return String(x.id) < String(y.id) ? -1 : (String(x.id) > String(y.id) ? 1 : 0);
  });
  var html = '';
  for (var k = 0; k < order.length; k++) {
    var s = TOUR.stops[order[k]];
    var name = (s.label && s.label !== s.id) ? s.label + ' \u00b7 ' + s.id
                                             : (s.label || s.id);
    html += '<option value="' + order[k] + '">' + esc(name) + '</option>';
  }
  box.innerHTML = html;
}

function setPlaying(on) {
  playing = on;
  document.getElementById('play').textContent = playing ? '\u23f8 Pause'
                                                        : '\u25b6 Play';
}

function showWhere(stop, ra, dec) {
  here = [ra, dec];
  document.getElementById('where').innerHTML =
    fmt(ra, true) + ' ' + fmt(dec, false);
  var box = document.getElementById('field');
  // Not while the menu is open: rewriting `value` under a reader who is
  // choosing moves the highlight out from under them.
  if (box && box !== document.activeElement) {
    box.value = String(TOUR.stops.indexOf(stop));
  }
}

function goToStop(i) {
  leg = i;
  along = 0;
  var s = TOUR.stops[i];
  if (aladin) { aladin.gotoRaDec(s.ra, s.dec); }
  showWhere(s, s.ra, s.dec);
  // The leg out of a cut stop is crossed instantly rather than panned, so
  // playing on would slide the view off the field that was just asked for
  // within a frame or two.  Hold there; the play button says so.
  if (s.jump) { setPlaying(false); }
}

function legPoints(i) {
  var pts = TOUR.stops;
  return [pts[i % pts.length], pts[(i + 1) % pts.length]];
}

function step(now) {
  requestAnimationFrame(step);
  if (!aladin || !TOUR) { return; }
  if (last === null) { last = now; }
  var dt = Math.min(0.25, (now - last) / 1000);       // clamp: a backgrounded
  last = now;                                          // tab must not jump
  if (!playing) { return; }

  var ends = legPoints(leg);
  // A leg the builder marked as a cut is crossed instantly: the survey is not
  // one contiguous block, and panning the gap in real time is minutes of empty
  // sky rather than a view of the data.
  // Bounded: an all-cut tour would spin here forever inside
  // requestAnimationFrame and freeze the tab with nothing in the console. The
  // builder refuses to write one, and this is the second line of defense for a
  // hand-edited tour file.
  for (var guard = 0; ends[0].jump && guard < TOUR.stops.length; guard++) {
    leg = (leg + 1) % TOUR.stops.length;
    along = 0;
    ends = legPoints(leg);
  }
  if (ends[0].jump) { return; }
  var span = sep([ends[0].ra, ends[0].dec], [ends[1].ra, ends[1].dec]);
  if (span < 1e-6) { leg = (leg + 1) % TOUR.stops.length; along = 0; return; }
  along += (TOUR.rate * rate * dt) / span;
  while (along >= 1) {
    along -= 1;
    leg = (leg + 1) % TOUR.stops.length;
    ends = legPoints(leg);
    for (var g2 = 0; ends[0].jump && g2 < TOUR.stops.length; g2++) {
      leg = (leg + 1) % TOUR.stops.length;
      along = 0;
      ends = legPoints(leg);
    }
    if (ends[0].jump) { return; }
    span = sep([ends[0].ra, ends[0].dec], [ends[1].ra, ends[1].dec]);
    if (span < 1e-6) { along = 0; break; }
  }
  var p = slerp([ends[0].ra, ends[0].dec], [ends[1].ra, ends[1].dec], along);
  aladin.gotoRaDec(p[0], p[1]);
  showWhere(along < 0.5 ? ends[0] : ends[1], p[0], p[1]);
}

// A tour file written before the product menu existed is one product: the
// file itself.  The page and the tour are deployed separately, so either can
// be the newer of the two for a while.
function productsOf(d) {
  if (d.products && d.products.length) { return d.products; }
  return [{key: 'nircam', label: 'NIRCam', survey: d.survey, fov: d.fov,
           rate: d.rate, stops: d.stops}];
}

function findProduct(key) {
  for (var i = 0; i < PRODUCTS.length; i++) {
    if (PRODUCTS[i].key === key) { return PRODUCTS[i]; }
  }
  return null;
}

// ?product=miri opens on that product, and choosing one rewrites the address
// to match, so a view can be linked and survives a reload.
function wantedProduct() {
  if (typeof location === 'undefined') { return null; }
  return new URLSearchParams(location.search).get('product');
}

function remember(key) {
  if (typeof location === 'undefined' || typeof history === 'undefined' ||
      !history.replaceState) { return; }
  var params = new URLSearchParams(location.search);
  params.set('product', key);
  history.replaceState(null, '', location.pathname + '?' + params.toString() +
                                 location.hash);
}

function fillProducts() {
  var box = document.getElementById('product');
  var html = '';
  for (var i = 0; i < PRODUCTS.length; i++) {
    html += '<option value="' + esc(PRODUCTS[i].key) + '">' +
            esc(PRODUCTS[i].label) + '</option>';
  }
  box.innerHTML = html;
  box.value = TOUR.key;
  // One product leaves nothing to choose between.
  document.getElementById('productpick').hidden = PRODUCTS.length < 2;
}

// A layer given by URL has to be built, not named: a bare URL string is taken
// as a survey id by some builds of Aladin Lite v3 and does nothing.
function makeHiPS(p) {
  var opts = {name: p.label, imgFormat: 'png'};
  return (typeof A.HiPS === 'function') ? A.HiPS(p.survey, opts)
                                        : A.imageHiPS(p.survey, opts);
}

function stopIds(t) {
  return t.stops.map(function (s) { return s.id; }).join(' ');
}

function nearestStop(pos) {
  if (!pos) { return 0; }
  var best = 0, bestSep = Infinity;
  for (var i = 0; i < TOUR.stops.length; i++) {
    var d = sep(pos, [TOUR.stops[i].ra, TOUR.stops[i].dec]);
    if (d < bestSep) { bestSep = d; best = i; }
  }
  return best;
}

function setProduct(key) {
  var next = findProduct(key);
  if (!next || next === TOUR) { return; }
  var prev = TOUR;
  TOUR = next;
  fillFields();
  document.getElementById('what').innerHTML = next.note || esc(next.label);
  remember(key);
  if (aladin) {
    try {
      var layer = makeHiPS(next);
      if (aladin.setBaseImageLayer) { aladin.setBaseImageLayer(layer); }
      else { aladin.setImageSurvey(layer); }
      aladin.setFoV(next.fov);
    } catch (err) {
      // Back to the product that was showing, so the menu, the field list,
      // the caption and the address still describe the layer on screen.
      TOUR = prev;
      fillFields();
      document.getElementById('what').innerHTML = prev.note || esc(prev.label);
      document.getElementById('product').value = prev.key;
      remember(prev.key);
      document.getElementById('where').textContent =
        next.label + ' failed to load: ' + err;
      return;
    }
  }
  // The NIRCam stretches are built from the same tiles, so their tours are
  // the same tour and the pan carries on from where it is.  Any other product
  // covers different sky; the pan moves to its tile nearest the current view
  // instead of back to the start of its tour.
  if (prev && stopIds(prev) === stopIds(next)) {
    var box = document.getElementById('field');
    box.value = String(along < 0.5 ? leg : (leg + 1) % TOUR.stops.length);
    return;
  }
  goToStop(nearestStop(here));
}

function boot() {
  fillProducts();
  fillFields();
  A.init.then(function () {
    // Every Aladin control on (jwst_gc_pipeline.aladin_controls), as on the
    // other viewers; each is one toolbar icon until opened.
    aladin = A.aladin('#sky', Object.assign({}, ALADIN_CONTROLS, {
      survey: TOUR.survey, fov: TOUR.fov,
      target: TOUR.stops[0].ra + ' ' + TOUR.stops[0].dec, cooFrame: 'icrs'}));
    requestAnimationFrame(step);
  }).catch(function (err) {
    document.getElementById('where').textContent =
      'Aladin Lite failed to load: ' + err;
  });
}

document.getElementById('play').addEventListener('click', function () {
  setPlaying(!playing);
});
document.getElementById('field').addEventListener('change', function () {
  goToStop(parseInt(this.value, 10));
});
document.getElementById('rate').addEventListener('change', function () {
  rate = parseFloat(this.value);
});
document.getElementById('skip').addEventListener('click', function () {
  leg = (leg + 1) % TOUR.stops.length; along = 0;
});
document.getElementById('product').addEventListener('change', function () {
  setProduct(this.value);
});

fetch(DATA_URL, {cache: 'no-cache'})
  .then(function (r) { if (!r.ok) { throw new Error('HTTP ' + r.status); }
                       return r.json(); })
  .then(function (d) {
    PRODUCTS = productsOf(d);
    TOUR = findProduct(wantedProduct()) || PRODUCTS[0];
    if (TOUR.key !== PRODUCTS[0].key) {
      document.getElementById('what').innerHTML = TOUR.note || esc(TOUR.label);
    }
    boot();
  })
  .catch(function (err) {
    document.getElementById('where').textContent =
      'could not load the tour: ' + err;
  });
"""


def render_page(data_url=DATA_FILE):
    """The page itself.  The tour is fetched rather than inlined so a rebuilt
    tour does not require rewriting the HTML."""
    return f"""<!doctype html>
<html lang=en><head><meta charset=utf-8>
<meta name=viewport content="width=device-width,initial-scale=1">
<title>JWST Galactic Center — slow panner</title>
<style>{CSS}</style>
</head><body>
<div id=sky></div>
<div class=bar>
  <button id=play>&#9208; Pause</button>
  <button id=skip>&#9197; Next tile</button>
  <label class=pick for=product id=productpick>product
    <select id=product title="switch product"></select></label>
  <label class=pick for=field>field
    <select id=field title="jump to a field"></select></label>
  <select id=rate title="pan rate">
    <option value="0.5">0.5&times;</option>
    <option value="1" selected>1&times;</option>
    <option value="2">2&times;</option>
    <option value="4">4&times;</option>
  </select>
  <span class=where id=where>loading the tour&hellip;</span>
  <span class=note>Program 10678: <span id=what>{PRODUCTS[0]['note']}</span>,
    at full resolution, drifting across the tiles that have imagery.
    <a href="index.html">back to the release</a></span>
</div>
{aladin_fallback_chain_html()}
<script>
const DATA_URL = {json.dumps(data_url)};
const ALADIN_CONTROLS = {json.dumps(ALADIN_CONTROLS)};
{_SCRIPT}
</script>
</body></html>
"""
