// ============================================================================
// VortexLab UI: parameter panel, run loop, field / chart rendering, exports
// ============================================================================
(function () {
'use strict';
const $ = (id) => document.getElementById(id);
const MODELS = { axi: Core.AxiModel, xyz: Core.Model3D };
const MAX_STORE_BYTES = 300e6;   // memory budget for saved frames
const COMPUTE_BUDGET_MS = 28;    // compute time per animation frame
const RENDER_EVERY_MS = 70;      // redraw interval while running

const state = {
  kind: 'axi',
  params: { axi: presetParams('axi', 'tornado'), xyz: presetParams('xyz', 'tornado3') },
  model: null, running: false,
  frames: [], tapEff: 0, nextOut: 0, series: [], nextTs: 0,
  live: true, shown: 0, lockRange: null, lastRender: 0, stepsWindow: [], frameCache: null,
  view: { axi: { field: 'v', ts: 'vmax', prof: 'rwind', contour: 'psi' }, xyz: { field: 'zeta', ts: 'sfcmax', prof: 'az', contour: 'w' } },
};

// ---------------------------------------------------------------------------
// Formatting helpers
// ---------------------------------------------------------------------------
function fmtNum(v) {
  if (v === 0 || !isFinite(v)) return String(v === 0 ? 0 : v);
  const a = Math.abs(v);
  if (a >= 1e5 || a < 1e-3) return v.toExponential(2).replace('e+', 'e');
  if (a >= 100) return v.toFixed(0);
  if (a >= 10) return v.toFixed(1);
  if (a >= 1) return v.toFixed(2);
  return v.toPrecision(2);
}
function fmtTime(s) {
  s = Math.max(0, s);
  const h = Math.floor(s / 3600), m = Math.floor((s % 3600) / 60), sec = Math.floor(s % 60);
  return h > 0 ? `${h} h ${String(m).padStart(2, '0')} min` : m > 0 ? `${m} min ${String(sec).padStart(2, '0')} s` : `${(s).toFixed(1)} s`;
}
function fmtBytes(b) { return b > 1e9 ? (b / 1e9).toFixed(2) + ' GB' : b > 1e6 ? (b / 1e6).toFixed(1) + ' MB' : (b / 1e3).toFixed(0) + ' kB'; }
function niceTicks(lo, hi, n) {
  if (!(hi > lo)) { hi = lo + 1; }
  const span = hi - lo, step0 = span / Math.max(1, n);
  const mag = Math.pow(10, Math.floor(Math.log10(step0)));
  const err = step0 / mag;
  const step = (err >= 7.5 ? 10 : err >= 3.5 ? 5 : err >= 1.5 ? 2 : 1) * mag;
  const ticks = []; for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) ticks.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return ticks;
}
function tickLabel(v, step) {
  const d = Math.max(0, -Math.floor(Math.log10(step || 1) + 1e-9));
  if (Math.abs(v) >= 1e5 || (Math.abs(v) < 1e-3 && v !== 0)) return v.toExponential(1).replace('e+', 'e');
  return v.toFixed(Math.min(d, 6));
}

// ---------------------------------------------------------------------------
// Colormaps (256-entry LUTs)
// ---------------------------------------------------------------------------
const CMAPS = {
  div: ['#cce3fd', '#84b9f3', '#338ced', '#1b64be', '#0f3a6e', '#383838', '#7a1c1d', '#c8302f', '#eb6263', '#f5a3a3', '#fde0dd'],
  divw: ['#0e3d7e', '#1b64be', '#338ced', '#84b9f3', '#cce3fd', '#efefef', '#fde0dd', '#f5a3a3', '#eb6263', '#c8302f', '#7f1416'],
  seq: ['#16191e', '#0f3a6e', '#1757ac', '#257de0', '#519ced', '#9dc8f7', '#e6f1fe'],
  viridis: ['#440154', '#482878', '#3e4989', '#31688e', '#26828e', '#1f9e89', '#35b779', '#6ece58', '#b5de2b', '#fde725'],
  magma: ['#000004', '#1c1044', '#4f127b', '#812581', '#b5367a', '#e55064', '#fb8761', '#fec287', '#fcfdbf'],
  turbo: ['#30123b', '#4662d7', '#36aaf9', '#1ae4b6', '#72fe5e', '#c8ef34', '#faba39', '#f66b19', '#ca2a04', '#7a0403'],
  gray: ['#000000', '#ffffff'],
};
const LUT = {};
function hex2rgb(h) { const n = parseInt(h.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; }
for (const [k, stops] of Object.entries(CMAPS)) {
  const rgb = stops.map(hex2rgb), lut = new Uint8ClampedArray(256 * 3);
  for (let q = 0; q < 256; q++) {
    const x = q / 255 * (rgb.length - 1), i = Math.min(rgb.length - 2, Math.floor(x)), f = x - i;
    for (let c = 0; c < 3; c++) lut[q * 3 + c] = rgb[i][c] + (rgb[i + 1][c] - rgb[i][c]) * f;
  }
  LUT[k] = lut;
}

// ---------------------------------------------------------------------------
// Parameter panel
// ---------------------------------------------------------------------------
function sliderToVal(it, x) {
  if (it.type === 'steps') return it.values[Number(x)];
  return it.type === 'log' ? it.min * Math.pow(it.max / it.min, x / 1000) : Number(x);
}
function valToSlider(it, v) {
  if (it.type === 'steps') { let b = 0; it.values.forEach((s, i) => { if (Math.abs(s - v) < Math.abs(it.values[b] - v)) b = i; }); return b; }
  return it.type === 'log' ? Math.round(1000 * Math.log(v / it.min) / Math.log(it.max / it.min)) : v;
}
function roundLog(v) { const m = Math.pow(10, Math.floor(Math.log10(v)) - 1); return Math.round(v / m) * m; }

function buildPanel() {
  const panel = $('panel'), p = state.params[state.kind];
  panel.innerHTML = '';
  for (const g of SCHEMA[state.kind]) {
    const det = document.createElement('details'); det.className = 'pgroup'; det.open = true;
    const sum = document.createElement('summary'); sum.textContent = g.group; det.appendChild(sum);
    for (const it of g.items) {
      const row = document.createElement('div'); row.className = 'prm'; row.dataset.id = it.id;
      const head = document.createElement('div'); head.className = 'prm-head';
      const lab = document.createElement('label'); lab.textContent = it.label; lab.htmlFor = 'p_' + it.id;
      const out = document.createElement('output'); head.append(lab, out); row.appendChild(head);
      if (it.cm1) { const c = document.createElement('code'); c.textContent = 'CM1: ' + it.cm1; row.appendChild(c); }
      let ctl;
      if (it.type === 'select') {
        ctl = document.createElement('select');
        for (const [v, t] of it.options) { const o = document.createElement('option'); o.value = v; o.textContent = t; ctl.appendChild(o); }
        ctl.value = String(p[it.id]);
      } else {
        ctl = document.createElement('input'); ctl.type = 'range';
        if (it.type === 'log') { ctl.min = 0; ctl.max = 1000; ctl.step = 1; }
        else if (it.type === 'steps') { ctl.min = 0; ctl.max = it.values.length - 1; ctl.step = 1; }
        else { ctl.min = it.min; ctl.max = it.max; ctl.step = it.step; }
        ctl.value = valToSlider(it, p[it.id]);
      }
      ctl.id = 'p_' + it.id; row.appendChild(ctl);
      if (it.info) { const inf = document.createElement('div'); inf.className = 'prm-info'; inf.dataset.info = it.id; row.appendChild(inf); }
      const showVal = () => { out.textContent = it.type === 'select' ? '' : (it.type === 'steps' ? String(p[it.id]) : fmtNum(p[it.id])) + (it.unit ? ' ' + it.unit : ''); };
      showVal();
      ctl.addEventListener('input', () => {
        if (it.type === 'select') return;
        let v = sliderToVal(it, ctl.value); if (it.type === 'log') v = roundLog(v);
        p[it.id] = v; showVal(); refreshInfo();
        if (!it.reset) applyLive(it.id, v);
      });
      ctl.addEventListener('change', () => {
        let v = it.type === 'select' ? ctl.value : sliderToVal(it, ctl.value);
        if (it.type === 'log') v = roundLog(v);
        if (it.id === 'preset') {
          if (v === 'custom') { p.preset = 'custom'; return; }
          state.params[state.kind] = presetParams(state.kind, v); buildPanel(); resetModel(); return;
        }
        p[it.id] = v; showVal();
        if (p.preset !== 'custom') { p.preset = 'custom'; const ps = $('p_preset'); if (ps) ps.value = 'custom'; }
        if (it.reset) resetModel(); else applyLive(it.id, v);
        refreshVisibility();
      });
      det.appendChild(row);
    }
    panel.appendChild(det);
  }
  const note = document.createElement('p'); note.className = 'muted small';
  note.textContent = 'Grid, domain, initial-condition and preset changes restart the run. Everything else takes effect immediately while it runs.';
  panel.appendChild(note);
  refreshVisibility();
}
function refreshInfo() {
  const p = state.params[state.kind];
  for (const g of SCHEMA[state.kind]) for (const it of g.items) {
    if (!it.info) continue;
    const el = document.querySelector(`.prm-info[data-info="${it.id}"]`); if (!el) continue;
    const r = it.info(p); el.textContent = r.text; el.classList.toggle('warn', !!r.warn);
  }
}
function refreshVisibility() {
  refreshInfo();
  const p = state.params[state.kind];
  for (const g of SCHEMA[state.kind]) for (const it of g.items) {
    const row = document.querySelector(`.prm[data-id="${it.id}"]`);
    if (row) row.hidden = it.show ? !it.show(p) : false;
  }
}
function applyLive(id, v) {
  if (!state.model) return;
  if (id === 'tapfrq') { state.tapEff = v; state.nextOut = (state.frames.length ? state.frames[state.frames.length - 1].t : 0) + v; updateStoreInfo(); return; }
  if (id === 'timax') return;
  state.model.setParam(id, v);
  if (!state.running) { state.frameCache = null; render(true); }
}

// ---------------------------------------------------------------------------
// Model lifecycle
// ---------------------------------------------------------------------------
function resetModel() {
  hideMsg();
  const p = state.params[state.kind];
  try { state.model = new MODELS[state.kind](p); }
  catch (e) { showMsg('Could not initialize the model: ' + e.message); return; }
  state.frames = []; state.series = []; state.tapEff = p.tapfrq; state.nextOut = 0; state.nextTs = 0;
  state.live = true; state.lockRange = null; $('optLock').checked = false; state.frameCache = null;
  if (state.model.track) state.model.track.length = 0;
  saveFrame(); recordSeries();
  setupViewControls();
  render(true);
}
function frameBytes(fr) { let b = 0; for (const k in fr.fields) b += fr.fields[k].byteLength; return b; }
function saveFrame() {
  const fr = state.model.makeFrame();
  state.frames.push(fr);
  state.nextOut = fr.t + state.tapEff;
  // keep memory bounded: thin to every other frame and double the interval
  if (state.frames.length > 3 && state.frames.length * frameBytes(fr) > MAX_STORE_BYTES) {
    state.frames = state.frames.filter((f, i) => i % 2 === 0 || i === state.frames.length - 1);
    state.tapEff *= 2; state.nextOut = fr.t + state.tapEff;
    showMsg(`Memory budget reached: kept every other saved frame; output interval is now ${fmtNum(state.tapEff)} s.`, true);
  }
  updateFrameSlider(); updateStoreInfo();
  return fr;
}
function recordSeries() {
  const d = state.model.diagnostics();
  state.series.push(d);
  if (state.series.length > 6000) state.series = state.series.filter((_, i) => i % 2 === 0);
  const p = state.params[state.kind];
  state.nextTs = d.t + Math.max(p.tapfrq / 8, 1e-6);
}
function stepOnce() {
  const m = state.model;
  const timax = state.params[state.kind].timax * 60;
  m.dtLimit = Math.min(state.nextOut, timax > m.t + 1e-6 ? timax : Infinity) - m.t;
  m.step();
  if (m.blown) return false;
  if (m.t >= state.nextTs) recordSeries();
  if (m.t >= state.nextOut - 1e-9) saveFrame();
  return true;
}
function setRunning(on) {
  state.running = on; $('runBtn').textContent = on ? 'Pause' : 'Run';
  if (on) { state.live = true; $('liveBtn').classList.add('on'); }
}
function loop(now) {
  const m = state.model;
  if (state.running && m) {
    const t0 = performance.now(); let n = 0; const timax = state.params[state.kind].timax * 60;
    while (performance.now() - t0 < COMPUTE_BUDGET_MS) {
      if (!stepOnce()) { setRunning(false); render(); showMsg('The model became numerically unstable (values blew up). Try a lower CFL number, more diffusion (larger K or ν), a coarser grid, or a smaller max time step, then Reset.'); break; }
      n++;
      if (m.t >= timax - 1e-6) { setRunning(false); if (state.frames[state.frames.length - 1].t < m.t - 1e-6) saveFrame(); state.frameCache = null; render(); showMsg(`Reached the run length (timax = ${fmtTime(timax)}). Increase “Run length” and press Run to continue.`, true); break; }
    }
    state.stepsWindow.push([now, n]);
  }
  while (state.stepsWindow.length && now - state.stepsWindow[0][0] > 1000) state.stepsWindow.shift();
  if (state.running && now - state.lastRender > RENDER_EVERY_MS) { state.frameCache = null; render(); state.lastRender = now; }
  requestAnimationFrame(loop);
}

// ---------------------------------------------------------------------------
// Messages / status
// ---------------------------------------------------------------------------
function showMsg(t, info) { const el = $('msg'); el.textContent = t; el.hidden = false; el.classList.toggle('info', !!info); }
function hideMsg() { $('msg').hidden = true; }
function updateStatus() {
  const m = state.model; if (!m) return;
  const sps = state.stepsWindow.reduce((a, b) => a + b[1], 0);
  $('status').textContent = `t = ${fmtTime(m.t)}  ·  dt = ${fmtNum(m.dt)} s  ·  step ${m.nstep}` + (state.running ? `  ·  ${sps} steps/s` : '');
  // warn when the vortex core collapses to the grid scale (results there are numerical, not physical)
  const last = state.series[state.series.length - 1], warn = $('resWarn');
  const bad = m.kind === 'axi' && last && last.vmax > 5 && last.rmw * 1000 < 2.5 * m.dr;
  warn.hidden = !bad;
  if (bad) warn.textContent = `Vortex core is only ${Math.max(1, Math.round(last.rmw * 1000 / m.dr))} grid point(s) wide: values near the axis are no longer trustworthy. Raise the eddy viscosity K or use a finer grid.`;
}
function updateStoreInfo() {
  const fr = state.frames; if (!fr.length) return;
  const bytes = fr.length * frameBytes(fr[0]);
  $('storeInfo').textContent = `${fr.length} saved frame${fr.length > 1 ? 's' : ''} (every ${fmtNum(state.tapEff)} s, t = 0 … ${fmtTime(fr[fr.length - 1].t)}), ${fmtBytes(bytes)} in memory. Set the interval with “Output interval” (CM1 tapfrq).`;
  updateNc3Size();
}

// ---------------------------------------------------------------------------
// View controls
// ---------------------------------------------------------------------------
function fieldDefs() { return MODELS[state.kind].fields; }
function setupViewControls() {
  document.body.className = 'kind-' + state.kind;
  const v = state.view[state.kind];
  const fs = $('fieldSel'); fs.innerHTML = '';
  for (const [k, d] of Object.entries(fieldDefs())) fs.add(new Option(`${d.label} (${d.units})`, k));
  fs.value = v.field;
  const ts = $('tsSel'); ts.innerHTML = '';
  for (const s of MODELS[state.kind].series) ts.add(new Option(`${s.label} (${s.units})`, s.key));
  ts.value = v.ts;
  const ps = $('profSel'); ps.innerHTML = '';
  for (const [k, t] of Object.entries(profileKinds())) ps.add(new Option(t.label, k));
  ps.value = v.prof;
  const cs = $('contourSel'); cs.innerHTML = '';
  const copts = state.kind === 'axi' ? [['none', 'None'], ['psi', 'Streamlines (ψ)'], ['w', 'w'], ['zeta', 'ζ'], ['p', 'p′'], ['th', 'θ′']]
                                     : [['none', 'None'], ['w', 'w'], ['zeta', 'ζ'], ['p', 'p′'], ['th', 'θ′']];
  for (const [k, t] of copts) cs.add(new Option(t, k));
  cs.value = v.contour;
  const vc = $('varChecks'); vc.innerHTML = '';
  for (const [k, nc, long] of exportVars()) {
    const l = document.createElement('label'); const c = document.createElement('input'); c.type = 'checkbox'; c.checked = state.kind !== 'axi' || ['ucart', 'vcart', 'w', 'spd', 'zeta', 'p', 'th', 'tr'].includes(k); c.value = k;
    c.addEventListener('change', updateNc3Size);
    l.append(c, document.createTextNode(nc)); l.title = long; vc.appendChild(l);
  }
  updateProfPos();
}
function updateFrameSlider() {
  const s = $('frameSlider'); s.max = Math.max(0, state.frames.length - 1);
  if (state.live) s.value = s.max;
  updateFrameLabel();
}
function updateFrameLabel() {
  const fr = state.frames[Number($('frameSlider').value)];
  $('frameLabel').textContent = state.live ? 'showing live model state' : fr ? `saved frame ${Number($('frameSlider').value) + 1}/${state.frames.length}, t = ${fmtTime(fr.t)}` : '';
}
function currentFrame() {
  if (!state.live && state.frames.length) return state.frames[Math.min(state.frames.length - 1, Number($('frameSlider').value))];
  if (!state.frameCache) state.frameCache = state.model.makeFrame();
  return state.frameCache;
}

// ---------------------------------------------------------------------------
// Field plot
// ---------------------------------------------------------------------------
const off = document.createElement('canvas');
let fieldGeom = null;
function sizeCanvas(cv, cssH) {
  const dpr = window.devicePixelRatio || 1, w = cv.parentElement.clientWidth;
  cv.style.height = cssH + 'px';
  if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(cssH * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(cssH * dpr); }
  const ctx = cv.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h: cssH };
}
function fieldRange(f, signed) {
  let lo = Infinity, hi = -Infinity;
  for (let k = 0; k < f.length; k++) { const v = f[k]; if (v < lo) lo = v; if (v > hi) hi = v; }
  if (signed) { const a = Math.max(Math.abs(lo), Math.abs(hi)) || 1e-12; return [-a, a]; }
  if (hi - lo < 1e-9 * Math.max(1, Math.abs(lo))) { const d = 0.05 * Math.abs(lo) || 1e-6; lo -= d; hi += d; }   // constant field
  return [lo, hi];
}
// Which slice of a 3D frame is shown
function sliceInfo(fr) {
  const o = $('sliceSel').value, pos = Number($('slicePos').value) / 1000;
  if (o === 'h') { const k = Math.round(pos * (fr.nz - 1)); return { o, idx: k, label: `z = ${(fr.z[k] / 1000).toFixed(2)} km` }; }
  const n = o === 'xz' ? fr.ny : fr.nx;
  let idx = Math.round(pos * (n - 1));
  if ($('optFollow').checked) {
    const c = Core.vortexCenter(fr.fields.zeta.subarray(0, fr.nx * fr.ny), fr.nx, fr.x[1] - fr.x[0], fr.ny);
    idx = Math.round(o === 'xz' ? c.j : c.i) % n;
  }
  return { o, idx, label: `${o === 'xz' ? 'y' : 'x'} = ${((o === 'xz' ? fr.y : fr.x)[idx] / 1000).toFixed(2)} km` };
}
// 2D view of a frame: the r–z frame itself, or a slice through a 3D frame
function viewFrame(fr) {
  if (fr.kind === 'axi') return Object.assign({}, fr, { vec: ['u', 'w'], xn: 'r', yn: 'z', title: '' });
  const s = sliceInfo(fr), nx = fr.nx, ny = fr.ny, nz = fr.nz, nh = nx * ny, out = {};
  $('slicePosOut').textContent = s.label;
  if (s.o === 'h') {
    for (const k in fr.fields) out[k] = fr.fields[k].subarray(s.idx * nh, (s.idx + 1) * nh);
    return { kind: 'slice', orient: 'h', t: fr.t, nx, ny, x: fr.x, y: fr.y, fields: out, vec: ['u', 'v'], xlabel: 'x (km)', ylabel: 'y (km)', xn: 'x', yn: 'y', title: s.label };
  }
  const xz = s.o === 'xz', m = xz ? nx : ny;
  for (const k in fr.fields) {
    const f = fr.fields[k], a = new Float32Array(m * nz);
    for (let kk = 0; kk < nz; kk++) for (let q = 0; q < m; q++) a[kk * m + q] = f[kk * nh + (xz ? s.idx * nx + q : q * nx + s.idx)];
    out[k] = a;
  }
  return { kind: 'slice', orient: s.o, t: fr.t, nx: m, ny: nz, x: xz ? fr.x : fr.y, y: fr.z, fields: out, vec: [xz ? 'u' : 'v', 'w'],
    xlabel: (xz ? 'x' : 'y') + ' (km)', ylabel: 'height (km)', xn: xz ? 'x' : 'y', yn: 'z', title: s.label };
}
function drawField() {
  const fr0 = currentFrame(); if (!fr0) return;
  const fr = viewFrame(fr0);
  const defs = fieldDefs(), key = $('fieldSel').value, def = defs[key], f = fr.fields[key];
  const axi = fr.kind === 'axi', mirror = axi && $('optMirror').checked;
  const nx = fr.nx, ny = fr.ny, dxg = fr.x[1] - fr.x[0], dyg = fr.y[1] - fr.y[0];
  const xmin = mirror ? -fr.x[nx - 1] : 0, xmax = axi ? fr.x[nx - 1] : fr.x[nx - 1] + dxg / 2;
  const ymin = 0, ymax = axi ? fr.y[ny - 1] : fr.y[ny - 1] + dyg / 2;
  const aspect = (xmax - xmin) / (ymax - ymin);
  const cv = $('fieldCanvas'), W = cv.parentElement.clientWidth;
  const ml = 56, mr = 92, mt = 30, mb = 42;
  let pw = W - ml - mr, ph = pw / aspect;
  const maxH = Math.max(260, Math.min(window.innerHeight * 0.62, 720));
  if (ph > maxH) { ph = maxH; pw = ph * aspect; }
  if (ph < 160) { ph = 160; }
  const { ctx } = sizeCanvas(cv, ph + mt + mb);
  const px = ml + Math.max(0, (W - ml - mr - pw) / 2), py = mt;
  ctx.clearRect(0, 0, W, ph + mt + mb);
  // color range
  let range = fieldRange(f, def.signed);
  if ($('optLock').checked) { if (!state.lockRange || state.lockRange.key !== key) state.lockRange = { key, r: range }; range = state.lockRange.r; }
  else state.lockRange = null;
  let cm = $('cmapSel').value; if (cm === 'auto') cm = def.signed ? 'div' : 'seq';
  const lut = LUT[cm];
  // raster
  const cols = mirror ? 2 * nx - 1 : nx;
  off.width = cols; off.height = ny;
  const octx = off.getContext('2d'), img = octx.createImageData(cols, ny), d = img.data;
  const lo = range[0], sc = 255 / (range[1] - range[0]);
  for (let rr = 0; rr < ny; rr++) {
    const j = ny - 1 - rr;
    for (let c = 0; c < cols; c++) {
      const i = mirror ? Math.abs(c - (nx - 1)) : c;
      let q = Math.round((f[j * nx + i] - lo) * sc); q = q < 0 ? 0 : q > 255 ? 255 : q;
      const o = (rr * cols + c) * 4; d[o] = lut[q * 3]; d[o + 1] = lut[q * 3 + 1]; d[o + 2] = lut[q * 3 + 2]; d[o + 3] = 255;
    }
  }
  octx.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = true; ctx.imageSmoothingQuality = 'high';
  if (axi) {
    // node-centered: grid node i sits at x = i*dx; pixel centers line up with nodes
    const cw = pw / (cols - 1), chh = ph / (ny - 1);
    ctx.save(); ctx.beginPath(); ctx.rect(px, py, pw, ph); ctx.clip();
    ctx.drawImage(off, px - cw / 2, py - chh / 2, pw + cw, ph + chh); ctx.restore();
  } else ctx.drawImage(off, px, py, pw, ph);
  const toPx = (x) => px + (x - xmin) / (xmax - xmin) * pw;
  const toPy = (y) => py + ph - (y - ymin) / (ymax - ymin) * ph;
  fieldGeom = { px, py, pw, ph, xmin, xmax, ymin, ymax, fr, key, mirror, axi };
  // overlays
  ctx.save(); ctx.beginPath(); ctx.rect(px, py, pw, ph); ctx.clip();
  const gx = (i) => fr.x[0] + i * dxg, gy = (j) => fr.y[0] + j * dyg;
  const cf = $('contourSel').value;
  if (cf !== 'none' && fr.fields[cf]) drawContours(ctx, fr.fields[cf], nx, ny, (i) => toPx(gx(i)), (j) => toPy(gy(j)), mirror ? (i) => toPx(-gx(i)) : null);
  if ($('optVectors').checked) drawVectors(ctx, fr, axi, mirror, toPx, toPy, pw, ph, xmin, xmax, ymin, ymax);
  if (fr.orient === 'h' && $('optTrack').checked && state.model && state.model.track) drawTrack(ctx, fr, toPx, toPy);
  ctx.restore();
  // frame + axes
  ctx.strokeStyle = '#3a3d44'; ctx.lineWidth = 1; ctx.strokeRect(px + 0.5, py + 0.5, pw - 1, ph - 1);
  ctx.fillStyle = '#9c9c9c'; ctx.font = '11px system-ui, sans-serif';
  const xt = niceTicks(xmin / 1000, xmax / 1000, Math.max(3, Math.floor(pw / 80)));
  const xs = xt.length > 1 ? xt[1] - xt[0] : 1;
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const t of xt) { const X = toPx(t * 1000); if (X < px - 1 || X > px + pw + 1) continue; ctx.fillRect(X, py + ph, 1, 4); ctx.fillText(tickLabel(t, xs), X, py + ph + 6); }
  const yt = niceTicks(ymin / 1000, ymax / 1000, Math.max(3, Math.floor(ph / 60)));
  const ys = yt.length > 1 ? yt[1] - yt[0] : 1;
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (const t of yt) { const Y = toPy(t * 1000); if (Y < py - 1 || Y > py + ph + 1) continue; ctx.fillRect(px - 4, Y, 4, 1); ctx.fillText(tickLabel(t, ys), px - 7, Y); }
  ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
  ctx.fillText(axi ? (mirror ? 'radius (km, mirrored about the axis)' : 'radius (km)') : fr.xlabel, px + pw / 2, py + ph + 34);
  ctx.save(); ctx.translate(px - 44, py + ph / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(axi ? 'height (km)' : fr.ylabel, 0, 0); ctx.restore();
  // title
  ctx.fillStyle = '#efefef'; ctx.font = '600 13px system-ui, sans-serif'; ctx.textAlign = 'left';
  ctx.fillText(`${def.label} (${def.units})${fr.title ? '  ·  slice at ' + fr.title : ''}`, px, 18);
  ctx.fillStyle = '#9c9c9c'; ctx.font = '12px system-ui, sans-serif'; ctx.textAlign = 'right';
  ctx.fillText(`t = ${fmtTime(fr.t)}${state.live ? '' : '  (saved frame)'}`, px + pw, 18);
  // colorbar
  const cbx = px + pw + 16, cbw = 14;
  for (let q = 0; q < ph; q++) {
    const idx = Math.round((1 - q / ph) * 255);
    ctx.fillStyle = `rgb(${lut[idx * 3]},${lut[idx * 3 + 1]},${lut[idx * 3 + 2]})`; ctx.fillRect(cbx, py + q, cbw, 1.5);
  }
  ctx.strokeStyle = '#3a3d44'; ctx.strokeRect(cbx + 0.5, py + 0.5, cbw - 1, ph - 1);
  const ct = niceTicks(range[0], range[1], 6), cs = ct.length > 1 ? ct[1] - ct[0] : 1;
  ctx.fillStyle = '#9c9c9c'; ctx.font = '11px system-ui, sans-serif'; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
  for (const t of ct) { const Y = py + ph - (t - range[0]) / (range[1] - range[0]) * ph; if (Y < py - 1 || Y > py + ph + 1) continue; ctx.fillRect(cbx + cbw, Y, 3, 1); ctx.fillText(tickLabel(t, cs), cbx + cbw + 5, Y); }
}
function drawContours(ctx, f, nx, ny, X, Y, Xm) {
  let lo = Infinity, hi = -Infinity; for (let k = 0; k < f.length; k++) { if (f[k] < lo) lo = f[k]; if (f[k] > hi) hi = f[k]; }
  if (!(hi > lo)) return;
  const amax = Math.max(Math.abs(lo), Math.abs(hi)), nlev = 9, step = amax / nlev;
  ctx.lineWidth = 1;
  for (let L = -amax + step / 2; L < amax; L += step) {
    if (L < lo || L > hi) continue;
    ctx.strokeStyle = L < 0 ? 'rgba(255,255,255,0.55)' : 'rgba(255,255,255,0.8)';
    ctx.setLineDash(L < 0 ? [4, 3] : []);
    ctx.beginPath();
    marching(f, nx, ny, L, (x1, y1, x2, y2) => {
      const ix = (x) => { const i0 = Math.floor(x), t = x - i0; return [i0, t]; };
      const map = (fx, x) => { const [i0, t] = ix(x); return i0 >= nx - 1 ? fx(nx - 1) : fx(i0) + (fx(i0 + 1) - fx(i0)) * t; };
      ctx.moveTo(map(X, x1), map(Y, y1)); ctx.lineTo(map(X, x2), map(Y, y2));
      if (Xm) { ctx.moveTo(map(Xm, x1), map(Y, y1)); ctx.lineTo(map(Xm, x2), map(Y, y2)); }
    });
    ctx.stroke();
  }
  ctx.setLineDash([]);
}
function marching(f, nx, ny, L, seg) {
  for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
    const a = f[j * nx + i], b = f[j * nx + i + 1], c = f[(j + 1) * nx + i + 1], d = f[(j + 1) * nx + i];
    const idx = (a > L ? 1 : 0) | (b > L ? 2 : 0) | (c > L ? 4 : 0) | (d > L ? 8 : 0);
    if (idx === 0 || idx === 15) continue;
    const e = [
      () => [i + (L - a) / (b - a), j], () => [i + 1, j + (L - b) / (c - b)],
      () => [i + (L - d) / (c - d), j + 1], () => [i, j + (L - a) / (d - a)],
    ];
    const S = (p, q) => { const P = e[p](), Q = e[q](); seg(P[0], P[1], Q[0], Q[1]); };
    switch (idx) {
      case 1: case 14: S(3, 0); break; case 2: case 13: S(0, 1); break; case 3: case 12: S(3, 1); break;
      case 4: case 11: S(1, 2); break; case 6: case 9: S(0, 2); break; case 7: case 8: S(3, 2); break;
      case 5: S(3, 2); S(0, 1); break; case 10: S(0, 3); S(1, 2); break;
    }
  }
}
function sampleGrid(fr, name, x, y) { // bilinear sample at physical (x,y); x>=0 for axi
  const f = fr.fields[name], nx = fr.nx, ny = fr.ny;
  const dx = fr.x[1] - fr.x[0], dy = fr.y[1] - fr.y[0];
  let gi = (x - fr.x[0]) / dx, gj = (y - fr.y[0]) / dy;
  gi = Math.max(0, Math.min(nx - 1.0001, gi)); gj = Math.max(0, Math.min(ny - 1.0001, gj));
  const i = Math.floor(gi), j = Math.floor(gj), ti = gi - i, tj = gj - j;
  return (f[j * nx + i] * (1 - ti) + f[j * nx + i + 1] * ti) * (1 - tj) + (f[(j + 1) * nx + i] * (1 - ti) + f[(j + 1) * nx + i + 1] * ti) * tj;
}
function drawVectors(ctx, fr, axi, mirror, toPx, toPy, pw, ph, xmin, xmax, ymin, ymax) {
  const sp = 30, ncol = Math.max(4, Math.floor(pw / sp)), nrow = Math.max(3, Math.floor(ph / sp));
  const [uName, vName] = fr.vec;
  let vmax = 0; const uf = fr.fields[uName], vf = fr.fields[vName];
  for (let k = 0; k < uf.length; k++) vmax = Math.max(vmax, Math.hypot(uf[k], vf[k]));
  if (vmax <= 0) return;
  const scale = sp * 0.9 / vmax;
  ctx.strokeStyle = 'rgba(255,255,255,0.85)'; ctx.fillStyle = 'rgba(255,255,255,0.85)'; ctx.lineWidth = 1.2;
  for (let r = 0; r < nrow; r++) for (let c = 0; c < ncol; c++) {
    const x = xmin + (c + 0.5) / ncol * (xmax - xmin), y = ymin + (r + 0.5) / nrow * (ymax - ymin);
    const xs = axi ? Math.abs(x) : x;
    let U = sampleGrid(fr, uName, xs, y); const V = sampleGrid(fr, vName, xs, y);
    if (axi && x < 0) U = -U;
    const len = Math.hypot(U, V) * scale; if (len < 1.5) continue;
    const X = toPx(x), Y = toPy(y), dX = U * scale, dY = -V * scale;
    ctx.beginPath(); ctx.moveTo(X - dX / 2, Y - dY / 2); ctx.lineTo(X + dX / 2, Y + dY / 2); ctx.stroke();
    const ang = Math.atan2(dY, dX), hx = X + dX / 2, hy = Y + dY / 2, hs = Math.min(5, len * 0.4);
    ctx.beginPath(); ctx.moveTo(hx, hy); ctx.lineTo(hx - hs * Math.cos(ang - 0.45), hy - hs * Math.sin(ang - 0.45));
    ctx.lineTo(hx - hs * Math.cos(ang + 0.45), hy - hs * Math.sin(ang + 0.45)); ctx.closePath(); ctx.fill();
  }
}
function drawTrack(ctx, fr, toPx, toPy) {
  const tr = state.model.track.filter((p) => p[0] <= fr.t + 1e-6); if (tr.length < 2) return;
  const Lx = state.model.Lx, Ly = state.model.Ly;
  ctx.strokeStyle = '#fbb315'; ctx.lineWidth = 2; ctx.beginPath();
  for (let q = 0; q < tr.length; q++) {
    const X = toPx(tr[q][1]), Y = toPy(tr[q][2]);
    if (q === 0 || Math.abs(tr[q][1] - tr[q - 1][1]) > Lx / 2 || Math.abs(tr[q][2] - tr[q - 1][2]) > Ly / 2) ctx.moveTo(X, Y); else ctx.lineTo(X, Y);
  }
  ctx.stroke();
  const last = tr[tr.length - 1]; ctx.fillStyle = '#fbb315'; ctx.beginPath(); ctx.arc(toPx(last[1]), toPy(last[2]), 4, 0, 2 * Math.PI); ctx.fill();
}
function fieldHover(e) {
  const g = fieldGeom, ro = $('readout'); if (!g) return;
  const rect = $('fieldCanvas').getBoundingClientRect(), mx = e.clientX - rect.left, my = e.clientY - rect.top;
  if (mx < g.px || mx > g.px + g.pw || my < g.py || my > g.py + g.ph) { ro.textContent = 'Hover over the plot to read values.'; return; }
  const x = g.xmin + (mx - g.px) / g.pw * (g.xmax - g.xmin), y = g.ymax - (my - g.py) / g.ph * (g.ymax - g.ymin);
  const def = fieldDefs()[g.key], val = sampleGrid(g.fr, g.key, g.axi ? Math.abs(x) : x, y);
  ro.textContent = g.axi ? `r = ${(Math.abs(x) / 1000).toFixed(3)} km, z = ${(y / 1000).toFixed(3)} km: ${fmtNum(val)} ${def.units}`
                         : `${g.fr.xn} = ${(x / 1000).toFixed(2)} km, ${g.fr.yn} = ${(y / 1000).toFixed(2)} km: ${fmtNum(val)} ${def.units}`;
}

// ---------------------------------------------------------------------------
// Line charts (single y-axis each), with crosshair tooltip
// ---------------------------------------------------------------------------
const charts = {};
function drawLineChart(id, cfg) {
  const cv = $(id), { ctx, w, h } = sizeCanvas(cv, 250);
  ctx.clearRect(0, 0, w, h);
  ctx.font = '12px system-ui, sans-serif';
  const lw = cfg.series.length > 1 ? Math.max(...cfg.series.map((s) => ctx.measureText(s.label).width)) : 0;
  const ml = 58, mr = cfg.series.length > 1 ? lw + 28 : 16, mt = 14, mb = 38, pw = w - ml - mr, ph = h - mt - mb;
  const xs = cfg.x; let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const v of xs) { if (v < x0) x0 = v; if (v > x1) x1 = v; }
  for (const s of cfg.series) for (const v of s.y) if (isFinite(v)) { if (v < y0) y0 = v; if (v > y1) y1 = v; }
  if (!isFinite(x0) || xs.length < 1) { ctx.fillStyle = '#9c9c9c'; ctx.fillText('No data yet', ml, mt + 20); charts[id] = null; return; }
  if (x1 <= x0) x1 = x0 + 1;
  if (cfg.zero) { y0 = Math.min(0, y0); y1 = Math.max(0, y1); }
  if (!(y1 > y0)) { y1 = y0 + 1; }
  const pad = (y1 - y0) * 0.06; y0 -= pad; y1 += pad;
  const X = (v) => ml + (v - x0) / (x1 - x0) * pw, Y = (v) => mt + ph - (v - y0) / (y1 - y0) * ph;
  // grid + axes
  ctx.font = '11px system-ui, sans-serif'; ctx.fillStyle = '#9c9c9c'; ctx.strokeStyle = '#2a2c31'; ctx.lineWidth = 1;
  const yt = niceTicks(y0, y1, 5), ysx = yt.length > 1 ? yt[1] - yt[0] : 1;
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (const t of yt) { const yy = Math.round(Y(t)) + 0.5; ctx.beginPath(); ctx.moveTo(ml, yy); ctx.lineTo(ml + pw, yy); ctx.stroke(); ctx.fillText(tickLabel(t, ysx), ml - 6, yy); }
  const xt = niceTicks(x0, x1, Math.max(3, Math.floor(pw / 90))), xsx = xt.length > 1 ? xt[1] - xt[0] : 1;
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const t of xt) { const xx = X(t); ctx.fillRect(xx, mt + ph, 1, 4); ctx.fillText(tickLabel(t, xsx), xx, mt + ph + 6); }
  ctx.strokeStyle = '#4a4d55'; ctx.beginPath(); ctx.moveTo(ml, mt + ph + 0.5); ctx.lineTo(ml + pw, mt + ph + 0.5); ctx.stroke();
  if (y0 < 0 && y1 > 0) { ctx.strokeStyle = '#4a4d55'; ctx.beginPath(); ctx.moveTo(ml, Math.round(Y(0)) + 0.5); ctx.lineTo(ml + pw, Math.round(Y(0)) + 0.5); ctx.stroke(); }
  ctx.fillText(cfg.xlabel, ml + pw / 2, mt + ph + 22);
  ctx.save(); ctx.translate(13, mt + ph / 2); ctx.rotate(-Math.PI / 2); ctx.textBaseline = 'middle'; ctx.fillText(cfg.ylabel, 0, 0); ctx.restore();
  if (cfg.marker != null && cfg.marker >= x0 && cfg.marker <= x1) { ctx.strokeStyle = '#6b6f78'; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(X(cfg.marker) + 0.5, mt); ctx.lineTo(X(cfg.marker) + 0.5, mt + ph); ctx.stroke(); ctx.setLineDash([]); }
  // lines
  ctx.lineWidth = 2; ctx.lineJoin = 'round';
  for (const s of cfg.series) {
    ctx.strokeStyle = s.color; ctx.beginPath(); let pen = false;
    for (let q = 0; q < xs.length; q++) { const v = s.y[q]; if (!isFinite(v)) { pen = false; continue; } const xx = X(xs[q]), yy = Y(v); if (pen) ctx.lineTo(xx, yy); else ctx.moveTo(xx, yy); pen = true; }
    ctx.stroke();
  }
  // direct labels at line ends (multi-series), nudged apart
  if (cfg.series.length > 1) {
    const labs = cfg.series.map((s) => { let q = s.y.length - 1; while (q > 0 && !isFinite(s.y[q])) q--; return { s, y: Y(s.y[q]) }; }).sort((a, b) => a.y - b.y);
    for (let q = 1; q < labs.length; q++) if (labs[q].y - labs[q - 1].y < 13) labs[q].y = labs[q - 1].y + 13;
    ctx.textAlign = 'left'; ctx.textBaseline = 'middle'; ctx.font = '12px system-ui, sans-serif';
    for (const l of labs) { ctx.fillStyle = l.s.color; ctx.fillRect(ml + pw + 6, l.y - 1, 10, 3); ctx.fillStyle = '#efefef'; ctx.fillText(l.s.label, ml + pw + 20, l.y); }
  }
  charts[id] = { cfg, X, Y, ml, mt, pw, ph, x0, x1 };
}
function chartHover(id, tipId, e) {
  const ch = charts[id], tip = $(tipId); if (!ch) { tip.style.display = 'none'; return; }
  const rect = $(id).getBoundingClientRect(), mx = e.clientX - rect.left;
  if (mx < ch.ml || mx > ch.ml + ch.pw) { tip.style.display = 'none'; redrawCharts(); return; }
  const xv = ch.x0 + (mx - ch.ml) / ch.pw * (ch.x1 - ch.x0), xs = ch.cfg.x;
  let best = 0; for (let q = 1; q < xs.length; q++) if (Math.abs(xs[q] - xv) < Math.abs(xs[best] - xv)) best = q;
  redrawCharts();
  const ctx = $(id).getContext('2d'), xx = ch.X(xs[best]);
  ctx.strokeStyle = '#9c9c9c'; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(xx + 0.5, ch.mt); ctx.lineTo(xx + 0.5, ch.mt + ch.ph); ctx.stroke();
  let html = `<div>${ch.cfg.xname} = ${fmtNum(xs[best])} ${ch.cfg.xunit}</div>`;
  for (const s of ch.cfg.series) {
    const v = s.y[best]; if (!isFinite(v)) continue;
    ctx.fillStyle = s.color; ctx.strokeStyle = '#191919'; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(xx, ch.Y(v), 4.5, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();
    html += `<div><span class="sw" style="background:${s.color}"></span>${s.label}: ${fmtNum(v)} ${s.unit}</div>`;
  }
  tip.innerHTML = html; tip.style.display = 'block';
  const tw = tip.offsetWidth; tip.style.left = Math.min(rect.width - tw - 4, xx + 12) + 'px'; tip.style.top = (ch.mt + 4) + 'px';
}

function drawTimeSeries() {
  const key = $('tsSel').value, def = MODELS[state.kind].series.find((s) => s.key === key); if (!def) return;
  const long = state.series.length && state.series[state.series.length - 1].t > 7200;
  const tdiv = long ? 3600 : 60;
  const fr = !state.live && state.frames.length ? state.frames[Number($('frameSlider').value)] : null;
  drawLineChart('tsCanvas', {
    x: state.series.map((d) => d.t / tdiv), xlabel: long ? 'time (h)' : 'time (min)', xname: 't', xunit: long ? 'h' : 'min',
    ylabel: `${def.label} (${def.units})`, zero: !['cx', 'cy'].includes(key), marker: fr ? fr.t / tdiv : null,
    series: [{ label: def.label, unit: def.units, color: getCss('--series-1'), y: state.series.map((d) => d[key]) }],
  });
}

// ---------------------------------------------------------------------------
// Profiles
// ---------------------------------------------------------------------------
function profileKinds() {
  return state.kind === 'axi' ? {
    rwind: { label: 'Radial profile: winds v, u, w', pos: 'z' },
    rp: { label: 'Radial profile: pressure p′', pos: 'z' },
    rzeta: { label: 'Radial profile: vertical vorticity ζ', pos: 'z' },
    zwind: { label: 'Vertical profile: winds v, u, w', pos: 'r' },
    zaxis: { label: 'Vertical profile on the axis: w', pos: null },
  } : {
    az: { label: 'Azimuthal mean about vortex center: winds', pos: 'z' },
    azp: { label: 'Azimuthal mean about vortex center: pressure p′', pos: 'z' },
    azz: { label: 'Azimuthal mean about vortex center: vorticity ζ', pos: 'z' },
    zmax: { label: 'Vertical profile: max ζ at each height', pos: null },
    smaxz: { label: 'Vertical profile: max horizontal wind at each height', pos: null },
  };
}
function updateProfPos() {
  const k = profileKinds()[$('profSel').value]; const wrap = $('profPosWrap');
  if (!k || !k.pos) { wrap.style.display = 'none'; return; }
  wrap.style.display = ''; $('profPosLabel').textContent = k.pos === 'z' ? 'at height' : 'at radius';
}
// azimuthal means of a 3D frame at level k about the vortex center of that level
function azimuthal3D(fr, k, kind) {
  const nx = fr.nx, ny = fr.ny, nh = nx * ny, F = fr.fields, dx = fr.x[1] - fr.x[0], o = k * nh;
  const cen = Core.vortexCenter(F.zeta.subarray(o, o + nh), nx, dx, ny), nb = Math.floor(Math.min(nx, ny) / 2);
  const acc = [new Float64Array(nb), new Float64Array(nb), new Float64Array(nb)], cnt = new Float64Array(nb);
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    let ddx = i - cen.i, ddy = j - cen.j;
    if (ddx > nx / 2) ddx -= nx; if (ddx < -nx / 2) ddx += nx; if (ddy > ny / 2) ddy -= ny; if (ddy < -ny / 2) ddy += ny;
    const rr = Math.hypot(ddx, ddy), b = Math.round(rr); if (b >= nb) continue;
    const q = o + j * nx + i;
    if (kind === 'az') {
      const cs = rr > 0 ? ddx / rr : 0, sn = rr > 0 ? ddy / rr : 0;
      acc[0][b] += -sn * F.u[q] + cs * F.v[q]; acc[1][b] += cs * F.u[q] + sn * F.v[q]; acc[2][b] += F.w[q];
    } else acc[0][b] += kind === 'azp' ? F.p[q] : F.zeta[q];
    cnt[b]++;
  }
  const x = [], ys = [[], [], []];
  for (let b = 0; b < nb; b++) if (cnt[b]) { x.push(b * dx / 1000); for (let m = 0; m < 3; m++) ys[m].push(acc[m][b] / cnt[b]); }
  return { x, ys };
}
function drawProfile() {
  const fr = currentFrame(); if (!fr) return;
  const kind = $('profSel').value, K = profileKinds()[kind]; if (!K) return;
  const c1 = getCss('--series-1'), c2 = getCss('--series-2'), c3 = getCss('--series-3');
  const nx = fr.nx, ny = fr.ny, F = fr.fields;
  let cfg;
  if (fr.kind === 'axi') {
    const pos = Number($('profPos').value) / 1000;
    if (K.pos === 'z') {
      const j = Math.round(pos * (ny - 1)); $('profPosOut').textContent = (fr.y[j] / 1000).toFixed(2) + ' km';
      const x = Array.from(fr.x, (v) => v / 1000), row = (f) => Array.from(f.subarray(j * nx, (j + 1) * nx));
      const base = { x, xlabel: 'radius (km)', xname: 'r', xunit: 'km', zero: true };
      if (kind === 'rwind') cfg = Object.assign(base, { ylabel: 'wind (m/s)', series: [
        { label: 'v (tangential)', unit: 'm/s', color: c1, y: row(F.v) }, { label: 'u (radial)', unit: 'm/s', color: c2, y: row(F.u) }, { label: 'w (vertical)', unit: 'm/s', color: c3, y: row(F.w) }] });
      else if (kind === 'rp') cfg = Object.assign(base, { ylabel: 'p′ (hPa)', series: [{ label: 'p′', unit: 'hPa', color: c1, y: row(F.p) }] });
      else cfg = Object.assign(base, { ylabel: 'ζ (s⁻¹)', series: [{ label: 'ζ', unit: 's⁻¹', color: c1, y: row(F.zeta) }] });
    } else if (K.pos === 'r') {
      const i = Math.round(pos * (nx - 1)); $('profPosOut').textContent = (fr.x[i] / 1000).toFixed(2) + ' km';
      const col = (f) => { const a = []; for (let j = 0; j < ny; j++) a.push(f[j * nx + i]); return a; };
      cfg = { x: Array.from(fr.y, (v) => v / 1000), xlabel: 'height (km)', xname: 'z', xunit: 'km', zero: true, ylabel: 'wind (m/s)', series: [
        { label: 'v (tangential)', unit: 'm/s', color: c1, y: col(F.v) }, { label: 'u (radial)', unit: 'm/s', color: c2, y: col(F.u) }, { label: 'w (vertical)', unit: 'm/s', color: c3, y: col(F.w) }] };
    } else {
      const col = (f) => { const a = []; for (let j = 0; j < ny; j++) a.push(f[j * nx]); return a; };
      cfg = { x: Array.from(fr.y, (v) => v / 1000), xlabel: 'height (km)', xname: 'z', xunit: 'km', zero: true, ylabel: 'w on axis (m/s)',
        series: [{ label: 'w', unit: 'm/s', color: c1, y: col(F.w) }] };
    }
  } else {
    const nz = fr.nz, nh = nx * ny, zk = Array.from(fr.z, (v) => v / 1000);
    if (K.pos === 'z') {
      const k = Math.round(Number($('profPos').value) / 1000 * (nz - 1)); $('profPosOut').textContent = zk[k].toFixed(2) + ' km';
      const a = azimuthal3D(fr, k, kind);
      const base = { x: a.x, xlabel: 'radius from vortex center (km)', xname: 'r', xunit: 'km', zero: true };
      if (kind === 'az') cfg = Object.assign(base, { ylabel: 'wind (m/s)', series: [
        { label: 'tangential', unit: 'm/s', color: c1, y: a.ys[0] }, { label: 'radial', unit: 'm/s', color: c2, y: a.ys[1] }, { label: 'w', unit: 'm/s', color: c3, y: a.ys[2] }] });
      else if (kind === 'azp') cfg = Object.assign(base, { ylabel: 'p′ (hPa)', series: [{ label: 'p′', unit: 'hPa', color: c1, y: a.ys[0] }] });
      else cfg = Object.assign(base, { ylabel: 'ζ (s⁻¹)', series: [{ label: 'ζ', unit: 's⁻¹', color: c1, y: a.ys[0] }] });
    } else {
      const lev = (f, fn, init) => { const out = []; for (let k = 0; k < nz; k++) { let m = init; for (let q = k * nh; q < (k + 1) * nh; q++) m = fn(m, f[q]); out.push(m); } return out; };
      const base = { x: zk, xlabel: 'height (km)', xname: 'z', xunit: 'km', zero: true };
      if (kind === 'zmax') cfg = Object.assign(base, { ylabel: 'max ζ (s⁻¹)', series: [{ label: 'max ζ', unit: 's⁻¹', color: c1, y: lev(F.zeta, Math.max, -Infinity) }] });
      else cfg = Object.assign(base, { ylabel: 'max horizontal wind (m/s)', series: [{ label: 'max wind', unit: 'm/s', color: c1, y: lev(F.spd, Math.max, 0) }] });
    }
  }
  drawLineChart('profCanvas', cfg);
}
function getCss(v) { return getComputedStyle(document.documentElement).getPropertyValue(v).trim(); }
function redrawCharts() { drawTimeSeries(); drawProfile(); }

function render() {
  if (!state.model) return;
  drawField(); redrawCharts(); updateStatus(); updateFrameLabel();
}

// ---------------------------------------------------------------------------
// Exports
// ---------------------------------------------------------------------------
function download(parts, name, type) {
  const blob = parts instanceof Blob ? parts : new Blob(parts, { type });
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name;
  document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}
function selectedVars() { return Array.from(document.querySelectorAll('#varChecks input:checked')).map((c) => c.value); }
function stamp() { const d = new Date(); return d.toISOString().slice(0, 19).replace(/[:T]/g, '-'); }
function paramAtts() {
  const p = state.params[state.kind], out = [];
  for (const [k, v] of Object.entries(p)) out.push(['param_' + k, typeof v === 'number' ? v : String(v)]);
  return out;
}
function commonGatts(desc) {
  return [
    ['Conventions', 'CF-1.6'],
    ['title', 'VortexLab ' + desc],
    ['source', 'VortexLab: simplified CM1-style ' + (state.kind === 'axi' ? 'axisymmetric Boussinesq vortex model' : '3D Boussinesq vortex model')],
    ['history', 'Created ' + new Date().toISOString()],
    ['model_time_s', state.model.t],
    ...paramAtts(),
  ];
}
const TIME_ATTS = [['units', 'seconds since 2000-01-01 00:00:00'], ['long_name', 'time since start of simulation'], ['standard_name', 'time'], ['axis', 'T'], ['calendar', 'standard']];
// Variables offered for the 3D NetCDF file: [field key, netcdf name, long name, units]
function exportVars() {
  const defs = fieldDefs(), out = [];
  if (state.kind === 'axi') {
    out.push(['ucart', 'u', 'x-component of wind', 'm s-1'], ['vcart', 'v', 'y-component of wind', 'm s-1']);
    for (const k of ['w', 'v', 'u', 'spd', 'zeta', 'eta', 'p', 'th', 'M', 'K', 'tr']) out.push([k, defs[k].nc, defs[k].long, defs[k].ncu]);
  } else {
    for (const [k, d] of Object.entries(defs)) out.push([k, d.nc, d.long, d.ncu]);
  }
  return out;
}
function nc3Frames() {
  const sel = $('nc3Frames').value, fr = state.frames;
  if (sel === 'shown' || !fr.length) return [currentFrame()];
  if (sel === 'every4') return fr.filter((_, i) => i % 4 === 0 || i === fr.length - 1);
  return fr;
}
function nc3Vars() { const sel = new Set(selectedVars()); return exportVars().filter(([k]) => sel.has(k)); }
function nc3Dims() {
  const f0 = currentFrame();
  if (state.kind !== 'axi') return { nx: f0.nx, ny: f0.ny, nz: f0.nz };
  const n = Number($('nc3Grid').value), stride = Math.ceil(f0.ny / 96);
  return { nx: n, ny: n, nz: Math.floor((f0.ny - 1) / stride) + 1, n, stride };
}
function updateNc3Size() {
  if (!state.model) return;
  const d = nc3Dims(), nv = nc3Vars().length, nf = nc3Frames().length;
  $('nc3Size').textContent = `≈ ${fmtBytes(d.nx * d.ny * d.nz * nv * 4 * nf)} (${nf} frame${nf > 1 ? 's' : ''}, ${d.nx}×${d.ny}×${d.nz})`;
}
function export3D() {
  if (!state.model) return;
  const frames = nc3Frames(), vars = nc3Vars();
  if (!vars.length) { showMsg('Pick at least one variable to write.', true); return; }
  const axi = state.kind === 'axi', f0 = frames[0], d = nc3Dims();
  let xs, ys, zs, rec, desc, xlong, ylong;
  if (axi) {
    const { n, stride, nz } = d, R = f0.x[f0.nx - 1], nxr = f0.nx, dr = f0.x[1] - f0.x[0];
    xs = new Float32Array(n); for (let i = 0; i < n; i++) xs[i] = -R + 2 * R * i / (n - 1);
    ys = xs; zs = new Float32Array(nz); for (let k = 0; k < nz; k++) zs[k] = f0.y[k * stride];
    // interpolation weights from the r–z grid to the Cartesian grid
    const N2 = n * n, i0 = new Int32Array(N2), wt = new Float32Array(N2), cs = new Float32Array(N2), sn = new Float32Array(N2);
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
      const x = xs[i], y = xs[j], r = Math.hypot(x, y), g = Math.min(nxr - 1.0001, r / dr), q = j * n + i;
      i0[q] = Math.floor(g); wt[q] = g - i0[q]; cs[q] = r > 0 ? x / r : 1; sn[q] = r > 0 ? y / r : 0;
    }
    rec = (fr, key) => {
      const out = new Float32Array(N2 * nz), F = fr.fields;
      for (let k = 0; k < nz; k++) {
        const o = k * stride * nxr;
        for (let q = 0; q < N2; q++) {
          const ix = o + i0[q], t = wt[q], s = (f) => f[ix] * (1 - t) + f[ix + 1] * t;
          out[k * N2 + q] = key === 'ucart' ? s(F.u) * cs[q] - s(F.v) * sn[q] : key === 'vcart' ? s(F.u) * sn[q] + s(F.v) * cs[q] : s(F[key]);
        }
      }
      return out;
    };
    desc = '3D output (axisymmetric solution swept around the axis)'; xlong = 'x distance from vortex axis'; ylong = 'y distance from vortex axis';
  } else {
    xs = f0.x; ys = f0.y; zs = f0.z; rec = (fr, key) => fr.fields[key];
    desc = '3D output (full 3D model, cell-centered values)'; xlong = 'x distance'; ylong = 'y distance';
  }
  const spec = {
    dims: [{ name: 'time', len: 0 }, { name: 'z', len: zs.length }, { name: 'y', len: ys.length }, { name: 'x', len: xs.length }], numrecs: frames.length,
    gatts: commonGatts(desc),
    vars: [
      { name: 'time', dims: ['time'], type: 'd', atts: TIME_ATTS, rec: (r) => Float64Array.of(frames[r].t) },
      { name: 'x', dims: ['x'], type: 'f', atts: [['units', 'm'], ['long_name', xlong], ['axis', 'X']], data: Float32Array.from(xs) },
      { name: 'y', dims: ['y'], type: 'f', atts: [['units', 'm'], ['long_name', ylong], ['axis', 'Y']], data: Float32Array.from(ys) },
      { name: 'z', dims: ['z'], type: 'f', atts: [['units', 'm'], ['long_name', 'height'], ['axis', 'Z'], ['positive', 'up']], data: Float32Array.from(zs) },
      ...vars.map(([k, nc, long, u]) => ({ name: nc, dims: ['time', 'z', 'y', 'x'], type: 'f', atts: [['units', u], ['long_name', long]], rec: (r) => rec(frames[r], k) })),
    ],
  };
  try { download(Core.ncWrite(spec), `vortexlab_${axi ? 'axi' : '3d'}_${stamp()}.nc`, 'application/x-netcdf'); }
  catch (e) { showMsg('NetCDF export failed: ' + e.message); }
}
function exportCSV() {
  const defs = MODELS[state.kind].series;
  const head = ['time_s', ...defs.map((d) => `${d.key} (${d.units})`)];
  const rows = state.series.map((s) => [s.t.toFixed(3), ...defs.map((d) => s[d.key])].join(','));
  download([head.join(',') + '\n' + rows.join('\n') + '\n'], `vortexlab_${state.kind}_timeseries_${stamp()}.csv`, 'text/csv');
}
function exportPNG() { $('fieldCanvas').toBlob((b) => download(b, `vortexlab_${state.kind}_${$('fieldSel').value}_${stamp()}.png`), 'image/png'); }
function saveCfg() {
  download([JSON.stringify({ vortexlab: 1, model: state.kind, params: state.params[state.kind] }, null, 2)], `vortexlab_${state.kind}_settings.json`, 'application/json');
}
function loadCfg(file) {
  file.text().then((t) => {
    const j = JSON.parse(t); if (!j.model || !MODELS[j.model] || !j.params) throw new Error('not a VortexLab settings file');
    // settings saved before the grid sliders existed
    if (j.params.grid && !j.params.nr) { const [a, b] = String(j.params.grid).split('x').map(Number); j.params.nr = a; j.params.nz = b; }
    if (j.params.grid3 && !j.params.nx) { const [a, b] = String(j.params.grid3).split('x').map(Number); j.params.nx = j.params.ny = a; j.params.nz = b; }
    delete j.params.grid; delete j.params.grid3;
    state.kind = j.model; $('modelSel').value = j.model;
    state.params[j.model] = Object.assign(presetParams(j.model, j.model === 'axi' ? 'tornado' : 'tornado3'), j.params);
    setRunning(false); buildPanel(); resetModel(); renderNotes();
  }).catch((e) => showMsg('Could not load settings: ' + e.message));
}

// ---------------------------------------------------------------------------
// Notes
// ---------------------------------------------------------------------------
function renderNotes() {
  const axi = state.kind === 'axi';
  $('notes').innerHTML = `<h2>What this model solves</h2>` + (axi ? `
  <p><strong>Axisymmetric (r–z) model.</strong> A dry, Boussinesq, closed rotating cylinder, like the idealized tornado-vortex experiments often run with CM1 in axisymmetric mode. Prognostic variables: tangential wind <code>v</code>, azimuthal vorticity <code>η = ∂u/∂z − ∂w/∂r</code>, buoyancy <code>b</code> and a passive tracer. The secondary circulation (u, w) comes from a streamfunction ψ solved each stage (sine transform in z plus a tridiagonal solve in r).</p>
  <ul>
    <li>Dv/Dt = −uv/r − f u + turbulent diffusion</li>
    <li>Dη/Dt = uη/r + ∂(v²/r + f v)/∂z − ∂b/∂r + diffusion</li>
    <li>Db/Dt = −N² w + diffusion, plus an optional steady buoyancy forcing (Fiedler-type “convective” updraft)</li>
  </ul>
  <p>Time stepping is 3-stage Runge–Kutta (Wicker–Skamarock, as in CM1) with an adaptive time step from the CFL target. Lower boundary: free-slip, no-slip, or semi-slip with drag. Pressure p′ is diagnosed from gradient-wind balance (integrated inward from the outer wall), so it shows the dynamic pressure drop of the vortex. The <strong>swirl</strong> is set by background rotation f relative to the forcing: low f gives a narrow, intense one-celled vortex; high f gives a broad two-celled vortex with a central downdraft.</p>
  <p>Simplifications compared with CM1: no moisture or microphysics, no radiation, axisymmetric (no multiple vortices or 3D instabilities), Boussinesq, and a simple constant-K or Smagorinsky closure. Use the full 3D model to look at non-axisymmetric behavior such as multiple-vortex breakdown or a translating vortex.</p>` : `
  <p><strong>Full 3D model.</strong> Dry, Boussinesq, incompressible flow on a staggered (Arakawa C) grid like CM1's, periodic in x and y, with a rigid ground and lid. Prognostic variables: u, v, w, buoyancy b and a passive tracer.</p>
  <ul>
    <li>Du/Dt = −∇φ + f k×(u − U<sub>base</sub>) + b k + turbulent diffusion,  ∇·u = 0</li>
    <li>Db/Dt = −N² w + diffusion, plus the optional steady buoyancy forcing that drives a “convective” updraft</li>
  </ul>
  <p>Each RK3 stage ends with a pressure projection (FFT in x and y, tridiagonal solve in z) that keeps the flow non-divergent; p′ is that pressure relative to the mean at each height. Advection is CM1-style 5th- or 3rd-order upwind, plus optional 6th-order hyperdiffusion, Rayleigh damping near the lid, and constant-K or Smagorinsky turbulence. Diffusion, drag and damping are computed once per step (as CM1 does with its “slow” tendencies). A base wind U(z) makes the vortex translate; random noise breaks the symmetry so multiple vortices can form at high swirl.</p>
  <p>Use the <strong>Slice</strong> controls above the plot to look at horizontal (x–y) cuts at any height or vertical cuts through the vortex. Set the grid with the nx, ny, nz sliders (powers of 2, which the FFT pressure solver needs); dx = dy, so a smaller ny gives a narrower domain in y. A browser is not a supercomputer: 32×32×32 runs in real time, 64×64×32 is several times slower, and the line under the sliders warns when a grid will be slow. Simplifications: no moisture or microphysics, Boussinesq, periodic sides.</p>`) + `
  <h2>Opening the .nc files</h2>
  <ul>
    <li><strong>VisIt:</strong> File → Open, pick the .nc file. Add → Pseudocolor → any variable (zvort, winterp, …), then Operators → Slicing → <em>Slice</em>: set the normal to Z (horizontal cut) or X / Y (vertical cut) and the origin to the height or position you want; untick “Project to 2D” to see the slice in 3D. Draw. Time steps come from the <code>time</code> record dimension (use the time slider). Also try Contour (isosurfaces of zvort or speed), Volume, and Streamline with the vector expression <code>{u, v, w}</code> (axisymmetric file) or <code>{uinterp, vinterp, winterp}</code> (3D model file).</li>
    <li><strong>ParaView:</strong> open with the “NetCDF CF Reader” (or “NetCDF Reader”), click Apply, then use Slice, Contour or Stream Tracer.</li>
    <li><strong>Panoply / ncview:</strong> quick 2D looks without setup.</li>
    <li><strong>Python:</strong> <code>xarray.open_dataset("file.nc")</code>. Every slider value is stored as a global attribute (<code>param_*</code>), so a file records how it was made.</li>
  </ul>`;
}

// ---------------------------------------------------------------------------
// Wire up
// ---------------------------------------------------------------------------
function init() {
  $('modelSel').addEventListener('change', (e) => { state.kind = e.target.value; setRunning(false); buildPanel(); resetModel(); renderNotes(); });
  $('runBtn').addEventListener('click', () => {
    if (!state.model) return;
    if (state.model.blown) { showMsg('The model blew up. Change settings and press Reset.'); return; }
    if (!state.running && state.model.t >= state.params[state.kind].timax * 60) { showMsg('Already at the run length. Increase “Run length” to continue.', true); return; }
    hideMsg(); setRunning(!state.running);
  });
  $('stepBtn').addEventListener('click', () => { if (!state.model || state.model.blown) return; setRunning(false); stepOnce(); state.live = true; $('liveBtn').classList.add('on'); state.frameCache = null; updateFrameSlider(); render(); });
  $('resetBtn').addEventListener('click', () => { setRunning(false); resetModel(); });
  $('fieldSel').addEventListener('change', (e) => { state.view[state.kind].field = e.target.value; state.lockRange = null; render(); });
  $('tsSel').addEventListener('change', (e) => { state.view[state.kind].ts = e.target.value; drawTimeSeries(); });
  $('profSel').addEventListener('change', (e) => { state.view[state.kind].prof = e.target.value; updateProfPos(); drawProfile(); });
  $('profPos').addEventListener('input', drawProfile);
  for (const id of ['cmapSel', 'optVectors', 'optMirror', 'optTrack', 'optLock', 'optFollow']) $(id).addEventListener('change', () => render());
  $('contourSel').addEventListener('change', (e) => { state.view[state.kind].contour = e.target.value; render(); });
  $('sliceSel').addEventListener('change', (e) => { $('slicePos').value = e.target.value === 'h' ? 0 : 500; state.lockRange = null; render(); });
  $('slicePos').addEventListener('input', () => render());
  $('frameSlider').addEventListener('input', () => { state.live = false; $('liveBtn').classList.remove('on'); render(); });
  $('liveBtn').addEventListener('click', () => { state.live = true; $('liveBtn').classList.add('on'); state.frameCache = null; updateFrameSlider(); render(); });
  $('fieldCanvas').addEventListener('mousemove', fieldHover);
  $('fieldCanvas').addEventListener('mouseleave', () => ($('readout').textContent = 'Hover over the plot to read values.'));
  for (const [c, t] of [['tsCanvas', 'tsTip'], ['profCanvas', 'profTip']]) {
    $(c).addEventListener('mousemove', (e) => chartHover(c, t, e));
    $(c).addEventListener('mouseleave', () => { $(t).style.display = 'none'; redrawCharts(); });
  }
  $('nc3Btn').addEventListener('click', export3D);
  $('nc3Grid').addEventListener('change', updateNc3Size);
  $('nc3Frames').addEventListener('change', updateNc3Size);
  $('csvBtn').addEventListener('click', exportCSV);
  $('pngBtn').addEventListener('click', exportPNG);
  $('saveCfgBtn').addEventListener('click', saveCfg);
  $('loadCfg').addEventListener('change', (e) => { if (e.target.files[0]) loadCfg(e.target.files[0]); e.target.value = ''; });
  window.addEventListener('keydown', (e) => { if (e.code === 'Space' && !['INPUT', 'SELECT', 'BUTTON', 'TEXTAREA'].includes(document.activeElement.tagName)) { e.preventDefault(); $('runBtn').click(); } });
  let rt; window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(render, 100); });
  buildPanel(); resetModel(); renderNotes();
  requestAnimationFrame(loop);
}
window.VortexLab = { state, export3D };
init();
})();
