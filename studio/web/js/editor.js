// Planform editor: top view of the lifting surfaces (x = chord, right; y = span, up).
//
// Works directly on the config model object (see config.js). Tools:
//   select  - click to select, drag corner handles / body, drag empty space to pan
//   draw / drawPlate - drag a rectangle, or click two opposite corners
//   outline - mark the leading and trailing edge of the root chord, then the tip chord
//   station - click to drop a monitor station
// Wheel zooms around the cursor, middle/right drag pans.

import { fitCanvas, fmt, SURF_COLORS } from './util.js';
import { fdeg, getPlate, setPlate, pfDims, pfVertical, pfApplyDim, pfPoint, pfXi, pfEta, pfSpan, controlBoxes, num, splitList, orientFromValues, orientIdentity, orientSurface, orientDescribe } from './config.js';
import { niceStep } from './plot.js';

const HANDLE = 6;
const AMBER = '#b76b2a', BLUE = '#3f6f91', INK = '#17211e', GREEN = '#126b57';

function inPoly(pts, x, y) {
  let inside = false;
  for (let a = 0, b = pts.length - 1; a < pts.length; b = a++) {
    const [xa, ya] = pts[a], [xb, yb] = pts[b];
    if ((ya > y) !== (yb > y) && x < (xb - xa) * (y - ya) / (yb - ya) + xa) inside = !inside;
  }
  return inside;
}
const corners = (s) => [[s.rle[0], s.rle[1]], [s.tle[0], s.tle[1]], [s.tle[0] + s.tc, s.tle[1]], [s.rle[0] + s.rc, s.rle[1]]];
const r6 = (v) => Math.round(v * 1e6) / 1e6;
const HANDLE_LABEL = { rle: 'Root leading edge (corner)', rte: 'Root trailing edge (corner)', tle: 'Tip leading edge (corner)', tte: 'Tip trailing edge (corner)',
  tipmid: 'Drag up/down: wing span', sweep: 'Drag left/right: leading-edge sweep',
  root: 'Move root section', tip: 'Move tip section', hinge: 'Hinge position', eta0: 'Control start', eta1: 'Control end' };
const members = { surface: 'surfaces', control: 'controls', station: 'stations' };
const outlineSteps = ['Place the root leading edge.', 'Place the root trailing edge to its right.',
  'Place the tip leading edge to set span and sweep.', 'Place the tip trailing edge to set its chord.'];
const dimNames = { rc: 'Root chord', tc: 'Tip chord', span: 'Span', sweep: 'Leading-edge sweep' };

// A clamp placed on a geometric edge should stay attached as that edge moves.
// Leave a separately positioned clamp (and a free plate) where the user put it.
export function followPlateClamp(values, before, after) {
  const [axis, raw] = splitList(values.clamp ?? 'y, 0');
  if (axis?.toLowerCase() !== 'y') return;
  const y = num(raw);
  for (const edge of ['rle', 'tle']) {
    if (Math.abs(y - before[edge][1]) < 1e-9 && before[edge][1] !== after[edge][1]) {
      values.clamp = `y, ${r6(after[edge][1])}`;
      return;
    }
  }
}

export class PlanformEditor {
  constructor(canvas, opts = {}) {
    this.cv = canvas;
    this.wrap = canvas.parentElement;
    this.opts = opts; // onChange(kind), onSelect(sel), onCursor(x, y), onAdd(kind, obj), onHint(text)
    this.model = null;
    this.presets = {};
    this.generated = [];   // planform the builder generates from the structural nodes (from /api/preview), read-only
    this.sel = null;
    this.tool = 'select';
    this.stage = 'aero';
    this.snap = true; this.snapStep = 'auto';
    this.showBoxes = true; this.mirror = false;
    this.view = { scale: 200, ox: 80, oy: 400 };
    this.stageViews = new Map();
    this.draw = null; // first rectangle corner, in model coordinates
    this._dimBoxes = []; // clickable dimension labels of the selection (screen rects)
    this._dimInput = null;
    this.drag = null;
    this.hover = null;
    this.mouse = null;
    this.defaults = {}; // route defaults (structure, symmetry, nchord, ...)
    this._bind();
    this.needsFit = true;
    new ResizeObserver(() => this.resizeView()).observe(this.cv);
  }

  resizeView() {
    const { width, height } = this.cv.getBoundingClientRect();
    if (!width || !height) return;
    if (this.needsFit) { this.fit(); return; }
    if (this.size) {
      this.view.ox += (width - this.size.width) / 2;
      this.view.oy += (height - this.size.height) / 2;
    }
    this.size = { width, height };
    this.render();
  }

  // ------------------------------------------------------------ public API
  get m() { return this.drag?.preview || this.model; }
  setModel(m) {
    if (m !== this.model) { this._closeDim(false); this.cancelDraw(); this.hover = null; this.mouse = null; }
    this.model = m; this.render();
  }
  setStage(stage) {
    if (stage === this.stage) return;
    if (!this.needsFit && this.size) this.stageViews.set(this.stage, { view: { ...this.view }, size: this.size });
    this.stage = stage;
    this.setTool('select');
    const saved = this.stageViews.get(stage);
    this.needsFit = !saved;
    if (saved) { this.view = { ...saved.view }; this.size = saved.size; }
    this.resizeView();
  }
  setPresets(p) { this.presets = p || {}; this.render(); }
  setGenerated(list) { this.generated = (list || []).map((s) => ({ ...s, implicit: true, generated: true })); this.render(); }
  select(sel, notify = false) {
    if (this.sel?.kind !== sel?.kind || this.sel?.i !== sel?.i) this._closeDim(false);
    this.sel = sel; this._hint(); this.render();
    if (notify && this.opts.onSelect) this.opts.onSelect(sel);
  }
  setTool(t) {
    this._closeDim(false);
    this.tool = t; this.draw = null; this.drag = null; this.hover = null;
    this._dimHover = null; this._dimDown = null;
    this.cv.style.cursor = t === 'select' ? 'default' : 'crosshair';
    this.opts.onToolChange?.(t);
    this._hint(); this.render();
  }

  /** Read-only planforms that a structure preset brings when no surfaceN is given. */
  _preset() {
    if (!this.m) return [];
    const st = this.structure();
    const p = this.presets[st];
    if (!p) return [];
    const nc = Math.round(num(this.m.values.nchord, NaN)), ns = Math.round(num(this.m.values.nspan, NaN));
    // beam_sweep shears the Goland wing (flaap.models.goland.goland_surface): the beam length stays, the tip
    // leading edge moves to (L sin Λ, L cos Λ), the streamwise chord is kept
    const sw = ['goland', 'goland_ctrl'].includes(st) ? num(this.m.values.beam_sweep, 0) : 0;
    const shear = (s) => {
      if (!sw || !(Math.abs(sw) < 80)) return s;
      const L = Math.hypot(s.tle[1] - s.rle[1], s.tle[2] - s.rle[2]), r = sw * Math.PI / 180;
      return { ...s, tle: [s.rle[0] + L * Math.sin(r), s.rle[1] + L * Math.cos(r), s.tle[2]] };
    };
    return p.map((s) => shear({ ...s, nchord: Number.isFinite(nc) ? nc : s.nchord, nspan: Number.isFinite(ns) ? ns : s.nspan }));
  }
  ghosts() {
    if (!this.m || this.m.surfaces.length) return [];
    const transform = orientFromValues(this.m.values);
    if (orientIdentity(transform)) return this._preset();
    return this._preset().map(s => orientSurface(s, transform)).filter(Boolean);
  }
  structure() {
    return String(this.m?.values.structure || this.defaults.structure || '').trim().toLowerCase();
  }
  plate() {
    if (!this.m) return null;
    return this.structure() === 'plate' ? getPlate(this.m) : null;
  }
  /** Aero surfaces actually used (explicit, else preset, else plate planform). */
  aeroSurfaces() {
    if (!this.m) return [];
    if (this.m.surfaces.length) return this.m.surfaces;
    const g = this.ghosts(); if (g.length) return g;
    const p = this.plate();
    if (p) {
      const transform = orientFromValues(this.m.values);
      const oriented = orientIdentity(transform) ? p : orientSurface(p, transform);
      if (oriented) return [{ ...oriented, nchord: Math.round(num(this.m.values.nchord, 8)), nspan: Math.round(num(this.m.values.nspan, 12)), implicit: true }];
    }
    return this.generated;
  }

  fit() {
    const pts = [];
    if (this.stage === 'structure') {
      const p = this.plate();
      for (const s of p ? [p] : this._preset()) pts.push(...corners(s));
      if (!pts.length) pts.push(...this._structCorners());
    } else if (this.m) {
      for (const s of this.aeroSurfaces()) pts.push(...corners(s));
      pts.push(...this._structCorners());
      for (const b of this._bodies()) pts.push(...b.poly);
      for (const st of this.m.stations) pts.push([st.p[0], st.p[1]]);
    }
    if (this.stage === 'aero' && this.mirror) pts.push(...pts.map(([x, y]) => [x, -y]));
    if (!pts.length) pts.push([-0.2, -0.2], [2, 2]);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const [x, y] of pts) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
    const { width: w, height: h } = this.cv.getBoundingClientRect();
    if (!w || !h) { this.needsFit = true; return; }
    this.size = { width: w, height: h };
    this.needsFit = false;
    const dx = Math.max(x1 - x0, 1e-3), dy = Math.max(y1 - y0, 1e-3);
    const sc = Math.max(1e-3, Math.min((w - Math.min(128, w * 0.22)) / dx, (h - Math.min(154, h * 0.34)) / dy));
    this.view.scale = sc;
    this.view.ox = w / 2 - sc * (x0 + x1) / 2;
    this.view.oy = h / 2 + sc * (y0 + y1) / 2;
    this.render();
  }

  /** A small wing (a 0.07 m span model wind-tunnel wing) typed or opened at the default 200 px / m would be a dot of
   *  a few pixels: refit when the surfaces together span under a tenth of the canvas and no drag is under way. */
  fitIfTiny() {
    if (this.drag || this.needsFit || (this.stage !== 'aero' && this.stage !== 'structure')) return false;
    const pts = [];
    for (const s of this.stage === 'structure' ? (this.plate() ? [this.plate()] : this._preset()) : this.aeroSurfaces()) pts.push(...corners(s));
    if (!pts.length) return false;
    const xs = pts.map((p) => p[0]), ys = pts.map((p) => p[1]);
    const ext = Math.max(Math.max(...xs) - Math.min(...xs), Math.max(...ys) - Math.min(...ys)) * this.view.scale;
    const { width: w, height: h } = this.cv.getBoundingClientRect();
    if (!(ext > 0) || !w || !h || ext >= 0.1 * Math.min(w, h)) return false;
    this.fit();
    return true;
  }

  // ------------------------------------------------------------ coordinates
  w2s(x, y) { return [this.view.ox + x * this.view.scale, this.view.oy - y * this.view.scale]; }
  s2w(px, py) { return [(px - this.view.ox) / this.view.scale, (this.view.oy - py) / this.view.scale]; }
  gridStep() { return niceStep(110 / this.view.scale, 1); }
  snapVal(v) {
    if (!this.snap) return r6(v);
    const st = this.snapStep === 'auto' ? this.gridStep() / 5 : Number(this.snapStep);
    return r6(Math.round(v / st) * st);
  }
  zoomBy(factor, px = this.W / 2, py = this.H / 2) {
    const [wx, wy] = this.s2w(px, py);
    this.view.scale = Math.max(1e-2, Math.min(1e6, this.view.scale * factor));
    this.view.ox = px - wx * this.view.scale; this.view.oy = py + wy * this.view.scale;
    this.render();
  }

  // ------------------------------------------------------------ rendering
  render() {
    const { w, h, ctx } = fitCanvas(this.cv);
    this.W = w; this.H = h;
    ctx.fillStyle = '#fbfaf6'; ctx.fillRect(0, 0, w, h);
    this._grid(ctx, w, h);
    this._labels = [];                                   // surface labels drawn in this frame (kept apart)
    if (!this.m) return;
    if (this.stage === 'structure') {
      if (this.plate()) {
        this._plate(ctx, 1);
        this._clamp(ctx, w);
        this._orientedOutline(ctx, [this.plate()]);
      } else {
        const preset = this._preset();
        preset.forEach((s, i) => this._surface(ctx, s, i, 1, true));
        this._orientedOutline(ctx, preset);
        if (!preset.length && !this._structUnderlay(ctx, 4)) this._empty(ctx, !this.structure()
          ? 'No structure: rigid aerodynamics. Draw the planform on the Aero geometry step.'
          : this.m.values.structure_file
            ? 'Imported structure · mesh available in run results' : 'This structure has no editable planform');
      }
    } else {
      const surfaces = this.aeroSurfaces();
      this._structUnderlay(ctx, 1);
      for (const sgn of this.mirror ? [-1, 1] : [1]) {
        ctx.globalAlpha = sgn > 0 ? 1 : 0.28;
        this._drawBodies(ctx, sgn);
        surfaces.forEach((s, i) => this._surface(ctx, s, i, sgn, !this.m.surfaces.length, s.implicit));
      }
      ctx.globalAlpha = 1;
      this._stations(ctx);
      // emptyText (set by the page): another word while the panels come from somewhere else (an aero deck being
      // read: no "draw a wing" over it), null for none; undefined = the drawing hint
      const emptyMsg = this.emptyText !== undefined ? this.emptyText
        : 'No wing yet. Pick "Sketch wing" on the left and drag from the root leading edge to the tip trailing edge.';
      if (!surfaces.length && !this.m.stations.length && this.tool === 'select' && emptyMsg) this._empty(ctx, emptyMsg);
    }
    this._dimBoxes = [];
    if (this.tool === 'select') { this._dims(ctx); this._selection(ctx); }
    this._drawPreview(ctx);
    this._overlay(ctx);
  }

  /** 3-D bodies of the built model seen from above: the outline of their panels, [{name, poly}]. */
  _bodies() {
    const B = this.opts.bodies && this.opts.bodies();
    if (!B || !B.corners) return [];
    if (this._bodyCache?.of === B) return this._bodyCache.list;
    const list = B.names.map((name, b) => {
      const at = new Map();                              // panel rings lie at constant x: the widest y on both sides of each
      B.corners.forEach((c, i) => {
        if (B.body_id[i] !== b) return;
        for (const [x, y] of c) {
          const k = x.toFixed(4), r = at.get(k);
          if (!r) at.set(k, [x, y, y]); else { r[1] = Math.min(r[1], y); r[2] = Math.max(r[2], y); }
        }
      });
      const r = [...at.values()].sort((p, q) => p[0] - q[0]);
      return { name, poly: [...r.map((q) => [q[0], q[2]]), ...r.reverse().map((q) => [q[0], q[1]])] };
    }).filter((b) => b.poly.length > 2);
    this._bodyCache = { of: B, list };
    return list;
  }
  _drawBodies(ctx, sgn) {
    for (const b of this._bodies()) {
      ctx.save();
      this._poly(ctx, b.poly, sgn);
      ctx.fillStyle = 'rgba(142,124,195,.16)'; ctx.fill();
      ctx.strokeStyle = '#8e7cc3'; ctx.lineWidth = 1.2; ctx.stroke();
      if (sgn > 0) {
        const nose = b.poly[0], [x, y] = this.w2s(nose[0], nose[1]);
        ctx.fillStyle = '#5b3a8c'; ctx.font = '600 12px Inter, system-ui, sans-serif';
        ctx.textAlign = 'right'; ctx.fillText(b.name, x - 6, y + 4); ctx.textAlign = 'left';
      }
      ctx.restore();
    }
  }

  /** Imported structural mesh seen from above (x, y), drawn faintly under the aero surfaces so their placement
   *  can be judged against the structure. strength 1 = very light underlay; larger = darker. Returns true if drawn. */
  _structUnderlay(ctx, strength = 1) {
    const st = this.opts.structure && this.opts.structure();
    if (!st || !st.nodes || !st.nodes.length || this.plate()) return false;
    const N = st.nodes, sc = this.view.scale, ox = this.view.ox, oy = this.view.oy;
    const X = (p) => ox + p[0] * sc, Y = (p) => oy - p[1] * sc;
    const a = Math.min(0.9, 0.13 * strength);
    ctx.save();
    ctx.lineWidth = 0.6;
    ctx.strokeStyle = `rgba(43,74,99,${a})`;
    ctx.beginPath();
    let faces = 0;
    for (const list of [st.quads, st.tris]) {
      if (!list) continue;
      for (const f of list) {
        const p0 = N[f[0]]; if (!p0) continue;
        ctx.moveTo(X(p0), Y(p0));
        for (let k = 1; k < f.length; k++) { const p = N[f[k]]; if (p) ctx.lineTo(X(p), Y(p)); }
        ctx.closePath(); faces++;
      }
    }
    ctx.stroke();
    if (st.edges && st.edges.length) {
      ctx.strokeStyle = `rgba(43,74,99,${Math.min(0.95, a * 1.8)})`; ctx.lineWidth = 1.2;
      ctx.beginPath();
      for (const e of st.edges) {
        const p = N[e[0]], q = N[e[1]]; if (!p || !q) continue;
        ctx.moveTo(X(p), Y(p)); ctx.lineTo(X(q), Y(q));
      }
      ctx.stroke();
    }
    if (!faces && !(st.edges && st.edges.length)) {
      ctx.fillStyle = `rgba(43,74,99,${Math.min(0.95, a * 2.5)})`;
      const step = Math.max(1, Math.floor(N.length / 6000));
      for (let i = 0; i < N.length; i += step) ctx.fillRect(X(N[i]) - 1.2, Y(N[i]) - 1.2, 2.4, 2.4);
    }
    ctx.restore();
    return true;
  }

  /** x-y bounds of the imported structure (for fit), or []. */
  _structCorners() {
    const st = this.opts.structure && this.opts.structure();
    if (!st || !st.nodes || !st.nodes.length || this.plate()) return [];
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const p of st.nodes) { x0 = Math.min(x0, p[0]); x1 = Math.max(x1, p[0]); y0 = Math.min(y0, p[1]); y1 = Math.max(y1, p[1]); }
    return [[x0, y0], [x1, y1]];
  }

  /** Structure planform(s) after struct_mirror/rotate/translate, dashed: how the aero frame will see them. */
  _orientedOutline(ctx, list) {
    if (!this.m) return;
    const T = orientFromValues(this.m.values);
    if (orientIdentity(T)) return;
    for (const s of list) {
      const o = orientSurface(s, T);
      if (!o) continue;
      ctx.save();
      this._poly(ctx, corners(o), 1);
      ctx.fillStyle = 'rgba(18,107,87,.10)'; ctx.fill();
      ctx.strokeStyle = GREEN; ctx.lineWidth = 2; ctx.setLineDash([7, 4]); ctx.stroke(); ctx.setLineDash([]);
      const [lx, ly] = this.w2s(o.rle[0] + o.rc / 2, o.rle[1]);
      ctx.fillStyle = GREEN; ctx.font = '600 11.5px Inter, system-ui, sans-serif'; ctx.textAlign = 'center';
      ctx.fillText('in aero frame', lx, ly + 28);
      ctx.restore();
    }
  }

  /** True when a transform is set but the chord no longer points along +x (not representable as a planform). */
  orientBlocked() {
    if (!this.m) return false;
    const T = orientFromValues(this.m.values);
    if (orientIdentity(T)) return false;
    const base = this.plate() ? [this.plate()] : this._preset();
    return base.some((s) => !orientSurface(s, T));
  }

  /** Inflow arrows, axis triad, symmetry plane and orientation banner (screen-space overlay). */
  _overlay(ctx) {
    const w = this.W, h = this.H;
    ctx.save();
    const font = '600 11px Inter, system-ui, sans-serif';
    // inflow: one arrow under the label (one marker is enough to say where the flow comes from)
    ctx.strokeStyle = GREEN; ctx.fillStyle = GREEN; ctx.lineWidth = 2.2;
    { const y = 42;
      ctx.beginPath(); ctx.moveTo(12, y); ctx.lineTo(54, y); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(62, y); ctx.lineTo(51, y - 5); ctx.lineTo(51, y + 5); ctx.closePath(); ctx.fill(); }
    ctx.fillStyle = GREEN; ctx.beginPath();
    if (ctx.roundRect) ctx.roundRect(8, 8, 118, 22, 11); else ctx.rect(8, 8, 118, 22);
    ctx.fill();
    ctx.fillStyle = '#fff'; ctx.font = '700 11px Inter, system-ui, sans-serif';
    ctx.fillText('INFLOW  V\u221e \u2192 +x', 18, 23);

    // axis triad: x right, y up, z towards the viewer
    const ox = 62, oy = h - 52;
    ctx.strokeStyle = INK; ctx.fillStyle = INK; ctx.lineWidth = 1.6; ctx.font = font;
    const arrowTo = (x, y) => {
      ctx.beginPath(); ctx.moveTo(ox, oy); ctx.lineTo(x, y); ctx.stroke();
      const a = Math.atan2(y - oy, x - ox);
      ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x - 7 * Math.cos(a - 0.4), y - 7 * Math.sin(a - 0.4));
      ctx.lineTo(x - 7 * Math.cos(a + 0.4), y - 7 * Math.sin(a + 0.4)); ctx.closePath(); ctx.fill();
    };
    arrowTo(ox + 34, oy); arrowTo(ox, oy - 34);
    ctx.fillText('x', ox + 38, oy + 4); ctx.fillText('y', ox - 3, oy - 40);
    ctx.beginPath(); ctx.arc(ox, oy, 5.5, 0, 2 * Math.PI); ctx.stroke();
    ctx.beginPath(); ctx.arc(ox, oy, 1.8, 0, 2 * Math.PI); ctx.fill();
    ctx.fillText('z (towards you)', ox + 9, oy + 16);

    // symmetry plane
    const sym = this.opts.symmetry ? this.opts.symmetry() : String((this.m && this.m.values.symmetry) || this.defaults.symmetry || 'none').toLowerCase();
    if (this.stage === 'aero' && sym !== 'none') {
      const [, sy] = this.w2s(0, 0);
      ctx.strokeStyle = BLUE; ctx.lineWidth = 1.4; ctx.setLineDash([10, 5]);
      ctx.beginPath(); ctx.moveTo(0, sy); ctx.lineTo(w, sy); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = BLUE; ctx.font = font; ctx.textAlign = 'right';
      ctx.fillText(`${sym} about y = 0 \u00b7 model y \u2265 0${this.mirror ? ', faded = image' : " (tick 'Image half')"}`, w - 10, sy + 31);   // a line below the surface names at the root (A116)
      ctx.textAlign = 'left';
    }

    // orientation banner
    const T = this.m ? orientFromValues(this.m.values) : null;
    let msg = null, bad = false;
    if (this.orientBlocked()) {
      msg = 'Chord no longer along +x after the structure rotation. Use "Auto-orient" in the Structure step.'; bad = true;
    } else if (T && !orientIdentity(T)) {
      msg = `Structure oriented: ${orientDescribe(T)}`;
    }
    if (msg) {
      ctx.font = font;
      const tw = Math.min(w - 40, ctx.measureText(msg).width + 20);
      const x = (w - tw) / 2;
      ctx.fillStyle = bad ? '#f6e8da' : '#dff0e9'; ctx.strokeStyle = bad ? AMBER : GREEN; ctx.lineWidth = 1;
      ctx.fillRect(x, 40, tw, 22); ctx.strokeRect(x + 0.5, 40.5, tw - 1, 21);
      ctx.fillStyle = bad ? '#7a4713' : GREEN; ctx.textAlign = 'center';
      ctx.fillText(msg, w / 2, 55, tw - 12); ctx.textAlign = 'left';
    }
    ctx.restore();
  }

  _empty(ctx, message) {
    // on a card of its own (it ran across the grid, the axes and their numbers), one sentence a line, clear of the
    // tool palette on the left
    ctx.save(); ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    ctx.font = '500 13px Inter, system-ui, sans-serif';
    const lines = String(message).split(/(?<=\.)\s+/).filter(Boolean);
    const maxW = Math.max(120, this.W - 200);
    const tw = Math.min(maxW, Math.max(...lines.map((t) => ctx.measureText(t).width)));
    const lh = 19, pw = tw + 32, ph = lines.length * lh + 18;
    const cx = Math.max(110 + pw / 2, this.W / 2), cy = this.H / 2 - 14;
    const x = cx - pw / 2, y = cy - ph / 2;
    ctx.fillStyle = 'rgba(255, 255, 255, .94)'; ctx.strokeStyle = '#d9d5ca'; ctx.lineWidth = 1;
    ctx.beginPath();
    if (ctx.roundRect) ctx.roundRect(x + 0.5, y + 0.5, pw, ph, 8); else ctx.rect(x + 0.5, y + 0.5, pw, ph);
    ctx.fill(); ctx.stroke();
    ctx.fillStyle = '#4a5753';
    lines.forEach((t, i) => ctx.fillText(t, cx, y + 9 + lh / 2 + i * lh, maxW));
    ctx.restore();
  }

  _grid(ctx, w, h) {
    const step = this.gridStep(), minor = step / 5;
    const [x0, y1] = this.s2w(0, 0), [x1, y0] = this.s2w(w, h);
    const line = (x, y, X, Y) => { ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(X, Y); ctx.stroke(); };
    ctx.lineWidth = 1;
    if (this.view.scale * minor > 7) {
      ctx.strokeStyle = '#f0ede5';
      for (let x = Math.ceil(x0 / minor) * minor; x <= x1; x += minor) { const [px] = this.w2s(x, 0); line(Math.round(px) + 0.5, 0, Math.round(px) + 0.5, h); }
      for (let y = Math.ceil(y0 / minor) * minor; y <= y1; y += minor) { const [, py] = this.w2s(0, y); line(0, Math.round(py) + 0.5, w, Math.round(py) + 0.5); }
    }
    ctx.strokeStyle = '#e2ded3';
    ctx.fillStyle = '#7d8884'; ctx.font = '10.5px Consolas, monospace';
    const dec = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    // P8: tick labels stay clear of the overlays on the canvas (tool palette, zoom buttons) and never read "-0.0"
    const tick = (v) => (Math.abs(v) < step / 2 ? 0 : v).toFixed(dec);
    const cr = this.cv.getBoundingClientRect();
    const boxes = [...(this.cv.parentElement?.querySelectorAll('.palette, .zoom-tools') || [])].filter((e) => e.offsetParent)
      .map((e) => { const r = e.getBoundingClientRect(); return [r.left - cr.left, r.top - cr.top, r.right - cr.left, r.bottom - cr.top]; });
    const under = (x, y, tw) => boxes.find(([l, t, r, b]) => x + tw > l - 2 && x < r + 2 && y > t - 2 && y - 11 < b + 2);
    for (let x = Math.ceil(x0 / step) * step; x <= x1; x += step) {
      const [px] = this.w2s(x, 0); line(Math.round(px) + 0.5, 0, Math.round(px) + 0.5, h);
      const s = tick(x);
      if (!under(px + 3, h - 6, ctx.measureText(s).width)) ctx.fillText(s, px + 3, h - 6);
    }
    for (let y = Math.ceil(y0 / step) * step; y <= y1; y += step) {
      const [, py] = this.w2s(0, y); line(0, Math.round(py) + 0.5, w, Math.round(py) + 0.5);
      const s = tick(y), tw = ctx.measureText(s).width, ov = under(4, py - 3, tw);
      ctx.fillText(s, ov ? ov[2] + 4 : 4, py - 3);
    }
    // axes
    ctx.strokeStyle = '#9aa39f'; ctx.lineWidth = 1.2;
    const [ax, ay] = this.w2s(0, 0);
    line(ax, 0, ax, h); line(0, ay, w, ay);
    ctx.fillStyle = '#4a5753'; ctx.font = '600 11px Inter, system-ui, sans-serif';
    ctx.fillText('x (chord) →', w - 84, ay - 6);
    ctx.save(); ctx.translate(ax + 14, 14); ctx.fillText('y (span) ↑', 0, 0); ctx.restore();
  }

  _poly(ctx, pts, sgn) {
    ctx.beginPath();
    pts.forEach(([x, y], i) => { const [px, py] = this.w2s(x, sgn * y); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); });
    ctx.closePath();
  }

  _surface(ctx, s, i, sgn, ghost, implicit = false) {
    const KIND_COL = { body: '#8c836c', wing: '#3f78a3', tail: '#4c9a5e', htail: '#4c9a5e', vtail: '#4c9a5e', canard: '#4c9a5e', fin: '#a57a3f', ventral: '#a57a3f' };
    const col = ghost ? (KIND_COL[s.kind] || '#7d8884') : SURF_COLORS[i % SURF_COLORS.length];
    const c = corners(s);
    // controls on this surface
    const isAero = this.stage !== 'structure';
    const ctrls = isAero ? this.m.controls.map((cc, k) => [cc, k]).filter(([cc]) => cc.surface === s.name) : [];
    if (isAero) for (const ctrl of (s.controls || [])) ctrls.push([{ ...ctrl, surface: s.name }, -1]);
    ctx.save();
    this._poly(ctx, c, sgn);
    ctx.fillStyle = col; ctx.globalAlpha *= ghost ? 0.07 : 0.12; ctx.fill();
    ctx.restore();
    // control boxes
    for (const [cc, k] of ctrls) {
      const boxes = controlBoxes(s, cc);
      ctx.save();
      const selC = this.sel && this.sel.kind === 'control' && this.sel.i === k;
      ctx.fillStyle = AMBER; ctx.globalAlpha *= selC ? 0.5 : 0.3;
      for (const [j, ii] of boxes) {
        const e0 = pfEta(s, j), e1 = pfEta(s, j + 1), x0 = pfXi(s, ii), x1 = pfXi(s, ii + 1);
        const q = [[e0, x0], [e1, x0], [e1, x1], [e0, x1]]
          .map(([e, xi]) => pfPoint(s, e, xi));
        this._poly(ctx, q, sgn); ctx.fill();
      }
      ctx.restore();
      // hinge line over eta0..eta1
      const a = pfPoint(s, cc.eta0, cc.hinge), b = pfPoint(s, cc.eta1, cc.hinge);
      const [ax, ay] = this.w2s(a[0], sgn * a[1]), [bx, by] = this.w2s(b[0], sgn * b[1]);
      ctx.strokeStyle = AMBER; ctx.lineWidth = selC ? 2.5 : 1.6; ctx.setLineDash([6, 4]);
      ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke(); ctx.setLineDash([]);
      if (sgn > 0) {
        ctx.fillStyle = AMBER; ctx.font = '600 11px Inter, system-ui, sans-serif';
        const t = pfPoint(s, 0.5 * (cc.eta0 + cc.eta1), 1);
        const [tx, ty] = this.w2s(t[0], t[1]);
        ctx.fillText(cc.name, tx + 6, ty + 4);
      }
    }
    // box grid
    if (isAero && this.showBoxes && s.nchord > 0 && s.nspan > 0 && s.nchord * s.nspan < 20000) {
      ctx.save();
      ctx.strokeStyle = col; ctx.globalAlpha *= 0.4; ctx.lineWidth = 0.7;
      ctx.beginPath();
      for (let i2 = 1; i2 < s.nchord; i2++) {
        const a = pfPoint(s, 0, pfXi(s, i2)), b = pfPoint(s, 1, pfXi(s, i2));
        const [ax, ay] = this.w2s(a[0], sgn * a[1]), [bx, by] = this.w2s(b[0], sgn * b[1]);
        ctx.moveTo(ax, ay); ctx.lineTo(bx, by);
      }
      for (let j = 1; j < pfSpan(s); j++) {
        const a = pfPoint(s, pfEta(s, j), 0), b = pfPoint(s, pfEta(s, j), 1);
        const [ax, ay] = this.w2s(a[0], sgn * a[1]), [bx, by] = this.w2s(b[0], sgn * b[1]);
        ctx.moveTo(ax, ay); ctx.lineTo(bx, by);
      }
      ctx.stroke();
      ctx.restore();
    }
    // outline
    this._poly(ctx, c, sgn);
    const selS = !ghost && this.sel && this.sel.kind === 'surface' && this.sel.i === i;
    const hovS = this.hover && ((this.hover.kind === 'surface' && !ghost && this.hover.i === i) || (this.hover.kind === 'ghost' && ghost && this.hover.i === i));
    ctx.strokeStyle = col; ctx.lineWidth = selS ? 2.6 : hovS ? 2 : 1.5;
    if (ghost) ctx.setLineDash([5, 4]);
    ctx.stroke(); ctx.setLineDash([]);
    // quarter-chord line
    if (sgn > 0) {
      const a = pfPoint(s, 0, 0.25), b = pfPoint(s, 1, 0.25);
      const [ax, ay] = this.w2s(a[0], a[1]), [bx, by] = this.w2s(b[0], b[1]);
      ctx.strokeStyle = col; ctx.globalAlpha *= 0.5; ctx.lineWidth = 1; ctx.setLineDash([2, 3]);
      ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke(); ctx.setLineDash([]);
      ctx.globalAlpha = 1;
      // a deck's CAERO cards often come by the dozen (wing, elevons, tails): their name alone, at the middle of the
      // surface, so the labels do not pile up at the shared root (the side card already says they are deck panels)
      const mid = s.fromDeck ? pfPoint(s, 0.5, 0.5) : null;
      const [lx, ly] = mid ? this.w2s(mid[0], mid[1]) : this.w2s(s.rle[0] + s.rc / 2, s.rle[1]);
      ctx.fillStyle = ghost ? '#4a5753' : col; ctx.font = '600 12px Inter, system-ui, sans-serif';
      const label = s.generated ? (s.fromDeck ? s.name : s.kind ? s.name : `${s.name} · from structure nodes`) : implicit ? 'From structural plate' : ghost ? `${s.name} · preset` : s.name;
      // surfaces that start at the same place (a fin seen from above lies on its wing root) would print their
      // labels over each other: a label that meets an earlier one goes one line further down
      const tw = ctx.measureText(label).width;
      let y = mid ? ly + 4 : ly + 16;
      const hit = (q) => Math.abs(q.x - lx) < (q.w + tw) / 2 + 6 && Math.abs(q.y - y) < 15;
      for (let k = 0; k < 6 && (this._labels || []).some(hit); k++) y += 16;
      (this._labels || (this._labels = [])).push({ x: lx, y, w: tw });
      ctx.textAlign = 'center'; ctx.fillText(label, lx, y); ctx.textAlign = 'left';
    }
  }

  _plate(ctx, sgn) {
    const p = this.plate();
    if (!p) return;
    const c = corners(p);
    this._poly(ctx, c, sgn); ctx.fillStyle = 'rgba(63,111,145,.12)'; ctx.fill();
    if (sgn > 0 && this.showBoxes && p.nchord + p.nspan < 2000) {
      // FE grid
      ctx.save();
      ctx.strokeStyle = BLUE; ctx.globalAlpha *= 0.35; ctx.lineWidth = 0.7; ctx.setLineDash([1.5, 2.5]);
      ctx.beginPath();
      for (let i = 1; i < p.nchord; i++) {
        const a = pfPoint(p, 0, i / p.nchord), b = pfPoint(p, 1, i / p.nchord);
        const [ax, ay] = this.w2s(a[0], a[1]), [bx, by] = this.w2s(b[0], b[1]); ctx.moveTo(ax, ay); ctx.lineTo(bx, by);
      }
      for (let j = 1; j < p.nspan; j++) {
        const a = pfPoint(p, j / p.nspan, 0), b = pfPoint(p, j / p.nspan, 1);
        const [ax, ay] = this.w2s(a[0], a[1]), [bx, by] = this.w2s(b[0], b[1]); ctx.moveTo(ax, ay); ctx.lineTo(bx, by);
      }
      ctx.stroke(); ctx.restore();
    }
    this._poly(ctx, c, sgn);
    const selP = this.sel && this.sel.kind === 'plate';
    ctx.strokeStyle = BLUE; ctx.lineWidth = selP ? 2.6 : 1.6; ctx.stroke();
    if (sgn > 0) {
      const [lx, ly] = this.w2s(p.tle[0] + p.tc / 2, p.tle[1]);
      ctx.fillStyle = BLUE; ctx.font = '600 11.5px Inter, system-ui, sans-serif'; ctx.textAlign = 'center';
      if (!selP) ctx.fillText(`Structural plate · ${p.nchord} × ${p.nspan}`, lx, ly - 12);
      ctx.textAlign = 'left';
    }
  }

  _clamp(ctx, w) {
    const p = this.plate(); if (!p) return;
    const raw = String(this.m.values.clamp ?? 'y, 0.0').trim().toLowerCase();
    if (raw === 'none' || raw === 'free') return;
    const parts = splitList(raw);
    if (parts[0] !== 'y') return;
    const yv = num(parts[1], 0);
    // A12: the clamp spans the plate's chord at that span station, not the whole planform's x range
    const dy = p.tle[1] - p.rle[1];
    const t = Math.abs(dy) > 1e-12 ? Math.min(1, Math.max(0, (yv - p.rle[1]) / dy)) : 0;
    const xle = p.rle[0] + t * (p.tle[0] - p.rle[0]), c = p.rc + t * (p.tc - p.rc);
    const x0 = xle - 0.04 * c, x1 = xle + 1.04 * c;
    const [ax, ay] = this.w2s(x0, yv), [bx] = this.w2s(x1, yv);
    ctx.strokeStyle = INK; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, ay); ctx.stroke();
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (let x = Math.max(-7, ax); x < Math.min(w + 7, bx); x += 7) { ctx.moveTo(x, ay); ctx.lineTo(x - 6, ay + 7); }
    ctx.stroke();
    ctx.fillStyle = INK; ctx.font = '10.5px Inter, system-ui, sans-serif'; ctx.fillText('clamp', bx + 4, ay + 4);
  }

  _stations(ctx) {
    this.m.stations.forEach((st, i) => {
      const [px, py] = this.w2s(st.p[0], st.p[1]);
      const sel = this.sel && this.sel.kind === 'station' && this.sel.i === i;
      // axis arrow (projected)
      const L = 28, ax = st.a[0], ay = st.a[1], n = Math.hypot(ax, ay);
      if (n > 1e-9) {
        // A53: a station is a cut: the trace of the cut plane (normal to the axis) across the plan, dashed
        const ux = -(ay / n), uy = -(ax / n), C = 90;
        ctx.save(); ctx.strokeStyle = '#6a4ce2'; ctx.globalAlpha = 0.55; ctx.lineWidth = 1; ctx.setLineDash([5, 4]);
        ctx.beginPath(); ctx.moveTo(px - ux * C, py - uy * C); ctx.lineTo(px + ux * C, py + uy * C); ctx.stroke(); ctx.restore();
        const ex = px + (ax / n) * L, ey = py - (ay / n) * L;
        ctx.strokeStyle = '#6a4ce2'; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.moveTo(px, py); ctx.lineTo(ex, ey); ctx.stroke();
        const ang = Math.atan2(ey - py, ex - px);
        ctx.beginPath(); ctx.moveTo(ex, ey);
        ctx.lineTo(ex - 7 * Math.cos(ang - 0.4), ey - 7 * Math.sin(ang - 0.4));
        ctx.lineTo(ex - 7 * Math.cos(ang + 0.4), ey - 7 * Math.sin(ang + 0.4)); ctx.closePath();
        ctx.fillStyle = '#6a4ce2'; ctx.fill();
      }
      const r = sel ? 8 : 6;
      ctx.beginPath(); ctx.moveTo(px, py - r); ctx.lineTo(px + r, py); ctx.lineTo(px, py + r); ctx.lineTo(px - r, py); ctx.closePath();
      ctx.fillStyle = '#6a4ce2'; ctx.fill(); ctx.strokeStyle = '#fbfaf6'; ctx.lineWidth = 2; ctx.stroke();
      ctx.fillStyle = INK; ctx.font = '600 11px Inter, system-ui, sans-serif';
      // stations at one point (wing root and fin root): their names go one above the other
      const under = this.m.stations.slice(0, i).filter((o) => {
        const [ox, oy] = this.w2s(o.p[0], o.p[1]);
        return Math.abs(ox - px) < 12 && Math.abs(oy - py) < 12;
      }).length;
      ctx.fillText(st.name, px + 10, py - 8 - 13 * under);
    });
  }

  /** Handles of the selected object: [{id, x, y}] in world coordinates. */
  handles() {
    const s = this.sel; if (!s || !this.m) return [];
    let pf = null;
    if (s.kind === 'surface') pf = this.m.surfaces[s.i];
    else if (s.kind === 'plate') pf = this.plate();
    if (pf) {
      const c = corners(pf);
      return [{ id: 'rle', x: c[0][0], y: c[0][1] }, { id: 'tle', x: c[1][0], y: c[1][1] },
        { id: 'tte', x: c[2][0], y: c[2][1] }, { id: 'rte', x: c[3][0], y: c[3][1] },
        { id: 'tipmid', x: 0.5 * (c[1][0] + c[2][0]), y: c[1][1], round: true },
        { id: 'sweep', x: 0.5 * (c[0][0] + c[1][0]), y: 0.5 * (c[0][1] + c[1][1]), round: true }];
    }
    if (s.kind === 'control') {
      const c = this.m.controls[s.i]; if (!c) return [];
      const sf = this.aeroSurfaces().find((q) => q.name === c.surface); if (!sf) return [];
      const em = 0.5 * (c.eta0 + c.eta1);
      const h = pfPoint(sf, em, c.hinge), a = pfPoint(sf, c.eta0, 0.5 * (1 + c.hinge)), b = pfPoint(sf, c.eta1, 0.5 * (1 + c.hinge));
      return [{ id: 'hinge', x: h[0], y: h[1] }, { id: 'eta0', x: a[0], y: a[1] }, { id: 'eta1', x: b[0], y: b[1] }];
    }
    return [];
  }

  _selection(ctx) {
    let tip = null;
    for (const hd of this.handles()) {
      const [px, py] = this.w2s(hd.x, hd.y);
      const hot = this.hover && this.hover.handle === hd.id;
      ctx.fillStyle = hot ? '#ccf48d' : '#fff'; ctx.strokeStyle = hd.round ? AMBER : GREEN; ctx.lineWidth = 1.6;
      ctx.beginPath();
      if (hd.round) ctx.arc(px, py, HANDLE + 0.5, 0, 2 * Math.PI); else ctx.rect(px - HANDLE, py - HANDLE, 2 * HANDLE, 2 * HANDLE);
      ctx.fill(); ctx.stroke();
      if (hot) tip = [px, py, HANDLE_LABEL[hd.id]];
    }
    if (tip && tip[2]) {
      ctx.save(); ctx.font = '600 11.5px Inter, system-ui, sans-serif';
      const tw = ctx.measureText(tip[2]).width + 14;
      const x = Math.min(this.W - tw - 6, Math.max(6, tip[0] + 12)), y = Math.max(6, tip[1] - 30);
      ctx.fillStyle = 'rgba(18,40,32,.92)'; ctx.beginPath();
      if (ctx.roundRect) ctx.roundRect(x, y, tw, 20, 4); else ctx.rect(x, y, tw, 20);
      ctx.fill(); ctx.fillStyle = '#fff'; ctx.fillText(tip[2], x + 7, y + 14); ctx.restore();
    }
  }

  /** Planform being edited (selected surface or plate), or null. */
  _selPf() {
    const s = this.sel; if (!s || !this.m) return null;
    if (s.kind === 'surface') return this.m.surfaces[s.i] || null;
    if (s.kind === 'plate') return this.plate();
    return null;
  }

  /** CAD-style dimension labels around the selected planform. Click one to type an exact value. */
  _dims(ctx) {
    const pf = this._selPf(); if (!pf) return;
    const d = pfDims(pf);
    const c = corners(pf);
    const [rx0, ry] = this.w2s(c[0][0], c[0][1]), [rx1] = this.w2s(c[3][0], c[3][1]);
    const [tx0, ty] = this.w2s(c[1][0], c[1][1]), [tx1] = this.w2s(c[2][0], c[2][1]);
    const GAP = 26;
    const lab = (key, text, value, cx, cy) => {
      ctx.font = '600 11.5px Inter, system-ui, sans-serif';
      const w = ctx.measureText(text).width + 16, h = 20;
      const x = cx - w / 2, y = cy - h / 2;
      const hot = this._dimHover === key;
      ctx.fillStyle = hot ? '#ccf48d' : '#fff'; ctx.strokeStyle = AMBER; ctx.lineWidth = 1.3;
      ctx.beginPath(); if (ctx.roundRect) ctx.roundRect(x, y, w, h, 10); else ctx.rect(x, y, w, h); ctx.fill(); ctx.stroke();
      ctx.fillStyle = INK; ctx.textAlign = 'center'; ctx.fillText(text, cx, cy + 4); ctx.textAlign = 'left';
      this._dimBoxes.push({ key, x, y, w, h, value });
    };
    const line = (x0, y0, x1, y1) => { ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.stroke(); };
    ctx.save(); ctx.strokeStyle = AMBER; ctx.lineWidth = 1; ctx.setLineDash([]);
    // root chord below the root edge
    const side = Math.sign(ry - ty) || 1;
    const yr = ry + side * GAP;
    line(rx0, ry + side * 4, rx0, yr + side * 5); line(rx1, ry + side * 4, rx1, yr + side * 5); line(rx0, yr, rx1, yr);
    lab('rc', `Root ${fmt(d.rc, 4)} m`, d.rc, (rx0 + rx1) / 2, yr);
    // tip chord above the tip edge
    const yt = ty - side * GAP;
    line(tx0, ty - side * 4, tx0, yt - side * 5); line(tx1, ty - side * 4, tx1, yt - side * 5); line(tx0, yt, tx1, yt);
    lab('tc', `Tip ${fmt(d.tc, 4)} m`, d.tc, (tx0 + tx1) / 2, yt);
    if (pfVertical(pf)) { ctx.restore(); return; }     // a fin is seen edge-on here: its span and sweep are not in this view
    // span to the right of the planform
    const xs = Math.max(rx1, tx1) + GAP + 10;
    line(rx1 + 4, ry, xs + 5, ry); line(tx1 + 4, ty, xs + 5, ty); line(xs, ry, xs, ty);
    lab('span', `Span ${fmt(Math.abs(d.span), 4)} m`, Math.abs(d.span), xs, (ry + ty) / 2);
    // sweep at the leading edge
    const lx = (rx0 + tx0) / 2 - GAP - 30, ly = (ry + ty) / 2;
    lab('sweep', `LE sweep ${fdeg(d.sweep)}\u00b0`, d.sweep, lx, ly);
    ctx.restore();
  }

  _dimAt(px, py) {
    return this._dimBoxes.find((b) => px >= b.x && px <= b.x + b.w && py >= b.y && py <= b.y + b.h) || null;
  }

  /** Inline editor over a dimension label. Enter / click away applies, Esc cancels. */
  editDim(box) {
    const pf = this._selPf(); if (!pf) return;
    this._closeDim(false);
    const inp = document.createElement('input');
    inp.className = 'dim-input'; inp.type = 'text'; inp.value = String(r6(box.value));
    inp.inputMode = 'decimal';
    inp.style.left = `${Math.max(2, Math.min(this.W - 120, box.x + box.w / 2 - 60))}px`;
    inp.style.top = `${Math.max(2, Math.min(this.H - 30, box.y - 2))}px`;
    const unit = box.key === 'sweep' ? 'degrees' : 'metres';
    inp.setAttribute('aria-label', `${dimNames[box.key]} in ${unit}`);
    inp.title = `${dimNames[box.key]} (${unit}). Enter applies, Esc cancels.`;
    this._dimInput = { inp, key: box.key, done: false };
    inp.addEventListener('keydown', (e) => {
      e.stopPropagation();
      if (e.key === 'Enter') { e.preventDefault(); this._closeDim(true); }
      else if (e.key === 'Escape') { e.preventDefault(); this._closeDim(false); }
    });
    inp.addEventListener('blur', () => this._closeDim(true));
    this.wrap.append(inp);
    inp.focus(); inp.select();
  }
  _closeDim(apply) {
    const d = this._dimInput; if (!d || d.done) return;
    d.done = true; this._dimInput = null;
    const raw = d.inp.value.trim();
    const v = raw ? Number(raw.replace(',', '.')) : NaN;
    d.inp.remove();
    if (!apply) { this.render(); return; }
    const pf = this._selPf(); if (!pf) return;
    const isPlate = this.sel.kind === 'plate';
    const target = isPlate ? getPlate(this.m) : pf;
    const before = pfDims(target);
    if (!pfApplyDim(target, d.key, v)) {
      this.opts.onError?.(d.key === 'sweep' ? 'Enter a sweep between −89° and 89°.' : `Enter a positive ${dimNames[d.key].toLowerCase()} in metres.`);
      this.render(); return;
    }
    if (pfDims(target)[d.key] === before[d.key]) { this.render(); return; }
    if (isPlate) { followPlateClamp(this.m.values, pf, target); setPlate(this.m, target); }
    this.render();
    if (this.opts.onChange) this.opts.onChange(isPlate ? 'plate' : 'surface', false);
  }

  _drawPreview(ctx) {
    if (this.tool === 'select' || !this.mouse) return;
    const b = this._sketchPoint(this.mouse);
    const col = this.stage === 'structure' ? BLUE : this.tool === 'control' ? AMBER : GREEN;
    if (!this.draw) {
      // snapped crosshair so the first corner lands where the cursor says
      const [cx, cy] = this.w2s(...b);
      ctx.save(); ctx.strokeStyle = col; ctx.lineWidth = 1;
      ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(cx, 0); ctx.lineTo(cx, this.H); ctx.moveTo(0, cy); ctx.lineTo(this.W, cy); ctx.stroke();
      ctx.setLineDash([]); ctx.beginPath(); ctx.arc(cx, cy, 4, 0, 2 * Math.PI); ctx.stroke(); ctx.restore();
      return;
    }
    if (this.tool === 'outline') { this._outlinePreview(ctx, b, col); return; }
    const a = this.draw.pts[0];
    const [x0, y0] = this.w2s(a[0], a[1]), [x1, y1] = this.w2s(b[0], b[1]);
    {
      const lw = Math.abs(b[0] - a[0]), lh = Math.abs(b[1] - a[1]);
      ctx.save(); ctx.font = '600 11.5px Inter, system-ui, sans-serif';
      const txt = `chord ${fmt(lw, 4)} m  \u00d7  span ${fmt(lh, 4)} m`;
      const tw = ctx.measureText(txt).width + 14;
      const tx = Math.min(this.W - tw - 6, Math.max(6, (x0 + x1) / 2 - tw / 2)), ty = Math.max(6, Math.min(y0, y1) - 28);
      ctx.fillStyle = 'rgba(18,40,32,.92)'; ctx.beginPath(); if (ctx.roundRect) ctx.roundRect(tx, ty, tw, 20, 4); else ctx.rect(tx, ty, tw, 20); ctx.fill();
      ctx.fillStyle = '#fff'; ctx.fillText(txt, tx + 7, ty + 14); ctx.restore();
    }
    ctx.save();
    ctx.fillStyle = col; ctx.globalAlpha = 0.1;
    ctx.fillRect(Math.min(x0, x1), Math.min(y0, y1), Math.abs(x1 - x0), Math.abs(y1 - y0));
    ctx.globalAlpha = 1; ctx.strokeStyle = col; ctx.lineWidth = 1.6; ctx.setLineDash([5, 4]);
    ctx.strokeRect(Math.min(x0, x1), Math.min(y0, y1), Math.abs(x1 - x0), Math.abs(y1 - y0));
    ctx.setLineDash([]);
    for (const [x, y] of [[x0, y0], [x1, y1]]) { ctx.beginPath(); ctx.arc(x, y, 4, 0, 2 * Math.PI); ctx.fillStyle = col; ctx.fill(); }
    ctx.restore();
  }

  _sketchPoint([x, y]) {
    const pts = this.draw?.pts || [];
    const chordStart = this.tool === 'outline' && pts.length % 2 ? pts[pts.length - 1] : null;
    return [this.snapVal(x), chordStart ? chordStart[1] : this.snapVal(y)];
  }

  _outlinePreview(ctx, point, color) {
    const pts = this.draw.pts;
    const [root, rootEnd, tip] = pts;
    const xy = tip || point;
    const tipEnd = tip ? point : [xy[0] + (rootEnd ? rootEnd[0] - root[0] : 0), xy[1]];
    const poly = rootEnd ? [root, rootEnd, tipEnd, xy] : [root, point];
    ctx.save();
    ctx.beginPath();
    poly.forEach((p, i) => {
      const [x, y] = this.w2s(...p);
      if (i) ctx.lineTo(x, y); else ctx.moveTo(x, y);
    });
    if (rootEnd) { ctx.closePath(); ctx.fillStyle = color; ctx.globalAlpha = .12; ctx.fill(); ctx.globalAlpha = 1; }
    ctx.strokeStyle = color; ctx.lineWidth = 2; ctx.setLineDash([6, 4]); ctx.stroke(); ctx.setLineDash([]);
    ctx.fillStyle = color;
    for (const p of pts) {
      const [x, y] = this.w2s(...p);
      ctx.beginPath(); ctx.arc(x, y, 4, 0, 2 * Math.PI); ctx.fill();
    }
    const [px, py] = this.w2s(...point);
    ctx.beginPath(); ctx.arc(px, py, 5, 0, 2 * Math.PI); ctx.fillStyle = '#fff'; ctx.fill(); ctx.stroke();
    const value = pts.length === 2 ? Math.abs(point[1] - root[1]) : point[0] - (tip || root)[0];
    const label = `${['Root chord', 'Span', 'Tip chord'][pts.length - 1]} ${fmt(value, 4)} m`;
    ctx.font = '600 11.5px Inter, system-ui, sans-serif';
    const w = ctx.measureText(label).width + 14;
    const lx = Math.max(4, Math.min(px + 12, this.W - w - 4)), ly = Math.max(4, Math.min(py - 28, this.H - 24));
    ctx.fillStyle = '#122820'; ctx.fillRect(lx, ly, w, 21);
    ctx.fillStyle = '#fff'; ctx.fillText(label, lx + 7, ly + 14);
    ctx.restore();
  }

  _markOutline(point) {
    if (!this.draw) this.draw = { pts: [] };
    const pts = this.draw.pts;
    if (pts.length % 2 && point[0] <= pts[pts.length - 1][0]) {
      this.opts.onError?.('Place the trailing edge to the right of its leading edge.'); return;
    }
    if (pts.length === 2 && point[1] === pts[0][1]) {
      this.opts.onError?.('Move the tip above or below the root to give the planform a span.'); return;
    }
    pts.push(point);
    if (pts.length < 4) { this._hint(); this.render(); return; }
    const [r, re, t, te] = pts;
    this._addPlanform({ rle: [...r, 0], rc: r6(re[0] - r[0]), tle: [...t, 0], tc: r6(te[0] - t[0]) });
  }

  _hint() {
    let t = '';
    const wing = this.stage === 'structure' ? 'plate' : 'wing';
    if (this.tool === 'outline') {
      const n = this.draw?.pts.length || 0;
      t = `Step ${n + 1} of 4 · ${outlineSteps[n]} Esc cancels.`;
    } else if (this.tool === 'draw' || this.tool === 'drawPlate') {
      t = this.draw
        ? 'Step 2 of 2 · Release or click the opposite corner. Esc cancels.'
        : this.tool === 'drawPlate' && this.plate()
          ? 'The plate is drawn. Drag a new rectangle to replace it, or press V and drag its corners.'
          : `Step 1 of 2 · Drag a rectangle or click two opposite corners for the ${wing}.`;
    } else if (this.tool === 'control') {
      t = this.draw ? 'Step 2 of 2 - release at the opposite corner. The control surface runs from the hinge (front edge of your box) to the trailing edge. Esc cancels.'
        : 'Step 1 of 2 - press inside a wing and drag a box: the box sets the span range and the hinge line of the control surface.';
    } else if (this.tool === 'station') t = 'Click a point on the wing to place a load station (loads are cut by the plane normal to +y). Esc: back to Select';
    else if (this._selPf() && pfVertical(this._selPf())) t = 'A fin is seen edge-on in the plan. Switch to 3D, or type its numbers in the panel on the right.';
    else if (this._selPf()) t = 'Drag a corner to reshape. Click a dimension for an exact value.';
    else t = 'Click a shape to select it - drag empty space to pan - wheel to zoom';
    if (this.opts.onHint) this.opts.onHint(t);
  }

  // ------------------------------------------------------------ hit testing
  hit(px, py) {
    if (!this.m) return null;
    const [x, y] = this.s2w(px, py);
    for (const hd of this.handles()) {
      const [hx, hy] = this.w2s(hd.x, hd.y);
      if (Math.abs(hx - px) <= HANDLE + 2 && Math.abs(hy - py) <= HANDLE + 2) return { ...this.sel, handle: hd.id };
    }
    if (this.stage === 'structure') {
      const p0 = this.plate();
      return p0 && inPoly(corners(p0), x, y) ? { kind: 'plate' } : null;
    }
    for (let i = this.m.stations.length - 1; i >= 0; i--) {
      const [sx, sy] = this.w2s(this.m.stations[i].p[0], this.m.stations[i].p[1]);
      if (Math.hypot(sx - px, sy - py) < 9) return { kind: 'station', i };
    }
    for (let k = this.m.controls.length - 1; k >= 0; k--) {
      const c = this.m.controls[k];
      const sf = this.aeroSurfaces().find((q) => q.name === c.surface); if (!sf) continue;
      const poly = [pfPoint(sf, c.eta0, c.hinge), pfPoint(sf, c.eta1, c.hinge), pfPoint(sf, c.eta1, 1), pfPoint(sf, c.eta0, 1)];
      if (inPoly(poly, x, y)) return { kind: 'control', i: k };
    }
    for (let i = this.m.surfaces.length - 1; i >= 0; i--) if (inPoly(corners(this.m.surfaces[i]), x, y)) return { kind: 'surface', i };
    if (this.m.surfaces.length) return null;
    const p = this.plate();
    if (p && orientIdentity(orientFromValues(this.m.values)) && inPoly(corners(p), x, y)) return { kind: 'plate' };
    const g = this.ghosts();
    for (let i = g.length - 1; i >= 0; i--) if (inPoly(corners(g[i]), x, y)) return { kind: 'ghost', i };
    if (!g.length && !p) {
      for (let i = this.generated.length - 1; i >= 0; i--) if (inPoly(corners(this.generated[i]), x, y)) return { kind: 'generated', i };
    }
    return null;
  }

  // ------------------------------------------------------------ editing
  _apply(drag, wx, wy) {
    const o = drag.orig;
    const sx = this.snapVal(wx), sy = this.snapVal(wy);
    const sel = drag.target;
    if (sel.kind === 'station') {
      const st = this.m.stations[sel.i];
      st.p[0] = this.snapVal(o.p[0] + wx - drag.x0); st.p[1] = this.snapVal(o.p[1] + wy - drag.y0);
      return 'station';
    }
    if (sel.kind === 'control') {
      const c = this.m.controls[sel.i];
      const sf = this.aeroSurfaces().find((q) => q.name === c.surface); if (!sf) return null;
      const dy = sf.tle[1] - sf.rle[1];
      const eta = Math.abs(dy) > 1e-12 ? (wy - sf.rle[1]) / dy : 0;
      const cl = (v) => Math.max(0, Math.min(1, r6(Math.round(v * 200) / 200)));
      if (drag.handle === 'hinge' || !drag.handle) {
        const e = Math.max(0, Math.min(1, eta));
        const le = pfPoint(sf, e, 0), ch = sf.rc + e * (sf.tc - sf.rc);
        c.hinge = Math.min(0.98, Math.max(0.02, cl((wx - le[0]) / ch)));
      } else if (drag.handle === 'eta0') c.eta0 = Math.min(cl(eta), c.eta1 - 0.005);
      else if (drag.handle === 'eta1') c.eta1 = Math.max(cl(eta), c.eta0 + 0.005);
      return 'control';
    }
    const isPlate = sel.kind === 'plate';
    const s = isPlate ? getPlate(this.m) : this.m.surfaces[sel.i];
    if (!s) return null;
    const minC = 1e-6;
    const side = Math.sign(o.tle[1] - o.rle[1]) || 1;
    const rootY = r6(side * Math.min(side * sy, side * o.tle[1] - minC));
    const tipY = r6(side * Math.max(side * sy, side * o.rle[1] + minC));
    if (!drag.handle) {
      const dx = this.snapVal(o.rle[0] + wx - drag.x0) - o.rle[0];
      const dy = this.snapVal(o.rle[1] + wy - drag.y0) - o.rle[1];
      s.rle = [r6(o.rle[0] + dx), r6(o.rle[1] + dy), o.rle[2]];
      s.tle = [r6(o.tle[0] + dx), r6(o.tle[1] + dy), o.tle[2]];
    } else if (drag.handle === 'rle') {
      const te = o.rle[0] + o.rc;
      const x = Math.min(sx, te - minC);
      s.rle = [x, rootY, o.rle[2]]; s.rc = r6(te - x);
    } else if (drag.handle === 'rte') {
      s.rc = r6(Math.max(minC, sx - o.rle[0])); s.rle = [o.rle[0], rootY, o.rle[2]];
    } else if (drag.handle === 'tle') {
      const te = o.tle[0] + o.tc;
      const x = Math.min(sx, te - minC);
      s.tle = [x, tipY, o.tle[2]]; s.tc = r6(te - x);
    } else if (drag.handle === 'tte') {
      s.tc = r6(Math.max(minC, sx - o.tle[0])); s.tle = [o.tle[0], tipY, o.tle[2]];
    } else if (drag.handle === 'tipmid') {
      s.tle = [o.tle[0], tipY, o.tle[2]];
    } else if (drag.handle === 'sweep') {
      s.tle = [r6(2 * sx - o.rle[0]), o.tle[1], o.tle[2]];
    }
    if (isPlate) {
      if (Object.hasOwn(this.model.values, 'clamp')) this.m.values.clamp = this.model.values.clamp;
      else delete this.m.values.clamp;
      followPlateClamp(this.m.values, o, s);
      setPlate(this.m, s);
      return 'plate';
    }
    return 'surface';
  }

  _bind() {
    const c = this.cv;
    const pos = (e) => { const b = c.getBoundingClientRect(); return [e.clientX - b.left, e.clientY - b.top]; };
    c.addEventListener('contextmenu', (e) => e.preventDefault());
    c.addEventListener('pointerdown', (e) => {
      if (!e.isPrimary) return;
      const [px, py] = pos(e);
      c.setPointerCapture(e.pointerId);
      const pan = () => { this.drag = { pan: true, px, py, ox: this.view.ox, oy: this.view.oy }; c.style.cursor = 'grabbing'; };
      if (e.button === 1 || e.button === 2) { e.preventDefault(); pan(); return; }
      const [wx, wy] = this.s2w(px, py);
      this.mouse = [wx, wy];
      if (this.tool === 'select') {
        const d = this._dimAt(px, py);
        if (d) { this._dimDown = d; return; }
      }
      if (this.tool === 'outline') { this._markOutline(this._sketchPoint(this.mouse)); return; }
      if (this.tool === 'draw' || this.tool === 'drawPlate' || this.tool === 'control') {
        const p = [this.snapVal(wx), this.snapVal(wy)];
        if (!this.draw) { this.draw = { pts: [p], px, py, down: true, dragged: false }; this._hint(); this.render(); return; }
        this._finishRect(p);
        return;
      }
      if (this.tool === 'station') {
        if (this.opts.onAdd) this.opts.onAdd('station', { name: '', p: [this.snapVal(wx), this.snapVal(wy), 0], a: [0, 1, 0] });
        return;
      }
      const h = this.hit(px, py);
      if (h && (h.kind === 'plate' || members[h.kind])) {
        const same = this.sel && h.kind === this.sel.kind && h.i === this.sel.i;
        if (!same) this.select({ kind: h.kind, i: h.i }, true);
        const target = { kind: h.kind, i: h.i };
        const preview = { ...this.model };
        const list = members[h.kind];
        const orig = list ? this.model[list][h.i] : getPlate(this.model);
        if (list) { preview[list] = [...this.model[list]]; preview[list][h.i] = structuredClone(orig); }
        else preview.values = { ...this.model.values };
        this.drag = { target, handle: h.handle, preview, orig, px, py, x0: wx, y0: wy, moved: false };
      } else {
        if (h) this.select(h, true);
        else if (this.sel) this.select(null, true);
        pan();
      }
    });
    c.addEventListener('pointermove', (e) => {
      if (!e.isPrimary) return;
      const drag = this.drag;
      const [px, py] = pos(e);
      const [wx, wy] = this.s2w(px, py);
      this.mouse = [wx, wy];
      this.opts.onCursor?.(...(this.tool === 'select' ? this.mouse : this._sketchPoint(this.mouse)));
      if (this.draw && this.draw.down && Math.hypot(px - this.draw.px, py - this.draw.py) > 4) this.draw.dragged = true;
      if (this.tool === 'select' && !drag) {
        const dh = this._dimAt(px, py);
        const k = dh ? dh.key : null;
        if (k !== this._dimHover) { this._dimHover = k; c.style.cursor = k ? 'text' : 'default'; this.render(); }
        if (dh) return;
      }
      if (drag && drag.pan) {
        this.view.ox = drag.ox + px - drag.px; this.view.oy = drag.oy + py - drag.py;
        this.render(); return;
      }
      if (drag) {
        if (!drag.moved && Math.hypot(px - drag.px, py - drag.py) < 3) return;
        drag.moved = true;
        this._apply(drag, wx, wy);
        c.style.cursor = 'grabbing';
        this.render();
        return;
      }
      if (this.tool !== 'select') { this.render(); return; }
      if (this.tool === 'select') {
        const h = this.hit(px, py);
        const key = (x) => (x ? `${x.kind}:${x.i}:${x.handle || ''}` : '');
        if (key(h) !== key(this.hover)) {
          this.hover = h;
          c.style.cursor = h?.handle === 'sweep' ? 'ew-resize' : h?.handle === 'tipmid' ? 'ns-resize' : h ? 'grab' : 'default';
          this.render();
        }
      }
    });
    c.addEventListener('pointerup', (e) => {
      if (!e.isPrimary) return;
      const drag = this.drag;
      if (this._dimDown) {
        const d = this._dimDown; this._dimDown = null;
        const [qx, qy] = pos(e);
        const hit = this._dimAt(qx, qy);
        if (hit && hit.key === d.key) setTimeout(() => this.editDim(hit), 0);
        return;
      }
      if (this.draw && this.draw.down) {
        this.draw.down = false;
        if (this.draw.dragged) { const [qx, qy] = pos(e); const [wx, wy] = this.s2w(qx, qy); this._finishRect([this.snapVal(wx), this.snapVal(wy)]); }
      }
      if (drag?.moved) {
        this._apply(drag, ...this.s2w(...pos(e)));
        const { kind, i } = drag.target;
        const list = members[kind];
        if (list) Object.assign(this.model[list][i], drag.preview[list][i]);
        else {
          const plate = getPlate(drag.preview);
          followPlateClamp(this.model.values, drag.orig, plate);
          setPlate(this.model, plate);
        }
      }
      this.drag = null;
      if (drag) {
        c.style.cursor = this.tool === 'select' ? 'default' : 'crosshair';
        if (drag.moved) this.opts.onChange?.(drag.target.kind, false);
        this.render();
      }
    });
    c.addEventListener('pointerleave', () => { this.mouse = null; this.hover = null; this._dimHover = null; this.opts.onCursor?.(); this.render(); });
    const interrupt = (e) => {
      if (e.isPrimary && (this.drag || this.draw?.down || this._dimDown)) this.cancelDraw();
    };
    c.addEventListener('pointercancel', interrupt);
    c.addEventListener('lostpointercapture', interrupt);
    c.addEventListener('dblclick', (e) => {
      const [px, py] = pos(e);
      const h = this.hit(px, py);
      if (h && h.kind === 'ghost' && this.opts.onConvertGhosts) this.opts.onConvertGhosts();
    });
    c.addEventListener('wheel', (e) => {
      e.preventDefault();
      const [px, py] = pos(e);
      const [wx, wy] = this.s2w(px, py);
      const f = Math.exp(-e.deltaY * 0.0015);
      this.view.scale = Math.max(1e-2, Math.min(1e6, this.view.scale * f));
      this.view.ox = px - wx * this.view.scale; this.view.oy = py + wy * this.view.scale;
      this.render();
    }, { passive: false });
  }

  /** Second corner of a sketched rectangle: a plate (structure step) or a lifting surface (aero step). */
  _finishRect(p) {
    const a = this.draw.pts[0];
    const x0 = Math.min(a[0], p[0]), x1 = Math.max(a[0], p[0]), y0 = Math.min(a[1], p[1]), y1 = Math.max(a[1], p[1]);
    if (this.tool === 'control') { this._finishControl(x0, x1, y0, y1); return; }
    if (x1 === x0 || y1 === y0) { this.opts.onError?.('Move the opposite corner to give the rectangle both a chord and a span.'); return; }
    const chord = r6(x1 - x0);
    this._addPlanform({ rle: [x0, y0, 0], rc: chord, tle: [x0, y1, 0], tc: chord });
  }

  _addPlanform(pf) {
    this.setTool('select');
    if (this.stage === 'structure') this.opts.onAddPlate?.(pf);
    else this.opts.onAdd?.('surface', { name: '', ...pf, nchord: 8, nspan: 10 });
  }

  /** Control surface from a dragged box inside a wing: y-range -> eta0/eta1, front edge -> hinge x/c. */
  _finishControl(x0, x1, y0, y1) {
    const err = (m) => { if (this.opts.onError) this.opts.onError(m); };
    const mid = [(x0 + x1) / 2, (y0 + y1) / 2];
    const list = this.aeroSurfaces();            // explicit surfaces, or the plate / preset planform (made editable by onAdd)
    const i = list.findIndex((sf) => inPoly(corners(sf), mid[0], mid[1]));
    if (i < 0) { err(list.length ? 'Drag the box inside one of the wings.' : 'Add a wing first (Sketch wing), then drag the control box inside it.'); return; }
    const sf = list[i];
    const dy = sf.tle[1] - sf.rle[1]; if (Math.abs(dy) < 1e-9) return;
    const q = (v) => Math.max(0, Math.min(1, r6(Math.round(v * 200) / 200)));
    const e0 = q((y0 - sf.rle[1]) / dy), e1 = q((y1 - sf.rle[1]) / dy);
    const eta0 = Math.min(e0, e1), eta1 = Math.max(e0, e1);
    if (eta1 - eta0 < 0.02) { err('The box is too narrow along the span.'); return; }
    const em = 0.5 * (eta0 + eta1), le = pfPoint(sf, em, 0), ch = sf.rc + em * (sf.tc - sf.rc);
    const hinge = Math.min(0.98, Math.max(0.02, q((x0 - le[0]) / ch)));
    this.setTool('select');
    if (this.opts.onAdd) this.opts.onAdd('control', { surface: sf.name || 'wing', hinge, eta0, eta1 });
  }

  cancelDraw() {
    if (!this.draw && !this.drag && !this._dimDown) return false;
    this.draw = null; this.drag = null; this._dimDown = null;
    this.cv.style.cursor = this.tool === 'select' ? 'default' : 'crosshair';
    this._hint(); this.render(); return true;
  }
}
