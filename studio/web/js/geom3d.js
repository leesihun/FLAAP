// 3-D geometry editor for the Structure and Aerodynamics steps.
//
// Draws the plate / lifting surfaces / control surfaces / stations / structure nodes in 3-D (x downstream = inflow,
// y right, z up), rotatable with the mouse, and lets the user move them with handles:
//   - squares at the leading-edge corners: drag in the horizontal plane (from the side view: drag up/down for z)
//   - circles at the trailing-edge corners: drag along x (chord)
//   - the diamond at the centre moves the whole item
//   - after a handle is picked, x / y / z arrows appear there: drag an arrow to move along exactly that axis
// Every change is written back through the host (the same model values the 2-D drawing edits).

import { View3D } from './view3d.js';
import { pfPoint, pfXi, pfEta, pfSpan, getPlate, setPlate, splitList, num } from './config.js';
import { followPlateClamp } from './editor.js';
import { SURF_COLORS } from './util.js';
import { jigUp } from './jig.js';

const AX = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const AX_COLOR = ['#b84d48', '#126b57', '#3f6f91'];
const AX_NAME = ['x', 'y', 'z'];
const r6 = (v) => Math.round(v * 1e6) / 1e6;
/** A coordinate on a label: 4 significant digits (P8; the value itself keeps r6) */
const d4 = (v) => { const x = r6(v); return x === 0 ? '0' : String(Number(x.toPrecision(4))); };
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
/** Centre of a planform quad {rle, rc, tle, tc}. */
const bodyPoint = (s) => [(s.rle[0] + s.tle[0] + (s.rc + s.tc) / 2) / 2, (s.rle[1] + s.tle[1]) / 2, (s.rle[2] + s.tle[2]) / 2];
const nice = (x) => { const e = Math.pow(10, Math.floor(Math.log10(x))); const f = x / e; return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * e; };

export class Geom3D {
  /** host: { model(), stage(), editor, sel(), select(sel), changed(kind), commit(), snap(v), preview(), options } */
  constructor(container, host) {
    this.host = host;
    this.zs = 1;                              // z exaggeration (display only)
    this.active = 'body';
    this.opts = { boxes: true, mirror: false, grid: true, nodes: true, jig: 5 };
    this.view = new View3D(container, {
      view: 'iso', background: '#fbfaf6', perspective: false, triad: true, insets: () => ({ t: 56 }),
      onHandleDown: (h) => this._down(h),
      onHandleDrag: (h, info, v) => this._drag(h, info, v),
      onHandleUp: (h, moved) => this._up(h, moved),
      onPick: (data) => this._pick(data),
    });
    this.refresh();
    this.view.fit(this._bounds); this._fitL = this._L;
  }

  destroy() { this.view.destroy(); }
  setOptions(o) { Object.assign(this.opts, o); this.refresh(); }
  setZScale(k) { this.zs = k; this.refresh(); this.fit(); }
  setView(name) { this.view._fitPts = this._bounds; this._fitL = this._L; this.view.setView(name); }
  fit() { this.view.fit(this._bounds); this._fitL = this._L; this.view.render(); }
  render() { this.view.render(); }

  // ---------------------------------------------------------------- model access
  _Z(p) { return [p[0], p[1], p[2] * this.zs]; }

  /** The editable thing for a selection: {kind, get() -> planform copy, set(pf, before)} or a station. */
  _target(sel) {
    const m = this.host.model();
    if (!sel) return null;
    if (sel.kind === 'surface' && m.surfaces[sel.i]) {
      const s = m.surfaces[sel.i];
      return { kind: 'surface', name: s.name, color: SURF_COLORS[sel.i % SURF_COLORS.length],
        get: () => s, set: () => this.host.changed('surface') };
    }
    if (sel.kind === 'plate' && this.host.editor.plate()) {
      const pf = getPlate(m);
      return { kind: 'plate', name: 'plate', color: '#3f6f91', get: () => pf,
        set: (n, before) => { setPlate(m, n); if (before) followPlateClamp(m.values, before, n); this.host.changed('plate'); } };
    }
    if (sel.kind === 'station' && m.stations[sel.i]) {
      const st = m.stations[sel.i];
      return { kind: 'station', name: st.name, color: '#6a4ce2', st, set: () => this.host.changed('station') };
    }
    return null;
  }

  _pick(data) {
    if (data && (data.kind === 'surface' || data.kind === 'plate' || data.kind === 'station' || data.kind === 'ghost' || data.kind === 'control')) {
      this.active = 'body';
      this.host.select(data);
    } else if (!data) { this.host.select(null); }
  }

  /** Jig shape of surface s (jig.js jigShape): sections at spanwise stations turned by incidence + twist about the
   *  twist axis and bent by the mean line, both times opts.jig (display only), with LE / TE lines along the span. */
  _drawJig(s, jig, lines, labels, all, i) {
    const k = this.opts.jig || 1, Z = (p) => this._Z(p);
    const up = jigUp(s), a = jig.axis;
    const etas = [...new Set([0, 0.25, 0.5, 0.75, 1, ...jig.breaks].map((e) => Math.round(e * 1e6) / 1e6))].sort((p, q) => p - q);
    const color = '#b84d48';
    const section = (eta) => {
      const c = s.rc + eta * (s.tc - s.rc), phi = k * jig.angle(eta) * Math.PI / 180, z = jig.z(eta);
      const P0 = pfPoint(s, eta, a);
      return jig.xi.map((xi, n) => {
        const s0 = (xi - a) * c, h = k * z[n] * c;
        const sx = s0 * Math.cos(phi) + h * Math.sin(phi), hz = h * Math.cos(phi) - s0 * Math.sin(phi);
        return [P0[0] + sx, P0[1] + up[1] * hz, P0[2] + up[2] * hz];
      });
    };
    const secs = etas.map((e) => [e, section(e)]);
    for (const [e, pts] of secs) {
      const end = e === 0 || e === 1;
      for (let n = 1; n < pts.length; n++) lines.push({ a: Z(pts[n - 1]), b: Z(pts[n]), color, width: end ? 2.4 : 1.3, bias: 0.08 });
      pts.forEach((p) => all.push(Z(p)));
    }
    for (const idx of [0, jig.xi.length - 1]) {          // leading and trailing edges of the jig along the span
      for (let n = 1; n < secs.length; n++) lines.push({ a: Z(secs[n - 1][1][idx]), b: Z(secs[n][1][idx]), color, width: 1.2, dash: [4, 3], bias: 0.08 });
    }
    const f = (v) => `${v > 0 ? '+' : ''}${Math.round(v * 100) / 100}°`;
    const tip = secs[secs.length - 1][1][0], root = secs[0][1][0];
    const note = this.host.jigNote ? this.host.jigNote() : '';
    labels.push({ p: Z(tip), text: `tip ${f(jig.angle(1))}${jig.washout ? ` (washout ${Math.round(jig.washout * 100) / 100}°)` : ''}`, color, dx: 8, dy: -10 });
    labels.push({ p: Z(root), text: `root ${f(jig.angle(0))} · jig drawn ×${k}${note ? ` · ${note}` : ''}`, color, dx: 8, dy: i % 2 ? 26 : -10 });
  }

  // ---------------------------------------------------------------- scene
  refresh() {
    const { model, stage, editor: ed } = { model: this.host.model(), stage: this.host.stage(), editor: this.host.editor };
    const Z = (p) => this._Z(p);
    const faces = [], lines = [], points = [], handles = [], labels = [];
    const all = [];
    const sel = this.host.sel();
    const sym = this.host.symmetry ? this.host.symmetry() : String(model.values.symmetry || (ed.defaults && ed.defaults.symmetry) || 'none').toLowerCase();
    const quad = (s) => [s.rle, s.tle, [s.tle[0] + s.tc, s.tle[1], s.tle[2]], [s.rle[0] + s.rc, s.rle[1], s.rle[2]]];
    const grid = (s, color, w = 0.7, extra = {}) => {
      for (let i = 0; i <= s.nchord; i++) lines.push({ a: Z(pfPoint(s, 0, pfXi(s, i))), b: Z(pfPoint(s, 1, pfXi(s, i))), color, width: w, bias: 0.02, ...extra });
      for (let j = 0; j <= pfSpan(s); j++) lines.push({ a: Z(pfPoint(s, pfEta(s, j), 0)), b: Z(pfPoint(s, pfEta(s, j), 1)), color, width: w, bias: 0.02, ...extra });
    };
    const surfFace = (s, data, fill, stroke, alpha, mirrored = false) => {
      let q = quad(s);
      if (mirrored) q = q.map((p) => [p[0], -p[1], p[2]]);
      q.forEach((p) => all.push(Z(p)));
      faces.push({ pts: q.map(Z), fill, stroke, alpha, lineWidth: 1.4, data, shade: true });
      return q;
    };

    // ---- structure (plate, preset ghost surfaces, imported nodes)
    const plate = ed.plate();
    const pv = this.host.preview && this.host.preview();
    const stNodes = pv && pv.structure && pv.structure.nodes ? pv.structure : null;
    const plateSel = sel && sel.kind === 'plate';
    if (plate) {
      surfFace({ ...plate, nchord: plate.nchord, nspan: plate.nspan }, { kind: 'plate' }, '#3f6f91', plateSel ? '#17211e' : '#2b4a63', stage === 'structure' ? 0.62 : 0.2);
      if (stage === 'structure' || this.opts.boxes) grid({ ...plate }, 'rgba(23,33,30,.28)', 0.6);
      // clamp line
      const cl = splitList(model.values.clamp ?? '');
      if (cl.length >= 2 && String(cl[0]).toLowerCase() === 'y') {
        const y = num(cl[1], 0), t = plate.rle[1] === plate.tle[1] ? 0 : (y - plate.rle[1]) / (plate.tle[1] - plate.rle[1]);
        const a = pfPoint(plate, t, 0), b = pfPoint(plate, t, 1);
        lines.push({ a: Z(a), b: Z(b), color: '#b76b2a', width: 3.5, bias: 0.05 });
        labels.push({ p: Z(a), text: `clamp y = ${d4(y)}`, color: '#b76b2a', dx: -70, dy: 14 });
      }
    } else if (stage === 'structure' && !(stNodes && ed.structure() !== 'goland')) {
      for (const g of ed.ghosts().length ? ed.ghosts() : ed._preset()) surfFace(g, { kind: 'ghost' }, '#9aa6a1', '#5b6763', 0.5);
    }
    if (stNodes && (stage === 'structure' || this.opts.nodes)) this._drawStructure(stNodes, faces, lines, points, all, stage !== 'structure');

    // ---- aerodynamic surfaces
    if (stage === 'aero') {
      model.surfaces.forEach((s, i) => {
        const c = SURF_COLORS[i % SURF_COLORS.length];
        const isSel = sel && sel.kind === 'surface' && sel.i === i;
        surfFace(s, { kind: 'surface', i }, c, isSel ? '#17211e' : c, isSel ? 0.78 : 0.55);
        if (this.opts.boxes) grid(s, 'rgba(255,255,255,.7)', 0.8);
        if (this.opts.mirror && sym !== 'none') surfFace(s, { kind: 'mirror' }, c, c, 0.14, true);
        labels.push({ p: Z(pfPoint(s, 0.5, 0.5)), text: s.name, color: '#17211e', dx: -8, dy: 4 });
        const jig = this.host.jig && this.host.jig(s);
        if (jig) this._drawJig(s, jig, lines, labels, all, i);
      });
      model.controls.forEach((c, k) => {
        const s = model.surfaces.find((x) => x.name === c.surface);
        if (!s) return;
        const p = (eta, xi) => Z(pfPoint(s, eta, xi));
        const pts = [p(c.eta0, c.hinge), p(c.eta1, c.hinge), p(c.eta1, 1), p(c.eta0, 1)];
        faces.push({ pts, fill: '#b76b2a', stroke: '#8a4d1c', alpha: sel && sel.kind === 'control' && sel.i === k ? 1 : 0.85, lineWidth: 1.6, data: { kind: 'control', i: k }, shade: false });
      });
      if (!model.surfaces.length) {
        const KIND_COL = { body: '#b9b2a0', wing: '#7fa7c4', tail: '#8fbf9a', htail: '#8fbf9a', vtail: '#8fbf9a', canard: '#8fbf9a', fin: '#c4a77f', ventral: '#c4a77f' };
        ed.aeroSurfaces().forEach((s, i) => {
          const fc = KIND_COL[s.kind] || '#9aa6a1';
          const q = surfFace(s, { kind: s.generated ? 'generated' : s.implicit ? 'plate' : 'ghost', i }, fc, '#5b6763', 0.5);
          if (this.opts.boxes) grid(s, 'rgba(255,255,255,.7)', 0.8);
          if (this.opts.mirror && sym !== 'none') surfFace(s, { kind: 'mirror' }, fc, fc, 0.14, true);
          for (const c of s.controls || []) {     // control surfaces of a generated / preset planform
            const p = (eta, xi) => Z(pfPoint(s, eta, xi));
            faces.push({ pts: [p(c.eta0, c.hinge), p(c.eta1, c.hinge), p(c.eta1, 1), p(c.eta0, 1)], fill: '#b76b2a', stroke: '#8a4d1c', alpha: 0.7, lineWidth: 1.2, data: { kind: 'generated', i }, shade: false });
          }
          return q;
        });
      }
      const B = this.host.bodies && this.host.bodies();      // closed 3-D bodies as built (bodyN keys or the aero deck)
      if (B && B.corners) {
        const nose = [];
        B.corners.forEach((c, i) => {
          c.forEach((p) => { all.push(Z(p)); const b = B.body_id[i]; if (!nose[b] || p[0] < nose[b][0]) nose[b] = p; });
          faces.push({ pts: c.map(Z), fill: '#8e7cc3', stroke: 'rgba(23,33,30,.35)', alpha: 0.5, lineWidth: 0.5, data: null, shade: true });
          if (this.opts.mirror && sym !== 'none') faces.push({ pts: c.map((p) => Z([p[0], -p[1], p[2]])), fill: '#8e7cc3', stroke: 'rgba(23,33,30,.15)', alpha: 0.12, lineWidth: 0.4, data: null });
        });
        B.names.forEach((n, b) => nose[b] && labels.push({ p: Z(nose[b]), text: n, color: '#5b3a8c', dx: -8 - 7 * n.length, dy: 4 }));
      }
      model.stations.forEach((st, i) => {
        const on = sel && sel.kind === 'station' && sel.i === i;
        points.push({ p: Z(st.p), color: '#6a4ce2', r: on ? 6 : 4.5 });
        all.push(Z(st.p));
        const a = st.a || [0, 1, 0], L = 0.12;
        lines.push({ a: Z(st.p), b: Z(add(st.p, a.map((x) => x * L))), color: '#6a4ce2', width: 2, dash: [4, 3] });
        labels.push({ p: Z(st.p), text: st.name, color: '#6a4ce2', dx: 7, dy: -7 });
      });
    }

    // ---- bounds, reference geometry
    if (!all.length) all.push([-0.2, -0.2, 0], [1.2, 1.2, 0]);
    const lo = [0, 1, 2].map((k) => Math.min(...all.map((p) => p[k]))), hi = [0, 1, 2].map((k) => Math.max(...all.map((p) => p[k])));
    const L = Math.max(hi[0] - lo[0], hi[1] - lo[1], 0.3);
    lo[2] = Math.min(lo[2], 0); hi[2] = Math.max(hi[2], 0);
    this._bounds = all.concat([[lo[0] - 0.55 * L, (lo[1] + hi[1]) / 2, 0], [lo[0], lo[1] - 0.06 * L, 0], [hi[0] + 0.04 * L, hi[1] + 0.06 * L, 0]]);
    // the model size jumps (unit system or length scale of the file changed): fit it again, or it is a speck / off screen
    if (this._fitL && (L > 4 * this._fitL || L < this._fitL / 4)) requestAnimationFrame(() => this.fit());
    this._L = L;
    if (this.opts.grid) {
      const step = nice(L / 8);
      this.gridStep = step;
      const x0 = Math.floor((lo[0] - 0.1 * L) / step) * step, x1 = Math.ceil((hi[0] + 0.1 * L) / step) * step;
      const y0 = Math.floor((lo[1] - 0.1 * L) / step) * step, y1 = Math.ceil((hi[1] + 0.1 * L) / step) * step;
      for (let x = x0; x <= x1 + 1e-9; x += step) lines.push({ a: [x, y0, 0], b: [x, y1, 0], color: Math.abs(x) < 1e-9 ? '#9a968a' : '#dedacc', width: Math.abs(x) < 1e-9 ? 1.2 : 0.7, bias: -0.2, under: true });
      for (let y = y0; y <= y1 + 1e-9; y += step) lines.push({ a: [x0, y, 0], b: [x1, y, 0], color: Math.abs(y) < 1e-9 ? '#9a968a' : '#dedacc', width: Math.abs(y) < 1e-9 ? 1.2 : 0.7, bias: -0.2, under: true });
      labels.push({ p: [x1, y0, 0], text: `z = 0 plane (grid ${d4(step)} m)`, color: '#7d8884', dx: -150, dy: 14 });
    }
    if (sym !== 'none') {
      const zl = Math.min(lo[2], -0.1 * L), zh = Math.max(hi[2], 0.1 * L);
      faces.push({ pts: [[lo[0] - 0.1 * L, 0, zl], [hi[0] + 0.1 * L, 0, zl], [hi[0] + 0.1 * L, 0, zh], [lo[0] - 0.1 * L, 0, zh]], fill: '#126b57', alpha: 0.07, stroke: 'rgba(18,107,87,.45)', lineWidth: 1, data: null });
      labels.push({ p: [lo[0] - 0.1 * L, 0, zh], text: `symmetry plane y = 0 (${sym})`, color: '#126b57', dx: 4, dy: -4 });
    }
    // inflow arrow upstream of the model
    const xa = lo[0] - 0.5 * L, xb = lo[0] - 0.08 * L, ym = (lo[1] + hi[1]) / 2, zm = (lo[2] + hi[2]) / 2 || 0;
    lines.push({ a: [xa, ym, zm], b: [xb, ym, zm], color: '#126b57', width: 3.5, bias: 0.1 });
    lines.push({ a: [xb, ym, zm], b: [xb - 0.05 * L, ym - 0.04 * L, zm], color: '#126b57', width: 3.5, bias: 0.1 });
    lines.push({ a: [xb, ym, zm], b: [xb - 0.05 * L, ym + 0.04 * L, zm], color: '#126b57', width: 3.5, bias: 0.1 });
    labels.push({ p: [xa, ym, zm], text: 'INFLOW  +x', color: '#126b57', dx: -2, dy: -10 });

    // ---- handles for the current selection
    const tg = this._target(sel);
    this._handleMap = {};
    if (tg && (tg.kind === 'surface' || tg.kind === 'plate') && (stage === 'aero' || tg.kind === 'plate')) {
      const s = tg.get();
      const pts = {
        rle: s.rle, tle: s.tle,
        rte: [s.rle[0] + s.rc, s.rle[1], s.rle[2]], tte: [s.tle[0] + s.tc, s.tle[1], s.tle[2]],
        body: bodyPoint(s),
      };
      // drop lines to the z = 0 plane and z tags
      for (const id of ['rle', 'tle']) {
        const P = pts[id];
        lines.push({ a: Z(P), b: [P[0], P[1], 0], color: '#7d8884', width: 1, dash: [3, 3], bias: 0.05 });
        labels.push({ p: Z(P), text: `z ${d4(P[2])}`, color: '#3f6f91', dx: 8, dy: 14 });
      }
      const defs = [
        ['rle', 'square', 'Root leading edge: drag in the horizontal plane (side view: drag up/down for z)'],
        ['tle', 'square', 'Tip leading edge: drag in the horizontal plane (side view: drag up/down for z)'],
        ['rte', 'circle', 'Root trailing edge: drag along x (root chord)'],
        ['tte', 'circle', 'Tip trailing edge: drag along x (tip chord)'],
        ['body', 'diamond', 'Move the whole item'],
      ];
      for (const [id, shape, label] of defs) {
        const hd = { id, p: Z(pts[id]), shape, r: id === 'body' ? 7 : 6, color: id === this.active ? '#b76b2a' : '#126b57', fill: id === this.active ? '#ffe9cf' : '#fff', label };
        handles.push(hd); this._handleMap[id] = hd;
      }
      this._drawArrows(handles, pts[this.active] || pts.body, labels);
    } else if (tg && tg.kind === 'station' && stage === 'aero') {
      const st = tg.st;
      const hd = { id: 'sta', p: Z(st.p), shape: 'diamond', r: 7, color: this.active === 'sta' ? '#b76b2a' : '#6a4ce2', fill: '#fff', label: 'Station: drag in the horizontal plane' };
      handles.push(hd);
      lines.push({ a: Z(st.p), b: [st.p[0], st.p[1], 0], color: '#7d8884', width: 1, dash: [3, 3] });
      labels.push({ p: Z(st.p), text: `z ${d4(st.p[2])}`, color: '#3f6f91', dx: 8, dy: 14 });
      this._drawArrows(handles, st.p, labels);
    }
    this.view.setScene({ faces, lines, points, handles, labels });
    // keep a running drag attached to the rebuilt handle
    const v = this.view;
    if (v._hd) v._hd.h = handles.find((h) => h.id === v._hd.h.id) || v._hd.h;
    if (v._hoverHandle) v._hoverHandle = handles.find((h) => h.id === v._hoverHandle.id) || null;
    this.view.render();
  }

  _drawArrows(handles, P, labels) {
    const Z = (p) => this._Z(p);
    for (let k = 0; k < 3; k++) {
      handles.push({ id: 'ax' + k, shape: 'arrow', from: Z(P), dir: AX[k], px: 62, color: AX_COLOR[k], text: AX_NAME[k], label: `Drag to move along ${AX_NAME[k]} only`, p: Z(P) });
    }
    labels.push({ p: Z(P), text: `x ${d4(P[0])}  y ${d4(P[1])}  z ${d4(P[2])}`, color: '#b76b2a', dx: 10, dy: 28 });
  }

  /** faint: very transparent underlay (aero step) so the aero surfaces read on top of the structure. */
  _drawStructure(st, faces, lines, points, all, faint = false) {
    const Z = (p) => this._Z(p);
    const N = st.nodes;
    N.forEach((p) => all.push(Z(p)));
    const col = '#3f6f91';
    // faint: no element edges (tens of thousands of strokes pile up into a dark mesh), a light veil only
    const fa = faint ? 0.035 : 0.5, stroke = faint ? null : 'rgba(23,33,30,.3)';
    if (st.tris) for (const t of st.tris) faces.push({ pts: t.map((i) => Z(N[i])), fill: col, stroke, alpha: fa, lineWidth: 0.5, shade: !faint, data: null });
    if (st.quads) for (const q of st.quads) faces.push({ pts: q.map((i) => Z(N[i])), fill: col, stroke, alpha: fa, lineWidth: 0.5, shade: !faint, data: null });
    if (st.edges) for (const e of st.edges) lines.push({ a: Z(N[e[0]]), b: Z(N[e[1]]), color: faint ? 'rgba(43,74,99,.22)' : '#2b4a63', width: faint ? 1 : 2 });
    if (!st.tris && !st.quads || N.length <= 400) for (const p of N) points.push({ p: Z(p), color: faint ? 'rgba(43,74,99,.3)' : '#2b4a63', r: faint ? 1.8 : 2.6 });
  }

  // ---------------------------------------------------------------- dragging
  _snap(v) { return r6(this.host.snap ? this.host.snap(v) : v); }

  _down(h) {
    const sel = this.host.sel();
    const tg = this._target(sel);
    if (!tg) return;
    if (!h.id.startsWith('ax')) this.active = h.id;
    this._d = { id: h.id, tg };
    if (tg.kind === 'station') this._d.start = [...tg.st.p];
    else { const s = tg.get(); this._d.start = { rle: [...s.rle], tle: [...s.tle], rc: s.rc, tc: s.tc }; }
    this._d.p0 = this._pointOf(h.id.startsWith('ax') ? this.active : h.id);
    this._d.before = tg.kind === 'plate' ? { rle: [...this._d.start.rle], tle: [...this._d.start.tle] } : null;
    this.host.begin?.();
  }

  _pointOf(id) {
    const d = this._d; if (!d) return [0, 0, 0];
    if (d.tg.kind === 'station') return d.start;
    const s = d.start;
    if (id === 'rle') return s.rle;
    if (id === 'tle') return s.tle;
    if (id === 'rte') return [s.rle[0] + s.rc, s.rle[1], s.rle[2]];
    if (id === 'tte') return [s.tle[0] + s.tc, s.tle[1], s.tle[2]];
    return bodyPoint(s);
  }

  _drag(h, info, view) {
    const d = this._d; if (!d) return;
    const zs = this.zs;
    const fz = Math.abs(view.forward()[2]);
    const P0 = this._pointOf(d.id.startsWith('ax') ? this.active : d.id);
    let delta = [0, 0, 0];
    if (h.id.startsWith('ax')) {
      const k = Number(h.id.slice(2));
      const sdel = view.axisDelta(info.dx, info.dy, AX[k]);
      delta[k] = k === 2 ? sdel / zs : sdel;
    } else if (h.id === 'rte' || h.id === 'tte') {
      if (fz > 0.25) {
        const a = view.planeHit(info.mx - info.dx, info.my - info.dy, [0, 0, P0[2] * zs], [0, 0, 1]);
        const b = view.planeHit(info.mx, info.my, [0, 0, P0[2] * zs], [0, 0, 1]);
        if (a && b) delta[0] = b[0] - a[0];
      } else delta[0] = view.axisDelta(info.dx, info.dy, AX[0]);
    } else if (fz > 0.25) {
      const a = view.planeHit(info.mx - info.dx, info.my - info.dy, [0, 0, P0[2] * zs], [0, 0, 1]);
      const b = view.planeHit(info.mx, info.my, [0, 0, P0[2] * zs], [0, 0, 1]);
      if (a && b) delta = [b[0] - a[0], b[1] - a[1], 0];
    } else {
      delta[2] = view.axisDelta(info.dx, info.dy, AX[2]) / zs;
    }
    this._apply(h.id.startsWith('ax') ? this.active : h.id, P0, delta);
    this.refresh();
  }

  /** Snap spacing used when the toolbar says "auto grid" (a fifth of the visible grid). */
  autoStep() { return (this.gridStep || 0.05) / 5; }

  _apply(id, P0, delta) {
    const d = this._d, tg = d.tg;
    const mv = (k) => (delta[k] === 0 ? P0[k] : this._snap(P0[k] + delta[k]));
    const np = [mv(0), mv(1), mv(2)];
    const dd = [np[0] - P0[0], np[1] - P0[1], np[2] - P0[2]];
    if (tg.kind === 'station') { tg.st.p = np.map(r6); tg.set(); return; }
    const st = d.start, s = tg.get();
    const nw = { rle: [...st.rle], tle: [...st.tle], rc: st.rc, tc: st.tc };
    if (id === 'rle') nw.rle = np;
    else if (id === 'tle') nw.tle = np;
    else if (id === 'rte') nw.rc = Math.max(1e-6, r6(np[0] - st.rle[0]));
    else if (id === 'tte') nw.tc = Math.max(1e-6, r6(np[0] - st.tle[0]));
    else { nw.rle = add(st.rle, dd); nw.tle = add(st.tle, dd); }
    nw.rle = nw.rle.map(r6); nw.tle = nw.tle.map(r6);
    if (tg.kind === 'plate') {
      const merged = { ...s, ...nw, nchord: undefined, nspan: undefined };
      tg.set(merged, d.before);
    } else {
      s.rle = nw.rle; s.tle = nw.tle; s.rc = nw.rc; s.tc = nw.tc;
      tg.set();
    }
  }

  _up(h, moved) {
    this._d = null;
    this.host.commit?.(moved);
    this.refresh();
  }
}
