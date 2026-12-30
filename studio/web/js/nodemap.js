// Small orthographic picture of the structural nodes (top / side / front) used to place things on the model:
// click a node to pick it; overlays draw rotors (disc to scale, shaft arrow, rotation sense) and sensors (point with
// the measured direction as an arrow). No dependencies; pure canvas.
import { el } from './util.js';

const VIEWS = {
  top: { name: 'Top', u: 0, v: 1, uLab: 'x', vLab: 'y' },     // x downstream to the right, y up the page
  side: { name: 'Side', u: 0, v: 2, uLab: 'x', vLab: 'z' },
  front: { name: 'Front', u: 1, v: 2, uLab: 'y', vLab: 'z' },
};

const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = (a) => Math.hypot(a[0], a[1], a[2]);
const unit = (a) => { const n = norm(a); return n > 0 ? mul(a, 1 / n) : [1, 0, 0]; };

/** options: { nodes: [[x,y,z]], ids: [id], marks: [overlay], onPick(id, point, index), view, height }
 *  overlay: { kind: 'node'|'point'|'rotor'|'arrow', at:[x,y,z], dir?, radius?, sense?, color, label, active } */
export function nodeMap(opts) {
  const state = { view: opts.view || 'top', nodes: opts.nodes || [], ids: opts.ids || null, marks: opts.marks || [] };
  const canvas = el('canvas.nodemap-canvas', { style: { height: `${opts.height || 190}px` } });
  const readout = el('span.nodemap-read', { text: 'click a node to pick it' });
  const seg = el('div.seg.small', {}, ...Object.entries(VIEWS).map(([k, v]) => el('button', { type: 'button', 'data-nodemap-view': k,
    class: k === state.view ? 'active' : '', text: v.name, onclick: () => { state.view = k; for (const b of seg.children) b.classList.toggle('active', b.dataset.nodemapView === k); draw(); } })));
  const wrap = el('div.nodemap', {}, el('div.nodemap-bar', {}, seg, readout), canvas);
  let proj = null;      // projected node pixels, for picking

  function frame() {
    const V = VIEWS[state.view];
    const pts = state.nodes.map((p) => [p[V.u], p[V.v]]);
    for (const m of state.marks) {
      pts.push([m.at[V.u], m.at[V.v]]);
      if (m.kind === 'rotor' && m.radius) for (const q of circle(m, 8)) pts.push([q[V.u], q[V.v]]);
    }
    if (!pts.length) return null;
    let [u0, u1, v0, v1] = [Infinity, -Infinity, Infinity, -Infinity];
    for (const [u, v] of pts) { u0 = Math.min(u0, u); u1 = Math.max(u1, u); v0 = Math.min(v0, v); v1 = Math.max(v1, v); }
    const pad = Math.max(u1 - u0, v1 - v0, 1e-3) * 0.08;
    return { V, u0: u0 - pad, u1: u1 + pad, v0: v0 - pad, v1: v1 + pad };
  }
  function circle(m, n) {
    const a = unit(m.dir || [-1, 0, 0]);
    const t = Math.abs(a[2]) < 0.9 ? [0, 0, 1] : [0, 1, 0];
    const e1 = unit(cross(a, t)), e2 = cross(a, e1);
    const c = m.center || m.at;
    return Array.from({ length: n + 1 }, (_, i) => {
      const th = (2 * Math.PI * i) / n;
      return add(c, add(mul(e1, m.radius * Math.cos(th)), mul(e2, m.radius * Math.sin(th))));
    });
  }
  function draw() {
    const ratio = window.devicePixelRatio || 1;
    const w = canvas.clientWidth || 320, h = canvas.clientHeight || 190;
    canvas.width = Math.round(w * ratio); canvas.height = Math.round(h * ratio);
    const ctx = canvas.getContext('2d');
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    ctx.clearRect(0, 0, w, h);
    const f = frame();
    proj = [];
    if (!f) { ctx.fillStyle = '#6b746f'; ctx.font = '12px sans-serif'; ctx.fillText('no structure preview yet', 10, 20); return; }
    const sc = Math.min((w - 24) / (f.u1 - f.u0), (h - 24) / (f.v1 - f.v0));
    const ox = (w - sc * (f.u1 - f.u0)) / 2, oy = (h - sc * (f.v1 - f.v0)) / 2;
    const P = (p) => [ox + (p[f.V.u] - f.u0) * sc, h - oy - (p[f.V.v] - f.v0) * sc];
    ctx.fillStyle = '#7b8a84';
    const step = Math.max(1, Math.ceil(state.nodes.length / 1500));
    state.nodes.forEach((p, i) => {
      const [x, y] = P(p);
      proj.push([x, y, i]);
      if (i % step === 0) { ctx.beginPath(); ctx.arc(x, y, 1.8, 0, 6.283); ctx.fill(); }
    });
    for (const m of state.marks) {
      const col = m.color || '#126b57';
      ctx.strokeStyle = col; ctx.fillStyle = col; ctx.lineWidth = m.active ? 2.2 : 1.4;
      const [x, y] = P(m.at);
      if (m.kind === 'rotor' && m.radius) {
        const ring = circle(m, 48).map(P);
        ctx.globalAlpha = 0.14; ctx.beginPath(); ring.forEach(([a, b], i) => (i ? ctx.lineTo(a, b) : ctx.moveTo(a, b))); ctx.fill();
        ctx.globalAlpha = 1; ctx.stroke();
        if (m.sense) {            // rotation sense: arc of 270 deg at 0.7 R with an arrow head, right-hand about the shaft axis
          const a = unit(m.dir || [-1, 0, 0]);
          const arc = circle({ ...m, radius: 0.7 * m.radius, dir: a }, 36).slice(0, 28);
          const sgn = m.sense > 0 ? 1 : -1;
          const pts = (sgn > 0 ? arc : arc.slice().reverse()).map(P);
          ctx.beginPath(); pts.forEach(([a1, b1], i) => (i ? ctx.lineTo(a1, b1) : ctx.moveTo(a1, b1))); ctx.stroke();
          head(ctx, pts[pts.length - 2], pts[pts.length - 1], 6);
        }
      }
      if (m.dir && m.kind !== 'rotor' || (m.kind === 'rotor' && m.dir)) {
        const len = (m.len || (m.kind === 'rotor' ? 1.3 * (m.radius || 0.1) : 0.12 * Math.max(f.u1 - f.u0, f.v1 - f.v0))) * 1;
        const tip = P(add(m.at, mul(unit(m.dir), len)));
        ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(tip[0], tip[1]); ctx.stroke();
        head(ctx, [x, y], tip, 7);
        if (Math.hypot(tip[0] - x, tip[1] - y) < 4 && m.kind !== 'rotor') { ctx.font = '10px sans-serif'; ctx.fillText('(out of view)', x + 8, y - 8); }
      }
      ctx.beginPath(); ctx.arc(x, y, m.active ? 5 : 4, 0, 6.283); ctx.fillStyle = '#fff'; ctx.fill(); ctx.stroke();
      ctx.fillStyle = col; ctx.beginPath(); ctx.arc(x, y, 2, 0, 6.283); ctx.fill();
      if (m.label) { ctx.font = '600 11px sans-serif'; ctx.fillStyle = '#17211e'; ctx.fillText(m.label, x + 7, y + 13); }
    }
    ctx.fillStyle = '#6b746f'; ctx.font = '10px sans-serif';
    ctx.fillText(`${f.V.uLab} →`, w - 24, h - 4); ctx.fillText(`${f.V.vLab} ↑`, 4, 11);
  }
  function head(ctx, a, b, s) {
    const ang = Math.atan2(b[1] - a[1], b[0] - a[0]);
    ctx.beginPath(); ctx.moveTo(b[0], b[1]);
    ctx.lineTo(b[0] - s * Math.cos(ang - 0.45), b[1] - s * Math.sin(ang - 0.45));
    ctx.lineTo(b[0] - s * Math.cos(ang + 0.45), b[1] - s * Math.sin(ang + 0.45));
    ctx.closePath(); ctx.fill();
  }
  const nearest = (e) => {
    if (!proj || !proj.length) return null;
    const b = canvas.getBoundingClientRect();
    const mx = e.clientX - b.left, my = e.clientY - b.top;
    let best = null, bd = 14;
    for (const [x, y, i] of proj) { const d = Math.hypot(x - mx, y - my); if (d < bd) { bd = d; best = i; } }
    return best;
  };
  const label = (i) => `node ${state.ids ? state.ids[i] : i + 1}  (${state.nodes[i].map((x) => +x.toFixed(3)).join(', ')})`;
  canvas.addEventListener('mousemove', (e) => { const i = nearest(e); canvas.style.cursor = i === null ? 'default' : 'pointer'; readout.textContent = i === null ? 'click a node to pick it' : label(i); });
  canvas.addEventListener('click', (e) => {
    const i = nearest(e);
    if (i !== null && opts.onPick) opts.onPick(state.ids ? state.ids[i] : i + 1, state.nodes[i], i);
  });
  wrap.update = (o) => { Object.assign(state, o); draw(); };
  wrap.draw = draw;
  requestAnimationFrame(draw);
  if (window.ResizeObserver) new ResizeObserver(() => draw()).observe(canvas);
  return wrap;
}
