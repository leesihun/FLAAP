// Orientation card (step 1): mirror / rotate / translate the imported structure into the aero frame
// (x downstream = inflow, y right, z up). Writes struct_mirror / struct_rotate / struct_translate into
// the model values; the backend applies them (flaap/structures/transform.py).

import { el, clear } from './util.js';
import {
  orientFromValues, orientToValues, orientMatrix, orientIdentity, orientDescribe, solveOrientation, fnum,
} from './config.js';

const DIRS = ['+x', '-x', '+y', '-y', '+z', '-z'];
const DIR_TXT = {
  '+x': '+x', '-x': '−x', '+y': '+y', '-y': '−y', '+z': '+z', '-z': '−z',
};
// what the user means by the file axes; kept across re-renders (UI hint only, not saved)
const hint = { chord: '+x', span: '+y' };

const unitOf = (s) => { const v = [0, 0, 0]; v['xyz'.indexOf(s[1])] = s[0] === '-' ? -1 : 1; return v; };
const nameOf = (v) => {
  const i = v.findIndex((x) => Math.abs(x) > 0.5);
  return i < 0 ? '?' : `${v[i] < 0 ? '-' : '+'}${'xyz'[i]}`;
};
const apply3 = (Q, v) => Q.map((r) => r[0] * v[0] + r[1] * v[1] + r[2] * v[2]);
const mirrorMat = (T) => { const Q = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]; if (T.mirror) Q['xyz'.indexOf(T.mirror)]['xyz'.indexOf(T.mirror)] = -1; return Q; };

// ------------------------------------------------------------------------------------ glyph
export function drawGlyph(canvas, T, chordDir, spanDir) {
  const dpr = window.devicePixelRatio || 1;
  const w = canvas.clientWidth || 280, h = canvas.clientHeight || 150;
  canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  const css = getComputedStyle(document.documentElement);
  const col = (n, d) => css.getPropertyValue(n).trim() || d;
  const ink = col('--ink', '#17211e'), ink3 = col('--ink3', '#7d8884'), green = col('--green', '#126b57'), amber = col('--amber', '#b76b2a');

  const a = unitOf(chordDir), b = unitOf(spanDir);
  const bad = a.some((x, i) => x && b[i]);
  // wing in (chord c, span s): root LE, tip LE, tip TE, root TE; an "F" tick at the root LE side marks handedness
  const loc = [[0, 0], [0.55, 1.5], [0.9, 1.5], [1, 0]];
  const toFile = ([c, s]) => [0, 1, 2].map((k) => c * a[k] + s * b[k]);
  const Qm = orientMatrix(T);
  const shape = (M) => loc.map((p) => apply3(M, toFile(p)));
  // scale: world -> px (x right, y up), view spans x in [-0.6, 2.4], y in [-1.9, 1.9]
  const sc = Math.min(w / 3.0, h / 3.8), ox = w * 0.24, oy = h * 0.5;
  const P = (v) => [ox + v[0] * sc, oy - v[1] * sc];

  // axes + inflow
  ctx.strokeStyle = '#dcd8cc'; ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(0, oy + 0.5); ctx.lineTo(w, oy + 0.5); ctx.moveTo(ox + 0.5, 0); ctx.lineTo(ox + 0.5, h); ctx.stroke();
  ctx.fillStyle = ink3; ctx.font = '10px sans-serif';
  ctx.fillText('+y', ox + 4, 11); ctx.fillText('+x', w - 18, oy - 4);
  arrow(ctx, 6, 20, 56, 20, green, 2.5);
  ctx.fillStyle = green; ctx.font = 'bold 11px sans-serif'; ctx.fillText('INFLOW', 8, 13);

  const poly = (pts, stroke, fill, dash) => {
    ctx.beginPath();
    pts.forEach((v, i) => { const [x, y] = P(v); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
    ctx.closePath();
    if (fill) { ctx.fillStyle = fill; ctx.fill(); }
    ctx.setLineDash(dash || []); ctx.strokeStyle = stroke; ctx.lineWidth = 1.6; ctx.stroke(); ctx.setLineDash([]);
  };
  const edge = (p, q, color, lw) => { const [x0, y0] = P(p), [x1, y1] = P(q); ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.strokeStyle = color; ctx.lineWidth = lw; ctx.stroke(); };
  if (bad) { ctx.fillStyle = amber; ctx.font = '12px sans-serif'; ctx.fillText('chord and span must be different axes', 10, oy + 4); return; }

  const I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  if (!orientIdentity(T)) poly(shape(I3), ink3, null, [4, 3]);           // as modelled
  const sh = shape(Qm).map((v, i) => (i < 4 ? [v[0] + T.translate[0], v[1] + T.translate[1], v[2]] : v));
  poly(sh, green, 'rgba(18,107,87,.14)');
  edge(sh[0], sh[1], amber, 3.2);                                          // leading edge
  edge(sh[0], sh[3], ink, 3.2);                                            // root
  ctx.font = '10px sans-serif';
  const [lx, ly] = P([(sh[0][0] + sh[1][0]) / 2, (sh[0][1] + sh[1][1]) / 2]);
  ctx.fillStyle = amber; ctx.fillText('LE', lx - 16, ly - 4);
  const [rx, ry] = P([(sh[0][0] + sh[3][0]) / 2, (sh[0][1] + sh[3][1]) / 2]);
  ctx.fillStyle = ink; ctx.fillText('root', rx - 10, ry + 12);
}

function arrow(ctx, x0, y0, x1, y1, color, lw) {
  ctx.strokeStyle = color; ctx.fillStyle = color; ctx.lineWidth = lw;
  ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.stroke();
  const ang = Math.atan2(y1 - y0, x1 - x0), L = 8;
  ctx.beginPath(); ctx.moveTo(x1, y1);
  ctx.lineTo(x1 - L * Math.cos(ang - 0.4), y1 - L * Math.sin(ang - 0.4));
  ctx.lineTo(x1 - L * Math.cos(ang + 0.4), y1 - L * Math.sin(ang + 0.4));
  ctx.closePath(); ctx.fill();
}

// ------------------------------------------------------------------------------------ card
// UI state kept across re-renders (not saved): rotation axis / angle, pending shift, undo history.
const ui = { axis: 'z', deg: 90, shift: [0, 0, 0] };
const history = [];
const AXIS_TXT = { x: 'x · roll', y: 'y · pitch', z: 'z · yaw' };

/** Render the orientation card into `box`. `m` is the Studio model ({values}); `onChange()` is called after
 *  the values were modified (the caller regenerates the config text and redraws). `opts.nodes()` returns the
 *  structural nodes as currently placed (for "snap to origin"), or null when they are not loaded yet. */
export function renderOrient(box, m, onChange, opts = {}) {
  clear(box);
  const T = orientFromValues(m.values);
  const rerender = () => renderOrient(box, m, onChange, opts);
  const write = (T2) => {
    history.push(JSON.stringify(T)); if (history.length > 50) history.shift();
    orientToValues(T2, m.values); onChange(); rerender();
  };
  const copy = () => ({ mirror: T.mirror, rotations: T.rotations.map((r) => [...r]), translate: [...T.translate] });

  const addRot = (ax, deg) => {
    if (!Number.isFinite(deg) || Math.abs(deg) < 1e-9) return;
    const T2 = copy();
    const last = T2.rotations[T2.rotations.length - 1];
    if (last && last[0] === ax) { last[1] = ((last[1] + deg + 540) % 360) - 180; if (Math.abs(last[1]) < 1e-9) T2.rotations.pop(); else if (Math.abs(last[1]) === 180) last[1] = 180; }
    else T2.rotations.push([ax, deg]);
    write(T2);
  };
  const btn = (txt, title, fn, on) => el('button.btn.small' + (on ? '.on' : ''), { type: 'button', title, onclick: fn }, txt);

  const canvas = el('canvas');
  const glyph = el('div.glyph', {}, canvas);

  const Q = orientMatrix(T);
  const qa = nameOf(apply3(Q, unitOf(hint.chord))), qb = nameOf(apply3(Q, unitOf(hint.span)));
  const chordOk = qa === '+x', spanOk = qb === '+y';
  const status = chordOk
    ? el('div.ok', { text: spanOk ? '✓ leading edge faces the inflow, span runs to +y.' : `✓ leading edge faces the inflow. Span runs to ${DIR_TXT[qb] || qb} (${qb === '-y' ? 'left side' : 'not along y'}) — fine for a full model, mirror it for a half model.` })
    : el('div.warn', { text: `⚠ The leading edge points ${DIR_TXT[qa] || qa}, the inflow is +x. The solver will see the flow arriving from the wrong side. Use "Auto-orient" below.` });

  // chord / span selectors -> auto-orient
  const sel = (key) => {
    const s = el('select', { onchange: () => { hint[key] = s.value; rerender(); } },
      DIRS.map((d) => el('option', { value: d, text: DIR_TXT[d], selected: hint[key] === d })));
    return s;
  };
  const auto = () => {
    const M = mirrorMat(T);
    const seq = solveOrientation(nameOf(apply3(M, unitOf(hint.chord))), nameOf(apply3(M, unitOf(hint.span))));
    if (seq === null) { status.className = 'warn'; status.textContent = '⚠ chord and span must be different axes'; return; }
    const T2 = copy(); T2.rotations = seq; write(T2);
  };

  // ---- applied steps (each removable)
  const steps = el('div.steps');
  const chip = (txt, title, remove) => el('span.step', { title }, txt, el('button', { type: 'button', title: 'remove this step', onclick: remove }, '×'));
  if (T.mirror) steps.append(chip(`mirror ${T.mirror}`, 'struct_mirror', () => { const T2 = copy(); T2.mirror = null; write(T2); }));
  T.rotations.forEach(([a, d], i) => steps.append(chip(`rotate ${a} ${d > 0 ? '+' : ''}${fnum(d)}°`, 'struct_rotate',
    () => { const T2 = copy(); T2.rotations.splice(i, 1); write(T2); })));
  if (T.translate.some((t) => t)) steps.append(chip(`shift ${T.translate.map(fnum).join(', ')} m`, 'struct_translate', () => { const T2 = copy(); T2.translate = [0, 0, 0]; write(T2); }));
  if (!steps.childElementCount) steps.append(el('span.dim.small', { text: 'As in the file (no mirror, rotation or shift).' }));

  // ---- mirror
  const mir = (ax, txt, title) => btn(txt, `${title} (struct_mirror ${ax}); click again to undo`, () => { const T2 = copy(); T2.mirror = T.mirror === ax ? null : ax; write(T2); }, T.mirror === ax);

  // ---- rotate: axis + angle, then turn either way
  const axisBtns = ['x', 'y', 'z'].map((a) => btn(AXIS_TXT[a], `rotate about the ${a} axis`, () => { ui.axis = a; rerender(); }, ui.axis === a));
  const angle = el('input', { type: 'number', step: 'any', value: fnum(ui.deg), style: { width: '64px' }, title: 'angle, degrees' });
  angle.addEventListener('change', () => { const v = Number(angle.value); if (Number.isFinite(v)) ui.deg = v; });
  const turn = (sgn) => { const v = Number(angle.value); if (Number.isFinite(v)) ui.deg = v; addRot(ui.axis, sgn * Math.abs(ui.deg)); };

  // ---- move: shift by (relative), position (absolute translation), snap
  const vecIn = (arr, k, onCommit) => {
    const inp = el('input', { type: 'number', step: 'any', value: fnum(arr[k]), title: `${'xyz'[k]}, m` });
    inp.addEventListener('change', () => { const v = Number(inp.value); arr[k] = Number.isFinite(v) ? v : 0; if (onCommit) onCommit(); });
    return inp;
  };
  const applyShift = () => {
    if (!ui.shift.some(Boolean)) return;
    const T2 = copy(); T2.translate = T2.translate.map((t, k) => Math.round((t + ui.shift[k]) * 1e9) / 1e9); ui.shift = [0, 0, 0]; write(T2);
  };
  const absTr = [...T.translate];
  const commitAbs = () => { const T2 = copy(); T2.translate = [...absTr]; write(T2); };
  const nodes = typeof opts.nodes === 'function' ? opts.nodes() : null;
  const snap = () => {
    if (!nodes || !nodes.length) return;
    const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (const p of nodes) for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], p[k] || 0); hi[k] = Math.max(hi[k], p[k] || 0); }
    const span = hi[1] - lo[1];
    const full = lo[1] < -0.05 * span && hi[1] > 0.05 * span;          // both sides modelled -> centre y
    const d = [-lo[0], full ? -(lo[1] + hi[1]) / 2 : -lo[1], -(lo[2] + hi[2]) / 2];
    const T2 = copy(); T2.translate = T2.translate.map((t, k) => Math.round((t + d[k]) * 1e9) / 1e9); write(T2);
  };
  const undo = () => {
    if (!history.length) return;
    const prev = JSON.parse(history.pop());
    orientToValues(prev, m.values); onChange(); rerender();
  };

  const sect = (title, ...kids) => el('div.osect', {}, el('div.ohd', { text: title }), ...kids);
  box.append(el('div.orient', {},
    glyph, status,
    sect('Applied to the structure (in this order)', steps,
      el('div.btnrow', {},
        btn('↶ Undo', 'undo the last orientation change', undo),
        btn('Reset', 'back to the file frame', () => write({ mirror: null, rotations: [], translate: [0, 0, 0] })))),
    sect('Quick fix',
      el('div.twosel', {}, 'In the file, leading→trailing edge points', sel('chord'), 'and root→tip points', sel('span'),
        btn('Auto-orient', 'choose the rotation that brings the chord to +x and the span to +y', auto))),
    sect('Mirror',
      el('div.btnrow', {}, mir('y', 'left ↔ right', 'flip the span side'), mir('z', 'up ↔ down', 'flip upside down'), mir('x', 'front ↔ back', 'flip fore and aft'))),
    sect('Rotate',
      el('div.btnrow', {}, el('span.lb', { text: 'about' }), ...axisBtns),
      el('div.btnrow', {}, el('span.lb', { text: 'by' }), angle, el('span.dim.small', { text: '°' }),
        btn('↺ +', `rotate +angle about ${ui.axis} (right-hand rule)`, () => turn(1)),
        btn('↻ −', `rotate −angle about ${ui.axis}`, () => turn(-1)),
        ...[90, 180].map((a) => btn(`${a}°`, `set the angle to ${a}°`, () => { ui.deg = a; rerender(); })))),
    sect('Move',
      el('div.btnrow', {}, el('span.lb', { text: 'shift by' }),
        el('div.vec3', { style: { flex: '1' } }, ...[0, 1, 2].map((k) => vecIn(ui.shift, k))), btn('Apply', 'move the structure by dx, dy, dz (m)', applyShift)),
      el('div.btnrow', {}, el('span.lb', { text: 'total' }),
        el('div.vec3', { style: { flex: '1' } }, ...[0, 1, 2].map((k) => vecIn(absTr, k, commitAbs))), el('span.dim.small', { text: 'm' })),
      el('div.btnrow', {},
        btn('Snap to origin', nodes ? 'move the structure so its leading edge is at x = 0, its root (or centre line) at y = 0 and its mid-height at z = 0'
          : 'available once the structure nodes are loaded (3D view)', snap),
        el('span.dim.small', { text: nodes ? `${nodes.length} nodes` : 'nodes not loaded yet' }))),
    el('div.dim.small', { text: 'Mirror → rotate → shift are applied to the nodes and mode shapes (struct_mirror / struct_rotate / struct_translate). The 3D view follows immediately.' }),
  ));
  const snapBtn = [...box.querySelectorAll('button')].find((b) => b.textContent === 'Snap to origin');
  if (snapBtn && !nodes) snapBtn.disabled = true;
  const undoBtn = [...box.querySelectorAll('button')].find((b) => b.textContent === '↶ Undo');
  if (undoBtn && !history.length) undoBtn.disabled = true;
  requestAnimationFrame(() => drawGlyph(canvas, T, hint.chord, hint.span));
}

/** One-line summary for the header / case summary. */
export function orientSummary(values) {
  const T = orientFromValues(values);
  return orientIdentity(T) ? 'as modelled' : orientDescribe(T);
}
