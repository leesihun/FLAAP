// Heat flux view of the results (aero / heating, heating.txt): the lifting surfaces and bodies coloured by heat flux,
// wall temperature or another quantity of the boundary layer, and the same quantity along the chord or the body.
// renderHeating(h, run, main, ctrls): h = helpers of results_tab.js (getJson, onCleanup, plotBox, newPlot, ctrlRow,
// selectEl, segEl, fitButton).

import { el, clear, fmt, seriesColor } from './util.js';
import { View3D } from './view3d.js';
import { sequential, colorbar } from './colormap.js';

const QUANTITY = {
  q: ['Heat flux', 'kW/m²', 1e-3],
  Tw: ['Wall temperature', 'K', 1],
  Taw: ['Recovery temperature', 'K', 1],
  h_c: ['Film coefficient', 'W/(m² K)', 1],
  p: ['Surface pressure', 'kPa', 1e-3],
  Re_theta: ['Momentum-thickness Reynolds number', '', 1],
};
const cap = (s) => s[0].toUpperCase() + s.slice(1);

export async function renderHeating(h, run, main, ctrls) {
  main.append(el('div.empty-note', { text: 'loading the heat flux…' }));
  const [d, mesh] = await Promise.all([h.getJson(run, 'heating.txt'),
    run.files.includes('aero_mesh.txt') ? h.getJson(run, 'aero_mesh.txt').catch(() => null) : null]);
  clear(main);
  const parts = (d.parts || []).map((p) => ({ ...p, rec: d.points.slice(p.first, p.first + p.count) }));
  const surfaces = parts.filter((p) => p.kind === 'surface'), bodies = parts.filter((p) => p.kind === 'body');
  const sides = [...new Set(surfaces.map((p) => p.side))];
  const names = [...new Set(parts.map((p) => p.part))];
  const given = d.wall === 'given';
  const keys = Object.keys(QUANTITY).filter((k) => !(k === 'Tw' && given));       // one given wall temperature: nothing to map
  const sym = mesh ? !/^none$/i.test(String(mesh.symmetry || 'none')) : false;
  const st = R(run, { q: 'q', side: '', mirror: sym, view: 'iso', part: names[0], row: 0 });
  if (!names.includes(st.part)) st.part = names[0];

  const wrap = el('div.fill'), vbox = el('div.grow'), pbox = el('div');
  pbox.style.flex = '0 0 auto';
  wrap.append(vbox, pbox);
  main.append(wrap);
  const uText = (k) => (QUANTITY[k][1] ? ` ${QUANTITY[k][1]}` : '');
  const show = (r, k) => `${fmt(r[k] * QUANTITY[k][2], 4)}${uText(k)}`;
  const v3 = new View3D(vbox, { export: true, view: st.view, wheelGate: true, onHover: (f) => (f.data === undefined ? ''
    : `${f.data.part}  ${QUANTITY[st.q][0].toLowerCase()} ${show(f.data.r, st.q)} · at x ${fmt(f.data.r.x, 3)}, y ${fmt(f.data.r.y, 3)}, z ${fmt(f.data.r.z, 3)} m · ${f.data.r.turbulent ? 'turbulent' : 'laminar'}`) });
  h.onCleanup(() => v3.destroy());
  const cb = colorbar();
  vbox.append(cb.el);
  let fitted = false;

  /** The value drawn on each box of the lifting surfaces: the chosen side, or the hotter one. */
  const boxRows = () => {
    const out = new Map();
    for (const p of surfaces) {
      const other = surfaces.some((o) => o.part === p.part && o.side === st.side);
      if (st.side && other && p.side !== st.side) continue;
      for (const r of p.rec) { const o = out.get(r.box); if (!o || r.q > o.r.q) out.set(r.box, { r, part: `${p.part}, ${p.side} side` }); }
    }
    return out;
  };
  const draw = () => {
    const [word, unit, scale] = QUANTITY[st.q];
    const cells = boxRows(), all = [...cells.values()].map((c) => c.r[st.q]);
    for (const b of bodies) for (const r of b.rec) all.push(r[st.q]);
    let lo = Infinity, hi = -Infinity;
    for (const x of all) if (Number.isFinite(x)) { lo = Math.min(lo, x); hi = Math.max(hi, x); }
    if (!/^T/.test(st.q)) lo = 0;                       // temperatures start at the smallest value, the rest at 0
    if (!(hi > lo)) hi = lo + 1;
    const faces = [], signs = st.mirror ? [1, -1] : [1];
    const face = (pts, v, data) => faces.push({ pts, fill: sequential((v - lo) / (hi - lo)), stroke: 'rgba(23,33,30,0.18)', lineWidth: 0.5, data, alpha: 1 });
    if (mesh) for (const [i, c] of cells) for (const sg of signs) face(mesh.corners[i].map((p) => [p[0], sg * p[1], p[2]]), c.r[st.q], sg > 0 ? c : undefined);
    for (const b of bodies) {
      const n = b.columns, y0 = b.rec[0].y, at = (i, j) => b.rec[i * n + j];
      // the points hold one half of the body; the other half is its mirror image about the middle plane of the body
      const both = [1, -1], copies = st.mirror && Math.abs(y0) > 1e-9 ? [1, -1] : [1];
      for (let i = 0; i + 1 < b.rows; i++) for (let j = 0; j + 1 < n; j++) {
        const c = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
        const v = c.reduce((s, r) => s + r[st.q], 0) / 4;
        for (const m of both) for (const sg of copies) face(c.map((r) => [r.x, sg * (y0 + m * (r.y - y0)), r.z]), v, m > 0 && sg > 0 ? { r: c[0], part: b.part } : undefined);
      }
    }
    v3.setScene({ faces, lines: [] });
    if (!fitted) { v3.refit(); fitted = true; }
    v3.render();
    cb.set(lo * scale, hi * scale, `${word}${unit ? ` [${unit}]` : ''}`, 'seq', (x) => fmt(x, 3));
    v3.overlay.textContent = `Mach ${fmt(d.mach, 3)} · α ${fmt(d.alpha, 3)}° · ${surfaces.length ? (st.side ? `${st.side} side` : 'hotter side of each surface') : 'body'}${st.mirror && mesh ? ' · y < 0: mirror copy' : ''}`;
  };

  // the same quantity along the chord (both sides) or along the body
  let plot = null;
  const rowBox = el('div');
  const chart = () => {
    const [word, unit, scale] = QUANTITY[st.q];
    const mine = parts.filter((p) => p.part === st.part), body = mine[0].kind === 'body';
    clear(rowBox); clear(pbox);
    if (st.row >= mine[0].rows) st.row = 0;
    if (!body && mine[0].rows > 1) {
      const sta = Array.from({ length: mine[0].rows }, (_, i) => { const r = mine[0].rec[i * mine[0].columns]; return [i, `y ${fmt(r.y, 3)}, z ${fmt(r.z, 3)} m`]; });
      rowBox.append(h.ctrlRow('span station', h.selectEl(sta, st.row, (v) => { st.row = Number(v); chart(); })));
    }
    const box = h.plotBox(pbox, `${word} of ${st.part}`);
    plot = h.newPlot(box, { height: 210, xlabel: body ? 'x / length' : 'x / chord', ylabel: `${word}${unit ? ` [${unit}]` : ''}`, padX: false, legend: true });
    const line = (p, pick, name, i) => ({ name, x: pick.map((r) => r.xi), y: pick.map((r) => r[st.q] * scale), color: seriesColor(i) });
    if (body) {
      const p = mine[0], n = p.columns;
      const alphaUp = d.alpha >= 0;
      plot.setSeries([[0, alphaUp && d.alpha ? 'bottom (windward)' : 'bottom'], [(n - 1) / 2 | 0, 'side'], [n - 1, !alphaUp ? 'top (windward)' : 'top']]
        .map(([j, name], i) => line(p, p.rec.filter((_, k) => k % n === j), name, i)));
    } else plot.setSeries(mine.map((p, i) => line(p, p.rec.slice(st.row * p.columns, (st.row + 1) * p.columns), `${p.side} side`, i)));
    plot.render();
  };

  const hot = (d.stagnation || []).reduce((a, r) => (!a || r.q > a.q ? r : a), null);
  const tick = el('input', { type: 'checkbox', checked: st.mirror });
  tick.addEventListener('change', () => { st.mirror = tick.checked; fitted = false; draw(); });
  ctrls.append(...[
    h.ctrlRow('quantity', h.selectEl(keys.map((k) => [k, QUANTITY[k][0]]), st.q, (v) => { st.q = v; draw(); chart(); })),
    sides.length > 1 ? h.ctrlRow('surface side', h.selectEl([['', 'hotter side'], ...sides.map((s) => [s, cap(s)])], st.side, (v) => { st.side = v; draw(); })) : null,
    sym ? el('label.chk', {}, tick, 'mirror about y = 0') : null,
    el('h4', { text: 'View' }),
    el('div.row.gap', {}, h.segEl([['iso', 'Above'], ['below', 'Below'], ['top', 'Top'], ['side', 'Side']], st.view, (v) => { st.view = v; v3.setView(v); }), h.fitButton(v3)),
    el('h4', { text: 'Along the chord or body' }),
    names.length > 1 ? h.ctrlRow('part', h.selectEl(names.map((n) => [n, n]), st.part, (v) => { st.part = v; st.row = 0; chart(); })) : null,
    rowBox,
    hot ? el('div.desc', { text: `Hottest edge or nose: ${hot.part} ${hot.at}, radius ${fmt(hot.radius, 3)} m, ${fmt(hot.q / 1e3, 4)} kW/m², wall ${fmt(hot.Tw, 4)} K. The map shows box centres, not this line.` }) : null,
    ...heatNotes(d).map((t) => el('div.desc', { text: `${cap(t)}.` })),
    given ? el('div.desc', { text: `Heat flux into a wall held at ${fmt(d.wall_temperature, 4)} K.` })
      : el('div.desc', { text: `The wall is at the temperature where it radiates the heat it takes up (emissivity ${fmt(d.emissivity, 3)}).` }),
  ].filter(Boolean));
  draw();
  chart();
}

/** Limits of the method that the run states (heating.txt, notes): a list of sentences. */
export function heatNotes(d) {
  const n = d.notes;
  if (Array.isArray(n)) return n.map(String).filter(Boolean);
  if (!n || /^none$/i.test(String(n))) return [];
  // a list on one line: items that hold a comma are quoted
  return (String(n).match(/"[^"]*"|[^,"]+/g) || []).map((s) => s.trim().replace(/^"|"$/g, '')).filter(Boolean);
}
/** Rows of the table "hottest places": every surface side and body, then the hottest edge or nose of each part. */
export function heatRows(d) {
  const at = (r, k) => ['x', 'y', 'z'].map((a) => fmt(Math.abs(r[k(a)]) < 1e-9 ? 0 : r[k(a)], 3)).join(', ');
  const rows = (d.parts || []).map((p) => [p.part, p.kind === 'surface' ? `${p.side} side` : 'surface', p.q_max / 1e3, p.Tw_max, at(p, (a) => `${a}_max`), p.heat_rate / 1e3, p.area]);
  const hot = new Map();
  for (const r of d.stagnation || []) { const k = `${r.part}|${r.at}`; if (!hot.has(k) || r.q > hot.get(k).q) hot.set(k, r); }
  for (const r of hot.values()) rows.push([r.part, r.at, r.q / 1e3, r.Tw, at(r, (a) => a), null, null]);
  return rows;
}

/** Choices of the view per run, kept while Studio is open. */
const kept = new Map();
function R(run, first) {
  if (!kept.has(run.name)) kept.set(run.name, first);
  return kept.get(run.name);
}
