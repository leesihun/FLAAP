// Result cards of the load analyses on the Summary: V-n diagram and critical cases of a load survey (trim / survey),
// element stresses on the structure (trim with element_stress), worst gust of each load (gust / matched_filter).
// loadCards(h) gets the helpers of results_tab.js (file reader, plot box, chart stack, clean-up) and returns the cards.

import { el, clear, fmt, inSentence } from './util.js';
import { View3D } from './view3d.js';
import { sequential, colorbar } from './colormap.js';
import { gridTable, signalName, unitOf, LOAD_RE, ACT_FORMS, limitedBy } from './result_tiles.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const MAN = '#2f6db5', GUST = '#b8722c', CRIT = '#b84d48';

/** "root.Mx" -> 'Station “root” bending Mx [N m]'; "elevator.hinge" -> 'elevator hinge moment [N m]'. */
export function loadWords(n) {
  const h = String(n).match(/^(.+)\.hinge$/);
  if (h) return `${h[1]} hinge moment [N m]`;
  const s = signalName(n), u = unitOf(n);
  return u ? `${s.name} [${u}]` : s.name;
}

/** Stress that ranks an element, as flaap/stress.py _size: von Mises, extreme fibre of a bar, axial or shear stress. */
export function stressOf(group, r) {
  if (group === 'bars') return Math.max(Math.abs(r.stress_max), Math.abs(r.stress_min));
  return Math.abs(r[{ rods: 'axial_stress', panels: 'shear_stress' }[group] || 'von_mises']);
}
const GROUP = { shells: 'shell', solids: 'solid', bars: 'bar / beam', rods: 'rod', panels: 'shear panel' };

/** static.txt (modal / static) in the layout of modes.txt: nodes, one shape scaled to max |u| = 1, the element
 *  outlines; null for a file without grid coordinates (runs before the x y z columns). */
export function staticAsModes(sd) {
  const rows = (sd && Array.isArray(sd.displacements)) ? sd.displacements : [];
  if (!rows.length || !rows.every((r) => isNum(r.x) && isNum(r.y) && isNum(r.z))) return null;
  const u = rows.map((r) => [r.t1, r.t2, r.t3].map((x) => (isNum(x) ? x : 0)));
  const mag = u.map((v) => Math.hypot(...v));
  const k = mag.reduce((b, m, i) => (m > mag[b] ? i : b), 0), umax = mag[k] || 0;
  const s = umax > 0 ? 1 / umax : 0;
  return { name: 'nastran', structure: 'nastran', labels: ['static displacement'], freq_hz: [null], gen_mass: [null],
    nodes: rows.map((r) => [r.x, r.y, r.z]), node_ids: rows.map((r) => r.grid), shapes: [u.map((v) => v.map((x) => x * s))],
    shape_scale: [umax], quads: sd.quads, tris: sd.tris, edges: sd.edges, umax, umaxGrid: rows[k].grid };
}

const SIDE = { alpha: 'incidence', beta: 'sideslip (positive: wind from the right)', nz: 'load factor n_z', pitch_rate: 'pitch rate', roll_rate: 'roll rate (positive: right wing down)',
  yaw_rate: 'yaw rate (positive: nose right)', pitch_accel: 'pitch acceleration', roll_accel: 'roll acceleration', yaw_accel: 'yaw acceleration', ny: 'side load factor n_y',
  nx: 'load factor along the flight path n_x (positive: forward)' };
const sideWord = (n) => SIDE[n] || n;

export function loadCards(h) {
  const card = (main, title, ...kids) => { const c = el('div.card.rheadline', {}, el('div.rhl-head', {}, el('h4', { text: title })), ...kids); main.append(c); return c; };
  const note = (text) => el('div.desc.small.cnote', { text });

  // ------------------------------------------------------------------ load survey
  async function vnCard(run, cases, crit, main) {
    const d = await h.getJson(run, 'vn_diagram.txt').catch(() => null);
    const dia = d && Array.isArray(d.diagrams) ? d.diagrams : [];
    if (!dia.length) return;
    const body = el('div.rhl-body');
    const c = card(main, 'V-n diagram', body);
    const st = h.sub('vn'); if (!dia.some((x) => x.altitude_m === st.alt)) st.alt = dia[0].altitude_m;
    // open on the altitude whose cases govern the most loads
    if (!st.chosen) {
      const n = (a) => cases.filter((r) => r.altitude_m === a && crit.has(r.case)).reduce((s, r) => s + String(crit.get(r.case)).split(';').length, 0);
      st.alt = dia.map((x) => x.altitude_m).sort((a, b) => n(b) - n(a) || a - b)[0];
    }
    const draw = () => {
      clear(body);
      const a = st.alt, D = dia.find((x) => x.altitude_m === a);
      const lines = new Map();
      for (const r of d.lines || []) if (r.altitude_m === a) { if (!lines.has(r.line)) lines.set(r.line, { x: [], y: [] }); const L = lines.get(r.line); L.x.push(r.V_eas); L.y.push(r.n); }
      const ser = [];
      let gm = 0, mm = 0;
      for (const [n, L] of lines) {
        const gust = /^gust/.test(n);
        ser.push({ name: gust ? 'gust lines' : 'maneuver envelope', ...L, color: gust ? GUST : MAN, dash: gust ? '5 4' : undefined, width: gust ? 1.5 : 2.2, noLegend: (gust ? gm++ : mm++) > 0 });
      }
      const here = cases.filter((r) => r.altitude_m === a && isNum(r.V_eas) && isNum(r.nz));
      const plain = here.filter((r) => !crit.has(r.case));
      if (plain.length) ser.push({ name: 'flight cases', x: plain.map((r) => r.V_eas), y: plain.map((r) => r.nz), color: '#4a5753', points: true, opacity: 0 });
      const p = h.newPlot(h.plotBox(body, ''), { height: 330, xlabel: 'equivalent airspeed [m/s]', ylabel: 'load factor n_z', legend: true, exportName: `vn_diagram_h${a}` });
      const bare = (n) => String(n).replace(new RegExp(`^h${a}_`), '');
      p.setSeries(ser).setHLines([{ y: 0, dash: 'none', color: 'rgba(125,136,132,0.45)' }])
        .setMarks(here.filter((r) => crit.has(r.case)).map((r) => ({ x: r.V_eas, y: r.nz, color: CRIT, label: bare(r.case) }))).render();
      const sp = [['V_S1', D.VS1], ['V_A', D.VA], ['V_C', D.VC], ['V_D', D.VD]].filter(([, v]) => isNum(v)).map(([n, v]) => `${n} ${fmt(v, 4)}`).join(', ');
      body.append(note(`Red diamonds: cases that give the largest or smallest value of a load. Speeds (EAS): ${sp} m/s. Limit load factors ${fmt(D.n_max, 3)} and ${fmt(D.n_min, 3)}.` +
        (isNum(D.U_de_VC) && isNum(D.delta_n_VC) ? ` Gust at V_C: U_de ${fmt(D.U_de_VC, 4)} m/s gives Δn = ±${fmt(D.delta_n_VC, 3)} (alleviation factor ${fmt(D.K_g, 3)}).` : '')));
    };
    if (dia.length > 1) {
      c.querySelector('.rhl-head').append(h.segEl(dia.map((x) => [x.altitude_m, `${fmt(x.altitude_m, 5)} m`]), st.alt, (v) => { st.alt = Number(v); st.chosen = true; draw(); }));
    }
    draw();
  }

  // 'max root.Fz; max root.Mx; min elev.hinge' -> 'max root Fz, Mx; min elev hinge' (the span cuts are left out)
  const governs = (s) => {
    const g = new Map();
    for (const x of String(s || '').split('; ')) {
      const m = x.match(/^(max|min) (.+)\.(\w+)$/);
      if (!m || /^span\d+$/.test(m[2])) continue;
      const k = `${m[1]} ${m[2]}`;
      g.set(k, [...(g.get(k) || []), m[3]]);
    }
    return [...g].map(([k, c]) => `${k} ${c.join(', ')}`).join('; ');
  };
  /** One flight case of the survey: open its own results in Studio, read or download its load set. */
  function caseRow(run, cases, crit) {
    const ok = cases.filter((r) => r.status === 'ok');
    if (!ok.length || !h.openRun) return null;
    const st = h.sub('case');
    if (!ok.some((r) => r.case === st.c)) st.c = (ok.find((r) => crit.has(r.case)) || ok[0]).case;
    const row = el('div.row.gap', { style: { margin: '8px 0 2px', alignItems: 'center', flexWrap: 'wrap' } });
    const draw = () => {
      clear(row);
      const r = ok.find((x) => x.case === st.c) || ok[0];
      const sel = el('select', { 'aria-label': 'Flight case', onchange: (e) => { st.c = e.target.value; draw(); } },
        ok.map((x) => el('option', { value: x.case, text: x.case + (crit.has(x.case) ? ' (critical)' : ''), selected: x.case === r.case })));
      const set = typeof r.load_set === 'string' && r.load_set !== '-' ? r.load_set : '';
      row.append(el('b.small', { text: 'Case' }), sel,
        el('button.btn.small', { text: 'Open this case', title: `Its own results: trim, station loads, stresses (cases/${r.case}/)`, onclick: () => h.openRun(`${run.name}/cases/${r.case}`) }),
        set ? el('a.btn.small', { href: h.download(run, set), download: set.split('/').pop(), text: `Download its load set (${set.split('/').pop()})`, title: set }) : el('span.small.dim', { text: 'no load set: switch on “Write the FE load set (net loads)”' }));
    };
    draw();
    return row;
  }
  async function surveyCards(run, res, main) {
    const [cd, ld] = await Promise.all(['survey_cases.txt', 'survey_loads.txt'].map((f) => h.getJson(run, f).catch(() => null)));
    const cases = cd && Array.isArray(cd.cases) ? cd.cases : [];
    const sm = res.summary || {};
    const crit = new Map(Object.entries(sm.critical_cases || {}));
    if (run.files.includes('vn_diagram.txt')) await vnCard(run, cases, crit, main);
    // loads_output: the station loads of each case's load set (grid loads) replace the trim's box sums in the table, so
    // that the critical case is that of the load set an engineer takes to the FE model
    const net = new Map((ld && Array.isArray(ld.net_envelope) ? ld.net_envelope : []).map((r) => [r.load, r]));
    const env = (ld && Array.isArray(ld.envelope) ? ld.envelope : []).map((r) => net.get(r.load) || r);
    if (env.length) {
      const boxOf = new Map((ld.envelope || []).map((r) => [r.load, r]));
      const differ = [...net.keys()].some((k) => { const a = net.get(k), b = boxOf.get(k); return b && Math.abs(a.max - b.max) > 5e-3 * Math.max(Math.abs(a.max), Math.abs(b.max), 1e-9); });
      card(main, 'Critical case of each load', el('div.rscroll', {}, gridTable(['load', 'largest', 'case', 'smallest', 'case', ...(differ ? ['box sum, largest'] : [])],
        env.map((r) => [...(r.max === 0 && r.min === 0 ? [loadWords(r.load), 0, 'zero in every case', 0, ''] : [loadWords(r.load), r.max, r.max_case, r.min, r.min_case]),
          ...(differ ? [net.has(r.load) ? boxOf.get(r.load).max : null] : [])]))),
      note(net.size ? `Station loads: the load carried by the structure, as in each case's load set (air load moved onto the grids by the spline plus their inertia; moments about the station point).${differ ? ' “Box sum” is the trim\'s own station load (air load of the boxes beyond the cut), which the spline partly puts on grids on the cut.' : ''} Hinge moments: air load of the control. The loads that act at the same time as each extreme are in survey_loads.txt (Tables).`
        : 'The loads that act at the same time as each extreme are in survey_loads.txt (Tables). Station loads: air load of the boxes beyond the cut plus the inertia of the grids beyond it, moments about the station point.'),
      caseRow(run, cases, crit));
    }
    if (h.has(run, 'spanload_survey.txt')) {
      const body = el('div.rhl-body');
      card(main, 'Spanwise loads of the cases', body);
      await h.spanloadPanel(run, 'survey', body, { embedded: true });
    }
    if (cases.length) {
      const ctl = Object.keys(cases[0]).filter((k) => /_deg$/.test(k) && k !== 'alpha_deg');
      const ms = cases.some((r) => isNum(r.max_stress_Pa));
      const bad = cases.some((r) => r.status !== 'ok'), lim = cases.some((r) => r.at_limit && r.at_limit !== '-');
      const num = (v) => (isNum(v) ? v : null);
      const tbl = gridTable(['case', 'altitude [m]', 'V TAS [m/s]', 'V EAS [m/s]', 'Mach', 'n_z', 'alpha [deg]', ...ctl.map((k) => `${k.replace(/_deg$/, '')} [deg]`),
        'root Fz [N]', 'root Mx [N m]', 'root My [N m]', ...(ms ? ['largest stress [MPa]'] : []), ...(lim ? ['at its limit'] : []), ...(bad ? ['status'] : []), 'gives the extreme of'],
      cases.map((r) => [r.case, num(r.altitude_m), num(r.V_tas), num(r.V_eas), num(r.mach), num(r.nz), num(r.alpha_deg), ...ctl.map((k) => num(r[k])), num(r.root_Fz), num(r.root_Mx), num(r.root_My),
        ...(ms ? [isNum(r.max_stress_Pa) ? r.max_stress_Pa / 1e6 : null] : []), ...(lim ? [r.at_limit === '-' ? '' : r.at_limit] : []),
        ...(bad ? [r.status === 'ok' ? 'ok' : `not trimmed: ${r.reason || ''}`] : []), governs(crit.get(r.case))]));
      main.append(el('details.card.rfold', { open: cases.length <= 40 }, el('summary', { text: `Flight cases (${cases.length})` }), el('div.rscroll', {}, tbl),
        note('Root loads: wing root cut (first automatic span cut, main wing only): air load of the boxes plus the inertia of the grids beyond the cut, moments about the local quarter chord. Mach = Mach number of the aerodynamics of the case.')));
    }
    // the stresses of the case with the highest one
    const w = sm.max_stress;
    if (w && w.case) await stressCard(run, `cases/${w.case}/element_stress.txt`, main, w.stress_allowable ?? null, w.case).catch(() => null);
  }

  // ------------------------------------------------------------------ element stresses
  // leftFile: the left side of a trim made of two half models, drawn as the mirror image of its right-hand elements
  async function stressCard(run, file, main, allow = null, ofCase = '', leftFile = '') {
    const d = await h.getJson(run, file), dl = leftFile ? await h.getJson(run, leftFile) : null;
    const groups = Object.keys(GROUP).filter((g) => Array.isArray(d[g]) && d[g].length);
    if (!groups.length) return;
    // the element outlines: modes.txt, or for modal / static (no modes) the grids and elements of static.txt
    const md = run.files.includes('modes.txt') ? await h.getJson(run, 'modes.txt').catch(() => null)
      : run.files.includes('static.txt') ? staticAsModes(await h.getJson(run, 'static.txt').catch(() => null)) : null;
    // what was loaded: the deck's own loads (modal / static) or the net loads of a trim / survey case
    const deckLoads = run.model === 'modal' && run.mode === 'static';
    const sd = deckLoads && run.files.includes('static.txt') ? await h.getJson(run, 'static.txt').catch(() => null) : null;
    const loadsWords = deckLoads ? `the loads of the deck (${sd ? `SUBCASE ${sd.subcase}, load set ${sd.load_set}, SPC ${sd.spc_set}` : 'its SUBCASE'}; no aerodynamics)`
      : 'the net loads (air loads, inertia and applied forces)';
    // a response over time: each element at the instant of its largest stress, in turbulence its RMS
    const inTime = groups.some((g) => d[g].some((r) => isNum(r.t))), withRun = groups.some((g) => d[g].some((r) => r.run));
    const timeWords = isNum(d.U_sigma) ? ` Every element with ${String(d.basis || '')}.` : inTime ? ` Every element is shown at the instant of its largest stress; ${String(d.basis || '')}.` : '';
    const list = (o, left) => groups.flatMap((g) => (o[g] || []).map((r) => ({ g, r, s: stressOf(g, r), c: [r.x, r.y, r.z], left }))).filter((x) => isNum(x.s));
    const all = list(d, false);
    const reach = Math.max(...all.map((x) => Math.abs(x.c[1])), 1e-9);
    for (const x of all) x.mid = Math.abs(x.c[1]) < 1e-6 * reach;                        // in the symmetry plane: once
    if (dl) all.push(...list(dl, true).filter((x) => Math.abs(x.c[1]) >= 1e-6 * reach));
    const mir = (p, x) => (x.left ? [p[0], -p[1], p[2]] : p);
    if (!all.length) return;
    const smax = Math.max(...all.map((x) => x.s)), top = all.reduce((a, x) => (x.s > a.s ? x : a));
    const box = el('div', { style: { height: '380px', position: 'relative' } });
    card(main, `Element stresses${dl ? ', right and left side' : ofCase ? ` · case ${ofCase}` : ''}`,
      note(`Static solution of the finite element model for ${loadsWords}: ${d.solution || ''}. Colour: von Mises stress at the element centre, ` +
        `the larger of both faces of a shell${groups.includes('bars') ? '; extreme fibre stress of a bar' : ''}. The red dot marks the highest one.${timeWords}${dl ? ' The stresses of the two sides come from the sum and the difference of the displacements of the two half models.' : ''}`), box);
    const v3 = new View3D(box, { export: true, wheelGate: true });
    h.onCleanup(() => v3.destroy());
    // the elements of modes.txt carry no ids: each stress row finds its element by the position of the centre
    const faces = [], lines = [], points = [];
    const P = (md && md.nodes) || [];
    const cen = (q) => [0, 1, 2].map((k) => q.reduce((a, i) => a + P[i][k], 0) / q.length);
    const lo = [0, 1, 2].map((k) => Math.min(...all.map((x) => x.c[k]), ...P.map((p) => p[k]))), hi = [0, 1, 2].map((k) => Math.max(...all.map((x) => x.c[k]), ...P.map((p) => p[k])));
    const L = Math.max(...hi.map((x, k) => x - lo[k])) || 1, tol = 1e-4 * L;
    const key = (c, o = [0, 0, 0]) => c.map((x, k) => Math.round((x - lo[k]) / tol) + o[k]).join(',');
    const poly = new Map();
    for (const q of [...((md && md.quads) || []), ...((md && md.tris) || [])]) poly.set(key(cen(q)), q);
    const edge = new Map(((md && md.edges) || []).map((q) => [key(cen(q)), q]));
    const find = (map, c) => { for (const i of [0, -1, 1]) for (const j of [0, -1, 1]) for (const k of [0, -1, 1]) { const q = map.get(key(c, [i, j, k])); if (q) return q; } return null; };
    let lost = 0;
    for (const x of all) {
      const col = sequential(smax > 0 ? x.s / smax : 0);
      const q = x.g === 'bars' || x.g === 'rods' ? null : find(poly, x.c), e = q ? null : find(edge, x.c);
      if (q) faces.push({ pts: q.map((i) => mir(P[i], x)), fill: col, stroke: 'rgba(40,52,48,0.25)', lineWidth: 0.4 });
      else if (e) lines.push({ a: mir(P[e[0]], x), b: mir(P[e[1]], x), color: col, width: 4 });
      else { points.push({ p: mir(x.c, x), color: col, r: 3.2 }); lost += 1; }
    }
    points.push({ p: mir(top.c, top), color: CRIT, r: 5 });
    v3.setScene({ faces, lines, points, labels: [{ p: mir(top.c, top), text: `${fmt(smax / 1e6, 4)} MPa` }] });
    const cb = colorbar(); box.append(cb.el);
    cb.set(0, smax / 1e6, 'stress [MPa]', 'seq');
    v3.refit(); v3.render();
    const cols = ['element', ...(dl ? ['side'] : []), 'type', 'stress [MPa]', 'x [m]', 'y [m]', 'z [m]', ...(inTime ? ['t [s]'] : []), ...(withRun ? ['run'] : []), ...(isNum(allow) ? ['margin of safety'] : [])];
    const rows = all.slice().sort((a, b) => b.s - a.s).slice(0, 10).map((x) => [x.r.element, ...(dl ? [x.mid ? 'centre' : x.left ? 'left' : 'right'] : []), GROUP[x.g], x.s / 1e6, ...mir(x.c, x), ...(inTime ? [x.r.t] : []), ...(withRun ? [x.r.run] : []), ...(isNum(allow) ? [allow / x.s - 1] : [])]);
    box.after(el('div.small', { style: { marginTop: '8px' } }, el('b', { text: `Highest ${rows.length} of ${all.length} elements` }), gridTable(cols, rows)),
      note(`Every element with its face stresses${Array.isArray(d.plies) && d.plies.length ? ', ply stresses' : ''} and section loads is in ${file}${dl ? ` and ${leftFile}` : ''} (Tables).` +
        (lost && lost < all.length ? ` ${lost} elements without a drawn shape are shown as dots at their centres.` : lost ? ' The element shapes are not in modes.txt: each element is a dot at its centre.' : '')));
  }

  // ------------------------------------------------------------------ worst gust of each load (matched filter)
  async function matchedCards(run, res, main) {
    const d = await h.getJson(run, 'matched_filter.txt').catch(() => null);
    const rows = d && Array.isArray(d.loads) ? d.loads : [];
    if (!rows.length) return;
    const st = h.sub('mf'); if (!rows.some((r) => r.load === st.load)) st.load = rows[0].load;
    const body = el('div.rhl-body');
    const c = card(main, 'Worst gust and the loads it causes', body);
    const draw = async () => {
      const load = st.load, f = `timehist_matched_${load.replace(/[^A-Za-z0-9]+/g, '_')}.txt`;
      const t = h.has(run, f) ? await h.getJson(run, f).catch(() => null) : null;
      if (st.load !== load) return;
      clear(body);
      if (!t) { body.append(note(`The time history ${f} is not in this run.`)); return; }
      const S = t.series || {}, G = 'wg [m/s]', names = Object.keys(S);
      const order = [G, load, ...names.filter((n) => n !== G && n !== load)].filter((n) => S[n]);
      // the record is long: open on the part where the gust or the load is above 3 % of its peak
      let i0 = Infinity, i1 = -1;
      for (const n of [G, load]) { const pk = Math.max(...S[n].map(Math.abs)); S[n].forEach((v, i) => { if (Math.abs(v) > 0.03 * pk) { i0 = Math.min(i0, i); i1 = Math.max(i1, i); } }); }
      const sk = h.sub(`hl:${f}`);
      if (!sk.hidden) { sk.hidden = {}; if (i1 > i0) sk.xwin = [t.t[i0], t.t[i1]]; }
      // the actuator signals are written in rad: shown in degrees, like the largest values above
      const rad = (n) => /^rad(\/s)?$/.test(String((t.units || {})[n] || ''));
      const ctlName = (n) => ctl(n.replace(/:(limited|nonlinear)$/, '')), lim = names.some((n) => n.endsWith(':limited')), nle = names.some((n) => n.endsWith(':nonlinear'));      // the same gust with the actuator limits
      const unit = (n) => (rad(n) ? String(t.units[n]).replace('rad', 'deg') : unitOf(n, t.units));
      const ctl = (n) => (rad(n) && n.endsWith('_dot') ? `${n.slice(0, -4)}, rate` : rad(n) ? `${n}, deflection` : signalName(n).name);
      h.groupedCharts(body, el('div'), { x: t.t, series: Object.fromEntries(order.map((n) => [n, rad(n) ? S[n].map((v) => v * 180 / Math.PI) : S[n]])), xlabel: 't [s]', key: `hl:${f}`, height: 165,
        titleOf: (g) => (g === G ? 'Gust velocity' : ctlName(g) + (g === load ? ' (the load this gust maximises)' : '')), labelOf: (n) => (n === G ? 'gust' : n.endsWith(':limited') ? (nle ? `nonlinear elements and ${limitedBy(res.summary)}` : `with ${limitedBy(res.summary)}`) : n.endsWith(':nonlinear') ? 'with the nonlinear elements' : nle ? 'linear' : lim ? 'without limits' : ctl(n)),
        ylabelOf: (g) => (g === G ? 'w_g [m/s]' : LOAD_RE.test(g) ? loadWords(g).replace(/^.* (\S+ \[)/, '$1') : /^dn[zy]$/.test(g) ? `${g === 'dnz' ? 'Δn_z' : 'Δn_y'} [${unit(g) || 'g'}]` : unit(g) ? `[${unit(g)}]` : '') });
      body.append(note(`Every gust of the same turbulence energy gives a smaller ${inSentence(signalName(load).name)}. The peak is at t = 0. Double-click a chart for the whole record. The gust with the opposite sign gives all loads with the opposite sign.`));
    };
    if (rows.length > 1) c.querySelector('.rhl-head').append(h.segEl(rows.map((r) => [r.load, signalName(r.load).name]), st.load, (v) => { st.load = v; draw(); }));
    await draw();
    const loop = res.model === 'ase', use = (res.summary || {}).actuator_use || {};      // closed loop: next to fixed controls
    const uses = loop ? Object.keys(use[rows[0].load] || {}) : [];
    const limd = loop && rows.some((r) => isNum(r.peak_limited)), nld = loop && rows.some((r) => isNum(r.peak_nonlinear));
    const useCol = (k) => { for (const [p, q, , word, u, w] of ACT_FORMS) for (const [x, t] of [[p, `${word}${u && ` [${u}]`}`], [q, `rate [${w}]`]]) if (k.endsWith(`_${x}`)) return `${k.slice(0, -x.length - 1)} ${t}`; return k; };
    card(main, 'Largest loads', el('div.rscroll', {}, gridTable(['load', ...(loop ? ['fixed controls', 'control law = U_σ × Ā', 'change [%]', ...(nld ? ['same gust, nonlinear elements'] : []), ...(limd ? [nld ? `same gust, nonlinear elements and ${limitedBy(res.summary)}` : `same gust, ${limitedBy(res.summary)}`] : [])] : ['largest value = U_σ × Ā']), 'Ā, per 1 m/s rms', 'check: time integration', 'gust max [m/s]', 'gust min [m/s]', ...uses.map(useCol)],
      rows.map((r) => [loadWords(r.load), ...(loop ? [r.peak_open ?? null, r.peak, isNum(r.reduction) ? Math.round(-1000 * r.reduction) / 10 : null, ...(nld ? [r.peak_nonlinear ?? null] : []), ...(limd ? [r.peak_limited ?? null] : [])] : [r.peak]), r.A_bar, r.time_integration_peak, r.gust_max, r.gust_min, ...uses.map((k) => (use[r.load] || {})[k] ?? null)]))),
    loop ? note(`${uses.length ? `The actuator columns are the largest deflection (or force) and rate in the worst gust of that load${limd ? ' without limits. The worst gust is that of the control law without limits; another gust can give a larger load with them' : '; the limits of the actuators are not applied'}. ` : ''}${nld ? 'The worst gust is that of the linear loop; the nonlinear elements answer the same gust in time, and another gust can give a larger load with them. ' : ''}${rows.some((r) => isNum(r.peak_open)) ? '' : 'Without the control law the aircraft is unstable at this speed: there is no value with fixed controls.'}`) : '',
    note(`U_σ = ${fmt(d.U_sigma, 4)} m/s. The values are increments about the 1 g loads, plus or minus.`));
    const cor = Array.isArray(d.correlated) ? d.correlated : [];
    if (cor.length) {
      const ks = Object.keys(cor[0]).filter((k) => k !== 'matched_load');
      card(main, 'Loads at the same instant', el('div.rscroll', {}, gridTable(['when this load peaks', ...ks.map(loadWords)], cor.map((r) => [loadWords(r.matched_load), ...ks.map((k) => r[k])]))));
    }
  }

  // ------------------------------------------------------------------ right and left side of an asymmetric condition
  async function sidesCard(run, main) {
    const d = await h.getJson(run, 'trim_sides.txt');
    const list = (k) => (Array.isArray(d[k]) ? d[k] : []);
    const vars = list('variables'), ctl = list('controls'), mid = list('centre_controls'), loads = list('loads'), fin = list('centre_loads'), span = list('span');
    const part = (t, ...kids) => el('div', { style: { marginTop: '10px' } }, el('b.small', { text: t }), ...kids);
    const kids = [note('Sum (right) and difference (left) of the symmetric and the antisymmetric half-model trim. The left values are given as if the left wing were the right one: ' +
      `bending up is positive and a deflection has the same sense on both sides. The other values on this page belong to the ${d.symmetric_run === 'this run' ? 'symmetric' : 'antisymmetric'} half only.`)];
    if (vars.length) kids.push(part('Flight condition', el('div.rscroll', {}, gridTable(['variable', 'value', 'unit', 'from the half'], vars.map((r) => [sideWord(r.name), r.value, r.unit, r.from])))));
    if (ctl.length || mid.length) {
      kids.push(part('Control surfaces', el('div.rscroll', {}, gridTable(['control', 'right [deg]', 'left [deg]', 'hinge moment right [N m]', 'hinge moment left [N m]'],
        ctl.map((r) => [r.control, r.right_deg, r.left_deg, r.right_hinge, r.left_hinge])))));
      if (mid.length) kids.push(el('div.rscroll', { style: { marginTop: '6px' } }, gridTable(['control on the centreline', 'angle [deg]', 'hinge moment, whole surface [N m]'], mid.map((r) => [r.control, r.deg, r.hinge]))));
    }
    if (loads.length) {
      kids.push(part(`Station loads (${d.loads_part})`, el('div.rscroll', {}, gridTable(['load', 'right', 'left', 'symmetric part', 'antisymmetric part'],
        loads.map((r) => [loadWords(r.load), r.right, r.left, r.symmetric, r.antisymmetric])))));
    }
    if (fin.length) kids.push(el('div.rscroll', { style: { marginTop: '6px' } }, gridTable(['load of a centreline surface', 'whole surface'], fin.filter((r) => r.whole).map((r) => [loadWords(r.load), r.whole]))));
    if (run.files.includes('nodal_loads_sides.txt')) kids.push(note('The net force and moment at every grid of both sides are in nodal_loads_sides.txt (Tables).'));
    const c = card(main, 'Right and left side', ...kids);
    if (!span.length) return;
    const st = h.sub('sides'), Q = { Mx: ['Bending', 'bending moment Mx [N m]'], Fz: ['Shear', 'shear force Fz [N]'], My: ['Torsion', 'torsion moment My [N m]'] };
    if (!Q[st.q]) st.q = 'Mx';
    const body = el('div'), head = el('div.rhl-head', { style: { marginTop: '12px' } }, el('b.small', { text: `Along the span${d.span_part ? ` (${d.span_part})` : ''}` }),
      h.segEl(Object.entries(Q).map(([k, w]) => [k, w[0]]), st.q, (v) => { st.q = v; draw(); }));
    c.append(head, body);
    const draw = () => {
      clear(body);
      const x = span.map((r) => r.y);
      h.newPlot(h.plotBox(body, ''), { height: 300, xlabel: 'distance from the symmetry plane [m]', ylabel: Q[st.q][1], padX: false, legend: true, exportName: `trim_sides_${st.q}` })
        .setSeries([['right side', 'right'], ['left side', 'left']].map(([name, k]) => ({ name, x, y: span.map((r) => r[`${st.q}_${k}`]), width: 2 })))
        .setHLines([{ y: 0, dash: 'none', color: 'rgba(125,136,132,0.45)' }]).render();
    };
    draw();
  }

  return { surveyCards, stressCard, matchedCards, sidesCard };
}
