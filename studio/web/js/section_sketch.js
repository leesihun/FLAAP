// Typical-section schematic (plant `section` of the freeplay and ASE routes): a live SVG of the 2-D wing section.
// Conventions as flaap/models/typical_section.py: positions in semichords b from mid-chord, positive aft; elastic
// axis at a b, hinge at c b, c.g. at (a + x_alpha) b; h plunge positive up, alpha nose up, beta trailing edge down.

const NS = 'http://www.w3.org/2000/svg';
const W = 640, H = 300, X0 = 320, Y0 = 150, R = 240;      // view box; mid-chord at (X0, Y0); semichord R px

function s(tag, attrs = {}, text) {
  const n = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) if (v !== undefined && v !== null) n.setAttribute(k, v);
  if (text !== undefined) n.textContent = text;
  return n;
}
const num = (v, d) => { const x = Number(Array.isArray(v) ? v[0] : String(v ?? '').trim() === '' ? NaN : v); return Number.isFinite(x) ? x : d; };
const nf = (v) => (Number.isFinite(v) ? String(Number(v.toPrecision(4))) : '–');
let seq = 0;
const clampX = (u) => Math.max(-1.25, Math.min(1.25, u));

/** NACA 0012-like half thickness at chord fraction t (0 = leading edge), in px of a chord of 2R. */
function halfT(t) {
  t = Math.max(0, Math.min(1, t));
  return 2 * R * 0.45 * (0.2969 * Math.sqrt(t) - 0.126 * t - 0.3516 * t * t + 0.2843 * t ** 3 - 0.1036 * t ** 4);
}
function contour(u0, u1, rot = null) {       // closed outline between chord positions u0..u1 (semichords)
  const pts = [];
  const n = 28;
  for (let i = 0; i <= n; i++) { const u = u0 + (u1 - u0) * i / n; pts.push([u, -halfT((u + 1) / 2)]); }
  for (let i = n; i >= 0; i--) { const u = u0 + (u1 - u0) * i / n; pts.push([u, halfT((u + 1) / 2)]); }
  return pts.map(([u, y]) => {
    let px = X0 + u * R, py = Y0 + y;
    if (rot) {                                // rotate about (rot.x, Y0) by rot.ang (rad, positive = trailing edge down)
      const dx = px - rot.x, dy = py - Y0, c = Math.cos(rot.ang), sn = Math.sin(rot.ang);
      px = rot.x + dx * c - dy * sn; py = Y0 + dx * sn + dy * c;
    }
    return `${px.toFixed(1)},${py.toFixed(1)}`;
  }).join(' ');
}
function zigzag(x, y0, y1, n = 6, w = 9) {   // vertical spring from y0 down to y1
  const pts = [[x, y0], [x, y0 + 6]];
  const h = (y1 - y0 - 12) / n;
  for (let i = 0; i < n; i++) pts.push([x + (i % 2 ? -w : w), y0 + 6 + h * (i + 0.5)]);
  pts.push([x, y1 - 6], [x, y1]);
  return pts.map((p) => p.map((q) => q.toFixed(1)).join(',')).join(' ');
}
function coil(cx, cy, r0, r1, turns = 1.6, start = -Math.PI / 2) {   // torsion spring as a spiral
  const pts = [];
  const n = 60;
  for (let i = 0; i <= n; i++) {
    const t = i / n, ang = start + t * turns * 2 * Math.PI, r = r0 + (r1 - r0) * t;
    pts.push(`${(cx + r * Math.cos(ang)).toFixed(1)},${(cy + r * Math.sin(ang)).toFixed(1)}`);
  }
  return pts.join(' ');
}

/**
 * Draw the section into `host` (an element; its content is replaced by one SVG).
 * get(key) returns the current value of a config key (typed, written or default), or undefined.
 * opts.freeplay: also draw the hinge gap (freeplay_deg, preload_deg); opts.compact: smaller labels set.
 */
export function drawSection(host, get, opts = {}) {
  const b = num(get('section_b'), 0.125);
  const a = num(get('section_a'), -0.5), c = num(get('section_c'), 0.5);
  const xa = num(get('section_x_alpha'), 0.66), xb = num(get('section_x_beta'), 0.0028);
  const fh = num(get('section_f_h'), NaN), fa = num(get('section_f_alpha'), NaN), fb = num(get('section_f_beta'), NaN);
  const m = num(get('section_mass'), NaN), mt = num(get('section_total_mass'), m);
  const ra = num(get('section_r_alpha2'), NaN), rb = num(get('section_r_beta2'), NaN);
  const xEA = X0 + clampX(a) * R, xH = X0 + clampX(c) * R, xCG = X0 + clampX(a + xa) * R;
  const id = `sec${++seq}`;           // marker / pattern ids unique per drawing (two sketches can be on the page)
  const svg = s('svg', { viewBox: opts.compact ? `0 ${Y0 - 108} ${W} 222` : `0 0 ${W} ${H}`, class: 'sec-svg', role: 'img',
    'aria-label': `Typical section: chord ${nf(2 * b)} m, elastic axis a = ${nf(a)}, hinge c = ${nf(c)}, c.g. at ${nf(a + xa)} semichords` });
  svg.append(s('defs', {}), s('title', {}, 'Typical section (semichords b from mid-chord, positive aft)'));
  svg.querySelector('defs').innerHTML =
    `<marker id="${id}Arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">`
    + '<path d="M0,0 L10,5 L0,10 z" fill="currentColor"/></marker>'
    + `<pattern id="${id}Hatch" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">`
    + '<line x1="0" y1="0" x2="0" y2="6" stroke="currentColor" stroke-width="1.2"/></pattern>';
  const g = (cls) => { const n = s('g', { class: cls }); svg.append(n); return n; };

  // chord dimension (top): 2b, mid-chord tick
  const dim = g('sec-dim');
  if (opts.compact) dim.setAttribute('display', 'none');
  const yD = 34;
  dim.append(s('line', { x1: X0 - R, y1: yD, x2: X0 + R, y2: yD, 'marker-start': `url(#${id}Arr)`, 'marker-end': `url(#${id}Arr)` }));
  dim.append(s('text', { x: X0 + R * 0.5, y: yD - 6, 'text-anchor': 'middle' }, `chord 2b = ${nf(2 * b)} m`));
  dim.append(s('line', { x1: X0, y1: yD + 4, x2: X0, y2: Y0 + 34, class: 'sec-mid' }));
  dim.append(s('text', { x: X0 - 4, y: yD - 6, 'text-anchor': 'end' }, 'mid-chord'));
  for (const [u, t] of [[-1, '−b'], [1, '+b']]) dim.append(s('text', { x: X0 + u * R, y: yD + 16, 'text-anchor': 'middle', class: 'sec-small' }, t));

  // airfoil: main part up to the hinge, flap behind it
  const body = g('sec-body');
  const cH = Math.max(-0.98, Math.min(0.98, c));
  body.append(s('polygon', { points: contour(-1, cH), class: 'sec-wing' }));
  const fp = opts.freeplay ? { d0: Math.abs(num(get('freeplay_deg'), 1)), pre: num(get('preload_deg'), 0) } : null;
  if (fp) {
    // the gap: the flap is free inside [pre - d0, pre + d0]; drawn enlarged when small so it can be seen
    const k = fp.d0 > 0 && fp.d0 < 6 ? Math.min(8, Math.round(6 / fp.d0)) : 1;
    const rad = (d) => d * k * Math.PI / 180;
    const L = (1 - cH) * R + 8;
    const p = (ang) => [xH + L * Math.cos(ang), Y0 + L * Math.sin(ang)];
    const [x1, y1] = p(rad(fp.pre - fp.d0)), [x2, y2] = p(rad(fp.pre + fp.d0));
    const gap = g('sec-gap');
    gap.append(s('path', { d: `M${xH},${Y0} L${x1.toFixed(1)},${y1.toFixed(1)} A${L},${L} 0 0 1 ${x2.toFixed(1)},${y2.toFixed(1)} Z` }));
    for (const d of [fp.pre - fp.d0, fp.pre + fp.d0]) {
      gap.append(s('polygon', { points: contour(cH, 1, { x: xH, ang: rad(d) }), class: 'sec-flap-ghost' }));
    }
    const lab = `freeplay ±${nf(fp.d0)}°${fp.pre ? `, preload ${nf(fp.pre)}°` : ''}${k > 1 ? ` (drawn ×${k})` : ''}`;
    gap.append(s('text', { x: Math.min(W - 6, X0 + R + 4), y: Y0 + 100, 'text-anchor': 'end', class: 'sec-gap-t', 'data-sec': 'gap' }, lab));
  }
  body.append(s('polygon', { points: contour(cH, 1), class: 'sec-flap' }));

  // plunge spring K_h from the elastic axis to the ground, pitch coil about it, flap coil about the hinge
  const spr = g('sec-spring');
  const yG = H - 52;
  spr.append(s('polyline', { points: zigzag(xEA, Y0 + 8, yG) }));
  spr.append(s('rect', { x: xEA - 22, y: yG, width: 44, height: 8, fill: `url(#${id}Hatch)`, stroke: 'none', class: 'sec-ground' }));
  spr.append(s('line', { x1: xEA - 22, y1: yG, x2: xEA + 22, y2: yG }));
  spr.append(s('polyline', { points: coil(xEA, Y0, 7, 20, 1.5, Math.PI) }));
  spr.append(s('polyline', { points: coil(xH, Y0, 5, 13, 1.3, Math.PI) }));

  // points: elastic axis (circle + cross), hinge (circle), c.g. (quartered disc)
  const pts = g('sec-pts');
  pts.append(s('circle', { cx: xEA, cy: Y0, r: 5, class: 'sec-ea' }));
  pts.append(s('line', { x1: xEA - 8, y1: Y0, x2: xEA + 8, y2: Y0, class: 'sec-ea' }));
  pts.append(s('line', { x1: xEA, y1: Y0 - 8, x2: xEA, y2: Y0 + 8, class: 'sec-ea' }));
  pts.append(s('circle', { cx: xH, cy: Y0, r: 3.5, class: 'sec-hinge' }));
  const cg = s('g', { class: 'sec-cg', transform: `translate(${xCG.toFixed(1)},${Y0})` });
  cg.append(s('circle', { r: 6 }), s('path', { d: 'M0,0 L6,0 A6,6 0 0 1 0,6 Z M0,0 L-6,0 A6,6 0 0 1 0,-6 Z', class: 'fill' }));
  pts.append(cg);

  // sign conventions: h up, alpha nose up (about the elastic axis), beta trailing edge down (about the hinge)
  const arr = g('sec-arrows');
  arr.append(s('line', { x1: xEA - 44, y1: Y0 + 22, x2: xEA - 44, y2: Y0 - 28, 'marker-end': `url(#${id}Arr)` }));
  arr.append(s('text', { x: xEA - 50, y: Y0 - 14, 'text-anchor': 'end' }, 'h'));
  arr.append(s('path', { d: `M${xEA + 30},${Y0 - 14} A32,32 0 0 0 ${xEA - 14},${Y0 - 29}`, fill: 'none', 'marker-end': `url(#${id}Arr)` }));
  arr.append(s('text', { x: xEA + 8, y: Y0 - 34, 'text-anchor': 'middle' }, 'α'));
  const xTE = X0 + R;
  arr.append(s('path', { d: `M${xTE - 22},${Y0 + 12} A${xTE - xH},${xTE - xH} 0 0 1 ${xTE - 28},${Y0 + 30}`, fill: 'none', 'marker-end': `url(#${id}Arr)` }));
  arr.append(s('text', { x: xTE - 14, y: Y0 + 30 }, 'β'));

  // labels with the numbers: c.g. and hinge above the section (two rows), elastic axis and springs below
  const lab = g('sec-labels');
  const t = (x, y, text, key, anchor = 'middle', cls) => {
    const xx = Math.max(6, Math.min(W - 6, x));
    lab.append(s('text', { x: xx, y, 'text-anchor': xx < 60 ? 'start' : xx > W - 60 ? 'end' : anchor, 'data-sec': key, class: cls }, text));
  };
  const lead = (x, y1, y2) => lab.append(s('line', { x1: x, y1, x2: x, y2, class: 'sec-lead' }));
  if (!opts.compact) { lead(xCG, Y0 - 8, Y0 - 52); t(xCG, Y0 - 56, `c.g.  x_α = ${nf(xa)}`, 'cg'); }
  lead(xH, Y0 - 6, Y0 - 82); t(xH, Y0 - 86, `hinge  c = ${nf(c)}`, 'hinge');
  if (!opts.compact) {                       // the small sketch beside the gap keeps the hinge and the gap only
    t(xEA + 14, Y0 + 40, `elastic axis  a = ${nf(a)}`, 'ea', 'start');
    // each spring named in words next to its own drawing: plunge beside the zigzag, pitch just under the coil at
    // the elastic axis (left of it when there is room), flap under the hinge coil with a short leader
    t(xEA + 16, Y0 + 84, `plunge spring: f_h = ${nf(fh)} Hz`, 'kh', 'start', 'sec-k');
    const pitch = `pitch spring: f_α = ${nf(fa)} Hz`;
    if (xEA - 14 - pitch.length * 7.4 >= 6) t(xEA - 14, Y0 + 50, pitch, 'ka', 'end', 'sec-k');
    else t(xEA + 16, Y0 + 62, pitch, 'ka', 'start', 'sec-k');
    lead(xH, Y0 + 14, Y0 + 44); t(xH + 6, Y0 + 56, `flap spring: f_β = ${nf(fb)} Hz`, 'kb', 'start', 'sec-k');
    const foot = [`m_W ${nf(m)} kg`, `m_T ${nf(mt)} kg`, `r_α² ${nf(ra)}`, `r_β² ${nf(rb)}`, `x_β ${nf(xb)}`].join('   ·   ');
    lab.append(s('text', { x: W / 2, y: H - 14, 'text-anchor': 'middle', class: 'sec-foot', 'data-sec': 'mass' }, foot));
  }
  const bad = [];
  if (Math.abs(a) > 1) bad.push('the elastic axis');
  if (Math.abs(c) >= 1) bad.push('the hinge');
  if (bad.length) lab.append(s('text', { x: 8, y: opts.compact ? Y0 + 100 : H - 34, class: 'sec-warn', 'data-sec': 'warn' }, `${bad.join(' and ')} outside the chord (−1 < a, c < 1)`));
  host.replaceChildren(svg);
  return svg;
}
