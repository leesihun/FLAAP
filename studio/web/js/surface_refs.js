// Rows of a case that name a lifting surface (twistN, spline_axisN, attachN, thickness_sectionN, ...): they follow
// when the surface is renamed or deleted. Which rows, and at which place, comes from flaap (/api/models indexed_refs,
// words_spec.ROW_REFS). Also how each surface moves: attachN "grid | nearest | none, surface, ...".
import { splitList } from './config.js';

const isPattern = (p) => /[*?[]/.test(p);
/** Same rule as builder._match_surfaces: the name itself, or a pattern with * ? [...]. */
export function matches(p, name) {
  if (p === name) return true;
  if (!isPattern(p)) return false;
  const rx = p.replace(/[.+^${}()|\\]/g, '\\$&').replace(/\[!/g, '[^').replace(/\*/g, '.*').replace(/\?/g, '.');
  try { return new RegExp(`^${rx}$`).test(name); } catch { return false; }
}
const split = (key) => { const m = /^([a-z_]+?)(\d+)$/.exec(key); return m ? [m[1], Number(m[2])] : [null, 0]; };

/** [{key, kind, fields, at: [field index, ...], repeats}] of the rows that name surfaces. */
function naming(values, refs) {
  const out = [];
  for (const key of Object.keys(values)) {
    const [kind] = split(key);
    if (!kind || kind === 'control' || kind === 'station') continue;       // lists of the model, not rows
    for (const r of refs[kind] || []) {
      if (r.refers_to !== 'surfaces' || !r.position) continue;
      const fields = splitList(values[key]);
      const at = r.repeats ? fields.map((_, i) => i).filter((i) => i >= r.position - 1) : [r.position - 1];
      out.push({ key, kind, fields, at: at.filter((i) => i < fields.length), repeats: !!r.repeats });
    }
  }
  return out;
}
const freeKey = (values, kind) => { let n = 1; while (`${kind}${n}` in values) n++; return `${kind}${n}`; };

/** Every row, control, load station and setting that names the surface `from` names `to` instead. */
export function renameSurfaceRefs(m, from, to, refs = {}) {
  for (const c of m.controls) if (c.surface === from) c.surface = to;
  for (const s of m.stations) if (s.on) s.on = s.on.map((x) => (x === from ? to : x));
  for (const r of naming(m.values, refs)) {
    const f = [...r.fields];
    for (const i of r.at) if (f[i] === from) f[i] = to;
    // a pattern that held the old name but not the new one: the surface keeps its row
    if (!f.includes(to) && r.at.some((i) => matches(f[i], from)) && !r.at.some((i) => matches(f[i], to))) {
      if (r.repeats) f.push(to);
      else { const g = [...f]; g[r.at[0]] = to; m.values[freeKey(m.values, r.kind)] = g.join(', '); }
    }
    if (f.join() !== r.fields.join()) m.values[r.key] = f.join(', ');
  }
  const v = m.values;
  if (v.tsd_increment) {
    v.tsd_increment = String(v.tsd_increment).split(',').map((t) => {
      const [names, ...profile] = t.split(':');
      return [names.split('+').map((x) => (x.trim() === from ? to : x.trim())).join('+'), ...profile.map((p) => p.trim())].join(':');
    }).join(', ');
  }
  if (v.leading_edge_radius) {
    const f = splitList(v.leading_edge_radius);
    if (f.length > 1) v.leading_edge_radius = f.map((x, i) => (i % 2 === 0 && x === from ? to : x)).join(', ');
  }
}

/** Remove what belongs to a deleted surface. `left`: names of the surfaces that stay. Returns the kinds of rows,
 *  settings and lists that lost an entry (config words), for the message. */
export function dropSurfaceRefs(m, name, left, refs = {}) {
  const gone = new Set();
  if (left.includes(name)) return [];
  const stays = (p) => left.some((n) => matches(p, n));
  const controls = m.controls.filter((c) => c.surface !== name);
  if (controls.length !== m.controls.length) { gone.add('control'); m.controls = controls; }
  // a load station names surfaces by the start of their names; one that lost its last surface would add up all of them
  m.stations = m.stations.filter((s) => {
    if (!s.on || !s.on.length) return true;
    const on = s.on.filter((p) => !name.startsWith(p) || left.some((n) => n.startsWith(p)));
    if (on.length === s.on.length) return true;
    gone.add('station');
    s.on = on;
    return on.length > 0;
  });
  for (const r of naming(m.values, refs)) {
    const dead = r.at.filter((i) => matches(r.fields[i], name) && !stays(r.fields[i]));
    if (!dead.length) continue;
    gone.add(r.kind);
    if (dead.length === r.at.length) { delete m.values[r.key]; delete m.comments[r.key]; }
    else m.values[r.key] = r.fields.filter((_, i) => !dead.includes(i)).join(', ');
  }
  const v = m.values;
  const put = (key, list) => {
    if (list.join() === splitList(v[key]).join()) return;
    gone.add(key);
    if (list.length) v[key] = list.join(', '); else { delete v[key]; delete m.comments[key]; }
  };
  if (v.tsd_increment) {
    put('tsd_increment', String(v.tsd_increment).split(',').map((t) => {
      const [names, ...profile] = t.split(':');
      const keep = names.split('+').map((x) => x.trim()).filter((x) => x && x !== name);
      return keep.length ? [keep.join('+'), ...profile.map((p) => p.trim())].join(':') : '';
    }).filter(Boolean));
  }
  if (v.leading_edge_radius) {
    const f = splitList(v.leading_edge_radius);
    if (f.length > 1) put('leading_edge_radius', f.filter((_, i) => f[i - (i % 2)] !== name));
  }
  return [...gone];
}

// ---- how each surface moves: attachN
const ATTACH_RX = /^attach\d+$/;
export const attachKeys = (values) => Object.keys(values).filter((k) => ATTACH_RX.test(k)).sort((a, b) => Number(a.slice(6)) - Number(b.slice(6)));

/** {of: {surface: {grid, key}}, lost: [{grid, name, key}]}: grid = node id, "nearest" or "none" (at rest); a surface
 *  without an entry follows the structure. lost = names that no surface has. */
export function readMotion(values, names) {
  const of = {}, lost = [];
  for (const key of attachKeys(values)) {
    const [grid, ...pats] = splitList(values[key]);
    const g = String(grid ?? '').toLowerCase() === 'auto' ? 'nearest' : /^(none|nearest)$/i.test(grid ?? '') ? grid.toLowerCase() : grid ?? '';
    for (const p of pats.length ? pats : ['']) {
      const hit = names.filter((n) => matches(p, n));
      if (!hit.length) lost.push({ grid: g, name: p, key });
      for (const n of hit) of[n] = { grid: g, key };
    }
  }
  return { of, lost };
}
/** Write the attachN rows anew: one row per node, in the order of the surfaces. */
export function writeMotion(m, names, motion) {
  const old = Object.fromEntries(attachKeys(m.values).map((k) => [k, splitList(m.values[k]).join()]));
  for (const k of Object.keys(old)) delete m.values[k];
  const rows = new Map();
  const add = (grid, name) => { if (!rows.has(grid)) rows.set(grid, []); if (name && !rows.get(grid).includes(name)) rows.get(grid).push(name); };
  for (const n of names) if (motion.of[n]) add(motion.of[n].grid, n);
  for (const x of motion.lost) add(x.grid, x.name);
  let i = 1;
  for (const [grid, list] of rows) if (list.length) m.values[`attach${i++}`] = [grid, ...list].join(', ');
  // a comment stays only beside the row it was written for
  for (const k of Object.keys(old)) if (!(k in m.values) || splitList(m.values[k]).join() !== old[k]) delete m.comments[k];
}
