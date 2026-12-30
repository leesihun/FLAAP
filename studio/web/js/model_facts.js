// "Structure model" card: the facts flaap.launcher.builder.model_facts gives about a built model (total mass, CG,
// inertias, rigid / elastic mode counts, first elastic frequencies, size, units). One renderer for both steps:
// the Structure step passes the preview's structure.facts, Results passes results.txt summary.model.* (same shape:
// {fact: {value, unit, source, reason}}). A fact with no value shows its reason in words, never "none".
import { el, clear } from './util.js';
import { msgWords } from './labels.js';

const ROWS = [
  ['total_mass', 'Total mass'],
  ['cg', 'Centre of gravity'],
  ['inertia_pitch', 'Pitch inertia about the CG'],
  ['inertia_roll', 'Roll inertia about the CG'],
  ['n_rigid_modes', 'Rigid-body modes'],
  ['n_elastic_modes', 'Elastic modes'],
  ['first_elastic_hz', 'First elastic frequencies'],
  ['bounding_box', 'Size'],
  ['units', 'Unit system of the file'],
  ['length_scale', 'Length scale to m'],
  ['mass_scale', 'Mass scale to kg'],
];
const UNIT = { 'kg m^2': 'kg·m²', '-': '' };

const num = (x) => {
  if (x === null || x === undefined || x === '') return '?';
  const v = Number(x);
  if (!Number.isFinite(v)) return String(x);
  const a = Math.abs(v);
  return a !== 0 && (a >= 1e6 || a < 1e-3) ? v.toExponential(3).replace(/\.?0+e/, 'e') : String(Number(v.toPrecision(5)));
};

/** One fact's value as text (null when the value is not known). */
export function factText(key, f) {
  if (!f || f.value === null || f.value === undefined || f.value === 'none') return null;
  const unit = UNIT[f.unit] ?? f.unit ?? '';
  const u = unit ? ` ${unit}` : '';
  const v = f.value;
  if (key === 'bounding_box' && v && Array.isArray(v.min) && Array.isArray(v.max)) {
    // only the extents the model has: a beam (stick) model along y is "y 6.096 m", not "0 × 6.096 × 0 m"
    const ext = v.max.map((hi, i) => [['x', 'y', 'z'][i], hi - v.min[i]]).filter(([, d]) => Math.abs(d) > 1e-9);
    return ext.length ? `${ext.map(([a, d]) => `${a} ${num(d)}`).join(' × ')}${u}` : null;
  }
  if (Array.isArray(v)) return v.length ? `${v.map(num).join(', ')}${u}` : 'none found';
  if (typeof v === 'number') return `${num(v)}${u}`;
  return `${v}${u}`;
}

/** Fill `node` with the facts as a two-column table; `opts.title` adds a heading, `opts.skip` drops facts by key.
 *  `opts.typed`: the model is typed in Studio (beam, flat plate) or built in, always SI, so there is no file, no unit
 *  system to choose and no scale. Returns the number of rows drawn (0 when facts is empty or missing). */
export function renderModelFacts(node, facts, opts = {}) {
  clear(node);
  if (!facts || typeof facts !== 'object') return 0;
  const skip = new Set(opts.skip || []);
  if (opts.typed) skip.add('units');
  if (opts.typed || opts.builtIn) for (const k of ['length_scale', 'mass_scale']) if (facts[k] && Number(facts[k].value) === 1) skip.add(k);
  const rows = [];
  const unknown = new Map();   // reason -> [label, ...]: facts missing for the same reason share one line
  for (const [key, label] of ROWS) {
    const f = facts[key];
    if (!f || skip.has(key)) continue;
    if (key === 'units' && opts.builtIn) {
      rows.push(el('tr', { 'data-fact': key }, el('td', { text: 'Unit system' }), el('td', { text: 'SI (built-in)' })));
      continue;
    }
    const t = factText(key, f);
    if (t === null) {
      if (!f.reason) continue;
      const r = msgWords(String(f.reason));
      if (!unknown.has(r)) unknown.set(r, []);
      unknown.get(r).push(label);
      continue;
    }
    const src = f.source ? msgWords(String(f.source)) : '';
    rows.push(el('tr', { 'data-fact': key }, el('td', { text: label }), el('td', { text: t, title: src ? `From: ${src}` : null })));
  }
  // the four mass facts missing together read as one bold sentence of labels ("Total mass, Centre of gravity, Pitch
  // inertia about the CG, Roll inertia about the CG: not known; they need ..."): one short name for the group, the
  // reason in the tooltip of a plain line
  const MASS = ['Total mass', 'Centre of gravity', 'Pitch inertia about the CG', 'Roll inertia about the CG'];
  const notes = [...unknown].map(([r, labels]) => {
    const why = `not known; ${r.replace(/^\s*needs\b/, labels.length > 1 ? 'they need' : 'it needs')}`;
    const name = labels.length === MASS.length && MASS.every((m) => labels.includes(m)) ? 'Mass, CG and inertias' : labels.join(', ');
    const clamped = /clamped or restrained/i.test(r);
    return el('div.help.facts-unknown', { title: `${labels.join(', ')}: ${why}` }, el('b', { text: `${name}: ` }),
      clamped ? 'not known for a clamped model (no rigid-body modes).' : why);
  });
  if (!rows.length && !notes.length) return 0;
  if (opts.title) node.append(el('div.facts-title', { text: opts.title }));
  if (rows.length) node.append(el('table.model-facts', {}, rows));
  node.append(...notes);
  return rows.length + notes.length;
}
