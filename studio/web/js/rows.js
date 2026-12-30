// Indexed-row editor: any `xxxN` key family (actuatorN, sensorN, elementN, scheduleN, rotorN, variationN, and families
// that flaap adds later) as a list of cards with typed fields. Formats come from /api/models (`indexed`,
// `indexed_routes`); SCHEMAS only add typed fields, units and short labels for the families we know. A family without a
// schema is built from its format text (positional names and field=value names) -- never a free-text row unless the
// format itself is unknown.
//
// Row grammar (flaap/launcher/ase_spec.py, transient_spec.py, whirl_spec.py): tokens split at whitespace / commas /
// semicolons; the tokens before the first `field=value` are positional; a token without `=` continues the value of the
// field before it. Rows are written back in the same grammar, so the config text stays hand-editable.
import { el } from './util.js';
import { nodeMap } from './nodemap.js';
import { numberNeed, flagBad, clearBad, keptWords } from './numfield.js';

// ------------------------------------------------------------------ row text <-> { pos, fields }
export function splitRow(raw) {
  const text = String(raw ?? '').replace(/\s*=\s*/g, '=');
  const pos = [], fields = [];
  let cur = null;
  // an empty cell between commas keeps its place (", v, 0" while the first cell is still open), as in the launcher
  const cells = text.split(/[,;]/).map((c) => c.split(/\s+/).filter(Boolean));
  for (const t of cells.flatMap((c) => (c.length ? c : ['']))) {
    if (!t) { if (!cur) pos.push(''); continue; }
    if (t.includes('=')) {
      const i = t.indexOf('=');
      cur = [t.slice(0, i).toLowerCase(), t.slice(i + 1) === '' ? [] : [t.slice(i + 1)]];
      fields.push(cur);
    } else if (cur) cur[1].push(t);
    else pos.push(t);
  }
  while (pos.length && pos[pos.length - 1] === '') pos.pop();
  return { pos, fields: fields.map(([k, v]) => [k, v.join(',')]) };
}
export function joinRow(r, spaced = false) {
  const pos = r.pos.slice();
  while (pos.length && String(pos[pos.length - 1]).trim() === '') pos.pop();
  const f = r.fields.filter(([, v]) => String(v).trim() !== '').map(([k, v]) => `${k}=${String(v).trim().replace(/\s*,\s*|\s+/g, ',')}`);
  return spaced && !pos.length ? f.join(' ') : [...pos.map((p) => String(p).trim()), ...f].join(', ');
}
const getF = (r, k) => (r.fields.find(([n]) => n === k) || [])[1] ?? '';
function setF(r, k, v) {
  const i = r.fields.findIndex(([n]) => n === k);
  if (String(v).trim() === '') { if (i >= 0) r.fields.splice(i, 1); } else if (i >= 0) r.fields[i][1] = v; else r.fields.push([k, v]);
}
const num = (s) => { const x = Number(String(s).trim()); return String(s).trim() !== '' && Number.isFinite(x) ? x : NaN; };
const nums = (s) => String(s ?? '').split(',').map(num);
const isVec = (s, n = 3) => { const v = nums(s); return v.length === n && v.every(Number.isFinite); };

// ------------------------------------------------------------------ field definitions
const T = (name, label, o = {}) => ({ name, label, type: 'text', ...o });
const N = (name, label, unit, o = {}) => ({ name, label, unit, type: 'number', ...o });
const S = (name, label, options, o = {}) => ({ name, label, type: 'select', options, ...o });
const V = (name, label, n, o = {}) => ({ name, label, type: 'vec', n, ...o });
const opt = (arr) => arr.map((x) => (Array.isArray(x) ? x : [x, x]));
// number fields that take a whole number (ids, counts)
const INT_FIELDS = new Set(['node', 'node2', 'celas', 'mode', 'blades', 'n_radial', 'n_azimuth']);

// Which values a choice field takes, and in what order, comes from /api/models `indexed_choices` (the spec: one
// source); the maps below only give each value a short name for the select (the spec's sentence is the option's
// tooltip). A value the spec adds later shows with its spec sentence; the maps' own keys are used only when the
// server sends no `indexed_choices` at all.
const SENSOR_WORDS = {
  disp: 'Displacement [m]', rate: 'Velocity [m/s]', acc: 'Acceleration [m/s²]',
  rot: 'Rotation [rad]', rot_rate: 'Rotation rate [rad/s]', rot_acc: 'Rotation acceleration [rad/s²]',
  load: 'Load at a station', modal: 'Modal displacement', modal_rate: 'Modal velocity', modal_acc: 'Modal acceleration',
  control: 'Control deflection [rad]', control_rate: 'Control rate [rad/s]', control_acc: 'Control acceleration', signal: 'Built-in model output',
};
const ELEMENT_WORDS = {
  gain: 'Gain', pid: 'PID', leadlag: 'Lead-lag', lowpass: 'Low-pass filter', notch: 'Notch filter',
  washout: 'Washout (high-pass)', delay: 'Delay', sum: 'Sum', tf: 'Transfer function', ss: 'State-space file',
  limit: 'Limit (range, rate)', deadband: 'Dead band', table: 'Table y(x)', scale: 'Gain that follows a signal', product: 'Product of two signals',
};
const NL_WORDS = { freeplay: 'Freeplay (dead band)', bilinear: 'Bilinear (soft inner band)', preloaded: 'Preloaded freeplay', cubic: 'Cubic hardening', table: 'Force-deflection table', damper: 'Damper (viscous or hydraulic)' };
/** [value, short name, spec sentence] of an indexed choice field, from the payload. */
export function choiceOptions(models, kind, field, words) {
  const list = (((models || {}).indexed_choices || {})[kind] || {})[field];
  if (!Array.isArray(list) || !list.length) return Object.entries(words).map(([v, t]) => [v, t]);
  return list.map((c) => [c.value, words[c.value] || String(c.desc || c.value).replace(/\.$/, ''), c.desc || '']);
}
const wordOf = (words, k) => (words[k] || k || '').replace(/ \[.*/, '').toLowerCase();
/** What a sensor row of this kind measures, in words with its unit ("Acceleration [m/s²]"). */
export const sensorKindText = (k) => SENSOR_WORDS[k] || k || '';
/** Nonlinear elements: the gain that flutter, margins and turbulence use; what happens outside the values of a table. */
const LINEAR = (ph) => N('slope', 'Gain in linear analyses', '', { ph });
const EXTEND = S('extend', 'Outside the values', [['no', 'hold the last value'], ['yes', 'go on with the last slope']], { dflt: 'no' });
const IN_WORDS = { sum: 'Inputs (+a, -b)', scale: 'Signal 1 (scaled), signal 2 (sets the gain)', product: 'The two signals' };
const ELEMENT_FIELDS = {
  tf: [T('num', 'Numerator b0, b1, ...', { ph: 'descending powers of s', req: true, nums: true }), T('den', 'Denominator a0, a1, ...', { ph: 'strictly proper', req: true, nums: true })],
  gain: [T('k', 'Gain k', { ph: 'one value, or a matrix row by row', req: true, nums: true })],
  pid: [N('kp', 'Kp', '', { ph: '0' }), N('ki', 'Ki', '', { ph: '0' }), N('kd', 'Kd', '', { ph: '0' }), N('tau', 'Derivative filter', 's', { ph: '0 = none' })],
  leadlag: [N('k', 'Gain k', '', { req: true, ph: '1' }), N('fz', 'Zero', 'Hz', { req: true }), N('fp', 'Pole', 'Hz', { req: true })],
  lowpass: [N('f', 'Corner', 'Hz', { req: true }), S('order', 'Order', [['1', '1'], ['2', '2']], { dflt: '2' }), N('zeta', 'Damping', '', { ph: '0.7071' })],
  notch: [N('f', 'Centre', 'Hz', { req: true }), N('zeta_num', 'Zero damping', '', { ph: '0.02' }), N('zeta_den', 'Pole damping', '', { ph: '0.5' })],
  washout: [N('f', 'Corner', 'Hz', { req: true })],
  delay: [N('t', 'Delay', 's', { req: true }), S('order', 'Pade order', [['1', '1'], ['2', '2'], ['3', '3']], { dflt: '2' })],
  sum: [],
  limit: [N('max', 'Largest value ±', '', { ph: 'or the two limits' }), N('lo', 'Lower limit', '', { ph: 'none' }), N('hi', 'Upper limit', '', { ph: 'none' }), N('rate', 'Largest rate', '1/s', { ph: 'none' }), LINEAR('1')],
  deadband: [N('width', 'No output below |input| =', '', { req: true }), LINEAR('1')],
  table: [T('x', 'Input values x', { ph: 'e.g. -1, 0, 1', req: true, nums: true }), T('y', 'Output values y (0 at x = 0)', { ph: 'one for each x', req: true, nums: true }), EXTEND, LINEAR('slope at 0')],
  scale: [T('x', 'Values of signal 2', { ph: 'e.g. 0, 10', req: true, nums: true }), T('f', 'Gain at each value', { ph: 'one for each value', req: true, nums: true }), EXTEND, LINEAR('gain at 0')],
  product: [N('k', 'Gain k', '', { ph: '1' }), LINEAR('0')],
  ss: [T('file', 'State-space file', { ph: 'the ss_file key if empty' }), T('prefix', 'Signal prefix')],
};
const sensorFields = (kind, r = null) => {
  const g = [N('gain', 'Sensitivity', '', { ph: '1' })];
  // ase_spec SENSOR_FORMAT: node=ID (a structural grid itself) in place of at= (a point, through the spline or the
  // nearest node); the deck's ASESNSR sensors are written that way (flaap.io.deck_ase)
  const byNode = !!(r && getF(r, 'node'));
  const where = byNode ? [{ name: 'node', label: 'Structural node', type: 'node', req: true }]
    : [V('at', 'Point x, y, z', 3, { unit: 'm', req: true, point: true })];
  const how = byNode ? [] : [S('method', 'Through', [['spline', 'spline (default)'], ['node', 'nearest node']], { dflt: 'spline' })];
  if (['disp', 'rate', 'acc'].includes(kind)) return [...where, V('dir', 'Measured direction', 3, { ph: ['0', '0', '1'], dirOf: 'at', normal: !byNode }),
    ...how, ...g];
  if (['rot', 'rot_rate', 'rot_acc'].includes(kind)) return [...where, V('axis', 'Gyro axis', 3, { ph: ['0', '1', '0'], dirOf: 'at' }),
    ...how, ...g];
  if (kind === 'load') return [{ name: 'station', label: 'Station', type: 'station', req: true }, S('comp', 'Component', [['mx', 'Mx (bending, default)'], ['my', 'My (torsion)'], ['fz', 'Fz (shear)']], { dflt: 'mx' }),
    S('method', 'Evaluated by', [['', 'default'], ['mdm', 'mode displacement'], ['fsm', 'force summation'], ['aero', 'aero only']]), ...g];
  if (kind.startsWith('modal')) return [N('mode', 'Mode number', '', { req: true, ph: '1' }), ...g];
  if (kind.startsWith('control')) return [{ name: 'control', label: 'Control surface', type: 'control', req: true }, ...g];
  if (kind === 'signal') return [{ name: 'signal', label: 'Model output', type: 'signal1', req: true }, ...g];
  return g;
};

// where the element acts; an empty row starts at the control hinge, or at a grid node when the case has no control
/** The element row is read by a time response (gust, transient, ase), not by the freeplay methods. */
const nlResponse = (ctx) => {
  const v = ctx && (typeof ctx.values === 'function' ? ctx.values() : ctx.values);
  const m = String((v && v.model) || '').toLowerCase();
  return m !== '' && m !== 'freeplay';
};
const nlLoc = (r, ctx) => (getF(r, 'celas') ? 'celas' : getF(r, 'node') || getF(r, 'comp') ? 'node' : getF(r, 'control') || !ctx || ctx.controls().length ? 'control' : 'node');

export const kindTitle =(kind) => (SCHEMAS[kind] && SCHEMAS[kind].plural) || `${kind[0].toUpperCase()}${kind.slice(1).replace(/_/g, ' ')} rows`;
// ---- helpers of the rows with field=value items (loads, stores, applied forces)
/** The jobs that read the loads at zero incidence (measured_spec.ZERO_USERS). */
const zeroRows = (ctx) => String(ctx.values().model || '').toLowerCase() === 'trim' && ['static', 'derivatives', 'loads', 'survey'].includes(ctx.mode());
const NAME = (ph) => T('name', 'Name', { ph, get: (r) => getF(r, 'name'), set: (r, x) => setF(r, 'name', String(x).trim().replace(/[\s,;=]+/g, '_')) });
const DOF = () => S('dof', 'Direction', [['', 'own direction (below)'], ['fx', 'Fx, + aft'], ['fy', 'Fy, + right'], ['fz', 'Fz, + up'],
  ['mx', 'Mx, about x'], ['my', 'My, + nose up'], ['mz', 'Mz, about z']],
{ get: (r) => getF(r, 'dof').toLowerCase(), set: (r, x) => { setF(r, 'dof', x); if (x) { setF(r, 'dir', ''); setF(r, 'mdir', ''); } } });
const DOF_SHORT = { fx: 'Fx', fy: 'Fy', fz: 'Fz', mx: 'Mx', my: 'My', mz: 'Mz' };
const LOAD_SHAPES = { rect: 'pulse', rectangular: 'pulse', halfsine: 'half_sine', sine: 'half_sine', triangular: 'triangle', '1-cos': 'one_minus_cos', '1_cos': 'one_minus_cos', cosine: 'one_minus_cos' };
const freqMode = (c) => !!(c && c.mode) && c.mode() === 'frequency';
const loadWhat = (r) => (getF(r, 'control') ? 'control' : getF(r, 'motion') ? 'motion' : 'force');
const loadShape = (r) => { const s = getF(r, 'shape').toLowerCase(); return LOAD_SHAPES[s] || s || (getF(r, 'points') || getF(r, 'col') ? 'table' : 'step'); };
const loadUnit = (r) => {
  const w = loadWhat(r);
  if (w === 'control') return 'deg';
  if (w === 'motion') return /^r/i.test(getF(r, 'motion')) ? 'rad' : 'm';
  return (getF(r, 'dof') ? /^m/i.test(getF(r, 'dof')) : !!getF(r, 'mdir')) ? 'N m' : 'N';
};
const loadWords = (r) => {
  const w = loadWhat(r);
  return w === 'control' ? `${getF(r, 'control')} rotation` : w === 'motion' ? `motion ${getF(r, 'motion')}` : DOF_SHORT[getF(r, 'dof').toLowerCase()] || (getF(r, 'mdir') ? 'moment' : 'force');
};
const whereWords = (r) => (getF(r, 'node') ? `node ${getF(r, 'node')}` : getF(r, 'at') ? `(${getF(r, 'at').replace(/,/g, ', ')})` : '?');
/** Direction of the arrow on the node map: the axis of the force / moment / motion. */
/** The names of the force effectors of the case (effectorN name=...). */
export const effectorNames = (v) => [...new Set(Object.keys(v || {}).filter((k) => /^effector\d+$/.test(k)).map((k) => getF(splitRow(v[k]), 'name')).filter(Boolean))];
/** What an actuator can drive: the control surfaces and the force effectors. */
const driven = (c) => [...new Set([...c.controls(), ...effectorNames(c.values())])];
/** Names are read without regard to case (the config grammar writes them in lower case). */
const sameName = (a, b) => String(a).toLowerCase() === String(b).toLowerCase();
const hasName = (list, nm) => list.some((x) => sameName(x, nm));
/** What names a control surface, force effector, sensor or control-law element follows a new name: the actuator,
 *  the commands and loads on it, <name>_cmd and the signals of the control law, the gain schedules and the loop cut.
 *  `own` = the rows being edited (kind `kind`), which are not in `v` yet. Returns how many places changed. */
export function renameSignals(v, kind, from, to, own = null) {
  let n = 0;
  const drives = kind === 'control' || kind === 'effector';
  const [a, b] = drives ? [`${from}_cmd`, `${to}_cmd`] : [from, to];
  // "a, -b, +c" of a sum keep their signs
  const list = (s) => String(s ?? '').split(',').map((t) => { const m = t.match(/^(\s*[+-]?\s*)(.*?)(\s*)$/); if (!sameName(m[2], a)) return t; n++; return m[1] + b + m[3]; }).join(',');
  const inRow = (k, r) => {
    if (k === 'element') r.fields.forEach((f) => { if (f[0] === 'in' || f[0] === 'out') f[1] = list(f[1]); });
    if (k === 'schedule' && kind === 'element' && sameName(r.pos[0] ?? '', from)) { r.pos[0] = to; n++; }
    if (k === 'actuator' && drives && sameName(r.pos[0] ?? '', from)) { r.pos[0] = to; n++; }
    if ((k === 'command' || k === 'load') && drives && sameName(getF(r, 'control'), from)) { setF(r, 'control', to); n++; }
  };
  for (const key of Object.keys(v)) {
    const k = (key.match(/^(element|schedule|actuator|command|load)\d+$/) || [])[1];
    if (k && k !== (own && kind)) {
      const r = splitRow(v[key]), had = n;
      inRow(k, r);
      if (n > had) v[key] = joinRow(r, SCHEMAS[k]?.spaced);
    } else if (key === 'loop_cut' || key === 'response_signal') v[key] = list(v[key]);
  }
  if (own) for (const r of own) inRow(kind, r);
  return n;
}
/** Unit of a commandN amplitude: degrees of a control surface, N or N m of a force effector, a factor on a modal load. */
const commandUnit = (r, c) => {
  const nm = getF(r, 'control'), v = c.values();
  if (hasName(c.controls(), nm)) return 'deg';
  const e = Object.keys(v || {}).filter((k) => /^effector\d+$/.test(k)).map((k) => splitRow(v[k])).find((x) => sameName(getF(x, 'name'), nm));
  return !e ? 'deg' : getF(e, 'modal') ? '× the load on the modes' : /^m/i.test(getF(e, 'dof')) || getF(e, 'mdir') ? 'N m' : 'N';
};
const aseRun = (c) => String(c.values().model || '').toLowerCase() === 'ase';
/** What a command may move: the control surfaces; with a control law also the force effectors. */
const commandable = (c) => (aseRun(c) ? driven(c) : c.controls());
function arrowOf(r) {
  const d = (getF(r, 'dof') || getF(r, 'motion')).toLowerCase();
  if (d) return { x: [1, 0, 0], y: [0, 1, 0], z: [0, 0, 1] }[d[1]] || null;
  for (const k of ['dir', 'mdir']) if (isVec(getF(r, k))) return nums(getF(r, k));
  return null;
}
export const SCHEMAS = {
  actuator: {
    label: 'Actuator', plural: 'Actuators', spaced: false,
    pos: (r, c) => {
      const o = r.pos[1] || '2';
      const f = N('f_hz', 'Bandwidth', 'Hz', { ph: c.dflt('actuator_frequency') ?? '20' }), z = N('zeta', 'Damping', '', { ph: c.dflt('actuator_damping') ?? '0.7' });
      return [{ name: 'control', label: effectorNames(c.values()).length ? 'Drives' : 'Control surface', type: 'driven', req: true },
        S('order', 'Model', [['1', '1st-order lag'], ['2', '2nd order'], ['3', '2nd order + lag'], ['tf', 'transfer function']], { dflt: '2' }),
        ...(o === '1' ? [f] : o === '2' ? [f, z] : o === '3' ? [f, z, N('tau', 'Lag time constant', 's', { req: true })] : [])];
    },
    fields: (r) => (r.pos[1] === 'tf' ? [T('num', 'Numerator b0, b1, ...', { req: true, ph: 'descending powers of s', nums: true }), T('den', 'Denominator a0, a1, ...', { req: true, ph: 'strictly proper', nums: true })] : []),
    summary: (r) => { const o = r.pos[1] || '2'; return `${r.pos[0] || '?'} · ${o === 'tf' ? 'transfer function' : o === '1' ? `lag ${r.pos[2] || '?'} Hz` : `${r.pos[2] || '20'} Hz, ζ ${r.pos[3] || '0.7'}`}`; },
  },
  sensor: {
    label: 'Sensor', plural: 'Sensors',
    pos: (r, c) => [T('name', 'Name', { req: true, ph: 'e.g. tip_acc' }), S('kind', 'Measures', choiceOptions(c.models(), 'sensor', 'kind', SENSOR_WORDS), { dflt: 'disp' })],
    fields: (r) => sensorFields(r.pos[1] || 'disp', r),
    summary: (r) => `${r.pos[0] || '?'} · ${wordOf(SENSOR_WORDS, r.pos[1] || 'disp')}`,
  },
  element: {
    label: 'Control-law element', plural: 'Control law', short: 'Element',
    pos: (r, c) => [T('name', 'Name', { req: true, ph: 'e.g. notch' }), S('type', 'Type', choiceOptions(c.models(), 'element', 'type', ELEMENT_WORDS), { dflt: 'gain' })],
    fields: (r) => [...(ELEMENT_FIELDS[r.pos[1] || 'gain'] || []),
      { name: 'in', label: IN_WORDS[r.pos[1]] || 'Input signal', type: 'signals', req: r.pos[1] !== 'ss', sigs: 'in' },
      { name: 'out', label: 'Output signal', type: 'signals', sigs: 'out', ph: r.pos[0] || 'element name' }],
    summary: (r) => `${r.pos[0] || '?'} · ${wordOf(ELEMENT_WORDS, r.pos[1] || 'gain')}`,
  },
  schedule: {
    label: 'Gain schedule', plural: 'Gain schedules', short: 'Schedule', pairs: 2,
    pos: () => [{ name: 'target', label: 'Element', type: 'element', req: true }, S('var', 'Scheduled by', [['v', 'airspeed V [m/s]'], ['q', 'dynamic pressure q [Pa]']], { dflt: 'v' })],
    fields: () => [],
    summary: (r) => `${r.pos[0] || '?'} · vs ${r.pos[1] || 'v'}, ${Math.max(0, Math.floor((r.pos.length - 2) / 2))} points`,
  },
  rotor: {
    label: 'Rotor', plural: 'Rotors', spaced: true, node: true,
    pos: () => [],
    fields: (r, c) => {
      // P27: a field the row leaves empty takes the case's rotor_* value, then the route default (whirl_spec.rotor_spec)
      const d = (k) => { const x = (c.values() || {})[k]; return x !== undefined && x !== '' ? x : c.dflt(k); };
      return [T('name', 'Name', { ph: 'e.g. prop_right' }),
        // P28: node or point, one of the two: the star only while neither is given
        { name: 'node', label: 'Structural node', type: 'node', req: !getF(r, 'at') },
        V('at', 'or nearest to point', 3, { unit: 'm', alt: 'node' }),
        // whirl_spec ROTOR_FORMAT: thrust / shaft axis, default -1,0,0 = flight direction (x runs downstream)
        V('axis', 'Shaft axis (thrust direction; -1, 0, 0 = forward, 0, 0, 1 = up)', 3, { ph: ['-1', '0', '0'], rotorAxis: true }),
        N('rpm', 'Speed (sign = sense)', 'rpm', { ph: d('rotor_rpm') }),
        N('radius', 'Radius', 'm', { ph: d('rotor_radius') }), N('blades', 'Blades', '', { ph: d('rotor_blades') }),
        V('hub', 'Hub offset from node', 3, { unit: 'm', ph: ['0', '0', '0'] }),
        N('polar_inertia', 'Polar inertia I_p', 'kg m²', { ph: d('rotor_polar_inertia') }),
        S('in_model', 'Rotor mass is', [['', 'in the model'], ['false', 'added here']]),
        ...(getF(r, 'in_model') === 'false' || getF(r, 'mass') ? [N('mass', 'Rotor mass', 'kg', { req: true }), N('diametral_inertia', 'Diametral inertia I_d', 'kg m²')] : []),
        N('chord', 'Blade chord', 'm', { ph: d('rotor_chord'), group: 'Blade and trim' }), N('root_cutout', 'Root cut-out (fraction of R)', '', { ph: d('rotor_root_cutout'), group: 'Blade and trim' }),
        N('twist', 'Twist root to tip', 'deg', { ph: d('rotor_twist_deg'), group: 'Blade and trim' }), N('lift_slope', 'Lift-curve slope', '1/rad', { ph: d('rotor_lift_slope'), group: 'Blade and trim' }),
        N('cd0', 'Profile drag cd0', '', { ph: d('rotor_cd0'), group: 'Blade and trim' }), N('cl_max', '|cl| limit', '', { ph: d('rotor_cl_max'), group: 'Blade and trim' }),
        N('thrust', 'Trim thrust', 'N', { ph: d('rotor_thrust') ?? '0 (windmilling)', group: 'Blade and trim' }), N('collective', 'Fixed collective', 'deg', { group: 'Blade and trim' }),
        S('inflow', 'Inflow', [['', `default (${d('rotor_inflow') ?? 'momentum'})`], ['momentum', 'momentum'], ['frozen', 'frozen'], ['none', 'none (strip theory)']], { group: 'Blade and trim' }),
        N('n_radial', 'Radial points', '', { ph: d('rotor_n_radial'), group: 'Blade and trim' }), N('n_azimuth', 'Azimuth stations', '', { ph: d('rotor_n_azimuth'), group: 'Blade and trim' }),
        S('aero', 'Section aerodynamics', [['', `as the case (${d('rotor_aero') ?? 'blade_element'})`], ['blade_element', 'blade element (c_l = a α)'], ['houbolt_reed', 'Houbolt–Reed'], ['theodorsen_lag', 'Theodorsen lift lag']], { group: 'Blade aerodynamics', aliases: { ribner: 'theodorsen_lag' } }),
        S('unsteady', 'Unsteady model', [['', `as the case (${d('rotor_unsteady') ?? 'from the preset'})`], ['quasi_steady', 'quasi-steady'], ['theodorsen', 'Theodorsen'], ['theodorsen_phase', 'Theodorsen phase only']], { group: 'Blade aerodynamics' }),
        T('lift_slope_correction', 'Lift-slope correction', { ph: d('rotor_lift_slope_correction') ?? 'none | aspect_ratio | factor', group: 'Blade aerodynamics' }),
        S('compressibility', 'Compressibility', [['', `as the case (${d('rotor_compressibility') ?? 'none'})`], ['none', 'none'], ['prandtl_glauert', 'Prandtl–Glauert']], { group: 'Blade aerodynamics' }),
        N('sound_speed', 'Speed of sound', 'm/s', { ph: d('rotor_sound_speed') ?? '340.29', group: 'Blade aerodynamics' }),
        V('mount', 'Mount stiffness', 2, { unit: 'N m/rad', ph: ['pitch', 'yaw'], group: 'Nacelle mount' }), V('pivot', 'Pivot from node', 3, { unit: 'm', group: 'Nacelle mount', ph: ['0', '0', '0'] }),
        V('mount_inertia', 'Nacelle inertia', 3, { unit: 'kg m²', ph: ['pitch', 'yaw', 'axial'], group: 'Nacelle mount', optional: 2 }), N('mount_damping', 'Mount damping ζ', '', { ph: '0.01', group: 'Nacelle mount' }),
        N('nacelle_mass', 'Nacelle mass', 'kg', { group: 'Nacelle mount' }), V('nacelle_cg', 'Nacelle c.g. from pivot', 3, { unit: 'm', group: 'Nacelle mount' })];
    },
    summary: (r) => `${getF(r, 'name') || 'rotor'} · node ${getF(r, 'node') || getF(r, 'at') || '?'}${getF(r, 'rpm') ? ` · ${getF(r, 'rpm')} rpm` : ''}`,
  },
  nonlinear: {
    // nonlinearN <type> <location> [field=value ...] (flaap/launcher/nonlinear_spec.py)
    label: 'Nonlinear element', plural: 'Nonlinear elements', short: 'Element', spaced: true,
    pos: (r, c) => [S('type', 'Type', choiceOptions(c && c.models(), 'nonlinear', 'type', NL_WORDS), { dflt: 'freeplay' })],
    fields: (r, ctx) => {
      const t = r.pos[0] || 'freeplay';
      const loc = nlLoc(r, ctx);
      const rot = loc === 'control' || /^[456]$/.test(getF(r, 'comp'));
      const u = loc === 'celas' ? 'deg or m' : rot ? 'deg' : 'm';
      const ku = loc === 'celas' ? 'N m/rad or N/m' : rot ? 'N m/rad' : 'N/m';
      const LOC = {
        control: [{ name: 'control', label: 'Control hinge', type: 'control' }],
        node: [N('node', 'Grid node', ''), N('node2', 'Second node', '', { ph: 'none = to ground' }),
          S('comp', 'DOF', [['', 'choose'], ['1', '1 (x)'], ['2', '2 (y)'], ['3', '3 (z)'], ['4', '4 (rx)'], ['5', '5 (ry)'], ['6', '6 (rz)']])],
        celas: [N('celas', 'CELAS element id', '')],
      };
      const other = ['control', 'node', 'celas'].filter((x) => x !== loc).flatMap((x) => LOC[x].map((d) => ({ ...d, group: 'Other location (use one only)' })));
      const TYPE = {
        freeplay: [N('gap', 'Half gap', u, { req: true }), N('offset', 'Gap centre offset', u, { ph: '0' })],
        bilinear: [N('gap', 'Half gap', u, { req: true }), N('inner', 'Inner stiffness / k', '', { ph: '0.3' })],
        preloaded: [N('gap', 'Half gap', u, { req: true }), N('preload', 'Preload', u, { ph: '0' })],
        cubic: [N('k3', 'Cubic stiffness k3', rot ? 'N m/rad³' : 'N/m³', { req: true }), N('scale', 'Typical amplitude', u)],
        table: [T('table', 'Force curve x1, f1, x2, f2, ...', { req: true, ph: 'straight lines, end slopes continued', nums: true })],
        damper: [],
      };
      const fu = loc === 'celas' ? '(N m or N)' : rot ? 'N m' : 'N', ru = loc === 'celas' ? '(rad or m)' : rot ? 'rad' : 'm', dg = t === 'damper' ? {} : { group: 'Damper' };
      const DAMP = [N('c', 'Viscous damping', `${fu} s/${ru}`, { ph: '0', ...dg }), N('c2', 'Quadratic damping', `${fu} s²/${ru}²`, { ph: '0', ...dg })];
      return [...LOC[loc], ...(TYPE[t] || []), ...(t === 'damper' ? DAMP : []),
        N('k', t === 'damper' ? 'Spring stiffness' : 'Outer stiffness', ku, { ph: 'nominal' }), N('knom', 'Stiffness in the model', ku, { ph: loc === 'node' ? '0' : 'from the model' }),
        // the flutter methods start from a deflection, a time response from steady flight with the load of the element there
        ...(nlResponse(ctx) ? [N('steady', rot ? 'Moment in steady flight' : 'Load in steady flight', loc === 'celas' ? 'N m or N' : rot ? 'N m' : 'N', { ph: '0' })] : []),
        ...(!nlResponse(ctx) || getF(r, 'initial') !== '' ? [N('initial', 'Initial deflection', u, { ph: t === 'damper' ? (rot ? '1.7' : '0.03') : '3 × the gap or scale' })] : []),
        ...(!nlResponse(ctx) && getF(r, 'steady') !== '' ? [N('steady', 'Load in steady flight', '')] : []), T('name', 'Name', { ph: 'label in the results' }),
        N('friction', rot ? 'Friction moment' : loc === 'celas' ? 'Friction force or moment' : 'Friction force', loc === 'celas' ? 'N m or N' : rot ? 'N m' : 'N', { ph: '0 = no friction', group: 'Dry friction (hysteresis)' }),
        ...(getF(r, 'friction') || getF(r, 'kstick') ? [N('kstick', 'Stiffness while stuck', ku, { ph: 'the outer stiffness', group: 'Dry friction (hysteresis)' })] : []), ...(t === 'damper' ? [] : DAMP), ...other];
    },
    summary: (r) => { const loc = nlLoc(r); const where = loc === 'control' ? getF(r, 'control') && `hinge of ${getF(r, 'control')}` : loc === 'node' ? `node ${getF(r, 'node') || '?'} DOF ${getF(r, 'comp') || '?'}` : `CELAS ${getF(r, 'celas')}`; return `${getF(r, 'name') || r.pos[0] || 'freeplay'} · ${where || 'location not set'}`; },
  },
  applied_force: {
    // applied_forceN field=value ... (flaap/launcher/trim_ext_spec.py force_spec)
    label: 'Applied force', plural: 'Applied forces', short: 'Force', spaced: true, pickNode: true, arrow: arrowOf,
    pos: () => [],
    fields: (r) => {
      const d = getF(r, 'dof'), own = !d && (getF(r, 'mdir') ? 'mdir' : 'dir');
      const moment = d ? d[0] === 'm' : own === 'mdir';
      return [NAME('e.g. thrust'), DOF(),
        N('amp', 'Size', moment ? 'N m' : 'N', { ph: 'empty = the trim finds it' }),
        { name: 'node', label: 'Structural node', type: 'node', req: !getF(r, 'at') },
        V('at', 'or nearest to point x, y, z', 3, { unit: 'm', alt: 'node' }),
        V('dir', 'Force direction x, y, z', 3, { group: 'Own direction', ph: ['', '', ''] }),
        V('mdir', 'Moment axis x, y, z', 3, { group: 'Own direction', ph: ['', '', ''] })];
    },
    summary: (r) => {
      const a = getF(r, 'amp'), d = getF(r, 'dof') || (getF(r, 'mdir') ? 'moment' : 'force');
      return `${getF(r, 'name') || 'force'} · ${d} ${a === '' ? 'solved by the trim' : `${a} ${/^m/.test(d) ? 'N m' : 'N'}`} at ${getF(r, 'node') ? `node ${getF(r, 'node')}` : getF(r, 'at') ? `(${getF(r, 'at').replace(/,/g, ', ')})` : '?'}`;
    },
  },
  effector: {
    // effectorN field=value ... (flaap/launcher/ase_spec.py effector_specs): the force an actuator produces
    label: 'Force effector', plural: 'Force effectors', short: 'Effector', spaced: true, pickNode: true, arrow: arrowOf,
    pos: () => [],
    fields: (r) => {
      const modal = getF(r, 'modal') !== '';
      return [NAME('e.g. jet'), ...(modal ? [] : [DOF(),
        N('amp', 'Weight', '', { ph: '1', title: 'Force or moment per unit of actuator output. Rows with the same name act together, each with its weight.' }),
        { name: 'node', label: 'Structural node', type: 'node', req: !getF(r, 'at') },
        V('at', 'or nearest to point x, y, z', 3, { unit: 'm', alt: 'node' }),
        V('dir', 'Force direction x, y, z', 3, { group: 'Own direction', ph: ['', '', ''] }),
        V('mdir', 'Moment axis x, y, z', 3, { group: 'Own direction', ph: ['', '', ''] })]),
        T('modal', 'Load on each mode', { group: 'Or load on the modes', ph: 'p1, p2, ... instead of a node', nums: true })];
    },
    summary: (r) => {
      const d = getF(r, 'dof') || (getF(r, 'mdir') ? 'moment' : 'force'), a = getF(r, 'amp');
      if (getF(r, 'modal')) return `${getF(r, 'name') || '?'} · load on the modes`;
      return `${getF(r, 'name') || '?'} · ${a && a !== '1' ? `${a} × ` : ''}${d} at ${getF(r, 'node') ? `node ${getF(r, 'node')}` : getF(r, 'at') ? `(${getF(r, 'at').replace(/,/g, ', ')})` : '?'}`;
    },
  },
  command: {
    // commandN control=NAME shape=... amp=... (flaap/launcher/maneuver_spec.py command_spec)
    label: 'Control command', plural: 'Control commands', short: 'Command', spaced: true,
    pos: () => [],
    pairsField: (r) => (loadShape(r) === 'table' ? 'points' : null),
    xName: () => 'Time [s]', yName: (r, c) => `${getF(r, 'control') || 'command'} [${commandUnit(r, c)}]`, yWord: 'value', step: 0.1,
    fields: (r, c) => {
      const shape = loadShape(r);
      const out = [{ name: 'control', label: aseRun(c) && effectorNames(c.values()).length ? 'Moves' : 'Control surface', type: aseRun(c) ? 'driven' : 'control', req: true },
        S('shape', 'Time history', [['ramp', 'ramp, then held'], ['step', 'step (stays on)'], ['pulse', 'rectangular pulse'], ['half_sine', 'half sine'], ['triangle', 'triangle'], ['one_minus_cos', '1 - cos'], ['table', 'table']],
          { get: loadShape, set: (row, x) => {
            setF(row, 'shape', x);
            if (x !== 'table') setF(row, 'points', '');
            else { if (!getF(row, 'points')) setF(row, 'points', `0,0,0.2,${getF(row, 'amp') || '1'},1,${getF(row, 'amp') || '1'}`); setF(row, 'amp', ''); }
            if (x === 'step' || x === 'table') setF(row, 'dur', '');
          } }),
        shape === 'table' ? N('amp', 'Table scale factor', '', { ph: '1' }) : N('amp', 'Amplitude', commandUnit(r, c), { req: true }),
        N('t0', 'Start', 's', { ph: '0' })];
      if (!['step', 'table'].includes(shape)) out.push(N('dur', shape === 'ramp' ? 'Ramp time' : 'Duration', 's', { req: true }));
      return out;
    },
    summary: (r) => {
      const s = loadShape(r);
      return `${getF(r, 'control') || '?'} · ${s === 'table' ? 'table' : `${getF(r, 'amp') || '?'} · ${s.replace(/_/g, ' ')}`}${getF(r, 't0') ? ` from ${getF(r, 't0')} s` : ''}`;
    },
  },
  load: {
    // loadN field=value ... (flaap/launcher/transient_spec.py load_spec); mode frequency: harmonic excitation
    label: 'Load', plural: 'Loads', short: 'Load', spaced: true, pickNode: true, arrow: arrowOf,
    pos: () => [],
    pairsField: (r) => (loadShape(r) === 'table' && !getF(r, 'col') ? 'points' : null),
    xName: (r, c) => (freqMode(c) ? 'Frequency [Hz]' : 'Time [s]'),
    yName: (r) => `${loadWords(r)} [${loadUnit(r)}]`, yWord: 'value', step: (r, c) => (freqMode(c) ? 5 : 0.01),
    fields: (r, c) => {
      const freq = freqMode(c), what = loadWhat(r), shape = loadShape(r);
      const out = [NAME('e.g. tip_force')];
      if (freq || what !== 'force') {
        out.push(S('what', 'What is driven', [['force', 'force or moment at a node'], ['control', 'control surface rotation'], ['motion', 'prescribed motion of a node']],
          { get: loadWhat, set: (row, x) => {
            if (x === loadWhat(row)) return;
            for (const k of ['control', 'motion', 'dof', 'dir', 'mdir', 'amp', ...(x === 'control' ? ['node', 'at'] : [])]) setF(row, k, '');      // another quantity, another unit
            if (x === 'control') setF(row, 'control', c.controls()[0] || 'control');
            else if (x === 'motion') setF(row, 'motion', 'uz');
            else setF(row, 'dof', 'fz');
          } }));
      }
      if (what === 'control') out.push({ name: 'control', label: 'Control surface', type: 'control', req: true });
      else if (what === 'motion') out.push(S('motion', 'Motion', [['ux', 'moves along x, + aft'], ['uy', 'moves along y, + right'], ['uz', 'moves along z, + up'], ['rx', 'turns about x'], ['ry', 'turns about y, + nose up'], ['rz', 'turns about z']]));
      else out.push(DOF());
      if (what === 'force' && !getF(r, 'dof')) out.push(V('dir', 'Force direction x, y, z', 3, { ph: ['', '', ''] }), V('mdir', 'or moment axis x, y, z', 3, { ph: ['', '', ''] }));
      out.push(shape === 'table' ? N('amp', 'Table scale factor', '', { ph: '1' }) : N('amp', 'Amplitude', loadUnit(r), { req: true }));
      if (freq) out.push(N('phase', 'Phase', 'deg', { ph: '0' }));
      if (what !== 'control') out.push({ name: 'node', label: 'Structural node', type: 'node', req: !getF(r, 'at') }, V('at', 'or nearest to point x, y, z', 3, { unit: 'm', alt: 'node' }));
      out.push(S('shape', freq ? 'Over the frequency' : 'Time history',
        freq ? [['step', 'constant'], ['table', 'table']]
          : [['step', 'step (stays on)'], ['pulse', 'rectangular pulse'], ['half_sine', 'half sine'], ['triangle', 'triangle'], ['one_minus_cos', '1 - cos'], ['ramp', 'ramp, then held'], ['table', 'table']],
        { get: loadShape, set: (row, x) => {
          setF(row, 'shape', freq && x === 'step' ? '' : x);
          if (x !== 'table') { setF(row, 'points', ''); setF(row, 'col', ''); } else if (!getF(row, 'points') && !getF(row, 'col')) setF(row, 'points', freq ? '0,1,10,1' : '0,0,0.01,1,0.02,0');
          if (x === 'step' || x === 'table') setF(row, 'dur', '');
        } }));
      if (shape === 'table') {
        out.push(S('source', 'Table from', [['here', 'the points below'], ['file', 'the load table file']],
          { get: (row) => (getF(row, 'col') ? 'file' : 'here'), set: (row, x) => { if (x === 'file') { setF(row, 'points', ''); setF(row, 'col', '1'); } else { setF(row, 'col', ''); setF(row, 'points', freq ? '0,1,10,1' : '0,0,0.01,1,0.02,0'); } } }));
        if (getF(r, 'col')) out.push(N('col', 'Force column of the file', '', { ph: '1 = first after the ' + (freq ? 'frequency' : 'time') }));
      }
      if (freq) out.push(N('t0', 'Time delay', 's', { ph: '0' }));
      else { out.push(N('t0', 'Start', 's', { ph: '0' })); if (!['step', 'table'].includes(shape)) out.push(N('dur', 'Duration', 's', { req: true })); }
      return out;
    },
    summary: (r) => {
      const s = loadShape(r), table = s === 'table';
      return `${getF(r, 'name') || 'load'} · ${loadWords(r)}${table ? '' : ` ${getF(r, 'amp') || '?'} ${loadUnit(r)}`}${loadWhat(r) === 'control' ? '' : ` at ${whereWords(r)}`}${s === 'step' ? '' : ` · ${table && getF(r, 'col') ? `file column ${getF(r, 'col')}` : s.replace('one_minus_cos', '1 - cos').replace(/_/g, ' ')}`}`;
    },
  },
  store: {
    // storeN field=value ... (transient_spec.store_spec)
    label: 'Store', plural: 'Stores', short: 'Store', spaced: true, pickNode: true, arrow: () => null,
    pos: () => [],
    fields: (r, c) => {
      const v = c.values(), inModel = String(v.store_in_model ?? 'true').toLowerCase() !== 'false';
      return [NAME('e.g. inboard'), N('mass', 'Mass', 'kg', { req: true }),
        { name: 'node', label: 'Attachment node', type: 'node', req: !getF(r, 'at') }, V('at', 'or nearest to point x, y, z', 3, { unit: 'm', alt: 'node' }),
        V('cg', 'C.g. from the node x, y, z', 3, { unit: 'm', ph: ['0', '0', '0'] }),
        N('t_release', 'Release time', 's', { ph: String(v.release_time ?? '0') }),
        S('in_model', 'Structure model', [['true', 'contains the store'], ['false', 'is without the store']], { get: (row) => (getF(row, 'in_model') || String(inModel)).toLowerCase(), set: (row, x) => setF(row, 'in_model', x) }),
        V('inertia', 'Inertia about its c.g. Ixx, Iyy, Izz, Ixy, Ixz, Iyz', 6, { unit: 'kg m²', optional: 3, group: 'Inertia', ph: ['0', '0', '0', '', '', ''] })];
    },
    summary: (r) => `${getF(r, 'name') || 'store'} · ${getF(r, 'mass') || '?'} kg at ${whereWords(r)}`,
  },
  control_schedule: {
    label: 'Control schedule', plural: 'Control schedules', short: 'Schedule', pairs: 2, yName: 'deflection [deg]', yWord: 'deflection',
    xName: (r) => ({ alpha: 'alpha [deg]', mach: 'Mach', q: 'q [Pa]', eas: 'V EAS [m/s]' }[r.pos[1] || 'alpha'] || 'value'),
    step: (r) => ({ alpha: 2, mach: 0.1, q: 1000, eas: 10 }[r.pos[1] || 'alpha'] || 1), y0: '0',
    pos: () => [{ name: 'control', label: 'Control surface', type: 'control', req: true },
      S('variable', 'Moves with', [['alpha', 'incidence alpha [deg]'], ['mach', 'Mach number'], ['q', 'dynamic pressure [Pa]'], ['eas', 'equivalent airspeed [m/s]']], { dflt: 'alpha' })],
    fields: () => [],
    summary: (r) => `${r.pos[0] || '?'} · with ${{ alpha: 'alpha', mach: 'Mach', q: 'q', eas: 'V EAS' }[r.pos[1] || 'alpha'] || r.pos[1]}, ${Math.max(0, Math.floor((r.pos.length - 2) / 2))} points`,
  },
  aero_derivative: {
    // aero_derivativeN variable=..., lift=, side=, pitch=, roll=, yaw= [, per=] (flaap/launcher/measured_spec.py)
    label: 'Given derivative', plural: 'Given stability derivatives', short: 'Derivative', spaced: true,
    pos: () => [],
    fields: (r, ctx) => {
      const x = getF(r, 'variable'), rate = /_rate$/.test(x), zero = x === 'zero';
      const lateral = ['beta', 'roll_rate', 'yaw_rate'].includes(x), side = !lateral && !!x && !['alpha', 'pitch_rate', 'zero'].includes(x);
      const unit = zero ? '' : rate || getF(r, 'per') !== 'deg' ? '1/rad' : '1/deg';
      const names = [['alpha', 'incidence alpha'], ['pitch_rate', 'pitch rate, q c/2V'], ['beta', 'sideslip beta'], ['roll_rate', 'roll rate, p b/2V'], ['yaw_rate', 'yaw rate, r b/2V'],
        ...ctx.controls().map((c) => [c, `control ${c}`]), ...(zeroRows(ctx) || zero ? [['zero', 'zero incidence (CL0, Cm0)']] : [])];
      const LON = [N('lift', 'Lift CL', unit, { ph: 'as computed' }), N('pitch', 'Pitching moment Cm', unit, { ph: 'as computed' })];
      const DRAG = !lateral && zeroRows(ctx) ? [N('drag', 'Drag CD (thrust and drag balance)', unit, { ph: 'none' })] : [];
      const LAT = [N('side', 'Side force CY', unit, { ph: 'as computed' }), N('roll', 'Rolling moment Cl', unit, { ph: 'as computed' }), N('yaw', 'Yawing moment Cn', unit, { ph: 'as computed' })];
      const [main, other] = lateral ? [LAT, LON] : [LON, LAT];
      return [S('variable', 'With respect to', names, { req: true }), ...main,
        ...(rate || zero ? [] : [S('per', 'Angles in', [['', 'radians'], ['deg', 'degrees']])]),
        ...(side ? other : other.map((d) => ({ ...d, group: 'Other coefficients' }))), ...DRAG.map((d) => ({ ...d, group: 'Other coefficients' }))];
    },
    summary: (r) => {
      const c = [['lift', 'CL'], ['side', 'CY'], ['pitch', 'Cm'], ['roll', 'Cl'], ['yaw', 'Cn'], ['drag', 'CD']].filter(([k]) => getF(r, k) !== '');
      return `${getF(r, 'variable').replace('_', ' ') || '?'} · ${c.map(([k, n]) => `${n} ${getF(r, k)}`).join(', ') || 'no value yet'}${getF(r, 'per') === 'deg' ? ' per degree' : ''}`;
    },
  },
  flight_case: {
    // one line per case: a table (name, speed, load factor, ...), the rates in more columns on request
    label: 'Flight case', plural: 'Flight cases', short: 'Case', spaced: true, table: true,
    pos: () => [],
    fields: () => [T('name', 'Name', { ph: 'e.g. pullup' }), N('velocity', 'V (TAS)', 'm/s', { ph: 'from Mach' }), N('nz', 'n_z', 'g', { ph: '1' }),
      N('altitude', 'Altitude', 'm', { ph: 'page' }), N('mach', 'Mach', '', { ph: 'auto' }),
      N('eas', 'V (EAS)', 'm/s', { more: true }), N('density', 'Density', 'kg/m³', { more: true }), N('pitch_rate', 'Pitch rate', 'deg/s', { more: true }), N('pitch_accel', 'Pitch accel.', 'deg/s²', { more: true }),
      N('roll_rate', 'Roll rate', 'deg/s', { more: true }), N('roll_accel', 'Roll accel.', 'deg/s²', { more: true }), N('yaw_rate', 'Yaw rate', 'deg/s', { more: true }),
      N('yaw_accel', 'Yaw accel.', 'deg/s²', { more: true }), N('ny', 'n_y', 'g', { more: true }), N('nx', 'n_x', 'g', { more: true }), N('beta', 'Sideslip', 'deg', { more: true })],
    summary: (r) => `${getF(r, 'name') || 'case'} · ${getF(r, 'velocity') ? `${getF(r, 'velocity')} m/s` : getF(r, 'eas') ? `${getF(r, 'eas')} m/s EAS` : `Mach ${getF(r, 'mach') || '?'}`}, n_z ${getF(r, 'nz') || '1'}`,
  },
  asym_mass: {
    label: 'Store on one side', plural: 'Stores on one side', short: 'Store', spaced: false,
    pos: () => [N('x', 'x', 'm', { req: true }), N('y', 'y (right positive, left negative)', 'm', { req: true }), N('z', 'z', 'm', { req: true }),
      N('mass', 'Mass', 'kg', { req: true }), N('ixx', 'Ixx about its c.g.', 'kg m²', { ph: '0' }), N('iyy', 'Iyy', 'kg m²', { ph: '0' }), N('izz', 'Izz', 'kg m²', { ph: '0' })],
    fields: () => [],
    summary: (r) => `${r.pos[3] || '?'} kg${Number(r.pos[1]) ? ` on the ${Number(r.pos[1]) < 0 ? 'left' : 'right'} side` : ''}, y = ${r.pos[1] || '?'} m`,
  },
  variation: {
    label: 'Variation', plural: 'Variations', spaced: false,
    pos: (r) => [S('kind', 'Varies', [['mode_frequency', 'mode frequency'], ['mode_mass', 'mode mass'], ['point_mass', 'point mass'], ['damping', 'damping'], ['density', 'air density']], { dflt: 'mode_frequency' }),
      T('values', VAR_HINT[r.pos[0] || 'mode_frequency'][0], { rest: true, ph: VAR_HINT[r.pos[0] || 'mode_frequency'][1], req: true })],
    fields: () => [],
    summary: (r) => `${(r.pos[0] || 'mode_frequency').replace('_', ' ')} · ${Math.max(0, r.pos.length - 1)} values`,
  },
};
const VAR_HINT = {
  mode_frequency: ['Mode, unit, values', 'MODE, hz|factor, v1, v2, ...'], mode_mass: ['Mode and values', 'MODE, f1, f2, ...'],
  point_mass: ['x, y, z, masses [kg]', 'x, y, z, m1, m2, ...'], damping: ['Type and values', 'g|zeta, v1, v2, ...'], density: ['Densities [kg/m³]', 'rho1, rho2, ...'],
};

/** Schema for a family without one: positional names and field=value names read from its format text. */
export function schemaFromFormat(kind, fmt) {
  const text = String(fmt || '');
  const spaced = /^\s*field=value/.test(text);
  const head = spaced ? '' : text.split(/\s*(?:\(|\[fields|:)/)[0];
  const cap = (x) => x[0].toUpperCase() + x.slice(1).replace(/_/g, ' ');
  const toks = head.split(',').map((t) => t.trim()).filter(Boolean);
  const posDefs = toks.map((t, i) => {
    const rest = t.includes('...');
    const name = t.replace(/[[\]]|\.\.\./g, '').replace(/field=value/, '').trim().replace(/\s+/g, '_');
    return /^[A-Za-z][\w|]*$/.test(name) ? { name, rest, req: i === 0, type: ['surface', 'target'].includes(name) ? 'surface' : 'text' } : null;
  }).filter(Boolean);
  const fnames = [...new Set([...text.matchAll(/\b([a-z][a-z0-9_]*)=/g)].map((m) => m[1]).filter((x) => x !== 'field'))];
  return {
    label: cap(kind), plural: `${cap(kind)} rows`, spaced, generic: true,
    pos: () => posDefs.map((d) => ({ ...d, label: cap(d.name), ph: d.rest ? 'values, comma separated' : '' })),
    fields: () => fnames.map((n) => T(n, cap(n))),
    summary: (r) => (r.pos.slice(0, 3).join(', ') || r.fields.map(([k]) => k).slice(0, 3).join(', ') || 'empty'),
  };
}

// ------------------------------------------------------------------ checks (short messages under a card)
function problems(kind, r, all, c) {
  const out = [];
  const need = (msg) => out.push(msg);
  const nameDup = (n) => n && all.filter((x) => (kind === 'rotor' ? getF(x, 'name') : x.pos[0]) === n).length > 1;
  if (kind === 'sensor') {
    if (!r.pos[0]) need('Give the sensor a name.');
    else if (nameDup(r.pos[0])) need(`Name "${r.pos[0]}" is used twice.`);
    const k = r.pos[1] || 'disp';
    // node=ID (a structural grid itself, as the deck's ASESNSR sensors are written) stands in place of the point
    if (['disp', 'rate', 'acc', 'rot', 'rot_rate', 'rot_acc'].includes(k) && !isVec(getF(r, 'at')) && !/^\d+$/.test(String(getF(r, 'node')).trim())) need('Give the point x, y, z (click a node on the map).');
    if (String(getF(r, 'dir')).toLowerCase() === 'normal' && getF(r, 'method') === 'node') need('A surface-normal direction needs Through = spline (the aero-surface normal at the point).');
    if (k === 'load' && !getF(r, 'station')) need(c.stations().length ? 'Choose the load station.' : 'Add a load station first (Aero geometry, + Station).');
    if (k.startsWith('modal') && !getF(r, 'mode')) need('Give the mode number.');
    if (k.startsWith('control') && !getF(r, 'control')) need('Choose the control surface.');
    if (k === 'signal' && !getF(r, 'signal')) need('Give the model output name.');
  } else if (kind === 'element') {
    if (!r.pos[0]) need('Give the element a name.');
    else if (nameDup(r.pos[0])) need(`Name "${r.pos[0]}" is used twice.`);
    const t = r.pos[1] || 'gain';
    for (const f of ELEMENT_FIELDS[t] || []) if (f.req && !getF(r, f.name)) need(`Give ${f.label.replace(/ b0.*|, .*/, '').toLowerCase()}.`);
    if (t !== 'ss' && !getF(r, 'in')) need('Choose the input signal.');
    else if (t !== 'ss') {
      const known = new Set(c.signals());
      const bad = getF(r, 'in').split(',').map((s) => s.trim().replace(/^[+-]\s*/, '')).filter((s) => s && !known.has(s));   // "+e4, -dpos": blanks after the comma are fine
      if (bad.length) need(`No sensor or element produces ${bad.join(', ')}.`);
    }
  } else if (kind === 'actuator') {
    const cs = driven(c), eff = effectorNames(c.values()).length > 0;
    if (!r.pos[0]) need(`Choose the control surface${eff ? ' or force effector' : ''} it drives.`);
    else if (cs.length && !cs.includes(r.pos[0])) need(`There is no control surface${eff ? ' or force effector' : ''} "${r.pos[0]}" (${cs.join(', ')}).`);
    else if (all.filter((x) => x.pos[0] === r.pos[0]).length > 1) need(`Two actuators drive ${effectorNames(c.values()).includes(r.pos[0]) ? 'the same force effector' : 'the same control surface'}.`);
    if (r.pos[1] === '3' && !r.pos[4]) need('Give the lag time constant.');
    if (r.pos[1] === 'tf' && (!getF(r, 'num') || !getF(r, 'den'))) need('Give numerator and denominator.');
  } else if (kind === 'schedule') {
    if (!r.pos[0]) need('Choose the element it scales.');
    const pts = Math.floor((r.pos.length - 2) / 2);
    if (pts < 2) need('Give at least two breakpoints.');
    const xs = r.pos.slice(2).filter((_, i) => i % 2 === 0).map(num);
    if (new Set(xs).size !== xs.length) need('Breakpoints must differ.');
  } else if (kind === 'variation') {
    const t = r.pos[0] || 'mode_frequency', v = r.pos.slice(1).filter((x) => String(x).trim());
    if (t === 'point_mass') { if (v.length < 4) need('Give the point x, y, z and at least one mass.'); }
    else if (t === 'density') { if (!v.length) need('Give at least one density.'); }
    else if (t === 'damping') { if (v.length < 2) need('Give the type (g or zeta) and at least one value.'); }
    else if (v.length < (t === 'mode_mass' ? 2 : 3)) need(t === 'mode_mass' ? 'Give the mode number and at least one factor.' : 'Give the mode number, the unit (hz or factor) and at least one value.');
  } else if (kind === 'asym_mass') {
    const v = r.pos.slice(0, 4).map((x) => String(x ?? '').trim());
    if ([0, 1, 2].some((i) => !v[i])) need('Give the position x, y, z.');
    if (!v[3]) need('Give the mass.');
    if (v[1] && num(v[1]) === 0) need('Give a y that is not 0: right is positive, left is negative.');
  } else if (kind === 'rotor') {
    if (!getF(r, 'node') && !getF(r, 'at')) need('Choose the structural node (click it on the map).');
    if (getF(r, 'axis') && !isVec(getF(r, 'axis'))) need('The shaft axis needs three numbers.');
    if (getF(r, 'in_model') === 'false' && !getF(r, 'mass')) need('Give the rotor mass when it is not in the structural model.');
  } else if (kind === 'nonlinear') {
    const t = r.pos[0] || 'freeplay';
    const where = ['control', 'node', 'celas'].filter((f) => getF(r, f));
    if (!where.length) need(c.controls().length ? 'Choose where it acts: a control hinge, a grid-node DOF or a CELAS element.' : 'Choose where it acts: a grid-node DOF or a CELAS element.');
    else if (where.length > 1) need(`Give one location only (now ${where.join(' and ')}).`);
    if (getF(r, 'node') && !/^[1-6]$/.test(getF(r, 'comp'))) need('Choose the DOF (1–3 translation, 4–6 rotation).');
    // nonlinear_spec: a grid-node element has no stiffness of its own (a control hinge / CELAS takes it from the model)
    if (getF(r, 'node') && ['freeplay', 'bilinear', 'preloaded'].includes(t) && !(num(getF(r, 'k')) > 0) && !(num(getF(r, 'knom')) > 0)) need('Give the outer stiffness (or the stiffness in the model): a grid-node element has none of its own.');
    if (['freeplay', 'bilinear', 'preloaded'].includes(t) && getF(r, 'gap') === '') need('Give the half gap.');
    if (t === 'cubic' && !getF(r, 'k3')) need('Give the cubic stiffness k3.');
    if (num(getF(r, 'c')) < 0 || num(getF(r, 'c2')) < 0) need('The damping must be 0 or more.');
    if (t === 'damper') {
      if (!(num(getF(r, 'c')) > 0) && !(num(getF(r, 'c2')) > 0)) need('Give the viscous or the quadratic damping.');
      if (getF(r, 'node') && !(num(getF(r, 'k')) > 0) && !(num(getF(r, 'knom')) > 0)) {      // no spring at all
        if (num(getF(r, 'steady'))) need('A damper without a spring carries no load in steady flight: clear it, or give the spring stiffness.');
        if (num(getF(r, 'friction')) > 0 && getF(r, 'kstick') === '') need('Give the stiffness while stuck: this damper has no spring.');
      }
    }
    if (num(getF(r, 'friction')) < 0) need('The friction must be 0 or more.');
    if (nlResponse(c) && getF(r, 'initial') !== '') need('Clear the initial deflection: a time response starts from steady flight.');
    if (!nlResponse(c) && getF(r, 'steady') !== '') need('Clear the load in steady flight: it belongs to a time response. Nonlinear flutter takes it from the steady angle of attack.');
    if (getF(r, 'kstick') !== '' && !(num(getF(r, 'kstick')) > 0)) need('The stiffness while stuck must be more than 0.');
    if (getF(r, 'kstick') !== '' && !(num(getF(r, 'friction')) > 0)) need('Give the friction, or clear the stiffness while stuck.');
    if (t === 'table' && nums(getF(r, 'table')).filter(Number.isFinite).length < 4) need('Give at least two points x, f.');
  } else if (kind === 'applied_force') {
    const nm = getF(r, 'name');
    if (nm && all.filter((x) => getF(x, 'name') === nm).length > 1) need(`Name "${nm}" is used twice.`);
    if (!getF(r, 'dof') && !getF(r, 'dir') && !getF(r, 'mdir')) need('Choose the direction.');
    if (getF(r, 'dof') && (getF(r, 'dir') || getF(r, 'mdir'))) need('Give the direction once: in the list, or as own direction.');
    if (getF(r, 'dir') && getF(r, 'mdir')) need('Give a force direction or a moment axis, one row each.');
    if (!getF(r, 'node') && !getF(r, 'at')) need('Give where it acts: the structural node, or a point.');
    if (getF(r, 'amp') === '') { if (!nm) need('Give the size, or a name so that the trim can find the size.'); else if (c.freeVars && !c.freeVars().includes(nm.toLowerCase())) need(`Give the size, or add ${nm} to Trim variables (free): then the trim finds it.`); }
  } else if (kind === 'effector') {
    const nm = getF(r, 'name'), modal = getF(r, 'modal') !== '';
    if (!nm) need('Give a name: an actuator drives the effector by it.');
    else if (hasName(c.controls(), nm)) need(`"${nm}" is the name of a control surface.`);
    else if (!rowKeys('actuator', c.values()).some((k) => splitRow(c.values()[k]).pos[0] === nm)) need(`No actuator drives ${nm}: add one under Sensors, control law, actuators.`);
    if (modal) {
      if (['node', 'at', 'dof', 'dir', 'mdir', 'amp'].some((k) => getF(r, k) !== '')) need('Give the load on the modes, or a node with a direction, not both.');
    } else {
      if (!getF(r, 'dof') && !getF(r, 'dir') && !getF(r, 'mdir')) need('Choose the direction.');
      if (getF(r, 'dof') && (getF(r, 'dir') || getF(r, 'mdir'))) need('Give the direction once: in the list, or as own direction.');
      if (getF(r, 'dir') && getF(r, 'mdir')) need('Give a force direction or a moment axis, one row each.');
      if (!getF(r, 'node') && !getF(r, 'at')) need('Give where it acts: the structural node, or a point.');
    }
  } else if (kind === 'aero_derivative') {
    const x = getF(r, 'variable'), has = ['lift', 'side', 'pitch', 'roll', 'yaw'].filter((k) => getF(r, k) !== '');
    if (!x) need('Choose the variable.');
    else if (!['alpha', 'beta', 'pitch_rate', 'roll_rate', 'yaw_rate', 'zero'].includes(x) && !hasName(c.controls(), x)) need(`There is no control surface "${x}".`);
    if (x && all.filter((y) => getF(y, 'variable') === x).length > 1) need(`"${x.replace('_', ' ')}" is used twice: put its coefficients in one row.`);
    if (!has.length) need('Give at least one coefficient.');
  } else if (kind === 'command') {
    const shape = loadShape(r), nm = getF(r, 'control'), can = commandable(c), v = c.values();
    if (!nm) need('Choose what the command moves.');
    else if (!hasName(can, nm)) need(can.length ? `There is no control surface "${nm}" (${can.join(', ')}).` : 'The model has no control surface: add one on the Aero geometry step.');
    else if (aseRun(c) && !rowKeys('actuator', v).some((k) => sameName(splitRow(v[k]).pos[0], nm))) need(`No actuator drives ${nm}: add one under Sensors, control law, actuators.`);
    if (shape !== 'table' && getF(r, 'amp') === '') need('Give the amplitude.');
    if (!['step', 'table'].includes(shape) && !(num(getF(r, 'dur')) > 0)) need(shape === 'ramp' ? 'Give the ramp time, above 0.' : 'Give the duration, above 0.');
    if (shape === 'table') {
      const p = nums(getF(r, 'points')), xs = p.filter((_, i) => i % 2 === 0);
      if (p.length < 4 || p.length % 2) need('Give at least two points.');
      else if (xs.some((x, i) => i && x < xs[i - 1])) need('The points must go up from row to row.');
    }
  } else if (kind === 'load') {
    const freq = freqMode(c), what = loadWhat(r), shape = loadShape(r);
    if (!freq && what !== 'force') need('A control rotation or a prescribed motion is for the frequency response only: choose a force or moment.');
    if (freq && !['step', 'table'].includes(shape)) need('A pulse or ramp is a time history: choose constant or table.');
    if (what === 'force' && !getF(r, 'dof') && !getF(r, 'dir') && !getF(r, 'mdir')) need('Choose the direction.');
    if (what === 'force' && getF(r, 'dir') && getF(r, 'mdir')) need('Give a force direction or a moment axis, one row each.');
    if (what === 'control' && !hasName(c.controls(), getF(r, 'control'))) need(c.controls().length ? `There is no control surface "${getF(r, 'control')}" (${c.controls().join(', ')}).` : 'This case has no control surface yet (Aero geometry, + Control).');
    if (what === 'control' && String(c.values().in_vacuo ?? '').toLowerCase() === 'true') need('A control rotation needs the air: switch off the run without aerodynamics, or drive a force.');
    if (what !== 'control' && !getF(r, 'node') && !getF(r, 'at')) need('Give where it acts: the structural node, or a point.');
    if (shape !== 'table' && getF(r, 'amp') === '') need('Give the amplitude.');
    if (freq && num(getF(r, 't0')) < 0) need('The time delay must not be negative.');
    if (!freq && !['step', 'table'].includes(shape) && !(num(getF(r, 'dur')) > 0)) need('Give the duration, above 0.');
    if (shape === 'table' && getF(r, 'col')) { if (!String(c.values().load_file ?? '').trim()) need('Choose the load table file in Main settings.'); } else if (shape === 'table') {
      const p = nums(getF(r, 'points')), xs = p.filter((_, i) => i % 2 === 0);
      if (p.length < 4 || p.length % 2) need('Give at least two points.');
      else if (xs.some((x, i) => i && x < xs[i - 1])) need('The points must go up from row to row.');
    }
  } else if (kind === 'store') {
    if (!(num(getF(r, 'mass')) > 0)) need('Give the mass, above 0.');
    if (!getF(r, 'node') && !getF(r, 'at')) need('Give where it hangs: the structural node, or a point.');
    if (getF(r, 'inertia') && ![3, 6].includes(getF(r, 'inertia').split(',').length)) need('Inertia: give Ixx, Iyy, Izz, or all six values.');
    if (num(getF(r, 't_release')) < 0) need('The release time must not be negative.');
  } else if (kind === 'control_schedule') {
    if (!r.pos[0]) need('Choose the control surface.');
    else if (c.controls().length && !hasName(c.controls(), r.pos[0])) need(`There is no control surface "${r.pos[0]}" (${c.controls().join(', ')}).`);
    else if (c.freeVars && c.freeVars().includes(r.pos[0].toLowerCase())) need(`${r.pos[0]} is also a free trim variable: take it out of Trim variables (free).`);
    if (r.pos[0] && all.filter((x) => x.pos[0] === r.pos[0]).length > 1) need(`${r.pos[0]} has two schedules: keep one.`);
    if (Math.floor((r.pos.length - 2) / 2) < 2) need('Give at least two points.');
    const xs = r.pos.slice(2).filter((_, i) => i % 2 === 0).map(num);
    if (xs.some((x, i) => i && !(x > xs[i - 1]))) need('The points must go up from row to row.');
  } else if (kind === 'flight_case') {
    const nm = getF(r, 'name');
    const speeds = ['velocity', 'eas', 'mach'].filter((k) => getF(r, k) !== '');
    if (!speeds.length) need('give the speed: V, or a Mach number with an altitude.');
    else if (!(num(getF(r, speeds[0])) > 0)) need('the speed must be above 0.');
    if (getF(r, 'velocity') && getF(r, 'eas')) need('give V (TAS) or V (EAS), not both.');
    if (speeds[0] === 'mach' && getF(r, 'density')) need('a Mach number gives the speed only with an altitude: give V as well, or the altitude in place of the density.');
    if (nm && !/^[A-Za-z0-9_.+-]+$/.test(nm)) need('the name may hold letters, digits and _ . + - only (it names the result folder).');
    if (nm && all.filter((x) => getF(x, 'name') === nm).length > 1) need(`the name "${nm}" is used twice.`);
    if (getF(r, 'altitude') && getF(r, 'density')) need('give the altitude or the density, not both.');
  } else if (SCHEMAS[kind] && SCHEMAS[kind].generic) {
    if (!r.pos.length && !r.fields.length) need('Empty row.');
  }
  return out;
}

/** What row `key` ("load2") still needs, in the words of its card: ['Give the amplitude.', ...]; [] = nothing, or no such row. */
export function rowProblems(key, ctx) {
  const m = /^([a-z_]+?)(\d+)$/.exec(String(key)), v = ctx.values();
  if (!m || !SCHEMAS[m[1]] || v[key] === undefined) return [];
  const rows = rowKeys(m[1], v).map((k) => ({ ...splitRow(v[k]), key: k }));
  return problems(m[1], rows.find((r) => r.key === key), rows, ctx);
}

// ------------------------------------------------------------------ the editor
const rowKeys = (kind, v) => Object.keys(v).filter((k) => new RegExp(`^${kind}\\d+$`).test(k)).sort((a, b) => +a.slice(kind.length) - +b.slice(kind.length));
const mapOpen = new Map();     // which node maps the user opened (kept over the re-render of the form)
// rows added in this session that the user has not left yet (by row key, e.g. nonlinear1); kept over re-renders
const freshRows = new Set();
const freshRefresh = new Map();
const leaveFresh = (e) => {
  for (const k of [...freshRows]) {
    const c = document.querySelector(`.row-card[data-key="${k}"], .row-table tr[data-key="${k}"]`);
    if (!c) { freshRows.delete(k); continue; }
    if (c.contains(e.target)) continue;
    freshRows.delete(k);
    const f = freshRefresh.get(k);
    if (f) f();
  }
};
if (typeof document !== 'undefined') {
  document.addEventListener('focusin', leaveFresh);
  document.addEventListener('pointerdown', leaveFresh);
}
const tableMore = new Map();   // row tables whose extra columns the user opened
/** base, base2, base3, ...: a row name that no row has yet. */
const freeName = (base, rows) => {
  const b = String(base).replace(/\d+$/, '') || 'case', have = new Set(rows.map((r) => getF(r, 'name')));
  for (let i = 1; ; i++) if (!have.has(`${b}${i}`)) return `${b}${i}`;
};
const btn = (text, title, fn, cls = '') => el('button.btn.small' + cls, { type: 'button', text, title, onclick: fn });

/** ctx: { values(), changed(form), models(), controls(), stations(), signals(), plantOutputs(), dflt(key), nodes(), needNodes(), onRows(), keysShown() } */
export function rowEditor(kind, ctx, opts = {}) {
  const fmt = opts.format || ((ctx.models() || {}).indexed || {})[kind] || '';
  const sch = SCHEMAS[kind] || schemaFromFormat(kind, fmt);
  const v = ctx.values();
  const rows = rowKeys(kind, v).map((k) => ({ ...splitRow(v[k]), key: k }));
  let busy = false;
  const keyOf = (i) => `${kind}${i + 1}`;
  const write = (form) => {
    if (busy) return;
    busy = true;
    try {
      for (const k of rowKeys(kind, v)) delete v[k];
      rows.forEach((r, i) => { v[keyOf(i)] = joinRow(r, sch.spaced) || ''; });
      ctx.changed(form);
      ctx.onRows && ctx.onRows();
    } finally { busy = false; }
  };
  const root = el('div.rows-editor', { 'data-rows': kind });
  const title = opts.title || sch.plural || sch.label;
  const defs = (r) => {
    const pos = sch.pos(r, ctx);
    return { pos, fields: sch.fields(r, ctx) };
  };

  const control = (d, r, slot, refresh) => {
    // slot: { get(), set(x) }
    const cur = slot.get();
    let inp;
    const listFor = d.type === 'surface' ? ctx.surfaces() : d.type === 'control' ? ctx.controls() : d.type === 'driven' ? driven(ctx) : d.type === 'station' ? ctx.stations() : d.type === 'element' ? (() => {
      const names = rowKeys('element', v).map((k) => splitRow(v[k]).pos[0]).filter(Boolean);
      return names;
    })() : null;
    if (d.type === 'select') {
      const o = opt(d.options);
      const val = cur || d.dflt || '';
      const hasCur = o.some(([x]) => x === val);
      const unknown = d.aliases && d.aliases[val] ? `${val} (old name of ${d.aliases[val]})` : `${val} (?)`;
      inp = el('select', { 'data-row-field': d.name }, ...(hasCur || !val ? [] : [el('option', { value: val, text: unknown, selected: true })]),
        ...o.map(([x, t, tip]) => el('option', { value: x, text: t, selected: x === val, ...(tip ? { title: tip } : {}) })));
      inp.addEventListener('change', (e) => { slot.set(!slot.pos && d.dflt !== undefined && e.target.value === d.dflt ? '' : e.target.value); card_refresh(r); write(true); });
    } else if (listFor) {
      const names = listFor.slice();
      inp = el('select', { 'data-row-field': d.name }, el('option', { value: '', text: names.length ? 'choose' : `(none yet)`, selected: !cur }),
        ...names.map((x) => el('option', { value: x, text: x, selected: names.includes(cur) ? x === cur : sameName(x, cur) })),
        ...(cur && !hasName(names, cur) ? [el('option', { value: cur, text: `${cur} (?)`, selected: true })] : []));
      inp.addEventListener('change', (e) => { slot.set(e.target.value); card_refresh(r); write(false); });
    } else if (d.type === 'vec') {
      const isNormal = !!d.normal && String(cur ?? '').trim().toLowerCase() === 'normal';
      const parts = isNormal ? [] : String(cur ?? '').split(',').map((s) => s.trim());
      const ph = Array.isArray(d.ph) ? d.ph : [];
      const ins = Array.from({ length: d.n }, (_, i) => el('input', { type: 'text', inputmode: 'decimal', spellcheck: false, value: parts[i] ?? '', placeholder: ph[i] ?? '', 'data-row-field': `${d.name}${i}`, 'aria-label': `${sch.short || sch.label} ${rows.indexOf(r) + 1}: ${d.label.replace(/ \(.*\)$/, '')} ${'xyz'[i] || i + 1}` }));
      const sync0 = () => { const vals = ins.map((x) => x.value.trim()); slot.set(vals.every((x) => x === '') ? '' : vals.map((x, i) => (x === '' && !(d.optional && i >= d.optional) ? (/^-?[\d.]/.test(ph[i] ?? '') ? ph[i] : '0') : x)).filter((x, i) => !(d.optional && i >= d.optional && x === '')).join(',')); card_refresh(r); write(false); };
      // each box takes one number (numfield.js): the vector is written only while all three are numbers
      const sync = () => { const ok = ins.every((x) => !numberNeed(x.value)); for (const x of ins) if (!numberNeed(x.value)) clearBad(x); if (ok) sync0(); };
      for (const x of ins) {
        x.addEventListener('input', sync);
        x.addEventListener('change', () => { const need = numberNeed(x.value); if (need) flagBad(x, { label: x.getAttribute('aria-label'), need, kept: keptWords(parts[ins.indexOf(x)], ph[ins.indexOf(x)]), key: keyOf(rows.indexOf(r)) }); });
      }
      inp = el('div.vecin', { 'data-row-field': d.name, style: { gridTemplateColumns: `repeat(${d.n}, minmax(0, 1fr))` } }, ...ins);
      inp.clearQuiet = () => { for (const x of ins) x.value = ''; };
      inp.setVec = (arr) => { arr.forEach((x, i) => { ins[i].value = String(+(+x).toFixed(5)); }); sync(); };
      if (!d.normal) return inp;
      // dir=normal (sensor_spec): the local aero-surface normal at the point, any dihedral; needs Through = spline
      const chk = el('input', { type: 'checkbox', checked: isNormal, 'data-row-field': `${d.name}_normal` });
      const dis = () => { for (const x of ins) x.disabled = chk.checked; };
      dis();
      chk.addEventListener('change', () => {
        if (chk.checked) { for (const x of ins) x.value = ''; slot.set('normal'); card_refresh(r); write(false); } else sync();
        dis();
      });
      const wrap = el('div.vecwrap', {}, inp, el('label.chk.small', { title: 'dir=normal: measure along the local surface normal at the point (works on a dihedral or a fin; needs Through = spline)' }, chk, 'surface normal'));
      wrap.clearQuiet = inp.clearQuiet;
      wrap.setVec = (arr) => { chk.checked = false; dis(); inp.setVec(arr); };
      return wrap;
    } else if (d.type === 'signals' || d.type === 'signal1') {
      const id = `sig_${kind}_${Math.random().toString(36).slice(2, 7)}`;
      const names = d.sigs === 'out' ? driven(ctx).map((c) => `${c}_cmd`) : d.type === 'signal1' ? ctx.plantOutputs() : ctx.signals();
      inp = el('input', { type: 'text', value: cur ?? '', placeholder: d.ph ?? (d.sigs === 'out' ? 'name, or flap_cmd to drive an actuator' : ''), list: id, spellcheck: false, 'data-row-field': d.name });
      inp.after = el('datalist', { id }, ...names.map((x) => el('option', { value: x })));
      inp.addEventListener('input', (e) => { slot.set(e.target.value); card_refresh(r); write(false); });
      const w = el('span.sigin', {}, inp, inp.after);
      w.input = inp;
      return w;
    } else {
      const shape = d.type === 'number' ? (INT_FIELDS.has(d.name) ? 'i' : 'n') : d.nums ? 'n*' : null;
      inp = el('input', { type: 'text', inputmode: d.type === 'number' ? 'decimal' : null, value: cur ?? '', placeholder: d.ph !== undefined ? String(Array.isArray(d.ph) ? d.ph.join(', ') : d.ph) : '', spellcheck: false, 'data-row-field': d.name, 'aria-label': `${sch.short || sch.label} ${rows.indexOf(r) + 1}: ${d.label.replace(/ \(.*\)$/, '')}` });
      if (shape) rowNumber(inp, shape, slot, () => { card_refresh(r); write(false); }, r);
      else inp.addEventListener('input', (e) => { slot.set(e.target.value); card_refresh(r); write(false); });
      if (d.name === 'name' && ['sensor', 'element', 'effector'].includes(kind)) {
        let was = String(cur ?? '').trim();
        inp.addEventListener('change', () => {
          const now = String(slot.get() ?? '').trim(), old = was;
          if (!now) return;                          // an emptied box: the old name is kept for the next text
          was = now;
          const nm = (x) => (kind === 'effector' ? getF(x, 'name') : x.pos[0] ?? '');
          if (!old || old === now || rows.some((x) => sameName(nm(x), old)) || rows.filter((x) => sameName(nm(x), now)).length > 1) return;
          if (renameSignals(ctx.values(), kind, old, now, rows)) write(true);
        });
      }
    }
    return inp;
  };
  // U93: a number field of a row takes what is typed while it is a number; text is refused at the field when the
  // user leaves it (numfield.js), the row keeps its value and the Run gate names the field
  const rowNumber = (inp, shape, slot, after, r) => {
    const kept = () => keptWords(slot.get(), inp.placeholder);
    inp.addEventListener('input', () => { if (!numberNeed(inp.value, shape)) { clearBad(inp); slot.set(inp.value); after(); } });
    inp.addEventListener('change', () => { const need = numberNeed(inp.value, shape); if (need) flagBad(inp, { label: inp.getAttribute('aria-label'), need, kept: kept(), key: keyOf(rows.indexOf(r)) }); });
  };
  const cards = new Map();
  function card_refresh(r) {
    const c = cards.get(r);
    if (!c) return;
    c.sum.textContent = sch.summary(r);
    const ps = problems(kind, r, rows, ctx);
    // a row just added is not an error yet (A111 / A75): what it still needs is shown plainly until the user
    // leaves the row; then the open items turn into warnings
    const fresh = freshRows.has(keyOf(rows.indexOf(r)));
    c.warn.replaceChildren(...(fresh && ps.length ? [el('div.help.dim.row-todo', { text: `To do: ${ps.map((t) => t.replace(/\.$/, '').replace(/^\w/, (x) => x.toLowerCase())).join('; ')}.` })]
      : ps.map((t) => el('div.help.warn', { text: t }))));
    c.root.classList.toggle('has-problem', !fresh && ps.length > 0);
    if (c.map) c.map.refresh();
  }

  function card(r, ri) {
    const d = defs(r);
    const entries = { sum: el('span.row-sum'), warn: el('div.row-warn') };
    const head = el('div.link-head', {}, el('span.link-tag', { title: keyOf(ri) }, `${sch.short || sch.label} ${ri + 1}`, el('span.cfgkey', { text: ` ${keyOf(ri)}` })), entries.sum,
      el('span.row-tools', {},
        btn('↑', 'move up', () => { if (ri > 0) { [rows[ri - 1], rows[ri]] = [rows[ri], rows[ri - 1]]; write(true); } }, '.icon'),
        btn('↓', 'move down', () => { if (ri < rows.length - 1) { [rows[ri + 1], rows[ri]] = [rows[ri], rows[ri + 1]]; write(true); } }, '.icon'),
        btn('✕', `remove ${keyOf(ri)}`, () => { rows.splice(ri, 1); write(true); }, '.icon.danger')));
    const grid = el('div.row-grid');
    const groups = new Map();
    const place = (fd, slot) => {
      const wide = fd.type === 'vec' && fd.n >= 3 || fd.type === 'signals' || fd.name === 'num' || fd.name === 'den' || fd.name === 'values';
      const ctl = control(fd, r, slot);
      const lab = el('label.row-f' + (wide ? '.wide' : ''), { title: fd.name }, el('span', { text: fd.label + (fd.unit ? ` [${fd.unit}]` : '') + (fd.req ? ' *' : '') }), ctl);
      if (fd.group) {
        if (!groups.has(fd.group)) groups.set(fd.group, []);
        groups.get(fd.group).push([fd, lab]);
      } else grid.append(lab);
      return ctl;
    };
    let nodeCtl = null, atCtl = null, rotAt = null, dirCtls = [];
    d.pos.forEach((fd, i) => {
      if (fd.rest) {      // all remaining positional tokens as one text value
        place(fd, { get: () => r.pos.slice(i).join(', '), set: (x) => { r.pos.length = i; r.pos.push(...String(x).split(/[\s,;]+/).filter(Boolean)); } });
      } else {
        place(fd, { pos: true, get: () => r.pos[i] ?? '', set: (x) => {
          while (r.pos.length < i) r.pos.push('');
          r.pos[i] = x;
          if (['kind', 'type', 'order'].includes(fd.name) && !sch.generic) {     // the type decides which fields apply: drop the others
            const keep = new Set(sch.fields(r, ctx).map((f) => f.name));
            r.fields = r.fields.filter(([k]) => keep.has(k));
            r.pos.length = Math.min(r.pos.length, sch.pos(r, ctx).length);
          }
        } });
        if (fd.dflt && !r.pos[i] && !fd.req) r.pos[i] = fd.dflt;
      }
    });
    d.fields.forEach((fd) => {
      if (fd.type === 'node') {
        nodeCtl = place({ ...fd, type: 'number' }, { get: () => getF(r, 'node') || '', set: (x) => { setF(r, 'node', x); if (String(x).trim()) setF(r, 'at', ''); } });
        return;
      }
      const ctl = place(fd, fd.get ? { get: () => fd.get(r), set: (x) => fd.set(r, x) } : { get: () => getF(r, fd.name), set: (x) => { setF(r, fd.name, x); if (fd.alt === 'node' && String(x).trim() && nodeCtl) { setF(r, 'node', ''); nodeCtl.value = ''; } } });
      if (fd.alt === 'node') rotAt = ctl;
      if (fd.point) atCtl = ctl;
      if (fd.dirOf) dirCtls.push([fd, ctl]);
    });
    // scheduled pairs: a mini table x, f(x)
    let pairBox = null;
    const pf = sch.pairsField ? sch.pairsField(r) : null;      // the pairs are one field (points=x1,f1,...) instead of positional values
    if (sch.pairs || pf) {
      const pts = [];
      const src = pf ? ['', '', ...getF(r, pf).split(',').filter((x) => x !== '')] : r.pos;
      for (let i = 2; i < src.length; i += 2) pts.push([src[i], src[i + 1] ?? '']);
      const setPts = pf ? () => setF(r, pf, pts.flat().join(',')) : () => { r.pos.length = 2; for (const [x, f] of pts) r.pos.push(x, f); };
      const xName = sch.xName ? sch.xName(r, ctx) : (r.pos[1] || 'v') === 'q' ? 'q [Pa]' : 'V [m/s]';
      pairBox = el('div.pairs', {}, el('div.pairs-h', {}, el('span', { text: xName }), el('span', { text: typeof sch.yName === 'function' ? sch.yName(r, ctx) : sch.yName || 'multiplier' }), el('span')),
        ...pts.map(([x, f], i) => {
          const lab = `${sch.short || sch.label} ${ri + 1}: point ${i + 1}`;
          const a = el('input', { type: 'text', inputmode: 'decimal', spellcheck: false, value: x, 'data-row-field': `x${i}`, 'aria-label': `${lab} ${xName.replace(/ \[.*/, '')}` }),
            b = el('input', { type: 'text', inputmode: 'decimal', spellcheck: false, value: f, 'data-row-field': `f${i}`, 'aria-label': `${lab} ${sch.yWord || 'multiplier'}` });
          const upd = () => { if (numberNeed(a.value) || numberNeed(b.value)) return; pts[i] = [a.value, b.value]; setPts(); card_refresh(r); write(false); };
          rowNumber(a, 'n', { get: () => x, set: () => {} }, upd, r); rowNumber(b, 'n', { get: () => f, set: () => {} }, upd, r);
          return el('div.pairs-r', {}, a, b, btn('✕', 'remove the point', () => { pts.splice(i, 1); setPts(); write(true); }, '.icon'));
        }),
        btn('+ Point', 'add a breakpoint', () => { const last = pts.at(-1); pts.push([last ? String(+(+last[0] + (sch.step ? sch.step(r, ctx) : 50)).toFixed(6)) : '0', last ? last[1] : sch.y0 ?? '1']); setPts(); write(true); }));
    }
    const more = [...groups].map(([g, list]) => {
      const set = list.some(([fd]) => fd.type === 'vec' ? !!getF(r, fd.name) : !!getF(r, fd.name));
      return el('details.row-more', { open: set, 'data-more': g }, el('summary', { text: g }), el('div.row-grid', {}, ...list.map(([, l]) => l)));
    });
    // free fields that no control shows (kept so a hand-written row is never damaged)
    const shown = new Set([...d.fields.map((f) => f.name), 'at', ...(pf ? [pf] : [])]);
    const odd = r.fields.filter(([k]) => !shown.has(k) && !(sch.generic && false));
    const oddBox = odd.length ? el('div.row-odd', { text: `Also in this row: ${odd.map(([k, x]) => `${k}=${x}`).join(' ')}` }) : null;
    // node picker (rotor node, sensor point)
    let mapBox = null, mapRef = null;
    const byNode = !!sch.node || !!(sch.pickNode && nodeCtl);      // a pick gives the node id, else the point
    if (byNode || atCtl) {
      mapBox = el('details.row-more.row-map', { 'data-more': 'map' }, el('summary', { text: byNode ? 'Pick the node on the model' : 'Pick the point on the model' }));
      const build = () => {
        const nd = ctx.nodes();
        mapBox.querySelector('.nodemap')?.remove();
        for (const n of mapBox.querySelectorAll(':scope > .help')) n.remove();
        if (!nd) {
          mapBox.append(el('div.help.dim', { text: ctx.nodesNote ? ctx.nodesNote() : 'The structure preview is loading.' }));
          Promise.resolve(ctx.needNodes()).then(() => { if (ctx.nodes() && mapBox.isConnected && mapBox.open) build(); });
          return;
        }
        // the plane in which the arrow is seen best: rotor = looking along the shaft (disc face-on); sensor = containing the direction
        const startView = () => {
          if (sch.pickNode) {      // the view that spreads the nodes most (a beam seen end-on is one dot); of equal ones the one that shows the arrow
            const ext = [0, 1, 2].map((i) => { const x = nd.pts.map((p) => p[i]); return x.reduce((m, y) => Math.max(m, y), -Infinity) - x.reduce((m, y) => Math.min(m, y), Infinity); });
            const seen = [ext[1] ** 2 + ext[2] ** 2, ext[0] ** 2 + ext[2] ** 2, ext[0] ** 2 + ext[1] ** 2];      // looking along x, y, z
            const best = Math.max(...seen), a = (sch.arrow(r) || [0, 0, 1]).map(Math.abs), along = a.indexOf(Math.max(...a));
            const ok = [2, 0, 1].filter((i) => seen[i] >= 0.95 * best);
            return ['front', 'side', 'top'][ok.find((i) => i !== along) ?? ok[0]];
          }
          const vec = sch.node ? (isVec(getF(r, 'axis')) ? nums(getF(r, 'axis')) : [-1, 0, 0]) : (isVec(getF(r, r.pos[1] && r.pos[1].startsWith('rot') ? 'axis' : 'dir')) ? nums(getF(r, r.pos[1] && r.pos[1].startsWith('rot') ? 'axis' : 'dir')) : [0, 0, 1]);
          const a = vec.map(Math.abs), m = a.indexOf(Math.max(...a));
          if (sch.node) return ['front', 'side', 'top'][m];
          return m === 2 ? 'side' : 'top';
        };
        const marks = () => {
          const out = [];
          const at = (() => {
            if (byNode) {
              const id = getF(r, 'node'); if (id) { const i = nd.ids ? nd.ids.indexOf(+id) : +id - 1; return i >= 0 && nd.pts[i] ? nd.pts[i] : null; }
              return isVec(getF(r, 'at')) ? nums(getF(r, 'at')) : null;
            }
            return isVec(getF(r, 'at')) ? nums(getF(r, 'at')) : null;
          })();
          if (at && sch.node) {
            const hub = isVec(getF(r, 'hub')) ? nums(getF(r, 'hub')) : [0, 0, 0];
            const ax = isVec(getF(r, 'axis')) ? nums(getF(r, 'axis')) : [-1, 0, 0];
            const rad = num(getF(r, 'radius')); const R = Number.isFinite(rad) ? rad : Number((ctx.values() || {}).rotor_radius ?? ctx.dflt('rotor_radius')) || 1;
            const rpm = num(getF(r, 'rpm')); const rp = Number.isFinite(rpm) ? rpm : Number((ctx.values() || {}).rotor_rpm ?? ctx.dflt('rotor_rpm')) || 1;
            const hubp = at.map((x, i) => x + hub[i]);
            out.push({ kind: 'rotor', at: hubp, center: hubp, dir: ax, radius: R, sense: Math.sign(rp), color: '#126b57', active: true, label: getF(r, 'name') || `rotor ${ri + 1}` });
            out.push({ kind: 'point', at, color: '#b76b2a', label: '' });
          } else if (at) {
            const key = r.pos[1] && r.pos[1].startsWith('rot') ? 'axis' : 'dir';
            const dd = sch.arrow ? sch.arrow(r) || undefined : isVec(getF(r, key)) ? nums(getF(r, key)) : (key === 'axis' ? [0, 1, 0] : [0, 0, 1]);
            out.push({ kind: 'point', at, dir: dd, color: '#b76b2a', active: true, label: r.pos[0] || (sch.arrow ? getF(r, 'name') : '') });
          }
          // the other rows of this family, faint
          rows.forEach((o, oi) => { if (o === r) return; const oat = byNode && getF(o, 'node') ? (() => { const id = getF(o, 'node'); const i = nd.ids ? nd.ids.indexOf(+id) : +id - 1; return i >= 0 ? nd.pts[i] : null; })() : (isVec(getF(o, 'at')) ? nums(getF(o, 'at')) : null); if (oat) out.push({ kind: 'point', at: oat, color: '#9aa7a1', label: sch.node ? (getF(o, 'name') || `rotor ${oi + 1}`) : (o.pos[0] || getF(o, 'name') || '') }); });
          return out;
        };
        const nm = nodeMap({ nodes: nd.pts, ids: nd.ids, marks: marks(), view: startView(), height: 200, onPick: (id, pt) => {
          if (byNode) { setF(r, 'node', String(id)); setF(r, 'at', ''); nodeCtl.value = String(id); if (rotAt) rotAt.clearQuiet(); }
          else { atCtl.setVec(pt); }
          card_refresh(r); write(false);
        } });
        mapBox.append(nm);
        mapRef = { refresh: () => nm.update({ marks: marks() }) };
        const c = cards.get(r); if (c) c.map = mapRef;
      };
      const mk = `${kind}${ri}`;
      mapBox.addEventListener('toggle', () => { mapOpen.set(mk, mapBox.open); if (mapBox.open && !mapBox.querySelector('.nodemap')) build(); });
      mapBox.open = mapOpen.has(mk) ? mapOpen.get(mk) : !!sch.node && (rows.length === 1 || !(getF(r, 'node') || getF(r, 'at')));
      if (mapBox.open) build();
      if (nodeCtl) nodeCtl.addEventListener('input', () => mapRef && mapRef.refresh());
      mapBox._build = build;
    }
    const root = el('div.link-card.form-row.row-card', { 'data-key': keyOf(ri), 'data-kind': kind }, head, grid, pairBox, ...more, mapBox, oddBox, entries.warn);
    cards.set(r, { root, sum: entries.sum, warn: entries.warn, map: mapRef });
    freshRefresh.set(keyOf(ri), () => card_refresh(r));
    card_refresh(r);
    return root;
  }
  /** The rows as one table: a line per row, the fields marked `more` in extra columns, rows pasted from a spreadsheet. */
  function tableEditor() {
    const all = sch.fields({ pos: [], fields: [] }, ctx);
    const used = (f) => rows.some((r) => getF(r, f.name) !== '');
    const extra = all.filter((f) => f.more);
    const openMore = tableMore.has(kind) ? tableMore.get(kind) : false;
    const cols = all.filter((f) => !f.more || openMore || used(f));
    const msgs = el('div.row-warn');
    const trs = new Map();
    const refresh = () => {
      msgs.replaceChildren(...rows.flatMap((r, i) => {
        const ps = freshRows.has(keyOf(i)) ? [] : problems(kind, r, rows, ctx);
        const tr = trs.get(r);
        if (tr) tr.classList.toggle('has-problem', ps.length > 0);
        return ps.map((t) => el('div.help.warn', { text: `${sch.short} ${i + 1}${getF(r, 'name') ? ` (${getF(r, 'name')})` : ''}: ${t}` }));
      }));
    };
    const body = el('tbody');
    const paste = (e, ri, ci) => {
      const t = (e.clipboardData || window.clipboardData)?.getData('text') || '';
      if (!/[\t\n]/.test(t.trim())) return;                      // one value: the normal paste
      e.preventDefault();
      t.replace(/\r/g, '').split('\n').filter((x) => x.trim()).forEach((line, i) => {
        while (rows.length <= ri + i) rows.push({ pos: [], fields: [['name', freeName('case', rows)]] });
        line.split('\t').forEach((x, j) => {
          const f = cols[ci + j];
          const val = f && f.type === 'number' ? x.trim().replace(/,(?=\d{3}\b)/g, '') : x.trim().replace(/[^A-Za-z0-9_.+-]+/g, '_');
          if (f && val !== '' && (f.type !== 'number' || !numberNeed(val))) setF(rows[ri + i], f.name, val);
        });
      });
      write(true);
    };
    rows.forEach((r, ri) => {
      const tr = el('tr', { 'data-key': keyOf(ri) });
      cols.forEach((f, ci) => {
        const slot = { get: () => getF(r, f.name), set: (x) => setF(r, f.name, x) };
        const inp = el('input', { type: 'text', inputmode: f.type === 'number' ? 'decimal' : null, spellcheck: false, value: slot.get(), placeholder: f.ph ?? '',
          'data-row-field': f.name, 'aria-label': `${sch.short} ${ri + 1}: ${f.label}` });
        if (f.type === 'number') rowNumber(inp, 'n', slot, () => { refresh(); write(false); }, r);
        else inp.addEventListener('input', () => { slot.set(inp.value.trim()); refresh(); write(false); });
        inp.addEventListener('paste', (e) => paste(e, ri, ci));
        tr.append(el('td' + (f.type === 'number' ? '' : '.txt'), {}, inp));
      });
      tr.append(el('td.tools', {}, btn('⧉', `copy ${sch.short.toLowerCase()} ${ri + 1}`, () => {
        rows.splice(ri + 1, 0, { pos: [], fields: [...r.fields.filter(([k]) => k !== 'name').map((x) => x.slice()), ['name', freeName(getF(r, 'name') || 'case', rows)]] }); write(true); }, '.icon'),
      btn('✕', `remove ${sch.short.toLowerCase()} ${ri + 1}`, () => { rows.splice(ri, 1); write(true); }, '.icon.danger')));
      trs.set(r, tr);
      freshRefresh.set(keyOf(ri), refresh);
      body.append(tr);
    });
    const head = el('tr', {}, cols.map((f) => el('th', { title: f.name }, f.label + (f.req ? ' *' : ''), f.unit ? el('span.u', { text: f.unit }) : null)), el('th'));
    const more = extra.length && !extra.every(used) ? btn(openMore ? 'Fewer columns' : 'Rates, sideslip, density...', 'show or hide the columns of the less usual conditions',
      () => { tableMore.set(kind, !openMore); ctx.changed(true); }, '.linkish') : null;
    refresh();
    return el('div', {}, el('div.row-table-wrap', {}, el('table.row-table', {}, el('thead', {}, head), body)), more, msgs);
  }
  const addRow = () => {
    const n = rows.length + 1;
    const sample = {
      actuator: { pos: [driven(ctx).find((c) => !rows.some((r) => r.pos[0] === c)) || driven(ctx)[0] || '', '2'], fields: [] },
      sensor: { pos: [`sensor${n}`, 'disp'], fields: [] },
      element: { pos: [`element${n}`, 'gain'], fields: [] },
      schedule: { pos: ['', 'v', '0', '1', '100', '1'], fields: [] },
      rotor: { pos: [], fields: [['name', `rotor${n}`]] },
      variation: { pos: ['mode_frequency'], fields: [] },
      asym_mass: { pos: [], fields: [] },
      load: { pos: [], fields: [['name', `load${n}`], ['dof', 'fz'], ...(freqMode(ctx) ? [] : [['shape', 'half_sine'], ['t0', String(v.release_time ?? '0')], ['dur', '0.05']])] },
      command: { pos: [], fields: [['control', commandable(ctx).find((c) => !rows.some((r) => getF(r, 'control') === c)) || commandable(ctx)[0] || 'control'], ['shape', 'ramp'], ['amp', '1'], ['t0', '0'], ['dur', '0.1']] },
      store: { pos: [], fields: [['name', `store${n}`], ['t_release', String(v.release_time ?? '0')]] },
      applied_force: { pos: [], fields: [['name', `force${n}`], ['dof', 'fz']] },
      effector: { pos: [], fields: [['name', rows.length ? getF(rows[rows.length - 1], 'name') || 'jet' : 'jet'], ['dof', 'fz']] },
      aero_derivative: { pos: [], fields: [['variable', ['alpha', 'pitch_rate', 'beta', 'roll_rate', 'yaw_rate'].find((x) => !rows.some((r) => getF(r, 'variable') === x)) || 'alpha']] },
      control_schedule: { pos: [ctx.controls().find((c) => !rows.some((r) => r.pos[0] === c) && !(ctx.freeVars && ctx.freeVars().includes(c.toLowerCase()))) || ctx.controls()[0] || 'control', 'alpha', '0', '0', '10', '0'], fields: [] },
      // a new case starts from the speed, load factor and altitude of the one above it; rates and sideslip are not carried over
      flight_case: { pos: [], fields: [...(rows.length ? rows[rows.length - 1].fields.filter(([k]) => ['velocity', 'eas', 'nz', 'altitude', 'mach'].includes(k)) : [['nz', '1']]), ['name', freeName('case', rows)]] },
    }[kind] || { pos: [], fields: [] };
    rows.push({ pos: sample.pos.slice(), fields: sample.fields.map((x) => x.slice()) });
    freshRows.add(keyOf(rows.length - 1));
    write(true);
  };
  root.append(
    el('div.rows-head', {}, opts.noTitle ? el('span.spacer') : el('b.rows-title', { text: title }), fmt && !opts.noHelp ? el('details.qmark.cfgkey', {}, el('summary', { title: 'Config line format (shown with Config keys)', text: '?' }), el('div.help', { text: fmt })) : null,
      opts.noTitle ? null : el('span.spacer'), btn(`+ ${opts.addLabel || sch.short || sch.label}`, `add a ${String(sch.label).toLowerCase()}`, addRow)),
    ...(rows.length ? sch.table ? [tableEditor()] : rows.map(card) : [el('div.help.dim.rows-empty', { text: opts.empty || `No ${String(sch.plural || 'rows').toLowerCase()} yet.` })]));
  return root;
}

// ------------------------------------------------------------------ the ASE loop: picture + the four editors
/** Parsed loop of the case: sensors, elements, actuators with their signals. */
export function loopModel(v) {
  const rowsOf = (k) => rowKeys(k, v).map((key) => ({ key, ...splitRow(v[key]) }));
  const sensors = rowsOf('sensor').map((r) => ({ name: r.pos[0], kind: r.pos[1] || 'disp', r }));
  const elements = rowsOf('element').map((r) => ({
    name: r.pos[0], type: r.pos[1] || 'gain', ins: getF(r, 'in').split(',').filter(Boolean).map((s) => s.replace(/^[+-]/, '')),
    outs: (getF(r, 'out') ? getF(r, 'out').split(',').filter(Boolean) : [r.pos[0]]), r }));
  const actuators = rowsOf('actuator').map((r) => ({ control: r.pos[0], cmd: `${r.pos[0]}_cmd`, order: r.pos[1] || '2', f: r.pos[2], r }));
  const schedules = rowsOf('schedule').map((r) => ({ target: r.pos[0], by: r.pos[1] || 'v' }));
  return { sensors, elements, actuators, schedules };
}
export const signalNames = (v) => {
  const m = loopModel(v);
  return [...new Set([...m.sensors.map((s) => s.name), ...m.elements.flatMap((e) => e.outs), ...m.actuators.map((a) => a.cmd)].filter(Boolean))];
};

const ELEM_SHORT = { gain: (e) => `gain ${getF(e.r, 'k') || '?'}`, pid: () => 'PID', leadlag: (e) => `lead-lag ${getF(e.r, 'fz') || '?'}/${getF(e.r, 'fp') || '?'} Hz`,
  lowpass: (e) => `low-pass ${getF(e.r, 'f') || '?'} Hz`, notch: (e) => `notch ${getF(e.r, 'f') || '?'} Hz`, washout: (e) => `washout ${getF(e.r, 'f') || '?'} Hz`,
  delay: (e) => `delay ${getF(e.r, 't') || '?'} s`, sum: () => 'sum', tf: () => 'transfer function', ss: () => 'state space',
  limit: (e) => `limit ${getF(e.r, 'max') ? `±${getF(e.r, 'max')}` : [getF(e.r, 'lo'), getF(e.r, 'hi')].filter(Boolean).join(' … ') || 'on the rate'}`, deadband: (e) => `dead band ±${getF(e.r, 'width') || '?'}`,
  table: () => 'table', scale: () => 'gain that follows a signal', product: () => 'product' };

/** Text picture of the loop: one line per path sensor -> elements -> actuator -> control surface; the cut point is marked. */
export function loopPicture(v, { cuts = null, scheduled = true, simple = null } = {}) {
  const m = loopModel(v);
  const cutSet = new Set(cuts && cuts.length ? cuts : m.actuators.map((a) => a.cmd));
  const box = el('div.loop-pic', { 'data-loop-pic': '' });
  const chip = (t, cls = '', title = '') => el('span.chip' + cls, { text: t, title });
  const arrow = () => el('span.arr', { text: '→' });
  if (!m.actuators.length && !m.sensors.length && !m.elements.length) {
    box.append(el('div.help.dim', { text: simple || 'Add a sensor, the control law and an actuator to draw the loop.' }));
    return box;
  }
  const prod = new Map();     // signal -> producing element
  for (const e of m.elements) for (const o of e.outs) prod.set(o, e);
  const sens = new Map(m.sensors.map((s) => [s.name, s]));
  const kindName = (k) => wordOf(SENSOR_WORDS, k);
  const elemNode = (e) => {
    const sc = m.schedules.find((s) => s.target === e.name);
    return { t: `${e.name}: ${(ELEM_SHORT[e.type] || (() => e.type))(e)}${sc && scheduled ? ` (× f(${sc.by}))` : ''}`, cls: '.elem' };
  };
  const lines = [];
  const used = new Set();
  // walk backwards from a signal to the sensors; `tail` is the chain already known (towards the actuator)
  const expand = (sig, tail, seen) => {
    const e = prod.get(sig);
    if (e && !seen.has(e)) {
      used.add(e.name);
      if (!e.ins.length) { lines.push([{ t: `${e.name} has no input`, cls: '.bad' }, ...tail]); return; }
      for (const i of e.ins) expand(i, [elemNode(e), ...tail], new Set([...seen, e]));
    } else if (sens.has(sig)) {
      lines.push([{ t: `${sig} (${kindName(sens.get(sig).kind)})`, cls: '.sens' }, ...tail]);
    } else lines.push([{ t: sig || '?', cls: '.bad', title: 'no sensor or element produces this signal' }, ...tail]);
  };
  for (const a of m.actuators) {
    const lag = a.order === 'tf' ? '(transfer function)' : a.order === '1' ? `(lag ${a.f || '?'} Hz)` : `(${a.f || '20'} Hz)`;
    const tail = [{ cut: cutSet.has(a.cmd), sig: a.cmd }, { t: `actuator ${lag}`, cls: '.act' }, { t: a.control || '?', cls: '.surf' }];
    if (prod.has(a.cmd)) expand(a.cmd, tail, new Set());
    else if (simple && !m.elements.length) lines.push([{ t: simple, cls: '.sens' }, ...tail]);
    else lines.push(tail);
  }
  for (const l of lines.slice(0, 12)) {
    const parts = [];
    l.forEach((x, i) => {
      if (x.sig !== undefined && x.cut !== undefined) {
        parts.push(arrow(), el('span.cut' + (x.cut ? '.on' : ''), { title: x.cut ? `the loop is opened here for the margins (${x.sig})` : x.sig, text: x.cut ? `✂ ${x.sig}` : x.sig }), arrow());
      } else {
        if (i && !(l[i - 1].sig !== undefined)) parts.push(arrow());
        parts.push(chip(x.t, x.cls || '', x.title || ''));
      }
    });
    box.append(el('div.loop-line', {}, ...parts));
  }
  const loose = m.elements.filter((e) => !used.has(e.name));
  if (loose.length) box.append(el('div.help.warn', { text: `Not connected to an actuator: ${loose.map((e) => e.name).join(', ')}.` }));
  return box;
}

/** The whole ASE loop block: picture + sensors / control law / actuators / schedules. */
export function loopBlock(ctx, { cuts, simple, kinds, empties = {} }) {
  const root = el('div.loop-block', { 'data-loop': '' });
  const pic = el('div.loop-pic-wrap');
  const redraw = () => { const v = ctx.values(); pic.replaceChildren(loopPicture(v, { cuts: cuts(), simple: simple() })); };
  const c2 = { ...ctx, onRows: () => { redraw(); ctx.onRows && ctx.onRows(); }, signals: () => signalNames(ctx.values()) };
  redraw();
  root.append(el('div.rows-head', {}, el('b.rows-title', { text: 'Loop' })), pic);
  for (const k of kinds) { const e = empties[k] && empties[k](); root.append(rowEditor(k, c2, e ? { empty: e } : {})); }
  return root;
}
