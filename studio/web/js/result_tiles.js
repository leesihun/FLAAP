// Summary tiles per route / mode, value formatting and generic tables for the Results workspace.
//
// TILES[model][mode] (or TILES[model]['*']) is a list of tile entries. An entry is either
//   t(label, key, unit, opts)  - key: dotted path into results.txt `summary` (an array path for keys that
//                                contain dots, e.g. ['peak', 'root.Mx.fsm']); unit: string or fn(summary);
//                                opts: sig (significant digits), hl (headline), none (text shown for a
//                                null value; without it a null tile is left out), scale (e.g. 100 for %),
//                                warn(value) -> true marks the tile as a warning
//   or a generator fn(summary, ctx) -> [tile, ...] for tiles that depend on the data (critical points, loads).
// A model without a table falls back to the critical points + numeric top-level values.

import { el, fmt } from './util.js';
import { machStatement, machGap } from './labels.js';

// ---------------------------------------------------------------- values
export function getPath(obj, key) {
  const path = Array.isArray(key) ? key : String(key).split('.');
  let v = obj;
  for (const p of path) { if (v === null || v === undefined || typeof v !== 'object') return undefined; v = v[p]; }
  return v;
}

/** A results.txt value written as a JSON string (nested mixed lists) back to an object. */
export function unJson(v) {
  if (typeof v === 'string' && /^\s*[[{]/.test(v)) { try { return JSON.parse(v); } catch { /* keep the string */ } }
  return v;
}

/** Plain-text value: numbers with `sig` digits, booleans yes/no, lists comma separated. */
export function valText(v, sig = 5) {
  v = unJson(v);
  if (v === null || v === undefined) return '–';          // also nan / inf in results.txt (the server sends null)
  if (typeof v === 'boolean') return v ? 'yes' : 'no';
  if (typeof v === 'number') return fmt(v, sig);
  if (Array.isArray(v)) {
    if (v.some((x) => x && typeof x === 'object')) return `${v.length} entries`;
    const s = v.slice(0, 12).map((x) => valText(x, sig)).join(', ');
    return v.length > 12 ? `${s}, … (${v.length})` : v.length ? s : '[]';
  }
  if (typeof v === 'object') return Object.keys(v).length ? Object.entries(v).map(([k, x]) => `${k} = ${valText(x, 4)}`).join(', ') : '{}';
  return String(v);
}

/** Physical unit of an output / signal name (gust, maneuver and transient naming), '' when unknown. */
export function unitOf(name, units = {}) {
  if (units && units[name]) return String(units[name]).replace(/\s*\(.*\)$/, '').replace(/\bkg\^0\.5\b/g, '√kg').replace(/\^0\.5\b/g, '^½').replace(/\^2/g, '²').replace(/\^3/g, '³');
  const n = String(name);
  const br = n.match(/\[([^\]]+)\]/);
  if (br) return br[1];
  if (/(^|[.:])F[xyz]($|[.:])/.test(n)) return 'N';
  if (/(^|[.:])M[xyz]($|[.:])/.test(n)) return 'N m';
  if (/^acc:/.test(n)) return 'm/s²';
  if (/^vel:/.test(n)) return 'm/s';
  if (/^disp:/.test(n)) return 'm';
  return '';
}

// ---------------------------------------------------------------- signal names
export const COMP = { Fx: 'force Fx', Fy: 'force Fy', Fz: 'shear Fz', Mx: 'bending Mx', My: 'torsion My', Mz: 'moment Mz', Mb: 'bending Mb', Mt: 'torsion Mt' };
const LOAD_METHOD = { fsm: 'FSM (force summation)', mdm: 'MDM (mode displacement)', mam: 'MAM (mode acceleration)', aero: 'aerodynamic only' };
/** "root.Fz.fsm" -> {name: 'Root shear Fz', method: 'FSM (force summation)'}; other names unchanged. */
const NODE_Q = { acc: 'acceleration', vel: 'velocity', disp: 'displacement' };
/** A branch / mode label as read ("mode7" -> "mode 7", "rigid1" -> "rigid-body 1"); other labels unchanged (C11). */
export function branchLabel(n) {
  const s = String(n);
  const m = s.match(/^(mode|rigid)\s*(\d+)$/i);
  if (m) return `${/^rigid/i.test(m[1]) ? 'rigid-body' : 'mode'} ${m[2]}`;
  // g method: an aerodynamic (lag / aperiodic) root that became unstable, kept as an extra branch (flutter.py) (B15)
  const a = s.match(/^aero root (\d+)$/i);
  return a ? `aero root ${a[1]} (non-structural)` : s;
}
export const MODAL_SIG = { eta: ['η', 'modal coordinate', 'mode-shape scale'], etad: ['η̇', 'modal velocity', '1/s × mode-shape scale'], etadd: ['η̈', 'modal acceleration', '1/s² × mode-shape scale'] };
const UVLM_GUST = { dCL_gust: 'ΔCL (gust)', dL_gust: 'Δlift (gust)', dMy_gust: 'Δ pitch moment (gust)', gust_at_LE: 'gust at the leading edge' };
/** Name of the span cut NN of the automatic span loads: they count from the root outwards. */
const spanCut = (nn) => (Number(nn) === 1 ? 'Wing root cut' : `Span cut ${nn} (from the root)`);
export function signalName(n) {
  // response at a structural node ("acc:n21.uz", transient): quantity, direction and node number (B74)
  const q = String(n).match(/^(acc|vel|disp):n(\d+)\.([ur][xyz])$/);
  if (q) return { name: `${NODE_Q[q[1]]} ${q[3]} · node ${q[2]}`, method: '', node: Number(q[2]) };
  if (String(n) === 'wg [m/s]') return { name: 'gust velocity w_g', method: '' };
  if (String(n) === 'dnz') return { name: 'Δn_z, load factor increment', method: '' };
  if (String(n) === 'dny') return { name: 'Δn_y, side load factor increment', method: '' };
  // V54: modal coordinates by their meaning, the same words on the Summary and the Time tab
  const md = String(n).match(/^(eta|etad|etadd):(.+)$/);
  if (md) return { name: `${MODAL_SIG[md[1]][0]}, ${md[2]} (${MODAL_SIG[md[1]][1]})`, method: '' };
  // V22: UVLM gust increments (timehist_uvlm.txt) in the words of the Summary tiles
  if (UVLM_GUST[String(n)]) return { name: UVLM_GUST[String(n)], method: '' };
  // typical-section freeplay signals (timehist_lco.txt): say what h and alpha are
  const SEC = { h: 'plunge h', alpha: 'pitch α', 'hinge [deg]': 'hinge rotation' };
  if (SEC[String(n)]) return { name: SEC[String(n)], method: '' };
  // nonlinear hinge elements of the general route ("delta_aileron [deg]", "friction_aileron [N m]", nonlinear_routes._history)
  const nl = String(n).match(/^(element|element_load):([^:]+?)(?::linear)?$/);          // nonlinearN in a response
  if (nl) return { name: nl[1] === 'element' ? `Nonlinear element “${nl[2]}”, deflection` : `Nonlinear element “${nl[2]}”, load`, method: '' };
  const he = String(n).match(/^(delta|friction)_(.+) \[[^\]]+\]$/);
  if (he) return { name: he[1] === 'delta' ? `“${he[2]}” deflection` : `friction at “${he[2]}”`, method: '' };
  // ASE GLA plant output "root Mx [N m]" = monitor station root (gla_note)
  const gl = String(n).match(/^([^\s.:]+) (F[xyz]|M[xyz]) \[[^\]]+\]$/);
  if (gl) return { name: `Station “${gl[1]}” ${COMP[gl[2]]}`, method: '', station: gl[1] };
  const m = String(n).match(/^([^.:]+)\.(F[xyz]|M[xyzbt])(?:\.(fsm|mdm|mam|aero))?(?: \((up|down)\))?$/);
  if (!m) return { name: String(n), method: '' };
  // <name>.<comp> is monitor station <name> (station keys), named as its load group is (stationGroup)
  const sp = m[1].match(/^span(\d+)$/);
  return { name: sp ? `${spanCut(sp[1])} ${COMP[m[2]]}` : `Station “${m[1]}” ${COMP[m[2]]}${m[4] ? `, ${m[4]} gust` : ''}`, method: LOAD_METHOD[m[3]] || '', station: sp ? '' : m[1] };
}

// ---------------------------------------------------------------- tile DOM
/** One tile: {label, value, unit, hl, warn, note, link:{href, text}}. Same markup as the other views (.stat). */
export function tileEl(tile) {
  const cls = 'div.stat' + (tile.hl ? '.hl' : '') + (tile.warn ? '.warn' : '') + (tile.long ? '.long' : '');
  // help: the solver's own note on what the number is, behind a "?" next to the label (click to read, click again to close)
  const help = tile.help ? el('details.thelp', {}, el('summary', { text: '?', title: 'What this number is', 'aria-label': 'What this number is' }),
    el('div.thelp-body', { text: tile.help })) : null;
  const pick = Number.isInteger(tile.pickMode) ? { 'data-mode': String(tile.pickMode), role: 'button', tabindex: '0', title: tile.title || 'Show this mode in the view below' } : null;
  return el(cls + (pick ? '.pick' : ''), pick || { title: tile.title || '' },
    el('div.l', {}, tile.label, help),
    el('div', {}, el('span.v', { text: tile.value }), tile.unit ? el('span.u', { text: tile.unit }) : null),
    tile.sub ? el('div.ts', { text: tile.sub, title: tile.subTitle || null }) : null,
    tile.link ? el('a.tile-link', { href: tile.link.href, text: tile.link.text }) : null,
    tile.action ? el('button.btn.small.tile-copy', { type: 'button', text: tile.action.text, title: tile.action.title || '', onclick: tile.action.run }) : null,
    tile.copy ? el('button.btn.small.tile-copy', { type: 'button', text: tile.copyLabel || 'Copy path', title: tile.copy, onclick: (ev) => {
      const b = ev.currentTarget;
      // the clipboard API needs a permission some browsers withhold: then the old copy command on a hidden field
      const legacy = () => {
        const ta = el('textarea', { style: { position: 'fixed', left: '-9999px' } });
        ta.value = tile.copy; document.body.append(ta); ta.select();
        let ok = false; try { ok = document.execCommand('copy'); } catch { ok = false; }
        ta.remove();
        if (!ok) throw new Error('copy');
      };
      Promise.resolve().then(() => (navigator.clipboard ? navigator.clipboard.writeText(tile.copy) : legacy())).catch(legacy)
        .then(() => { b.textContent = 'Copied'; }, () => { b.textContent = 'Copy failed: the path is in the tooltip'; })
        .finally(() => setTimeout(() => { b.textContent = tile.copyLabel || 'Copy path'; }, 2000));
    } }) : null);
}

/** Tiles as DOM, load tiles in their named groups (tile.group: {id, title, where, help, minor}): the tiles without a
 *  group in one row, then one block per group headed by its name and where it is cut / about which point the moments
 *  are taken; the solver's definition of the group behind "?". cls = class of the tile rows. */
export function tileBlocks(tiles, cls = 'div.stats.rtiles') {
  const free = tiles.filter((t) => !t.group);
  const groups = new Map();
  for (const t of tiles.filter((x) => x.group)) {
    if (!groups.has(t.group.id)) groups.set(t.group.id, { g: t.group, list: [] });
    groups.get(t.group.id).list.push(t);
  }
  const out = [];
  // the main result (hl) stands first: when it is a load of a station, that station comes before the other tiles
  const first = !free.some((t) => t.hl) && [...groups.values()].some((x) => !x.g.minor && x.list.some((t) => t.hl));
  const freeRow = free.length ? el(cls, {}, free.map(tileEl)) : null;
  if (freeRow && !first) out.push(freeRow);
  // major groups first (monitor stations), the automatic root cut after them
  const order = [...groups.values()].sort((a, b) => Number(!!a.g.minor) - Number(!!b.g.minor));
  for (const { g, list } of order) {
    const help = g.help ? el('details.thelp', {}, el('summary', { text: '?', title: 'How these loads are defined', 'aria-label': 'How these loads are defined' }),
      el('div.thelp-body', { text: g.help })) : null;
    // the automatic root cut beside monitor stations: folded under its heading, so the first screen keeps the stations
    // and the main plot (Q83); one click shows its tiles
    if (g.minor) {
      out.push(el('details.lgroup.minor', { 'aria-label': g.title },
        el('summary.lg-head', {}, el('span.lg-t', { text: g.title }), el('span.lg-w', { text: [g.where, `${list.length} value${list.length === 1 ? '' : 's'}`].filter(Boolean).join(' · ') })),
        help ? el('div.lg-head', {}, el('span.lg-w', { text: 'How these loads are defined' }), help) : null,
        el(cls, {}, list.map(tileEl))));
      continue;
    }
    out.push(el('section.lgroup', { 'aria-label': g.title },
      el('div.lg-head', {}, el('span.lg-t', { text: g.title }), g.where ? el('span.lg-w', { text: g.where }) : null, help),
      el(cls, {}, list.map(tileEl))));
  }
  if (freeRow && first) out.splice(order.filter((x) => !x.g.minor).length, 0, freeRow);
  return out;
}

// ---------------------------------------------------------------- critical points
const METHOD = { pk: 'PK method', k: 'K method', p: 'p method', g: 'g method', all: 'all methods', uvlm_state_space: 'UVLM state space',
  whirl: 'whirl flutter', whirl_rotor: 'rotor aero only', whirl_wing: 'wing aero only', whirl_coupled: 'wing + rotor aero', open: 'open loop', closed: 'closed loop', tsd: 'TSD', uvlm: 'UVLM' };
export const methodLabel = (m) => METHOD[m] || m.replace(/_/g, ' ');

/** Summary entries that are critical points: an object with a velocity and a kind or a frequency
 *  (flutter_pk, flutter_g, flutter_whirl, ...). Objects that merely carry a speed (rotor, response,
 *  whirl_derivatives, load_case) have neither, so no exclusion list is needed. */
export function critEntries(sm) {
  return Object.entries(sm || {}).filter(([, v]) => v && typeof v === 'object' && !Array.isArray(v)
    && 'velocity' in v && ('kind' in v || 'freq_hz' in v));
}

/** Tiles for the critical points. ctx.vmax[method] = highest speed of the sweep (from flutter_<method>.txt),
 *  ctx.derived[method] = first flutter point of a flutter file without a summary entry. */
function critTiles(sm, ctx = {}) {
  const out = [];
  const seen = new Set();
  // one method: no tile names it (the head of the Summary does); several: every tile does
  const nMeth = new Set([...critEntries(sm).map(([k]) => k.replace(/^flutter_/, '').replace(/_critical$/, '')),
    ...Object.keys(ctx.derived || {})]).size;
  let ref = null;
  const one = (m, v) => {
    seen.add(m);
    const lab = methodLabel(m);
    const ms = nMeth > 1 ? ` · ${lab}` : '';
    const what = v.kind && v.kind !== 'flutter' ? v.kind : 'flutter';
    // Q6: the tile is the sweep crossing; the Newton solution of the same point is said beside it (agrees or its value)
    const b = sm[`flutter_${m}_boundary`];
    const nb = b && typeof b === 'object' && b.converged !== false && typeof b.V_tas === 'number' && typeof v.velocity === 'number'
      ? (fmt(b.V_tas, 5) === fmt(v.velocity, 5) && (typeof b.f_hz !== 'number' || typeof v.freq_hz !== 'number' || fmt(b.f_hz, 4) === fmt(v.freq_hz, 4))
        ? 'sweep crossing; the Newton solution agrees' : `sweep crossing · Newton solution ${fmt(b.V_tas, 5)} m/s${typeof b.f_hz === 'number' ? `, ${fmt(b.f_hz, 4)} Hz` : ''}`) : '';
    // a branch already unstable where it enters the GAF table (summary flutter_<m>_unstable_entry): its onset lies
    // below, on extrapolated aerodynamics, so an instability may lie below this answer
    const ue = sm[`flutter_${m}_unstable_entry`];
    const ueOk = !!ue && typeof ue === 'object' && typeof ue.entry_velocity === 'number';
    const ueWho = ueOk ? (ue.name ? branchLabel(String(ue.name)) : `mode ${ue.mode}`) : '';
    const ueDo = ueOk && typeof ue.onset_k_extrapolated !== 'number' ? 'raise kmax' : 'raise kmax or start the sweep higher';
    // entry_converged false: its PK root did not converge where it enters the table (entry g / k unknown)
    const ueUnk = ueOk && ue.entry_converged === false;
    const ueIs = !ueOk ? '' : ueUnk ? `is unstable just beyond the GAF table and its root did not converge where it enters the table at ${fmt(ue.entry_velocity, 4)} m/s`
      : `is already unstable where it enters the GAF table at ${fmt(ue.entry_velocity, 4)} m/s`;
    const ueSub = ueOk ? `an instability may lie below: ${ueWho} ${ueIs}; ${ueDo}` : '';
    const ueAlert = ueOk ? { text: `Flutter · ${lab}: ${typeof v.velocity === 'number' ? `an instability may lie below the ${what} speed ${fmt(v.velocity, 4)} m/s` : 'no crossing was found, but the speed range is not free of flutter'}. ${ueUnk ? `${cap1s(ueWho)} is unstable (g = ${fmt(ue.last_g, 3)}) at ${fmt(ue.last_velocity, 4)} m/s on extrapolated aerodynamics (k = ${fmt(ue.last_k, 3)}, above the largest k of the table) and its root did not converge where it enters the table at ${fmt(ue.entry_velocity, 4)} m/s, so whether it is still unstable there is not known; at lower speeds`
      : `${cap1s(ueWho)} is already unstable (g = ${fmt(ue.entry_g, 3)}) where it enters the GAF table at ${fmt(ue.entry_velocity, 4)} m/s (k = ${fmt(ue.entry_k, 3)}, the largest k of the table); at lower speeds`} it needs a higher k${typeof ue.onset_k_extrapolated === 'number' ? ' and runs on extrapolated aerodynamics' : ', which the table does not cover'}, so its onset is not found.`,
      act: 'Edit reduced frequencies', fix: { key: 'kmax' },
      hint: typeof ue.onset_k_extrapolated === 'number' ? `Raise kmax above ${fmt(ue.onset_k_extrapolated, 3)} (or start the speed sweep at ${fmt(ue.entry_velocity, 4)} m/s or higher) and run again.`
        : 'The K method starts at the largest k of the table: raise kmax and run again (or check with the PK method).' } : undefined;
    if (typeof v.velocity === 'number') {
      // several methods: one tile per method, its frequency under the speed (Q83: about six tiles on the first screen)
      if (nMeth > 1) {
        // Q17: the difference to the first method's speed (the purpose of comparing methods)
        // V31: a difference is a sensitivity only on the same mode (branch name, or a frequency within 15 %); another mode is said as such
        const same = ref && what === ref.what && (v.name && ref.name ? String(v.name) === String(ref.name)
          : !(typeof v.freq_hz === 'number' && typeof ref.f === 'number') || Math.abs(v.freq_hz - ref.f) <= 0.15 * Math.max(v.freq_hz, ref.f));
        const d = same ? 100 * (v.velocity / ref.V - 1) : null;
        const other = ref && !same && what === ref.what ? `another mode than ${ref.lab} (${[v.name ? branchLabel(String(v.name)) : '', typeof v.freq_hz === 'number' ? `${fmt(v.freq_hz, 3)} Hz` : ''].filter(Boolean).join(', ')} vs ${[ref.name ? branchLabel(String(ref.name)) : '', typeof ref.f === 'number' ? `${fmt(ref.f, 3)} Hz` : ''].filter(Boolean).join(', ')}): no % change` : '';
        // roots lost only at speeds above this one cannot hide a lower crossing: a note, not a doubt about the speed
        // roots lost where a branch unstable beyond the table enters it (ueUnk) may hide an instability below
        const lostAbove = sm[`flutter_${m}_converged`] === false && typeof v.unconverged_from === 'number' && typeof v.velocity === 'number' && v.unconverged_from > v.velocity && !ueUnk;
        const unconv = sm[`flutter_${m}_converged`] === false && !lostAbove;
        const full = m === 'whirl_coupled';
        const exm = !!(ctx.extrap && ctx.extrap[m]) && v.source !== 'static';
        out.push({ label: `${what} speed${ms}`, value: fmt(v.velocity, 5), unit: 'm/s', hl: !out.some((x) => x.hl), warn: unconv || exm || ueOk || undefined,
          title: full ? 'the full model: wing aerodynamics and rotor aerodynamics together; the other two leave one of them out for comparison' : null,
          sub: [typeof v.freq_hz === 'number' ? `at ${fmt(v.freq_hz, 4)} Hz` : '', d !== null ? `${d >= 0 ? '+' : '−'}${fmt(Math.abs(d), 2)} % vs ${ref.lab}` : other,
            nb ? nb.replace('sweep crossing; the Newton solution agrees', 'Newton agrees') : '', unconv ? 'some roots did not converge' : '',
            ueOk ? ueSub : exm ? 'on extrapolated aerodynamics: not reliable' : '', machPoint(sm, m, ctx).sub].filter(Boolean).join(' · '),
          alert: unconv ? { text: `Flutter · ${lab}: some roots did not converge and were left out of the crossing search, so the speed is not proven where they are.`,
            act: 'Edit sweep', fix: { key: 'velocities' }, hint: 'Refine the speed sweep (velocities) and re-run.' } : ueAlert });
        // the lead method's static divergence (a real root crossing zero), when its sweep found one
        const cx = unJson(sm[`flutter_${m}_crossings`]);
        const dv = !ref && Array.isArray(cx) ? cx.filter((r) => r && r.kind === 'divergence' && typeof r.velocity === 'number').sort((a, b) => a.velocity - b.velocity)[0] : null;
        // V31: a divergence at a speed where the roots switched branches (flutter-file warning) is not proven
        const jmp = dv && (ctx.jumps || []).some(([x, st]) => Math.abs(x - dv.velocity) <= Math.max(2 * (st || 0), 0.03 * dv.velocity));
        if (dv) out.push({ label: `divergence speed${ms}`, value: fmt(dv.velocity, 5), unit: 'm/s', warn: jmp || undefined,
          sub: [dv.name ? `branch ${branchLabel(String(dv.name))}` : '', jmp ? 'near speeds where the roots switch branches: not proven' : ''].filter(Boolean).join(' · ') });
        if (!ref) ref = { V: v.velocity, lab, what, name: v.name, f: v.freq_hz };
        return;
      }
      const exv = ctx.extrap && ctx.extrap[m] && v.source !== 'static' ? ctx.extrap[m] : null;
      out.push({ label: `${what} speed${ms}`, value: fmt(v.velocity, 5), unit: 'm/s', hl: true,
        sub: ueOk ? ueSub : exv ? `on extrapolated aerodynamics (GAF table ends at k = ${fmt(exv.k, 3)}): not reliable` : [nb, machPoint(sm, m, ctx).sub].filter(Boolean).join(' · '),
        warn: ueOk || exv || machPoint(sm, m, ctx).sub ? true : undefined, subTitle: !ueOk && !exv && machPoint(sm, m, ctx).sub ? noteText(v.mach_note) || undefined : undefined,
        alert: ueAlert, link: ueOk ? { href: '#analysis', text: ueDo } : undefined });
      if (typeof v.freq_hz === 'number') out.push({ label: `${what} frequency${ms}`, value: fmt(v.freq_hz, 4), unit: 'Hz' });
      // further flutter crossings of the sweep (another branch going unstable above the first): named, not hidden
      const cxs = unJson(sm[`flutter_${m}_crossings`]);
      const more = what === 'flutter' && Array.isArray(cxs) ? cxs.filter((r) => r && r.kind === 'flutter' && r.type !== 'weak'
        && typeof r.velocity === 'number' && r.velocity > v.velocity * 1.0005).sort((a, b) => a.velocity - b.velocity) : [];
      if (more.length) out.push({ label: `further flutter crossings${ms}`, long: true,
        value: more.slice(0, 3).map((r) => `${fmt(r.velocity, 4)} m/s${typeof r.freq_hz === 'number' ? ` (${fmt(r.freq_hz, 3)} Hz)` : ''}`).join(', ')
          + (more.length > 3 ? `, ${more.length - 3} more` : ''),
        sub: 'other branches that go unstable at higher speed; all crossings are listed on the Flutter page' });
      // a divergence found on a table that ends below the modes' k: the flutter search above it is not a result (V34)
      const ex = ctx.extrap && ctx.extrap[m];
      if (ex && what !== 'flutter') out.push({ label: `flutter${ms}`, long: true, warn: true, value: 'not determined',
        sub: `the GAF table ends at k = ${fmt(ex.k, 3)}${ex.need ? ` but the modes need k up to ${fmt(ex.need, 3)}` : ''}: extrapolated aerodynamics` });
      return;
    }
    // no crossing found, but a branch is already unstable where it enters the GAF table: not "no flutter"
    if (ueOk) {
      out.push({ label: `flutter${ms}`, long: true, hl: true, warn: true, value: ueUnk ? `not determined from ${fmt(ue.entry_velocity, 4)} m/s` : `unstable at ${fmt(ue.entry_velocity, 4)} m/s, onset below`,
        sub: ueUnk ? `${cap1s(ueWho)} is unstable just beyond the GAF table and its root did not converge where it enters the table, so the speed range is not proven free of flutter`
          : `${cap1s(ueWho)} is already unstable where it enters the GAF table (k = ${fmt(ue.entry_k, 3)}); below that speed it runs on extrapolated aerodynamics, so the onset is not found`,
        link: { href: '#analysis', text: ueDo }, alert: ueAlert });
      return;
    }
    if (sm[`flutter_${m}_converged`] === false || v.converged === false) {
      out.push({ label: `flutter${ms}`, value: 'inconclusive', unit: 'roots did not converge', hl: true, warn: true,
        link: { href: '#analysis', text: 'check the sweep in Conditions' },
        alert: { text: `Flutter · ${lab}: some roots did not converge, so a missing crossing does not prove the wing stable.`, act: 'Edit sweep', fix: { key: 'velocities' }, hint: 'Refine the speed sweep (velocities) and re-run.' } });
      return;
    }
    const vm = ctx.vmax && ctx.vmax[m];
    // V34: no crossing found on extrapolated aerodynamics is not "no flutter" (the warning takes the headline's place)
    const ex = ctx.extrap && ctx.extrap[m];
    if (ex) {
      out.push({ label: `flutter${ms}`, long: true, hl: true, warn: true, value: 'not determined',
        sub: `the GAF table ends at k = ${fmt(ex.k, 3)}${ex.need ? ` but the modes need k up to ${fmt(ex.need, 3)}` : ''}: the roots run on extrapolated aerodynamics`,
        link: { href: '#analysis', text: 'raise kmax / nk and run again' } });
      return;
    }
    out.push({ label: `flutter${ms}`, long: true, hl: true,
      value: Number.isFinite(vm) ? `No flutter up to V_max = ${fmt(vm, 4)} m/s` : 'No flutter in the velocity sweep',
      link: { href: '#analysis', text: 'extend the velocity sweep' } });
  };
  for (const [k, v] of critEntries(sm).sort((a, b) => Number(b[0] === 'flutter_whirl_coupled') - Number(a[0] === 'flutter_whirl_coupled')))
    one(k.replace(/^flutter_/, '').replace(/_critical$/, ''), v);
  for (const [m, p] of Object.entries(ctx.derived || {})) if (!seen.has(m)) one(m, p || { velocity: null });
  if (ctx.flutterRun && !out.length) one(ctx.method || 'flutter', { velocity: null });
  return out;
}

// ---------------------------------------------------------------- generators
/** Store ejection (B75): one tile per released store (time, mass, node, weight) and the lowest elastic mode before
 *  and after the releases; the structural-modes tile then says it holds the modes after the last release. */
const storeTiles = (sm) => {
  const st = sm.stores && typeof sm.stores === 'object' && !Array.isArray(sm.stores) ? sm.stores : null;
  const fr = (sm.store_release || {}).frequencies_hz;
  if (!st) return modesCompact(sm);
  const out = Object.entries(st).filter(([, d]) => d && typeof d === 'object').map(([n, d]) => ({
    label: `store "${n}" released at`, value: typeof d.t_release === 'number' ? fmt(d.t_release, 4) : '—', unit: 's',
    sub: [typeof d.mass === 'number' ? `${fmt(d.mass, 4)} kg` : '', d.node != null ? `at node ${d.node}` : '',
      typeof d.released_weight === 'number' ? `weight ${fmt(d.released_weight, 4)} N` : ''].filter(Boolean).join(' · ') }));
  const el1 = (a) => (Array.isArray(a) ? a.filter((x) => Number.isFinite(x) && x > 0.01)[0] : undefined);
  const keys = fr && typeof fr === 'object' ? Object.keys(fr).filter((k) => /^after_\d+$/.test(k)).sort((a, b) => Number(a.slice(6)) - Number(b.slice(6))) : [];
  const f0 = fr ? el1(fr.initial) : undefined, f1 = keys.length ? el1(fr[keys[keys.length - 1]]) : undefined;
  if (f0 !== undefined && f1 !== undefined) out.push({ label: 'lowest elastic mode, with stores → after release', value: `${fmt(f0, 4)} → ${fmt(f1, 4)}`, unit: 'Hz' });
  const m = modesCompact(sm);
  if (m.length && keys.length) m[0] = { ...m[0], label: `${m[0].label} · after release` };
  return [...out, ...m];
};
const modesCompact = (sm) => {
  const f = sm.frequencies_hz;
  if (!Array.isArray(f) || !f.length) return [];
  const g = f.filter(Number.isFinite);                     // nan / inf entries arrive as null
  if (!g.length) return [{ label: `structural modes (${f.length})`, value: 'not available' }];
  return [{ label: `structural modes (${f.length})`, value: g.length > 1 ? `${fmt(Math.min(...g), 4)} – ${fmt(Math.max(...g), 4)}` : fmt(g[0], 4), unit: 'Hz' }];
};
const modesAll = (sm) => {
  const f = Array.isArray(sm.frequencies_hz) ? sm.frequencies_hz : [];
  // V16: the tiles pick the mode drawn in the Summary view (the selected look follows the mode shown)
  const out = f.slice(0, 6).map((x, i) => ({ label: `mode ${i + 1}`, value: fmt(x, 4), unit: 'Hz', hl: i === 0, pickMode: i }));
  if (f.length > 6) out.push({ label: `+${f.length - 6} more modes`, value: fmt(f[f.length - 1], 4), unit: 'Hz (last) · all in Modes 3D' });
  return out;
};
/** "(0.3, 0, 1)" of a {x, y, z} dict or [x, y, z] list (root_loads_ref, station_ref.<name>). */
const pt3 = (p) => {
  const v = unJson(p);
  const a = Array.isArray(v) ? v : v && typeof v === 'object' ? [v.x, v.y, v.z] : typeof v === 'string' ? v.split(/[\s,]+/).filter(Boolean).map(Number) : null;
  return a && a.length === 3 && a.every((x) => typeof x === 'number' && Number.isFinite(x)) ? `(${a.map((x) => fmt(x, 3)).join(', ')})` : '';
};
const noteText = (v) => (typeof v === 'string' && v && v !== 'none' ? v : '');
// ---------------------------------------------------------------- load groups (Q35 / Q39 / Q46 / Q52 / Q63 / Q65)
// Loads are shown in named groups, each headed by where it is cut and about which point the moments are taken: one
// group per monitor station (station keys, peak.* / peak_loads.* / design_increment.*) and the automatic wing root
// cut (root_loads), a second, smaller group when stations exist. The definition is the solver's sentence behind "?".
/** Monitor-station points {name: [x, y, z]} (station_ref). */
const stationRefs = (sm) => {
  const v = unJson(sm.station_ref);
  if (!v || typeof v !== 'object' || Array.isArray(v)) return {};
  const out = {};
  for (const [n, p] of Object.entries(v)) {
    const q = unJson(p);
    const a = Array.isArray(q) ? q.map(Number) : typeof q === 'string' ? q.split(/[\s,]+/).filter(Boolean).map(Number) : q && typeof q === 'object' ? [q.x, q.y, q.z] : null;
    if (a && a.length === 3 && a.every(Number.isFinite)) out[n] = a;
  }
  return out;
};
const nSurfaces = (sm) => (sm.geometry && typeof sm.geometry === 'object' && !Array.isArray(sm.geometry) ? Object.keys(sm.geometry).length : 0);
/** Heading of the loads of monitor station `st`. */
export function stationGroup(sm, st, ctx = {}) {
  // station_ref of the summary; runs that do not write it (transient, ASE response): the station line of the case
  const p = stationRefs(sm)[st] || (ctx.stationRef || {})[st];
  // Q55: transient runs answer about the trimmed steady state: the loads are increments to it, said on the group
  const inc = loadsBasis(sm) || (/all outputs are increments/i.test(String(sm.assumptions || '')) ? 'increments to the trimmed steady state (before the event)' : '');
  // V21: what the station loads hold, in the heading (it was only at the end of the long note behind "?")
  const sn = noteText(sm.station_loads_note);
  const what = /box forces plus the nodal inertia/i.test(sn) ? 'net: aero + inertia' : /aerodynamic[^;.]*only|aerodynamic box forces(?! plus)/i.test(sn) ? 'aerodynamic only' : '';
  // U55: surfaces in the station's free body with no structural nodes (loads_net method_agreement): force
  // summation counts their air load, mode displacement / acceleration cannot (loads_net.surfaces_without_structure)
  const ln = sm.loads_net && typeof sm.loads_net === 'object' ? sm.loads_net : {};
  const nsx = [ln.method_agreement, ...Object.values(ln).map((x) => x && typeof x === 'object' ? x.method_agreement : null)]
    .map((a) => a && a.surfaces_without_structure && a.surfaces_without_structure[st]).find((x) => x);
  const nsl = nsx ? (Array.isArray(nsx) ? nsx : String(nsx).replace(/^\[|\]$/g, '').split(',')).map((x) => String(x).trim()).filter(Boolean) : [];
  const nsTxt = nsl.length ? `includes ${nsl.join(', ')}, which has no structural nodes: force summation counts its air load, MDM / MAM cannot` : '';
  // a wing spline that also uses grids on the other side of the cut (loads_net.spline_across_cut): why FSM and MDM differ
  const acr = [ln.method_agreement, ...Object.values(ln).map((x) => x && typeof x === 'object' ? x.method_agreement : null)]
    .map((a) => a && a.spline_across_cut && a.spline_across_cut[st]).find((x) => x);
  const acTxt = acr ? `the spline puts part of this air load on node ${(Array.isArray(acr.nodes) ? acr.nodes : [acr.nodes]).join(', ')} across the cut: FSM counts it, MDM / MAM do not` : '';
  return { id: `st:${st}`, title: /^span\d+$/.test(st) ? spanCut(st.slice(4)) : `Station “${st}”`,
    where: [p ? `cut at y = ${fmt(p[1], 4)} m · moments about the station point (${p.map((x) => fmt(x, 3)).join(', ')}) m` : '', what, nsTxt, acTxt, inc].filter(Boolean).join(' · '),
    help: [noteText(sm.station_loads_note), noteText(sm.loads_basis_note)].filter(Boolean).join(' ') };
}
/** E1 / V25: what the station and root loads are (summary.loads_basis; "increment" = not totals), for the group
 *  headings of the loads, the Time charts and the span-load plot. '' when the run does not say. */
export function loadsBasis(sm) {
  const b = typeof sm.loads_basis === 'string' ? sm.loads_basis.trim() : '';
  if (!b) return '';
  if (b !== 'increment') return `loads: ${b}`;
  const n = String(noteText(sm.loads_basis_note) || '');
  const from = /from the initial 1 g trimmed/i.test(n) ? ' from the 1 g trim' : /undeflected restrained/i.test(n) ? ' from the undeflected wing'
    : /1 g level-flight/i.test(n) ? ' to 1 g flight' : /trimmed\s+steady state/i.test(n) ? ' to the state at t = 0' : '';
  return `loads are increments${from}, not totals`;
}
/** Heading of the automatic root cut (root_loads); minor = shown smaller, after the station groups. */
export function rootGroup(sm, { minor = false, extra = '' } = {}) {
  const s = typeof sm.root_loads_surfaces === 'string' ? sm.root_loads_surfaces.trim() : '';
  const r = sm.root_loads_closed || sm.root_loads || {};
  const ref = pt3(sm.root_loads_ref);
  // what the cut holds, said in the heading: box forces (+ the inertia of the grids beyond the cut), not the grid loads
  const rn = noteText(sm.root_loads_note);
  const what = /box forces plus the (nodal )?inertia/i.test(rn) ? 'air load of the boxes + inertia of the grids beyond the cut' : /aerodynamic box forces only/i.test(rn) ? 'air load of the boxes only' : '';
  return { id: 'root', minor, title: nSurfaces(sm) > 1 && s ? `Wing root cut · ${s} only` : 'Wing root cut',
    where: [typeof r.y === 'number' ? `cut at y = ${fmt(r.y, 4)} m` : '', ref ? `moments about the local quarter chord ${ref} m` : '', what, extra, loadsBasis(sm)].filter(Boolean).join(' · '),
    help: [noteText(sm.root_loads_note), noteText(sm.loads_basis_note)].filter(Boolean).join(' ') };
}
/** A signed peak: the solver writes max |value| (peak.*); the sign is read from the time history of the run when it
 *  holds the same extreme (ctx.signed: name -> signed extreme). Otherwise the magnitude, said so. */
export function signedPeak(ctx, n, mag) {
  const s = ctx && ctx.signed ? ctx.signed[n] : undefined;
  if (typeof mag !== 'number') return { v: s, signed: typeof s === 'number' };
  if (typeof s === 'number' && Math.abs(Math.abs(s) - Math.abs(mag)) <= 2e-3 * Math.abs(mag) + 1e-12) return { v: s, signed: true };
  return { v: Math.abs(mag), signed: false };
}
export const LOAD_RE = /^([^.:]+)\.(F[xyz]|M[xyz])(?:\.(fsm|mdm|mam|aero))?$/;
/** Tiles of the monitor-station loads in `src` ({"root.Fz.fsm": value}), one group per station; several load methods:
 *  the first one (the others are in the table "Station loads by method"). kind 'peak' (signed peak) or 'design'
 *  (± design increment). ctx.critical = the critical output (highlighted), ctx.criticalH = {name: H}. */
function stationLoadTiles(sm, src, ctx = {}, { kind = 'peak', units = {} } = {}) {
  if (!src || typeof src !== 'object' || Array.isArray(src)) return [];
  const by = {};
  for (const [n, v] of Object.entries(src)) {
    const m = String(n).match(LOAD_RE);
    if (!m || typeof v !== 'number') continue;
    (by[m[1]] = by[m[1]] || []).push({ n, c: m[2], meth: m[3] || '', v });
  }
  const out = [];
  for (const [st, list] of Object.entries(by)) {
    const meth = list[0].meth;
    const one = list.filter((x) => x.meth === meth);
    const big = Math.max(...one.map((x) => Math.abs(x.v)));
    const g = stationGroup(sm, st, ctx);
    for (const x of one) {
      if (!(Math.abs(x.v) > 1e-6 * big)) continue;       // round-off component (a planar fin's Fz)
      const crit = ctx.critical === x.n;
      const H = ctx.criticalH ? ctx.criticalH[x.n] : undefined;
      const u = unitOf(x.n, units) || (x.c[0] === 'F' ? 'N' : 'N m');
      if (kind === 'design') {
        out.push({ label: `${COMP[x.c]}, design increment`, value: `± ${fmt(Math.abs(x.v), 5)}`, unit: u, group: g, title: x.n,
          sub: [LOAD_METHOD[meth] || '', '1σ (Ā × U_σ)'].filter(Boolean).join(' · ') });
        continue;
      }
      const p = signedPeak(ctx, x.n, x.v);
      // Q47: the other methods' peaks of the same component as a difference in |peak| (the full table is lower down)
      const oth = list.filter((o) => o.c === x.c && o.meth !== meth && x.v !== 0).map((o) => {
        const pc = 100 * (Math.abs(o.v) - Math.abs(x.v)) / Math.abs(x.v);
        return `${o.meth === 'aero' ? 'air load alone' : String(o.meth).toUpperCase()} ${Math.abs(pc) < 0.05 ? '±0' : `${pc > 0 ? '+' : '−'}${fmt(Math.abs(pc), 2)}`} %`;
      });
      out.push({ label: `${COMP[x.c]}, ${p.signed ? 'peak' : 'peak |value|'}`, value: fmt(p.v, 5), unit: u, group: g, title: x.n, hl: crit,
        sub: [crit ? 'critical output' : '', typeof H === 'number' && typeof ctx.H0 === 'number' && H !== ctx.H0 ? `at H = ${fmt(H, 4)} m` : '',
          oth.length ? `${String(meth).toUpperCase()}; ${oth.join(', ')}` : list.length > one.length ? LOAD_METHOD[meth] || '' : ''].filter(Boolean).join(' · '),
        ...(oth.length ? { subTitle: `${LOAD_METHOD[meth] || meth}; the other methods' peak magnitude relative to it (table "Station loads by method" below)` } : {}) });
    }
  }
  return out;
}
/** root_loads tiles (one loop) in the root-cut group. other = the same cut of the other loop (ASE GLA: open loop next
 *  to the closed loop), named with its reduction. */
const loadTiles = (r, sm, { group, loop = '', other = null } = {}) => {
  if (!r || typeof r !== 'object') return [];
  const out = [];
  for (const c of ['Fz', 'Mx', 'My']) {
    const u = c[0] === 'F' ? 'N' : 'N m';
    const mx = r[`${c}_max`], mn = r[`${c}_min`];
    // a symmetric envelope (continuous turbulence: ± the design value) is one number
    const sym = typeof mn === 'number' && Math.abs(mx + mn) <= 1e-6 * Math.abs(mx);
    const tile = typeof mx === 'number' ? { label: `${COMP[c]}${loop}${sym ? ' ±' : ', max / min'}`, value: sym ? `± ${fmt(mx, 4)}` : `${fmt(mx, 4)} / ${fmt(mn, 4)}`, unit: u }
      : typeof r[c] === 'number' ? { label: `${COMP[c]}${loop}`, value: fmt(r[c], 5), unit: u } : null;
    if (!tile) continue;
    if (other && typeof mx === 'number' && typeof other[`${c}_max`] === 'number') {
      const pk = (d) => Math.max(Math.abs(d[`${c}_max`]), Math.abs(d[`${c}_min`] ?? 0));
      const o = pk(other);
      if (o) tile.sub = `open loop ${fmt(other[`${c}_max`], 4)} / ${fmt(other[`${c}_min`], 4)} · peak ${pk(r) <= o ? '−' : '+'}${fmt(Math.abs(100 * (1 - pk(r) / o)), 3)} % closed vs open`;
      tile.long = true;
    }
    tile.group = group;
    out.push(tile);
  }
  return out;
};
/** Station groups present in the summary (peak.*, peak_loads.*, design_increment.*, response.peak.*). */
const hasStations = (sm) => [sm.peak, sm.peak_loads, sm.design_increment, getPath(sm, 'response.peak')]
  .some((d) => d && typeof d === 'object' && Object.keys(d).some((n) => LOAD_RE.test(n)));
const rootLoads = (sm) => {
  const minor = hasStations(sm) || !!(sm.gla && sm.gla.critical_output);
  // ASE GLA: root_loads is an alias of root_loads_closed (root_loads_alias): the closed loop with the open loop beside it
  if (sm.root_loads_closed && typeof sm.root_loads_closed === 'object') {
    return loadTiles(sm.root_loads_closed, sm, { group: rootGroup(sm, { minor, extra: 'max / min over time and all gust gradients' }), loop: ' · closed loop', other: sm.root_loads_open });
  }
  return loadTiles(sm.root_loads, sm, { group: rootGroup(sm, { minor }) });
};
/** Static trim: the loads of each monitor station (summary.loads, box sums of the trim) and, with loads_output, the same
 *  station from the nodal load set (loads_net.stations, grid loads). The grid loads are the headline: they are the loads
 *  of the load set file and of the stresses; the box sum stands on the tile when it differs. */
export function trimStationTiles(sm) {
  const L = sm.loads && typeof sm.loads === 'object' && !Array.isArray(sm.loads) ? sm.loads : {};
  const ln = netOn(sm) ? sm.loads_net : {};
  const net = ln.stations && typeof ln.stations === 'object' ? ln.stations : {};
  const by = {};
  for (const [n, v] of Object.entries(L)) {
    const m = String(n).match(LOAD_RE);
    if (m && !m[3] && isNum(v)) (by[m[1]] = by[m[1]] || []).push([m[2], v]);
  }
  // a station of the load set only (trim / loads: the held wing has no station loads of its own)
  for (const [st, n] of Object.entries(net)) {
    if (!by[st] && n && typeof n === 'object') by[st] = ['Fz', 'Mx', 'My'].filter((c) => isNum(n[c])).map((c) => [c, null]);
  }
  const out = [];
  const ln0 = noteText(sm.loads_note);
  const boxWhat = /box forces plus the inertia/i.test(ln0) ? 'air load of the boxes + inertia of the grids beyond the cut' : /box forces only/i.test(ln0) ? 'air load of the boxes only (no mass)' : '';
  const file = ln.load_set_file || 'the load set';
  for (const [st, list] of Object.entries(by)) {
    const g0 = stationGroup(sm, st);
    const p = stationRefs(sm)[st];
    const where0 = p ? `cut at y = ${fmt(p[1], 4)} m · moments about the station point (${p.map((x) => fmt(x, 3)).join(', ')}) m` : '';
    const n = net[st] && typeof net[st] === 'object' ? net[st] : null;
    const big = Math.max(...list.map(([, v]) => Math.abs(v || 0)), ...(n ? list.map(([c]) => Math.abs(n[c] || 0)) : []));
    if (n) {
      const g = { id: `net:${st}`, title: `Station “${st}” · load carried by the structure`,
        where: [where0, `air load on the grids (spline transpose) + their inertia: the loads of ${file} and of the stresses`].filter(Boolean).join(' · '),
        help: [noteText(ln.stations_note), g0.help].filter(Boolean).join(' ') };
      for (const [c, vb] of list) {
        const v = n[c];
        if (!isNum(v) || !(Math.abs(v) > 1e-6 * big || Math.abs(vb || 0) > 1e-6 * big)) continue;
        const differ = isNum(vb) && Math.abs(v - vb) > 5e-3 * Math.max(Math.abs(v), Math.abs(vb), 1e-6 * big);
        out.push({ label: COMP[c], value: fmt(v, 5), unit: c[0] === 'F' ? 'N' : 'N m', group: g, title: `loads_net.stations.${st}.${c}`,
          sub: differ ? `box sum ${fmt(vb, 5)} (trim equations)` : '',
          subTitle: differ ? `The trim's own station load (${st}.${c} in results.txt, used by trim_constraints / trim_load_weights) sums the air load of the boxes beyond the cut. The spline puts part of that air load on grids on or before the cut, so the structure does not carry it through the cut: the grid value here is what the load set and the stresses hold.` : '' });
      }
      continue;
    }
    const g = { id: `st:${st}`, title: `Station “${st}”`, where: [where0, boxWhat].filter(Boolean).join(' · '), help: g0.help || ln0 };
    for (const [c, v] of list) {
      if (!(Math.abs(v) > 1e-6 * big)) continue;
      out.push({ label: COMP[c], value: fmt(v, 5), unit: c[0] === 'F' ? 'N' : 'N m', group: g, title: `${st}.${c}` });
    }
  }
  return out;
}
/** The wing root cut of a static trim: folded under the station groups when there are any. */
const trimRootLoads = (sm) => loadTiles(sm.root_loads, sm, { group: rootGroup(sm, { minor: trimStationTiles(sm).length > 0 }) });
/** Signed peaks of the monitor stations (peak.* or peak_loads.*), then the root cut. */
/** ASE gust load alleviation: the critical gust gradient, the monitor station of the control law at that gradient
 *  (closed loop, the open loop and the reduction beside it), then the wing root cut envelope over all gradients. */
function glaTiles(sm, ctx = {}) {
  const g = sm.gla && typeof sm.gla === 'object' ? sm.gla : {};
  const rows0 = unJson(g.rows);
  const rows = Array.isArray(rows0) ? rows0 : [];
  const out = [];
  const Hc = g.critical_H;
  const o = typeof g.critical_output === 'string' ? g.critical_output.match(LOAD_RE) : null;
  const st = o ? o[1] : 'root';
  if (typeof Hc === 'number') {
    out.push({ label: 'critical gust gradient H', value: fmt(Hc, 4), unit: 'm', hl: true, help: noteText(g.critical_note),
      sub: [o ? `largest closed-loop ${COMP[o[2]]} at station “${st}”` : '', typeof g.Uds === 'number' ? `U_ds = ${fmt(g.Uds, 3)} m/s` : '',
        typeof g.V === 'number' ? `V = ${fmt(g.V, 4)} m/s` : ''].filter(Boolean).join(' · ') });
  }
  const r = rows.find((x) => x.H === Hc);
  if (r) {
    const g0 = stationGroup(sm, st, ctx);
    const grp = { ...g0, help: noteText(sm.gla_note) || g0.help, where: [g0.where, `gust gradient H = ${fmt(Hc, 4)} m`].filter(Boolean).join(' · ') };
    for (const c of ['Mx', 'Fz']) {
      // the built-in plant writes "Mx_closed"; a general plant one column per station, component and method: "root.Mx.fsm:closed"
      const base = `${st}.${c}${o && o[3] ? `.${o[3]}` : ''}`, gen = typeof r[`${c}_closed`] !== 'number';
      const col = (k) => r[gen ? `${base}:${k}` : `${c}_${k}`], hist = gen ? base : `${st} ${c} [${c[0] === 'F' ? 'N' : 'N m'}]`;
      const cl = col('closed'), op = col('open');
      if (typeof cl !== 'number') continue;
      const u = c[0] === 'F' ? 'N' : 'N m';
      const pc = signedPeak(ctx, `${hist}:closed loop`, cl), po = signedPeak(ctx, `${hist}:open loop`, op);
      // the solver's reduction where it writes one (Mx_reduction), the same rounding as the table
      const red = typeof col('reduction') === 'number' ? col('reduction') : typeof op === 'number' && op ? 1 - Math.abs(cl) / Math.abs(op) : null;
      out.push({ label: `${COMP[c]}, ${pc.signed ? 'peak' : 'peak |value|'} · closed loop`, value: fmt(pc.v, 5), unit: u, group: grp, long: true,
        sub: [typeof op === 'number' ? `open loop ${fmt(po.v, 5)}` : '', red !== null ? `peak ${red >= 0 ? '−' : '+'}${fmt(Math.abs(100 * red), 3)} % closed vs open` : ''].filter(Boolean).join(' · ') + limitedWords(col('limited'), sm) });
    }
  }
  return [...out, ...rootLoads(sm)];
}
const stationLoads = (key) => (sm, ctx = {}) => [...stationLoadTiles(sm, sm[key], { ...ctx, critical: sm.critical_output, criticalH: sm.critical_H,
  H0: getPath(sm, ['critical_H', sm.critical_output]) }, { units: ctx.units }), ...rootLoads(sm)];
// same limit as the run log (flaap RFA_FIT_WARN): above it the time-domain results use a poor fit of the GAF table
const RFA_WARN = 0.05;
const cap1s = (s) => (s ? s.charAt(0).toUpperCase() + s.slice(1) : s);
const rfa = (sm, ctx = {}) => {
  if (typeof sm.rfa_fit_error !== 'number') return [];
  // U96 / U57: the solver's verdict (rfa_fit_ok: global error and worst element within their limits) and its refit
  // suggestion (rfa_fit_suggestion.nlag with the error the refit predicts) when the run wrote them
  const lim = typeof sm.rfa_fit_limit === 'number' ? sm.rfa_fit_limit : RFA_WARN;
  const ok = unJson(sm.rfa_fit_ok);
  const bad = typeof ok === 'boolean' ? !ok : sm.rfa_fit_error > lim;
  const rk = unJson(sm.rfa_fit_range_k), sug = sm.rfa_fit_suggestion && typeof sm.rfa_fit_suggestion === 'object' ? sm.rfa_fit_suggestion : null;
  const warnings = Array.isArray(unJson(sm.warnings)) ? unJson(sm.warnings) : [sm.warnings];
  const solverMsg = warnings.find((w) => typeof w === 'string' && /rational-function fit of the aerodynamics is poor/i.test(w));
  const n0 = ctx.rfa?.nlag;
  // a growing root above the table comes from the fit: its own message, and never "more lag terms"
  const art = sm.rfa_artefact_root && typeof sm.rfa_artefact_root === 'object' ? sm.rfa_artefact_root : null;
  if (art) {
    const msg = warnings.find((w) => typeof w === 'string' && /rational-function fit has a growing root/i.test(w));
    return [{ label: 'RFA fit error', value: fmt(sm.rfa_fit_error, 3), warn: true, unit: 'growing root above the table',
      sub: `root at ${fmt(Number(art.freq_hz), 4)} Hz, k = ${fmt(Number(art.k), 3)}, V = ${fmt(Number(art.V), 4)} m/s`,
      help: 'The state-space model of the aerodynamics (rational-function fit of Q(k)) has an unstable root at a reduced frequency the GAF table does not cover. It belongs to the fit, not to the aircraft.',
      alert: { text: msg ? cap1s(String(msg).replace(/^(?:config:\s*)?[A-Z]+-[A-Z]+-\d+:\s*/, '')) : 'The rational-function fit has a growing root above the table: time responses grow because of it.',
        ...(sug && Number.isFinite(Number(sug.nlag))
          ? { act: `Lag terms ${sug.nlag}`, fix: { key: 'nlag', value: String(sug.nlag) },
            hint: `${Number.isFinite(n0) ? `${n0} lag terms → ` : 'Lag terms '}${sug.nlag}: no such root, fit error ${fmt(Number(sug.predicted_fit_error), 3)}.` }
          : { act: 'Max reduced frequency', fix: { key: 'kmax' }, hint: 'No smaller lag count removes the root: change the max reduced frequency of the GAF table.' }) } }];
  }
  if (bad && (sug || solverMsg)) {
    return [{ label: 'RFA fit error', value: fmt(sm.rfa_fit_error, 3), warn: true, unit: sm.rfa_fit_error > lim ? `above ${lim}` : 'worst element above its limit',
      // U57: for a free-flying aircraft the solver refits and says how far the short period moves with a converged fit
      sub: [Array.isArray(rk) && rk.length === 2 ? `over k = ${fmt(rk[0], 3)} … ${fmt(rk[1], 3)}` : '',
        typeof sm.short_period_fit_change === 'number' ? `short period moves ${fmt(100 * sm.short_period_fit_change, 2)} % with a converged fit` : ''].filter(Boolean).join(' · '),
      help: `Rational-function (Roger) fit of the GAF table Q(k) that the p method and the time-domain routes use: ‖Q_fit − Q‖ / ‖Q‖ (Frobenius norm over the tabulated k). Limit ${lim}.`,
      alert: { text: solverMsg ? cap1s(String(solverMsg).replace(/^(?:config:\s*)?[A-Z]+-[A-Z]+-\d+:\s*/, '')) : `The rational-function fit of the aerodynamics is poor (error ${fmt(sm.rfa_fit_error, 3)}, limit ${lim}).`,
        ...(sug && Number.isFinite(Number(sug.nlag))
          ? { act: `Lag terms ${sug.nlag}`, fix: { key: 'nlag', value: String(sug.nlag) },
            hint: `${Number.isFinite(n0) ? `${n0} lag terms → ` : 'Lag terms '}${sug.nlag}: the refit predicts an error of ${fmt(Number(sug.predicted_fit_error), 3)}${unJson(sug.meets_limit) === false ? ', still above the limit' : ''}.` }
          : { act: 'More lag terms', fix: { key: 'nlag' }, hint: 'No lag count the solver tried meets the limit: more lag terms or a lower max reduced frequency may help.' }) } }];
  }
  return [{ label: 'RFA fit error', value: fmt(sm.rfa_fit_error, 3), warn: bad, unit: bad ? (sm.rfa_fit_error > lim ? `above ${lim}` : 'worst element above its limit') : 'relative',
    help: `Rational-function (Roger) fit of the GAF table Q(k) that the p method and the time-domain routes use: ‖Q_fit − Q‖ / ‖Q‖ (Frobenius norm over all tabulated k, flaap/aero/rfa.py). 0.02 = a 2 % misfit; above ${RFA_WARN} the fit is poor.`,
    alert: bad ? { text: sm.rfa_fit_error > lim ? `RFA fit error ${fmt(sm.rfa_fit_error, 3)} is above ${lim}: the time-domain results use a poor fit of the GAF table, so check them against the PK flutter speed.`
      : warnings.find((w) => typeof w === 'string' && /^RFA: element/.test(w))      // the solver's own sentence: one row, not two
        || `The RFA fit is good as a whole (error ${fmt(sm.rfa_fit_error, 3)}), but one element of the GAF table is fitted poorly (relative error ${fmt(sm.rfa_fit_error_element, 3)}): check that coupling against the PK method.`,
      // Q51: the action proposes a number (twice the lag terms the run used, at most 12), not the field alone
      ...(() => { const n = ctx.rfa?.nlag, nv = Number.isFinite(n) ? Math.min(12, Math.max(n + 2, 2 * n)) : null;
        return { act: 'More lag terms', fix: nv && nv > n ? { key: 'nlag', value: String(nv) } : { key: 'nlag' },
          hint: `${nv && nv > n ? `${n} lag terms → ${nv}. ` : ''}More lag terms or a smaller max reduced frequency of the GAF table lower the fit error; re-run and check it here.` }; })() } : null }];
};
/** V9: '' when speed v lies within the analysed speeds sw = [lo, hi] (or nothing is known), else the words for its row. */
export const beyondSweep = (v, sw) => (Array.isArray(sw) && typeof v === 'number' && Number.isFinite(v) && (v > sw[1] * 1.001 || v < sw[0] * 0.999)
  ? `beyond the speeds analysed (${fmt(v / (v > sw[1] ? sw[1] : sw[0]), 3)} × the ${v > sw[1] ? 'highest' : 'lowest'})` : '');
export const sweepNote = (sw) => `The run analysed ${fmt(sw[0], 4)} … ${fmt(sw[1], 4)} m/s. The K method solves at reduced frequencies and maps each to a speed, so it ` +
  'also finds crossings far beyond them: those are extrapolations of the model (Mach, structure, air), not design points.';
/** One definition of the crossing-table columns, for the Summary and the Flutter view (B07); only the columns shown
 *  (has: 'type', 'direction', 'dg_dV') are explained. */
const KIND_WORDS = { flutter: 'flutter (an oscillating root, f > 0, goes unstable)', divergence: 'divergence (static, f = 0)',
  'hump-recovery': 'hump-recovery (the damping falls back below zero after a hump)',
  'weak-crossing': 'weak-crossing (on a branch whose damping stays within ±0.005 of zero: for review, not critical)',
  'unstable-at-start': 'unstable-at-start (already unstable at the first speed)' };
const TYPE_WORDS = { hard: 'hard (stays unstable to the end of the sweep)', hump: 'hump (unstable, then recovers later in the sweep)',
  recovery: 'recovery (the damping falls back below zero)', static: 'static (divergence from det(K − q Q(0)) = 0)', aperiodic: 'aperiodic (a real root crossing zero)' };
/** V3: only the kinds and types present in the rows (recs) are explained; without rows every one is. */
const presentWords = (words, recs, k) => {
  const got = recs ? [...new Set(recs.map((r) => String(r[k] ?? '')).filter(Boolean))] : Object.keys(words);
  return got.map((x) => words[x] || x).join(', ');
};
export const crossingNote = (has = [], recs = null) => [`kind = ${presentWords(KIND_WORDS, recs, 'kind')}.`,
has.includes('type') ? `type = ${presentWords(TYPE_WORDS, recs, 'type')}.` : '',
has.includes('direction') ? 'direction up = the damping rises through zero.' : '',
'branch = root followed from the structural mode named (its name at the first speed; the shape at the crossing can be mostly another mode: see the mode participation).',
has.includes('dg_dV') ? 'dg/dV = slope of the damping at the crossing.' : ''].filter(Boolean).join(' ');
const asList = (v) => (Array.isArray(v) ? v : typeof v === 'string' ? v.split(/[\s,;]+/).filter(Boolean) : typeof v === 'number' ? [v] : []);
const stateSpaceTiles = (sm) => {
  const s = sm.statespace;
  if (!s || typeof s !== 'object') return [];
  const out = [], n = asList(s.states_closed), v = asList(s.velocities);
  if (n.length) out.push({ label: 'closed-loop states', value: [...new Set(n)].join(' / '), hl: true, title: 'order of the closed-loop A matrix written to ase_statespace.txt' });
  if (v.length) out.push({ label: 'speeds exported', value: String(v.length), unit: `(${v.map((x) => fmt(Number(x), 4)).join(', ')} m/s)`, long: true });
  if (Array.isArray(s.blocks) || typeof s.blocks === 'string') out.push({ label: 'matrix sets', value: String(asList(s.blocks).length), unit: 'open / closed per speed' });
  // where the matrices went: the reason for the run (Tables shows the file, Files has it raw)
  if (n.length || v.length) out.push({ label: 'matrices written to', value: 'ase_statespace.txt', unit: '+ .npz (numpy)', long: true,
    title: 'A, B, C, D per speed and loop state; open the Tables or Files view to read them' });
  return out;
};
const aseTurbulence = (sm, ctx = {}) => {      // design load (A-bar x U_sigma-based) open vs closed loop for the three largest outputs
  const tb = sm.turbulence;
  if (!tb || typeof tb !== 'object' || !tb.outputs) return [];
  const rows = Object.entries(tb.outputs).filter(([, o]) => o && typeof o.design_open === 'number' && typeof o.design_closed === 'number');
  const big = Math.max(...rows.map(([, o]) => Math.abs(o.design_open)), 0);
  const pick = rows.filter(([, o]) => Math.abs(o.design_open) > 1e-3 * big);
  const root = pick.filter(([n]) => /^root\./.test(n));
  const top = (root.length ? root : pick).slice(0, 3);
  const out = [];
  if (typeof tb.U_sigma === 'number') out.push({ label: 'turbulence intensity U_σ', value: fmt(tb.U_sigma, 4), unit: 'm/s' });
  // a monitor-station load goes in its station's group (Q35), named by its component there
  top.forEach(([n, o], i) => { const m = String(n).match(LOAD_RE); out.push({ label: `${m ? COMP[m[2]] : signalName(n).name !== n ? signalName(n).name : n}, design (Ā × U_σ)`,
    group: m ? stationGroup(sm, m[1], ctx) : undefined, value: fmt(o.design_closed, 5), hl: i === 0, sub: signalName(n).method,
    unit: `${unitOf(n, ctx.units)} closed · open ${fmt(o.design_open, 5)}${isNum(o.reduction) ? ` · ${o.reduction >= 0 ? '−' : '+'}${fmt(Math.abs(100 * o.reduction), 3)} %` : ''}`,
    title: 'design load = A-bar x design factor; reduction = 1 - closed / open (negative: the loop increases the load)', long: true }); });
  return out;
};
/** Margins of a run with named loop cuts (summary.margins.cuts.<cut>.*, margins over the speed): per cut the
 *  closed-loop verdict and the margins at margins.V, then the speed from which the required margins are lost. */
/** A loop frequency ω [rad/s] in Hz, the unit of the Bode and σ plots (Q59 / Q64). */
const hzOfW = (w) => `${fmt(w / (2 * Math.PI), 4)} Hz`;
function aseCutMargins(sm) {
  const cuts = getPath(sm, 'margins.cuts');
  const out = [];
  const V = getPath(sm, 'margins.V');
  if (cuts && typeof cuts === 'object') {
    const names = Object.keys(cuts), one = names.length === 1;
    for (const c of names) {
      const at = one ? '' : ` · ${c}`, k = `margins.cuts.${c}`;
      out.push(...entryTiles(t(`closed loop stable${at}`, `${k}.closed_loop_stable`, typeof V === 'number' ? `at V = ${fmt(V, 4)} m/s, loop broken at ${c}` : `loop broken at ${c}`,
        { hl: true, long: true, warn: (v) => v === false, alert: unstableLoop }), sm),
      ...entryTiles(t(`gain margin, upper${at}`, `${k}.gm_upper_db`, (q) => (typeof getPath(q, `${k}.w_gm`) === 'number' ? `dB at ${hzOfW(getPath(q, `${k}.w_gm`))}` : 'dB'),
        { none: 'none (no upper limit)', help: 'How far the loop gain may rise before the closed loop goes unstable. none: raising the gain never destabilizes this loop.' }), sm),
      ...entryTiles(t(`gain margin, lower${at}`, `${k}.gm_lower_db`, 'dB', { none: 'none (no lower limit)', help: 'How far the loop gain may drop (negative dB) before the closed loop goes unstable.' }), sm),
      ...entryTiles(t(`phase margin${at}`, `${k}.pm_deg`, (q) => (typeof getPath(q, `${k}.w_pm`) === 'number' ? `deg at ${hzOfW(getPath(q, `${k}.w_pm`))}` : 'deg'),
        { none: 'none (|L| stays below 0 dB)', help: 'Phase distance from ±180° where |L| = 1 (0 dB). none: the loop gain never reaches 0 dB, so there is no gain crossover.' }), sm));
    }
  }
  const vl = getPath(sm, 'V_margin_lost'), gm = getPath(sm, 'required_gm_db'), pm = getPath(sm, 'required_pm_deg');
  const vg = getPath(sm, 'V_gm_lost'), vp = getPath(sm, 'V_pm_lost');
  if (typeof vl === 'number') {
    // V28: V_*_lost is the FIRST speed (interpolated) where a margin drops below the requirement; a margin that comes
    // back above it at a higher speed of the margins_vs_V rows is said, so "lost from" is not read as "for good"
    const mv = sm.margins_vs_V && typeof sm.margins_vs_V === 'object' ? Object.values(sm.margins_vs_V).find(Array.isArray) : null;
    const back = (key, req, vLost) => {
      if (!mv || typeof req !== 'number' || typeof vLost !== 'number') return '';
      const rows = mv.filter((r) => typeof r.velocity === 'number' && r.velocity > vLost);
      const ok = rows.find((r) => typeof r[key] === 'number' && Number.isFinite(r[key]) && r[key] >= req);
      return ok ? `, above it again at ${fmt(ok.velocity, 4)} m/s` : '';
    };
    out.push({ label: 'required margins first lost at', value: fmt(vl, 4), unit: 'm/s', hl: true, long: true,
      sub: [typeof gm === 'number' ? `GM < ${fmt(gm, 3)} dB first at ${typeof vg === 'number' ? `${fmt(vg, 4)} m/s${back('gm_upper_db', gm, vg)}` : '—'}` : '',
        typeof pm === 'number' ? `PM < ${fmt(pm, 3)}° first at ${typeof vp === 'number' ? `${fmt(vp, 4)} m/s${back('pm_deg', pm, vp)}` : '—'}` : ''].filter(Boolean).join(' · '),
      title: 'The lowest speed of the sweep (interpolated) at which a margin falls below its required value; it can come back above at higher speeds. The table "Loop margins over the speed" lists every speed.' });
  } else if (vl === null && (typeof gm === 'number' || typeof pm === 'number')) {
    out.push({ label: 'required margins lost from', value: 'kept over the speeds swept', long: true });
  }
  return out;
}
const unstableLoop = (v) => (v === false ? { text: 'The closed loop is unstable at this speed: the control law destabilises the aircraft, so its responses and margins are not usable.',
  act: 'Edit control law', fix: { step: 'analysis' }, hint: 'Change the feedback gains or the sensors and re-run.' } : null);
const aseMimo = (sm) => {
  const m = sm.mimo_margins;
  if (!m || typeof m !== 'object') return [];
  const num = (k) => (typeof m[k] === 'number' ? m[k] : null);
  const out = [{ label: 'closed loop stable', value: valText(m.closed_loop_stable), unit: typeof m.V === 'number' ? `at V = ${fmt(m.V, 4)} m/s` : '', hl: true, warn: m.closed_loop_stable === false, alert: unstableLoop(m.closed_loop_stable) }];
  if (num('sigma_min_I_plus_L') !== null) out.push({ label: 'σ_min(I + L)', value: fmt(m.sigma_min_I_plus_L, 4), unit: num('w_sigma_min') !== null ? `at ${hzOfW(m.w_sigma_min)}` : '',
    title: 'smallest singular value of the return difference over frequency; the multiloop disk margin follows from it' });
  if (num('gm_lower_db') !== null && num('gm_upper_db') !== null) out.push({ label: 'multiloop gain margin', value: `${fmt(m.gm_lower_db, 3)} / +${fmt(m.gm_upper_db, 3)}`, unit: 'dB (lower / upper)' });
  if (num('pm_deg') !== null) out.push({ label: 'multiloop phase margin', value: fmt(m.pm_deg, 4), unit: 'deg' });
  const sig = asList(m.signals);
  if (sig.length) out.push({ label: 'loops (actuator commands)', value: String(sig.length), unit: sig.join(', '), long: true });
  return out;
};
const aseResponse = (sm, ctx = {}) => {
  const r = sm.response;
  if (!r || typeof r !== 'object') return [];
  const out = [{ label: 'closed loop stable', value: valText(r.closed_loop_stable), hl: true, warn: r.closed_loop_stable === false, alert: unstableLoop(r.closed_loop_stable) }];
  const pk = r.peak && typeof r.peak === 'object' ? r.peak : {};
  // B65: an actuator's signal is its deflection (rad, SI), a sensor's is named as the sensor it is (Q65: a load
  // sensor says which station load and method it reads, with that unit); the controller's own output
  // (response.signal, e.g. flap_cmd) is not repeated beside the actuator
  const listOf = (v) => (Array.isArray(v) ? v : String(v || '').replace(/^\[|\]$/g, '').split(',')).map((x) => String(x).trim()).filter(Boolean);
  const acts = listOf(sm.actuators), sens = listOf(sm.sensors);
  const sdef = ctx.sensors || {};
  for (const n of Object.keys(pk).filter((x) => !LOAD_RE.test(x) && x !== r.signal).slice(0, 3)) {
    const p = signedPeak(ctx, n, pk[n]);
    const au = (ctx.units || {})[n];
    if (acts.includes(n) && au && !/^rad/.test(au)) out.push({ label: `${n} ${au === 'N m' ? 'moment' : 'force'}, peak`, value: fmt(p.v, 5), unit: au, sub: 'force effector', title: n });
    else if (acts.includes(n)) out.push({ label: `${n} deflection, peak`, value: fmt(p.v, 5), unit: 'rad', sub: `actuator · ${fmt(p.v * 180 / Math.PI, 4)} deg`, title: n });
    else if (sens.includes(n)) {
      const d = sdef[n] || {};
      const c = d.comp ? `${d.comp[0].toUpperCase()}${d.comp.slice(1).toLowerCase()}` : '';
      const isLoad = d.kind === 'load' && COMP[c];
      out.push({ label: `sensor “${n}”, peak`, value: fmt(p.v, 5), unit: isLoad ? (c[0] === 'F' ? 'N' : 'N m') : unitOf(n, ctx.units), title: n,
        sub: isLoad ? `reads ${COMP[c]} at station “${d.station || 'root'}”${d.method ? ` by ${LOAD_METHOD[d.method] || d.method}` : ''}` : 'feedback signal, in the unit of its sensor definition' });
    } else out.push({ label: `${signalName(n).name}, peak`, value: fmt(p.v, 5), unit: unitOf(n, ctx.units), title: n });
  }
  if (typeof r.input === 'string') out.push({ label: 'command input', value: `${r.input}${r.signal ? ` at ${r.signal}` : ''}`, long: true,
    unit: ctx.input ? `peak ${fmt(ctx.input.peak, 4)}${ctx.input.t1 > 0 ? ` · ${fmt(ctx.input.t0, 3)} to ${fmt(ctx.input.t1, 3)} s` : ''}` : '' });
  return [...out, ...stationLoadTiles(sm, pk, ctx, { units: ctx.units }), ...rootLoads(sm)];
};
const aseFreq = (sm) => {      // flutter speed of the open and the closed loop by the frequency-domain (PK) crossing, with the state-space check
  const f = sm.flutter_freq;
  if (!f || typeof f !== 'object') return [];
  const out = [];
  const o = f.V_f_open, c = f.V_f_closed;
  const start = (lp) => unJson(f[`V_f_${lp}_at_start`]) === true;   // unstable at the first speed: an upper bound
  const tile = (lp, x) => ({ label: `flutter speed · ${lp} loop`, value: start(lp) ? `≤ ${fmt(x, 5)}` : fmt(x, 5), unit: 'm/s', hl: true,
    ...(start(lp) ? { warn: true, sub: 'unstable from the lowest speed of the sweep: the onset lies below it', help: noteText(f[`V_f_${lp}_note`]) } : {}) });
  if (typeof o === 'number') out.push(tile('open', o));
  if (typeof c === 'number') out.push(tile('closed', c));
  if (typeof o === 'number' && typeof c === 'number' && !start('open') && !start('closed')) out.push({ label: 'flutter speed change, closed / open − 1', value: `${c >= o ? '+' : ''}${fmt(100 * (c / o - 1), 3)}`, unit: '%' });
  if (typeof f.f_open_hz === 'number') out.push({ label: 'flutter frequency · open loop', value: fmt(f.f_open_hz, 4), unit: 'Hz' });
  if (typeof f.f_closed_hz === 'number') out.push({ label: 'flutter frequency · closed loop', value: fmt(f.f_closed_hz, 4), unit: 'Hz' });
  const mo = sm.flutter_freq_open && sm.flutter_freq_open.name;
  if (mo) out.push({ label: 'critical branch (open loop)', value: branchLabel(mo) });
  return out;
};
/** Gust: the critical gust gradient H (the gradient of the largest peak of the critical output, named in words), and the
 *  critical output's peak when it is not a station load (the station loads are in their groups, the critical one
 *  highlighted). */
const gustCritical = (sm, ctx = {}) => {
  const o = sm.critical_output;
  if (!o) return [];
  const out = [];
  const pk = getPath(sm, ['peak', o]), H = getPath(sm, ['critical_H', o]);
  const s = signalName(o);
  const m = String(o).match(LOAD_RE);
  const cut = m && /^span\d+$/.test(m[1]);                          // the automatic root cut: its loads have their own tiles
  const what = cut ? `${COMP[m[2]]} at the wing root cut` : m ? `${COMP[m[2]]} at station “${m[1]}”` : s.name !== o ? s.name : o;
  if (typeof H === 'number' && String(sm.gust_shape || '').toLowerCase() !== 'sharp') {
    // Q38: a critical H at the end of the swept range is the range limit, not a maximum: said, with whether the peak
    // still rises there and whether that end is the limit of the 25.341 gradient range (30 / 350 ft, flaap/gust.py)
    let edge = '', warn = false, help = '';
    const env = ctx.hEnv;
    const xs = env ? env.x.map(Number) : [];
    if (xs.length > 1 && xs.every(Number.isFinite)) {
      const lo = Math.min(...xs), hi = Math.max(...xs), tol = 1e-6 * Math.max(Math.abs(hi), 1);
      const atHi = Math.abs(H - hi) <= tol, atLo = !atHi && Math.abs(H - lo) <= tol;
      if (atHi || atLo) {
        const y = (env.curves || {})[o];
        const pts = xs.map((x, i) => [x, Array.isArray(y) && typeof y[i] === 'number' ? Math.abs(y[i]) : null]).sort((a, b) => a[0] - b[0]);
        const [a, b] = atHi ? [pts[pts.length - 2], pts[pts.length - 1]] : [pts[1], pts[0]];
        const rising = a[1] !== null && b[1] !== null && b[1] > a[1];
        const reg = atHi ? Math.abs(hi - 106.68) <= 1 : Math.abs(lo - 9.144) <= 1;
        edge = `${atHi ? 'upper' : 'lower'} end of the H range ${fmt(lo, 3)}–${fmt(hi, 4)} m`;
        help = `The largest peak is at the ${atHi ? 'upper' : 'lower'} end of the swept gust gradients${rising ? ', and the peak still grows towards that end' : ''}. `
          + (reg ? `That end is the ${atHi ? '350 ft' : '30 ft'} limit of the gradient range of CS/FAR 25.341(a), so it is the design value of the requirement.`
            : rising ? 'A wider H range may give a larger peak: widen the range to find the maximum.' : 'It is the largest value in the range swept.');
        warn = rising && !reg;
      }
    }
    out.push({ label: 'critical gust gradient H', value: fmt(H, 4), unit: 'm', hl: !warn, warn, sub: [`largest ${what}`, edge].filter(Boolean).join(' · '), ...(help ? { help } : {}) });
  }
  if (!m) {
    if (typeof pk === 'number') { const p = signedPeak(ctx, o, pk); out.push({ label: `${s.name !== o ? s.name : o}, peak (critical output)`, value: fmt(p.v, 5), unit: unitOf(o, ctx.units), hl: true, sub: s.method, title: o }); }
    else out.push({ label: 'critical output', value: what });
  }
  return out;
};
/** Load factor increments of a free aircraft in gusts: the extremes over all gradients (discrete), or the design value
 *  Ā × U_σ (turbulence). */
const gustFactors = (sm) => [['dnz', 'n_z', 'load factor'], ['dny', 'n_y', 'side load factor']].flatMap(([k, s, w]) => {
  const hi = sm[`${k}_max`], lo = sm[`${k}_min`], d = getPath(sm, ['design_increment', k]);
  const help = 'Acceleration of the centre of gravity / g, added to the load factor of the flight before the gust (1 in level flight).';
  if (typeof hi === 'number' && typeof lo === 'number') {
    if (Math.max(Math.abs(hi), Math.abs(lo)) < 1e-4) return [];
    const H = getPath(sm, ['critical_H', k]);
    return [{ label: `${w} increment Δ${s}, max / min`, value: `${fmt(hi, 4)} / ${fmt(lo, 4)}`, unit: 'g', hl: true, help,
      sub: typeof H === 'number' ? `largest at H = ${fmt(H, 4)} m` : '' }];
  }
  return typeof d === 'number' && Math.abs(d) >= 1e-4 ? [{ label: `${w} increment Δ${s}, design value`, value: `±${fmt(d, 4)}`, unit: 'g', hl: true, help, sub: 'Ā × U_σ' }] : [];
});
/** CS-25 continuous-turbulence design increments A_bar x U_sigma of the monitor stations (1σ values, not peaks of the
 *  time trace), in the station groups; the root cut after them. */
const designIncrement = (sm, ctx = {}) => {
  const tiles = stationLoadTiles(sm, sm.design_increment, ctx, { kind: 'design', units: ctx.units });
  const help = [noteText(sm.design_increment_note), noteText(sm.A_bar_note)].filter(Boolean).join(' ');
  for (const t of tiles) if (help) t.help = help;
  return [...tiles, ...rootLoads(sm)];
};
/** Which way a positive deflection goes: written by the run (a deck control follows its hinge axis). */
const positiveWay = (sm, n, before = '') => [before, (sm.control_positive || {})[n] ? `+ = ${sm.control_positive[n]}` : ''].filter(Boolean).join(', ');
const trimControl = (sm) => {
  const c = sm.controls_deg;
  if (!c || typeof c !== 'object') return [];
  return Object.entries(c).filter(([, v]) => typeof v === 'number')
    .map(([n, v]) => ({ label: `${n} deflection${n === sm.trim_control ? ' (trim)' : ''}`, value: fmt(v, 4), unit: 'deg', hl: n === sm.trim_control,
      sub: positiveWay(sm, n) }));
};
/** The flight condition the trim is for (B46): speed, density and q = ½ρV². */
const trimCondition = (sm) => {
  const V = sm.velocity, rho = sm.density;
  if (typeof V !== 'number') return [];
  const q = typeof sm.q === 'number' ? sm.q : typeof rho === 'number' ? 0.5 * rho * V * V : null;
  return [{ label: 'flight condition', value: `V ${fmt(V, 4)} m/s`, long: true,
    unit: [typeof q === 'number' ? `q ${fmt(q, 4)} Pa` : '', typeof rho === 'number' ? `ρ ${fmt(rho, 4)} kg/m³` : ''].filter(Boolean).join(' · ') }];
};
const peakLoads = stationLoads('peak_loads');
/** Open / closed-loop instability speeds of flutter suppression: what kind of root goes unstable (V_f_<loop>_kind:
 *  flutter / divergence) and the criterion (V_f_criterion: any state-matrix root, by bisection) behind "?". */
// V27: one classifier for every ASE route: the kind of the first unstable root from V_f_<loop>_kind, flutter_<loop>.kind
// or flutter_mode_<loop>.kind; a route that does not write it (margins) gets the neutral "instability speed", never "flutter"
const aseVf = (sm) => ['open', 'closed'].map((lp) => {
  const v = sm[`V_f_${lp}`], kind = aseKind(sm, lp);
  if (v === undefined) return null;
  // a loop that is already unstable at the first speed of the sweep: that speed is an upper bound of the onset
  if (typeof v === 'number' && (unJson(sm[`V_f_${lp}_at_start`]) === true || kind === 'unstable-at-start')) {
    return { label: `instability speed · ${lp} loop`, value: `≤ ${fmt(v, 5)}`, unit: 'm/s', hl: true, warn: true,
      sub: 'unstable from the lowest speed of the sweep: the onset lies below it', help: [noteText(sm[`V_f_${lp}_note`]), noteText(sm.V_f_criterion)].filter(Boolean).join(' ') };
  }
  const what = kind === 'divergence' ? 'real root (divergence, 0 Hz)' : kind === 'flutter' ? 'oscillatory root (flutter)' : kind;
  return { label: `instability speed · ${lp} loop`, value: typeof v === 'number' ? fmt(v, 5) : 'none in range', unit: typeof v === 'number' ? 'm/s' : '', hl: true,
    sub: typeof v !== 'number' ? '' : [kind ? `first unstable root: ${what}` : 'first root to become unstable (flutter or divergence)',
      aseMach(sm[`flutter_${lp}`])].filter(Boolean).join(' · '),
    subTitle: aseMach(sm[`flutter_${lp}`]) ? noteText(sm[`flutter_${lp}`].mach_note) || undefined : undefined,
    warn: aseMach(sm[`flutter_${lp}`]) ? true : undefined,
    help: noteText(sm.V_f_criterion) };
}).filter(Boolean);
/** The same speeds beside other results (margins, turbulence, GLA): named by the kind of the first unstable root
 *  (Q62: a closed-loop divergence is a "divergence speed"), not highlighted there. */
// U61: the instability speed of a sweep whose aerodynamics are at another Mach is not a matched point
const aseMach = (fl) => (fl && typeof fl === 'object' && unJson(fl.mach_matched) === false && typeof fl.flight_mach === 'number'
  ? `not a matched point: flight M ${fmt(fl.flight_mach, 3)}${typeof fl.aero_mach === 'number' ? `, aerodynamics at M ${fmt(fl.aero_mach, 3)}` : ''}` : '');
const aseVfSide = (sm) => aseVf(sm).map((x) => ({ ...x, hl: false, value: x.value === 'none in range' ? 'no instability in range' : x.value }));
const aseKind = (sm, lp) => (typeof sm[`V_f_${lp}_kind`] === 'string' ? sm[`V_f_${lp}_kind`] : '')
  || (sm[`flutter_${lp}`] && typeof sm[`flutter_${lp}`].kind === 'string' ? sm[`flutter_${lp}`].kind : '')
  || (sm[`flutter_mode_${lp}`] && typeof sm[`flutter_mode_${lp}`].kind === 'string' ? sm[`flutter_mode_${lp}`].kind : '');
/** Closed / open speed change: "flutter" only when both loops go unstable by flutter (a controller can turn the
 *  first instability into divergence: then it is the instability speed that changes). */
const aseIncrease = (sm) => {
  if (typeof sm.increase !== 'number') return [];
  const ko = aseKind(sm, 'open') || 'instability', kc = aseKind(sm, 'closed') || 'instability';
  // P40: a divergence speed quoted against a flutter speed is not a flutter-suppression gain: name the closed-loop
  // flutter crossing too (the solver's crossing table of the sweep), or say that the sweep found none
  const cr = Array.isArray(sm.flutter_closed_crossings) ? sm.flutter_closed_crossings : null;
  const cf = cr ? cr.find((x) => x && x.kind === 'flutter' && typeof x.velocity === 'number') : null;
  const fl = ko === 'flutter' && kc !== 'flutter' && cr ? (cf ? `closed-loop flutter at ${fmt(cf.velocity, 4)} m/s` : 'no closed-loop flutter in the sweep') : '';
  return [{ label: `${ko === kc ? ko : 'instability'} speed change, closed / open − 1`, value: `${sm.increase >= 0 ? '+' : ''}${fmt(100 * sm.increase, 3)}`, unit: '%',
    sub: ko === kc ? '' : [`open loop: ${ko} · closed loop: ${kc}`, fl].filter(Boolean).join('; '),
    ...(fl ? { help: `The change compares the first instability of each loop: open-loop ${ko} with closed-loop ${kc}. ${cf ? `The closed loop flutters at ${fmt(cf.velocity, 4)} m/s` : 'The closed-loop speed sweep crosses no flutter root'} (closed-loop crossing table of the run).` } : {}) }];
};
/** Frequency of the first unstable root per loop; a divergence root is static (0 Hz), so it has no frequency tile. */
const aseFreqs = (sm) => ['open', 'closed'].map((lp) => {
  const f = getPath(sm, [`flutter_${lp}`, 'freq_hz']), kind = aseKind(sm, lp) || 'flutter';
  if (typeof f !== 'number' || kind === 'divergence') return null;
  // unstable from the first speed: the frequency of the root that is unstable there (0 Hz: a real root)
  if (kind === 'unstable-at-start') return f > 0 ? { label: `frequency of the unstable root · ${lp} loop`, value: fmt(f, 4), unit: 'Hz', sub: 'at the first speed of the sweep' } : null;
  return { label: `${kind} frequency · ${lp} loop`, value: fmt(f, 4), unit: 'Hz' };
}).filter(Boolean);
const transientPeaks = (sm, ctx = {}) => {
  const pk = sm.peak, tp = sm.peak_time || {};
  if (!pk || typeof pk !== 'object') return [];
  const names = Object.keys(pk).filter((n) => !LOAD_RE.test(n) && !/^(eta|F):/.test(n));
  const rank = (n) => (/^disp:/.test(n) ? 0 : /^acc:/.test(n) ? 1 : 2);
  const pick = names.sort((a, b) => rank(a) - rank(b)).slice(0, 2);
  const at = (n) => (typeof tp[n] === 'number' ? ` at t = ${fmt(tp[n], 3)} s` : '');
  const loads = stationLoadTiles(sm, pk, ctx, { units: ctx.units });
  for (const t of loads) if (at(t.title)) t.unit = `${t.unit}${at(t.title)}`;
  return [...pick.map((n, i) => { const s = signalName(n); const p = signedPeak(ctx, n, pk[n]);
    return { label: s.name !== n ? `${s.name}, ${p.signed ? 'peak' : 'peak |value|'}` : `peak |${n}|`, value: fmt(p.v, 5),
      unit: `${unitOf(n, ctx.units)}${at(n)}`, hl: i === 0, sub: s.method, title: n }; }), ...loads, ...rootLoads(sm)];
};
/** Has the response decayed by the end of the time window (response_decayed, max_real_root, max_real_root_mode /
 *  _note; ASE GLA also _open)? Still growing = the peaks are the window's, not design values: a warning tile and an
 *  alert, shown on every time result (gust, maneuver, transient, ASE). */
// state-vector names of the solver ("etad:mode 2") in words (Q42)
const stateWords = (t) => String(t || '').replace(/\betadd:mode (\d+)/g, 'mode $1 acceleration').replace(/\betad:mode (\d+)/g, 'mode $1 velocity')
  .replace(/\beta:mode (\d+)/g, 'mode $1 displacement')
  .replace(/\betadd:(\w+)/g, '$1 acceleration').replace(/\betad:(\w+)/g, '$1 velocity').replace(/\beta:(\w+)/g, '$1 displacement');
const stability = (sm, ctx = {}) => {
  const out = [];
  for (const [sfx, loop] of [['', ''], ['_open', ' · open loop']]) {
    const d = sm[`response_decayed${sfx}`], r = sm[`max_real_root${sfx}`];
    // three classes (response_growth): none = nothing to show, slow = one quiet tile with the solver's note, growing =
    // warning tile + alert; runs written before the key: response_decayed false = growing
    const g = typeof sm[`response_growth${sfx}`] === 'string' ? sm[`response_growth${sfx}`] : d === false ? 'growing' : 'none';
    const mode = stateWords(noteText(sm[`max_real_root_mode${sfx}`]));
    if (g === 'none') {
      // Q41: a checked, decaying response gets one quiet tile, so "checked and fine" differs from "not checked"
      const f0 = sfx ? null : sm.response_growth_factor;
      // V20: under a stationary random input (continuous turbulence) the history does not decay; the tile is the
      // stability of the system, not a decay of the shown record
      const random = sm.gust_psd !== undefined || sm.turbulence_band_rad_s !== undefined;
      if (d === true && !sfx && random) {
        out.push({ label: 'stability', value: 'every root damped', sub: typeof r === 'number' ? `largest real part ${fmt(r, 3)} 1/s` : '',
          help: [noteText(sm.max_real_root_note), mode ? `least damped: ${mode}` : ''].filter(Boolean).join('\n\n') });
        continue;
      }
      if (d === true && !sfx) out.push({ label: 'response at the end of the window', value: 'decays', unit: typeof f0 === 'number' ? `× ${fmt(f0, 2)} over the record` : '',
        sub: typeof r === 'number' ? `every root damped (largest real part ${fmt(r, 3)} 1/s)` : '', help: [noteText(sm.response_growth_note), noteText(sm.max_real_root_note)].filter(Boolean).join('\n\n') });
      continue;
    }
    const rr = typeof r === 'number' ? `${r > 0 ? '+' : ''}${fmt(r, 3)} 1/s` : '';
    const fac = sfx ? null : sm.response_growth_factor;
    const help = [noteText(sm[`response_growth_note${sfx}`]), noteText(sm[`max_real_root_note${sfx}`])].filter(Boolean).join('\n\n');
    if (g === 'slow') {
      out.push({ label: `response${loop}: slow growth`, value: typeof fac === 'number' ? `× ${fmt(fac, 4)}` : 'slow', long: true,
        unit: `over the record${rr ? ` · root ${rr}` : ''}`, sub: mode ? `${mode} · peaks not affected` : 'peaks not affected', help });
      continue;
    }
    const lp = sfx ? 'open-loop ' : '';
    // U86: the growth factor is a property of the state matrix, not measured on an output. When no output of the
    // critical record peaks at its end (response_growth_observed false) the peaks are not end-of-window values; the
    // tile names the root's origin (response_growth_root: lag states of the fit or a structural mode)
    const gr = !sfx && sm.response_growth_root && typeof sm.response_growth_root === 'object' ? sm.response_growth_root : null;
    const origin = gr && typeof gr.origin === 'string' ? gr.origin : '';
    if (!sfx && unJson(sm.response_growth_observed) === false) {
      const obsNote = noteText(sm.response_growth_observed_note);
      out.push({ label: 'stability at this flight point', value: 'growing root', warn: true, hl: true, long: true,
        unit: [rr ? `root ${rr}` : '', typeof gr?.frequency_hz === 'number' ? `${fmt(gr.frequency_hz, 3)} Hz` : ''].filter(Boolean).join(' · '),
        sub: ['the outputs do not show it: no peak at the end of the record', origin].filter(Boolean).join(' · '),
        help: [obsNote ? `${cap1s(obsNote)}.` : '', noteText(sm.response_growth_basis), help].filter(Boolean).join('\n\n'),
        alert: { text: `The system has a growing root at this flight point (real part ${rr}${origin ? `, ${origin}` : ''}), but no output of the critical record peaks at its end, so the peaks are not end-of-window values. A model unstable at this flight point is still not a design basis.`,
          details: [mode ? `Largest root: ${mode}.` : '', noteText(sm.peak_at_end_rule) ? `${cap1s(noteText(sm.peak_at_end_rule))}.` : ''].filter(Boolean).join('\n\n') || undefined,
          act: 'Edit speed', fix: { key: 'velocity' }, hint: 'A growing root means the speed is above a flutter / divergence speed of the model (or the aerodynamic fit is poor): lower the speed or improve the fit and re-run.' } });
      continue;
    }
    // the open loop of a GLA run grows: its peaks are the window's, so the open / closed comparison understates the open loop
    const why = sfx ? 'the open-loop peaks are the values at the end of the window, so the comparison with the closed loop understates the open loop'
      : 'the peaks are the values at the end of the window, not design values';
    out.push({ label: `response at the end of the window${loop}`, value: 'still growing', warn: true, hl: true, long: true,
      unit: [typeof fac === 'number' ? `× ${fmt(fac, 3)} over the record` : '', rr ? `root ${rr}` : ''].filter(Boolean).join(' · '), sub: mode, help,
      // Q42: a growing oscillatory root is flutter at this speed: said in those words
      alert: { text: `The ${lp}response is still growing at the end of the time window (largest root real part ${rr}${mode ? `, ${mode}` : ''}): ${why}.`
        + (/oscillatory root/.test(mode) && !sfx ? ' A growing oscillatory root means the airframe is above its flutter speed at this case: a flutter analysis finds that speed.' : ''),
        ...(sfx ? {} : { act: 'Edit speed', fix: { key: 'velocity' }, hint: 'A growing elastic root means the speed is above the flutter speed: lower the speed and re-run.' }) } });
  }
  return out;
};
/** ASE with force effectors: the same share for the force of each effector. */
const effectorCompleteness = (sm) => Object.entries(sm.effector_static_completeness || {}).filter(([, v]) => typeof v === 'number')
  .map(([n, v]) => ({ label: `static completeness · effector "${n}"`, value: fmt(v, 4), warn: v < 0.9,
    alert: v < 0.9 ? { text: `The retained modes hold only ${fmt(100 * v, 3)} % of the static deflection under the force of ${n}: its effect is under-predicted.`, act: 'Use more modes', fix: { key: 'nmodes' }, hint: 'Raise the number of modes and run again.' } : null,
    help: 'Fraction of the static deflection energy under the force of this effector that the retained modes hold (1 = complete).' }));
const completeness = (sm) => Object.entries(sm.static_completeness || {}).filter(([, v]) => typeof v === 'number')
  .map(([n, v]) => ({ label: `static completeness · load "${n}"`, value: fmt(v, 4), warn: v < 0.9,
    alert: v < 0.9 ? { text: `The retained modes reproduce only ${fmt(100 * v, 3)} % of the static deflection under "${n}": the deflection near this load and the MDM station loads are too small.`, act: 'Use more modes', fix: { key: 'nmodes' }, hint: 'Raise the number of modes and run again.' } : null,
    help: 'Fraction of the static FE deflection energy under this load that the retained modes reproduce (1 = complete; below 0.9 the deflection near the load and the MDM station loads are too small; the FSM loads depend on it less).' }));
/** Peak deflection (or force) of each commanded control, when several move or commandN rows drive them. */
const controlPeaks = (sm) => {
  const p = Object.entries(sm.peak_controls_deg || {}).filter(([, v]) => typeof v === 'number');
  return p.map(([n, v]) => ({ label: `peak deflection · ${n}`, value: fmt(v, 4), unit: 'deg' }));
};
/** Bank, yaw, sideslip and rates of a run that moves the aircraft sideways (peak, with the value at the end). */
const LATERAL = [['bank angle', 'bank_deg', 'deg', 'Positive: right wing up.'], ['roll rate', 'roll_rate_deg_s', 'deg/s', 'Positive: right wing going up.'],
  ['yaw angle', 'yaw_deg', 'deg', 'Positive: nose to the left.'], ['yaw rate', 'yaw_rate_deg_s', 'deg/s', 'Positive: nose going to the left.'],
  ['sideslip angle', 'beta_deg', 'deg', 'Positive: wind from the right.'], ['side load factor ny', 'ny', 'g', 'Positive: to the right.']];
const lateralTiles = (sm) => LATERAL.flatMap(([w, k, unit, help]) => {
  const v = sm[`peak_${k}`], end = (sm.final || {})[k];
  return typeof v === 'number' ? [{ label: `peak ${w}`, value: fmt(v, 4), unit, help, sub: typeof end === 'number' ? `${fmt(end, 3)} at the end` : '' }] : [];
});
const bifurcation = (sm) => {
  const b = sm.bifurcation;
  if (!b || typeof b !== 'object') return [];
  const num = typeof b.first_lco_up === 'number';
  const atFirst = num && b.first_lco_is_first_speed === true;
  // an LCO already at the first swept speed is the start of the sweep, not the onset: the onset lies below it
  const out = [{ label: atFirst ? 'first LCO (sweep up) · onset not found' : 'first LCO (sweep up)',
    value: num ? (atFirst ? `≤ ${fmt(b.first_lco_up, 4)}` : fmt(b.first_lco_up, 4)) : 'none in range',
    unit: num ? 'm/s' : '', hl: true, warn: atFirst, help: noteText(b.first_lco_up_note),
    sub: atFirst ? 'LCO already at the first swept speed: the onset lies below it' : '',
    alert: atFirst ? { text: `There is an LCO already at ${fmt(b.first_lco_up, 4)} m/s, the first swept speed, so the LCO onset speed is below the swept range and is not known. The amplitudes in the range are usable.`, act: 'Edit speeds', fix: { key: 'velocities' }, hint: 'Start the speed sweep lower (velocities) and re-run.' } : null }];
  const up = Array.isArray(b.kinds_up) ? b.kinds_up : [];
  const dn = Array.isArray(b.kinds_down) ? b.kinds_down : [];
  const grow = up.filter((k) => k === 'growing').length;
  const lco = up.filter((k) => k === 'lco').length;
  if (up.length) out.push({ label: 'speeds swept', value: String(up.length), unit: 'each way (up and down)' });
  if (lco) out.push({ label: 'speeds with a stable LCO', value: `${lco} of ${up.length}`, unit: 'sweep up' });
  const spd = (v) => (Array.isArray(v) ? v : typeof v === 'number' ? [v] : []).map((q) => fmt(q, 3)).join(', ');
  const dvU = spd(b.diverged_up), dvD = spd(b.diverged_down);
  if (grow) out.push({ label: 'growing (diverged) speeds, sweep up', value: dvU || `${grow} of ${up.length}`, unit: dvU ? 'm/s' : '', warn: true,
    sub: dvU ? `${grow} of ${up.length} speeds${dvD ? ` · sweep down: ${dvD === dvU ? 'the same' : `${dvD} m/s`}` : ''}` : '',
    alert: { text: `The amplitude grew without bound at ${grow} of ${up.length} speeds: no LCO limits the motion there (above the linear flutter speed), so those speeds have no LCO amplitude.`, act: 'Edit speeds', fix: { key: 'velocities' }, hint: 'Limit the speed range to below the linear flutter speed and re-run.' } });
  if (up.length && dn.length === up.length) {
    const diff = up.filter((k, i) => k !== dn[i]).length;
    out.push({ label: 'hysteresis (up differs from down)', value: diff ? `${diff} speed${diff > 1 ? 's' : ''}` : 'none',
      title: 'number of speeds where the sweep up and the sweep down end in a different kind of response' });
  }
  return out;
};

// ---------------------------------------------------------------- flutter extras (flutter_ext route + Newton boundary)
/** Methods of the run in summary order, primary first (pk when present). */
export function flutterMethods(sm) {
  const ms = Object.keys(sm || {}).map((k) => (k.match(/^flutter_([a-z0-9]+)$/) || [])[1]).filter(Boolean);
  return ms.sort((a, b) => Number(b === 'pk') - Number(a === 'pk'));
}
const pathSweep = (sm) => sm.sweep === 'altitude' || sm.sweep === 'pairs';
/** EAS, the Newton boundary / matched point, the V_D margin, the most sensitive parameter and the critical branch
 *  of the primary method (the boundary table below the tiles has every method). */
/** "shape: 85 % mode 1 + 15 % mode 2" from a flutter_<m>_participation block (modes ≥ 5 % of the energy) */
function partWords(p) {
  if (!p || typeof p !== 'object') return '';
  const md = unJson(p.modes), fa = unJson(p.factor);
  if (!Array.isArray(md) || !Array.isArray(fa) || md.length !== fa.length) return '';
  const big = md.map((n, i) => [String(n), fa[i]]).filter(([, f]) => typeof f === 'number' && f >= 0.05).sort((a, b) => b[1] - a[1]);
  return big.length ? `shape at flutter: ${big.map(([n, f]) => `${Math.round(100 * f)} % ${n}`).join(' + ')}` : '';
}
// U19 / U61: aerodynamic Mach (GAF table) and flight Mach of the flutter point of method m, and whether they miss the
// 5 % compressibility rule (CFG-FLIGHT-003); flutterExtra puts the strip above, critTiles says it on the speed tile
function machPoint(sm, m, ctx = {}) {
  const v = sm[`flutter_${m}`] || {};
  const b = sm[`flutter_${m}_boundary`];
  const aeroM = typeof v.aero_mach === 'number' ? v.aero_mach : typeof b?.mach === 'number' ? b.mach : (ctx.cfg ? ctx.cfg.mach : null);
  let flightM = typeof v.flight_mach === 'number' ? v.flight_mach : typeof b?.mach_flight === 'number' ? b.mach_flight : null;
  const machNote = typeof v.mach_note === 'string' ? v.mach_note : '';
  if (flightM === null && !sm.atmosphere && ctx.cfg && typeof v.velocity === 'number') {
    const rho = typeof b?.density === 'number' ? b.density : (typeof sm.density === 'number' ? sm.density : ctx.cfg.density);
    const T = Number.isFinite(rho) && rho >= 0.37 && rho <= 1.3 ? 288.15 * Math.pow(rho / 1.225, 1 / 4.2559) : null;
    if (T) flightM = v.velocity / Math.sqrt(1.4 * 287.053 * T);
  }
  let off = false;
  if (aeroM !== null && aeroM !== undefined && flightM !== null && !pathSweep(sm)) {
    const beta = (x) => Math.sqrt(Math.abs(1 - x * x));
    off = ctx.model === 'uvlm' ? flightM >= 1 || Math.abs(1 / Math.max(beta(flightM), 1e-6) - 1) > 0.05
      : !machGap(flightM, aeroM).matched;
  }
  const sub = !off || (ctx.model !== 'uvlm' && ctx.cfg?.machKept) ? ''
    : `not a matched point: flight M ${fmt(flightM, 3)}, ${ctx.model === 'uvlm' ? 'incompressible aerodynamics' : `aerodynamics at M ${fmt(aeroM, 3)}`}`;
  return { aeroM, flightM, machNote, off, sub };
}
function flutterExtra(sm, ctx = {}) {
  const out = [];
  const m = flutterMethods(sm)[0];
  if (!m) return out;
  const lab = methodLabel(m);
  const ms = flutterMethods(sm).length > 1 ? ` · ${lab}` : '';   // one method: no suffix (the head names it)
  const v = sm[`flutter_${m}`] || {};
  const b = sm[`flutter_${m}_boundary`];
  if (typeof v.velocity === 'number' && typeof v.eas === 'number' && Math.abs(v.eas - v.velocity) > 1e-3 * v.velocity) {
    out.push({ label: `flutter speed EAS${ms}`, value: fmt(v.eas, 5), unit: 'm/s EAS', title: 'equivalent airspeed V √(ρ/ρ0) at the flutter crossing' });
  }
  if (v.name) {
    const pair = String(v.pair || '').split('+').filter(Boolean);
    // Q20: a second flutter speed of the run (UVLM state space beside PK) names its root by the mode it starts from
    const oth = Object.keys(sm).map((k) => (k.match(/^flutter_([a-z0-9_]+)$/) || [])[1])
      .filter((o) => o && o !== m && !/_unstable_entry$/.test(o) && sm[`flutter_${o}`] && typeof sm[`flutter_${o}`].mode === 'number' && !flutterMethods(sm).includes(o));
    const ms2 = ms || (oth.length ? ` · ${lab}` : '');
    out.push({ label: `critical branch${ms2}`, value: branchLabel(v.name), unit: pair.length > 1 ? `coupling ${pair.map(branchLabel).join(' + ')}` : '',
      // V10: the branch is named by the mode it starts from; the shape at the flutter point is said beside it
      // U28: another method's root at the same frequency is the same flutter, only traced from another starting mode
      sub: [partWords(sm[`flutter_${m}_participation`]), ...oth.map((o) => { const w = sm[`flutter_${o}`];
        const same = typeof w.freq_hz === 'number' && typeof v.freq_hz === 'number' && Math.abs(w.freq_hz - v.freq_hz) <= 0.15 * Math.max(w.freq_hz, v.freq_hz);
        return same && String(w.mode) !== String(v.mode) ? `${methodLabel(o)}: the same flutter (${fmt(w.freq_hz, 4)} vs ${fmt(v.freq_hz, 4)} Hz), its root traced from mode ${w.mode}`
          : `${methodLabel(o)}: root from mode ${w.mode}`; })].filter(Boolean).join(' · '),
      subTitle: 'The branch is named by the structural mode it starts from at the first speed. The share is each mode\'s part of the kinetic energy of the flutter motion (Tables: mode participation).',
      help: oth.length ? 'Each method follows its roots from the first speed on its own; where two roots exchange character on the way (see the Curves tab) the same flutter root carries the name of a different starting mode.' : undefined });
  }
  const nb = newtonTile(b, v.velocity, ms ? lab : '', pathSweep(sm), sm.sweep);
  if (nb) out.push(nb);
  // aerodynamic Mach (GAF table) against the flight Mach of the flutter point: the same 5 % compressibility rule as the
  // preflight (CFG-FLIGHT-003); the flight Mach is V_f / a(rho) with the ISA troposphere when the run does not state it
  // the solver's own statement (flight_mach / aero_mach / mach_note of summary.flutter_<m>) first
  const { aeroM, flightM, machNote } = machPoint(sm, m, ctx);
  if (aeroM !== null && aeroM !== undefined && flightM !== null && !pathSweep(sm)) {
    const beta = (x) => Math.sqrt(Math.abs(1 - x * x));
    if (ctx.model === 'uvlm' && (flightM >= 1 || Math.abs(1 / Math.max(beta(flightM), 1e-6) - 1) > 0.05)) {
      // the UVLM is incompressible and reads no mach key: "re-run at M" would change nothing, the way out is another method
      out.unshift({ strip: true, label: 'Compressibility not modelled',
        alert: { text: `Compressibility not modelled: the UVLM is incompressible (M = 0), the flutter point is at flight M = ${fmt(flightM, 3)}. The compressibility there changes the aerodynamics by more than 5 %, so this flutter speed is not reliable.`,
          act: 'Switch to DLM flutter', fix: { method: ['flutter', 'pk'], key: 'mach', value: flightM.toFixed(2) },
          hint: `Flutter by the DLM (PK) method at the Mach number ${flightM.toFixed(2)}, same speeds and structure.`, code: 'CFG-FLIGHT-003' } });
    } else if (ctx.model !== 'uvlm' && !machGap(flightM, aeroM).matched) {
      // the same statement as the Run page (labels.machStatement); a Mach kept on purpose (saved with the case) is a plain tile
      const st = machStatement({ aero: aeroM, lo: flightM, hi: flightM, crit: true, kept: !!ctx.cfg?.machKept });
      if (st.level === 'ok') out.push({ label: 'aerodynamic Mach', value: fmt(aeroM, 3), unit: `kept on purpose · flutter point at flight M ${flightM.toFixed(2)}`, title: `${st.text}. ${st.judge}` });
      // incompressible aerodynamics (M = 0, the Goland example): a notice of one sentence, the solver's reasoning behind
      // "details"; a compressible Mach that misses the flight Mach stays a warning
      else out.unshift({ strip: true, label: 'Mach of the aerodynamics',
        alert: { text: aeroM === 0 ? `${st.text}: not a matched point.` : `${st.text}. ${st.judge}`, info: aeroM === 0,
          details: [aeroM === 0 ? st.judge : '', machNote ? `${cap1s(machNote)}.` : ''].filter(Boolean).join('\n\n') || undefined,
          act: `Set M = ${flightM.toFixed(2)}`, fix: { key: 'mach', value: Number(flightM.toFixed(2)) }, hint: `Set the Mach number to the flight Mach ${flightM.toFixed(2)} and run again (repeat until they agree).`, code: 'CFG-FLIGHT-003',
          title: 'The GAF table is at the aerodynamic Mach, the flutter point at the flight Mach. Set the Mach number to the flight Mach (repeat until they agree), or sweep altitude for a matched point. On the Run page "Keep M" marks the Mach as chosen on purpose.' } });
    }
  }
  const mg = sm[`flutter_${m}_margin`];
  if (mg && typeof mg.margin === 'number') {
    const ok = mg.compliant !== false;
    out.push({ label: 'flutter margin V_f / V_D − 1 (EAS)', value: `${mg.margin >= 0 ? '+' : ''}${fmt(100 * mg.margin, 3)}`, hl: true, warn: !ok,
      unit: `% · required ${fmt(mg.required, 4)} m/s EAS · ${ok ? 'compliant' : 'NOT compliant'}`, title: String(mg.note || ''),
      alert: ok ? null : { text: `The flutter speed is below the required ${fmt(mg.required, 4)} m/s EAS (margin factor × V_D): the design does not meet the flutter margin.`, act: 'Edit structure', fix: { step: 'structure' }, hint: 'Change the structure (stiffness, mass balance) and re-run.' } });
  }
  const mm = sm[`flutter_${m}_matched_mach`];
  if (typeof mm === 'number') out.push({ label: `matched Mach${ms}`, value: fmt(mm, 4) });
  const sn = sm[`flutter_${m}_sensitivity`];
  const top = sn && Array.isArray(unJson(sn.top)) ? unJson(sn.top) : [];
  if (top.length) out.push({ label: 'most sensitive parameter', value: String(top[0]), long: true, title: 'ranked list in the sensitivity table below (sensitivity_<method>.txt)' });
  return out;
}
/** The Newton-refined flutter point. On a speed sweep it is a tile of its own only when it moves the crossing by more
 *  than 0.5 % (else the flutter-speed tile already has the number); a matched point (altitude / pairs path) always is one. */
export function newtonTile(b, vCross, lab, path, sweep) {
  if (!b || typeof b !== 'object' || typeof b.V_tas !== 'number') return null;
  const ok = b.converged !== false;
  const it = typeof b.iterations === 'number' ? `, ${b.iterations} it.` : '';
  const alert = ok ? null : { text: `The Newton refinement of the flutter point did not converge${it ? ` (${b.iterations} iterations)` : ''}: use the sweep crossing, which is coarser.`, act: 'Edit sweep', fix: { key: 'velocities' }, hint: 'Refine the speed sweep near the crossing and re-run.' };
  if (path && typeof b.altitude === 'number') {
    return { label: `matched point${ok ? '' : ' (not converged)'}${lab ? ` · ${lab}` : ''}`, value: `h ${fmt(b.altitude, 5)}`, hl: true, warn: !ok, long: true, alert,
      unit: `m · Mach ${fmt(b.mach_flight ?? b.mach, 3)} · ρ ${fmt(b.density, 4)} kg/m³`,
      title: `Newton solution on the ${sweep} path (flight Mach = aerodynamic Mach)${it}` };
  }
  if (ok && typeof vCross === 'number' && Math.abs(b.V_tas - vCross) <= 5e-3 * Math.abs(vCross)) return null;
  return { label: `flutter speed, Newton-refined${lab ? ` · ${lab}` : ''}`, value: fmt(b.V_tas, 5), warn: !ok, alert,
    unit: `m/s · ${ok ? 'converged' : 'not converged'}${it}`, title: String(b.source || 'Newton solution of the flutter equation at the critical crossing') };
}
/** Density tile, left out on altitude / pairs sweeps (the density varies along the path; the matched point has it). */
/** Model checks of a Nastran bulk deck (structure nastran with a .bdf) and of the modal solution. */
const structInfo = (sm) => {
  const out = [];
  if (typeof sm.n_modes_returned === 'number') {
    const short = typeof sm.n_modes_requested === 'number' && sm.n_modes_returned < sm.n_modes_requested;
    // n_modes_requested / _returned count the elastic modes; free-free cases add rigid-body modes (n_rigid_modes, n_modes_total)
    // older runs state no n_rigid_modes: the zero-frequency modes beyond the elastic ones in frequencies_hz are the rigid-body modes
    const fq = Array.isArray(sm.frequencies_hz) ? sm.frequencies_hz : [];
    const rig0 = fq.length > sm.n_modes_returned ? Math.min(fq.length - sm.n_modes_returned, fq.filter((f) => typeof f === 'number' && Math.abs(f) < 1e-3).length) : 0;
    const rig = typeof sm.n_rigid_modes === 'number' && sm.n_rigid_modes > 0 ? sm.n_rigid_modes : rig0;
    const tot = typeof sm.n_modes_total === 'number' ? sm.n_modes_total : sm.n_modes_returned + rig;
    out.push(rig ? { label: 'modes in the model', value: `${sm.n_modes_returned} elastic + ${rig} rigid-body = ${tot}`, long: true, warn: short,
      unit: short ? `${sm.n_modes_requested} elastic requested` : '', title: String(sm.modes_note || 'elastic modes from the eigen-solver plus the rigid-body modes of the free-free model') }
      : { label: 'elastic modes', value: `${sm.n_modes_returned}${typeof sm.n_modes_requested === 'number' ? ` of ${sm.n_modes_requested} requested` : ''}`, long: true, warn: short, title: sm.modes_note ? String(sm.modes_note) : 'elastic modes returned by the eigen-solver' });
    if (short) out[out.length - 1].alert = { text: `The eigen-solver returned ${sm.n_modes_returned} of ${sm.n_modes_requested} requested modes: the analysis uses fewer modes than asked for.`, act: 'Edit structure', fix: { step: 'structure' }, hint: 'Check the structure (constraints, mass) or ask for fewer modes, and re-run.' };
  }
  if ('skipped_cards' in sm) {
    // "NAME xN, ...": aero, spline, solution and output cards say nothing about the structure and are not a loss
    const s = String(valText(unJson(sm.skipped_cards)) || '').split(/,\s*/).filter((c) => c && c !== 'none' && c !== 'null' && !NOT_STRUCTURAL.test(c)).join(', ');
    const none = !s;
    if (!none) out.push({ label: 'skipped bulk-data cards', value: valText(s), warn: true, long: true,
      alert: { text: `Bulk-data cards were skipped (${valText(s)}): if they carry stiffness or mass, the modes differ from Nastran's.`, act: 'Edit structure', fix: { step: 'structure' }, hint: 'Replace those cards in the deck, or compare the frequencies with the .f06, and re-run.' } });
  }
  return out;
};
/** Bulk-data cards that carry neither stiffness nor mass nor constraints (the _IRRELEVANT classes of io/nastran_fe.py). */
const NOT_STRUCTURAL = /^(AE|CAERO|PAERO|SPLINE|MKAERO|SET|TABLE|TABD|TABRND|FLUTTER|FLFACT|TRIM|GUST|DIVERG|CSSCHD|UXVEC|DMI |DTI|MDLPRM|EIG[BC]|DLOAD|DAREA|DELAY|DPHASE|RANDPS|FREQ|TSTEP|[RT]LOAD|NLPARM|NLPCI|PLOTEL|MON(PNT|DSP|SUM|CNCM)|DES|DOPT|DEQATN|DTABLE|DLINK|DRESP|DCON|DV|DSCREEN|SUPORT|USET|SESET)/;
const exportTiles = (sm) => {
  const e = sm.export;
  if (!e || typeof e !== 'object') return [];
  const fm = unJson(e.formats);
  return [{ label: 'exported formats', value: Array.isArray(fm) ? fm.join(', ') : valText(fm), long: true },
    { label: 'exported files', value: valText(e.files), unit: typeof e.bytes === 'number' ? `files · ${fmt(e.bytes / 1048576, 3)} MB` : 'files' }];
};
/** TSD mean flow: shown only when the sonic switch of some shock points cycled and was held (tsd_sonic_switches_held > 0). */
const sonicHeldTile = (sm) => (typeof sm.tsd_sonic_switches_held === 'number' && sm.tsd_sonic_switches_held > 0
  ? [{ label: 'shock points held', value: fmt(sm.tsd_sonic_switches_held, 3),
    sub: 'sonic switch cycled at the shock and was held',
    help: 'At these shock points the sonic switch of the mean flow alternated between two states; it was held at the state of the converged flow so the Newton iteration could finish. The mean flow is a valid converged solution; a few such points are normal on a fine grid.' }]
  : []);
/** TSD mean flow with a boundary layer (tsd_reynolds): Reynolds number and the share of the span with separated flow. */
const layerTiles = (sm) => (typeof sm.tsd_reynolds === 'number'
  ? [{ label: 'Reynolds number', value: fmt(sm.tsd_reynolds, 4), sub: `on ${fmt(sm.tsd_reynolds_length, 4)} m, turbulent from x/c ${fmt(sm.tsd_transition, 3)}` },
    ...(typeof sm.tsd_separated_span_percent === 'number' ? [{ label: 'separated flow', value: fmt(sm.tsd_separated_span_percent, 3), unit: '% of the span stations',
      sub: sm.tsd_separated_span_percent > 0 ? 'negative skin friction' : 'attached everywhere',
      help: 'Share of the span stations where the skin friction is negative somewhere on the chord. The boundary-layer relations are extrapolated there: use the result with care.' }] : [])]
  : []);
/** TSD mean flow on the wing deformed by its own lift (tsd_static_q); an incidence sweep gives lists: the last angle. */
const staticShapeTiles = (sm) => {
  if (typeof sm.tsd_static_q !== 'number') return [];
  const last = (x) => { const a = unJson(x); return Array.isArray(a) ? a[a.length - 1] : a; };
  const swept = Array.isArray(unJson(sm.tsd_static_tip_twist_deg)) ? 'at the last angle of attack' : '';
  const qf = sm.tsd_static_q_critical;
  return [
    { label: 'wing deformed at q', value: fmt(sm.tsd_static_q, 4), unit: 'Pa',
      sub: typeof qf === 'number' ? `critical point at ${fmt(qf, 4)} Pa` : 'shape under its own lift',
      help: 'The steady flow is that of the wing bent and twisted by its own lift at this dynamic pressure. For flutter, the shape is consistent when this pressure equals that of the critical point.' },
    { label: 'static tip deflection', value: fmt(last(sm.tsd_static_tip_deflection), 4), unit: 'm', sub: swept },
    { label: 'static tip twist', value: fmt(last(sm.tsd_static_tip_twist_deg), 3), unit: 'deg', sub: swept || 'nose up positive' },
    { label: 'CL of the undeformed wing', value: fmt(last(sm.tsd_static_CL_undeformed), 4), sub: swept },
  ];
};
const jigTiles = (sm) => {
  const j = sm.jig;
  if (!j || typeof j !== 'object') return [];
  const out = [];
  if (typeof j.CL0 === 'number') out.push({ label: 'CL0 (jig shape at α = 0)', value: fmt(j.CL0, 4), title: String(j.note || '') });
  if (typeof j.Cm0 === 'number') out.push({ label: 'Cm0 (jig shape at α = 0)', value: fmt(j.Cm0, 4) });
  if (typeof j.Cm_zero_lift === 'number') out.push({ label: 'Cm at zero lift', value: fmt(j.Cm_zero_lift, 4) });
  return out;
};

// ---------------------------------------------------------------- tile tables
const t = (label, key, unit = '', o = {}) => ({ label, key, unit, ...o });
// s_ref_basis: half model, full aircraft or the deck's value (the coefficients are referred to this area)
const SREF_BASIS = { half: 'half-model area', full: 'full-aircraft area', deck: 'area from the deck' };
const srefWords = (sm) => (typeof sm.s_ref === 'number' ? `on S_ref ${fmt(sm.s_ref, 4)} m²${SREF_BASIS[sm.s_ref_basis] ? ` (${SREF_BASIS[sm.s_ref_basis]})` : ''}` : '');
/** Trim static: the weight the trim balances (mass × g) and the trimmed lift coefficient on its reference area. */
const trimWeight = (sm) => [
  ...(typeof sm.weight_N === 'number' ? [{ label: 'weight', value: fmt(sm.weight_N, 5), unit: 'N',
    sub: [typeof sm.mass_kg === 'number' ? `mass ${fmt(sm.mass_kg, 5)} kg` : '', typeof sm.gravity_m_s2 === 'number' ? `g ${fmt(sm.gravity_m_s2, 4)} m/s²` : ''].filter(Boolean).join(' × ') }] : []),
  ...(typeof sm.CL_trim === 'number' ? [{ label: 'trimmed CL', value: fmt(sm.CL_trim, 4), sub: srefWords(sm) }] : [])];
/** Rotor state of a whirl run (B70 / B72): the trim is evaluated at summary.rotor.velocity (the flutter speed when one
 *  was found), said on the tiles; μ = V/(ΩR) is not the propeller J = V/(nD) = π μ; every uncoupled frequency written. */
function whirlRotor(sm) {
  const r = sm.rotor;
  if (!r || typeof r !== 'object') return [];
  const V = typeof r.velocity === 'number' ? r.velocity : null;
  const vf = getPath(sm, 'flutter_whirl.velocity');
  const at = V === null ? '' : `at V = ${fmt(V, 4)} m/s${typeof vf === 'number' && Math.abs(vf - V) < 1e-6 * Math.max(1, V) ? ' (flutter speed)' : ''}`;
  const num = (v) => typeof v === 'number';
  const out = [];
  if (num(r.advance_ratio)) out.push({ label: 'advance ratio μ = V/(ΩR)', value: fmt(r.advance_ratio, 4), sub: at,
    help: `Advance ratio on the tip speed. The propeller advance ratio J = V/(nD) is π μ = ${fmt(Math.PI * r.advance_ratio, 4)}.` });
  if (num(r.tip_speed)) out.push({ label: 'tip speed ΩR', value: fmt(r.tip_speed, 4), unit: 'm/s' });
  if (num(r.thrust)) out.push({ label: 'trimmed thrust', value: Math.abs(r.thrust) < 1e-3 ? '0' : fmt(r.thrust, 4), unit: 'N', sub: [at, Math.abs(r.thrust) < 1e-3 ? 'zero-thrust trim' : ''].filter(Boolean).join(' · ') });
  if (num(r.collective_deg)) out.push({ label: 'collective pitch', value: fmt(r.collective_deg, 4), unit: 'deg', sub: at });
  if (num(r.shaft_power_kw)) out.push({ label: 'shaft power', value: fmt(r.shaft_power_kw, 4), unit: 'kW', sub: at });
  for (const [ax, f] of Object.entries(r.uncoupled_hz || {})) if (num(f)) out.push({ label: `uncoupled ${ax} frequency`, value: fmt(f, 4), unit: 'Hz' });
  return out;
}
/** Freeplay describing function: the speed from which a stable LCO exists; when there is none in the swept speeds the
 *  solver's lco_note says why (which linear flutter speed is lower) and whether a wider speed range would find one (P47). */
const lcoFrom = (sm) => {
  const v = sm.V_fold, num = typeof v === 'number' && Number.isFinite(v);
  const note = typeof sm.lco_note === 'string' && sm.lco_note ? sm.lco_note : '';
  const widen = /widen the speed range/i.test(note);
  // the solver's speed ranges with a stable LCO (lco_ranges): "from - to", open ends said, the amplitude at both ends
  const free = unJson(sm.lco_ranges_no_friction), fnote = typeof sm.friction_note === 'string' ? sm.friction_note : '';
  const rg = unJson(sm.lco_ranges), rnote = typeof sm.lco_ranges_note === 'string' ? sm.lco_ranges_note : '';
  if (Array.isArray(rg) && rg.length && rg.every((r) => r && typeof r.V_from === 'number')) {
    const r0 = rg[0], u = r0.A_unit ? (r0.A_unit === 'delta0' ? ' × freeplay' : ` ${r0.A_unit}`) : '';
    const end = (r) => `${r.from_is_sweep_start ? '≤ ' : ''}${fmt(r.V_from, 4)} – ${fmt(r.V_to, 4)}${r.to_is_sweep_end ? ' (and above?)' : ''}`;
    const amp = (r) => (typeof r.A_from === 'number' ? `amplitude ${fmt(r.A_from, 3)} → ${fmt(r.A_to, 3)}${u}` : '') + (typeof r.f_from_hz === 'number' ? ` · ${fmt(r.f_from_hz, 3)} → ${fmt(r.f_to_hz, 3)} Hz` : '');
    return [{ label: rg.length > 1 ? `stable LCO in ${rg.length} speed ranges` : 'stable LCO between', value: end(r0), unit: 'm/s', hl: true,
      sub: [amp(r0), ...rg.slice(1).map((r) => `also ${end(r)} m/s`), r0.from_is_sweep_start ? 'already at the first swept speed: the onset is below the range' : '',
        r0.to_is_sweep_end ? 'still at the last swept speed: the range may go on' : '',
        Array.isArray(free) && free.length ? `without the friction ${free.map(end).join(', ')} m/s` : ''].filter(Boolean).join(' · '),
      help: [rnote, fnote, note].filter(Boolean).join('\n\n') || undefined,
      alert: r0.from_is_sweep_start ? { text: `A stable LCO exists already at ${fmt(r0.V_from, 4)} m/s, the first swept speed: its onset is below the range and not known.`, act: 'Edit speeds', fix: { key: 'velocities' }, hint: 'Start the speed sweep lower and re-run.' } : null }];
  }
  if (Array.isArray(rg) && !rg.length && rnote && !note) return [{ label: 'stable LCO', value: 'none in the swept speeds', help: rnote }];
  return [{ label: 'stable LCO from', value: num ? fmt(v, 4) : 'none in the swept speeds', unit: num ? 'm/s' : '', help: note || undefined,
    alert: !num && note ? { text: note, ...(widen ? { act: 'Edit speeds', fix: { key: 'velocities' }, hint: 'Widen the speed sweep and re-run.' } : {}) } : null }];
};
/** Nodal loads (B51): the mismatch of the node resultants against the box resultants, relative, in one tile. */
const nodalBalance = (sm) => {
  const f = sm.nodal_force_rel_error, m = sm.nodal_moment_rel_error;
  if (typeof f !== 'number' && typeof m !== 'number') return [];
  const big = Math.max(f || 0, m || 0) > 1e-3;
  return [{ label: 'nodes vs aero panels, mismatch', value: `F ${typeof f === 'number' ? fmt(f, 2) : '?'} · M ${typeof m === 'number' ? fmt(m, 2) : '?'}`, unit: 'relative', long: true,
    sub: big ? 'the nodes do not carry all of the panel loads' : 'round-off: the loads are carried over exactly',
    title: 'Resultant force and moment (about the origin) of the nodal loads against those of the aero panels, |difference| / |panel resultant|' }];
};
const netOn = (sm) => !!(sm.loads_net && typeof sm.loads_net === 'object' && unJson(sm.loads_net.net) === true);
const loadFile = (sm) => (typeof sm.cload_file === 'string' && sm.cload_file ? [{ label: netOn(sm) ? 'aerodynamic-only load file for the FE solver' : 'load file for the FE solver', value: sm.cload_file, long: true,
  unit: sm.cload_format === 'nastran' ? 'Nastran FORCE / MOMENT' : 'CalculiX *CLOAD',
  ...(/FLAAP's own node numbers/.test(String(sm.nodal_loads_note || '')) ? { sub: "FLAAP's own node numbers", title: 'In the run folder (Files). The structure has no node ids of its own: the cards use the order of the node table, so they fit a solver deck only when it is numbered the same way.' }
    : { title: "In the run folder (Files); the deck's node ids, axes and units" }) }] : []);
// trim.divergence: no positive real root of det(K - q Q0) at any dynamic pressure, not only in the analysed range
const DIV_NONE = 'the static aeroelastic stiffness never vanishes with these modes';
// V23: the net load set (aero + inertia) is the headline of a net-loads case; force.bdf beside it is aero only
const netLoads = (sm) => {
  if (!netOn(sm)) return [];
  const ln = sm.loads_net, ns = Array.isArray(ln.net_sum) ? ln.net_sum.map(Number) : [];
  return [{ label: 'net load, aero + inertia (Fz)', value: ns.length >= 3 && Number.isFinite(ns[2]) ? fmt(ns[2], 5) : 'see file', unit: 'N', hl: true, long: true,
    sub: `stations and totals in ${ln.file || 'loads_trim.txt'}; the net nodal load set is in the Nodal loads card`,
    title: `Sum of the aerodynamic and inertia (-M a) nodal loads about the origin; mass from ${ln.mass_source || 'the structure'}. The support reaction is minus this.` }];
};
// The net station loads of a response run (loads_output: loads_net.peaks.<station>_<Fz|Mb|Mt> {max, t_max, min, t_min}),
// aero + inertia by the first load method: the quantity a Nastran SPC / monitor force is compared with. One group per
// station, before the aerodynamic station tiles (those stay: they are what the time charts below show).
const NET_COMP = { Fz: 'shear Fz', Mb: 'bending Mb', Mt: 'torsion Mt', Fx: 'force Fx', Fy: 'force Fy', Mx: 'bending Mx', My: 'torsion My', Mz: 'moment Mz' };
/** The peaks of the net loads file repeat the FSM tiles of the station: same shear, and the bending and torsion axes of the
 *  cut are x and y (a swept cut has axes of its own, there both are shown). */
const sameAsStation = (sm, pk, st) => {
  const src = [sm.peak, sm.peak_loads, getPath(sm, 'response.peak')].find((d) => d && typeof d === 'object' && typeof d[`${st}.Fz.fsm`] === 'number');
  return !!src && [['Fz', 'Fz'], ['Mb', 'Mx'], ['Mt', 'My']].every(([a, b]) => {
    const r = pk[`${st}_${a}`], v = src[`${st}.${b}.fsm`];
    return r && typeof v === 'number' && Math.abs(Math.max(Math.abs(r.max), Math.abs(r.min)) - Math.abs(v)) <= 1e-3 * Math.abs(v);
  });
};
const netStationPeaks = (sm, ctx = {}) => {
  if (!netOn(sm)) return [];
  const ln = sm.loads_net, pk = ln.peaks;
  if (!pk || typeof pk !== 'object' || Array.isArray(pk)) return [];
  const meth = String(ln.method || 'fsm');
  const out = [];
  for (const [key, r] of Object.entries(pk)) {
    const m = String(key).match(/^(.+)_([FM][a-z]|[FM][xyz])$/);
    if (!m || !r || typeof r !== 'object' || typeof r.max !== 'number' || typeof r.min !== 'number') continue;
    const [, st, c] = m;
    if (sameAsStation(sm, pk, st)) continue;
    const g0 = stationGroup(sm, st, ctx);
    const g = { ...g0, id: `net:${st}`, title: `Station “${st}” · net loads`,
      where: g0.where.replace(/ · aerodynamic only| · net: aero \+ inertia/, '') + ` · aero + inertia, ${LOAD_METHOD[meth] || meth} · all methods in ${ln.file || 'the loads file'}`,
      help: `Net loads at the station: aerodynamic box forces plus the nodal inertia (-M a), mass from ${ln.mass_source || 'the structure'}. ${g0.help || ''}`.trim() };
    const big = Math.abs(r.max) >= Math.abs(r.min);
    const u = c[0] === 'F' ? 'N' : 'N m';
    out.push({ label: `${NET_COMP[c] || c}, ${big ? 'max' : 'min'}`, value: fmt(big ? r.max : r.min, 5), unit: u, group: g, title: `loads_net.peaks.${key}`,
      sub: `at t = ${fmt(big ? r.t_max : r.t_min, 4)} s · ${big ? 'min' : 'max'} ${fmt(big ? r.min : r.max, 5)} at ${fmt(big ? r.t_min : r.t_max, 4)} s` });
  }
  return out;
};
// Loads of the trimmed flight plus the response (initial_trim): the numbers a structure is sized with, so they lead the
// station groups.  A run with several responses (checked maneuver) has one block of peaks per response.
const totalStationPeaks = (sm, ctx = {}) => {
  const lt = sm.loads_total;
  if (!lt || typeof lt !== 'object') return [];
  const runs = lt.peaks ? [['', lt]] : Object.entries(lt).filter(([, r]) => r && typeof r === 'object' && r.peaks);
  const out = [];
  for (const [run, blk] of runs) for (const [key, r] of Object.entries(blk.peaks)) {
    const m = String(key).match(/^(.+)_([FM][a-z])$/);
    if (!m || !r || typeof r !== 'object' || typeof r.max !== 'number' || typeof r.min !== 'number') continue;
    const [, st, c] = m;
    const g0 = stationGroup(sm, st, ctx);
    const which = runs.length > 1 ? ` · ${run.replace(/^maneuver_/, '').replace(/_/g, ' ')}` : '';
    const g = { ...g0, id: `total:${run}:${st}`, title: `Station “${st}” · total loads${which}`,
      where: `trimmed flight + response · all times in ${blk.file || 'the total loads file'}`, help: noteText(blk.note) || g0.help };
    const big = Math.abs(r.max) >= Math.abs(r.min);
    out.push({ label: `${NET_COMP[c] || c}, ${big ? 'max' : 'min'}`, value: fmt(big ? r.max : r.min, 5), unit: c[0] === 'F' ? 'N' : 'N m', group: g,
      title: `loads_total${run ? `.${run}` : ''}.peaks.${key}`,
      sub: `at t = ${fmt(big ? r.t_max : r.t_min, 4)} s${typeof r.trim === 'number' ? ` · trimmed flight ${fmt(r.trim, 5)}` : ''} · ${big ? 'min' : 'max'} ${fmt(big ? r.min : r.max, 5)}` });
  }
  return out;
};
// V23: a flexible lift far above the rigid one means q is near divergence
const liftRatio = (sm) => { const a = Number(sm.lift), b = Number(sm.lift_rigid), q = Number(sm.q), qd = Number(sm.q_divergence);
  if (!(Number.isFinite(a) && Number.isFinite(b) && b !== 0)) return '';
  const r = a / b; if (!(r > 1.2 || r < 0.8)) return '';
  return `${fmt(r, 3)} × the rigid lift${q > 0 && qd > 0 ? `: q is ${fmt(100 * q / qd, 3)} % of the divergence q` : ''}`; };
const VDIV0 = t('static divergence (k = 0)', 'V_divergence', 'm/s', { none: 'none in range' });
/** The k = 0 root is the lowest positive real root, wherever it lies: one far above the flutter speed (an STL wing gives
 *  2.3e5 m/s) is said to be so beside the solver's number, which stays as written. */
const VDIV = (sm, c = {}) => {
  const out = entryTiles(VDIV0, sm), vd = getPath(sm, 'V_divergence');
  // V34: a free-free model has no restrained static problem (K singular): "none in range" would read as a result
  const nRig = Number(unJson(sm.n_rigid_modes));
  if (out.length && typeof vd !== 'number' && nRig > 0) {
    out[0] = { ...out[0], value: 'not defined', unit: '', sub: `free-free model (${nRig} rigid-body modes): no restrained static problem` };
    return out;
  }
  if (!out.length || typeof vd !== 'number') return out;
  const vf = ['flutter_pk', 'flutter_k', 'flutter_p', 'flutter_pk_boundary'].map((k) => getPath(sm, `${k}.velocity`)).find((v) => typeof v === 'number' && v > 0);
  // summary.divergence_in_range false: a valid root of the linear model above the sweep, said with its ratio (the
  // solver's divergence_note behind the tooltip)
  const vms = Object.values(c.vmax || {}).filter((v) => Number.isFinite(v) && v > 0);
  const vmx = vms.length ? Math.max(...vms) : null;
  const above = unJson(sm.divergence_in_range) === false && vmx && vd > vmx;
  // V12: V_D inside the sweep is a stability limit the V-g plot can hide (a branch turning into a real-root pair)
  const inside = unJson(sm.divergence_in_range) === true;
  if (inside) out[0].alert = { text: `Static divergence V_D = ${fmt(vd, 4)} m/s lies inside the analysed speeds. A branch that turns into a real-root pair (f = 0) hides it in the V-g plot: treat V_D as a stability limit.` };
  const subs = [above ? `above the analysed speeds (${fmt(vd / vmx, 3)} × ${fmt(vmx, 4)} m/s)` : '', inside ? 'inside the analysed speeds: a stability limit' : '',
    vf && vd > 10 * vf ? `${fmt(vd / vf, 3)} × the flutter speed: no divergence in practice` : ''].filter(Boolean);
  if (subs.length) out[0].sub = subs.join(' · ');
  if (typeof sm.divergence_note === 'string') out[0].title = sm.divergence_note.replace(/\s*\(divergence_in_range (?:true|false)\)/, '');
  return out;
};
// the flight condition (speed, density, duration, ...) is an input: it is in the Case panel, not a result tile (Q83)
const FLUTTER = [critTiles, flutterExtra, VDIV, rfa, modesCompact, structInfo, exportTiles];
/** The GAF table is the product of the run: where it went (always gaf_table.txt + .npz in the run folder; with
 *  gaf_save also a copy for later runs, read back with gaf_file). */
const gafFile = (sm) => {
  const gs = typeof sm.gaf_save === 'string' ? sm.gaf_save.trim() : '';
  if (gs && !/^(none|false|no|off)$/i.test(gs)) {
    // the saved file with the folders a user looks in (output/<run>/...), the full path behind "Copy path"
    const parts = gs.split(/[\\/]/);
    const io = parts.map((x) => x.toLowerCase()).lastIndexOf('output');
    return [{ label: 'GAF table saved for reuse', value: (io >= 0 ? parts.slice(io) : parts.slice(-2)).join('/'), long: true, hl: true,
      useGaf: gs, copyLabel: 'Copy the gaf_file line', copy: `gaf_file  ${gs}`,
      sub: 'a flutter or gust run of the same model reads it with gaf_file instead of computing the GAF (refused when the mode shapes differ) · gaf_table.txt plotted below is the same Q(k), kept in this run folder',
      title: gs }];
  }
  return [{ label: 'GAF table written to', value: 'gaf_table.txt', unit: '+ .npz (numpy)', hl: true, long: true,
    title: 'Q(k) for every reduced frequency, in the run folder (Files tab)' }];
};
/** The steady flow of a CFD file under the unsteady TSD (tsd_mean_file). */
const flowFileTiles = (sm) => (sm.tsd_mean_file ? [{ label: 'steady flow file', value: String(sm.tsd_mean_file), long: true,
  sub: `${fmt(sm.tsd_mean_points, 6)} points, ${{ cp: 'pressure coefficient', mach: 'local Mach number', phi_x: 'perturbation velocity' }[sm.tsd_mean_quantity] || sm.tsd_mean_quantity}${sm.tsd_mean_symmetric ? ', symmetric' : ''}`,
  help: 'The unsteady transonic pressures are computed about this steady flow. It replaces the steady TSD solution, the sections and the angle of attack.' }] : []);
const GAF = [gafFile, flowFileTiles, t('aero method', 'aero_method'), t('Mach', 'mach'), t('reduced frequencies', 'nk'), t('k max', 'kmax'),
  t('reference semichord b', 'bref', 'm'), modesCompact];

/** whirl_airframe: names of the couplings that have a critical point (flutter_whirl_rotor / _wing / _coupled). */
const whirlTags = (sm) => ['rotor', 'wing', 'coupled'].filter((g) => sm[`flutter_whirl_${g}`] && typeof sm[`flutter_whirl_${g}`] === 'object');
const whirlRpmTiles = (sm) => {      // damping over the rotor speed at one flight speed: the critical rotor speed is the result
  const r = sm.whirl_rpm;
  if (!r || typeof r !== 'object') return [];
  const out = [];
  if (typeof r.rpm === 'number') out.push({ label: 'critical rotor speed', value: fmt(r.rpm, 5), unit: 'rpm', hl: true, title: `first rotor speed with g = 0 at V = ${fmt(r.velocity, 4)} m/s` });
  if (typeof r.velocity === 'number') out.push({ label: 'flight speed of the rpm sweep', value: fmt(r.velocity, 4), unit: 'm/s' });
  if (typeof r.freq_hz === 'number') out.push({ label: 'frequency there', value: fmt(r.freq_hz, 4), unit: 'Hz' });
  if (typeof r.name === 'string' && r.name) out.push({ label: 'unstable mode', value: r.name, title: 'the mode that becomes unstable, named by the DOF with the largest energy share at the onset' });
  if (r.whirl_direction) out.push(whirlDir('whirl direction', r.whirl_direction));
  return out;
};
// "backward" / "forward" alone does not say against or with what: the small text names the rotor spin (N4)
const WHIRL_SENSE = { backward: 'against the rotor spin', forward: 'with the rotor spin' };
const whirlDir = (label, d) => ({ label, value: String(d), unit: WHIRL_SENSE[String(d).toLowerCase()] || '',
  title: 'sense of the whirling of the unstable mode relative to the rotor spin' });
const whirlDirTile = (sm) => {
  const tags = whirlTags(sm);
  if (tags.length !== 1 || sm.whirl_rpm) return [];          // several couplings: the table "Whirl flutter by coupling" names each direction
  const d = sm[`flutter_whirl_${tags[0]}`].whirl_direction;
  return d ? [whirlDir('whirl direction', d)] : [];
};
const whirlMapTiles = (sm) => {
  const m = sm.whirl_map;
  if (!m || typeof m !== 'object') return [];
  const out = [];
  if (typeof m.stable_cells === 'number' && typeof m.cells === 'number')
    out.push({ label: 'stable cells of the map', value: `${m.stable_cells} of ${m.cells}`, hl: true });
  if (typeof m.min_velocity === 'number') out.push({ label: 'lowest critical speed in the map', value: fmt(m.min_velocity, 4), unit: 'm/s', hl: true });
  const f = unJson(m.at_freq_hz);
  if (Array.isArray(f) && f.length) out.push({ label: 'lowest speed at mount frequency', value: f.map((x) => fmt(x, 3)).join(' / '), unit: 'Hz (pitch / yaw)' });
  if (m.whirl_direction) out.push(whirlDir('whirl direction there', m.whirl_direction));
  return out;
};

/** The condition the coefficient tiles belong to (B30): incidence, control deflections, speed and q of load_case
 *  (the α sweep of the run is another thing: its range is in the Curves view). */
const aeroCase = (sm) => {
  const lc = sm.load_case;
  if (!lc || typeof lc !== 'object') return [];
  const dd = lc.deflections_deg && typeof lc.deflections_deg === 'object' ? Object.entries(lc.deflections_deg).filter(([, x]) => typeof x === 'number') : [];
  const val = [typeof lc.alpha_deg === 'number' ? `α ${fmt(lc.alpha_deg, 4)}°` : '', ...dd.map(([n, x]) => `${n} ${x > 0 ? '+' : ''}${fmt(x, 3)}°`)].filter(Boolean).join(' · ');
  const unit = [typeof lc.velocity === 'number' ? `V ${fmt(lc.velocity, 4)} m/s` : '', typeof lc.q === 'number' ? `q ${fmt(lc.q, 4)} Pa` : ''].filter(Boolean).join(' · ');
  if (!val && !unit) return [];
  return [{ label: 'load case of the tiles below', value: val || '—', unit, long: true, hl: true,
    sub: [lc.airfoil && lc.airfoil !== 'none' ? `airfoil ${lc.airfoil}` : '', dd.length ? 'deflection + = trailing edge down' : ''].filter(Boolean).join(' · '),
    help: [noteText(lc.note), noteText(lc.force_note)].filter(Boolean).join(' ') }];
};
/** Deformed (flexible) wing of a steady VLM run with a bending stiffness (elastica_*): its own group, first. */
const elasticaTiles = (sm) => {
  const e = sm.elastica;
  if (!e || typeof e !== 'object') return [];
  const g = { id: 'elastica', title: 'Deformed wing (bending and torsion stiffness given)' };
  const row = (label, value, unit, sub, hl) => ({ label, value, unit, sub, hl, group: g });
  return [
    ...(isNum(e.lift_N) ? [row('lift, deformed wing', fmt(e.lift_N, 4), 'N', 'the modelled wing only, without its mirror image', true)] : []),
    ...(isNum(e.tip_z_m) ? [row('tip deflection', fmt(e.tip_z_m, 4), 'm', 'up +', true)] : []),
    ...(isNum(e.tip_twist_deg) ? [row('tip twist', fmt(e.tip_twist_deg, 4), 'deg', 'nose up +')] : []),
    ...(isNum(e.root_Mx_Nm) ? [row('root bending moment', fmt(e.root_Mx_Nm, 4), 'N m')] : []),
    ...(isNum(e.root_torque_Nm) ? [row('root torque', fmt(e.root_torque_Nm, 4), 'N m')] : [])];
};
/** Aerodynamic hinge moment of each control (trim static). */
const hingeTiles = (sm) => Object.entries(sm.hinge_moments_Nm || {}).filter(([, v]) => isNum(v)).map(([n, v]) => ({
  label: `${n} hinge moment`, value: fmt(v, 5), unit: 'N m', sub: positiveWay(sm, n, 'aerodynamic'), help: noteText(sm.hinge_moment_basis) }));
/** Trim with more free variables than equations: what was minimised, the limits it stopped at, and the element results
 *  and constrained loads that took part.  The drag of the trimmed pressures is written for every trim. */
const TRIM_TARGET = { deflection: 'control angles', induced_drag: 'induced drag', pressure_drag: 'pressure drag' };
const elementUnit = (r) => (/^(axial_force|shear_[12]|mx|my|mxy)$/.test(r) ? 'N' : /^(torque|moment)/.test(r) ? 'N m' : /^(nx|ny|nxy|qx|qy)$|flow/.test(r) ? 'N/m' : 'Pa');
/** Value and unit of an element result: stresses in MPa like the largest element stress. */
const elementValue = (r, v) => { const u = elementUnit(r); return u === 'Pa' ? { value: fmt(v / 1e6, 4), unit: 'MPa' } : { value: fmt(v, 5), unit: u }; };
const trimMinimum = (sm) => {
  if (sm.trim_kind !== 'minimum') return [];
  const lim = Object.entries(sm.active_limits || {}).map(([n, s]) => `${n} at its ${s} limit`);
  const loads = Object.keys(sm.element_loads || {}).length ? ' and loads' : '';
  return [{ label: 'minimised', value: (TRIM_TARGET[sm.trim_objective] || 'control angles') + loads, long: true, sub: lim.join(' · ') || 'no limit reached',
    help: 'There are more free variables than balance equations: of all balanced states this is the one with the smallest objective.' }];
};
/** Applied forces that the trim solved (named in trim_free), e.g. the thrust. */
const trimForces = (sm) => {
  const free = String(Array.isArray(sm.trim_free) ? sm.trim_free.join(',') : sm.trim_free ?? '').toLowerCase().split(/[\s,]+/);
  return Object.entries(sm.applied_forces || {}).filter(([n, v]) => isNum(v) && free.includes(n.toLowerCase()))
    .map(([n, v]) => ({ label: n.replace(/_/g, ' '), value: fmt(v, 5), unit: 'N', hl: true, sub: /half/.test(sm.drag_basis || sm.mass_basis || '') ? 'solved · half model' : 'solved', help: 'The size of the applied force that balances the airplane (N, or N m for a moment).' }));
};
const trimDrag = (sm) => [
  ...(isNum(sm.drag_N) ? [{ label: 'drag', value: fmt(sm.drag_N, 5), unit: 'N', sub: `CD ${fmt(sm.CD_trim, 4)}${/half/.test(sm.drag_basis || '') ? ' · half model' : ''}`,
    help: 'The drag in the balance thrust - drag = n_x x weight: the given drag coefficients and the drag of the pressures that trim_drag adds.' },
    { label: 'n_x', value: fmt(sm.nx, 4), unit: 'g', sub: sm.nx > 1e-9 ? 'gains speed' : sm.nx < -1e-9 ? 'loses speed' : 'constant speed' }] : []),
  ...(isNum(sm.lift_to_drag) ? [{ label: 'lift / drag', value: fmt(sm.lift_to_drag, 4) }] : []),
  ...(isNum(sm.CD_pressure_trim) ? [{ label: 'pressure drag CD', value: fmt(sm.CD_pressure_trim, 4), sub: 'pressures × surface slopes, no leading-edge suction' }] : []),
  ...(isNum(sm.CDi_trim) ? [{ label: 'induced drag CDi', value: fmt(sm.CDi_trim, 4), sub: 'from the wake far downstream' }] : [])];
const trimLoads = (sm) => [
  ...Object.entries(sm.element_loads || {}).filter(([, v]) => isNum(v)).map(([n, v]) => {
    const m = n.match(/^element(\d+)\.(.+)$/);
    return { label: m ? `element ${m[1]} · ${m[2].replace(/_/g, ' ')}` : n, ...elementValue(m ? m[2] : '', v), title: n };
  }),
  // a constrained hinge moment or station load has its own tile already; an element result only when not weighted too
  ...Object.entries(sm.constraint_values || {}).filter(([n, v]) => isNum(v) && /^element\d/.test(n) && !(n in (sm.element_loads || {})))
    .map(([n, v]) => ({ label: n.replace(/^element(\d+)\./, 'element $1 · ').replace(/_/g, ' '), ...elementValue(n.split('.').pop(), v), title: n }))];
/** Control derivatives of the run (CL_aileron_per_deg ...): per degree of deflection. */
const controlDerivs = (sm) => Object.entries(sm.derivatives || {})
  .map(([k, v]) => [k.match(/^(C[A-Za-z]+)_(.+)_per_deg$/), v]).filter(([m, v]) => m && m[2] !== 'alpha' && typeof v === 'number')
  .map(([m, v]) => ({ label: `${m[1]} per ${m[2]} deflection`, value: fmt(v, 4), unit: '1/deg', title: `${m[1]}_${m[2]}` }));
/** TSD steady: lifting (alpha_deg / CL written) or the thickness-only solution at α = 0 (B34). */
const tsdCase = (sm, ctx = {}) => {
  const A = unJson(sm.alpha_deg), CL = unJson(sm.CL);
  const mach = ctx.cfg && typeof ctx.cfg.mach === 'number' ? `Mach ${fmt(ctx.cfg.mach, 4)}` : '';
  if (sm.tsd_mean_file) return [{ label: 'load case', value: 'flow from a file', unit: mach, long: true, hl: true }, ...flowFileTiles(sm),
    ...(typeof (Array.isArray(CL) ? CL[0] : CL) === 'number' ? [{ label: 'CL', value: fmt(Array.isArray(CL) ? CL[0] : CL, 5) }] : [])];
  const thick = (A === undefined && CL === undefined) || (noteText(sm.CL_note) && CL === 0 && !Array.isArray(A));
  if (thick) {
    return [{ label: 'load case', value: 'thickness only, α = 0', unit: mach, long: true, hl: true, sub: 'symmetric section, no incidence or camber',
      help: 'This run solves the mean flow of the thickness alone (no incidence, no camber). Set the incidence (alpha) or a camber for a lifting mean flow with CL and shock positions.' },
      ...(CL === 0 ? [{ label: 'CL', value: '0', sub: 'zero by symmetry', help: noteText(sm.CL_note) }] : [])];
  }
  const a = Array.isArray(A) ? A : [A], c = Array.isArray(CL) ? CL : [CL];
  if (a.length > 1) return [{ label: 'load case', value: `α ${fmt(a[0], 3)} to ${fmt(a[a.length - 1], 3)}°`, unit: [`${a.length} incidences`, mach].filter(Boolean).join(' · '), long: true, hl: true, sub: 'CL and shock positions per α: Curves view' }];
  return [{ label: 'load case', value: `α ${fmt(a[0], 4)}°`, unit: mach, hl: true }, ...(typeof c[0] === 'number' ? [{ label: 'CL', value: fmt(c[0], 5) }] : [])];
};
/** CD and CDi of a VLM load case: one tile when cd0 = 0 (the two are the same number). */
const dragTiles = (sm) => {
  const cd = getPath(sm, 'load_case.CD'), cdi = getPath(sm, 'load_case.CDi');
  const out = [];
  if (typeof cd === 'number' && typeof cdi === 'number' && Math.abs(cd - cdi) <= 1e-9 * Math.max(Math.abs(cd), 1e-12))
    return [{ label: 'CD (induced only, cd0 = 0)', value: fmt(cd, 5), title: 'no profile drag cd0 given: CD = CDi' }];
  if (typeof cd === 'number') out.push({ label: 'CD = cd0 + CDi', value: fmt(cd, 5) });
  if (typeof cdi === 'number') out.push({ label: 'CDi (induced)', value: fmt(cdi, 5) });
  return out;
};

/** A maneuver that unloads the aircraft: its load factor goes further below 1 g than above it. */
const nzDown = (sm) => typeof sm.min_nz === 'number' && typeof sm.peak_nz === 'number' && 1 - sm.min_nz > sm.peak_nz - 1;
const finalNz = (sm) => {
  const f = getPath(sm, 'final.n_z'), p = nzDown(sm) ? sm.min_nz : sm.peak_nz;
  if (typeof f !== 'number' || (typeof p === 'number' && Math.abs(f - p) <= 5e-3 * Math.max(Math.abs(p), 1e-9))) return [];
  return [{ label: 'final load factor nz', value: fmt(f, 5), title: 'load factor at the end of the simulation (differs from the peak)' }];
};

/** A checked pitch maneuver run both ways (CS 25.331(c)(2): nose_down holds the second direction): one tile per
 *  direction with n_z at its governing extreme (checked.nz_peak, _kind max / min, its note behind "?"), the peak
 *  angle of attack / pitch rate / control of each, and every peak load as the larger of the two with both shown (B53). */
const DIR = { nose_up: 'nose-up', nose_down: 'nose-down' };
const zero = (x) => (typeof x === 'number' && Math.abs(x) < 1e-9 ? 0 : x);
function checkedBoth(sm, ctx = {}) {
  const out = [];
  const dirs = [sm, sm.nose_down].filter((d) => d && typeof d === 'object');
  for (const d of dirs) {
    const c = d.checked || {};
    const name = DIR[c.direction] || (d === sm ? 'nose-up' : 'nose-down');
    const v = zero(typeof c.nz_peak === 'number' ? c.nz_peak : c.nz_peak_kind === 'min' ? d.min_nz : d.peak_nz);
    if (typeof v !== 'number') continue;
    const kind = c.nz_peak_kind === 'min' ? 'min' : 'max';
    out.push({ label: `${name} check · load factor nz ${kind}`, value: fmt(v, 4), hl: true,
      unit: [typeof c.nz_target === 'number' ? `target ${fmt(zero(c.nz_target), 3)}` : '', typeof c.t_peak === 'number' ? `at t = ${fmt(c.t_peak, 3)} s` : ''].filter(Boolean).join(' · '),
      sub: [typeof d.peak_alpha_deg === 'number' ? `α peak ${fmt(d.peak_alpha_deg, 3)} deg` : '', typeof d.peak_q_deg_s === 'number' ? `q peak ${fmt(d.peak_q_deg_s, 3)} deg/s` : '',
        typeof d.peak_control_deg === 'number' ? `control ${fmt(d.peak_control_deg, 3)} deg` : '',
        // V25: n_z is a total, the other peaks start from the 1 g trim (loads_basis_note says which)
        /n_z is a total/i.test(noteText(sm.loads_basis_note)) ? 'n_z total, the others changes from the 1 g trim' : ''].filter(Boolean).join(' · '),
      help: [noteText(c.nz_peak_note), noteText(sm.loads_basis_note)].filter(Boolean).join(' '), long: true });
  }
  const up = sm.peak_loads && typeof sm.peak_loads === 'object' ? sm.peak_loads : {};
  const dn = sm.nose_down.peak_loads && typeof sm.nose_down.peak_loads === 'object' ? sm.nose_down.peak_loads : {};
  for (const n of [...new Set([...Object.keys(up), ...Object.keys(dn)])]) {
    let a = up[n];
    const b = dn[n];
    if (typeof a !== 'number' && typeof b !== 'number') continue;
    const s = signalName(n);
    // V26: peak_loads is max |value|; the nose-up sign comes from its time history (as on the Time tab), the
    // nose-down file is not read for signs, so a nose-down governing peak stays |value|; one rounding in the tile
    const pa = typeof a === 'number' ? signedPeak(ctx, n, a) : null;
    const gov = Math.abs(b ?? 0) > Math.abs(a ?? 0) ? { v: Math.abs(b), signed: false } : pa;
    if (pa) a = pa.v;
    const big = gov.v;
    out.push({ label: `${s.name !== n ? s.name : n}, ${gov.signed ? 'peak' : 'peak |value|'} (both checks)`, value: fmt(big, 5), title: n, sub: [s.method, loadsBasis(sm)].filter(Boolean).join(' · '), long: true,
      help: noteText(sm.loads_basis_note),
      unit: `${unitOf(n)} · nose-up ${typeof a === 'number' ? fmt(a, 5) : '–'} / nose-down ${typeof b === 'number' ? fmt(b, 5) : '–'}` });
  }
  return out;
}

/** The short-period mode in one tile: frequency and damping (Q83: one tile per mode, not one per number). */
const shortPeriod = (sm) => {
  const w = sm.short_period_wn, z = sm.short_period_zeta;
  if (typeof w !== 'number') return typeof z === 'number' ? [{ label: 'short-period damping ζ', value: fmt(z, 4) }] : [];
  return [{ label: 'short-period mode ωn', value: fmt(w, 4), unit: `rad/s${typeof z === 'number' ? ` · damping ζ ${fmt(z, 3)}` : ''}` }];
};
/** Nyquist criterion with its two counts in one tile: N counter-clockwise encirclements of −1 must equal P. */
const nyquistTile = (sm) => {
  const ok = getPath(sm, 'margins.nyquist_stable'), P = getPath(sm, 'margins.P'), N = getPath(sm, 'margins.N_ccw');
  if (typeof ok !== 'boolean') return [];
  return [{ label: 'Nyquist criterion', value: ok ? 'met' : 'not met', warn: !ok, long: true,
    unit: typeof P === 'number' && typeof N === 'number' ? `${N} counter-clockwise encirclements of −1 · ${P} unstable open-loop poles` : '' }];
};
/** Monte-Carlo flutter scatter (flutter uq): mean ± one standard deviation against the unperturbed structure, the
 *  5 % / 50 % / 95 % values, how many samples flutter in the sweep (the statistics leave the others out). */
const isNum = (v) => typeof v === 'number' && Number.isFinite(v);
const pm = (m, s, sig = 4) => (isNum(s) ? `${fmt(m, sig)} ± ${fmt(s, 3)}` : fmt(m, sig));
const uqTiles = (sm) => {
  const out = [];
  const n = sm.uq_n_samples, nf = sm.uq_n_flutter, ns = sm.uq_n_stable;
  const mean = sm.flutter_speed_mean, nom = sm.flutter_speed_nominal;
  if (isNum(mean)) {
    out.push({ label: 'flutter speed, mean ± spread', value: pm(mean, sm.flutter_speed_std), unit: 'm/s', hl: true,
      sub: isNum(nom) ? `mean ${mean >= nom ? '+' : '−'}${fmt(Math.abs(100 * (mean / nom - 1)), 2)} % vs the nominal structure` : '',
      help: 'Mean and standard deviation (±) of the flutter speed over the random samples that flutter inside the speed sweep (true airspeed at the run density).' });
  } else {
    out.push({ label: 'flutter speed', value: 'no sample flutters in the sweep', long: true, hl: true, link: { href: '#analysis', text: 'extend the velocity sweep' } });
  }
  if (isNum(nom)) out.push({ label: 'flutter speed, nominal structure', value: fmt(nom, 5), unit: 'm/s',
    sub: `${isNum(sm.flutter_freq_nominal) ? `at ${fmt(sm.flutter_freq_nominal, 4)} Hz · ` : ''}no scatter (the PK result)` });
  const p05 = sm.flutter_speed_p05, p50 = sm.flutter_speed_p50, p95 = sm.flutter_speed_p95;
  if (isNum(p05) && isNum(p95)) out.push({ label: '5 % · median · 95 % values', value: `${fmt(p05, 4)} · ${isNum(p50) ? fmt(p50, 4) : '–'} · ${fmt(p95, 4)}`, unit: 'm/s', long: true,
    sub: `5 % of the samples flutter below ${fmt(p05, 4)} m/s${isNum(sm.flutter_speed_min) && isNum(sm.flutter_speed_max) ? ` · lowest ${fmt(sm.flutter_speed_min, 4)}, highest ${fmt(sm.flutter_speed_max, 4)} m/s` : ''}` });
  if (isNum(n) && isNum(nf)) {
    const left = isNum(ns) && ns > 0;
    out.push({ label: 'samples that flutter', value: `${nf} of ${n}`, warn: left || undefined,
      sub: left ? `${ns} stay stable up to the highest speed and are left out of the statistics (they read low)` : 'every sample flutters inside the speed sweep',
      alert: left ? { text: `${ns} of ${n} samples did not flutter below the highest speed of the sweep. The flutter-speed statistics leave them out, so they read low.`,
        act: 'Edit sweep', fix: { key: 'velocities' }, hint: 'Raise the end of the velocity sweep so every sample flutters, then run again.' } : undefined });
  }
  if (isNum(sm.flutter_freq_mean)) out.push({ label: 'flutter frequency, mean ± spread', value: pm(sm.flutter_freq_mean, sm.flutter_freq_std), unit: 'Hz' });
  if (isNum(sm.divergence_speed_eas_mean)) out.push({ label: 'divergence speed (EAS), mean ± spread', value: pm(sm.divergence_speed_eas_mean, sm.divergence_speed_eas_std), unit: 'm/s',
    sub: isNum(sm.uq_n_divergence) && isNum(n) ? `${sm.uq_n_divergence} of ${n} samples diverge in the sweep` : '' });
  const sc = [isNum(sm.uq_stiffness_cov) ? `stiffness ${fmt(100 * sm.uq_stiffness_cov, 3)} %` : '', isNum(sm.uq_frequency_cov) ? `each frequency ${fmt(100 * sm.uq_frequency_cov, 3)} %` : ''].filter(Boolean);
  if (sc.length) out.push({ label: 'scatter put in (1 standard deviation)', value: sc.join(' · '), long: true,
    sub: [typeof sm.uq_distribution === 'string' ? `${sm.uq_distribution} factors` : '', isNum(sm.uq_seed) ? `random seed ${sm.uq_seed}` : ''].filter(Boolean).join(' · '),
    help: noteText(sm.uq_note) || undefined });
  return out;
};
/** Controller synthesis (ase synthesis): first unstable speed without and with the designed controller, the closed
 *  loop at the design speed, the speed band it keeps stable, the design (method, weights) and the largest gain. */
const SYN_METHOD = { lqr: 'LQR', lqg: 'LQG', hinf: 'H-infinity' };
const synthTiles = (sm) => {
  const out = [];
  const help = 'First speed of the sweep where a root of the system stops decaying (real part ≥ 0): flutter, or divergence for a non-oscillating root.';
  const vo = sm.V_f_open, vc = sm.V_f_closed, inc = sm.V_f_increase_pct;
  out.push({ label: 'instability speed · without controller', value: isNum(vo) ? fmt(vo, 5) : 'none in the sweep', unit: isNum(vo) ? 'm/s' : '', help,
    sub: noteText(sm.V_f_open_note) });
  out.push({ label: 'instability speed · with controller', value: isNum(vc) ? fmt(vc, 5) : 'none in the sweep', unit: isNum(vc) ? 'm/s' : '', hl: true, help,
    sub: [isNum(inc) ? `${inc >= 0 ? '+' : '−'}${fmt(Math.abs(inc), 3)} % vs without` : '', noteText(sm.V_f_closed_note)].filter(Boolean).join(' · ') });
  const ok = unJson(sm.closed_stable_at_design);
  if (typeof ok === 'boolean') out.push({ label: 'design speed, with controller', value: ok ? 'stable' : 'unstable', warn: !ok || undefined,
    unit: isNum(sm.design_velocity) ? `at V = ${fmt(sm.design_velocity, 4)} m/s` : '',
    sub: isNum(sm.open_max_re) && isNum(sm.closed_max_re) ? `fastest growth ${fmt(sm.open_max_re, 3)} → ${fmt(sm.closed_max_re, 3)} 1/s (negative = decays)` : '',
    help: 'Largest real part of the roots at the design speed, without → with the controller. A positive value grows (unstable), a negative one decays.' });
  if (isNum(sm.closed_min_damping)) out.push({ label: 'lowest damping ratio, with controller', value: fmt(sm.closed_min_damping, 3),
    sub: 'of the oscillating roots at the design speed' });
  const band = unJson(sm.closed_stable_band);
  if (Array.isArray(band) && band.length === 2) out.push({ label: 'speeds kept stable', value: `${fmt(band[0], 4)} … ${fmt(band[1], 4)}`, unit: 'm/s',
    sub: [unJson(sm.closed_stable_over_sweep) === true ? 'the whole sweep' : 'around the design speed',
      isNum(sm.closed_unstable_speeds) && sm.closed_unstable_speeds > 0 ? `${sm.closed_unstable_speeds} sweep speeds unstable with the controller` : ''].filter(Boolean).join(' · ') });
  const m = String(sm.synthesis_method || '').toLowerCase();
  const w = (v) => valText(unJson(v));
  const extra = m === 'hinf' ? [isNum(sm.gamma) ? `γ ${fmt(sm.gamma, 4)}` : '', isNum(sm.gamma_opt) ? `best reachable ${fmt(sm.gamma_opt, 4)}` : '', isNum(sm.hinf_norm) ? `achieved ${fmt(sm.hinf_norm, 4)}` : '']
    : m === 'lqg' ? [isNum(sm.controller_states) ? `${sm.controller_states} controller states` : ''] : [];
  if (m) out.push({ label: 'design', value: SYN_METHOD[m] || m, unit: isNum(sm.design_velocity) ? `at V = ${fmt(sm.design_velocity, 4)} m/s` : '', long: true,
    sub: [sm.synthesis_q !== undefined ? `sensor weights ${w(sm.synthesis_q)}` : '', sm.synthesis_r !== undefined ? `command weight ${w(sm.synthesis_r)}` : '', ...extra].filter(Boolean).join(' · ') });
  if (isNum(sm.gain_max_abs)) out.push({ label: 'largest gain', value: fmt(sm.gain_max_abs, 4),
    sub: `${isNum(sm.plant_states) ? `${sm.plant_states} states fed back · ` : ''}all gains in Tables` });
  return out;
};
/** Ground vibration test (modal correlation / update): modes matched, frequency errors (before and after a fit), shapes. */
const gvtTiles = (sm) => {
  const out = [], n = sm.gvt_test_modes, p = sm.gvt_pairs;
  const pc = (x) => `${x > 0 ? '+' : x < 0 ? '−' : ''}${fmt(Math.abs(x), 3)}`;
  const upd = isNum(sm.gvt_start_rms_error_percent);
  const rmsHelp = 'Root mean square of the frequency errors over all mode pairs; error = (computed − measured) / measured.';
  const rms = sm.gvt_rms_error_percent, mx = sm.gvt_max_error_percent, mac = sm.gvt_min_mac;
  if (isNum(rms)) out.push(upd ? { label: 'mean frequency error (rms), before → after the fit', value: `${fmt(sm.gvt_start_rms_error_percent, 3)} → ${fmt(rms, 3)}`, unit: '%', hl: true, help: rmsHelp }
    : { label: 'mean frequency error (rms)', value: fmt(rms, 3), unit: '%', hl: true, help: rmsHelp });
  if (isNum(mx)) out.push({ label: 'largest frequency error', value: upd && isNum(sm.gvt_start_max_error_percent) ? `${pc(sm.gvt_start_max_error_percent)} → ${pc(mx)}` : pc(mx), unit: '%', sub: 'positive: the model is too stiff or too light' });
  if (isNum(mac)) out.push({ label: 'lowest shape agreement (MAC)', value: fmt(mac, 3), sub: '1 = the same shape, 0 = unrelated', warn: mac < 0.7 || undefined });
  if (isNum(n)) out.push({ label: 'measured modes matched', value: `${p} of ${n}`, warn: p < n || undefined });
  if (isNum(sm.gvt_models_solved)) out.push({ label: 'models solved for the fit', value: String(sm.gvt_models_solved) });
  return out;
};
/** Tiles of `entries` under one heading (tileBlocks: a minor group is folded). */
/** Load survey: cases trimmed, limit and gust load factors, largest root bending and stress with their cases. */
function surveyTiles(sm) {
  const n = sm.n_cases, ok = sm.n_trimmed, out = [];
  if (isNum(n)) {
    out.push({ label: 'flight cases trimmed', value: `${ok} of ${n}`, hl: true, warn: ok < n || undefined,
      alert: ok < n ? { text: `${n - ok} of ${n} flight cases could not be trimmed and are not in the envelope: the table of the flight cases gives the reason.` } : undefined });
  }
  const v = sm.vn;
  if (v && isNum(v.n_max)) out.push({ label: 'limit load factors', value: `${fmt(v.n_max, 3)} / ${fmt(v.n_min, 3)}`, sub: 'maneuver envelope' });
  if (v && isNum(v.gust_load_factor_VC)) out.push({ label: 'gust load factor at V_C', value: fmt(v.gust_load_factor_VC, 3), sub: [Array.isArray(v.altitudes_m) ? `at ${fmt(v.altitudes_m[0], 5)} m` : isNum(v.altitudes_m) ? `at ${fmt(v.altitudes_m, 5)} m` : '', isNum(v.n_max) && v.gust_load_factor_VC > v.n_max ? 'above the maneuver limit' : ''].filter(Boolean).join(' · ') });
  const e = (sm.root_envelope || {}).Mx;
  if (e && isNum(e.max)) out.push({ label: 'largest root bending Mx', value: fmt(e.max, 5), unit: 'N m', sub: `case ${e.max_case}` }, { label: 'smallest root bending Mx', value: fmt(e.min, 5), unit: 'N m', sub: `case ${e.min_case}` });
  const w = sm.max_stress;
  if (w && isNum(w.stress)) out.push({ label: 'largest stress', value: fmt(w.stress / 1e6, 4), unit: 'MPa', sub: `${w.group || ''} ${w.element} · case ${w.case}` });
  if (w && isNum(w.margin_of_safety)) out.push(marginTile(w.margin_of_safety, w.stress_allowable));
  return out;
}
const marginTile = (m, allow) => ({ label: 'margin of safety', value: fmt(m, 3), warn: m < 0 || undefined, sub: isNum(allow) ? `allowable ${fmt(allow / 1e6, 4)} MPa` : '', help: 'Allowable stress over the largest element stress, minus one. Below zero the stress is above the allowable.',
  alert: m < 0 ? { text: 'The largest element stress is above the allowable stress.' } : undefined });
/** Element stresses of a response over time: the instant and the run of the largest one, and what it is measured from. */
function historyStress(sm) {
  const s = sm.element_stress, r = stressTiles(sm).filter((x) => x.label !== 'largest displacement');
  if (!r.length) return [];
  const turbulence = isNum(s.U_sigma), fixed = s.max_stress_fixed_controls;
  r[0].sub = [r[0].sub, turbulence ? 'U_σ × RMS' : isNum(s.t) ? `at t = ${fmt(s.t, 4)} s` : '', s.run || '',
    s.total ? 'trimmed flight + response' : 'without the steady flight', isNum(fixed) ? `fixed controls ${fmt(fixed / 1e6, 4)} MPa` : ''].filter(Boolean).join(' · ');
  if (s.basis) r[0].help = String(s.basis);
  return r;
}
/** Element stresses of the net loads (element_stress). */
function stressTiles(sm) {
  // a trim made of two half models: the side with the larger stress, not the half model alone
  const sides = ['right', 'left'].filter((k) => isNum((sm[`element_stress_${k}`] || {}).max_stress)).sort((a, b) => sm[`element_stress_${b}`].max_stress - sm[`element_stress_${a}`].max_stress);
  const s = sides.length ? sm[`element_stress_${sides[0]}`] : sm.element_stress;
  if (!s || !isNum(s.max_stress)) return [];
  const u = sides.length ? Math.max(...sides.map((k) => sm[`element_stress_${k}`].max_displacement)) : s.max_displacement;
  return [{ label: 'largest element stress', value: fmt(s.max_stress / 1e6, 4), unit: 'MPa', sub: `${s.critical_group || ''} ${s.critical_element}${sides.length ? `, ${sides[0]} side` : ''}` },
    ...(isNum(s.margin_of_safety) ? [marginTile(s.margin_of_safety, s.stress_allowable)] : []),
    ...(isNum(u) ? [{ label: 'largest displacement', value: fmt(u, 3), unit: 'm', sub: 'net loads: air, inertia, applied' }] : [])];
}
/** modal / static: the static solution of the deck's own loads (summary.static, static.txt). */
function staticTiles(sm) {
  const s = sm.static;
  if (!s || typeof s !== 'object') return [];
  const out = [];
  if (isNum(s.max_displacement)) out.push({ label: 'largest displacement', value: fmt(s.max_displacement, 4), unit: 'm', hl: true,
    sub: `grid ${s.max_displacement_grid} · |t1, t2, t3|`, help: 'Largest translation of any grid (basic axes of the deck); Deformed shape draws the whole field.' });
  if (isNum(s.external_work)) out.push({ label: 'external work', value: fmt(s.external_work, 5), unit: 'J', sub: '½ Fᵀu (EXTERNAL WORK of a Nastran .f06)' });
  const r = Array.isArray(s.load_resultant) ? s.load_resultant : [];
  if (r.length === 6 && r.every(isNum)) {
    out.push({ label: 'applied force Fx, Fy, Fz', value: r.slice(0, 3).map((x) => fmt(x, 4)).join(', '), unit: 'N', long: true, sub: 'resultant of the load set' });
    out.push({ label: 'applied moment Mx, My, Mz', value: r.slice(3).map((x) => fmt(x, 4)).join(', '), unit: 'N m', long: true, sub: 'about the basic origin' });
  }
  if (s.subcase !== undefined) out.push({ label: 'SUBCASE', value: String(s.subcase), sub: `load set ${s.load_set}` });
  return out;
}
/** aero / heating (summary.heating, heating.txt). */
function heatingTiles(sm) {
  const s = sm.heating;
  if (!s || !isNum(s.q_max)) return [];
  const rad = s.wall === 'radiation', at = Array.isArray(s.q_max_at) ? s.q_max_at.map((x) => fmt(x, 3)).join(', ') : '';
  return [{ label: 'largest heat flux', value: fmt(s.q_max / 1e3, 4), unit: 'kW/m²', hl: true, sub: `${s.q_max_part}, at x, y, z ${at} m`, help: 'Largest value at the box centres; edges and noses are given apart.' },
    ...(rad ? [{ label: 'hottest wall', value: fmt(Math.max(s.Tw_max, s.Tw_stagnation || 0), 4), unit: 'K', hl: true, sub: 'radiates the heat it takes up' }] : []),
    ...(isNum(s.q_stagnation) ? [{ label: 'hottest edge or nose', value: fmt(s.q_stagnation / 1e3, 4), unit: 'kW/m²', sub: `${s.q_stagnation_part}${rad ? `, ${fmt(s.Tw_stagnation, 4)} K` : ''}` }] : []),
    { label: 'heat taken up', value: fmt(s.heat_rate / 1e3, 4), unit: 'kW', sub: 'all surfaces and bodies of the model' },
    { label: 'total temperature', value: fmt(s.total_temperature, 4), unit: 'K', sub: `speed ${fmt(s.velocity, 4)} m/s, dynamic pressure ${fmt(s.dynamic_pressure / 1e3, 4)} kPa` }];
}
/** Element stresses of the deck loads: the displacement is in the static tiles (the stress tiles' one says "net loads"). */
const staticStress = (sm) => stressTiles(sm).filter((x) => x.label !== 'largest displacement');
/** Matched filter: the largest value of each load. */
const matchedTiles = (sm) => Object.entries(sm.matched_filter || {}).filter(([, v]) => v && isNum(v.peak)).slice(0, 6).map(([n, v], i) => ({
  label: `${signalName(n).name}, largest`, value: `±${fmt(v.peak, 5)}`, unit: unitOf(n), hl: i === 0,
  sub: (isNum(v.peak_open) ? `fixed controls ±${fmt(v.peak_open, 5)} · ${changeWords(v.reduction)}` : 'increment about the 1 g load')
    + (isNum(v.peak_nonlinear) ? ` · with the nonlinear elements ${fmt(v.peak_nonlinear, 5)}` : '') + limitedWords(v.peak_limited, sm) }));
/** What the "limited" results contain: the actuator limits, the nonlinear elements of the control law, or both. */
export const limitedBy = (sm) => noteText((sm || {}).limited_by) || 'actuator limits';
/** The peak with the limits, behind the linear one. */
const limitedWords = (x, sm) => (isNum(x) ? ` · with ${limitedBy(sm)} ${fmt(x, 5)}` : '');
/** Nonlinear elements (nonlinearN) in a gust, transient or closed-loop response: the largest deflection of each element
 *  next to the linear model, its load, and the motion that is left after the last load. */
function elementTiles(sm) {
  const rows = unJson(sm.element_response);
  if (!Array.isArray(rows)) return [];
  const out = [], far = (...x) => x.filter(isNum).reduce((a, v) => (a === null || Math.abs(v) > Math.abs(a) ? v : a), null);
  for (const r of rows.slice(0, 4)) {
    const all = isNum(r.envelope_max), d = all ? far(r.envelope_max, r.envelope_min) : far(r.max, r.min);
    const f = all ? far(r.load_envelope_max, r.load_envelope_min) : far(r.load_max, r.load_min);
    if (d === null) continue;
    out.push({ label: `“${r.name}”, largest deflection`, value: fmt(d, 4), unit: r.unit || '', help: [noteText(sm.element_events_note), noteText(sm.element_note)].filter(Boolean).join('. '),
      sub: [all ? 'over all gusts' : `linear model ${fmt(far(r.max_linear, r.min_linear), 4)}`, f === null ? '' : `load ${fmt(f, 4)} ${r.load_unit || ''}`,
        noteText(sm.element_case), r.after_load === 'decays' ? 'dies out after the load' : ''].filter(Boolean).join(' · ') });
    if (r.after_load && r.after_load !== 'decays') {
      const grows = r.after_load === 'grows', a = isNum(r.after_load_amplitude_limit) ? r.after_load_amplitude_limit : r.after_load_amplitude;
      out.push({ label: `“${r.name}”, motion left after the load`, value: grows ? 'grows' : isNum(a) ? `±${fmt(a, 4)}` : cellWord('after_load', r.after_load),
        unit: grows || !isNum(a) ? '' : `${r.unit || ''}${isNum(r.after_load_frequency) ? ` at ${fmt(r.after_load_frequency, 4)} Hz` : ''}`, warn: true, sub: grows ? '' : r.after_load,
        alert: grows ? undefined : { text: `The motion of “${r.name}” does not die out after the load: a limit cycle remains in the gap or friction of the element.`, info: true } });
    }
  }
  return out;
}
/** '−22.5 %' from a reduction 1 − closed / open. */
const changeWords = (r) => (isNum(r) ? `${r >= 0 ? '−' : '+'}${fmt(Math.abs(100 * r), 3)} %` : '');
/** ASE force: the largest station loads with the control law, next to fixed controls. */
const aseForceTiles = (sm, ctx = {}) => {
  const o = (sm.force || {}).outputs;
  if (!o || typeof o !== 'object') return [];
  const rows = Object.entries(o).filter(([, d]) => d && isNum(d.closed) && isNum(d.open));
  const at = (d) => (isNum(d.t_closed) ? ` at t = ${fmt(d.t_closed, 3)} s` : '');
  const loads = rows.filter(([n]) => LOAD_RE.test(n) && !(/\.(mdm|mam)$/.test(n) && o[n.replace(/\.\w+$/, '.fsm')]));
  const out = loads.slice(0, 6).map(([n, d], i) => { const m = n.match(LOAD_RE); return { label: `${COMP[m[2]] || signalName(n).name}, peak`, group: stationGroup(sm, m[1], ctx),
    value: fmt(d.closed, 5), unit: `${unitOf(n, ctx.units)}${at(d)}`, hl: i === 0, sub: `fixed controls ${fmt(d.open, 5)} · ${changeWords(d.reduction)}${limitedWords(d.limited, sm)}` }; });
  const sen = listOf(sm.sensors);
  for (const [n, d] of rows.filter(([n]) => sen.includes(n)).slice(0, 2)) out.push({ label: `sensor ${n}, peak`, value: fmt(d.closed, 4), unit: `${unitOf(n, ctx.units)}${at(d)}`, sub: `fixed controls ${fmt(d.open, 4)} · ${changeWords(d.reduction)}${limitedWords(d.limited, sm)}` });
  return out;
};
/** How an actuator is reported (flaap/launcher/ase_routes.py act_peaks): [peak key, rate key, demand key, word, unit, rate unit].
 *  A control surface in degrees, a force effector in N, N m or, for a load on the modes, without a unit. */
export const ACT_FORMS = [['deflection_peak_deg', 'rate_peak_deg_s', 'demand_peak_deg', 'deflection', 'deg', 'deg/s'],
  ['force_peak_N', 'rate_peak_N_s', 'demand_peak_N', 'force', 'N', 'N/s'], ['moment_peak_Nm', 'rate_peak_Nm_s', 'demand_peak_Nm', 'moment', 'N m', 'N m/s'],
  ['load_peak', 'rate_peak', 'demand_peak', 'load on the modes', '', '1/s']];
/** The largest deflection (force) and rate of each actuator (ase force; matched filter: over the worst gusts). */
const actuatorUseTiles = (sm) => {
  const a = sm.actuator_use, out = new Map();
  if (!a || typeof a !== 'object') return [];
  const put = (n, d, r, form) => { const x = out.get(n) || { d: 0, r: 0, form }; x.d = Math.max(x.d, d || 0); x.r = Math.max(x.r, r || 0); out.set(n, x); };
  for (const [k, v] of Object.entries(a)) {
    if (!v || typeof v !== 'object') continue;
    const own = ACT_FORMS.find((f) => f[0] in v);
    if (own) put(k, v[own[0]], v[own[1]], own);
    else for (const c of Object.keys(v)) { const f = ACT_FORMS.find((x) => c.endsWith(`_${x[0]}`)); if (f) { const n = c.slice(0, -f[0].length - 1); put(n, v[c], v[`${n}_${f[1]}`], f); } }
  }
  return [...out].map(([n, x]) => ({ label: `${n}, largest ${x.form[3]}`, value: fmt(x.d, 4), unit: x.form[4], sub: `largest rate ${fmt(x.r, 4)} ${x.form[5]} · ${sm.actuator_limits ? 'without the limits' : 'limits not applied'}` }));
};
/** A rigid-body root that grows over minutes, below the band of the turbulence: one quiet tile. */
const slowRootTile = (sm) => {
  const c = noteText(sm.slow_root_closed) || noteText(sm.slow_root_open), m = String(c || '').match(/real part ([\d.e+-]+) 1\/s, time to double ([\d.e+-]+) s/);
  return m ? [{ label: 'slow rigid-body root', value: `doubles in ${fmt(Number(m[2]), 3)} s`, long: true, sub: 'below the band of the turbulence: the loads are not affected', help: c }] : [];
};
/** Nonlinear elements of the control law: the share of the time a limit or a dead band acts, and the largest values. */
const lawTiles = (sm) => Object.entries(sm.law_nonlinear && typeof sm.law_nonlinear === 'object' ? sm.law_nonlinear : {}).filter(([, f]) => f && typeof f === 'object').slice(0, 6).map(([n, f]) => {
  const share = isNum(f.time_share), io = `largest input ${fmt(f.input_peak, 3)}`;
  return { label: `“${n}”, ${f.type === 'limit' ? 'at its limit' : f.type === 'deadband' ? 'inside the dead band' : 'largest output'}`, value: share ? fmt(100 * f.time_share, 3) : fmt(f.output_peak, 4), unit: share ? '% of the time' : '',
    sub: `${io}${share ? ` · largest output ${fmt(f.output_peak, 3)}` : ''}`, help: noteText(sm.law_nonlinear_note) };
});
/** Actuator limits: how much of the response each actuator spends at its limit; then the nonlinear control elements. */
function limitTiles(sm) {
  const a = sm.actuator_limits;
  return [...(a && typeof a === 'object' ? actuatorLimitTiles(a) : []), ...lawTiles(sm)];
}
function actuatorLimitTiles(a) {
  return Object.entries(a).filter(([, f]) => f && typeof f === 'object' && !Array.isArray(f)).map(([n, f]) => ({
    label: `${n} at its limit`, ...(isNum(f.limited_time) ? { value: fmt(f.limited_time, 3), unit: `s (${fmt(100 * (f.limited_time_share || 0), 3)} % of the record)` } : { value: fmt(100 * (f.limited_time_share || 0), 3), unit: '% of the time' }), warn: f.limited_time_share > 0 || undefined,
    sub: (() => { const [p, q, c, , u, w] = ACT_FORMS.find((x) => x[0] in f) || ACT_FORMS[0]; return `command ${fmt(f[c], 3)} ${u} · reached ${fmt(f[p], 3)} ${u}, ${fmt(f[q], 3)} ${w}`; })(),
    alert: f.limited_time_share > 0 ? { text: `The ${n} actuator is at its ${(ACT_FORMS.find((x) => x[0] in f) || ACT_FORMS[0])[3]} or rate limit during part of the response: the limited curves show what is left of the control.`, info: true } : undefined }));
}
const inGroup = (group, ...entries) => (sm, c) => entries.flatMap((e) => (typeof e === 'function' ? e(sm, c) : entryTiles(e, sm))).map((x) => ({ ...x, group }));
export const TILES = {
  // the mode tiles already count the modes (mode 1..6, "+N more"): a separate count only without the frequency list
  modal: { correlation: [gvtTiles, structInfo], update: [gvtTiles, structInfo],
    static: [staticTiles, staticStress, structInfo],
    '*': [modesAll, (sm) => (Array.isArray(sm.frequencies_hz) || typeof sm.nmodes !== 'number' ? [] : [{ label: 'modes', value: String(sm.nmodes) }]), structInfo] },
  aero: {
    heating: [heatingTiles],
    // the load case's coefficients first; its dimensional forces and the derivatives folded under their headings (Q83)
    '*': [elasticaTiles, aeroCase, t('CL', 'load_case.CL', (sm) => (sm.elastica ? 'rigid wing' : ''), { hl: true, sub: srefWords }), dragTiles,
      t('Cm', 'load_case.Cm', (sm) => `about x = ${fmt(sm.x_ref, 4)} m`), t('L / D', 'load_case.L_over_D'),
      t('span efficiency e', 'load_case.span_efficiency'), t('Cl roll', 'load_case.Cl_roll'),
      inGroup({ id: 'forces', title: 'Forces and moments of the load case', minor: true },
        t('lift', 'load_case.lift_N', 'N'), t('drag', 'load_case.drag_N', 'N'), t('pitch moment', 'load_case.pitch_moment_Nm', 'N m'), t('roll moment', 'load_case.roll_moment_Nm', 'N m')),
      inGroup({ id: 'derivs', title: 'Derivatives and zero-α values', minor: true },
        t('CL_alpha', 'derivatives.CL_alpha_per_rad', '1/rad'), t('aero centre x_ac', 'derivatives.x_ac', 'm'),
        t('alpha zero lift', 'derivatives.alpha_zero_lift_deg', 'deg'), controlDerivs, jigTiles)],
  },
  flutter: { gaf: GAF, uq: [uqTiles, modesCompact], '*': FLUTTER },
  tsd: {
    gaf: GAF,
    flutter: [critTiles, flowFileTiles, t('mean-flow alpha', 'tsd_alpha_deg', 'deg'), t('mean-flow CL', 'tsd_CL'), t('mean flow converged', 'tsd_mean_converged'), sonicHeldTile, staticShapeTiles, layerTiles,
      VDIV, rfa, modesCompact],
    '*': [tsdCase, t('converged', 'converged'), t('iterations', 'iterations'), t('Cp min', 'cp_min'), t('critical Cp*', 'cp_star'),
      t('supersonic points', 'n_supersonic'), t('thickness profile', 'thickness'), t('camber', 'camber'), staticShapeTiles, layerTiles],
  },
  uvlm: {
    flutter: FLUTTER,
    steady: [t('CL_alpha', 'CL_alpha_per_rad', '1/rad', { hl: true }),
      t('span efficiency e', 'span_efficiency'), t('aero centre x_ac', 'x_ac', 'm'), t('aspect ratio', 'aspect_ratio'),
      t('reference area', 's_ref', 'm²', { sub: (sm) => SREF_BASIS[sm.s_ref_basis] || '' }), t('reference chord', 'c_ref', 'm'), t('panels', 'n_panels')],
    impulsive: [t('CL final', 'CL_final', '', { hl: true, sub: srefWords }), t('CL steady (VLM)', 'CL_steady_vlm'), t('CL final / steady', 'CL_final_over_steady'),
      t('CD final', 'CD_final'), t('CDi steady (VLM)', 'CDi_steady_vlm'), t('Cm final', 'Cm_final')],
    // which cycles the harmonic values come from (cycles_*): the last N of the cycles run, and who set the count
    harmonic: [t('CL 1st harmonic amplitude', 'CL_1st_harmonic_amplitude', '', { hl: true, sub: (q) => (typeof q.cycles_run === 'number' && typeof q.cycles_used_for_harmonic === 'number'
      ? `from the last ${fmt(q.cycles_used_for_harmonic, 3)} of ${fmt(q.cycles_run, 3)} motion cycles run${typeof q.cycles_asked === 'number' && q.cycles_asked !== q.cycles_run ? ` (${fmt(q.cycles_asked, 3)} asked)` : ''}${q.cycles_set_by === 'ncycles' ? ' · count from Number of cycles' : q.cycles_set_by ? ' · count from the simulation end time' : ''}` : '') }), t('CL 1st harmonic phase', 'CL_1st_harmonic_phase_deg',
      (q) => (q.harmonic_phase_reference ? `deg vs the ${q.harmonic_phase_reference} displacement` : 'deg (reference not in this file: run it again)'),
      { help: 'Phase of the first harmonic of CL against the prescribed motion (plunge h0 sin ωt, or pitch); positive = CL leads the motion (vlm_routes.py). Runs older than the harmonic_phase_reference key do not say which motion.' }),
      t('CL mean', 'CL_mean'), t('Cm 1st harmonic amplitude', 'Cm_1st_harmonic_amplitude'),
      // CT = −CD: one tile, the thrust coefficient, with the drag sign said once
      t('CT mean (last cycle)', 'CT_mean_last_cycle', 'thrust coefficient = −CD mean')],
    gust: [t('peak ΔCL (gust)', 'dCL_gust_peak', '', { hl: true }), t('time of peak', 't_peak', 's'), t('peak Δlift', 'dL_gust_peak', 'N'),
      // flaap takes ΔMy at the time of the ΔCL peak (vlm_routes), not the peak of ΔMy itself
      // V22: the moment's reference point, and the largest |ΔMy| (which the chart shows) beside the value at the ΔCL peak
      t('Δ pitch moment at that time', 'dMy_gust_peak', 'N m · at the ΔCL peak', { sub: (q) => [typeof q.x_ref === 'number' ? `about x = ${fmt(q.x_ref, 4)} m` : '',
        typeof q.dMy_gust_max === 'number' ? `largest ${fmt(q.dMy_gust_max, 4)} N m${typeof q.t_dMy_max === 'number' ? ` at t = ${fmt(q.t_dMy_max, 3)} s` : ''}` : ''].filter(Boolean).join(' · ') }),
      t('CL at peak', 'CL_at_peak')],
  },
  gust: {
    matched_filter: [matchedTiles, t('gust intensity U_σ', 'U_sigma', 'm/s'), stability, rfa],
    discrete: [gustCritical, gustFactors, historyStress, elementTiles, stability, rfa, totalStationPeaks, netStationPeaks, stationLoads('peak')],
    continuous: [t('gust intensity U_σ', 'U_sigma', 'm/s', { hl: true }), gustFactors, historyStress, stability, rfa, designIncrement],
    '*': [gustCritical, gustFactors, stability, rfa, totalStationPeaks, netStationPeaks, stationLoads('peak')],
  },
  trim: {
    survey: [surveyTiles, modesCompact],
    static: [t('angle of attack', 'alpha_deg', 'deg', { hl: true }), trimControl, trimMinimum, hingeTiles,
      // a lateral trim (equations Fy, Mx, Mz) has no vertical balance: its nz is the unread default, not a result
      (sm) => (/Fz/.test(String(sm.equations || 'Fz')) ? entryTiles(t('load factor nz', 'nz'), sm) : []),
      t('sideslip', 'beta_deg', 'deg'),
      t('roll rate', 'roll_rate_deg_s', 'deg/s', { sub: (sm) => (isNum(sm.pb_2V) && sm.pb_2V !== 0 ? `pb/2V = ${fmt(sm.pb_2V, 5)}` : '') }), t('trim residual', 'residual', '', { sig: 2 }), trimCondition, trimWeight, trimForces, trimDrag, trimStationTiles, trimRootLoads, trimLoads,
      stressTiles, t('trim solution', 'trim_solution', '', { long: true })],
    derivatives: [t('static margin · rigid', 'static_margin_rigid', '% c_ref', { hl: true, scale: 100, sig: 3 }),
      t('static margin · restrained', 'static_margin_restrained', '% c_ref', { scale: 100, sig: 3, sub: 'held at the reference point, no inertia relief' }),
      t('static margin · unrestrained', 'static_margin_unrestrained', '% c_ref', { scale: 100, sig: 3, sub: 'free-flying, inertia relief' }),
      t('neutral point x · rigid', 'neutral_point_rigid', 'm', { sig: 4 }), t('neutral point x · unrestrained', 'neutral_point_unrestrained', 'm', { sig: 4, sub: 'free-flying, inertia relief' }),
      t('divergence q · restrained', 'q_divergence_restrained', 'Pa', { none: 'none', sub: 'held at the reference point, no inertia relief' }), t('divergence q · unrestrained', 'q_divergence_unrestrained', 'Pa', { none: 'none', sub: 'free-flying, inertia relief' }),
    ],
    divergence: [t('divergence speed', 'V_divergence', 'm/s', { hl: true, none: 'none at any speed', noneSub: DIV_NONE }),
      t('divergence dynamic pressure', 'q_divergence', 'Pa', { none: 'none' })],
    control: [t('reversal speed', 'V_reversal', 'm/s', { hl: true, none: 'no reversal' }), t('reversal dynamic pressure', 'q_reversal', 'Pa', { none: 'none' }),
      t('control effectiveness', 'response.effectiveness', (sm) => `${sm.effectiveness_output || ''} at V = ${fmt(getPath(sm, 'response.velocity'), 4)} m/s`,
        { sub: (sm) => [unJson(sm.effectiveness_velocity_given) === false ? 'no speed given: the middle of the speed sweep (set a speed for your own)' : '',
          sm.control_roll_effectiveness_note && sm.effectiveness_output !== 'roll' ? 'half model: roll effectiveness needs the antisymmetric half or the full model' : ''].filter(Boolean).join(' · ') }),
      // one tile for the control and its deflection; the lifts are at the effectiveness speed, said so
      t('control deflection', 'response.deflection_deg', (sm) => `deg · ${sm.control || ''}`),
      t('flexible lift', 'response.lift_N', (sm) => `N at V = ${fmt(getPath(sm, 'response.velocity'), 4)} m/s`),
      t('rigid lift', 'response.lift_rigid_N', 'N'), t('divergence speed', 'V_divergence', 'm/s', { none: 'none at any speed', noneSub: DIV_NONE })],
    loads: [t('load factor nz', 'nz', '', { hl: true }), t('angle of attack', 'alpha_deg', 'deg'), t('lift (flexible)', 'lift', 'N', { sub: liftRatio }),
      t('lift (rigid)', 'lift_rigid', 'N'), t('divergence dynamic pressure', 'q_divergence', 'Pa', { none: 'none' }),
      stressTiles, netLoads, trimStationTiles, nodalBalance, loadFile],
  },
  maneuver: {
    '*': [(sm, c) => (sm.nose_down && typeof sm.nose_down === 'object' ? checkedBoth(sm, c) : [
      ...entryTiles(nzDown(sm) ? t('lowest load factor nz', 'min_nz', '', { hl: true }) : t('peak load factor nz', 'peak_nz', '', { hl: true }), sm), ...entryTiles(t('peak angle of attack', 'peak_alpha_deg', 'deg'), sm),
      ...entryTiles(t('peak pitch rate', 'peak_q_deg_s', 'deg/s'), sm), ...(controlPeaks(sm).length ? controlPeaks(sm) : entryTiles(t('peak control deflection', 'peak_control_deg', 'deg'), sm)), ...lateralTiles(sm), ...finalNz(sm)]),
    historyStress, shortPeriod, stability, totalStationPeaks,
    (sm, c) => (sm.nose_down && typeof sm.nose_down === 'object' ? [] : peakLoads(sm, c)), rfa],
  },
  freeplay: {
    describing_function: [t('linear flutter speed (K = K_h)', 'V_f_linear', 'm/s', { hl: true }), t('flutter speed with K = 0', 'V_f0', 'm/s'),
      lcoFrom, rfa],
    // V15 / U38: the response in words; a mean of 1e-6 of the amplitude is round-off, shown as 0
    time: [t('response', 'lco.kind', '', { hl: true, words: { lco: 'limit cycle (LCO)', decaying: 'decays', decay: 'decays', growing: 'grows (unstable)', diverging: 'grows (unstable)', steady: 'steady' },
      sub: (sm) => (typeof getPath(sm, 'lco.V') === 'number' ? `at V = ${fmt(getPath(sm, 'lco.V'), 4)} m/s` : ''),
      alert: (_v, sm) => { const n = getPath(sm, 'lco.decay_note'); return typeof n === 'string' && n ? { text: n } : null; } }),
    // a decayed response has no limit cycle: its leftover amplitude and frequency are not results
    (sm, c) => (getPath(sm, 'lco.kind') === 'decay' ? [] : [t('LCO amplitude', 'lco.amplitude_deg', 'deg', { sub: (sm) => `rotation at the freeplay (hinge)${typeof sm.delta0_deg === 'number' ? ` · gap δ0 = ${fmt(sm.delta0_deg, 3)} deg` : ''}` }), t('LCO frequency', 'lco.freq_hz', 'Hz'),
      t('LCO mean', 'lco.mean_deg', 'deg', { zeroBelow: (sm) => 1e-4 * Math.abs(Number(getPath(sm, 'lco.amplitude_deg')) || 0) })].flatMap((e) => entryTiles(e, sm))), rfa],
    bifurcation: [bifurcation],
  },
  ase: {
    margins: [aseCutMargins, t('closed loop stable', 'margins.closed_loop_stable', '', { hl: true, warn: (v) => v === false, alert: unstableLoop }),
      t('gain margin, upper', 'margins.gm_upper_db', 'dB', { none: 'none (no upper limit)', help: 'How far the loop gain may rise before the closed loop goes unstable. none: raising the gain never destabilizes this loop.' }),
      t('gain margin, lower', 'margins.gm_lower_db', 'dB', { none: 'none (no lower limit)', help: 'How far the loop gain may drop (negative dB) before the closed loop goes unstable. An open-loop unstable plant (P > 0) needs enough gain to stay stable, so too little gain is unstable too. Read it at the phase crossover marked on the Bode phase plot (Curves).' }),
      t('phase margin', 'margins.pm_deg', (sm) => (typeof getPath(sm, 'margins.w_pm') === 'number' ? `deg at ${hzOfW(getPath(sm, 'margins.w_pm'))}` : 'deg'), { none: 'none' }),
      nyquistTile,
      aseVfSide],
    statespace: [stateSpaceTiles, t('plant', 'plant'), t('aero states', 'aero_states'), t('round-trip error (file vs model)', 'statespace.roundtrip_rel_error', '', { sig: 3 }), rfa],
    // tabulated Q, no RFA: the fit error of the state-space model built alongside says nothing about these speeds
    flutter_freq: [aseFreq],
    mimo_margins: [aseMimo, rfa],
    response: [aseResponse, elementTiles, limitTiles, stability, rfa],
    turbulence: [aseTurbulence, aseVfSide, slowRootTile, rfa],
    force: [aseForceTiles, historyStress, lateralTiles, elementTiles, limitTiles, actuatorUseTiles, aseVfSide, stability, completeness, storeTiles, rfa],
    matched_filter: [matchedTiles, elementTiles, limitTiles, t('turbulence intensity U_σ', 'turbulence_level.U_sigma', 'm/s'), actuatorUseTiles, aseVfSide, slowRootTile, rfa],
    flutter_suppression: [aseVf, aseIncrease, aseFreqs],
    synthesis: [synthTiles],
    gla: [glaTiles, elementTiles, limitTiles, aseVfSide, stability],
  },
  whirl: {
    airframe: [(sm, c) => critTiles(Object.fromEntries(Object.entries(sm).filter(([k]) => k !== 'whirl_rpm')), c), whirlRpmTiles, whirlDirTile, whirlMapTiles],
    // the rotor's trim state and its uncoupled frequencies: folded under one heading (Q83)
    '*': [(sm, c) => (sm.whirl_rpm ? [] : critTiles(sm, c)), whirlRpmTiles,
      (sm) => (sm.whirl_direction ? [whirlDir('whirl direction', sm.whirl_direction)] : []),
      (sm, c) => inGroup({ id: 'rotor', minor: true, title: 'Rotor state',
        where: typeof getPath(sm, 'rotor.velocity') === 'number' ? `trimmed at V = ${fmt(getPath(sm, 'rotor.velocity'), 4)} m/s` : '' }, whirlRotor)(sm, c)],
  },
  transient: {
    '*': [totalStationPeaks, transientPeaks, historyStress, controlPeaks, lateralTiles, elementTiles, stability, completeness, storeTiles],
  },
};
for (const k of Object.keys(TILES.ase)) TILES.ase[k].push(effectorCompleteness);

/** Is this run a flutter-type analysis (always shows a flutter tile)? */
export function isFlutterRun(model, mode) {
  return (model === 'flutter' && mode !== 'gaf') || (['tsd', 'uvlm'].includes(model) && mode === 'flutter') || model === 'whirl';
}

function entryTiles(e, sm) {
  const raw = getPath(sm, e.key);
  if (raw === undefined) return [];
  const v = unJson(raw);
  const sub = typeof e.sub === 'function' ? e.sub(sm) : e.sub;
  if (v === null) return e.none ? [{ label: e.label, value: e.none, hl: e.hl, long: e.long, help: e.help, sub: e.noneSub || sub }] : [];
  if (typeof v === 'object') return [];
  const unit = typeof e.unit === 'function' ? e.unit(sm) : e.unit;
  // words: a code word of the file in words ("lco" -> "limit cycle (LCO)"); zeroBelow: a round-off value shown as 0
  const tiny = typeof v === 'number' && e.zeroBelow ? Math.abs(v) < e.zeroBelow(sm) : false;
  const value = tiny ? '0' : typeof v === 'number' ? fmt(v * (e.scale || 1), e.sig || 5) : e.words && typeof v === 'string' && e.words[v] ? e.words[v] : valText(v);
  return [{ label: e.label, value, unit, hl: e.hl, long: e.long, help: e.help, sub: tiny ? [sub, `round-off (${fmt(v, 2)})`].filter(Boolean).join(' · ') : sub, warn: e.warn ? e.warn(v) : false, alert: e.alert ? e.alert(v, sm) : null }];
}

/** Tiles for a results.txt `res`; ctx: {vmax, derived, units, method}. Returns {tiles, known} (known = a table exists). */
export function summaryTiles(res, ctx = {}) {
  const sm = res.summary || {};
  const tab = TILES[res.model];
  const list = tab ? (tab[res.mode] || tab['*']) : null;
  const c = { ...ctx, flutterRun: isFlutterRun(res.model, res.mode), method: ctx.method || res.mode, model: res.model };
  if (list) {
    const tiles = [];
    for (const e of list) tiles.push(...(typeof e === 'function' ? e(sm, c) : entryTiles(e, sm)));
    // a response still growing at the end of the window: its peaks, the critical gradient and the load ranges are
    // the window's last values, so their tiles say so (and none of them is highlighted as the design value)
    const grows = sm.response_growth === 'growing' || (sm.response_growth === undefined && sm.response_decayed === false);
    if (grows) {
      for (const t of tiles) {
        if (!t || t.warn || !/peak|critical|max|min|±/i.test(String(t.label || ''))) continue;
        // U86: "end-of-window" only when the outputs really peak at the end of the record (response_growth_observed)
        t.sub = `${t.sub ? `${t.sub} · ` : ''}${unJson(sm.response_growth_observed) === false ? 'not a design value (the model is unstable at this flight point)' : 'end-of-window value, not a design value'}`;
        t.hl = false;
      }
    }
    return { tiles, known: true };
  }
  // unknown route / mode: critical points, then plain numeric / boolean / short text top-level values
  const tiles = critTiles(sm, c);
  for (const [k, v] of Object.entries(sm)) {
    if (tiles.length >= 12) break;
    if (k === 'n_boxes' || k === 'frequencies_hz') continue;
    if (typeof v === 'number' || typeof v === 'boolean') tiles.push({ label: k.replace(/_/g, ' '), value: valText(v) });
  }
  tiles.push(...modesCompact(sm));
  return { tiles, known: false };
}

// ---------------------------------------------------------------- tables
const isRec = (v) => Array.isArray(v) && v.length > 0 && v.every((x) => x && typeof x === 'object' && !Array.isArray(x));
const isMatrix = (v) => Array.isArray(v) && v.length > 0 && v.every((r) => Array.isArray(r) && r.every((x) => typeof x === 'number' || x === null));

/** <table.grid> from column names and rows of cells. */
export function gridTable(columns, rows, { maxRows = 500, units = [] } = {}) {
  const tbl = el('table.grid.rtable');
  // a column is left-aligned when its non-empty cells are all text (names, yes/no); numbers and 'none' stay right-aligned
  const isTxt = columns.map((_, j) => { const v = rows.map((r) => r[j]).filter((x) => x !== null && x !== undefined); return v.length > 0 && v.every((x) => typeof x !== 'number'); });
  tbl.append(el('tr', {}, columns.map((c, j) => el('th' + (isTxt[j] ? '.txt' : ''), { text: units[j] ? `${c} [${units[j]}]` : c }))));
  for (const r of rows.slice(0, maxRows)) {
    tbl.append(el('tr', {}, r.map((x, j) => el('td' + (isTxt[j] ? '.txt' : '.num') + (isTxt[j] && String(x).length > 24 ? '.long' : ''), { text: valText(x, 6) }))));
  }
  if (rows.length > maxRows) tbl.append(el('tr', {}, el('td.dim', { colspan: columns.length, text: `… ${rows.length - maxRows} more rows (Files view has the full text)` })));
  return tbl;
}
export function matrixTable(rows, opts) {
  const n = Math.max(...rows.map((r) => r.length));
  return gridTable(['', ...Array.from({ length: n }, (_, j) => `c${j + 1}`)], rows.map((r, i) => [i + 1, ...r]), opts);
}

const SIGNAL_COL = { peak: 'peak |value|', peak_time: 'time of peak [s]', peak_frequency_hz: 'peak frequency [Hz]', max: 'max', min: 'min', final: 'final', critical_H: 'worst gust gradient H [m]',
  design_increment: 'design increment Ā × U_σ [unit]', A_bar: 'Ā = rms per 1 m/s gust rms [unit per m/s]', N0: 'N0, zero crossings [1/s]', N0_hz: 'N0, mean zero-crossing rate [Hz]', peak_loads: 'peak |value|' };   // runner.py: max |value| over time

// ---------------------------------------------------------------- plain column / row names of summary tables
const COL_LABEL = {
  input_peak: 'largest input', output_peak: 'largest output', linear_gain: 'gain in linear analyses', time_share: 'share of the time at the limit / in the dead band',
  K_nom: 'nominal stiffness', K_outer: 'outer stiffness', K_gap: 'stiffness in the gap', load_unit: 'unit of the load', steady_load: 'load, steady flight', steady_deflection: 'deflection, steady flight',
  max_linear: 'max, linear model', min_linear: 'min, linear model', load_max: 'load, max', load_min: 'load, min', load_max_linear: 'load, max, linear model', load_min_linear: 'load, min, linear model',
  after_load: 'motion after the load', after_load_amplitude: 'amplitude left', after_load_amplitude_limit: 'amplitude it tends to', after_load_frequency: 'frequency left [Hz]',
  envelope_max: 'max over all gusts', envelope_min: 'min over all gusts', load_envelope_max: 'load, max over all gusts', load_envelope_min: 'load, min over all gusts', envelope_critical_H: 'gust gradient H of the largest [m]',
  test_mode: 'measured mode', test_hz: 'measured [Hz]', model_mode: 'computed mode', model_hz: 'computed [Hz]', error_percent: 'frequency error [%]',
  start_error_percent: 'error before the fit [%]', start_mac: 'MAC before the fit', test_damping: 'measured damping ratio', change_percent: 'change [%]', agreement: 'agreement (COMAC)',
  rfa_k: 'reduced frequency k', rfa_fit_error_k: 'RFA fit error (relative)', rfa_fit_range_k: 'RFA fit range k',
  velocity: 'speed [m/s]', V_tas: 'speed TAS [m/s]', V_eas: 'speed EAS [m/s]', eas: 'speed EAS [m/s]', freq_hz: 'frequency [Hz]', f_hz: 'frequency [Hz]',
  k: 'reduced frequency k', dg_dV: 'dg/dV [s/m]', density: 'density [kg/m³]', altitude: 'altitude [m]', mach: 'Mach', mach_flight: 'flight Mach',
  span: 'span [m]', area: 'area [m²]', aspect_ratio: 'aspect ratio', aspect_ratio_basis: 'AR basis', taper: 'taper',
  sweep_le_deg: 'sweep LE [deg]', sweep_c4_deg: 'sweep c/4 [deg]', sweep_te_deg: 'sweep TE [deg]', dihedral_deg: 'dihedral [deg]',
  mac: 'MAC [m]', x_mac_le: 'x MAC LE [m]', y_mac: 'y MAC [m]', incidence_deg: 'incidence [deg]', twist_root_deg: 'twist root [deg]',
  twist_tip_deg: 'twist tip [deg]', mean_line_root: 'mean line root', mean_line_tip: 'mean line tip', twist_axis: 'twist axis',
  n_z: 'load factor nz', nz: 'load factor nz', alpha_deg: 'angle of attack [deg]', q_deg_s: 'pitch rate [deg/s]', theta_deg: 'pitch angle [deg]',
  CL0: 'CL0 (α = 0)', Cm0: 'Cm0 (α = 0)', CDi_alpha0: 'CDi (α = 0)', alpha_zero_lift_deg: 'zero-lift angle [deg]', Cm_zero_lift: 'Cm at zero lift',
  CDi_zero_lift: 'CDi at zero lift',
  V_from: 'from [m/s]', V_to: 'to [m/s]', from_is_sweep_start: 'from = first swept speed', to_is_sweep_end: 'to = last swept speed',
  A_from: 'amplitude at from', A_to: 'amplitude at to', f_from_hz: 'frequency at from [Hz]', f_to_hz: 'frequency at to [Hz]', A_unit: 'amplitude unit',
  pm_deg: 'phase margin [deg]', gm_upper_db: 'gain margin upper [dB]', gm_lower_db: 'gain margin lower [dB]', w_gm: 'ω at gain margin [rad/s]', w_pm: 'ω at phase margin [rad/s]', f_gm: 'frequency at gain margin [Hz]', f_pm: 'frequency at phase margin [Hz]',
  P: 'open-loop unstable poles', N_ccw: 'CCW encirclements', nyquist_stable: 'Nyquist stable', closed_loop_stable: 'closed loop stable',
  Abar_open: 'Ā open loop', Abar_closed: 'Ā closed loop', design_open: 'design load open', design_closed: 'design load closed',
  N0_closed_hz: 'N0 closed loop [Hz]', k_extrap: 'k extrapolated (1 = yes)', g_slope: 'dg/dV [s/m]', reduction: 'reduction (1 − closed/open)',
  // gust load alleviation rows (gla.rows; gla_note under the table says which cut each column is)
  H: 'gust gradient H [m]', Mx_open: 'station peak |Mx| open [N m]', Mx_closed: 'station peak |Mx| closed [N m]', Mx_reduction: 'Mx reduction (1 − closed/open)', Mx_reduction_pct: 'station Mx reduction [%]',
  Fz_open: 'station peak |Fz| open [N]', Fz_closed: 'station peak |Fz| closed [N]', cut_Mx_open_max: 'wing root cut Mx open max [N m]',
  cut_Mx_open_min: 'wing root cut Mx open min [N m]', cut_Mx_closed_max: 'wing root cut Mx closed max [N m]', cut_Mx_closed_min: 'wing root cut Mx closed min [N m]',
  // freeplay time-marching check (summary.time_marching, ext_routes.py): B24
  V: 'V [m/s]', A_tm_deg: 'LCO amplitude of the freeplay rotation, time marching [deg]', A1_tm_deg: '1st-harmonic amplitude, time marching [deg]',
  f_tm_hz: 'LCO frequency, time marching [Hz]', A_df_deg: 'LCO amplitude of the freeplay rotation, describing function [deg]', f_df_hz: 'LCO frequency, describing function [Hz]',
  // the same with harmonic balance (harmonic_routes.py): one row per speed and element
  A_tm_m: 'LCO amplitude, time marching [m]', A_hb_deg: 'LCO amplitude, harmonic balance [deg]', A_hb_m: 'LCO amplitude, harmonic balance [m]',
  mean_tm_deg: 'middle of the motion, time marching [deg]', mean_hb_deg: 'middle of the motion, harmonic balance [deg]',
  mean_tm_m: 'middle of the motion, time marching [m]', mean_hb_m: 'middle of the motion, harmonic balance [m]',
  f_hb_hz: 'LCO frequency, harmonic balance [Hz]', start: 'time marching started from', A_deg: 'amplitude [deg]', A_m: 'amplitude [m]',
  t_s: 'compute time [s]',
  // control_roll_effectiveness (runner.py trim control, full model; rolling moment right wing down +)
  roll_rigid_Nm_per_deg: 'rolling moment, rigid [N m/deg]', roll_flexible_Nm_per_deg: 'rolling moment, flexible [N m/deg]',
  roll_effectiveness: 'roll effectiveness (flexible / rigid)', V_reversal: 'reversal speed [m/s]',
};
/** V14: words for coded cell values of summary tables (the amplitude unit, the response kind). */
const CELL_WORDS = { A_unit: { delta0: 'A/δ0 (multiples of the freeplay δ0)', deg: 'deg' },
  kind: { lco: 'limit cycle (LCO)', decay: 'decays', decaying: 'decays', growing: 'still growing', diverged: 'still growing' } };
const cellWord = (k, v) => (CELL_WORDS[k] && typeof v === 'string' && CELL_WORDS[k][v.toLowerCase()]) || v;
/** Notes printed under a generic summary table: [summary key of the note, ...]. */
const TABLE_NOTES = { 'gla.rows': ['gla_note'], element_response: ['element_case', 'element_events_note', 'element_note', 'element_gust_note'], elements: ['element_flutter_note'], lco_ranges: ['lco_instability_note'], law_nonlinear: ['law_nonlinear_note'] };
/** Plain label of a summary column / row name: the table above, else underscores to spaces and a unit from the suffix.
 *  Called as columns.map(plainCol), so the third argument is the whole column list: next to a measured mode `mac` is the
 *  shape agreement of two modes, next to a wing planform it is the mean aerodynamic chord. */
export function plainCol(c, _i, all) {
  const s = String(c);
  if (s === 'mac' && Array.isArray(all) && all.includes('test_mode')) return 'shape agreement (MAC)';
  if (COL_LABEL[s]) return COL_LABEL[s];
  const u = [[/_deg$/, 'deg'], [/_hz$/i, 'Hz'], [/_deg_s$/, 'deg/s'], [/_Nm$/, 'N m'], [/_N$/, 'N'], [/_kw$/i, 'kW'], [/_pa$/i, 'Pa']].find(([re]) => re.test(s));
  if (u) return `${s.replace(u[0], '').replace(/_/g, ' ')} [${u[1]}]`;
  return /^[A-Z]/.test(s) ? s : s.replace(/_/g, ' ');     // coefficient names (CL_alpha, Cm_q) keep their underscores
}
const plainRecords = (arr0, opts) => {
  // loop frequencies in Hz like the tiles and the Bode / σ plots (Q64); the file keeps ω in rad/s
  const arr = arr0.map((r) => (r && typeof r === 'object' && ('w_gm' in r || 'w_pm' in r)
    ? Object.fromEntries(Object.entries(r).map(([k, x]) => (k === 'w_gm' || k === 'w_pm' ? [`f_${k.slice(2)}`, typeof x === 'number' ? x / (2 * Math.PI) : x] : [k, x]))) : r));
  const cols = [];
  for (const r of arr) for (const k of Object.keys(r)) if (!cols.includes(k)) cols.push(k);
  // a text column with one value on every row (aspect-ratio basis "panel and mirror image") wraps into a tall
  // narrow cell on each row: it is said once under the table instead
  const same = arr.length > 1 ? cols.filter((k, i) => i && arr.every((r) => typeof r[k] === 'string' && r[k] === arr[0][k])) : [];
  const keep = cols.filter((k) => !same.includes(k));
  const tbl = gridTable(keep.map(plainCol), arr.map((r) => keep.map((k) => unJson(cellWord(k, r[k])))), opts);
  return same.length ? withNote(tbl, same.map((k) => `${plainCol(k)}: ${cellWord(k, arr[0][k])} (every row)`).join(' · ')) : tbl;
};
/** Plain titles of summary entries that become tables. */
const TITLE = { law_nonlinear: 'Nonlinear elements of the control law', siso_margins: 'Margins per loop (one at a time)', margins_vs_V: 'Loop margins over the speed', time_marching: 'Time marching', 'turbulence.outputs': 'Turbulence RMS per output', 'force.outputs': 'Largest values with fixed controls and with the control law', geometry: 'Planform geometry (per surface)', final: 'Final state', peak_loads: 'Peak loads', root_loads: 'Root loads',
  per_surface: 'Loads per surface', 'gla.rows': 'Gust load alleviation per gust gradient H [m] (open / closed loop)', 'nose_down.final': 'Final state · nose-down check', 'nose_down.peak_loads': 'Peak loads · nose-down check',
  control_roll_effectiveness: 'Roll effectiveness of every control (at the speed of the tiles above)', lco_ranges: 'Speed ranges with a stable LCO', lco_turning_points: 'Speeds at which a limit cycle starts or ends (turning points)',
  'lco.elements': 'Response of each nonlinear element', elements: 'Nonlinear elements', element_response: 'Motion and load of each nonlinear element',
  peak_linear: 'Largest values of the linear model (nonlinear elements at their outer stiffness)',
  lco_ranges_no_friction: 'Speed ranges with a stable LCO, the same element without its friction' };
const cap = (s) => s.charAt(0).toUpperCase() + s.slice(1);
export const titleOf = (path) => TITLE[path] || (TITLE[path.split('.')[0]] ? `${TITLE[path.split('.')[0]]} · ${path.split('.').slice(1).join(' · ').replace(/_/g, ' ')}` : '')
  || path.replace(/\./g, ' · ').replace(/_/g, ' ');
/** Note line under a table. */
const withNote = (node, ...notes) => el('div', {}, node, ...notes.filter(Boolean).map((n) => el('div.desc.small', { text: n })));

// ---------------------------------------------------------------- flutter tables (crossings, branches, Newton boundary, participation)
const BOUNDARY_ROWS = [['V_tas', 'flutter speed TAS', 'm/s'], ['V_eas', 'flutter speed EAS', 'm/s'], ['f_hz', 'frequency', 'Hz'], ['k', 'reduced frequency k', ''],
  ['q', 'dynamic pressure', 'Pa'], ['density', 'density', 'kg/m³'], ['altitude', 'altitude', 'm'], ['mach', 'Mach (aerodynamic)', ''],
  ['mach_flight', 'Mach (flight)', ''], ['converged', 'converged', ''], ['iterations', 'iterations', ''], ['residual', 'residual', '']];

// ---------------------------------------------------------------- whirl flutter tables (airframe route)
const WHIRL_COUPLING = { rotor: 'rotor aero only', wing: 'wing aero only', coupled: 'wing + rotor aero' };
const WHIRL_MATRIX = { K_moment_angle: 'moment stiffness K (N m/rad)', C_moment_rate: 'moment damping C (N m s/rad)',
  K_force_angle: 'force stiffness (N/rad)', C_force_rate: 'force damping (N s/rad)', C_force_velocity: 'force vs. velocity (N s/m)',
  C_moment_velocity: 'moment vs. velocity (N s/m)' };
/** Aerodynamic stiffness and damping of one rotor (sm.whirl_derivatives): rows and columns by their motion. A model with
 *  wing modes and blade motions has nine of them, so it starts folded. */
function whirlMatrices(sm, out) {
  const d = sm.whirl_derivatives;
  if (!d || typeof d !== 'object') return;
  const raw = unJson(d.names), names = (Array.isArray(raw) ? raw : String(raw || '').split(',')).map((x) => plainMotion(String(x).trim()));
  const angles = names.every((n) => ['pitch', 'yaw', 'roll'].includes(n));
  for (const [key, what, unit] of [['K_aero', 'stiffness', 'N m/rad'], ['C_aero', 'damping', 'N m s/rad']]) {
    const m = unJson(d[key]);
    if (!isMatrix(m) || m.length !== names.length) continue;
    const small = 1e-7 * Math.max(...m.flat().map((x) => Math.abs(x || 0)));       // round-off of the azimuth average
    const cut = (x, s) => (typeof x === 'number' && Math.abs(x) < s ? 0 : x);
    const q = unJson(d.Q0), ql = Array.isArray(q) ? q : String(q ?? '').split(',').map(Number);
    const q0 = key === 'K_aero' && ql.length === names.length && ql.every(Number.isFinite) ? ql : null;
    out.push({ title: `Aerodynamic ${what} of the rotor`, paths: ['whirl_derivatives'], open: names.length <= 3,
      node: withNote(gridTable([key === 'K_aero' ? 'load on / per motion of' : 'load on / per rate of', ...names, ...(q0 ? ['steady load'] : [])],
        m.map((r, i) => [names[i], ...r.map((x) => cut(x, small)), ...(q0 ? [cut(q0[i], small)] : [])])),
        `At V = ${fmt(d.velocity, 4)} m/s. ${angles ? `Unit ${unit}.` : `Unit ${unit} between angles; a wing mode (q1, q2, ...) is in its modal coordinate.`}`) });
  }
}
const plainMotion = (n) => ({ flap_a: 'flap, sine', flap_b: 'flap, cosine', flap_0: 'flap, collective', lag_a: 'lag, sine', lag_b: 'lag, cosine', lag_0: 'lag, collective', rotor_speed: 'rotor speed' }[n] || n.replace(/_/g, ' '));

/** Unsteady derivatives of trim / derivatives (sm.derivatives_dynamic) with what each one is per. */
function dynamicDerivatives(sm, out) {
  const d = sm.derivatives_dynamic;
  if (!d || typeof d !== 'object') return;
  const OF = { CL: 'lift', Cm: 'pitching moment', CY: 'side force', Cl: 'rolling moment', Cn: 'yawing moment' };
  const PER = { alphadot: ['rate of angle of attack', 'α̇ c/2V'], q: ['pitch rate', 'q c/2V'], q_plus_alphadot: ['pitch rate + rate of angle of attack', 'both rates equal, c/2V'],
    betadot: ['rate of sideslip', 'β̇ b/2V'], p: ['roll rate', 'p b/2V'], r: ['yaw rate', 'r b/2V'] };
  const rows = Object.entries(d).map(([n, x]) => {
    const m = n.match(/^(CL|Cm|CY|Cl|Cn)_(.+)$/);
    if (!m) return [n, x, '', ''];
    const p = PER[m[2]] || [`rate of ${m[2].replace(/dot$/, '').replace(/_/g, ' ')}`, `δ̇ ${m[1] === 'CL' || m[1] === 'Cm' ? 'c' : 'b'}/2V`];
    return [n, x, `${OF[m[1]]} from ${p[0]}`, p[1]];
  });
  out.push({ title: 'Unsteady derivatives, rigid aircraft', paths: ['derivatives_dynamic', 'dynamic_k'],
    node: withNote(gridTable(['derivative', 'value', 'meaning', 'per unit of'], rows),
      `Harmonic motion at reduced frequency k = ${fmt(sm.dynamic_k, 3)}. c: reference chord, b: span.`) });
}
function whirlTables(sm, out) {
  whirlMatrices(sm, out);
  const tags = ['rotor', 'wing', 'coupled'].filter((g) => sm[`flutter_whirl_${g}`] && typeof sm[`flutter_whirl_${g}`] === 'object');
  if (tags.length) {
    const rows = tags.map((g) => {
      const v = sm[`flutter_whirl_${g}`];
      const conv = sm[`flutter_whirl_${g}_converged`];
      return [WHIRL_COUPLING[g], typeof v.velocity === 'number' ? v.velocity : null, typeof v.freq_hz === 'number' ? v.freq_hz : null,
        v.name ? String(v.name) : null, v.whirl_direction ? String(v.whirl_direction) : null, conv === false ? 'no' : conv === true ? 'yes' : null];
    });
    out.push({ title: 'Whirl flutter by coupling', paths: [], open: true,
      node: withNote(gridTable(['coupling', 'flutter speed [m/s]', 'frequency [Hz]', 'unstable branch', 'whirl direction', 'PK roots converged'], rows),
        'whirl direction: sense of the whirling of the unstable mode (backward = against the rotor spin)') });
  }
  // rotors: the columns an engineer reads (the rest stays in the raw values)
  const wa = sm.whirl_airframe;
  const rot = wa && typeof wa === 'object' ? unJson(wa.rotors) : null;
  if (Array.isArray(rot) && rot.length && rot.every((r) => r && typeof r === 'object')) {
    const f3 = (v) => (Array.isArray(v) ? v.map((x) => (typeof x === 'number' ? +x.toFixed(4) : x)).join(', ') : v ?? null);
    const cols = [['name', 'rotor'], ['node', 'node'], ['position', 'hub position [m]'], ['axis', 'shaft axis'], ['radius', 'radius [m]'], ['blades', 'blades'],
      ['rpm', 'speed [rpm]'], ['tip_speed', 'tip speed [m/s]'], ['polar_inertia', 'polar inertia [kg m²]'], ['mount', 'mount stiffness [N m/rad]']].filter(([k]) => rot.some((r) => r[k] !== undefined));
    const info = [['coupling', 'aero coupling'], ['symmetry', 'symmetry'], ['mirror_sense', 'rotation of the mirrored rotor']]
      .filter(([k]) => wa[k] !== undefined && wa[k] !== 'none').map(([k, l]) => `${l}: ${wa[k]}`).join(' · ');
    out.push({ title: `Rotors (${rot.length})`, paths: ['whirl_airframe'], open: true,
      node: withNote(gridTable(cols.map((c) => c[1]), rot.map((r) => cols.map(([k]) => f3(r[k])))), info) });
  }
  // hub derivatives: one small table per coupling and rotor instead of six matrices
  for (const key of Object.keys(sm).filter((k) => /^whirl_derivatives_/.test(k))) {
    const d = sm[key];
    if (!d || typeof d !== 'object') continue;
    const tag = key.replace('whirl_derivatives_', '');
    const done = [];
    for (const [rotor, rv] of Object.entries(d)) {
      if (!rv || typeof rv !== 'object') continue;
      const mats = Object.keys(WHIRL_MATRIX).filter((k) => isMatrix(unJson(rv[k])));
      if (!mats.length) continue;
      const axes = String(rv.axes || '').match(/(pitch|yaw)/g) || ['pitch', 'yaw'];
      const entries = unJson(rv[mats[0]]).flatMap((r, i) => r.map((_, j) => [i, j]));
      const cols = ['derivative', ...entries.map(([i, j]) => `${axes[i] || i + 1} / ${axes[j] || j + 1}`)];
      const rows = mats.map((k) => [WHIRL_MATRIX[k], ...entries.map(([i, j]) => unJson(rv[k])[i][j])]);
      const spec = [['velocity', 'speed', 'm/s'], ['rpm', 'rotor speed', 'rpm'], ['collective_deg', 'collective', 'deg'], ['thrust', 'thrust', 'N'], ['torque', 'torque', 'N m']]
        .filter(([k]) => typeof rv[k] === 'number').map(([k, l, u]) => `${l} ${fmt(rv[k], 4)} ${u}`);
      out.push({ title: `Hub derivatives · ${rotor} · ${WHIRL_COUPLING[tag] || tag}`, paths: [key],
        node: withNote(gridTable(cols, rows), `row / column: ${axes.join(', ')} (rotor axes, about the pivot)`, spec.join(' · ')) });
      done.push(rotor);
    }
  }
}
/** notices / warnings of results.txt as warning-strip entries: the message as text, the code (CFG-MESH-003) in the tooltip. */
export function noticeAlerts(sm, model = '', opt = {}) {
  // the DLM kmax rule is written for a flutter search; on a load / response route a notice-level mesh check is a note
  const flutterRun = !model || /^(flutter|tsd|uvlm|freeplay|whirl)$/.test(model);
  const out = [];
  const mesh = new Map();          // one panel-count entry per surface and key (the largest count asked for)
  const sat = [];
  let machSaid = false, lostSaid = false;
  for (const key of ['notices', 'warnings']) {
    let v = unJson((sm || {})[key]);
    if (typeof v === 'string' && v && v !== 'none') v = [v];
    if (!Array.isArray(v) || !v.every((x) => typeof x === 'string')) continue;
    for (const x of v) {
      if (key === 'warnings' && /not design (values|loads)/i.test(x) && (sm.response_growth === 'growing' || sm.response_growth_open === 'growing' || sm.response_decayed === false)) continue;
      // the poor-RFA warning is the RFA tile's alert, with the refit's lag count as its action (U96); a page without
      // that tile (opt.rfaTile false) keeps the warning here
      if (key === 'warnings' && /rational-function fit (of the aerodynamics is poor|has a growing root)/i.test(x) && typeof sm.rfa_fit_error === 'number' && opt.rfaTile !== false) continue;
      // one badly fitted element: the artificial root it goes with is already the RFA tile's alert
      // the tile "static completeness" says the same, with the button
      if (key === 'warnings' && /modes(?: of the model)? carry [\d.]+ % of the static deflection energy/.test(x) && (sm.static_completeness || sm.effector_static_completeness) && opt.tiles) continue;
      // the branch switches come from the flutter files, unconverged roots from the speed tile: each said once
      if (key === 'warnings' && opt.jumps && /frequency jumps \(branch switched roots\)/.test(x)) continue;
      if (/^\d+ PK roots? did not converge/.test(x)) {
        if (opt.unconv && key === 'warnings') continue;
        // every speed of the run lies below the lost roots: said once as a note
        const lost = Object.entries(sm).filter(([k, o]) => sm[`${k}_converged`] === false).map(([, o]) => o);
        // not when a branch unstable beyond the table has unconverged roots where it enters it (entry_converged false)
        if (lost.length && lost.every((o) => o && typeof o === 'object' && typeof o.unconverged_from === 'number' && o.unconverged_from > o.velocity)
            && !Object.entries(sm).some(([k, o]) => /^flutter_\w+_unstable_entry$/.test(k) && o && o.entry_converged === false)) {
          if (!lostSaid) out.push({ text: `Some roots above V = ${fmt(Math.min(...lost.map((o) => o.unconverged_from)), 4)} m/s did not converge: the flutter speed below is not affected.`, info: true, details: `${x}.` });
          lostSaid = true;
          continue;
        }
      }
      if (key === 'warnings' && /^RFA: element /.test(x) && sm.rfa_artefact_root && opt.rfaTile !== false) continue;
      // a branch already unstable where it enters the GAF table: the flutter tile says it, with the action
      if (key === 'warnings' && opt.tiles && / is (?:already unstable \(g = [^)]*\) (?:where it enters the GAF table|at the first reduced frequency of the K method)|unstable \(g = [^)]*\) at V = \S+ m\/s on extrapolated GAFs \(.*its PK root did not converge where it enters the GAF table)/.test(x) && Object.keys(sm || {}).some((k) => /^flutter_\w+_unstable_entry$/.test(k))) continue;
      // aero deck cards that this analysis does not take from the deck: a note, the card names behind "details"
      const sk = x.match(/^aero_deck skipped_cards: (.*)$/s);
      if (sk) {
        out.push({ text: 'Some cards of the aero deck are not used (sweep, dynamic and output cards): the flight conditions are those of this case.', info: true, details: `Not used: ${sk[1]}.` });
        continue;
      }
      // the solver's Mach statement of each flutter method (mach_note) is the Mach line's "details": not a second line
      if (/^(?:[^:]{0,60}: )?flutter at [\d.]+ m\/s is Mach [\d.]+ in flight\b/i.test(x) && flutterMethods(sm).some((m) => typeof (sm[`flutter_${m}`] || {}).mach_note === 'string')) continue;
      // several flutter solutions of one run (whirl with and without the wing / rotor aerodynamics): one line for all
      if (/^(?:[^:]{0,60}: )?flutter at [\d.]+ m\/s is Mach [\d.]+ in flight\b/i.test(x)) {
        const at = Object.entries(sm).filter(([k, o]) => /^flutter_\w+$/.test(k) && o && typeof o === 'object' && typeof o.mach_note === 'string'
          && typeof o.flight_mach === 'number' && typeof o.aero_mach === 'number');
        if (at.length > 1 && at.every(([, o]) => o.aero_mach === at[0][1].aero_mach)) {
          if (!machSaid) {
            const ms = at.map(([, o]) => o.flight_mach), lo = fmt(Math.min(...ms), 2), hi = fmt(Math.max(...ms), 2);
            out.push({ text: `The aerodynamics are computed at Mach ${fmt(at[0][1].aero_mach, 3)}, but the flutter speeds are Mach ${lo === hi ? lo : `${lo} to ${hi}`} in flight: not matched points. Set the Mach number near the flutter speed and run again.`,
              details: at.map(([, o]) => `${o.mach_note}.`).join('\n\n') });
          }
          machSaid = true;
          continue;
        }
      }
      // a preflight message copied into the run's warnings reads "config: CFG-SYM-002: ..." (code still to the tooltip)
      const mt = x.match(/^(?:config:\s*|Before the run:\s*)?([A-Z]+-[A-Z]+-\d+):\s*(.*)$/s);
      const text = mt ? mt[2] : x, code = mt ? mt[1] : '';
      // DLM mesh checks (CFG-MESH-001 / 003: nchord, 002: nspan): one short line per surface with its verdict, the
      // count to set as the action, the solver's sentence behind "details"
      // a mesh notice that says which count meets the rule asks for nothing more when the same surface already has a
      // line (it goes behind that line's details, B90); alone it stays a grey note (sat, after the loop)
      const sm0 = /^CFG-MESH-00[123]$/.test(code) && text.match(/^surface (.+?): /);
      const satis = /\bsatisf(?:y|ies) the rule\b/i.test(text);
      if (sm0 && satis) { sat.push({ surf: sm0[1], code, text }); continue; }
      const ms = /^CFG-MESH-00[123]$/.test(code) && !/\bsatisf(?:y|ies) the rule\b|\bno action (?:is )?needed\b/i.test(text) && text.match(/^surface (.+?): /);
      const need = text.match(/\b(nchord|nspan) >= (\d+)/);
      if (ms && need) {
        const surf = ms[1], k = need[1], n = Number(need[2]), id = `${surf}|${k}`;
        const kmax = text.match(/for kmax ([\d.eE+-]+)/);
        const what = k === 'nchord' ? `too few chordwise panels${kmax ? ` for k up to ${kmax[1]}` : ''}` : 'panels too wide for their chord (aspect ratio)';
        const verdict = key === 'warnings' ? 'the aerodynamic forces are not converged, so the result may be off'
          : flutterRun ? 'the result is usable; a finer mesh confirms it' : 'a finer mesh checks the higher-frequency part of the aerodynamic forces';
        const prev = mesh.get(id);
        if (prev && prev.fix.value >= n) { prev.details += `\n\n${code}: ${text}`; continue; }
        const a = { text: `Surface ${surf}: ${what}: ${verdict}.`, code, act: `${k === 'nchord' ? 'Chordwise' : 'Spanwise'} panels ${n}`, info: key !== 'warnings' && !flutterRun,
          fix: { key: k, value: n, surface: surf }, hint: `Set ${k === 'nchord' ? 'the chordwise' : 'the spanwise'} panels of surface ${surf} to ${n} and run again.`,
          details: `${prev ? `${prev.details}\n\n` : ''}${code}: ${text}` };
        if (prev) Object.assign(prev, a); else { mesh.set(id, a); out.push(a); }
        continue;
      }
      // a notice that ends by saying the case already meets the rule, or that only says what flaap chose (one spline per
      // surface of a T-tail), asks for nothing: a note, not a warning
      out.push({ text, code, info: /\bsatisf(?:y|ies) the rule\b|\bno action (?:is )?needed\b|\bspline per surface\b/i.test(text)
        || (key === 'notices' && /rigid-body modes \(free-flying model|\bFLAAP solves the full model\b/.test(text)) });
    }
  }
  for (const n of sat) {
    const host = [...mesh.values()].find((a) => a.fix.surface === n.surf);
    if (host) host.details += `

${n.code}: ${n.text}`; else out.push({ text: n.text, code: n.code, info: true });
  }
  return out;
}
function specialTables(sm, { vSweep = null } = {}) {
  const out = [];
  const methods = flutterMethods(sm);
  // structural modes: frequency, branch name, in use, divergence shape
  const fr = unJson(sm.frequencies_hz);
  const freqs = Array.isArray(fr) ? fr : typeof fr === 'number' ? [fr] : null;
  if (freqs && freqs.length && freqs.every((x) => typeof x === 'number' || x === null)) {
    const part = methods.map((m) => sm[`flutter_${m}_participation`]).find((p) => p && Array.isArray(unJson(p.modes)));
    const dv = sm.divergence_mode && typeof sm.divergence_mode === 'object' && !Array.isArray(sm.divergence_mode) ? sm.divergence_mode : null;
    let names = part ? unJson(part.modes) : dv ? Object.keys(dv) : null;
    if (!names || names.length !== freqs.length) names = null;
    const use = unJson(sm.modes_in_use);
    const inUse = Array.isArray(use) && use.every((x) => typeof x === 'number') ? use : null;
    const showNames = names && names.some((n, i) => String(n).replace(/\s+/g, '') !== `mode${i + 1}`);
    const cols = ['mode', ...(showNames ? ['name'] : []), 'frequency [Hz]', ...(inUse ? ['in use'] : [])];
    const rows = freqs.map((f, i) => [i + 1, ...(showNames ? [String(names[i])] : []), f, ...(inUse ? [inUse.includes(i + 1)] : [])]);
    out.push({ title: `Structural modes (${freqs.length})`, open: false, node: gridTable(cols, rows), paths: ['frequencies_hz', ...(inUse ? ['modes_in_use'] : [])] });
    // the static divergence mode belongs to the divergence result, not to the list of structural modes
    if (dv && names) {
      // V4: divergence is static (f = 0): the structural frequency only names the mode, in the same cell
      const dvRows = names.map((n, i) => [`${showNames ? String(n) : `mode ${i + 1}`}${typeof freqs[i] === 'number' ? ` (${fmt(freqs[i], 4)} Hz)` : ''}`, typeof dv[n] === 'number' ? dv[n] : null]);
      out.push({ title: 'Divergence mode shape', paths: ['divergence_mode'], open: true,
        node: withNote(gridTable(['structural mode (its frequency)', 'participation'], dvRows),
          'generalized coordinates of the static divergence mode, largest = 1 (sign arbitrary). Modes 3D and ΔCp draw it as "divergence mode".') });
    }
  }
  whirlTables(sm, out);
  dynamicDerivatives(sm, out);
  // loop margins over the speed (B60): speed with its unit, the Nyquist verdict first, and no margins for a loop whose
  // closed loop is unstable (they would read as a safe distance from an instability that has already happened)
  const mv = unJson(sm.margins_vs_V);
  if (isRec(mv) && mv.length && mv.every((r) => 'V' in r)) {
    const num = (x) => (typeof x === 'number' && Number.isFinite(x) ? x : null);
    const keys = ['pm_deg', 'gm_lower_db', 'gm_upper_db'].filter((k) => mv.some((r) => k in r));
    const rows = mv.map((r) => {
      const ok = r.nyquist_stable !== false && r.nyquist_stable !== 'false';
      return [r.V, 'nyquist_stable' in r ? (ok ? 'yes' : 'no: closed loop unstable') : '',
        ...keys.map((k) => (!ok ? '—' : num(r[k]) === null ? 'none' : r[k]))];
    });
    // margins_vs_V_note: which speeds the rows are (the first and the last of the speed list included)
    const vn = noteText(sm.margins_vs_V_note).replace(/\bof velocities\b/g, 'of the speed list');
    out.push({ title: 'Loop margins over the speed', paths: ['margins_vs_V', 'margins_vs_V_note'],
      node: withNote(gridTable(['speed [m/s]', 'closed loop stable (Nyquist)', ...keys.map(plainCol)], rows), vn ? `Rows: ${vn}.` : '',
        'none = the loop has no such crossover (no gain change in that direction destabilizes it). A lower gain margin (negative dB) is how far the loop gain may drop before ' +
        'the closed loop goes unstable: an open-loop unstable plant needs enough gain. — = closed loop already unstable at that speed: no margin.') });
  }
  // crossings of every method in one table: speed, frequency, kind, branch and its structural-mode name
  const cm = methods.filter((m) => isRec(unJson(sm[`flutter_${m}_crossings`])));
  if (cm.length) {
    const recs = cm.flatMap((m) => unJson(sm[`flutter_${m}_crossings`]).map((r) => ({ __m: methodLabel(m), ...r })));
    // V3: one branch column: "mode 2", or "2 (bending)" when the name says more than the number
    for (const r of recs) {
      if (!('mode' in r) && !('name' in r)) continue;
      const nm = r.name == null ? '' : String(unJson(r.name)), md = r.mode == null ? '' : String(unJson(r.mode));
      r.__b = !nm ? md : !md || nm.replace(/\s+/g, '') === `mode${md}` ? nm : `${md} (${nm})`;
      delete r.mode; delete r.name;
    }
    const cols = [['velocity', 'speed [m/s]'], ['freq_hz', 'frequency [Hz]'], ['k', 'reduced frequency k'], ['kind', 'kind'], ['type', 'type'],
      ['direction', 'direction'], ['__b', 'branch'], ['dg_dV', 'dg/dV [s/m]']].filter(([k]) => recs.some((r) => k in r));
    const more = [...new Set(recs.flatMap((r) => Object.keys(r)))].filter((k) => k !== '__m' && !cols.some(([x]) => x === k));
    // V9: a crossing beyond the speeds the run analysed (a K-method point maps its k to any speed) is said in its row
    const out1 = (r) => beyondSweep(r.velocity, vSweep);
    const ext = recs.some(out1) ? [['__x', 'where']] : [];
    const all = [...(cm.length > 1 ? [['__m', 'method']] : []), ...cols, ...more.map((k) => [k, plainCol(k)]), ...ext];
    out.push({ title: cm.length > 1 ? 'Damping crossings (all methods)' : `Damping crossings · ${methodLabel(cm[0])}`, paths: cm.map((m) => `flutter_${m}_crossings`),
      node: withNote(gridTable(all.map((x) => x[1]), recs.map((r) => all.map(([k]) => (k === '__x' ? out1(r) || 'within the speeds analysed' : unJson(r[k]))))),
        crossingNote(cols.map(([k]) => k), recs), ext.length ? sweepNote(vSweep) : '') });
  }
  // Newton boundary: one column per method
  const bm = methods.filter((m) => sm[`flutter_${m}_boundary`] && typeof sm[`flutter_${m}_boundary`] === 'object');
  if (bm.length) {
    const bs = bm.map((m) => sm[`flutter_${m}_boundary`]);
    const rows = BOUNDARY_ROWS.filter(([k]) => bs.some((b) => k in b)).map(([k, lab, u]) => [u ? `${lab} [${u}]` : lab, ...bs.map((b) => (k in b ? unJson(b[k]) : null))]);
    const src = [...new Set(bs.map((b) => b.source).filter(Boolean))];
    out.push({ title: 'Flutter boundary (Newton)', paths: bm.map((m) => `flutter_${m}_boundary`),
      node: withNote(gridTable(['quantity', ...bm.map(methodLabel)], rows), ...src) });
  }
  // mode participation at the flutter point
  for (const m of methods) {
    const p = sm[`flutter_${m}_participation`];
    const modes = p && unJson(p.modes);
    if (!Array.isArray(modes) || !modes.length) continue;
    const col = (k) => { const v = unJson(p[k]); return Array.isArray(v) ? v : []; };
    const fa = col('factor'), am = col('amplitude'), ph = col('phase_deg');
    out.push({ title: `Mode participation at the flutter point · ${methodLabel(m)}`, paths: [`flutter_${m}_participation`], open: m === methods[0],
      node: withNote(gridTable(['mode', 'energy share', 'amplitude', 'phase [deg]'], modes.map((n, i) => [String(n), fa[i] ?? null, am[i] ?? null, ph[i] ?? null])),
        p.pair ? `coupling pair: ${String(p.pair).split('+').join(' + ')}` : '', p.definition ? String(p.definition) : '') });
  }
  // sensitivity ranking
  for (const m of methods) {
    const s = sm[`flutter_${m}_sensitivity`];
    const top = s && unJson(s.top);
    if (!Array.isArray(top) || !top.length) continue;
    out.push({ title: `Flutter sensitivity (largest first) · ${methodLabel(m)}`, paths: [`flutter_${m}_sensitivity`],
      node: withNote(gridTable(['#', 'effect of a 1 % change'], top.map((x, i) => [i + 1, String(x)])),
        typeof s.max_rel_err_V === 'number' ? `checked against ${s.check || 're-solved'} flutter points: largest relative error of V_f ${fmt(s.max_rel_err_V, 3)}` : '') });
  }
  // margin of every method (the tile shows the primary one)
  const mm = methods.filter((m) => sm[`flutter_${m}_margin`] && typeof sm[`flutter_${m}_margin`] === 'object');
  if (mm.length) {
    const ms = mm.map((m) => sm[`flutter_${m}_margin`]);
    const rows = [['flutter speed EAS [m/s]', 'V_flutter'], ['required 1.15 V_D EAS [m/s]', 'required'], ['margin V_f / V_D − 1 [%]', 'margin'], ['compliant', 'compliant']]
      .map(([lab, k]) => [lab, ...ms.map((x) => (typeof x[k] === 'number' && k === 'margin' ? 100 * x[k] : unJson(x[k]) ?? null))]);
    out.push({ title: 'Flutter margin', paths: mm.map((m) => `flutter_${m}_margin`), open: false,
      node: withNote(gridTable(['quantity', ...mm.map(methodLabel)], rows), ...[...new Set(ms.map((x) => x.note).filter(Boolean))]) });
  }
  // where the loads are cut (B36 / B39 / B42 / B52): root_loads is the span cut span01 of the main surface only, the
  // monitor stations cut every lifting surface about their own point, so their numbers differ; the notes say so
  const sref = unJson(sm.station_ref);
  const rl = sm.root_loads_closed || sm.root_loads;
  const cutNotes = ['root_loads_note', 'station_loads_note', 'loads_note'].map((k) => noteText(sm[k])).filter(Boolean);
  if (rl || (sref && typeof sref === 'object') || cutNotes.length) {
    const rows = [];
    if (rl && typeof rl === 'object') rows.push([rootGroup(sm).title, sm.root_loads_closed ? 'root_loads_open / _closed' : 'root_loads', pt3(sm.root_loads_ref) || (typeof rl.y === 'number' ? `y = ${fmt(rl.y, 4)}` : null)]);
    if (sref && typeof sref === 'object' && !Array.isArray(sref)) {
      for (const [n, p] of Object.entries(sref)) rows.push([`Station ${n}`, `${n}.Fx … Mz`, pt3(p) || null]);
    }
    const tbl = rows.length ? gridTable(['load', 'in the result files as', 'cut point = moment reference (x, y, z) [m]'], rows) : el('div');
    out.push({ title: 'Where the loads are cut', open: false, node: withNote(tbl, ...cutNotes),
      paths: ['root_loads_ref', 'root_loads_surfaces', 'station_ref', 'station_loads_note', 'root_loads_note', 'root_loads_def', 'loads_note', 'root_loads_alias'] });
  }
  // root cut loads: closed and open loop side by side (root_loads is only an alias of root_loads_closed, so it is
  // not a third column), rows with their unit
  const rlo = sm.root_loads_open, rlc = sm.root_loads_closed;
  const isObj = (v) => v && typeof v === 'object' && !Array.isArray(v);
  if (isObj(rl)) {
    const cols = isObj(rlc) && isObj(rlo) ? [['closed loop', rlc], ['open loop', rlo]] : [['', rl]];
    const names = [...new Set(cols.flatMap(([, d]) => Object.keys(d)))].filter((n) => cols.some(([, d]) => typeof d[n] === 'number'));
    const rowName = (n) => {
      if (n === 'y') return 'cut at y [m]';
      const m = n.match(/^([FM])([xyz])_(max|min)$/);
      return m ? `${m[1]}${m[2]} ${m[3]} [${m[1] === 'F' ? 'N' : 'N m'}]` : plainCol(n);
    };
    const two = cols.length === 2;
    const rows = names.map((n) => [rowName(n), ...cols.map(([, d]) => (typeof d[n] === 'number' ? d[n] : null)),
      ...(two && n !== 'y' && typeof rlc[n] === 'number' && typeof rlo[n] === 'number' && rlo[n] !== 0 ? [100 * (rlc[n] / rlo[n] - 1)] : two ? [null] : [])]);
    out.push({ title: `${rootGroup(sm).title} loads${two ? ' · closed / open loop' : ''}`, open: false,
      node: gridTable(['load', ...(two ? ['closed loop', 'open loop', 'closed / open − 1 [%]'] : ['value'])], rows),
      paths: ['root_loads', 'root_loads_open', 'root_loads_closed'] });
  }
  // notices / warnings of the run: in the warnings strip (noticeAlerts), not as a table
  for (const key of ['notices', 'warnings']) if (noticeAlerts({ [key]: sm[key] }).length) out.push({ title: '', paths: [key], node: null });
  // jig shape at alpha 0
  if (sm.jig && typeof sm.jig === 'object' && !Array.isArray(sm.jig)) {
    const rows = Object.entries(sm.jig).filter(([k]) => k !== 'note').map(([k, v]) => [plainCol(k), unJson(v)]);
    if (rows.length) out.push({ title: 'Jig shape at α = 0 (incidence, twist, camber)', paths: ['jig'], node: withNote(gridTable(['quantity', 'value'], rows), sm.jig.note ? String(sm.jig.note) : '') });
  }
  return out;
}

/** Tables to show under the tiles: summary arrays of records (margins_vs_V, time_marching, ...), dicts of
 *  numbers over the same keys (per-signal peak / time / max / min), dicts of dicts (loads, stores), matrices
 *  and equal-length numeric arrays (alpha sweeps). Returns [{title, node, paths}] — paths are the summary keys
 *  covered (left out of the raw-value fold). */
// V30: general-plant GLA (columns "<output>:open / :closed / :reduction") as rows quantity x H with the change in %;
// round-off open-loop values (an actuator without command) read 0, an increase with the control on is said
const listOf = (v) => (Array.isArray(v) ? v : String(v || '').replace(/[[\]'"]/g, '').split(',')).map((x) => String(x).trim()).filter(Boolean);
function glaQty(o, sm) {
  const m = String(o).match(/^([^.]+)\.(F[xyz]|M[xyz])(?:\.(\w+))?$/);
  if (m) {
    const w = { Fx: 'force Fx', Fy: 'force Fy', Fz: 'shear Fz', Mx: 'bending Mx', My: 'torsion My', Mz: 'moment Mz' }[m[2]];
    return `station “${m[1]}” ${w} [${m[2][0] === 'F' ? 'N' : 'N m'}]${m[3] && m[3] !== 'fsm' ? ` (${m[3].toUpperCase()})` : ''}`;
  }
  if (listOf(sm.actuators).includes(o)) return `actuator “${o}” deflection [rad]`;
  if (listOf(sm.sensors).includes(o)) return `sensor “${o}”`;
  return o;
}
function glaLong(rows, sm) {
  const outs = [];
  for (const r of rows) for (const c of Object.keys(r)) { const m = c.match(/^(.+):(open|closed|reduction|limited|closed_linear)$/); if (m && !outs.includes(m[1])) outs.push(m[1]); }
  const g = sm.gla || {}, critO = g.critical_output, critH = g.critical_H;
  const body = [], lim = rows.some((r) => outs.some((o) => typeof r[`${o}:limited`] === 'number'));   // actuator limits
  const lin = rows.some((r) => outs.some((o) => typeof r[`${o}:closed_linear`] === 'number'));                                // nonlinear elements
  for (const o of outs) {
    rows.forEach((r, i) => {
      const op = r[`${o}:open`], cl = r[`${o}:closed`];
      const big = Math.max(Math.abs(op) || 0, Math.abs(cl) || 0);
      const opZ = typeof op === 'number' && big > 0 && Math.abs(op) < 1e-9 * big;
      const red = r[`${o}:reduction`];
      const pct = opZ ? null : typeof red === 'number' && Number.isFinite(red) ? -Math.round(red * 1000) / 10
        : typeof op === 'number' && typeof cl === 'number' && op !== 0 ? Math.round(1000 * (Math.abs(cl) / Math.abs(op) - 1)) / 10 : null;
      const note = [o === critO && r.H === critH ? 'critical: sets the gust gradient H' : '',
        opZ ? `open loop ${valText(op, 2)} is round-off: no command without the control law` : '',
        pct !== null && pct > 0 ? 'higher with the control on' : ''].filter(Boolean).join('; ');
      const li = r[`${o}:limited`], lp = !opZ && typeof li === 'number' && typeof op === 'number' && op !== 0 ? Math.round(1000 * (Math.abs(li) / Math.abs(op) - 1)) / 10 : null;
      body.push([i === 0 ? glaQty(o, sm) : '', r.H, opZ ? 0 : op, cl, pct === null ? '—' : pct, ...(lin ? [r[`${o}:closed_linear`] ?? null] : []), ...(lim ? [li ?? null, lp === null ? '—' : lp] : []), note]);
    });
  }
  const tbl = gridTable(['quantity', 'gust gradient H [m]', 'peak, open loop', 'peak, closed loop', 'closed vs open [%]', ...(lin ? ['peak, closed loop, linear model'] : []), ...(lim ? [`peak, with ${limitedBy(sm)}`, 'limited vs open [%]'] : []), 'note'], body);
  return el('div', {}, el('div.desc.small', { text: `Peak |value| of each output over the gust, open and closed loop, at V = ${valText(g.V, 4)} m/s and U_ds = ${valText(g.Uds, 3)} m/s. A negative % is the load alleviated by the control law.` }), tbl);
}
export function summaryTables(sm0, { units = {}, vSweep = null } = {}) {
  const out = specialTables(sm0 || {}, { vSweep });
  const taken = new Set(out.flatMap((x) => x.paths));
  if (sm0 && sm0.N0_hz && sm0.N0) taken.add('N0');           // the same numbers as N0_hz
  for (let i = out.length - 1; i >= 0; i--) if (!out[i].node) out.splice(i, 1);      // covered elsewhere (notices: warnings strip)
  const sm = Object.fromEntries(Object.entries(sm0 || {}).filter(([k]) => !taken.has(k)));
  const walk = (obj, prefix) => {
    for (const [k, raw] of Object.entries(obj || {})) {
      const v = unJson(raw);
      const path = prefix ? `${prefix}.${k}` : k;
      if (isRec(v) && path === 'gla.rows' && v.some((r) => Object.keys(r).some((c) => /:(open|closed)$/.test(c)))) {
        const nt = noteText(sm0 && sm0.gla_note) ? sm0.gla_note : null;
        out.push({ title: titleOf(path), node: el('div', {}, glaLong(v, sm0 || {}),
          nt ? el('details.small', {}, el('summary', { text: 'How each column is defined' }), el('div.desc.small', { text: nt })) : null), paths: [path, 'gla_note'] });
      }
      else if (isRec(v) && path === 'gla.rows') {
        // GLA per gradient (B61): the reduction in % as on the tile; the solver's long definition of the cuts behind a fold
        const rows = v.map((r) => { const o = {}; for (const [c, x] of Object.entries(r)) { if (c === 'Mx_reduction' && typeof x === 'number') o.Mx_reduction_pct = Math.round(x * 1000) / 10; else o[c] = x; } return o; });
        const nt = noteText(sm0 && sm0.gla_note) ? sm0.gla_note : null;
        out.push({ title: titleOf(path), node: el('div', {}, plainRecords(rows),
          nt ? el('details.small', {}, el('summary', { text: 'How each column is defined' }), el('div.desc.small', { text: nt })) : null), paths: [path, 'gla_note'] });
      }
      else if (path === 'force.outputs' && v && typeof v === 'object') {      // ase force: each output with fixed controls and with the control law
        const c1 = (x) => (typeof x === 'number' ? Math.round(-1000 * x) / 10 : null);
        const lim = Object.values(v).some((d) => d && typeof d.limited === 'number');       // actuator limits
        const lin = Object.values(v).some((d) => d && typeof d.closed_linear === 'number');  // nonlinear elements
        out.push({ title: titleOf(path), paths: [path], node: gridTable(['output', 'unit', 'peak, fixed controls', 'peak, control law', 'change [%]', ...(lin ? ['peak, control law, linear model'] : []), ...(lim ? [`peak, with ${limitedBy(sm0)}`, 'change [%]'] : []), 'at t [s], fixed controls', 'at t [s], control law', ...(lim ? ['at t [s], with limits'] : [])],
          Object.entries(v).map(([n, d]) => { const s = signalName(n); return [`${s.name}${s.method ? ` (${s.method.split(' ')[0]})` : ''}`, unitOf(n, units), d.open, d.closed, c1(d.reduction), ...(lin ? [d.closed_linear] : []), ...(lim ? [d.limited, c1(d.reduction_limited)] : []), d.t_open, d.t_closed, ...(lim ? [d.t_limited] : [])]; })) });
      }
      else if (isRec(v)) {
        const nk = (TABLE_NOTES[path] || []).filter((n) => noteText(sm0 && sm0[n]));
        out.push({ title: titleOf(path), node: nk.length ? withNote(plainRecords(v), ...nk.map((n) => sm0[n])) : plainRecords(v), paths: [path, ...nk] });
      }
      else if (isMatrix(v) && v.length > 1) out.push({ title: titleOf(path), node: matrixTable(v), paths: [path] });
      else if (v && typeof v === 'object' && !Array.isArray(v)) {
        const vals = Object.values(v);
        if (vals.length > 1 && vals.every((x) => x && typeof x === 'object' && !Array.isArray(x))) {
          out.push({ title: titleOf(path), node: plainRecords(Object.entries(v).map(([n, x]) => ({ name: n, ...x }))), paths: [path] });
        } else walk(v, path);
      }
    }
  };
  // per-signal dictionaries sharing one key set (top level only) -> one table
  const groups = new Map();
  for (const [k, v] of Object.entries(sm)) {
    if (!v || typeof v !== 'object' || Array.isArray(v)) continue;
    const vals = Object.values(v);
    if (vals.length < 2 || !vals.every((x) => typeof x === 'number' || x === null)) continue;
    const sig = Object.keys(v).join('\u0001');
    if (!groups.has(sig)) groups.set(sig, []);
    groups.get(sig).push(k);
  }
  const grouped = new Set();
  for (const keys of groups.values()) {
    // loads and accelerations first, the modal coordinates after them
    const names = Object.keys(sm[keys[0]]).sort((a, b) => /^eta(d|dd)?:/.test(a) - /^eta(d|dd)?:/.test(b));
    const isSignals = keys.length > 1 || keys.some((k) => k in SIGNAL_COL);
    if (!isSignals) continue;
    keys.forEach((k) => grouped.add(k));
    // modal coordinates by their meaning (B37): "eta:mode 1" is η of mode 1, in the scale of the mode shapes
    const MODAL = { eta: ['η', 'modal coordinate', 'mode-shape scale'], etad: ['η̇', 'modal velocity', '1/s × mode-shape scale'], etadd: ['η̈', 'modal acceleration', '1/s² × mode-shape scale'] };
    const outName = (n) => { const m = String(n).match(/^(eta|etad|etadd):(.+)$/); if (m) return `${MODAL[m[1]][0]}, ${m[2]} (${MODAL[m[1]][1]})`;
      const sn = signalName(n); return sn.name !== n ? `${sn.name}${sn.method ? ` (${sn.method.split(' ')[0]})` : ''}` : n; };
    const outUnit = (n) => { const m = String(n).match(/^(eta|etad|etadd):/); return (m && unitOf(n, units)) || (m ? MODAL[m[1]][2] : unitOf(n, units)); };
    const hasUnit = names.some((n) => outUnit(n));
    // derivatives_rigid / _restrained / _unrestrained -> one table with the flexibility as columns
    const pre = keys.length > 1 && keys.every((k) => /^[a-z]+_/.test(k) && k.split('_')[0] === keys[0].split('_')[0]) ? keys[0].split('_')[0] : '';
    const colOf = (k) => SIGNAL_COL[k] || COL_LABEL[k] || (pre ? k.slice(pre.length + 1) : k).replace(/_/g, ' ');
    const cols = [pre === 'derivatives' ? 'derivative' : 'output', ...(hasUnit ? ['unit'] : []), ...keys.map(colOf)];
    const rows = names.map((n) => [COL_LABEL[n] || outName(n), ...(hasUnit ? [outUnit(n)] : []), ...keys.map((k) => sm[k][n])]);
    const title = pre === 'derivatives' ? `Stability and control derivatives · ${keys.map(colOf).join(' / ')}` : pre ? `${cap(pre)} · ${keys.map(colOf).join(' / ')}`
      : keys.length > 1 ? `Per output: ${keys.map(colOf).join(', ')}` : titleOf(keys[0]);
    const tb = gridTable(cols, rows);
    out.push({ title, node: pre === 'derivatives' ? withNote(tb, 'Per radian of angle; rates are p b/2V, q c/2V and r b/2V (c: reference chord, b: span).') : tb, paths: keys });
  }
  walk(Object.fromEntries(Object.entries(sm).filter(([k]) => !grouped.has(k))), '');
  // parallel numeric arrays of the same length (>= 2 of them, e.g. alpha_deg / CL / shock positions)
  const arrs = Object.entries(sm).map(([k, v]) => [k, unJson(v)]).filter(([, v]) => Array.isArray(v) && v.length > 1 && v.every((x) => typeof x === 'number' || x === null))
    .filter(([k]) => k !== 'rfa_fit_range_k');        // [lowest, highest], not a list with one entry per row
  const byLen = new Map();
  for (const [k, v] of arrs) { if (!byLen.has(v.length)) byLen.set(v.length, []); byLen.get(v.length).push(k); }
  for (const [n, keys] of byLen) {
    if (keys.length < 2) continue;
    if (keys.includes('tsd_section_eta')) {
      // the wing sections of the TSD mean flow, with their names ("0 naca2412 0.4 naca1410 ..." in tsd_sections)
      const tok = String(sm0.tsd_sections || '').trim().split(/\s+/), own = keys.filter((k) => TSD_SECTION_COL[k]);
      const named = tok.length === 2 * n;
      out.push({ title: 'Wing sections of the TSD flow', paths: [...own, ...(named ? ['tsd_sections'] : [])],
        node: gridTable([...(named ? ['section'] : []), ...own.map((k) => TSD_SECTION_COL[k])],
          Array.from({ length: n }, (_, i) => [...(named ? [tok[2 * i + 1]] : []), ...own.map((k) => { const v = unJson(sm[k])[i]; return typeof v === 'number' ? Number(v.toPrecision(4)) : v; })])) });
      for (const k of own) keys.splice(keys.indexOf(k), 1);
      if (keys.length < 2) continue;
    }
    const t2 = keys.join() === 'rfa_k,rfa_fit_error_k' ? 'RFA fit error per reduced frequency' : keys.map(plainCol).join(', ');
    out.push({ title: t2, node: gridTable(keys.map(plainCol), Array.from({ length: n }, (_, i) => keys.map((k) => unJson(sm[k])[i]))), paths: keys });
  }
  // what the engineer reads first goes on top: derivatives, divergence mode; the long mode list and notices stay below
  const rank = (x) => (/^Stability and control derivatives/.test(x.title) ? 0 : /^Unsteady derivatives/.test(x.title) ? 0.5 : /^Divergence mode/.test(x.title) ? 1 : /^Structural modes/.test(x.title) ? 3 : 2);
  return out.map((x, i) => [x, i]).sort((a, b) => rank(a[0]) - rank(b[0]) || a[1] - b[1]).map((a) => a[0]);
}

const TSD_SECTION_COL = { tsd_section_eta: 'span station η (0 root, 1 tip)', tsd_section_tc_max: 'thickness t/c', tsd_section_camber_max: 'camber / chord',
  tsd_section_removed_incidence_deg: 'incidence taken out of the file [deg]' };

/** Flattened [key, value] rows for the raw-value fold, skipping covered paths. */
export function flatRows(obj, skip = new Set(), prefix = '', out = []) {
  for (const [k, raw] of Object.entries(obj || {})) {
    const key = prefix ? `${prefix}.${k}` : k;
    if (skip.has(key)) continue;
    const v = unJson(raw);
    if (v && typeof v === 'object' && !Array.isArray(v) && Object.keys(v).length) flatRows(v, skip, key, out);
    else out.push([key, v]);
  }
  return out;
}

// ---------------------------------------------------------------- client-side table parser
function tokens(line) {
  const out = [];
  let buf = '', inq = false, has = false, quoted = false;
  for (let i = 0; i < line.length; i++) {
    const c = line[i];
    if (inq) {
      if (c === '\\' && i + 1 < line.length) { buf += line[++i] === 'n' ? '\n' : line[i]; continue; }
      if (c === '"') inq = false; else buf += c;
    } else if (c === '"') { inq = true; has = true; quoted = true; } else if (c === '#' && (i === 0 || /\s/.test(line[i - 1]))) break;
    else if (/\s/.test(c)) { if (has) out.push([buf, quoted]); buf = ''; has = false; quoted = false; } else { buf += c; has = true; }
  }
  if (has) out.push([buf, quoted]);
  return out;
}
function cell([tok, quoted]) {
  if (quoted) return tok;
  if (/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(tok)) return Number(tok);
  const lo = tok.toLowerCase();
  if (lo === 'true' || lo === 'false') return lo === 'true';
  if (['none', 'nan', 'inf', '+inf', '-inf', 'null'].includes(lo)) return null;
  return tok;
}

/** Every `table <name> [records|matrix] ... end` block of a FLAAP result text file:
 *  [{name, type, comment, columns, rows}] (same grammar as flaap.io.results_txt.parse_txt). */
export function parseTables(text) {
  const tables = [];
  let cur = null, last = '';
  for (const raw of String(text).replace(/^﻿/, '').split(/\r?\n/)) {
    const s = raw.trim();
    if (!s) continue;
    if (s.startsWith('%')) {
      const c = s.replace(/^%+\s*/, '').trim();
      if (!cur && /[A-Za-z0-9]/.test(c)) last = c;   // ruler lines (=====, -----) are not a caption
      continue;
    }
    if (cur) {
      if (s === 'end') { cur = null; continue; }
      const tk = tokens(s);
      if (!tk.length) continue;
      if (!cur.columns) cur.columns = tk.map((x) => x[0]); else cur.rows.push(tk.map(cell));
      continue;
    }
    const m = s.match(/^table\s+(.+)$/);
    if (m) {
      const tk = tokens(m[1]);
      const name = (tk[0] || ['?'])[0];
      cur = { name, type: (tk[1] || [''])[0].toLowerCase(), comment: last, columns: null, rows: [] };
      tables.push(cur);
      last = '';
    }
  }
  for (const tb of tables) tb.columns = tb.columns || [];
  return tables;
}
