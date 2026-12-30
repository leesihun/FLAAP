// Verification views for the DLM and Interpolation tabs.
// Both draw the REAL model returned by /api/preview (the same builder a run uses): the DLM boxes with their
// collocation points, the structural nodes, and the structure -> aero interpolation.
// The checks below are rules of thumb; every check says so and gives the numbers it used.

import { View3D } from './view3d.js';
import { el, clear, fmt, SURF_COLORS, nOf } from './util.js';

const BODY_COLORS = ['#8e7cc3', '#c39a6b', '#6bb0c3'];
import { diverging, sequential, colorbar } from './colormap.js';

const r4 = (v) => Math.round(v * 1e4) / 1e4;
const NL = String.fromCharCode(10);
const zsc = (p, k) => [p[0], p[1], p[2] * k];
const mirror = (p) => [p[0], -p[1], p[2]];
/** Linear blend of two '#rrggbb' colours, t = 0 -> a, 1 -> b. */
function mixHex(a, b, t) {
  const h = (s) => [1, 3, 5].map((j) => parseInt(s.slice(j, j + 2), 16));
  const A = h(a), B = h(b);
  return '#' + A.map((v, j) => Math.round(v + (B[j] - v) * t).toString(16).padStart(2, '0')).join('');
}

// ------------------------------------------------------------------ checks
/** Mach number vs. aerodynamic method, mirroring the preflight rules of flaap/launcher/specs.py (an error or
 *  warning here is one the preflight also gives: CFG-RANGE-001..007, CFG-ZONA7-002, CFG-MACHBOX-001, CFG-TSD-004;
 *  a preflight notice is shown as info). `method` is the method the case really uses (auto already resolved). */
// method names as words (the Aero method field on Aero panels lists the same methods)
const MNAME = { dlm: 'the doublet-lattice method (DLM)', zona6: 'wing-body panels (DLM wings and 3-D body panels)', tsd: 'transonic small-disturbance (TSD)',
  uvlm: 'the unsteady vortex lattice', vlm: 'the steady vortex lattice', machbox: 'the Mach-box method', piston: 'piston theory',
  sonic: 'sonic panels', zona7: 'supersonic panels' };
const NEED = (m) => `${MNAME[m]} ${m === 'zona7' || m === 'sonic' ? 'need' : 'needs'}`;
const SUPERSONIC_PICK = 'Choose a supersonic method in Aero method on Aero panels: supersonic panels (several or non-coplanar surfaces), the Mach-box method or piston theory, or leave it automatic (supersonic panels above Mach 1).';
const SONIC_PICK = 'At Mach 1 exactly choose sonic panels in Aero method on Aero panels, or leave it automatic.';
export function machCheck(M, method, model, increment = '', values = {}) {
  const title = 'Mach number vs. method';
  const m = fmt(M, 3);
  if (method === 'tsd' || model === 'tsd') {
    if (!(M >= 0 && M < 1)) return { level: 'err', title, detail: `Mach ${m}: the TSD solver needs 0 ≤ M < 1. ${SUPERSONIC_PICK}` };
    if (M < 0.5) return { level: 'warn', title, detail: `Mach ${m} with TSD: the transonic small-disturbance solver is meant for 0.5 ≤ M < 1. Below that, the doublet-lattice method (DLM) is accurate and much faster.` };
    return { level: 'ok', title, detail: `Mach ${m} with TSD (transonic small disturbance, airfoil thickness included): appropriate for the transonic range.` };
  }
  if (method === 'sonic') {
    if (M !== 1) return { level: 'err', title, detail: `Mach ${m}: the sonic panels are for Mach 1 exactly. Leave Aero method on Aero panels automatic to get the right panels at every Mach number.` };
    return { level: 'info', title, detail: 'Mach 1 with sonic panels: linear theory without shocks or thickness. Good for thin wings of low aspect ratio or at high reduced frequency; for a thick wing of large aspect ratio use the TSD method at Mach 0.95 to 0.99 with TSD streamwise flux on Engquist-Osher.' };
  }
  if (method === 'machbox' || method === 'piston' || method === 'zona7') {
    if (M === 1) return { level: 'err', title, detail: `Mach 1: ${NEED(method)} M > 1. ${SONIC_PICK}` };
    if (!(M > 1)) return { level: 'err', title, detail: `Mach ${m} is not supersonic: ${NEED(method)} M > 1. Below Mach 1 choose the doublet-lattice method (DLM) in Aero method on Aero panels (TSD in the transonic range), or leave it automatic.` };
    if (method === 'zona7' && M < 1.05) return { level: 'warn', title, detail: `Mach ${m} is close to 1: linear supersonic theory (supersonic panels) loses accuracy as M → 1. Check against a finer mesh, or use TSD below M = 1.` };
    if (method === 'machbox' && M < 1.1) return { level: 'warn', title, detail: `Mach ${m} is below 1.1: the Mach box grid degenerates as M → 1 and the lift slope is not reliable there. Use supersonic panels near M = 1.` };
    if (method === 'piston' && M < 1.6) return { level: 'warn', title, detail: `Mach ${m} with piston theory: a high-Mach approximation. At this Mach use the Mach-box method or supersonic panels.` };
    return { level: 'ok', title, detail: method === 'zona7'
      ? `Mach ${m} with supersonic constant-pressure panels, for several or non-coplanar surfaces and for wings with bodies.`
      : `Mach ${m} with ${MNAME[method]}: supersonic method for M > 1.` };
  }
  if (method === 'uvlm' || (method === 'vlm' && model === 'uvlm')) {
    if (M >= 1) return { level: 'err', title, detail: `Mach ${m}: the vortex lattice is subsonic only (M < 1).` };
    return M > 0.3 ? { level: 'warn', title, detail: `Mach ${m} with UVLM: the unsteady vortex lattice is incompressible, so the Mach number is ignored (the steady VLM applies Prandtl-Glauert).` }
      : { level: 'ok', title, detail: `Mach ${m} with UVLM (incompressible): fine at low Mach.` };
  }
  const name = method === 'vlm' ? 'the steady vortex lattice (Prandtl-Glauert)' : method === 'zona6' ? `wing-body panels (DLM wings and ${slenderBodies(values) ? 'slender-body theory for the bodies' : 'source-panel bodies'})` : 'DLM';
  if (M === 1) return { level: 'err', title, detail: `Mach 1: ${name} is subsonic only (M < 1). ${method === 'vlm' ? 'Choose a Mach number below 1.' : SONIC_PICK}` };
  if (M >= 1) return { level: 'err', title, detail: `Mach ${m} is supersonic: ${name} is subsonic only (M < 1). ${SUPERSONIC_PICK}` };
  if (M >= 0.7) {
    if (increment) return { level: 'ok', title, detail: `Mach ${m} is transonic: ${name} with the TSD correction (thickness, shocks) on ${increment}.` };
    // CFG-RANGE-007 of the preflight: what it means for this job, and the preflight hint names the keys this job accepts
    const job = String(model || '').toLowerCase();
    const flutter = ['flutter', 'ase', 'freeplay', 'whirl', ''].includes(job);
    return { level: 'info', title, detail: `Mach ${m} is transonic: ${name} has no thickness and no shocks, so `
      + (flutter ? 'it misses the transonic dip and usually over-predicts the flutter speed. ' : 'the size of the air loads and the point where they act are only approximate. ')
      + (method === 'vlm' ? 'The steady TSD method (Job page) covers 0.7 ≤ M < 1.'
        : 'Diagnostics names the correction this job accepts.') };
  }
  if (M >= 0.5) return { level: 'ok', title, detail: `Mach ${m}: ${name} is usually adequate (linear compressibility); for thick sections or high lift consider the TSD method.` };
  return { level: 'ok', title, detail: `Mach ${m}: subsonic, ${name} applies.` };
}

/** What `aero_method auto` resolves to (flaap/launcher/auto_aero.py auto_method_for_mach + builder.build_case):
 *  zona7 above M = 1, sonic at M = 1 exactly, zona6 below M = 1 when the model has a fuselage, dlm otherwise. */
export function autoMethod(M, hasBody = false) {
  const m = Number(M) || 0;
  if (m > 1) return 'zona7';
  if (m === 1) return 'sonic';
  return hasBody ? 'zona6' : 'dlm';
}

/** Panel counts per surface that pass both the chord / wavelength check (unsteady only) and the aspect-ratio check,
 *  scaled from the present panel sizes (a panel's chord goes as 1 / nchord, its width as 1 / nspan). Counts are only
 *  raised, never lowered. Returns {rows: [{name, nchord, nspan, nc, ns}], before, after}. */
export function panelPlan(a, lam, steady) {
  const rows = (a.surfaces || []).map((sf, s) => {
    let cmax = 0, amax = 0;
    a.surface_id.forEach((q, i) => { if (q === s) { cmax = Math.max(cmax, a.box_chord[i]); amax = Math.max(amax, a.box_width[i] / a.box_chord[i]); } });
    const nchord = Number(sf.nchord) || 1, nspan = Number(sf.nspan) || 1;
    const nc = Math.max(nchord, steady ? nchord : Math.ceil(nchord * cmax / (0.08 * lam) - 1e-9));
    const ns = Math.max(nspan, Math.ceil(nspan * amax * (nc / nchord) / 3 - 1e-9));
    return { name: sf.name, nchord, nspan, nc, ns };
  });
  return { rows, before: a.n, after: a.n + rows.reduce((t, r) => t + r.nc * r.ns - r.nchord * r.nspan, 0) };
}

/** The action of the two panel-size checks: one count that passes both (A23: doubling ping-ponged between them),
 *  or, on a built-in aero mesh (demo aircraft, legacy deck), the reason no count can be set. */
function panelFix(a, lam, steady, fixedMesh) {
  if (fixedMesh) return { note: `${NL}The aero mesh of ${fixedMesh} is built in: its panel counts cannot be changed in this case.` };
  const p = panelPlan(a, lam, steady);
  const ch = p.rows.filter((r) => r.nc !== r.nchord || r.ns !== r.nspan);
  if (!ch.length) return {};
  const label = p.rows.length === 1 ? `Use ${ch[0].nc} × ${ch[0].ns} panels (${p.before} → ${p.after})` : `Use counts that pass (${p.before} → ${p.after} panels)`;
  const say = ch.map((r) => `${r.name}: ${r.nchord} × ${r.nspan} → ${r.nc} × ${r.ns} (chordwise × spanwise)`).join(NL);
  return { fix: { plan: p.rows, label }, note: `${NL}Counts that pass both panel-size checks, from the present panel sizes:${NL}${say}` };
}

/** A check is {level: 'ok'|'warn'|'err'|'info', title, detail}. */
/** Bodies by slender-body theory (body_method slender) instead of source panels. */
const slenderBodies = (values) => String(values.body_method || '').toLowerCase() === 'slender';
export function dlmChecks(pv, values, defaults = {}, crit = null, ctx = {}) {
  const a = pv && pv.aero;
  if (!a) return [{ level: 'info', title: 'No panel model for this job', detail: 'The chosen job or structure does not build lifting-surface panels.' }];
  const out = [];
  const val = (k) => values[k] ?? defaults[k];
  // aerodynamic heating: the boxes are only where the heat flux is reported, no panel method is solved on them
  if (String(a.aero_method) === 'heating') {
    if (a.n) out.push({ level: 'info', title: 'Boxes where the heat flux is given', detail: `${a.n} boxes on ${a.surfaces.length} surface${a.surfaces.length === 1 ? '' : 's'}, upper and lower side. More chordwise panels show the rise towards the leading edge more finely; the heat flux of a box does not depend on the others.` });
    if (a.bodies) out.push({ level: 'info', title: a.bodies.names.length === 1 ? 'Body' : 'Bodies', detail: `${a.bodies.names.join(', ')}: the picture shows the shape. The run follows the surface streamlines on a finer grid of its own.` });
    return out;
  }
  // strip theory: two-dimensional Theodorsen forces per spanwise strip (one row of boxes along the chord), so the
  // panel-size rules of the panel methods do not apply (the preflight checks them only for auto / dlm / zona6 too)
  if (String(val('aero_method') || '').toLowerCase() === 'strip') {
    return [{ level: 'info', title: 'Strip theory: no panel-size checks',
      detail: `Strip theory takes the two-dimensional Theodorsen forces of each spanwise strip: the panels of one row along the chord form one strip. More panels along the span refine the result; along the chord they only draw the pressure in more detail. The chord / wavelength and panel aspect-ratio rules of the doublet-lattice method do not apply.` }];
  }
  // the TSD solver has its own grid: the panels only show the planform, so their size limits nothing, unless the
  // pressures are carried onto them (tsd_panel_loads)
  const tsd = (String(values.model || '').toLowerCase() === 'tsd' || String(val('aero_method') || '').toLowerCase() === 'tsd')
    && !/^(true|yes|on|1)$/i.test(String(val('tsd_panel_loads') ?? '').trim());
  // static VLM / steady TSD / prescribed UVLM, and static aeroelasticity (trim: k = 0 only): no k range
  const steady = !!pv.rigid_aero || String(values.model || '').toLowerCase() === 'trim';
  // an explicit k list (k_list) is the GAF table itself: its largest k is the end of the table, kmax is not read then
  const klist = String(values.k_list ?? '').split(/[\s,]+/).filter(Boolean).map(Number).filter(Number.isFinite);
  const kmax = klist.length ? Math.max(...klist) : (Number(val('kmax')) || 1.0);
  const kName = klist.length ? 'the largest of Reduced frequencies' : 'Max reduced frequency';
  const b = a.bref || 1;
  const lam = 2 * Math.PI * b / Math.max(kmax, 1e-6);
  const ratio = a.chord.max / lam;
  const pf = !tsd && ((ratio > 0.08 && !steady) || a.aspect.max > 3) ? panelFix(a, lam, steady, ctx.fixedMesh) : {};
  const act = pf.fix ? { fix: pf.fix } : {};
  if (tsd) {
    out.push({ level: 'info', title: 'TSD grid: no panel-size checks',
      detail: 'The transonic flow is solved on its own grid (TSD grid points x, y and normal to the wing). The panels shown here give the planform; their size does not change the result.' });
  }
  if (!steady && !tsd) {
    // rule of thumb: about 12 or more panels per wavelength 2 pi b / k, i.e. chord / wavelength at most 0.08
    const at = (kk) => a.chord.max / (2 * Math.PI * b / Math.max(kk, 1e-6));
    const lvl = (r) => (r <= 0.08 ? 'ok' : r <= 0.12 ? 'warn' : 'err');
    const kc = crit && Number.isFinite(crit.k) && crit.k > 0 ? crit.k : null;
    const rc = kc ? at(kc) : null;
    // the card takes the level of kmax (the whole GAF table); the critical point is shown beside it
    out.push({
      level: lvl(ratio),
      title: 'Panel chord vs. wavelength',
      verdict: `ratio ${fmt(ratio, 3)} at the highest reduced frequency k = ${fmt(kmax, 3)} (limit 0.08)${kc ? `; ${fmt(rc, 3)} at the critical k` : ''}`,
      detail: `At the highest reduced frequency, k = ${fmt(kmax, 3)} (the end of the GAF table): ratio ${fmt(ratio, 3)}, about ${fmt(1 / Math.max(ratio, 1e-9), 3)} panels per wavelength.`
        + (kc ? `${NL}At the critical flutter point of the last run, k = ${fmt(kc, 3)}: ratio ${fmt(rc, 3)}, about ${fmt(1 / Math.max(rc, 1e-9), 3)} panels per wavelength${rc <= 0.08 ? ' (fine there)' : ''}.`
          : `${NL}After a run it also shows the ratio at the critical flutter k.`)
        + `${NL}Rule of thumb: ratio at most 0.08 (largest panel chord ${fmt(a.chord.max, 3)} m, b = ${fmt(b, 3)} m).`
        + (ratio > 0.08 ? (pf.note || '') + `${NL}With these panels the ratio passes up to ${kName} = ${fmt(0.08 * 2 * Math.PI * b / a.chord.max, 3)}: a lower maximum is enough when the flutter or response frequencies stay below it.` : ''),
      ...(ratio > 0.08 ? act : {}),
    });
  }
  if (!tsd) out.push({
    level: a.aspect.max <= 3 ? 'ok' : a.aspect.max <= 6 ? 'warn' : 'err',
    title: 'Panel aspect ratio (width / chord)',
    verdict: `largest ${fmt(a.aspect.max, 3)} (limit about 3)`,
    detail: `Min ${fmt(a.aspect.min, 3)}, mean ${fmt(a.aspect.mean, 3)}, max ${fmt(a.aspect.max, 3)}. Rule of thumb: at most about 3.`
      + (a.aspect.max > 3 ? ` More chordwise panels raise it; more spanwise panels lower it. With equal spanwise spacing the widest panels relative to their chord sit where the chord is smallest (the tip of a tapered wing).${pf.note || ''}` : ''),
    ...(a.aspect.max > 3 ? act : {}),
  });
  const asked = String(val('aero_method') || 'auto').toLowerCase();
  const used = String(a.aero_method || (asked === 'auto' ? (autoMethod(a.mach, !!(a.bodies && a.bodies.n)) || 'dlm') : asked)).toLowerCase();
  // the Mach number is typed on Flight conditions, after this step: until it is set, a supersonic method gets a
  // neutral note naming that step instead of "Mach 0 is not supersonic" (red once a Mach <= 1 is really set)
  const machSet = String(values.mach ?? '').trim() !== '';
  const mc = machCheck(Number(a.mach), used, values.model, String(values.tsd_increment || '').trim(), values);
  out.push(!machSet && mc.level === 'err' && ['machbox', 'piston', 'zona7', 'sonic'].includes(used)
    ? { level: 'info', title: mc.title, verdict: 'Mach number not set yet (Flight conditions)',
      detail: `${MNAME[used][0].toUpperCase()}${MNAME[used].slice(1)} ${used === 'sonic' ? 'need Mach 1 exactly' : used === 'zona7' ? 'need a Mach number above 1' : 'needs a Mach number above 1'}. It is set on the Flight conditions step, after this one; this check turns red if the Mach number given there is ${used === 'sonic' ? 'any other' : '1 or less'}.` }
    : mc);
  if (asked === 'auto' && !steady && !['aero', 'uvlm', 'tsd'].includes(String(values.model || '').toLowerCase())) {
    // the preview built the case, so `used` is what auto resolved to; say exactly that (CFG-AUTO-001 is a notice)
    out.push(used === 'zona6'
      ? { level: 'info', title: 'Aero method (automatic)', detail: `Automatic choice: wing-body panels. ${slenderBodies(values) ? 'The bodies follow slender-body theory' : `The fuselage is a closed 3-D source-panel body (${a.bodies ? a.bodies.n : '?'} panels)`} and the wings and tails are DLM panels. Choose the doublet-lattice method (DLM) in Aero method to keep the fuselage as a flat plate.` }
      : used === 'sonic'
        ? { level: 'info', title: 'Aero method (automatic)', detail: `Automatic choice at Mach 1 exactly: sonic panels${a.bodies ? ', with the bodies' : ' on the lifting surfaces'} (linear theory, no shocks or thickness).` }
      : used === 'zona7'
        ? { level: 'info', title: 'Aero method (automatic)', detail: `Automatic choice at Mach ${fmt(Number(a.mach), 3)} (above 1): supersonic constant-pressure panels${a.bodies ? ', with the bodies.' : ' on the lifting surfaces. The Mach-box method or piston theory can be chosen in Aero method instead.'}` }
        : { level: 'info', title: 'Aero method (automatic)', detail: 'Automatic choice: the doublet-lattice method (DLM), since M < 1 and no fuselage body is defined: every surface is a flat lifting surface. Above Mach 1 the automatic choice is supersonic panels.' });
  }
  // surfaces: boxes, z levels, symmetry
  const nSurf = a.surface_names.length;
  const zlo = Array(nSurf).fill(Infinity), zhi = Array(nSurf).fill(-Infinity), cnt = Array(nSurf).fill(0);
  let ymin = Infinity;
  a.corners.forEach((c, i) => {
    const s = a.surface_id[i]; cnt[s]++;
    for (const p of c) { zlo[s] = Math.min(zlo[s], p[2]); zhi[s] = Math.max(zhi[s], p[2]); ymin = Math.min(ymin, p[1]); }
  });
  const zrows = a.surface_names.map((n, s) => `${n}: ${cnt[s]} panels, z ${fmt(zlo[s], 3)} … ${fmt(zhi[s], 3)} m`);
  out.push({ level: 'info', title: 'Surfaces and z levels', verdict: `${a.n} panels, area ${fmt(a.area, 4)} m²`, detail: zrows.join('\n') + `\nTotal ${a.n} panels, area ${fmt(a.area, 4)} m².` });
  const maxDih = Math.max(...a.dihedral_deg.map(Math.abs), 0);
  if (maxDih > 0.01) out.push({ level: 'info', title: 'Dihedral / inclined panels', detail: `Largest panel inclination ${fmt(maxDih, 3)}° from the x-y plane. The panels follow it, so z differences between root and tip are modelled.` });
  const zspread = Math.max(...zhi) - Math.min(...zlo);
  if (nSurf > 1 && zspread > 1e-9) {
    const gap = Math.min(...a.chord.mean ? [a.chord.mean] : [1]);
    out.push({ level: zspread < 0.02 * gap ? 'warn' : 'info', title: 'Vertical separation between surfaces', detail: `Surfaces span ${fmt(zspread, 3)} m in z. Very small gaps between surfaces that are not coplanar can make the panel influence coefficients nearly singular.` });
  }
  if (a.symmetry && a.symmetry !== 'none' && ymin < -1e-6) {
    out.push({ level: 'warn', title: 'Surface crosses the symmetry plane', detail: `Symmetry is '${a.symmetry}' but panels reach y = ${fmt(ymin, 3)}. With symmetry only the y ≥ 0 half should be modelled.`,
      fix: { key: 'symmetry', value: 'none', label: 'Set symmetry none' }, go: { step: 'aero', label: 'Go to Aero geometry' } });
  } else if ((!a.symmetry || a.symmetry === 'none') && Number.isFinite(ymin) && Math.abs(ymin) < 1e-6) {
    // a question, not a verdict (A86): a whole free-flying plate also starts at y = 0. The one-click answer only
    // where a half model is likely: no rigid-body mode (held at the root) and structural nodes at the root
    const st = pv.structure || {};
    const rigidModes = (st.freq_hz || []).some((f) => Math.abs(Number(f)) < 0.01);
    const root = (st.nodes || []).map((p, i) => (Math.abs(p[1]) < 1e-6 ? i : -1)).filter((i) => i >= 0);
    // the root moves in the modes (more than 5 % of the peak): not held there, so not a wing on a wall / half model
    const rootMoves = root.length > 0 && (st.mode_uz || []).some((u) => {
      const pk = Math.max(...u.map(Math.abs), 0);
      return pk > 0 && Math.max(...root.map((i) => Math.abs(u[i] || 0))) > 0.05 * pk;
    });
    const free = rigidModes || rootMoves;
    // A23: a panel supported on its edges (a skin panel clamped or pinned all round, validation 113) is held at y = 0
    // too, but also along its other edges: a half model / wing on a wall is held at the root only. The edge at the
    // largest y (the tip of a half wing) staying still in every mode says it is a whole panel, not a half model.
    const ys = (st.nodes || []).map((p) => p[1]);
    const yhi = ys.length ? Math.max(...ys) : 0, tolY = 1e-6 + 1e-4 * Math.abs(yhi);
    const tip = yhi > tolY ? ys.map((y, i) => (Math.abs(y - yhi) <= tolY ? i : -1)).filter((i) => i >= 0) : [];
    const tipHeld = !free && root.length > 0 && tip.length > 0 && (st.mode_uz || []).length > 0 && (st.mode_uz || []).every((u) => {
      const pk = Math.max(...u.map(Math.abs), 0);
      return !(pk > 0) || Math.max(...tip.map((i) => Math.abs(u[i] || 0))) <= 0.05 * pk;
    });
    const likely = !free && !tipHeld && root.length > 0;
    out.push({ level: likely ? 'warn' : 'info', title: 'Half model without symmetry?',
      verdict: 'all panels on y ≥ 0, root at y = 0, symmetry none',
      detail: 'Symmetry is none (the default) and all panels lie on y ≥ 0 with the root at y = 0. '
        + 'Is this one half of a symmetric aircraft (or a wing on a wall)? Then set the mirror plane to symmetric, so the other half is included. '
        + 'Is it the whole lifting surface (a free-flying plate, a single wing in free air)? Then leave it: the root edge is a free edge.'
        + (free ? `${NL}${rigidModes ? 'The structure has rigid-body modes (free-free)' : 'The root edge moves in the modes (it is not held at y = 0)'}, so it is probably a whole model: no change offered. If it is a half model after all, set the mirror plane in Aero geometry.` : '')
        + (tipHeld ? `${NL}The structure is held at y = 0 and also along its far edge (y = ${fmt(yhi, 3)} m, still in every mode): a panel supported on its edges, not a wing held at its root, so no change is offered. If it is a half model after all, set the mirror plane in Aero geometry.` : ''),
      ...(likely ? { fix: { key: 'symmetry', value: 'symmetric', label: 'It is a half model: set symmetric' } } : {}) });
  } else {
    out.push({ level: 'ok', title: 'Symmetry', detail: a.symmetry && a.symmetry !== 'none' ? `Symmetry '${a.symmetry}': only the y ≥ 0 half is modelled, the mirror half is shown faint.` : 'No symmetry: the full model is modelled.' });
  }
  if (a.bodies) {
    const nin = (a.interior || []).filter(Boolean).length;
    const names = a.bodies.names.join(', '), one = a.bodies.names.length === 1;
    if (Number(a.mach) >= 1) out.push({ level: 'info', title: one ? 'Moving body' : 'Moving bodies', detail: `${names}: linear theory with line doublets on the body axis. Panels around the body, added by the solver, carry the lift between wing and body. `
      + (nin ? `${nin} wing panel(s) lie inside a body and carry no load. ` : '')
      + 'The panels drawn on the body show its shape and pass its load to the structure.' });
    else if (slenderBodies(values)) out.push({ level: 'info', title: one ? 'Slender body' : 'Slender bodies', detail: `${names}: slender-body theory gives the load on the body from its own motion; the wings are DLM panels. `
      + (nin ? `${nin} DLM panel(s) lie inside a body. ` : '')
      + 'The panels drawn on the body show its shape and pass its load to the structure.' });
    else out.push({ level: 'info', title: 'Wing-body panel method (zona6)', detail: `${a.bodies.n} unsteady source panels on ${a.bodies.names.length} closed 3-D bod${a.bodies.names.length > 1 ? 'ies' : 'y'} (${a.bodies.names.join(', ')}), solved together with the ${a.n} DLM panels. `
      + (nin ? `${nin} DLM panel(s) lie inside a body: they carry the lift through the body but their load reaches the structure as body pressure. ` : '')
      + 'The bodies carry sources only (thickness / displacement and interference); no body doublets or body wake.' });
  }
  for (const [name, idx] of Object.entries(a.control || {})) {
    out.push({ level: idx.length ? 'ok' : 'err', title: `Control '${name}'`, verdict: idx.length ? `${idx.length} panels move with it` : 'no panel assigned', detail: idx.length ? `${idx.length} panels move with the control.` : 'No panel is assigned to this control. Check eta0/eta1 and the hinge position.',
      ...(idx.length ? {} : { go: { step: 'aero', label: 'Go to Aero geometry' } }) });
  }
  return out;
}

export function splineChecks(pv, ctx = {}) {
  if (!pv) return [];
  const sp = pv.spline, st = pv.structure;
  if (!sp) return [{ level: 'info', title: 'No interpolation for this job', detail: 'The chosen job does not couple a structure to aerodynamic panels.' }];
  const out = [];
  if (sp.error) return [{ level: 'err', title: 'Interpolation could not be evaluated', detail: sp.error }];
  if (st && st.extent > 200) {
    out.push({ level: 'warn', title: 'Units: the structure is too large for metres', detail: `The structure spans ${fmt(st.extent, 4)} length units. Read as metres that is not an aircraft, so the file is in another unit (mm, cm or inch). `
      + 'FLAAP works in SI: choose the unit system of the file under Units of the file in the Structure step (key units), otherwise speeds, density and the flutter result are wrong. The distances below are in the file units.',
      go: { step: 'structure', label: 'Go to Structure (units)' } });
  }
  // a planform much smaller than the structure it is splined to (a 1.2 m wing sketched, then a 6 m beam): every
  // panel finds a node, so nothing else notices that most of the structure carries no air load
  const reach = (pts) => pts.reduce((m, p) => Math.max(m, Math.hypot(p[1], p[2])), 0);
  const aeroReach = pv.aero && pv.aero.corners ? pv.aero.corners.reduce((m, c) => Math.max(m, reach(c)), 0) : 0;
  const stReach = st && st.nodes ? reach(st.nodes) : 0;
  if (aeroReach > 0 && aeroReach < 0.5 * stReach) {
    out.push({ level: 'warn', title: 'Panels cover only part of the structure',
      verdict: `panels reach ${fmt(aeroReach, 3)} m from the x axis, the structure ${fmt(stReach, 3)} m`,
      detail: 'The structure beyond the panels gets no air load. Make the lifting surfaces and the structure the same size, unless only this part is meant to carry air load.',
      go: { step: 'aero', label: 'Go to Aero geometry' } });
  }
  out.push({ level: 'info', title: 'Structural nodes', verdict: `${sp.n_used} of ${sp.n_total} nodes used (${sp.kind})`, detail: `${sp.n_used} of ${sp.n_total} structural nodes take part in the interpolation (method: ${sp.kind}${sp.per_surface ? ', one spline per surface on the nodes of its own part' : ''}).` });
  if (sp.surface_rows && sp.surface_rows.length > 1) {
    out.push({ level: 'info', title: 'Spline per surface', detail: sp.surface_rows.map((r) => `${r.name}: ${r.boxes} panels, ${r.nodes} nodes, farthest panel ${fmt(r.dist_max, 3)} m from them`).join(NL) });
  }
  // a flap / aileron that hangs on a hinge line of the finite element model
  if (sp.hinged && sp.hinged.parts.length) {
    const p = sp.hinged.parts, one = p.length === 1;
    const where = p.map((h) => `${h.nodes} nodes, span ${fmt(h.s0, 3)} to ${fmt(h.s1, 3)} m, hinge at x = ${fmt(h.x, 3)} m`).join(NL);
    const off = Math.max(...p.map((h) => h.edge_off ?? 0));
    if (sp.hinged.joined) {
      out.push({ level: 'warn', title: 'One spline over the hinge line', verdict: 'the slope at the hinge is smeared: the flutter speed depends on the mesh', detail: `${where}${NL}One spline smears the slope at the hinge, so the flutter speed depends on the mesh. "Own spline per part" avoids this.`,
        fix: { key: 'spline_parts', value: 'separate', label: 'Own spline per part' } });
    } else {
      out.push({ level: 'info', title: one ? 'Hinged part found' : `${p.length} hinged parts found`, verdict: one ? `hinge at x = ${fmt(p[0].x, 3)} m` : null,
        detail: `${where}${NL}The panels over ${one ? 'the part' : 'each part'} follow its own nodes.${off < 0.02 ? ' A row of panel edges lies on the hinge line.' : ` The nearest row of panel edges is ${fmt(100 * off, 2)} % of a panel chord from the hinge line.`}` });
    }
  }
  // surfaces in different planes (> tol): a planar spline over all of them would give the canted / vertical ones the in-plane field of the main plane
  if (!sp.beam_like && sp.planes && sp.plane_spread > (sp.plane_tol ?? 1)) {
    const where = sp.planes.map((p) => `${p.name} ${fmt(p.deg, 3)} deg`).join(', ');
    if (sp.scope === 'global') {
      out.push({ level: 'err', title: 'Surfaces in different planes: one spline cannot cover them', detail: `${where} (spread ${fmt(sp.plane_spread, 3)} deg). Scope "global" gives the tilted panels the in-plane field of the main plane; choose "surface" (or leave the scope empty).`,
        go: { step: 'spline', label: 'Set the spline scope' } });
    } else if (!sp.scope) {
      out.push({ level: 'info', title: 'Surfaces in different planes', detail: `${where} (spread ${fmt(sp.plane_spread, 3)} deg). With the scope left empty one spline per surface is used.` });
    }
  }
  out.push({ level: 'info', title: 'Model type', verdict: sp.beam_like ? 'stick (beam-like), rigid chord strips' : 'surface model, nodes matched in x-y', detail: sp.beam_like ? 'Stick (beam-like) model: only the position of a panel along the beam matters; its offset from the beam axis is carried by a rigid chordwise link (the panel moves with the beam\'s bending and its twist about the axis).' : 'Surface model: nodes are matched in the x-y plane.' });
  const a = pv.aero;
  const names = (a && a.surface_names) || [];
  const rigid = (sp.rigid_surfaces || []).filter((k) => names[k] !== undefined);
  const attached = new Map((sp.attached || []).filter(([k]) => names[k] !== undefined && !carryPiece(names, k)));
  if (attached.size) {
    const rest = [...attached].filter(([, g]) => g === null).map(([k]) => names[k]), byNode = new Map();
    for (const [k, g] of attached) if (g !== null) byNode.set(g, [...(byNode.get(g) || []), names[k]]);
    out.push({ level: 'info', title: 'Surfaces that do not follow the structure',
      verdict: [...[...byNode].map(([g, n]) => `${n.join(', ')}: rigid with ${g === 'nearest' ? 'the nearest node' : `node ${g}`}`), ...(rest.length ? [`${rest.join(', ')}: at rest`] : [])].join('; '),
      detail: 'Set under Motion of each surface. These panels are not interpolated from the structural nodes, so the distance checks and the node links leave them out.'
        + (rest.length ? ' A surface at rest still changes the flow at its neighbours, and its load does not reach the structure.' : '') });
  }
  const still = rigid.filter((k) => !attached.has(k) && !(sp.attached || []).some(([j]) => j === k));
  if (still.length) {
    const list = still.map((k) => names[k]).join(', ');
    out.push({ level: 'info', title: 'Surfaces without elastic motion', verdict: `${list}: rigid-body motion and controls only`,
      detail: `No elastic mode moves the panels of ${list}: they follow only the rigid-body motion (plunge, pitch, ...) and their control surfaces, as the demo aircraft's tail does. They are not interpolated from the structural nodes, so the distance checks and the node links leave them out.` });
  }
  // A28: a surface model is matched in x-y, so a height difference between panels and nodes (wing dihedral over a
  // flat plate, a structure at another z) is not seen by the distance check: say how large it is and that it is ignored
  const zo = !sp.beam_like && a && a.colloc && sp.subset_nodes ? zOffset(pv, rigid) : null;
  // P15 / A28: aero surfaces with dihedral over the drawn plate, which is always flat: the two models disagree
  const bent = ctx.flatPlate ? (ctx.surfaces || []).filter((s) => Math.abs(s.dih) >= 0.5) : [];
  if (bent.length) {
    const list = bent.map((s) => `${s.name} ${fmt(s.dih, 3)} deg`).join(', ');
    out.push({ level: 'warn', title: 'Aero dihedral over a flat plate', verdict: `${list}; the drawn plate is flat`,
      detail: `The aero surface${bent.length > 1 ? 's have' : ' has'} dihedral (${list}), but the drawn plate is always flat, so the structure has none. `
        + 'The spline still works (panels take the motion of the plate below them in plan), so the aerodynamics see the dihedral and the stiffness, mass and modes do not. '
        + 'If the wing has no dihedral, set it to 0 on Aero geometry. If it has, keep it knowing the structure is the flat projection, or import an FE model that carries the dihedral.',
      go: { step: 'aero', label: 'Go to Aero geometry' } });
  }
  if (zo && zo.max > 1e-3 * Math.max(a.chord?.max || 1, 1e-6) && !bent.length) {
    const zw = names.length > 1 ? ` (${names[a.surface_id[zo.i]]})` : '';
    out.push({ level: 'info', title: 'Height between panels and nodes', verdict: `up to ${fmt(zo.max, 3)} m${zw}, ignored (matched in x-y)`,
      detail: `The farthest panel${zw} lies ${fmt(zo.max, 3)} m above or below the structural node nearest to it in plan (mean ${fmt(zo.mean, 3)} m). `
        + 'The spline matches panels to nodes in the x-y plane: each panel takes the structural motion at its plan position, and the height itself does not enter. '
        + 'That is right for a wing with dihedral or camber over a flat structural plate. If the height comes from a structure placed at the wrong z, check its translation in the Structure step.' });
  }
  const dd = worstPanel(pv);
  const rel = dd ? dd.rel : sp.dist_over_chord_max;
  const dmax = dd ? dd.max : sp.dist_max;
  const where = dd && names.length > 1 ? ` (${names[a.surface_id[dd.i]]})` : '';
  // A27 / A87: name the cause. A panel with structural nodes on every side sits in a cell of a node grid coarser than
  // the panels, which the spline interpolates across; only a panel without nodes around it points at a misplaced
  // or too small structure (orientation / translation).
  const enc = rel > 0.5 && dd ? enclosed(pv, dd.i) : null;
  const h = rel > 0.5 ? nodeSpacing(sp) : null;
  const pSize = dd ? Math.hypot(a.box_chord[dd.i], a.box_width[dd.i]) : null;
  const oi = outsideInfo(pv);
  const bare = bareSurfaces(a, rigid, oi), bareNames = bare.map((k) => names[k]).join(', ');
  const goMotion = { step: 'spline', open: 'motionEditor', label: 'Set what it moves with' };
  const cause = rel <= 0.5 ? '' : enc && sp.deck_splines
    ? `${NL}Cause: the farthest panel${where} lies inside the grids of its own spline card, over a gap in the deck's SET1 grid list. The spline interpolates across that gap, as Nastran does with the same cards: this is not an alignment problem. The mode-shape amplitude check tells whether the gap loses mode detail.`
    : enc
    ? `${NL}Cause: the panels${pSize ? ` (about ${fmt(pSize, 2)} m)` : ''} are finer than the node grid${h ? ` (nodes about ${fmt(h, 2)} m apart)` : ''}. The farthest panel${where} has structural nodes on every side, and the spline interpolates across that cell: this is not an alignment problem. Fewer panels (Aero panels step) bring the number down; the mode-shape amplitude check tells whether the coarse grid loses mode detail.`
    : bare.length ? `${NL}Cause: the structure has no nodes under ${bareNames}, while the other surfaces lie on theirs. If ${bareNames} does not belong to the structure, choose under Motion of each surface what it moves with: one node, or at rest. Otherwise its nodes are missing from the model.`
    : `${NL}Cause: the farthest panel${where} has no structural node on at least one side, so the structure does not reach there or the two models are not aligned: check the orientation and translation of the structure.`;
  out.push({
    level: rel <= 0.5 ? 'ok' : enc ? 'info' : rel <= 1 ? 'warn' : 'err',
    title: 'Distance from panels to nearest node',
    verdict: `largest ${fmt(dmax, 3)} m = ${fmt(rel, 3)} of a panel${where} (limit 0.5)${rel > 0.5 && enc ? (sp.deck_splines ? ': inside the deck spline grids' : ': panels finer than the node grid') : ''}`,
    detail: `Max ${fmt(dmax, 3)} m, mean ${fmt(dd ? dd.mean : sp.dist_mean, 3)} m, min ${fmt(dd ? dd.min : sp.dist_min, 3)} m. Largest distance is ${fmt(rel, 3)} of the local panel size (diagonal of chord and span). `
      + (sp.per_surface ? 'Each panel is measured against the nodes of its own surface spline, in the plane of the panel. ' : '')
      + (sp.deck_splines ? `Each panel is measured against the SET1 grids of its own spline card in the deck (${sp.deck_splines.join(', ')})${sp.deck_beam ? '; a SPLINE2 beam spline counts the position along its axis only (the offset across it is a rigid arm)' : ''}. `
         + (sp.deck_fixed_boxes ? `${sp.deck_fixed_boxes} panel(s) are in no spline box list: they do not move with the structure (as the deck says) and are left out. ` : '') : '')
      + (sp.beam_like && !sp.deck_splines ? 'Stick model: measured along the beam axis only (the offset across it is a rigid link, see the next checks). ' : '')
      + 'Rule of thumb: at most about half a panel size.' + (rel > 0.5 ? ` The farthest panel is outlined in ${enc ? 'amber' : 'red'} in the view.` : '') + cause,
    ...(rel > 0.5 && !enc ? { go: bare.length ? goMotion : { step: 'structure', label: 'Go to Structure (orientation)' } } : {}),
  });
  const nOut = oi ? oi.idx.length : sp.n_outside;
  const pl = (n) => (n === 1 ? '1 panel' : `${n} panels`);
  // U5: panels just past the last nodes (within one node spacing) are extrapolated over less than a node cell:
  // a note, not a warning on a shipped example; farther ones are outlined in the view
  out.push({
    level: nOut === 0 ? 'ok' : oi && oi.harmless ? 'info' : 'warn',
    title: 'Panels outside the structure footprint',
    verdict: nOut === 0 ? 'all panels inside' : oi && oi.harmless ? `${pl(nOut)} just outside, harmless (within one node spacing)` : `${pl(nOut)} outside`,
    detail: nOut === 0 ? `Every panel centre${rigid.length ? ' of an elastic surface' : ''} lies inside the footprint of the structural nodes (with a small margin).`
      : oi && oi.harmless ? `${pl(nOut)} lie just outside the footprint of the structural nodes, at most ${fmt(oi.dmax, 3)} m ${oi.past ? 'past the last nodes of their surface' : 'from a node'}, less than the node spacing (${fmt(oi.h, 3)} m). Their motion is extrapolated over less than one node cell, a small extrapolation.`
      : `${pl(nOut)} lie outside the footprint (outlined in amber in the view)${oi ? `, up to ${fmt(oi.dmax, 3)} m ${oi.past ? 'past the last nodes of their surface' : 'from a node'}${oi.h ? ` (node spacing ${fmt(oi.h, 3)} m)` : ''}` : ''}: their displacement is extrapolated. Typical causes are a structure that is shifted or smaller than the aero surface.`,
    ...(nOut && !(oi && oi.harmless) ? { go: bare.length ? goMotion : { step: 'aero', label: 'Go to Aero geometry' } } : {}),
  });
  // A59: a stick model matches panels to the beam by their spanwise position only, so a surface far fore or aft of
  // the beam (a tail on the wing beam) follows it on a long rigid lever: say so per surface
  // (with rigid-body modes only nothing bends or twists, so there is nothing a lever could carry wrongly)
  if (sp.beam_like && a && sp.subset_nodes && sp.subset_nodes.length && sp.n_elastic !== 0) {
    const S = sp.subset_nodes;
    const lever = names.map((n, s) => {
      if (rigid.includes(s)) return null;
      let off = 0;
      a.colloc.forEach((p, i) => {
        if (a.surface_id[i] !== s) return;
        let bj = 0, bd = Infinity;
        S.forEach((q, j) => { const d = Math.abs(along(sp, p, q)); if (d < bd) { bd = d; bj = j; } });
        off = Math.max(off, Math.abs(across(sp, p, S[bj])));
      });
      const c = (a.surfaces[s] && Number(a.surfaces[s].rc)) || a.chord.max;
      return { n, off, c };
    }).filter(Boolean);
    const far = lever.filter((r) => r.off > 1.5 * r.c);
    if (far.length) {
      out.push({ level: 'warn', title: 'Surfaces on a long rigid lever',
        verdict: far.map((r) => `${r.n}: ${fmt(r.off, 3)} m from the beam`).join(', '),
        detail: `Stick model: each panel follows the beam node at the same spanwise position, as a rigid arm. ${far.map((r) => `${r.n} reaches ${fmt(r.off, 3)} m fore or aft of the beam nodes (${fmt(r.off / r.c, 2)} of its chord)`).join('; ')}. `
          + 'That is right for a wing on its own beam; a tail or canard on the wing beam would bend and twist with the wing. Give such a surface its own structural nodes, or check the links in the view ("Links to nearest node").',
        go: { step: 'structure', label: 'Go to Structure' } });
    }
  }
  if (sp.mode_h && st && st.mode_uz) {
    const rows = [], ratios = [];
    let worst = 'ok';
    const skip = new Set(sp.mode_skip || []);
    const perS = sp.mode_ref_s && a ? sp.mode_ref_s : null;
    const sname = (s) => (a && a.surface_names && a.surface_names[s]) || `surface ${s + 1}`;
    sp.mode_h.forEach((h, k) => {
      if (skip.has(k)) return;                       // deck surface spline: a rigid-body mode is carried exactly
      if (perS && perS[k]) {
        // one spline per surface: each surface against the nodes of its own spline along its own normal; a surface
        // the mode hardly moves (panels and nodes both below 2 % of the mode's peak) is left out of the ratio
        const per = surfaceAmplitudes(h, a.surface_id, perS[k], rigid);
        if (!per.rows.length) return;
        const w = per.rows.reduce((b, r) => (Math.abs(Math.log(r.q)) > Math.abs(Math.log(b.q)) ? r : b));
        ratios.push(w.q);
        const lv = w.q > 3 || w.q < 0.2 ? 'err' : w.q > 1.5 || w.q < 0.5 ? 'warn' : 'ok';
        if (lv === 'err' || (lv === 'warn' && worst === 'ok')) worst = lv;
        rows.push(`mode ${k + 1}: ${per.rows.map((r) => `${sname(r.s)} ${fmt(r.ph, 3)} / ${fmt(r.pu, 3)} = ${Number.isFinite(r.q) ? fmt(r.q, 3) : '∞'}`).join(', ')}`
          + (per.quiet.length ? ` (${per.quiet.map(sname).join(', ')} hardly moves: left out)` : ''));
        return;
      }
      // stick model: reference = |uz| + |pitch| x chordwise offset (a torsion mode has almost no z at the node line)
      // otherwise the peak nodal translation along the panel normals (a fin moves in y, a wing in z)
      const ph = Math.max(...h.map((x, i) => (a && rigid.includes(a.surface_id[i]) ? 0 : Math.abs(x))), 0), pu = sp.mode_ref ? (sp.mode_ref[k] || 0)
        : sp.mode_ref_n ? (sp.mode_ref_n[k] || 0) : Math.max(...(st.mode_uz[k] || [0]).map(Math.abs), 0);
      if (pu <= 0) return;
      const q = ph / pu;
      ratios.push(q);
      const lv = q > 3 || q < 0.2 ? 'err' : q > 1.5 || q < 0.5 ? 'warn' : 'ok';
      if (lv === 'err' || (lv === 'warn' && worst === 'ok')) worst = lv;
      rows.push(`mode ${k + 1}: panels ${fmt(ph, 3)} / nodes ${fmt(pu, 3)} = ${fmt(q, 3)}`);
    });
    const fq = (q) => (Number.isFinite(q) ? fmt(q, 3) : '∞');
    if (rows.length && perS) out.push({ level: worst, title: 'Mode shape amplitude: interpolated vs. structural', verdict: `panel / node ratio ${fq(Math.min(...ratios))} to ${fq(Math.max(...ratios))} (want 0.5 to 1.5)`, detail: rows.join('\n') + '\nPer surface: peak panel displacement divided by the peak displacement of the nodes of its own spline along its panel normal (z for a wing, y for a fin); for a node line (stick model) the nodes also carry the panels through the rotation about that line, at the extreme chordwise offsets of the panels. A surface the mode hardly moves (panels and nodes below 2 % of the mode\'s peak) is left out; a surface whose panels move while its nodes do not (or the reverse) still counts. Rule of thumb: close to 1 (0.5 to 1.5). Large deviations mean the interpolation overshoots or misses the mode.' });
    else if (rows.length) out.push({ level: worst, title: 'Mode shape amplitude: interpolated vs. structural', verdict: `panel / node ratio ${fmt(Math.min(...ratios), 3)} to ${fmt(Math.max(...ratios), 3)} (want 0.5 to 1.5)`, detail: rows.join('\n') + (sp.mode_ref ? `\nStick model: the reference is |z| + |pitch| x chordwise offset (${fmt(sp.mode_ref_xoff, 3)} m) of the nodes, because the rigid-chord strips also move through the pitch rotation; it is taken at the panel positions along the beam.` : '') + '\nPeak panel displacement divided by ' + (sp.mode_ref_n ? `the peak nodal displacement along the panel normals (z for a wing, y for a fin)${sp.mode_ref_deck ? ', over the SET1 grids of the deck spline cards (the nodes the panels follow; a component no spline uses does not count)' : ''}.${skip.size ? ` The ${skip.size} rigid-body mode(s) are left out: a surface spline carries a rigid motion exactly, and their peak ratio only says how far the nodes reach past the panels.` : ''}` : 'peak nodal z displacement.') + ' Rule of thumb: close to 1 (0.5 to 1.5). Large deviations mean the interpolation overshoots or misses the mode.' });
  }
  return out;
}

/** Mode-amplitude check per surface (sp.mode_ref_s): for one mode, the panel displacements ``h`` (per box), the box
 *  surface ids and the nodal reference of each surface -> {rows: [{s, ph, pu, q}], quiet: [s...]}.  Rigid surfaces
 *  are skipped; a surface whose panels and nodes both stay below ``tol`` x the mode's peak (over panels and
 *  nodes of all surfaces) is ``quiet``; panels moving over still nodes give q = Infinity, still panels over
 *  moving nodes q = 0 (a real spline failure is never left out). */
export function surfaceAmplitudes(h, sid, refs, rigid = [], tol = 0.02) {
  const ph = refs.map(() => 0);
  h.forEach((v, i) => { const s = sid[i]; if (s < ph.length) ph[s] = Math.max(ph[s], Math.abs(v)); });
  const live = refs.map((r, s) => s).filter((s) => !rigid.includes(s) && sid.includes(s));
  const peak = Math.max(0, ...live.map((s) => Math.max(ph[s], refs[s] || 0)));
  const rows = [], quiet = [];
  if (!(peak > 0)) return { rows, quiet };
  live.forEach((s) => {
    const pu = refs[s] || 0;
    if (Math.max(ph[s], pu) < tol * peak) { quiet.push(s); return; }
    rows.push({ s, ph: ph[s], pu, q: pu > 0 ? ph[s] / pu : Infinity });
  });
  return { rows, quiet };
}

/** Elastic panels outside the node footprint: {idx, dmax (farthest one's distance to a node), h (node spacing),
 *  harmless (all within one node spacing)}, or null when the preview has no list. */
export function outsideInfo(pv) {
  const a = pv && pv.aero, sp = pv && pv.spline;
  if (!sp || !sp.outside) return null;
  const rigid = new Set(sp.rigid_surfaces || []);
  const keep = sp.outside.map((i, j) => j).filter((j) => !a || !rigid.has(a.surface_id[sp.outside[j]]));
  const idx = keep.map((j) => sp.outside[j]);
  if (sp.outside_by && sp.outside_h) {
    // distance past the last nodes of the panel's own spline, against that spline's node spacing (in its plane)
    const dmax = keep.reduce((m, j) => Math.max(m, sp.outside_by[j] || 0), 0);
    const ok = keep.every((j) => sp.outside_h[j] && sp.outside_by[j] <= sp.outside_h[j]);
    const h = keep.reduce((m, j) => (sp.outside_h[j] ? Math.min(m, sp.outside_h[j]) : m), Infinity);
    return { idx, dmax, h: Number.isFinite(h) ? h : null, harmless: !!(idx.length && ok), past: true };
  }
  const dmax = idx.reduce((m, i) => Math.max(m, (sp.box_dist || [])[i] || 0), 0);
  const h = idx.length ? nodeSpacing(sp) : null;
  return { idx, dmax, h, harmless: !!(idx.length && h && sp.box_dist && dmax <= h) };
}

/** Stick model: offset of p from q along the beam axis (sp.beam_axis in plan; y when not given) and across it. */
function along(sp, p, q) { const u = sp.beam_axis || [0, 1]; return (p[0] - q[0]) * u[0] + (p[1] - q[1]) * u[1]; }
function across(sp, p, q) { const u = sp.beam_axis || [0, 1]; return -(p[0] - q[0]) * u[1] + (p[1] - q[1]) * u[0]; }

/** A piece that body_carry added inside a body ("fin_carry" next to "fin"): it moves with its surface, so it is not named. */
function carryPiece(names, s) { const m = /^(.+)_carry$/.exec((names || [])[s] || ''); return !!m && names.includes(m[1]); }

/** Panel distances over the elastic surfaces (sp.rigid_surfaces left out): {i: farthest panel, rel, max, mean, min}. */
export function worstPanel(pv) {
  const a = pv && pv.aero, sp = pv && pv.spline;
  if (!a || !sp || !sp.box_dist || !a.box_chord) return null;
  const rigid = new Set(sp.rigid_surfaces || []);
  let i0 = -1, rel = -1, max = 0, min = Infinity, sum = 0, n = 0;
  sp.box_dist.forEach((d, i) => {
    if (rigid.has(a.surface_id[i])) return;
    const r = d / Math.max(Math.hypot(a.box_chord[i], a.box_width[i]), 1e-12);
    if (r > rel) { rel = r; i0 = i; }
    max = Math.max(max, d); min = Math.min(min, d); sum += d; n++;
  });
  return n ? { i: i0, rel, max, min, mean: sum / n } : null;
}

/** Surfaces without structure under them: most of their panels lie outside the nodes, while another surface has most
 *  of its panels on them (then the two models are aligned and only these surfaces have no nodes). */
function bareSurfaces(a, rigid, oi) {
  if (!oi || oi.harmless || !a) return [];
  const all = new Map(), out = new Map();
  a.surface_id.forEach((s) => all.set(s, (all.get(s) || 0) + 1));
  oi.idx.forEach((i) => out.set(a.surface_id[i], (out.get(a.surface_id[i]) || 0) + 1));
  const share = [...all].filter(([s]) => !rigid.includes(s)).map(([s, n]) => [s, (out.get(s) || 0) / n]);
  return share.some(([, q]) => q <= 0.5) ? share.filter(([, q]) => q > 0.5).map(([s]) => s) : [];
}

/** Height of each elastic panel above / below its nearest structural node in plan: {i: worst panel, max, mean}. */
function zOffset(pv, rigid) {
  const a = pv.aero, S = pv.spline.subset_nodes;
  if (!S.length || S[0].length < 3) return null;
  const step = Math.max(1, Math.ceil((a.colloc.length * S.length) / 4e6));   // keep it to a few million distance pairs
  let i0 = -1, max = 0, sum = 0, n = 0;
  a.colloc.forEach((p, i) => {
    if (rigid.includes(a.surface_id[i])) return;
    let bd = Infinity, bz = 0;
    for (let j = 0; j < S.length; j += step) {
      const d = (S[j][0] - p[0]) ** 2 + (S[j][1] - p[1]) ** 2;
      if (d < bd) { bd = d; bz = S[j][2]; }
    }
    const dz = Math.abs(p[2] - bz);
    if (dz > max) { max = dz; i0 = i; }
    sum += dz; n++;
  });
  return n ? { i: i0, max, mean: sum / n } : null;
}

/** True when structural nodes lie on every side of panel i (both spanwise sides for a stick model; all four
 *  quadrants in x-y otherwise) within a few times its distance to the nearest node. */
function enclosed(pv, i) {
  const sp = pv.spline;
  if (sp.box_inside) return !!sp.box_inside[i];      // aero_deck: inside the plan hull of its own spline's SET1 grids
  const S = sp.subset_nodes, p = pv.aero.colloc[i];
  if (!S || !S.length) return null;
  const R = 3 * Math.max(sp.box_dist[i], 1e-9);
  const near = S.filter((q) => Math.hypot(q[0] - p[0], q[1] - p[1]) <= R);
  if (sp.beam_like) return near.some((q) => along(sp, q, p) >= 0) && near.some((q) => along(sp, q, p) <= 0);
  const quad = [[1, 1], [1, -1], [-1, 1], [-1, -1]];
  return quad.every(([sx, sy]) => near.some((q) => sx * (q[0] - p[0]) >= 0 && sy * (q[1] - p[1]) >= 0));
}

/** Typical spacing of the structural nodes used by the spline (median nearest-neighbour distance in x-y). */
function nodeSpacing(sp) {
  const S = sp.subset_nodes;
  if (!S || S.length < 2) return null;
  const step = Math.max(1, Math.floor(S.length / 300));
  const d = [];
  for (let j = 0; j < S.length; j += step) {
    let m = Infinity;
    for (let k = 0; k < S.length; k++) if (k !== j) { const e = Math.hypot(S[k][0] - S[j][0], S[k][1] - S[j][1]); if (e > 1e-9 && e < m) m = e; }
    if (Number.isFinite(m)) d.push(m);
  }
  d.sort((x, y) => x - y);
  return d.length ? d[Math.floor(d.length / 2)] : null;
}

/** opts: loading | error (+ retry) | blocked {title, text, label, go} (an input is missing: say which and offer
 *  the step that sets it, no preview is attempted) | onFix(fix) and onGo(step, id of the editor to open) for the per-check actions. */
export function renderChecks(box, checks, { loading, error, retry, goField, blocked, onFix, onGo } = {}) {
  clear(box);
  if (blocked) {
    box.append(el('div.vstate.blocked', {}, el('b', { text: blocked.title }), blocked.text ? el('div', { text: blocked.text }) : null,
      blocked.go ? el('button.btn.small.primary', { type: 'button', onclick: blocked.go }, blocked.label || 'Go there') : null));
    return;
  }
  if (loading) { box.append(el('div.vstate', {}, el('div.spin'), 'Building the model for the preview…')); return; }
  if (error) { box.append(el('div.vstate.err', {}, el('b', { text: 'The model cannot be built' }), el('div', { text: error }),
    goField ? el('button.btn.small.primary', { type: 'button', onclick: goField }, 'Go to the field') : null,
    retry ? el('button.btn.small', { type: 'button', onclick: retry }, 'Try again') : null)); return; }
  const n = { ok: 0, warn: 0, err: 0, info: 0 };
  for (const c of checks) if (c.level in n) n[c.level]++;
  const card = (c) => {
    const acts = [];
    if (c.fix && onFix) acts.push(el('button.btn.small', { type: 'button', onclick: () => onFix(c.fix) }, c.fix.label));
    if (c.go && onGo) acts.push(el('button.btn.small.ghost', { type: 'button', onclick: () => onGo(c.go.step, c.go.open) }, c.go.label));
    const verdict = c.verdict || firstSentence(c.detail);
    // a verdict taken from the text's first sentence is not repeated below it
    let body = String(c.detail || '').trim();
    if (!c.verdict && verdict && body.startsWith(verdict)) body = body.slice(verdict.length).replace(/^[.!]?\s*/, '');
    const more = !!body && body !== verdict.trim();
    const head = [el('span.dot'), el('div.vt', {}, el('b', { text: c.title }), verdict ? el('span.vv', { text: verdict }) : null)];
    return el('div.vcheck.' + c.level, { 'data-check': c.title },
      more ? el('details.vdet', {}, el('summary', { title: 'Show the details' }, ...head), el('div.vd', { text: body }))
        : el('div.vh', {}, ...head),
      acts.length ? el('div.vact', {}, ...acts) : null);
  };
  const bad = checks.filter((c) => c.level === 'err' || c.level === 'warn').sort((a, b) => (a.level === 'err' ? 0 : 1) - (b.level === 'err' ? 0 : 1));
  const rest = checks.filter((c) => c.level !== 'err' && c.level !== 'warn');
  if (checks.length > 1 || bad.length) {
    box.append(el('div.vsum', {},
      el('span.chip.' + (n.err ? 'error' : n.warn ? 'warning' : 'ok'), { text: n.err ? `${n.err} to review` : n.warn ? nOf(n.warn, 'warning') : 'all checks passed' }),
      el('span.dim.small', { text: 'rules of thumb, not guarantees' })));
  }
  for (const c of bad) box.append(card(c));
  if (rest.length && (bad.length || checks.length > 1)) {
    const label = [n.ok ? `${n.ok} check${n.ok > 1 ? 's' : ''} passed` : '', n.info ? `${n.info} note${n.info > 1 ? 's' : ''}` : ''].filter(Boolean).join(' · ');
    box.append(el('details.vpassed', { open: passedOpen, ontoggle: (e) => { passedOpen = e.target.open; } },
      el('summary', {}, label), ...rest.map(card)));
  } else for (const c of rest) box.append(card(c));
}
let passedOpen = false;

/** First sentence of a check's text, cut to one line: the verdict of a card that gives none. */
function firstSentence(t, max = 90) {
  const line = String(t || '').split(String.fromCharCode(10))[0].trim();
  const m = line.match(/^(.+?[.!])(\s|$)/);
  const v = (m ? m[1] : line).replace(/\.$/, '');
  return v.length > max ? `${v.slice(0, max - 1).replace(/\s+\S*$/, '')}…` : v;
}

// ------------------------------------------------------------------ shared 3-D scene helpers
function bounds(pts) {
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const p of pts) for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], p[k]); hi[k] = Math.max(hi[k], p[k]); }
  return { lo, hi, L: Math.max(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2], 1e-6) };
}

function referenceItems(pts, sym, lines, labels, faces, grid = true) {
  const { lo, hi, L } = bounds(pts);
  const zl = Math.min(lo[2], 0), zh = Math.max(hi[2], 0);
  if (grid) {
    const e = Math.pow(10, Math.floor(Math.log10(L / 8))), f = (L / 8) / e;
    const step = (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * e;
    const x0 = Math.floor((lo[0] - 0.1 * L) / step) * step, x1 = Math.ceil((hi[0] + 0.1 * L) / step) * step;
    const y0 = Math.floor((lo[1] - 0.1 * L) / step) * step, y1 = Math.ceil((hi[1] + 0.1 * L) / step) * step;
    for (let x = x0; x <= x1 + 1e-9; x += step) lines.push({ a: [x, y0, 0], b: [x, y1, 0], color: Math.abs(x) < 1e-9 ? '#9a968a' : '#dedacc', width: 0.8, bias: -0.2, under: true });
    for (let y = y0; y <= y1 + 1e-9; y += step) lines.push({ a: [x0, y, 0], b: [x1, y, 0], color: Math.abs(y) < 1e-9 ? '#9a968a' : '#dedacc', width: 0.8, bias: -0.2, under: true });
  }
  if (sym && sym !== 'none') {
    faces.push({ pts: [[lo[0] - 0.1 * L, 0, zl - 0.05 * L], [hi[0] + 0.1 * L, 0, zl - 0.05 * L], [hi[0] + 0.1 * L, 0, zh + 0.05 * L], [lo[0] - 0.1 * L, 0, zh + 0.05 * L]], fill: '#126b57', alpha: 0.07, stroke: 'rgba(18,107,87,.45)', lineWidth: 1 });
    labels.push({ p: [lo[0] - 0.1 * L, 0, zh + 0.05 * L], text: `symmetry plane y = 0 (${sym})`, color: '#126b57', dx: 4, dy: -4 });
  }
  const xa = lo[0] - 0.45 * L, xb = lo[0] - 0.08 * L, ym = (lo[1] + hi[1]) / 2, zm = 0.5 * (lo[2] + hi[2]);
  lines.push({ a: [xa, ym, zm], b: [xb, ym, zm], color: '#126b57', width: 3.5, bias: 0.1 });
  lines.push({ a: [xb, ym, zm], b: [xb - 0.05 * L, ym - 0.04 * L, zm], color: '#126b57', width: 3.5, bias: 0.1 });
  lines.push({ a: [xb, ym, zm], b: [xb - 0.05 * L, ym + 0.04 * L, zm], color: '#126b57', width: 3.5, bias: 0.1 });
  labels.push({ p: [xa, ym, zm], text: 'INFLOW  +x', color: '#126b57', dx: -2, dy: -10 });
  return { lo, hi, L, extra: [[xa, ym, zm]] };
}

/** Colour legend under the 3-D view; `lg` is {lo, hi, label, seq} or null. */
function showLegend(box, bar, lg) {
  if (!box) return;
  box.hidden = !lg;
  if (!lg) return;
  if (!box.contains(bar.el)) box.append(bar.el);
  bar.set(lg.lo, lg.hi, lg.label, lg.seq || lg.kind === 'seq' ? 'seq' : 'div');
}

// ------------------------------------------------------------------ DLM view
export class DlmView {
  constructor(container, legendBox) {
    this.opts = { color: 'surface', colloc: true, mirror: true, grid: true, zs: 1 };
    this.pv = null;
    this.legendBox = legendBox; this.bar = colorbar();
    this.view = new View3D(container, { view: 'iso', background: '#fbfaf6', onHover: (f) => this._hover(f),
      insets: () => ({ b: this.legend ? 70 : 16 }) });
  }
  setOptions(o) { Object.assign(this.opts, o); this.draw(); }
  setData(pv) { this.pv = pv; this.draw(); this.view.fit(this._pts); this.view.render(); }
  setView(n) { this.view._fitPts = this._pts; this.view.setView(n); }
  fit() { this.view.fit(this._pts); this.view.render(); }
  render() { this.view.render(); }

  _hover(f) {
    const a = this.pv && this.pv.aero;
    if (!f || !f.data || f.data.i === undefined || !a) return '';
    if (f.data.body !== undefined && a.bodies) return `${a.bodies.names[f.data.body]}: 3-D body (unsteady source panels, wing-body panel method)`;
    const i = f.data.i;
    if (i === undefined) return '';
    const cs = Object.entries(a.control || {}).filter(([, idx]) => idx.includes(i)).map(([n]) => n);
    return `${a.surface_names[a.surface_id[i]]}${cs.length ? ` [control: ${cs.join(', ')}]` : ''}${a.interior && a.interior[i] ? ' (inside a body: carry-through)' : ''}  chord ${fmt(a.box_chord[i], 3)} m  width ${fmt(a.box_width[i], 3)} m  aspect ${fmt(a.box_width[i] / a.box_chord[i], 3)}`;
  }

  draw() {
    const a = this.pv && this.pv.aero;
    if (!a) { this.view.setScene({}); this.view.render(); return; }
    const k = this.opts.zs, O = this.opts;
    const faces = [], lines = [], points = [], labels = [];
    const pts = [];
    const ctrlOf = {};
    for (const [name, idx] of Object.entries(a.control || {})) for (const i of idx) (ctrlOf[i] = ctrlOf[i] || []).push(name);
    const asp = a.box_width.map((w, i) => w / a.box_chord[i]);
    const vals = O.color === 'aspect' ? asp : O.color === 'chord' ? a.box_chord : null;
    const lo = vals ? Math.min(...vals) : 0, hi = vals ? Math.max(...vals) : 1;
    a.corners.forEach((c, i) => {
      const P = c.map((p) => zsc(p, k));
      P.forEach((p) => pts.push(p));
      let fill;
      if (O.color === 'surface') {
        fill = SURF_COLORS[a.surface_id[i] % SURF_COLORS.length];
        if (ctrlOf[i]) fill = mixHex(fill, '#f2c14e', 0.6);       // control boxes: tinted toward gold
      } else if (O.color === 'control') fill = ctrlOf[i] ? '#b76b2a' : '#9fb3ab';
      else fill = sequential(hi > lo ? (vals[i] - lo) / (hi - lo) : 0.5);
      faces.push({ pts: P, fill, stroke: 'rgba(23,33,30,.55)', alpha: 0.82, lineWidth: 0.8, shade: true, data: { i } });
      if (O.mirror && a.symmetry && a.symmetry !== 'none') {
        faces.push({ pts: P.map(mirror), fill, stroke: 'rgba(23,33,30,.25)', alpha: 0.13, lineWidth: 0.5 });
        P.forEach((p) => pts.push(mirror(p)));                    // Fit frames the image half too
      }
      if (O.colloc) { const q = a.colloc[i]; points.push({ p: zsc(q, k), color: '#17211e', r: 1.8 }); }
    });
    // bodies: closed 3-D shapes (half body + faint image on a symmetric model)
    const B = a.bodies;
    if (B && B.corners) {
      B.corners.forEach((c, i) => {
        const P = c.map((p) => zsc(p, k));
        P.forEach((p) => pts.push(p));
        const fill = BODY_COLORS[B.body_id[i] % BODY_COLORS.length];
        faces.push({ pts: P, fill, stroke: 'rgba(23,33,30,.45)', alpha: 0.55, lineWidth: 0.6, shade: true, data: { body: B.body_id[i] } });
        if (O.mirror && B.symmetry && B.symmetry !== 'none') {
          faces.push({ pts: P.map(mirror), fill, stroke: 'rgba(23,33,30,.18)', alpha: 0.1, lineWidth: 0.4 });
          P.forEach((p) => pts.push(mirror(p)));
        }
      });
      B.names.forEach((n, b) => {
        const idx = B.body_id.map((q, i) => (q === b ? i : -1)).filter((i) => i >= 0);
        if (!idx.length) return;
        let top = null;
        for (const i of idx) for (const p of B.corners[i]) if (!top || p[2] > top[2]) top = p;
        labels.push({ p: zsc(top, k), text: `${n} (3-D body, ${idx.length} panels)`, color: '#5b3a8c', dx: 6, dy: -8 });
      });
    }
    const ref = referenceItems(pts, a.symmetry, lines, labels, faces, O.grid);
    this._pts = pts.concat(ref.extra);
    // surface labels
    a.surface_names.forEach((n, s) => {
      const idx = a.surface_id.map((q, i) => (q === s ? i : -1)).filter((i) => i >= 0);
      if (!idx.length) return;
      const c = [0, 1, 2].map((d) => idx.reduce((t, i) => t + a.colloc[i][d], 0) / idx.length);
      labels.push({ p: zsc(c, k), text: n, color: '#17211e', dx: -10, dy: -6 });
    });
    // control surfaces: outline of each control's box region + name label
    if (O.color === 'surface' || O.color === 'control') {
      for (const [name, idx] of Object.entries(a.control || {})) {
        if (!idx.length) continue;
        const key = (p) => p.map((v) => v.toFixed(5)).join(',');
        const edges = new Map();
        for (const i of idx) {
          const c = a.corners[i];
          for (let e = 0; e < c.length; e++) {
            const p = c[e], q = c[(e + 1) % c.length];
            const kk = [key(p), key(q)].sort().join('|');
            const prev = edges.get(kk);
            edges.set(kk, prev ? null : [p, q]);           // shared edges cancel -> region boundary stays
          }
        }
        for (const pq of edges.values()) if (pq) lines.push({ a: zsc(pq[0], k), b: zsc(pq[1], k), color: '#8a3f0f', width: 2.4, bias: 0.3 });
        const c = [0, 1, 2].map((d) => idx.reduce((t, i) => t + a.colloc[i][d], 0) / idx.length);
        labels.push({ p: zsc(c, k), text: `${name} (${idx.length})`, color: '#8a3f0f', dx: 4, dy: 12 });
      }
    }
    this.view.setScene({ faces, lines, points, labels });
    this.legend = O.color === 'aspect' || O.color === 'chord' ? { lo, hi, seq: true, label: O.color === 'aspect' ? 'panel aspect ratio' : 'panel chord [m]' } : null;
    showLegend(this.legendBox, this.bar, this.legend);
    this.view.render();
  }
}

// ------------------------------------------------------------------ Interpolation view
export class SplineView {
  constructor(container, legendBox) {
    this.opts = { show: 'both', mode: -1, amp: 1, links: false, grid: true, colloc: true };
    this.pv = null;
    this.legendBox = legendBox; this.bar = colorbar();
    this.view = new View3D(container, { view: 'iso', background: '#fbfaf6', insets: () => ({ b: this.legend ? 70 : 16 }) });
  }
  setOptions(o) { Object.assign(this.opts, o); this.draw(); }
  setData(pv) { this.pv = pv; this.draw(); this.view.fit(this._pts); this.view.render(); }
  setView(n) { this.view._fitPts = this._pts; this.view.setView(n); }
  fit() { this.view.fit(this._pts); this.view.render(); }
  render() { this.view.render(); }

  draw() {
    const pv = this.pv;
    if (!pv || !pv.structure) { this.view.setScene({}); this.view.render(); return; }
    const O = this.opts, st = pv.structure, a = pv.aero, sp = pv.spline;
    const faces = [], lines = [], points = [], labels = [], pts = [];
    const m = O.mode;                       // -1: undeformed, otherwise mode index
    let scale = 0;
    const uz = m >= 0 && st.mode_uz ? st.mode_uz[m] : null;
    const hz = m >= 0 && sp && sp.mode_h ? sp.mode_h[m] : null;
    const peak = Math.max(...(uz || [0]).map(Math.abs), ...(hz || [0]).map(Math.abs), 1e-30);
    const all = st.nodes.concat(a ? a.colloc : []);
    const L = bounds(all).L;
    if (uz || hz) scale = O.amp * 0.15 * L / peak;
    const N = st.nodes.map((p, i) => [p[0], p[1], p[2] + (uz ? scale * uz[i] : 0)]);
    const cmax = uz ? Math.max(...uz.map(Math.abs), 1e-30) : 1;
    if (O.show !== 'aero') {
      const faceCol = (idx) => (uz ? diverging(idx.reduce((t, i) => t + uz[i], 0) / idx.length / cmax) : '#3f6f91');
      for (const q of st.quads || []) faces.push({ pts: q.map((i) => N[i]), fill: faceCol(q), stroke: 'rgba(23,33,30,.3)', alpha: 0.75, lineWidth: 0.5, shade: !uz });
      for (const t of st.tris || []) faces.push({ pts: t.map((i) => N[i]), fill: faceCol(t), stroke: 'rgba(23,33,30,.3)', alpha: 0.75, lineWidth: 0.5, shade: !uz });
      for (const e of st.edges || []) lines.push({ a: N[e[0]], b: N[e[1]], color: '#2b4a63', width: 2.5 });
      const used = sp && sp.subset_nodes ? new Set(sp.subset_nodes.map((p) => p.map((v) => r4(v)).join(','))) : null;
      st.nodes.forEach((p, i) => {
        const inUse = !used || used.has(p.map((v) => r4(v)).join(','));
        points.push({ p: N[i], color: uz ? diverging(uz[i] / cmax) : inUse ? '#2b4a63' : '#b9c3be', r: inUse ? 3.2 : 2 });
      });
      N.forEach((p) => pts.push(p));
    }
    let C = null;
    let dmaxEl = 0;
    if (a && O.show !== 'struct') {
      // surfaces no elastic mode moves (rigid tail of the demo aircraft) are grey and get no node links
      const rigid = new Set((sp && sp.rigid_surfaces) || []);
      const dist = sp && sp.box_dist ? sp.box_dist : null;
      if (dist) dist.forEach((d, i) => { if (!rigid.has(a.surface_id[i])) dmaxEl = Math.max(dmaxEl, d); });
      const dmax = Math.max(dmaxEl, 1e-12);
      C = a.colloc.map((p, i) => [p[0], p[1], p[2] + (hz ? scale * hz[i] : 0)]);
      a.corners.forEach((c, i) => {
        const dz = hz ? scale * hz[i] : 0;
        const P = c.map((p) => [p[0], p[1], p[2] + dz]);
        const fill = hz ? diverging(hz[i] / Math.max(...hz.map(Math.abs), 1e-30))
          : rigid.has(a.surface_id[i]) ? '#c9cfcc' : dist ? sequential(dist[i] / dmax) : '#9fb3ab';
        faces.push({ pts: P, fill, stroke: 'rgba(23,33,30,.5)', alpha: O.show === 'both' ? 0.6 : 0.85, lineWidth: 0.7, shade: !hz });
        P.forEach((p) => pts.push(p));
        if (O.colloc) points.push({ p: C[i], color: '#17211e', r: 1.6 });
      });
      const att = new Map((sp && sp.attached) || []);
      const moves = (s) => (!att.has(s) ? 'rigid' : att.get(s) === null ? 'at rest' : att.get(s) === 'nearest' ? 'with the nearest node' : `with node ${att.get(s)}`);
      for (const s of rigid) {
        const idx = a.surface_id.map((q, i) => (q === s ? i : -1)).filter((i) => i >= 0);
        if (!idx.length || carryPiece(a.surface_names, s)) continue;
        const c = [0, 1, 2].map((d) => idx.reduce((t, i) => t + C[i][d], 0) / idx.length);
        labels.push({ p: c, text: `${(a.surface_names || [])[s] || 'surface'} (${moves(s)})`, color: '#5f6b66', dx: -36, dy: -14 });
      }
      // U5: panels outside the node footprint (not the harmless ones just past the last nodes), outlined in amber
      const oi = outsideInfo(pv);
      if (oi && !oi.harmless && !hz) for (const i of oi.idx) {
        const P = a.corners[i];
        for (let e = 0; e < P.length; e++) lines.push({ a: P[e], b: P[(e + 1) % P.length], color: '#a8741a', width: 2 });
      }
      // A49: the panel the distance check names, outlined in red so it can be found
      const w = worstPanel(pv);
      if (w && w.i >= 0 && w.rel > 0.5 && !hz) {
        // inside the node grid (panels finer than the nodes: a note, not a fault) in amber, otherwise red
        const P = a.corners[w.i], inGrid = enclosed(pv, w.i), col = inGrid ? '#a8741a' : '#c0392b';
        for (let e = 0; e < P.length; e++) lines.push({ a: P[e], b: P[(e + 1) % P.length], color: col, width: 3 });
        labels.push({ p: C[w.i], text: `farthest panel: ${fmt(w.max, 3)} m = ${fmt(w.rel, 2)} of its size${inGrid ? ' (between nodes)' : ''}`, color: col, dx: 8, dy: -8 });
      }
      if (O.links && sp && sp.subset_nodes && st.nodes) {
        const S = sp.subset_nodes;
        a.colloc.forEach((p, i) => {
          if (rigid.has(a.surface_id[i])) return;
          let bj = 0, bd = Infinity;
          S.forEach((q, j) => { const d = sp.beam_like ? along(sp, p, q) ** 2 : (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2; if (d < bd) { bd = d; bj = j; } });
          lines.push({ a: C[i], b: [S[bj][0], S[bj][1], S[bj][2]], color: 'rgba(183,107,42,.55)', width: 1 });
        });
      }
    }
    // 3-D bodies: they take their motion from grids of their own, so they are drawn, not coloured by distance
    const B = a && O.show !== 'struct' ? a.bodies : null;
    if (B && B.corners) {
      const bh = m >= 0 && sp && sp.body_h ? sp.body_h[m] : null;
      const bx = bh && sp.body_hx ? sp.body_hx[m] : null;
      const hm = bh ? Math.max(...(hz || bh).map(Math.abs), 1e-30) : 1;
      const top = [];
      B.corners.forEach((c, i) => {
        const xc = (c[0][0] + c[1][0] + c[2][0] + c[3][0]) / 4, b = B.body_id[i];
        const P = bh ? c.map((p) => [p[0], p[1], p[2] + scale * (bh[i] + (bx ? bx[i] * (p[0] - xc) : 0))]) : c;
        faces.push({ pts: P, fill: bh ? diverging(Math.max(-1, Math.min(1, bh[i] / hm))) : BODY_COLORS[b % BODY_COLORS.length], stroke: 'rgba(23,33,30,.3)', alpha: 0.5, lineWidth: 0.5, shade: !bh });
        P.forEach((p) => { pts.push(p); if (!top[b] || p[0] < top[b][0]) top[b] = p; });
      });
      B.names.forEach((n, b) => top[b] && labels.push({ p: top[b], text: `${n} (body)`, color: '#5b3a8c', dx: -14 - 7 * n.length, dy: -6 }));
    }
    const ref = referenceItems(pts.length ? pts : all, a && a.symmetry, lines, labels, faces, O.grid);
    this._pts = pts.concat(ref.extra);
    this.legend = uz || hz ? { lo: -1, hi: 1, label: `mode ${m + 1}: displacement (blue −, red +), scaled ×${fmt(O.amp, 2)}` }
      : a && sp && sp.box_dist && O.show !== 'struct' ? { lo: 0, hi: dmaxEl, label: `${sp.beam_like ? 'panel distance along the beam to the nearest node' : 'panel distance to nearest structural node'} [m]${(sp.rigid_surfaces || []).length ? ' (grey: rigid surface, not interpolated)' : ''}`, seq: true } : null;
    showLegend(this.legendBox, this.bar, this.legend);
    this.view.setScene({ faces, lines, points, labels });
    this.view.render();
  }
}
