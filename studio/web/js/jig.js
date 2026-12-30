// Jig shape of a lifting surface: incidenceN / twistN / airfoilN / twist_axisN (flaap/launcher/builder.py
// apply_jig, flaap/geometry.py parse_twist, Surface.twist_deg, mean_line). Reading and writing the keys in the
// config grammar, and the local shape for the drawings (display only; the run and the preview use flaap).
//
//   incidenceN   <surface>, <deg>                          rigid incidence, + = leading edge up
//   twistN       <surface>, <root deg>, <tip deg>          linear, or <surface>, eta:deg, eta:deg, ...
//   twist_axisN  <surface>, streamwise|normal[, <x/c>]     normal: theta_streamwise = theta cos(sweep of the axis)
//   airfoilN     <surface>, <root>[, <tip>]                flat | nacaMPXX | nacaMP | file of x/c z/c

import { splitList } from './config.js';

export const JIG_KINDS = ['incidence', 'twist', 'airfoil', 'twist_axis'];
const JIG_RX = /^(incidence|twist|airfoil|twist_axis)(\d+)$/;
export const isJigKey = (k) => JIG_RX.test(k);

/** The jig keys of one surface: {incidence: {key, fields}, twist: ..., airfoil: ..., twist_axis: ...} (missing kinds absent). */
export function jigOf(values, name) {
  const out = {};
  for (const k of Object.keys(values)) {
    const m = k.match(JIG_RX);
    if (!m) continue;
    const f = splitList(values[k]);
    if (f[0] === name) out[m[1]] = { key: k, fields: f.slice(1) };
  }
  return out;
}

/** Write (fields: array) or remove (fields: null) one jig key of a surface; a new key takes the next free index. */
export function setJig(m, kind, name, fields) {
  const cur = jigOf(m.values, name)[kind];
  if (!fields) {
    if (cur) { delete m.values[cur.key]; delete m.comments[cur.key]; }
    return;
  }
  const raw = [name, ...fields].join(', ');
  if (cur) { m.values[cur.key] = raw; return; }
  let n = 1;
  for (const k of Object.keys(m.values)) { const mm = k.match(JIG_RX); if (mm && mm[1] === kind) n = Math.max(n, Number(mm[2]) + 1); }
  m.values[`${kind}${n}`] = raw;
}

/** twistN fields -> {pairs: [[eta, deg], ...], linear: true when written as root, tip} or {error}. Mirrors parse_twist. */
export function parseTwist(fields) {
  const f = (fields || []).map((x) => String(x).trim()).filter((x) => x !== '');
  if (f.length === 2 && f.every((x) => !x.includes(':'))) {
    const r = Number(f[0]), t = Number(f[1]);
    if (!Number.isFinite(r) || !Number.isFinite(t)) return { error: 'root and tip angles must be numbers' };
    return { pairs: [[0, r], [1, t]], linear: true };
  }
  const pairs = [];
  for (const x of f) {
    if (!x.includes(':')) return { error: `"${x}" is not a pair span fraction:twist` };
    const [a, b] = x.split(':');
    const eta = Number(a), deg = Number(b);
    if (a.trim() === '' || b.trim() === '' || !Number.isFinite(eta) || !Number.isFinite(deg)) return { error: `"${x}" is not a pair span fraction:twist` };
    if (eta < -1e-9 || eta > 1 + 1e-9) return { error: `span fraction ${eta} is outside 0 (root) to 1 (tip)` };
    pairs.push([Math.min(Math.max(eta, 0), 1), deg]);
  }
  if (pairs.length < 2) return { error: 'give at least two stations (span fraction:twist)' };
  if (new Set(pairs.map((p) => p[0])).size < pairs.length) return { error: 'a span fraction is given twice' };
  return { pairs: pairs.sort((p, q) => p[0] - q[0]), linear: false };
}

/** A mean-line spec: 'flat', 'naca' (4- or 2-digit NACA) or 'file'. */
export function meanLineKind(spec) {
  const s = String(spec ?? '').trim().toLowerCase();
  if (['', 'flat', 'none', '0'].includes(s)) return 'flat';
  if (/^naca\d+$/.test(s)) return 'naca';
  return 'file';
}

/** NACA 4-digit (nacaMPXX / nacaMP) mean-line ordinate z/c at chord fractions xi; null for a flat or unknown spec. */
export function nacaMeanLine(spec, xi) {
  const s = String(spec ?? '').trim().toLowerCase();
  const m0 = s.match(/^naca(\d)(\d)(\d\d)?$/);
  if (!m0) return null;
  const m = Number(m0[1]) / 100, p = Number(m0[2]) / 10;
  if (m === 0 || p <= 0 || p >= 1) return m === 0 ? xi.map(() => 0) : null;
  return xi.map((x) => (x < p ? m / (p * p) * (2 * p * x - x * x) : m / ((1 - p) ** 2) * ((1 - 2 * p) + 2 * p * x - x * x)));
}

/** Sweep [rad] of the line at chord fraction frac, in the plane of the surface (Surface.line_sweep). */
export function lineSweep(s, frac) {
  const dx = (s.tle[0] + frac * s.tc) - (s.rle[0] + frac * s.rc);
  const ds = Math.hypot(s.tle[1] - s.rle[1], s.tle[2] - s.rle[2]);
  return ds > 0 ? Math.atan2(dx, ds) : 0;
}

const interp = (x, pairs) => {
  if (x <= pairs[0][0]) return pairs[0][1];
  for (let i = 1; i < pairs.length; i++) {
    if (x <= pairs[i][0]) { const [a, fa] = pairs[i - 1], [b, fb] = pairs[i]; return fa + (fb - fa) * (x - a) / (b - a || 1); }
  }
  return pairs[pairs.length - 1][1];
};

/**
 * The jig shape of surface s for drawing, or null when it is flat.
 * pv: the preview's surface entry (flaap's own twist and mean-line ordinates), used when it matches this surface.
 * Returns {incidence, twist(eta) [deg, streamwise], angle(eta) = incidence + twist, z(eta, xi) [z/c], axis (x/c of the
 * rotation drawn), normalAxis, root, tip, washout [deg, root - tip twist], meanRoot, meanTip, fileMissing}.
 */
export function jigShape(values, s, pv = null, globalAirfoil = null) {
  const j = jigOf(values, s.name);
  const inc = j.incidence ? Number(j.incidence.fields[0]) || 0 : 0;
  const tw = j.twist ? parseTwist(j.twist.fields) : null;
  const pairs = tw && tw.pairs ? tw.pairs : null;
  const axisF = j.twist_axis ? j.twist_axis.fields : [];
  const normalAxis = String(axisF[0] || 'streamwise').toLowerCase() === 'normal';
  const axis = axisF.length > 1 && Number.isFinite(Number(axisF[1])) ? Number(axisF[1]) : 0.25;
  const cosA = normalAxis ? Math.cos(lineSweep(s, axis)) : 1;
  const usePv = pv && pv.jig && Array.isArray(pv.jig.eta);
  const twist = (eta) => (usePv ? interp(eta, pv.jig.eta.map((e, i) => [e, pv.jig.twist_deg[i]])) : pairs ? interp(eta, pairs) * cosA : 0);
  let rootSpec = j.airfoil ? j.airfoil.fields[0] : null;
  let tipSpec = j.airfoil ? (j.airfoil.fields[1] ?? j.airfoil.fields[0]) : null;
  if (!j.airfoil && globalAirfoil && meanLineKind(globalAirfoil) !== 'flat') rootSpec = tipSpec = globalAirfoil;
  const xi = Array.from({ length: 21 }, (_, i) => i / 20);
  let zr = null, zt = null, fileMissing = false;
  if (usePv && pv.jig.xi) {
    const px = pv.jig.xi;
    const at = (arr) => xi.map((x) => interp(x, px.map((p, i) => [p, arr[i]])));
    zr = at(pv.jig.z_root); zt = at(pv.jig.z_tip);
  } else {
    const one = (spec) => {
      const k = meanLineKind(spec);
      if (k === 'flat') return xi.map(() => 0);
      if (k === 'naca') return nacaMeanLine(spec, xi) || xi.map(() => 0);
      fileMissing = true;                                // a file is read by flaap only: flat until the preview has it
      return xi.map(() => 0);
    };
    zr = one(rootSpec); zt = one(tipSpec);
  }
  const flat = !inc && !(pairs && pairs.some((p) => p[1])) && zr.every((v) => !v) && zt.every((v) => !v) && !fileMissing;
  if (flat && !usePv) return null;
  const root = twist(0), tip = twist(1);
  return {
    incidence: inc, twist, angle: (eta) => inc + twist(eta), xi,
    z: (eta) => xi.map((_, i) => (1 - eta) * zr[i] + eta * zt[i]),
    axis, normalAxis, root, tip, washout: root - tip,
    meanRoot: rootSpec || 'flat', meanTip: tipSpec || 'flat', fileMissing, twistError: tw && tw.error ? tw.error : null,
    breaks: pairs ? pairs.map((p) => p[0]) : [],
  };
}

/** Direction of "leading edge up" for surface s (Surface.jig_sign x normal x × (root -> tip)), unit vector. */
export function jigUp(s) {
  const d = [s.tle[0] - s.rle[0], s.tle[1] - s.rle[1], s.tle[2] - s.rle[2]];
  const n = [0, -d[2], d[1]];                         // x̂ × d
  const L = Math.hypot(n[1], n[2]) || 1;
  const ds = Math.hypot(d[1], d[2]);
  const sign = ds > 0 && d[1] / ds < -0.5 ? -1 : 1;
  return [0, sign * n[1] / L, sign * n[2] / L];
}
