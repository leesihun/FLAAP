// Method input policy, shared by form visibility and config editing. No DOM dependencies.
// aero_method auto takes zona7 at every Mach number above 1 (specs.reads_zona7, same rule)
function autoReadsZona7(values, mode) {
  const machs = [values.mach, values.mach_list].flat()
    .flatMap((x) => (typeof x === 'string' ? x.split(/[\s,]+/) : [x])).map(Number);
  return machs.some((m) => m > 1)
    || (mode === 'survey' && String(values.survey_mach || 'flight').toLowerCase() === 'flight');
}

export function methodUsesKey(route, mode, key, values, aeroRules = {}) {
  const modes = route.mode_keys || {};
  if (key in modes && !modes[key].includes(mode)) return false;
  const readsAero = !('aero_method' in modes) || modes.aero_method.includes(mode);
  const aero = String(values.aero_method || route.defaults?.aero_method || 'auto').toLowerCase();
  // a TSD correction on a panel-method case (tsd_increment) reads the TSD settings too (specs.resolve, same rule)
  if (key.startsWith('tsd_') && ['dlm', 'zona6'].includes(aero) && String(values.tsd_increment ?? '').trim() !== ''
      && key !== 'tsd_panel_loads') return true;
  if (aero === 'auto' && aeroRules[key]?.includes('zona7') && autoReadsZona7(values, mode)) return true;
  return !(readsAero && aeroRules[key] && !aeroRules[key].includes(aero));
}

export function parkMethodKeys(model, route, mode, aeroRules = {}) {
  if (!route) return false;
  const known = new Set(route.groups.flatMap((g) => g.keys.map((k) => k.key)));
  const values = model.values;
  const parked = model.parked || (model.parked = {});
  const saved = parked['@methodKeys'] || (parked['@methodKeys'] = {});
  let changed = false;
  // Restore the aerodynamic selector, then the TSD correction, before evaluating their dependent options.
  const keys = [...new Set([...Object.keys(values), ...Object.keys(saved)])];
  const rank = (k) => (k === 'aero_method' ? 0 : k === 'tsd_increment' ? 1 : 2);
  keys.sort((a, b) => rank(a) - rank(b));
  for (const key of keys) {
    if (!known.has(key)) continue; // route switching handles unknown keys separately
    if (!methodUsesKey(route, mode, key, values, aeroRules)) {
      if (key in values) { saved[key] = values[key]; delete values[key]; changed = true; }
    } else if (key in saved) {
      if (!(key in values)) { values[key] = saved[key]; changed = true; }
      delete saved[key];
    }
  }
  return changed;
}

/** The value of `key` the run uses: the typed one, else the route default, else the spec's "unset means" value. */
function effChoice(key, values, defaults, unset) {
  let v = values[key];
  if (v === undefined || String(v).trim() === '') v = defaults[key] ?? unset[key];
  else return v;
  // flight case rows without a V-n speed are the cases of the survey (trim_ext_spec.survey_source)
  if (key === 'survey_source' && String(values.vn_vc ?? '').trim() === '' && Object.keys(values).some((k) => /^flight_case\d+$/.test(k))) return 'cases';
  return v;
}
const normChoice = (x) => {
  const s = String(x ?? '').trim().toLowerCase();
  if (['true', 'yes', 'on', '1'].includes(s)) return 'true';
  if (['false', 'no', 'off', '0', ''].includes(s)) return s === '' ? '' : 'false';
  const n = Number(s);
  return s !== '' && Number.isFinite(n) ? String(n) : s;
};

/** `shown_when` of a key entry (/api/models, words_spec.SHOWN_WHEN): null when the field is read with the current
 * choices, else [other key, its effective value] of the first condition that fails. */
export function choiceOff(k, values, defaults = {}) {
  const sw = (k && k.shown_when) || {};
  // shown_when_set: the field is read only when each of these has a value in the case (a default does not count)
  const empty = (name) => ['', 'none'].includes(String(values[name] ?? '').trim().toLowerCase());
  for (const other of (k && k.shown_when_set) || []) if (empty(other)) return [other, undefined];
  // shown_when_set_by_mode: the same for one mode of the route only (the steady TSD flow needs mode shapes only for
  // the deformed wing); an unset mode is the first mode of the route, which has its rule under that name
  const byMode = (k && k.shown_when_set_by_mode) || {};
  for (const other of byMode[String(values.mode || defaults.mode || 'steady')] || []) if (empty(other)) return [other, undefined];
  // hidden_when_set: a value of one of these replaces the field (k_list replaces kmax / nk)
  const kept = ((k && k.hidden_not_in_mode) || []).includes(String(values.mode || defaults.mode || ''));
  for (const other of kept ? [] : (k && k.hidden_when_set) || []) if (!empty(other)) return [other, values[other], 'replaced'];
  const unset = (k && k.shown_when_unset) || {};
  // shown_or_set: the condition holds too when one of these has a value (tsd_increment reads the tsd_ fields)
  const also = (k && k.shown_or_set) || {};
  for (const [other, allowed] of Object.entries(sw)) {
    const v = effChoice(other, values, defaults, unset);
    if ((also[other] || []).some((o) => !empty(o))) continue;
    if (!(allowed || []).map(normChoice).includes(normChoice(v))) return [other, v];
  }
  return null;
}
