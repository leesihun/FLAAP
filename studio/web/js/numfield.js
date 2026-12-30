// One check for every box that takes numbers: the form fields (float / int keys and the number lists of
// flaap.launcher.value_rules, served as `number_form`), the per-control boxes, the pair tables, the From / To /
// Points boxes, the fields of the row editors and the planform inspector. Text that is not a number is refused at
// the box when the user leaves it: the box keeps what was typed in red, the case keeps its value, the line under the
// box says both, and the Run gate lists the box with "Go to the field" until it is corrected. Signs and ranges are
// the solver's (preflight, shown at the same field).

/** Boxes on screen whose text the case did not take (readiness() lists them as blockers). */
export const BAD = new Set();
// A refused text outlives a re-drawn form or row editor (another step and back, a check that redraws the rows, "Go
// to the field"): box label -> { typed, need, kept, key }. The box drawn again under the same label shows the typed
// text in red again (reattachBad), so a refusal is never replaced silently by the kept value. Forgotten when the box
// is corrected or another case is loaded; a label no longer on screen (method switched) does not block.
const PENDING = new Map();
/** Another case was loaded: refused texts of the previous one are dropped. */
export function forgetBad() { PENDING.clear(); BAD.clear(); }   // the loaded case redraws the gate
let gate = () => {};
/** The function that re-draws the Run gate when the set changes. */
export function onBadChange(fn) { gate = fn; }

const NUM = /^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/;
const isNum = (t) => NUM.test(t) && Number.isFinite(Number(t));
const isInt = (t) => isNum(t) && Number.isInteger(Number(t));
const FORM = { 'n*': 'numbers separated by commas', 'i*': 'whole numbers separated by commas', '(n n)*': 'pairs of numbers',
  '(s n)*': 'a name and a number, repeated', '(s n n)*': 'a name and two numbers, repeated', 'n n n': 'three numbers (first, last, count)' };

/** null when the text is acceptable (empty = the default), else the words of what the box needs.
 *  shape: 'n' one number, 'i' one whole number, or a value_rules shape ('n*', 'i*', '(n n)*', '(s n)*', 'n n n' ...). */
export function numberNeed(text, shape = 'n') {
  const t = String(text ?? '').trim();
  if (!t) return null;
  if (shape === 'n') return isNum(t) ? null : NUM.test(t) ? 'a finite number' : 'a number';   // 1e400: written as a number, but no finite one
  if (shape === 'i') return isInt(t) ? null : 'a whole number';
  if (t.toLowerCase() === 'none') return null;
  const star = shape.endsWith('*');
  const kinds = shape.replace(/[()*]/g, ' ').trim().split(/\s+/);
  const toks = t.split(/[\s,;]+/).filter(Boolean);
  for (let i = 0; i < toks.length; i++) {
    const kd = star ? kinds[i % kinds.length] : kinds[i] || 's';
    if ((kd === 'n' && !isNum(toks[i])) || (kd === 'i' && !isInt(toks[i]))) {
      const what = kd === 'i' ? 'a whole number' : NUM.test(toks[i]) ? 'a finite number' : 'a number';
      return toks.length === 1 ? what : `${FORM[shape] || 'numbers'} (value ${i + 1}, "${toks[i]}", is not ${what})`;
    }
  }
  return null;
}

// where the line goes: under the group of boxes it belongs to (per-control boxes, From / To / Points), else under
// the row of the form / row editor / table cell
const HOST = '.per-name, .range3, .form-row, .coord-row, .vec3, label.row-f, td';

/** Mark a box whose text the case does not take. o: { label, need, kept, host (where the line goes after), key } */
export function flagBad(inp, o) {
  const label = o.label || inp.getAttribute('aria-label') || 'This value';
  if (!inp.getAttribute('aria-label')) inp.setAttribute('aria-label', label);
  inp.classList.add('invalid');
  inp.setAttribute('aria-invalid', 'true');
  const host = o.host || inp.closest(HOST) || inp.parentElement;
  let msg = inp._badMsg;
  if (!msg || !msg.isConnected) {
    msg = inp._badMsg = document.createElement('div');
    msg.className = 'field-msg err num-bad';
    msg.setAttribute('role', 'alert');
    if (host.tagName === 'TD') host.append(msg); else host.after(msg);
  }
  const typed = String(inp.value).trim();
  msg.textContent = `${label} must be ${o.need}: "${typed}" is not taken; the case keeps ${o.kept}.`;
  inp.dataset.badText = `${label} must be ${o.need}`;
  inp.dataset.badTodo = `correct ${label.toLowerCase()} (${o.need})`;
  inp.dataset.badStep = (location.hash || '').slice(1) || 'aero';
  inp.dataset.badLabel = label;
  if (o.key) inp.dataset.badKey = o.key;
  PENDING.set(inp.getAttribute('aria-label'), { label, typed, need: o.need, kept: o.kept, key: o.key });
  BAD.add(inp);
  gate();
}

/** The box holds an acceptable value again. */
export function clearBad(inp) {
  const label = inp.getAttribute('aria-label');
  if (label) PENDING.delete(label);
  if (!BAD.has(inp) && !inp.classList.contains('invalid')) return;
  inp.classList.remove('invalid');
  inp.removeAttribute('aria-invalid');
  inp._badMsg?.remove();
  inp._badMsg = null;
  BAD.delete(inp);
  gate();
}

/** Boxes drawn again since their text was refused: the new box under the same label shows the typed text in red
 *  again and takes the place of the old one in BAD. Called by the Run gate before it counts. */
export function reattachBad() {
  for (const inp of [...BAD]) if (!inp.isConnected) { inp._badMsg?.remove(); BAD.delete(inp); }
  if (!PENDING.size) return 0;
  const on = new Set([...BAD].map((x) => x.getAttribute('aria-label')));
  let n = 0;
  for (const [aria, p] of PENDING) {
    if (on.has(aria)) continue;
    const box = [...document.querySelectorAll('input[aria-label]')].find((x) => x.getAttribute('aria-label') === aria);
    if (!box) continue;
    if (document.activeElement !== box) box.value = p.typed;
    const g = gate; gate = () => {};   // no re-entry into the gate that is counting
    try { flagBad(box, { label: p.label, need: p.need, kept: p.kept, key: p.key }); n++; } finally { gate = g; }
  }
  return n;
}
// a form or row editor drawn again between two gate updates: put the refused texts back at once (once per frame,
// only while there are refused texts; the gate is re-drawn only when a box was found again)
let frame = 0;
new MutationObserver(() => {
  if (!PENDING.size || frame) return;
  frame = requestAnimationFrame(() => { frame = 0; if (reattachBad()) gate(); });
}).observe(document.documentElement, { childList: true, subtree: true });

/** What the case keeps, in words: the value, the default, or nothing. */
export function keptWords(value, dflt) {
  const v = String(value ?? '').trim();
  if (v) return v;
  const d = String(dflt ?? '').trim();
  return d ? `the default (${d})` : 'it empty';
}

/** Wire a text box that takes numbers: check on every keystroke (a corrected value clears the red at once), refuse
 *  on leaving. commit(text) is called with acceptable text only. o: { shape, label, kept() , host, key } */
export function numberBox(inp, commit, o) {
  const check = (final) => {
    const need = numberNeed(inp.value, o.shape || 'n');
    if (!need) { clearBad(inp); return true; }
    if (final) flagBad(inp, { label: o.label, need, kept: o.kept ? o.kept() : 'its value', host: o.host, key: o.key });
    return false;
  };
  inp.addEventListener('input', () => { if (BAD.has(inp)) check(false); });
  inp.addEventListener('change', () => { if (check(true)) commit(inp.value); });
  return inp;
}
