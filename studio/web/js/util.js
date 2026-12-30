// Small DOM / number helpers shared by every module.

/** Create an element: el('div.cls#id', {attr}, children...) */
export function el(spec, attrs = {}, ...children) {
  const m = spec.match(/^([a-z0-9]+)?((?:[.#][\w-]+)*)$/i);
  const node = document.createElement((m && m[1]) || 'div');
  if (m && m[2]) {
    for (const part of m[2].match(/[.#][\w-]+/g)) {
      if (part[0] === '.') node.classList.add(part.slice(1)); else node.id = part.slice(1);
    }
  }
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === undefined || v === null || v === false) continue;
    if (k === 'style' && typeof v === 'object') Object.assign(node.style, v);
    else if (k.startsWith('on') && typeof v === 'function') node.addEventListener(k.slice(2), v);
    else if (k === 'text') node.textContent = v;
    else if (k === 'html') node.innerHTML = v;
    else if (k in node && typeof v !== 'string') node[k] = v;
    else node.setAttribute(k, v === true ? '' : v);
  }
  for (const c of children.flat()) {
    if (c === null || c === undefined || c === false) continue;
    node.append(c instanceof Node ? c : document.createTextNode(String(c)));
  }
  return node;
}

export const $ = (sel, root = document) => root.querySelector(sel);
export const $$ = (sel, root = document) => [...root.querySelectorAll(sel)];

export function clear(node) { while (node.firstChild) node.removeChild(node.firstChild); return node; }

/** Engineering number format with ~sig significant digits. */
export function fmt(v, sig = 4) {
  if (v === null || v === undefined || Number.isNaN(v)) return '–';
  if (typeof v !== 'number') return String(v);
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a >= 1e6 || a < 1e-3) return v.toExponential(Math.max(0, sig - 1)).replace('e+', 'e').replace(/\.?0+e/, 'e');
  const s = Number(v.toPrecision(sig));
  return String(s);
}

export function debounce(fn, ms) {
  let t = null;
  return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); };
}

let toastTimer = null;
/** One short message at a time, top right (a new one replaces the old); errors stay a little longer. */
export function toast(msg, isErr = false, ms = 0) {
  const t = document.getElementById('toast');
  t.textContent = msg;
  t.classList.toggle('err', !!isErr);
  t.hidden = false;
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => { t.hidden = true; }, ms || (isErr ? 5000 : 2800));
}

/** Size a canvas to its CSS box with devicePixelRatio; returns {w, h, dpr, ctx}. */
export function fitCanvas(canvas) {
  const dpr = window.devicePixelRatio || 1;
  const r = canvas.getBoundingClientRect();
  const w = Math.max(1, Math.round(r.width)), h = Math.max(1, Math.round(r.height));
  if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
  }
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { w, h, dpr, ctx };
}

/** Categorical series colours (validated order; text stays in ink colours). */
export const SERIES = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647',
  '#3f6f91', '#b76b2a', '#126b57', '#7d8884'];
export const seriesColor = (i) => SERIES[i % SERIES.length];

/** Surface colours in the planform editor. */
export const SURF_COLORS = ['#126b57', '#3f6f91', '#b76b2a', '#6a4ce2', '#b84d48', '#008a17'];

/** A small "?" that opens a text bubble: the place for any help longer than one line. `corner` pins it to the top
 *  right of its (position: relative) parent, `text` may be a string or nodes. Click again or elsewhere closes it. */
export function qmark(text, { corner = false, title = 'More' } = {}) {
  const d = el('details.qmark' + (corner ? '.corner' : ''), {}, el('summary', { title, 'aria-label': title, tabindex: -1, text: '?' }),
    el('div.help.bubble', {}, ...(Array.isArray(text) ? text : [text])));
  d.addEventListener('toggle', () => {
    const bub = d.querySelector(':scope > .help.bubble');
    if (!d.open) { if (bub) bub.removeAttribute('style'); return; }
    // placed against the viewport (a narrow side panel clips an absolutely placed bubble): under the "?", kept on screen
    if (bub) {
      const r = d.firstElementChild.getBoundingClientRect();
      const w = Math.min(320, window.innerWidth - 16);
      Object.assign(bub.style, { position: 'fixed', width: `${w}px`, right: 'auto', zIndex: 60,
        left: `${Math.max(8, Math.min(r.right - w, window.innerWidth - w - 8))}px`, top: `${r.bottom + 4}px` });
      const b = bub.getBoundingClientRect();
      if (b.bottom > window.innerHeight - 8) bub.style.top = `${Math.max(8, r.top - 4 - b.height)}px`;
    }
    const close = () => { d.open = false; document.removeEventListener('mousedown', off, true); document.removeEventListener('scroll', onScroll, true); };
    const off = (e) => { if (!d.contains(e.target)) close(); };
    const onScroll = (e) => { if (!(bub && bub.contains(e.target))) close(); };
    document.addEventListener('mousedown', off, true);
    document.addEventListener('scroll', onScroll, true);
  });
  d.addEventListener('keydown', (e) => { if (e.key === 'Escape' && d.open) { d.open = false; d.firstElementChild.focus(); } });
  return d;
}

/** "1 warning", "3 warnings" (word, optional plural form). */
export const nOf = (n, word, many = word + 's') => `${n} ${n === 1 ? word : many}`;

// A label inside a sentence: first letter small, except acronyms (TSD, RFA), names (Mach, Nastran) and "part: label" texts
const NAMES = /^(Mach|Rayleigh|Young's|Poisson|Reynolds|Euler|Nastran|Gmsh|Studio|Newton|Murman|Engquist|Nyquist|Roger|Guyan|Dryden|Houbolt|Theodorsen|Prandtl|Van Dyke|Von K|Monte Carlo)/;
export const inSentence = (s) => (!s || NAMES.test(s) || /^\S?[A-Z]/.test(s.slice(1)) || s.includes(':') ? s : s[0].toLowerCase() + s.slice(1));
