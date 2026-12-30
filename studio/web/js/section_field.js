// Airfoil section inputs of the form: the thickness shape of the supersonic methods (thickness_section) as a list of
// shapes with their numbers, and the TSD sections along the span (tsd_sections) as a table. Both write the same text
// as the config file; a text they cannot show stays in the plain text box ("Edit as text").

import { el } from './util.js';
import { numberBox, keptWords } from './numfield.js';

const toks = (s) => String(s ?? '').trim().split(/[\s,]+/).filter(Boolean);
const base = (p) => String(p ?? '').replace(/\\/g, '/').replace(/^.*\//, '');
const isNum = (t) => String(t).trim() !== '' && Number.isFinite(Number(t));

/** shape -> [label, number boxes [label, hint, may stay empty]] (flaap.aero.section_thickness.section) */
const SHAPES = {
  '': ['None (flat plate)', []],
  naca: ['NACA 4-digit', [['Code', '0004', false]]],
  naca65a004: ['NACA 65A004', []],
  biconvex: ['Biconvex (circular arc)', [['Thickness / chord', '0.04', false]]],
  wedge: ['Double wedge', [['Thickness / chord', '0.04', false], ['Ridge at x / chord', '0.5', true]]],
  bevel: ['Flat with bevelled edges', [['Thickness / chord', '0.02', false], ['Front bevel / chord', '0.125', false], ['Rear bevel / chord', 'as front', true]]],
  file: ['From a section file', []],
  deck: ['From the ZAERO deck', []],
};

/** config text -> { kind, p: [numbers as text], path } or null when the list cannot show it. */
export function readThickness(text) {
  const t = toks(text);
  if (!t.length || (t.length === 1 && ['flat', 'none', '0'].includes(t[0].toLowerCase()))) return { kind: '', p: [] };
  const k = t[0].toLowerCase(), rest = t.slice(1);
  if (['naca65a004', 'deck'].includes(k)) return rest.length ? null : { kind: k, p: [] };
  if (/^naca\d{4}$/.test(k)) return rest.length ? null : { kind: 'naca', p: [k.slice(4)] };
  if (k in SHAPES && SHAPES[k][1].length) return rest.length <= SHAPES[k][1].length && rest.every(isNum) ? { kind: k, p: rest } : null;
  return rest.length ? null : { kind: 'file', p: [], path: t[0] };
}
/** the config text of a shape, or null while a number it needs is missing. */
export function writeThickness(kind, p, path) {
  if (kind === '') return '';
  if (kind === 'file') return path ? path : null;
  if (kind === 'naca') return /^\d{4}$/.test(p[0] || '') ? `naca${p[0]}` : null;
  const need = SHAPES[kind][1];
  if (need.some((n, i) => !n[2] && !isNum(p[i] ?? ''))) return null;
  return [kind, ...need.map((_, i) => p[i]).filter((x) => isNum(x ?? ''))].join(', ');
}

/** half thickness t(x)/2 of the shapes that are a formula; null for the others. */
function shapeFn(kind, p) {
  const n = p.map(Number), T = n[0];
  if (kind === 'naca') { const t = Number((p[0] || '').slice(2)) / 100; return t > 0 ? (x) => 5 * t * (0.2969 * Math.sqrt(x) - 0.126 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1015 * x ** 4) : null; }
  if (!(T > 0)) return null;
  if (kind === 'biconvex') return (x) => 2 * T * x * (1 - x);
  if (kind === 'wedge') { const m = n[1] > 0 && n[1] < 1 ? n[1] : 0.5; return (x) => T / 2 * Math.min(x / m, (1 - x) / (1 - m)); }
  if (kind === 'bevel') { const f = n[1], a = n[2] > 0 ? n[2] : f; return f > 0 ? (x) => T / 2 * Math.min(1, x / f, (1 - x) / a) : null; }
  return null;
}
const NS = 'http://www.w3.org/2000/svg';
/** the outline to scale, chord 220 px; null when there is no formula. */
function outline(kind, p) {
  const f = shapeFn(kind, p);
  if (!f) return null;
  const C = 220, xs = [];
  for (let i = 0; i <= 80; i++) xs.push((1 - Math.cos(Math.PI * i / 80)) / 2);
  if (kind === 'wedge' || kind === 'bevel') xs.push(...[Number(p[1]) || 0.5, 1 - (Number(p[2]) || Number(p[1]) || 0.5)].filter((x) => x > 0 && x < 1));
  xs.sort((a, b) => a - b);
  const H = Math.max(10, Math.ceil(2 * Math.max(...xs.map(f)) * C) + 6), y0 = H / 2;
  const at = (x, s) => `${(4 + x * C).toFixed(1)},${(y0 - s * f(x) * C).toFixed(2)}`;
  const svg = document.createElementNS(NS, 'svg'), g = document.createElementNS(NS, 'polygon');
  svg.setAttribute('viewBox', `0 0 ${C + 8} ${H}`); svg.setAttribute('class', 'section-outline');
  svg.setAttribute('role', 'img'); svg.setAttribute('aria-label', 'Section outline to scale, leading edge on the left');
  g.setAttribute('points', [...xs.map((x) => at(x, 1)), ...[...xs].reverse().map((x) => at(x, -1))].join(' '));
  svg.append(g);
  return svg;
}

function uploadButton(text, key, multiple, done, fail) {
  const picker = el('input', { type: 'file', hidden: true, multiple, 'data-upload-for': key });
  const btn = el('button.btn.small', { type: 'button', text, title: 'Upload from this computer; the case then names the copy on the server' });
  btn.addEventListener('click', () => picker.click());
  picker.addEventListener('change', async () => {
    const fs = [...picker.files]; picker.value = '';
    try { for (const f of fs) await done(f); } catch (e) { fail(e); }
  });
  return [btn, picker];
}

const chosen = new WeakMap();      // case -> { key: shape picked but not complete yet }: kept when the form is drawn again

/** The shape list of thickness_section. o: { model, text(), write(t), label, deckHas, upload(file) -> {path,name}, fail(e) }.
 *  Returns { box, odd }: odd = the text of the case is not one of the shapes (the text box shows it). */
export function thicknessField(o) {
  const got = readThickness(o.text());
  const memo = chosen.get(o.model) || {};
  chosen.set(o.model, memo);
  let st = got || { kind: 'odd', p: [] };
  if (got && got.kind === '' && memo[o.key]) st = { kind: memo[o.key], p: [] };
  const kinds = Object.keys(SHAPES).filter((k) => k !== 'deck' || o.deckHas || st.kind === 'deck');
  const sel = el('select', { 'aria-label': `${o.label}: shape`, 'data-shape': o.key },
    kinds.map((k) => el('option', { value: k, text: SHAPES[k][0], selected: k === st.kind })));
  if (st.kind === 'odd') sel.append(el('option', { value: 'odd', text: 'As written below', selected: true }));
  const body = el('div.section-body');
  const box = el('div.section-field', {}, sel, body);
  const put = () => {
    const t = writeThickness(st.kind, st.p, st.path);
    if (t === null) memo[o.key] = st.kind; else delete memo[o.key];
    if ((t || '') !== String(o.text() ?? '').trim()) o.write(t || '');
    draw();
  };
  let pic = null, note = null;
  const draw = () => {
    const f = outline(st.kind, st.p);
    pic.replaceChildren(...(f ? [f] : []));
    const t = st.kind === 'odd' ? '' : writeThickness(st.kind, st.p, st.path);
    note.textContent = t === null ? (st.kind === 'file' ? 'Upload a file of x/c, z/c points: the whole outline, upper surface first.' : st.kind === 'naca' ? 'Type the four digits; until then the wing is flat.' : 'Fill in the numbers; until then the wing is flat.')
      : st.kind === 'deck' ? 'Each panel gets the section of its PAFOIL7 card.' : '';
    note.hidden = !note.textContent;
  };
  const build = () => {
    const need = (SHAPES[st.kind] || ['', []])[1];
    pic = el('div'); note = el('div.help.one.choice-desc');
    const rows = need.map((n, i) => {
      const x = el('input', { value: st.p[i] ?? '', placeholder: n[1], inputmode: 'decimal', spellcheck: false, 'aria-label': `${o.label}: ${n[0].toLowerCase()}` });
      numberBox(x, () => { st.p[i] = x.value.trim(); put(); }, { label: `${o.label}, ${n[0].toLowerCase()}`, key: o.key, kept: () => keptWords(st.p[i]) });
      return el('label.section-num', {}, el('span', { text: n[0] }), x);
    });
    const file = st.kind !== 'file' ? [] : [el('div.shipped-row', {},
      ...uploadButton(st.path ? 'Replace the file…' : 'Upload section file…', o.key, false, async (f) => { const r = await o.upload(f); st.path = r.path; put(); build(); }, o.fail),
      el('span.small', { text: st.path ? base(st.path) : '', title: st.path || null }))];
    body.replaceChildren(...rows, ...file, pic, note);
    draw();
  };
  sel.addEventListener('change', () => { st = { kind: sel.value, p: [] }; put(); build(); body.querySelector('input:not([hidden])')?.focus(); });
  build();
  return { box, odd: st.kind === 'odd' };
}

/** config text of tsd_sections -> rows [[span fraction, section]], 'deck', or null when it is no list of pairs. */
export function readSections(text) {
  const t = toks(text);
  if (t.length === 1 && t[0].toLowerCase() === 'deck') return 'deck';
  if (t.length % 2 || t.some((x, i) => i % 2 === 0 && !isNum(x))) return null;
  const rows = [];
  for (let i = 0; i < t.length; i += 2) rows.push([t[i], t[i + 1]]);
  return rows;
}

/** The table of tsd_sections: a span fraction and a section (NACA name or file) per row. Same options as thicknessField. */
export function sectionsField(o) {
  const got = readSections(o.text());
  if (got === null) return { box: el('div'), odd: true };
  let deck = got === 'deck', rows = deck ? [] : got;
  const box = el('div.section-field');
  const list = `${o.key}-names`;
  const write = (t) => { if (t !== String(o.text() ?? '').trim()) o.write(t); };
  // written when every row is complete: a half-typed row would be an error the user is just about to correct
  const put = () => {
    if (deck) { write('deck'); return; }
    const full = rows.filter(([a, b]) => a !== '' || b !== '');
    if (full.every(([a, b]) => a !== '' && b !== '')) {
      rows.sort((a, b) => (a[0] === '') - (b[0] === '') || Number(a[0]) - Number(b[0]));      // root to tip, as the table reads
      write(full.sort((a, b) => Number(a[0]) - Number(b[0])).map((r) => r.join(' ')).join(', '));
    }
  };
  const draw = () => {
    const parts = [];
    if (o.deckHas || deck) {
      const c = el('input', { type: 'checkbox', checked: deck });
      c.addEventListener('change', () => { deck = c.checked; if (deck) write('deck'); else { rows = []; write(''); } draw(); });
      parts.push(el('label.chk', { title: 'Thickness and camber of the PAFOIL7 cards, panel by panel' }, c, ' From the ZAERO deck'));
    }
    if (!deck) {
      if (rows.length) {
        parts.push(el('div.pairs', { 'data-pairs': o.key },
          el('div.pairs-h', {}, el('span', { text: 'Span fraction' }), el('span', { text: 'Section' }), el('span')),
          rows.map((r, i) => {
            const y = el('input', { value: r[0], inputmode: 'decimal', spellcheck: false, placeholder: '0 … 1', 'aria-label': `${o.label}: row ${i + 1} span fraction` });
            numberBox(y, () => { r[0] = y.value.trim(); put(); if (rows[i] !== r) draw(); }, { label: `${o.label}, row ${i + 1} span fraction`, key: o.key, kept: () => keptWords(r[0]) });
            const file = /[\\/.]/.test(r[1]);
            const s = el('input', { value: file ? base(r[1]) : r[1], list, spellcheck: false, placeholder: 'naca0012', title: file ? r[1] : null, 'aria-label': `${o.label}: row ${i + 1} section` });
            s.addEventListener('change', () => { r[1] = s.value.trim().replace(/[\s,]+/g, ''); s.title = ''; put(); if (rows[i] !== r) draw(); });
            return el('div.pairs-r', {}, y, s, el('button.btn.small.icon', { type: 'button', title: 'Remove this row', text: '✕', onclick: () => { rows.splice(i, 1); put(); draw(); } }));
          }),
          el('datalist', { id: list }, ['naca0012', 'naca0010', 'naca2412', 'naca65a004', 'biconvex6', 'flat'].map((n) => el('option', { value: n })))));
      }
      const add = el('button.btn.small', { type: 'button', text: '+ Section', title: 'A section at a span fraction: 0 = root, 1 = tip',
        onclick: () => { if (!rows.length) rows.push(['0', ''], ['1', '']); else rows.push(['', '']); draw(); [...box.querySelectorAll('.pairs-r input')].find((x) => !x.value)?.focus(); } });
      parts.push(el('div.shipped-row', {}, add, ...uploadButton('Upload section file…', o.key, true, async (f) => {
        const r = await o.upload(f);
        // the row that names this file, else the empty rows, else a new row to give a span fraction
        const own = rows.filter((x) => base(x[1]).toLowerCase() === base(r.path).toLowerCase());
        const free = rows.filter((x) => x[1] === '');
        if (!rows.length) rows = [['0', r.path], ['1', r.path]];
        else if (own.length) own.forEach((x) => { x[1] = r.path; });
        else if (free.length) free[0][1] = r.path;
        else rows.push(['', r.path]);
        put(); draw();
      }, o.fail)));
      if (!rows.length) parts.push(el('div.help.one.choice-desc', { text: 'None: the thickness and camber fields hold for the whole span.' }));
    }
    box.replaceChildren(...parts);
  };
  draw();
  return { box, odd: false };
}
