// The "Parameter study" card of the Run step: vary one or two settings of the case and run it for every value.
// It edits the keys study_key / study_values / study_key2 / study_values2 (study_outputs only when the case has it).
// The settings to choose from come from the server (/api/study), the values as the solver reads them from the check
// of the case (d.study), so the card never has its own idea of what can be varied.

import { api } from './api.js';
import { el, $, clear, nOf, toast } from './util.js';

export const STUDY_KEYS = ['study_key', 'study_values', 'study_key2', 'study_values2', 'study_outputs'];
const RANGE = /^\s*([^\s:,]+):([^\s:,]+):(\d+)\s*$/;
const ROWS = [['study_key', 'study_values'], ['study_key2', 'study_values2']];

const C = { ctx: null, list: [], max: 200, listFor: null, loading: '', error: '', open: false, second: false, mode: {}, sig: '' };

export const hasStudy = (values) => STUDY_KEYS.some((k) => String(values[k] ?? '').trim() !== '');
/** The study of the last check, when that check is of the case as it is now. */
export const studyOf = (diag) => (diag && diag.study) || null;
/** Another case was loaded: the card starts closed, with that case's settings. */
export function forgetStudy() { Object.assign(C, { open: false, second: false, mode: {}, sig: '', listFor: null, list: [], error: '' }); }

/** The setting of a study_key text, however it is written (surface1:root_chord or surface1:5). */
const find = (key) => { const k = String(key || '').trim().toLowerCase(); return C.list.find((c) => c.key === k) || C.list.find((c) => k && c.also === k) || null; };
/** 'kg/m^3' -> 'kg/m³' */
export const unitText = (u) => String(u || '').replace(/\^2/g, '²').replace(/\^3/g, '³');
const withUnit = (v, u) => (u && v !== '' && Number.isFinite(Number(v)) ? `${v} ${unitText(u)}` : `${v}`);
const nowText = (c) => (c.now === null || c.now === '' ? 'not set' : c.words.length ? C.ctx.wordText(c.now, c.key) : c.path ? showVal(c.now) : withUnit(c.now, c.unit));
const showVal = (v) => (/[\\/]/.test(v) ? v.split(/[\\/]/).pop() : v);
/** "0, 0.3, 0.5 (3 values)" for the line under the box; long lists keep their ends. */
function valuesText(s, what = 'value') {
  const v = s.values, u = s.unit ? ` ${unitText(s.unit)}` : '';
  const txt = v.length <= 10 ? v.join(', ') : `${v.slice(0, 6).join(', ')} … ${v.slice(-2).join(', ')}`;
  return `${nOf(v.length, what)}: ${txt}${u}`;
}
/** One line for the case summary: "Mach number 0, 0.3, 0.5 × Thickness 3, 4 mm". */
export function studyText(st) {
  return st.settings.map((s) => {
    const v = s.values;                                 // words and file names as the check writes them
    const num = v.every((x) => Number.isFinite(Number(x)));
    const list = v.length <= 5 ? v.join(', ') : num ? `${v[0]} to ${v[v.length - 1]}, ${v.length} values` : `${v.slice(0, 3).join(', ')} and ${v.length - 3} more`;
    return `${s.label} ${list}${s.unit ? ` ${unitText(s.unit)}` : ''}`;
  }).join(' × ');
}

// ------------------------------------------------------------------ the settings of this case (server)
function loadList() {
  const { text, source } = C.ctx;
  const strip = text.split('\n').filter((l) => !/^\s*study_/.test(l)).join('\n');
  const key = `${source || ''}|${strip}`;
  if (C.listFor === key || C.loading === key) return;
  C.loading = key;
  api.study(strip, source).then((r) => {
    if (C.loading !== key) return;
    C.list = r.settings || []; C.max = r.max_runs || 200; C.error = r.error || ''; C.listFor = key;
  }).catch((e) => { C.error = e.message; C.listFor = key; })
    .finally(() => { if (C.loading === key) { C.loading = ''; renderStudyCard(C.ctx); } });
}

// ------------------------------------------------------------------ the list to pick a setting from
/** A button that shows the chosen setting; it opens a search box over the list of settings. */
function picker(name, value, taken, onpick) {
  const c = find(value);
  const btn = el('button.study-pick', { type: 'button', name, 'aria-haspopup': 'listbox', 'aria-expanded': 'false' },
    value ? el('span.sp-name', { text: c ? c.label : value }) : el('span.sp-name.dim', { text: 'Choose a setting…' }),
    c ? el('span.sp-now', { text: `now ${nowText(c)}` }) : null, el('span.sp-arrow', { 'aria-hidden': 'true', text: '▾' }));
  const box = el('div.study-picker', {}, btn);
  let pop = null, active = -1, shown = [];
  const close = (focus) => {
    if (!pop) return;
    pop.remove(); pop = null; btn.setAttribute('aria-expanded', 'false');
    document.removeEventListener('pointerdown', outside, true);
    if (focus) btn.focus();
  };
  const outside = (e) => { if (!box.contains(e.target)) close(false); };
  const choose = (s) => { close(true); onpick(s.key); };
  const open = () => {
    if (pop) { close(true); return; }
    const q = el('input', { type: 'text', placeholder: 'Search: Mach number, thickness, tip chord…', spellcheck: false, role: 'combobox',
      'aria-label': 'Search the settings of this case', 'aria-expanded': 'true', 'aria-controls': `${name}-list`, autocomplete: 'off' });
    const ul = el('ul', { id: `${name}-list`, role: 'listbox', 'aria-label': 'Settings of this case' });
    const mark = (i) => {
      active = i;
      const os = [...ul.querySelectorAll('[role="option"]')];
      os.forEach((o, j) => o.setAttribute('aria-selected', String(j === i)));
      if (os[i]) { os[i].scrollIntoView({ block: 'nearest' }); q.setAttribute('aria-activedescendant', os[i].id); } else q.removeAttribute('aria-activedescendant');
    };
    const fill = () => {
      const w = q.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
      const hay = (s) => `${s.label} ${s.group} ${s.key}`.toLowerCase();
      shown = C.list.filter((s) => s.offer && s !== find(taken) && w.every((x) => hay(s).includes(x)));
      if (w.length) shown.sort((a, b) => Number(!a.label.toLowerCase().startsWith(w[0])) - Number(!b.label.toLowerCase().startsWith(w[0])));
      clear(ul);
      let head = null;
      shown.forEach((s, i) => {
        const h = w.length ? '' : s.set ? 'Set in this case' : 'Not set in this case (default value shown)';
        if (h && h !== head) { head = h; ul.append(el('li.sp-head', { role: 'presentation', text: h })); }
        ul.append(el('li', { role: 'option', id: `${name}-o${i}`, 'aria-selected': 'false', 'data-value': s.key, title: s.key,
          onpointerdown: (e) => e.preventDefault(), onclick: () => choose(s) },
        el('span.sp-name', { text: s.label }), el('span.cfgkey.mono', { text: s.key }), el('span.sp-now', { text: nowText(s) })));
      });
      if (!shown.length) ul.append(el('li.sp-head', { role: 'presentation', text: C.loading ? 'Reading the settings of this case…' : C.error ? `The settings could not be read: ${C.error}` : C.list.length ? 'No setting with this name.' : 'No settings yet: choose the job and the structure first.' }));
      mark(shown.length && w.length ? 0 : Math.max(-1, shown.indexOf(c)));
    };
    q.addEventListener('input', fill);
    q.addEventListener('keydown', (e) => {
      if (e.key === 'ArrowDown' || e.key === 'ArrowUp') { e.preventDefault(); if (shown.length) mark((active + (e.key === 'ArrowDown' ? 1 : -1) + shown.length) % shown.length); }
      else if (e.key === 'Enter') { e.preventDefault(); if (shown[active]) choose(shown[active]); }
      else if (e.key === 'Escape') { e.preventDefault(); e.stopPropagation(); close(true); }
      else if (e.key === 'Tab') close(false);
    });
    pop = el('div.sp-pop', {}, q, ul);
    pop.fill = fill;
    box.append(pop);
    btn.setAttribute('aria-expanded', 'true');
    document.addEventListener('pointerdown', outside, true);
    fill(); q.focus();
    pop.scrollIntoView({ block: 'nearest' });
  };
  btn.addEventListener('click', open);
  btn.addEventListener('keydown', (e) => { if (e.key === 'ArrowDown' && !pop) { e.preventDefault(); open(); } });
  box.refill = () => { if (pop) { pop.fill(); pop.scrollIntoView({ block: 'nearest' }); } };
  return box;
}

// ------------------------------------------------------------------ the values
/** The control for the values: buttons for a setting with fixed choices, else a list or "from, to, how many". */
function valuesControl(kv, c) {
  const v = C.ctx.values;
  const text = String(v[kv] ?? '');
  const commit = (t) => { const s = String(t).trim(); if (s) v[kv] = s; else delete v[kv]; C.ctx.change(); };
  if (c && c.words.length) {
    const on = new Set(text.split(/[\s,]+/).filter(Boolean).map((x) => x.toLowerCase()));
    if (c.words.includes('true')) for (const [a, b] of [['yes', 'true'], ['on', 'true'], ['1', 'true'], ['no', 'false'], ['off', 'false'], ['0', 'false']]) if (on.delete(a)) on.add(b);
    return el('div.study-words', { 'data-key': kv, role: 'group', 'aria-label': 'Values to run' }, c.words.map((w) => {
      const b = el('button.btn.small' + (on.has(w.toLowerCase()) ? '.on' : ''), { type: 'button', 'aria-pressed': String(on.has(w.toLowerCase())), title: w,
        text: w === 'true' ? 'yes' : w === 'false' ? 'no' : C.ctx.wordText(w, c.key) });
      b.addEventListener('click', () => {
        if (on.has(w.toLowerCase())) on.delete(w.toLowerCase()); else on.add(w.toLowerCase());
        b.classList.toggle('on'); b.setAttribute('aria-pressed', String(b.classList.contains('on')));
        commit(c.words.filter((x) => on.has(x.toLowerCase())).join(', '));
      });
      return b;
    }));
  }
  const m = RANGE.exec(text);
  const spaced = C.mode[kv] ? C.mode[kv] === 'range' : !!m;
  const list = el('input', { name: kv, value: text, spellcheck: false, 'aria-label': 'Values',
    placeholder: c && c.path ? 'file 1, file 2' : 'values separated by commas' });
  list.addEventListener('change', () => commit(list.value));
  if (c && c.path) {                         // files: their paths, or copies of files of this computer
    const pick = el('input', { type: 'file', hidden: true, multiple: true });
    const btn = el('button.btn.small', { type: 'button', text: 'Add files…', title: 'Upload files from this computer and add them to the values', onclick: () => pick.click() });
    pick.addEventListener('change', async () => {
      const files = [...pick.files]; pick.value = '';
      const got = [list.value.trim()].filter(Boolean);
      btn.disabled = true;
      try { for (const f of files) got.push((await api.upload(f)).path); } catch (e) { toast(`Upload: ${e.message}`, true); }
      btn.disabled = false;
      list.value = got.join(', '); commit(list.value);
    });
    return el('div.study-values', {}, list, btn, pick);
  }
  const parts = ['From', 'To', 'Values'].map((t, i) => {
    const x = el('input', { value: m ? m[i + 1] : '', spellcheck: false, 'aria-label': i === 2 ? 'How many values' : t, inputmode: 'decimal', ...(i === 0 ? { name: kv } : {}) });
    x.addEventListener('change', () => {
      const [a, b, n] = parts.map((p) => p.value.trim());
      if (a && b && n) commit(`${a}:${b}:${n}`); else if (v[kv]) commit('');
    });
    return x;
  });
  const seg = el('div.seg', { role: 'group', 'aria-label': 'How the values are given' },
    [['list', 'List'], ['range', 'Evenly spaced']].map(([id, t]) => el('button' + ((id === 'range') === spaced ? '.active' : ''),
      { type: 'button', text: t, 'aria-pressed': String((id === 'range') === spaced), onclick: () => {
        if ((id === 'range') === spaced) return;
        C.mode[kv] = id;
        const st = studyOf(C.ctx.diag), vals = st?.settings.find((s) => s.key === String(v[kv === 'study_values' ? 'study_key' : 'study_key2']).trim().toLowerCase())?.values;
        const num = vals && vals.length > 1 && vals.every((x) => Number.isFinite(Number(x)));
        if (num) v[kv] = id === 'range' ? `${vals[0]}:${vals[vals.length - 1]}:${vals.length}` : vals.join(', ');
        else if (id === 'range') delete v[kv];
        C.ctx.change();
        $('#studyCard')?.querySelector(`[name="${kv}"]`)?.focus();
      } })));
  return el('div.study-values', { 'data-key': spaced ? kv : null }, seg,
    spaced ? el('div.study-range', {}, ['From', 'to', 'in'].flatMap((t, i) => [el('span', { text: t }), parts[i]]), el('span', { text: 'values' })) : list);
}

// ------------------------------------------------------------------ the card
/** ctx: { values, text, source, diag (check of this text, or null), change(), mark(), wordText(word, key) } */
export function renderStudyCard(ctx) {
  C.ctx = ctx;
  const card = $('#studyCard');
  if (!card) return;
  const v = ctx.values;
  const given = hasStudy(v);
  const shown = given || C.open;
  if (shown) loadList();
  const second = C.second || !!(v.study_key2 || v.study_values2);
  const kind = (k, kv) => { const c = find(v[k]); return [v[k] || '', c ? c.now : null, c ? c.words.length : -1, C.mode[kv] || (RANGE.test(String(v[kv] ?? '')) ? 'range' : 'list')]; };
  const sig = JSON.stringify([shown, second, kind(...ROWS[0]), second && kind(...ROWS[1]), 'study_outputs' in v]);
  if (sig !== C.sig || !card.firstChild) {
    C.sig = sig;
    const had = card.contains(document.activeElement) ? document.activeElement.getAttribute('name') : null;
    build(card, shown, second, v);
    if (had) card.querySelector(`[name="${had}"]`)?.focus();
    if (shown) ctx.mark();
  } else {
    for (const x of card.querySelectorAll('input[name]')) {
      if (x === document.activeElement || x.closest('.study-range')) continue;
      if (x.value !== String(v[x.name] ?? '')) x.value = String(v[x.name] ?? '');
    }
    for (const p of card.querySelectorAll('.study-picker')) p.refill();
  }
  say(card, v);
}

function build(card, shown, second, v) {
  clear(card);
  const intro = 'Run this case for several values of one or two settings and compare the results.';
  if (!shown) {
    card.append(el('div.study-off', {}, el('span', { text: intro }),
      el('button.btn', { type: 'button', id: 'studyStart', onclick: () => {
        C.open = true; renderStudyCard(C.ctx); card.querySelector('.study-pick')?.click();
      } }, 'Vary a setting…')));
    return;
  }
  const row = (label, ctrl, note) => el('div.form-row', {}, el('label', {}, el('span.lbl', { text: label })), el('div.study-ctrl', {}, ctrl, note));
  const setting = (i) => {
    const [k, kv] = ROWS[i];
    const c = find(v[k]);
    const other = String(v[ROWS[1 - i][0]] || '').trim().toLowerCase();
    const out = [row(i ? 'Second setting' : 'Setting to vary', picker(k, v[k] ? String(v[k]) : '', other, (key) => {
      if (key === String(v[k] || '').trim().toLowerCase()) return;
      v[k] = key; delete v[kv]; delete C.mode[kv];              // other values belong to the other setting
      const s = find(key);                                      // choices and files start with the present one, a yes / no with both
      if (s && s.words.length === 2) v[kv] = s.words.join(', ');
      else if (s && s.now && (s.path || s.words.includes(s.now))) v[kv] = /,/.test(s.now) ? `"${s.now}"` : s.now;   // a comma parts the values
      C.ctx.change();
      const x = card.querySelector(`[name="${kv}"], [data-key="${kv}"] button`);
      x?.focus();
    }))];
    if (v[k]) out.push(row('Values to run', valuesControl(kv, c), c && c.words.length ? null : el('div.study-note', { 'data-for': kv })));
    return el('div.study-set', {}, out, i || (second && v.study_key) ? el('button.btn.small.ghost.study-x', { type: 'button', title: i ? 'Vary the first setting only' : 'Vary the second setting only',
      'aria-label': `Remove this setting`, onclick: () => {
        if (!i) { v.study_key = v.study_key2; v.study_values = v.study_values2; C.mode.study_values = C.mode.study_values2;
          for (const x of ['study_key', 'study_values']) if (v[x] === undefined) delete v[x]; }
        delete v.study_key2; delete v.study_values2; delete C.mode.study_values2; C.second = false; C.ctx.change();
      } }, '×') : null);
  };
  card.append(el('p.study-intro', { text: intro }), setting(0));
  if (second) card.append(setting(1));
  if ('study_outputs' in v) {
    const x = el('input', { name: 'study_outputs', value: v.study_outputs || '', spellcheck: false, placeholder: 'main results of the analysis' });
    x.addEventListener('change', () => { const s = x.value.trim(); if (s) v.study_outputs = s; else delete v.study_outputs; C.ctx.change(); });
    card.append(row('Results to compare', x));
  }
  card.append(el('div.study-foot', {}, el('span.study-count', {}),
    !second && v.study_key ? el('button.btn.small', { type: 'button', onclick: () => {
      C.second = true; renderStudyCard(C.ctx); [...card.querySelectorAll('.study-pick')].pop()?.click();
    } }, '+ Second setting') : null,
    el('button.btn.small.ghost', { type: 'button', onclick: () => {
      for (const k of STUDY_KEYS) delete v[k];
      forgetStudy(); C.ctx.change();
    } }, v.study_key ? 'Remove the study' : 'Cancel')));
}

/** The lines that follow the check: the values as they are read, and how many runs they make. */
function say(card, v) {
  const st = studyOf(C.ctx.diag);
  for (const n of card.querySelectorAll('.study-note')) {
    const k = String(v[n.dataset.for === 'study_values' ? 'study_key' : 'study_key2'] || '').trim().toLowerCase();
    const s = st && st.settings.find((x) => x.key === k);
    const c = find(k);
    const t = s ? valuesText(s, c && c.path ? 'file' : 'value') : String(v[n.dataset.for] ?? '').trim() ? '' : c && c.unit ? `In ${unitText(c.unit)}, for example ${example(c)}` : c && Number.isFinite(Number(c.now)) && c.now !== null ? `For example ${example(c)}` : '';
    if (C.ctx.diag || t) n.textContent = t;
  }
  const count = card.querySelector('.study-count');
  if (!count) return;
  if (!st) { if (C.ctx.diag) count.textContent = ''; return; }
  const run = st.n_runs - st.n_left_out;
  count.textContent = `${nOf(run, 'run')}${st.settings.length > 1 ? ` (${st.settings.map((s) => s.values.length).join(' × ')} values)` : ''}`
    + `${st.n_left_out ? `, ${st.n_left_out} left out` : ''}`;
}
/** Three values around the present one, only as an example of how they are written. */
function example(c) {
  const x = Number(c.now);
  if (/mach/.test(c.key) && x < 0.3) return '0.3, 0.5, 0.7';
  if (c.now === null || !Number.isFinite(x) || x === 0) return '1, 2, 3';
  if (Number.isInteger(x) && Math.abs(x) < 20) return [x, x + 1, x + 2].join(', ');
  return [0.9, 1, 1.1].map((f) => String(Number((x * f).toPrecision(3)))).join(', ');
}
