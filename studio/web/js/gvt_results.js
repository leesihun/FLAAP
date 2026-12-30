// Result cards of the ground vibration test methods (modal / correlation, modal / update): measured against computed
// modes, fitted parameters, shape agreement (MAC) as a coloured table. gvtCards(h) gets helpers of results_tab.js.

import { el, fmt, toast } from './util.js';
import { sequential } from './colormap.js';
import { gridTable } from './result_tiles.js';
import { keyLabel, keyUnit } from './labels.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const pct = (x, n = 2) => {
  if (!isNum(x)) return 'none';
  const a = Math.abs(x).toFixed(n);
  return `${Number(a) === 0 ? '' : x > 0 ? '+' : '−'}${a} %`;   // no "−0.00 %"
};
const note = (text) => el('div.desc.small.cnote', { text });
const listOf = (x) => (Array.isArray(x) ? x : isNum(x) ? [x] : []);

/** Words of the remark column of the fitted parameters (flaap gvt.update_parameters). */
const REMARK = {
  ok: 'fitted', 'at the limit': 'stopped at the largest allowed change', 'no influence': 'no influence on the measured modes',
  'not separable': 'only identified together with another parameter',
};
// kinds of flaap gvt.DECK_FACTORS
const DECK_KIND = { E: 'material stiffness', RHO: 'material density', T: 'shell thickness', A: 'section area', I: 'bending inertia', J: 'torsion constant', K: 'spring stiffness', M: 'point mass' };
/** 'young' -> its Studio label; 'E:1' (a Nastran deck property) -> 'E:1 (material stiffness, factor)'. */
export function paramWords(n) {
  const k = String(n).split(':')[0].toUpperCase();
  return String(n).includes(':') ? `${n} (${DECK_KIND[k] ? `${DECK_KIND[k]}, ` : ''}factor)` : `${keyLabel(n)}${keyUnit(n) ? ` [${keyUnit(n)}]` : ''}`;
}

/** The matrix as a table: darker = better agreement, the pairs outlined. */
function macTable(mac, testNo, pairOf) {
  const n = mac[0].length;
  const tbl = el('table.gvtmac', { 'aria-label': 'MAC of every measured mode with every computed mode' });
  tbl.append(el('tr', {}, el('th', { text: 'measured ↓  computed →' }), Array.from({ length: n }, (_, j) => el('th', { text: String(j + 1) }))));
  mac.forEach((row, i) => tbl.append(el('tr', {}, el('th', { text: `mode ${testNo[i] ?? i + 1}` }), row.map((v, j) => {
    const x = isNum(v) ? v : 0;
    return el(`td${pairOf[testNo[i]] === j + 1 ? '.pair' : ''}`, { text: isNum(v) ? v.toFixed(2) : '–', title: `measured mode ${testNo[i] ?? i + 1}, computed mode ${j + 1}: MAC ${fmt(x, 3)}`,
      style: { background: sequential(x), color: x > 0.55 ? '#fff' : 'var(--ink2)' } });
  }))));
  return tbl;
}

export function gvtCards(h) {
  const card = (main, title, btn, ...kids) => main.append(el('div.card.rheadline', {}, el('div.rhl-head', {}, el('h4', { text: title }), btn), ...kids));

  return async function show(run, res, main) {
    const d = await h.getJson(run, 'gvt.txt');
    const rows = Array.isArray(d.pairs) ? d.pairs : [];
    const upd = res.mode === 'update';
    const testNo = listOf(d.test_modes);
    const pairOf = Object.fromEntries(rows.map((r) => [r.test_mode, r.model_mode]));
    const path = h.caseOf(res);

    // 1. fitted parameters first: they are the result of an update
    const pars = Array.isArray(d.parameters) ? d.parameters : [];
    if (upd && pars.length) {
      const text = await h.text(run, 'updated_structure.txt').catch(() => '');
      const lines = text.split(/\r?\n/).filter((l) => l.trim() && !l.trim().startsWith('%'));
      const set = Object.fromEntries(lines.map((l) => { const m = l.trim().match(/^(\S+)\s+(.*)$/); return m ? [m[1], m[2]] : null; }).filter(Boolean));
      const btns = el('span', { style: { display: 'inline-flex', gap: '8px' } });
      if (lines.length) btns.append(el('button.btn.small', { type: 'button', title: 'Copy the fitted settings as config lines',
        onclick: () => navigator.clipboard.writeText(`${lines.join('\n')}\n`).then(() => toast('Fitted settings copied'), () => toast('The browser did not allow copying; the lines are in updated_structure.txt', true)) }, 'Copy config lines'));
      if (path && lines.length && h.openCase) btns.append(el('button.btn.small', { type: 'button', title: `Open ${path} in the editor as a PK flutter case with the fitted settings`,
        onclick: () => h.openCase(path, { method: ['flutter', 'pk'], set, key: Object.keys(set)[0] }) }, 'Use in a flutter run…'));
      card(main, 'Fitted parameters', btns, gridTable(['parameter', 'start value', 'fitted value', 'change', 'remark'],
        pars.map((p) => [paramWords(p.name), p.start, p.updated, pct(p.change_percent, 1), REMARK[p.remark] || p.remark])));
    }

    // 2. mode pairs
    if (rows.length) {
      const zeta = rows.some((r) => isNum(r.test_damping));
      const cols = ['measured mode', 'computed mode', 'measured [Hz]', 'computed [Hz]', ...(upd ? ['error before'] : []), upd ? 'error after' : 'frequency error', 'shape agreement (MAC)',
        ...(zeta ? ['measured damping'] : [])];
      const body = rows.map((r) => [r.test_mode, r.model_mode ?? 'none', r.test_hz, r.model_hz ?? 'none', ...(upd ? [pct(r.start_error_percent)] : []), pct(r.error_percent), isNum(r.mac) ? r.mac.toFixed(3) : 'none',
        ...(zeta ? [isNum(r.test_damping) ? `${fmt(100 * r.test_damping, 3)} %` : 'none'] : [])]);
      const mf = listOf(d.measured_frequencies);
      const btn = !upd && path && mf.length && h.openCase ? el('button.btn.small', { type: 'button',
        title: `Open ${path} in the editor as a PK flutter case in which these modes take their measured frequencies`,
        onclick: () => h.openCase(path, { method: ['flutter', 'pk'], set: { measured_frequencies: mf.join(', ') }, key: 'measured_frequencies' }) }, 'Use measured frequencies in a flutter run…') : null;
      const alone = testNo.filter((n) => !pairOf[n]), free = listOf(d.model_modes_without_test);
      card(main, 'Measured and computed modes', btn, gridTable(cols, body),
        note(`Error = (computed − measured) / measured. MAC 1 = the same shape, 0 = unrelated.${alone.length ? ` Measured modes without a computed partner: ${alone.join(', ')}.` : ''}${free.length ? ` Computed modes that were not measured: ${free.join(', ')}.` : ''}`));
    }

    // 3. MAC matrix
    const mac = Array.isArray(d.mac) ? d.mac : [];
    if (mac.length && Array.isArray(mac[0])) {
      const pts = (Array.isArray(d.points) ? d.points : []).filter((p) => isNum(p.agreement));
      const low = pts.length ? pts.reduce((a, b) => (b.agreement < a.agreement ? b : a)) : null;
      const btn = el('button.btn.small', { type: 'button', title: 'Open the Tables view: agreement per measuring point, MAC of the test with itself',
        onclick: () => h.showView('tables', { tables: { file: 'gvt.txt', table: null, want: pts.length ? 'points' : 'mac' } }) }, 'Open in Tables →');
      card(main, 'Shape agreement of every mode pair (MAC)', btn, el('div.gvtmac-box', {}, macTable(mac, testNo, pairOf)),
        note(`Outlined: the modes taken as a pair. A second dark cell in a row means two modes are hard to tell apart with these measuring points.${low ? ` Weakest measuring point: ${low.point} (agreement ${fmt(low.agreement, 3)} over all pairs).` : ''}`));
    }
  };
}
