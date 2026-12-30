// Result page of a parameter study (study.txt): one chart of any result against a setting, and the table of all runs,
// each of which opens as a result page of its own. studyCards(h) gets helpers of results_tab.js.

import { el, clear, fmt, nOf, SERIES, toast, inSentence as lower } from './util.js';
import { OPTION_WORDS } from './labels.js';
import { unitText } from './study_tab.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const val = (v, unit) => (isNum(v) ? `${fmt(v, 6)}${unit ? ` ${unitText(unit)}` : ''}` : 'none');
/** Two curves with the same six digits everywhere are drawn as one. */
const same = (a, b) => (isNum(a) && isNum(b) ? Math.abs(a - b) <= 1e-6 * Math.max(Math.abs(a), Math.abs(b)) : isNum(a) === isNum(b));

/** A value of a setting as the forms write it: words for choices, "yes / no" for switches, a file by its name. */
export function settingWord(v, s) {
  if (typeof v === 'number') return fmt(v, 7);
  const t = String(v ?? ''), b = t.toLowerCase();
  if (b === 'true' || b === 'false') return b === 'true' ? 'yes' : 'no';
  const key = String(s.key).split(':')[0], w = OPTION_WORDS[key] && OPTION_WORDS[key][b];
  if (w) return w;
  return /[\\/]/.test(t) ? (s.files && s.files[t]) || t.split(/[\\/]/).pop() : t.replace(/_/g, ' ');
}
/** s.files = {path: name}: each file by its name, with as many folders before it as it takes to tell the files apart. */
function nameFiles(s, runs) {
  if (s.numeric) return s;
  const parts = Object.fromEntries([...new Set(runs.map((r) => String(r[s.key] ?? '')))].map((p) => [p, p.split(/[\\/]+/).filter(Boolean)]));
  const all = Object.values(parts), most = Math.max(0, ...all.map((x) => x.length));
  for (let n = 1; n <= most; n++) {
    s.files = Object.fromEntries(Object.entries(parts).map(([p, x]) => [p, x.slice(-n).join('/')]));
    if (new Set(Object.values(s.files)).size === all.length) break;
  }
  return s;
}
const withUnit = (v, s) => `${settingWord(v, s)}${s.unit && typeof v === 'number' ? ` ${unitText(s.unit)}` : ''}`;
/** "Mach number 0.3, air density 0.9 kg/m³" */
const settingsOf = (row, settings, inText = false) => settings.map((s, i) => `${i || inText ? lower(s.label) : s.label} ${withUnit(row[s.key], s)}`).join(', ');

/** Fixed hues for up to 8 named curves; one hue from light to dark for a longer row of numbers. */
function colorsOf(n, ordered) {
  if (n <= 8 && !(ordered && n > 4)) return SERIES.slice(0, n);
  return Array.from({ length: n }, (_, i) => mix(i / Math.max(n - 1, 1)));
}
function mix(t) {
  const c = [[0x9c, 0xc5, 0xf2], [0x25, 0x7d, 0xe0], [0x0c, 0x3a, 0x70]], i = t < 0.5 ? 0 : 1, f = t * 2 - i;
  return `#${c[i].map((a, j) => Math.round(a + (c[i + 1][j] - a) * f).toString(16).padStart(2, '0')).join('')}`;
}

/** The distinct values of a setting in the runs: numbers in rising order, words in the order of the study. */
function valuesOf(runs, s) {
  const v = [...new Set(runs.map((r) => r[s.key]))];
  return s.numeric ? v.sort((a, b) => a - b) : v;
}

/** "0, 0.3, 0.5" or "3 to 9 mm, 7 values" (the side panel of the result page) */
export function studyValues(runs, s) {
  nameFiles(s, runs);
  const v = valuesOf(runs, s), u = s.unit ? ` ${unitText(s.unit)}` : '';
  if (v.length < s.n_values) return `${v.map((x) => settingWord(x, s)).join(', ')}${s.numeric ? u : ''} (${v.length} of ${s.n_values} values run)`;
  if (v.length > 6 && s.numeric) return `${settingWord(v[0], s)} to ${settingWord(v[v.length - 1], s)}${u}, ${v.length} values`;
  return `${v.map((x) => settingWord(x, s)).join(', ')}${s.numeric ? u : ''}`;
}

const STATUS = { ok: 'finished', refused: 'not run', failed: 'failed' };
const upper = (t) => t.charAt(0).toUpperCase() + t.slice(1);

/** {settings, outputs, runs, many} of study.txt: every result of a run in its row; many = the settings with 2 values or more. */
function readStudy(d) {
  const settings = (d.settings || []).map((s) => nameFiles(s, d.runs || [])), others = Object.entries(d.values || {});
  // the results outside the runs table (`values."<path>"`) joined to their run
  const runs = (d.runs || []).map((r, i) => ({ ...r, ...Object.fromEntries(others.map(([p, c]) => [p, Array.isArray(c) ? c[i] : c])) }));
  return { settings, outputs: d.outputs || [], runs, many: settings.filter((s) => valuesOf(runs, s).length > 1) };
}
/** "Flutter speed [m/s]" */
const named = (q) => `${q.label}${q.unit ? ` [${unitText(q.unit)}]` : ''}`;

export function studyCards(h) {
  return async function show(run, res, main) {
    const d = await h.getJson(run, 'study.txt');
    const { settings, outputs, runs, many } = readStudy(d);
    const st = h.sub('study');
    const mains = outputs.filter((o) => o.main), rest = outputs.filter((o) => !o.main);
    const tableBox = el('div.rscroll.runs');

    // ---------------------------------------------------------------- the chart
    if (outputs.length && many.length) {
      if (!outputs.some((o) => o.path === st.out)) st.out = (mains.find((o) => o.varies) || mains[0] || outputs[0]).path;
      if (!many.some((s) => s.key === st.x)) st.x = many[0].key;
      const title = el('h4'), plot = el('div'), say = el('div.desc.small.cnote'), bar = el('div.study-bar');
      const pick = el('select', { 'aria-label': 'Result', onchange: () => { st.out = pick.value; draw(); table(); } });
      const opts = (list) => list.map((o) => el('option', { value: o.path, text: named(o), selected: o.path === st.out }));
      if (rest.length) pick.append(el('optgroup', { label: 'Main results' }, opts(mains)), el('optgroup', { label: 'Other results' }, opts(rest)));
      else pick.append(...opts(mains));
      if (outputs.length > 1) bar.append(el('label', {}, el('span', { text: 'Result' }), pick));
      if (many.length > 1) bar.append(el('span.study-axis', {}, el('span', { text: 'Against' }), h.segEl(many.map((s) => [s.key, s.label]), st.x, (v) => { st.x = v; draw(); })));
      main.append(el('div.card.rheadline', {}, el('div.rhl-head', {}, title), bar.childElementCount ? bar : null, plot, say));
      let chart = null;
      const draw = () => {
        const o = outputs.find((x) => x.path === st.out), x = many.find((s) => s.key === st.x), by = many.find((s) => s.key !== st.x);
        title.textContent = `${o.label} against ${lower(x.label)}`;
        const xs = valuesOf(runs, x), bys = by ? valuesOf(runs, by) : [null];
        const colors = colorsOf(bys.length, !!(by && by.numeric));
        const curves = [];
        bys.forEach((b, i) => {
          const y = xs.map((v) => { const r = runs.find((q) => q[x.key] === v && (!by || q[by.key] === b)); return r && isNum(r[o.path]) ? r[o.path] : null; });
          const twin = curves.find((c) => c.y.every((u, j) => same(u, y[j])));
          if (twin) twin.b.push(b); else curves.push({ y, b: [b], color: colors[i] });
        });
        const name = (c) => {
          if (!by) return o.label;
          const w = c.b.map((b) => withUnit(b, by));
          return `${w.length <= 3 ? w.join(', ') : by.numeric ? `${w[0]} to ${w[w.length - 1]}` : `${w[0]}, ${w[1]} and ${w.length - 2} more`}${w.length > 1 ? ' (same result)' : ''}`;
        };
        if (chart) chart.destroy();
        clear(plot);
        const drawn = curves.filter((c) => c.y.some(isNum));
        if (by && drawn.length > 1) plot.append(el('div.study-legend-title', { text: `One curve per ${lower(by.label)}` }));
        chart = h.newPlot(h.plotBox(plot, ''), { height: 300, xlabel: named(x), ylabel: named(o),
          ...(x.numeric ? {} : { xcats: xs.map((v) => settingWord(v, x)) }), yunit: o.unit ? unitText(o.unit) : '', exportName: `study_${o.path.replace(/[^\w.-]+/g, '_')}` });
        chart.setSeries(drawn.map((c) => ({ name: name(c), x: x.numeric ? xs : xs.map((_, i) => i), y: c.y, color: c.color, width: 2, points: 'big', line: !!x.numeric, nameless: !by })));
        say.textContent = sentence(o);
      };
      const sentence = (o) => {
        const have = runs.filter((r) => isNum(r[o.path]));
        if (!have.length) return 'No run gave this result.';
        const lo = have.reduce((a, r) => (r[o.path] < a[o.path] ? r : a)), hi = have.reduce((a, r) => (r[o.path] > a[o.path] ? r : a));
        const gone = runs.length - have.length;
        const tail = gone ? ` ${nOf(gone, 'run')} gave no value: see the table.` : '';
        if (same(lo[o.path], hi[o.path])) return `${have.length > 1 ? 'The same in every run' : 'One value only'}: ${val(lo[o.path], o.unit)}.${tail}`;
        return `Lowest ${val(lo[o.path], o.unit)} at ${settingsOf(lo, settings, true)}. Highest ${val(hi[o.path], o.unit)} at ${settingsOf(hi, settings, true)}.${tail}`;
      };
      draw();
    }

    // ---------------------------------------------------------------- all runs
    const columns = () => {
      const cols = [...mains];
      const o = outputs.find((x) => x.path === st.out);
      if (o && !o.main) cols.push(o);          // the result on the chart is always in the table too
      return cols;
    };
    const open = (r) => h.openRun(`${run.name}/${r.folder}`);
    const table = () => {
      const cols = columns(), notes = runs.some((r) => r.note || r.status !== 'ok'), warn = runs.some((r) => r.n_warnings > 0);
      const t = el('table.grid.rtable.study-table', {}, el('tr', {}, el('th', { text: 'Run' }),
        settings.map((s) => el(s.numeric ? 'th' : 'th.txt', { text: named(s) })),
        cols.map((o) => el('th', { text: named(o) })),
        warn ? el('th', { text: 'Warnings' }) : null, notes ? el('th.txt', { text: 'Note' }) : null, el('th.study-open')));
      for (const r of runs) {
        t.append(el('tr' + (r.status === 'ok' ? '' : '.bad'), {}, el('td', { text: String(r.run) }),
          settings.map((s) => el(s.numeric ? 'td.num' : 'td.txt', { text: settingWord(r[s.key], s), title: s.numeric ? '' : String(r[s.key]) })),
          cols.map((o) => el('td.num' + (isNum(r[o.path]) ? '' : '.dim'), { text: isNum(r[o.path]) ? fmt(r[o.path], 6) : 'none' })),
          warn ? el('td.num', { text: r.n_warnings ? String(r.n_warnings) : '' }) : null,
          notes ? el('td.txt.study-note-cell', {}, r.status === 'ok' ? null : el('b', { text: `${upper(STATUS[r.status] || r.status)}. ` }), r.note || '') : null,
          el('td.study-open', {}, r.folder ? el('button.btn.small', { type: 'button', 'aria-label': `Open run ${r.run}`, title: `Every result of run ${r.run}: ${settingsOf(r, settings)}`, onclick: () => open(r) }, 'Open →') : null)));
      }
      clear(tableBox).append(t);
    };
    const saveCsv = () => {
      const cols = [...settings.map((s) => [s.key, `${s.label}${s.unit ? ` [${s.unit}]` : ''}`]), ...outputs.map((o) => [o.path, `${o.label}${o.unit ? ` [${o.unit}]` : ''}`]), ['status', 'State'], ['note', 'Note']];
      const q = (v) => (v === null || v === undefined ? '' : /[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : String(v));
      const txt = [['Run', ...cols.map((c) => q(c[1]))].join(','), ...runs.map((r) => [r.run, ...cols.map((c) => q(c[0] === 'status' ? STATUS[r.status] || r.status : r[c[0]]))].join(','))].join('\n');
      const a = el('a', { href: URL.createObjectURL(new Blob([`﻿${txt}\n`], { type: 'text/csv' })), download: `${run.name}_runs.csv` });
      document.body.append(a); a.click(); a.remove();
      setTimeout(() => URL.revokeObjectURL(a.href), 5000);
      toast(`Saved ${a.download}`);
    };
    const nLeft = (d.n_runs || runs.length) - runs.length;
    main.append(el('div.card.rheadline', {}, el('div.rhl-head', {}, el('h4', { text: nLeft > 0 ? `${runs.length} of ${nOf(d.n_runs, 'run')}` : runs.length === 1 ? 'The run' : `All ${runs.length} runs` }),
      el('button.btn.small', { type: 'button', title: 'Every run with every compared result, as a table file', onclick: saveCsv }, 'Save as CSV')),
    nLeft > 0 ? el('div.desc.small.cnote', { text: `The study stopped before ${nOf(nLeft, 'more run')}.` }) : null, tableBox));
    table();
  };
}

/** The numbers of a result summary by the paths study.txt uses ("flutter_pk.velocity", "omega_n_hz:2"). */
function numbersOf(v, path = '', out = {}) {
  if (Array.isArray(v)) v.forEach((x, i) => { if (isNum(x)) out[`${path}:${i + 1}`] = x; });
  else if (v && typeof v === 'object') for (const [k, x] of Object.entries(v)) numbersOf(x, path ? `${path}.${k}` : k, out);
  else if (isNum(v)) out[path] = v;
  return out;
}

/** Compare page with at least one parameter study: two studies of the same setting as curves on one chart, a study
 *  against a single run as its curves and the run's value as a line. X = {run, res}. */
export function studyCompare(h) {
  const DASH_B = '7 4';
  return async function show(A, B, main) {
    const [sa, sb] = await Promise.all([A, B].map((X) => (X.run.files.includes('study.txt') ? h.getJson(X.run, 'study.txt').then(readStudy) : null)));
    const say = (t) => main.append(el('div.card', {}, el('h4', { text: 'Results' }), el('div.desc', { text: t })));
    const studies = [sa, sb].filter(Boolean), one = studies.length === 1 ? studies[0] : null;
    const single = one ? numbersOf((sa ? B : A).res?.summary || {}) : null, tag = sa ? 'B' : 'A';
    const outputs = studies[0].outputs.filter((o) => (one ? isNum(single[o.path]) : sb.outputs.some((p) => p.path === o.path)));
    if (!outputs.length) { say(one ? `Run ${tag} has none of the results the study compared.` : 'The two studies have no result in common.'); return; }
    // settings both studies vary (one study: all of its settings)
    const axes = studies[0].many.filter((s) => one || sb.many.some((t) => t.key === s.key && t.numeric === s.numeric));
    const st = { out: (outputs.find((o) => o.main) || outputs[0]).path, x: axes[0]?.key };
    const title = el('h4'), plot = el('div'), bar = el('div.study-bar'), box = el('div.rscroll');
    const pick = el('select', { 'aria-label': 'Result', onchange: () => { st.out = pick.value; draw(); } },
      outputs.map((o) => el('option', { value: o.path, text: named(o) })));
    if (outputs.length > 1) bar.append(el('label', {}, el('span', { text: 'Result' }), pick));
    if (axes.length > 1) bar.append(el('span.study-axis', {}, el('span', { text: 'Against' }), h.segEl(axes.map((s) => [s.key, s.label]), st.x, (v) => { st.x = v; draw(); })));
    main.append(el('div.card.rheadline', {}, el('div.rhl-head', {}, title), bar.childElementCount ? bar : null, plot, box));
    let chart = null;
    const draw = () => {
      const o = outputs.find((q) => q.path === st.out), x = axes.find((s) => s.key === st.x);
      title.textContent = x ? `${o.label} against ${lower(x.label)}` : o.label;
      if (chart) chart.destroy();
      chart = null;
      clear(plot);
      if (x) {
        const xs = valuesOf(studies.flatMap((s) => s.runs), x);
        // the second setting of each study; its values keep one hue in both studies, a study without one has its own
        const by = studies.map((s) => s.many.find((q) => q.key !== x.key));
        const hueOf = (i, b) => (by[i] ? `${by[i].key}=${b}` : `study ${i}`);
        const hue = [...new Set(studies.flatMap((s, i) => (by[i] ? valuesOf(s.runs, by[i]) : [null]).map((v) => hueOf(i, v))))];
        const colors = colorsOf(hue.length, false), series = [];
        studies.forEach((s, i) => {
          const t = one ? (sa ? 'A' : 'B') : 'AB'[i];
          for (const b of by[i] ? valuesOf(s.runs, by[i]) : [null]) {
            const pts = xs.map((v, j) => [x.numeric ? v : j, s.runs.find((r) => r[x.key] === v && (!by[i] || r[by[i].key] === b))]).filter(([, r]) => r && isNum(r[o.path]));
            if (!pts.length) continue;
            series.push({ name: by[i] ? `${t}: ${lower(by[i].label)} ${withUnit(b, by[i])}` : t, x: pts.map((p) => p[0]), y: pts.map((p) => p[1][o.path]), width: 2, points: 'big', line: !!x.numeric,
              color: colors[hue.indexOf(hueOf(i, b))], dash: !one && t === 'B' ? DASH_B : undefined });
          }
        });
        chart = h.newPlot(h.plotBox(plot, ''), { height: 300, legend: true, xlabel: named(x), ylabel: named(o),
          ...(x.numeric ? {} : { xcats: xs.map((v) => settingWord(v, x)) }), yunit: o.unit ? unitText(o.unit) : '', exportName: `compare_${o.path.replace(/[^\w.-]+/g, '_')}` });
        // the single run: its value as a level line over the whole axis, named in the legend
        const ends = x.numeric ? [xs[0], xs[xs.length - 1]] : [0, xs.length - 1];
        if (one) series.push({ name: `${tag}: single run, ${val(single[o.path], o.unit)}`, x: ends, y: ends.map(() => single[o.path]), color: '#4a5753', dash: DASH_B, width: 1.5 });
        chart.setSeries(series).render();
      } else if (!one) {
        plot.append(el('div.desc', { text: 'The studies vary different settings, so their results cannot share a chart. Their ranges:' }));
      }
      const row = (t, s) => {
        const have = s.runs.filter((r) => isNum(r[o.path])).sort((p, q) => p[o.path] - q[o.path]);
        const at = (r) => (r ? [`${val(r[o.path], o.unit)}`, settingsOf(r, s.settings)] : ['none', '']);
        const [lo, hi] = [at(have[0]), at(have[have.length - 1])];
        return el('tr', {}, el('td.txt', { text: t }), el('td.num', { text: lo[0] }), el('td.txt', { text: lo[1] }), el('td.num', { text: hi[0] }), el('td.txt', { text: hi[1] }));
      };
      const alone = () => el('tr', {}, el('td.txt', { text: tag }), el('td.num', { text: val(single[o.path], o.unit) }), el('td.txt', { text: 'single run' }), el('td'), el('td'));
      clear(box).append(el('table.grid.rtable.study-table', {}, el('tr', {}, el('th.txt'), el('th', { text: 'Lowest' }), el('th.txt', { text: 'at' }), el('th', { text: 'Highest' }), el('th.txt', { text: 'at' })),
        sa ? row('A', sa) : alone(), sb ? row('B', sb) : alone()));
    };
    draw();
  };
}
