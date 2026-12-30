// Results workspace: run list + views (summary, modes 3-D, dCp, flutter, time
// responses, curves, TSD, figures, text files). All data comes from output/**
// through /api/result (FLAAP result text files) and /api/file (figures, raw text).

import { api, fileUrl } from './api.js';
import { renderLoads } from './load_view.js';
import { el, $, $$, clear, toast, fmt, seriesColor, qmark, nOf } from './util.js';
import { Plot, linkPlots, exportInfo } from './plot.js';
import { View3D } from './view3d.js';
import { diverging, sequential, colorbar } from './colormap.js';
import { renderModelFacts } from './model_facts.js';
import { tileEl, tileBlocks, summaryTiles, summaryTables, flatRows, valText, parseTables, gridTable, isFlutterRun, unitOf,
  noticeAlerts, signalName, LOAD_RE, newtonTile, crossingNote, plainCol, branchLabel, getPath, stationGroup, COMP, titleOf, methodLabel, loadsBasis, beyondSweep, sweepNote, limitedBy } from './result_tiles.js';
import { keyLabel, msgWords, OPTION_WORDS, firstElasticMode, whirlCurveGroups } from './labels.js';
import { splitHint } from './hint_words.js';
import { SCHEMAS } from './rows.js';
import { loadCards, staticAsModes } from './load_results.js';
import { gvtCards } from './gvt_results.js';
import { renderHeating, heatNotes, heatRows } from './heat_results.js';
import { studyCards, studyCompare, studyValues } from './study_results.js';

/** One short line plus a closed "?" with the long text. */
const rhint = (short, long, extra = {}) => el('div.hint-row', extra, el('div.help.one', { text: short, title: short }), long ? qmark(long, { title: 'More' }) : null);

// req: the number of the last "show this run / compare" request (a click, a link, Back, a finished run); a request
// that a newer one overtook never fills the page. pending: the run named by the newest request while it loads.
const R = { runs: [], run: null, view: 'summary', cleanup: [], sub: {}, taskIdx: null, collapsed: null, req: 0, pending: null };
let hooks = {};

// ---------------------------------------------------------------- helpers
const fpath = (run, f) => `${run.path}/${f}`;
const getJson = (run, f) => api.result(fpath(run, f), run.mtime).then((d) => (isFlutterJson(f) ? branchesFromZero(d) : f === 'modes.txt' ? unchainNodes(d) : d));
/** An FE import without element connectivity gets the nodes chained 1-2-...-N by the builder (meant for a beam):
 *  on a plate or a solid that draws a zig-zag of false members across the rows. Such a chain (every edge i -> i+1,
 *  with jumps much longer than the typical edge) is dropped, the view draws the nodes only and says why. */
function unchainNodes(d) {
  const E = d && d.edges, P = d && d.nodes;
  // the solver now says it (modes.txt vis_edges "none": the source has no element connectivity)
  if (d && /^none\b/.test(String(d.vis_edges || '')) && !d.quads && !d.tris && !(Array.isArray(E) && E.length)) return { ...d, chainDropped: true };
  if (!Array.isArray(E) || !Array.isArray(P) || d.quads || d.tris || E.length !== P.length - 1 || E.length < 3) return d;
  if (!E.every((e, i) => e[0] === i && e[1] === i + 1)) return d;
  const len = E.map(([a, b]) => Math.hypot(P[b][0] - P[a][0], P[b][1] - P[a][1], P[b][2] - P[a][2]));
  const med = [...len].sort((a, b) => a - b)[Math.floor(len.length / 2)];
  if (!(med > 0) || Math.max(...len) <= 3 * med) return d;      // a real stick model: kept
  const out = { ...d };
  delete out.edges;
  out.chainDropped = true;
  return out;
}
const isFlutterJson = (f) => /^flutter_.*\.txt$/i.test(f);
/** Flutter files number the branches 1-based since `branch_base 1` (older files: 0-based, no key). The views index
 *  names[] / branch.N columns from 0, so points[] and crossings[] are shifted once to 0-based here (the cached
 *  object is marked so a second read does not shift again): old and new runs both name the Goland branch "mode 2". */
function branchesFromZero(d) {
  if (!d || typeof d !== 'object' || d._branch0) return d;
  const base = Number(d.branch_base ?? 0) || 0;
  if (base) for (const key of ['points', 'crossings']) {
    for (const p of Array.isArray(d[key]) ? d[key] : []) if (p && typeof p.branch === 'number') p.branch -= base;
  }
  d._branch0 = true;
  return d;
}

/** Flutter result files: from results.txt artifacts (current contract), else glob. */
function flutterFiles(run) {
  const art = (run.artifacts || []).filter((a) => a.kind === 'flutter' && /\.txt$/i.test(a.file)).map((a) => a.file);
  if (art.length) return art.filter((f) => run.files.includes(f));
  return run.files.filter(isFlutterJson);
}
/** Keep only the files this run wrote (results.txt artifacts) plus its log/results, so files an earlier run
 * left in the same folder (e.g. flutter_pk.txt before a gust run) never become views. */
function onlyThisRun(run) {
  const art = run.artifacts || [];
  if (!art.length) return run;
  const mine = new Set(art.map((a) => a.file));
  for (const f of ['results.txt', 'log.txt', 'config_resolved.txt']) mine.add(f);
  run.files = (run.files || []).filter((f) => mine.has(f));
  run.figures = (run.figures || []).filter((f) => mine.has(f));
  return run;
}
const byPrefix = (run, rx) => run.files.filter((f) => rx.test(f));
const textFiles = (run) => run.files.filter((f) => /\.(txt|csv)$/i.test(f));

function onCleanup(fn) { R.cleanup.push(fn); }
function runCleanup() { for (const fn of R.cleanup.splice(0)) { try { fn(); } catch { /* ignore */ } } }

// file titles write units as kg/m^3 and rho = ...: shown as kg/m³ and ρ (B48)
const niceTitle = (title) => (title ? String(title).replace(/\^2\b/g, '²').replace(/\^3\b/g, '³').replace(/\brho = /g, 'ρ = ') : '');
function plotBox(parent, title, cls = '') {
  const t = niceTitle(title);
  const box = el('div.plotbox' + cls, {}, t ? el('div.ptitle', { text: t }) : null);
  parent.append(box);
  return box;
}
function newPlot(box, opts) { const p = new Plot(box, opts); onCleanup(() => p.destroy()); return p; }

function stat(label, value, unit = '', hl = false) {
  return el('div.stat' + (hl ? '.hl' : ''), {}, el('div.l', { text: label }), el('div', {}, el('span.v', { text: value }), unit ? el('span.u', { text: unit }) : null));
}
function ctrlRow(label, ctrl) { return el('div.form-row', {}, el('label', { text: label }), ctrl); }
function selectEl(options, value, onchange) {
  const s = el('select', {}, options.map(([v, t]) => el('option', { value: String(v), text: t, selected: String(v) === String(value) })));
  s.addEventListener('change', () => onchange(s.value));
  return s;
}
function segEl(options, value, onchange) {
  const seg = el('div.seg');
  for (const [v, t] of options) {
    const b = el('button' + (String(v) === String(value) ? '.active' : ''), { text: t });
    b.addEventListener('click', () => { for (const x of seg.children) x.classList.toggle('active', x === b); onchange(v); });
    seg.append(b);
  }
  return seg;
}
const loading = (box, what) => box.append(el('div.empty-note', { text: `loading ${what}…` }));

// ---------------------------------------------------------------- views registry
const VIEWS = [
  { id: 'summary', label: 'Summary', has: () => true, render: renderSummary },
  { id: 'loads', label: 'Loads', has: (r) => r.load_history,
    render: (run, main, ctrls) => renderLoads(run, R.runs.filter(r => r.load_history), main, ctrls) },
  { id: 'modes', label: 'Modes 3D', has: (r) => r.files.includes('modes.txt'), render: renderModes },
  // modal / static: the displacements of static.txt on the element outlines, drawn by the Modes 3D viewer
  { id: 'static', label: 'Deformed shape', has: (r) => r.files.includes('static.txt'), render: renderStatic },
  { id: 'cp', label: 'ΔCp', has: (r) => r.files.includes('cp.txt') && r.files.includes('aero_mesh.txt'), render: renderCp },
  { id: 'heating', label: 'Heat flux', has: (r) => r.files.includes('heating.txt'),
    render: (run, main, ctrls) => renderHeating({ getJson, onCleanup, plotBox, newPlot, ctrlRow, selectEl, segEl, fitButton }, run, main, ctrls) },
  { id: 'flutter', label: 'Flutter', has: (r) => flutterFiles(r).length > 0, render: renderFlutter },
  { id: 'time', label: 'Time', has: (r) => byPrefix(r, /^timehist_.*\.txt$/i).length > 0, render: renderTime },
  { id: 'curves', label: 'Curves', has: (r) => byPrefix(r, /^curves_.*\.txt$/i).length > 0, render: renderCurves },
  { id: 'tsd', label: 'TSD', has: (r) => r.files.includes('tsd_steady.txt'), render: renderTsd },
  // a run that did not finish with only results.txt holds no table but the artifacts list (= Files): no Tables tab
  { id: 'tables', label: 'Tables', has: (r) => tableFiles(r).length > 0 && !(/^(error|failed|cancelled|incomplete)$/.test(r.status || '') && tableFiles(r).every((f) => f === 'results.txt')), render: renderTables },
  { id: 'figures', label: 'Figures', has: (r) => r.figures.length > 0, render: renderFigures },
  { id: 'files', label: 'Files', has: (r) => textFiles(r).length + (r.figures || []).length + (r.other_files || []).length > 0, render: renderFiles },
];
const KIND_VIEW = { modes: 'modes', cp: 'cp', aero_mesh: 'cp', flutter: 'flutter', timehist: 'time', curves: 'curves',
  tsd: 'tsd', text: 'files', config: 'files', csv: 'files', figure: 'figures', spanload: 'tables', derivatives: 'tables', trim: 'tables',
  vn_diagram: 'tables', survey_cases: 'tables', survey_loads: 'tables', matched_filter: 'tables', element_stress: 'tables', study: 'summary',
  static: 'static', heating: 'heating' };

// ---------------------------------------------------------------- tasks (run-list groups, summary header)
/** model/mode -> {task, title, method} from /api/models `tasks` (the same grouping as the Job page). */
async function loadTasks() {
  if (R.taskIdx) return;
  try {
    const m = await api.models();
    const idx = {};
    for (const t of m.tasks || []) for (const x of t.methods || []) idx[`${x.model}/${x.mode}`] = { task: t.task, title: t.title, method: String(x.label).toLowerCase() === String(t.title).toLowerCase() ? '' : x.label };   // one method named like its task: said once
    R.taskIdx = idx;
  } catch { R.taskIdx = null; }
}
const cap1 = (s) => (s && !/^[b-z]\b/.test(s) ? s[0].toUpperCase() + s.slice(1) : s);   // a symbol (k, q) keeps its case
// "name [u]" once: a signal name that already ends with its unit ("hinge [deg]") gets no second one
const withUnit = (s, u) => (u && u !== '-' && !String(s).trimEnd().endsWith(`[${u}]`) ? `${s} [${u}]` : String(s));
function taskOf(run) {
  const k = R.taskIdx && R.taskIdx[`${run.model}/${run.mode}`];
  if (k) return k;
  if (!run.model) return { task: 'other', title: 'Other (no results.txt)', method: '' };
  return { task: run.model, title: cap1(run.model), method: run.mode || '' };
}

// ---------------------------------------------------------------- run list
export async function loadRuns(selectName) {
  if (!R.listed) renderRunList();        // "Reading the runs…" until the first list is here
  const my = R.req;          // a run opened while the list loads wins over the run this call would open
  try {
    const [r] = await Promise.all([api.outputs(), loadTasks()]);
    for (const run of r.outputs) onlyThisRun(run);
    // newest first (main.js opens the first item when no run is selected)
    R.listed = true;
    R.runs = r.outputs.sort((a, b) => (b.mtime || 0) - (a.mtime || 0) || a.name.localeCompare(b.name));
    renderRunList();
    if (R.req !== my) return;
    if (selectName) await openRun(selectName);
    else if (R.run) {
      const again = R.runs.find((x) => x.name === R.run.name);
      if (again && again.mtime !== R.run.mtime) await openRun(again.name, R.view);
    }
  } catch (e) {
    toast(`outputs: ${e.message}`, true);
    if (!R.listed) $('#runCount').textContent = 'The run list could not be read';
  }
}

const runHay = (r) => { const t = taskOf(r); return `${r.name} ${r.title || ''} ${r.model || ''} ${r.mode || ''} ${r.structure || ''} ${t.title} ${t.method} ${r.created || ''} ${r.status || ''}`.toLowerCase(); };
/** A run opened by a link, Back, a finished run or a rename that the search would hide: the search is cleared, so the
 *  highlighted row is always the run on screen (Q82, V52). */
function revealRun(name) {
  const f = $('#runFilter'), r = R.runs.find((x) => x.name === name);
  const terms = f.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
  if (r && terms.length && !terms.every((t) => runHay(r).includes(t))) {
    f.value = '';
    try { sessionStorage.removeItem('flaap.runFilter'); } catch { /* storage blocked */ }
  }
}

// Runs by origin, then time: the runs this Studio server started (open), other Studio runs of today and earlier
// days (closed; another Studio window or an earlier server may have made them), and the output folders written by
// command-line tools (run_all_configs, benchmarks: closed, last).
const RUN_GROUPS = ['This session', 'Today'];
const OTHER_GROUP = 'Other output folders';
const GROUP_TIP = {
  'This session': 'Runs started from this Studio server since it was started',
  Today: 'Studio runs of today started elsewhere (another Studio window, or this one before a restart)',
  [OTHER_GROUP]: 'Written by the command line and the benchmarks, not by Studio: read only here',
};
const studioRun = (r) => !!r.deletable;          // the server marks output/studio_* (Studio's runs) deletable
function runGroup(r) {
  if (!studioRun(r)) return OTHER_GROUP;
  if (r.session) return RUN_GROUPS[0];            // the server knows which runs its own jobs made
  const t = r.mtime || 0;
  const midnight = new Date(); midnight.setHours(0, 0, 0, 0);
  if (t * 1000 >= midnight.getTime()) return RUN_GROUPS[1];
  const d = new Date(t * 1000);
  return d.toLocaleDateString('en-GB', { day: 'numeric', month: 'short', ...(d.getFullYear() !== new Date().getFullYear() ? { year: 'numeric' } : {}) });
}
/** "14:05" for today's runs, "3 Dec 14:05" before (the day groups' own words, never an ambiguous 12-03). */
function runWhen(r, group) {
  const d = r.mtime ? new Date(r.mtime * 1000) : null;
  if (!d) return r.created ? r.created.slice(5, 16) : '';
  const p = (n) => String(n).padStart(2, '0');
  const hm = `${p(d.getHours())}:${p(d.getMinutes())}`;
  const today = new Date(); today.setHours(0, 0, 0, 0);
  // a day group already names the day; "This session" and the command-line folders can span days
  return d.getTime() < today.getTime() && (group === OTHER_GROUP || group === RUN_GROUPS[0]) ? `${d.toLocaleDateString('en-GB', { day: 'numeric', month: 'short', ...(d.getFullYear() !== new Date().getFullYear() ? { year: 'numeric' } : {}) })} ${hm}` : hm;
}

/** Selection mode ("Select"): the list becomes a checklist of the runs Studio made (output/studio_*; the server
 *  refuses anything else). The bar under the count offers what fits the selection: Compare (two runs), Rename (one),
 *  Delete (any; asks once more and names the runs). "Select all listed" takes only the rows on screen. */
function toggleSel(name) { if (R.sel.has(name)) R.sel.delete(name); else R.sel.add(name); }
function setPicking(on) {
  R.sel = on ? new Set() : null; R.confirmDel = false; R.renaming = false;
  const b = $('#btnSelectRuns'); b.setAttribute('aria-pressed', String(on)); b.textContent = on ? 'Done' : 'Select'; b.title = on ? 'Leave Select mode' : 'Tick runs to compare, rename or delete them';
  renderRunList();
}
const shortName = (n) => String(n || '').replace(/^studio_/, '');
/** A run name that may wrap after its underscores (zz_gui4_typical_section_afs), not inside a word. */
const breakable = (s) => s.split(/(?<=_)/).flatMap((p, i) => (i ? [document.createElement('wbr'), p] : [p]));
/** "a, b, c, d, e and 3 more" */
function namesText(names, max = 5) {
  const s = names.map(shortName);
  if (s.length <= max) return s.length > 1 ? `${s.slice(0, -1).join(', ')} and ${s[s.length - 1]}` : s.join('');
  return `${s.slice(0, max).join(', ')} and ${s.length - max} more`;
}
function renderSelBar(after, listed) {
  let bar = $('#runSelBar');
  if (!R.sel) { if (bar) bar.remove(); return; }
  if (!bar) { bar = el('div#runSelBar.runsel'); after.after(bar); }
  clear(bar);
  bar.classList.toggle('confirm', !!R.confirmDel);
  const names = [...R.sel];
  const n = names.length;
  const listedNames = new Set(listed.map((r) => r.name));
  const hidden = names.filter((x) => !listedNames.has(x)).length;
  if (R.confirmDel) {
    bar.append(el('span.rdel', {},
      el('b', { text: n === 1 ? 'Delete this run' : `Delete ${n} runs` }), ` (${namesText(names)})`,
      hidden ? ` — ${hidden} of them not in the list on screen —` : '',
      ' and the saved config? This cannot be undone.'),
    el('button.btn.small.danger', { type: 'button', id: 'btnDeleteConfirm', text: 'Delete', onclick: () => deleteSelected() }),
    el('button.btn.small', { type: 'button', text: 'Cancel', onclick: () => { R.confirmDel = false; renderRunList(); } }));
    return;
  }
  if (R.renaming && n === 1) {
    const inp = el('input#runRenameInput', { type: 'text', value: R.renameText ?? shortName(names[0]), 'aria-label': 'New run name', spellcheck: false,
      'aria-describedby': 'runRenameMsg' });
    const ok = el('button.btn.small.primary', { type: 'button', id: 'btnRenameConfirm', text: 'Rename' });
    // the clash or the server's refusal under the field, not in a toast over the header (V41)
    const msg = el('div#runRenameMsg.rrename-msg', { role: 'alert' });
    const check = () => {
      const v = inp.value.trim().replace(/^studio_/, '');
      const taken = v && `studio_${v}` !== names[0] && R.runs.some((r) => r.name === `studio_${v}`);
      const err = !v ? 'Type a name.' : taken ? `A run named ${v} already exists: choose another name.` : R.renameErr || '';
      msg.textContent = err; msg.hidden = !err; inp.classList.toggle('bad', !!err); ok.disabled = !v || taken;
      return !ok.disabled;
    };
    const go = () => { if (check()) renameSelected(names[0], inp.value.trim()); };
    ok.addEventListener('click', go);
    inp.addEventListener('input', () => { R.renameErr = ''; R.renameText = inp.value; check(); });
    inp.addEventListener('keydown', (e) => { if (e.key === 'Enter') go(); if (e.key === 'Escape') { R.renaming = false; R.renameErr = ''; R.renameText = null; renderRunList(); } });
    bar.append(inp, ok,
      el('button.btn.small', { type: 'button', text: 'Cancel', onclick: () => { R.renaming = false; R.renameErr = ''; R.renameText = null; renderRunList(); } }), msg);
    check();
    requestAnimationFrame(() => { inp.focus(); if (!R.renameErr) inp.select(); });
    return;
  }
  if (!R.runs.some((r) => r.deletable)) { bar.append(el('span.dim', { text: 'No runs made by Studio to select.' })); return; }
  const mine = listed.filter((r) => r.deletable);
  const fresh = mine.filter((r) => !R.sel.has(r.name));
  bar.append(...[el('span.n', { text: n ? `${n} selected${hidden ? ` (${hidden} not listed)` : ''}` : 'Tick runs' }),
    // "all" = the Studio runs the count line above names (search matches, open and closed groups alike: V40)
    fresh.length ? el('button.btn.small', { type: 'button', id: 'btnSelectShown', text: `Select all ${mine.length} Studio run${mine.length === 1 ? '' : 's'}`,
      title: `Tick every Studio run ${listed.length < R.runs.length ? 'that matches the search' : 'in the list'}, in open and closed groups (the command-line folders cannot be selected)`,
      onclick: () => { for (const r of fresh) R.sel.add(r.name); renderRunList(); } }) : null,
    n === 2 ? el('button.btn.small', { type: 'button', id: 'btnCompareRuns', text: 'Compare', title: 'The two runs side by side: result values and the main plot overlaid',
      onclick: () => compareRuns(names[0], names[1]) }) : null,
    n === 1 ? el('button.btn.small', { type: 'button', id: 'btnRenameRun', text: 'Rename', onclick: () => { R.renaming = true; R.renameErr = ''; R.renameText = null; renderRunList(); } }) : null,
    el('button.btn.small', { type: 'button', id: 'btnDeleteRuns', text: 'Delete…', disabled: !n, onclick: () => { R.confirmDel = true; renderRunList(); } })].filter(Boolean));
}
async function renameSelected(name, value) {
  try {
    const r = await api.renameRun(name, value);
    toast(`Renamed to ${shortName(r.name)}`);
    // done: the field closes and no run stays ticked (a stray tick before "Delete…" could remove a run: V42, V43)
    R.renaming = false; R.renameErr = ''; R.renameText = null;
    R.sel = new Set();
    R.flash = { name: r.name, until: Date.now() + 1200 };
    const wasOpen = R.run && R.run.name === name;
    R.replaceRoute = !!wasOpen;
    await loadRuns(wasOpen ? r.name : undefined);
  } catch (e) { R.renameErr = `Not renamed: ${e.message}.`; renderRunList(); }
}
/** After a delete that took the run on screen: an empty page that says so, never another run in its place. */
function showDeletedState(names) {
  R.run = null; R.pending = null; R.compare = null; R.req++;
  runCleanup();
  clear($('#viewSeg')); clear($('#viewCtrls')); $('#ctrlTitle').textContent = '';
  $('#runTitle').textContent = ''; $('#runTitle').title = ''; $('#runPath').textContent = ''; $('#runLog').textContent = '';
  $('#resultView').replaceChildren(el('div.card.rempty', {}, el('h2', { text: names.length === 1 ? `Run ${shortName(names[0])} deleted` : `${names.length} runs deleted` }),
    el('div.desc', { text: 'Pick a run in the list to see its results.' })));
  if (hooks.onRoute) hooks.onRoute(null, null);
}
async function deleteSelected() {
  const names = [...R.sel];
  try {
    const r = await api.deleteRuns(names);
    const gone = new Set(r.deleted || []);
    const skipped = r.skipped || [];
    toast(`${gone.size} run${gone.size === 1 ? '' : 's'} deleted${skipped.length ? `; ${skipped.length} kept (${skipped[0].reason})` : ''}`, skipped.length > 0 && !gone.size);
    R.sel = new Set(skipped.map((s) => s.name)); R.confirmDel = false;
    if (gone.size && hooks.onRunsDeleted) hooks.onRunsDeleted([...gone]);
    const wasOpen = R.run && gone.has(R.run.name);
    if (wasOpen) showDeletedState([...gone]);
    await loadRuns();
  } catch (e) { toast(`delete: ${e.message}`, true); R.confirmDel = false; renderRunList(); }
}

const STATUS_CHIP = { error: 'failed', failed: 'failed', unreadable: 'unreadable', cancelled: 'cancelled', incomplete: 'stopped', running: 'running' };
/** Run list, newest first, in collapsible groups: runs started from this Studio server, earlier Studio runs by day,
 *  then the folders written by command-line tools. A row: the run name and its time, then the case title and the
 *  method. Runs that did not finish carry a chip (failed, cancelled, stopped). The search covers name, title, task,
 *  method, structure and date (all words must match). */
function renderRunList() {
  const box = clear($('#runList'));
  const q = $('#runFilter').value.trim().toLowerCase();
  const terms = q.split(/\s+/).filter(Boolean);
  const shown = terms.length ? R.runs.filter((r) => { const h = runHay(r); return terms.every((t) => h.includes(t)); }) : R.runs;
  const groups = new Map(RUN_GROUPS.map((g) => [g, []]));        // earlier days and "Other output folders" follow
  for (const r of shown) { const g = runGroup(r); if (!groups.has(g)) groups.set(g, []); groups.get(g).push(r); }
  if (groups.has(OTHER_GROUP)) { const o = groups.get(OTHER_GROUP); groups.delete(OTHER_GROUP); groups.set(OTHER_GROUP, o); }
  // open by default: the first group with runs (this session when there is one) and the group of the open run;
  // the others closed until the user opens them (kept while the page is open)
  const open = R.openGroups || (R.openGroups = new Set());
  const shut = R.collapsed || (R.collapsed = new Set());
  const firstG = [...groups].find(([, rs]) => rs.length)?.[0];
  // a run of a parameter study is not in the list: its study is the row marked as open
  const activeName = String(R.pending || (R.run && R.run.name) || '').split('/cases/')[0];
  const activeRun = activeName ? R.runs.find((x) => x.name === activeName) : null;
  const activeG = activeRun ? runGroup(activeRun) : null;
  // a compare on screen: the groups of both its runs open, so both rows (tagged A and B) are seen
  const cmpG = R.view === 'compare' && R.compare ? R.runs.filter((x) => R.compare.includes(x.name)).map(runGroup) : [];
  const frag = document.createDocumentFragment();
  const listed = [];                         // the rows on screen (open groups): what "Select all listed" may tick
  for (const [title, runs] of groups) {
    if (!runs.length) continue;
    const dflt = title === firstG || title === activeG || cmpG.includes(title);
    const closed = !terms.length && (shut.has(title) || (!open.has(title) && !dflt));     // a search always shows its matches
    frag.append(el('div.grp.rgrp' + (closed ? '.shut' : ''), {
      title: (closed ? 'show these runs' : 'hide these runs') + (GROUP_TIP[title] ? `\n${GROUP_TIP[title]}` : ''),
      role: 'button', tabindex: 0, 'data-group': title, 'aria-expanded': String(!closed),
      onclick: () => { if (closed) { shut.delete(title); open.add(title); } else { open.delete(title); shut.add(title); } renderRunList(); $(`#runList .rgrp[data-group="${CSS.escape(title)}"]`)?.focus(); },
      onkeydown: (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); e.currentTarget.click(); } },
    }, el('span.caret', { text: closed ? '▸' : '▾' }), title, el('span.n', { text: String(runs.length) })));
    if (closed) continue;
    if (title === OTHER_GROUP) frag.append(el('div.rgrp-note', { text: 'Written by the command line and the benchmarks, not by Studio: read only here.' }));
    for (const r of runs) {
      listed.push(r);
      const t = taskOf(r);
      const chip = r.status && r.status !== 'ok' ? (STATUS_CHIP[r.status] || r.status) : '';
      const what = r.model ? (t.method || t.title || r.mode) : '';
      const picking = !!R.sel, chosen = picking && R.sel.has(r.name);
      // picking: a click on the row or on its box toggles the run in place (no re-render, so nothing moves under the
      // pointer and the box keeps its own state)
      const pick = (item, cb) => { toggleSel(r.name); const on = R.sel.has(r.name); item.classList.toggle('chosen', on); if (cb) cb.checked = on;
        renderSelBar($('#runCount'), shown); };
      const box = picking && r.deletable ? el('input.rsel', { type: 'checkbox', checked: chosen, 'aria-label': `select ${shortName(r.name)}`, tabindex: -1,
        onclick: (e) => { e.stopPropagation(); pick(e.currentTarget.closest('.item'), null); } }) : null;
      const line2 = [r.study_runs ? `study of ${nOf(r.study_runs, 'run')}` : '', what, r.title].filter(Boolean).join(' · ') || (r.model ? '' : 'no results.txt');
      // the row of the run on screen, or of the run being loaded (at once, with a spinner: V13)
      const cmpTag = R.view === 'compare' && R.compare && !R.pending ? ['A', 'B'][R.compare.indexOf(r.name)] : undefined;
      const here = activeName === r.name || !!cmpTag;
      frag.append(el('div.item' + (here ? '.active' : '') + (here && R.pending ? '.loading' : '') + (chip && /^(failed|unreadable)$/.test(chip) ? '.failed' : '') + (chosen ? '.chosen' : '') + (picking && !r.deletable ? '.fixed' : ''), {
        title: [shortName(r.name), r.title, r.model ? [t.title, t.method || r.mode].filter(Boolean).join(' · ') : '', `folder: ${r.path}`, chip ? `status: ${chip}` : '',
          picking && !r.deletable ? 'not made by Studio: cannot be selected here' : ''].filter(Boolean).join('\n'), 'data-run': r.name,
        onclick: (e) => { if (!picking) { openRun(r.name); return; } if (r.deletable) pick(e.currentTarget, box); },
      }, el('div.rname', {}, box, cmpTag ? el('span.chip.notice', { text: cmpTag, title: `run ${cmpTag} of the compare on screen` }) : null, el('span.rn', {}, ...breakable(shortName(r.name)))),
      el('div.rline', {}, chip ? el(/^(failed|unreadable)$/.test(chip) ? 'span.chip.error' : 'span.chip.notice', { text: chip }) : null, el('span.sub', { text: line2 }), el('span.rt', { text: runWhen(r, title) }))));
    }
  }
  box.append(frag);
  // the row of a newly opened run is brought into view once (after a reload, a link, Back), not on every re-render
  if (activeName && R.scrolledTo !== activeName) {
    const row = box.querySelector(`.item[data-run="${CSS.escape(activeName)}"]`);
    if (row) { R.scrolledTo = activeName; requestAnimationFrame(() => row.scrollIntoView({ block: 'nearest' })); }
  }
  let cnt = $('#runCount');
  if (!cnt) { cnt = el('div#runCount.runcount'); $('#runFilter').after(cnt); }
  // Studio's runs and the command-line folders counted apart (V46); with a search, how many of all match
  const nS = shown.filter(studioRun).length, nO = shown.length - nS;
  const parts = [`${nS} Studio run${nS === 1 ? '' : 's'}`, nO ? `${nO} other folder${nO === 1 ? '' : 's'}` : ''].filter(Boolean).join(' · ');
  cnt.textContent = !R.listed ? 'Reading the runs…' : terms.length ? `${shown.length} of ${R.runs.length} match: ${parts}` : parts;
  renderSelBar(cnt, shown);
  if (R.flash && Date.now() < R.flash.until) {        // the row just renamed, flashed (V43)
    box.querySelector(`.item[data-run="${CSS.escape(R.flash.name)}"]`)?.classList.add('flash');
  }
  if (!shown.length) {
    box.append(el('div.empty-note', { style: { padding: '6px 8px' },
      text: !R.listed ? 'The first look after Studio starts reads every run folder once; this takes a few seconds.' : R.runs.length ? `No runs match "${$('#runFilter').value.trim()}"` : 'No runs in output/ yet — run a case from the Run step.' }));
  }
}

// ---------------------------------------------------------------- compare two runs
/** The one automatic g-axis rule of every V-g plot (flutter view, Summary, Compare): a branch running far away from
 *  the others (g method / PK mode 1 down to g = -25, K-method g = +250) would squash every other branch to a line at
 *  g = 0, so the axis stops at 3x the next branch's extreme. Any branch heading for g -> -inf (p method: a root turning
 *  real, f -> 0; ASE closed loop; K-method points) does the same, so below g = -1 (more than about half critical
 *  damping) the axis stops there. groups: [{n, ys: [y arrays of that branch]}]; sets
 *  lim.ymin / lim.ymax (unless given) and returns what was cut, for the note under the plot. */
function gAutoClip(groups, lim) {
  const fin = (v) => typeof v === 'number' && Number.isFinite(v);
  const ext = groups.map((x) => { const v = x.ys.flat().filter(fin); return v.length ? { n: x.n, lo: Math.min(...v), hi: Math.max(...v) } : null; }).filter(Boolean);
  const clipped = [];
  if (!ext.length) return clipped;
  const lows = [...ext].sort((a, b) => a.lo - b.lo), highs = [...ext].sort((a, b) => b.hi - a.hi), given = 'ymin' in lim;
  if (!given && ext.length > 1 && lows[0].lo < -1 && lows[0].lo < 4 * Math.min(lows[1].lo, -0.1)) {
    lim.ymin = 3 * Math.min(lows[1].lo, -0.1); clipped.push(`"${lows[0].n}" falls to g = ${fmt(lows[0].lo, 3)}`);
  }
  if (!given && !(lim.ymin >= -1)) {
    const deep = ext.filter((x) => x.lo < -1);
    if (deep.length) {
      lim.ymin = -1; clipped.length = 0;
      const names = deep.map((x) => `"${x.n}"`);
      clipped.push(`${names.slice(0, 4).join(', ')}${names.length > 4 ? ` and ${names.length - 4} more` : ''} fall${deep.length > 1 ? '' : 's'} below g = −1 (to ${fmt(lows[0].lo, 3)})`);
    }
  }
  if (ext.length > 1 && !('ymax' in lim) && highs[0].hi > 1 && highs[0].hi > 4 * Math.max(highs[1].hi, 0.1)) {
    lim.ymax = 3 * Math.max(highs[1].hi, 0.1); clipped.push(`"${highs[0].n}" rises to g = ${fmt(highs[0].hi, 3)}`);
  }
  return clipped;
}
const numOf = (s) => { const m = String(s ?? '').trim().match(/^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?/); return m ? Number(m[0]) : null; };
function diffCell(a, b) {
  const x = numOf(a), y = numOf(b);
  if (x === null || y === null) return el('td.num.dim', { text: String(a) === String(b) ? 'same' : '' });
  if (x === y) return el('td.num.dim', { text: '0' });
  const pct = x !== 0 ? (y - x) / Math.abs(x) * 100 : null;
  return el('td.num' + (pct !== null && Math.abs(pct) >= 1 ? '.cmpbig' : ''), { text: pct === null ? fmt(y - x, 4) : `${pct > 0 ? '+' : ''}${fmt(pct, 3)} %` });
}
/** The main plot of both runs in one chart, run B dashed: flutter V-g / V-f of a common method, else the first
 *  common time history or curves file (signals present in both). */
async function compareOverlay(A, B, box) {
  const short = ['A', 'B'];                  // the header names the runs; the legend keeps to A / B
  const fa = flutterFiles(A.run), fb = flutterFiles(B.run);
  const fl = fa.find((f) => fb.includes(f)) || (fa.length && fb.length ? null : undefined);
  const dashB = '7 4';
  const add = (title, opts, series) => {
    const pb = plotBox(box, title);
    const p = newPlot(pb, { height: 260, legendMax: 24, ...opts });
    p.setSeries(series).render();
    return p;
  };
  if (fl || (fa.length && fb.length)) {
    const [f1, f2] = fl ? [fl, fl] : [fa[0], fb[0]];
    const [d1, d2] = await Promise.all([getJson(A.run, f1), getJson(B.run, f2)]);
    const fin = (v) => typeof v === 'number' && Number.isFinite(v);
    const branches = (d, tag, dash) => {
      const names = d.names || (d.V[0] || []).map((_, i) => `branch ${i + 1}`);
      const col = (M, j) => M.map((r) => (Array.isArray(r) ? r[j] : null));
      return { g: names.map((n, j) => ({ name: `${tag}: ${n}`, x: col(d.V, j), y: col(d.g, j), color: seriesColor(j), dash })),
        f: names.map((n, j) => ({ name: `${tag}: ${n}`, x: col(d.V, j), y: col(d.freq, j).map((v) => (fin(v) && v > 0 ? v : null)), color: seriesColor(j), dash })) };
    };
    const s1 = branches(d1, short[0], undefined), s2 = branches(d2, short[1], dashB);
    const sub = f1 === f2 ? f1 : `${f1} / ${f2}`;
    // the V-g axis rule of the flutter view, per branch over both runs
    // V38: a K-method branch can run to 100x the speeds the other run swept; the axis keeps to the speeds both runs reach
    const hiOf = (s) => Math.max(...s.g.flatMap((x) => x.x.filter(fin)));
    const hA = hiOf(s1), hB = hiOf(s2), loX = Math.min(hA, hB), hiX = Math.max(hA, hB);
    const xmax = fin(loX) && loX > 0 && hiX > 2 * loX ? loX * 1.1 : undefined;
    const inX = (x) => (xmax === undefined ? x.y : x.y.map((v, i) => (fin(x.x[i]) && x.x[i] <= xmax ? v : null)));
    const lim = {};
    const cut = gAutoClip(s1.g.map((x, j) => ({ n: x.name.replace(/^A: /, ''), ys: [inX(x), s2.g[j] ? inX(s2.g[j]) : []] })), lim);
    const pg = add(`Damping g over speed · ${sub}`, { xlabel: 'V [m/s]', ylabel: 'g', limits: { ...lim, xmax } }, [...s1.g, ...s2.g]);
    if (cut.length) box.append(el('div.dim.small', { text: `g axis limited (auto) so the branches near g = 0 stay readable: ${cut.join(', ')}.` }));
    const pf = add('Frequency over speed', { xlabel: 'V [m/s]', ylabel: 'f [Hz]', limits: { xmax } }, [...s1.f, ...s2.f]);
    if (xmax !== undefined) {
      const who = hA > hB ? 'A' : 'B';
      const words = (all) => (all ? `All speeds shown: run ${who} goes on to ${fmt(hiX, 3)} m/s. `
        : `Speed axis limited to ${fmt(xmax, 3)} m/s, where both runs have results (run ${who} goes on to ${fmt(hiX, 3)} m/s). `);
      const txt = el('span', { text: words(false) });
      const btn = el('button.btn.small', { type: 'button', text: 'Show all speeds' });
      btn.onclick = () => {
        const all = btn.textContent === 'Show all speeds';
        for (const p of [pg, pf]) { p.opts.limits = { ...p.opts.limits, xmax: all ? undefined : xmax }; p.render(); }
        btn.textContent = all ? 'Limit to the common speeds' : 'Show all speeds';
        txt.textContent = words(all);
      };
      const note = el('div.dim.small', {}, txt, btn);
      box.append(note);
    }
    return true;
  }
  const common = (rx) => byPrefix(A.run, rx).find((f) => B.run.files.includes(f));
  const th = common(/^timehist_.*\.txt$/i), cv = common(/^curves_.*\.txt$/i);
  const f = th || cv;
  if (!f) return false;
  const [d1, d2] = await Promise.all([getJson(A.run, f), getJson(B.run, f)]);
  const S1 = th ? d1.series || {} : d1.curves || {}, S2 = th ? d2.series || {} : d2.curves || {};
  let names = Object.keys(S1).filter((n) => n in S2 && !/^span\d+\./.test(n));
  const root = names.filter((n) => /^root[. ](F[xyz]|M[xyz])/.test(n));
  names = (root.length ? root : names).slice(0, 3);
  // one curve each under different names on the same axis (aileron effectiveness (lift) / (roll)): overlaid, both named
  const k1 = Object.keys(S1), k2 = Object.keys(S2);
  if (!names.length && !th && k1.length === 1 && k2.length === 1 && (d1.ylabel || '') === (d2.ylabel || '')) {
    add(`A: ${k1[0]} · B: ${k2[0]}`, { xlabel: d1.xlabel || 'x', ylabel: d1.ylabel || '' },
      [{ name: short[0], x: d1.x, y: S1[k1[0]], color: seriesColor(0) }, { name: short[1], x: d2.x, y: S2[k2[0]], color: seriesColor(1), dash: dashB }]);
    return true;
  }
  if (!names.length) return false;
  const units = (th && d1.units) || {};
  for (const n of names) {
    const u = th ? unitOf(n, units) : '';
    add(`${th ? signalName(n).name : n} · ${f}`, { xlabel: th ? 't [s]' : d1.xlabel || 'x', ylabel: withUnit(th ? signalName(n).name : d1.ylabel || n, u) },
      [{ name: short[0], x: th ? d1.t : d1.x, y: S1[n], color: seriesColor(0) }, { name: short[1], x: th ? d2.t : d2.x, y: S2[n], color: seriesColor(1), dash: dashB }]);
  }
  return true;
}
/** A config value as the form shows it (model_tab optText): the choice's words, Yes / No, None for "none". */
function formWord(k, x) {
  if (document.body.classList.contains('show-keys')) return x === null ? 'none' : valText(x, 9);
  const b = x === null ? 'none' : typeof x === 'boolean' ? String(x) : typeof x === 'string' ? x.toLowerCase() : '';
  const w = OPTION_WORDS[k] && OPTION_WORDS[k][b];
  if (w) return w;
  if (b === 'true') return 'Yes';
  if (b === 'false') return 'No';
  if (b === 'none') return 'None';
  return typeof x === 'string' && /^[a-z][a-z_]*$/.test(x) ? (x[0].toUpperCase() + x.slice(1)).replace(/_/g, ' ') : valText(x, 9);
}
export async function compareRuns(a, b, tok) {
  const runs = [a, b].map((n) => R.runs.find((r) => r.name === n));
  if (runs.some((r) => !r)) { toast(`run ${shortName(runs[0] ? b : a)} not found (deleted or renamed)`, true); return; }
  // A is the older run (the baseline), so B − A is what the later run changed
  runs.sort((x, y) => String(x.created || '').localeCompare(String(y.created || '')));
  [a, b] = runs.map((r) => r.name);
  if (tok !== undefined && tok !== R.req) return;
  const my = tok !== undefined ? tok : ++R.req;
  runCleanup();
  R.view = 'compare'; R.pending = null; R.run = null;     // no single run is on screen: no row reads as "the run shown"
  R.compare = [a, b];
  exportInfo.caption = `A: ${shortName(a)} · B: ${shortName(b)}`;
  renderRunList();
  if (hooks.onCompare) hooks.onCompare(a, b);        // its own address #compare/A/B: a reload or a link shows it again (V39)
  for (const x of $$('#viewSeg button')) x.classList.remove('active');
  $('#btnBackToStudy')?.remove();
  const main = freshBox('#resultView');
  const ctrls = freshBox('#viewCtrls');
  const pill = loadingPill(`loading the compare of ${shortName(a)} and ${shortName(b)}…`);
  try { await compareBody(a, b, runs, main, ctrls); } finally { pill.remove(); }
  if (R.req !== my) return;
}
async function compareBody(a, b, runs, main, ctrls) {
  $('#ctrlTitle').textContent = 'Compare';
  $('#runTitle').title = ''; $('#runTitle').textContent = `Compare ${shortName(a)} and ${shortName(b)}`;
  $('#runPath').textContent = `${runs[0].path}  ·  ${runs[1].path}`;
  const S = await Promise.all(runs.map(async (run) => {
    const res = run.files.includes('results.txt') ? await getJson(run, 'results.txt').catch(() => null) : null;
    const study = run.files.includes('study.txt');
    const ctx = res && !study ? await summaryCtx(run, res).catch(() => ({})) : {};
    const varied = study ? await getJson(run, 'study.txt').then((d) => (d.settings || []).map((s) => `${s.label} ${studyValues(d.runs || [], s)}`), () => []) : [];
    return { run, res, study, varied, tk: res ? runTask(run, res) : taskOf(run), tiles: res && !study ? summaryTiles(res, ctx).tiles.filter((t) => !t.strip && t.value !== undefined) : [] };
  }));
  const [A, B] = S;
  const head = (X, tag) => el('div', {}, el('b', { text: `${tag} ${shortName(X.run.name)}` }),
    el('div.dim.small', { text: [`${X.tk.title}${X.tk.method ? ' · ' + X.tk.method : ''}${X.study ? ', parameter study' : ''}`, X.res && X.res.title ? `“${niceTitle(X.res.title)}”` : '', X.res ? '' : 'stopped before the end', X.run.created || ''].filter(Boolean).join('  ·  ') }),
    X.varied.length ? el('div.small', { text: `Varied: ${X.varied.join('; ')}` }) : null);
  // the inputs that differ (config_resolved.txt of each run): why the results differ
  const cfgs = await Promise.all(runs.map((r) => (r.files.includes('config_resolved.txt') ? getJson(r, 'config_resolved.txt').catch(() => null) : null)));
  // what only steers the output, and the study keys (the header says what a study varies), are no inputs of the results
  const NOT_INPUT = /^(output_dir|title|plots|verbose|animation|save_animation|animation_.*|study_\w+)$/;
  let inDiff0 = cfgs.every(Boolean) ? [...new Set([...Object.keys(cfgs[0]), ...Object.keys(cfgs[1])])]
    .filter((k) => !NOT_INPUT.test(k) && valText(cfgs[0][k], 9) !== valText(cfgs[1][k], 9)) : null;
  // V38: a key neither run's method reads (the speed list of a K-method run) is not a reason the results differ
  const routes = inDiff0 && inDiff0.length ? await api.models().then((m) => (m && m.routes) || {}).catch(() => ({})) : {};
  // a key one run writes out with its default value and the other leaves out is the same input
  const eff = (c, k) => valText(k in c ? c[k] : routes[c.model]?.defaults?.[k], 9).toLowerCase().replace(/(\d)\.0+(?!\d)/g, '$1');
  if (inDiff0) inDiff0 = inDiff0.filter((k) => cfgs.every((c) => k in c) || eff(cfgs[0], k) !== eff(cfgs[1], k));
  const reads = (c, k) => { const rt = routes[c.model]; const mk = rt && rt.mode_keys; return !mk || !(k in mk) || mk[k].includes(String(c.mode || '')); };
  const inDiff = inDiff0 && inDiff0.filter((k) => reads(cfgs[0], k) || reads(cfgs[1], k));
  const unread = inDiff0 ? inDiff0.filter((k) => !inDiff.includes(k)) : [];
  const same = A.res && B.res ? A.res.model === B.res.model && A.res.mode === B.res.mode : A.tk.title === B.tk.title && A.tk.method === B.tk.method;
  const buttons = () => ctrls.append(el('div.vact', {},
    el('button.btn.small', { type: 'button', onclick: () => openRun(a) }, `Open ${shortName(a)}`),
    el('button.btn.small', { type: 'button', onclick: () => openRun(b) }, `Open ${shortName(b)}`)));
  main.append(el('div.card.rhead.rcmp-head', {}, el('h2', { text: 'Compare two runs' }), el('div.rcmp-ab', {}, head(A, 'A'), head(B, 'B')),
    same ? null : el('div.desc.small', { text: 'The runs are of different tasks or methods: only values with the same name are lined up.' }),
    inDiff === null ? null : el('div.rcmp-in', {}, el('h4', { text: inDiff.length ? `${A.study || B.study ? 'Other inputs' : 'Inputs'} that differ (${inDiff.length})` : A.study || B.study ? 'All other inputs are the same' : 'Inputs: the same' }),
      // the field's label (E1); the config key only with "Config keys" on and in the tooltip
      inDiff.length ? el('table.grid.rcmp', {}, el('tbody', {}, inDiff.map((k) => {
        // values in the form's words: the method of the run, the structure source; a key not written = its default
        const v = (c, i) => (!reads(c, k) ? `${valText(c[k] ?? 'default', 9)} (not read by this method)` : !(k in c) ? 'default' : k === 'mode' ? S[i].tk.method || valText(c[k], 9)
          : (k === 'structure' && STRUCT_WORDS[c[k]]) || formWord(k, c[k]));
        return el('tr', {}, el('td', { title: k }, keyLabel(k), el('span.cfgkey.dim.small', { text: ` ${k}` })),
          el('td.num' + (reads(cfgs[0], k) ? '' : '.dim'), { text: v(cfgs[0], 0) }), el('td', { text: '→' }), el('td.num' + (reads(cfgs[1], k) ? '' : '.dim'), { text: v(cfgs[1], 1) }));
      }))) : null,
      unread.length ? el('div.desc.small', { text: `Also different but read by neither run's method (no effect on these results): ${unread.map((k) => keyLabel(k)).join(', ')}.` }) : null)));
  if (A.study || B.study) {
    buttons();
    await compareStudies(A, B, main).catch((e) => main.append(el('div.desc', { text: `Could not read the study: ${e.message}` })));
    return;
  }
  // tiles side by side (matched by label; a repeated label by its order)
  // V37: a tile of a load group (station "mid", wing root cut) is keyed and named with its group, so loads of
  // different stations are not lined up as one quantity
  const key = (tiles) => { const seen = {}; return tiles.map((t0) => {
    const t = t0.group && t0.group.title ? { ...t0, label: `${t0.group.title} · ${t0.label}` } : t0;
    seen[t.label] = (seen[t.label] || 0) + 1; return [`${t.label}#${seen[t.label]}`, t]; }); };
  let ka = new Map(key(A.tiles)), kb = new Map(key(B.tiles));
  // one method against several (PK against "PK, K and p compared"): the single run's "flutter speed" is the other's
  // "flutter speed · PK method", one row (Q47)
  const qual = (X, Y, kx, ky) => {
    const m = X.res && X.res.model === 'flutter' && X.tk.method;
    if (!m) return kx;
    return new Map([...kx].map(([k, t]) => {
      const k2 = `${t.label} · ${m}#1`;
      return !ky.has(k) && ky.has(k2) && !kx.has(k2) ? [k2, { ...t, label: `${t.label} · ${m}` }] : [k, t];
    }));
  };
  ka = qual(A, B, ka, kb); kb = qual(B, A, kb, ka);
  const order = [...ka.keys(), ...[...kb.keys()].filter((k) => !ka.has(k))];
  if (order.length) {
    const vt = (t) => (t ? `${t.value}${t.unit ? ` ${t.unit}` : ''}` : '—');
    const uBase = (u) => String(u || '').split(/\s+at\s+|\s+·\s+|,/)[0].trim();
    main.append(el('div.card', {}, el('h4', { text: 'Result values' }),
      el('table.grid.rcmp', {}, el('thead', {}, el('tr', {}, el('th', { text: '' }), el('th', { text: `A ${shortName(a)}` }), el('th', { text: `B ${shortName(b)}` }), el('th', { text: 'B − A' }))),
        el('tbody', {}, order.map((k) => {
          const ta = ka.get(k), tb = kb.get(k);
          return el('tr', {}, el('td', { text: (ta || tb).label }), el('td.num', { text: vt(ta) }), el('td.num', { text: vt(tb) }),
            // the unit, not the time or note after it ("N at t = 0.37 s"), decides whether B − A means anything
            ta && tb && uBase(ta.unit) === uBase(tb.unit) ? diffCell(ta.value, tb.value) : el('td', { text: '' }));
        })))));
  }
  // every other value of results.txt that differs, folded
  if (A.res && B.res) {
    const ra = new Map(flatRows(A.res.summary || {}, new Set())), rb = new Map(flatRows(B.res.summary || {}, new Set()));
    const keys = [...new Set([...ra.keys(), ...rb.keys()])].filter((k) => valText(ra.get(k), 7) !== valText(rb.get(k), 7));
    if (keys.length) {
      main.append(el('details.card.rfold.rawfold', {}, el('summary', { text: `All result values that differ (${keys.length})` }),
        el('table.grid.rcmp', {}, el('thead', {}, el('tr', {}, el('th', { text: 'value' }), el('th', { text: 'A' }), el('th', { text: 'B' }), el('th', { text: 'B − A' }))),
          el('tbody', {}, keys.map((k) => el('tr', {}, el('td', { text: k }), el('td.num', { text: ra.has(k) ? valText(ra.get(k), 7) : '—' }),
            el('td.num', { text: rb.has(k) ? valText(rb.get(k), 7) : '—' }), diffCell(valText(ra.get(k), 7), valText(rb.get(k), 7))))))));
    }
  }
  const pc = el('div.card', {}, el('h4', { text: `Main plot · A solid, B dashed` }));
  main.append(pc);
  try { if (!(await compareOverlay(A, B, pc))) pc.append(el('div.desc', { text: 'The two runs have no plot file in common.' })); }
  catch (e) { pc.append(el('div.desc', { text: `Could not draw the plot: ${e.message}` })); }
  buttons();
}

/** A run about to be opened (a run just finished, a link): the previous run's view is cleared at once, so its numbers
 *  are not shown under the new run while the run list reloads. */
export function showPending(name) {
  if (R.run && R.run.name === name && !R.pending) return R.req;
  const tok = ++R.req;
  runCleanup();
  R.run = null; R.pending = name;
  $('#runTitle').textContent = `loading ${shortName(name)}…`; $('#runTitle').title = '';
  $('#runPath').textContent = ''; $('#runLog').textContent = '';
  clear($('#viewSeg')); freshBox('#viewCtrls'); $('#ctrlTitle').textContent = '';
  $('#btnBackToStudy')?.remove();
  loading(freshBox('#resultView'), shortName(name));
  revealRun(name);
  renderRunList();
  return tok;
}
/** True while no newer show / compare request was made than the one numbered tok. */
export const isCurrentRequest = (tok) => tok === R.req;
/** The number of the newest request (fresh: a new one, which makes every earlier one stale). */
export const requestToken = (fresh = false) => (fresh ? ++R.req : R.req);
/** The page area (#resultView, #viewCtrls) replaced by an empty copy: a render still running for an earlier request
 *  keeps writing into the old, detached node, so nothing of another run or view can appear on screen (V52, V44). */
function freshBox(sel) { const o = $(sel), n = o.cloneNode(false); o.replaceWith(n); return n; }
/** "loading <view> of <run>…" over the page until the view's own data are drawn (V33, U99). */
function loadingPill(text) {
  const host = $('#ws-results .center');
  host.querySelector('.rv-loading')?.remove();
  const p = el('div.rv-loading', { role: 'status' }, el('span.spin', { 'aria-hidden': 'true' }), text);
  host.append(p);
  return p;
}

export async function openRun(name, view, tok) {
  if (tok !== undefined && tok !== R.req) return;          // a newer request (a click, a link) came first
  const my = tok !== undefined ? tok : ++R.req;
  // R1: a link with the run name as the list shows it (without the studio_ folder prefix) opens that run too
  let run = R.runs.find((r) => r.name === name) || R.runs.find((r) => r.name === `studio_${name}`);
  if (run && run.name !== name) return openRun(run.name, view, my);
  if (!run && name.includes('/cases/')) {        // one run of a parameter study: the server describes it, the list does not hold it
    run = await api.studyRun(`output/${name}`).then(onlyThisRun, () => null);
    if (my !== R.req) return;
  }
  if (!run) {
    R.pending = null;
    toast(`run ${name} not found`, true);
    // R1: no "loading <run>…" title left behind
    if (!R.run) { $('#runTitle').textContent = ''; $('#runPath').textContent = ''; }
    if (!R.run || R.run.name !== name) freshBox('#resultView').append(el('div.empty-note', { text: `Run ${shortName(name)} is not in the list (deleted or renamed). Pick a run on the left.` }));
    renderRunList();
    return;
  }
  R.run = run; R.pending = null; R.compare = null;
  R.sub = {};
  revealRun(name);
  renderRunList();
  const selected = $('#runList .item[data-run="' + CSS.escape(name) + '"]');
  if (selected) selected.scrollIntoView({ block:'nearest', inline:'nearest' });
  // run name first: the title comes from the config's `title` key and can be stale after the case was changed
  { const t = run.model ? taskOf(run) : null, what = t ? (t.method || t.title || run.mode) : '';
    // one run of a study: its title already carries the values of the settings
    $('#runTitle').textContent = (run.study ? [shortName(run.study), run.title] : [shortName(run.name), what, run.title]).filter(Boolean).join(' · ').replace(/\^2\b/g, '²').replace(/\^3\b/g, '³');
    $('#runTitle').title = [t ? [t.title, t.method].filter(Boolean).join(' · ') : '', run.title ? `title: ${run.title}` : ''].filter(Boolean).join('\n'); }
  $('#runPath').textContent = run.path;
  // view buttons
  const seg = clear($('#viewSeg'));
  $('#btnBackToStudy')?.remove();
  if (run.study) seg.before(el('button.btn.small', { id: 'btnBackToStudy', type: 'button', title: run.survey_case ? `All flight cases of ${shortName(run.study)}` : `All runs of ${shortName(run.study)}`, onclick: () => openRun(run.study) }, run.survey_case ? '← Back to the survey' : '← Back to the study'));
  const avail = VIEWS.filter((v) => v.has(run));
  for (const v of avail) {
    seg.append(el('button' + (v.id === view ? '.active' : ''), { text: v.label, 'data-view': v.id, onclick: () => showView(v.id) }));
  }
  // log
  const lg = $('#runLog');
  lg.textContent = '';
  if (run.files.includes('log.txt')) api.text(fpath(run, 'log.txt')).then((t) => { if (R.req === my) lg.textContent = t; }).catch(() => {});
  const want = avail.some((v) => v.id === view) ? view : 'summary';
  await showView(want);
}

export async function showView(id, sub) {
  runCleanup();
  // a view this run does not have (an old link, a typed address): the Summary, not an empty page
  if (R.run && !VIEWS.some((x) => x.id === id && x.has(R.run))) id = 'summary';
  R.view = id;
  if (sub) Object.assign(R.sub, sub);
  for (const b of $$('#viewSeg button')) b.classList.toggle('active', b.dataset.view === id);
  const main = freshBox('#resultView');
  const ctrls = freshBox('#viewCtrls');
  const v = VIEWS.find((x) => x.id === id);
  $('#ctrlTitle').textContent = v ? v.label : 'View';
  if (hooks.onRoute && R.run) hooks.onRoute(R.run.name, id, R.replaceRoute);     // a renamed run replaces its old entry
  R.replaceRoute = false;
  if (!R.run || !v) return;
  setCaption(R.run);
  const pill = loadingPill(`loading ${v.label === 'Summary' ? 'the summary' : v.label} of ${shortName(R.run.name)}…`);
  try { await v.render(R.run, main, ctrls); } catch (e) {
    console.error(e);
    main.append(el('div.card', {}, el('h2', { text: 'Could not render view' }), el('pre.text', { text: String(e.stack || e) })));
  } finally { pill.remove(); }
}

/** V7: the caption under an exported chart: run, case title, method, Mach and density of the run. */
function setCaption(run) {
  const t = taskOf(run);
  const base = [shortName(run.study || run.name), run.title || '', t && t.method].filter(Boolean);
  exportInfo.caption = base.join(' · ');
  if (!(run.files || []).includes('config_resolved.txt')) return;
  getJson(run, 'config_resolved.txt').then((c) => {
    if (R.run !== run || !c) return;
    const num = (k) => (typeof c[k] === 'number' ? fmt(c[k], 4) : null);
    exportInfo.caption = [...base, num('mach') !== null ? `M = ${num('mach')}` : '', num('density') !== null ? `ρ = ${num('density')} kg/m³` : ''].filter(Boolean).join(' · ');
  }).catch(() => {});
}

// ---------------------------------------------------------------- summary
const RES_KEYS = new Set(['kind', 'title', 'model', 'mode', 'status', 'error', 'elapsed_s', 'created', 'config', 'output_dir', 'summary', 'artifacts']);
const baseName = (p) => String(p || '').split(/[\\/]/).pop();

/** "1 flutter point", "1 divergence point", "1 flutter point, 1 divergence point", "no critical point". */
function ptsText(points) {
  const n = {};
  for (const p of points || []) { const k = p && p.kind ? String(p.kind) : 'critical'; n[k] = (n[k] || 0) + 1; }
  const ks = Object.keys(n);
  return ks.length ? ks.map((k) => nOf(n[k], `${k} point`)).join(', ') : 'no flutter point';
}
/** V9: the speeds the run was asked to analyse ([lowest, highest] of the velocities key: "start, stop, count" or a
 *  list), or null. A K-method crossing is found at whatever speed its reduced frequency maps to, also far beyond them. */
function speedSweep(cfg) {
  const m = /^\s*velocities\s*=?\s+([^\n#%]+)/m.exec(cfg || '');
  if (!m) return null;
  const p = m[1].split(/[\s,;]+/).filter(Boolean).map(Number);
  if (!p.length || p.some((x) => !Number.isFinite(x))) return null;
  const v = p.length === 3 && Number.isInteger(p[2]) && p[2] > 1 && p[0] !== p[1] ? [p[0], p[1]] : p;
  return [Math.min(...v), Math.max(...v)];
}
/** Context for the summary tiles: highest sweep speed and first flutter point per flutter_<method>.txt
 *  (flutter-type runs), physical units of the transient signals (timehist meta). */
async function summaryCtx(run, res) {
  const ctx = { vmax: {}, derived: {}, units: {} };
  const sm = res.summary || {};
  if (isFlutterRun(res.model, res.mode)) {
    // Mach of the aerodynamics and the air of the flight condition, from the run's resolved config (for the Mach-mismatch tile)
    const cfg = run.files.includes('config_resolved.txt') ? await api.text(fpath(run, 'config_resolved.txt')).catch(() => '') : '';
    const num = (k) => { const m = cfg.match(new RegExp(`^\\s*${k}\\s*=?\\s+([-+0-9.eE]+)`, 'm')); return m ? Number(m[1]) : null; };
    ctx.cfg = { mach: num('mach') ?? 0, density: num('density'), altitude: num('altitude') };
    // "Keep M" on the Run page is saved as the comment of the mach key of the Studio case (config_resolved drops comments)
    const sr = /(?:^|[\\/])(studio_runs[\\/][^\\/]+[\\/][^\\/]+\.txt)$/.exec(String(res.config || ''));
    const src = sr ? await api.config(sr[1].replace(/\\/g, '/')).catch(() => null) : null;
    const km = src && /^\s*mach\s*=?\s+([-+0-9.eE]+)[^\n#]*#[^\n]*?M = (-?[\d.]+) kept on purpose/im.exec(src.text || '');
    ctx.cfg.machKept = !!km && Number(km[1]) === Number(km[2]);
    ctx.vSweep = speedSweep(cfg);
    await Promise.all(flutterFiles(run).map(async (f) => {
      const d = await getJson(run, f).catch(() => null);
      if (!d || !Array.isArray(d.V)) return;
      const m = f.replace(/^flutter_|\.txt$/g, '');
      const vs = d.V.flat().filter((x) => typeof x === 'number' && Number.isFinite(x));
      if (vs.length) ctx.vmax[m] = Math.max(...vs);
      if (!(`flutter_${m}` in sm) && !(`${m}_critical` in sm)) {
        const p = (d.points || []).filter((x) => x.kind === 'flutter').sort((a, b) => a.velocity - b.velocity)[0];
        ctx.derived[m] = p ? { velocity: p.velocity, freq_hz: p.freq_hz, kind: 'flutter' } : { velocity: null };
      }
    }));
  }
  // Q80: the speeds where the solver saw roots swap ("frequency jumps near V = ..."), with the sweep step (flutter, ASE, whirl)
  ctx.jumps = [];
  // V34: the warnings of each flutter_<method>.txt (not copied into results.txt) reach the Summary; one that says the
  // roots ran on extrapolated GAFs (k beyond the table) takes the place of the flutter verdict (ctx.extrap)
  ctx.fileWarn = []; ctx.extrap = {};
  for (const f of flutterFiles(run)) {
    const d = await getJson(run, f).catch(() => null);
    const ws = d && (Array.isArray(d.warnings) ? d.warnings : typeof d.warnings === 'string' && d.warnings && d.warnings !== 'none' ? [d.warnings] : null);
    // notices of the flutter file (one sentence each) with notice_details, the "more" text in the same order: a grey
    // line with "details"; a config key in the sentence is said in words (kmax -> the table's largest k)
    const ns = d && (Array.isArray(d.notices) ? d.notices : typeof d.notices === 'string' && d.notices && d.notices !== 'none' ? [d.notices] : []);
    const nd = d && Array.isArray(d.notice_details) ? d.notice_details : [];
    for (const [i, n] of (ns || []).entries()) {
      if (typeof n !== 'string' || /^(?:[^:]{0,60}: )?flutter at [\d.]+ m\/s is Mach /i.test(n)) continue;
      ctx.fileWarn.push({ m: f.replace(/^flutter_|\.txt$/g, ''), info: true, text: n.trim().replace(/\(kmax = ([\d.eE+-]+)\)/g, '(largest k of the table $1)'),
        details: typeof nd[i] === 'string' && nd[i] ? `${cap1(nd[i].trim())}${/[.!?]$/.test(nd[i].trim()) ? '' : '.'}` : '' });
    }
    if (!ws) continue;
    const m = f.replace(/^flutter_|\.txt$/g, '');
    const vs = (d.V || []).flat().filter((x) => typeof x === 'number' && Number.isFinite(x));
    const step = vs.length > 1 ? Math.abs(vs[1] - vs[0]) : 0;
    const jv = [];
    for (const w of ws) {
      const mj = String(w).match(/frequency jumps .*? near V = ([\d.,\s]+)/);
      if (mj) { for (const x of mj[1].split(/[,\s]+/).filter(Boolean).map(Number).filter(Number.isFinite)) { ctx.jumps.push([x, step]); jv.push(x); } continue; }
      const mx = String(w).match(/needs k = [^=]*= ([\d.eE+-]+).*?GAF table stops at k = ([\d.eE+-]+)/);
      if (mx) ctx.extrap[m] = { need: Number(mx[1]), k: Number(mx[2]) };
      else if (/extrapolated GAFs/i.test(w) && Number.isFinite(Number(d.k_valid))) ctx.extrap[m] = { k: Number(d.k_valid) };
      ctx.fileWarn.push({ m, text: String(w).trim().replace(new RegExp(`^${m} method: `, 'i'), ''), extrap: !!ctx.extrap[m] && /extrapolated GAFs/i.test(w) });
    }
    // branch switches well above the critical speed of this solution are a note: they cannot change that speed
    const vc = (sm[`flutter_${m}`] || {}).velocity;
    if (jv.length && typeof vc === 'number' && Math.min(...jv) > 1.05 * vc) ctx.fileWarn.push({ m, jump: true, info: true, text: `roots switch branches near V = ${[...new Set(jv)].sort((a, b) => a - b).map((x) => fmt(x, 4)).join(', ')} m/s, above the critical speed ${fmt(vc, 4)} m/s, which is not affected` });
    else if (jv.length) ctx.fileWarn.push({ m, jump: true, text: `roots switch branches near V = ${[...new Set(jv)].sort((a, b) => a - b).map((x) => fmt(x, 4)).join(', ')} m/s: a crossing there is not proven; refine the speed step around it` });
  }
  // Q38: the 1-cos envelope over H, for "the critical H is at the edge of the swept range"
  if (run.files.includes('curves_gust_envelope.txt')) {
    const d = await getJson(run, 'curves_gust_envelope.txt').catch(() => null);
    if (d && Array.isArray(d.x) && d.x.length > 1) ctx.hEnv = d;
  }
  if (res.model === 'tsd' && !ctx.cfg && run.files.includes('config_resolved.txt')) {     // Mach of the steady TSD load case
    const cfg = await api.text(fpath(run, 'config_resolved.txt')).catch(() => '');
    const m = cfg.match(/^\s*mach\s*=?\s+([-+0-9.eE]+)/m);
    ctx.cfg = { mach: m ? Number(m[1]) : null };
  }
  // RFA fit warning (Q51): the lag terms the run used, for the action's proposed value
  if (typeof sm.rfa_fit_error === 'number' && run.files.includes('config_resolved.txt')) {
    const cfg = await api.text(fpath(run, 'config_resolved.txt')).catch(() => '');
    const m = cfg.match(/^\s*nlag\s*=?\s+(\d+)/m);
    ctx.rfa = { nlag: m ? Number(m[1]) : null };
  }
  // time responses: units of the signals and the signed extreme of every signal (Q36 / Q54: the solver's peak.* is
  // max |value|; the tiles show it with its sign); ASE response: the sensors as defined and the command input
  // the critical-gradient history first (ASE GLA): the tiles of the critical gradient take their sign from it
  const th = byPrefix(run, /^timehist_.*\.txt$/i).sort(byRecord);
  if (th.length && ['transient', 'gust', 'maneuver', 'ase'].includes(res.model)) {
    ctx.signed = {};
    for (const f of th.filter((x) => !/_open\.txt$/.test(x)).slice(0, 2)) {
      const d = await getJson(run, f).catch(() => null);
      if (!d || !d.series) continue;
      if (d.units && !Object.keys(ctx.units).length) {
        // the worst-gust run lists the units of the outputs its histories leave out (modal coordinates) in its own file
        const mf = run.files.includes('matched_filter.txt') ? await getJson(run, 'matched_filter.txt').catch(() => null) : null;
        ctx.units = { ...((mf && mf.units) || {}), ...d.units };
      }
      for (const [n, y] of Object.entries(d.series)) {
        if (!Array.isArray(y) || n in ctx.signed) continue;
        let k = -1; y.forEach((v, i) => { if (Number.isFinite(v) && (k < 0 || Math.abs(v) > Math.abs(y[k]))) k = i; });
        if (k >= 0) ctx.signed[n] = y[k];
        if (/ input$/.test(n) && k >= 0 && !ctx.input) {
          const nz = y.map((v, i) => (Number.isFinite(v) && Math.abs(v) > 1e-9 * Math.abs(y[k]) ? i : -1)).filter((i) => i >= 0);
          ctx.input = { peak: y[k], t0: d.t[nz[0]], t1: d.t[nz[nz.length - 1]] };
        }
      }
    }
  }
  // monitor stations of the case (station1 root, x, y, z, nx, ny, nz) for runs whose results do not carry station_ref
  if (th.length && !sm.station_ref) ctx.stationRef = await caseStationRefs(run);
  if (res.model === 'ase' && sm.sensors && run.files.includes('config_resolved.txt')) {
    const cfg = await api.text(fpath(run, 'config_resolved.txt')).catch(() => '');
    ctx.sensors = {};
    for (const m of cfg.matchAll(/^\s*sensor\d+\s*=?\s+([^,\s]+)\s*,\s*(\w+)([^\n#]*)/gm)) {
      const kv = Object.fromEntries([...m[3].matchAll(/(\w+)\s*=\s*([^,\s]+)/g)].map((x) => [x[1], x[2]]));
      ctx.sensors[m[1]] = { kind: m[2], ...kv };
    }
  }
  return ctx;
}

/** Monitor stations of the run's case {name: [x, y, z]} (station1 root, x, y, z, nx, ny, nz in config_resolved.txt),
 *  for runs whose results.txt has no station_ref (transient, ASE response). */
async function caseStationRefs(run) {
  const out = {};
  if (!run.files.includes('config_resolved.txt')) return out;
  const cfg = await api.text(fpath(run, 'config_resolved.txt')).catch(() => '');
  for (const m of cfg.matchAll(/^\s*station\d+\s*=?\s+([^,\s]+)\s*,\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)/gm)) {
    out[m[1]] = [Number(m[2]), Number(m[3]), Number(m[4])];
  }
  return out;
}

/** A rigid-aero run with its own lifting surfaces never reads the structure (builder need_modes=False; the Model
 *  step says "Structure not used"): config_resolved.txt still carries the default structure key (B35 / B79). */
const structNotRead = (get) => {
  const model = get('model').toLowerCase(), mode = get('mode').toLowerCase();
  return !!get('surface1') && ((model === 'uvlm' && mode !== 'flutter') || (['tsd', 'aero'].includes(model) && mode === 'steady'));
};
/** structure / structure_file of the run's config_resolved.txt (cannot be stale, unlike the title). */
async function runStructure(run) {
  if (!run.files.includes('config_resolved.txt')) return '';
  try {
    const txt = await api.text(fpath(run, 'config_resolved.txt'));
    const get = (k) => { const m = txt.match(new RegExp(`^\\s*${k}\\s*=?\\s+([^#%\\r\\n]+)`, 'm')); return m ? m[1].trim().replace(/^"|"$/g, '') : ''; };
    const s = get('structure'), f = get('structure_file');
    if (get('elastica_ei')) return 'beam stiffness (elastica) on the wing';
    if (structNotRead(get)) return 'rigid (no structure read)';
    return s ? `${STRUCT_WORDS[s] || `structure ${s}`}${f ? ` · ${baseName(f)}` : ''}` : '';
  } catch { return ''; }
}

function foldTable(title, node, open = true) {
  return el('details.card.rfold', { open }, el('summary', { text: title }), el('div.rscroll', {}, node));
}

/** The line that says why a run failed: the last line of results.txt `error`, else the last error-like line of log.txt. */
function lastErrorLine(err, log) {
  const lines = (s) => String(s || '').split(/\r?\n/).map((x) => x.trim()).filter(Boolean);
  const e = lines(err);
  if (e.length) return e[e.length - 1];
  const l = lines(log);
  return [...l].reverse().find((x) => /error|exception|traceback|failed|abort/i.test(x)) || l[l.length - 1] || '';
}

/** Show the log panel of the results step and scroll it to its end. */
function openLog() {
  const b = $('[data-panel-toggle="bottom"]');
  if (b && b.getAttribute('aria-expanded') !== 'true') b.click();
  const lg = $('#runLog');
  if (lg) requestAnimationFrame(() => { const p = lg.parentElement; if (p) p.scrollTop = p.scrollHeight; lg.scrollTop = lg.scrollHeight; });
}

/** A run that did not finish: what failed, the error line and the log; no result tiles (nothing physical was computed). */
// The case a run came from, when Studio can open it (configs/** or studio_runs/**): the button loads it
// into the editor on Flight conditions, so a result can be edited and run again.
function caseOfRun(res) {
  if (R.run && R.run.survey_case) return null;                 // a flight case of a load survey: edit the survey itself
  if (R.run && R.run.study) return `output/${R.run.name}`;     // one run of a study: the study's case with its values
  const c = String(res.config || '').replace(/\\/g, '/');
  const m = c.match(/(?:^|\/)((?:configs|studio_runs)\/.+\.txt)$/i);
  return m ? m[1] : null;
}
function editCaseButton(res) {
  const path = caseOfRun(res);
  if (!path || !hooks.openCase) return null;
  return el('button.btn.small.redit', { type: 'button', title: /^output\//.test(path) ? 'Open the case of this run in the editor, without the study, to change it and run it on its own'
    : `Open ${path} in the editor to change it and run again`,
    onclick: () => hooks.openCase(path) }, 'Edit and re-run…');
}

async function renderFailed(run, res, tk, main, ctrls) {
  // a parameter study that was stopped keeps the runs it finished (study.txt is written after each one)
  const sd = res.status !== 'running' && run.files.includes('study.txt') ? await getJson(run, 'study.txt').catch(() => null) : null;
  const log = run.files.includes('log.txt') ? await api.text(fpath(run, 'log.txt')).catch(() => '') : '';
  const line0 = lastErrorLine(res.error, log);
  // "ValueError: <message>": the message first, the Python exception class as a small note under it
  const exm = line0.match(/^([A-Za-z_][\w.]*(?:Error|Exception)):\s+([\s\S]+)$/);
  // a leading config key in form words, as the Run page says it ("nonlinear1: ..." -> "Nonlinear element 1: ...")
  const line = ((m0) => {
    const ix = /^([a-z_]+?)(\d+)\s*:\s*([\s\S]*)$/.exec(m0);
    if (ix && SCHEMAS[ix[1]]) return `${SCHEMAS[ix[1]].label} ${ix[2]}: ${ix[3]}`;
    if (ix && /^(surface|control|station)$/.test(ix[1])) return `${ix[1][0].toUpperCase()}${ix[1].slice(1)} ${ix[2]}: ${ix[3]}`;
    return m0;
  })(exm ? exm[2] : line0);
  const st = res.status || 'no status';
  const WHAT = { error: 'Run failed', failed: 'Run failed', cancelled: 'Run cancelled', running: 'Run still running',
    incomplete: 'Run stopped before it wrote its results' };
  const what = sd && sd.n_done && /^(cancelled|incomplete)$/.test(st) ? `Study stopped after ${sd.n_done} of ${nOf(sd.n_runs, 'run')}`
    : WHAT[st] || `Run did not finish (${st})`;
  const stopped = /^(cancelled|incomplete|running)$/.test(st);      // not an error: the log's last line, not in red
  const internal = !stopped && !!exm && /^(TypeError|KeyError|IndexError|AttributeError|NameError|UnboundLocalError|ZeroDivisionError|AssertionError|RecursionError)$/.test(exm[1]);
  const ERRK = new Set(['error_field', 'error_hint', 'error_code']);
  const efield = typeof res.error_field === 'string' && res.error_field ? res.error_field : (res.summary && typeof res.summary.error_field === 'string' ? res.summary.error_field : '');
  const ehint = splitHint({ hint: res.error_hint || (res.summary && res.summary.error_hint), field: efield });
  const rows = flatRows({ ...Object.fromEntries(Object.entries(res.summary || {}).filter(([k]) => !ERRK.has(k))),
    ...Object.fromEntries(Object.entries(res).filter(([k]) => !RES_KEYS.has(k) && !ERRK.has(k))) }, new Set(["model"]));
  const card = el('div.card.rhead.rfail', {},
    el('h2', {}, what),
    el('div.dim.small', { text: [`${tk.title}${tk.method ? ' · ' + tk.method : ''}${sd ? ', parameter study' : ''}`, res.title ? `“${niceTitle(res.title)}”` : '', res.created || '']
      .filter(Boolean).join('  ·  ') }),
    st === 'running' ? null : stopped ? (line ? el('div.desc.small', {}, 'Last line of the log: ', el('code', { text: line })) : null)
      : line ? el('pre.text.rerr', { text: line, title: String(res.error || line) }) : el('div.desc', { text: 'No error message was written.' }),
    // an input error (error_code RUN-INPUT): the setting to change, the config example, and the editor opened at it
    !stopped && efield ? el('div.desc.small.rfield', {}, 'Setting to change: ', el('b', { text: keyLabel(efield) }),
      $('#optShowKeys')?.checked ? el('code', { text: ` ${efield}` }) : null,
      // how to fix it, in the words of the forms; the config line only in the developer view ("Config keys")
      ehint.cfg && $('#optShowKeys')?.checked ? el('span', {}, ' · config line: ', el('code', { text: ehint.cfg })) : null,
      caseOfRun(res) && hooks.openCase ? el('button.btn.small', { type: 'button', style: 'margin-left:8px', title: `Opens ${caseOfRun(res)} in the editor at this setting`,
        onclick: () => hooks.openCase(caseOfRun(res), { key: efield }) }, `Edit ${keyLabel(efield)}`) : null,
      ehint.plain ? el('div.rhint', { text: `→ ${msgWords(ehint.plain)}` }) : null) : null,
    // a Python slip (TypeError, KeyError, ...) is a solver defect, not a fault of the case: said so in words; the
    // exception name only with "Config keys" (the developer view)
    !stopped && exm ? el('div.dim.small', { text: [internal
      ? 'An internal error of the solver, not a fault of the case: the log has the full trace for the FLAAP developers.' : 'The log has the full trace.',
    $('#optShowKeys')?.checked ? `(${exm[1]})` : ''].filter(Boolean).join(' ') }) : null,
    el('div.vact', {},
      log ? el('button.btn.small', { type: 'button', id: 'btnOpenLog', onclick: openLog }, 'Open log') : null,
      st === 'running' ? null : editCaseButton(res),      // a running run: Stop (below), not "Edit and re-run" (V53)
      el('span.dim.small', { text: st === 'running' ? 'The results appear here when it finishes.'
        : sd && sd.n_ok ? 'The results of the finished runs are below.'
        : /^(cancelled|incomplete)$/.test(st) ? 'No results were written. Run it again, or delete it (Select in the run list).'
          : `${rows.length ? 'Only the values below were written before the error' : 'Nothing was computed to show'}${internal ? '; other inputs may avoid the error.' : ': fix the case and run it again.'}` })));
  main.append(card);
  // R2: the warnings the run wrote before it stopped (a poor RFA fit, mesh checks) are on this page too
  if (st !== 'running') { const ws = warningsStrip(noticeAlerts(res.summary || {}, res.model, { rfaTile: false }), res); if (ws) main.append(ws); }
  if (sd) await showStudy(run, res, main).catch((e) => main.append(el('div.desc', { text: `Could not read the study: ${e.message}` })));
  // Q81: a run still computing, opened from the list: the solver's progress (progress.txt of its folder), polled
  // while this view is on screen; when the run ends the list reloads and the run opens with its results
  if (st === 'running' && run.path) {
    const pl = el('div.desc.small.rprog', { role: 'status', text: 'Waiting for the first progress report of the solver…' });
    card.insertBefore(pl, card.querySelector('.vact'));
    // Stop, as on the Run step: the job of this session that writes into this run's folder (V53)
    const norm = (p) => String(p || '').replace(/\\/g, '/').replace(/\/+$/, '').toLowerCase();
    fetch('/api/jobs').then((x) => (x.ok ? x.json() : null)).then((j) => {
      const job = ((j && j.jobs) || []).find((x) => x.status === 'running' && norm(x.output_dir) === norm(run.path));
      if (!job || !pl.isConnected) return;
      const stop = el('button.btn.small.danger', { type: 'button', title: 'Stop this run (the solver process is ended; only its log and the finished runs of a parameter study are kept)',
        onclick: async () => { stop.disabled = true; try { await api.cancel(job.id); pl.textContent = 'Stopping…'; } catch (e) { stop.disabled = false; toast(e.message, true); } } }, 'Stop run');
      card.querySelector('.vact').prepend(stop);
    }).catch(() => {});
    const n = (x) => typeof x === 'number' && Number.isFinite(x);
    const tick = async () => {
      if (!pl.isConnected) return;
      const r = await fetch(`/api/progress?dir=${encodeURIComponent(run.path)}`).then((x) => (x.ok ? x.json() : null)).catch(() => null);
      const p = r && r.progress;
      if (p) {
        pl.textContent = `Now: ${[n(p.stage_index) && n(p.stage_count) ? `step ${p.stage_index} of ${p.stage_count}` : '', p.stage || '',
          n(p.item_total) && p.item_total > 0 ? `${n(p.item_done) ? p.item_done : 0} of ${p.item_total}${p.item_what ? ` ${p.item_what}` : ''}` : '',
          n(p.elapsed_s) ? `${Math.round(p.elapsed_s + (n(p.mtime) && p.state === 'running' ? Math.max(0, Date.now() / 1000 - p.mtime) : 0))} s so far` : ''].filter(Boolean).join(' · ')}`;
        if (p.state && p.state !== 'running') { pl.textContent = 'The run has ended: loading its results…'; setTimeout(() => { if (pl.isConnected) loadRuns(run.name); }, 1500); return; }
      }
      setTimeout(tick, 2000);
    };
    tick();
  }
  // whatever results.txt still holds (partial values), folded and unformatted
  if (rows.length) {
    main.append(el('details.card.rfold.rawfold', {},
      el('summary', { text: `Values written before the failure (${rows.length})` }),
      el('table.kv', {}, rows.map(([k, v]) => el('tr', {}, el('td', { text: k }), el('td.num', { text: valText(v, 7) }))))));
  }
  await caseFacts(run, sd ? { ...res, summary: { ...(res.summary || {}), study: { settings: sd.settings || [] } } } : res, ctrls);
  renderArtifacts(run, res.artifacts || run.files.map((f) => ({ file: f })), ctrls);
}

/** Summary of a parameter study: what was varied, the chart and the table of its runs (each opens on its own). */
async function renderStudy(run, res, tk, main, ctrls) {
  const n = res.summary.study.n_runs;
  main.append(el('div.card.rhead', {}, editCaseButton(res),
    el('h2', {}, tk.title, el('span.rmethod', { text: ` · ${tk.method ? `${tk.method}, ` : ''}parameter study` })),
    el('div.dim.small', { text: [res.title ? `“${niceTitle(res.title)}”` : '', nOf(n, 'run'), res.created || '', typeof res.elapsed_s === 'number' ? `solver time ${fmt(res.elapsed_s, 3)} s` : '']
      .filter(Boolean).join('  ·  ') })));
  const strip = warningsStrip(noticeAlerts(res.summary, res.model, { rfaTile: false }), res);
  if (strip) main.append(strip);
  await showStudy(run, res, main);
  await caseFacts(run, res, ctrls);
  renderArtifacts(run, res.artifacts || [], ctrls);
}

async function renderSummary(run, main, ctrls) {
  let res = null;
  if (!run.files.includes('results.txt') && run.model) {
    // a Studio run stopped before it wrote results.txt (cancelled, killed, still running): say so, with its log
    await renderFailed(run, { status: run.status, model: run.model, mode: run.mode, title: run.title, config: run.config }, runTask(run, run), main, ctrls);
    return;
  }
  try { res = await getJson(run, 'results.txt'); } catch (e) {
    main.append(el('div.card', {}, el('h2', { text: 'No readable results.txt' }), el('div.desc', { text: `${e.message}. The Files view lists what the run wrote.` })));
    renderArtifacts(run, [], ctrls, true);
    return;
  }
  if (run.config) res.config = run.config;     // the saved Studio config follows a rename; results.txt keeps the old path
  R.casePath = { run: run.name, path: caseOfRun(res) };
  const tk = runTask(run, res);
  const ok = res.status === 'ok';
  if (!ok) { await renderFailed(run, res, tk, main, ctrls); return; }
  if ((res.summary || {}).study && run.files.includes('study.txt')) { await renderStudy(run, res, tk, main, ctrls); return; }
  const [ctx, struct] = await Promise.all([summaryCtx(run, res), runStructure(run)]);
  const head = el('div.card.rhead', {}, editCaseButton(res),
    el('h2', {}, tk.title, tk.method ? el('span.rmethod', { text: ` · ${tk.method}` }) : null,
      ok ? null : el('span.chip.error', { text: res.status || 'no status' })),
    el('div.dim.small', { title: 'Solver time: without the start-up that the run time in the top bar includes', text: [res.title ? `“${niceTitle(res.title)}”` : '', struct,
      // Q68: a run that read its GAFs from a stored table says so where the run is named
      typeof (res.summary || {}).gaf_source === 'string' && res.summary.gaf_source ? `aerodynamics from the stored GAF table ${baseName(res.summary.gaf_source)}` : '', res.created || '', typeof res.elapsed_s === 'number' ? `solver time ${fmt(res.elapsed_s, 3)} s` : '']
      .filter(Boolean).join('  ·  ') }));
  if (res.error) head.append(el('pre.text.rerr', { text: res.error }));
  main.append(head);
  const sm = res.summary || {};
  const { tiles, known } = summaryTiles(res, ctx);
  for (const t of tiles) {     // Q80: a critical speed where the roots swap carries the solver's doubt on its tile
    const v = parseFloat(t.value);
    if (!/^(flutter speed|divergence speed|divergence \(root)/.test(String(t.label)) || !Number.isFinite(v)) continue;
    if ((ctx.jumps || []).some(([x, h]) => Math.abs(x - v) <= Math.max(1.5 * h, 0.01 * v))) {
      t.sub = `${t.sub ? `${t.sub} · ` : ''}roots swap near this speed: refine the speed step to confirm`; t.warn = true;
    }
  }
  // order: tiles -> warnings strip -> the task's headline plot -> its result tables -> structural modes (folded)
  // -> pictures (folded) -> all values (folded)
  const shownTiles = tiles.filter((t) => !t.strip);
  // V32: the saved GAF table goes into a flutter run in one step: the same case, PK method, gaf_file set to it
  const ugT = shownTiles.find((t) => t.useGaf), ugCase = caseOfRun(res);
  if (ugT && ugCase && hooks.openCase) {
    ugT.action = { text: 'Use in a flutter run…', title: `Open ${ugCase} in the editor as a PK flutter case with gaf_file set to this table`,
      run: () => hooks.openCase(ugCase, { method: ['flutter', 'pk'], key: 'gaf_file', value: ugT.useGaf }) };
  }
  if (run.files.includes('trim_sides.txt')) main.append(el('div.desc', { text: `The values in these boxes are those of this half-model trim alone${sm.element_stress_right ? ', except the element stress' : ''}. The whole flight condition is in "Right and left side" below.` }));
  if (shownTiles.length) main.append(...tileBlocks(shownTiles));
  // V34: the warnings of the flutter files that results.txt does not repeat, the extrapolated-GAF one first with its action
  const nFw = new Set((ctx.fileWarn || []).map((w) => w.m)).size;
  const smW = JSON.stringify([sm.warnings || '', sm.notices || '']);
  // one line per kind of warning: the same sentence at several speeds (weak crossings) is said once with its speeds,
  // the solver's explanation behind "details"
  const grp = new Map();
  const lostTile = tiles.some((t) => t.alert && /roots did not converge/.test(t.alert.text || ''));
  for (const w of (ctx.fileWarn || []).filter((x) => !smW.includes(x.text.slice(0, 60)))) {
    if (/^\d+ PK roots? did not converge/.test(w.text)) {       // the speed tile says it; roots lost above that speed are a note
      if (lostTile) continue;
      const o = sm[`flutter_${w.m}`];
      if (o && typeof o.unconverged_from === 'number' && o.unconverged_from > o.velocity) {
        grp.set(`${w.m}|lost`, { ...w, more: [], info: true, text: `some roots above V = ${fmt(o.unconverged_from, 4)} m/s did not converge: the flutter speed below is not affected.`, details: `${w.text}.` });
        continue;
      }
    }
    const key = `${w.m}|${w.text.replace(/\d[\d.eE+-]*/g, '#')}`;
    if (grp.has(key)) grp.get(key).more.push(w); else grp.set(key, { ...w, more: [] });
  }
  const fileAlerts = [...grp.values()].map((w) => {
    if (!w.more.length) return w;
    const s = w.text.split(/(?<=\.)\s+/), at = (x) => (x.text.match(/\bat V = ([\d.eE+-]+)/) || [])[1];
    const vs = w.more.map(at).filter(Boolean);
    return { ...w, text: `${s[0]}${vs.length ? ` The same at V = ${vs.join(', ')} m/s.` : ` (${w.more.length + 1} times)`}`, details: s.slice(1).join(' ') };
  }).sort((a, b) => Number(b.extrap) - Number(a.extrap))
    .map((w) => ({ text: nFw > 1 ? `${cap1(methodLabel(w.m))}: ${w.text.replace(/^mode \d+: /, '')}` : cap1(w.text.replace(/^mode \d+: /, '')), title: `flutter_${w.m}.txt`, details: w.details || undefined, info: !!w.info,
      ...(w.extrap ? { act: 'Edit reduced frequencies', fix: { key: 'kmax' }, hint: 'Raise kmax (and nk) so the GAF table covers the reduced frequencies of the modes, then run again.' } : {}) }));
  const strip = warningsStrip([...fileAlerts.filter((a) => a.act), ...tiles.filter((t) => t.alert).map((t) => t.alert), ...noticeAlerts(sm, res.model, { tiles: true, jumps: (ctx.fileWarn || []).some((w) => w.jump),
    unconv: lostTile, rfaTile: tiles.some((t) => t.label === 'RFA fit error') }), ...fileAlerts.filter((a) => !a.act)], res);
  if (strip) main.append(strip);
  if (res.model === 'modal' && run.files.includes('gvt.txt')) await showGvt(run, res, main).catch((e) => main.append(el('div.desc', { text: `Could not read the comparison with the test: ${e.message}` })));
  for (const f of byPrefix(run, /^curves_(machlist|variation)_.*\.txt$/i)) await boundaryCard(run, f, main).catch((e) => main.append(el('div.desc', { text: `Could not draw the flutter boundary: ${e.message}` })));
  if (run.files.includes('trim_sides.txt')) await LC.sidesCard(run, main).catch((e) => main.append(el('div.desc', { text: `Could not show the two sides: ${e.message}` })));
  // the load set for the FE program before the span-load plot: it is what a loads engineer takes away
  if (res.model === 'trim' && res.mode === 'static' && !run.files.includes('nodal_loads.txt')) loadSetCard(run, res, main);
  await headlineCard(run, res, main);
  if (res.model === 'trim' && res.mode === 'survey') await LC.surveyCards(run, res, main).catch((e) => main.append(el('div.desc', { text: `Could not draw the survey: ${e.message}` })));
  if (run.files.includes('matched_filter.txt')) await LC.matchedCards(run, res, main).catch((e) => main.append(el('div.desc', { text: `Could not draw the gusts: ${e.message}` })));
  const twoSides = ['right', 'left'].every((s) => run.files.includes(`element_stress_${s}.txt`));
  if (run.files.includes('element_stress.txt')) await LC.stressCard(run, twoSides ? 'element_stress_right.txt' : 'element_stress.txt', main, (sm.element_stress || {}).stress_allowable ?? null, '', twoSides ? 'element_stress_left.txt' : '').catch((e) => main.append(el('div.desc', { text: `Could not draw the stresses: ${e.message}` })));
  if (res.model === 'flutter' && res.mode === 'uq' && run.files.includes('uq_samples.txt')) await uqHistCard(run, res, main).catch(() => null);
  if (res.model === 'ase' && res.mode === 'synthesis' && run.files.includes('ase_synthesis.txt')) await synthRootsCard(run, main).catch(() => null);
  if (run.files.includes('nodal_loads.txt')) await nodalLoadsCard(run, res, main).catch(() => null);
  for (const lf of run.files.filter((f) => /^loads_.*\.txt$/.test(f))) await loadMethodsCard(run, lf, main).catch(() => null);
  // tables: per-output peaks / max / min, records (margins vs V, time marching, ...), dicts of dicts (geometry, loads)
  const { model: facts, ...smT } = sm;
  for (const k of CARD_KEYS) delete smT[k];
  // state-space export: whether each exported system is stable, and its least damped root
  const ss = getPath(sm, 'statespace.stability');
  if (Array.isArray(ss) && ss.length) {
    const n = (x) => (typeof x === 'number' && Number.isFinite(x) ? x : null);
    main.append(foldTable('Stability of the exported systems', el('div', {}, el('div.rscroll', {},
      gridTable(['speed [m/s]', 'loop', 'states', 'stable', 'roots in the right half-plane', 'lowest damping ratio', 'at [Hz]', 'largest real part [1/s]'],
        ss.map((r) => [r.V, r.loop, r.states, r.stable === true || r.stable === 'true' ? 'yes' : 'no', r.unstable_roots, n(r.least_damping_ratio), n(r.least_damping_freq_hz), n(r.max_real)]))),
    el('div.help.small', { text: 'Roots of the A matrix of each system. open: aircraft and actuators without the control law; closed: with it. Roots at the origin (rigid body, integrators) are not counted as unstable.' }),
    el('button.btn.small', { text: 'Open the matrices', onclick: () => showView('files', { file: 'ase_statespace.txt' }) })), true));
  }
  if (smT.statespace && smT.statespace.stability) smT.statespace = { ...smT.statespace, stability: undefined };       // its own card
  const tabs = summaryTables(smT, { units: ctx.units, vSweep: ctx.vSweep });
  for (const tb of tabs) main.append(foldTable(cap1(tb.title), tb.node, tb.open !== false));
  // the built structure model (mass, CG, mode counts, size): the same card as on the Structure step, in words
  if (facts && typeof facts === 'object') {
    const unitOne = (k) => facts[k] && Number(facts[k].value) === 1;
    const node = el('div.rfacts-model');
    // V16 / V2: a built-in model has no file, so no unit system to guess and no "not known" paragraphs: "built-in, SI";
    // a beam model's size is its axis length (a 0 chord reads as a broken model)
    const cfgTxt = run.files.includes('config_resolved.txt') ? await api.text(fpath(run, 'config_resolved.txt')).catch(() => '') : '';
    const sKey = ((cfgTxt.match(/^\s*structure\s*=?\s+([^\s#%]+)/m) || [])[1] || '').toLowerCase();
    const builtIn = /^(goland|goland_ctrl|goland_flap|agard445|demo_aircraft|plate|beam|section)$/.test(sKey);
    const F = { ...facts };
    const skipF = ['length_scale', 'mass_scale'].filter(unitOne);
    if (builtIn) {
      F.units = { value: /^(plate|beam)$/.test(sKey) ? 'SI (m, kg, s)' : 'built-in model, SI (m, kg, s)', unit: '-' };
      skipF.push('length_scale', 'mass_scale');
      for (const k of ['total_mass', 'cg', 'inertia_pitch', 'inertia_roll']) if (F[k] && (F[k].value === null || F[k].value === undefined || F[k].value === 'none')) skipF.push(k);
    }
    const bb = F.bounding_box && F.bounding_box.value;
    if (bb && Array.isArray(bb.min) && Array.isArray(bb.max)) {
      const ext = bb.max.map((h, i) => Math.abs(Number(h) - Number(bb.min[i])));
      const big = Math.max(...ext);
      if (big > 0 && ext.filter((e) => e < 1e-9 * big).length === 2) {
        F.bounding_box = { ...F.bounding_box, value: `beam axis, ${fmt(big, 4)} m long along ${'xyz'[ext.indexOf(big)]}`, unit: '-' };
      }
    }
    if (renderModelFacts(node, F, { skip: skipF })) main.append(foldTable('Structure model', node, false));
  }
  // grid point force balance of the modes: whether it closes, and where the forces are
  const gb = sm.grid_force_balance;
  if (gb && gb.relative_residual !== undefined) {
    const err = Math.max(...[].concat(gb.relative_residual).map(Number));
    if (Number.isFinite(err)) {
      const node = el('div', {}, el('div.help.small', { text: `Element, inertia and support forces at every grid, for each of the ${[].concat(gb.labels).length} elastic modes, in the units of the deck (generalized mass 1). ${err < 1e-6 ? 'They balance at every free grid' : 'They do not balance at every free grid'}: largest error ${fmt(err, 2)} of the element forces.` }),
        el('button.btn.small', { text: `Open ${gb.file}`, onclick: () => showView('files', { file: gb.file }) }));
      main.append(foldTable('Grid point forces', node, true));
    }
  }
  const covered = new Set(['statespace.stability', 'notices', 'warnings', 'model', ...tabs.flatMap((x) => x.paths)]);
  // other top-level entries of results.txt (export file lists, ...): record lists as tables, the rest in the fold
  const extra = Object.fromEntries(Object.entries(res).filter(([k]) => !RES_KEYS.has(k)));
  const xtabs = summaryTables(extra);
  for (const tb of xtabs) main.append(foldTable(cap1(tb.title), tb.node, false));
  const xcov = new Set(xtabs.flatMap((x) => x.paths));
  // pictures written by the run (animations, deformed stills, span-load figures): folded, the views have the interactive versions
  const vis = (run.figures || []).filter((f) => /^figures\/(anim_.*\.gif|.*_deformed\.png|divergence_mode\.png|spanload_.*\.png)$/i.test(f))
    .sort((a, b) => Number(/\.png$/i.test(a)) - Number(/\.png$/i.test(b)));
  if (vis.length) {
    const row = el('div.anim-row');
    for (const f of vis) {
      const cap = f.replace(/^figures\//, '');
      row.append(el('figure', { onclick: () => showLightbox(fpath(run, f), cap), title: 'click to enlarge' },
        el('img', { src: fileUrl(fpath(run, f)) + `&t=${Math.round(run.mtime)}`, alt: cap, loading: 'lazy' }), el('figcaption', { text: cap })));
    }
    main.append(el('details.card.rfold.anim-card.rvis', {}, el('summary', { text: `Pictures written by the run (${vis.length})` }), row,
      rhint(vis.some((f) => /\.gif$/i.test(f)) ? 'GIF: animation; PNG: still. Click to enlarge'
        : 'Click a picture to enlarge · tick "Write mode animations" on the Run step for the animated GIF','GIF = deformed structure / aero mesh over the response; PNG = deformed shape at the critical or trimmed state and the spanwise internal loads. Click to enlarge; the Time and Flutter views have the interactive versions.')));
  }
  const rows = [...flatRows(sm, covered), ...flatRows(extra, xcov)];
  if (rows.length) {
    main.append(el('details.card.rfold.rawfold', { open: !known && !tiles.length },
      el('summary', { text: `All result values (${rows.length})` }),
      el('table.kv', {}, rows.map(([k, v]) => el('tr', {}, el('td', { text: k }), el('td.num', { text: valText(v, 7) }))))));
  }
  await caseFacts(run, res, ctrls);
  renderArtifacts(run, res.artifacts || [], ctrls);
}

/** One strip of warnings under the Summary tiles: what is wrong and what it means, with the action as a button
 *  (opens the case in the editor) when Studio can open the case. The message code (CFG-...) is in the tooltip. */
function warningsStrip(alerts, res) {
  const seen = new Set();
  const list = alerts.filter((a) => a && a.text && !seen.has(a.text) && seen.add(a.text));
  if (!list.length) return null;
  const path = caseOfRun(res);
  const notes = list.every((a) => a.info);
  return el(notes ? 'div.card.rwarnings.notes' : 'div.card.rwarnings', { role: 'list', 'aria-label': notes ? 'Notes' : 'Warnings' },
    // warnings first, notes (the case already meets the rule) after them in grey with an "i"
    [...list.filter((a) => !a.info), ...list.filter((a) => a.info)].map((a) => el(a.info ? 'div.rwarn.info' : 'div.rwarn', { role: 'listitem', title: [a.code, a.title].filter(Boolean).join(' · ') || null },
      el('span.wi', { text: a.info ? 'i' : '!', 'aria-hidden': 'true' }),
      el('span.wt', {}, niceTitle(a.text), a.details ? el('details.wdet', {}, el('summary', { text: 'details' }), el('div', { text: niceTitle(a.details) })) : null),
      // the action opens this run's case at the field (fix.key, with the value proposed) or step (fix.step) it names
      a.act ? (path && hooks.openCase
        ? el('button.btn.small.wact', { type: 'button', title: `${a.hint ? `${a.hint} ` : ''}Opens ${path} in the editor${a.fix && a.fix.value !== undefined ? ' with that value set' : ''}; run it again from there.`,
          onclick: () => hooks.openCase(path, a.fix || null) }, a.act)
        : el('span.wact.dim', { text: `To do: ${a.hint || a.act}` })) : null)));
}

/** The task's headline plot on the Summary, drawn by the widget of its own view (flutter: V-g / V-f; time
 *  response: the root loads or the first physical signals; trim: span loads; curves: the first curves file). */
function headlineOf(run, res) {
  if (res.model === 'trim' && res.mode === 'survey') return null;             // V-n diagram and critical cases (load_results.js)
  if (res.mode === 'matched_filter') return null;     // the worst gusts (load_results.js)
  if (flutterFiles(run).length) return { view: 'flutter', title: 'Damping and frequency' };
  if (res.mode === 'gaf' && run.files.includes('gaf_table.txt')) return { view: 'gaf', title: 'Generalized aerodynamic forces Q_ij(k)' };
  const curves = byPrefix(run, /^curves_.*\.txt$/i).filter((f) => !/residual/i.test(f));
  // the critical gust gradient's history leads where the run writes one (ASE GLA)
  const times = byPrefix(run, /^timehist_.*\.txt$/i).sort(byRecord);
  if (res.model === 'freeplay' && curves.length && !(res.mode === 'time' && times.length)) {
    const lco = curves.find((f) => /^curves_lco_df\.txt$/i.test(f));
    return { view: 'curves', file: lco || curves[0],
      title: lco ? 'LCO amplitude and frequency' : undefined };
  }
  if (times.length) return { view: 'time', file: times[0] };
  const sl = byPrefix(run, /^spanload_.*\.txt$/i);
  if (sl.length) return { view: 'tables', file: sl[0], span: true, title: 'Spanwise loads' };
  // a flexible wing (elastica_ei): its deflected shape before the span load of the rigid wing; an incidence sweep: lift first
  if (curves.length) return { view: 'curves', file: curves.find((f) => /^curves_elastica_shape\.txt$/.test(f)) || curves.find((f) => /^curves_aero_lift\.txt$/.test(f)) || curves[0] };
  if (run.files.includes('tsd_steady.txt')) return { view: 'tsd', title: res.model === 'tsd' && res.mode === 'steady' ? 'Chordwise Cp' : 'Chordwise Cp of the TSD mean flow' };
  if (res.model === 'modal' && run.files.includes('modes.txt')) return { view: 'modes', title: 'Mode shapes' };
  // the shape the wing diverges in: the Modes 3D view of a trim run opens on it (renderModes)
  if (res.model === 'trim' && res.mode === 'divergence' && (res.summary || {}).divergence_mode && run.files.includes('modes.txt')) return { view: 'modes', title: 'Divergence mode shape', diverge: true };
  if (run.files.includes('heating.txt')) return { view: 'heating', title: 'Heat flux on the surfaces' };
  return null;
}
async function headlineCard(run, res, main) {
  const h = headlineOf(run, res);
  if (h && h.view === 'gaf') {
    const body = el('div.rhl-body');
    main.append(el('div.card.rheadline', {}, el('div.rhl-head', {}, el('h4', { text: h.title })), body));
    try { await gafPanel(run, res, body); } catch (e) { body.append(el('div.desc', { text: `Could not draw the GAF table: ${e.message}` })); }
    return;
  }
  const v = h && VIEWS.find((x) => x.id === h.view);
  if (!v || !v.has(run)) return;
  const body = el('div.rhl-body');
  const sub = h.view === 'time' ? { time: h.file } : h.view === 'curves' ? { curves: h.file } : h.view === 'tables' ? { tables: { file: h.file, table: 0 } } : {};
  const ttl = el('h4', { text: h.title || '' });
  const card = el('div.card.rheadline', {}, el('div.rhl-head', {}, ttl,
    el('button.btn.small', { type: 'button', title: `Open the ${v.label} view with every control`, onclick: () => showView(h.view, sub) }, `Open in ${v.label} →`)), body);
  main.append(card);
  const side = el('div');                    // the view's controls stay on its own tab
  try {
    if (h.view === 'flutter') { await renderFlutter(run, body, side, { headline: true, ttl }); return; }
    if (h.span) { await spanloadPanel(run, h.file.replace(/^spanload_|\.txt$/g, ''), body, { embedded: true }); return; }
    if (h.view === 'tsd') { await renderTsd(run, body, side, { headline: true }); return; }
    if (h.view === 'heating') {
      const box = el('div.rhl-3d', { style: { height: '620px', display: 'flex', flexDirection: 'column' } });
      body.append(box);
      await v.render(run, box, side);
      const d = await getJson(run, 'heating.txt');
      body.append(el('h4', { text: 'Hottest place of each part' }),
        gridTable(['part', 'where', 'largest heat flux [kW/m²]', 'wall [K]', 'at x, y, z [m]', 'heat taken up [kW]', 'area [m²]'], heatRows(d)),
        ...heatNotes(d).map((t) => el('div.desc.small.cnote', { text: `${t[0].toUpperCase()}${t.slice(1)}.` })));
      return;
    }
    if (h.view === 'modes') {
      // the animated 3-D shape of one mode; the mode picker and display options are on the Modes 3D tab
      const box = el('div.rhl-3d', { style: { height: '360px', display: 'flex', flexDirection: 'column' } });
      const picks = !!main.querySelector('.stat.pick[data-mode]');
      body.append(box, el('div.desc.small', { text: h.diverge ? 'The shape the wing diverges in at the lowest divergence speed (size arbitrary, animated). The structural modes are on the Modes 3D tab.' : picks ? 'The mode named in the view, animated. Click a mode tile above to show another mode; the amplitude and the view are on the Modes 3D tab.' : 'The mode named in the view, animated. Pick another mode, the amplitude or the view on the Modes 3D tab.' }));
      await renderModes(run, box, side);
      return;
    }
    const d = await getJson(run, h.file);
    if (h.view === 'time') {
      const S = d.series || {}, units = d.units || {};
      // a span cut that decides the critical gust is drawn; in turbulence the bending of the root cut
      const critSpan = (res.summary && res.summary.critical_output) || (res.model === 'gust' && res.mode === 'continuous' ? Object.keys(S).find((n) => /^span\d+\.M/.test(n)) : undefined);
      const all = Object.keys(S).filter((n) => !/^span\d+\./.test(n) || n === critSpan);
      let pick = all.filter((n) => /^root[. ](F[xyz]|M[xyz])/.test(n));     // root.Fz, or "root Mx [N m]:open loop"
      // UVLM gust: the gust increments the Summary tiles report, and the gust itself
      if (!pick.length && all.includes('dCL_gust')) pick = all.filter((n) => /^d\w+_gust$|^gust_at_LE$/.test(n));
      if (!pick.length) pick = all.filter((n) => /^(w \[m\]|a \[g\]):/.test(n) || /^[^:]+\.(F[xyz]|M[xyz])/.test(n) || (units[n] && !/^(eta|etad|etadd|F):/.test(n)));
      if (!pick.length) pick = all.filter((n) => /^eta:/.test(n));
      // the critical output of the run (a fin-root side force under a lateral gust) leads the plot
      const crit0 = res.summary && (critSpan || (res.summary.gla && res.summary.gla.critical_output));
      // general-plant GLA names the series "<output>:open loop" / ":closed loop" (V30)
      const crit = typeof crit0 === 'string' ? (S[crit0] ? crit0 : all.find((n) => n.startsWith(`${crit0}:`))) : null;
      if (typeof crit === 'string' && S[crit]) {
        const st = crit.split('.')[0] + '.';
        pick = [crit, ...all.filter((n) => n !== crit && n.startsWith(st) && /\.(F[xyz]|M[xyz])/.test(n)), ...all.filter((n) => res.model === 'gust' && (n === 'dnz' || n === 'dny')), ...pick.filter((n) => n !== crit && n !== 'dnz' && n !== 'dny' && !n.startsWith(st))];
      }
      // each peak and unit once: a large model has hundreds of signals, and isZero compares every one with all the others
      const once = (f) => { const m = new Map(); return (n) => { if (!m.has(n)) m.set(n, f(n)); return m.get(n); }; };
      const pk = once((n) => (S[n] || []).reduce((a, v) => (Number.isFinite(v) ? Math.max(a, Math.abs(v)) : a), 0));
      const unit = once((n) => unitOf(n, units));
      const isZero = (n, set) => pk(n) <= 1e-6 * set.reduce((a, m) => (unit(m) === unit(n) ? Math.max(a, pk(m)) : a), 0);
      const lmhH = loadMethodHooks(all);
      // total loads carry all eight components: the largest force and the bending / torsion about the cut lead, not Fx and Fy
      const full = totalLoadPick(all, S);
      if (full) pick = full;
      else if (lmhH) {
        const comps = [...new Set(pick.map((n) => (n.match(LM_RE) || [])[1]).filter(Boolean))].slice(0, 2);
        pick = all.filter((n) => comps.includes((n.match(LM_RE) || [])[1]));
      } else {
        pick = pick.filter((n) => !/\.(mdm|mam|aero)$/.test(n) || !pick.includes(n.replace(/\.(mdm|mam|aero)$/, '.fsm')));
        // V30: open and closed loop of one quantity stay together (three quantities, both loops), not the first four series
        const loopBase = (n) => String(n).replace(/:(?:(?:open|closed) loop(?:, limited)?|limited|linear)$/, '');
        const bases = [...new Set(pick.map(loopBase))];
        pick = bases.length < pick.length ? pick.filter((n) => bases.slice(0, 3).includes(loopBase(n))) : pick.length > 4 ? [...pick.filter((n) => !isZero(n, pick)), ...pick.filter((n) => isZero(n, pick))].slice(0, 4) : pick;
      }
      // actuator limits: the deflection of the actuator, with and without its limits, under the loads
      const alim = res.summary && res.summary.actuator_limits;
      if (!alim && res.summary && res.summary.law_nonlinear && Array.isArray(res.summary.actuators)) pick.push(...all.filter((n) => res.summary.actuators.includes(String(n).split(':')[0]) && !pick.includes(n)));
      if (alim && typeof alim === 'object') for (const a of Object.keys(alim).filter((k) => alim[k] && typeof alim[k] === 'object' && !Array.isArray(alim[k]))) pick.push(...all.filter((n) => (n === a || n.startsWith(`${a}:`)) && !pick.includes(n)));
      // nonlinear elements: the deflection of each next to the linear model (the first two)
      const elm = all.filter((n) => /^element:/.test(n)), en = [...new Set(elm.map((n) => n.split(':')[1]))].slice(0, 2);
      pick.push(...elm.filter((n) => en.includes(n.split(':')[1]) && !pick.includes(n)));
      const isCtl = (g) => !!(alim && typeof alim === 'object' && alim[g] && typeof alim[g] === 'object') || !!(!alim && res.summary && res.summary.law_nonlinear && Array.isArray(res.summary.actuators) && res.summary.actuators.includes(g));
      // V18: a component that is round-off (peak below 1e-6 of the largest of its unit: Fz under a lateral gust) is not
      // drawn as a load history; it is named as zero instead
      const zero = pick.filter((n) => isZero(n, pick));
      if (zero.length && zero.length < pick.length) {
        pick = pick.filter((n) => !zero.includes(n));
        body.append(el('div.desc.small.cnote', { text: `Not drawn: ${zero.map((n) => `${signalName(n).name} (zero: largest |value| ${fmt(pk(n), 2)} ${unitOf(n, units)}, round-off)`).join('; ')}.` }));
      }
      ttl.textContent = `Time response · ${d.title ? niceTitle(d.title) : h.file}`;
      // continuous turbulence: the trace is one random realisation, its peaks are not the design values (1σ tiles)
      if (res.model === 'gust' && res.mode === 'continuous') body.append(el('div.desc.small.cnote', { text: 'One random realisation of the turbulence, for illustration: its peaks are not design values. The design increments above are the 1σ values Ā × U_σ from the spectrum.' }));
      // GLA: the run writes the time history of one gradient H; say which one carries the envelope (B61)
      const gr = res.summary && res.summary.gla && Array.isArray(res.summary.gla.rows) ? res.summary.gla.rows : null;
      if (gr && d.meta && typeof d.meta.H === 'number' && gr.length > 1) {
        const big = (c) => gr.reduce((a, r) => (typeof r[c] === 'number' && (!a || Math.abs(r[c]) > Math.abs(a[c])) ? r : a), null);
        const ro = big('cut_Mx_open_max') || big('Mx_open'), rc = big('cut_Mx_closed_max') || big('Mx_closed');
        const here = gr.find((r) => r.H === d.meta.H);
        const crit = ro && rc && ro.H === rc.H ? (ro.H !== d.meta.H ? [`at H = ${fmt(ro.H, 3)} m (open and closed loop)`] : [])
          : [ro && ro.H !== d.meta.H ? `open loop at H = ${fmt(ro.H, 3)} m` : null, rc && rc.H !== d.meta.H ? `closed loop at H = ${fmt(rc.H, 3)} m` : null].filter(Boolean);
        const stG = (String(res.summary.gla.critical_output || 'root.Mx').match(/^([^.]+)/) || [])[1] || 'root';
        body.append(el('div.desc.small.cnote', { text: `Gust gradient H = ${fmt(d.meta.H, 3)} m${d.meta.critical ? ' (the critical one)' : ''}${here && typeof here.Mx_reduction === 'number' ? `: station “${stG}” bending Mx peak −${fmt(100 * here.Mx_reduction, 3)} % closed vs open` : ''}.${crit.length ? ` The largest station “${stG}” bending Mx is ${crit.join(', ')}.` : ''}${d.meta.critical ? '' : ' Every gradient is in the table “per gust gradient H”.'}` }));
      }
      // the chart title names the station; the y axis only the component (a long name is cut on a 170 px chart)
      const yl = (g) => { const s = signalName(g); if (g === 'wg [m/s]') return 'w_g [m/s]'; if (/^element(_load)?:/.test(g)) return withUnit(g.startsWith('element:') ? 'deflection' : 'load', unitOf(g, units) || ''); if (/^dn[zy]$/.test(g)) return withUnit(g === 'dnz' ? 'Δn_z' : 'Δn_y', unitOf(g, units) || 'g'); const u = unitOf(g, units) || units[pick.find((n) => n.startsWith(`${g}:`))] || ''; const c = (s.station !== undefined || /^span\d/.test(g)) && String(g).match(/\.(F[xyz]|M[xyzbt])(?:\.\w+)?$/) || /^Station .* (F[xyz]|M[xyzbt])$/.exec(s.name);
        return withUnit(c ? c[1] : s.name !== g ? s.name : g, u); };
      if (lmhH && lmhH.several) body.append(el('div.desc.small.cnote', { text: `${lmhH.styles}: the same station load by each method chosen. Every station and component is in the Time view.` }));
      const shown = Object.fromEntries(pick.map((n) => [n, S[n]]));
      const pts = await loadPoints(run, d);
      const named = timeHooks(run.model, shown, units, pts.loadsT, pts.ptTag, lmhH);
      groupedCharts(body, side, { x: d.t, series: shown, xlabel: 't [s]', key: `hl:${h.file}`, height: 170, limWords: limitedBy(res.summary),
        ylabelOf: (g) => (isCtl(g) ? withUnit('deflection', unitOf(g, units) || units[pick.find((n) => n.startsWith(`${g}:`))] || '') : named.ylabelOf ? named.ylabelOf(g) : signalName(g).name === g && /[:]/.test(pick.find((n) => n.startsWith(g)) || '') ? g : yl(g)), ...(lmhH || {}),
        ...(named.labelOf ? { groupOf: named.groupOf, labelOf: named.labelOf, titleOf: named.titleOf } : {}) });
    } else {
      ttl.textContent = d.title ? niceTitle(d.title) : h.file;
      const o = await curvesOpts(run, h.file, d);
      if (o.titled) o.hooks.titleOf = () => String(d.ylabel || '');   // the card heading already gives the file's title
      // ASE synthesis: "max Re(lambda)" said in words
      const syn = res.model === 'ase' && res.mode === 'synthesis' && /^curves_synthesis/i.test(h.file);
      if (syn) {
        ttl.textContent = 'Growth rate of the least stable motion over speed, without and with the controller';
        o.hooks.titleOf = () => 'fastest growth rate [1/s]';
        o.hooks.ylabelOf = () => 'growth rate [1/s]';
        o.hooks.labelOf = (n) => (/closed/.test(n) ? 'with controller' : /open/.test(n) ? 'without controller' : n);
        const vd = d.meta && Number(d.meta.design_velocity);
        o.pre.push(el('div.desc.small.cnote', { text: `Below 0 every motion dies out; where a line rises through 0 the system becomes unstable (flutter). The controller was designed at V = ${Number.isFinite(vd) ? fmt(vd, 4) : '?'} m/s.` }));
      }
      body.append(...o.pre);
      groupedCharts(body, side, { x: d.x, series: o.series, xlabel: d.xlabel || 'x', ylabel: syn ? 'fastest growth rate [1/s]' : (d.ylabel || ''), logx: o.logx, logy: o.logy, key: `hl:${h.file}`, height: 190, ...o.hooks });
    }
  } catch (e) { body.append(el('div.desc', { text: `Could not draw the plot: ${e.message}` })); }
}

/** The cards of the load analyses (load_results.js) with the helpers of this file. */
const LC = loadCards({ getJson, newPlot, plotBox, segEl, groupedCharts, onCleanup,
  spanloadPanel: (...a) => spanloadPanel(...a), has: (run, f) => run.files.includes(f), sub: (k) => R.sub[k] || (R.sub[k] = {}),
  openRun: (name) => openRun(name), download: (run, f) => fileUrl(fpath(run, f)) + '&download=1' });
/** The cards of a ground vibration test comparison / model update (gvt_results.js). */
const showGvt = gvtCards({ getJson, text: (run, f) => api.text(fpath(run, f)), caseOf: (res) => caseOfRun(res),
  openCase: (...a) => hooks.openCase?.(...a), showView: (...a) => showView(...a) });
/** Time histories: the critical record first, the element stresses behind the response itself. */
const recordRank = (f) => (/_critical\.txt$/.test(f) ? 0 : /^timehist_element_stress/.test(f) ? 2 : 1);
const byRecord = (a, b) => recordRank(a) - recordRank(b);
/** The chart and the run table of a parameter study (study_results.js). */
const compareStudies = studyCompare({ getJson, newPlot, plotBox, segEl });
const showStudy = studyCards({ getJson, newPlot, plotBox, segEl, openRun: (name) => openRun(name), sub: (k) => R.sub[k] || (R.sub[k] = {}) });
/** Summary entries that these cards and the tiles already show: no second table of them (they stay in All result values). */
const CARD_KEYS = ['envelope', 'root_envelope', 'critical_cases', 'vn', 'max_stress', 'matched_filter', 'correlated_loads', 'element_stress', 'element_stress_right', 'element_stress_left', 'actuator_limits', 'law_nonlinear', 'limited_by', 'actuator_use', 'turbulence_level', 'trim_sides', 'study', 'study_range'];
/** A card like the headline plot: heading, an "Open in <view>" button, body. */
function extraCard(main, title, view, sub, label) {
  const body = el('div.rhl-body');
  main.append(el('div.card.rheadline', {}, el('div.rhl-head', {}, el('h4', { text: title }),
    el('button.btn.small', { type: 'button', title: `Open the ${label} view with every control`, onclick: () => showView(view, sub) }, `Open in ${label} →`)), body));
  return body;
}
/** A short line key of a chart's reference lines: colour swatch and words. */
const lineKey = (items) => el('div.desc.small.cnote', {}, items.map(([color, dash, text]) => el('span', { style: { marginRight: '14px', whiteSpace: 'nowrap' } },
  el('span', { style: { display: 'inline-block', width: '18px', verticalAlign: 'middle', marginRight: '5px', borderTop: `2px ${dash ? 'dashed' : 'solid'} ${color}` } }), text)));
/** Monte-Carlo flutter (flutter uq): histogram of the flutter speed of the samples (uq_samples.txt), with the
 *  nominal structure, the mean and the 5 % / 95 % values as vertical lines. */
async function uqHistCard(run, res, main) {
  const d = await getJson(run, 'uq_samples.txt');
  const rows = Array.isArray(d.samples) ? d.samples : [];
  const v = rows.map((r) => r && r.flutter_speed).filter((x) => typeof x === 'number' && Number.isFinite(x));
  const body = extraCard(main, 'Spread of the flutter speed over the random samples', 'tables', { tables: { file: 'uq_samples.txt', table: 0 } }, 'Tables');
  if (v.length < 2) { body.append(el('div.desc', { text: `${v.length} of ${rows.length} samples flutter in the speed sweep: too few for a histogram. Extend the velocity sweep.` })); return; }
  const lo = Math.min(...v), hi = Math.max(...v);
  const nb = Math.max(5, Math.min(25, Math.round(2 * Math.cbrt(v.length) + 2)));
  const w = hi > lo ? (hi - lo) / nb : Math.max(1e-3, Math.abs(lo) * 0.01);
  const cnt = new Array(nb).fill(0);
  for (const x of v) cnt[Math.min(nb - 1, Math.max(0, Math.floor((x - lo) / w)))] += 1;
  const xs = [lo], ys = [0];
  cnt.forEach((c, i) => { xs.push(lo + i * w, lo + (i + 1) * w); ys.push(c, c); });
  xs.push(lo + nb * w); ys.push(0);
  const sm = res.summary || {};
  const num = (x) => typeof x === 'number' && Number.isFinite(x);
  const C = { nom: '#1f2a28', mean: '#b84d48', pct: '#7d8784' };
  const vl = [];
  const key = [];
  if (num(sm.flutter_speed_nominal)) { vl.push({ x: sm.flutter_speed_nominal, color: C.nom, dash: 'none', fit: true }); key.push([C.nom, false, `nominal structure ${fmt(sm.flutter_speed_nominal, 4)} m/s`]); }
  if (num(sm.flutter_speed_mean)) { vl.push({ x: sm.flutter_speed_mean, color: C.mean, fit: true }); key.push([C.mean, true, `mean ${fmt(sm.flutter_speed_mean, 4)} m/s`]); }
  if (num(sm.flutter_speed_p05) && num(sm.flutter_speed_p95)) {
    vl.push({ x: sm.flutter_speed_p05, color: C.pct, dash: '2 3', fit: true }, { x: sm.flutter_speed_p95, color: C.pct, dash: '2 3', fit: true });
    key.push([C.pct, true, `5 % and 95 % values ${fmt(sm.flutter_speed_p05, 4)} and ${fmt(sm.flutter_speed_p95, 4)} m/s`]);
  }
  const box = plotBox(body, '');
  const p = newPlot(box, { height: 230, xlabel: 'flutter speed [m/s]', ylabel: 'number of samples', legend: false, padX: false, exportName: 'flutter_speed_histogram' });
  p.setSeries([{ name: 'samples', x: xs, y: ys, color: seriesColor(0) }]).setVLines(vl).render();
  body.append(lineKey(key), el('div.desc.small.cnote', { text: `${v.length} of ${rows.length} samples flutter inside the speed sweep; each bar counts the samples in a ${fmt(w, 3)} m/s wide band.` }));
}
/** Controller synthesis (ase synthesis): the roots at the design speed without and with the controller
 *  (ase_synthesis.txt, poles_open / poles_closed), real part (growth) against imaginary part (frequency). */
async function synthRootsCard(run, main) {
  const d = await getJson(run, 'ase_synthesis.txt');
  const po = Array.isArray(d.poles_open) ? d.poles_open : [], pc = Array.isArray(d.poles_closed) ? d.poles_closed : [];
  if (!po.length && !pc.length) return;
  const V = typeof d.design_velocity === 'number' ? ` at the design speed V = ${fmt(d.design_velocity, 4)} m/s` : '';
  const body = extraCard(main, `Roots of the system${V}`, 'tables', { tables: { file: 'ase_synthesis.txt', table: 1 } }, 'Tables');
  const box = plotBox(body, '');
  const p = newPlot(box, { height: 260, xlabel: 'real part, growth rate [1/s]', ylabel: 'imaginary part [rad/s]', legend: true, padX: true, exportName: 'synthesis_roots' });
  const ser = (rs, name, i) => ({ name, x: rs.map((r) => r.re), y: rs.map((r) => r.im), color: seriesColor(i), points: true, opacity: 0 });
  p.setSeries([ser(po, 'without controller', 0), ser(pc, 'with controller', 1)])
    .setVLines([{ x: 0, color: '#7d8784', fit: true }]).render();
  const nU = (rs) => rs.filter((r) => typeof r.re === 'number' && r.re >= 0).length;
  body.append(el('div.desc.small.cnote', { text: `Each dot is one root. Right of the dashed line (real part ≥ 0) a root grows: unstable. Unstable roots: ${nU(po)} without, ${nU(pc)} with the controller. Height = oscillation frequency (rad/s).` }));
}

/** Task and method of a run; "flutter all" names only the methods that ran (methods list, or the
 *  flutter_<method>.txt files when results.txt has no methods line), not the three of the default. */
function runTask(run, res) {
  const tk = taskOf({ model: res.model, mode: res.mode });
  // a sharp-edged gust runs through the discrete-gust method: name the shape that was flown (B43)
  if (res.model === 'gust' && String((res.summary || {}).gust_shape || '').toLowerCase() === 'sharp') return { ...tk, method: 'Sharp-edged gust' };
  let meths = String(Array.isArray(res.methods) ? res.methods.join(',') : res.methods || '').split(/[\s,]+/).filter(Boolean);
  if (!meths.length) meths = ['pk', 'k', 'p', 'g'].filter((m) => (run.files || []).includes(`flutter_${m}.txt`));
  if (res.model !== 'flutter' || res.mode !== 'all' || !meths.length) return tk;
  const nm = (m) => (/^(pk|k)$/i.test(m) ? m.toUpperCase() : m.toLowerCase());
  return { ...tk, method: `${meths.map(nm).join(', ').replace(/, ([^,]*)$/, ' and $1')} compared` };
}

// the structure source in the words of the Structure step's picker (E2), not the config value
const STRUCT_WORDS = {
  goland: 'Goland wing (built-in)', goland_ctrl: 'Goland wing with aileron (built-in)', agard445: 'AGARD 445.6 wing (built-in)',
  demo_aircraft: 'Demo aircraft (built-in)', plate: 'Parametric plate', nastran: 'Nastran', ansys: 'ANSYS modal listing',
  openradioss: 'OpenRadioss deck', openradioss_eig: 'OpenRadioss /EIG modes', calculix: 'CalculiX', legacy: 'Legacy FLAAP Fortran deck',
  unv: 'Universal file', nastran_pch: 'Nastran punch', nastran_op2: 'Nastran OP2', abaqus: 'Abaqus', modal_txt: 'FLAAP modal text', zaero_fre: 'ZAERO modes',
  geometry: 'STEP / IGES geometry, meshed here', stl: 'STL surface, meshed here', gmsh: 'Gmsh mesh / geometry',
  section: 'Typical section (plunge, pitch, flap)', goland_flap: 'Goland wing with a trailing-edge flap' };
/** Side panel, first: the facts of the case (task and method, flight condition, structure, mesh). */
async function caseFacts(run, res, ctrls) {
  const cfg = run.files.includes('config_resolved.txt') ? await api.text(fpath(run, 'config_resolved.txt')).catch(() => '') : '';
  const get = (k) => { const m = cfg.match(new RegExp(`^\\s*${k}\\s*=?\\s+([^#%\\r\\n]+)`, 'm')); return m ? m[1].trim().replace(/^"|"$/g, '') : ''; };
  const sm = res.summary || {};
  const tk = runTask(run, res);
  const rows = [['task', tk.title], ...(tk.method ? [['method', tk.method]] : [])];
  // a parameter study: the varied settings with their values, in place of the one value in the case file
  const varied = sm.study && Array.isArray(sm.study.settings) ? sm.study.settings : [];
  const VARIED_ROW = { velocity: ['speed'], velocities: ['speeds'], mach: ['Mach'], altitude: ['altitude', 'density'], alphas: ['α sweep'], nmodes: ['modes'], structure: ['structure'], structure_file: ['structure'] };
  // a start, stop, count key ("0, 110, 56") reads "0 to 110 m/s, 56 points"; a plain list gives its ends and its length
  const range = (val, unit, list = false) => {
    const p = String(val || '').split(/[\s,;]+/).filter(Boolean);
    const u = unit ? ` ${unit}` : '';
    if (!list && p.length === 3 && /^\d+$/.test(p[2]) && p[0] !== p[1]) return `${p[0]} to ${p[1]}${u}, ${p[2]} points`;
    if (p.length > 4) return `${p.length} values, ${p[0]} to ${p[p.length - 1]}${u}`;
    return p.length ? `${p.join(', ')}${u}` : '';
  };
  const tidy = (s) => (/^-?[\d.]+(e[-+]?\d+)?$/i.test(s) && String(s).replace(/^-?[0.]*|\.|e.*$/gi, '').length > 5 ? fmt(Number(s), 5) : s);      // 306.27801 -> 306.28
  const SWEEPS = [['velocities', 'speeds', 'm/s'], ['altitudes', 'altitudes', 'm'], ['alphas', 'α sweep', 'deg'],
    ['gust_gradients', 'gust gradients H', 'm'], ['rpm_range', 'rotor speeds', 'rpm'], ['mach_list', 'Mach numbers', '', true],
    ['k_list', 'reduced frequencies k', '', true]];
  // config_resolved.txt carries every default: a sweep is a fact of this run only when its route reads it (a steady
  // TSD run has a default speed sweep it never used)
  // whirl with rpm_range: a rotor-speed sweep at the one velocity (the default speed sweep is not read)
  const rpmSweep = res.model === 'whirl' && !!get('rpm_range');
  const vacuo = /^(true|1|yes|on)$/i.test(get('in_vacuo'));
  const READS = { velocities: () => !rpmSweep && (isFlutterRun(res.model, res.mode) || ['ase', 'freeplay', 'whirl'].includes(res.model)),
    alphas: () => (['aero', 'tsd'].includes(res.model) && !['gaf', 'flutter'].includes(res.mode)) || (res.model === 'uvlm' && res.mode === 'steady'), gust_gradients: () => ['gust', 'ase'].includes(res.model) };
  // the gradients the gust run really ran (gust_gradients_run, after the refinement near the critical one) win over
  // the config's list; an empty config field still shows what it meant
  const gRun = String(sm.gust_gradients_run ?? '').split(/[\s,;]+/).filter(Boolean).map(Number).filter(Number.isFinite);
  for (const [k, lab, u, list] of SWEEPS) {
    if (k === 'gust_gradients' && gRun.length && READS[k]()) {
      const gs = String(sm.gust_gradients_sweep ?? '').split(/[\s,;]+/).filter(Boolean).length;
      if (gRun.length === 1) { rows.push(['gust gradient H', `${fmt(gRun[0], 4)} m`]); continue; }
      rows.push([lab, `${gRun.length} values run, ${fmt(gRun[0], 4)} to ${fmt(gRun[gRun.length - 1], 4)} m${gs && gs < gRun.length ? ` (${gs} swept + ${gRun.length - gs} refined near the critical H)` : ''}`]);
      continue;
    }
    // closed-loop loads are computed at one speed; the sweep only looks for the instability speeds
    const vOne = k === 'velocities' && res.model === 'ase' ? [getPath(sm, 'force.V'), getPath(sm, 'turbulence_level.V'), getPath(sm, 'turbulence.V'), getPath(sm, 'response.V'), getPath(sm, 'gla.V')].find((v) => typeof v === 'number') : undefined;
    if (vOne !== undefined) rows.push(['speed', `${fmt(vOne, 4)} m/s`]);
    if (vOne !== undefined && sm.V_f_open === undefined && sm.V_f_closed === undefined) continue;
    const x = get(k); if (x && (!READS[k] || READS[k]())) rows.push([vOne !== undefined ? 'stability sweep' : lab, range(x, u, list)]);
  }
  const ssV = [].concat(getPath(sm, 'statespace.velocities') ?? []);              // state-space export: its own speeds
  if (ssV.length > 1) rows.push(['speeds', `${ssV.map((x) => fmt(Number(x), 4)).join(', ')} m/s`]);
  const v1 = ssV.length > 1 ? '' : get('velocity');
  if (v1 && !rows.some(([k]) => k === 'speed') && !(get('velocities') && READS.velocities())) rows.push(['speed', `${tidy(v1)} m/s`]);
  if (res.model === 'ase' && res.mode === 'synthesis' && v1 && rows.some(([k]) => k === 'speeds')) rows.push(['design speed', `${tidy(v1)} m/s`]);
  if (res.model === 'trim' && ['control', 'derivatives'].includes(res.mode) && get('velocities')) rows.push(['speed sweep', range(get('velocities'), 'm/s')]);
  const fromDeck = /^(FLUTTER \d+ of [^:]+):/.exec(String(sm.deck_flight_points ?? ''));      // aero_deck_flutter
  if (fromDeck) rows.push(['flight points', fromDeck[1]]);
  // aero_deck_ase / aero_deck_gloads: the ZAERO card the flight point, the control system or the gust came from
  if (typeof sm.deck_card === 'string' && sm.deck_card) rows.push([res.model === 'ase' ? 'conditions and control system' : 'conditions and gust', `from ${sm.deck_card}${[true, 'true'].includes(sm.deck_card_law_dropped) ? ' (control law of the config instead of the deck’s)' : ''}`]);
  const prs = isFlutterRun(res.model, res.mode) && get('sweep') === 'pairs' ? get('sweep_pairs').split(/[\s,;]+/).filter(Boolean).map(Number) : [];
  if (!fromDeck && prs.length >= 4) {
    const span = (a, u) => { const lo = Math.min(...a), hi = Math.max(...a); return lo === hi ? `${fmt(lo, 4)} ${u}` : `${fmt(lo, 4)} to ${fmt(hi, 4)} ${u}`; };
    const V = prs.filter((_, i) => i % 2 === 0), X = prs.filter((_, i) => i % 2 === 1);
    rows.push(['flight points', `${X.length} pairs: ${span(V, 'm/s')}, ${get('pair_type') === 'altitude' ? span(X, 'm') : span(X, 'kg/m³')}`]);
  }
  const rho = get('density'), alt = get('altitude');
  if (vacuo) rows.push(['air', 'none (in vacuo)']);
  else if (get('mach_list') && get('mach_densities')) {                              // one density per Mach number
    const d = get('mach_densities').replace(/[[\]]/g, '').split(/[\s,;]+/).filter(Boolean).map(Number).filter(Number.isFinite);
    rows.push(['density', d.length > 4 ? `one per Mach number, ${fmt(Math.min(...d), 4)} to ${fmt(Math.max(...d), 4)} kg/m³` : `${d.map((x) => fmt(x, 4)).join(', ')} kg/m³ (one per Mach number)`]);
  } else if (rho) rows.push(['density', `${tidy(rho)} kg/m³`]);
  if (alt && !rho && !vacuo) rows.push(['altitude', `${alt} m`]);
  if (get('atmosphere_file') && !vacuo) rows.push(['air', `table ${String(get('atmosphere_file')).split(/[\\/]/).pop()}`]);
  const mach = get('mach');
  // a modal run reads no Mach: a "Mach 0" fact would look like a setting it used
  // B31: one speed at an altitude of the standard atmosphere has a flight Mach; a different aerodynamic Mach is said beside it
  const mFl = (() => {
    const v = Number(v1), h = Number(alt);
    if (!rows.some(([k]) => k === 'speed') || !alt || rho || get('atmosphere_file') || !Number.isFinite(v) || !Number.isFinite(h)) return null;
    const T = h < 11000 ? 288.15 - 0.0065 * h : 216.65;
    return v / Math.sqrt(1.4 * 287.05 * T);
  })();
  // Mach 0 below flight Mach 0.3 is the usual incompressible choice, not a mismatch
  const mDiff = mFl !== null && mach && Math.abs(Number(mach) - mFl) > 0.01 + 0.05 * mFl && !(Number(mach) === 0 && mFl < 0.3);
  if (mach && run.model !== 'modal' && !get('mach_list')) rows.push(['Mach', (Number(mach) === 0 ? '0 (incompressible aerodynamics)' : mach)
    + (mDiff ? `${Number(mach) === 0 ? ';' : ' ·'} flight Mach ${fmt(mFl, 2)} at this speed and altitude` : '')]);
  // aerodynamics corrected to a target loading: every number of the run rests on it
  const aic = getPath(sm, 'aic_correction.set1');
  if (aic && aic.method) {
    const how = { pressure: 'pressures scaled', downwash: 'downwash scaled', additive: 'steady increment added' }[aic.method] || aic.method;
    const mot = get('aic_correction_motion');            // only a pitch loading has a lift slope per radian
    const cl = (!mot || mot === 'pitch') && typeof aic.CLalpha_dlm === 'number' && typeof aic.CLalpha_corrected === 'number' ? `, lift slope ${fmt(aic.CLalpha_dlm, 4)} → ${fmt(aic.CLalpha_corrected, 4)} per rad` : '';
    rows.push(['AIC correction', `${how} per ${aic.level === 'box' ? 'panel' : 'strip'} to ${aic.source === 'tsd' ? 'the transonic (TSD) solution' : 'the target file'}${cl}${mot && mot !== 'pitch' ? ` (motion: ${/^\d+$/.test(mot) ? `mode ${mot}` : mot})` : ''}`]);
  }
  // the conditions the solver wrote back (Q83: inputs here, not as result tiles): the speed of a one-speed run, the
  // density from the altitude, the dynamic pressure, the time grid, the freeplay gap, the actuator, the CG
  const has = (lab) => rows.some(([k]) => k === lab);
  const num = (x) => typeof x === 'number' && Number.isFinite(x);
  const vS = [sm.velocity, getPath(sm, 'lco.V'), getPath(sm, 'margins.V')].find(num);
  if (!has('speed') && !has('speeds') && num(vS)) rows.push(['speed', `${fmt(vS, 4)} m/s`]);
  else if (has('speeds') && [getPath(sm, 'margins.V'), getPath(sm, 'mimo_margins.V')].some(num)) rows.push(['loop margins at', `${fmt([getPath(sm, 'margins.V'), getPath(sm, 'mimo_margins.V')].find(num), 4)} m/s`]);
  if (!has('density') && num(sm.density) && !get('altitudes') && !['altitude', 'pairs'].includes(sm.sweep)) rows.push(['density', `${fmt(sm.density, 4)} kg/m³`]);
  if (!has('density') && num(sm.rho)) rows.push(['density', `${fmt(sm.rho, 4)} kg/m³`]);
  const qd = num(sm.dynamic_pressure) ? sm.dynamic_pressure : res.model === 'trim' && num(sm.q) ? sm.q : null;
  if (qd !== null) rows.push(['dynamic pressure', `${fmt(qd, 4)} Pa`]);
  if (num(sm.t_end)) rows.push(['duration', `${fmt(sm.t_end, 4)} s`]);
  const nst = [sm.steps, sm.nsteps].find(num);
  if (num(sm.dt)) rows.push(['time step', `${fmt(sm.dt, 3)} s${num(nst) ? `, ${nst} steps` : ''}`]);
  if (num(sm.delta0_deg)) rows.push(['freeplay gap δ0', `±${fmt(sm.delta0_deg, 4)} deg`]);
  if (num(sm.actuator_hz)) rows.push(['actuator bandwidth', `${fmt(sm.actuator_hz, 4)} Hz`]);
  // ASE: the control law in words (control_law), whether any gain is non-zero (control_law_active), the solver's note behind it
  if (typeof sm.control_law === 'string' && sm.control_law) {
    const off = sm.control_law_active === false || sm.control_law_active === 'false';
    rows.push(['control law', `${sm.control_law.replace(/^control law: /, '').replace(/\[('[^\]]*')\]/g, (_, a) => a.replace(/'/g, '')).replace(/\[\[([^\]]*)\]\]/g, '[$1]')}${off && !/every gain/.test(sm.control_law) ? ' (every gain 0: closed loop = open loop)' : ''}`,
      typeof sm.control_law_note === 'string' ? sm.control_law_note : '']);
  }
  if (num(sm.x_cg)) rows.push(['centre of gravity x', `${fmt(sm.x_cg, 4)} m`]);
  const st = get('structure'), sf = get('structure_file');
  if (st && structNotRead(get)) rows.push(['structure', 'none (rigid surfaces)']);
  else if (st) rows.push(['structure', `${STRUCT_WORDS[st] || st}${sf ? ` · ${baseName(sf)}` : ''}`]);
  const nm = get('nmodes');
  // nmodes counts the elastic modes; a free-free model adds its rigid-body modes (C11: "modes 4" beside 10 branches)
  const fqC = Array.isArray(sm.frequencies_hz) ? sm.frequencies_hz : [];
  const rigC = typeof sm.n_rigid_modes === 'number' ? sm.n_rigid_modes
    : fqC.length > Number(nm) ? Math.min(fqC.length - Number(nm), fqC.filter((f) => typeof f === 'number' && Math.abs(f) < 1e-3).length) : 0;
  if (nm && !structNotRead(get)) rows.push(['modes', rigC > 0 ? `${nm} elastic + ${rigC} rigid-body` : nm]);
  // stored aerodynamics (gaf_file / qhh import): the run read its GAFs from that file instead of computing them (B78)
  if (typeof sm.gaf_source === 'string' && sm.gaf_source) rows.push(['GAFs', `read from ${baseName(sm.gaf_source)} (not computed in this run); a table saved by FLAAP carries mode-shape and mesh hashes, and a run whose hashes differ is refused, so these matched`, String(sm.gaf_source)]);
  if (typeof sm.gaf_replaced === 'string' && sm.gaf_replaced) rows.push(['own matrices', `${sm.gaf_replaced}${typeof sm.gaf_replaced_change === 'number' ? ` · largest change ${(100 * sm.gaf_replaced_change).toPrecision(3)} %` : ''}`,
    'gaf_replace_file: your own aerodynamic matrices in place of the computed ones. QHH modes, QHC control surfaces, QHG gust']);
  const corr = [].concat(sm.tsd_increment ?? []).join(', ');
  if (corr) {
    const parts = corr.split(',').map((p) => { const [n, prof] = p.split(':').map((x) => x.trim()); return prof ? `${n} (${prof})` : n; });
    rows.push(['transonic correction', `TSD on ${parts.join(', ')}${sm.tsd_interaction_delta ? ', coupled with the other surfaces and bodies' : ', added to the linear pressures of that surface only'}`,
      'tsd_increment: transonic (TSD) minus flat-wing pressures, on top of the linear panel method']);
  }
  if (typeof sm.n_boxes === 'number') rows.push(['aero mesh', `${sm.n_boxes} panels`]);
  if (varied.length) {
    const names = varied.map((s) => String(s.key).split(':')[0]);
    const gone = new Set(names.flatMap((k) => VARIED_ROW[k] || [k]));
    const text = await getJson(run, 'study.txt').then((d) => varied.map((s) => [s.label, studyValues(d.runs || [], s)]), () => []);
    rows.splice(0, rows.length, ...rows.slice(0, 2), ...text, ...rows.slice(2).filter(([k]) => !gone.has(k) && k !== 'aero mesh'));
  }
  if (res.model === 'trim' && res.mode === 'survey' && run.files.includes('survey_cases.txt')) {      // many flight cases, not one
    const cs = await getJson(run, 'survey_cases.txt').then((d) => (Array.isArray(d.cases) ? d.cases : []), () => []);
    const span = (k, u) => {
      const x = [...new Set(cs.map((r) => r[k]).filter(num))].sort((a, b) => a - b);
      return !x.length ? '' : (x.length <= 4 ? x.map((a) => fmt(a, 4)).join(', ') : `${fmt(x[0], 4)} to ${fmt(x[x.length - 1], 4)}`) + (u ? ` ${u}` : '');
    };
    const own = [['flight cases', String(cs.length)], ['altitude', span('altitude_m', 'm')], ['Mach', span('mach', '')], ['load factor', span('nz', 'g')]];
    if (cs.length) rows.splice(0, rows.length, ...rows.slice(0, 2), ...own, ...rows.slice(2).filter(([k]) => !['altitude', 'Mach', 'speed', 'density', 'dynamic pressure'].includes(k)));
  }
  const keep = rows.filter(([, v]) => v);
  if (!keep.length) return;
  if (ctrls.isConnected) $('#ctrlTitle').textContent = 'Case';         // the panel's own heading: one title, not "Summary" over "Case" (C5)
  ctrls.append(el('table.kv.rfacts', {},keep.map(([k, v, ti]) => el('tr', {}, el('td', { text: k }), el('td', ti ? { text: v, title: ti } : { text: v })))));
}

/** Side panel: the files the run wrote (one row per file), each opening its view, or the raw file. */
function renderArtifacts(run, arts, ctrls, open = false) {
  // one row per file: a file written twice (cp.txt of a trim run) keeps its first place and its last title
  const byFile = new Map();
  for (const a of arts) if (a && a.file) byFile.set(a.file, { ...(byFile.get(a.file) || {}), ...a });
  const list = [...byFile.values()];
  if (!list.length) { ctrls.append(el('div.desc', { text: 'The run wrote no result files.' })); return; }
  const t = el('table.grid.rart');
  // Q8 / Q27: one count of the run's files (the Files tab's); this list holds the result files of them
  const nAll = textFiles(run).length + (run.figures || []).length + (run.other_files || []).length;
  ctrls.append(el('details.rfiles', { open }, el('summary', { text: nAll > list.length ? `Result files (${list.length} of ${nAll} files)` : `Files written by the run (${list.length})` }), t));
  t.append(el('tr', {}, el('th', { text: 'file' }), el('th', { text: 'opens in' })));
  // a folder of many raw files (export/ of a VTK / Nastran export) is one folded row, not a hundred links
  const dirOf = (f) => (f.includes('/') ? f.slice(0, f.lastIndexOf('/') + 1) : '');
  const count = new Map();
  for (const a of list) count.set(dirOf(a.file), (count.get(dirOf(a.file)) || 0) + 1);
  const folded = new Set([...count].filter(([d, n]) => d && d !== 'figures/' && n > 6).map(([d]) => d));
  const foldRows = new Map();
  for (const a of list) {
    const d = dirOf(a.file);
    if (folded.has(d)) {
      if (!foldRows.has(d)) {
        const inner = el('div.rfold');
        foldRows.set(d, inner);
        t.append(el('tr', {}, el('td', { colSpan: 2 }, el('details', {}, el('summary', { text: `${d} · ${count.get(d)} files (raw)` }), inner))));
      }
      foldRows.get(d).append(el('a', { href: fileUrl(fpath(run, a.file)), target: '_blank', rel: 'noopener', text: a.file.slice(d.length), title: a.title || a.file }));
      continue;
    }
    let view = KIND_VIEW[a.kind];
    if ((!view || !VIEWS.find((v) => v.id === view && v.has(run))) && /\.txt$/i.test(a.file) && run.files.includes(a.file)) view = 'tables';
    // Q48: a text deck the run wrote (ccx *CLOAD, Nastran FORCE cards) opens in the Files viewer, not as a raw download
    else if (!view && VIEW_TEXT.test(a.file) && (run.other_files || []).some((o) => o.file === a.file)) view = 'files';
    const okView = view && VIEWS.find((v) => v.id === view && v.has(run));
    const open = () => {
      if (a.kind === 'figure') showLightbox(fpath(run, a.file), a.title);
      else if (view === 'tables') showView('tables', { tables: { file: a.file, table: 0 } });
      else showView(view, a.kind === 'flutter' ? { flutter: a.file } : a.kind === 'timehist' ? { time: a.file } : a.kind === 'curves' ? { curves: a.file } : VIEW_TEXT.test(a.file) ? { file: a.file } : {});
    };
    t.append(el('tr' + (okView ? '.click' : ''), { title: a.title || a.file, onclick: okView ? open : null },
      el('td', {}, okView ? a.file : el('a', { href: fileUrl(fpath(run, a.file)), target: '_blank', rel: 'noopener', text: a.file })),
      el('td.dim', { text: okView ? (a.kind === 'figure' ? 'figure' : (VIEWS.find((v) => v.id === view) || {}).label) : 'raw file' })));
  }
}

// ---------------------------------------------------------------- generic tables (any `table ... end` block)
const NO_TABLES = /^(log|config_resolved)\.txt$/i;
const tableFiles = (run) => run.files.filter((f) => /\.txt$/i.test(f) && !NO_TABLES.test(f));
/** Files no dedicated view reads (derivatives.txt, trim.txt, new tables) first, then the rest. */
function tableFileOrder(run) {
  const dedicated = /^(modes|aero_mesh|cp|tsd_steady|vlm_steady)\.txt$|^(flutter|timehist|curves|spanload)_.*\.txt$/i;
  const fs = tableFiles(run);
  const curves = /^(flutter|timehist|curves|spanload)_.*\.txt$|^(tsd_steady|vlm_steady)\.txt$/i;   // results before the mesh / mode tables
  return [...fs.filter((f) => !dedicated.test(f) && f !== 'results.txt'), ...fs.filter((f) => f === 'results.txt'),
    ...fs.filter((f) => curves.test(f)), ...fs.filter((f) => dedicated.test(f) && !curves.test(f))];
}

/** The table a task is read from: flutter crossings, modal frequencies, derivatives, trim result values. */
function mainTable(run) {
  const ff = flutterFiles(run);
  if (ff.length) return { file: ff[0], table: 'crossings' };
  if (run.files.includes('derivatives.txt')) return { file: 'derivatives.txt', table: 'derivatives' };
  if (run.model === 'modal' && run.files.includes('gvt.txt')) return { file: 'gvt.txt', table: 'pairs' };
  if (run.model === 'modal' && run.files.includes('modes.txt')) return { file: 'modes.txt', table: 'modes' };
  const span = run.files.find((f) => /^curves_aero_spanload\.txt$/i.test(f));
  if (run.model === 'aero' && span) return { file: span, table: 'curves' };     // the load case's numbers are the tiles
  // a control-effectiveness / divergence sweep: its numbers over speed, not the geometry rows that open results.txt
  const sweep = run.files.find((f) => /^curves_(control_effectiveness|divergence)\.txt$/i.test(f));
  if (run.model === 'trim' && sweep) return { file: sweep, table: 'curves' };
  const tsl = run.files.find((f) => /^spanload_.*\.txt$/i.test(f));
  if (run.model === 'trim' && tsl) return { file: tsl, table: 'envelope' };   // a trimmed state: its loads along the span
  if (run.model === 'trim' || run.model === 'aero') return { file: 'results.txt', table: 'result values' };
  // maneuver / gust / transient: the load envelope over the span (the stations table only defines the stations)
  const sl = run.files.find((f) => /^spanload_.*\.txt$/i.test(f));
  if (sl) return { file: sl, table: 'envelope' };
  return null;
}
/** Q11 / Q15: plain names of a file's tables, branches by the names of the flutter legend (the file's own table
 *  name stays in the tooltip of the heading). */
const tableTitle = (n0, fnames = []) => {
  const n = String(n0);
  let m;
  if (n === 'points') return 'critical points';
  if (n === 'crossings') return 'damping crossings';
  if (n === 'artifacts') return 'files written by the run';
  if (n === 'pairs') return 'measured and computed modes';
  if (n === 'mac') return 'MAC (rows: measured modes, columns: computed modes)';
  if (n === 'auto_mac') return 'MAC of the measured modes with each other';
  if (n === 'parameters') return 'fitted parameters';
  if (n === 'sensitivity') return 'sensitivity (rows: modes, columns: parameters; relative frequency change per relative parameter change)';
  if (n === 'samples') return 'random samples (one row per varied structure)';
  if (n === 'gain') return 'controller gains (command = −K × state)';
  if (n === 'poles_open') return 'roots without the controller (open loop)';
  if (n === 'poles_closed') return 'roots with the controller (closed loop)';
  if ((m = n.match(/^branch\.(\d+)$/))) return fnames[m[1] - 1] ? `${fnames[m[1] - 1]} (branch ${m[1]})` : `branch ${m[1]}`;
  if ((m = n.match(/^point_mode\.(\d+)$/))) return `mode participation at critical point ${m[1]}`;
  if ((m = n.match(/^summary\.flutter_(\w+?)_crossings$/))) return `damping crossings · ${methodLabel(m[1])}`;
  if ((m = n.match(/^summary\.(.+)$/))) return titleOf(m[1]);
  return n.replace(/_/g, ' ');
};
/** True when every word of `a` is also in `b` (a table comment that says nothing more than its heading). */
const sameWords = (a, b) => { const w = (t) => String(t).toLowerCase().match(/[\p{L}\p{N}.]+/gu) || [];
  const bw = new Set(w(b)); return w(a).every((x) => bw.has(x)); };
const rowsWord = (n) => `${n} row${n === 1 ? '' : 's'}`;
async function renderTables(run, main, ctrls) {
  const files = tableFileOrder(run);
  const st = R.sub.tables || (R.sub.tables = { file: null, table: null });
  if (!files.includes(st.file)) {
    const mt = mainTable(run);
    if (mt && files.includes(mt.file)) { st.file = mt.file; st.table = null; st.want = mt.table; st.auto = false; }
    else { st.file = files[0]; st.table = null; st.auto = true; }
  }
  const body = el('div.rtables');
  const side = el('div');
  main.append(body);
  const fileSel = selectEl(files.map((f) => [f, f]), st.file, (v) => { st.file = v; st.auto = false; st.table = null; st.x = null; st.ys = null; st.split = undefined; st.plot = undefined; load(); });
  ctrls.append(ctrlRow('file', fileSel), side);
  let plots = [];
  const load = async () => {
    plots.forEach((p) => p.destroy()); plots = [];
    clear(body); clear(side);
    loading(body, st.file);
    let text;
    try { text = await api.text(fpath(run, st.file)); } catch (e) { clear(body); body.append(el('div.card', { text: e.message })); return; }
    // units the file states (units.Fz N, ...) for the column labels and to keep N and N·m off one axis (C11)
    const fj = /\.txt$/.test(st.file) ? await getJson(run, st.file).catch(() => null) : null;
    const fUnits = (fj && typeof fj.units === 'object' && fj.units) || (fj && fj.meta && typeof fj.meta.units === 'object' && fj.meta.units) || {};
    let tabs = parseTables(text).filter((tb) => tb.columns.length);
    // the file list (artifacts) last; results.txt also as one table of its result values
    // (after the record tables of the file: a trim / aero run asks for it by name, see mainTable)
    let rv = [];
    if (st.file === 'results.txt') {
      const r = await getJson(run, 'results.txt').catch(() => null);
      // the task's own values first; the model facts every run repeats (planform geometry, frequencies, box count) after them
      const common = (k) => /^(geometry\.|frequencies_hz$|n_boxes$|n_modes$)/.test(k);
      const all = r ? flatRows(r.summary || {}, new Set()) : [];
      const vals = [...all.filter(([k]) => !common(k)), ...all.filter(([k]) => common(k))];
      if (vals.length) rv = [{ name: 'result values', type: '', comment: '', columns: ['quantity', 'value'], rows: vals.map(([k, v]) => [k, valText(v, 7)]) }];
    }
    tabs = [...tabs.filter((tb) => !/^artifacts$/i.test(tb.name)), ...rv, ...tabs.filter((tb) => /^artifacts$/i.test(tb.name))];
    clear(body);
    // first look: a table with data rows, not the file list (artifacts) or a one-row record; a first file that holds
    // only the file list (or no table) gives way to the next file
    if (st.auto) {
      st.firstFile = st.firstFile || st.file;
      if (!tabs.some((tb) => !/^(artifacts|result values)$/i.test(tb.name) && tb.rows.length >= 2)) {
        // nothing with data rows here: try the next file; when no file has one, come back to the first
        const next = files[files.indexOf(st.file) + 1];
        if (next) { st.file = next; fileSel.value = next; st.table = null; return load(); }
        if (st.file !== st.firstFile) { st.file = st.firstFile; fileSel.value = st.file; st.table = null; st.auto = false; return load(); }
      }
    }
    st.auto = false;
    if (!tabs.length) { body.append(el('div.empty-note', { text: `${st.file} has no tables (key value lines only) — the Files view shows it.` })); return; }
    if (st.table == null && st.want) {
      const i = tabs.findIndex((tb) => tb.name === st.want);
      st.want = null;
      if (i >= 0) st.table = i;
    }
    if (st.table == null) {
      const best = (ok) => tabs.findIndex((tb) => !/^artifacts$/i.test(tb.name) && ok(tb));
      st.table = [best((tb) => tb.rows.length >= 2), best(() => true)].find((i) => i >= 0) ?? 0;
    }
    st.table = Math.min(st.table || 0, tabs.length - 1);
    const fnames = fj && Array.isArray(fj.names) ? fj.names.map(String) : fj && typeof fj.names === 'string' ? fj.names.split(/,\s*/) : [];
    // the row count only helps to tell tables apart: name it for tables off the usual length (the heading shows it anyway)
    const nRows = {};
    tabs.forEach((tb) => { nRows[tb.rows.length] = (nRows[tb.rows.length] || 0) + 1; });
    const usualRows = tabs.length > 1 ? Number(Object.keys(nRows).sort((a, b) => nRows[b] - nRows[a])[0]) : -1;
    side.append(ctrlRow('table', selectEl(tabs.map((tb, i) => [i, tb.rows.length === usualRows ? tableTitle(tb.name, fnames) : `${tableTitle(tb.name, fnames)} · ${rowsWord(tb.rows.length)}`]), st.table,
      (v) => { st.table = Number(v); st.x = null; st.ys = null; st.split = undefined; st.plot = undefined; draw(); })));
    const axes = el('div');
    side.append(axes);
    const draw = () => {
      plots.forEach((p) => p.destroy()); plots = [];
      clear(body); clear(axes);
      const tb = tabs[st.table];
      const cols = tb.columns;
      const colVals = (j) => tb.rows.map((r) => r[j]);
      const numeric = cols.map((_, j) => { const v = colVals(j); return v.every((x) => x === null || typeof x === 'number') && v.filter((x) => typeof x === 'number').length >= 2; });
      // a series key is a text column; a number column with a few words in it ("none" where a margin does not exist) is not
      const textCols = cols.map((_, j) => j).filter((j) => !numeric[j] && !colVals(j).some((x) => typeof x === 'number') && new Set(colVals(j)).size <= 24 && new Set(colVals(j)).size > 1);
      const numIdx = cols.map((_, j) => j).filter((j) => numeric[j]);
      // column names with their units where the meaning is known (flutter tables: V in m/s, g the damping)
      const flt = /^flutter_/.test(st.file);
      const loadsFile = /^(spanload_|loads_|timehist_)/.test(st.file);
      const LOADC = /^(F[xyz]|M[xyz]|Mb|Mt)$/;
      const uTxt = (u) => String(u).replace(/^N m$/, 'N·m').replace(/\^2/g, '²');
      const colUnit = (c) => {
        const k = String(c).trim(), base = k.replace(/_(max|min)$/, '');
        if (typeof fUnits[k] === 'string') return uTxt(fUnits[k]);
        if (typeof fUnits[base] === 'string') return uTxt(fUnits[base]);
        if (loadsFile && LOADC.test(base)) return /^F/.test(base) ? 'N' : 'N·m';
        if (loadsFile && /^(t|t_max|t_min|time)$/.test(k)) return 's';
        if (/^spanload_/.test(st.file) && /^[xyz]$/.test(k)) return 'm';
        if (/^uq_samples/.test(st.file) && /_speed(_eas)?$/.test(k)) return 'm/s';
        if (/^ase_synthesis/.test(st.file) && k === 're') return '1/s';
        if (/^ase_synthesis/.test(st.file) && k === 'im') return 'rad/s';
        return '';
      };
      const colLab = (c) => {
        const k = String(c).trim(); if (flt && k === 'V') return 'V [m/s]'; if (flt && k === 'g') return 'g (damping)';
        const pl = plainCol(k, 0, cols.map((x) => String(x).trim())), u = colUnit(k);
        return u && !/\[/.test(pl) ? `${pl} [${u}]` : pl;
      };
      // Q10: the whole table (every row and column, as in the file) to a spreadsheet
      const saveCsv = () => {
        const q = (v) => { const t = v === null || v === undefined ? '' : String(v); return /[",\n\r]/.test(t) ? `"${t.replace(/"/g, '""')}"` : t; };
        const txt = [cols.map(colLab), ...tb.rows].map((r) => r.map(q).join(',')).join('\n') + '\n';
        const a = el('a', { href: URL.createObjectURL(new Blob([txt], { type: 'text/csv' })),
          download: `${st.file.replace(/\.[^.]+$/, '')}_${String(tb.name).replace(/[^\w.-]+/g, '_')}.csv` });
        document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 4000);
      };
      body.append(el('div.rtable-head', {}, el('h4', { text: tableTitle(tb.name, fnames), title: tb.name }),
        el('span.dim.small', { text: `${st.file} · ${rowsWord(tb.rows.length)} × ${cols.length} columns` }),
        el('button.btn.small', { type: 'button', text: 'CSV', title: 'Save this table (every row and column) as a CSV file', onclick: saveCsv }),
        // the summary tables of results.txt carry the file's generic comment (nested key paths): not shown
        // and a comment that only repeats the heading ("branch 1: mode 1" under "mode 1 (branch 1)") is not either
        tb.comment && !/^summary\./.test(tb.name) && !sameWords(tb.comment, tableTitle(tb.name, fnames)) ? el('div.desc', { text: tb.comment }) : null,
        // ASE synthesis: the state names of the gain table in words
        st.file === 'ase_synthesis.txt' && tb.name === 'gain' ? el('div.desc', { text: 'State names: eta:<mode> = displacement of that structural motion, etad:<mode> = its velocity, lagN:<mode> = aerodynamic lag (memory) state N, act:<surface>.N = actuator state N. A gain of 0 means that state is not used.' }) : null));
      if (numIdx.length >= 2 && tb.rows.length >= 2) {
        // index columns (ids, row / col of a matrix entry, station numbers) are neither the default x nor a default y
        const isIdx = (j) => /^(box|boxes|node|nodes|panel|elem|element|id|index|row|col|column|i|j|n|ik|grid|point|station|sample)(_?id|_?no)?$/i.test(String(cols[j]).trim())
          || isFlag(j);
        // flags (0/1 columns such as k_extrap) and solver bookkeeping (iterations) are never plotted as data by default (B09)
        function isFlag(j) {
          if (/^(k_extrap|extrap\w*|converged|diverged|stable|flag\w*|ok|iter|iters|iterations|n_iter|niter|step|steps)$/i.test(String(cols[j]).trim())) return true;
          const v = colVals(j).filter((x) => typeof x === 'number');
          return v.length >= 2 && v.every((x) => x === 0 || x === 1);
        }
        // an id first column gives way to an ordered quantity column (station -> y of a span-load envelope)
        const ordered = (j) => { const v = colVals(j).filter((x) => typeof x === 'number'); return v.length >= 2 && v.every((x, i) => !i || x > v[i - 1]); };
        if (!numIdx.includes(st.x)) st.x = isIdx(numIdx[0]) ? (numIdx.find((j) => !isIdx(j) && ordered(j)) ?? numIdx[0]) : numIdx[0];
        if (!Array.isArray(st.ys)) {
          const q = numIdx.filter((j) => j !== st.x && !isIdx(j));
          // default curves share one scale: a column 20x larger or smaller than the first (omega next to f, a
          // generalized mass of 1) would flatten the others on the shared axis; it stays one tick away
          const mag = (j) => Math.max(0, ...colVals(j).filter((x) => typeof x === 'number').map(Math.abs));
          const cand = (q.length ? q : numIdx.filter((j) => j !== st.x));
          const m0 = cand.length ? mag(cand[0]) : 0;
          // several default curves only when they are one quantity ("mode 1", "mode 2" ..., or "CL:a", "CL:b"); otherwise
          // the first physical column alone, so g and k never share an axis unasked (B09)
          // (re / im of one complex entry, and f_a, f_b: one name with a one-letter or digit tag, count as one quantity)
          const qty = (j) => { const c = String(cols[j]).trim(); return /^mode \d+$/i.test(c) ? 'mode' : c.includes(':') ? c.split(':')[0]
            : /^(re|im|real|imag)$/i.test(c) ? 'complex' : (c.match(/^(.+)_[a-z0-9]$/i) || [])[1] || null; };
          const q0 = cand.length ? qty(cand[0]) : null;
          st.ys = q0 !== null ? cand.filter((j) => qty(j) === q0).filter((j, i) => !i || !(m0 > 0) || (mag(j) > m0 / 20 && mag(j) < m0 * 20)).slice(0, 4) : cand.slice(0, 1);
          // Monte-Carlo samples: the flutter speed is the quantity of interest, not the first scale factor
          const fsj = st.file === 'uq_samples.txt' ? cand.find((j) => String(cols[j]).trim() === 'flutter_speed') : undefined;
          if (fsj !== undefined) st.ys = [fsj];
        }
        // split rows into series by the text columns (e.g. variable / coefficient of a derivative sweep)
        const combos = (js) => new Set(tb.rows.map((r) => js.map((j) => r[j]).join(' · '))).size;
        // series by the text columns only when each series keeps several rows (a name per row is a label, not a series);
        // one text column is selected by its own index, so the select shows what is applied
        // yes / no columns (stable, converged) are a property of each row, not a series name: never split by default
        if (st.split === undefined) {
          const tc = textCols.filter((j) => !colVals(j).every((x) => x === null || typeof x === 'boolean' || /^(true|false|yes|no)$/i.test(String(x))));
          const c = tc.length ? combos(tc) : 0;
          st.split = c && c <= 16 && 2 * c <= tb.rows.length ? (tc.length > 1 && tc.length === textCols.length ? 'all' : String(tc[0])) : '';
        }
        const splitCols = st.split === 'all' ? textCols : st.split === '' ? [] : [Number(st.split)];
        // plot by default only when it reads as curves: x ordered within each series, at least 2 points per series
        if (st.plot === undefined) {
          const gs = new Map();
          tb.rows.forEach((r) => { const g = splitCols.map((j) => r[j]).join('|'); if (!gs.has(g)) gs.set(g, []); gs.get(g).push(r[st.x]); });
          const mono = (v) => { const f = v.filter((x) => typeof x === 'number'); return f.length >= 2 && (f.every((x, i) => !i || x >= f[i - 1]) || f.every((x, i) => !i || x <= f[i - 1])); };
          // an id column (box, node, panel ...) as x gives a saw-tooth of coordinates, not a curve: table only
          st.idx = isIdx(st.x);
          // long format (ik, row, col, re, im): every x repeats over many rows, so the "curve" is a comb of vertical jumps
          const reps = [...gs.values()].map((v) => v.length / Math.max(1, new Set(v).size));
          st.long = reps.some((r) => r >= 2) ? Math.round(Math.max(...reps)) : 0;
          st.plot = !st.idx && !st.long && [...gs.values()].every(mono);
        }
        const pchk = el('input', { type: 'checkbox', checked: st.plot });
        const lab = colLab;
        pchk.addEventListener('change', () => { st.plot = pchk.checked; draw(); });
        axes.append(el('label.chk', {}, pchk, 'plot the table'));
        axes.append(ctrlRow('x', selectEl(numIdx.map((j) => [j, lab(cols[j])]), st.x, (v) => { st.x = Number(v); st.ys = st.ys.filter((j) => j !== st.x); st.plot = undefined; draw(); })));
        if (textCols.length) {
          axes.append(ctrlRow('series by', selectEl([['', 'none'], ...(textCols.length > 1 ? [['all', textCols.map((j) => colLab(cols[j])).join(' + ')]] : []),
            ...textCols.map((j) => [j, colLab(cols[j])])], st.split, (v) => { st.split = v; st.plot = undefined; draw(); })));
        }
        const yBox = el('div.series-toggles');
        numIdx.filter((j) => j !== st.x).forEach((j) => {
          const c = el('input', { type: 'checkbox', checked: st.ys.includes(j) });
          c.addEventListener('change', () => { st.ys = c.checked ? [...st.ys, j] : st.ys.filter((k) => k !== j); draw(); });
          yBox.append(el('label', { title: cols[j] }, c, lab(cols[j]) + (isFlag(j) && !/1 = yes/.test(lab(cols[j])) ? (/iter|step/i.test(cols[j]) ? ' (solver count)' : ' (flag)') : '')));
        });
        axes.append(el('h4', { text: 'y columns' }), yBox);
        const series = [];
        const groups = new Map();
        tb.rows.forEach((r) => { const g = splitCols.map((j) => r[j]).join(' · '); if (!groups.has(g)) groups.set(g, []); groups.get(g).push(r); });
        const compCol = cols.findIndex((c) => String(c).trim() === 'component');
        const plainY = (j) => plainCol(String(cols[j]).trim(), 0, cols.map((x) => String(x).trim()));
        for (const j of st.ys) {
          for (const [g, rs] of groups) {
            // a value column of a table with one row per load component: N for forces, N·m for moments
            const comp = compCol >= 0 && splitCols.includes(compCol) ? String(rs[0][compCol]) : '';
            const unit = colUnit(cols[j]) || (loadsFile && LOADC.test(comp) && /^(value|max|min|peak|max_both_signs|min_both_signs)$/.test(String(cols[j]).trim()) ? (/^F/.test(comp) ? 'N' : 'N·m') : '');
            series.push({ name: [groups.size > 1 ? g : '', st.ys.length > 1 || groups.size === 1 ? plainY(j) : ''].filter(Boolean).join(' · ') || plainY(j),
              x: rs.map((r) => r[st.x]), y: rs.map((r) => r[j]), color: seriesColor(series.length), points: rs.length <= 40, unit, col: j });
          }
        }
        if (!st.plot) body.append(el('div.desc', { text: st.long ? `Not plotted: each ${colLab(cols[st.x])} value repeats over about ${st.long} rows (one row per entry), so a line through them is not a curve (tick "plot the table" in the side panel to plot it anyway).`
          : st.idx ? `Not plotted: the x column (${colLab(cols[st.x])}) only numbers the rows (pick another x, or tick "plot the table" in the side panel to plot it anyway).`
          : 'Not plotted: the x column is not ordered within the series (tick "plot the table" in the side panel to plot it anyway).' }));
        else if (series.length) {
          // one chart per unit: N and N·m (or any two units) never share a y axis; each axis says what it holds
          const byUnit = new Map();
          for (const sr of series) { if (!byUnit.has(sr.unit)) byUnit.set(sr.unit, []); byUnit.get(sr.unit).push(sr); }
          const UQ = { N: 'force', 'N·m': 'moment', s: 'time', m: 'length' };
          for (const [u, ss] of byUnit) {
            const yc = [...new Set(ss.map((sr) => sr.col))];
            const what = yc.length === 1 ? plainY(yc[0]) : (UQ[u] || 'value');
            const box = plotBox(body, byUnit.size > 1 ? `${UQ[u] ? `${UQ[u][0].toUpperCase()}${UQ[u].slice(1)}s` : 'Values'}${u ? ` [${u}]` : ''}` : '');
            const p = new Plot(box, { height: byUnit.size > 1 ? 240 : 300, xlabel: lab(cols[st.x]), ylabel: withUnit(what, u), padX: false, robust: true, legend: ss.length > 1 });
            p.setSeries(ss).render();
            plots.push(p);
          }
          if (byUnit.size > 1) linkPlots(plots);
        } else body.append(el('div.empty-note', { text: 'Tick a y column to plot it.' }));
      } else axes.append(el('div.desc', { text: tb.rows.length < 2 ? 'One row: table only.' : 'Fewer than two numeric columns: table only.' }));
      // without a plot above it the grid takes the height of the window
      // one row per load component (envelope / peaks of loads_*.txt): the unit of that row's values beside it
      const cC = loadsFile ? cols.findIndex((c) => String(c).trim() === 'component') : -1;
      const withU = cC >= 0 && tb.rows.some((r) => LOADC.test(String(r[cC])));
      const gCols = withU ? [...cols.slice(0, cC + 1).map(colLab), 'unit', ...cols.slice(cC + 1).map(colLab)] : cols.map(colLab);
      const gRows = withU ? tb.rows.map((r) => [...r.slice(0, cC + 1), LOADC.test(String(r[cC])) ? (/^F/.test(String(r[cC])) ? 'N' : 'N·m') : '', ...r.slice(cC + 1)]) : tb.rows;
      body.append(el(plots.length ? 'div.rscroll.tall' : 'div.rscroll.tall.full', {}, gridTable(gCols, gRows, { maxRows: 500 })));
    };
    draw();
  };
  onCleanup(() => plots.forEach((p) => p.destroy()));
  await load();
}

// ---------------------------------------------------------------- modes 3-D
/** The divergence mode of a trim / divergence run (B47): summary.divergence_mode gives its modal weights
 *  ("mode 1": 1, "mode 2": 0.27, ...); index i of the weights for the label of mode i. */
async function divergenceOf(run) {
  if (!run.files.includes('results.txt')) return null;
  const res = await getJson(run, 'results.txt').catch(() => null);
  const sm = res && res.summary;
  const dm = sm && sm.divergence_mode;
  if (!dm || typeof dm !== 'object' || Array.isArray(dm)) return null;
  const ent = Object.entries(dm).filter(([, v]) => typeof v === 'number');
  if (!ent.length) return null;
  const qd = sm.q_divergence, vd = sm.V_divergence;
  const tag = [typeof qd === 'number' ? `q_D ${fmt(qd, 4)} Pa` : '', typeof vd === 'number' ? `V_D ${fmt(vd, 4)} m/s` : ''].filter(Boolean).join(', ');
  return { ent, tag };
}
const divText = (ent) => ent.map(([k, v], i) => `${i ? (v < 0 ? ' − ' : ' + ') : v < 0 ? '−' : ''}${fmt(Math.abs(v), 3)} × ${k}`).join('');
const divIndex = (key, labels, i) => { const m = String(key).match(/^mode\s*(\d+)$/i); if (m) return Number(m[1]) - 1; const j = labels.indexOf(key); return j >= 0 ? j : i; };
/** Q4: the flutter mode of each flutter file: the lowest-speed flutter point that has a mode table (complex modal
 *  amplitudes q, largest = 1), with its speed, frequency and reduced frequency. */
async function flutterModesOf(run) {
  const out = [];
  const files = flutterFiles(run);
  for (const f of files) {
    const d = await getJson(run, f).catch(() => null);
    const pts = (d && d.points) || [];
    const pm = ((d && d.point_modes) || []).filter((m) => (pts[m.point] || m).kind === 'flutter' && Array.isArray(m.re) && Array.isArray(m.im))
      .sort((a, b) => ((pts[a.point] || a).velocity - (pts[b.point] || b).velocity));
    if (!pm.length) continue;
    const m = pm[0], p = pts[m.point] || {};
    const meth = String(d.method_title || d.method || f.replace(/^flutter_|\.txt$/g, ''))
      .replace(/^(pk|k|p|g)(?:-?method\b|$)/i, (_, x) => `${x.length > 1 || x.toLowerCase() === 'k' ? x.toUpperCase() : x.toLowerCase()} method`);
    out.push({ ...m, V: p.velocity ?? m.velocity, f: p.freq_hz ?? m.freq_hz, k: p.k, meth: files.length > 1 ? meth : '' });
  }
  return out;
}
const flutterName = (fm) => `flutter mode${fm.meth ? ` (${fm.meth})` : ''}`;
const flutterTag = (fm) => [typeof fm.V === 'number' ? `V = ${fmt(fm.V, 4)} m/s` : '', typeof fm.f === 'number' ? `f = ${fmt(fm.f, 4)} Hz` : ''].filter(Boolean).join(', ');
/** Leaf-wise over two nested arrays of the same shape. */
const zipLeaves = (a, b, fn) => (Array.isArray(a) ? a.map((x, i) => zipLeaves(x, b[i], fn)) : fn(a, b));
/** A complex shape (re, im parts), scaled to max |re + i im| = 1. */
function cnorm(re, im) {
  let mx = 0; zipLeaves(re, im, (r, i) => { mx = Math.max(mx, Math.hypot(r, i)); return 0; });
  const sc = (a) => (Array.isArray(a) ? a.map(sc) : a / (mx || 1));
  const out = [sc(re), sc(im)];
  out.max = mx;
  return out;
}
/** Largest |value| of a nested array of numbers. */
const maxAbs = (a) => { let mx = 0; const scan = (x) => (Array.isArray(x) ? x.forEach(scan) : (mx = Math.max(mx, Math.abs(Number(x) || 0)))); scan(a); return mx; };
/** Weighted sum of per-mode arrays (any nesting of numbers), scaled to max |value| = 1 when norm is set. */
function combine(arrs, w, norm) {
  const add = (a, b, c) => (Array.isArray(b) ? b.map((x, i) => add(a ? a[i] : undefined, x, c)) : (a || 0) + c * (Number(b) || 0));
  let out;
  arrs.forEach((A, i) => { if (A && w[i]) out = add(out, A, w[i]); });
  if (!out || !norm) return out;
  let mx = 0; const scan = (a) => (Array.isArray(a) ? a.forEach(scan) : (mx = Math.max(mx, Math.abs(a))));
  scan(out);
  const sc = (a) => (Array.isArray(a) ? a.map(sc) : a / (mx || 1));
  return sc(out);
}

async function renderModes(run, main, ctrls, opt = {}) {
  loading(main, 'modes');
  // a copy: the divergence / flutter modes are appended below, the cached file stays as read
  // opt.md: a displacement field in the modes.txt layout (static.txt of modal / static, staticAsModes) drawn the same way
  const md = structuredClone(opt.md || await getJson(run, 'modes.txt'));
  const mesh = !opt.md && run.files.includes('aero_mesh.txt') ? await getJson(run, 'aero_mesh.txt').catch(() => null) : null;
  const div = await divergenceOf(run);
  const flm = await flutterModesOf(run);
  // Q55: a store-release run writes the modes after the (last) release; the with-store frequencies are only in results.txt
  const rel = run.files.includes('results.txt') ? (((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {}).store_release : null;
  clear(main);
  const nm0 = md.freq_hz.length;
  // the shapes are stored at max |u| = 1 each: modal weights act on the physical shapes (shape_scale, aero_scale)
  const sS = (j) => Number((md.shape_scale || [])[j]) || 1, sA = (j) => Number((md.aero_scale || [])[j]) || 1;
  // V47: structure and boxes are one model: both are drawn at their physical size relative to each other (the stored
  // shapes are each at max = 1, shape_scale / aero_scale give their size), so a beam on the elastic axis moves less
  // than the trailing edge in torsion. phys[m] = [structure max, aero max]; null when the run wrote no scales.
  const scaled = (md.shape_scale || []).length >= nm0 && (md.aero_scale || []).length >= nm0 &&
    [...Array(nm0).keys()].every((j) => Number(md.shape_scale[j]) > 0 && Number(md.aero_scale[j]) > 0);
  const phys = [...Array(nm0).keys()].map((j) => (scaled ? [sS(j), sA(j)] : null));
  if (div) {
    const w = new Array(nm0).fill(0);
    div.ent.forEach(([k, v], i) => { const j = divIndex(k, md.labels, i); if (j >= 0 && j < nm0) w[j] = v; });
    const s0 = combine(md.shapes, w.map((x, j) => x * sS(j)), false), h0 = md.aero_h ? combine(md.aero_h, w.map((x, j) => x * sA(j)), false) : null;
    phys.push(scaled && h0 ? [maxAbs(s0), maxAbs(h0)] : null);
    md.shapes = [...md.shapes, combine(md.shapes, w.map((x, j) => x * sS(j)), true)];
    if (md.aero_h) md.aero_h = [...md.aero_h, combine(md.aero_h, w.map((x, j) => x * sA(j)), true)];
    md.labels = [...md.labels, 'divergence mode'];
    md.freq_hz = [...md.freq_hz, null];
    md.gen_mass = [...(md.gen_mass || []), null];
  }
  // Q4: the flutter mode (complex): drawn as Re(q e^(i theta)) over one cycle, so the bending-torsion phase shows
  const cx = {}, fmOf = {};
  for (const fm of flm) {
    const wr = new Array(nm0).fill(0), wi = new Array(nm0).fill(0);
    (fm.names || []).forEach((k, i) => { const j = divIndex(k, md.labels, i); if (j >= 0 && j < nm0) { wr[j] = fm.re[i]; wi[j] = fm.im[i]; } });
    if (!wr.some(Boolean) && !wi.some(Boolean)) continue;
    const zero = (arrs) => zipLeaves(arrs[0], arrs[0], () => 0);
    const pair = (arrs, scl) => cnorm(combine(arrs, wr.map((x, j) => x * scl(j)), false) || zero(arrs), combine(arrs, wi.map((x, j) => x * scl(j)), false) || zero(arrs));
    const i = md.labels.length;
    cx[i] = { s: pair(md.shapes.slice(0, nm0), sS), h: md.aero_h ? pair(md.aero_h.slice(0, nm0), sA) : null };
    phys.push(scaled && cx[i].h ? [cx[i].s.max, cx[i].h.max] : null);
    fmOf[i] = fm;
    md.shapes = [...md.shapes, cx[i].s[0]];
    if (md.aero_h) md.aero_h = [...md.aero_h, cx[i].h[0]];
    md.labels = [...md.labels, flutterName(fm)];
    md.freq_hz = [...md.freq_hz, typeof fm.f === 'number' ? fm.f : null];
    md.gen_mass = [...(md.gen_mass || []), null];
  }
  const nm = md.freq_hz.length;
  const sym0 = mesh ? String(mesh.symmetry || 'none') : 'none';
  const firstFl = Object.keys(cx).map(Number)[0];
  // a free-free model: open on the first elastic mode, not a 0 Hz rigid-body one (those stay in the picker)
  const sKey = opt.md ? 'static' : 'modes';
  const st = R.sub[sKey] || (R.sub[sKey] = { mode: opt.md ? 0 : div && run.model === 'trim' ? nm0 : run.model === 'flutter' && firstFl !== undefined ? firstFl : firstElasticMode(md.freq_hz.slice(0, nm0), md.labels), amp: 0.12, play: !opt.md, aero: true, struct: true, undeformed: true,
    mirror: !/^none$/i.test(sym0), color: 'disp', persp: false });
  if (st.mode >= nm) st.mode = 0;
  const hasAero = !!(mesh && md.aero_h);
  const sym = mesh ? String(mesh.symmetry || 'none') : 'none';
  const wrap = el('div.fill');
  const vbox = el('div.grow');
  wrap.append(vbox);
  main.append(wrap);
  const v3 = new View3D(vbox, { export: true, wheelGate: true,
    perspective: st.persp,
    onHover: (f) => f.data || '',
  });
  onCleanup(() => v3.destroy());
  const cb = colorbar();
  vbox.append(cb.el);
  // the colour bar names what carries the colour: the aero boxes (|w|) or, without them, the structure (|u|, V17)
  function syncCb() {
    const onAero = st.aero && hasAero;
    cb.set(0, 1, onAero ? '|w| / max (aero panels)' : '|u| / max (structure)', 'seq', (x) => x.toFixed(1));
    cb.el.hidden = st.color !== 'disp' || (!onAero && !st.struct);
  }

  // reference length for amplitude
  const all = [...md.nodes];
  if (hasAero) for (const c of mesh.corners) all.push(...c);
  let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const p of all) for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], p[k]); hi[k] = Math.max(hi[k], p[k]); }
  const L = Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) || 1;
  const nodesOnly = !md.quads && !md.tris && !md.edges;

  const mix = (pr, th) => zipLeaves(pr[0], pr[1], (r, i) => r * Math.cos(th) - i * Math.sin(th));
  const build = (phase, th) => {
    const faces = [], lines = [], points = [];
    const m = st.mode, c = cx[m], a0 = st.amp * L * (c ? 1 : phase);
    // V47: the larger of the drawn parts gets the amplitude, the other its physical share of it
    const ph = phys[m], both = ph && st.aero && hasAero && st.struct, ref = both ? Math.max(ph[0], ph[1]) : 0;
    const a = both && ref > 0 ? a0 * ph[1] / ref : a0, aS = both && ref > 0 ? a0 * ph[0] / ref : a0;
    const Hm = st.aero && hasAero ? (c && c.h ? mix(c.h, th || 0) : md.aero_h[m]) : null;
    const Um = st.struct ? (c ? mix(c.s, th || 0) : md.shapes[m]) : null;
    const signs = st.mirror ? [1, -1] : [1];
    for (const sg of signs) {
      const ysg = (p) => [p[0], sg * p[1], p[2]];
      const hs = sg < 0 && /^anti/i.test(sym) ? -1 : 1;
      if (st.aero && hasAero) {
        const H = Hm;
        mesh.corners.forEach((c, i) => {
          const h = H[i];
          const pts = c.map((p, k) => ysg([p[0], p[1], p[2] + hs * a * h[k]]));
          const mag = (Math.abs(h[0]) + Math.abs(h[1]) + Math.abs(h[2]) + Math.abs(h[3])) / 4;
          const fill = st.color === 'disp' ? sequential(mag) : '#cfe3d8';
          faces.push({ pts, fill, stroke: 'rgba(18,40,32,0.25)', lineWidth: 0.5, shade: true, alpha: 0.95,
            data: `panel ${i + 1} (${mesh.surfaces[mesh.surface_id[i]] || ''})  w/max ${fmt(mag * Math.sign(h[0] + h[1] + h[2] + h[3]), 3)}` });
          if (st.undeformed && a !== 0) faces.push({ pts: c.map(ysg), fill: null, stroke: 'rgba(125,136,132,0.35)', lineWidth: 0.5 });
        });
      }
      if (st.struct) {
        const U = Um;
        const P = md.nodes.map((p, i) => ysg([p[0] + aS * U[i][0], p[1] + aS * U[i][1], p[2] + aS * U[i][2]]));
        const P0 = md.nodes.map(ysg);
        // with the aero boxes drawn the structure is its element outlines: two filled surfaces in one plane paint over
        // each other in a checkerboard (gmsh / STL plates under the aero panels)
        const wire = st.aero && hasAero;
        // a dense solid / STL surface mesh as full-strength lines hides the box colours: fainter, thinner lines
        const dense = wire && (md.quads || []).length + (md.tris || []).length > 1500;
        const wl = dense ? 0.4 : 0.8, wa = dense ? 0.35 : 1;
        // V17: without aero boxes the structure itself carries the |u| colour, and the undeformed shape is a contrasting outline
        const uMag = U.map((u) => Math.hypot(u[0], u[1], u[2])), uMax = Math.max(1e-30, ...uMag);
        const sfill = (ids) => (wire ? null : st.color === 'disp' ? sequential(ids.reduce((s, i) => s + uMag[i], 0) / ids.length / uMax) : '#9fbfd6');
        const uData = (ids) => ` |u|/max ${fmt(ids.reduce((s, i) => s + uMag[i], 0) / ids.length / uMax, 3)}`;
        for (const q of md.quads || []) {
          faces.push({ pts: q.map((i) => P[i]), fill: sfill(q), stroke: '#3f6f91', lineWidth: wire ? wl : 0.6, strokeAlpha: wire ? wa : 1, shade: !wire, alpha: 0.95, data: `element [${q.join(', ')}]${wire ? '' : uData(q)}` });
          if (!wire && st.undeformed && aS !== 0) faces.push({ pts: q.map((i) => P0[i]), fill: null, stroke: '#c0612b', lineWidth: 0.7, strokeAlpha: 0.7 });
        }
        for (const t of md.tris || []) {
          faces.push({ pts: t.map((i) => P[i]), fill: sfill(t), stroke: '#3f6f91', lineWidth: wire ? wl : 0.5, strokeAlpha: wire ? wa : 1, shade: !wire, alpha: 0.9, data: `tri [${t.join(', ')}]${wire ? '' : uData(t)}` });
          if (!wire && st.undeformed && aS !== 0) faces.push({ pts: t.map((i) => P0[i]), fill: null, stroke: '#c0612b', lineWidth: 0.6, strokeAlpha: 0.7 });
        }
        if (nodesOnly && !wire) {
          if (st.undeformed && aS !== 0) P0.forEach((p) => points.push({ p, color: 'rgba(192,97,43,0.55)', r: 1.6 }));
        }
        for (const [i, j] of md.edges || []) {
          lines.push({ a: P[i], b: P[j], color: '#3f6f91', width: 3, bias: 0.05 });
          if (st.undeformed && a !== 0) lines.push({ a: P0[i], b: P0[j], color: 'rgba(125,136,132,0.6)', width: 1, dash: [4, 3] });
        }
        if (nodesOnly || (md.edges && md.nodes.length < 400)) P.forEach((p, i) => points.push({ p, color: nodesOnly && !wire && st.color === 'disp' ? sequential(uMag[i] / uMax) : '#3f6f91', r: nodesOnly ? 2.5 : 2 }));
      }
    }
    return { faces, lines, points };
  };
  let first = true;
  // Fit frames everything that is drawn, both extremes of the animation and the mirrored half (B04)
  const fitAll = () => {
    const pts = [build(1, 0), build(-1, Math.PI), build(1, Math.PI / 2), build(1, -Math.PI / 2)].flatMap((sc) => [...sc.faces.flatMap((f) => f.pts), ...sc.lines.flatMap((l) => [l.a, l.b]), ...sc.points.map((p) => p.p)]);
    v3.refit(pts.length ? pts : undefined);
  };
  const draw = (phase, th) => {
    v3.setScene(build(phase, th));
    if (first) { fitAll(); v3.setScene(build(phase, th)); first = false; }
    const fm = fmOf[st.mode];
    v3.overlay.textContent = opt.overlay ? `${opt.overlay}${st.play ? '' : ' (full load)'}` : `${STRUCT_WORDS[md.name] || md.name || ''} · ${md.labels[st.mode]} · ${fm ? flutterTag(fm) : typeof md.freq_hz[st.mode] === 'number' ? `${fmt(md.freq_hz[st.mode], 5)} Hz` : `static${div && div.tag ? `, ${div.tag}` : ''}`}` + (st.play ? '' : fm ? ' (phase 0)' : ' (peak)');
    v3.render();
  };
  // animation
  let raf = 0; const t0 = performance.now();
  const tick = () => {
    if (!st.play) return;
    const th = 2 * Math.PI * (performance.now() - t0) / 1600;
    draw(opt.md ? (1 - Math.cos(th)) / 2 : Math.sin(th), th);   // a static load grows from 0 to its full value
    raf = requestAnimationFrame(tick);
  };
  onCleanup(() => cancelAnimationFrame(raf));
  const restart = () => { cancelAnimationFrame(raf); if (st.play) tick(); else draw(1); };

  // controls
  const tbl = el('table.grid');
  tbl.append(el('tr', {}, el('th', { text: '#' }), el('th', { text: 'f [Hz]' }), el('th', { text: 'gen. mass' })));
  const rows = [];
  for (let i = 0; i < nm; i++) {
    const tr = el('tr.click' + (i === st.mode ? '.active' : ''), {
      title: md.labels[i],
      onclick: () => { st.mode = i; rows.forEach((r, k) => r.classList.toggle('active', k === i)); restart(); },
    }, el('td', { text: md.labels[i] }), el('td', { text: typeof md.freq_hz[i] === 'number' ? fmt(md.freq_hz[i], 5) : 'static' }),
    el('td', { text: typeof md.gen_mass[i] === 'number' ? fmt(md.gen_mass[i], 4) : '' }));
    if (fmOf[i]) tr.title = `${md.labels[i]} at ${flutterTag(fmOf[i])}: the complex eigenvector at the flutter point, drawn over one cycle (real part of q times e^(i theta)), scaled to max |u| = 1`;
    else if (i >= nm0) tr.title = `Divergence mode: ${divText(div.ent)}${div.tag ? ` (${div.tag})` : ''}, scaled to max |u| = 1; the sign of an eigenvector is arbitrary`;
    rows.push(tr); tbl.append(tr);
  }
  const amp = el('input', { type: 'range', min: 0, max: 0.4, step: 0.005, value: st.amp });
  const ampText = () => `amplitude ${Math.round(st.amp * 100)} % of model size`;
  const ampLbl = el('span.small', { text: ampText(), title: 'largest displacement of the drawn mode, as a fraction of the diagonal of the model\'s bounding box' });
  amp.setAttribute('aria-label', 'mode amplitude');
  amp.addEventListener('input', () => { st.amp = Number(amp.value); ampLbl.textContent = ampText(); if (!st.play) draw(1); });
  const playBtn = el('button.btn.small', { text: st.play ? '❚❚ Pause' : '▶ Play' });
  playBtn.addEventListener('click', () => { st.play = !st.play; playBtn.textContent = st.play ? '❚❚ Pause' : '▶ Play'; restart(); });
  const chk = (key, label, disabled) => {
    const c = el('input', { type: 'checkbox', checked: st[key], disabled });
    c.addEventListener('change', () => {
      st[key] = c.checked; if (key === 'persp') v3.opts.perspective = c.checked;
      if (['mirror', 'aero', 'struct'].includes(key)) fitAll();
      if (['aero', 'struct'].includes(key)) syncCb();
      if (!st.play) draw(1); else v3.render();
    });
    return el('label.chk', {}, c, label);
  };
  const relF = rel && rel.frequencies_hz && typeof rel.frequencies_hz === 'object' ? rel.frequencies_hz : null;
  const relT = rel ? [].concat(rel.release_times ?? []).map(Number).filter(Number.isFinite) : [];
  const f0 = relF && [].concat(relF.initial ?? []).map(Number).filter(Number.isFinite);
  const relNote = relF ? el('div.help', { style: { marginTop: '6px' } },
    `These are the modes after the store release${relT.length ? ` at t = ${relT.map((t) => fmt(t, 4)).join(', ')} s` : ''}.`
    + (f0 && f0.length ? ` With the store attached the frequencies were ${f0.slice(0, 6).map((x) => fmt(x, 4)).join(', ')}${f0.length > 6 ? ', …' : ''} Hz (those shapes are not written).` : '')) : null;
  ctrls.append(opt.note || tbl, ...(relNote ? [relNote] : []),
    el('h4', { text: opt.md ? 'Load application' : 'Animation' }),
    // the amplitude text on its own line: beside the slider it wrapped into three lines
    el('div.row.gap', {}, playBtn, amp), el('div.dim', {}, ampLbl),
    el('h4', { text: 'Show' }),
    el('div.row.gap.wrap', {}, chk('aero', 'aero panels', !hasAero), chk('struct', 'structure'), chk('undeformed', 'undeformed'),
      chk('mirror', `mirror (${sym})`), chk('persp', 'perspective')),
    ctrlRow(hasAero ? 'aero colour' : 'colour', selectEl([['disp', hasAero ? '|w| (sequential)' : '|u| (sequential)'], ['plain', 'plain']], st.color, (v) => { st.color = v; syncCb(); if (!st.play) draw(1); })),
    el('h4', { text: 'View' }),
    el('div.row.gap', {}, segEl([['iso', 'Iso'], ['top', 'Top'], ['front', 'Front'], ['side', 'Side']], '', (v) => v3.setView(v)),
      fitButton(v3, fitAll)),
    rhint(`${STRUCT_WORDS[md.structure] || md.structure || '?'} · ${md.nodes.length} nodes${md.quads ? ` · ${md.quads.length} quads` : ''}${md.edges ? ` · ${md.edges.length} beam edges` : ''}${nodesOnly ? ` · nodes only${md.chainDropped ? ' (no elements)' : ''}` : ''}`, `${md.chainDropped ? 'The structure gives node coordinates and mode shapes but no element connectivity, so the nodes are drawn as points (joining them in node order would draw members that do not exist). ' : ''}Drag: orbit. Shift or right-drag: pan. Wheel: zoom, after a click in the view (or with Ctrl); otherwise the wheel scrolls the page. Double-click: fit. Front = from ahead of the nose looking aft (y-z plane), Side = from the left (x-z plane).`, { style: { marginTop: '8px' } }));
  syncCb();
  // V16: the Summary's mode tiles pick the mode drawn here; the selected look follows the mode shown
  const host = main.closest('#resultView');
  if (host) {
    const mark = () => host.querySelectorAll('.stat.pick[data-mode]').forEach((t) => t.classList.toggle('hl', Number(t.dataset.mode) === st.mode));
    const pickTile = (ev) => {
      const t = ev.target.closest && ev.target.closest('.stat.pick[data-mode]');
      if (!t || (ev.type === 'keydown' && ev.key !== 'Enter' && ev.key !== ' ')) return;
      if (ev.type === 'keydown') ev.preventDefault();
      const i = Number(t.dataset.mode);
      if (!(i >= 0 && i < nm)) return;
      st.mode = i; rows.forEach((r, k) => r.classList.toggle('active', k === i)); mark(); restart();
    };
    host.addEventListener('click', pickTile); host.addEventListener('keydown', pickTile);
    onCleanup(() => { host.removeEventListener('click', pickTile); host.removeEventListener('keydown', pickTile); });
    mark();
  }
  draw(1);
  restart();
}

/** modal / static: the static displacement field (static.txt) on the deck's elements, exaggerated for the eye. */
async function renderStatic(run, main, ctrls) {
  loading(main, 'static');
  const sd = await getJson(run, 'static.txt');
  const md = staticAsModes(sd);
  if (!md) { clear(main); main.append(el('div.empty-note', { text: 'static.txt of this run has no grid coordinates (written before Studio drew the deformed shape): run the case again, or see the table in Tables.' })); return; }
  const lr = Array.isArray(sd.load_resultant) ? sd.load_resultant : [];
  const note = el('div.help', {},
    el('div', { text: `Largest displacement ${fmt(md.umax, 4)} m at grid ${md.umaxGrid}; drawn exaggerated (the slider sets its size).` }),
    el('div', { text: `SUBCASE ${sd.subcase} · load set ${sd.load_set} · SPC ${sd.spc_set}; external work ${fmt(sd.external_work, 5)} J` }),
    lr.length === 6 ? el('div', { text: `Load resultant F = (${lr.slice(0, 3).map((x) => fmt(x, 4)).join(', ')}) N, M = (${lr.slice(3).map((x) => fmt(x, 4)).join(', ')}) N m about the origin` }) : null);
  await renderModes(run, main, ctrls, { md, note, overlay: `Static displacement, SUBCASE ${sd.subcase} · max |u| ${fmt(md.umax, 4)} m at grid ${md.umaxGrid}` });
}

/** The Fit button of a 3-D result view (the same as double-click and as Fit on the model steps). */
function fitButton(v3, fit) {
  const b = el('button.btn.small', { type: 'button', text: 'Fit', title: 'Fit everything drawn in the view (or double-click the view)' });
  b.addEventListener('click', () => { if (fit) fit(); else v3.refit(); v3.render(); });
  return b;
}

// ---------------------------------------------------------------- dCp
async function renderCp(run, main, ctrls) {
  loading(main, 'ΔCp');
  const [cp0, mesh, div, flm] = await Promise.all([getJson(run, 'cp.txt'), getJson(run, 'aero_mesh.txt'), divergenceOf(run), flutterModesOf(run)]);
  const cp = structuredClone(cp0);      // modes and k are added below; the cached file stays as read
  clear(main);
  // the gust column is an input of gust and ASE runs (and part of a GAF table); elsewhere it is not what was asked (B47)
  const gi = cp.modes.findIndex((m) => /^gust$/i.test(String(m)));
  if (gi >= 0 && !['gust', 'ase'].includes(run.model) && run.mode !== 'gaf' && cp.modes.length > 1) {
    cp.modes = cp.modes.filter((_, i) => i !== gi);
    for (const part of ['re', 'im']) cp[part] = cp[part].map((rk) => rk.filter((_, i) => i !== gi));
  }
  // the divergence mode's steady ΔCp: the same weights on the per-mode ΔCp (linear)
  if (div) {
    const w = new Array(cp.modes.length).fill(0);
    div.ent.forEach(([k, v], i) => { const j = divIndex(k, cp.modes.map(String), i); if (j >= 0 && j < w.length) w[j] = v; });
    for (const part of ['re', 'im']) cp[part] = cp[part].map((rk) => [...rk, combine(rk, w, false)]);
    cp.modes = [...cp.modes, 'divergence mode'];
    if (!R.sub.cp && run.model === 'trim') R.sub.cp = { k: 0, mode: cp.modes.length - 1, part: 're', mirror: !/^none$/i.test(String(mesh.symmetry || 'none')), view: 'top', modePicked: true };
  }
  // Q4: the flutter mode's ΔCp, Σ q_j ΔCp_j (complex), at every tabulated k and at the flutter k itself (inserted,
  // per-mode ΔCp interpolated linearly in k between the two tabulated neighbours)
  const kNote = {};
  const fl = flm.filter((fm) => typeof fm.k === 'number' && cp.k.length > 1);
  if (fl.length) {
    const nb = cp.modes.length;
    const at = (kf) => {                       // [re, im] per mode at kf
      const K = cp.k.map(Number); let j = K.findIndex((x) => x >= kf);
      if (j <= 0) j = j === 0 ? 1 : K.length - 1;
      const t = Math.min(1, Math.max(0, (kf - K[j - 1]) / ((K[j] - K[j - 1]) || 1)));
      const lerp = (A, B) => A.map((m, mi) => m.map((x, b) => (1 - t) * x + t * B[mi][b]));
      return [lerp(cp.re[j - 1], cp.re[j]), lerp(cp.im[j - 1], cp.im[j])];
    };
    for (const fm of fl) {
      if (cp.k.some((x) => Math.abs(Number(x) - fm.k) <= 1e-6 * Math.max(1, fm.k))) continue;
      const [re, im] = at(fm.k);
      const pos = cp.k.findIndex((x) => Number(x) > fm.k), ins = pos < 0 ? cp.k.length : pos;
      cp.k.splice(ins, 0, fm.k); cp.re.splice(ins, 0, re); cp.im.splice(ins, 0, im);
      Object.keys(kNote).map(Number).sort((a, b) => b - a).forEach((i) => { if (i >= ins) { kNote[i + 1] = kNote[i]; delete kNote[i]; } });
      kNote[ins] = `flutter${fm.meth ? `, ${fm.meth}` : ''}`;
    }
    for (const fm of fl) {
      const wr = new Array(nb).fill(0), wi = new Array(nb).fill(0);
      (fm.names || []).forEach((k, i) => { const j = divIndex(k, cp.modes.map(String), i); if (j >= 0 && j < nb) { wr[j] = fm.re[i]; wi[j] = fm.im[i]; } });
      cp.re.forEach((rk, ki) => {
        const ik = cp.im[ki];
        cp.re[ki] = [...rk, rk[0].map((_, b) => rk.slice(0, nb).reduce((acc, m, j) => acc + wr[j] * m[b] - wi[j] * ik[j][b], 0))];
        cp.im[ki] = [...ik, ik[0].map((_, b) => ik.slice(0, nb).reduce((acc, m, j) => acc + wr[j] * m[b] + wi[j] * rk[j][b], 0))];
      });
      cp.modes = [...cp.modes, flutterName(fm)];
    }
    if (!R.sub.cp && run.model === 'flutter') {
      const kf = fl[0].k, ki = cp.k.reduce((bi, x, i) => (Math.abs(x - kf) < Math.abs(cp.k[bi] - kf) ? i : bi), 0);
      R.sub.cp = { k: ki, mode: nb, part: 'abs', mirror: !/^none$/i.test(String(mesh.symmetry || 'none')), view: 'top', modePicked: true };
    }
  }
  const st = R.sub.cp || (R.sub.cp = { k: Math.min(1, cp.k.length - 1), mode: 0, part: 're', mirror: !/^none$/i.test(String(mesh.symmetry || 'none')), view: 'top' });
  if (st.k >= cp.k.length) st.k = 0;
  if (st.mode >= cp.modes.length) st.mode = 0;
  // first look: an input that loads the wing (a steady plunge gives ΔCp = 0 everywhere, a blank picture)
  const nonzero = (m) => cp.re[st.k][m].some((x) => x) || cp.im[st.k][m].some((x) => x);
  if (!st.modePicked) { st.modePicked = true; if (!nonzero(st.mode)) { const j = cp.modes.findIndex((_, m) => nonzero(m)); if (j >= 0) st.mode = j; } }
  // steady (one k = 0, no imaginary part): one real ΔCp, nothing to choose
  const steady = cp.k.length === 1 && Number(cp.k[0]) === 0 && cp.im.every((r) => r.every((m) => m.every((x) => !x)));
  if (steady) st.part = 're';
  const kTxt = steady ? 'steady' : null;
  const wrap = el('div.fill'); const vbox = el('div.grow'); wrap.append(vbox); main.append(wrap);
  let vals = [];
  const v3 = new View3D(vbox, { export: true, view: st.view, wheelGate: true, onHover: (f) => (f.data === undefined ? '' : `panel ${f.data + 1} (${mesh.surfaces[mesh.surface_id[f.data]] || ''})  ΔCp${steady ? '' : ` ${partLabel()}`} = ${fmt(vals[f.data], 4)}${boxAt(f.data)}`) });
  // V6: where the hovered box is (its centre), so a value can be found again in cp.txt or on a drawing
  const boxAt = (i) => { const c = mesh.corners && mesh.corners[i]; if (!c || !c.length) return '';
    const m = (j) => c.reduce((s, p) => s + p[j], 0) / c.length; return ` · at x ${fmt(m(0), 3)}, y ${fmt(m(1), 3)} m`; };
  onCleanup(() => v3.destroy());
  const cb = colorbar(); vbox.append(cb.el);
  const statsBox = el('div.derived');
  const partLabel = () => ({ re: 'Re', im: 'Im', abs: '|·|' }[st.part]);
  const scaleNote = el('div.desc');
  const ctrlNames = Object.entries(mesh.controls || {}).filter(([, m]) => Array.isArray(m));
  let fitted = false, refitNext = false;
  // the selected flutter mode / flutter k in words (only for the current selection)
  const flNote = el('div.desc.small');
  const flByName = Object.fromEntries(fl.map((fm) => [flutterName(fm), fm]));
  const draw = () => {
    const fmSel = flByName[cp.modes[st.mode]];
    flNote.textContent = [div && cp.modes[st.mode] === 'divergence mode' ? `divergence mode = ${divText(div.ent)}${div.tag ? ` (${div.tag})` : ''}; ΔCp per unit of that combination, the sign of an eigenvector is arbitrary.` : '',
      fmSel ? `${flutterName(fmSel)} at ${flutterTag(fmSel)}, k = ${fmt(fmSel.k, 4)}: ΔCp of the complex eigenvector (largest modal amplitude 1).` : '',
      kNote[st.k] ? `k = ${fmt(cp.k[st.k], 4)} is the flutter point's; the ΔCp of each mode there is interpolated between the two neighbouring tabulated k.` : ''].filter(Boolean).join(' ');
    flNote.hidden = !flNote.textContent;
    const re = cp.re[st.k][st.mode], im = cp.im[st.k][st.mode];
    vals = st.part === 're' ? re : st.part === 'im' ? im : re.map((r, i) => Math.hypot(r, im[i]));
    let lim = 0; for (const x of vals) if (Number.isFinite(x)) lim = Math.max(lim, Math.abs(x));
    const zero = !lim;
    lim = lim || 1;
    const faces = [], lines = [];
    const signs = st.mirror ? [1, -1] : [1];
    // V5: the mirrored half is a copy in the same colours as the colour bar (antisymmetric: the sign flips for Re / Im),
    // marked by the symmetry line at y = 0 and named in the view title
    const anti = /^anti/i.test(String(mesh.symmetry || '')) && st.part !== 'abs';
    for (const sg of signs) {
      mesh.corners.forEach((c, i) => {
        const t = (sg < 0 && anti ? -1 : 1) * vals[i] / lim;
        faces.push({ pts: c.map((p) => [p[0], sg * p[1], p[2]]), fill: st.part === 'abs' ? sequential(t) : diverging(t),
          stroke: 'rgba(23,33,30,0.18)', lineWidth: 0.5, data: sg > 0 ? i : undefined, alpha: 1 });
      });
    }
    if (st.mirror) {
      let x0 = Infinity, x1 = -Infinity, z0 = 0;
      for (const c of mesh.corners) for (const p of c) { x0 = Math.min(x0, p[0]); x1 = Math.max(x1, p[0]); }
      for (const c of mesh.corners) for (const p of c) if (Math.abs(p[1]) < 1e-6) z0 = p[2];
      if (Number.isFinite(x0)) lines.push({ a: [x0 - 0.02 * (x1 - x0), 0, z0], b: [x1 + 0.02 * (x1 - x0), 0, z0], color: '#33413c', width: 1.5, dash: [5, 3] });
    }
    v3.setScene({ faces, lines });
    if (!fitted || refitNext) { v3.refit(); fitted = true; refitNext = false; }
    v3.render();
    const kl = kTxt || `k = ${fmt(cp.k[st.k], 4)}`;
    // the note under the stats names the scale drawn (|ΔCp|: sequential from 0; Re / Im: diverging about 0)
    scaleNote.textContent = st.part === 'abs' ? 'Scale from 0 to the largest |ΔCp| of the current selection.'
      : 'Diverging scale is symmetric about 0 (blue < 0 < red), limits = max |value| of the current selection.';
    if (st.part === 'abs') cb.set(0, lim, `|ΔCp| · ${kl} · ${cp.modes[st.mode]}`, 'seq', (x) => fmt(x, 3));
    else cb.set(-lim, lim, `${steady ? '' : `${partLabel()} `}ΔCp · ${kl} · ${cp.modes[st.mode]}`, 'div', (x) => fmt(x, 3));
    const sym = !mesh.symmetry || mesh.symmetry === 'none' ? 'full span' : `${mesh.symmetry} about y = 0`;
    v3.overlay.textContent = `Mach ${fmt(cp.mach, 3)} · ${mesh.corners.length} panels · ${sym}${st.mirror ? ` · y < 0: mirror copy${anti ? ' (antisymmetric: sign flipped)' : ''}` : ''}${zero ? ` · ΔCp = 0 everywhere for ${cp.modes[st.mode]}` : ''}`;
    let mn = Infinity, mx = -Infinity; for (const x of vals) { mn = Math.min(mn, x); mx = Math.max(mx, x); }
    clear(statsBox).append('min', el('b', { text: fmt(mn, 4) }), 'max', el('b', { text: fmt(mx, 4) }),
      ...(steady ? [] : ['k', el('b', { text: fmt(cp.k[st.k], 4) }), 'b_ref', el('b', { text: `${fmt(cp.bref, 4)} m` })]));
  };
  ctrls.append(
    steady ? el('div.desc', { text: 'Steady load (k = 0): real ΔCp.' }) : ctrlRow('reduced freq.', selectEl(cp.k.map((k, i) => [i, `k = ${fmt(k, 4)}${kNote[i] ? ` (${kNote[i]})` : ''}`]), st.k, (v) => { st.k = Number(v); draw(); })),
    cp.modes.length > 1 ? ctrlRow('mode / input', selectEl(cp.modes.map((m, i) => [i, m]), st.mode, (v) => { st.mode = Number(v); draw(); })) : el('div.desc', { text: `input: ${cp.modes[0]}` }),
    flNote,
    ...(steady ? [] : [ctrlRow('part', segEl([['re', 'Re'], ['im', 'Im'], ['abs', '|ΔCp|']], st.part, (v) => { st.part = v; draw(); }))]),
    (() => { const c = el('input', { type: 'checkbox', checked: st.mirror }); c.addEventListener('change', () => { st.mirror = c.checked; refitNext = true; draw(); }); return el('label.chk', {}, c, 'mirror about y = 0'); })(),
    el('h4', { text: 'View' }),
    el('div.row.gap', {}, segEl([['top', 'Top'], ['iso', 'Iso'], ['front', 'Front']], st.view, (v) => { st.view = v; v3.setView(v); }),
      fitButton(v3)),
    statsBox,
    ...(ctrlNames.length ? [el('div.desc', { text: `controls: ${ctrlNames.map(([n, m]) => `${n} (${m.filter(Boolean).length} panels)`).join(', ')}` })] : []),
    scaleNote);
  draw();
}

// ---------------------------------------------------------------- flutter
/** Q15: the solver's flutter notes in the names of the plot legend (branch N -> its name), without internal words. */
const plainFlutterNote = (w, names) => {
  const nm = (i) => `“${names[i - 1] || `branch ${i}`}”`;
  const list = (b) => b.split(/,\s*/).map((x) => nm(Number(x))).join(', ');
  return String(w)
    .replace(/, kept in extra_roots/, '')
    .replace(/(\d+) of these root families become unstable and are reported as branch\(es\) ([\d, ]+)/,
      (_, n, b) => `${n === '1' ? 'one of them becomes' : `${n} of them become`} unstable: ${list(b)}`)
    .replace(/\bbranch\(es\) ([\d, ]+) have/, (_, b) => `${list(b)} ${b.includes(',') ? 'have' : 'has'}`)
    .replace(/\bbranch (\d+)\b/g, (_, b) => nm(Number(b)))
    .replace(/ \(real gamma\)/, '')
    .replace(/k <= /g, 'k ≤ ')
    .replace(/\braise kmax\b/, 'raise the max reduced frequency of the GAF table');
};
async function renderFlutter(run, main, ctrls, opt = {}) {
  const head = !!opt.headline;           // Summary headline: the two plots only, fixed height
  const files = flutterFiles(run);
  loading(main, 'flutter results');
  const datas = await Promise.all(files.map((f) => getJson(run, f).catch(() => null)));
  const resAll = await getJson(run, 'results.txt').catch(() => null);
  const vDiv = resAll && resAll.summary ? resAll.summary.V_divergence : undefined;   // k = 0 static divergence
  const smAll = (resAll && resAll.summary) || {};
  const cfgTxt = Object.keys(smAll).some((k) => /_margin$/.test(k)) && run.files.includes('config_resolved.txt')
    ? await api.text(fpath(run, 'config_resolved.txt')).catch(() => '') : '';
  const vDesign = Number((cfgTxt.match(/^\s*design_speed\s*=?\s+([-+0-9.eE]+)/m) || [])[1]);
  clear(main);
  const items = files.map((f, i) => ({ file: f, d: datas[i] })).filter((x) => x.d);
  if (!items.length) { main.append(el('div.card', { text: 'no readable flutter_*.txt' })); return; }
  // same method names as the Summary tiles and the Job page ("PK method", "K method", "p method", "g method")
  const runTitle = String((resAll && resAll.title) || '');
  const label = (it) => String(it.d.method_title || it.d.method || it.file.replace(/^flutter_|\.txt$/g, ''))
    .replace(runTitle && runTitle.length > 3 ? `${runTitle}: ` : '\u0000', '')
    .replace(/^(pk|k|p|g)(?:-?method\b|$)/i, (_, m) => `${m.length > 1 || m.toLowerCase() === 'k' ? m.toUpperCase() : m.toLowerCase()} method`);
  let cur = items.findIndex((x) => x.file === R.sub.flutter);
  const st = R.sub.flutterOpts || (R.sub.flutterOpts = { gmin: '', gmax: '' });
  // ASE: the open and the closed loop of one run on the same axes (B59 / B69), the other one dashed
  const loopTag = (it) => (/closed/i.test(it.file) ? 'closed loop' : /open/i.test(it.file) ? 'open loop' : '');
  const partnerOf = (it) => {
    if (!loopTag(it)) return null;
    const other = /closed/i.test(it.file) ? it.file.replace(/closed/i, 'open') : it.file.replace(/open/i, 'closed');
    return items.find((x) => x !== it && x.file === other) || null;
  };
  // Q17: a run with several methods (PK / K / p): the others on the same axes, one dash pattern each
  const methodRun = items.length > 1 && !items.some((x) => loopTag(x));
  const partnersOf = (it) => (loopTag(it) ? [partnerOf(it)].filter(Boolean) : methodRun ? items.filter((x) => x !== it) : []);
  const tagOf = (it) => loopTag(it) || label(it);
  const DASHES = ['1.5 3.5', '7 3', '10 3 2 3'];
  // Q88: the other loop is drawn pale and solid (dashes mean "k above the GAF table" there); methods keep dash patterns
  // V48: each method keeps its style whichever is selected (file order: solid, dotted, dashed, dash-dot)
  const dashOf = (it) => { const i = items.indexOf(it); return methodRun && i > 0 ? DASHES[(i - 1) % 3] : undefined; };
  const styleWord = (it) => { const i = items.indexOf(it); return methodRun ? (i > 0 ? ['dotted', 'dashed', 'dash-dot'][(i - 1) % 3] : 'solid') : 'pale'; };
  const dashWord = (i, it) => (it ? styleWord(it) : methodRun ? ['dotted', 'dashed', 'dash-dot'][i % 3] : 'pale');
  // the closed loop is the product of an ASE run: drawn solid on the Summary and by default in the Flutter tab
  if (cur < 0 || head) { const ci = items.findIndex((x) => loopTag(x) === 'closed loop' && partnerOf(x)); if (ci >= 0) cur = ci; }
  if (cur < 0 || head) { const ci = items.findIndex((x) => x.file === 'flutter_whirl_coupled.txt'); if (ci >= 0) cur = ci; }
  cur = Math.max(0, cur);
  const listOf = (v) => (Array.isArray(v) ? v.map(String) : typeof v === 'string' && v.trim() ? v.split(',').map((x) => x.trim()) : typeof v === 'number' ? [String(v)] : []);
  const lawText = (() => {
    const sens = listOf(smAll.sensors), gains = listOf(smAll.feedback_gains), acts = listOf(smAll.actuators);
    const act = typeof smAll.actuator_hz === 'number' ? `actuator ${fmt(smAll.actuator_hz, 3)} Hz` : acts.length ? `actuator ${acts.join(', ')}` : '';
    // the solver writes Python lists ("['flap_cmd'] = K ['root_bending'], K = [[-2e-06]]"): the same text without the quotes
    const law = typeof smAll.control_law === 'string' ? smAll.control_law.replace(/^control law: /, '').replace(/\[('[^\]]*')\]/g, (_, a) => a.replace(/'/g, '')).replace(/\[\[([^\]]*)\]\]/g, '[$1]') : '';
    if (law) return [law + ((smAll.control_law_active === false || smAll.control_law_active === 'false') && !/every gain/.test(law) ? ' (every gain 0: closed loop = open loop)' : ''), act].filter(Boolean).join(' · ');
    if (sens.length && gains.length === sens.length) {
      const all0 = gains.every((g) => Number(g) === 0);
      return `u = ${gains.map((g, i) => `${i ? (Number(g) < 0 ? ' − ' : ' + ') : Number(g) < 0 ? '−' : ''}${String(g).replace(/^-/, '')}·${sens[i]}`).join('')}${act ? ` · ${act}` : ''}${all0 ? ' (all gains 0: the loop is open apart from the actuator)' : ''}`;
    }
    return sens.length ? `sensors ${sens.join(', ')}${act ? ` · ${act}` : ''}` : '';
  })();
  // headline of a run with several flutter files (open / closed loop, PK / K / p): name the one drawn
  if (head && opt.ttl && items.length > 1) {
    const prs = st.cmp !== false ? partnersOf(items[cur]) : [];
    opt.ttl.textContent += prs.length ? ` · ${tagOf(items[cur])} (${methodRun ? styleWord(items[cur]) : 'solid'})${prs.map((p, i) => `${i === prs.length - 1 ? ' and' : ','} ${tagOf(p)} (${dashWord(i, p)})`).join('')}` : ` · ${label(items[cur])}`;
  }

  const tiles = el('div.stats.ftiles');
  const fmeta = el('div.desc.fmeta');                    // density / speed range, in the side panel
  const notes = el('details.notes', { hidden: true });   // warnings and explanations, one line until opened
  notes.addEventListener('toggle', () => { st.notesOpen = notes.open; });
  const plots = el('div.plots');
  const fkey = el('div.desc.small.fkey', { hidden: true });   // what the dashed lines mean, always visible
  main.append(...(head ? [plots, fkey] : [tiles, notes, plots, fkey]));
  const bg = plotBox(plots, 'V–g  (damping)');
  const bf = plotBox(plots, 'V–f  (frequency)');
  const pg = newPlot(bg, { height: 270, xlabel: 'V [m/s]', ylabel: 'g', padX: false });
  const pf = newPlot(bf, { height: 270, xlabel: 'V [m/s]', ylabel: 'f [Hz]', padX: false, legend: false, zeroY: 0.3 });
  linkPlots([pg, pf]);
  // damping crossings of every method (flaap's crossing table; older files: the critical points)
  const RHO0 = 1.225;                                       // EAS reference density
  const vSweep = run.files.includes('config_resolved.txt') ? speedSweep(await api.text(fpath(run, 'config_resolved.txt')).catch(() => '')) : null;
  const tcard = el('div.card.fcross', {}, el('h4', { text: items.length > 1 ? 'Damping crossings (all methods)' : 'Damping crossings' }));
  const xrows = [];
  for (const it of items) {
    const d = it.d, pts = d.points || [];
    const cr = Array.isArray(d.crossings) && d.crossings.length ? d.crossings : pts.map((p, i) => ({ ...p, point: i + 1 }));
    for (const c of cr) {
      const p = (typeof c.point === 'number' && pts[c.point - 1]) || {};
      xrows.push([label(it), c.kind, c.type ?? null, c.direction ?? null, c.name || (d.names || [])[c.branch] || `#${c.branch + 1}`,
        c.velocity, p.eas ?? null, p.altitude ?? null, c.freq_hz, c.k ?? p.k ?? null, p.density ?? c.density ?? d.density ?? null, ((s) => typeof s === 'number' && isFinite(s) ? Number(s.toPrecision(3)) : s ?? null)(c.dg_dV ?? p.g_slope),
        beyondSweep(c.velocity, vSweep) || null]);
    }
    if (!cr.length) {
      const incomplete = (d.converged || []).some((row) => row.some((ok) => !ok));
      xrows.push([label(it), incomplete ? 'inconclusive: roots did not converge' : 'no crossing in range', ...Array(11).fill(null)]);
    }
  }
  const pathRun = items.some((it) => it.d.path && (it.d.sweep === 'altitude' || it.d.sweep === 'pairs'));
  const xcols = ['method', 'kind', 'type', 'direction', 'branch', 'speed TAS [m/s]', 'speed EAS [m/s]', 'altitude [m]', 'frequency [Hz]', 'reduced frequency k', 'density [kg/m³]', 'dg/dV [s/m]', 'where'];
  const keepC = xcols.map((c, j) => j < 2 || (j === 7 ? pathRun : j === 6 ? xrows.some((r) => typeof r[6] === 'number' && typeof r[5] === 'number' && Math.abs(r[6] - r[5]) > 1e-3 * r[5]) : xrows.some((r) => r[j] !== null && r[j] !== undefined)));
  tcard.append(el('div.rscroll', {}, gridTable(xcols.filter((_, j) => keepC[j]), xrows.map((r) => r.filter((_, j) => keepC[j])))),
    el('div.desc.small', { text: crossingNote([['type', 2], ['direction', 3], ['dg_dV', 11]].filter(([, j]) => keepC[j]).map(([k]) => k), xrows.map((r) => ({ kind: r[1], type: r[2] }))) }),
    ...(keepC[12] ? [el('div.desc.small', { text: sweepNote(vSweep) })] : []));
  if (!head) main.append(tcard);
  // flutter mode shape at the critical point(s): animation + modal participation
  const modeBox = el('div');
  if (!head) main.append(modeBox);
  const drawModes = () => {
    clear(modeBox);
    const it = items[cur];
    const key = it.file.replace(/^flutter_|\.txt$/g, '');
    const anim = animCard(run, [`flutter_mode_${key}`], `Flutter mode shape · ${label(it)}`,
      ['One oscillation cycle at the first flutter point', 'Deformed aero mesh over one oscillation cycle at the first flutter point (complex eigenvector of the PK problem, largest modal amplitude = 1). The side panel shows the participating modes with their relative amplitude and phase; a phase difference between bending and torsion is what extracts energy from the flow.']);
    if (anim) modeBox.append(anim);
    const pm = it.d.point_modes || [];
    if (!pm.length) return;
    const card = el('div.card', {}, el('h4', { text: 'Mode shape at each critical point (modal participation)' }));
    for (const m of pm) {
      const p = (it.d.points || [])[m.point] || {};
      const rows = m.re.map((re, i) => ({ name: m.names[i] || `mode ${i + 1}`, re, im: m.im[i], part: (m.participation || [])[i] || 0 }))
        .sort((a, b) => b.part - a.part).filter((r, i) => i < 3 || r.part > 0.01);
      const t = el('table.grid');
      t.append(el('tr', {}, ['mode', '|q|', 'phase [deg]', 'participation'].map((h) => el('th', { text: h }))));
      for (const r of rows) {
        const bar = el('div', { style: { height: '8px', width: `${Math.round(100 * r.part)}%`, background: '#3f6f91', borderRadius: '2px' } });
        t.append(el('tr', {}, el('td', { text: r.name }), el('td', { text: fmt(Math.hypot(r.re, r.im), 4) }),
          el('td', { text: (Math.round((Math.atan2(r.im, r.re) * 1800) / Math.PI) / 10).toFixed(1) }),
          el('td', { style: { minWidth: '140px' } }, el('div', { style: { display: 'flex', gap: '6px', alignItems: 'center' } },
            el('span.mono.small', { text: `${fmt(100 * r.part, 3)}%` }), bar))));
      }
      card.append(el('div.small.dim', { style: { marginTop: '6px' }, text: `${p.kind || m.kind || ''} at V = ${fmt(p.velocity, 5)} m/s, f = ${fmt(p.freq_hz, 4)} Hz` }), t);
    }
    modeBox.append(card);
  };

  if (!st.hidden) st.hidden = {};
  const col = (A, j) => A.map((r) => r[j]);
  const namesOf = (d) => d.names || d.V[0].map((_, i) => `branch ${i + 1}`);
  const fin = (v) => typeof v === 'number' && Number.isFinite(v);
  // branches worth looking at: those with a critical point + the least damped ones (largest max g)
  const criticalBranches = (d, nTop = 3) => {
    const names = namesOf(d);
    const gmax = names.map((_, j) => Math.max(...col(d.g, j).filter(fin)));
    const set = new Set((d.points || []).map((p) => p.branch));
    names.map((_, j) => j).sort((a, b) => gmax[b] - gmax[a]).slice(0, nTop).forEach((j) => set.add(j));
    return [...set].sort((a, b) => a - b);
  };
  // x axis: TAS, EAS (path EAS, or V sqrt(rho / rho0) at one density) or altitude (altitude / pairs sweeps)
  const hasPath = (d) => !!d.path && Array.isArray(d.path.tas) && d.path.tas.length === d.V.length;
  const axesOf = (d) => [['tas', 'TAS'], ...((hasPath(d) && Array.isArray(d.path.eas)) || fin(d.density) ? [['eas', 'EAS']] : []),
    ...(hasPath(d) && Array.isArray(d.path.altitude) && new Set(d.path.altitude).size > 1 ? [['alt', 'altitude']] : [])];
  // a matched path at one Mach number and temperature keeps the TAS: every curve would be one vertical line over TAS
  const constTas = (d) => { const t = hasPath(d) ? d.path.tas.filter(fin) : []; return t.length > 1 && Math.max(...t) - Math.min(...t) < 0.02 * Math.max(...t); };
  const axisOf = (d) => { const ok = axesOf(d).map((x) => x[0]); return ok.includes(st.xaxis) ? st.xaxis : (ok.includes('alt') && (d.sweep === 'altitude' || constTas(d)) ? 'alt' : 'tas'); };
  const XLABEL = { tas: 'V TAS [m/s]', eas: 'V EAS [m/s]', alt: 'altitude [m]' };
  const xOf = (d, i, j, ax = axisOf(d)) => {
    const v = d.V[i][j];
    if (ax === 'alt') return d.path.altitude[i];
    if (ax === 'eas') return hasPath(d) && Array.isArray(d.path.eas) ? d.path.eas[i] : fin(v) ? v * Math.sqrt(d.density / RHO0) : v;
    return v;
  };
  const xCol = (d, j) => d.V.map((_, i) => xOf(d, i, j));
  const markX = (d, p, ax = axisOf(d)) => (ax === 'alt' ? p.altitude : ax === 'eas' ? (fin(p.eas) ? p.eas : p.velocity * Math.sqrt((p.density ?? d.density) / RHO0)) : p.velocity);
  // ASE (Q2 / Q87): the first instability of a loop is the bisection speed V_f_<loop> of the Summary, one number on
  // every tile and mark; the table crossing is interpolated on the speed grid and lies within the grid step of it
  const firstOf = (d) => (d.points || []).filter((p) => ['flutter', 'divergence', 'unstable-at-start'].includes(p.kind)).sort((a, b) => a.velocity - b.velocity)[0];
  const vOf = (it, d, p) => {
    const t = loopTag(it), v = t ? smAll[`V_f_${t.split(' ')[0]}`] : undefined;
    return fin(v) && p === firstOf(d) && p.kind !== 'unstable-at-start' && Math.abs(v - p.velocity) <= 0.02 * Math.abs(v) ? v : p.velocity;
  };
  // linear interpolation of path column `to` where path column `from` equals v (null outside the path)
  const pathAt = (d, from, to, v) => {
    const a = d.path[from], b = d.path[to];
    for (let i = 1; i < a.length; i++) {
      if ((a[i - 1] - v) * (a[i] - v) <= 0 && a[i] !== a[i - 1]) return b[i - 1] + (b[i] - b[i - 1]) * (v - a[i - 1]) / (a[i] - a[i - 1]);
    }
    return null;
  };
  // margin factor x V_D line (flutter margin, EAS) on the current axis
  const vdLine = (d, key) => {
    const mg = smAll[`flutter_${key}_margin`];
    if (!mg || !fin(mg.required)) return null;
    const ax = axisOf(d), req = mg.required;
    let x = null;
    if (ax === 'eas') x = req;
    else if (hasPath(d) && Array.isArray(d.path.eas)) x = pathAt(d, 'eas', ax === 'alt' ? 'altitude' : 'tas', req);
    else if (ax === 'tas' && fin(d.density)) x = req * Math.sqrt(RHO0 / d.density);
    const fac = fin(vDesign) && vDesign > 0 ? req / vDesign : null;
    return { x, label: `${fac ? `${fmt(fac, 3)} V_D` : 'required'} = ${fmt(req, 4)} m/s EAS`, margin: mg };
  };
  // zoom window around the first crossing (or the least damped hump when there is none)
  const criticalView = (d) => {
    const XA = d.V.map((r, i) => r.map((_, j) => xOf(d, i, j)));
    const V = XA.flat().filter(fin);
    const v0 = Math.min(...V), v1 = Math.max(...V), span = v1 - v0 || 1;
    const pts = (d.points || []).filter((p) => p.kind !== 'hump').sort((a, b) => a.velocity - b.velocity);
    let j, vc;
    if (pts.length) { j = pts[0].branch; vc = markX(d, pts[0]); }
    else {
      const names = namesOf(d);
      let best = -Infinity;
      names.forEach((_, k) => col(d.g, k).forEach((g, i) => { if (fin(g) && g > best) { best = g; j = k; vc = XA[i][k]; } }));
    }
    // Q84: the window is sized by the crossing itself (±40 % of its speed, at least 3 grid steps), not by the sweep:
    // a K-method sweep reaches Mach 6 and a quarter of it would bury the crossing in the first tenth of the axis
    const step = span / Math.max(1, d.V.length - 1);
    const w = Math.min(0.25 * span, Math.max(0.4 * Math.abs(vc), 3 * step));
    const xmin = Math.max(v0, vc - w), xmax = Math.min(v1, vc + w);
    // y: what the crossing branch does close to the crossing (g through zero), not the whole window
    const near = col(d.g, j).filter((g, i) => fin(g) && Math.abs(XA[i][j] - vc) <= 0.4 * w);
    const a = Math.max(0.005, 1.6 * Math.max(0, ...near.map(Math.abs)));
    return { view: { xmin, xmax, ymin: -a, ymax: a }, branch: j };
  };

  const togBox = el('div.series-toggles');
  let modeChecks = [];
  const syncChecks = () => { const names = namesOf(items[cur].d); modeChecks.forEach((c, j) => { c.checked = !st.hidden[names[j]]; }); };
  const buildToggles = () => {
    clear(togBox); modeChecks = [];
    const d = items[cur].d, names = namesOf(d);
    const crit = new Set(criticalBranches(d, 0));
    names.forEach((n, j) => {
      const gm = Math.max(...col(d.g, j).filter(fin));
      const c = el('input', { type: 'checkbox', checked: !st.hidden[n] });
      c.addEventListener('change', () => { st.hidden[n] = !c.checked; draw(); });
      modeChecks.push(c);
      const i0 = col(d.freq, j).findIndex(fin), f0 = i0 >= 0 ? d.freq[i0][j] : null, v0 = i0 >= 0 ? xOf(d, i0, j) : null;
      const aero = /^aero root \d+$/i.test(n);
      togBox.append(el('label', { title: aero ? `an aerodynamic (lag / aperiodic) root of the g method that becomes unstable, kept as its own branch so that its crossing is found (static divergence is often one; flutter.py); drawn only from the first speed where it exists; max g = ${fmt(gm, 4)}`
        : `frequency of this branch at the first speed of the sweep (not the structural mode frequency); max g = ${fmt(gm, 4)}` },
        c, el('span.sw', { style: { background: seriesColor(j) } }),
        `${aero ? branchLabel(n) : n}${fin(f0) ? `  ${fmt(f0, 3)} Hz at ${fmt(v0, 3)} ${axisOf(d) === 'alt' ? 'm' : 'm/s'}` : ''}${crit.has(j) ? '  ◆' : ''}`));
    });
  };
  const setVisible = (keep) => { const names = namesOf(items[cur].d); names.forEach((n, j) => { st.hidden[n] = !keep.includes(j); }); syncChecks(); draw(); };
  // a double-click goes back to the automatic axes of draw() (the auto speed range and g rule), not to raw extremes
  pg.setOptions({ zoom: true, onZoom: (v) => { st.view = v; if (!v) draw(); else pf.setView({ xmin: v.xmin, xmax: v.xmax }).render(); } });
  pf.setOptions({ zoom: true, onZoom: (v) => { st.view = v ? { xmin: v.xmin, xmax: v.xmax } : null; if (!v) draw(); else pg.setView(st.view).render(); } });

  const draw = () => {
    const d = items[cur].d;
    const incomplete = (d.converged || []).some((row) => row.some((ok) => !ok));
    R.sub.flutter = items[cur].file;
    const names = namesOf(d);
    const nm = names.length;
    const sg = [], sf = [];
    let aperiodic = 0;
    const apNames = {};          // branch -> first speed where its root is real (f = 0)
    const apAt = [];             // Q13 / Q60: the same, marked on V-f (the g column keeps the sign of the real root)
    const fAll = (d.freq || []).flat().filter(fin);
    const fTiny = fAll.length ? 1e-6 * Math.max(...fAll.map(Math.abs)) : 0;
    const xs0 = (j) => xCol(d, j);
    for (let j = 0; j < nm; j++) {
      const hidden = !!st.hidden[names[j]];
      // a real (non-oscillatory) PK root has f = 0 and only a sign placeholder g = +-1: g = 2 sigma / omega is
      // undefined there, so the V-g line is broken instead of drawn through the placeholder
      const fj = col(d.freq, j);
      // f below 1e-6 of the highest frequency (1e-31 Hz from a root that turned real) counts as f = 0 (B68)
      const gj = col(d.g, j).map((g, i) => {
        if (fin(fj[i]) && fj[i] <= fTiny) { aperiodic += 1; if (apNames[names[j]] === undefined) { apNames[names[j]] = xs0(j)[i]; apAt.push({ n: names[j], j, x: xs0(j)[i], g }); } return null; }
        return g;
      });
      const xs = xCol(d, j);
      const dashMask = Array.isArray(d.k_extrap) ? col(d.k_extrap, j).map((v) => !!v) : undefined;
      sg.push({ name: names[j], x: xs, y: gj, color: seriesColor(j), hidden, points: !!st.points, dashMask, maskFaint: true, dash: dashOf(items[cur]) });
      // V-f: the line stops where the root turns real (f = 0 is no frequency); a ring marks the spot (Q13, Q60)
      sf.push({ name: names[j], x: xs, y: fj.map((f) => (fin(f) && f <= fTiny ? null : f)), color: seriesColor(j), hidden, points: !!st.points, dashMask, maskFaint: true, dash: dashOf(items[cur]) });
      // E2: the speeds where the root is real are drawn at f = 0 (dotted, with points), not left as a gap
      const rr = fj.map((f, i) => fin(f) && f <= fTiny);
      if (rr.some(Boolean)) sf.push({ name: `${names[j]} · real root`, x: xs, y: rr.map((r) => (r ? 0 : null)), color: seriesColor(j), hidden, noLegend: true, points: true, dash: '2 3', width: 1.5 });
    }
    const ax = axisOf(d);
    const prs = st.cmp !== false ? partnersOf(items[cur]) : [];
    const pPts = [];
    for (const [pi, pr] of prs.entries()) {
      const d2 = pr.d, n2 = namesOf(d2), tag = tagOf(pr);
      const ax2 = axesOf(d2).some((a) => a[0] === ax) ? ax : 'tas';
      const f2 = (d2.freq || []).flat().filter(fin), tiny2 = f2.length ? 1e-6 * Math.max(...f2.map(Math.abs)) : 0;
      n2.forEach((n, j) => {
        const k = names.indexOf(n), fj = col(d2.freq, j);
        const xs = d2.V.map((_, i) => xOf(d2, i, j, ax2));
        const base = { base: n, x: xs, color: seriesColor(k >= 0 ? k : nm + j), hidden: !!st.hidden[n], dash: methodRun ? dashOf(pr) : undefined, opacity: methodRun ? undefined : 0.4, width: pi ? 1.6 : methodRun ? 2.2 : 1.8, noLegend: true, points: !!st.points };
        sg.push({ ...base, name: `${n} · ${tag}`, y: col(d2.g, j).map((g, i) => (fin(fj[i]) && fj[i] <= tiny2 ? null : g)) });
        sf.push({ ...base, name: `${n} · ${tag}`, y: fj });
      });
      for (const p of d2.points || []) pPts.push({ ...p, _tag: methodRun ? '' : tag, _m: tag, _x: markX(d2, p, ax2), _lx: ax2 === 'tas' ? vOf(pr, d2, p) : markX(d2, p, ax2) });
    }
    const key = items[cur].file.replace(/^flutter_|\.txt$/g, '');
    const vd = vdLine(d, key);
    const vls = vd && fin(vd.x) ? [{ x: vd.x, label: vd.label, dash: '7 4', color: '#6a4c93', fit: true }] : [];
    pg.setOptions({ xlabel: XLABEL[ax] }).setVLines(vls);
    pf.setOptions({ xlabel: XLABEL[ax] }).setVLines(vls.map((v) => ({ ...v, label: '' })));
    const nExtrap = Array.isArray(d.k_extrap) ? d.k_extrap.flat().filter(Boolean).length : 0;
    const pts = d.points || [];
    const markCol = (p) => (p.kind === 'flutter' || p.kind === 'unstable-at-start' ? '#b84d48' : p.kind === 'divergence' ? '#b76b2a' : p.kind === 'weak-crossing' ? '#9a9f9d' : '#4a5753');
    const short = (p) => (p.kind === 'flutter' ? 'F' : p.kind === 'divergence' ? 'D' : p.kind === 'unstable-at-start' ? 'U' : p.kind === 'weak-crossing' ? 'W' : 'H');
    // mark label: the matched altitude on altitude / pairs sweeps, else the speed on the current axis
    // a point with source state-space (ASE: the onset from the state-matrix roots that the branch tracking missed) has
    // no tracked branch of its own: its branch name is approximate, said on the mark
    const ss = (p) => (p.source === 'state-space' ? ' (state space, branch approx.)' : '');
    const lt = prs.length && !methodRun ? ` ${loopTag(items[cur])}` : '';
    // V9: a point beyond the speeds the run analysed (K method) says so on its mark
    const bx = (p) => (beyondSweep(p.velocity, vSweep) ? ' (beyond the speeds analysed)' : '');
    const mlab = (p) => (fin(p.altitude) && hasPath(d) ? `${short(p)} h = ${fmt(p.altitude, 4)} m${lt}${ss(p)}` : `${short(p)} ${fmt(ax === 'tas' ? vOf(items[cur], d, p) : markX(d, p), 4)}${ax === 'eas' ? ' EAS' : ''}${lt}${ss(p)}${bx(p)}`);
    // the other methods' points: no label where one of this method's marks stands within 3 % (their speeds nearly
    // coincide; the tiles give them); a mark standing alone names its method and speed (V9: no unlabelled diamond)
    const near = (p) => pts.some((q) => fin(markX(d, q)) && Math.abs(markX(d, q) - p._x) <= 0.03 * Math.abs(p._x));
    const pMarks = pPts.filter((p) => p.kind !== 'hump').map((p) => ({ x: p._x, y: d.g_struct || 0, label: p._tag ? `${short(p)} ${fmt(p._lx, 4)} ${p._tag}` : near(p) ? '' : `${short(p)} ${fmt(p._lx, 4)} ${p._m}${bx(p)}`, color: markCol(p) }));
    pg.setSeries(sg).setMarks([...pts.map((p) => ({ x: markX(d, p), y: d.g_struct || 0, label: mlab(p), color: markCol(p) })), ...pMarks]);
    const hl = [{ y: 0, label: 'g = 0', fit: true }];
    if (d.g_struct) hl.push({ y: d.g_struct, label: `g_struct ${fmt(d.g_struct, 3)}`, dash: '6 3', color: '#b76b2a' });
    pg.setHLines(hl);
    const lim = {};
    if (st.gmin !== '' && Number.isFinite(Number(st.gmin))) lim.ymin = Number(st.gmin);
    if (st.gmax !== '' && Number.isFinite(Number(st.gmax))) lim.ymax = Number(st.gmax);
    // automatic g range: one branch running far away (g method / PK mode 1 down to g = -25, K-method g = +250)
    // would squash every other branch to a line at g = 0, so the axis stops at 3x the next branch's extreme
    let autoClip = '', autoX = '';
    const noteActs = [];          // [button text, title, onclick]: shown on the notes line, open or closed
    // the speed axis: a sweep running far past every critical point (K method up to 20000 m/s) shows up to twice
    // the highest one; 'whole sweep' shows all of it (B11)
    let vw = st.view;
    if (!vw && !st.full && ax !== 'alt') {
      const vc = pts.filter((p) => ['flutter', 'divergence', 'unstable-at-start', 'weak-crossing'].includes(p.kind)).map((p) => markX(d, p)).filter(fin);
      const xs = sg.flatMap((x) => x.x).filter(fin);
      if (vc.length && xs.length) {
        const top = Math.max(...vc), x0 = Math.min(...xs), x1 = Math.max(...xs);
        if (x1 > 4 * top && 2 * top > x0) {
          vw = { xmin: x0, xmax: 2 * top, auto: true };
          autoX = `Speed axis shown up to ${fmt(2 * top, 3)} m/s, twice the highest critical speed (auto); the sweep runs to ${fmt(x1, 3)} m/s.`;
          noteActs.push(['Whole sweep', 'every computed speed, also far past the critical points', () => { st.view = null; st.full = true; draw(); }]);
        }
      }
    }
    // the same g-axis rule zoomed or not (B06): over the speeds on screen, unless the box set the g range too
    if (!st.gfull && (!vw || !(fin(vw.ymin) || fin(vw.ymax)))) {
      const inX = (x) => !vw || ((!fin(vw.xmin) || x >= vw.xmin) && (!fin(vw.xmax) || x <= vw.xmax));
      const clipped = gAutoClip(sg.filter((x) => !x.hidden).map((x) => ({ n: x.name, ys: [x.y.map((y, i) => (inX(x.x[i]) ? y : null))] })), lim);
      const bound2 = [fin(lim.ymin) ? `g ≥ ${fmt(lim.ymin, 2)}` : '', fin(lim.ymax) ? `g ≤ ${fmt(lim.ymax, 2)}` : ''].filter(Boolean).join(' and ');
      if (clipped.length) {
        autoClip = `V–g axis limited to ${bound2} (auto) so the branches near g = 0 stay readable: ${clipped.join(', ')}.`;
        noteActs.push(['Whole g range', 'the g axis over every branch (g min / g max in the side panel set it by hand)', () => { st.gfull = true; draw(); }]);
      }
    }
    // U20: the same for V-f: a branch running far above the structural frequencies (a lag / aerodynamic root rising with
    // V to 650 Hz) squashes the modes and the flutter frequency onto f = 0; the axis stops at 1.5x the structural range
    const flim = {};
    let autoF = '';
    if (!st.ffull && (!vw || !(fin(vw.ymin) || fin(vw.ymax)))) {
      const inX = (x) => !vw || ((!fin(vw.xmin) || x >= vw.xmin) && (!fin(vw.xmax) || x <= vw.xmax));
      const vis = sf.filter((x) => !x.hidden && !x.noLegend);
      const f0 = vis.map((x) => x.y.find((y, i) => fin(y) && inX(x.x[i]))).filter(fin);
      const fRef = Math.max(0, ...f0, ...pts.map((p) => p.freq_hz).filter(fin));
      const top = (x) => Math.max(0, ...x.y.filter((y, i) => fin(y) && inX(x.x[i])));
      const run = vis.filter((x) => top(x) > 4 * fRef);
      if (fRef > 0 && run.length) {
        flim.ymax = 1.5 * Math.max(fRef, ...vis.filter((x) => !run.includes(x)).map(top));
        flim.ymin = 0;
        autoF = `V–f axis limited to f ≤ ${fmt(flim.ymax, 3)} Hz (auto) so the structural modes stay readable: ${run.map((x) => `"${x.name}" rises to ${fmt(top(x), 3)} Hz`).join(', ')}.`;
        noteActs.push(['Whole f range', 'the f axis over every branch', () => { st.ffull = true; draw(); }]);
      }
    }
    clear(tiles);
    const notesL = [];          // [text, warn]
    if (incomplete) {
      const lost = (d.converged || []).flatMap((row, i) => row.map((ok, j) => (ok ? null : [].concat(d.V[i])[j] ?? [].concat(d.V[i])[0]))).filter(fin);
      const first = pts.filter((p) => ['flutter', 'divergence', 'unstable-at-start'].includes(p.kind)).map((p) => p.velocity).filter(fin).sort((a, b) => a - b)[0];
      if (lost.length && fin(first) && ax !== 'alt' && Math.min(...lost) > first) notesL.push([`Some roots above ${fmt(Math.min(...lost), 4)} m/s did not converge; the critical speed ${fmt(first, 4)} m/s is not affected.`, false]);
      else notesL.push(['Inconclusive: some PK roots did not converge. Missing crossings do not establish stability.', true]);
    }
    const apSaid = new Set();
    for (const warning of d.warnings || []) {
      // Q13: a "frequency jump" where the branch's root turns real (f falls to 0) is that change, not a solver hiccup
      const mj = String(warning).match(/^(.+?): frequency jumps \(branch switched roots\) near V = ([\d.]+)/);
      const bn = mj && (names.includes(mj[1]) ? mj[1] : (/^mode (\d+)$/.exec(mj[1]) ? names[Number(/^mode (\d+)$/.exec(mj[1])[1]) - 1] : mj[1]));
      const ap = mj && apAt.find((a) => a.n === bn && Math.abs(a.x - Number(mj[2])) <= 0.05 * a.x);
      if (ap) { apSaid.add(ap.n); notesL.push([`“${ap.n}”: the frequency falls to 0 near ${fmt(Number(mj[2]), 4)} m/s, where the oscillating root turns into real roots${fin(ap.g) && ap.g < 0 ? ' that decay (stable, not a divergence)' : ''}; the ring on V–f marks it, the dotted line at f = 0 follows the real root, and V–g stops there (a real root has no g).`, false]); }
      else notesL.push([plainFlutterNote(warning, names), false]);
    }
    if (aperiodic && Object.keys(apNames).some((n) => !apSaid.has(n))) {
      const where = Object.entries(apNames).filter(([n]) => !apSaid.has(n)).map(([n, v]) => `"${n}" from ${fmt(v, 4)}${ax === 'eas' ? ' m/s EAS' : ax === 'alt' ? '' : ' m/s'}`).join(', ');
      notesL.push([`${aperiodic} roots are aperiodic (f = 0: the oscillating root turned into real roots${where ? `, ${where}` : ''}): not drawn in V–g, where g is undefined. A real root crossing zero is a static divergence (see the divergence tile); one that stays negative is a stable, non-oscillating motion.`, false]);
    }
    if (autoClip) notesL.push([autoClip, false]);
    if (autoF) notesL.push([autoF, false]);
    if (autoX) notesL.push([autoX, false]);
    const keyL = [];
    if (nExtrap) keyL.push(`Faint curve segments: ${nExtrap} roots with k above ${fin(d.k_valid) ? `k_valid = ${fmt(d.k_valid, 3)}` : 'the GAF table'}, whose damping comes from extrapolated GAFs and is not reliable.`);
    if (vls.length) keyL.push(`Dashed vertical line: the required flutter speed, ${vd.label}.`);
    if (head && autoClip) keyL.push(autoClip.replace(/ Set g min.*$/, ' Open in Flutter to change it.'));
    if (prs.length) keyL.push(`${methodRun ? styleWord(items[cur]).replace(/^./, (c) => c.toUpperCase()) : 'Solid'}: ${tagOf(items[cur])}, ${prs.map((p, i) => `${dashWord(i, p)}: ${tagOf(p)}`).join(', ')}; the same colour is the same branch.`);
    if (lawText && items.some((it) => loopTag(it) === 'closed loop')) keyL.push(`Control law (closed loop): ${lawText}.`);
    fkey.hidden = !keyL.length;
    fkey.textContent = keyL.join(' ');
    if (vd && !fin(vd.x)) notesL.push([`The flutter margin line ${vd.label} lies outside this sweep${ax === 'alt' ? ' (altitude path)' : ''}.`, false]);
    const meth = label(items[cur]);
    // one method in the run: no tile names it (the view head does); several: every tile does
    const ms = items.length > 1 ? ` · ${meth}` : '';
    const vAll = d.V.flat().filter(fin);
    const vTop = vAll.length ? Math.max(...vAll) : NaN;
    const fl = pts.filter((p) => p.kind === 'flutter' ||
      (p.kind === 'weak-crossing' && (p.g_slope == null || p.g_slope >= 0))).sort((a, b) => a.velocity - b.velocity)[0];
    const dv = pts.filter((p) => p.kind === 'divergence').sort((a, b) => a.velocity - b.velocity)[0];
    const us = pts.filter((p) => p.kind === 'unstable-at-start').sort((a, b) => a.velocity - b.velocity)[0];
    const T = [];
    if (us && (!fl || us.velocity <= fl.velocity)) {
      T.push({ label: `flutter speed${ms}`, value: `< ${fmt(us.velocity, 5)}`, unit: 'm/s', hl: true, warn: true },
        { label: 'already unstable at V min', value: branchLabel(names[us.branch] || String(us.branch + 1)) });
      notesL.unshift([`Branch "${names[us.branch] || us.branch + 1}" has g > 0 at the first speed of the sweep: the instability starts below ${fmt(us.velocity, 4)} m/s. Lower the start of the velocity sweep (or check density / altitude).`, true]);
    } else if (fl) {
      T.push({ label: `${fl.kind === 'weak-crossing' ? 'weak instability candidate' : 'flutter speed'}${ms}`, value: fmt(vOf(items[cur], d, fl), 5), unit: 'm/s', hl: true },
        { label: `flutter frequency${ms}`, value: fmt(fl.freq_hz, 4), unit: 'Hz' }, { label: `flutter k${ms}`, value: fmt(fl.k, 4) },
        { label: `critical branch${ms}`, value: branchLabel(names[fl.branch] || String(fl.branch + 1)), unit: fl.pair && String(fl.pair).includes('+') ? `coupling ${String(fl.pair).split('+').map(branchLabel).join(' + ')}` : '' });
      if (typeof fl.whirl === 'number') T.push({ label: 'whirl direction', value: fl.whirl < -0.05 ? 'backward' : fl.whirl > 0.05 ? 'forward' : 'mixed',
        unit: fl.whirl < -0.05 ? 'against the rotor spin' : fl.whirl > 0.05 ? 'with the rotor spin' : 'no clear sense',
        title: `Sense in which the unstable mode whirls, relative to the rotor spin. Whirl sense ${fmt(fl.whirl, 3)} on a scale from −1 (purely backward, against the spin) to +1 (purely forward, with the spin).` });
      if (fin(fl.eas) && Math.abs(fl.eas - fl.velocity) > 1e-3 * fl.velocity) T.splice(1, 0, { label: `flutter speed EAS${ms}`, value: fmt(fl.eas, 5), unit: 'm/s EAS' });
    } else if (incomplete) {
      T.push({ label: `flutter${ms}`, value: 'inconclusive', unit: 'roots did not converge', hl: true, warn: true });
    } else {
      // a divergence inside the sweep is the boundary: no hint to extend the sweep for a flutter speed beyond it
      T.push({ label: `flutter${ms}`, value: fin(vTop) ? `No flutter up to V_max = ${fmt(vTop, 4)} m/s` : 'No flutter in the sweep', hl: !dv, long: true,
        link: dv ? null : { href: '#analysis', text: 'extend the velocity sweep' } });
    }
    const wk = pts.filter((p) => p.kind === 'weak-crossing');
    if (wk.length) {
      const br = [...new Set(wk.map((p) => names[p.branch] || String(p.branch + 1)))];
      T.push({ label: 'weak crossings: review required', value: String(wk.length), warn: true });
      notesL.push([`W marks: branch ${br.join(', ')} has small |g| below ${fmt(d.weak_crossing_g ?? 0.005, 3)}. Upward crossings remain instability candidates. Recompute with measured damping and check convergence; small positive growth is not proof of stability. Older files without crossing direction show W as an unclassified candidate.`, true]);
    }
    // a g = 0 crossing at f -> 0 is the static divergence again: one tile when they agree within 2 %
    if (dv && !(fin(vDiv) && Math.abs(dv.velocity - vDiv) <= 0.02 * vDiv)) T.push({ label: 'divergence (root at f → 0)', value: fmt(dv.velocity, 5), unit: 'm/s', hl: !fl && !us,
      sub: dv.source === 'state-space' ? 'state-space root' : '' });
    // the Newton-refined point: a tile of its own only when it adds something (matched point, or it moves the crossing)
    const nb = newtonTile(smAll[`flutter_${key}_boundary`], fl ? fl.velocity : null, items.length > 1 ? meth : '', hasPath(d), d.sweep);
    if (nb) T.push(nb);
    if (vd && fin(vd.margin.margin)) {
      const okM = vd.margin.compliant !== false;
      T.push({ label: 'flutter margin V_f / V_D − 1', value: `${vd.margin.margin >= 0 ? '+' : ''}${fmt(100 * vd.margin.margin, 3)}`, warn: !okM, unit: `% · ${vd.label} · ${okM ? 'compliant' : 'NOT compliant'}`, long: true });
    }
    prs.forEach((pr, i) => {
      const p0 = firstOf(pr.d);
      T.push({ label: `first instability · ${tagOf(pr)} (${dashWord(i, pr)})`, value: p0 ? fmt(vOf(pr, pr.d, p0), 5) : 'none in the sweep', unit: p0 ? `m/s · ${p0.kind}` : '' });
    });
    if (fin(vDiv)) T.push({ label: 'static divergence (k = 0)', value: fmt(vDiv, 5), unit: 'm/s', hl: vDiv <= vTop });
    else if (vDiv === null) T.push({ label: 'static divergence (k = 0)', value: 'none' });
    // Q80: the solver's "frequency jumps near V = ..." on the tile whose speed it questions (not only in the notes)
    const jumpV = (d.warnings || []).flatMap((w) => { const m = String(w).match(/frequency jumps .*? near V = ([\d.,\s]+)/); return m ? m[1].split(/[,\s]+/).filter(Boolean).map(Number).filter(fin) : []; });
    const dV0 = Array.isArray(d.V) && d.V.length > 1 ? Math.abs(Number(d.V[1]) - Number(d.V[0])) || 0 : 0;
    for (const t of T) {
      const v = Number(t.value);
      if (!/^(flutter speed|weak instability|divergence \(root)/.test(t.label) || !fin(v) || !jumpV.some((x) => Math.abs(x - v) <= Math.max(1.5 * dV0, 0.01 * v))) continue;
      t.sub = `${t.sub ? `${t.sub} · ` : ''}roots swap near this speed: refine the speed step to confirm`;
      t.warn = true;
    }
    tiles.append(...T.map(tileEl));
    const rhoTxt = fin(d.density) ? `ρ = ${fmt(d.density, 4)} kg/m³` : Array.isArray(d.density_range) ? `ρ ${fmt(d.density_range[0], 4)} – ${fmt(d.density_range[1], 4)} kg/m³ (${d.sweep || 'path'} sweep)` : '';
    fmeta.textContent = [rhoTxt, `${d.V.length} speeds${vAll.length ? ` ${fmt(Math.min(...vAll), 4)}–${fmt(vTop, 4)} m/s TAS` : ''}`, d.g_struct ? `g_struct ${fmt(d.g_struct, 3)}` : ''].filter(Boolean).join(' · ');
    xHead.hidden = xSeg.hidden = axesOf(d).length < 2;
    clear(xSeg).append(segEl(axesOf(d), ax, (v) => { st.xaxis = v; st.view = null; draw(); }));
    clear(notes);
    notes.hidden = !notesL.length;
    if (notesL.length) {
      const warnN = notesL.filter((x) => x[1]).length;
      notes.classList.toggle('warn', warnN > 0);
      notes.open = !!st.notesOpen;
      const first = notesL[0][0];
      // the closed line keeps the whole first note and every action button (a click on one does not fold the notes)
      const acts = noteActs.map(([t, ti, fn]) => el('button.btn.small', { type: 'button', text: t, title: ti,
        onclick: (ev) => { ev.preventDefault(); ev.stopPropagation(); fn(); } }));
      notes.append(el('summary', {}, el('b', { text: `${notesL.length} note${notesL.length > 1 ? 's' : ''}` }),
        el('span.first', { text: ` — ${first}` }), acts.length ? el('span.nacts', {}, ...acts) : null),
      ...notesL.map(([text, w]) => el('div.note' + (w ? '.warn' : ''), { text })));
    }
    // both plots visible without scrolling: share the height left under the tiles and the notes strip
    const top = plots.getBoundingClientRect().top - main.getBoundingClientRect().top + main.scrollTop;
    const avail = main.clientHeight - top - 12;
    let ph = head ? 230 : Math.max(190, Math.min(340, Math.floor((avail - 2 * 60) / 2)));
    // V31: the line styles in the legend too (the colours name the branches, the styles the variants)
    const shortTag = (it) => tagOf(it).replace(/\s*\([^)]*\)\s*$/, '');
    const styleKey = prs.length ? [items[cur], ...prs].sort((a, b) => items.indexOf(a) - items.indexOf(b))
      .map((p) => ({ name: `${shortTag(p)}${methodRun || p === items[cur] ? '' : ' (pale)'}`, dash: dashOf(p) })) : null;
    pg.setOptions({ limits: lim, legend: nm <= 12, height: ph, styleKey }).setView(vw).render();
    pf.setOptions({ legend: false, height: ph, limits: flim }).setSeries(sf).setView(vw ? { xmin: vw.xmin, xmax: vw.xmax, auto: vw.auto } : null)
      .setMarks([...pts.map((p) => ({ x: markX(d, p), y: p.freq_hz, label: `${short(p)} ${fmt(p.freq_hz, 4)} Hz${lt}`, color: markCol(p) })),
        ...pPts.filter((p) => p.kind !== 'hump').map((p) => ({ x: p._x, y: p.freq_hz, label: p._tag ? `${short(p)} ${fmt(p.freq_hz, 4)} Hz ${p._tag}` : '', color: markCol(p) })),
        ...apAt.filter((a) => !st.hidden[a.n]).map((a) => ({ x: a.x, y: 0, shape: 'ring', color: seriesColor(a.j),
          label: `${a.n}: real root from ${fmt(a.x, 4)}${ax === 'tas' ? ' m/s' : ''}${fin(a.g) ? (a.g < 0 ? ' (stable, not oscillating)' : ' (growing)') : ''}` }))]).render();
    // the boxes have titles, legends and padding: shrink once by what still overflows
    const over = Math.ceil(bf.closest('.plotbox') ? bf.closest('.plotbox').getBoundingClientRect().bottom - main.getBoundingClientRect().top - main.clientHeight + 8 : 0);
    if (!head && over > 0 && ph > 190) {
      ph = Math.max(190, ph - Math.ceil(over / 2));
      pg.setOptions({ height: ph }).render();
      pf.setOptions({ height: ph }).render();
    }
    // keep legend toggles in sync: hiding in V-g hides in V-f and in the mode list
    pg.setOptions({ onToggle: (s) => {
      st.hidden[s.name] = s.hidden;
      pg.series.filter((x) => x.base === s.name).forEach((x) => { x.hidden = s.hidden; });
      pf.series.filter((x) => x.name === s.name || x.base === s.name).forEach((x) => { x.hidden = s.hidden; });
      pg.render(); pf.render(); syncChecks();
    } });
    if (!head) drawModes();
  };
  if (items.length > 1) {
    const mlist = el('div.list');
    items.forEach((it, i) => mlist.append(el('div.item' + (i === cur ? '.active' : ''), {
      title: it.file,
      onclick: () => { cur = i; [...mlist.children].forEach((c, k) => c.classList.toggle('active', k === i)); st.view = null; st.full = false; st.hidden = {}; buildToggles(); draw(); },
    }, label(it), el('div.sub', { text: `${it.file} · ${ptsText(it.d.points)}` }))));
    ctrls.append(el('h4', { text: 'Method' }), mlist);
  } else ctrls.append(el('div.desc', { text: `method: ${label(items[0])}` }));
  if (items.some((it) => partnersOf(it).length)) {
    const c = el('input', { type: 'checkbox', checked: st.cmp !== false });
    c.addEventListener('change', () => { st.cmp = c.checked; draw(); });
    ctrls.append(methodRun ? el('label.chk', { title: 'Draw the other methods of this run on the same axes, dotted / dashed' }, c, 'overlay the other methods')
      : el('label.chk', { title: 'Draw the other loop of this run on the same axes, pale' }, c, 'overlay the other loop (pale)'));
    if (lawText) ctrls.append(el('div.desc.small', { text: `control law: ${lawText}` }));
  }
  const xSeg = el('div.xaxis-seg'), xHead = el('h4', { text: 'x axis' });
  ctrls.append(fmeta, xHead, xSeg);
  const gmin = el('input', { value: st.gmin, placeholder: 'auto' }), gmax = el('input', { value: st.gmax, placeholder: 'auto' });
  gmin.addEventListener('change', () => { st.gmin = gmin.value.trim(); draw(); });
  gmax.addEventListener('change', () => { st.gmax = gmax.value.trim(); draw(); });
  const btn = (text, title, onclick) => el('button.btn.small', { text, title, onclick });
  const ptsChk = el('input', { type: 'checkbox', checked: !!st.points });
  ptsChk.addEventListener('change', () => { st.points = ptsChk.checked; draw(); });
  ctrls.append(
    el('h4', { text: 'Zoom' }),
    el('div.row.gap', {},
      btn('to crossing', 'zoom to the first crossing (or the least damped hump); the branches shown stay as they are', () => {
        const d = items[cur].d, cv = criticalView(d);
        st.view = cv.view;
        const n = namesOf(d)[cv.branch];
        if (n != null && st.hidden[n]) { st.hidden[n] = false; syncChecks(); }
        draw();
      }),
      btn('reset', 'automatic axes', () => { st.view = null; st.full = false; st.gfull = false; st.ffull = false; draw(); }),
      btn('whole sweep', 'every computed speed, also far past the critical points', () => { st.view = null; st.full = true; draw(); })),
    rhint('Drag a box to zoom; double-click resets', 'Drag a box on either plot to zoom (a horizontal drag zooms the speed range only); double-click resets.'),
    el('h4', { text: 'V–g axis' }), ctrlRow('g min', gmin), ctrlRow('g max', gmax),
    el('label.chk', {}, ptsChk, 'show computed speeds (markers)'),
    el('h4', {}, 'Modes ',
      btn('all', 'show every branch', () => setVisible(namesOf(items[cur].d).map((_, j) => j))),
      ' ', btn('none', 'hide every branch', () => setVisible([])),
      ' ', btn('critical', 'branches with a crossing + the 3 least damped', () => setVisible(criticalBranches(items[cur].d, 3)))),
    togBox,
    rhint('◆ = branch with a critical point', '◆ = branch with a critical point. Hover for a linked crosshair. F = flutter, D = divergence, H = hump recovery, U = already unstable at the first speed, W = weak crossing.'));
  // (the file names are under the method names above; one method: in the tooltip of the "method" line)
  buildToggles();
  draw();
}

// ---------------------------------------------------------------- grouped line charts (time / curves)
/** ASE signals carry the loop behind the last ':' ("root.Fz.fsm:closed loop, limited"): [signal, loop]. */
function splitLoop(n) { const m = String(n).match(/^(.*):((?:open|closed) loop.*)$/); return m ? [m[1], m[2]] : [String(n), '']; }
/** An ASE signal in words: a control with its unit is a deflection or a rate, a load its station and component. */
function aseName(n, unit = '') {
  const s = signalName(n);
  if (s.name !== n) return `${s.name}${s.method ? ` (${s.method.split(' ')[0]})` : ''}`;
  if (/^w_?g \[/.test(n)) return 'gust velocity w_g';
  if (unit === 'deg/s' && n.endsWith('_dot')) return `${n.slice(0, -4)}, rate`;
  if (unit === 'deg' && !/_cmd/.test(n)) return `${n.replace(/ \[deg\]$/, '')}, deflection`;
  if (/^N( m)?\/s$/.test(unit) && n.endsWith('_dot')) return `${n.slice(0, -4)}, rate`;
  if (/^N( m)?$/.test(unit) && !/_cmd/.test(n)) return `${n}, ${unit === 'N' ? 'force' : 'moment'}`;
  return n.replace(/ \[[^\]]*\]$/, '');
}
function groupOf(name) { const e = name.match(/^(?:element|element_load):[^:]+/); return e ? e[0] : name.includes(':') ? name.split(':')[0] : name; }

/** Where the applied loads and stores of a transient or ASE time history act: node -> names (ptTag), and the loads by name. */
async function loadPoints(run, d) {
  const ptTag = {}, loadsT = {};
  if (run.model === 'transient' || (run.model === 'ase' && Object.keys(d.series || {}).some((n) => /^F:/.test(n)))) {
    const smT = ((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {};
    for (const [nm, L] of Object.entries(smT.loads || {})) if (L && L.node != null) { (ptTag[L.node] = ptTag[L.node] || []).push(`load “${nm}”`); loadsT[nm] = L; }
    for (const [nm, S0] of Object.entries(smT.stores || {})) if (S0 && S0.node != null) (ptTag[S0.node] = ptTag[S0.node] || []).push(`store “${nm}”`);
    for (const n of Object.keys(d.series || {})) { const sn = signalName(splitLoop(n)[0]); if (sn.node && !ptTag[sn.node]) ptTag[sn.node] = ['response node']; }
  }
  return { ptTag, loadsT };
}

// motion of a response node: translations and rotations have their own chart (one unit on an axis)
const NODE_ROT = /^(acc|vel|disp):n\d+\.r[xyz]/;
const nodeGroup = (n) => { const m = String(n).match(NODE_ROT); return m ? `${m[1]}:rotation` : null; };

/** Legend, chart title and y axis (with its unit) of the time histories of the transient and ASE routes: the same
 *  on the Summary and on the Time tab. Other routes: {}. */
function timeHooks(model, series, units, loadsT, ptTag, lmh) {
  const unitAt = (re, d) => unitOf(Object.keys(series).find((n) => re.test(n)) || '', units) || d;
  const NODEG = {
    acc: ['acceleration at the response nodes', `acceleration [${unitAt(/^acc:n\d+\.u/, 'm/s²')}]`], 'acc:rotation': ['angular acceleration at the response nodes', 'angular acceleration [rad/s²]'],
    vel: ['velocity at the response nodes', 'velocity [m/s]'], 'vel:rotation': ['angular velocity at the response nodes', 'angular velocity [rad/s]'],
    disp: ['displacement at the response nodes', 'displacement [m]'], 'disp:rotation': ['rotation at the response nodes', 'rotation [rad]'] };
  // a chart of one node series names the quantity, the direction and the node
  const oneNode = (names) => (names && names.length === 1 ? signalName(names[0]).name : '');
  return model === 'transient' ? {
    groupOf: (n) => nodeGroup(n) || (lmh ? lmh.groupOf(n) : groupOf(n)),
    labelOf: (n) => {
      const sn = signalName(n);
      if (sn.node) return `node ${sn.node} ${n.split('.').pop()}${ptTag[sn.node] ? ` · ${ptTag[sn.node].join(', ')}` : ''}`;
      const f = n.match(/^F:(.+)$/);
      if (f) return loadsT[f[1]] ? `load “${f[1]}”, node ${loadsT[f[1]].node}` : /\.weight$/.test(f[1]) ? `weight of “${f[1].replace(/\.weight$/, '')}”` : null;
      if (n === 'dnz') return 'Δn_z, load factor increment';
      return lmh ? lmh.labelOf(n) : null;
    },
    titleOf: (g, names) => (NODEG[g] ? oneNode(names) || NODEG[g][0] : g === 'F' ? 'applied loads' : g === 'eta' ? 'modal coordinates η' : g === 'dnz' ? 'load factor' : names.length === 1 && !lmh ? (signalName(names[0]).name !== names[0] ? signalName(names[0]).name : names[0]) : signalName(g).name !== g ? signalName(g).name : g),
    ylabelOf: (g) => (NODEG[g] ? NODEG[g][1] : g === 'dnz' ? `Δn_z [${unitOf('dnz', units) || 'g'}]` : g === 'F' ? `force [${unitOf(Object.keys(series).find((n) => /^F:/.test(n)) || 'F:', units) || 'N'}]` : lmh ? lmh.ylabelOf(g) : signalName(g).name !== g ? `${signalName(g).name} [${unitOf(g, units) || ''}]` : g),
  } : model === 'ase' ? {
    groupOf: (n) => nodeGroup(n) || (lmh ? lmh.groupOf(n) : groupOf(n)),
    labelOf: (n) => {
      const [b, loop] = splitLoop(n), sn = signalName(b), f = b.match(/^F:(.+)$/);
      if (sn.node) return [`node ${sn.node} ${b.split('.').pop()}`, loop].filter(Boolean).join(', ');
      if (f) return loadsT[f[1]] ? `load “${f[1]}”` : /\.weight$/.test(f[1]) ? `weight of “${f[1].replace(/\.weight$/, '')}”` : null;
      if (/^eta/.test(b)) return null;
      // the only series of its chart: its full name (no heading above it in the list)
      return loop && Object.keys(series).filter((q) => splitLoop(q)[0] === b).length > 1 ? loop : aseName(b, units[n]) + (loop ? ` (${loop})` : '');
    },
    titleOf: (g, names) => {
      if (NODEG[g]) return oneNode(names) || NODEG[g][0];
      if (g === 'F') return 'applied loads';
      if (/^eta(d|dd)?$/.test(g)) return `${{ eta: 'modal coordinates η', etad: 'modal velocities η̇', etadd: 'modal accelerations η̈' }[g]}`;
      const loop = names.length === 1 ? splitLoop(names[0])[1] : '';
      return aseName(g, units[names[0]]) + (loop ? ` (${loop})` : '');
    },
    // the title carries the full name; the axis the component of a load and the unit
    ylabelOf: (g) => {
      if (NODEG[g]) return NODEG[g][1];
      const n0 = Object.keys(series).find((n) => n === g || n.startsWith(`${g}:`)) || g, c = g.match(/\.(F[xyz]|M[xyzbt])(?:\.\w+)?$/);
      const u = /^eta/.test(g) ? '' : g === 'F' ? 'N' : unitOf(n0, units);
      return [c ? c[1] : g === 'F' ? 'force' : '', u ? `[${u}]` : ''].filter(Boolean).join(' ');
    },
  } : {};
}

/** One chart per group of series (default group: the name before ':'). Optional hooks for files with known
 *  series (flutter curves): groupOf(name), labelOf(name) (legend), titleOf(group), ylabelOf(group),
 *  extras(group) -> {hlines, marks}. */
/** Net station loads by several methods ("root.Fz.fsm", ".mdm", ".mam", B57): one chart per station and component with
 *  the methods overlaid (FSM solid, MDM dashed, MAM dotted), in N or N·m. */
const LM_RE = /^([^.:]+\.(?:F[xyz]|M[xyzbt]))\.(fsm|mdm|mam)( \((?:up|down)\))?$/;
// a file with every load component of a station (loads_total): the signals of its first station worth a first look
function totalLoadPick(names, S) {
  const first = names.find((n) => /\.Mb\./.test(n) && LM_RE.test(n));
  if (!first) return null;
  const st = first.split('.')[0];
  const own = names.filter((n) => LM_RE.test(n) && n.split('.')[0] === st);
  const size = (c) => Math.max(0, ...own.filter((n) => n.startsWith(`${st}.${c}.`)).map((n) => (S[n] || []).reduce((a, v) => (Number.isFinite(v) ? Math.max(a, Math.abs(v)) : a), 0)));
  const force = ['Fz', 'Fy', 'Fx'].reduce((a, c) => (size(c) > size(a) ? c : a), 'Fz');
  return [force, 'Mb', 'Mt'].flatMap((c) => own.filter((n) => n.startsWith(`${st}.${c}.`)));
}
const LM_NAME = { fsm: 'FSM, force summation', mdm: 'MDM, mode displacement', mam: 'MAM, mode acceleration' };
const LM_DASH = { fsm: {}, mdm: { dash: '7 4' }, mam: { dash: '1.5 3.5', width: 2.2 } };
const LM_LINE = { fsm: 'FSM solid', mdm: 'MDM dashed', mam: 'MAM dotted' };
function loadMethodHooks(names) {
  const meth = new Set(names.map((n) => (n.match(LM_RE) || [])[2]).filter(Boolean));
  const signed = names.some((n) => (n.match(LM_RE) || [])[3]);      // total loads of a gust of either sign: up and down in one chart
  if (meth.size < 2 && !signed) return null;
  const nameOf = (m) => [meth.size > 1 ? LM_NAME[m[2]] : '', m[3] ? `${m[3].slice(2, -1)} gust` : ''].filter(Boolean).join(', ');
  const unitOfComp = (g) => (/\.F[xyz]$/.test(g) ? 'N' : 'N·m');
  return {
    several: meth.size > 1,
    // the line styles of the methods this run wrote (a run with FSM and MDM has no dotted line to name)
    styles: ['fsm', 'mdm', 'mam'].filter((m) => meth.has(m)).map((m) => LM_LINE[m]).join(', '),
    groupOf: (n) => { const m = n.match(LM_RE); return m ? m[1] : groupOf(n); },
    labelOf: (n) => { const m = n.match(LM_RE); return m ? nameOf(m) : null; },
    styleOf: (n) => { const m = n.match(LM_RE); return m ? LM_DASH[m[2]] : {}; },
    ylabelOf: (g) => { const c = String(g).match(/\.(F[xyz]|M[xyzbt])$/); return c ? `${c[1]} [${unitOfComp(g)}]` : g; },   // the title names the station
  };
}

/** Frequency response files: a chart per station load (the methods overlaid) and per motion of a node, constraint
 *  force and enforced motion, with plain names and units; the phase file has degrees on every axis. */
function freqHooks(names, phase) {
  const lm = loadMethodHooks(names);
  const NODE = { disp: ['Displacement', 'm', 'rad'], acc: ['Acceleration', 'm/s²', 'rad/s²'], force: ['Force that drives the motion', 'N', 'N·m'] };
  const parse = (n) => {
    const q = String(n).match(/^(disp|acc|force):n(\d+)\.([ur])([xyz])$/);
    if (q) return { g: `${q[1]}:${q[3]}${q[4]}`, title: `${NODE[q[1]][0]} ${q[3]}${q[4]}`, node: q[2], unit: NODE[q[1]][q[3] === 'u' ? 1 : 2] };
    const r = String(n).match(/^reaction(\d+)\.([fm])([xyz])$/i);
    if (r) return { g: n, title: `Constraint ${r[2].toLowerCase() === 'f' ? 'force F' : 'moment M'}${r[3]} at node ${r[1]}`, unit: r[2].toLowerCase() === 'f' ? 'N' : 'N·m' };
    const l = String(n).match(/^([^.:]+\.([FM])[xyzbt])(?:\.(?:fsm|mdm|mam))?$/);
    return l ? { g: l[1], title: signalName(l[1]).name, unit: l[2] === 'F' ? 'N' : 'N·m' } : null;
  };
  const groupName = (n) => (parse(n) || { g: groupOf(n) }).g;
  const of = (g) => names.filter((n) => groupName(n) === g);
  return {
    several: !!(lm && lm.several), styles: lm ? lm.styles : '',
    groupOf: groupName,
    labelOf: (n) => { const p = parse(n), l = lm ? lm.labelOf(n) : null; return l || (p ? (p.node ? `node ${p.node}` : p.title) : null); },
    styleOf: (n) => (lm ? lm.styleOf(n) : {}),
    titleOf: (g) => { const a = of(g), p = parse(a[0]); return p ? p.title + (p.node && a.length === 1 ? ` of node ${p.node}` : '') : signalName(g).name; },
    ylabelOf: (g) => { const p = parse(of(g)[0]); return phase ? 'phase [deg]' : p ? `amplitude [${p.unit}]` : 'amplitude'; },
  };
}

function groupedCharts(main, ctrls, { x, series, xlabel, ylabel = '', logx = false, logy = false, key, height = 190,
  groupOf: gOf = groupOf, labelOf = null, titleOf = null, ylabelOf = null, extras = null, styleOf = null, order = null, limWords = 'actuator limits' }) {
  const names = order ? order(Object.keys(series)) : Object.keys(series);
  const st = R.sub[key] || (R.sub[key] = { hidden: {} });
  const groups = [];
  for (const n of names) { const g = gOf(n); let G = groups.find((q) => q.name === g); if (!G) groups.push(G = { name: g, names: [] }); G.names.push(n); }
  // load signals by their meaning ("root.Fz.fsm" -> "Root shear Fz (FSM)"), other names as written
  const nice = (n) => { const sn = signalName(n); return sn.name !== n ? `${sn.name}${sn.method ? ` (${sn.method.split(' ')[0]})` : ''}` : n; };
  // the axis of a station load: component and unit (its title names the station); a known signal gets its unit
  const axis = (g) => { const m = String(g).match(LOAD_RE), u = unitOf(g); return m ? `${m[2]} [${m[2][0] === 'F' ? 'N' : 'N·m'}]` : u && signalName(g).name !== g ? `${nice(g)} [${u}]` : nice(g); };
  // a response with and without the actuator limits: "flap" beside "flap:limited"
  const limPair = (G, n) => (n === `${G.name}:limited` && G.names.includes(G.name) ? `with ${limWords}` : n === G.name && G.names.includes(`${n}:limited`) ? 'without limits' : '');
  // a response with and without the nonlinear elements: "root.Mx" beside "root.Mx:linear"
  const linPair = (G, n) => (n === `${G.name}:linear` ? 'linear model' : n === G.name && G.names.includes(`${n}:linear`) ? 'with the nonlinear elements' : '');
  const lab = (G, n) => (labelOf && labelOf(n) != null ? labelOf(n) : G.names.length > 1 ? limPair(G, n) || linPair(G, n) || n.split(':').slice(1).join(':') || n
    : [nice(n.split(':')[0]), n.split(':').slice(1).join(':')].filter(Boolean).join(' · '));
  // modal-coordinate groups of the time histories get their meaning, not the bare file prefix
  const GROUP_TITLE = { eta: 'η · modal coordinates', etadd: 'η̈ · modal accelerations', etad: 'η̇ · modal velocities', F: 'F · modal forces' };
  const gTitle = (G) => (titleOf ? titleOf(G.name, G.names) : GROUP_TITLE[G.name] || nice(G.name));
  const plotsBox = el('div.plots'); main.append(plotsBox);
  // colours: within a chart by series; charts of one series each get their own colour after those
  const singles = groups.filter((G) => G.names.length === 1);
  const base = Math.max(0, ...groups.filter((G) => G.names.length > 1).map((G) => G.names.length));
  // ASE: the open loop, the closed loop and the loop with actuator limits keep their colour in every chart
  const LOOPS = ['open loop', 'closed loop', 'closed loop, limited'];
  const colorOf = (n) => { const G = groups.find((q) => q.names.includes(n)); if (G.names.length > 1 && new Set(G.names.map((q) => splitLoop(q)[0])).size === 1 && LOOPS.includes(splitLoop(n)[1])) return seriesColor(LOOPS.indexOf(splitLoop(n)[1])); return seriesColor(G.names.length > 1 ? G.names.indexOf(n) : base + singles.indexOf(G)); };
  // single signals first, then each group under its heading (a single signal listed after a group would read as part
  // of it); the charts follow the same order as the list, so loads come before the modal coordinates
  const tgroups = titleOf ? groups : [...groups.filter((G) => G.names.length === 1), ...groups.filter((G) => G.names.length > 1)];
  let plots = [];
  // x window shared by every chart of the stack (B22): a drag on one chart zooms x on all of them, double-click resets
  const xv = () => (st.xwin ? { xmin: st.xwin[0], xmax: st.xwin[1] } : null);
  let syncWin = () => {};
  const setWin = (w, from = null, fv = null) => {
    st.xwin = w && Number.isFinite(w[0]) && Number.isFinite(w[1]) && w[1] > w[0] ? w : null;
    for (const p of plots) p.setView(p === from && fv ? fv : xv()).render();
    syncWin();
  };
  const draw = () => {
    for (const p of plots) p.destroy();
    clear(plotsBox); plots = [];
    for (const G of tgroups) {
      const vis = G.names.filter((n) => !st.hidden[n]);
      if (!vis.length) continue;
      const title = titleOf ? titleOf(G.name, G.names) : G.names.length > 1 ? gTitle(G) : lab(G, G.names[0]);   // the legend counts the series
      const box = plotBox(plotsBox, title);
      // y label of this chart: its quantity (the file's common y label only when there is one chart)
      const yl = ylabelOf ? ylabelOf(G.name) : G.names.length > 1 || G.name !== G.names[0] || groups.length > 1 || !ylabel ? axis(G.name) : ylabel;
      const p = new Plot(box, { height, xlabel, ylabel: yl, logx, logy, legend: G.names.length > 1, padX: false, robust: true, zoom: true,
        onZoom: (v) => setWin(v && Number.isFinite(v.xmin) ? [v.xmin, v.xmax] : null, p, v) });
      p.setSeries(vis.map((n) => ({ name: lab(G, n), x, y: series[n], color: colorOf(n), ...(styleOf ? styleOf(n) : {}) })));
      if (st.xwin) p.setView(xv());
      const ex = extras ? extras(G.name) : null;
      if (ex && ex.hlines) p.setHLines(ex.hlines);
      if (ex && ex.marks) p.setMarks(ex.marks);
      p.render();
      plots.push(p);
    }
    linkPlots(plots);
    if (!plots.length) plotsBox.append(el('div.empty-note', { text: 'all series hidden' }));
  };
  onCleanup(() => plots.forEach((p) => p.destroy()));
  const tog = el('div.series-toggles');
  for (const G of tgroups) {
    // a heading only over several series, or when it says more than the one series' own label (no "FSI" over "FSI")
    if (G.names.length > 1 || (titleOf && gTitle(G) !== lab(G, G.names[0]))) tog.append(el('div.small.dim', { style: { marginTop: '4px' }, text: gTitle(G) }));
    for (const n of G.names) {
      const c = el('input', { type: 'checkbox', checked: !st.hidden[n] });
      c.addEventListener('change', () => { st.hidden[n] = !c.checked; draw(); });
      tog.append(el('label', {}, c, el('span.sw', { style: { background: colorOf(n) } }), lab(G, n)));
    }
  }
  const allBtn = el('button.btn.small', { text: 'all', onclick: () => { st.hidden = {}; for (const c of $$('input', tog)) c.checked = true; draw(); } });
  const noneBtn = el('button.btn.small', { text: 'none', onclick: () => { for (const n of names) st.hidden[n] = true; for (const c of $$('input', tog)) c.checked = false; draw(); } });
  // the same x window typed in, for every chart (a long record of many cycles cannot be read whole)
  const xs = (x || []).filter(Number.isFinite), xLo = xs.length ? Math.min(...xs) : 0, xHi = xs.length ? Math.max(...xs) : 1;
  if (xs.length > 50 && !logx) {
    const unit = (String(xlabel).match(/\[([^\]]+)\]/) || [])[1] || '';
    const qn0 = String(xlabel).replace(/\s*\[[^\]]*\]/, '') || 'x', qn = qn0 === 't' ? 'Time' : qn0;
    const fIn = el('input', { type: 'number', step: 'any', style: { width: '6.5em' } }), tIn = el('input', { type: 'number', step: 'any', style: { width: '6.5em' } });
    syncWin = () => { fIn.value = st.xwin ? fmt(st.xwin[0], 5) : ''; tIn.value = st.xwin ? fmt(st.xwin[1], 5) : ''; fIn.placeholder = fmt(xLo, 4); tIn.placeholder = fmt(xHi, 4); };
    const apply = () => { const a = fIn.value === '' ? xLo : Number(fIn.value), b = tIn.value === '' ? xHi : Number(tIn.value); setWin(a <= xLo && b >= xHi ? null : [a, b]); };
    fIn.addEventListener('change', apply); tIn.addEventListener('change', apply);
    const last = el('button.btn.small', { text: 'last 10 %', title: `Show the last tenth of the record (${fmt(xHi - 0.1 * (xHi - xLo), 4)} to ${fmt(xHi, 4)} ${unit})`, onclick: () => setWin([xHi - 0.1 * (xHi - xLo), xHi]) });
    const whole = el('button.btn.small', { text: 'whole', title: 'Show the whole record', onclick: () => setWin(null) });
    ctrls.append(el('h4', { text: `${qn} shown` }),
      el('div.row.gap', {}, fIn, 'to', tIn, unit || ''),
      // the last tenth is for a time record (settled LCO, final state); a speed or frequency axis has only "whole"
      el('div.row', { style: { marginTop: '4px' } }, ...(qn0 === 't' ? [last, ' '] : []), whole),
      el('div.desc.small', { text: `Or drag on a chart: every chart follows. Double-click a chart for the whole ${qn0 === 't' ? 'record' : 'range'}.` }));
    syncWin();
  }
  ctrls.append(el('h4', {}, 'Series ', allBtn, ' ', noneBtn), tog);
  draw();
  // time cursor driven from outside (3-D transient player)
  return { setCursor: (t) => { for (const p of plots) p.showCursor(t); } };
}

/** 3-D transient response: aero boxes (and structure) deformed by sum_i eta_i(t) * shape_i, with a time
 *  slider / player, the gust front, a colour map of w(t) and a linked cursor in the time plots.
 *  Needs modes.txt with shape_scale / aero_scale (physical shapes) and eta:<mode> series. */
async function transient3D(run, d, box, ctrls, charts, marks = []) {
  if (!run.files.includes('modes.txt')) return null;
  const md = await getJson(run, 'modes.txt').catch(() => null);
  if (!md) return null;
  const mesh = run.files.includes('aero_mesh.txt') ? await getJson(run, 'aero_mesh.txt').catch(() => null) : null;
  const S = d.series || {};
  const aeroNames = md.aero_names || md.labels;
  const hasAero = !!(mesh && md.aero_h && md.aero_scale);
  const iA = hasAero ? aeroNames.map((n) => S[`eta:${n}`]) : [];
  const iS = md.shape_scale ? md.labels.map((n) => S[`eta:${n}`]) : [];
  const useAero = hasAero && iA.some(Boolean);
  const useStruct = !!md.shape_scale && iS.some(Boolean);
  if (!useAero && !useStruct) return null;
  const T = d.t, nt = T.length;
  // a discrete gust has a front to draw; continuous turbulence (U_sigma) fills the whole field: no front line
  const isGust = !(d.meta && d.meta.U_sigma !== undefined) && (run.model === 'gust' || !!(d.meta && Number(d.meta.H) > 0) || !!(d.series || {})['wg [m/s]']);
  const st = R.sub.trans || (R.sub.trans = { i: 0, play: false, speed: 1, mag: 0, aero: true, struct: true, mirror: false, front: isGust });
  st.i = Math.min(st.i, nt - 1);
  // physical w at box corners for time index k (aero), u at nodes (structure)
  const aeroW = (k) => {
    const N = mesh.corners.length, w = Array.from({ length: N }, () => [0, 0, 0, 0]);
    iA.forEach((eta, m) => {
      if (!eta) return;
      const c = eta[k] * md.aero_scale[m], H = md.aero_h[m];
      if (!c) return;
      for (let b = 0; b < N; b++) { const h = H[b]; const o = w[b]; o[0] += c * h[0]; o[1] += c * h[1]; o[2] += c * h[2]; o[3] += c * h[3]; }
    });
    return w;
  };
  const structU = (k) => {
    const Nn = md.nodes.length, u = Array.from({ length: Nn }, () => [0, 0, 0]);
    iS.forEach((eta, m) => {
      if (!eta) return;
      const c = eta[k] * md.shape_scale[m], U = md.shapes[m];
      if (!c) return;
      for (let i = 0; i < Nn; i++) { u[i][0] += c * U[i][0]; u[i][1] += c * U[i][1]; u[i][2] += c * U[i][2]; }
    });
    return u;
  };
  // peak |w| over time (sampled) -> colour scale and auto magnification
  const pts0 = useAero ? mesh.corners.flat() : md.nodes;
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const p of pts0) for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], p[k]); hi[k] = Math.max(hi[k], p[k]); }
  const L = Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) || 1;
  let wmax = 0, kPk = 0;
  const step = Math.max(1, Math.floor(nt / 150));
  for (let k = 0; k < nt; k += step) {
    const w0 = wmax;
    if (useAero) { for (const r of aeroW(k)) for (const x of r) wmax = Math.max(wmax, Math.abs(x)); }
    else for (const r of structU(k)) wmax = Math.max(wmax, Math.abs(r[2]));
    if (wmax > w0) kPk = k;
  }
  // refine the sampled peak frame over its neighbours (E1: "peak" goes to the frame whose |w| the note quotes)
  { const wAt = (k) => { let m = 0; if (useAero) { for (const r of aeroW(k)) for (const x of r) m = Math.max(m, Math.abs(x)); } else for (const r of structU(k)) m = Math.max(m, Math.abs(r[2])); return m; };
    let best = wmax;
    for (let k = Math.max(0, kPk - step + 1); k < Math.min(nt, kPk + step); k++) { const m = wAt(k); if (m > best) { best = m; kPk = k; } }
    wmax = best; }
  // marked nodes (loads, stores, response nodes): node numbers are the 1-based positions of modes.txt, which holds no FE
  // ids, so an imported FE model (own node ids) gets no marks rather than marks on the wrong nodes
  // the transient route names nodes by their FE id (transient.find_node: node_ids, else the 1-based position);
  // modes.txt carries the ids (node_ids) -> position. An older imported run without ids gets no marks.
  const IMPORTED = /^(nastran|ansys|openradioss|openradioss_eig|calculix|abaqus|unv|gmsh|stl|geometry|step|modal|op2|pch)/i;
  const ids = Array.isArray(md.node_ids) && md.node_ids.length === (md.nodes || []).length ? md.node_ids.map(Number) : null;
  const markOk = marks.length && Array.isArray(md.nodes) && (ids || !IMPORTED.test(String(md.structure || run.structure || '')));
  const markPts = markOk ? marks.map((m) => ({ ...m, j: ids ? ids.indexOf(m.id) : m.id - 1 })).filter((m) => m.j >= 0 && m.j < md.nodes.length) : [];
  wmax = wmax || 1;
  // a deflection larger than the model (a diverging response above the flutter speed) is drawn scaled down: at x1 the
  // view would frame metres of motion around a wing that is then a dot
  const magR = 0.12 * L / wmax;
  const autoMag = magR >= 1 ? Math.round(magR) : Number(magR.toPrecision(1));
  // E1: a magnification the user did not set follows this record's auto value (switching files kept the first one's)
  if (!st.mag || st.mag === st.magAuto) st.mag = autoMag;
  st.magAuto = autoMag;
  const sym = mesh ? String(mesh.symmetry || 'none') : 'none';
  const V = d.meta && Number(d.meta.V), x0 = d.meta && Number(d.meta.x_gust0 || 0), Hg = d.meta && Number(d.meta.H);
  const wg = S['wg [m/s]'];

  const v3 = new View3D(box, { export: true, wheelGate: true, onHover: (f) => f.data || '' });
  onCleanup(() => v3.destroy());
  const cb = colorbar(); box.append(cb.el);
  cb.set(-wmax, wmax, 'w [m] (normal displacement)', 'div', (x) => fmt(x, 3));

  const build = (k) => {
    const faces = [], lines = [], points = [], labels = [];
    const a = st.mag;
    const signs = st.mirror ? [1, -1] : [1];
    const W = useAero && st.aero ? aeroW(k) : null;
    const U = useStruct && st.struct ? structU(k) : null;
    for (const sg of signs) {
      const ysg = (p) => [p[0], sg * p[1], p[2]];
      const hs = sg < 0 && /^anti/i.test(sym) ? -1 : 1;
      if (W) {
        mesh.corners.forEach((c, b) => {
          const w = W[b];
          const pts = c.map((p, j) => ysg([p[0], p[1], p[2] + hs * a * w[j]]));
          const wm = (w[0] + w[1] + w[2] + w[3]) / 4;
          faces.push({ pts, fill: diverging(wm / wmax), stroke: 'rgba(18,40,32,0.25)', lineWidth: 0.5, shade: true, alpha: 0.95,
            data: `panel ${b + 1} (${mesh.surfaces[mesh.surface_id[b]] || ''})  w = ${fmt(wm, 4)} m` });
        });
      }
      if (U) {
        const P = md.nodes.map((p, i) => ysg([p[0] + a * U[i][0], p[1] + a * U[i][1], p[2] + a * U[i][2]]));
        for (const q of md.quads || []) faces.push({ pts: q.map((i) => P[i]), fill: '#9fbfd6', stroke: '#3f6f91', lineWidth: 0.6, shade: true, alpha: W ? 0.5 : 0.95 });
        for (const t of md.tris || []) faces.push({ pts: t.map((i) => P[i]), fill: '#9fbfd6', stroke: '#3f6f91', lineWidth: 0.5, shade: true, alpha: 0.9 });
        for (const [i, j] of md.edges || []) lines.push({ a: P[i], b: P[j], color: '#3f6f91', width: 3, bias: 0.05 });
        if (!md.quads && !md.tris && !md.edges) P.forEach((p) => points.push({ p, color: '#3f6f91', r: 2.5 }));
      }
    }
    // loads / stores / response nodes at their deformed position (the structure's motion, drawn or not)
    if (markPts.length) {
      const Um = md.shape_scale && iS.some(Boolean) ? structU(k) : null;
      for (const m of markPts) {
        const p0 = md.nodes[m.j], u = Um ? Um[m.j] : [0, 0, 0];
        const p = [p0[0] + a * u[0], p0[1] + a * u[1], p0[2] + a * u[2]];
        const isLoad = /load|store/.test(m.text);
        points.push({ p, color: isLoad ? '#b84d48' : '#2f6fb0', r: 5 });
        labels.push({ p, text: m.text, color: isLoad ? '#8a2f2a' : '#24548a', dx: 8, dy: -8 });
      }
    }
    // gust front (x = x0 + V t) and tail (x0 + V t - 2H) when they are over the model
    if (isGust && st.front && Number.isFinite(V) && V > 0) {
      const yl = st.mirror ? -hi[1] : lo[1], yh = hi[1];
      for (const [xf, colr] of [[x0 + V * T[k], '#b84d48'], ...(Hg > 0 ? [[x0 + V * T[k] - 2 * Hg, "#4a7bb8"]] : [])]) {
        if (xf >= lo[0] - 0.05 * L && xf <= hi[0] + 0.05 * L) lines.push({ a: [xf, yl, lo[2]], b: [xf, yh, lo[2]], color: colr, width: 2, dash: [6, 4] });
      }
    }
    return { faces, lines, points, labels };
  };
  // fit the whole motion (B74): the current frame, the largest deflection and ~24 frames over the record, at the
  // magnification in use, so that the model does not leave the view while it plays
  const scenePts = (sc) => [...sc.faces.flatMap((f) => f.pts), ...sc.lines.flatMap((l) => [l.a, l.b]), ...sc.points.map((q) => q.p), ...sc.labels.map((l) => l.p)];
  const envelope = (k) => {
    const ks = new Set([k, kPk]);
    for (let j = 0; j < nt; j += Math.max(1, Math.floor(nt / 24))) ks.add(j);
    ks.add(nt - 1);
    return [...ks].flatMap((kk) => scenePts(build(kk)));
  };
  let fitted = false;
  const slider = el('input', { type: 'range', min: 0, max: nt - 1, step: 1, value: st.i, style: { width: '100%' } });
  const tl = el('span.mono.small');
  const show = (k) => {
    st.i = k;
    v3.setScene(build(k));
    if (!fitted) { v3.refit(envelope(k)); fitted = true; }     // what is drawn (mirrored half too, B04 / B56) over the whole motion
    v3.overlay.textContent = `t = ${fmt(T[k], 4)} s` + (wg ? ` · w_g = ${fmt(wg[k], 4)} m/s` : '') + ` · displacement ×${st.mag}`;
    v3.render();
    slider.value = k; tl.textContent = `${fmt(T[k], 4)} / ${fmt(T[nt - 1], 4)} s`;
    if (charts) charts.setCursor(T[k]);
  };
  slider.addEventListener('input', () => { st.play = false; playBtn.textContent = '▶ Play'; show(Number(slider.value)); });
  // player: real time x speed
  let raf = 0, tw0 = 0, ts0 = 0;
  const tick = (now) => {
    if (!st.play) return;
    const tt = ts0 + (now - tw0) / 1000 * st.speed;
    let k = st.i;
    while (k < nt - 1 && T[k + 1] <= tt) k++;
    if (k >= nt - 1) { k = nt - 1; st.play = false; playBtn.textContent = '▶ Play'; }
    show(k);
    if (st.play) raf = requestAnimationFrame(tick);
  };
  onCleanup(() => cancelAnimationFrame(raf));
  const playBtn = el('button.btn.small', { text: '▶ Play' });
  playBtn.addEventListener('click', () => {
    st.play = !st.play; playBtn.textContent = st.play ? '❚❚ Pause' : '▶ Play';
    if (st.play) { if (st.i >= nt - 1) st.i = 0; tw0 = performance.now(); ts0 = T[st.i]; raf = requestAnimationFrame(tick); }
  });
  const mag = el('input', { type: 'number', value: st.mag, min: 0, step: 'any', style: { width: '6em' } });
  mag.addEventListener('change', () => { st.mag = Math.max(0, Number(mag.value) || autoMag); fitted = false; show(st.i); });
  const chk = (key, label, disabled) => {
    const c = el('input', { type: 'checkbox', checked: st[key], disabled });
    c.addEventListener('change', () => { st[key] = c.checked; if (key !== 'front') fitted = false; show(st.i); });
    return el('label.chk', {}, c, label);
  };
  // E1: "peak |w|" jumps to the frame of the largest drawn deflection (the Peak |w| of the note); a load factor
  // series (maneuver n_z) gets its own button: the largest change from the start
  const go = (k) => { st.play = false; playBtn.textContent = '▶ Play'; show(k); };
  const peakBtn = el('button.btn.small', { text: 'peak |w|', title: `Frame of the largest deflection drawn: |w| = ${fmt(wmax, 4)} m at t = ${fmt(T[kPk], 4)} s`, onclick: () => go(kPk) });
  const nzKey = Object.keys(S).find((n) => /^n_?z\b/.test(n));
  const nzPk = nzKey ? (() => { const y = S[nzKey]; let k = 0; y.forEach((v, i) => { if (Math.abs(v - y[0]) > Math.abs(y[k] - y[0])) k = i; }); return k; })() : -1;
  const nzBtn = nzKey ? el('button.btn.small', { text: `peak ${nzKey}`, title: `Frame of the largest change of ${nzKey} from the start: ${fmt(Math.abs(S[nzKey][nzPk]) < 1e-9 ? 0 : S[nzKey][nzPk], 4)} at t = ${fmt(T[nzPk], 4)} s`, onclick: () => go(nzPk) }) : null;
  ctrls.append(el('h4', { text: '3-D response' }),
    el('div.row.gap.wrap', {}, playBtn, peakBtn, nzBtn, selectEl([[0.1, '×0.1'], [0.25, '×0.25'], [0.5, '×0.5'], [1, 'real time'], [2, '×2'], [4, '×4']], st.speed, (v) => { st.speed = Number(v); tw0 = performance.now(); ts0 = T[st.i]; })),
    slider, tl,
    ctrlRow('magnify', mag),
    el('div.row.gap.wrap', {}, chk('aero', 'aero panels', !useAero), chk('struct', 'structure', !useStruct), chk('mirror', `mirror (${sym})`), isGust ? chk('front', 'gust front') : null),
    el('div.row.gap', {}, fitButton(v3, () => { fitted = false; show(st.i); })),
    markPts.length ? el('div.desc.small', { text: 'Red points: where a load or a store acts; blue: response nodes (the acceleration / velocity / displacement series).' })
      : marks.length ? el('div.desc.small', { text: 'Load and response nodes are not marked: this run\'s modes.txt has no node ids of the FE model (run it again to get them).' }) : '',
    el('div.desc', { text: `Deformation = Σ η_i(t)·φ_i (physical, ×${autoMag} auto magnification).${isGust ? ` Red dashed line: gust front x0 + V·t${Hg > 0 ? '; blue: end of the gust (2H behind)' : ''}.` : ''} Peak |w| = ${fmt(wmax, 4)} m.` }));
  show(st.i);
  return { show };
}

/** Card with the animated GIFs (figures/anim_*.gif) written by the run for `stems` (e.g. 'gust'). */
function animCard(run, stems, title, note) {
  const gifs = (run.figures || []).filter((f) => stems.some((s) => f === `figures/anim_${s}.gif`));
  if (!gifs.length) return null;
  const card = el('div.card.anim-card', {}, el('h4', { text: title }));
  const row = el('div.anim-row');
  for (const f of gifs) {
    const cap = f.replace(/^figures\//, '');
    row.append(el('figure', { onclick: () => showLightbox(fpath(run, f), cap), title: 'click to enlarge' },
      el('img', { src: fileUrl(fpath(run, f)) + `&t=${Math.round(run.mtime)}`, alt: cap }), el('figcaption', { text: cap })));
  }
  card.append(row);
  if (note) card.append(Array.isArray(note) ? rhint(note[0], note[1]) : el('div.desc', { text: note }));
  return card;
}

/** Spanwise load distribution (spanload_<name>.txt): envelope max/min + the distribution at the cursor time. */
/** The GAF table Q_ij(k) (B76): gaf_table.txt read back, one entry Q_ij picked by row i (force on mode i) and
 *  column j (motion of mode j, or the gust column), Re and Im over the reduced frequency k. */
function parseGaf(txt) {
  const out = { k: [], Q: [], g: [], mach: null, bref: null, nm: null };
  const num = /([-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?|nan|inf)\s*([-+]\s*(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?|[-+]nan|[-+]inf)j/gi;
  const cx = (line) => [...line.matchAll(num)].map((m) => [Number(m[1]), Number(m[2].replace(/\s+/g, ''))]);
  for (const raw of txt.split(/\r?\n/)) {
    const line = raw.trim();
    if (!line) continue;
    if (line.startsWith('#')) {
      const m = line.match(/M=([^\s]+)\s+bref=([^\s]+)\s+nm=(\d+)/);
      if (m) { out.mach = Number(m[1]); out.bref = Number(m[2]); out.nm = Number(m[3]); }
      continue;
    }
    const mk = line.match(/^k\s*=\s*([-+.\deE]+)/);
    if (mk) { out.k.push(Number(mk[1])); out.Q.push([]); out.g.push(null); continue; }
    if (!out.k.length) continue;
    if (/^gust:/.test(line)) { out.g[out.g.length - 1] = cx(line); continue; }
    const row = cx(line);
    if (row.length) out.Q[out.Q.length - 1].push(row);
  }
  return out;
}
async function gafPanel(run, res, main) {
  const txt = await api.text(fpath(run, 'gaf_table.txt'));
  const G = parseGaf(txt);
  if (!G.k.length || !G.Q[0].length) { main.append(el('div.desc', { text: 'gaf_table.txt has no readable table.' })); return; }
  const md = run.files.includes('modes.txt') ? await getJson(run, 'modes.txt').catch(() => null) : null;
  const fr = (md && md.freq_hz) || (res.summary && res.summary.frequencies_hz) || [];
  const labs = (md && Array.isArray(md.labels)) ? md.labels : [];
  const nr = G.Q[0].length, nc = G.Q[0][0].length;
  const hasG = G.g.some((r) => r && r.length);
  const modeName = (i) => {
    const l = labs[i] ? String(labs[i]) : '';
    const f = typeof fr[i] === 'number' ? `${fmt(fr[i], 4)} Hz` : '';
    return `mode ${i + 1}${l && !/^mode \d+$/i.test(l) ? ` ${l}` : ''}${f ? ` (${f})` : ''}`;
  };
  const colName = (j) => (j === 'gust' ? 'gust (per unit w_g / U)' : j < (G.nm || nr) ? modeName(j) : `control column ${j + 1 - (G.nm || nr)}`);
  const st = R.sub.gaf || (R.sub.gaf = { i: 0, j: 0 });
  if (st.i >= nr) st.i = 0;
  if (st.j !== 'gust' && st.j >= nc) st.j = 0;
  if (st.j === 'gust' && !hasG) st.j = 0;
  const bar = el('div.gafpick');
  const box = el('div');
  main.append(el('div.desc.small', { text: `Q_ij = generalized aerodynamic force on mode i per unit dynamic pressure q and unit motion η_j of mode j (force on mode i = q · Q_ij · η_j)` +
    `${typeof G.mach === 'number' ? ` · Mach ${fmt(G.mach, 4)}` : ''}${typeof G.bref === 'number' ? ` · b_ref ${fmt(G.bref, 4)} m (k = ωb/U)` : ''} · ${G.k.length} reduced frequencies.` }), bar, box);
  const draw = () => {
    clear(box);
    const pick = (k) => (st.j === 'gust' ? (G.g[k] || [])[st.i] : ((G.Q[k] || [])[st.i] || [])[st.j]);
    const re = G.k.map((_, k) => { const v = pick(k); return v ? v[0] : null; });
    const im = G.k.map((_, k) => { const v = pick(k); return v ? v[1] : null; });
    const sub = st.j === 'gust' ? `${st.i + 1}g` : nr > 9 || nc > 9 ? `${st.i + 1},${st.j + 1}` : `${st.i + 1}${st.j + 1}`;
    const p = newPlot(plotBox(box, `Q_${sub}(k): force on ${modeName(st.i)} from ${st.j === 'gust' ? 'the gust' : `motion of ${colName(st.j)}`}`),
      { height: 260, xlabel: 'reduced frequency k = ωb/U', ylabel: `Q_${sub}`, padX: false, legend: true });
    const gu = st.j === 'gust';
    p.setSeries([{ name: gu ? 'Re Q (in phase with the gust at x_0)' : 'Re Q (stiffness, in phase)', x: G.k, y: re, color: seriesColor(0) },
      { name: gu ? 'Im Q (90° ahead)' : 'Im Q (damping, 90° ahead)', x: G.k, y: im, color: seriesColor(1) }]).setHLines([{ y: 0 }]).render();
  };
  const iOpts = Array.from({ length: nr }, (_, i) => [i, modeName(i)]);
  const jOpts = [...Array.from({ length: nc }, (_, j) => [j, colName(j)]), ...(hasG ? [['gust', colName('gust')]] : [])];
  bar.append(el('label', {}, el('span', { text: 'force on (row i) ' }), selectEl(iOpts, st.i, (v) => { st.i = Number(v); draw(); })),
    el('label', {}, el('span', { text: 'from motion of (column j) ' }), selectEl(jOpts, st.j, (v) => { st.j = v === 'gust' ? 'gust' : Number(v); draw(); })));
  draw();
}

/** The load set for the FE program of a static trim (loads_set_*.bdf / .inp of loads_output), one click to read or
 *  download it; without it, how to get it (an FE structure only: the set needs the nodal masses). */
function loadSetCard(run, res, main) {
  const sm = res.summary || {}, ln = sm.loads_net && typeof sm.loads_net === 'object' ? sm.loads_net : null;
  const sets = (run.other_files || []).map((o) => o.file).filter((f) => /^loads_set_.*\.(bdf|inp|dat|nas)$/i.test(String(f)));
  const card = el('div.card.rheadline', {}, el('div.rhl-head', {}, el('h4', { text: 'Load set for the finite-element program' })));
  if (sets.length) {
    const nas = sets.some((f) => /\.(bdf|dat|nas)$/i.test(f));
    card.append(el('div.desc.small.cnote', { text: `Net load at every grid of the structure: the air load moved onto the grids by the spline plus the inertia of the trimmed accelerations` +
      ` (mass from ${ln && ln.mass_source ? ln.mass_source : 'the structure'}). ${nas ? 'Nastran FORCE / MOMENT cards' : 'CalculiX *CLOAD cards'} in the deck's grid ids, axes and units, for a static run of the FE model;` +
      ' the inertia is in the cards, so add no GRAV card. The station loads above labelled “load carried by the structure” are the loads of this set.' }),
    el('div.row.gap', { style: { margin: '6px 0' } }, ...sets.flatMap((f) => [
      el('button.btn.small', { text: `Open ${f}`, title: 'Show the cards in the Files view', onclick: () => showView('files', { file: f }) }),
      el('a.small', { href: fileUrl(fpath(run, f)) + '&download=1', download: f, text: 'download' })]),
      ...(ln && typeof ln.file === 'string' && run.files.includes(ln.file)
        ? [el('button.btn.small', { text: `Station loads and balance: ${ln.file}`, onclick: () => showView('tables', { tables: { file: ln.file, table: 0 } }) })] : [])));
    main.append(card);
    return;
  }
  // no set: only worth saying for a structure with nodal masses (the root cut holds their inertia)
  if (!/inertia/i.test(String(sm.root_loads_note || '')) || ln) return;
  card.append(el('div.desc.small.cnote', { text: 'This run wrote no load set. Switch on “Write the FE load set (net loads)” in Trim conditions (Loads output) and run again: the set holds the net load at every grid, for a static run of the FE model.' }));
  main.append(card);
}

/** Nodal loads of a load case (B51): arrows at the structural nodes (aero loads by the spline transpose) and the
 *  resultants of the boxes against those of the nodes, with units. */
async function nodalLoadsCard(run, res, main) {
  const d = await getJson(run, 'nodal_loads.txt').catch(() => null);
  if (!d || !(d.xyz || []).length || !(d.F || []).length) return;
  const md = run.files.includes('modes.txt') ? await getJson(run, 'modes.txt').catch(() => null) : null;
  const P = d.xyz, F = d.F;
  const fmag = F.map((f) => Math.hypot(f[0], f[1], f[2]));
  const mmag = F.map((f) => (f.length >= 6 ? Math.hypot(f[3], f[4], f[5]) : 0));
  const fmax = Math.max(...fmag, 0), mmax = Math.max(...mmag, 0);
  const lo = [0, 1, 2].map((c) => Math.min(...P.map((p) => p[c]))), hi = [0, 1, 2].map((c) => Math.max(...P.map((p) => p[c])));
  const L = Math.max(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) || 1;
  const sc = fmax > 0 ? 0.25 * L / fmax : 0;
  const ib = fmag.indexOf(fmax);
  const sumF = [0, 1, 2].map((c) => F.reduce((a, f) => a + f[c], 0));
  const meta = d.meta || {}, ck = d.check || {};
  const card = el('div.card.rnodal', {}, el('h4', { text: 'Nodal loads on the structure · nodal_loads.txt' }),
    el('div.desc.small', { text: `${P.length} nodes, aerodynamic loads only (inertia relief is not in them) by the spline transpose, ${meta.frame || 'aero axes, SI'}` +
      `${typeof meta.nz === 'number' ? ` · nz ${fmt(meta.nz, 4)}` : ''}${typeof meta.q === 'number' ? ` · q ${fmt(meta.q, 4)} Pa` : ''}. ` +
      `Arrow = force at the node, the longest ${fmt(fmax, 4)} N at node ${d.id ? d.id[ib] : ib + 1} (${P[ib].map((v) => fmt(v, 3)).join(', ')}) m; blue up, red down.` +
      `${mmax > 0 ? ` Nodal moments up to ${fmt(mmax, 4)} N·m are in the file, not drawn.` : ''}` }));
  // Q48: the load deck written for the FE solver is the product of this run: one click to read it
  const deck = typeof (res.summary || {}).cload_file === 'string' ? baseName(res.summary.cload_file) : '';
  if (deck && (run.other_files || []).some((o) => o.file === deck)) {
    card.append(el('div.row.gap', { style: { margin: '6px 0' } },
      el('button.btn.small', { text: `Open the load deck ${deck}`, title: 'Show the written load cards in the Files view', onclick: () => showView('files', { file: deck }) }),
      el('a.small', { href: fileUrl(fpath(run, deck)) + '&download=1', download: deck, text: 'download' })));
  }
  // V23: the net load set (aero + inertia, explicit nodal forces) is the case's headline when loads_net is on;
  // the deck above and the arrows are aero only
  const ln = (res.summary || {}).loads_net;
  const sets = (run.other_files || []).map((o) => o.file).filter((f) => /^loads_set_.*\.(bdf|inp|dat|nas)$/i.test(String(f)));
  if (ln && typeof ln === 'object' && sets.length) {
    card.append(el('div.desc.small.cnote', { text: `The net nodal loads (aero + inertia -M·a, mass from ${ln.mass_source || 'the structure'}) are in ${sets.join(', ')}` +
      `: explicit nodal forces for a restrained static run, without a GRAV card. ${deck ? `${deck} and the arrows here are the aerodynamic part only.` : 'The arrows here are the aerodynamic part only.'}` +
      `${typeof ln.file === 'string' ? ` Station loads and totals: ${ln.file}.` : ''}` }),
    el('div.row.gap', { style: { margin: '6px 0' } }, ...sets.flatMap((f) => [
      el('button.btn.small', { text: `Open the net load set ${f}`, onclick: () => showView('files', { file: f }) }),
      el('a.small', { href: fileUrl(fpath(run, f)) + '&download=1', download: f, text: 'download' })]),
      ...(typeof ln.file === 'string' && (run.other_files || []).some((o) => o.file === ln.file)
        ? [el('button.btn.small', { text: `Open ${ln.file}`, onclick: () => showView('files', { file: ln.file }) })] : [])));
  }
  if (md && typeof md.node_id_source === 'string' && /^none\b/.test(md.node_id_source)) {
    card.append(el('div.desc.small.cnote', { text: 'The node numbers are FLAAP\'s own (1, 2, 3, ... in the order of the node table): this structure has no node ids of its own, so the load deck fits a solver deck only when that deck is numbered the same way.' }));
  }
  const vbox = el('div', { style: { height: '360px', position: 'relative' } });
  card.append(vbox);
  main.append(card);
  const v3 = new View3D(vbox, { export: true, wheelGate: true });
  onCleanup(() => v3.destroy());
  const faces = [], lines = [], points = [];
  if (md && md.nodes && md.nodes.length) {
    for (const q of md.quads || []) faces.push({ pts: q.map((i) => md.nodes[i]), fill: '#c9d6df', stroke: '#7d97ab', lineWidth: 0.5, shade: true, alpha: 0.55 });
    for (const t of md.tris || []) faces.push({ pts: t.map((i) => md.nodes[i]), fill: '#c9d6df', stroke: '#7d97ab', lineWidth: 0.4, shade: true, alpha: 0.55 });
    for (const [i, j] of md.edges || []) lines.push({ a: md.nodes[i], b: md.nodes[j], color: '#7d97ab', width: 2 });
  }
  const unit = (a) => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
  const crs = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  P.forEach((p, i) => {
    points.push({ p, color: '#4f6475', r: 1.8 });
    if (!(fmag[i] > 1e-9 * fmax)) return;
    const f = F[i], tip = [p[0] + sc * f[0], p[1] + sc * f[1], p[2] + sc * f[2]];
    const col = f[2] >= 0 ? '#2f6db5' : '#c0392b';
    lines.push({ a: p, b: tip, color: col, width: 1.6 });
    const dv = unit(f), h = 0.3 * sc * fmag[i];
    let pv = crs(dv, [0, 1, 0]); if (Math.hypot(...pv) < 1e-6) pv = crs(dv, [1, 0, 0]); pv = unit(pv);
    for (const sg of [1, -1]) lines.push({ a: tip, b: [0, 1, 2].map((c) => tip[c] - h * dv[c] + sg * 0.45 * h * pv[c]), color: col, width: 1.6 });
  });
  v3.setScene({ faces, lines, points });
  v3.refit();
  v3.render();
  // resultants: the boxes against the nodes (the spline transpose keeps them, to round-off)
  const fa = ck.force_aero, fn = ck.force_nodes || sumF, ma = ck.moment_aero, mn = ck.moment_nodes;
  // a component at round-off of the vector's size (1.7e-16 beside 39 N) reads 0
  const r0 = (v, c) => { const m = Math.max(...v.slice(0, 3).map((x) => Math.abs(x) || 0)); return Math.abs(v[c]) < 1e-12 * m ? 0 : v[c]; };
  const row = (name, v, u) => el('tr', {}, el('td', { text: name }), ...[0, 1, 2].map((c) => el('td.num', { text: Array.isArray(v) ? fmt(r0(v, c), 6) : '' })), el('td.dim', { text: u }));
  const sm = res.summary || {};
  const fwb = Array.isArray(sm.nodal_force_sum_with_bodies) ? sm.nodal_force_sum_with_bodies : null;
  const tb = el('table.grid', {}, el('thead', {}, el('tr', {}, ['resultant', 'x', 'y', 'z', 'unit'].map((h) => el('th', { text: h })))),
    el('tbody', {}, [Array.isArray(fa) ? row('force, sum over aero panels', fa, 'N') : null, row(fwb ? 'force, sum over nodes (wing panels)' : 'force, sum over nodes', fn, 'N'),
      fwb ? row('force on the nodes with the body pressures', fwb, 'N') : null,
      Array.isArray(ma) ? row('moment about the origin, panels', ma, 'N·m') : null, Array.isArray(mn) ? row('moment about the origin, nodes', mn, 'N·m') : null].filter(Boolean)));
  // the lift tile and the node sum are two numbers of the solver; when they differ, say by how much (not reconciled here)
  const lift = typeof sm.lift === 'number' ? sm.lift : null, fz = Array.isArray(fn) ? fn[2] : null;
  const bz0 = sm.body_loads && typeof sm.body_loads.Fz === 'number' ? sm.body_loads.Fz : null;
  if (fwb && lift !== null && fz !== null) {
    // the solver's split (nodal_loads_note): lift = wing boxes + body pressures, the bodies' share added to the nodes afterwards
    card.append(el('div.desc.small.cnote', { text: `Lift ${fmt(lift, 6)} N = wing panels ${fmt(fz, 6)} N + body pressures ${bz0 !== null ? fmt(bz0, 4) : fmt(fwb[2] - fz, 4)} N. ` +
      `The panel loads reach the nodes by the spline transpose; the body pressures are added to the nodes afterwards (last row: both, = the lift).` }));
  } else if (lift !== null && fz !== null && Math.abs(lift - fz) > 1e-3 * Math.max(Math.abs(lift), 1e-9)) {
    const bz = sm.body_loads && typeof sm.body_loads.Fz === 'number' ? sm.body_loads.Fz : null;
    card.append(el('div.desc.small.cnote', { text: `The node forces sum to Fz = ${fmt(fz, 6)} N; the lift tile is ${fmt(lift, 6)} N (difference ${fmt(lift - fz, 4)} N` +
      `${bz !== null ? `; body Fz = ${fmt(bz, 4)} N` : ''}). Both numbers are as the solver wrote them.` }));
  }
  card.append(el('div.small', { style: { marginTop: '8px' } }, tb),
    rhint(`Mismatch, nodes against panels: force ${typeof ck.force_rel_error === 'number' ? fmt(ck.force_rel_error, 2) : '?'}, moment ${typeof ck.moment_rel_error === 'number' ? fmt(ck.moment_rel_error, 2) : '?'} (relative; round-off size means the loads are carried over exactly)`,
      'Drag: orbit. Shift or right-drag: pan. Wheel: zoom after a click in the view. The node forces are written for the FE solver in the load file (Files).'));
}

/** Station loads by method (B57): the peak of every station and component by FSM / MDM / MAM side by side, with the
 *  difference to the first method in %, from the method_comparison table of loads_<case>.txt. */
async function loadMethodsCard(run, file, main) {
  const d = await getJson(run, file).catch(() => null);
  const mc = d && Array.isArray(d.method_comparison) ? d.method_comparison : null;
  if (!mc || !mc.length) return;
  const meths = Object.keys(mc[0]).filter((k) => /^peak_/.test(k)).map((k) => k.slice(5));
  if (meths.length < 2) return;
  const near = (a, b) => typeof a === 'number' && typeof b === 'number' && Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(a));
  const same = (c, c2) => mc.filter((r) => r.component === c).every((r) => {
    const o = mc.find((x) => x.station === r.station && x.component === c2);
    return o && meths.every((m) => near(r[`peak_${m}`], o[`peak_${m}`]));
  });
  // Mb / Mt are the moments about the station axes; with the cut normal along y they are Mx / My again: shown once
  const drop = new Set([same('Mb', 'Mx') ? 'Mb' : null, same('Mt', 'My') ? 'Mt' : null].filter(Boolean));
  const CN = { Fx: 'force Fx', Fy: 'force Fy', Fz: 'shear Fz', Mx: 'bending Mx', My: 'torsion My', Mz: 'moment Mz', Mb: 'bending Mb (station axes)', Mt: 'torsion Mt (station axes)' };
  const ME = { fsm: 'FSM', mdm: 'MDM', mam: 'MAM' };
  const rows = mc.filter((r) => !drop.has(r.component)).map((r) => {
    const v0 = r[`peak_${meths[0]}`];
    // magnitudes compared: - = the method gives a smaller load than the first one, whatever the sign of the load
    const pct = (v) => {
      if (typeof v !== 'number' || typeof v0 !== 'number' || v0 === 0) return '';
      const x = 100 * (Math.abs(v) - Math.abs(v0)) / Math.abs(v0);
      return Math.abs(x) < 1e-3 ? '< 0.001 %' : `${x >= 0 ? '+' : '−'}${fmt(Math.abs(x), 3)} %`;
    };
    const st = r.station === 'root' ? 'Root' : String(r.station).replace(/_/g, ' ');
    return [`${st.charAt(0).toUpperCase()}${st.slice(1)} ${CN[r.component] || r.component}`, /^F/.test(r.component) ? 'N' : 'N·m',
      ...meths.map((m) => r[`peak_${m}`]), ...meths.slice(1).map((m) => pct(r[`peak_${m}`]))];
  });
  const cols = ['station load', 'unit', ...meths.map((m) => `${ME[m] || m} peak`), ...meths.slice(1).map((m) => `${ME[m] || m} vs ${ME[meths[0]] || meths[0]}, |peak|`)];
  const meta = d.meta || {};
  // V21: the table is of one load case (the gust gradient H of loads_<case>.txt), said in the heading, while the
  // Summary tiles take each load at its own critical H
  const Hc = typeof d.H === 'number' ? d.H : meta.H, cs = d.case || meta.case;
  const caseTxt = [cs ? String(cs) : '', typeof Hc === 'number' ? `H = ${fmt(Hc, 4)} m` : ''].filter(Boolean).join(', ');
  main.append(el('div.card.rmethods', {}, el('h4', { text: `Station loads by method · ${meths.map((m) => ME[m] || m).join(' / ')}${caseTxt ? ` · ${caseTxt}` : ''}` }),
    typeof Hc === 'number' && run.model === 'gust' ? el('div.desc.small', { text: `All rows are of the one gust H = ${fmt(Hc, 4)} m; a Summary tile takes each load at its own critical H (shown on the tile), so a tile can differ from the row.` }) : null,
    el('div.rscroll', {}, gridTable(cols, rows)),
    el('div.desc.small', { text: `Peak = the signed value of largest magnitude over the time window, per method; the % columns compare magnitudes (− = smaller than ${ME[meths[0]] || meths[0]}). FSM = force summation (panel forces + nodal inertia), MDM = mode displacement (elastic forces of the retained modes), MAM = mode acceleration (quasi-static solution with the full FE stiffness under the aero forces and the modal inertia).${drop.size ? ` ${[...drop].join(' / ')} (moments about the station axes) equal ${[...drop].map((c) => (c === 'Mb' ? 'Mx' : 'My')).join(' / ')} here and are not repeated.` : ''}${meta.kind_of_loads ? ` Loads: ${meta.kind_of_loads}.` : ''} The time histories of every method are overlaid in the Time view.` })));
}

async function spanloadPanel(run, name, main, { embedded = false } = {}) {
  const f = `spanload_${name}.txt`;
  if (!run.files.includes(f)) return null;
  const sl = await getJson(run, f).catch(() => null);
  if (!sl || !(sl.y || []).length) return null;
  const comps = (sl.components || []).filter((c) => sl.envelope[c] || (sl.loads[c] || []).length);
  if (!comps.length) return null;
  const units = sl.units || {};
  const ts = sl.t || [];
  // one load state (a static trim): max = min = the distribution, so no envelope, no cursor time and no max / min tiles
  // trim survey: t is the number of the case, so the curve is named by the case and a list picks it
  const cn = sl.meta && sl.meta.axis === 'case' ? (Array.isArray(sl.meta.cases) ? sl.meta.cases : String(sl.meta.cases || '').split(',')).map((x) => String(x).trim()) : null;
  const same = (a, b) => (a || []).every((v, i) => Math.abs(v - b[i]) <= 1e-9 * (1 + Math.abs(v)));
  const single = ts.length <= 1 && comps.every((c) => !sl.envelope[c] || same(sl.envelope[c].max, sl.envelope[c].min));
  // inside the Summary's "Spanwise loads" card (C11): no second card and heading, only the explanation
  const head = el(embedded ? 'div' : 'div.card', {}, embedded ? null : el('h4', { text: `Spanwise loads · ${f}` }),
    el('div.desc', { text: `Internal loads at ${sl.y.length} automatic span cuts (${{ fsm: 'force summation: air load of the boxes + inertia of the grids beyond the cut', aero: 'air load of the boxes only' }[sl.method] || sl.method || ''}): free body outboard of y, moments about the local quarter chord` +
      (cn ? `. Grey dashed: max / min over the ${cn.length} cases. Solid: the case chosen here.` : single ? '.' : '. Grey dashed: max / min over the analysis' + (sl.meta && sl.meta.envelope ? ` (${sl.meta.envelope})` : '') +
      (ts.length ? '. Solid: distribution at the cursor time (moves with the 3-D player / slider).' : '.')) }));
  const plots = el('div.plots');
  main.append(head, plots);
  const ps = comps.map((c) => newPlot(plotBox(plots, `${c} [${units[c] || ''}] along the span`),
    { height: 200, xlabel: 'y [m]', ylabel: `${c} [${units[c] || ''}]`, padX: false, legend: !single }));
  // peak tiles: root value and the largest |max|/|min| of the envelope
  const tiles = el('div.stats');
  for (const c of comps) {
    const e = sl.envelope[c];
    if (!e || single) continue;
    let j = 0; e.max.forEach((v, i) => { if (Math.abs(v) > Math.abs(e.max[j])) j = i; });
    let k = 0; e.min.forEach((v, i) => { if (Math.abs(v) > Math.abs(e.min[k])) k = i; });
    // the cut at the first y is the wing root cut of the Summary (same cut, same moment point)
    const at = (i) => `${units[c] || ''} at y = ${fmt(sl.y[i], 3)} m${i === 0 ? ' · wing root cut' : ''}`;
    tiles.append(stat(`${COMP[c] || c}, max`, fmt(e.max[j], 4), at(j)), stat(`${COMP[c] || c}, min`, fmt(e.min[k], 4), at(k)));
  }
  if (tiles.childNodes.length) head.append(tiles);
  const nearest = (t) => { let k = 0; for (let i = 1; i < ts.length; i++) if (Math.abs(ts[i] - t) < Math.abs(ts[k] - t)) k = i; return k; };
  const draw = (t) => {
    const k = ts.length && Number.isFinite(t) ? nearest(t) : -1;
    comps.forEach((c, i) => {
      const ser = [];
      const e = sl.envelope[c];
      if (single) {
        const y = (k >= 0 && (sl.loads[c] || [])[k]) || (e && e.max) || (sl.loads[c] || [])[0] || [];
        ps[i].setSeries([{ name: c, x: sl.y, y, color: seriesColor(i), width: 2.4 }]).setHLines([{ y: 0 }]).render();
        return;
      }
      // V24: the cursor curve under the envelope (at the peak time it lies on the max line, which stays visible on
      // top of it); the zero line solid and faint, so it is not read as the grey dashed max / min
      if (k >= 0 && (sl.loads[c] || [])[k]) ser.push({ name: cn ? cn[k] || `case ${k + 1}` : `t = ${fmt(ts[k], 3)} s`, x: sl.y, y: sl.loads[c][k], color: seriesColor(i), width: 2.4 });
      if (e) {
        ser.push({ name: 'max', x: sl.y, y: e.max, color: '#5f6663', dash: '6 4', width: 1.5 });
        ser.push({ name: 'min', x: sl.y, y: e.min, color: '#9aa09d', dash: '2 3', width: 1.5 });
      }
      ps[i].setSeries(ser).setHLines([{ y: 0, dash: 'none', color: 'rgba(125,136,132,0.45)' }]).render();
    });
  };
  // without an outside cursor start at the time of the largest root load of the first component
  let k0 = 0;
  const L0 = sl.loads[comps[0]] || [];
  L0.forEach((r, i) => { if (Math.abs(r[0]) > Math.abs(L0[k0][0])) k0 = i; });
  draw(ts.length ? ts[k0] : NaN);
  if (cn && ts.length > 1) head.append(el('div.row.gap', { style: { margin: '6px 0' } }, el('label', { text: 'Case' }), selectEl(ts.map((_, i) => [i, cn[i] || `case ${i + 1}`]), k0, (v) => draw(ts[Number(v)]))));
  return { setTime: draw, t: ts, t0: ts.length ? ts[k0] : NaN };
}

async function renderTime(run, main, ctrls) {
  // the critical record (ASE gla: timehist_gla_critical.txt, the gust gradient with the largest closed-loop peak) first,
  // as on the Summary
  const files = byPrefix(run, /^timehist_.*\.txt$/i).sort(byRecord);
  let cur = Math.max(0, files.indexOf(R.sub.time));
  const show = async () => {
    runCleanup(); clear(main); clear(ctrls);
    R.sub.time = files[cur];
    if (files.length > 1) ctrls.append(ctrlRow('file', selectEl(files.map((f, i) => [i, /_critical\.txt$/.test(f) ? `${f} (critical gust)` : f]), cur, (v) => { cur = Number(v); show(); })));
    loading(main, files[cur]);
    let d = await getJson(run, files[cur]);
    clear(main);
    // one info line instead of tiles for the run metadata (labelled, with units where known)
    const meta = d.meta || {};
    const units = { ...(d.units || {}) };
    // ASE: control signals are written in rad (rad/s); shown in degrees, as on the Summary
    if (run.model === 'ase') {
      const conv = {};
      for (const [n, y] of Object.entries(d.series)) {
        if (/^eta(d|dd)?:/.test(n) || !/^rad(\/s)?$/.test(units[n] || '')) continue;
        conv[n] = y.map((v) => (typeof v === 'number' ? v * 180 / Math.PI : v)); units[n] = units[n].replace('rad', 'deg');
      }
      if (Object.keys(conv).length) d = { ...d, series: { ...d.series, ...conv } };
    }
    // typical-section freeplay histories: plunge h in m (up +) and pitch alpha in rad (nose up +), as the solver writes
    // them (flaap/models/typical_section.py); named and given their units here (B23)
    const FP = run.model === 'freeplay' ? { h: ['plunge h', 'm'], alpha: ['pitch α', 'rad'], 'hinge [deg]': ['hinge rotation', 'deg'] } : {};
    for (const [n, [, u]] of Object.entries(FP)) if (d.series[n] && !units[n]) units[n] = u;
    // transient (B74): the applied loads and stores of the run by node, to name the response points and mark them in 3-D
    const { ptTag, loadsT } = await loadPoints(run, d);
    const nodeSub = (n) => { const sn = signalName(n); return sn.node && ptTag[sn.node] ? `at ${ptTag[sn.node].join(', ')}` : ''; };
    const META = { V: ['V', 'm/s'], velocity: ['V', 'm/s'], q: ['q', 'Pa'], dynamic_pressure: ['q', 'Pa'], rho: ['ρ', 'kg/m³'], density: ['ρ', 'kg/m³'],
      dt: ['dt', 's'], H: ['gust H', 'm'], delta0_deg: ['freeplay half-gap δ0', '°'], Uds: ['U_ds', 'm/s'], U_sigma: ['U_σ', 'm/s'], x_gust0: ['gust x0', 'm'],
      alpha_deg: ['α', '°'], x_ref: ['moment reference x_ref', 'm'], c_ref: ['reference chord', 'm'], s_ref: ['reference area', 'm²'], free_wake: ['free wake', ''] };
    const info = [`${files[cur]}`, `${d.t.length} samples`, `${fmt(d.t[d.t.length - 1] - d.t[0], 4)} s`];
    // B55: flags and enum values in words; the checked maneuver's internal numbers (input scale, frequency, cut times,
    // the peak that the tiles show) only with "Config keys" on (all of them are in the file, Files tab)
    const keysOn = document.body.classList.contains('show-keys'), isOn = (v) => v === true || v === 'true';
    const MWORDS = keysOn ? {} : { restrained: (v) => (isOn(v) ? 'restrained wing' : 'free aircraft'), direction: (v) => String(v).replace(/_/g, ' '),
      control: (v) => `control ${v}`, in_vacuo: (v) => (isOn(v) ? 'in vacuo' : '') };
    const MHIDE = !keysOn && run.model === 'maneuver' ? ['scale', 'case', 'omega', 't_max', 't_cut', 't_peak', 'nz_peak', 'nz_peak_kind', 'nz_peak_note'] : [];
    for (const [k, v] of Object.entries(meta)) {
      if (v === null || typeof v === 'object') continue;
      if (k === 'critical') continue;                       // said by the file choice ("critical gust")
      if (k === 'units_unknown_reason') continue;           // E5: the tooltip of "unit not given" below
      if (MHIDE.includes(k)) continue;
      if (MWORDS[k]) { const w = MWORDS[k](v); if (w) info.push(w); continue; }
      if (k === 'critical_output') { const sn = signalName(String(v)); info.push(`critical output ${sn.name !== v ? sn.name : v}`); continue; }
      const [lab, u] = META[k] || [k.replace(/_/g, ' '), ''];
      info.push(`${lab} = ${typeof v === 'number' ? fmt(v, 4) : v}${u ? ' ' + u : ''}`);
    }
    // meta.units_unknown: the columns the unit table does not know (modal coordinates, sensor signals): drawn without a unit
    const uu = (Array.isArray(meta.units_unknown) ? meta.units_unknown : typeof meta.units_unknown === 'string' ? meta.units_unknown.split(',') : [])
      .map((x) => String(x).trim()).filter((x) => x && x !== 'none');
    // E5: named, "unit not given" (never guessed); the solver's reason as the tooltip
    const uuName = (n) => { const sn = signalName(n); return sn.name !== n ? sn.name : n.includes(':') ? n.split(':').slice(1).join(':') : n; };
    if (uu.length) info.push(`unit not given: ${uu.map(uuName).join(', ')}`);
    // E1 / V25: the load series are increments (summary.loads_basis), said once over the charts
    if (Object.keys(d.series).some((n) => /\.(F[xyz]|M[xyz])(\.(fsm|mdm|mam))?$/.test(n))) {
      const b = loadsBasis(((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {});
      if (b) info.push(b);
    }
    main.append(el('div.rinfo', uu.length ? { text: info.join('  ·  '), title: `Unit not given (drawn without one): ${uu.join(', ')}${typeof meta.units_unknown_reason === 'string' ? `\n\n${meta.units_unknown_reason}` : ''}` } : { text: info.join('  ·  ') }));
    // UVLM impulsive start (B80): the result is the build-up to the steady load, not the first-step spike (added mass
    // of the sudden start, set by dt): final values beside the steady VLM, the moment reference, and CL / CL_steady over
    // the semi-chords travelled s = 2Ut/c with the 2-D Wagner function (Jones form, flaap/models/typical_section.py)
    const imp = run.model === 'uvlm' && meta.mode === 'impulsive' && Array.isArray(d.series.CL);
    let impPlot = null;
    if (imp) {
      const sm = ((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {};
      const n = d.t.length - 1, tEnd = d.t[n], U = meta.velocity, c = meta.c_ref || sm.c_ref;
      const sEnd = U && c ? 2 * U * tEnd / c : null;
      const at = `at t = ${fmt(tEnd, 3)} s${sEnd !== null ? ` (${fmt(sEnd, 3)} semi-chords travelled)` : ''}`;
      const val = (k, a) => (typeof sm[k] === 'number' ? sm[k] : a);
      main.append(el('div.stats', {},
        tileEl({ label: 'CL, end of run', value: fmt(val('CL_final', d.series.CL[n]), 5), unit: at }),
        typeof sm.CL_steady_vlm === 'number' ? tileEl({ label: 'CL steady (VLM)', value: fmt(sm.CL_steady_vlm, 5), unit: `same wing and α${typeof meta.alpha_deg === 'number' ? ` = ${fmt(meta.alpha_deg, 3)}°` : ''}` }) : null,
        typeof sm.CL_final_over_steady === 'number' ? tileEl({ label: 'CL end / CL steady', value: fmt(sm.CL_final_over_steady, 4), unit: '→ 1 as the wake settles' }) : null,
        Array.isArray(d.series.CD) ? tileEl({ label: 'CDi (induced drag), end of run', value: fmt(val('CD_final', d.series.CD[n]), 4),
          unit: typeof sm.CDi_steady_vlm === 'number' ? `steady VLM ${fmt(sm.CDi_steady_vlm, 4)}` : '', title: 'CD of the UVLM is the induced drag only (no friction): the same quantity as CDi of the steady VLM' }) : null,
        Array.isArray(d.series.Cm) ? tileEl({ label: 'Cm, end of run', value: fmt(val('Cm_final', d.series.Cm[n]), 4),
          unit: `about x = ${fmt(meta.x_ref ?? sm.x_ref, 4)} m (x_ref), c = ${fmt(c, 4)} m`, title: 'Pitching moment coefficient about the reference point x_ref, positive nose-up' }) : null));
      const k1 = d.series.CL.findIndex(Number.isFinite);
      main.append(el('div.desc.small.cnote', { text: `The first step (t = ${fmt(d.t[Math.max(k1, 0)], 3)} s) shows the added-mass spike of the sudden start: its height depends on the time step dt, so it is not a result (the peaks are in the table "All peaks" below). The build-up to the steady value is the result.` }));
      if (sEnd !== null && typeof sm.CL_steady_vlm === 'number' && sm.CL_steady_vlm) {
        impPlot = () => {
          const sv = d.t.map((t) => 2 * U * t / c);
          const J = [[0.165, 0.0455], [0.335, 0.3]];
          const wag = sv.map((x) => 1 - J.reduce((a, [aa, bb]) => a + aa * Math.exp(-bb * x), 0));
          const box = plotBox(main, 'Lift build-up: CL / CL steady over the distance travelled');
          box.append(el('div.desc.small', { text: '2-D Wagner function φ(s) = 1 − 0.165 e^(−0.0455 s) − 0.335 e^(−0.3 s) (Jones form, as in flaap/models/typical_section.py) for the shape of the build-up only: a finite wing starts higher and settles sooner, because its own tip vortices already reduce the steady lift.' }));
          newPlot(box, { height: 260, xlabel: 's = 2Ut/c [semi-chords]', ylabel: 'CL / CL steady' })
            .setSeries([{ name: 'UVLM, this run', x: sv, y: d.series.CL.map((v) => v / sm.CL_steady_vlm) },
              { name: '2-D Wagner (Jones)', x: sv, y: wag, dash: '6 4' }])
            .setHLines([{ y: 1, label: 'steady' }]).setOptions({ limits: { ymin: 0, ymax: 1.3 } }).render();
        };
      }
    }
    // peak tiles for the physical signals (displacement / acceleration / station loads; transient: signals with a unit)
    const phys = Object.keys(d.series).filter((n) => /^(w \[m\]|a \[g\]):/.test(n) || /^[^:]+\.(F[xyz]|M[xyz])(\.(fsm|mdm|mam))?$/.test(n)
      || (units[n] && !/^(eta|F):/.test(n) && !/^span\d+\./.test(n)) || /^d\w+_gust$/.test(n));
    if (phys.length && imp) {
      main.append(foldTable('All peaks (start-up spike: depends on dt)', gridTable(['signal', 'unit', 'peak', 'time [s]'],
        phys.map((n) => { const y = d.series[n]; let k = 0; y.forEach((v, i) => { if (Math.abs(v) > Math.abs(y[k])) k = i; }); return [n, unitOf(n, units) || '', y[k], d.t[k]]; })), false));
    } else if (phys.length) {
      // root loads first, in the Summary's order; UVLM gust: the gust increments (what the Summary reports) first
      const rank = (n) => (/^root\./.test(n) || /^d\w+_gust$/.test(n) ? 1 : 0);
      phys.sort((a, b) => rank(b) - rank(a));
      const GUST = { dCL_gust: ['ΔCL (gust)', ''], dL_gust: ['Δlift (gust)', unitOf('L', units) || 'N'], dMy_gust: ['Δ pitch moment (gust)', unitOf('My', units) || 'N m'] };
      const peaks = phys.map((n) => {
        const y = d.series[n]; let k = 0; y.forEach((v, i) => { if (Math.abs(v) > Math.abs(y[k])) k = i; });
        return { n, v: y[k], t: d.t[k], k, u: GUST[n] ? GUST[n][1] : unitOf(n, units) };
      });
      // UVLM: a total coefficient peaks in the first steps after the impulsive start, not in the gust; say so
      const start = (p) => run.model === 'uvlm' && p.k <= 2 && !GUST[p.n];
      const unitTxt = (p) => p.u || (p.n.match(/\[([^\]]+)\]/) || [])[1] || '';
      // Q53: the largest value is the last sample and still growing: not a peak but the value where the record ends
      const atEnd = (p) => p.k >= d.t.length - 2 && p.k > 0 && Math.abs(d.series[p.n][p.k]) > Math.abs(d.series[p.n][p.k - 1]);
      const endW = (p) => (atEnd(p) ? ' (end of the record, still growing)' : '');
      // a freeplay LCO run starts from an initial disturbance: its peak is the start, the result is the settled amplitude
      const lco = run.model === 'freeplay' && d.t.length > 20;
      const i0 = Math.floor(0.75 * d.t.length);
      const settled = (n) => d.series[n].slice(i0).reduce((a, v) => (Number.isFinite(v) ? Math.max(a, Math.abs(v)) : a), 0);
      // several load methods: the tiles carry the first one (FSM), every method is in the table below and on the Summary
      const meths = [...new Set(peaks.map((p) => (p.n.match(LM_RE) || [])[2]).filter(Boolean))];
      // ASE: one tile per signal, the closed loop, with the other loops below it (as on the Summary)
      const loops = run.model === 'ase';
      if (loops) meths.splice(0, meths.length, ...new Set(peaks.map((p) => (splitLoop(p.n)[0].match(LM_RE) || [])[2]).filter(Boolean)));
      const tilePeaks = loops ? peaks.filter((p) => { const [b, l] = splitLoop(p.n), m = b.match(LM_RE); return !/^F:/.test(b) && (!l || l === 'closed loop') && (!m || m[2] === meths[0]); })
        : meths.length > 1 ? peaks.filter((p) => !LM_RE.test(p.n) || p.n.endsWith(`.${meths[0]}`)) : peaks;
      // station loads in the groups of the Summary (same names, same heading: where cut, moments about which point)
      const smG = tilePeaks.some((p) => signalName(splitLoop(p.n)[0]).station)
        ? (((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {}) : {};
      const gctx = smG.station_ref ? {} : { stationRef: await caseStationRefs(run) };
      // every component of every station (its group), at most 8 other signals
      const isSt = (p) => { const b = splitLoop(p.n)[0]; return !!signalName(b).station && /\.(F[xyz]|M[xyz])(\.\w+)?$/.test(b); };
      const shownP = [...tilePeaks.filter((p) => !isSt(p)).slice(0, 8), ...tilePeaks.filter(isSt)];
      main.append(...tileBlocks(shownP.map((p) => {
        if (loops) {
          const [b, l] = splitLoop(p.n), s = signalName(b), ld = b.match(LOAD_RE);
          const rest = l ? peaks.filter((q) => q !== p && splitLoop(q.n)[0] === b).map((q) => `${splitLoop(q.n)[1]} ${fmt(q.v, 5)}`) : [];
          return { label: `${ld ? COMP[ld[2]] : aseName(b, units[p.n])}, peak`, value: fmt(p.v, 5), unit: `${unitTxt(p)} at t = ${fmt(p.t, 3)} s`,
            sub: rest.join(' · '), title: `${p.n} = ${fmt(p.v, 5)}`, ...(ld && s.station ? { group: stationGroup(smG, s.station, gctx) } : {}) };
        }
        const sn = signalName(p.n);
        const nm = GUST[p.n] ? GUST[p.n][0] : FP[p.n] ? FP[p.n][0] : sn.name !== p.n ? sn.name : `${p.n.split(':')[0]}${p.n.includes(':') ? ' · ' + p.n.split(':').slice(1).join(':') : ''}`;
        if (start(p)) {
          return { label: `peak ${nm}`, value: fmt(p.v, 5), unit: `${unitTxt(p) && unitTxt(p) !== '-' ? unitTxt(p) + ' ' : ''}at ${fmt(p.t, 3)} s · impulsive start`,
            title: `${p.n} = ${fmt(p.v, 5)}: the largest value is the start-up transient of the wake, not the gust response` };
        }
        if (GUST[p.n]) {                 // signed, as on the Summary (peak ΔCL; Δ moment taken at that time)
          return { label: `peak ${nm}`, value: fmt(p.v, 5), unit: `${unitTxt(p) ? unitTxt(p) + ' ' : ''}at ${fmt(p.t, 3)} s`, title: `${p.n} = ${fmt(p.v, 5)}` };
        }
        if (lco) {
          // V14: a pitch in rad next to a hinge in deg: the degrees are given too
          const rad = unitTxt(p) === 'rad' ? ` (= ${fmt(settled(p.n) * 180 / Math.PI, 4)} deg)` : '';
          return { label: `${nm}, amplitude at the end`, value: fmt(settled(p.n), 4), unit: `${unitTxt(p)}${rad} · last 25 % of the run`,
            title: `max |${p.n}| from t = ${fmt(d.t[i0], 3)} s to the end (the settled motion); peak over the whole run ${fmt(p.v, 4)} at ${fmt(p.t, 3)} s` };
        }
        // signed peak (the value at the largest |value|), as on the Summary; a station load in its station's group
        const ld = p.n.match(/^([^.:]+)\.(F[xyz]|M[xyzbt])(?:\.(fsm|mdm|mam|aero))?$/);
        if (sn.station && ld) {
          return { label: `${COMP[ld[2]]}, ${atEnd(p) ? 'at the end' : 'peak'}`, value: fmt(p.v, 5), unit: `${unitTxt(p) || (ld[2][0] === 'F' ? 'N' : 'N m')} at t = ${fmt(p.t, 3)} s${endW(p)}`,
            sub: meths.length > 1 ? sn.method : '', title: `${p.n} = ${fmt(p.v, 5)}`, group: stationGroup(smG, sn.station, gctx) };
        }
        return { label: sn.name !== p.n ? `${sn.name}, ${atEnd(p) ? 'at the end' : 'peak'}` : `${atEnd(p) ? `${nm} at the end` : `peak ${nm}`}`,
          value: fmt(p.v, 5), unit: `${unitTxt(p)} at t = ${fmt(p.t, 3)} s${endW(p)}`, sub: sn.method || nodeSub(p.n), title: `${p.n} = ${fmt(p.v, 5)}` };
      }), 'div.stats'));
      // V14: the time-marching check ran at several speeds, the file keeps the motion of one of them
      if (lco) {
        const tm = ((((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {}).time_marching) || null;
        const vs = Array.isArray(tm) ? tm.map((r) => r && r.V).filter((v) => typeof v === 'number') : [];
        const vf = d.meta && typeof d.meta.V === 'number' ? d.meta.V : null;
        if (vs.length > 1 && vf !== null) main.append(el('div.desc.small.cnote', { text: `Time marching ran at V = ${vs.map((v) => fmt(v, 4)).join(', ')} m/s (amplitudes in the Summary's table); the run keeps the motion of V = ${fmt(vf, 4)} m/s only, shown here.` }));
      }
      if (peaks.length > shownP.length || meths.length > 1) {
        const pname = (n) => { if (loops) { const [b, l] = splitLoop(n); return [aseName(b, units[n]), l].filter(Boolean).join(', '); } const sn = signalName(n); return sn.name !== n ? `${sn.name}${sn.method ? ` · ${sn.method}` : ''}` : n; };
        main.append(foldTable(`All ${peaks.length} peaks`, gridTable(['signal', 'unit', 'peak', 'time [s]'], peaks.map((p) => [pname(p.n), unitTxt(p) || (LM_RE.test(p.n) ? (/\.F[xyz]\./.test(p.n) ? 'N' : 'N·m') : ''), p.v, p.t])), false));
      }
    }
    const stem = files[cur].replace(/^timehist_|\.txt$/g, '');
    const anim = animCard(run, [stem], 'Deformation animation (written by the run)',
      ['Deformed mesh over the response (matplotlib GIF)', 'Matplotlib GIF of the deformed aero mesh / section over the response, colour = normal displacement, with the driving signal and (when available) the spanwise load at the same instant. The interactive 3-D player below shows the same response frame by frame.']);
    if (anim) main.append(anim);
    const has3d = Object.keys(d.series).some((n) => n.startsWith('eta:')) && run.files.includes('modes.txt');
    const box3 = has3d ? el('div', { style: { height: '380px', position: 'relative', marginBottom: '10px' } }) : null;
    if (box3) main.append(box3);
    const spanBox = el('div');
    main.append(spanBox);
    // spanwise station series are shown in the span-load panel, not as one chart each
    // the control rotation written as eta:<control> drives the 3-D view; its chart is the control's own (in deg), not
    // a second "elevator" among the modal coordinates (B55)
    const ctlDup = meta.control && d.series[`eta:${meta.control}`] && Object.keys(d.series).some((n) => n.startsWith(`${meta.control} [`)) ? `eta:${meta.control}` : null;
    const series = Object.fromEntries(Object.entries(d.series).filter(([n]) => !/^span\d+\./.test(n) && n !== ctlDup));
    if (impPlot) impPlot();
    const fpName = (g) => { if (FP[g]) return `${FP[g][0]} [${FP[g][1]}]`; const s = signalName(g).name; return s !== g ? `${s} [${unitOf(g, units)}]` : null; };
    const lmh = loadMethodHooks(Object.keys(series));
    if (lmh && lmh.several) main.append(el('div.desc.small.cnote', { text: `Station loads by several methods: one chart per station and component, ${lmh.styles} (the same in every chart). The peaks of each method side by side are in the Summary table "Station loads by method".` }));
    const trHooks = timeHooks(run.model, series, units, loadsT, ptTag, lmh);
    // E5: a series whose unit the solver does not know says so in its legend entry
    const baseLabel = trHooks.labelOf || (lmh && lmh.labelOf);
    const uuHooks = uu.length ? { labelOf: (n) => { const b = baseLabel ? baseLabel(n) : null; return uu.includes(n) ? `${b || (n.includes(':') ? n.split(':').slice(1).join(':') : n)} (unit not given)` : b; } } : {};
    const limWords = Object.keys(series).some((n) => n.endsWith(':limited') || n.endsWith(', limited')) ? limitedBy(((await getJson(run, 'results.txt').catch(() => null)) || {}).summary) : undefined;
    const charts = groupedCharts(main, ctrls, { x: d.t, series, xlabel: 't [s]', key: 'time:' + files[cur], limWords,
      ...(lmh || {}), ...trHooks, ...uuHooks, ...(run.model === 'freeplay' ? { titleOf: (g) => (g === 'eta' ? 'η · modal coordinates' : fpName(g) || g), ylabelOf: (g) => fpName(g) || (g === 'eta' ? 'η' : g) } : {}) });
    const span = await spanloadPanel(run, stem, spanBox);
    const cursor = { setCursor: (t) => { charts.setCursor(t); if (span) span.setTime(t); } };
    let tr = null;
    if (box3) {
      const ctl3 = el('div');
      ctrls.prepend(ctl3);
      tr = await transient3D(run, d, box3, ctl3, cursor, Object.entries(ptTag).map(([id, t]) => ({ id: Number(id), text: `node ${id}: ${t.join(', ')}` })));
      if (!tr) box3.remove();
    }
    if (span && !tr && span.t.length) {
      // no 3-D player: own time slider for the span-load distribution
      const T = span.t;
      const sl = el('input', { type: 'range', min: 0, max: T.length - 1, step: 1, value: Math.max(0, T.indexOf(span.t0)), style: { width: '100%' } });
      const lab = el('span.mono.small', { text: `t = ${fmt(span.t0, 4)} s` });
      sl.addEventListener('input', () => { const t = T[Number(sl.value)]; lab.textContent = `t = ${fmt(t, 4)} s`; cursor.setCursor(t); });
      ctrls.prepend(el('div', {}, el('h4', { text: 'Span-load time' }), sl, lab));
    }
  };
  await show();
}


/** Whirl stability map: critical speed over the pitch x yaw mount frequency as a coloured grid. Cells without a
 *  crossing in the speed sweep are "stable"; the boundary is where V_crit equals the chosen flight speed
 *  (default: the top of the sweep, i.e. the edge of the stable region in results.txt). */
function whirlMap(d) {
  const fp = d.meta.f_pitch, fy = d.meta.f_yaw;
  const cols = Object.values(d.curves);                       // one column per yaw frequency; rows follow x = pitch frequency
  const V = (i, j) => (cols[j] && typeof cols[j][i] === 'number' ? cols[j][i] : null);
  const vs = d.meta.velocities;
  const vmax = Array.isArray(vs) ? vs[1] : Math.max(...cols.flat().filter((x) => typeof x === 'number'));
  const vmin = Array.isArray(vs) ? vs[0] : 0;
  const all = cols.flat().filter((x) => typeof x === 'number');
  const lo = Math.min(...all), hi = Math.max(...all);
  const W = 520, H = 400, L = 62, B = 46, T = 10, Rm = 10;
  const cv = el('canvas', { width: W, height: H, style: { width: `${W}px`, maxWidth: '100%', height: 'auto', aspectRatio: `${W} / ${H}` } });
  const read = el('div.desc.small', { text: 'Hover a cell to read it.' });
  const inp = el('input', { type: 'number', value: String(vmax), min: String(vmin), step: '1', 'aria-label': 'flight speed of the boundary', style: { width: '84px' } });
  const cb = colorbar(); cb.set(lo, hi, 'critical speed [m/s]', 'seq');
  let v0 = vmax;
  const nx = fp.length, ny = fy.length;
  const cw = (W - L - Rm) / nx, ch = (H - T - B) / ny;
  const unstable = (i, j) => { const v = V(i, j); return v !== null && v < v0; };
  function draw() {
    const g = cv.getContext('2d');
    g.clearRect(0, 0, W, H); g.font = '11px sans-serif'; g.textBaseline = 'middle';
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
      const x = L + i * cw, y = T + (ny - 1 - j) * ch, v = V(i, j);
      g.fillStyle = v === null || v >= v0 ? '#e3efe6' : sequential(hi > lo ? (v - lo) / (hi - lo) : 0.5);
      g.fillRect(x, y, cw, ch);
      g.strokeStyle = 'rgba(255,255,255,.7)'; g.strokeRect(x, y, cw, ch);
      if (cw > 34 && ch > 16) {
        g.fillStyle = v === null || v >= v0 ? '#2f6d4a' : (hi > lo && (v - lo) / (hi - lo) > 0.55 ? '#fff' : '#111');
        g.textAlign = 'center'; g.fillText(v === null ? 'stable' : v >= v0 ? '≥' + fmt(v0, 3) : fmt(v, 3), x + cw / 2, y + ch / 2);
      }
    }
    g.strokeStyle = '#17211e'; g.lineWidth = 2.4; g.beginPath();           // boundary: edges between stable and unstable cells
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
      const x = L + i * cw, y = T + (ny - 1 - j) * ch, u = unstable(i, j);
      if (i + 1 < nx && u !== unstable(i + 1, j)) { g.moveTo(x + cw, y); g.lineTo(x + cw, y + ch); }
      if (j + 1 < ny && u !== unstable(i, j + 1)) { g.moveTo(x, y); g.lineTo(x + cw, y); }
    }
    g.stroke(); g.lineWidth = 1;
    g.fillStyle = '#4a554f'; g.textAlign = 'center';
    const stepx = Math.ceil(nx / 9), stepy = Math.ceil(ny / 9);
    for (let i = 0; i < nx; i += stepx) g.fillText(fmt(fp[i], 3), L + (i + 0.5) * cw, H - B + 12);
    g.textAlign = 'right';
    for (let j = 0; j < ny; j += stepy) g.fillText(fmt(fy[j], 3), L - 6, T + (ny - 1 - j + 0.5) * ch);
    g.textAlign = 'center'; g.fillText(d.xlabel || 'pitch mount frequency [Hz]', L + (W - L - Rm) / 2, H - 12);
    g.save(); g.translate(13, T + (H - T - B) / 2); g.rotate(-Math.PI / 2);
    g.fillText(String(d.xlabel || '').replace(/pitch/i, 'yaw') || 'yaw mount frequency [Hz]', 0, 0); g.restore();
  }
  cv.addEventListener('mousemove', (e) => {
    const b = cv.getBoundingClientRect(), k = W / b.width;
    const i = Math.floor(((e.clientX - b.left) * k - L) / cw), j = ny - 1 - Math.floor(((e.clientY - b.top) * k - T) / ch);
    if (i < 0 || j < 0 || i >= nx || j >= ny) { read.textContent = 'Hover a cell to read it.'; return; }
    const v = V(i, j), f = d.meta.freq_hz && d.meta.freq_hz[i] ? d.meta.freq_hz[i][j] : null, w = d.meta.whirl_index && d.meta.whirl_index[i] ? d.meta.whirl_index[i][j] : null;
    read.textContent = `pitch ${fmt(fp[i], 4)} Hz, yaw ${fmt(fy[j], 4)} Hz: ` + (v === null ? `stable up to ${fmt(vmax, 4)} m/s` : `critical speed ${fmt(v, 4)} m/s, ${fmt(f, 3)} Hz, whirl ${w === null ? '–' : w < -0.05 ? 'backward' : w > 0.05 ? 'forward' : 'mixed'} (sense ${fmt(w, 3)}: −1 against the rotor spin, +1 with it)`);
  });
  inp.addEventListener('input', () => { const x = Number(inp.value); if (Number.isFinite(x) && x > 0) { v0 = x; draw(); } });
  draw();
  const nst = () => { let n = 0; for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) if (!unstable(i, j)) n++; return n; };
  const info = el('span.dim', { text: '' });
  inp.addEventListener('input', () => { info.textContent = `${nst()} of ${nx * ny} cells stable`; });
  info.textContent = `${nst()} of ${nx * ny} cells stable`;
  return el('div.card', { 'data-whirl-map': '' },
    el('h3', { text: 'Stability map' }),
    el('div.row.gap', {}, el('label', { text: 'Boundary at flight speed [m/s] ' }, inp), info),
    el('div', { style: { display: 'flex', gap: '16px', flexWrap: 'wrap', alignItems: 'flex-start' } }, cv, el('div', { style: { minWidth: '180px' } }, cb.el)),
    read,
    el('div.desc.small', { text: 'Colour: speed where damping first crosses zero (flutter). Green = stable in the whole speed sweep. Black line: boundary between stable and unstable cells at the chosen flight speed.' }));
}

// B71: the curve files in plain words in the picker; a sign flag over the sweep (whirl sense +1 / -1) after the curves
const CURVE_FILE_WORDS = { whirl_index: 'whirl sense (+1 fwd, -1 bwd)', whirl_trim: 'rotor trim',
  // U33: the freeplay LCO files in words
  lco_df: 'LCO amplitude and frequency', lco_tm_vs_df: 'LCO amplitude, checked by time marching',
  bifurcation: 'bifurcation diagram (time marching, speed sweep)',
  sigma: 'smallest singular value', synthesis_stability: 'stability with the controller', freqresp_amplitude: 'response amplitude',
  freqresp_phase: 'response phase', uvlm_ss_damping: 'UVLM flutter: damping', uvlm_ss_frequency: 'UVLM flutter: frequency',
  tsd_alpha_sweep: 'incidence sweep: lift and shocks', tsd_residual: 'solver residual' };
const CURVE_KIND_WORDS = { machlist: 'flutter boundary over Mach', readoff: 'flutter speed at assumed damping', variation: 'parameter variation' };
const curveFileWords = (f) => {
  const s = String(f).replace(/^curves_|\.txt$/gi, '');
  const st = s.match(/^tsd_pitch_y0*(\d+)$/);
  if (st) return `forced pitch: pressure at span station ${st[1]}`;
  const kd = s.match(/^(machlist|readoff|variation)_([a-z0-9]+)$/);
  if (kd) return `${CURVE_KIND_WORDS[kd[1]]} (${kd[2].toUpperCase()})`;
  return CURVE_FILE_WORDS[s] || s.replace(/_/g, ' ');
};
async function renderCurves(run, main, ctrls) {
  const files = byPrefix(run, /^curves_.*\.txt$/i).sort((a, b) => Number(/^curves_whirl_index/.test(a)) - Number(/^curves_whirl_index/.test(b)));
  let cur = Math.max(0, files.indexOf(R.sub.curves));
  const show = async () => {
    runCleanup(); clear(main); clear(ctrls);
    R.sub.curves = files[cur];
    if (files.length > 1) ctrls.append(ctrlRow('curves', selectEl(files.map((f, i) => [i, curveFileWords(f)]), cur, (v) => { cur = Number(v); show(); })));
    loading(main, files[cur]);
    let d = await getJson(run, files[cur]);
    clear(main);
    const key = 'curves:' + files[cur];
    // a PSD over ω [rad/s] can be read per Hz (f = ω/2π, S(f) = 2π S(ω)) (B40)
    const psdW = /psd/i.test(files[cur]) && /rad\/s/.test(d.xlabel || '') && d.curves;
    const hz = R.sub[key + ':hz'] = psdW ? !!R.sub[key + ':hz'] : false;
    if (psdW && hz) d = { ...d, x: d.x.map((w) => w / (2 * Math.PI)), xlabel: 'f [Hz]', psdHz: true,
      curves: Object.fromEntries(Object.entries(d.curves).map(([n, v]) => [n, v.map((y) => (y === null ? null : 2 * Math.PI * y))])) };
    const o = R.sub[key + ':axes'] || (R.sub[key + ':axes'] = {
      logy: !!d.logy || /^curves_sigma/.test(files[cur]),       // singular values span decades (B62)
      logx: d.x.length > 2 && d.x[0] > 0 && d.x[d.x.length - 1] / d.x[0] > 300,
    });
    const lx = el('input', { type: 'checkbox', checked: o.logx }), ly = el('input', { type: 'checkbox', checked: o.logy });
    lx.addEventListener('change', () => { o.logx = lx.checked; show(); });
    ly.addEventListener('change', () => { o.logy = ly.checked; show(); });
    ctrls.append(el('div.row.gap', {}, el('label.chk', {}, lx, 'log x'), el('label.chk', {}, ly, 'log y')));
    if (psdW) {
      const hc = el('input', { type: 'checkbox', checked: hz });
      hc.addEventListener('change', () => { R.sub[key + ':hz'] = hc.checked; show(); });
      ctrls.append(el('label.chk', { title: 'f = ω/2π and the PSD per Hz = 2π × the PSD per rad/s (same area, same rms)' }, hc, 'frequency in Hz'));
    }
    const co = await curvesOpts(run, files[cur], d);
    // the file's own title says what the curves are ("whirl sense (+1 forward, -1 backward)"), unless the chart carries it
    const nCurves = Object.keys(co.series || d.curves).length;
    main.append(el('div.rinfo', { text: `${d.title && !co.titled ? `${niceTitle(d.title)}  ·  ` : ''}${files[cur]}  ·  ${d.x.length} points  ·  ${nCurves} curve${nCurves === 1 ? '' : 's'}` }));
    main.append(...co.pre);
    groupedCharts(main, ctrls, { x: d.x, series: co.series, xlabel: d.xlabel || 'x', ylabel: d.ylabel || '', logx: o.logx, logy: o.logy, key, height: 210, ...co.hooks });
    if (co.after) co.after(main);
  };
  await show();
}

/** What a curves file needs besides its series: the whirl map, notes and the chart hooks of flutter curves,
 *  whirl rotor-speed damping and describing-function LCO branches (the Curves view and the Summary headline). */
async function curvesOpts(run, file, d) {
  const pre = [];
  const key = 'curves:' + file;
  const ax = R.sub[key + ':axes'];
  const logx = ax ? ax.logx : d.x.length > 2 && d.x[0] > 0 && d.x[d.x.length - 1] / d.x[0] > 300;
  const logy = ax ? ax.logy : !!d.logy || /^curves_sigma/.test(file);
  {
    if (d.meta && Array.isArray(d.meta.f_pitch) && Array.isArray(d.meta.f_yaw) && d.curves) pre.push(whirlMap(d));
    const fc = /^curves_(readoff|machlist|variation)_/.test(file) ? await flutterCurveSpec(run, file, d) : null;
    if (fc && fc.note) pre.push(el('div.desc.small.cnote', { text: fc.note }));
    // control effectiveness: the sweep past the divergence speed is written as nan (no static equilibrium there)
    // and the ratio is cut at ±3 near it; the plot's "N missing" alone did not say why
    if (/^curves_control_effectiveness/.test(file) && d.curves) {
      const vd = Number((d.meta || {}).V_divergence);
      const ys = Object.values(d.curves).flat();
      const gone = ys.filter((y) => y === null || (typeof y === 'number' && !Number.isFinite(y))).length;
      const capped = ys.some((y) => typeof y === 'number' && Math.abs(y) === 3);
      if (Number.isFinite(vd) && (gone || capped)) {
        pre.push(el('div.desc.small.cnote', { text: `Above the divergence speed V_D = ${fmt(vd, 4)} m/s the flexible wing has no static equilibrium, so there is no effectiveness to draw${gone ? ` (${gone} point${gone > 1 ? 's' : ''} left out)` : ''}.${capped ? ' Close to V_D the ratio grows without bound; the file cuts it at ±3.' : ''}` }));
      }
    }
    // Q32: the VLM incidence sweep's Cm: say about which point it is taken (x_ref) and its sign
    let vlmL = null;
    if (/^curves_vlm_lift/.test(file) && d.curves && 'Cm' in d.curves) {
      const sm = ((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {};
      const xr = Number((d.meta || {}).x_ref ?? sm.x_ref);
      if (Number.isFinite(xr)) vlmL = { titleOf: (g) => (g === 'Cm' ? `Cm about x = ${fmt(xr, 4)} m (positive nose-up)` : g) };
    }
    const rpm = /^curves_whirl_rpm/.test(file) ? {      // damping of every branch over the rotor speed in one chart
      groupOf: () => 'g', labelOf: (n) => n, ylabelOf: () => d.ylabel || 'g', height: 340,
      titleOf: () => `${/_freq/.test(file) ? 'Frequency' : /decay/i.test(d.ylabel || '') ? 'Decay rate' : 'Damping'} over the rotor speed${d.meta && typeof d.meta.velocity === 'number' ? ` at V = ${fmt(d.meta.velocity, 4)} m/s` : ''}`,
      extras: () => (/_freq/.test(file) ? {} : { hlines: [{ y: 0, label: /decay/i.test(d.ylabel || '') ? 'Re λ = 0' : 'g = 0' }] }) } : null;
    // Describing-function LCO branches: the file holds the stable solutions and all solutions; the chart shows each
    // solution once, the stable ones and what is left of the others (the unstable ones, joined to the stable neighbour)
    if (/^curves_lco_df/.test(file) && d.curves) {
      const fin = (v) => typeof v === 'number' && Number.isFinite(v);
      const curves = {};
      for (const [n, y] of Object.entries(d.curves)) {
        const g = n.split(':')[0];
        if (!/:all \d+$/.test(n)) { curves[n] = y; continue; }
        const st = Object.entries(d.curves).filter(([k]) => k.startsWith(`${g}:stable`)).map(([, v]) => v);
        const un = y.map((q, i) => fin(q) && !st.some((v) => fin(v[i]) && Math.abs(v[i] - q) <= 1e-9 * Math.max(1, Math.abs(q))));
        if (un.some(Boolean)) curves[n] = y.map((q, i) => (un[i] || un[i - 1] || un[i + 1] ? q : null));
      }
      d = { ...d, curves };
    }
    const lcoName = (n) => {
      const m = n.match(/^(.*):(stable|all|without friction) (\d+)$/);
      if (!m) return n.split(':')[1] || n;
      const many = Object.keys(d.curves).filter((k) => k.startsWith(`${m[1]}:${m[2]} `)).length > 1;
      return { stable: 'stable LCO', all: 'unstable LCO', 'without friction': 'without friction' }[m[2]] + (many ? `, branch ${m[3]}` : '');
    };
    const dfSummary = /^curves_lco_df/.test(file) && run.files.includes('results.txt')
      ? ((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {} : {};
    // several nonlinear elements (harmonic balance): one amplitude chart per element, "A <element> [deg]"
    const ofGroup = (g) => (g.match(/^(A|mean)(?: (.+))? \[(deg|m)\]$/) || []).slice(1);
    const halfGap = (g) => {
      const [what, name, unit] = ofGroup(g);
      if (what !== 'A') return NaN;
      const all = Array.isArray(dfSummary.elements) ? dfSummary.elements : [];
      const e = all.find((x) => String(x.name).replace(/:/g, '_') === String(name || (d.meta || {}).element).replace(/:/g, '_'));
      return e ? (e.unit === unit ? Number(e.gap) : NaN) : unit === 'deg' ? Number(dfSummary.delta0_deg) : NaN;
    };
    const df = /^curves_lco_df/.test(file) ? {
      order: (ns) => [...ns.filter((n) => /:stable/.test(n)), ...ns.filter((n) => !/:stable/.test(n))],
      labelOf: lcoName,
      titleOf: (g) => ({ 'A/delta0': 'LCO amplitude A/δ0 of the freeplay rotation (δ0 = freeplay half-gap)', 'f [Hz]': 'LCO frequency' }[g]
        || (ofGroup(g).length ? `${ofGroup(g)[0] === 'A' ? 'LCO amplitude' : 'Middle of the motion'}${ofGroup(g)[1] ? ` of ${ofGroup(g)[1]}` : ''}` : g)),
      ylabelOf: (g) => ({ 'A/delta0': 'A/δ0' }[g] || (ofGroup(g).length ? `${ofGroup(g)[0]} [${ofGroup(g)[2]}]` : g)),
      styleOf: (n) => (/:stable/.test(n) ? { width: 3.5, gaps: true } : /:without/.test(n) ? { width: 1.2, gaps: true } : { width: 2, dash: '5 3', gaps: true }),
      extras: (g) => g === 'A/delta0' ? { hlines: [{ y: 1, label: 'half-gap A/δ0 = 1', at: 'left', color: '#8b6550' }] }
        : halfGap(g) > 0
          ? { hlines: [{ y: halfGap(g), label: `half-gap δ0 = ${fmt(halfGap(g), 4)}${ofGroup(g)[2] === 'deg' ? '°' : ' m'}`, at: 'left', color: '#8b6550' }] } : {},
    } : null;
    if (df) pre.push(el('div.desc.small.cnote', { text: `Thick solid: the stable LCO.${Object.keys(d.curves || {}).some((n) => /:all /.test(n)) ? ' Dashed: the unstable LCO; a disturbance must exceed this amplitude to reach the stable one above it.' : ''}${Object.keys(d.curves || {}).some((n) => /:without /.test(n)) ? ' Thin: the stable LCO of the same element without its friction.' : ''} Gaps: no LCO at that speed.${d.meta && d.meta.method === 'harmonic balance' ? ` Method: harmonic balance with ${d.meta.harmonics} harmonic${Number(d.meta.harmonics) === 1 ? '' : 's'}.` : d.meta && d.meta.V_fold !== undefined ? ' Method: describing function (one harmonic).' : ''}` }));
    // time-marching bifurcation sweep: the "diverged:<sweep>" columns are flags (1 = still growing), not data; a growing
    // speed has no LCO amplitude or frequency (the file holds the last, unbounded value), so it is a red mark at the
    // top of the chart instead of a point of the curve
    // runs written before the "diverged:" columns: the flags from summary.bifurcation.kinds_up / kinds_down ("growing")
    if (/^curves_bifurcation/.test(file) && d.curves && !Object.keys(d.curves).some((n) => /^diverged:/.test(n)) && run.files.includes('results.txt')) {
      const sb = await getJson(run, 'results.txt').then((r) => getPath((r && r.summary) || {}, 'bifurcation'), () => null);
      const kl = (v) => (Array.isArray(v) ? v : typeof v === 'string' ? v.split(',') : []).map((q) => String(q).trim());
      const add = {};
      for (const [k, sw] of [['kinds_up', 'sweep up'], ['kinds_down', 'sweep down']]) {
        const ks = kl(sb && sb[k]);
        if (ks.length === d.x.length && ks.includes('growing') && Object.keys(d.curves).some((n) => n.endsWith(`:${sw}`))) add[`diverged:${sw}`] = ks.map((q) => (q === 'growing' ? 1 : 0));
      }
      if (Object.keys(add).length) d = { ...d, curves: { ...d.curves, ...add } };
    }
    const bif = /^curves_bifurcation/.test(file) && Object.keys(d.curves || {}).some((n) => /^diverged:/.test(n)) ? (() => {
      const flags = {}; const series = {};
      for (const [n, v] of Object.entries(d.curves)) if (/^diverged:/.test(n)) flags[n.split(':').slice(1).join(':')] = v;
      for (const [n, v] of Object.entries(d.curves)) {
        if (/^diverged:/.test(n)) continue;
        const f = flags[n.split(':').slice(1).join(':')];
        series[n] = f ? v.map((y, i) => (f[i] ? null : y)) : v;
      }
      const xs = d.x.filter((_, i) => Object.values(flags).some((f) => f[i]));
      const marks = (g) => {
        const top = Math.max(...Object.entries(series).filter(([n]) => n.split(':')[0] === g).flatMap(([, v]) => v).filter((y) => Number.isFinite(y)));
        return Number.isFinite(top) ? xs.map((x, j) => ({ x, y: top, color: '#b84d48', label: '' })) : [];
      };
      // the speeds per sweep (the up and down sweeps may diverge from different speeds), runs of consecutive points as a range
      const runsOf = (f) => { const out = []; let a = -1; for (let i = 0; i <= d.x.length; i++) { if (i < d.x.length && f[i]) { if (a < 0) a = i; } else if (a >= 0) { out.push(a === i - 1 ? fmt(d.x[a], 3) : `${fmt(d.x[a], 3)}–${fmt(d.x[i - 1], 3)}`); a = -1; } } return out.join(', '); };
      const per = Object.entries(flags).filter(([, f]) => f.some(Boolean)).map(([sw, f]) => `${sw} V = ${runsOf(f)} m/s`).join('; ');
      if (xs.length) pre.push(el('div.desc.small.cnote', { text: `Red marks at the top: the response was still growing (${per}): no limit cycle, so no amplitude or frequency there.` }));
      // U36: the sweep down dashed on top of the solid sweep up, so both show where they coincide
      return { series, hooks: { extras: (g) => ({ marks: marks(g) }), styleOf: (n) => (/:sweep down$/.test(n) ? { gaps: true, width: 1.5, dash: '6 4' } : { gaps: true, width: 3 }) } };
    })() : null;
    // loop transfer Bode plots (B60): 0 dB and ±180° lines, the gain crossovers marked with the phase margin and the
    // phase crossovers with the gain margin there (read from the curves themselves); a Nyquist plot follows
    const bodeM = /^curves_bode/.test(file) && d.curves ? (() => {
      const nm = Object.keys(d.curves), mag = nm.find((n) => /^\|L\|/.test(n)), ph = nm.find((n) => /^phase/.test(n));
      if (!mag || !ph) return null;
      const M = d.curves[mag], P = d.curves[ph], X = d.x;
      const cross = (y, lvl) => { const out = []; for (let i = 1; i < X.length; i++) { const a = y[i - 1] - lvl, b = y[i] - lvl; if (Number.isFinite(a) && Number.isFinite(b) && a * b < 0) { const t = a / (a - b); out.push([X[i - 1] + t * (X[i] - X[i - 1]), i - 1, t]); } } return out; };
      const at = (y, i, t) => y[i] + t * (y[i + 1] - y[i]);
      const pr = P.filter(Number.isFinite), lo = Math.min(...pr), hi = Math.max(...pr);
      const odd = []; for (let k = Math.ceil((lo - 180) / 360); 180 + 360 * k <= hi; k++) odd.push(180 + 360 * k);
      const gc = cross(M, 0).map(([x, i, t]) => { const p = at(P, i, t); const pm = 180 - Math.min(...odd.concat([180, -180]).map((o) => Math.abs(p - o))); return { x, p, pm }; });
      const pc = odd.flatMap((o) => cross(P, o).map(([x, i, t]) => ({ x, o, m: at(M, i, t) })));
      const mt = d.meta || {};
      const fpm = typeof mt.w_pm === 'number' ? mt.w_pm / (2 * Math.PI) : null;
      const near = gc.length && fpm !== null ? gc.reduce((a, b) => (Math.abs(b.x - fpm) < Math.abs(a.x - fpm) ? b : a)) : null;
      const gov = pc.length ? pc.reduce((a, b) => (Math.abs(b.m) < Math.abs(a.m) ? b : a)) : null;
      const extras = (g) => (g === mag.split(':')[0] ? { hlines: [{ y: 0, label: '0 dB' }],
        marks: gc.map((c) => ({ x: c.x, y: 0, color: c === near ? '#b84d48' : '#4a5753', label: `${c === near ? `PM ${fmt(mt.pm_deg ?? c.pm, 3)}°` : `crossover, phase ${fmt(c.p, 3)}°`} at ${fmt(c.x, 3)} Hz` })) }
        : g === ph.split(':')[0] ? { hlines: odd.map((o) => ({ y: o, label: `${o}°` })),
          // V29: more than two phase crossovers: only the governing one (smallest |L| distance from 0 dB) is labelled on
          // the chart, every one is listed under it (the labels overlapped each other and the curve)
          marks: pc.map((c) => ({ x: c.x, y: c.o, color: c === gov || pc.length <= 2 ? '#b84d48' : '#4a5753',
            label: pc.length <= 2 || c === gov ? `${pc.length > 2 ? 'governs: ' : ''}|L| ${fmt(c.m, 3)} dB → GM ${c.m > 0 ? 'lower' : 'upper'} ${fmt(-c.m, 3)} dB at ${fmt(c.x, 3)} Hz` : '' })) } : {});
      if (pc.length > 2) pre.push(el('div.desc.small.cnote', { text: `Phase crossovers (±180°): ${[...pc].sort((p1, p2) => p1.x - p2.x).map((c) => `${fmt(c.x, 3)} Hz: GM ${c.m > 0 ? 'lower' : 'upper'} ${fmt(-c.m, 3)} dB${c === gov ? ' (governs)' : ''}`).join(' · ')}.` }));
      pre.push(el('div.desc.small.cnote', { text: `Gain crossover (|L| = 0 dB): the phase margin is the distance of the phase from ±180° there. Phase crossover (±180°): the gain margin is the distance of |L| from 0 dB there; |L| above 0 dB gives a lower gain margin (the gain may drop that much). ${typeof mt.P === 'number' ? `Open loop: P = ${mt.P} unstable poles; Nyquist: N = ${mt.N_ccw ?? '?'} counter-clockwise encirclements of −1${mt.nyquist_stable === true ? ' = P: the closed loop is stable' : mt.nyquist_stable === false ? ' ≠ P: the closed loop is unstable' : ''}.` : ''}` }));
      const after = (main) => {
        const re = M.map((m, i) => Math.pow(10, m / 20) * Math.cos(P[i] * Math.PI / 180)), im = M.map((m, i) => Math.pow(10, m / 20) * Math.sin(P[i] * Math.PI / 180));
        const box = plotBox(main, `Nyquist plot of L(iω): from (${fmt(re[0], 3)}, ${fmt(im[0], 3)}) at ${fmt(X[0], 3)} Hz to ${fmt(X[X.length - 1], 3)} Hz (ω > 0 only; the mirror image for ω < 0 is not drawn)`);
        newPlot(box, { height: 320, xlabel: 'Re L', ylabel: 'Im L', legend: false, padX: true })
          .setSeries([{ name: 'L(iω)', x: re, y: im, color: seriesColor(0) }]).setMarks([{ x: -1, y: 0, label: '−1', color: '#b84d48' }])
          .setHLines([{ y: 0, label: '' }]).render();
      };
      return { extras, ylabelOf: (g) => g, after };
    })() : null;
    // smallest singular values (B62): log axes, readable labels, the minimum marked
    if (/^curves_sigma/.test(file) && d.curves) {
      // what the minima guarantee (simultaneous, independent changes in all broken loops; the summary formula)
      const mn = (re) => { const n = Object.keys(d.curves).find((k) => re.test(k)); return n ? Math.min(...d.curves[n].filter(Number.isFinite)) : null; };
      const a = mn(/I \+ L$/), b = mn(/L\^-1$/), db = (g) => fmt(20 * Math.log10(g), 3), ph = (x) => fmt(2 * Math.asin(Math.min(x, 2) / 2) * 180 / Math.PI, 3);
      const part = [];
      if (a !== null && a < 1) part.push(`min σ_min(I + L) = ${fmt(a, 3)}: every loop gain may change by ${db(1 / (1 + a))} .. +${db(1 / (1 - a))} dB or its phase by ±${ph(a)}°`);
      if (b !== null) part.push(`min σ_min(I + L⁻¹) = ${fmt(b, 3)}: ${b < 1 ? `${db(1 - b)} .. ` : ''}+${db(1 + b)} dB or ±${ph(b)}°`);
      pre.push(el('div.desc.small.cnote', { text: `The closer σ_min comes to 0, the closer the closed loop is to instability. ${part.join('; ')} (all loops at once, without losing stability).` }));
    }
    const sig = /^curves_sigma/.test(file) && d.curves ? {
      labelOf: (n) => `σ_min(${n.split(':').slice(1).join(':').replace(/\^-1/, '⁻¹')})`,
      titleOf: () => 'Smallest singular value σ_min over frequency', ylabelOf: () => 'σ_min',
      extras: () => ({ marks: Object.entries(d.curves).map(([n, v], j) => {
        let k = -1; v.forEach((y, i) => { if (Number.isFinite(y) && (k < 0 || y < v[k])) k = i; });
        return k < 0 ? null : { x: d.x[k], y: v[k], color: seriesColor(j), label: `min ${fmt(v[k], 3)} at ${fmt(d.x[k], 3)} Hz` };
      }).filter(Boolean) }) } : null;
    // UVLM state-space roots (B19/B20): each column is one root followed by the solver from the first speed and named
    // by the structural mode it starts from; jumps (two roots exchanging character) are pointed out, the solver's
    // crossing is marked, and the damping ratio's sign (positive = damped, unlike g of the V-g plot) is said
    const greek = (s) => String(s).replace(/\bzeta\b/g, 'ζ').replace(/\blambda\b/g, 'λ');
    const uss = /^curves_uvlm_ss_(damping|frequency)/.test(file) && d.curves ? await (async () => {
      const isD = /damping/.test(file);
      const fq = isD ? await getJson(run, 'curves_uvlm_ss_frequency.txt').catch(() => null) : d;
      const sm = ((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {};
      const fx = sm.flutter_uvlm_state_space || {};
      const F = fq && fq.curves ? fq.curves : {};
      const lab = (n) => (F[n] && Number.isFinite(F[n][0]) ? `root from ${n} (${fmt(F[n][0], 3)} Hz at ${fmt(fq.x[0], 3)} m/s)` : n);
      const jumps = [];
      for (const v of Object.values(F)) for (let i = 1; i < v.length; i++) if (Math.abs(v[i] - v[i - 1]) > 0.15 * Math.abs(v[i - 1])) { jumps.push([fq.x[i - 1], fq.x[i]]); break; }
      const jtxt = jumps.length ? ` Between ${fmt(jumps[0][0], 3)} and ${fmt(jumps[0][1], 3)} m/s two roots exchange character (the jump in frequency and damping): the solver follows each root through that step, so a line keeps the name of the mode it started from; the PK V–g plot follows its roots on its own and may name the flutter root differently.` : '';
      pre.push(el('div.desc.small.cnote', { text: `Roots of the linearised UVLM state space, followed from speed to speed by the solver (not sorted by frequency).${jtxt}${isD ? ' The damping is drawn as g = −2ζ (ζ = −Re λ/|λ| of the file) so that it reads like the V–g plot: above zero = unstable.' : ''}` }));
      const V = fx.velocity, f = fx.freq_hz;
      const mk = typeof V === 'number' ? [{ x: V, y: isD ? 0 : f, color: '#b84d48', label: `flutter ${fmt(V, 4)} m/s, ${fmt(f, 4)} Hz (state space, root from mode ${fx.mode ?? '?'})` }] : [];
      // Q20: g = −2ζ, the sign of the V–g plot of the same run (positive = unstable)
      const series = isD ? Object.fromEntries(Object.entries(d.curves).map(([n, v]) => [n, v.map((z) => (Number.isFinite(z) ? -2 * z : z))])) : null;
      return { groupOf: () => 'g', labelOf: lab, height: 300, ...(series ? { series } : {}),
        titleOf: () => (isD ? 'UVLM state space: damping g = −2ζ (positive = unstable)' : 'UVLM state space: frequency'),
        ylabelOf: () => (isD ? 'g = −2ζ' : greek(d.ylabel || 'f [Hz]')),
        extras: () => ({ marks: mk, hlines: isD ? [{ y: 0, label: 'g = 0 (above: unstable)', at: 'left' }] : [] }) };
    })() : null;
    // output PSD of unit-σ turbulence (B40): the unit of each chart, per rad/s or per Hz
    const psd = /psd/i.test(file) && d.curves && /^psd$/i.test(String(d.ylabel || '').trim()) ? (() => {
      const per = d.psdHz ? 'Hz' : '(rad/s)';
      const uu = (g) => { if (/^eta$/.test(g)) return `1/${per}`; if (/^etadd$/.test(g)) return `1/s⁴ per ${per}`; const u = unitOf(g); return u ? `${/ /.test(u) ? `(${u.replace(/ /g, '·')})` : u}²/${per}` : `per ${per}`; };
      pre.push(el('div.desc.small.cnote', { text: `Power spectral density of each output for turbulence of rms σ = 1 m/s (scale with σ²).${Object.keys(d.curves).some((n) => /^eta/.test(n)) ? ' η = modal coordinate in the scale of the mode shapes.' : ''} ${d.psdHz ? 'Per Hz: f = ω/2π, S(f) = 2π S(ω).' : 'The Curves view reads it per Hz ("frequency in Hz").'}` }));
      return { ylabelOf: (g) => `PSD [${uu(g)}]`, order: (ns) => [...ns.filter((n) => !/^eta/.test(n)), ...ns.filter((n) => /^eta/.test(n))],
        titleOf: (g) => { const sn = signalName(g); return { eta: 'η · modal coordinates', etadd: 'η̈ · modal accelerations' }[g] || (sn.name !== g ? `${sn.name}${sn.method ? ` (${sn.method.split(' ')[0]})` : ''}` : g.replace(/_/g, ' ')); } };
    })() : null;
    // 1-cos gust envelope (B37): loads first with their unit, the modal coordinates said for what they are, how many
    // gradients came from the sweep and how many the refinement added, the critical gradient marked
    const genv = /^curves_gust_envelope/.test(file) && d.curves ? await (async () => {
      const sm = ((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {};
      const gr = sm.gust_refine && typeof sm.gust_refine === 'object' ? sm.gust_refine : {};
      const add = typeof gr.added === 'number' ? gr.added : 0;
      const crit = sm.critical_output, Hc = sm.critical_H && typeof sm.critical_H === 'object' ? sm.critical_H : {};
      const hasEta = Object.keys(d.curves).some((n) => /^eta:/.test(n));
      pre.push(el('div.desc.small.cnote', { text: `${d.x.length} gust gradients H: ${d.x.length - add} of the sweep${add ? ` + ${add} added by the refinement around H = ${fmt(gr.sweep_H, 4)} m (${gr.rounds ?? add} refinement round${(gr.rounds ?? add) === 1 ? '' : 's'})` : ''}. Each point is the largest |value| of the time response at that H; the critical gradient of each output is marked.${hasEta ? ' η = modal coordinate of each mode, in the scale of the mode shapes (no physical unit).' : ''}` }));
      const nm = (g) => signalName(g).name;
      return { order: (ns) => [...ns.filter((n) => !/^eta/.test(n)), ...ns.filter((n) => /^eta/.test(n))],
        titleOf: (g, ns) => (g === 'eta' ? 'Modal coordinates η · peak |η|' : ns.length === 1 ? nm(ns[0]) : g),
        ylabelOf: (g) => (g === 'eta' ? 'peak |η|' : `peak |${nm(g).replace(/^.* (?=[FM][xyz]$)/, '')}|${unitOf(g) ? ` [${unitOf(g)}]` : ''}`),
        extras: (g) => {
          const ns = Object.keys(d.curves).filter((n) => (g === 'eta' ? /^eta:/.test(n) : n === g));
          return { marks: ns.map((n) => {
            const H = Hc[n], i = typeof H === 'number' ? d.x.findIndex((x) => Math.abs(x - H) < 1e-6 * Math.max(1, H)) : -1;
            return i < 0 || g === 'eta' && n !== ns[0] ? null : { x: H, y: d.curves[n][i], color: '#b84d48', label: `${n === crit ? 'critical output · ' : ''}worst H = ${fmt(H, 4)} m` };
          }).filter(Boolean) };
        } };
    })() : null;
    // several curves of one quantity (one y label, plain names: "mode 1" ... of the UVLM state space, flexible /
    // rigid, backward / forward whirl): one chart with the file's title and y label, not one chart per curve
    // titled by the curve's name; a generic y label ("coefficient": CL next to Cm) keeps one chart per curve
    const names = Object.keys(d.curves || {});
    // whirl sweep (curves_whirl_damping): "zeta <mode>" and "freq/rev <mode>" of every mode in two charts, damping and
    // frequency per rev, each mode in the same colour in both (same order) and named by its mode in the legend
    const wg = whirlCurveGroups(names);
    const wd = wg ? { ...wg, height: 280,
      ylabelOf: (g) => (g === 'zeta' ? greek(d.ylabel || 'zeta') : 'ω / Ω [per rev]'),
      extras: (g) => (g === 'zeta' ? { hlines: [{ y: 0, label: 'ζ = 0 (positive = damped, negative = flutter)' }] } : {}) } : null;
    const damp = /zeta|damping/i.test(`${d.ylabel || ''} ${d.title || ''}`);
    const yl1 = String(d.ylabel || '').trim();
    const br = !wd && !rpm && !df && !fc && !sig && !uss && !genv && !psd && names.length > 1 && names.every((n) => !/[:[]/.test(n)) && yl1 && (!/,/.test(yl1) || /^curves_tsd_pitch/.test(file))
      && !/^(coefficient|coefficients|value|values|y)$/i.test(yl1) ? {
      groupOf: () => 'g', labelOf: (n) => String(n).replace(/_/g, ' '), ylabelOf: () => greek(d.ylabel || ''), height: 300,
      titleOf: () => greek(d.title || file),
      extras: () => (damp ? { hlines: [{ y: 0, label: /zeta/i.test(d.ylabel || '') ? 'ζ = 0 (positive = damped, negative = flutter)' : 'damping = 0' }] } : {}) } : null;
    const frq = /^curves_freqresp_(amplitude|phase)/.exec(file);
    const fr = frq ? freqHooks(names, frq[1] === 'phase') : null;
    if (fr && fr.several) pre.push(el('div.desc.small.cnote', { text: `${fr.styles}: the same station load by each method chosen.` }));
    return { pre, titled: !!(br || uss || wd), series: fc ? fc.series : bif ? bif.series : uss && uss.series ? uss.series : d.curves, logx, logy,
      after: bodeM ? bodeM.after : null,
      hooks: { ...(br || {}), ...(wd || {}), ...(vlmL || {}), ...(rpm || {}), ...(df || {}), ...(fc ? fc.hooks : {}), ...(bif ? bif.hooks : {}),
        ...(bodeM ? { extras: bodeM.extras, ylabelOf: bodeM.ylabelOf } : {}), ...(sig || {}), ...(uss || {}), ...(genv || {}), ...(psd || {}), ...(fr || {}) } };
  }
}

/** Summary card of a run that solved the flutter boundary at several Mach numbers or parameter values: the speed
 *  (and the flutter speed index) over that quantity and one row per solution. The tiles and the V-g plot show one of them. */
async function boundaryCard(run, file, main) {
  const d = await getJson(run, file);
  const fin = (v) => typeof v === 'number' && Number.isFinite(v);
  const isMach = /^curves_machlist_/.test(file), meth = (file.match(/_([a-z0-9]+)\.txt$/i) || [])[1] || '';
  const spec = await flutterCurveSpec(run, file, d), meta = d.meta || {};
  const rows = Array.isArray(meta.rows) ? meta.rows : [];
  const series = Object.fromEntries(Object.entries(spec.series).filter(([n, y]) => ['V_f', 'FSI'].includes(n.split(':')[0]) && y.some(fin)));
  const many = byPrefix(run, /^curves_(machlist|variation)_.*\.txt$/i).length > 1;
  const xName = isMach ? 'Mach number' : String(meta.variation1 || d.xlabel || 'parameter');
  const body = el('div.rhl-body');
  main.append(el('div.card.rheadline.rboundary', {}, el('div.rhl-head', {},
    el('h4', { text: `Flutter speed over ${isMach ? 'the Mach number' : 'the varied parameter'}${many ? ` · ${methodLabel(meth)}` : ''}` }),
    el('button.btn.small', { type: 'button', title: 'Open the Curves view with every quantity', onclick: () => showView('curves', { curves: file }) }, 'Open in Curves →')), body));
  // the unit of a parameter belongs to its name: "frequency of mode 2 [Hz]"
  if (Object.keys(series).length && d.x.length > 1) {
    const { extras, ...hooks } = spec.hooks;
    groupedCharts(body, el('div'), { x: d.x, series, xlabel: xName, key: `sum:${file}`, height: 200, ...hooks,
      extras: (g) => { const e = extras(g); const ns = Object.keys(series).filter((n) => hooks.groupOf(n) === g);
        return { ...e, marks: ns.length === 1 ? d.x.flatMap((x, i) => (fin(series[ns[0]][i]) ? [{ x, y: series[ns[0]][i], label: '' }] : [])) : [] }; } });
  } else if (!Object.keys(series).length) body.append(el('div.desc', { text: 'No flutter or divergence was found in the speed range at any of these values.' }));
  if (rows.length) {
    const kindOf = (r) => (r.kind === 'none' ? 'no instability in the speed range' : r.kind === 'unstable-at-start' ? `already unstable at the lowest speed${fin(r.speed_upper_bound) ? ` (${fmt(r.speed_upper_bound, 4)} m/s)` : ''}` : r.kind);
    const cols = [['mach', 'Mach'], ['value1', String(meta.variation1 || 'value')], ['value2', String(meta.variation2 || 'second value')], ['aero_method', 'aerodynamics'], ['kind', 'result'],
      ['density', 'density [kg/m³]'], ['V_f', 'speed TAS [m/s]'], ['V_eas', 'speed EAS [m/s]'], ['f_f', 'frequency [Hz]'], ['q_f', 'dynamic pressure [Pa]'], ['FSI', 'flutter speed index'], ['matched_altitude', 'matched altitude [m]']]
      .filter(([k]) => rows.some((r) => (typeof r[k] === 'string' ? r[k] : fin(r[k]))));
    const cell = (r, k) => (k === 'kind' ? kindOf(r) : k === 'aero_method' ? String(r[k]).toUpperCase().replace('SONIC', 'sonic panels') : fin(r[k]) ? Number(r[k].toPrecision(5)) : r[k] ?? null);
    body.append(el('div.rscroll', {}, gridTable(cols.map((c) => c[1]), rows.map((r) => cols.map(([k]) => cell(r, k))))));
  }
  const at = isMach ? await getJson(run, 'results.txt').then((r) => getPath((r && r.summary) || {}, `flutter_${meth}.mach`), () => null) : null;
  body.append(el('div.desc.small', { text: isMach
    ? `Each point is its own solution at the density in the table.${fin(at) ? ` The tiles above and the damping plot below are the one at Mach ${fmt(at, 4)}.` : ''}`
    : 'Each point is its own solution. The tiles above and the damping plot below are the unchanged model.' }));
}

/** Flutter curves (read-off at assumed damping, boundary versus Mach, parameter variation): one chart per
 *  quantity with plain titles and units, the matched altitude at each Mach, the baseline and the
 *  margin-factor x V_D line (EAS) when results.txt has a flutter margin. */
async function flutterCurveSpec(run, file, d) {
  const kind = file.match(/^curves_(readoff|machlist|variation)_/)[1];
  const meth = (file.match(/_([a-z0-9]+)\.txt$/i) || [])[1] || '';
  const sm = ((await getJson(run, 'results.txt').catch(() => null)) || {}).summary || {};
  const mg = sm[`flutter_${meth}_margin`];
  const meta = d.meta || {};
  const rows = Array.isArray(meta.rows) ? meta.rows : [];
  const series = { ...d.curves };
  // EAS of the matched point (meta rows) next to the TAS speeds, so the V_D line (EAS) has a curve to compare with
  if (kind === 'machlist' && rows.length === d.x.length && rows.some((r) => typeof r.matched_V_eas === 'number')) series.matched_V_eas = rows.map((r) => r.matched_V_eas ?? null);
  if (kind === 'machlist' && rows.length === d.x.length && rows.some((r) => typeof r.V_eas === 'number') && !('V_eas' in series)) series.V_eas = rows.map((r) => r.V_eas ?? null);
  const base = (n) => n.split(':')[0];
  const GROUP = { V_f: 'speed', V_eas: 'speed', matched_V: 'speed', matched_V_eas: 'speed', V_f_sweep: 'speed', f_f: 'freq', matched_f: 'freq',
    q_f: 'q', matched_altitude: 'alt', mode: 'mode', FSI: 'fsi', matched_FSI: 'fsi', freq_ratio: 'ratio' };
  const TITLE = { speed: 'Flutter speed', freq: 'Flutter frequency', q: 'Flutter dynamic pressure', alt: 'Matched altitude (V_f = M a(h))', fsi: 'Flutter speed index', ratio: 'Flutter frequency over the reference frequency', mode: 'Critical branch (structural mode)' };
  const YL = { speed: 'V [m/s]', freq: 'f [Hz]', q: 'q [Pa]', alt: 'altitude [m]', fsi: 'FSI', ratio: 'ω_f / ω_α', mode: 'mode' };
  const NAME = { V_f: 'V_f TAS', V_eas: 'V_f EAS', matched_V: 'V_f TAS, matched', matched_V_eas: 'V_f EAS, matched', f_f: 'f_f', matched_f: 'f_f, matched', q_f: 'q_f', matched_altitude: 'matched altitude', FSI: 'FSI', matched_FSI: 'FSI, matched', freq_ratio: 'ω_f / ω_α', mode: 'critical branch', V_f_sweep: 'V_f (sweep crossing)' };
  // variation: series j belongs to values2[j - 1] of the second parameter
  const v2 = meta.variation2, vals2 = Array.isArray(meta.values2) ? meta.values2 : [];
  const v2name = v2 ? String(v2).replace(/\s*\[[^\]]*\]\s*$/, '') : '';
  const v2unit = v2 ? ((String(v2).match(/\[([^\]]+)\]\s*$/) || [])[1] || '') : '';
  const labelOf = (n) => {
    const [b, j] = n.split(':');
    if (j !== undefined && vals2[Number(j) - 1] !== undefined) return `${fmt(vals2[Number(j) - 1], 4)}${v2unit ? ` ${v2unit}` : ''}`;
    return NAME[b] || b.replace(/_/g, ' ');
  };
  const groupOfN = (n) => GROUP[base(n)] || base(n);
  const fac = mg && typeof mg.required === 'number' ? mg : null;
  const extras = (g) => {
    const hl = [], mk = [];
    if (g === 'speed' && fac) hl.push({ y: fac.required, label: `required ${fmt(fac.required, 4)} m/s EAS (margin factor × V_D)`, dash: '7 4', color: '#6a4c93' });
    if (g === 'speed' && typeof meta.baseline_V_f === 'number') hl.push({ y: meta.baseline_V_f, label: `baseline V_f = ${fmt(meta.baseline_V_f, 4)} m/s`, dash: '3 3', color: '#4a5753' });
    if (g === 'alt' && Array.isArray(series.matched_altitude)) {
      series.matched_altitude.forEach((h, i) => { if (typeof h === 'number') mk.push({ x: d.x[i], y: h, label: `h = ${fmt(h, 4)} m`, color: '#b84d48' }); });
    }
    return { hlines: hl, marks: mk };
  };
  const notes = [];
  if (kind === 'readoff') notes.push('Read-off: crossing of g = g_s on the computed V–g curves (not a re-solution with that damping).');
  if (kind === 'machlist') notes.push('Per Mach: V_f, f_f, q_f at the given density; matched point: the altitude where V_f = M a(h) in the atmosphere of the run.');
  if (kind === 'variation' && v2) notes.push(`One line per ${v2name || 'case'}; x = ${meta.variation1 || d.xlabel || 'parameter'}.`);
  if (fac) notes.push(`Flutter margin: required ${fmt(fac.required, 4)} m/s EAS${typeof fac.margin === 'number' ? `, margin ${fac.margin >= 0 ? '+' : ''}${fmt(100 * fac.margin, 3)} % (${fac.compliant === false ? 'NOT compliant' : 'compliant'})` : ''}; compare it with the EAS curves.`);
  return { series, note: notes.join(' '), hooks: { groupOf: groupOfN, labelOf, titleOf: (g) => (TITLE[g] || g.replace(/_/g, ' ')) + (kind === 'variation' && v2name ? ` · per ${v2name}` : ''), ylabelOf: (g) => YL[g] || g.replace(/_/g, ' '), extras } };
}

// ---------------------------------------------------------------- TSD
async function renderTsd(run, main, ctrls, opt = {}) {
  loading(main, 'TSD');
  const d = await getJson(run, 'tsd_steady.txt');
  clear(main);
  const ny = d.y.length;
  const st = R.sub.tsd || (R.sub.tsd = { norm: true, every: Math.max(1, Math.round(ny / 6)) });
  if (opt.headline) {                      // Summary headline: the chordwise Cp plot alone, full width
    const p = newPlot(main, { height: 220, xlabel: 'x/c (station extent)', ylabel: 'Cp (axis inverted, suction up)', invertY: true, padX: false });
    const ser = [];
    for (let j = 0; j < ny; j += Math.max(1, Math.round(ny / 6))) {
      const xs = d.x[j]; const x0 = Math.min(...xs), x1 = Math.max(...xs);
      ser.push({ name: `y = ${fmt(d.y[j], 3)} m`, x: xs.map((x) => (x - x0) / ((x1 - x0) || 1)), y: d.cp[j], color: seriesColor(ser.length) });
    }
    p.setSeries(ser).setHLines([{ y: d.cp_star, label: `critical Cp* ${fmt(d.cp_star, 3)}`, dash: '6 3', color: '#b84d48' }]).render();
    return;
  }
  // tile labels and digits as on the Summary (result_tiles: "critical Cp*")
  // the true iteration count: residuals[0] is the start (1.0) before the first sweep, so it is one longer than the count
  const tres = run.files.includes('results.txt') ? await getJson(run, 'results.txt').catch(() => null) : null;
  const itN = tres && tres.summary && Number.isFinite(Number(tres.summary.tsd_mean_iterations)) ? Number(tres.summary.tsd_mean_iterations) : Math.max(0, (d.residuals || []).length - 1);
  const nShape = Number((tres && tres.summary && tres.summary.tsd_static_iterations) || 0);
  main.append(el('div.stats', {}, stat('Mach', fmt(d.mach, 4), '', true), stat('critical Cp*', fmt(d.cp_star, 5)),
    stat('converged', d.converged ? 'yes' : 'no'),
    // on a statically deformed wing the flow comes from the shape loop: its rounds count, not the 0 sweeps after it
    nShape > 0 ? stat('shape iterations', String(nShape)) : stat('iterations', String(itN)), stat('stations', String(ny))));
  const row1 = el('div.plots', { style: { gridTemplateColumns: 'minmax(0,1.3fr) minmax(0,1fr)' } });
  main.append(row1);
  const b1 = plotBox(row1, d.cp_lower ? 'Chordwise Cp (solid: upper surface, dashed: lower surface)' : 'Chordwise Cp (upper / mean surface)');
  const b2 = el('div.plotbox', {}, el('div.ptitle', { text: 'Cp on the planform' }));
  row1.append(b2);
  const vbox = el('div', { style: { height: '300px', position: 'relative' } }); b2.append(vbox);
  const v3 = new View3D(vbox, { export: true, view: 'top', triad: true, wheelGate: true, onHover: (f) => f.data || '' });
  onCleanup(() => v3.destroy());
  const cb = colorbar(); vbox.append(cb.el);
  const p1 = newPlot(b1, { height: 300, xlabel: st.norm ? 'x/c' : 'x [m]', ylabel: 'Cp', invertY: true, padX: false });
  // boundary layer (tsd_reynolds): displacement thickness and skin friction, same stations, colours and dashes as the Cp plot
  const bl = d.boundary_layer || null;
  let pd = null, pf = null;
  if (bl) {
    const row2 = el('div.plots', { style: { gridTemplateColumns: 'minmax(0,1fr) minmax(0,1fr)', marginTop: '10px' } });
    main.append(row2);
    const two = bl.dstar_lower ? ' (solid: upper, dashed: lower surface)' : '';
    pd = newPlot(plotBox(row2, `Displacement thickness${two}`), { height: 240, ylabel: 'δ* [% of the chord]', padX: false });
    pf = newPlot(plotBox(row2, `Skin friction${two}`), { height: 240, ylabel: 'Cf', padX: false });
  }
  const drawLayer = () => {
    const sd = [], sf = [];
    for (let j = 0, n = 0; j < ny; j += st.every, n++) {
      const xs = d.x[j], x0 = Math.min(...xs), c = (Math.max(...xs) - x0) || 1, col = seriesColor(n);
      const xx = st.norm ? xs.map((x) => (x - x0) / c) : xs;
      for (const tail of ['', '_lower']) {
        if (!bl[`dstar${tail}`]) continue;
        const o = { name: `y = ${fmt(d.y[j], 3)} m${tail ? ' (lower)' : ''}`, x: xx, color: col, ...(tail ? { dash: '5 3', noLegend: true } : {}) };
        sd.push({ ...o, y: bl[`dstar${tail}`][j].map((v) => 100 * v / c) });
        sf.push({ ...o, y: bl[`cf${tail}`][j] });
      }
    }
    const xlabel = st.norm ? 'x/c (station extent)' : 'x [m]';
    pd.setOptions({ xlabel }).setSeries(sd).render();
    pf.setOptions({ xlabel }).setSeries(sf).setHLines([{ y: 0, label: 'separated below 0', dash: '6 3', color: '#b84d48' }]).render();
  };
  const draw = () => {
    const ser = [];
    for (let j = 0, n = 0; j < ny; j += st.every, n++) {
      const xs = d.x[j];
      const x0 = Math.min(...xs), x1 = Math.max(...xs);
      const xx = st.norm ? xs.map((x) => (x - x0) / ((x1 - x0) || 1)) : xs;
      const col = seriesColor(n);
      ser.push({ name: `y = ${fmt(d.y[j], 3)} m`, x: xx, y: d.cp[j], color: col });
      // the lower surface of a lifting wing, dashed in the colour of the same station
      if (d.cp_lower && d.cp_lower[j]) ser.push({ name: `y = ${fmt(d.y[j], 3)} m (lower)`, x: xx, y: d.cp_lower[j], color: col, dash: '5 3', noLegend: true });
    }
    if (bl) drawLayer();
    p1.setOptions({ xlabel: st.norm ? 'x/c (station extent)' : 'x [m]' }).setSeries(ser)
      .setHLines([{ y: d.cp_star, label: `Cp* ${fmt(d.cp_star, 3)}`, dash: '6 3', color: '#b84d48' }]).render();
  };
  // planform map: cells between neighbouring grid points
  let lim = 0; for (const r of d.cp) for (const v of r) lim = Math.max(lim, Math.abs(v));
  lim = lim || 1;
  const faces = [];
  for (let j = 0; j + 1 < ny; j++) {
    const n = Math.min(d.x[j].length, d.x[j + 1].length);
    for (let i = 0; i + 1 < n; i++) {
      const v = 0.25 * (d.cp[j][i] + d.cp[j][i + 1] + d.cp[j + 1][i] + d.cp[j + 1][i + 1]);
      faces.push({ pts: [[d.x[j][i], d.y[j], 0], [d.x[j][i + 1], d.y[j], 0], [d.x[j + 1][i + 1], d.y[j + 1], 0], [d.x[j + 1][i], d.y[j + 1], 0]],
        fill: diverging(-v / lim), stroke: null, data: `y ${fmt(d.y[j], 3)}  x ${fmt(d.x[j][i], 3)}  Cp ${fmt(v, 4)}` });
    }
  }
  // root and tip stations named, the free stream as an arrow ahead of the mid-span leading edge (x downstream)
  const lines = [], labels = [];
  const stn = (j) => { const xs = d.x[j]; const a = Math.min(...xs), b = Math.max(...xs); return { le: a, c: b - a, mid: 0.5 * (a + b), y: d.y[j] }; };
  if (ny > 1) {
    const r0 = stn(0), r1 = stn(ny - 1), rm = stn(Math.floor(ny / 2));
    labels.push({ p: [r0.mid, r0.y, 0], text: `${r0.y ? 'first station' : 'root'} y = ${fmt(r0.y, 3)} m`, dx: -30, dy: 18 }, { p: [r1.mid, r1.y, 0], text: `last station y = ${fmt(r1.y, 3)} m`, dx: -30, dy: -8 });
    const c = rm.c || 1, xa = rm.le - 0.9 * c, xb = rm.le - 0.2 * c, h = 0.12 * c, col = '#3d4a45';
    lines.push({ a: [xa, rm.y, 0], b: [xb, rm.y, 0], color: col, width: 1.6 },
      { a: [xb, rm.y, 0], b: [xb - h, rm.y + 0.6 * h, 0], color: col, width: 1.6 }, { a: [xb, rm.y, 0], b: [xb - h, rm.y - 0.6 * h, 0], color: col, width: 1.6 });
    labels.push({ p: [xa, rm.y, 0], text: 'flow', dx: -10, dy: -8 });
  }
  cb.set(lim, -lim, 'Cp (red = suction)', 'div', (x) => fmt(x, 3));     // before the fit: its height sets the bottom room
  v3.setScene({ faces, lines, labels }).fit(); v3.render();
  // E6: the wing sections of the mean flow (tsd_sections: span fraction and section name / file) under the map
  const tsm = (tres && tres.summary) || {};
  const nums = (v) => (Array.isArray(v) ? v : String(v ?? '').split(',')).map((x) => (x === null || x === '' ? NaN : Number(x)));
  const eta = nums(tsm.tsd_section_eta).filter(Number.isFinite);
  if (eta.length) {
    const tok = String(tsm.tsd_sections || '').trim().split(/\s+/);
    const nameAt = (e) => { for (let i = 0; i + 1 < tok.length; i += 2) if (Math.abs(Number(tok[i]) - e) < 1e-9) return tok[i + 1]; return '—'; };
    const tc = nums(tsm.tsd_section_tc_max), cam = nums(tsm.tsd_section_camber_max), inc = nums(tsm.tsd_section_removed_incidence_deg);
    const pc = (x) => (Number.isFinite(x) ? fmt(100 * x, 3) : '—');
    const anyInc = inc.some((x) => Number.isFinite(x) && Math.abs(x) > 1e-9);
    const cols = ['span fraction η', 'section', 'max t/c [%]', 'max camber [%]', ...(anyInc ? ['chord incidence removed [deg]'] : [])];
    const rowsS = eta.map((e, i) => [e, nameAt(e), pc(tc[i]), pc(cam[i]), ...(anyInc ? [Number.isFinite(inc[i]) ? fmt(inc[i], 3) : '—'] : [])]);
    b2.append(el('div.desc.small', { text: `Wing sections of the mean flow (tsd_sections): η = 0 root, 1 tip of the semi-span; between them the shape is lofted linearly in η.${anyInc ? ' The chord incidence of a section file is removed (reported, never applied).' : ''}` }),
      gridTable(cols, rowsS));
  }
  if (d.residuals && d.residuals.length > 1) {
    const nl = bl ? Number(tsm.tsd_layer_iterations) : NaN;
    const start = nl > 0 && nl + 1 < d.residuals.length ? d.residuals.length - nl : 0;     // the flow alone first, then with the layer
    const b3 = plotBox(main, start ? `Convergence (boundary layer added at iteration ${start}, dashed line)` : 'Convergence');
    b3.style.marginTop = '10px';
    const p3 = newPlot(b3, { height: 180, xlabel: 'iteration', ylabel: 'residual', logy: true, legend: false, xint: true })
      .setSeries([{ name: 'residual', x: d.residuals.map((_, i) => i + 1), y: d.residuals }]);
    if (start) p3.setVLines([{ x: start, dash: '4 3' }]);
    p3.render();
  }
  const norm = el('input', { type: 'checkbox', checked: st.norm });
  norm.addEventListener('change', () => { st.norm = norm.checked; draw(); });
  ctrls.append(el('label.chk', {}, norm, 'normalise x by station extent'),
    ctrlRow('every n-th station', selectEl([1, 2, 3, 4, 5, 6, 8, 10].filter((k) => k <= ny).map((k) => [k, String(k)]), st.every, (v) => { st.every = Number(v); draw(); })),
    el('div.desc', { text: 'Cp axis is inverted (suction up). Dashed line: critical Cp* (sonic).' }));
  draw();
}

// ---------------------------------------------------------------- figures / files
function showLightbox(path, cap) {
  const lb = $('#lightbox');
  $('img', lb).src = fileUrl(path);
  $('.cap', lb).textContent = cap || path;
  lb.hidden = false;
}

async function renderFigures(run, main, ctrls) {
  const g = el('div.gallery');
  const titles = Object.fromEntries((run.artifacts || []).filter((a) => a.kind === 'figure').map((a) => [a.file, a.title]));
  for (const f of run.figures) {
    const cap = titles[f] || f.replace(/^figures\//, '');
    g.append(el('figure', { onclick: () => showLightbox(fpath(run, f), cap) },
      el('img', { src: fileUrl(fpath(run, f)) + `&t=${Math.round(run.mtime)}`, alt: cap, loading: 'lazy' }), el('figcaption', { text: cap })));
  }
  main.append(g);
  const ngif = run.figures.filter((f) => /\.gif$/i.test(f)).length;
  ctrls.append(el('div.desc', { text: `${run.figures.length - ngif} PNG${ngif ? `, ${ngif} GIF` : ''} written by the run` }));
}

/** Every file the run wrote, in three groups (result tables, figures, other files: load decks, matrices,
 *  exports); a text file opens in the viewer, every file has a download link (B33, B50, B67). */
const VIEW_TEXT = /\.(txt|csv|inp|bdf|dat|nas|blk|f06|frd|unv|rad|msh|vtk)$/i;
function sizeText(n) {
  if (n == null) return '';
  return n < 1024 ? `${n} B` : n < 1048576 ? `${(n / 1024).toFixed(n < 10240 ? 1 : 0)} kB` : `${(n / 1048576).toFixed(1)} MB`;
}
async function renderFiles(run, main, ctrls) {
  const texts = textFiles(run).map((f) => ({ file: f, kind: 'text' }));
  const figs = (run.figures || []).map((f) => ({ file: f, kind: 'figure' }));
  const other = (run.other_files || []).map((o) => ({ file: o.file, size: o.size, kind: VIEW_TEXT.test(o.file) && o.size < 8e6 ? 'text' : 'binary' }));
  const all = [...texts, ...figs, ...other];
  const viewable = all.filter((x) => x.kind === 'text');
  let cur = viewable.findIndex((x) => x.file === R.sub.file);
  if (cur < 0) cur = Math.max(0, viewable.findIndex((x) => x.file === 'results.txt'));
  const head = el('div.rfiles-head');
  const pre = el('pre.text.rfiles-pre');
  main.append(head, pre);
  const dl = (f) => fileUrl(fpath(run, f)) + '&download=1';
  const rows = new Map();
  const show = async (i) => {
    cur = i; const f = viewable[i].file; R.sub.file = f;
    for (const [k, it] of rows) it.classList.toggle('active', k === f);
    head.replaceChildren(el('b', { text: f }),
      el('a.btn.small', { href: dl(f), download: f.split('/').pop(), text: 'Download', title: `Save ${f} to your computer` }),
      el('a.small', { href: fileUrl(fpath(run, f)), target: '_blank', rel: 'noopener', text: 'open in a new tab' }));
    pre.textContent = 'loading…';
    try {
      const t = await api.text(fpath(run, f));
      const MAX = 400000;   // large result tables (cp.txt, modes.txt) - show the head, download for the rest
      pre.textContent = t.length > MAX ? t.slice(0, MAX) + `\n\n% ... ${((t.length - MAX) / 1e6).toFixed(1)} MB more - download the file for the rest` : t;
    } catch (e) { pre.textContent = e.message; }
  };
  const group = (title, items, note) => {
    if (!items.length) return;
    const list = el('div.list.rfiles-list');
    for (const x of items) {
      const name = x.kind === 'figure' ? x.file.replace(/^figures\//, '') : x.file;
      const open = x.kind === 'text' ? () => show(viewable.indexOf(x))
        : x.kind === 'figure' ? () => showLightbox(fpath(run, x.file), name) : null;
      const it = el('div.item.rfile' + (open ? '' : '.nov'), { title: open ? (x.kind === 'figure' ? 'Show the figure' : 'Show the file') : 'Binary file: download it to open it in its program' },
        el('span.fn', { text: name }),
        x.size != null ? el('span.fs', { text: sizeText(x.size) }) : null,
        el('a.fd', { href: dl(x.file), download: x.file.split('/').pop(), text: 'download', title: `Download ${name}`, onclick: (e) => e.stopPropagation() }));
      if (open) it.addEventListener('click', open);
      rows.set(x.file, it);
      list.append(it);
    }
    ctrls.append(el('div.rfiles-g', {}, el('h4', { text: `${title} (${items.length})` }), note ? el('div.desc', { text: note }) : null, list));
  };
  ctrls.append(el('div.desc', { text: `${all.length} files written by the run, in ${run.path}` }));
  // Q48: the log and the resolved input are the run's record, not result tables
  const RECORD = /^(log|config_resolved|progress)\.txt$/;
  group('Result tables', texts.filter((x) => !RECORD.test(x.file)));
  group('Figures', figs, 'Click one to enlarge it.');
  group('Other files', other, 'Load decks, exported matrices and meshes.');
  group('Run record', texts.filter((x) => RECORD.test(x.file)), 'The solver log and the input as the run read it (defaults filled in).');
  if (viewable.length) await show(cur);
  else pre.textContent = 'No text file to show: download the files from the list.';
}

// ---------------------------------------------------------------- init
export function initResultsTab(h = {}) {
  hooks = h;
  $('#btnReloadRuns').addEventListener('click', () => loadRuns());
  $('#btnSelectRuns').addEventListener('click', () => setPicking(!R.sel));
  $('#btnSelectRuns').title = 'Tick runs to compare, rename or delete them';
  // the search survives a reload of the tab (V51); a run opened by a link that it would hide clears it (revealRun)
  try { const f = sessionStorage.getItem('flaap.runFilter'); if (f) $('#runFilter').value = f; } catch { /* storage blocked */ }
  $('#runFilter').addEventListener('input', () => {
    try { sessionStorage.setItem('flaap.runFilter', $('#runFilter').value); } catch { /* storage blocked */ }
    renderRunList();
  });
  $('#lightbox').addEventListener('click', () => { $('#lightbox').hidden = true; });
  // "extend the velocity sweep" and the like: they change the case of the run shown, not whatever the editor holds
  $('#ws-results').addEventListener('click', (e) => {          // #resultView is replaced on every view (freshBox)
    const a = e.target.closest?.('a.tile-link[href="#analysis"]');
    if (!a) return;
    e.preventDefault();
    const path = (R.casePath?.run === R.run?.name ? R.casePath.path : null) || caseOfRun({ config: R.run?.config || '' });
    if (path && hooks.openCase) hooks.openCase(path, { key: /kmax/.test(a.textContent) ? 'kmax' : 'velocities' });
    else toast('Studio cannot open the case of this run. Open its config with “Open case…” to change it.');
  });
  window.addEventListener('keydown', (e) => { if (e.key === 'Escape') $('#lightbox').hidden = true; });
}

export const currentRun = () => R.run;
export const currentView = () => R.view;
/** [A, B] while a compare is on screen, else null. */
export const currentCompare = () => (R.view === 'compare' ? R.compare : null);
