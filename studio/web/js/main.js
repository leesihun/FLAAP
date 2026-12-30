// FLAAP Studio entry point: tab switching, hash routing, health badge.
//   #job | #structure | #aero | #dlm | #spline | #analysis | #run   -> the model steps (#model = #structure)
//   #results[/<run>[/<view>]]               -> results workspace (run = output/<run>)

import { api } from './api.js';
import { setupPanels } from './workspace_layout.js';
import { $, $$, toast } from './util.js';
import { initModelTab, modelTabShown, stepHint, openCaseFile, forgetDeletedRuns } from './model_tab.js';
import { initResultsTab, loadRuns, openRun, showView, currentRun, currentView, showPending, isCurrentRequest, requestToken,
  compareRuns, currentCompare } from './results_tab.js';

const STEPS = $$('#mainTabs [data-tab]').map(button => button.dataset.tab);
const PAGES = { job: '#ws-job', structure: '#ws-geom', aero: '#ws-geom', dlm: '#ws-dlm', spline: '#ws-spline', analysis: '#ws-analysis', run: '#ws-run', results: '#ws-results' };
const HINTS = {
  structure: 'Set the shape and dimensions of the structural model.',
  aero: 'Place lifting surfaces and controls, then check their panels.',
};
let showPanels;
let tab = 'job';
let runsLoaded = false;
let navigationId = 0;

function setHash(h, push = false) {
  if (location.hash === h) return;
  if (push) history.pushState(null, '', h);
  else history.replaceState(null, '', h);
}

/** "Next: <tab> →" on every Next button, following the steps the job skips. */
function stepTarget(from, d) {
  const skipped = (k) => { const t = $(`#mainTabs [data-tab="${STEPS[k]}"]`); return t && (t.classList.contains('skip') || t.classList.contains('unused')); };
  let i = STEPS.indexOf(from) + d;
  while (i > 0 && i < STEPS.length - 1 && skipped(i)) i += d;
  return i >= 0 && i < STEPS.length ? STEPS[i] : null;
}
function updateNavLabels() {
  const page = $(PAGES[tab]);
  for (const b of $$('[data-go]', page)) {
    const next = b.dataset.go === 'next';
    const target = stepTarget(tab, next ? 1 : -1);
    b.hidden = !target;
    if (target && !b.dataset.fixed) {
      const label = $(`#mainTabs [data-tab="${target}"]`).textContent.replace(/^\s*\d+\s*/, '').trim();
      b.textContent = next ? `Next: ${label} →` : `← ${label}`;
    }
  }
}
window.addEventListener('flaap:steps', updateNavLabels);

let freshRun = null;   // folder of the run that finished last, not yet shown on Results (Q82)
let jobsSig = '';      // the runs of this server (id:status) when the run list was last read
async function showTab(name, { run, view, compare, fromHistory = false } = {}) {
  if (!STEPS.includes(name)) name = 'job';
  const id = ++navigationId;
  const push = !fromHistory && tab !== name;
  tab = name;
  for (const b of $$('#mainTabs button')) {
    const current = b.dataset.tab === name;
    b.classList.toggle('active', current);
    if (current) b.setAttribute('aria-current', 'step');
    else b.removeAttribute('aria-current');
  }
  for (const sel of new Set(Object.values(PAGES))) $(sel).hidden = PAGES[name] !== sel;
  // on Results the header title is the case open in the editor, not the run shown: say so
  document.body.classList.toggle('on-results', name === 'results');
  $('#caseTitle').title = name === 'results' ? 'Case open in the editor (steps 1–7); the run shown is named above its results' : '';
  if (name === 'structure' || name === 'aero') {
    $('#ws-geom').dataset.step = name;
    $('#stepHint').textContent = stepHint(name) || HINTS[name];   // follows the case (preset, plate, file, plant)
  }
  showPanels(name, $(PAGES[name]));
  $('#mainTabs .active').scrollIntoView({ block: 'nearest', inline: 'center' });
  updateNavLabels();
  if (name !== 'results') { modelTabShown(name); setHash(`#${name}`, push); return; }
  if (push) setHash('#results', true);
  // Q82: the Results step entered after a run finished shows that run (once), not the run shown before it
  if (!run && freshRun) { run = freshRun; view = 'summary'; }
  freshRun = null;
  // one request number per show (V52): a run clicked while the list still loads wins over the run this call would open
  const cmp = compare && compare[0] && compare[1] ? compare : null;
  const tok = run ? showPending(run) : requestToken(!!cmp);      // not the previous run's view while the list reloads
  // Q81: a run started (or ended) since the list was read is in the list when the step is entered
  const sig = await fetch('/api/jobs').then((x) => x.json()).then((j) => (j.jobs || []).map((x) => `${x.id}:${x.status}`).join(',')).catch(() => jobsSig);
  if (!runsLoaded || run || cmp || sig !== jobsSig) { runsLoaded = true; jobsSig = sig; await loadRuns(); }
  if (id !== navigationId || !isCurrentRequest(tok)) return;
  const cur = currentRun();
  if (cmp) await compareRuns(cmp[0], cmp[1], tok);
  else if (run && (!cur || cur.name !== run)) await openRun(run, view, tok);
  else if (run && view) await showView(view);
  else if (!cur && !currentCompare()) {
    const first = $('#runList .item');
    if (first) await openRun(first.dataset.run);   // not a click: in Select mode a click would tick the run (C1)
  }
  const c = currentRun(), cc = currentCompare();
  if (id === navigationId) setHash(cc ? compareHash(cc) : c ? `#results/${encodeURIComponent(c.name)}/${currentView()}` : '#results');
}
const compareHash = (ab) => `#compare/${ab.map(encodeURIComponent).join('/')}`;
/** Browser Back inside Results (V49): a run opened is a history entry, a view of the same run replaces it. */
function routeRun(run, view, replace = false) {
  if (tab !== 'results') return;
  const h = run ? `#results/${encodeURIComponent(run)}/${view}` : '#results';
  const was = parseHash();
  setHash(h, !replace && !!run && (!!was.compare || (!!was.run && was.run !== run)));
}

function parseHash() {
  const parts = location.hash.replace(/^#/, '').split('/').map(decodeURIComponent);
  // #compare/A/B: the compare of two runs on the Results step (V39: a reload or a link shows it again)
  if (parts[0] === 'compare') return { tab: 'results', compare: [parts[1], parts[2]], fromHistory: true };
  const t = parts[0] === 'model' ? 'structure' : STEPS.includes(parts[0]) ? parts[0] : 'job';
  return { tab: t, run: parts[1] || undefined, view: parts[2] || undefined, fromHistory: true };
}

async function health() {
  const b = $('#serverBadge');
  // while the model is being built the badge shows that work (model_tab busyBadge); the health result is kept for after
  const put = (text, cls, title) => {
    b.dataset.idleText = text; b.dataset.idleClass = cls; b.dataset.idleTitle = title;
    // a server that answers is the normal state: the chip shows only when it does not (or while it works, busyBadge)
    if (!b.classList.contains('busy')) { b.textContent = text; b.className = cls; b.title = title; b.hidden = cls === 'badge ok'; }
  };
  try {
    const h = await api.health();
    put('Server ready', 'badge ok', `The FLAAP server on this computer answers: previews, checks and runs work${h.python ? ` · Python ${h.python}` : ''}${h.root ? ` · ${h.root}` : ''}`);
  } catch {
    put('Server offline', 'badge err', 'The FLAAP server does not answer: start it again with python studio/start_studio.py, then reload this page. Your case text is kept in this tab.');
  }
}


async function main() {
  let booted = false, early = null;          // a tab pressed while the case still loads stays the one shown
  for (const b of $$('#mainTabs button')) b.addEventListener('click', () => { if (!booted) early = b.dataset.tab; showTab(b.dataset.tab); });
  for (const b of $$('[data-go]')) {
    b.addEventListener('click', () => {
      // Next / Back skip the steps this job does not need (greyed tabs), except the last one.
      const to = stepTarget(tab, b.dataset.go === 'next' ? 1 : -1);
      if (to) showTab(to);
    });
  }
  initResultsTab({
    onRoute: routeRun,
    onCompare: (a, b) => { if (tab === 'results') setHash(compareHash([a, b]), true); },
    openCase: (path, focus) => openCaseFile(path, 'analysis', focus),
    onRunsDeleted: (names) => forgetDeletedRuns(names),
  });
  health();
  setInterval(health, 15000);
  const h = parseHash();
  // a hash change while the case and the run list still load (Back, a pasted link) is kept and followed after the boot,
  // which otherwise writes the boot run's hash over it
  let bootHash = null;
  const earlyHash = () => { bootHash = location.hash; };
  window.addEventListener('hashchange', earlyHash);
  showPanels = setupPanels();
  // Lay out the hash step's panels now, so a panel switch pressed while the case loads already works.
  const first = STEPS.includes(h.tab) ? h.tab : 'job';
  showPanels(first, $(PAGES[first]));
  // a link to a run: its page with "loading" at once, not an empty window until the case is read as well
  if (first === 'results' && h.run) { $(PAGES[first]).hidden = false; showPending(h.run); }
  const modelReady = initModelTab({
    goStep: (name) => showTab(name),
    openResults: (name) => showTab('results', { run: name, view: 'summary' }),
    onRunFinished: (job) => { if (job && job.has_results && job.output_dir) freshRun = job.output_dir.split('/').pop(); if (runsLoaded) loadRuns(); },
  }).catch((e) => toast(`model tab: ${e.message}`, true));
  await modelReady;
  booted = true;
  await (early && early !== h.tab ? showTab(early) : showTab(h.tab, h));
  window.removeEventListener('hashchange', earlyHash);
  window.addEventListener('hashchange', () => {
    const q = parseHash();
    showTab(q.tab, q);
  });
  if (bootHash && bootHash !== location.hash) {
    history.replaceState(null, '', bootHash);
    const q = parseHash();
    await showTab(q.tab, q);
  }
}

main();
