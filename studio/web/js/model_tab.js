// Model workspace: config library, model tree, planform editor, property panel,
// analysis form, two-way config text, validation and runs.

import { api } from './api.js';
import { methodUsesKey, parkMethodKeys, choiceOff } from './method_keys.js';
import { el, $, $$, clear, debounce, toast, fmt, SURF_COLORS, qmark, nOf, inSentence } from './util.js';
import { parseConfig, generateConfig, emptyModel, getPlate, setPlate, pfDerived, pfDims, pfVertical, pfApplyDim, pfSpan, controlBoxes, num, fnum, fdeg, isIndexedKey, isListKey, orientFromValues, orientToValues, orientMatrix } from './config.js';
import { PlanformEditor, followPlateClamp } from './editor.js';
import { renderOrient, orientSummary } from './orient.js';
import { Geom3D } from './geom3d.js';
import { DlmView, SplineView, dlmChecks, splineChecks, renderChecks } from './verify.js';
import { renderModelFacts } from './model_facts.js';
import { keyLabel, keyUnit, helpSplit, firstClause, HELP_MAX, TASK_CARD, METHOD_NOTE, METHOD_GROUPS, METHOD_RECOMMENDED, KEY_CHOICES, KEY_ALIASES, unitSplit, AUTO_DEFAULT, routeAuto, LIST_WORDS, OPTION_WORDS, SENSOR_WORDS, BOOL_DEFAULT, descDefault, machStatement, MACH_KEPT_RX, machKeptComment, msgWords, setStructWords } from './labels.js';
import { drawSection } from './section_sketch.js';
import { thicknessField, sectionsField } from './section_field.js';
import { rowEditor, rowProblems, renameSignals, loopBlock, loopPicture, kindTitle, SCHEMAS, choiceOptions, sensorKindText } from './rows.js';
import { JIG_KINDS, isJigKey, jigOf, setJig, parseTwist, meanLineKind, jigShape, lineSweep } from './jig.js';
import { renameSurfaceRefs, dropSurfaceRefs, readMotion, writeMotion, attachKeys } from './surface_refs.js';
import { BAD, onBadChange, numberNeed, flagBad, clearBad, keptWords, numberBox, forgetBad, reattachBad } from './numfield.js';
import { splitHint, asSentence, messageAndHint } from './hint_words.js';
import { STUDY_KEYS, renderStudyCard, studyOf, studyText, hasStudy, forgetStudy } from './study_tab.js';

const S = {
  models: null, presets: {}, configs: [], exampleTask: null,
  m: emptyModel(), source: null, sel: null, loads: 0,
  stage: 'structure', linkPlate: false, openGroups: new Set(), closedGroups: new Set(), autoGroups: new Set(), autoFor: '',
  history: [], historyIndex: -1, savedText: '',
  job: null, jobTimer: null, lastResult: null, lastDiag: null,
  view3d: false, stepViews: { structure: false, aero: false }, hold: false,
  pv: null, pvKeys: null, pvT: null, pvSeq: 0, pvLoading: false, pvError: null, pvNotes: '',
  // newCase: started with New (no structure chosen yet); presetAuto/presetFill: conditions filled from a shipped config.
  newCase: false, presetAuto: false, presetFill: null, presetSeq: 0, unitsAutoFor: null,
  deferBeamMissing: false, beamTouched: new Set(), beamEngaged: new Set(),
  // runNameAuto: the title and run name were made by Studio (task + structure) and follow the job until the user edits them.
  runNameAuto: null,
  // runNameTyped: the user typed the run name (Studio no longer proposes one); nameOwner: {name, text} of the case that
  // was opened from or last run under that name; titleTask: the task the case title was written for.
  runNameTyped: false, nameOwner: null, titleTask: null, nameInfo: null, nameSeq: 0, nameKey: '',
};
let editor = null;
let g3 = null, dlmView = null, spView = null, curStep = 'structure';
let hooks = {};
const stageSelections = new Map();
let cameraStage = null;
const cameras3d = new Map();

const PLATE_KEYS = ['plate_root_le', 'plate_root_chord', 'plate_tip_le', 'plate_tip_chord', 'plate_nchord', 'plate_nspan'];
const PLATE_DEFAULTS = {
  plate_root_le: '0.0, 0.0, 0.0', plate_root_chord: '0.5', plate_tip_le: '0.2, 1.2, 0.0', plate_tip_chord: '0.3',
  thickness: '0.003', material: 'aluminum', clamp: 'y, 0.0',
};
const NEW_TEMPLATE = generateConfig({
  ...emptyModel(),
  // A new case has no structure yet: the drawing area offers import / draw a plate / built-in example.
  // No fixed title: the Run step suggests one from the task, method and structure (written when the case is run).
  values: { model: 'flutter', mode: 'pk' },
});

// ---------------------------------------------------------------- text <-> model
const scheduleValidate = debounce(() => validate(false), 700);
let textTimer;
let libraryRequest = 0;
const RELOAD_KEY = 'flaap.case-on-reload.v1';

function rememberOnExit() {
  const job = S.job;
  // a running job, or the finished run of this case (its log and "Open results" come back after a reload)
  const live = job && ['running', 'starting'].includes(job.status);
  const activeJob = job && job.id && (live || (job.caseSeq === S.loads && job.status !== 'unavailable'))
    ? { id: job.id, name: job.name, output_dir: job.output_dir, other: job.caseSeq !== S.loads, quiet: !live, task: job.task || null } : null;
  const draft = { text: $('#cfgText').value, source: S.source, baseline: S.savedText,
    runName: $('#runName').value, activeJob, newCase: S.newCase,
    presetAuto: S.presetAuto, presetFill: S.presetFill, runNameAuto: S.runNameAuto,
    runNameTyped: S.runNameTyped, nameOwner: S.nameOwner, titleTask: S.titleTask, titleAuto: S.titleAuto || null,
    parked: S.m.parked || null, taskNote: S.taskNote || null, fileVals: S.fileVals || null, savedAs: S.savedAs || null, sourceLine: $('#cfgSource').textContent };   // set-aside settings of another task come back too
  try {
    sessionStorage.removeItem(RELOAD_KEY);
    sessionStorage.setItem(RELOAD_KEY, JSON.stringify(draft));
  } catch { /* Browser storage may be disabled or full. */ }
}

function restoreAfterReload() {
  const navigation = performance.getEntriesByType('navigation')[0];
  if (navigation?.type !== 'reload') return false;
  let draft;
  try { draft = JSON.parse(sessionStorage.getItem(RELOAD_KEY)); } catch { return false; }
  if (typeof draft?.text !== 'string' || typeof draft.baseline !== 'string') return false;
  loadText(draft.text, draft.source, { fresh: !!draft.newCase });
  S.presetAuto = !!draft.presetAuto;
  S.presetFill = draft.presetFill || null;
  S.savedText = draft.baseline;
  if (draft.savedAs && typeof draft.savedAs === 'object') S.savedAs = draft.savedAs;
  if (typeof draft.sourceLine === 'string' && draft.sourceLine) $('#cfgSource').textContent = draft.sourceLine;   // "saved as ..." stays
  sayCaseFrom();
  $('#runName').value = draft.runName;
  S.runNameAuto = draft.runNameAuto ?? null;
  S.runNameTyped = !!draft.runNameTyped; S.nameOwner = draft.nameOwner || null;
  if (draft.titleTask !== undefined) S.titleTask = draft.titleTask;
  S.titleAuto = draft.titleAuto || null;
  if (draft.parked && typeof draft.parked === 'object') S.m.parked = draft.parked;
  S.taskNote = draft.taskNote || null;
  if (draft.fileVals && typeof draft.fileVals === 'object') S.fileVals = draft.fileVals;
  if (draft.activeJob?.id) {
    S.job = { ...draft.activeJob, status: 'running', next: 0, caseSeq: draft.activeJob.other ? -1 : S.loads };
    // U90: the run's own task / method, from its saved case when the draft does not carry it
    if (!S.job.task) {
      const jj = S.job;
      api.runExists(jj.name).then((i) => { if (i && i.model && !jj.task) {
        const m = String(i.model).toLowerCase();
        jj.task = `${m}:${String(i.mode || Object.keys(S.models?.routes?.[m]?.modes || {})[0] || '').toLowerCase()}`;
      } }).catch(() => {});
    }
    if (!S.job.quiet) { setJobUi('running'); showPane('log'); }
    pollJob();
  } else if (draft.text !== draft.baseline) toast('Restored your edits in this tab.');
  return true;
}

function remember(text) {
  if (S.hold) return;
  if (S.history[S.historyIndex] !== text) {
    S.history.splice(S.historyIndex + 1);
    S.history.push(text);
    if (S.history.length > 80) S.history.shift();
    S.historyIndex = S.history.length - 1;
  }
  $('#btnUndo').disabled = S.historyIndex < 1;
  $('#btnRedo').disabled = S.historyIndex >= S.history.length - 1;
}

function historyMove(delta) {
  const target = S.historyIndex + delta;
  if (target < 0 || target >= S.history.length) return;
  editor.setTool('select');
  clearTimeout(textTimer);
  S.historyIndex = target;
  $('#cfgText').value = S.history[target];
  syncText();
}

function modelChanged({ text = true, tree = true, props = true, form = false, validate: v = true } = {}) {
  if (parkMethodKeys(S.m, route(), effMode(), S.models?.aero_method_keys || {})) form = true;
  if (text) {
    $('#cfgText').value = generateConfig(S.m);
    remember($('#cfgText').value);
  }
  if (tree) renderTree();
  if (props) renderProps();
  if (form) renderForm();
  renderCaseSummary();
  editor.render();
  if (v) scheduleValidate();
  onModelEdited();
}

/** The case of a config text. A file may write a yes / no setting as yes, on, 1 or no, off, 0 (flaap reads them all):
 *  the form knows true and false. The text itself stays as written until something is edited. */
const YES_NO = { yes: 'true', on: 'true', 1: 'true', no: 'false', off: 'false', 0: 'false' };
function readCase(text) {
  const { model } = parseConfig(text);
  const r = S.models?.routes?.[String(model.values.model || '').toLowerCase()];
  for (const g of r?.groups || []) for (const k of g.keys) {
    const word = k.type === 'bool' && YES_NO[String(model.values[k.key] ?? '').trim().toLowerCase()];
    if (word) model.values[k.key] = word;
  }
  return model;
}

function loadText(text, source = null, { fit = true, fresh = false } = {}) {
  S.loads++;                                  // initModelTab skips its own start case once anything was loaded
  forgetBad();                                // texts refused in the previous case's boxes
  forgetStudy();
  S.m = readCase(text);
  S.source = source;
  S.savedAs = null;
  S.newCase = fresh;
  S.aeroOnly = false;
  S.deferBeamMissing = false; S.beamTouched.clear(); S.beamEngaged.clear();
  S.presetAuto = false;
  S.presetFill = null;
  S.presetSeq++;
  S.unitsAutoFor = null;
  clearTimeout(textTimer);
  S.savedText = text;
  S.history = [];
  S.historyIndex = -1;
  S.linkPlate = false;
  keyStash.clear();
  sourceFiles.clear();
  sourceBulks.clear();
  sourceChoices.clear();
  resetPreview();
  S.textEdit = null;
  $('#cfgText').value = text;
  textEditBar();
  remember(text);
  // where the case came from; a run is always saved as studio_runs/<run name>/, a shipped file is never written
  $('#cfgSource').textContent = !source ? 'New case' : /^configs\//.test(source) ? `based on ${source} (left unchanged)` : `opened from ${source}`;
  SOURCE_STATE.src = null; SOURCE_STATE.info = null; checkSourceGone();
  editor.setTool('select');
  editor.setModel(S.m);
  syncRouteSelectors();
  S.stepViews = { structure: !editor.plate(), aero: false };
  S.view3d = S.stepViews[S.stage];
  applyViewModeUi();
  S.sel = defaultSelection(S.stage);
  editor.select(S.sel);
  renderTree(); renderProps(); renderForm(); renderCaseSummary();
  onModelEdited();
  if (fit) editor.fit();
  // shipped config_<name>.txt -> <name>; a saved Studio case studio_runs/<name>/run_<name>.txt keeps <name>,
  // so "Edit and re-run" writes to the same run (and asks before overwriting) instead of run_run_<name>
  const nm = source ? source.split('/').pop().replace(/\.txt$/, '').replace(/^config_/, '')
    .replace(/^run_(.+)$/, (m, n) => (source.includes(`studio_runs/${n}/`) ? n : m)) : '';
  $('#runName').value = nm || slug(S.m.values.title) || 'model';
  S.runNameAuto = fresh ? $('#runName').value : null;    // a new case's run name follows its task + structure until typed
  S.runNameTyped = false; S.nameInfo = null; S.nameKey = '';
  S.nameOwner = source && /^studio_runs\//.test(source) ? { name: $('#runName').value, text } : null;
  S.titleTask = S.m.values.title ? taskKey() : null;
  S.fileVals = { task: taskKey(), values: { ...S.m.values } };   // U42: the case file's own values, for its own method
  S.titleAuto = null;                                   // a title read from the file is the file's, not generated
  S.taskNote = null;
  S.lastRunName = null; S.runCrit = null;
  jobViewSync();
  S.animTouched = false;
  S.airPick = null; S.airStash = {};
  renderConfigList();
  validate(false);
}

// Typing in the config text: re-parse after a short pause so the drawing and forms follow.
function onTextInput() {
  // the text is applied with Apply (edit mode), never keystroke by keystroke
  if (S.textEdit) { textEditBar(); updateRunGate(); return; }
  clearTimeout(textTimer);
  textTimer = setTimeout(syncText, 450);
}

const slug = (s) => String(s || '').toLowerCase().replace(/[^a-z0-9]+/g, '_').replace(/^_|_$/g, '').slice(0, 40);

// "Config keys" toggle (header): off by default, the key names are developer detail; remembered per browser.
const KEYS_PREF = 'flaap.show-keys.v1';
const keysShown = () => document.body.classList.contains('show-keys');
function setKeysShown(on, save = true) {
  document.body.classList.toggle('show-keys', !!on);
  const cb = $('#optShowKeys');
  if (cb) cb.checked = !!on;
  if (save) { try { localStorage.setItem(KEYS_PREF, on ? '1' : '0'); } catch { /* storage off: the toggle still works for this page */ } }
}
function initKeysToggle() {
  let on = false;
  try { on = localStorage.getItem(KEYS_PREF) === '1'; } catch { /* storage off */ }
  setKeysShown(on, false);
  $('#optShowKeys')?.addEventListener('change', (e) => { setKeysShown(e.target.checked); renderForm(); renderProps(); syncRouteSelectors(); });
}

function syncText() {
  clearTimeout(textTimer);
  textTimer = null;
  const oldSource = editor.structure();
  S.m = readCase($('#cfgText').value);
  remember($('#cfgText').value);
  editor.setModel(S.m);
  syncRouteSelectors();
  if (oldSource !== editor.structure()) {
    resetPreview();
    S.stepViews.structure = !editor.plate();
    if (S.stage === 'structure') setViewMode(S.stepViews.structure);
  }
  if (!S.sel || !selValid(S.sel)) { S.sel = defaultSelection(S.stage); editor.select(S.sel); }
  renderTree(); renderProps(); renderForm(); renderCaseSummary();
  onModelEdited();
  validate(false);
}

function defaultSelection(stage) {
  if (stage === 'structure') return editor.plate() ? { kind: 'plate' } : null;
  if (stage !== 'aero' || isPlant()) return null;
  if (S.m.surfaces.length) return { kind: 'surface', i: 0 };
  if (editor.ghosts().length) return { kind: 'ghost', i: 0 };
  return null;
}

// open a saved case (configs/** or studio_runs/**) in the editor, e.g. from a result ("Edit and re-run")
// focus (a result warning's action, results tab): {key, value?, surface?} sets the proposed value and shows that field
// highlighted; {step} only opens that step
export async function openCaseFile(path, step = 'analysis', focus = null) {
  try {
    const oneRun = /^output\//.test(path);          // one run of a parameter study: output/<run>/cases/<case>
    const r = await (oneRun ? api.studyCase(path) : api.config(path));
    if ((await replaceCase(r.text, r.path, {}, focus?.step || step)) === false) return;
    if (oneRun) {                   // a case of its own, never saved over the study
      $('#runName').value = r.name;
      S.nameOwner = null; S.nameKey = '';
      $('#cfgSource').textContent = `one run of the study ${r.study.replace(/^studio_/, '')} (left unchanged)`;
      proposeRunName();
    }
    if (focus?.key) setTimeout(() => focusFix(focus), 120);
  } catch (e) { toast(e.message, true); }
}

/** Edits made since the case was opened, saved or run (they would be lost by opening another case). */
const unsavedEdits = (next = null) => {
  const cur = $('#cfgText').value;
  return cur !== S.savedText && (next === null || cur.trim() !== String(next).trim());
};
/** In-page question before unsaved edits are dropped; resolves 'save', 'discard' or null (cancel). */
function askUnsaved(what) {
  return new Promise((resolve) => {
    const done = (v) => { dlg.close(); dlg.remove(); resolve(v); };
    const bSave = el('button.btn.primary', { type: 'button', onclick: () => done('save') }, 'Save first…');
    const dlg = el('dialog.askreplace', { 'aria-labelledby': 'askUnsavedTitle' },
      el('h2#askUnsavedTitle', { text: 'The open case has unsaved edits' }),
      el('p', {}, `${what} replaces it in the editor. Save it first (under studio_runs/, to open it again later) or drop the edits.`),
      el('div.askbtns', {}, bSave,
        el('button.btn.danger', { type: 'button', onclick: () => done('discard') }, 'Discard edits'),
        el('button.btn.ghost', { type: 'button', onclick: () => done(null) }, 'Cancel')));
    dlg.addEventListener('cancel', (e) => { e.preventDefault(); done(null); });
    document.body.append(dlg);
    dlg.showModal();
    bSave.focus();
  });
}
/** output_dir of the saved case = the folder a Studio run writes (relative to studio_runs/<name>/), so the saved
 *  text is what runs, also from the command line (A109). Returns the case text. */
function pinOutputDir(name) {
  const want = `../../output/studio_${name}`;
  if (S.m.values.output_dir !== want) {
    S.m.values.output_dir = want;
    if (S.m.comments) delete S.m.comments.output_dir;
    modelChanged({ tree: false, props: false, validate: false });
  }
  return $('#cfgText').value;
}
/** "where the case is" line under the Config text after a save or a run start. */
function markSaved(text, name) {
  S.savedText = text;
  const base = S.source && /^configs\//.test(S.source) ? ` (based on ${S.source}, left unchanged)` : '';
  $('#cfgSource').textContent = `saved as studio_runs/${name}/config_${name}.txt${base}`;
  S.savedAs = { name, at: Date.now() / 1000 };   // U78: the header names the case as saved (and marks later edits)
  sayCaseFrom();
}
/** Save the case without running it, into studio_runs/<name>/ (never configs/). Resolves true when saved. */
export function saveCase() {
  leaveTextEdit(true);          // pending Config text edits are part of what is saved
  return new Promise((resolve) => {
    const start = ($('#runName').value.trim() || slug(S.m.values.title) || 'model').replace(/[^A-Za-z0-9_-]+/g, '_');
    let state = null, seq = 0, timer = 0;
    const input = el('input#saveName', { type: 'text', value: start, spellcheck: 'false', autocomplete: 'off', 'aria-describedby': 'saveNote' });
    const note = el('p#saveNote', { 'aria-live': 'polite' }, ' ');
    const bSave = el('button.btn.primary', { type: 'button' }, 'Save');
    const done = (v) => { clearTimeout(timer); dlg.close(); dlg.remove(); resolve(v); };
    const clean = () => input.value.trim().replace(/[^A-Za-z0-9_-]+/g, '_');
    const check = async () => {
      const name = clean(), my = ++seq;
      if (!name) { state = null; note.textContent = 'Give the case a name.'; bSave.disabled = true; return; }
      let info;
      try { info = await api.runExists(name); } catch { info = { exists: false }; }
      if (my !== seq) return;
      bSave.disabled = false; state = info;
      if (info.has_output) {
        const fresh = await freeRunName(name);
        if (my !== seq) return;
        state = { ...info, fresh };
        note.textContent = `“${name}” holds the results of a run, so its case is kept as it ran. Save uses “${fresh}”.`;
        bSave.textContent = `Save as “${fresh}”`;
      } else if (info.exists) {
        note.textContent = `A saved case “${name}” exists${info.title ? ` (“${info.title}”` : ''}${info.mtime ? `${info.title ? ', ' : ' ('}saved ${whenText(info.mtime)})` : info.title ? ')' : ''}. Saving replaces it.`;
        bSave.textContent = `Replace “${name}”`;
      } else {
        note.textContent = `Saved as studio_runs/${name}/config_${name}.txt. Open it again with Open case… › Saved Studio cases.`;
        bSave.textContent = 'Save';
      }
    };
    const go = async () => {
      if (bSave.disabled) return;
      await check();
      if (!state) return;
      const name = state.has_output ? state.fresh : clean();
      bSave.disabled = true;
      try {
        const text = pinOutputDir(name);
        const r = await api.save(text, name, S.source, !!state.exists && !state.has_output);
        if (!r.saved) { bSave.disabled = false; await check(); return; }
        markSaved(text, r.name);
        $('#runName').value = r.name;
        S.nameOwner = { name: r.name, text }; S.runNameTyped = false; S.nameKey = ''; S.nameInfo = null;
        toast(`saved ${r.path}`);
        done(true);
      } catch (e) { bSave.disabled = false; note.textContent = e.message; }
    };
    bSave.addEventListener('click', go);
    input.addEventListener('input', () => { clearTimeout(timer); timer = setTimeout(check, 250); });
    input.addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); go(); } });
    const dlg = el('dialog.askreplace.savecase', { 'aria-labelledby': 'saveCaseTitle' },
      el('h2#saveCaseTitle', { text: 'Save the case' }),
      el('label.savename', { for: 'saveName' }, 'Name', input), note,
      el('div.askbtns', {}, bSave, el('button.btn.ghost', { type: 'button', onclick: () => done(false) }, 'Cancel')));
    dlg.addEventListener('cancel', (e) => { e.preventDefault(); done(false); });
    document.body.append(dlg);
    dlg.showModal();
    input.select();
    check();
  });
}

async function replaceCase(text, source, opts = {}, step = 'job') {
  if (unsavedEdits(text)) {
    const ans = await askUnsaved(opts.fresh ? 'A new case' : `“${source}”`);
    if (!ans) return false;
    if (ans === 'save' && !(await saveCase())) return false;
  }
  libraryRequest++;
  const dialog = $('#configLibrary');
  if (dialog?.open) dialog.close();
  loadText(text, source, opts);
  showPane('summary');   // the Run step of another case opens on its readiness, not on the last case's log tab
  hooks.goStep?.(step);
  return true;
}

function selValid(sel) {
  if (!sel) return true;
  if (sel.kind === 'surface') return !!S.m.surfaces[sel.i];
  if (sel.kind === 'control') return !!S.m.controls[sel.i];
  if (sel.kind === 'station') return !!S.m.stations[sel.i];
  if (sel.kind === 'plate') return !!editor.plate();
  if (sel.kind === 'ghost') return !!editor.ghosts()[sel.i];
  if (sel.kind === 'generated') return !S.m.surfaces.length && !!editor.generated[sel.i];
  return true;
}

// ---------------------------------------------------------------- selection
function select(sel) {
  S.sel = sel;
  editor.select(sel);
  renderTree(); renderProps();
  selChanged();
}

// ---------------------------------------------------------------- config library
async function loadConfigList() {
  try {
    const r = await api.configs();
    S.configs = r.configs;
    renderConfigList();
  } catch (e) { toast(`configs: ${e.message}`, true); }
}
/** Delete a saved Studio case (studio_runs/<name>/ only; the server leaves output/ alone). */
async function deleteSavedCase(c) {
  S.confirmDelCase = null;
  try {
    await api.deleteCase(c.folder);
    toast(`Deleted the saved case ${c.folder}`);
    if (c.path === S.source) {   // the case on screen no longer has a saved file: it stays on screen as a new case
      S.source = null;
      $('#cfgSource').textContent = `New case (its saved copy ${c.folder} was deleted)`;
    }
  } catch (e) { toast(`Delete: ${e.message}`, true); }
  await loadConfigList();
}

/** "Flutter · PK" for a config's model / mode, from the task list of /api/models. */
function caseTaskText(model, mode, vals = null) {
  model = String(model || '').toLowerCase();
  const r = S.models?.routes?.[model];
  const md = String(mode || (r ? Object.keys(r.modes)[0] : '') || '').toLowerCase();
  for (const t of S.models?.tasks || []) {
    const m = (t.methods || []).find((x) => x.model === model && x.mode === md);
    if (m) return `${t.title} · ${m.label}${vals ? gustShapeText(vals, model, md) : ''}`;
  }
  return model ? `${model}${md ? ` / ${md}` : ''}` : '';
}

/** Task title of a config ("Flutter", "Gust", ...) and its index in the Job page order, for the case list groups. */
function caseTaskGroup(model, mode) {
  model = String(model || '').toLowerCase();
  const r = S.models?.routes?.[model];
  const md = String(mode || (r ? Object.keys(r.modes)[0] : '') || '').toLowerCase();
  const tasks = S.models?.tasks || [];
  for (let i = 0; i < tasks.length; i++) if ((tasks[i].methods || []).some((x) => x.model === model && x.mode === md)) return [i, tasks[i].title];
  return [tasks.length, 'Other'];
}

function renderConfigList() {
  const box = clear($('#cfgList'));
  const f = $('#cfgFilter').value.trim().toLowerCase();
  let lastGroup = null;
  // grouped by what the case computes (the Job page tasks, in that order), the shipped folder stays on each row;
  // the user's own saved Studio cases come last; data files kept next to a case (a gust profile table, stored GAF
  // tables: no model key, not named config_*) are inputs of that case, not cases
  const SAVED = 'Saved Studio cases';
  // P39: a typed word that names a task group ("ase", "gust") brings that group first; a short word (3 letters or
  // fewer) matches at the start of a word only, so "ase" no longer hits "load case"
  const words = f ? f.split(/\s+/) : [];
  const wordHit = (hay, w) => (w.length <= 3 ? new RegExp(`(^|[^a-z0-9])${w.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}`).test(hay) : hay.includes(w));
  const groupRank = (name) => (words.length && words.some((w) => wordHit(String(name).toLowerCase(), w)) ? 0 : 1);
  const order = S.configs.filter((c) => (c.model || /^config_/i.test(c.name))
    && (!S.exampleTask || S.models?.tasks?.[caseTaskGroup(c.model, c.mode)[0]]?.task === S.exampleTask)).map((c, i) => {
    const g = c.group === 'studio_runs' ? [1e3, SAVED] : caseTaskGroup(c.model, c.mode);
    return { c, i, g, rk: c.group === 'studio_runs' ? 1 : groupRank(g[1]) };
  // saved Studio cases: newest first (the one just saved or run is on top)
  }).sort((a, b) => a.rk - b.rk || a.g[0] - b.g[0] || (a.g[1] === SAVED ? (b.c.mtime || 0) - (a.c.mtime || 0) : a.i - b.i));
  const counts = {}, shown = {};
  const hayOf = (c) => [c.path, c.title, caseTaskText(c.model, c.mode, c), c.structure, c.structure_file,
    /\.(bdf|dat|nas)$/i.test(c.structure_file || '') ? 'bulk deck fe' : '', /\.f06$/i.test(c.structure_file || '') ? 'f06 modes' : '']
    .filter(Boolean).join(' ').toLowerCase();
  const hit = (c) => !f || words.every((w) => wordHit(hayOf(c), w));
  for (const o of order) {
    counts[o.g[1]] = (counts[o.g[1]] || 0) + 1;
    if (hit(o.c)) shown[o.g[1]] = (shown[o.g[1]] || 0) + 1;
  }
  // the saved cases (often many near-copies) stay folded until opened or a filter is typed
  const savedOpen = !!f || S.savedCasesOpen;
  const open = async (c, step) => {
    const request = ++libraryRequest;
    try {
      const r = await api.config(c.path);
      if (request === libraryRequest) replaceCase(r.text, r.path, {}, step);
    } catch (e) { toast(e.message, true); }
  };
  for (const { c, g } of order) {
    const task = caseTaskText(c.model, c.mode, c);
    if (!hit(c)) continue;
    const grp = g[1];
    if (grp !== lastGroup) {
      const n = f ? `${shown[grp]} of ${counts[grp]}` : `${counts[grp]}`;
      if (grp === SAVED && !f) {
        box.append(el('div.grp.fold' + (savedOpen ? '.open' : ''), { role: 'button', tabindex: '0', 'aria-expanded': String(savedOpen),
          title: savedOpen ? 'Fold the saved cases' : 'Show the cases saved or run from Studio (newest first)',
          onclick: () => { S.savedCasesOpen = !savedOpen; renderConfigList(); },
          onkeydown: (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); S.savedCasesOpen = !savedOpen; renderConfigList(); } },
          text: `${grp} · ${n}` }));
      } else box.append(el('div.grp', { text: `${grp} · ${n}` }));
      lastGroup = grp;
    }
    if (grp === SAVED && !savedOpen) continue;
    const name = c.name.replace(/\.txt$/, '');
    const method = task.includes(' · ') ? task.split(' · ').slice(1).join(' · ') : task;
    const saved = c.group === 'studio_runs';
    // a saved copy leads with its own name and date (its title often repeats the shipped one it came from)
    const caseName = saved ? c.folder : name;
    const small = saved
      ? ['saved copy', c.mtime ? whenText(c.mtime) : null, method, c.structure, c.structure_file, c.title].filter(Boolean).join(' · ')
      : [method, c.structure, c.structure_file, c.folder || c.group, c.title ? name : null,
        Number.isFinite(c.ref_s) ? `about ${durText(c.ref_s)}` : null].filter(Boolean).join(' · ');
    if (saved && S.confirmDelCase === c.path) {
      box.append(el('div.case-row.confirm-del', {},
        el('div.item', {}, el('b', { text: `Delete the saved case ${caseName}?` }),
          el('small', { text: 'Removes its saved settings from studio_runs. Results of its runs stay in Results.' })),
        el('button.btn.small.danger', { type: 'button', onclick: () => deleteSavedCase(c) }, `Delete ${caseName}`),
        el('button.btn.small', { type: 'button', onclick: () => { S.confirmDelCase = null; renderConfigList(); } }, 'Cancel')));
      continue;
    }
    box.append(el('div.case-row' + (c.path === S.source ? '.active' : ''), {},
      el('button.item', { type: 'button', title: `${c.path}: open on the Job step`, onclick: () => open(c, 'job') },
        el('b', { text: saved ? caseName : c.title || name }),
        el('small', { text: small })),
      el('button.btn.small.go-open', { type: 'button', title: `Open ${caseName} on the Job step`, 'aria-label': `Open ${caseName}`,
        onclick: () => open(c, 'job') }, 'Open'),
      el('button.btn.small.go-run', { type: 'button', title: `Open ${caseName} and go to Run`, 'aria-label': `Open ${caseName} and go to Run`,
        onclick: () => open(c, 'run') }, 'Open → Run'),
      saved ? el('button.btn.small.go-run.del-case', { type: 'button', title: `Delete the saved case ${caseName} (asks first)`,
        'aria-label': `Delete the saved case ${caseName}`, onclick: () => { S.confirmDelCase = c.path; renderConfigList(); } }, 'Delete…') : null));
  }
  if (!box.childElementCount) box.append(el('div.empty-note', { style: { padding: '6px 8px' }, text: f ? 'No case matches the filter.' : 'no configs' }));
}

// ---------------------------------------------------------------- tree
function renderTree() {
  const t = clear($('#tree'));
  const node = (label, sel, opts = {}) => {
    const active = S.sel && sel && S.sel.kind === sel.kind && S.sel.i === sel.i;
    return el('div.node' + (active ? '.active' : ''), { onclick: () => select(sel), title: opts.title },
      opts.color ? el('span.sw', { style: { background: opts.color, border: opts.dashed ? '1px dashed #4a5753' : '' } }) : null,
      el('span', { text: label }), opts.chip ? el('span.chip' + (opts.chipCls || ''), { text: opts.chip }) : null);
  };
  const v = S.m.values;
  t.append(el('div.cat', { text: 'Analysis' }));
  // in words (the Job card names), not "flutter / pk" and "goland" (config values)
  t.append(el('div.kids', {}, node(v.model ? taskLabelOf(v.model, effMode()) : 'no task chosen', null, { chip: v.title ? '' : null })));
  t.append(el('div.cat', { text: 'Structure' }));
  const st = editor.structure();
  const sk = el('div.kids');
  if (st === 'plate') sk.append(node('Drawn plate (FE planform)', { kind: 'plate' }, { color: '#3f6f91' }));
  else if (!st) sk.append(node(structureFree() ? (effMode() === 'heating' ? 'none needed' : 'none (rigid aero)') : 'not chosen yet', null));
  else sk.append(node((STRUCT_TEXT[st] || st) + (v.structure ? '' : ' (default)'), null, { chip: v.structure_file ? 'file' : null }));
  // a rigid-aero job with its own surfaces never reads the structure: say so where it is listed
  if (st && structureUnused()) {
    sk.classList.add('unused');
    sk.lastChild.title = `Structure ${UNUSED_STRUCT_TEXT}`;
    sk.lastChild.append(el('span.chip', { text: 'not used' }));
  }
  t.append(sk);
  if (S.stage === 'structure') return;
  t.append(el('div.cat', { text: 'Lifting surfaces' }));
  const sf = el('div.kids');
  S.m.surfaces.forEach((s, i) => {
    sf.append(node(s.name, { kind: 'surface', i }, { color: SURF_COLORS[i % SURF_COLORS.length], chip: `${s.nchord}×${s.nspan}` }));
    const kids = el('div.kids');
    S.m.controls.forEach((c, k) => { if (c.surface === s.name) kids.append(node(c.name, { kind: 'control', i: k }, { color: '#b76b2a', chip: 'control' })); });
    if (kids.childElementCount) sf.append(kids);
  });
  editor.ghosts().forEach((g, i) => sf.append(node(`${g.name} (preset)`, { kind: 'ghost', i }, { color: '#e9e6dc', dashed: true, chip: `${g.nchord}×${g.nspan}` })));
  const imp = editor.aeroSurfaces().find((s) => s.implicit && !s.generated);
  if (imp) sf.append(node('plate planform (implicit)', { kind: 'plate' }, { color: '#e9e6dc', dashed: true, chip: `${imp.nchord}×${imp.nspan}` }));
  if (!S.m.surfaces.length && !editor.ghosts().length && !imp) {
    editor.generated.forEach((g, i) => sf.append(node(g.kind ? `${g.name} · ${g.kind}${(g.controls || []).length ? ' + ' + g.controls.map(c => c.name).join(', ') : ''}` : `${g.name} (${g.fromDeck ? 'deck CAERO' : 'from structure'})`, { kind: 'generated', i }, { color: '#e9e6dc', dashed: true, chip: `${g.nchord}×${g.nspan}` })));
  }
  // controls on a planform the case does not write out (preset, plate, made from the structure) belong to it; a
  // control is only without a surface when the surfaces are known and none has the name
  const planforms = editor.aeroSurfaces();
  const kept = el('div.kids');
  S.m.controls.forEach((c, k) => {
    if (S.m.surfaces.some((s) => s.name === c.surface)) return;
    if (!planforms.length || planforms.some((s) => s.name === c.surface)) kept.append(node(c.name, { kind: 'control', i: k }, { color: '#b76b2a', chip: 'control', title: `On surface ${c.surface}` }));
    else sf.append(node(`${c.name} → ${c.surface}?`, { kind: 'control', i: k }, { color: '#b84d48', chip: 'no surface', chipCls: '.error' }));
  });
  if (kept.childElementCount) sf.append(kept);
  if (!sf.childElementCount) sf.append(el('div.empty', { text: 'none - draw one or add +Surface' }));
  t.append(sf);
  const bodies = builtBodies();
  const addBody = $('#btnAddBody');
  if (addBody) addBody.hidden = !readsBodies();
  if (bodies) {                                          // edited on the Aero panels step, or part of the deck
    t.append(el('div.cat', { text: 'Bodies' }));
    t.append(el('div.kids', {}, bodies.names.map((n) => node(n, null, { color: '#8e7cc3', chip: S.m.values.aero_deck && !bodyKeys().length ? 'deck' : null }))));
  }
  for (const id of ['#btnAddSurface', '#btnAddControl']) {
    const b = $(id);
    if (!b) continue;
    b.disabled = deckInUse();
    b.title = b.disabled ? 'The panels come from the aero deck. To draw your own, press "Do not use the deck" on the right.' : id === '#btnAddSurface' ? 'Insert a surface with default dimensions' : '';
  }
  const sta = $('#btnAddStation');
  if (sta) sta.hidden = effMode() === 'heating' && !S.m.stations.length;    // no loads in that job
  if (sta && sta.hidden) return;
  t.append(el('div.cat', { text: 'Load stations' }));
  const ss = el('div.kids');
  S.m.stations.forEach((s, i) => ss.append(node(s.name, { kind: 'station', i }, { color: '#6a4ce2' })));
  if (!ss.childElementCount) ss.append(el('div.empty', { text: 'none' }));
  t.append(ss);
}

// ---------------------------------------------------------------- property panel
// A95: inspector numbers the case does not take: said under the box's row and listed by readiness() as a blocker
// while the box is on screen (a re-drawn panel shows the value the case keeps again, so nothing differs then)
// (one component for every number box: numfield.js; this is its planform-inspector form, checked as typed)
const BAD_INPUTS = BAD;
onBadChange(() => updateRunGate());
function numInput(value, onval, { step = 'any', int = false, min } = {}) {
  const inp = el('input', { type: 'text', inputmode: 'decimal', spellcheck: false, value: int ? String(value) : fnum(value) });
  let kept = inp.value;
  inp.addEventListener('input', () => {
    const t = inp.value.trim();
    const v = Number(t);
    let need = numberNeed(t, int ? 'i' : 'n') || (t === '' ? 'a number' : null);
    if (!need && min !== undefined && v < min) need = min > 0 && min < 1e-3 ? 'above 0' : `at least ${min}`;
    // onval may refuse a number (false, or the words of what it needs, e.g. 'above 0')
    const res = need ? undefined : onval(v);
    if (res === false) need = 'a value that gives a valid planform'; else if (typeof res === 'string') need = res;
    if (!need) { kept = inp.value; clearBad(inp); return; }
    const what = String(inp.getAttribute('aria-label') || 'This value').replace(/ in (metres|m|deg)$/, '');
    flagBad(inp, { label: what, need, kept, host: inp.closest('.coord-row, .form-row, .vec3') || inp.parentElement });
  });
  return inp;
}
function vec3(arr, onval) {
  return el('div.vec3', {}, arr.map((v, k) => numInput(v, (x) => { arr[k] = x; onval(); })));
}
let tieCount = 0;
/** The label belongs to the one control of its row: a click on it goes there and a screen reader says its name. */
function tie(label, node) {
  const Q = 'input:not([type=file]):not([type=hidden]), select, textarea';
  const all = !node || !node.matches ? [] : node.matches(Q) ? [node] : [...node.querySelectorAll(Q)];
  if (all.length !== 1) return label;
  if (!all[0].id) all[0].id = `fld${++tieCount}`;
  label.htmlFor = all[0].id;
  return label;
}
const row = (label, ctrl, help) => el('div.form-row', {}, tie(el('label', { text: label, title: label }), ctrl), ctrl, help ? el('div.help', { text: help }) : null);

/** Parametric planform: span, chords, LE sweep and taper. Editing one updates the others. */
function dimsCard(s, onchange, flat = false) {
  // the drawn plate is a flat MITC4 shell (z = const, refused otherwise by the checker): no dihedral box (P4)
  const defs = [['span', 'Span along y', 'm'], ['rc', 'Root chord', 'm'], ['tc', 'Tip chord', 'm'], ['sweep', 'LE sweep, plan view', 'deg'],
    ...(flat ? [] : [['dih', 'Dihedral', 'deg']]), ['taper', 'Taper ratio', '']];
  const inputs = {}, names = {};
  // angles to 0.01 deg and the taper ratio to 4 digits, as on the canvas; lengths as stored
  const shown = (k, v) => (k === 'span' ? fnum(Math.abs(v)) : k === 'sweep' || k === 'dih' ? fdeg(v) : k === 'taper' ? fnum(Math.round(v * 1e4) / 1e4) : fnum(v));
  const refresh = (except) => { const d = pfDims(s); for (const [k] of defs) if (k !== except) { inputs[k].value = shown(k, d[k]); inputs[k].classList.remove('invalid'); } fin(); };
  // a fin stands on its root: the span runs along z, the sweep is that of the side view, and the dihedral is fixed at 90
  const fin = () => {
    const v = !flat && pfVertical(s);
    names.span.textContent = v ? 'Span along z' : 'Span along y'; names.sweep.textContent = v ? 'LE sweep, side view' : 'LE sweep, plan view';
    for (const k of ['span', 'sweep']) { names[k].title = names[k].textContent; inputs[k].setAttribute('aria-label', `${names[k].textContent} in ${k === 'span' ? 'm' : 'deg'}`); }
    if (inputs.dih) { inputs.dih.disabled = v; inputs.dih.title = v ? 'A vertical surface. For a canted fin, move the tip sideways (Tip, LE y).' : ''; }
  };
  const wrap = el('div.dims');
  for (const [k, label, unit] of defs) {
    const inp = numInput(pfDims(s)[k], (v) => {
      if (!pfApplyDim(s, k, v)) return ['span', 'rc', 'tc'].includes(k) && v <= 0 ? 'above 0' : k === 'taper' && v < 0 ? 'at least 0'
        : 'a value that gives a valid planform';
      onchange(); refresh(k);
    });
    inputs[k] = inp;
    inp.value = shown(k, pfDims(s)[k]);
    inp.setAttribute('aria-label', [label, unit].filter(Boolean).join(' in '));
    const line = row(label, el('div.unit-field', {}, inp, el('span.unit', { text: unit })));
    names[k] = line.querySelector('label');
    wrap.append(line);
  }
  fin();
  wrap.append(flat ? hint('A flat plate in the x-y plane',
    'The plate is a flat shell (one z for root and tip). A wing with dihedral needs a shell FE model (Import file: Gmsh, STL / STEP); '
    + 'the aero surface can still be given dihedral on Aero geometry.')
    : hint('Plan-view numbers; dihedral raises the tip',
      'Span is measured along y and the sweep in the plan view (x-y). Dihedral raises (or lowers) the tip without changing them. '
      + 'The summary measures span, area and sweeps along the tilted surface, so with dihedral they differ slightly. For a fin the span is measured along z and the sweep in the side view (x-z).'));
  wrap.refresh = () => refresh(null);
  return wrap;
}

/** Planform by coordinates (primary input): root / tip leading-edge points and chords, x downstream, y right, z up. */
function coordCard(s, onchange, flat = false) {
  const ins = [];
  const num6 = (v) => Math.round(v * 1e6) / 1e6;
  const field = (get, set, min) => { const i = numInput(get(), (v) => { set(num6(v)); onchange(); }, { min }); ins.push([i, get]); return i; };
  let tipZ = null, zNote = null;
  const line = (label, P, chordKey, key) => {
    const inputs = [0, 1, 2].map((k) => field(() => P()[k], (v) => {
      P()[k] = v;
      if (flat && k === 2 && label === 'Root' && tipZ && !tipZ.dataset.differs) s.tle[2] = v;   // the flat plate: the tip follows the root height
    }));
    inputs.push(field(() => s[chordKey], (v) => { s[chordKey] = v; }, 0.000001));
    ['leading edge x', 'leading edge y', 'leading edge z', 'chord'].forEach((name, k) => {
      inputs[k].setAttribute('aria-label', `${label} ${name} in metres`);
    });
    if (key) inputs[2].dataset.key = key;
    if (label === 'Tip') tipZ = inputs[2];
    return el('div.coord-row', {}, el('span.cl', { text: label }), inputs);
  };
  const rootRow = line('Root', () => s.rle, 'rc', flat ? 'plate_root_le' : null), tipRow = line('Tip', () => s.tle, 'tc', flat ? 'plate_tip_le' : null);
  if (flat) zNote = el('div.field-msg.err', { hidden: true });
  // flat plate: the tip z box follows the root and is locked; a loaded case whose tip z differs is marked there,
  // with the one change that makes it valid
  const flatState = () => {
    if (!flat || !tipZ) return;
    const differs = Math.abs((s.tle[2] || 0) - (s.rle[2] || 0)) > 1e-9;
    tipZ.dataset.differs = differs ? '1' : '';
    if (!differs) delete tipZ.dataset.differs;
    tipZ.disabled = !differs;
    tipZ.title = differs ? '' : 'The plate is flat: the tip is at the root height';
    tipZ.classList.toggle('invalid', differs);
    clear(zNote);
    zNote.hidden = !differs;
    if (differs) zNote.append(`The plate is flat: root z ${fnum(s.rle[2] || 0)} m and tip z ${fnum(s.tle[2] || 0)} m must be the same. `,
      el('button.btn.small', { type: 'button', onclick: () => { s.tle[2] = s.rle[2] || 0; onchange(); card.refresh(); } }, 'Set tip z to the root z'));
  };
  const card = el('div.coords', {},
    el('div.coord-row.hd', {}, el('span.cl'), ...['LE x', 'LE y', 'LE z', 'chord'].map((t) => el('span', { text: t }))),
    rootRow, tipRow, zNote,
    hint('Leading edge and chord in m', 'Leading-edge points and chords in m (x downstream, y right / span, z up). Chords run along +x.'));
  card.refresh = () => { for (const [i, get] of ins) if (document.activeElement !== i) { i.value = fnum(get()); i.classList.remove('invalid'); } flatState(); };
  flatState();
  return card;
}

/** The plate starts with engineering dimensions. Aero surfaces retain their coordinate-first editor. */
function planformEditor(s, onchange, dimensionsFirst = false, flat = false) {
  let dims = null;
  const coords = coordCard(s, () => { onchange(); if (dims) dims.refresh(); }, flat);
  dims = dimsCard(s, () => { onchange(); coords.refresh(); }, flat);
  // a flat plate whose loaded tip z differs: the coordinates (where it is fixed) open
  if (flat && Math.abs((s.tle[2] || 0) - (s.rle[2] || 0)) > 1e-9) S.openGroups.add(dimensionsFirst ? 'pf:coords' : 'pf:dims');
  const group = dimensionsFirst ? 'pf:coords' : 'pf:dims';
  const label = dimensionsFirst ? 'Root and tip coordinates' : 'Span, chords and sweep';
  const det = el('details.adv', { open: S.openGroups.has(group) }, el('summary', { text: label }), dimensionsFirst ? coords : dims);
  det.addEventListener('toggle', () => { if (det.open) S.openGroups.add(group); else S.openGroups.delete(group); });
  return [dimensionsFirst ? dims : coords, det];
}

const mirrored = () => ['symmetric', 'antisymmetric'].includes(effSym());
/** Symmetry the solver uses: forced by a built-in structure (demo_aircraft: symmetric, the key is not read,
 *  /api/models preset_defaults), else the case value, else the route default. */
function symForced() {
  const st = String(S.m?.values?.structure || '').toLowerCase();
  const f = st && S.models?.preset_defaults?.[st]?.symmetry;
  return f ? String(f).toLowerCase() : deckSym();
}
/** aero_deck: the AERO / AEROS card of the Nastran deck says whether it is a half model (flaap.io.nastran_aero); the built mesh says it. */
function deckSym() {
  if (!S.m?.values?.aero_deck || String(S.m.values.structure || '').toLowerCase() !== 'nastran') return null;
  const s = S.pv && S.pv.aero && S.pv.aero.symmetry;
  const own = String(S.m.values.symmetry || '').toLowerCase();
  if (deckSymChoice() && ['symmetric', 'antisymmetric'].includes(own)) return own;
  return s ? String(s).toLowerCase() : null;
}
/** A half model (AEROZ XZSYM YES, AERO / AEROS SYMXZ not 0): the deck fixes the mirror plane, the case chooses symmetric or antisymmetric motion. */
function deckSymChoice() {
  const a = S.m?.values?.aero_deck && S.pv && S.pv.aero;
  return !!(a && a.deck && a.symmetry && a.symmetry !== 'none');
}
/** What fixes the symmetry when symForced() does: a built-in structure or the Nastran deck. */
function symFixedBy() {
  const st = String(S.m?.values?.structure || '').toLowerCase();
  return st && S.models?.preset_defaults?.[st]?.symmetry ? (STRUCT_TEXT[editor.structure()] || 'built-in model') : S.pv?.aero?.deck?.zaero ? 'ZAERO deck (AEROZ)' : 'Nastran deck (AERO / AEROS)';
}
function effSym() {
  return symForced() || String(S.m.values.symmetry || (route() && route().defaults.symmetry) || 'none').toLowerCase();
}
/** The preview's entry of a surface (flaap's own planform report and jig shape) while it matches the config text. */
function pvSurface(name) {
  if (!pvFresh(true)) return null;
  return ((S.pv && S.pv.aero && S.pv.aero.surfaces) || []).find((x) => x.name === name) || null;
}
/** Planform numbers as flaap reports them (flaap.geometry.surface_report, summary.geometry of a run): the preview's
 *  when it is current, else the same formulas here (aspect ratio of panel + mirror image on a half model). */
function planformNumbers(s) {
  const rep = pvSurface(s.name)?.report;
  if (rep) return { src: 'flaap', span: rep.span, area: rep.area, ar: rep.aspect_ratio, mirror: rep.aspect_ratio_basis !== 'panel',
    taper: rep.taper, le: rep.sweep_le_deg, c4: rep.sweep_c4_deg, dih: rep.dihedral_deg, mac: rep.mac };
  const d = pfDerived(s), mir = mirrored();
  return { src: 'local', span: d.span, area: d.area, ar: d.ar * (mir ? 2 : 1), mirror: mir, taper: d.taper,
    le: d.sweepLE, c4: d.sweepQC, dih: d.dihedral, mac: d.mac };
}
function derivedBox(s, plate = false) {
  const n = planformNumbers(s);
  const tilted = Math.abs(n.dih || 0) >= 0.005;   // with dihedral: say these are measured along the surface
  return el('div.derived', { 'data-source': n.src,
    title: n.src === 'flaap' ? 'Numbers from the case flaap builds (the same as summary.geometry of a run).'
      : 'Computed here with flaap\'s formulas; the case preview replaces them when it is up to date.' },
    tilted ? 'span along the surface' : 'span', el('b', { text: `${fmt(n.span, 4)} m` }), 'area', el('b', { text: `${fmt(n.area, 4)} m²` }),
    n.mirror ? 'aspect ratio (panel + mirror image)' : 'aspect ratio (panel only)', el('b', { 'data-num': 'ar', text: fmt(n.ar, 4), title: n.mirror ? '2 span² / area: the whole wing of the symmetric half model' : 'span² / area of the panel as drawn' }),
    'taper ratio', el('b', { text: fmt(n.taper, 3) }),
    tilted ? 'LE sweep in the surface plane' : 'LE sweep', el('b', { 'data-num': 'le', text: `${fdeg(n.le)}°` }),
    tilted ? '1/4-chord sweep in the surface plane' : '1/4-chord sweep', el('b', { 'data-num': 'c4', text: `${fdeg(n.c4)}°` }),
    'dihedral', el('b', { text: `${fdeg(n.dih)}°` }), 'MAC', el('b', { text: `${fmt(n.mac, 4)} m` }),
    // A09: the plate counts its shell elements ("boxes 96" read as aero boxes), a surface its aero panels
    ...(plate ? ['shell elements', el('b', { text: String(Math.round(num(S.m.values.plate_nchord, 8)) * Math.round(num(S.m.values.plate_nspan, 12))) })]
      : ['aero panels', el('b', { text: String(s.nchord * s.nspan) })]));
}

/** Per-surface planform table (Aero geometry overview): flaap's numbers from the case preview, for drawn surfaces
 *  and for the planform a structure preset brings (e.g. the Goland wing sheared by beam_sweep). */
function planformTable() {
  const list = pvFresh(true) ? ((S.pv && S.pv.aero && S.pv.aero.surfaces) || []).filter((x) => x.report) : [];
  if (!list.length) return S.pvLoading ? el('div.pf-table.help.dim', { text: 'Planform numbers: reading the case…' }) : null;
  const deg = (v) => (v === null || v === undefined ? '–' : `${fdeg(v)}°`);
  const mir = list.some((x) => x.report.aspect_ratio_basis !== 'panel');
  const anyJig = list.some((x) => x.jig);
  return el('div.pf-table', {},
    el('table.data.small', { id: 'planformTable' },
      // short column heads (the narrow inspector must not scroll sideways); the full name is each head's tooltip
      el('thead', {}, el('tr', {}, [['Surface', 'Surface'], ['Λ LE', 'Leading-edge sweep'], ['Λ c/4', 'Quarter-chord sweep'], ['Γ', 'Dihedral'],
        ['λ', 'Taper ratio (tip / root chord)'], ['AR', mir ? 'Aspect ratio of the panel and its mirror image (whole wing of the half model)' : 'Aspect ratio of the panel only'],
        ['S m²', 'Area of the panel in its own plane (with dihedral)'], ...(anyJig ? [['Twist', 'Twist root → tip']] : [])].map(([t, full]) => el('th', { text: t, title: full, 'aria-label': full })))),
      el('tbody', {}, list.map((x) => { const r = x.report; return el('tr', { 'data-surface': x.name },
        el('td', { text: x.name }), el('td', { text: deg(r.sweep_le_deg) }), el('td', { text: deg(r.sweep_c4_deg) }),
        el('td', { text: deg(r.dihedral_deg) }), el('td', { text: fmt(r.taper, 3) }), el('td', { text: fmt(r.aspect_ratio, 4) }),
        el('td', { text: fmt(r.area, 4) }),
        ...(anyJig ? [el('td', { text: x.jig ? `${fmt(r.twist_root_deg, 3)}° → ${fmt(r.twist_tip_deg, 3)}°` : '–' })] : [])); }))),
    hint('As built for the case · hover a head for its name', `Λ LE / Λ c/4: leading-edge / quarter-chord sweep, Γ: dihedral, λ: taper ratio, AR: aspect ratio (${mir ? 'panel + mirror image' : 'panel only'}), S: area. The same numbers as summary.geometry of a run. Sweeps in the plane of the surface; twist streamwise, + = leading edge up.`));
}

/** The planform table under a selected surface (only with more than one surface) or a preset planform. */
function surfacesTable() {
  if (S.stage !== 'aero' || isPlant()) return null;
  if (S.sel && S.sel.kind === 'surface' && editor.aeroSurfaces().length < 2) return null;
  return planformTable();
}
function refreshPlanformTable() {
  const p = $('#props');
  if (!p) return;
  const old = p.querySelector('.pf-table');
  const t = S.sel ? surfacesTable() : (S.stage === 'aero' && !isPlant() ? planformTable() : null);
  if (old && t) old.replaceWith(t);
  else if (old) old.remove();
  else if (t && S.sel && (S.sel.kind === 'surface' || S.sel.kind === 'ghost')) p.append(t);
}

// ---------------------------------------------------------------- jig shape: incidenceN / twistN / twist_axisN / airfoilN
/** null when this job reads the jig shape, else the list of the jobs that do (specs.JIG_USERS via /api/models). */
function jigIgnoredBy() {
  const ju = S.models && S.models.jig_users;
  if (!ju) return null;
  const m = String(S.m.values.model || '').toLowerCase();
  const md = String(S.m.values.mode || editor.defaults?.mode || '').toLowerCase();
  if (m in ju && (ju[m] === null || ju[m].includes(md))) return null;
  // the users named as the Job page names them (task · method), not as config values ("uvlm (steady / gust)")
  const uses = (x) => x.model in ju && (ju[x.model] === null || ju[x.model].includes(String(x.mode || '').toLowerCase()));
  const names = [];
  for (const t of S.models?.tasks || []) {
    const ms = t.methods.filter(uses);
    if (!ms.length) continue;
    const tt = t.title.replace(/\s*\(.*$/, '');
    names.push(ms.length === t.methods.length ? tt : `${tt} (${ms.map((x) => x.label.replace(/\s*\(.*$/, '')).join(', ')})`);
  }
  return names.length ? names.join('; ') : Object.keys(ju).join(', ');
}
/** The global airfoil key applies (route aero) to surfaces without airfoilN, not to fins (dihedral >= 60 deg). */
function globalAirfoilFor(s) {
  if (String(S.m.values.model || '').toLowerCase() !== 'aero' || !S.m.values.airfoil) return null;
  return Math.abs(pfDerived(s).dihedral) >= 60 ? null : S.m.values.airfoil;
}
const jigFor = (s) => jigShape(S.m.values, s, pvSurface(s.name), globalAirfoilFor(s));
const jigScale = () => Math.max(1, Number($('#g3Jig')?.value) || 1);
const deg3 = (v) => `${v > 0 ? '+' : ''}${fmt(v, 4)}°`;

/** Side view of the root and tip sections (chord normalised), angles and camber drawn jigScale() times larger. */
function jigSketch(shape) {
  const W = 300, H = 96, c = 220, x0 = 40, y0 = 50, k = jigScale();
  const NS = 'http://www.w3.org/2000/svg';
  const svg = document.createElementNS(NS, 'svg');
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.setAttribute('class', 'jig-mini');
  svg.setAttribute('role', 'img');
  svg.setAttribute('aria-label', `Root and tip sections, drawn ${k} times larger`);
  const add = (tag, attrs, text) => { const e = document.createElementNS(NS, tag); for (const [a, v] of Object.entries(attrs)) e.setAttribute(a, v); if (text) e.textContent = text; svg.append(e); return e; };
  add('line', { x1: x0 - 14, y1: y0, x2: x0 + c + 14, y2: y0, class: 'jm-axis' });
  const sec = (eta, cls) => {
    const phi = k * shape.angle(eta) * Math.PI / 180, z = shape.z(eta), a = shape.axis;
    const pts = shape.xi.map((xi, i) => {
      const s0 = (xi - a), h = k * z[i];
      const sx = s0 * Math.cos(phi) + h * Math.sin(phi), hz = h * Math.cos(phi) - s0 * Math.sin(phi);
      return `${(x0 + (a + sx) * c).toFixed(1)},${(y0 - hz * c).toFixed(1)}`;
    });
    add('polyline', { points: pts.join(' '), class: cls });
  };
  sec(0, 'jm-root'); sec(1, 'jm-tip');
  add('text', { x: 4, y: 14, class: 'jm-lab' }, `root ${deg3(shape.angle(0))}`);
  add('text', { x: 4, y: 28, class: 'jm-lab tip' }, `tip ${deg3(shape.angle(1))}`);
  add('text', { x: W - 4, y: 14, class: 'jm-lab', 'text-anchor': 'end' }, `drawn ×${k}`);
  add('text', { x: x0 - 16, y: y0 + 4, class: 'jm-lab small', 'text-anchor': 'end' }, 'LE');
  return svg;
}

function jigReadout(s) {
  const box = el('div.jig-readout', { 'data-jig': 'readout' });
  const sh = jigFor(s);
  if (!sh) { box.append(el('div', { text: 'Flat: no incidence, twist or camber.' })); return box; }
  const fromPv = !!(pvSurface(s.name) && pvSurface(s.name).jig);
  const lines = [];
  lines.push(sh.root === 0 && sh.tip === 0 ? 'No twist.'
    : `Streamwise twist ${deg3(sh.root)} at the root → ${deg3(sh.tip)} at the tip: ${sh.washout >= 0 ? 'washout' : 'wash-in'} ${fmt(Math.abs(sh.washout), 4)}°.`);
  if (sh.normalAxis) {
    const lam = lineSweep(s, sh.axis) * 180 / Math.PI;
    lines.push(`Twist is given normal to the ${fmt(sh.axis, 3)} c line (sweep ${fmt(lam, 4)}°); flaap uses θ cos Λ = θ × ${fmt(Math.cos(lam * Math.PI / 180), 4)} streamwise.`);
  }
  if (sh.incidence) lines.push(`Section angle with the ${deg3(sh.incidence)} incidence: root ${deg3(sh.angle(0))}, tip ${deg3(sh.angle(1))}.`);
  const ml = (t) => (meanLineKind(t) === 'naca' ? t.toUpperCase().replace('NACA', 'NACA ') : t);
  lines.push(sh.meanRoot === sh.meanTip ? `Mean line ${ml(sh.meanRoot)}.` : `Mean line ${ml(sh.meanRoot)} at the root → ${ml(sh.meanTip)} at the tip (linear in span).`);
  if (!jigOf(S.m.values, s.name).airfoil && globalAirfoilFor(s)) lines.push(`From the global airfoil key (${S.m.values.airfoil}).`);
  if (sh.fileMissing && !fromPv) lines.push('A mean-line file is read by flaap: it is drawn flat until the case preview has read it.');
  if (sh.twistError) lines.push(`Twist not readable: ${sh.twistError}.`);
  for (const t of lines) box.append(el('div', { text: t }));
  box.append(jigSketch(sh));
  box.append(el('div.help.small.dim', { text: fromPv ? 'Twist and mean line as flaap builds them (case preview).' : 'Computed here with flaap\'s rules; the case preview confirms them.' }));
  return box;
}
function refreshJig() {
  const box = $('#props [data-jig="readout"]');
  if (!box || !S.sel || S.sel.kind !== 'surface') return;
  const s = S.m.surfaces[S.sel.i];
  if (!s) return;
  box.replaceWith(jigReadout(s));
  // the chip on the group's title says the same as the read-out (a twist of 0 at every station is flat)
  const chip = $('#props details.jig > summary > .n');
  if (chip) chip.textContent = jigFor(s) ? '  set' : '  flat';
}

/** Incidence / twist / camber editor of one surface; each key written back in the config grammar, untouched keys
 *  keep their text, index and comment. */
function jigEditor(s) {
  const m = S.m, j = jigOf(m.values, s.name);
  const stash = S.jigStash || (S.jigStash = {});
  const msg = el('div.jig-msg.err', { hidden: true, role: 'alert', 'data-jig': 'message' });   // not .field-msg: markFields() clears those
  // the message goes right under the field it is about, not at the foot of the group
  const fail = (inp, text) => {
    inp.classList.add('invalid'); msg.hidden = false; msg.textContent = text;
    (inp.closest('.form-row') || inp.closest('.jig-pair') || inp).after(msg);
  };
  const ok = (...inps) => { inps.forEach((i) => i.classList.remove('invalid')); msg.hidden = true; };
  let live = true;   // false once this editor is re-rendered: a detached field (blur on removal) writes nothing
  const write = (kind, fields) => { if (!live) return; setJig(m, kind, s.name, fields); modelChanged({ props: false, tree: false }); refreshJig(); };
  const numOk = (t) => t !== '' && Number.isFinite(Number(t));
  const txt = (attrs) => el('input', { type: 'text', inputmode: 'decimal', spellcheck: false, ...attrs });
  const unitF = (inp, unit) => el('div.unit-field', {}, inp, el('span.unit', { text: unit }));

  // incidence
  const inc = txt({ 'data-jig': 'incidence', value: j.incidence ? j.incidence.fields.join(', ') : '', placeholder: '0', 'aria-label': 'Incidence in degrees' });
  inc.addEventListener('change', () => {
    const t = inc.value.trim();
    if (t !== '' && !numOk(t)) return fail(inc, 'Incidence: one angle in degrees.');
    ok(inc); write('incidence', t === '' || (Number(t) === 0 && !jigOf(m.values, s.name).incidence) ? null : [t]);
  });

  // twist
  const tw = j.twist ? parseTwist(j.twist.fields) : null;
  const mode0 = !j.twist ? 'none' : tw.linear ? 'linear' : 'stations';
  const modeSel = el('select', { 'data-jig': 'twist-mode', 'aria-label': 'Twist distribution' },
    [['none', 'none (untwisted)'], ['linear', 'linear from root to tip'], ['stations', 'given at span stations']].map(([v, t]) => el('option', { value: v, text: t, selected: v === mode0 })));
  const rootIn = txt({ 'data-jig': 'twist-root', value: mode0 === 'linear' ? j.twist.fields[0] : '', placeholder: '0', 'aria-label': 'Root twist in degrees' });
  const tipIn = txt({ 'data-jig': 'twist-tip', value: mode0 === 'linear' ? j.twist.fields[1] : '', placeholder: '0', 'aria-label': 'Tip twist in degrees' });
  const staIn = txt({ 'data-jig': 'twist-stations', value: mode0 === 'stations' ? j.twist.fields.join(', ') : '', placeholder: '0:0, 0.5:-1, 1:-3', 'aria-label': 'Twist at span stations: span fraction:twist in degrees' });
  const linRow = el('div.jig-pair', { hidden: mode0 !== 'linear' }, el('span', { text: 'root' }), unitF(rootIn, 'deg'), el('span', { text: 'tip' }), unitF(tipIn, 'deg'));
  const staRow = el('div', { hidden: mode0 !== 'stations' }, staIn,
    hint('span fraction:twist in deg (span fraction 0 = root, 1 = tip)', 'Linear between the stations, constant beyond the ends.'));
  const writeLinear = () => {
    const r = rootIn.value.trim() || '0', t = tipIn.value.trim() || '0';
    if (!numOk(r)) return fail(rootIn, 'Root twist: an angle in degrees.');
    if (!numOk(t)) return fail(tipIn, 'Tip twist: an angle in degrees.');
    ok(rootIn, tipIn); write('twist', [r, t]);
  };
  rootIn.addEventListener('change', writeLinear); tipIn.addEventListener('change', writeLinear);
  staIn.addEventListener('change', () => {
    const f = staIn.value.split(/[,;]/).map((x) => x.trim()).filter(Boolean);
    const p = parseTwist(f);
    if (p.error || p.linear) return fail(staIn, `Not used yet: ${p.error || 'give pairs span fraction:twist, e.g. 0:0, 1:-3'}.`);
    ok(staIn); write('twist', f);
  });
  modeSel.addEventListener('change', () => {
    // a typed-in field elsewhere in the editor commits first (its change event), not after the re-render
    const ae = document.activeElement;
    if (ae && ae !== modeSel && ae.closest && ae.closest('[data-jig="editor"]')) ae.blur();
    const cur = jigOf(m.values, s.name).twist;
    // no twist yet: start from 0 at root and tip, so the root/tip (or station) fields appear to be filled in
    const pairs = (cur ? parseTwist(cur.fields).pairs : stash[s.name] ? parseTwist(stash[s.name]).pairs : null) || [[0, 0], [1, 0]];
    const at = (e) => { if (!pairs) return 0; const p = pairs; if (e <= p[0][0]) return p[0][1]; if (e >= p[p.length - 1][0]) return p[p.length - 1][1]; for (let i = 1; i < p.length; i++) if (e <= p[i][0]) return p[i - 1][1] + (p[i][1] - p[i - 1][1]) * (e - p[i - 1][0]) / (p[i][0] - p[i - 1][0]); return 0; };
    const r6 = (x) => String(Math.round(x * 1e6) / 1e6);
    if (modeSel.value === 'none') { if (cur) { stash[s.name] = cur.fields; write('twist', null); } }
    else if (modeSel.value === 'linear' && pairs) write('twist', [r6(at(0)), r6(at(1))]);
    else if (modeSel.value === 'stations' && pairs) write('twist', pairs.map(([e, d]) => `${r6(e)}:${r6(d)}`));
    const now = jigOf(m.values, s.name).twist;     // the old inline comment described the other form
    if (cur && now && now.key === cur.key && m.comments) delete m.comments[cur.key];
    live = false;
    modelChanged({ props: false, tree: false });
    renderProps();
    const first = document.querySelector(modeSel.value === 'linear' ? '[data-jig="twist-root"]' : modeSel.value === 'stations' ? '[data-jig="twist-stations"]' : null);
    if (first && !cur) first.focus();
  });

  // twist axis
  const ax = j.twist_axis ? j.twist_axis.fields : [];
  const axSel = el('select', { 'data-jig': 'axis', 'aria-label': 'Twist measured',
    title: 'Streamwise: the angles are those of sections along the flow. Normal: of sections normal to the swept axis at the chord fraction given; '
      + 'the streamwise twist is then that angle × cos(axis sweep). Incidence and twist tilt the flow-tangency condition of flat panels, so no pivot point enters.' },
    choiceOptions(S.models, 'twist_axis', 'mode', { streamwise: 'streamwise sections', normal: 'normal to a swept axis' })
      .map(([v, t, tip]) => el('option', { value: v, text: t, title: tip || '', selected: String(ax[0] || 'streamwise').toLowerCase() === v })));
  const fracIn = txt({ 'data-jig': 'axis-frac', value: ax[1] ?? '', placeholder: '0.25', 'aria-label': 'Axis chord fraction' });
  const fracRow = el('div.jig-pair', { hidden: axSel.value !== 'normal' }, el('span', { text: 'axis at' }), unitF(fracIn, 'x/c'));
  const writeAxis = () => {
    const f = fracIn.value.trim();
    if (f !== '' && (!numOk(f) || Number(f) < 0 || Number(f) > 1)) return fail(fracIn, 'Axis chord fraction: 0 to 1.');
    ok(fracIn);
    fracRow.hidden = axSel.value !== 'normal';
    write('twist_axis', axSel.value === 'normal' ? ['normal', ...(f ? [f] : [])] : null);   // streamwise is the default
  };
  axSel.addEventListener('change', writeAxis); fracIn.addEventListener('change', writeAxis);

  // mean lines (root, tip)
  const af = j.airfoil ? j.airfoil.fields : [];
  const mlRow = (end, spec) => {
    const kind0 = spec === undefined ? (end === 'tip' ? 'same' : 'flat') : meanLineKind(spec);
    const kind = el('select', { 'data-jig': `mean-${end}-kind`, 'aria-label': `${end} mean line` },
      [...(end === 'tip' ? [['same', 'same as root']] : []), ['flat', 'flat'], ['naca', 'NACA 4-digit'], ['file', 'from a file (x/c, z/c columns)']]
        .map(([v, t]) => el('option', { value: v, text: t, selected: v === kind0 })));
    const val = el('input', { type: 'text', spellcheck: false, 'data-jig': `mean-${end}`, 'aria-label': `${end} mean line NACA digits or file`,
      value: kind0 === 'naca' ? String(spec).replace(/^naca/i, '') : kind0 === 'file' ? spec : '',
      placeholder: kind0 === 'file' ? 'mean_line.dat' : '2412', hidden: kind0 !== 'naca' && kind0 !== 'file' });
    kind.addEventListener('change', () => {
      val.hidden = kind.value !== 'naca' && kind.value !== 'file';
      val.placeholder = kind.value === 'file' ? 'mean_line.dat (relative to the config)' : '2412';
      if (kind.value === 'naca' && !/^\d{2}(\d{2})?$/.test(val.value.trim())) val.value = '';
      if (val.hidden || val.value.trim()) writeMean(); else val.focus();
    });
    val.addEventListener('change', writeMean);
    return { kind, val, row: el('div.jig-pair', {}, kind, val) };
  };
  const mr = mlRow('root', af[0]), mt = mlRow('tip', af[1]);
  function writeMean() {
    const spec = (r) => {
      if (r.kind.value === 'flat') return 'flat';
      const t = r.val.value.trim();
      if (r.kind.value === 'naca') { if (!/^\d{2}(\d{2})?$/.test(t.replace(/^naca/i, ''))) { fail(r.val, 'NACA mean line: 4 digits such as 2412 (or 2 digits, 24).'); return undefined; } return `naca${t.replace(/^naca/i, '')}`; }
      if (!t) { fail(r.val, 'Give the mean-line file (two columns x/c, z/c), relative to the config.'); return undefined; }
      return t;
    };
    const root = spec(mr);
    const tip = mt.kind.value === 'same' ? null : spec(mt);
    if (root === undefined || tip === undefined) return;
    ok(mr.val, mt.val);
    write('airfoil', root === 'flat' && (tip === null || tip === 'flat') ? null : [root, ...(tip !== null ? [tip] : [])]);
  }

  const ign = jigIgnoredBy();
  const has = JIG_KINDS.some((k) => j[k]);
  const det = el('details.adv.jig', { open: has || S.openGroups.has('jig'), 'data-jig': 'editor' },
    // the same word as the read-out under the group ("Flat: no incidence, twist or camber.")
    el('summary', {}, 'Incidence / twist / camber', el('span.n', { text: jigFor(s) ? '  set' : '  flat' })),
    ign ? el('div.help.warn', { text: `${taskLabelOf(S.m.values.model, effMode())} does not use these: they are kept in the case but have no effect on this run.`, title: `Used by: ${ign}.` }) : null,
    row('Incidence', unitF(inc, 'deg'), 'whole surface, + = leading edge up'),
    // P7: sign and what the twist turns about (the panels stay flat: the angle enters the flow-tangency condition)
    row('Twist', modeSel, '+ = leading edge up, washout is negative; no pivot point: the panels stay flat'), linRow, staRow,
    row('Twist measured', axSel), fracRow,
    row('Mean line at root', mr.row), row('Mean line at tip', mt.row),
    msg, jigReadout(s), el('div.cfgkey.mono.small.dim', { text: 'incidenceN, twistN, twist_axisN, airfoilN' }));
  det.addEventListener('toggle', () => { if (det.open) S.openGroups.add('jig'); else S.openGroups.delete('jig'); });
  return det;
}

const liveChange = (kind) => {
  if (kind === 'surface' && S.linkPlate && S.sel && S.sel.i === 0) setPlate(S.m, S.m.surfaces[0]);
  if (kind === 'plate' && S.linkPlate && S.m.surfaces[0]) Object.assign(S.m.surfaces[0], pick(getPlate(S.m)));
  modelChanged({ props: false, tree: kind !== 'station' && kind !== 'plate' });
  refreshDerived();
  if (kind === 'surface' && editor) editor.fitIfTiny();     // a wing typed in at 0.07 m span would stay a dot at the default zoom
};
const pick = (p) => ({ rle: [...p.rle], rc: p.rc, tle: [...p.tle], tc: p.tc });

function refreshDerived() {
  const box = $('#props .derived');
  if (!box || !S.sel) return;
  const s = S.sel.kind === 'surface' ? S.m.surfaces[S.sel.i] : S.sel.kind === 'plate' ? getPlate(S.m) : null;
  if (s) box.replaceWith(derivedBox(s, S.sel.kind === 'plate'));
}

function renderProps() {
  const p = clear($('#props'));
  const sel = S.sel;
  const it = $('#inspectorTitle');                  // what the panel below shows: the selection, the plate, or the case
  if (it) it.textContent = sel && ['surface', 'control', 'station', 'plate', 'ghost', 'generated'].includes(sel.kind) ? (sel.kind === 'plate' ? 'Planform and material' : 'Selected item')
    : S.stage === 'structure' && editor.structure() === 'plate' ? 'Planform and material' : 'Case overview';
  if (!sel) return renderOverview(p);
  if (sel.kind === 'surface') {
    const s = S.m.surfaces[sel.i];
    if (!s) return renderOverview(p);
    const nameIn = el('input', { value: s.name });
    nameIn.addEventListener('change', () => {
      const typed = nameIn.value.trim();
      const nv = typed.replace(/[\s,]+/g, '_');
      if (!nv) { nameIn.value = s.name; return; }
      if (nv === s.name) return;
      // names are unique and belong to their owner: controls, jig shapes and splines find a surface by its name (U84)
      if (S.m.surfaces.some((x, j) => j !== sel.i && x.name === nv)) {
        toast(`Another surface is already called “${nv}”; the name stays “${s.name}”.`, true);
        nameIn.value = s.name; return;
      }
      if (nv !== typed) { nameIn.value = nv; toast(`Spaces and commas cannot be in a name: it is “${nv}”.`); }
      renameSurfaceRefs(S.m, s.name, nv, S.models?.indexed_refs);     // controls, stations and every row that names the surface
      s.name = nv; modelChanged({ form: true });
    });
    p.append(el('h4', { text: `Surface ${sel.i + 1}` }),
      row('Name', nameIn),
      ...planformEditor(s, () => liveChange('surface')),
      row('Panels chord', numInput(s.nchord, (v) => { s.nchord = v; liveChange('surface'); }, { int: true, step: 1, min: 1 }), 'aero panels along the chord'),
      row('Panels span', numInput(s.nspan, (v) => { s.nspan = v; liveChange('surface'); }, { int: true, step: 1, min: 1 }), pfSpan(s) === s.nspan ? 'aero panels along the span'
        : `the solver uses ${pfSpan(s)}, with edges on the wake of the surface in front`),
      derivedBox(s),
      jigEditor(s),
      el('div.row.gap.wrap', {},
        el('button.btn.small', { onclick: () => addControl(s.name) }, '+ Control on this'),
        el('button.btn.small', { onclick: () => duplicateSurface(sel.i) }, 'Duplicate'),
        el('button.btn.small', { onclick: () => { s.tle = [s.tle[0], -s.tle[1], s.tle[2]]; s.rle = [s.rle[0], -s.rle[1], s.rle[2]]; modelChanged(); } }, 'Flip y'),
        editor.structure() === 'plate' && sel.i === 0
          ? el('button.btn.small', { onclick: () => { setPlate(S.m, s); modelChanged({ form: true }); } }, 'Plate ← this') : null,
        el('button.btn.small.danger', { onclick: () => deleteSel() }, 'Delete')),
      ...[surfacesTable()].filter(Boolean));
    return;
  }
  if (sel.kind === 'control') {
    const c = S.m.controls[sel.i];
    if (!c) return renderOverview(p);
    const planforms = editor.aeroSurfaces();          // the drawn surfaces, or the preset / plate / generated planform
    const sfSel = el('select', {}, planforms.map((s) => el('option', { value: s.name, text: s.name, selected: s.name === c.surface })));
    if (!planforms.some((s) => s.name === c.surface)) sfSel.prepend(el('option', { value: c.surface, text: planforms.length ? `${c.surface} (missing)` : c.surface, selected: true }));
    sfSel.addEventListener('change', () => { c.surface = sfSel.value; modelChanged(); });
    const nameIn = el('input', { value: c.name });
    nameIn.addEventListener('change', () => {
      const typed = nameIn.value.trim(), nv = typed.replace(/[\s,]+/g, '_');
      if (!nv || nv === c.name) { nameIn.value = c.name; return; }
      if (caseControlNames().includes(nv)) { toast(`Another control is already called “${nv}”; the name stays “${c.name}”.`, true); nameIn.value = c.name; return; }
      if (nv !== typed) { nameIn.value = nv; toast(`Spaces and commas cannot be in a name: it is “${nv}”.`); }
      renameControlRefs(c.name, nv);               // its deflections, hinge settings and links go with it
      // the parts of one control (right and left aileron) share the name: they stay one control
      const old = c.name, parts = S.m.controls.filter((x) => x.name === old);
      for (const x of parts) x.name = nv;
      if (parts.length > 1) toast(`All ${parts.length} parts of “${old}” are now “${nv}”.`);
      modelChanged({ form: true });
    });
    const sf = planforms.find((s) => s.name === c.surface);
    const nb = sf ? controlBoxes(sf, c).length : null;
    p.append(el('h4', { text: `Control ${sel.i + 1}` }),
      row('Name', nameIn), row('On surface', sfSel),
      row('Hinge line (x/c)', numInput(c.hinge, (v) => { c.hinge = v; liveChange('control'); }, { step: 0.01, min: 0 }), 'fraction of the local chord; panels whose centre lies aft of it move'),
      row('Span from (η)', numInput(c.eta0, (v) => { c.eta0 = v; liveChange('control'); }, { step: 0.01, min: 0 })),
      row('Span to (η)', numInput(c.eta1, (v) => { c.eta1 = v; liveChange('control'); }, { step: 0.01, min: 0 }), 'fractions of the surface span, root 0 to tip 1'),
      el('div.derived', {}, 'aero panels on the control', el('b', { text: nb === null ? '–' : String(nb) })),
      // A21 / A31: where the rest of a control is set (it depends on the task, not on the geometry)
      hint(`${String(S.m.values.model || '') === 'flutter' ? 'Hinge stiffness and inertia' : 'Deflection'}: set on ${(flowSteps().find((f) => f[0] === 'analysis') || [])[1] || 'the conditions step'}`, 'The deflection (trim, steady aero, maneuver, transient) and the hinge stiffness, inertia and damping (flutter with a control mode) belong to the task, so they are set on the conditions step of the task, not here.'),
      el('div.row.gap', {}, el('button.btn.small.danger', { onclick: () => deleteSel() }, 'Delete')));
    return;
  }
  if (sel.kind === 'station') {
    const s = S.m.stations[sel.i];
    if (!s) return renderOverview(p);
    const nameIn = el('input', { value: s.name });
    nameIn.addEventListener('change', () => {
      const typed = nameIn.value.trim(), nv = typed.replace(/[\s,]+/g, '_');
      if (!nv || nv === s.name) { nameIn.value = s.name; return; }
      if (S.m.stations.some((x, j) => j !== sel.i && x.name === nv)) { toast(`Another station is already called “${nv}”; the name stays “${s.name}”.`, true); nameIn.value = s.name; return; }
      if (nv !== typed) { nameIn.value = nv; toast(`Spaces and commas cannot be in a name: it is “${nv}”.`); }
      renameStationRefs(s.name, nv);
      s.name = nv; modelChanged({ form: true });
    });
    const onIn = el('input', { value: (s.on || []).join(', '), placeholder: 'all' });
    onIn.addEventListener('change', () => {
      const on = onIn.value.split(/[\s,]+/).filter(Boolean);
      if (on.length) s.on = on; else delete s.on;
      modelChanged();
    });
    p.append(el('h4', { text: `Station ${sel.i + 1}` }), row('Name', nameIn),
      row('Point x, y, z [m]', vec3(s.p, () => liveChange('station'))),
      row('Axis x, y, z', vec3(s.a, () => liveChange('station')), 'Normal of the cut plane (dashed); moments are about this axis'),
      row('Surfaces', onIn, 'Count only the panels of these surfaces (names or how they start, with commas). Empty: every surface beyond the cut plane'),
      el('div.row.gap', {}, el('button.btn.small.danger', { onclick: () => deleteSel() }, 'Delete')));
    return;
  }
  if (sel.kind === 'plate') {
    const pf = getPlate(S.m);
    const upd = () => {
      followPlateClamp(S.m.values, getPlate(S.m), pf);
      setPlate(S.m, pf);
      clamp.value = S.m.values.clamp ?? '';
      liveChange('plate');
    };
    const setv = (k, v) => { if (v === '' || v === undefined) delete S.m.values[k]; else S.m.values[k] = String(v); modelChanged({ props: false, form: k === 'material' }); };
    const mats = (S.models && S.models.choices.material) || ['aluminum'];
    const matSel = el('select', { 'data-key': 'material' }, el('option', { value: '', text: `(default: ${inSentence(optText(mats[0], 'material'))})` }),
      mats.map((m) => el('option', { value: m, text: optText(m, 'material'), selected: S.m.values.material === m })));
    matSel.addEventListener('change', () => {
      if (matSel.value) S.m.values.material = matSel.value; else delete S.m.values.material;
      modelChanged({ props: true, form: true });          // "custom" brings the E, nu and rho fields
      $('#props select[data-key="material"]')?.focus();
    });
    // E, nu and rho under the material they belong to: with "custom", or when the case gives them (they overrule a
    // named material; they used to sit in the closed "Advanced structure settings", away from the material)
    const custom = String(S.m.values.material || '').toLowerCase() === 'custom';
    const matKeys = ['young', 'poisson', 'material_density'].filter((k) => custom || k in S.m.values);
    const matSpecs = route()?.groups.flatMap((g) => g.keys).filter((k) => matKeys.includes(k.key)) || [];
    matSpecs.sort((a, b) => matKeys.indexOf(a.key) - matKeys.indexOf(b.key));
    const thick = el('input', { 'data-key': 'thickness', value: S.m.values.thickness ?? '', placeholder: '0.002' });
    thick.addEventListener('change', () => setv('thickness', thick.value.trim()));
    const clamp = el('input', { 'data-key': 'clamp', value: S.m.values.clamp ?? '', placeholder: 'y, 0.0', 'aria-label': 'Clamp line' });
    clamp.addEventListener('change', () => setv('clamp', clamp.value.trim()));
    const clampPart = el('input', { value: S.m.values.clamp_range ?? '', placeholder: 'whole edge', 'aria-label': 'Clamped part of the line', 'data-key': 'clamp_range' });
    clampPart.addEventListener('change', () => setv('clamp_range', clampPart.value.trim()));
    const clampSpring = el('input', { value: S.m.values.clamp_spring ?? '', placeholder: 'rigid', 'aria-label': 'Root fixture rotational stiffness', 'data-key': 'clamp_spring' });
    clampSpring.addEventListener('change', () => setv('clamp_spring', clampSpring.value.trim()));
    // Clamped edge as buttons writing the same clamp value. The plate solver clamps one line y = const
    // (flaap/launcher/builder.py _clamp), so root / tip / free are offered; a leading- or trailing-edge clamp is not supported.
    const clampEdge = () => {
      const c = String(S.m.values.clamp ?? 'y, 0').trim().toLowerCase();
      if (c === 'none') return 'free';
      const m = /^y\s*,\s*([-+0-9.eE]+)$/.exec(c);
      if (!m) return '';
      const y = Number(m[1]), q = getPlate(S.m);
      return Math.abs(y - q.rle[1]) < 1e-9 ? 'root' : Math.abs(y - q.tle[1]) < 1e-9 ? 'tip' : '';
    };
    const clampSeg = el('div.seg.wide.clamp-seg', { role: 'group', 'aria-label': 'Clamped edge' },
      [['root', 'Root edge'], ['tip', 'Tip edge'], ['free', 'Free (none)']].map(([id, label]) => el('button' + (clampEdge() === id ? '.active' : ''), {
        type: 'button', 'data-clamp': id, 'aria-pressed': String(clampEdge() === id),
        onclick: () => {
          const q = getPlate(S.m);
          const val = id === 'free' ? 'none' : `y, ${R6(id === 'root' ? q.rle[1] : q.tle[1])}`;
          const def = Math.abs(q.rle[1]) < 1e-12 && id === 'root';      // the default clamp (y, 0.0) stays unwritten
          if (def && S.m.values.clamp === undefined) return;
          S.m.values.clamp = val;
          clamp.value = val;
          modelChanged({ props: true });
        } }, label)));
    const nc = el('input', { 'data-key': 'plate_nchord', type: 'number', step: 1, min: 1, value: S.m.values.plate_nchord ?? '', placeholder: '8' });
    nc.addEventListener('change', () => setv('plate_nchord', nc.value.trim()));
    const ns = el('input', { 'data-key': 'plate_nspan', type: 'number', step: 1, min: 1, value: S.m.values.plate_nspan ?? '', placeholder: '12' });
    ns.addEventListener('change', () => setv('plate_nspan', ns.value.trim()));
    const link = el('input', { type: 'checkbox', checked: S.linkPlate });
    link.addEventListener('change', () => {
      S.linkPlate = link.checked;
      if (S.linkPlate && S.m.surfaces[0]) { Object.assign(S.m.surfaces[0], pick(getPlate(S.m))); modelChanged(); }
    });
    const aeroJob = !skippedSteps().has('aero');                  // modal: no aero surface items
    p.append(el('h4', { text: 'Plate structure (FE)' }),
      ...planformEditor(pf, upd, true, true),
      el('div.cfgkey.mono.small.dim', { text: `${PLATE_KEYS.slice(0, 4).join(', ')}; elements: plate_nchord, plate_nspan` }),
      // the same field | unit columns as the planform rows above (Thickness had its "m" under the box, A08 / C9)
      row('Shell elements along the chord', el('div.unit-field', {}, nc, el('span.unit'))),
      row('Shell elements along the span', el('div.unit-field', {}, ns, el('span.unit'))),
      row('Thickness', el('div.unit-field', {}, thick, el('span.unit', { text: 'm' }))),
      row('Material', el('div.unit-field', {}, matSel, el('span.unit')), !custom && matSpecs.length ? 'The values below replace those of this material.' : null),
      ...matSpecs.map((k) => formRow(k, custom)),
      row('Clamped edge', clampSeg, clampEdge() ? null : `custom clamp line: ${S.m.values.clamp}`),
      el('details.adv.clamp-adv', { open: S.m.values.clamp_range !== undefined || S.m.values.clamp_spring !== undefined }, el('summary', { text: 'Clamp line (exact)' }), row('Clamp', clamp, "'y, <y of the clamped line>' or none"),
        row('Clamped part of the line', clampPart, "'lo, hi' [m] along the line; empty = the whole edge"),
        row('Root fixture rotational stiffness', el('div.unit-field', {}, clampSpring, el('span.unit.long', { text: 'N m/rad per m' })), 'empty = rigid clamp')),
      derivedBox(pf, true),
      // A05: two states, each said once -- no separate surface: "the plate is the aero surface" + a button to make
      // one; a separate surface: the "follows the plate" tick and the copy buttons (an unticked box above "the
      // plate planform is the aero surface" contradicted itself)
      aeroJob && S.m.surfaces[0] ? el('label.chk', { style: { margin: '4px 0' } }, link, `Aero surface ${S.m.surfaces[0].name || 'surface1'} follows the plate planform`) : '',
      aeroJob ? el('div.row.gap.wrap', {},
        S.m.surfaces[0] ? el('button.btn.small', { onclick: () => { Object.assign(S.m.surfaces[0], pick(getPlate(S.m))); modelChanged(); } }, `Copy plate to ${S.m.surfaces[0].name || 'surface1'}`) : null,
        S.m.surfaces[0] ? el('button.btn.small', { onclick: () => { setPlate(S.m, S.m.surfaces[0]); modelChanged({ form: true }); } }, `Copy ${S.m.surfaces[0].name || 'surface1'} to plate`) : null,
        !S.m.surfaces.length ? el('button.btn.small', { onclick: () => {
          S.m.surfaces.push({ name: 'wing', ...pick(getPlate(S.m)), nchord: Math.round(num(S.m.values.nchord, 8)), nspan: Math.round(num(S.m.values.nspan, 12)) });
          S.linkPlate = true; select({ kind: 'surface', i: 0 }); modelChanged();
        } }, 'Make a separate aero surface from the plate') : null) : '',
      aeroJob && !S.m.surfaces.length ? hint('The plate planform is the aero surface', 'Without a separate aero surface the plate planform is also the aero panel surface (panel counts on the panels step).') : '');
    return;
  }
  if (sel.kind === 'ghost') {
    const g = editor.ghosts();
    p.append(el('h4', { text: `Preset planform: ${editor.structure()}` }),
      hint('Preset surfaces, read-only', 'This structure brings its own aerodynamic surface(s). Press "Convert to editable surfaces" to change the planform (the structure stays as it is).'),
      el('table.kv', {}, g.map((s) => el('tr', {}, el('td', { text: s.name }), el('td.num', { text: `c ${fmt(s.rc, 4)} → ${fmt(s.tc, 4)}, span ${fmt(pfDerived(s).span, 4)}, ${s.nchord}×${s.nspan}` })))),
      el('div.row.gap', {}, el('button.btn.primary.small', { onclick: convertGhosts }, 'Convert to editable surfaces')),
      ...[surfacesTable()].filter(Boolean));
  }
  if (sel.kind === 'generated') {
    p.append(generatedCard());
  }
}

/** CAERO cards that aero_deck reads with one kind of aerodynamic method (nastran_aero.PANEL_METHOD): what they are
 *  called, the method the button chooses, and the other methods that can use the same cards. */
const CARD_METHOD = {
  CAERO4: { what: 'strips', kind: 'strip-theory', method: 'strip', label: 'strip theory', also: [],
    text: 'two-dimensional Theodorsen forces on each strip' },
  CAERO5: { what: 'strips', kind: 'piston-theory', method: 'piston', label: 'piston theory', also: [],
    text: 'high supersonic Mach numbers; the section thickness and mean incidence come from the PAERO5 card' },
  CAERO3: { what: 'panels', kind: 'supersonic', method: 'machbox', label: 'Mach box', also: ['zona7', 'sonic'],
    text: 'Mach numbers above 1; ZONA7 panels can use the same cards' },
};

/** A Nastran bulk deck may hold its own aero panels (CAERO1 + SPLINE + AESURF: HA144A, HA146A ...). They are read
 *  through aero_deck, which sits with the run conditions; offered here, where the panels are looked at first. */
function deckAeroCard() {
  if (String(S.m.values.structure || '').toLowerCase() !== 'nastran' || !routeHas('aero_deck')) return null;
  // the deck is the structure file itself, or (modes from an .f06) the bulk / run deck given with it as bulk_file
  const bulk = String(S.m.values.bulk_file || '');
  const sfile = nastranDeck() ? String(S.m.values.structure_file || '')
    : /\.f06$/i.test(String(S.m.values.structure_file || '').trim()) && /\.(bdf|dat|nas)$/i.test(bulk.trim()) ? bulk : '';
  const used = String(S.m.values.aero_deck || '').trim();
  if (used && used !== sfile) return otherDeckCard(used);
  if (!sfile) return deckPickCard();
  const base = sfile.replace(/\\/g, '/').replace(/^.*\//, '');
  // the preview read the deck's aero cards (start_studio._deck_aero): say what it holds instead of asking
  const failed = !S.pv && S.pvError && S.pvFailDeck !== undefined;   // a failed build (e.g. CAERO4 without strip theory)
  const known = (S.pv && pvFresh(false) && 'deck_aero' in S.pv) || failed;
  const da = known ? (failed ? S.pvFailDeck : S.pv.deck_aero) : null;
  // only CAERO4, CAERO5 or CAERO3 panels: aero_deck reads them with the aerodynamic method that can use them
  const card = da && da.method && routeHas('aero_method') ? (da.unread || [])[0] : '';
  const cm = CARD_METHOD[card] || null;
  const count = cm ? Number((da.cards || {})[card]) || 0 : 0;
  const method = String(S.m.values.aero_method || '').toLowerCase();
  const methodOk = cm && (method === cm.method || cm.also.includes(method) || !failed);
  const useCard = () => { S.m.values.aero_deck = sfile; if (!cm.also.includes(method)) S.m.values.aero_method = cm.method; deckChanged(); };
  if (String(S.m.values.aero_deck || '') === sfile) {
    if (cm && !methodOk) {
      return el('div.card.inherit', {}, el('b', { text: `The aero panels of ${base} are ${card} ${cm.what}` }),
        el('div', { text: `${base} has ${count} ${card} ${cm.kind} panel${count > 1 ? 's' : ''} and no CAERO1: the deck's aero model is read with Aero method “${cm.label}” (${cm.text}).` }),
        el('div.row.gap', {}, el('button.btn.primary.small', { type: 'button', onclick: useCard }, `Use ${cm.label}`)));
    }
    return el('div.card.inherit', {}, el('b', { text: cm ? `Aero ${cm.what} from the ${card} cards of ${base}` : `Aero panels from the CAERO cards of ${base}` }),
      el('div', { text: cm ? `The ${cm.what} (${card} / ${card.replace('C', 'P')}) and splines come from the deck itself (aero_deck). Nothing has to be drawn here: press Next.`
        : 'The panels, control surfaces (AESURF) and splines come from the deck itself (aero_deck). Nothing has to be drawn here: press Next.' }));
  }
  // no CAERO card in the deck: the aero model may stand in a deck of its own (DC-3: structure .bdf + aero .bdf)
  if (known && !da) return el('div.card.inherit', {}, el('b', { text: 'Is there an aero deck?' }),
    el('div', { text: `${base} has no aero panels. A Nastran aero deck or a ZAERO input file can give the panels, bodies, controls and splines; without one the planform is generated from the nodes.` }),
    el('div.row.gap', {}, deckPickButton('Choose the deck…')));
  const listed = da ? Object.entries(da.cards || {}).filter(([c]) => /^(CAERO|SPLINE|AESURF)/.test(c)).map(([c, n]) => `${n} ${c}`).join(', ') : '';
  if (cm) {
    return el('div.card.inherit', {}, el('b', { text: `The deck has ${cm.kind} aero panels` }),
      el('div', { text: `${base} holds ${listed}. ${card} ${cm.what} are read with Aero method “${cm.label}” (${cm.text}). Use them instead of a planform generated from the nodes.` }),
      el('div.row.gap', {}, el('button.btn.primary.small', { type: 'button', onclick: useCard }, `Use the ${card} ${cm.what} of ${base}`)));
  }
  if (da && !da.panels) {
    return el('div.card.inherit', {}, el('b', { text: `The deck's own aero panels cannot be used` }),
      el('div', { text: `${base} has ${(da.unread || []).join(', ')} panels (${listed}); a deck's aero model is read from CAERO1 / CAERO2 cards, or from one kind of CAERO3, CAERO4 or CAERO5 cards. Draw the lifting surface here instead (+ Surface or Sketch wing).` }));
  }
  return el('div.card.inherit', {}, el('b', { text: da ? 'The deck has its own aero panels' : 'Does the deck have its own aero panels?' }),
    el('div', { text: da ? `${base} holds ${listed}. Use them instead of a planform generated from the nodes.`
      : `If ${base} holds CAERO1 panels (with SPLINE and AESURF cards), use them instead of a planform generated from the nodes.` }),
    el('div.row.gap', {}, el('button.btn.primary.small', { type: 'button', onclick: () => {
      S.m.values.aero_deck = sfile;
      deckChanged();
    } }, `Use the CAERO panels of ${base}`), deckPickButton('Use another deck…')));
}

/** The aero model comes from a deck of its own (a ZAERO input file, or a Nastran aero deck beside an .f06). */
function otherDeckCard(file) {
  const base = file.replace(/\\/g, '/').replace(/^.*\//, '');
  const dk = S.pv && pvFresh(false) && S.pv.aero && S.pv.aero.deck;
  const cards = dk && dk.zaero ? 'CAERO7' : 'CAERO';
  return el('div.card.inherit', {}, el('b', { text: `Aero panels from ${base}` }),
    el('div', { text: dk ? `The panels${dk.bodies ? ', bodies' : ''}, control surfaces and splines come from the ${dk.zaero ? 'ZAERO' : 'Nastran'} deck (${cards} cards). Nothing has to be drawn here: press Next.`
      : 'The panels, control surfaces and splines come from this deck. Nothing has to be drawn here.' }),
    el('div.row.gap', {}, deckPickButton('Use another deck…'),
      el('button.btn.small', { type: 'button', onclick: () => { delete S.m.values.aero_deck; deckChanged(); } }, 'Do not use the deck')));
}
/** aero_deck chosen or dropped on Aero geometry: the planform of the earlier model (e.g. generated from the nodes)
 *  is not drawn or counted while the new one is read (45: 287 generated panels shown for the deck's 225). */
function deckChanged() {
  editor.setGenerated([]);
  modelChanged({ form: true });
  ensurePreview({ strict: true, force: true }).catch(() => {});
}
/** The generated planform is of an earlier model: other structure keys or another aero deck than now. */
function genStale() {
  if (!editor.generated.length || !S.pvKeys) return false;
  const k = pvKeys();
  return S.pvKeys.loose !== k.loose || S.pvKeys.deck !== k.deck;
}
function deckPickButton(label) {
  const picker = el('input', { type: 'file', hidden: true, accept: '.inp,.bdf,.dat,.nas,.blk,.bulk' });
  const btn = el('button.btn.small', { type: 'button', text: label, onclick: () => picker.click() });
  picker.addEventListener('change', async () => {
    const f = picker.files[0]; picker.value = '';
    if (!f) return;
    try {
      const r = await api.upload(f);
      S.m.values.aero_deck = r.path;
      deckChanged();
    } catch (e) { toast(`${f.name}: ${e.message || e}`, true); }
  });
  return el('span', {}, btn, picker);
}
/** Modes from an .f06: the aero model may stand in a deck of its own. */
function deckPickCard() {
  if (!String(S.m.values.structure_file || '').trim()) return null;
  return el('div.card.inherit', {}, el('b', { text: 'Is there an aero deck?' }),
    el('div', { text: 'A ZAERO input file or a Nastran aero deck can give the panels, bodies, controls and splines.' }),
    el('div.row.gap', {}, deckPickButton('Choose the deck…')));
}

/** Planform the builder generates from the structural nodes (no surfaceN): read-only until converted. */
function generatedCard() {
  const g = editor.generated;
  const deck = deckAeroCard();
  if (deck && String(S.m.values.aero_deck || '')) {          // the "generated" surfaces are the deck's CAERO panels
    return el('div', {}, deck, g.length ? el('table.kv', {}, g.map((s) => el('tr', {}, el('td', { text: s.name }),
      el('td.num', { text: `root LE (${s.rle.map((v) => fmt(v, 4)).join(', ')}) c ${fmt(s.rc, 4)} · tip LE (${s.tle.map((v) => fmt(v, 4)).join(', ')}) c ${fmt(s.tc, 4)} · ${s.nchord}×${s.nspan}` })))) : null);
  }
  return el('div', {}, deck || '', el('div.card.inherit', {},
    el('b', { text: legacyDeck() ? 'Aero panels of the legacy deck' : 'Aero planform generated from the structure' }),
    el('div', { text: legacyDeck() ? 'The deck brings its own panels; the run uses them as they are. Convert them only to change the shape or to add controls.'
      : 'The run builds the panels from the structure (drawn faint underneath); check that they match.' }),
    legacyDeck() ? null : el('details.field-hint', {}, el('summary', { text: 'more' }), el('div', { text: 'Wing and tail parts become trapezoids, a fuselage a flat body plate, and a small part hinged aft on a bigger one its control surface. Press "Convert to editable surfaces" to change the shape, add surfaces or put controls on it.' })),
    legacyDeck() ? null : el('div.cfgkey.small.dim', { text: 'Details: no surfaceN keys. A shell mesh is split into its connected skins; otherwise, per spanwise station the leading edge is the most forward node and the trailing edge the most aft one.' }),
    g.length ? el('table.kv', {}, g.map((s) => el('tr', {}, el('td', { text: s.kind ? `${s.name} (${s.kind})` : s.name }),
      el('td.num', { text: `root LE (${s.rle.map((v) => fmt(v, 4)).join(', ')}) c ${fmt(s.rc, 4)} · tip LE (${s.tle.map((v) => fmt(v, 4)).join(', ')}) c ${fmt(s.tc, 4)} · ${s.nchord}×${s.nspan}`
        + (s.controls && s.controls.length ? ' · ' + s.controls.map((c) => `${c.name} hinge ${fmt(c.hinge, 3)} η ${fmt(c.eta0, 2)}–${fmt(c.eta1, 2)}`).join(', ') : '') })))) : null,
    el('div.row.gap', {}, el('button.btn.primary.small', { type: 'button', onclick: generateFromStructure }, keysShown() ? 'Convert to editable surfaces (surfaceN)' : 'Convert to editable surfaces'))));
}

/** Empty aero drawing: type a few numbers instead of sketching. */
function quickWingCard() {
  const s = { rle: [0, 0, 0], rc: 0.5, tle: [0.32, 1.2, 0], tc: 0.3 };
  return el('div.quick', {}, el('h4', { text: 'Quick start: create a wing from coordinates' }),
    coordCard(s, () => {}),
    el('div.row.gap', {}, el('button.btn.primary.small', { onclick: () => {
      if (!(s.rc > 0 && s.tc > 0) || Math.abs(s.tle[1] - s.rle[1]) < 1e-9) { toast('chords must be positive and the tip must lie at another y than the root', true); return; }
      // spanwise count that keeps the panel width / chord within the Aero panels check's limit of 3 (8 x 10 on the
      // default 1.2 m wing gave a warning straight away)
      const nspan = Math.min(60, Math.max(10, Math.ceil(Math.abs(s.tle[1] - s.rle[1]) * 8 / (3 * Math.min(s.rc, s.tc)))));
      addSurface({ name: '', rle: [...s.rle], rc: s.rc, tle: [...s.tle], tc: s.tc, nchord: 8, nspan });
      editor.fit();
    } }, 'Create wing'), el('span.dim.small', { text: 'or sketch it with the Sketch wing tool' })));
}

function renderOverview(p) {
  const aero = editor.aeroSurfaces();
  let area = 0, boxes = 0;
  for (const s of aero) { const d = pfDerived(s); area += d.area; boxes += d.boxes; }
  const stale = genStale();
  if (S.stage === 'aero' && autoPlanform() && deckInUse() && (!editor.generated.length || stale)) {
    // the deck's panels are being read: no planform from the nodes offered or counted meanwhile
    const deck = deckAeroCard();
    if (deck) p.append(deck);
    if (S.pvLoading) p.append(el('div.help.small.dim', { text: 'Reading the panels of the deck…' }));
  } else if (S.stage === 'aero' && autoPlanform() && !editor.generated.length) {
    const deck = deckAeroCard();
    if (deck) p.append(deck);
    p.append(el('div.card.inherit', {},
      el('b', { text: 'Aero panels from the structure' }),
      el('div', { text: S.pvLoading ? 'Reading the structure…' : 'With no lifting surfaces of its own, the run generates the aero planform from the structural nodes. Generate it here to see and edit it, or draw your own wing below.' }),
      el('button.btn.primary.small', { type: 'button', onclick: generateFromStructure }, 'Generate aero panels from structure')));
    p.append(quickWingCard());
  } else if (S.stage === 'aero' && autoPlanform() && editor.generated.length) {
    p.append(generatedCard());
  } else if (S.stage === 'aero' && !aero.length && !isPlant()) p.append(quickWingCard());
  else if (S.stage === 'aero' && !S.m.surfaces.length && aero.length) {
    p.append(el('div.card.inherit', {},
      el('b', { text: 'The aero surface already comes from the structure.' }),
      el('div', { text: 'Nothing has to be drawn here: press Next. To change the shape, add extra surfaces or put controls on it, press "Convert to editable surfaces" first.' }),
      el('button.btn.small', { type: 'button', onclick: () => addSurface() }, 'Convert to editable surfaces')));
  }
  // a planform the run generates from the structure is not "0 surfaces" before it is shown (one count everywhere)
  // bodies are not surfaces or boxes: count them, and leave the zero area out when there is nothing else
  const nBodies = builtBodies()?.names.length || bodyKeys().length, bodiesOnly = !!nBodies && !S.m.surfaces.length;
  const later = (!aero.length || stale) && autoPlanform() && !bodiesOnly;
  const laterWord = deckInUse() ? 'read from the deck' : 'from the structure';
  p.append(el('h4', { text: S.m.values.title || 'Model' }),
    // in words, not as config lines ("structure goland")
    el('div.derived', {}, 'Structure', el('b.txt', { text: STRUCT_TEXT[editor.structure()] || editor.structure() || (structureFree() ? 'none (rigid aero)' : '–') }),
      'Aero surfaces', el(later ? 'b.txt' : 'b', { text: later ? laterWord : String(aero.length) }), 'Controls', el('b', { text: deckControlsUnread() ? '…' : String(caseControlNames().length) }),
      'Load stations', el('b', { text: String(S.m.stations.length) }), 'Aero panels', el(later ? 'b.txt' : 'b', { text: later ? (deckInUse() ? 'counted when the deck is read' : 'counted on Aero geometry') : String(boxes) }),
      ...(nBodies ? ['Bodies', el('b', { text: String(nBodies) })] : []),
      // P9: the area of the panels in their own planes (a fin counts too), not the projected planform
      ...(bodiesOnly ? [] : [el('span', { text: 'Surface area', title: 'Area of the aero panels in their own planes (with dihedral). The projected planform of a wing with dihedral Γ is this × cos Γ.' }),
        el('b', { text: later ? '–' : `${fmt(area, 4)} m²` })])));
  if (S.stage === 'aero' && !isPlant()) { const t = planformTable(); if (t) p.append(t); }
  // drawing help only where something can be drawn (aero step, or a plate structure); not for an example or a file
  if (S.stage === 'aero' || String(editor.structure() || '').toLowerCase() === 'plate') p.append(
    el('div.hint-row', {}, el('div.help.one', { text: 'Click an item to edit it' }), el('details.qmark', {}, el('summary', { text: '?', title: 'Keys and sketching' }), el('div.help.bubble', { html: 'Click an item on the canvas to edit it. Click a dimension label (span, chord, sweep) to type an exact value.<br><b>Sketch</b>: drag from the root leading edge to the tip trailing edge.<br>Keys: <span class="mono">V</span> select, <span class="mono">S</span> sketch, <span class="mono">C</span> control, <span class="mono">M</span> station, <span class="mono">F</span> fit, <span class="mono">Del</span> delete, <span class="mono">Esc</span> cancel.' }))));
}

// ---------------------------------------------------------------- add / delete
function uniqueName(base, list) {
  const names = new Set(list.map((x) => x.name));
  if (!names.has(base)) return base;
  for (let i = 2; ; i++) if (!names.has(`${base}${i}`)) return `${base}${i}`;
}
function addSurface(s) {
  if (!s && !S.m.surfaces.length && editor.ghosts().length) convertGhosts(true);   // the preset keeps its surfaces and controls; the new one is added to them
  const n = S.m.surfaces.length;
  if (!s) {
    const last = S.m.surfaces[n - 1];
    const inherited = !last && editor.aeroSurfaces()[0];   // plate planform or preset: becomes the first editable surface
    // U84: a new surface is its own: a unique name, flat (no twist, camber or incidence of the last one), no controls,
    // aft of every surface and smaller (a tail to be shaped); "Duplicate" is the command that copies one
    let xEnd = -Infinity;
    for (const x of S.m.surfaces) xEnd = Math.max(xEnd, x.rle[0] + x.rc, x.tle[0] + x.tc);
    const span = last ? last.tle[1] - last.rle[1] : 0;
    s = inherited ? { ...JSON.parse(JSON.stringify(inherited)), name: 'wing', implicit: undefined }
      : last ? { rle: [xEnd + 1.5 * last.rc, last.rle[1], last.rle[2]], rc: 0.6 * last.rc,
        tle: [xEnd + 1.5 * last.rc + 0.1 * last.rc, last.rle[1] + 0.4 * span, last.rle[2]], tc: 0.4 * last.rc,
        nchord: last.nchord, nspan: Math.max(4, Math.round(0.5 * (last.nspan || 8))) }
      : { rle: [0, 0, 0], rc: 1, tle: [0.3, 3, 0], tc: 0.6, nchord: 8, nspan: 10 };
  }
  s.name = s.name || uniqueName(n ? 'surf' : 'wing', S.m.surfaces);
  S.m.surfaces.push(s);
  select({ kind: 'surface', i: S.m.surfaces.length - 1 });
  modelChanged();
  editor.fit(); if (g3 && S.view3d) g3.fit();
}
function duplicateSurface(i) {
  const s = JSON.parse(JSON.stringify(S.m.surfaces[i]));
  const from = s.name;
  s.name = uniqueName(s.name, S.m.surfaces);
  s.rle[0] += s.rc * 1.5; s.tle[0] += s.rc * 1.5;
  // a copy has the same twist / camber / incidence as its source, under its own name (controls stay on the source)
  for (const [kind, j] of Object.entries(jigOf(S.m.values, from))) setJig(S.m, kind, s.name, j.fields);
  addSurface(s);
  toast(`“${s.name}” is a copy of “${from}” with its twist and camber; controls stay on “${from}”.`);
}
/** A renamed control keeps what belongs to it: every setting that names controls (/api/models refers_to) and the
 *  control links name the new one. */
function renameControlRefs(from, to) {
  const keys = new Set();
  for (const r of Object.values(S.models?.routes || {})) for (const g of r.groups) for (const k of g.keys) {
    if (k.refers_to === 'controls' || (k.columns || []).some((c) => c.refers_to === 'controls')) keys.add(k.key);
  }
  const esc = from.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  // "elevator" in a list, control=elevator of a row, elevator.hinge of a load label
  const rx = new RegExp(`(^|[,;:\\s]|\\bcontrol\\s*=\\s*)${esc}(?=$|[,;\\s]|\\.hinge\\b)`, 'g');
  for (const k of ['trim_free', 'trim_fixed', 'trim_weights', 'trim_constraints', 'trim_load_weights', 'study_key', 'study_key2']) keys.add(k);
  for (const key of Object.keys(S.m.values)) {
    if (!keys.has(key) && !/^(control_link|control_schedule|nonlinear|aero_derivative)\d+$/.test(key)) continue;
    const v = String(S.m.values[key] ?? '');
    const nv = v.replace(rx, `$1${to}`);
    if (nv !== v) S.m.values[key] = nv;
  }
  renameSignals(S.m.values, 'control', from, to);     // actuator, commands, loads on it, <name>_cmd of the control law
}
/** A renamed load station: the load labels that name it (root.Mx) follow. */
function renameStationRefs(from, to) {
  const rx = new RegExp(`(^|[,;:\\s])${from.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}(?=\\.[FM][xyz]\\b)`, 'gi');
  for (const key of ['trim_constraints', 'trim_load_weights', 'matched_loads', 'study_key', 'study_key2']) {
    if (S.m.values[key]) S.m.values[key] = String(S.m.values[key]).replace(rx, `$1${to}`);
  }
}
/** Plate / preset planform -> first explicit surface, so a control (or anything else) can refer to it. */
function materializeSurface() {
  if (S.m.surfaces.length) return null;
  if (editor.ghosts().length) { convertGhosts(true); return S.m.surfaces[0].name; }   // under their own names: controls and stations refer to them
  const g = editor.aeroSurfaces()[0];
  if (!g) return null;
  const s = JSON.parse(JSON.stringify(g)); delete s.implicit; s.name = 'wing';
  S.m.surfaces.push(s);
  toast('The aero surface of the structure is now an editable surface "wing"');
  return s.name;
}
/** Span range of a new control on a surface: the default 0.5 to 0.9, or the widest range no other control uses. */
function freeSpan(surface) {
  const used = S.m.controls.filter((c) => c.surface === surface).map((c) => [Number(c.eta0), Number(c.eta1)]).sort((a, b) => a[0] - b[0]);
  if (!used.some(([a, b]) => a < 0.9 && b > 0.5)) return [0.5, 0.9];
  let best = [0, 0], at = 0.05;
  for (const [a, b] of [...used, [0.95, 1]]) { if (a - at > best[1] - best[0]) best = [at, a]; at = Math.max(at, b); }
  return best[1] - best[0] >= 0.05 ? best.map((x) => Math.round(x * 1e4) / 1e4) : [0.5, 0.9];
}
function addControl(surfaceName, spec) {
  const made = materializeSurface();
  if (spec) {
    if (made) spec.surface = made;
    S.m.controls.push({ name: uniqueName('flap', S.m.controls), surface: spec.surface, hinge: spec.hinge, eta0: spec.eta0, eta1: spec.eta1 });
    select({ kind: 'control', i: S.m.controls.length - 1 });
    modelChanged();
    return;
  }
  const sf = made || surfaceName || (S.sel && S.sel.kind === 'surface' && S.m.surfaces[S.sel.i] ? S.m.surfaces[S.sel.i].name : S.m.surfaces[0] && S.m.surfaces[0].name);
  if (!sf) { toast('add a surface first (controls need an explicit surfaceN)', true); return; }
  const [eta0, eta1] = freeSpan(sf);
  S.m.controls.push({ name: uniqueName('flap', S.m.controls), surface: sf, hinge: 0.75, eta0, eta1 });
  select({ kind: 'control', i: S.m.controls.length - 1 });
  modelChanged();
}
function addStation(st) {
  const s = st || { p: [0, 0, 0], a: [0, 1, 0] };
  if (!st) {
    const sf = editor.aeroSurfaces()[0];
    if (sf) s.p = [sf.rle[0] + 0.4 * sf.rc, sf.rle[1], sf.rle[2]];
  }
  s.name = s.name || uniqueName('sta', S.m.stations);
  S.m.stations.push(s);
  select({ kind: 'station', i: S.m.stations.length - 1 });
  modelChanged();
}
function deleteSel() {
  const sel = S.sel; if (!sel) return;
  if (sel.kind === 'surface') {
    const s = S.m.surfaces[sel.i];
    S.m.surfaces.splice(sel.i, 1);
    // flaap stops on a row that names no surface: controls, load stations and rows of this surface go with it
    const gone = dropSurfaceRefs(S.m, s.name, S.m.surfaces.map((x) => x.name), S.models?.indexed_refs);
    const WORD = { control: 'control surfaces', station: 'load stations', attach: 'motion setting' };
    if (gone.length) toast(`Deleted with “${s.name}”: ${gone.map((k) => WORD[k] || inSentence(keyLabel(k))).join(', ')}.`);
  } else if (sel.kind === 'control') S.m.controls.splice(sel.i, 1);
  else if (sel.kind === 'station') S.m.stations.splice(sel.i, 1);
  else return;
  select(null);
  modelChanged();
}
function convertGhosts(quiet) {
  const g = editor.ghosts();
  if (!g.length) return;
  for (const s of g) {
    S.m.surfaces.push({ name: s.name, rle: [...s.rle], rc: s.rc, tle: [...s.tle], tc: s.tc, nchord: s.nchord, nspan: s.nspan });
    for (const c of s.controls || []) if (!S.m.controls.some((x) => x.name === c.name)) S.m.controls.push({ name: c.name, surface: s.name, hinge: c.hinge, eta0: c.eta0, eta1: c.eta1 });
  }
  if (quiet !== true) { select({ kind: 'surface', i: 0 }); modelChanged(); }
  toast(g.length === 1 ? 'The preset planform is now an editable surface' : `The ${g.length} preset surfaces are now editable`);
}

// ---------------------------------------------------------------- analysis form
function route() { return S.models && S.models.routes[String(S.m.values.model || '').toLowerCase()]; }

/** Mode actually run: the given one, else the route's first (default) mode. */
function effMode() {
  const r = route();
  const mode = String(S.m.values.mode || '').toLowerCase();
  return mode || (r ? Object.keys(r.modes)[0] : '');
}

/** Task (what is computed) the current model / mode belongs to, and the method entry inside it. */
function currentTask() {
  if (!S.models || !S.models.tasks) return { task: null, method: null };
  const model = String(S.m.values.model || '').toLowerCase(), mode = effMode();
  for (const t of S.models.tasks) for (const m of t.methods) if (m.model === model && m.mode === mode) return { task: t, method: m };
  for (const t of S.models.tasks) for (const m of t.methods) if (m.model === model) return { task: t, method: null };
  return { task: null, method: null };
}

/** Two texts that say the same thing (case, punctuation and spacing aside). */
const sameText = (a, b) => !!a && !!b && String(a).toLowerCase().replace(/[^a-z0-9]+/g, '') === String(b).toLowerCase().replace(/[^a-z0-9]+/g, '');

/** P50: the discrete gust's shape after its method name ("Discrete gust, sine, 2 cycles"); '' for other methods. */
function gustShapeText(vals, model, mode) {
  if (String(model || '').toLowerCase() !== 'gust' || String(mode || 'discrete').toLowerCase() !== 'discrete') return '';
  const s = String(vals?.gust_shape || '1-cos').toLowerCase();
  const w = String((OPTION_WORDS.gust_shape || {})[s] || s);
  const n = s === 'sine' ? Number(vals?.gust_ncycles || 1) : 0;
  return `, ${s === '1-cos' ? w : inSentence(w)}${n ? `, ${n} cycle${n === 1 ? '' : 's'}` : ''}`;
}
const curGustShape = () => gustShapeText(S.m.values, S.m.values.model, effMode());
const gustShapeKey = () => String(S.m.values.gust_shape || '1-cos').toLowerCase();
/** U43: what the chosen discrete-gust shape computes (gust_spec gust_shape), so "sine" is not described as 1-cos. */
const GUST_SHAPE_NOTE = {
  sharp: 'Sharp-edged step of the gust velocity; one run, no gradient sweep',
  ramp: 'Linear rise over the gradient H, then constant; swept over the gradient lengths',
  sine: 'Full sine cycles of wavelength 2H; swept over the gradient lengths',
  table: 'Gust velocity profile from the file; one run',
};

/** "Flutter · PK method"; the name once when the task has one method of the same name ("Frequency response"). */
const taskAndMethod = (task, method) => {
  const t = task.title.replace(/\s*\(.*$/, '');
  return (sameText(t, method.label) ? t : `${t} · ${method.label}`) + curGustShape();
};
/** "Flutter · PK method (...)" style label of the current job. */
function jobLabel(fallback = '–') {
  const { task, method } = currentTask();
  const v = S.m.values;
  // the task without its bracketed list ("Transient loads", as in Computes): no brackets inside a bracketed note
  if (task) return method ? taskAndMethod(task, method) : `${task.title.replace(/\s*\(.*$/, '')}${v.mode ? ' · ' + v.mode : ''}`;
  return v.model ? `${v.model}${v.mode ? ' · ' + v.mode : ''}` : fallback;
}

function syncRouteSelectors() {
  if (!S.models) return;
  const sm = $('#selModel'), sd = $('#selMode');
  const model = String(S.m.values.model || '').toLowerCase();
  const mode = String(S.m.values.mode || '').toLowerCase();
  const { task, method } = currentTask();
  clear(sm);
  if (!task) sm.append(el('option', { value: '', text: model ? `${model} (unknown)` : '(choose)', selected: true }));
  for (const t of S.models.tasks) sm.append(el('option', { value: t.task, text: t.title, selected: task && t.task === task.task }));
  const r = route();
  clear(sd);
  if (task) {
    if (!method) sd.append(el('option', { value: `${model}:${mode}`, text: `${model} / ${mode || '(default)'} (not a listed method)`, selected: true }));
    for (const m of task.methods) {
      const val = `${m.model}:${m.mode}`;
      sd.append(el('option', { value: val, text: m.label, title: `model ${m.model}, mode ${m.mode}`, selected: method === m }));
    }
  }
  renderMethodRows(task, method);
  // A new case shows no structure until one is chosen (not the route's default Goland wing).
  editor.defaults = r ? (structurePending() ? { ...r.defaults, structure: '' } : r.defaults) : {};
  renderJobCards();
}

/** New case with no structure chosen yet, for a job that needs one: the drawing offers the three starts. */
function structurePending() {
  const r = route();
  if (!S.newCase || S.m.values.structure || !r || plantRoute()) return false;
  if (structureFree() && !(r.defaults || {}).structure) return false;   // rigid aero: "No structure" is a valid start
  // a rigid-aero job that already has its lifting surfaces never reads a structure; "Aerodynamics only" was chosen
  if (structureFree() && (S.aeroOnly || (S.m.surfaces && S.m.surfaces.length))) return false;
  return r.groups.some((g) => g.keys.some((k) => k.key === 'structure'));
}

// Keys of the structure-orientation transform are edited by the orientation card, not as plain text rows.
const ORIENT_KEYS = ['struct_mirror', 'struct_rotate', 'struct_translate'];

const EXAMPLES_WITH_CONTROL = ['goland_ctrl', 'demo_aircraft'];
const STRUCT_GROUPS = [
  ['Built-in', ['goland', 'goland_ctrl', 'agard445', 'demo_aircraft']],
  ['Parametric plate', ['plate']],
  ['FE results import', ['nastran', 'ansys', 'openradioss', 'openradioss_eig', 'calculix', 'unv', 'nastran_pch', 'nastran_op2', 'abaqus', 'modal_txt', 'zaero_fre']],
  ['Geometry to FE', ['geometry', 'stl', 'gmsh']],
  ['Legacy', ['legacy']],
];
const FILE_STRUCTS = ['nastran', 'ansys', 'openradioss', 'openradioss_eig', 'calculix', 'legacy', 'unv', 'nastran_pch', 'nastran_op2', 'abaqus', 'modal_txt', 'zaero_fre'];
const GEOM_STRUCTS = ['geometry', 'stl', 'gmsh'];
// structure beam: its section properties (specs._BEAM_REQUIRED have no default; beam_cg defaults to beam_ea)
const BEAM_KEYS = ['beam_span', 'beam_chord', 'beam_ei', 'beam_gj', 'beam_mass', 'beam_inertia', 'beam_ea', 'beam_cg', 'beam_sweep'];
const BEAM_REQ = BEAM_KEYS.slice(0, 7);
const GOLAND_BEAM_EXAMPLE = { beam_span: 6.096, beam_chord: 1.8288, beam_ei: 9.77e6,
  beam_gj: 0.987e6, beam_mass: 35.71, beam_inertia: 8.64, beam_ea: 0.33, beam_cg: 0.43 };
const sourceKind = (type) => type === 'plate' ? 'plate' : type === 'beam' ? 'beam' : FILE_STRUCTS.includes(type) || GEOM_STRUCTS.includes(type) ? 'file' : 'preset';
// What each file format is, for the "File format" picker, and the file extensions its picker accepts.
const STRUCT_TEXT = {
  goland: 'Goland wing', goland_ctrl: 'Goland wing with aileron', agard445: 'AGARD 445.6 wing', demo_aircraft: 'Demo aircraft',
  nastran: 'Nastran (.f06 / .bdf)', ansys: 'ANSYS modal listing', openradioss: 'OpenRadioss deck (.rad)',
  openradioss_eig: 'OpenRadioss /EIG modes (.vtk)', calculix: 'CalculiX .frd', legacy: 'Legacy FLAAP Fortran deck',
  unv: 'Universal file (.unv)', nastran_pch: 'Nastran punch (.pch)', nastran_op2: 'Nastran OP2 (.op2)', abaqus: 'Abaqus .dat',
  modal_txt: 'FLAAP modal text (.txt)', zaero_fre: 'ZAERO modes, free format (.fre)', geometry: 'STEP / IGES geometry (meshed here)', stl: 'STL surface (meshed here)', gmsh: 'Gmsh mesh / geometry',
  section: 'Built-in typical section (plunge, pitch, flap)', goland_flap: 'Built-in Goland wing with a flap',
  plate: 'Flat plate (drawn planform)', beam: 'Beam (elastic axis and CG line)',
};
setStructWords(STRUCT_TEXT);
const STRUCT_ACCEPT = {
  nastran: '.f06,.bdf,.dat,.nas', ansys: '.txt,.out,.rst,.cdb,.dat,.inp', openradioss: '.rad', openradioss_eig: '.vtk,.rad',
  calculix: '.frd,.dat,.inp', legacy: '.txt', unv: '.unv,.uff,.uf', nastran_pch: '.pch,.punch', nastran_op2: '.op2',
  abaqus: '.dat', modal_txt: '.txt', zaero_fre: '.fre', geometry: '.step,.stp,.iges,.igs', stl: '.stl', gmsh: '.msh,.geo',
};
const fileAccept = () => STRUCT_ACCEPT[editor.structure()] || MODEL_EXT.join(',');
const sourceChoices = new Map();
const sourceFiles = new Map();
const sourceBulks = new Map();   // the companion file (bulk data / .cdb / starter deck) belongs to its format's model file (U73)
// what the companion file is for each format (bulk_file is "Bulk data file (GRID cards)" only for Nastran)
const BULK_LABEL = { ansys: 'Node file (.cdb)', calculix: 'Mesh file (.dat / .inp)', openradioss: 'Starter deck (.rad)',
  openradioss_eig: 'Starter deck (.rad)', abaqus: 'Input deck (.inp)' };
const bulkLabel = (st) => BULK_LABEL[st] || keyLabel('bulk_file');
let uploadRequest = 0;

/** The keys worth showing up front for the chosen structure source (the rest go under Advanced). */
function structureKeys() {
  // rigid aerodynamics take only the planform of the structure: no modes, no structural solver settings
  if (structureFree()) return structureKeys0().filter((k) => !['nmodes', 'damping', 'nelem', 'subcase'].includes(k));
  // free-flying jobs (trim static, maneuver checked) on an imported free-free model: the rigid-body set-up up front
  const st = editor.structure(), r = route();
  const ess = (r && r.essential && r.essential[effMode()]) || [];
  const imported = FILE_STRUCTS.includes(st) || GEOM_STRUCTS.includes(st);
  const rigid = imported && ess.includes('rigid_body_axes') ? ['rigid_body_axes', ...(st === 'nastran' ? ['rigid_modes'] : [])] : [];
  return [...structureKeys0(), ...rigid];
}
function structureKeys0() {
  const st = editor.structure();
  const custom = String(S.m.values.material || '').toLowerCase() === 'custom';
  const mat = custom ? ['young', 'poisson', 'material_density'] : [];
  if (st === 'plate') return ['nmodes', 'damping'];   // material, E, nu and rho are on the plate card
  if (GEOM_STRUCTS.includes(st)) return ['structure_file', 'fe_type', 'mesh_size', 'thickness', 'material', ...mat, 'clamp_group', 'nmodes', 'damping'];
  if (st === 'nastran') {
    // a bulk deck is solved here (no .f06 subcases, no second GRID file); an .f06 is read
    const v = S.m.values, deck = nastranDeck();
    return ['structure_file', ...(!deck || v.bulk_file ? ['bulk_file'] : []), 'nmodes', 'damping', 'length_scale', 'mass_scale', ...((!deck || v.subcase) && !staticSolve() ? ['subcase'] : [])];
  }
  if (FILE_STRUCTS.includes(st)) return ['structure_file', 'nmodes', 'damping', 'length_scale', 'mass_scale'];
  if (st === 'goland' || st === 'goland_ctrl' || st === 'beam' || !st) return ['nmodes', 'damping', 'nelem'];
  return ['nmodes', 'damping'];
}

/** structure nastran given a bulk / run deck (.bdf / .dat / .nas) instead of an .f06: FLAAP solves its modes. */
function nastranDeck() { return /\.(bdf|dat|nas)$/i.test(String(S.m.values.structure_file || '').trim()); }
/** model modal, mode static: the deck is solved under its own loads; its SUBCASE (LOAD and SPC) is picked on Options. */
function staticSolve() { return String(S.m.values.model || '').toLowerCase() === 'modal' && effMode() === 'static'; }
/** The SUBCASE row of the static solution: a list of the deck's SUBCASEs (preview) with their LOAD and SPC sets. */
function staticSubcaseOpts() {
  const subs = (pvFresh(false) && S.pv && S.pv.structure && S.pv.structure.deck_subcases) || [];
  const words = (x) => `SUBCASE ${x.id}: LOAD ${x.load ?? 'none'}, SPC ${x.spc ?? 'none'}${x.label ? ` · ${x.label}` : ''}`;
  const base = { label: 'Load case (SUBCASE)', short: 'The deck SUBCASE whose LOAD and SPC sets are solved',
    help: 'The SUBCASE of the deck\'s case control whose LOAD set is applied with its SPC (and MPC) set. Empty: the first SUBCASE. Load set below replaces its LOAD.' };
  if (!subs.length) return { ...base, placeholder: 'first SUBCASE of the deck' };
  const cur = String(S.m.values.subcase ?? '').trim();
  const ctrl = el('select', { name: 'subcase' }, el('option', { value: '', text: `(first: ${words(subs[0])})` }),
    subs.map((x) => el('option', { value: String(x.id), text: words(x), selected: cur === String(x.id) })));
  if (cur && !subs.some((x) => String(x.id) === cur)) ctrl.append(el('option', { value: cur, text: `SUBCASE ${cur} (not in the deck)`, selected: true }));
  return { ...base, ctrl };
}

// Structures whose builder supplies a literature bref (else the run uses MAC/2 of the aero surfaces).
const BREF_PRESETS = ['goland', 'goland_ctrl', 'agard445', 'demo_aircraft'];

/** Help texts that depend on the model (preview numbers), for keys people asked about. */
function keyExtras() {
  const st = editor.structure();
  const pv = pvFresh(false) ? S.pv : null;
  const nAvail = pv && pv.structure ? pv.structure.n_modes_available : null;
  const nUsed = pv && pv.structure ? pv.structure.n_modes : null;
  const nRigid = pv && pv.structure ? pv.structure.n_rigid_skipped : null;
  const rigidTxt = nRigid ? ` (${nRigid} rigid-body modes in the file are skipped; tick “${keyLabel('rigid_modes')}” to keep them)` : '';
  const fileModes = FILE_STRUCTS.includes(st) && st !== 'openradioss';
  const rt = route();   // free-flying job (trim static, maneuver checked) on an imported model: rigid set-up is automatic
  const flyJob = FILE_STRUCTS.includes(st) && st !== 'openradioss'
    && (((rt && rt.essential && rt.essential[effMode()]) || []).includes('rigid_body_axes'));
  // Nastran: say whether FLAAP reads the modes (.f06) or solves them (bulk deck), the one format list holds both
  const nasWhat = st !== 'nastran' ? '' : nastranDeck() ? (staticSolve() ? 'Bulk deck: FLAAP builds the FE model from its cards and solves it under the deck\'s own loads (the SUBCASE is chosen on Options).' : 'Bulk deck: FLAAP builds the FE model from its cards and solves its modes.')
    : /\.f06$/i.test(S.m.values.structure_file || '') ? '.f06 of a SOL 103 run: FLAAP reads its modes.' : '';
  // the global camber line next to the per-surface ones (airfoilN, set on Aero geometry): say which surfaces it reaches
  const surfs = S.m.surfaces || [];
  const ownAf = surfs.map((s) => [s.name, jigOf(S.m.values, s.name).airfoil]).filter(([, a]) => a && a.fields.length);
  const restAf = surfs.filter((s) => !ownAf.some(([n]) => n === s.name) && Math.abs(pfDerived(s).dihedral) < 60).map((s) => s.name);
  const afOwn = ownAf.map(([n, a]) => `${n} ${a.fields.join(' to ')}`).join(', ');
  const ex = {
    airfoil: !ownAf.length ? {} : {
      placeholder: restAf.length ? 'flat plate' : 'not used',
      below: () => el('div.help.one.choice-desc', { text: restAf.length ? `Applies to ${restAf.join(', ')}; ${ownAf.map(([n]) => n).join(', ')} keep their own (Aero geometry).`
        : `Not used: ${ownAf.map(([n]) => n).join(', ')} ${ownAf.length > 1 ? 'have their' : 'has its'} own (Aero geometry).` }),
      short: restAf.length ? `Applies to ${restAf.join(', ')}; ${ownAf.map(([n]) => n).join(', ')} keep their own (Aero geometry).`
        : `Not used: ${ownAf.map(([n]) => n).join(', ')} ${ownAf.length > 1 ? 'have their' : 'has its'} own (Aero geometry).`,
      help: `A surface with its own camber line (Aero geometry, surface inspector) keeps it: ${afOwn}. `
        + `This setting is the camber line of the other lifting surfaces${restAf.length ? ` (${restAf.join(', ')})` : ' (here: none)'}; fins (dihedral 60° or more) stay flat.`,
    },
    // a half model mirrored symmetrically deflects an aileron on both sides the same way (A43): say so at the field
    deflections: (() => {
      const box = el('div.help.warn.sym-defl');
      const upd = () => {
        const sym = effSym();
        const f = String(S.m.values.deflections || '').split(/[\s,;]+/).filter(Boolean);
        const roll = [];
        for (let i = 0; i + 1 < f.length; i += 2) if (/ail|roll|elevon|flaperon/i.test(f[i]) && Number(f[i + 1])) roll.push(f[i]);
        box.textContent = sym === 'symmetric' && roll.length
          ? `Symmetric model: the mirrored half deflects ${roll.join(', ')} the same way, so ${roll.length > 1 ? 'they act' : 'it acts'} as a flap. `
            + 'For a roll input set Symmetry to antisymmetric on Aero geometry (that run gives the roll part only, without the angle of attack).'
          : '';
        box.hidden = !box.textContent;
      };
      upd();
      return { below: () => box, after: upd };
    })(),
    structure_file: st === 'legacy' ? {
      label: 'Deck folder', placeholder: 'folder with LEE_input.txt', below: () => fileDrop(),
      short: 'The folder that holds LEE_input.txt, M_K.txt and MODESHAPE_input.txt',
      help: 'The folder of a legacy FLAAP Fortran deck: LEE_input.txt, M_K.txt and MODESHAPE_input.txt (atmosphere_input.txt if present). Drop the files together, or type the folder; a relative folder is taken from the case folder.',
    } : { below: () => (nasWhat ? el('div.filedrop', {}, el('div.small.nas-what', { text: nasWhat }), fileDrop()) : fileDrop()), short: nasWhat || 'Drop a file here or browse', help: 'Drop the file here or browse. Companion files (.dat next to .frd, INCLUDE files, the .bdf of an .f06) can be dropped together.' },
    bulk_file: st === 'nastran' ? {
      below: () => fileDrop('bulk_file'), short: 'Only if the .f06 has no bulk data echo',
      placeholder: 'the .f06 bulk data echo, else <same name>.bdf / .dat',
      help: 'GRID coordinates. Only needed when the .f06 was run with ECHO = NONE: the .bdf / .dat of the model, '
        + 'or an .f06 of the same FE model that has the sorted bulk data echo.',
    } : BULK_LABEL[st] ? { label: BULK_LABEL[st] } : {},
    spc_set: { placeholder: 'as in the case control' },
    subcase: { placeholder: 'first', short: 'Only for an .f06 with several subcases', help: 'Only for an .f06 with several SOL 103 subcases: the SUBCASE id to read.' },
    rigid_body_axes: !flyJob ? {} : {
      placeholder: 'plunge, pitch (automatic)', short: 'Empty = plunge, pitch',
      help: 'Body motions taken from the rigid-body modes of the free-free model. Empty = plunge, pitch'
        + (st === 'nastran' ? ' (and the rigid-body modes are kept)' : '')
        + '; add roll, lateral, yaw if needed, and surge for the balance of thrust and drag in a trim. A clamped model has no rigid-body modes and stops at run time.',
    },
    rigid_modes: !flyJob ? {} : { placeholder: 'automatic: true', short: 'Empty = true (free-flying job)', help: 'Empty = true for this free-flying job: the rigid-body modes of the free-free SOL 103 run are kept.' },
    // a bulk deck holds no modes: FLAAP solves them (empty = EIGRL ND of the case's METHOD, else 10)
    nmodes: st === 'nastran' && nastranDeck() ? {
      placeholder: 'EIGRL ND, else 10',
      help: `Elastic modes FLAAP solves from the deck's cards (empty = ND of the deck's EIGRL / METHOD, else 10).${nUsed ? ` Now ${nUsed}.` : ''}`,
      id: 'nmodesRow',
      short: `Empty = EIGRL ND of the deck, else 10${nUsed ? `, now ${nUsed}` : ''}`, live: true,
    } : {
      placeholder: fileModes ? (nAvail ? `all (${nAvail} in file)` : 'all modes in the file') : '4',
      help: fileModes
        ? (nAvail ? `${nAvail}${nRigid ? ' elastic' : ''} modes in the file${rigidTxt}, ${nUsed} used. Leave empty to use all of them.` :'Empty = every mode in the file (count shown once the model is read).')
        : `Modes computed and kept (empty = 4).${nUsed ? ` Now ${nUsed}.` : ''}`,
      id: 'nmodesRow',
      short: fileModes ? (nAvail ? `${nAvail} in the file, ${nUsed} used` : 'Empty = every mode in the file') : `Empty = 4${nUsed ? `, now ${nUsed}` : ''}`, live: !!fileModes,
    },
    mode_symmetry: {
      live: !!(pv && pv.structure && pv.structure.mode_parity),
      short: pv && pv.structure && pv.structure.mode_parity ? `Now ${Object.values(pv.structure.mode_parity).filter((p) => p === 'sym').length} symmetric, ${Object.values(pv.structure.mode_parity).filter((p) => p === 'anti').length} antisymmetric` : 'auto keeps the matching parity',
      help: 'Full-span structure with a half-model aero (symmetry symmetric / antisymmetric): auto keeps only the modes of '
        + 'the matching parity, because the other ones get wrong aerodynamic forces (spurious coupling, kinks, false '
        + 'weak crossings in V-g). sym / anti force one parity, all keeps every mode.'
        + (pv && pv.structure && pv.structure.mode_parity
          ? ` Now: ${Object.values(pv.structure.mode_parity).filter((p) => p === 'sym').length} symmetric, `
            + `${Object.values(pv.structure.mode_parity).filter((p) => p === 'anti').length} antisymmetric modes`
            + (pv.structure.modes_left_out.length ? `; left out ${pv.structure.modes_left_out.join(', ')}.` : '; none left out.')
          : ''),
    },
    nelem: { placeholder: '20', short: 'Goland preset only (default 20)', help: 'Only for the built-in Goland wing: number of beam finite elements along the span (mesh refinement of that preset, default 20). Not used by other structures.' },
    bref: {
      short: 'Half the MAC; sets the scale of k',
      placeholder: pv && pv.aero ? `auto: ${fmt(pv.aero.bref, 4)}${BREF_PRESETS.includes(st || 'goland') ? ' (preset)' : ' = MAC/2'}` : 'auto: MAC/2',
      help: 'b = c_ref/2, conventionally half the mean aerodynamic chord (MAC/2). It only sets the scale of the reduced '
        + 'frequency k = ωb/V, so flutter speed and frequency do not depend on it (as long as kmax covers the modes). '
        + 'Empty: the preset\'s literature value, else MAC/2 of the aero surfaces, MAC = ∫c² dy / ∫c dy.',
    },
  };
  const panelHelp = editor.ghosts().length ? 'Panels of the preset surface'
    : isPlant() ? 'Panels of the plate planform'
      : 'Panels of the generated surface';
  ex.nchord = { help: panelHelp }; ex.nspan = { help: panelHelp };
  return ex;
}

/** Drop zone + browse button under the structure_file input: copies the file(s) to studio_runs/uploads/. */
const MODEL_EXT = ['.f06', '.frd', '.stl', '.step', '.stp', '.iges', '.igs', '.msh', '.geo', '.rad', '.vtk', '.unv', '.uff', '.uf', '.pch', '.punch', '.op2', '.fre', '.bdf', '.nas', '.inp', '.out', '.rst', '.cdb', '.txt', '.csv', '.dat'];
// The structure type a model file implies (other extensions keep the chosen structure).
const EXT_STRUCT = { '.f06': 'nastran', '.frd': 'calculix', '.stl': 'stl', '.step': 'geometry', '.stp': 'geometry', '.iges': 'geometry', '.igs': 'geometry', '.msh': 'gmsh', '.geo': 'gmsh', '.vtk': 'openradioss_eig',
  '.unv': 'unv', '.uff': 'unv', '.uf': 'unv', '.pch': 'nastran_pch', '.punch': 'nastran_pch', '.op2': 'nastran_op2' };
const extOf = (name) => { const m = /\.[^./\\]+$/.exec(String(name).toLowerCase()); return m ? m[0] : ''; };

/** One id for the files picked or dropped together (they are stored in one folder). */
const uploadBatch = () => `${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 8)}`;

/** Upload model file(s) to studio_runs/uploads/ (main model file first); returns the first upload or null. */
async function uploadModelFiles(files, status = () => {}) {
  files = [...files];
  if (!files.length) return null;
  const request = ++uploadRequest;
  const model = S.m;
  const rank = (f) => { const i = MODEL_EXT.indexOf(extOf(f.name)); return i < 0 ? 99 : i; };
  files.sort((a, b) => rank(a) - rank(b));
  const primary = files[0];
  if (!EXT_STRUCT[extOf(primary.name)] && sourceKind(editor.structure()) !== 'file' && extOf(primary.name) !== '.rad') {
    toast(`${primary.name}: this extension fits several formats. Click Import file on the Structure step, pick the File format, then add the file again.`, true);
    return null;
  }
  let first = null;
  const all = [], batch = files.length > 1 ? uploadBatch() : '';
  try {
    for (const [i, f] of files.entries()) {
      status(` uploading ${f.name} (${i + 1}/${files.length}, ${fmt(f.size / 2 ** 20, 3)} MB)…`);
      const r = await api.upload(f, batch);
      all.push(r);
      if (!first) first = r;
    }
  } catch (e) { status(''); toast(`upload: ${e.message}`, true); return null; }
  // a later file may have moved the set to a folder of its own: every file of the set is in that one
  const last = all[all.length - 1];
  for (const r of all) { r.folder = last.folder; r.path = `${last.folder}/${r.name}`; }
  first.companions = all.slice(1);
  status(` ${files.length > 1 ? `${files.length} files copied, ` : ''}using ${first.name}`);
  if (last.kept_old) toast(`A different file of the same name was uploaded before and is kept: this one is in ${last.folder.split('/').slice(-2).join('/')}/.`);
  return request === uploadRequest && S.m === model ? first : null;
}

// Nastran bulk data next to an .f06 (GRID cards when the run used ECHO = NONE).
const BULK_EXT = ['.bdf', '.dat', '.nas', '.bulk', '.blk', '.fem'];
// input files of their own, uploaded from their field (structure_file / bulk_file have the drop zone)
const MODE_FILES = ['modal_matrices_file', 'mass_matrix_file', 'mass_matrix_name', 'mode_stress_file'];
const UPLOAD_KEYS = new Set(['aero_deck', 'spline_bulk', 'gust_profile_file', 'load_file', 'gaf_file', 'qhh_file', 'gaf_replace_file', 'ss_file', 'aic_correction_file', 'frequency_file', 'gust_psd_file', 'test_modes_file', 'tsd_thickness', 'tsd_camber', 'tsd_mean_file', 'tsd_mean_grid', 'atmosphere_file',
  'mass_matrix_file', 'modal_matrices_file', 'mode_stress_file']);

/** The Nastran .f06 was read but has no GRID coordinates (ECHO = NONE): it needs bulk_file. */
const needsBulk = () => editor.structure() === 'nastran' && !S.pv && /no grid coordinates/i.test(String(S.pvError || ''));

function setBulkFile(path) {
  S.m.values.bulk_file = path;
  S.fitPending = true;
  setViewMode(true);
  modelChanged({ form: true });
  ensurePreview({ strict: false, force: true });
  toast(`bulk_file = ${String(path).split(/[\\/]/).pop()} (GRID cards for the .f06)`);
}

/** Use an uploaded file as the structure: pick the structure type from its extension, then read it and show
 *  it in the 3D view (nodes / elements, and the aero planform generated from them). A bulk file dropped on a
 *  Nastran case becomes its bulk_file instead. */
function adoptModelFile(path, companions = []) {
  // Radioss /EIG: the dropped set is mode VTK files (+ the starter .rad). The .rad sorts first, but the mode
  // files are the structure; the starter deck is its bulk_file (units, masses, viewer mesh).
  const set = [{ path, name: String(path).split(/[\\/]/).pop() }, ...companions];
  const vtks = set.filter((c) => extOf(c.name) === '.vtk').sort((a, b) => a.name.localeCompare(b.name));
  let companion = null;   // the companion file dropped with the model file; set after the format change (U73)
  if (vtks.length && extOf(path) !== '.vtk') {
    const rad = set.find((c) => extOf(c.name) === '.rad');
    if (rad) companion = rad.path;
    path = vtks[0].path;
    companions = [];
    toast(`${keyLabel('structure_file')}: ${vtks[0].name}${rad ? `, ${bulkLabel('openradioss_eig')}: ${rad.name}` : ''}`);
  }
  const ext = extOf(path);
  // a bulk file dropped onto a Nastran case, or a second .f06 while the first one lacks GRIDs: GRID source
  // (a case whose structure file is itself a bulk deck takes the new deck as its structure file)
  if (editor.structure() === 'nastran' && S.m.values.structure_file && path !== S.m.values.structure_file && !nastranDeck()
      && (BULK_EXT.includes(ext) || (ext === '.f06' && needsBulk()))) {
    setBulkFile(path);
    return;
  }
  // legacy Fortran deck: the reader takes the folder of LEE_input.txt / M_K.txt / MODESHAPE_input.txt (uploads share one folder)
  if (editor.structure() === 'legacy' || [path, ...companions.map((c) => c.path)].some((q) => /(^|[\/])LEE_input\.txt$/i.test(String(q)))) {
    changeStructure('legacy', String(path).replace(/[\/][^\/]*$/, ''));
    S.fitPending = true; setViewMode(true); ensurePreview({ strict: false, force: true });
    return;
  }
  const want = EXT_STRUCT[ext] || (ext === '.rad' && editor.structure() !== 'openradioss_eig' ? 'openradioss' : editor.structure());
  // GRID source among the files dropped with the .f06: a bulk file (same name first), else another .f06 (echo)
  const stem = (n) => String(n).split(/[\\/]/).pop().replace(/\.[^.]+$/, '').toLowerCase();
  const bulks = companions.filter((c) => BULK_EXT.includes(extOf(c.name)));
  const bulk = want !== 'nastran' ? null
    : bulks.find((c) => stem(c.name) === stem(path)) || bulks[0] || companions.find((c) => extOf(c.name) === '.f06') || null;
  if (bulk) companion = bulk.path;
  // ANSYS: the .cdb dropped with the modal listing is its bulk_file (node coordinates); CalculiX: the .dat next to the .frd
  // carries the frequencies (frequency_file).
  const cdb = want === 'ansys' ? companions.find((c) => ['.cdb', '.bdf', '.inp'].includes(extOf(c.name))) : null;
  if (cdb) companion = cdb.path;
  const dat = want === 'calculix' ? companions.find((c) => extOf(c.name) === '.dat') : null;
  if (dat) S.m.values.frequency_file = dat.path;
  changeStructure(want, path, companion);
  if (cdb) toast(`${bulkLabel('ansys')}: ${cdb.name}`);
  if (dat) toast(`${keyLabel('frequency_file')}: ${dat.name}`);
  if (bulk) toast(`${keyLabel('bulk_file')}: ${bulk.name} (GRID cards for the .f06)`);
  S.fitPending = true;
  setViewMode(true);
  ensurePreview({ strict: false, force: true });
}

function fileDrop(target = 'structure_file') {
  const status = el('span.dim.small', { text: '' });
  // The picker shows only files of the chosen format (and its companion files); dropping still takes any file.
  const picker = el('input', { type: 'file', multiple: target !== 'bulk_file', hidden: true,
    accept: target === 'bulk_file' ? BULK_EXT.join(',') : fileAccept() });
  const zone = el('div.dropzone', { title: target === 'bulk_file' ? 'Drop the bulk data file here' : 'Drop model file(s) here' },
    el('span', { text: target === 'bulk_file' ? 'Drop .bdf / .dat here or ' : 'Drop file(s) here or ' }),
    el('button.btn.small', { type: 'button', onclick: () => picker.click() }, 'Browse…'), status);
  const take = async (files) => {
    if (target === 'bulk_file') {
      const f = [...files][0];
      if (!f) return;
      try {
        status.textContent = ` uploading ${f.name}…`;
        const r = await api.upload(f);
        status.textContent = '';
        setBulkFile(r.path);
      } catch (e) { status.textContent = ''; toast(`upload: ${e.message}`, true); }
      return;
    }
    const r = await uploadModelFiles(files, (t) => { status.textContent = t; });
    if (r) adoptModelFile(r.path, r.companions);
  };
  picker.addEventListener('change', () => { take(picker.files); picker.value = ''; });
  for (const ev of ['dragenter', 'dragover']) zone.addEventListener(ev, (e) => { e.preventDefault(); zone.classList.add('over'); });
  zone.addEventListener('dragleave', () => zone.classList.remove('over'));
  zone.addEventListener('drop', (e) => { e.preventDefault(); zone.classList.remove('over'); take(e.dataTransfer.files); });
  return el('div.filedrop', {}, zone, picker, shippedPicker(target));
}

/** What the interpolation checks need from the case beyond the preview: the drawn plate is flat (P15). */
function splineCtx() {
  return { flatPlate: editor.structure() === 'plate',
    surfaces: (S.m.surfaces || []).filter((s) => s.rle && s.tle).map((s) => ({ name: s.name, dih: pfDims(s).dih })) };
}

// A74: the model files shipped in configs/ and examples/ (listed by the server, used in place, never copied or changed)
let shippedFiles = null;
const EXAMPLE_DIR_FORMATS = { abaqus: ['abaqus'], ansys: ['ansys'], calculix: ['calculix'], geometry: ['geometry', 'stl'],
  gmsh: ['gmsh'], modal_txt: ['modal_txt'], nastran_fe: ['nastran'], nastran_op2: ['nastran_op2', 'nastran'],
  nastran_pch: ['nastran_pch', 'nastran'], openradioss: ['openradioss', 'openradioss_eig'], unv: ['unv'] };
function shippedPicker(target) {
  if (target === 'structure_file' && editor.structure() === 'legacy') return null;   // the legacy reader takes a folder
  const exts = (target === 'bulk_file' ? BULK_EXT.join(',') : fileAccept()).split(',');
  const sel = el('select.shipped-files', { 'aria-label': 'Shipped example file' });
  const row = el('div.shipped-row', { hidden: true }, el('span.dim.small', { text: 'Or an example file shipped with FLAAP (used in place):' }), sel);
  const fill = (list) => {
    // wing-section coordinates are not models; a file under examples/<format>/ is offered for that format only
    // (an Abaqus or CalculiX .dat is not a Nastran deck)
    const st = editor.structure();
    const fmtOk = (f) => {
      const dir = /^examples\/([^/]+)\//.exec(f.rel)?.[1];
      const fits = dir && EXAMPLE_DIR_FORMATS[dir];
      return target !== 'structure_file' || !fits || fits.includes(st);
    };
    const mine = list.filter((f) => exts.includes(f.ext) && f.kind !== 'section' && fmtOk(f));
    if (!mine.length) return;
    sel.append(el('option', { value: '', text: `Choose one of ${mine.length}…` }),
      ...mine.map((f) => el('option', { value: f.path, text: f.rel, title: `${f.rel} (${fmt(f.bytes / 1024, 3)} kB), read in place` })));
    row.hidden = false;
  };
  if (shippedFiles) fill(shippedFiles);
  else api.dataFiles().then((r) => { shippedFiles = r.files || []; fill(shippedFiles); }).catch(() => {});
  sel.addEventListener('change', () => {
    const p = sel.value;
    if (!p) return;
    if (target === 'bulk_file') setBulkFile(p); else adoptModelFile(p, []);
  });
  return row;
}
const AERO_KEYS = ['symmetry', 'mach', 'aero_method', 'bref', 'nchord', 'nspan', 'kmax', 'nk', 'spline'];
// flight conditions the specs group with the aero keys: edited on Conditions with the speeds and the air density
const FLIGHT_MOVED = ['mach', 'ground_height'];
// P32: a GAF table (flutter / gaf) is its k list and where it is saved or read: those sit with the Mach number on the task page
const GAF_TABLE_KEYS = ['kmax', 'nk', 'k_list', 'gaf_save', 'gaf_file'];
const flightMoved = () => (String(S.m.values.model || '').toLowerCase() === 'flutter' && String(effMode() || '').toLowerCase() === 'gaf'
  ? [...FLIGHT_MOVED, ...GAF_TABLE_KEYS] : FLIGHT_MOVED);
const THICK_KEYS = /^(thickness_(section|alpha|sweep)\d*|piston_(order|coefficients))$/;
const MEAS_KEYS = ['aero_derivative_area', 'aero_derivative_chord', 'aero_derivative_span', 'aero_derivative_point'];   // references of the given derivatives
const DB_KEYS = /^(aic_correction\w*|gaf_save|gaf_file|qhh_file|gaf_replace_\w+|aero_cache)$/;
const CTRL_ONLY = ['control_hinge_axis', 'align_controls'];
const PAIR_ONLY = ['align_wakes'];          // needs a second surface
// on / off / a path in one key (launcher/aero_db.py: auto/true/yes/on/1 = the run's output, none/false/no/off/0 = off):
// a select says the three cases, a name box opens only for "a file / folder I name" (a free path box with a
// config-syntax description read as "type a path or else nothing happens")
const SW_ON = ['auto', 'true', 'yes', 'on', '1'];
const SW_OFF = ['', 'none', 'false', 'no', 'off', '0'];
const SWITCH_PATH = {
  gaf_save: {
    on: 'yes, in the run output', path: 'yes, to a file I name…', ph: 'e.g. gaf_wing.txt',
    short: 'Keeps the aerodynamic tables of this run so a later run can read them instead of computing them.',
    more: '"In the run output" writes gaf_tables.txt into the run\'s output folder, and the panel pressures that gust loads need into gaf_tables_pressures.npz beside it. A later run reads the file with "Stored GAF table file". The file records the panels and mode shapes it was made with: a run whose mode shapes differ refuses it, and Mach numbers outside the saved ones are not extrapolated. A relative file name is taken from the case folder.' },
  aero_cache: {
    on: 'yes, shared by all runs', path: 'yes, in a folder I name…', ph: 'e.g. ../my_cache',
    short: 'Reuses aerodynamic matrices from earlier runs with the same panels, Mach and frequencies.',
    more: '"Shared by all runs" keeps the cache in output/aero_cache. Kept on disk: the DLM influence matrices, and the GAF tables of the ZONA7, Mach box, piston and TSD methods. An entry is used only when the panels, mode shapes, modal model, Mach, reference length, reduced frequencies and aero settings all match, so a changed input never reuses a stale result. A relative folder is taken from the case folder.' },
};

/** Structure source as a grouped dropdown (name="structure" is relied on by tests and scripts). */
/** Routes that run on a built-in plant (freeplay, ase: 'section', 'goland_flap') instead of a modal model + DLM mesh. */
const BUILTIN_PLANTS = ['section', 'goland_flap'];
/** The route offers built-in plants (freeplay: only those; ase: those or the user's own structure with controls). */
function plantCapable() {
  const r = route();
  return !!(r && (r.structures || []).some((s) => BUILTIN_PLANTS.includes(s)));
}
/** Both kinds of plant: built-in ones and any modal structure (ase since the general plant). */
function plantMixed() { return plantCapable() && route().structures.some((s) => !BUILTIN_PLANTS.includes(s)); }
function plantRoute() {
  if (!plantCapable()) return false;
  if (!plantMixed()) return true;
  const r = route();
  return BUILTIN_PLANTS.includes(String(S.m.values.structure || r.defaults?.structure || '').toLowerCase());
}
/** The case's control surfaces: drawn controlN, those of the chosen preset or generated planform, and the AESURF /
 *  AESURFZ controls of an aero deck once it has been read (caseControlNames). */
function hasControls() {
  const pre = (S.presets || {})[editor.structure() || ''];
  const preSurfs = Array.isArray(pre) ? pre : (pre && pre.surfaces) || [];
  return (S.m.controls || []).length > 0 || preSurfs.some((x) => (x.controls || []).length) || caseControlNames().length > 0;
}
/** A force effector (effectorN: a force the loop applies at a node) actuates the structure without a control surface. */
function hasEffectors() { return Object.entries(S.m.values).some(([k, v]) => /^effector\d+$/.test(k) && String(v ?? '').trim()); }
/** The effective default of a key on a built-in plant (from /api/models plant_defaults), or undefined. */
function plantDefault(key) {
  if (!plantRoute()) return undefined;
  const st = String(S.m.values.structure || route()?.defaults?.structure || '').toLowerCase();
  // ext_routes._section_overrides: a typed section_mass without section_total_mass gives m_T = section_mass
  // (not the Vasconcellos m_T), so the placeholder and the sketch must follow it.
  if (key === 'section_total_mass' && st === 'section') {
    const m = S.m.values.section_mass;
    if (m !== undefined && m !== null && String(m).trim() !== '') return m;
  }
  return ((S.models?.plant_defaults || {})[st] || {})[String(S.m.values.model || '').toLowerCase()]?.[key];
}
/** ASE keys whose value defaults from the sensorN / actuatorN rows of a general plant (ase_routes.py). */
/** The "Linked controls" box of the control row goes to the end of its group, so the control surface and its
 *  deflection rows stay together (it is about several controls, not one field). */
function linksLast(inner) {
  const lk = inner.querySelector(':scope > .form-row > .links');
  if (lk) inner.append(el('div.form-row.links-row', {}, lk));
}
/** Keys of a group whose value differs from the default (the one count a group chip shows: "2 changed"). */
function nChanged(keys) { return changedKeys(keys).length; }
function changedKeys(keys) {
  const v = S.m.values;
  const norm = (x) => String(x).toLowerCase().split(/[\s,;]+/).filter(Boolean).map((t) => (Number.isFinite(Number(t)) ? String(Number(t)) : t)).join(',');
  // a value the built-in example filled in is its starting point, not a change the user made
  const fill = S.presetFill?.values || {};
  return keys.filter((k) => {
    if (!(k.key in v) || String(v[k.key]).trim() === '') return false;
    if (k.key in fill && norm(fill[k.key]) === norm(v[k.key])) return false;
    const d = k.default ?? plantDefault(k.key) ?? rowDefault(k.key);
    return d === null || d === undefined || norm(Array.isArray(d) ? d.join(',') : d) !== norm(v[k.key]);
  });
}
/** The group chip: "N changed" when something differs from the default, nothing otherwise (one wording on every page). */
// A100: the chip keeps its keys and is recounted on every field commit (it lagged until the page re-rendered)
const CHIP_KEYS = new WeakMap();
const sayChip = (s) => {
  const ch = changedKeys(CHIP_KEYS.get(s));
  s.style.display = ch.length ? '' : 'none';
  s.textContent = ch.length ? `${ch.length} changed` : '';
  s.title = ch.length ? `Differs from the default: ${ch.map((k) => keyLabel(k.key)).join(', ')}` : '';
};
const changedChip = (keys) => { const s = el('span.n.changed-chip'); CHIP_KEYS.set(s, keys); sayChip(s); return s; };
const refreshChips = () => document.querySelectorAll('span.changed-chip').forEach((s) => CHIP_KEYS.has(s) && sayChip(s));
/** Row-list chip: "N rows" when the list has rows, nothing otherwise. */
const rowsChip = (n) => (n ? el('span.n', { text: `${n} row${n > 1 ? 's' : ''}` }) : null);

function rowDefault(key) {
  const v = S.m.values;
  const rows = (kind) => Object.keys(v).filter((k) => new RegExp(`^${kind}\\d+$`).test(k));
  if (key === 'sensors' && rows('sensor').length) return sensorRowNames().join(', ');   // all sensor rows, in order
  if (key === 'actuator_frequency' && rows('actuator').length) return '20 (for actuator rows that give no bandwidth)';
  return undefined;
}
/** Names of the case's sensorN rows (a general plant), in row order. */
function sensorRowNames() {
  const v = S.m.values;
  return Object.keys(v).filter((k) => /^sensor\d+$/.test(k)).sort((a, b) => Number(a.slice(6)) - Number(b.slice(6)))
    .map((k) => String(v[k]).split(/[\s,;]+/)[0]).filter(Boolean);
}
function plantSensors() {
  if (!plantRoute()) return [];
  const st = String(S.m.values.structure || route()?.defaults?.structure || '').toLowerCase();
  return (S.models?.plant_sensors || {})[st] || [];
}
/** The typical-section plant (no planform): drawn as a live schematic instead of the planform editor. */
function sectionPlant() {
  return plantRoute() && String(S.m.values.structure || route()?.defaults?.structure || '').toLowerCase() === 'section';
}
/** Value of a key for the section sketch: the text being typed, else the written value, else the plant default. */
function sectionValue(key) {
  const inp = $(`#formStructure [name="${key}"], #routeForm [name="${key}"]`);
  if (inp && String(inp.value).trim() !== '') return inp.value;
  return S.m.values[key] ?? plantDefault(key);
}
function updateSectionSketches() {
  if (!sectionPlant()) return;
  const fp = String(S.m.values.model || '').toLowerCase() === 'freeplay';
  const big = $('#sectionSketch');
  if (big && !$('#viewPlant')?.hidden) drawSection(big, sectionValue, { freeplay: fp });
  const mini = $('#routeForm .sec-mini');
  if (mini) drawSection(mini, sectionValue, { freeplay: true, compact: true });
}
const SECTION_LIVE = /^(section_|freeplay_deg$|preload_deg$)/;
const PLANT_NAME = { section: 'Typical section (plunge, pitch, flap)', goland_flap: 'Goland wing with a trailing-edge flap' };
const PLANT_SHORT = { section: 'Plunge, pitch and flap (Theodorsen)', goland_flap: 'Goland wing with a trailing-edge flap' };
const PLANT_INFO = {
  section: 'Typical section: plunge, pitch and flap with Theodorsen aerodynamics. Its parameters start at the Vasconcellos 2016 rig.',
  goland_flap: 'Goland wing with a 50-83 % span trailing-edge flap (hinge at 75 % chord): wing modes + flap hinge DOF, DLM GAFs built in.',
};

function structureSelect(k, kind = null) {
  const cur = String(S.m.values.structure || '').toLowerCase();
  const sel = el('select', { name: 'structure' });
  if (plantRoute()) {
    const r = route();
    const c = cur || String(r.defaults.structure || r.structures[0]);
    for (const o of r.structures.filter((x) => BUILTIN_PLANTS.includes(x))) {
      sel.append(el('option', { value: o, text: keysShown() ? `${PLANT_NAME[o] || o}  [${o}]` : PLANT_NAME[o] || o, selected: o === c }));
    }
    return sel;
  }
  if (!cur) sel.append(el('option', { value: '', selected: true,
    text: k.default ? `(default: ${k.default})` : '(none: planform drawn on Aero geometry)' }));
  // One place to choose the source: the seg above picks import / plate / example, this list only the formats of that kind.
  const inKind = (o) => !kind || kind === 'none' || sourceKind(o) === kind;
  const label = (o) => (!STRUCT_TEXT[o] ? o : keysShown() ? `${STRUCT_TEXT[o]}  [${o}]` : STRUCT_TEXT[o]);
  const known = new Set();
  for (const [glabel, list] of STRUCT_GROUPS) {
    const og = el('optgroup', { label: glabel });
    for (const o of list) {
      if (k.choices && !k.choices.includes(o)) continue;
      known.add(o);
      if (inKind(o)) og.append(el('option', { value: o, text: label(o), selected: o === cur }));
    }
    if (og.childElementCount) sel.append(og);
  }
  for (const o of k.choices || []) if (!known.has(o) && inKind(o)) sel.append(el('option', { value: o, text: label(o), selected: o === cur }));
  if (cur && ![...sel.options].some((o) => o.value === cur)) sel.append(el('option', { value: cur, text: `${cur} (?)`, selected: true }));
  return sel;
}

/** Keys that only some structure types read (specs.KEY_STRUCTURES via /api/models): off for the others. */
const offForStructure = (k, st) => Array.isArray(k.structures) && !k.structures.includes(st || 'goland');
const keyStash = new Map();

function changeStructure(type, file, bulkFile) {
  const old = editor.structure();
  const values = S.m.values;
  // a plate planform the case already has, or had before another structure was chosen (the defaults are not one)
  const hadPlate = PLATE_KEYS.slice(0, 4).some((k) => k in values || keyStash.has(k));
  if (type !== old) {
    S.deferBeamMissing = type === 'beam' && BEAM_REQ.every((key) => !String(values[key] || '').trim());
    S.beamTouched.clear(); S.beamEngaged.clear();
    uploadRequest++;
    sourceChoices.set(sourceKind(old), old);
    if (values.structure_file) sourceFiles.set(old, values.structure_file);
    else sourceFiles.delete(old);
    if (type) values.structure = type;
    else delete values.structure;
    delete values.structure_file;
    if (sourceFiles.has(editor.structure())) values.structure_file = sourceFiles.get(editor.structure());
    // the companion file of the old format's model file goes with it (a hidden leftover would make a good file of
    // another format unreadable); said once, and it comes back when that format is chosen again
    const bulk = values.bulk_file;
    if (bulk) sourceBulks.set(old, bulk); else sourceBulks.delete(old);
    delete values.bulk_file;
    if (sourceBulks.has(editor.structure())) values.bulk_file = sourceBulks.get(editor.structure());
    if (bulk && bulk !== values.bulk_file) {
      toast(`“${bulkLabel(old)}” ${String(bulk).split(/[\\/]/).pop()} belongs to the ${STRUCT_TEXT[old] || old} file: set aside (it comes back if that format is chosen again).`);
    }
    pruneStructureKeys();
  }
  if (file) values.structure_file = file;
  if (bulkFile) values.bulk_file = bulkFile;
  if (type && S.newCase) { S.newCase = false; syncRouteSelectors(); }
  if (type && type !== old) followRecommendedMethod();
  // A built-in example brings the conditions of its shipped config; another source drops the untouched ones.
  if (type && type !== old) {
    if (sourceKind(type) === 'preset' && !plantRoute()) { S.presetAuto = true; fillPresetConditions(); }
    else if (S.presetAuto) { dropPresetFill(); S.presetAuto = false; }
  }
  // a wing drawn before "plate" was chosen is the plate; the default trapezoid would lie beside it
  if (type === 'plate' && old !== 'plate' && !hadPlate && S.m.surfaces.length === 1) {
    const pf = pick(S.m.surfaces[0]);
    followPlateClamp(values, getPlate(S.m), pf);
    setPlate(S.m, pf);
    S.linkPlate = true;
    toast(`The plate takes the planform of “${S.m.surfaces[0].name || 'surface1'}”, and the two stay linked.`);
  }
  resetPreview();
  editor.setTool('select');
  S.sel = defaultSelection(S.stage);
  editor.select(S.sel);
  S.stepViews.structure = !editor.plate();
  if (S.stage === 'structure') setViewMode(S.stepViews.structure);
  modelChanged({ form: true });
  editor.fit();
}

/** After a structure change: drop keys the new structure ignores (nelem, plate_*, mesh keys, ...) and restore
 *  stashed ones it uses again. */
function pruneStructureKeys() {
  const r = route();
  if (!r) return;
  const st = editor.structure() || 'goland';
  for (const g of r.groups) for (const k of g.keys) {
    if (offForStructure(k, st)) {
      if (k.key in S.m.values) { keyStash.set(k.key, S.m.values[k.key]); delete S.m.values[k.key]; }
    } else if (keyStash.has(k.key) && !(k.key in S.m.values)) {
      S.m.values[k.key] = keyStash.get(k.key); keyStash.delete(k.key);
    }
  }
  if (st === 'plate' && !('plate_root_chord' in S.m.values)) {
    for (const [k, v] of Object.entries(PLATE_DEFAULTS)) if (!(k in S.m.values)) S.m.values[k] = v;
    editor.setModel(S.m);
  }
}

// Conditions step: display names of the spec groups (by what they hold), keys moved to a clearer group, the group a
// lone key joins, and the order (unlisted route groups such as Gust, Trim, Rotor come right after the flight conditions).
const COND_GROUP = {
  Flight: 'Flight conditions', 'Flight / speed sweep': 'Flight conditions', Common: 'Output and plots', Animation: 'Output and plots',
  'Response output': 'Output and plots', Plant: 'Built-in model', 'Section plant': 'Typical section', 'Hinge DOF': 'Control-surface hinge', 'Nonlinear / freeplay': 'Freeplay', ASE: 'Control loop',
  // P43: the gust amplitude and H sweep are Main settings of GLA (ase_spec ASE_ESSENTIAL): the group keeps t_end / dt only
  'Gust load alleviation': 'Time stepping', 'Transient loads': 'Applied loads and response', Stores: 'Store release',
  UVLM: 'Motion, gust and wake', TSD: 'Angle of attack', 'Pylon / mast': 'Pylon and mast', 'Load case': 'Load case',
};
const COND_KEY_GROUP = {
  sweep: 'Altitude and Mach sweeps', altitudes: 'Altitude and Mach sweeps', mach_list: 'Altitude and Mach sweeps',
  mach_densities: 'Altitude and Mach sweeps', sweep_pairs: 'Altitude and Mach sweeps', pair_type: 'Altitude and Mach sweeps',
  pivot_distance_yaw: 'Pylon and mast', pivot_distance_roll: 'Pylon and mast',
  isa_delta_temp: 'Altitude and Mach sweeps', atmosphere_file: 'Flight conditions',
  modes_select: 'Modes and damping', modes_omit: 'Modes and damping', mode_damping: 'Modes and damping', damping_type: 'Modes and damping',
  damping_table: 'Modes and damping',
  design_speed: 'Margins and sensitivities', margin_factor: 'Margins and sensitivities', participation: 'Margins and sensitivities',
  sensitivity: 'Margins and sensitivities', sensitivity_fd: 'Margins and sensitivities',
  ground_height: 'Flight conditions', aero_deck: 'Aero deck', aero_deck_trim: 'Aero deck', aero_deck_flutter: 'Aero deck',
  aero_deck_ase: 'Aero deck', aero_deck_gloads: 'Aero deck',
  control_limits: 'Trim limits and optimisation', trim_constraints: 'Trim limits and optimisation', trim_objective: 'Trim limits and optimisation',
  trim_weights: 'Trim limits and optimisation', trim_load_weights: 'Trim limits and optimisation',
  trim_links: 'Trim', trim_drag: 'Trim', nx: 'Trim', trim_other_half: 'Trim', asym_other_half: 'Modes and damping', dynamic_derivatives: 'Trim', dynamic_k: 'Trim',
  gust_method: 'Gust', matched_loads: 'Gust', actuator_limit: 'Control loop', actuator_rate_limit: 'Control loop',
  nlag: 'Solver options', methods: 'Solver options', weak_crossing_g: 'Solver options', damping_levels: 'Solver options', nlag_gust: 'Solver options',
};
// keys the specs file under "Other": named groups instead (a group called "Other" says nothing)
const OTHER_KEY_GROUP = {
  loads_hull_sets: 'Loads output', loads_all_sets: 'Loads output', loads_all_gradients: 'Loads output',
  loads_output: 'Loads output', initial_trim: 'Loads output', loads_method: 'Loads output', critical_load_sets: 'Loads output', monitor_points: 'Loads output',
  gust_shape: 'Gust', gust_ncycles: 'Gust', gust_profile_file: 'Gust', gust_psd: 'Gust', gust_direction: 'Gust', gust_x0: 'Gust',
  gust_psd_table: 'Gust', gust_psd_file: 'Gust', gust_psd_interp: 'Gust',
  turbulence_frequencies: 'Solver options', turbulence_method: 'Solver options', gaf_interp: 'Solver options', structural_damping_g: 'Solver options',
  response_nodes: 'Response output', response_dofs: 'Response output', reaction_dofs: 'Response output',
  freeplay_dof: 'Freeplay', section_flap: 'Freeplay', grid_force_balance: 'Output and plots',
  rfa_lag_opt: 'Solver options', rfa: 'Solver options', rfa_max_error: 'Solver options',
  fsi_omega_alpha: 'Flutter speed index', fsi_mass_density: 'Flutter speed index', fsi_b: 'Flutter speed index',
  alpha0: 'Flight conditions', nonlinear_residual: 'Freeplay', nonlinear_check_tol: 'Freeplay', nonlinear_scan: 'Freeplay', scan_velocities: 'Freeplay',
  sensors: 'Control loop', feedback_gains: 'Control loop', actuator_frequency: 'Control loop', actuator_damping: 'Control loop',
  control_mass: 'Control-surface hinge', hinge_inertia: 'Control-surface hinge', hinge_static_moment: 'Control-surface hinge',
  margins_method: 'Stability margins', required_gm_db: 'Stability margins', required_pm_deg: 'Stability margins', loop_cut: 'Stability margins',
  statespace_velocities: 'State-space output', ss_file: 'State-space output',
  response_signal: 'Response input', response_input: 'Response input', response_amplitude: 'Response input', response_table: 'Response input',
  t_end: 'Time stepping', dt: 'Time stepping', matched_alt_range: 'Altitude and Mach sweeps',
  whirl_coupling: 'Airframe coupling and maps', rpm_range: 'Airframe coupling and maps', map_scales: 'Airframe coupling and maps',
  map_modes: 'Airframe coupling and maps', rotor_mirror_sense: 'Airframe coupling and maps',
};
// fields shown right after a main-settings field they belong with
const ESS_WITH = { actuator_frequency: ['actuator_damping'], store_node: ['store_at'] };   // P31: node or point, side by side
// the task's own group on its conditions page: open and right after Main settings ("route" or "route:mode")
const TASK_GROUP = { gust: 'Gust', trim: 'Trim', maneuver: 'Maneuver', ase: 'Control loop', whirl: 'Rotor', freeplay: 'Freeplay',
  transient: 'Applied loads and response', 'transient:eject': 'Store release', uvlm: 'Motion, gust and wake', tsd: 'Angle of attack',
  aero: 'Load case', flutter: 'Flight conditions', 'whirl:airframe': 'Airframe coupling and maps', 'flutter:gaf': 'GAF table',
  'flutter:uq': 'Uncertainty (Monte-Carlo)', 'trim:survey': 'V-n diagram and load survey', 'ase:synthesis': 'Controller synthesis',
  'modal:correlation': 'Ground vibration test', 'modal:update': 'Ground vibration test', 'modal:static': 'Static solution' };
const COND_MERGE = { 'Altitude and Mach sweeps': 'Flight conditions',
  'Margins and sensitivities': 'Solver options', 'Modes and damping': 'Solver options', 'Other settings': 'Solver options' };
const COND_ORDER = { 'Store release': -0.5, 'Flight conditions': 0, 'Altitude and Mach sweeps': 2, 'Modes and damping': 3, 'Control-surface hinge': 4, 'Response output': 4,
  'Air and ground': 5, 'Aero deck': 5,
  'Margins and sensitivities': 5, 'Solver options': 6, 'Other settings': 8, 'Output and plots': 9 };

/** Step 1: structure source, step 2: aerodynamic model, step 3: everything else. */
function renderForm() {
  const fs = clear($('#formStructure')), fa = clear($('#formAero'));
  const fsym = clear($('#formSym')), fsp = clear($('#formSpline'));
  const rest = clear($('#routeForm'));
  const r = route();
  if (!r) { rest.append(el('div.empty-note', { text: 'Choose a job to see its keys.' })); renderOrientCard(); return; }
  const mode = String(S.m.values.mode || '').toLowerCase();
  const req = new Set((r.required_by_mode[mode] || []).concat(r.required_by_mode['*'] || []));
  if (S.m.values.model === 'ase' && mode === 'response') req.add('response_signal');   // CFG-ASE-011: the command response needs it
  if (machVelocity()) req.delete('velocity');                       // V = M a from the Mach number (CFG-FLIGHT-005)
  const cmdRows = Object.keys(S.m.values).some((k) => /^command\d+$/.test(k));
  if (cmdRows) req.delete('command_table');                        // the rows are the commands
  // animation, title, output folder: on the Run step (its checkbox, Case title, the run's output folder)
  const known = new Set(['model', 'mode', 'animation', 'title', 'output_dir', ...ORIENT_KEYS, ...STUDY_KEYS]);   // study_*: the card of the Run step
  if (deckOnAeroStep()) known.add('aero_deck');                     // its own card on Aero geometry
  // A sharp step and a tabulated profile run once: an unset H sweep has no role in their conditions form.
  // Keep an explicitly set value visible so it can be reviewed or cleared after a shape change.
  if (String(S.m.values.model || '').toLowerCase() === 'gust' && mode === 'discrete'
      && ['sharp', 'table'].includes(gustShapeKey()) && !('gust_gradients' in S.m.values)) known.add('gust_gradients');
  const byKey = {};
  for (const g of r.groups) for (const k of g.keys) byKey[k.key] = { k, group: g.name };
  const stNow = editor.structure() || 'goland';
  // the one-control form of a maneuver (control + its table) is not needed beside commandN rows
  const isMan = S.m.values.model === 'maneuver';
  if (isMan && mode === 'command' && cmdRows && !('control' in S.m.values) && !('command_table' in S.m.values)) { known.add('control'); known.add('command_table'); }
  if (S.m.values.model === 'transient') known.add('actuator');     // stands with the Control commands
  for (const g of r.groups) for (const k of g.keys) if (offForStructure(k, stNow) && !(k.key in S.m.values)) known.add(k.key);
  // Inactive inputs are never offered as editable settings for this method.
  const modeNow = effMode();
  const mk = r.mode_keys || {};
  for (const g of r.groups) for (const k of g.keys) {
    if (!methodUsesKey(r, modeNow, k.key, S.m.values, S.models?.aero_method_keys || {})) known.add(k.key);
  }
  // options of one aero_method (tsd_*, machbox_nx, piston_order, wake_chords, body_*) only with that method;
  // control options and the hinge DOF only when the model has control surfaces
  const amk = (S.models || {}).aero_method_keys || {};
  const amNow = String(S.m.values.aero_method || (r.defaults || {}).aero_method || 'auto').toLowerCase();
  const amRead = !('aero_method' in mk) || mk.aero_method.includes(modeNow);
  const pre = (S.presets || {})[stNow];
  const preSurfs = Array.isArray(pre) ? pre : (pre && pre.surfaces) || [];
  const hasCtrl = (S.m.controls || []).length > 0 || preSurfs.some((s) => (s.controls || []).length);
  const nSurf = S.m.surfaces.length || preSurfs.length;
  for (const g of r.groups) for (const k of g.keys) {
    if (k.key in S.m.values) continue;
    if (amRead && amk[k.key] && !amk[k.key].includes(amNow)) known.add(k.key);
    if (!hasCtrl && (g.name === 'Hinge DOF' || CTRL_ONLY.includes(k.key))) known.add(k.key);
    if (nSurf === 1 && PAIR_ONLY.includes(k.key)) known.add(k.key);
  }
  const ess = new Set((r.essential || {})[modeNow] || []);
  // a group that the page opened by itself stays open while this case and method are edited (clearing its last value
  // must not shut it), but it is not a choice of the user: the next case starts from its own defaults
  const caseSig = `${S.loads}:${S.m.values.model}:${modeNow}`;
  if (S.autoFor !== caseSig) { S.autoFor = caseSig; S.autoGroups.clear(); }
  const openDef = (id, cond) => S.openGroups.has(id) || ((cond || S.autoGroups.has(id)) && !S.closedGroups.has(id));
  const track = (det, id) => { det._auto = det.open; det.addEventListener('toggle', () => {
    const auto = det._auto; det._auto = false;
    if (det.open && auto) S.autoGroups.add(id);
    else if (det.open) { S.openGroups.add(id); S.closedGroups.delete(id); } else { S.openGroups.delete(id); S.autoGroups.delete(id); S.closedGroups.add(id); }
  }); };
  const AERO_G = ['Aerodynamics', 'Aerodynamics (VLM)'];
  const sameGroup = (a, b) => a === b || (AERO_G.includes(a) && AERO_G.includes(b));

  const advanced = (title, keys, openIfEssential = true) => {
    keys = keys.filter((k) => !known.has(k.key));
    keys.forEach((k) => known.add(k.key));
    if (!keys.length) return null;
    const id = `adv:${title}`;
    const det = el('details.grp.adv', { open: openDef(id, openIfEssential && keys.some((k) => ess.has(k.key))) });
    track(det, id);
    det.append(el('summary', {}, title, changedChip(keys)));
    const inner = el('div');
    // the companion file is named after what it is for this format (an ANSYS .cdb is not "bulk data")
    for (const k of keys) inner.append(formRow(k, req.has(k.key), k.key === 'bulk_file' ? { label: bulkLabel(editor.structure()) } : {}));
    det.append(inner);
    return det;
  };
  const curated = (box, wanted, group, extra = {}) => {
    for (const key of wanted) {
      const e = byKey[key];
      if (!e || !sameGroup(e.group, group) || known.has(key)) continue;
      known.add(key);
      box.append(formRow(e.k, req.has(key), extra[key] || {}));
    }
  };

  // --- structure (step 1)
  const sk = byKey.structure;
  if (sk) {
    known.add('structure');
    const free = structureFree() && !(r.defaults || {}).structure;   // static VLM: no default structure
    const pending = structurePending();                              // new case: nothing chosen yet
    const kind = pending ? null : editor.structure() ? sourceKind(stNow) : free ? 'none' : sourceKind(stNow);
    const sources = el('div.seg.wide', { role: 'group', 'aria-label': 'Structure source' });
    const kinds = [['file', 'Import file', 'nastran'], ['plate', 'Draw plate', 'plate'], ['beam', 'Beam', 'beam'], ['preset', 'Built-in example', 'goland']];
    if (sk.k.choices && !sk.k.choices.includes('beam')) kinds.splice(2, 1);
    if (free) kinds.unshift(['none', 'No structure', '']);   // rigid aero: the planform can be drawn directly
    if (plantRoute()) sources.hidden = true;
    else for (const [key, label, initial] of kinds) {
      sources.append(el('button' + (kind === key ? '.active' : ''), {
        type: 'button', 'data-source-kind': key, 'aria-pressed': String(kind === key),
        onclick: () => {
          if (key === 'none') { if (kind !== 'none') changeStructure(''); }
          else if (kind !== key) changeStructure(sourceChoices.get(key) || initial);
          else if (key === 'plate') setViewMode(false);
        },
      }, label));
    }
    const select = structureSelect(sk.k, kind);
    select.id = 'structureType';
    select.addEventListener('change', () => changeStructure(select.value));
    const selLabel = plantRoute() ? 'Model' : kind === 'file' ? 'File format' : kind === 'preset' ? 'Example' : 'Model type';
    select.setAttribute('aria-label', selLabel);
    const selRow = el('div.form-row.wide-sel', {}, el('label', { for: select.id, text: selLabel }), select);
    // nothing to pick for a drawn plate / no structure, and nothing before a source is chosen (the canvas offers the three starts)
    selRow.hidden = !plantRoute() && (pending || kind === 'plate' || kind === 'beam' || kind === 'none');
    if (plantMixed()) {
      // ASE: a built-in plant, or the user's own structure (then its controlN are the actuated surfaces)
      const own = !plantRoute();
      const seg = el('div.seg.wide', { id: 'plantKind', role: 'group', 'aria-label': 'Structure' },
        [['builtin', 'Built-in model'], ['own', 'My structure']].map(([key, text]) => el('button' + ((key === 'own') === own ? '.active' : ''), {
          type: 'button', 'data-plant-kind': key, 'aria-pressed': String((key === 'own') === own),
          onclick: () => {
            if ((key === 'own') === own) return;
            if (key === 'own') { S.lastPlant = editor.structure(); changeStructure(S.lastOwnStructure || 'goland'); }
            else { S.lastOwnStructure = editor.structure(); changeStructure(S.lastPlant || String(route().defaults?.structure || 'section')); }
          },
        }, text)));
      fs.append(el('div.form-row', {}, el('label', { text: 'Source' }), seg));
    }
    fs.append(sources, selRow);
    // own beam (structure beam): uniform section properties, none of them has a default (CFG-BEAM-001 at each field)
    if (kind === 'beam' && !plantRoute()) {
      const ex0 = keyExtras();
      const box = el('div.grp.beam-card', { id: 'beamCard' }, el('div.help.small', {
        text: 'Uniform cantilever beam along the elastic axis, clamped at the root; ' + (S.m.surfaces.length
          ? 'the aero planform is the lifting surfaces of the Aero geometry step, so give them this length and chord (the beam runs along x = elastic axis × chord).'
          : 'the aero planform is a rectangle of this length and chord, leading edge at x = 0.') }));
      box.append(el('div.help.small', {},
        el('button.btn.small', { type: 'button', id: 'fillGolandBeam', onclick: () => {
          for (const [key, value] of Object.entries(GOLAND_BEAM_EXAMPLE)) {
            if (!String(S.m.values[key] ?? '').trim()) S.m.values[key] = String(value);
          }
          S.deferBeamMissing = false;
          modelChanged({ form: true });
        } }, 'Fill empty fields with Goland wing values'),
        ' Example only; replace these values for your beam.'));
      for (const key of BEAM_KEYS) {
        const e = byKey[key];
        if (!e || known.has(key)) continue;
        known.add(key);
        box.append(formRow(e.k, BEAM_REQ.includes(key), ex0[key] || {}));
      }
      fs.append(box);
    }
    // ASE only: the loop actuates a control surface (freeplay on an own structure needs a nonlinear element instead)
    if (plantMixed() && !plantRoute() && !hasControls() && !deckControlsUnread() && String(S.m.values.model || '').toLowerCase() === 'ase') {
      fs.append(el('div.help.warn', { id: 'plantNeedsControl' }, 'The loop needs at least one control surface on this structure. ',
        el('button.btn.small.linkish', { type: 'button', onclick: () => hooks.goStep?.('aero') }, 'Add one on Aero geometry')));
    }
    if (kind === 'preset' && S.presetFill?.source) {
      const n = Object.keys(S.presetFill.values || {}).length + Object.keys(S.presetFill.lists || {}).length;
      fs.append(el('div.help.small.preset-note', { id: 'presetNote' },
        `${n} condition${n === 1 ? '' : 's'} filled from the shipped example ${S.presetFill.source.replace(/^configs\//, '')}. `,
        el('button.btn.small', { type: 'button', onclick: () => { dropPresetFill(); S.presetAuto = false; modelChanged({ form: true }); toast('Example conditions cleared; set them on Conditions.'); } }, 'Clear them')));
    }
    if (plantRoute()) {
      const cur = editor.structure();
      fs.append(el('div.hint-row', { id: 'plantInfo' }, el('div.help.one', { text: PLANT_SHORT[cur] || 'Built-in model', title: PLANT_INFO[cur] || '' }), qmark(`${PLANT_INFO[cur] || ''} This job needs no aero geometry, aero panels or interpolation step.`, { title: 'More' })));
    }
  }
  // typical-section plant: its parameters (default = Vasconcellos 2016) are typed here, in the structure step
  const secGroup = r.groups.find((g) => g.name === 'Section plant');
  if (secGroup) {
    const keys = secGroup.keys.filter((k) => !known.has(k.key));
    keys.forEach((k) => known.add(k.key));
    if (plantRoute() && stNow === 'section') {
      const id = 'plant:section';
      const det = el('details.grp', { open: openDef(id, true) });       // the section has no drawing: its parameters are the content
      track(det, id);
      det.append(el('summary', {}, 'Section parameters', changedChip(keys)));
      const inner = el('div');
      for (const k of keys) inner.append(formRow(k, false));
      det.append(inner);
      fs.append(det);
    }
  }
  const ex = keyExtras();
  const sourceSettings = el('div');
  curated(fs, ['structure_file'].filter(() => sourceKind(stNow) === 'file'), 'Structure', ex);
  known.add('units');
  if (UNIT_STRUCTS.includes(stNow)) { fs.append(el('div#unitsCard.units-card')); fillUnitsCard(); }
  // Nastran: the GRID source sits right under the .f06 once it is set or needed (ECHO = NONE runs)
  if (stNow === 'nastran' && (S.m.values.bulk_file || needsBulk())) curated(fs, ['bulk_file'], 'Structure', ex);
  if (stNow === 'nastran') {   // settings the other Nastran input ignores (bulk deck: no .f06 subcase / GRID file; .f06: no deck cards)
    for (const k of nastranDeck() ? ['bulk_file', 'subcase', 'mass_matrix_file', 'mass_matrix_name', 'modal_matrices_file', 'mode_stress_file'] : ['unsupported_cards', 'nastran_corner_thickness', 'spc_set', 'nastran_reduction']) if (!(k in S.m.values)) known.add(k);
    if (staticSolve()) known.add('subcase');           // modal / static: the SUBCASE is the load case, on the Options step
  }
  curated(sourceSettings, structureKeys().filter((k) => k !== 'structure_file'), 'Structure', ex);
  if (sourceSettings.childElementCount) {
    const id = 'structure:settings';
    const group = el('details.adv', { open: openDef(id, structureKeys().some((k) => ess.has(k) && k !== 'structure_file')) },
      el('summary', { text: sourceKind(stNow) === 'file' ? 'Import and modal settings' : 'Structural solver settings' }), sourceSettings);
    track(group, id);
    group.hidden = !!sk && structurePending();          // nothing chosen yet: no solver settings of a default structure
    fs.append(group);
  }
  const sg = r.groups.find((g) => g.name === 'Structure');
  const plateOwned = editor.structure() === 'plate' ? new Set([...PLATE_KEYS, ...PLATE_CARD]) : new Set();
  if (sg) {
    const rem = sg.keys.filter((k) => !plateOwned.has(k.key));
    for (const k of sg.keys) if (plateOwned.has(k.key)) known.add(k.key);
    // a drawn plate, a beam or a built-in example reads no model file (P60): not offered as a "not set" input
    if (sourceKind(stNow) !== 'file' && !('structure_file' in S.m.values)) known.add('structure_file');
    // E, nu and rho belong to material "custom"; with a named material they are offered only when the case gives them
    // (they then overrule the material), not as a second place to set the material
    if (String(S.m.values.material || '').toLowerCase() !== 'custom') for (const k of ['young', 'poisson', 'material_density']) if (!(k in S.m.values)) known.add(k);
    // files that go with imported modes (mass matrix, stresses of the modes, generalized matrices): a group of their own
    const beside = advanced('Files next to the modes', MODE_FILES.map((k) => byKey[k]?.k).filter(Boolean), false);
    if (beside) {
      if (MODE_FILES.some((k) => S.m.values[k])) beside.open = openDef('adv:Files next to the modes', true);
      beside.hidden = !!sk && structurePending(); fs.append(beside);
    }
    const a = advanced('Advanced structure settings', rem, editor.structure() !== 'plate');   // drawn plate: its own card holds what matters
    if (a) { a.hidden = !!sk && structurePending(); fs.append(a); }
  }
  // "Structure model": builder.model_facts of the preview (mass, CG, inertias, mode counts, size, units)
  const facts = !plantRoute() && !structurePending() && !structureFree() && S.pv && pvFresh(false) ? S.pv.structure?.facts : null;
  if (facts) {
    const id = 'structure:facts';
    const body = el('div');
    if (renderModelFacts(body, facts, { builtIn: sourceKind(stNow) === 'preset', typed: ['beam', 'plate'].includes(sourceKind(stNow)) })) {
      const det = el('details.grp.adv.facts-card', { id: 'modelFacts', open: openDef(id, true) }, el('summary', { text: 'Structure model' }), body);
      track(det, id);
      fs.append(det);
    }
  }

  // --- aerodynamics (step 2)
  curated(fsym, ['symmetry'], 'Aerodynamics', { symmetry: { seg: true, label: 'Mirror plane y = 0' } });
  const fixed = fixedMesh();
  // no structure and no surface yet (rigid aero): there is no "auto surface" for the global counts to set ("not set" boxes)
  const noWingYet = !fixed && !S.m.surfaces.length && structureFree() && !editor.structure() && !('nchord' in S.m.values) && !('nspan' in S.m.values);
  // aero_deck: the deck's CAERO cards give the boxes (builder: no auto planform), nchord / nspan are not read
  const deckBoxes = !!String(S.m.values.aero_deck || '').trim() && String(S.m.values.structure || '').toLowerCase() === 'nastran';
  if (S.m.surfaces.length || fixed || noWingYet || deckBoxes) {        // explicit surfaces carry their own panel counts, a built-in mesh has fixed ones: the global keys are ignored
    known.add('nchord'); known.add('nspan');
  }
  curated(fa, AERO_KEYS.filter((k) => k !== 'symmetry' && k !== 'spline' && !flightMoved().includes(k)), 'Aerodynamics', ex);
  // the Mach-box grid is the panel count of that method (CFG-MACHBOX-002 warns on it): with the method, not folded
  // away in "Advanced aero settings" (machbox_nx is parked above for every other method)
  curated(fa, ['machbox_nx'], 'Aerodynamics');
  if (fixed) fa.append(hint('Panel counts are built in', `The aero mesh of ${fixed} is built in, so its panel counts cannot be set here.`));
  else if (noWingYet && modeNow === 'heating' && bodyKeys().length) { /* bodies only: no panels to set */ }
  else if (noWingYet) fa.append(hint('Panels are set per surface', 'Draw a wing on the Aero geometry step; its chordwise and spanwise panel counts are set there.'));
  else if (S.m.surfaces.length) fa.append(hint('Panels are set per surface', `Panel counts are set per surface (Aero geometry step / ${panelStepName()[0]} table).`));
  let bodyBox = null;           // bodies: open when the case has some or asks for zona6; a plain wing gets a closed group
  // bodies: where the method takes them, or where the mode has no method choice but reads the body panel keys itself
  const bodyByMode = modeNow === 'heating' || ((!byKey.aero_method || !amRead) && byKey.body_n_axial && (!('body_n_axial' in mk) || mk.body_n_axial.includes(modeNow)));
  if (bodyByMode || (byKey.aero_method && amRead && ['zona6', 'auto', 'sonic', 'zona7'].includes(amNow) && (byKey.aero_method.k.choices || []).includes('zona6'))) {
    for (const k of bodyKeys()) known.add(k);
    // the body panel options belong with the bodies, not in "Advanced aero settings" next to a second bodies group
    const opts = el('div.body-opts');
    // the method and the thickness of the bodies: once there is a body to apply them to
    const anyBody = bodyKeys().length > 0 || deckBoxes || !!S.pv?.aero?.bodies;
    for (const key of ['body_auto', 'body_method', 'body_thickness', 'body_n_axial', 'body_n_circ']) {
      const e = byKey[key];
      if (!e || known.has(key)) continue;
      if ((key === 'body_method' || key === 'body_thickness') && !anyBody && !(key in S.m.values)) {
        if (S.m.surfaces.length || fixed || S.pv?.aero) known.add(key);       // a wing without a body: nothing to choose, not in "Advanced" either
        continue;
      }
      known.add(key);
      opts.append(formRow(e.k, req.has(key), {}));
    }
    const editorBox = () => bodyEditor(opts.childElementCount ? opts : null, bodyByMode);
    if (amNow === 'zona6' || bodyKeys().length) fa.append(editorBox());
    else {
      const id = 'aero:bodies';
      bodyBox = el('details.grp.adv', { open: openDef(id, false) }, el('summary', {}, 'Fuselage and store bodies'), editorBox());
      track(bodyBox, id);
    }
  }
  curated(fsp, ['spline'], 'Aerodynamics');
  // spline scope: only where it can matter (several lifting surfaces, or already set); one spline per surface
  // or one over all. The choices are the two words of the key's description.
  if (byKey.spline_scope && (S.m.surfaces.length > 1 || preSurfs.length > 1 || (S.pv?.aero?.surfaces || []).length > 1 || 'spline_scope' in S.m.values)) {
    if (!byKey.spline_scope.k.choices) byKey.spline_scope = { ...byKey.spline_scope, k: { ...byKey.spline_scope.k, choices: ['global', 'surface'] } };
    curated(fsp, ['spline_scope'], 'Aerodynamics', { spline_scope: { placeholder: 'automatic', short: 'One spline over all surfaces, or one per surface' } });
  }
  // attachN: what each surface moves with (a table, closed while every surface follows the structure)
  const motionHere = !structureFree() && (attachKeys(S.m.values).length > 0 || (motionNames(preSurfs).length > 1 && !!byKey.spline_scope));
  if (motionHere) {
    const id = 'aero:motion', box = el('details.grp', { open: openDef(id, attachKeys(S.m.values).length > 0) },
      el('summary', {}, 'Motion of each surface'), motionEditor(motionNames(preSurfs)));
    track(box, id);
    fsp.append(box);
  }
  const ag = r.groups.find((g) => AERO_G.includes(g.name));
  if (ag) {
    const isSp = (k) => /spline|interp/i.test(k.key);
    const aeroKeys = ag.keys.filter((k) => !isSp(k) && !flightMoved().includes(k.key) && !MEAS_KEYS.includes(k.key));   // with their rows (Conditions step)
    // supersonic thickness (zona7 / piston only: the per-method rules above already park them otherwise) and the
    // reuse database (corrections, saved / loaded GAF tables, cache): own collapsed groups, not one flat list
    const thick = advanced('Thickness and piston theory', aeroKeys.filter((k) => THICK_KEYS.test(k.key)), true);
    const dbase = advanced('Aero database', aeroKeys.filter((k) => DB_KEYS.test(k.key)), false);
    // the nine AIC-correction settings mean nothing while no correction is chosen: shown when one is (or when set)
    const master = dbase && dbase.querySelector('select[name=aic_correction]');
    if (master) {
      const deps = [...dbase.querySelectorAll('.form-row')].filter((row) => row.querySelector('[name^="aic_correction_"]'));
      const sync = () => {
        const on = !/^(none)?$/i.test(master.value);
        deps.forEach((row) => { row.style.display = on || row.classList.contains('set') ? '' : 'none'; });
      };
      master.addEventListener('change', sync); sync();
    }
    const a = advanced('Advanced aero settings', aeroKeys);
    for (const x of [a, bodyBox, thick, dbase]) if (x) fa.append(x);
    bodyBox = null;
    const b = advanced('Advanced interpolation settings', ag.keys.filter(isSp));
    if (b) fsp.append(b);
  }
  if (bodyBox) fa.append(bodyBox);
  for (const [box, msg] of [[fa, 'This job has no panel settings.'], [fsp, 'This job has no interpolation settings.'], [fsym, 'No symmetry key for this job.']]) {
    if (!box.childElementCount) box.append(el('div.empty-note', { text: msg }));
  }

  // --- analysis (step 3): the keys this method needs first (open), then Flight, route-specific groups, Common last
  const groups0 = r.groups.filter((g) => g.name !== 'Structure' && !AERO_G.includes(g.name)).map((g) => ({ ...g, keys: g.keys.slice() }));
  // Mach (specs: an aero key) is a flight condition: it joins the Flight group here
  // (not for a modal analysis: it has no aerodynamics, a lone "Mach number" there only raised the question what for)
  const moved = String(S.m.values.model || '').toLowerCase() === 'modal' ? []
    : flightMoved().filter((key) => byKey[key] && !known.has(key));
  for (const [gn, ks] of [['Flight', moved.filter((key) => !GAF_TABLE_KEYS.includes(key))], ['GAF table', moved.filter((key) => GAF_TABLE_KEYS.includes(key))]]) {
    if (!ks.length) continue;
    let fg = groups0.find((g) => g.name === gn);
    if (!fg) { fg = { name: gn, keys: [] }; groups0.push(fg); }
    fg.keys.unshift(...ks.map((key) => byKey[key].k));
    for (const key of ks) byKey[key] = { k: byKey[key].k, group: gn };
  }
  // the air density is an either/or of altitude and density: one row pair wherever the first of them is shown
  const airPair = byKey.altitude && byKey.density && !known.has('altitude') && !known.has('density');
  // freeplay on a builder structure: nonlinearity / freeplay_deg / ... only describe the single-hinge shortcut
  // (exactly one hinge control and no nonlinear element; nonlinear_spec.element_specs), so they leave Main
  // settings for their own collapsed group under the element list
  const oneHinge = String(S.m.values.model || '').toLowerCase() === 'freeplay' && !plantRoute()
    ? ['nonlinearity', 'freeplay_deg', 'preload_deg', 'inner_stiffness_ratio', 'initial_deflection_deg'].filter((key) => byKey[key] && !known.has(key)) : [];
  const essKeys = [];
  for (const key of ess) {
    const e = byKey[key];
    if (oneHinge.includes(key)) continue;
    if (e && !known.has(key) && groups0.some((g) => g.name === e.group)) { essKeys.push(e.k); known.add(key); }
    // P38: a field that only means something beside a main one sits next to it (actuator bandwidth and damping)
    // P35: every UVLM method has its angle of attack beside the speed (impulsive had it there, harmonic / gust in a side group)
    const uvlmA = key === 'velocity' && String(S.m.values.model || '').toLowerCase() === 'uvlm' ? ['alpha'] : [];
    for (const w of [...(ESS_WITH[key] || []), ...uvlmA]) {
      const f = byKey[w];
      if (e && known.has(key) && f && !known.has(w) && groups0.some((g) => g.name === f.group)) { essKeys.push(f.k); known.add(w); }
    }
  }
  // modal / static: the SUBCASE (its LOAD and SPC) is the load case: on this step next to the load set, not on Structure
  if (staticSolve() && byKey.subcase && !essKeys.some((k) => k.key === 'subcase')) essKeys.unshift(byKey.subcase.k);
  let airDone = false;
  const rowFor = (k) => {
    if (k.key === 'subcase' && staticSolve()) return formRow(k, false, staticSubcaseOpts());
    if (airPair && (k.key === 'altitude' || k.key === 'density')) {
      if (airDone) return null;
      airDone = true; known.add('altitude'); known.add('density');
      return airRow(byKey.altitude.k, byKey.density.k, req);
    }
    return formRow(k, req.has(k.key), k.key === 'gust_shape' ? { seg: true }
      : ['airfoil', 'deflections'].includes(k.key) ? ex[k.key] : undefined);
  };
  if (essKeys.length) {
    const id = 'essential';
    const det = el('details.grp.essential', { open: openDef(id, true), 'data-group': 'essential' });
    track(det, id);
    det.append(el('summary', {}, 'Main settings', changedChip(essKeys)));
    const inner = el('div');
    for (const k of essKeys) {
      const row = rowFor(k);
      if (row) inner.append(row);
      if (row && k.key === 'mach' && machList().length) {
        inner.append(el('div.help.small.dim', { style: 'grid-column:1 / -1', id: 'machListNote' },
          `The V-g curves are at this Mach number; the flutter boundary is over ${machText()}, set in `,
          el('button.btn.small.linkish', { type: 'button', text: keyLabel('mach_list'), onclick: () => goField('mach_list') }), '.'));
      }
    }
    linksLast(inner);
    det.append(inner);
    rest.append(det);
  }
  let hingeDet = null;
  // without a control surface the shortcut cannot apply: not shown unless the case already sets one of its keys
  // P46: with a nonlinear element in the list the element says where it acts; the shortcut is not a second place
  // to say it (shown only if the case still sets one of its keys, marked as not used)
  const hasEl = Object.keys(S.m.values).some((key) => /^nonlinear\d+$/.test(key));
  if (oneHinge.length && (!hasCtrl || hasEl) && !oneHinge.some((key) => key in S.m.values)) oneHinge.forEach((key) => known.add(key));
  else if (oneHinge.length) {
    const id = 'adv:one-hinge';
    const ks = oneHinge.map((key) => byKey[key].k);
    ks.forEach((k) => known.add(k.key));
    hingeDet = el('details.grp.adv', { open: openDef(id, oneHinge.some((key) => key in S.m.values)), 'data-group': id });
    track(hingeDet, id);
    hingeDet.append(el('summary', {}, 'Single control hinge (instead of an element)', changedChip(ks)));
    const inner = el('div');
    inner.append(hasEl
      ? el('div.help.warn', { style: 'grid-column:1 / -1', text: 'Not used: this case has a nonlinear element above, which says where the freeplay acts. Clear these values or remove the element.' })
      : el('div.help.small.dim', { style: 'grid-column:1 / -1',
        text: 'A shortcut for one freeplay on one control hinge: used only when the case has exactly one control with a hinge DOF and no nonlinear element above. Otherwise add an element.' }));
    for (const k of ks) inner.append(formRow(k, req.has(k.key)));
    hingeDet.append(inner);
  }
  // transient loadN / storeN rows (the route's field_lists): their own open group right after Main settings
  const flSpecs = (r.field_lists || []).filter((s) => !s.modes || s.modes.includes(modeNow));
  for (const s of flSpecs) {
    for (const k of flKeys(s.kind)) known.add(k);
    const id = `fl_${s.kind}`;
    const n = flKeys(s.kind).length;
    const det = el('details.grp', { open: openDef(id, s.kind !== 'store' || n > 0), 'data-group': s.group || id });
    track(det, id);
    det.append(el('summary', {}, flTitle(s.kind), rowsChip(n)));
    det.append(el('div', { style: 'grid-column:1 / -1' }, el('div.help', { text: flHelp(s.kind) }), rowEditor(s.kind, rowsCtx(), { noTitle: true, format: s.format,
      empty: s.kind === 'store' ? 'No further store.' : `No ${flTitle(s.kind) === 'Excitation' ? 'excitation' : 'load'} yet.` })));
    rest.append(det);
  }
  const elsewhere = [...ess].filter((key) => byKey[key] && !essKeys.some((k) => k.key === key));
  if (elsewhere.length) {                              // e.g. modal: everything it needs sits on the Structure step
    // the earlier steps' forms are already built: each key is referred to the step whose form holds it
    const by = {};
    for (const key of elsewhere) {
      const st = fieldRow(key)?.step;
      if (st && st !== 'analysis' && !skippedSteps().has(st)) (by[st] = by[st] || []).push(key);
    }
    // each reference names the setting (not only a step: "Also set on: Structure" did not say what) and is a
    // button to that step (not a dead "see step N" text)
    const parts = Object.entries(by).map(([step, ks]) => {
      const what = ks.map((key) => (key === 'structure' ? (plantRoute() ? 'the built-in model' : 'the structural model') : inSentence(keyLabel(key)))).join(', ');
      return el('span.ref', {},`${what} from `,
        el('button.btn.small.linkish', { type: 'button', onclick: () => goField(ks[0]) }, STEP_NAME(step)));
    });
    if (parts.length) {
      const note = el('div.help.small.dim.elsewhere', {}, 'Uses ', parts.flatMap((p, i) => (i ? ['; ', p] : [p])));
      // P17: the per-mode inputs of "Modes and damping" win over the Structure values; say so where those are named
      const reads = (key) => r.groups.some((g) => g.keys.some((k) => k.key === key)) && methodUsesKey(r, modeNow, key, S.m.values, S.models?.aero_method_keys || {});
      const over = [elsewhere.includes('damping') && reads('mode_damping') ? `${keyLabel('mode_damping')} replaces the damping ratio when set` : '',
        elsewhere.includes('nmodes') && (reads('modes_select') || reads('modes_omit')) ? `${keyLabel('modes_select')} / ${keyLabel('modes_omit').toLowerCase()} pick among the modes` : '']
        .filter(Boolean);
      // one line; the overrides behind "more" (the paragraph ran over four lines of Main settings)
      if (over.length) {
        const more = el('span.logmore-t', { hidden: true, text: ` ${over.map((t) => t[0].toUpperCase() + t.slice(1)).join('. ')}.` });
        const btn = el('button.btn.linkish.logmore', { type: 'button', text: ' more', title: 'Show what overrides these values',
          onclick: () => { more.hidden = false; btn.remove(); } });
        note.append(btn, more);
      }
      const essBox = rest.querySelector('details.grp.essential > div');
      if (essBox) essBox.prepend(note);              // inside Main settings, so the group grid keeps its columns
      else { note.style.gridColumn = '1 / -1'; rest.prepend(note); }
    }
  }
  // the remaining keys in groups named by what they hold, in the order they are usually needed; a group left
  // with one key joins a related one
  const disp = new Map();
  const rn = String(S.m.values.model || '').toLowerCase();
  const taskGroup = TASK_GROUP[`${rn}:${modeNow}`] || TASK_GROUP[rn];
  for (const g of groups0) for (const k of g.keys) {
    if (known.has(k.key)) continue;
    known.add(k.key);
    const name = ((rn !== 'freeplay' && /^nonlinear_/.test(k.key)) || ['nonlinear_residual', 'nonlinear_check_tol'].includes(k.key) ? 'Solver options' : COND_KEY_GROUP[k.key]) || (g.name === 'Other' ? OTHER_KEY_GROUP[k.key] || 'Other settings' : COND_GROUP[g.name] || g.name);
    if (!disp.has(name)) disp.set(name, []);
    disp.get(name).push(k);
  }
  // speed, Mach number and density stand in Main settings: what is left is not "the flight conditions"
  const AIR = new Set(['ground_height', 'speed_of_sound', 'atmosphere_file']);
  const left = disp.get('Flight conditions');
  if (left && !flightMoved().includes('gaf_save') && left.every((k) => AIR.has(k.key))) { disp.delete('Flight conditions'); disp.set('Air and ground', left); }
  const swp = disp.get('Altitude and Mach sweeps'), air = disp.get('Air and ground');
  if (air && swp && swp.length === 1 && swp[0].key === 'isa_delta_temp') { air.push(...swp); disp.delete('Altitude and Mach sweeps'); }
  const wmap = disp.get('Airframe coupling and maps');      // a rotor on its pylon alone: only the speed sweep is left
  if (wmap && wmap.every((k) => k.key === 'rpm_range')) { disp.delete('Airframe coupling and maps'); disp.set('Rotor speed sweep', wmap); }
  const gustKeys = disp.get('Gust');               // what the gust is first, then the numbers of the regulation
  if (gustKeys) { const lead = ['gust_shape', 'gust_psd', 'gust_direction']; gustKeys.sort((a, b) => lead.includes(b.key) - lead.includes(a.key)); }
  for (const [name, keys] of [...disp]) {
    const to = rn === 'freeplay' && name === 'Solver options' ? 'Freeplay' : COND_MERGE[name];   // lag terms: the LCO solver's
    if (keys.length === 1 && to && disp.has(to)) { disp.get(to).push(...keys); disp.delete(name); }
  }
  // a GAF table has no flight (no speed, altitude or speed of sound): what is left there, the ground height, is
  // named by what it is
  const fc = disp.get('Flight conditions');
  if (flightMoved().includes('gaf_save') && fc && fc.every((k) => k.key === 'ground_height')) { disp.delete('Flight conditions'); disp.set('Ground effect', fc); }
  const order = (n) => (n === taskGroup ? -1 : COND_ORDER[n] ?? 1);
  const groups = [...disp].map(([name, keys]) => ({ name, keys })).sort((a, b) => order(a.name) - order(b.name));
  // P24/P56: a method group left with one key ("Motion, gust and wake" holding only Moment reference x) promised
  // settings that are not there: the key joins Main settings
  const LONE_MAIN = new Set(['Applied loads and response', 'Response output', 'Motion, gust and wake', 'Load case', 'Angle of attack']);
  const mainBox = rest.querySelector('details.grp.essential > div');
  // a group whose values this case sets is part of its input (the altitudes of an altitude sweep, the table of a
  // command): it starts open; numerical and output options stay closed, their chip says that something is set
  const STAY_CLOSED = new Set(['Solver options', 'Other settings', 'Output and plots']);
  for (const g of groups) {
    const keys = g.keys;
    if (keys.length === 1 && LONE_MAIN.has(g.name) && mainBox) {
      const row = rowFor(keys[0]);
      const lr = mainBox.querySelector(':scope > .links-row');
      if (row) { if (lr) lr.before(row); else mainBox.append(row); }
      continue;
    }
    const det = el('details.grp', { open: openDef(g.name, g.name === taskGroup || (!STAY_CLOSED.has(g.name) && nChanged(keys) > 0) || keys.some((k) => (req.has(k.key) && !(k.key in S.m.values)) || (k.group && k.key in S.m.values))), 'data-group': g.name });
    track(det, g.name);
    det.append(el('summary', {}, g.name, changedChip(keys)));
    const inner = el('div');
    for (const k of keys) { const row = rowFor(k); if (row) inner.append(row); }
    linksLast(inner);
    det.append(inner);
    // the store and its ejector or loads belong together: before the commands and the control law
    const flAt = g.name === 'Store release' && [...rest.querySelectorAll(':scope > details.grp')].filter((x) => /^(fl_|Transient loads|Stores)/.test(x.dataset.group || ''))[0];
    if (flAt) flAt.after(det); else rest.append(det);
  }
  // freeplay on the typical section: the hinge gap is typed here, so a small sketch of the section sits with it
  const gapRow = sectionPlant() && rest.querySelector('[name="freeplay_deg"]')?.closest('.form-row');
  if (gapRow) { gapRow.before(el('div.sec-mini', { 'aria-label': 'Typical section with the hinge gap' })); updateSectionSketches(); }
  const other0 = Object.keys(S.m.values).filter((k) => !known.has(k) && !isIndexedKey(k)
    && !((known.has('control') || known.has('deflections')) && LINK_RX.test(k)));   // control_linkN: Linked controls editor
  // indexed rows: the generic row editor (cards with typed fields from flaap's row format, see rows.js) for every
  // family that is set or that this route / mode reads, except those with an editor of their own. The ASE loop kinds
  // share one "Sensors, control law, actuators" block. A jig key of a drawn surface is edited on Aero geometry.
  const surfNames = new Set(S.m.surfaces.map((s) => s.name));
  // body_sectionsN / body_gridsN / body_flowN: the section table, spline grids and inlet fields of the body card (Aero panels)
  const DEDICATED = new Set(['surface', 'control', 'control_link', 'station', 'body', 'body_sections', 'body_grids', 'body_flow', 'load', 'store', ...(motionHere ? ['attach'] : [])]);
  const setKinds = new Set();
  const other = [];
  const jigRows = [];
  for (const k of other0) {
    const kind = indexedKind(k);
    if (!kind) { other.push(k); continue; }
    if (isJigKey(k)) { if (!surfNames.has(String(S.m.values[k]).split(',')[0].trim())) jigRows.push(k); continue; }
    if (!DEDICATED.has(kind)) setKinds.add(kind);
  }
  const here = (kind) => ((S.models.indexed_routes || {})[kind] || {})[String(S.m.values.model || '').toLowerCase()]?.includes(modeNow);
  // nonlinearN: the general (FE / modal) freeplay path; a built-in plant has its gap in freeplay_deg, its own actuator and aerodynamics
  // the flight case rows are read only when the cases come from the list (or both); kept rows stay in sight
  const noCases = String(S.m.values.survey_source || '').toLowerCase() === 'vn' && !setKinds.has('flight_case');
  // wing_modeN carry the hub only when the hub support is "wing modes"
  const noWingModes = String(S.m.values.support || '').toLowerCase() !== 'wing_modes' && !setKinds.has('wing_mode');
  const kindsHere = Object.keys(S.models.indexed || {}).filter((kind) => !DEDICATED.has(kind) && !JIG_KINDS.includes(kind) && !(kind === 'flight_case' && noCases) && !(kind === 'wing_mode' && noWingModes)
    && (setKinds.has(kind) || (here(kind) && !(['nonlinear', 'effector', 'aero_derivative'].includes(kind) && plantRoute()))));
  const ASE_KINDS = ['sensor', 'element', 'actuator', 'schedule'];
  const aseKinds = ASE_KINDS.filter((x) => kindsHere.includes(x));
  const showLoop = aseKinds.length && (!plantRoute() || aseKinds.some((x) => setKinds.has(x)));
  const rctx = rowsCtx();
  // P62: rows kept from another task (ASE sensors on a trim case) that this method does not read: closed, said so
  const unusedNote = (what) => el('div.help.small.dim', { style: 'grid-column:1 / -1' },
    `${what} not read by ${taskLabelOf(rn, modeNow)}. They stay in the case (and are written to it); remove them to drop them.`);
  const unusedChip = () => el('span.n', { text: 'not used by this method (kept)' });
  if (showLoop) {
    const id = 'loop';
    const nrow = aseKinds.reduce((n, x) => n + Object.keys(loopValues()).filter((k) => new RegExp(`^${x}\\d+$`).test(k)).length, 0);
    const loopUsed = aseKinds.some((x) => here(x));
    const det = el('details.grp', { open: loopUsed && openDef(id, true), 'data-group': id });
    track(det, id);
    det.append(el('summary', {}, 'Sensors, control law, actuators', loopUsed ? rowsChip(nrow) : unusedChip()));
    if (!loopUsed) det.append(unusedNote('These sensors, control-law and actuator rows are'));
    // aero_deck_ase: the deck's control system (read-only, with a button that copies it into the case); a row of
    // the case replaces all of it, which the warning of the check says beside the editors
    const dl = deckLaw();
    det.append(el('div', { style: 'grid-column:1 / -1' }, lawDroppedNote(), dl ? deckLoopBlock(dl) : loopBlock(rctx, {
      kinds: aseKinds,
      cuts: () => String(S.m.values.loop_cut ?? '').split(/[\s,;]+/).filter(Boolean),
      simple: () => (S.m.values.feedback_gains ? `${keysShown() ? 'feedback_gains' : keyLabel('feedback_gains')} ${String(S.m.values.feedback_gains).replace(/\s+/g, ' ')}` : null),
      // U60: with no element the static gains of Main settings are the control law
      empties: { element: () => (S.m.values.feedback_gains ? `No control-law element: the loop uses Feedback gains ${String(S.m.values.feedback_gains).replace(/\s+/g, ' ')} (Main settings), sensor output times gain. + Element replaces them.` : null) },
    })));
    // the control law is what an ASE case is about: right after the loads it answers, or the flight conditions
    const gs = [...rest.querySelectorAll(':scope > details.grp')];
    const at = rn === 'ase' && loopUsed && (gs.filter((x) => /^(fl_|Transient loads|Stores|Store release)/.test(x.dataset.group || '')).pop()
      || gs.find((x) => x.dataset.group === 'Flight conditions') || gs.find((x) => x.dataset.group === 'essential'));
    if (at) at.after(det); else rest.append(det);
  }
  for (const kind of kindsHere.filter((x) => !(showLoop && ASE_KINDS.includes(x)) && !ASE_KINDS.includes(x))) {
    const id = `idx:${kind}`;
    const n = Object.keys(S.m.values).filter((k) => new RegExp(`^${kind}\\d+$`).test(k)).length;
    // an empty optional list (Variations, ...) starts closed: its title and the + button say enough
    const used = !(kind in (S.models.indexed_routes || {})) || here(kind);
    const det = el('details.grp', { open: used && openDef(id, n > 0 || (kind === 'nonlinear' && rn === 'freeplay')), 'data-group': id });
    track(det, id);
    det.append(el('summary', {}, kindTitle(kind), used ? rowsChip(n) : unusedChip()));
    if (!used) det.append(unusedNote('These rows are'));
    det.append(el('div', { style: 'grid-column:1 / -1' }, rowEditor(kind, rctx, { noTitle: true, ...(ROW_EMPTY[kind] ? { empty: ROW_EMPTY[kind]() } : {}) })));
    if (kind === 'command' && rn === 'transient' && (n || 'actuator' in S.m.values) && byKey.actuator) det.append(el('div', {}, formRow(byKey.actuator.k, n > 0)));
    if (kind === 'aero_derivative' && (n || MEAS_KEYS.some((k) => k in S.m.values))) {
      det.append(el('div.help.small.dim', { style: 'grid-column:1 / -1', text: 'The references below are those of the measurement, for the complete aircraft. Left empty, they are the ones of this run.' }));
      curated(det, MEAS_KEYS, 'Aerodynamics', Object.fromEntries(MEAS_KEYS.map((k) => [k, { placeholder: 'as in this run' }])));
    }
    // a family the job needs (freeplay: at least one element) is shown first, not under "Other settings"
    if (kind === 'nonlinear' && rn !== 'freeplay' && !n) {
      rest.append(det);          // optional in a time response
    } else if (kind === 'nonlinear') {
      rest.prepend(det);
      if (hingeDet) { det.after(hingeDet); hingeDet = null; }
      // P44: an element on a control hinge needs that hinge as an elastic DOF with its mass or inertia: those
      // fields come right after the elements, open, instead of a closed group further down
      const hg = rest.querySelector(':scope > details.grp[data-group="Control-surface hinge"]');
      const onHinge = Object.keys(S.m.values).some((k) => /^nonlinear\d+$/.test(k) && /\bcontrol\s*=/.test(String(S.m.values[k])));
      if (hg && onHinge) { det.after(hg); if (!S.closedGroups.has('Control-surface hinge') && !hg.open) { hg._auto = true; hg.open = true; } }
    } else if (kind === 'command') {
      // the commands are the input of the maneuver; beside applied loads they come after the loads and stores
      const at = [...rest.querySelectorAll(':scope > details.grp')].filter((x) => x.dataset.group === 'essential' || /^(fl_|Transient loads|Stores|Store release)/.test(x.dataset.group || '')).pop();
      if (at) at.after(det); else rest.append(det);
    } else if (['flight_case', 'applied_force', 'control_schedule'].includes(kind)) {
      // the flight cases of a survey, the forces and schedules of a trim are its input: right after Main settings / Trim
      const at = [...rest.querySelectorAll(':scope > details.grp')].filter((x) => ['essential', 'Trim', 'V-n diagram and load survey'].includes(x.dataset.group)
        || /^idx:(flight_case|applied_force|control_schedule)$/.test(x.dataset.group || '')).pop();
      if (at) at.after(det); else rest.append(det);
    } else if (kind === 'wing_mode') {
      // whirl support wing_modes: the modes are the mount the pylon sits on, so their rows follow the Wing-mode mount
      // group (not after Rotors and Output at the bottom), and that group says where they are
      const at = rest.querySelector(':scope > details.grp[data-group="Wing-mode mount"]');
      if (at) {
        at.after(det);
        at.querySelector(':scope > div')?.append(el('div.help.small.dim', { style: 'grid-column:1 / -1' },
          `The wing modes themselves (mass, stiffness, damping, motion at the hub): “${kindTitle(kind)}” right below (${n}).`));
      } else rest.append(det);
    } else rest.append(det);
  }
  if (hingeDet) rest.append(hingeDet);
  // P27: with rotor rows the page-level rotor fields are the defaults of every row (whirl_spec._FIELD_KEY: a field
  // a row leaves empty takes the rotor_* key); said where they stand, so two different rotor masses read right
  const nRotor = Object.keys(S.m.values).filter((k) => /^rotor\d+$/.test(k)).length;
  if (rn === 'whirl' && nRotor) {
    const firstRotorKey = [...rest.querySelectorAll('.form-row [name^="rotor_"]')].map((x) => x.closest('.form-row'))[0];
    const note = () => el('div.help.small.dim.rotor-dflt', { text: `Defaults for the ${nRotor > 1 ? `${nRotor} rotor rows` : 'rotor row'} below`,
      title: 'A row field left empty takes this value; a value in the row wins.' });
    if (firstRotorKey) firstRotorKey.before(note());
    const rg = rest.querySelector(':scope > details.grp[data-group="Rotor"]');
    if (rg) { rg.querySelector(':scope > summary').firstChild.textContent = 'Rotor defaults'; rg.querySelector(':scope > div')?.prepend(note()); }
  }
  if (jigRows.length) {
    const fmtOf = (k) => (S.models.indexed || {})[indexedKind(k)] || '';
    const det = el('details.grp', { open: true, 'data-group': 'idx:jig' }, el('summary', {}, 'Jig rows ', el('span.n', { text: `${jigRows.length} for surfaces not drawn here` })));
    const inner = el('div');
    for (const k of jigRows) {
      const kind = indexedKind(k), sf = String(S.m.values[k]).split(',')[0].trim();
      inner.append(formRow({ key: k, desc: `${kind}N: ${fmtOf(k)}`, type: 'list' }, false, {
        label: `${keyLabel(kind)} ${k.slice(kind.length)}`,
        warnHelp: `Surface "${sf}" is not drawn: use ${[...surfNames].join(' / ') || '(no surfaceN yet)'} or clear the row.` }));
    }
    det.append(inner); rest.append(det);
  }
  if (other.length) {
    const det = el('details.grp', { open: true }, el('summary', {}, 'Other keys ', el('span.n', { text: `${other.length} not used by this model` })));
    const inner = el('div');
    for (const k of other) inner.append(formRow({ key: k, desc: 'not a key of this model (see diagnostics)', type: 'any' }, false));
    det.append(inner); rest.append(det);
  }
  renderOrientCard();
  applyShownWhen();
  arrangeGroups(rest);
  markFields();
  deckTrimFields(rest);
  deckCardPrompt(rest);
}

/** A ZAERO aero deck with ASE (model ase) or GLOADS (gust, continuous) cards that the case does not use yet: one line at
 *  the top of the form offers them (their flight point, control system or turbulence then come from the deck). */
function deckCardPrompt(rest) {
  if (!rest) return;
  rest.querySelector('[data-note="deck-card-prompt"]')?.remove();
  const model = String(S.m.values.model || '').toLowerCase();
  const key = model === 'ase' ? 'aero_deck_ase' : model === 'gust' && effMode() === 'continuous' ? 'aero_deck_gloads' : null;
  if (!key || String(S.m.values[key] ?? '').trim() || deckCardOff(key)) return;
  const ids = deckCardIds(key) || [];
  if (!ids.length) return;
  const kind = DECK_CARD_NAME[key], deckName = String(S.m.values.aero_deck).replace(/\\/g, '/').replace(/^.*\//, '');
  const what = key === 'aero_deck_ase' ? 'its flight points (FLUTTER card) and its control system (ASECONT: sensors, transfer functions, gains, actuators)'
    : 'its flight point (FLUTTER card) and its Dryden turbulence (CGUST)';
  const use = (id) => { S.m.values[key] = String(id); modelChanged({ form: true }); toast(`${keyLabel(key)} set to ${id}: ${kind} ${id === 'auto' ? ids[0] : id} of the deck is used.`); };
  rest.prepend(el('div.card.inherit.deck-card-prompt', { 'data-note': 'deck-card-prompt', style: 'grid-column:1 / -1' },
    el('b', { text: `${deckName} has ${kind} card${ids.length > 1 ? 's' : ''} ${ids.join(', ')}` }),
    el('div', { text: `Not used yet: this case gives its own values. With the ${keyLabel(key)} set, ${what} come from the deck; a value entered here still replaces the deck's.` }),
    el('div.shipped-row', {}, ...ids.slice(0, 6).map((i) => el('button.btn.small', { type: 'button', onclick: () => use(ids.length === 1 ? 'auto' : i) }, `Use ${kind} ${i}`)))));
}

/** aero_deck_ase: the control system of the deck's ASE card, read-only, drawn like the loop of the case. */
function deckLoopBlock(dl) {
  const root = el('div.loop-block', { 'data-loop': '', 'data-deck-law': '' });
  root.append(el('div.rows-head', {}, el('b.rows-title', { text: 'Loop' })), el('div.loop-pic-wrap', {}, loopPicture(loopValues(), { cuts: [] })));
  const card = el('div.card.inherit.deck-law', {},
    el('b', { text: `Control system from ${dl.card} of ${dl.file}` }),
    el('div.help.small', { text: 'The run takes these rows from the deck; they are shown here read-only. A sensor, element, actuator or schedule row of this case replaces the whole control system of the deck, its actuators included: copy the rows into the case to change them.' }));
  const kinds = [['sensor', 'Sensors'], ['element', 'Control law'], ['actuator', 'Actuators'], ['schedule', 'Gain schedules'], ['effector', 'Force effectors']];
  for (const [kind, title] of kinds) {
    const ks = Object.keys(dl.rows).filter((k) => new RegExp(`^${kind}\\d+$`).test(k)).sort((a, b) => Number(a.slice(kind.length)) - Number(b.slice(kind.length)));
    if (!ks.length) continue;
    card.append(el('div.deck-law-kind', {}, el('div', {}, el('b', { text: title })),
      el('ul.deck-law-rows', {}, ks.map((k) => el('li', {}, el('code', { text: `${k}  ${dl.rows[k]}` }))))));
  }
  card.append(el('div.shipped-row', {}, el('button.btn.small', { type: 'button', 'data-act': 'copy-deck-law', onclick: () => {
    Object.assign(S.m.values, dl.rows);
    modelChanged({ form: true });
    toast(`The ${Object.keys(dl.rows).length} rows of ${dl.card} are now rows of this case: edit them here (the deck's control system is no longer read).`);
  } }, 'Copy the rows into the case to edit them')));
  root.append(card);
  return root;
}

/** The check's warning that the case's control-law rows replace the deck's whole control system (CFG-NASTRAN-008),
 *  in the loop editor, with the way back to the deck's rows. */
function lawDroppedNote() {
  const dc = deckCards().find((c) => c.key === 'aero_deck_ase');
  const diag = ((S.lastDiag && S.lastDiag.diagnostics) || []).find((x) => x.code === 'CFG-NASTRAN-008');
  if (!dc || !dc.law_dropped || !diag) return null;      // all the deck's rows copied into the case: nothing is lost
  const mine = Object.keys(S.m.values).filter((k) => LAW_ROW_RX.test(k) || k === 'feedback_gains');
  return el('div.help.warn', { 'data-note': 'law-dropped' }, `${msgWords(diag.message)} `,
    el('button.btn.small', { type: 'button', onclick: () => {
      if (!window.confirm(`Remove the ${mine.length} control-law row${mine.length > 1 ? 's' : ''} of this case (${mine.join(', ')}) and use the control system of ${dc.card}?`)) return;
      for (const k of mine) delete S.m.values[k];
      modelChanged({ form: true });
    } }, `Use the control system of ${dc.card}`));
}

/** aero_deck_trim N: the run takes the trim case from TRIM card N of the deck (trim_routes._deck_trim): load factors,
 *  accelerations, free and fixed variables. Those fields show the card's values (43: n_z 6 of TRIM 1, not the form's
 *  default 1) and stay read-only while empty: a value typed there clashes with the card (or, n_z, is replaced). */
const DECK_TRIM_KEYS = ['nz', 'ny', 'nx', 'roll_accel', 'pitch_accel', 'yaw_accel', 'trim_free', 'trim_fixed'];
function deckTrimFields(rest) {
  const id = String(S.m.values.aero_deck_trim ?? '').trim();
  // the TRIM card id typed in: the form shows that card's values at once (no wait for another redraw)
  const idField = rest && rest.querySelector('[name="aero_deck_trim"]');
  if (idField && !idField.dataset.trimHook) {
    idField.dataset.trimHook = '1';
    idField.addEventListener('change', () => setTimeout(() => { if (!document.activeElement?.closest('#routeForm')) renderForm(); else deckTrimFields($('#routeForm')); }, 0));
  }
  rest && rest.querySelector('.deck-trim-card')?.remove();
  if (!id || !rest || String(S.m.values.model || '').toLowerCase() !== 'trim' || !deckInUse()) return;
  const trims = S.pv && pvFresh(false) ? S.pv.deck_trims : null;
  const t = trims ? trims.find((x) => String(x.trim) === id) : null;
  const deckName = String(S.m.values.aero_deck).replace(/\\/g, '/').replace(/^.*\//, '');
  // a card the deck does not have: nothing comes from it (the check names the ids the deck has)
  if (Array.isArray(trims) && !t) return;
  const idRow = idField && idField.closest('.form-row');
  if (effMode() === 'derivatives') { if (t && idRow) idRow.after(deckTrimDerivCard(t, id, deckName)); return; }
  const shown = (v) => (typeof v === 'number' ? fmt(v, 5) : String(v));
  let first = null;
  for (const k of DECK_TRIM_KEYS) {
    const f = rest.querySelector(`[name="${CSS.escape(k)}"], [data-key="${CSS.escape(k)}"]`);
    const row = f && f.closest('.form-row');
    if (!row) continue;
    const inCard = !!(t && t.keys && k in t.keys && String(t.keys[k]).trim() !== '');
    // n_z is the only one the case may give when the card does not; the others always come from the card
    if (k === 'nz' && t && !inCard) continue;
    first = first || row;
    const word = !t ? `from TRIM ${id} of the deck` : inCard ? `TRIM ${id}: ${shown(t.keys[k])}` : `not in TRIM ${id}`;
    // n_z of the case is replaced by the card's (trim_routes._deck_trim): a value there (the new case's 1 g) is
    // not used, so it is taken out instead of standing beside the card's 6 g
    if (k === 'nz' && inCard && String(S.m.values.nz ?? '').trim() !== '') {
      delete S.m.values.nz;
      if (f.matches('input')) f.value = '';
      setTimeout(() => modelChanged({ form: false }), 0);
    }
    const empty = String(S.m.values[k] ?? '').trim() === '';
    if (f.matches('input, textarea')) {
      f.placeholder = word;
      if (empty) { f.readOnly = true; f.classList.add('from-deck'); }
    }
    if ((inCard || !empty || !t) && !row.querySelector(':scope .deck-trim-note')) row.append(el('div.help.small.dim.deck-trim-note', { style: 'grid-column:1 / -1',
      text: empty ? `Set by TRIM card ${id} of ${deckName} (TRIM card id under Aero deck).`
        : `TRIM card ${id} of ${deckName} sets this: clear the field.` }));
  }
  if (first && t && !rest.querySelector('.deck-trim-card')) {
    const k = t.keys || {};
    const parts = ['nz', 'ny', 'nx'].filter((x) => x in k).map((x) => `${x === 'nz' ? 'n_z' : x === 'ny' ? 'n_y' : 'n_x'} ${shown(k[x])} g`);
    if (k.trim_free) parts.push(`free: ${k.trim_free}`);
    if (k.trim_fixed) parts.push(`fixed: ${k.trim_fixed}`);
    if (k.mach !== undefined) parts.push(`Mach ${shown(k.mach)}`);
    if (typeof k.q_pa === 'number') parts.push(`q ${shown(k.q_pa)} Pa`);
    // CFG-TRIM-018: the card is for another Mach number or q than the case (the trim is solved at the case's); its
    // hint lines are the keys that make them equal (mach, velocity at the case's density)
    const cond = ((S.lastDiag && S.lastDiag.diagnostics) || []).find((x) => x.code === 'CFG-TRIM-018');
    const fix = cond && cond.hint ? String(cond.hint).split('\n').map((x) => /^\s*(mach|velocity)\s+([-\d.eE+]+)/.exec(x)).filter(Boolean) : [];
    first.before(el('div.card.inherit.deck-trim-card', {}, el('b', { text: `Trim case from TRIM ${id} of ${deckName}` }),
      el('div', { text: `${parts.join(' · ')}. Velocity, density and Mach number still come from this case.` }),
      cond ? el('div.help.warn', { text: msgWords(cond.message) }) : null,
      fix.length ? el('button.btn.small', { type: 'button', 'data-act': 'trim-card-conditions',
        title: fix.map((m) => `${keyLabel(m[1])} ${m[2]}`).join(', '),
        onclick: () => { for (const m of fix) S.m.values[m[1]] = m[2]; modelChanged({ form: true }); toast(`Set ${fix.map((m) => `${keyLabel(m[1])} ${m[2]}`).join(', ')} (the Mach number and q of TRIM ${id}).`); } },
      fix.length === 2 ? 'Use Mach and q of the card' : fix[0][1] === 'mach' ? 'Use the Mach number of the card' : 'Use the q of the card') : null,
      (t.unmapped || []).length ? el('div.field-msg.err', { text: `Not mapped: ${t.unmapped.join('; ')}` }) : null));
  }
}

/** mode derivatives with aero_deck_trim: what the TRIM card gives there (its TRIMVAR derivatives, its AELINK set) or
 *  that it gives nothing; the card's trim variables, load factors, Mach number and q are not read in this mode. */
function deckTrimDerivCard(t, id, deckName) {
  const der = (t.derivatives || []).map((r) => String(r));
  const links = Array.isArray(t.links) ? t.links : [];
  const nLinks = Math.floor(links.length / 3);
  const what = [];
  if (der.length) what.push(`${nOf(der.length, 'given derivative row')} (TRIMVAR) that ${der.length === 1 ? 'replaces' : 'replace'} the computed derivatives of ${der.map((r) => (/variable=([^,\s]+)/.exec(r) || [])[1] || '?').join(', ')}`);
  if (nLinks) what.push(`${nOf(nLinks, 'control link')} (AELINK / TRIMLNK): ${Array.from({ length: nLinks }, (_, i) => `${links[3 * i]} = ${links[3 * i + 2]} × ${links[3 * i + 1]}`).join('; ')}`);
  return el('div.card.inherit.deck-trim-card', {}, el('b', { text: `TRIM ${id} of ${deckName} in the derivatives` }),
    el('div', { text: what.length ? `It gives ${what.join(', and ')}. Its trim variables, load factors, Mach number and q are not used here.`
      : 'It gives nothing to the derivatives: the card has no TRIMVAR derivatives and no AELINK set. Its trim variables, load factors, Mach number and q are not used here.' }),
    der.length ? el('ul.deck-law-rows', {}, der.map((r) => el('li', {}, el('code', { text: r })))) : null);
}

/** The groups of the Analysis step in two independent columns: a tall group no longer leaves a hole beside it, as
 *  rows of equal height did. Row editors and the control loop keep the full width and separate the columns above from
 *  those below. A group keeps its column while the job stays the same, so opening one never moves another across.
 *  In one column (narrow window) the groups stand in their original order (CSS: .rf-col has no box, --o orders). */
function arrangeGroups(rest) {
  const job = `${S.m.values.model || ''}:${effMode() || ''}:${S.source || ''}`;
  if (!S.groupCols || S.groupCols.job !== job) S.groupCols = { job, at: new Map() };
  const at = S.groupCols.at;
  const wide = (n) => !n.matches('details.grp') || /^(loop$|idx:)/.test(n.dataset.group || '');
  const size = (n) => 1.5 + (n.open ? [...n.querySelectorAll('.form-row')].filter((r) => { const h = r.closest('[hidden]'); return !(h && n.contains(h)) && r.style.display !== 'none'; }).length + n.querySelectorAll('.row-card input, .row-card select').length / 1.5 : 0);
  let row = null, sums = null;
  [...rest.children].forEach((n, i) => {
    if (wide(n)) { row = null; return; }
    if (!row) {
      row = el('div.rf-row', {}, el('div.rf-col'), el('div.rf-col'));
      sums = [0, 0];
      n.before(row);
    }
    const key = n.dataset.group || n.querySelector('summary')?.textContent || String(i);
    if (!at.has(key)) at.set(key, sums[1] < sums[0] ? 1 : 0);
    const c = at.get(key);
    sums[c] += size(n);
    n.style.setProperty('--o', String(i));
    row.children[c].append(n);
  });
}

function renderOrientCard() {
  const card = $('#orientCard');
  if (!card) return;
  // A06: a plate or beam drawn here is already in the aero frame: no file orientation to fix (kept while a loaded
  // case carries mirror / rotate / shift lines, so they can be seen and undone)
  const fold = card.closest('details');
  const drawn = ['plate', 'beam'].includes(editor.structure()) && !ORIENT_KEYS.some((k) => k in S.m.values);
  if (fold) fold.hidden = drawn;
  if (drawn) return;
  renderOrient(card, S.m, () => modelChanged({ form: false, props: false }), {
    nodes: () => { const p = previewFor3d(); return p && p.structure ? p.structure.nodes : null; },
  });
  updateBadges();
}

// ---- unit system of an imported structure file: chosen here, checked against the bounding box
// (not legacy: its deck is used in its own consistent units and any non-SI unit system is a config error, CFG-UNITS-002)
const UNIT_STRUCTS = ['nastran', 'ansys', 'calculix', 'nastran_pch', 'nastran_op2', 'abaqus'];
// FE files whose unit system the reader cannot know (specs: CFG-UNITS-001): the run is blocked until it is chosen.
const UNITS_ASKED = ['nastran', 'ansys', 'calculix', 'nastran_pch', 'nastran_op2', 'abaqus'];
function unitsMissing() {
  const v = S.m.values;
  return UNITS_ASKED.includes(editor.structure()) && !!String(v.structure_file || '').trim()
    && !String(v.units || '').trim() && v.length_scale === undefined && v.mass_scale === undefined;
}
const UNIT_SYSTEMS = [   // name, label, length_scale (-> m), mass_scale (-> kg)
  ['si', 'm, kg, s (SI)', 1, 1], ['mm_tonne_s', 'mm, tonne, s (N, MPa)', 1e-3, 1e3], ['mm_kg_s', 'mm, kg, s (mN, kPa)', 1e-3, 1],
  ['cm_g_s', 'cm, g, s', 1e-2, 1e-3], ['in_lbf_s', 'in, lbf·s²/in, s', 0.0254, 175.126835], ['ft_slug_s', 'ft, slug, s', 0.3048, 14.5939029],
];
const UNIT_ALIAS = { m: 'si', mks: 'si', m_kg_s: 'si', mm: 'mm_tonne_s', mm_t_s: 'mm_tonne_s', mm_mg_s: 'mm_tonne_s', in: 'in_lbf_s', ft: 'ft_slug_s' };

function setUnits(u) {
  const v = S.m.values;
  if (u) v.units = u; else delete v.units;
  delete v.length_scale; delete v.mass_scale;           // the unit system replaces hand-set scales
  modelChanged({ props: true, tree: true, form: true });
  ensurePreview({ strict: false }).catch(() => {});
}

/** Units card under the model file: unit-system choice + the structure bounding box read in every system. */
function fillUnitsCard() {
  const box = $('#unitsCard');
  if (!box) return;
  const v = S.m.values;
  const raw = v.units ? String(v.units).toLowerCase() : '';
  const cur = UNIT_ALIAS[raw] || raw;
  const custom = !cur && (v.length_scale !== undefined || v.mass_scale !== undefined);
  const sel = el('select', { name: 'units', 'aria-label': 'Unit system of the file' },
    el('option', { value: '', text: custom ? `custom: length_scale ${v.length_scale ?? 1}, mass_scale ${v.mass_scale ?? 1}` : '— not set (read as m, kg, s) —' }),
    UNIT_SYSTEMS.map(([n, lab]) => el('option', { value: n, text: lab, selected: n === cur })));
  sel.addEventListener('change', () => setUnits(sel.value));
  // a build stopped by the deck's constraints (SPC set): its size and material are still read from the deck
  const deckOnly = !(S.pv && S.pv.structure && S.pv.structure.bbox) && S.pvUnits ? S.pvUnits : null;
  const st = S.pv && S.pv.structure && S.pv.structure.bbox ? S.pv.structure : deckOnly ? deckOnly.st : null;
  const fresh = st && (deckOnly ? deckOnly.loose === pvKeys().loose : pvFresh(false));
  const kids = [el('div.form-row', {}, el('label', { text: 'Units of the file' }), sel)];
  if (!st) {
    kids.push(hint('Size appears once the file is read'));
    if (unitsMissing()) kids.push(el('div.err.units-missing', {}, el('b', { text: 'Units not set: the run is blocked until you choose them. ' }),
      'Pick the unit system of the solver run above.',
      el('div', {}, el('button.btn.small', { type: 'button', id: 'unitsConfirmSi', onclick: () => setUnits('si') }, 'The file really is in metres (SI)'))));
  } else {
    const ls = st.length_scale || 1;
    const file = st.bbox.map((x) => x / ls);              // extents in file units
    const big = Math.max(...file);
    const M = Number.isFinite(st.mass_solver) ? st.mass_solver : null;   // GPWG x WTMASS, solver mass units
    // densest MAT1 / MAT2 / MAT8 of a Nastran deck (RHO x WTMASS, E): the only mass-unit check a bulk deck allows
    const mat = st.material && Number.isFinite(st.material.rho_solver) && st.material.rho_solver > 0 ? st.material : null;
    const dims = (f) => file.map((x) => fmt(x * f, 3)).join(' × ');
    // PARAM WTMASS 1/g of the English units (weights in lbf): the deck is in ft (1/32.174) or in (1/386.09)
    const wt = Number.isFinite(st.wtmass) ? st.wtmass : mat && Number.isFinite(mat.wtmass) ? mat.wtmass : 1;
    const eng = Math.abs(wt * 32.174 - 1) < 0.01 ? [0.3048, 'ft', '32.17 ft/s²'] : Math.abs(wt * 386.09 - 1) < 0.01 ? [0.0254, 'in', '386.1 in/s²'] : null;
    // plausibility: aircraft-sized (5 cm .. 150 m) and, with a mass, 0.02 .. 5000 kg per m² of (largest extent)²
    const judge = (l, m) => {
      const L = big * l;
      if (eng && Math.abs(l - eng[0]) > 1e-9) return [false, `PARAM WTMASS ${fmt(wt, 5)} is 1 / g with g = ${eng[2]}: the deck is in ${eng[1]}, with weights in lbf`];
      if (L > 150) return [false, 'too large for an aircraft'];
      if (L < 0.05) return [false, 'too small for an aircraft'];
      if (M !== null) {
        const q = (M * m) / (L * L);
        if (q < 0.02) return [false, `too light: ${fmt(M * m, 3)} kg for ${fmt(L, 3)} m`];
        if (q > 5000) return [false, `too heavy: ${fmt(M * m, 3)} kg for ${fmt(L, 3)} m`];
      }
      if (mat) {
        // structural materials: 50 (balsa, foam cores) .. 25000 kg/m³ (tungsten 19300); E 1 MPa .. 600 GPa
        const r = (mat.rho_solver * m) / (l * l * l), E = (mat.E * m) / l;
        if (r < 50) return [false, `material ${mat.mid} would be ${fmt(r, 3)} kg/m³: too light for a structural material`];
        if (r > 25000) return [false, `material ${mat.mid} would be ${fmt(r, 3)} kg/m³: denser than any metal`];
        // a high E alone is often a deliberate rigid stand-in (E = 1e10 psi = 6.9e13 Pa in MSC's HA145J missile): only an
        // E beyond that range (1e15 Pa) points at the unit; a too-low E (< 1 MPa) always does
        if (E > 0 && (E < 1e6 || E > 1e15)) return [false, `material ${mat.mid} would have E = ${fmt(E, 3)} Pa`];
      }
      return [true, M !== null ? 'size and mass fit an aircraft'
        : mat ? 'aircraft-sized, and the densest material has a plausible density and E'
        : 'aircraft-sized (no mass in the file to check the mass unit)'];
    };
    kids.push(el('div.small', {}, 'Bounding box in the file: ', el('b.mono', { text: file.map((x) => fmt(x, 4)).join(' × ') }), ' (x × y × z, file length units)'));
    if (M !== null) {
      kids.push(el('div.small', {}, st.mass_assembled ? 'Mass of the deck (its mass matrix, as FLAAP assembles it): ' : 'Mass in the file (GPWG): ', el('b.mono', { text: fmt(st.mass_gpwg, 5) }),
        st.wtmass !== 1 ? ` input units × WTMASS ${fmt(st.wtmass, 3)} = ` : ' = ', el('b.mono', { text: fmt(M, 5) }), ' solver mass units'));
    } else if (mat) {
      kids.push(el('div.small', {}, `Densest material in the file: ${mat.card} ${mat.mid}, RHO `, el('b.mono', { text: fmt(mat.rho, 4) }),
        mat.wtmass !== 1 ? ` × WTMASS ${fmt(mat.wtmass, 3)}` : '', mat.E ? [', E ', el('b.mono', { text: fmt(mat.E, 4) })] : '',
        ' (file units): it fixes the mass unit (no weight table is read from a bulk deck).'));
    } else {
      kids.push(el('div.small.dim', { text: editor.structure() === 'nastran' && nastranDeck() ? 'Mass: no weight table is read from a bulk deck, so only the length unit can be checked here.'
        : editor.structure() === 'nastran' ? 'Mass: not in the file (add PARAM,GRDPNT,0 to print the grid point weight table), so only the length unit can be checked.'
        : 'Mass: the file gives no total mass, so only the length unit can be checked.' }));
    }
    const rows = UNIT_SYSTEMS.map(([n, lab, l, m]) => {
      const [ok, why] = judge(l, m);
      const tr = el('tr' + (n === cur ? '.cur' : ''), { title: `use ${lab}: ${why}`, style: { cursor: 'pointer' }, onclick: () => setUnits(n) },
        el('td', { text: lab }), el('td.mono', { text: `${dims(l)} m` }),
        ...(M !== null ? [el('td.mono', { text: `${fmt(M * m, 4)} kg` })] : []),
        ...(M === null && mat ? [el('td.mono', { text: `${fmt((mat.rho_solver * m) / (l * l * l), 4)} kg/m³` })] : []),
        el('td', { text: ok ? '✓' : '✗' }));
      if (!ok) tr.classList.add('dim');
      return tr;
    });
    kids.push(el('table.kv.units-table', {}, el('tr', {}, el('th', { text: 'read as' }), el('th', { text: 'size' }),
      ...(M !== null ? [el('th', { text: 'mass' })] : []), ...(M === null && mat ? [el('th', { text: 'density' })] : []),
      el('th', { text: '' })), rows));
    const plausible = UNIT_SYSTEMS.filter(([, , l, m]) => judge(l, m)[0]).map(([n]) => n);
    const sysNow = cur ? UNIT_SYSTEMS.find(([n]) => n === cur) : null;
    const lsNow = sysNow ? sysNow[2] : (Number(v.length_scale) || 1), msNow = sysNow ? sysNow[3] : (Number(v.mass_scale) || 1);
    const Lnow = big * lsNow;
    const [okNow, whyNow] = judge(lsNow, msNow);
    const massTxt = M !== null ? `, ${fmt(M * msNow, 4)} kg` : '';
    const label = (n) => UNIT_SYSTEMS.find(([k]) => k === n)[1].split(' (')[0];
    // Exactly one plausible system: pick it once per file (the user can still change it); the run stays blocked otherwise.
    const file0 = String(v.structure_file || '');
    if (!cur && !custom && fresh && plausible.length === 1 && S.unitsAutoFor !== file0) {
      S.unitsAutoFor = file0;
      toast(`Units set to ${label(plausible[0])}: the only system in which this structure is aircraft-sized${M !== null ? ' with a plausible mass' : mat ? ' with a plausible material density' : ''}. Change it on the Structure step if that is wrong.`);
      setTimeout(() => setUnits(plausible[0]), 0);
    }
    if (!cur && !custom) {
      kids.push(el('div.err.units-missing', {}, el('b', { text: 'Units not set: the run is blocked until you choose them. ' }),
        `Read as m, kg, s the structure is ${fmt(big, 4)} m${massTxt}. `
        + (plausible.length && !plausible.includes('si') ? `That is not an aircraft: the file is probably in ${plausible.map(label).join(' or ')}. ` : '')
        + 'Click the row of the solver\'s unit system. Wrong units scale the geometry, the masses, k = ωb/V and every flutter speed.',
        el('div', {}, el('button.btn.small', { type: 'button', id: 'unitsConfirmSi', onclick: () => setUnits('si') }, 'The file really is in metres (SI)'))));
    } else if (!okNow) {
      kids.push(el('div.warn', { text: `⚠ With these units the structure is ${fmt(Lnow, 4)} m${massTxt}: ${whyNow} — check the unit system.` }));
    } else {
      kids.push(el('div.ok', { text: `✓ The structure is ${fmt(Lnow, 4)} m (largest extent)${massTxt}.` }));
    }
    if (!fresh) kids.push(hint('From the last preview'));
    if (deckOnly) kids.push(hint('Read from the deck itself: its units do not depend on the SPC set; the model is built once its constraint error is solved'));
    if (M === null && !mat) kids.push(hint('The size only fixes the length unit', 'mm-tonne-s and mm-kg-s differ in mass by 1000: steel density 7.85e-9 in the deck means tonne (forces N, stresses MPa), 7.85e-6 means kg (forces mN, stresses kPa). Nastran: masses × PARAM WTMASS.'));
  }
  clear(box).append(...kids);
}

/** A26: the mirror-plane switch on Aero geometry says when the planform looks like one half of a model (the same
 *  check as Aero panels: all panels on y >= 0, root at y = 0 and held there), with the one-click fix. */
function updateSymNote() {
  const row = $('#formSym [data-key="symmetry"]')?.closest('.form-row');
  if (!row) return;
  // a built-in structure that fixes the symmetry: the switch shows that value, locked, and says why (P61)
  const forced = symForced();
  const choice = forced && deckSymChoice() && !symFixedBy().includes('built-in');
  row.querySelectorAll('button, select, input').forEach((b) => { b.disabled = !!forced && !(choice && b.value !== 'none'); });
  if (forced) {
    row.querySelectorAll('.seg button[value]').forEach((b) => b.classList.toggle('active', b.value === forced));
    const sel = row.querySelector('select'); if (sel) sel.value = forced;
  }
  let fx = row.querySelector(':scope > .sym-fixed');
  if (forced) {
    if (!fx) { fx = el('div.help.sym-fixed'); row.append(fx); }
    fx.textContent = choice ? `The ${S.pv.aero.deck.zaero ? 'ZAERO deck is a half model (AEROZ, XZSYM)' : 'Nastran deck is a half model (SYMXZ)'}: choose the motion, symmetric or antisymmetric.` : `Fixed by the ${symFixedBy()}: ${forced} (${deckSym() && symFixedBy().startsWith('Nastran') ? 'its SYMXZ' : 'its mesh is a half model'}; this setting is not read).`;
  } else if (fx) fx.remove();
  let box = row.nextElementSibling && row.nextElementSibling.classList.contains('sym-half') ? row.nextElementSibling : null;
  // the check needs a preview of the present values: fetched (debounced) while the switch says none on this step
  const symNone = effSym() === 'none';
  if (symNone && curStep === 'aero' && !pvFresh(true) && !S.pvLoading && !pvErrNow()) refetchSym();
  const c = symNone && S.pv && pvFresh(true) && !skippedSteps().has('dlm')
    ? dlmChecks(S.pv, S.m.values, editor.defaults || {}, null, { fixedMesh: fixedMesh() }).find((x) => x.level === 'warn' && x.fix && x.fix.key === 'symmetry')
    : null;
  if (!c) { if (box) box.remove(); return; }
  // the checker already says it at the field (P10): one message, with the one-click answer in it
  const said = row.querySelector(':scope > .field-msg.warn:not(.spacer)');
  if (said) { if (box) box.remove(); symFixInto(said, c.fix); return; }
  if (!box) { box = el('div.field-msg.warn.sym-half'); row.after(box); }   // under the row, not in its label | field grid
  box.replaceChildren('All panels lie on y ≥ 0 and the root is held at y = 0. If this is one half of the aircraft or a wing on a wall, choose symmetric; leave none only for a whole surface in free air. ',
    el('button.btn.small', { type: 'button', onclick: () => applyCheckFix(c.fix) }, 'Set symmetric'));
}

function symFixInto(msg, fix) {
  if (!msg || msg.querySelector('.sym-fix')) return;
  msg.append(' ', el('button.btn.small.sym-fix', { type: 'button', onclick: () => applyCheckFix(fix || { key: 'symmetry', value: 'symmetric' }) }, 'Set symmetric'));
}

/** Symmetry badge, case title in the header. */
function updateBadges() {
  updateSymNote();
  const sym = effSym();
  const b = $('#symBadge');
  b.textContent = `symmetry: ${sym}`;
  b.classList.toggle('on', sym !== 'none');
  $('#caseTitle').textContent = S.m.values.title || (S.source ? S.source.split('/').pop() : 'New case');
  sayCaseFrom();
}

/** Q78: next to the header title, where the case in the editor came from (a run, a saved case, a shipped example);
 *  Q77: a run deleted since it was opened says so here and on the Run page instead of naming a file that is gone. */
const SOURCE_STATE = { src: null, info: null };
function sayCaseFrom() {
  const t = $('#caseTitle');
  if (!t) return;
  let f = $('#caseFrom');
  if (!f) { f = el('span#caseFrom.case-from'); t.after(f); }
  const src = S.source || '';
  const m = /^studio_runs\/([^/]+)\//.exec(src);
  const i = SOURCE_STATE.src === src ? SOURCE_STATE.info : null;
  f.textContent = S.savedAs ? `${S.savedAs.name}, saved ${whenText(S.savedAs.at).replace(/^today /, '')}` : !src ? '' : /^configs\//.test(src) ? `from example ${src.replace(/^configs\//, '').replace(/\/[^/]*$/, '')}`
    : !m ? '' : i && !i.exists ? `from run ${m[1]} (deleted since)` : i && !i.has_output ? `saved case ${m[1]}` : `from run ${m[1]}`;
  f.title = src ? (i && !i.exists ? `${src} was deleted after it was opened; Run or Save writes the case again` : `Opened from ${src}`) : '';
  // U78/U26: edits since the case was opened, saved or run are marked in the header and under the Config text
  const dirty = typeof S.savedText === 'string' && unsavedEdits();
  if (dirty) f.textContent = !f.textContent ? 'not saved' : `${f.textContent} · ${S.savedAs ? 'edited since' : 'edited, not saved'}`;
  if (S.savedAs) f.title = `Saved as studio_runs/${S.savedAs.name}/config_${S.savedAs.name}.txt${dirty ? '; edited since (not saved)' : ''}`;
  f.hidden = !f.textContent;
  const cs = $('#cfgSource');
  if (cs && m && i && !i.exists) cs.textContent = `opened from the run ${m[1]}, deleted since (Run or Save writes the case again)`;
  if (cs) {
    const t = cs.textContent.replace(/ · edited since, not saved$/, '');
    cs.textContent = dirty && /^saved as /.test(t) ? `${t} · edited since, not saved` : t;
  }
}
async function checkSourceGone() {
  const src = S.source || '';
  const m = /^studio_runs\/([^/]+)\//.exec(src);
  if (!m) { SOURCE_STATE.src = src; SOURCE_STATE.info = null; sayCaseFrom(); return; }
  let info;
  try { info = await api.runExists(m[1]); } catch { return; }
  if ((S.source || '') !== src) return;
  SOURCE_STATE.src = src; SOURCE_STATE.info = info;
  sayCaseFrom();
}

/** "Case so far" card on the Analysis step. */
function renderCaseSummary() {
  updateBadges();
  const v = S.m.values;
  const aero = editor.aeroSurfaces();
  let area = 0, boxes = 0;
  for (const s of aero) { const d = pfDerived(s); area += d.area; boxes += d.boxes; }
  const model = String(v.model || '').toLowerCase();
  const r0 = route();
  const dv = (k) => (k in v ? v[k] : r0 && r0.defaults[k] !== undefined ? r0.defaults[k] : '–');
  const sweepTxt = () => { const p = String(dv('velocities')).split(/[\s,;]+/).filter(Boolean);
    return p.length === 3 ? `${p[0]} to ${p[1]} m/s, ${p[2]} points` : `${p.join(', ')} m/s`; };
  // U63: rotors on the elastic airframe: the rotor rows (node, hub offset, mount) are the model, not the pylon keys
  const rotorRows = Object.keys(v).filter((k) => /^rotor\d+$/.test(k)).sort((a, b) => Number(a.slice(5)) - Number(b.slice(5)))
    .map((k) => { const f = Object.fromEntries(String(v[k]).trim().split(/\s+/).map((t) => t.split('=')).filter((p) => p.length === 2));
      const where = f.node ? `node ${f.node}` : f.at ? `at ${f.at}` : 'node ?';
      return [f.name ? `rotor “${f.name}”` : `rotor ${k.slice(5)}`,`${where}${f.hub ? ` · hub offset ${f.hub.replace(/,/g, ', ')} m` : ''}`
        + (f.mount ? ` · mount pitch ${f.mount.split(',')[0]}, yaw ${f.mount.split(',')[1] ?? '?'} N m/rad` : f.in_model === 'false' ? ' · rigidly attached' : ' · in the structural model')]; });
  const rows = model === 'whirl' && effMode() === 'airframe' ? [
    ['analysis', jobLabel('–')],
    ['structure', `${editor.structure() ? (STRUCT_TEXT[editor.structure()] || editor.structure()).replace(/\s*\(.*$/, '') : '–'}${v.structure_file ? ` (${String(v.structure_file).split(/[\\/]/).pop()})` : ''}`],
    ...(rotorRows.length ? rotorRows : [['rotors', 'none yet (add one on the rotor page)']]),
    ['rotor', `${dv('rotor_blades')} blades · R ${dv('rotor_radius')} m · ${dv('rotor_rpm')} rpm (rows may override)`],
    ['speed sweep', sweepTxt()],
  ] : model === 'whirl' ? [                     // no wing structure / panels: summarise the rotor and pylon
    ['analysis', jobLabel('–')],
    ['rotor', `${dv('rotor_blades')} blades · R ${dv('rotor_radius')} m · ${dv('rotor_rpm')} rpm`],
    ['thrust / collective', /^(true|1|yes|on)$/i.test(String(v.in_vacuo ?? '')) ? 'none (in vacuo)'
      : 'rotor_thrust' in v ? `${v.rotor_thrust} N` : 'collective_deg' in v ? `${v.collective_deg} deg`
      : `route default (${effMode() === 'upward' ? '29000' : '0'} N)`],
    ['pivot distance', `${dv('pivot_distance')} m`],
    // support wing_modes: the wing modes carry the hub, the pylon springs are not read (CFG-WHIRL-048)
    String(v.support || '').toLowerCase() === 'wing_modes'
      ? ['hub support', `${Object.keys(v).filter((k) => /^wing_mode\d+$/.test(k)).length} wing modes · pylon mass ${dv('wing_pylon_mass')} kg`]
      : ['pylon stiffness', `pitch ${dv('pylon_pitch_stiffness')}, ${effMode() === 'upward' ? 'roll ' + dv('pylon_roll_stiffness')
      : 'yaw ' + dv('pylon_yaw_stiffness')} N m/rad`],
    // rpm_range: a rotor-speed sweep at the fixed velocity (default 0, hover); velocities is not read then
    String(v.rpm_range ?? '').trim()
      ? ['rotor-speed sweep', (() => { const p = String(v.rpm_range).split(/[\s,;]+/).filter(Boolean);
        return `${p.length === 3 ? `${p[0]} to ${p[1]} rpm, ${p[2]} points` : `${p.join(', ')} rpm`} at ${v.velocity ?? 0} m/s`; })()]
      : ['speed sweep', (() => { const p = String(dv('velocities')).split(/[\s,;]+/).filter(Boolean);
        return p.length === 3 ? `${p[0]} to ${p[1]} m/s, ${p[2]} points` : `${p.join(', ')} m/s`; })()],
  ] : sectionPlant() ? (() => {                      // typical section: no planform, panels or symmetry to summarise
    const pv = (k) => { const x = v[k] ?? plantDefault(k); return x === undefined ? '–' : Array.isArray(x) ? x.join(', ') : String(x); };
    const nset = Object.keys(v).filter((k) => k.startsWith('section_')).length;
    return [
      ['analysis', jobLabel('–')],
      ['structure', `typical section (${nset ? `${nset} value${nset > 1 ? 's' : ''} set` : 'Vasconcellos 2016 values'})`],
      ['semichord b', `${pv('section_b')} m`],
      ['elastic axis / hinge', `a = ${pv('section_a')}, c = ${pv('section_c')} semichords`],
      ['frequencies', `f_h ${pv('section_f_h')}, f_α ${pv('section_f_alpha')}, f_β ${pv('section_f_beta')} Hz`],
      ['speed sweep', (() => { const p = pv('velocities').split(/[\s,;]+/).filter(Boolean);
        return p.length === 3 ? `${p[0]} to ${p[1]} m/s, ${p[2]} points` : `${p.join(', ')} m/s`; })()],
    ];
  })() : [
    ['analysis', jobLabel('–')],
    // P33: a rigid-aero job with its own surfaces never reads the structure (not even the route's default one)
    structureUnused() ? ['structure', `${noStructureText()} · planform from the Aero geometry surfaces`] :
    ['structure', `${editor.structure() ? (STRUCT_TEXT[editor.structure()] || editor.structure()).replace(/\s*\(.*$/, '') : structureFree() ? noStructureText() : '–'}${v.structure_file ? ` (${String(v.structure_file).split(/[\\/]/).pop()})` : ''}`
      + (editor.structure() && structureFree() ? ' · planform only' : '')],
    // the orientation turns the structure: nothing to say without one
    ...(structureUnused() || (structureFree() && !editor.structure()) ? [] : [['orientation', orientSummary(v)]]),
    ['aero surfaces', aero.length ? `${aero.length} · ${boxes} panels · ${fmt(area, 4)} m²`
      : deckInUse() ? `from the aero deck${S.pv?.aero?.surface_names ? `: ${S.pv.aero.surface_names.length}` : ''}`
        : autoPlanform() && editor.structure() ? 'from the structure' : '0'],
    ['controls', (() => { const n = caseControlNames(); return deckControlsUnread() ? (S.pvError ? 'aero deck not read' : 'reading the aero deck…') : n.length ? `${n.length} · ${n.join(', ')}` : '0'; })()],
    ['load stations', String(S.m.stations.length)],
    ['symmetry', deckInUse() && !S.pv?.aero ? 'from the aero deck' : effSym() === 'none' ? 'none (whole surface in free air)' : `${effSym()} half model (mirror plane y = 0)${!symForced() ? '' : deckSymChoice() && S.m.values.symmetry ? `, plane from the ${symFixedBy()}` : `, fixed by the ${symFixedBy()}`}`],
    ['flow direction', '+x (left → right), V∞ along the chord'],
    ...(model === 'ase' ? [['actuators', actuatorSummary()]] : []),   // U59: the actuator the run uses
  ].filter(([a]) => !(skippedSteps().has('aero')     // modal: no panels, controls, stations or flow to report
    && ['aero surfaces', 'controls', 'load stations', 'symmetry', 'flow direction'].includes(a)));
  for (const id of ['#caseSummary', '#jobSummary']) {
    const box = $(id);
    // plain words in sentence case, not config keys (the keys are in the fields, shown with "Config keys")
    const cap = (a) => a.charAt(0).toUpperCase() + a.slice(1);
    if (box) clear(box).append(el('table.kv.plain', {}, rows.map(([a, b]) => el('tr', {}, el('th', { scope: 'row', text: cap(a) }), el('td', { text: b })))));
  }
  renderJob();
}

/** Plate with no surfaceN: the plate planform is the aero surface. */
function isPlant() { return editor.structure() === 'plate' && !S.m.surfaces.length; }

// first clause of a description, never cut after an abbreviation ("incl.", "e.g.") or inside brackets, and never
// cut mid-sentence: a long one loses its bracketed asides instead
const shortHelp = (d) => {
  const first = firstClause(d);
  return first.length > 96 ? first.replace(/\s*\([^()]*\)/g, '').replace(/\s+([,;])/g, '$1') : first;
};

const LINK_RX = /^control_link\d+$/;
const linkKeys = () => Object.keys(S.m.values).filter((x) => LINK_RX.test(x)).sort((a, b) => +a.slice(12) - +b.slice(12));

/** Control inputs of the case: controlN rows, the controls of generated / preset planforms, and control_linkN names. */
function caseControlNames() {
  return [...new Set([...S.m.controls.map((c) => c.name),
    ...[...(editor.generated || []), ...(S.m.surfaces.length ? [] : editor._preset())]
      .flatMap((g) => (g.controls || []).map((c) => c.name)),
    ...linkKeys().map((x) => String(S.m.values[x]).split(',')[0].trim()).filter(Boolean),
    // aero_deck: the AESURF controls of the Nastran deck are on the built mesh only (no surfaceN / controlN)
    ...(S.m.values.aero_deck && S.pv && S.pv.aero && S.pv.aero.control ? Object.keys(S.pv.aero.control) : [])])];
}

/** aero_deck: its control surfaces are known only once the server has read the deck (or not at all, if that failed) */
const deckControlsUnread = () => !!S.m.values.aero_deck && !(S.pv && S.pv.aero);
/** One line for a field that needs a control surface while none is known. */
function noControlsText() {
  if (deckControlsUnread()) return S.pvError ? 'The aero deck could not be read, so its control surfaces are not known.' : 'The control surfaces come from the aero deck; they are listed as soon as it has been read.';
  if (S.m.values.aero_deck) return 'The aero deck has no control surface (AESURF).';
  return 'No control surfaces in this case. Add one on Aero geometry (Control tool) to set it here.';
}

/** control_linkN "name, control, gain, control, gain ..." <-> { name, parts: [{ c, g }], bad } */
function parseLink(s) {
  const t = String(s ?? '').split(',').map((x) => x.trim());
  const n = Math.floor((t.length - 1) / 2);
  const parts = Array.from({ length: n }, (_, i) => ({ c: t[1 + 2 * i], g: Number(t[2 + 2 * i]) }));
  return { name: t[0] || '', parts, bad: t.length < 3 || (t.length - 1) % 2 !== 0 || parts.some((p) => !p.c || !Number.isFinite(p.g)) };
}
const fmtGain = (g) => String(+(+g).toPrecision(6));
const linkText = (L) => [L.name, ...L.parts.flatMap((p) => [p.c, fmtGain(p.g)])].join(', ');
const LEFT_RX = /(^|[_\s-])(l|lh|left)$|_l\d*$|left/i;          // ruddervator1_l, aileron_left, LH flap ...
const routeHas = (key) => { const r = route(); return !!r && r.groups.some((g) => g.keys.some((k) => k.key === key)); };

/** Linked controls (control_linkN) under the control picker: one input that moves several control surfaces, each
 *  with its own direction (trailing edge down / up) and gain -- e.g. pitch = all ruddervators of an imported V-tail,
 *  roll = right aileron down + left aileron up.  The control surfaces' own positive deflection is trailing edge down. */
function linkEditor() {
  const v = S.m.values;
  const links = linkKeys().map((k) => ({ raw: String(v[k]), ...parseLink(v[k]) }));
  const linkNames = links.map((L) => L.name);
  const base = caseControlNames().filter((n) => !linkNames.includes(n));
  const renameRefs = (from, to) => {          // the control picker and the deflections list follow a renamed / removed link
    if (!from || from === to) return;
    if (v.control === from) { if (to) v.control = to; else delete v.control; }
    if (v.deflections !== undefined) {
      const t = String(v.deflections).split(',').map((x) => x.trim());
      const out = [];
      for (let i = 0; i + 1 < t.length; i += 2) if (t[i] !== from || to) out.push(t[i] === from ? to : t[i], t[i + 1]);
      if (out.length) v.deflections = out.join(', '); else delete v.deflections;
    }
  };
  const commit = () => {
    for (const x of linkKeys()) delete v[x];
    links.filter((L) => L.name && (L.bad || L.parts.length)).forEach((L, i) => { v[`control_link${i + 1}`] = L.bad ? L.raw : linkText(L); });
    modelChanged({ tree: false, form: true });          // the picker above lists the new names
  };
  const btn = (text, title, fn, disabled = false) => el('button.btn.small', { type: 'button', text, title, disabled, onclick: fn });

  const card = (L, li) => {
    const choices = [...base, ...linkNames.slice(0, li).filter(Boolean)];     // earlier links can be parts too
    const unused = () => choices.filter((c) => !L.parts.some((p) => p.c === c));
    const name = el('input.link-name', { value: L.name, spellcheck: false, placeholder: 'input name, e.g. pitch', title: 'name of the linked input (choose it as the control surface above)' });
    name.addEventListener('change', () => {
      const old = L.name;
      L.name = name.value.trim().replace(/[,\s]+/g, '_');
      renameRefs(old, L.name);
      if (!L.name) links.splice(li, 1);
      commit();
    });
    const head = el('div.link-head', {}, el('span.link-tag', { title: `control_link${li + 1}` }, `Link ${li + 1}`, el('span.cfgkey', { text: ` control_link${li + 1}` })), name,
      btn('Delete', 'remove this linked input (the control surfaces stay)', () => { renameRefs(L.name, ''); links.splice(li, 1); commit(); }));
    if (L.bad) {                                // unreadable text: let it be fixed as text
      const raw = el('input.link-raw', { value: L.raw, spellcheck: false });
      raw.addEventListener('change', () => { Object.assign(L, { raw: raw.value }, parseLink(raw.value)); commit(); });
      return el('div.link-card', {}, head, el('div.help.warn', { text: 'Not readable as "name, control, gain, control, gain ...": fix the text.' }), raw);
    }
    const rows = L.parts.map((p, pi) => {
      const sel = el('select', { title: 'control surface moved by this input' },
        choices.map((o) => el('option', { value: o, text: o, selected: o === p.c })));
      if (!choices.includes(p.c)) sel.append(el('option', { value: p.c, text: deckControlsUnread() ? p.c : `${p.c} (not defined)`, selected: true }));
      sel.addEventListener('change', () => { p.c = sel.value; commit(); });
      const s = p.g < 0 ? -1 : 1;
      const dir = el('div.seg.link-dir', {}, [[1, '↓ down', 'trailing edge down for a positive input (gain +)'],
        [-1, '↑ up', 'trailing edge up for a positive input (gain −, reversed)']].map(([sg, t, ti]) =>
        el('button' + (s === sg ? '.active' : ''), { type: 'button', text: t, title: ti, onclick: () => { p.g = sg * Math.abs(p.g || 1); commit(); } })));
      const gain = el('input.link-gain', { type: 'number', step: '0.1', min: '0', value: fmtGain(Math.abs(p.g)), title: 'degrees of this surface per degree of the input' });
      gain.addEventListener('change', () => { const a = Math.abs(parseFloat(gain.value)); if (Number.isFinite(a)) { p.g = s * a; commit(); } });
      return el('div.link-row', {}, sel, dir, gain,
        el('button.btn.small.ghost', { type: 'button', text: '✕', title: 'take this surface out of the link', onclick: () => { L.parts.splice(pi, 1); if (!L.parts.length) { renameRefs(L.name, ''); links.splice(li, 1); } commit(); } }));
    });
    const hasLeft = L.parts.some((p) => LEFT_RX.test(p.c)) && L.parts.some((p) => !LEFT_RX.test(p.c));
    const tools = el('div.link-tools', {},
      btn('+ Add surface', 'add one more control surface to this input', () => { L.parts.push({ c: unused()[0], g: 1 }); commit(); }, !unused().length),
      btn('Add all', 'add every control surface not in this input yet (trailing edge down)', () => { for (const c of unused().filter((c) => base.includes(c))) L.parts.push({ c, g: 1 }); commit(); }, !unused().some((c) => base.includes(c))),
      btn('All down', 'every surface trailing edge down (pitch / symmetric)', () => { for (const p of L.parts) p.g = Math.abs(p.g); commit(); }),
      hasLeft ? btn('Left side up', 'right surfaces down, left surfaces (…_l, left) up: roll / antisymmetric', () => { for (const p of L.parts) p.g = (LEFT_RX.test(p.c) ? -1 : 1) * Math.abs(p.g); commit(); }) : null,
      btn('Reverse', 'flip every direction (the input sign is reversed)', () => { for (const p of L.parts) p.g = -p.g; commit(); }));
    const dupl = L.parts.map((p) => p.c).filter((c, i, a) => a.indexOf(c) !== i);
    const warn = !L.name ? 'Give the input a name.'
      : base.includes(L.name) ? `"${L.name}" is already a control surface: choose another name.`
        : linkNames.indexOf(L.name) !== li ? `"${L.name}" is used by another link.`
          : dupl.length ? `${[...new Set(dupl)].join(', ')} appears twice (the gains add up).` : null;
    const preview = L.parts.length ? `+1° ${L.name || '?'} → ` + L.parts.map((p) => `${p.c} ${p.g < 0 ? '↑' : '↓'} ${fmtGain(Math.abs(p.g))}°`).join(', ') : '';
    const cols = rows.length ? el('div.link-row.link-cols', {}, el('span', { text: 'control surface' }),
      el('span', { text: 'trailing edge', title: 'direction of the surface for a positive input' }),
      el('span', { text: 'gain', title: 'degrees of the surface per degree of the input' }), el('span')) : null;
    return el('div.link-card', {}, head, cols, ...rows, tools, warn ? el('div.help.warn', { text: warn }) : null,
      preview ? el('div.link-preview', { text: preview }) : null);
  };

  const suggest = () => ['pitch', 'roll', 'yaw', 'flap', 'speedbrake'].find((n) => !linkNames.includes(n) && !base.includes(n)) || `link${links.length + 1}`;
  const add = btn('+ New linked input', base.length ? 'one input that moves several control surfaces' : S.m.values.aero_deck ? noControlsText() : 'define control surfaces first (Aero geometry step)',
    () => { links.push({ name: suggest(), parts: [{ c: base[0], g: 1 }], bad: false }); commit(); }, !base.length);
  return el('div.links', {},
    el('b.links-title', { text: 'Linked controls' }),
    hint('One input that moves several surfaces', 'One input that moves several control surfaces together, each trailing edge down (↓) or up (↑) '
      + 'with its own gain: e.g. pitch = all ruddervators of a V-tail ↓, roll = right aileron ↓ + left aileron ↑. '
      + (routeHas('control') ? 'Choose the input by name as the control surface above' : 'Deflect the input by name in the deflections list above')
      + '; the surfaces themselves stay available.'),
    ...links.map(card), add);
}

// ---- bodyN: closed 3-D fuselage / store bodies of aero_method auto, zona6 (M < 1), sonic (M = 1), zona7 (M > 1)
const BODY_RX = /^body\d+$/;
// the shapes and their sentences come from the spec (/api/models indexed_choices.body.shape): one source
const bodyShapes = () => choiceOptions(S.models, 'body', 'shape', { ellipsoid: 'ellipsoid', ogive: 'ogive', cylinder: 'cylinder' });
const BODY_SHAPES = { includes: (s) => bodyShapes().some(([v]) => v === s), names: () => bodyShapes().map(([v]) => v) };
const BODY_FIELDS = [['x_nose', 'nose x', 'm'], ['y', 'y', 'm'], ['z', 'z', 'm'], ['length', 'length', 'm'], ['radius', 'max radius', 'm']];
const bodyKeys = () => Object.keys(S.m.values).filter((k) => BODY_RX.test(k)).sort((a, b) => Number(a.slice(4)) - Number(b.slice(4)));
function parseBody(raw) {
  const p = String(raw ?? '').split(',').map((x) => x.trim());
  const nums = p.slice(1, 6).map(Number);
  const shape = (p[6] || 'ellipsoid').toLowerCase();
  const attach = p[7] || '';                              // structural grid the body moves with ('' = not attached)
  const bad = p.length < 6 || p.length > 8 || (attach && !/^(nearest|\d+)$/i.test(attach)) || nums.some((x) => !Number.isFinite(x)) || !BODY_SHAPES.includes(shape);
  return { raw: String(raw ?? ''), bad, name: p[0] || '', x_nose: nums[0], y: nums[1], z: nums[2], length: nums[3], radius: nums[4], shape, attach };
}
const bodyText = (b) => [b.name, ...BODY_FIELDS.map(([f]) => fnum(b[f])), b.shape, ...(b.attach ? [b.attach] : [])].join(', ');

/** A body of ordinary proportions around the first lifting surface (or at the origin). */
function newBody(bodies) {
  const pf = S.m.surfaces[0];
  const L = pf ? Math.max(1, 3 * pf.rc) : 3;
  const used = new Set(bodies.map((b) => b.name));
  let name = 'fuselage';
  for (let i = 2; used.has(name); i++) name = `body${i}`;
  return { name, x_nose: pf ? pf.rle[0] - L / 3 : -1, y: 0, z: 0, length: L, radius: L / 15, shape: 'ellipsoid', bad: false };
}
/** '+ Body' of the model outline: the new body's numbers are on the Aero panels step, which opens. */
function addBody() {
  const keys = bodyKeys();
  const n = keys.length ? Number(keys[keys.length - 1].slice(4)) + 1 : 1;
  S.m.values[`body${n}`] = bodyText(newBody(keys.map((k) => parseBody(S.m.values[k]))));
  modelChanged({ tree: true, form: true });
  if (hooks.goStep) hooks.goStep('dlm');
}
/** Whether this job takes bodyN rows (then the Aero panels step has their editor). */
function readsBodies() {
  const r = route(), mode = effMode();
  if (!r || deckInUse()) return false;
  if (mode === 'heating') return true;
  const mk = r.mode_keys || {};
  const reads = (k) => routeHas(k) && (!(k in mk) || mk[k].includes(mode));
  if (!reads('body_n_axial')) return false;
  return !reads('aero_method') || ['zona6', 'auto', 'sonic', 'zona7'].includes(String(S.m.values.aero_method ?? (r.defaults || {}).aero_method ?? 'auto').toLowerCase());
}
/** Names of the lifting surfaces of the case: the drawn ones, else those of the preset or of the built model. */
function motionNames(preSurfs = []) {
  const own = S.m.surfaces.map((s) => s.name), pv = S.pv?.aero?.surface_names || [];
  if (S.m.values.aero_deck) return [...new Set([...pv, ...own])];
  return own.length ? own : preSurfs.length ? preSurfs.map((s) => s.name) : pv;
}
/** attachN: one line per surface - it follows the structure (spline), moves rigidly with one node, or is at rest. */
function motionEditor(names) {
  const motion = readMotion(S.m.values, names);
  const commit = () => { writeMotion(S.m, names, motion); modelChanged({ tree: false, form: true }); };
  const line = 'display:grid;grid-template-columns:minmax(0,1fr) minmax(0,2.4fr);gap:4px 8px;align-items:center;margin-bottom:6px';
  const nodeBox = (cur, set) => {
    const inp = el('input', { value: cur === 'nearest' ? '' : cur, spellcheck: false, placeholder: 'nearest', title: 'Node number in the structure file. Empty: the node nearest to the surface.', style: 'width:100%' });
    inp.setAttribute('aria-label', 'Node number');
    inp.addEventListener('change', () => {
      const x = inp.value.trim().toLowerCase();
      if (x && !/^(nearest|\d+)$/.test(x)) { inp.value = cur === 'nearest' ? '' : cur; toast('Give a node number, or leave it empty for the nearest node.', true); return; }
      set(x || 'nearest');
    });
    return inp;
  };
  const rows = names.map((n) => {
    const e = motion.of[n], how = !e ? 'spline' : e.grid === 'none' ? 'rest' : 'node';
    const sel = el('select', { 'data-motion': n, style: 'width:100%' },
      ...[['spline', 'follows the structure', 'Interpolated from the structural nodes'],
        ['node', 'rigid with one node', 'The whole surface moves as one piece with a node: fins of a store, a pylon'],
        ['rest', 'at rest', 'Does not move and gives no load to the structure: a fixed root fairing, a tunnel wall piece']]
        .map(([v, t, tip]) => el('option', { value: v, text: t, title: tip, selected: v === how })));
    sel.setAttribute('aria-label', `Motion of ${n}`);
    sel.addEventListener('change', () => {
      if (sel.value === 'spline') delete motion.of[n];
      else motion.of[n] = { grid: sel.value === 'rest' ? 'none' : 'nearest' };
      commit();
    });
    return el('div', { style: line, ...(e ? { 'data-key': e.key } : {}) }, el('span', { text: n, title: n, style: 'overflow:hidden;text-overflow:ellipsis' }), sel,
      ...(how === 'node' ? [el('span.muted', { text: 'Node', style: 'text-align:right' }), nodeBox(e.grid, (g) => { motion.of[n] = { grid: g }; commit(); })] : []));
  });
  const lost = motion.lost.map((x, i) => el('div.help.warn', { 'data-key': x.key },
    x.name ? `No surface is called “${x.name}” (${x.key}). ` : `${x.key} names no surface. `,
    el('button.btn.small', { type: 'button', text: 'Remove', onclick: () => { motion.lost.splice(i, 1); commit(); } })));
  return el('div.links', { id: 'motionEditor' },
    hint('What each lifting surface moves with', 'Follows the structure: the panels are interpolated from the structural nodes. Rigid with one node: the surface moves as one piece with that node. At rest: the surface stays still but the air still feels it. Config key: attach1, attach2, ...'),
    ...lost, ...rows);
}
function bodyEditor(opts = null, methodFree = false) {
  const v = S.m.values;
  const bodies = bodyKeys().map((k) => parseBody(v[k]));
  const commit = () => {
    for (const k of bodyKeys()) delete v[k];
    bodies.forEach((b, i) => { v[`body${i + 1}`] = b.bad ? b.raw : bodyText(b); });
    modelChanged({ tree: false, form: true });
  };
  const btn = (text, title, fn) => el('button.btn.small', { type: 'button', text, title, onclick: fn });
  const grid = 'display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:6px 8px;align-items:end';
  const card = (b, bi) => {
    const name = el('input.link-name', { value: b.name, spellcheck: false, placeholder: 'name, e.g. fuselage', 'data-body-field': 'name' });
    name.addEventListener('change', () => { b.name = name.value.trim().replace(/[,\s]+/g, '_'); commit(); });
    const head = el('div.link-head', {}, el('span.link-tag', { title: `body${bi + 1}` }, `Body ${bi + 1}`, el('span.cfgkey', { text: ` body${bi + 1}` })), name,
      btn('Delete', 'remove this body', () => {
        bodies.splice(bi, 1);
        // body_sectionsN, body_gridsN, ... belong to body N: the rows behind the deleted body move up with it
        const own = Object.keys(v).map((k) => [k, /^(body_[a-z_]+?)(\d+)$/.exec(k)]).filter(([, m]) => m && Number(m[2]) > bi).sort((x, y) => Number(x[1][2]) - Number(y[1][2]));
        for (const [k, m] of own) {
          const n = Number(m[2]), val = v[k];
          delete v[k];
          if (n > bi + 1) v[`${m[1]}${n - 1}`] = val;
        }
        commit();
      }));
    if (b.bad) {
      const raw = el('input.link-raw', { value: b.raw, spellcheck: false });
      raw.addEventListener('change', () => { Object.assign(b, parseBody(raw.value)); commit(); });
      return el('div.link-card', {}, head,
        el('div.help.warn', { text: `Not readable as "name, nose x, y, z, length, max radius [, ${BODY_SHAPES.names().join(' | ')} [, node id | nearest]]": fix the text.` }), raw);
    }
    const fields = BODY_FIELDS.map(([f, label, unit]) => {
      const inp = el('input', { type: 'number', step: 'any', value: fnum(b[f]), 'data-body-field': f, style: 'width:100%' });
      inp.addEventListener('change', () => { const x = parseFloat(inp.value); if (Number.isFinite(x)) { b[f] = x; commit(); } });
      return el('label.small', { style: 'display:flex;flex-direction:column;gap:2px' }, el('span', { text: `${label} [${unit}]` }), inp);
    });
    const shape = el('select', { 'data-body-field': 'shape', style: 'width:100%' },
      bodyShapes().map(([o, t, tip]) => el('option', { value: o, text: t, title: tip || '', selected: o === b.shape })));
    shape.addEventListener('change', () => { b.shape = shape.value; commit(); });
    fields.push(el('label.small', { style: 'display:flex;flex-direction:column;gap:2px' }, el('span', { text: 'nose / tail shape' }), shape));
    const att = el('input', { value: b.attach || '', spellcheck: false, placeholder: 'none', 'data-body-field': 'attach', style: 'width:100%' });
    att.title = 'The structure node this body moves with, as one rigid piece (a store, a pylon, a tip tank): its number in the structure file, or nearest. Empty: it follows the structure nodes inside it, or stays fixed when there are fewer than four.';
    att.addEventListener('change', () => {
      const x = att.value.trim().toLowerCase();
      if (x && !/^(nearest|\d+)$/.test(x)) { att.value = b.attach || ''; toast('Give a node number, nearest, or nothing.', true); return; }
      b.attach = x; commit();
    });
    if (!structureFree() || b.attach) fields.push(el('label.small', { style: 'display:flex;flex-direction:column;gap:2px' }, el('span', { text: 'moves with node' }), att));
    // body_sectionsN / body_gridsN: the section table (profile | circle | ellipse | points, or a file) and the spline grids of this
    // body; without a table the body is the nose / tail shape above, with one the preview and the run both use the table
    const textKey = (stem, field, label, ph, tip) => {
      const key = `${stem}${bi + 1}`;
      const inp = el('input', { value: v[key] ?? '', spellcheck: false, placeholder: ph, 'data-body-field': field, style: 'width:100%' });
      inp.title = tip;
      inp.addEventListener('change', () => { const x = inp.value.trim(); if (x) v[key] = x; else delete v[key]; modelChanged({ tree: false, form: true }); });
      return el('label.small', { style: 'grid-column:1 / -1;display:flex;flex-direction:column;gap:2px' }, el('span', { text: label }, el('span.cfgkey.mono', { text: ` ${key}` })), inp);
    };
    fields.push(textKey('body_sections', 'sections', 'section table (replaces the nose / tail shape)', 'empty = the shape above; e.g. profile, 0, 0, 0.4, 0.25, 3.8, 0.25',
      `${keyLabel('body_sections')}: kind, then numbers: profile x r ... | circle x r ... | ellipse x dy dz ry rz ... | points n x y1..yn z1..zn ...; x from the nose, offsets from the body axis. A file name is read from the case folder.`));
    if (!structureFree() || v[`body_grids${bi + 1}`]) fields.push(textKey('body_grids', 'grids', 'spline grids', 'empty = the structure nodes inside the body; e.g. 1, thru, 10',
      `${keyLabel('body_grids')}: structural grids of the body spline (one grid = rigid attach; "a, thru, b" ranges; none = the body does not move).`));
    if (effMode() !== 'heating' || v[`body_flow${bi + 1}`]) fields.push(textKey('body_flow', 'flow', 'engine inlet and blunt base', 'empty = closed body; e.g. inlet=0.8, area=0.3, x=0, exit=8, base_cp=-0.15',
      `${keyLabel('body_flow')}: inlet = share of the air ahead of the inlet that enters (0 to 1), area = capture area, x and exit = where the air enters and leaves, from the nose; base_cp = pressure coefficient of the blunt base, base_area = its area. The base gives drag only in a trim with the equation along the flight path.`));
    const warn = !b.name ? 'Give the body a name.'
      : !(b.length > 0) || !(b.radius > 0) ? 'Length and radius must be positive.'
        : bodies.findIndex((o) => o.name === b.name) !== bi ? `"${b.name}" is used by another body.` : null;
    return el('div.link-card', {}, head, el('div', { style: grid }, ...fields), warn ? el('div.help.warn', { text: warn }) : null);
  };
  const add = btn('+ Body', 'add a closed 3-D body (fuselage, nacelle, store)', () => { bodies.push(newBody(bodies)); commit(); });
  const am = String(v.aero_method || 'auto').toLowerCase();
  const note = methodFree ? 'This job reads the bodies itself (it has no aero method to choose).' : am === 'auto' ? 'Automatic aero method: the bodies are used at every Mach number, as closed source-panel surfaces below Mach 1 and as line doublets on the body axis from Mach 1 up.'
    : am === 'zona6' ? 'Wing-body panels: wings stay DLM panels; each body is a closed surface of unsteady source panels (Mach below 1).'
      : 'From Mach 1 up each body is a line of doublets on its axis, with panels around it for the lift between wing and body.';
  return el('div.links', { id: 'bodyEditor' },
    el('b.links-title', { text: 'Bodies (fuselage / stores)' }),
    hint('Nose, length and radius of each body', `Axisymmetric bodies along x: nose at (x_nose, y, z), given length and maximum radius. ${note} On a symmetric half model put a centre-line body at y = 0.`),
    !bodies.length && S.m.values.aero_deck && builtBodies() ? el('div.help', { text: `From the aero deck: ${builtBodies().names.join(', ')}. A body added here comes on top of it.` }) : null,
    ...bodies.map(card), add, opts);
}

// ---- loadN / storeN rows of the transient route and of ASE force (served by /api/models routes[*].field_lists, i.e. by
// flaap/launcher/transient_spec.py); the editor is the one of all rows (rows.js, SCHEMAS.load / .store)
const FL_RX = (kind) => new RegExp(`^${kind}(\\d+)$`);
const flKeys = (kind) => Object.keys(S.m.values).filter((k) => FL_RX(kind).test(k));
const flTitle = (kind) => (kind === 'store' ? 'Further stores' : effMode() === 'frequency' ? 'Excitation' : 'Loads');
function flHelp(kind) {
  const m = effMode();
  // P31: transient_spec adds the storeN rows to the store of Main settings (scalar_store), it does not replace it
  if (kind === 'store') return 'More stores, each with its own release time. They are released in addition to the first store (its mass, node and release time are fields of their own).';
  if (m === 'frequency') return 'What shakes the structure at each frequency. Several rows act together, each with its own amplitude and phase.';
  return m === 'eject' ? 'The ejector pulses at the store nodes. They should start at the release time.' : 'Each load is one force or moment over time at one structural node.';
}

/** What the row editors (rows.js) need from the form: the values, the case's names, flaap's defaults and the node preview. */
function rowsCtx() {
  const r = route();
  return {
    values: () => S.m.values,
    changed: (form) => modelChanged({ tree: false, form: !!form }),
    models: () => S.models,
    mode: () => effMode(),
    controls: () => caseControlNames(),
    stations: () => S.m.stations.map((x) => x.name),
    surfaces: () => [...new Set([...S.m.surfaces.map((x) => x.name), ...(editor.generated || []).map((g) => g.name)])],
    plantOutputs: () => plantSensors(),
    dflt: (key) => (r && r.defaults ? r.defaults[key] : undefined),
    nodes: () => { const st = S.pv && S.pv.structure; return st && st.nodes && st.nodes.length ? { pts: st.nodes, ids: st.node_ids || null } : null; },
    needNodes: () => ensurePreview({ strict: false }),
    freeVars: () => String(S.m.values.trim_free ?? '').toLowerCase().split(/[\s,;]+/).filter(Boolean),
    onRows: () => { for (const n of document.querySelectorAll('[data-uvlm]')) n.replaceChildren(...[uvlmNote(n.dataset.uvlm)].filter(Boolean)); },   // U59: notes follow the rows
    nodesNote: () => (pvErrNow() ? `No structure preview: ${pvErrText(S.pvError)}` : plantRoute() ? 'This built-in model has no nodes.' : 'The structure preview is loading.'),
  };
}

/** One-line helper under a form row (CSS cuts it to one line; the full text is its tooltip). */
/** One short line plus a closed "?" with the long text. */
const hint = (short, long, cls = '') => el('div.hint-row' + cls, {}, el('div.help.one', { text: short, title: short }), long ? qmark(typeof long === 'string' ? msgWords(long) : long, { title: 'More' }) : null);
const helpRow = (t) => (t ? el('div.help.one', { text: t, title: t }) : null);
/** Kind of an indexed key (surface, twist, variation, ...) from the patterns /api/models lists, else null. */
function indexedKind(k) {
  for (const name of Object.keys((S.models && S.models.indexed) || {})) if (k.startsWith(name) && /^\d+$/.test(k.slice(name.length))) return name;
  return null;
}
/** Net loads a trim or gust run offers by name: the load stations (the wing root when the case has none), and the hinge
 *  moment of each control for the trim constraints. The automatic span cuts are typed under "Edit as text". */
function stationLoadNames(key) {
  const st = S.m.stations.length ? S.m.stations.map((x) => x.name) : ['root'];
  return [...st.flatMap((n) => ['Fz', 'Mx', 'My'].map((c) => `${n}.${c}`)),
    ...(key === 'trim_constraints' || key === 'trim_load_weights' ? caseControlNames().map((c) => `${c}.hinge`) : [])];
}

/** Variables a control can follow (trim_links): the ones the symmetry of the model has, and the controls. */
const appliedForceNames = () => Object.keys(S.m.values).filter((k) => /^applied_force\d+$/.test(k))
  .map((k) => (/(?:^|\s)name\s*=\s*([^\s,]+)/.exec(String(S.m.values[k])) || [])[1]).filter(Boolean);
function trimVariableNames({ free = false, key: k0 = '' } = {}) {
  const sym = String(effSym() || 'none').toLowerCase();
  // trim_free: the load factor / angular acceleration of a rigid-body equation can be solved for too
  const axes = String(S.m.values.rigid_body_axes || '').toLowerCase().split(/[\s,]+/).filter(Boolean);
  const acc = free ? [['plunge', 'nz'], ['lateral', 'ny'], ['surge', 'nx'], ['pitch', 'pitch_accel'], ['roll', 'roll_accel'], ['yaw', 'yaw_accel']]
    .filter(([a, n]) => axes.includes(a) && !(n in S.m.values)).map(([, n]) => n) : [];
  return [...new Set([...(sym === 'antisymmetric' ? [] : ['alpha', 'pitch_rate']), ...(sym === 'symmetric' ? [] : ['beta', 'roll_rate', 'yaw_rate']),
    ...caseControlNames(), ...acc, ...(free || k0 === 'trim_fixed' ? appliedForceNames() : [])])];
}

/** A key that names things defined elsewhere in the case (/api/models refers_to + value_form + columns): ticks for a
 *  list of controls, one box per control / sensor for values_per, a small table for pairs / triples. Writes the
 *  config text through set(text). Returns { box, odd } (odd: the current text does not fit the picker) or null. */
function refPicker(k, cur, set, label) {
  const split = (s) => String(s ?? '').split(/[,;]/).map((x) => x.trim()).filter(Boolean);
  const v = S.m.values;
  const names = k.refers_to === 'controls' ? caseControlNames() : k.refers_to === 'sensors' ? plantSensors()
    : k.refers_to === 'surfaces' ? S.m.surfaces.map((s) => s.name) : k.refers_to === 'station_loads' ? stationLoadNames(k.key)
    : k.refers_to === 'trim_variables' ? trimVariableNames({ free: k.key === 'trim_free', key: k.key }) : [];
  const vf = k.value_form;
  if (vf === 'list' && names.length) {
    // station loads: the config parser does not keep the case of list values (root.mx = root.Mx)
    const same = (x) => (['station_loads', 'trim_variables'].includes(k.refers_to) ? names.find((n) => n.toLowerCase() === x.toLowerCase()) || x : x);
    const on = new Set(String(cur ?? '').trim().toLowerCase() === 'all' ? names : split(cur).map(same));
    const boxes = names.map((n) => el('input', { type: 'checkbox', value: n, checked: on.has(n) }));
    const box = el('div.multi-pick', { role: 'group', 'aria-label': label, 'data-key': k.key }, names.map((n, i) => el('label.chk', {}, boxes[i], ` ${n}`)));
    box.addEventListener('change', () => set(boxes.filter((b) => b.checked).map((b) => b.value).join(', ')));
    return { box, noText: true, odd: split(cur).some((n) => n.toLowerCase() !== 'all' && !names.includes(same(n))) };
  }
  if (vf === 'values_per') {
    // the order is the one of the list the values belong to: hinged controls (hinge_dof) or the plant's sensors
    let order = [];
    if (k.refers_to === 'controls') { const h = String(v.hinge_dof ?? '').trim(); order = h.toLowerCase() === 'all' ? names : split(h); }
    else if (k.refers_to === 'sensors') order = 'sensors' in v ? split(v.sensors) : names;
    if (!order.length) return null;
    const vals = split(cur);
    const ins = order.map((n, i) => el('input', { type: 'text', inputmode: 'decimal', spellcheck: false, value: vals.length === order.length ? vals[i] : '', 'aria-label': `${label} of ${n}` }));
    // P38: the built-in plants' sensors in words, each gain with its unit (flap command in rad per sensor unit) and the law
    const sw = k.refers_to === 'sensors' && plantRoute() ? order.map((n) => SENSOR_WORDS[n]) : [];
    const box = el('div.per-name' + (sw.some(Boolean) ? '.units' : ''), { 'data-key': k.key }, order.map((n, i) => el('label.rng', { title: sw[i] ? sw[i][2] : null },
      el('span.rl', { text: sw[i] ? `${sw[i][0]}, rad per ${sw[i][1]}` : n }), ins[i])));
    if (sw.length && sw.every(Boolean)) {
      box.append(el('div.help.small.dim.one', { style: 'grid-column:1 / -1',
        text: 'Flap command [rad] = Σ gain × reading',
        title: 'Static output feedback: one flap actuator, one gain per ticked sensor in the order above; the command goes through the actuator (bandwidth, damping) to the flap.' }));
    }
    // U93: each box takes one number (numfield.js); text is refused at its box and nothing is written
    for (const x of ins) x.addEventListener('input', () => { if (BAD.has(x) && !numberNeed(x.value)) clearBad(x); });
    box.addEventListener('change', () => {
      let bad = false;
      ins.forEach((x, i) => { const need = numberNeed(x.value); if (need) { bad = true; flagBad(x, { label: x.getAttribute('aria-label'), need, key: k.key, host: box, kept: keptWords(vals.length === order.length ? vals[i] : '') }); } else clearBad(x); });
      if (bad) return;
      const t = ins.map((x) => x.value.trim());
      // an untouched (all empty) set writes nothing; a partly filled one writes what is there and the check names the gap
      set(t.every((x) => x === '') ? '' : t.map((x) => x || '0').join(', '));
    });
    return { box, noText: true, odd: vals.length > 0 && vals.length !== order.length };
  }
  if ((vf === 'pairs' || vf === 'triples') && Array.isArray(k.columns) && k.columns.length >= 2) {
    const nc = k.columns.length, baseNames = names, trimLimits = String(S.m.values.model || '').toLowerCase() === 'trim';
    const f = split(cur);
    const rows = [];
    for (let i = 0; i + nc <= f.length; i += nc) rows.push(f.slice(i, i + nc));
    // nothing to name yet (no control surface in the case) and nothing written: one line, not an empty table + Row
    if (!f.length && !names.length && k.columns.some((c) => c.refers_to)) {
      const what = k.refers_to === 'sensors' ? 'sensors' : k.refers_to === 'surfaces' ? 'lifting surfaces' : 'control surfaces';
      return { box: el('div.help.small.dim.pair-none', { 'data-key': k.key,
        text: what === 'control surfaces' ? noControlsText() : `No ${what} in this case.` }), odd: false };
    }
    const tbody = el('tbody');
    const write = () => {
      const out = [];
      // number cells: text is refused at its cell (numfield.js) and the table is not written until corrected
      const bad = [...tbody.querySelectorAll('input')].filter((x) => { const need = numberNeed(x.value); if (need) flagBad(x, { label: `${label}: ${x.getAttribute('aria-label').replace(/ in .*$/, '')}`, need, key: k.key, kept: 'the table as it was' }); else clearBad(x); return need; });
      if (bad.length) return;
      for (const tr of tbody.children) {
        const cells = [...tr.querySelectorAll('select, input')].map((x) => x.value.trim());
        if (!cells[0] || cells.slice(1).every((x) => x === '')) continue;     // an untouched new row is not written (and not an error)
        out.push(...cells.map((x) => x || '0'));
      }
      set(out.join(', '));
    };
    const addRow = (r = []) => {
      const cells = k.columns.map((c, j) => {
        if (c.refers_to) {
          // limits: any variable of a trim (also the size of an applied force); a maneuver limits its pitch control only
          const names = c.refers_to !== 'trim_variables' || !trimLimits && k.key === 'control_limits' ? baseNames
            : [...trimVariableNames(), ...(k.key === 'control_limits' ? appliedForceNames() : [])];
          const s = el('select', { 'aria-label': c.name }, el('option', { value: '', text: names.length ? '(choose)' : '(none defined)' }),
            names.map((n) => el('option', { value: n, text: n, selected: r[j] === n })));
          const alike = r[j] && !names.includes(r[j]) && names.find((n) => n.toLowerCase() === String(r[j]).toLowerCase());
          if (alike) s.value = alike;
          else if (r[j] && !names.includes(r[j])) {
            // an element result (element110.sa1) is a name of the run's element table: typed as text, not in the list
            const known = deckControlsUnread() || (k.refers_to === 'station_loads' && /^element\d+\.\w+$/i.test(r[j]));
            s.append(el('option', { value: r[j], text: known ? r[j] : `${r[j]} (not defined)`, selected: true }));
          }
          s.title = s.value;
          s.addEventListener('change', () => { s.title = s.value; });
          return el('td', {}, s);
        }
        // the unit sits in the column head, once, so the cells keep room for the numbers ("20.0" was cut to "20.(")
        return el('td', {}, el('input', { type: 'text', inputmode: 'decimal', spellcheck: false, value: r[j] ?? '', 'aria-label': `${c.name}${c.unit ? ` in ${c.unit}` : ''}` }));
      });
      const del = el('button.btn.small.ghost', { type: 'button', title: 'Remove this row', 'aria-label': 'Remove this row', text: '×' });
      del.addEventListener('click', () => { tr.remove(); write(); });
      const tr = el('tr', {}, cells, el('td', {}, del));
      tbody.append(tr);
      return tr;
    };
    rows.forEach((r) => addRow(r));
    const add = el('button.btn.small', { type: 'button', text: '+ Row' });
    add.addEventListener('click', () => { const tr = addRow(); tr.querySelector('select, input')?.focus(); });
    const head = (c) => (c.name === 'Variable' && !trimLimits ? 'Control' : c.name) + (c.unit ? ` [${c.unit}]` : '');
    const table = el('table.pair-table' + (k.refers_to === 'station_loads' ? '.names-long' : ''), { 'data-key': k.key }, el('thead', {}, el('tr', {}, k.columns.map((c) => el('th', { text: head(c) })), el('th'))), tbody);
    table.addEventListener('change', write);
    return { box: el('div.pair-field', {}, table, add), odd: f.length % nc !== 0 };
  }
  return null;
}

/** One config key as a form row: friendly label + key, control with unit, one-line help (full text in the tooltip).
 *  opts: { ctrl } custom control element, { seg } segmented choice buttons, { after } extra work after a commit. */
/** What a chosen value does, under its control: one line in the open (the rule of the step panels, HELP_MAX).
 *  A longer sentence shows its head ("Half model, mirrored about the y = 0 plane") with the rest behind "more",
 *  or, without a short head, "What auto does" / "What it does" with the sentence behind it (a closed disclosure);
 *  never cut mid-word. The whole sentence is also the tooltip. */
function sayChoice(node, t) {
  t = msgWords(String(t || '').trim());       // "as tsd_nx / tsd_ny": keys by their labels
  node.title = t; node.hidden = !t;
  if (t.length <= HELP_MAX) { node.textContent = t; return; }
  const lead = (/^(Auto|If empty|If left empty): /.exec(t) || [])[1];
  const auto = lead === 'Auto';
  let head = '';
  const i = t.indexOf(': ', lead ? lead.length + 2 : 1);
  if (i >= 12 && i <= HELP_MAX) head = t.slice(0, i);
  else { const fc = firstClause(t); if (fc.length <= HELP_MAX && fc.length < t.length - 2) head = fc; }
  const rest = head ? t.slice(head.length).replace(/^[.:;,]?\s*/, '') : lead ? t.slice(lead.length + 2).replace(/^\w/, (c) => c.toUpperCase()) : t;
  node.replaceChildren(el('details.choice-more', {}, el('summary', {}, head ? `${head.replace(/[.:;,]$/, '')} ` : '',
    el('span.more', { text: head ? 'more' :auto ? 'What auto does' : lead ? 'If left empty' : 'What it does' })), el('span', { text: rest })));
}

/** young / poisson / material_density left empty: the value of the chosen material (builder.MATERIALS via /api/models). */
function matDefault(key) {
  const i = { young: 0, poisson: 1, material_density: 2 }[key];
  if (i === undefined) return undefined;
  const name = String(S.m.values.material || 'aluminum').toLowerCase();
  const t = (S.models?.materials || {})[name];
  if (!t) return undefined;
  const x = t[i];
  return `${i === 0 ? `${R6(x / 1e9)}e9` : String(x)} (${name})`;   // the field is in Pa: 71e9, typed the same way
}

/** P35: UVLM harmonic motion: the pitch axis and the length in k (vlm_routes._unsteady: Kinematics(x_ref),
 *  w = k U / bref, bref default MAC / 2), stated at the fields that decide them. */
function uvlmNote(key) {
  const v = S.m.values;
  if (key === 'actuator_frequency' || key === 'actuator_damping') return actNote(key);
  if (key === 'feedback_gains') {          // U62: control-law elements replace the static gains (CFG-ASE-022)
    const els = Object.keys(v).filter((k) => /^element\d+$/.test(k)).map((k) => String(v[k]).split(',')[0].trim() || k);
    return els.length ? el('div.help.warn', { text: `Not used: the control-law element${els.length > 1 ? 's' : ''} below (${els.join(', ')}) give${els.length > 1 ? '' : 's'} the control law.` }) : null;
  }
  if (String(v.model || '').toLowerCase() !== 'uvlm' || effMode() !== 'harmonic') return null;
  const b = v.bref !== undefined && v.bref !== '' ? `${v.bref} m` : 'half the mean aerodynamic chord';
  const t = key === 'pitch_amplitude_deg' ? 'Pitch about the axis at Moment reference x (on this page).'
    : key === 'x_ref' ? 'Also the pitch axis of the motion.'
      : key === 'reduced_frequency' ? `k = ω b / V with b = Reference semi-chord (Aero panels): ${b}.` : '';
  // U69: an end time (often kept from the impulsive start) sets the run length and Number of cycles is then not used
  if ((key === 't_end' || key === 'ncycles') && String(v.t_end ?? '').trim() !== '') {
    // the cycles it covers are in the check under Simulation end time (CFG-UVLM-005): not repeated here
    const nc = Number(v.ncycles) || 4;
    const txt = key === 't_end' ? `Sets the run length; Number of cycles (${nc}) is not used. `
      : `Not used: Simulation end time ${v.t_end} s sets the run length. `;
    return el('div.help.small.dim', {}, txt,
      el('button.btn.small.ghost', { type: 'button', title: `Clears Simulation end time, so the run takes ${nc} cycles of the motion`,
        onclick: () => { delete v.t_end; modelChanged({ form: true }); } }, 'Clear the end time'));
  }
  return t ? el('div.help.small.dim', { text: t }) : null;
}

/** The case's actuatorN rows: control, order, own bandwidth / damping (blank when the row gives none). */
function actuatorRows() {
  const v = loopValues();               // the deck's ASE rows while they are in use (aero_deck_ase)
  return Object.keys(v).filter((k) => /^actuator\d+$/.test(k)).sort((a, b) => Number(a.slice(8)) - Number(b.slice(8)))
    .map((k) => { const p = String(v[k]).split(',').map((x) => x.trim()); const o = p[1] || '2';
      return { control: p[0] || '?', order: o, f: o === 'tf' ? null : p[2] || '', z: o === '2' || o === '3' ? p[3] || '' : null }; });
}
/** U59: the actuator the run uses, per control (Case so far): a row's own values, else the Main-settings ones. */
function actuatorSummary() {
  const v = S.m.values, r0 = route();
  const fd = v.actuator_frequency ?? r0?.defaults?.actuator_frequency ?? 20, zd = v.actuator_damping ?? r0?.defaults?.actuator_damping ?? 0.7;
  const rows = actuatorRows();
  const ord = { 1: '1st-order lag', 2: '2nd order', 3: '2nd order + lag', tf: 'transfer function' };
  const one = (a) => `${a.control}: ${ord[a.order] || a.order}${a.f !== null ? `, ${a.f || fd} Hz` : ''}${a.z !== null ? `, ζ ${a.z || zd}` : ''}`;
  const free = caseControlNames().filter((c) => !rows.some((a) => a.control === c));
  return [...rows.map(one), ...(free.length ? [`${free.join(', ')}: 2nd order, ${fd} Hz, ζ ${zd}`] : [])].join(' · ') || `2nd order, ${fd} Hz, ζ ${zd}`;
}
/** Main-settings values that the rows of the sensor / control-law / actuator list can replace: left empty, such a
 *  field is not shown while the rows give everything (a value typed there stays, with its "Not used" note). */
const ROW_REPLACED = new Set(['actuator_frequency', 'actuator_damping', 'feedback_gains']);
function replacedByRows(key) {
  if (key === 'feedback_gains') return Object.keys(S.m.values).some((k) => /^element\d+$/.test(k));
  if (!ROW_REPLACED.has(key)) return false;
  const rows = actuatorRows();
  return rows.length > 0 && !rows.some((a) => (key === 'actuator_frequency' ? a.f : a.z) === '')
    && !caseControlNames().some((c) => !rows.some((a) => a.control === c));
}
/** U59: Main-settings actuator bandwidth / damping next to actuator rows: say whom they still serve, so the page
 *  never shows two values for one actuator without saying which one runs. */
function actNote(key) {
  const rows = actuatorRows();
  if (!rows.length) return null;
  const fq = key === 'actuator_frequency';
  const own = rows.filter((a) => (fq ? a.f : a.z)), lack = rows.filter((a) => (fq ? a.f === '' : a.z === ''));
  const free = caseControlNames().filter((c) => !rows.some((a) => a.control === c));
  const ownTxt = own.map((a) => `${a.control} ${fq ? `${a.f} Hz` : `ζ ${a.z}`}`).join(', ');
  const users = [...lack.map((a) => a.control), ...free];
  if (!users.length) return el('div.help.warn', { text: `Not used: the actuator row${rows.length > 1 ? 's' : ''} below give${rows.length > 1 ? '' : 's'} ${ownTxt} (Actuators list).` });
  return el('div.help.small.dim', { text: `Used for ${users.join(', ')} (no value of ${users.length > 1 ? 'their' : 'its'} own)${ownTxt ? `; the row values below win: ${ownTxt}` : ''}.` });
}

/** A field's label as its row shows it: the legacy deck's structure_file row reads "Deck folder", not "Model file". */
function fieldLabel(key) {
  return key === 'structure_file' && String(S.m.values.structure || '').toLowerCase() === 'legacy' ? 'Deck folder' : keyLabel(key);
}
/** A method that needs the flight speed, given the Mach number and no speed: the run takes V = M a (specs
 *  _velocity_from_mach, CFG-FLIGHT-005), a from speed_of_sound or the standard atmosphere at the altitude (0 when
 *  neither altitude nor density is given). {V, a, M} or null (no Mach, a speed given, or a density alone). */
function machVelocity() {
  const v = S.m.values, r = route();
  const need = r && (r.required_by_mode[effMode()] || []).includes('velocity');
  const M = Number(v.mach);
  if (!need || !(M > 0) || String(v.velocity ?? '').trim() !== '' || !String(v.mach ?? '').trim()) return null;
  let a = Number(v.speed_of_sound);
  if (!(a > 0)) {
    if (String(v.density ?? '').trim() !== '' && String(v.altitude ?? '').trim() === '') return null;
    const h = Number(v.altitude) || 0, dT = Number(v.isa_delta_temp) || 0;
    const T = (h < 11000 ? 288.15 - 0.0065 * h : 216.65) + dT;
    a = Math.sqrt(1.4 * 287.05287 * T);
  }
  return { V: M * a, a, M };
}
function formRow(k, required, opts = {}) {
  const v = S.m.values;
  const cur = v[k.key];
  const label = opts.label || k.label_here || keyLabel(k.key);
  const { unit, format } = unitSplit(keyUnit(k.key));   // short unit in its own column, a format hint as placeholder
  let ctrl = opts.ctrl;
  const commit = (val) => {
    const s = String(val ?? '').trim();
    if (s === '') delete v[k.key]; else v[k.key] = s;
    rowEl.classList.toggle('set', s !== '');
    const structural = ['structure', 'structure_file', 'symmetry', 'nchord', 'nspan', 'clamp', ...PLATE_KEYS].includes(k.key);
    // U43: the gust shape changes what Gust velocity offers (a sharp gust has no CS-25 automatic value)
    modelChanged({ props: structural, tree: structural, ...(k.key === 'gust_shape' ? { form: true } : {}) });
    if (structural && ['structure', 'structure_file', 'symmetry'].includes(k.key)) renderOrientCard();
    if (structural && k.key === 'structure') { editor.fit(); }
    if (opts.after) opts.after(s);
    applyShownWhen();
    refreshChips();
    for (const n of document.querySelectorAll('[data-uvlm]')) n.replaceChildren(...[uvlmNote(n.dataset.uvlm)].filter(Boolean));   // U69: notes follow the values
    // an empty Total plunging mass is the wing mass (plantDefault): its placeholder follows the typed wing mass
    if (k.key === 'section_mass') {
      const tm = document.querySelector('input[name="section_total_mass"]');
      const d = plantDefault('section_total_mass');
      if (tm && d !== undefined) tm.placeholder = String(d);
    }
  };
  // runner.route_trim loads: Nastran cards get force.bdf when the name is left at the spec default cload.inp (P37)
  const kd = k.key === 'cload_file' && String(v.structure || '').toLowerCase() === 'nastran' && !(k.key in v) ? 'force.bdf'
    : k.default ?? plantDefault(k.key) ?? rowDefault(k.key) ?? matDefault(k.key) ?? (k.type === 'bool' ? BOOL_DEFAULT[k.key] : k.unset ?? undefined);   // built-in plants / sensor and actuator rows: effective defaults as placeholders
  const dflt = kd === null || kd === undefined ? '' : Array.isArray(kd) ? kd.join(', ') : String(kd);
  // an empty optional field always says what it does when left empty: its default, "auto: ..." or the format to type
  const dd = dflt ? '' : descDefault(k.desc);
  // a field this task requires has no "auto" (A64: "Velocity *" read "auto: none (coefficients only)")
  // "(default: not used)" is no automatic choice: the box says "not used", not "auto: not used" (qhh_file)
  const sharpG = k.key === 'gust_velocity' && String(v.gust_shape || '').toLowerCase() === 'sharp';   // U43: no auto for a sharp gust
  const auto = required || sharpG ? '' : k.auto || routeAuto(S.m.values.model, effMode(), k.key)
    || (k.key === 'critical_load_sets' && String(v.model || '').toLowerCase() === 'trim' ? 'on' : '') || AUTO_DEFAULT[k.key]   // a trim writes its load set by default || (dd && !/^-?[\d.]+(e-?\d+)?$/i.test(dd) && !/^(not used|none|off|not set|no\b)/i.test(dd) ? dd : '');
  // P36: no automatic lift mass (a clamped model's own mass is not the aircraft's): needed unless a fixed incidence is set
  const vm = k.key === 'velocity' && !required ? machVelocity() : null;
  const ph = vm ? `auto: M × a = ${fmt(vm.V, 5)}`
    : k.key === 'lift_mass' && !required ? ('alpha' in v ? 'not used (Angle of attack is set)' : 'or set Angle of attack')
    : sharpG ? 'required'
    : dflt || (dd && !auto ? dd : '') || (auto ? (/^not set\b/.test(auto) ? auto : `auto: ${msgWords(auto)}`) : format || (required ? 'required' : 'not set'));
  const choices = k.type === 'bool' ? ['true', 'false'] : k.choices || KEY_CHOICES[k.key];
  let ctrlNote = null, linkBox = null, choiceNote = null, pathNote = null;
  if (!ctrl && k.key === 'control') {                     // pick one of the control surfaces of this case
    const names = caseControlNames();
    linkBox = linkEditor();
    let rd = v.model === 'trim' && v.mode === 'control' ? names[0] : 'elevator';   // route defaults (runner.py)
    if (rd === 'elevator' && names.length && !names.includes(rd)) rd = v.aero_deck && v.model === 'trim' ? names[0] : '';   // e.g. an imported V-tail; a deck trim takes its first AESURF (runner: case.controls[0])
    ctrl = el('select', { name: k.key },
      el('option', { value: '', text: rd ? `(default: ${rd})` : names.length ? '(choose one: no elevator here)' : '(no control surface defined)' }),
      names.map((o) => el('option', { value: o, text: o, selected: cur === o })));
    if (cur !== undefined && cur !== '' && !names.includes(cur)) ctrl.append(el('option', { value: cur, text: deckControlsUnread() ? cur : `${cur} (not defined)`, selected: true }));
    // a trim that names its free variables and none of them is the control needs no control surface
    const free = String(v.trim_free ?? '').toLowerCase().split(/[\s,;]+/).filter(Boolean);
    const needed = !(v.model === 'trim' && effMode() === 'static' && free.length && !free.includes('control'));
    if (!names.length && needed && S.m.values.aero_deck) ctrlNote = el('div.help', {}, noControlsText());
    else if (!names.length && needed) ctrlNote = el('div.help.warn', {}, `No control surface is defined: add one on the Aero geometry step ("+ Control"), or use a built-in structure with one (${STRUCT_TEXT.goland_ctrl}; ${STRUCT_TEXT.demo_aircraft}, elevator). `,
      el('button.btn.small', { type: 'button', onclick: () => hooks.goStep?.('aero') }, 'Go to Aero geometry'));   // U52: not a dead end
  }
  if (!ctrl && DECK_CARD_NAME[k.key] && !opts.ctrl) {    // a card of the aero deck: its ids, once the deck has been read
    const ids = deckCardIds(k.key);
    if (ids) {
      const kind = DECK_CARD_NAME[k.key], auto = k.key !== 'aero_deck_trim';
      const c0 = String(cur ?? '').trim();
      ctrl = el('select', { name: k.key },
        el('option', { value: '', text: ids.length ? '(not used: this case gives the values)' : `(the deck has no ${kind} card)` }),
        auto && ids.length ? el('option', { value: 'auto', text: ids.length === 1 ? `auto (${kind} ${ids[0]})` : 'auto (the one of the case control)', selected: c0.toLowerCase() === 'auto' }) : null,
        ids.map((i) => el('option', { value: String(i), text: `${kind} ${i}`, selected: c0 !== '' && Number(c0) === Number(i) })));
      if (c0 && c0.toLowerCase() !== 'auto' && !ids.some((i) => Number(i) === Number(c0))) {
        ctrl.append(el('option', { value: c0, text: `${c0} (not in the deck)`, selected: true }));
      }
      ctrlNote = el('div.help.small.dim', { text: ids.length ? `The deck has ${kind} card${ids.length > 1 ? 's' : ''} ${ids.join(', ')}.` : `The deck has no ${kind} card.` });
      ctrl.addEventListener('change', () => commit(ctrl.value));
    }
  }
  if (!ctrl && k.key === 'response_signal') {             // ASE command response: the commands, sensors and element outputs of this case (server list)
    ctrl = el('select', { name: k.key });
    fillSignalSelect(ctrl, cur);
  }
  if (!opts.ctrl && k.key === 'deflections' && !routeHas('control') && caseControlNames().length) linkBox = linkEditor();   // aero steady: links set via deflections
  let switchPath = null;
  if (ctrl) {
    ctrl.addEventListener('change', () => commit(ctrl.value));
  } else if (SWITCH_PATH[k.key]) {
    const sw = SWITCH_PATH[k.key];
    const lc = String(cur ?? '').trim().toLowerCase();
    const mode0 = SW_OFF.includes(lc) ? '' : SW_ON.includes(lc) ? 'auto' : 'path';
    ctrl = el('select', { name: k.key, 'data-switch': k.key },
      el('option', { value: '', text: 'no (off)' }), el('option', { value: 'auto', text: sw.on }), el('option', { value: 'path', text: sw.path }));
    ctrl.value = mode0;
    switchPath = el('input', { name: `${k.key}__path`, value: mode0 === 'path' ? String(cur) : '', placeholder: sw.ph, spellcheck: false, 'aria-label': `${label}: name` });
    switchPath.hidden = mode0 !== 'path';
    ctrl.addEventListener('change', () => {
      switchPath.hidden = ctrl.value !== 'path';
      if (ctrl.value !== 'path') commit(ctrl.value);
      else if (switchPath.value.trim()) commit(switchPath.value);
      else { commit(''); switchPath.focus(); }        // nothing is written until a name is typed
    });
    switchPath.addEventListener('change', () => commit(switchPath.value));
    if (!opts.help && !opts.short) opts = { ...opts, short: sw.short, help: sw.more };
  } else if (opts.seg && choices) {
    const eff = () => String(v[k.key] ?? dflt).toLowerCase();
    const info = Object.fromEntries((k.choice_info || []).map((c) => [String(c.value).toLowerCase(), c.desc]));
    ctrl = el('div.seg.wide' + (k.key === 'gust_shape' ? '.gust-shapes' : ''),
      { 'data-key': k.key, role: 'group', 'aria-label': label },
      choices.map((o) => el('button' + (eff() === String(o).toLowerCase() ? '.active' : ''), {
        type: 'button', value: o, text: k.key === 'gust_shape' ? optText(o, k.key) : o,
        title: info[String(o).toLowerCase()] || null, 'aria-pressed': String(eff() === String(o).toLowerCase()),
      })));
    // A54: what the chosen option means, one line under the switch (the same sentences as a select's)
    if (k.choice_info && k.choice_info.length) choiceNote = el('div.help.one.choice-desc');
    // one line in the open: the head of the sentence ("Half model, mirrored about the y = 0 plane"), all of it in the tooltip
    const say = () => { if (choiceNote) sayChoice(choiceNote, info[eff()]); };
    say();
    ctrl.addEventListener('click', (e) => {
      const b = e.target.closest('button'); if (!b) return;
      commit(String(v[k.key] ?? '').toLowerCase() === b.value.toLowerCase() ? '' : b.value);
      for (const x of ctrl.children) {
        const active = eff() === x.value.toLowerCase();
        x.classList.toggle('active', active);
        x.setAttribute('aria-pressed', String(active));
      }
      say();
    });
  } else if (choices) {
    const info = Object.fromEntries((k.choice_info || []).map((c) => [String(c.value).toLowerCase(), c.desc]));
    // a long "auto: ..." does not fit the closed select ("(auto: on when the fir"): the select says "(auto)" and
    // the line under it says what auto does
    const longAuto = !dflt && !opts.placeholder && auto && ph.length > 22;
    // a key whose choices hold "auto" next to the empty "(auto ...)" entry listed auto twice ("(auto)", "auto":
    // mode parity filter, freeplay method): the empty entry is the auto one, the choice is listed only when written
    const autoDup = (dflt ? String(dflt).toLowerCase() === 'auto' : !opts.placeholder && !!auto) && String(cur ?? '').toLowerCase() !== 'auto'
      && choices.some((o) => String(o).toLowerCase() === 'auto');
    const listed = autoDup ? choices.filter((o) => String(o).toLowerCase() !== 'auto') : choices;
    // a long default ("automatic (from the model and the Mach number)") was clipped in the closed select: drop its
    // trailing bracket there, the line under the select says the rest
    const dTxt = dflt ? inSentence(optText(dflt, k.key)) : '';
    const dShort = dTxt.length > 22 ? (dTxt.replace(/\s*\([^()]*\)\s*$/, '') || dTxt) : dTxt;
    ctrl = el('select', { name: k.key, title: longAuto ? ph : dShort !== dTxt ? dTxt : null }, el('option', { value: '', text: dflt ? `(default: ${dShort})` : opts.placeholder ? `(${opts.placeholder})` : longAuto ? '(auto)' : `(${ph})`, title: autoDup ? info.auto : null }),
      listed.map((o) => el('option', { value: o, text: optText(o, k.key), title: info[String(o).toLowerCase()], selected: String(cur ?? '').toLowerCase() === String(o).toLowerCase() })));
    if ((k.choice_info && k.choice_info.length && k.type !== 'bool') || longAuto) {
      // what the chosen value (or the default) means, one plain sentence under the select
      choiceNote = el('div.help.one.choice-desc');
      const autoSay = autoDup && info.auto ? `Auto: ${info.auto}` : longAuto ? `Auto: ${auto}.`.replace(/\.\.$/, '.') : '';
      const say = () => { const w = String(ctrl.value || dflt || '').toLowerCase(); sayChoice(choiceNote, info[w] || (!ctrl.value ? autoSay : '')); };
      ctrl.addEventListener('change', say); say();
    }
    if (cur !== undefined && !choices.some((o) => String(o).toLowerCase() === String(cur).toLowerCase())) {
      const alias = (KEY_ALIASES[k.key] || {})[String(cur).toLowerCase()];
      ctrl.append(el('option', { value: cur, text: alias ? `${optText(alias, k.key)} (written as ${cur})` : `${cur} (?)`, selected: true }));
      if (choiceNote) sayChoice(choiceNote, info[String(cur).toLowerCase()] || (alias && info[alias]) || '');
    }
    ctrl.addEventListener('change', () => commit(ctrl.value));
    // A66: "off" next to a load station read as "the station gives nothing"; say what the stations give either way
    if (!opts.ctrl && k.key === 'loads_output' && ['gust', 'maneuver', 'transient', 'trim'].includes(v.model)) {
      const n = S.m.stations.length;
      const file = v.model !== 'gust' ? `loads_${v.model}.txt` : v.mode === 'continuous' ? 'loads_turbulence.txt' : 'loads_gust.txt';
      const the = n === 1 ? 'the load station' : `the ${n} load stations`;
      ctrlNote = el('div.help.one.choice-desc', { 'data-note': 'loads-output' });
      const say = () => {
        const on = /^(true|on|yes|1)$/i.test(ctrl.value || dflt || '');
        // a trim: the switch gives the load set for the FE program (every grid), which needs no station
        if (v.model === 'trim') {
          const set = String(v.structure || '').toLowerCase() === 'nastran' ? 'loads_set_net_static.bdf (Nastran FORCE / MOMENT)' : 'loads_set_net_static.inp (CalculiX *CLOAD)';
          const each = v.mode === 'survey' ? ' for every flight case (cases/<case>/)' : '';
          sayChoice(ctrlNote, on ? `On: the load set ${set}${each}, the net load at every grid for the FE model, and loads_trim.txt with the station loads${n ? '' : ' (none: no load station)'} and the balance check.`
            : `Off: no load set for the FE model. On writes ${set}${each}: the net load at every grid (air load and inertia, no GRAV card).`);
          return;
        }
        sayChoice(ctrlNote, !n
          ? 'No load station yet (Aero geometry, + Station). Net loads are written per station, so there is nothing to write.'
          : on ? `On: ${file} for ${the}. It holds the net loads by the recovery methods chosen below, the peaks with their correlated loads and the ± envelope.`
            : `Off: station loads are still in the time-history results. On adds ${file}: net loads by the recovery methods below, peaks with correlated loads, ± envelope.`);
      };
      ctrl.addEventListener('change', say); say();
    }
  } else {
    // a long placeholder is cut by the box ("20 (for actuator rows tha"): the box shows its head, the line under
    // it says the whole of what an empty field does (only while the field is empty)
    const longPh = opts.placeholder === undefined && ph.length > 20;
    const pm = longPh ? /^(.{1,20}?)\s*(?:\((.+)\)|:\s+(.+))$/.exec(ph) : null;
    const isAuto = longPh && auto && !dflt && ph.startsWith('auto: ');
    const phBox = !longPh ? (opts.placeholder ?? ph) : isAuto ? '(auto)' : pm ? pm[1] : `${ph.slice(0, 20)}…`;
    ctrl = el('input', { name: k.key, value: cur ?? '', placeholder: phBox, title: longPh ? ph : null, spellcheck: false });
    // A76: a file path is cut by the box ("../../../examples/ans"): the box shows its end (the file name), the
    // tooltip all of it and where it is read from
    if (/_file$|_dir$/.test(k.key)) {
      pathNote = el('div.help.path-full', { hidden: true });
      const sayPath = () => {
        const value = String(ctrl.value).trim();
        ctrl.title = value ? `${value}\n(relative to the case file's folder)` : longPh ? ph : '';
        pathNote.hidden = !value;
        pathNote.textContent = value ? `File path: ${value}` : '';
      };
      sayPath(); ctrl.addEventListener('input', sayPath);
      requestAnimationFrame(() => { if (document.activeElement !== ctrl) ctrl.scrollLeft = ctrl.scrollWidth; });
      ctrl.addEventListener('blur', () => { ctrl.scrollLeft = ctrl.scrollWidth; });
    }
    // Q67: the GAF tables saved by earlier runs (output/<run>/gaf_tables.txt) and shipped beside the configs, picked
    // instead of guessing which folder a relative path starts from (the pick is written with its full path)
    if (k.key === 'gaf_file' && !opts.ctrl) {
      const sel = el('select.shipped-files', { 'aria-label': 'Saved GAF table' });
      const gafRow = el('div.shipped-row', { hidden: true }, el('span.dim.small', { text: 'Or a table saved by an earlier run (read in place):' }), sel);
      ctrlNote = gafRow;
      api.dataFiles().then((r) => {
        const L = r.gaf_tables || [];
        if (!L.length) return;
        sel.append(el('option', { value: '', text: `Choose one of ${L.length}…` }), ...L.map((f) => el('option', { value: f.path, text: f.rel,
          selected: f.path === String(cur ?? ''), title: `${f.rel} (${fmt(f.bytes / 1024, 3)} kB), saved ${new Date(f.mtime * 1000).toLocaleString()}` })));
        gafRow.hidden = false;
      }).catch(() => {});
      sel.addEventListener('change', () => { if (!sel.value) return; ctrl.value = sel.value; ctrl.dispatchEvent(new Event('input')); commit(sel.value); });
    }
    // a Nastran SOL 144/145/146 deck that also holds the structure (HA144A, HA146A ...): the uploaded copy of the
    // structure file, so a bare file name typed here is not looked for beside the case file (where it is not)
    const sfile = String(S.m.values.structure_file || '');
    if (k.key === 'aero_deck' && !opts.ctrl && sfile && String(S.m.values.structure || '').toLowerCase() === 'nastran') {
      const base = sfile.replace(/\\/g, '/').replace(/^.*\//, '');
      const same = String(cur ?? '') === sfile;
      const btn = el('button.btn.small', { type: 'button', text: `Use the structure file (${base})`, disabled: same,
        title: `Sets this field to the structure model file: ${sfile}` });
      btn.addEventListener('click', () => { ctrl.value = sfile; ctrl.dispatchEvent(new Event('input')); commit(sfile); btn.disabled = true; });
      ctrlNote = el('div.shipped-row', {}, el('span.dim.small', { text: same ? 'The deck is the structure file.' : 'The aero cards are in the structure file?' }), btn);
    }
    // an input file of its own (gust profile, load histories, GAF / QHH tables, a second Nastran deck ...): uploaded
    // like the structure file, so a bare name is not looked for beside the case file (where Studio never put it)
    if (UPLOAD_KEYS.has(k.key) && !opts.ctrl) {
      const status = el('span.dim.small', { text: '' });
      const pair = k.key === 'gaf_file';              // a text table and its <name>_pressures.npz go together
      const picker = el('input', { type: 'file', hidden: true, multiple: pair, 'data-upload-for': k.key });
      const btn = el('button.btn.small', { type: 'button', text: 'Upload…', title: `Upload a file from this computer; its server copy is written here${pair ? '. Gust loads also need the file <name>_pressures.npz beside a text table: select both' : ''}` });
      btn.addEventListener('click', () => picker.click());
      picker.addEventListener('change', async () => {
        const files = [...picker.files]; picker.value = '';
        const f = files.find((x) => !/_pressures\.npz$/i.test(x.name)) || files[0];
        if (!f) return;
        try {
          status.textContent = ` uploading ${files.map((x) => x.name).join(', ')}…`;
          const batch = files.length > 1 ? uploadBatch() : '';
          for (const x of files) if (x !== f) await api.upload(x, batch);
          const r = await api.upload(f, batch);
          status.textContent = ` ${files.map((x) => x.name).join(', ')}`;
          ctrl.value = r.path; ctrl.dispatchEvent(new Event('input')); commit(r.path);
        } catch (e) { status.textContent = ''; toast(`upload: ${e.message}`, true); }
      });
      const row = el('div.shipped-row', {}, btn, picker, status);
      ctrlNote = ctrlNote ? el('div', {}, ctrlNote, row) : row;
    }
    if (longPh) {
      const empty = isAuto ? auto : pm ? `${pm[1]}, ${pm[2] || pm[3]}` : ph;
      // kept when a value is typed: a line that went away would move the fields below (A63); with a value it says
      // what an empty field would do, so "Auto: ..." is never read as the value in use
      choiceNote = el('div.help.one.choice-desc');
      const filled = () => !!String(ctrl.value).trim();
      // a field that already has a value needs no line about what an empty one does; it comes with the first emptying
      let shown = !filled();
      const say = () => { shown = shown || !filled(); if (!shown) { choiceNote.hidden = true; return; } sayChoice(choiceNote, `${String(ctrl.value).trim() ? 'If left empty' : isAuto ? 'Auto' : 'If empty'}: ${empty}.`.replace(/\.\.$/, '.')); };
      ctrl.addEventListener('input', say); say();
    }
    // P56: a number out of range (1e400, inf, nan) came back from the reader as "-inf" with a message naming
    // a value never typed; refused at the field, the case keeps what it had
    // (U93, P41: text in any number field, plain or list, is refused at the field: numfield.js)
    const shape = k.type === 'float' ? 'n' : k.type === 'int' ? 'i' : k.number_form;
    if (shape) {
      ctrl.setAttribute('inputmode', 'decimal');
      numberBox(ctrl, commit, { shape, label, key: k.key, kept: () => keptWords(S.m.values[k.key], dflt) });
    } else ctrl.addEventListener('change', () => commit(ctrl.value));
    if (k.suggestions && k.suggestions.length) {
      // an open key (gust_direction, airfoil ...): the usual values offered, anything else still typed
      const id = `sugg-${k.key}`;
      ctrl.setAttribute('list', id);
      const info = Object.fromEntries((k.choice_info || []).map((c) => [c.value, c.desc]));
      linkBox = el('datalist', { id }, k.suggestions.map((o) => el('option', { value: o, label: info[o] || '' })));
      if (k.choices_open) ctrlNote = el('div.help.one.choice-desc', { text: `${k.suggestions.join(', ')} ${k.choices_open}`, title: k.choices_open });   // wraps: cut at "gx, gy,..." it said nothing
    }
  }
  // every plain input / select sits in the same two columns (field | unit), so the fields of a group line up
  let field = ctrl.matches?.('input, select') ? el('div.unit-field', {}, ctrl, el('span.unit' + (String(unit || '').length > 6 ? '.long' : ''), { text: unit || '' })) : ctrl;
  if (switchPath) field = el('div.switch-path', {}, field, el('div.unit-field', {}, switchPath, el('span.unit')));
  // a "start, stop, count" sweep (velocities, ...): From / To / Points boxes; the text form stays one click away
  // (the spec says it either way: "start, stop, count" or "first X, last X and number of Xs")
  if (!opts.ctrl && !choices && /start, stop, count|\bfirst [^,]*, last [^,]* and number of/i.test(k.desc || '')) {
    const split = (s) => String(s ?? '').split(/[\s,;]+/).filter(Boolean);
    const isTrio = (p) => p.length === 3 && p.every((x) => Number.isFinite(Number(x)));
    const em = k.empty_means;                                      // what a run takes when the field stays empty
    const d0 = dflt || !em ? split(dflt) : [em.from, em.to, em.points].map(String);
    const inputs = ['From', 'To', 'Points'].map((lab, i) => el('input', {
      type: 'text', inputmode: 'decimal', spellcheck: false, 'data-rng': String(i), placeholder: d0[i] ?? '',
      'aria-label': `${label}: ${lab.toLowerCase()}${i < 2 && unit ? ` in ${unit}` : ''}` }));
    // by position, so a half-filled value ("9, 50,") shows 9 and 50 in their boxes instead of three empty ones
    const byPos = (s) => { const p = String(s ?? '').trim().split(/\s*[,;]\s*|\s+/); return p.length === 1 && p[0] === '' ? [] : p; };
    const fillTrio = () => { const p = byPos(v[k.key]); const ok = p.length <= 3 && p.every((x) => x === '' || Number.isFinite(Number(x))); inputs.forEach((x, i) => { x.value = ok ? String(p[i] ?? '').replace(/^(-?\d+)\.0*$/, '$1') : ''; }); };   // "1200.0" does not fit its box, "1200" does
    fillTrio();
    const box = el('div.range3', {}, ['From', 'To', 'Points'].map((lab, i) => el('label.rng', {}, el('span.rl', { text: lab }), inputs[i])));
    // the three boxes are one value: written when all three are given (or all cleared), or when focus leaves the
    // group half filled -- not after each box, which flagged "needs three numbers" while the user was still typing
    for (const x of inputs) x.addEventListener('input', () => { if (BAD.has(x) && !numberNeed(x.value, x.dataset.rng === '2' ? 'i' : 'n')) clearBad(x); });
    const commitTrio = () => {
      let bad = false;
      inputs.forEach((x, i) => {
        const need = numberNeed(x.value, i === 2 ? 'i' : 'n');
        if (need) { bad = true; flagBad(x, { label: `${label}, ${['from', 'to', 'points'][i]}`, need, key: k.key, kept: keptWords(byPos(v[k.key])[i], d0[i]), host: box }); } else clearBad(x);
      });
      if (bad) return;
      const vals = inputs.map((x) => x.value.trim());
      const t = vals.every((x) => x === '') ? '' : vals.map((x, i) => x || d0[i] || '').join(', ');
      const nums = (s) => byPos(s).map(Number).join();
      if (t === String(v[k.key] ?? '').trim() || (t && v[k.key] && nums(t) === nums(v[k.key]))) return;   // "1200" shown for "1200.0" is no edit
      ctrl.value = t;
      commit(t);
    };
    box.addEventListener('change', () => {
      const vals = inputs.map((x) => x.value.trim()).map((x, i) => x || d0[i] || '');
      if (vals.every((x) => x !== '') || vals.every((x, i) => inputs[i].value.trim() === '')) commitTrio();
    });
    box.addEventListener('focusout', (e) => { if (!box.contains(e.relatedTarget)) commitTrio(); });
    ctrl.addEventListener('change', fillTrio);
    const asText = el('details.rng-text', { open: cur !== undefined && !isTrio(split(cur)) },
      el('summary', { text: 'Edit as text' }), field);
    field = el('div.range-field.trio', {}, box, el('span.unit', { text: unit || '' }), asText);
  }
  // A30: "Damping versus frequency" is pairs (frequency, damping): a two-column table, the text form one click away
  if (!opts.ctrl && !choices && k.key === 'damping_table') {
    const nums = (s) => String(s ?? '').split(/[\s,;]+/).filter(Boolean);
    let pts = [];
    const load = () => { const p = nums(v[k.key]); pts = []; for (let i = 0; i < p.length; i += 2) pts.push([p[i], p[i + 1] ?? '']); if (!pts.length) pts.push(['', '']); };
    const tbl = el('div.pairs', { 'data-pairs': k.key });
    const write = () => {
      if (pts.some(([a, b]) => !a && b)) return;       // a damping without its frequency would be read as a frequency
      const t = pts.filter(([a, b]) => a || b).map(([a, b]) => `${a} ${b}`.trim()).join(', ');
      if (t === String(v[k.key] ?? '').trim()) return;
      ctrl.value = t;
      commit(t);
    };
    const kind = String(v.damping_type || 'g').toLowerCase() === 'zeta' ? 'ζ' : 'g';
    const draw = () => tbl.replaceChildren(
      el('div.pairs-h', {}, el('span', { text: 'Frequency [Hz]' }), el('span', { text: `Damping ${kind}` }), el('span')),
      ...pts.map((p, i) => {
        const box = (j, what) => {
          const x = el('input', { value: p[j], inputmode: 'decimal', spellcheck: false, 'aria-label': `${label}: point ${i + 1} ${what}` });
          numberBox(x, () => { p[j] = x.value.trim(); write(); }, { label: `${label}, point ${i + 1} ${what.replace(/ in Hz$/, '')}`, key: k.key, kept: () => keptWords(p[j]), host: tbl });
          return x;
        };
        return el('div.pairs-r', {}, box(0, 'frequency in Hz'), box(1, 'damping'),
          el('button.btn.small.icon', { type: 'button', title: 'remove the point', text: '✕',
            onclick: () => { pts.splice(i, 1); if (!pts.length) pts.push(['', '']); write(); draw(); } }));
      }),
      el('button.btn.small', { type: 'button', text: '+ Point', onclick: () => { pts.push(['', '']); draw(); } }));
    load(); draw();
    ctrl.addEventListener('change', () => { load(); draw(); });
    const asText = el('details.rng-text', {}, el('summary', { text: 'Edit as text' }), field);
    field = el('div.range-field', {}, tbl, asText);
  }
  // airfoil sections: a list of shapes (supersonic thickness) or a table along the span (TSD), the text one click away
  if (!opts.ctrl && (k.key === 'thickness_section' || k.key === 'tsd_sections')) {
    choiceNote = null; ctrlNote = null;
    const sf = (k.key === 'tsd_sections' ? sectionsField : thicknessField)({ model: S.m, key: k.key, label, text: () => v[k.key],
      write: (t) => { ctrl.value = t; commit(t); }, deckHas: !!S.pv?.aero?.deck?.sections, upload: (f) => api.upload(f),
      fail: (e) => toast(`upload: ${e.message}`, true) });
    field = el('div.range-field', {}, sf.box, el('details.rng-text', { open: sf.odd }, el('summary', { text: 'Edit as text' }), field));
    ctrl.addEventListener('change', () => renderForm());
  }
  // ASE sensors: tick the plant's sensors (written in the plant's order; feedback_gains take one value each, same order)
  // (export: the same tick list of the formats flaap.io.export offers, served as /api/models list_choices)
  // (a general plant: the names of its sensorN rows)
  const listed = opts.ctrl ? [] : k.key === 'sensors' ? (sensorRowNames().length ? sensorRowNames() : plantSensors()) : ((S.models?.list_choices || {})[k.key] || []);
  // P16: "all" (export) is not a format of its own: a separate action that writes it, every box ticked while it is set
  const allWord = k.key !== 'sensors' && listed.includes('all') ? 'all' : null;
  const sens = allWord ? listed.filter((s) => s !== allWord) : listed;
  if (sens.length) {
    choiceNote = null;   // the ticks show what an empty field uses
    const split = (s) => String(s ?? '').split(/[\s,;]+/).filter(Boolean);
    const boxes = sens.map((s) => el('input', { type: 'checkbox', value: s, 'data-sensor': s }));
    const fillBoxes = () => {
      const on = new Set(split(v[k.key] ?? dflt));
      boxes.forEach((b) => { b.checked = on.has(b.value) || (!!allWord && on.has(allWord)); });
    };
    fillBoxes();
    const pickBox = el('div.multi-pick', { role: 'group', 'aria-label': label, 'data-key': k.key },
      sens.map((s, i) => {
        // built-in plant sensors in words; a sensor row is the user's own name, shown with what its row measures
        const sw = k.key === 'sensors' && plantRoute() ? SENSOR_WORDS[s] : null;
        const sRow = k.key === 'sensors' && !sw ? Object.keys(v).filter((x) => /^sensor\d+$/.test(x)).map((x) => String(v[x]).split(/[\s,;]+/))
          .find((p) => p[0] === s) : null;
        // flutter methods: the method names of the Job step (/api/models tasks)
        const tm = k.key === 'methods' ? (S.models?.tasks || []).flatMap((t) => t.methods || []).find((m) => m.model === 'flutter' && m.mode === s) : null;
        const w = sw ? [`${sw[0]} [${sw[1]}]`, sw[2]] : sRow ? [`${s} · ${sensorKindText(sRow[1] || 'disp')}`, 'Sensor row (Sensors group)'] : tm ? [tm.label, null] : (LIST_WORDS[k.key] || {})[s];
        return el('label.chk', { title: w ? w[1] : null }, boxes[i], ` ${w ? w[0] : s}`);
      }));
    pickBox.addEventListener('change', () => {
      ctrl.value = boxes.filter((b) => b.checked).map((b) => b.value).join(', ');
      commit(ctrl.value);
    });
    ctrl.addEventListener('change', fillBoxes);
    const unknown = split(cur).filter((s) => !sens.includes(s) && s !== allWord);
    if (allWord) {
      const aw = (LIST_WORDS[k.key] || {})[allWord];
      pickBox.append(el('button.btn.linkish.small', { type: 'button', text: 'Tick all', title: aw ? aw[1] : null,
        onclick: () => { ctrl.value = allWord; commit(allWord); fillBoxes(); } }));
    }
    field = el('div.range-field', {}, pickBox,
      // U13: a tick list needs no text editor; the text box shows only when the value holds names the ticks do not
      el('details.rng-text', { open: unknown.length > 0, hidden: unknown.length === 0 }, el('summary', { text: 'Edit as text' }), field));
    if (!opts.help && k.key === 'sensors') opts = { ...opts, help: `${!(k.key in v) ? `Unset: ${sensorRowNames().length ? 'every sensor row' : 'the built-in model default'} is used (ticked). ` : ''}${v.model === 'ase' && v.mode === 'synthesis' ? 'Sensor weights take one value per ticked sensor, in this order.' : 'Feedback gains take one value per ticked sensor, in this order.'}` };
    // a general plant defines its sensors in the list further down: this row only picks which of them the loop reads (A112)
    if (k.key === 'sensors' && sensorRowNames().length) opts = { ...opts, below: () => el('div.help.one.choice-desc', { text: 'One tick per sensor row (Sensors group).', title: 'Pick from the sensor rows defined under Sensors, control law, actuators.' }) };
  }
  // P37: a structure without a deck (built-in, drawn, STL) has no node ids of its own: nodal_loads.node_ids numbers them 1..N
  if (k.key === 'cload_file' && !opts.help && !['nastran', 'calculix', 'ansys', 'openradioss', 'openradioss_eig'].includes(String(v.structure || '').toLowerCase())) {
    opts = { ...opts, help: 'Node numbers 1, 2, … in the order of the structural model’s nodes (this structure has no deck numbering).' };
  }
  if (k.key === 'gaf_file' && !opts.help) {
    const from = S.source && /^configs\//.test(S.source) ? S.source.replace(/\/[^/]*$/, '/') : 'studio_runs/<run name>/';
    opts = { ...opts, help: `Reads the GAF tables saved by an earlier run (“Save the GAF tables”) instead of computing them. A relative path starts at the case file's folder (${from}); pick a saved table below to avoid guessing. The table must have the same panels, mode shapes and Mach numbers as this case.` };
  }
  // names defined elsewhere in the case (controls, sensors): ticks, one box per name or a small table (/api/models refers_to)
  if (!opts.ctrl && !sens.length && !choices && k.key !== 'control' && k.refers_to) {
    const rp = refPicker(k, cur, (t) => { ctrl.value = t; commit(t); }, label);
    // the unit stays beside the boxes (it was only inside the closed "Edit as text")
    const pu = unit && k.value_form === 'values_per' ? el('span.unit', { text: unit }) : null;
    if (rp) field = el('div.range-field' + (pu ? '.trio' : ''), {}, rp.box, pu, el('details.rng-text', { open: rp.odd, hidden: rp.box.classList.contains('pair-none') || (!!rp.noText && !rp.odd) }, el('summary', { text: 'Edit as text' }), field));
  }
  // one-line helper under the field; a longer text (a custom help or a long description) sits behind a "?" in the corner
  let helpLine, helpMore = '';
  const own = (s) => (s ? msgWords(s) : '');              // custom help texts name keys too; helpSplit has replaced them already
  if (opts.short) { helpLine = own(opts.short); helpMore = own(opts.help); }
  else if (opts.help) { if (opts.help.length <= HELP_MAX) helpLine = own(opts.help); else { helpLine = ''; helpMore = own(opts.help); } }
  else if ((k.tip_by_mode || {})[effMode()]) { helpLine = ''; helpMore = k.tip_by_mode[effMode()]; }   // the key reads differently in this mode
  else if (k.tip !== null && k.tip !== undefined) { helpLine = ''; helpMore = k.tip; }
  else { const hs = helpSplit(k.desc, k.key, label, unit || ''); helpLine = hs.line; helpMore = hs.more; }
  // the generic one-liner of a key goes into the "?" bubble with the long text (a field with a grey line under every
  // input reads as clutter); only a line that reports the case's own state (opts.live) stays in the open
  const shown = opts.live ? helpLine : '';
  const bubble = [opts.live ? '' : helpLine, helpMore].filter(Boolean);
  if (bubble.length === 2 && bubble[1].toLowerCase().startsWith(bubble[0].toLowerCase().replace(/[.:]$/, ''))) bubble.shift();
  // the config line only with "Config keys" on (.cfgkey is hidden otherwise)
  const syn = k.syntax ? el('span.cfgkey', {}, el('br'), 'Config line: ', el('code', { text: k.syntax })) : null;
  const more = bubble.length ? qmark(bubble.length === 2 ? [el('b', { text: bubble[0] }), el('br'), bubble[1], syn] : [bubble[0], syn], { corner: true, title: `About ${label}` }) : null;
  // P23: one TSD mean-flow incidence under two names (builder.tsd_alpha: tsd_alpha, else alpha), added to the surface
  // incidence / twist; the camber line and the surface mean line exclude each other (aero.tsd_lifting)
  const tsdNote = String(v.model || '').toLowerCase() !== 'tsd' ? el('div', { 'data-uvlm': k.key, style: 'display:contents' }, ...[uvlmNote(k.key)].filter(Boolean))
    : k.key === 'tsd_alpha' ? el('div.help.small.dim', { text: 'The same angle as Angle of attack on the conditions page: set one of them. It adds to the incidence and twist of Aero geometry.' })
      : k.key === 'alpha' ? el('div.help.small.dim', { text: 'The same angle as Mean angle of attack on Aero panels: set one of them.' })
        : k.key === 'tsd_camber' ? el('div.help.small.dim', { text: 'Use this or the mean line of Aero geometry (Incidence / twist / camber), not both: a run with both stops.' }) : null;
  // a select whose texts do not fit beside its label gets the full width under it (its length decides, not the
  // chosen value, so the row does not jump on a choice)
  const wideSel = ctrl.tagName === 'SELECT' && Math.max(0, ...[...ctrl.options].map((o) => o.textContent.length)) > 20;
  const rowEl = el('div.form-row' + (required ? '.req' : '') + (cur !== undefined ? '.set' : '') + (wideSel ? '.wide-sel' : ''), { title: document.body.classList.contains('show-keys') ? `${k.key} (${k.type}): ${k.desc}` : null, id: opts.id },
    tie(el('label', {}, el('span.lbl', { text: label }), label !== k.key ? el('span.key', { text: k.key }) : null), field), field,
    opts.below ? opts.below(ctrl) : null, pathNote, choiceNote, ctrlNote, tsdNote,
    opts.warnHelp ? el('div.help.warn', { text: opts.warnHelp }) : helpRow(shown), more, linkBox);
  if (k.shown_when || k.shown_when_set || k.shown_when_set_by_mode || k.hidden_when_set || ROW_REPLACED.has(k.key)) { rowEl.dataset.sw = k.key; rowEl._k = k; showWhen(rowEl); }
  return rowEl;
}

/** The text of a choice in a select (the value written stays the code): true / false as Yes / No,
 * "describing_function" as "Describing function"; with "Config keys" on, the code itself. */
function optText(o, key = null) {
  const t = String(o ?? '');
  if (document.body.classList.contains('show-keys')) return t;
  const b = t.toLowerCase();
  const w = key && OPTION_WORDS[key] && OPTION_WORDS[key][b];
  if (w) return w;
  if (b === 'true') return 'Yes';
  if (b === 'false') return 'No';
  return /[a-z]/i.test(t) ? (t[0].toUpperCase() + t.slice(1)).replace(/_/g, ' ') : t;
}

/** words_spec.SHOWN_WHEN (/api/models `shown_when`): a field whose choice is off is not shown; a value typed
 * there earlier stays in the case and is named in its place, with a button to clear it. */
function showWhen(row) {
  const k = row._k;
  const r = route();
  const off = choiceOff(k, S.m.values, (r && r.defaults) || {});
  const v = S.m.values[k.key];
  const set = v !== undefined && String(v).trim() !== '';
  let note = row.querySelector(':scope > .sw-note');
  row.classList.toggle('sw-off', !!off && set);
  row.hidden = ((!!off || replacedByRows(k.key) || deckCardOff(k.key)) && !set) || row.dataset.airOff === '1';      // airOff: the other half of the altitude | density switch
  if (off && set) {
    if (!note) { note = el('div.help.sw-note'); row.append(note); }
    const [other, ov, how] = off;
    const vt = String(v).length > 40 ? String(v).slice(0, 40) + '…' : v;
    note.replaceChildren(how === 'replaced' ? `${vt}: not used, “${keyLabel(other)}” is given instead (kept in the case). `
      : `${vt}: not used with ${keyLabel(other)} ${ov === undefined || ov === '' ? 'not set' : `“${ov}”`} (kept in the case). `,
      el('button.btn.small', { type: 'button', onclick: () => { delete S.m.values[k.key]; modelChanged({ form: true }); } }, 'Clear'));
  } else if (note) note.remove();
}
/** Re-evaluate every shown_when field after a choice changed; a group left with only hidden fields is hidden. */
function applyShownWhen() {
  for (const row of document.querySelectorAll('.form-row[data-sw]')) showWhen(row);
  // the altitude | density switch: not offered when the field it switches to is not read (an altitude sweep)
  for (const pair of document.querySelectorAll('.air-pair')) {
    const pickRow = pair.querySelector('.air-pick');
    const live = [...pair.querySelectorAll(':scope > .form-row:not(.air-pick)')].filter((r) => !r.classList.contains('sw-off') && (!r.hidden || r.dataset.airOff === '1'));
    if (pickRow) pickRow.hidden = !live.some((r) => !r.hidden);
  }
  for (const det of document.querySelectorAll('#formStructure details.grp, #formAero details.grp, #formSym details.grp, #formSpline details.grp, #routeForm details.grp')) {
    const rows = [...det.querySelectorAll('.form-row')];
    det.hidden = rows.length > 0 && rows.every((x) => x.dataset.sw && x.hidden) && !det.querySelector('.row-editor, table, .link-card');
  }
}

/** Air density: an altitude or a density, one or the other (density overrides altitude in FLAAP). */
function airRow(kAlt, kDen, req) {
  const v = S.m.values;
  S.airStash = S.airStash || {};
  // a built-in plant reads the density only: no switch, no altitude
  const noAlt = () => !!choiceOff(kAlt, v, (route() || {}).defaults || {});
  const pick = () => noAlt() ? 'density' : S.airPick || ('density' in v ? 'density' : 'altitude');     // both given: density is the one used
  const rows = { altitude: formRow(kAlt, req.has('altitude')), density: formRow(kDen, req.has('density')) };
  const seg = el('div.seg.air-seg', { role: 'group', 'aria-label': 'Air density from' },
    [['altitude', 'Altitude'], ['density', 'Density']].map(([key, text]) =>
      el('button', { type: 'button', 'data-air': key, value: key, text })));
  const show = () => {
    const p = pick();
    for (const b of seg.children) { b.classList.toggle('active', b.dataset.air === p); b.setAttribute('aria-pressed', String(b.dataset.air === p)); }
    const both = 'altitude' in v && 'density' in v;               // both written (loaded config): show both, the check warns
    for (const [key, r] of Object.entries(rows)) {
      r.dataset.airOff = !both && key !== p ? '1' : '';
      if (r.dataset.sw) showWhen(r); else r.hidden = r.dataset.airOff === '1';
    }
  };
  seg.addEventListener('click', (e) => {
    const b = e.target.closest('button'); if (!b) return;
    const to = b.dataset.air, from = to === 'altitude' ? 'density' : 'altitude';
    if (pick() === to) return;
    S.airPick = to;
    // the other one is kept aside (not written), so switching back restores it
    if (from in v) { S.airStash[from] = v[from]; delete v[from]; }
    if (!(to in v) && S.airStash[to] !== undefined) v[to] = S.airStash[to];
    for (const key of [from, to]) { const i = rows[key].querySelector(`[name="${key}"]`); if (i) i.value = v[key] ?? ''; rows[key].classList.toggle('set', key in v); }
    show();
    modelChanged({ props: false, tree: false });
  });
  show();
  if (noAlt()) return el('div.air-pair', {}, rows.altitude, rows.density);
  // the switch itself says it (altitude | density); the sentence is a tooltip, not a wrapped grey line in the grid
  return el('div.air-pair', {}, el('div.form-row.air-pick', { title: 'Give either an altitude or the density itself.' },
    el('label', {}, el('span.lbl', { text: 'Air density from' })), seg), rows.altitude, rows.density);
}

/** Options of the "Input added to signal" select: the case's commands, sensors and element outputs as the
 * last check listed them (ase_spec.response_signal_choices); a typed name that is not among them stays, marked. */
function fillSignalSelect(sel, cur) {
  const list = (S.lastDiag && S.lastDiag.choices && S.lastDiag.choices.response_signal) || [];
  const names = list.map(([n]) => n);
  sel.replaceChildren(el('option', { value: '', text: list.length ? '(choose one)' : '(checking the case…)' }),
    ...list.map(([n, d]) => el('option', { value: n, text: `${n} — ${d}`, selected: cur === n })));
  if (cur !== undefined && cur !== '' && !names.includes(cur)) sel.append(el('option', { value: cur, text: `${cur} (not in this case)`, selected: true }));
  sel.value = cur ?? '';
}

/** The deck cards the last check read (studio validate_text: deck_flutter, deck_ase, deck_gloads), each with the
 *  key that asked for it: [{ key, keys, text, card, file, deck_keys, law_dropped }]. */
const DECK_CARD_DIAG = { aero_deck_flutter: 'deck_flutter', aero_deck_ase: 'deck_ase', aero_deck_gloads: 'deck_gloads' };
function deckCards(d = S.lastDiag) {
  return Object.entries(DECK_CARD_DIAG).filter(([key, dk]) => d && d[dk] && String(S.m.values[key] ?? '').trim())
    .map(([key, dk]) => ({ key, ...d[dk] }));
}
/** The values that the cards of the deck set (`aero_deck_flutter`, `aero_deck_ase`, `aero_deck_gloads`), as the last
 *  check resolved them; `which` limits them to one card key. */
function deckValues(which = null) {
  const d = S.lastDiag, out = {};
  for (const c of deckCards(d)) {
    if (which && c.key !== which) continue;
    for (const x of c.keys || []) if (d.resolved && d.resolved[x] != null) out[x] = d.resolved[x];
  }
  return out;
}
/** Card ids a field picks from the aero deck (the preview lists them once the deck has been read). */
const DECK_CARD_NAME = { aero_deck_trim: 'TRIM', aero_deck_ase: 'ASE', aero_deck_gloads: 'GLOADS' };
function deckCardIds(key) {
  // the ids depend on the deck file only: a preview of this deck serves while other settings are being changed
  const pd = S.pv && S.pv.aero && S.pv.aero.deck;
  if (!deckInUse() || !pd || pd.name !== String(S.m.values.aero_deck).replace(/\\/g, '/').replace(/^.*\//, '')) return null;
  if (key === 'aero_deck_trim') return Array.isArray(S.pv.deck_trims) ? S.pv.deck_trims.map((t) => t.trim) : null;
  const c = S.pv.aero && S.pv.aero.deck && S.pv.aero.deck.cards;
  return c && Array.isArray(c[DECK_CARD_NAME[key]]) ? c[DECK_CARD_NAME[key]] : null;
}
/** The ZAERO ASE / GLOADS card ids mean nothing without a ZAERO aero deck: not offered then. */
function deckCardOff(key) {
  if (key !== 'aero_deck_ase' && key !== 'aero_deck_gloads') return false;
  return !(deckInUse() && S.pv && S.pv.aero && S.pv.aero.deck && S.pv.aero.deck.zaero);
}
const LAW_ROW_RX = /^(actuator|sensor|element|schedule|effector)\d+$/;
/** `aero_deck_ase`: the control system of the ASE card while it is in use (no control-law row of the case replaces it):
 *  { card, file, rows: { sensor1: 'text', ... } }, else null. */
function deckLaw() {
  const c = deckCards().find((x) => x.key === 'aero_deck_ase');
  if (!c || c.law_dropped || !c.deck_keys) return null;
  const rows = Object.fromEntries(Object.entries(c.deck_keys).filter(([k]) => LAW_ROW_RX.test(k)));
  return Object.keys(rows).length ? { card: c.card, file: c.file, rows } : null;
}
/** The rows of the loop as the run takes them: the case's, or those of the deck's ASE card while it is in use. */
function loopValues() { const dl = deckLaw(); return dl ? { ...dl.rows, ...S.m.values } : S.m.values; }

/** `aero_deck_flutter`: the fields of Main settings that the deck fills are replaced by one line that says what was
 * read ("Enter other values" brings them back; a value typed there replaces the deck's). Other empty fields show the
 * deck's value where the default would stand. */
function sayDeckPoints(d) {
  const f = $('#routeForm'); if (!f) return;
  for (const c of document.querySelectorAll('[data-deck-ph]')) { if (c.matches('input')) c.placeholder = c.dataset.deckPh; else c.textContent = c.dataset.deckPh; c.removeAttribute('data-deck-ph'); }
  for (const o of document.querySelectorAll('option[data-deck-opt]')) { o.textContent = o.dataset.deckOpt; o.removeAttribute('data-deck-opt'); }
  for (const r of f.querySelectorAll('.deck-off')) r.classList.remove('deck-off');
  for (const r of f.querySelectorAll('.form-row.deck-req')) r.classList.replace('deck-req', 'req');
  for (const n of f.querySelectorAll('[data-note="deck-points"], [data-note="deck-list"]')) n.remove();
  const v = S.m.values;
  const k = d && d.deck_flutter && v.aero_deck_flutter ? d.deck_flutter : null;
  if (!k) S.deckOwn = false;
  const row = (name) => f.querySelector(`[name="${name}"]`)?.closest('.form-row');
  if (k) {
    const has = (...ks) => ks.some((x) => k.keys.includes(x));
    const off = [];
    if (has('mach', 'mach_list')) off.push(['mach', row('mach')]);
    if (has('velocities', 'sweep')) off.push(['velocities', row('velocities')]);
    if (has('density', 'altitude', 'sweep_pairs', 'altitudes')) off.push(['altitude density', f.querySelector('.air-pair')]);
    const rows = off.filter(([ks, r]) => r && !ks.split(' ').some((x) => x in v)).map(([, r]) => r);
    const first = row('mach') || row('velocities');
    if (rows.length && first) {
      if (!S.deckOwn) for (const r of rows) r.classList.add('deck-off');
      first.before(el('div.help.deck-points', { 'data-note': 'deck-points' }, `From the deck: ${k.text} `,
        el('button.btn.small', { type: 'button', onclick: () => { S.deckOwn = !S.deckOwn; sayDeckPoints(S.lastDiag); } },
          S.deckOwn ? 'Use the deck' : 'Enter other values')));
    }
  }
  // the deck's control system is in use: the Main-settings law (sensors, feedback gains, actuator bandwidth / damping)
  // is not read, so its empty fields are not offered (a value typed there stays in sight; a gain replaces the deck's)
  const dl = deckLaw();
  if (dl) {
    const simple = ['sensors', 'feedback_gains', 'actuator_frequency', 'actuator_damping'].map((x) => (x in v ? null : row(x))).filter(Boolean);
    for (const r of simple) r.classList.add('deck-off');
    if (simple.length) simple[0].before(el('div.help.deck-points', { 'data-note': 'deck-points' }, `Sensors, feedback gains and actuators: from the control system of ${dl.card} (Sensors, control law, actuators below).`));
  }
  // every card the case reads (FLUTTER, ASE, GLOADS): an empty field shows the deck's value where its default or
  // "required" would stand, and a field the deck fills is not marked as required
  const shown = (val) => (Array.isArray(val) ? val.map((x) => (typeof x === 'number' ? fmt(x, 5) : x)).join(', ') : typeof val === 'number' ? fmt(val, 5) : String(val));
  for (const c of deckCards(d)) {
    if (c.key !== 'aero_deck_flutter') {             // one line at the top of the form, what the card gave behind it
      const [head, ...rest] = String(c.text || '').split(': ');
      f.prepend(el('details.help.deck-points', { 'data-note': 'deck-points', style: 'grid-column:1 / -1' },
        el('summary', { text: `From the deck: ${head}. A value entered here replaces the deck's.` }), el('div', { text: rest.join(': ') })));
    }
    for (const key of c.keys || []) {
      const val = d.resolved[key];
      if (val == null || LAW_ROW_RX.test(key) || key in v) continue;
      const r = row(key);
      if (r && r.classList.contains('req')) r.classList.replace('req', 'deck-req');
      for (const inp of document.querySelectorAll(`#routeForm input[name="${key}"], #formStructure input[name="${key}"]`)) {
        inp.dataset.deckPh = inp.placeholder; inp.placeholder = `${shown(val)} (deck)`;
      }
      for (const sel of document.querySelectorAll(`#routeForm select[name="${key}"]`)) {
        const o = sel.options[0];
        if (o && o.value === '') { o.dataset.deckOpt = o.textContent; o.textContent = `(deck: ${inSentence(optText(shown(val), key))})`; }
        // the line under the select said what the default does: with the field empty it is the deck's choice now
        const note = !sel.value && sel.closest('.form-row')?.querySelector('.choice-desc');
        const info = (((route() || {}).groups || []).flatMap((g) => g.keys).find((x) => x.key === key) || {}).choice_info || [];
        const desc = (info.find((x) => String(x.value).toLowerCase() === String(val).toLowerCase()) || {}).desc;
        if (note && desc) { note.dataset.deckPh = note.textContent; note.textContent = `From the deck: ${desc}`; }
      }
      // a "from, to, points" list (the speed sweep): each of its three boxes shows the deck's number
      const trio = r ? [...r.querySelectorAll('input[data-rng]')] : [];
      if (Array.isArray(val) && val.length === 3 && trio.length === 3) {
        trio.forEach((inp, i) => { inp.dataset.deckPh = inp.placeholder; inp.placeholder = `${shown(val[i])}`; });
        if (r && !r.querySelector('[data-note="deck-list"]')) r.append(el('div.help.small.dim', { 'data-note': 'deck-list', style: 'grid-column:1 / -1', text: `From ${c.card || String(c.text || '').split(':')[0]}: ${shown(val[0])} to ${shown(val[1])}, ${shown(val[2])} points.` }));
      } else if (Array.isArray(val) && r && !r.querySelector('input[name="' + key + '"]')) {      // another list: its values under it
        r.append(el('div.help.small.dim', { 'data-note': 'deck-list', style: 'grid-column:1 / -1', text: `Deck (${c.card || String(c.text || '').split(':')[0]}): ${shown(val)}; a value entered here replaces it.` }));
      }
    }
  }
}

// ---------------------------------------------------------------- validation
async function validate(show = true) {
  if (show) S.deferBeamMissing = false;   // an explicit Check config asks for every missing field
  const text = $('#cfgText').value;
  const source = S.source;
  try {
    const d = await api.validate(text, source);
    if (source !== S.source || text !== $('#cfgText').value) return null;
    // the cards of the deck the case reads (aero_deck_ase / _gloads / _flutter): the loop editor, the Case so far
    // card and the deck notes are drawn from them, so a change of what the deck gives redraws the form
    const deckSig = (x) => JSON.stringify(['deck_flutter', 'deck_ase', 'deck_gloads'].map((n) => x && x[n] ? [x[n].text, x[n].law_dropped] : null));
    const deckChanged = deckSig(S.lastDiag) !== deckSig(d);
    S.lastDiag = d;
    S.lastDiagText = text;
    if (deckChanged) {
      const busy = document.activeElement && document.activeElement.closest && document.activeElement.closest('#routeForm');
      if (!busy) renderForm();
      renderCaseSummary();
    }
    const sig = $('#routeForm select[name="response_signal"]');
    if (sig && sig !== document.activeElement) fillSignalSelect(sig, S.m.values.response_signal);
    renderDiag(d);
    markFields(d);
    deckTrimFields($('#routeForm'));     // the TRIM card box says the check's word on the card's Mach number and q
    renderRunReady();
    updateViewOverlay();   // the "model is not drawn" overlay names the field of this check, not of the one before
    if (show) showPane('diag');
    return d;
  } catch (e) {
    console.error(e);      // also when the check ran by itself: a fault here leaves the Diagnostics list empty
    if (show) toast(`validate: ${e.message}`, true);
    return null;
  }
}

// ---- where a config key is edited: the form that holds its control, and the step that shows that form
const FORM_STEP = [['#formStructure', 'structure'], ['#formSym', 'aero'], ['#formAero', 'dlm'], ['#formSpline', 'spline'], ['#routeForm', 'analysis'], ['#studyCard', 'run']];
// keys whose fields are on the drawn plate's card in the inspector, not in a form
const PLATE_CARD = ['thickness', 'material', 'young', 'poisson', 'material_density', 'clamp', 'clamp_range', 'clamp_spring'];
const onPlateCard = (key) => editor.structure() === 'plate' && (PLATE_CARD.includes(String(key)) || /^plate_/.test(String(key)));
function fieldRow(key) {
  if (!key) return null;
  const q = `[name="${CSS.escape(key)}"], [data-key="${CSS.escape(key)}"]`;
  for (const [sel, step] of FORM_STEP) {
    const c = $(sel);
    const e = c && c.querySelector(q);
    if (e) return { step, ctrl: e, row: e.closest('.form-row') };
  }
  if (onPlateCard(key)) {
    const e = $('#props')?.querySelector(q);
    if (e) return { step: 'structure', ctrl: e, row: e.closest('.form-row') };
  }
  return null;
}
function stepOfKey(key) {
  const f = fieldRow(key);
  if (f) return f.step;
  const k = String(key || '').toLowerCase();
  if (/^(surface|control|station|incidence|twist|twist_axis|airfoil)\d+$/.test(k)) return 'aero';
  if (onPlateCard(k)) return 'structure';
  if (['units', 'length_scale', 'mass_scale', 'structure', 'structure_file', ...ORIENT_KEYS].includes(k)) return skippedSteps().has('structure') ? null : 'structure';
  if (k === 'model' || k === 'mode') return 'job';
  if (STUDY_KEYS.includes(k)) return 'run';
  if (k === 'aero_deck' && deckOnAeroStep()) return 'aero';       // chosen on Aero geometry (deckAeroCard), not twice
  return null;
}
/** A Nastran structure: its aero deck is chosen on Aero geometry (deckAeroCard), so the conditions form leaves it out. */
const deckOnAeroStep = () => String(S.m.values.structure || '').toLowerCase() === 'nastran' && routeHas('aero_deck');
/** The field to open for the field a build error names; a body that is not there yet: the aero method that needs it. */
const errField = (key) => (!key ? null : stepOfKey(key) ? key : /^body\d+$/i.test(key) && stepOfKey('aero_method') ? 'aero_method' : null);
const STEP_NAME = (id) => (flowSteps().find(([s]) => s === id) || [id, id])[1];

/** The box to type in for a field (U95): the control itself; in a row card the box its message names ("node 999" ->
 *  the box holding 999) or a red box, else its first box, never the move / delete buttons. */
function fieldInput(f) {
  if (f.ctrl.matches('input, select, textarea, button')) return f.ctrl;
  const ins = [...f.ctrl.querySelectorAll('input, select, textarea')].filter((x) => x.offsetParent && !x.disabled);
  const msg = (f.row || f.ctrl).querySelector('.field-msg.err')?.textContent || '';
  const esc = (t) => t.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  return ins.find((x) => x.classList.contains('invalid'))
    || ins.find((x) => x.tagName === 'INPUT' && String(x.value).trim() && new RegExp(`(^|[^\\w.])${esc(String(x.value).trim())}([^\\w.]|$)`).test(msg))
    || ins[0] || f.ctrl.querySelector('button');
}
/** Show the control of a config key: switch to its step, open its group, focus it. False when it has no control. */
function goField(key) {
  const step = stepOfKey(key);
  if (!step) return false;
  hooks.goStep?.(step);
  // drawn geometry has no form row: the diagnostic of surfaceN / controlN / stationN selects that item in the editor
  const ix = /^(surface|control|station|incidence|twist|twist_axis|airfoil)(\d+)$/i.exec(String(key));
  if (ix) {
    const kind = /^(control|station)$/i.test(ix[1]) ? ix[1].toLowerCase() : 'surface', i = Number(ix[2]) - 1;
    if ((S.m[kind + 's'] || [])[i]) setTimeout(() => select({ kind, i }), 80);
    return true;
  }
  // the drawn plate's corner points: the plate editor in the inspector, at the box of that key (P5)
  if (onPlateCard(key) && editor.plate()) {
    setTimeout(() => {
      select({ kind: 'plate' });
      setTimeout(() => {
        const c = $(`#props [data-key="${CSS.escape(key)}"]`);
        if (!c) return;
        for (let d = c.closest('details'); d; d = d.parentElement?.closest('details')) d.open = true;
        c.scrollIntoView({ block: 'center' }); c.focus?.();
        c.classList.add('flash'); setTimeout(() => c.classList.remove('flash'), 1200);
      }, 60);
    }, 80);
    return true;
  }
  setTimeout(() => {
    const f = fieldRow(key);
    if (!f) return;
    for (let d = f.ctrl.closest('details'); d; d = d.parentElement?.closest('details')) d.open = true;
    (f.row || f.ctrl).scrollIntoView({ block: 'center' });
    fieldInput(f)?.focus();
    (f.row || f.ctrl).classList.add('flash');
    setTimeout(() => (f.row || f.ctrl).classList.remove('flash'), 1200);
  }, 80);
  return true;
}
/** Go to the row editor of an indexed family (nonlinearN ...) on the conditions step: opened, scrolled to, "+" focused. */
function goRows(kind) {
  hooks.goStep?.('analysis');
  setTimeout(() => {
    const ed = document.querySelector(`.rows-editor[data-rows="${kind}"]`);
    if (!ed) return;
    for (let d = ed.closest('details'); d; d = d.parentElement?.closest('details')) d.open = true;
    ed.scrollIntoView({ block: 'center' });
    ed.querySelector('.rows-head .btn')?.focus();
    ed.classList.add('flash');
    setTimeout(() => ed.classList.remove('flash'), 1200);
  }, 80);
  return true;
}
/** What an empty row family says (the "+" button is beside it). */
const ROW_EMPTY = {
  flight_case: () => 'No flight case yet. Each row is one trimmed condition: speed, load factor, altitude. Rows can be pasted from a spreadsheet.',
  applied_force: () => 'No applied force. Add one for thrust, a tow or jack load, or a force whose size the trim must find.',
  command: () => (S.m.values.command_table ? 'Optional. More commands beside the one above: another control, or the same one again (they add up).'
    : 'maneuver' === String(S.m.values.model || '').toLowerCase() ? 'Each row moves one control: a ramp, a pulse or a table. Several rows act together; rows of the same control add up.'
      : 'Optional. The pilot moves a control during the run, through its actuator. Several rows act together; rows of the same control add up.'),
  effector: () => 'Optional. A force that the control law commands: a jet, a thruster, a shaker, or a piezo patch (two opposite moments, two rows with one name). An actuator drives it by its name.',
  aero_derivative: () => 'Optional. Wind-tunnel, flight-test or CFD derivatives of the rigid aircraft: they replace the computed ones, the elastic part stays computed.',
  control_schedule: () => 'No schedule. A schedule moves a control with the incidence, Mach number, dynamic pressure or speed instead of leaving it free.',
  nonlinear: () => (String(S.m.values.model || '').toLowerCase() !== 'freeplay' ? `Optional. Freeplay, dry friction or a nonlinear spring at ${hasControls() ? 'a control hinge, ' : ''}a grid-node DOF or a CELAS spring. The response is then integrated with it and shown beside the linear one.` : `No nonlinear element yet. The freeplay acts in one: press + Element and give where it acts (${hasControls() ? 'a control hinge, ' : ''}a grid-node DOF or a CELAS spring) and its half gap.`),
};

const SEV_ORDER = { error: 0, warning: 1, notice: 2, info: 3 };
const isDefaultNote = (g) => g.code === 'CFG-DEFAULT-001';

/** Red / amber outline and the message under each field named by a diagnostic (errors first, one message per field). */
function markFields(d = S.lastDiag) {
  // The check re-runs while the user is typing in the next field. A message appearing or going away ABOVE that field
  // would move it under the pointer (A63: "107" landed in the gust velocity). So above the focused field a message
  // that went away leaves its space (an invisible spacer) and a new one waits (outline only) until focus leaves the
  // fields; at the focused field and below, messages change at once.
  const ae = document.activeElement;
  const fr = ae && ae.matches && ae.matches('input, select, textarea') ? ae.closest('.form-row') : null;
  const above = (row) => !!fr && row !== fr && !row.contains(fr) && !!(row.compareDocumentPosition(fr) & Node.DOCUMENT_POSITION_FOLLOWING);
  S.marksDeferred = false;
  sayDeckPoints(d);
  for (const r of $$('.form-row.invalid, .form-row.warned')) r.classList.remove('invalid', 'warned');
  for (const m of $$('.field-msg:not(.num-bad)')) {   // a refused number's line is the box's own (numfield.js)
    if (above(m.parentElement)) { m.classList.add('spacer'); m.setAttribute('aria-hidden', 'true'); m.removeAttribute('role'); S.marksDeferred = true; }
    else m.remove();
  }
  if (!d) return;
  const list = [...d.diagnostics].sort((a, b) => (SEV_ORDER[a.severity] ?? 9) - (SEV_ORDER[b.severity] ?? 9));
  const done = new Set();
  // an input the job lacks (the freeplay element ...) is said at its own editor; the checker's error about it is not
  // pinned on the structure choice, which is not what has to change (A105)
  const lacking = missingInputs().filter((b) => b.rows);
  const noStructYet = !!structureBlock();
  for (const g of list) {
    // judged on a structure nobody chose yet (the built-in default): not said, as in the message list (renderDiag)
    if (noStructYet && g.code === 'CFG-SYM-002') continue;
    if (!g.field || isDefaultNote(g) || !['error', 'warning'].includes(g.severity) || g.caused_by) continue;
    if (S.deferBeamMissing && g.severity === 'error' && BEAM_REQ.includes(g.field)
        && !String(S.m.values[g.field] || '').trim() && !S.beamTouched.has(g.field)) continue;
    if (lacking.length && g.severity === 'error' && coveredByMissing(g, lacking)) continue;
    const f = fieldRow(g.field);
    if (!f || !f.row || done.has(f.row)) continue;
    // a row card that already says in words what it lacks (rows.js) is not told twice, nor painted red while
    // it is being filled in
    if (f.row.classList.contains('row-card') && (f.row.classList.contains('has-problem') || f.row.querySelector('.row-todo'))) continue;
    done.add(f.row);
    f.row.classList.add(g.severity === 'error' ? 'invalid' : 'warned');
    const h = splitHint(g);
    const msg = el('div.field-msg.' + (g.severity === 'error' ? 'err' : 'warn'), { role: g.severity === 'error' ? 'alert' : null },
      ...moreText(words(g.message)), h.cfg ? el('span.cfgkey', { text: ` (config line: ${h.cfg})` }) : null,
      // P58: the message at the field; how to fix it behind a disclosure
      h.plain ? el('details.field-hint', {}, el('summary', { text: 'How to fix' }), el('div', { text: asSentence(words(h.plain)) })) : null);
    // A98: a Mach message about the aero method says where that method is chosen, as a button to it
    const am = g.field === 'mach' && /aerodynamic method|supersonic/i.test(g.message) ? fieldRow('aero_method') : null;
    if (am && am.row && am.step && am.step !== f.step) {
      msg.append(' ', el('button.btn.small.linkish', { type: 'button', onclick: () => goField('aero_method') }, `Aero method on ${STEP_NAME(am.step)}`));
    }
    const old = f.row.querySelector(':scope > .field-msg.spacer');
    if (above(f.row)) {
      if (old && old.textContent === msg.textContent) { old.replaceWith(msg); continue; }   // the same message: shown again in place
      S.marksDeferred = true;                                                               // a new or changed text waits
      continue;
    }
    if (old) old.replaceWith(msg); else f.row.append(msg);
    if (g.field === 'symmetry' && g.severity === 'warning' && effSym() === 'none' && !symForced() && /y\s*>?=?\s*0|half/i.test(g.message)) {
      const nb = f.row.nextElementSibling;
      if (nb && nb.classList.contains('sym-half')) nb.remove();
      symFixInto(msg);
    }
  }
  // item 1b: the model build refused a value the check let through (a beam surface without nodes in reach ...):
  // the builder's sentence goes to the field it names, like a check message
  if (pvErrNow() && S.pvErrField && stepOfKey(S.pvErrField)
      && !(S.deferBeamMissing && BEAM_REQ.includes(S.pvErrField)
        && !String(S.m.values[S.pvErrField] || '').trim() && !S.beamTouched.has(S.pvErrField))) {
    const f = fieldRow(S.pvErrField);
    if (f && f.row && !done.has(f.row) && !above(f.row)) {
      done.add(f.row);
      f.row.classList.add('invalid');
      const msg = el('div.field-msg.err', { role: 'alert' }, ...moreText(pvErrText(pvErrNow()).replace(/^./, (c) => c.toUpperCase())));
      // rigid motions that the selected constraint set holds: the deck's sets, each with the motions it leaves free
      const sets = S.pvErrField === 'rigid_body_axes' && Array.isArray(S.pvSpcSets) ? S.pvSpcSets : [];
      if (sets.length > 1) {
        // the motions asked for: the field, else its automatic value (the placeholder "plunge, pitch (auto ...)")
        const want = String(S.m.values.rigid_body_axes || (f.row.querySelector('input')?.placeholder || '').replace(/\(.*$/, ''))
          .split(/[\s,]+/).filter((w) => /^(surge|lateral|plunge|roll|pitch|yaw)$/.test(w));
        const cur = S.m.values.spc_set !== undefined && S.m.values.spc_set !== '' ? Number(S.m.values.spc_set) : (sets.find((s) => s.selected) || {}).sid;
        msg.append(el('div.spc-pick', { style: { marginTop: '6px' } }, el('span', { text: 'Constraint set of the deck: ' }),
          ...sets.flatMap((s) => {
            const fits = want.length && want.every((w) => s.free.includes(w));
            return [' ', el(`button.btn.small${fits ? '.primary' : ''}`, { type: 'button', disabled: s.sid === cur,
              title: `SPC ${s.sid} holds ${s.holds}${s.selected ? ' (the case control set)' : ''}`,
              onclick: () => { S.m.values.spc_set = String(s.sid); toast(`${keyLabel('spc_set')} set to ${s.sid}`); modelChanged({ form: true }); } },
            `SPC ${s.sid}: ${s.free.length ? s.free.join(', ') : 'nothing'} free${s.sid === cur ? ' (in use)' : ''}`)];
          })));
      }
      const old = f.row.querySelector(':scope > .field-msg.spacer');
      if (old) old.replaceWith(msg); else f.row.append(msg);
    }
  }
  // the mass that the lift carries below the mass of the structure itself (loads_net.check_lift_mass after the run):
  // said at the field before the run, with the structure's mass from the built model
  {
    const lm = Number(S.m.values.lift_mass), fm = S.pv && pvFresh(false) ? S.pv.structure?.facts?.total_mass : null;
    const mk = fm && typeof fm.value === 'number' ? fm.value : null;
    const f = Number.isFinite(lm) && lm > 0 && mk !== null && mk > 1.001 * lm ? fieldRow('lift_mass') : null;
    if (f && f.row && !done.has(f.row) && !above(f.row)) {
      done.add(f.row);
      f.row.classList.add('warned');
      const msg = el('div.field-msg.warn', {}, `${fmt(lm, 4)} kg is less than the mass of the structure model itself, ${fmt(mk, 4)} kg: the n_z g weight of the structure would be larger than the lift and bend it downwards. Give the whole mass this lift carries (the structure and its share of the rest of the aircraft). `,
        el('button.btn.small', { type: 'button', onclick: () => applyCheckFix({ key: 'lift_mass', value: String(Number(mk.toPrecision(5))) }) }, `Use ${fmt(mk, 4)} kg (the structure alone)`));
      const old = f.row.querySelector(':scope > .field-msg.spacer');
      if (old) old.replaceWith(msg); else f.row.append(msg);
    }
  }
  // P19: a check pinned on one field that is set together with another one on a different step: said at both,
  // with the one-click answers (roll effectiveness on a symmetric half model)
  for (const g of list) {
    const also = ALSO_AT[g.code];
    if (!also || g.severity !== 'warning') continue;
    for (const [k, fixes] of Object.entries(also)) {
      const f = fieldRow(k);
      if (!f || !f.row || above(f.row)) continue;
      const fixBtns = () => fixes.map((x) => [' ', el('button.btn.small.also-fix', { type: 'button', onclick: () => applyCheckFix(x) }, x.label)]);
      if (done.has(f.row)) {                       // its own message is there: only the answers are added
        const m = f.row.querySelector(':scope > .field-msg:not(.spacer)');
        if (m && !m.querySelector('.also-fix')) m.append(...fixBtns().flat());
        continue;
      }
      done.add(f.row);
      f.row.classList.add('warned');
      const msg = el('div.field-msg.warn', {}, ...moreText(words(g.message)), ...fixBtns());
      const old = f.row.querySelector(':scope > .field-msg.spacer');
      if (old) old.replaceWith(msg); else f.row.append(msg);
    }
  }
  sumMarks();
}
/** A field that needs a change inside a closed group is said on the group's title (the message under the field
 *  would be hidden: the Interpolation node distance under "Advanced interpolation settings"). */
document.addEventListener('toggle', (e) => { if (e.target && e.target.tagName === 'DETAILS') sumMarks(); }, true);
function sumMarks() {
  for (const m of $$('summary > .sum-err')) m.remove();
  const count = new Map();
  for (const r of $$('.form-row.invalid')) {
    let d = r.parentElement && r.parentElement.closest('details');
    let top = null;
    while (d) { if (!d.open) top = d; d = d.parentElement && d.parentElement.closest('details'); }
    if (top) count.set(top, (count.get(top) || 0) + 1);
  }
  for (const [d, n] of count) {
    const s = d.querySelector(':scope > summary');
    if (s) s.append(el('span.sum-err', { text: n === 1 ? ' \u00b7 1 field needs a change' : ` \u00b7 ${n} fields need a change` }));
  }
}
const ALSO_AT = {
  'CFG-TRIM-006': {
    effectiveness_output: [{ key: 'symmetry', value: 'antisymmetric', label: 'Use antisymmetric' }, { key: 'effectiveness_output', value: 'lift', label: 'Measure on lift' }],
    symmetry: [{ key: 'symmetry', value: 'antisymmetric', label: 'Use antisymmetric' }],
  },
};
// focus has left the fields (a click on the page, a button, another step): the deferred messages go in place now
// (not between pointer down and up: the button being clicked would move away from under the pointer)
let ptrDown = false;
const placeDeferredMarks = () => {
  if (!S.marksDeferred || ptrDown) return;
  const ae = document.activeElement;
  if (ae && ae.matches && ae.matches('input, select, textarea') && ae.closest('.form-row')) return;
  markFields();
};
document.addEventListener('pointerdown', () => { ptrDown = true; }, true);
document.addEventListener('pointerup', () => { ptrDown = false; setTimeout(placeDeferredMarks, 0); }, true);
document.addEventListener('pointercancel', () => { ptrDown = false; }, true);
document.addEventListener('focusout', () => setTimeout(placeDeferredMarks, 0));
// Switching to Beam can focus its first box automatically. Only a user interaction with the box
// counts as having tried to fill it; that initial focus/blur must not paint the row red.
document.addEventListener('pointerdown', (e) => {
  if (S.deferBeamMissing && BEAM_REQ.includes(e.target?.name)) S.beamEngaged.add(e.target.name);
}, true);
document.addEventListener('keydown', (e) => {
  if (S.deferBeamMissing && BEAM_REQ.includes(e.target?.name)) S.beamEngaged.add(e.target.name);
}, true);
document.addEventListener('focusout', (e) => {
  const key = e.target?.name;
  if (S.deferBeamMissing && S.beamEngaged.has(key)) {
    S.beamTouched.add(key);
    setTimeout(() => markFields(), 0);
  }
});

function renderDiag(d) {
  const view = clear($('#diagView'));
  const list = d.diagnostics.filter((g) => !g.caused_by).sort((a, b) => (SEV_ORDER[a.severity] ?? 9) - (SEV_ORDER[b.severity] ?? 9));
  // "default applied" notes only for fields this job reads (the form hides the others: plate keys on a built-in wing,
  // Flutter methods outside mode all), the value in words (no quotes, brackets or True / False)
  const r = route();
  const unread = (g) => {
    const k = r && g.field ? r.groups.flatMap((x) => x.keys).find((x) => x.key === g.field) : null;
    return !!k && (offForStructure(k, editor.structure() || 'goland') || !methodUsesKey(r, effMode(), k.key, S.m.values, S.models?.aero_method_keys || {}));
  };
  const noStruct = !!structureBlock();       // U97: a check of the route's default structure is not about this case
  const main = list.filter((g) => !isDefaultNote(g) && !(noStruct && g.code === 'CFG-SYM-002')), defs = list.filter((g) => isDefaultNote(g) && !unread(g))
    .map((g) => ({ ...g, message: String(g.message).replace(/the default (.*) is used\.$/, (m, x) => `the default ${x.replace(/^\[(.*)\]$/, '$1').replace(/'/g, '')
      .replace(/^True$/, 'on').replace(/^False$/, 'off')} is used.`) }));
  view.append(el('div.verdict'), el('div#diagRunReviews'));
  renderDiagVerdict();
  const table = (items) => {
    const tb = el('tbody');
    for (const g of items) {
      const line = g.location && g.location.line;
      const key = diagKey(g);
      const step = key ? stepOfKey(key) : null;
      const go = step ? () => goField(key) : line ? () => gotoLine(line) : null;
      tb.append(el('tr' + (go ? '.clickable' : ''), { onclick: go, title: step ? `Go to the field on the ${STEP_NAME(step)} step` : line ? 'Show the line in the config' : '' },
        el('td', {}, el('span.chip.' + g.severity, { text: g.severity })),
        el('td', {}, el('div', { text: words(g.message) }), splitHint(g).plain ? el('div.hint-t', { text: `→ ${words(splitHint(g).plain)}` }) : null,
          splitHint(g).cfg ? el('div.hint-t.cfgkey', { text: `config line: ${splitHint(g).cfg}` }) : null,
          el('div.cfgkey.mono.small.dim', { text: `${g.code}${g.field ? ` · ${g.field}` : ''}` })),
        el('td.where', {}, step ? `${STEP_NAME(step)} →` : line ? el('span.cfgkey', { text: `config line ${line}` }) : '')));
    }
    return el('table', {}, el('thead', {}, el('tr', {}, ['severity', 'message', 'where'].map((h) => el('th', { text: h })))), tb);
  };
  if (main.length) view.append(table(main));
  if (defs.length) view.append(el('details.diag-defaults', {}, el('summary', { text: `show ${defs.length} default${defs.length > 1 ? 's' : ''} applied` }), table(defs)));
}

function gotoLine(line) {
  showPane('config');
  const ta = $('#cfgText');
  const lines = ta.value.split('\n');
  let a = 0;
  for (let i = 0; i < line - 1 && i < lines.length; i++) a += lines[i].length + 1;
  const b = a + (lines[line - 1] || '').length;
  ta.focus(); ta.setSelectionRange(a, b);
  ta.scrollTop = Math.max(0, (line - 4) * 19.5);
}

// ---- Config text: read-only view of the case as it is saved and run; "Edit as text" opens it with Apply / Revert (A108)
function textEditBar() {
  let bar = $('#cfgTextBar');
  if (!bar) {
    bar = el('div#cfgTextBar.cfgbar');
    $('#cfgText').before(bar);
  }
  clear(bar);
  const ed = S.textEdit;
  if (!ed) {
    $('#cfgText').readOnly = true;
    // U7: the output folder the run really uses, and the one the text holds until then; U21: what is not written
    const nm = ($('#runName')?.value || '').trim() || '<run name>';
    const od = String(S.m.values.output_dir ?? '').trim(), want = `../../output/studio_${nm}`;
    bar.append(el('span.dim', {}, 'The case as it is saved and run; settings not written in it run at their defaults. ',
      `Output: the run writes to output/studio_${nm}/`,
      od && od !== want ? ` and sets output_dir to it (the text holds ${od} until then).` : '.'),
    el('button.btn.small', { type: 'button', onclick: enterTextEdit }, 'Edit as text'));
  } else {
    $('#cfgText').readOnly = false;
    const dirty = $('#cfgText').value !== ed.before;
    bar.append(el('span' + (dirty ? '.chg' : '.dim'), { text: dirty ? 'Edited: Apply to use the text in the case, Revert to drop it.' : 'Editing the text. Apply when done.' }),
      el('button.btn.small.primary', { type: 'button', disabled: !dirty, onclick: () => leaveTextEdit(true) }, 'Apply'),
      el('button.btn.small', { type: 'button', onclick: () => leaveTextEdit(false) }, dirty ? 'Revert' : 'Done'));
  }
}
function enterTextEdit() {
  S.textEdit = { before: $('#cfgText').value };
  textEditBar();
  $('#cfgText').focus();
}
/** apply = true: parse the edited text into the case; false: restore it; undefined (leaving the Run step): apply if edited. */
function leaveTextEdit(apply) {
  const ed = S.textEdit;
  if (!ed) return;
  S.textEdit = null;
  const dirty = $('#cfgText').value !== ed.before;
  if (dirty && apply === false) $('#cfgText').value = ed.before;
  else if (dirty) { syncText(); if (apply === undefined) toast('Config text edits applied to the case.'); }
  textEditBar();
  updateRunGate();
}

function showPane(name) {
  // edits in Config text stay pending (Run is blocked until Apply / Revert) while other Run panes are looked at
  if (name !== 'config' && S.textEdit && $('#cfgText').value === S.textEdit.before) leaveTextEdit();
  for (const b of $$('#bottomSeg button')) b.classList.toggle('active', b.dataset.pane === name);
  for (const p of $$('#ws-run .pane')) p.hidden = p.dataset.pane !== name;
}

// ---------------------------------------------------------------- runs
function logLine(text) {
  // result lines ("summary.rfa_fit_error  0.0098") are values, not messages: never coloured as errors
  if (/^summary\.(?!notices)/.test(text)) return document.createTextNode(text + '\n');
  // "0 errors, 0 warnings" is a pass, not an error (B01 / A38 / A93)
  const t = text.replace(/\b0 (errors?|warnings?)\b/gi, '');
  // red for a failure line only, not for a result that names an error ("error against the re-solved FE model 0.00 %")
  const bad = /^\s*(ERRORS?\b|Traceback|[\w.]*(Error|Exception)\s*:|== error\b)|\bfailed\b|_failed\b|exited with code [1-9]/i;
  const cls = /preflight: passed/i.test(text) ? 's' : bad.test(t) ? 'e' : /warn/i.test(t) ? 'w' : /^\[studio\]|done|finished|critical|flutter at/i.test(text) && text.length < 160 ? 's' : '';   // a long explanation that names the critical speed is no result
  const msg = logMessage(text);
  if (msg) return msg;
  return cls ? el('span.' + cls, { text: text + '\n' }) : document.createTextNode(text + '\n');
}
/** A solver message line of the log in form words (F5): the level the solver gave ("NOTICE:", "warning:", "ERROR:",
 *  the "[CFG-...]" lines of the check) sets the colour, the code and config keys show only with "Config keys" on,
 *  and a long message is its first sentence with "more". null for any other line (printed as the solver wrote it). */
function logMessage(text) {
  const ind = (text.match(/^\s*/) || [''])[0];
  const key = (t) => el('span.cfgkey', { text: t });
  let m;
  if ((m = /^\s*(?:note|NOTICE:)\s+(CFG-[A-Z]+-\d+)(?::\s*(.*)|\s+\(as above\))$/.exec(text)))
    return logMsgLine(ind, 'n', m[2] == null ? 'Notice (as above)' : 'Notice', m[2] == null ? '' : m[2], key(` ${m[1]}`));
  if ((m = /^\s*warning:\s*(.+)$/i.exec(text)) && !/^\s*warnings?\s*\(/i.test(text)) return logMsgLine(ind, 'w', 'Warning', m[1]);
  if ((m = /^\s*notice:\s*(.+)$/i.exec(text))) return logMsgLine(ind, 'n', 'Notice', m[1]);
  if ((m = /^\s*ERROR:\s*(.+)$/.exec(text))) return logMsgLine(ind, 'e', 'Error', m[1], null, true);
  if ((m = /^\s*Field:\s*(\S+)\s*$/.exec(text)) && stepOfKey(m[1]))
    return el('span.e', {}, `${ind}Field: ${fieldLabel(m[1])}`, key(` (${m[1]})`), '\n');
  if (/^\s*(Example|Hint):\s/.test(text)) return el('span.cfgkey', { text: text + '\n' });
  if ((m = /^(\s*)\[(CFG-[A-Z]+-\d+)\](\s+\[[^\]]*\])?(\s+\([^)]*:\d+\))?\s*(.*)$/.exec(text))) {
    const lvl = S.logLevel || 'n';
    return logMsgLine(ind, lvl, '', m[5], key(`[${m[2]}]${m[3] || ''}${m[4] || ''} `), lvl === 'e');
  }
  if ((m = /^(NOTICES: \d+)(\s+\(use --show-defaults.*\))$/.exec(text))) return el('span', {}, m[1], key(m[2]), '\n');
  if ((m = /^\s*(ERRORS|WARNINGS|NOTICES) \(\d+\)\s*$/.exec(text))) S.logLevel = { ERRORS: 'e', WARNINGS: 'w', NOTICES: 'n' }[m[1]];
  return null;
}
/** A message of more than one sentence at a field: its first sentence, the rest behind "more" (no long paragraphs). */
function moreText(t) {
  t = String(t || '').replace(/\s+/g, ' ').trim();
  let first = firstClause(t);
  if (first.length > 140) {                   // one sentence that runs on: cut at its first ": " outside brackets
    let depth = 0;
    for (let i = 0; i < first.length - 1; i++) {
      const c = first[i];
      if (c === '(' || c === '[') depth++; else if (c === ')' || c === ']') depth--;
      else if (c === ':' && first[i + 1] === ' ' && !depth && i > 30) { first = first.slice(0, i); break; }
    }
  }
  const rest = t.slice(first.length).replace(/^[.;:]?\s*/, '');
  if (t.length <= 160 || !rest || rest.length < 30) return [t];
  const more = el('span.logmore-t', { hidden: true, text: ` ${rest}` });
  const btn = el('button.btn.linkish.logmore', { type: 'button', text: ' more', title: 'Show the whole message',
    onclick: () => { more.hidden = false; btn.remove(); } });
  return [`${first}.`, btn, more];
}
function logMsgLine(ind, lvl, head, body, code = null, whole = false) {
  const t = words(body);
  let first = whole ? t : firstClause(t);
  if (!whole && first.length > 110) {        // one sentence that runs on: cut at its first ": " outside brackets
    let depth = 0;
    for (let i = 0; i < first.length - 1; i++) {
      const c = first[i];
      if (c === '(' || c === '[') depth++; else if (c === ')' || c === ']') depth--;
      else if (c === ':' && first[i + 1] === ' ' && !depth && i > 30) { first = first.slice(0, i); break; }
    }
  }
  const rest = t.slice(first.length).replace(/^[.;:]?\s*/, '');
  const cls = { e: 'e', w: 'w', n: 'nt' }[lvl] || '';
  const line = el('span' + (cls ? '.' + cls : ''), {}, ind, head ? `${head}${code ? '' : ':'}` : '', code, head ? (code ? ': ' : ' ') : '', rest ? `${first}.` : t);
  if (rest) {
    const more = el('span.logmore-t', { hidden: true, text: ` ${rest}` });
    const btn = el('button.btn.linkish.logmore', { type: 'button', text: ' more', title: 'Show the whole message',
      onclick: () => { more.hidden = false; btn.remove(); } });
    line.append(btn, more);
  }
  line.append('\n');
  return line;
}
/** Appends run-log lines; the result-value dump at the end (summary.* lines and tables, also written to results.txt and
 *  shown in Results) is folded under one line (A123). */
function appendLog(lv, lines) {
  const frag = document.createDocumentFragment();
  let f = S.logFold && S.logFold.det.isConnected && lv.lastElementChild === S.logFold.det ? S.logFold : null;
  let pending = '';
  const seen = S.logSeen && S.logSeen.lv === lv && lv.firstChild ? S.logSeen : (S.logSeen = { lv, notes: new Set() });
  for (let ln of lines) {
    // the solver repeats each preflight notice at the end of the log: shown once, the repeat names it only
    const nm = /^\s*(?:note|NOTICE:)\s+(CFG-[A-Z]+-\d+:.*)$/.exec(ln);
    if (nm) {
      if (seen.notes.has(nm[1])) ln = `${ln.match(/^\s*/)[0]}NOTICE: ${nm[1].split(':')[0]} (as above)`;
      else seen.notes.add(nm[1]);
    }
    const isSum = (f && f.inTable) || /^(table )?summary\./.test(ln) || /^(status|elapsed_s)\s+\S+\s*$/.test(ln);
    if (!isSum && f && !ln.trim()) { pending += '\n'; continue; }
    if (isSum) {
      if (!f) {
        const body = el('pre.logfoldbody');
        const head = el('summary', { text: 'Result values' });
        f = S.logFold = { det: el('details.logfold', {}, head, body), body, head, n: 0, inTable: false };
        frag.append(f.det);
      }
      if (pending) { f.body.append(pending); pending = ''; }
      f.body.append(logLine(ln));
      if (/^table summary\./.test(ln)) f.inTable = true;
      else if (f.inTable && ln.trim() === 'end') f.inTable = false;
      f.n++;
      f.head.textContent = `Result values (${f.n} lines, the same as in Results and results.txt)`;
      continue;
    }
    if (pending) { frag.append(pending); pending = ''; }
    f = null;
    frag.append(logLine(ln));
  }
  if (pending) frag.append(pending);
  lv.append(frag);
}

/** What stops Run: the error rows of the one readiness answer (readiness()), each with where to change it. */
function runBlockers() { return readiness().blockers; }
/** A checker error that only repeats a missing input (no structure file, no nonlinear element ...). */
function coveredByMissing(g, missing) {
  const rows = missing.filter((b) => b.rows).map((b) => b.rows);
  if (rows.some((k) => new RegExp(`^${k}\\d+$`).test(g.field || ''))) return true;
  // a load or rotor that is not there yet explains only the error about it
  return missing.some((b) => !['load', 'rotor'].includes(b.rows)) && (!g.field || /^(structure|structure_file|units|nonlinear\d*)$/.test(g.field));
}
/** Inputs the job cannot run without (structure, its file, the freeplay element ...). */
function singleHingeShortcut() {
  const v = S.m.values;
  if (!String(v.freeplay_deg ?? '').trim()) return false;
  let names = String(v.hinge_dof ?? '').split(',').map((x) => x.trim()).filter(Boolean);
  if (names.length === 1 && names[0].toLowerCase() === 'all') names = caseControlNames();
  return names.length === 1 && caseControlNames().includes(names[0]);
}

function missingInputs() {
  const out = [];
  if (skippedSteps().has('structure')) return out;
  const st = editor.structure();
  if (structurePending()) out.push({ step: 'structure', text: structureFree() ? 'choose a structure or draw a lifting surface' : 'choose a structure' });
  else if (sourceKind(st) === 'file' && !String(S.m.values.structure_file || '').trim() && !structureFree()) out.push({ step: 'structure', text: `add the ${STRUCT_TEXT[st] || st} file` });
  else if (unitsMissing()) out.push({ step: 'structure', text: S.pv?.structure?.extent > 200 ? 'choose the unit system of the FE file (read as metres the structure is too large)' : 'choose the unit system of the FE file' });
  const mdl = String(S.m.values.model || '').toLowerCase();
  // an aero deck brings its own controls: they are known once the server has read it (not "add one" meanwhile)
  if (mdl === 'ase' && plantMixed() && !plantRoute() && !structurePending() && !hasControls() && !hasEffectors()) {
    out.push(deckControlsUnread()
      ? { step: 'aero', text: S.pvError ? 'the aero deck could not be read, so its control surfaces are not known' : 'waiting for the aero deck to be read (its control surfaces are not known yet)', wait: !S.pvError }
      : { step: 'aero', text: deckInUse() ? 'the aero deck has no control surface (AESURF / AESURFZ): the loop actuates one' : 'add a control surface (the loop actuates one)' });
  }
  // freeplay on a modal / FE structure: the gap sits in a nonlinear element (control hinge, grid-node DOF or CELAS)
  if (mdl === 'freeplay' && !plantRoute() && !structurePending()
      && !Object.keys(S.m.values).some((k) => /^nonlinear\d+$/.test(k)) && !singleHingeShortcut())
    out.push({ step: 'analysis', rows: 'nonlinear', text: 'add a nonlinear element or set one control hinge and its freeplay half-gap' });
  // loads and rotors: rows that a new case does not have yet
  const mode = effMode(), has = (rx) => Object.keys(S.m.values).some((k) => rx.test(k));
  if (mdl === 'transient' && mode === 'frequency' && !has(/^load\d+$/)) out.push({ step: 'analysis', rows: 'load', text: 'add a load (a force, a control rotation or a prescribed motion)' });
  if (mdl === 'transient' && mode === 'force' && !has(/^(load|command)\d+$/)) out.push({ step: 'analysis', rows: 'load', text: 'add a load or a control command' });
  if (mdl === 'ase' && mode === 'force' && !has(/^((load|command|store)\d+|store_(mass|node|at))$/)) out.push({ step: 'analysis', rows: 'load', text: 'add a load, a store to release or a control command' });
  if (mdl === 'whirl' && mode === 'airframe' && !has(/^rotor\d+$/)) out.push({ step: 'analysis', rows: 'rotor', text: 'add a rotor' });
  return out;
}

/** Run buttons, the gate line under them, both verdict boxes and the Diagnostics header: all from one readiness()
 *  answer, so no screen says "Not ready" beside an enabled Run or a clean check (P45 / A105). */
function updateRunGate(R = readiness()) {
  S.ready = R;
  const running = ['running', 'starting'].includes(S.job?.status);
  const blockers = R.blockers;
  const why = blockers.map((b) => b.text).join('; ');
  for (const id of ['#btnRun', '#btnRunBig']) {
    const b = $(id);
    if (!b) continue;
    b.disabled = running || blockers.length > 0;
    b.title = blockers.length ? `Blocked: ${why}` : '';
  }
  const g = $('#runGate');
  if (g) {
    g.hidden = running || !blockers.length;
    clear(g);
    if (blockers.length) g.append(el('b', { text: 'Run is blocked: ' }), `${why}. `,
      el('button.btn.small', { type: 'button', onclick: blockers[0].go }, blockers[0].goLabel));
  }
  const vb = $('#runVerdict');
  if (vb) { vb.className = 'runverdict ' + R.verdict.cls; vb.textContent = R.verdict.text; }
  S.reviewCount = R.review;
  renderChecklist(R);
  renderRunVerdictSide();
  renderDiagVerdict();
}
async function run() {
  const blockers = runBlockers();
  if (blockers.length) { toast(`Cannot run yet: ${blockers.map((b) => b.text).join('; ')}.`, true); updateRunGate(); blockers[0].go(); return; }
  if ($('#btnRun').disabled) return;
  $('#btnRun').disabled = $('#btnRunBig').disabled = true;
  // no title typed: the suggested one (shown as the Case title placeholder) goes into the case, so the results carry it
  if (!String(S.m.values.title || '').trim() && autoTitle()) {
    S.m.values.title = S.titleAuto = autoTitle();
    S.titleTask = taskKey();
    modelChanged({ tree: false, props: false, validate: false });
  }
  let text = $('#cfgText').value;
  const source = S.source;
  let name = $('#runName').value.trim() || slug(S.m.values.title) || 'model';
  name = name.replace(/[^A-Za-z0-9_-]+/g, '_');
  $('#runName').value = name;
  try {
    const d = await validate(false);
    if (!d) { toast('Could not validate the current case. Check it and run again.', true); return; }
    const late = readiness().blockers;          // the check just made may name an error the edits brought in
    if (late.length) {
      toast(`Cannot run yet: ${late.map((b) => b.text).join('; ')}.`, true);
      updateRunGate();
      late[0].go();
      return;
    }
    // A finished run is never replaced silently: ask, name the run that would go, default = run under a new name.
    let info = null;
    try { info = await api.runExists(name); } catch { /* server unreachable: the run call below reports it */ }
    // a case saved under this name (no results yet) is this case: running it fills that folder, nothing is lost
    const ownSave = info && !info.has_output && S.nameOwner?.name === name;
    if (info && info.exists && !ownSave) {
      const fresh = await freeRunName(name);
      const ans = await askReplaceRun(info, fresh);
      if (!ans) { toast('Run not started.'); return; }
      if (ans === 'new') { name = fresh; $('#runName').value = name; }
    }
    const anim = $('#optAnimations');
    text = pinOutputDir(name);
    const r = await api.run(text, name, source, !!(anim && anim.checked));
    S.lastRunName = name;
    markSaved(text, name);      // the run saved the case: opening another one afterwards does not ask
    S.nameOwner = { name, text }; S.runNameTyped = false; S.nameKey = ''; S.nameInfo = null;
    S.job = { id: r.id, name: r.name, next: 0, status: 'running', output_dir: r.output_dir, caseSeq: S.loads, task: taskKey() };
    clearLogOwner();
    clear($('#logView'));
    showPane('log');
    setJobUi('running');
    toast(`started ${r.name} → ${r.output_dir}`);
    pollJob();
  } catch (e) { toast(`run: ${e.message}`, true); }
  finally {
    $('#btnRun').disabled = $('#btnRunBig').disabled = ['running', 'starting'].includes(S.job?.status);
    updateRunGate();
  }
}

async function pollJob() {
  clearTimeout(S.jobTimer);
  const j = S.job; if (!j) return;
  try {
    const r = await api.job(j.id, j.next);
    const lv = $('#logView');
    const atBottom = lv.parentElement.scrollTop + lv.parentElement.clientHeight >= lv.parentElement.scrollHeight - 30;
    appendLog(lv, r.lines);
    if (atBottom) lv.parentElement.scrollTop = lv.parentElement.scrollHeight;
    j.next = r.next; j.status = r.status; j.has_results = r.has_results;
    j.tail = [...(j.tail || []), ...(r.lines || [])].slice(-300);   // the failure line of a failed run is read from it
    if (r.status === 'running' || r.status === 'starting') {
      $('#jobBadge').textContent = `Running ${j.name} · ${durText(r.elapsed)}`;
      $('#runState').textContent = j.caseSeq === S.loads ? `Running ${j.name}…` : `${j.name} (the case open before) is running. Run is free when it ends.`;
      j.progress = r.progress || j.progress || null; j.elapsed = r.elapsed;
      renderRunProgress();
      S.jobTimer = setTimeout(pollJob, 600);
      return;
    }
    if (r.progress) j.progress = r.progress;
    j.elapsed = r.elapsed;
    setJobUi(r.status, r);
  } catch (e) {
    if (e.status === 404 && j.quiet) { S.job = null; return; }   // finished run restored after a server restart: nothing to show
    if (e.status === 404) {
      j.status = 'unavailable';
      setJobUi(j.status);
      $('#runState').textContent = 'The server no longer has this job. Check Results for completed runs.';
    } else {
      if (e.status == null) console.error(e);   // a fault of this page, not of the server, is not hidden by the retry
      $('#jobBadge').hidden = false; $('#jobBadge').textContent = `Reconnecting to ${j.name}…`;
      $('#runState').textContent = 'Reconnecting to the run log…';
      S.jobTimer = setTimeout(pollJob, 2000);
    }
  }
}

const RUN_FAILED = new Set(['failed', 'run_failed', 'preflight_failed']);
/** The last run of this window was deleted on the Results step (Q89): the chip says so and no longer offers its results. */
export function forgetDeletedRuns(names) {
  const j = S.job;
  if (!j || j.status === 'running' || !j.output_dir || !names.includes(j.output_dir.split('/').pop())) return;
  j.has_results = false; j.deleted = true;
  const badge = $('#jobBadge');
  badge.className = 'badge idle'; badge.textContent = `Last run ${j.name}: deleted`; badge.title = 'This run was deleted: open the list of runs';
  $('#btnOpenResult').hidden = true; $('#btnResultBig').hidden = true;
  $('#runState').textContent = `${j.name}: deleted on the Results step.`;
}
function setJobUi(status, r) {
  const badge = $('#jobBadge');
  badge.hidden = false;                        // the last-run chip shows once there is a run in this window
  const running = status === 'running';
  $('#btnRun').disabled = running;
  $('#btnCancel').hidden = !running;
  $('#btnRunBig').disabled = running;
  $('#btnCancelBig').hidden = !running;
  // a run of the case that was open before another one was loaded: named as such, never shown as this case's run
  const other = !!S.job && S.job.caseSeq !== S.loads;
  $('#btnCancelBig').textContent = other && S.job ? `Stop ${S.job.name}` : 'Stop';
  if (running) {
    badge.className = 'badge run'; badge.textContent = `Running ${S.job.name}`; badge.title = 'Show the run log'; $('#btnOpenResult').hidden = true;
    $('#btnResultBig').hidden = true;
    $('#runState').textContent = other ? `${S.job.name} (the case open before) is running. Run is free when it ends.` : `Running ${S.job.name}… the log is on the Run log tab.`;
    if (!other) renderRunCause(null);          // the failure of the run before is not this run's
    renderRunVerdictSide();
    renderRunProgress();
    return;
  }
  const ok = status === 'done';
  // a finished run always writes results.txt: without it the run was deleted since (Q89, e.g. restored after a reload)
  const gone = ok && !!S.job && S.job.has_results === false;
  if (gone) S.job.deleted = true;
  badge.className = 'badge ' + (gone ? 'idle' : ok ? 'ok' : 'err');
  const word = gone ? 'deleted' : { done: 'finished', failed: 'failed', cancelled: 'cancelled', unavailable: 'lost' }[status] || status.replace('_', ' ');
  badge.textContent = `Last run ${S.job ? S.job.name : ''}: ${word}${r && r.elapsed != null && !gone ? `, ${durText(r.elapsed)}` : ''}`;
  badge.title = gone ? 'This run was deleted: open the list of runs' : ok && S.job && S.job.has_results ? 'Open the results of this run' : 'Show the run log';
  $('#btnOpenResult').hidden = !(S.job && S.job.has_results);
  const big = $('#btnResultBig');
  big.hidden = other || $('#btnOpenResult').hidden;
  // a failed run has no results to open: the button is a plain one to its failure page, not the green next step
  big.className = ok ? 'btn acid big' : 'btn big';
  big.textContent = ok ? 'Open results →' : 'Failure details →';
  big.title = ok ? '' : 'The Results step shows the error line and the full log of this run';
  // it appears where Stop was: a click meant for Stop must not open the results (A69)
  if (!big.hidden) { big.disabled = true; setTimeout(() => { big.disabled = false; }, 1000); }
  $('#runState').textContent = !S.job ? '' : other ? `${S.job.name} (the case open before) ${word}.`
    : `${S.job.name}: ${word}${r && r.elapsed != null && !gone ? ` in ${durText(r.elapsed)}` : ''}.`;
  renderRunCause(!ok && !other && RUN_FAILED.has(status) ? S.job : null);
  if (other) setLogOwner(`Log of ${S.job.name}, the case open before`);
  renderRunVerdictSide();
  S.outputs = null;                          // run times of the case summary include this run
  if (S.job && S.job.quiet) delete S.job.quiet;   // restored after a reload: no second "finished" toast
  else if (ok) toast(`run ${S.job.name} finished`);
  else toast(`${S.job ? S.job.name : 'run'}: ${word}`, true);
  if (ok) noteRunCritical(S.job);
  renderRunProgress();
  if (hooks.onRunFinished) hooks.onRunFinished(S.job);
  // U90: a run of another task / method of this case (e.g. restored after a reload) is said as such
  if (S.job && !other && S.job.task && S.job.task !== taskKey()) jobOfOtherTask(S.job.task);
}

/** Progress of the run on the Run step (P34): stage n of N, a bar (stages, refined by the items of the current
 *  stage), the item count, elapsed time and the usual time of this task.  After the run it says where a stopped or
 *  failed run ended; a finished run needs no bar.  Kept on S.job, so it comes back after leaving the step or a
 *  reload (the job poll restores it). */
function renderRunProgress() {
  const box = $('#runProgress');
  if (!box) return;
  const j = S.job;
  const running = j && ['running', 'starting'].includes(j.status);
  const p = j && j.progress;
  if (!j || j.status === 'done' || (!running && !p)) { box.hidden = true; clear(box); return; }
  const si = Number(p?.stage_index), sn = Number(p?.stage_count);
  const id = Number(p?.item_done), it = Number(p?.item_total);
  const hasStage = Number.isFinite(si) && Number.isFinite(sn) && sn > 0;
  const hasItems = Number.isFinite(id) && Number.isFinite(it) && it > 0;
  let frac = hasStage ? (Math.max(0, si - 1) + (hasItems ? Math.min(1, id / it) : 0)) / sn : null;
  if (frac !== null) frac = Math.max(0.02, Math.min(1, frac));
  let stage = p && p.stage ? String(p.stage) : '';
  let sIdx = si;
  // a failed run still writes its last stage ("Writing results"): the stage it failed in is the last
  // "[stage i/n] name" line of the run log before the error
  if (!running && hasStage && /fail/.test(j.status)) {
    const log = $('#logView')?.textContent || '';
    const cut = log.search(/Traceback|^\S*Error:/m);
    const m = [...(cut > 0 ? log.slice(0, cut) : '').matchAll(/\[stage (\d+)\/(\d+)\] ([^\n]+)/g)].pop();
    if (m && Number(m[1]) < si) { sIdx = Number(m[1]); stage = m[3].trim(); frac = Math.max(0.02, (sIdx - 1) / sn); }
  }
  const stageText = stage ? (hasStage ? `Stage ${si} of ${sn}: ${stage}` : stage) : running ? 'Starting…' : '';
  const items = hasItems ? `${id} of ${it}${p.item_what ? ` ${p.item_what}` : ''}` : '';
  const el_ = Number(j.elapsed);
  const ex = S.expectRun && S.expectRun.task === taskKey() && j.caseSeq === S.loads ? S.expectRun.sec : null;
  let time = Number.isFinite(el_) ? `${durText(el_)} elapsed` : '';
  if (running && ex) time += el_ > 1.5 * ex && el_ > ex + 10 ? ` · longer than usual (about ${durText(ex)})` : ` · usually about ${durText(ex)}`;
  const word = !running ? ({ cancelled: 'Stopped', failed: 'Failed', run_failed: 'Failed', preflight_failed: 'Stopped by the check',
    unavailable: 'Lost' }[j.status] || 'Ended') : '';
  box.hidden = false;
  box.className = 'runprog' + (running ? '' : ' ended');
  box.replaceChildren(...[
    el('div.rp-stage', { text: running ? stageText : `${word}${stage ? ` during ${hasStage ? `stage ${sIdx} of ${sn} (${stage})` : stage}` : ''}` }),
    el('div.rp-track', { role: 'progressbar', 'aria-valuemin': '0', 'aria-valuemax': '100',
      'aria-valuenow': frac === null ? null : String(Math.round(frac * 100)), 'aria-label': 'Run progress' },
      el('div.rp-fill' + (frac === null ? '.indet' : ''), { style: frac === null ? '' : `width:${(frac * 100).toFixed(1)}%` })),
    items ? el('div.rp-items', { text: running ? items : `${items} done when it ${word === 'Stopped' ? 'was stopped' : 'ended'}` }) : null,
    time ? el('div.rp-time', { text: time }) : null].filter(Boolean));
}

/** The case in the editor changed (opened, new): the log, status and "Open results" of a run of the case open before
 *  are cleared when that run has ended, or labelled as that case's while it still runs. */
function jobViewSync() {
  const j = S.job;
  if (!j || j.caseSeq === S.loads) return;
  if (['running', 'starting'].includes(j.status)) {
    setLogOwner(`Log of ${j.name}, the case open before (still running)`);
    setJobUi('running');
    return;
  }
  clear($('#logView')); clearLogOwner();
  $('#btnResultBig').hidden = true; $('#btnCancelBig').hidden = true;
  if ($('#runProgress')) $('#runProgress').hidden = true;
  $('#runState').textContent = '';
  renderRunCause(null);
}

/** Why a run failed, from its log: the exception line (else the `error` line), without the Python class name,
 *  with a leading config key ("nonlinear1: ...") said in form words and a button to that input. */
function runFailCause(lines) {
  const ls = (lines || []).map((x) => String(x).trim()).filter(Boolean);
  let msg = '';
  // an input-caused failure (runner: "ERROR: sentence" then "Field: key"): the sentence, a button to that field
  for (let i = ls.length - 1; i >= 0; i--) {
    const m = /^ERROR:\s*(.+)$/.exec(ls[i]);
    if (!m) continue;
    const fk = /^Field:\s*(\S+)$/.exec(ls[i + 1] || '');
    const key = fk ? fk[1] : '';
    const ex = /^Example:\s*(.+)$/.exec(ls[i + 2] || '');
    if (key && stepOfKey(key)) return { words: words(m[1]), key, fix: ex ? msgWords(splitHint({ hint: ex[1], field: key }).plain || '') : '', go: { name: 'the field', fn: () => goField(key) } };
    msg = m[1];
    break;
  }
  for (let i = ls.length - 1; i >= 0 && !msg; i--) {
    const m = /^(?:[\w.]*(?:Error|Exception)|AssertionError)\s*:\s*(.+)$/.exec(ls[i]);
    if (m) msg = m[1];
  }
  if (!msg) for (let i = ls.length - 1; i >= 0 && !msg; i--) {
    const m = /^error\s+"?(.*?)"?$/.exec(ls[i]);
    if (m) msg = m[1].replace(/^[\w.]*(?:Error|Exception)\s*:\s*/, '');
  }
  if (!msg) return null;
  let key = '', go = null, say = msg;
  const ix = /^([a-z_]+?)(\d+)\s*:\s*(.*)$/.exec(msg), pk = /^([a-z_]+)\s*:\s*(.*)$/.exec(msg);
  if (ix && SCHEMAS[ix[1]]) {
    key = ix[1] + ix[2];
    say = `${SCHEMAS[ix[1]].label} ${ix[2]}: ${ix[3]}`;
    go = { name: kindTitle(ix[1]), fn: () => (fieldRow(key) ? goField(key) : goRows(ix[1])) };
  } else if (ix && /^(surface|control|station)$/.test(ix[1])) {
    key = ix[1] + ix[2];
    say = `${ix[1][0].toUpperCase()}${ix[1].slice(1)} ${ix[2]}: ${ix[3]}`;
    go = { name: STEP_NAME('aero'), fn: () => goField(key) };
  } else if (pk && stepOfKey(pk[1])) {
    key = pk[1];
    say = `${fieldLabel(key)}: ${pk[2]}`;
    go = { name: fieldLabel(key), fn: () => goField(key) };
  }
  return { words: words(say), key, go };
}
function renderRunCause(job) {
  let box = $('#runCause');
  if (!job) { box?.remove(); return; }
  const c = runFailCause(job.tail);
  if (!c) { box?.remove(); return; }
  if (!box) { box = el('div#runCause.runcause'); $('#runState').after(box); }
  clear(box);
  box.append(el('div.small', { text: 'The solver stopped with:' }), el('div.runcause-msg', { text: c.words }));
  if (c.fix) box.append(el('div.rhint', { text: `→ ${c.fix}` }));
  if (c.go) box.append(el('button.btn.small', { type: 'button', text: `Go to ${c.go.name}`, onclick: c.go.fn }));
  const warned = c.key && job.caseSeq === S.loads && ((S.lastDiag && S.lastDiag.diagnostics) || []).some((g) => g.field === c.key && g.severity === 'warning');
  box.append(el('div.dim.small', { text: `The check before the run ${warned ? 'warned about this' : 'did not catch this'}. The full log is on the Run log tab.` }));
}
function setLogOwner(text) {
  const lv = $('#logView');
  let o = $('#logOwner');
  if (!o) { o = el('div#logOwner.logowner.small'); lv.parentElement.insertBefore(o, lv); }
  o.textContent = text;
}
function clearLogOwner() { $('#logOwner')?.remove(); }

/** Side verdict of the Run panel: says "Running" while a run is on (B89), else the readiness. */
function renderRunVerdictSide() {
  const bv = $('#runVerdictSide');
  if (!bv) return;
  const j = S.job;
  if (j && ['running', 'starting'].includes(j.status)) {
    bv.className = 'runverdict run';
    bv.textContent = j.caseSeq === S.loads ? `Running ${j.name}…` : `Running ${j.name} (the case open before)`;
    return;
  }
  // just ran and unchanged since: the panel says so (not the pre-run "to review" count, A123)
  const same = j && j.caseSeq === S.loads && S.nameOwner && S.nameOwner.name === j.name && S.nameOwner.text === $('#cfgText')?.value;
  if (same && j.status === 'done') {
    bv.className = 'runverdict ok';
    bv.textContent = `Finished: ${j.name}`;
    return;
  }
  // failed and unchanged since: not "Ready to run" (the same case would fail again)
  if (same && (RUN_FAILED.has(j.status) || j.status === 'cancelled')) {
    bv.className = 'runverdict err';
    bv.textContent = RUN_FAILED.has(j.status) ? `Run failed: ${j.name}` : `Stopped: ${j.name}`;
    return;
  }
  const R = S.ready || readiness();
  bv.className = 'runverdict ' + R.verdict.cls;
  bv.textContent = R.verdict.cls === 'err' ? 'Not ready' : R.verdict.cls === 'warn' ? `Can run · ${R.review} to review`
    : R.verdict.cls === 'ok' ? 'Ready to run' : 'Checking…';
}

/** Task of the case as "model:mode" (the run-name and title proposals compare it). */
function taskKey() { return `${String(S.m.values.model || '').toLowerCase()}:${effMode()}`; }

/** The job card (Flutter, Gust, Transient loads ...) a "model:mode" key belongs to. */
function taskCard(k) {
  return (S.models?.tasks || []).find((t) => t.methods.some((m) => `${m.model}:${m.mode || ''}` === k
    || (m.model === k.split(':')[0] && !k.split(':')[1])))?.task;
}
/** "Gust · Discrete 1-cos" for a model / mode pair (a run that would be replaced is named with it). */
function taskLabelOf(model, mode) {
  model = String(model || '').toLowerCase(); mode = String(mode || '').toLowerCase();
  for (const t of S.models?.tasks || []) for (const m of t.methods) {
    if (m.model === model && (m.mode === mode || (!mode && m === t.methods.find((x) => x.model === model)))) {
      const a = t.title.replace(/\s*\(.*$/, ''), b = m.label.replace(/\s*\(.*$/, '');
      return sameText(a, b) ? a : `${a} · ${b}`;             // "Frequency response" once, as in Computes
    }
  }
  return [model, mode].filter(Boolean).join(' · ') || 'unknown task';
}
/** "Gust · Discrete 1-cos run of today 07:36" for a run_exists answer */
function runWhat(x) {
  const t = whenText(x.mtime);
  return `${x.model ? `${taskLabelOf(x.model, x.mode)} ${x.study ? 'parameter study' : 'run'}` : 'earlier run'}${t ? ` of ${t}` : ''}`;
}
/** "today 07:36" / "3 Dec 07:36" */
function whenText(t) {
  if (!Number.isFinite(t)) return '';
  const d = new Date(t * 1000), now = new Date();
  const hm = d.toLocaleTimeString([], { hour: '2-digit', minute: '2-digit', hour12: false });
  return d.toDateString() === now.toDateString() ? `today ${hm}` : `${d.getDate()} ${d.toLocaleString('en', { month: 'short' })} ${hm}`;
}
/** First free run name: base, base_2, base_3 ... (a trailing _N of the given name is replaced). */
async function freeRunName(name) {
  const base = name.replace(/_\d+$/, '');
  for (let i = 2; i < 200; i++) {
    const cand = `${base}_${i}`;
    try { if (!(await api.runExists(cand)).exists) return cand; } catch { return cand; }
  }
  return `${base}_${Date.now() % 100000}`;
}
/** In-page question before a finished run is replaced; resolves 'new' (default), 'replace' or null (cancel). */
function askReplaceRun(info, fresh) {
  return new Promise((resolve) => {
    const what = runWhat(info);
    const done = (v) => { dlg.close(); dlg.remove(); resolve(v); };
    const bNew = el('button.btn.primary', { type: 'button', onclick: () => done('new') }, `Run as “${fresh}”`);
    const dlg = el('dialog.askreplace', { 'aria-labelledby': 'askReplaceTitle' },
      el('h2#askReplaceTitle', { text: `A run named “${info.name}” exists` }),
      el('p', {}, `It holds the ${what}${info.title ? ` (“${info.title}”)` : ''}. Replacing it deletes those results.`),
      el('div.askbtns', {}, bNew,
        el('button.btn.danger', { type: 'button', onclick: () => done('replace') }, `Replace “${info.name}”`),
        el('button.btn.ghost', { type: 'button', onclick: () => done(null) }, 'Cancel')));
    dlg.addEventListener('cancel', (e) => { e.preventDefault(); done(null); });
    document.body.append(dlg);
    dlg.showModal();
    bNew.focus();
  });
}

/** Run name: proposes a free name when the name belongs to an existing run of another case or task (or of this case
 *  edited since), unless the user typed it; says under the field what a run under this name would replace. */
async function proposeRunName() {
  const rn = $('#runName');
  if (!rn || curStep !== 'run') return;
  const name = rn.value.trim();
  const text = $('#cfgText').value;
  const key = `${name}\n${text}`;
  if (!name || key === S.nameKey) return;
  S.nameKey = key;
  const seq = ++S.nameSeq;
  let info;
  try { info = await api.runExists(name); } catch { return; }
  if (seq !== S.nameSeq || rn.value.trim() !== name) return;
  const same = S.nameOwner && S.nameOwner.name === name && S.nameOwner.text === text;
  if (info.exists && !same && !S.runNameTyped && document.activeElement !== rn) {
    const otherTask = info.model && taskLabelOf(info.model, info.mode) !== taskLabelOf(S.m.values.model, effMode());
    const base = otherTask && autoRunName() ? autoRunName() : name;
    let fresh = base;
    if (base !== name) { try { if ((await api.runExists(base)).exists) fresh = await freeRunName(base); } catch { /* keep base */ } }
    else fresh = await freeRunName(name);
    if (otherTask) S.runNameAuto = base;              // generated again: it follows the task from here on (a _2 is kept)
    if (seq !== S.nameSeq || rn.value.trim() !== name || S.runNameTyped) return;
    rn.value = fresh;
    S.nameKey = `${fresh}\n${text}`;
    S.nameInfo = { name: fresh, exists: false, taken: info };
  } else S.nameInfo = { ...info, same };
  renderNameNote();
}
function renderNameNote() {
  const rn = $('#runName');
  if (!rn) return;
  let n = $('#runNameNote');
  if (!n) { n = el('div#runNameNote.namenote.small'); if ($('#runNotes')) $('#runNotes').append(n); else rn.closest('.form-row').after(n); }
  const i = S.nameInfo;
  const what = runWhat;
  n.className = 'namenote small' + (i && i.exists && !i.same ? ' warn' : '');
  n.textContent = !i ? '' : i.exists && i.same ? `Run name: the run of this case (${whenText(i.mtime)}); running again replaces it after asking.`
    : i.exists ? `Run name: replaces the ${what(i)}; Run asks first.`
    : i.taken ? `Run name: new name, “${i.taken.name}” holds the ${what(i.taken)}.` : '';
  n.hidden = !n.textContent;
  setOutDir(rn.value.trim());
}
/** Output folder line: breaks only after "output/" when the panel is narrow. */
function setOutDir(name) {
  const od = $('#runOutDir');
  if (od) pathLine(od, `output/studio_${name || '<run name>'}/`, 'Studio runs write here; the saved case (studio_runs/<run name>/) gets output_dir set to this folder, so a command-line run of it writes here too.');
  // the case file the run writes (a shipped example it is based on stays unchanged)
  const row = $('#runOutRow');
  let cf = $('#runCfgFile');
  if (row && !cf) {
    row.after(el('div.form-row', { id: 'runCfgRow' }, el('span.lbl', { text: 'Case file' }), cf = el('span.mono.small', { id: 'runCfgFile' })));
  }
  if (cf) {
    const n = name || '<run name>';
    pathLine(cf, `studio_runs/${n}/config_${n}.txt`, `Run writes the case here${S.source && /^configs\//.test(S.source) ? `; ${S.source} is left unchanged` : ''}.`);
  }
  if (!S.textEdit && $('#cfgText') && S.m) textEditBar();          // the Config text's output line follows the run name
}
/** A path on one line: shortened in the middle when the panel is narrow (the end, with the file name, stays),
 *  the full path in the tooltip and a button that copies it (paths are relative to the FLAAP folder). */
function pathLine(box, path, why) {
  const cut = Math.max(0, path.length - 16);
  box.classList.add('pathline');
  box.title = `${path} (in the FLAAP folder). ${why || ''}`.trim();
  box.replaceChildren(el('span.ph', { text: path.slice(0, cut) }), el('span.pt', { text: path.slice(cut) }),
    el('button.btn.small.ghost.pcopy', { type: 'button', title: `Copy ${path}`, 'aria-label': `Copy ${path}`, onclick: (e) => {
      e.stopPropagation();
      const done = () => toast(`Copied ${path}`);
      try { navigator.clipboard.writeText(path).then(done, () => toast('Copy is not allowed here; the path is in the tooltip.', true)); }
      catch { toast('Copy is not allowed here; the path is in the tooltip.', true); }
    } }, 'Copy'));
}

/** After a finished run: remember the aerodynamic Mach, the flight Mach and the reduced frequency of the critical
 *  flutter point, for the Run verdict (Mach mismatch) and the panel-wavelength check (ratio at the critical k). */
async function noteRunCritical(job) {
  const mm = job && /output[\\/](.+?)[\\/]?$/.exec(String(job.output_dir || ''));
  if (!mm) return;
  try {
    const r = await api.result(`output/${mm[1].split(String.fromCharCode(92)).join('/')}/results.txt`, String(Date.now()));
    const sm = (r && r.summary) || {};
    const key = Object.keys(sm).find((k) => /^flutter_.+_boundary$/.test(k) && sm[k] && typeof sm[k] === 'object' && sm[k].kind !== 'none');
    const b = key ? sm[key] : null;
    S.runCrit = b ? { k: Number(b.k), mach: Number(b.mach), machFlight: Number(b.mach_flight ?? NaN), name: job.name } : null;
  } catch { S.runCrit = null; }
  if (curStep === 'dlm') updateDlm();
  else if (curStep === 'run') renderRunReady();
}

/** Aerodynamic Mach differs from the flight Mach: from the preflight (CFG-FLIGHT-003, point or sweep) or, after a run,
 *  from its critical point. Returns {text, full} or null. */
function machMismatch() {
  // U41: advice only from the check of the text shown now (a reply for an older text names a Mach the case no longer has)
  const fresh = S.lastDiag && S.lastDiagText === $('#cfgText')?.value;
  const g = fresh ? (S.lastDiag.diagnostics || []).find((x) => x.code === 'CFG-FLIGHT-003') : null;
  const num = (x) => (Number.isFinite(x) ? fmt(x, 3) : '?');
  const machTxt = String(S.m.values.mach ?? '').trim(), aeroNow = machTxt === '' ? NaN : Number(machTxt);
  if (g) {
    // U41: a number, not the full stop after it ("but mach is 0.51." read as "0.51." gave NaN, shown as M = 0)
    const aeroM = /mach (?:is )?(-?\d+(?:\.\d+)?(?:e[+-]?\d+)?)/i.exec(g.message);
    if (aeroM && Number.isFinite(aeroNow) && Math.abs(Number(aeroM[1]) - aeroNow) > 1e-9) return null;   // not this case's Mach
    const sweep = /M = (\d+(?:\.\d+)?) \.\. (\d+(?:\.\d+)?)/.exec(g.message), point = /is M = (\d+(?:\.\d+)?)/.exec(g.message);
    const am = aeroM ? aeroM[1] : '?';
    if (sweep) return { text: `Aerodynamics at M = ${am}, flight M = ${sweep[1]} to ${sweep[2]}`, full: g.message,
      aero: Number(am), lo: Number(sweep[1]), hi: Number(sweep[2]) };
    if (point) return { text: `Aerodynamics at M = ${am}, flight M = ${point[1]}`, full: g.message,
      aero: Number(am), lo: Number(point[1]), hi: Number(point[1]), point: true };
  }
  const c = S.runCrit;
  if (c && Number.isFinite(c.machFlight) && Number.isFinite(c.mach)) {
    const beta = (x) => Math.sqrt(Math.abs(1 - x * x));
    if ((c.machFlight >= 1) !== (c.mach >= 1) || Math.abs(beta(c.machFlight) / Math.max(beta(c.mach), 1e-6) - 1) > 0.05) {
      return { text: `Aerodynamics computed at M = ${num(c.mach)}, flight M = ${num(c.machFlight)}`,
        full: `The last run (${c.name}) has its critical point at flight Mach ${num(c.machFlight)}, but the GAF table is at Mach ${num(c.mach)}. Re-run at the flutter Mach, or use a matched sweep (Flight conditions).`,
        aero: c.mach, lo: c.machFlight, hi: c.machFlight, crit: true };
    }
  }
  return null;
}

/** Is the aerodynamic Mach of this case kept on purpose (inline comment of the mach key, saved with the case)? */
function machKept() {
  const k = MACH_KEPT_RX.exec(S.m.comments?.mach || '');
  return !!k && Number(k[1]) === (Number(S.m.values.mach) || 0);
}

/** The one Mach statement (labels.machStatement) plus the two ways out: {text, judge, level, use, why, keepText}. */
function machAdvice(mm) {
  const a = Number.isFinite(mm.aero) ? mm.aero : 0;
  // judged at the flutter point of the last run when there is one, else over the flight Mach of the case
  const c = S.runCrit && Number.isFinite(S.runCrit.machFlight) ? S.runCrit.machFlight : null;
  const st = machStatement(c != null ? { aero: a, lo: c, hi: c, crit: true, kept: machKept() }
    : { aero: a, lo: mm.lo, hi: mm.hi, kept: machKept(), flutter: String(S.m.values.model || '').toLowerCase() === 'flutter' });
  const why = c != null ? `the flight Mach at the flutter point of run ${S.runCrit.name}` : mm.point ? 'the flight Mach of this speed' : 'the middle of the speed sweep; after the run Studio offers the flutter Mach';
  return { ...st, why, keepText: `Keep M = ${a}` };
}

// ================================================================ workflow pages: job, move, 3D, DLM, interpolation
// (everything below is the glue of the step-based workflow; the numerical work stays in the server)

const STATUS_2D = 'Wheel: zoom · drag empty space or right-drag: pan · F: fit · Del: delete · Esc: cancel';
const STATUS_3D = '3D: drag empty space to rotate · right-drag or Shift-drag: pan · wheel: zoom · click an item, then drag a handle (the axis arrows move it along x / y / z)';
const R6 = (x) => Math.round(x * 1e6) / 1e6;
const addv = (a, d) => a.map((x, i) => R6(x + d[i]));

// ---------------------------------------------------------------- job page
// Korean subtitle of each task card (the task list itself comes from specs.TASKS via /api/models).
const TASK_KO = {
  modal: '구조 고유진동', flutter: '플러터 · 프리플레이 LCO', aero: '정적 공력 (VLM)', heating: '공력 가열', gust: '거스트 하중',
  trim: '트림 · 정적 공탄성', maneuver: '기동 하중', ase: '공력서보탄성', whirl: '훨 플러터 (프롭로터)',
  transient: '과도 하중 (외력 · 무장 분리)', unsteady: '비정상 공력 (구조 연성 없음)',
};
const FLOW = [
  ['job', 'Job', 'Choose the task and the method'],
  ['structure', 'Structure', 'Draw the plate, import a file or use a preset'],
  ['aero', 'Aero geometry', 'Surfaces, controls, stations; 2D sketch and 3D editing'],
  ['dlm', 'Aero panels', 'Aerodynamic method, panel counts and reduced frequencies, with panel checks'],
  ['spline', 'Interpolation', 'Structure to aero coupling, with checks'],
  ['analysis', 'Conditions', 'Flight conditions and solver options'],
  ['run', 'Run', 'Validate, then run'],
  ['results', 'Results', 'Plots and tables'],
];
// Per-task wording of the steps (what the step means for this job): [name, description].
const TASK_FLOW = {
  modal: { analysis: ['Options', 'Output options; the number of modes and damping are set on the Structure step'], results: ['Results', 'Frequencies, generalized masses, mode-shape animation'] },
  flutter: { analysis: ['Flight conditions', 'Mach, altitude or density, velocity sweep, method options'], results: ['Results', 'V-g / V-f, flutter speed and mode, flutter-mode animation'] },
  aero: { aero: ['Aero geometry', 'Lifting surfaces and the control surfaces to deflect'], analysis: ['Load case', 'Angle of attack, control deflections, speed and altitude'],
    results: ['Results', 'CL, CM, derivatives, control power, span load, ΔCp'] },
  heating: { aero: ['Aero geometry', 'Wings, fins and bodies, with their section thickness'], analysis: ['Flight and wall', 'Mach, altitude, incidence, wall temperature, laminar or turbulent flow'],
    results: ['Results', 'Heat flux and wall temperature on the surfaces, hottest edge'] },
  gust: { analysis: ['Gust conditions', 'Speed, altitude, gust gradients and amplitude (or turbulence), load stations'],
    results: ['Results', 'Load time histories, peak loads, deformation animation'] },
  trim: { analysis: ['Trim conditions', 'Speed, load factor and trim control; or control deflection and speed sweep'],
    results: ['Results', 'Trim state, flexible loads, control effectiveness, divergence / reversal speed'] },
  maneuver: { analysis: ['Maneuver conditions', 'Speed, control, deflection step or command table, duration'],
    results: ['Results', 'Response and load time histories, peak loads, deformation animation'] },
  ase: { structure: ['Structure', 'Built-in typical section or Goland wing with flap, or your own structure'], analysis: ['Control loop', 'Sensors, gains, actuator, speeds'],
    results: ['Results', 'Open / closed-loop roots, stability margins, gust alleviation'] },
  transient: { analysis: ['Loads and flight', 'Force / moment time histories at nodes, or the store and its ejector; speed, duration'],
    results: ['Results', 'Response and load time histories, deformation animation'] },
  whirl: { analysis: ['Rotor, nacelle and flight', 'Rotor, pylon stiffness and damping, speed sweep, rotor position'],
    results: ['Results', 'Whirl-flutter V-g / V-f, critical speed and whirl mode'] },
  frequency: { analysis: ['Excitation and flight', 'Harmonic force, control rotation or prescribed motion; speed, frequency range, output points'],
    results: ['Results', 'Amplitude and phase over frequency, peak frequencies'] },
  unsteady: { analysis: ['Motion and conditions', 'GAF table: reduced frequencies on the panels step; UVLM: speed, incidence, pitch / plunge motion, duration'],
    results: ['Results', 'GAF table Q(k) and ΔCp per mode; or CL / CD / Cm time histories and first harmonic'] },
};
// The panel step is named by what the user does there (the same for every method); the method the case really
// uses (aero_method resolved like flaap's builder: auto -> zona7 above M 1, sonic at M 1, zona6 with a fuselage, else dlm) is
// shown beside it.
const METHOD_NAMES = { dlm: 'DLM (doublet lattice)', zona6: 'ZONA6 (DLM wings + source-panel bodies)', zona7: 'ZONA7 supersonic panels', sonic: 'sonic panels (Mach 1)',
  machbox: 'Mach box (supersonic)', piston: 'piston theory (supersonic)', tsd: 'TSD (transonic small disturbance)',
  uvlm: 'UVLM (unsteady vortex lattice)', vlm: 'VLM (steady vortex lattice)', heating: 'heat flux boxes', strip: 'strip theory (Theodorsen on each strip)' };
/** What the case adds to its panel method, in words ('' when nothing): the Run summary names it. */
function aeroExtras() {
  const v = S.m.values, on = (k) => v[k] !== undefined && !['', 'none', 'off', 'no', 'false'].includes(String(v[k]).trim().toLowerCase());
  const out = [];
  if (on('tsd_increment')) out.push(`transonic (TSD) correction on ${String(v.tsd_increment).split(/[\s,;]+/).filter(Boolean).join(', ')}`);
  if (on('aic_correction')) out.push(`correction to a target steady loading (${String(v.aic_correction_source || 'file').toLowerCase() === 'tsd' ? 'TSD solution' : 'file'})`);
  if (on('gaf_file')) out.push('aerodynamic tables read from a file');
  if (on('thickness_section')) out.push('wing thickness included');
  return out.join(', ');
}
/** [method code, text] of the aerodynamic method this case runs with. */
function panelMethod() {
  const v = S.m.values;
  const r = route();
  const model = String(v.model || '').toLowerCase();
  const asked = String(v.aero_method ?? (r?.defaults || {}).aero_method ?? 'auto').toLowerCase();
  const pvm = pvFresh(false) && S.pv?.aero?.aero_method ? String(S.pv.aero.aero_method).toLowerCase() : null;
  let code;
  if (model === 'aero') code = effMode() === 'heating' ? 'heating' : 'vlm';                     // route aero has the steady VLM only
  else if (model === 'uvlm') code = 'uvlm';
  else if (model === 'tsd') code = 'tsd';
  else if (pvm) code = pvm;
  else if (asked !== 'auto') code = asked;
  else {
    const m = Number(v.mach ?? (r?.defaults || {}).mach ?? 0);
    code = m > 1 ? 'zona7' : m === 1 ? 'sonic' : Object.keys(v).some((k) => /^body\d+$/.test(k)) ? 'zona6' : 'dlm';
  }
  let text = code === 'zona6' && String(v.body_method || '').toLowerCase() === 'slender' ? 'ZONA6 (DLM wings + slender-body theory for the bodies)' : METHOD_NAMES[code] || code;
  const steady = model === 'trim' && (code === 'dlm' || code === 'zona6');
  if (steady) text += ', steady (k = 0)';
  // no nested brackets: "DLM (doublet lattice), steady (k = 0), picked for this Mach"
  if (asked === 'auto' && machList().length > 1) {
    const ml = machList();
    if (ml.some((m) => m >= 1)) return [code, 'automatic, picked for each Mach number'];
  } else if (asked === 'auto' && code && !['aero', 'uvlm', 'tsd'].includes(model)) text = /\)$/.test(text) ? `${text}, picked for this Mach` : `${text} (picked for this Mach)`;
  return [code, text];
}
// Mach numbers of the flutter boundary (mach_list); the V-g curves stay at the single "mach" (sweep mach: at the
// first one of the list when "mach" is not in it)
function machList() {
  const v = S.m.values || {};
  if (String(v.model || '').toLowerCase() !== 'flutter' || ['altitude', 'pairs'].includes(String(v.sweep || '').toLowerCase())) return [];
  return String(v.mach_list ?? '').split(/[\s,]+/).filter(Boolean).map(Number).filter(Number.isFinite);
}
function machText() {
  const ml = machList();
  return ml.length === 1 ? `Mach ${ml[0]}` : `${ml.length} Mach numbers, ${Math.min(...ml)} to ${Math.max(...ml)}`;
}
function panelStepName() {
  return ['Aero panels', `Method: ${panelMethod()[1]}. Panel counts${flightMoved().includes('kmax') ? '' : ' and reduced frequencies'}, with panel checks`];
}
// freeplay LCO (in the flutter task): its results are LCO curves or time histories, not V-g
const FREEPLAY_RESULTS = {
  describing_function: 'LCO amplitude and frequency versus speed',
  time: 'Time history and phase plane at one speed',
  bifurcation: 'LCO amplitude versus speed, sweeping up and down (hysteresis)',
};
const MODE_FLOW = {
  'flutter:gaf': { results: ['Results', 'Generalized air forces Q(k) of every mode pair, ΔCp of each mode'] },
  'tsd:gaf': { results: ['Results', 'Transonic generalized air forces Q(k) of every mode pair, mean-flow Cp'] },
  'uvlm:impulsive': { results: ['Results', 'Lift growth after the sudden start, wake shape'] },
  'uvlm:harmonic': { results: ['Results', 'CL, CD and Cm over time, first harmonic of lift and moment'] },
  'uvlm:gust': { results: ['Results', 'CL and Cm over time as the gust passes the rigid wing'] },
  'uvlm:steady': { analysis: ['Load case', 'Incidence sweep, speed and density'], results: ['Results', 'CL, induced drag and Cm over incidence, aerodynamic centre'] },
  'tsd:steady': { analysis: ['Flow', 'Mach number, incidence and solver options'], results: ['Results', 'Cp along the chord with shocks, section and total lift'] },
  'gust:continuous': { results: ['Results', 'RMS and design loads in turbulence, power spectra'] },
  'gust:matched_filter': { results: ['Results', 'The worst gust of each load and the load it gives'] },
  'trim:survey': { results: ['Results', 'V-n diagram, loads of every flight case, critical cases'] },
  'trim:derivatives': { results: ['Results', 'Stability and control derivatives, rigid and flexible'] },
  'trim:divergence': { results: ['Results', 'Divergence dynamic pressure and speed'] },
  'trim:control': { results: ['Results', 'Control effectiveness over speed, reversal speed'] },
  'trim:loads': { results: ['Results', 'Loads at the structural nodes, deformed shape'] },
  'ase:margins': { results: ['Results', 'Gain and phase margins of each loop, Bode and Nyquist plots'] },
  'ase:mimo_margins': { results: ['Results', 'Margins with all loops changed at once: smallest singular value over frequency'] },
  'ase:gla': { results: ['Results', 'Gust loads with and without the controller, control deflection'] },
  'ase:turbulence': { results: ['Results', 'RMS loads and responses in turbulence, open and closed loop'] },
  'ase:response': { results: ['Results', 'Response to the command, open and closed loop'] },
  'ase:force': { results: ['Results', 'Response and loads to the applied forces, with and without the controller'] },
  'ase:matched_filter': { results: ['Results', 'The worst gust of each load, with and without the controller'] },
  'ase:statespace': { results: ['Results', 'State-space matrices A, B, C, D and their roots'] },
  'ase:flutter_suppression': { results: ['Results', 'Roots over speed and the flutter speed, open and closed loop'] },
  'ase:flutter_freq': { results: ['Results', 'Closed-loop V-g / V-f and the flutter speed'] },
  'flutter:uq': { analysis: ['Flight and scatter', 'Mach, density, speed sweep, and how much the stiffness and mode frequencies vary'],
    results: ['Results', 'Spread of the flutter speed over the random samples: histogram, mean, 5 % and 95 % values'] },
  'modal:correlation': { structure: ['Structure', 'The model to check against the test'], analysis: ['Vibration test', 'File with the measured modes, its length unit and axes'],
    results: ['Results', 'Measured and computed modes side by side: frequency errors and shape agreement (MAC)'] },
  'modal:update': { structure: ['Structure', 'The model to fit; its present values are the start values'], analysis: ['Vibration test and fit', 'Measured modes or frequencies, and the parameters that may change'],
    results: ['Results', 'Fitted parameters, frequency errors before and after'] },
  'modal:static': { structure: ['Structure', 'The Nastran bulk / run deck: its elements, loads and constraints'],
    analysis: ['Load case', 'The SUBCASE of the deck (its LOAD and SPC sets) or another load set'],
    results: ['Results', 'Displacements and the deformed shape, external work, element stresses'] },
  'ase:synthesis': { analysis: ['Controller design', 'Sensors, actuator, design speed, design method and weights, comparison speeds'],
    results: ['Results', 'Designed gains, roots with and without the controller, flutter speed open versus closed loop'] },
};
function flowSteps() {
  let tf = (currentTask().task && TASK_FLOW[currentTask().task.task]) || {};
  if (String(S.m.values.model || '').toLowerCase() === 'freeplay' && FREEPLAY_RESULTS[effMode()])
    tf = { ...tf, results: ['Results', FREEPLAY_RESULTS[effMode()]] };
  // methods whose inputs and results differ from the rest of their task
  const mf = MODE_FLOW[`${String(S.m.values.model || '').toLowerCase()}:${effMode()}`];
  if (mf) tf = { ...tf, ...mf };
  // P46: the freeplay methods' main input (the nonlinear element) is on this step; its name says so
  if (String(S.m.values.model || '').toLowerCase() === 'freeplay')
    tf = { ...tf, analysis: ['Freeplay and flight', 'The nonlinear element (where it acts, gap, stiffness), then speed, amplitudes and solver options'] };
  // P32: a GAF table has no motion: the step holds the Mach number, the reduced frequencies and where the table goes
  if (flightMoved().includes('gaf_save'))
    tf = { ...tf, analysis: ['Table settings', 'Mach number, reduced frequencies, and where the GAF table is saved or read from'] };
  return FLOW.map(([id, name, desc]) => {
    if (id === 'dlm') return [id, ...panelStepName()];
    if (plantRoute() && id === 'structure') return [id, 'Structure', 'Built-in model and its parameters'];
    return tf[id] ? [id, ...tf[id]] : [id, name, desc];
  });
}

/** Steps this job does not need (shown greyed; Next / Back jump over them). */
function skippedSteps() {
  const model = String(S.m.values.model || '').toLowerCase();
  const r = route();
  // no structure: the route has no structure key, or only some of its modes read it (whirl: forward / upward
  // are isolated pylons, airframe puts the rotors on the elastic structure)
  const mk = (r && r.mode_keys) || {};
  const noStruct = r && (!r.groups.some((g) => g.keys.some((k) => k.key === 'structure'))
    || ('structure' in mk && !mk.structure.includes(effMode())));
  if (noStruct) return new Set(['structure', 'aero', 'dlm', 'spline']);
  if (model === 'modal' || plantRoute()) return new Set(['aero', 'dlm', 'spline']);
  // rigid aerodynamics (static VLM, UVLM except flutter, TSD mean flow): the structure only supplies the
  // planform, no mode shapes go onto the panels -> no interpolation (spline) step
  const mode = String(S.m.values.mode || '').toLowerCase();
  if (model === 'aero' || (model === 'uvlm' && mode !== 'flutter') || (model === 'tsd' && (mode === 'steady' || !mode) && String(S.m.values.tsd_static_q ?? '').trim() === ''))
    return new Set(['spline']);
  return new Set();
}

/** Task card clicked: keep the current method if it belongs to the task, else take the task's first method. */
function chooseTask(id) {
  if (!S.models || !S.models.tasks) return;
  const t = S.models.tasks.find((x) => x.task === id);
  if (!t || !t.methods.length) return;
  const { task } = currentTask();
  if (task && task.task === t.task) return;
  const rec = recommendedMethods();                    // the recommended method for this case, else the first
  // U87: none recommended here: the first method this model can run (a clamped wing has no free-flying method)
  const free = freeAircraft();
  const m = t.methods.find((x) => rec.has(`${x.model}:${x.mode}`)) || t.methods.find((x) => free || !x.needs_free_flying) || t.methods[0];
  chooseMethod(m.model, m.mode);
  S.m.methodAuto = true;                               // preselected by the job card, not clicked
}

/** Free-flying model: free-aircraft trim needs a rigid-body mode for its trim equations (flaap trim_routes:
 *  structure demo_aircraft, or a free-free model with rigid_body_axes). */
function freeAircraft() {
  const v = S.m.values;
  const c = clampedModel();                            // U50/U87: rigid-body axes typed on a clamped wing give no rigid modes
  // a file model: what the built model says (its rigid-body modes, e.g. the motions taken from the deck), else the key
  const nr = S.pv && pvFresh(false) ? Number(S.pv.structure?.facts?.n_rigid_modes?.value) : NaN;
  return c === false || (c === null && (String(v.rigid_body_axes ?? '').trim() !== '' || nr > 0));
}
/** specs.clamped_structure: true for a built-in model clamped at its root, false for a free-free one, null when only
 *  the built model can tell (a file, a mesh). */
function clampedModel() {
  const v = S.m.values;
  if (structurePending()) return null;                 // no structure chosen yet: nothing to say about it
  const s = String(v.structure || route()?.defaults?.structure || 'goland').toLowerCase();
  if (['goland', 'goland_ctrl', 'beam', 'agard445'].includes(s)) return true;
  if (s === 'demo_aircraft') return false;
  if (s === 'plate') return !['none', 'false'].includes(String(v.clamp ?? 'y, 0').trim().toLowerCase());
  return null;
}
/** Recommended methods for this case ("Recommended" only when it is true for this model): a method that needs a
 *  free-flying model (/api/models needs_free_flying) only on one; a restrained wing is trimmed per control
 *  (control effectiveness) when it has a control surface, else checked for divergence (U50, U52, U87). */
function recommendedMethods() {
  const set = new Set(METHOD_RECOMMENDED);
  if (!freeAircraft() && !structurePending()) {
    for (const t of S.models?.tasks || []) for (const m of t.methods) if (m.needs_free_flying) set.delete(`${m.model}:${m.mode}`);
    set.add(caseControlNames().length ? 'trim:control' : 'trim:divergence');
  }
  return set;
}

/** A method the job card preselected (never one the user clicked) follows the model when the model type changes:
 *  "Trim" on the default clamped wing preselects Divergence, which must not stay on a free aircraft.  Only for a
 *  built-in model (of a file only the built model can tell). */
function followRecommendedMethod() {
  if (!S.m.methodAuto || clampedModel() === null) return;
  const { task, method } = currentTask();
  if (!task || !method) return;
  const rec = recommendedMethods(), id = (x) => `${x.model}:${x.mode}`;
  if (rec.has(id(method))) return;
  const m = task.methods.find((x) => x.model === method.model && rec.has(id(x)));
  if (!m) return;
  S.m.values.mode = m.mode;
  syncRouteSelectors();
  toast(`Method set to “${m.label}” for this model (“${method.label}” was preselected for another one). Change it on the Job step.`);
}

function chooseMethod(model, mode) {
  if (!model || !S.models || !S.models.routes[model]) return;
  S.m.methodAuto = false;
  const changedRoute = String(S.m.values.model || '').toLowerCase() !== model;
  // U35: a case with no model chosen yet takes the new job's default model (freeplay / ASE: typical section);
  // the change box names the swap (st0 -> the new one), never a silent "brought back"
  const st0 = String(S.m.values.structure || route()?.defaults?.structure || '').toLowerCase();
  const from = taskKey(), before = Object.keys(S.m.values), fill = { ...(S.presetFill?.values || {}) };
  const v0 = { ...S.m.values };
  // the wing was taken from the built-in examples and this is another job: the values of the example that were
  // not edited go with the old job (they are filled again for the new one below); a method change keeps them
  const otherJob = S.presetAuto && (changedRoute || taskCard(from) !== taskCard(`${model}:${mode || ''}`));
  if (otherJob) dropPresetFill();
  const lists = Object.fromEntries(TASK_LISTS.map((l) => [l, (S.m[l] || []).length]));
  S.m.values.model = model;
  if (mode) S.m.values.mode = mode; else delete S.m.values.mode;
  if (!changedRoute) chooseMode(mode); else chooseJob(model, true);
  const carried = carryDeflection(v0);
  noteTaskChange(from, before, lists, fill);
  const st1 = String(S.m.values.structure || route()?.defaults?.structure || '').toLowerCase();
  if (S.taskNote && S.taskNote.to === taskKey() && st0 && st1 && st0 !== st1) {
    S.taskNote.model = [st0, st1];
    S.taskNote.back = S.taskNote.back.filter((k) => k !== 'structure');
    S.taskNote.kept = S.taskNote.kept.filter((k) => k !== 'structure');
    renderTaskNote();
  }
  if (carried && S.taskNote) { S.taskNote.carried = carried; renderTaskNote(); }
  if (followAutoTitle()) renderTaskNote();
  if (from !== taskKey()) jobOfOtherTask(from);
  // ... so the case is the same as when the wing is picked after the job (mirror image, velocities ...)
  if (otherJob) fillPresetConditions();
}

/** P18: the ended run of this case was of the task just left: its log, status and results button say so
 *  (never shown as a run of the new task). */
function jobOfOtherTask(from) {
  const j = S.job;
  if (!j || j.caseSeq !== S.loads || ['running', 'starting'].includes(j.status)) return;
  // U90: the run is named by its own task / method (not the one just left); U37: a method change is said as such
  if (!j.task) j.task = from;
  if (j.task === taskKey()) {                       // back on the run's own method: its status, log and results again
    clearLogOwner();
    const ok = j.status === 'done' && !j.deleted;
    const word = j.deleted ? 'deleted' : { done: 'finished', cancelled: 'cancelled', unavailable: 'lost' }[j.status] || (RUN_FAILED.has(j.status) ? 'failed' : j.status);
    $('#runState').textContent = `${j.name}: ${word}.`;
    renderRunCause(RUN_FAILED.has(j.status) ? j : null);
    const big = $('#btnResultBig');
    if (big && !big.hidden) { big.className = ok ? 'btn acid big' : 'btn big'; big.textContent = ok ? 'Open results →' : 'Failure details →'; }
    return;
  }
  const change = taskCard(j.task) && taskCard(j.task) === taskCard(taskKey()) ? 'method change' : 'task change';
  const what = taskLabelOf(...String(j.task).split(':'));
  $('#runState').textContent = `${j.name} was a ${what} run, before the ${change}. Run again for this ${change === 'method change' ? 'method' : 'task'}.`;
  setLogOwner(`Log of ${j.name}, a ${what} run (before the ${change})`);
  renderRunCause(null);                            // U90: its failure is not this task's
  const big = $('#btnResultBig');
  if (big && !big.hidden) { big.className = 'btn big'; big.textContent = `${RUN_FAILED.has(j.status) ? 'Failure details' : 'Results'} of ${j.name} →`; }
}

/** One control deflection typed for one task is the same input in the next (A47): the load case's list
 *  "aileron, 10" (deflections) and the single control + angle of control effectiveness / abrupt maneuver
 *  (control, amplitude_deg) carry over; the value just left is the newest and wins over a parked one. Returns what was carried. */
function carryDeflection(v0) {
  const v = S.m.values, r = route(), md = effMode();
  if (!r) return '';
  const reads = (key) => routeHas(key) && methodUsesKey(r, md, key, v, S.models?.aero_method_keys || {});
  const pairs = (txt) => String(txt || '').split(/[\s,;]+/).filter(Boolean)
    .reduce((acc, x, i, a) => (i % 2 ? acc : [...acc, [x, a[i + 1]]]), []);
  const isAero = (m) => String(m || '').toLowerCase() === 'aero';
  // the values just left are the newest: they win over the ones the new method had parked
  const nonzero = pairs(v0.deflections).filter(([, d]) => Number.isFinite(Number(d)) && Number(d) !== 0);
  if (isAero(v0.model) && reads('control') && reads('amplitude_deg') && !reads('deflections') && nonzero.length === 1
      && (v.control !== nonzero[0][0] || String(v.amplitude_deg) !== nonzero[0][1])) {
    [v.control, v.amplitude_deg] = nonzero[0];
    modelChanged({ props: false, tree: false });
    return `${nonzero[0][0]} ${nonzero[0][1]} deg (from the load case's control deflections)`;
  }
  if (isAero(v.model) && reads('deflections') && v0.control && v0.amplitude_deg !== undefined && Number(v0.amplitude_deg) !== 0) {
    const have = pairs(v.deflections);
    const at = have.findIndex(([n]) => n === v0.control);
    if (at < 0 && have.some(([, d]) => Number(d) !== 0)) return '';      // other controls deflected: left as they are
    if (at >= 0 && have[at][1] === String(v0.amplitude_deg)) return '';
    if (at >= 0) have[at][1] = String(v0.amplitude_deg); else have.splice(0, have.length, [v0.control, String(v0.amplitude_deg)]);
    v.deflections = have.map((p) => p.join(', ')).join(', ');
    modelChanged({ props: false, tree: false });
    return `${v0.control} ${v0.amplitude_deg} deg (into Control deflections)`;
  }
  return '';
}

/** After a change of task or method, the Job page says what was kept and what was set aside: settings the new
 *  method does not read are parked (not written to the config) and come back when a method that reads them is
 *  chosen again; nothing of the old task leaks into the run. */
const TASK_LISTS = ['surfaces', 'controls', 'stations'];
function noteTaskChange(from, before, lists, fill) {
  if (from === taskKey()) return;
  const v = S.m.values, own = (k) => !['model', 'mode', 'title'].includes(k);
  const aside = before.filter((k) => own(k) && !(k in v) && !(k in fill));
  const back = Object.keys(v).filter((k) => own(k) && !before.includes(k) && !(S.presetFill?.values && k in S.presetFill.values));
  const kept = before.filter((k) => own(k) && k in v);
  const listAside = TASK_LISTS.filter((l) => lists[l] && !(S.m[l] || []).length);
  const listKept = TASK_LISTS.filter((l) => lists[l] && (S.m[l] || []).length);
  // P21: a condition typed for the task just left that this method also reads, with a value other than this
  // method's default, is named with "Use default" (nothing is rewritten silently)
  const r = route(), md = effMode();
  const condKey = new Set((r?.groups || []).filter((g) => g.name !== 'Structure' && !/^(Aerodynamics|Output)/.test(g.name))
    .flatMap((g) => g.keys.map((k) => k.key)).filter((k) => !AERO_KEYS.includes(k) && !['output_dir', 'title'].includes(k)));
  const norm = (x) => String(x ?? '').toLowerCase().split(/[\s,;]+/).filter(Boolean).map((t) => (Number.isFinite(Number(t)) ? String(Number(t)) : t)).join(',');
  // not the structure (a model, not a condition), and not a value the opened case file wrote for this very method
  const fv = S.fileVals && S.fileVals.task === taskKey() ? S.fileVals.values : null;
  const differ = [...kept, ...back].filter((k) => condKey.has(k) && k !== 'structure' && methodUsesKey(r, md, k, v, S.models?.aero_method_keys || {})
    && norm(v[k]) !== '' && norm(v[k]) !== norm(r.defaults?.[k]) && !(fv && k in fv && norm(fv[k]) === norm(v[k])));
  // U35: a value left at its default whose default differs between the two methods (damping 0 -> 0.01 for
  // freeplay, Mach 0 -> 0.9 for TSD, ...) changes with the switch: named, with "Keep" the old one
  const [fm, fmd] = String(from).split(':'), r0 = S.models?.routes?.[fm];
  const md0 = fmd || (r0 ? Object.keys(r0.modes)[0] : '');
  const reads0 = (k) => !!r0 && r0.groups.some((g) => g.keys.some((x) => x.key === k)) && methodUsesKey(r0, md0, k, v, S.models?.aero_method_keys || {});
  const readsNow = (k) => !!r && r.groups.some((g) => g.keys.some((x) => x.key === k)) && methodUsesKey(r, md, k, v, S.models?.aero_method_keys || {});
  const dflt = r0 && r ? [...new Set([...Object.keys(r0.defaults || {}), ...Object.keys(r.defaults || {})])].filter((k) => !(k in v)
    && !['structure', 'model', 'mode', 'title', 'output_dir', 'animation', 'aero_method'].includes(k) && reads0(k) && readsNow(k)
    && norm(r0.defaults?.[k]) !== '' && norm(r.defaults?.[k]) !== '' && norm(r0.defaults[k]) !== norm(r.defaults[k]))
    .map((k) => [k, r0.defaults[k], r.defaults[k]]) : [];
  S.taskNote = { from, to: taskKey(), aside, back, kept, listAside, listKept, lists, differ, dflt };
  renderTaskNote();
}
function renderTaskNote() {
  const box = $('#jobMethod');
  if (!box) return;
  let nb = $('#taskNote');
  const n = S.taskNote && S.taskNote.to === taskKey() ? S.taskNote : null;
  // a new case with nothing in it yet: the first choice of a job is no change worth a note
  const nothing = n && !n.model && !n.carried && !['kept', 'aside', 'back', 'listAside', 'listKept'].some((k) => n[k].length);
  if (!n || nothing) { if (nb) nb.remove(); return; }
  if (!nb) { nb = el('div#taskNote.task-note'); box.append(nb); }
  const LIST_WORD = { surfaces: ['aero surface', 'aero surfaces'], controls: ['control', 'controls'], stations: ['load station', 'load stations'] };
  const lw = (l) => `${n.lists[l]} ${LIST_WORD[l][n.lists[l] > 1 ? 1 : 0]}`;
  const names = (ks, max = 6) => {
    const lab = ks.map((k) => keyLabel(k));
    return lab.length > max ? `${lab.slice(0, max).join(', ')} and ${lab.length - max} more` : lab.join(', ');
  };
  const [m0, md0] = n.from.split(':');
  const line = (head, text, all) => el('div', { title: all || '' }, el('b', { text: `${head} ` }), text);
  const rows = [el('div.tn-head', { text: `Changed from ${taskLabelOf(m0, md0)}.` })];
  if (n.model) {
    const sw = (s) => (STRUCT_TEXT[s] || s).replace(/\s*\(.*$/, '');
    rows.push(el('div', {}, el('b', { text: 'Model changed: ' }), `${sw(n.model[1])} instead of ${sw(n.model[0])} (this method's default). `,
      el('button.btn.small', { type: 'button', onclick: () => hooks.goStep?.('structure') }, 'Go to Structure')));
  }
  // kept: the structure by name, the geometry rows by count, the rest as a count (all of them in the tooltip)
  const st = n.kept.includes('structure') ? editor.structure() : '';
  const rest = n.kept.filter((k) => k !== 'structure');
  const kept = [...(st ? [`structure ${(STRUCT_TEXT[st] || st).replace(/\s*\(.*$/, '')}`] : []), ...n.listKept.map(lw),
    ...(rest.length ? [`${rest.length} other setting${rest.length > 1 ? 's' : ''}`] : [])];
  if (kept.length) rows.push(line('Kept:', kept.join(', '), `Kept: ${n.kept.map((k) => keyLabel(k)).join(', ')}`));
  const aside = [...n.listAside.map(lw), ...(n.aside.length ? [names(n.aside)] : [])];
  if (aside.length) rows.push(line('Set aside (not used here, not written to the case; restored when you switch back):',
    aside.join('; '), n.aside.map((k) => keyLabel(k)).join(', ')));
  const back = n.carried ? n.back.filter((k) => !['control', 'amplitude_deg', 'deflections'].includes(k)) : n.back;
  if (n.carried) rows.push(line('Control deflection carried over:', n.carried));
  if (back.length) rows.push(line('Brought back from an earlier choice:', names(back), back.map((k) => keyLabel(k)).join(', ')));
  const r = route();
  // not worth a line: a value the method has no default for ("not set"), and 0 m where the default is sea level
  const autoOf = (k) => String(routeAuto(S.m.values.model, effMode(), k) || AUTO_DEFAULT[k] || '');
  const same = (k) => ['', null, undefined].includes(r?.defaults?.[k]) && (/^not set\b/.test(autoOf(k)) || (/^sea level/.test(autoOf(k)) && Number(S.m.values[k]) === 0));
  const differ = (n.differ || []).filter((k) => k in S.m.values && !same(k));
  if (differ.length) {
    const short = (x) => { const t = String(x ?? '').replace(/\s+/g, ' ').replace(/\s*,\s*/g, ', ').trim(); return t.length > 36 ? `${t.slice(0, 36)}…` : t; };
    rows.push(el('div.tn-differ', {}, el('b', { text: `Carried over from ${taskLabelOf(m0, md0)}, not this method's default: ` }),
      el('ul', {}, ...differ.map((k) => {
        const d = r?.defaults?.[k];
        // U45: a value this method requires has no default to go back to
        const req = new Set([...(r?.required_by_mode?.[effMode()] || []), ...(r?.required_by_mode?.['*'] || [])]);
        const dw = d === undefined || d === null || d === '' ? (routeAuto(S.m.values.model, effMode(), k) || AUTO_DEFAULT[k] || 'automatic') : short(d);
        const u = keyUnit(k), withU = (t) => (u && !['-', 'ζ'].includes(u) && /^-?[\d.]+(e-?\d+)?$/i.test(t) ? `${t} ${u}` : t);
        if (req.has(k) && (d === undefined || d === null || d === '')) {
          return el('li', {}, `${keyLabel(k)} ${withU(short(S.m.values[k]))} (required here, no default: check it) `,
            el('button.btn.small', { type: 'button', onclick: () => goField(k) }, 'Go to the field'));
        }
        return el('li', {}, `${keyLabel(k)} ${withU(short(S.m.values[k]))} (default: ${withU(dw)}) `,
          el('button.btn.small', { type: 'button', onclick: () => {
            delete S.m.values[k];
            modelChanged({ form: true, props: false });
            renderTaskNote();
          } }, 'Use default'));
      }))));
  }
  const dflt = (n.dflt || []).filter(([k]) => !(k in S.m.values));
  if (dflt.length) {
    const txt = (x) => (Array.isArray(x) ? x.map((t) => fnum(Number(t))).join(', ') : String(x ?? ''));
    const say = (k, x) => { const t = txt(x), u = keyUnit(k); return (OPTION_WORDS[k] || {})[t.toLowerCase()] || (u && !['-', 'ζ'].includes(u) ? `${t} ${u}` : t); };
    rows.push(el('div.tn-differ', {}, el('b', { text: `Defaults that differ from ${taskLabelOf(m0, md0)}: ` }),
      el('ul', {}, ...dflt.map(([k, was, now]) => el('li', {}, `${keyLabel(k)}: ${say(k, now)} (was ${say(k, was)}) `,
        el('button.btn.small', { type: 'button', onclick: () => {
          S.m.values[k] = txt(was);
          modelChanged({ form: true, props: false });
          renderTaskNote();
        } }, `Keep ${say(k, was)}`))))));
  }
  const want = autoTitle();
  if (S.m.values.title && S.titleTask && S.titleTask !== taskKey() && want && want !== S.m.values.title) {
    rows.push(el('div', {}, `The case title “${S.m.values.title}” was written for ${taskLabelOf(...S.titleTask.split(':'))}. `,
      el('button.btn.small', { type: 'button', onclick: () => {
        S.m.values.title = want; S.titleTask = taskKey();
        modelChanged({ props: false, tree: false, validate: false }); renderTaskNote();
      } }, `Use “${want}”`)));
  }
  nb.replaceChildren(...rows);
}

function chooseJob(k, keepMode = false) {
  if (!k || !S.models || !S.models.routes[k]) return;
  S.m.values.model = k;
  const r = route();
  const mode = String(S.m.values.mode || '').toLowerCase();
  if (r && mode && !(mode in r.modes) && !keepMode) S.m.values.mode = Object.keys(r.modes)[0];
  syncRouteSelectors();
  // U11: a task switch keeps the case's values (also those filled from an example); it never loads another example
  parkUnknownKeys(r);
  const cur = String(S.m.values.structure || '').toLowerCase();
  if (r && r.structures && r.structures.length && cur && !r.structures.includes(cur)) {
    changeStructure(r.structures[0]);                       // goland <-> section / goland_flap when the job family changes
    return;
  }
  if (plantRoute() && !cur) S.m.values.structure = String(r.defaults.structure || r.structures[0]);
  if (dropEmptyStructure()) return;
  modelChanged({ form: true, props: true });
}

/** Undo a preset fill: remove the filled keys the user has not changed since (another job / structure has
 *  its own conditions; a leftover Mach or velocity sweep would silently change the result). */
function dropPresetFill() {
  const f = S.presetFill;
  if (!f) return;
  for (const [k, v] of Object.entries(f.values || {})) if (String(S.m.values[k] ?? '') === v) delete S.m.values[k];
  for (const [list, json] of Object.entries(f.lists || {})) if (JSON.stringify(S.m[list] || []) === json) S.m[list] = [];
  S.presetFill = null;
}

/** Built-in example: fill the conditions this job needs from the shipped configs/ file that uses the same
 *  structure for the same job (served by /api/preset_conditions, so the numbers live only in configs/).
 *  Only keys that are not set are filled; the user's own values stay. */
async function fillPresetConditions() {
  const st = String(S.m.values.structure || '').toLowerCase();
  const model = String(S.m.values.model || '').toLowerCase();
  if (!st || sourceKind(st) !== 'preset' || plantRoute() || !route()) return;
  const seq = ++S.presetSeq, mdl = S.m;
  let r;
  try { r = await api.presetConditions(st, model, effMode()); } catch (e) { toast(`preset conditions: ${e.message}`, true); return; }
  if (seq !== S.presetSeq || mdl !== S.m || String(S.m.values.structure || '').toLowerCase() !== st) return;
  dropPresetFill();
  if (!r.source) { renderJob(); return; }
  const fill = { source: r.source, values: {}, lists: {} };
  const indexed = [];
  for (const [k, v] of Object.entries(r.values || {})) {
    if (isListKey(k)) { indexed.push(`${k} ${v}`); continue; }
    if (k in S.m.values) continue;
    S.m.values[k] = v;
    fill.values[k] = v;
  }
  if (indexed.length) {
    const got = parseConfig(indexed.join('\n')).model;
    for (const list of ['surfaces', 'controls', 'stations']) {
      if (!got[list].length || (S.m[list] || []).length) continue;
      S.m[list] = got[list];
      fill.lists[list] = JSON.stringify(got[list]);
    }
  }
  S.presetFill = fill;
  const n = Object.keys(fill.values).length + Object.keys(fill.lists).length;
  editor.setModel(S.m);
  modelChanged({ form: true });
  if (n) toast(`${n} condition${n > 1 ? 's' : ''} filled from the example ${r.source.split('/').pop()}.`);
}

/** Keys the new job does not know (e.g. the wing structure / panels when switching to whirl flutter, which has none)
 *  are parked on the model, not written to the config, and come back when a job that knows them is chosen again. */
function parkUnknownKeys(r) {
  if (!r) return;
  const known = new Set(['model', 'mode', 'title']);
  for (const g of r.groups) for (const k of g.keys) known.add(k.key);
  const indexedOk = known.has('structure');                 // surfaceN / controlN / stationN belong to the wing jobs
  // U42: rows of a family that only some jobs read (nonlinearN: freeplay, variationN: flutter, actuator/sensor/
  // element/schedule: ASE, rotorN: whirl) are set aside in the other jobs: the case text holds only what runs
  const IR = (S.models && S.models.indexed_routes) || {}, job = String(S.m.values.model || '').toLowerCase();
  const otherJobs = (k) => { const f = indexedKind(k); return !!f && f in IR && !(job in IR[f]); };
  const isKnown = (k) => !otherJobs(k) && isKnown0(k);
  const isKnown0 = (k) => known.has(k) || (indexedOk && /^(surface|control|station|sensor)\d+$/.test(k))
    || ((known.has('control') || known.has('deflections')) && LINK_RX.test(k))
    || (known.has('aero_method') && BODY_RX.test(k))                 // zona6 fuselage bodies
    // other indexed rows of a wing job (jig shape incidenceN / twistN / airfoilN, thickness_sectionN, variationN,
    // ...): flaap reads or ignores them by job (no unknown-key error), so a change of job keeps them
    || (indexedOk && !!indexedKind(k) && !['load', 'store'].includes(indexedKind(k)))
    || (r.field_lists || []).some((s) => FL_RX(s.kind).test(k));      // transient loadN / storeN
  const parked = S.m.parked || (S.m.parked = {});
  for (const [k, v] of Object.entries(parked)) {
    if (!k.startsWith('@') && isKnown(k) && !(k in S.m.values)) { S.m.values[k] = v; delete parked[k]; }
  }
  for (const k of Object.keys(S.m.values)) {
    if (!isKnown(k)) { parked[k] = S.m.values[k]; delete S.m.values[k]; }
  }
  for (const list of ['surfaces', 'controls', 'stations']) {        // the wing geometry rows (surfaceN, ...)
    const pk = '@' + list;
    if (!indexedOk && (S.m[list] || []).length) { parked[pk] = S.m[list]; S.m[list] = []; }
    else if (indexedOk && parked[pk] && !(S.m[list] || []).length) { S.m[list] = parked[pk]; delete parked[pk]; }
  }
}

/** An aero-only job with the empty 'nastran' placeholder: remove it (no structure_file to ask for, like the shipped configs). */
function dropEmptyStructure() {
  const st = editor.structure();
  if (!structureFree() || !(FILE_STRUCTS.includes(st) || GEOM_STRUCTS.includes(st)) || String(S.m.values.structure_file || '').trim()) return false;
  changeStructure('');
  return true;
}

function chooseMode(m) {
  if (m) S.m.values.mode = m; else delete S.m.values.mode;
  syncRouteSelectors();
  // U11: a method switch keeps the case's values; the example of another method is never loaded over them
  if (dropEmptyStructure()) return;
  modelChanged({ form: true });
}

/** Method dropdown: value "model:mode" (a method can switch the route, e.g. Flutter -> transonic TSD). */
function onMethodSelect(val) {
  const [model, mode] = String(val).split(':');
  chooseMethod(model, mode);
}

/** Job cards. Built once and then only marked: rebuilding them on every model change would swap the button
 *  under a press in progress (mouse down on the old card, up on the new one) and lose the click. */
function renderJobCards() {
  const box = $('#jobCards');
  if (!box || !S.models || !S.models.tasks) return;
  const { task } = currentTask();
  const ids = S.models.tasks.map((t) => t.task);
  const have = [...box.children].map((b) => b.dataset.task);
  if (have.length === ids.length && have.every((id, i) => id === ids[i])) {
    for (const b of box.children) {
      const on = !!task && task.task === b.dataset.task;
      b.classList.toggle('active', on);
      b.setAttribute('aria-pressed', String(on));
    }
    return;
  }
  clear(box);
  for (const t of S.models.tasks) {
    const on = !!task && task.task === t.task;
    const [title, line] = TASK_CARD[t.task] || [t.title.replace(/\s*[(/].*$/, ''), firstClause(t.description.split(':')[0])];
    box.append(el('button.jobcard' + (on ? '.active' : ''), {
      type: 'button', 'data-job': t.task, 'data-task': t.task, 'aria-pressed': String(on), onclick: () => chooseTask(t.task),
      title: `${t.title}: ${t.description}${TASK_KO[t.task] ? `
${TASK_KO[t.task]}` : ''}`,
    }, el('div.jt', { text: title }), el('div.jd', { text: line })));
  }
}

/** One-line purpose of a method, unless the method name already says it. */
function methodNote(m, shown = m.label) {
  const note = METHOD_NOTE[`${m.model}:${m.mode}`] || '';
  const words = (x) => String(x).toLowerCase().match(/[a-z0-9]{4,}/g) || [];
  const have = new Set(words(shown));                 // the name on the row (a group's short name says less than the label)
  const nw = words(note);
  return nw.length && nw.filter((w) => have.has(w)).length / nw.length >= 0.6 ? '' : note;
}

/** The method choice under the task cards: one radio row per method with a line saying what it is for.
 *  The hidden #selMode keeps the same choice for narrow screens and scripts. */
function renderMethodRows(task, method) {
  const sec = $('#jobMethod'), box = $('#methodRows');
  if (!sec || !box) return;
  const v = S.m.values;
  const model = String(v.model || '').toLowerCase(), mode = effMode();
  const items = task ? task.methods.map((m) => ({ val: `${m.model}:${m.mode}`, m })) : [];
  if (task && !method) items.unshift({ val: `${model}:${mode}`, m: { model, mode, label: `${model} / ${mode || '(default)'} (not a listed method)` } });
  sec.hidden = items.length < 2;               // a task with one method has nothing to choose
  const cur = method ? `${method.model}:${method.mode}` : `${model}:${mode}`;
  const rec = recommendedMethods();
  const free = freeAircraft();
  const key = items.map((i) => i.val).join('|') + `|${free}|${clampedModel()}|${[...rec].join(',')}|${keysShown()}`;
  if (box.dataset.key !== key) {
    box.dataset.key = key;
    clear(box);
    // Tasks with many methods show them in titled groups (labels.js METHOD_GROUPS), laid out in two columns.
    const groups = (task && METHOD_GROUPS[task.task]) || null;
    const row = ({ val, m }) => {
      const note = methodNote(m, groups ? (m.short || m.label) : m.label);
      const r = S.models.routes[m.model];
      // the spec's mode text is written in config keys ("step of amplitude_deg"): only with "Config keys" on
      const full = [m.specLabel && !sameText(m.specLabel, m.label) ? `${m.specLabel}.` : '',
        keysShown() && r && r.modes[m.mode] ? `${r.modes[m.mode][0].toUpperCase()}${r.modes[m.mode].slice(1)}.` : '',
        keysShown() ? `Config: model ${m.model}, mode ${m.mode || '(default)'}.` : ''].filter(Boolean).join(' ');
      return el('label.mrow', { 'data-method': val, title: full },
        // a click on the preselected method is the user's choice as well: it fires no change, and a later choice of
        // structure must not move away from it
        el('input', { type: 'radio', name: 'jobMethod', value: val, onclick: () => { S.m.methodAuto = false; },
          onchange: (e) => { if (e.target.checked) onMethodSelect(val); } }),
        el('span.mtext', {},
          el('span.mname', { text: groups ? (m.short || m.label) : m.label },
            rec.has(val) ? el('span.mrec', { text: 'Recommended' }) : null),
          note ? el('span.mnote', { text: note }) : null,
          m.needs_free_flying && !free ? el('span.mnote.warn', { text: clampedModel() ? 'Needs a free-flying model (the built-in demo aircraft, or an imported model of the free aircraft); this structure is clamped at its root.'
            : structurePending() ? 'Needs a model of the free-flying aircraft: import it on Structure (or use the built-in demo aircraft).'
            : 'Needs a free-flying model: set “Rigid-body motions (free-free)” on Structure if this model is free-free.' }) : null));
    };
    box.classList.toggle('grouped', !!groups);
    if (!groups) for (const it of items) box.append(row(it));
    else {
      const left = [...items];
      const take = (keys) => keys.map((k) => left.findIndex((i) => i.val === k)).filter((i) => i >= 0).sort((a, b) => b - a)
        .map((i) => left.splice(i, 1)[0]).reverse();
      const parts = groups.map(([title, keys]) => [title, take(keys)]);
      if (left.length) parts.push(['Other', left]);
      for (const [title, its] of parts) {
        if (!its.length) continue;
        box.append(el('div.mgroup', { role: 'group', 'aria-label': title }, el('div.mgtitle', { text: title }), ...its.map(row)));
      }
    }
  }
  for (const row of box.querySelectorAll('.mrow')) {
    const on = row.dataset.method === cur;
    row.classList.toggle('active', on);
    row.querySelector('input').checked = on;
  }
}

/** Flow list, greyed tabs and one-line job text; called with every model change. */
function renderJob() {
  const v = S.m.values;
  const ti = $('#jobTitle');
  if (ti && document.activeElement !== ti) ti.value = v.title || '';
  const skip = skippedSteps();
  const steps = flowSteps();
  const fl = $('#jobFlow');
  // Steps the job does not need are left out of the flow and the tab bar; the rest are numbered in order.
  // A Structure step the job does not read (rigid aero whose planform comes from the Aero surfaces) stays in
  // reach, unnumbered and marked "not used"; Next / Back step over it.
  const unused = !skip.has('structure') && structureUnused() ? new Set(['structure']) : new Set();
  const shown = steps.filter(([id]) => !skip.has(id) && !unused.has(id));
  if (fl) {
    clear(fl);
    let i = 0;
    for (const [id, name, desc] of steps.filter(([sid]) => !skip.has(sid))) {
      const off = unused.has(id);
      fl.append(el(off ? 'li.unused' : 'li', { 'data-step': id, onclick: () => { if (hooks.goStep) hooks.goStep(id); } },
        el('i', { text: off ? '–' : String(++i) }),
        el('div', {}, el('b', { text: off ? `${name} (not used)` : name }), el('small', { text: off ? UNUSED_STRUCT_TEXT : desc }))));
    }
  }
  steps.forEach(([id, name, desc]) => {
    const t = $(`#mainTabs [data-tab="${id}"]`);
    if (!t) return;
    if (['structure', 'aero', 'dlm', 'spline'].includes(id)) t.classList.toggle('skip', skip.has(id));
    const off = unused.has(id);
    t.classList.toggle('unused', off);
    const n = shown.findIndex(([sid]) => sid === id) + 1;
    const want = `${n || ''}${name}${off ? 'not used' : ''}`;
    if (t.textContent.replace(/\s+/g, '') !== want.replace(/\s+/g, '')) {
      t.replaceChildren(el('i', { text: n ? String(n) : '' }), name, ...(off ? [el('span.tnote', { text: 'not used' })] : []));
    }
    t.title = off ? `${name}: ${UNUSED_STRUCT_TEXT}` : desc;
  });
  const h = $('#analysisHead');
  if (h) h.textContent = steps.find(([id]) => id === 'analysis')[1];
  window.dispatchEvent(new Event('flaap:steps'));
  const aj = $('#analysisJob');
  if (aj) {
    // the job, plus the method's description only when it says more than the method name
    // (task title without its bracketed list of methods, and no "store ejection: " prefix that repeats the method)
    const { task, method } = currentTask();
    let desc = !route() ? '' : (!keysShown() && route().mode_tips?.[effMode()]) || shortHelp(route().modes[effMode()] || route().description);
    const pre = desc.match(/^([^:]{1,40}):\s+(.+)$/);
    if (pre && method && sameText(method.label.slice(0, pre[1].length), pre[1])) desc = pre[2];
    const head = task && method ? taskAndMethod(task, method) : jobLabel('no job chosen');
    const full = `${head}${desc && !sameText(desc, method?.label) ? `. ${desc[0].toUpperCase()}${desc.slice(1)}` : ''}`;
    aj.textContent = head;
    if (full !== head) aj.append(qmark(full.slice(head.length + 2), { title: 'About this method' }));
    if (S.presetFill?.source) aj.append(el('div.small.dim.preset-src', {
      text: `Starting values from the built-in example ${S.presetFill.source.replace(/^configs\//, '')}; change any of them below.` }));
  }
  renderTaskNote();
}

// ---------------------------------------------------------------- real model preview (server builds the case)
function resetPreview() {
  editor.stageViews.clear();
  editor.needsFit = true;
  stageSelections.clear();
  cameraStage = null;
  cameras3d.clear();
  S.pv = null; S.pvKeys = null; S.pvError = null;
  S.bodiesOnly = false;
  S.pvSeq++; S.pvLoading = false; S.fitPending = false; busyBadge(false);
  // the first model built after a structure change is framed in 3D (a beam typed in field by field has no
  // earlier view: without this it is drawn outside the empty view until Fit)
  S.pvFirst = true;
  editor.setGenerated([]);
}
// rigid_ (rigid_modes, rigid_hz, ...), bulk_file and subcase change the modal model too: the "Structure model" card
// (rigid-body mode count, mass) must not read as current after them
const STRUCT_KEY = /^\s*(structure|struct_|plate_|thickness|material|young|poisson|clamp|nmodes|units|length_scale|mass_scale|fe_type|mesh_size|nelem|rigid_|bulk_file|subcase|modal_matrices_file|mass_matrix_|mode_stress_file)/;
/** The case text without its study: other values to run do not change the model that is drawn. A varied setting that
 *  the case itself does not give takes its first value there, so then the study lines count. */
function withoutStudy(t) {
  const own = ['study_key', 'study_key2'].every((k) => !S.m.values[k] || String(S.m.values[k]).trim().toLowerCase().split(':')[0] in S.m.values);
  return own ? t.split('\n').filter((l) => !/^\s*study_/.test(l)).join('\n') : t;
}
function pvKeys() {
  const t = $('#cfgText').value;
  const sk = t.split('\n').filter((l) => STRUCT_KEY.test(l) && !/^\s*struct_translate\b/.test(l)).join('\n');
  return { full: `${withoutStudy(t)}|${S.source}`, loose: `${sk}|${S.source}`, deck: String(S.m.values.aero_deck || '').trim() };
}
/** The preview error while it belongs to the case as it is now: a fixed cause does not leave the old error up (P11);
 *  the next step that needs the preview builds it again. */
function pvErrNow() {
  if (S.pvError && S.pvErrKey !== pvKeys().full) S.pvError = null;
  if (!S.pvError) S.pvErrField = null;      // the field of an error that is gone is not marked
  return S.pvError;
}
/** strict: the preview matches the whole config text; loose: it matches the structure keys (translation excluded, it is applied locally).
 *  A preview of the structure alone (the panels / spline failed: aero_error) is never strict-fresh: the panel and
 *  interpolation steps show its error (S.pvError) instead of checks on panels that were not built. */
function pvFresh(strict) {
  if (!S.pv || !S.pvKeys) return false;
  const k = pvKeys();
  return strict ? S.pvKeys.full === k.full && !S.pv.aero_error : S.pvKeys.loose === k.loose;
}

/** Top-bar server badge while the server builds the model (preview, checks): "Building the model… 12 s". */
let busyTimer = null;
function busyBadge(on, what = 'Building the model') {
  const b = $('#serverBadge'); if (!b) return;
  clearInterval(busyTimer); busyTimer = null;
  if (!on) {
    if (b.classList.contains('busy')) {
      b.className = b.dataset.idleClass || 'badge ok'; b.textContent = b.dataset.idleText || 'Server ready'; b.title = b.dataset.idleTitle || '';
      b.hidden = b.className === 'badge ok';
    }
    return;
  }
  const t0 = Date.now();
  b.className = 'badge run busy'; b.hidden = false;
  b.title = 'The server is building the structure, aero panels and interpolation of this case for the views and checks.';
  const tick = () => { const s = Math.round((Date.now() - t0) / 1000); b.textContent = `${what}…${s >= 2 ? ` ${s} s` : ''}`; };
  tick(); busyTimer = setInterval(tick, 1000);
}

async function ensurePreview({ strict = true, force = false } = {}) {
  if (plantRoute()) { S.pv = null; S.pvKeys = null; S.pvError = null; return null; }      // plants have no mesh to preview
  if (structureBlock()) { S.pv = null; S.pvKeys = null; S.pvError = null; return null; }   // no structure / file yet: nothing to build, the steps say so
  if (!force && pvFresh(strict)) return S.pv;
  const k = pvKeys();
  const text = $('#cfgText').value;
  const T0 = orientFromValues(S.m.values);
  const seq = ++S.pvSeq;
  S.pvLoading = true; S.pvError = null;
  busyBadge(true);
  refreshPreviewUi();
  try {
    const r = await api.preview(text, S.source, () => seq === S.pvSeq);
    if (seq !== S.pvSeq) return S.pv;
    if (!r || r.ok === false) {
      S.pv = null; S.pvKeys = null; S.pvError = (r && r.error) || 'The preview could not be built.'; S.pvErrKey = k.full;
      // an input-caused build failure names its field (preview_text: diagnostics.from_exception)
      S.pvErrField = errField(r?.error_field);
      S.pvSpcSets = Array.isArray(r?.spc_sets) ? r.spc_sets : null;      // a half-model deck: its SPC sets, to pick one
      // the deck's size / material read without the build (the units do not depend on the SPC set): Units card
      S.pvUnits = r?.units_structure?.bbox ? { st: r.units_structure, loose: k.loose } : null;
      S.pvFailDeck = r && 'deck_aero' in r ? r.deck_aero : undefined;   // the deck's aero cards still say what it holds
      afterPreviewFail();
    }
    else {
      // reader warnings (e.g. GRIDs of an ECHO = NONE .f06 taken from another file in its folder): once each
      const notes = (r.notes || []).join('\n');
      // the half-model symmetry warning is already said in words at Mirror plane (Aero geometry); the rest in field words
      if (notes && notes !== S.pvNotes) for (const n of r.notes) if (!/^\s*symmetry none\b/i.test(n)) toast(words(n));
      S.pvNotes = notes;
      // the structure was built but the panels / spline were not (preview_text: _structure_part): the Structure step
      // draws the structure, the aero steps show this error with its field
      const ae = r.aero_error;
      if (ae) { S.pvError = ae.error || 'The aero panels could not be built.'; S.pvErrKey = k.full; S.pvErrField = errField(ae.error_field); }
      S.pv = r; S.pvKeys = k; S.pvT = T0; S.pvUnits = null; afterPreview(); const oc = $('#orientCard'); if (S.stage === 'structure' && oc && !oc.contains(document.activeElement)) renderOrientCard(); fillUnitsCard(); }
  } catch (e) {
    if (seq === S.pvSeq) { S.pv = null; S.pvKeys = null; S.pvUnits = null; S.pvError = e.message; S.pvErrKey = k.full; afterPreviewFail(); }
  } finally {
    if (seq === S.pvSeq) {
      S.pvLoading = false; busyBadge(false); refreshPreviewUi();
      if (!S.pv && S.stage === 'structure') fillUnitsCard();   // a failed read clears the size read from the earlier file
      if ((S.fitPending || S.pvFirst) && S.pv) { S.fitPending = false; S.pvFirst = false; requestAnimationFrame(() => { if (g3 && S.view3d) g3.fit(); }); }
    }
  }
  return S.pv;
}

const AUTO_SURFACE_STRUCTS = ['nastran', 'ansys', 'openradioss', 'openradioss_eig', 'calculix', 'gmsh', 'geometry', 'stl', 'beam'];
/** Structure without preset / plate planform and without surfaceN: the builder generates the aero planform from the nodes. */
// the server's list (/api/models auto_surface_structures: the file imports modal_txt, unv, op2 ... too) plus beam
const autoPlanform = () => (AUTO_SURFACE_STRUCTS.includes(editor.structure())
  || (S.models?.auto_surface_structures || []).includes(editor.structure()) || legacyDeck()) && !S.m.surfaces.length;
/** The folder of an original Fortran deck: it brings its own fixed aero panels. */
const legacyDeck = () => editor.structure() === 'legacy';

/** New preview: show the planform generated from the structure, refresh the mode count and auto bref in the form. */
function afterPreview() {
  const gen = autoPlanform() && S.pv && S.pv.aero && S.pv.aero.surfaces ? S.pv.aero.surfaces : [];
  const deck = !!S.m.values.aero_deck && String(S.m.values.structure || '').toLowerCase() === 'nastran';
  const hadGen = (editor.generated || []).length > 0;
  editor.setGenerated(deck ? gen.map((s) => ({ ...s, fromDeck: true })) : gen);
  // a planform that arrives after none was drawn (first build, another aero deck): frame it, the old view may be
  // of the structure in other units (a deck in inches with panels in metres)
  if (!hadGen && gen.length) {
    editor.stageViews.delete('aero');
    if (editor.stage === 'aero') editor.fit();
  }
  // draw user surfaces with the box edges the builder actually used (align_controls, align_wakes); display only, not saved
  const built = new Map(((S.pv && S.pv.aero && S.pv.aero.surfaces) || []).map((s) => [s.name, s]));
  for (const s of S.m.surfaces) {
    const b = built.get(s.name);
    s.cs = b && b.nchord === s.nchord ? b.cs : null;
    s.ss = b ? b.ss : null;
    s.ssFor = s.nspan;
  }
  const busy = document.activeElement && document.activeElement.closest && document.activeElement.closest('#formStructure, #formAero, #routeForm');
  if (!busy) renderForm();
  else refreshFactsCard();          // the form keeps the field being typed in; the "Structure model" card still follows
  if (S.stage === 'aero') {
    renderTree();
    const typing = document.activeElement && document.activeElement.closest && document.activeElement.closest('#props');
    if (!S.sel) renderProps(); else if (!typing) { refreshDerived(); refreshJig(); refreshPlanformTable(); }
    if (S.view3d && g3) g3.refresh();
  }
}
/** "Structure model" card in place (no form re-render, so the field being typed in keeps its focus): the facts of
 *  the current preview, or greyed while the structure keys have changed since the preview was built. */
function refreshFactsCard() {
  const card = $('#modelFacts');
  if (!card) return;
  const fresh = S.pv && pvFresh(false) && S.pv.structure?.facts;
  card.classList.toggle('stale', !fresh);
  card.title = fresh ? '' : 'Updating: the structure settings changed since these numbers were read';
  if (!fresh) return;
  const body = card.querySelector(':scope > div');
  if (body) renderModelFacts(body, S.pv.structure.facts, { builtIn: sourceKind(editor.structure()) === 'preset', typed: ['beam', 'plate'].includes(sourceKind(editor.structure())) });
}
/** A96: the model could not be read: the facts of the previous file ("Structure model" card, "6 in the file, 6
 *  used") go at once, so nothing beside the error reads as belonging to the bad file. */
function afterPreviewFail() {
  $('#modelFacts')?.remove();
  const live = document.querySelector('#nmodesRow .help.one');
  if (live) live.hidden = true;
  const busy = document.activeElement && document.activeElement.closest && document.activeElement.closest('#formStructure, #formAero, #routeForm');
  if (!busy) renderForm();
}
/** Aero geometry step: keep the case preview current, so the planform numbers and the jig shape are flaap's own. */
const refetchGeom = debounce(() => {
  if (curStep !== 'aero' || plantRoute() || structureBlock()) return;
  ensurePreview({ strict: true }).catch(() => {});
}, 700);

/** "Generate aero panels from structure": build the case, then turn the generated planform into editable surfaceN. */
async function generateFromStructure() {
  if (S.m.surfaces.length && !window.confirm('Replace the current aero surfaces by the planform generated from the structure?')) return;
  const bare = { ...S.m, surfaces: [], controls: [] };              // same case without surfaceN: the builder's own planform
  toast('Reading the structure and generating the planform…');
  let list = null, err = null;
  try {
    const r = await api.preview(generateConfig(bare), S.source);
    if (!r || r.ok === false) err = (r && r.error) || 'preview failed';
    else if (r.aero_error) err = r.aero_error.error;           // the structure was read, its planform not built
    else list = r.aero && r.aero.surfaces;
  } catch (e) { err = e.message; }
  if (!list || !list.length) {
    toast(err || 'No planform could be generated (stick / beam model, or no span along y).', true);
    return;
  }
  S.m.surfaces = list.map((s) => ({ name: s.name, rle: [...s.rle], rc: s.rc, tle: [...s.tle], tc: s.tc, nchord: s.nchord, nspan: s.nspan }));
  // keep the auto behaviour per platform: box edges on the control hinge / eta lines (the builder re-aligns after
  // each edit of nchord / nspan), and the surface names tie each spline to the nodes of its own FE part
  if (list.some((s) => (s.controls || []).length)) S.m.values.align_controls = 'yes';
  S.m.controls = S.m.controls.filter((c) => S.m.surfaces.some((s) => s.name === c.surface));
  for (const s of list) for (const c of s.controls || []) {   // control surfaces found as separate FE parts
    S.m.controls = S.m.controls.filter((o) => !(o.surface === s.name && o.name === c.name));
    S.m.controls.push({ name: c.name, surface: s.name, hinge: c.hinge, eta0: c.eta0, eta1: c.eta1 });
  }
  editor.setGenerated([]);
  select({ kind: 'surface', i: 0 });
  modelChanged({ form: true });
  editor.fit(); if (g3 && S.view3d) g3.fit();
  toast(`${list.length} aero surface(s) generated from the structural nodes; edit the coordinates as needed`);
}

/** Model files can be dropped straight onto the drawing area (2D or 3D) in the Structure and Aero steps. */
function wireViewDrop() {
  const wrap = $('#editorWrap');
  if (!wrap) return;
  const hasFiles = (e) => e.dataTransfer && [...(e.dataTransfer.types || [])].includes('Files');
  let depth = 0;
  wrap.addEventListener('dragenter', (e) => { if (!hasFiles(e)) return; e.preventDefault(); depth++; wrap.classList.add('drop-over'); });
  wrap.addEventListener('dragover', (e) => { if (hasFiles(e)) e.preventDefault(); });
  wrap.addEventListener('dragleave', () => { if (--depth <= 0) { depth = 0; wrap.classList.remove('drop-over'); } });
  wrap.addEventListener('drop', async (e) => {
    if (!hasFiles(e)) return;
    e.preventDefault(); depth = 0; wrap.classList.remove('drop-over');
    const files = [...e.dataTransfer.files];
    if (!files.some((f) => MODEL_EXT.includes(extOf(f.name)))) { toast(`not a model file: ${files.map((f) => f.name).join(', ')}`, true); return; }
    $('#viewDropText').textContent = 'Uploading…'; $('#viewDrop').hidden = false;
    const r = await uploadModelFiles(files, (t) => { if (t) $('#viewDropText').textContent = t.trim(); });
    if (r) adoptModelFile(r.path, r.companions); else updateViewOverlay();
  });
  const br = $('#viewDropBrowse'), pk = $('#viewDropPick');
  const sketchPlate = () => {
    changeStructure('plate');
    editor.setTool('drawPlate');
    $('#editorCanvas').focus();
  };
  $('#viewSketchPlate').addEventListener('click', sketchPlate);
  $('#startPlate')?.addEventListener('click', () => {
    if (S.m.surfaces.length === 1) changeStructure('plate');   // the drawn wing becomes the plate: nothing to sketch
    else sketchPlate();
  });
  $('#startBeam')?.addEventListener('click', () => changeStructure('beam'));
  // a rigid-aero job (steady TSD / UVLM / VLM): no structure, the planform comes from the Aero geometry surfaces
  $('#startNone')?.addEventListener('click', () => {
    S.aeroOnly = true;
    updateViewOverlay();
    hooks.goStep?.('aero');
  });
  // A79: the card also chooses Import file, so the inspector shows File format + Model file (with the shipped
  // examples) whether or not the system file dialog is used
  $('#startImport')?.addEventListener('click', () => {
    if (structurePending()) changeStructure(sourceChoices.get('file') || 'nastran');
    if (pk) pk.click();
    requestAnimationFrame(() => {
      const z = document.querySelector('#formStructure .filedrop');
      if (!z) return;
      z.scrollIntoView({ block: 'nearest' });
      z.classList.add('flash'); setTimeout(() => z.classList.remove('flash'), 1200);
    });
  });
  if (br && pk) {
    br.addEventListener('click', () => pk.click());
    pk.addEventListener('change', async () => { const r = await uploadModelFiles(pk.files); pk.value = ''; if (r) adoptModelFile(r.path, r.companions); });
    // the file dialog closed without a file: say where else a file goes (else the click seems to do nothing)
    pk.addEventListener('cancel', () => {
      if (!structurePending()) return;
      toast('No file chosen. Drop the file on the drawing area, or click Import file on the right to pick the format first.');
      const imp = document.querySelector('#formStructure [data-source-kind="file"]');
      if (imp) { imp.classList.add('flash'); setTimeout(() => imp.classList.remove('flash'), 1200); }
    });
  }
}

/** What stands for the structure of a case without one: a beam given by its stiffness, or a rigid wing. */
const noStructureText = () => (S.m.values.elastica_ei ? 'wing as a flexible beam (stiffness on the Load case step)' : 'none (rigid aerodynamics)');

/** Jobs that read no structure at all (panel aerodynamics only): their config needs no 'structure' key. */
function structureFree() {
  const model = String(S.m.values.model || '').toLowerCase(), mode = String(S.m.values.mode || '').toLowerCase();
  return (model === 'uvlm' && mode !== 'flutter') || ((model === 'tsd' || model === 'aero') && (mode === 'steady' || mode === 'heating'));
}
/** A rigid-aero job with its own lifting surfaces: flaap builds the panels from the surfaces and never reads the
 *  structure (builder.build_case with need_modes=False), so the Structure step is not used. */
const geometryGives = () => (S.m.surfaces && S.m.surfaces.length ? 'the Aero geometry surfaces give the planform' : 'the Aero geometry bodies give the shape');
const UNUSED_STRUCT_TEXT = 'not used by this job: the lifting surfaces of the Aero geometry step give the planform. A structure is read only when there are no surfaces.';
function structureUnused() {
  return structureFree() && !plantRoute() && !!((S.m.surfaces && S.m.surfaces.length)
    || (effMode() === 'heating' && !S.m.values.structure && bodyKeys().length));
}
/** The structure as the case names it: '' when the job does not use one and the config does not set it (then the
 *  route default, goland, is not something the user chose: no "Goland wing is set", no "_goland" in the run name). */
function namedStructure() {
  const st = editor.structure();
  return structureUnused() && !String(S.m.values.structure || '').trim() ? '' : st;
}

/** Built-in examples this job can use, as buttons in the "Where does the structure come from?" box. */
function fillStartExamples() {
  const list = $('#startExampleList');
  if (!list) return;
  const sk = route()?.groups.flatMap((g) => g.keys).find((k) => k.key === 'structure');
  let names = STRUCT_GROUPS[0][1].filter((o) => !sk?.choices || sk.choices.includes(o));
  // a maneuver is flown with a control surface: the examples that have one come first
  if (String(S.m.values.model || '').toLowerCase() === 'maneuver') names = [...names].sort((a, b) => Number(EXAMPLES_WITH_CONTROL.includes(b)) - Number(EXAMPLES_WITH_CONTROL.includes(a)));
  if (list.dataset.names === names.join(',')) return;
  list.dataset.names = names.join(',');
  clear(list).append(...names.map((o) => el('button.btn.small', { type: 'button', 'data-example': o, onclick: () => changeStructure(o) }, STRUCT_TEXT[o] || o)));
}

/** Message over the drawing area while the structure file is missing, being read, or failed to read. */
function updateViewOverlay() {
  const box = $('#viewDrop');
  if (!box) return;
  const st = editor.structure();
  // a built-in plant without a wing (typical section): no drawing area, its parameters sit in the inspector
  const noWing = plantRoute() && String(st || route()?.defaults?.structure || '').toLowerCase() === 'section';
  $('#ws-geom').classList.toggle('no-canvas', noWing);
  const vp = $('#viewPlant');
  if (vp) vp.hidden = !noWing;
  const dt = $('#drawingTitle');
  if (dt && curStep === 'structure') dt.textContent = noWing ? 'Typical section' : 'Structure planform';
  if (noWing) updateSectionSketches();
  const sh = $('#stepHint');
  if (sh && (curStep === 'structure' || curStep === 'aero')) sh.textContent = stepHint(curStep);
  const fileBased = FILE_STRUCTS.includes(st) || GEOM_STRUCTS.includes(st);
  const structFree = structureFree();
  const onStep = curStep === 'structure' || (curStep === 'aero' && !structFree);   // aero-only jobs read no structure file
  const noFile = fileBased && !String(S.m.values.structure_file || '').trim();
  const pending = structurePending();
  // On Aero geometry the starts give way to the drawing: with a drawing tool in hand they would take the drag, and
  // over a wing or body already made they would hide it (the Run step still asks for the structure).
  const drawing = curStep === 'aero' && (editor.tool !== 'select' || !!S.m.surfaces.length || !!bodyKeys().length);
  // New case: the starts (import / draw a plate / beam / built-in example) instead of a preview of a default wing.
  const start = $('#viewStart');
  if (start) {
    start.hidden = !(pending && onStep) || drawing;
    if (!start.hidden) fillStartExamples();
    const none = $('#startNone');
    if (none) none.hidden = !structFree;
    const beam = $('#startBeam'), sc = route()?.groups.flatMap((g) => g.keys).find((k) => k.key === 'structure')?.choices;
    if (beam) beam.hidden = !!sc && !sc.includes('beam');      // the same sources as the inspector
  }
  for (const id of ['#viewDropText', '#viewDropBrowse']) { const n = $(id); if (n) n.hidden = pending; }
  // nothing to orient or move (yet); a rigid-aero job with "No structure" has nothing to orient at all
  // modal / static solves the deck in its own basic axes: no aero frame to orient into (shown while the case sets one)
  const staticAxes = staticSolve() && !ORIENT_KEYS.some((k) => k in S.m.values);
  for (const id of ['#orientSection', '#moveSection']) { const n = $(id); if (n) n.hidden = (pending || noWing || (structFree && !st) || staticAxes) && curStep === 'structure'; }
  $('#viewSketchPlate').hidden = pending || curStep !== 'structure' || !noFile || plantRoute();
  $('#inspectorTitle').closest('section').hidden = curStep === 'structure' && (noFile || pending || noWing);   // section: no planform
  const srcH = $('#formStructure')?.previousElementSibling;
  if (srcH) srcH.textContent = 'Structure source';
  const pk = $('#viewDropPick');
  if (pk) pk.accept = pending ? MODEL_EXT.join(',') : fileAccept();
  if (pending && onStep) {
    box.hidden = drawing;
    box.classList.remove('err');
    box.classList.add('empty');
    viewDropGo(false);
    return;
  }
  let msg = null, err = false;
  notBuiltKey = null;
  // the inputs on the right do not give a model (U88 / U73); a structure built without its panels (aero_error) is said
  // on Aero geometry only, not over the structure being read
  const notBuilt = onStep && !!pvErrNow() && (!S.pv || (curStep === 'aero' && !!S.pv.aero_error));
  if (!onStep) msg = null;
  // rigid aero with "No structure": an aero planform still to be drawn is no error on the Structure step (it was a
  // red "The model could not be built: aero needs a planform ..." box before the user reached Aero geometry)
  else if (structFree && !st && curStep === 'structure') msg = notBuilt ? 'No structure needed: this job is rigid aero. Draw the planform on the next step, Aero geometry.' : null;
  else if (!fileBased) { if (notBuilt) { msg = notBuiltWords(); err = !notBuiltFill; } }
  else if (noFile) msg = st === 'nastran' ? 'Drop a Nastran .f06 (SOL 103 modes) here' : `Drop the ${STRUCT_TEXT[st] || st} file here`;
  else if (S.pvLoading && !S.pv) msg = 'Reading the structure…';
  else if (needsBulk() && !S.m.values.bulk_file) {
    msg = 'This .f06 has modes but no GRID coordinates (the run used ECHO = NONE). Drop its bulk data here '
      + `(.bdf / .dat, or an .f06 of the same FE model with the bulk data echo); it becomes “${keyLabel('bulk_file')}”. `
      + `Details: ${pvErrText(S.pvError)}`;
    err = true;
  } else if (needsBulk()) {
    msg = `“${keyLabel('bulk_file')}” does not give the GRID coordinates: ${pvErrText(S.pvError)} Drop a complete bulk file here to replace it.`;
    err = true;
  } else if (notBuilt) { msg = notBuiltWords(); err = !notBuiltFill; }
  box.hidden = !msg;
  box.classList.toggle('err', err);
  box.classList.toggle('empty', noFile);
  box.classList.toggle('low', curStep === 'aero' && !noFile);   // the planform being edited stays visible above it
  if (msg) $('#viewDropText').textContent = msg;
  if (!fileBased && $('#viewDropBrowse')) $('#viewDropBrowse').hidden = true;   // nothing to browse for a beam / example
  viewDropGo(!!msg && !!notBuiltKey);
}
/** Why the model is not drawn: the structure field whose error stops it (the reason is under that field), else the
 *  reader's / builder's own words. Never a pointer to a field that shows nothing (U73). */
let notBuiltKey = null;   // the field the overlay's "Go to the field" opens
let notBuiltFill = false; // the overlay only asks for values not given yet (not an error colour)
function notBuiltWords() {
  // a check of an earlier text (e.g. before the file was uploaded) does not say why this text gives no model
  const d = S.lastDiag && S.lastDiagText === $('#cfgText').value ? S.lastDiag : null;
  notBuiltKey = null; notBuiltFill = false;
  // F4: every structure field the check refuses, counted; empty ones are said as "fill in", not "needs a change"
  const ks = [];
  for (const g of d ? d.diagnostics : []) {
    if (g.severity !== 'error' || g.caused_by) continue;
    const k = diagKey(g);
    if (k && stepOfKey(k) === 'structure' && !ks.includes(k)) ks.push(k);
  }
  if (ks.length) {
    notBuiltKey = ks[0];
    const empty = ks.filter((k) => S.m.values[k] == null || String(S.m.values[k]).trim() === '');
    if (empty.length === ks.length) {
      notBuiltFill = true;
      return ks.length === 1 ? `The model is drawn when “${fieldLabel(ks[0])}” is filled in.`
        : `The model is drawn when the ${ks.length} required values on the right are filled in (first: “${fieldLabel(ks[0])}”).`;
    }
    return ks.length === 1 ? `The model is not drawn: “${fieldLabel(ks[0])}” needs a change (the reason is under it).`
      : `The model is not drawn: ${ks.length} structure fields need a change (the reasons are under them; first: “${fieldLabel(ks[0])}”).`;
  }
  if (pvErrNow() && S.pvErrField && stepOfKey(S.pvErrField)) {
    notBuiltKey = S.pvErrField;
    const t = moreText(pvErrText(pvErrNow()));
    return `${S.pv?.aero_error ? 'The aero panels cannot be built' : 'The model cannot be built'}: ${t[0]}${t.length > 1 ? ` The whole reason is under “${fieldLabel(S.pvErrField)}”.` : ''}`;
  }
  if (S.pv?.aero_error) return `The aero panels cannot be built: ${pvErrText(pvErrNow())}`;
  return `${sourceKind(editor.structure()) === 'file' ? 'Could not read the structure' : 'The model could not be built'}: ${pvErrText(pvErrNow())}`;
}
/** The overlay's "Go to the field" button (only while notBuiltWords named a field). */
function viewDropGo(show) {
  let b = $('#viewDropGo');
  if (!b && show) {
    b = el('button.btn.small', { id: 'viewDropGo', type: 'button', onclick: () => { if (notBuiltKey) goField(notBuiltKey); } }, 'Go to the field');
    $('#viewDropText')?.after(b);
  }
  if (b) b.hidden = !show;
}

function refreshPreviewUi() {
  // the aero deck's panels are being read (or failed: the overlay says why): no "draw a wing" hint over the plan
  // aerodynamic heating also runs on bodies alone: the hint names them, and goes away once there is one
  const heatWord = effMode() !== 'heating' ? undefined : bodyKeys().length ? null
    : 'No wing or body yet. Drag a wing with "Sketch wing", or add a body (a cone, a missile nose) with "+ Body" on the left.';
  const deckWord = deckInUse() && autoPlanform() ? (S.pvLoading ? 'Reading the panels of the aero deck…' : null) : heatWord;
  if (editor.emptyText !== deckWord) { editor.emptyText = deckWord; editor.render(); }
  // bodies alone come with the preview, after the plan was framed: frame them once, so the whole body is in view
  const bodiesOnly = editor.stage === 'aero' && !editor.aeroSurfaces().length && !!builtBodies();
  if (bodiesOnly && !S.bodiesOnly) editor.fit();
  if (editor.stage === 'aero') S.bodiesOnly = bodiesOnly;
  updateViewOverlay();
  if (S.view3d && g3 && !S.hold) g3.refresh();
  if (curStep === 'aero') updateSymNote();
  if (curStep === 'dlm') updateDlm();
  else if (curStep === 'spline') updateSpline();
  else if (curStep === 'run') renderRunReady();
}

const refetchSym = debounce(() => { if (curStep === 'aero') ensurePreview(); }, 700);
const refetchChecks = debounce(() => { if (curStep === 'dlm' || curStep === 'spline') ensurePreview(); }, 700);
const refetch3d = debounce(() => {
  if (!S.view3d || editor.plate() || S.pvLoading || (curStep !== 'structure' && curStep !== 'aero')) return;
  if (sourceKind(editor.structure()) === 'file' && !S.m.values.structure_file) return;
  ensurePreview({ strict: false });
}, 500);

/** Structure nodes for the 3D view, re-placed by any mirror / rotation / translation edited since the preview
 *  was built (p_new = Q1 Q0^T (p - t0) + t1), so orientation edits show at once; the rebuilt preview follows. */
function previewFor3d() {
  if (editor.plate() || !S.pv || !S.pv.structure || !S.pv.structure.nodes) return null;
  const T1 = orientFromValues(S.m.values), T0 = S.pvT || { mirror: null, rotations: [], translate: [0, 0, 0] };
  const Q1 = orientMatrix(T1), Q0 = orientMatrix(T0);
  const D = Q1.map((r) => Q0.map((q) => r[0] * q[0] + r[1] * q[1] + r[2] * q[2]));
  const t0 = T0.translate, t1 = T1.translate;
  const ident = D.every((r, i) => r.every((x, j) => Math.abs(x - (i === j ? 1 : 0)) < 1e-12)) && t0.every((x, k) => Math.abs(x - t1[k]) < 1e-12);
  if (ident) return S.pv;
  const key = JSON.stringify([D, t0, t1]);
  if (S.shiftSrc !== S.pv || S.shiftKey !== key) {
    S.shiftSrc = S.pv; S.shiftKey = key;
    const move = (p) => { const q = [p[0] - t0[0], p[1] - t0[1], (p[2] || 0) - t0[2]]; return D.map((r, i) => r[0] * q[0] + r[1] * q[1] + r[2] * q[2] + t1[i]); };
    S.shifted = { ...S.pv, structure: { ...S.pv.structure, nodes: S.pv.structure.nodes.map(move) } };
  }
  return S.shifted;
}

/** Everything that depends on the model changing (3D view, move card, checks). */
function onModelEdited() {
  refreshFactsCard();
  updateSketchTools();
  updateViewOverlay();
  if (S.view3d && g3 && !S.hold) g3.refresh();
  const mc = $('#moveCard');
  if (mc && !mc.contains(document.activeElement)) renderMove();
  if (curStep === 'dlm' || curStep === 'spline') {
    S.pvError = null;
    const box = $(curStep === 'dlm' ? '#dlmChecks' : '#splineChecks');
    if (box && !pvFresh(true)) box.classList.add('stale');
    refetchChecks();
  } else if (curStep === 'run') runReadyLater();
  else if (curStep === 'aero') refetchGeom();
  else if (S.view3d && !editor.plate()) refetch3d();
  updateJigBar();
}
/** The "Jig shape drawn ×k" slider of the 3-D bar: only on the Aero geometry step with a jig shape to draw. */
function updateJigBar() {
  const w = $('#g3JigWrap');
  if (w) w.hidden = !(S.stage === 'aero' && S.m.surfaces.some((s) => jigFor(s)));
}

function updateSketchTools() {
  // Sketch tools stay in place but are disabled, with the reason as their tooltip, when the structure is not a drawn plate.
  const readOnly = S.stage === 'structure' && !editor.plate();
  const st = editor.structure();
  const why = !readOnly ? '' : !st ? 'Choose Draw plate first: there is no structure to sketch yet.'
    : sourceKind(st) === 'preset' ? `${STRUCT_TEXT[st] || st} is a built-in example: its geometry is read-only. Choose Draw plate to sketch your own.`
    : st === 'beam' ? 'A beam is set by its length and section properties on the right, not drawn. Choose Draw plate to sketch a plate.'
    : 'An imported structure is read from its file and cannot be sketched. Choose Draw plate to sketch a plate.';
  // Aero geometry step over a read-only planform (preset or generated from the structure): every drawing tool but
  // Select waits for "Convert to editable surfaces" (L12), so a click on the canvas never does something unannounced.
  const aeroLocked = S.stage === 'aero' && aeroReadOnly();
  const whyAero = deckInUse() ? 'The panels come from the aero deck: press "Do not use the deck" on the right to draw your own.'
    : 'The planform shown is read-only (built-in or generated from the structure): press "Convert to editable surfaces" on the right first.';
  const sel = S.stage === 'aero' ? '#toolSeg [data-tool]:not([data-tool="select"]):not([data-tool="drawPlate"])'
    : '#toolSeg [data-tool="drawPlate"], #toolSeg [data-tool="outline"]';
  for (const button of $$('#toolSeg [data-tool]')) if (button.dataset.title0 && !button.matches(sel)) {
    button.disabled = false; button.title = button.dataset.title0; button.classList.remove('locked');
  }
  for (const button of $$(sel)) {
    if (!button.dataset.title0) button.dataset.title0 = button.title;
    const lock = S.stage === 'aero' ? aeroLocked : readOnly;
    button.hidden = false;
    button.disabled = lock;
    button.title = lock ? (S.stage === 'aero' ? whyAero + (button.dataset.tool === 'station' ? ' A load station can be added without that: + Station in the outline.' : '') : why) : button.dataset.title0;
    button.classList.toggle('locked', lock);
  }
  const ts = $('#toolSeg');
  if (ts) ts.classList.toggle('locked-all', aeroLocked);
}
/** Aero geometry step: no editable surfaces, the planform drawn is the preset's own or generated from the structure. */
function aeroReadOnly() {
  const st = editor.structure();
  return !S.m.surfaces.length && ((st && sourceKind(st) === 'preset') || !!autoPlanform());
}

function selChanged() {
  renderMove();
  if (S.view3d && g3) g3.refresh();
}

// ---------------------------------------------------------------- 3D geometry view
/** The closed 3-D bodies (fuselage, stores) of the model, from bodyN keys or the aero deck; null without any. Before
 *  (or without) a built preview the bodyN rows themselves are drawn. */
function builtBodies() {
  const p = previewFor3d();
  return (p && p.aero && p.aero.bodies) || rowBodies() || null;
}
/** The (x, r) rows of a round section table written in the config (body_sectionsN profile / circle, ...), x measured
 *  from the nose; null for the other kinds and for a table in a file (those are drawn once the preview is built). */
function roundSections(value, length) {
  const [kind, ...rest] = String(value).trim().split(/[\s,]+/);
  const n = rest.map(Number);
  if (!['profile', 'circle'].includes(kind.toLowerCase()) || n.length < 4 || n.length % 2 || n.some((x) => !Number.isFinite(x))) return null;
  let rows = Array.from({ length: n.length / 2 }, (_, i) => [n[2 * i], n[2 * i + 1]]);
  if (rows.some(([x, r], i) => r < 0 || (i && x <= rows[i - 1][0]))) return null;
  if (kind.toLowerCase() === 'profile' && length > 0) {            // the profile runs from the nose to the body length
    const rAt = (x) => {
      const i = rows.findIndex((q) => q[0] >= x);
      if (i <= 0) return i < 0 ? rows.at(-1)[1] : rows[0][1];
      const [a, b] = [rows[i - 1], rows[i]];
      return a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]);
    };
    rows = [[0, rAt(0)], ...rows.filter(([x]) => x > 0 && x < length), [length, rAt(length)]];
  }
  return rows;
}
/** Panels of the bodyN rows with the shapes of flaap.aero.zona6.body_of_revolution, or of a round section table. A
 *  body with another section table is named only: its shape is known once the preview is built. */
function rowBodies() {
  const v = S.m.values, keys = bodyKeys();
  if (!keys.length) return null;
  const half = effSym() !== 'none';
  const key = JSON.stringify([half, keys.map((k) => [v[k], !!v[k.replace('body', 'body_sections')]])]);
  if (S.rowBodies?.key === key) return S.rowBodies.of;
  const of = { names: [], corners: [], body_id: [] };
  const NX = 24, NT = 12;
  const radius = {
    ellipsoid: (t) => Math.sqrt(Math.max(0, 1 - (2 * t - 1) ** 2)),
    ogive: (t) => (t < 0.25 ? Math.sqrt(Math.max(0, 1 - ((0.25 - t) / 0.25) ** 2)) : t > 0.85 ? 1 - 0.5 * ((t - 0.85) / 0.15) ** 2 : 1),
    cylinder: () => 1,
  };
  for (const k of keys) {
    const b = parseBody(v[k]);
    const sec = v[k.replace('body', 'body_sections')];
    const rows = sec ? roundSections(sec, b.length) : null;
    if (b.bad || (!rows && (!(b.length > 0) || !(b.radius > 0)))) continue;
    const id = of.names.push(b.name || k) - 1;
    if (sec ? !rows : !radius[b.shape]) continue;
    const stations = rows || Array.from({ length: NX + 1 }, (_, i) => {
      const t = 0.5 * (1 - Math.cos(Math.PI * i / NX));
      return [b.length * t, b.radius * radius[b.shape](t)];
    });
    const onPlane = half && Math.abs(b.y) < 1e-9;                  // a body on the symmetry plane: its y >= 0 half
    const [a0, a1] = onPlane ? [-Math.PI / 2, Math.PI / 2] : [0, 2 * Math.PI];
    const at = (i, j) => {
      const [x, r] = stations[i], a = a0 + (a1 - a0) * j / NT;
      return [b.x_nose + x, b.y + r * Math.cos(a), b.z + r * Math.sin(a)];
    };
    for (let i = 0; i < stations.length - 1; i++) for (let j = 0; j < NT; j++) { of.corners.push([at(i, j), at(i, j + 1), at(i + 1, j + 1), at(i + 1, j)]); of.body_id.push(id); }
  }
  S.rowBodies = { key, of: of.names.length ? of : null };
  return S.rowBodies.of;
}
/** The aero model is the deck's own (aero_deck of a Nastran structure): nothing can be drawn beside it. */
const deckInUse = () => !!S.m.values.aero_deck && String(S.m.values.structure || '').toLowerCase() === 'nastran';
function g3Host() {
  return {
    model: () => S.m,
    stage: () => S.stage,
    editor,
    sel: () => S.sel,
    select: (sel) => select(sel),
    changed: (kind) => liveChange(kind),
    begin: () => { S.hold = true; },
    commit: (moved) => {
      S.hold = false;
      if (moved) { remember($('#cfgText').value); renderProps(); }
    },
    snap: (v) => {
      if (!editor.snap) return v;
      const st = editor.snapStep === 'auto' ? (g3 ? g3.autoStep() : 0.01) : Number(editor.snapStep) || 0;
      return st > 0 ? Math.round(v / st) * st : v;
    },
    preview: () => previewFor3d(),
    symmetry: () => effSym(),
    bodies: () => builtBodies(),
    jig: (s) => jigFor(s),
    jigNote: () => (jigIgnoredBy() ? 'not read by this job' : ''),
  };
}

function applyG3Options() {
  if (!g3) return;
  g3.setOptions({ boxes: $('#optBoxes').checked, mirror: $('#optMirror').checked, grid: $('#g3Grid').checked, jig: jigScale() });
}

function applyViewModeUi() {
  for (const b of $$('#viewMode button')) {
    const active = (b.dataset.view === '3d') === S.view3d;
    b.classList.toggle('active', active);
    b.setAttribute('aria-pressed', String(active));
  }
  $('#editorWrap').classList.toggle('mode3d', S.view3d);
  $('#g3d').hidden = !S.view3d;
  $('#g3Bar').hidden = !S.view3d;
  $('#statusHelp').textContent = S.view3d ? STATUS_3D : STATUS_2D;
}

function showG3() {
  if (!g3) { g3 = new Geom3D($('#g3d'), g3Host()); applyG3Options(); }
  g3.refresh();
  if (cameraStage !== S.stage) {
    const v = g3.view;
    if (cameraStage) cameras3d.set(cameraStage, {
      target: [...v.target], radius: v.radius, zoom: v.zoom, yaw: v.yaw, pitch: v.pitch,
      preset: $('#g3Views .active')?.dataset.v,
    });
    cameraStage = S.stage;
    const saved = cameras3d.get(cameraStage);
    const preset = saved?.preset || 'iso';
    for (const b of $$('#g3Views button')) b.classList.toggle('active', b.dataset.v === preset);
    if (saved) {
      const { target, radius, zoom, yaw, pitch } = saved;
      Object.assign(v, { target: [...target], radius, zoom, yaw, pitch });
      g3.render();
    } else { g3.setView(preset); g3.fit(); }
  }
  if (!editor.plate()) refetch3d();
}

function setViewMode(on) {
  S.view3d = S.stepViews[S.stage] = !!on;
  if (S.view3d) editor.setTool('select');
  applyViewModeUi();
  if ($('#ws-geom').hidden) return;
  if (S.view3d) showG3();
  else requestAnimationFrame(() => { editor.render(); });
}

// ---------------------------------------------------------------- move and translate
const MV = { d: [0, 0, 0], step: 0.01, st: true, sf: true, sta: true };

function dxyz(arr) {
  const ins = [0, 1, 2].map((k) => {
    const i = el('input', { type: 'number', step: 'any', value: String(arr[k]) });
    i.addEventListener('input', () => { const v = Number(i.value); if (i.value.trim() !== '' && Number.isFinite(v)) arr[k] = v; });
    return i;
  });
  return el('div', {}, el('div.axl', {}, ['dx', 'dy', 'dz'].map((a) => el('span', { text: a }))), el('div.vec3', {}, ins));
}

function nudgeRow(apply) {
  const step = numInput(MV.step, (v) => { MV.step = v; }, { min: 0 });
  const btn = (label, k, sgn) => el('button.btn.small', { type: 'button', title: `Move ${label} by the step`, onclick: () => { const d = [0, 0, 0]; d[k] = sgn * MV.step; apply(d); } }, label);
  return el('div.nudge', {}, el('span.dim.small', { text: 'Nudge' }), step, el('span.dim.small', { text: 'm' }),
    btn('x−', 0, -1), btn('x+', 0, 1), btn('y−', 1, -1), btn('y+', 1, 1), btn('z−', 2, -1), btn('z+', 2, 1));
}

function shiftForm(d, apply, label = 'Apply shift') {
  return [dxyz(d),
    el('div.row.gap', {}, el('button.btn.small.primary', { type: 'button', onclick: () => { const v = [...d]; d.fill(0); apply(v); } }, label)),
    nudgeRow(apply)];
}

/** After a direct edit of surface / plate / station values from the move card. */
function commitMove(kind) {
  if (kind === 'surface' && S.linkPlate && S.sel && S.sel.i === 0) setPlate(S.m, S.m.surfaces[0]);
  if (kind === 'plate' && S.linkPlate && S.m.surfaces[0]) Object.assign(S.m.surfaces[0], pick(getPlate(S.m)));
  modelChanged({ props: true, form: false });
}

function selInfo() {
  const sel = S.sel;
  if (!sel) return null;
  if (sel.kind === 'surface' && S.m.surfaces[sel.i]) { const s = S.m.surfaces[sel.i]; return { kind: 'surface', label: `Selected: surface ${sel.i + 1} (${s.name})`, z: [s.rle[2], s.tle[2]] }; }
  if (sel.kind === 'plate' && editor.plate()) { const pf = getPlate(S.m); return { kind: 'plate', label: 'Selected: plate structure', z: [pf.rle[2], pf.tle[2]] }; }
  if (sel.kind === 'station' && S.m.stations[sel.i]) return { kind: 'station', label: `Selected: station ${S.m.stations[sel.i].name}`, z: null };
  return null;
}

function shiftPlate(d) {
  const pf = getPlate(S.m);
  const before = { rle: [...pf.rle], tle: [...pf.tle] };
  pf.rle = addv(pf.rle, d); pf.tle = addv(pf.tle, d);
  setPlate(S.m, pf);
  followPlateClamp(S.m.values, before, pf);
}

function shiftSel(d) {
  const sel = S.sel;
  if (!sel || !d.some(Boolean)) return;
  if (sel.kind === 'surface' && S.m.surfaces[sel.i]) { const s = S.m.surfaces[sel.i]; s.rle = addv(s.rle, d); s.tle = addv(s.tle, d); commitMove('surface'); }
  else if (sel.kind === 'plate' && editor.plate()) { shiftPlate(d); commitMove('plate'); }
  else if (sel.kind === 'station' && S.m.stations[sel.i]) { const s = S.m.stations[sel.i]; s.p = addv(s.p, d); commitMove('station'); }
  renderMove();
}

/** Rigid shift of the structure: plate keys, or struct_translate for an imported / meshed structure. */
function shiftStructure(d) {
  if (editor.plate()) shiftPlate(d);
  else {
    const T = orientFromValues(S.m.values);
    T.translate = addv(T.translate, d);
    orientToValues(T, S.m.values);
  }
}

function shiftAll(d) {
  if (!d.some(Boolean)) return;
  if (S.stage === 'structure' || MV.st) shiftStructure(d);
  if (S.stage === 'aero') {
    if (MV.sf) for (const s of S.m.surfaces) { s.rle = addv(s.rle, d); s.tle = addv(s.tle, d); }
    if (MV.sta) for (const s of S.m.stations) s.p = addv(s.p, d);
    if (S.linkPlate && editor.plate() && S.m.surfaces[0]) Object.assign(S.m.surfaces[0], pick(getPlate(S.m)));
  }
  modelChanged({ props: true, form: false });
  renderOrientCard();
  renderMove();
}

function zForm(info) {
  const set = (which, z) => {
    if (info.kind === 'surface') { const s = S.m.surfaces[S.sel.i]; (which ? s.tle : s.rle)[2] = R6(z); commitMove('surface'); }
    else if (info.kind === 'plate') { const pf = getPlate(S.m); (which ? pf.tle : pf.rle)[2] = R6(z); setPlate(S.m, pf); commitMove('plate'); }
    renderMove();
  };
  const flat = () => { if (info.kind === 'surface') { const s = S.m.surfaces[S.sel.i]; s.tle[2] = s.rle[2]; commitMove('surface'); } else { const pf = getPlate(S.m); pf.tle[2] = pf.rle[2]; setPlate(S.m, pf); commitMove('plate'); } renderMove(); };
  const dih = Math.abs(info.z[1] - info.z[0]) > 1e-12;
  return el('div', {},
    row('Root height z', el('div.unit-field', {}, numInput(info.z[0], (v) => set(0, v)), el('span.unit', { text: 'm' }))),
    row('Tip height z', el('div.unit-field', {}, numInput(info.z[1], (v) => set(1, v)), el('span.unit', { text: 'm' }))),
    el('div.row.gap', {}, el('button.btn.small', { type: 'button', disabled: !dih, title: 'Set the tip height equal to the root height (no dihedral)', onclick: flat }, 'Level tip with root'),
      el('span.dim.small', { text: dih ? 'has dihedral' : 'flat' })));
}

function renderMove() {
  const box = $('#moveCard');
  if (!box) return;
  clear(box);
  box.className = 'movecard';
  const group = (title, ...kids) => el('div.grp', {}, el('b', { text: title }), ...kids);
  if (S.stage === 'structure') {
    $('#moveTitle').textContent = 'Move structure';
    const plate = !!editor.plate();
    if (!plate) {
      box.append(el('div.dim.small', { text: 'Move, rotate and mirror the imported structure in "Orientation in the aero frame" above (step 3).' }));
      return;
    }
    box.append(group('Shift the plate',
      ...shiftForm([0, 0, 0], (d) => { shiftStructure(d); modelChanged({ props: true, form: false }); renderOrientCard(); renderMove(); }),
      el('div.dim.small', { text: 'Changes the plate corner coordinates (x downstream, y right, z up).' })));
    const info = selInfo();
    if (plate && info && info.kind === 'plate') box.append(group('Height of the plate', zForm(info)));
    return;
  }
  $('#moveTitle').textContent = 'Move and translate';
  const info = selInfo();
  if (info) {
    box.append(group(info.label, ...shiftForm([0, 0, 0], shiftSel, 'Apply shift')));
    if (info.z) box.append(group('Height (z) of the selection', zForm(info)));
  } else box.append(el('div.dim.small', { text: 'Select a surface, the plate or a station to shift it or set its height.' }));
  const targets = el('div.targets', {},
    ...[['st', 'Structure'], ['sf', 'Aero surfaces'], ['sta', 'Stations']].map(([k, lbl]) => {
      const c = el('input', { type: 'checkbox', checked: MV[k] });
      c.addEventListener('change', () => { MV[k] = c.checked; });
      return el('label.chk', {}, c, lbl);
    }));
  box.append(group('Move everything', targets, ...shiftForm(MV.d, shiftAll, 'Move all'),
    el('div.dim.small', { text: 'Keeps the structure and the aero model aligned when you shift the whole airplane.' })));
}

// ---------------------------------------------------------------- DLM page
function renderPanelsTable() {
  const box = $('#dlmPanels');
  if (!box) return;
  clear(box);
  const sec = box.closest('section');
  // no drawn surfaces (a preset or plate planform: the global chordwise / spanwise keys above set the panels): no section
  if (sec) sec.hidden = !S.m.surfaces.length;
  if (!S.m.surfaces.length) return;
  const body = el('tbody');
  S.m.surfaces.forEach((s, i) => {
    const boxes = el('td.num', { text: String(pfDerived(s).boxes) });
    const upd = () => { liveChange('surface'); boxes.textContent = String(pfDerived(s).boxes); };
    body.append(el('tr', {},
      el('td', {}, el('span.sw', { style: { background: SURF_COLORS[i % SURF_COLORS.length], display: 'inline-block', width: '10px', height: '10px', marginRight: '6px', borderRadius: '2px' } }), s.name),
      el('td', {}, numInput(s.nchord, (v) => { s.nchord = v; upd(); }, { int: true, step: 1, min: 1 })),
      el('td', {}, numInput(s.nspan, (v) => { s.nspan = v; upd(); }, { int: true, step: 1, min: 1 })),
      boxes));
  });
  const scale = (f) => {
    for (const s of S.m.surfaces) { s.nchord = Math.max(1, Math.round(s.nchord * f)); s.nspan = Math.max(1, Math.round(s.nspan * f)); }
    modelChanged({ props: true, form: false });
    renderPanelsTable();
  };
  box.append(el('table.pnl', {}, el('thead', {}, el('tr', {}, ['surface', 'chord', 'span', 'panels'].map((h) => el('th', { text: h })))), body),
    el('div.row.gap', { style: { marginTop: '6px' } },
      el('button.btn.small', { type: 'button', title: 'Double the panel counts of every surface', onclick: () => scale(2) }, 'Refine all ×2'),
      el('button.btn.small', { type: 'button', title: 'Halve the panel counts of every surface', onclick: () => scale(0.5) }, 'Coarsen all ÷2')));
}

const segValue = (sel, attr) => { const b = $(`${sel} button.active`); return b ? b.dataset[attr] : undefined; };
const dlmOpts = () => ({ color: $('#dlmColor').value, zs: Number($('#dlmZ').value) || 1, colloc: $('#dlmColloc').checked, mirror: $('#dlmMirror').checked });
const spOpts = () => ({ mode: Number($('#spMode').value), amp: Number($('#spAmp').value) || 1, show: segValue('#spShow', 's') || 'both', links: $('#spLinks').checked });

function notNeeded(box, step) {
  renderChecks(box, [{ level: 'info', title: 'Not needed for this job', detail: `The ${currentTask().task?.title || 'chosen'} job (${jobLabel('–')}) does not use the ${step}. Pick another job on the Job tab to use it.` }]);
}

/** Panels / interpolation cannot be previewed without a structure (or its file): say so, with a way there, instead of a failed preview. */
function structureBlock() {
  const go = () => hooks.goStep?.('structure');
  if (structurePending()) return { title: 'Choose a structure first',
    text: 'The panels and the interpolation are built on the structure. Pick it on the Structure step: import an FE file, draw a plate, or use a built-in example.',
    label: 'Go to Structure', go };
  const st = editor.structure();
  if (sourceKind(st) === 'file' && !String(S.m.values.structure_file || '').trim() && !structureFree()) return {
    title: 'Add the structure file first', text: `The ${STRUCT_TEXT[st] || st} file is not chosen yet.`, label: 'Go to Structure', go };
  return null;
}
/** Panels / interpolation pages: structureBlock, or (rigid aero, no structure, no wing drawn yet) a plain "draw a
 *  wing first" instead of the builder's error with its key list ("aero needs a planform: draw it with surface 1 (name, x_le, ..."). */
function previewBlock() {
  const b = structureBlock();
  if (b) return b;
  const heat = effMode() === 'heating';
  if (structureFree() && !editor.structure() && !S.m.surfaces.length && !(editor.aeroSurfaces() || []).length && !(heat && bodyKeys().length)) return {
    title: heat ? 'Draw a wing or add a body first' : 'Draw a wing first', text: heat ? 'The heat flux is computed on lifting surfaces and bodies. Draw a surface on the Aero geometry step, or press + Body here on the left.' : 'This job has no structure, so the panels come from the lifting surfaces. Draw one on the Aero geometry step.',
    label: 'Go to Aero geometry', go: () => hooks.goStep?.('aero') };
  return null;
}

/** The name of a case whose aero mesh is built in (the builder ignores nchord / nspan), or ''. */
function fixedMesh() {
  const st = editor.structure();
  if (st === 'demo_aircraft') return 'the demo aircraft';
  if (st === 'legacy' && !S.m.surfaces.length) return 'the legacy deck';
  // aero_deck: the boxes are the deck's CAERO cards (their NSPAN / NCHORD), not nchord / nspan
  if (st === 'nastran' && String(S.m.values.aero_deck || '').trim()) return 'the aero deck (its CAERO cards)';
  return '';
}

/** One-click fixes offered by the panel / interpolation checks (verify.js: fix {key, value}, {plan: [{name, nchord,
 *  nspan, nc, ns}]} = counts that pass both panel-size checks, or {panels: 'chord' | 'span'}). */
function applyCheckFix(fix) {
  if (!fix) return;
  const v = S.m.values;
  if (fix.key) {
    v[fix.key] = fix.value;
    toast(`${keyLabel(fix.key)} set to ${fix.value}`);
  } else if (fix.plan) {
    const rows = fix.plan;
    const byName = new Map(rows.map((r) => [r.name, r]));
    if (S.m.surfaces.length && S.m.surfaces.every((s) => byName.has(s.name))) {
      for (const s of S.m.surfaces) { const r = byName.get(s.name); s.nchord = r.nc; s.nspan = r.ns; }
    } else {
      // global counts: nchord applies to every surface; nspan is split over the bays of a built wing, so scale it
      const nc = Math.max(...rows.map((r) => r.nc));
      const f = Math.max(...rows.map((r) => r.ns / Math.max(r.nspan, 1)));
      const cur = Number(v.nspan ?? editor.aeroSurfaces()[0]?.nspan ?? (editor.defaults || {}).nspan);
      const base = Number.isFinite(cur) && cur > 0 ? cur
        : rows.every((r) => /^wing\d*$/i.test(r.name)) ? rows.reduce((t, r) => t + r.nspan, 0) : Math.max(...rows.map((r) => r.nspan));
      v.nchord = String(nc);
      v.nspan = String(Math.max(1, Math.ceil(base * f - 1e-9)));
    }
    toast(`Panel counts set: ${fix.label.replace(/^Use /, '')}`);
  } else if (fix.panels) {
    const key = fix.panels === 'chord' ? 'nchord' : 'nspan';
    if (S.m.surfaces.length) for (const s of S.m.surfaces) s[key] = Math.max(1, Math.round((Number(s[key]) || 1) * 2));
    else v[key] = String(Math.max(1, Math.round((Number(v[key] ?? editor.aeroSurfaces()[0]?.[key] ?? (editor.defaults || {})[key]) || (key === 'nchord' ? 8 : 12)) * 2)));
    toast(`${fix.panels === 'chord' ? 'Chordwise' : 'Spanwise'} panel counts doubled`);
  }
  modelChanged({ form: true, props: true });
  if (curStep === 'dlm') renderPanelsTable();
}
const checkActions = () => ({ onFix: applyCheckFix, onGo: (step, open) => {
  hooks.goStep?.(step);
  if (!open) return;
  const box = document.getElementById(open);            // an editor of that step: opened and shown
  for (let d = box?.closest('details'); d; d = d.parentElement?.closest('details')) d.open = true;
  box?.scrollIntoView({ block: 'center' });
  box?.classList.add('flash'); setTimeout(() => box?.classList.remove('flash'), 1200);
} });

/** A result warning's action (results tab, openCaseFile focus {key, value, surface}): set the proposed value and show
 *  its field outlined until it is edited; surface (a name) sets the panel count of that drawn surface when the case draws it. */
function focusFix(f) {
  // Q21 (part R): an action that switches the method first ({method: [model, mode]}, e.g. UVLM -> DLM PK flutter)
  if (Array.isArray(f.method)) {
    const before = S.m.values.title;
    chooseMethod(f.method[0], f.method[1]);
    // the switch is Studio's action, so a title that named the old method follows the new one (and says so)
    const want = autoTitle();
    if (before && want && want !== before) {
      S.m.values.title = S.titleAuto = want; S.titleTask = taskKey();
      modelChanged({ props: false, tree: false, validate: false });
      toast(`Case title now “${want}” (was “${before}”).`);
    }
  }
  // several values at once ({set: {key: value}}), e.g. the settings fitted to a vibration test
  if (f.set) {
    Object.assign(S.m.values, f.set);
    modelChanged({ form: true, props: true });
    const ks = Object.keys(f.set);
    toast(ks.length === 1 ? `${keyLabel(ks[0])} set` : `Set: ${ks.map((k) => `${keyLabel(k)} ${f.set[k]}`).join(', ')}`);
  }
  const si = f.surface !== undefined ? S.m.surfaces.findIndex((s) => s.name === f.surface) : -1;
  if (si >= 0 && f.value !== undefined) {
    S.m.surfaces[si][f.key] = Number(f.value);
    modelChanged({ props: true });
    toast(`${keyLabel(f.key)} of ${f.surface} set to ${f.value}`);
  } else if (f.value !== undefined) applyCheckFix({ key: f.key, value: String(f.value) });
  const mark = (e) => { if (e) { e.classList.add('rfix-hl'); e.addEventListener('input', () => e.classList.remove('rfix-hl'), { once: true }); } };
  if (si >= 0) {
    hooks.goStep?.('dlm');
    setTimeout(() => {
      const tr = $$('#dlmPanels tbody tr').find((r) => r.firstElementChild?.textContent === f.surface);
      if (tr) { tr.scrollIntoView({ block: 'center' }); mark(tr); tr.querySelector('input')?.focus(); }
    }, 150);
  } else if (goField(f.key)) setTimeout(() => { const r = fieldRow(f.key); mark(r && (r.row || r.ctrl)); }, 240);   // after goField has opened the plate card (140 ms)
}

/** After another case is opened (S.pv is null until its model is built) the view must not go on showing the
 *  previous aircraft; while a value of the same case is edited S.pv is still there and the drawing stays. */
function dropOldCase(view, status) {
  if (S.pv || !view?.pv) return;
  view.pv = null; view.draw();
  $(status).textContent = '';
}

function updateDlm() {
  if (curStep !== 'dlm') return;
  dropOldCase(dlmView, '#dlmStatus');
  const box = $('#dlmChecks');
  box.classList.remove('stale');
  const hd = $('#dlmHeading');
  if (hd) hd.replaceChildren('Aero panel model ', el('span.chip.method', { title: 'aerodynamic method of this case (aero_method, resolved for the Mach number)', text: panelMethod()[1] }));
  const foot = $('#dlmFootHint');
  if (foot) foot.textContent = fixedMesh() ? `The panels of ${fixedMesh()} are built in: what can change here is the method and the reduced-frequency range.`
    : 'If panels look wrong, go back to Aero geometry (positions, z levels) or change the panel counts here.';
  if (skippedSteps().has('dlm')) { notNeeded(box, panelStepName()[0]); return; }
  if (!dlmView) dlmView = new DlmView($('#dlmView'), $('#dlmLegend'));
  const blocked = previewBlock();
  if (blocked) { renderChecks(box, [], { blocked }); if (dlmView.pv) { dlmView.pv = null; dlmView.draw(); } $('#dlmStatus').textContent = ''; return; }
  if (S.pvLoading) { renderChecks(box, [], { loading: true }); return; }
  if (pvFresh(true)) {
    renderChecks(box, dlmChecks(S.pv, S.m.values, editor.defaults || {}, S.runCrit, { fixedMesh: fixedMesh() }), checkActions());
    Object.assign(dlmView.opts, dlmOpts());
    if (dlmView.pv !== S.pv) dlmView.setData(S.pv); else dlmView.draw();
    const a = S.pv.aero;
    $('#dlmStatus').textContent = a ? (a.n ? `${a.n} panels · ${a.surface_names.join(', ')}` : a.bodies ? a.bodies.names.join(', ') : '') : '';
  } else if (pvErrNow()) renderChecks(box, [], { error: pvErrText(S.pvError), retry: () => ensurePreview({ force: true }), goField: S.pvErrField && stepOfKey(S.pvErrField) ? () => goField(S.pvErrField) : null });
  else { renderChecks(box, [], { loading: true }); ensurePreview(); }
}

// ---------------------------------------------------------------- interpolation page
function fillSpModes(pv) {
  const sel = $('#spMode'), old = sel.value;
  const names = (pv && pv.spline && pv.spline.mode_names) || [];
  clear(sel);
  sel.append(el('option', { value: '-1', text: 'undeformed' }));
  const fq = (pv && pv.structure && pv.structure.freq_hz) || [];
  // one numbering with the checks and the legend (mode 1..N in model order); a descriptive name (plunge, pitch) is
  // added, a generic one ('mode1' of the elastic modes after the rigid ones) is not, as it would be a second count
  names.forEach((n, i) => {
    const nm = String(n ?? '').trim(), named = nm && !/^mode[\s_]*\d+$/i.test(nm) ? ` ${nm}` : '';
    sel.append(el('option', { value: String(i), title: nm && !named ? `named ${nm} in the model` : '',
      text: `mode ${i + 1}${named}${fq[i] != null ? ` · ${Number(fq[i]).toPrecision(4)} Hz` : ''}` }));
  });
  sel.value = [...sel.options].some((o) => o.value === old) ? old : '-1';
  syncSpAmp();
}

// the amplitude scales a mode shape: no meaning while the undeformed model is shown
function syncSpAmp() {
  const amp = $('#spAmp'), off = Number($('#spMode').value) < 0;
  amp.disabled = off;
  amp.title = off ? 'Pick a mode under Show to scale its shape' : '';
}

function updateSpline() {
  if (curStep !== 'spline') return;
  dropOldCase(spView, '#spStatus');
  const box = $('#splineChecks');
  box.classList.remove('stale');
  if (skippedSteps().has('spline')) { notNeeded(box, 'structure to aero interpolation'); return; }
  if (!spView) spView = new SplineView($('#spView'), $('#spLegend'));
  const blocked = structureBlock();
  if (blocked) { renderChecks(box, [], { blocked }); if (spView.pv) { spView.pv = null; spView.draw(); } $('#spStatus').textContent = ''; return; }
  if (S.pvLoading) { renderChecks(box, [], { loading: true }); return; }
  if (pvFresh(true)) {
    renderChecks(box, splineChecks(S.pv, splineCtx()), checkActions());
    fillSpModes(S.pv);
    Object.assign(spView.opts, spOpts());
    if (spView.pv !== S.pv) spView.setData(S.pv); else spView.draw();
    $('#spStatus').textContent = S.pv.structure ? `${S.pv.structure.n_nodes} nodes${S.pv.aero ? ` · ${S.pv.aero.n} panels` : ''}` : '';
  } else if (pvErrNow()) renderChecks(box, [], { error: pvErrText(S.pvError), retry: () => ensurePreview({ force: true }), goField: S.pvErrField && stepOfKey(S.pvErrField) ? () => goField(S.pvErrField) : null });
  else { renderChecks(box, [], { loading: true }); ensurePreview(); }
}

// ---------------------------------------------------------------- run page: readiness checklist
const runReadyLater = debounce(() => { if (curStep === 'run') renderRunReady(); }, 500);

/** The N-th item a message names ("twist1" = surface 1): its name in the case, for msgWords. */
const itemName = (base, n) => {
  const list = base === 'control' ? S.m.controls : base === 'station' ? S.m.stations
    : /^(surface|incidence|twist|twist_axis|airfoil)$/.test(base) ? S.m.surfaces : null;
  return list && list[n - 1] ? list[n - 1].name || null : null;
};
/** A checker / solver message in field words (keys -> labels, no exception class, single backslashes). */
const words = (t) => msgWords(jigWords(pipeWords(fmtWords(dotDots(String(t ?? '').replace(/\b[A-Z]\w*(?:Error|Exception)\s*:\s*/g, '').replace(/\\\\/g, '\\'))))), itemName);
/** "...\configs\modal\ex4\..\..\..\examples\x.out" -> "...\examples\x.out": the path as the user would look for it */
const dotDots = (t) => { let p; do { p = t; t = t.replace(/(?!\.\.[\\/])[^\\/:\s"“”()]+[\\/]\.\.[\\/]/, ''); } while (t !== p); return t; };
/** "nastran_pch: the punch file ..." (the units checks open with the format code): the format as the File format
 *  picker names it (P58) */
const fmtWords = (t) => t.replace(/^([a-z][a-z0-9_]*):\s+/, (m, k) => (STRUCT_TEXT[k] ? `${STRUCT_TEXT[k].replace(/\s*\([^)]*\)$/, '')}: ` : m))
  .replace(/\bstructure ([a-z][a-z0-9_]*) (needs|reads|requires)\b/g, (m, k, v) => (STRUCT_TEXT[k] ? `The ${STRUCT_TEXT[k].replace(/\s*\([^)]*\)$/, '')} format ${v}` : m));
/** "gust_direction 'side': vertical | lateral | three components gx, gy, gz" (a solver message listing the accepted
 *  forms with bars): "... 'side' is not accepted. Use vertical, lateral or three components gx, gy, gz." (P52) */
function pipeWords(t) {
  const m = /^(.*?) '([^']*)': ([^|]+(?: \| [^|]+)+)$/.exec(t);
  if (!m) return t;
  const alts = m[3].split(' | ').map((s) => s.trim());
  return `${m[1]} “${m[2]}” is not accepted. Use ${alts.slice(0, -1).join(', ')} or ${alts[alts.length - 1]}.`;
}
/** CFG-JIG-006 names the job as config values ("model flutter mode pk", "used by: aero; uvlm (steady / gust)"):
 *  the job and its users as the Job page names them (P6). */
function jigWords(t) {
  if (!/does not read the jig shape/.test(t)) return t;
  const users = jigIgnoredBy();
  return t.replace(/\bmodel [a-z_]+(?: mode [a-z_]+)? does not read/, 'This analysis does not read')
    .replace(/The jig shape is used by: .*$/, users ? `The jig shape is used by: ${users}.` : '');
}
/** A preview error in words; "config has errors: ..." becomes the error itself. */
function pvErrText(e) {
  // "Label: key: ..." from the server reads "Label: “Label”: ..." once the key is said in words: say the label once
  return words(String(e || '').replace(/^config has errors:\s*/i, ''))
    .replace(/^([^:“”]{2,80}): “\1”:\s*/, '$1: ');
}
/** The config key a diagnostic is about: its field, else the first key its message names that has a control. */
function diagKey(g) {
  if (g.field && stepOfKey(g.field)) return g.field;
  for (const m of String(g.message || '').matchAll(/[a-z][a-z0-9]*(?:_[a-z0-9]+)+|\b(?:surface|control|station|incidence|twist|airfoil)\d+\b/g)) {
    if (stepOfKey(m[0])) return m[0];
  }
  return null;
}

/** The one readiness answer of the case (P45 / P5 / A105 / P57): the rows of the Run checklist, the blockers (= its
 *  error rows, each with where to change it) and the verdict. The Run gate, both verdict boxes, the Diagnostics header
 *  and run() read it. A cause is one row: panels / interpolation that cannot be built while an input above is missing
 *  or rejected wait for it ("after ..."), and diagnostics that name a cause (caused_by) are not listed beside it.
 *  Works on every step; only the Run step starts the preview. */
function readiness() {
  const v = S.m.values, skip = skippedSteps();
  const model = String(v.model || '').toLowerCase();
  const aero = editor.aeroSurfaces();
  let nb = 0; for (const s of aero) nb += pfDerived(s).boxes;
  const d = S.lastDiag;
  const rows = [];
  // row: {id, name, text, level err|warn|wait|idle|ok, go, goLabel, todo (blocker words), title, acts, judge, where, check}
  const add = (r) => rows.push(r);
  const toStep = (id) => () => hooks.goStep?.(id);
  const stepGo = (id) => `Go to ${STEP_NAME(id)}`;
  const toCheck = (step, title) => () => {
    hooks.goStep?.(step);
    setTimeout(() => {
      const c = [...$$(`#ws-${step} .vcheck`)].find((x) => x.dataset.check === title);
      if (!c) return;
      for (let p = c.closest('details'); p; p = p.parentElement?.closest('details')) p.open = true;
      c.scrollIntoView({ block: 'center' });
      c.classList.add('flash');
      setTimeout(() => c.classList.remove('flash'), 1200);
    }, 120);
  };
  const cap = (t) => String(t).replace(/^./, (c) => c.toUpperCase());
  // edits typed in Config text and not applied: the case that would run is not the one shown
  const ta = $('#cfgText');
  if (S.textEdit && ta && ta.value !== S.textEdit.before) {
    add({ id: 'text', name: 'Config text', level: 'err', text: 'Edited and not applied yet', todo: 'apply or revert the edits in Config text',
      go: () => showPane('config'), goLabel: 'Show Config text', acts: [['Show Config text', () => showPane('config')]] });
  }
  const st = editor.structure();
  const missing = skip.has('structure') ? [] : missingInputs();
  if (!skip.has('structure')) {
    const sb = missing.filter((b) => b.step === 'structure' && !b.rows);
    const go = toStep('structure');
    add({ id: 'structure', name: 'Structure', level: sb.length ? 'err' : 'ok', go, goLabel: stepGo('structure'),
      todo: sb.map((b) => b.text.replace(/\s*\(.*\)\s*$/, '')).join('; '),
      text: sb.length ? cap(sb.map((b) => b.text).join('; '))
        : structureUnused() && !namedStructure() ? `not used by this job (${geometryGives()})`
        : !st || st === 'none' ? noStructureText() : structureUnused() ? `not used by this job (${STRUCT_TEXT[st] || st} is set; ${geometryGives()})`
        : `${STRUCT_TEXT[st] || st}${plantRoute() ? '' : ` · ${orientSummary(v)}`}` });
  }
  // a control surface the loop needs (ASE): its own row on Aero geometry, not under Structure
  for (const b of missing.filter((x) => x.step === 'aero' && !x.rows)) {
    // the deck is still being read: the run waits for it (a "checking" row, not a blocker that asks for a control)
    add({ id: 'controls', name: 'Control surface', level: b.wait ? 'wait' : 'err', text: cap(b.text), todo: b.text.replace(/\s*\(.*\)\s*$/, ''),
      go: toStep('aero'), goLabel: stepGo('aero') });
  }
  // a row family the job cannot run without (freeplay: the nonlinear element): its own row, leading to its editor
  for (const b of missing.filter((x) => x.rows)) add({ id: `rows-${b.rows}`, name: kindTitle(b.rows).replace(/s$/, ''), level: 'err',
    text: cap(b.text), todo: b.text.replace(/\s*\(.*\)\s*$/, ''), go: () => goRows(b.rows), goLabel: stepGo(b.step),
    acts: [[stepGo(b.step), () => goRows(b.rows)]] });
  // A95: a number typed into the planform inspector that the case does not take (negative chord ...)
  reattachBad();   // a box drawn again shows its refused text again (numfield.js)
  for (const inp of [...BAD_INPUTS]) {
    if (!inp.isConnected || !inp.classList.contains('invalid')) { inp._badMsg?.remove(); BAD_INPUTS.delete(inp); continue; }
    const step = inp.dataset.badStep || 'aero';
    const lbl = inp.getAttribute('aria-label');
    const said = inp.dataset.badLabel || lbl;   // the words of the message ("Velocity sweep: from", no unit)
    const go = () => {
      hooks.goStep?.(step);
      setTimeout(() => {   // the step may have re-drawn the inspector: the box with the same name
        const t = inp.isConnected ? inp : [...document.querySelectorAll('input')].find((x) => x.getAttribute('aria-label') === lbl && x.offsetParent);
        if (t) { t.closest('details:not([open])')?.setAttribute('open', ''); t.scrollIntoView({ block: 'center' }); t.focus(); }
        else if (inp.dataset.badKey) goField(inp.dataset.badKey);
      }, 150);
    };
    // named like a checker row ("<field> (<step>)", "fix <field>"): one look for every value that blocks the run
    add({ id: 'badnum', name: said ? `${said} (${STEP_NAME(step)})` : STEP_NAME(step), level: 'err',
      text: inp._badMsg?.textContent || cap(inp.dataset.badText || 'a value is not taken'),
      todo: said ? `fix ${said}` : inp.dataset.badTodo || 'fix the value', go, goLabel: 'Go to the field', acts: [['Go to the field', go]] });
  }
  add({ id: 'job', name: 'Job', text: jobLabel('not chosen'), level: model ? 'ok' : 'err', todo: 'choose a job', go: toStep('job'), goLabel: stepGo('job') });
  const blocked = structureBlock();
  if (!skip.has('aero')) {
    const auto = !aero.length && autoPlanform();
    // aerodynamic heating also runs on bodies alone (a cone, a missile nose): no surface is needed then
    const heat = effMode() === 'heating', bodies = heat && !aero.length && !S.m.values.structure ? bodyKeys().length : 0;
    // the deck brings aero panels of its own that this case does not use
    const own = !(S.m.surfaces || []).length && !String(v.aero_deck || '').trim() && S.pv && pvFresh(false) ? S.pv.deck_aero : null;
    const unused = !!own && (!!own.panels || !!(own.method && CARD_METHOD[(own.unread || [])[0]]));
    add({ id: 'aero', name: 'Aero geometry', go: toStep('aero'), goLabel: stepGo('aero'), todo: heat ? 'draw a lifting surface or add a body' : 'draw a lifting surface',
      text: unused ? 'planform generated from the nodes; the aero panels of the deck are not used' : bodies ? `${nOf(bodies, 'body', 'bodies')}, no lifting surface` : aero.length ? `${nOf(aero.length, 'surface')} · ${nb} panels · ${nOf(caseControlNames().length, 'control')}`
        : blocked ? (structureFree() ? 'draw a lifting surface here, or choose a structure that brings one' : 'after the structure is chosen') : auto ? (legacyDeck() ? 'the panels of the legacy deck' : 'planform generated from the structure') : 'no lifting surface yet: draw one',
      level: unused ? 'warn' : aero.length || auto || bodies ? 'ok' : blocked ? 'idle' : 'err', acts: unused ? [['Show', toStep('aero'), 'Open Aero geometry: use the panels of the deck there']] : undefined });
  }
  // config diagnostics: every error is a row (and a blocker), warnings up to 6 rows in all; a consequence of another
  // diagnostic (caused_by) and an error that a missing input above already says are not repeated
  const diags = (d ? d.diagnostics : []).filter((g) => !isDefaultNote(g) && ['error', 'warning'].includes(g.severity) && g.code !== 'CFG-FLIGHT-003'
    && !g.caused_by && !(g.severity === 'error' && coveredByMissing(g, missing))
    && !(g.code === 'CFG-UNITS-001' && unitsMissing())      // the blocker above says it already
    && !(g.code === 'CFG-REQ-002' && g.field === 'surface1' && rows.some((r) => r.id === 'aero' && r.level === 'err'))
    // U97: no structure chosen: the check judged the route's default structure (a clamped wing without a control
    // surface), so what it says about the lift mass or a missing control may not hold for the one chosen next
    && !(blocked && (g.code === 'CFG-SYM-002' || (structurePending() && g.code === 'CFG-REQ-002' && ['lift_mass', 'control1'].includes(g.field)))));
  const diagErrs = diags.filter((g) => g.severity === 'error');
  // Q72: a structure read from a file is read once before the run for every job (modal too), so a file the reader
  // stops on blocks the run here instead of failing in the solver
  const needPv = (!skip.has('dlm') || !skip.has('spline') || (!skip.has('structure') && sourceKind(st) === 'file')) && !blocked;
  const fresh = needPv && pvFresh(true);
  const pvErr = needPv && !fresh ? pvErrNow() : null;
  const timedOut = !!pvErr && /timed out/i.test(pvErr);
  const earlierErr = rows.some((r) => r.level === 'err') || diagErrs.length > 0;
  // the preview could not be built: a cause above it (missing input, config error) explains it, else it is its own row
  let pending = blocked ? ['idle', structureFree() ? 'after the items above are fixed' : 'after the structure is chosen'] : ['wait', 'checking the panels and the interpolation…'];
  if (pvErr && earlierErr) pending = ['idle', 'after the items above are fixed'];
  else if (pvErr) {
    // the solver named the input that stops the build (an input error): that field, and the run would stop the same way
    const ef = S.pvErrField && stepOfKey(S.pvErrField) ? S.pvErrField : null;
    const structural = ef ? stepOfKey(ef) === 'structure' : !skip.has('structure') && /structure|read|file|mode shape|eigen|\bnodes?\b|mesh/i.test(pvErr);
    const fileField = !ef && structural && sourceKind(st) === 'file';
    const stepId = structural ? 'structure' : skip.has('dlm') ? 'spline' : 'dlm';
    const go = ef ? () => goField(ef) : fileField ? () => goField('structure_file') || hooks.goStep?.('structure') : toStep(stepId);
    const goLabel = ef || fileField ? 'Go to the field' : stepGo(stepId);
    // a structure that cannot be read stops the run as well (blocker); any other preview failure is shown for review,
    // as the run builds the model on its own and a preview limit must not take the run away
    add({ id: 'build', name: timedOut ? 'Model preview' : structural || ef ? 'Model build' : 'Panel and interpolation preview',
      level: (structural || ef) && !timedOut ? 'err' : 'warn', go, goLabel, where: ef ? STEP_NAME(stepOfKey(ef)) : undefined,
      todo: ef ? `change “${fieldLabel(ef)}” (the model cannot be built with it)` : 'fix the structure input (the model cannot be built from it)',
      text: timedOut ? 'The preview timed out (a heavy model); the run itself has no such limit'
        : structural || ef ? cap(pvErrText(pvErr)) : `Could not be built: ${pvErrText(pvErr)} The run may stop at the same point.`,
      acts: [[goLabel, go], ['Try again', () => ensurePreview({ force: true }), 'Build the preview again']] });
    pending = ['idle', timedOut ? 'not checked (the preview timed out)' : 'after the model can be built'];
  }
  // the model is built, but this method stops at one of its inputs (builder.method_stop)
  const re = fresh && !diagErrs.length ? S.pv?.run_error : null;
  if (re) {
    const rf = errField(re.error_field);
    const go = rf ? () => goField(rf) : toStep('analysis');
    const goLabel = rf ? 'Go to the field' : stepGo('analysis');
    add({ id: 'method', name: rf ? fieldLabel(rf) : 'Analysis', level: 'err', go, goLabel, where: rf ? STEP_NAME(stepOfKey(rf)) : undefined,
      todo: rf ? `change “${fieldLabel(rf)}”` : 'change the analysis settings', text: cap(re.error), acts: [[goLabel, go]] });
  }
  // one row per open rule-of-thumb check, named by the check; a step with none open is one "ready" row
  const checkRows = (id, name, checks) => {
    if (!fresh) { add({ id, name, text: pending[1], level: pending[0], go: toStep(id) }); return; }
    const open = checks.filter((c) => c.level === 'err' || c.level === 'warn');
    if (!open.length) { add({ id, name, text: 'all checks passed', level: 'ok', go: toStep(id) }); return; }
    for (const c of open) {
      const acts = [['Show', toCheck(id, c.title), `Open the ${name} step at this check`]];
      if (c.fix) acts.unshift([c.fix.label, () => applyCheckFix(c.fix), 'Apply this change to the case']);
      add({ id, name: c.title, text: c.verdict || String(c.detail || '').split(/(?<=\.)\s/)[0], level: 'warn',
        where: name, go: toCheck(id, c.title), title: c.detail, acts, check: c.title });
    }
  };
  if (!skip.has('dlm')) checkRows('dlm', panelStepName()[0], fresh ? dlmChecks(S.pv, v, editor.defaults || {}, S.runCrit, { fixedMesh: fixedMesh() }) : []);
  if (!skip.has('spline')) checkRows('spline', 'Interpolation', fresh ? splineChecks(S.pv, splineCtx()).filter((c) => !(unitsMissing() && c.title.startsWith('Units:'))) : []);
  const sw = /^\s*([-\d.eE+]+)\s*[, ]\s*([-\d.eE+]+)\s*[, ]\s*(\d+)\s*$/.exec(String(v.velocities || ''));
  // a method without a speed: "defaults of the method" only when none of its main settings is written in the case
  const rt = route();
  const mainSet = ((rt && rt.essential && rt.essential[effMode()]) || []).some((k) => k in v && String(v[k]).trim()
    && !['nmodes', 'damping', 'symmetry', 'structure', 'structure_file', 'mach', 'aero_method'].includes(k));
  const cardOf = (c) => c.card || String(c.text || '').split(':')[0].replace(/ of .*$/, '');
  const dcs = deckCards();
  const cond = !v.velocities && Object.keys(deckValues('aero_deck_flutter')).length ? 'flight points of the FLUTTER card'
    : !v.velocities && !v.velocity && dcs.length ? `flight point of ${dcs.map(cardOf).join(', ')} of the deck` : sw ? `speeds ${sw[1]} to ${sw[2]} m/s, ${sw[3]} points` : v.velocities ? `speeds ${v.velocities} m/s`
    : v.velocity ? `speed ${v.velocity} m/s` : mainSet ? 'set as listed under This case' : 'defaults of the method';
  add({ id: 'analysis', name: STEP_NAME('analysis'), text: cond, level: 'ok', go: toStep('analysis') });
  const mmx = !skip.has('analysis') ? machMismatch() : null;
  if (mmx) {
    const adv = machAdvice(mmx);
    const kept = machKept();
    const useIt = [`Use M = ${adv.use}`, () => { delete S.m.comments.mach; applyCheckFix({ key: 'mach', value: String(adv.use) }); },
      `Sets mach ${adv.use} (${adv.why}).`];
    // the choice is saved with the case (comment of the mach key) and Results reads it from the run's config
    const keepIt = [adv.keepText, () => { if (String(S.m.values.mach ?? '').trim() === '') S.m.values.mach = '0'; S.m.comments.mach = machKeptComment(S.m.values.mach); modelChanged({ form: true }); },
      'Leave mach as it is on purpose; saved with the case, Results then does not flag it'];
    // kept: a ready row (one line, no buttons); clicking it opens the mach field to change the decision
    const acts = adv.small || kept ? [] : [useIt, keepIt];
    add({ id: 'mach', name: 'Mach of the aerodynamics', text: kept ? `M = ${fmt(Number(S.m.values.mach) || 0, 2)} kept on purpose` : adv.text, level: adv.level,
      judge: kept ? '' : adv.judge, go: () => goField('mach') || hooks.goStep?.('analysis'), goLabel: 'Go to the field', todo: 'fix the Mach number',
      title: kept ? `${adv.text}. ${adv.judge}` : mmx.full, acts });
  }
  const warnsD = diags.filter((g) => g.severity !== 'error');
  const shown = [...diagErrs, ...warnsD.slice(0, Math.max(0, 6 - diagErrs.length))];
  const openRows = new Set();        // unfinished rows that have their line already
  for (const g of shown) {
    // the half-model symmetry warning is already a row of the panel checks (with "set symmetric"): not twice
    if (g.code === 'CFG-SYM-002' && rows.some((r) => r.check === 'Half model without symmetry?')) continue;
    const key = diagKey(g);
    const stepId = key ? stepOfKey(key) : null;
    const go = () => { if (!(key && goField(key))) { hooks.goStep?.('run'); showPane('diag'); } };
    const h = splitHint(g);
    const goLabel = key ? 'Go to the field' : 'Open Diagnostics';
    // Q69: a stored GAF table read at a Mach it was not computed at: say what it means and offer the two ways out
    // (compute the tables in this run, optionally saving them; or set the Mach back), not only "fix the field"
    // the check may name the Mach field (field diagnostics) or the stored file: the same case either way
    const gafMach = ['gaf_file', 'mach'].includes(key) && g.severity === 'error' && /\bno table at (the )?mach\b/i.test(g.message || '');
    const acts = [[goLabel, go]];
    // a method that the built-in typical section cannot do: the other built-in plant, one click away
    if (g.code === 'CFG-ASE-013' && key === 'structure') {
      acts.unshift(['Use the Goland wing with a flap', () => { S.m.values.structure = 'goland_flap'; toast('Model type set to the built-in Goland wing with a flap'); modelChanged({ form: true, props: true }); }]);
    }
    let text = messageAndHint(words(g.message), words(h.plain));
    if (!keysShown()) text = text.replace(/^(?:control command|load|store|rotor|sensor|actuator|applied force|flight case) \d+\b/, cap);
    // an unfinished row ("load2: the load needs node=ID ..."): what its card asks for, all open items at once
    const open = g.severity === 'error' && key ? rowProblems(key, rowsCtx()) : [];
    if (open.length && openRows.has(key)) continue;       // several errors of one unfinished row: its card's open items once
    if (open.length) openRows.add(key);
    if (open.length) text = cap(open.map((t, i) => (i ? t[0].toLowerCase() + t.slice(1) : t).replace(/\.$/, '')).join('; ')) + '.';
    if (gafMach) {
      text = `${words(g.message).replace(/\bat (the )?mach( number)?\b/i, 'at M').replace(/\(it has /, '(the file has M ').replace(/; it has /, '; the file has M ')} A stored table holds only the Mach numbers it was computed at: compute the tables in this run instead (and save them for the next one), or set the Mach back.`;
      acts.unshift(['Compute them in this run', () => { delete S.m.values.gaf_file; if (!S.m.values.gaf_save) S.m.values.gaf_save = 'auto'; toast('The GAF tables are computed in this run and saved with its results'); modelChanged({ form: true, props: true }); },
        `Clears “${keyLabel('gaf_file')}” and turns on “${keyLabel('gaf_save')}”, so the next run can read the new tables`]);
    }
    add({ id: 'cfg', name: gafMach ? `${fieldLabel('gaf_file')} (${STEP_NAME(stepOfKey('gaf_file'))})` : key ? `${fieldLabel(key)} (${STEP_NAME(stepId)})` : 'Check before the run', key, text,
      level: g.severity === 'error' ? 'err' : 'warn', go, goLabel,
      todo: gafMach ? 'compute new GAF tables for this Mach (or set the Mach back)' : key ? (/^control\d+$/.test(key) && !hasControls() ? 'add a control surface' : `fix ${fieldLabel(key)}`) : 'fix the error listed in Diagnostics',
      title: keysShown() ? `${g.code}${g.field ? ` · ${g.field}` : ''}${h.cfg ? ` · config line: ${h.cfg}` : ''}` : '', acts });
  }
  // a row that was added and left empty is not written to the case: say so, or the run silently goes without it
  for (const k of Object.keys(S.m.values)) {
    const fam = /^([a-z_]+?)\d+$/.exec(k);
    if (!fam || !SCHEMAS[fam[1]] || String(S.m.values[k] ?? '').trim() || !stepOfKey(k)) continue;
    const go = () => goField(k) || goRows(fam[1]);
    add({ id: 'cfg', name: `${fieldLabel(k)} (${STEP_NAME(stepOfKey(k))})`, key: k, level: 'warn', text: 'Still empty, so the run leaves it out: fill it in, or remove it.',
      go, goLabel: 'Go to the field', acts: [['Go to the field', go]] });
  }
  const more = diags.length - shown.length;
  if (more > 0) add({ id: 'diag', name: 'Case check', text: `${more} more: open Diagnostics`, level: 'warn', go: () => showPane('diag') });
  else add({ id: 'diag', name: 'Case check', go: () => showPane('diag'),
    text: !d ? 'checking…' : d.ok ? `no errors${d.summary.warnings ? ` · ${nOf(d.summary.warnings, 'warning')}` : ''}`
      : diagErrs.length ? 'errors are listed above' : 'complete once the missing input above is added',
    level: !d ? 'wait' : 'ok' });

  const errs = rows.filter((r) => r.level === 'err'), warns = rows.filter((r) => r.level === 'warn'), np = rows.filter((r) => r.level === 'wait').length;
  const names = (rs) => [...new Set(rs.map((r) => inSentence(r.name.replace(/\s*\(.*$/, ''))))].join(', ');
  // one blocker per cause: two error rows of one field say "fix <field>" once
  const todoOf = (r) => r.todo || `fix ${r.name}`;
  const todos = [...new Set(errs.map(todoOf))];
  const blockers = todos.map((t) => { const r = errs.find((x) => todoOf(x) === t); return { text: t, go: r.go, goLabel: r.goLabel || 'Go to it', row: r.id }; });
  const verdict = errs.length ? { cls: 'err', text: `Not ready: ${todos.join('; ')}` }
    : np ? { cls: '', text: 'Checking the model…' }
      : warns.length ? { cls: 'warn', text: `Can run. Worth a look first: ${names(warns)}` } : { cls: 'ok', text: 'Ready to run' };
  return { rows, blockers, verdict, review: warns.length, needPv, fresh, pvErr };
}

function renderRunReady() {
  const R = readiness();
  updateRunGate(R);
  if (curStep !== 'run') return;
  if (R.needPv && !R.fresh && !S.pvLoading && !R.pvErr) ensurePreview();
  renderRunOpts();
  renderRunSummary();
  renderStudy();
}

/** The check of the case as it is now (null while an edit waits for its check). */
const freshDiag = () => (S.lastDiag && S.lastDiagText === $('#cfgText')?.value ? S.lastDiag : null);
/** The "Parameter study" card, and the Run button naming how many runs it starts. */
function renderStudy() {
  renderStudyCard({ values: S.m.values, text: $('#cfgText').value, source: S.source, diag: freshDiag(),
    wordText: (w, key) => optText(w, key), mark: () => markFields(freshDiag()),
    change: () => { modelChanged({ tree: false, props: false }); renderStudy(); } });
  const st = studyOf(S.lastDiag), n = st && hasStudy(S.m.values) ? st.n_runs - st.n_left_out : 1;
  $('#btnRunBig').textContent = n > 1 ? `Run ${n} cases ▶` : 'Run ▶';
}

/** The Run checklist: the rows of the readiness answer, open ones first, the ready ones folded. */
function renderChecklist(R) {
  const box = $('#runChecklist');
  if (!box || curStep !== 'run') return;
  clear(box);
  const rows = R.rows;
  const rowEl = (r) => el('li.' + r.level, { title: r.title || '', 'data-row': r.id, ...(r.check ? { 'data-check': r.check } : {}) },
    el('span.dot'),
    el('div.rtext', { role: 'button', tabindex: 0, title: r.where ? `Open ${r.where} at this check` : `Open ${r.name}`, onclick: r.go,
      onkeydown: (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); r.go(); } } },
    el('b', { text: r.name }), r.where ? el('span.where', { text: r.where }) : null, el('small', { text: r.text }),
    r.judge ? el('small.judge', { text: r.judge }) : null),
    r.acts && r.acts.length ? el('div.racts', {}, ...r.acts.map(([label, fn, title], i) => el('button.btn.small' + (i === 0 ? '' : '.ghost'),
      { type: 'button', title: title || '', onclick: (e) => { e.stopPropagation(); fn(); } }, label))) : null);
  const sev = { err: 0, warn: 1, wait: 2, idle: 3 };
  const open = rows.filter((r) => r.level !== 'ok').sort((a, b) => (sev[a.level] ?? 4) - (sev[b.level] ?? 4));
  const ready = rows.filter((r) => r.level === 'ok');
  for (const r of open) box.append(rowEl(r));
  if (ready.length) {
    const sub = el('ul.runcheck.ready', {}, ...ready.map(rowEl));
    box.append(el('li.passed', {}, el('details', { open: S.runReadyOpen || !open.length, ontoggle: (e) => { if (open.length) S.runReadyOpen = e.target.open; } },
      el('summary', { text: open.length ? `${ready.length} item${ready.length > 1 ? 's' : ''} ready` : `All ${ready.length} items ready` }), sub)));
  }
}

/** Diagnostics header and its count chip: the config check and, when the check is clean, what still stops Run (the
 *  same answer as the Run panel, so a green check never sits beside "Not ready"). */
function renderDiagVerdict() {
  const d = S.lastDiag, vEl = $('#diagView > .verdict'), cnt = $('#diagCount');
  if (!d) return;
  const { errors, warnings } = d.summary;
  const notices = d.diagnostics.filter((g) => !g.caused_by && !isDefaultNote(g) && g.severity !== 'error' && g.severity !== 'warning').length;
  const R = readiness();
  const other = R.blockers.filter((b) => b.row !== 'cfg');
  const todo = d.ok && other.length > 0;
  if (vEl) {
    vEl.className = 'verdict ' + (d.ok && !todo ? 'ok' : 'bad');
    vEl.textContent = !d.ok ? `${nOf(errors, 'error')}, ${nOf(warnings, 'warning')}: fix the errors before running.${other.length ? ` Run also needs: ${other.map((b) => b.text).join('; ')}.` : ''} Click a row to go to its field.`
      : todo ? `No errors in the settings, but Run still needs: ${other.map((b) => b.text).join('; ')}.`
        : R.review ? `No blocking errors: ${nOf(R.review, 'run check')} to review below. Settings check: ${nOf(warnings, 'warning')}, ${nOf(notices, 'note')}.`
          : `No errors: ${nOf(warnings, 'warning')}, ${nOf(notices, 'note')}.`;
  }
  const reviews = $('#diagRunReviews');
  if (reviews) {
    clear(reviews);
    const items = R.rows.filter((r) => r.level === 'warn');
    if (items.length) reviews.append(el('b', { text: `${nOf(items.length, 'run check')} to review` }),
      el('ul', {}, ...items.map((r) => el('li', {},
        el('span', { text: `${r.name}: ${r.text}` }),
        r.go ? el('button.btn.small.linkish', { type: 'button', onclick: r.go }, 'Open') : null))));
  }
  if (cnt) {
    // The badge and side verdict count the same Run checklist rows listed above.
    const nb = R.blockers.length;
    cnt.textContent = nb ? String(nb) : R.review ? String(R.review) : '✓';
    cnt.className = 'count ' + (nb ? 'err' : R.review ? 'warn' : 'ok');
    cnt.title = nb ? `Run needs: ${R.blockers.map((b) => b.text).join('; ')}` : R.review ? `${R.review} run checks to review` : '';
  }
}

/** Seconds as "8 s" / "2 min" / "1 h 5 min". */
const durText = (s) => (s < 60 ? `${Math.max(1, Math.round(s))} s` : s < 3600 ? `${Math.round(s / 60)} min` : `${Math.floor(s / 3600)} h ${Math.round((s % 3600) / 60)} min`);

/** Case summary on the Run page: what is computed, with which model and conditions, what comes out, how long it takes. */
function renderRunSummary() {
  const box = $('#runSummary');
  if (!box) return;
  const v = S.m.values, skip = skippedSteps(), dflt = editor.defaults || {};
  const { task, method } = currentTask();
  const dk = deckValues(), deck = Object.keys(dk).length > 0;
  // the run's name of the aerodynamic load file: force.bdf for a Nastran structure when left at cload.inp (runner.route_trim)
  const val = (k) => (v[k] !== undefined && v[k] !== '' ? v[k] : dk[k] !== undefined ? dk[k]
    : k === 'cload_file' && String(v.structure || '').toLowerCase() === 'nastran' && dflt[k] === 'cload.inp' ? 'force.bdf' : dflt[k]);
  const rows = [];
  const row = (k, text, sub) => { if (text) rows.push(el('div.csrow', {}, el('dt', { text: k }), el('dd', {}, text, sub ? el('small', { text: sub }) : null))); };
  // the turbulence spectrum the run takes (the case's, else a GLOADS card's Dryden), not the method's usual von Karman
  const psd = String(v.gust_psd ?? dk.gust_psd ?? '').toLowerCase();
  const spectrum = (t) => (psd && psd !== 'vonkarman' && String(v.model || '').toLowerCase() === 'gust' && effMode() === 'continuous'
    ? String(t).replace(/^von Karman/i, { dryden: 'Dryden', table: 'tabulated', deck: 'RANDPS (deck)' }[psd] || psd) : t);
  row('Computes', task && method ? taskAndMethod(task, method) : jobLabel('no job chosen'), method ? (curGustShape() && GUST_SHAPE_NOTE[gustShapeKey()]) || spectrum(methodNote(method)) : '');
  if (!skip.has('structure')) {
    const st = editor.structure();
    const file = String(v.structure_file || '').split(/[\\/]/).pop();
    const nm = val('nmodes');
    // same words as the checklist: an aero-only job without a structure is "none (rigid)", not "not chosen"
    const none = missingInputs().some((b) => b.step === 'structure') ? 'not chosen' : noStructureText();
    if (v.elastica_ei) row('Structure', 'flexible beam', 'stiffness on the Load case step; the Aero geometry surfaces give the planform');
    else if (structureUnused() && !namedStructure()) row('Structure', 'not used by this job', geometryGives());
    else if (st && st !== 'none' && structureUnused()) row('Structure', 'not used by this job', `${STRUCT_TEXT[st] || st} is set; ${geometryGives()}`);
    else row('Structure', `${st === 'none' ? none : STRUCT_TEXT[st] || st || none}${file && sourceKind(st) === 'file' ? `: ${file}` : ''}`,
      nm && !plantRoute() ? `${nm} modes${Object.keys(dk).some((k) => k !== 'damping' && k.includes('damping')) ? ', structural damping of the deck' : val('damping') !== undefined ? `, structural damping ${val('damping')}` : ''}` : '');
  }
  if (!skip.has('dlm')) {
    const aero = editor.aeroSurfaces();
    let nb = 0; for (const s of aero) nb += pfDerived(s).boxes;
    const sym = effSym();
    const extras = aeroExtras();
    row('Aerodynamics', `${panelMethod()[1]}${extras ? `, ${extras}` : ''}${aero.length ? `, ${aero.length} surface${aero.length > 1 ? 's' : ''}, ${nb} panels` : ''}${bodyKeys().length && ['zona6', 'zona7', 'sonic'].includes(panelMethod()[0]) ? `, ${bodyKeys().length} ${bodyKeys().length > 1 ? 'bodies' : 'body'}` : ''}`,
      `${sym !== 'none' ? `${sym} half model` : 'full model'}${machList().length ? `, flutter boundary over ${machText()}` : ''}${val('mach') !== undefined ? `, ${machList().length ? 'V-g curves' : 'panels'} at M = ${val('mach')}` : ''}`);
  }
  // flight conditions: the method's essential keys that the Flight conditions step edits
  const r = route();
  // freeplay on a builder structure: the elements, not the single-hinge shortcut keys (unless the case sets them)
  const fpGeneral = String(v.model || '').toLowerCase() === 'freeplay' && !plantRoute();
  const ess = ((r && r.essential && (r.essential[effMode()] || [])) || [])
    .filter((k) => !(fpGeneral && ['nonlinearity', 'freeplay_deg'].includes(k) && !(k in v)));
  const noGustGradient = String(v.model || '').toLowerCase() === 'gust' && effMode() === 'discrete'
    && ['sharp', 'table'].includes(gustShapeKey());
  // a setting that another choice leaves unread is not part of the case
  const specOf = new Map(((r && r.groups) || []).flatMap((g) => g.keys).map((x) => [x.key, x]));
  const unread = (k) => !!choiceOff(specOf.get(k), v, (r && r.defaults) || {});
  const cond = ess.filter((k) => !unread(k) && !['mach', 'aero_method', 'nmodes', 'damping', 'symmetry', 'structure', 'structure_file'].includes(k)
    && !(noGustGradient && k === 'gust_gradients')
    // flight points of the deck: they stand in a line of their own
    && !(deck && ['velocities', 'density', 'altitude', 'altitudes', 'k_list', 'speed_of_sound', 'aero_deck_flutter'].includes(k) && !(k in v))
    // left at its default and without a say here: an option that is off, the 1-g flight of an antisymmetric trim
    && (k in v || !(/^(false|no|off)$/i.test(String(dflt[k])) || (k === 'nz' && effSym() === 'antisymmetric'))) && val(k) !== undefined && val(k) !== '')
    .slice(0, 5).map((k) => {
      // a unit only; format hints such as "name deg, ..." are not appended to the value
      // ("start, stop, count  deg": the unit stands behind the two blanks)
      const u0 = keyUnit(k).replace(/:.*$/, '').replace(/^.* {2,}/, '');
      const unit = /\.\.\.|,|\||\b(name|or|ids?|cuts)\b/.test(u0) ? '' : u0;
      const sw = /^\s*([-\d.eE+]+)\s*[, ]\s*([-\d.eE+]+)\s*[, ]\s*(\d+)\s*$/.exec(String(val(k)));
      if (sw && ['velocities', 'altitudes', 'machs', 'alphas', 'gust_gradients', 'rpm_range'].includes(k)) {
        const u = unit ? ` ${unit}` : '';
        return Number(sw[1]) === Number(sw[2]) || Number(sw[3]) === 1 ? `${keyLabel(k)} ${sw[1]}${u}` : `${keyLabel(k)} ${sw[1]} to ${sw[2]}${u}, ${sw[3]} points`;
      }
      const sec = k === 'tsd_sections' && String(val(k)).split(/[\s,;]+/).filter(Boolean);
      if (sec && sec.length > 1 && sec.length % 2 === 0) {
        return `${keyLabel(k)} ${sec.flatMap((x, i) => (i % 2 ? [] : [`${sec[i + 1].split(/[\\/]/).pop()} at ${x}`])).join(', ')}`;
      }
      const st = k === 'frequency_range' && String(val(k)).split(/[\s,;]+/).filter(Boolean);
      if (st && st.length === 3) return `Frequencies ${st[0]} to ${st[1]}${unit ? ` ${unit}` : ''}, step ${st[2]}`;
      // row lists with payload columns (deflections, control limits): each row in words with its units, not the
      // raw "aileron, 10" of the config text
      const ks = r && r.groups.flatMap((g) => g.keys).find((x) => x.key === k);
      const cols = ks && ['pairs', 'triples'].includes(ks.value_form) && Array.isArray(ks.columns) && ks.columns.length >= 2 ? ks.columns : null;
      if (cols) {
        const f = String(val(k)).split(/[\s,;]+/).filter(Boolean);
        const cell = (x, c) => `${x}${c.unit ? ` ${c.unit}` : ''}`;
        const rowsTxt = [];
        for (let i = 0; i + cols.length <= f.length; i += cols.length) {
          const c = f.slice(i, i + cols.length);
          rowsTxt.push(cols.length === 2 ? `${c[0]} ${cell(c[1], cols[1])}`
            : `${c[0]} (${cols.slice(1).map((cc, j) => `${cc.name.toLowerCase()} ${cell(c[j + 1], cc)}`).join(', ')})`);
        }
        if (rowsTxt.length) return `${keyLabel(k)} ${rowsTxt.join('; ')}`;
      }
      const vv = String(val(k)).trim();
      if (/^(true|false|yes|no|on|off)$/i.test(vv)) return `${keyLabel(k)}: ${/^(true|yes|on)$/i.test(vv) ? 'yes' : 'no'}`;
      return `${keyLabel(k)} ${/^[a-z][a-z0-9_]*$/.test(vv) ? inSentence(optText(vv, k)) : vv}${unit ? ` ${unit}` : ''}`;
    });
  if (v.density && !ess.includes('density')) cond.unshift(`${keyLabel('density')} ${v.density} ${keyUnit('density') || ''}`.trim());
  if (fpGeneral) {
    const nl = Object.keys(v).filter((k) => /^nonlinear\d+$/.test(k)).length;
    cond.unshift(nl ? nOf(nl, 'nonlinear element') : singleHingeShortcut() ? 'single control hinge freeplay' : 'no nonlinear element yet');
  }
  const model0 = String(v.model || '').toLowerCase();
  const nCases = effMode() === 'survey' ? Object.keys(v).filter((k) => /^flight_case\d+$/.test(k)).length : 0;
  if (nCases) cond.unshift(nOf(nCases, 'flight case'));
  // what acts on the vehicle: the rows of the loads, stores and control commands
  if (model0 === 'transient' || (model0 === 'ase' && effMode() === 'force')) {
    const count = (re) => Object.keys(v).filter((k) => re.test(k) && v[k] !== '').length;
    const acts = [[count(/^load\d+$/), effMode() === 'frequency' ? 'excitation' : 'load'], [count(/^store\d+$/) || (v.store_mass && effMode() !== 'frequency' ? 1 : 0), 'released store'], [count(/^command\d+$/), 'control command']];
    cond.unshift(...acts.filter(([n]) => n).map(([n, w]) => nOf(n, w)));
  }
  // the cards of the deck the case takes: what each gave, in its own line (the values above are the resolved ones)
  for (const c of deckCards()) row(c.key === 'aero_deck_flutter' ? 'Flight points' : 'From the deck', c.text);
  if (String(v.model || '').toLowerCase() === 'ase') {
    const dl = deckLaw(), dc = deckCards().find((c) => c.key === 'aero_deck_ase');
    const lv = loopValues(), n = (w) => Object.keys(lv).filter((k) => new RegExp(`^${w}\\d+$`).test(k)).length;
    const parts = [[n('sensor'), 'sensor'], [n('element'), 'element'], [n('actuator'), 'actuator'], [n('schedule'), 'gain schedule']].filter(([x]) => x).map(([x, w]) => nOf(x, w));
    if (dl) row('Control system', `${dl.card} of ${dl.file}${parts.length ? `: ${parts.join(', ')}` : ''}`, 'read from the deck (Control loop step)');
    else if (dc && dc.law_dropped) row('Control system', `the rows of this case${parts.length ? `: ${parts.join(', ')}` : ''}`, `they replace the whole control system of ${dc.card}, its actuators included`);
  }
  if (cond.length) row(STEP_NAME('analysis'), cond.join(' · '));
  const study = hasStudy(v) ? studyOf(S.lastDiag) : null, nRuns = study ? Math.max(1, study.n_runs - study.n_left_out) : 1;
  if (study) row('Parameter study', studyText(study), `${nOf(nRuns, 'run')}, compared on the Results step`);
  const flow = flowSteps().find(([id]) => id === 'results');
  if (flow) row('Results', nCases && unread('vn_gusts') ? 'loads of every flight case, critical cases' : flow[2]);
  // time: past runs of this case (same title), else of the same model / mode on this machine
  const outs = S.outputs || [];
  const mode = effMode(), model = String(v.model || '').toLowerCase();
  // closest earlier runs first: this case, same structure and method, same method, same task (any method) (C10 / A120)
  // a study counts with the time of one of its runs
  const okRuns = outs.filter((o) => o.status === 'ok' && Number.isFinite(o.elapsed_s) && o.model === model)
    .map((o) => (o.study_runs > 1 ? { ...o, elapsed_s: o.elapsed_s / o.study_runs } : o));
  const same = okRuns.filter((o) => (o.mode || '') === mode);
  const stName = String(v.structure || '').toLowerCase();
  const groups = [
    [same.filter((o) => v.title && o.title === v.title), (n) => `this case`],
    [same.filter((o) => stName && String(o.structure || '').toLowerCase() === stName), () => `${jobLabel()} with this structure`],
    [same, () => `${jobLabel()}, other cases`],
    [okRuns, () => `${taskLabelOf(model, '').replace(/ ·.*$/, '')} runs, any method`],
  ];
  // P1: before any run of its own, the measured time of the shipped case (tools/run_all_configs.py on this machine),
  // else of the shipped cases of this method
  const shipped = (S.configs || []).filter((c) => c.group === 'configs' && Number.isFinite(c.ref_s)
    && String(c.model || '').toLowerCase() === model);
  const srcRel = String(S.source || '').replace(/\\/g, '/').replace(/^.*?configs\//, '');
  groups.splice(3, 0,
    [shipped.filter((c) => c.path && String(c.path).replace(/\\/g, '/').endsWith(srcRel) && srcRel).map((c) => ({ elapsed_s: c.ref_s })),
      () => 'measured run of this shipped case on this machine'],
    [shipped.filter((c) => String(c.mode || Object.keys(S.models?.routes?.[model]?.modes || {})[0] || '').toLowerCase() === mode)
      .map((c) => ({ elapsed_s: c.ref_s })), () => `measured runs of the shipped ${jobLabel()} cases`]);
  const [pick, basis] = groups.find(([g]) => g.length) || [[], null];
  if (pick.length) {
    const ts = pick.map((o) => o.elapsed_s).sort((a, b) => a - b);
    const med = ts[Math.floor(ts.length / 2)];
    row('Usually takes', `about ${durText(med * nRuns)}`, `${nRuns > 1 ? `${nRuns} runs of about ${durText(med)}, the ` : ''}median of ${pick.length} earlier run${pick.length > 1 ? 's' : ''} (${basis()})`);
    S.expectRun = { sec: med * nRuns, title: v.title || '', task: taskKey() };
  } else { row('Usually takes', 'not known yet', 'no earlier run of this task on this machine'); S.expectRun = null; }
  clear(box).append(el('dl.casesum', {}, ...rows));
  if (!S.outputsLoading && !S.outputs) {
    S.outputsLoading = true;
    api.outputs().then((o) => { S.outputs = o.outputs || []; }).catch(() => { S.outputs = []; })
      .finally(() => { S.outputsLoading = false; if (curStep === 'run') renderRunSummary(); });
  }
}

/** Run options under the checklist: case title, run name (auto from task + structure until edited), output folder, animations. */
function renderRunOpts() {
  const ti = $('#jobTitle');
  if (ti && document.activeElement !== ti) { ti.value = S.m.values.title || ''; ti.placeholder = autoTitle() || 'Case title'; }
  // a title written for another task: propose the one for this task (one click), never change it silently
  if (ti) {
    let tn = $('#titleNote');
    if (!tn) { tn = el('div#titleNote.namenote.small'); ($('#runNotes') || ti.closest('.form-row')).prepend(tn); }
    clear(tn);
    const want = autoTitle();
    if (followAutoTitle() && document.activeElement !== ti) ti.value = want;
    const stale = S.m.values.title && S.titleTask && S.titleTask !== taskKey() && want && want !== S.m.values.title;
    if (stale) {
      const [m0, md0] = S.titleTask.split(':');
      tn.append(`Case title: written for ${taskLabelOf(m0, md0)}. `, el('button.btn.small.ghost', { type: 'button', onclick: () => {
        S.m.values.title = want; S.titleTask = taskKey();
        modelChanged({ props: false, tree: false, validate: false }); renderRunOpts();
      } }, `Use “${want}”`));
    }
    tn.hidden = !stale;
  }
  const rn = $('#runName');
  // back to the text saved / run under a name (e.g. after a method switch and back): that name again
  if (rn && S.nameOwner && S.nameOwner.text === $('#cfgText').value && !S.runNameTyped && rn.value !== S.nameOwner.name
      && document.activeElement !== rn) { rn.value = S.nameOwner.name; S.runNameAuto = null; S.nameKey = ''; }
  if (rn && S.runNameAuto !== null && document.activeElement !== rn) {
    // the proposal follows task + structure; a free-name suffix (_2) added for an existing run is kept
    const want = autoRunName();
    if (want && want !== S.runNameAuto) { rn.value = want; S.runNameAuto = want; }
  }
  proposeRunName();
  const od = $('#runOutDir');
  if (od) {
    setOutDir(rn && rn.value.trim());
  }
  const ar = $('#optAnimationsRow');
  // rigid aero without a structure has no mode shape to animate: no box (it was offered on a static VLM load case)
  if (ar) ar.hidden = hasStudy(S.m.values) || !(route() && methodUsesKey(route(), effMode(), 'animation', S.m.values, S.models?.aero_method_keys || {})) || (structureFree() && !editor.structure());
  // a case that sets `animation` itself starts with the box in that state (off by default otherwise)
  const ab = $('#optAnimations');
  if (ab && !S.animTouched) ab.checked = 'animation' in S.m.values && /^(true|1|yes|on)$/i.test(String(S.m.values.animation).trim());
}

/** A title Studio generated follows the task / method / structure at once (U37: not only when the Run page opens);
 *  a title typed or read from a file is never changed. Returns true when it changed. */
function followAutoTitle() {
  const want = autoTitle();
  if (!(S.m.values.title && S.titleAuto && S.m.values.title === S.titleAuto && want && want !== S.m.values.title)) return false;
  S.m.values.title = S.titleAuto = want; S.titleTask = taskKey();
  modelChanged({ props: false, tree: false, validate: false });
  return true;
}

/** "Flutter · PK method - Goland wing" / flutter_pk_goland: names a new case gets from its task, method and structure. */
function autoTitle() {
  const { task, method } = currentTask();
  if (!task) return '';
  const st = namedStructure();
  const stName = st ? (STRUCT_TEXT[st] || st).replace(/\s*\(.*$/, '') : '';
  const fileName = String(S.m.values.structure_file || '').split(/[\\/]/).pop().replace(/\.[^.]+$/, '');
  const what = sourceKind(st) === 'file' && fileName ? fileName : st === 'plate' ? 'plate' : stName;
  // the task as on its card ("Trim", not "Trim / static aeroelastic"), the method without brackets or a trailing "method"
  const tName = (TASK_CARD[task.task] || [task.title.replace(/\s*[(/].*$/, '')])[0];
  // the method as on the Job page and the run summary ("Flutter · PK method"), without brackets
  const mName = method?.label ? method.label.replace(/\s*\(.*$/, '') : '';
  // a method that names its task ("Modal analysis", "Discrete gust") stands alone, not "Modal Modal analysis"
  const tWord = new RegExp(`(^|\\s)${tName.toLowerCase().replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}(\\s|$)`);
  // one form with the Job page and the run summary: "Flutter · PK method", "Gust · Continuous turbulence"
  const head = !mName || sameText(mName, tName) ? tName : tWord.test(mName.toLowerCase()) ? mName : `${tName} · ${mName}`;
  return `${head}${what ? ` - ${what}` : ''}`;
}
function autoRunName() {
  const { task, method } = currentTask();
  if (!task) return '';
  const st = namedStructure();
  const fileName = String(S.m.values.structure_file || '').split(/[\\/]/).pop().replace(/\.[^.]+$/, '');
  // U22: task, then the route when it is not the task's own (tsd, uvlm, freeplay), then the method unless it repeats a word
  const mdl = String(S.m.values.model || '').toLowerCase(), md = method ? ({ describing_function: 'df' }[effMode()] || effMode()) : '';
  const words = [task.task, mdl !== task.task ? mdl : '', md && md !== task.task && md !== mdl ? md : ''];
  return slug([...words, sourceKind(st) === 'file' && fileName ? fileName : st].filter(Boolean).join('_'));
}

// ---------------------------------------------------------------- wiring of the new controls
function segWire(sel, attr, fn) {
  for (const b of $$(`${sel} button`)) {
    b.addEventListener('click', () => {
      for (const x of $$(`${sel} button`)) x.classList.toggle('active', x === b);
      fn(b.dataset[attr]);
    });
  }
}

function wireNewUi() {
  applyViewModeUi();
  initKeysToggle();
  segWire('#viewMode', 'view', (v) => setViewMode(v === '3d'));
  segWire('#g3Views', 'v', (v) => { if (g3) g3.setView(v); });
  $('#g3Z').addEventListener('change', (e) => { if (g3) g3.setZScale(Number(e.target.value) || 1); });
  $('#g3Grid').addEventListener('change', applyG3Options);
  $('#g3Jig').addEventListener('input', () => {
    $('#g3JigOut').textContent = `×${jigScale()}`;
    applyG3Options();
    const sk = $('#props .jig-readout');
    if (sk) refreshJig();
  });
  $('#g3Fit').addEventListener('click', () => { if (g3) g3.fit(); });

  $('#jobTitle').addEventListener('input', (e) => {
    const t = e.target.value;
    if (t.trim()) S.m.values.title = t; else delete S.m.values.title;
    S.titleTask = t.trim() ? taskKey() : null;
    S.titleAuto = null;                                 // typed: Studio no longer changes it
    modelChanged({ props: false, tree: false, validate: false });
  });
  $('#runName').addEventListener('input', () => { S.runNameAuto = null; S.runNameTyped = true; S.nameInfo = null; S.nameKey = ''; renderRunOpts(); });
  $('#runName').addEventListener('change', () => renderRunOpts());
  $('#optAnimations').addEventListener('change', () => { S.animTouched = true; });

  segWire('#dlmViews', 'v', (v) => { if (dlmView) dlmView.setView(v); });
  $('#dlmColor').addEventListener('change', (e) => { if (dlmView) dlmView.setOptions({ color: e.target.value }); });
  $('#dlmZ').addEventListener('change', (e) => { if (dlmView) { dlmView.setOptions({ zs: Number(e.target.value) || 1 }); dlmView.fit(); } });
  $('#dlmColloc').addEventListener('change', (e) => { if (dlmView) dlmView.setOptions({ colloc: e.target.checked }); });
  $('#dlmMirror').addEventListener('change', (e) => { if (dlmView) { dlmView.setOptions({ mirror: e.target.checked }); dlmView.fit(); } });
  $('#dlmFit').addEventListener('click', () => { if (dlmView) dlmView.fit(); });

  segWire('#spViews', 'v', (v) => { if (spView) spView.setView(v); });
  segWire('#spShow', 's', (s) => { if (spView) spView.setOptions({ show: s }); });
  $('#spMode').addEventListener('change', (e) => { syncSpAmp(); if (spView) spView.setOptions({ mode: Number(e.target.value) }); });
  $('#spAmp').addEventListener('input', (e) => { if (spView) spView.setOptions({ amp: Number(e.target.value) || 1 }); });
  $('#spLinks').addEventListener('change', (e) => { if (spView) spView.setOptions({ links: e.target.checked }); });
  $('#spFit').addEventListener('click', () => { if (spView) spView.fit(); });

  // The canvas refits on resize too (it only re-rendered before, so the planform could end up off-screen).
  let resizeTimer;
  window.addEventListener('resize', () => {
    if (g3) g3.render(); if (dlmView) dlmView.render(); if (spView) spView.render();
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => { if (editor && !$('#ws-geom').hidden) editor.fit(); else if (editor) editor.needsFit = true; }, 150);
  });
}

// ---------------------------------------------------------------- init
export async function initModelTab(h = {}) {
  hooks = h;
  editor = new PlanformEditor($('#editorCanvas'), {
    onChange: (kind) => { liveChange(kind); renderProps(); },
    onSelect: (sel) => { S.sel = sel; renderTree(); renderProps(); selChanged(); },
    // A102: the read-out goes back to the axis names when the pointer leaves the plan
    onCursor: (x, y) => { $('#cursorPos').textContent = x === undefined ? 'x, y (m)' : `x ${x.toFixed(3)}  y ${y.toFixed(3)} m`; },
    onAdd: (kind, obj) => (kind === 'surface' ? addSurface(obj) : kind === 'control' ? addControl(null, obj) : addStation(obj)),
    onHint: (t) => {
      const h = $('#editorHint');
      h.textContent = t; h.classList.remove('faded');
      clearTimeout(S.hintTimer);
      if (t && !/^step\b/i.test(t)) S.hintTimer = setTimeout(() => h.classList.add('faded'), 6000);   // idle tips fade, drawing steps stay
    },
    onError: (msg) => toast(msg, true),
    onConvertGhosts: convertGhosts,
    symmetry: () => effSym(),
    bodies: () => builtBodies(),
    structure: () => { const p = previewFor3d(); return p && p.structure && p.structure.nodes ? p.structure : null; },
    onToolChange: (t) => {
      for (const b of $$('#toolSeg button')) {
        b.classList.toggle('active', b.dataset.tool === t);
        b.setAttribute('aria-pressed', String(b.dataset.tool === t));
      }
      if (editor) updateViewOverlay();   // the structure starts must not lie over a drawing tool
    },
    onAddPlate: (pf) => {
      if (editor.structure() !== 'plate') { toast("Set the structure to 'plate' to sketch a plate", true); return; }
      followPlateClamp(S.m.values, getPlate(S.m), pf);
      setPlate(S.m, pf);
      if (S.linkPlate && S.m.surfaces[0]) Object.assign(S.m.surfaces[0], pick(pf));
      S.sel = { kind: 'plate' };
      editor.select(S.sel);
      modelChanged({ form: true });
    },
  });
  editor.setTool('select');

  // toolbar
  for (const b of $$('#toolSeg button')) {
    b.addEventListener('click', () => {
      if (S.view3d && b.dataset.tool !== 'select') setViewMode(false);   // new shapes are sketched in the 2D plan
      for (const x of $$('#toolSeg button')) x.classList.toggle('active', x === b);
      editor.setTool(b.dataset.tool);
    });
  }
  $('#optSnap').addEventListener('change', (e) => { editor.snap = e.target.checked; });
  $('#optSnapStep').addEventListener('change', (e) => { editor.snapStep = e.target.value; });
  $('#optBoxes').addEventListener('change', (e) => { editor.showBoxes = e.target.checked; editor.render(); applyG3Options(); });
  $('#optMirror').addEventListener('change', (e) => { editor.mirror = e.target.checked; editor.render(); applyG3Options(); });
  $('#btnFit').addEventListener('click', () => editor.fit());
  $('#btnZoomIn').addEventListener('click', () => editor.zoomBy(1.25));
  $('#btnZoomOut').addEventListener('click', () => editor.zoomBy(0.8));
  $('#btnUndo').addEventListener('click', () => historyMove(-1));
  $('#btnRedo').addEventListener('click', () => historyMove(1));
  // the list is read again on every open: a case saved or copied into configs/ since the page loaded shows up
  // the last filter stays but is selected, so typing replaces it instead of appending to it
  $('#btnOpenLibrary').addEventListener('click', () => {
    S.exampleTask = null;
    $('#libraryTitle').textContent = 'Open case';
    $('#configLibrary').showModal(); $('#cfgFilter').focus(); $('#cfgFilter').select(); loadConfigList();
  });
  $('#btnTaskExamples').addEventListener('click', () => {
    const { task } = currentTask();
    if (!task) return;
    S.exampleTask = task.task;
    $('#libraryTitle').textContent = `${task.title} examples`;
    $('#cfgFilter').value = '';
    $('#configLibrary').showModal(); $('#cfgFilter').focus(); loadConfigList();
  });

  $('#btnAddSurface').addEventListener('click', () => addSurface());
  $('#btnAddControl').addEventListener('click', () => addControl());
  $('#btnAddStation').addEventListener('click', () => addStation());
  $('#btnAddBody')?.addEventListener('click', () => addBody());
  $('#btnNew').addEventListener('click', () => replaceCase(NEW_TEMPLATE, null, { fresh: true }));
  $('#btnSave')?.addEventListener('click', () => saveCase());
  window.addEventListener('keydown', (e) => {
    if ((e.ctrlKey || e.metaKey) && !e.altKey && e.key.toLowerCase() === 's' && !$('#ws-geom').hidden && !$('dialog[open]')) {
      e.preventDefault(); saveCase();
    }
  });
  $('#btnReloadCfgs').addEventListener('click', loadConfigList);
  $('#cfgFilter').addEventListener('input', renderConfigList);
  // the typical-section sketch follows the parameters while they are typed (not only on commit)
  for (const id of ['#formStructure', '#routeForm']) {
    $(id)?.addEventListener('input', (e) => { if (SECTION_LIVE.test(e.target?.name || '')) updateSectionSketches(); });
  }

  for (const b of $$('#bottomSeg button')) b.addEventListener('click', () => showPane(b.dataset.pane));
  $('#cfgText').addEventListener('input', onTextInput);
  textEditBar();
  $('#btnValidate').addEventListener('click', () => validate(true));
  $('#btnRun').addEventListener('click', run);
  $('#btnRunBig').addEventListener('click', run);
  $('#btnCancelBig').addEventListener('click', () => $('#btnCancel').click());
  $('#btnResultBig').addEventListener('click', () => $('#btnOpenResult').click());
  $('#btnCancel').addEventListener('click', async () => { if (S.job) { try { await api.cancel(S.job.id); } catch (e) { toast(e.message, true); } } });
  $('#btnOpenResult').addEventListener('click', () => { if (S.job && hooks.openResults) hooks.openResults(S.job.output_dir.split('/').pop()); });
  // top-bar run badge: the log of a running / failed run, the results of a finished one, the run list before any run
  $('#jobBadge').addEventListener('click', () => {
    const j = S.job;
    if (!j || j.deleted) { hooks.goStep('results'); return; }
    if (j.status === 'done' && j.has_results) { $('#btnOpenResult').click(); return; }
    hooks.goStep('run'); showPane('log');
  });

  $('#selModel').addEventListener('change', (e) => chooseTask(e.target.value));
  $('#selMode').addEventListener('change', (e) => onMethodSelect(e.target.value));
  // the dark tip over the drawing goes away at the first click, wheel or key on the canvas (drawing steps stay)
  const dropTip = () => { const h = $('#editorHint'); if (h && !/^step\b/i.test(h.textContent)) { clearTimeout(S.hintTimer); h.classList.add('faded'); } };
  for (const ev of ['pointerdown', 'wheel', 'keydown']) $('#editorCanvas').addEventListener(ev, dropTip, { passive: true });
  wireNewUi();
  wireViewDrop();

  window.addEventListener('keydown', (e) => {
    if (e.defaultPrevented || e.isComposing || e.altKey || $('#ws-geom').hidden || $('dialog[open]')) return;
    if (document.activeElement?.closest('input, textarea, select, [contenteditable="true"]')) return;
    const key = e.key.toLowerCase();
    if (e.ctrlKey || e.metaKey) {
      if (key === 'z' || key === 'y') {
        e.preventDefault();
        historyMove(key === 'y' || e.shiftKey ? 1 : -1);
      }
      return;
    }
    const tool = (t) => {
      const b = $(`#toolSeg button[data-tool="${t}"]`);
      if (b && !b.disabled) b.click();
    };
    if (key === 'escape') { if (!editor.cancelDraw()) tool('select'); }
    else if (key === 'delete' || key === 'backspace') { deleteSel(); e.preventDefault(); }
    else if (key === 'v') tool('select');
    else if (key === 's') tool(S.stage === 'structure' ? 'drawPlate' : 'draw');
    else if (key === 't') tool('outline');
    else if (key === 'c' && S.stage === 'aero') tool('control');
    else if (key === 'm' && S.stage === 'aero') tool('station');
    else if (key === 'f') { if (g3 && S.view3d) g3.fit(); else editor.fit(); }
  });

  const [models, presets] = await Promise.all([
    api.models().catch((e) => { toast(`models: ${e.message}`, true); return null; }),
    api.presets().catch(() => ({ presets: {} })),
  ]);
  S.models = models;
  S.presets = presets.presets || {};
  editor.setPresets(S.presets);
  await loadConfigList();
  window.addEventListener('pagehide', rememberOnExit);
  // New case / the library work while the lists above load: a case loaded meanwhile (and a job card chosen on it)
  // must not be replaced by the start case below.
  if (S.loads) {                             // it may have been loaded before the models arrived: build its forms now
    syncRouteSelectors(); renderForm(); renderCaseSummary(); onModelEdited();
    return;
  }
  if (h.initialConfig) {
    try { const r = await api.config(h.initialConfig); if (!S.loads) loadText(r.text, r.path); return; } catch { /* fall through */ }
  }
  if (!restoreAfterReload()) loadText(NEW_TEMPLATE, null, { fresh: true });
}

/** The footer hint of the Structure / Aero geometry steps, for what the case holds now (not a drawing tip on a preset). */
export function stepHint(step) {
  if (!editor) return '';
  const st = editor.structure();
  if (step === 'structure') {
    if (plantRoute()) return st === 'goland_flap' ? 'Built-in Goland wing with a flap: its geometry is fixed; nothing to draw.'
      : 'Typical section: type its parameters on the right; the sketch follows them.';
    if (structureUnused()) return `Structure ${UNUSED_STRUCT_TEXT}`;
    if (structurePending()) return '';            // the drawing area asks "Where does the structure come from?" (said once)
    if (!st) return 'No structure: this job is rigid aero only; draw the planform on the Aero geometry step.';
    const kind = sourceKind(st);
    if (kind === 'preset') return 'Built-in example: its geometry is fixed; the number of modes and other solver settings are on the right.';
    if (kind === 'beam') return 'Beam: type its length, chord and section properties on the right; the line drawn is its elastic axis.';
    if (kind === 'file') return S.m.values.structure_file ? 'Check the imported model and its unit system on the right.' : 'Drop or browse the FE file, then pick its unit system.';
    if (st === 'plate') return 'Drag the plate outline on the canvas, then type the exact sizes and material on the right.';
    return 'Set the shape and dimensions of the structural model.';
  }
  if (step === 'aero') {
    if (st && !S.m.surfaces.length && sourceKind(st) === 'preset') return 'The example’s planform is read-only. To change it or add controls: "Convert to editable surfaces" on the right.';
    if (!S.m.surfaces.length && autoPlanform() && S.m.values.aero_deck && String(S.m.values.structure || '').toLowerCase() === 'nastran') return 'The aero panels come from the aero deck: check them, then press Next.';
    if (!S.m.surfaces.length && legacyDeck()) return 'The aero panels come from the legacy deck: check them, then press Next.';
    if (!S.m.surfaces.length && autoPlanform()) return 'The planform is generated from the structure. Press "Convert to editable surfaces" on the right to change it.';
    return 'Place lifting surfaces and controls, then check their panels.';
  }
  return '';
}

/** Called by main.js whenever a step is shown. 'structure' and 'aero' share the planform editor (2D and 3D). */
export function modelTabShown(step) {
  if (!editor) return;
  if (step !== 'run') leaveTextEdit();
  curStep = step;
  if (step === 'job') {
    syncRouteSelectors(); renderCaseSummary();
  } else if (step === 'structure' || step === 'aero') {
    const changedStage = S.stage !== step;
    if (changedStage) stageSelections.set(S.stage, S.sel);
    S.stage = step;
    S.view3d = S.stepViews[step];
    applyViewModeUi();
    updateSketchTools();
    editor.setTool('select');
    $('#drawingTitle').textContent = step === 'structure' ? 'Structure planform' : 'Aerodynamic planform';
    editor.setStage(step);
    if (changedStage) S.sel = stageSelections.has(step) ? stageSelections.get(step) : defaultSelection(step);
    if (S.sel && !selValid(S.sel)) S.sel = defaultSelection(step);
    editor.select(S.sel);
    renderTree(); renderProps(); renderOrientCard(); renderMove(); updateViewOverlay();
    editor.resizeView();
    if (S.view3d) showG3();
    updateJigBar();
    if (step === 'aero' && !autoPlanform()) refetchGeom();
    // the run generates the planform from the structure when no surfaceN is given: show it by default
    if (step === 'aero' && autoPlanform()) {
      const waitingForGeometry = !editor.generated.length;
      ensurePreview({ strict: false }).then(() => {
        if (curStep !== 'aero') return;
        renderProps();
        if (waitingForGeometry && editor.generated.length) editor.fit();
      });
    }
  } else if (step === 'dlm') {
    renderForm();                       // surfaces drawn since: per-surface counts replace the global nchord / nspan
    renderPanelsTable(); updateDlm();
  } else if (step === 'spline') {
    updateSpline();
  } else if (step === 'analysis') {
    // the control surfaces of an aero deck are known only from the built model: read it here too
    if (deckControlsUnread() && !S.pvLoading && !S.pvError) ensurePreview({ strict: false }).catch(() => {});
    syncRouteSelectors(); renderForm(); renderCaseSummary();
  } else if (step === 'run') {
    // Q77: the run this case came from may have been deleted (or replaced) in Results since: check the name again
    S.nameKey = ''; checkSourceGone();
    renderCaseSummary(); renderRunReady(); validate(false);
  }
  editor.render();
}
