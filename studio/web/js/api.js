// Thin wrapper around the studio JSON API.
import { relabelTasks } from './labels.js';

async function req(url, opts) {
  const r = await fetch(url, opts);
  const ct = r.headers.get('content-type') || '';
  const body = ct.includes('json') ? await r.json() : await r.text();
  if (!r.ok) {
    const error = new Error((body && body.error) || `${r.status} ${r.statusText}`);
    error.status = r.status;
    throw error;
  }
  return body;
}
const post = (url, data) => req(url, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(data) });

export const fileUrl = (path) => `/api/file?path=${encodeURIComponent(path)}`;

const cache = new Map();
export const api = {
  health: () => req('/api/health'),
  models: () => req('/api/models').then(relabelTasks),
  presets: () => req('/api/presets'),
  configs: () => req('/api/configs'),
  /** Model / mesh files shipped in configs/, examples/ (read in place): {files: [{path, rel, name, ext, bytes}]}. */
  dataFiles: () => req('/api/data_files'),
  config: (path) => req(`/api/config?path=${encodeURIComponent(path)}`),
  validate: (text, source) => post('/api/validate', { text, source }),
  /** Real model for the verification tabs: structure nodes, DLM boxes, spline distances (builds the case, may take seconds). */
  //  A heavy model outlasts one request: the server answers {pending: true} while it still builds, and the same
  //  text is asked for again (the build goes on there, nothing starts twice) until the model or its error comes.
  //  alive(): false once the page no longer wants this text (it was edited meanwhile): the asking stops.
  preview: async (text, source, alive = () => true) => {
    for (let i = 0; ; i++) {
      const r = await post('/api/preview', { text, source });
      if (!r || !r.pending || i >= 30 || !alive()) return r && r.pending ? { ok: false, error: 'The model is still being built after 30 minutes.' } : r;
    }
  },
  /** What a parameter study of this case can vary: {settings: [{key, label, unit, group, set, now, words}], max_runs}. */
  study: (text, source) => post('/api/study', { text, source }),
  /** One run of a study, output/<run>/cases/<case>: an entry like those of outputs(). */
  studyRun: (path) => req(`/api/study_run?path=${encodeURIComponent(path)}`),
  /** The case of that run for the editor: {path, text, name, study}. */
  studyCase: (path) => req(`/api/study_case?path=${encodeURIComponent(path)}`),
  run: (text, name, source, animations) => post('/api/run', { text, name, source, animations }),
  /** Analysis keys of the shipped configs/ file for a built-in structure and job: {source, rank, values}. */
  presetConditions: (structure, model, mode) => req(`/api/preset_conditions?structure=${encodeURIComponent(structure)}`
    + `&model=${encodeURIComponent(model)}&mode=${encodeURIComponent(mode || '')}`),
  /** Save the case without running it: studio_runs/<name>/config_<name>.txt ({saved:false, exists...} when it would replace one). */
  save: (text, name, source, replace = false) => post('/api/save', { text, name, source, replace }),
  runExists: (name) => req(`/api/run_exists?name=${encodeURIComponent(name)}`),
  job: (id, since = 0) => req(`/api/job?id=${encodeURIComponent(id)}&since=${since}`),
  cancel: (id) => post('/api/cancel', { id }),
  outputs: () => req('/api/outputs'),
  loadView: (data) => req('/api/load_view', { method: 'POST',
    headers: { 'Content-Type': 'application/json', 'X-FLAAP-Studio': '1' }, body: JSON.stringify(data) }),
  /** Delete Studio-made runs (output/studio_<name> and its studio_runs folder); the server refuses everything else. */
  deleteRuns: (names) => post('/api/delete_runs', { names }),
  renameRun: (name, newName) => post('/api/rename_run', { name, new: newName }),
  /** Delete a saved case: studio_runs/<name>/ only (the results of its runs stay). */
  deleteCase: (name) => post('/api/delete_case', { name }),
  /** JSON from output/ (cached per path + mtime tag). */
  json: async (path, tag = '') => {
    const key = path + '|' + tag;
    if (!cache.has(key)) cache.set(key, req(fileUrl(path)).catch((e) => { cache.delete(key); throw e; }));
    return cache.get(key);
  },
  /** A FLAAP result text file (results.txt, modes.txt, flutter_*.txt ...) parsed by the server. */
  result: async (path, tag = '') => {
    const key = 'R|' + path + '|' + tag;
    if (!cache.has(key)) cache.set(key, req(`/api/result?path=${encodeURIComponent(path)}`).catch((e) => { cache.delete(key); throw e; }));
    return cache.get(key);
  },
  text: (path) => req(fileUrl(path)),
  /** Copy a local file (drag & drop / browse) to studio_runs/uploads/; returns {path, name, bytes, folder,
   *  kept_old}.  Files picked together pass the same ``batch`` and end up in one folder: that of the last one. */
  upload: (file, batch = '') => req(`/api/upload?name=${encodeURIComponent(file.name)}${batch ? `&batch=${batch}` : ''}`,
    { method: 'POST', headers: { 'Content-Type': 'application/octet-stream', 'X-FLAAP-Studio': '1' }, body: file }),
};
