// Checker hints written as config lines ("body_wake none", "gust_x0 0.0   # or leave it out") in the words of the forms.
import { keyLabel, keyKnown, keySpec, msgWords, OPTION_WORDS, structWord } from './labels.js';

const NUM = String.raw`[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?`;
const NUMS = new RegExp(`^(${NUM}(?:\\s*,\\s*(?:${NUM}|\\.\\.\\.))*)(?![\\w.-])(?=\\s*(?:$|[,;:()/]|(?:or|and|for|near|below|above|with)\\b))`);
const PLAIN = { auto: 'automatic', none: 'none', no: 'none' };
const ONOFF = { true: 'on', yes: 'on', on: 'on', false: 'off', no: 'off', off: 'off' };
/** Boxes From / To / Points of the forms. */
const RANGE3 = new Set(['velocities', 'altitudes', 'rpm_range']);

/** What a config value is called in the form: { set: 'Off' } for a choice, { eg: '0.1, 0.5' } for a value to fill in. */
function valueWords(key, rest, first) {
  const k = keySpec(key) || {};
  const n = NUMS.exec(rest);
  if (n) {
    const t = n[1].replace(/\s+/g, ' ');
    if (Number(t) === 0) return { len: n[0].length, set: '0' };
    const r3 = RANGE3.has(key) && t.split(/\s*,\s*/);
    return { len: n[0].length, eg: r3 && r3.length === 3 ? `from ${r3[0]} to ${r3[1]}, ${r3[2]} points` : t };
  }
  const w = /^<[^>]+>|^[^\s,;()]+/.exec(rest);
  if (!w) return null;
  const v = w[0].replace(/[.:]$/, ''), lc = v.toLowerCase(), len = v.length;
  if (v[0] === '<') return { len, eg: '' };
  if (key === 'structure') { const s = structWord(lc); return s ? { len, set: s } : null; }
  const opt = OPTION_WORDS[key] && OPTION_WORDS[key][lc];
  if (opt) return { len, set: opt };
  if (k.type === 'bool' && ONOFF[lc]) return { len, set: ONOFF[lc] };
  if ((k.choices || []).includes(lc)) return { len, set: lc.replace(/_/g, ' ') };
  if (/[/\\]|\.[a-z]\w{1,3}$/i.test(v)) return { len, eg: /^path\//.test(v) ? '' : v };   // a file: an example, never a setting
  if (PLAIN[lc]) return { len, set: PLAIN[lc] };
  if (!first) return null;
  // the setting the hint is about, in a grammar of its own ("flap, alpha, 0.5"): an example up to the next remark
  const op = /^[<>]=?\s*\S+/.exec(rest);
  if (op) return { len: op[0].length, op: op[0] };
  const t = /^.*?(?=,?\s+or\b|\s*[;(]|$)/.exec(rest)[0].trimEnd();
  return t && !/\w=\S/.test(t) ? { len: t.length, eg: t } : null;
}

const phrase = (key, v, first) => {
  const l = `“${keyLabel(key)}”`;
  if (v.op) return `${first ? 'Set ' : ''}${l} ${v.op}`;
  if (v.set !== undefined) return `${first ? 'Set ' : ''}${l} = ${v.set}`;
  return `${first ? 'Fill in ' : ''}${l}${v.eg ? `, e.g. ${v.eg}` : ''}`;
};

function inWords(h) {
  h = h.replace(/\b([Rr])emove the ([a-z][a-z0-9_]*) (?:line|row)\b/g, (m, r, k) => (keyKnown(k) ? `${r === 'R' ? 'C' : 'c'}lear ${k}` : m))
    .replace(/\bremove (?:this|the) line\b/g, 'leave it empty')
    .replace(/\s+\/\s+(?=([a-z][a-z0-9_]*)\s)/g, (m, k) => (k.includes('_') && keyKnown(k) ? ', ' : m)).replace(/\s{2,}/g, ' ');
  let out = '', i = 0;
  while (i < h.length) {
    const m = /^([a-z][a-z0-9]*(?:_[a-z0-9]+)*)(\s+|=)/.exec(h.slice(i));
    const start = i === 0 || /[\s(:]$/.test(out);
    if (m && start && keyKnown(m[1])) {
      const v = valueWords(m[1], h.slice(i + m[0].length), i === 0);
      // a one-word key is also an English word ("control", "mode"): a statement only with one of its own values
      if (v && (m[1].includes('_') || v.set !== undefined || i === 0)) {
        out += v.eg && /\be\.g\.\s$/.test(out) ? v.eg : phrase(m[1], v, i === 0);
        i += m[0].length + v.len;
        continue;
      }
    }
    const w = /^[\w.]+|^[^\w]/.exec(h.slice(i));
    out += w[0];
    i += w[0].length;
  }
  out = msgWords(out.replace(/\) \((?=[^()]*\)$)/, '; '));
  // rows and file grammar ("name=q1 mass=858", "fsi_*", "body1 fuselage, 0, 0"), or a key no form knows
  if (/\w=\S|(?<![.\w])[a-z]\w*_[\w*]+(?!\w|\.\w)/.test(out)) return '';
  return /^pip /.test(out) ? out : out[0].toUpperCase() + out.slice(1);
}

/** The hint in words, or '' when it holds grammar no form shows ("name=q1 mass=858"): the caller keeps it as a config line. */
export function hintWords(hint) {
  const h = String(hint || '').trim();
  const row = /^([a-z_]+\d+) /.exec(h);      // "body1 fuselage, 0, 0, 0, 10, 0.5": a row of the forms, not one field
  if (!h || /^config syntax:/i.test(h) || (row && !keyKnown(row[1]))) return '';
  const c = /^(.*?)\s+#\s+(.*)$/s.exec(h);
  if (!c) return inWords(h);
  // a remark in file grammar is left out, the setting itself still said
  return inWords(/^or\b/.test(c[2]) ? `${c[1]}, ${c[2].replace(/^or:/, 'or')}` : `${c[1]} (${c[2]})`) || inWords(c[1]);
}

/** A hint as a sentence of its own: "remove the line" -> "Remove the line"; "e.g. 9", a key or a file name stay. */
export const asSentence = (t) => (/^[a-z]+(?=[\s,]|$)/.test(t) ? t[0].toUpperCase() + t.slice(1) : t);

/** Message and hint in one line: "... is used. Remove the line". */
export const messageAndHint = (msg, hint) => (hint ? `${msg}${/[.!?:]$/.test(msg) ? '' : '.'} ${asSentence(hint)}` : msg);

/** Split a diagnostic hint { hint, field } into advice in words (shown always) and the config line
 *  ("velocity <value>", "bref 0.5   # semi-chord"), shown only with "Config keys" on.
 *  "e.g. 9, 107, 10   (config line: freq 9, 107, 10)" keeps "e.g. 9, 107, 10" as advice. */
export function splitHint(g) {
  const h = String(g.hint || '').trim();
  if (!h) return { plain: '', cfg: '' };
  // several settings, one per line: each line on its own ("tsd_le_refine 4" / "tsd_coefficients nlr")
  const lines = h.split(/\s*\n\s*/);
  if (lines.length > 1) {
    const parts = lines.map((hint) => splitHint({ ...g, hint }));
    return { plain: parts.map((p) => p.plain).filter(Boolean).join('; '), cfg: parts.map((p) => p.cfg).filter(Boolean).join('\n') };
  }
  const cs = h.match(/^config syntax:\s*([\s\S]*)$/i);
  if (cs) return { plain: '', cfg: cs[1].trim() };
  const m = h.match(/^(.*?)\s*\(config line:\s*(.*)\)\s*$/i);
  if (m) return { plain: m[1].trim(), cfg: m[2].trim() };
  // a required value ("velocity <value>   # Flight speed [m/s]."): what the value is, when that says more than its name
  const rq = h.match(/^([a-z]\w*)\s+<value>\s*(?:#\s*(.*))?$/s);
  if (rq && rq[1] === g.field) {
    const said = new Set(keyLabel(rq[1]).toLowerCase().match(/[a-z]+/g) || []);
    const more = ((rq[2] || '').replace(/\[[^\]]*\]/g, '').toLowerCase().match(/[a-z]+/g) || []).filter((w) => !said.has(w) && w !== rq[1]);
    return { plain: more.length > 2 ? asSentence(msgWords(rq[2])) : '', cfg: h };
  }
  // "e.g. velocities 10, 300, 146" under the From / To / Points boxes: the example in box words, the line as syntax (A101)
  const eg = h.match(/^e\.g\.\s+([a-z][a-z0-9_]*)\s+(.+)$/);
  if (eg && g.field && eg[1] === g.field) {
    const t = eg[2].match(/^([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*,\s*(\d+)$/);
    return { plain: t ? `e.g. from ${t[1]} to ${t[2]}, ${t[3]} points` : `e.g. ${eg[2]}`, cfg: `${eg[1]} ${eg[2]}` };
  }
  // a hint that writes a config line anywhere ("keep only one of: modes_select 1, 2, 4 or modes_omit 3, 5") is syntax
  const isLine = (g.field && h.startsWith(`${g.field} `)) || /^[a-z][a-z0-9]*_[a-z0-9_]+\s/.test(h) || /^[a-z]+\d*\s+[0-9<.\-]/.test(h)
    || /(^|[\s:(])[a-z][a-z0-9]*_[a-z0-9_]+\s+[0-9a-z<.\-]/.test(h)
    // "model trim and mode control ...; choose ...: structure demo_aircraft" (the methods as config statements)
    || /\bmodel [a-z]+ and mode [a-z_]+\b|\bstructure [a-z]+_[a-z_]+\b/.test(h);
  // the same advice with the names of the fields and choices (hint_words.js); '' = grammar that no form shows
  return isLine ? { plain: hintWords(h), cfg: h } : { plain: h, cfg: '' };
}
