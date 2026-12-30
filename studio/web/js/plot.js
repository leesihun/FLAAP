// Reusable SVG line-plot module: axes, nice ticks (lin/log), multiple series,
// legend with toggles, markers / reference lines, hover crosshair + tooltip,
// linked cursors between plots. No external libraries.
//
//   const p = new Plot(container, {xlabel:'V [m/s]', ylabel:'g', height: 260});
//   p.setSeries([{name, x:[...], y:[...], color, dash, hidden, dashMask}]);  dashMask[i]: dash the segments at point i
//   p.setMarks([{x, y, label, color}]); p.setHLines([{y, label}]);
//   p.render();

import { fmt, seriesColor } from './util.js';

const NS = 'http://www.w3.org/2000/svg';
const svgEl = (tag, attrs = {}, parent) => {
  const n = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) if (v !== undefined && v !== null) n.setAttribute(k, v);
  if (parent) parent.appendChild(n);
  return n;
};
const finite = (v) => typeof v === 'number' && Number.isFinite(v);
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);

/** "Nice" step for a range divided into about n intervals. */
export function niceStep(range, n) {
  if (!(range > 0)) return 1;
  const raw = range / Math.max(1, n);
  const p = Math.pow(10, Math.floor(Math.log10(raw)));
  const f = raw / p;
  return (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p;
}

export function linearTicks(lo, hi, n) {
  const st = niceStep(hi - lo, n);
  const out = [];
  for (let v = Math.ceil(lo / st - 1e-9) * st; v <= hi + st * 1e-9; v += st) out.push(Math.abs(v) < st * 1e-9 ? 0 : v);
  return { ticks: out, step: st };
}

export function logTicks(lo, hi, n) {
  const a = Math.floor(Math.log10(lo)), b = Math.ceil(Math.log10(hi));
  const every = Math.max(1, Math.ceil((b - a) / Math.max(2, n)));
  const out = [];
  // V29: the decades counted from the first one inside the range (not from below it), so the low end gets a tick
  const a0 = Math.ceil(Math.log10(lo * 0.999));
  for (let e = a0; e <= b; e += every) { const v = Math.pow(10, e); if (v >= lo * 0.999 && v <= hi * 1.001) out.push(v); }
  // more than half a decade below the first tick: one more tick at the bottom (0.3 under 1)
  if (out.length && out[0] / lo > 3.2) { const v = Number(lo.toPrecision(1)); if (v >= lo * 0.999 && v < out[0]) out.unshift(v); }
  const minor = [];
  if (every === 1 && b - a <= 6) {
    for (let e = a; e < b; e++) for (let m = 2; m < 10; m++) { const v = m * Math.pow(10, e); if (v > lo && v < hi) minor.push(v); }
  }
  return { ticks: out, minor };
}

function tickLabel(v, step, log) {
  if (log) {
    const e = Math.round(Math.log10(v));
    return e >= -2 && e <= 3 ? String(Number(v.toPrecision(3))) : `1e${e}`;
  }
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a >= 1e5 || (a < 1e-3)) return v.toExponential(1).replace('e+', 'e');
  const dec = Math.max(0, Math.min(8, -Math.floor(Math.log10(step) + 1e-9)));
  return v.toFixed(dec);
}

/** V7: the caption line of an exported picture (run, case, method, Mach, density); the Results page sets it per run. */
export const exportInfo = { caption: '' };
/** An axis label cut to `n` characters: a leading quoted name goes first (the title has it), the unit in brackets stays. */
function fitLabel(text, n) {
  let s = String(text);
  if (s.length <= n) return s;
  s = s.replace(/^[“"][^”"]*[”"]\s+(?=[^\s[])/, '');
  if (s.length <= n) return s;
  const unit = (s.match(/\s*\[[^\]]*\]\s*$/) || [''])[0];
  return `${s.slice(0, Math.max(3, n - unit.length - 1)).trimEnd()}…${unit}`;
}

export class Plot {
  constructor(container, opts = {}) {
    this.box = container;
    this.opts = { height: 260, legend: true, logx: false, logy: false, invertY: false, xlabel: '', ylabel: '',
      limits: {}, legendMax: 14, ...opts };
    this.series = []; this.marks = []; this.hlines = []; this.vlines = [];
    this.svg = svgEl('svg', { class: 'plot' });
    this.box.appendChild(this.svg);
    this.tip = document.createElement('div');
    this.tip.className = 'plottip'; this.tip.hidden = true;
    this.box.appendChild(this.tip);
    this.hoverCbs = [];
    // export: the chart as a PNG picture and its plotted data as CSV (opts.exportName names the files)
    if (opts.export !== false) {
      const bar = document.createElement('div');
      bar.className = 'pexp';
      for (const [t, tip, fn] of [['PNG', 'Save this chart as a PNG picture', () => this.savePng()],
        ['CSV', 'Save the plotted curves (the series shown) as a CSV table', () => this.saveCsv()]]) {
        const b = document.createElement('button');
        b.type = 'button'; b.textContent = t; b.title = tip;
        b.addEventListener('click', (e) => { e.stopPropagation(); fn(); });
        bar.appendChild(b);
      }
      this.box.appendChild(bar);
    }
    this.ro = new ResizeObserver(() => { if (this.box.clientWidth !== this._lastW) this.render(); });
    this.ro.observe(this.box);
  }

  setSeries(s) { this.series = s.map((x, i) => ({ color: seriesColor(i), ...x })); return this; }
  setMarks(m) { this.marks = m || []; return this; }
  setHLines(h) { this.hlines = h || []; return this; }
  setVLines(v) { this.vlines = v || []; return this; }
  setOptions(o) { Object.assign(this.opts, o); return this; }
  onHover(cb) { this.hoverCbs.push(cb); return this; }
  destroy() { this.ro.disconnect(); this.box.innerHTML = ''; }
  /** User zoom window {xmin,xmax,ymin,ymax} (any subset; null = auto). Overrides opts.limits. */
  setView(v) { this.view = v && Object.keys(v).length ? { ...v } : null; return this; }

  /** File name stem: opts.exportName, else the chart title above the plot, else the y label. */
  _stem() {
    const t = this.opts.exportName || (this.box.querySelector('.ptitle') || {}).textContent || this.opts.ylabel || 'chart';
    return String(t).replace(/[–—]/g, '-').replace(/[·|:]/g, ' ').replace(/[^\w\-. ]+/g, '').trim().replace(/\s+/g, '_').slice(0, 60) || 'chart';
  }

  _download(blob, name) {
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 4000);
  }

  /** The series shown, as CSV: one x column when every curve has the same x, else series,x,y rows. */
  csvText() {
    const ss = this.series.filter((s) => !s.hidden);
    const q = (v) => (/[",\n]/.test(v) ? `"${v.replace(/"/g, '""')}"` : v);
    const num = (v) => (finite(v) ? String(v) : '');
    const cats = this.opts.xcats, xn = (v) => (cats ? q(String(cats[v])) : num(v));
    const xl = this.opts.xlabel || 'x';
    if (!ss.length) return '';
    const sameX = ss.every((s) => s.x.length === ss[0].x.length && s.x.every((v, i) => v === ss[0].x[i]));
    const rows = [];
    if (sameX) {
      rows.push([xl, ...ss.map((s) => `${s.name}${this.opts.ylabel ? ` (${this.opts.ylabel})` : ''}`)].map(q).join(','));
      for (let i = 0; i < ss[0].x.length; i++) rows.push([xn(ss[0].x[i]), ...ss.map((s) => num(s.y[i]))].join(','));
    } else {
      rows.push(['series', xl, this.opts.ylabel || 'y'].map(q).join(','));
      for (const s of ss) for (let i = 0; i < Math.min(s.x.length, s.y.length); i++) rows.push([q(s.name), xn(s.x[i]), num(s.y[i])].join(','));
    }
    return rows.join('\n') + '\n';
  }

  saveCsv() { this._download(new Blob([this.csvText()], { type: 'text/csv' }), `${this._stem()}.csv`); }

  /** The chart as drawn (title, legend, marks; no hover cursor) at twice the screen resolution. */
  savePng() {
    const src = this.svg;
    const vb = (src.getAttribute('viewBox') || '0 0 600 260').split(' ').map(Number);
    const W = vb[2], H = vb[3];
    const title = (this.box.querySelector('.ptitle') || {}).textContent || '';
    const top = title ? 22 : 0;
    const cap = this.opts.caption || exportInfo.caption || '';
    const bot = cap ? 18 : 0;
    const clone = src.cloneNode(true);
    // the page stylesheet does not travel with the picture: copy the computed look onto each element
    const props = ['fill', 'stroke', 'stroke-width', 'stroke-dasharray', 'opacity', 'font-size', 'font-family', 'font-weight',
      'text-decoration', 'paint-order', 'stroke-linejoin', 'stroke-linecap'];
    const a = src.querySelectorAll('*'), b = clone.querySelectorAll('*');
    for (let i = 0; i < a.length; i++) {
      const cs = getComputedStyle(a[i]);
      b[i].setAttribute('style', props.map((k) => `${k}:${cs.getPropertyValue(k)}`).join(';'));
    }
    // V7: a picture for a report carries no screen hints and no switched-off series
    for (const n of clone.querySelectorAll('.cross-g, .zoombox, .zoomnote:not(.offscale), g.off')) n.remove();
    for (const n of clone.querySelectorAll('rect[fill="transparent"]')) n.remove();
    const bg = getComputedStyle(this.box).backgroundColor || '#ffffff';
    const ink = getComputedStyle(this.box.querySelector('.ptitle') || this.box).color || '#222';
    const out = document.createElementNS(NS, 'svg');
    out.setAttribute('xmlns', NS);
    out.setAttribute('width', W); out.setAttribute('height', H + top + bot);
    out.setAttribute('viewBox', `0 0 ${W} ${H + top + bot}`);
    const r = svgEl('rect', { x: 0, y: 0, width: W, height: H + top + bot, fill: bg && bg !== 'rgba(0, 0, 0, 0)' ? bg : '#ffffff' }, out);
    r.setAttribute('style', '');
    if (title) {
      const t = svgEl('text', { x: 10, y: 16 }, out);
      t.setAttribute('style', `fill:${ink};font-size:13px;font-weight:600;font-family:${getComputedStyle(this.box).fontFamily}`);
      t.textContent = title;
    }
    if (cap) {
      const t = svgEl('text', { x: 10, y: H + top + 13 }, out);
      t.setAttribute('style', `fill:${ink};opacity:.7;font-size:10.5px;font-family:${getComputedStyle(this.box).fontFamily}`);
      t.textContent = cap;
    }
    const g = svgEl('g', { transform: `translate(0 ${top})` }, out);
    while (clone.firstChild) g.appendChild(clone.firstChild);
    const url = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(out)], { type: 'image/svg+xml' }));
    const img = new Image();
    img.onload = () => {
      const k = 2, c = document.createElement('canvas');
      c.width = W * k; c.height = (H + top + bot) * k;
      const ctx = c.getContext('2d'); ctx.scale(k, k); ctx.drawImage(img, 0, 0);
      URL.revokeObjectURL(url);
      c.toBlob((blob) => { if (blob) this._download(blob, `${this._stem()}.png`); }, 'image/png');
    };
    img.src = url;
  }

  _ok(v, log) { return finite(v) && (!log || v > 0); }
  /** y value usable for drawing: finite (positive on log axes) and not beyond the off-scale threshold. */
  _okY(v) { return this._ok(v, this.opts.logy) && !(this._yCut > 0 && Math.abs(v) > this._yCut); }

  /** opts.robust: values separated from the bulk by a gap of more than 3 decades in |y| (diverged
   *  time-marching points, 1e20 placeholders) are left off the y scale; returns the cut (0 = none) and the count.
   *  Only a minority (at most 30 %) of the points above the median can be cut, so continuous data such as a
   *  decaying pulse response (no gap) is never trimmed. */
  _robustCut(limits) {
    this._yCut = 0; this.offScale = 0; this.nonFinite = 0;
    if (!this.opts.robust) return;
    const mags = [];
    for (const s of this.series) {
      if (s.hidden) continue;
      const n = Math.min(s.x.length, s.y.length);
      for (let i = 0; i < n; i++) {
        const x = s.x[i], y = s.y[i];
        if (!s.gaps && finite(x) && (y === null || (typeof y === 'number' && !finite(y)))) this.nonFinite += 1;   // none / nan / inf (diverged run); gaps: intended (no LCO there)
        if (!this._ok(x, this.opts.logx) || !this._ok(y, this.opts.logy)) continue;
        if ((finite(limits.xmin) && x < limits.xmin) || (finite(limits.xmax) && x > limits.xmax)) continue;
        if (y !== 0) mags.push(Math.log10(Math.abs(y)));
      }
    }
    if (mags.length < 4 || finite(limits.ymin) || finite(limits.ymax)) return;
    mags.sort((a, b) => a - b);
    for (let i = Math.floor(mags.length / 2); i < mags.length - 1; i++) {
      if (mags[i + 1] - mags[i] > 3) {
        const cut = mags.length - 1 - i;
        if (cut <= 0.3 * mags.length) { this._yCut = Math.pow(10, (mags[i] + mags[i + 1]) / 2); this.offScale = cut; }
        return;
      }
    }
  }

  _range() {
    const { logx, logy } = this.opts;
    const limits = { ...this.opts.limits, ...(this.view || {}) };
    this._robustCut(limits);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const s of this.series) {
      if (s.hidden) continue;
      const n = Math.min(s.x.length, s.y.length);
      for (let i = 0; i < n; i++) {
        const x = s.x[i], y = s.y[i];
        if (!this._ok(x, logx)) continue;
        if ((finite(limits.xmin) && x < limits.xmin) || (finite(limits.xmax) && x > limits.xmax)) continue;
        // robust axes: an off-scale or missing value still keeps its x in range (where the sweep diverged stays visible)
        if (!this._okY(y)) { if (this.opts.robust) { if (x < x0) x0 = x; if (x > x1) x1 = x; } continue; }
        if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y;
      }
    }
    for (const m of this.marks) {
      if ((finite(limits.xmin) && m.x < limits.xmin) || (finite(limits.xmax) && m.x > limits.xmax)) continue;
      if (this._ok(m.x, logx) && this._ok(m.y, logy) && m.inRange !== false) {
        x0 = Math.min(x0, m.x); x1 = Math.max(x1, m.x); y0 = Math.min(y0, m.y); y1 = Math.max(y1, m.y);
      }
    }
    for (const h of this.hlines) if (this._ok(h.y, logy) && h.fit !== false) { y0 = Math.min(y0, h.y); y1 = Math.max(y1, h.y); }
    for (const v of this.vlines) if (v.fit === true && this._ok(v.x, logx)) { x0 = Math.min(x0, v.x); x1 = Math.max(x1, v.x); }
    if (!finite(x0)) { x0 = logx ? 1 : 0; x1 = logx ? 10 : 1; }
    if (!finite(y0)) { y0 = logy ? 1 : 0; y1 = logy ? 10 : 1; }
    // a set limit bounds the padding too: a branch clipped at g = -0.7 that runs to -3e9 must not pad the top by 1e8 (B68)
    if (finite(limits.ymin)) { y0 = limits.ymin; if (y1 < y0) y1 = y0; } if (finite(limits.ymax)) { y1 = limits.ymax; if (y0 > y1) y0 = y1; }
    if (finite(limits.xmin)) { x0 = limits.xmin; if (x1 < x0) x1 = x0; } if (finite(limits.xmax)) { x1 = limits.xmax; if (x0 > x1) x0 = x1; }
    const pad = (a, b, log) => {
      if (log) { if (a === b) return [a / 2, b * 2]; return [a / 1.25, b * 1.25]; }   // V29: a curve at the minimum stays off the bottom edge
      if (a === b) { const d = Math.abs(a) * 0.1 || 1; return [a - d, b + d]; }
      const d = (b - a) * 0.04; return [a - d, b + d];
    };
    [x0, x1] = this.opts.padX === false ? (x0 === x1 ? pad(x0, x1, logx) : [x0, x1]) : pad(x0, x1, logx);
    // zeroY (a frequency axis): start at 0 when the lowest curve is within that fraction of the top from 0, so a low
    // branch is not drawn on the bottom edge; otherwise leave room below it
    const zy = this.opts.zeroY;
    if (finite(zy) && !logy && y0 >= 0.05 * y1 && y1 > y0 && y0 <= zy * y1) { y1 += (y1 - 0) * 0.04; y0 = 0; }
    else if (finite(zy) && !logy && y1 > y0) { const d = y1 - y0; y0 -= 0.1 * d; y1 += 0.04 * d; }
    else [y0, y1] = pad(y0, y1, logy);
    // a labelled reference line on top of the data (g = 0 above stable branches): room for its label above it
    if (!logy) for (const h of this.hlines) if (h.label && !h.below && finite(h.y) && h.y > y0 && h.y <= y1) {
      const f = Math.min(0.3, 18 / Math.max(60, this.opts.height - 70)); y1 = Math.max(y1, h.y + (f / (1 - f)) * (h.y - y0));
    }
    if (finite(limits.xmin)) x0 = limits.xmin; if (finite(limits.xmax)) x1 = limits.xmax;
    if (finite(limits.ymin)) y0 = limits.ymin; if (finite(limits.ymax)) y1 = limits.ymax;
    if (logx) { x0 = Math.max(x0, 1e-300); x1 = Math.max(x1, x0 * 10); }
    if (logy) { y0 = Math.max(y0, 1e-300); y1 = Math.max(y1, y0 * 1.0001); }
    if (x1 <= x0) x1 = x0 + 1; if (y1 <= y0) y1 = y0 + 1;
    return { x0, x1, y0, y1 };
  }

  render() {
    const o = this.opts;
    const W = Math.max(200, this.box.clientWidth - 2);
    this._lastW = this.box.clientWidth;
    const H = o.height;
    const svg = this.svg;
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.setAttribute('height', H);

    // legend layout (top, wrapping)
    const lgs = this.series.filter((s) => !s.noLegend);   // noLegend: a companion curve (e.g. the other loop, dashed)
    const legendItems = o.legend && lgs.length > 1 ? lgs.slice(0, o.legendMax) : [];
    // styleKey [{name, dash}]: what each line style means (grey samples after the colours, not toggles)
    if (o.legend && Array.isArray(o.styleKey)) for (const k of o.styleKey) legendItems.push({ name: k.name, dash: k.dash, color: '#8a8f98', styleKey: true });
    const lrows = []; let row = [], rw = 0;
    const maxW = W - 70;
    for (const s of legendItems) {
      const w = 22 + Math.min(180, s.name.length * 6.4) + 14;
      if (rw + w > maxW && row.length) { lrows.push(row); row = []; rw = 0; }
      row.push([s, rw, w]); rw += w;
    }
    if (row.length) lrows.push(row);
    const legendH = lrows.length * 16 + (lrows.length ? 4 : 0);

    const r = this._range();
    const fx = o.logx ? Math.log10 : (v) => v, fy = o.logy ? Math.log10 : (v) => v;
    const yt = o.logy ? logTicks(r.y0, r.y1, 5) : linearTicks(r.y0, r.y1, Math.max(3, Math.round((H - legendH) / 50)));
    const ylabels = yt.ticks.map((v) => tickLabel(v, yt.step, o.logy));
    const ml = 18 + Math.max(24, ...ylabels.map((s) => s.length * 6.3)) + (o.ylabel ? 14 : 0);
    const m = { l: ml, r: 14, t: 8 + legendH, b: 36 };
    const pw = W - m.l - m.r, ph = Math.max(30, H - m.t - m.b);
    const X0 = fx(r.x0), X1 = fx(r.x1), Y0 = fy(r.y0), Y1 = fy(r.y1);
    const sx = (v) => m.l + (fx(v) - X0) / (X1 - X0) * pw;
    const sy = o.invertY ? (v) => m.t + (fy(v) - Y0) / (Y1 - Y0) * ph : (v) => m.t + ph - (fy(v) - Y0) / (Y1 - Y0) * ph;
    this._g = { m, pw, ph, sx, sy, r, fx, fy, X0, X1, W, H };
    let xt = o.logx ? logTicks(r.x0, r.x1, Math.max(3, Math.round(pw / 70))) : linearTicks(r.x0, r.x1, Math.max(3, Math.round(pw / 85)));
    // xint: a counter on x (iterations, steps) gets whole-number ticks only (B17)
    // V8: x values that are all whole numbers (mode numbers of a table) get whole-number ticks too, unless xint: false
    const allInt = o.xint !== false && this.series.length && this.series.every((s) => (s.x || []).every((v) => !finite(v) || Number.isInteger(v)));
    if ((o.xint || allInt) && !o.logx && xt.step < 1) {
      const t = [];
      for (let v = Math.ceil(r.x0 - 1e-9); v <= r.x1 + 1e-9; v++) t.push(v);
      xt = { ticks: t, step: 1 };
    }
    // xcats: words on x (x values 0, 1, 2, ...): one tick per word
    if (o.xcats) xt = { ticks: o.xcats.map((_, i) => i), step: 1 };

    const clipId = 'c' + Math.random().toString(36).slice(2, 9);
    const defs = svgEl('defs', {}, svg);
    const cp = svgEl('clipPath', { id: clipId }, defs);
    svgEl('rect', { x: m.l, y: m.t, width: pw, height: ph }, cp);

    // grid
    const grid = svgEl('g', { class: 'grid' }, svg);
    for (const v of (yt.minor || [])) svgEl('line', { x1: m.l, x2: m.l + pw, y1: sy(v), y2: sy(v), opacity: 0.45 }, grid);
    for (const v of (xt.minor || [])) svgEl('line', { y1: m.t, y2: m.t + ph, x1: sx(v), x2: sx(v), opacity: 0.45 }, grid);
    for (const v of yt.ticks) svgEl('line', { x1: m.l, x2: m.l + pw, y1: sy(v), y2: sy(v) }, grid);
    for (const v of xt.ticks) svgEl('line', { y1: m.t, y2: m.t + ph, x1: sx(v), x2: sx(v) }, grid);
    // zero line
    if (!o.logy && r.y0 < 0 && r.y1 > 0) svgEl('line', { class: 'zero', x1: m.l, x2: m.l + pw, y1: sy(0), y2: sy(0) }, svg);

    // axes + tick labels
    const ax = svgEl('g', { class: 'axis' }, svg);
    svgEl('line', { x1: m.l, x2: m.l + pw, y1: m.t + ph, y2: m.t + ph }, ax);
    svgEl('line', { x1: m.l, x2: m.l, y1: m.t, y2: m.t + ph }, ax);
    yt.ticks.forEach((v, i) => {
      svgEl('text', { x: m.l - 6, y: sy(v) + 3.5, 'text-anchor': 'end' }, ax).textContent = ylabels[i];
    });
    let lastX = -1e9;
    for (const v of xt.ticks) {
      const x = sx(v);
      let lab = o.xcats ? String(o.xcats[v]) : tickLabel(v, xt.step, o.logx);
      if (o.xcats) {        // a long word is cut to the room of its tick; the tooltip has it in full
        const room = Math.max(4, Math.floor(pw / Math.max(1, o.xcats.length) / 6.5));
        if (lab.length > room) lab = `${lab.slice(0, room - 1)}…`;
      }
      if (x - lastX < lab.length * 6.5 + 6 && !o.xcats) continue;
      lastX = x;
      const tk = svgEl('text', { x, y: m.t + ph + 15, 'text-anchor': 'middle' }, ax);
      tk.textContent = lab;
      // a long name at the right end (a choice of a study) ends at the picture edge instead of being cut there
      const half = String(lab).length > 8 && tk.getComputedTextLength ? tk.getComputedTextLength() / 2 : 0;
      if (half && x + half > W - 2) { tk.setAttribute('text-anchor', 'end'); tk.setAttribute('x', W - 2); }
      else if (half && x - half < 2) { tk.setAttribute('text-anchor', 'start'); tk.setAttribute('x', 2); }
    }
    if (o.xlabel) svgEl('text', { class: 'xlabel', x: m.l + pw / 2, y: H - 4, 'text-anchor': 'middle' }, svg).textContent = o.xlabel;
    if (o.ylabel) {
      svgEl('text', { class: 'ylabel', x: 0, y: 0, 'text-anchor': 'middle',
        transform: `translate(12 ${m.t + ph / 2}) rotate(-90)` }, svg).textContent = fitLabel(o.ylabel, Math.floor(2 * Math.min(m.t + ph / 2, H - m.t - ph / 2) / 6.2));
    }

    // reference lines
    const ref = svgEl('g', { 'clip-path': `url(#${clipId})` }, svg);
    const refText = svgEl('g', { class: 'reftext', 'clip-path': `url(#${clipId})` });      // added after the curves: readable where one passes
    for (const h of this.hlines) {
      if (!this._ok(h.y, o.logy)) continue;
      svgEl('line', { x1: m.l, x2: m.l + pw, y1: sy(h.y), y2: sy(h.y), stroke: h.color || '#4a5753',
        'stroke-dasharray': h.dash || '5 4', 'stroke-width': 1.2 }, ref);
      // h.at 'left' / h.below: the label can be moved off the curves that end near the line on the right;
      // a line at the top edge has its label below it, one at the bottom edge above it: never cut off
      if (h.label) svgEl('text', { x: h.at === 'left' ? m.l + 4 : m.l + pw - 4, y: sy(h.y) + ((h.below && sy(h.y) + 13 < m.t + ph) || sy(h.y) - 14 < m.t ? 13 : -4), 'text-anchor': h.at === 'left' ? 'start' : 'end' }, refText).textContent = h.label;
    }
    for (const v of this.vlines) {
      if (!this._ok(v.x, o.logx)) continue;
      svgEl('line', { y1: m.t, y2: m.t + ph, x1: sx(v.x), x2: sx(v.x), stroke: v.color || '#4a5753',
        'stroke-dasharray': v.dash || '5 4', 'stroke-width': 1.2 }, ref);
      if (v.label) svgEl('text', { x: sx(v.x) + 4, y: m.t + 12 }, refText).textContent = v.label;
    }

    // series
    const sg = svgEl('g', { class: 'series', 'clip-path': `url(#${clipId})` }, svg);
    for (const s of this.series) {
      if (s.hidden) continue;
      // dashMask[i] true: the segments into and out of point i are dashed (e.g. roots from extrapolated GAFs)
      let d = '', dd = '', pen = false, prev = -1;
      const drawn = (i) => i >= 0 && i < n && this._ok(s.x[i], o.logx) && this._okY(s.y[i]);
      const n = Math.min(s.x.length, s.y.length);
      const mask = Array.isArray(s.dashMask) ? s.dashMask : null;
      for (let i = 0; i < n; i++) {
        const x = s.x[i], y = s.y[i];
        if (!this._ok(x, o.logx) || !this._okY(y)) { pen = false; continue; }
        const P = sx(x).toFixed(1) + ' ' + sy(y).toFixed(1);
        if (!mask) d += (pen ? 'L' : 'M') + P;
        else if (pen) {
          const seg = `M${sx(s.x[prev]).toFixed(1)} ${sy(s.y[prev]).toFixed(1)}L${P}`;
          if (mask[i] || mask[prev]) dd += seg; else d += seg;
        }
        pen = true; prev = i;
      }
      // line false: points only (x is a list of words, nothing lies between two of them)
      if (s.line !== false) svgEl('path', { d, stroke: s.color, 'stroke-dasharray': s.dash, 'stroke-width': s.width || 2, 'stroke-opacity': s.opacity }, sg);
      // maskFaint: the masked segments keep the series' own line style and are drawn faint (dashes mean something else there)
      if (dd && s.maskFaint) svgEl('path', { d: dd, class: 'faint', stroke: s.color, 'stroke-dasharray': s.dash, 'stroke-width': s.width || 2, opacity: 0.3 }, sg);
      else if (dd) svgEl('path', { d: dd, class: 'dashed', stroke: s.color, 'stroke-dasharray': '4 3', 'stroke-width': s.width || 2, opacity: 0.75 }, sg);
      if (!s.points && s.line !== false) {          // a point without a neighbour has no line: a dot shows it
        for (let i = 0; i < n; i++) {
          if (drawn(i) && !drawn(i - 1) && !drawn(i + 1)) svgEl('circle', { cx: sx(s.x[i]), cy: sy(s.y[i]), r: 4, fill: s.color, stroke: '#fbfaf6', 'stroke-width': 2, 'paint-order': 'stroke' }, sg);
        }
      }
      if (s.points) {
        for (let i = 0; i < n; i++) {
          if (this._ok(s.x[i], o.logx) && this._okY(s.y[i])) svgEl('circle', { cx: sx(s.x[i]), cy: sy(s.y[i]), r: s.points === 'big' ? 5 : 2.5, fill: s.color,
            ...(s.points === 'big' ? { stroke: '#fbfaf6', 'stroke-width': 2 } : {}) }, sg);
        }
      }
    }
    svg.append(refText);
    if (this.offScale || this.nonFinite) {
      const parts = [];
      if (this.offScale) parts.push(`${this.offScale} point${this.offScale > 1 ? 's' : ''} off scale (|y| > ${fmt(this._yCut, 2)}, over 1000× the rest)`);
      if (this.nonFinite) parts.push(`${this.nonFinite} missing / non-finite value${this.nonFinite > 1 ? 's' : ''} not drawn`);
      // in the bottom margin, right of the x label: inside the plot it would sit over the curves
      svgEl('text', { class: 'zoomnote offscale', x: m.l + pw, y: H - 4, 'text-anchor': 'end' }, svg).textContent = parts.join(' · ');
    }

    // marks
    const mg = svgEl('g', { class: 'mark' }, svg);
    const placed = [];
    for (const mk of this.marks) {
      if (!this._ok(mk.x, o.logx) || !this._ok(mk.y, o.logy)) continue;
      const x = sx(mk.x), y = sy(mk.y);
      if (x < m.l - 1 || x > m.l + pw + 1 || y < m.t - 1 || y > m.t + ph + 1) continue;
      const sz = 6;
      if (mk.shape === 'ring') svgEl('circle', { cx: x, cy: y, r: 4.5, fill: '#fbfaf6', stroke: mk.color || '#4a5753', 'stroke-width': 2 }, mg);
      else svgEl('path', { d: `M${x} ${y - sz}L${x + sz} ${y}L${x} ${y + sz}L${x - sz} ${y}Z`, fill: mk.color || '#b84d48',
        stroke: '#fbfaf6', 'stroke-width': 2 }, mg);
      if (mk.label) {
        // labels of nearby marks (two crossings a few m/s apart) are stacked upwards instead of printed over each other
        // to the right of the mark when the label fits there, else to its left
        const w = 6.5 * String(mk.label).length;
        const right = x + 9 + w <= m.l + pw || x - 9 - w < m.l;
        const x0 = right ? x + 9 : x - 9 - w;
        let ty = y - 8;
        for (let k = 0; k < 6 && placed.some((b) => x0 < b.x1 && x0 + w > b.x0 && ty > b.y - 13 && ty < b.y + 13); k++) ty -= 13;
        placed.push({ x0, x1: x0 + w, y: ty });
        svgEl('text', { x: right ? x + 9 : x - 9, y: ty, 'text-anchor': right ? 'start' : 'end' }, mg).textContent = mk.label;
      }
    }

    // legend
    const lg = svgEl('g', { class: 'legend' }, svg);
    lrows.forEach((rowItems, ri) => {
      for (const [s, x0, w] of rowItems) {
        const g = svgEl('g', { transform: `translate(${m.l + x0} ${8 + ri * 16})`, class: s.hidden ? 'off' : '' }, lg);
        svgEl('rect', { x: -2, y: -1, width: w - 6, height: 15, fill: 'transparent' }, g);
        svgEl('line', { x1: 0, x2: 16, y1: 7, y2: 7, stroke: s.color, 'stroke-width': 3, 'stroke-dasharray': o.styleKey && !s.styleKey ? undefined : s.dash,
          'stroke-linecap': 'round', opacity: s.hidden ? 0.3 : 1 }, g);
        const t = svgEl('text', { x: 21, y: 11 }, g);
        t.textContent = s.name.length > 28 ? s.name.slice(0, 27) + '…' : s.name;
        if (s.styleKey) { const tk = svgEl('title', {}, g); tk.textContent = s.name; continue; }
        g.addEventListener('click', () => { s.hidden = !s.hidden; this.render(); if (this.opts.onToggle) this.opts.onToggle(s); });
        const tt = svgEl('title', {}, g); tt.textContent = s.name + ' (click to toggle)';
      }
    });

    // hover layer
    this.cross = svgEl('g', { class: 'cross-g' }, svg);
    const ov = svgEl('rect', { x: m.l, y: m.t, width: pw, height: ph, fill: 'transparent' }, svg);
    ov.addEventListener('mousemove', (ev) => {
      const b = svg.getBoundingClientRect();
      const px = (ev.clientX - b.left) * (W / b.width);
      const xd = this._invX(px);
      this._drawCursor(xd, true, ev);
      for (const cb of this.hoverCbs) cb(xd);
    });
    ov.addEventListener('mouseleave', () => { this._clearCursor(); for (const cb of this.hoverCbs) cb(null); });
    if (o.zoom) this._zoomHandlers(ov, W, H, m, pw, ph);
  }

  /** Box zoom: drag a rectangle (a mostly horizontal drag zooms x only, y stays auto); double-click resets. */
  _zoomHandlers(ov, W, H, m, pw, ph) {
    const svg = this.svg, o = this.opts;
    ov.style.cursor = 'crosshair';
    if (this.view && !this.view.auto) {   // an automatic range set by the caller is not a user zoom
      // in the bottom margin, beside the x label: inside the plot it would sit over a curve that runs near the top
      const left = !!svg.querySelector('.offscale'), wide = pw > 420;
      svgEl('text', { class: 'zoomnote', x: left ? m.l : m.l + pw, y: H - 4, 'text-anchor': left ? 'start' : 'end' }, svg).textContent = wide ? 'zoomed · double-click to reset' : 'zoomed';
    }
    const clampP = (e) => {
      const b = svg.getBoundingClientRect();
      const x = (e.clientX - b.left) * (W / b.width), y = (e.clientY - b.top) * (H / b.height);
      return [Math.min(m.l + pw, Math.max(m.l, x)), Math.min(m.t + ph, Math.max(m.t, y))];
    };
    ov.addEventListener('mousedown', (ev) => {
      if (ev.button !== 0) return;
      ev.preventDefault();
      const p0 = clampP(ev);
      const rect = svgEl('rect', { class: 'zoombox', x: p0[0], y: p0[1], width: 0, height: 0 }, svg);
      const move = (e) => {
        const p = clampP(e);
        const xOnly = Math.abs(p[1] - p0[1]) < 8;
        rect.setAttribute('x', Math.min(p0[0], p[0])); rect.setAttribute('width', Math.abs(p[0] - p0[0]));
        rect.setAttribute('y', xOnly ? m.t : Math.min(p0[1], p[1])); rect.setAttribute('height', xOnly ? ph : Math.abs(p[1] - p0[1]));
      };
      const up = (e) => {
        window.removeEventListener('mousemove', move); window.removeEventListener('mouseup', up);
        rect.remove();
        const p = clampP(e);
        const dx = Math.abs(p[0] - p0[0]), dy = Math.abs(p[1] - p0[1]);
        if (dx < 6 && dy < 6) return;
        const v = {};
        if (dx >= 6) { const a = this._invX(p0[0]), b = this._invX(p[0]); v.xmin = Math.min(a, b); v.xmax = Math.max(a, b); }
        else if (this.view) { if (finite(this.view.xmin)) v.xmin = this.view.xmin; if (finite(this.view.xmax)) v.xmax = this.view.xmax; }
        if (dy >= 8) { const a = this._invY(p0[1]), b = this._invY(p[1]); v.ymin = Math.min(a, b); v.ymax = Math.max(a, b); }
        this.setView(v).render();
        if (o.onZoom) o.onZoom(this.view);
      };
      window.addEventListener('mousemove', move); window.addEventListener('mouseup', up);
    });
    ov.addEventListener('dblclick', () => { this.setView(null).render(); if (o.onZoom) o.onZoom(null); });
  }

  _invX(px) {
    const g = this._g;
    const f = g.X0 + (px - g.m.l) / g.pw * (g.X1 - g.X0);
    return this.opts.logx ? Math.pow(10, f) : f;
  }

  _invY(py) {
    const g = this._g;
    const t = this.opts.invertY ? (py - g.m.t) / g.ph : (g.m.t + g.ph - py) / g.ph;
    const f = g.Y0 + t * (g.Y1 - g.Y0);
    return this.opts.logy ? Math.pow(10, f) : f;
  }

  _clearCursor() { if (this.cross) while (this.cross.firstChild) this.cross.removeChild(this.cross.firstChild); this.tip.hidden = true; }

  /** Show the crosshair at data x (linked cursor); null hides it. */
  showCursor(x) { if (x === null || x === undefined) this._clearCursor(); else this._drawCursor(x, false); }

  _drawCursor(xd, withTip, ev) {
    const g = this._g; if (!g) return;
    this._clearCursor();
    const o = this.opts;
    const px = g.sx(xd);
    if (!(px >= g.m.l && px <= g.m.l + g.pw)) return;
    svgEl('line', { class: 'cross', x1: px, x2: px, y1: g.m.t, y2: g.m.t + g.ph }, this.cross);
    const rows = [];
    for (const s of this.series) {
      if (s.hidden) continue;
      let best = -1, bd = Infinity;
      const n = Math.min(s.x.length, s.y.length);
      for (let i = 0; i < n; i++) {
        if (!this._ok(s.x[i], o.logx) || !this._ok(s.y[i], o.logy)) continue;
        const d = Math.abs(g.sx(s.x[i]) - px);
        if (d < bd) { bd = d; best = i; }
      }
      if (best < 0 || bd > 30) continue;
      const cy = g.sy(s.y[best]);
      if (cy >= g.m.t - 2 && cy <= g.m.t + g.ph + 2) {
        svgEl('circle', { cx: g.sx(s.x[best]), cy, r: 4, fill: s.color, stroke: '#fbfaf6', 'stroke-width': 2 }, this.cross);
      }
      rows.push([s, s.x[best], s.y[best]]);
    }
    if (!withTip || !rows.length) { this.tip.hidden = true; return; }
    const xl = o.xlabel ? o.xlabel.split(' [')[0] : 'x';
    // Q85: the head is the sample's x when every series has its point at the same x (one x per tooltip), else the cursor's
    const x0 = rows[0][1], oneX = rows.every((r) => Math.abs(r[1] - x0) <= 1e-9 * Math.max(1, Math.abs(x0)));
    const xh = oneX ? x0 : xd;
    let html = o.xcats ? `<b>${esc(xl)}: ${esc(o.xcats[Math.round(xh)] ?? '')}</b>` : `<b>${xl} = ${fmt(xh, 5)}</b>`;
    for (const [s, x, y] of rows.slice(0, 14)) {
      // (B48) the nearest point of a series on another x grid says its own x in words, and a long name is cut with "…"
      const xs = !oneX && Math.abs(x - xd) > Math.abs(xd) * 0.01 + 1e-12 ? ` (at ${xl} = ${fmt(x, 4)})` : '';
      const nm = String(s.name), nms = nm.length > 40 ? `${nm.slice(0, 39)}…` : nm;
      html += `<br><span class="k" style="background:${s.color}"></span>${s.nameless ? '' : `${esc(nms)}: `}${fmt(y, 5)}${o.yunit ? ` ${esc(o.yunit)}` : ''}${xs}`;
    }
    if (rows.length > 14) html += `<br>… ${rows.length - 14} more`;
    this.tip.innerHTML = html;
    this.tip.hidden = false;
    const bb = this.box.getBoundingClientRect();
    const sb = this.svg.getBoundingClientRect();
    const scale = sb.width / g.W;
    let left = sb.left - bb.left + px * scale + 14;
    const tw = this.tip.offsetWidth;
    if (left + tw > bb.width - 4) left = sb.left - bb.left + px * scale - tw - 14;
    const top = ev ? Math.max(4, Math.min(ev.clientY - bb.top - 20, bb.height - this.tip.offsetHeight - 4)) : 10;
    this.tip.style.left = `${Math.max(2, left)}px`;
    this.tip.style.top = `${top}px`;
  }
}

/** Link the crosshairs of several plots (same x quantity). */
export function linkPlots(plots) {
  for (const p of plots) p.onHover((x) => { for (const q of plots) if (q !== p) q.showCursor(x); });
}
