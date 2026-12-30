// FLAAP Studio tutorial decks: shared house style (the user-edited AGARD 445.6 M 0.499 v3 deck).
// Slide set: title "FLAAP example & validation #N" -> 필요한 입력 -> input-file slide -> GUI steps "1 Job" ...
// "7 Run" -> "8 Results: ..." -> one comparison slide (reference grey vs FLAAP green). No catalog, no analysis slide.
// Callout coordinates are render pixels of the slide exported at 1600 x 900 (120 px per inch).
const path = require("path");
const fs = require("fs");
const pptxgen = require("pptxgenjs");
const SKILL = "C:/Users/Lee/.claude/skills/synced/7b680b7d-299e-4901-b0f3-68253bb94d4f_41ebe329-e057-435b-8575-470d21ea1adf/pptx";
const { applyTheme } = require(SKILL + "/scripts/apply_theme.js");

const FONT = "Malgun Gothic";
const MONO = "Consolas";
const INK = "1F2933", MUTED = "6B7280", LINE = "D5D9DE", PANEL = "F3F4F6";
const GREEN = "0F5C4D";   // FLAAP bars, table headers
const ORANGE = "D9480F";  // callouts, arrows, highlights
const GREY = "8A94A0";    // reference bars
const P = 120;
const IMG = { x: 1.215, y: 1.1, w: 10.9, h: 6.13 };

const THEME = {
  name: "FLAAP Tutorial",
  headFontFace: FONT, bodyFontFace: FONT,
  colors: { dk1: INK, lt1: "FFFFFF", dk2: GREEN, lt2: PANEL, accent1: ORANGE, accent2: GREEN, accent3: GREY,
            accent4: "475569", accent5: "B45309", accent6: "2563EB", hlink: GREEN, folHlink: MUTED },
};

// approximate width in render px of a string set in Malgun Gothic 12 pt
function tw(str) {
  let w = 0;
  for (const ch of str) {
    const c = ch.codePointAt(0);
    if (c >= 0xac00 && c <= 0xd7a3) w += 20;
    else if (ch === " ") w += 6;
    else if (/[0-9A-Z]/.test(ch)) w += 11;
    else if (ch === "m" || ch === "w") w += 13;
    else if (/[a-z]/.test(ch)) w += 8.7;
    else if (".,:;·()'\"/|".includes(ch)) w += 5;
    else w += 12;
  }
  return w;
}

function deck(opts) {
  // opts: { title (pptx metadata), shots (folder of NN_name.png) }
  const pres = new pptxgen();
  pres.layout = "LAYOUT_WIDE";
  pres.theme = { headFontFace: FONT, bodyFontFace: FONT };
  pres.title = opts.title;
  pres.defineSlideMaster({
    title: "TUT",
    background: { color: "FFFFFF" },
    objects: [
      { placeholder: { options: { name: "title", type: "title", x: 0.5, y: 0.28, w: 12.3, h: 0.7, fontFace: FONT,
          fontSize: 24, bold: true, color: INK, align: "left", valign: "middle", margin: 0 }, text: "" } },
    ],
    slideNumber: { x: 12.45, y: 7.1, w: 0.5, h: 0.25, fontFace: FONT, fontSize: 10, color: MUTED, align: "right" },
  });
  let section = null;

  const D = { pres, FONT, MONO, INK, MUTED, LINE, PANEL, GREEN, ORANGE, GREY, P };

  D.section = (t) => { section = t; pres.addSection({ title: t }); };
  D.slide = (title) => {
    const s = pres.addSlide({ masterName: "TUT", sectionTitle: section });
    if (title) s.addText(title, { placeholder: "title" });
    return s;
  };
  D.shot = (s, name) => {
    const f = path.join(opts.shots, name + ".png");
    if (!fs.existsSync(f)) throw new Error("missing screenshot " + f);
    s.addImage({ path: f, x: IMG.x, y: IMG.y, w: IMG.w, h: IMG.h, altText: "Studio 화면 " + name });
  };
  // screenshot coordinates (pixels of the 2880 x 1620 PNG) -> render px of the slide
  D.X = (x) => IMG.x * P + x * IMG.w * P / 2880;
  D.Y = (y) => IMG.y * P + y * IMG.h * P / 1620;
  D.pt = (x, y) => [D.X(x), D.Y(y)];
  // highlight a screenshot rectangle given in PNG pixels
  D.box = (s, x1, y1, x2, y2) => D.hl(s, D.X(x1), D.Y(y1), D.X(x2), D.Y(y2));
  D.hl = (s, x1, y1, x2, y2) => s.addShape(pres.ShapeType.rect, { x: x1 / P, y: y1 / P, w: (x2 - x1) / P,
    h: (y2 - y1) / P, fill: { type: "none" }, line: { color: ORANGE, width: 2 } });
  D.arrow = (s, x1, y1, x2, y2) => {
    const x = Math.min(x1, x2), y = Math.min(y1, y2);
    s.addShape(pres.ShapeType.line, { x: x / P, y: y / P, w: Math.abs(x2 - x1) / P, h: Math.abs(y2 - y1) / P,
      flipH: x2 < x1, flipV: y2 < y1, line: { color: ORANGE, width: 2, endArrowType: "triangle" } });
  };
  // numbered callout, one line per row; x may be {right: px}; to = arrow target; from = "right" | [x, y]
  D.note = (s, n, lines, x, y, to, from) => {
    const L = Array.isArray(lines) ? lines : [lines];
    const pre = n + "  ";
    const w = Math.max(...L.map((t, i) => tw((i === 0 ? pre : "") + t))) * 1.15 + 22;
    if (typeof x === "object") x = x.right - w;
    const h = L.length * 27 + 12;
    const runs = [{ text: pre, options: { bold: true, color: ORANGE } }];
    L.forEach((t, i) => runs.push({ text: t, options: i < L.length - 1 ? { breakLine: true } : {} }));
    s.addText(runs, { x: x / P, y: y / P, w: w / P, h: h / P, shape: pres.ShapeType.rect, fill: { color: "FFFFFF" },
      line: { color: ORANGE, width: 1.5 }, fontFace: FONT, fontSize: 12, color: INK, margin: 4,
      valign: "middle", isTextBox: true });
    if (!to) return;
    const [X2, Y2] = to;
    if (from === "right") from = [x + w, y + h / 2];
    if (from) { D.arrow(s, from[0], from[1], X2, Y2); return; }
    const cx = x + w / 2, cy = y + h / 2, dx = X2 - cx, dy = Y2 - cy;
    const k = Math.min(dx !== 0 ? (w / 2) / Math.abs(dx) : 1e9, dy !== 0 ? (h / 2) / Math.abs(dy) : 1e9);
    D.arrow(s, cx + dx * k, cy + dy * k, X2, Y2);
  };
  // GUI step slide: title, screenshot, then the callouts drawn by fn(s)
  D.gui = (title, shotName, fn) => { const s = D.slide(title); D.shot(s, shotName); if (fn) fn(s); return s; };

  // 1. title slide: "FLAAP example & validation #N" + three lines (analysis type:, case @ condition, method)
  D.title = (n, lines) => {
    D.section("시작");
    const s = pres.addSlide({ masterName: "TUT", sectionTitle: section });
    s.addText("FLAAP example & validation #" + n, { x: 0.8, y: 2.3, w: 11.7, h: 1.0, fontFace: FONT, fontSize: 40,
      bold: true, color: INK, margin: 0, isTextBox: true });
    s.addText(lines.map((t, i) => ({ text: t, options: i < lines.length - 1 ? { breakLine: true } : {} })),
      { x: 0.8, y: 3.84, w: 11.7, h: 2.06, fontFace: FONT, fontSize: 24, color: INK, margin: 0, valign: "top",
        lineSpacingMultiple: 1.5, isTextBox: true });
    return s;
  };

  // 2. inputs table. rows: [what, value, where]; value may be a string or {file, text}
  D.inputs = (rows, opts2) => {
    const s = D.slide("필요한 입력");
    const H = (t) => ({ text: t, options: { bold: true, color: "FFFFFF", fill: { color: GREEN }, fontFace: FONT, fontSize: 14 } });
    const C = (t) => ({ text: t, options: { fontFace: FONT, fontSize: 14, color: INK } });
    const V = (v) => {
      if (typeof v === "string") return C(v);
      const runs = [];
      (Array.isArray(v.file) ? v.file : [v.file]).forEach((f) =>
        runs.push({ text: f, options: { fontFace: MONO, fontSize: 14, bold: true, color: INK, breakLine: true } }));
      runs.push({ text: v.text, options: { fontFace: FONT, fontSize: 14, color: MUTED } });
      return { text: runs, options: {} };
    };
    const body = rows.map((r) => [C(r[0]), V(r[1]), C(r[2])]);
    s.addTable([[H("무엇"), H("값"), H("Studio에서 넣는 곳")], ...body], { x: 0.5, y: 1.25, w: 12.33,
      colW: [1.7, 7.0, 3.63], border: { type: "solid", color: LINE, pt: 0.75 },
      rowH: [0.42, ...(opts2.rowH || rows.map(() => 0.7))], valign: "middle", margin: [0.05, 0.1, 0.05, 0.1] });
    if (opts2.note) s.addText(opts2.note, { x: 0.5, y: opts2.noteY || 5.85, w: 12.33, h: 0.6, fontFace: FONT,
      fontSize: 14, color: MUTED, margin: 0, valign: "top", isTextBox: true });
    s.addText([
      { text: "같은 값을 config 파일 한 장(input 폴더의 ", options: {} },
      { text: opts2.cfg, options: { fontFace: MONO } },
      { text: ")으로도 줄 수 있습니다.", options: {} },
    ], { x: 0.5, y: 6.5, w: 12.33, h: 0.4, fontFace: FONT, fontSize: 14, color: MUTED, margin: 0, isTextBox: true });
    return s;
  };

  // 3. input-file slide: code panel left, notes right. items: [[head, body], ...]
  D.fileSlide = (title, code, items, foot, codeSize) => {
    const s = D.slide(title);
    s.addText(code, { x: 0.5, y: 1.2, w: 7.3, h: 5.75, shape: pres.ShapeType.rect, fill: { color: PANEL },
      line: { color: LINE, width: 0.75 }, fontFace: MONO, fontSize: codeSize || 13, color: INK, valign: "top",
      margin: [10, 12, 10, 12], isTextBox: true });
    const step = Math.min(1.25, 5.0 / items.length);
    items.forEach(([head, body], i) => {
      const y = 1.3 + i * step;
      s.addText(head, { x: 8.2, y, w: 4.6, h: 0.35, fontFace: MONO, fontSize: 15, bold: true, color: ORANGE,
        margin: 0, isTextBox: true });
      s.addText(body, { x: 8.2, y: y + 0.4, w: 4.6, h: step - 0.45, fontFace: FONT, fontSize: 14, color: INK,
        margin: 0, valign: "top", isTextBox: true });
    });
    if (foot) s.addText(foot, { x: 8.2, y: 6.3, w: 4.6, h: 0.6, fontFace: FONT, fontSize: 12, color: MUTED,
      margin: 0, valign: "top", isTextBox: true });
    return s;
  };

  // last: comparison. c = { title, refName, charts: [{title, ref, flaap, max, fmt, delta}], source }
  D.compare = (c) => {
    D.section("기준값과 비교");
    const s = D.slide(c.title);
    const n = c.charts.length;
    const xs = n === 1 ? [3.75] : n === 2 ? [0.6, 6.9] : n === 3 ? [0.4, 4.6, 8.8] : [0.3, 3.5, 6.7, 9.9];
    const W = n === 4 ? 3.1 : n === 3 ? 4.1 : 5.7;
    c.charts.forEach((ch, i) => {
      s.addChart(pres.charts.BAR, [{ name: ch.title, labels: [c.refName, "FLAAP"], values: [ch.ref, ch.flaap] }],
        { x: xs[i], y: 1.3, w: W, h: 4.3, barDir: "col", barGapWidthPct: 70, chartColors: [GREY, GREEN],
          showTitle: true, title: ch.title, titleFontFace: "+mn-lt", titleFontSize: 16, titleColor: INK,
          showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: ch.fmt || "0.00",
          dataLabelFontFace: "+mn-lt", dataLabelFontSize: n === 4 ? 12 : 16, dataLabelColor: INK, showLegend: false,
          catAxisLabelFontFace: "+mn-lt", catAxisLabelFontSize: 14, catAxisLabelColor: INK,
          valAxisLabelFontFace: "+mn-lt", valAxisLabelFontSize: 12, valAxisLabelColor: MUTED,
          valAxisMinVal: ch.min || 0, valAxisMaxVal: ch.max, valAxisMajorUnit: (ch.max - (ch.min || 0)) / 5,
          valGridLine: { color: "E5E7EB", size: 0.75 }, catGridLine: { style: "none" }, valAxisLineShow: false });
      s.addText(ch.delta, { x: xs[i], y: 5.7, w: W, h: 0.4, fontFace: FONT, fontSize: n >= 3 ? 13 : 15, bold: true,
        color: INK, align: "center", margin: 0, isTextBox: true });
    });
    s.addText(c.source, { x: 0.6, y: 6.35, w: 12.0, h: 0.7, fontFace: FONT, fontSize: 12, color: MUTED, margin: 0,
      valign: "top", isTextBox: true });
    return s;
  };

  // last, several cases: one clustered bar chart per quantity, the cases side by side.
  // c = { title, refName, otherName?, charts: [{title, labels, ref:[], flaap:[], other?:[], max, min?, fmt, delta}], source }
  // other = a second reference (another code / the paper's own analysis), drawn light grey between the two (otherColor: another colour, e.g. a
  // second FLAAP variant; flaapName: legend name of the green series, default "FLAAP").
  D.compareGroups = (c) => {
    D.section("기준값과 비교");
    const s = D.slide(c.title);
    const n = c.charts.length;
    const xs = n === 1 ? [1.2] : [0.4, 6.75];
    const W = n === 1 ? 10.9 : 6.15;
    c.charts.forEach((ch, i) => {
      const data = [{ name: c.refName, labels: ch.labels, values: ch.ref }];
      const cols = [GREY];
      if (ch.other) { data.push({ name: c.otherName, labels: ch.labels, values: ch.other }); cols.push(c.otherColor || "C9CED6"); }
      data.push({ name: c.flaapName || "FLAAP", labels: ch.labels, values: ch.flaap }); cols.push(GREEN);
      s.addChart(pres.charts.BAR, data,
        { x: xs[i], y: 1.25, w: W, h: 4.45, barDir: "col", barGapWidthPct: 60, barGrouping: "clustered", chartColors: cols,
          showTitle: true, title: ch.title, titleFontFace: "+mn-lt", titleFontSize: 16, titleColor: INK,
          showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: ch.fmt || "0.00",
          dataLabelFontFace: "+mn-lt", dataLabelFontSize: data.length > 2 ? 11 : 13, dataLabelColor: INK,
          showLegend: true, legendPos: "b", legendFontFace: "+mn-lt", legendFontSize: 13, legendColor: INK,
          catAxisLabelFontFace: "+mn-lt", catAxisLabelFontSize: 13, catAxisLabelColor: INK,
          valAxisLabelFontFace: "+mn-lt", valAxisLabelFontSize: 12, valAxisLabelColor: MUTED,
          valAxisMinVal: ch.min || 0, valAxisMaxVal: ch.max, valAxisMajorUnit: (ch.max - (ch.min || 0)) / 5,
          valGridLine: { color: "E5E7EB", size: 0.75 }, catGridLine: { style: "none" }, valAxisLineShow: false });
      s.addText(ch.delta, { x: xs[i], y: 5.75, w: W, h: 0.5, fontFace: FONT, fontSize: 13, bold: true,
        color: INK, align: "center", valign: "top", margin: 0, isTextBox: true });
    });
    s.addText(c.source, { x: 0.6, y: 6.35, w: 12.0, h: 0.75, fontFace: FONT, fontSize: 12, color: MUTED, margin: 0,
      valign: "top", isTextBox: true });
    return s;
  };

  D.write = async (out) => {
    fs.mkdirSync(path.dirname(out), { recursive: true });
    await pres.writeFile({ fileName: out });
    await applyTheme(out, THEME);
    console.log("wrote", out);
  };
  // FLAAP - reference in percent, one decimal, with sign
  D.pct = (ref, val) => { const p = (val / ref - 1) * 100; return (p >= 0 ? "+" : "−") + Math.abs(p).toFixed(Math.abs(p) < 0.1 ? 2 : 1) + "%"; };
  return D;
}

module.exports = { deck, tw };
