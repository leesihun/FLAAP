// "차이가 나는 이유" slide for the FLAAP tutorial decks (added 2026-12-16, ppt_a).
// Use after the comparison slide when a compared value is off by more than about 5 %.
//   const { addCauses } = require("../../_tutorial/deck_causes.js");
//   addCauses(D, [["항목", "-6.3 %", "이유 (짧게)", "candidate"], ...], "각주");
// status: confirmed -> 확인됨, candidate -> 유력한 후보, unknown -> 모름. 3 to 5 rows.
const { tw } = require("./deck_lib.js");
const STATUS = { confirmed: "확인됨", candidate: "유력한 후보", unknown: "모름" };

function addCauses(D, rows, foot) {
  D.section("기준값과 비교");
  const s = D.slide("차이가 나는 이유");
  const H = (t) => ({ text: t, options: { bold: true, color: "FFFFFF", fill: { color: D.GREEN }, fontFace: D.FONT,
    fontSize: 14, align: "left" } });
  const C = (t, o) => ({ text: t, options: Object.assign({ fontFace: D.FONT, fontSize: 13, color: D.INK }, o || {}) });
  const body = rows.map((r) => [
    C(r[0], { bold: true }),
    C(r[1], { bold: true, color: D.ORANGE }),
    C(r[2]),
    C(STATUS[r[3]] || r[3], { bold: true, color: r[3] === "confirmed" ? D.GREEN : r[3] === "candidate" ? "B45309" : D.MUTED }),
  ]);
  const rowH = rows.map((r) => Math.max(0.8, 0.3 + 0.27 * Math.ceil((tw(r[2]) * 13 / 12) / 800)));
  s.addTable([[H("항목"), H("차이"), H("이유"), H("확인 정도")], ...body], { x: 0.5, y: 1.2, w: 12.33,
    colW: [2.7, 1.3, 7.0, 1.33], border: { type: "solid", color: D.LINE, pt: 0.75 }, rowH: [0.42, ...rowH],
    valign: "middle", margin: [0.05, 0.1, 0.05, 0.1] });
  if (foot) s.addText(foot, { x: 0.5, y: 6.45, w: 12.33, h: 0.6, fontFace: D.FONT, fontSize: 12, color: D.MUTED,
    margin: 0, valign: "top", isTextBox: true });
  return s;
}

module.exports = { addCauses };
