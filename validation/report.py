"""Write the validation report from the case folders.

    python -X utf8 validation/report.py            # validation/REPORT.md, validation/README.md
    python -X utf8 validation/report.py --check    # only check the case.txt files, write nothing

Nothing is computed here.  Every case folder ``validation/<NN>_*`` carries a ``case.txt`` (config grammar) with the
compared numbers (``table compare``) and the explanation of each gap (``table causes``); this script checks them and
puts them together by the *capability* that is validated.  ``validation/open_items.txt`` (``table gaps``) lists what
has no external reference yet.  The white paper (docs/whitepaper/build_whitepaper.py) renders chapter 4 from REPORT.md.

Reference levels, in order of priority: experiment, other independent code, analytic.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from flaap.io.results_txt import parse_txt  # noqa: E402

# chapter key -> (title, what is validated); a case goes to the first chapter that accepts it
CHAPTERS = (
    ("modal", "구조 고유진동과 시험 모드 상관", lambda c: c["analysis"] == "modal"),
    ("flutter_sub", "선형 공력 플러터 (아음속)", lambda c: c["analysis"] == "flutter" and c["regime"] == "subsonic"),
    ("flutter_tran", "천음속 플러터", lambda c: c["analysis"] == "flutter" and c["regime"] == "transonic"),
    ("flutter_sup", "초음속 플러터", lambda c: c["analysis"] == "flutter" and c["regime"] == "supersonic"),
    ("unsteady", "비정상 공력", lambda c: c["analysis"] == "unsteady_aero"),
    ("steady", "정상 공력 압력", lambda c: c["analysis"] == "steady_aero"),
    ("gust", "돌풍 응답과 돌풍 하중", lambda c: c["analysis"] == "gust"),
    ("maneuver", "기동 하중", lambda c: c["analysis"] == "maneuver"),
    ("transient", "과도 응답과 주파수 응답", lambda c: c["analysis"] in ("transient", "frequency_response")),
    ("trim", "정적 공탄성 트림과 정적 응답", lambda c: c["analysis"] in ("trim", "aero")),
    ("divergence", "정적 발산", lambda c: c["analysis"] == "divergence"),
    ("reversal", "조종면 효율과 역전", lambda c: c["analysis"] == "reversal"),
    ("ase", "공탄성 제어 (ASE)", lambda c: c["analysis"] == "ase"),
    ("freeplay", "유격 LCO", lambda c: c["analysis"] == "freeplay"),
    ("whirl", "Whirl flutter", lambda c: c["analysis"] == "whirl"),
)
LEVEL = {"experiment": "1순위 실험", "other code": "2순위 타 해석", "analytic": "3순위 해석해", "none": "기준 없음"}
GRADE = {"good": "일치", "usable": "대체로 일치", "limited": "차이 큼 또는 일부만 비교", "not comparable": "비교 불가"}
STATUS = {"confirmed": "확인됨", "candidate": "유력한 후보", "unknown": "모름"}
COMPLEXITY = {"simple": "단순", "complex": "복합 형상"}
REGIME = {"subsonic": "아음속", "transonic": "천음속", "supersonic": "초음속", "-": "-"}
REQUIRED = ("number", "folder", "capability", "analysis", "regime", "complexity", "level", "reference", "config",
            "grade", "headline")


def _text(v) -> str:
    """A text value; the config grammar splits an unquoted value at its commas."""
    return ", ".join(str(x) for x in v) if isinstance(v, list) else str(v)


def _rows(tab) -> list[dict]:
    return [dict(zip(tab["columns"], r)) for r in tab["rows"]] if tab else []


def _num(x) -> str:
    return "-" if x is None else (f"{x:.5g}" if isinstance(x, (int, float)) else str(x))


def _pct(x) -> str:
    return f"{x:+.1f} %" if isinstance(x, (int, float)) else "-"


def load_case(folder: Path) -> tuple[dict | None, list[str]]:
    """(case, problems) of one folder."""
    path = folder / "case.txt"
    if not path.exists():
        return None, ["case.txt 없음"]
    p = parse_txt(path.read_text(encoding="utf-8"))
    v, bad = p["values"], []
    c = {k: (v[k] if k == "number" else _text(v[k])) for k in v if not isinstance(v[k], dict)}
    bad += [f"key '{k}' 없음" for k in REQUIRED if k not in c]
    if bad:
        return None, bad
    c["compare"] = _rows(p["tables"].get("compare"))
    c["causes"] = _rows(p["tables"].get("causes"))
    if c["folder"] != folder.name:
        bad.append(f"folder '{c['folder']}' 가 폴더 이름과 다름")
    for k, allowed in (("level", LEVEL), ("grade", GRADE), ("complexity", COMPLEXITY), ("regime", REGIME)):
        if c[k] not in allowed:
            bad.append(f"{k} '{c[k]}' 는 {', '.join(allowed)} 중 하나여야 함")
    for k in ("config", "deck", "figure"):
        if c.get(k) and not (folder / c[k]).exists():
            bad.append(f"{k} 파일 없음: {c[k]}")
    if not (folder / "README.md").exists():
        bad.append("README.md 없음")
    worst = 0.0
    for r in c["compare"]:
        a, b, d = r.get("flaap"), r.get("reference"), r.get("diff_pct")
        if not isinstance(d, (int, float)):
            continue
        worst = max(worst, abs(d))
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and b:
            e = 100.0 * (a - b) / abs(b) if b < 0 else 100.0 * (a / b - 1.0)
            if abs(e - d) > max(0.3, 0.02 * abs(d)) and abs(-e - d) > max(0.3, 0.02 * abs(d)):
                bad.append(f"'{r.get('quantity')}' / '{r.get('condition')}': diff_pct {d} 이지만 계산하면 {e:.2f}")
    if worst > 5.5 and not c["causes"]:
        bad.append(f"최대 차이 {worst:.1f} % 인데 table causes 가 없음")
    if worst > 5.5 and c["grade"] == "good":
        bad.append(f"grade good 이지만 최대 차이가 {worst:.1f} %")
    for r in c["causes"]:
        if r.get("status") not in STATUS:
            bad.append(f"causes '{r.get('item')}': status '{r.get('status')}'")
    c["worst"], c["path"] = worst, folder
    return c, bad


def load_cases():
    cases, problems = [], {}
    # NN_<name>; a category whose ten numbers are used continues with three digits (110, 111, ... for flutter)
    folders = [f for f in HERE.iterdir() if re.match(r"\d{2,3}_", f.name)]
    for folder in sorted(folders, key=lambda f: int(f.name.split("_")[0])):
        if not folder.is_dir() or re.match(r"9\d_", folder.name):     # 90, 91: capability demos without a reference
            continue
        c, bad = load_case(folder)
        if c:
            cases.append(c)
        if bad:
            problems[folder.name] = bad
    return cases, problems


def load_gaps() -> list[dict]:
    path = HERE / "open_items.txt"
    return _rows(parse_txt(path.read_text(encoding="utf-8"))["tables"].get("gaps")) if path.exists() else []


def _cell(x) -> str:
    return str(x).replace("|", "\\|").replace("\n", " ")


def md_table(head, rows) -> list[str]:
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + \
           ["| " + " | ".join(_cell(x) for x in r) + " |" for r in rows] + [""]


def _name(c) -> str:
    return f"#{int(c['number'])}"


def case_section(c, chap: int, k: int) -> list[str]:
    s = [f"### {chap}.{k} [{LEVEL[c['level']]}] {c['capability']} ({_name(c)})", "",
         f"{c['headline']}", "",
         f"- 기준 자료: {c['reference']}",
         f"- 조건: {REGIME[c['regime']]}, {COMPLEXITY[c['complexity']]}. 판정: **{GRADE[c['grade']]}**",
         f"- 입력과 결과: `validation/{c['folder']}/` (설정 `{c['config']}`)", ""]
    if c["compare"]:
        src = list(dict.fromkeys(str(r.get("source")) for r in c["compare"]))
        one = len(src) == 1                              # the same source for every row: one line instead of a column
        s += md_table(["항목", "조건", "단위", "FLAAP", "기준", "차이"] + ([] if one else ["기준 출처"]),
                      [[r.get("quantity"), r.get("condition"), r.get("unit"), _num(r.get("flaap")), _num(r.get("reference")),
                        _pct(r.get("diff_pct"))] + ([] if one else [r.get("source")]) for r in c["compare"]])
        if one:
            s += [f"기준값 출처: {src[0]}", ""]
    if c["causes"]:
        s += ["**차이가 나는 이유**", ""]
        s += md_table(["항목", "차이", "이유", "확인 정도"],
                      [[r.get("item"), r.get("gap"), r.get("cause"), STATUS.get(r.get("status"), r.get("status"))]
                       for r in c["causes"]])
    if c.get("figure"):
        s += [f"![{c['capability']}]({c['folder']}/{c['figure']})", ""]
    return s


def chapter(n, title, cases) -> list[str]:
    s = [f"## {n}. {title}", "", f"**검증 대상:** {'; '.join(dict.fromkeys(c['capability'] for c in cases))}", ""]
    col = {}
    for lv in ("experiment", "other code", "analytic"):
        refs = [f"{_name(c)} {c['reference']}" for c in cases if c["level"] == lv]
        col[lv] = f"{len(refs)}건" if refs else "없음"
        s.append(f"- **{LEVEL[lv]}** — {'; '.join(refs) if refs else '없음'}")
    count = {g: [_name(c) for c in cases if c["grade"] == g] for g in GRADE}
    verdict = ", ".join(f"{GRADE[g]} {len(x)}건 ({', '.join(x)})" for g, x in count.items() if x)
    s += ["", f"**판정:** {verdict}", "",
          f"<!-- summary | {title} | {col['experiment']} | {col['other code']} | {col['analytic']} | {verdict} -->", ""]
    for k, c in enumerate(cases, 1):
        s += case_section(c, n, k)
    return s


def overview(cases) -> list[str]:
    return md_table(["#", "검증 기능", "구분", "기준", "대표 결과", "판정"],
                    [[int(c["number"]), c["capability"], f"{REGIME[c['regime']]}, {COMPLEXITY[c['complexity']]}",
                      LEVEL[c["level"]][4:] if c["level"] != "none" else "없음", c["headline"], GRADE[c["grade"]]]
                     for c in cases])


def cause_table(cases) -> list[str]:
    rows = []
    for st in STATUS:
        rows += [[_name(c), r.get("item"), r.get("gap"), r.get("cause"), STATUS[st]]
                 for c in cases for r in c["causes"] if r.get("status") == st]
    return md_table(["사례", "항목", "차이", "이유", "확인 정도"], rows)


def gap_table(gaps) -> list[str]:
    return md_table(["기능", "현재 상태", "이유", "필요한 자료"],
                    [[g.get("capability"), g.get("state"), g.get("reason"), g.get("needed")] for g in gaps])


def build(cases, gaps):
    order, used = [], set()
    for key, title, accept in CHAPTERS:
        cs = [c for c in cases if c["folder"] not in used and accept(c)]
        used |= {c["folder"] for c in cs}
        if cs:
            order.append((title, cs))
    rest = [c["folder"] for c in cases if c["folder"] not in used]
    if rest:
        raise SystemExit("어느 장에도 들어가지 않는 사례: " + ", ".join(rest))
    cases = [c for _t, cs in order for c in cs]
    n_lv = {lv: sum(c["level"] == lv for c in cases) for lv in LEVEL}
    n_gr = {g: sum(c["grade"] == g for c in cases) for g in GRADE}
    total = (f"사례 {len(cases)}건: 실험 비교 {n_lv['experiment']}건, 다른 해석 코드 비교 {n_lv['other code']}건, "
             f"해석해 비교 {n_lv['analytic']}건. 판정: " + ", ".join(f"{GRADE[g]} {n}건" for g, n in n_gr.items() if n) + ".")
    rule = ("판정 기준: 일치 = 대표값이 모두 5 % 안, 대체로 일치 = 15 % 안이고 경향이 같음, 그 밖은 차이 큼 또는 일부만 비교.")
    rep = ["# FLAAP 검증 보고서", "",
           "`python -X utf8 validation/report.py`가 사례 폴더의 `case.txt`에서 만든다. 직접 고치지 않는다.", "",
           "장의 제목은 검증한 해석 기능이다. 기준은 실험, 다른 해석 코드, 해석해 순으로 우선한다. "
           "차이는 (FLAAP − 기준) / 기준이다. 약 5 %를 넘는 차이에는 이유와 확인 정도를 적는다.", "",
           total, "", rule, "", "## 요약", ""] + overview(cases)
    for n, (title, cs) in enumerate(order, 1):
        rep += chapter(n, title, cs)
    n = len(order) + 1
    rep += [f"## {n}. 기준과 맞지 않는 항목과 이유", ""] + cause_table(cases)
    if gaps:
        rep += [f"## {n + 1}. 외부 기준이 아직 없거나 부족한 기능", ""] + gap_table(gaps)
    read = ["# FLAAP validation", "",
            "사례마다 폴더 하나이다. 폴더에는 입력 파일(`input/`), 결과(`output/`), 설명(`README.md`), 비교표(`case.txt`), "
            "사용 예제 PPT가 있다. 수치와 차이의 이유는 [REPORT.md](REPORT.md)에 있다.", "",
            total, "", rule, "", "## 사례", ""]
    read += md_table(["#", "검증 기능", "기준", "판정", "설명", "PPT"],
                     [[int(c["number"]), c["capability"], LEVEL[c["level"]], GRADE[c["grade"]],
                       f"[README]({c['folder']}/README.md)",
                       f"[PPT]({c['folder']}/{c['deck']})" if c.get("deck") else "-"] for c in cases])
    if gaps:
        read += ["## 외부 기준이 없거나 부족한 기능", ""] + gap_table(gaps)
    read += ["## 다시 만들기", "", "```", "python FLAAP_main.py --config validation/<사례>/input/<설정>.txt   # 사례 실행",
             "python -X utf8 validation/report.py                                # 이 표와 REPORT.md", "```", "",
             "번호 앞자리: 1 플러터와 비정상 공력, 2 돌풍, 3 기동, 4 트림과 정적 응답, 5 발산과 역전, 6 ASE, 7 유격, 8 whirl, "
             "9 기능 예제(비교 기준 없음).",
             "`research/`에는 기준 자료 조사와 작업 기록이 있다. 날짜가 붙은 폴더는 이전 작업의 기록이며 현재 검증 목록이 아니다.", ""]
    return "\n".join(rep), "\n".join(read), order


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    cases, problems = load_cases()
    for name, bad in problems.items():
        for b in bad:
            print(f"{name}: {b}")
    print(f"{len(cases)} cases read, {sum(map(len, problems.values()))} problems")
    if "--check" in argv:
        return 1 if problems else 0
    rep, read, _order = build(cases, load_gaps())
    (HERE / "REPORT.md").write_text(rep, encoding="utf-8")
    (HERE / "README.md").write_text(read, encoding="utf-8")
    print("wrote", HERE / "REPORT.md", "and README.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
