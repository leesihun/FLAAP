"""Build the Korean step-by-step guide from docs/gui_walkthrough/**/steps.json.

    python tools/gui_doc.py            # -> docs/gui_walkthrough/README.md + index.html

The screenshots and steps.json are produced by ``tools/gui_cases/run_case.py`` (Playwright drives Studio).
The static sections (GUI fixes made while walking, known gaps) live in ``EXTRA`` below.
"""
from __future__ import annotations

import html
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "docs", "gui_walkthrough")

# validation capability groups (CLAUDE.md: titled by capability, test case is a sub-item); order = REPORT.md order
GROUPS = [
    ("fe_structures", "FE 구조 모델 (고유진동)"),
    ("agard445", "AGARD 445.6 / 선형 DLM / TSD / Mach box"),
    ("goland", "Goland 날개: 플러터, 발산, 거스트, 프리플레이, GLA"),
    ("legacy_fortran", "원본 Fortran 호환"),
    ("naca0012_tsd", "양력 TSD 평균류"),
    ("supersonic", "초음속 piston theory"),
    ("vlm_uvlm", "VLM / UVLM"),
    ("typical_section", "프리플레이 LCO / ASE (전형 단면)"),
    ("icas_pitch_plunge", "개루프 플러터 속도: 피치-플런지 풍동 모델 (ASE 경로, 단면 파라미터 직접 입력)"),
    ("maewing2", "전기체 자유비행 PK 플러터 (강체 모드 포함, Nastran 모달 기저 + DLM)"),
    ("nasa_tp1685", "판 FE + DLM (NASA TP-1685)"),
    ("demo_aircraft", "자유 비행 항공기 트림 / 기동"),
    ("wing_body", "날개-동체 비정상 패널법 (ZONA6형) 플러터"),
    ("propeller_whirl", "프로펠러·로터 whirl flutter"),
]

FIXES = [
    ("내장 plant 선택 (freeplay / ase)",
     "프리플레이·ASE 경로는 구조 파일이 아니라 내장 plant(`section`, `goland_flap`)를 쓴다. Studio 에서는 구조 단계가 "
     "Nastran 파일 입력만 요구해 막혔다. `RouteSpec.structures` 를 specs.py 에 추가하고 `/api/models` 로 노출, "
     "model_tab.js 가 이 경로에서는 plant 선택기를 보여 주고 공력 형상/DLM/보간 단계를 건너뛰게 했다."),
    ("구조 없는 공력 전용 작업 (uvlm, tsd, aero)",
     "정상 VLM 처럼 구조가 필요 없는 작업에서 `structure nastran needs structure_file` 오류와 DLM 단계의 "
     "'preview failed' 가 나왔다. 구조가 비어 있으면 `structure` 키를 버려 shipped config 와 같게 하고, "
     "'Drop a Nastran .f06' 오버레이가 공력 평면도를 가리지 않게 했다."),
    ("보간(spline) 검사 오탐",
     "보 모델(stick) 의 보간 점검이 모드 형상 기준을 잘못 잡아 거짓 경고를 냈다. 미리보기가 `mode_ref` 를 계산하고 "
     "verify.js 가 이를 쓰게 했다."),
    ("화면 갱신 지연",
     "스크린샷에서 이전 Mach 수 등이 남아 있어 캡처 전 900 ms 대기를 넣었다 (도구 쪽 수정)."),
    ("새 케이스 템플릿 키가 다른 경로로 새어 나옴",
     "'New case' 템플릿이 넣어 둔 기본값(mach 0.3, density 1.225, velocities 10, 150, 36)이 freeplay 같은 경로에서 "
     "`Unknown key 'mach'` 경고를 냈다. 경로를 고를 때 그 경로가 모르는 키이면서 템플릿 기본값 그대로인 것은 "
     "버리도록 `dropTemplateKeys` 를 model_tab.js 에 추가했다."),
    ("판 날개 검사기 입력 (중복 키)",
     "그린 평판의 두께·재료·요소 수·고정(clamp)을 입력할 때 접힌 그룹 안의 숨은 입력에 값이 들어가 "
     "`CFG-DUP-001` (thickness/material 중복) 오류가 났다. 접힌 'Root and tip coordinates' 를 먼저 열고 "
     "행 라벨로 입력을 찾도록 재생 엔진을 고쳤다 (GUI 쪽 오류 아님, 자동화 쪽 수정)."),
    ("원본 Fortran 덱 폴더",
     "`legacy_pk` 는 structure_file 이 폴더다. 덱 파일(LEE_input, M_K, MODESHAPE_input, atmosphere_input)을 업로드하고 "
     "구조 종류를 `legacy` 로 지정한 뒤 업로드 폴더를 structure_file 로 넣어 GUI 에서 재현했다."),
    ("DLM 패널 미리보기가 조건 입력 전에 실패",
     "거스트·기동·UVLM 경로는 속도, gust_length, command_table 같은 필수 키를 '조건' 단계(5번 이후)에서 입력한다. "
     "그런데 4번 DLM 패널 단계의 미리보기가 'config has errors: Missing required key ...' 로 막혀 패널이 보이지 않았다. "
     "`studio/start_studio.py: preview_text` 가 설정 오류가 있어도 형상 빌드를 먼저 시도하고, 빌드가 실패할 때만 "
     "설정 오류를 보고하도록 고쳤다."),
    ("단면 plant 의 파라미터를 설정 키로 줄 수 없었음 (ICAS 케이스)",
     "`section` plant 는 Vasconcellos 2016 단면 하나만 내장되어 있어, 다른 단면(CSIR/Wits 피치-플런지 모델)은 스크립트로만 풀 수 있었다. "
     "`section_b/a/c/mass/total_mass/span/x_alpha/x_beta/r_alpha2/r_beta2/f_h/f_alpha/f_beta/zeta` 키를 specs.py (`SECTION_KEYS`), "
     "ext_routes.py (`_section_overrides`)에 추가하고 Studio 구조 단계에 'Section parameters' 입력란을 만들었다. 주지 않은 값은 "
     "Vasconcellos 값을 유지한다. goland_flap 에서 쓰면 경고(CFG-SECTION-001). 스크립트 결과와 같은 값 (21.50 / 18.59 / 27.36 m/s)을 재현한다."),
    ("gmsh `mesh_save` 폴더가 없으면 실행 실패 (제품 버그)",
     "`mesh_save ../modal/gmsh_plate/plate_wing.msh` 처럼 아직 없는 폴더를 가리키면 gmsh 가 'Unable to open file' 로 실행이 실패했다. "
     "shipped config 는 validation 폴더 구조에 기대고 있어 Studio(studio_runs/<이름>/)에서 처음 드러났다. "
     "`flaap/launcher/builder.py` 가 .msh 를 쓰기 전에 상위 폴더를 만들도록 고쳤다."),
    ("새 케이스 템플릿의 비행 조건이 modal/gust/maneuver/trim/aero 결과를 바꿈 (제품 버그)",
     "'New case' 템플릿의 mach 0.3, density 1.225, velocities 10,150,36 이 `mach` 를 아는 작업(gust, maneuver 등)에 그대로 남아 있었다. "
     "shipped config 는 mach 를 쓰지 않아(기본 0) 결과가 다르다. 사용자가 손대지 않은 템플릿 값은 이 작업들로 바꿀 때 버리도록 "
     "`dropTemplateKeys` 를 넓혔다 (직접 입력한 값은 유지)."),
    ("재생 엔진이 구조 거울/모니터 스테이션/폴더형 입력을 처리하지 못함 (자동화 쪽 수정)",
     "`struct_mirror y` 는 Orientation 카드의 Mirror 버튼, `stationN` 은 **+ Station** 과 Inspector 입력으로, `openradioss_eig` 의 "
     "폴더형 `structure_file` 은 안의 `.vtk` 파일들을 올려서 재현하도록 `tools/gui_cases/common.py` 를 고쳤다. "
     "`young/poisson/material_density/mesh_order/mesh_save/element/clamp` 도 입력란에 직접 넣는다."),
    ("여러 파일을 한꺼번에 올리면 보조 파일이 구조 파일로 잘못 잡힘 (제품 버그)",
     "Radioss /EIG 는 `.vtk` 모드 파일 묶음과 시작 덱 `.rad` 를 함께 올리는데, `.rad` 가 먼저 정렬되어 `structure_file` 이 되고 모드 파일은 "
     "무시되어 주파수가 1000배 작게(0.0085 Hz) 나왔다. 이제 `.vtk` 첫 파일이 `structure_file`, `.rad` 가 `bulk_file` 이 된다. "
     "같은 방식으로 ANSYS 의 `.cdb` 는 `bulk_file`, CalculiX 의 `.dat` 는 `frequency_file` 로 자동 연결된다. "
     "결과는 CLI 와 같다 (8.517, 20.876, 52.64, 67.07, 76.44, 133.95 Hz)."),
    ("템플릿 비행 조건이 tsd/uvlm/flutter 결과에 남음 (자동화 쪽 수정)",
     "이 경로들은 mach/density/velocities 를 아는 키로 취급하므로 템플릿 값(mach 0.3 등)이 그대로 남아 shipped config 와 다른 조건으로 계산되었다 "
     "(uvlm 기본 mach 0, tsd 기본 0.9). 재생 엔진이 shipped config 에 없는 템플릿 값은 입력란을 비우도록 했다."),
    ("실행 배지",
     "Run 버튼이 돌아온 직후 배지가 아직 'running' 일 때 캡처되었다. 배지가 바뀔 때까지 기다리게 했다."),
    ("ZONA6 동체(`bodyN`) 입력란이 없음 (GUI 결함)",
     "`aero_method zona6` 는 `bodyN = 이름, x_nose, y, z, length, radius [, ellipsoid|ogive|cylinder]` 로 3-D 동체를 받는데, "
     "Studio 에는 이를 넣을 곳이 없어 Config text 로만 입력할 수 있었다. 또 다른 작업으로 바꿨다 돌아오면 `bodyN` 이 'parked' 되어 "
     "사라질 수 있었다. DLM 패널 단계에 aero_method zona6/auto 일 때만 보이는 **Bodies (ZONA6 fuselage / stores)** 편집기"
     "(+ Body, 이름·기수 위치·길이·반경·형상, 잘못된 값 경고)를 model_tab.js 에 추가하고, `parkUnknownKeys` 가 `bodyN` 을 "
     "aero_method 를 아는 작업의 키로 인정하게 했다. 재생 엔진도 이 편집기로 동체를 넣는다."),
    ("whirl 작업에서 숨은 구조 단계 클릭 (자동화 쪽 수정)",
     "whirl flutter 는 파일런·로터 파라미터만 쓰므로 Studio 가 구조 단계를 숨기는데(정상 동작), 재생 엔진이 그 탭을 누르려다 "
     "시간 초과로 멈췄다. 구조 탭이 보일 때만 누르도록 고쳤다."),
]

GAPS = [
    ("ICAS 폐루프 LQG 플러터 억제", "시험의 LQG 폐루프(53.9 m/s 까지 안정)는 논문의 서보/센서/제어기 모델이 필요해 FLAAP 검증에서도 재현하지 않는다 "
                                    "(validation/icas_pitch_plunge README). GUI 가이드는 개루프 플러터 속도만 다룬다."),
    ("Studio 숫자 입력은 소수 6자리", "NASA TP-1685 판의 팁 앞전 x (예 -0.13611818975501033)는 Studio 입력란에서 -0.136118 로 저장된다. "
                                    "차이는 1e-6 m 이하라 결과에 영향이 없다 (config 비교에서 '~' 로 표시)."),
    ("modal 설정의 density", "NASA 판 고유진동 config 에는 modal 경로가 쓰지 않는 `density 1.225` 가 들어 있다. 폼에 입력란이 없어 "
                            "Run 단계 Config text 로 추가하고 각 걸음에 표시했다."),
    ("스크린샷의 로컬 경로", "업로드한 파일은 `studio_runs/uploads/` 에 평탄하게 저장되어 화면에 절대 경로가 보인다. "
                           "내용에는 영향이 없다."),
    ("비공개 데이터", "비공개 항공기 자료(validation 의 private 폴더)는 어떤 스크린샷, 문서, 업로드에도 쓰지 않았다. "
                   "mAEWing2 는 공개 저장소(MIT)의 모델이다."),
    ("조종면은 Config text 로 입력 (자동화 한계)", "Studio 는 **+ Control** 도구와 Inspector 로 조종면을 그리고, trim control 의 "
                   "`control` 선택 상자도 정의된 조종면 목록을 보여 준다. 재생 엔진은 평면도 위 드래그로 조종면을 그리지 않으므로 "
                   "`controlN` 은 Config text 로 넣었고, 그래서 해당 걸음의 `control` 선택 상자는 비어 있다. GUI 결함은 아니다."),
]


def load():
    cases = {}
    for dp, _, fs in os.walk(OUT):
        if "steps.json" in fs:
            d = json.load(open(os.path.join(dp, "steps.json"), encoding="utf-8"))
            cases[d["slug"]] = d
    return cases


def md(cases):
    L = ["# FLAAP Studio GUI 검증 재현 가이드", "",
         "모든 validation 케이스를 **FLAAP Studio GUI** 로 처음부터 다시 만든 과정이다. 각 단계(구조 → 작업 → 공력 형상 → "
         "DLM 패널 → 보간 → 조건 → 실행 → 결과)마다 실제 화면을 캡처했다. 스크린샷은 "
         "`python tools/gui_cases/run_case.py <slug>` (Playwright) 로 자동 생성되고, 이 문서는 "
         "`python tools/gui_doc.py` 로 만든다.", "",
         "> 검증 판정 자체(기준값 대비 오차)는 `validation/REPORT.md` 가 정본이다. 여기 적은 기준값은 그 요약이다.", ""]
    L += ["## 목차", ""]
    for g, gt in GROUPS:
        items = sorted(s for s in cases if s.startswith(g + "/"))
        if not items:
            continue
        L.append(f"- **{gt}**")
        for s in items:
            L.append(f"  - [{cases[s]['title']}](#{s.replace('/', '-')})")
    L += ["- [GUI 에서 발견해 고친 것](#fixes)", "- [GUI 로 재현하지 못한 것](#gaps)", ""]
    for g, gt in GROUPS:
        items = sorted(s for s in cases if s.startswith(g + "/"))
        if not items:
            continue
        L += [f"## {gt}", ""]
        for s in items:
            c = cases[s]
            L += [f'<a id="{s.replace("/", "-")}"></a>', f"### {c['title']}", "",
                  f"*케이스 폴더*: `validation/{s.split('/')[0]}` · *slug*: `{s}`", ""]
            if c.get("intro"):
                L += [c["intro"], ""]
            for st in c["steps"]:
                L += [f"**{st['n']}. {st['title']}**", ""]
                if st.get("text"):
                    L += [st["text"], ""]
                L += [f"![{st['title']}]({s}/{st['file']})", ""]
            if c.get("summary"):
                L += ["**요약**", "", c["summary"], ""]
            if c.get("errors"):
                L += ["> 브라우저 콘솔 오류 기록: " + "; ".join(c["errors"][:3]), ""]
    L += ['<a id="fixes"></a>', "## GUI 에서 발견해 고친 것", ""]
    for t, x in FIXES:
        L += [f"- **{t}** — {x}"]
    L += ["", '<a id="gaps"></a>', "## GUI 로 재현하지 못한 것", ""]
    for t, x in GAPS:
        L += [f"- **{t}** — {x}"]
    L.append("")
    return "\n".join(L)


def page(cases):
    e = html.escape
    P = ["<!doctype html><html lang='ko'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>",
         "<title>FLAAP Studio GUI 검증 재현 가이드</title><style>",
         "body{font-family:system-ui,'Malgun Gothic',sans-serif;max-width:1100px;margin:0 auto;padding:16px;line-height:1.55;color:#1d2330;background:#fff}",
         "img{max-width:100%;border:1px solid #cfd6e4;border-radius:6px}h2{border-bottom:2px solid #dde3ef;padding-top:18px}",
         ".step{margin:18px 0}.ref{background:#eef3ff;padding:8px 12px;border-radius:6px}nav li{margin:2px 0}",
         "@media(prefers-color-scheme:dark){body{background:#12151c;color:#dfe5f2}img{border-color:#2d3548}.ref{background:#1c2438}}",
         "</style></head><body><h1>FLAAP Studio GUI 검증 재현 가이드</h1>",
         "<p>모든 validation 케이스를 Studio GUI 로 다시 만든 단계별 설명 자료. 판정 정본은 validation/REPORT.md.</p><nav><ul>"]
    for g, gt in GROUPS:
        items = sorted(s for s in cases if s.startswith(g + "/"))
        if items:
            P.append(f"<li><b>{e(gt)}</b><ul>" + "".join(
                f"<li><a href='#{s.replace('/', '-')}'>{e(cases[s]['title'])}</a></li>" for s in items) + "</ul></li>")
    P.append("<li><a href='#fixes'>고친 것</a></li><li><a href='#gaps'>재현하지 못한 것</a></li></ul></nav>")
    for g, gt in GROUPS:
        items = sorted(s for s in cases if s.startswith(g + "/"))
        if not items:
            continue
        P.append(f"<h2>{e(gt)}</h2>")
        for s in items:
            c = cases[s]
            P.append(f"<section id='{s.replace('/', '-')}'><h3>{e(c['title'])}</h3><p>{e(c.get('intro', ''))}</p>")
            for st in c["steps"]:
                P.append(f"<div class='step'><b>{st['n']}. {e(st['title'])}</b>"
                         + (f"<p>{e(st['text'])}</p>" if st.get("text") else "")
                         + f"<img loading='lazy' src='{s}/{st['file']}' alt='{e(st['title'])}'></div>")
            if c.get("summary"):
                P.append(f"<div class='ref'><pre style='white-space:pre-wrap;font:inherit;margin:0'>{e(c['summary'])}</pre></div>")
            P.append("</section>")
    P.append("<h2 id='fixes'>GUI 에서 발견해 고친 것</h2><ul>" + "".join(f"<li><b>{e(t)}</b> — {e(x)}</li>" for t, x in FIXES) + "</ul>")
    P.append("<h2 id='gaps'>GUI 로 재현하지 못한 것</h2><ul>" + "".join(f"<li><b>{e(t)}</b> — {e(x)}</li>" for t, x in GAPS) + "</ul>")
    P.append("</body></html>")
    return "".join(P)


def main():
    cases = load()
    open(os.path.join(OUT, "README.md"), "w", encoding="utf-8").write(md(cases))
    open(os.path.join(OUT, "index.html"), "w", encoding="utf-8").write(page(cases))
    print(f"{len(cases)} walks -> {OUT}/README.md, index.html")


if __name__ == "__main__":
    main()
