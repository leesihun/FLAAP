"""Build the current input-first report and presentation content from recorded evidence."""
from pathlib import Path
import hashlib,html,json,zipfile
BASE=Path(__file__).resolve().parent;ROOT=BASE.parents[1]
rows=json.loads((BASE/'modal_comparisons.json').read_text(encoding='utf-8'))
gui=json.loads((BASE/'gui_manifest.json').read_text(encoding='utf-8'))
old=json.loads((BASE/'existing_case_audit.json').read_text(encoding='utf-8'))
dl=json.loads((BASE/'download_manifest.json').read_text(encoding='utf-8'))
ppt=BASE/'presentations';(ppt/'.build').mkdir(parents=True,exist_ok=True)
decks=[]
for r,g in zip(rows,gui):
    cid=r['id'];folder=BASE/g['evidence_folder'];notes=json.dumps(r,ensure_ascii=False,indent=2)
    url=('https://github.com/DLR-AE/LoadsKernel/tree/f7d90f147bce2492683b00fdadc3c007f15f09bd/doc/tutorials/DC3_model'
      if cid.startswith('DC3')else 'https://github.com/SteveDoyle2/pyNastran/tree/a8c5ea6971c71582a69c02099d9aec104844d0d8/models/aero')
    notes+='\nSource: '+url+'\nGUI: '+str(folder)+'\nRun: '+g['output_folder']
    title=cid.replace('-modal','')
    first={'kind':'image_text','title':title+' 공개 입력의 구조 해석',
      'image':str(folder/'08_elastic_mode.png'),'caption':'Playwright로 GUI 실행 후 첫 번째 탄성 모드를 선택하고 정지한 화면',
      'lines':[f'파일에서 읽은 구조 {r["n_nodes"]}개 노드',f'탄성 모드 {r["elastic_count"]}개 계산',
               '실제 BDF와 INCLUDE 파일 확보', '현재 범위: 구조 입력과 모드 확인'], 'notes':notes}
    source={'kind':'image_text','title':'입력 파일과 GUI 실행 경로',
      'image':str(folder/'01_input_file_config.png'),'caption':'Apply 직전의 입력 파일 경로와 설정 원본',
      'lines':['원본 파일의 Git blob 및 SHA-256 기록',
        '지원하지 않는 구조 카드는 오류로 처리',
        'GUI에서 Apply, Check config, Run을 차례로 실행',
        'DC3는 출력 지시문 1개와 INCLUDE 경로만 변환' if cid.startswith('DC3')else '구조 물성·질량·경계조건 변경 없음'], 'notes':notes}
    if r.get('rows'):
        rr=[x for x in r['rows']if x['relative_error_pct']is not None]
        comparison={'kind':'table','title':'공개 Nastran F06 고유진동수와 비교',
          'headers':['모드','Nastran [Hz]','FLAAP [Hz]','차이 [%]'],
          'rows':[[str(x['mode']),f'{x["reference_hz"]:.6f}',f'{x["flaap_hz"]:.6f}',f'{x["relative_error_pct"]:.3e}']for x in rr],
          'lines':[f'최대 절대 상대오차 {r["max_abs_elastic_error_pct"]:.6g}%. 기준 표의 동일 모드 번호끼리 비교.',
            'BAH 모드 1·2는 강체 모드. 추가 계산한 9·10번에는 이 F06 표의 기준값이 없다.' if cid.startswith('BAH')else '기준 F06의 탄성 모드 2개를 모두 비교.'], 'notes':notes}
        last={'kind':'figures','title':'주파수 일치와 남은 검증 범위',
          'images':[str(BASE/'figures'/(cid+'_comparison.png'))],
          'captions':['주파수는 표시 정밀도 수준으로 일치. 모드 형상의 MAC 및 공력탄성 비교는 별도 검증이 필요하다.'],
          'lines':['이 자료는 flutter·gust 검증 완료 사례 수에 포함하지 않는다.'],'notes':notes}
    else:
        comparison={'kind':'table','title':'공개 Nastran HDF5 행렬과 비교',
          'headers':['행렬','크기','상대 Frobenius 차이'],
          'rows':[[x['name'],f'{x["shape"][0]} × {x["shape"][1]}',f'{x["relative_frobenius_difference"]:.3e}']for x in r['matrix_comparison']],
          'lines':['행렬 조립 확인: 질량 MGG, 강성 KGG, 강체 연결 GM이 일치한다.',
            'GRID ID/성분 정렬을 가정. GM 분할은 FLAAP의 독립 자유도 목록을 사용했다.'], 'notes':notes}
        last={'kind':'image_text','title':'구조 행렬 확인 후 공력탄성 비교 준비',
          'image':str(folder/'06_results.png'),'caption':'GUI 결과: 강체 모드 6개와 탄성 모드 8개',
          'lines':['첫 탄성 모드 3.137161 Hz',
            'USET 순서의 독립 해독 및 모드 MAC 검증은 남아 있음',
            'DC3 JCL의 Mach·모드 수·보간 조건 일치 필요',
            'Flutter·gust·trim·maneuver 결과 비교는 미완료'], 'notes':notes}
    decks.append({'id':cid,'title':title+' 구조 검증','slides':[first,source,comparison,last],'variants':[]})
(ppt/'.build/content.json').write_text(json.dumps(decks,ensure_ascii=False,indent=2),encoding='utf-8')
build=(ROOT/'validation/ppt_2026-12-10/.build/build_decks.mjs').read_text(encoding='utf-8')
build=build.replace("const BASE='C:/Users/Lee/Desktop/Huni/FLAAP/validation/ppt_2026-12-10';",f"const BASE='{ppt.as_posix()}';").replace('2026-12-10`','2026-12-11`')
(ppt/'.build/build_decks.mjs').write_text(build,encoding='utf-8')

report='''# FLAAP 입력 파일 기반 검증 현황

2026-12-11 갱신. **실제 입력이 확보되고 읽히는 모델만 실행한다.** 실험 비교를 우선하고, 없으면 독립 수치해석과 비교한다. 입력이 없는 문헌 후보를 실행 사례로 세거나 다른 데모로 대체하지 않는다.

- [GUI 스크린샷·결과·PPT 갤러리](index.html)
- [새 입력 모델별 PPT](presentations/decks/) · [기존 입력 및 외부 비교가 있는 4개 PPT](accepted_existing/)
- [원본 파일 및 다운로드 출처·해시](download_manifest.json) · [입력 적합성 검사](input_probe.json)
- [Playwright 실행 기록](gui_manifest.json) · [수치 비교 원자료](modal_comparisons.json)

## 이전 목록 정정

이전 PPT 40개에는 입력 없는 후보 18개, 입력 불완전 1개, 외부 비교 기준 없는 데모 17개가 섞였다. 해당 묶음을 검증 사례 선정 결과에서 제외했다. [상세 재분류](existing_case_audit.json).

기존 계산에서 입력과 외부 수치 비교가 함께 있는 것은 AGARD 445.6 세 Mach 조건과 HA144A trim, **4개 비교 사례**다. 모두 통과했다는 뜻은 아니다. AGARD 입력에 측정 모드 주파수와 밀도 보정이 들어간 점, 초음속 조건에서 flutter 수치 차이가 남는 점을 기존 PPT에 명시했다. [재분류한 4개 PPT ZIP](accepted_existing/FLAAP_existing_4_input_backed_comparisons.zip).

## 새로 확보한 실제 입력

공개 저장소의 특정 커밋에서 166개 파일을 내려받아 Git blob SHA-1, 파일 크기, SHA-256을 기록했다. 원본 BDF/INCLUDE, JCL, F06/OP2/HDF5 기준 자료와 라이선스를 함께 보관한다. [공개 입력 ZIP](FLAAP_public_inputs_20261211.zip).

| 모델 | 실제 입력과 기준 자료 | 현재 확인 범위 |
|---|---|---|
| DC3 M3 | LoadsKernel SOL103 BDF, 모든 INCLUDE, flutter/gust/trim/maneuver JCL, Nastran HDF5 | GUI 모드 실행 및 KGG/MGG/GM 행렬 비교 |
| BAH wing-tail | pyNastran BDF·INCLUDE와 F06 | GUI 모드 실행, F06의 탄성 모드 6개 비교 |
| NACA0012 2-mode | pyNastran BDF·INCLUDE와 F06 | GUI 모드 실행, 탄성 모드 2개 비교 |
| BAH continuous gust | monpnt3 BDF·DAT 및 F06/OP2 | 파일 확보. 회전 공력 좌표계 처리가 막혀 하중 해석 보류 |
| HA145Z / PT145 | 공개 BDF와 F06 | 원본/공력 카드 일치, OFFT 지원 문제 검토 중. 실행 검증으로 미집계 |

원본: [DLR LoadsKernel](https://github.com/DLR-AE/LoadsKernel/tree/f7d90f147bce2492683b00fdadc3c007f15f09bd/doc/tutorials/DC3_model), [pyNastran](https://github.com/SteveDoyle2/pyNastran/tree/a8c5ea6971c71582a69c02099d9aec104844d0d8/models/aero).

## 이번 Playwright GUI 검증

창 제어를 중단했다. 격리된 headless Chromium에서 설정 적용 → Structure → Check config → Run → Results → Modes 3D를 실제 클릭했다. 새 입력 3개에서 각각 8장, 공통 라이브러리 1장을 저장했다. JS page error는 없었다. [실행 스크립트](run_input_gui.py), [탄성 모드 및 라이브러리 캡처](register_and_capture.py).

모드 전용 해석도 공력 패널/스플라인 생성을 요구하던 GUI 오류를 수정했다. 파일 기반 모드 해석은 자동 공력 형상 추정을 생략하고, 미리보기와 실제 실행의 공력 생성 조건을 일치시켰다. 실제 공개 입력 3개, 기존 Goland modal 및 flutter 미리보기 회귀 확인을 통과했다. [회귀 결과](modal_preview_regression.json).

검증은 수정 코드를 올린 8766 서버에서 실시했다. 기존 8765 서버에 실행 중인 job이 없음을 확인하고 같은 코드로 재시작했다. GUI의 Open case에서 `public_input`을 검색하면 새 입력 3개가 나온다. [등록된 설정](../../configs/modal/public_input/).

| 비교 | 결과 | 한계 |
|---|---|---|
| BAH F06 고유진동수 | 탄성 6개, 최대 절대 상대차 0.0000234314% | 강체 2개는 상대오차 계산 제외. 추가 FLAAP 모드 9·10은 이 F06 표에 기준값 없음 |
| NACA0012 F06 고유진동수 | 탄성 2개, 최대 절대 상대차 0.0000244858% | 모드 MAC 및 flutter 비교 미완료 |
| DC3 공개 HDF5 행렬 | MGG 1.087e-16, KGG 3.141e-16, GM 0 상대 Frobenius 차이 | GRID/성분 정렬 가정. GM 분할에 FLAAP 독립 자유도 사용, USET 별도 해독 미완료 |

DC3의 278개 원본 GRID 중 모드 화면에는 사용되는 267개 구조 노드가 표시된다. 구조를 축소한 별도 모델을 만든 것이 아니다. DC3 adapter는 `HDF5OUT` 출력 지시문 1개 제거 및 INCLUDE 경로 변환뿐이며 물성·질량·강성·구속을 바꾸지 않았다. [변환 이력](derived/DC3_M3_adapter.json), [행렬 비교 코드](probe_dc3_matrices.py).

이 세 자료는 **구조 입력/수치 확인 단계**다. 사용자가 요청한 22개 flutter·하중·ASE·whirl·LCO 검증을 완료했다고 집계하지 않는다.

## 다음 해석으로 진행하기 위한 조건

| 요청 범주 | 확보한 입력을 활용할 경로 | 아직 필요한 확인 |
|---|---|---|
| 단순 sub/trans/supersonic flutter | 기존 AGARD 세 Mach 입력과 비교 자료 | 허용 오차 및 TSD 수렴/주파수 차이 판단 |
| 복잡 subsonic flutter | DC3 전체 기체 공개 모델과 flutter JCL | 21개 탄성 모드, Mach 0.5, 감쇠 0.02, 원본 보간/공력 조건 일치 |
| discrete gust / trim / maneuver 복잡 모델 | DC3 실제 JCL 및 모델 | 제어면 연결, trim 상태, 하중 지점/좌표와 기준 결과 일치 |
| continuous gust | 공개 BAH monpnt3 입력·결과 | ACSID 회전 좌표 지원, 원본 PSD·주파수·RMS 정의 일치 |
| 단순 flutter 추가 수치 비교 | NACA0012 공개 2-mode deck | 원본 PKNL의 밀도·Mach·속도 쌍을 동일하게 재현 |
| 복잡 trans/supersonic, ASE, forward/VTOL whirl, freeplay LCO | 현재 입수 파일만으로 채우지 않음 | 해당 물리와 독립 기준 결과를 함께 가진 실제 모델 확보 |

Freeplay LCO는 프로그램 기능과 특정 실험의 검증을 구별해야 한다. 간극, 힌지 강성, 감쇠, 제어면 관성, 비선형 법칙과 공력 모델이 있는 실제 입력 없이는 다른 선형 wing deck으로 대체할 수 없다.

Control reversal과 divergence는 trim 자체의 해가 아니라 정적 공력탄성 문제다. 정적 평형의 유효 강성 및 제어효과도 계산을 공유해 현재 Trim 메뉴에 묶여 있다. 이 분류가 동일한 검증 문제라는 의미는 아니다. 기존 관련 코드 확인은 [control reversal 확인](../check_reversal.py)을 참고한다.

## 재현

`python validation/input_reselection_2026-12-11/run_input_gui.py`는 기본적으로 8765 서버에서 실제 GUI Run을 누른다. `FLAAP_GUI_URL`로 다른 시험 서버 주소를 지정할 수 있다. 입력 파일이 없거나 preflight 오류가 있으면 실행 전에 멈춘다. 새 실행은 고유 이름과 별도 스크린샷 폴더를 사용한다.

과거 40개 PPT는 기록 보존용이며 현재 선정 목록으로 사용하지 않는다. [이전 산출물](../ppt_2026-12-10/index.html).
'''
(BASE/'README.md').write_text(report,encoding='utf-8')
(ROOT/'validation/README.md').write_text('''# FLAAP validation

현재 목록은 **실제 입력 파일 기반 재선정 결과**입니다. 입력이 없는 문헌 후보와 외부 비교가 없는 데모를 검증 완료 사례에 포함하지 않습니다.

- [현재 검증 범위·입력·수치 비교·남은 조건](input_reselection_2026-12-11/README.md)
- [Playwright GUI 스크린샷과 사례별 PPT](input_reselection_2026-12-11/index.html)
- [기존 입력 및 외부 비교가 있는 4개 PPT](input_reselection_2026-12-11/accepted_existing/)
- [공개 입력 파일과 출처·해시](input_reselection_2026-12-11/download_manifest.json)

이전 [40개 PPT 묶음](ppt_2026-12-10/index.html)은 입력 없는 후보를 포함하여 현재 검증 목록에서 제외했습니다. 삭제하지 않고 정정 표시와 함께 보존합니다.
''',encoding='utf-8')

cards=[]
for r,g in zip(rows,gui):
    cid=r['id'];folder=g['evidence_folder']
    status='탄성 주파수 비교' if r.get('rows')else '구조 행렬 조립 비교'
    shots=''.join(f'<a href="{folder}/{s["screenshot"]}">{html.escape(s["stage"])}</a> 'for s in g['steps'])
    cards.append(f'<article><h2>{cid}</h2><p>{status}. Flutter·하중 검증 미완료.</p><a href="presentations/decks/{cid}.pptx">사례 PPT 다운로드</a><a href="{folder}/08_elastic_mode.png"><img src="{folder}/08_elastic_mode.png"></a><p>{shots}</p><a href="runs/{cid}/results.txt">결과 원본</a> · <a href="{g["config"].replace(chr(92),"/")}">입력 설정</a></article>')
page='''<!doctype html><html lang="ko"><meta charset="utf-8"><title>FLAAP 실제 입력 기반 검증</title><style>body{font:17px system-ui,sans-serif;max-width:1400px;margin:45px auto;padding:0 30px;color:#173047;background:#f7f9fa}h1{font-size:36px}p{line-height:1.6}a{color:#006b77;margin-right:8px}article{background:white;padding:24px;margin:28px 0;border:1px solid #cbd8de}img{display:block;width:100%;max-width:1100px;margin:20px auto}.notice{padding:20px;background:#fff0d4;border-left:5px solid #bd6500}</style><h1>실제 입력 파일로 검증한 기록</h1><p>2026-12-11. Playwright GUI 실행 및 구조 수치 비교. 새 모델 3개를 전체 flutter·gust 검증 완료로 집계하지 않습니다.</p><p><a href="README.md">상세 보고서</a><a href="FLAAP_public_inputs_20261211.zip">공개 입력 원본 ZIP</a><a href="presentations/FLAAP_3_input_model_checks.zip">새 모델 PPT 3개 ZIP</a><a href="accepted_existing/FLAAP_existing_4_input_backed_comparisons.zip">기존 4개 비교 PPT ZIP</a></p><div class="notice">이전 40개 PPT는 입력 없는 후보와 데모를 포함하여 현재 검증 목록에서 제외했습니다. 현재 기준과 범위는 이 페이지와 상세 보고서를 사용합니다.</div>'''+''.join(cards)+'''<article><h2>GUI 진입점</h2><p>Open case에서 public_input 검색</p><a href="gui/09_library_public_inputs.png"><img src="gui/09_library_public_inputs.png"></a></article></html>'''
(BASE/'index.html').write_text(page,encoding='utf-8')
bundle=BASE/'FLAAP_public_inputs_20261211.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED)as z:
    for p in (BASE/'sources').rglob('*'):
        if p.is_file():z.write(p,p.relative_to(BASE))
    for name in ('download_plan.json','download_manifest.json','README.md'):z.write(BASE/name,name)
with zipfile.ZipFile(bundle)as z:assert z.testzip()is None
oldzip=ROOT/'validation/ppt_2026-12-10/FLAAP_validation_PPT_40_cases.zip'
with zipfile.ZipFile(oldzip,'a',zipfile.ZIP_DEFLATED)as z:
    if 'SUPERSEDED_2026-12-11.txt'not in z.namelist():z.write(oldzip.parent/'SUPERSEDED_2026-12-11.txt','SUPERSEDED_2026-12-11.txt')
print('Current report, gallery, input archive and 3 deck specifications prepared.')
