"""Audit actual saved run inputs and rebuild the accepted benchmark index."""
from pathlib import Path
from collections import Counter
import hashlib,html,json,re,shutil,sys,zipfile
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from flaap.launcher.main import preflight
BASE=Path(__file__).resolve().parent
OLD=ROOT/'validation/ppt_2026-12-10'
manifest=json.loads((ROOT/'validation/gui_2026-12-10/manifest.json').read_text(encoding='utf-8'))
records={r['id']:r for r in manifest['records']}
decks=json.loads((OLD/'manifest.json').read_text(encoding='utf-8'))['cases']
accepted={'F-S-1','F-T-1','T-2','S-U'}
rows=[]
for d in decks:
    r=records[d['id']]
    src=ROOT/r['source'] if r.get('source') else None
    row={'id':d['id'],'title':d['title'],'source':r.get('source'),'source_exists':bool(src and src.is_file()),'run':r.get('run_name'),'previous_status':r['status'],'current_classification':'excluded_no_input','variants':d['variants']}
    if src and src.is_file():
        pc,v,report=preflight(src)
        row['preflight_errors']=[x.to_dict()for x in report.diagnostics if x.severity.value=='error']
        row['input_sha256']=hashlib.sha256(src.read_bytes()).hexdigest()
        if row['preflight_errors']:row['current_classification']='excluded_incomplete_input'
        elif d['id']in accepted:row['current_classification']='input_present_external_comparison'
        else:row['current_classification']='input_present_demo_only'
    rows.append(row)
assert Counter(r['current_classification']for r in rows)=={'excluded_no_input':18,'excluded_incomplete_input':1,'input_present_external_comparison':4,'input_present_demo_only':17}
(BASE/'existing_case_audit.json').write_text(json.dumps({'date':'2026-12-11','criteria':'Matching executable input first; demo output is not a replacement for a named external benchmark.','counts':dict(Counter(r['current_classification']for r in rows)),'cases':rows},ensure_ascii=False,indent=2),encoding='utf-8')
out=BASE/'accepted_existing';out.mkdir(exist_ok=True)
files=[]
for d in decks:
    if d['id']not in accepted:continue
    target=out/f'{d["id"]}.pptx';shutil.copy2(OLD/d['pptx'],target);files.append(target)
    for cid in [d['id']]+d['variants']:
        r=records[cid]
        p=ROOT/'studio_runs'/r['run_name']/f'run_{r["run_name"]}.txt'
        if not p.is_file():p=p.with_name(f'config_{r["run_name"]}.txt')
        assert p.is_file(),p
        folder=out/'inputs'/cid;folder.mkdir(parents=True,exist_ok=True)
        shutil.copy2(p,folder/p.name)
        shutil.copy2(ROOT/'validation/gui_2026-12-10'/cid/'record.json',folder/'record.json')
        pc,v,report=preflight(p)
        assert not [x for x in report.diagnostics if x.severity.value=='error'],cid
        for key in ('structure_file','aero_deck'):
            if v.get(key):
                dep=Path(v[key]);dep=dep if dep.is_absolute()else p.parent/dep
                assert dep.is_file(),dep
                shutil.copy2(dep,folder/dep.name)
        if v.get('structure')=='agard445':
            shutil.copy2(ROOT/'flaap/models/agard445.py',folder/'agard445_model_source.py')
notice='''# 기존 산출물 정정 — 2026-12-11

기존 40개 묶음은 검증 사례 목록으로 사용하지 않는다. 입력 없는 문헌 후보 18개, 입력 누락 1개, 외부 기준 없는 데모 17개를 포함했으므로 선정 방식이 사용자 요구와 맞지 않았다.

기존 계산 중 실행 입력과 외부 수치 비교가 함께 있는 4개 사례만 이 폴더에 유지한다. AGARD 세 Mach 조건과 HA144A trim이다. 통과 판정이 아니라 비교 결과이며 AGARD 입력의 측정 주파수/밀도 보정도 유지해 밝힌다. 9개 저장된 run 설정을 현재 preflight로 재확인했다. 이 설정들은 저장 당시 절대경로를 포함하므로 원래 작업공간에서 재현한다.

새 모델은 ../sources/에 원본 그대로 보관한다. 다운로드 성공이나 구조 모드 계산을 flutter/gust/maneuver/ASE 검증 완료로 세지 않는다.
'''
(out/'README.md').write_text(notice,encoding='utf-8')
bundle=out/'FLAAP_existing_4_input_backed_comparisons.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED)as z:
    for p in out.rglob('*'):
        if p.is_file()and p!=bundle:z.write(p,p.relative_to(out))
with zipfile.ZipFile(bundle)as z:assert z.testzip()is None
banner='''<aside style="background:#fff1de;border:3px solid #bd6500;padding:24px;margin:25px;color:#623300"><strong>2026-12-11 정정: 이 40개 묶음은 검증 사례 선정 결과로 사용하지 않습니다.</strong><p>실행 입력 없는 후보와 외부 기준 없는 데모가 섞여 있습니다. <a href="../input_reselection_2026-12-11/README.md">입력 파일을 기준으로 다시 선정한 현재 목록</a>을 보세요. 아래 파일은 이전 작업 기록입니다.</p></aside>'''
index=OLD/'index.html';text=index.read_text(encoding='utf-8')
if '2026-12-11 정정:' not in text:text=text.replace('<main>','<main>'+banner,1);index.write_text(text,encoding='utf-8')
for p in [OLD/'README.md',ROOT/'validation/BENCHMARK_CANDIDATES_2026-12-10.md']:
    text=p.read_text(encoding='utf-8')
    prefix='> **2026-12-11 정정:** 입력 없는 문헌 후보를 포함한 이전 목록입니다. 현재 검증 대상으로 사용하지 않습니다. [입력 기반 재선정](../input_reselection_2026-12-11/README.md)에서 실제 파일 확보 및 실행 상태를 확인하세요.\n\n' if p.parent==OLD else '> **2026-12-11 정정:** 이 목록은 입력 없는 후보를 포함하여 실행 검증 대상으로 부적합합니다. [입력 기반 재선정](input_reselection_2026-12-11/README.md)을 현재 목록으로 사용합니다.\n\n'
    if not text.startswith('> **2026-12-11 정정:'):p.write_text(prefix+text,encoding='utf-8')
(OLD/'SUPERSEDED_2026-12-11.txt').write_text(notice,encoding='utf-8')
print(json.dumps(dict(Counter(r['current_classification']for r in rows)),ensure_ascii=False))
print('Accepted 4 comparison decks with 9 saved run inputs; old index marked superseded.')
