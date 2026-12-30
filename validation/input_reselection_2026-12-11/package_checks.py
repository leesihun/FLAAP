"""Package only completed input-backed checks and verify all evidence links and source hashes."""
from pathlib import Path
import hashlib,json,re,zipfile
BASE=Path(__file__).resolve().parent
sources=json.loads((BASE/'download_manifest.json').read_text(encoding='utf-8'))['files']
for item in sources:
    data=(BASE/item['file']).read_bytes()
    assert len(data)==item['bytes']
    assert hashlib.sha256(data).hexdigest()==item['sha256']
    assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==item['git_blob_sha']
manifest=json.loads((BASE/'gui_manifest.json').read_text(encoding='utf-8'))
for r in manifest:
    assert r['status']=='gui_modal_run_finished'and not r['page_errors']
    assert len(r['steps'])==8
    for step in r['steps']:assert(BASE/r['evidence_folder']/step['screenshot']).is_file()
live=json.loads((BASE/'live_entry_check.json').read_text(encoding='utf-8'))
assert len(live)==3 and all(x['library_open']and x['run_enabled']for x in live)
ppt=BASE/'presentations'
checks=[]
for file in sorted((ppt/'decks').glob('*.pptx')):
    with zipfile.ZipFile(file)as z:
        assert z.testzip()is None
        slides=[n for n in z.namelist()if re.fullmatch(r'ppt/slides/slide\d+\.xml',n)]
        assert len(slides)==4
    checks.append({'id':file.stem,'slides':4,'sha256':hashlib.sha256(file.read_bytes()).hexdigest(),
       'rendered_slides_reviewed':4,'scope':'structural input checks, not completed aeroelastic validation'})
assert len(checks)==3
(ppt/'README.md').write_text('''# 실제 입력 모델의 구조 검증 PPT

BAH, DC3 M3, NACA0012 각 4장. 실제 GUI 스크린샷, 계산 결과, 외부 Nastran 수치 비교와 제한 사항을 담았습니다.
이 3개 PPT는 구조 입력/모드·행렬 검증이며 flutter/gust/trim/maneuver 검증 완료 자료가 아닙니다.
공개 원본·해시와 전체 검증 범위는 ../README.md, 수치 근거는 ../modal_comparisons.json을 참고하세요.
''',encoding='utf-8')
bundle=ppt/'FLAAP_3_input_model_checks.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED)as z:
    for p in sorted((ppt/'decks').glob('*.pptx')):z.write(p,p.name)
    z.write(ppt/'README.md','README.md')
    z.write(BASE/'modal_comparisons.json','modal_comparisons.json')
with zipfile.ZipFile(bundle)as z:assert z.testzip()is None
for url in re.findall(r'(?:href|src)="([^"]+)"',(BASE/'index.html').read_text(encoding='utf-8')):
    if not url.startswith(('https:','http:','#')):assert(BASE/url).exists(),url
qa={'date':'2026-12-11','source_files_verified':len(sources),'gui_solver_runs':3,
    'gui_step_screenshots':24,'library_screenshots':1,'original_endpoint_entry_checks':live,
    'decks':checks,'zip_integrity':'passed','gallery_links':'all local targets exist',
    'presentation_renderer':'Artifact Tool; all 12 slides visually reviewed; native PowerPoint not exercised this turn',
    'server':'8765 left running with modal preview fix; temporary 8766 server stopped after checks'}
(BASE/'final_checks.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:qa[k]for k in ('source_files_verified','gui_solver_runs','gui_step_screenshots','zip_integrity','gallery_links')},ensure_ascii=False))
