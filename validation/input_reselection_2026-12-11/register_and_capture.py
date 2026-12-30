"""Expose acquired models in the GUI library and capture elastic-mode evidence with Playwright."""
from pathlib import Path
import json,re,sys,os
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from flaap.launcher.main import preflight
BASE=Path(__file__).resolve().parent
library=ROOT/'configs/modal/public_input';library.mkdir(exist_ok=True)
for p in (BASE/'configs').glob('config_*.txt'):
    text=p.read_text(encoding='utf-8')
    lines=[]
    for line in text.splitlines():
        if line.startswith('structure_file '):
            target=Path(line.split(' ',1)[1]);line='structure_file '+Path(os.path.relpath(target,library)).as_posix()
        elif line.startswith('output_dir '):continue
        lines.append(line)
    out=library/p.name;out.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    _,_,rep=preflight(out);assert not [d for d in rep.diagnostics if d.severity.value=='error']
(library/'README.md').write_text('''# Public input structural checks

These three entries run the acquired public BDF files, with strict unsupported-card handling.
Scope: structural modal checks only. Flutter/gust/maneuver comparisons remain separate.
Provenance, reference data, screenshots and results: ../../../validation/input_reselection_2026-12-11/README.md
DC3 uses the documented output-directive/path adapter. The upstream physical model is unchanged.
''',encoding='utf-8')
records=json.loads((BASE/'gui_manifest.json').read_text(encoding='utf-8'))
with sync_playwright()as pw:
    browser=pw.chromium.launch(headless=True)
    page=browser.new_page(viewport={'width':1600,'height':1000})
    for r in records:
        folder=BASE/r['evidence_folder']
        page.goto('http://127.0.0.1:8766/#results/studio_'+r['run_name']+'/modes')
        page.locator('#viewCtrls tr.click').first.wait_for(timeout=60000)
        page.locator('#ws-results .rv-loading').wait_for(state='hidden',timeout=60000)
        name={'DC3-M3-modal':'mode 7','BAH-plane-modal':'mode 3','NACA0012-modal':'mode 1'}[r['id']]
        page.locator('#viewCtrls tr.click').filter(has=page.get_by_text(name,exact=True)).click()
        page.get_by_role('button',name=re.compile('Pause')).click()
        page.wait_for_timeout(400)
        page.screenshot(path=str(folder/'08_elastic_mode.png'),full_page=True)
        (folder/'08_elastic_mode.txt').write_text(page.locator('body').inner_text(),encoding='utf-8')
        r['steps'].append({'stage':'elastic_mode','screenshot':'08_elastic_mode.png','url':page.url,'mode_label':name})
        (folder/'record.json').write_text(json.dumps(r,ensure_ascii=False,indent=2),encoding='utf-8')
        print(r['id'],name,'captured',flush=True)
    page.goto('http://127.0.0.1:8766/#job')
    page.locator('#btnOpenLibrary').click();page.locator('#cfgFilter').fill('public_input')
    page.wait_for_timeout(500)
    page.screenshot(path=str(BASE/'gui/09_library_public_inputs.png'),full_page=True)
    (BASE/'gui/09_library_public_inputs.txt').write_text(page.locator('body').inner_text(),encoding='utf-8')
    assert 'NACA0012-modal'in page.locator('body').inner_text()
    assert 'DC3-M3-modal'in page.locator('body').inner_text()
    browser.close()
(BASE/'gui_manifest.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
