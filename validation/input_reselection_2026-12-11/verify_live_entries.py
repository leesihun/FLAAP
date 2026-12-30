"""Check the registered file-backed entries on the user's original Studio endpoint."""
from pathlib import Path
import json
from playwright.sync_api import sync_playwright
BASE=Path(__file__).resolve().parent;out=BASE/'gui/live_8765';out.mkdir(exist_ok=True)
records=[]
with sync_playwright()as pw:
    b=pw.chromium.launch(headless=True)
    for cid in ('BAH-plane-modal','DC3-M3-modal','NACA0012-modal'):
        c=b.new_context(viewport={'width':1600,'height':1000});p=c.new_page()
        p.goto('http://127.0.0.1:8765/#job')
        p.locator('#btnOpenLibrary').click();p.locator('#cfgFilter').fill('public_input '+cid)
        row=p.locator('#cfgList .case-row');row.wait_for()
        assert row.count()==1
        row.locator('.go-run').click()
        p.locator('#configLibrary').wait_for(state='hidden')
        with p.expect_response(lambda r:'/api/validate'in r.url):p.locator('#btnValidate').click()
        p.wait_for_function("document.querySelector('#btnRunBig') && !document.querySelector('#btnRunBig').disabled",timeout=60000)
        p.screenshot(path=str(out/(cid+'.png')),full_page=True)
        (out/(cid+'.txt')).write_text(p.locator('body').inner_text(),encoding='utf-8')
        records.append({'id':cid,'url':p.url,'library_open':True,'run_enabled':p.locator('#btnRunBig').is_enabled(),'scope':'registered entry and model preview, no repeated solver run'})
        c.close();print(cid,'8765 library ready',flush=True)
    b.close()
(BASE/'live_entry_check.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
