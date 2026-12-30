"""Use Playwright clicks in an isolated Studio tab; run only preflighted file-backed inputs."""
from pathlib import Path
import datetime,json,re,sys,time
import os
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from flaap.launcher.main import preflight
BASE=Path(__file__).resolve().parent
configs=sorted((BASE/'configs').glob('config_*.txt'))
for p in configs:
    pc,v,report=preflight(p)
    assert Path(v['structure_file']).is_file(),p
    assert not [d for d in report.diagnostics if d.severity.value=='error'],p
records=[]
attempt=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=9))).strftime('%H%M%S')
server=os.environ.get('FLAAP_GUI_URL','http://127.0.0.1:8765')
with sync_playwright()as pw:
    browser=pw.chromium.launch(headless=True)
    for config in configs:
        cid=config.stem.removeprefix('config_');folder=BASE/'gui'/cid/('attempt_'+attempt);folder.mkdir(parents=True,exist_ok=True)
        context=browser.new_context(viewport={'width':1600,'height':1000},device_scale_factor=1)
        page=context.new_page();page.set_default_timeout(30000)
        record={'id':cid,'config':str(config.relative_to(BASE)),'scope':'structural input import and modal comparison only','steps':[],'page_errors':[],'status':'started'}
        record.update(server=server,evidence_folder=folder.relative_to(BASE).as_posix(),driver='Playwright Chromium headless')
        page.on('pageerror',lambda e:record['page_errors'].append(str(e)))
        page.on('dialog',lambda d:d.dismiss())
        def shot(stage):
            fn=f'{len(record["steps"])+1:02d}_{stage}'
            page.screenshot(path=str(folder/(fn+'.png')),full_page=True)
            (folder/(fn+'.txt')).write_text(page.locator('body').inner_text(),encoding='utf-8')
            record['steps'].append({'stage':stage,'screenshot':fn+'.png','url':page.url})
            (folder/'record.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
            print(cid,stage,flush=True)
        try:
            page.goto(server+'/#run')
            page.locator('#bottomSeg button[data-pane="config"]').click()
            page.get_by_role('button',name='Edit as text',exact=True).click()
            text=config.read_text(encoding='utf-8')
            page.locator('#cfgText').fill(text);page.locator('#cfgText').press('Tab')
            shot('input_file_config')
            page.locator('#cfgTextBar').get_by_role('button',name='Apply',exact=True).click()
            page.wait_for_function("document.querySelector('#cfgTextBar') && !document.querySelector('#cfgTextBar').textContent.includes('Edited:')")
            page.locator('#mainTabs button[data-tab="structure"]').click()
            page.wait_for_timeout(1400)
            shot('structure')
            page.locator('#mainTabs button[data-tab="run"]').click()
            name='input_20261211_'+re.sub(r'[^A-Za-z0-9]','_',cid)+'_'+datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=9))).strftime('%H%M%S')
            record['run_name']=name
            page.locator('#runName').fill(name);page.locator('#runName').press('Tab')
            with page.expect_response(lambda r:'/api/validate' in r.url):page.locator('#btnValidate').click()
            page.wait_for_timeout(400);shot('preflight')
            assert page.locator('#btnRunBig').is_enabled(),'GUI Run blocked'
            page.locator('#btnRunBig').click()
            page.wait_for_timeout(500);shot('run_started')
            start=time.monotonic()
            while time.monotonic()-start<120:
                page.wait_for_timeout(700)
                state=page.locator('#runState').inner_text()
                if 'finished' in state.lower()or 'failed' in state.lower():break
            else:raise TimeoutError('Modal GUI run exceeded 120 seconds')
            record['run_state']=state;record['log']=page.locator('#logView').inner_text()
            assert 'finished' in state.lower(),state
            shot('run_finished')
            page.locator('#btnResultBig').click()
            page.locator('#viewSeg button').first.wait_for(state='visible',timeout=60000)
            page.wait_for_function("name => document.querySelector('#runTitle')?.textContent.includes(name) && !document.querySelector('#runTitle')?.textContent.includes('loading')",arg=name)
            page.locator('#ws-results .rv-loading').wait_for(state='hidden',timeout=60000)
            page.wait_for_timeout(500);shot('results')
            modes=page.locator('#viewSeg button').filter(has_text=re.compile('^Modes 3D$'))
            if modes.count():
                modes.click();page.locator('#ws-results .rv-loading').wait_for(state='hidden',timeout=60000)
                page.wait_for_timeout(700);shot('modes_3d')
            assert 'Could not render view' not in page.locator('#resultView').inner_text()
            record['status']='gui_modal_run_finished'
            record['output_folder']=str(ROOT/'output'/('studio_'+name))
        except Exception as exc:
            record['status']='failed';record['error']=repr(exc)
            try:shot('failure')
            except Exception:pass
        finally:
            (folder/'record.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
            records.append(record);context.close()
            (BASE/'gui_manifest.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
    browser.close()
print(json.dumps([{k:r.get(k)for k in ('id','status','error','run_name')}for r in records],ensure_ascii=False),flush=True)
if any(r['status']=='failed'for r in records):raise SystemExit(1)
