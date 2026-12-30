"""Archive selected public model files at pinned revisions, without executing source code."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from urllib.request import Request, urlopen
from urllib.parse import quote
import hashlib,json,time
BASE=Path(__file__).resolve().parent
plan=json.loads((BASE/'download_plan.json').read_text(encoding='utf-8'))
def download(task):
    group,item=task
    rel=Path(item['path']); target=(BASE/'sources'/group['key']/rel).resolve()
    assert target.is_relative_to((BASE/'sources').resolve())
    url=f"https://raw.githubusercontent.com/{group['repository']}/{group['ref']}/{quote(item['path'],safe='/')}"
    for attempt in range(3):
        try:
            data=target.read_bytes() if target.exists() else urlopen(Request(url,headers={'User-Agent':'FLAAP-validation-input-audit'}),timeout=35).read()
            git_sha=hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()
            assert len(data)==item['size'] and git_sha==item['git_blob_sha'],f'Upstream blob mismatch: {url}'
            assert not data.startswith(b'version https://git-lfs.github.com/spec/v1'),f'LFS pointer: {url}'
            target.parent.mkdir(parents=True,exist_ok=True)
            if not target.exists():target.write_bytes(data)
            return {'group':group['key'],'file':target.relative_to(BASE).as_posix(),'url':url,'repository':group['repository'],'ref':group['ref'],'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'git_blob_sha':git_sha,'verified':True}
        except Exception as exc:
            if attempt==2:return {'group':group['key'],'file':str(target),'url':url,'verified':False,'error':str(exc)}
            time.sleep(1)
tasks=[(g,f)for g in plan for f in g['files']]
results=[]
with ThreadPoolExecutor(max_workers=6)as pool:
    for future in as_completed([pool.submit(download,t)for t in tasks]):
        r=future.result();results.append(r)
        if not r['verified']:print('FAILED',r['url'],r['error'],flush=True)
        elif len(results)%20==0:print(f'Archived {len(results)}/{len(tasks)} files',flush=True)
(BASE/'download_manifest.json').write_text(json.dumps({'date':'2026-12-11','files':sorted(results,key=lambda r:r['file'])},ensure_ascii=False,indent=2),encoding='utf-8')
print(f"Verified {sum(r['verified']for r in results)}/{len(results)} files",flush=True)
if not all(r['verified']for r in results):raise SystemExit(1)
