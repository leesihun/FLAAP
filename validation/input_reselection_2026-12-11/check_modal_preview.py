"""Regression: real file-backed modal previews do not require an aerodynamic model."""
from pathlib import Path
import json,sys
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from flaap.launcher.main import preflight
from studio.start_studio import _preview_build
BASE=Path(__file__).resolve().parent
records=[]
for p in sorted((BASE/'configs').glob('config_*.txt')):
    _,v,r=preflight(p)
    assert not [d for d in r.diagnostics if d.severity.value=='error']
    got=_preview_build(v,p.parent)
    assert got['ok'] and got['aero'] is None
    assert got['structure']['n_nodes']>0 and got['structure']['n_modes']>=2
    records.append({'id':p.stem,'nodes':got['structure']['n_nodes'],
                    'frequencies_hz':got['structure']['freq_hz'],'aero':got['aero']})
    print(records[-1],flush=True)
for model in ('modal','flutter'):
    got=_preview_build({'model':model,'structure':'goland','nmodes':2,'nchord':2,'nspan':4},ROOT)
    assert got['ok'] and got['aero']['n']>0
    records.append({'id':'goland_'+model,'panels':got['aero']['n']})
(BASE/'modal_preview_regression.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
print('Passed: three public file inputs, builtin modal mesh, flutter mesh.')
