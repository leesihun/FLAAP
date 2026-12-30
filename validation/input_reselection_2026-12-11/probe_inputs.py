"""Check the archived input decks without substituting a built-in demonstration model."""
from pathlib import Path
import json,sys,warnings
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from flaap.io.nastran_fe import read_fe_deck,fe_modal_model,scan_card_names
from flaap.io.nastran_aero import read_aero_deck
BASE=Path(__file__).resolve().parent
sources=BASE/'sources'
paths={
 'DC3-M3':'dc3_loadskernel/doc/tutorials/DC3_model/fem/NastranSOL103/SOL103_M3.bdf',
 'BAH-plane':'nastran_public/models/aero/bah_plane/bah_plane.bdf',
 'BAH-continuous':'nastran_public/models/aero/monpnt3/BAH_Plane_cont_gust_LINE5000000_10FREQs.bdf',
 'NACA0012-2mode':'nastran_public/models/aero/2_mode_flutter/0012_flutter.bdf',
 'HA145Z':'nastran_public/models/aero/ha145z.bdf',
 'PT145':'nastran_public/models/aero/pt145.bdf'}
records=[]
for cid,rel in paths.items():
    p=sources/rel;r={'id':cid,'input':str(p.relative_to(BASE)),'status':'input_only'}
    with warnings.catch_warnings(record=True)as caught:
        warnings.simplefilter('always')
        try:
            deck=read_fe_deck(str(p));r['grids']=len(deck.bulk.grids) if hasattr(deck,'bulk') else len(deck.grids)
            r['parse']='passed'
        except Exception as e:r['parse_error']=str(e)
        try:
            mm,fe=fe_modal_model(str(p),nmodes=4,rigid=True,unsupported='error')
            r.update(status='structure_modes_computed',frequencies_hz=mm.freq_hz.tolist(),nodes=len(mm.nodes))
        except Exception as e:r['modal_error']=str(e)
        try:
            aero=read_aero_deck(str(p));r['aero_attributes']=[a for a in vars(aero) if not a.startswith('_')]
            r['aero_surface_count']=len(aero.surfaces)
        except Exception as e:r['aero_error']=str(e)
        r['warnings']=[str(x.message)for x in caught]
    records.append(r)
    print(json.dumps(r,ensure_ascii=False),flush=True)
    (BASE/'input_probe.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
