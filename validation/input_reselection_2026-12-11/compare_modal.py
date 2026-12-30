"""Compare saved GUI modal runs against archived independent Nastran outputs."""
from pathlib import Path
import hashlib,json,re,sys,shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from flaap.io.results_txt import read_result
BASE=Path(__file__).resolve().parent
sources=BASE/'sources/nastran_public/models/aero'
manifest=json.loads((BASE/'gui_manifest.json').read_text(encoding='utf-8'))
refs={'BAH-plane-modal':sources/'bah_plane/bah_plane.f06',
      'NACA0012-modal':sources/'2_mode_flutter/0012_flutter.f06'}
def first_eigen_table(p):
    lines=p.read_text(errors='replace').splitlines();start=next(i for i,l in enumerate(lines)if 'R E A L   E I G E N V A L U E S'in l)
    rows=[]
    for i,line in enumerate(lines[start+1:],start+2):
        t=line.split()
        if len(t)==7 and t[0].isdigit() and t[1].isdigit():
            try: rows.append({'mode':int(t[0]),'freq_hz':float(t[4]),'line':i})
            except ValueError:pass
        elif rows:break
    assert rows,p
    return rows
records=[]
(BASE/'figures').mkdir(exist_ok=True)
for m in manifest:
    assert m['status']=='gui_modal_run_finished',m
    output=Path(m['output_folder']);saved=BASE/'runs'/m['id'];saved.mkdir(parents=True,exist_ok=True)
    for file in output.iterdir():
        if file.is_file():shutil.copy2(file,saved/file.name)
    run=read_result(saved/'results.txt');assert run['status']=='ok'
    modes=read_result(saved/'modes.txt');ff=np.array(modes['freq_hz'])
    row={'id':m['id'],'run':m['run_name'],'n_nodes':len(modes['nodes']),
         'frequencies_hz':ff.tolist(),'elastic_count':int(np.sum(ff>.01)),
         'gui_evidence':m['evidence_folder'],'comparison_scope':'vacuum structural eigenfrequencies',
         'experiment':False,'input_modified':m['id']=='DC3-M3-modal'}
    if m['id']in refs:
        p=refs[m['id']];ref=first_eigen_table(p)
        rr=np.array([x['freq_hz'] for x in ref]);n=min(len(rr),len(ff));elastic=rr[:n]>.01
        # Compare the same mode numbers, never cherry-pick a nearest frequency.
        errors=100*(ff[:n][elastic]/rr[:n][elastic]-1)
        row.update(reference=p.relative_to(BASE).as_posix(),reference_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
          reference_rows=ref,rows=[dict(mode=int(i+1),reference_hz=float(rr[i]),flaap_hz=float(ff[i]),
             relative_error_pct=float(100*(ff[i]/rr[i]-1)) if rr[i]>.01 else None)for i in range(n)],
          max_abs_elastic_error_pct=float(np.abs(errors).max()),
          status='frequency_agreement_only',uncompared_flaap_modes=list(range(n+1,len(ff)+1)),
          limitation='Frequency comparison only. No MAC or aeroelastic comparison completed.')
        fig,(ax,er)=plt.subplots(1,2,figsize=(12,4.5),gridspec_kw={'width_ratios':[1.4,1]})
        ii=np.arange(1,n+1)[elastic]
        ax.plot(ii,rr[:n][elastic],'o',ms=9,mfc='none',mec='#263d52',label='Nastran F06')
        ax.plot(ii,ff[:n][elastic],'+',ms=10,c='#00827f',label='FLAAP GUI run')
        ax.set(xlabel='Mode number in source F06',ylabel='Natural frequency [Hz]');ax.legend();ax.grid(alpha=.2)
        er.bar(ii,errors,color='#00827f');er.axhline(0,c='gray',lw=.7);er.set(xlabel='Mode number in source F06',ylabel='Relative error [%]');er.ticklabel_format(axis='y',style='sci',scilimits=(0,0));er.grid(axis='y',alpha=.2)
        ax.set_xticks(ii);er.set_xticks(ii)
        fig.suptitle(m['id']+' | structural frequency comparison',fontsize=14)
        fig.tight_layout();fig.savefig(BASE/'figures'/(m['id']+'_comparison.png'),dpi=180);plt.close(fig)
    else:
        mr=json.loads((BASE/'dc3_matrix_probe.json').read_text(encoding='utf-8'))
        assert all(x['relative_frobenius_difference']<1e-12 for x in mr)
        hp=BASE/'sources/dc3_loadskernel/doc/tutorials/DC3_model/fem/SOL103_M3.mtx.h5'
        row.update(status='matrix_assembly_agreement_only',reference=hp.relative_to(BASE).as_posix(),
          reference_sha256=hashlib.sha256(hp.read_bytes()).hexdigest(),matrix_comparison=mr,
          limitation='KGG/MGG and rigid-constraint GM agree in the assumed sorted GRID/component ordering. GM partitions use FLAAP independent DOFs; USET ordering was not separately decoded. This is matrix assembly verification, not an independent mode-shape or aeroelastic validation. Older tutorial values (3.17 / 9.60 Hz) were not used as a matching-revision frequency reference.')
    records.append(row)
(BASE/'modal_comparisons.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps([{k:r.get(k)for k in ('id','status','max_abs_elastic_error_pct','uncompared_flaap_modes')}for r in records],indent=2))
