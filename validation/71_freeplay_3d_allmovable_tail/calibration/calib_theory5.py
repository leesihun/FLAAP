import sys; sys.path.insert(0, r"c:/Users/Lee/Desktop/Huni/FLAAP/validation/research/run_2026-12-16/freeplay3d/scripts")
from calib import *
import csv
rows=list(csv.DictReader(open(r'../fig7d_digitized.csv')))
W=[7.5,11.5,18.0,22.69]
tgt_c=np.array([3.99,23.1,30.2])
tst={}
for w in W:
    tst[w]=np.array([np.interp(w,*zip(*sorted((float(r['omega_phi_hz']),float(r['freq_hz'])) for r in rows if r['series']==s))) for s in ('theory_mode1','theory_mode2','theory_mode3')])
Itot=2.895/(2*np.pi*7.5)**2
def model(p):
    m,It,d,s,e1=p
    Ih=Itot-It*T.L
    out=[freqs(nmodes=4,m=m,I_theta=It,d=d,I_hub=0.0,clamp_root=True,nel=40,J_scale=s,I_flap_scale=e1)[:3]]
    for w in W:
        out.append(freqs(nmodes=4,m=m,I_theta=It,d=d,I_hub=Ih,ks=2.895*(w/7.5)**2,nel=40,J_scale=s,I_flap_scale=e1)[:3])
    return out
tg=[tgt_c]+[tst[w] for w in W]
sig=[0.1]*3
def res(p):
    if p[1]*T.L>=Itot or p[2]**2*p[0]>=p[1]: return np.full(15,1e3)
    return np.concatenate([(a-b)/0.15 for a,b in zip(model(p),tg)])
best=None
for d0,s0 in ((0.02,3.0),):
    r=least_squares(res,[0.52,4.97e-4*s0,d0,s0,1.0],x_scale=[0.5,5e-4,0.01,1.0,0.5],bounds=([0.3,1e-4,0.0,0.8,0.5],[1.0,Itot/T.L*0.999,0.08,8,4.0]),xtol=1e-9,ftol=1e-9)
    print(d0,s0,np.round(r.x,6),round(r.cost,2),flush=True)
    if best is None or r.cost<best.cost: best=r
print('BEST',best.x,best.cost)
for lab,a,b in zip(['cant']+W,model(best.x),tg): print(lab,np.round(a,2),np.round(b,2))
np.save('calib_theory5.npy',best.x)
