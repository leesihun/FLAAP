import sys; sys.path.insert(0, r"c:/Users/Lee/Desktop/Huni/FLAAP/validation/research/run_2026-12-16/freeplay3d/scripts")
from calib import *
import csv
rows=[r for r in csv.DictReader(open(r'../fig7d_digitized.csv')) if r['series']=='test']
W=sorted(set(round(float(r['omega_phi_hz']),1) for r in rows))
tst={}
for r in rows:
    tst.setdefault(round(float(r['omega_phi_hz']),1),[]).append(float(r['freq_hz']))
for k in tst: tst[k]=sorted(tst[k])
Itot = 2.895/(2*np.pi*7.5)**2
A,I1,I2,J = T.section_constants()
def model(p):
    m, It, d, s = p
    Ih = Itot - It*T.L
    out=[]
    fc = freqs(nmodes=4, m=m, I_theta=It, d=d, I_hub=0.0, clamp_root=True, nel=40, J_scale=s)[:3]
    out.append(fc)
    for w in tst:
        ks = 2.895*(w/7.5)**2
        f = freqs(nmodes=4, m=m, I_theta=It, d=d, I_hub=Ih, ks=ks, nel=40, J_scale=s)[:3]
        out.append(f)
    return out
tgt = [np.array([4.0,25.1,27.75])] + [np.array(tst[w]) for w in tst]
sig = [np.array([0.25,0.25,0.25])] + [np.array([0.25,0.25,0.25])]*len(tst)   # Hz: reading/measurement
def res(p):
    if p[1]*T.L >= Itot or p[2]**2*p[0] >= p[1]: return np.full(15, 1e3)
    o = model(p)
    return np.concatenate([(a-b)/c for a,b,c in zip(o,tgt,sig)])
best=None
for d0 in (0.005,0.015,0.03):
    for s0 in (1.0,3.0):
        r = least_squares(res, [0.511, 4.97e-4*s0, d0, s0], x_scale=[0.5,5e-4,0.01,1.0], bounds=([0.3,1e-4,0.0,0.8],[0.7,Itot/T.L*0.999,0.08,8]), xtol=1e-10, ftol=1e-10)
        print(d0,s0,np.round(r.x,6), round(r.cost,2))
        if best is None or r.cost<best.cost: best=r
print('BEST',best.x, best.cost)
o=model(best.x)
for lab,a,b in zip(['cant']+list(tst),o,tgt): print(lab, np.round(a,2), b)
np.save('calib_best_uniform.npy', best.x)
