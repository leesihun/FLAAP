"""Copy of validation/research/coupling_recovery_2026-12-15/delft_reduced.py, paths adapted: reads input/reference_data/FEM_model.dat, writes output/stiffness_rederived.json. Result is stored in stiffness_from_fem.json."""
"""Reduce a full wing by two independent static compliance tests, then compare to data."""
import json,sys
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[2]))
from flaap.geometry import Surface,build_mesh
from flaap.io.nastran_fe import build_nastran_fe
from flaap.structures.flexible import Cantilever
src=here/"reference_data"
fe=build_nastran_fe(str(src/"FEM_model.dat"))
rod=sorted({int(b[k]) for b in fe.deck.bars if int(b["pid"])==13 for k in ("ga","gb")})
idx=np.array([list(fe.node_ids).index(i) for i in rod])
L=.54984
c=.09885
ref=.050
x=fe.nodes[idx,0]*.001
# Virtual work of a unit vertical force at reference x, and a unit nose-up torque.
P=np.linalg.pinv(np.c_[np.ones_like(x),ref-x])
C=np.zeros((2,2))
for j in range(2):
    f=np.zeros(fe.ndof)
    f[6*idx+2]=1000*P[j]
    C[:,j]=P@(fe.static(f)[idx,2]*.001)
assert np.allclose(C,C.T,atol=1e-7)
arm=C[0,1]/C[1,1]
ej=L/C[1,1]
ei=L**3/(3*(C[0,0]-arm**2*C[1,1]))
ea=(ref+arm)/c
print(C,ei,ej,ea,flush=True)
data=dict(compliance=C.tolist(),EI=ei,GJ=ej,ea=ea,c=c,L=L,cases=[])
for speed in (18.,18.3):
    for n in [8,16,32]:
        mesh=build_mesh([Surface("wing",(0,0,0),c,(0,L,0),c,6,n)],"symmetric")
        for case,alpha in enumerate([5,10],1):
            model=Cantilever(mesh,0,alpha,np.zeros(mesh.n),.5*1.225*speed**2,speed,ei,ej,ea)
            result=model.solve()
            tip=float((result["yz"][-1,1]+arm*np.sin(result["u"][-1])*np.cos(result["u"][n-1]))*1000)
            obs=np.loadtxt(src/f"Deflect_Case{case}_mm.txt")[-1]
            lift=result["force"][:,1].sum()
            balance=float(np.loadtxt(src/f"Balance_Case{case}_N.txt"))
            row=dict(speed=speed,n=n,alpha=alpha,tip=tip,measured=obs,err=100*(tip/obs-1),lift=lift,balance=balance,
                     lift_err=100*(lift/balance-1),twist_deg=np.rad2deg(result["u"][-1]),res=result["residual"])
            data["cases"].append(row)
            print(n,alpha,tip,obs,lift,balance,flush=True)
(here.parent/"output"/"stiffness_rederived.json").write_text(json.dumps(data,indent=2))
