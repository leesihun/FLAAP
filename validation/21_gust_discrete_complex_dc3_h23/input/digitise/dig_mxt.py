import numpy as np
from PIL import Image
src="../../../input_reselection_2026-12-11/sources/dc3_loadskernel/doc/tutorials/images/Mx_time.png"
im=np.array(Image.open(src).convert("L")).astype(int)
x0,px_s=385.0,635.0           # t=0 px, px per second (gridlines 385,702.5,1020,1337,1655)
yA,yB=277.0,167.5             # Mx=2.5e5 and 5.0e5 pixel rows
k=(5.0e5-2.5e5)/(yA-yB)       # N m per px (downward in image)
def mx(r): return 2.5e5+(yA-r)*k
t=[];m=[]
for c in range(388,1655):
    col=im[88:381,c]
    r=np.where(col<90)[0]+88
    if len(r)==0: continue
    t.append((c-x0)/px_s); m.append(mx(r.mean()))
t=np.array(t);m=np.array(m)
# resample on 0.01 s
tt=np.arange(0.0,2.001,0.01)
mm=np.interp(tt,t,m)
np.savetxt("ref_Mx_time_digitised_raw.csv",np.c_[tt,mm],delimiter=",",header="t_s,Mx_Nm",comments="")
print("steady t0",mm[0],"max",mm.max(),"at",tt[mm.argmax()],"min",mm.min(),"at",tt[mm.argmin()],"end",mm[-1])
