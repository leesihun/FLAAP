import sys; sys.stdout.reconfigure(encoding="utf8")
import numpy as np
from PIL import Image
fr={69:(52,472.5,22.5,354.5),70:(64.5,532.5,25.5,394.5)}
rows=[]
for p in (69,70):
    x0,x1,y0,y1=fr[p]
    a=np.array(Image.open(f"img/metu_p{p}_native.png").convert("RGB")).astype(int)
    for nm,c in (("equiv_stiff",(0,114,189)),("ZAERO",(217,83,25))):
        m=(abs(a-np.array(c)).sum(2)<110)
        m[:(70 if p==69 else 100)]=0;m[int(y1)-1:]=0;m[:,:int(x0)+2]=0;m[:,int(x1)-1:]=0
        ts=[];ys=[]
        for x in range(int(x0)+3,int(x1)-2):
            r=np.nonzero(m[:,x])[0]
            if len(r)==0: continue
            ts.append(5+0.5*(x-x0)/(x1-x0)); ys.append(((y0+y1)/2-r.mean())/(y1-y0)*3.0)
        ts=np.array(ts);ys=np.array(ys)
        # robust amplitudes: 95/5 percentile of the traced centerline and extremes via extent
        ymax=[];ymin=[]
        allr=np.nonzero(m)[0]
        top=((y0+y1)/2-allr.min())/(y1-y0)*3.0; bot=((y0+y1)/2-allr.max())/(y1-y0)*3.0
        # period from upward zero crossings
        s=np.sign(ys-ys.mean()); idx=[i for i in range(1,len(s)) if s[i-1]<0 and s[i]>0]
        tz=[ts[i] for i in idx]
        per=np.diff(tz).mean() if len(tz)>2 else float('nan')
        print(f"fig p{p} {nm}: top {top:.2f} bottom {bot:.2f} deg, mean {ys.mean():.3f}, nzc {len(tz)}, period {per:.4f} s -> {1/per:.2f} Hz")
        np.savetxt(f"img/metu_p{p}_{nm}.csv",np.c_[ts,ys],delimiter=",",header="t_s,angle_deg",fmt="%.5f")
