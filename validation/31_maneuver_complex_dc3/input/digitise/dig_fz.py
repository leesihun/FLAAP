from digtools import *
import csv
T="../ref_figures/"
ys=[0,1.0525,2.1013,3.1537,4.1169,4.9907,5.8646,6.7384,7.6122,8.4861,9.3599,10.2335,11.1073,11.981,12.8545,13.7275]
names=["WR%02d"%(2*i+1) for i in range(16)]
im=load(T+"Carvalho2024_thesis_pdfpage69_figure.png")
rm=red_markers(im,rad=2)
d=np.abs(im-np.array((100,149,237))).sum(2)<60
fy,ky=lin(471.0,0.0,63.5,1e5)
x0,pxm=549.5,(789.5-310.5)/20.0
out=[]
for n,y in zip(names,ys):
    xp=x0+y*pxm
    c=[(x,yy) for x,yy in rm if abs(x-xp)<(3.4 if y>0 else 6.0)]
    if not c:
        print(n,"no marker"); out.append((n,y)+(np.nan,)*5); continue
    up=min(c,key=lambda t:t[1]); dn=max(c,key=lambda t:t[1])
    col=d[:,int(round(xp))-1:int(round(xp))+2].any(axis=1)
    rows=np.where(col)[0]
    rows=rows[(rows>up[1]+8)&(rows<dn[1]-8)&(rows>64)&(rows<635)&(abs(rows-471)>5)]
    lv=np.nan; lo=np.nan; hi=np.nan
    if len(rows):
        grp=np.split(rows,np.where(np.diff(rows)>1)[0]+1); g=max(grp,key=len); lv=fy(g.mean()); hi=fy(g.min()); lo=fy(g.max())
    out.append((n,y,fy(up[1]),fy(dn[1]),lv,lo,hi))
    if len(out[-1])>2: print("%s y=%.2f pullup %7.0f pushdown %7.0f level %7.0f [%7.0f..%7.0f]"%out[-1])
with open("ref_maneuver_Fz_span_digitised.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["station_right","y_m","Fz_pullup_nz2.5_N","Fz_pushdown_nz-1_N","Fz_level_nz1_N(blue band centre)","level_band_min_N","level_band_max_N"])
    for o in out: w.writerow([o[0],o[1]]+[(round(x) if x==x else '') for x in o[2:]])
