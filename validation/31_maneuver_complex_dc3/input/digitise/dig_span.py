from digtools import *
import csv
T="../ref_figures/"
ys=[0,1.0525,2.1013,3.1537,4.1169,4.9907,5.8646,6.7384,7.6122,8.4861,9.3599,10.2335,11.1073,11.981,12.8545,13.7275]
names=["WR%02d"%(2*i+1) for i in range(16)]
def digit(fname, x0px, pxm, fy, rmin, scale_u):
    im=load(T+fname)
    rm=red_markers(im,rad=2)
    # blue lines mask for level case
    d=np.abs(im-np.array((100,149,237))).sum(2)<60
    res=[]
    for n,y in zip(names,ys):
        xp=x0px+y*pxm
        cand=[(x,yy) for x,yy in rm if abs(x-xp)<3.2]
        up=sorted([c for c in cand],key=lambda c:c[1])
        res.append((n,y,xp,up))
    return im,d,res
# Mx(y): x0 438 (y=0), 19.55 px/m ; rows: 6e5 at 96.5 ... -6e5 at 491 ; 0 at 293.75
im,d,res=digit("Carvalho2024_thesis_pdfpage67_figure.png",438.0,(633.5-242.5)/20.0,None,None,None)
fy,ky=lin(96.5,6e5,491.0,-6e5)
out=[]
for n,y,xp,c in res:
    # pullup = smallest pixel row (largest +Mx); pushdown = largest row; keep clusters near
    if not c: print(n,"no markers"); continue
    up=min(c,key=lambda t:t[1]); dn=max(c,key=lambda t:t[1])
    if y==0:
        dn=[t for t in c if -4e5<fy(t[1])<-1e5][0]
    # level: blue line pixels in column band between (rows)
    col=d[:,int(round(xp))-1:int(round(xp))+2].any(axis=1)
    rows=np.where(col)[0]
    rows=rows[(rows>up[1]+8)&(rows<dn[1]-8)&(rows>96)&(rows<491)&(abs(rows-293.75)>6)]
    lv=None
    if len(rows):
        # largest contiguous run
        grp=np.split(rows,np.where(np.diff(rows)>1)[0]+1); g=max(grp,key=len); lv=g.mean()
    out.append((n,y,fy(up[1]),fy(dn[1]),fy(lv) if lv is not None else float('nan')))
    print("%s y=%.3f  pullup %9.0f pushdown %9.0f level %9.0f   (n cand %d)"%(n,y,fy(up[1]),fy(dn[1]),out[-1][4],len(c)))
with open("ref_maneuver_Mx_span_digitised.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["station_right","y_m","Mx_pullup_nz2.5_Nm","Mx_pushdown_nz-1_Nm","Mx_level_nz1_Nm(blue line, +-)"])
    for o in out: w.writerow([o[0],o[1]]+[(round(x) if x==x else '') for x in o[2:]])
