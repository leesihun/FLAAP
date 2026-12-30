from digtools import *
import csv
G="../../../input_reselection_2026-12-11/sources/dc3_loadskernel/doc/tutorials/images/"
im=load(G+"Mx_y_gust.png"); c,r=gridlines(im); print("Mx_y_gust",im.shape,"cols",np.round(c,1),"rows",np.round(r,1))
rm=red_markers(im,rad=2); print(len(rm))
im2=load(G+"MyMx_gust.png"); c2,r2=gridlines(im2); print("MyMx_gust",im2.shape,"cols",np.round(c2,1),"rows",np.round(r2,1))
bm=blue_markers(im2,rad=3,tol=60); print(len(bm),sorted([(round(x),round(y),s) for x,y,s in bm],key=lambda t:t[0])[:12])
d=np.abs(im2-np.array((100,149,237))).sum(2)<60
d[:, :170]=False; d[:100,:340]=False   # drop axis text/legend region
ysb,xsb=np.where(d[:,:]); 
fx,kx=lin(237.5,-6e5,593.5,-2e5); fy,ky=lin(108.5,-3e4,492.0,-9e4)
# lowest-left: leftmost blue pixel cluster
i=np.argmin(xsb); print("leftmost px",xsb[i],ysb[i])
sel=(xsb<195); print("left cluster centroid",xsb[sel].mean(),ysb[sel].mean())
sel2=(xsb>690)&(ysb<110)&(ysb>50); print("topright cluster",xsb[sel2].min(),xsb[sel2].max(),ysb[sel2].min(),ysb[sel2].max())
print("peak Mx %.0f My %.0f"%(fx(xsb[sel].mean()),fy(ysb[sel].mean())))
ys=[0,1.0525,2.1013,3.1537,4.1169,4.9907,5.8646,6.7384,7.6122,8.4861,9.3599,10.2335,11.1073,11.981,12.8545,13.7275]
names=["WR%02d"%(2*i+1) for i in range(16)]
fyM,_=lin(87.5,6e5,493.0,-6e5)
rows=[]
for n,y in zip(names,ys):
    xp=456.5+y*20.15
    c=[(x,yy) for x,yy in rm if abs(x-xp)<(3.2 if y>0 else 6)]
    if not c: rows.append((n,y,"","")); print(n,"none"); continue
    up=min(c,key=lambda t:t[1]); dn=max(c,key=lambda t:t[1])
    if y==0: dn=[t for t in c if 0<fyM(t[1])<2e5][0]
    if len(c)<2: rows.append((n,y,round(fyM(up[1])),'')); print(n,'single marker: min not resolved'); continue
    rows.append((n,y,round(fyM(up[1])),round(fyM(dn[1])))); print(rows[-1], len(c))
with open("ref_gust_H23_Mx_span_envelope_digitised.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["station_right","y_m","Mx_max_over_time_Nm","Mx_min_over_time_Nm"]); w.writerows(rows)
