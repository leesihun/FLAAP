from digtools import *
import csv
T="../ref_figures/"
ys=[0,1.0525,2.1013,3.1537,4.1169,4.9907,5.8646,6.7384,7.6122,8.4861,9.3599,10.2335,11.1073,11.981,12.8545,13.7275]
names=["WR%02d"%(2*i+1) for i in range(16)]
rows=[]
# ---- root and kink Mx-My loops (thesis Fig 5.2.5, 5.2.6; pages 56/57 -> pdf p70/p71)
def loops():
    out=[]
    # p70 root WL01: x grid px 219.5(-6) .. 693.5(2) [1e5 N m]; y grid rows 104(0) 189(-2) 274(-4) 359(-6) 444(-8) [1e4 N m]
    fx,kx=lin(575.5,0.0,693.5,2e5); fy,ky=lin(104,0.0,189,-2e4)
    pts={"level":(416.5,314.5),"pushdown":(721.9,68.6),"pullup":(185.8,499.1),"roll_right":(416.2,362.6),"roll_left":(415.8,268.7)}
    for c,(px,py) in pts.items(): out.append(("WL01",c,fx(px),fy(py),abs(kx)*2,abs(ky)*2))
    return out
def kink():
    im=load(T+"Carvalho2024_thesis_pdfpage71_figure.png"); c,r=gridlines(im)
    return c,r
for o in loops(): print("%-5s %-11s Mx=%10.0f My=%9.0f  (+-%.0f, +-%.0f)"%o)
c,r=kink(); print("p71 cols",np.round(c,1),"rows",np.round(r,1))
fx,kx=lin(569.5,0.0,687.5,1e5); fy,ky=lin(232.5,0.0,303.5,-0.5e4)
pk={"level":(409.4,255.4),"pushdown":(715.5,502.0),"pullup":(178.6,72.4),"roll_right":(400.9,388.7),"roll_left":(415.5,122.7)}
kk=[]
for c,(px,py) in pk.items(): kk.append(("WL09",c,fx(px),fy(py),abs(kx)*2,abs(ky)*2)); print("%-5s %-11s Mx=%10.0f My=%9.0f  (+-%.0f, +-%.0f)"%kk[-1])
allp=[(("WL01",)+o[1:]) for o in loops()]+kk
with open("ref_maneuver_root_kink_MxMy_digitised.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["station","case","Mx_Nm","My_Nm","u_Mx_Nm","u_My_Nm"])
    for o in allp: w.writerow([o[0],o[1],round(o[2]),round(o[3]),round(o[4]),round(o[5])])
