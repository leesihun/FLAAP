import fitz, csv
d=fitz.open('downloads/td2016.pdf'); p=d[14]
dr=p.get_drawings()
# axes: x labels 0..25 at 328.9.. (frame left 328.1 right 472.8), y 0 at 529.7, 30 at 427.55 (label centres)
xl=lambda X:(X-328.1)/(472.8-328.1)*25.0
yl=lambda Y:(529.7-Y)/(529.7-427.55)*30.0
rows=[]
for i in range(72,84):
    r=dr[i]['rect']; cx=(r.x0+r.x1)/2; cy=(r.y0+r.y1)/2
    rows.append(('test',round(xl(cx),2),round(yl(cy),2)))
for name,i in (('theory_mode1',69),('theory_mode2',70),('theory_mode3',71)):
    pts=[]
    for it in dr[i]['items']:
        if it[0]=='l':
            pts.append(it[1]); pts.append(it[2])
        elif it[0]=='c':
            pts.append(it[1]); pts.append(it[4])
    seen=set()
    for q in pts:
        k=(round(q.x,1),round(q.y,1))
        if k in seen: continue
        seen.add(k); rows.append((name,round(xl(q.x),2),round(yl(q.y),2)))
with open('fig7d_digitized.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['series','omega_phi_hz','freq_hz']); w.writerows(rows)
for r in rows:
    if r[0]=='test': print(r)
import numpy as np
for s in ('theory_mode1','theory_mode2','theory_mode3'):
    a=np.array([(r[1],r[2]) for r in rows if r[0]==s]); a=a[np.argsort(a[:,0])]
    print(s, [round(float(np.interp(x,a[:,0],a[:,1])),2) for x in (0,2,5,7.5,11.5,18,22.5,25)])
