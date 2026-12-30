"""Digitise Tang & Dowell 2016 Fig. 8 (p.17 of the MDPI PDF) from the vector drawings: theory lines (grey, 21
vertices) and test markers (4 gaps) for panels a-d. Output fig8_digitized.csv."""
import fitz, csv, numpy as np
d = fitz.open('downloads/td2016.pdf'); p = d[16]
dr = p.get_drawings()
frames = []
for x in dr:
    r = x['rect']
    if x['type'] == 's' and len(x['items']) == 1 and abs(r.width - 140.8) < 1.0 and abs(r.height - 102.1) < 1.0:
        k = (round(r.x0, 1), round(r.y0, 1))
        if k not in [(round(f.x0, 1), round(f.y0, 1)) for f in frames]:
            frames.append(r)
panels = {}
names = {0: 'a_tip_velocity_alpha0_0', 1: 'b_root_rotation_alpha0_0', 2: 'c_tip_velocity_alpha0_2', 3: 'd_root_rotation_alpha0_2'}
ymax = {0: 1.0, 1: 4.0, 2: 0.9, 3: 3.5}
frames.sort(key=lambda r: (round(r.y0 / 50), r.x0))
rows = []
gaps = [0.1, 0.25, 0.5, 1.0]
for ip, fr in enumerate(frames):
    xl = lambda X: (X - fr.x0) / fr.width * 25.0
    yl = lambda Y: (fr.y1 - Y) / fr.height * ymax[ip]
    inside = [x for x in dr if fr.contains(x['rect']) and x['rect'] != fr and x['rect'].width > 0.5 or False]
    th, ts, cur = [], [], None
    for x in dr:
        r = x['rect']
        if not fr.intersects(r) or r == fr or not fr.contains(r):
            continue
        n = len(x['items'])
        if x['type'] == 's' and n >= 10 and r.x0 < fr.x0 + 10:
            th.append(x)
        elif x['type'] == 's' and n >= 10:          # dotted connector of a test series
            cur = []; ts.append(cur)
        elif r.width < 3 and r.height < 3 and cur is not None and x['type'] in ('s', 'f'):
            # skip legend markers (inside the legend box top-left)
            cur.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
    # theory lines may be split in several drawings in c/d; group by order of appearance
    for ig, x in enumerate(th[:4]):
        pts = []
        for it in x['items']:
            if it[0] == 'l':
                pts += [it[1], it[2]]
        seen = set()
        for q in pts:
            kk = (round(q.x, 1), round(q.y, 1))
            if kk in seen: continue
            seen.add(kk); rows.append((names[ip], 'theory', gaps[ig], round(xl(q.x), 3), round(yl(q.y), 4)))
    for ig, pts in enumerate(ts[:4]):
        for (cx, cy) in pts:
            # legend markers sit at x < ~ fr.x0+45 and y near the top; real data lie at x >= 5 m/s
            if 9.0 < xl(cx) < 10.0 and cy < fr.y0 + 30:
                continue
            rows.append((names[ip], 'test', gaps[ig], round(xl(cx), 3), round(yl(cy), 4)))
with open('fig8_digitized.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['panel', 'kind', 'delta_deg', 'U_m_s', 'value']); w.writerows(rows)
import collections
c = collections.Counter((r[0], r[1], r[2]) for r in rows)
for k in sorted(c): print(k, c[k])
