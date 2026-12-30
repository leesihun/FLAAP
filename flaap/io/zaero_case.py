"""Convert a symmetric imperial ZAERO wing/body FIXHATM case to FLAAP PK inputs.

Only a single sea-level subcase, one planar CAERO7 with a full SPLINE1,
one stationary circular BODY7, and MSC modal F06 are accepted. Matched
speeds and density are explicit inputs to avoid guessing atmosphere tables.
With supersonic_cylinder, a constant-radius stationary segment covering the
wing is exported for supersonic perturbation flutter. The non-cylindrical
upstream forebody is not included and unsupported points stay blocked.
"""
import argparse
from collections import defaultdict
import json
import math
import os
from pathlib import Path
import re

from .nastran_fe import _deck_lines, _tokenize
from .nastran import _f
from ..load_cases import digest


def require(ok, message):
    if not ok:
        raise ValueError(message)


def convert(deck, out, *, fixed_grid, sound_ft_s, rho_slug_ft3, k_append=(), supersonic_cylinder=False, subsonic_refinement=1):
    deck, out = Path(deck).resolve(), Path(out).resolve()
    missing = []
    case, bulk, _ = _deck_lines(str(deck), missing)
    require(not missing, "missing INCLUDE")
    text = "\n".join(case)
    fem = re.findall(r"(?im)^\s*ASSIGN\s+FEM\s*=\s*'([^']+)'(.*)$", text)
    flutter = re.findall(r"(?im)^\s*FLUTTER\s*=\s*(\d+)\s*$", text)
    require(len(fem)==len(flutter)==len(re.findall(r"(?im)^\s*SUBCASE\b",text))==1,
            "one ASSIGN FEM and one FLUTTER subcase required")
    opts = re.sub(r"\s","",fem[0][1].upper())
    require("FORM=MSC" in opts and "BOUND=SYM" in opts, "expected MSC symmetric modes")
    f06 = (deck.parent / fem[0][0]).resolve()
    require(f06.suffix.lower()==".f06" and f06.parent==deck.parent, "expected adjacent MSC F06")
    cards = defaultdict(dict)
    allowed = "AEROZ CORD2R CAERO7 ACOORD BODY7 SEGMESH SPLINE1 PANLST2 SET1 SPLINE0 MKAEROZ FLUTTER FIXHATM".split()
    for c,d,_ in _tokenize(bulk):
        if c in ("PLTAERO","PLTMODE","PLTVG"):
            continue
        require(c in allowed and d[0] not in cards[c], f"unsupported or duplicated {c}")
        cards[c][d[0]] = d

    def fetch(c, key=None):
        rows = cards[c]
        if key is None:
            require(len(rows)==1, f"expected one {c}")
            return next(iter(rows.values()))
        require(key in rows, f"missing {c} {key}")
        return rows[key]

    def zero(fields):
        return all(not x or _f(x)==0 for x in fields)

    a, frame, w, axis, b, s, sp, rigid, ids, fl, fix = map(fetch,
        "AEROZ CORD2R CAERO7 ACOORD BODY7 SEGMESH SPLINE1 SPLINE0 SET1 FLUTTER FIXHATM".split())
    require(fl[0]==flutter[0] and fl[1]=="SYM" and fl[2]==fix[0] and zero(fl[3:]),
            "expected undamped symmetric flutter")
    require(zero(fix[1:3]+fix[6:7]) and fix[3:5]==["SLUG","FT"] and _f(fix[5])==1,
            "expected sea level SLUG/FT, VREF=1")
    n = int(fix[7])
    require(n>0 and int(fixed_grid)==fixed_grid and all(math.isfinite(x) and x>0 for x in (sound_ft_s,rho_slug_ft3,fixed_grid)),
            "positive mode count, anchor, density and sound speed required")
    anchor = re.findall(rf"(?im)^\s*{int(fixed_grid)}\s+G\s+(.+)$", f06.read_text(errors="replace"))
    require(len(anchor)>=n and all(len(row.split())==6 and zero(row.split()) for row in anchor),
            "anchor must have six zero components in the modal F06")
    require(a[:5]==[frame[0],"YES","YES","SLIN","IN"] and zero(frame[1:2]) and
            list(map(_f,frame[2:11]))==[0,0,0,0,0,1,0,1,0], "unsupported symmetry, axes or units")
    inch = .0254
    nx,ny = int(w[4])-1,int(w[3])-1
    require(min(nx,ny)>0 and zero(w[2:3]+w[5:8]+w[12:13]+w[14:16]+w[20:]) and w[13]==b[0],
            "expected uniform wing attached at root")
    coords = [_f(x)*inch for x in w[8:12]+w[16:20]]
    require(b[3:6]==[axis[0],"1",s[0]] and zero(b[2:3]+b[6:]+axis[2:]+s[3:8]),
            "one axial SEGMESH in unrotated frame required")
    na,nc = int(s[1])-1,int(s[2])-1
    require(len(s)==8*(na+2) and na>=1 and nc>=3, "bad SEGMESH counts")
    profile = []
    for i in range(8,len(s),8):
        require(s[i]=="1" and zero(s[i+2:i+3]+s[i+4:i+8]), "only centered circular sections")
        profile.extend([inch*_f(s[i+1]),inch*_f(s[i+3])])
    require(profile[0]==0 and all(x<y for x,y in zip(profile[::2],profile[2::2])) and
            min(profile[1::2])>=0 and max(profile[1::2])>0, "invalid section table")
    require(len(cards["PANLST2"])==2 and sp[4]==ids[0] and zero(sp[2:3]+sp[5:6]+sp[7:]+rigid[2:3]+rigid[4:]),
            "unsupported spline options")
    for spline,part,count in ((sp,w,nx*ny),(rigid,b,na*nc)):
        p = fetch("PANLST2",spline[3])
        require(p[1:5]==[part[0],part[0],"THRU",str(int(part[0])+count-1)] and not any(p[5:]),
                "full panel range required")
    nodes = [int(x) for x in ids[1:] if x]
    require(len(nodes)==len(set(nodes))>=3, "invalid SET1")
    fields = ["SET1",ids[0],*map(str,nodes)]
    lines = [",".join(fields[:9])] + ["+,"+",".join(fields[i:i+8]) for i in range(9,len(fields),8)]
    lines.append(f"SPLINE1,{sp[0]},{w[0]},{w[0]},{int(w[0])+nx*ny-1},{ids[0]}")
    files = {"spline.bdf":"\n".join(lines)+"\n"}
    sound = sound_ft_s*.3048
    rho = rho_slug_ft3*14.593902937/.3048**3
    # Refine each imported interval separately. Preserve all stations, even
    # for nonuniform SEGMESH arrays. The original table still defines the
    # panel ranges and the independent supersonic approximation.
    require(isinstance(subsonic_refinement,int) and subsonic_refinement>0,
            "subsonic refinement must be a positive integer")
    detail = []
    for j in range(0,len(profile)-2,2):
        for i in range(subsonic_refinement):
            detail.extend(profile[j+k]+(profile[j+2+k]-profile[j+k])*i/subsonic_refinement for k in (0,1))
    detail.extend(profile[-2:])
    points = []
    for key in filter(None,fix[8:]):
        row = fetch("MKAEROZ",key)
        m = _f(row[1])
        require(m>0 and math.isfinite(m) and zero(row[2:4]+row[7:8]) and row[4] in ("","SAVE"),
                "invalid Mach or unsupported method")
        v = sound*m
        pt = dict(id=int(key),mach=m,speed=v)
        points.append(pt)
        body_lines = f"""aero_method zona6
body1 body_{b[0]}, {_f(axis[1])*inch}, 0, 0, {profile[-2]}, {max(profile[1::2])}, ellipsoid, {fixed_grid}
body_sections1 circle, {', '.join(map(str,detail))}
body_n_axial {na*subsonic_refinement}
body_n_circ {2*nc*subsonic_refinement}
body_caps no
body_carry auto"""
        if m>=1:
            if m==1 or not supersonic_cylinder:
                pt["blocked"]="sonic condition" if m==1 else "fixed cylinder approximation not selected"
                continue
            start = min(coords[0],coords[4])
            end = max(coords[0]+coords[3],coords[4]+coords[7])
            xs = [_f(axis[1])*inch+x for x in profile[::2]]
            first = next((j for j,x in enumerate(xs) if abs(x-start)<1.e-8),None)
            r = coords[1]
            if (first is None or first>=na or end>xs[-1]+1.e-8 or r<=0 or coords[5]<=r
                    or abs(coords[2])+abs(coords[6])>1.e-8 or nc%2
                    or any(abs(rad-r)>1.e-8 for rad in profile[2*first+1::2])
                    or any(abs(x1-x0-(xs[-1]-start)/(na-first))>1.e-8
                           for x0,x1 in zip(xs[first:],xs[first+1:]))):
                pt["blocked"]="expected uniform cylindrical stations from wing leading edge to body end"
                continue
            pt["approximation"]="fixed cylinder from wing LE, no forebody mean flow or gust"
            body_lines = f"""aero_method zona7
zona7_fixed_cylinder {start}, 0, {r}, {xs[-1]-start}, {na-first}, {2*nc}"""
        k = [_f(x) for x in row[8:] if x]
        require(k and all(math.isfinite(x) and x>=0 for x in k+list(k_append)) and
                all(x>max(k) for x in k_append), "invalid k grid or extension")
        kl = sorted(set(k+list(k_append)))
        pt["config"] = f"case_{key}.txt"
        files[pt["config"]] = f"""model flutter
mode pk
structure nastran
structure_file {Path(os.path.relpath(f06,out)).as_posix()}
units in_lbf_s
struct_mirror x
struct_rotate z, -90
symmetry symmetric
nmodes {n}
damping 0
mach {m}
surface1 wing_{w[0]}, {', '.join(map(str,coords+[nx,ny]))}
spline_bulk spline.bdf
spline_scope surface
bref {_f(a[5])*inch/2}
{body_lines}
speed_of_sound {sound}
k_list {', '.join(map(str,kl))}
density {rho}
velocities {v*.95}, {v*1.05}, 11
output_dir out/{key}
plots false
animation false
"""
    require(points and len({p["id"] for p in points})==len(points), "empty or duplicate condition")
    data = dict(input_sha256=digest(deck),modes_sha256=digest(f06),points=points,
                sound_m_s=sound,rho_kg_m3=rho,k_append=list(k_append),
                spline="FLAAP surface interpolation using SET1. ZAERO spline tolerance not replicated.",
                zaero_eps=sp[6],anchor=fixed_grid,subsonic_refinement=subsonic_refinement)
    files["conversion.json"] = json.dumps(data,indent=2)
    out.mkdir(parents=True,exist_ok=True)
    require(all((out/name).resolve() not in (deck,f06) for name in files),"input/output collision")
    for name,content in files.items():
        (out/name).write_text(content,encoding="utf8")
    return data


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("deck")
    ap.add_argument("out")
    ap.add_argument("--fixed-grid",type=int,required=True)
    ap.add_argument("--sound-ft-s",type=float,required=True)
    ap.add_argument("--rho-slug-ft3",type=float,required=True)
    ap.add_argument("--subsonic-refinement",type=int,default=1,help="split axial and circumferential body panels by this factor below Mach 1")
    ap.add_argument("--supersonic-cylinder",action="store_true",help="use stationary cylindrical wall for compatible supersonic rows")
    ap.add_argument("--k-append",type=float,nargs="*",default=[])
    print(json.dumps(convert(**vars(ap.parse_args())),indent=2))
